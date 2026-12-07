// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "linalg/mumps.hpp"
#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "linalg/strumpack.hpp"
#include "linalg/superlu.hpp"
#include "linalg/vector.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// Stands for a parallel direct solver, and counts how a process applies it.
class CountingSolver : public mfem::Solver
{
public:
  mutable std::array<int, 2> calls = {0, 0};  // Mult, ArrayMult

  void SetOperator(const mfem::Operator &op) override
  {
    height = op.Height();
    width = op.Width();
  }

  void Mult(const mfem::Vector &x, mfem::Vector &y) const override
  {
    calls[0]++;
    y = x;
  }

  void ArrayMult(const mfem::Array<const mfem::Vector *> &X,
                 mfem::Array<mfem::Vector *> &Y) const override
  {
    calls[1]++;
    for (int i = 0; i < X.Size(); i++)
    {
      *Y[i] = *X[i];
    }
  }
};

// The identity matrix of size n with all of its rows on the root process.
std::unique_ptr<mfem::HypreParMatrix> RootIdentity(MPI_Comm comm, HYPRE_BigInt n)
{
  const int n_loc = Mpi::Root(comm) ? static_cast<int>(n) : 0;
  std::vector<int> I(n_loc + 1);
  std::vector<HYPRE_BigInt> J(n_loc);
  std::vector<double> data(n_loc, 1.0);
  for (int i = 0; i < n_loc; i++)
  {
    I[i] = i;
    J[i] = i;
  }
  I[n_loc] = n_loc;
  HYPRE_BigInt row_starts[2] = {Mpi::Root(comm) ? 0 : n, n};
  return std::make_unique<mfem::HypreParMatrix>(comm, n_loc, n, n, I.data(), J.data(),
                                                data.data(), row_starts, row_starts);
}

}  // namespace

// The processes of a parallel solver must all make the same calls to it. On the coarsest
// multigrid level of a small mesh on many processes, some processes own no unknowns, and
// their local sizes do not tell the real-valued block form of a complex system, of twice
// the size of the vectors, from a system of the size of the vectors.
TEST_CASE("MfemWrapperSolver applies a complex system alike on all processes",
          "[solver][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const HYPRE_BigInt N = 4;
  const int n_loc = Mpi::Root(comm) ? static_cast<int>(N) : 0;
  const auto Ar = RootIdentity(comm, N), Ai = RootIdentity(comm, N),
             A_block = RootIdentity(comm, 2 * N);

  // The calls of this process to the solver for one application to a vector.
  auto Apply = [n_loc](const ComplexOperator &A, bool complex_matrix, bool caller = false)
  {
    auto counting = std::make_unique<CountingSolver>();
    const auto *counts = counting.get();
    MfemWrapperSolver<ComplexOperator> solver(std::move(counting), true, complex_matrix);
    solver.SetCallerBlockForm(caller);
    solver.SetOperator(A);
    ComplexVector x(n_loc), y(n_loc);
    x = 1.0;
    y = 0.0;
    solver.Mult(x, y);
    return counts->calls;
  };
  auto OnAllProcesses = [comm](std::array<int, 2> calls, std::array<int, 2> expected)
  {
    int same = (calls == expected);
    Mpi::GlobalMin(1, &same, comm);
    return same == 1;
  };

  // The block form assembled by the solver, and the real-valued approximation.
  const ComplexWrapperOperator A(Ar.get(), Ai.get());
  CHECK(OnAllProcesses(Apply(A, true), {1, 0}));
  CHECK(OnAllProcesses(Apply(A, false), {0, 1}));

  // A block form assembled by the caller, as the real part of the operator.
  const ComplexWrapperOperator A_caller(A_block.get(), nullptr);
  CHECK(OnAllProcesses(Apply(A_caller, false, true), {1, 0}));
}

namespace
{

// A symmetric positive definite matrix assembled as in a simulation: the stiffness and
// mass matrices of order 2 on a cube of tetrahedra, distributed over the processes.
std::unique_ptr<mfem::HypreParMatrix> AssembleSpdMatrix(MPI_Comm comm)
{
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::TETRAHEDRON);
  mfem::ParMesh mesh(comm, serial);
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ConstantCoefficient one(1.0);
  mfem::ParBilinearForm a(&fespace);
  a.AddDomainIntegrator(new mfem::DiffusionIntegrator(one));
  a.AddDomainIntegrator(new mfem::MassIntegrator(one));
  a.Assemble();
  a.Finalize();
  return std::unique_ptr<mfem::HypreParMatrix>(a.ParallelAssemble());
}

// Right-hand sides for the matrix, each a different smooth function of the global index.
std::vector<Vector> MakeRightHandSides(const mfem::HypreParMatrix &A, int n_rhs)
{
  const HYPRE_BigInt offset = A.GetRowStarts()[0];
  std::vector<Vector> b(n_rhs);
  for (int k = 0; k < n_rhs; k++)
  {
    b[k].SetSize(A.Height());
    for (int i = 0; i < A.Height(); i++)
    {
      b[k](i) = std::sin(0.37 * (k + 1) * static_cast<double>(offset + i) + 0.1 * k);
    }
  }
  return b;
}

// The sparse direct solvers of this build that solve several right-hand sides in one call,
// each made for a symmetric positive definite matrix with the reordering by default and no
// compression.
std::vector<std::pair<std::string, std::unique_ptr<mfem::Solver>>>
MakeDirectSolvers(MPI_Comm comm)
{
  std::vector<std::pair<std::string, std::unique_ptr<mfem::Solver>>> solvers;
#if defined(MFEM_USE_STRUMPACK)
  solvers.emplace_back("STRUMPACK", std::make_unique<StrumpackSolver>(
                                        comm, SymbolicFactorization::DEFAULT,
                                        SparseCompression::NONE, 0.0, 0, 0, false, 0));
  // With the selective inversion of the electrostatic solves (IoData::CheckConfiguration).
  solvers.emplace_back("STRUMPACK selective inversion",
                       std::make_unique<StrumpackSolver>(
                           comm, SymbolicFactorization::DEFAULT, SparseCompression::NONE,
                           0.0, 0, 0, false, 0, true, true));
#endif
#if defined(MFEM_USE_MUMPS)
  solvers.emplace_back("MUMPS", std::make_unique<MumpsSolver>(
                                    comm, MatrixSymmetry::SPD,
                                    SymbolicFactorization::DEFAULT, 0.0, false, 0));
#endif
  return solvers;
}

}  // namespace

TEST_CASE("MfemWrapperSolver solves several right-hand sides in one call",
          "[solver][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const auto A = AssembleSpdMatrix(comm);
  constexpr int n_rhs = 5;
  const int n_loc = A->Height();
  const auto b = MakeRightHandSides(*A, n_rhs);
  std::vector<Vector> x_ref(n_rhs), x(n_rhs);
  mfem::Array<const Vector *> B(n_rhs);
  mfem::Array<Vector *> X(n_rhs);
  for (int k = 0; k < n_rhs; k++)
  {
    x_ref[k].SetSize(n_loc);
    x[k].SetSize(n_loc);
    B[k] = &b[k];
    X[k] = &x[k];
  }
  for (auto &[name, direct] : MakeDirectSolvers(comm))
  {
    CAPTURE(name);
    MfemWrapperSolver<Operator> solver(std::move(direct));
    solver.SetOperator(*A);

    // One call a right-hand side, as the preconditioner of a Krylov solver applies it.
    for (int k = 0; k < n_rhs; k++)
    {
      x_ref[k] = 0.0;
      solver.Mult(b[k], x_ref[k]);
    }

    // All the right-hand sides in one call: the same solutions at round-off.
    for (int k = 0; k < n_rhs; k++)
    {
      x[k] = 0.0;
    }
    solver.MultArray(B, X);
    for (int k = 0; k < n_rhs; k++)
    {
      Vector diff(x[k]);
      diff -= x_ref[k];
      CHECK(linalg::Norml2(comm, diff) <= 1.0e-13 * linalg::Norml2(comm, x_ref[k]));
    }

    // One right-hand side in one call: the same bits as Mult for STRUMPACK (MFEM's
    // ArrayMult of one column is its Mult); MUMPS's parallel solves of one right-hand side
    // are equal at round-off only, from one solve to the next.
    mfem::Array<const Vector *> B1(1);
    mfem::Array<Vector *> X1(1);
    B1[0] = B[2];
    X1[0] = X[2];
    x[2] = 0.0;
    solver.MultArray(B1, X1);
    bool same =
        std::memcmp(x[2].HostRead(), x_ref[2].HostRead(), n_loc * sizeof(double)) == 0;
    Mpi::GlobalAnd(1, &same, comm);
    Vector diff(x[2]);
    diff -= x_ref[2];
    CHECK(linalg::Norml2(comm, diff) <= 1.0e-13 * linalg::Norml2(comm, x_ref[2]));
    CHECK((same || name == "MUMPS"));
  }

  // The wrapped solver is applied once to all the columns, not once a column.
  auto counting = std::make_unique<CountingSolver>();
  const auto *counts = counting.get();
  MfemWrapperSolver<Operator> wrapper(std::move(counting));
  const auto I = RootIdentity(comm, 4);
  wrapper.SetOperator(*I);
  const int n_id = Mpi::Root(comm) ? 4 : 0;
  std::vector<Vector> u(3, Vector(n_id)), v(3, Vector(n_id));
  mfem::Array<const Vector *> U(3);
  mfem::Array<Vector *> V(3);
  for (int k = 0; k < 3; k++)
  {
    u[k] = 1.0 + k;
    U[k] = &u[k];
    V[k] = &v[k];
  }
  wrapper.MultArray(U, V);
  CHECK(counts->calls == std::array<int, 2>{0, 1});
}

#if defined(MFEM_USE_SUPERLU)
// Why the block solve of the electrostatic sources refuses SuperLU: after a solve of one
// right-hand side (the first source's), MFEM's SuperLU solver refuses several.
TEST_CASE(
    "MfemWrapperSolver SuperLU keeps the number of right-hand sides of its first solve",
    "[solver][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const auto A = AssembleSpdMatrix(comm);
  const auto b = MakeRightHandSides(*A, 2);
  MfemWrapperSolver<Operator> solver(std::make_unique<SuperLUSolver>(
      comm, SymbolicFactorization::DEFAULT, false, false, 0));
  solver.SetOperator(*A);
  std::vector<Vector> x(2, Vector(A->Height()));
  solver.Mult(b[0], x[0]);
  mfem::Array<const Vector *> B(2);
  mfem::Array<Vector *> X(2);
  for (int k = 0; k < 2; k++)
  {
    B[k] = &b[k];
    X[k] = &x[k];
  }
  CHECK_THROWS(solver.MultArray(B, X));
}
#endif

}  // namespace palace
