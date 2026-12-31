// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <complex>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fem/bilinearform.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "linalg/complexcoarse.hpp"
#include "linalg/freedof.hpp"
#include "linalg/mumps.hpp"
#include "linalg/mumpscomplex.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/solver.hpp"
#include "linalg/strumpack.hpp"
#include "linalg/strumpackcomplex.hpp"
#include "linalg/superlu.hpp"
#include "linalg/superlucomplex.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

namespace palace
{

namespace
{

// Operators a (curl curl + mass) + i b mass of the lowest order Nedelec space on a cube,
// as ParOperator and ComplexParOperator objects with eliminated essential true dofs: the
// true dofs of the faces z = 0 and z = 1 and, for a distribution of the free unknowns
// which leaves processes without any,
//   essential = 1: all true dofs of the second process,
//   essential = 2: all true dofs of all processes but the last one.
struct EliminatedTestOperators
{
  MPI_Comm comm = Mpi::World();
  std::unique_ptr<Mesh> mesh;
  mfem::ND_FECollection fec{1, 3, mfem::BasisType::GaussLobatto,
                            mfem::BasisType::GaussLegendre};
  std::unique_ptr<FiniteElementSpace> fespace;
  std::unique_ptr<MaterialOperator> mat_op;
  mfem::Array<int> ess_tdofs;
  HYPRE_BigInt glob_size = 0, glob_free_size = 0;

  EliminatedTestOperators(int essential)
  {
    mfem::Mesh smesh =
        mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
    mesh = std::make_unique<Mesh>(comm, smesh);
    fem::DefaultIntegrationOrder::p_trial = 1;
    fespace = std::make_unique<FiniteElementSpace>(*mesh, &fec);
    config::MaterialData material;
    material.attributes = {1};
    mat_op = std::make_unique<MaterialOperator>(std::vector{material},
                                                config::PeriodicBoundaryData(),
                                                ProblemType::ELECTROSTATIC, *mesh);

    // MakeCartesian3D boundary attributes: 1 (z = 0), 6 (z = 1).
    const int n = fespace->GetTrueVSize(), rank = Mpi::Rank(comm), np = Mpi::Size(comm);
    mfem::Array<int> ess_bdr(mesh->Get().bdr_attributes.Max());
    ess_bdr = 0;
    ess_bdr[0] = ess_bdr[5] = 1;
    fespace->Get().GetEssentialTrueDofs(ess_bdr, ess_tdofs);
    if ((essential == 1 && rank == 1) || (essential == 2 && rank < np - 1))
    {
      ess_tdofs.SetSize(n);
      for (int i = 0; i < n; i++)
      {
        ess_tdofs[i] = i;
      }
    }
    glob_size = n;
    glob_free_size = n - ess_tdofs.Size();
    Mpi::GlobalSum(1, &glob_size, comm);
    Mpi::GlobalSum(1, &glob_free_size, comm);
  }

  std::unique_ptr<Operator> Assemble(double a) const
  {
    MaterialPropertyCoefficient curl(mat_op->MaxCeedAttribute()),
        mass(mat_op->MaxCeedAttribute());
    curl.AddCoefficient(mat_op->GetAttributeToMaterial(), mat_op->GetInvPermeability(), a);
    mass.AddCoefficient(mat_op->GetAttributeToMaterial(), mat_op->GetPermittivityReal(), a);
    BilinearForm form(*fespace);
    form.AddDomainIntegrator<CurlCurlIntegrator>(curl);
    form.AddDomainIntegrator<VectorFEMassIntegrator>(mass);
    return form.Assemble(false);
  }

  std::unique_ptr<Operator> AssembleMass(double b) const
  {
    MaterialPropertyCoefficient mass(mat_op->MaxCeedAttribute());
    mass.AddCoefficient(mat_op->GetAttributeToMaterial(), mat_op->GetPermittivityReal(), b);
    BilinearForm form(*fespace);
    form.AddDomainIntegrator<VectorFEMassIntegrator>(mass);
    return form.Assemble(false);
  }

  std::unique_ptr<ParOperator> Real(double a,
                                    Operator::DiagonalPolicy policy = Operator::DIAG_ONE,
                                    bool eliminate = true) const
  {
    auto A = std::make_unique<ParOperator>(Assemble(a), *fespace);
    if (eliminate)
    {
      A->SetEssentialTrueDofs(ess_tdofs, policy);
    }
    return A;
  }

  std::unique_ptr<ComplexParOperator> Complex(double a, double b) const
  {
    auto A = std::make_unique<ComplexParOperator>(Assemble(a), AssembleMass(b), *fespace);
    A->SetEssentialTrueDofs(ess_tdofs, Operator::DIAG_ONE);
    return A;
  }

  // Largest magnitude of y - x over the eliminated unknowns of all processes.
  double EliminatedDifference(const Vector &x, const Vector &y) const
  {
    x.HostRead();
    y.HostRead();
    double diff = 0.0;
    for (const int i : ess_tdofs)
    {
      diff = std::max(diff, std::abs(y[i] - x[i]));
    }
    Mpi::GlobalMax(1, &diff, comm);
    return diff;
  }
};

// Stands for a sparse direct solver: keeps a copy of the assembled parts it is given, or
// the operator itself if it is not assembled.
template <typename OperType>
class RecordingSolver : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

public:
  const OperType *op = nullptr;
  std::unique_ptr<mfem::HypreParMatrix> Ar, Ai;

  void SetOperator(const OperType &op_) override
  {
    op = &op_;
    Ar.reset();
    Ai.reset();
    if constexpr (std::is_same_v<OperType, ComplexOperator>)
    {
      if (const auto *hAr = dynamic_cast<const mfem::HypreParMatrix *>(op_.Real()))
      {
        Ar = std::make_unique<mfem::HypreParMatrix>(*hAr);
      }
      if (const auto *hAi = dynamic_cast<const mfem::HypreParMatrix *>(op_.Imag()))
      {
        Ai = std::make_unique<mfem::HypreParMatrix>(*hAi);
      }
    }
    else
    {
      if (const auto *hA = dynamic_cast<const mfem::HypreParMatrix *>(&op_))
      {
        Ar = std::make_unique<mfem::HypreParMatrix>(*hA);
      }
    }
  }

  void Mult(const VecType &x, VecType &y) const override { y = x; }
};

}  // namespace

TEST_CASE("FreeDofSolver system of the free unknowns", "[freedof][Serial][Parallel]")
{
  // The solver is given the rows and columns of the free unknowns of the assembled
  // operator, with all of their entries, on every process (also on one without free
  // unknowns), and only for an operator whose parts eliminate the same essential true dofs
  // with a unit diagonal in the real part and a zero diagonal in the imaginary part.
  MPI_Comm comm = Mpi::World();
  const int np = Mpi::Size(comm);
  for (int essential = 0; essential < ((np > 1) ? 3 : 1); essential++)
  {
    INFO("essential " << essential);
    EliminatedTestOperators ops(essential);
    const int n = ops.fespace->GetTrueVSize(), n_free = n - ops.ess_tdofs.Size();
    mfem::Array<int> free_tdofs;
    {
      std::vector<char> ess(n, 0);
      for (const int i : ops.ess_tdofs)
      {
        ess[i] = 1;
      }
      for (int i = 0; i < n; i++)
      {
        if (!ess[i])
        {
          free_tdofs.Append(i);
        }
      }
    }
    REQUIRE(ops.glob_free_size > 0);
    REQUIRE(ops.glob_free_size < ops.glob_size);

    // (A u) restricted to the free unknowns, for u which is x_free on the free unknowns
    // and zero on the eliminated ones, equals A_free x_free.
    auto CheckFreeMatrix =
        [&](const Operator &A, const mfem::HypreParMatrix &A_free, double scale)
    {
      CHECK(A_free.GetGlobalNumRows() == ops.glob_free_size);
      CHECK(A_free.GetGlobalNumCols() == ops.glob_free_size);
      REQUIRE(A_free.Height() == n_free);
      Vector x_free(n_free), y_free(n_free), u(n), v(n), v_free(n_free);
      linalg::SetRandom(comm, x_free);
      u = 0.0;
      u.SetSubVector(free_tdofs, x_free);
      A.Mult(u, v);
      v.GetSubVector(free_tdofs, v_free);
      A_free.Mult(x_free, y_free);
      y_free -= v_free;
      CHECK(linalg::Norml2(comm, y_free) < 1.0e-12 * scale * linalg::Norml2(comm, v_free));
    };

    // Real-valued operator.
    {
      auto recording = std::make_unique<RecordingSolver<Operator>>();
      const auto *record = recording.get();
      FreeDofSolver<Operator> solver(comm, std::move(recording));
      const auto A = ops.Real(1.0);
      const auto nnz = A->ParallelAssemble().NNZ();
      solver.SetOperator(*A);
      CHECK(solver.GetFreeGlobalSize() == ops.glob_free_size);
      CHECK(solver.Height() == n);
      REQUIRE(record->Ar);
      CHECK(record->Ar->NNZ() < nnz);
      CheckFreeMatrix(*A, *record->Ar, 1.0);

      // The solution is the right-hand side on the eliminated unknowns, and what the solver
      // returns on the free ones (here, the right-hand side).
      Vector x(n), y(n);
      linalg::SetRandom(comm, x);
      y = 0.0;
      solver.Mult(x, y);
      y -= x;
      CHECK(linalg::Norml2(comm, y) == 0.0);

      // Operators which are given to the solver as they are: an assembled matrix, an
      // operator without essential true dofs, and one with a zero diagonal.
      const auto hA = ops.Real(1.0)->StealParallelAssemble();
      solver.SetOperator(*hA);
      CHECK(solver.GetFreeGlobalSize() == -1);
      CHECK(record->op == hA.get());
      const auto A_none = ops.Real(1.0, Operator::DIAG_ONE, false);
      solver.SetOperator(*A_none);
      CHECK(solver.GetFreeGlobalSize() == -1);
      CHECK(record->op == A_none.get());
      const auto A_zero = ops.Real(1.0, Operator::DIAG_ZERO);
      solver.SetOperator(*A_zero);
      CHECK(solver.GetFreeGlobalSize() == -1);
      CHECK(record->op == A_zero.get());
      solver.Mult(x, y);
      y -= x;
      CHECK(linalg::Norml2(comm, y) == 0.0);
    }

    // Complex-valued operator.
    {
      auto recording = std::make_unique<RecordingSolver<ComplexOperator>>();
      const auto *record = recording.get();
      FreeDofSolver<ComplexOperator> solver(comm, std::move(recording));
      const auto A = ops.Complex(1.0, 0.5);
      solver.SetOperator(*A);
      CHECK(solver.GetFreeGlobalSize() == ops.glob_free_size);
      REQUIRE((record->Ar && record->Ai));
      CheckFreeMatrix(*A->Real(), *record->Ar, 1.0);
      CheckFreeMatrix(*A->Imag(), *record->Ai, 1.0);
      ComplexVector x(n), y(n);
      linalg::SetRandom(comm, x);
      y = 0.0;
      solver.Mult(x, y);
      y -= x;
      CHECK(linalg::Norml2(comm, y) == 0.0);

      // Without imaginary part.
      const ComplexWrapperOperator A_real(A->Real(), nullptr);
      solver.SetOperator(A_real);
      CHECK(solver.GetFreeGlobalSize() == ops.glob_free_size);
      REQUIRE((record->Ar && !record->Ai));
      CheckFreeMatrix(*A->Real(), *record->Ar, 1.0);

      // Operators which are given to the solver as they are: an assembled imaginary part,
      // an imaginary part with a unit diagonal or with other essential true dofs, and a
      // real part with a zero diagonal.
      const auto Ar = ops.Real(1.0), Ai_one = ops.Real(0.5);
      const auto hAi = ops.Real(0.5, Operator::DIAG_ZERO)->StealParallelAssemble();
      const auto Ar_zero = ops.Real(1.0, Operator::DIAG_ZERO);
      const auto Ai_none = ops.Real(0.5, Operator::DIAG_ZERO, false);
      const std::vector<std::pair<const Operator *, const Operator *>> others = {
          {Ar.get(), hAi.get()},
          {Ar.get(), Ai_one.get()},
          {Ar.get(), Ai_none.get()},
          {Ar_zero.get(), nullptr},
          {nullptr, Ar.get()}};
      for (const auto &[Pr, Pi] : others)
      {
        const ComplexWrapperOperator A_other(Pr, Pi);
        solver.SetOperator(A_other);
        CHECK(solver.GetFreeGlobalSize() == -1);
        CHECK(record->op == &A_other);
      }
    }
  }
}

#if defined(MFEM_USE_STRUMPACK) || defined(MFEM_USE_SUPERLU) || defined(MFEM_USE_MUMPS)

namespace
{

// The sparse direct solvers of this build as they are built for a preconditioner, for a
// real-valued operator.
std::vector<std::pair<std::string, std::function<std::unique_ptr<Solver<Operator>>()>>>
RealSolvers(MPI_Comm comm)
{
  std::vector<std::pair<std::string, std::function<std::unique_ptr<Solver<Operator>>()>>>
      solvers;
#if defined(MFEM_USE_STRUMPACK)
  solvers.emplace_back(
      "STRUMPACK",
      [comm]()
      {
        return std::make_unique<MfemWrapperSolver<Operator>>(
            std::make_unique<StrumpackSolver>(comm, SymbolicFactorization::METIS,
                                              SparseCompression::NONE, 0.0, 1, 16, true, 0),
            false);
      });
#endif
#if defined(MFEM_USE_SUPERLU)
  solvers.emplace_back("SuperLU",
                       [comm]()
                       {
                         return std::make_unique<MfemWrapperSolver<Operator>>(
                             std::make_unique<SuperLUSolver>(
                                 comm, SymbolicFactorization::DEFAULT, false, true, 0),
                             false);
                       });
#endif
#if defined(MFEM_USE_MUMPS)
  solvers.emplace_back("MUMPS",
                       [comm]()
                       {
                         return std::make_unique<MfemWrapperSolver<Operator>>(
                             std::make_unique<MumpsSolver>(comm, MatrixSymmetry::SYMMETRIC,
                                                           SymbolicFactorization::DEFAULT,
                                                           0.0, true, 0),
                             false);
                       });
#endif
  return solvers;
}

// The same for a complex-valued operator: the real-valued solver for the equivalent
// real-valued system of twice the size ("block") and for the sum of the real and imaginary
// parts ("sum"), the solver in complex arithmetic ("complex"), and the solver which chooses
// between the real-valued solver and the one in complex arithmetic ("coarse"), also with
// small entries dropped ("coarse, drop").
std::vector<
    std::pair<std::string, std::function<std::unique_ptr<Solver<ComplexOperator>>()>>>
ComplexSolvers(MPI_Comm comm)
{
  using Factory = std::function<std::unique_ptr<Solver<ComplexOperator>>()>;
  std::vector<std::pair<std::string, Factory>> solvers;
  [[maybe_unused]] auto Add =
      [&](const std::string &name, std::function<std::unique_ptr<mfem::Solver>()> real,
          std::function<std::unique_ptr<Solver<ComplexOperator>>(bool)> complex)
  {
    auto wrapper = [real](bool block, bool drop)
    {
      return [real, block, drop]() -> std::unique_ptr<Solver<ComplexOperator>>
      {
        return std::make_unique<MfemWrapperSolver<ComplexOperator>>(real(), false, block,
                                                                    drop);
      };
    };
    solvers.emplace_back(name + " block", wrapper(true, false));
    solvers.emplace_back(name + " sum", wrapper(false, false));
    solvers.emplace_back(name + " complex", [complex]() { return complex(false); });
    for (bool drop : {false, true})
    {
      solvers.emplace_back(
          name + (drop ? " coarse, drop" : " coarse"),
          [comm, wrapper, complex, drop]() -> std::unique_ptr<Solver<ComplexOperator>>
          {
            return std::make_unique<ComplexCoarseSolver>(
                comm, wrapper(false, drop), [complex, drop]() { return complex(drop); },
                false);
          });
    }
  };
#if defined(MFEM_USE_STRUMPACK)
  Add(
      "STRUMPACK",
      [comm]()
      {
        return std::make_unique<StrumpackSolver>(comm, SymbolicFactorization::METIS,
                                                 SparseCompression::NONE, 0.0, 1, 16, true,
                                                 0);
      },
      [comm](bool drop)
      {
        return std::make_unique<StrumpackComplexSolver>(comm, SymbolicFactorization::METIS,
                                                        SparseCompression::NONE, 0.0, 1, 16,
                                                        drop, true, 0);
      });
#endif
#if defined(MFEM_USE_SUPERLU)
  Add(
      "SuperLU",
      [comm]()
      {
        return std::make_unique<SuperLUSolver>(comm, SymbolicFactorization::DEFAULT, false,
                                               true, 0);
      },
      [comm](bool drop)
      {
        return std::make_unique<SuperLUComplexSolver>(comm, SymbolicFactorization::DEFAULT,
                                                      false, drop, true, 0);
      });
#endif
#if defined(MFEM_USE_MUMPS)
  Add(
      "MUMPS",
      [comm]()
      {
        return std::make_unique<MumpsSolver>(comm, MatrixSymmetry::SYMMETRIC,
                                             SymbolicFactorization::DEFAULT, 0.0, true, 0);
      },
      [comm](bool drop)
      {
        return std::make_unique<MumpsComplexSolver>(comm, MatrixSymmetry::SYMMETRIC,
                                                    SymbolicFactorization::DEFAULT, 0.0,
                                                    drop, true, 0);
      });
#endif
  return solvers;
}

}  // namespace

TEST_CASE("FreeDofSolver sparse direct solvers", "[freedof][Serial][Parallel]")
{
  // Every sparse direct solver returns the same solution, to rounding, for the system of
  // the free unknowns as for the assembled operator with the eliminated unknowns, and the
  // solution at the eliminated unknowns is the right-hand side, exactly. Also for a second
  // operator with the same sparsity pattern (for which the solvers reuse their reordering),
  // and with processes without free unknowns.
  MPI_Comm comm = Mpi::World();
  const int np = Mpi::Size(comm);
  constexpr double tol = 1.0e-12;
  for (int essential = 0; essential < ((np > 1) ? 3 : 1); essential++)
  {
    EliminatedTestOperators ops(essential);
    const int n = ops.fespace->GetTrueVSize();
    for (const auto &[name, make_solver] : RealSolvers(comm))
    {
      INFO("essential " << essential << ", real-valued operator, solver " << name);
      auto reference = make_solver();
      FreeDofSolver<Operator> solver(comm, make_solver());
      Vector x(n), y(n), y_ref(n), r(n);
      linalg::SetRandom(comm, x);
      for (double a : {1.0, 3.0})
      {
        const auto A = ops.Real(a);
        reference->SetOperator(*A);
        y_ref = 0.0;
        reference->Mult(x, y_ref);
        solver.SetOperator(*A);
        CHECK(solver.GetFreeGlobalSize() == ops.glob_free_size);
        y = 0.0;
        solver.Mult(x, y);
        CHECK(ops.EliminatedDifference(x, y) == 0.0);
        A->Mult(y, r);
        r -= x;
        CHECK(linalg::Norml2(comm, r) < tol * linalg::Norml2(comm, x));
        y -= y_ref;
        CHECK(linalg::Norml2(comm, y) < tol * linalg::Norml2(comm, y_ref));
      }
    }
    for (const auto &[name, make_solver] : ComplexSolvers(comm))
    {
      INFO("essential " << essential << ", complex-valued operator, solver " << name);
      auto reference = make_solver();
      FreeDofSolver<ComplexOperator> solver(comm, make_solver());
      ComplexVector x(n), y(n), y_ref(n);
      linalg::SetRandom(comm, x);

      // The third operator has an imaginary part of zeros, for which the solver which
      // chooses factors the real part in real arithmetic.
      const std::vector<std::pair<double, double>> scales = {
          {1.0, 0.5}, {3.0, 0.2}, {1.0, 0.0}};
      for (const auto &[a, b] : scales)
      {
        const auto A = ops.Complex(a, b);
        reference->SetOperator(*A);
        y_ref = 0.0;
        reference->Mult(x, y_ref);
        solver.SetOperator(*A);
        CHECK(solver.GetFreeGlobalSize() == ops.glob_free_size);
        y = 0.0;
        solver.Mult(x, y);
        CHECK(ops.EliminatedDifference(x.Real(), y.Real()) == 0.0);
        CHECK(ops.EliminatedDifference(x.Imag(), y.Imag()) == 0.0);
        y -= y_ref;
        CHECK(linalg::Norml2(comm, y) < tol * linalg::Norml2(comm, y_ref));
      }
    }
  }
}

#endif

}  // namespace palace
