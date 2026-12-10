// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "driver.hpp"
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/solver.hpp"
#include "linalg/strumpack.hpp"
#include "linalg/vector.hpp"
#include "models/laplaceoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/timer.hpp"

#if defined(MFEM_USE_STRUMPACK)

namespace palace
{

namespace
{

namespace fs = std::filesystem;
using json = nlohmann::json;

// The unit cube of tetrahedra (6 x 6 x 6 cells), a dielectric for x < 0.5 and vacuum
// beyond, grounded on z = 0 (MFEM's boundary attribute 1) with a terminal on z = 1 (6).
std::vector<std::unique_ptr<Mesh>> MakeCholeskyMesh(MPI_Comm comm)
{
  auto mesh = mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON);
  mfem::Vector center(3);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, center);
    mesh.SetAttribute(e, (center(0) < 0.5) ? 1 : 2);
  }
  mesh.SetAttributes();
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, mesh)));
  return meshes;
}

json CholeskyConfig(const fs::path &dir, int order, int mg_max_levels = 1)
{
  return {
      {"Problem", {{"Type", "Electrostatic"}, {"Verbose", 0}, {"Output", dir.string()}}},
      {"Model", {{"Mesh", "unused.mesh"}}},
      {"Domains",
       {{"Materials", json::array({{{"Attributes", {1}}, {"Permittivity", 9.8}},
                                   {{"Attributes", {2}}, {"Permittivity", 1.0}}})}}},
      {"Boundaries",
       {{"Ground", {{"Attributes", {1}}}},
        {"Terminal", json::array({{{"Index", 1}, {"Attributes", {6}}}})}}},
      {"Solver",
       {{"Order", order},
        {"Linear",
         {{"Type", "STRUMPACK"},
          {"KSPType", "FGMRES"},
          {"Tol", 1.0e-12},
          {"MaxIts", 100},
          {"MGMaxLevels", mg_max_levels}}}}}};
}

// The STRUMPACK solver which a Krylov solver of the configuration wraps.
const StrumpackSolver &GetStrumpackSolver(const KspSolver &ksp)
{
  const auto *wrapper =
      dynamic_cast<const MfemWrapperSolver<Operator> *>(ksp.GetPreconditioner());
  REQUIRE(wrapper);
  const auto *solver = dynamic_cast<const StrumpackSolver *>(&wrapper->GetSolver());
  REQUIRE(solver);
  return *solver;
}

// Columns of pseudo-random right-hand sides of the size of the matrix rows of this process.
std::vector<Vector> RightHandSides(int size, int num_rhs)
{
  std::vector<Vector> B(num_rhs);
  for (int k = 0; k < num_rhs; k++)
  {
    B[k].SetSize(size);
    for (int i = 0; i < size; i++)
    {
      B[k](i) = std::sin(0.37 * (Mpi::Rank(Mpi::World()) + 1) * (i + 1) + 0.71 * (k + 1));
    }
  }
  return B;
}

// The largest relative difference of the columns of X to the columns of X_ref.
double MaxRelativeDifference(const std::vector<Vector> &X, const std::vector<Vector> &X_ref)
{
  double diff_max = 0.0;
  for (std::size_t k = 0; k < X.size(); k++)
  {
    Vector diff(X[k]);
    diff -= X_ref[k];
    diff_max = std::max(diff_max, linalg::Norml2(Mpi::World(), diff) /
                                      linalg::Norml2(Mpi::World(), X_ref[k]));
  }
  return diff_max;
}

// The solutions of the columns of B by the solver, one by one (Mult) or all at once
// (ArrayMult, as in the block solve of the electrostatic sources).
std::vector<Vector> Solve(const mfem::Solver &solver, const std::vector<Vector> &B,
                          bool by_array)
{
  std::vector<Vector> X(B.size());
  mfem::Array<const Vector *> b(static_cast<int>(B.size()));
  mfem::Array<Vector *> x(static_cast<int>(B.size()));
  for (std::size_t k = 0; k < B.size(); k++)
  {
    X[k].SetSize(B[k].Size());
    X[k] = 0.0;
    b[k] = &B[k];
    x[k] = &X[k];
  }
  if (by_array)
  {
    solver.ArrayMult(b, x);
  }
  else
  {
    for (std::size_t k = 0; k < B.size(); k++)
    {
      solver.Mult(B[k], X[k]);
    }
  }
  return X;
}

// Scale the diagonal entries of the given local rows of A.
void ScaleDiagonal(mfem::HypreParMatrix &A, double factor, const std::vector<int> &rows)
{
  A.HostReadWrite();
  hypre_CSRMatrix *diag = hypre_ParCSRMatrixDiag(static_cast<hypre_ParCSRMatrix *>(A));
  const HYPRE_Int *I = hypre_CSRMatrixI(diag), *J = hypre_CSRMatrixJ(diag);
  HYPRE_Real *a = hypre_CSRMatrixData(diag);
  for (const int i : rows)
  {
    for (HYPRE_Int k = I[i]; k < I[i + 1]; k++)
    {
      if (J[k] == i)
      {
        a[k] *= factor;
      }
    }
  }
}

// The local true dof of the mesh vertex nearest to p, on the process which owns it (none on
// the others).
std::vector<int> NearestVertexTrueDof(const FiniteElementSpace &fespace,
                                      const std::array<double, 3> &p)
{
  const auto &fes = fespace.Get();
  const auto &mesh = *fes.GetParMesh();
  MPI_Comm comm = fes.GetComm();
  struct
  {
    double distance;
    int rank;
  } local{std::numeric_limits<double>::max(), Mpi::Rank(comm)}, nearest;
  int tdof = -1;
  mfem::Array<int> dofs;
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    fes.GetVertexDofs(v, dofs);
    const int t = fes.GetLocalTDofNumber(dofs[0]);
    const double *x = mesh.GetVertex(v);
    const double d = std::hypot(x[0] - p[0], x[1] - p[1], x[2] - p[2]);
    if (t >= 0 && d < local.distance)
    {
      local.distance = d;
      tdof = t;
    }
  }
  MPI_Allreduce(&local, &nearest, 1, MPI_DOUBLE_INT, MPI_MINLOC, comm);
  return (nearest.rank == local.rank) ? std::vector<int>{tdof} : std::vector<int>{};
}

// The configuration and the stiffness matrix of its electrostatic problem (the operator
// keeps references to the configuration and meshes).
struct CholeskyCase
{
  std::unique_ptr<IoData> iodata;
  std::vector<std::unique_ptr<Mesh>> meshes;
  std::unique_ptr<LaplaceOperator> laplace_op;
  std::unique_ptr<Operator> K;
};

CholeskyCase MakeCholeskyCase(const fs::path &dir, int order, int mg_max_levels = 1)
{
  CholeskyCase c;
  c.iodata = std::make_unique<IoData>(CholeskyConfig(dir, order, mg_max_levels), false);
  c.meshes = MakeCholeskyMesh(Mpi::World());
  c.laplace_op = std::make_unique<LaplaceOperator>(*c.iodata, c.meshes);
  c.K = c.laplace_op->GetStiffnessMatrix();
  return c;
}

// The Krylov solvers of the case: as an electrostatic problem chooses it (Cholesky, the
// matrix is symmetric positive definite), and with the matrix taken as only symmetric
// (LU).
KspSolver MakeCholeskyKsp(const CholeskyCase &c)
{
  return KspSolver(*c.iodata, c.laplace_op->GetH1Spaces());
}

KspSolver MakeLUKsp(const CholeskyCase &c)
{
  return KspSolver(c.iodata->solver.linear, MatrixSymmetry::SYMMETRIC,
                   c.iodata->problem.verbose, c.laplace_op->GetH1Spaces());
}

}  // namespace

TEST_CASE_METHOD(test::SharedTempDir, "STRUMPACK Cholesky fronts solve as LU",
                 "[strumpackcholesky][Serial][Parallel]")
{
  // The electrostatic matrix at Orders 1 to 4, factored by Cholesky as the electrostatic
  // problem chooses and by LU, one right-hand side at a time and seven at once: the
  // solutions agree to round-off, every front is factored by Cholesky. With two or more
  // processes the fronts at the top of the elimination tree are distributed over them
  // (STRUMPACK's proportional mapping).
  const int order = GENERATE(1, 2, 3, 4);
  CAPTURE(order);
  const auto c = MakeCholeskyCase(temp_dir, order);
  auto ksp_lu = MakeLUKsp(c), ksp_chol = MakeCholeskyKsp(c);
  ksp_lu.SetOperators(*c.K, *c.K);
  ksp_chol.SetOperators(*c.K, *c.K);
  const auto &lu = GetStrumpackSolver(ksp_lu), &chol = GetStrumpackSolver(ksp_chol);
  const auto B = RightHandSides(c.K->Height(), 7);
  std::vector<Vector> X_lu, X_chol, X_chol_array;
  const auto output = test::CaptureStdout(
      [&]
      {
        X_lu = Solve(lu, B, false);
        X_chol = Solve(chol, B, false);
        X_chol_array = Solve(chol, B, true);
      });
  std::size_t n, n_lu;
  chol.GetCholeskyFronts(n, n_lu);
  CHECK(n > 0);
  CHECK(n_lu == 0);
  lu.GetCholeskyFronts(n, n_lu);
  CHECK(n == 0);
  CHECK(MaxRelativeDifference(X_chol, X_lu) <= 1.0e-12);
  CHECK(MaxRelativeDifference(X_chol_array, X_lu) <= 1.0e-12);
  CHECK(output.find("not positive definite") == std::string::npos);
}

TEST_CASE_METHOD(test::SharedTempDir, "STRUMPACK Cholesky fronts as the coarse solver",
                 "[strumpackcholesky][Serial][Parallel]")
{
  // p-multigrid at Order 2, STRUMPACK the solver of its Order 1 level: FGMRES converges to
  // the same solution with the Cholesky fronts as with LU.
  const auto c = MakeCholeskyCase(temp_dir, 2, 2);
  auto ksp_lu = MakeLUKsp(c), ksp_chol = MakeCholeskyKsp(c);
  ksp_lu.SetOperators(*c.K, *c.K);
  ksp_chol.SetOperators(*c.K, *c.K);
  const auto B = RightHandSides(c.K->Height(), 1);
  Vector x_lu(B[0].Size()), x_chol(B[0].Size());
  x_lu = 0.0;
  x_chol = 0.0;
  ksp_lu.Mult(B[0], x_lu);
  ksp_chol.Mult(B[0], x_chol);
  CHECK(ksp_lu.GetConverged());
  CHECK(ksp_chol.GetConverged());
  CHECK(MaxRelativeDifference({x_chol}, {x_lu}) <= 1.0e-8);
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "STRUMPACK Cholesky fronts fall back to LU where not positive definite",
                 "[strumpackcholesky][Serial][Parallel]")
{
  // The electrostatic matrix at Order 2 with one diagonal entry made negative (a rank-one
  // change: exactly one negative eigenvalue, so exactly the front of that unknown, far
  // below the root, is not positive definite while its ancestors are), and with the whole
  // diagonal halved (indefinite: several fronts). Those fronts are factored by LU, Palace's
  // log says how many, and the solutions are those of LU.
  const bool local = GENERATE(true, false);
  CAPTURE(local);
  MPI_Comm comm = Mpi::World();
  const auto c = MakeCholeskyCase(temp_dir, 2);
  const auto &K = dynamic_cast<const ParOperator &>(
      dynamic_cast<const MultigridOperator &>(*c.K).GetFinestOperator());
  mfem::HypreParMatrix A(K.ParallelAssemble());
  std::vector<int> rows(local ? 0 : A.Height());
  std::iota(rows.begin(), rows.end(), 0);
  if (local)
  {
    // a vertex away from the middle planes, where the top separators lie
    rows = NearestVertexTrueDof(c.laplace_op->GetH1Space(), {0.9, 0.9, 0.2});
  }
  ScaleDiagonal(A, local ? -9.0 : 0.5, rows);
  StrumpackSolver lu(comm, SymbolicFactorization::DEFAULT, SparseCompression::NONE, 0.0, 1,
                     0, false, 0),
      chol(comm, SymbolicFactorization::DEFAULT, SparseCompression::NONE, 0.0, 1, 0, false,
           0, true, true, true);
  lu.SetOperator(A);
  chol.SetOperator(A);
  const auto B = RightHandSides(A.Height(), 3);
  const auto X_lu = Solve(lu, B, false);
  std::vector<Vector> X_chol;
  const auto output = test::CaptureStdout([&] { X_chol = Solve(chol, B, true); });
  std::size_t n, n_lu;
  chol.GetCholeskyFronts(n, n_lu);
  CHECK(n_lu >= 1);
  CHECK(n_lu < n);
  if (local)
  {
    CHECK(n_lu == 1);
  }
  if (Mpi::Root(comm))
  {
    CHECK(output.find(fmt::format(" STRUMPACK: {:d} of the {:d} fronts were not positive "
                                  "definite and were factored by LU",
                                  n_lu, n)) != std::string::npos);
  }
  CHECK(MaxRelativeDifference(X_chol, X_lu) <= (local ? 1.0e-12 : 1.0e-10));
}

TEST_CASE_METHOD(test::SharedTempDir, "STRUMPACK Cholesky fronts store the factor once",
                 "[strumpackcholesky][Serial][Parallel]")
{
  // STRUMPACK's count of the factors' nonzeros (the blocks the fronts store): a Cholesky
  // front stores ds^2 + ds du and an LU front ds^2 + 2 ds du (ds, du: the sizes of its
  // separator and of its update block; the ds of the n fronts add up to the size N). On
  // the electrostatic matrix at Order 2 (no front by LU) the count is below LU's by the
  // sum of ds du, and 2 nnz - nnz_lu, the sum of ds^2, is at least N^2 / n. Negated
  // (negative definite), every front is factored by LU, with two or more processes the
  // distributed fronts at the top of the tree among them, and the counts are equal.
  struct Probe : public StrumpackSolver
  {
    using StrumpackSolver::StrumpackSolver;
    long long FactorNonzeros() const { return this->solver_->factor_nonzeros(); }
  };
  const bool negative = GENERATE(false, true);
  CAPTURE(negative);
  MPI_Comm comm = Mpi::World();
  const auto c = MakeCholeskyCase(temp_dir, 2);
  const auto &K = dynamic_cast<const ParOperator &>(
      dynamic_cast<const MultigridOperator &>(*c.K).GetFinestOperator());
  mfem::HypreParMatrix A(K.ParallelAssemble());
  if (negative)
  {
    A *= -1.0;
  }
  Probe lu(comm, SymbolicFactorization::DEFAULT, SparseCompression::NONE, 0.0, 1, 0, false,
           0),
      chol(comm, SymbolicFactorization::DEFAULT, SparseCompression::NONE, 0.0, 1, 0, false,
           0, true, false, true);
  lu.SetOperator(A);
  chol.SetOperator(A);
  const auto B = RightHandSides(A.Height(), 1);
  const auto X_lu = Solve(lu, B, false);
  std::vector<Vector> X_chol;
  const auto output = test::CaptureStdout([&] { X_chol = Solve(chol, B, false); });
  std::size_t n, n_lu;
  chol.GetCholeskyFronts(n, n_lu);
  const long long nnz = chol.FactorNonzeros(), nnz_lu = lu.FactorNonzeros(),
                  N = A.GetGlobalNumRows();
  CHECK(n > 0);
  if (negative)
  {
    CHECK(n_lu == n);
    CHECK(nnz == nnz_lu);
  }
  else
  {
    CHECK(n_lu == 0);
    CHECK(nnz < nnz_lu);
    CHECK((2 * nnz - nnz_lu) * static_cast<long long>(n) >= N * N);
  }
  CHECK((output.find("not positive definite") != std::string::npos) ==
        (negative && Mpi::Root(comm)));
  CHECK(MaxRelativeDifference(X_chol, X_lu) <= 1.0e-12);
}

TEST_CASE("STRUMPACK Cholesky fronts only when asked", "[strumpackcholesky][Serial]")
{
  // Unless the solver is asked for the Cholesky fronts, STRUMPACK is given no symmetric or
  // positive definite option.
  struct Probe : public StrumpackSolver
  {
    using StrumpackSolver::StrumpackSolver;
    const auto &Options() const { return this->solver_->options(); }
  };
  MPI_Comm comm = Mpi::World();
  const Probe by_default(comm, SymbolicFactorization::DEFAULT, SparseCompression::NONE, 0.0,
                         1, 0, false, 0),
      asked(comm, SymbolicFactorization::DEFAULT, SparseCompression::NONE, 0.0, 1, 0, false,
            0, true, true, true);
  CHECK_FALSE(by_default.Options().use_symmetric());
  CHECK_FALSE(by_default.Options().use_positive_definite());
  CHECK(asked.Options().use_symmetric());
  CHECK(asked.Options().use_positive_definite());
  CHECK(StrumpackHasCholeskyFronts());
}

TEST_CASE("STRUMPACK Cholesky fronts chosen by the problem type",
          "[strumpackcholesky][Serial]")
{
  // Not a configuration key: the dense fronts of STRUMPACK are factored by Cholesky for the
  // symmetric positive definite matrices of electrostatic and transient problems, when they
  // are not compressed. The other problem types keep the LU fronts: the curl-curl matrix of
  // a magnetostatic problem is only semi-definite, and the shifted preconditioner matrix of
  // an eigenmode or driven problem gains nothing.
  auto Cholesky = [](const std::string &type, json linear)
  {
    linear["Type"] = "STRUMPACK";
    json config = {{"Problem", {{"Type", type}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Linear", linear}}}};
    // the sections which the schema requires of these problem types
    const std::map<std::string, json> sections = {
        {"Transient", {{"Excitation", "Sinusoidal"}, {"MaxTime", 1.0}, {"TimeStep", 0.1}}},
        {"Eigenmode", {{"Target", 1.0}}},
        {"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}},
        {"BoundaryMode", {{"Freq", 1.0}}}};
    if (const auto it = sections.find(type); it != sections.end())
    {
      config["Solver"][type] = it->second;
    }
    return IoData(config, false).solver.linear.strumpack_cholesky;
  };
  CHECK(Cholesky("Electrostatic", json::object()));
  CHECK(Cholesky("Transient", json::object()));
  for (const auto *type : {"Magnetostatic", "Eigenmode", "Driven", "BoundaryMode"})
  {
    CAPTURE(type);
    CHECK_FALSE(Cholesky(type, json::object()));
    CHECK_FALSE(Cholesky(type, {{"PCMatShifted", true}}));
  }
  for (const auto *compression : {"BLR", "HSS"})
  {
    CAPTURE(compression);
    CHECK_FALSE(Cholesky("Electrostatic", {{"STRUMPACKCompressionType", compression}}));
  }
}

TEST_CASE_METHOD(test::SharedTempDir, "STRUMPACK Cholesky fronts in a transient run",
                 "[strumpackcholesky][Serial][Parallel]")
{
  // The time operator gives STRUMPACK its matrix as symmetric positive definite (the mass
  // term makes it definite), so a transient run factors the fronts by Cholesky: here three
  // steps of the generalized-alpha integrator, one factorization, and the log says so once.
  // A lumped port on the face z = 0 of the unit cube (MFEM's boundary attribute 1) drives
  // it against the metal face z = 1 (attribute 6).
  MPI_Comm comm = Mpi::World();
  const auto mesh_file = temp_dir / "transient.mesh";
  if (Mpi::Root(comm))
  {
    std::ofstream file(mesh_file);
    mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0)
        .Print(file);
  }
  Mpi::Barrier(comm);
  const json port = {{"Index", 1},
                     {"Attributes", {1}},
                     {"R", 50.0},
                     {"Direction", "+X"},
                     {"Excitation", true}};
  const json transient = {{"Type", "GeneralizedAlpha"},
                          {"Excitation", "Sinusoidal"},
                          {"ExcitationFreq", 10.0},
                          {"MaxTime", 0.03},
                          {"TimeStep", 0.01}};
  json config = {
      {"Problem",
       {{"Type", "Transient"},
        {"Verbose", 2},
        {"Output", (temp_dir / "transient").string()}}},
      {"Model", {{"Mesh", mesh_file.string()}, {"L0", 1.0e-3}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}, {"Permittivity", 2.0}}}}}},
      {"Boundaries", {{"PEC", {{"Attributes", {6}}}}, {"LumpedPort", {port}}}},
      {"Solver",
       {{"Order", 1}, {"Transient", transient}, {"Linear", {{"Type", "STRUMPACK"}}}}}};
  IoData iodata(config, false);
  MakeOutputFolder(iodata, comm);
  BlockTimer::Reset();
  const auto output =
      test::CaptureStdout([&] { Run(iodata, comm, utils::ConfigureOmp()); });
  CHECK(output.find("not positive definite") == std::string::npos);
  REQUIRE(test::StrumpackCholeskyFronts(output, comm) > 0);
}

}  // namespace palace

#endif
