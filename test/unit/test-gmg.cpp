// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <memory>
#include <numbers>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "fem/mesh.hpp"
#include "linalg/distrelaxation.hpp"
#include "linalg/gmg.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"
#include "models/laplaceoperator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/units.hpp"

namespace palace
{

namespace
{

// Linear solver whose preconditioner can be applied on its own.
template <OperatorType OperType>
class InspectableKspSolver : public BaseKspSolver<OperType>
{
public:
  using BaseKspSolver<OperType>::BaseKspSolver;

  Solver<OperType> &GetPreconditioner() { return *this->pc; }
};

// An electrostatic problem on the unit cube at order 3, so with p-multigrid, solved with
// GMRES.
struct ElectrostaticProblem
{
  Units units;
  IoData iodata;
  std::vector<std::unique_ptr<Mesh>> mesh;
  std::unique_ptr<LaplaceOperator> laplace_op;
  std::unique_ptr<Operator> K;

  ElectrostaticProblem(MultigridCycle cycle, bool cheby_4th = true, int smooth_order = -1)
    : units(1.0, 1.0), iodata(units)
  {
    auto smesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON, 1.0, 1.0, 1.0));
    iodata.model.Lc = 1.0;
    iodata.problem.type = ProblemType::ELECTROSTATIC;
    iodata.domains.materials.emplace_back().attributes = {1};
    for (int i = 0; i < smesh->bdr_attributes.Size(); i++)
    {
      iodata.boundaries.pec.attributes.push_back(smesh->bdr_attributes[i]);
    }
    iodata.solver.order = 3;
    iodata.solver.linear.krylov_solver = KrylovSolver::GMRES;
    iodata.solver.linear.mg_cycle = cycle;
    iodata.solver.linear.mg_smooth_cheby_4th = cheby_4th;
    iodata.solver.linear.mg_smooth_order = smooth_order;
    iodata.solver.linear.tol = 1.0e-10;
    iodata.NondimensionalizeInputs(smesh);
    iodata.CheckConfiguration();
    mesh.push_back(
        std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), *smesh)));
    laplace_op = std::make_unique<LaplaceOperator>(iodata, mesh);
    K = laplace_op->GetStiffnessMatrix();
  }
};

// The shifted operator K - σ M of an eigenmode problem in a PEC cube, at order 2 by
// default, so with p-multigrid and distributive relaxation smoothing, and by default below
// the first eigenvalue 2π².
struct ShiftedMaxwellProblem
{
  Units units;
  IoData iodata;
  std::vector<std::unique_ptr<Mesh>> mesh;
  std::unique_ptr<SpaceOperator> space_op;
  std::unique_ptr<ComplexOperator> K, C, M, A, P;

  ShiftedMaxwellProblem(MultigridCycle cycle, int smooth_order = -1, int smooth_it = 1,
                        int order = 2, double target = 3.0)
    : ShiftedMaxwellProblem(target,
                            [=](IoData &iodata)
                            {
                              iodata.solver.order = order;
                              iodata.solver.linear.mg_cycle = cycle;
                              iodata.solver.linear.mg_smooth_order = smooth_order;
                              iodata.solver.linear.mg_smooth_it = smooth_it;
                            })
  {
  }

  ShiftedMaxwellProblem(double target, const std::function<void(IoData &)> &configure,
                        int n = 4, mfem::Element::Type type = mfem::Element::HEXAHEDRON)
    : units(1.0, 1.0), iodata(units)
  {
    using namespace std::complex_literals;
    auto smesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(n, n, n, type, 1.0, 1.0, 1.0));
    iodata.model.Lc = 1.0;
    iodata.problem.type = ProblemType::EIGENMODE;
    iodata.domains.materials.emplace_back().attributes = {1};
    for (int i = 0; i < smesh->bdr_attributes.Size(); i++)
    {
      iodata.boundaries.pec.attributes.push_back(smesh->bdr_attributes[i]);
    }
    iodata.solver.order = 2;
    iodata.solver.linear.krylov_solver = KrylovSolver::GMRES;
    iodata.solver.linear.tol = 1.0e-10;
    configure(iodata);
    iodata.NondimensionalizeInputs(smesh);
    iodata.CheckConfiguration();
    mesh.push_back(
        std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), *smesh)));
    space_op = std::make_unique<SpaceOperator>(iodata, mesh);
    K = space_op->GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ONE);
    C = space_op->GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    M = space_op->GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    A = space_op->GetSystemMatrix(1.0 + 0.0i, 1i * target, -target * target + 0.0i, K.get(),
                                  C.get(), M.get());
    P = space_op->GetPreconditionerMatrix<ComplexOperator>(
        1.0 + 0.0i, 1i * target, -target * target + 0.0i, target + 0.0i);
  }
};

// Relative difference of two vectors.
template <typename VecType>
double RelativeDifference(MPI_Comm comm, const VecType &x, const VecType &y)
{
  VecType d(x);
  d -= y;
  return linalg::Norml2(comm, d) / linalg::Norml2(comm, y);
}

}  // namespace

TEST_CASE("Geometric multigrid one-sided V-cycle smoothing orders", "[gmg][Serial]")
{
  // With the default smoothing order of symmetric V-cycles, max(2 p, 4) for the finest
  // order p, one-sided V-cycles smooth each level at twice its own default order, max(4
  // p_l, 8).
  using V = std::vector<int>;
  CHECK(GetOneSidedSmoothOrders({1, 2, 4}, 8) == V{8, 8, 16});
  CHECK(GetOneSidedSmoothOrders({1, 2, 3}, 6) == V{8, 8, 12});
  CHECK(GetOneSidedSmoothOrders({1, 1, 2}, 4) == V{8, 8, 8});
  CHECK(GetOneSidedSmoothOrders({1, 1}, 4) == V{8, 8});

  // With another smoothing order, twice it scaled by the default order of each level
  // relative to that of the finest level, rounded up.
  CHECK(GetOneSidedSmoothOrders({1, 2, 4}, 6) == V{6, 6, 12});
  CHECK(GetOneSidedSmoothOrders({1, 2, 4}, 12) == V{12, 12, 24});
  CHECK(GetOneSidedSmoothOrders({1, 2, 4}, 16) == V{16, 16, 32});
  CHECK(GetOneSidedSmoothOrders({1, 2, 3}, 5) == V{8, 8, 10});
  CHECK(GetOneSidedSmoothOrders({1, 2, 3}, 3) == V{4, 4, 6});

  // From a space hierarchy: the levels of the electrostatic problem at order 3 have lower
  // orders below the finest one.
  ElectrostaticProblem problem(MultigridCycle::ONE_SIDED);
  const auto &spaces = problem.laplace_op->GetH1Spaces();
  V level_orders;
  for (std::size_t l = 0; l < spaces.GetNumLevels(); l++)
  {
    level_orders.push_back(spaces.GetFESpaceAtLevel(l).GetMaxElementOrder());
  }
  REQUIRE(level_orders.back() == 3);
  REQUIRE(level_orders.front() < 3);
  CHECK(GetOneSidedSmoothOrders(spaces, 6) == GetOneSidedSmoothOrders(level_orders, 6));
  CHECK(GetOneSidedSmoothOrders(spaces, 6).back() == 12);
}

TEST_CASE("Geometric multigrid smoothing work", "[gmg][Serial][Parallel]")
{
  // The smoothing work of a V-cycle is the smoothing order times the number of unknowns,
  // summed over the levels above the coarsest one, with pre- and post-smoothing for
  // symmetric V-cycles. At order 3, one-sided V-cycles smooth the order 2 level at order 8
  // instead of 6 + 6, so they do less work.
  ElectrostaticProblem problem(MultigridCycle::AUTO);
  auto &spaces = problem.laplace_op->GetH1Spaces();
  const int smooth_order = problem.iodata.solver.linear.mg_smooth_order;
  REQUIRE(smooth_order == 6);
  InspectableKspSolver<Operator> ksp(problem.iodata, spaces);
  ksp.SetOperators(*problem.K, *problem.K);
  const auto &gmg =
      dynamic_cast<GeometricMultigridSolver<Operator> &>(ksp.GetPreconditioner());
  const auto one_sided_orders = GetOneSidedSmoothOrders(spaces, smooth_order);
  double work_symmetric = 0.0, work_one_sided = 0.0;
  for (std::size_t l = 1; l < spaces.GetNumLevels(); l++)
  {
    const double n = static_cast<double>(spaces.GetFESpaceAtLevel(l).GlobalTrueVSize());
    work_symmetric += 2 * smooth_order * n;
    work_one_sided += one_sided_orders[l] * n;
  }
  REQUIRE(spaces.GetNumLevels() == 3);
  CHECK(gmg.GetSmoothingWork(false) == work_symmetric);
  CHECK(gmg.GetSmoothingWork(true) == work_one_sided);
  CHECK(work_one_sided < work_symmetric);
}

TEST_CASE("Geometric multigrid one-sided V-cycles", "[gmg][Serial][Parallel][GPU]")
{
  // One-sided V-cycles, with twice the smoothing order, make a nonsymmetric preconditioner
  // for the electrostatic problem, with which GMRES converges as with symmetric V-cycles.
  MPI_Comm comm = Mpi::World();
  for (bool one_sided : {false, true})
  {
    CAPTURE(one_sided);
    ElectrostaticProblem problem(one_sided ? MultigridCycle::ONE_SIDED
                                           : MultigridCycle::SYMMETRIC);
    REQUIRE(problem.iodata.solver.linear.mg_smooth_order == 6);
    REQUIRE(problem.laplace_op->GetH1Spaces().GetNumLevels() > 1);
    const auto &K = *problem.K;
    InspectableKspSolver<Operator> ksp(problem.iodata, problem.laplace_op->GetH1Spaces());
    ksp.SetOperators(K, K);

    // (y, B x) = (x, B y) only for symmetric V-cycles. The strong smoothers of this small
    // problem leave little asymmetry to the one-sided ones.
    const int n = K.Height();
    Vector x(n), y(n), Bx(n), By(n), r(n);
    for (auto *v : {&x, &y, &Bx, &By, &r})
    {
      v->UseDevice(true);
    }
    linalg::SetRandom(comm, x, 1);
    linalg::SetRandom(comm, y, 2);
    const auto &pc = ksp.GetPreconditioner();
    pc.Mult(x, Bx);
    pc.Mult(y, By);
    const double asymmetry = std::abs(linalg::Dot(comm, y, Bx) - linalg::Dot(comm, x, By)) /
                             (linalg::Norml2(comm, y) * linalg::Norml2(comm, Bx));
    if (one_sided)
    {
      CHECK(asymmetry > 1.0e-9);
    }
    else
    {
      CHECK(asymmetry < 1.0e-12);
    }

    // GMRES converges to the solution of K u = x.
    Vector u(n);
    u.UseDevice(true);
    u = 0.0;
    ksp.Mult(x, u);
    CHECK(ksp.GetConverged());
    K.Mult(u, r);
    r -= x;
    CHECK(linalg::Norml2(comm, r) <= 1.0e-8 * linalg::Norml2(comm, x));
  }
}

TEST_CASE("Geometric multigrid one-sided V-cycles with distributive relaxation",
          "[gmg][Serial][Parallel][GPU]")
{
  // The smoother of the shifted Maxwell problem splits into the auxiliary space correction
  // of its last iteration and the rest, which one-sided V-cycles apply after and before the
  // coarse-grid correction. GMRES converges with one-sided V-cycles with one or two
  // smoothing iterations.
  MPI_Comm comm = Mpi::World();
  for (int smooth_it : {1, 2})
  {
    CAPTURE(smooth_it);
    ShiftedMaxwellProblem problem(MultigridCycle::ONE_SIDED, -1, smooth_it);
    REQUIRE(problem.iodata.solver.linear.mg_smooth_aux == 1);
    const auto &space_op = *problem.space_op;
    REQUIRE(space_op.GetNDSpaces().GetNumLevels() > 1);
    const auto &A = *problem.A;

    // Mult2 is MultExceptLastAuxiliary2 followed by MultAuxiliary2.
    const auto &mg_op = dynamic_cast<const ComplexMultigridOperator &>(*problem.P);
    DistRelaxationSmoother<ComplexOperator> B(
        comm, space_op.GetGradMatrix(), smooth_it, 1,
        2 * problem.iodata.solver.linear.mg_smooth_order, 1.0, 0.0, true);
    B.SetOperators(mg_op.GetFinestOperator(), mg_op.GetFinestAuxiliaryOperator());
    B.SetInitialGuess(false);
    const int n = A.Height();
    ComplexVector x(n), y(n), z(n), r(n);
    for (auto *v : {&x, &y, &z, &r})
    {
      v->UseDevice(true);
    }
    linalg::SetRandom(comm, x, 1);
    B.Mult2(x, y, r);
    B.MultExceptLastAuxiliary2(x, z, r);
    z -= y;
    CHECK(linalg::Norml2(comm, z) > 1.0e-3 * linalg::Norml2(comm, y));
    z += y;
    B.MultAuxiliary2(x, z, r);
    z -= y;
    CHECK(linalg::Norml2(comm, z) <= 1.0e-12 * linalg::Norml2(comm, y));

    // GMRES converges to the solution of A u = x, in 9 iterations with one smoothing
    // iteration (50 without the auxiliary space correction).
    ComplexKspSolver ksp(problem.iodata, problem.space_op->GetNDSpaces(),
                         &problem.space_op->GetH1Spaces());
    ksp.SetOperators(A, *problem.P);
    ComplexVector u(n);
    u.UseDevice(true);
    u = 0.0;
    ksp.Mult(x, u);
    CHECK(ksp.GetConverged());
    CHECK(ksp.NumTotalMultIterations() <= 20);
    A.Mult(u, r);
    r -= x;
    CHECK(linalg::Norml2(comm, r) <= 1.0e-8 * linalg::Norml2(comm, x));
  }
}

TEST_CASE("Geometric multigrid with a Floquet wave vector", "[gmg][Serial][Parallel][GPU]")
{
  // The Floquet terms of a wave vector k are a gauge transformation of the fields of a PEC
  // cavity, so the iterations should depend little on k. At |k| = ω, the auxiliary space
  // correction along ∇φ with the Floquet mass term is singular, and beyond √2 ω the one
  // without that term amplifies the error. The sparse direct and AMS coarse solves are
  // real-valued. The solutions are checked too: with a nearly singular preconditioner, the
  // stopping test of GMRES passes for wrong ones.
  using namespace std::complex_literals;
  MPI_Comm comm = Mpi::World();
  constexpr double target = 1.0;
  const auto type = GENERATE(LinearSolver::DEFAULT, LinearSolver::AMS);
  const auto k_max_it =
      GENERATE(std::pair{0.0, 12}, std::pair{1.0, 16}, std::pair{2.0, 45});
  CAPTURE(type, k_max_it.first);
  ShiftedMaxwellProblem problem(
      target,
      [&](IoData &iodata)
      {
        const double k = k_max_it.first / std::sqrt(1.34);
        iodata.boundaries.periodic.wave_vector = {k, 0.5 * k, 0.3 * k};
        iodata.solver.order = 3;
        iodata.solver.linear.type = type;
        iodata.solver.linear.pc_mat_shifted = 0;
        iodata.solver.linear.mg_cycle = MultigridCycle::SYMMETRIC;
      },
      2, mfem::Element::TETRAHEDRON);
  auto &nd_spaces = problem.space_op->GetNDSpaces();
  auto &h1_spaces = problem.space_op->GetH1Spaces();
  ComplexKspSolver ksp(problem.iodata, nd_spaces, &h1_spaces);
  ksp.SetOperators(*problem.A, *problem.P);
  ComplexVector b(problem.A->Height()), x(problem.A->Height()), r(problem.A->Height());
  for (auto *v : {&b, &x, &r})
  {
    v->UseDevice(true);
  }
  linalg::SetRandom(comm, b, 1);
  x = 0.0;
  ksp.Mult(b, x);
  CHECK(ksp.GetConverged());
  CHECK(ksp.NumTotalMultIterations() <= k_max_it.second);
  problem.A->Mult(x, r);
  CHECK(RelativeDifference(comm, r, b) <= 1.0e-7);
}

TEST_CASE("Shifted gradients of a Floquet wave vector", "[gmg][Serial][Parallel][GPU]")
{
  using namespace std::complex_literals;
  MPI_Comm comm = Mpi::World();
  SECTION("Kernel of the curl terms")
  {
    // On the gradients (∇ - ik) φ of the auxiliary space smoothers, all of the curl terms
    // of the stiffness matrix vanish up to the interpolation error of k φ. On ∇φ, the
    // Floquet mass term remains (and with the opposite sign of k, four times that term).
    ShiftedMaxwellProblem problem(
        3.0,
        [](IoData &iodata)
        {
          iodata.boundaries.periodic.wave_vector = {1.0, 2.0, -1.5};
          iodata.solver.order = 3;
        },
        3, mfem::Element::TETRAHEDRON);
    const auto &P = dynamic_cast<const ComplexMultigridOperator &>(*problem.P);
    const Operator *Pi = P.GetGradientShift(P.GetNumLevels() - 1);
    REQUIRE(Pi);
    mfem::FunctionCoefficient phi_func(
        [](const mfem::Vector &x)
        {
          return std::sin(std::numbers::pi * x(0)) * std::sin(std::numbers::pi * x(1)) *
                 std::sin(std::numbers::pi * x(2));
        });
    auto &h1_fespace = problem.space_op->GetH1Space();
    mfem::ParGridFunction phi_gf(&h1_fespace.Get());
    phi_gf.ProjectCoefficient(phi_func);
    Vector phi(h1_fespace.GetTrueVSize());
    phi.UseDevice(true);
    phi_gf.ParallelProject(phi);
    ComplexVector y(problem.K->Height()), Ky(problem.K->Height());
    y.UseDevice(true);
    Ky.UseDevice(true);
    auto Energy = [&]()
    {
      problem.K->Mult(y, Ky);
      return std::real(linalg::Dot(comm, y, Ky));
    };
    problem.space_op->GetGradMatrix().Mult(phi, y.Real());
    y.Imag() = 0.0;
    const double energy = Energy();
    Pi->Mult(phi, y.Imag());
    y.Imag() *= -P.GetGradientShiftScale();
    const double shifted_energy = Energy();
    CHECK(energy > 1.0);
    CHECK(shifted_energy <= 0.01 * energy);
  }
  SECTION("Frequency-dependent wave vector")
  {
    // The wave vector k = ω k₀ gives the preconditioner of the constant one at ω.
    constexpr double target = 2.0;
    auto Configure = [](double scale)
    {
      return [=](IoData &iodata)
      {
        iodata.problem.type = ProblemType::DRIVEN;
        iodata.domains.current_dipole[1].center = {0.4, 0.5, 0.6};
        iodata.domains.current_dipole[1].direction = {0.0, 0.0, 1.0};
        iodata.domains.current_dipole[1].moment = 1.0;
        iodata.boundaries.periodic.wave_vector = {scale * 0.8, scale * 1.2, -scale * 0.6};
        if (scale != 1.0)
        {
          const Units units(iodata.model.L0, iodata.model.Lc * iodata.model.L0);
          iodata.boundaries.periodic.floquet_reference_freq =
              units.Dimensionalize<Units::ValueType::FREQUENCY>(scale * target) /
              (2.0 * std::numbers::pi);
        }
      };
    };
    ComplexVector x, y[2];
    for (int i = 0; i < 2; i++)
    {
      ShiftedMaxwellProblem problem(target, Configure((i == 0) ? 1.0 : 0.5), 2,
                                    mfem::Element::TETRAHEDRON);
      InspectableKspSolver<ComplexOperator> ksp(problem.iodata,
                                                problem.space_op->GetNDSpaces(),
                                                &problem.space_op->GetH1Spaces());
      ksp.SetOperators(*problem.A, *problem.P);
      x.SetSize(problem.A->Height());
      x.UseDevice(true);
      y[i].SetSize(problem.A->Height());
      y[i].UseDevice(true);
      linalg::SetRandom(comm, x, 1);
      ksp.GetPreconditioner().Mult(x, y[i]);
    }
    CHECK(RelativeDifference(comm, y[1], y[0]) <= 1.0e-9);
  }
}

TEST_CASE("Geometric multigrid V-cycle switch", "[gmg][Serial][Parallel][GPU]")
{
  // Switching between one-sided and symmetric V-cycles gives the preconditioner constructed
  // with the other V-cycles: for the 4th-kind and 1st-kind Chebyshev smoothers of an
  // electrostatic problem, and for the distributive relaxation of a shifted Maxwell
  // problem. That is exact on the host, where preconditioners constructed separately agree
  // exactly. On a device they do not, even with the same V-cycles (by up to 6e-3 on the
  // electrostatic problem in the GPU jobs, as much as the switched preconditioner and the
  // one constructed with its V-cycles): there, switching is checked to change the
  // preconditioner, and switching back and again to reproduce both exactly. The
  // electrostatic problem smooths at order 3, where the V-cycles differ by more than at the
  // default order 6, which nearly solves it.
  MPI_Comm comm = Mpi::World();
  const bool device = mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
  auto CheckSwitch = [comm, device](auto &one_sided, auto &symmetric, const auto &x)
  {
    using VecType = std::decay_t<decltype(x)>;
    VecType y_one_sided(x.Size()), y_symmetric(x.Size()), y_switched(x.Size()), y(x.Size());
    for (auto *v : {&y_one_sided, &y_symmetric, &y_switched, &y})
    {
      v->UseDevice(true);
    }
    REQUIRE(one_sided.IsOneSided());
    REQUIRE_FALSE(symmetric.IsOneSided());
    one_sided.Mult(x, y_one_sided);
    symmetric.Mult(x, y_symmetric);
    CHECK(RelativeDifference(comm, y_one_sided, y_symmetric) > 1.0e-3);
    symmetric.SetOneSided(true);
    symmetric.Mult(x, y_switched);
    CHECK(RelativeDifference(comm, y_switched, y_symmetric) > 1.0e-3);
    if (!device)
    {
      CHECK(RelativeDifference(comm, y_switched, y_one_sided) <= 1.0e-12);
    }
    symmetric.SetOneSided(false);
    symmetric.Mult(x, y);
    CHECK(RelativeDifference(comm, y, y_symmetric) <= 1.0e-12);
    symmetric.SetOneSided(true);
    symmetric.Mult(x, y);
    CHECK(RelativeDifference(comm, y, y_switched) <= 1.0e-12);
    one_sided.SetOneSided(false);
    one_sided.Mult(x, y);
    CHECK(RelativeDifference(comm, y, y_one_sided) > 1.0e-3);
    if (!device)
    {
      CHECK(RelativeDifference(comm, y, y_symmetric) <= 1.0e-12);
    }
  };
  for (bool cheby_4th : {true, false})
  {
    CAPTURE(cheby_4th);
    ElectrostaticProblem problem(MultigridCycle::ONE_SIDED, cheby_4th, 3);
    auto &spaces = problem.laplace_op->GetH1Spaces();
    InspectableKspSolver<Operator> ksp_one_sided(problem.iodata, spaces);
    problem.iodata.solver.linear.mg_cycle = MultigridCycle::SYMMETRIC;
    InspectableKspSolver<Operator> ksp_symmetric(problem.iodata, spaces);
    ksp_one_sided.SetOperators(*problem.K, *problem.K);
    ksp_symmetric.SetOperators(*problem.K, *problem.K);
    Vector x(problem.K->Height());
    x.UseDevice(true);
    linalg::SetRandom(comm, x, 1);
    CheckSwitch(dynamic_cast<GeometricMultigridSolver<Operator> &>(
                    ksp_one_sided.GetPreconditioner()),
                dynamic_cast<GeometricMultigridSolver<Operator> &>(
                    ksp_symmetric.GetPreconditioner()),
                x);
  }
  {
    ShiftedMaxwellProblem problem(MultigridCycle::ONE_SIDED);
    auto &nd_spaces = problem.space_op->GetNDSpaces();
    auto &h1_spaces = problem.space_op->GetH1Spaces();
    InspectableKspSolver<ComplexOperator> ksp_one_sided(problem.iodata, nd_spaces,
                                                        &h1_spaces);
    problem.iodata.solver.linear.mg_cycle = MultigridCycle::SYMMETRIC;
    InspectableKspSolver<ComplexOperator> ksp_symmetric(problem.iodata, nd_spaces,
                                                        &h1_spaces);
    ksp_one_sided.SetOperators(*problem.A, *problem.P);
    ksp_symmetric.SetOperators(*problem.A, *problem.P);
    ComplexVector x(problem.A->Height());
    x.UseDevice(true);
    linalg::SetRandom(comm, x, 1);
    CheckSwitch(dynamic_cast<GeometricMultigridSolver<ComplexOperator> &>(
                    ksp_one_sided.GetPreconditioner()),
                dynamic_cast<GeometricMultigridSolver<ComplexOperator> &>(
                    ksp_symmetric.GetPreconditioner()),
                x);
  }
}

TEST_CASE("Geometric multigrid V-cycles chosen on the first two solves",
          "[gmg][Serial][Parallel]")
{
  // With "Auto", the first solve uses symmetric V-cycles, and the second one-sided ones,
  // limited to the smoothing work of the first, and finished with symmetric ones if it
  // reaches the limit. The next solves use the one-sided V-cycles if the second solve
  // converged within the limit, and otherwise the symmetric ones. On the shifted Maxwell
  // problem at order 2, where both V-cycles do the same work per iteration, the one-sided
  // ones are kept with smoothing order 1 and the symmetric ones with order 2. At order 3,
  // with a target far above the first eigenvalue, the limit exceeds the iterations of the
  // first solve, and the second solve stops there.
  MPI_Comm comm = Mpi::World();
  for (auto [order, smooth_order, target] :
       {std::tuple{2, 1, 3.0}, std::tuple{2, 2, 3.0}, std::tuple{3, 3, 8.0}})
  {
    CAPTURE(order, smooth_order, target);
    ShiftedMaxwellProblem problem(MultigridCycle::AUTO, smooth_order, 1, order, target);
    auto &nd_spaces = problem.space_op->GetNDSpaces();
    auto &h1_spaces = problem.space_op->GetH1Spaces();
    const int n = problem.A->Height();
    std::vector<ComplexVector> x(3);
    for (int k = 0; k < 3; k++)
    {
      x[k].SetSize(n);
      x[k].UseDevice(true);
      linalg::SetRandom(comm, x[k], k + 1);
    }
    auto Solve = [&](InspectableKspSolver<ComplexOperator> &ksp, const ComplexVector &b,
                     ComplexVector &u)
    {
      u.SetSize(n);
      u.UseDevice(true);
      u = 0.0;
      const int its = ksp.NumTotalMultIterations();
      ksp.Mult(b, u);
      CHECK(ksp.GetConverged());
      return ksp.NumTotalMultIterations() - its;
    };

    // The same solves with each V-cycle.
    problem.iodata.solver.linear.mg_cycle = MultigridCycle::ONE_SIDED;
    InspectableKspSolver<ComplexOperator> ksp_one_sided(problem.iodata, nd_spaces,
                                                        &h1_spaces);
    problem.iodata.solver.linear.mg_cycle = MultigridCycle::SYMMETRIC;
    InspectableKspSolver<ComplexOperator> ksp_symmetric(problem.iodata, nd_spaces,
                                                        &h1_spaces);
    problem.iodata.solver.linear.mg_cycle = MultigridCycle::AUTO;
    InspectableKspSolver<ComplexOperator> ksp(problem.iodata, nd_spaces, &h1_spaces);
    for (auto *ksp_c : {&ksp_one_sided, &ksp_symmetric, &ksp})
    {
      ksp_c->SetOperators(*problem.A, *problem.P);
    }
    std::vector<ComplexVector> u_one_sided(3), u_symmetric(3);
    std::vector<int> its_one_sided(3), its_symmetric(3);
    for (int k = 0; k < 3; k++)
    {
      its_one_sided[k] = Solve(ksp_one_sided, x[k], u_one_sided[k]);
      its_symmetric[k] = Solve(ksp_symmetric, x[k], u_symmetric[k]);
    }

    // The limit of the second solve: the one-sided iterations with the smoothing work of
    // the symmetric iterations of the first.
    const auto &gmg =
        dynamic_cast<GeometricMultigridSolver<ComplexOperator> &>(ksp.GetPreconditioner());
    const int limit =
        static_cast<int>(std::floor(its_symmetric[0] * gmg.GetSmoothingWork(false) /
                                    gmg.GetSmoothingWork(true) * (1.0 + 1.0e-12)));
    const bool one_sided = (its_one_sided[1] <= limit);
    for (int k = 0; k < 3; k++)
    {
      CHECK((its_one_sided[k] < its_symmetric[k]) == one_sided);
    }
    if (order == 2)
    {
      CHECK(limit == its_symmetric[0]);
      CHECK(one_sided == (smooth_order == 1));
    }
    else
    {
      CHECK(limit > its_symmetric[0]);
      CHECK_FALSE(one_sided);
    }

    // The first solve is symmetric, and the second one-sided, or else stopped at the limit
    // and finished with symmetric V-cycles: from the one-sided iterate, or with an initial
    // guess, again. The third uses the chosen V-cycles. The iteration counts, which differ
    // between the V-cycles, tell which ones a solve used. Its solution agrees with that of
    // the same solve of a separately constructed solver only to the rounding of the
    // construction, which the strongly indefinite system at order 3 amplifies to 4e-12 in
    // some builds, while the solutions of the two V-cycles differ by about 5e-11.
    constexpr double tol_u = 1.0e-9;
    auto CheckSolves = [&](InspectableKspSolver<ComplexOperator> &ksp_c,
                           const GeometricMultigridSolver<ComplexOperator> &gmg_c,
                           bool initial_guess)
    {
      ComplexVector u, r(n);
      r.UseDevice(true);
      CHECK(Solve(ksp_c, x[0], u) == its_symmetric[0]);
      CHECK(RelativeDifference(comm, u, u_symmetric[0]) <= tol_u);
      CHECK_FALSE(gmg_c.IsOneSided());
      const int its = Solve(ksp_c, x[1], u);
      if (one_sided)
      {
        CHECK(its == its_one_sided[1]);
        CHECK(RelativeDifference(comm, u, u_one_sided[1]) <= tol_u);
      }
      else if (initial_guess)
      {
        CHECK(its == limit + its_symmetric[1]);
        CHECK(RelativeDifference(comm, u, u_symmetric[1]) <= tol_u);
      }
      else
      {
        CHECK(its > limit);
        CHECK(its < limit + its_symmetric[1]);
        problem.A->Mult(u, r);
        r -= x[1];
        CHECK(linalg::Norml2(comm, r) <= 1.0e-8 * linalg::Norml2(comm, x[1]));
        CHECK(RelativeDifference(comm, u, u_symmetric[1]) <= 1.0e-6);
      }
      CHECK(gmg_c.IsOneSided() == one_sided);
      CHECK(Solve(ksp_c, x[2], u) == (one_sided ? its_one_sided[2] : its_symmetric[2]));
      CHECK(RelativeDifference(comm, u, one_sided ? u_one_sided[2] : u_symmetric[2]) <=
            tol_u);
    };
    CheckSolves(ksp, gmg, false);
    InspectableKspSolver<ComplexOperator> ksp_guess(problem.iodata, nd_spaces, &h1_spaces);
    ksp_guess.SetOperators(*problem.A, *problem.P);
    ksp_guess.SetInitialGuess(true);
    CheckSolves(ksp_guess,
                dynamic_cast<GeometricMultigridSolver<ComplexOperator> &>(
                    ksp_guess.GetPreconditioner()),
                true);

    // A first solve stopped by the correction limit, which its caller repeats, is not the
    // first of the choice.
    InspectableKspSolver<ComplexOperator> ksp_limit(problem.iodata, nd_spaces, &h1_spaces);
    ksp_limit.SetOperators(*problem.A, *problem.P);
    const auto &gmg_limit = dynamic_cast<GeometricMultigridSolver<ComplexOperator> &>(
        ksp_limit.GetPreconditioner());
    ComplexVector u0(n);
    u0.UseDevice(true);
    linalg::SetRandom(comm, u0, 4);
    ksp_limit.SetInitialGuess(true);
    ksp_limit.SetMaxRelativeCorrection(1.0e-12);
    ksp_limit.Mult(x[0], u0);
    CHECK_FALSE(ksp_limit.GetConverged());
    CHECK(ksp_limit.GetCorrectionExceeded());
    CHECK_FALSE(gmg_limit.IsOneSided());
    ksp_limit.SetMaxRelativeCorrection(0.0);
    ksp_limit.SetInitialGuess(false);
    CheckSolves(ksp_limit, gmg_limit, false);
    CHECK_FALSE(ksp_limit.GetCorrectionExceeded());
  }
}

}  // namespace palace
