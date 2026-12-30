// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <complex>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <string>
#include <utility>
#include <vector>
#include <Eigen/Dense>
#include <fmt/format.h>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "drivers/drivensolver.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/postoperator.hpp"
#include "models/spaceoperator.hpp"
#include "models/waveportoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/filesystem.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

using namespace palace;
using namespace nlohmann;
using namespace Catch::Matchers;

namespace
{

// Mirror of LoadScaleParMesh2 in test-romoperator.cpp.
auto LoadScaleParMesh(IoData &iodata, MPI_Comm world_comm)
{
  std::vector<std::unique_ptr<Mesh>> mesh_;
  std::vector<std::unique_ptr<mfem::ParMesh>> mfem_mesh;
  auto smesh = mesh::Load(iodata, world_comm);
  if (iodata.model.Lc <= 0.0)
  {
    iodata.model.Lc = mesh::ComputeReferenceLength(smesh, world_comm);
  }
  iodata.NondimensionalizeInputs(smesh);
  mfem_mesh.push_back(mesh::Partition(iodata, std::move(smesh), world_comm));
  mesh::RefineMesh(iodata, mfem_mesh);
  for (auto &m : mfem_mesh)
  {
    mesh_.push_back(std::make_unique<Mesh>(std::move(m)));
  }
  return mesh_;
}

json LoadCpwWaveConfig()
{
  // The cpw example config and mesh are installed under the test data directory via the
  // regression fixtures (which symlink to examples/cpw and are dereferenced on install).
  auto cpw_dir = fs::path(PALACE_TEST_DATA_DIR) / "regression" / "input" / "cpw";
  auto config_path = cpw_dir / "cpw_wave_uniform.json";

  // Override Mesh to absolute so the relative mesh reference resolves regardless of cwd.
  std::ifstream f(config_path);
  REQUIRE(f.good());
  json setup = json::parse(f, /*cb=*/nullptr, /*allow_exceptions=*/true,
                           /*ignore_comments=*/true);
  auto mesh_rel = setup["Model"]["Mesh"].get<std::string>();
  setup["Model"]["Mesh"] = (cpw_dir / mesh_rel).string();
  // Avoid writing any postprocessing output during unit tests.
  setup["Problem"]["Output"] = "";
  return setup;
}

// Dielectric-slab-loaded rectangular guide (see the iris_filter regression fixture). Its
// hybrid/LSM port mode has a frequency-rotating transverse shape, so the modal correction
// is genuinely multi-vector -- the case exercised by ModalCorrectionRotationSubspace below.
json LoadIrisWaveConfig()
{
  auto iris_dir = fs::path(PALACE_TEST_DATA_DIR) / "regression" / "input" / "iris_filter";
  std::ifstream f(iris_dir / "driven_wave_synth.json");
  REQUIRE(f.good());
  json setup = json::parse(f, /*cb=*/nullptr, /*allow_exceptions=*/true,
                           /*ignore_comments=*/true);
  auto mesh_rel = setup["Model"]["Mesh"].get<std::string>();
  setup["Model"]["Mesh"] = (iris_dir / mesh_rel).string();
  setup["Problem"]["Output"] = "";
  return setup;
}

}  // namespace

// Inject a missing mode at the reporting boundary. Depending on which eigenpairs
// ARPACK or SLEPc finds on a given partition would make this test nondeterministic.
TEST_CASE_METHOD(test::SharedTempDir, "Wave port failures identify the affected output",
                 "[waveportoperator][Serial][Parallel]")
{
  struct Driver : DrivenSolver
  {
    using BaseSolver::convergence_failures;
    using BaseSolver::ReportWavePortFailures;
    using DrivenSolver::DrivenSolver;
  };
  auto config = LoadCpwWaveConfig();
  config["Problem"]["Output"] = temp_dir.string();
  const auto comm = Mpi::World();
  IoData iodata(config, false);
  auto mesh = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh);
  Driver driver(iodata, Mpi::Root(comm), Mpi::Size(comm));
  const auto &[idx, port] = *space_op.GetWavePortOp().begin();
  const auto path = temp_dir / "palace.json";
  if (Mpi::Root(comm))
  {
    CHECK_FALSE(json::parse(std::ifstream(path)).contains("ConvergenceFailures"));
  }
  driver.ReportWavePortFailures(space_op, 2, 1.0);
  port.report_failure(0.5, {0, 1, 0, false, {}});
  CHECK(driver.convergence_failures.empty());
  port.report_failure(1.0, {0, 1, 0, false, {}});
  if (Mpi::Root(comm))
  {
    REQUIRE(driver.convergence_failures.size() == 1);
    CHECK(driver.convergence_failures.front().at("Output").at("Mode") == 2);
  }

  driver.ReportWavePortFailures(space_op);
  // Multiple excitations share one port result at the same frequency.
  const WavePortData::SolveFailure linear{1, 1, 1, true, {0.1, 1.0, 1e-8, 0.0}};
  port.report_failure(1.0, linear);
  port.report_failure(1.0, linear);
  if (Mpi::Root(comm))
  {
    REQUIRE(driver.convergence_failures.size() == 2);
    CHECK(driver.convergence_failures.back().at("Check") == "WavePortLinearSolve");
  }
  if (Mpi::Size(comm) == 1)
  {
    // Keep the eigensolver configured for one mode but request the second
    // during extraction. The diagnostic must be written before Initialize throws.
    const auto &bc = iodata.boundaries;
    mfem::Array<int> pec;
    for (int attr : bc.pec.attributes)
    {
      pec.Append(attr);
    }
    WavePortData missing(bc.waveport.at(idx), bc, iodata.domains, ProblemType::DRIVEN,
                         iodata.solver.linear, iodata.units, space_op.GetMaterialOp(),
                         space_op.GetNDSpace(), space_op.GetH1Space(), pec);
    missing.mode_idx = 2;
    missing.report_failure = port.report_failure;
    CHECK_THROWS(missing.Initialize(iodata.solver.driven.sample_f.front()));
  }
  else
  {
    port.report_failure(1.0, {1, 2, 0, true, {}});
  }
  if (Mpi::Root(comm))
  {
    const auto meta = json::parse(std::ifstream(path));
    CHECK_FALSE(meta.contains("ConvergenceFailures"));
    const auto &failure = meta.at("AbortedSolve");
    CHECK(failure.at("Check") == "WavePortEigenmodeCount");
    CHECK(failure.at("Output").at("WavePort") == json::array({idx}));
    CHECK(failure.at("Output").at("Requested") == json::array({2}));
    CHECK(failure.at("Output").at("Converged") == json::array({1}));
    CHECK(failure.at("Reason").size() == 1);
  }
}

// Verify the factorisation invariant
//   A2(ω) v  ==  Σ_p i·k_{n,p}(ω) · M_{μ⁻¹,p} v   (as ND-vector actions),
// where A2(ω) is `GetExtraSystemMatrix(ω)` (the wave-port contribution; cf.
// WavePortOperator::AddExtraSystemBdrCoefficients), M_{μ⁻¹,p} is the per-port boundary
// mass returned by `GetWavePortBoundaryMassMatrix(p)`, and k_{n,p}(ω) is the complex
// propagation constant of the (lossy) cpw port mode. The identity must hold at every ω
// since both sides assemble the same bilinear form, with the only ω-dependent factor being
// the scalar k_{n,p}(ω).
TEST_CASE("WavePortOperator-BoundaryMassFactorisation",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(LoadCpwWaveConfig(), /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);

  const auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);

  // Per-port boundary masses (ω-independent).
  std::vector<int> port_idxs;
  std::vector<std::unique_ptr<ComplexOperator>> Mwp_p;
  for (const auto &[idx, data] : wp_op)
  {
    auto Mp =
        space_op.GetWavePortBoundaryMassMatrix<ComplexOperator>(idx, Operator::DIAG_ZERO);
    REQUIRE(Mp);  // CPW waveport boundaries should produce non-empty operators.
    port_idxs.push_back(idx);
    Mwp_p.push_back(std::move(Mp));
  }

  // Drive the random-vector check at three frequencies inside the configured sweep band.
  // Use Nondimensionalize since the SpaceOperator works in internal units.
  std::vector<double> omega_GHz = {3.0, 7.0, 14.0};
  std::vector<double> omega_nd;
  omega_nd.reserve(omega_GHz.size());
  for (double f_GHz : omega_GHz)
  {
    omega_nd.push_back(2.0 * std::numbers::pi *
                       iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz));
  }

  // Random ND-vector for action comparison.
  ComplexVector v(Mwp_p.front()->Width());
  v.UseDevice(true);
  linalg::SetRandom(comm, v);

  ComplexVector y_lhs(v.Size()), y_rhs(v.Size()), tmp(v.Size());
  y_lhs.UseDevice(true);
  y_rhs.UseDevice(true);
  tmp.UseDevice(true);

  for (double omega : omega_nd)
  {
    // LHS: A2(ω) acting on v. A2 encodes the wave-port term i·k_n·M as −Im{k_n}·M in fbr
    // (real part of the bilinear form) and Re{k_n}·M in fbi (imaginary part).
    auto A2 = space_op.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
    REQUIRE(A2);
    y_lhs = 0.0;
    A2->Mult(v, y_lhs);

    // RHS: Σ_p i·k_{n,p}(ω) · M_{μ⁻¹,p} v. The M_p we built lives in the imaginary part,
    // so its action is i·M_p v, to be multiplied by the complex scalar k_n.
    y_rhs = 0.0;
    for (std::size_t i = 0; i < port_idxs.size(); i++)
    {
      const std::complex<double> kn =
          space_op.GetWavePortOp().GetWavePortKn(port_idxs[i], omega);
      tmp = 0.0;
      Mwp_p[i]->Mult(v, tmp);
      // tmp is a ComplexOperator action on a complex v; Mwp_p is purely imaginary, so its
      // action multiplies the input by i times the real boundary-mass action. Adding the
      // ports together and scaling by kn gives the Σ form above.
      // y_rhs += kn * tmp
      linalg::AXPY(kn, tmp, y_rhs);
    }

    // Compare actions. Tolerance accounts for finite-precision matrix assembly &
    // reductions across MPI ranks.
    ComplexVector diff(v.Size());
    diff.UseDevice(true);
    diff = y_lhs;
    linalg::AXPY(std::complex<double>(-1.0, 0.0), y_rhs, diff);
    double rel_err =
        linalg::Norml2(comm, diff) / std::max(linalg::Norml2(comm, y_lhs), 1e-300);

    // Tolerance accounts for floating-point matrix assembly and MPI reductions; the
    // identity is algebraic, but the two sides take slightly different code paths
    // (Σ over per-port operator-vector products vs. one fused boundary form), so the
    // sum-of-products of order N ND-DoFs accumulates O(N·ε) noise. Empirically the
    // residual is ~1e-11 across the cpw_wave_uniform test sweep band.
    CAPTURE(omega, rel_err);
    CHECK(rel_err < 1.0e-10);
  }
}

// Verify the applied wave-port operator (the sparse local boundary mass i·k_n·M plus the
// modal correction W = Σ_p (W_full − W_scalar)) is matched to its own mode. Applied to the
// parent-space modal field e_p of the excited port, it must reproduce the injected boundary
// term −iω·s_full,p, which is half the driven excitation vector (RHS₂ = −2iω·s_full,p, cf.
// AddExcitationBdrCoefficients): the enforced operator and the excitation share the same
// full modal n×H response, so the port is reflectionless for its own mode. On the mode the
// mass action i·k_n·M·e = −iω·s_scalar,p cancels the −W_scalar term, leaving the full n×H.
TEST_CASE("WavePortOperator-ModalCorrectionMatchedMode",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(LoadCpwWaveConfig(), /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);

  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);

  const double omega = 2.0 * std::numbers::pi *
                       iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(7.0);

  // The full applied wave-port operator: sparse local mass i·k_n·M plus the modal
  // correction (no Floquet ports here). This also triggers the per-port mode/reaction solve
  // at omega.
  auto W = space_op.GetExtraSystemOperator(omega, Operator::DIAG_ZERO);
  REQUIRE(W);

  auto &nd_fespace = space_op.GetNDSpace();
  const auto &mesh = *nd_fespace.Get().GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  const int n = nd_fespace.GetTrueVSize();

  // Locate the excited port (Excitation == 1 in the cpw config).
  int exc_idx = 0;
  for (const auto &[idx, data] : wp_op)
  {
    if (data.HasExcitation())
    {
      exc_idx = data.excitation;
      break;
    }
  }
  REQUIRE(exc_idx != 0);

  // Reconstruct the excited port's modal field on the parent ND space (its tangential trace
  // over the port boundary; zero elsewhere), from the same mode-field coefficient used for
  // S-projection. sᵀe only samples e on the port boundary, so essential/interior dofs of e
  // do not affect W·e.
  ComplexVector e(n);
  e.UseDevice(true);
  e = 0.0;
  for (const auto &[idx, data] : wp_op)
  {
    if (data.excitation != exc_idx)
    {
      continue;
    }
    mfem::Array<int> marker = mesh::AttrToMarker(bdr_attr_max, data.GetAttrList());
    auto er = data.GetModeFieldCoefficientReal();
    auto ei = data.GetModeFieldCoefficientImag();
    mfem::ParGridFunction e_gf_r(&nd_fespace.Get()), e_gf_i(&nd_fespace.Get());
    e_gf_r = 0.0;
    e_gf_i = 0.0;
    e_gf_r.ProjectBdrCoefficientTangent(*er, marker);
    e_gf_i.ProjectBdrCoefficientTangent(*ei, marker);
    e_gf_r.GetTrueDofs(e.Real());
    e_gf_i.GetTrueDofs(e.Imag());
    break;
  }

  // (i·k_n·M + W)·e should equal −iω·s_full for the excited port. The excitation vector
  // RHS₂ = −2iω·√2·s_full is that of the incident wave, which is √2 times the unit-overlap
  // mode so that it carries unit time-averaged power (see
  // WavePortOperator::AddExcitationBdrCoefficients).
  ComplexVector We(n), rhs(n), expected(n), diff(n);
  We.UseDevice(true);
  rhs.UseDevice(true);
  expected.UseDevice(true);
  diff.UseDevice(true);
  We = 0.0;
  W->Mult(e, We);

  rhs = 0.0;
  bool nnz = space_op.GetExcitationVector2(exc_idx, omega, rhs);
  REQUIRE(nnz);
  expected = 0.0;
  linalg::AXPY(std::complex<double>(0.5 / electromagnetics::UnitPowerAmplitude(true), 0.0),
               rhs, expected);

  diff = We;
  linalg::AXPY(std::complex<double>(-1.0, 0.0), expected, diff);
  double rel_err =
      linalg::Norml2(comm, diff) / std::max(linalg::Norml2(comm, expected), 1e-300);
  CAPTURE(omega, rel_err);
  // The identity is exact in the FE space up to (i) interpolation of the mode-field
  // coefficient (ProjectBdrCoefficientTangent) versus the linear-form assembly of s, (ii)
  // the submesh-vs-parent reaction consistency (R vs sᵀe), (iii) the cancellation of the
  // sparse local-mass modal action against the −W_scalar term (assembled via different code
  // paths), and (iv) MPI reductions.
  CHECK(rel_err < 1.0e-8);

  // The stored mode has unit overlap, not 1 W. Construct the 1-W incident wave
  // explicitly and test the assembled source's work, without using the amplitude helper.
  ComplexVector incident(e);
  incident *= std::numbers::sqrt2;
  const double source_power = std::abs(linalg::Dot(comm, incident, rhs)) / (4.0 * omega);
  CHECK_THAT(iodata.units.Dimensionalize<Units::ValueType::POWER>(source_power),
             WithinRel(1.0, 1.0e-8));
  GridFunction incident_gf(nd_fespace, true);
  incident_gf.Real().SetFromTrueDofs(incident.Real());
  incident_gf.Imag().SetFromTrueDofs(incident.Imag());
  for (const auto &[idx, port] : wp_op)
  {
    if (port.excitation == exc_idx)
    {
      CHECK_THAT(std::abs(port.GetSParameter(incident_gf)), WithinRel(1.0, 1.0e-8));
    }
  }
}

// The driven solvers apply the system operator through the finest level of the
// preconditioner plus the matrix-free wave-port modal correction W (see
// SpaceOperator::GetSystemOperator). It must match the system operator assembled from the
// fixed operators and GetExtraSystemOperator, whose sparse wave-port boundary mass is part
// of the preconditioner.
TEST_CASE("WavePortOperator-SystemOperatorFromPreconditioner",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(LoadCpwWaveConfig(), /*print=*/false);
  // A complex, unshifted preconditioner. This is the default with a sparse direct coarse
  // solver, but not with AMS.
  iodata.solver.linear.pc_mat_real = false;
  iodata.solver.linear.pc_mat_shifted = 0;
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);
  REQUIRE(space_op.GetNDSpaces().GetNumLevels() > 1);

  const double omega = 2.0 * std::numbers::pi *
                       iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(7.0);
  const std::complex<double> a0(1.0, 0.0), a1(0.0, omega), a2(-omega * omega, 0.0);
  auto K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ONE);
  auto C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto A2 = space_op.GetExtraSystemOperator(omega, Operator::DIAG_ZERO);
  REQUIRE(A2);
  auto A_ref = space_op.GetSystemMatrix(a0, a1, a2, K.get(), C.get(), M.get(), A2.get());
  auto P = space_op.GetPreconditionerMatrix<ComplexOperator>(a0, a1, a2, omega);
  auto A = space_op.GetSystemOperator(omega, *P);
  REQUIRE(A);

  // The modal correction alone, to check that the comparison would see it go missing.
  auto W = space_op.GetWavePortOp().GetModalCorrectionOperator(
      omega, space_op.GetNDSpace(), space_op.GetNDDbcTDofLists().back());
  REQUIRE(W);

  ComplexVector x(A->Width()), y_ref(A->Height()), y(A->Height()), y_W(A->Height());
  x.UseDevice(true);
  y_ref.UseDevice(true);
  y.UseDevice(true);
  y_W.UseDevice(true);
  linalg::SetRandom(comm, x);
  A_ref->Mult(x, y_ref);
  A->Mult(x, y);
  W->Mult(x, y_W);
  y -= y_ref;
  const double diff = linalg::Norml2(comm, y);
  const double norm_ref = linalg::Norml2(comm, y_ref);
  const double norm_W = linalg::Norml2(comm, y_W);
  CAPTURE(diff, norm_ref, norm_W);
  REQUIRE(norm_W > 0.0);
  CHECK(diff <= 1.0e-10 * norm_ref);
  CHECK(diff <= 1.0e-6 * norm_W);
}

// The real-ω (driven) and complex-ω (eigenmode) modal corrections both reconstruct n×H with
// the full complex kₙ of the port mode, matching the i·kₙ·M boundary mass, so for the lossy
// cpw port mode they agree at ω=ω0 up to the cross-section EVP re-solve of the complex-ω
// path. A reconstruction from Re{kₙ} on either path would make them differ by ~0.04a, with
// a≈|Im{kₙ0}|/|Re{kₙ0}| the mode attenuation (the attenuation term largely cancels between
// W_full and W_scalar), so check the difference is well below that.
TEST_CASE("WavePortOperator-ModalCorrectionComplexAttenuation",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(LoadCpwWaveConfig(), /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);

  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);
  auto &nd_fespace = space_op.GetNDSpace();
  const int n = nd_fespace.GetTrueVSize();
  const double omega = 2.0 * std::numbers::pi *
                       iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(7.0);

  // Real-ω operator (triggers Initialize(ω0=omega)), then the complex-ω operator reusing
  // the frozen reference; same (empty) essential-dof list so any difference is due to the
  // kₙ convention or the EVP re-solve.
  mfem::Array<int> dbc;
  auto W_real = wp_op.GetModalCorrectionOperator(omega, nd_fespace, dbc);
  auto W_cplx =
      wp_op.EvaluateComplex(std::complex<double>(omega, 0.0), true, nd_fespace, dbc).W;
  REQUIRE(W_real);
  REQUIRE(W_cplx);

  // Largest per-port attenuation ratio a = |Im{kₙ0}|/|Re{kₙ0}| (kn0 frozen by Initialize).
  double atten = 0.0;
  for (const auto &[idx, data] : wp_op)
  {
    if (data.active && std::abs(data.kn0.real()) > 0.0)
    {
      atten = std::max(atten, std::abs(data.kn0.imag()) / std::abs(data.kn0.real()));
    }
  }
  REQUIRE(atten > 0.0);  // cpw mode is lossy, so a Re{kₙ} reconstruction would differ.

  // Apply both to a fixed nonzero vector and compare (each is Σ_k g_k (s_kᵀx) s_k).
  ComplexVector x(n), yr(n), yc(n), diff(n);
  for (auto *v : {&x, &yr, &yc, &diff})
  {
    v->UseDevice(true);
  }
  x = 1.0;
  x.Real().Randomize(1);
  x.Imag().Randomize(2);
  yr = 0.0;
  yc = 0.0;
  W_real->Mult(x, yr);
  W_cplx->Mult(x, yc);
  diff = yc;
  linalg::AXPY(std::complex<double>(-1.0, 0.0), yr, diff);
  double rel_err = linalg::Norml2(comm, diff) / std::max(linalg::Norml2(comm, yr), 1e-300);
  CAPTURE(omega, atten, rel_err);
  CHECK(rel_err < 0.005 * atten);
}

// The wave port S-parameter projection is the unconjugated reaction ∫ (E x H_mode) ⋅ n of
// the field with the port mode, relative to that of the incident wave, which separates the
// incident and reflected modal amplitudes also for a lossy port mode. The unit-overlap mode
// has a real reaction, close to unity. Applied to the 1 W incident wave, sqrt(2) times the
// port's own mode field, the projection must return exactly 1 (a matched port has
// S_ii = 0). The conjugated projection ∫ (E x H_mode⋆) ⋅ n would instead return the complex
// power overlap P of the mode, which has a phase for the lossy cpw port mode, giving a
// spurious S_ii = P - 1 at a matched port.
TEST_CASE("WavePortOperator-LossyModeProjection", "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(LoadCpwWaveConfig(), /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);

  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);
  const double omega = 2.0 * std::numbers::pi *
                       iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(7.0);
  wp_op.PrepareFrequency(omega);

  auto &nd_fespace = space_op.GetNDSpace();
  const auto &mesh = *nd_fespace.Get().GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  for (const auto &[idx, data] : wp_op)
  {
    // The port mode is lossy (complex kₙ), with a real reaction close to unity (the
    // reaction sᵀe = ∫ (n x H) ⋅ E = -∫ (E x H) ⋅ n of the code is negative).
    CAPTURE(idx, data.kn0, data.modal_reaction);
    REQUIRE(std::abs(data.kn0.imag()) > 0.0);
    CHECK(std::abs(data.modal_reaction.imag()) < 1.0e-12);
    CHECK(std::abs(data.modal_reaction + 1.0) < 1.0e-3);

    // Tangential trace of the incident wave on the parent ND space (zero elsewhere). The
    // stored mode has unit overlap, not 1 W: construct the 1 W incident wave explicitly,
    // without using the amplitude helper.
    GridFunction E(nd_fespace, true);
    E = 0.0;
    mfem::Array<int> marker = mesh::AttrToMarker(bdr_attr_max, data.GetAttrList());
    auto er = data.GetModeFieldCoefficientReal(std::numbers::sqrt2);
    auto ei = data.GetModeFieldCoefficientImag(std::numbers::sqrt2);
    E.Real().ProjectBdrCoefficientTangent(*er, marker);
    E.Imag().ProjectBdrCoefficientTangent(*ei, marker);
    const std::complex<double> S = data.GetSParameter(E);
    CAPTURE(S);
    CHECK(std::abs(S - 1.0) < 1.0e-8);
  }
}

// The complex-ω wave-port contribution comes from one owned evaluation per port. The full
// operator is the same when built again (from the kept solve, or a new one after the
// tolerance is set again through the public synthesis setter, which invalidates the kept
// solves), the optional evaluation gives the strict operator, and once built an operator
// does not change with later successful evaluations.
TEST_CASE("WavePortOperator-ComplexPortContribution",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(LoadCpwWaveConfig(), /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);
  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);
  auto &nd_fespace = space_op.GetNDSpace();
  const int n = nd_fespace.GetTrueVSize();
  auto Omega = [&](double f_GHz)
  {
    return 2.0 * std::numbers::pi *
           iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
  };
  const std::complex<double> omega1(Omega(7.0), Omega(0.05)),
      omega2(Omega(7.5), Omega(0.05));
  // The tolerances of wave-port circuit synthesis (romoperator.cpp).
  constexpr double eig_tol = 1.0e-11, ksp_tol = 1.0e-12;
  wp_op.SetSynthesisEigTol(eig_tol, ksp_tol);

  ComplexVector x(n);
  x.UseDevice(true);
  x.Real().Randomize(1);
  x.Imag().Randomize(2);
  auto Apply = [&](const ComplexOperator &A)
  {
    ComplexVector y(n);
    y.UseDevice(true);
    y = 0.0;
    A.Mult(x, y);
    return y;
  };
  auto RelDiff = [&](const ComplexVector &a, const ComplexVector &b)
  {
    ComplexVector d(a);
    linalg::AXPY(std::complex<double>(-1.0, 0.0), b, d);
    return linalg::Norml2(comm, d) / linalg::Norml2(comm, b);
  };

  auto A1 = space_op.GetExtraSystemOperator(omega1, Operator::DIAG_ZERO);
  REQUIRE(A1);
  const auto y1 = Apply(*A1);
  REQUIRE(linalg::Norml2(comm, y1) > 0.0);
  {
    const auto contribution = wp_op.EvaluateComplex(omega1, true, nd_fespace,
                                                    space_op.GetNDDbcTDofLists().back());
    REQUIRE(contribution.available);
    std::size_t active = 0;
    for (const auto &[idx, data] : wp_op)
    {
      active += data.active;
    }
    CHECK(contribution.kn.size() == active);
  }
  // Built again from the kept solve, and from a new one.
  {
    auto A = space_op.GetExtraSystemOperator(omega1, Operator::DIAG_ZERO);
    REQUIRE(A);
    CHECK(RelDiff(Apply(*A), y1) <= 1.0e-12);
  }
  wp_op.SetSynthesisEigTol(eig_tol, ksp_tol);
  {
    auto A = space_op.GetExtraSystemOperator(omega1, Operator::DIAG_ZERO);
    REQUIRE(A);
    CHECK(RelDiff(Apply(*A), y1) <= 1.0e-8);
  }

  // The optional evaluation at another frequency.
  auto result = space_op.TryGetExtraSystemOperator(omega2, Operator::DIAG_ZERO);
  REQUIRE(result.available);
  REQUIRE(result.A2);
  const auto y2 = Apply(*result.A2);
  {
    auto A = space_op.GetExtraSystemOperator(omega2, Operator::DIAG_ZERO);
    REQUIRE(A);
    CHECK(RelDiff(Apply(*A), y2) <= 1.0e-12);
  }
  {
    auto A = space_op.GetExtraSystemOperator(omega1, Operator::DIAG_ZERO);
    REQUIRE(A);
    CHECK(RelDiff(Apply(*A), y1) <= 1.0e-8);
  }
  CHECK(RelDiff(Apply(*A1), y1) == 0.0);
}

// The wave port mode field E0_<n> of the boundary field output is the 1 W incident wave,
// sqrt(2) times the unit-overlap mode, so it projects to S = 1 as above.
namespace
{

class WavePortModeFieldPostOperator : public PostOperator<ProblemType::DRIVEN>
{
public:
  using PostOperator<ProblemType::DRIVEN>::PostOperator;
  const auto &GetModeField(int idx) const { return port_E0.at(idx); }
};

}  // namespace

TEST_CASE_METHOD(palace::test::SharedTempDir, "WavePortOperator-ModeFieldOutput",
                 "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  auto setup = LoadCpwWaveConfig();
  setup["Problem"]["Output"] = temp_dir.string();
  IoData iodata(setup, /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);
  WavePortModeFieldPostOperator post_op(iodata, space_op);

  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);
  const double omega = 2.0 * std::numbers::pi *
                       iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(7.0);
  wp_op.PrepareFrequency(omega);

  auto &nd_fespace = space_op.GetNDSpace();
  const auto &mesh = *nd_fespace.Get().GetParMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  const double scaling = iodata.units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);
  for (const auto &[idx, data] : wp_op)
  {
    GridFunction E(nd_fespace, true);
    E = 0.0;
    mfem::Array<int> marker = mesh::AttrToMarker(bdr_attr_max, data.GetAttrList());
    const auto &E0 = post_op.GetModeField(idx);
    E.Real().ProjectBdrCoefficientTangent(*E0.E0r, marker);
    E.Imag().ProjectBdrCoefficientTangent(*E0.E0i, marker);
    E.Real() *= 1.0 / scaling;
    E.Imag() *= 1.0 / scaling;
    const std::complex<double> S = data.GetSParameter(E);
    CAPTURE(idx, S);
    CHECK(std::abs(S - 1.0) < 1.0e-8);
  }
}

// An inactive wave port is an unloaded boundary, but its unit mass remains part of the
// synthesis coordinate definition when IncludeInSynthesis is true. Verify that exposing
// this unit operator does not accidentally reactivate the physical Robin termination.
TEST_CASE("WavePortOperator-InactiveBoundaryMassForSynthesis",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  auto setup = LoadCpwWaveConfig();
  // Exercise the per-port doubled-real preconditioner override on the restricted port MPI
  // communicator while leaving the full 3D linear solver on its default real factorization.
  // The global real-valued preconditioner approximation must not silently disable the
  // explicit per-port choice.
  setup["Solver"]["Linear"]["ComplexCoarseSolve"] = false;
  setup["Solver"]["Linear"]["PCMatReal"] = true;
  bool first_port = true;
  for (auto &port : setup["Boundaries"]["WavePort"])
  {
    port["ComplexCoarseSolve"] = true;
    port["Active"] = false;
    port["IncludeInSynthesis"] = true;
    port["Excitation"] = first_port ? 1 : 0;
    first_port = false;
  }

  IoData iodata(setup, /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);

  const auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);
  for (const auto &[idx, data] : wp_op)
  {
    CHECK_FALSE(data.active);
    CHECK(data.include_in_synthesis);
    auto Mp =
        space_op.GetWavePortBoundaryMassMatrix<ComplexOperator>(idx, Operator::DIAG_ZERO);
    REQUIRE(Mp);
  }

  const double omega = 2.0 * std::numbers::pi *
                       iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(7.0);
  auto A2 = space_op.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
  CHECK_FALSE(A2);
  auto A2_complex = space_op.GetExtraSystemMatrix(std::complex<double>(omega, 1.0e-3),
                                                  Operator::DIAG_ZERO);
  CHECK_FALSE(A2_complex);
}

// The circuit-synthesis modal correction W(ω) = Σ_p g_full,p s_full,p s_full,pᵀ −
// g_scalar,p s_scalar,p s_scalar,pᵀ is folded into a fixed reduced pencil by tracking the
// port modal vectors s(ω) across the band. A homogeneous cross-section has a separable mode
// whose transverse shape is fixed (only k_n(ω) scales), so the sampled s(ω) span a rank-1
// subspace and a center-frozen shape is exact. A transversely inhomogeneous guide (slab)
// supports hybrid modes whose shape rotates with ω, so the samples span rank>=2 and a
// center-frozen single vector is inadequate. Verify both on the slab-loaded iris guide:
// (a) the s_full samples are genuinely rank>=2, (b) projecting onto the band-center shape
// leaves a large residual.
TEST_CASE("WavePortOperator-ModalCorrectionRotationSubspace",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  IoData iodata(LoadIrisWaveConfig(), /*print=*/false);
  auto mesh_io = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh_io);

  auto nd = [&](double f)
  { return iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f); };
  // Sample from just above the mode cutoff (~6.3 GHz), where the hybrid shape redistributes
  // fastest between slab and air, up through well-separated, to expose the rotation.
  const double f_lo = 6.5, f_hi = 13.0;
  const double w_ref = 2.0 * std::numbers::pi * nd(0.5 * (f_lo + f_hi));

  auto ports = space_op.GetModalCorrectionSynthesisPorts(w_ref);
  REQUIRE(!ports.empty());

  const int msamp = 9;
  bool checked_any = false;
  for (int port_idx : ports)
  {
    // Sample the full modal vector across the band (the band-center sample is the "frozen"
    // reference shape, picked as i_ref below).
    std::vector<std::unique_ptr<ComplexVector>> sf;
    std::vector<double> nf;
    for (int i = 0; i < msamp; i++)
    {
      const double fi = f_lo + (f_hi - f_lo) * i / (msamp - 1);
      auto smp = space_op.SampleModalCorrectionVectors(
          port_idx, std::complex<double>(2.0 * std::numbers::pi * nd(fi), 0.0));
      if (!smp.active)
      {
        continue;
      }
      nf.push_back(linalg::Norml2(comm, *smp.s_full));
      sf.push_back(std::move(smp.s_full));
    }
    const int m = static_cast<int>(sf.size());
    if (m < 2)
    {
      continue;  // inactive/cutoff port modes carry no correction to track
    }
    checked_any = true;

    // (a) Rank of the sampled subspace: the Hermitian Gram of the unit-normalized samples
    // has eigenvalues equal to the squared singular values of the stacked matrix. A
    // rotating mode has a non-negligible second singular value; a separable one is rank-1
    // (σ₂/σ₁ ~ 0).
    Eigen::MatrixXcd G(m, m);
    for (int i = 0; i < m; i++)
    {
      for (int j = 0; j < m; j++)
      {
        G(i, j) = linalg::Dot(comm, *sf[i], *sf[j]) / (nf[i] * nf[j]);
      }
    }
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> es(G);
    const auto sv = es.eigenvalues();  // ascending
    const double sigma1 = std::sqrt(std::max(0.0, sv(m - 1)));
    const double sigma2 = std::sqrt(std::max(0.0, sv(m - 2)));
    const double rank_ratio = sigma2 / std::max(sigma1, 1e-300);
    INFO("s_full sampled subspace σ₂/σ₁ = " << rank_ratio);
    CHECK(rank_ratio > 1.0e-3);  // decisively above the rank-1 numerical floor (~1e-13)

    // (b) Center-freeze error: project each sample onto the 1-D span of the band-center
    // shape and measure the relative residual. A frozen (rank-1) model would represent the
    // whole band by this single direction, so a large residual quantifies the rotation it
    // misses.
    const int i_ref = m / 2;
    const std::complex<double> ref_sq =
        linalg::Dot(comm, *sf[i_ref], *sf[i_ref]);  // ‖s_ref‖²
    double max_resid = 0.0;
    for (int i = 0; i < m; i++)
    {
      // Least-squares coefficient c = <s_ref, s_i> / ‖s_ref‖². linalg::Dot(a,b) = <b,a>
      // (conjugate on the first arg), so <s_ref, s_i> = Dot(s_i, s_ref).
      const std::complex<double> proj = linalg::Dot(comm, *sf[i], *sf[i_ref]) / ref_sq;
      ComplexVector d(*sf[i]);
      d.AXPY(-proj, *sf[i_ref]);  // s_i − proj·s_ref
      max_resid = std::max(max_resid, linalg::Norml2(comm, d) / nf[i]);
    }
    INFO("center-freeze max relative residual over band = " << max_resid);
    CHECK(max_resid > 0.1);  // freezing the shape at band center is inadequate
  }
  REQUIRE(checked_any);  // the slab hybrid port mode must be active and tracked
}

// Wave ports on a parallel plate guide along z (width w, gap h in um) with a London slab of
// thickness d above the gap, compared to the exact TM0 mode index from the dispersion
// relation p tanh(p h) = -(q/eps) coth(q d) with a free back face (tanh(q d) for a PEC back
// face), where p^2 = k0^2 (n^2 - 1), q^2 = 1/lambda^2 + p^2, and eps = 1 - 1/(k0 lambda)^2.
// The wide gap keeps n_eff below the default spectral shift of the port mode solve. The
// thin gap makes the mode slower than bulk waves (n_eff = 1.29 and 1.18), above the default
// shift, so it must be found with and without a Target.
TEST_CASE("WavePortOperator London slab", "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  constexpr double lambda = 0.1, w = 1.0, d = 0.1, l = 2.0, freq_ghz = 500.0;
  for (int c = 0; c < 6; c++)
  {
    // Wide gap and thin gap without a Target, and thin gap with one, with a free or PEC
    // back face.
    const double h = (c < 2) ? 5.0 : 0.2, target = (c < 4) ? 0.0 : 1.25;
    const bool pec_back = (c % 2 == 1);
    json ports = json::array({{{"Index", 1}, {"Attributes", {4}}, {"Excitation", true}},
                              {{"Index", 2}, {"Attributes", {5}}}});
    if (target > 0.0)
    {
      for (auto &port : ports)
      {
        port["Target"] = target;
      }
    }
    json setup = {
        {"Problem", {{"Type", "Driven"}, {"Output", ""}}},
        {"Model", {{"Mesh", "london_slab.mesh"}, {"L0", 1.0e-6}}},
        {"Domains",
         {{"Materials", json::array({{{"Attributes", {1}}},
                                     {{"Attributes", {2}}, {"LondonDepth", lambda}}})}}},
        {"Boundaries",
         {{"PEC", {{"Attributes", pec_back ? json({1, 2}) : json({1})}}},
          {"WavePort", ports}}},
        {"Solver",
         {{"Order", 2},
          {"Driven",
           {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {freq_ghz}}}})}}}}}};
    IoData iodata(setup, /*print=*/false);

    // Hexahedra: attribute 1 for the gap and 2 for the slab; boundary attributes 1 (y = 0),
    // 2 (y = h + d), 3 (x = 0, w), 4 (z = 0), and 5 (z = l).
    constexpr int nx = 2, ny_gap = 8, ny_slab = 8, nz = 2, ny = ny_gap + ny_slab;
    auto smesh = std::make_unique<mfem::Mesh>(
        3, (nx + 1) * (ny + 1) * (nz + 1), nx * ny * nz, 2 * (nx * nz + ny * nz + nx * ny));
    for (int k = 0; k <= nz; k++)
    {
      for (int j = 0; j <= ny; j++)
      {
        const double y = (j <= ny_gap) ? h * j / ny_gap : h + d * (j - ny_gap) / ny_slab;
        for (int i = 0; i <= nx; i++)
        {
          smesh->AddVertex(w * i / nx, y, l * k / nz);
        }
      }
    }
    auto v = [&](int i, int j, int k) { return i + (nx + 1) * (j + (ny + 1) * k); };
    for (int k = 0; k < nz; k++)
    {
      for (int j = 0; j < ny; j++)
      {
        for (int i = 0; i < nx; i++)
        {
          smesh->AddHex(v(i, j, k), v(i + 1, j, k), v(i + 1, j + 1, k), v(i, j + 1, k),
                        v(i, j, k + 1), v(i + 1, j, k + 1), v(i + 1, j + 1, k + 1),
                        v(i, j + 1, k + 1), (j < ny_gap) ? 1 : 2);
        }
      }
    }
    for (int k = 0; k < nz; k++)
    {
      for (int i = 0; i < nx; i++)
      {
        smesh->AddBdrQuad(v(i, 0, k), v(i, 0, k + 1), v(i + 1, 0, k + 1), v(i + 1, 0, k),
                          1);
        smesh->AddBdrQuad(v(i, ny, k), v(i + 1, ny, k), v(i + 1, ny, k + 1),
                          v(i, ny, k + 1), 2);
      }
      for (int j = 0; j < ny; j++)
      {
        smesh->AddBdrQuad(v(0, j, k), v(0, j + 1, k), v(0, j + 1, k + 1), v(0, j, k + 1),
                          3);
        smesh->AddBdrQuad(v(nx, j, k), v(nx, j, k + 1), v(nx, j + 1, k + 1),
                          v(nx, j + 1, k), 3);
      }
    }
    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        smesh->AddBdrQuad(v(i, j, 0), v(i, j + 1, 0), v(i + 1, j + 1, 0), v(i + 1, j, 0),
                          4);
        smesh->AddBdrQuad(v(i, j, nz), v(i + 1, j, nz), v(i + 1, j + 1, nz),
                          v(i, j + 1, nz), 5);
      }
    }
    smesh->FinalizeHexMesh(1, 1, true);
    iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
    iodata.NondimensionalizeInputs(smesh);
    std::vector<std::unique_ptr<Mesh>> mesh_vec;
    mesh_vec.push_back(
        std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, *smesh)));
    SpaceOperator space_op(iodata, mesh_vec);

    auto &wp_op = space_op.GetWavePortOp();
    REQUIRE(wp_op.Size() == 2);
    const double omega =
        2.0 * std::numbers::pi *
        iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_ghz);
    wp_op.PrepareFrequency(omega);
    const double k0 =
        2.0 * std::numbers::pi * freq_ghz * 1.0e9 / electromagnetics::c0_ * 1.0e-6;
    const double eps = 1.0 - 1.0 / (k0 * k0 * lambda * lambda);
    auto F = [&](double n)
    {
      const double p = k0 * std::sqrt(n * n - 1.0);
      const double q = std::sqrt(1.0 / (lambda * lambda) + p * p);
      const double g = pec_back ? std::tanh(q * d) : 1.0 / std::tanh(q * d);
      return p * std::tanh(p * h) + q * g / eps;
    };
    double lo = 1.0 + 1.0e-12, hi = 10.0;
    for (int it = 0; it < 200; it++)
    {
      const double mid = 0.5 * (lo + hi);
      ((F(mid) < 0.0) ? lo : hi) = mid;
    }
    const double n_exact = 0.5 * (lo + hi);
    for (const auto &[idx, data] : wp_op)
    {
      const double n_eff = data.kn0.real() / omega;
      CAPTURE(h, target, pec_back, idx, n_exact, n_eff, data.kn0.imag() / omega);
      CHECK(std::abs(data.kn0.imag()) < 1.0e-6 * std::abs(data.kn0.real()));
      CHECK_THAT(n_eff, WithinRel(n_exact, 1.0e-7));
    }
  }
}

TEST_CASE("WavePortOperator absorbing boundaries on the port edges",
          "[waveportoperator][Serial][Parallel]")
{
  // The ports z = 0 and z = L of a box between PEC plates at y = 0 and y = H, with
  // absorbing sides at x = 0 and x = W, have the cross-section of
  // test::ExactAbsorbingParallelPlateKn, whose fundamental mode (m = 0) is the port mode,
  // with the absorbing boundary condition of the 3D solve, of first or second order, on
  // the edges of the ports. The two conditions give modes 1e-2 apart. With the
  // second-order condition, the m = 1 mode with Eₓ = 0, whose field along the guide, Eₙ,
  // varies along the absorbing edges, has the terms which couple Eₙ and Eₜ on them: next
  // to the m = 1 mode with Hₓ = 0, it is the second mode from the target n_eff = 0.76, and
  // the other modes are far from both. (The regression case
  // rectangular_guide_driven_absorbing_edges checks the port boundary condition with the
  // term of the second-order condition along these edges.)
  MPI_Comm comm = Mpi::World();
  constexpr double W = 1.0, H = 0.5, L = 0.5, freq_ghz = 0.5;
  const auto order_and_m = GENERATE(std::pair{1, 0}, std::pair{2, 0}, std::pair{2, 1});
  const int abc_order = order_and_m.first, m = order_and_m.second;
  auto Port = [m](int attr, bool excitation)
  {
    json port = {{"Index", attr == 1 ? 1 : 2}, {"Attributes", {attr}}};
    if (excitation)
    {
      port["Excitation"] = true;
    }
    if (m > 0)
    {
      port["Mode"] = 2;
      port["Target"] = 0.76;
    }
    return port;
  };
  // MakeCartesian3D boundary attributes: z = 0 is 1, y = 0 is 2, x = W is 3, y = H is 4,
  // x = 0 is 5, and z = L is 6.
  json setup = {
      {"Problem", {{"Type", "Driven"}, {"Output", ""}}},
      {"Model", {{"Mesh", "box.mesh"}, {"L0", 1.0}}},
      {"Domains", {{"Materials", json::array({{{"Attributes", {1}}}})}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {2, 4}}}},
        {"Absorbing", {{"Attributes", {3, 5}}, {"Order", abc_order}}},
        {"WavePort", json::array({Port(1, true), Port(6, false)})}}},
      {"Solver",
       {{"Order", 2},
        {"Driven",
         {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {freq_ghz}}}})}}}}}};
  IoData iodata(setup, /*print=*/false);
  auto smesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(8, 4, 1, mfem::Element::HEXAHEDRON, W, H, L));
  iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
  iodata.NondimensionalizeInputs(smesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, *smesh)));
  auto space_op = std::make_unique<SpaceOperator>(iodata, mesh);
  auto &wp_op = space_op->GetWavePortOp();
  REQUIRE(wp_op.Size() == 2);
  const double omega =
      2.0 * std::numbers::pi *
      iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_ghz);
  wp_op.PrepareFrequency(omega);
  const double k0 = 2.0 * std::numbers::pi * freq_ghz * 1.0e9 / electromagnetics::c0_;
  const auto n_exact = test::ExactAbsorbingParallelPlateKn(W, H, k0, m, abc_order) / k0;
  const auto n_other = test::ExactAbsorbingParallelPlateKn(W, H, k0, m, 3 - abc_order) / k0;
  CHECK(std::abs(n_other - n_exact) > 1.0e-2 * std::abs(n_exact));
  for (const auto &[idx, data] : wp_op)
  {
    const std::complex<double> n_eff = data.kn0 / omega;
    CAPTURE(abc_order, m, idx, n_eff, n_exact, n_other);
    CHECK(std::abs(n_eff - n_exact) < (m == 0 ? 1.0e-5 : 1.0e-3) * std::abs(n_exact));
  }
}

TEST_CASE("WavePortOperator WavePortPEC on second-order absorbing edges",
          "[waveportoperator][Serial][Parallel]")
{
  // The box of "WavePortOperator absorbing boundaries on the port edges", with second-order
  // absorbing sides which are also "WavePortPEC": PEC for the port mode solves, so the
  // ports have the TE10 mode of a PEC rectangle, with kₙ² = k₀² - (π/W)², and the
  // absorbing sides have no second-order terms on their edges, nor the port boundary
  // condition along them.
  MPI_Comm comm = Mpi::World();
  constexpr double W = 1.0, H = 0.5, L = 0.5, freq_ghz = 0.5;
  const bool waveport_pec = GENERATE(false, true);
  json setup = {
      {"Problem", {{"Type", "Driven"}, {"Output", ""}}},
      {"Model", {{"Mesh", "box.mesh"}, {"L0", 1.0}}},
      {"Domains", {{"Materials", json::array({{{"Attributes", {1}}}})}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {2, 4}}}},
        {"Absorbing", {{"Attributes", {3, 5}}, {"Order", 2}}},
        {"WavePort", json::array({{{"Index", 1}, {"Attributes", {1}}, {"Excitation", true}},
                                  {{"Index", 2}, {"Attributes", {6}}}})}}},
      {"Solver",
       {{"Order", 2},
        {"Driven",
         {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {freq_ghz}}}})}}}}}};
  if (waveport_pec)
  {
    setup["Boundaries"]["WavePortPEC"] = {{"Attributes", {3, 5}}};
  }
  IoData iodata(setup, /*print=*/false);
  auto smesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(8, 4, 1, mfem::Element::HEXAHEDRON, W, H, L));
  iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
  iodata.NondimensionalizeInputs(smesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, *smesh)));
  SpaceOperator space_op(iodata, mesh);
  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() == 2);
  const double omega =
      2.0 * std::numbers::pi *
      iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_ghz);
  wp_op.PrepareFrequency(omega);
  const double k0 = 2.0 * std::numbers::pi * freq_ghz * 1.0e9 / electromagnetics::c0_;
  const double n_pec = std::sqrt(1.0 - std::pow(std::numbers::pi / (W * k0), 2));
  for (const auto &[idx, data] : wp_op)
  {
    const std::complex<double> n_eff = data.kn0 / omega;
    CAPTURE(waveport_pec, idx, n_eff, n_pec);
    CHECK(data.second_order_farfield_edges == !waveport_pec);
    if (waveport_pec)
    {
      CHECK(data.farfield_edges.empty());
      CHECK(std::abs(n_eff - n_pec) < 1.0e-4 * n_pec);
    }
    else
    {
      CHECK(std::abs(n_eff - n_pec) > 1.0e-2 * n_pec);
    }
  }
}

TEST_CASE("WavePortOperator edge term of second-order absorbing boundaries",
          "[waveportoperator][Serial][Parallel]")
{
  // The ports of the box of "WavePortOperator absorbing boundaries on the port edges", with
  // second-order absorbing sides, have the term of the second-order condition along their
  // edges on them in the full n×H form of the mode (here 0.18 of its face term), and so in
  // the modal correction W: the complex-frequency path of eigenmode simulations and circuit
  // synthesis (EvaluateComplex), at a real frequency, gives the W of driven simulations
  // (GetModalCorrectionOperator).
  MPI_Comm comm = Mpi::World();
  constexpr double W = 1.0, H = 0.5, L = 0.5, freq_ghz = 0.5;
  json setup = {
      {"Problem", {{"Type", "Driven"}, {"Output", ""}}},
      {"Model", {{"Mesh", "box.mesh"}, {"L0", 1.0}}},
      {"Domains", {{"Materials", json::array({{{"Attributes", {1}}}})}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {2, 4}}}},
        {"Absorbing", {{"Attributes", {3, 5}}, {"Order", 2}}},
        {"WavePort", json::array({{{"Index", 1}, {"Attributes", {1}}, {"Excitation", true}},
                                  {{"Index", 2}, {"Attributes", {6}}}})}}},
      {"Solver",
       {{"Order", 2},
        {"Driven",
         {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {freq_ghz}}}})}}}}}};
  IoData iodata(setup, /*print=*/false);
  auto smesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(8, 4, 1, mfem::Element::HEXAHEDRON, W, H, L));
  iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
  iodata.NondimensionalizeInputs(smesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, *smesh)));
  SpaceOperator space_op(iodata, mesh);
  auto &wp_op = space_op.GetWavePortOp();
  auto &nd_fespace = space_op.GetNDSpace();
  const auto &dbc_tdof_list = space_op.GetNDDbcTDofLists().back();
  const double omega =
      2.0 * std::numbers::pi *
      iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_ghz);
  wp_op.SetSynthesisEigTol(1.0e-11, 1.0e-12);

  const int n = nd_fespace.GetTrueVSize();
  ComplexVector x(n), y_real(n), y_complex(n);
  x.UseDevice(true);
  for (auto *y : {&y_real, &y_complex})
  {
    y->UseDevice(true);
    *y = 0.0;
  }
  x.Real().Randomize(1);
  x.Imag().Randomize(2);
  linalg::SetSubVector(x, dbc_tdof_list, 0.0);

  auto W_real = wp_op.GetModalCorrectionOperator(omega, nd_fespace, dbc_tdof_list);
  REQUIRE(W_real);
  W_real->Mult(x, y_real);
  const auto contribution = wp_op.EvaluateComplex(omega, true, nd_fespace, dbc_tdof_list);
  REQUIRE(contribution.available);
  REQUIRE(contribution.W);
  contribution.W->Mult(x, y_complex);

  // The edge term and the face term of the full n×H form of the mode of each port.
  for (const auto &[idx, data] : wp_op)
  {
    auto cr = data.GetModeExcitationCoefficientReal(true);
    auto ci = data.GetModeExcitationCoefficientImag(true);
    REQUIRE(data.GetModeEdgeIntegrator(false, 1.0));
    double norm[2] = {0.0, 0.0};
    mfem::Array<int> marker(data.GetAttrMarker());
    for (int k = 0; k < 2; k++)
    {
      mfem::LinearForm lr(&nd_fespace.Get()), li(&nd_fespace.Get());
      if (k == 0)
      {
        lr.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(*cr), marker);
        li.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(*ci), marker);
      }
      else
      {
        lr.AddBoundaryIntegrator(data.GetModeEdgeIntegrator(false, 1.0).release(), marker);
        li.AddBoundaryIntegrator(data.GetModeEdgeIntegrator(true, 1.0).release(), marker);
      }
      ComplexVector v(n);
      v.UseDevice(true);
      for (auto [lf, t] : {std::pair{&lr, &v.Real()}, std::pair{&li, &v.Imag()}})
      {
        lf->UseFastAssembly(false);
        lf->Assemble();
        nd_fespace.GetProlongationMatrix()->MultTranspose(*lf, *t);
      }
      norm[k] = linalg::Norml2(comm, v);
    }
    CAPTURE(idx, norm[0], norm[1]);
    CHECK(norm[1] > 0.1 * norm[0]);
    CHECK(norm[1] < 0.3 * norm[0]);
  }

  auto RelDiff = [&](const ComplexVector &a, const ComplexVector &b)
  {
    ComplexVector d(a);
    linalg::AXPY(std::complex<double>(-1.0, 0.0), b, d);
    return linalg::Norml2(comm, d) / linalg::Norml2(comm, b);
  };
  CAPTURE(RelDiff(y_complex, y_real));
  CHECK(RelDiff(y_complex, y_real) < 1.0e-6);
}

TEST_CASE("WavePortOperator mode which gains energy on second-order absorbing edges",
          "[waveportoperator][Serial][Parallel]")
{
  // The ports z = 0 and z = L of a box with the cross-section of "ModeEigenSolver slow
  // modes on second-order absorbing edges", a slab of permittivity 11.45 and thickness d on
  // a PMC plane y = 0 under the absorbing boundary y = H, between PEC sides: with the
  // second-order absorbing boundary condition, the port mode, the TE0 mode of the slab,
  // gains energy along the port, and each port warns about it.
  MPI_Comm comm = Mpi::World();
  constexpr double W = 1.0e-3, H = 5.0e-3, L = 2.0e-3, d = 3.0e-3, freq_ghz = 7.0;
  const int abc_order = GENERATE(1, 2);
  // MakeCartesian3D boundary attributes: z = 0 is 1, y = 0 is 2, x = W is 3, y = H is 4,
  // x = 0 is 5, and z = L is 6.
  json setup = {
      {"Problem", {{"Type", "Driven"}, {"Output", ""}}},
      {"Model", {{"Mesh", "box.mesh"}, {"L0", 1.0}}},
      {"Domains",
       {{"Materials", json::array({{{"Attributes", {1}}, {"Permittivity", 11.45}},
                                   {{"Attributes", {2}}}})}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {3, 5}}}},
        {"Absorbing", {{"Attributes", {4}}, {"Order", abc_order}}},
        {"WavePort", json::array({{{"Index", 1}, {"Attributes", {1}}, {"Excitation", true}},
                                  {{"Index", 2}, {"Attributes", {6}}}})}}},
      {"Solver",
       {{"Order", 2},
        {"Driven",
         {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {freq_ghz}}}})}}}}}};
  IoData iodata(setup, /*print=*/false);
  auto smesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 10, 2, mfem::Element::HEXAHEDRON, W, H, L));
  mfem::Vector center(3);
  for (int e = 0; e < smesh->GetNE(); e++)
  {
    smesh->GetElementCenter(e, center);
    smesh->SetAttribute(e, (center(1) < d) ? 1 : 2);
  }
  smesh->SetAttributes();
  iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
  iodata.NondimensionalizeInputs(smesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, *smesh)));
  SpaceOperator space_op(iodata, mesh);
  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() == 2);
  const double omega =
      2.0 * std::numbers::pi *
      iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_ghz);
  const auto out = test::CaptureStdout([&] { wp_op.PrepareFrequency(omega); });
  for (const auto &[idx, data] : wp_op)
  {
    const std::complex<double> n_eff = data.kn0 / omega;
    CAPTURE(abc_order, idx, n_eff);
    CHECK(n_eff.real() > std::sqrt(2.0));
    CHECK((n_eff.imag() > 0.0) == (abc_order > 1));
  }
  if (Mpi::Root(comm))
  {
    CAPTURE(abc_order);
    CHECK((out.find("with field on second-order absorbing edges which are not passive") !=
           std::string::npos) == (abc_order > 1));
  }
}

TEST_CASE("WavePortOperator warns once when roundoff limits the accuracy of its mode",
          "[waveportoperator][Serial][Parallel]")
{
  // The ports z = 0 and z = 1 of a parallel-plate guide 1 wide, 0.4 high and 1 long in
  // units of L0, with PEC plates y = 0 and y = 0.4 and PMC sides, of TEM mode n_eff = 1: a
  // guide 1 cm wide, or a guide 10 nm wide with elements of a few nanometers, where
  // roundoff limits the accuracy of the mode at 10 and 20 GHz. Each port then warns once.
  MPI_Comm comm = Mpi::World();
  const double L0 = GENERATE(1.0e-2, 1.0e-8);
  // MakeCartesian3D boundary attributes: z = 0 is 1, y = 0 is 2, x = 1 is 3, y = 0.4 is 4,
  // x = 0 is 5, and z = 1 is 6.
  json setup = {
      {"Problem", {{"Type", "Driven"}, {"Output", ""}}},
      {"Model", {{"Mesh", "box.mesh"}, {"L0", L0}}},
      {"Domains", {{"Materials", json::array({{{"Attributes", {1}}}})}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {2, 4}}}},
        {"WavePort", json::array({{{"Index", 1}, {"Attributes", {1}}, {"Excitation", true}},
                                  {{"Index", 2}, {"Attributes", {6}}}})}}},
      {"Solver",
       {{"Order", 1},
        {"Driven", {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {10.0}}}})}}}}}};
  IoData iodata(setup, /*print=*/false);
  auto smesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON, 1.0, 0.4, 1.0));
  iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
  iodata.NondimensionalizeInputs(smesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, *smesh)));
  SpaceOperator space_op(iodata, mesh);
  auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() == 2);
  std::string out;
  for (const double freq_ghz : {10.0, 20.0})
  {
    const double omega =
        2.0 * std::numbers::pi *
        iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_ghz);
    out += test::CaptureStdout([&] { wp_op.PrepareFrequency(omega); });
    for (const auto &[idx, data] : wp_op)
    {
      const std::complex<double> n_eff = data.kn0 / omega;
      CAPTURE(L0, freq_ghz, idx, n_eff);
      CHECK(std::abs(n_eff - 1.0) < ((L0 < 1.0e-6) ? 1.0e-3 : 1.0e-9));
    }
  }
  if (Mpi::Root(comm))
  {
    CAPTURE(L0);
    for (const int attr : {1, 6})
    {
      const auto warning = fmt::format("Roundoff limits the accuracy of the propagation "
                                       "constant of the mode of the wave port with "
                                       "attributes {} (",
                                       attr);
      int count = 0;
      for (auto pos = out.find(warning); pos != std::string::npos;
           pos = out.find(warning, pos + 1))
      {
        count++;
      }
      CAPTURE(attr);
      CHECK(count == ((L0 < 1.0e-6) ? 1 : 0));
    }
  }
}

TEST_CASE("WavePortOperator anisotropic permeability",
          "[waveportoperator][Serial][Parallel]")
{
  // The port z = 0 of a PEC box W x H x L with μ = diag(μx, μy, μz) has the modes of
  // "ModeEigenSolver anisotropic permeability": the mode with E along y, varying along x,
  // has kₙ² = μx (k₀² - (π/W)²/μz), that with E along x, varying along y, kₙ² = μy (k₀² -
  // (π/H)²/μz), and with the uniaxial μ = diag(μₜ, μₜ, μz), the TM11 mode has kₙ² = μₜ k₀²
  // - (π/W)² - (π/H)², independent of μz. For μ with the principal values (2, 1.5, 1)
  // rotated by 30 degrees about y, tilted from the port normal, the mode with E along y has
  // kₙ² = μxx (k₀² - (μ⁻¹)zz (π/W)²). The in-plane magnetic field of the mode, of its n×H
  // and of the port boundary condition, has the inverse permeability rotated by 90 degrees
  // as well: for the first mode, with the voltage V = E₀ H across the guide at x = W/2,
  // Z_PV = 2 (H/W) Z₀ k₀ μx / kₙ.
  MPI_Comm comm = Mpi::World();
  constexpr double W = 1.0, H = 0.4, L = 0.25, freq_ghz = 0.5;
  const double k0 = 2.0 * std::numbers::pi * freq_ghz * 1.0e9 / electromagnetics::c0_;
  const double c = std::cos(std::numbers::pi / 6.0), s = std::sin(std::numbers::pi / 6.0);
  struct Mode
  {
    std::array<double, 3> mu;
    std::array<std::array<double, 3>, 3> axes;
    double kn2;
    bool te10;
  };
  const std::array<std::array<double, 3>, 3> identity = {
      {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
  const double mu_xx = 2.0 * c * c + s * s, muinv_zz = 0.5 * s * s + c * c;
  const Mode modes[] = {{{2.0, 3.0, 1.0},
                         identity,
                         2.0 * (k0 * k0 - std::pow(std::numbers::pi / W, 2)),
                         true},
                        {{2.0, 3.0, 1.0},
                         identity,
                         3.0 * (k0 * k0 - std::pow(std::numbers::pi / H, 2)),
                         false},
                        {{1.5, 1.5, 1.0},
                         identity,
                         1.5 * k0 * k0 - std::pow(std::numbers::pi / W, 2) -
                             std::pow(std::numbers::pi / H, 2),
                         false},
                        {{2.0, 1.5, 1.0},
                         {{{c, 0.0, -s}, {0.0, 1.0, 0.0}, {s, 0.0, c}}},
                         mu_xx * (k0 * k0 - muinv_zz * std::pow(std::numbers::pi / W, 2)),
                         false}};
  for (const auto &mode : modes)
  {
    const double kn_exact = std::sqrt(mode.kn2);
    // MakeCartesian3D boundary attributes: z = 0 is 1, and the other faces 2 to 6.
    json port = {{"Index", 1},          {"Attributes", {1}},
                 {"Excitation", true},  {"Target", kn_exact / k0},
                 {"EigenTol", 1.0e-10}, {"KSPTol", 1.0e-10}};
    if (mode.te10)
    {
      port["VoltagePath"] = json::array({{0.5 * W, 0.0, 0.0}, {0.5 * W, H, 0.0}});
    }
    json setup = {
        {"Problem", {{"Type", "Driven"}, {"Output", ""}}},
        {"Model", {{"Mesh", "box.mesh"}, {"L0", 1.0}}},
        {"Domains",
         {{"Materials", json::array({{{"Attributes", {1}},
                                      {"Permeability", mode.mu},
                                      {"MaterialAxes", mode.axes}}})}}},
        {"Boundaries",
         {{"PEC", {{"Attributes", {2, 3, 4, 5, 6}}}}, {"WavePort", json::array({port})}}},
        {"Solver",
         {{"Order", 2},
          {"Driven",
           {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {freq_ghz}}}})}}}}}};
    IoData iodata(setup, /*print=*/false);
    auto smesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(30, 12, 1, mfem::Element::HEXAHEDRON, W, H, L));
    iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
    iodata.NondimensionalizeInputs(smesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, *smesh)));
    SpaceOperator space_op(iodata, mesh);

    auto &wp_op = space_op.GetWavePortOp();
    REQUIRE(wp_op.Size() == 1);
    const double omega =
        2.0 * std::numbers::pi *
        iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_ghz);
    wp_op.PrepareFrequency(omega);
    for (const auto &[idx, data] : wp_op)
    {
      const std::complex<double> n_eff = data.kn0 / omega;
      CAPTURE(mode.mu, n_eff, kn_exact / k0);
      CHECK(std::abs(n_eff - kn_exact / k0) < 1.0e-5 * kn_exact / k0);
      if (mode.te10)
      {
        const double Z_PV =
            data.GetCharacteristicImpedance().real() * electromagnetics::Z0_;
        const double Z_PV_exact =
            2.0 * (H / W) * electromagnetics::Z0_ * k0 * mode.mu[0] / kn_exact;
        CAPTURE(Z_PV, Z_PV_exact);
        CHECK_THAT(Z_PV, WithinRel(Z_PV_exact, 1.0e-4));
      }
    }
  }
}

// The traces of cpw_wave_uniform are interior PEC sheets crossing the wave ports when the
// mesh is not cracked. Refining the elements next to the ports on one side of the trace
// plane makes the port submeshes nonconforming, with master edges on the unrefined side of
// the trace lines which have no boundary elements: the port DoFs on the PEC segments must
// be essential (masters included), and no others.
TEST_CASE("WavePortOperator-InteriorPECOnNonconformingPorts",
          "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  json setup = LoadCpwWaveConfig();
  setup["Model"]["CrackInternalBoundaryElements"] = false;
  IoData iodata(setup, /*print=*/false);

  std::vector<std::unique_ptr<Mesh>> mesh_io;
  {
    auto smesh = mesh::Load(iodata, comm);
    if (smesh)
    {
      // Plane of the interior PEC boundary elements (coordinate axis and value).
      const auto &pec = iodata.boundaries.pec.attributes;
      mfem::Vector lo(3), hi(3);
      lo = mfem::infinity();
      hi = -mfem::infinity();
      for (int be = 0; be < smesh->GetNBE(); be++)
      {
        int e1, e2;
        smesh->GetFaceElements(smesh->GetBdrElementFaceIndex(be), &e1, &e2);
        if (e2 < 0 ||
            std::find(pec.begin(), pec.end(), smesh->GetBdrAttribute(be)) == pec.end())
        {
          continue;
        }
        mfem::Array<int> v;
        smesh->GetBdrElementVertices(be, v);
        for (int i : v)
        {
          for (int d = 0; d < 3; d++)
          {
            lo(d) = std::min(lo(d), smesh->GetVertex(i)[d]);
            hi(d) = std::max(hi(d), smesh->GetVertex(i)[d]);
          }
        }
      }
      int axis = -1;
      for (int d = 0; d < 3; d++)
      {
        if (hi(d) - lo(d) < 1.0e-9 * (1.0 + std::abs(lo(d))))
        {
          axis = d;
        }
      }
      REQUIRE(axis >= 0);

      // Refine the elements next to the wave ports on one side of the trace plane.
      std::vector<int> port_attrs;
      for (const auto &[idx, data] : iodata.boundaries.waveport)
      {
        port_attrs.insert(port_attrs.end(), data.attributes.begin(), data.attributes.end());
      }
      smesh->EnsureNCMesh(true);
      mfem::Array<int> marked;
      mfem::Vector c(3);
      for (int be = 0; be < smesh->GetNBE(); be++)
      {
        if (std::find(port_attrs.begin(), port_attrs.end(), smesh->GetBdrAttribute(be)) ==
            port_attrs.end())
        {
          continue;
        }
        int e1, e2;
        smesh->GetFaceElements(smesh->GetBdrElementFaceIndex(be), &e1, &e2);
        smesh->GetElementCenter(e1, c);
        if (c(axis) > lo(axis))
        {
          marked.Append(e1);
        }
      }
      marked.Sort();
      marked.Unique();
      smesh->GeneralRefinement(marked, 1, 0);
    }
    if (iodata.model.Lc <= 0.0)
    {
      iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
    }
    iodata.NondimensionalizeInputs(smesh);
    mesh_io.push_back(
        std::make_unique<Mesh>(mesh::Partition(iodata, std::move(smesh), comm)));
  }
  SpaceOperator space_op(iodata, mesh_io);
  const auto &wp_op = space_op.GetWavePortOp();
  REQUIRE(wp_op.Size() > 0);

  // Numbers of checked true DoFs on the Dirichlet segments and off them, and on master
  // edges.
  int counts[3] = {0, 0, 0};
  for (const auto &[idx, data] : wp_op)
  {
    const auto &nd_fes = data.GetNDSpace().Get();
    const auto &h1_fes = data.GetH1Space().Get();
    const auto &port_mesh = *nd_fes.GetParMesh();
    REQUIRE(port_mesh.Nonconforming());
    const int nd_size = nd_fes.GetTrueVSize();
    std::vector<bool> nd_dbc(nd_size, false), h1_dbc(h1_fes.GetTrueVSize(), false);
    for (auto t : data.GetDbcTDofList())
    {
      if (t < nd_size)
      {
        nd_dbc[t] = true;
      }
      else
      {
        h1_dbc[t - nd_size] = true;
      }
    }

    // Segments of the Dirichlet boundary elements of the port submesh (PEC, AuxPEC and the
    // other wave ports, as in the WavePortOperator constructor), gathered from all ranks.
    // Coordinates are taken from the mesh nodes: the vertex coordinates of nonconforming
    // submeshes do not follow their vertex numbering.
    std::vector<int> dbc(iodata.boundaries.pec.attributes.begin(),
                         iodata.boundaries.pec.attributes.end());
    dbc.insert(dbc.end(), iodata.boundaries.auxpec.attributes.begin(),
               iodata.boundaries.auxpec.attributes.end());
    for (const auto &[other_idx, other_data] : iodata.boundaries.waveport)
    {
      if (other_idx != idx && other_data.active)
      {
        dbc.insert(dbc.end(), other_data.attributes.begin(), other_data.attributes.end());
      }
    }
    const int sdim = port_mesh.SpaceDimension();
    std::vector<double> segs;
    for (int be = 0; be < port_mesh.GetNBE(); be++)
    {
      if (std::find(dbc.begin(), dbc.end(), port_mesh.GetBdrAttribute(be)) == dbc.end())
      {
        continue;
      }
      mfem::Array<int> v;
      port_mesh.GetBdrElementVertices(be, v);
      for (int i : v)
      {
        double x[3];
        port_mesh.GetNode(i, x);
        segs.insert(segs.end(), x, x + sdim);
      }
    }
    int nloc = static_cast<int>(segs.size()), nproc = Mpi::Size(comm);
    std::vector<int> sizes(nproc), displs(nproc, 0);
    MPI_Allgather(&nloc, 1, MPI_INT, sizes.data(), 1, MPI_INT, comm);
    for (int r = 1; r < nproc; r++)
    {
      displs[r] = displs[r - 1] + sizes[r - 1];
    }
    std::vector<double> all_segs(displs.back() + sizes.back());
    MPI_Allgatherv(segs.data(), nloc, MPI_DOUBLE, all_segs.data(), sizes.data(),
                   displs.data(), MPI_DOUBLE, comm);
    auto OnDbc = [&](const double *x)
    {
      for (std::size_t k = 0; k < all_segs.size(); k += 2 * sdim)
      {
        const double *a = &all_segs[k], *b = &all_segs[k + sdim];
        double ab2 = 0.0, ax_ab = 0.0, ax2 = 0.0;
        for (int d = 0; d < sdim; d++)
        {
          ab2 += (b[d] - a[d]) * (b[d] - a[d]);
          ax_ab += (x[d] - a[d]) * (b[d] - a[d]);
          ax2 += (x[d] - a[d]) * (x[d] - a[d]);
        }
        const double t = ax_ab / ab2;
        if (t > -1.0e-9 && t < 1.0 + 1.0e-9 && ax2 - t * t * ab2 < 1.0e-12 * ab2)
        {
          return true;
        }
      }
      return false;
    };
    auto Check = [&](const mfem::ParFiniteElementSpace &fes, const std::vector<bool> &ess,
                     const mfem::Array<int> &dofs, bool on_dbc, bool master)
    {
      for (auto d : dofs)
      {
        const int t = fes.GetLocalTDofNumber((d >= 0) ? d : -1 - d);
        if (t < 0)
        {
          continue;
        }
        CHECK(ess[t] == on_dbc);
        counts[on_dbc ? 0 : 1]++;
        counts[2] += (on_dbc && master);
      }
    };
    const auto &edge_list = port_mesh.ncmesh->GetEdgeList();
    mfem::Array<int> v, dofs;
    mfem::Vector mid(sdim), x0(sdim), x1(sdim);
    for (int e = 0; e < port_mesh.GetNEdges(); e++)
    {
      port_mesh.GetEdgeVertices(e, v);
      port_mesh.GetNode(v[0], x0.GetData());
      port_mesh.GetNode(v[1], x1.GetData());
      add(0.5, x0, 0.5, x1, mid);
      const bool on_dbc = OnDbc(mid.GetData());
      const bool master =
          edge_list.GetMeshIdAndType(e).type == mfem::NCMesh::NCList::MeshIdType::MASTER;
      nd_fes.GetEdgeInteriorDofs(e, dofs);
      Check(nd_fes, nd_dbc, dofs, on_dbc, master);
      h1_fes.GetEdgeInteriorDofs(e, dofs);
      Check(h1_fes, h1_dbc, dofs, on_dbc, master);
    }
    for (int i = 0; i < port_mesh.GetNV(); i++)
    {
      h1_fes.GetVertexDofs(i, dofs);
      port_mesh.GetNode(i, x0.GetData());
      Check(h1_fes, h1_dbc, dofs, OnDbc(x0.GetData()), false);
    }
  }
  Mpi::GlobalSum(3, counts, comm);
  CHECK(counts[0] > 0);
  CHECK(counts[1] > 0);
  CHECK(counts[2] > 0);
}

// Wave ports crossed by an impedance, conductivity, or rational impedance sheet, or by a
// sheet which is PEC only for the port mode solve (WavePortPEC): the uncracked metal trace
// of the cpw example, which crosses the port faces. Where the sheet meets a port face, the
// port mesh has boundary elements with the attribute of the sheet, the same as for a PEC
// trace, on which the port mode solve applies the boundary condition of the sheet.
TEST_CASE("WavePortOperator-ImpedanceSheetEdges", "[waveportoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  constexpr int trace_attr = 11;

  // Numbers of boundary elements of each port mesh with the attribute of the trace, with
  // the given boundary condition on the trace.
  auto CountTraceEdges = [&](const std::string &type, const json &trace_bc)
  {
    json setup = LoadCpwWaveConfig();
    setup["Model"]["CrackInternalBoundaryElements"] = false;
    auto &boundaries = setup["Boundaries"];
    REQUIRE(boundaries["PEC"]["Attributes"] == json({8, 9, trace_attr}));
    if (type != "PEC")
    {
      boundaries["PEC"]["Attributes"] = {8, 9};
      json bc = trace_bc;
      bc["Attributes"] = json::array({trace_attr});
      // WavePortPEC is one boundary, the other types are arrays of boundaries.
      boundaries[type] = (type == "WavePortPEC") ? bc : json::array({bc});
    }
    IoData iodata(setup, /*print=*/false);
    auto mesh_io = LoadScaleParMesh(iodata, comm);
    SpaceOperator space_op(iodata, mesh_io);
    std::vector<int> counts;
    for (const auto &[idx, data] : space_op.GetWavePortOp())
    {
      const auto &port_mesh = *data.GetNDSpace().Get().GetParMesh();
      int n = 0;
      for (int be = 0; be < port_mesh.GetNBE(); be++)
      {
        n += (port_mesh.GetBdrAttribute(be) == trace_attr);
      }
      Mpi::GlobalSum(1, &n, comm);
      counts.push_back(n);
    }
    return counts;
  };
  const auto pec = CountTraceEdges("PEC", {});
  REQUIRE(pec.size() == 4);
  CHECK(*std::max_element(pec.begin(), pec.end()) > 0);
  const std::pair<std::string, json> sheets[] = {
      {"Impedance", {{"Rs", 1.0e-3}, {"Ls", 1.0e-12}}},
      {"Conductivity", {{"Conductivity", 5.0e7}}},
      {"RationalImpedance", {{"Numerator", {1.0e-12, 1.0e-3}}, {"Denominator", {1.0}}}},
      {"WavePortPEC", {}}};
  for (const auto &[type, bc] : sheets)
  {
    CAPTURE(type);
    CHECK(CountTraceEdges(type, bc) == pec);
  }
}

// The TEM mode of a coaxial line filled with one material propagates with the wave number
// of the material, kₙ = ω √(μ ε(ω)), also for a frequency-dependent ε(ω). The ports of the
// uniform line of coaxial_wave_losstan, filled with a Debye or a Djordjevic-Sarkar material
// instead, against this closed form, with ε(ω) from its configured parameters. The
// discrete TEM mode of a homogeneous line is a gradient field, which the Nédélec space
// represents exactly, so it agrees to the tolerance of the mode solve. The material is
// passive, Im{ε} < 0, so the port mode must be the one which decays along the line,
// exp(-i kₙ z) with Im{kₙ} < 0, not the growing one with the same kₙ².
TEST_CASE("WavePortOperator-DispersiveCoaxialTEM", "[waveportoperator][Serial][Parallel]")
{
  const std::complex<double> i(0.0, 1.0);
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "regression" / "input" / "coaxial";
  auto config = IoData::ParseAndValidate((dir / "wave_losstan.json").string().c_str());
  config["Model"]["Mesh"] = (dir / config["Model"]["Mesh"].get<std::string>()).string();
  config["Problem"]["Output"] = "";
  config["Domains"]["Materials"][0].erase("LossTan");
  for (auto &port : config["Boundaries"]["WavePort"])
  {
    port["EigenTol"] = 1.0e-10;
    port["KSPTol"] = 1.0e-12;
  }
  // ε(f) with f in GHz: a Debye relaxation at 10 GHz, or a Djordjevic-Sarkar material
  // between 10 MHz and 1 THz like an FR4 laminate.
  constexpr double eps_debye = 2.0, delta_debye = 1.0, tau = 0.016;  // ns
  constexpr double eps_ds = 3.8, strength = 0.1, f_lo = 0.01, f_hi = 1000.0;
  const std::vector<std::pair<json, std::function<std::complex<double>(double)>>> media = {
      {{{"HighFrequencyLimit", eps_debye},
        {"Terms",
         {{{"Type", "Debye"},
           {"DeltaPermittivity", delta_debye},
           {"RelaxationTime", tau}}}}},
       [&](double f)
       { return eps_debye + delta_debye / (1.0 + i * 2.0 * std::numbers::pi * f * tau); }},
      {{{"HighFrequencyLimit", eps_ds},
        {"Terms",
         {{{"Type", "DjordjevicSarkar"},
           {"Strength", strength},
           {"LowerFrequency", f_lo},
           {"UpperFrequency", f_hi}}}}},
       [&](double f)
       { return eps_ds + strength * std::log((i * f + f_hi) / (i * f + f_lo)); }}};
  const auto &[permittivity, eps] = media[GENERATE(0, 1)];
  CAPTURE(permittivity.dump());
  config["Domains"]["Materials"][0]["Permittivity"] = permittivity;
  IoData iodata(config, false);
  auto mesh = LoadScaleParMesh(iodata, Mpi::World());
  SpaceOperator space_op(iodata, mesh);
  auto &wave_port_op = space_op.GetWavePortOp();
  wave_port_op.SetSuppressOutput(true);
  for (const double f : {2.0, 6.0, 10.0})
  {
    const double omega = 2.0 * std::numbers::pi *
                         iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f);
    const std::complex<double> kn_closed = omega * std::sqrt(eps(f));  // μ = 1
    REQUIRE(kn_closed.imag() < 0.0);
    for (const int port : {1, 2})
    {
      const auto kn = wave_port_op.GetWavePortKn(port, omega);
      CAPTURE(f, port, kn, kn_closed);
      CHECK(std::abs(kn - kn_closed) <= 1.0e-8 * std::abs(kn_closed));
      CHECK(kn.real() > 0.0);
      CHECK(kn.imag() < -1.0e-3 * kn.real());  // Decaying, and lossy enough to tell
    }
  }
}

// Next to a resonance, at a complex frequency, a Lorentz medium has a permittivity far
// above Re ε at the real part of the frequency. The medium here has ε∞ = 2, Δε = 1, and a
// resonance at 10 GHz with a damping of 1 GHz. On the line Im{f} = 0.5 GHz through its
// pole, ε(f) is real: 12.5 at 9.5 + 0.5i GHz and 29.0 at 9.8 + 0.5i GHz, against Re ε of
// 7.3 at 9.5 GHz and 5.5 at 9.8 GHz. The eigenmode nonlinear solve evaluates its wave
// ports at such frequencies. In the coaxial line of coaxial_wave_losstan filled with the
// medium, the TEM mode, kₙ² = ω² μ ε(ω), must converge and be the selected mode, as at
// real frequencies (WavePortOperator-DispersiveCoaxialTEM).
TEST_CASE("WavePortOperator-LorentzCoaxialTEMComplexFrequency",
          "[waveportoperator][Serial][Parallel]")
{
  const std::complex<double> i(0.0, 1.0);
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "regression" / "input" / "coaxial";
  auto config = IoData::ParseAndValidate((dir / "wave_losstan.json").string().c_str());
  config["Model"]["Mesh"] = (dir / config["Model"]["Mesh"].get<std::string>()).string();
  config["Problem"]["Output"] = "";
  config["Domains"]["Materials"][0].erase("LossTan");
  for (auto &port : config["Boundaries"]["WavePort"])
  {
    port["EigenTol"] = 1.0e-10;
    port["KSPTol"] = 1.0e-12;
  }
  constexpr double eps_inf = 2.0, delta_eps = 1.0, f0 = 10.0, gamma = 1.0;  // f₀, γ in GHz
  config["Domains"]["Materials"][0]["Permittivity"] = {{"HighFrequencyLimit", eps_inf},
                                                       {"Terms",
                                                        {{{"Type", "Lorentz"},
                                                          {"DeltaPermittivity", delta_eps},
                                                          {"ResonanceFrequency", f0},
                                                          {"DampingFrequency", gamma}}}}};
  IoData iodata(config, false);
  auto mesh = LoadScaleParMesh(iodata, Mpi::World());
  SpaceOperator space_op(iodata, mesh);
  auto &wave_port_op = space_op.GetWavePortOp();
  wave_port_op.SetSuppressOutput(true);
  const double omega_per_GHz =
      2.0 * std::numbers::pi *
      iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(1.0);
  for (const std::complex<double> f : {9.5 + 0.5 * i, 9.8 + 0.5 * i})
  {
    const auto eps = eps_inf + delta_eps * f0 * f0 / (f0 * f0 - f * f + i * gamma * f);
    const std::complex<double> omega = omega_per_GHz * f;
    const auto kn2_closed = omega * omega * eps;  // μ = 1
    std::complex<double> kn = std::numeric_limits<double>::quiet_NaN();
    CAPTURE(f, eps, kn2_closed);
    CHECK_NOTHROW(kn = wave_port_op.GetWavePortKnComplex(1, omega));
    CAPTURE(kn * kn);
    CHECK(std::abs(kn * kn - kn2_closed) <= 1.0e-8 * std::abs(kn2_closed));
  }
}

TEST_CASE("Floquet incident wave has one watt time-averaged power",
          "[floquetport][timeaverage][Serial][Parallel]")
{
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "regression/input/floquet_lumped";
  std::ifstream input(dir / "floquet_lumped.json");
  auto setup = json::parse(input, nullptr, true, true);
  setup["Model"]["Mesh"] = (dir / setup["Model"]["Mesh"].get<std::string>()).string();
  setup["Problem"]["Output"] = "";
  IoData iodata(setup, false);
  const auto comm = Mpi::World();
  auto meshes = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, meshes);
  const double omega = iodata.solver.driven.sample_f.front();
  space_op.GetFloquetPortOp().Initialize(omega);
  const auto &port = space_op.GetFloquetPortOp().GetPort(1);
  const auto &mesh = space_op.GetNDSpace().GetParMesh();
  auto marker = mesh::AttrToMarker(mesh.bdr_attributes.Max(), port.GetAttrList());
  const double length = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
  const double area = mesh::GetSurfaceArea(mesh, marker) * length * length;
  // A normal-incidence vacuum plane wave: P = A |E_peak|² / (2 Z0) = 1 W.
  const double amplitude = iodata.units.Nondimensionalize<Units::ValueType::FIELD_E>(
      std::sqrt(2.0 * electromagnetics::Z0_ / area));
  const auto order = std::find_if(port.GetOrders().begin(), port.GetOrders().end(),
                                  [](const auto &o) { return o.m == 0 && o.n == 0; });
  REQUIRE(order != port.GetOrders().end());
  mfem::Vector field(order->e_pol[1]);  // TM at normal incidence.
  field *= amplitude;
  mfem::VectorConstantCoefficient coeff(field);
  GridFunction E(space_op.GetNDSpace(), true);
  E.Real().ProjectCoefficient(coeff);
  E.Imag() = 0.0;
  const auto S = port.GetAllSParameters(E, false).at({0, 0, false});
  CHECK_THAT(S.real(), WithinRel(1.0, 1.0e-10));
  CHECK_THAT(S.imag(), WithinAbs(0.0, 1.0e-10));
  ComplexVector e(space_op.GetNDSpace().GetTrueVSize()), rhs;
  E.Real().GetTrueDofs(e.Real());
  e.Imag() = 0.0;
  REQUIRE(space_op.GetExcitationVector2(1, omega, rhs));
  CHECK_THAT(iodata.units.Dimensionalize<Units::ValueType::POWER>(
                 std::abs(linalg::Dot(comm, e, rhs)) / (4.0 * omega)),
             WithinRel(1.0, 1.0e-10));
}
