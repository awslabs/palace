// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "eigensolver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <tuple>
#include <vector>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "drivers/fluxerrorestimator.hpp"
#include "fem/errorindicator.hpp"
#include "fem/fieldtransfer.hpp"
#include "fem/mesh.hpp"
#include "fem/shapederivativeform.hpp"
#include "linalg/arpack.hpp"
#include "linalg/divfree.hpp"
#include "linalg/energybalance.hpp"
#include "linalg/errorestimator.hpp"
#include "linalg/floquetcorrection.hpp"
#include "linalg/ksp.hpp"
#include "linalg/nleps.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/slepc.hpp"
#include "linalg/vector.hpp"
#include "models/identificationv2maxwellrun.hpp"
#include "models/lumpedportoperator.hpp"
#include "models/postoperator.hpp"
#include "models/sensitivity.hpp"
#include "models/spaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/enum_string.hpp"
#include "utils/iodata.hpp"
#include "utils/permittivitymodel.hpp"
#include "utils/timer.hpp"

namespace palace
{

using namespace std::complex_literals;

internal::ResponseCorrectedMass
internal::BuildResponseCorrectedMass(const ComplexOperator &mass, const Operator &response)
{
  MFEM_VERIFY(mass.Real(), "Response-corrected eigenmode mass requires a real part!");
  ResponseCorrectedMass corrected;
  auto corrected_real = std::make_unique<SumOperator>(*mass.Real());
  corrected_real->AddOperator(response);
  corrected.real = ApplyEssentialDiagonal(std::move(corrected_real), *mass.Real());
  corrected.op =
      std::make_unique<ComplexWrapperOperator>(corrected.real.get(), mass.Imag());
  return corrected;
}

internal::ResponseCorrectedMass
internal::BuildResponseCorrectedStiffness(const ComplexOperator &stiffness,
                                          const Operator &response_stiffness)
{
  MFEM_VERIFY(stiffness.Real(),
              "Response-corrected eigenmode stiffness requires a real part!");
  ResponseCorrectedMass corrected;
  auto corrected_real = std::make_unique<SumOperator>(*stiffness.Real());
  corrected_real->AddOperator(response_stiffness);
  corrected.real = ApplyEssentialDiagonal(std::move(corrected_real), *stiffness.Real());
  corrected.op =
      std::make_unique<ComplexWrapperOperator>(corrected.real.get(), stiffness.Imag());
  return corrected;
}

internal::ResponseCorrectedStiffnesses
internal::BuildResponseCorrectedStiffnesses(const ComplexOperator &stiffness,
                                            const ComplexOperator *seed_stiffness,
                                            const Operator &response_stiffness)
{
  ResponseCorrectedStiffnesses corrected;
  corrected.K = BuildResponseCorrectedStiffness(stiffness, response_stiffness);
  if (seed_stiffness)
  {
    corrected.Kp = BuildResponseCorrectedStiffness(*seed_stiffness, response_stiffness);
  }
  return corrected;
}

void internal::VerifySelfConsistentMagneticNonlinearSolver(
    bool magnetic_defect, NonlinearEigenSolver nonlinear_type)
{
  MFEM_VERIFY(!magnetic_defect || nonlinear_type != NonlinearEigenSolver::SLP,
              "The self-consistent response-corrected eigenmode solve "
              "(SurfaceResponseCorrection CorrectionMode \"SelfConsistent\" or \"Both\") "
              "with the magnetic (inductive) defect of loaded magnetic leaves is not "
              "supported with Solver.Eigenmode.NonlinearType \"SLP\" (wave ports or "
              "absorbing boundaries); use NonlinearType \"Hybrid\", CorrectionMode "
              "\"PostprocessOnly\", or SurfaceResponseCorrection \"Magnetic\": false "
              "(OI-EIGEN-SLP-MAGNETIC-SELF-CONSISTENT)!");
}

internal::EigenvalueTarget
internal::GetEigenvalueTarget(double target, bool lambda_eigenproblem,
                              EigenSolverBackend backend,
                              NonlinearEigenSolver nonlinear_type)
{
  if (lambda_eigenproblem)
  {
    EigenvalueSolver::WhichType which;
    if (backend == EigenSolverBackend::ARPACK)
    {
      // ARPACK searches the transformed spectrum. An eigenvalue just above iσ maps to a
      // large-magnitude negative imaginary value under shift-and-invert.
      which = EigenvalueSolver::WhichType::SMALLEST_IMAGINARY;
    }
    else if (nonlinear_type == NonlinearEigenSolver::SLP)
    {
      which = EigenvalueSolver::WhichType::TARGET_MAGNITUDE;
    }
    else
    {
      which = EigenvalueSolver::WhichType::TARGET_IMAGINARY;
    }
    return {1i * target, which};
  }

  // For μ = ω², an eigenvalue just below σ² maps to a large positive real value under
  // shift-and-invert.
  const auto which = backend == EigenSolverBackend::ARPACK
                         ? EigenvalueSolver::WhichType::LARGEST_REAL
                         : EigenvalueSolver::WhichType::TARGET_REAL;
  return {target * target, which};
}

std::complex<double> internal::EigenvalueToAngularFrequency(std::complex<double> value,
                                                            bool lambda_eigenproblem)
{
  return lambda_eigenproblem ? value / 1i : std::sqrt(value);
}

std::vector<int>
internal::MaximumWeightModeAssignment(const std::vector<std::vector<double>> &weights)
{
  if (weights.empty())
  {
    return {};
  }
  const int rows = static_cast<int>(weights.size());
  const int columns = static_cast<int>(weights.front().size());
  MFEM_VERIFY(columns >= rows,
              "Mode assignment requires at least as many columns as rows!");
  double maximum_weight = 0.0;
  for (const auto &row : weights)
  {
    MFEM_VERIFY(static_cast<int>(row.size()) == columns,
                "Mode-assignment weights must form a rectangular matrix!");
    for (const double weight : row)
    {
      MFEM_VERIFY(std::isfinite(weight) && weight >= 0.0,
                  "Mode-assignment weights must be finite and nonnegative!");
      maximum_weight = std::max(maximum_weight, weight);
    }
  }

  // Hungarian algorithm for a rectangular minimization problem. Subtracting each
  // overlap from the common maximum converts maximum-weight mode matching to minimum
  // cost without changing the optimal assignment.
  std::vector<double> row_potential(rows + 1), column_potential(columns + 1);
  std::vector<int> column_row(columns + 1), predecessor(columns + 1);
  for (int row = 1; row <= rows; row++)
  {
    column_row[0] = row;
    int current_column = 0;
    std::vector<double> minimum_cost(columns + 1, std::numeric_limits<double>::infinity());
    std::vector<bool> used(columns + 1, false);
    do
    {
      used[current_column] = true;
      const int current_row = column_row[current_column];
      double delta = std::numeric_limits<double>::infinity();
      int next_column = 0;
      for (int column = 1; column <= columns; column++)
      {
        if (used[column])
        {
          continue;
        }
        const double cost = maximum_weight - weights[current_row - 1][column - 1] -
                            row_potential[current_row] - column_potential[column];
        if (cost < minimum_cost[column])
        {
          minimum_cost[column] = cost;
          predecessor[column] = current_column;
        }
        if (minimum_cost[column] < delta)
        {
          delta = minimum_cost[column];
          next_column = column;
        }
      }
      for (int column = 0; column <= columns; column++)
      {
        if (used[column])
        {
          row_potential[column_row[column]] += delta;
          column_potential[column] -= delta;
        }
        else
        {
          minimum_cost[column] -= delta;
        }
      }
      current_column = next_column;
    } while (column_row[current_column] != 0);

    do
    {
      const int next_column = predecessor[current_column];
      column_row[current_column] = column_row[next_column];
      current_column = next_column;
    } while (current_column != 0);
  }

  std::vector<int> assignment(rows, -1);
  for (int column = 1; column <= columns; column++)
  {
    if (column_row[column] > 0)
    {
      assignment[column_row[column] - 1] = column - 1;
    }
  }
  MFEM_ASSERT(std::all_of(assignment.begin(), assignment.end(),
                          [](int column) { return column >= 0; }),
              "Incomplete maximum-weight mode assignment!");
  return assignment;
}

namespace
{

// The properties of a material which the eigenmodes depend on.
std::vector<MaterialProperty> GetMaterialProperties(const config::MaterialData &material)
{
  auto IsNonzero = [](const auto &tensor)
  { return std::ranges::any_of(tensor.s, [](double v) { return v != 0.0; }); };
  std::vector<MaterialProperty> properties = {MaterialProperty::PERMITTIVITY};
  if (IsNonzero(material.tandelta))
  {
    properties.push_back(MaterialProperty::LOSS_TANGENT);
  }
  if (IsNonzero(material.sigma))
  {
    properties.push_back(MaterialProperty::CONDUCTIVITY);
  }
  properties.push_back(MaterialProperty::PERMEABILITY);
  if (material.lambda_L > 0.0)
  {
    properties.push_back(MaterialProperty::LONDON_DEPTH);
  }
  return properties;
}

// The unconjugated product xᵀ A x.
std::complex<double> TransposeProduct(MPI_Comm comm, const ComplexOperator &A,
                                      const ComplexVector &x, ComplexVector &y)
{
  A.Mult(x, y);
  std::complex<double> dot = {
      linalg::LocalDot(x.Real(), y.Real()) - linalg::LocalDot(x.Imag(), y.Imag()),
      linalg::LocalDot(x.Real(), y.Imag()) + linalg::LocalDot(x.Imag(), y.Real())};
  Mpi::GlobalSum(1, &dot, comm);
  return dot;
}

// Add the eigenpair (λ, x) to the combinations v = Σᵢ xᵢ / ‖xᵢ‖ and, if v_lambda is given,
// v_lambda = Σᵢ λᵢ xᵢ / ‖xᵢ‖, from which the next adaptation iteration starts. Returns
// whether x was added.
bool AddWarmStartEigenvector(MPI_Comm comm, const ComplexVector &x,
                             std::complex<double> lambda, ComplexVector &v,
                             ComplexVector *v_lambda)
{
  const double norm = linalg::Norml2(comm, x);
  if (!(norm > 0.0))
  {
    return false;
  }
  v.AXPY(1.0 / norm, x);
  if (v_lambda)
  {
    v_lambda->AXPY(lambda / norm, x);
  }
  return true;
}

// Starting vector v of a warm-started solve, and the second block v_lambda if given, from
// the combinations of the previous adaptation iteration (fields 0, 1 and 2, 3 of
// prev_vectors, as real and imaginary parts), plus eta ‖v‖ / ‖r‖ times the default
// starting vector r for modes not found before.
void GetWarmStartVector(const VectorFieldTransfer &prev_vectors, SpaceOperator &space_op,
                        const ComplexVector &r, double eta, ComplexVector &v,
                        ComplexVector *v_lambda)
{
  auto &nd_fespace = space_op.GetNDSpace().Get();
  const auto &dbc_tdof_list = space_op.GetNDDbcTDofLists().back();
  const int n = nd_fespace.GetTrueVSize();
  for (int b = 0; b < (v_lambda ? 2 : 1); b++)
  {
    ComplexVector &u = (b == 0) ? v : *v_lambda;
    u.SetSize(n);
    u.UseDevice(true);
    prev_vectors.GetField(2 * b, nd_fespace, u.Real());
    prev_vectors.GetField(2 * b + 1, nd_fespace, u.Imag());
    linalg::SetSubVector(u, dbc_tdof_list, 0.0);
  }
  const double norm_r = linalg::Norml2(space_op.GetComm(), r);
  if (eta > 0.0 && norm_r > 0.0)
  {
    v.AXPY(eta * linalg::Norml2(space_op.GetComm(), v) / norm_r, r);
  }
}

}  // namespace

EigenSolver::EigenSolver(const IoData &iodata, bool root, int size, int num_thread,
                         const char *git_tag)
  : BaseSolver(iodata, root, size, num_thread, git_tag)
{
}

EigenSolver::~EigenSolver() = default;

void EigenSolver::UpdateAfterMeshChange(Mesh &mesh) const
{
  if (!prev_eigenvectors)
  {
    return;
  }
  if (prev_eigenvectors->GetParMesh() != &mesh.Get())
  {
    // The mesh object was replaced.
    prev_eigenvectors.reset();
    return;
  }
  prev_eigenvectors->Update();
}

PreflightCensusOutcome EigenSolver::PreflightResolutionCensus(
    std::vector<std::unique_ptr<Mesh>> &mesh, bool fail_closed,
    const std::shared_ptr<const SurfaceResponseGeometry> &identified) const
{
  PrepareCensusFirstLevelMesh(mesh, identified, response_geometry);
  return PreflightMaxwellResolutionCensus(mesh, &response_geometry, fail_closed);
}

std::pair<ErrorIndicator, long long int>
EigenSolver::Solve(const std::vector<std::unique_ptr<Mesh>> &mesh) const
{
  // Construct and extract the system matrices defining the eigenvalue problem. The diagonal
  // values for the mass matrix PEC dof shift the Dirichlet eigenvalues out of the
  // computational range. The damping matrix may be nullptr.
  BlockTimer bt0(Timer::CONSTRUCT);
  SpaceOperator space_op(iodata, mesh);
  auto K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ONE);
  auto C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  const bool has_C = (C != nullptr);
  auto M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);

  // Check if there are nonlinear terms and, if so, setup interpolation operator.
  auto funcA2 = [&space_op](std::complex<double> lambda) -> std::unique_ptr<ComplexOperator>
  {
    const std::complex<double> omega = lambda / std::complex<double>(0.0, 1.0);  // ω = λ/i
    return space_op.GetExtraSystemMatrix(omega, Operator::DIAG_ZERO);
  };
  // As funcA2, plus the matrix-free wave-port modal correction W. Used by the SLP and
  // Quasi-Newton solves (the polynomial seed keeps funcA2, since W cannot enter
  // BuildParSumOperator).
  auto funcA2_full =
      [&space_op](std::complex<double> lambda) -> std::unique_ptr<ComplexOperator>
  {
    const std::complex<double> omega = lambda / std::complex<double>(0.0, 1.0);  // ω = λ/i
    return space_op.GetExtraSystemOperator(omega, Operator::DIAG_ZERO);
  };
  auto funcP = [&space_op](std::complex<double> a0, std::complex<double> a1,
                           std::complex<double> a2,
                           std::complex<double> a3) -> std::unique_ptr<ComplexOperator>
  { return space_op.GetPreconditionerMatrix<ComplexOperator>(a0, a1, a2, a3); };
  const double target = iodata.solver.eigenmode.target;
  auto A2 = funcA2(1i * target);
  // Known poles of A2(λ), which the SLP nonlinear eigensolver clears from its local model.
  const auto a2_poles = space_op.GetMaterialOp().GetFrequencyDependentPermittivityPoles();
  // A2 is non-null whenever a frequency-dependent material is present, even if its
  // contribution cancels at the target, so it alone selects the nonlinear solver path.
  bool has_A2 = (A2 != nullptr);

  // Extend K, C, M operators with interpolated A2 operator.
  // K' = K + A2_0, C' = C + A2_1, M' = M + A2_2
  std::unique_ptr<ComplexOperator> Kp, Cp, Mp;
  std::unique_ptr<Interpolation> interp_op;
  std::unique_ptr<ComplexOperator> A2_0, A2_1, A2_2;
  std::array<std::unique_ptr<ComplexOperator>, 3> A2_pml;
  NonlinearEigenSolver nonlinear_type = iodata.solver.eigenmode.nonlinear_type;
  // SLP is only realized through SLEPc's NEP path. Resolve it against the selected backend
  // here, before the HYBRID interpolation below: an ARPACK backend (or a build without
  // SLEPc) has no SLP solver, and switching later would leave Kp/Cp/Mp unbuilt and crash.
  bool slp_available = true;
#if !defined(PALACE_WITH_SLEPC)
  slp_available = false;
#endif
  if (iodata.solver.eigenmode.type == EigenSolverBackend::ARPACK)
  {
    slp_available = false;
  }
  if (nonlinear_type == NonlinearEigenSolver::SLP && !slp_available)
  {
    Mpi::Warning("SLP nonlinear eigensolver requires the SLEPc backend, using Hybrid!\n");
    nonlinear_type = NonlinearEigenSolver::HYBRID;
  }
  if (nonlinear_type == NonlinearEigenSolver::SLP && !has_A2)
  {
    // The SLP nonlinear eigensolver requires a frequency-dependent term A2(λ). Without one
    // the NEP function/Jacobian shells dereference a null A2; fall back to the standard
    // linear/quadratic eigensolver instead.
    Mpi::Warning("SLP nonlinear eigensolver requires a frequency-dependent system term, "
                 "none found; using a linear eigensolver!\n");
    nonlinear_type = NonlinearEigenSolver::HYBRID;
  }

  // Frequency-dependent permittivity pole terms: their part of A2(λ) is Σₘ gₘ(λ) Bₘ with
  // gₘ(λ) = Σₖ rₖ λ² / (λ - pₖ), rational with known poles, which the linearized
  // eigensolvers represent exactly, with one auxiliary block per pole
  // (EigenvalueSolver::AddPoleTerms). When these are the only frequency-dependent terms,
  // the problem is then a linear eigenvalue problem: there is no polynomial seed and no
  // nonlinear refinement. RefineNonlinear has no effect here: the solution is exact and
  // there is nothing to refine. Djordjevic-Sarkar terms and the frequency-dependent
  // boundary terms are not of this form, and keep the Hybrid seed and the Quasi-Newton
  // refinement: the seed then takes the pole terms exactly as well, and interpolates only
  // the rest of A2, which does not change on the scale of a material resonance (unless a
  // wave port or an absorbing boundary is next to the material). Interpolated over the
  // search window, a pole term has spurious roots and misses the modes which accumulate at
  // the resonance. With PEPLinear = false, SLEPc's polynomial eigensolver linearizes the
  // problem itself, without the auxiliary blocks.
  std::vector<std::unique_ptr<ComplexOperator>> pole_ops;
  std::vector<std::vector<std::complex<double>>> pole_p, pole_c;
  // The pole terms at λ, Σⱼ cₜⱼ λ² / (λ - pₜⱼ) for the operator of each material.
  auto PoleTermCoefficient = [&pole_p, &pole_c](std::size_t t, std::complex<double> lambda)
  {
    std::complex<double> s = 0.0;
    for (std::size_t j = 0; j < pole_p[t].size(); j++)
    {
      s += pole_c[t][j] * lambda * lambda / (lambda - pole_p[t][j]);
    }
    return s;
  };
  bool poles_only = false;
  if (has_A2 && nonlinear_type == NonlinearEigenSolver::HYBRID &&
      (iodata.solver.eigenmode.type == EigenSolverBackend::ARPACK ||
       iodata.solver.eigenmode.pep_linear))
  {
    // The frequency-dependent boundary mass terms of SurfaceTerms are those of the finite
    // conductivity and rational impedance boundaries and of the absorbing boundaries next
    // to frequency-dependent materials.
    const auto &mat_op = space_op.GetMaterialOp();
    const auto &surface_terms = space_op.GetSurfaceTerms();
    const auto &farfield_op = surface_terms.GetFarfieldOp();
    poles_only = space_op.GetWavePortOp().Size() == 0 &&
                 surface_terms.GetNumExtraSystemBdrMassTerms() == 0 &&
                 (farfield_op.GetAttrList().Size() == 0 || farfield_op.GetOrder() < 2) &&
                 !mat_op.HasFrequencyDependentPML();
    for (std::size_t m = 0; m < mat_op.NumFrequencyDependentPermittivityMaterials(); m++)
    {
      if (mat_op.HasFrequencyDependentPermittivitySupport(m) &&
          mat_op.HasNonRationalPermittivity(m))
      {
        poles_only = false;
      }
    }
    for (std::size_t m = 0; m < mat_op.NumFrequencyDependentPermittivityMaterials(); m++)
    {
      if (!mat_op.HasFrequencyDependentPermittivitySupport(m) ||
          mat_op.GetPermittivityPoleTerms(m).empty())
      {
        continue;  // No contribution (SpaceOperator::GetExtraSystemMatrix), or no pole
      }
      auto B = space_op.GetFrequencyDependentPermittivityMassMatrix(m, Operator::DIAG_ZERO);
      if (!B)
      {
        continue;  // No nonzero pole (exact zero poles are in the conductivity of C)
      }
      // A2 holds gₘ(λ)·Bₘ, and the operator is on the imaginary slot: it applies i·Bₘ.
      auto &p = pole_p.emplace_back();
      auto &c = pole_c.emplace_back();
      for (const auto &term : mat_op.GetPermittivityPoleTerms(m))
      {
        p.push_back(term.pole);
        c.push_back(-1i * term.residue);
      }
      pole_ops.push_back(std::move(B));
    }
    if (poles_only && !pole_ops.empty())
    {
      // The terms must be the complete A2(λ): any other contribution is an error here, not
      // an approximation. Checked at one complex λ, off the interpolation points.
      const std::complex<double> l(-0.01 * target, 1.05 * target);
      ComplexVector v, r, r_poles;
      space_op.GetRandomInitialVector(v, 2);
      r.SetSize(v.Size());
      r.UseDevice(true);
      r_poles.SetSize(v.Size());
      r_poles.UseDevice(true);
      funcA2(l)->Mult(v, r);
      r_poles = 0.0;
      for (std::size_t t = 0; t < pole_ops.size(); t++)
      {
        pole_ops[t]->AddMult(v, r_poles, PoleTermCoefficient(t, l));
      }
      const double norm = linalg::Norml2(space_op.GetComm(), r);
      r_poles.AXPY(-1.0, r);
      const double err = linalg::Norml2(space_op.GetComm(), r_poles);
      MFEM_VERIFY(err <= 1.0e-10 * norm,
                  "The permittivity pole terms do not reproduce the frequency-dependent "
                  "operator (relative difference "
                      << err / norm << ")!");
    }
  }
  const bool exact_poles = poles_only && !pole_ops.empty();
  const bool hybrid_seed =
      has_A2 && nonlinear_type == NonlinearEigenSolver::HYBRID && !exact_poles;
  // Unrefined, the eigenpairs are those of the interpolation of the nonlinear problem, and
  // their derivatives are not those of the problem.
  MFEM_VERIFY(
      iodata.sensitivity.empty() || !hybrid_seed ||
          iodata.solver.eigenmode.refine_nonlinear,
      "Eigenmode sensitivities need the eigenpairs of the nonlinear problem refined "
      "(config[\"Solver\"][\"Eigenmode\"][\"RefineNonlinear\"])!");
  const bool seed_poles = hybrid_seed && !pole_ops.empty();
  if (hybrid_seed || nonlinear_type == NonlinearEigenSolver::SLP)
  {
    // The nonlinear eigensolver can miss modes or stop near a material resonance, where
    // A2(λ) changes on the scale of its half-width (see the guide). The search window is
    // not changed: that would change the results.
    const auto &mat_op = space_op.GetMaterialOp();
    const double target_max = iodata.solver.eigenmode.target_upper;
    const double unit_GHz = iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) /
                            (2.0 * std::numbers::pi);
    // A wave port keeps the problem on this route whatever the materials. Its mode is
    // interpolated in the seed, and changes on the scale of a resonance where the port is
    // in a frequency-dependent material: warn with any such material on the mesh, also
    // without a resonance near the window (a Drude, Debye, or Djordjevic-Sarkar material).
    // The terms of an absorbing boundary (of either order) next to a frequency-dependent
    // material are interpolated in the seed in the same way, and also skip modes: one
    // warning names the wave ports, the absorbing boundary, or both. An absorbing boundary
    // next to constant materials only does not change on that scale.
    const bool wave_port =
        space_op.GetWavePortOp().Size() > 0 && mat_op.HasFrequencyDependentPermittivity();
    const bool absorbing =
        space_op.GetSurfaceTerms().GetFarfieldOp().NumDispersiveMaterials() > 0;
    if (wave_port || absorbing)
    {
      Mpi::Warning(
          "The eigenmode problem has {} a frequency-dependent Permittivity, and is "
          "solved with the nonlinear eigensolver!\nIt can miss modes nearest the "
          "target or stop with fewer modes than requested, most of all near a "
          "resonance of a material at {}.\n",
          !absorbing  ? "a wave port and"
          : wave_port ? "a wave port and an absorbing boundary next to"
                      : "an absorbing boundary next to",
          !absorbing  ? "a wave port"
          : wave_port ? "a wave port or the absorbing boundary"
                      : "the absorbing boundary");
    }
    for (std::size_t m = 0; m < mat_op.NumFrequencyDependentPermittivityMaterials(); m++)
    {
      auto f = mat_op.GetPermittivityResonances(m, target, target_max, 3.0);
      std::ranges::for_each(f, [unit_GHz](double &f_m) { f_m *= unit_GHz; });
      if (mat_op.HasFrequencyDependentPermittivitySupport(m) && !f.empty())
      {
        Mpi::Warning("The frequency-dependent Permittivity of material {:d} has a "
                     "resonance at {:.6g} GHz, within 3 half-widths of the search window "
                     "from Target to TargetUpper, {:.6g} to {:.6g} GHz!\nThe nonlinear "
                     "eigensolver can miss modes or stop near it.\n",
                     m + 1, fmt::join(f, ", "), target * unit_GHz, target_max * unit_GHz);
      }
    }
  }
  if (hybrid_seed)
  {
    // Frozen-stretch seed for frequency-dependent PML regions. Their A2(λ) terms are
    // rational in λ through the stretch factors s(λ) = κ + σ / (α + λ), with a continuum of
    // poles on the negative real axis (σ is graded across the layer). A quadratic fit over
    // the interpolation window, up to the upper target, cannot represent them and seeds
    // spurious, strongly damped modes. Instead, the PML stretch is frozen at the target:
    // the PML terms of the seed pencil are those of a static PML with reference frequency
    // equal to the target, which is exact at the target and a consistent PML (without
    // spurious modes) elsewhere.
    const bool freeze_pml = space_op.GetMaterialOp().HasFrequencyDependentPML();
    // With the pole terms or the PML terms in the seed exactly, only the rest of A2 is
    // interpolated.
    std::function<std::unique_ptr<ComplexOperator>(std::complex<double>)> funcA2_seed =
        funcA2;
    if (seed_poles || freeze_pml)
    {
      funcA2_seed = [&space_op, seed_poles, freeze_pml](std::complex<double> lambda)
      {
        const std::complex<double> omega = lambda / std::complex<double>(0.0, 1.0);
        return space_op.GetExtraSystemMatrix(omega, Operator::DIAG_ZERO,
                                             /*include_permittivity_poles=*/!seed_poles,
                                             /*include_pml=*/!freeze_pml);
      };
    }
    if (!freeze_pml || space_op.HasExtraSystemBdrTerms() ||
        space_op.GetMaterialOp().HasFrequencyDependentPermittivityA2())
    {
      const double target_max = iodata.solver.eigenmode.target_upper;
      auto interp = std::make_unique<NewtonInterpolationOperator>(funcA2_seed, A2->Width());
      interp->Interpolate(1i * target, 1i * target_max);
      // Frozen-ABC seed for the NLEPS HYBRID polynomial seed pencil. The 2nd-order farfield
      // ABC contributes pole terms g(λ)·M to A2(λ), with g(λ) = -0.5/λ next to constant
      // materials (M includes the negative sign of β) and 0.5i/(λ r_k(-iλ)) next to
      // frequency-dependent material k, that a polynomial (K' + λC' + λ²M') seed cannot fit
      // accurately. AddFrozenPole removes each term's interpolated contribution and re-adds
      // it frozen at the target into the K-block: next to a frequency-dependent material,
      // the material factor 1/r_k is frozen with the pole, as the seed has no separate
      // representation of it. The freeze is deliberately unconditional (no
      // DetermineFrozen): the fit's pointwise window error is small (the pole at λ = 0 sits
      // outside the window), but its curvature term injects a fictitious rank-deficient λ²
      // contribution into the seed's M-block that displaces spurious roots into the
      // unphysical half-plane — the failure mode is structural, not a pointwise
      // approximation error, so the pointwise metric must not be allowed to choose the fit
      // here.
      for (auto &[M_ff, g] : space_op.GetFarfieldPoleTerms(Operator::DIAG_ZERO))
      {
        interp->AddFrozenPole(std::move(M_ff), g, 1i * target);
      }
      // Fit-or-freeze seed for the frequency-dependent boundary mass terms with an exact
      // split of their scale (rational impedance boundaries). Each such term contributes
      // c(λ)·M_i to A2(λ) with c(λ) = P(λ) + R(λ), for a rational impedance boundary the
      // Robin coefficient λ·D(λ)/N(λ) with the pole part R(λ)/N(λ). The polynomial part P
      // is exactly representable in the seed pencil when deg(P) <= 2, so only the strictly
      // proper pole part R is a candidate for freezing (otherwise the whole coefficient).
      // We freeze it at the target when that approximates c over the interpolation window
      // better than the polynomial interpolant does; otherwise keep the fit. Terms without
      // a split (finite conductivity) are left to the interpolant.
      const auto &surface_terms = space_op.GetSurfaceTerms();
      for (int i = 0; i < surface_terms.GetNumExtraSystemBdrMassTerms(); i++)
      {
        const auto split = surface_terms.GetExtraSystemBdrMassTermSplit(i);
        if (!split)
        {
          continue;
        }
        const bool proper_split = (split->degree <= 2);
        const auto &f_full = split->coefficient;
        const auto &f_frozen = proper_split ? split->remainder : split->coefficient;
        double fit_err, freeze_err;
        if (interp->DetermineFrozen(f_full, f_frozen, 1i * target, fit_err, freeze_err))
        {
          Mpi::Print(" Freezing {} pole part in the NLEPS seed (fit error {:.2e} > freeze "
                     "error {:.2e})\n",
                     surface_terms.GetExtraSystemBdrMassTermName(i), fit_err, freeze_err);
          auto M_i = space_op.GetExtraSystemBdrMassTermMatrix<ComplexOperator>(
              i, Operator::DIAG_ZERO);
          interp->AddFrozenPole(std::move(M_i), f_frozen, 1i * target);
        }
      }
      A2_0 = interp->GetInterpolationOperator(0);
      A2_1 = interp->GetInterpolationOperator(1);
      A2_2 = interp->GetInterpolationOperator(2);
      interp_op = std::move(interp);  // retain: A2_0/A2_1/A2_2 reference its operator DAG
    }
    if (freeze_pml)
    {
      Mpi::Print(" Freezing the frequency-dependent PML stretch at the target in the NLEPS "
                 "seed\n");
      A2_pml = space_op.GetFrozenPMLMatrices(target, Operator::DIAG_ZERO);
    }
    Kp = BuildParSumOperator({1.0 + 0i, 1.0 + 0i, 1.0 + 0i},
                             {K.get(), A2_0.get(), A2_pml[0].get()});
    if (C || A2_1 || A2_pml[1])
    {
      Cp = BuildParSumOperator({1.0 + 0i, 1.0 + 0i, 1.0 + 0i},
                               {C.get(), A2_1.get(), A2_pml[1].get()});
    }
    Mp = BuildParSumOperator({1.0 + 0i, 1.0 + 0i, 1.0 + 0i},
                             {M.get(), A2_2.get(), A2_pml[2].get()});
  }

  // The (seed) eigenvalue problem is quadratic in λ if it has a damping term, otherwise it
  // is a linear generalized eigenvalue problem for μ = -λ² = ω².
  const bool quadratic = hybrid_seed ? (Cp != nullptr) : (C || has_A2);

  const auto &Curl = space_op.GetCurlMatrix();
  SaveMetadata(space_op.GetNDSpaces());

  // Configure objects for postprocessing.
  PostOperator<ProblemType::EIGENMODE> post_op(iodata, space_op, &response_geometry,
                                               &surface_post_geometry,
                                               &impedance_candidate_geometry);
  post_op.SetSurfaceParticipationTable(surface_participation.get());
  ComplexVector B(Curl.Height());
  B.UseDevice(true);

  // Initialize structures for storing and reducing the results of error estimation.
  std::optional<FluxErrorEstimator<ComplexVector>> estimator_held(std::in_place, space_op,
                                                                  iodata);
  const auto &estimator = *estimator_held;  // released by the route alone (below)
  ComplexVector E_corrected, D, D_corrected;
  if (post_op.NeedsRecoveredElectricFlux())
  {
    // The recovered flux is allocated only when interface postprocessing uses it.
    D.SetSize(estimator.GetElectricFluxSpace().GetTrueVSize());
    D.UseDevice(true);
  }

  // Define and configure the eigensolver to solve the eigenvalue problem:
  //         (K + λ C + λ² M) u = 0    or    K u = -λ² M u
  // with λ = iω. In general, the system matrices are complex and symmetric.
  const EigenSolverBackend type = iodata.solver.eigenmode.type;
#if !defined(PALACE_WITH_ARPACK) && !defined(PALACE_WITH_SLEPC)
#error "Eigenmode solver requires building with ARPACK or SLEPc!"
#endif
  auto MakeEigenvalueSolver = [&]() -> std::unique_ptr<EigenvalueSolver>
  {
    std::unique_ptr<EigenvalueSolver> result;
    if (type == EigenSolverBackend::ARPACK)
    {
#if defined(PALACE_WITH_ARPACK)
      if (quadratic)
      {
        result = std::make_unique<arpack::ArpackPEPSolver>(space_op.GetComm(),
                                                           iodata.problem.verbose);
      }
      else
      {
        result = std::make_unique<arpack::ArpackEPSSolver>(space_op.GetComm(),
                                                           iodata.problem.verbose);
      }
#endif
    }
    else  // EigenSolverBackend::SLEPC
    {
#if defined(PALACE_WITH_SLEPC)
      std::unique_ptr<slepc::SlepcEigenvalueSolver> slepc;
      if (nonlinear_type == NonlinearEigenSolver::SLP)
      {
        slepc = std::make_unique<slepc::SlepcNEPSolver>(space_op.GetComm(),
                                                        iodata.problem.verbose);
        slepc->SetType(slepc::SlepcEigenvalueSolver::Type::SLP);
        slepc->SetProblemType(slepc::SlepcEigenvalueSolver::ProblemType::GENERAL);
      }
      else
      {
        if (quadratic)
        {
          if (!iodata.solver.eigenmode.pep_linear)
          {
            slepc = std::make_unique<slepc::SlepcPEPSolver>(space_op.GetComm(),
                                                            iodata.problem.verbose);
            slepc->SetType(slepc::SlepcEigenvalueSolver::Type::TOAR);
          }
          else
          {
            slepc = std::make_unique<slepc::SlepcPEPLinearSolver>(space_op.GetComm(),
                                                                  iodata.problem.verbose);
            slepc->SetType(slepc::SlepcEigenvalueSolver::Type::KRYLOVSCHUR);
          }
        }
        else
        {
          slepc = std::make_unique<slepc::SlepcEPSSolver>(space_op.GetComm(),
                                                          iodata.problem.verbose);
          slepc->SetType(slepc::SlepcEigenvalueSolver::Type::KRYLOVSCHUR);
        }
        slepc->SetProblemType(slepc::SlepcEigenvalueSolver::ProblemType::GEN_NON_HERMITIAN);
      }
      // DEFAULT is MGS for SLEPc, on every device (#1246).
      const auto orthog = iodata.solver.linear.gs_orthog;
      slepc->SetOrthogonalization(orthog == Orthogonalization::MGS ||
                                      orthog == Orthogonalization::DEFAULT,
                                  orthog == Orthogonalization::CGS2);
      result = std::move(slepc);
#endif
    }
    MFEM_VERIFY(result, "Requested eigenvalue-solver backend is unavailable!");
    return result;
  };

  Mpi::Print("\nConfiguring {} eigenvalue solver:\n",
             type == EigenSolverBackend::ARPACK ? "ARPACK" : "SLEPc");
  auto eigen = MakeEigenvalueSolver();
  SurfaceResponseOperator *response_correction = post_op.GetSurfaceResponseOperator();
  // IDENTIFICATION v2's ROUTE (lane idv2-wire-mx, MX5b; contract 4): the route the seam
  // held; the operator's record saved and the operator dropped (the solve and the per-mode
  // outputs are the raw run's); the converged modes served in batches of at most 16 held
  // modes (MaxwellFieldBatch: inside the mode loop when full, the rest after it).
  const auto v2_route = TakeMaxwellServingRoute(response_correction);
  identv2::MaxwellRunRecord v2_record;
  std::optional<identv2::MaxwellFieldBatch> v2_batch;  // at most 16 modes held (M2 m3)
  if (v2_route)
  {
    post_op.ReleaseSurfaceResponseOperator();
    response_correction = nullptr;
  }
  if (response_correction && iodata.model.refinement.max_it == 0)
  {
    // Round 2b B3 (decision 1484): no AMR construction follows (Refinement.MaxIts 0).
    ReleaseResponseMatrixCaches();
  }
  if (exact_poles || seed_poles)
  {
    std::size_t num_poles = 0;
    for (std::size_t t = 0; t < pole_ops.size(); t++)
    {
      eigen->AddPoleTerms(*pole_ops[t], pole_p[t], pole_c[t]);
      num_poles += pole_p[t].size();
    }
    if (exact_poles)
    {
      Mpi::Print(" Frequency-dependent permittivity linearized exactly ({:d} pole{}), "
                 "without nonlinear refinement\n",
                 num_poles, (num_poles > 1) ? "s" : "");
    }
    else
    {
      Mpi::Print(" Frequency-dependent permittivity poles taken exactly in the initial "
                 "guesses of the nonlinear eigensolver ({:d} pole{})\n",
                 num_poles, (num_poles > 1) ? "s" : "");
    }
  }
  const bool self_consistent_response =
      response_correction && !response_correction->IsRawFallback() &&
      iodata.solver.surface_response_correction->IncludesSelfConsistent();
  std::unique_ptr<ComplexWrapperOperator> response_mass;
  internal::ResponseCorrectedMass corrected_M, corrected_Mp;
  // The magnetic (inductive) defect dK (mx-sc-magnetic DESIGN-v2 section 2.1, E2 / E3 /
  // E5): K + dK and Kp + dK as the corrected twins of K / Kp; the RAW eigenproblem is
  // untouched. Null without magnetic leaves (then corrected_K.op is K itself).
  std::unique_ptr<SurfaceResponseStiffnessOperator> response_stiffness_real;
  std::unique_ptr<ComplexWrapperOperator> response_stiffness;
  internal::ResponseCorrectedMass corrected_K, corrected_Kp;
  std::unique_ptr<EigenvalueSolver> corrected_eigen;
  if (self_consistent_response)
  {
    internal::VerifySelfConsistentMagneticNonlinearSolver(
        response_correction->HasMagneticModels(), nonlinear_type);
    Mpi::Print("Configuring self-consistent response-corrected eigenvalue solver:\n");
    response_mass = std::make_unique<ComplexWrapperOperator>(response_correction, nullptr);
    corrected_M = internal::BuildResponseCorrectedMass(*M, *response_correction);
    if (response_correction->HasMagneticModels())
    {
      Mpi::Print(
          " with the magnetic (inductive) defect dK of the loaded magnetic leaves\n");
      response_stiffness_real =
          std::make_unique<SurfaceResponseStiffnessOperator>(*response_correction);
      response_stiffness =
          std::make_unique<ComplexWrapperOperator>(response_stiffness_real.get(), nullptr);
      // Kp exists only for the HYBRID polynomial seed (has_A2; SLP is refused above).
      auto corrected_stiffnesses = internal::BuildResponseCorrectedStiffnesses(
          *K, Kp.get(), *response_stiffness_real);
      corrected_K = std::move(corrected_stiffnesses.K);
      corrected_Kp = std::move(corrected_stiffnesses.Kp);
    }
    corrected_eigen = MakeEigenvalueSolver();
    E_corrected.SetSize(Curl.Width());
    E_corrected.UseDevice(true);
    if (post_op.NeedsRecoveredElectricFlux())
    {
      D_corrected.SetSize(estimator.GetElectricFluxSpace().GetTrueVSize());
      D_corrected.UseDevice(true);
    }
  }

  EigenvalueSolver::ScaleType scale = iodata.solver.eigenmode.scale
                                          ? EigenvalueSolver::ScaleType::NORM_2
                                          : EigenvalueSolver::ScaleType::NONE;
  if (nonlinear_type == NonlinearEigenSolver::SLP)
  {
    if (C)
    {
      eigen->SetOperators(*K, *C, *M, EigenvalueSolver::ScaleType::NONE);
    }
    else
    {
      eigen->SetOperators(*K, *M, EigenvalueSolver::ScaleType::NONE);
    }
    eigen->SetExtraSystemMatrix(funcA2_full);
    eigen->SetExtraSystemPoles(a2_poles);
    eigen->SetPreconditionerUpdate(funcP);
  }
  else
  {
    if (hybrid_seed)
    {
      if (Cp)
      {
        eigen->SetOperators(*Kp, *Cp, *Mp, scale);
      }
      else
      {
        eigen->SetOperators(*Kp, *Mp, scale);
      }
    }
    else if (C)
    {
      eigen->SetOperators(*K, *C, *M, scale);
    }
    else
    {
      eigen->SetOperators(*K, *M, scale);
    }
  }
  // E3: the corrected eigenproblem's stiffness is K + dK (Kp + dK with A2) when magnetic
  // leaves are loaded, else the raw K / Kp (the operator of record).
  const ComplexOperator &corrected_K_op = corrected_K.op ? *corrected_K.op : *K;
  if (corrected_eigen)
  {
    if (nonlinear_type == NonlinearEigenSolver::SLP)
    {
      if (C)
      {
        corrected_eigen->SetOperators(corrected_K_op, *C, *corrected_M.op,
                                      EigenvalueSolver::ScaleType::NONE);
      }
      else
      {
        corrected_eigen->SetOperators(corrected_K_op, *corrected_M.op,
                                      EigenvalueSolver::ScaleType::NONE);
      }
      corrected_eigen->SetExtraSystemMatrix(funcA2_full);
      corrected_eigen->SetPreconditionerUpdate(funcP);
    }
    else if (has_A2)
    {
      corrected_Mp = internal::BuildResponseCorrectedMass(*Mp, *response_correction);
      corrected_eigen->SetOperators(corrected_Kp.op ? *corrected_Kp.op : *Kp, *Cp,
                                    *corrected_Mp.op, scale);
    }
    else if (C)
    {
      corrected_eigen->SetOperators(corrected_K_op, *C, *corrected_M.op, scale);
    }
    else
    {
      corrected_eigen->SetOperators(corrected_K_op, *corrected_M.op, scale);
    }
  }
  // The grown subspace and its tolerance (#1205) are those of both solvers.
  const int max_size = subspace_growth.GetMaxSize(iodata.solver.eigenmode.n,
                                                  iodata.solver.eigenmode.max_size,
                                                  space_op.GetNDSpace().GlobalTrueVSize());
  const double tol =
      hybrid_seed ? iodata.solver.eigenmode.linear_tol : iodata.solver.eigenmode.tol;
  // The seed solve of the hybrid eigensolver keeps its tolerance with the grown subspace:
  // the refinement of its eigenpairs sets their error.
  const double eps_tol =
      hybrid_seed ? tol
                  : SubspaceGrowth::GetTol(tol, max_size, iodata.solver.eigenmode.max_size);
  if (max_size > iodata.solver.eigenmode.max_size)
  {
    Mpi::Print(
        " Krylov subspace of {:d} vectors and tolerance {:.2e}: a previous solve took "
        "more than {:d} cycles\n",
        max_size, eps_tol, SubspaceGrowth::max_cycles);
  }
  auto ConfigureCommon = [&](EigenvalueSolver &solver)
  {
    solver.SetNumModes(iodata.solver.eigenmode.n, max_size);
    solver.SetTol(eps_tol);
    solver.SetMaxIter(iodata.solver.eigenmode.max_it);
  };
  ConfigureCommon(*eigen);
  if (corrected_eigen)
  {
    ConfigureCommon(*corrected_eigen);
  }
  Mpi::Print(" Scaling γ = {:.3e}, δ = {:.3e}\n", eigen->GetScalingGamma(),
             eigen->GetScalingDelta());
  if (corrected_eigen)
  {
    Mpi::Print(" Corrected scaling γ = {:.3e}, δ = {:.3e}\n",
               corrected_eigen->GetScalingGamma(), corrected_eigen->GetScalingDelta());
  }

  // For problems with damping, exclude the strongly damped and growing modes from the
  // search, whose slow convergence can stall the others.
  const bool q_region = type == EigenSolverBackend::SLEPC &&
                        nonlinear_type != NonlinearEigenSolver::SLP && (C || has_A2) &&
                        iodata.solver.eigenmode.min_q > 0.5;
  if (q_region)
  {
    Mpi::Print(" Eigenvalue search excludes modes with |Q| < {:.3g}\n",
               iodata.solver.eigenmode.min_q);
    eigen->SetMinQualityFactor(iodata.solver.eigenmode.min_q);
    if (corrected_eigen)
    {
      corrected_eigen->SetMinQualityFactor(iodata.solver.eigenmode.min_q);
    }
  }

  // If desired, use an M-inner product for orthogonalizing the eigenvalue subspace. The
  // constructed matrix just references the real SPD part of the mass matrix (no copy is
  // performed). Boundary conditions don't need to be eliminated here.
  std::unique_ptr<Operator> KM;
  if (iodata.solver.eigenmode.mass_orthog)
  {
    Mpi::Print(" Basis uses M-inner product\n");
    KM = space_op.GetInnerProductMatrix(0.0, 1.0, nullptr, M.get(), target);
    eigen->SetBMat(*KM);
    if (corrected_eigen)
    {
      // The raw positive mass form gives both mode families a common overlap and
      // normalization metric. The response-corrected mass can contain a small
      // indefinite defect and is not available as an assembled ParOperator.
      corrected_eigen->SetBMat(*KM);
    }

    // Mpi::Print(" Basis uses (K + M)-inner product\n");
    // KM = space_op.GetInnerProductMatrix(1.0, 1.0, K.get(), M.get());
    // eigen->SetBMat(*KM);
  }

  // Construct a divergence-free projector so the eigenvalue solve is performed in the space
  // orthogonal to the zero eigenvalues of the stiffness matrix.
  std::unique_ptr<DivFreeSolver<ComplexVector>> divfree;
  if (iodata.solver.linear.divfree_max_it > 0 &&
      !space_op.GetMaterialOp().HasWaveVector() &&
      !space_op.GetMaterialOp().HasLondonDepth() &&
      !space_op.GetMaterialOp().HasFrequencyDependentPermittivity() &&
      !space_op.GetMaterialOp().HasPML() && !space_op.GetMaterialOp().HasConductivity())
  {
    Mpi::Print(" Configuring divergence-free projection\n");
    constexpr int divfree_verbose = 0;
    divfree = std::make_unique<DivFreeSolver<ComplexVector>>(
        space_op.GetMaterialOp(), space_op.GetMassBdrCoefficient(), space_op.GetNDSpace(),
        space_op.GetH1Spaces(), space_op.GetAuxBdrTDofLists(), *M,
        iodata.solver.linear.divfree_tol, iodata.solver.linear.divfree_max_it,
        divfree_verbose);
    eigen->SetDivFreeProjector(*divfree);
    // The corrected eigensolver has no projection of its own (refused at load with
    // "DivFreeMaxIts" above 0): a backstop on every process.
    MFEM_VERIFY(!corrected_eigen,
                "The self-consistent corrected eigenmode solve has no "
                "divergence-free projection: set \"DivFreeMaxIts\" to 0!");
  }
  else if (iodata.solver.linear.divfree_max_it > 0 &&
           space_op.GetMaterialOp().HasFrequencyDependentPermittivity())
  {
    Mpi::Print(" Skipping divergence-free projection for frequency-dependent permittivity: "
               "the fixed ε∞ projector does not enforce ∇·(ε(ω)E) = 0 at material "
               "interfaces.\n");
  }
  else if (iodata.solver.linear.divfree_max_it > 0 &&
           space_op.GetMaterialOp().HasConductivity() &&
           !space_op.GetMaterialOp().HasWaveVector() &&
           !space_op.GetMaterialOp().HasLondonDepth() && !space_op.GetMaterialOp().HasPML())
  {
    // With the conductivity, the eigenvectors satisfy ∇·((iωε + σ)E) = 0, and projecting
    // the vectors of the eigenvalue solve with ∇·(εE) = 0 at the interfaces of conductive
    // regions changes its modes: for example by a relative 8e-4 in the frequency and 5.5e-3
    // in the Q of eig.csv for a cavity half filled with σ = 0.2 ωε.
    Mpi::Print(" Skipping divergence-free projection for conductivity: the projector with "
               "the permittivity does not enforce ∇·((iωε + σ)E) = 0 at the interfaces of "
               "conductive regions.\n");
  }

  // If using Floquet BCs, a correction term (kp x E) needs to be added to the B field.
  std::unique_ptr<FloquetCorrSolver<ComplexVector>> floquet_corr;
  if (space_op.GetMaterialOp().HasWaveVector())
  {
    floquet_corr = std::make_unique<FloquetCorrSolver<ComplexVector>>(
        space_op.GetMaterialOp(), space_op.GetNDSpace(), space_op.GetRTSpace(),
        iodata.solver.linear.tol, iodata.solver.linear.max_it, 0);
  }

  // With adaptive mesh refinement, the SLEPc Krylov-Schur solver can start from the
  // eigenvectors of the previous solve (warm start), if the adaptation goes on and
  // WarmStartGate allows it.
  const auto &eigenmode = iodata.solver.eigenmode;
  const auto &refinement = iodata.model.refinement;
  const int adapt_it = num_solves++;
  const bool blocks = quadratic;  // The linearization also takes the block λ x
  const bool can_warm_start = eigenmode.init_v0 && type == EigenSolverBackend::SLEPC &&
                              nonlinear_type != NonlinearEigenSolver::SLP &&
                              (!blocks || eigenmode.pep_linear) &&
                              space_op.GetNDSpace().GetParMesh().Nonconforming();

  // Set up the initial space for the eigenvalue solve. Satisfies boundary conditions and is
  // projected appropriately.
  int num_warm = 0;
  if (eigenmode.init_v0)
  {
    ComplexVector v0;
    if (eigenmode.init_v0_const)
    {
      space_op.GetConstantInitialVector(v0);
    }
    else
    {
      space_op.GetRandomInitialVector(v0);
    }
    if (prev_eigenvectors &&
        prev_eigenvectors->IsCurrent(space_op.GetNDSpace().GetParMesh()))
    {
      num_warm = prev_num_eigenvectors;
      Mpi::Print(" Using starting vector from {:d} eigenvectors of the previous adaptation "
                 "iteration\n",
                 num_warm);
      constexpr double eta = 1.0e-3;
      ComplexVector v, v_lambda;
      GetWarmStartVector(*prev_eigenvectors, space_op, v0, eta, v,
                         blocks ? &v_lambda : nullptr);
      if (divfree)
      {
        divfree->Mult(v);
        if (blocks)
        {
          divfree->Mult(v_lambda);
        }
      }
      if (blocks)
      {
        eigen->SetInitialSpaceBlocks(v, v_lambda);  // Copies the vectors
      }
      else
      {
        eigen->SetInitialSpace(v);  // Copies the vector
      }
      eigen->SetWarmStart(true);

      // A warm-started solve converges after few linear solves, and their error, kept in
      // the Krylov vectors through the restarts, is not seen by the error estimate of the
      // eigenvalue solver: tighten the first cycle by 100, but not below 1e-3 times the
      // tolerance of the eigenvalue solve (of the initial guess for the hybrid nonlinear
      // solver) or 1e-12.
      eigen->SetFirstCycleLinearSolverTol(
          std::max({1.0e-2 * iodata.solver.linear.tol, 1.0e-3 * tol, 1.0e-12}));
    }
    else
    {
      if (adapt_it > 0 && can_warm_start && !warm_start_gate.Next(q_region))
      {
        const int its = warm_start_gate.GetLastColdIterations();
        Mpi::Print(
            " No warm start: the last solve without one took {:d} Krylov cycle{}{}\n", its,
            (its > 1) ? "s" : "",
            (q_region && its == 2) ? ", and a warm start after one took two or more" : "");
      }
      Mpi::Print(" Using {} starting vector\n",
                 eigenmode.init_v0_const ? "constant" : "random");
      if (divfree)
      {
        divfree->Mult(v0);
      }
      eigen->SetInitialSpace(v0);  // Copies the vector
    }
    if (corrected_eigen)
    {
      corrected_eigen->SetInitialSpace(v0);  // no projection of its own (refused at load)
    }

    // Debug
    // const auto &Grad = space_op.GetGradMatrix();
    // ComplexVector r0(Grad->Width());
    // r0.UseDevice(true);
    // Grad.MultTranspose(v0.Real(), r0.Real());
    // Grad.MultTranspose(v0.Imag(), r0.Imag());
    // r0.Print();
  }
  prev_eigenvectors.reset();

  // Configure the shift-and-invert strategy is employed to solve for the eigenvalues
  // closest to the specified target, σ.
  {
    const double f_target =
        iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(target) /
        (2 * std::numbers::pi);
    Mpi::Print(" Shift-and-invert σ = {:.3e} GHz ({:.3e})\n", f_target, target);
  }
  const bool lambda_eigenproblem = quadratic || nonlinear_type == NonlinearEigenSolver::SLP;
  auto ConfigureSpectralTarget = [&](EigenvalueSolver &solver)
  {
    const auto config =
        internal::GetEigenvalueTarget(target, lambda_eigenproblem, type, nonlinear_type);
    solver.SetShiftInvert(config.shift);
    solver.SetWhichEigenpairs(config.which);
  };
  ConfigureSpectralTarget(*eigen);
  if (corrected_eigen)
  {
    ConfigureSpectralTarget(*corrected_eigen);
  }

  // Set up the linear solver required for solving systems involving the shifted operator
  // (K - σ² M) or P(iσ) = (K + iσ C - σ² M) during the eigenvalue solve. By default, only
  // the coarsest level of the multigrid preconditioner is a real approximation of the
  // complex system matrix.
  auto P = space_op.GetPreconditionerMatrix<ComplexOperator>(
      1.0 + 0.0i, 1i * target, -target * target + 0.0i, target + 0.0i);
  std::unique_ptr<ComplexOperator> A;
  std::unique_ptr<ComplexOperator> A2_shift;
  // For a linear problem, the finest level of the multigrid preconditioner is the system
  // operator. A refers to P, which must outlive it. Inactive wave ports add nothing to A2,
  // but GetSystemOperator would solve for their modes.
  if (!has_A2 && space_op.GetWavePortOp().Size() == 0)
  {
    A = space_op.GetSystemOperator(target, *P);
  }
  if (hybrid_seed)
  {
    // Invert the same W-aware polynomial used by the seed eigensolver, with its pole terms
    // at the target.
    if (seed_poles)
    {
      std::vector<std::complex<double>> coeff;
      std::vector<const ComplexOperator *> ops;
      for (std::size_t t = 0; t < pole_ops.size(); t++)
      {
        coeff.push_back(PoleTermCoefficient(t, 1i * target));
        ops.push_back(pole_ops[t].get());
      }
      A2_shift = BuildParSumOperator(coeff, ops);
    }
    A = space_op.GetSystemMatrix(1.0 + 0.0i, 1i * target, -target * target + 0.0i, Kp.get(),
                                 Cp.get(), Mp.get(), A2_shift.get());
  }
  else if (!A)
  {
    // SLP applies the exact nonlinear operator at the target; with exactly linearized
    // permittivity poles, A2 at the target completes T(σ); linear problems have no A2.
    A2_shift = (nonlinear_type == NonlinearEigenSolver::SLP) ? funcA2_full(1i * target)
                                                             : std::move(A2);
    A = space_op.GetSystemMatrix(1.0 + 0.0i, 1i * target, -target * target + 0.0i, K.get(),
                                 C.get(), M.get(), A2_shift.get());
  }
  auto ksp = std::make_unique<ComplexKspSolver>(iodata, space_op.GetNDSpaces(),
                                                &space_op.GetH1Spaces());
  ksp->SetOperators(*A, *P);
  eigen->SetLinearSolver(*ksp);
  std::unique_ptr<ComplexOperator> corrected_A;
  std::unique_ptr<ComplexKspSolver> corrected_ksp;
  if (corrected_eigen)
  {
    // E2: the shift-invert operator of the corrected problem gains dK with coefficient 1.
    corrected_A =
        response_stiffness
            ? BuildComplexSumOperator({{1.0 + 0.0i, A.get()},
                                       {-target * target + 0.0i, response_mass.get()},
                                       {1.0 + 0.0i, response_stiffness.get()}},
                                      *K)
            : BuildComplexSumOperator(
                  {{1.0 + 0.0i, A.get()}, {-target * target + 0.0i, response_mass.get()}},
                  *K);
    corrected_ksp = std::make_unique<ComplexKspSolver>(iodata, space_op.GetNDSpaces(),
                                                       &space_op.GetH1Spaces());
    corrected_ksp->SetOperators(*corrected_A, *P);
    corrected_eigen->SetLinearSolver(*corrected_ksp);
  }

  ErrorIndicator indicator;

  // Eigenvalue problem solve.
  BlockTimer bt1(Timer::EPS);
  Mpi::Print("\n");
  int num_conv = eigen->Solve();
  warm_start_gate.Update(num_warm > 0, eigen->GetNumIterations());
  subspace_growth.Update(q_region, eigen->GetNumIterations());
  {
    std::complex<double> lambda = (num_conv > 0) ? eigen->GetEigenvalue(0) : 0.0;
    Mpi::Print(" Found {:d} converged eigenvalue{}{}\n", num_conv,
               (num_conv > 1) ? "s" : "",
               (num_conv > 0)
                   ? fmt::format(" (first = {:.3e}{:+.3e}i)", lambda.real(), lambda.imag())
                   : "");
  }
  int corrected_num_conv = 0;
  // Lane L4 (decision 1829; DESIGN-L4-v2 s2.3 M5): under Coverage.Policy "MarkNotApplied"
  // the self-consistent corrected frequencies reach the log only after each mode's
  // coverage is measured (the corrected-eigenvalue line names no value; the mode-matching
  // table is printed after the modes, a marked mode's f corrected nan and its value in the
  // partial column); under "Warn" both are printed here as before.
  const bool mark_not_applied =
      response_correction && response_correction->CoverageMarkNotApplied();
  if (corrected_eigen)
  {
    Mpi::Print("\nSolving self-consistent fabrication-response corrected eigenproblem\n");
    corrected_num_conv = corrected_eigen->Solve();
    std::complex<double> lambda =
        corrected_num_conv > 0 ? corrected_eigen->GetEigenvalue(0) : 0.0;
    Mpi::Print(
        " Found {:d} converged corrected eigenvalue{}{}\n", corrected_num_conv,
        corrected_num_conv > 1 ? "s" : "",
        corrected_num_conv > 0
            ? (mark_not_applied
                   ? std::string(" (first: coverage pending; see the mode matching "
                                 "after the modes)")
                   : fmt::format(" (first = {:.3e}{:+.3e}i)", lambda.real(), lambda.imag()))
            : "");
  }

  if (hybrid_seed)
  {
    // E5: the refine's stiffness is the corrected K + dK for the corrected call, the raw K
    // for the raw one.
    auto RefineEigenproblem =
        [&](std::unique_ptr<EigenvalueSolver> linear_eigen, int linear_num_conv,
            const ComplexOperator &stiffness, const ComplexOperator &mass,
            ComplexKspSolver &linear_solver,
            bool corrected) -> std::pair<std::unique_ptr<EigenvalueSolver>, int>
    {
      Mpi::Print("\n Refining {}eigenvalues with Quasi-Newton solver\n",
                 corrected ? "response-corrected " : "");
      auto qn = std::make_unique<QuasiNewtonSolver>(
          space_op.GetComm(), std::move(linear_eigen), linear_num_conv,
          iodata.problem.verbose, iodata.solver.eigenmode.refine_nonlinear);
      qn->SetTol(iodata.solver.eigenmode.tol);
      qn->SetMaxIter(iodata.solver.eigenmode.nonlinear_max_it);
      if (C)
      {
        qn->SetOperators(stiffness, *C, mass, EigenvalueSolver::ScaleType::NONE);
      }
      else
      {
        qn->SetOperators(stiffness, mass, EigenvalueSolver::ScaleType::NONE);
      }
      qn->SetExtraSystemMatrix(funcA2_full);
      qn->SetPreconditionerUpdate(funcP);
      qn->SetNumModes(iodata.solver.eigenmode.n, iodata.solver.eigenmode.max_size);
      qn->SetPreconditionerLag(iodata.solver.eigenmode.preconditioner_lag,
                               iodata.solver.eigenmode.preconditioner_lag_tol);
      qn->SetMaxRestart(iodata.solver.eigenmode.max_restart);
      qn->SetLinearEigenvalueSquared(!quadratic);
      qn->SetSymmetric(!corrected && !space_op.GetMaterialOp().HasWaveVector());
      qn->SetLinearSolver(linear_solver);
      qn->SetShiftInvert(1i * target);

      // Suppress wave port output during nonlinear eigensolver iterations.
      space_op.GetWavePortOp().SetSuppressOutput(true);
      const int refined_num_conv = qn->Solve();
      space_op.GetWavePortOp().SetSuppressOutput(false);
      return {std::move(qn), refined_num_conv};
    };

    std::tie(eigen, num_conv) =
        RefineEigenproblem(std::move(eigen), num_conv, *K, *M, *ksp, false);
    if (corrected_eigen)
    {
      std::tie(corrected_eigen, corrected_num_conv) =
          RefineEigenproblem(std::move(corrected_eigen), corrected_num_conv, corrected_K_op,
                             *corrected_M.op, *corrected_ksp, true);
    }
  }

  BlockTimer bt2(Timer::POSTPRO);
  SaveMetadata(*ksp);
  // Decision 2159 (OI-EIGEN-SC-CORRECTED-LINEAR-SOLVE-NONCONVERGED-RESULT-UNFLAGGED): the
  // corrected linear solves of the whole self-consistent solve (the refine's included) that
  // did not reach their tolerance, counted for palace.json and the end of the log (the
  // solves build one subspace for all modes: no per-mode split).
  int corrected_solves = 0, corrected_unconverged_solves = 0;
  if (self_consistent_response)
  {
    MFEM_ASSERT(corrected_ksp, "Missing corrected eigenmode linear solver!");
    corrected_solves = corrected_ksp->NumTotalMult();
    corrected_unconverged_solves = corrected_ksp->NumTotalMultUnconverged();
    SaveSurfaceResponseSolverMetadata(space_op.GetComm(), "Eigenmode", corrected_solves,
                                      corrected_ksp->NumTotalMultIterations(),
                                      corrected_unconverged_solves);
  }

  // Calculate and record the error indicators, and postprocess the results.
  Mpi::Print("\nComputing solution error estimates and performing postprocessing\n");
  const int num_requested = iodata.solver.eigenmode.n;
  const int num_report = num_conv;
  if (num_report < num_requested)
  {
    AddFailure("EigenmodeCount", {{"Requested", num_requested}, {"Converged", num_report}},
               "Fewer eigenmodes converged than requested");
    SaveFailures();
    Mpi::Barrier(space_op.GetComm());  // Without converged modes, the simulation aborts
  }
  MFEM_VERIFY(num_report > 0, "Eigenmode solve only found 0 converged modes when "
                                  << num_requested << " were requested!");
  if (num_report < num_requested)
  {
    // Postprocess the converged modes rather than abort, for example when clusters of modes
    // (such as the modes of a PML) keep the eigenvalue solver from converging all of the
    // requested modes within the maximum number of iterations.
    Mpi::Warning(space_op.GetComm(),
                 "Eigenmode solve only found {:d} converged mode{} when {:d} were "
                 "requested, postprocessing the converged modes (increase "
                 "config[\"Solver\"][\"Eigenmode\"][\"MaxIts\"] to converge more modes)!\n",
                 num_report, (num_report > 1) ? "s" : "", num_requested);
  }
  if (!KM)
  {
    // Normalize every converged eigenvector with respect to the mass matrix (unit electric
    // field energy) even if they are not computed to be orthogonal with respect to it.
    KM = space_op.GetInnerProductMatrix(0.0, 1.0, nullptr, M.get(), target);
    eigen->SetBMat(*KM);
    eigen->RescaleEigenvectors(num_report);
    if (corrected_eigen)
    {
      corrected_eigen->SetBMat(*KM);
      corrected_eigen->RescaleEigenvectors(corrected_num_conv);
    }
  }

  std::vector<int> corrected_mode(num_conv, -1);
  std::vector<double> corrected_mode_overlap(num_conv,
                                             std::numeric_limits<double>::quiet_NaN());
  std::vector<std::complex<double>> corrected_omega(corrected_num_conv);
  auto GetOmega = [&](const EigenvalueSolver &solver, int i)
  {
    return internal::EigenvalueToAngularFrequency(solver.GetEigenvalue(i),
                                                  lambda_eigenproblem);
  };
  // The mode-matching table (root); `marked` (MarkNotApplied only): per raw mode whether
  // its measurement is marked (M5).
  int mode_matching_pairs = 0;
  auto PrintModeMatching = [&](int pair_count, const std::vector<bool> *marked)
  {
    Table table;
    table.col_options = {6, 6};
    table.insert(Column("raw", "Raw", 4, {}, {}, ""));
    table.insert(Column("corrected", "Corrected", 9, {}, {}, ""));
    table.insert(Column("overlap", "M-overlap"));
    table.insert(Column("f_raw", "f raw (GHz)"));
    table.insert(Column("f_corrected", "f corrected (GHz)"));
    if (marked)
    {
      table.insert(Column("f_corrected_partial",
                          std::string("f corrected (GHz)") + kCoveragePartialColumnSuffix));
    }
    table["raw"].print_as_int = true;
    table["corrected"].print_as_int = true;
    for (int i = 0; i < pair_count; i++)
    {
      const auto raw_omega = GetOmega(*eigen, i);
      const auto response_omega = corrected_omega[corrected_mode[i]];
      const double f_corrected =
          iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(response_omega.real()) /
          (2 * M_PI);
      table["raw"] << i + 1;
      table["corrected"] << corrected_mode[i] + 1;
      table["overlap"] << corrected_mode_overlap[i];
      table["f_raw"] << iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(
                            raw_omega.real()) /
                            (2 * M_PI);
      if (marked)
      {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const bool mode_marked = i >= static_cast<int>(marked->size()) || (*marked)[i];
        table["f_corrected"] << (mode_marked ? nan : f_corrected);
        table["f_corrected_partial"] << (mode_marked ? f_corrected : nan);
      }
      else
      {
        table["f_corrected"] << f_corrected;
      }
    }
    Mpi::Print("\nSelf-consistent response-corrected mode matching{}:\n{}",
               marked ? " (after the coverage: Coverage.Policy MarkNotApplied)" : "",
               table.format_table());
  };
  if (corrected_eigen)
  {
    MFEM_VERIFY(corrected_num_conv >= iodata.solver.eigenmode.n,
                "Response-corrected eigenmode solve found "
                    << corrected_num_conv << " modes when " << iodata.solver.eigenmode.n
                    << " were requested!");
    for (int j = 0; j < corrected_num_conv; j++)
    {
      corrected_omega[j] = GetOmega(*corrected_eigen, j);
    }

    const int pair_count = std::min(num_conv, corrected_num_conv);
    std::vector<std::vector<double>> overlap(pair_count,
                                             std::vector<double>(corrected_num_conv));
    ComplexVector raw_mode(Curl.Width()), response_mode(Curl.Width());
    raw_mode.UseDevice(true);
    response_mode.UseDevice(true);
    std::vector<double> raw_norm(pair_count), corrected_norm(corrected_num_conv);
    for (int i = 0; i < pair_count; i++)
    {
      eigen->GetEigenvector(i, raw_mode);
      raw_norm[i] =
          std::sqrt(std::abs(linalg::Dot(space_op.GetComm(), raw_mode, *KM, raw_mode)));
    }
    for (int j = 0; j < corrected_num_conv; j++)
    {
      corrected_eigen->GetEigenvector(j, response_mode);
      corrected_norm[j] = std::sqrt(
          std::abs(linalg::Dot(space_op.GetComm(), response_mode, *KM, response_mode)));
    }
    for (int i = 0; i < pair_count; i++)
    {
      eigen->GetEigenvector(i, raw_mode);
      for (int j = 0; j < corrected_num_conv; j++)
      {
        corrected_eigen->GetEigenvector(j, response_mode);
        const double scale = raw_norm[i] * corrected_norm[j];
        MFEM_VERIFY(scale > 0.0, "Cannot match a zero-norm eigenmode!");
        overlap[i][j] = std::min(
            1.0, std::abs(linalg::Dot(space_op.GetComm(), raw_mode, *KM, response_mode)) /
                     scale);
      }
    }
    const auto assignment = internal::MaximumWeightModeAssignment(overlap);
    for (int i = 0; i < pair_count; i++)
    {
      corrected_mode[i] = assignment[i];
      corrected_mode_overlap[i] = overlap[i][assignment[i]];
    }

    mode_matching_pairs = pair_count;
    if (Mpi::Root(space_op.GetComm()) && !mark_not_applied)
    {
      PrintModeMatching(pair_count, nullptr);
    }
  }
  std::vector<std::complex<double>> eigenvalues(num_report), omegas(num_report);
  std::vector<double> errors_bkwd(num_report), errors_abs(num_report);
  // Modes whose eigenvalue differs from the energy balance by more than 10 times the
  // tolerance, and modes for which the eigenvalue is kept, by reason.
  const double tol_eb = 10.0 * iodata.solver.eigenmode.tol;
  std::vector<int> modes_eb;
  double max_error_eb = 0.0;
  std::map<EnergyBalanceStatus, std::vector<int>> modes_kept;

  // Combine the converged eigenvectors to start the next adaptation iteration: only the
  // combinations follow the refinement and rebalancing of the mesh.
  const bool combine_eigenvectors =
      can_warm_start && warm_start_gate.Next(q_region) && adapt_it < refinement.max_it;
  ComplexVector v_comb, v_comb_lambda;
  int num_combined = 0;
  if (combine_eigenvectors)
  {
    for (auto *u : {&v_comb, &v_comb_lambda})
    {
      if (u == &v_comb || blocks)
      {
        u->SetSize(Curl.Width());
        u->UseDevice(true);
        *u = 0.0;
      }
    }
  }
  // Field output can construct large libCEED visualization operators, and identification
  // v2's serving of the modes builds its cut-cell rules and reads its stored models after
  // the solve. In those cases, stage the converged eigenvectors in host memory so the
  // eigensolver and matrices can release their device allocations before postprocessing.
  const bool stage_eigenvectors = post_op.WillWriteFields() || v2_route != nullptr;
  std::vector<std::vector<std::complex<double>>> eigenvectors;
  if (stage_eigenvectors)
  {
    eigenvectors.assign(num_report, std::vector<std::complex<double>>(Curl.Width()));
  }
  ComplexVector E(Curl.Width());
  E.UseDevice(true);
  {
    // The frequency reported for each mode keeps the real part of the eigenvalue and takes
    // the imaginary part from the energy balance of the eigenvector, with the operators of
    // the problem it solves (the frequency-dependent terms of a nonlinear problem
    // included): see GetEnergyBalanceFrequency.
    ComplexVector y(Curl.Width());
    y.UseDevice(true);
    // As funcA2_full, with no value where a wave port mode solve does not converge, instead
    // of an error after the eigenvalue solve.
    const ExtraSystemMatrixFunction funcA2_eb = [&space_op](std::complex<double> lambda)
        -> std::optional<std::unique_ptr<ComplexOperator>>
    {
      auto A2 = space_op.TryGetExtraSystemOperator(lambda / 1i, Operator::DIAG_ZERO);
      if (!A2.available)
      {
        return std::nullopt;
      }
      return std::move(A2.A2);
    };
    for (int i = 0; i < num_report; i++)
    {
      eigenvalues[i] = eigen->GetEigenvalue(i);
      errors_bkwd[i] = eigen->GetError(i, EigenvalueSolver::ErrorType::BACKWARD);
      errors_abs[i] = eigen->GetError(i, EigenvalueSolver::ErrorType::ABSOLUTE);
      eigen->GetEigenvector(i, E);

      // Linear EVP has eigenvalue μ = -λ² = ω², quadratic EVP solves for eigenvalue λ = iω.
      const std::complex<double> omega =
          (!has_C && !has_A2) ? std::sqrt(eigenvalues[i]) : eigenvalues[i] / 1i;
      const auto eb = GetEnergyBalanceFrequency(space_op.GetComm(), E, omega, *K, C.get(),
                                                *M, has_A2 ? &funcA2_eb : nullptr, y);
      omegas[i] = eb.omega;
      AddFailure(space_op.GetWavePortOp(), {{"Mode", i + 1}});
      if (eb.status != EnergyBalanceStatus::CONVERGED)
      {
        modes_kept[eb.status].push_back(i + 1);
      }
      // Relative difference of the eigenvalue and the frequency of the mode, that of their
      // imaginary parts (a NaN is listed, but not kept as the maximum).
      const double error_eb = std::abs(omega - omegas[i]) / std::abs(omegas[i]);
      if (!(error_eb <= tol_eb))
      {
        AddFailure("EigenvalueEnergyBalance", {{"Mode", i + 1}}, {error_eb, tol_eb});
        if (i < num_requested)
        {
          modes_eb.push_back(i + 1);
          max_error_eb = std::max(max_error_eb, error_eb);
        }
      }
      if (stage_eigenvectors)
      {
        E.Get(eigenvectors[i].data(), E.Size(), false);
      }
    }
  }
  // The linear solver, its operator and its preconditioner are no longer needed: the
  // eigenvalue solvers compute the eigenvectors in Solve (see RescaleEigenvectors). Release
  // them, so that the sensitivities and the postprocessing do not add to their memory.
  ksp.reset();
  A.reset();
  P.reset();

  // The sensitivities at the frequencies of the modes, as reported: their imaginary parts
  // are those of the energy balance, which keeps the quality factor of a weakly damped mode
  // accurate.
  if (!iodata.sensitivity.empty())
  {
    PostprocessSensitivities(space_op, *eigen, C.get(), *M, has_A2, omegas);
  }

  // Stage the self-consistent corrected mode assigned to each reported mode with it, so
  // that the corrected eigensolver and its operators are released with the raw ones.
  std::vector<std::vector<std::complex<double>>> corrected_eigenvectors;
  if (stage_eigenvectors && corrected_eigen)
  {
    corrected_eigenvectors.resize(num_report);
    for (int i = 0; i < num_report; i++)
    {
      if (corrected_mode[i] >= 0)
      {
        corrected_eigenvectors[i].resize(Curl.Width());
        corrected_eigen->GetEigenvector(corrected_mode[i], E_corrected);
        E_corrected.Get(corrected_eigenvectors[i].data(), E_corrected.Size(), false);
      }
    }
  }

  // The target window is checked with the configuration; a mode may converge outside it.
  for (std::size_t m = 0; m < iodata.domains.materials.size(); m++)
  {
    const auto &material = iodata.domains.materials[m];
    if (permittivity::IsPassiveByConstruction(material.permittivity_terms))
    {
      continue;
    }
    const auto defects =
        permittivity::FindDefects(material.epsilon_r.s[0], material.permittivity_terms);
    for (int i = 0; i < num_report; i++)
    {
      const double omega = eigenvalues[i].imag();
      if (permittivity::Contains(defects.gain, omega))
      {
        Mpi::Warning("Eigenmode {:d} at {:.6g} GHz lies where the frequency-dependent "
                     "Permittivity of material {:d} has gain, a negative dissipated "
                     "power!\nThe mode solves the model as given; a fit may only be meant "
                     "for some frequencies.\n",
                     i + 1,
                     iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) /
                         (2.0 * std::numbers::pi),
                     m + 1);
      }
    }
  }
  // A mode may also converge outside the tables of the conductor terms, which hold the
  // conductivity constant there, or where its first-order continuation to the complex
  // frequency of the mode is inaccurate.
  const auto conductor_terms =
      permittivity::ConductorTerms(iodata.domains, iodata.boundaries);
  std::vector<int> modes_table, modes_continuation;
  for (int i = 0; i < num_report && !conductor_terms.empty(); i++)
  {
    switch (permittivity::GetConductorTermAccuracy(conductor_terms, eigenvalues[i] / 1i))
    {
      case permittivity::ConductorTermAccuracy::OUTSIDE_TABLE:
        modes_table.push_back(i + 1);
        break;
      case permittivity::ConductorTermAccuracy::INACCURATE_CONTINUATION:
        modes_continuation.push_back(i + 1);
        break;
      case permittivity::ConductorTermAccuracy::ACCURATE:
        break;
    }
  }
  if (!modes_table.empty())
  {
    const bool plural = modes_table.size() > 1;
    Mpi::Warning("Eigenmode{} {} {} outside the frequencies of a TabulatedConductivity "
                 "permittivity term, which holds its conductivity constant there, so that "
                 "{} not accurate!\n",
                 plural ? "s" : "", fmt::join(modes_table, ", "), plural ? "lie" : "lies",
                 plural ? "they are" : "it is");
  }
  if (!modes_continuation.empty())
  {
    Mpi::Warning("The conductivity of the conductor permittivity terms is continued to the "
                 "complex frequency of eigenmode{} {} from its real part to first order, "
                 "which is not accurate at Q < 10 or above the gap frequency 2Δ/h of a "
                 "MattisBardeen term!\n",
                 (modes_continuation.size() > 1) ? "s" : "",
                 fmt::join(modes_continuation, ", "));
  }

  if (stage_eigenvectors)
  {
    corrected_eigen.reset();
    corrected_ksp.reset();
    corrected_A.reset();
    corrected_Kp = {};
    corrected_K = {};
    corrected_Mp = {};
    corrected_M = {};
    eigen.reset();
    KM.reset();
    divfree.reset();
    Kp.reset();
    Cp.reset();
    Mp.reset();
    A2_0.reset();
    A2_1.reset();
    A2_2.reset();
    for (auto &A2_pml_k : A2_pml)
    {
      A2_pml_k.reset();
    }
    A2.reset();
    interp_op.reset();
    K.reset();
    C.reset();
    M.reset();
  }
  Mpi::Print("\n");
  std::vector<bool> mode_marked;

  // A mode whose magnetic energy is negligible against its electric energy is a
  // longitudinal field, such as the gradient fields which solve the equations at a zero of
  // a frequency-dependent permittivity (see the guide). Their curl, and so their magnetic
  // energy, is the error of the solve: 3e-16 to 1.2e-15 of the electric energy for
  // cavity_lorentz.json at Tol 1e-8 from a Target of 2.905 GHz. The modes of that example
  // which accumulate at its resonance have 1.4e-2. The modes are kept and listed. The
  // electric energy is the field energy with ε∞ (PostOperator::GetDomainFieldEnergies):
  // the stored energy is not specified for a PoleResidue term, and the material energy,
  // with Re ε(ω), vanishes at the zero of ε.
  constexpr double longitudinal_tol = 1.0e-8;
  std::vector<int> longitudinal;
  for (int i = 0; i < num_report; i++)
  {
    // Get the frequency of the mode and the errors of the eigenpair.
    std::complex<double> omega = omegas[i];
    double error_bkwd = errors_bkwd[i];
    double error_abs = errors_abs[i];

    // Compute B = -1/(iω) ∇ x E on the true dofs, and set the internal GridFunctions in
    // PostOperator for all postprocessing operations.
    if (stage_eigenvectors)
    {
      E.Set(eigenvectors[i].data(), E.Size(), false);
    }
    else
    {
      eigen->GetEigenvector(i, E);
    }
    linalg::NormalizePhase(space_op.GetComm(), E);
    if (combine_eigenvectors)
    {
      num_combined += AddWarmStartEigenvector(space_op.GetComm(), E, eigenvalues[i], v_comb,
                                              blocks ? &v_comb_lambda : nullptr);
    }
    if (response_correction && !response_correction->IsRawFallback() &&
        response_correction->HasConductorConsistencyProbes())
    {
      // The conductor-consistency gate on the Maxwell path (idfix DESIGN B.3; decision
      // 1064 (1)): this mode's field, before its energies. The self-consistent eigenproblem
      // was solved once for every mode above, before this gate could act: an exclusion here
      // is recorded SelfConsistentPreGate (the fixed-trace letters are exact; a named
      // limitation the coverage report carries).
      BlockTimer gate_timer(Timer::POSTPRO_RESPONSE_COUPON);
      response_correction->ApplyConductorConsistencyGate(
          E, i,
          iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega.real()) /
              (2 * M_PI),
          self_consistent_response);
      if (response_correction->HasMagneticModels())
      {
        // The dual R0-a gate on the magnetic term (the same pre-gate caveat).
        response_correction->ApplyMagneticConductorConsistencyGate(
            E, i,
            iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega.real()) /
                (2 * M_PI));
      }
    }

    Curl.Mult(E.Real(), B.Real());
    Curl.Mult(E.Imag(), B.Imag());
    B *= -1.0 / (1i * omega);
    if (space_op.GetMaterialOp().HasWaveVector())
    {
      // Calculate B field correction for Floquet BCs.
      // B = -1/(iω) ∇ x E + 1/ω kp x E.
      floquet_corr->AddMult(E, B, 1.0 / omega);
      AddFailure("FloquetCorrection", {{"Mode", i + 1}}, floquet_corr->TakeFailure());
    }

    const ComplexVector *recovered_flux = nullptr;
    if (post_op.NeedsRecoveredElectricFlux())
    {
      Mpi::Print(" Recovering electric flux for interface postprocessing\n");
      estimator.RecoverElectricFlux(E, D);
      post_op.SetRecoveredElectricFlux(D);
      recovered_flux = &D;
    }
    if (corrected_mode[i] >= 0)
    {
      if (stage_eigenvectors)
      {
        E_corrected.Set(corrected_eigenvectors[i].data(), E_corrected.Size(), false);
      }
      else
      {
        corrected_eigen->GetEigenvector(corrected_mode[i], E_corrected);
      }
      linalg::NormalizePhase(space_op.GetComm(), E_corrected);
      const ComplexVector *corrected_flux = nullptr;
      if (post_op.NeedsRecoveredElectricFlux())
      {
        Mpi::Print(" Recovering electric flux for self-consistent corrected mode\n");
        estimator.RecoverElectricFlux(E_corrected, D_corrected);
        corrected_flux = &D_corrected;
      }
      post_op.SetSurfaceResponseCorrectedField(E_corrected, corrected_flux,
                                               corrected_omega[corrected_mode[i]],
                                               corrected_mode_overlap[i]);
    }
    auto total_domain_energy =
        post_op.MeasureAndPrintAll(i, E, B, omega, error_abs, error_bkwd, num_report);
    if (v2_route)
    {
      // The new route's raw energies of this mode and its field in volts, held for its
      // batch (MX5b; M2 MAJOR-2, m3: at most 16 modes held).
      if (!v2_batch)
      {
        v2_batch.emplace(iodata, *iodata.solver.surface_response_correction,
                         space_op.GetMaterialOp(), post_op.GetSurfacePostOp(),
                         space_op.GetNDSpace().GetParMesh(), *v2_route,
                         *surface_participation, v2_record);
      }
      auto raw = identv2::MaxwellFieldRawOf(
          post_op.GetCachedMaxwellEnergies(), i + 1,
          iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega.real()) /
              (2 * M_PI),
          0);
      raw.ports = post_op.GetCachedModePorts();  // the join's fingerprint
      // The last mode (no solve follows: the solver went before the loop) waits for Finish.
      v2_batch->Add(identv2::MaxwellPartsInVolts(
                        E, space_op.GetNDSpace().Get(),
                        iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0)),
                    raw, i + 1 == num_report);
    }
    if (mark_not_applied)
    {
      // M5: no printed measurement = marked (fail-closed).
      mode_marked.push_back(post_op.TakeSurfaceResponseMeasurementMarked().value_or(true));
    }
    if (const auto [energy_elec, energy_mag] = post_op.GetDomainFieldEnergies();
        energy_mag < longitudinal_tol * energy_elec)
    {
      longitudinal.push_back(i + 1);
    }
    if (i < num_requested)
    {
      if (recovered_flux)
      {
        estimator.AddErrorIndicator(E, B, *recovered_flux, total_domain_energy, indicator);
      }
      else
      {
        // Frequency-dependent materials use Re{ω} of the eigenvalue, as in postprocessing.
        estimator.AddErrorIndicator(E, B, total_domain_energy, omega.real(), indicator);
      }
    }
  }
  if (!longitudinal.empty())
  {
    Mpi::Warning(
        "Eigenmode{} {} {} a magnetic energy below {:.0e} of the electric energy!\n"
        "These are longitudinal fields, which solve the equations without a "
        "magnetic field, such as the gradient fields at a zero of a "
        "frequency-dependent permittivity.\n",
        (longitudinal.size() > 1) ? "s" : "", fmt::join(longitudinal, ", "),
        (longitudinal.size() > 1) ? "have" : "has", longitudinal_tol);
  }
  // IDENTIFICATION v2's SERVING AFTER THE MODE LOOP (lane idv2-wire-mx, MX5b): the held
  // modes' last batch (or the word of no converged mode: M2 m7); its rows into the table
  // and palace.json's SurfaceResponse.V2Serving.
  if (v2_route)
  {
    estimator_held.reset();  // the solves' remains no later step reads go first
    if (v2_batch)
    {
      v2_batch->Finish();
    }
    else
    {
      identv2::MaxwellFieldBatch(iodata, *iodata.solver.surface_response_correction,
                                 space_op.GetMaterialOp(), post_op.GetSurfacePostOp(),
                                 space_op.GetNDSpace().GetParMesh(), *v2_route,
                                 *surface_participation, v2_record)
          .Finish();
    }
    SaveMaxwellServingRecord(v2_record, space_op.GetComm());
  }
  post_op.MeasureFinalize(indicator);
  if (mark_not_applied && mode_matching_pairs > 0 && Mpi::Root(space_op.GetComm()))
  {
    PrintModeMatching(mode_matching_pairs, &mode_marked);
  }
  if (response_correction)
  {
    SaveMetadata(*response_correction);
  }
  if (const auto *candidate = post_op.GetImpedanceRuleCandidateRecord())
  {
    // The impedance-metal rule (RECORD): the candidate block and the candidate's
    // conductor-consistency records, never of record.
    SaveImpedanceRuleCandidateMetadata(*candidate);
    post_op.WriteImpedanceRuleCandidateRecords();
  }
  if (corrected_unconverged_solves > 0)
  {
    Mpi::Warning(
        space_op.GetComm(),
        "{:d} of {:d} corrected linear solves did not reach their tolerance in the "
        "self-consistent corrected eigenproblem: its corrected values rest on inexact "
        "solves; allow more iterations (Solver.Linear.MaxIts); loosen Solver.Linear.Tol "
        "only where the corrected values are shown insensitive to it\n",
        corrected_unconverged_solves, corrected_solves);
  }
  if (!modes_kept.empty())
  {
    std::string reasons;
    for (const auto &[status, modes] : modes_kept)
    {
      const char *reason = "";
      switch (status)
      {
        case EnergyBalanceStatus::NO_ROOT:
          reason = "no decay rate balances the imaginary part of the energy balance at the "
                   "frequency of the eigenvalue";
          break;
        case EnergyBalanceStatus::NOT_CONVERGED:
          reason = "the energy balance did not converge with the frequency-dependent terms";
          break;
        case EnergyBalanceStatus::NOT_EVALUATED:
          reason = "the frequency-dependent terms could not be evaluated near the "
                   "eigenvalue (a wave port mode solve did not converge)";
          break;
        case EnergyBalanceStatus::UNBALANCED:
          reason = "the eigenvector does not balance its magnetic and electric energies at "
                   "the frequency of the eigenvalue, so that it does not solve the problem "
                   "there (as for a spurious gradient field)";
          break;
        case EnergyBalanceStatus::CONVERGED:
          break;
      }
      for (int mode : modes)
      {
        AddFailure("EnergyBalance", {{"Mode", mode}}, reason);
      }
      reasons += fmt::format("\n Mode{} {}: {}", (modes.size() > 1) ? "s" : "",
                             fmt::join(modes, ", "), reason);
    }
    Mpi::Warning("Im{{f}} and Q of the following modes are those of the eigenvalue, not of "
                 "the energy balance of the eigenvector:{}\n",
                 reasons);
  }
  if (!modes_eb.empty())
  {
    // The absolute error of an eigenvalue is shared by its real and imaginary parts, while
    // the energy balance of the eigenvector, which gives the imaginary part of the reported
    // frequency, is not affected by the error of the eigenvalue.
    const bool unrefined = hybrid_seed && !iodata.solver.eigenmode.refine_nonlinear;
    const bool plural = modes_eb.size() > 1;
    Mpi::Warning("The eigenvalue{} of mode{} {} differ{} from the energy balance of the "
                 "eigenvector{} by {}a relative {:.2e}, more than 10 times "
                 "config[\"Solver\"][\"Eigenmode\"][\"Tol\"]: {}!\n",
                 plural ? "s" : "", plural ? "s" : "", fmt::join(modes_eb, ", "),
                 plural ? "" : "s", plural ? "s" : "", plural ? "up to " : "", max_error_eb,
                 unrefined
                     ? "the eigenpairs of the nonlinear problem are not refined "
                       "(config[\"Solver\"][\"Eigenmode\"][\"RefineNonlinear\"]), and the "
                       "frequencies are not accurate"
                     : "the eigenvalues are not converged to the tolerance. Im{f} and Q "
                       "are those of the energy balance, while Re{f}, that of the "
                       "eigenvalue, can be off by a similar amount, which a smaller "
                       "config[\"Solver\"][\"Linear\"][\"Tol\"] reduces");
  }
  if (num_combined > 0 && ContinueAdaptation(adapt_it, space_op.GlobalTrueVSize(),
                                             indicator.Norml2(space_op.GetComm())))
  {
    prev_eigenvectors = std::make_unique<VectorFieldTransfer>(
        space_op.GetNDSpace().GetParMesh(), iodata.solver.order);
    for (auto *u : {&v_comb, &v_comb_lambda})
    {
      if (u == &v_comb || blocks)
      {
        prev_eigenvectors->AddField(space_op.GetNDSpace().Get(), u->Real());
        prev_eigenvectors->AddField(space_op.GetNDSpace().Get(), u->Imag());
      }
    }
    prev_num_eigenvectors = num_combined;
  }
  return {indicator, space_op.GlobalTrueVSize()};
}

void EigenSolver::PostprocessSensitivities(
    SpaceOperator &space_op, const EigenvalueSolver &eigen, const ComplexOperator *C,
    const ComplexOperator &M, bool has_A2,
    const std::vector<std::complex<double>> &omega) const
{
  // T(λ) = K + λ C + λ² M + A2(λ), with λ = iω, is complex symmetric, so its left
  // eigenvectors are its right ones: a simple eigenvalue changes by
  // dλ = -xᵀ ∂T x / xᵀ T'(λ) x where T is holomorphic (see below where it is not), and no
  // adjoint solve is needed. At fixed R, L and C of the lumped ports, the per-square values
  // R q_e, L q_e and C / q_e of each element e change with its shape, through
  // q_e = n w_e / l_e (see LumpedPortData).
  const DesignVelocities velocities(design_velocities.get(), iodata, space_op.GetMesh());
  std::unique_ptr<NodalGradients> gradients;
  if (iodata.sensitivity.gradient)
  {
    gradients = std::make_unique<NodalGradients>(iodata, space_op.GetMesh());
  }
  const int n_modes = static_cast<int>(omega.size());
  Mpi::Print("\nComputing the sensitivities of {:d} mode{}\n", n_modes,
             (n_modes > 1) ? "s" : "");
  const auto comm = space_op.GetComm();
  const int size = space_op.GetNDSpace().GetTrueVSize();
  ComplexVector x(size), y(size);
  x.UseDevice(true);
  y.UseDevice(true);

  // The R, L and C of each element of the active lumped ports, and the derivatives of the
  // logarithms of their per-square values with respect to the design parameters.
  constexpr std::array<const char *, 3> port_elements = {"R", "L", "C"};
  struct PortTerm
  {
    int idx, elem, element;
  };
  std::vector<PortTerm> port_terms;
  const auto &lumped_port_op = space_op.GetLumpedPortOp();
  for (const auto &[idx, data] : lumped_port_op)
  {
    if (!data.active)
    {
      continue;
    }
    for (std::size_t e = 0; e < data.elems.size(); e++)
    {
      for (int k = 0; k < 3; k++)
      {
        if (std::abs(std::array{data.R, data.L, data.C}[k]) > 0.0)
        {
          port_terms.push_back({idx, static_cast<int>(e), k});
        }
      }
    }
  }
  std::vector<std::vector<double>> dlogc;
  if (velocities.Size() > 0 && !port_terms.empty())
  {
    dlogc = velocities.Differentiate(
        [&](const mfem::ParMesh &moved)
        {
          std::vector<double> logc;
          std::unique_ptr<LumpedPortData> port;
          for (std::size_t t = 0; t < port_terms.size(); t++)
          {
            const auto &term = port_terms[t];
            if (t == 0 || term.idx != port_terms[t - 1].idx)
            {
              port = std::make_unique<LumpedPortData>(
                  iodata.boundaries.lumpedport.at(term.idx), space_op.GetMaterialOp(),
                  moved);
            }
            const double q = port->GetToSquare(*port->elems[term.elem]);
            const double c =
                std::array{port->R * q, port->L * q, port->C / q}[term.element];
            logc.push_back(std::log(std::abs(c)));
          }
          return logc;
        });
  }

  // xᵀ dT x for each port term is that of GetLumpedPortDerivatives at a0 = a1 = a2 = 1,
  // times λ, 1 or λ² for R, L or C.
  std::vector<std::unique_ptr<ComplexOperator>> port_ops(port_terms.size());
  {
    std::array<std::unique_ptr<ComplexOperator>, 3> dT;
    for (std::size_t t = 0; t < port_terms.size(); t++)
    {
      const auto &term = port_terms[t];
      if (t == 0 || term.idx != port_terms[t - 1].idx ||
          term.elem != port_terms[t - 1].elem)
      {
        dT = space_op.GetLumpedPortDerivatives(term.idx, term.elem, 1.0, 1.0, 1.0);
      }
      port_ops[t] = std::move(dT[term.element]);
    }
  }

  // The derivatives of ω of each mode with respect to each design parameter, then to
  // relative changes of the properties of each material and of the R, L and C of each
  // lumped port.
  std::vector<std::string> names = velocities.GetNames();

  // The derivatives of the K, C and M parts of T, which xᵀ dT x combines with 1, λ and λ²
  // for each mode, and those of A2(ω) for each mode.
  struct MaterialTerm
  {
    const std::vector<int> *attributes;
    MaterialProperty property;
    std::array<std::unique_ptr<ComplexOperator>, 3> parts;
  };
  std::vector<MaterialTerm> material_terms;
  for (std::size_t k = 0; k < iodata.domains.materials.size(); k++)
  {
    const auto &material = iodata.domains.materials[k];
    for (const auto property : GetMaterialProperties(material))
    {
      auto &term = material_terms.emplace_back(&material.attributes, property);
      for (int j = 0; j < 3; j++)
      {
        term.parts[j] = space_op.GetSystemMaterialDerivative(
            property, material.attributes, (j == 0) ? 1.0 : 0.0, (j == 1) ? 1.0 : 0.0,
            (j == 2) ? 1.0 : 0.0, std::nullopt);
      }
      names.push_back(MaterialDerivativeName(k, ToString(property)));
    }
  }
  std::map<std::pair<int, int>, std::size_t> port_names;
  for (const auto &term : port_terms)
  {
    if (port_names.try_emplace({term.idx, term.element}, names.size()).second)
    {
      names.push_back(LumpedPortDerivativeName(term.idx, port_elements[term.element]));
    }
  }

  // The derivatives with respect to a relative change of the width of each port element,
  // to which its per-square values R q_e and L q_e are proportional and C / q_e inversely
  // so, for the clients of the gradients to chain with the changes of q_e = n w_e / l_e.
  std::map<std::pair<int, int>, std::size_t> width_names;
  for (const auto &term : port_terms)
  {
    if (width_names.try_emplace({term.idx, term.elem}, names.size()).second)
    {
      names.push_back(LumpedPortWidthDerivativeName(term.idx, term.elem));
    }
  }
  std::vector<std::vector<std::complex<double>>> domega(
      names.size(), std::vector<std::complex<double>>(n_modes, 0.0));
  std::vector<bool> degenerate(n_modes, false);

  // f = Re{ω} / 2π and Q = |ω| / 2 |Im{ω}|, with dQ = ar Re{dω} + ai Im{dω}: {Q, ar, ai}.
  // The quality factor of a mode without losses is not defined.
  const double GHz = iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) /
                     (2.0 * std::numbers::pi);
  auto QualityFactor = [](std::complex<double> w) -> std::optional<std::array<double, 3>>
  {
    if (w.imag() == 0.0)
    {
      return std::nullopt;
    }
    const double Q = 0.5 * std::abs(w) / std::abs(w.imag());
    return std::array{Q, Q * w.real() / std::norm(w),
                      Q * (w.imag() / std::norm(w) - 1.0 / w.imag())};
  };
  for (int m = 0; m < n_modes; m++)
  {
    for (int k = 0; k < n_modes; k++)
    {
      if (k != m && std::abs(omega[k] - omega[m]) < 1.0e-6 * std::abs(omega[m]))
      {
        Mpi::Warning("Mode {:d} is degenerate, so its derivatives are not defined!\n",
                     m + 1);
        degenerate[m] = true;
        break;
      }
    }
    if (degenerate[m])
    {
      continue;
    }
    const std::complex<double> lambda = 1i * omega[m], lambda2 = lambda * lambda;
    eigen.GetEigenvector(m, x);
    // The derivatives d_r and d_i of xᵀ T x along the real and imaginary axes of λ. A2 is
    // not holomorphic where it has the conductor terms of a conductivity boundary, which
    // are continued from real frequencies to first order, so its two derivatives are taken.
    std::complex<double> d_r = 2.0 * lambda * TransposeProduct(comm, M, x, y);
    if (C)
    {
      d_r += TransposeProduct(comm, *C, x, y);
    }
    std::complex<double> d_i = 1i * d_r;
    if (has_A2)
    {
      // Fourth-order central differences of xᵀ A2(λ) x along each axis.
      const double h = 1.0e-3 * std::abs(lambda);
      auto A2 = [&](std::complex<double> t)
      {
        auto A = space_op.GetExtraSystemMatrix((lambda + t) / 1i, Operator::DIAG_ZERO);
        return A ? TransposeProduct(comm, *A, x, y) : 0.0;
      };
      auto Difference = [&](std::complex<double> e)
      {
        return (8.0 * (A2(h * e) - A2(-h * e)) - (A2(2.0 * h * e) - A2(-2.0 * h * e))) /
               (12.0 * h);
      };
      d_r += Difference(1.0);
      d_i += Difference(1i);
    }

    // For r = xᵀ ∂T x, dλ = dλ_r + i dλ_i solves r + d_r dλ_r + d_i dλ_i = 0, two real
    // equations, so that dω = -i dλ is real-linear in r: dω = a Re{r} + b Im{r}. For a
    // holomorphic T, d_i = i d_r, and dω = i r / d_r.
    const double det = d_r.real() * d_i.imag() - d_i.real() * d_r.imag();
    auto Solve = [&](std::complex<double> r)
    {
      const double dl_r = (d_i.real() * r.imag() - d_i.imag() * r.real()) / det;
      const double dl_i = (d_r.imag() * r.real() - d_r.real() * r.imag()) / det;
      return std::complex<double>(dl_i, -dl_r);
    };
    const std::complex<double> a = Solve(1.0), b = Solve(1i);
    auto Omega = [&](std::complex<double> r) { return a * r.real() + b * r.imag(); };
    auto Product = [&](const ComplexOperator *dT) -> std::complex<double>
    { return dT ? TransposeProduct(comm, *dT, x, y) : 0.0; };
    std::size_t k = 0;
    if (velocities.Size() > 0 || gradients)
    {
      const auto dT = space_op.GetSystemShapeDerivative(1.0, lambda, lambda2, omega[m]);
      Vector gr, gi;
      GetComplexShapeGradient(*dT[0], *dT[1], x, gr, gi);
      const auto dr = velocities.Contract(gr), di = velocities.Contract(gi);
      for (std::size_t p = 0; p < velocities.Size(); p++)
      {
        domega[k++][m] = a * dr[p] + b * di[p];
      }
      if (gradients)
      {
        // The real and imaginary parts of the gradient of ω, a gr + b gi, and that of Q.
        Vector dwr(gr), dwi(gr);
        dwr *= a.real();
        dwr.Add(b.real(), gi);
        dwi *= a.imag();
        dwi.Add(b.imag(), gi);
        gradients->Add({{"Quantity", "Frequency"}, {"Mode", m + 1}}, dwr, GHz);
        if (const auto q = QualityFactor(omega[m]))
        {
          dwr *= (*q)[1];
          dwr.Add((*q)[2], dwi);
          gradients->Add({{"Quantity", "QualityFactor"}, {"Mode", m + 1}}, dwr, 1.0);
        }
      }
    }
    for (const auto &term : material_terms)
    {
      auto r = Product(term.parts[0].get()) + lambda * Product(term.parts[1].get()) +
               lambda2 * Product(term.parts[2].get());
      if (has_A2)
      {
        const auto dA2 = space_op.GetSystemMaterialDerivative(
            term.property, *term.attributes, 0.0, 0.0, 0.0, omega[m]);
        r += Product(dA2.get());
      }
      domega[k++][m] = Omega(r);
    }
    const std::array<std::complex<double>, 3> port_scale = {lambda, 1.0, lambda2};
    for (std::size_t t = 0; t < port_terms.size(); t++)
    {
      const auto &term = port_terms[t];
      const auto dw = Omega(port_scale[term.element] * Product(port_ops[t].get()));
      for (std::size_t p = 0; p < dlogc.size(); p++)
      {
        domega[p][m] += dw * dlogc[p][t];
      }
      domega[port_names.at({term.idx, term.element})][m] += dw;
      domega[width_names.at({term.idx, term.elem})][m] += (term.element == 2) ? -dw : dw;
    }
  }

  // The derivatives of a degenerate mode are not defined.
  std::vector<int> modes(n_modes);
  auto f = nlohmann::json::array(), Q = nlohmann::json::array();
  std::vector<std::array<double, 2>> aQ(n_modes, {0.0, 0.0});
  for (int m = 0; m < n_modes; m++)
  {
    const auto w = omega[m];
    modes[m] = m + 1;
    f.push_back(w.real() * GHz);
    if (const auto q = QualityFactor(w))
    {
      Q.push_back((*q)[0]);
      aQ[m] = {(*q)[1], (*q)[2]};
    }
    else
    {
      Q.push_back(nullptr);
    }
  }
  nlohmann::json df = nlohmann::json::object(), dQ = nlohmann::json::object();
  for (std::size_t k = 0; k < names.size(); k++)
  {
    auto &dfk = df[names[k]], &dQk = dQ[names[k]];
    dfk = nlohmann::json::array();
    dQk = nlohmann::json::array();
    for (int m = 0; m < n_modes; m++)
    {
      const auto dw = domega[k][m];
      if (degenerate[m])
      {
        dfk.push_back(nullptr);
      }
      else
      {
        dfk.push_back(GHz * dw.real());
      }
      if (Q[m].is_null() || degenerate[m])
      {
        dQk.push_back(nullptr);
      }
      else
      {
        dQk.push_back(aQ[m][0] * dw.real() + aQ[m][1] * dw.imag());
      }
    }
  }
  const nlohmann::json sensitivities = {
      {"Frequency",
       {{"Unit", "GHz"}, {"Modes", modes}, {"Value", f}, {"Derivatives", std::move(df)}}},
      {"QualityFactor",
       {{"Unit", ""}, {"Modes", modes}, {"Value", Q}, {"Derivatives", std::move(dQ)}}}};
  WriteSensitivities(sensitivities, post_dir, comm, gradients.get());
}

}  // namespace palace
