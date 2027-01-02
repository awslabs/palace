// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "iodata.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "utils/enum_string.hpp"
#include "utils/outputfile.hpp"

namespace palace
{

namespace
{

using json = nlohmann::json;
using Entry = std::pair<std::string, json>;

// Fill the key if absent, or if the user wrote the explicit "Default" sentinel.
void Concretize(json &j, const std::string &key, const json &value)
{
  auto it = j.find(key);
  if (it == j.end())
  {
    j[key] = value;
    return;
  }
  if (it->is_string() && it->get<std::string>() == "Default")
  {
    *it = value;
  }
}

void ApplyEntries(json &j, const std::vector<Entry> &entries)
{
  for (const auto &[key, value] : entries)
  {
    Concretize(j, key, value);
  }
}

void ConcretizeProblem(const config::ProblemData &problem, json &j_problem)
{
  ApplyEntries(j_problem, {{"Type", ToString(problem.type)},
                           {"Verbose", problem.verbose},
                           {"Output", problem.output}});
  if (!j_problem.contains("OutputFormats"))
  {
    j_problem["OutputFormats"] = json::object();
  }
  ApplyEntries(
      j_problem["OutputFormats"],
      {{"Paraview", problem.output_formats.paraview},
       {"GridFunction", problem.output_formats.gridfunction},
       {"InteriorBoundaries", ToString(problem.output_formats.interior_boundaries)}});
}

void ConcretizeLinear(const config::LinearSolverData &linear, json &j_linear)
{
  ApplyEntries(j_linear,
               {{"Type", ToString(linear.type)},
                {"KSPType", ToString(linear.krylov_solver)},
                {"Tol", linear.tol},
                {"MaxIts", linear.max_it},
                {"MaxSize", linear.max_size},
                {"InitialGuess", static_cast<bool>(linear.initial_guess)},
                {"MGMaxLevels", linear.mg_max_levels},
                {"MGCoarsenType", ToString(linear.mg_coarsening)},
                {"MGUseMesh", linear.mg_use_mesh},
                {"MGCycleIts", linear.mg_cycle_it},
                {"MGSmoothIts", linear.mg_smooth_it},
                {"MGSmoothOrder", linear.mg_smooth_order},
                {"MGSmoothEigScaleMax", linear.mg_smooth_sf_max},
                {"MGSmoothEigScaleMin", linear.mg_smooth_sf_min},
                {"MGSmoothChebyshev4th", linear.mg_smooth_cheby_4th},
                {"MGCycleType", ToString(linear.mg_cycle)},
                {"MGAuxiliarySmoother", static_cast<bool>(linear.mg_smooth_aux)},
                {"PCMatReal", linear.pc_mat_real},
                {"PCMatShifted", static_cast<bool>(linear.pc_mat_shifted)},
                {"ComplexCoarseSolve", linear.complex_coarse_solve},
                {"DropSmallEntries", linear.drop_small_entries},
                {"PMLSubdomainSolver", ToString(linear.pml_subdomain_solver)},
                {"PMLSmootherThreshold", linear.pml_smoother_threshold},
                {"ReorderingReuse", linear.reorder_reuse},
                {"PCSide", ToString(linear.pc_side)},
                {"ColumnOrdering", ToString(linear.sym_factorization)},
                {"STRUMPACKCompressionType", ToString(linear.strumpack_compression_type)},
                {"STRUMPACKCompressionTol", linear.strumpack_lr_tol},
                {"STRUMPACKLossyPrecision", linear.strumpack_lossy_precision},
                {"STRUMPACKButterflyLevels", linear.strumpack_butterfly_l},
                {"SuperLU3DCommunicator", linear.superlu_3d},
                {"AMSVectorInterpolation", linear.ams_vector_interp},
                {"AMSSingularOperator", static_cast<bool>(linear.ams_singular_op)},
                {"LondonPCShift", linear.london_pc_shift},
                {"AMGAggressiveCoarsening", static_cast<bool>(linear.amg_agg_coarsen)},
                {"AMSMaxIts", linear.ams_max_it},
                {"AMSAgglomerationTarget", linear.ams_agglomeration_target},
                {"DivFreeTol", linear.divfree_tol},
                {"DivFreeMaxIts", linear.divfree_max_it},
                {"EstimatorTol", linear.estimator_tol},
                {"EstimatorMaxIts", linear.estimator_max_it},
                {"EstimatorMG", linear.estimator_mg},
                {"GSOrthogonalization", ToString(linear.gs_orthog)}});

  // An explicit "ComplexCoarseSolve": true is disabled for the linear solver types which
  // do not support it (see IoData::CheckConfiguration): write the value which is used.
  j_linear["ComplexCoarseSolve"] = linear.complex_coarse_solve;
}

void ConcretizeEigenmode(const config::EigenSolverData &eigenmode, json &j_eigen)
{
  ApplyEntries(j_eigen, {{"Target", eigenmode.target},
                         {"Tol", eigenmode.tol},
                         {"MaxIts", eigenmode.max_it},
                         {"MaxSize", eigenmode.max_size},
                         {"N", eigenmode.n},
                         {"Save", eigenmode.n_post},
                         {"Type", ToString(eigenmode.type)},
                         {"PEPLinear", eigenmode.pep_linear},
                         {"Scaling", eigenmode.scale},
                         {"StartVector", eigenmode.init_v0},
                         {"StartVectorConstant", eigenmode.init_v0_const},
                         {"MinQ", eigenmode.min_q},
                         {"MassOrthogonal", eigenmode.mass_orthog},
                         {"NonlinearType", ToString(eigenmode.nonlinear_type)},
                         {"RefineNonlinear", eigenmode.refine_nonlinear},
                         {"LinearTol", eigenmode.linear_tol},
                         {"TargetUpper", eigenmode.target_upper},
                         {"PreconditionerLag", eigenmode.preconditioner_lag},
                         {"PreconditionerLagTol", eigenmode.preconditioner_lag_tol},
                         {"MaxRestart", eigenmode.max_restart},
                         {"NonlinearMaxIts", eigenmode.nonlinear_max_it}});
}

void ConcretizeTransient(const config::TransientSolverData &transient, json &j_transient)
{
  ApplyEntries(j_transient, {{"Type", ToString(transient.type)},
                             {"Excitation", ToString(transient.excitation)},
                             {"ExcitationFreq", transient.pulse_f},
                             {"ExcitationWidth", transient.pulse_tau},
                             {"MaxTime", transient.max_t},
                             {"TimeStep", transient.delta_t},
                             {"SaveStep", transient.delta_post}});
  // Order and RelTol/AbsTol are only meaningful for the adaptive CVODE/ARKODE schemes.
  // GeneralizedAlpha and RungeKutta warn at parse time if these keys are present, so we
  // must only emit them for schemes that actually consume them.
  const bool adaptive = (transient.type == TimeSteppingScheme::CVODE ||
                         transient.type == TimeSteppingScheme::ARKODE);
  if (adaptive)
  {
    ApplyEntries(j_transient, {{"Order", transient.order},
                               {"RelTol", transient.rel_tol},
                               {"AbsTol", transient.abs_tol}});
  }
}

void ConcretizeDriven(const config::DrivenSolverData &driven, json &j_driven)
{
  ApplyEntries(j_driven, {{"Restart", driven.restart},
                          {"AdaptiveTol", driven.adaptive_tol},
                          {"AdaptiveMaxSamples", driven.adaptive_max_size},
                          {"AdaptiveConvergenceMemory", driven.adaptive_memory},
                          {"AdaptiveGSOrthogonalization",
                           ToString(driven.adaptive_solver_gs_orthog_type)},
                          {"AdaptiveCircuitSynthesis", driven.adaptive_circuit_synthesis},
                          {"AdaptiveCircuitSynthesisDomainOrthogonalization",
                           ToString(driven.adaptive_circuit_synthesis_domain_orthog)}});
  // The screening frequencies of the anchor solves which are used, also for a configured 0
  // (one tenth of the lowest sweep frequency), with circuit synthesis.
  if (driven.adaptive_circuit_synthesis)
  {
    const auto &anchor_freq = driven.adaptive_circuit_synthesis_anchor_freq;
    j_driven["AdaptiveCircuitSynthesisAnchorFreq"] =
        (anchor_freq.size() == 1) ? json(anchor_freq.front()) : json(anchor_freq);
  }
}

const char *CorrectionModeName(
    config::ElectrostaticSolverData::ResponseCorrectionData::CorrectionMode mode)
{
  using CorrectionMode =
      config::ElectrostaticSolverData::ResponseCorrectionData::CorrectionMode;
  switch (mode)
  {
    case CorrectionMode::POSTPROCESS_ONLY:
      return "PostprocessOnly";
    case CorrectionMode::SELF_CONSISTENT:
      return "SelfConsistent";
    case CorrectionMode::BOTH:
      return "Both";
  }
  return "Both";
}

const char *TraceCouplingName(
    config::ElectrostaticSolverData::ResponseCorrectionData::TraceCoupling coupling)
{
  using TraceCoupling =
      config::ElectrostaticSolverData::ResponseCorrectionData::TraceCoupling;
  return coupling == TraceCoupling::SURFACE_MORTAR ? "SurfaceMortar" : "Collocated";
}

const char *TranslationalDomainCorrectionName(
    config::ElectrostaticSolverData::ResponseCorrectionData::TranslationalDomainCorrection
        mode)
{
  using DomainCorrection = config::ElectrostaticSolverData::ResponseCorrectionData::
      TranslationalDomainCorrection;
  switch (mode)
  {
    case DomainCorrection::DISABLED:
      return "Disabled";
    case DomainCorrection::FIXED_TRACE:
      return "FixedTrace";
    case DomainCorrection::FIXED_FLUX:
      return "FixedFlux";
  }
  return "FixedTrace";
}

void ConcretizeElectrostatic(const config::ElectrostaticSolverData &electrostatic,
                             json &j_electrostatic)
{
  Concretize(j_electrostatic, "Save", electrostatic.n_post);
  Concretize(j_electrostatic, "ResponseMatrix", electrostatic.response_matrix);
  Concretize(j_electrostatic, "AggregateResponseMatrix",
             electrostatic.aggregate_response_matrix);
  // Solver.Electrostatic.BlockSolveSize is echoed as given: a run without the key keeps its
  // resolved configuration byte for byte.
  // Solver.Electrostatic.ResponseArchive is echoed as given: an absent key leaves its alias
  // variable in charge, so no default is filled in (the settings that ran are printed by
  // the solver).
  if (electrostatic.response_correction)
  {
    const auto &response = *electrostatic.response_correction;
    if (j_electrostatic.contains("ResponseCorrection"))
    {
      auto &j_response = j_electrostatic["ResponseCorrection"];
      Concretize(j_response, "Developer", response.developer);
      Concretize(j_response, "CorrectionMode",
                 CorrectionModeName(response.correction_mode));
      return;
    }

    auto &j_response = j_electrostatic["ResponseCorrection"] = json::object();
    j_response["Developer"] = response.developer;
    j_response["CorrectionMode"] = CorrectionModeName(response.correction_mode);
    j_response["SolveTol"] = response.solve_tol;
    j_response["TranslationalDomainCorrection"] =
        TranslationalDomainCorrectionName(response.translational_domain_correction);
    j_response["TraceCoupling"] = TraceCouplingName(response.trace_coupling);
    j_response["MortarOversampling"] = response.mortar_oversampling;
    j_response["PatchEnergy"] = response.patch_energy;
    if (response.IsAutomatic())
    {
      j_response["Library"] = response.library;
      if (!response.target_interfaces.empty())
      {
        j_response["TargetInterfaces"] = response.target_interfaces;
      }
      j_response["UnmatchedPolicy"] =
          response.unmatched_policy == config::ElectrostaticSolverData::
                                           ResponseCorrectionData::UnmatchedPolicy::ERROR
              ? "Error"
              : "Warn";
      if (response.geometry_failure_policy)
      {
        // Echoed only when set (the resolved configs of record stay bitwise).
        j_response["GeometryFailurePolicy"] =
            *response.geometry_failure_policy ==
                    config::ElectrostaticSolverData::ResponseCorrectionData::
                        GeometryFailurePolicy::FAIL_CLOSED
                ? "FailClosed"
                : "RecordRaw";
      }
      j_response["PatchConstruction"] =
          response.patch_construction ==
                  config::ElectrostaticSolverData::ResponseCorrectionData::
                      PatchConstruction::LEGACY
              ? "Legacy"
              : "Features";
      return;
    }

    const bool legacy =
        response.models.size() == 1 && response.models.front().idx == 1 &&
        response.models.front().fabricated_surface_matrix.empty() &&
        response.models.front().thin_surface_matrix.empty() &&
        response.models.front().interfaces.empty() &&
        std::all_of(response.patches.begin(), response.patches.end(),
                    [](const auto &patch)
                    {
                      return patch.model == 1 &&
                             patch.conductor_references ==
                                 std::vector<std::array<double, 3>>{{0.0, 0.0, 0.0}};
                    });
    if (legacy)
    {
      const auto &model = response.models.front();
      ApplyEntries(j_response, {{"FabricatedMatrix", model.fabricated_matrix},
                                {"ThinMatrix", model.thin_matrix},
                                {"BasisPoints", model.basis_points}});
      j_response["Edges"] = json::array();
      for (const auto &patch : response.patches)
      {
        j_response["Edges"].push_back(
            {{"Origin", patch.origin}, {"AxisU", patch.axis_u}, {"AxisV", patch.axis_v}});
      }
      return;
    }

    j_response["Models"] = json::array();
    for (const auto &model : response.models)
    {
      json j_model = {{"Index", model.idx},
                      {"FabricatedMatrix", model.fabricated_matrix},
                      {"ThinMatrix", model.thin_matrix},
                      {"BasisPoints", model.basis_points}};
      if (!model.fabricated_surface_matrix.empty())
      {
        j_model["FabricatedSurfaceMatrix"] = model.fabricated_surface_matrix;
        j_model["ThinSurfaceMatrix"] = model.thin_surface_matrix;
      }
      if (!model.interfaces.empty())
      {
        j_model["Interfaces"] = json::array();
        for (const auto &interface : model.interfaces)
        {
          j_model["Interfaces"].push_back(
              {{"Target", interface.target}, {"Coupon", interface.coupon}});
        }
      }
      if (!model.blend.empty())
      {
        // A curvature-family runtime model is its blend (weight x source matrices, the
        // anchor's basis); the paths above alone would read as the straight anchor.
        j_model["Name"] = model.name;
        j_model["Blend"] = json::array();
        for (const auto &source : model.blend)
        {
          j_model["Blend"].push_back(
              {{"Weight", source.weight},
               {"FabricatedMatrix", source.fabricated_matrix},
               {"ThinMatrix", source.thin_matrix},
               {"FabricatedSurfaceMatrix", source.fabricated_surface_matrix},
               {"ThinSurfaceMatrix", source.thin_surface_matrix}});
        }
      }
      j_response["Models"].push_back(std::move(j_model));
    }
    j_response["Patches"] = json::array();
    for (const auto &patch : response.patches)
    {
      j_response["Patches"].push_back({{"Model", patch.model},
                                       {"Origin", patch.origin},
                                       {"AxisU", patch.axis_u},
                                       {"AxisV", patch.axis_v},
                                       {"Reference", patch.conductor_references.front()}});
    }
  }
}

void ConcretizeMagnetostatic(const config::MagnetostaticSolverData &magnetostatic,
                             json &j_magnetostatic)
{
  ApplyEntries(j_magnetostatic,
               {{"Save", magnetostatic.n_post},
                {"InactivePorts", ToString(magnetostatic.inactive_port_mode)}});
}

void ConcretizeBoundaryMode(const config::BoundaryModeSolverData &bm, json &j_bm)
{
  ApplyEntries(j_bm, {{"Freq", bm.freq},
                      {"N", bm.n},
                      {"Save", bm.n_post},
                      {"Tol", bm.tol},
                      {"MaxSize", bm.max_size},
                      {"Type", ToString(bm.type)}});
  if (bm.target > 0.0)
  {
    Concretize(j_bm, "Target", bm.target);
  }
}

void ConcretizeModel(const config::ModelData &model, json &j_model)
{
  // Note: Lc is deliberately NOT emitted. It defaults to a sentinel (-1) that
  // NondimensionalizeInputs() resolves from the mesh bounding box at runtime, after
  // ConcretizeDefaults has already produced the sidecar. Emitting the sentinel would
  // fail schema validation (Lc > 0); emitting a concrete value is impossible here
  // because the mesh has not been loaded yet. If the user wrote Lc explicitly, the
  // original key already survives untouched.
  ApplyEntries(j_model, {{"L0", model.L0},
                         {"Axisymmetric", model.axisymmetric},
                         {"RemoveCurvature", model.remove_curvature},
                         {"MakeSimplex", model.make_simplex},
                         {"MakeHexahedral", model.make_hex},
                         {"ReorderElements", model.reorder_elements},
                         {"CleanUnusedElements", model.clean_unused_elements},
                         {"RefineCrackElements", model.refine_crack_elements},
                         {"CrackDisplacementFactor", model.crack_displ_factor},
                         {"AddInterfaceBoundaryElements", model.add_bdr_elements},
                         {"ExportPrerefinedMesh", model.export_prerefined_mesh},
                         {"ReorientTetMesh", model.reorient_tet_mesh}});
  if (model.crack_bdr_elements.has_value())
  {
    // Deprecated: only emitted when specified (unset selects the default cracking).
    Concretize(j_model, "CrackInternalBoundaryElements", *model.crack_bdr_elements);
  }
  if (!model.partitioning.empty())
  {
    Concretize(j_model, "Partitioning", model.partitioning);
  }
  if (!j_model.contains("Refinement"))
  {
    j_model["Refinement"] = json::object();
  }
  const auto &ref = model.refinement;
  ApplyEntries(j_model["Refinement"],
               {{"Tol", ref.tol},
                {"MaxIts", ref.max_it},
                {"MaxSize", ref.max_size},
                {"MaxSizePredicted", ref.max_size_predicted},
                {"Nonconformal", ref.nonconformal},
                {"MaxNCLevels", ref.max_nc_levels},
                {"UpdateFraction", ref.update_fraction},
                {"MinElementSize", ref.min_element_size},
                {"MaximumImbalance", ref.maximum_imbalance},
                {"SaveAdaptIterations", ref.save_adapt_iterations},
                {"SaveAdaptMesh", ref.save_adapt_mesh},
                {"UniformLevels", ref.uniform_ref_levels},
                {"SerialUniformLevels", ref.ser_uniform_ref_levels}});
}

void ConcretizePML(const config::PMLData &pml, json &j_pml)
{
  // The σ_max computed per face from the mesh (negative entries) is recorded as "Auto"
  // (from the element size) or null (from the reflection target, which is only recorded if
  // used) when it applies to all axes.
  const bool computed_sigma_max =
      std::ranges::all_of(pml.sigma_max, [](double s) { return s < 0.0; });
  if (pml.IsExtruded())
  {
    // config["Boundaries"]["PML"], with scalar parameters for the direction of the rays.
    ApplyEntries(j_pml, {{"Layers", pml.extrusion.layers},
                         {"Order", pml.order},
                         {"SigmaMax", !computed_sigma_max ? json(pml.sigma_max[0])
                                      : pml.sigma_auto    ? json("Auto")
                                                          : json(nullptr)},
                         {"KappaMax", pml.kappa_max[0]},
                         {"AlphaMax", pml.alpha_max[0]},
                         {"FrequencyDependent", pml.frequency_dependent}});
    // The core in the form it was given (a point or the corners of a box), or the default.
    const auto &center = pml.extrusion.center;
    if (pml.extrusion.has_center)
    {
      j_pml["Center"] = (center[0] == center[1]) ? json(center[0]) : json(center);
    }
  }
  else
  {
    ApplyEntries(j_pml, {{"Order", pml.order},
                         {"SigmaMax", !computed_sigma_max ? json(pml.sigma_max)
                                      : pml.sigma_auto    ? json("Auto")
                                                          : json(nullptr)},
                         {"KappaMax", pml.kappa_max},
                         {"AlphaMax", pml.alpha_max},
                         {"FrequencyDependent", pml.frequency_dependent},
                         {"AllowRefinement", pml.allow_refinement}});
  }
  if (!pml.sigma_auto)
  {
    Concretize(j_pml, "ReflectionTarget", pml.reflection_target);
  }
  if (!pml.frequency_dependent)
  {
    Concretize(j_pml, "ReferenceFrequency", pml.reference_frequency);
  }
}

void ConcretizeDomains(const config::DomainData &domains, json &j_domains)
{
  // Materials: positional match to the C++ vector. Emit the per-property baseline only
  // when the user omitted the key (Concretize skips already-present keys), so the C++
  // struct here always holds the default — which is isotropic, with s[0]==s[1]==s[2]
  // and v = identity. Anisotropic data the user wrote in the JSON is never overwritten.
  if (j_domains.contains("Materials"))
  {
    auto &j_mats = j_domains["Materials"];
    const std::size_t n = std::min(j_mats.size(), domains.materials.size());
    for (std::size_t i = 0; i < n; ++i)
    {
      const auto &m = domains.materials[i];
      ApplyEntries(j_mats[i], {{"Permeability", m.mu_r.s[0]},
                               {"Permittivity", m.epsilon_r.s[0]},
                               {"LossTan", m.tandelta.s[0]},
                               {"Conductivity", m.sigma.s[0]},
                               {"LondonDepth", m.lambda_L}});
    }
  }
  // PML blocks: positional match to the C++ vector.
  if (j_domains.contains("PML") && j_domains["PML"].is_array())
  {
    auto &j_pml = j_domains["PML"];
    const std::size_t n = std::min(j_pml.size(), domains.pml.size());
    for (std::size_t i = 0; i < n; ++i)
    {
      ConcretizePML(domains.pml[i], j_pml[i]);
    }
  }
}

void ConcretizeBoundaries(const config::BoundaryData &boundaries,
                          const config::DomainData &domains, json &j_boundaries)
{
  // Extruded PML: each entry matches the first block of its index (the configuration is
  // resolved before the extrusion replaces each entry with the blocks of its parts).
  if (j_boundaries.contains("PML") && j_boundaries["PML"].is_array())
  {
    auto &j_pml = j_boundaries["PML"];
    for (std::size_t i = 0; i < j_pml.size(); i++)
    {
      const auto it = std::ranges::find_if(
          domains.pml, [&](const auto &pml)
          { return pml.IsExtruded() && pml.extrusion.entry == static_cast<int>(i); });
      if (it != domains.pml.end())
      {
        ConcretizePML(*it, j_pml[i]);
      }
    }
  }

  // Absorbing (farfield) boundary. Only touch it if the user declared it.
  if (j_boundaries.contains("Absorbing"))
  {
    Concretize(j_boundaries["Absorbing"], "Order", boundaries.farfield.order);
  }

  // Conductivity: JSON array of objects, C++ vector (positional). Match by index.
  if (j_boundaries.contains("Conductivity"))
  {
    auto &j_cond = j_boundaries["Conductivity"];
    const std::size_t n = std::min(j_cond.size(), boundaries.conductivity.size());
    for (std::size_t i = 0; i < n; ++i)
    {
      const auto &c = boundaries.conductivity[i];
      ApplyEntries(j_cond[i], {{"Permeability", c.mu_r},
                               {"Thickness", c.h},
                               {"External", c.external},
                               {"Crack", c.crack}});
    }
  }

  // Impedance: JSON array of objects, C++ vector (positional).
  if (j_boundaries.contains("Impedance"))
  {
    auto &j_imp = j_boundaries["Impedance"];
    const std::size_t n = std::min(j_imp.size(), boundaries.impedance.size());
    for (std::size_t i = 0; i < n; ++i)
    {
      const auto &imp = boundaries.impedance[i];
      ApplyEntries(j_imp[i],
                   {{"Rs", imp.Rs}, {"Ls", imp.Ls}, {"Cs", imp.Cs}, {"Crack", imp.crack}});
    }
  }

  // RationalImpedance: JSON array of objects, C++ vector (positional).
  if (j_boundaries.contains("RationalImpedance"))
  {
    auto &j_rz = j_boundaries["RationalImpedance"];
    const std::size_t n = std::min(j_rz.size(), boundaries.rational_impedance.size());
    for (std::size_t i = 0; i < n; ++i)
    {
      Concretize(j_rz[i], "Crack", boundaries.rational_impedance[i].crack);
    }
  }

  // Superconductor: JSON array of objects, C++ vector (positional); CheckConfiguration
  // appends the films of the flux loops after the declared entries. Of the alternative
  // (PenetrationDepth, Thickness) and KineticInductance forms, only the one given is
  // written: a 0.0 for the other would read as a value.
  if (j_boundaries.contains("Superconductor"))
  {
    auto &j_sc = j_boundaries["Superconductor"];
    const std::size_t n = std::min(j_sc.size(), boundaries.superconductor.size());
    for (std::size_t i = 0; i < n; ++i)
    {
      Concretize(j_sc[i], "TwoSided", boundaries.superconductor[i].two_sided);
    }
  }

  // LumpedPort: JSON array with Index, C++ map keyed by Index.
  if (j_boundaries.contains("LumpedPort"))
  {
    for (auto &j_port : j_boundaries["LumpedPort"])
    {
      auto idx_it = j_port.find("Index");
      if (idx_it == j_port.end())
      {
        continue;
      }
      auto it = boundaries.lumpedport.find(idx_it->get<int>());
      if (it == boundaries.lumpedport.end())
      {
        continue;
      }
      const auto &lp = it->second;
      ApplyEntries(j_port, {{"R", lp.R},
                            {"L", lp.L},
                            {"C", lp.C},
                            {"Rs", lp.Rs},
                            {"Ls", lp.Ls},
                            {"Cs", lp.Cs},
                            {"Excitation", lp.excitation},
                            {"Active", lp.active},
                            {"IncludeInSynthesis", lp.include_in_synthesis},
                            {"SynthesisAnchor", lp.synthesis_anchor}});

      // The excitation weight is only valid, and so only emitted, for excited ports; the
      // parser rejects these keys on a port without an excitation.
      if (lp.excitation != 0)
      {
        ApplyEntries(j_port, {{"ExcitationAmplitude", lp.excitation_amplitude},
                              {"ExcitationPhase", lp.excitation_phase}});
      }
    }
  }

  // FluxLoop: JSON array with Index, C++ map keyed by Index.
  if (j_boundaries.contains("FluxLoop"))
  {
    for (auto &j_loop : j_boundaries["FluxLoop"])
    {
      auto idx_it = j_loop.find("Index");
      if (idx_it == j_loop.end())
      {
        continue;
      }
      auto it = boundaries.fluxloop.find(idx_it->get<int>());
      if (it == boundaries.fluxloop.end())
      {
        continue;
      }
      ApplyEntries(j_loop, {{"Excitation", it->second.excitation},
                            {"PecPenetrationDepth", it->second.pec_lperp}});
    }
  }

  // WavePort: JSON array with Index, C++ map keyed by Index.
  if (j_boundaries.contains("WavePort"))
  {
    for (auto &j_port : j_boundaries["WavePort"])
    {
      auto idx_it = j_port.find("Index");
      if (idx_it == j_port.end())
      {
        continue;
      }
      auto it = boundaries.waveport.find(idx_it->get<int>());
      if (it == boundaries.waveport.end())
      {
        continue;
      }
      const auto &wp = it->second;
      ApplyEntries(j_port, {{"Mode", wp.mode_idx},
                            {"Offset", wp.d_offset},
                            {"SolverType", ToString(wp.eigen_solver)},
                            {"Excitation", wp.excitation},
                            {"Active", wp.active},
                            {"IncludeInSynthesis", wp.include_in_synthesis},
                            {"MaxIts", wp.ksp_max_its},
                            {"KSPTol", wp.ksp_tol},
                            {"EigenTol", wp.eig_tol},
                            {"MaxSize", wp.max_size},
                            {"Verbose", wp.verbose}});

      // A wave port without its own "ComplexCoarseSolve" keeps the inherited true when
      // it is disabled for the linear solver (see IoData::CheckConfiguration): write the
      // value which is used.
      if (wp.complex_coarse_solve)
      {
        j_port["ComplexCoarseSolve"] = *wp.complex_coarse_solve;
      }
    }
  }

  // FloquetPort: JSON array with Index, C++ map keyed by Index.
  if (j_boundaries.contains("FloquetPort"))
  {
    for (auto &j_port : j_boundaries["FloquetPort"])
    {
      auto idx_it = j_port.find("Index");
      if (idx_it == j_port.end())
      {
        continue;
      }
      auto it = boundaries.floquetport.find(idx_it->get<int>());
      if (it == boundaries.floquetport.end())
      {
        continue;
      }
      const auto &fp = it->second;
      ApplyEntries(j_port, {{"Excitation", fp.excitation},
                            {"IncidentPolarization", fp.inc_polarization}});
      if (fp.max_order >= 0)
      {
        Concretize(j_port, "MaxOrder", fp.max_order);
      }
    }
  }

  // Periodic: single object with a Floquet wave vector.
  if (j_boundaries.contains("Periodic"))
  {
    Concretize(
        j_boundaries["Periodic"], "FloquetWaveVector",
        json::array({boundaries.periodic.wave_vector[0], boundaries.periodic.wave_vector[1],
                     boundaries.periodic.wave_vector[2]}));
    Concretize(j_boundaries["Periodic"], "FloquetReferenceFrequency",
               boundaries.periodic.floquet_reference_freq);
  }

  // Postprocessing: per-index maps for flux/dielectric/impedance/voltage.
  if (j_boundaries.contains("Postprocessing"))
  {
    auto &j_pp = j_boundaries["Postprocessing"];
    const auto &pp = boundaries.postpro;

    auto ApplyIndexed = [&](const char *key, auto &&per_entry)
    {
      auto sect_it = j_pp.find(key);
      if (sect_it == j_pp.end())
      {
        return;
      }
      for (auto &j_entry : *sect_it)
      {
        auto idx_it = j_entry.find("Index");
        if (idx_it == j_entry.end())
        {
          continue;
        }
        per_entry(idx_it->get<int>(), j_entry);
      }
    };

    ApplyIndexed("SurfaceFlux",
                 [&](int idx, json &j_entry)
                 {
                   auto it = pp.flux.find(idx);
                   if (it != pp.flux.end())
                   {
                     ApplyEntries(j_entry, {{"Type", ToString(it->second.type)},
                                            {"TwoSided", it->second.two_sided}});
                   }
                 });

    ApplyIndexed(
        "Dielectric",
        [&](int idx, json &j_entry)
        {
          auto it = pp.dielectric.find(idx);
          if (it != pp.dielectric.end())
          {
            ApplyEntries(j_entry, {{"Type", ToString(it->second.type)},
                                   {"LossTan", it->second.tandelta}});
            Concretize(j_entry, "FluxRecovery", it->second.flux_recovery);
            if (!it->second.ownership_data_file.empty())
            {
              Concretize(j_entry, "OwnershipQuadratureOrder",
                         it->second.ownership_quadrature_order);
            }
            if (!it->second.edge_distances.empty())
            {
              Concretize(j_entry, "AutomaticEdges", it->second.automatic_edges);
              Concretize(j_entry, "EdgeDistanceSmoothing",
                         it->second.edge_distance_smoothing);
              Concretize(j_entry, "LocalizeEdgeEnergy", it->second.localize_edge_energy);
              Concretize(j_entry, "SaveLocalEdgeEnergy", it->second.save_local_edge_energy);
            }
            if (it->second.edge_refinement)
            {
              auto &j_refinement = j_entry["EdgeRefinement"];
              ApplyEntries(
                  j_refinement,
                  {{"OuterRadiusFactor", it->second.edge_refinement->outer_radius_factor},
                   {"CoreIndicatorWeight",
                    it->second.edge_refinement->core_indicator_weight}});
            }
            if (it->second.region && j_entry.contains("Region"))
            {
              Concretize(j_entry["Region"], "Normal", it->second.region->normal);
            }
          }
        });
  }
}

}  // namespace

json IoData::ConcretizeDefaults(const IoData &iodata, json config)
{
  if (!config.contains("Problem"))
  {
    config["Problem"] = json::object();
  }
  ConcretizeProblem(iodata.problem, config["Problem"]);

  if (!config.contains("Model"))
  {
    config["Model"] = json::object();
  }
  ConcretizeModel(iodata.model, config["Model"]);

  if (!config.contains("Solver"))
  {
    config["Solver"] = json::object();
  }
  auto &j_solver = config["Solver"];

  ApplyEntries(j_solver, {{"Order", iodata.solver.order},
                          {"PartialAssemblyOrder", iodata.solver.pa_order_threshold},
                          {"QuadratureOrderJacobian", iodata.solver.q_order_jac},
                          {"QuadratureOrderExtra", iodata.solver.q_order_extra},
                          {"Device", ToString(iodata.solver.device)}});
  if (!iodata.solver.ceed_backend.empty())
  {
    Concretize(j_solver, "Backend", iodata.solver.ceed_backend);
  }
  if (iodata.solver.surface_response_correction)
  {
    const auto &response = *iodata.solver.surface_response_correction;
    const bool existing = j_solver.contains("SurfaceResponseCorrection");
    auto &j_response = existing ? j_solver["SurfaceResponseCorrection"]
                                : (j_solver["SurfaceResponseCorrection"] = json::object());
    Concretize(j_response, "Developer", response.developer);
    Concretize(j_response, "CorrectionMode", CorrectionModeName(response.correction_mode));
    if (!existing)
    {
      j_response["Library"] = response.library;
      j_response["SolveTol"] = response.solve_tol;
      if (!response.target_interfaces.empty())
      {
        j_response["TargetInterfaces"] = response.target_interfaces;
      }
      j_response["UnmatchedPolicy"] =
          response.unmatched_policy == config::ElectrostaticSolverData::
                                           ResponseCorrectionData::UnmatchedPolicy::ERROR
              ? "Error"
              : "Warn";
      if (response.geometry_failure_policy)
      {
        // Echoed only when set (the resolved configs of record stay bitwise).
        j_response["GeometryFailurePolicy"] =
            *response.geometry_failure_policy ==
                    config::ElectrostaticSolverData::ResponseCorrectionData::
                        GeometryFailurePolicy::FAIL_CLOSED
                ? "FailClosed"
                : "RecordRaw";
      }
      j_response["PatchConstruction"] =
          response.patch_construction ==
                  config::ElectrostaticSolverData::ResponseCorrectionData::
                      PatchConstruction::LEGACY
              ? "Legacy"
              : "Features";
    }
  }

  if (!j_solver.contains("Linear"))
  {
    j_solver["Linear"] = json::object();
  }
  ConcretizeLinear(iodata.solver.linear, j_solver["Linear"]);

  switch (iodata.problem.type)
  {
    case ProblemType::EIGENMODE:
      if (!j_solver.contains("Eigenmode"))
      {
        j_solver["Eigenmode"] = json::object();
      }
      ConcretizeEigenmode(iodata.solver.eigenmode, j_solver["Eigenmode"]);
      break;
    case ProblemType::TRANSIENT:
      if (!j_solver.contains("Transient"))
      {
        j_solver["Transient"] = json::object();
      }
      ConcretizeTransient(iodata.solver.transient, j_solver["Transient"]);
      break;
    case ProblemType::DRIVEN:
      if (!j_solver.contains("Driven"))
      {
        j_solver["Driven"] = json::object();
      }
      ConcretizeDriven(iodata.solver.driven, j_solver["Driven"]);
      break;
    case ProblemType::ELECTROSTATIC:
      if (!j_solver.contains("Electrostatic"))
      {
        j_solver["Electrostatic"] = json::object();
      }
      ConcretizeElectrostatic(iodata.solver.electrostatic, j_solver["Electrostatic"]);
      break;
    case ProblemType::MAGNETOSTATIC:
      if (!j_solver.contains("Magnetostatic"))
      {
        j_solver["Magnetostatic"] = json::object();
      }
      ConcretizeMagnetostatic(iodata.solver.magnetostatic, j_solver["Magnetostatic"]);
      break;
    case ProblemType::BOUNDARYMODE:
      if (!j_solver.contains("BoundaryMode"))
      {
        j_solver["BoundaryMode"] = json::object();
      }
      ConcretizeBoundaryMode(iodata.solver.boundary_mode, j_solver["BoundaryMode"]);
      break;
  }

  if (config.contains("Domains"))
  {
    ConcretizeDomains(iodata.domains, config["Domains"]);
  }

  if (config.contains("Boundaries"))
  {
    ConcretizeBoundaries(iodata.boundaries, iodata.domains, config["Boundaries"]);
  }

  return config;
}

void IoData::WriteResolvedConfig(const json &raw_config,
                                 const std::string &input_config_path) const
{
  std::filesystem::path post_dir(problem.output);
  // Name the resolved config after the input file with a "_resolved" suffix so it never
  // collides with the user's input (even when "Output" is the input's own directory).
  const std::filesystem::path input_path(input_config_path);
  const std::filesystem::path path =
      post_dir / (input_path.stem().string() + "_resolved.json");
  const std::string resolved = ConcretizeDefaults(*this, raw_config).dump(2);
  WriteOutputFile(path, [&](std::ostream &fo) { fo << resolved << '\n'; });
}

}  // namespace palace
