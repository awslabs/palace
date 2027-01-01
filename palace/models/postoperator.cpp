// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "postoperator.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <compare>
#include <complex>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <tuple>
#include <vector>
#include "drivers/boundarymodesolver.hpp"
#include "fem/bilinearform.hpp"
#include "fem/coefficient.hpp"
#include "fem/errorindicator.hpp"
#include "fem/face_sampling_plan.hpp"
#include "fem/integrator.hpp"
#include "fem/interpolator.hpp"
#include "linalg/errorestimator.hpp"
#include "linalg/operator.hpp"
#include "linalg/orthog.hpp"
#include "linalg/rap.hpp"
#include "models/curlcurloperator.hpp"
#include "models/floquetportoperator.hpp"
#include "models/laplaceoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/romoperator.hpp"
#include "models/spaceoperator.hpp"
#include "models/surfacecurrentoperator.hpp"
#include "models/surfaceparticipationtable.hpp"
#include "models/surfaceresponselibrarycheck.hpp"
#include "models/waveportoperator.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/enum_string.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/metadatafile.hpp"
#include "utils/outputdir.hpp"
#include "utils/tablecsv.hpp"
#include "utils/timer.hpp"

#include <mfem/config/config.hpp>

namespace palace
{

using namespace std::complex_literals;

namespace
{

constexpr double minimum_eigenmode_response_overlap = 0.8;

// The RT elements of a space (the same finite elements, so the same basis and Piola map)
// with every DOF interior to its element: the space of a field which is discontinuous
// across every face, in the elements' native basis (no DOF transformation). It holds the
// restriction to each element of a field of the flux space broken across the interior
// sheet faces (P3-14, SD-3202), so that the coefficients that read D per element see the
// version of the element's own side.
class DiscontinuousRTFECollection : public mfem::FiniteElementCollection
{
  const mfem::FiniteElementCollection &rt_fec;
  const int dim;
  std::string name;

public:
  DiscontinuousRTFECollection(const mfem::FiniteElementCollection &rt_fec, int dim)
    : mfem::FiniteElementCollection(rt_fec.GetOrder()), rt_fec(rt_fec), dim(dim),
      name(std::string("Discontinuous_") + rt_fec.Name())
  {
  }

  const mfem::FiniteElement *
  FiniteElementForGeometry(mfem::Geometry::Type geom) const override
  {
    return (mfem::Geometry::Dimension[geom] == dim) ? rt_fec.FiniteElementForGeometry(geom)
                                                    : nullptr;
  }

  int DofForGeometry(mfem::Geometry::Type geom) const override
  {
    const auto *fe = FiniteElementForGeometry(geom);
    return fe ? fe->GetDof() : 0;
  }

  const int *DofOrderForOrientation(mfem::Geometry::Type, int) const override
  {
    return nullptr;
  }

  const char *Name() const override { return name.c_str(); }

  int GetContType() const override { return DISCONTINUOUS; }
};

bool IsSupportedDomainOutputDimension(const mfem::ParMesh &mesh)
{
  return (mesh.Dimension() == 2 && mesh.SpaceDimension() == 2) ||
         (mesh.Dimension() == 3 && mesh.SpaceDimension() == 3);
}

bool IsSupportedBoundaryOutputDimension(const mfem::ParMesh &mesh)
{
  return IsSupportedDomainOutputDimension(mesh);
}

bool UseCeedDomainParaviewPointFields(const mfem::ParMesh &mesh)
{
  return IsSupportedDomainOutputDimension(mesh);
}

bool UseCeedBoundaryParaviewPointFields(const mfem::ParMesh &mesh)
{
  return IsSupportedBoundaryOutputDimension(mesh);
}

void RequireCeedPointFieldEvaluator(const PointFieldEvaluator *eval,
                                    const std::string &what)
{
  MFEM_VERIFY(eval && eval->IsValid(), "libCEED postprocessing was expected for " + what +
                                           ", but PointFieldEvaluator could not assemble!");
}

std::string OutputFolderName(const ProblemType solver_t)
{
  switch (solver_t)
  {
    case ProblemType::DRIVEN:
      return "driven";
    case ProblemType::EIGENMODE:
      return "eigenmode";
    case ProblemType::ELECTROSTATIC:
      return "electrostatic";
    case ProblemType::MAGNETOSTATIC:
      return "magnetostatic";
    case ProblemType::TRANSIENT:
      return "transient";
    case ProblemType::BOUNDARYMODE:
      return "boundarymode";
    default:
      return "unknown";
  }
}

void ScaleSurfaceResponseGridFunctions(double L, int dim, GridFunction *E, GridFunction *D)
{
  if (E)
  {
    E->Real() *= L;
    E->Real().FaceNbrData() *= L;
    E->Imag() *= L;
    E->Imag().FaceNbrData() *= L;
  }
  if (D)
  {
    const auto Ld = std::pow(L, dim - 1);
    D->Real() *= Ld;
    D->Real().FaceNbrData() *= Ld;
    D->Imag() *= Ld;
    D->Imag().FaceNbrData() *= Ld;
  }
}

void DimensionalizeSurfaceResponseGridFunctions(Units &units, GridFunction *E,
                                                GridFunction *D)
{
  if (E)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(*E);
  }
  if (D)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_D>(*D);
  }
}

void NondimensionalizeSurfaceResponseGridFunctions(Units &units, GridFunction *E,
                                                   GridFunction *D)
{
  if (E)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_E>(*E);
  }
  if (D)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_D>(*D);
  }
}

// The fraction of a total energy in a part of the domain, zero for a zero total.
double ParticipationRatio(double energy, double total)
{
  return (total != 0.0) ? energy / total : 0.0;
}

// The Maxwell gates of a fixed-trace value (SUPERVISOR-RULINGS R2; lane v1wordscode): the
// numbers the table's flags and summary and the log's Warning name.
ParticipationMaxwellGates
FixedTraceValueGates(const SurfaceResponseOperator::MaxwellResponse &response)
{
  ParticipationMaxwellGates gates;
  gates.evaluated = true;
  gates.kR = response.kR;
  gates.loop_residual = response.response_weighted_loop_residual;
  gates.loop_fraction = response.loop_response_failure_fraction;
  gates.library_distance = response.maximum_library_distance;
  gates.curvature_ratio = response.maximum_curvature_ratio;
  gates.boundary_law_verified = response.boundary_law_verified;
  return gates;
}

}  // namespace

double FixedTraceFrequencyShift(const SurfaceResponseOperator::MaxwellResponse &response,
                                double raw_normalization_energy)
{
  // Decision 1250: not gated by closure_independent_confident (the electric correction's
  // coverage rule applies: printed on partial coverage, the uncovered part kept raw).
  if (!response.has_magnetic || !response.magnetic_confident)
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
  MFEM_VERIFY(raw_normalization_energy > 0.0,
              "The fixed-trace frequency shift requires a positive raw normalization "
              "energy!");
  return (response.magnetic_domain_correction - response.domain_correction) /
         (2.0 * raw_normalization_energy);
}

double FixedTraceShiftCoverage(double within_radius_raw_energy, double kept_raw_energy)
{
  if (!(within_radius_raw_energy > 0.0))
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return 1.0 - kept_raw_energy / within_radius_raw_energy;
}

template <ProblemType solver_t>
PostOperator<solver_t>::PostOperator(
    const config::ProblemData &problem, const config::SolverData &solver,
    const config::DomainData &domains, const config::BoundaryData &boundaries,
    const Units &units_, fem_op_t<solver_t> &fem_op_,
    std::shared_ptr<const SurfacePostGeometry> *surface_post_geometry)
  : fem_op(&fem_op_), units(units_), post_dir(problem.output),
    post_op_csv(problem, solver, boundaries, units_, fem_op_),
    // dom_post_op does not have a default ctor so specialize via immediate lambda.
    dom_post_op(std::move(
        [&domains, &fem_op_]()
        {
          if constexpr (solver_t == ProblemType::ELECTROSTATIC)
          {
            return DomainPostOperator(domains.postpro, fem_op_.GetMaterialOp(),
                                      fem_op_.GetH1Space());
          }
          else if constexpr (solver_t == ProblemType::MAGNETOSTATIC)
          {
            // The space of the solution: broken across two-sided superconductor films.
            return DomainPostOperator(domains.postpro, fem_op_.GetMaterialOp(),
                                      fem_op_.GetSolutionNDSpace());
          }
          else if constexpr (solver_t == ProblemType::BOUNDARYMODE)
          {
            // Mode analysis: in-plane fields on the ND space, out-of-plane E on the H1
            // space and B on the L2 curl space.
            return DomainPostOperator(domains.postpro, fem_op_.GetMaterialOp(),
                                      fem_op_.GetNDSpace(), fem_op_.GetH1Space(),
                                      fem_op_.GetCurlSpace());
          }
          else
          {
            // Share the unit masses B_m of SpaceOperator, rather than assemble them again.
            const auto &mat_op = fem_op_.GetMaterialOp();
            std::vector<const Operator *> unit_mass(
                mat_op.NumFrequencyDependentPermittivityMaterials());
            for (std::size_t m = 0; m < unit_mass.size(); m++)
            {
              unit_mass[m] = fem_op_.GetFrequencyDependentPermittivityLocalMassMatrix(m);
            }
            return DomainPostOperator(domains.postpro, mat_op, fem_op_.GetNDSpace(),
                                      fem_op_.GetCurlSpace(), unit_mass);
          }
        }())),
    surf_post_op(boundaries.postpro, solver_t, fem_op->GetMaterialOp(),
                 fem_op->GetH1Space(), fem_op->GetNDSpace(),
                 boundaries.GetSheetAttributes(), &boundaries, surface_post_geometry,
                 ExclusionEnergyRequested(solver)),
    interp_op(domains.postpro.probe, units_, fem_op->GetNDSpace())
{
  // Define primary grid-functions.
  if constexpr (HasVGridFunction<solver_t>())
  {
    V = std::make_unique<GridFunction>(fem_op->GetH1Space());
  }
  if constexpr (HasAGridFunction<solver_t>())
  {
    A = std::make_unique<GridFunction>(fem_op->GetNDSpace());
  }
  if constexpr (HasEGridFunction<solver_t>())
  {
    E = std::make_unique<GridFunction>(fem_op->GetNDSpace(),
                                       HasComplexGridFunction<solver_t>());
    if (surf_post_op.NeedsFluxRecovery())
    {
      // The drivers recover D with the error estimator, on its flux space: broken across
      // the interior faces of the sheet attributes whenever the mesh has any (SD-403). The
      // same rule on the same RT space and attributes gives the same view here (P3-14,
      // SD-3202; OI-UPSYNC-FLUXRECOVERY-REFUSED-ON-BROKEN-RECOVERY-SPACE of decision 1578
      // lifted): D is then held per side for the energies.
      flux_space =
          BuildBrokenFluxSpace(fem_op->GetRTSpace(), boundaries.GetSheetAttributes());
      D_recovered = MakeRecoveredFluxGridFunction(HasComplexGridFunction<solver_t>());
    }
    if constexpr (solver_t == ProblemType::ELECTROSTATIC)
    {
      if (solver.electrostatic.response_matrix &&
          solver.electrostatic.aggregate_response_matrix)
      {
        VerifyBatchedInterfaceResponse();
      }
    }
  }
  if constexpr (HasBGridFunction<solver_t>())
  {
    B = std::make_unique<GridFunction>(fem_op_.GetCurlSpace(),
                                       HasComplexGridFunction<solver_t>());
  }

  // Mode analysis: create grid functions for out-of-plane E (H1) and in-plane B (ND).
  if constexpr (solver_t == ProblemType::BOUNDARYMODE)
  {
    En = std::make_unique<GridFunction>(fem_op->GetH1Space(), true);
    Bt_inplane = std::make_unique<GridFunction>(fem_op->GetNDSpace(), true);
    zxBt = std::make_unique<GridFunction>(fem_op->GetNDSpace(), true);
    // Not the cached interpolator of the ND space (GetDiscreteInterpolator): with
    // multigrid, it is that of the auxiliary H1 space hierarchy of the Hiptmair smoother
    // (ModeEigenSolver), and asking for it with another H1 space would reset it.
    DiscreteLinearOperator grad(fem_op->GetH1Space(), fem_op->GetNDSpace());
    grad.AddDomainInterpolator<GradientInterpolator>();
    Grad = std::make_unique<ParOperator>(grad.PartialAssemble(), fem_op->GetH1Space(),
                                         fem_op->GetNDSpace(), true);
  }

  // Add wave port boundary mode postprocessing, if available.
  if constexpr (std::is_same_v<fem_op_t<solver_t>, SpaceOperator>)
  {
    // Add scaling factor to output dimensional wave port electric fields: the field of the
    // incident wave of 1 W time-averaged power, sqrt(2) times the unit-overlap mode.
    const double scaling = electromagnetics::UnitPowerAmplitude(true) *
                           units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);
    for (const auto &[idx, data] : fem_op->GetWavePortOp())
    {
      auto ret = port_E0.emplace(idx, WavePortFieldData());
      ret.first->second.E0r = data.GetModeFieldCoefficientReal(scaling);
      ret.first->second.E0i = data.GetModeFieldCoefficientImag(scaling);
    }
  }

  // With plane wave excitations, the fields of all the outputs are the total field, and the
  // scattered field is kept for the far field (and its visualization). The radar cross
  // section also needs the far field in the backscattering direction -k̂ of each plane
  // wave.
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    const auto &plane_wave_op = fem_op->GetPlaneWaveOp();
    if (!plane_wave_op.Empty())
    {
      Es = std::make_unique<GridFunction>(fem_op->GetNDSpace(), true);
      Bs = std::make_unique<GridFunction>(fem_op_.GetCurlSpace(), true);
    }
    if (!plane_wave_op.Empty() && surf_post_op.farfield.attr_list.Size() > 0)
    {
      for (const auto &[idx, src] : plane_wave_op)
      {
        const double theta = std::acos(std::clamp(-src.direction(2), -1.0, 1.0));
        double phi = std::atan2(-src.direction(1), -src.direction(0));
        if (phi < 0.0)
        {
          phi += 2.0 * std::numbers::pi;
        }
        farfield_back.emplace(src.excitation, std::make_pair(theta, phi));
      }
    }
  }

  // Prepare for saving fields
  enable_paraview_output = problem.output_formats.paraview;
  enable_gridfunction_output = problem.output_formats.gridfunction;
  two_sided_bdr_output =
      (problem.output_formats.interior_boundaries == InteriorBoundaryOutput::TWO_SIDED);
  if (solver_t == ProblemType::DRIVEN)
  {
    output_save_indices = solver.driven.save_indices;
  }
  else if (solver_t == ProblemType::EIGENMODE)
  {
    output_n_post = solver.eigenmode.n_post;
  }
  else if (solver_t == ProblemType::ELECTROSTATIC)
  {
    output_n_post = solver.electrostatic.n_post;
  }
  else if (solver_t == ProblemType::MAGNETOSTATIC)
  {
    output_n_post = solver.magnetostatic.n_post;
  }
  else if (solver_t == ProblemType::TRANSIENT)
  {
    output_delta_post = solver.transient.delta_post;
  }
  else if (solver_t == ProblemType::BOUNDARYMODE)
  {
    output_n_post = solver.boundary_mode.n_post;
  }

  // Mode analysis impedance postprocessing setup.
  if constexpr (solver_t == ProblemType::BOUNDARYMODE)
  {
    // Helper to convert coordinate path from config to mfem::Vector list.
    auto ParsePath = [](const std::vector<std::vector<double>> &config_path)
    {
      std::vector<mfem::Vector> path;
      for (const auto &pt : config_path)
      {
        mfem::Vector p(pt.size());
        for (int d = 0; d < static_cast<int>(pt.size()); d++)
        {
          p(d) = pt[d];  // Already nondimensionalized.
        }
        path.push_back(std::move(p));
      }
      return path;
    };

    const auto &pmesh = fem_op->GetNDSpace().GetParMesh();
    int bdr_attr_max = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;

    // Coordinate-path line integrals are split at element boundaries and each piece is
    // integrated with a Gauss rule exact for the field on affine elements, see
    // fem::LineIntegrator.
    const int field_order = fem_op->GetNDSpace().Get().GetMaxElementOrder();

    // A path which misses the mesh would give zero, so reject it as for wave port voltage
    // paths, and warn if only part of it lies on the mesh.
    auto MakeLineIntegrator =
        [&](const std::vector<mfem::Vector> &path, bool closed, const char *name, int idx)
    {
      auto integrator =
          std::make_shared<fem::LineIntegrator>(pmesh, path, closed, field_order);
      const double rel_uncovered =
          integrator->GetUncoveredLength() / integrator->GetPathLength();
      MFEM_VERIFY(rel_uncovered < 1.0 - 1.0e-12, name << " of postprocessing index " << idx
                                                      << " does not intersect the mesh!");
      if (rel_uncovered > 1.0e-9)
      {
        Mpi::Warning(pmesh.GetComm(),
                     "{:.3e}% of the {} of postprocessing index {:d} lies outside the "
                     "mesh and does not contribute!\n",
                     100.0 * rel_uncovered, name, idx);
      }
      return integrator;
    };

    // Impedance postprocessing setup (all configured entries).
    for (const auto &[idx, imp] : boundaries.postpro.impedance)
    {
      auto &cfg = impedance_postpro[idx];
      if (!imp.voltage_attributes.empty())
      {
        cfg.voltage_marker = mesh::AttrToMarker(bdr_attr_max, imp.voltage_attributes);
      }
      if (!imp.current_attributes.empty())
      {
        cfg.current_marker = mesh::AttrToMarker(bdr_attr_max, imp.current_attributes);
        cfg.has_current = true;
      }
      if (imp.voltage_path.size() >= 2)
      {
        cfg.has_voltage_coordinates = true;
        cfg.voltage_path = ParsePath(imp.voltage_path);
        cfg.voltage_integrator =
            MakeLineIntegrator(cfg.voltage_path, false, "Impedance \"VoltagePath\"", idx);
      }
      if (!imp.current_path.empty())
      {
        cfg.has_current_path = true;
        cfg.has_current = true;
        cfg.current_path = ParsePath(imp.current_path);
        cfg.current_integrator =
            MakeLineIntegrator(cfg.current_path, true, "Impedance \"CurrentPath\"", idx);
      }
    }

    // Voltage-only postprocessing setup (all configured entries).
    for (const auto &[idx, vol] : boundaries.postpro.voltage)
    {
      auto &cfg = voltage_postpro[idx];
      if (!vol.voltage_attributes.empty())
      {
        cfg.voltage_marker = mesh::AttrToMarker(bdr_attr_max, vol.voltage_attributes);
      }
      if (vol.voltage_path.size() >= 2)
      {
        cfg.has_coordinates = true;
        cfg.voltage_path = ParsePath(vol.voltage_path);
        cfg.voltage_integrator =
            MakeLineIntegrator(cfg.voltage_path, false, "Voltage \"VoltagePath\"", idx);
      }
    }
  }

  // Remove previous symlink/directory before writing (node-local filesystem aware, so
  // stale artifacts are cleared on every node rather than only where the global root
  // lives). Removing directory only happens when the output folder is dirty.
  auto gridfunction_root = post_dir / "gridfunction";
  RemovePreviousOutput(gridfunction_root, fem_op->GetComm());
  gridfunction_output_dir = (gridfunction_root / OutputFolderName(solver_t)).string();

  // Clear previous ParaView output once per solve. Switching driven excitations only
  // changes subdirectories and must preserve output from earlier excitations. Field
  // evaluators and collections remain lazy so setup is paid only after a solution exists.
  if (ShouldWriteParaviewFields())
  {
    RemovePreviousOutput(post_dir / "paraview", fem_op->GetComm());
  }

  // The electric energies a frequency-dependent material without a stored electric energy
  // would enter are omitted, with the outputs normalized by them. Decided once for the run,
  // the same on every process, for the materials on the mesh only.
  {
    const auto &mat_op = fem_op->GetMaterialOp();
    std::vector<std::size_t> materials;
    for (std::size_t m = 0; m < mat_op.NumFrequencyDependentPermittivityMaterials(); m++)
    {
      if (mat_op.HasFrequencyDependentPermittivityModel(m) &&
          !mat_op.HasStoredElectricEnergy(m))
      {
        materials.push_back(m + 1);
      }
    }
    if (!materials.empty())
    {
      std::vector<int> regions;
      for (const auto &[idx, data] : dom_post_op.M_i)
      {
        if (!dom_post_op.HasStoredDomainElectricFieldEnergy(idx))
        {
          regions.push_back(idx);
        }
      }
      Mpi::Warning(
          fem_op->GetComm(),
          "Frequency-dependent material(s) {} have no stored electric energy (their "
          "PoleResidue terms specify none)!\nOmitted outputs: the total electric "
          "energy E_elec and the electric participations p_elec, the electric energy "
          "density U_e, the "
          "outputs normalized by the electric energy (surface-Q.csv, port-Q.csv, "
          "port-EPR.csv){}. The field solution, S-parameters, port voltages, "
          "currents, and powers, fluxes, eigenvalues and their Q, and magnetic "
          "energies are reported.\n",
          materials,
          regions.empty()
              ? std::string()
              : fmt::format(", and E_elec of the postprocessing domains {}", regions));
    }
  }

  // Initialize CSV files for measurements.
  post_op_csv.InitializeCSVDataCollection(*this);
}

template <ProblemType solver_t>
PostOperator<solver_t>::PostOperator(
    const IoData &iodata, fem_op_t<solver_t> &fem_op_,
    std::shared_ptr<const SurfaceResponseGeometry> *response_geometry,
    std::shared_ptr<const SurfacePostGeometry> *surface_post_geometry,
    std::shared_ptr<const SurfaceResponseGeometry> *impedance_candidate_geometry_)
  : PostOperator(iodata.problem, iodata.solver, iodata.domains, iodata.boundaries,
                 iodata.units, fem_op_, surface_post_geometry)
{
  impedance_candidate_geometry = impedance_candidate_geometry_;
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE ||
                solver_t == ProblemType::BOUNDARYMODE)
  {
    if (iodata.solver.surface_response_correction)
    {
      const auto &response = *iodata.solver.surface_response_correction;
      library_mismatch = &response.library_mismatch;
      surface_response_postprocess_enabled = response.IncludesPostprocessing();
      surface_response_self_consistent_enabled =
          solver_t != ProblemType::BOUNDARYMODE && response.IncludesSelfConsistent();
      surface_response_patch_energy_enabled = response.patch_energy;
      surface_response_uncovered_feature_energy_enabled = response.uncovered_feature_energy;
      // The impedance-metal rule (ImpedanceMetalRule "Record"; decisions 2006 / 2012 /
      // 2024): the operator of record is built exactly as under "Off" (its setup cost
      // measured); the candidate is built after every object of record
      // (SetUpImpedanceRuleCandidate). "Off": nothing here.
      const bool impedance_record = response.impedance_metal_rule ==
                                    config::ElectrostaticSolverData::
                                        ResponseCorrectionData::ImpedanceMetalRule::RECORD;
      double record_setup_seconds = 0.0;
      long record_setup_bytes = 0;
      std::chrono::steady_clock::time_point record_setup_start;
      if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
      {
        if (impedance_record &&
            response.patch_construction ==
                config::ElectrostaticSolverData::ResponseCorrectionData::PatchConstruction::
                    FEATURES &&
            fem_op_.GetNDSpace().GetParMesh().Dimension() == 3)
        {
          impedance_film_rule = std::make_unique<FilmRuleResolution>(
              ResolveImpedanceMetalFilm(iodata.boundaries, response, iodata.units,
                                        iodata.InputsNondimensionalized()));
          record_setup_start = std::chrono::steady_clock::now();
          record_setup_bytes = memory_reporting::GetCurrentMemory();
        }
        surface_response_op =
            std::make_unique<SurfaceResponseOperator>(iodata, fem_op_, response_geometry);
        if (impedance_film_rule)
        {
          record_setup_seconds = std::chrono::duration<double>(
                                     std::chrono::steady_clock::now() - record_setup_start)
                                     .count();
          record_setup_bytes = memory_reporting::GetCurrentMemory() - record_setup_bytes;
        }
      }
      else
      {
        surface_response_op =
            std::make_unique<SurfaceResponseOperator>(iodata, fem_op_, response_geometry);
      }
      // Lane fix-response-memory (decisions 1446 / 1447): the gathered per-patch records of
      // every measurement live on the root only (their consumers are the root's prints).
      surface_response_op->SetPatchRecordResidency(
          SurfaceResponseOperator::PatchRecordResidency::ROOT_ONLY);
      // Round 2a R2 (decision 1475 (1)): the root's Records spilled to the output
      // directory.
      surface_response_op->SpillConductorConsistencyRecords(iodata.problem.output);
      if (surface_response_op->IsRawFallback() || surface_response_op->GetServingRoute())
      {
        // A whole-run geometry fallback (USER decision 1000 (b) / 1001): no model / patch
        // applied; the drivers save the operator's record + banner and the Maxwell outputs
        // are the raw run's (nothing measured or printed for the correction). The same
        // flags for identification v2's held route (MX5b): its driver serves the route.
        surface_response_postprocess_enabled = false;
        surface_response_self_consistent_enabled = false;
        surface_response_patch_energy_enabled = false;
        surface_response_uncovered_feature_energy_enabled = false;
      }
      else
      {
        MFEM_VERIFY(surface_response_op->HasSurfaceResponse(),
                    "Maxwell surface response correction requires fabricated and thin "
                    "surface response matrices in the selected coupon models!");
      }
      for (const auto &portion : surface_response_op->GetUncoveredPortions())
      {
        surface_response_uncovered.push_back(
            {portion.p0, portion.p1, portion.topology, portion.feature});
      }
      for (const auto &portion : surface_response_op->GetDomainBoundaryPortions())
      {
        surface_response_domain_boundary.push_back(
            {portion.p0, portion.p1, portion.topology, portion.feature});
      }
      for (const auto &portion : surface_response_op->GetSpatialClusterPriorityPortions())
      {
        surface_response_spatial_cluster_priority.push_back(
            {portion.p0, portion.p1, portion.topology, portion.feature});
      }
      // Round 2b B1 (decision 1484): moved out of the operator (the same portions in the
      // same order; the operator reads them nowhere after the construction), held once,
      // in the compact exact form (lane L1, ruling 1682).
      surface_response_model_raw = surface_response_op->ReleaseModelRawClaimPortionList();
      // Ruling 1688 (lane L1): the stage-0 Missing LENGTH line (root; log only); none for
      // identification v2's held route (MX5b: the operator has no configuration).
      if (!surface_response_op->IsRawFallback() && !surface_response_op->GetServingRoute())
      {
        const auto [missing, method_gap] = SplitCoverageUncoveredByKeyClass(
            surface_response_uncovered, surface_response_op->GetCoverageKeyRecords());
        const auto targets = surface_response_op->GetTargetInterfaces();
        Mpi::Print(
            "\n{}",
            CoverageStageZeroLine(
                GetInterfaceTypes(), targets,
                surf_post_op.GetInterfacePerimeterLengths(targets, {missing, method_gap}),
                surface_response_op->GetIdentificationFeatureLengths(), iodata.units));
        const auto not_served = surface_response_op->GetConfiguredTargetsNotServed();
        if (!not_served.empty())
        {
          Mpi::Warning("{}",
                       CoverageTargetsNotServedWarning(GetInterfaceTypes(&not_served)));
        }
        // Lane rescensus-product (decision 1817; ruling 1819 F1): the census Types (the
        // coverage interfaces') and the PREFLIGHT line (collective; before the first
        // solve).
        const auto census_interfaces = surface_response_op->GetCoverageInterfaces();
        surface_response_op->ConfigureResolutionTypes(
            GetInterfaceTypes(&census_interfaces));
      }
      surface_response_exclusion_energy_enabled =
          surface_response_op->ExclusionEnergyRequested();
      surface_response_within_r_volume_energy_enabled =
          surface_response_patch_energy_enabled &&
          surface_response_op->WithinRVolumeEnergyRequested();
      if (surface_response_exclusion_energy_enabled)
      {
        for (const auto &portion : surface_response_op->GetExclusionEnergyPortions())
        {
          surface_response_exclusion_energy.push_back(
              {portion.p0, portion.p1, portion.topology, portion.feature});
        }
      }
      // Decision 2192 (review r2184 MAJOR-1): the census table's path is asked on EVERY
      // rank AHEAD of the root's patch table, so that a failure of the root's directory
      // work ends every rank here with the collective message before the root writes into
      // the directory (PatchEnergy only, the census table's own condition).
      fs::path resolution_patches_path;
      if (surface_response_patch_energy_enabled)
      {
        resolution_patches_path = surface_response_op->CollectiveDiagnosticsPath(
            post_dir, "surface-response-resolution-patches.csv");
      }
      if (surface_response_patch_energy_enabled && Mpi::Root(fem_op->GetComm()) &&
          !surface_response_op->GetPatchAssignments().empty())
      {
        // PatchEnergy (decision 922 B): the applied patch table at construction, the
        // electrostatic driver's column form (no solve-time gate rewrites it here).
        TableWithCSVFile patches(
            surface_response_op->DiagnosticsPath(post_dir, "surface-response-patches.csv"));
        patches.table.insert(Column::Integer("model", "model"));
        for (const char *coordinate : {"x", "y", "z"})
        {
          patches.table.insert(fmt::format("origin_{}", coordinate),
                               fmt::format("origin {} (m)", coordinate));
        }
        for (const char *axis : {"u", "v", "w"})
        {
          for (const char *coordinate : {"x", "y", "z"})
          {
            patches.table.insert(fmt::format("axis_{}_{}", axis, coordinate),
                                 fmt::format("axis {} {}", axis, coordinate));
          }
        }
        patches.table.insert("weight", "weight");
        for (const auto &patch : surface_response_op->GetPatchAssignments())
        {
          patches.table["model"] << patch.model;
          for (int d = 0; d < 3; d++)
          {
            patches.table[fmt::format("origin_{}", "xyz"[d])]
                << units.Dimensionalize<Units::ValueType::LENGTH>(patch.origin[d]);
            patches.table[fmt::format("axis_u_{}", "xyz"[d])] << patch.axis_u[d];
            patches.table[fmt::format("axis_v_{}", "xyz"[d])] << patch.axis_v[d];
            patches.table[fmt::format("axis_w_{}", "xyz"[d])] << patch.axis_w[d];
          }
          patches.table["weight"] << patch.weight;
        }
        patches.WriteFullTableTrunc();
      }
      if (surface_response_patch_energy_enabled)
      {
        // Lane rescensus-product (decision 1817): the census's per-patch readings
        // (PatchEnergy only; collective; its path prepared above).
        surface_response_op->WriteResolutionPatchTable(resolution_patches_path.string());
      }
      if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
      {
        if (impedance_record)
        {
          // The impedance-metal rule (RECORD): after every object of record is built.
          SetUpImpedanceRuleCandidate(iodata, fem_op_, record_setup_seconds,
                                      record_setup_bytes);
        }
      }
      else if (impedance_record)
      {
        Mpi::Print(
            "\nImpedance-metal rule (RECORD): two-dimensional boundary-mode runs are "
            "out of stage A: no candidate, no law reading\n");
      }
      if (surface_response_op->GetImpedanceApplyRule())
      {
        // The impedance-metal rule's "Apply" (decision 2206 (a)): the per-feature law
        // service of the operator of record, after every object of record is built.
        WriteImpedanceApplyFeatures();
      }
    }
  }
}

template <ProblemType solver_t>
fs::path PostOperator<solver_t>::ExcitationSubFolder(int ex_idx) const
  requires(solver_t == ProblemType::DRIVEN)
{
  fs::path sub_folder_name = "";
  auto nr_excitations = fem_op->GetPortExcitations().Size();
  if ((nr_excitations > 1) && (ex_idx > 0))
  {
    int spacing = 1 + int(std::log10(nr_excitations));
    sub_folder_name = fmt::format(FMT_STRING("excitation_{:0>{}}"), ex_idx, spacing);
  }
  return sub_folder_name;
}

template <ProblemType solver_t>
void PostOperator<solver_t>::InitializeParaviewDataCollection(int ex_idx)
  requires(solver_t == ProblemType::DRIVEN)
{
  InitializeParaviewDataCollection(ExcitationSubFolder(ex_idx));
}

template <ProblemType solver_t>
void PostOperator<solver_t>::SetupFieldCoefficients()
{
  // We currently don't use the dependent grid functions apart from saving fields, so only
  // initialize if needed.
  if (!ShouldWriteFields())
  {
    return;
  }
  MFEM_VERIFY(!field_coefficients_initialized,
              "Field coefficients should only be initialized once!");
  field_coefficients_initialized = true;

  // Initialize the (interpolatory L2) output spaces for the libCEED-evaluated
  // visualization fields. The order matches the ParaView output sampling lattice
  // (SetLevelsOfDetail below), preserving the existing VTU point layout.
  // TODO: Revisit the output order choice: order p smooths the (degree 2p) energy
  // densities slightly relative to the legacy exact-at-lattice sampling (U_e showed
  // ~2e-3 relative on the CPW example, visualization only). Order 2p reproduces the
  // legacy values exactly on affine elements at ~3.5x the field storage, which may be
  // immaterial next to the solver memory high water mark.
  // All direct VTU point fields and the MFEM mesh writer must use one sampling lattice.
  // This matters in 2D magnetostatics, where A is ND order p while scalar B is L2 order
  // p-1. Use the maximum primary-field order rather than whichever field happens to be
  // initialized first.
  int paraview_refine_order = 0;
  for (const auto *field : {E.get(), B.get(), V.get(), A.get()})
  {
    if (field)
    {
      paraview_refine_order =
          std::max(paraview_refine_order, field->ParFESpace()->GetMaxElementOrder());
    }
  }
  MFEM_VERIFY(paraview_refine_order > 0, "Unable to determine field output order!");
  auto InitializeVizSpaces = [&](mfem::ParFiniteElementSpace &src_fespace)
  {
    if (viz_fec)
    {
      return;
    }
    auto *pmesh = src_fespace.GetParMesh();
    viz_fec =
        std::make_unique<mfem::L2_FECollection>(paraview_refine_order, pmesh->Dimension());
    viz_scalar_fespace =
        std::make_unique<mfem::ParFiniteElementSpace>(pmesh, viz_fec.get());
    viz_vector_fespace = std::make_unique<mfem::ParFiniteElementSpace>(
        pmesh, viz_fec.get(), pmesh->SpaceDimension());
  };
  const auto &output_mesh = fem_op->GetNDSpace().GetParMesh();
  const bool use_ceed_domain_paraview_fields =
      ShouldWriteParaviewFields() && UseCeedDomainParaviewPointFields(output_mesh);
  const bool use_ceed_domain_fields =
      ShouldWriteGridFunctionFields() || use_ceed_domain_paraview_fields;
  const bool use_ceed_boundary_fields =
      ShouldWriteParaviewFields() && UseCeedBoundaryParaviewPointFields(output_mesh);

  // Quadratic field outputs (energy densities, Poynting vectors) are physical time averages
  // for the complex peak phasors of frequency domain solvers and instantaneous values for
  // real-valued fields. The coefficient and libCEED kernels evaluate the raw same-phase
  // sums (1/2 DᴴE, E x H⋆, ...) and the owner applies the time-average weight through their
  // output scaling, consistently across the CPU coefficient, libCEED domain, boundary, and
  // fused boundary bundle paths. Linear field outputs (E, B, D ⋅ n, n x H) are unaffected.
  constexpr double quadratic_weight =
      electromagnetics::TimeAverageWeight(HasComplexGridFunction<solver_t>());

  auto MakeFieldEvaluator = [&](PointFieldEvaluator::Kind kind,
                                mfem::ParFiniteElementSpace *e_fespace,
                                mfem::ParFiniteElementSpace *b_fespace, double scaling,
                                std::unique_ptr<PointFieldEvaluator> &eval,
                                std::unique_ptr<mfem::ParGridFunction> &gf)
  {
    InitializeVizSpaces(e_fespace ? *e_fespace : *b_fespace);
    auto &target = (kind == PointFieldEvaluator::Kind::POYNTING) ? *viz_vector_fespace
                                                                 : *viz_scalar_fespace;
    eval = std::make_unique<PointFieldEvaluator>(
        kind, fem_op->GetMaterialOp().GetMesh(), fem_op->GetMaterialOp(), e_fespace,
        b_fespace, target, scaling, ShouldWriteGridFunctionFields(),
        use_ceed_domain_paraview_fields);
    if (eval->IsValid())
    {
      if (ShouldWriteGridFunctionFields())
      {
        gf = std::make_unique<mfem::ParGridFunction>(&target);
        gf->UseDevice(true);
      }
    }
    else
    {
      RequireCeedPointFieldEvaluator(eval.get(), "domain field visualization");
    }
  };
  auto MakeBaseDomainFieldEvaluator = [&](PointFieldEvaluator::Kind kind,
                                          mfem::ParFiniteElementSpace &fespace,
                                          std::unique_ptr<PointFieldEvaluator> &eval)
  {
    if (!use_ceed_domain_paraview_fields)
    {
      return;
    }
    InitializeVizSpaces(fespace);
    const bool scalar_b_field = kind == PointFieldEvaluator::Kind::FIELD_B &&
                                fespace.GetParMesh()->Dimension() == 2;
    auto &target = (kind == PointFieldEvaluator::Kind::FIELD_H1 || scalar_b_field)
                       ? *viz_scalar_fespace
                       : *viz_vector_fespace;
    eval = std::make_unique<PointFieldEvaluator>(
        kind, fem_op->GetMaterialOp().GetMesh(), fem_op->GetMaterialOp(),
        (kind == PointFieldEvaluator::Kind::FIELD_E ||
         kind == PointFieldEvaluator::Kind::FIELD_H1)
            ? &fespace
            : nullptr,
        kind == PointFieldEvaluator::Kind::FIELD_B ? &fespace : nullptr, target, 1.0, false,
        true);
    if (!eval->IsValid())
    {
      RequireCeedPointFieldEvaluator(eval.get(), "base domain field visualization");
    }
  };
  auto MakeBdrSamplingPlan = [&]()
  {
    if (bdr_sampling_plan)
    {
      return;
    }
    const auto &mesh = fem_op->GetMaterialOp().GetMesh();
    const auto &pmesh = mesh.Get();
    const int bdr_attr_max = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
    mfem::Array<int> marker(bdr_attr_max);
    marker = 1;
    bdr_sampling_plan = std::make_shared<FaceSamplingPlan>(
        mesh, marker, paraview_refine_order, two_sided_bdr_output);
    bdr_trace_cache =
        std::make_shared<BoundaryPhysicalTraceCache>(mesh, marker, bdr_sampling_plan);
  };
  auto MakeBdrFieldEvaluator = [&](PointFieldEvaluator::Kind kind,
                                   mfem::ParFiniteElementSpace &fespace,
                                   std::unique_ptr<PointFieldEvaluator> &eval)
  {
    const auto &mesh = fem_op->GetMaterialOp().GetMesh();
    const auto &pmesh = mesh.Get();
    const int bdr_attr_max = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
    mfem::Array<int> marker(bdr_attr_max);
    marker = 1;
    MakeBdrSamplingPlan();
    eval = std::make_unique<PointFieldEvaluator>(kind, mesh, marker, fespace,
                                                 paraview_refine_order, bdr_sampling_plan,
                                                 bdr_trace_cache, bdr_derived_bundle);
    if (!eval->IsValid())
    {
      RequireCeedPointFieldEvaluator(eval.get(), "boundary field visualization");
    }
  };
  auto MakeBdrCoeffEvaluator = [&](PointFieldEvaluator::Kind kind,
                                   mfem::ParFiniteElementSpace &fespace, double scaling,
                                   std::unique_ptr<PointFieldEvaluator> &eval)
  {
    const auto &mesh = fem_op->GetMaterialOp().GetMesh();
    const auto &pmesh = mesh.Get();
    const int bdr_attr_max = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
    mfem::Array<int> marker(bdr_attr_max);
    marker = 1;
    MakeBdrSamplingPlan();
    eval = std::make_unique<PointFieldEvaluator>(
        kind, mesh, marker, fespace, fem_op->GetMaterialOp(), paraview_refine_order,
        scaling, bdr_sampling_plan, bdr_trace_cache, bdr_derived_bundle);
    if (!eval->IsValid())
    {
      RequireCeedPointFieldEvaluator(eval.get(), "boundary coefficient visualization");
    }
  };
  auto MakeBdrPoyntingEvaluator =
      [&](mfem::ParFiniteElementSpace &e_fespace, mfem::ParFiniteElementSpace &b_fespace,
          double scaling, std::unique_ptr<PointFieldEvaluator> &eval)
  {
    const auto &mesh = fem_op->GetMaterialOp().GetMesh();
    const auto &pmesh = mesh.Get();
    const int bdr_attr_max = pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
    mfem::Array<int> marker(bdr_attr_max);
    marker = 1;
    MakeBdrSamplingPlan();
    eval = std::make_unique<PointFieldEvaluator>(
        PointFieldEvaluator::Kind::POYNTING, mesh, marker, e_fespace, b_fespace,
        fem_op->GetMaterialOp(), paraview_refine_order, scaling, bdr_sampling_plan,
        bdr_trace_cache, bdr_derived_bundle);
    if (!eval->IsValid())
    {
      RequireCeedPointFieldEvaluator(eval.get(), "boundary Poynting visualization");
    }
  };

  // The fixed boundary lattice is independent of the field/QFunction. Build it once
  // after determining the ParaView refinement order, then hand the same immutable plan
  // to every boundary evaluator below.
  if (use_ceed_boundary_fields)
  {
    MakeBdrSamplingPlan();
    // Only the 3D vector E/B family is fused. The 2D scalar integral-mapped B path
    // deliberately retains the independent trace-backed kernels.
    if constexpr (HasEGridFunction<solver_t>() && HasBGridFunction<solver_t>())
    {
      if (output_mesh.Dimension() == 3 && output_mesh.SpaceDimension() == 3)
      {
        const double electric_scaling =
            units.Dimensionalize<Units::ValueType::FIELD_D>(1.0) /
            units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);
        const double magnetic_scaling =
            units.Dimensionalize<Units::ValueType::FIELD_H>(1.0) /
            units.Dimensionalize<Units::ValueType::FIELD_B>(1.0);
        const auto &mesh = fem_op->GetMaterialOp().GetMesh();
        const auto &pmesh = mesh.Get();
        const int bdr_attr_max =
            pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
        mfem::Array<int> marker(bdr_attr_max);
        marker = 1;
        bdr_derived_bundle = std::make_shared<BoundaryDerivedFieldBundle>(
            mesh, marker, fem_op->GetMaterialOp(), *E->ParFESpace(), *B->ParFESpace(),
            bdr_sampling_plan, bdr_trace_cache, *E, *B, electric_scaling, magnetic_scaling,
            quadratic_weight);
        if (!bdr_derived_bundle->IsValid())
        {
          bdr_derived_bundle.reset();
        }
      }
    }
  }

  // Set-up evaluators for the paraview output / measurement.
  if (En)
  {
    MakeBaseDomainFieldEvaluator(PointFieldEvaluator::Kind::FIELD_H1, *En->ParFESpace(),
                                 En_domain_eval);
  }

  if (Bt_inplane)
  {
    MakeBaseDomainFieldEvaluator(PointFieldEvaluator::Kind::FIELD_E,
                                 *Bt_inplane->ParFESpace(), Bt_domain_eval);
  }

  if (E && Bt_inplane && use_ceed_domain_fields)
  {
    // Boundary mode longitudinal power density Sn = 1/2 Re{Et · (ẑ × Ht⋆)} for
    // complex peak phasors; also convert the dimensional B input to H.
    MakeFieldEvaluator(
        PointFieldEvaluator::Kind::MODE_SN, E->ParFESpace(), Bt_inplane->ParFESpace(),
        quadratic_weight * units.Dimensionalize<Units::ValueType::FIELD_H>(1.0) /
            units.Dimensionalize<Units::ValueType::FIELD_B>(1.0),
        Sn_eval, Sn_gf);
  }

  if constexpr (HasVGridFunction<solver_t>())
  {
    MakeBaseDomainFieldEvaluator(PointFieldEvaluator::Kind::FIELD_H1, *V->ParFESpace(),
                                 V_domain_eval);
    if (use_ceed_boundary_fields)
    {
      MakeBdrFieldEvaluator(PointFieldEvaluator::Kind::FIELD_H1, *V->ParFESpace(),
                            V_bdr_eval);
    }
  }

  if constexpr (HasAGridFunction<solver_t>())
  {
    MakeBaseDomainFieldEvaluator(PointFieldEvaluator::Kind::FIELD_E, *A->ParFESpace(),
                                 A_domain_eval);
    if (use_ceed_boundary_fields)
    {
      MakeBdrFieldEvaluator(PointFieldEvaluator::Kind::FIELD_E, *A->ParFESpace(),
                            A_bdr_eval);
    }
  }

  if constexpr (HasEGridFunction<solver_t>())
  {
    // If E is dimensionalized when the coefficients are evaluated, the scaling only needs
    // to account for the remaining ε_0 = D / E. This assumes ProjectCoefficient(),
    // ProjectBdrCoefficient(), or paraview->Save() for U_e, Q_sr, and Q_si are always
    // called after the E GridFunction has been dimensionalized. To output nondimensional
    // coefficients, omit the scaling argument and make sure E is nondimensional when the
    // coefficients are evaluated.
    const double scaling = units.Dimensionalize<Units::ValueType::FIELD_D>(1.0) /
                           units.Dimensionalize<Units::ValueType::FIELD_E>(1.0);

    // Electric Energy Density.
    // U_e = 1/2 Dᴴ E = 1/2 ε_0 Eᴴ E (time-averaged, 1/4 ε_0 Eᴴ E, for complex peak
    // phasors). Omitted without the stored electric energy of every frequency-dependent
    // material, the same on every process.
    if (fem_op->GetMaterialOp().HasStoredElectricEnergy())
    {
      U_e = std::make_unique<EnergyDensityCoefficient<EnergyDensityType::ELECTRIC>>(
          *E, fem_op->GetMaterialOp(), quadratic_weight * scaling);
      if (use_ceed_domain_fields)
      {
        MakeFieldEvaluator(PointFieldEvaluator::Kind::ENERGY_E, E->ParFESpace(), nullptr,
                           quadratic_weight * scaling, U_e_eval, U_e_gf);
      }
      if (use_ceed_boundary_fields)
      {
        MakeBdrCoeffEvaluator(PointFieldEvaluator::Kind::ENERGY_E, *E->ParFESpace(),
                              quadratic_weight * scaling, Ue_bdr_eval);
      }
    }

    // Electric Boundary Field & Surface Charge.
    MakeBaseDomainFieldEvaluator(PointFieldEvaluator::Kind::FIELD_E, *E->ParFESpace(),
                                 E_domain_eval);
    if (use_ceed_boundary_fields)
    {
      MakeBdrFieldEvaluator(PointFieldEvaluator::Kind::FIELD_E, *E->ParFESpace(),
                            E_bdr_eval);
    }
    // Q_s = D ⋅ n = ε_0 ε E ⋅ n, with the complex permittivity ε = Re{ε} + i Im{ε} of a
    // lossy dielectric for complex fields (the fused bundle applies it in-kernel; the
    // independent evaluators need the Im{ε}-weighted counterpart, combined at write time).
    if (use_ceed_boundary_fields)
    {
      MakeBdrCoeffEvaluator(PointFieldEvaluator::Kind::FLUX_Q, *E->ParFESpace(), scaling,
                            Q_bdr_eval);
      if (HasComplexGridFunction<solver_t>() &&
          (fem_op->GetMaterialOp().HasLossTangent() ||
           fem_op->GetMaterialOp().HasFrequencyDependentPermittivity()) &&
          !bdr_derived_bundle)
      {
        const auto &mesh = fem_op->GetMaterialOp().GetMesh();
        const auto &pmesh = mesh.Get();
        const int bdr_attr_max =
            pmesh.bdr_attributes.Size() ? pmesh.bdr_attributes.Max() : 0;
        mfem::Array<int> marker(bdr_attr_max);
        marker = 1;
        Q_bdr_eval_imag = std::make_unique<PointFieldEvaluator>(
            PointFieldEvaluator::Kind::FLUX_Q, mesh, marker, *E->ParFESpace(),
            fem_op->GetMaterialOp(), paraview_refine_order, scaling, bdr_sampling_plan,
            bdr_trace_cache, nullptr, /*imag_permittivity*/ true);
        RequireCeedPointFieldEvaluator(Q_bdr_eval_imag.get(),
                                       "lossy boundary surface charge visualization");
      }
    }
  }

  if constexpr (HasBGridFunction<solver_t>())
  {
    // If B is dimensionalized when the coefficients are evaluated, the scaling only needs
    // to account for the remaining μ⁻¹ = H / B. This assumes ProjectCoefficient(),
    // ProjectBdrCoefficient(), or paraview->Save() for U_m, J_sr, and J_si are always
    // called after the B GridFunction has been dimensionalized. To output nondimensional
    // coefficients, omit the scaling argument and make sure B is nondimensional when the
    // coefficients are evaluated.
    const double scaling = units.Dimensionalize<Units::ValueType::FIELD_H>(1.0) /
                           units.Dimensionalize<Units::ValueType::FIELD_B>(1.0);

    // Magnetic Energy Density.
    // U_m = 1/2 Hᴴ B = 1/2 μ⁻¹ Bᴴ B (time-averaged, 1/4 μ⁻¹ Bᴴ B, for complex peak
    // phasors).
    U_m = std::make_unique<EnergyDensityCoefficient<EnergyDensityType::MAGNETIC>>(
        *B, fem_op->GetMaterialOp(), quadratic_weight * scaling);
    if (use_ceed_domain_fields)
    {
      MakeFieldEvaluator(PointFieldEvaluator::Kind::ENERGY_M, nullptr, B->ParFESpace(),
                         quadratic_weight * scaling, U_m_eval, U_m_gf);
    }
    if (use_ceed_boundary_fields)
    {
      MakeBdrCoeffEvaluator(PointFieldEvaluator::Kind::ENERGY_M, *B->ParFESpace(),
                            quadratic_weight * scaling, Um_bdr_eval);
    }

    // Magnetic Field, Boundary Field & Surface Current. In 2D, B is scalar (L2), so the
    // domain field is scalar and there is no boundary B vector. The surface current
    // J_s = n x (H_z ẑ) remains a valid in-plane tangential vector.
    MakeBaseDomainFieldEvaluator(PointFieldEvaluator::Kind::FIELD_B, *B->ParFESpace(),
                                 B_domain_eval);
    if (B->Real().VectorDim() > 1 && use_ceed_boundary_fields)
    {
      MakeBdrFieldEvaluator(PointFieldEvaluator::Kind::FIELD_B, *B->ParFESpace(),
                            B_bdr_eval);
    }
    if (use_ceed_boundary_fields)
    {
      MakeBdrCoeffEvaluator(PointFieldEvaluator::Kind::CURRENT_J, *B->ParFESpace(), scaling,
                            J_bdr_eval);
    }
  }

  if constexpr (HasEGridFunction<solver_t>() && HasBGridFunction<solver_t>())
  {
    if constexpr (solver_t != ProblemType::BOUNDARYMODE)
    {
      // 3D Poynting Vector: S = Re{E x H⋆} = Re{E x μ⁻¹B⋆} (time-averaged, 1/2 Re{E x H⋆},
      // for complex peak phasors).
      // E and B will be dimensionalized when the coefficient is evaluated, so the scaling
      // only needs to account for the remaining μ⁻¹ = H / B. As mentioned above,
      // ProjectCoefficient(*S.get()) or paraview->Save() should always be called after
      // E and B have been dimensionalized.
      const double scaling = quadratic_weight *
                             units.Dimensionalize<Units::ValueType::FIELD_H>(1.0) /
                             units.Dimensionalize<Units::ValueType::FIELD_B>(1.0);
      S = std::make_unique<PoyntingVectorCoefficient>(*E, *B, fem_op->GetMaterialOp(),
                                                      scaling);
      if (use_ceed_domain_fields)
      {
        MakeFieldEvaluator(PointFieldEvaluator::Kind::POYNTING, E->ParFESpace(),
                           B->ParFESpace(), scaling, S_eval, S_gf);
      }
      if (use_ceed_boundary_fields)
      {
        MakeBdrPoyntingEvaluator(*E->ParFESpace(), *B->ParFESpace(), scaling, S_bdr_eval);
      }
    }
    // For boundary mode, Sn = 1/2 Re{Et · (ẑ × Ht*)} uses the in-plane B field and is
    // registered below through a domain point evaluator.
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::EnsureFieldCoefficientsSetup()
{
  if (!field_coefficients_initialized)
  {
    SetupFieldCoefficients();
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::EnsureParaviewDataCollection()
{
  EnsureFieldCoefficientsSetup();
  if (ShouldWriteParaviewFields() && !paraview)
  {
    InitializeParaviewDataCollection();
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::InitializeParaviewDataCollection(
    const fs::path &sub_folder_name)
{
  EnsureFieldCoefficientsSetup();
  if (!ShouldWriteParaviewFields())
  {
    return;
  }

  auto paraview_root = post_dir / "paraview";
  fs::path paraview_dir_v = paraview_root / OutputFolderName(solver_t);
  fs::path paraview_dir_b =
      paraview_root / fmt::format("{}_boundary", OutputFolderName(solver_t));
  if (!sub_folder_name.empty())
  {
    paraview_dir_v /= sub_folder_name;
    paraview_dir_b /= sub_folder_name;
  }
  // Set up postprocessing for output to disk.
  auto [it, created] =
      paraview_collections.try_emplace(sub_folder_name.string(), paraview_dir_v,
                                       paraview_dir_b, fem_op->GetNDSpace().GetParMesh());
  paraview = &it->second.domain;
  paraview_bdr = &it->second.boundary;
  paraview_max_cycle = &it->second.max_cycle;
  if (!created)
  {
    return;
  }
  surface_response_field_paraview_registered = false;
  surface_response_flux_paraview_registered = false;

  const mfem::VTKFormat format = mfem::VTKFormat::BINARY32;
  const bool use_ho = true;
  MFEM_VERIFY(viz_scalar_fespace,
              "ParaView point-field space must be initialized before the collection!");
  const int refine_ho = viz_scalar_fespace->GetMaxElementOrder();
  const bool use_ceed_domain_paraview =
      UseCeedDomainParaviewPointFields(fem_op->GetNDSpace().GetParMesh());
  const bool use_ceed_boundary_paraview =
      UseCeedBoundaryParaviewPointFields(fem_op->GetNDSpace().GetParMesh());

  // Output mesh coordinate units same as input.
  paraview->SetCycle(-1);
  paraview->SetDataFormat(format);
  MFEM_VERIFY(use_ceed_domain_paraview,
              "ParaView domain output requires the libCEED point-field path!");
  // Direct point fields use appended raw VTU arrays so their payload can be written
  // without an extra full-field base64 staging buffer.
  paraview->SetCompressionLevel(0);
  paraview->SetHighOrderOutput(use_ho);
  paraview->SetLevelsOfDetail(refine_ho);

  paraview_bdr->SetBoundaryOutput(true);
  paraview_bdr->SetCycle(-1);
  paraview_bdr->SetDataFormat(format);
  MFEM_VERIFY(use_ceed_boundary_paraview,
              "ParaView boundary output requires the libCEED point-field path!");
  paraview_bdr->SetCompressionLevel(0);
  paraview_bdr->SetHighOrderOutput(use_ho);
  paraview_bdr->SetLevelsOfDetail(refine_ho);
  if (bdr_sampling_plan && bdr_sampling_plan->TwoSided())
  {
    // One cell for each side of the interior boundary elements, with the domain attribute
    // of the side and the unit normal pointing into it.
    paraview_bdr->SetBoundaryOutputCells(bdr_sampling_plan->OutputBdrElements(),
                                         bdr_sampling_plan->OutputDomainAttributes());
    const auto normals = bdr_sampling_plan->OutputNormals();
    bdr_output_normals.SetSize(static_cast<int>(normals.size()));
    std::copy(normals.begin(), normals.end(), bdr_output_normals.begin());
    paraview_bdr->RegisterBoundaryPointField(
        "Normal", bdr_output_normals, bdr_sampling_plan->OutputBases(),
        fem_op->GetNDSpace().GetParMesh().SpaceDimension());
  }

  // Register libCEED domain and boundary visualization fields lazily: ParaView Save()
  // evaluates one field at a time into a reusable device-capable buffer and then writes
  // that buffer to the VTU file. Domain direct-VTU buffers are point-major to match VTK
  // tuple order; boundary buffers keep the existing component-major packing path. This
  // keeps peak memory proportional to one output field instead of the sum of all derived
  // fields, while still doing the sampling/transforms in libCEED. Nonconforming AMR
  // meshes use the same point-field path; the static mesh/header caches above avoid
  // repeating VTU setup across mode saves. The fields are evaluated at the real part of
  // the measured frequency (of an eigenmode), for the surface charge and electric energy
  // density of a frequency-dependent material.
  const auto *freq = &measurement_cache.freq;
  auto RegisterDomainEvalField =
      [&](const std::string &name, const std::unique_ptr<PointFieldEvaluator> &eval,
          const GridFunction *E_field, const GridFunction *B_field)
  {
    const auto *eval_ptr = eval.get();
    const auto *E_ptr = E_field;
    const auto *B_ptr = B_field;
    paraview->RegisterDomainPointEvaluator(
        name, [eval_ptr, E_ptr, B_ptr, freq](Vector &buffer)
        { eval_ptr->EvalBuffer(E_ptr, B_ptr, freq->real(), buffer); },
        eval_ptr->BufferBases(), eval_ptr->BufferNumComp(), eval_ptr->BufferSize(), true);
  };
  auto RegisterDomainBaseEvalField = [&](const std::string &name,
                                         const std::unique_ptr<PointFieldEvaluator> &eval,
                                         const mfem::ParGridFunction &field)
  {
    RequireCeedPointFieldEvaluator(eval.get(),
                                   fmt::format("domain {} visualization", name));
    const auto *eval_ptr = eval.get();
    const auto *field_ptr = &field;
    paraview->RegisterDomainPointEvaluator(
        name, [eval_ptr, field_ptr, freq](Vector &buffer)
        { eval_ptr->EvalBuffer(*field_ptr, freq->real(), buffer); },
        eval_ptr->BufferBases(), eval_ptr->BufferNumComp(), eval_ptr->BufferSize(), true);
  };
  auto RegisterBdrEvalField = [&](const std::string &name,
                                  const std::unique_ptr<PointFieldEvaluator> &eval,
                                  const auto &field)
  {
    const auto *eval_ptr = eval.get();
    const auto *field_ptr = &field;
    paraview_bdr->RegisterBoundaryPointEvaluator(
        name, [eval_ptr, field_ptr, freq](Vector &buffer)
        { eval_ptr->EvalBuffer(*field_ptr, freq->real(), buffer); },
        eval_ptr->BufferBases(), eval_ptr->BufferNumComp(), eval_ptr->BufferSize());
  };
  auto RegisterBdrPoyntingField = [&](const std::string &name)
  {
    const auto *eval_ptr = S_bdr_eval.get();
    const auto *E_ptr = E.get();
    const auto *B_ptr = B.get();
    paraview_bdr->RegisterBoundaryPointEvaluator(
        name, [eval_ptr, E_ptr, B_ptr, freq](Vector &buffer)
        { eval_ptr->EvalBuffer(E_ptr, B_ptr, freq->real(), buffer); },
        eval_ptr->BufferBases(), eval_ptr->BufferNumComp(), eval_ptr->BufferSize());
  };

  // The registered 3D E/B bundle is the sole provider for compatible boundary output
  // fields. Keep all other boundary fields on their established individual evaluator
  // path; this includes H1/V/A, 2D scalar B, and arbitrary-source fallbacks.
  std::vector<CeedParaViewDataCollection::BoundaryPointFieldDescriptor> bdr_bundle_fields;
  auto RegisterBdrBundleField =
      [&](const std::string &name, PointFieldEvaluator::Kind kind, bool imaginary_phase)
  {
    if (!bdr_derived_bundle)
    {
      return false;
    }
    switch (kind)
    {
      case PointFieldEvaluator::Kind::FIELD_E:
      case PointFieldEvaluator::Kind::FIELD_B:
      case PointFieldEvaluator::Kind::FLUX_Q:
      case PointFieldEvaluator::Kind::CURRENT_J:
      case PointFieldEvaluator::Kind::ENERGY_E:
      case PointFieldEvaluator::Kind::ENERGY_M:
      case PointFieldEvaluator::Kind::POYNTING:
        break;
      default:
        return false;
    }
    const auto slice = bdr_derived_bundle->RegisteredSlice(kind, imaginary_phase);
    bdr_bundle_fields.push_back({name, slice.offset, slice.size, slice.num_comp});
    return true;
  };

  // Output fields @ phase = 0 and π/2 for frequency domain (rather than, for example,
  // peak phasors or magnitude = sqrt(2) * RMS). Boundary fields use the documented
  // trace averages or oriented jumps on internal interfaces.
  if (E)
  {
    if (HasComplexGridFunction<solver_t>())
    {
      RegisterDomainBaseEvalField("E_real", E_domain_eval, E->Real());
      RegisterDomainBaseEvalField("E_imag", E_domain_eval, E->Imag());
      RequireCeedPointFieldEvaluator(E_bdr_eval.get(), "boundary E visualization");
      if (!RegisterBdrBundleField("E_real", PointFieldEvaluator::Kind::FIELD_E, false))
      {
        RegisterBdrEvalField("E_real", E_bdr_eval, E->Real());
      }
      if (!RegisterBdrBundleField("E_imag", PointFieldEvaluator::Kind::FIELD_E, true))
      {
        RegisterBdrEvalField("E_imag", E_bdr_eval, E->Imag());
      }
    }
    else
    {
      RegisterDomainBaseEvalField("E", E_domain_eval, E->Real());
      RequireCeedPointFieldEvaluator(E_bdr_eval.get(), "boundary E visualization");
      if (!RegisterBdrBundleField("E", PointFieldEvaluator::Kind::FIELD_E, false))
      {
        RegisterBdrEvalField("E", E_bdr_eval, E->Real());
      }
    }
  }
  if (En)
  {
    if (HasComplexGridFunction<solver_t>())
    {
      RegisterDomainBaseEvalField("En_real", En_domain_eval, En->Real());
      RegisterDomainBaseEvalField("En_imag", En_domain_eval, En->Imag());
    }
    else
    {
      RegisterDomainBaseEvalField("En", En_domain_eval, En->Real());
    }
  }
  if (B)
  {
    if (HasComplexGridFunction<solver_t>())
    {
      RegisterDomainBaseEvalField("B_real", B_domain_eval, B->Real());
      RegisterDomainBaseEvalField("B_imag", B_domain_eval, B->Imag());
      if (B_bdr_eval)
      {
        if (!RegisterBdrBundleField("B_real", PointFieldEvaluator::Kind::FIELD_B, false))
        {
          RegisterBdrEvalField("B_real", B_bdr_eval, B->Real());
        }
        if (!RegisterBdrBundleField("B_imag", PointFieldEvaluator::Kind::FIELD_B, true))
        {
          RegisterBdrEvalField("B_imag", B_bdr_eval, B->Imag());
        }
      }
    }
    else
    {
      RegisterDomainBaseEvalField("B", B_domain_eval, B->Real());
      if (B_bdr_eval)
      {
        if (!RegisterBdrBundleField("B", PointFieldEvaluator::Kind::FIELD_B, false))
        {
          RegisterBdrEvalField("B", B_bdr_eval, B->Real());
        }
      }
    }
  }
  // Scattered fields of plane wave excitations (domain only).
  if (Es)
  {
    RegisterDomainBaseEvalField("Es_real", E_domain_eval, Es->Real());
    RegisterDomainBaseEvalField("Es_imag", E_domain_eval, Es->Imag());
    RegisterDomainBaseEvalField("Bs_real", B_domain_eval, Bs->Real());
    RegisterDomainBaseEvalField("Bs_imag", B_domain_eval, Bs->Imag());
  }
  // In-plane B field for mode analysis (2D vector on ND space).
  if (Bt_inplane)
  {
    RegisterDomainBaseEvalField("Bt_real", Bt_domain_eval, Bt_inplane->Real());
    RegisterDomainBaseEvalField("Bt_imag", Bt_domain_eval, Bt_inplane->Imag());
  }
  if (V)
  {
    RegisterDomainBaseEvalField("V", V_domain_eval, V->Real());
    RequireCeedPointFieldEvaluator(V_bdr_eval.get(), "boundary V visualization");
    RegisterBdrEvalField("V", V_bdr_eval, V->Real());
  }
  if (A)
  {
    RegisterDomainBaseEvalField("A", A_domain_eval, A->Real());
    RequireCeedPointFieldEvaluator(A_bdr_eval.get(), "boundary A visualization");
    RegisterBdrEvalField("A", A_bdr_eval, A->Real());
  }

  // Extract energy density field for electric field energy 1/2 Dᴴ E or magnetic field
  // energy 1/2 Hᴴ B, and Poynting vector S = E x H⋆, as instantaneous values for real
  // fields and time averages (1/4 Dᴴ E, 1/4 Hᴴ B, 1/2 Re{E x H⋆}) for complex peak phasors
  // (see SetupFieldCoefficients).
  if (U_e)
  {
    RequireCeedPointFieldEvaluator(U_e_eval.get(), "domain electric energy visualization");
    RegisterDomainEvalField("U_e", U_e_eval, E.get(), nullptr);
    RequireCeedPointFieldEvaluator(Ue_bdr_eval.get(),
                                   "boundary electric energy visualization");
    if (!RegisterBdrBundleField("U_e", PointFieldEvaluator::Kind::ENERGY_E, false))
    {
      RegisterBdrEvalField("U_e", Ue_bdr_eval, *E);
    }
  }
  if (U_m)
  {
    RequireCeedPointFieldEvaluator(U_m_eval.get(), "domain magnetic energy visualization");
    RegisterDomainEvalField("U_m", U_m_eval, nullptr, B.get());
    RequireCeedPointFieldEvaluator(Um_bdr_eval.get(),
                                   "boundary magnetic energy visualization");
    if (!RegisterBdrBundleField("U_m", PointFieldEvaluator::Kind::ENERGY_M, false))
    {
      RegisterBdrEvalField("U_m", Um_bdr_eval, *B);
    }
  }
  if (S)
  {
    RequireCeedPointFieldEvaluator(S_eval.get(), "domain Poynting visualization");
    RegisterDomainEvalField("S", S_eval, E.get(), B.get());
    RequireCeedPointFieldEvaluator(S_bdr_eval.get(), "boundary Poynting visualization");
    if (!RegisterBdrBundleField("S", PointFieldEvaluator::Kind::POYNTING, false))
    {
      RegisterBdrPoyntingField("S");
    }
  }

  // Extract surface charge from normally discontinuous ND E-field. Also extract surface
  // currents from tangentially discontinuous RT B-field The surface charge and surface
  // currents are single-valued at internal boundaries.
  if (Q_bdr_eval)
  {
    if (HasComplexGridFunction<solver_t>())
    {
      // Independent evaluators: Q_r = Re{ε} E_r ⋅ n - Im{ε} E_i ⋅ n and
      // Q_i = Re{ε} E_i ⋅ n + Im{ε} E_r ⋅ n (the Im{ε} evaluator exists only for lossy
      // materials; the fused bundle computes the same combination in-kernel).
      auto RegisterBdrChargeField = [&](const std::string &name, bool imaginary_phase)
      {
        const auto *eval_ptr = Q_bdr_eval.get();
        const auto *eval_imag_ptr = Q_bdr_eval_imag.get();
        const auto *E_ptr = E.get();
        paraview_bdr->RegisterBoundaryPointEvaluator(
            name,
            [eval_ptr, eval_imag_ptr, E_ptr, imaginary_phase, freq](Vector &buffer)
            {
              eval_ptr->EvalBuffer(imaginary_phase ? E_ptr->Imag() : E_ptr->Real(),
                                   freq->real(), buffer);
              if (eval_imag_ptr)
              {
                Vector cross(buffer.Size());
                cross.UseDevice(buffer.UseDevice());
                eval_imag_ptr->EvalBuffer(imaginary_phase ? E_ptr->Real() : E_ptr->Imag(),
                                          freq->real(), cross);
                buffer.Add(imaginary_phase ? 1.0 : -1.0, cross);
              }
            },
            eval_ptr->BufferBases(), eval_ptr->BufferNumComp(), eval_ptr->BufferSize());
      };
      if (!RegisterBdrBundleField("Q_s_real", PointFieldEvaluator::Kind::FLUX_Q, false))
      {
        RegisterBdrChargeField("Q_s_real", false);
      }
      if (!RegisterBdrBundleField("Q_s_imag", PointFieldEvaluator::Kind::FLUX_Q, true))
      {
        RegisterBdrChargeField("Q_s_imag", true);
      }
    }
    else
    {
      if (!RegisterBdrBundleField("Q_s", PointFieldEvaluator::Kind::FLUX_Q, false))
      {
        RegisterBdrEvalField("Q_s", Q_bdr_eval, E->Real());
      }
    }
  }
  else if (Q_sr)
  {
    MFEM_ABORT(
        "Boundary surface-charge ParaView output requires a libCEED point evaluator!");
  }
  if (J_bdr_eval)
  {
    if (HasComplexGridFunction<solver_t>())
    {
      if (!RegisterBdrBundleField("J_s_real", PointFieldEvaluator::Kind::CURRENT_J, false))
      {
        RegisterBdrEvalField("J_s_real", J_bdr_eval, B->Real());
      }
      if (!RegisterBdrBundleField("J_s_imag", PointFieldEvaluator::Kind::CURRENT_J, true))
      {
        RegisterBdrEvalField("J_s_imag", J_bdr_eval, B->Imag());
      }
    }
    else
    {
      if (!RegisterBdrBundleField("J_s", PointFieldEvaluator::Kind::CURRENT_J, false))
      {
        RegisterBdrEvalField("J_s", J_bdr_eval, B->Real());
      }
    }
  }
  else if (J_sr)
  {
    MFEM_ABORT(
        "Boundary surface-current ParaView output requires a libCEED point evaluator!");
  }

  if (Sn_eval)
  {
    RequireCeedPointFieldEvaluator(Sn_eval.get(), "boundary-mode Sn visualization");
    RegisterDomainEvalField("Sn", Sn_eval, E.get(), Bt_inplane.get());
  }

  if (!bdr_bundle_fields.empty())
  {
    // Capture the shared bundle so deregistering/re-registering collection fields cannot
    // leave a writer callback with a dangling packed-vector provider.
    const auto bundle = bdr_derived_bundle;
    paraview_bdr->RegisterBoundaryPointFieldBatch(
        bdr_bundle_fields, bundle->BufferBases(), [bundle, freq]() -> const Vector &
        { return bundle->GetRegisteredPacked(freq->real()); },
        bundle->RegisteredPackedSize());
  }

  // Add wave port boundary mode postprocessing when available.
  for (const auto &[idx, data] : port_E0)
  {
    paraview_bdr->RegisterVCoeffField(fmt::format("E0_{}_real", idx), data.E0r.get());
    paraview_bdr->RegisterVCoeffField(fmt::format("E0_{}_imag", idx), data.E0i.get());
  }
  RegisterSurfaceResponseParaviewFields();
}

template <ProblemType solver_t>
std::unique_ptr<GridFunction>
PostOperator<solver_t>::MakeRecoveredFluxGridFunction(bool complex)
{
  auto &rt_fespace = fem_op->GetRTSpace();
  if (!flux_space)
  {
    return std::make_unique<GridFunction>(rt_fespace, complex);
  }
  if (!flux_sides_space)
  {
    flux_sides_fec = std::make_unique<DiscontinuousRTFECollection>(
        rt_fespace.GetFEColl(), rt_fespace.GetMesh().Dimension());
    flux_sides_space =
        std::make_unique<FiniteElementSpace>(rt_fespace.GetMesh(), flux_sides_fec.get());
  }
  return std::make_unique<GridFunction>(*flux_sides_space, complex);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::VerifyRecoveredFluxTrueVSize(int size) const
{
  int mismatch = (size != GetRecoveredElectricFluxTrueVSize()) ? 1 : 0;
  Mpi::GlobalMax(1, &mismatch, fem_op->GetComm());
  MFEM_VERIFY(mismatch == 0, kRecoveredFluxSpaceMessage);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::SetRecoveredFluxGridFunction(const Vector &d,
                                                          mfem::ParGridFunction &flux) const
{
  VerifyRecoveredFluxTrueVSize(d.Size());
  if (!flux_space)
  {
    flux.SetFromTrueDofs(d);
    flux.ExchangeFaceNbrData();
    return;
  }
  // Each element takes the values of the broken L-vector at its signed element DOFs (the
  // versions of its side for split DOFs), in its native basis (undoing the DOF
  // transformation of the RT space); the other side of a sheet face on another process
  // arrives with the face-neighbour data.
  Vector l(flux_space->GetVSize());
  flux_space->GetProlongationMatrix()->Mult(d, l);
  const auto *hl = l.HostRead();
  auto *hf = flux.HostWrite();
  mfem::Array<int> dofs, element_dofs;
  mfem::DofTransformation dof_trans;
  mfem::Vector values;
  for (int e = 0; e < flux_space->GetMesh().GetNE(); e++)
  {
    flux_space->GetElementDofs(e, dofs, dof_trans);
    values.SetSize(dofs.Size());
    for (int i = 0; i < dofs.Size(); i++)
    {
      const int dof = dofs[i];
      values(i) = (dof >= 0) ? hl[dof] : -hl[-1 - dof];
    }
    if (dof_trans.GetDofTransformation())
    {
      dof_trans.InvTransformPrimal(values);
    }
    flux.ParFESpace()->GetElementDofs(e, element_dofs);
    MFEM_ASSERT(element_dofs.Size() == values.Size(),
                "Unexpected element DOF count of the per-side recovered flux!");
    for (int i = 0; i < element_dofs.Size(); i++)
    {
      hf[element_dofs[i]] = values(i);
    }
  }
  flux.ExchangeFaceNbrData();
}

template <ProblemType solver_t>
void PostOperator<solver_t>::RegisterSurfaceResponseParaviewFields()
{
  if (!paraview)
  {
    return;
  }
  if (has_surface_response_corrected_field && !surface_response_field_paraview_registered)
  {
    paraview->RegisterField("E_corrected_real", &surface_response_corrected_field->Real());
    paraview->RegisterField("E_corrected_imag", &surface_response_corrected_field->Imag());
    surface_response_field_paraview_registered = true;
  }
  if (has_surface_response_corrected_flux && !surface_response_flux_paraview_registered)
  {
    paraview->RegisterField("D_corrected_real", &surface_response_corrected_flux->Real());
    paraview->RegisterField("D_corrected_imag", &surface_response_corrected_flux->Imag());
    surface_response_flux_paraview_registered = true;
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::ClearSurfaceResponseCorrectedField()
{
  if (paraview && surface_response_field_paraview_registered)
  {
    paraview->DeregisterField("E_corrected_real");
    paraview->DeregisterField("E_corrected_imag");
  }
  if (paraview && surface_response_flux_paraview_registered)
  {
    paraview->DeregisterField("D_corrected_real");
    paraview->DeregisterField("D_corrected_imag");
  }
  has_surface_response_corrected_field = false;
  has_surface_response_corrected_flux = false;
  surface_response_field_paraview_registered = false;
  surface_response_flux_paraview_registered = false;
  surface_response_corrected_frequency.reset();
  surface_response_corrected_mode_overlap.reset();
}

namespace
{

// Exponent p of the factor L^p which undoes the effect of scaling the mesh by L on the
// values of a field mapped from the reference element. The mapping is set by the map type
// of the finite element space: the identity for VALUE (H1, or L2 with VALUE map type),
// J^-T for H(curl), J / |J| for H(div), and 1 / |J| for L2 with INTEGRAL map type, where
// the Jacobian J scales as L and its determinant |J| as L^dim.
int PiolaExponent(const mfem::ParFiniteElementSpace &fespace)
{
  const int dim = fespace.GetParMesh()->Dimension();
  switch (fespace.FEColl()->GetMapType(dim))
  {
    case mfem::FiniteElement::VALUE:
      return 0;
    case mfem::FiniteElement::H_CURL:
      return 1;
    case mfem::FiniteElement::H_DIV:
      return dim - 1;
    case mfem::FiniteElement::INTEGRAL:
      return dim;
    default:
      MFEM_ABORT("Unsupported finite element map type for mesh scaling!");
      return 0;
  }
}

}  // namespace

void ScaleGridFunction(double L, GridFunction &u)
{
  const int p = PiolaExponent(*u.ParFESpace());
  if (p != 0)
  {
    u *= std::pow(L, p);
  }
}

void ScaleGridFunctions(double L, std::initializer_list<GridFunction *> fields)
{
  for (auto *u : fields)
  {
    if (u)
    {
      ScaleGridFunction(L, *u);
    }
  }
}

void DimensionalizeGridFunctions(Units &units, std::unique_ptr<GridFunction> &E,
                                 std::unique_ptr<GridFunction> &B,
                                 std::unique_ptr<GridFunction> &V,
                                 std::unique_ptr<GridFunction> &A)
{
  if (E)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(*E);
  }
  if (B)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_B>(*B);
  }
  if (A)
  {
    units.DimensionalizeInPlace<Units::ValueType::CURRENT>(*A);
  }
  if (V)
  {
    units.DimensionalizeInPlace<Units::ValueType::VOLTAGE>(*V);
  }
}

void NondimensionalizeGridFunctions(Units &units, std::unique_ptr<GridFunction> &E,
                                    std::unique_ptr<GridFunction> &B,
                                    std::unique_ptr<GridFunction> &V,
                                    std::unique_ptr<GridFunction> &A)
{
  if (E)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_E>(*E);
  }
  if (B)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_B>(*B);
  }
  if (A)
  {
    units.NondimensionalizeInPlace<Units::ValueType::CURRENT>(*A);
  }
  if (V)
  {
    units.NondimensionalizeInPlace<Units::ValueType::VOLTAGE>(*V);
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteParaviewFields(double time, int step)
{
  BlockTimer bt(Timer::POSTPRO_PARAVIEW);
  EnsureParaviewDataCollection();

  auto mesh_Lc0 = units.GetMeshLengthRelativeScale();

  // Given the electric field and magnetic flux density, write the fields to disk for
  // visualization. Write the mesh coordinates in the same units as originally input.
  mfem::ParMesh &mesh = E ? *E->ParFESpace()->GetParMesh() : *B->ParFESpace()->GetParMesh();
  mesh::ScopedDimensionalizeMesh dimensional_mesh(mesh, mesh_Lc0);
  ScaleGridFunctions(mesh_Lc0, {E.get(), B.get(), V.get(), A.get(), En.get(),
                                Bt_inplane.get(), Es.get(), Bs.get()});
  DimensionalizeGridFunctions(units, E, B, V, A);
  if (has_surface_response_corrected_field)
  {
    ScaleSurfaceResponseGridFunctions(
        mesh_Lc0, mesh.Dimension(), surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
    DimensionalizeSurfaceResponseGridFunctions(
        units, surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
  }
  if (Es)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(*Es);
    units.DimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bs);
  }
  if (En)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(*En);
  }
  if (Bt_inplane)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bt_inplane);
  }
  // libCEED-evaluated derived domain fields are registered as lazy point evaluators;
  // Save() evaluates them now, after dimensionalization, without materializing
  // GridFunctions. A solution Vector can keep its address across writes, so explicitly
  // advance the boundary trace save generation before any lazy evaluator asks for it.
  if (bdr_derived_bundle)
  {
    bdr_derived_bundle->Invalidate();
  }
  if (bdr_trace_cache)
  {
    bdr_trace_cache->Invalidate();
  }
  double paraview_time = time;
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    paraview_time =
        units.Dimensionalize<Units::ValueType::FREQUENCY>(time) / (2.0 * std::numbers::pi);
  }
  paraview->SetCycle(step);
  *paraview_max_cycle = std::max(*paraview_max_cycle, step);
  paraview->SetTime(paraview_time);
  paraview_bdr->SetCycle(step);
  paraview_bdr->SetTime(paraview_time);
  paraview->Save();
  paraview_bdr->Save();
  dimensional_mesh.Restore();
  ScaleGridFunctions(1.0 / mesh_Lc0, {E.get(), B.get(), V.get(), A.get(), En.get(),
                                      Bt_inplane.get(), Es.get(), Bs.get()});
  NondimensionalizeGridFunctions(units, E, B, V, A);
  if (has_surface_response_corrected_field)
  {
    ScaleSurfaceResponseGridFunctions(
        1.0 / mesh_Lc0, mesh.Dimension(), surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
    NondimensionalizeSurfaceResponseGridFunctions(
        units, surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
  }
  if (Es)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_E>(*Es);
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bs);
  }
  if (En)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_E>(*En);
  }
  if (Bt_inplane)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bt_inplane);
  }
  Mpi::Barrier(fem_op->GetComm());
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteParaviewFieldsFinal(const ErrorIndicator *indicator)
{
  BlockTimer bt(Timer::POSTPRO_PARAVIEW);
  EnsureParaviewDataCollection();

  auto mesh_Lc0 = units.GetMeshLengthRelativeScale();

  // Write the mesh partitioning and (optionally) error indicators at the final step. No
  // need for these to be parallel objects, since the data is local to each process and
  // there isn't a need to ever access the element neighbors. We set the time to some
  // non-used value to make the step identifiable within the data collection.
  mfem::ParMesh &mesh = E ? *E->ParFESpace()->GetParMesh() : *B->ParFESpace()->GetParMesh();
  mesh::ScopedDimensionalizeMesh dimensional_mesh(mesh, mesh_Lc0);
  paraview->SetCycle(*paraview_max_cycle + 1);
  if (paraview->GetTime() < 1.0)
  {
    paraview->SetTime(99.0);
  }
  else
  {
    // 1 -> 99, 10 -> 999, etc.
    paraview->SetTime(
        std::pow(10.0, 2.0 + static_cast<int>(std::log10(paraview->GetTime()))) - 1.0);
  }
  auto field_map = paraview->GetFieldMap();  // Copy, so can reregister later
  for (const auto &[name, gf] : field_map)
  {
    paraview->DeregisterField(name);
  }
  auto coeff_field_map = paraview->GetCoeffFieldMap();
  for (const auto &[name, gf] : coeff_field_map)
  {
    paraview->DeregisterCoeffField(name);
  }
  auto vcoeff_field_map = paraview->GetVCoeffFieldMap();
  for (const auto &[name, gf] : vcoeff_field_map)
  {
    paraview->DeregisterVCoeffField(name);
  }
  Vector rank(mesh.GetNE());
  rank = mesh.GetMyRank() + 1;
  paraview->RegisterDomainCellField("Rank", rank);
  if (indicator)
  {
    MFEM_VERIFY(mesh.GetNE() == indicator->Local().Size(),
                "Size mismatch for provided ErrorIndicator for postprocessing!");
    paraview->RegisterDomainCellField("Indicator", indicator->Local());
  }
  paraview->DeregisterDomainPointFields();
  paraview->Save();
  paraview->DeregisterDomainCellField("Rank");
  if (indicator)
  {
    paraview->DeregisterDomainCellField("Indicator");
  }
  for (const auto &[name, gf] : field_map)
  {
    paraview->RegisterField(name, gf);
  }
  for (const auto &[name, gf] : coeff_field_map)
  {
    paraview->RegisterCoeffField(name, gf);
  }
  for (const auto &[name, gf] : vcoeff_field_map)
  {
    paraview->RegisterVCoeffField(name, gf);
  }
  dimensional_mesh.Restore();
  Mpi::Barrier(fem_op->GetComm());
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteMFEMGridFunctions(double time, int step,
                                                    const fs::path &sub_folder_name)
{
  BlockTimer bt(Timer::POSTPRO_GRIDFUNCTION);
  EnsureFieldCoefficientsSetup();

  // Create output directory if it doesn't exist (node-local filesystem aware).
  fs::path output_dir = gridfunction_output_dir;
  if (!sub_folder_name.empty())
  {
    output_dir /= sub_folder_name;
  }
  EnsureDirectory(output_dir, fem_op->GetComm());

  auto mesh_Lc0 = units.GetMeshLengthRelativeScale();

  // Given the electric field and magnetic flux density, write the fields to disk for
  // visualization. Write the mesh coordinates in the same units as originally input.
  mfem::ParMesh &mesh = E ? *E->ParFESpace()->GetParMesh() : *B->ParFESpace()->GetParMesh();
  mesh::ScopedDimensionalizeMesh dimensional_mesh(mesh, mesh_Lc0);
  ScaleGridFunctions(mesh_Lc0, {E.get(), B.get(), V.get(), A.get(), En.get(),
                                Bt_inplane.get(), Es.get(), Bs.get()});
  DimensionalizeGridFunctions(units, E, B, V, A);
  if (has_surface_response_corrected_field)
  {
    ScaleSurfaceResponseGridFunctions(
        mesh_Lc0, mesh.Dimension(), surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
    DimensionalizeSurfaceResponseGridFunctions(
        units, surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
  }
  if (Es)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(*Es);
    units.DimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bs);
  }
  if (En)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(*En);
  }
  if (Bt_inplane)
  {
    units.DimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bt_inplane);
  }
  // Create grid function for vector coefficients.
  mfem::ParFiniteElementSpace &fespace = E ? *E->ParFESpace() : *B->ParFESpace();
  mfem::ParGridFunction gridfunc_vector(&fespace);

  // Create grid function for scalar coefficients.
  mfem::H1_FECollection h1_fec(fespace.GetMaxElementOrder(), mesh.Dimension());
  mfem::ParFiniteElementSpace h1_fespace(&mesh, &h1_fec);
  mfem::ParGridFunction gridfunc_scalar(&h1_fespace);

  const int local_rank = mesh.GetMyRank();

  std::string error;
  auto write_grid_function = [&](const auto &gridfunc, const std::string &name)
  {
    auto path =
        output_dir / fmt::format("{}_{:0{}d}.gf.{:0{}d}", name, step, pad_digits_default,
                                 local_rank, pad_digits_default);
    WriteRankOutputFile(path, [&](std::ostream &os) { gridfunc.Save(os); }, error);
  };

  // Write grid functions using MFEM's built-in Save method.
  // Use 6-digit padding to match MFEM's pad_digits_default.
  if constexpr (HasEGridFunction<solver_t>())
  {
    if (E)
    {
      if constexpr (HasComplexGridFunction<solver_t>())
      {
        // Write real and imaginary parts separately.
        write_grid_function(E->Real(), "E_real");
        write_grid_function(E->Imag(), "E_imag");
      }
      else
      {
        // Write real part only.
        write_grid_function(E->Real(), "E");
      }
    }
  }
  if (has_surface_response_corrected_field)
  {
    write_grid_function(surface_response_corrected_field->Real(), "E_corrected_real");
    write_grid_function(surface_response_corrected_field->Imag(), "E_corrected_imag");
    if (has_surface_response_corrected_flux)
    {
      write_grid_function(surface_response_corrected_flux->Real(), "D_corrected_real");
      write_grid_function(surface_response_corrected_flux->Imag(), "D_corrected_imag");
    }
  }

  if (Es)
  {
    write_grid_function(Es->Real(), "Es_real");
    write_grid_function(Es->Imag(), "Es_imag");
    write_grid_function(Bs->Real(), "Bs_real");
    write_grid_function(Bs->Imag(), "Bs_imag");
  }

  if (En)
  {
    if constexpr (HasComplexGridFunction<solver_t>())
    {
      write_grid_function(En->Real(), "En_real");
      write_grid_function(En->Imag(), "En_imag");
    }
    else
    {
      write_grid_function(En->Real(), "En");
    }
  }

  if constexpr (HasBGridFunction<solver_t>())
  {
    if (B)
    {
      if constexpr (HasComplexGridFunction<solver_t>())
      {
        write_grid_function(B->Real(), "B_real");
        write_grid_function(B->Imag(), "B_imag");
      }
      else
      {
        write_grid_function(B->Real(), "B");
      }
    }
  }

  if (Bt_inplane)
  {
    write_grid_function(Bt_inplane->Real(), "Bt_real");
    write_grid_function(Bt_inplane->Imag(), "Bt_imag");
  }

  if constexpr (HasVGridFunction<solver_t>())
  {
    if (V)
    {
      write_grid_function(V->Real(), "V");
    }
  }

  if constexpr (HasAGridFunction<solver_t>())
  {
    if (A)
    {
      write_grid_function(A->Real(), "A");
    }
  }

  // The fields are evaluated at the real part of the measured frequency (of an eigenmode).
  const double omega = measurement_cache.freq.real();
  if (U_e)
  {
    if (U_e_eval)
    {
      // Device-evaluated (libCEED) energy density into the interpolatory L2 output
      // space, reusing the ParaView evaluator instead of a host coefficient projection.
      U_e_eval->Eval(E.get(), nullptr, omega, *U_e_gf);
      write_grid_function(*U_e_gf, "U_e");
    }
    else
    {
      const auto &mat_op = fem_op->GetMaterialOp();
      if (mat_op.HasFrequencyDependentPermittivity())
      {
        static_cast<EnergyDensityCoefficient<EnergyDensityType::ELECTRIC> &>(*U_e)
            .SetStoredEnergyPermittivity(mat_op.EvaluateStoredEnergyPermittivity(omega));
      }
      gridfunc_scalar = 0.0;
      gridfunc_scalar.ProjectCoefficient(*U_e.get());
      write_grid_function(gridfunc_scalar, "U_e");
    }
  }

  if (U_m)
  {
    if (U_m_eval)
    {
      U_m_eval->Eval(nullptr, B.get(), omega, *U_m_gf);
      write_grid_function(*U_m_gf, "U_m");
    }
    else
    {
      gridfunc_scalar = 0.0;
      gridfunc_scalar.ProjectCoefficient(*U_m.get());
      write_grid_function(gridfunc_scalar, "U_m");
    }
  }

  if (S)
  {
    if (S_eval)
    {
      S_eval->Eval(E.get(), B.get(), omega, *S_gf);
      write_grid_function(*S_gf, "S");
    }
    else
    {
      gridfunc_vector = 0.0;
      gridfunc_vector.ProjectCoefficient(*S.get());
      write_grid_function(gridfunc_vector, "S");
    }
  }
  if (Sn_eval)
  {
    Sn_eval->Eval(E.get(), Bt_inplane.get(), omega, *Sn_gf);
    write_grid_function(*Sn_gf, "Sn");
  }

  dimensional_mesh.Restore();
  ScaleGridFunctions(1.0 / mesh_Lc0, {E.get(), B.get(), V.get(), A.get(), En.get(),
                                      Bt_inplane.get(), Es.get(), Bs.get()});
  NondimensionalizeGridFunctions(units, E, B, V, A);
  if (has_surface_response_corrected_field)
  {
    ScaleSurfaceResponseGridFunctions(
        1.0 / mesh_Lc0, mesh.Dimension(), surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
    NondimensionalizeSurfaceResponseGridFunctions(
        units, surface_response_corrected_field.get(),
        has_surface_response_corrected_flux ? surface_response_corrected_flux.get()
                                            : nullptr);
  }
  if (Es)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_E>(*Es);
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bs);
  }
  if (En)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_E>(*En);
  }
  if (Bt_inplane)
  {
    units.NondimensionalizeInPlace<Units::ValueType::FIELD_B>(*Bt_inplane);
  }
  AbortOnOutputFileErrors(fem_op->GetComm(), error);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteBasisGridFunctions(const std::vector<Vector> &basis)
  requires(solver_t == ProblemType::DRIVEN)
{
  BlockTimer bt(Timer::POSTPRO_GRIDFUNCTION);
  const fs::path output_dir = fs::path(gridfunction_output_dir) / "basis";
  EnsureDirectory(output_dir, fem_op->GetComm());

  // Write in the units of the regular grid function output: the mesh in the input length
  // unit and the fields in SI units, so the reduced coefficients are dimensionless. The
  // curl is in V/m², the field E in V/m divided by the length in m.
  GridFunction Ek(fem_op->GetNDSpace()), curl_Ek(fem_op->GetCurlSpace());
  const auto &curl = fem_op->GetCurlMatrix();
  Vector curl_k(curl.Height());
  curl_k.UseDevice(true);
  mfem::ParMesh &mesh = *Ek.ParFESpace()->GetParMesh();
  const auto mesh_Lc0 = units.GetMeshLengthRelativeScale();
  const int local_rank = mesh.GetMyRank();

  std::string error;
  auto write_grid_function =
      [&](const mfem::ParGridFunction &gridfunc, const std::string &name, std::size_t k)
  {
    // Full precision: the fields are linear combinations of these vectors, in which terms
    // can cancel (e.g. the small field at an undriven port, or the curls at low frequency).
    WriteRankOutputFile(
        output_dir / fmt::format("{}_{:0{}d}.gf.{:0{}d}", name, k + 1, pad_digits_default,
                                 local_rank, pad_digits_default),
        [&](std::ostream &os)
        {
          os.precision(std::numeric_limits<double>::max_digits10);
          gridfunc.Save(os);
        },
        error);
  };
  for (std::size_t k = 0; k < basis.size(); k++)
  {
    Ek.Real().SetFromTrueDofs(basis[k]);
    ScaleGridFunction(mesh_Lc0, Ek);
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(Ek);
    write_grid_function(Ek.Real(), "E", k);

    curl.Mult(basis[k], curl_k);
    curl_Ek.Real().SetFromTrueDofs(curl_k);
    ScaleGridFunction(mesh_Lc0, curl_Ek);
    units.DimensionalizeInPlace<Units::ValueType::FIELD_E>(curl_Ek);
    curl_Ek.Real() *= 1.0 / units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    write_grid_function(curl_Ek.Real(), "curlE", k);
  }

  // The mesh files of this run, which the grid functions of each process go with, written
  // as for WriteMFEMGridFunctionsFinal.
  mesh::ScopedDimensionalizeMesh dimensional_mesh(mesh, mesh_Lc0);
  WriteRankOutputFile(
      output_dir / fmt::format("mesh.{:0{}d}", local_rank, pad_digits_default),
      [&](std::ostream &os)
      {
        os.precision(16);
        mesh.Print(os);
      },
      error);

  dimensional_mesh.Restore();
  AbortOnOutputFileErrors(fem_op->GetComm(), error);
  Mpi::Print(" Wrote {:d} PROM basis vectors and their curls to {}\n", basis.size(),
             output_dir.string());
}

template <ProblemType solver_t>
void PostOperator<solver_t>::RecordBasisCoefficients(int excitation_idx, std::size_t step,
                                                     std::size_t num_steps,
                                                     const Eigen::VectorXcd &y)
  requires(solver_t == ProblemType::DRIVEN)
{
  if (Mpi::Root(fem_op->GetComm()))
  {
    auto &ys = basis_coefficients[excitation_idx];
    ys.resize(num_steps);
    ys.at(step) = y;
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteBasisCoefficients(const std::vector<double> &omega) const
  requires(solver_t == ProblemType::DRIVEN)
{
  if (!Mpi::Root(fem_op->GetComm()))
  {
    return;
  }
  BlockTimer bt(Timer::POSTPRO);
  TableWithCSVFile out(post_dir / "rom-basis-coefficients.csv");
  // Full precision: the field is a linear combination of the basis vectors, in which terms
  // can cancel.
  out.table.col_options.float_precision = 16;
  out.table.insert("f", "f (GHz)");
  for (const auto &[excitation_idx, ys] : basis_coefficients)
  {
    MFEM_VERIFY(ys.size() == omega.size(),
                "Missing reduced solution coefficients for excitation " << excitation_idx
                                                                        << "!");
    for (Eigen::Index k = 0; k < (ys.empty() ? 0 : ys.front().size()); k++)
    {
      const auto key = fmt::format("y[{:d}][{:d}]", k + 1, excitation_idx);
      out.table.insert(fmt::format("re_{}", key), fmt::format("Re{{{}}}", key),
                       excitation_idx);
      out.table.insert(fmt::format("im_{}", key), fmt::format("Im{{{}}}", key),
                       excitation_idx);
    }
  }
  const double unit_GHz =
      units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) / (2.0 * std::numbers::pi);
  for (std::size_t i = 0; i < omega.size(); i++)
  {
    out.table["f"] << omega[i] * unit_GHz;
    for (const auto &[excitation_idx, ys] : basis_coefficients)
    {
      for (Eigen::Index k = 0; k < ys[i].size(); k++)
      {
        const auto key = fmt::format("y[{:d}][{:d}]", k + 1, excitation_idx);
        out.table[fmt::format("re_{}", key)] << ys[i](k).real();
        out.table[fmt::format("im_{}", key)] << ys[i](k).imag();
      }
    }
  }
  out.WriteFullTableTrunc();
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteMFEMGridFunctionsFinal(const ErrorIndicator *indicator)
{
  BlockTimer bt(Timer::POSTPRO_GRIDFUNCTION);
  EnsureFieldCoefficientsSetup();

  auto mesh_Lc0 = units.GetMeshLengthRelativeScale();

  // Write the mesh partitioning and (optionally) error indicators at the final step.
  // Write the mesh coordinates in the same units as originally input. These are written
  // once, outside of any excitation subfolders, since all the excitations of a driven
  // simulation share the mesh, and the error indicator combines them.
  mfem::ParMesh &mesh = E ? *E->ParFESpace()->GetParMesh() : *B->ParFESpace()->GetParMesh();
  mesh::ScopedDimensionalizeMesh dimensional_mesh(mesh, mesh_Lc0);

  // Create output directory if it doesn't exist (node-local filesystem aware).
  EnsureDirectory(fs::path(gridfunction_output_dir), fem_op->GetComm());

  // Create piecewise constant finite element space for rank and error indicator.
  mfem::L2_FECollection pwconst_fec(0, mesh.Dimension());
  mfem::FiniteElementSpace pwconst_fespace(&mesh, &pwconst_fec);

  const int local_rank = mesh.GetMyRank();

  std::string error;
  auto write_grid_function = [&](const auto &gridfunc, const std::string &name)
  {
    auto path = fs::path(gridfunction_output_dir) /
                fmt::format("{}.gf.{:0{}d}", name, local_rank, pad_digits_default);
    WriteRankOutputFile(path, [&](std::ostream &os) { gridfunc.Save(os); }, error);
  };

  // Write mesh partitioning (rank information).
  {
    mfem::GridFunction rank(&pwconst_fespace);
    rank = local_rank + 1;
    write_grid_function(rank, "rank");
  }

  // Write error indicator if provided.
  if (indicator)
  {
    mfem::GridFunction eta(&pwconst_fespace);
    MFEM_VERIFY(eta.Size() == indicator->Local().Size(),
                "Size mismatch for provided ErrorIndicator for postprocessing!");
    eta = indicator->Local();
    write_grid_function(eta, "indicator");
  }

  // Save ParMesh files; necessary to visualize grid functions. Written as
  // mfem::ParMesh::Save writes them, which does not check the write.
  WriteRankOutputFile(
      fs::path(gridfunction_output_dir) /
          fmt::format("mesh.{:0{}d}", local_rank, pad_digits_default),
      [&](std::ostream &os)
      {
        os.precision(16);
        mesh.Print(os);
      },
      error);

  dimensional_mesh.Restore();
  AbortOnOutputFileErrors(fem_op->GetComm(), error);
}

// Measurements.

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureDomainFieldEnergy() const
{
  measurement_cache.domain_E_field_energy_i.clear();
  measurement_cache.domain_H_field_energy_i.clear();

  measurement_cache.domain_E_field_energy_i.reserve(dom_post_op.M_i.size());
  measurement_cache.domain_H_field_energy_i.reserve(dom_post_op.M_i.size());

  if constexpr (HasEGridFunction<solver_t>())
  {
    // Use V if it has it rather than E.
    auto &field = V ? *V : *E;
    // The stored energy of a frequency-dependent material is evaluated at the real part of
    // the frequency (of an eigenmode).
    // Without a stored electric energy of a frequency-dependent material (the same on
    // every process), the energies with it, and the participations in the total, are
    // left empty.
    const double omega = measurement_cache.freq.real();
    // Mode analysis adds the out-of-plane E.
    const auto [energy, material] =
        dom_post_op.GetElectricFieldEnergies(field, omega, En.get());
    measurement_cache.domain_E_field_energy_all = energy;
    measurement_cache.domain_E_field_energy_material = material;

    for (const auto &[idx, data] : dom_post_op.M_i)
    {
      Measurement::DomainData &d = measurement_cache.domain_E_field_energy_i.emplace_back(
          Measurement::DomainData{idx, std::nullopt, std::nullopt});
      if (dom_post_op.HasStoredDomainElectricFieldEnergy(idx))
      {
        d.energy = dom_post_op.GetDomainElectricFieldEnergy(
            idx, field, omega, DomainPostOperator::ElectricEnergy::STORED, En.get());
        if (energy)
        {
          d.participation_ratio = ParticipationRatio(*d.energy, *energy);
        }
      }
    }
  }
  else
  {
    // Magnetic field only.
    measurement_cache.domain_E_field_energy_all = 0.0;
    for (const auto &[idx, data] : dom_post_op.M_i)
    {
      measurement_cache.domain_E_field_energy_i.emplace_back(
          Measurement::DomainData{idx, 0.0, 0.0});
    }
  }

  if (HasBGridFunction<solver_t>())
  {
    // A broken magnetostatic solution has no grid function, but its L-vector.
    auto &field = A ? *A : *B;
    const bool use_l = (a_l.Size() > 0);
    // Mode analysis adds the in-plane B.
    auto energy = use_l ? dom_post_op.GetMagneticFieldEnergy(a_l, field.GetComm())
                        : dom_post_op.GetMagneticFieldEnergy(field, zxBt.get());
    measurement_cache.domain_H_field_energy_all = energy;

    for (const auto &[idx, data] : dom_post_op.M_i)
    {
      auto energy_i =
          use_l ? dom_post_op.GetDomainMagneticFieldEnergy(idx, a_l, field.GetComm())
                : dom_post_op.GetDomainMagneticFieldEnergy(idx, field, zxBt.get());
      measurement_cache.domain_H_field_energy_i.emplace_back(
          Measurement::DomainData{idx, energy_i, ParticipationRatio(energy_i, energy)});
    }
  }
  else
  {
    // Electric field only.
    measurement_cache.domain_H_field_energy_all = 0.0;
    for (const auto &[idx, data] : dom_post_op.M_i)
    {
      measurement_cache.domain_H_field_energy_i.emplace_back(
          Measurement::DomainData{idx, 0.0, 0.0});
    }
  }

  // Log Domain Energy.
  const auto &E_all = measurement_cache.domain_E_field_energy_all;
  const auto domain_H = units.Dimensionalize<Units::ValueType::ENERGY>(
      measurement_cache.domain_H_field_energy_all);
  if constexpr (HasEGridFunction<solver_t>() && !HasBGridFunction<solver_t>())
  {
    if (E_all)
    {
      Mpi::Print(" Field energy E = {:.3e} J\n",
                 units.Dimensionalize<Units::ValueType::ENERGY>(*E_all));
    }
  }
  else if constexpr (!HasEGridFunction<solver_t>() && HasBGridFunction<solver_t>())
  {
    Mpi::Print(" Field energy H = {:.3e} J\n", domain_H);
  }
  else if constexpr (solver_t != ProblemType::EIGENMODE &&
                     solver_t != ProblemType::BOUNDARYMODE)
  {
    if (E_all)
    {
      const auto domain_E = units.Dimensionalize<Units::ValueType::ENERGY>(*E_all);
      Mpi::Print(" Field energy E ({:.3e} J) + H ({:.3e} J) = {:.3e} J\n", domain_E,
                 domain_H, domain_E + domain_H);
    }
    else
    {
      Mpi::Print(" Field energy H = {:.3e} J (no stored electric energy)\n", domain_H);
    }
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureLumpedPorts() const
{
  if constexpr (solver_t == ProblemType::EIGENMODE || solver_t == ProblemType::DRIVEN ||
                solver_t == ProblemType::TRANSIENT)
  {
    MeasureLumpedPorts(
        fem_op->GetLumpedPortOp().GetVoltages(*E, measurement_cache.freq.real()));
  }
  else
  {
    measurement_cache.lumped_port_vi.clear();
    measurement_cache.lumped_port_inductor_energy = 0.0;
    measurement_cache.lumped_port_capacitor_energy = 0.0;
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureLumpedPorts(
    const std::map<int, std::complex<double>> &port_voltages) const
{
  measurement_cache.lumped_port_vi.clear();
  measurement_cache.lumped_port_inductor_energy = 0.0;
  measurement_cache.lumped_port_capacitor_energy = 0.0;

  if constexpr (solver_t == ProblemType::EIGENMODE || solver_t == ProblemType::DRIVEN)
  {
    for (const auto &[idx, data] : fem_op->GetLumpedPortOp())
    {
      auto &vi = measurement_cache.lumped_port_vi[idx];
      vi.V = port_voltages.at(idx);

      // Compute current from the port impedance, separate contributions for R, L, C
      // branches.
      // Get value and make real: Matches current behaviour (even for eigensolver!).
      const double freq_re = measurement_cache.freq.real();
      MFEM_VERIFY(
          freq_re > 0.0,
          "Frequency domain lumped port postprocessing requires nonzero frequency!");
      using Branch = LumpedPortData::Branch;
      const std::array<std::pair<double, Branch>, 3> branches = {
          {{data.R, Branch::R}, {data.L, Branch::L}, {data.C, Branch::C}}};
      for (std::size_t k = 0; k < branches.size(); k++)
      {
        const auto [value, branch] = branches[k];
        vi.I_RLC[k] = (std::abs(value) > 0.0)
                          ? vi.V / data.GetCharacteristicImpedance(freq_re, branch)
                          : 0.0;
      }
      vi.I =
          std::accumulate(vi.I_RLC.begin(), vi.I_RLC.end(), std::complex<double>{0.0, 0.0});
      vi.S = vi.V / data.GetReferenceVoltage();

      // Add contribution due to all inductive lumped boundaries in the model, as the
      // time-averaged stored energy for the peak phasor branch current:
      //                      E_ind = ∑_j 1/2 L_j <i_j(t)²> = ∑_j 1/4 L_j |I_mj|².
      if (std::abs(data.L) > 0.0)
      {
        vi.inductor_energy = 0.5 * electromagnetics::TimeAverageWeight(true) *
                             std::abs(data.L) * std::norm(vi.I_RLC[1]);
        measurement_cache.lumped_port_inductor_energy += vi.inductor_energy;
      }

      // Add contribution due to all capacitive lumped boundaries in the model, as the
      // time-averaged stored energy for the peak phasor port voltage:
      //                      E_cap = ∑_j 1/2 C_j <v_j(t)²> = ∑_j 1/4 C_j |V_mj|².
      if (std::abs(data.C) > 0.0)
      {
        vi.capacitor_energy = 0.5 * electromagnetics::TimeAverageWeight(true) *
                              std::abs(data.C) * std::norm(vi.V);
        measurement_cache.lumped_port_capacitor_energy += vi.capacitor_energy;
      }
    }
  }
  else if constexpr (solver_t == ProblemType::TRANSIENT)
  {
    // Compute current from P = V I^* since there is no frequency & characteristic
    // impedance of the lumped element.
    const auto port_powers = fem_op->GetLumpedPortOp().GetPowers(*E, *B);
    for (const auto &[idx, data] : fem_op->GetLumpedPortOp())
    {
      auto &vi = measurement_cache.lumped_port_vi[idx];
      vi.P = port_powers.at(idx);
      vi.V = port_voltages.at(idx);
      vi.I = (std::abs(vi.V) > 0.0) ? std::conj(vi.P / vi.V) : 0.0;

      // Instantaneous stored energies of the reactive branches: E_cap = 1/2 C v(t)² and
      // E_ind = 1/2 L i_L(t)² = Φ² / (2 L), with the flux linkage Φ = ∫ v dt integrated by
      // the time stepper.
      if (std::abs(data.C) > 0.0)
      {
        vi.capacitor_energy = 0.5 * std::abs(data.C) * std::norm(vi.V);
        measurement_cache.lumped_port_capacitor_energy += vi.capacitor_energy;
      }
      if (std::abs(data.L) > 0.0)
      {
        const double phi = lumped_port_flux_linkage.at(idx);
        vi.inductor_energy = 0.5 * phi * phi / std::abs(data.L);
        measurement_cache.lumped_port_inductor_energy += vi.inductor_energy;
      }
    }
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureLumpedPortsEig() const
{
  // Depends on MeasureLumpedPorts.
  if constexpr (solver_t == ProblemType::EIGENMODE)
  {
    // The coupling rates and participations are normalized by the time-averaged
    // electric-side energy U (Measurement::ElectricEnergyNormalization), which is
    // E_elec + E_cap for constant materials, and are left empty without one. The total
    // stored energy uses the weak-loss equipartition 2 U (E_elec + E_cap = E_mag + E_ind),
    // which leaves out distributed sheet storage.
    const auto energy_electric_all = measurement_cache.ElectricEnergyNormalization();
    if (!energy_electric_all)
    {
      return;
    }
    const double energy_total = 2.0 * *energy_electric_all;
    auto freq_re = measurement_cache.freq.real();
    for (const auto &[idx, data] : fem_op->GetLumpedPortOp())
    {
      // Get previously computed data: should never fail as defined by MeasureLumpedPorts.
      auto &vi = measurement_cache.lumped_port_vi.at(idx);

      // Resistive Lumped Ports:
      // Compute participation ratio of external ports (given as any port boundary with
      // nonzero resistance). Currently no reactance of the ports is supported. The
      // magnitude of the κ of the port is the decay rate due to the time-averaged power
      // P_mj dissipated in the resistive sheet, relative to the total stored energy E_m of
      // the mode, and its sign is the sign of Re{I_mj}, which is not meaningful when
      // Re{I_mj} ≈ 0, for example when V_mj ≈ 0:
      //                   κ_mj = sign(Re{I_mj}) P_mj / E_m,
      // from which the mode coupling quality factor is computed as:
      //                         Q_mj = Re{ω_m} / |κ_mj|.
      // P_mj = 1/2 ∫ |E_t|² / R_s dS is the boundary term of the damping matrix, so for
      // active ports with R_j > 0, ∑_j |κ_mj| = 2 Im{ω_m} to round-off when the ports are
      // the only loss, with Im{ω_m} from the energy balance of the eigenvector. The voltage
      // estimate 1/2 R_j |I_mj|² = |V_mj|² / (2 R_j) is smaller when the port field does
      // not match the uniform or coaxial port mode, and zero when the mode voltage cancels.
      // Inactive ports are not in the damping matrix and report the loss which the port
      // termination would add.
      if (std::abs(data.R) > 0.0)
      {
        std::complex<double> I_mj = vi.I_RLC[0];
        const double resistor_power = data.GetResistorPower(fem_op->GetNDSpace(), *E);
        const double kappa = std::copysign(resistor_power / energy_total, I_mj.real());
        vi.mode_port_kappa = kappa;
        vi.quality_factor = (kappa == 0.0) ? mfem::infinity() : freq_re / std::abs(kappa);
      }

      // Inductive Lumped Ports:
      // Compute energy-participation ratio of junction given by index idx for the field
      // mode. We first get the port line voltage, and use lumped port circuit impedance to
      // get peak current through the inductor: I_mj = V_mj / Z_mj,  Z_mj = i ω_m L_j. The
      // signed EPR for a lumped inductive element is the ratio of the time-averaged
      // inductor energy to the time-averaged electric-side energy U of the mode
      // (Measurement::ElectricEnergyNormalization), E_elec + E_cap for constant materials:
      //                            p_mj = 1/4 L_j |I_mj|² / U.
      // An element with no assigned inductance will be treated as having zero admittance
      // and thus zero current.
      if (std::abs(data.L) > 0.0)
      {
        std::complex<double> I_mj = vi.I_RLC[1];
        vi.inductive_energy_participation =
            std::copysign(vi.inductor_energy / *energy_electric_all, I_mj.real());
      }
    }
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureWavePorts() const
{
  measurement_cache.wave_port_vi.clear();

  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    for (const auto &[idx, data] : fem_op->GetWavePortOp())
    {
      // Get value and make real: Matches current behaviour.
      auto freq_re = measurement_cache.freq.real();  // TODO: Fix
      MFEM_VERIFY(freq_re > 0.0,
                  "Frequency domain wave port postprocessing requires nonzero frequency!");
      auto &vi = measurement_cache.wave_port_vi[idx];
      vi.S = data.GetSParameter(*E);
      if (data.HasVoltageCoords())
      {
        vi.P = data.GetPower(*E, *B);
        vi.V = data.GetVoltage(*E);
        vi.Z_PV = data.GetCharacteristicImpedance();
      }
    }
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureFloquetPortsPlaneWave() const
{
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    // The plane wave enters through one Floquet port, where it is the incident wave of an
    // order, and leaves through the others. The outgoing waves are the scattered field
    // E_s = E - E_inc at the illuminated port, where the incident wave is incoming, and the
    // total field at the others, where it is outgoing. They are normalized to the incident
    // wave: its power, the sum over its TE and TM parts of the projection of E_inc on the
    // illuminated port, and its phase along the polarization of the plane wave, so that a
    // TE or TM plane wave gives the S-parameters of the same Floquet port excitation, up to
    // the sign of the polarization along the TE or TM unit vector of the port.
    MFEM_VERIFY(Es, "Missing scattered field for the Floquet port S-parameters!");
    const auto &floquet_port_op = fem_op->GetFloquetPortOp();
    const auto &plane_wave_op = fem_op->GetPlaneWaveOp();
    const int pw_idx = *plane_wave_op.GetExcitationPlaneWave(measurement_cache.ex_idx);
    const auto &src = plane_wave_op.GetSource(pw_idx);
    const auto illuminated = floquet_port_op.GetIlluminatedPort(src.direction);
    if (!illuminated)
    {
      return;  // No Floquet port S-parameters, see PostOperatorCSV::InitializeFloquetPortS
    }
    const auto &port_in = floquet_port_op.GetPort(*illuminated);

    // The projections are linear in the field, so those of E_inc = E - E_s are the
    // differences of those of E and E_s, without a copy of the field.
    const auto S_s = port_in.GetAllSParameters(*Es);
    auto S_inc = port_in.GetAllSParameters(*E);
    for (auto &[key, S] : S_inc)
    {
      S -= S_s.at(key);
    }
    // The incident wave has the phase of the incident field along its own polarization
    // p: its parts are S_q = c_q (p . e_q) e^{i phi} with c_q > 0, so sum_q (p . e_q) S_q
    // has the phase phi for any polarization, which is continuous in the polarization.
    double power = 0.0;
    std::complex<double> s = 0.0;
    for (const auto &order : port_in.GetOrders())
    {
      for (bool is_te : {true, false})
      {
        if (const auto it = S_inc.find({order.m, order.n, is_te}); it != S_inc.end())
        {
          power += std::norm(it->second);
          s += (src.polarization * order.e_pol[is_te ? 0 : 1]) * it->second;
        }
      }
    }
    // The incident plane wave carries the power E_0^2 |khat . n| |Gamma| / (2 Z) through
    // the port, with Z = mu_r c the impedance of the background. Without its order among
    // the output orders of the port (MaxOrder), the projections are discretization noise.
    const double power_inc = src.amplitude * src.amplitude *
                             std::abs(src.direction * port_in.GetNormal()) *
                             port_in.GetArea() / (2.0 * src.mu_r * src.c);
    MFEM_VERIFY(std::abs(power - power_inc) <= 0.1 * power_inc && std::abs(s) > 0.0,
                "The incident wave of plane wave "
                    << pw_idx << " on Floquet port " << *illuminated
                    << " carries the power " << power << " instead of " << power_inc
                    << ": its order must be an output order of the port (MaxOrder)!");
    const std::complex<double> a_inc = std::sqrt(power) * s / std::abs(s);

    measurement_cache.floquet_circular_output = false;
    for (const auto &[idx, port] : floquet_port_op)
    {
      auto S_all = (idx == *illuminated) ? S_s : port.GetAllSParameters(*E);
      for (auto &[key, S] : S_all)
      {
        S /= a_inc;
      }
      measurement_cache.floquet_port_s[idx] = std::move(S_all);
    }
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureFloquetPorts() const
{
  measurement_cache.floquet_port_s.clear();

  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    if (fem_op->GetFloquetPortOp().Empty())
    {
      return;
    }
    // For the excitation of a single plane wave, the Floquet port S-parameters are
    // normalized to the incident plane wave instead of an incident Floquet mode.
    if (fem_op->GetPortExcitations()
            .excitations.at(measurement_cache.ex_idx)
            .IsPlaneWaveOnly())
    {
      MeasureFloquetPortsPlaneWave();
      return;
    }
    // Otherwise they are normalized to the incident Floquet mode of a port, so they are
    // only computed when every excitation is a single port or a single plane wave (see
    // PostOperatorCSV::InitializeFloquetPortS).
    if (!fem_op->GetPortExcitations().HasFloquetPortSParameters())
    {
      return;
    }
    // Determine if the excitation uses circular polarization (for output basis).
    bool circular_output = false;
    for (const auto &[idx, port] : fem_op->GetFloquetPortOp())
    {
      if (port.excitation == measurement_cache.ex_idx)
      {
        circular_output = port.HasCircularExcitation();
        break;
      }
    }
    measurement_cache.floquet_circular_output = circular_output;
    for (const auto &[idx, data] : fem_op->GetFloquetPortOp())
    {
      bool is_driving = (data.excitation == measurement_cache.ex_idx);
      auto S_all = data.GetAllSParameters(*E, is_driving);

      // For circular excitation, rotate TE/TM output to RHC/LHC basis, which rotate by the
      // right-hand rule about the direction of propagation of the outgoing wave: RHC is
      // (ê_TE − iσ ê_TM)/√2, with σ the orientation of the TE/TM pair about the port
      // normal (FloquetPortData::GetOrientation).
      // Unitary: |S_RHC|² + |S_LHC|² = |S_TE|² + |S_TM|² (energy conserved).
      if (circular_output)
      {
        const double inv_sqrt2 = 1.0 / std::numbers::sqrt2;
        std::map<std::tuple<int, int, bool>, std::complex<double>> circ;
        std::set<std::pair<int, int>> orders;
        for (const auto &[key, S] : S_all)
        {
          orders.insert({std::get<0>(key), std::get<1>(key)});
        }
        for (const auto &[m, n] : orders)
        {
          auto it_te = S_all.find({m, n, true});
          auto it_tm = S_all.find({m, n, false});
          auto s_te = (it_te != S_all.end()) ? it_te->second : 0.0;
          auto s_tm = (it_tm != S_all.end()) ? it_tm->second : 0.0;
          const std::complex<double> i_sigma = 1i * data.GetOrientation(m, n);
          circ[{m, n, true}] = (s_te + i_sigma * s_tm) * inv_sqrt2;   // RHC
          circ[{m, n, false}] = (s_te - i_sigma * s_tm) * inv_sqrt2;  // LHC
        }
        S_all = std::move(circ);
      }

      measurement_cache.floquet_port_s[idx] = std::move(S_all);
    }
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureSParameter() const
{
  // Depends on LumpedPorts, WavePorts, FloquetPorts.
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    using fmt::format;
    using std::complex_literals::operator""i;

    // Don't measure S-Matrix unless there is only one excitation per port. All port
    // families (lumped, wave, Floquet) normalize their incident waves to unit time-averaged
    // power, so mixed lumped/wave/Floquet S-parameters need no cross-family scaling. With
    // Floquet ports, the excitations of a single plane wave have Floquet port
    // S-parameters, normalized to the plane wave.
    const auto &excitations = fem_op->GetPortExcitations();
    if (!excitations.HasSParameters() &&
        (fem_op->GetFloquetPortOp().Empty() || !excitations.HasFloquetPortSParameters()))
    {
      return;
    }
    auto PrintFloquetPortS = [this](int drive_idx)
    {
      for (const auto &[port_idx, S_map] : measurement_cache.floquet_port_s)
      {
        for (const auto &[key, S] : S_map)
        {
          auto [m, n, is_te] = key;
          auto pol = measurement_cache.floquet_circular_output ? (is_te ? "RHC" : "LHC")
                                                               : (is_te ? "TE" : "TM");
          Mpi::Print(" {0} = {1:+.3e}{2:+.3e}i, |{0}| = {3:+.3e}, arg({0}) = {4:+.3e}\n",
                     format("S[P{}({},{}){}][{}]", port_idx, m, n, pol, drive_idx),
                     S.real(), S.imag(), Measurement::Magnitude(S), Measurement::Phase(S));
        }
      }
    };
    if (excitations.excitations.at(measurement_cache.ex_idx).IsPlaneWaveOnly())
    {
      // Already normalized to the plane wave in MeasureFloquetPorts.
      PrintFloquetPortS(measurement_cache.ex_idx);
      return;
    }

    // S-parameter computation with per-port reference impedances (Kurokawa power-wave
    // generalized S-parameters).
    //
    // Each port type uses its natural real reference impedance: lumped ports use
    // GetExcitationRefResistance() (the user-specified R, or the unit internal reference
    // for a purely reactive R == 0 port — any port reactance acts through the
    // system-matrix termination, not this normalization); wave ports implicitly use the
    // line's characteristic impedance encoded in the stored unit-overlap mode:
    // |∫ E_mode×H_mode⋆ ⋅ n dS| = 1. The incident wave is sqrt(2) times this mode,
    // carrying 1 W of time-averaged power for a lossless propagating mode.
    //
    // GetSParameter() returns the b-amplitude in Kurokawa convention for both port types:
    //   - Lumped: V / V_ref with V_ref = sqrt(2 R_ref) the peak incident voltage of the
    //     unit-power wave (see LumpedPortData::GetReferenceVoltage)
    //   - Wave:   ∫(E×H_mode)·n dS / (sqrt(2) ∫(E_mode×H_mode)·n dS), the modal reaction
    //             overlap divided by the amplitude of the incident wave relative to the
    //             mode, so that the incident wave itself projects to 1. The reaction
    //             separates the incident and reflected modal amplitudes also for a lossy
    //             port mode, and is the power overlap ∫(E×H_mode⋆)·n dS / sqrt(2) for a
    //             lossless one
    // Both are directly the Kurokawa b/a ratio, so no impedance scaling is needed.
    //
    // Both measure the response to a unit-power incident wave. When the drive port carries
    // an excitation weight a = A exp(iφ) (lumped ports only in this version), the measured
    // fields respond to a times the unit-power wave, so the projections on every
    // observation port (lumped, wave, and Floquet) are divided by a. Then
    // S = proj / a - δ on the driven port and S = proj / a on the others, which is
    // independent of A and φ.

    // Get information about excited port.
    auto [drive_is_simple, drive_port_type, drive_port_idx] =
        fem_op->GetPortExcitations().excitations.at(measurement_cache.ex_idx).IsSimple();

    // Drive weight a = A exp(iφ) of the excited port (1 for wave and Floquet ports, which
    // do not carry a weight in this version).
    const std::complex<double> drive_weight =
        (drive_port_type == PortType::LumpedPort)
            ? fem_op->GetLumpedPortOp().GetPort(drive_port_idx).GetExcitationWeight()
            : std::complex<double>{1.0, 0.0};
    // Per-side wave-port de-embedding factor: exp(i·kₙ·d_offset) when the port is a
    // wave port with a non-zero offset; 1 otherwise (lumped and Floquet ports have no
    // offset). Applied independently on the source and observation sides, so cross-type S
    // (lumped↔wave, Floquet↔wave) gets the correct single-sided phase.
    const std::complex<double> src_deembed =
        (drive_port_type == PortType::WavePort)
            ? std::exp(1i * fem_op->GetWavePortOp().GetPort(drive_port_idx).kn0 *
                       fem_op->GetWavePortOp().GetPort(drive_port_idx).d_offset)
            : std::complex<double>{1.0, 0.0};

    // Next to the excitation of a plane wave, only the Floquet port S-parameters are
    // written (PostOperatorCSV::InitializePortS), so those of the lumped and wave ports are
    // not printed either.
    if (excitations.HasSParameters())
    {
      // Iterate over observation lumped ports.
      for (const auto &[idx, data] : fem_op->GetLumpedPortOp())
      {
        auto &vi = measurement_cache.lumped_port_vi.at(idx);
        vi.S /= drive_weight;
        if (drive_port_type == PortType::LumpedPort && idx == drive_port_idx)
        {
          vi.S.real(vi.S.real() - 1.0);
        }
        // Lumped observation has no d_offset — only the source-side factor applies.
        vi.S *= src_deembed;

        Mpi::Print(" {0} = {1:+.3e}{2:+.3e}i, |{0}| = {3:+.3e}, arg({0}) = {4:+.3e}\n",
                   format("S[{}][{}]", idx, drive_port_idx), vi.S.real(), vi.S.imag(),
                   Measurement::Magnitude(vi.S), Measurement::Phase(vi.S));
      }

      // Iterate over observation wave ports.
      for (const auto &[idx, data] : fem_op->GetWavePortOp())
      {
        auto &vi = measurement_cache.wave_port_vi.at(idx);
        vi.S /= drive_weight;
        if (drive_port_type == PortType::WavePort && idx == drive_port_idx)
        {
          vi.S.real(vi.S.real() - 1.0);
        }
        // Apply both source and observation de-embedding factors.
        vi.S *= src_deembed;
        vi.S *= std::exp(1i * data.kn0 * data.d_offset);

        Mpi::Print(" {0} = {1:+.3e}{2:+.3e}i, |{0}| = {3:+.3e}, arg({0}) = {4:+.3e}\n",
                   format("S[{}][{}]", idx, drive_port_idx), vi.S.real(), vi.S.imag(),
                   Measurement::Magnitude(vi.S), Measurement::Phase(vi.S));
      }
    }

    // Floquet port S-parameters (already post-processed in MeasureFloquetPorts). Floquet
    // observation has no d_offset — only the source-side factor applies.
    for (auto &[port_idx, S_map] : measurement_cache.floquet_port_s)
    {
      for (auto &[key, S] : S_map)
      {
        S /= drive_weight;
        S *= src_deembed;
      }
    }
    PrintFloquetPortS(drive_port_idx);
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureSurfaceFlux() const
{
  // Compute the flux through a surface as Φ_j = ∫ F ⋅ n_j dS, with F = B, F = ε D, or F =
  // E x H. The special coefficient is used to avoid issues evaluating MFEM GridFunctions
  // which are discontinuous at interior boundary elements.
  measurement_cache.surface_flux_i.clear();
  measurement_cache.surface_flux_i.reserve(surf_post_op.flux_surfs.size());
  for (const auto &[idx, data] : surf_post_op.flux_surfs)
  {
    measurement_cache.surface_flux_i.emplace_back(Measurement::FluxData{
        idx,
        surf_post_op.GetSurfaceFlux(idx, E.get(), B.get(), measurement_cache.freq.real()),
        data.type});
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureFarField() const
{
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
  {
    measurement_cache.farfield.thetaphis = surf_post_op.farfield.thetaphis;
    if (farfield_back.empty())
    {
      // NOTE: measurement_cache.freq is omega (it has a factor of 2pi).
      measurement_cache.farfield.E_field =
          surf_post_op.GetFarFieldrE(measurement_cache.farfield.thetaphis, Es ? *Es : *E,
                                     Es ? *Bs : *B, measurement_cache.freq);
      return;
    }

    // Evaluate the backscattering directions of all plane waves together with the
    // far-field directions, so that the set of directions (and the assembled far-field
    // functional) does not change with the excitation.
    const std::size_t n = surf_post_op.farfield.size();
    auto thetaphis = surf_post_op.farfield.thetaphis;
    for (const auto &[idx, thetaphi] : farfield_back)
    {
      thetaphis.push_back(thetaphi);
    }
    auto rE = surf_post_op.GetFarFieldrE(thetaphis, *Es, *Bs, measurement_cache.freq);
    std::size_t i = n;
    for (const auto &[idx, thetaphi] : farfield_back)
    {
      if (idx == measurement_cache.ex_idx)
      {
        const auto &plane_wave_op = fem_op->GetPlaneWaveOp();
        measurement_cache.farfield.E0 =
            plane_wave_op.GetSource(*plane_wave_op.GetExcitationPlaneWave(idx)).amplitude;
        measurement_cache.farfield.thetaphi_back = thetaphi;
        measurement_cache.farfield.E_back = rE[i];
      }
      i++;
    }
    rE.resize(n);
    measurement_cache.farfield.E_field = std::move(rE);
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureInterfaceEFieldEnergy() const
{
  // Depends on Lumped Port Energy since this is used in normalization of participation
  // ratio.

  // Compute the surface dielectric participation ratio and associated quality factor for
  // the material interface given by index idx. We have:
  //                            1/Q_mj = p_mj tan(δ)_j
  // with the ratio of the time-averaged interface energy to the time-averaged
  // electric-side energy U of the mode (Measurement::ElectricEnergyNormalization):
  //          p_mj = 1/4 t_j Re{∫_{Γ_j} (ε_j E_m)ᴴ E_m dS} / U,
  // with U = E_elec + E_cap for constant materials.
  measurement_cache.interface_eps_i.clear();
  measurement_cache.interface_edge_i.clear();
  measurement_cache.interface_local_edge_i.clear();
  if (interface_tables_from_response_matrices)
  {
    // The rows are filled from the response matrices' diagonal after the source loop
    // (PrintInterfaceTablesFromResponseMatrices).
    return;
  }
  if constexpr (HasEGridFunction<solver_t>())
  {
    // Domain and port energies must have been measured first. E_cap returns zero if the
    // solver does not support lumped ports.
    //
    // TODO: Should this not include other types of energy too (surface impedance case)?
    // Without U, the participations are not measured.
    const auto energy_electric_all = measurement_cache.ElectricEnergyNormalization();
    if (!energy_electric_all)
    {
      return;
    }

    measurement_cache.interface_eps_i.reserve(surf_post_op.eps_surfs.size());
    measurement_cache.interface_edge_i.reserve(surf_post_op.GetNInterfaceEdgeEntries());
    measurement_cache.interface_local_edge_i.reserve(
        surf_post_op.GetNInterfaceLocalEdgeEntries());
    surf_post_op.ResetInterfaceLocalEdgeEnergyCache();
    for (const auto &[idx, data] : surf_post_op.eps_surfs)
    {
      // The energy and the edge energies in one call (one field evaluation per kept point
      // of an ownership entry; P10D-R8): the same values and global sums as the two calls.
      const auto [energy, edge_energies] =
          surf_post_op.GetInterfaceElectricFieldEnergyAndEdgeEnergies(
              idx, *E, measurement_cache.freq.real(), D_recovered.get());

      auto energy_participation_p = energy / *energy_electric_all;
      auto loss_tangent_delta = surf_post_op.GetInterfaceLossTangent(idx);
      auto quality_factor_Q = (energy_participation_p == 0.0 || loss_tangent_delta == 0.0)
                                  ? mfem::infinity()
                                  : 1.0 / (loss_tangent_delta * energy_participation_p);

      measurement_cache.interface_eps_i.emplace_back(Measurement::InterfaceData{
          idx, energy, loss_tangent_delta, energy_participation_p, quality_factor_Q});

      for (const auto &edge : edge_energies)
      {
        measurement_cache.interface_edge_i.emplace_back(Measurement::InterfaceEdgeData{
            idx, edge.distance, edge.energy_outside,
            edge.energy_outside / *energy_electric_all, edge.energy_annulus,
            edge.energy_annulus / *energy_electric_all});
      }
      if (!data.save_local_edge_energy)
      {
        continue;
      }
      for (const auto &edge : surf_post_op.GetInterfaceLocalEdgeElectricFieldEnergies(
               idx, *E, D_recovered.get()))
      {
        measurement_cache.interface_local_edge_i.emplace_back(
            Measurement::InterfaceLocalEdgeData{
                idx,
                edge.edge,
                edge.automatic,
                edge.component,
                edge.chain,
                edge.vertex_types,
                edge.process_normal,
                edge.p0,
                edge.p1,
                edge.length,
                edge.distance,
                edge.energy_total,
                edge.energy_total / *energy_electric_all,
                edge.energy_total_polarized,
                {edge.energy_total_polarized[0] / *energy_electric_all,
                 edge.energy_total_polarized[1] / *energy_electric_all},
                edge.energy_inside,
                edge.energy_inside / *energy_electric_all,
                edge.energy_inside_polarized,
                {edge.energy_inside_polarized[0] / *energy_electric_all,
                 edge.energy_inside_polarized[1] / *energy_electric_all},
                edge.energy_annulus,
                edge.energy_annulus / *energy_electric_all,
                edge.energy_annulus_polarized,
                {edge.energy_annulus_polarized[0] / *energy_electric_all,
                 edge.energy_annulus_polarized[1] / *energy_electric_all},
                edge.energy_vertex_inside,
                edge.energy_vertex_inside / *energy_electric_all,
                edge.energy_volume_annulus,
                edge.energy_volume_annulus / *energy_electric_all,
                edge.energy_volume_vertex_annulus,
                edge.energy_volume_vertex_annulus / *energy_electric_all,
                edge.energy_volume_annulus_polarized,
                {edge.energy_volume_annulus_polarized[0] / *energy_electric_all,
                 edge.energy_volume_annulus_polarized[1] / *energy_electric_all,
                 edge.energy_volume_annulus_polarized[2] / *energy_electric_all,
                 edge.energy_volume_annulus_polarized[3] / *energy_electric_all,
                 edge.energy_volume_annulus_polarized[4] / *energy_electric_all,
                 edge.energy_volume_annulus_polarized[5] / *energy_electric_all}});
      }
    }
  }
}

template <ProblemType solver_t>
std::map<int, std::string>
PostOperator<solver_t>::GetInterfaceTypes(const std::set<int> *targets) const
{
  std::map<int, std::string> types;
  for (const auto &[idx, data] : surf_post_op.eps_surfs)
  {
    if (!targets || targets->count(idx) > 0)
    {
      types[idx] = ToString(data.type);
    }
  }
  return types;
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureSurfaceResponseCorrection() const
{
  surface_response_measurement.reset();
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE ||
                solver_t == ProblemType::BOUNDARYMODE)
  {
    if (!surface_response_op || surface_response_op->IsRawFallback())
    {
      return;
    }
    BlockTimer response_timer(Timer::POSTPRO_RESPONSE);

    MaxwellSurfaceResponseMeasurement result;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // R0-a (idfix DESIGN B.3 (e)): the gate's exclusions so far, read fresh at every
    // measurement (the list grows with the sources; empty with 0 exclusions).
    std::vector<SurfacePostOperator::UncoveredPerimeterPortion>
        conductor_consistency_portions;
    for (const auto &portion : surface_response_op->GetConductorConsistencyPortions())
    {
      conductor_consistency_portions.push_back(
          {portion.p0, portion.p1, portion.topology, portion.feature});
    }
    // U = E_elec + E_cap for constant materials (the correction refuses a
    // frequency-dependent permittivity, IoData::CheckConfiguration).
    const auto raw_normalization_energy = measurement_cache.ElectricEnergyNormalization();
    MFEM_VERIFY(
        raw_normalization_energy,
        "Maxwell surface-response normalization energy requires the stored electric "
        "field energy!");
    result.raw_normalization_energy = *raw_normalization_energy;
    MFEM_VERIFY(result.raw_normalization_energy > 0.0,
                "Maxwell surface-response normalization energy must be positive!");
    result.corrected_normalization_energy = nan;
    result.corrected_normalization_energy_fixed_flux = nan;
    result.self_consistent_normalization_energy = nan;
    result.self_consistent_frequency = {nan, nan};
    result.self_consistent_mode_overlap = nan;
    // Lane rescensus-product (decision 1817): this measurement's census sums (the
    // postprocessed response of the raw field = evaluation 0).
    ResolutionAccumulator resolution_sums = surface_response_op->NewResolutionAccumulator();
    // Ruling 2251 (OI-REGION-TARGET-CORRECTED-NOT-FILTERED): the targets with a Region; a
    // field's footprints of the applied patches on them (the coverage partition's kept
    // classes first) and their shares.
    const std::set<int> region_targets =
        surface_response_op->HasRegionClaims()
            ? surf_post_op.GetRegionInterfaces(surface_response_op->GetTargetInterfaces())
            : std::set<int>{};
    auto RegionFootprints = [&](const GridFunction &field, const GridFunction *flux)
    {
      const auto missing_by_feature =
          SurfacePostOperator::CoverageMissingByFeature(surface_response_uncovered);
      const std::vector<SurfacePostOperator::CoveragePartitionClass> kept_classes = {
          {"Missing", &missing_by_feature},
          {"DomainBoundary", &surface_response_domain_boundary},
          {"SpatialClusterPriority", &surface_response_spatial_cluster_priority},
          {"ConductorConsistency", &conductor_consistency_portions}};
      return surf_post_op.GetInterfaceRegionPatchFootprints(
          region_targets, field, flux, kept_classes,
          surface_response_op->GetRegionClaimPortions(),
          surface_response_op->GetRegionClaimPatches(),
          surface_response_op->GetRegionReferencePoints());
    };
    if (surface_response_postprocess_enabled && region_targets.empty())
    {
      result.confidence = surface_response_op->GetMaxwellResponse(
          *E, measurement_cache.freq, surface_response_patch_energy_enabled,
          &resolution_sums);
    }
    else if (surface_response_postprocess_enabled)
    {
      const auto footprints = RegionFootprints(*E, D_recovered.get());
      const auto region_shares =
          SurfaceResponseOperator::ComputeRegionPatchShares(footprints);
      result.confidence = surface_response_op->GetMaxwellResponse(
          *E, measurement_cache.freq, surface_response_patch_energy_enabled,
          &resolution_sums, &region_shares);
      surface_response_op->RecordRegionResponse(
          -1, "Raw", result.confidence.region_targets,
          result.confidence.fabricated_surface_energy,
          result.confidence.fabricated_surface_energy_fixed_flux,
          units.Dimensionalize<Units::ValueType::ENERGY>(1.0));
      if (surface_response_patch_energy_enabled)
      {
        surface_response_op->WriteRegionShareRows(post_dir, -1, 0, footprints,
                                                  region_shares, units);
      }
    }
    if (surface_response_postprocess_enabled)
    {
      result.corrected_normalization_energy =
          result.raw_normalization_energy + result.confidence.domain_correction;
      result.corrected_normalization_energy_fixed_flux =
          result.raw_normalization_energy + result.confidence.domain_correction_fixed_flux;
      MFEM_VERIFY(result.corrected_normalization_energy > 0.0 &&
                      result.corrected_normalization_energy_fixed_flux > 0.0,
                  "Maxwell postprocessed surface-response normalization energy must be "
                  "positive!");
      result.has_postprocessed = true;
      if (result.confidence.has_magnetic)
      {
        // D6 (USER 1221; decision 1229): the corrected frequency of record.
        result.magnetic_domain_correction = result.confidence.magnetic_domain_correction;
        result.fixed_trace_frequency_shift =
            FixedTraceFrequencyShift(result.confidence, result.raw_normalization_energy);
      }
    }

    const auto target_interfaces = surface_response_op->GetTargetInterfaces();
    // Ruling 1738 (lane L1): the coverage cells' interfaces = the served targets and the
    // configured ones no loaded model serves (W = raw - outside R, nothing fabricated:
    // uncovered); every corrected value and every pre-existing table stays on the served.
    const auto coverage_interfaces = surface_response_op->GetCoverageInterfaces();
    const auto not_served_interfaces = surface_response_op->GetConfiguredTargetsNotServed();
    // The raw within-R energy of every uncovered requirement (decision 394 F2) and
    // DomainBoundary claim (F-DB-a) of the same field, kept in the corrected interface
    // energies as the electrostatic driver keeps it (decision 751): a feature the library
    // has no model for is neither modelled nor dropped.
    auto PortionEnergy =
        [](const std::map<int, SurfacePostOperator::UncoveredEdgeEnergy> &energies,
           int target)
    {
      const auto it = energies.find(target);
      return it != energies.end() ? it->second.energy : 0.0;
    };
    auto RemainderPerimeter =
        [](const SurfaceResponseOperator::LoopRemainderPortions &remainder_portions)
    {
      std::vector<SurfacePostOperator::UncoveredPerimeterPortion> perimeter;
      for (const auto &portion : remainder_portions.portions)
      {
        perimeter.push_back({portion.p0, portion.p1, portion.topology, portion.feature});
      }
      return perimeter;
    };
    // Lane L1 (decision 1634 (1); rulings 1641 / 1649 Q3): the closed coverage partition of
    // the RAW field (one pass per target interface), the served list's `unpatched` label
    // alone (no model claim under the point) moved to the UnpatchedPairs class (fix round
    // P2 2B); the loop remainder is moved by the caller.
    auto RawCoveragePartition = [&]()
    {
      const auto missing_by_feature =
          SurfacePostOperator::CoverageMissingByFeature(surface_response_uncovered);
      std::vector<SurfacePostOperator::CoveragePartitionClass> kept_classes = {
          {"Missing", &missing_by_feature},
          {"DomainBoundary", &surface_response_domain_boundary},
          {"SpatialClusterPriority", &surface_response_spatial_cluster_priority},
          {"ConductorConsistency", &conductor_consistency_portions}};
      std::vector<SurfacePostOperator::CoveragePartitionClass> remainder_classes;
      if (surface_response_exclusion_energy_enabled)
      {
        remainder_classes.push_back({"Excluded", &surface_response_exclusion_energy});
      }
      // Ruling 2276: the dropped coupons' windows (none: the partition of a run without).
      // Ruling 2295 (A): a box whose patch the gate excludes at this measurement (the
      // portion record in force, as for the excluded remainders below) holds nothing.
      const auto &dropped_windows =
          surface_response_op->GetSpatialClusterPriorityExclusions().coverage_windows;
      auto coverage = surf_post_op.GetInterfaceCoveragePartition(
          coverage_interfaces, *E, D_recovered.get(), kept_classes,
          surface_response_model_raw, remainder_classes,
          dropped_windows.Empty() ? nullptr : &dropped_windows,
          surface_response_op->GetConductorConsistencyPortionRecord().PatchSet());
      SurfacePostOperator::MoveCoverageServedLabel(coverage, "unpatched", "UnpatchedPairs");
      return coverage;
    };
    auto RootCoverageMeasurement =
        [&](const std::map<int, SurfacePostOperator::InterfaceCoveragePartition> &coverage,
            const std::map<int, double> &within, const std::map<int, double> &fabricated)
    {
      // Lane L1 (decision 1634 (2) / (4)): the coverage per Type of this measurement, on
      // the root (the writers' rank), before any writer runs.
      std::map<int, double> loop_remainder_excluded;
      for (const auto &[target, rows] : result.loop_remainder_excluded)
      {
        for (const auto &[label, energy] : rows)
        {
          (void)label;
          loop_remainder_excluded[target] += energy;
        }
      }
      auto measurement = ComputeCoverageMeasurement(
          coverage, GetInterfaceTypes(&coverage_interfaces), within, fabricated,
          surface_response_op->GetCoverageKeyRecords(),
          surface_response_op->GetCoverageModelQualifications(),
          surface_response_op->GetCoverageThresholds(),
          surface_response_op->GetCoverageValidatedRegime(),
          SurfaceResponseCoverageExcitation(), loop_remainder_excluded);
      MarkCoverageTargetsNotServed(measurement, GetInterfaceTypes(&not_served_interfaces));
      return measurement;
    };
    // Ruling 1694 (1): the untargeted postprocessing interfaces (their Types and raw
    // interface energies) in every measurement of the root.
    auto AddUntargeted = [&](CoverageMeasurement &measurement)
    {
      std::map<int, std::string> untargeted;
      for (const auto &[interface, type] : GetInterfaceTypes())
      {
        if (coverage_interfaces.count(interface) == 0)
        {
          untargeted[interface] = type;
        }
      }
      std::map<int, double> raw_energy;
      for (const auto &raw : measurement_cache.interface_eps_i)
      {
        raw_energy[raw.idx] = raw.energy;
      }
      AddCoverageUntargetedInterfaces(measurement, untargeted, raw_energy);
    };
    if (surface_response_postprocess_enabled)
    {
      BlockTimer energy_timer(Timer::POSTPRO_RESPONSE_ENERGY);
      if (!surface_response_uncovered.empty())
      {
        result.uncovered = surf_post_op.GetInterfaceUncoveredEdgeEnergies(
            target_interfaces, *E, D_recovered.get(), surface_response_uncovered);
      }
      if (!surface_response_domain_boundary.empty())
      {
        result.domain_boundary = surf_post_op.GetInterfaceUncoveredEdgeEnergies(
            target_interfaces, *E, D_recovered.get(), surface_response_domain_boundary);
      }
      if (!surface_response_spatial_cluster_priority.empty())
      {
        result.spatial_cluster_priority = surf_post_op.GetInterfaceUncoveredEdgeEnergies(
            target_interfaces, *E, D_recovered.get(),
            surface_response_spatial_cluster_priority);
      }
      if (!conductor_consistency_portions.empty())
      {
        // R0-a (idfix DESIGN B.3 (e)): the conductor-consistency-excluded patches' raw
        // claims (grown by the gate before this measurement, S7diag R1), on the raw field.
        result.conductor_consistency = surf_post_op.GetInterfaceUncoveredEdgeEnergies(
            target_interfaces, *E, D_recovered.get(), conductor_consistency_portions);
      }
      if (surface_response_patch_energy_enabled && !surface_response_model_raw.Empty())
      {
        // PatchEnergy (decision 922 B-1): the raw field's within-R energy per model set
        // (the claims exist on every run since lane L1; the table with PatchEnergy only).
        result.model_raw_partition = surf_post_op.GetInterfacePartitionedEdgeEnergies(
            target_interfaces, *E, D_recovered.get(), surface_response_model_raw);
      }
      if (surface_response_exclusion_energy_enabled)
      {
        // Section 8 (decision 1076): the raw field's within-R energy per exclusion class
        // against the CLASSIFIED edge tree (+ "Claimed"); a diagnostic partition no energy
        // column of any other table reads.
        result.exclusion_energy_partition = surf_post_op.GetInterfaceClassifiedEdgeEnergies(
            target_interfaces, *E, D_recovered.get(), surface_response_exclusion_energy);
        // The "Total" row: the within-R energy under the classified tree by ONE integral
        // (the P == S identity of the table).
        for (const auto &[interface, total] :
             surf_post_op.GetInterfaceClassifiedEdgeEnergies(target_interfaces, *E,
                                                             D_recovered.get(), {}))
        {
          for (const auto &[cls, energy] : total)
          {
            (void)cls;
            result.exclusion_energy_partition[interface]["Total"] += energy;
          }
        }
      }
      if (surface_response_uncovered_feature_energy_enabled &&
          !surface_response_uncovered.empty())
      {
        // Diagnostics.UncoveredFeatureEnergy (decision 1567 (b)): the uncovered energy of
        // the same field split per type by feature; a diagnostic partition no energy column
        // of any other table reads.
        result.uncovered_feature = surf_post_op.GetInterfaceUncoveredFeatureEdgeEnergies(
            target_interfaces, *E, D_recovered.get(), surface_response_uncovered);
      }
      if (surface_response_within_r_volume_energy_enabled)
      {
        // COL-3 (R-MAG-15): the raw field's within-box volume energies per patch (E and
        // B of this measurement; the material operator's eps / mu^-1).
        result.within_r_volume_energies =
            surface_response_op->GetWithinRVolumeEnergies(*E, *B, fem_op->GetMaterialOp());
      }
      {
        // Lane L1 (decision 1634 (1); rulings 1641 / 1649 Q3): the closed coverage
        // partition, every point in ONE bin by the correction's ownership (the kept-raw
        // classes first: the corrected total keeps them raw whatever claim lies under
        // them, e.g. a conductor-consistency-excluded patch's claim, REPORT STEP 10).
        result.coverage = RawCoveragePartition();
      }
      if (!result.confidence.loop_remainders.empty())
      {
        // OI-MX-LOOPGATE (decision 955): the circulating remainders' share of their
        // patches' raw within-R energy, kept raw like the uncovered class.
        const auto remainder_portions = surface_response_op->GetLoopRemainderPortions(
            result.confidence.loop_remainders);
        result.loop_remainder = surf_post_op.GetInterfaceWeightedPortionEdgeEnergies(
            target_interfaces, *E, D_recovered.get(),
            RemainderPerimeter(remainder_portions), remainder_portions.weights);
        // Lane L1 (ruling 1649 Q3): the loop remainder is kept raw by the corrected total:
        // out of the coverage partition's served bins.
        SurfacePostOperator::MoveCoverageLoopRemainder(result.coverage,
                                                       result.loop_remainder);
        // Ruling 1694 (i): the remainders of the conductor-consistency-EXCLUDED patches
        // (global patch indices of the gate's portion record), integrated alone.
        std::set<std::size_t> excluded_patches;
        for (const auto &patches :
             surface_response_op->GetConductorConsistencyPortionRecord().patches)
        {
          excluded_patches.insert(patches.begin(), patches.end());
        }
        std::vector<SurfaceResponseOperator::MaxwellResponse::LoopRemainder>
            excluded_remainders;
        for (const auto &remainder : result.confidence.loop_remainders)
        {
          if (remainder.patch >= 0 &&
              excluded_patches.count(static_cast<std::size_t>(remainder.patch)) > 0)
          {
            excluded_remainders.push_back(remainder);
          }
        }
        if (!excluded_remainders.empty())
        {
          const auto excluded_portions =
              surface_response_op->GetLoopRemainderPortions(excluded_remainders);
          result.loop_remainder_excluded =
              surf_post_op.GetInterfaceWeightedPortionEdgeEnergies(
                  target_interfaces, *E, D_recovered.get(),
                  RemainderPerimeter(excluded_portions), excluded_portions.weights);
        }
      }
    }
    auto RemainderEnergy =
        [](const std::map<int, std::map<std::string, double>> &energies, int target)
    {
      const auto it = energies.find(target);
      double total = 0.0;
      if (it != energies.end())
      {
        for (const auto &[label, energy] : it->second)
        {
          (void)label;
          total += energy;
        }
      }
      return total;
    };
    for (const auto &raw : measurement_cache.interface_eps_i)
    {
      auto &interface = result.interfaces[raw.idx];
      interface.raw_energy = raw.energy;
      interface.corrected_energy = nan;
      interface.corrected_energy_fixed_flux = nan;
      interface.self_consistent_energy = nan;
      interface.trace_closure_spread = nan;
      interface.loss_tangent = raw.tandelta;
      interface.response_target = target_interfaces.count(raw.idx) > 0;
      if (surface_response_postprocess_enabled && !interface.response_target)
      {
        // OI-ZERO-IFACE-NAN (decisions 891 / 922 C): an untargeted interface's corrected
        // energies are its raw energy, as the electrostatic driver carries them (no
        // response applies to it; nothing to close). The confidence gate never reads it:
        // the closure spread is formed over the response's fabricated (target) interfaces
        // and the matched / corner fractions are the identification's.
        interface.corrected_energy = raw.energy;
        interface.corrected_energy_fixed_flux = raw.energy;
        interface.trace_closure_spread = 0.0;
      }
    }
    if (surface_response_postprocess_enabled)
    {
      // Decision 1250: the matched energy share of the fixed-trace shift, accumulated over
      // the target interfaces from the same partition the electric correction uses.
      double shift_coverage_within_radius = 0.0, shift_coverage_kept_raw = 0.0;
      // Lane L1: W and the fabricated energy per target, the coverage cells' inputs.
      std::map<int, double> coverage_within, coverage_fabricated;
      for (const int target : target_interfaces)
      {
        auto interface = result.interfaces.find(target);
        MFEM_VERIFY(interface != result.interfaces.end(),
                    "Maxwell surface response refers to target interface "
                        << target << " which is not configured for postprocessing!");
        auto fabricated = result.confidence.fabricated_surface_energy.find(target);
        MFEM_VERIFY(fabricated != result.confidence.fabricated_surface_energy.end(),
                    "Maxwell surface response produced no fabricated energy for target "
                        << target << "!");
        auto fabricated_fixed_flux =
            result.confidence.fabricated_surface_energy_fixed_flux.find(target);
        MFEM_VERIFY(
            fabricated_fixed_flux !=
                result.confidence.fabricated_surface_energy_fixed_flux.end(),
            "Maxwell surface response produced no fixed-flux fabricated energy for target "
                << target << "!");

        const double radius = surface_response_op->GetMatchingRadius();
        auto outside = std::find_if(measurement_cache.interface_edge_i.begin(),
                                    measurement_cache.interface_edge_i.end(),
                                    [&](const auto &edge)
                                    {
                                      return edge.idx == target &&
                                             std::abs(edge.distance - radius) <=
                                                 1.0e-10 * std::max(edge.distance, radius);
                                    });
        MFEM_VERIFY(
            outside != measurement_cache.interface_edge_i.end(),
            "Maxwell response-corrected target interface "
                << target
                << " requires EdgeDistances containing the coupon matching radius!");
        // EdgeDistances contain the coupon matching radius: the largest configured radius
        // is the coupon's. The corrected energy keeps the raw energy outside R, replaces
        // the modelled within-R energy by the coupon response, and keeps the raw within-R
        // energy of the uncovered requirements and the DomainBoundary claims.
        const double kept_raw = PortionEnergy(result.uncovered, target) +
                                PortionEnergy(result.domain_boundary, target) +
                                PortionEnergy(result.spatial_cluster_priority, target) +
                                PortionEnergy(result.conductor_consistency, target) +
                                RemainderEnergy(result.loop_remainder, target);
        // Ruling 2251: a Region target's box value in place of its window-wide sum (the
        // corrected columns and the coverage; its closure spread stays window-wide).
        const auto box = result.confidence.region_targets.find(target);
        const bool region = box != result.confidence.region_targets.end();
        const double fabricated_energy =
            region ? box->second.fabricated_surface_energy : fabricated->second;
        const double fabricated_energy_fixed_flux =
            region ? box->second.fabricated_surface_energy_fixed_flux
                   : fabricated_fixed_flux->second;
        interface->second.corrected_energy =
            outside->energy_outside + fabricated_energy + kept_raw;
        interface->second.corrected_energy_fixed_flux =
            outside->energy_outside + fabricated_energy_fixed_flux + kept_raw;
        shift_coverage_within_radius +=
            interface->second.raw_energy - outside->energy_outside;
        shift_coverage_kept_raw += kept_raw;
        coverage_within[target] = interface->second.raw_energy - outside->energy_outside;
        coverage_fabricated[target] = fabricated_energy;
        const double closure_scale =
            std::max(std::abs(fabricated->second), std::abs(fabricated_fixed_flux->second));
        if (closure_scale > 0.0)
        {
          interface->second.trace_closure_spread =
              std::abs(fabricated->second - fabricated_fixed_flux->second) / closure_scale;
        }
      }
      result.fixed_trace_shift_coverage =
          FixedTraceShiftCoverage(shift_coverage_within_radius, shift_coverage_kept_raw);
      // Ruling 1738: a configured target no loaded model serves: its W as a served target's
      // (raw - outside at R), nothing fabricated; its corrected values stay its raw ones.
      for (const int target : not_served_interfaces)
      {
        const auto interface = result.interfaces.find(target);
        const double radius = surface_response_op->GetMatchingRadius();
        const auto outside = std::find_if(
            measurement_cache.interface_edge_i.begin(),
            measurement_cache.interface_edge_i.end(),
            [&](const auto &edge)
            {
              return edge.idx == target && std::abs(edge.distance - radius) <=
                                               1.0e-10 * std::max(edge.distance, radius);
            });
        if (interface != result.interfaces.end() &&
            outside != measurement_cache.interface_edge_i.end())
        {
          coverage_within[target] = interface->second.raw_energy - outside->energy_outside;
          coverage_fabricated[target] = 0.0;
        }
      }
      if (Mpi::Root(fem_op->GetComm()))
      {
        result.coverage_measurement =
            RootCoverageMeasurement(result.coverage, coverage_within, coverage_fabricated);
        AddUntargeted(result.coverage_measurement);
      }
    }
    else
    {
      // Ruling 1689 M-6 (ruling 1654 (III) Q2 (b)): a SelfConsistent-only solve evaluates
      // no response on the raw field; until a bitwise proof of an extra raw evaluation and
      // its stated cost exist, its cells are NOT-MEASURED (no partition, no shares).
      if (Mpi::Root(fem_op->GetComm()))
      {
        result.coverage_measurement = NotMeasuredCoverageMeasurement(
            GetInterfaceTypes(&coverage_interfaces), SurfaceResponseCoverageExcitation());
        MarkCoverageTargetsNotServed(result.coverage_measurement,
                                     GetInterfaceTypes(&not_served_interfaces));
        AddUntargeted(result.coverage_measurement);
      }
    }
    // Lane rescensus-product (decision 1817): this measurement's census cells (collective;
    // the root's; a SelfConsistent-only solve has no evaluation-0 energy).
    result.resolution_cells = surface_response_op->MeasureResolution(
        surface_response_postprocess_enabled ? &resolution_sums : nullptr,
        units.Dimensionalize<Units::ValueType::ENERGY>(1.0));
    // CUT-PLAN step 4 (lane v1table): the boxes' own census cells (collective).
    result.region_resolution_cells = surface_response_op->MeasureRegionResolution(
        surface_response_postprocess_enabled ? &resolution_sums : nullptr,
        units.Dimensionalize<Units::ValueType::ENERGY>(1.0));

    if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
    {
      if (surface_response_self_consistent_enabled)
      {
        MFEM_VERIFY(has_surface_response_corrected_field,
                    "Self-consistent surface response mode requires a corrected field!");
        auto &corrected_field = *surface_response_corrected_field;
        // The energies read the per-side corrected flux on a broken flux space (P3-14).
        const GridFunction *corrected_flux =
            !has_surface_response_corrected_flux ? nullptr
            : surface_response_corrected_flux_sides
                ? surface_response_corrected_flux_sides.get()
                : surface_response_corrected_flux.get();

        double capacitor_energy = 0.0;
        for (const auto &[idx, data] : fem_op->GetLumpedPortOp())
        {
          (void)idx;
          if (std::abs(data.C) > 0.0)
          {
            const auto voltage = data.GetVoltage(corrected_field);
            capacitor_energy += TimeAveragedCapacitorEnergy(data.C, voltage);
          }
        }
        const auto corrected_frequency =
            surface_response_corrected_frequency.value_or(measurement_cache.freq);
        SurfaceResponseOperator::MaxwellResponse corrected_response;
        if (region_targets.empty())
        {
          corrected_response = surface_response_op->GetMaxwellResponse(
              corrected_field, corrected_frequency, surface_response_patch_energy_enabled);
        }
        else
        {
          // Ruling 2251: the shares of the corrected field (this column's kept raw terms'
          // field).
          const auto footprints = RegionFootprints(corrected_field, corrected_flux);
          const auto region_shares =
              SurfaceResponseOperator::ComputeRegionPatchShares(footprints);
          corrected_response = surface_response_op->GetMaxwellResponse(
              corrected_field, corrected_frequency, surface_response_patch_energy_enabled,
              nullptr, &region_shares);
          surface_response_op->RecordRegionResponse(
              -1, "SelfConsistent", corrected_response.region_targets,
              corrected_response.fabricated_surface_energy,
              corrected_response.fabricated_surface_energy_fixed_flux,
              units.Dimensionalize<Units::ValueType::ENERGY>(1.0));
          if (surface_response_patch_energy_enabled)
          {
            surface_response_op->WriteRegionShareRows(post_dir, -1, 2, footprints,
                                                      region_shares, units);
          }
        }
        result.self_consistent_confidence = corrected_response;
        result.self_consistent_frequency = corrected_frequency;
        result.self_consistent_mode_overlap =
            surface_response_corrected_mode_overlap.value_or(1.0);
        result.self_consistent_normalization_energy =
            dom_post_op.GetElectricFieldEnergy(corrected_field,
                                               corrected_frequency.real()) +
            capacitor_energy + corrected_response.domain_correction;
        MFEM_VERIFY(result.self_consistent_normalization_energy > 0.0,
                    "Self-consistent Maxwell surface-response normalization energy must "
                    "be positive!");

        for (auto &[index, interface] : result.interfaces)
        {
          interface.self_consistent_energy = surf_post_op.GetInterfaceElectricFieldEnergy(
              index, corrected_field, corrected_frequency.real(), corrected_flux);
        }
        {
          BlockTimer energy_timer(Timer::POSTPRO_RESPONSE_ENERGY);
          if (!surface_response_uncovered.empty())
          {
            result.self_consistent_uncovered =
                surf_post_op.GetInterfaceUncoveredEdgeEnergies(
                    target_interfaces, corrected_field, corrected_flux,
                    surface_response_uncovered);
          }
          if (!surface_response_domain_boundary.empty())
          {
            result.self_consistent_domain_boundary =
                surf_post_op.GetInterfaceUncoveredEdgeEnergies(
                    target_interfaces, corrected_field, corrected_flux,
                    surface_response_domain_boundary);
          }
          if (!surface_response_spatial_cluster_priority.empty())
          {
            result.self_consistent_spatial_cluster_priority =
                surf_post_op.GetInterfaceUncoveredEdgeEnergies(
                    target_interfaces, corrected_field, corrected_flux,
                    surface_response_spatial_cluster_priority);
          }
          if (!conductor_consistency_portions.empty())
          {
            result.self_consistent_conductor_consistency =
                surf_post_op.GetInterfaceUncoveredEdgeEnergies(
                    target_interfaces, corrected_field, corrected_flux,
                    conductor_consistency_portions);
          }
          if (!corrected_response.loop_remainders.empty())
          {
            const auto remainder_portions = surface_response_op->GetLoopRemainderPortions(
                corrected_response.loop_remainders);
            result.self_consistent_loop_remainder =
                surf_post_op.GetInterfaceWeightedPortionEdgeEnergies(
                    target_interfaces, corrected_field, corrected_flux,
                    RemainderPerimeter(remainder_portions), remainder_portions.weights);
          }
        }
        for (const int target : target_interfaces)
        {
          auto fabricated = corrected_response.fabricated_surface_energy.find(target);
          MFEM_VERIFY(fabricated != corrected_response.fabricated_surface_energy.end(),
                      "Self-consistent Maxwell surface response produced no fabricated "
                      "energy for target "
                          << target << "!");
          const auto edge_energies = surf_post_op.GetInterfaceEdgeElectricFieldEnergies(
              target, corrected_field, corrected_flux);
          const double radius = surface_response_op->GetMatchingRadius();
          auto outside = std::find_if(edge_energies.begin(), edge_energies.end(),
                                      [&](const auto &edge)
                                      {
                                        return std::abs(edge.distance - radius) <=
                                               1.0e-10 * std::max(edge.distance, radius);
                                      });
          MFEM_VERIFY(outside != edge_energies.end(),
                      "Self-consistent Maxwell response-corrected target interface "
                          << target
                          << " requires EdgeDistances containing the coupon matching "
                             "radius!");
          // Ruling 2251: a Region target's box value in place of its window-wide sum.
          const auto box = corrected_response.region_targets.find(target);
          result.interfaces.at(target).self_consistent_energy =
              outside->energy_outside +
              (box != corrected_response.region_targets.end()
                   ? box->second.fabricated_surface_energy
                   : fabricated->second) +
              PortionEnergy(result.self_consistent_uncovered, target) +
              PortionEnergy(result.self_consistent_domain_boundary, target) +
              PortionEnergy(result.self_consistent_spatial_cluster_priority, target) +
              PortionEnergy(result.self_consistent_conductor_consistency, target) +
              RemainderEnergy(result.self_consistent_loop_remainder, target);
        }
        result.has_self_consistent = true;
      }
    }

    bool self_consistent_confident =
        result.has_self_consistent &&
        result.self_consistent_confidence.closure_independent_confident;
    if constexpr (solver_t == ProblemType::EIGENMODE)
    {
      self_consistent_confident =
          self_consistent_confident &&
          result.self_consistent_mode_overlap >= minimum_eigenmode_response_overlap;
    }
    if (result.has_postprocessed)
    {
      // R1 (lane v1wordscode): the trace-closure gates are information: ONE line per run.
      if (surface_participation && surface_participation->TakeClosureGapLine())
      {
        Mpi::Print("{}", ParticipationClosureGapLine(
                             result.confidence.maximum_trace_closure_spread));
      }
      // R2: a failed gate of the fixed-trace value is named (number and limit) once per
      // solve; R/rho beyond its limit is an information line.
      const auto gates = FixedTraceValueGates(result.confidence);
      const auto failed = ParticipationGateFlags(gates);
      if (!failed.empty() && !surface_response_warning_printed)
      {
        std::string words;
        for (const auto &word : failed)
        {
          words += (words.empty() ? "" : "; ") + word;
        }
        Mpi::Warning("Maxwell surface response: a gate of the postprocessing-only value "
                     "failed: {} (its rows cannot read OK in surface-participation.csv)\n",
                     words);
        surface_response_warning_printed = true;
      }
      const auto curvature = ParticipationCurvatureInformation(gates);
      if (!curvature.empty() && !surface_response_curvature_line_printed)
      {
        Mpi::Print("Surface response: {} (information, not validated as a verdict)\n",
                   curvature);
        surface_response_curvature_line_printed = true;
      }
    }
    // The developer self-consistent value's Warning (unchanged text), whether or not a
    // fixed-trace estimate exists (CorrectionMode Both folded it into the removed one).
    if (result.has_self_consistent && !self_consistent_confident &&
        !surface_response_self_consistent_warning_printed)
    {
      Mpi::Warning(
          "Self-consistent Maxwell surface-response confidence limits were exceeded: "
          "kR = {:.3e}, response-weighted loop residual = {:.3e}, loop-response "
          "fraction above limit = {:.3e}, matched fraction = {:.6f}, unmodeled corner "
          "fraction = {:.3e}, max R/rho = {:.3e}, library distance = {:.3e}, "
          "boundary-law parameters verified = {:d}, mode overlap = {:.3e}. Corrected "
          "values are reported but should not be treated as validated.\n",
          result.self_consistent_confidence.kR,
          result.self_consistent_confidence.response_weighted_loop_residual,
          result.self_consistent_confidence.loop_response_failure_fraction,
          result.self_consistent_confidence.matched_length_fraction,
          result.self_consistent_confidence.corner_neighborhood_fraction,
          result.self_consistent_confidence.maximum_curvature_ratio,
          result.self_consistent_confidence.maximum_library_distance,
          result.self_consistent_confidence.boundary_law_verified ? 1 : 0,
          result.self_consistent_mode_overlap);
      surface_response_self_consistent_warning_printed = true;
    }
    surface_response_measurement = std::move(result);
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseCorrection(double output_index,
                                                            int excitation) const
{
  // The impedance-metal rule (Record; ruling 2065 (2)): the coverage status this writer
  // prints per interface, for the candidate rows of the same measurement.
  if (impedance_film_rule)
  {
    impedance_record_coverage_status.clear();
  }
  if (!surface_response_measurement || !Mpi::Root(fem_op->GetComm()))
  {
    return;
  }
  // Lane L4 (decision 1829; DESIGN-L4-v2 s2.3 M1-M4): under Coverage.Policy
  // "MarkNotApplied" the corrected columns below print nan where their cell is marked and
  // the value moves to the appended partial column (the column exists only under that
  // policy); under "Warn" every cell and column is printed as before.
  const bool marking = surface_response_op->CoverageMarkNotApplied();
  // M1 (per interface: its Type's cell) and M2 (per measurement: any marked cell).
  static constexpr std::array<const char *, 3> marked_measurement_columns = {
      "domain_corrected", "domain_corrected_fixed_flux", "domain_self_consistent"};
  static constexpr std::array<const char *, 9> marked_interface_columns = {
      "energy_corrected",
      "participation_corrected",
      "quality_corrected",
      "energy_corrected_fixed_flux",
      "participation_corrected_fixed_flux",
      "quality_corrected_fixed_flux",
      "energy_self_consistent",
      "participation_self_consistent",
      "quality_self_consistent"};
  // M3 (surface-response-confidence.csv; per measurement), the columns this run has.
  auto MarkedConfidenceColumns = [this]()
  {
    std::vector<std::string> names;
    if constexpr (solver_t == ProblemType::EIGENMODE)
    {
      names = {"self_consistent_frequency_re", "self_consistent_frequency_im"};
    }
    if (surface_response_op->HasMagneticLeaves())
    {
      for (const char *name :
           {"fixed_trace_frequency_shift", "fixed_trace_corrected_frequency",
            "magnetic_domain_correction", "self_consistent_frequency_magnetic_re"})
      {
        names.push_back(name);
      }
    }
    return names;
  };
  // The v1 default path (decisions 2377 / 2379; CUT-PLAN step 2): the parked columns (the
  // fixed-flux and self-consistent values and the self-consistent confidence) are written
  // only with the developer switch. Their values are still computed, and every other
  // column keeps its name, order and value.
  const bool parked_columns = surface_response_op->DeveloperColumns();
  auto Hidden = [parked_columns](std::string_view name)
  {
    return !parked_columns && (name.find("fixed_flux") != std::string_view::npos ||
                               name.find("self_consistent") != std::string_view::npos);
  };
  auto Insert = [&Hidden](Table &table, const std::string &name, const std::string &header)
  {
    if (!Hidden(name))
    {
      table.insert(name, header);
    }
  };
  auto AppendPartialColumns = [&Hidden](Table &table, const auto &names)
  {
    for (const auto &name : names)
    {
      if (Hidden(name))
      {
        continue;
      }
      const std::string header = table[name].header_text;
      table.insert(fmt::format("{}_partial", name), header + kCoveragePartialColumnSuffix);
    }
  };
  // A marked cell prints nan, its value in the partial column (nan when not marked).
  auto PrintMarked =
      [marking, &Hidden](Table &table, const std::string &name, double value, bool marked)
  {
    if (Hidden(name))
    {
      return;
    }
    if (!marking)
    {
      table[name] << value;
      return;
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    table[name] << (marked ? nan : value);
    table[name + "_partial"] << (marked ? value : nan);
  };
  if (!surface_Q_corrected)
  {
    surface_Q_corrected =
        std::make_unique<TableWithCSVFile>(post_dir / "surface-Q-corrected.csv");
    auto &table = surface_Q_corrected->table;
    table.insert("idx", solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m");
    table.insert("excitation", "exc");
    table.insert("interface", "interface");
    table.insert("domain_raw", "E_norm raw (J)");
    table.insert("domain_corrected", "E_norm corrected (J)");
    Insert(table, "domain_corrected_fixed_flux", "E_norm corrected fixed-flux (J)");
    Insert(table, "domain_self_consistent", "E_norm self-consistent (J)");
    table.insert("energy_raw", "E_surf raw (J)");
    table.insert("participation_raw", "p_surf raw");
    table.insert("quality_raw", "Q_surf raw");
    table.insert("energy_corrected", "E_surf corrected (J)");
    table.insert("participation_corrected", "p_surf corrected");
    table.insert("quality_corrected", "Q_surf corrected");
    Insert(table, "energy_corrected_fixed_flux", "E_surf corrected fixed-flux (J)");
    Insert(table, "participation_corrected_fixed_flux", "p_surf corrected fixed-flux");
    Insert(table, "quality_corrected_fixed_flux", "Q_surf corrected fixed-flux");
    Insert(table, "energy_self_consistent", "E_surf self-consistent (J)");
    Insert(table, "participation_self_consistent", "p_surf self-consistent");
    Insert(table, "quality_self_consistent", "Q_surf self-consistent");
    table.insert("trace_closure_spread", "trace closure spread");
    table.insert("matched_fraction", "matched edge length fraction");
    table.insert("corner_fraction", "unmodeled corner neighborhood fraction");
    // OI-ZERO-IFACE-NAN (decision 922 C-3 (ii)): the "response target" flag column only
    // when a postprocessing interface is not a target (a run whose interfaces are all
    // targets keeps its column set byte for byte).
    const auto &measured = *surface_response_measurement;
    surface_response_untargeted_interface =
        std::any_of(measured.interfaces.begin(), measured.interfaces.end(),
                    [](const auto &entry) { return !entry.second.response_target; });
    if (surface_response_untargeted_interface)
    {
      table.insert("response_target", "response target");
      table["response_target"].print_as_int = true;
    }
    // Lane L1 (DESIGN-v2 s4.3; decision 1636 (1)): the coverage columns, APPENDED (every
    // column above keeps its position, name and value): this interface's Type, W and
    // uncovered share, then its Type's cell (repeated on each of its interfaces).
    table.insert(Column::Text("coverage_type", "coverage Type"));
    table.insert("coverage_within", "W within-R raw (J)");
    table.insert("coverage_uncovered_share", "uncovered raw share of W");
    table.insert("coverage_type_uncovered_share", "Type uncovered raw share of W");
    table.insert("coverage_type_method_gap_share", "Type method-gap raw share of W");
    table.insert("coverage_type_pending_share", "Type pending-model share of W");
    table.insert("coverage_type_factor", "Type covered correction factor");
    table.insert(Column::Text("coverage_status", "coverage status"));
    table.insert(Column::Text("regime_status", "regime status"));
    // Rulings 1689 M-2 / 1694 (i): this interface's loop-remainder terms (J).
    table.insert("coverage_loop_remainder_unserved", "loop remainder unserved (J)");
    table.insert("coverage_loop_remainder_excluded",
                 "loop remainder of excluded patches kept raw twice (J)");
    if (marking)
    {
      AppendPartialColumns(table, marked_measurement_columns);
      AppendPartialColumns(table, marked_interface_columns);
      // Lane L4 round 2 (decision 1914): the explicit marks, last.
      table.insert("coverage_mark_normalization", kCoverageMarkNormalizationColumn);
      table.insert("coverage_mark_interface", kCoverageMarkInterfaceColumn);
      table["coverage_mark_normalization"].print_as_int = true;
      table["coverage_mark_interface"].print_as_int = true;
    }
    table["excitation"].print_as_int = true;
    table["interface"].print_as_int = true;
    if constexpr (solver_t == ProblemType::EIGENMODE ||
                  solver_t == ProblemType::BOUNDARYMODE)
    {
      table["idx"].print_as_int = true;
    }
  }
  if (!surface_response_confidence)
  {
    surface_response_confidence =
        std::make_unique<TableWithCSVFile>(post_dir / "surface-response-confidence.csv");
    auto &table = surface_response_confidence->table;
    table.insert("idx", solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m");
    table.insert("excitation", "exc");
    table.insert("kR", "kR");
    table.insert("loop_residual", "loop residual");
    table.insert("weighted_loop_residual", "response-weighted loop residual");
    table.insert("loop_failure_fraction", "loop-response fraction above limit");
    table.insert("matched_fraction", "matched edge length fraction");
    table.insert("corner_fraction", "unmodeled corner neighborhood fraction");
    table.insert("curvature", "max R/rho");
    table.insert("library_distance", "max library distance");
    table.insert("boundary_law_verified", "boundary-law parameters verified");
    table.insert("trace_closure_spread", "max trace closure spread");
    table.insert("weighted_trace_closure_spread",
                 "response-weighted local trace closure spread");
    table.insert("trace_closure_failure_fraction",
                 "trace-closure response fraction above limit");
    table.insert("confident", "confidence pass");
    Insert(table, "self_consistent_weighted_loop_residual",
           "self-consistent response-weighted loop residual");
    Insert(table, "self_consistent_loop_failure_fraction",
           "self-consistent loop-response fraction above limit");
    Insert(table, "self_consistent_confident", "self-consistent confidence pass");
    table["excitation"].print_as_int = true;
    table["confident"].print_as_int = true;
    table["boundary_law_verified"].print_as_int = true;
    if constexpr (solver_t == ProblemType::EIGENMODE ||
                  solver_t == ProblemType::BOUNDARYMODE)
    {
      table["idx"].print_as_int = true;
    }
    if constexpr (solver_t == ProblemType::EIGENMODE)
    {
      Insert(table, "self_consistent_frequency_re", "Re{f self-consistent} (GHz)");
      Insert(table, "self_consistent_frequency_im", "Im{f self-consistent} (GHz)");
      Insert(table, "self_consistent_mode_overlap", "self-consistent M-overlap");
    }
    // Cap-interior hats (decision 818 R2), the last columns: information, not a gate
    // (decision 814 (1)).
    table.insert("hat_residual", "hat residual");
    table.insert("weighted_hat_residual", "response-weighted hat residual");
    if (surface_response_op->HasMagneticLeaves())
    {
      // The magnetic (inductive) term's columns (DESIGN-v2; decisions 1229 Q1 / Q3, 1235):
      // only when a magnetic leaf was READ (also when every leaf is refused: NaN numerics
      // then), so every other run keeps its column set byte for byte. `fixed-trace
      // frequency shift` is the corrected frequency of record (USER 1221 D6); `magnetic
      // term applied` says whether a non-zero dK was in the corrected operator the
      // self-consistent columns report; the fallback columns are the magnetic image of
      // the loop-fit CSV's withheld correction (decision 955 D6); `fixed-trace shift
      // coverage` is the matched energy share the shift rests on (decision 1250: the shift
      // follows the electric correction's coverage rule, the confidence flags apart).
      table.insert("fixed_trace_frequency_shift", "fixed-trace frequency shift");
      table.insert("fixed_trace_corrected_frequency", "f fixed-trace corrected (GHz)");
      table.insert("fixed_trace_shift_coverage", "fixed-trace shift coverage");
      table.insert("magnetic_domain_correction", "magnetic domain correction (J)");
      table.insert("magnetic_loop_residual", "magnetic loop residual");
      table.insert("magnetic_weighted_loop_residual",
                   "magnetic response-weighted loop residual");
      table.insert("magnetic_loop_failure_fraction",
                   "magnetic loop-response fraction above limit");
      table.insert("magnetic_confident", "magnetic confidence pass");
      table.insert("magnetic_patches", "magnetic patches");
      table.insert("magnetic_excluded_patches", "magnetic patches excluded");
      table.insert("magnetic_fallback_patches", "magnetic fallback patches");
      table.insert("withheld_magnetic_domain_correction",
                   "withheld magnetic domain correction (J)");
      table.insert("magnetic_term_applied", "magnetic term applied");
      Insert(table, "self_consistent_frequency_magnetic_re",
             "Re{f self-consistent (magnetic)} (GHz)");
      table["magnetic_confident"].print_as_int = true;
      table["magnetic_patches"].print_as_int = true;
      table["magnetic_excluded_patches"].print_as_int = true;
      table["magnetic_fallback_patches"].print_as_int = true;
      table["magnetic_term_applied"].print_as_int = true;
    }
    // Lane L1 (DESIGN-v2 s4.3): the worst cell over Types, APPENDED last.
    table.insert("coverage_worst_uncovered_share", "worst uncovered raw share of W");
    table.insert(Column::Text("coverage_worst_status", "worst coverage status"));
    table.insert(Column::Text("coverage_worst_regime", "worst regime status"));
    if (marking)
    {
      // Lane L4 (M3 / M4): the partial columns, then the raw within-R energy the marked
      // cells leave uncorrected over E_norm raw (the exposure of the corrected
      // normalization: every unmarked Type's p / Q in this measurement is built on it).
      AppendPartialColumns(table, MarkedConfidenceColumns());
      table.insert("coverage_marked_uncovered_share",
                   "not-applied uncovered raw share of E_norm");
      // Lane L4 round 2 (decision 1914): the explicit mark of the row's measurement cells.
      table.insert("coverage_mark_measurement", kCoverageMarkMeasurementColumn);
      table["coverage_mark_measurement"].print_as_int = true;
    }
  }

  using VT = Units::ValueType;
  const auto &result = *surface_response_measurement;
  const auto &coverage = result.coverage_measurement;
  const auto coverage_types = GetInterfaceTypes();
  const auto &confidence = result.confidence;
  // M2 / M3: the measurement's whole values are marked when any cell is (fail-closed: a
  // measurement without cells is NOT-MEASURED).
  const bool measurement_marked = marking && coverage.MarksWholeMeasurement();
  surface_response_measurement_marked = measurement_marked;
  for (const auto &[interface_index, interface] : result.interfaces)
  {
    const double p_raw = interface.raw_energy / result.raw_normalization_energy;
    const double p_corrected =
        interface.corrected_energy / result.corrected_normalization_energy;
    const double p_corrected_fixed_flux = interface.corrected_energy_fixed_flux /
                                          result.corrected_normalization_energy_fixed_flux;
    const double q_raw = p_raw == 0.0 || interface.loss_tangent == 0.0
                             ? mfem::infinity()
                             : 1.0 / (p_raw * interface.loss_tangent);
    const double q_corrected = p_corrected == 0.0 || interface.loss_tangent == 0.0
                                   ? mfem::infinity()
                                   : 1.0 / (p_corrected * interface.loss_tangent);
    const double q_corrected_fixed_flux =
        p_corrected_fixed_flux == 0.0 || interface.loss_tangent == 0.0
            ? mfem::infinity()
            : 1.0 / (p_corrected_fixed_flux * interface.loss_tangent);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double p_self_consistent =
        result.has_self_consistent
            ? interface.self_consistent_energy / result.self_consistent_normalization_energy
            : nan;
    const double q_self_consistent =
        !result.has_self_consistent
            ? nan
            : (p_self_consistent == 0.0 || interface.loss_tangent == 0.0
                   ? mfem::infinity()
                   : 1.0 / (p_self_consistent * interface.loss_tangent));
    const auto matched_fraction =
        confidence.matched_length_fraction_by_interface.find(interface_index);
    const auto corner_fraction =
        confidence.corner_neighborhood_fraction_by_interface.find(interface_index);
    auto &table = surface_Q_corrected->table;
    // M1: a coverage interface (a target, or a configured target no model serves) of a
    // marked Type (its Type's cell; a target without a cell reads NOT-MEASURED: marked).
    const auto marked_type = coverage_types.find(interface_index);
    const CoverageCell *marked_cell = marked_type != coverage_types.end()
                                          ? coverage.FindCell(marked_type->second)
                                          : nullptr;
    const bool interface_marked =
        marking &&
        (interface.response_target || coverage.not_served.count(interface_index) > 0) &&
        (!marked_cell || coverage.IsTypeMarked(marked_type->second));
    table["idx"] << output_index;
    table["excitation"] << excitation;
    table["interface"] << interface_index;
    table["domain_raw"] << units.Dimensionalize<VT::ENERGY>(
        result.raw_normalization_energy);
    PrintMarked(table, "domain_corrected",
                units.Dimensionalize<VT::ENERGY>(result.corrected_normalization_energy),
                measurement_marked);
    PrintMarked(
        table, "domain_corrected_fixed_flux",
        units.Dimensionalize<VT::ENERGY>(result.corrected_normalization_energy_fixed_flux),
        measurement_marked);
    PrintMarked(
        table, "domain_self_consistent",
        result.has_self_consistent
            ? units.Dimensionalize<VT::ENERGY>(result.self_consistent_normalization_energy)
            : nan,
        measurement_marked);
    table["energy_raw"] << units.Dimensionalize<VT::ENERGY>(interface.raw_energy);
    table["participation_raw"] << p_raw;
    table["quality_raw"] << q_raw;
    PrintMarked(table, "energy_corrected",
                units.Dimensionalize<VT::ENERGY>(interface.corrected_energy),
                interface_marked);
    PrintMarked(table, "participation_corrected", p_corrected, interface_marked);
    PrintMarked(table, "quality_corrected", q_corrected, interface_marked);
    PrintMarked(table, "energy_corrected_fixed_flux",
                units.Dimensionalize<VT::ENERGY>(interface.corrected_energy_fixed_flux),
                interface_marked);
    PrintMarked(table, "participation_corrected_fixed_flux", p_corrected_fixed_flux,
                interface_marked);
    PrintMarked(table, "quality_corrected_fixed_flux", q_corrected_fixed_flux,
                interface_marked);
    PrintMarked(table, "energy_self_consistent",
                result.has_self_consistent
                    ? units.Dimensionalize<VT::ENERGY>(interface.self_consistent_energy)
                    : nan,
                interface_marked);
    PrintMarked(table, "participation_self_consistent", p_self_consistent,
                interface_marked);
    PrintMarked(table, "quality_self_consistent", q_self_consistent, interface_marked);
    table["trace_closure_spread"] << interface.trace_closure_spread;
    // An untargeted interface (922 C-2): nothing is matched or modelled there, 0 / 0.
    const bool untargeted = result.has_postprocessed && !interface.response_target;
    table["matched_fraction"]
        << (matched_fraction != confidence.matched_length_fraction_by_interface.end()
                ? matched_fraction->second
                : (untargeted ? 0.0 : nan));
    table["corner_fraction"]
        << (corner_fraction != confidence.corner_neighborhood_fraction_by_interface.end()
                ? corner_fraction->second
                : (untargeted ? 0.0 : nan));
    if (surface_response_untargeted_interface)
    {
      table["response_target"] << (interface.response_target ? 1.0 : 0.0);
    }
    {
      // Lane L1: an untargeted interface is in no Type (NOT-TARGET); a target of an
      // unmeasured cell reads its cell's NOT-MEASURED row.
      const auto type = coverage_types.find(interface_index);
      table["coverage_type"] << (type != coverage_types.end() ? type->second : "Default");
      const auto summary = coverage.interfaces.find(interface_index);
      const CoverageCell *cell =
          type != coverage_types.end() ? coverage.FindCell(type->second) : nullptr;
      std::string coverage_status;
      // Ruling 1738: a configured target no loaded model serves is a coverage interface
      // (its W, its uncovered share, its Type's TARGET-NOT-SERVED cell), not NOT-TARGET.
      if (!interface.response_target && coverage.not_served.count(interface_index) == 0)
      {
        // Ruling 1694 (A): no target = no correction radius = an empty within-R region
        // (W = 0); the shares and the factor nan; its raw energy stays in E_surf raw.
        table["coverage_within"] << 0.0;
        table["coverage_uncovered_share"] << nan;
        table["coverage_type_uncovered_share"] << nan;
        table["coverage_type_method_gap_share"] << nan;
        table["coverage_type_pending_share"] << nan;
        table["coverage_type_factor"] << nan;
        coverage_status = CoverageStatusName(CoverageStatus::NOT_TARGET);
        table["coverage_status"] << coverage_status;
        table["regime_status"] << std::string(RegimeStatusName(RegimeStatus::NO_MODEL));
        table["coverage_loop_remainder_unserved"] << 0.0;
        table["coverage_loop_remainder_excluded"] << 0.0;
      }
      else if (!cell)
      {
        table["coverage_within"] << nan;
        table["coverage_uncovered_share"] << nan;
        table["coverage_type_uncovered_share"] << nan;
        table["coverage_type_method_gap_share"] << nan;
        table["coverage_type_pending_share"] << nan;
        table["coverage_type_factor"] << nan;
        coverage_status = CoverageStatusName(CoverageStatus::NOT_MEASURED);
        table["coverage_status"] << coverage_status;
        table["regime_status"] << std::string(RegimeStatusName(RegimeStatus::NO_MODEL));
        table["coverage_loop_remainder_unserved"] << nan;
        table["coverage_loop_remainder_excluded"] << nan;
      }
      else
      {
        const bool measured = summary != coverage.interfaces.end();
        const double within = measured ? summary->second.within : nan;
        table["coverage_within"] << units.Dimensionalize<VT::ENERGY>(within);
        table["coverage_uncovered_share"]
            << (measured && within > 0.0 ? (within - summary->second.served) / within
                                         : nan);
        table["coverage_type_uncovered_share"] << cell->uncovered_share;
        table["coverage_type_method_gap_share"] << cell->method_gap_share;
        table["coverage_type_pending_share"] << cell->pending_share;
        table["coverage_type_factor"] << cell->factor;
        coverage_status = CoverageStatusName(cell->status);
        table["coverage_status"] << coverage_status;
        table["regime_status"] << std::string(RegimeStatusName(cell->regime));
        table["coverage_loop_remainder_unserved"]
            << (measured ? units.Dimensionalize<VT::ENERGY>(
                               summary->second.loop_remainder_unserved)
                         : nan);
        table["coverage_loop_remainder_excluded"]
            << (measured ? units.Dimensionalize<VT::ENERGY>(
                               summary->second.loop_remainder_excluded)
                         : nan);
      }
      if (impedance_film_rule)
      {
        impedance_record_coverage_status[interface_index] = coverage_status;
      }
    }
    if (marking)
    {
      table["coverage_mark_normalization"] << (measurement_marked ? 1.0 : 0.0);
      table["coverage_mark_interface"] << (interface_marked ? 1.0 : 0.0);
    }
  }
  surface_Q_corrected->WriteFullTableTrunc();

  auto &table = surface_response_confidence->table;
  table["idx"] << output_index;
  table["excitation"] << excitation;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  table["kR"] << (result.has_postprocessed ? confidence.kR : nan);
  table["loop_residual"] << (result.has_postprocessed ? confidence.loop_residual : nan);
  table["weighted_loop_residual"]
      << (result.has_postprocessed ? confidence.response_weighted_loop_residual : nan);
  table["loop_failure_fraction"]
      << (result.has_postprocessed ? confidence.loop_response_failure_fraction : nan);
  table["matched_fraction"] << (result.has_postprocessed
                                    ? confidence.matched_length_fraction
                                    : nan);
  table["corner_fraction"] << (result.has_postprocessed
                                   ? confidence.corner_neighborhood_fraction
                                   : nan);
  table["curvature"] << (result.has_postprocessed ? confidence.maximum_curvature_ratio
                                                  : nan);
  table["library_distance"] << (result.has_postprocessed
                                    ? confidence.maximum_library_distance
                                    : nan);
  table["boundary_law_verified"]
      << (result.has_postprocessed ? (confidence.boundary_law_verified ? 1.0 : 0.0) : nan);
  table["trace_closure_spread"]
      << (result.has_postprocessed ? confidence.maximum_trace_closure_spread : nan);
  table["weighted_trace_closure_spread"]
      << (result.has_postprocessed ? confidence.response_weighted_trace_closure_spread
                                   : nan);
  table["trace_closure_failure_fraction"]
      << (result.has_postprocessed ? confidence.trace_closure_response_failure_fraction
                                   : nan);
  table["confident"] << (result.has_postprocessed ? (confidence.confident ? 1.0 : 0.0)
                                                  : nan);
  if (parked_columns)
  {
    table["self_consistent_weighted_loop_residual"]
        << (result.has_self_consistent
                ? result.self_consistent_confidence.response_weighted_loop_residual
                : nan);
    table["self_consistent_loop_failure_fraction"]
        << (result.has_self_consistent
                ? result.self_consistent_confidence.loop_response_failure_fraction
                : nan);
  }
  bool self_consistent_confident =
      result.has_self_consistent &&
      result.self_consistent_confidence.closure_independent_confident;
  if constexpr (solver_t == ProblemType::EIGENMODE)
  {
    self_consistent_confident =
        self_consistent_confident &&
        result.self_consistent_mode_overlap >= minimum_eigenmode_response_overlap;
    PrintMarked(table, "self_consistent_frequency_re",
                result.has_self_consistent ? units.Dimensionalize<VT::FREQUENCY>(
                                                 result.self_consistent_frequency.real()) /
                                                 (2 * M_PI)
                                           : nan,
                measurement_marked);
    PrintMarked(table, "self_consistent_frequency_im",
                result.has_self_consistent ? units.Dimensionalize<VT::FREQUENCY>(
                                                 result.self_consistent_frequency.imag()) /
                                                 (2 * M_PI)
                                           : nan,
                measurement_marked);
    if (parked_columns)
    {
      table["self_consistent_mode_overlap"]
          << (result.has_self_consistent ? result.self_consistent_mode_overlap : nan);
    }
  }
  if (parked_columns)
  {
    table["self_consistent_confident"]
        << (result.has_self_consistent ? (self_consistent_confident ? 1.0 : 0.0) : nan);
  }
  table["hat_residual"] << (result.has_postprocessed ? confidence.hat_residual : nan);
  table["weighted_hat_residual"]
      << (result.has_postprocessed ? confidence.response_weighted_hat_residual : nan);
  if (surface_response_op->HasMagneticLeaves())
  {
    const bool magnetic = result.has_postprocessed && confidence.has_magnetic;
    const double shift = result.fixed_trace_frequency_shift;
    // The raw frequency of this row in GHz (the driven sweep's frequency, the mode's).
    const double frequency_GHz =
        units.Dimensionalize<VT::FREQUENCY>(measurement_cache.freq.real()) / (2 * M_PI);
    PrintMarked(table, "fixed_trace_frequency_shift", magnetic ? shift : nan,
                measurement_marked);
    PrintMarked(table, "fixed_trace_corrected_frequency",
                magnetic && std::isfinite(shift) ? frequency_GHz * (1.0 + shift) : nan,
                measurement_marked);
    // Decision 1250: the matched energy share the shift rests on (1 at full coverage).
    table["fixed_trace_shift_coverage"]
        << (magnetic ? result.fixed_trace_shift_coverage : nan);
    PrintMarked(
        table, "magnetic_domain_correction",
        magnetic ? units.Dimensionalize<VT::ENERGY>(confidence.magnetic_domain_correction)
                 : nan,
        measurement_marked);
    table["magnetic_loop_residual"] << (magnetic ? confidence.magnetic_loop_residual : nan);
    table["magnetic_weighted_loop_residual"]
        << (magnetic ? confidence.magnetic_weighted_loop_residual : nan);
    table["magnetic_loop_failure_fraction"]
        << (magnetic ? confidence.magnetic_loop_response_failure_fraction : nan);
    table["magnetic_confident"]
        << (magnetic ? (confidence.magnetic_confident ? 1.0 : 0.0) : nan);
    table["magnetic_patches"] << (magnetic
                                      ? static_cast<double>(confidence.magnetic_patch_count)
                                      : nan);
    table["magnetic_excluded_patches"]
        << (magnetic ? static_cast<double>(confidence.magnetic_excluded_patch_count) : nan);
    table["magnetic_fallback_patches"]
        << (magnetic ? static_cast<double>(confidence.magnetic_fallback_patch_count) : nan);
    table["withheld_magnetic_domain_correction"]
        << (magnetic ? units.Dimensionalize<VT::ENERGY>(
                           confidence.loop_fallback_magnetic_domain_correction)
                     : nan);
    // The self-consistent columns above report the corrected operator AS CONFIGURED
    // (decision 1229 Q1 (ii)): 1 when it carried a NON-ZERO dK, i.e. a patch carries the
    // magnetic term after the dual gate's exclusions (decision 1235; `magnetic patches`
    // counts the carrying patches, the excluded ones are counted apart).
    table["magnetic_term_applied"]
        << (result.has_self_consistent
                ? (magnetic && confidence.magnetic_patch_count > 0 ? 1.0 : 0.0)
                : nan);
    PrintMarked(
        table, "self_consistent_frequency_magnetic_re",
        result.has_self_consistent && magnetic && confidence.magnetic_patch_count > 0
            ? units.Dimensionalize<VT::FREQUENCY>(result.self_consistent_frequency.real()) /
                  (2 * M_PI)
            : nan,
        measurement_marked);
  }
  {
    // Lane L1: the worst cell over Types (the largest finite uncovered share; the worst
    // statuses by CoverageStatusRank / RegimeStatusRank).
    double worst_share = nan;
    for (const auto &cell : coverage.cells)
    {
      if (std::isfinite(cell.uncovered_share) && !(cell.uncovered_share <= worst_share))
      {
        worst_share = cell.uncovered_share;
      }
    }
    const auto *worst_status = coverage.WorstCoverageCell();
    const auto *worst_regime = coverage.WorstRegimeCell();
    table["coverage_worst_uncovered_share"] << worst_share;
    table["coverage_worst_status"]
        << std::string(worst_status ? CoverageStatusName(worst_status->status)
                                    : CoverageStatusName(CoverageStatus::NOT_MEASURED));
    table["coverage_worst_regime"]
        << std::string(worst_regime ? RegimeStatusName(worst_regime->regime)
                                    : RegimeStatusName(RegimeStatus::NO_MODEL));
    if (marking)
    {
      table["coverage_marked_uncovered_share"]
          << coverage.MarkedUncoveredEnergy() / result.raw_normalization_energy;
      table["coverage_mark_measurement"] << (measurement_marked ? 1.0 : 0.0);
    }
  }
  surface_response_confidence->WriteFullTableTrunc();
  if (surface_response_op->HasMagneticLeaves())
  {
    // COL-1 (R-MAG-14): the per-model energy rows of this measurement (the raw field's
    // postprocessing; models in model-index order as the model contributions).
    if (result.has_postprocessed && confidence.has_magnetic)
    {
      const double frequency_GHz =
          units.Dimensionalize<VT::FREQUENCY>(measurement_cache.freq.real()) / (2 * M_PI);
      const int source = solver_t == ProblemType::DRIVEN
                             ? excitation
                             : static_cast<int>(std::lround(output_index));
      for (std::size_t m = 0; m < confidence.model_contributions.size() &&
                              m < confidence.model_magnetic_domain_corrections.size() &&
                              m < confidence.model_magnetic_thin_energies.size();
           m++)
      {
        if (confidence.model_magnetic_thin_energies[m] == 0.0 &&
            confidence.model_magnetic_domain_corrections[m] == 0.0)
        {
          continue;  // a model without the term (no leaf, or no patch carrying it)
        }
        surface_response_magnetic_energy_rows.push_back(
            {confidence.model_contributions[m].model, source, frequency_GHz,
             units.Dimensionalize<VT::ENERGY>(
                 confidence.model_magnetic_domain_corrections[m]),
             units.Dimensionalize<VT::ENERGY>(confidence.model_magnetic_thin_energies[m])});
      }
    }
    PrintSurfaceResponseMagnetic();
  }
  PrintSurfaceResponseModelEnergies(output_index, excitation);
  if (surface_response_patch_energy_enabled)
  {
    PrintSurfaceResponsePatchEnergies(output_index, excitation);
  }
  PrintSurfaceResponsePortionEnergies(output_index, excitation);
  PrintSurfaceResponseModelRawEnergies(output_index, excitation);
  PrintSurfaceResponseExclusionEnergies(output_index, excitation);
  PrintSurfaceResponseUncoveredFeatureEnergies(output_index, excitation);
  PrintSurfaceResponseLoopFit(output_index, excitation);
  PrintSurfaceResponseCoverage(output_index, excitation);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::AddSurfaceParticipationRows(int point, double frequency,
                                                         int excitation) const
{
  if (!surface_participation || !surface_response_op || !Mpi::Root(fem_op->GetComm()))
  {
    return;
  }
  const auto types = GetInterfaceTypes();
  std::set<int> indices;
  for (const auto &[index, type] : types)
  {
    (void)type;
    indices.insert(index);
  }
  const auto regions = surf_post_op.GetRegionInterfaces(indices);
  // An eigenmode's join fingerprint beside its participations: the |EPR| of its lumped
  // ports (0 without an inductance; the EPR's sign follows the eigenvector's phase).
  std::map<int, double> mode_ports;
  if constexpr (solver_t == ProblemType::EIGENMODE)
  {
    for (const auto &[index, vi] : measurement_cache.lumped_port_vi)
    {
      mode_ports[index] = std::abs(vi.inductive_energy_participation.value_or(0.0));
    }
  }
  // CUT-PLAN step 3: the impedance-metal rule's words of every row, from the root's feature
  // rows (a Type's value sums every feature of the run).
  bool sheet_served = false, sheet_not_served = false;
  if (surface_response_op->GetImpedanceApplyRule())
  {
    const auto counts =
        CountImpedanceApplyFeatures(surface_response_op->GetImpedanceLawFeatures());
    sheet_served = counts.corrected > 0;
    sheet_not_served = counts.not_served > 0;
  }
  const auto mismatch_interfaces =
      library_mismatch ? LibraryMismatchInterfaces(*library_mismatch) : std::set<int>{};
  const auto mismatch_types =
      library_mismatch ? LibraryMismatchTypes(*library_mismatch) : std::set<std::string>{};
  auto NewRow = [&](int interface)
  {
    SurfaceParticipationRow row;
    row.point = point;
    row.frequency = frequency;
    row.excitation = excitation;
    row.interface = interface;
    const auto type = types.find(interface);
    row.type = type != types.end() ? type->second : std::string("Default");
    row.region = regions.count(interface) > 0;
    row.mode_ports = mode_ports;
    row.sheet_served = sheet_served;
    row.sheet_not_served = sheet_not_served;
    row.library_mismatch =
        library_mismatch && LibraryMismatchActsOn(mismatch_interfaces, mismatch_types,
                                                  interface, row.type, row.region);
    return row;
  };
  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (!surface_response_measurement)
  {
    // A RawFallback run corrects nothing: the raw rows of surface-Q.csv, named.
    if (!surface_response_op->IsRawFallback())
    {
      return;
    }
    std::string classes;
    for (const auto &fallback : surface_response_op->GetGeometryFallbacks())
    {
      if (fallback.what == "run" && classes.find(fallback.cls) == std::string::npos)
      {
        classes += (classes.empty() ? "" : "+") + fallback.cls;
      }
    }
    for (const auto &raw : measurement_cache.interface_eps_i)
    {
      auto row = NewRow(raw.idx);
      row.p_raw = raw.energy_participation;
      row.q_raw = raw.quality_factor;
      row.p_corrected = row.q_corrected = nan;
      row.reason = "RawFallback" + (classes.empty() ? std::string() : ": " + classes);
      surface_participation->AddRow(std::move(row));
    }
    return;
  }
  // The values of PrintSurfaceResponseCorrection (the same expressions: the same doubles as
  // surface-Q-corrected.csv); the verdicts of the row's cells.
  const auto &result = *surface_response_measurement;
  const auto &coverage = result.coverage_measurement;
  const bool marking = surface_response_op->CoverageMarkNotApplied();
  const std::string confidence =
      result.has_postprocessed ? (result.confidence.confident ? "pass" : "fail") : "none";
  auto Quality = [](double participation, double loss_tangent)
  {
    return participation == 0.0 || loss_tangent == 0.0
               ? mfem::infinity()
               : 1.0 / (participation * loss_tangent);
  };
  for (const auto &[interface_index, interface] : result.interfaces)
  {
    auto row = NewRow(interface_index);
    row.p_raw = interface.raw_energy / result.raw_normalization_energy;
    row.p_corrected = interface.corrected_energy / result.corrected_normalization_energy;
    row.q_raw = Quality(row.p_raw, interface.loss_tangent);
    row.q_corrected = Quality(row.p_corrected, interface.loss_tangent);
    row.confidence = confidence;
    if (result.has_postprocessed)
    {
      row.gates = FixedTraceValueGates(result.confidence);
    }
    if (!interface.response_target && coverage.not_served.count(interface_index) == 0)
    {
      SetParticipationNotTarget(row);
      surface_participation->AddRow(std::move(row));
      continue;
    }
    const CoverageCell *type_cell = coverage.FindCell(row.type);
    if (row.region)
    {
      const auto own = coverage.interface_cells.find(interface_index);
      SetParticipationCoverage(row, own != coverage.interface_cells.end() ? &own->second
                                                                          : nullptr);
      const auto census = result.region_resolution_cells.find(interface_index);
      SetParticipationResolution(
          row, census != result.region_resolution_cells.end() ? &census->second : nullptr);
    }
    else
    {
      SetParticipationCoverage(row, type_cell);
      SetParticipationResolution(
          row, FindParticipationCensusCell(result.resolution_cells, row.type));
    }
    row.marked = marking && (!type_cell || coverage.IsTypeMarked(row.type));
    if (!result.has_postprocessed)
    {
      row.reason = "no fixed-trace evaluation (developer SelfConsistent)";
    }
    surface_participation->AddRow(std::move(row));
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseMagnetic() const
{
  // surface-response-magnetic.csv (DESIGN-v2 section 3; decision 1229 Q4), root only,
  // rewritten whole at every print: one "model" row per loaded model (the leaf's verdict)
  // and one "gate" row per dual R0-a reading so far (global patch order within a source).
  if (!surface_response_op || !surface_response_op->HasMagneticLeaves() ||
      !Mpi::Root(fem_op->GetComm()))
  {
    return;
  }
  const auto path = post_dir / "surface-response-magnetic.csv";
  // OI-MAGNETIC-CSV-WRITE-THROUGH-LINK (fix round P4 re-freeze; decision 1368; the
  // OI-ADAPT-SAVEMESH-OVERWRITE form): SaveIteration leaves a symlink at this path into the
  // archived iteration folder; truncating through it would overwrite the archived table
  // and leave no real top-level file. Remove the link first, then write a real file.
  mesh::RemoveSymlinkBeforeWrite(path);
  WriteOutputFile(
      path,
      [&](std::ostream &output)
      {
        // Phase 3 (a) COL-1 (R-MAG-14): two trailing columns + one "energy" row per model
        // carrying the term, per source and frequency / mode (the model's applied magnetic
        // domain correction and its within-R magnetic thin energy, J); the model and gate
        // rows leave them empty.
        output
            << "kind,model,name,status,rule,psd ratio,negative eigenvalues,same-mesh "
               "deviation,patches,patch,source,f (GHz),max ratio,excluded,reason,magnetic "
               "domain correction (J),magnetic thin energy (J)\n";
        auto Quote = [](const std::string &text)
        {
          std::string quoted = "\"";
          for (const char c : text)
          {
            quoted += c == '"' ? std::string("\"\"") : std::string(1, c);
          }
          return quoted + "\"";
        };
        for (const auto &record : surface_response_op->GetMagneticModelRecords())
        {
          output << fmt::format(
              "model,{},{},{},{},{:.6e},{},{:.6e},{},,,,,,{},,\n", record.model,
              Quote(record.name), record.status, record.rule, record.psd_ratio,
              record.negative_eigenvalue_count, record.same_mesh_deviation, record.patches,
              Quote(record.reason));
        }
        for (const auto &record : surface_response_op->GetMagneticGateRecords())
        {
          output << fmt::format("gate,{},,,,,,,,{},{},{:.8e},{:.6e},{},,,\n", record.model,
                                record.patch, record.source, record.frequency,
                                record.max_ratio, record.excluded ? 1 : 0);
        }
        for (const auto &row : surface_response_magnetic_energy_rows)
        {
          output << fmt::format("energy,{},,,,,,,,,{},{:.8e},,,,{:.15e},{:.15e}\n",
                                row.model, row.source, row.frequency_GHz,
                                row.domain_correction, row.thin_energy);
        }
      });
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseExclusionEnergies(double output_index,
                                                                   int excitation) const
{
  // OI-COVERAGE-EXCLUSION-ENERGY (idfix DESIGN section 8; decisions 1064 (2) / 1074). Root
  // only (the caller returns on the other ranks). A plain text table (the class and type
  // columns are text): rows = the Maxwell key (f (GHz) / m), exc, class, type, the class's
  // portions and summed length (m) over every type, the raw field's within-R energy of the
  // class on the type's target interfaces (J), the type's interface raw energy (J) and the
  // share; rows accumulate over the prints like the other Maxwell tables. The electrostatic
  // driver writes the same columns with the `source` key.
  using VT = Units::ValueType;
  const auto &result = *surface_response_measurement;
  if (result.exclusion_energy_partition.empty())
  {
    return;
  }
  const auto path = post_dir / "surface-response-exclusion-energy.csv";
  if (!surface_response_exclusion_energy_started)
  {
    surface_response_exclusion_energy_started = true;
    // OI-ES-EXCLUSION-CSV-SYMLINK-OVERWRITE (fix round P2): a previous adaptive iteration's
    // SaveIteration left a symlink here into its archive folder; truncating through it
    // would overwrite the archived table and leave no real top-level file (the loop-fit
    // writer's form: remove first, then write a real file).
    fs::remove(path);
    WriteOutputFile(path,
                    [&](std::ostream &output)
                    {
                      output << (solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m")
                             << ",exc,class,type,class portions,class length (m),raw "
                                "energy (J),interface raw "
                                "energy (J),share\n";
                    });
  }
  const auto &types = surface_response_op->GetGeometryFallbackInterfaceTypes();
  auto TypeName = [&](int interface)
  {
    const auto type = types.find(interface);
    return type == types.end() ? std::string("Default") : ToString(type->second);
  };
  std::map<std::string, double> interface_raw_by_type;
  std::map<std::string, std::map<std::string, double>> excluded_by_class_type;
  for (const auto &[interface, partition] : result.exclusion_energy_partition)
  {
    const std::string name = TypeName(interface);
    const auto data = result.interfaces.find(interface);
    interface_raw_by_type[name] +=
        data != result.interfaces.end() ? data->second.raw_energy : 0.0;
    for (const auto &[cls, energy] : partition)
    {
      excluded_by_class_type[cls][name] += energy;
    }
  }
  std::map<std::string, std::pair<int, double>> portions_by_class;
  for (const auto &portion : surface_response_exclusion_energy)
  {
    double length2 = 0.0;
    for (int d = 0; d < 3; d++)
    {
      length2 += (portion.p1[d] - portion.p0[d]) * (portion.p1[d] - portion.p0[d]);
    }
    for (const std::string &key : {portion.type, std::string("Total")})
    {
      auto &[count, length] = portions_by_class[key];
      count++;
      length += std::sqrt(length2);
    }
  }
  WriteOutputFile(
      path,
      [&](std::ostream &output)
      {
        for (const auto &[cls, by_type] : excluded_by_class_type)
        {
          const auto [count, length] = portions_by_class[cls];
          for (const auto &[name, energy] : by_type)
          {
            const double interface_raw = interface_raw_by_type[name];
            if constexpr (solver_t == ProblemType::DRIVEN)
            {
              output << fmt::format("{:.8e},{}", output_index, excitation);
            }
            else
            {
              output << fmt::format("{},{}", static_cast<int>(std::lround(output_index)),
                                    excitation);
            }
            output << fmt::format(
                ",{},{},{},{},{},{},{}\n", cls, name, count,
                CsvNumber(units.Dimensionalize<VT::LENGTH>(length)),
                CsvNumber(units.Dimensionalize<VT::ENERGY>(energy)),
                CsvNumber(units.Dimensionalize<VT::ENERGY>(interface_raw)),
                CsvNumber(interface_raw > 0.0 ? energy / interface_raw : 0.0));
          }
        }
      },
      std::ios::app);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseUncoveredFeatureEnergies(
    double output_index, int excitation) const
{
  // Diagnostics.UncoveredFeatureEnergy (lane designc-miss, decision 1567 (b); diagnostic
  // only). Root only (the caller returns on the other ranks). A plain text table (the type
  // and features columns are text): rows = the Maxwell key (f (GHz) / m), exc, the
  // uncovered requirement's type, its feature label (an identification feature id, or the
  // '+'-joined ids where portions of several features cover one perimeter piece), the
  // label's portions, their summed length and bounding box (m), then per target interface
  // the raw field's within-R energy (J) whose nearest perimeter foot lies on the label's
  // pieces. Per (type, interface) the rows sum to the raw-field rows (evaluations 0 and 1)
  // of surface-response-uncovered-energy.csv. The file is removed at the first print
  // whatever the option (a stale table of an earlier run never reads as this run's).
  using VT = Units::ValueType;
  const auto path = post_dir / "surface-response-uncovered-feature-energy.csv";
  const bool first_print = !surface_response_uncovered_feature_started;
  if (first_print)
  {
    fs::remove(path);
    surface_response_uncovered_feature_started = true;
  }
  const auto &result = *surface_response_measurement;
  if (result.uncovered_feature.empty())
  {
    return;
  }
  const auto target_interfaces = surface_response_op->GetTargetInterfaces();
  if (first_print || !fs::exists(path))
  {
    WriteOutputFile(path,
                    [&](std::ostream &output)
                    {
                      output << (solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m")
                             << ",exc,type,features,portions,length (m),x min (m),y min "
                                "(m),z min (m),x max "
                                "(m),y max (m),z max (m)";
                      for (const int interface : target_interfaces)
                      {
                        output << fmt::format(",uncovered raw energy[{}] (J)", interface);
                      }
                      output << '\n';
                    });
  }
  // The portions per (type, feature): count, length and bounding box.
  struct PortionSummary
  {
    int portions = 0;
    double length = 0.0;
    std::array<double, 3> min{}, max{};
  };
  std::map<std::pair<std::string, int>, PortionSummary> summaries;
  for (const auto &portion : surface_response_uncovered)
  {
    auto &summary = summaries[{portion.type, portion.feature}];
    const bool first = summary.portions == 0;
    double length2 = 0.0;
    for (int d = 0; d < 3; d++)
    {
      length2 += (portion.p1[d] - portion.p0[d]) * (portion.p1[d] - portion.p0[d]);
      const double low = std::min(portion.p0[d], portion.p1[d]);
      const double high = std::max(portion.p0[d], portion.p1[d]);
      summary.min[d] = first ? low : std::min(summary.min[d], low);
      summary.max[d] = first ? high : std::max(summary.max[d], high);
    }
    summary.portions++;
    summary.length += std::sqrt(length2);
  }
  std::set<std::pair<std::string, std::string>> keys;
  for (const auto &[interface, energies] : result.uncovered_feature)
  {
    (void)interface;
    for (const auto &[key, energy] : energies)
    {
      (void)energy;
      keys.insert(key);
    }
  }
  WriteOutputFile(
      path,
      [&](std::ostream &output)
      {
        for (const auto &key : keys)
        {
          const auto &[type, label] = key;
          PortionSummary label_summary;
          std::size_t begin = 0;
          while (begin <= label.size())
          {
            const auto end = label.find('+', begin);
            const int feature = std::stoi(label.substr(
                begin, end == std::string::npos ? std::string::npos : end - begin));
            const auto summary = summaries.find({type, feature});
            MFEM_VERIFY(summary != summaries.end(), "Uncovered feature label \""
                                                        << label << "\" of type " << type
                                                        << " names no uncovered portion!");
            for (int d = 0; d < 3; d++)
            {
              label_summary.min[d] =
                  label_summary.portions == 0
                      ? summary->second.min[d]
                      : std::min(label_summary.min[d], summary->second.min[d]);
              label_summary.max[d] =
                  label_summary.portions == 0
                      ? summary->second.max[d]
                      : std::max(label_summary.max[d], summary->second.max[d]);
            }
            label_summary.portions += summary->second.portions;
            label_summary.length += summary->second.length;
            if (end == std::string::npos)
            {
              break;
            }
            begin = end + 1;
          }
          if constexpr (solver_t == ProblemType::DRIVEN)
          {
            output << fmt::format("{:.8e},{}", output_index, excitation);
          }
          else
          {
            output << fmt::format("{},{}", static_cast<int>(std::lround(output_index)),
                                  excitation);
          }
          output << fmt::format(
              ",{},{},{},{}", type, label, label_summary.portions,
              CsvNumber(units.Dimensionalize<VT::LENGTH>(label_summary.length)));
          for (const auto &bound : {label_summary.min, label_summary.max})
          {
            for (int d = 0; d < 3; d++)
            {
              output << "," << CsvNumber(units.Dimensionalize<VT::LENGTH>(bound[d]));
            }
          }
          for (const int interface : target_interfaces)
          {
            double energy = 0.0;
            const auto energies = result.uncovered_feature.find(interface);
            if (energies != result.uncovered_feature.end())
            {
              const auto entry = energies->second.find(key);
              energy = entry != energies->second.end() ? entry->second : 0.0;
            }
            output << "," << CsvNumber(units.Dimensionalize<VT::ENERGY>(energy));
          }
          output << '\n';
        }
      },
      std::ios::app);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseModelRawEnergies(double output_index,
                                                                  int excitation) const
{
  // PatchEnergy (decision 922 B-1; the 851 (C) export). Root only (the caller returns on
  // the other ranks). Plain text tables (the label column is text):
  // surface-response-model-raw-energy.csv rows = source, evaluation (0: the raw field),
  // label, then per postprocessing interface the raw within-R energy on the label's pieces
  // (0 for a non-target interface), then the Maxwell keys "f (GHz)" / "m" and "exc";
  // surface-response-model-raw-groups.csv rows = label, model, patches, weight x length
  // (m), written once (the claims are mesh-independent per configuration). Rows accumulate
  // over the prints like the other Maxwell tables.
  using VT = Units::ValueType;
  const auto &result = *surface_response_measurement;
  if (result.model_raw_partition.empty())
  {
    return;
  }
  const auto energy_path = post_dir / "surface-response-model-raw-energy.csv";
  const auto groups_path = post_dir / "surface-response-model-raw-groups.csv";
  const int source = solver_t == ProblemType::DRIVEN
                         ? excitation
                         : static_cast<int>(std::lround(output_index));
  if (!surface_response_model_raw_started)
  {
    surface_response_model_raw_started = true;
    // OI-ES-EXCLUSION-CSV-SYMLINK-OVERWRITE (fix round P2): never write through the symlink
    // SaveIteration left (see PrintSurfaceResponseExclusionEnergies).
    fs::remove(energy_path);
    fs::remove(groups_path);
    WriteOutputFile(energy_path,
                    [&](std::ostream &energy)
                    {
                      energy << "source,evaluation,label";
                      for (const auto &[interface, data] : result.interfaces)
                      {
                        (void)data;
                        energy << fmt::format(",raw energy[{}] (J)", interface);
                      }
                      energy << (solver_t == ProblemType::DRIVEN ? ",f (GHz),exc\n"
                                                                 : ",m,exc\n");
                    });
    WriteOutputFile(
        groups_path,
        [&](std::ostream &groups)
        {
          groups << "label,model,patches,weight length (m)\n";
          for (const auto &member : surface_response_op->GetModelRawClaimPortions().members)
          {
            groups << fmt::format(
                "{},{},{},{}\n", member.label, member.model, member.patches,
                CsvNumber(units.Dimensionalize<VT::LENGTH>(member.weight_length)));
          }
        });
  }
  std::set<std::string> labels;
  for (const auto &[interface, partition] : result.model_raw_partition)
  {
    (void)interface;
    for (const auto &[label, energy] : partition)
    {
      (void)energy;
      labels.insert(label);
    }
  }
  WriteOutputFile(
      energy_path,
      [&](std::ostream &energy)
      {
        for (const auto &label : labels)
        {
          energy << fmt::format("{},{},{}", source, 0, label);
          for (const auto &[interface, data] : result.interfaces)
          {
            (void)data;
            const auto partition = result.model_raw_partition.find(interface);
            double value = 0.0;
            if (partition != result.model_raw_partition.end())
            {
              const auto entry = partition->second.find(label);
              value = entry != partition->second.end() ? entry->second : 0.0;
            }
            energy << "," << CsvNumber(units.Dimensionalize<VT::ENERGY>(value));
          }
          if constexpr (solver_t == ProblemType::DRIVEN)
          {
            energy << fmt::format(",{:.8e},{}\n", output_index, excitation);
          }
          else
          {
            energy << fmt::format(",{},{}\n", static_cast<int>(std::lround(output_index)),
                                  excitation);
          }
        }
      },
      std::ios::app);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseLoopFit(double output_index,
                                                         int excitation) const
{
  // OI-MX-LOOPGATE (decision 955). Root only (the caller returns on the other ranks). Plain
  // text tables (the label column is text). surface-response-loop-fit.csv rows = source,
  // evaluation (0 fixed trace / 1 fixed flux on the raw field; 2 self-consistent on the
  // corrected field), the Maxwell key "f (GHz)" / "m" and "exc", max loop share,
  // response-weighted loop share, remainder patches, fallback patches, weighted claim
  // length (m) (sum over the remainder patches of rho_p x the raw-claim length), withheld
  // domain correction (J) (the fallback patches' domain defects of that closure).
  // surface-response-loop-remainder-energy.csv rows = source, evaluation, model row
  // ("m<idx>" / "Total"), patches, weighted claim length (m), the remainder's raw energy
  // per target interface (J), then the keys; a clean window writes the Total row with 0.
  using VT = Units::ValueType;
  const auto &result = *surface_response_measurement;
  const auto fit_path = post_dir / "surface-response-loop-fit.csv";
  const auto remainder_path = post_dir / "surface-response-loop-remainder-energy.csv";
  const int source = solver_t == ProblemType::DRIVEN
                         ? excitation
                         : static_cast<int>(std::lround(output_index));
  const auto target_interfaces = surface_response_op->GetTargetInterfaces();
  const bool first_print = !surface_response_loop_fit_started;
  if (first_print)
  {
    surface_response_loop_fit_started = true;
    fs::remove(fit_path);
    fs::remove(remainder_path);
  }
  if (!result.has_postprocessed && !result.has_self_consistent)
  {
    return;
  }
  auto Keys = [&]()
  {
    if constexpr (solver_t == ProblemType::DRIVEN)
    {
      return fmt::format("{},{}", CsvNumber(output_index), excitation);
    }
    else
    {
      return fmt::format("{},{}", static_cast<int>(std::lround(output_index)), excitation);
    }
  };
  const char *key_header = solver_t == ProblemType::DRIVEN ? "f (GHz),exc" : "m,exc";
  // OI-MAXWELL-CC-CSV-HEADERLESS-AFTER-FIRST-PRINT (lane L1, decision 1634 (6)): the
  // headers go with the first rows (a run whose first print has neither evaluation wrote
  // both tables without them).
  const bool write_header =
      surface_response_tables_with_header.insert(fit_path.string()).second;
  WriteOutputFile(
      fit_path,
      [&](std::ostream &fit)
      {
        WriteOutputFile(
            remainder_path,
            [&](std::ostream &remainder)
            {
              if (write_header)
              {
                fit << "source,evaluation," << key_header
                    << ",max loop share,response-weighted loop share,remainder "
                       "patches,fallback "
                       "patches,weighted claim length (m),withheld domain correction (J)\n";
                remainder << "source,evaluation,model,patches,weighted claim length (m)";
                for (const int interface : target_interfaces)
                {
                  remainder << fmt::format(",remainder energy[{}] (J)", interface);
                }
                remainder << "," << key_header << "\n";
              }
              auto Rows = [&](const SurfaceResponseOperator::MaxwellResponse &response)
              {
                return surface_response_op
                    ->GetLoopRemainderPortions(response.loop_remainders)
                    .rows;
              };
              auto Write = [&](int evaluation,
                               const SurfaceResponseOperator::MaxwellResponse &response,
                               const std::map<int, std::map<std::string, double>> &energies)
              {
                const auto rows = Rows(response);
                SurfaceResponseOperator::LoopRemainderPortions::Row total;
                for (const auto &[label, row] : rows)
                {
                  (void)label;
                  total.patches += row.patches;
                  total.weighted_length += row.weighted_length;
                }
                fit << fmt::format(
                    "{},{},{},{},{},{},{},{},{}\n", source, evaluation, Keys(),
                    CsvNumber(response.maximum_loop_fit_share),
                    CsvNumber(response.response_weighted_loop_fit_share),
                    response.loop_remainder_patch_count, response.loop_fallback_patch_count,
                    CsvNumber(units.Dimensionalize<VT::LENGTH>(total.weighted_length)),
                    CsvNumber(units.Dimensionalize<VT::ENERGY>(
                        evaluation == 1
                            ? response.loop_fallback_domain_correction_fixed_flux
                            : response.loop_fallback_domain_correction)));
                auto Line =
                    [&](const std::string &label,
                        const SurfaceResponseOperator::LoopRemainderPortions::Row &row)
                {
                  remainder << fmt::format(
                      "{},{},{},{},{}", source, evaluation, label, row.patches,
                      CsvNumber(units.Dimensionalize<VT::LENGTH>(row.weighted_length)));
                  for (const int interface : target_interfaces)
                  {
                    double energy = 0.0;
                    const auto it = energies.find(interface);
                    if (it != energies.end())
                    {
                      if (label == "Total")
                      {
                        for (const auto &[key, value] : it->second)
                        {
                          (void)key;
                          energy += value;
                        }
                      }
                      else
                      {
                        const auto entry = it->second.find(label);
                        energy = entry != it->second.end() ? entry->second : 0.0;
                      }
                    }
                    remainder << "," << CsvNumber(units.Dimensionalize<VT::ENERGY>(energy));
                  }
                  remainder << "," << Keys() << "\n";
                };
                for (const auto &[label, row] : rows)
                {
                  Line(label, row);
                }
                Line("Total", total);
              };
              if (result.has_postprocessed)
              {
                Write(0, result.confidence, result.loop_remainder);
                Write(1, result.confidence, result.loop_remainder);
              }
              if (result.has_self_consistent)
              {
                Write(2, result.self_consistent_confidence,
                      result.self_consistent_loop_remainder);
              }
            },
            (write_header) ? std::ios::trunc : std::ios::app);
      },
      (write_header) ? std::ios::trunc : std::ios::app);
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseCoverage(double output_index,
                                                          int excitation) const
{
  // Lane L1 (decision 1634 (2); DESIGN-v2 s4.2; rulings 1641 / 1649 / 1654 (III)). Root
  // only (the caller returns on the other ranks). Plain text tables (the Type, key and
  // status columns are text; WriteCoverageRows / WriteCoverageByKeyRows). Both files are
  // removed at the first print whatever is written (a stale table of an earlier run never
  // reads as this run's); each writes its header with its first rows.
  const auto coverage_path = post_dir / "surface-response-coverage.csv";
  const auto by_key_path = post_dir / "surface-response-uncovered-energy-by-key.csv";
  // Ruling 2277: the near-edge energy budget beside them (top level).
  const auto budget_path = post_dir / kNearEdgeBudgetTableName;
  // Lane rescensus-product (decision 1817): the census table beside them (top level).
  const auto resolution_path = post_dir / "surface-response-resolution.csv";
  if (!surface_response_coverage_started)
  {
    fs::remove(coverage_path);
    fs::remove(by_key_path);
    fs::remove(budget_path);
    fs::remove(resolution_path);
    surface_response_coverage_started = true;
  }
  const auto &coverage = surface_response_measurement->coverage_measurement;
  const std::string keys =
      solver_t == ProblemType::DRIVEN
          ? fmt::format("{},{}", CsvNumber(output_index),
                        excitation)  // the other tables' form
          : fmt::format("{},{}", static_cast<int>(std::lround(output_index)), excitation);
  const std::string key_header = solver_t == ProblemType::DRIVEN ? "f (GHz),exc" : "m,exc";
  // Ruling 1738: the coverage cells' interfaces (the served and the configured not served).
  const auto target_interfaces = surface_response_op->GetCoverageInterfaces();
  for (const auto &path : {coverage_path, by_key_path, budget_path})
  {
    const bool write_header =
        surface_response_tables_with_header.insert(path.string()).second;
    WriteOutputFile(
        path,
        [&](std::ostream &output)
        {
          if (path == coverage_path)
          {
            output << (write_header ? CoverageTableHeader(key_header) : "");
            WriteCoverageRows(output, keys, coverage, units);
          }
          else if (path == budget_path)
          {
            output << (write_header ? NearEdgeBudgetTableHeader(key_header) : "");
            WriteNearEdgeBudgetRows(output, keys, coverage, units);
          }
          else
          {
            output << (write_header
                           ? CoverageByKeyTableHeader(key_header, target_interfaces)
                           : "");
            WriteCoverageByKeyRows(output, keys, coverage, target_interfaces,
                                   CoveragePortionsByFeature(surface_response_uncovered),
                                   units);
          }
        },
        (write_header) ? std::ios::trunc : std::ios::app);
  }
  std::vector<std::pair<std::string, double>> cell_keys;
  if constexpr (solver_t == ProblemType::DRIVEN)
  {
    cell_keys = {{"f (GHz)", output_index}, {"exc", static_cast<double>(excitation)}};
  }
  else
  {
    cell_keys = {{"m", std::round(output_index)}};
  }
  surface_response_op->GetCoverageRunRecord().Add(cell_keys, coverage);
  {
    const auto &cells = surface_response_measurement->resolution_cells;
    const bool write_header =
        surface_response_tables_with_header.insert(resolution_path.string()).second;
    WriteOutputFile(
        resolution_path,
        [&](std::ostream &output)
        {
          output << (write_header ? ResolutionTableHeader(key_header) : "");
          WriteResolutionRows(output, keys, cells);
        },
        (write_header) ? std::ios::trunc : std::ios::app);
    for (const auto &cell : cells)
    {
      surface_response_op->GetResolutionRunRecord().entries.push_back({cell_keys, cell});
    }
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponseModelEnergies(double output_index,
                                                               int excitation) const
{
  // Root only (the caller returns on the other ranks); the ModelContribution entries are
  // replicated by the response's batched reduction. Decisions 845 O-C / 846: the
  // electrostatic driver's surface-response-model-energy.csv column set EXACTLY and in
  // order as a strict prefix (`source`, `evaluation`, `model`, `patch count`,
  // `patch weight`, `domain correction (J)`, `fabricated surface energy[k] (J)` for every
  // postprocessing interface, 0 for a non-target interface), then the Maxwell keys
  // "f (GHz)" / "m" and "exc". `source` is the excitation index on a driven solve and
  // the mode index on an eigenmode / boundary-mode solve. Rows per print as the
  // electrostatic driver writes them per source: every model at evaluation 0 (fixed trace)
  // and 1 (fixed flux) on the raw field when postprocessing ran; every model at
  // evaluation 2 on the self-consistent corrected field when it exists (its `domain
  // correction` is the fixed-trace defect the self-consistent normalization carries = the
  // electrostatic driver's evaluation-2 row under the default TranslationalDomainCorrection
  // FixedTrace; its energies the fixed-trace ones). Rows accumulate over the prints: a
  // reader of a multi-frequency sweep keys the rows by "f (GHz)" / "m" and "exc".
  using VT = Units::ValueType;
  const auto &result = *surface_response_measurement;
  if (!surface_response_model_energy)
  {
    surface_response_model_energy =
        std::make_unique<TableWithCSVFile>(post_dir / "surface-response-model-energy.csv");
    auto &table = surface_response_model_energy->table;
    table.insert(Column::Integer("source", "source"));
    table.insert(Column::Integer("evaluation", "evaluation"));
    table.insert(Column::Integer("model", "model"));
    table.insert(Column::Integer("patch_count", "patch count"));
    table.insert("patch_weight", "patch weight");
    table.insert("domain_correction", "domain correction (J)");
    for (const auto &[interface, data] : result.interfaces)
    {
      (void)data;
      table.insert(fmt::format("interface_{}", interface),
                   fmt::format("fabricated surface energy[{}] (J)", interface));
    }
    table.insert("idx", solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m");
    table.insert("excitation", "exc");
    table["excitation"].print_as_int = true;
    if constexpr (solver_t == ProblemType::EIGENMODE ||
                  solver_t == ProblemType::BOUNDARYMODE)
    {
      table["idx"].print_as_int = true;
    }
  }
  auto &table = surface_response_model_energy->table;
  const int source = solver_t == ProblemType::DRIVEN
                         ? excitation
                         : static_cast<int>(std::lround(output_index));
  auto Append = [&](int evaluation, const SurfaceResponseOperator::ModelContribution &data,
                    bool fixed_flux)
  {
    table["source"] << source;
    table["evaluation"] << evaluation;
    table["model"] << data.model;
    table["patch_count"] << data.patch_count;
    table["patch_weight"] << data.patch_weight;
    table["domain_correction"] << units.Dimensionalize<VT::ENERGY>(
        fixed_flux ? data.domain_correction_fixed_flux : data.domain_correction);
    const auto &energies = fixed_flux ? data.fabricated_surface_energy_fixed_flux
                                      : data.fabricated_surface_energy;
    for (const auto &[interface, interface_data] : result.interfaces)
    {
      (void)interface_data;
      const auto energy = energies.find(interface);
      table[fmt::format("interface_{}", interface)] << units.Dimensionalize<VT::ENERGY>(
          energy != energies.end() ? energy->second : 0.0);
    }
    table["idx"] << output_index;
    table["excitation"] << excitation;
  };
  if (result.has_postprocessed)
  {
    for (const auto &contribution : result.confidence.model_contributions)
    {
      Append(0, contribution, false);
      Append(1, contribution, true);
    }
  }
  if (result.has_self_consistent)
  {
    for (const auto &contribution : result.self_consistent_confidence.model_contributions)
    {
      Append(2, contribution, false);
    }
  }
  surface_response_model_energy->WriteFullTableTrunc();
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponsePatchEnergies(double output_index,
                                                               int excitation) const
{
  // PatchEnergy (decisions 913 / 920 / 922 B). Root only (the caller returns on the other
  // ranks); the records are replicated by the response's gathers. The electrostatic
  // driver's per-patch rows per print as it writes them per source: every applied patch at
  // evaluation 0 (fixed trace) and 1 (fixed flux) on the raw field, at evaluation 2 on the
  // self-consistent corrected field when it exists; `patch` = the 1-based placed patch
  // index of the traces file; the origin from the patch table; then the Maxwell keys and
  // the patch's max contour-loop residual (decision 920; 0 without a path record). The
  // spatial traces (real part in the electrostatic column, the imaginary part after the
  // prefix) and the per-path loop residuals follow the same key form. The rows of each
  // print are appended to the files and released (TableWithCSVFile::AppendRowsAndClear;
  // lane fix-response-memory C4: the file after print m = header + the rows of prints 1..m,
  // byte for byte the former whole-table rewrite per print).
  using VT = Units::ValueType;
  const auto &result = *surface_response_measurement;
  std::map<int, const SurfaceResponseOperator::PatchAssignment *> assignments;
  for (const auto &assignment : surface_response_op->GetPatchAssignments())
  {
    assignments.emplace(assignment.global_index, &assignment);
  }
  const int source = solver_t == ProblemType::DRIVEN
                         ? excitation
                         : static_cast<int>(std::lround(output_index));
  const char *index_label = solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m";
  if (!surface_response_patch_energy)
  {
    surface_response_patch_energy =
        std::make_unique<TableWithCSVFile>(surface_response_op->DiagnosticsPath(
            post_dir, "surface-response-patch-energy.csv"));
    auto &table = surface_response_patch_energy->table;
    table.insert(Column::Integer("source", "source"));
    table.insert(Column::Integer("evaluation", "evaluation"));
    table.insert(Column::Integer("patch", "patch"));
    table.insert(Column::Integer("model", "model"));
    table.insert(Column::Integer("feature", "feature"));
    table.insert("weight", "weight");
    table.insert("cell_begin", "cell begin (m)");
    table.insert("cell_end", "cell end (m)");
    for (const char *coordinate : {"x", "y", "z"})
    {
      table.insert(fmt::format("origin_{}", coordinate),
                   fmt::format("origin {} (m)", coordinate));
    }
    table.insert("domain_correction", "domain correction (J)");
    for (const auto &[interface, data] : result.interfaces)
    {
      (void)data;
      table.insert(fmt::format("interface_{}", interface),
                   fmt::format("fabricated surface energy[{}] (J)", interface));
    }
    if (surface_response_op->HasMagneticLeaves())
    {
      // COL-2 (Phase 3 (a), R-MAG-14): the patch's applied magnetic domain correction and
      // its within-R magnetic thin energy (NaN on a patch without a magnetic leaf).
      table.insert("magnetic_domain_correction", "magnetic domain correction (J)");
      table.insert("magnetic_thin_energy", "magnetic thin energy (J)");
    }
    if (surface_response_within_r_volume_energy_enabled)
    {
      // COL-3 (Phase 3 (b), R-MAG-15): the raw field's energies in the patch's own box by
      // the volume integral at quadrature resolution, and the box volume it resolved (the
      // parent of any per-volume ratio); NaN on a patch without a box.
      table.insert("within_r_magnetic_energy", "within-R magnetic energy (J)");
      table.insert("within_r_electric_energy", "within-R electric energy (J)");
      table.insert("within_r_volume", "within-R volume (m^3)");
    }
    table.insert("idx", index_label);
    table.insert("excitation", "exc");
    table.insert("max_loop_residual", "max loop residual");
    table.insert("loop_share", "loop share");
    table.insert("loop_fallback", "loop fallback");
    table.insert("loop_weight", "loop weight (J)");
    table["excitation"].print_as_int = true;
    table["loop_fallback"].print_as_int = true;
    if constexpr (solver_t == ProblemType::EIGENMODE ||
                  solver_t == ProblemType::BOUNDARYMODE)
    {
      table["idx"].print_as_int = true;
    }
  }
  {
    auto &table = surface_response_patch_energy->table;
    // OI-PATCH-ENERGY-CSV-QUADRATIC-ROOT-WRITER (decision 1544): the per-patch max loop
    // residuals come built once per response (ForEachMaxwellPatchEnergyRow); they were
    // rebuilt over all of the response's loop records for every row (rows x loops).
    auto Append =
        [&](int evaluation, const SurfaceResponseOperator::MaxwellResponse &response,
            const std::map<int, double> &max_loops,
            const SurfaceResponseOperator::PatchContribution &data, bool fixed_flux)
    {
      const auto assignment = assignments.find(data.patch);
      MFEM_VERIFY(assignment != assignments.end(),
                  "Per-patch Maxwell response energy of an unknown patch " << data.patch + 1
                                                                           << "!");
      table["source"] << source;
      table["evaluation"] << evaluation;
      table["patch"] << data.patch + 1;
      table["model"] << data.model;
      table["feature"] << data.feature;
      table["weight"] << data.weight;
      table["cell_begin"] << units.Dimensionalize<VT::LENGTH>(data.cell[0]);
      table["cell_end"] << units.Dimensionalize<VT::LENGTH>(data.cell[1]);
      for (int d = 0; d < 3; d++)
      {
        table[fmt::format("origin_{}", "xyz"[d])]
            << units.Dimensionalize<VT::LENGTH>(assignment->second->origin[d]);
      }
      table["domain_correction"] << units.Dimensionalize<VT::ENERGY>(
          fixed_flux ? data.domain_correction_fixed_flux : data.domain_correction);
      const auto &energies = fixed_flux ? data.fabricated_surface_energy_fixed_flux
                                        : data.fabricated_surface_energy;
      for (const auto &[interface, interface_data] : result.interfaces)
      {
        (void)interface_data;
        const auto energy = energies.find(interface);
        table[fmt::format("interface_{}", interface)] << units.Dimensionalize<VT::ENERGY>(
            energy != energies.end() ? energy->second : 0.0);
      }
      if (surface_response_op->HasMagneticLeaves())
      {
        const auto magnetic = std::lower_bound(response.patch_magnetic_energies.begin(),
                                               response.patch_magnetic_energies.end(),
                                               data.patch, [](const auto &entry, int patch)
                                               { return entry.patch < patch; });
        const bool found = magnetic != response.patch_magnetic_energies.end() &&
                           magnetic->patch == data.patch;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        table["magnetic_domain_correction"]
            << (found ? units.Dimensionalize<VT::ENERGY>(magnetic->domain_correction)
                      : nan);
        table["magnetic_thin_energy"]
            << (found ? units.Dimensionalize<VT::ENERGY>(magnetic->thin_energy) : nan);
      }
      if (surface_response_within_r_volume_energy_enabled)
      {
        const auto &volumes = result.within_r_volume_energies;
        const auto entry = std::lower_bound(volumes.begin(), volumes.end(), data.patch,
                                            [](const auto &record, int patch)
                                            { return record.patch < patch; });
        const bool found =
            entry != volumes.end() && entry->patch == data.patch && entry->defined;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double length_scale = units.Dimensionalize<VT::LENGTH>(1.0);
        table["within_r_magnetic_energy"]
            << (found ? units.Dimensionalize<VT::ENERGY>(entry->magnetic) : nan);
        table["within_r_electric_energy"]
            << (found ? units.Dimensionalize<VT::ENERGY>(entry->electric) : nan);
        table["within_r_volume"]
            << (found ? entry->volume * length_scale * length_scale * length_scale : nan);
      }
      table["idx"] << output_index;
      table["excitation"] << excitation;
      const auto max_loop = max_loops.find(data.patch);
      table["max_loop_residual"] << (max_loop != max_loops.end() ? max_loop->second : 0.0);
      // OI-MX-LOOPGATE (decision 955): the patch's circulating share, the fallback flag and
      // the detector weight (its response energy on the chain trace: the loop-RMS weight).
      const auto share = std::lower_bound(
          response.patch_loop_shares.begin(), response.patch_loop_shares.end(), data.patch,
          [](const auto &entry, int patch) { return entry.patch < patch; });
      MFEM_VERIFY(share != response.patch_loop_shares.end() && share->patch == data.patch,
                  "Per-patch Maxwell loop share of patch " << data.patch + 1
                                                           << " missing!");
      table["loop_share"] << share->share;
      table["loop_fallback"] << share->fallback;
      table["loop_weight"] << units.Dimensionalize<VT::ENERGY>(share->detector_energy);
    };
    ForEachMaxwellPatchEnergyRow(result.confidence, result.has_postprocessed,
                                 result.self_consistent_confidence,
                                 result.has_self_consistent, Append);
    surface_response_patch_energy->AppendRowsAndClear();
  }
  if (result.has_postprocessed && !result.confidence.spatial_traces.empty())
  {
    if (!surface_response_traces)
    {
      surface_response_traces = std::make_unique<TableWithCSVFile>(
          surface_response_op->DiagnosticsPath(post_dir, "surface-response-traces.csv"));
      auto &table = surface_response_traces->table;
      table.insert(Column::Integer("source", "i"));
      table.insert(Column::Integer("patch", "patch"));
      table.insert(Column::Integer("model", "model"));
      table.insert(Column::Integer("coefficient", "coefficient"));
      table.insert(Column::Integer("conductor_state", "conductor state"));
      table.insert("value", "value (V)");
      table.insert("value_imag", "value imag (V)");
      table.insert("idx", index_label);
      table.insert("excitation", "exc");
      table["excitation"].print_as_int = true;
      if constexpr (solver_t == ProblemType::EIGENMODE ||
                    solver_t == ProblemType::BOUNDARYMODE)
      {
        table["idx"].print_as_int = true;
      }
    }
    auto &table = surface_response_traces->table;
    for (const auto &entry : result.confidence.spatial_traces)
    {
      for (std::size_t i = 0; i < entry.coefficients.size(); i++)
      {
        table["source"] << source;
        table["patch"] << entry.patch + 1;
        table["model"] << entry.model;
        table["coefficient"] << static_cast<int>(i) + 1;
        table["conductor_state"] << (static_cast<int>(i) >= entry.contour_size ? 1 : 0);
        table["value"] << units.Dimensionalize<VT::VOLTAGE>(entry.coefficients[i].real());
        table["value_imag"] << units.Dimensionalize<VT::VOLTAGE>(
            entry.coefficients[i].imag());
        table["idx"] << output_index;
        table["excitation"] << excitation;
      }
    }
    surface_response_traces->AppendRowsAndClear();
  }
  if (result.has_postprocessed && !result.confidence.path_loop_residuals.empty())
  {
    if (!surface_response_patch_loops)
    {
      surface_response_patch_loops =
          std::make_unique<TableWithCSVFile>(surface_response_op->DiagnosticsPath(
              post_dir, "surface-response-patch-loops.csv"));
      auto &table = surface_response_patch_loops->table;
      table.insert(Column::Integer("source", "source"));
      table.insert(Column::Integer("patch", "patch"));
      table.insert(Column::Integer("model", "model"));
      table.insert(Column::Integer("path", "path"));
      table.insert(Column::Integer("kind", "kind"));
      table.insert("residual", "loop residual");
      table.insert("scale", "loop scale (V)");
      table.insert("idx", index_label);
      table.insert("excitation", "exc");
      table["excitation"].print_as_int = true;
      if constexpr (solver_t == ProblemType::EIGENMODE ||
                    solver_t == ProblemType::BOUNDARYMODE)
      {
        table["idx"].print_as_int = true;
      }
    }
    auto &table = surface_response_patch_loops->table;
    for (const auto &loop : result.confidence.path_loop_residuals)
    {
      table["source"] << source;
      table["patch"] << loop.patch + 1;
      table["model"] << loop.model;
      table["path"] << loop.path;
      table["kind"] << loop.kind;
      table["residual"] << loop.residual;
      table["scale"] << units.Dimensionalize<VT::VOLTAGE>(loop.scale);
      table["idx"] << output_index;
      table["excitation"] << excitation;
    }
    surface_response_patch_loops->AppendRowsAndClear();
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintSurfaceResponsePortionEnergies(double output_index,
                                                                 int excitation) const
{
  // The electrostatic driver's per-type portion tables (decision 394 F2 / F-DB-a) for the
  // Maxwell correction: `type` with a Total row, `portions`, `length (m)`, the extra
  // column, then per target interface the raw within-R energy and its share of the
  // evaluation's corrected interface energy (0 fixed trace, 1 fixed flux on the raw field,
  // 2 self-consistent on the corrected field). A plain writer (the type column is text).
  // The three tables are removed UNCONDITIONALLY at the first print before the conditional
  // writes (decision 473 MAJOR-3): a stale table of an earlier run in the output directory
  // would otherwise read as a term this solve did not have; later prints append rows.
  using VT = Units::ValueType;
  const fs::path uncovered_path = post_dir / "surface-response-uncovered-energy.csv";
  const fs::path domain_boundary_path =
      post_dir / "surface-response-domain-boundary-energy.csv";
  const fs::path spatial_cluster_priority_path =
      post_dir / "surface-response-spatial-cluster-priority-energy.csv";
  const fs::path conductor_consistency_path =
      post_dir / "surface-response-conductor-consistency-energy.csv";
  const bool first_print = !surface_response_portion_tables_started;
  if (first_print)
  {
    fs::remove(uncovered_path);
    fs::remove(domain_boundary_path);
    fs::remove(spatial_cluster_priority_path);
    fs::remove(conductor_consistency_path);
    surface_response_portion_tables_started = true;
  }
  const auto &result = *surface_response_measurement;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  struct PortionTypeRow
  {
    int portions = 0;
    double length = 0.0;
    double extra = 0.0;
  };
  auto PortionLength = [](const auto &portion)
  {
    double length2 = 0.0;
    for (int d = 0; d < 3; d++)
    {
      length2 += (portion.p1[d] - portion.p0[d]) * (portion.p1[d] - portion.p0[d]);
    }
    return std::sqrt(length2);
  };
  const auto target_interfaces = surface_response_op->GetTargetInterfaces();
  auto WritePortionEnergyTable =
      [&](const fs::path &path,
          const std::map<std::string, PortionTypeRow> &portions_by_type,
          const std::string &extra_header, const std::string &energy_label,
          const std::map<int, SurfacePostOperator::UncoveredEdgeEnergy> &raw_energies,
          const std::map<int, SurfacePostOperator::UncoveredEdgeEnergy> &corrected_energies)
  {
    PortionTypeRow portions_total;
    for (const auto &[type, entry] : portions_by_type)
    {
      (void)type;
      portions_total.portions += entry.portions;
      portions_total.length += entry.length;
      portions_total.extra += entry.extra;
    }
    // OI-MAXWELL-CC-CSV-HEADERLESS-AFTER-FIRST-PRINT (lane L1, decision 1634 (6)): the
    // header goes with the table's first rows (a table first written at a later print, e.g.
    // the conductor-consistency table of a run whose first exclusion comes at a later mode
    // or frequency, was appended without one). Every table first written at the first print
    // is unchanged.
    const bool write_header =
        surface_response_tables_with_header.insert(path.string()).second;
    WriteOutputFile(
        path,
        [&](std::ostream &output)
        {
          if (write_header)
          {
            output << (solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m")
                   << ",exc,evaluation,type,portions,length (m)," << extra_header;
            for (const int interface : target_interfaces)
            {
              output << fmt::format(",{} raw energy[{}] (J),{} share[{}]", energy_label,
                                    interface, energy_label, interface);
            }
            output << '\n';
          }
          const bool extra_is_length = extra_header.find("(m)") != std::string::npos;
          auto CorrectedEnergy = [&](int evaluation, int interface)
          {
            const auto it = result.interfaces.find(interface);
            if (it == result.interfaces.end())
            {
              return nan;
            }
            return evaluation == 0   ? it->second.corrected_energy
                   : evaluation == 1 ? it->second.corrected_energy_fixed_flux
                                     : it->second.self_consistent_energy;
          };
          auto Append =
              [&](int evaluation, const std::string &type, const PortionTypeRow &portions,
                  const std::map<int, SurfacePostOperator::UncoveredEdgeEnergy> &energies,
                  bool available)
          {
            if constexpr (solver_t == ProblemType::DRIVEN)
            {
              output << CsvNumber(output_index);
            }
            else
            {
              output << static_cast<int>(std::lround(output_index));
            }
            output << fmt::format(
                ",{},{},{},{},{},", excitation, evaluation, type, portions.portions,
                CsvNumber(units.Dimensionalize<VT::LENGTH>(portions.length)));
            if (extra_is_length)
            {
              output << CsvNumber(units.Dimensionalize<VT::LENGTH>(portions.extra));
            }
            else
            {
              output << fmt::format("{}", static_cast<int>(std::lround(portions.extra)));
            }
            for (const int interface : target_interfaces)
            {
              double energy = nan, share = nan;
              const auto it = energies.find(interface);
              if (available && it != energies.end())
              {
                if (type == "Total")
                {
                  energy = it->second.energy;
                }
                else
                {
                  const auto by_type = it->second.by_type.find(type);
                  energy = by_type != it->second.by_type.end() ? by_type->second : 0.0;
                }
                const double corrected = CorrectedEnergy(evaluation, interface);
                share = corrected > 0.0 ? energy / corrected : nan;
                energy = units.Dimensionalize<VT::ENERGY>(energy);
              }
              output << fmt::format(",{},{}", CsvNumber(energy), CsvNumber(share));
            }
            output << '\n';
          };
          for (const auto &[type, portions] : portions_by_type)
          {
            Append(0, type, portions, raw_energies, result.has_postprocessed);
            Append(1, type, portions, raw_energies, result.has_postprocessed);
            Append(2, type, portions, corrected_energies, result.has_self_consistent);
          }
          Append(0, "Total", portions_total, raw_energies, result.has_postprocessed);
          Append(1, "Total", portions_total, raw_energies, result.has_postprocessed);
          Append(2, "Total", portions_total, corrected_energies,
                 result.has_self_consistent);
        },
        (write_header) ? std::ios::trunc : std::ios::app);
  };
  if (!surface_response_uncovered.empty())
  {
    std::map<std::string, PortionTypeRow> portions_by_type;
    for (const auto &portion : surface_response_op->GetUncoveredPortions())
    {
      auto &entry = portions_by_type[portion.topology];
      entry.portions++;
      entry.length += PortionLength(portion);
    }
    for (const auto &clip : surface_response_op->GetUncoveredSpatialSupportClipping().clips)
    {
      portions_by_type[clip.topology].extra += clip.length;
    }
    WritePortionEnergyTable(uncovered_path, portions_by_type,
                            "clipped by spatial support (m)", "uncovered", result.uncovered,
                            result.self_consistent_uncovered);
  }
  if (!surface_response_domain_boundary.empty())
  {
    // F-DB-a: the DomainBoundary share per type (type = the excluded patch's model
    // topology; the geometric cell count = translational own-edge intervals).
    std::map<std::string, PortionTypeRow> portions_by_type;
    const auto &record = surface_response_op->GetDomainBoundaryPortionRecord();
    for (std::size_t i = 0; i < record.portions.size(); i++)
    {
      auto &entry = portions_by_type[record.portions[i].topology];
      entry.portions++;
      entry.length += PortionLength(record.portions[i]);
      entry.extra += record.translational[i] ? 1.0 : 0.0;
    }
    WritePortionEnergyTable(domain_boundary_path, portions_by_type, "geometric cells",
                            "domainboundary", result.domain_boundary,
                            result.self_consistent_domain_boundary);
  }
  if (!surface_response_spatial_cluster_priority.empty())
  {
    // OI-SCP-HOLE (decision 922): the SpatialClusterPriority share per type (the
    // DomainBoundary table's columns).
    std::map<std::string, PortionTypeRow> portions_by_type;
    const auto &record =
        surface_response_op->GetSpatialClusterPriorityExclusions().portions;
    for (std::size_t i = 0; i < record.portions.size(); i++)
    {
      auto &entry = portions_by_type[record.portions[i].topology];
      entry.portions++;
      entry.length += PortionLength(record.portions[i]);
      entry.extra += record.translational[i] ? 1.0 : 0.0;
    }
    WritePortionEnergyTable(spatial_cluster_priority_path, portions_by_type,
                            "geometric cells", "spatialclusterpriority",
                            result.spatial_cluster_priority,
                            result.self_consistent_spatial_cluster_priority);
  }
  if (!result.conductor_consistency.empty())
  {
    // R0-a (idfix DESIGN B.3 (e); S7diag R1, decision 758): the ConductorConsistency share
    // per type (the DomainBoundary table's columns), written once something is excluded.
    std::map<std::string, PortionTypeRow> portions_by_type;
    const auto &record = surface_response_op->GetConductorConsistencyPortionRecord();
    for (std::size_t i = 0; i < record.portions.size(); i++)
    {
      auto &entry = portions_by_type[record.portions[i].topology];
      entry.portions++;
      entry.length += PortionLength(record.portions[i]);
      entry.extra += record.translational[i] ? 1.0 : 0.0;
    }
    WritePortionEnergyTable(conductor_consistency_path, portions_by_type, "geometric cells",
                            "conductorconsistency", result.conductor_consistency,
                            result.self_consistent_conductor_consistency);
  }
  if (surface_response_op->ConductorConsistencyPerExcitation() &&
      !result.conductor_consistency.empty() && result.has_postprocessed)
  {
    // Lane ccpx (decisions 2226 / 2229): the designer's line of this excitation: the raw
    // share of the patches excluded HERE, per target interface and its Type, of the
    // corrected interface energy (evaluation 0; the table's Total rows).
    std::string shares;
    const auto types = GetInterfaceTypes(&target_interfaces);
    for (const int interface : target_interfaces)
    {
      double share = nan;
      const auto energy = result.conductor_consistency.find(interface);
      const auto corrected = result.interfaces.find(interface);
      if (energy != result.conductor_consistency.end() &&
          corrected != result.interfaces.end() && corrected->second.corrected_energy > 0.0)
      {
        share = energy->second.energy / corrected->second.corrected_energy;
      }
      const auto type = types.find(interface);
      shares += fmt::format("{}{:d} ({}) {:.3e}", shares.empty() ? "" : ", ", interface,
                            type != types.end() ? type->second : std::string("?"), share);
    }
    // The eigen driver passes excitation 0 and the mode number m = step + 1 as the output
    // index; its gate line and ExcludedByExcitation name the mode by its source index
    // step, so the line names both (decision 2242 m-3).
    const std::string excitation_label =
        solver_t == ProblemType::DRIVEN
            ? fmt::format("f (GHz) {}, excitation {:d}", output_index, excitation)
            : fmt::format("m {:d}, source {:d}", std::lround(output_index),
                          std::lround(output_index) - 1);
    Mpi::Print(" Conductor-consistency raw share at {} (the patches "
               "excluded at this {} only; of the corrected interface energy, "
               "evaluation 0): {}\n",
               excitation_label, solver_t == ProblemType::DRIVEN ? "excitation" : "mode",
               shares);
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureProbes() const
{
  measurement_cache.probe_E_field.clear();
  measurement_cache.probe_En_field.clear();
  measurement_cache.probe_Bt_field.clear();
  measurement_cache.probe_B_field.clear();

#if defined(MFEM_USE_GSLIB)
  if constexpr (HasEGridFunction<solver_t>())
  {
    if (!interp_op.GetProbes().empty() && E)
    {
      measurement_cache.probe_E_field = interp_op.ProbeField(*E);
    }
  }
  if (En && !interp_op.GetProbes().empty())
  {
    measurement_cache.probe_En_field = interp_op.ProbeField(*En);
  }
  if (Bt_inplane && !interp_op.GetProbes().empty())
  {
    measurement_cache.probe_Bt_field = interp_op.ProbeField(*Bt_inplane);
  }
  if constexpr (HasBGridFunction<solver_t>())
  {
    if (!interp_op.GetProbes().empty() && B)
    {
      measurement_cache.probe_B_field = interp_op.ProbeField(*B);
    }
  }
#endif
}

using fmt::format;

template <ProblemType solver_t>
std::optional<double> PostOperator<solver_t>::MeasureAndPrintAll(
    int ex_idx, int step, const ComplexVector &e, const ComplexVector &b,
    std::complex<double> omega, const ComplexVector *e_s, const ComplexVector *b_s)
  requires(solver_t == ProblemType::DRIVEN)
{
  BlockTimer bt0(Timer::POSTPRO);
  SetEGridFunction(e);
  SetBGridFunction(b);
  MFEM_VERIFY(!e_s == !b_s, "The scattered E and B fields must be given together!");
  MFEM_VERIFY(!e_s || Es, "Scattered fields are only given with plane wave excitations!");
  if (Es)
  {
    // Without a plane wave on this excitation, the scattered field is the total field.
    const ComplexVector &es = e_s ? *e_s : e, &bs = b_s ? *b_s : b;
    Es->Real().SetFromTrueDofs(es.Real());
    Es->Imag().SetFromTrueDofs(es.Imag());
    Bs->Real().SetFromTrueDofs(bs.Real());
    Bs->Imag().SetFromTrueDofs(bs.Imag());
    Es->Real().ExchangeFaceNbrData();
    Es->Imag().ExchangeFaceNbrData();
    Bs->Real().ExchangeFaceNbrData();
    Bs->Imag().ExchangeFaceNbrData();
  }

  measurement_cache = {};
  measurement_cache.freq = omega;
  measurement_cache.ex_idx = ex_idx;
  MeasureAllImpl();

  std::complex<double> freq =
      units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * std::numbers::pi);
  post_op_csv.PrintAllCSVData(*this, measurement_cache, freq.real(), step, ex_idx);
  PrintSurfaceResponseCorrection(freq.real(), ex_idx);
  AddSurfaceParticipationRows(step + 1, freq.real(), ex_idx);
  if (impedance_film_rule)
  {
    // The impedance-metal rule (RECORD): the candidate, after everything of record.
    MeasureAndPrintImpedanceRuleCandidate(freq.real(), ex_idx, ex_idx, e);
  }
  if (ShouldWriteParaviewFields(step))
  {
    Mpi::Print("\n");
    auto ind = 1 + std::distance(output_save_indices.begin(),
                                 std::ranges::lower_bound(output_save_indices, step));
    WriteParaviewFields(omega.real(), ind);
    Mpi::Print(" Wrote fields to disk (Paraview) at step {:d}\n", step + 1);
  }
  if (ShouldWriteGridFunctionFields(step))
  {
    Mpi::Print("\n");
    auto ind = 1 + std::distance(output_save_indices.begin(),
                                 std::ranges::lower_bound(output_save_indices, step));
    WriteMFEMGridFunctions(freq.real(), ind, ExcitationSubFolder(ex_idx));
    Mpi::Print(" Wrote fields to disk (grid function) at step {:d}\n", step + 1);
  }
  ClearSurfaceResponseCorrectedField();
  return measurement_cache.TotalFieldEnergy();
}

template <ProblemType solver_t>
void PostOperator<solver_t>::ConfigureReducedPostprocessing(const RomOperator &rom_op,
                                                            double tol)
  requires(solver_t == ProblemType::DRIVEN)
{
  BlockTimer bt0(Timer::POSTPRO);
  reduced_postprocessing_ready = false;
  reduced_postprocessing_checked.clear();
  // A tenth of the PROM tolerance, but not below the round-off of the reduced outputs.
  reduced_postprocessing_tol =
      std::max(0.1 * tol, 1.0e7 * std::numeric_limits<double>::epsilon());
  // The reduced magnetic form contains curl(E) only, while a Floquet wave vector adds a
  // frequency-dependent k × E correction to the full magnetic flux density. The outputs of
  // plane waves are those of the total field, which is not in the span of the basis.
  // A surface response correction (the corrected energies, the response tables and the
  // self-consistent field) is measured on the full field only.
  if (fem_op->GetMaterialOp().HasWaveVector() || !fem_op->GetFloquetPortOp().Empty() ||
      !fem_op->GetPlaneWaveOp().Empty() || fem_op->GetSurfaceCurrentOp().Size() > 0 ||
      !surf_post_op.flux_surfs.empty() || !surf_post_op.eps_surfs.empty() ||
      surf_post_op.farfield.size() > 0 || !interp_op.GetProbes().empty() ||
      !fem_op->GetPortExcitations().HasSParameters() || surface_response_op)
  {
    return;
  }
  for (const auto &[excitation_idx, excitation_spec] : fem_op->GetPortExcitations())
  {
    const auto [is_simple, port_type, port_idx] = excitation_spec.IsSimple();
    if (!is_simple ||
        (port_type != PortType::LumpedPort && port_type != PortType::WavePort))
    {
      return;
    }
  }
  for (const auto &[idx, data] : fem_op->GetWavePortOp())
  {
    if (data.HasVoltageCoords())
    {
      return;
    }
  }

  const auto &basis = rom_op.GetBasis();
  const std::size_t n = basis.size();
  if (n == 0)
  {
    return;
  }
  // Lumped-port voltages are linear in E and the basis is real, so the voltages at any
  // frequency are the reduced solution applied to the voltages of the basis vectors.
  const auto &lumped_port_op = fem_op->GetLumpedPortOp();
  reduced_port_V.resize(lumped_port_op.Size(), n);
  for (std::size_t j = 0; j < n && lumped_port_op.Size() > 0; j++)
  {
    E->Real().SetFromTrueDofs(basis[j]);
    E->Real().ExchangeFaceNbrData();
    Eigen::Index i = 0;
    for (const auto &[idx, voltage] : lumped_port_op.GetVoltages(*E))
    {
      reduced_port_V(i++, j) = voltage.real();
    }
  }

  // The energy forms on the true dofs, the whole domain first. The electric forms end with
  // the unit mass forms of the frequency-dependent materials, over the whole domain and
  // then over each postprocessing domain, weighted by their susceptibility at each
  // frequency.
  std::vector<std::unique_ptr<ParOperator>> ops_E, ops_H;
  const auto &nd_fespace = fem_op->GetNDSpace();
  const auto &curl_fespace = fem_op->GetCurlSpace();
  ops_E.push_back(std::make_unique<ParOperator>(*dom_post_op.M_elec, nd_fespace));
  ops_H.push_back(std::make_unique<ParOperator>(*dom_post_op.M_mag, curl_fespace));
  for (const auto &[idx, ops] : dom_post_op.M_i)
  {
    ops_E.push_back(std::make_unique<ParOperator>(*ops.first, nd_fespace));
    ops_H.push_back(std::make_unique<ParOperator>(*ops.second, curl_fespace));
  }
  for (const auto &[m, op] : dom_post_op.M_elec_fd)
  {
    ops_E.push_back(std::make_unique<ParOperator>(*op, nd_fespace));
  }
  for (const auto &[idx, forms] : dom_post_op.M_elec_fd_i)
  {
    for (const auto &[m, op] : forms)
    {
      ops_E.push_back(std::make_unique<ParOperator>(*op, nd_fespace));
    }
  }
  auto pointers = [](const auto &ops, std::size_t first)
  {
    std::vector<const Operator *> p;
    for (std::size_t i = first; i < ops.size(); i++)
    {
      p.push_back(ops[i].get());
    }
    return p;
  };
  const MPI_Comm comm = fem_op->GetComm();
  auto forms_E = ProjectSymmetricOperators(comm, basis, pointers(ops_E, 0));

  // The curls of the basis vectors nearly cancel in the magnetic energy at low frequency,
  // so the energy is not evaluated from Vᵀ Cᵀ M C V but as |R y|² from the factorization
  // C V = Q R by CGS2, with Q orthonormal in the inner product of the magnetic energy and
  // without the columns numerically in the span of the previous ones. The domain energies
  // are (R y)ᴴ Qᵀ Mᵢ Q (R y).
  const auto &curl = fem_op->GetCurlMatrix();
  const auto &M_mag = *ops_H[0];
  Eigen::MatrixXd R = Eigen::MatrixXd::Zero(n, n);
  std::vector<Vector> Q;
  ComplexVector work;
  for (std::size_t j = 0; j < n; j++)
  {
    Q.emplace_back(curl.Height());
    Q.back().UseDevice(true);
    curl.Mult(basis[j], Q.back());
    const auto [norm0, norm] = linalg::OrthogonalizeColumnCGS(
        comm, std::span(Q), R.col(j).data(), true, &M_mag, &work);
    if (!(norm <= 100.0 * std::numeric_limits<double>::epsilon() * norm0))
    {
      R(Q.size() - 1, j) = norm;
      Q.back() *= 1.0 / norm;
    }
    else
    {
      Q.pop_back();
    }
  }
  const auto r = Q.size();
  reduced_curl_R = R.topRows(r);
  auto forms_H = (r > 0) ? ProjectSymmetricOperators(comm, Q, pointers(ops_H, 1))
                         : std::vector<Eigen::MatrixXd>(ops_H.size() - 1);
  reduced_energy_E = std::move(forms_E[0]);
  reduced_domain_energy.clear();
  for (std::size_t i = 0; const auto &[idx, ops] : dom_post_op.M_i)
  {
    reduced_domain_energy.emplace(
        idx, std::make_pair(std::move(forms_E[i + 1]), std::move(forms_H[i])));
    i++;
  }
  auto form_E = forms_E.begin() + 1 + dom_post_op.M_i.size();
  auto unpack_fd = [&form_E](const DomainPostOperator::FrequencyDependentForms &forms)
  {
    ReducedFrequencyDependentForms reduced;
    for (const auto &[m, op] : forms)
    {
      reduced.emplace_back(m, std::move(*form_E++));
    }
    return reduced;
  };
  reduced_energy_E_fd = unpack_fd(dom_post_op.M_elec_fd);
  reduced_domain_energy_E_fd.clear();
  for (const auto &[idx, forms] : dom_post_op.M_elec_fd_i)
  {
    reduced_domain_energy_E_fd.emplace(idx, unpack_fd(forms));
  }
  reduced_postprocessing_ready = true;
}

template <ProblemType solver_t>
bool PostOperator<solver_t>::ReducedPostprocessingNeedsField(int ex_idx) const
  requires(solver_t == ProblemType::DRIVEN)
{
  // The full solution is needed only for the check against the full evaluation at the
  // first point of each excitation.
  return !reduced_postprocessing_checked.contains(ex_idx);
}

template <ProblemType solver_t>
std::map<int, Eigen::MatrixXd>
PostOperator<solver_t>::GetInterfaceElectricFieldEnergyMatrices(
    const std::vector<Vector> &basis)
  requires(solver_t == ProblemType::DRIVEN)
{
  return surf_post_op.GetInterfaceElectricFieldEnergyMatrices(
      static_cast<int>(basis.size()),
      [this, &basis](int k) -> mfem::ParGridFunction &
      {
        E->Real().SetFromTrueDofs(basis[k]);
        return E->Real();
      });
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureAndPrintReduced(int ex_idx, int step,
                                                    const ComplexVector *e,
                                                    std::complex<double> omega,
                                                    const Eigen::VectorXcd &y,
                                                    const RomOperator &rom_op)
  requires(solver_t == ProblemType::DRIVEN)
{
  BlockTimer bt0(Timer::POSTPRO);
  MFEM_VERIFY(reduced_postprocessing_ready && y.size() == reduced_energy_E.rows(),
              "Invalid reduced postprocessing state!");
  MFEM_VERIFY(e || !ReducedPostprocessingNeedsField(ex_idx),
              "Reduced postprocessing requires the expanded solution!");
  if (e)
  {
    SetEGridFunction(*e);
  }

  // The quadratic forms in real arithmetic, on the columns [Re{y}, Im{y}], with the
  // field-energy weight of the full evaluation.
  Eigen::MatrixX2d Y(y.size(), 2);
  Y << y.real(), y.imag();
  const Eigen::MatrixX2d RY = reduced_curl_R * Y;
  auto quadratic = [](const Eigen::MatrixXd &A, const Eigen::MatrixX2d &X)
  {
    return DomainPostOperator::EnergyWeight(true) *
           (X.array() * (A.selfadjointView<Eigen::Lower>() * X).array()).sum();
  };
  auto quadratic_E = [&](const Eigen::MatrixXd &A, const ReducedFrequencyDependentForms &fd,
                         DomainPostOperator::ElectricEnergy type)
  {
    double energy = quadratic(A, Y);
    for (const auto &[m, A_m] : fd)
    {
      energy += dom_post_op.GetFrequencyDependentEnergyWeight(m, omega.real(), type) *
                quadratic(A_m, Y);
    }
    return energy;
  };
  const double scale_H = 1.0 / (omega.real() * omega.real());
  // The same omissions as the full measurement (MeasureDomainFieldEnergy): without the
  // stored electric energy of a material, the electric energies with it and the electric
  // participations are left empty.
  const bool stored_E = dom_post_op.HasStoredElectricFieldEnergy();
  measurement_cache = {};
  measurement_cache.freq = omega;
  measurement_cache.ex_idx = ex_idx;
  if (stored_E)
  {
    measurement_cache.domain_E_field_energy_all = quadratic_E(
        reduced_energy_E, reduced_energy_E_fd, DomainPostOperator::ElectricEnergy::STORED);
  }
  measurement_cache.domain_E_field_energy_material = quadratic_E(
      reduced_energy_E, reduced_energy_E_fd, DomainPostOperator::ElectricEnergy::MATERIAL);
  measurement_cache.domain_H_field_energy_all =
      DomainPostOperator::EnergyWeight(true) * RY.squaredNorm() * scale_H;
  for (const auto &[idx, forms] : reduced_domain_energy)
  {
    auto &d = measurement_cache.domain_E_field_energy_i.emplace_back(
        Measurement::DomainData{idx, std::nullopt, std::nullopt});
    if (dom_post_op.HasStoredDomainElectricFieldEnergy(idx))
    {
      d.energy = quadratic_E(forms.first, reduced_domain_energy_E_fd.at(idx),
                             DomainPostOperator::ElectricEnergy::STORED);
      if (stored_E)
      {
        d.participation_ratio =
            ParticipationRatio(*d.energy, *measurement_cache.domain_E_field_energy_all);
      }
    }
    const double energy_H = quadratic(forms.second, RY) * scale_H;
    measurement_cache.domain_H_field_energy_i.push_back(
        {idx, energy_H,
         ParticipationRatio(energy_H, measurement_cache.domain_H_field_energy_all)});
  }

  // Lumped-port voltages and wave-port S-parameters are linear in the solution. The wave
  // port S-parameter is sᵀe / (sqrt(2) R) for the port mode s and its reaction R, relative
  // to the incident wave of sqrt(2) times the mode (WavePortData::GetSParameter), and every
  // PROM solve caches the pairings sᵀv of the basis vectors with the modes of all wave
  // ports for its wave-port terms.
  const Eigen::MatrixX2d port_V = reduced_port_V * Y;
  std::map<int, std::complex<double>> port_voltages;
  for (Eigen::Index i = 0; const auto &[idx, data] : fem_op->GetLumpedPortOp())
  {
    port_voltages[idx] = {port_V(i, 0), port_V(i, 1)};
    i++;
  }
  MeasureLumpedPorts(port_voltages);
  for (const auto &[idx, data] : fem_op->GetWavePortOp())
  {
    const auto *sV = rom_op.GetWavePortModePairing(idx);
    MFEM_VERIFY(sV && sV->size() == y.size(),
                "Missing or stale PROM mode pairing for wave port " << idx << "!");
    measurement_cache.wave_port_vi[idx].S =
        sV->cwiseProduct(y).sum() /
        (electromagnetics::UnitPowerAmplitude(true) * data.modal_reaction);
  }
  MeasureSParameter();

  const std::complex<double> freq =
      units.Dimensionalize<Units::ValueType::FREQUENCY>(omega) / (2 * std::numbers::pi);
  if (reduced_postprocessing_checked.contains(ex_idx))
  {
    post_op_csv.PrintAllCSVData(*this, measurement_cache, freq.real(), step, ex_idx);
    return;
  }

  // At the first point of each excitation, output the full evaluation and compare it with
  // the reduced one. Each kind of output is compared relative to its scale: the total
  // electric or magnetic energy for the energies, the largest value for the port values.
  // The reduced outputs need to match to a tenth of the PROM tolerance only (or to
  // round-off, about 1e-9, for tighter tolerances), while implementation errors give O(1)
  // differences. A NaN error fails the check.
  reduced_postprocessing_checked.insert(ex_idx);
  const Measurement reduced = std::move(measurement_cache);
  ComplexVector b(fem_op->GetCurlMatrix().Height());
  b.UseDevice(true);
  fem_op->GetCurlMatrix().Mult(e->Real(), b.Real());
  fem_op->GetCurlMatrix().Mult(e->Imag(), b.Imag());
  b *= -1.0 / (1i * omega);
  MeasureAndPrintAll(ex_idx, step, *e, b, omega);
  const auto &full = measurement_cache;
  auto worst = [](double a, double b) { return (std::isnan(a) || a >= b) ? a : b; };
  double rel_error = 0.0;
  auto compare = [&](const std::optional<double> &value, const std::optional<double> &exact,
                     double scale)
  {
    MFEM_VERIFY(value.has_value() == exact.has_value(),
                "Reduced and full postprocessing report different energies!");
    if (exact)
    {
      rel_error =
          worst(rel_error, std::abs(*value - *exact) / std::max(std::abs(scale), 1.0e-300));
    }
  };
  // The electric energies relative to the stored electric energy, or without one (a
  // frequency-dependent material without a stored energy) to the electric energy at the
  // permittivity of the materials.
  const double E_all =
      full.domain_E_field_energy_all.value_or(full.domain_E_field_energy_material);
  const double H_all = full.domain_H_field_energy_all;
  compare(reduced.domain_E_field_energy_all, full.domain_E_field_energy_all, E_all);
  compare(reduced.domain_E_field_energy_material, full.domain_E_field_energy_material,
          E_all);
  compare(reduced.domain_H_field_energy_all, H_all, H_all);
  for (std::size_t i = 0; i < full.domain_E_field_energy_i.size(); i++)
  {
    compare(reduced.domain_E_field_energy_i[i].energy,
            full.domain_E_field_energy_i[i].energy, E_all);
    compare(reduced.domain_H_field_energy_i[i].energy,
            full.domain_H_field_energy_i[i].energy, H_all);
  }
  auto compare_ports = [&](const auto &values, const auto &exact, auto get)
  {
    double error = 0.0, scale = 0.0;
    for (const auto &[idx, vi] : exact)
    {
      error = worst(error, std::abs(get(values.at(idx)) - get(vi)));
      scale = worst(scale, std::abs(get(vi)));
    }
    compare(error, 0.0, scale);
  };
  compare_ports(reduced.lumped_port_vi, full.lumped_port_vi,
                [](const auto &vi) { return vi.V; });
  compare_ports(reduced.wave_port_vi, full.wave_port_vi,
                [](const auto &vi) { return vi.S; });
  // Take the same decision on every process, since only the full path communicates.
  rel_error = std::isnan(rel_error) ? mfem::infinity() : rel_error;
  Mpi::GlobalMax(1, &rel_error, fem_op->GetComm());
  if (rel_error > reduced_postprocessing_tol)
  {
    reduced_postprocessing_ready = false;
    Mpi::Warning("Reduced postprocessing disagrees with full evaluation (relative error "
                 "{:.3e}); reverting to full postprocessing.\n",
                 rel_error);
  }
}

template <ProblemType solver_t>
std::optional<double> PostOperator<solver_t>::MeasureAndPrintAll(
    int step, const ComplexVector &e, const ComplexVector &b, std::complex<double> omega,
    double error_abs, double error_bkwd, int num_conv)
  requires(solver_t == ProblemType::EIGENMODE)
{
  BlockTimer bt0(Timer::POSTPRO);
  SetEGridFunction(e);
  SetBGridFunction(b);

  measurement_cache = {};
  measurement_cache.freq = omega;
  measurement_cache.eigenmode_Q =
      (omega == 0.0) ? mfem::infinity() : 0.5 * std::abs(omega) / std::abs(omega.imag());
  measurement_cache.error_abs = error_abs;
  measurement_cache.error_bkwd = error_bkwd;
  MeasureAllImpl();

  // Fraction of the field energy in the PML regions, which identifies the modes of the PML
  // (with the material properties of the background medium in the layer, see
  // DomainPostOperator). The electric energy outside of the PML regions is the stored
  // energy, or the energy at the permittivity of the frequency-dependent materials if a
  // material has no stored energy.
  const bool has_pml = dom_post_op.HasPML();
  if (has_pml)
  {
    const double energy_pml = dom_post_op.GetPMLElectricFieldEnergy(*E) +
                              dom_post_op.GetPMLMagneticFieldEnergy(*B);
    const double energy_all = measurement_cache.domain_E_field_energy_all.value_or(
                                  measurement_cache.domain_E_field_energy_material) +
                              measurement_cache.domain_H_field_energy_all + energy_pml;
    measurement_cache.pml_energy_fraction =
        (energy_all > 0.0) ? energy_pml / energy_all : 0.0;
  }

  // Mini pretty-print table of eig summaries.
  if (Mpi::Root(fem_op->GetComm()))
  {
    Table table;
    int idx_pad = 1 + static_cast<int>(std::log10(num_conv));
    table.col_options = {6, 6};
    table.insert(Column("idx", "m", idx_pad, {}, {}, "") << step + 1);
    table.insert(Column("f_re", "Re{f} (GHz)")
                 << (units.Dimensionalize<Units::ValueType::FREQUENCY>(omega.real())) /
                        (2 * std::numbers::pi));
    table.insert(Column("f_im", "Im{f} (GHz)")
                 << (units.Dimensionalize<Units::ValueType::FREQUENCY>(omega.imag())) /
                        (2 * std::numbers::pi));
    table.insert(Column("q", "Q") << measurement_cache.eigenmode_Q);
    table.insert(Column("err_back", "Error (Bkwd.)") << error_bkwd);
    table.insert(Column("err_abs", "Error (Abs.)") << error_abs);
    if (has_pml)
    {
      table.insert(Column("pml", "PML fraction") << measurement_cache.pml_energy_fraction);
    }
    table[0].print_as_int = true;
    Mpi::Print("{}", (step == 0) ? table.format_table() : table.format_row(0));
  }

  int print_idx = step + 1;
  post_op_csv.PrintAllCSVData(*this, measurement_cache, print_idx, step);
  PrintSurfaceResponseCorrection(print_idx, 0);
  AddSurfaceParticipationRows(
      print_idx,
      units.Dimensionalize<Units::ValueType::FREQUENCY>(omega.real()) /
          (2 * std::numbers::pi),
      0);
  if (impedance_film_rule)
  {
    // The impedance-metal rule (RECORD): the candidate, after everything of record.
    MeasureAndPrintImpedanceRuleCandidate(print_idx, 0, step, e);
  }
  if (ShouldWriteParaviewFields(step))
  {
    WriteParaviewFields(step, print_idx);
    Mpi::Print(" Wrote mode {:d} to disk (Paraview)\n", print_idx);
  }
  if (ShouldWriteGridFunctionFields(step))
  {
    WriteMFEMGridFunctions(step, print_idx);
    Mpi::Print(" Wrote mode {:d} to disk (grid function)\n", print_idx);
  }
  ClearSurfaceResponseCorrectedField();
  return measurement_cache.TotalFieldEnergy();
}

template <ProblemType solver_t>
double PostOperator<solver_t>::MeasureAndPrintAll(int step, const Vector &v,
                                                  const Vector &e, int idx)
  requires(solver_t == ProblemType::ELECTROSTATIC)
{
  BlockTimer bt0(Timer::POSTPRO);
  SetVGridFunction(v);
  SetEGridFunction(e);

  measurement_cache = {};
  MeasureAllImpl();

  int print_idx = step + 1;
  if (interface_tables_from_response_matrices)
  {
    // The source's normalization of its rows in surface-Q.csv and surface-Q-edge.csv,
    // written after the loop (PrintInterfaceTablesFromResponseMatrices).
    interface_table_rows.push_back(
        {print_idx, step, measurement_cache.ElectricEnergyNormalization()});
  }
  post_op_csv.PrintAllCSVData(*this, measurement_cache, print_idx, step);
  if (ShouldWriteParaviewFields(step))
  {
    Mpi::Print("\n");
    WriteParaviewFields(step, idx);
    Mpi::Print(" Wrote fields to disk (Paraview) for source {:d}\n", idx);
  }
  if (ShouldWriteGridFunctionFields(step))
  {
    Mpi::Print("\n");
    WriteMFEMGridFunctions(step, idx);
    Mpi::Print(" Wrote fields to disk (grid function) for source {:d}\n", idx);
  }
  return measurement_cache.TotalFieldEnergy().value();
}

template <ProblemType solver_t>
void PostOperator<solver_t>::PrintInterfaceTablesFromResponseMatrices(
    const std::map<int, std::vector<SurfacePostOperator::InterfaceResponseMatrix>>
        &matrices)
  requires(solver_t == ProblemType::ELECTROSTATIC)
{
  // MeasureInterfaceEFieldEnergy's rows of each source i, from the diagonal: its energy is
  // energy_total(i, i), its edge energies the edge windows' diagonal sums.
  for (const auto &row : interface_table_rows)
  {
    Measurement cache;
    for (const auto &[idx, data] : surf_post_op.eps_surfs)
    {
      const auto &entries = matrices.at(idx);
      const int i = row.step;
      if (!row.energy_normalization || entries.empty())
      {
        break;
      }
      const double normalization = *row.energy_normalization;
      const double energy = entries.front().energy_total(i, i);
      const double p = energy / normalization;
      const double loss_tangent = surf_post_op.GetInterfaceLossTangent(idx);
      const double q =
          (p == 0.0 || loss_tangent == 0.0) ? mfem::infinity() : 1.0 / (loss_tangent * p);
      cache.interface_eps_i.push_back({idx, energy, loss_tangent, p, q});
      for (const auto &entry : entries)
      {
        MFEM_VERIFY(entry.energy_outside_diagonal.size() > std::size_t(i) &&
                        entry.energy_annulus_diagonal.size() > std::size_t(i),
                    "Response matrices without the edge windows' diagonal!");
        const double outside = entry.energy_outside_diagonal[i];
        const double annulus = entry.energy_annulus_diagonal[i];
        cache.interface_edge_i.push_back({idx, entry.distance, outside,
                                          outside / normalization, annulus,
                                          annulus / normalization});
      }
    }
    post_op_csv.PrintInterfaceTables(*this, cache, row.print_idx, row.step);
  }
}
template <ProblemType solver_t>
double PostOperator<solver_t>::MeasureAndPrintAll(int step, const Vector &a,
                                                  const Vector &b, int idx)
  requires(solver_t == ProblemType::MAGNETOSTATIC)
{
  BlockTimer bt0(Timer::POSTPRO);
  if (fem_op->IsBroken())
  {
    // The output fields are those of the original DOFs (one side of each two-sided film),
    // the energies are those of the broken solution.
    Vector a0, b0;
    fem_op->GetFirstVersion(fem_op->GetSolutionNDSpace(), a, a0);
    fem_op->GetFirstVersion(fem_op->GetSolutionCurlSpace(), b, b0);
    SetAGridFunction(a0);
    SetBGridFunction(b0);
    GetSolutionLVector(a, a_l);
  }
  else
  {
    SetAGridFunction(a);
    SetBGridFunction(b);
  }

  measurement_cache = {};
  MeasureAllImpl();

  int print_idx = step + 1;
  post_op_csv.PrintAllCSVData(*this, measurement_cache, print_idx, step);
  if (ShouldWriteParaviewFields(step))
  {
    Mpi::Print("\n");
    WriteParaviewFields(step, idx);
    Mpi::Print(" Wrote fields to disk (Paraview) for source {:d}\n", idx);
  }
  if (ShouldWriteGridFunctionFields(step))
  {
    Mpi::Print("\n");
    WriteMFEMGridFunctions(step, idx);
    Mpi::Print(" Wrote fields to disk (grid function) for source {:d}\n", idx);
  }
  return measurement_cache.TotalFieldEnergy().value();
}

template <ProblemType solver_t>
double PostOperator<solver_t>::MeasureAndPrintAll(
    int step, const Vector &e, const Vector &b, double time, double J_coef,
    const std::map<int, double> &lumped_port_flux_linkage)
  requires(solver_t == ProblemType::TRANSIENT)
{
  BlockTimer bt0(Timer::POSTPRO);
  // SD-504 (ruling 1574 (3)): with interface "FluxRecovery" the measurement reads the
  // recovered D of this time step, which the driver sets before measuring.
  MFEM_VERIFY(!NeedsRecoveredElectricFlux() || recovered_flux_set,
              "Transient interface \"FluxRecovery\" postprocessing requires the recovered "
              "electric flux of the current time step (SetRecoveredElectricFlux)!");
  recovered_flux_set = false;
  SetEGridFunction(e);
  SetBGridFunction(b);
  this->lumped_port_flux_linkage = lumped_port_flux_linkage;

  measurement_cache = {};
  measurement_cache.Jcoeff_excitation = J_coef;
  MeasureAllImpl();

  // Time must be converted before passing into csv due to the shared PrintAllCSVData
  // method.
  time = units.Dimensionalize<Units::ValueType::TIME>(time);
  post_op_csv.PrintAllCSVData(*this, measurement_cache, time, step);
  if (ShouldWriteParaviewFields(step))
  {
    Mpi::Print("\n");
    WriteParaviewFields(time, double(step) / output_delta_post);
    Mpi::Print(" Wrote fields to disk (Paraview) at step {:d}\n", step + 1);
  }
  if (ShouldWriteGridFunctionFields(step))
  {
    Mpi::Print("\n");
    WriteMFEMGridFunctions(time, double(step) / output_delta_post);
    Mpi::Print(" Wrote fields to disk (grid function) at step {:d}\n", step + 1);
  }
  return measurement_cache.TotalFieldEnergy().value();
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureFinalize(const ErrorIndicator &indicator)
{
  BlockTimer bt0(Timer::POSTPRO);
  post_op_csv.FinalizeCSVData();
  // Pass nullptr for the indicator if it is empty (no AMR), so the write functions
  // skip the indicator grid function but still save the mesh and rank partition. A process
  // without elements has no local indicators, and must make the same calls as the others.
  const ErrorIndicator *ind_ptr = (indicator.NumSamples() > 0) ? &indicator : nullptr;
  if (ind_ptr)
  {
    auto indicator_stats = indicator.GetSummaryStatistics(fem_op->GetComm());
    post_op_csv.PrintErrorIndicator(Mpi::Root(fem_op->GetComm()), indicator_stats);
  }
  if (ShouldWriteParaviewFields())
  {
    WriteParaviewFieldsFinal(ind_ptr);
  }
  if (ShouldWriteGridFunctionFields())
  {
    WriteMFEMGridFunctionsFinal(ind_ptr);
  }
}

template <ProblemType solver_t>
std::optional<double>
PostOperator<solver_t>::MeasureDomainFieldEnergyOnly(const ComplexVector &e,
                                                     const ComplexVector &b, double omega)
  requires(solver_t == ProblemType::DRIVEN)
{
  SetEGridFunction(e);
  SetBGridFunction(b);
  measurement_cache.freq = omega;
  MeasureDomainFieldEnergy();
  Mpi::Barrier(fem_op->GetComm());

  // Return total domain energy for normalizing error indicator.
  return measurement_cache.TotalFieldEnergy();
}

template <ProblemType solver_t>
std::optional<double> PostOperator<solver_t>::MeasureAndPrintAll(
    int step, const ComplexVector &et, const ComplexVector &en, std::complex<double> kn,
    double omega, double error_abs, double error_bkwd, int num_conv)
  requires(solver_t == ProblemType::BOUNDARYMODE)
{
  BlockTimer bt0(Timer::POSTPRO);

  // Poynting power for impedance postprocessing. After the driver's power normalization
  // |P| ≈ 1, but phase matters for the Z0 = V*conj(V) / (2P) formula.
  const std::complex<double> P = fem_op->ComputePoyntingPower(omega, kn, et, en);

  SetEGridFunction(et);

  // Set the normal (out-of-plane) E component on H1 space.
  En->Real().SetFromTrueDofs(en.Real());
  En->Imag().SetFromTrueDofs(en.Imag());
  En->Real().ExchangeFaceNbrData();
  En->Imag().ExchangeFaceNbrData();

  // Compute Bz = curl_t(Et) / (iω) as a scalar (Hz) on the L2 curl space.
  // B_r = curl(Et_i) / ω,  B_i = -curl(Et_r) / ω  (from 1/(iω) = -i/ω).
  {
    auto &nd_fs = fem_op->GetNDSpace();
    auto &l2_fs = fem_op->GetCurlSpace();
    const auto &Curl = l2_fs.GetDiscreteInterpolator(nd_fs);

    const int nd_sz = nd_fs.GetTrueVSize();
    const int l2_sz = l2_fs.GetTrueVSize();
    ComplexVector b(l2_sz);
    b.UseDevice(true);

    // Get Et true DOFs.
    Vector etr(nd_sz), eti(nd_sz);
    etr.UseDevice(true);
    eti.UseDevice(true);
    E->Real().GetTrueDofs(etr);
    E->Imag().GetTrueDofs(eti);

    // Apply curl: curl(Et_r) and curl(Et_i).
    Vector curl_etr(l2_sz), curl_eti(l2_sz);
    curl_etr.UseDevice(true);
    curl_eti.UseDevice(true);
    Curl.Mult(etr, curl_etr);
    Curl.Mult(eti, curl_eti);

    // B = curl(Et) / (iω) = curl(Et) × (-i/ω)
    // B_r = curl(Et_i) / ω,  B_i = -curl(Et_r) / ω
    b.Real() = curl_eti;
    b.Real() *= 1.0 / omega;
    b.Imag() = curl_etr;
    b.Imag() *= -1.0 / omega;

    SetBGridFunction(b);
  }

  // Compute full in-plane B: Bt = -(kn/omega)(z_hat x Et) + (1/(i*omega))(grad_t(Ez) x
  // z_hat) This is the dominant B component for a propagating mode. Project onto ND space.
  {
    ModeInPlaneBCoefficient bt_real_coeff(E->Real(), E->Imag(), En->Real(), En->Imag(),
                                          kn.real(), kn.imag(), omega, true);
    ModeInPlaneBCoefficient bt_imag_coeff(E->Real(), E->Imag(), En->Real(), En->Imag(),
                                          kn.real(), kn.imag(), omega, false);
    Bt_inplane->Real().ProjectCoefficient(bt_real_coeff);
    Bt_inplane->Imag().ProjectCoefficient(bt_imag_coeff);
    Bt_inplane->Real().ExchangeFaceNbrData();
    Bt_inplane->Imag().ExchangeFaceNbrData();
  }
  // z_hat x Bt from the true dofs of Et and En, exact in the ND space.
  {
    ComplexVector w(et.Size()), grad_en(et.Size());
    w.UseDevice(true);
    grad_en.UseDevice(true);
    Grad->Mult(en.Real(), grad_en.Real());
    Grad->Mult(en.Imag(), grad_en.Imag());
    w = et;
    w *= kn / omega;
    w.AXPY(std::complex<double>(0.0, -1.0 / omega), grad_en);
    zxBt->Real().SetFromTrueDofs(w.Real());
    zxBt->Imag().SetFromTrueDofs(w.Imag());
  }

  measurement_cache = {};
  measurement_cache.freq = omega;
  measurement_cache.error_abs = error_abs;
  measurement_cache.error_bkwd = error_bkwd;

  // Store nondimensional mode data (dimensionalized in Measurement::Dimensionalize).
  std::complex<double> n_eff = kn / omega;
  measurement_cache.mode_data.kn = kn;
  measurement_cache.mode_data.n_eff = n_eff;

  struct LineIntegralKey
  {
    bool has_coords = false;
    std::vector<double> path_data;
    std::vector<int> marker_data;

    auto operator<=>(const LineIntegralKey &) const = default;
  };
  auto MakeLineIntegralKey = [](const std::vector<mfem::Vector> &path, bool has_coords,
                                const mfem::Array<int> &marker)
  {
    LineIntegralKey key;
    key.has_coords = has_coords;
    if (has_coords)
    {
      for (const auto &pt : path)
      {
        for (int d = 0; d < pt.Size(); d++)
        {
          key.path_data.push_back(pt(d));
        }
      }
    }
    else
    {
      key.marker_data.reserve(marker.Size());
      for (int i = 0; i < marker.Size(); i++)
      {
        key.marker_data.push_back(marker[i]);
      }
    }
    return key;
  };
  std::map<LineIntegralKey, std::complex<double>> voltage_cache, current_cache;

  // Helper: compute voltage V = ∫ E · dl via coordinate path or boundary attributes.
  auto ComputeVoltage = [this, &MakeLineIntegralKey, &voltage_cache](
                            const std::vector<mfem::Vector> &path, bool has_coords,
                            mfem::Array<int> marker, const fem::LineIntegrator *integrator,
                            const GridFunction &field) -> std::complex<double>
  {
    auto key = MakeLineIntegralKey(path, has_coords, marker);
    if (auto it = voltage_cache.find(key); it != voltage_cache.end())
    {
      return it->second;
    }

    std::complex<double> V(0.0, 0.0);
    if (has_coords)
    {
      MFEM_VERIFY(integrator, "Missing line integrator for coordinate voltage path!");
      V = integrator->Integrate(field);
    }
    else if (marker.Size() > 0)
    {
      auto &nd_fespace = fem_op->GetNDSpace();
      const int nd_size = nd_fespace.GetTrueVSize();
      mfem::ConstantCoefficient one(1.0);
      mfem::ParLinearForm v_lf(&nd_fespace.Get());
      v_lf.AddBoundaryIntegrator(new mfem::VectorFEBoundaryFluxLFIntegrator(one), marker);
      v_lf.UseFastAssembly(false);
      v_lf.Assemble();
      Vector v_lf_tdof(nd_size);
      v_lf.ParallelAssemble(v_lf_tdof);
      Vector fr(nd_size), fi(nd_size);
      field.Real().GetTrueDofs(fr);
      field.Imag().GetTrueDofs(fi);
      V.real(linalg::Dot(nd_fespace.GetComm(), v_lf_tdof, fr));
      V.imag(linalg::Dot(nd_fespace.GetComm(), v_lf_tdof, fi));
    }
    voltage_cache.emplace(std::move(key), V);
    return V;
  };

  // Helper: compute current I = ∮ H · t dl via coordinate path or boundary attributes.
  auto ComputeCurrent = [this, &MakeLineIntegralKey, &current_cache](
                            const std::vector<mfem::Vector> &path, bool has_path,
                            mfem::Array<int> marker, const fem::LineIntegrator *integrator,
                            const GridFunction &field) -> std::complex<double>
  {
    auto key = MakeLineIntegralKey(path, has_path, marker);
    if (auto it = current_cache.find(key); it != current_cache.end())
    {
      return it->second;
    }

    std::complex<double> I(0.0, 0.0);
    if (has_path)
    {
      MFEM_VERIFY(integrator, "Missing line integrator for coordinate current path!");
      I = integrator->Integrate(field);
    }
    else if (marker.Size() > 0)
    {
      auto &nd_fespace = fem_op->GetNDSpace();
      const int nd_size = nd_fespace.GetTrueVSize();
      mfem::ConstantCoefficient one(1.0);
      mfem::ParLinearForm i_lf(&nd_fespace.Get());
      i_lf.AddBoundaryIntegrator(new mfem::VectorFEBoundaryFluxLFIntegrator(one), marker);
      i_lf.UseFastAssembly(false);
      i_lf.Assemble();
      Vector i_lf_tdof(nd_size);
      i_lf.ParallelAssemble(i_lf_tdof);
      Vector fr(nd_size), fi(nd_size);
      field.Real().GetTrueDofs(fr);
      field.Imag().GetTrueDofs(fi);
      I.real(linalg::Dot(nd_fespace.GetComm(), i_lf_tdof, fr));
      I.imag(linalg::Dot(nd_fespace.GetComm(), i_lf_tdof, fi));
    }
    current_cache.emplace(std::move(key), I);
    return I;
  };

  auto SameMarker = [](const mfem::Array<int> &a, const mfem::Array<int> &b)
  {
    if (a.Size() != b.Size())
    {
      return false;
    }
    for (int i = 0; i < a.Size(); i++)
    {
      if (a[i] != b[i])
      {
        return false;
      }
    }
    return true;
  };
  auto SamePath = [](const std::vector<mfem::Vector> &a, const std::vector<mfem::Vector> &b)
  {
    if (a.size() != b.size())
    {
      return false;
    }
    for (std::size_t i = 0; i < a.size(); i++)
    {
      if (a[i].Size() != b[i].Size())
      {
        return false;
      }
      for (int d = 0; d < a[i].Size(); d++)
      {
        if (a[i](d) != b[i](d))
        {
          return false;
        }
      }
    }
    return true;
  };
  auto SameVoltageConfig =
      [&](const ImpedancePostproConfig &imp, const VoltagePostproConfig &vol)
  {
    return imp.has_voltage_coordinates == vol.has_coordinates &&
           (imp.has_voltage_coordinates
                ? SamePath(imp.voltage_path, vol.voltage_path)
                : SameMarker(imp.voltage_marker, vol.voltage_marker));
  };
  std::set<int> filled_voltage_postpro;

  // The current I = ∮ H · t dl needs Ht = μ⁻¹ Bt. The tangential values of the elements
  // sharing an edge differ, so take their mean, which does not depend on the partitioning.
  std::unique_ptr<GridFunction> Ht_inplane;
  if (HasCurrent())
  {
    const auto &mat_op = fem_op->GetMaterialOp();
    Ht_inplane = std::make_unique<GridFunction>(fem_op->GetNDSpace(), true);
    ModeInPlaneHCoefficient ht_real_coeff(mat_op, E->Real(), E->Imag(), En->Real(),
                                          En->Imag(), kn.real(), kn.imag(), omega, true);
    ModeInPlaneHCoefficient ht_imag_coeff(mat_op, E->Real(), E->Imag(), En->Real(),
                                          En->Imag(), kn.real(), kn.imag(), omega, false);
    Ht_inplane->Real().ProjectDiscCoefficient(ht_real_coeff,
                                              mfem::GridFunction::ARITHMETIC);
    Ht_inplane->Imag().ProjectDiscCoefficient(ht_imag_coeff,
                                              mfem::GridFunction::ARITHMETIC);
  }

  // Compute impedance for each configured entry. P is the Poynting power of the
  // power-normalized mode (|P| ≈ 1), computed by the caller on the mode eigensolver.
  for (const auto &[idx, cfg] : impedance_postpro)
  {
    auto V = ComputeVoltage(cfg.voltage_path, cfg.has_voltage_coordinates,
                            cfg.voltage_marker, cfg.voltage_integrator.get(), *E);
    auto &result = measurement_cache.mode_data.impedance[idx];
    if (auto vol_it = voltage_postpro.find(idx);
        vol_it != voltage_postpro.end() && SameVoltageConfig(cfg, vol_it->second))
    {
      measurement_cache.mode_data.voltage[idx] = {V};
      filled_voltage_postpro.insert(idx);
    }

    // Power-voltage impedance Z_PV = |V|² / 2P* with the complex (time-averaged) power P of
    // the mode: for a TEM mode, P = V I* / 2 and Z_PV = V / I is the complex characteristic
    // impedance of the line, real for a lossless mode.
    if (std::abs(P) > 1e-30)
    {
      result.Z0 = (V * std::conj(V)) / (2.0 * std::conj(P));
      result.has_impedance = true;
    }

    // Voltage-current impedance Z_VI = V / I, oriented with the mode power (Re{V I* / P} >
    // 0, as P = V I* / 2 for a TEM mode), so that it does not depend on the directions of
    // the voltage path and of the current loop. For a TEM mode, Z_VI = Z_PV.
    if (cfg.has_current)
    {
      auto I = ComputeCurrent(cfg.current_path, cfg.has_current_path, cfg.current_marker,
                              cfg.current_integrator.get(), *Ht_inplane);
      if (std::abs(I) > 1e-30)
      {
        result.Z_VI = V / I;
        if ((V * std::conj(I) * std::conj(P)).real() < 0.0)
        {
          result.Z_VI = -result.Z_VI;
        }
        result.has_vi_impedance = true;
      }
    }
  }

  // Compute voltage for each configured voltage-only entry.
  for (const auto &[idx, cfg] : voltage_postpro)
  {
    if (filled_voltage_postpro.contains(idx))
    {
      continue;
    }
    auto V = ComputeVoltage(cfg.voltage_path, cfg.has_coordinates, cfg.voltage_marker,
                            cfg.voltage_integrator.get(), *E);
    measurement_cache.mode_data.voltage[idx] = {V};
  }

  // Compute electric field energy via the domain post operator.
  MeasureAllImpl();

  // Pretty-print mode summary using Table (matches eigenmode solver style).
  if (Mpi::Root(fem_op->GetComm()))
  {
    Table table;
    int idx_pad = 1 + static_cast<int>(std::log10(std::max(num_conv, 1)));
    table.col_options = {6, 6};
    table.insert(Column("m", "m", idx_pad, {}, {}, "") << (step + 1));
    const double kc = 1.0 / units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    table.insert(Column("kn_re", "Re{kn} (1/m)") << kn.real() * kc);
    table.insert(Column("kn_im", "Im{kn} (1/m)") << kn.imag() * kc);
    table.insert(Column("neff_re", "Re{n_eff}") << n_eff.real());
    table.insert(Column("neff_im", "Im{n_eff}") << n_eff.imag());
    table.insert(Column("err_back", "Error (Bkwd.)") << error_bkwd);
    table.insert(Column("err_abs", "Error (Abs.)") << error_abs);
    table[0].print_as_int = true;
    Mpi::Print("{}", (step == 0) ? table.format_table() : table.format_row(0));
  }

  int print_idx = step + 1;
  post_op_csv.PrintAllCSVData(*this, measurement_cache, print_idx, step);
  PrintSurfaceResponseCorrection(print_idx, 0);
  if (ShouldWriteParaviewFields(step))
  {
    WriteParaviewFields(step, print_idx);
    Mpi::Print(" Wrote mode {:d} to disk (Paraview)\n", print_idx);
  }
  if (ShouldWriteGridFunctionFields(step))
  {
    WriteMFEMGridFunctions(step, print_idx);
    Mpi::Print(" Wrote mode {:d} to disk (grid function)\n", print_idx);
  }
  return measurement_cache.domain_E_field_energy_all;
}

// Explicit template instantiation.

// The impedance-metal rule (ImpedanceMetalRule "Record"; decisions 2006 / 2012;
// EXPERIMENTAL; STAGEA-NOTE): everything below is a CANDIDATE, NEVER OF RECORD: it reads
// the operator of record only through its const accessors and writes only the files named
// surface-response-impedance-*.csv and the palace.json block
// SurfaceResponse.ImpedanceRuleCandidate.
template <ProblemType solver_t>
void PostOperator<solver_t>::SetUpImpedanceRuleCandidate(const IoData &iodata,
                                                         const SpaceOperator &space_op,
                                                         double record_setup_seconds,
                                                         long record_setup_bytes)
{
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
  {
    using ResponseCorrectionData = config::ElectrostaticSolverData::ResponseCorrectionData;
    const auto &response = *iodata.solver.surface_response_correction;
    const MPI_Comm comm = space_op.GetComm();
    auto &record = impedance_candidate_record;
    record = nlohmann::json::object();
    record["Record"] = "CANDIDATE: NOT OF RECORD";
    record["Mode"] = "Record";
    record["Rule"] = "decisions 2006 / 2012: the library's film = a perfect conductor or a "
                     "purely inductive Impedance sheet (Rs = 0, Cs = 0, any Ls): an "
                     "ASSUMPTION; ImpedanceMetalFilmOverrides printed";
    nlohmann::json out_of_stage = nlohmann::json::array();
    auto OutOfStage = [&](const std::string &line)
    {
      Mpi::Print("Impedance-metal rule (RECORD): {}\n", line);
      out_of_stage.push_back(line);
    };
    Mpi::Print("\n");
    if (response.patch_construction == ResponseCorrectionData::PatchConstruction::LEGACY)
    {
      OutOfStage("PatchConstruction Legacy: no law service (no candidate, no law reading)");
      record["OutOfStage"] = out_of_stage;
      return;
    }
    if (!impedance_film_rule)
    {
      OutOfStage("a two-dimensional mesh is out of stage A (no candidate, no law reading)");
      record["OutOfStage"] = out_of_stage;
      return;
    }
    for (const auto &line : impedance_film_rule->lines)
    {
      Mpi::Print("{}\n", line);
    }
    record["Lines"] = impedance_film_rule->lines;
    nlohmann::json attributes = nlohmann::json::array();
    for (const auto &[attribute, entry] : impedance_film_rule->attributes)
    {
      attributes.push_back({{"Attribute", attribute},
                            {"Law", entry.law},
                            {"Service", FilmServiceName(entry.service)},
                            {"Overridden", entry.overridden}});
    }
    record["Attributes"] = std::move(attributes);
    if (response.IncludesSelfConsistent())
    {
      OutOfStage("the self-consistent candidate is out of stage A: the candidate is "
                 "postprocessing-only (fixed-trace energies)");
    }
    if (surface_response_op->HasMagneticLeaves())
    {
      OutOfStage("the magnetic term on substituted patches is out of stage A: the "
                 "candidate tables carry electric energies only");
    }
    Mpi::Print("impedance-metal rule: RECORD: corrected values of record are unchanged; "
               "candidate values in surface-response-impedance-candidate.csv\n");
    double candidate_setup_seconds = 0.0;
    long candidate_setup_bytes = 0;
    {
      // Ruling 2024: the candidate is ALWAYS built (a twin of the operator of record when
      // the film rule substitutes nothing); the law reading runs only on it. Its output is
      // bracketed by the begin / end lines.
      // Whether it is a twin is decided on its built statuses below (decision 2063).
      Mpi::Print("Impedance-metal rule (CANDIDATE: NOT OF RECORD): begin: building the "
                 "candidate operator (the film rule at its seam)\n");
      const auto start = std::chrono::steady_clock::now();
      const long bytes = memory_reporting::GetCurrentMemory();
      // Its OWN geometry cache (never the record's): across AMR iterations the candidate
      // keeps the initial mesh's patch layout, as the operator of record does. Its phases
      // book into its own timer category (decision 2063 MINOR-4).
      {
        RedirectingBlockTimer candidate_timer(Timer::CONSTRUCT_IMPEDANCE_RULE);
        impedance_candidate_op = std::make_unique<SurfaceResponseOperator>(
            iodata, space_op, impedance_candidate_geometry, impedance_film_rule.get(),
            true);
      }
      impedance_candidate_op->SetPatchRecordResidency(
          SurfaceResponseOperator::PatchRecordResidency::ROOT_ONLY);
      // Its conductor-consistency Records go to its own scratch file (as the record's do),
      // never to memory; written under the candidate diagnostics directory at the end
      // (WriteImpedanceRuleCandidateRecords; decision 2063 MINOR-3).
      impedance_candidate_op->SpillConductorConsistencyRecords(
          iodata.problem.output,
          ".palace-impedance-candidate-conductor-consistency-records.spill");
      candidate_setup_seconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
      candidate_setup_bytes = memory_reporting::GetCurrentMemory() - bytes;
      Mpi::Print("Impedance-metal rule (CANDIDATE: NOT OF RECORD): end: the candidate "
                 "operator is built\n");
      impedance_candidate_acts = impedance_candidate_op->ImpedanceRuleActs();
      record["Candidate"] = "a candidate operator beside the operator of record";
      record["RuleActs"] = impedance_candidate_acts;
      Mpi::Print(
          "Impedance-metal rule (RECORD): {}\n",
          impedance_candidate_acts
              ? "the rule acts on the candidate's features (substituted or refused): "
                "the candidate differs from the record where it acts"
              : "nothing substituted and nothing refused: the candidate is a twin of the "
                "operator of record; every measurement checks candidate = record cell for "
                "cell");
      if (!impedance_candidate_op->IsRawFallback())
      {
        for (const auto &portion : impedance_candidate_op->GetUncoveredPortions())
        {
          impedance_candidate_uncovered.push_back(
              {portion.p0, portion.p1, portion.topology, portion.feature});
        }
        for (const auto &portion : impedance_candidate_op->GetDomainBoundaryPortions())
        {
          impedance_candidate_domain_boundary.push_back(
              {portion.p0, portion.p1, portion.topology, portion.feature});
        }
        for (const auto &portion :
             impedance_candidate_op->GetSpatialClusterPriorityPortions())
        {
          impedance_candidate_spatial_cluster_priority.push_back(
              {portion.p0, portion.p1, portion.topology, portion.feature});
        }
      }
      // The candidate's per-feature law service (the design's s5 columns; root).
      std::map<std::string, int> counts;
      const auto &features = impedance_candidate_op->GetImpedanceLawFeatures();
      if (Mpi::Root(comm))
      {
        TableWithCSVFile table(surface_response_op->DiagnosticsPath(
            post_dir, "surface-response-impedance-features.csv",
            SurfaceResponseOperator::kImpedanceCandidateDiagnosticsDirectory));
        table.table.insert(Column::Text("candidate", "CANDIDATE: NOT OF RECORD"));
        table.table.insert(Column::Integer("feature", "feature"));
        table.table.insert(Column::Text("type", "Type"));
        table.table.insert(Column::Text("device_law", "DeviceLaw"));
        table.table.insert(Column::Text("served_film", "ServedFilm"));
        table.table.insert(Column::Text("law_status", "LawStatus"));
        table.table.insert(Column::Text("override", "Override"));
        table.table.insert(Column::Text("device_key_hash", "DeviceKeyHash"));
        table.table.insert(Column::Text("served_key_hash", "ServedKeyHash"));
        table.table.insert(Column::Text("model", "Matched model"));
        table.table.insert("length", "length (m)");
        for (const auto &feature : features)
        {
          counts[feature.status]++;
          table.table["candidate"] << std::string("CANDIDATE");
          table.table["feature"] << feature.feature;
          table.table["type"] << feature.type;
          // A text cell holds no comma (tablecsv.hpp): the law JSON's commas as ';'.
          std::string device_law = feature.device_law;
          std::replace(device_law.begin(), device_law.end(), ',', ';');
          table.table["device_law"] << device_law;
          table.table["served_film"]
              << std::string(feature.status == "NOT-DECLARED" ||
                                     feature.status == "NOT-SERVED-BY-OVERRIDE" ||
                                     feature.status == "LAW-JOINT"
                                 ? "none"
                                 : (feature.status == "EXACT" ? "device law (exact model)"
                                                              : "base film as PEC"));
          table.table["law_status"] << feature.status;
          table.table["override"] << feature.override_status;
          table.table["device_key_hash"] << CsvKey(feature.device_hash);
          table.table["served_key_hash"] << CsvKey(feature.served_hash);
          table.table["model"] << (feature.model.empty() ? std::string("-")
                                                         : feature.model);
          table.table["length"]
              << units.Dimensionalize<Units::ValueType::LENGTH>(feature.length);
        }
        table.WriteFullTableTrunc();
        nlohmann::json by_status = nlohmann::json::object();
        for (const auto &[status, count] : counts)
        {
          by_status[status] = count;
        }
        record["Features"] = std::move(by_status);
      }
    }
    // The cost (ruling 2012 Q1 (ii)): setup seconds (max over ranks) and the resident
    // memory added by each construction (per node, max over nodes).
    double seconds[2] = {record_setup_seconds, candidate_setup_seconds};
    Mpi::GlobalMax(2, seconds, comm);
    const auto record_memory =
        memory_reporting::ComputeNodeMemoryStats("record", record_setup_bytes, comm);
    const auto candidate_memory =
        memory_reporting::ComputeNodeMemoryStats("candidate", candidate_setup_bytes, comm);
    record["Cost"] = {{"RecordSetupSeconds", seconds[0]},
                      {"RecordSetupMemoryNodeMaxBytes", record_memory.max},
                      {"CandidateSetupSeconds", seconds[1]},
                      {"CandidateSetupMemoryNodeMaxBytes", candidate_memory.max},
                      {"LawReadingOn", "candidate"}};
    // A signed growth (a construction can return memory to the system: "-322.4M").
    auto SignedBytes = [](long bytes)
    {
      return (bytes < 0 ? "-" : "+") +
             memory_reporting::FormatBytes(std::abs(static_cast<double>(bytes)));
    };
    Mpi::Print("Impedance-metal rule (RECORD): cost: operator of record {:.2f} s, {} "
               "(node max); candidate {:.2f} s, {} (node max)\n",
               seconds[0], SignedBytes(record_memory.max), seconds[1],
               SignedBytes(candidate_memory.max));
    record["OutOfStage"] = out_of_stage;
    record["Measurements"] = nlohmann::json::array();
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::MeasureAndPrintImpedanceRuleCandidate(
    double output_index, int excitation, int source, const ComplexVector &e) const
{
  if constexpr (solver_t == ProblemType::DRIVEN || solver_t == ProblemType::EIGENMODE)
  {
    // Every phase of the candidate's measurement books into its own timer category
    // (decision 2063 MINOR-4): the record's categories are unchanged by Record.
    RedirectingBlockTimer candidate_timer(Timer::POSTPRO_IMPEDANCE_RULE);
    const auto start = std::chrono::steady_clock::now();
    const MPI_Comm comm = fem_op->GetComm();
    const bool root = Mpi::Root(comm);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    using VT = Units::ValueType;
    const double frequency =
        units.Dimensionalize<VT::FREQUENCY>(measurement_cache.freq.real()) / (2 * M_PI);
    const SurfaceResponseOperator *candidate = impedance_candidate_op.get();
    const auto electric_energy = measurement_cache.ElectricEnergyNormalization();
    MFEM_VERIFY(electric_energy, "Impedance-candidate normalization energy requires the "
                                 "stored electric field energy!");
    const double raw_normalization = *electric_energy;

    // The values of record of this measurement (read only): the record's corrected energy
    // where it applied a correction, else the raw energy (no correction applied today).
    std::map<int, double> record_corrected;
    double record_normalization = raw_normalization;
    bool record_applied = false;
    if (surface_response_measurement && surface_response_measurement->has_postprocessed)
    {
      record_applied = true;
      record_normalization = surface_response_measurement->corrected_normalization_energy;
      for (const auto &[index, interface] : surface_response_measurement->interfaces)
      {
        record_corrected[index] = interface.corrected_energy;
      }
    }

    // The candidate's values: its own operator (gate, response, kept-raw energies; always
    // built in RECORD, ruling 2024); raw where it applies no correction.
    MFEM_VERIFY(candidate, "Impedance-metal rule (RECORD): no candidate operator!");
    std::map<int, double> candidate_corrected, candidate_fabricated, candidate_kept;
    double candidate_normalization = raw_normalization;
    bool candidate_applied = false;
    Mpi::Print("Impedance-metal rule (CANDIDATE: NOT OF RECORD): begin: the candidate's "
               "measurement (source {:d})\n",
               source);
    if (!candidate->IsRawFallback())
    {
      auto &op = *impedance_candidate_op;
      if (op.HasConductorConsistencyProbes())
      {
        op.ApplyConductorConsistencyGate(e, source, frequency, false);
      }
      std::vector<SurfacePostOperator::UncoveredPerimeterPortion> conductor_consistency;
      for (const auto &portion : op.GetConductorConsistencyPortions())
      {
        conductor_consistency.push_back(
            {portion.p0, portion.p1, portion.topology, portion.feature});
      }
      // Ruling 2251: the candidate's targets with a Region count each patch's share inside
      // the region (the same rule as the operator of record; record-only).
      const std::set<int> region_targets =
          op.HasRegionClaims() ? surf_post_op.GetRegionInterfaces(op.GetTargetInterfaces())
                               : std::set<int>{};
      SurfaceResponseOperator::MaxwellResponse confidence;
      if (region_targets.empty())
      {
        confidence = op.GetMaxwellResponse(*E, measurement_cache.freq, false);
      }
      else
      {
        const auto missing_by_feature =
            SurfacePostOperator::CoverageMissingByFeature(impedance_candidate_uncovered);
        const std::vector<SurfacePostOperator::CoveragePartitionClass> kept_classes = {
            {"Missing", &missing_by_feature},
            {"DomainBoundary", &impedance_candidate_domain_boundary},
            {"SpatialClusterPriority", &impedance_candidate_spatial_cluster_priority},
            {"ConductorConsistency", &conductor_consistency}};
        const auto region_shares = SurfaceResponseOperator::ComputeRegionPatchShares(
            surf_post_op.GetInterfaceRegionPatchFootprints(
                region_targets, *E, D_recovered.get(), kept_classes,
                op.GetRegionClaimPortions(), op.GetRegionClaimPatches(),
                op.GetRegionReferencePoints()));
        confidence = op.GetMaxwellResponse(*E, measurement_cache.freq, false, nullptr,
                                           &region_shares);
        op.RecordRegionResponse(source, "Raw", confidence.region_targets,
                                confidence.fabricated_surface_energy,
                                confidence.fabricated_surface_energy_fixed_flux,
                                units.Dimensionalize<Units::ValueType::ENERGY>(1.0));
      }
      const auto targets = op.GetTargetInterfaces();
      auto Energy =
          [&](const std::vector<SurfacePostOperator::UncoveredPerimeterPortion> &portions)
      {
        std::map<int, double> energy;
        if (!portions.empty())
        {
          for (const auto &[index, value] : surf_post_op.GetInterfaceUncoveredEdgeEnergies(
                   targets, *E, D_recovered.get(), portions))
          {
            energy[index] = value.energy;
          }
        }
        return energy;
      };
      const auto uncovered = Energy(impedance_candidate_uncovered);
      const auto domain_boundary = Energy(impedance_candidate_domain_boundary);
      const auto priority = Energy(impedance_candidate_spatial_cluster_priority);
      const auto excluded = Energy(conductor_consistency);
      std::map<int, double> remainder;
      if (!confidence.loop_remainders.empty())
      {
        const auto portions = op.GetLoopRemainderPortions(confidence.loop_remainders);
        std::vector<SurfacePostOperator::UncoveredPerimeterPortion> perimeter;
        for (const auto &portion : portions.portions)
        {
          perimeter.push_back({portion.p0, portion.p1, portion.topology, portion.feature});
        }
        for (const auto &[index, rows] :
             surf_post_op.GetInterfaceWeightedPortionEdgeEnergies(
                 targets, *E, D_recovered.get(), perimeter, portions.weights))
        {
          for (const auto &[label, value] : rows)
          {
            (void)label;
            remainder[index] += value;
          }
        }
      }
      auto At = [](const std::map<int, double> &map, int index)
      {
        const auto it = map.find(index);
        return it == map.end() ? 0.0 : it->second;
      };
      const double radius = op.GetMatchingRadius();
      for (const auto &raw : measurement_cache.interface_eps_i)
      {
        candidate_corrected[raw.idx] = raw.energy;
        if (!targets.count(raw.idx))
        {
          continue;
        }
        const auto outside = std::find_if(
            measurement_cache.interface_edge_i.begin(),
            measurement_cache.interface_edge_i.end(),
            [&](const auto &edge)
            {
              return edge.idx == raw.idx && std::abs(edge.distance - radius) <=
                                                1.0e-10 * std::max(edge.distance, radius);
            });
        const auto fabricated = confidence.fabricated_surface_energy.find(raw.idx);
        if (outside == measurement_cache.interface_edge_i.end() ||
            fabricated == confidence.fabricated_surface_energy.end())
        {
          candidate_corrected[raw.idx] = nan;
          continue;
        }
        const double kept = At(uncovered, raw.idx) + At(domain_boundary, raw.idx) +
                            At(priority, raw.idx) + At(excluded, raw.idx) +
                            At(remainder, raw.idx);
        const auto box = confidence.region_targets.find(raw.idx);
        const double fabricated_energy = box != confidence.region_targets.end()
                                             ? box->second.fabricated_surface_energy
                                             : fabricated->second;
        candidate_fabricated[raw.idx] = fabricated_energy;
        candidate_kept[raw.idx] = kept;
        candidate_corrected[raw.idx] = outside->energy_outside + fabricated_energy + kept;
      }
      candidate_normalization = raw_normalization + confidence.domain_correction;
      candidate_applied = true;
    }
    Mpi::Print("Impedance-metal rule (CANDIDATE: NOT OF RECORD): end: the candidate's "
               "measurement\n");
    const SurfaceResponseOperator &reader = *candidate;
    // Ruling 2024 (2): when the rule acts on no feature the candidate is a twin of the
    // operator of record: candidate = record cell for cell, EXACTLY, or the run ends (the
    // twin construction itself would be wrong).
    nlohmann::json self_check;
    if (!impedance_candidate_acts)
    {
      MFEM_VERIFY(surface_response_op->IsRawFallback() == candidate->IsRawFallback(),
                  "Impedance-metal rule (RECORD): nothing is substituted but the candidate "
                  "twin and the operator of record differ in their raw fallback: the twin "
                  "construction is wrong (an ERROR of the run)!");
      if (!surface_response_op->IsRawFallback() && !surface_response_postprocess_enabled)
      {
        self_check = {{"Skipped", "the record evaluates no postprocessed response"}};
        Mpi::Print("Impedance-metal rule (RECORD): nothing substituted: the self-check "
                   "compares nothing (the record evaluates no postprocessed response)\n");
      }
      else
      {
        int cells = 1;
        bool equal = record_applied == candidate_applied &&
                     record_normalization == candidate_normalization;
        for (const auto &raw : measurement_cache.interface_eps_i)
        {
          const double r =
              record_corrected.count(raw.idx) ? record_corrected.at(raw.idx) : raw.energy;
          const double c = candidate_corrected.count(raw.idx)
                               ? candidate_corrected.at(raw.idx)
                               : raw.energy;
          equal = equal && (r == c || (std::isnan(r) && std::isnan(c)));
          cells++;
        }
        MFEM_VERIFY(equal,
                    "Impedance-metal rule (RECORD): nothing is substituted but the "
                    "candidate twin differs from the record (source "
                        << source
                        << "): the twin construction is wrong (an ERROR of the run)!");
        self_check = {{"Cells", cells}, {"Equal", true}};
        Mpi::Print(
            "Impedance-metal rule (RECORD): nothing substituted: candidate equals the "
            "record on {:d} cells\n",
            cells);
      }
    }
    impedance_candidate_measure_seconds +=
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    if (!root)
    {
      return;
    }

    // The candidate table (top level; small: one row per interface and measurement).
    if (!impedance_candidate_table)
    {
      impedance_candidate_table = std::make_unique<TableWithCSVFile>(
          post_dir / "surface-response-impedance-candidate.csv");
      auto &table = impedance_candidate_table->table;
      table.insert(Column::Text("candidate", "CANDIDATE: NOT OF RECORD"));
      table.insert("idx", solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m");
      table.insert(Column::Integer("excitation", "exc"));
      table.insert(Column::Integer("interface", "interface"));
      table.insert("energy_raw", "raw energy (J)");
      table.insert(Column::Integer("record_applied", "record corrected"));
      table.insert("energy_record", "energy of record (J)");
      table.insert("participation_record", "participation of record");
      // Ruling 2065 (2): the coverage status the record printed for this interface and
      // measurement (surface-Q-corrected.csv; empty where the record printed no row).
      table.insert(Column::Text("coverage_status_record", "coverage status of record"));
      table.insert(Column::Integer("candidate_applied", "candidate corrected"));
      table.insert("energy_candidate", "candidate energy (J)");
      table.insert("participation_candidate", "candidate participation");
      table.insert("relative_difference", "candidate / record - 1");
      table.insert("fabricated_candidate", "candidate fabricated energy (J)");
      table.insert("kept_raw_candidate", "candidate kept-raw energy (J)");
      table.insert("domain_candidate", "candidate corrected domain energy (J)");
      if constexpr (solver_t == ProblemType::EIGENMODE)
      {
        table["idx"].print_as_int = true;
      }
    }
    nlohmann::json interfaces = nlohmann::json::array();
    auto &table = impedance_candidate_table->table;
    for (const auto &raw : measurement_cache.interface_eps_i)
    {
      const double record_energy =
          record_corrected.count(raw.idx) ? record_corrected.at(raw.idx) : raw.energy;
      const double candidate_energy =
          candidate_corrected.count(raw.idx) ? candidate_corrected.at(raw.idx) : raw.energy;
      const double p_record = record_energy / record_normalization;
      const double p_candidate = candidate_energy / candidate_normalization;
      const double difference = p_candidate / p_record - 1.0;
      table["candidate"] << std::string("CANDIDATE");
      table["idx"] << output_index;
      table["excitation"] << excitation;
      table["interface"] << raw.idx;
      table["energy_raw"] << units.Dimensionalize<VT::ENERGY>(raw.energy);
      table["record_applied"] << (record_applied ? 1 : 0);
      table["energy_record"] << units.Dimensionalize<VT::ENERGY>(record_energy);
      table["participation_record"] << p_record;
      const auto status = impedance_record_coverage_status.find(raw.idx);
      const std::string coverage_status =
          status != impedance_record_coverage_status.end() ? status->second : std::string();
      table["coverage_status_record"] << coverage_status;
      table["candidate_applied"] << (candidate_applied ? 1 : 0);
      table["energy_candidate"] << units.Dimensionalize<VT::ENERGY>(candidate_energy);
      table["participation_candidate"] << p_candidate;
      table["relative_difference"] << difference;
      table["fabricated_candidate"]
          << (candidate_fabricated.count(raw.idx)
                  ? units.Dimensionalize<VT::ENERGY>(candidate_fabricated.at(raw.idx))
                  : nan);
      table["kept_raw_candidate"]
          << (candidate_kept.count(raw.idx)
                  ? units.Dimensionalize<VT::ENERGY>(candidate_kept.at(raw.idx))
                  : nan);
      table["domain_candidate"]
          << units.Dimensionalize<VT::ENERGY>(candidate_normalization);
      interfaces.push_back({{"Interface", raw.idx},
                            {"ParticipationOfRecord", p_record},
                            {"CoverageStatusOfRecord", coverage_status},
                            {"CandidateParticipation", p_candidate},
                            {"RelativeDifference", difference}});
    }
    impedance_candidate_table->WriteFullTableTrunc();
    impedance_record_coverage_status.clear();

    // The law reading of this measurement (the gate call of this source; diagnostics
    // directory: one row per read patch).
    const auto &readings = reader.GetLawReadings();
    if (!impedance_law_table)
    {
      impedance_law_table =
          std::make_unique<TableWithCSVFile>(surface_response_op->DiagnosticsPath(
              post_dir, "surface-response-impedance-law.csv",
              SurfaceResponseOperator::kImpedanceCandidateDiagnosticsDirectory));
      auto &law = impedance_law_table->table;
      law.insert(Column::Text("candidate", "CANDIDATE: NOT OF RECORD"));
      law.insert("idx", solver_t == ProblemType::DRIVEN ? "f (GHz)" : "m");
      law.insert(Column::Integer("source", "source"));
      law.insert(Column::Integer("patch", "patch"));
      law.insert(Column::Integer("model", "model"));
      law.insert(Column::Text("topology", "Topology"));
      law.insert(Column::Integer("feature", "feature"));
      law.insert(Column::Text("law_status", "LawStatus"));
      law.insert(Column::Text("leg_class", "LawLegClass"));
      law.insert(Column::Integer("legs", "legs read"));
      law.insert(Column::Integer("dropped_legs", "law lines off the mesh"));
      law.insert("normalization", "gate normalization (V)");
      law.insert("max_leg", "max |on-metal leg| (V)");
      law.insert("law_reading", "L");
      if constexpr (solver_t == ProblemType::EIGENMODE)
      {
        law["idx"].print_as_int = true;
      }
    }
    // Per (topology, leg class, law status): patches, read patches, max L, L above 1e-3 /
    // 2e-3 (the palace.json block; no tolerance exists: information).
    struct Family
    {
      int patches = 0, read = 0, above_1e3 = 0, above_2e3 = 0;
      double max_ratio = 0.0;
    };
    std::map<std::tuple<std::string, std::string, std::string>, Family> families;
    auto &law = impedance_law_table->table;
    for (const auto &reading : readings)
    {
      const int status = reader.ImpedanceLawStatusOfFeature(reading.feature);
      const std::string status_name =
          status < 0 ? std::string("NOT-IDENTIFIED")
                     : std::string(
                           ImpedanceLawStatusName(static_cast<ImpedanceLawStatus>(status)));
      const std::string &topology = reader.ModelTopology(reading.model);
      law["candidate"] << std::string("CANDIDATE");
      law["idx"] << output_index;
      law["source"] << reading.source;
      law["patch"] << reading.patch;
      law["model"] << reading.model;
      law["topology"] << topology;
      law["feature"] << reading.feature;
      law["law_status"] << status_name;
      law["leg_class"] << std::string(
          SurfaceResponseOperator::LawLegClassName(reading.leg_class));
      law["legs"] << reading.legs;
      law["dropped_legs"] << reading.dropped_legs;
      law["normalization"] << units.Dimensionalize<VT::VOLTAGE>(reading.normalization);
      law["max_leg"] << units.Dimensionalize<VT::VOLTAGE>(reading.max_leg);
      law["law_reading"] << reading.ratio;
      auto &family =
          families[{topology, SurfaceResponseOperator::LawLegClassName(reading.leg_class),
                    status_name}];
      family.patches++;
      if (std::isfinite(reading.ratio))
      {
        family.read++;
        family.max_ratio = std::max(family.max_ratio, reading.ratio);
        family.above_1e3 += reading.ratio > 1.0e-3 ? 1 : 0;
        family.above_2e3 += reading.ratio > 2.0e-3 ? 1 : 0;
      }
    }
    impedance_law_table->AppendRowsAndClear();
    nlohmann::json family_rows = nlohmann::json::array();
    for (const auto &[key, family] : families)
    {
      family_rows.push_back({{"Topology", std::get<0>(key)},
                             {"LawLegClass", std::get<1>(key)},
                             {"LawStatus", std::get<2>(key)},
                             {"Patches", family.patches},
                             {"Read", family.read},
                             {"MaxL", family.read > 0 ? family.max_ratio : nan},
                             {"Above1e-3", family.above_1e3},
                             {"Above2e-3", family.above_2e3}});
    }
    impedance_candidate_record["Measurements"].push_back(
        {{"Index", output_index},
         {"Excitation", excitation},
         {"Source", source},
         {"FrequencyGHz", frequency},
         {"LawReadingFrom", "candidate"},
         {"SelfCheck", self_check.is_null() ? nlohmann::json("the rule acts: no self-check")
                                            : self_check},
         {"Readings", static_cast<int>(readings.size())},
         {"Families", std::move(family_rows)},
         {"Interfaces", std::move(interfaces)}});
    impedance_candidate_record["Cost"]["CandidateMeasureSeconds"] =
        impedance_candidate_measure_seconds;
  }
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteImpedanceRuleCandidateRecords() const
{
  if (!impedance_candidate_op)
  {
    return;
  }
  // Root only (the spill exists there): the candidate's Records in the record's
  // directory-file form, marked, under the candidate diagnostics directory; then the
  // scratch file is removed.
  auto *spill = impedance_candidate_op->GetConductorConsistencyRecordsSpill();
  if (!spill)
  {
    return;
  }
  MFEM_VERIFY(spill->Flush(), "Writing the impedance-metal rule candidate's "
                              "conductor-consistency records to the scratch file \""
                                  << spill->Path() << "\" failed (a short write)!");
  nlohmann::json records;
  records["Candidate"] = "CANDIDATE: NOT OF RECORD";
  records["SurfaceResponse"]["Diagnostics"]["ConductorConsistency"]["Records"] =
      nlohmann::json::array();
  const auto path = surface_response_op->DiagnosticsPath(
      post_dir, SurfaceResponseOperator::kImpedanceCandidateRecordsFile,
      SurfaceResponseOperator::kImpedanceCandidateDiagnosticsDirectory);
  // A short write fails the stream, and WriteOutputFile aborts (as for palace.json).
  WriteOutputFile(path,
                  [&](std::ostream &output)
                  {
                    if (!StreamJsonMetadata(output, records, spill))
                    {
                      output.setstate(std::ios::failbit);
                    }
                  });
  MFEM_VERIFY(spill->Remove(), "Removing the impedance-metal rule candidate's "
                               "conductor-consistency records scratch file \""
                                   << spill->Path() << "\" failed!");
}

template <ProblemType solver_t>
void PostOperator<solver_t>::WriteImpedanceApplyFeatures() const
{
  const auto &features = surface_response_op->GetImpedanceLawFeatures();
  const auto path = surface_response_op->DiagnosticsPath(
      post_dir, "surface-response-impedance-rule-features.csv",
      SurfaceResponseOperator::kImpedanceApplyDiagnosticsDirectory);
  if (!Mpi::Root(fem_op->GetComm()))
  {
    return;
  }
  TableWithCSVFile table(path.string());
  table.table.insert(Column::Integer("feature", "feature"));
  table.table.insert(Column::Text("type", "Type"));
  table.table.insert(Column::Text("device_law", "DeviceLaw"));
  table.table.insert(Column::Text("served_film", "ServedFilm"));
  table.table.insert(Column::Text("law_status", "LawStatus"));
  table.table.insert(Column::Text("override", "Override"));
  table.table.insert(Column::Text("device_key_hash", "DeviceKeyHash"));
  table.table.insert(Column::Text("served_key_hash", "ServedKeyHash"));
  table.table.insert(Column::Text("model", "Matched model"));
  table.table.insert("length", "length (m)");
  for (const auto &feature : features)
  {
    table.table["feature"] << feature.feature;
    table.table["type"] << feature.type;
    // A text cell holds no comma (tablecsv.hpp): the law JSON's commas as ';'.
    std::string device_law = feature.device_law;
    std::replace(device_law.begin(), device_law.end(), ',', ';');
    table.table["device_law"] << device_law;
    table.table["served_film"] << std::string(
        feature.status == "NOT-DECLARED" || feature.status == "NOT-SERVED-BY-OVERRIDE" ||
                feature.status == "LAW-JOINT"
            ? "none"
            : (feature.status == "EXACT" ? "device law (exact model)"
                                         : "base film as PEC"));
    table.table["law_status"] << feature.status;
    table.table["override"] << feature.override_status;
    table.table["device_key_hash"] << CsvKey(feature.device_hash);
    table.table["served_key_hash"] << CsvKey(feature.served_hash);
    table.table["model"] << (feature.model.empty() ? std::string("-") : feature.model);
    table.table["length"] << units.Dimensionalize<Units::ValueType::LENGTH>(feature.length);
  }
  table.WriteFullTableTrunc();
  Mpi::Print(fem_op->GetComm(), "Impedance-metal rule (APPLY): {}; per-feature table: {}\n",
             ImpedanceApplyCountText(CountImpedanceApplyFeatures(features)), path.string());
}

template class PostOperator<ProblemType::DRIVEN>;
template class PostOperator<ProblemType::EIGENMODE>;
template class PostOperator<ProblemType::ELECTROSTATIC>;
template class PostOperator<ProblemType::MAGNETOSTATIC>;
template class PostOperator<ProblemType::TRANSIENT>;
template class PostOperator<ProblemType::BOUNDARYMODE>;
}  // namespace palace
