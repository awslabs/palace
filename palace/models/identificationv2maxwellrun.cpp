// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwellrun.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <set>
#include <stdexcept>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include "fem/gridfunction.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2conductors.hpp"
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/enum_string.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/timer.hpp"

namespace palace::identv2
{

namespace
{

// One part's density state: the part as a real field on its Nedelec space and the target
// entries' coefficients on it (each formed at its first sample).
struct MaxwellPartDensity
{
  std::size_t f = std::numeric_limits<std::size_t>::max();
  std::unique_ptr<GridFunction> E;
  std::vector<std::unique_ptr<mfem::Coefficient>> coefficients;
};

// The causes' names (ServedBy's order): the one table of the electrostatic route's header
// (named edit E-22; ruling WM-R58 m9).
constexpr const auto &kCauseNames = kServedByNames;

// The Maxwell twin of ServeElectrostaticRun's file-local SourceMetadata (W6b; its keys),
// with the field's point, frequency, excitation and reading.
nlohmann::json FieldMetadata(const MaxwellFieldRaw &raw, const ServedPartResult &part,
                             std::int64_t drive, const MaxwellSectionScale &scale,
                             double amax)
{
  const V2Totals &t = part.totals;
  nlohmann::json s;
  s["Source"] = raw.energies.source;
  s["Frequency"] = raw.frequency;
  s["Excitation"] = raw.excitation;
  s["RawTotal"] = t.raw_total;
  s["ConsistentTotal"] = t.consistent_total;
  s["CoveredShare"] = t.covered_share;
  s["PiecesWithoutD"] = t.pieces_without_d;
  s["DriveOwners"] = drive;
  if (part.placing)  // PROTOTYPE ONLY (form V3): absent with the key All
  {
    s["Placing"] = PlacingJson(*part.placing);
  }
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    auto &type = s["Types"][kServedTypeNames[T]];
    type["Raw"] = t.raw[T];
    type["Corrected"] = t.corrected[T];
    type["NearEdge"] = t.near_edge[T];
    for (std::size_t b = 0; b < kServedByCount; b++)
    {
      type["ByCause"][kCauseNames[b]] = t.by_cause[b][T];
    }
    for (const auto &[word, energy] : t.raw_by_word)
    {
      type["RawByWord"][word] = energy[T];
    }
    type["L5"] = part.check.l5_read[T] ? nlohmann::json(part.check.l5_residual[T])
                                       : nlohmann::json(nullptr);
    type["RowsResidual"] = part.rows.residual[T];
  }
  for (const V2Row &r : part.rows.rows)  // the boxed rows (WR-R31, WR-R37; ruling WM-R27)
  {
    if (r.boxed)
    {
      s["BoxedRows"].push_back({{"Entry", r.entry},
                                {"Raw", r.raw},
                                {"Corrected", r.corrected},
                                {"WholeCorrection", r.box_whole},
                                {"LineResidual", r.box_residual},
                                {"LineBar", r.box_bar},
                                {"SplitUnits", r.split_units},
                                {"SplitEnergy", r.split_energy},
                                {"CrossingServed", r.crossing_served},
                                {"NearEdge", r.box_near},
                                {"RawNearEdge", r.box_raw}});
    }
  }
  s["MA"] = {{"Beyond", part.ma.beyond},
             {"Ungraded", part.ma.ungraded},
             {"Graded", part.ma.graded},
             {"MeanBConv", part.ma.mean_b_conv},
             {"LargestBConv", part.ma.largest_b_conv}};
  s["BoundaryWedges"] = part.boundary_wedges;
  s["Reading"] = {{"SectionsAmax", scale.sections},
                  {"Scale", scale.scale},
                  {"ConductorsWithinBar", scale.stricter},
                  {"Amax3D", amax},
                  {"ContactConductorsSections", scale.contact_runs},
                  {"ContactConductors3D", scale.contact_3d},
                  {"ContactSliverSections", scale.sliver_runs},
                  {"ContactSliver3D", scale.sliver_3d},
                  {"ContactUnreadRows3D", scale.unread_rows_3d},
                  {"ContactUnreadPlacements3D", scale.unread_placements_3d},
                  {"ContactUnreadRunsSections", scale.unread_runs_sections},
                  {"ContactUnreadPlacesSections", scale.unread_places_sections},
                  {"ContactBlindGroupsSections", scale.blind_groups_sections},
                  {"ContactLargestPassing", scale.largest_passing},
                  {"ContactSmallestRefused", std::isfinite(scale.smallest_refused)
                                                 ? nlohmann::json(scale.smallest_refused)
                                                 : nlohmann::json(nullptr)}};
  return s;
}

}  // namespace

std::string MaxwellRouteRefusalAtLoad(const IoData &iodata,
                                      const ResponseCorrection &request, bool route_held)
{
  if ((iodata.problem.type != ProblemType::EIGENMODE &&
       iodata.problem.type != ProblemType::DRIVEN) ||
      !route_held)
  {
    return {};
  }
  if (!request.old_route_keys.empty())  // M2 m6: by name, presence not value (E-24)
  {
    return fmt::format("IDENTIFICATION v2: response-correction \"{}\" is a key of the "
                       "record's route and does nothing on identification v2's route of "
                       "an eigenmode or driven run (a Version-4 library with the switch "
                       "of identification v2 on): refused at load. Remove it.",
                       request.old_route_keys.front());
  }
  if (request.IncludesSelfConsistent() ||
      request.translational_domain_correction ==
          ResponseCorrection::TranslationalDomainCorrection::FIXED_FLUX)
  {
    return std::string(kVersion4MaxwellParkedModeStop) + " (refused at load)";
  }
  if (iodata.model.refinement.max_it > 0)
  {
    return std::string(kVersion4AdaptiveNotWiredStop) + " (refused at load)";
  }
  for (const auto &entry : owners::OwnerCellsTargetsOf(iodata, request.target_interfaces))
  {
    const auto d = iodata.boundaries.postpro.dielectric.find(entry.index);
    if (d != iodata.boundaries.postpro.dielectric.end() && d->second.flux_recovery)
    {
      return fmt::format(
          "IDENTIFICATION v2: target interface {} asks for FluxRecovery; the "
          "new route's surface density of a Maxwell field reads E alone "
          "(refused at load). Remove FluxRecovery from the target.",
          entry.index);
    }
  }
  return {};
}

MaxwellRunInputs MaxwellRunInputsOf(const IoData &iodata, const ResponseCorrection &request,
                                    const MaterialOperator &mat_op,
                                    const SurfacePostOperator &surf, mfem::ParMesh &mesh,
                                    std::span<const MaxwellSolvedField> fields)
{
  MaxwellRunInputs inputs;
  SolvedRun &run = inputs.run;
  run.entries = owners::OwnerCellsTargetsOf(iodata, request.target_interfaces);
  run.density_degree = owners::DensityDegree(iodata);
  run.um_per_unit = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1.0e6;
  run.nm_per_unit = 1000.0 * run.um_per_unit;
  const LibraryProcess process =
      Version4Process(request, iodata.units.GetMeshLengthRelativeScale());
  const PassRadius radius = PassRadiusOf(iodata, process);
  run.settings.models.t_um = kMatchingToleranceR * radius.R_um;
  // kR's index (M1 MAJOR-2; QM7 (A)): the largest sqrt(eps_r mu_r) of the mesh's
  // materials, 1 / the smallest light speed (Palace's units: c0 = 1). The material
  // table is the rank's own (AttrToMat throws for an attribute the rank holds no element
  // of): each rank over the attributes of its own elements, then one collective maximum:
  // the same on every rank, and over the 1-rank set (the mesh's attributes) to the bit.
  std::set<int> held_attributes;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    held_attributes.insert(mesh.GetAttribute(e));
  }
  for (const int attr : held_attributes)
  {
    inputs.refractive_max =
        std::max(inputs.refractive_max, 1.0 / mat_op.GetLightSpeedMin(attr));
  }
  Mpi::GlobalMax(1, &inputs.refractive_max, mesh.GetComm());
  run.settings.models.length_scale = 1.0 / run.um_per_unit;
  run.settings.models.walk.tau = kInFaceToleranceOverR * radius.R;
  run.settings.models.walk.delta_out = kDeltaOutOverR * radius.R;
  run.settings.models.walk.crack_attributes.insert(
      iodata.boundaries.cracked_attributes.begin(),
      iodata.boundaries.cracked_attributes.end());
  run.settings.order = iodata.solver.order;
  run.settings.R_um = radius.R_um;
  run.settings.placing = request.identification_v2_placing;  // PROTOTYPE ONLY (V3)
  run.volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  run.joule = iodata.units.Dimensionalize<Units::ValueType::ENERGY>(1.0);
  run.options.developer = request.developer;
  run.options.run = StoreRunKind::kMaxwell;
  const int dim = mesh.SpaceDimension();
  run.epsilon = [&mat_op, dim](int attribute, mfem::DenseMatrix &eps)
  {
    const auto tensor = mat_op.GetPermittivityReal(attribute);
    eps.SetSize(dim);
    for (int i = 0; i < dim; i++)
    {
      for (int j = 0; j < dim; j++)
      {
        eps(i, j) = tensor(i, j);
      }
    }
  };
  std::vector<int> interface_of;
  for (const auto &entry : run.entries)
  {
    interface_of.push_back(entry.index);
  }
  // Part f is held in slot f % 2: a field's two parts at once.
  auto state = std::make_shared<std::array<MaxwellPartDensity, 2>>();
  run.density_part = [fields, state, n = interface_of.size()](std::size_t f)
  {
    const mfem::ParGridFunction *part =
        (f < 2 * fields.size()) ? (f % 2 == 0 ? fields[f / 2].re : fields[f / 2].im)
                                : nullptr;
    if (part == nullptr)
    {
      throw std::runtime_error(fmt::format(
          "identification v2 serving: part {} of {} solved parts", f, 2 * fields.size()));
    }
    auto &slot = (*state)[f % 2];
    slot.E = std::make_unique<GridFunction>(*part->ParFESpace());
    slot.E->Real() = *part;
    slot.E->Real().ExchangeFaceNbrData();
    slot.coefficients.clear();
    slot.coefficients.resize(n);
    slot.f = f;
  };
  run.density = [&mesh, &mat_op, &surf, state, interface_of,
                 volt = run.volt](std::int32_t e, std::size_t f, int be, const Point3 &x)
  {
    auto &slot = (*state)[f % 2];
    if (slot.f != f || !slot.E)
    {
      throw std::logic_error(fmt::format(
          "identification v2 serving: the density of part {} read before its E", f));
    }
    auto &coefficient = slot.coefficients.at(static_cast<std::size_t>(e));
    const int interface = interface_of.at(static_cast<std::size_t>(e));
    if (!coefficient)
    {
      const auto &data = surf.eps_surfs.at(interface);
      if (data.flux_recovery)
      {
        throw std::runtime_error(fmt::format(
            "IDENTIFICATION v2 STOP in the serving: target interface {} asks for flux "
            "recovery; the new route's surface density reads E alone",
            interface));
      }
      coefficient = data.GetUnfilteredCoefficient(*slot.E, nullptr, mat_op,
                                                  InterfaceDielectricComponent::TOTAL);
    }
    return InterfaceDensityAt(*coefficient, mesh, interface, be, x) / (volt * volt);
  };
  // The feet: the profile is read on every rank alike, so its stop comes before the
  // collective faces on every rank.
  if (!process.profile)
  {
    throw std::runtime_error(
        "IDENTIFICATION v2 STOP in the serving: the Version-4 library's index states no "
        "Fabrication.MetalThickness (the feet of a Maxwell run's walls read it)");
  }
  MaxwellFeet &feet = inputs.feet;
  for (const auto &[attribute, material] : ReadBoundaryMaterials(iodata))
  {
    if (material.material == kMaterialMetal)
    {
      feet.metal_attributes.push_back(attribute);
    }
  }
  feet.metal = DeviceMetalFaces(mesh, feet.metal_attributes);
  feet.delta_out = run.settings.models.walk.delta_out;
  feet.length_scale = run.settings.models.length_scale;
  feet.metal_thickness = (*process.profile)[0];
  inputs.port_points = PortFacePointsOf(mesh, PortFaceAttributesOf(iodata.boundaries));
  return inputs;
}

std::vector<int> PortFaceAttributesOf(const config::BoundaryData &boundaries)
{
  std::set<int> out(boundaries.farfield.attributes.begin(),
                    boundaries.farfield.attributes.end());
  for (const auto &[index, port] : boundaries.lumpedport)
  {
    for (const auto &element : port.elements)
    {
      out.insert(element.attributes.begin(), element.attributes.end());
    }
  }
  for (const auto &[index, port] : boundaries.waveport)
  {
    out.insert(port.attributes.begin(), port.attributes.end());
  }
  for (const auto &[index, port] : boundaries.floquetport)
  {
    out.insert(port.attributes.begin(), port.attributes.end());
  }
  for (const auto &z : boundaries.impedance)
  {
    if (z.Rs != 0.0 || z.Cs != 0.0)
    {
      out.insert(z.attributes.begin(), z.attributes.end());
    }
  }
  return {out.begin(), out.end()};
}

std::vector<Point3> PortFacePointsOf(const mfem::ParMesh &mesh,
                                     std::span<const int> attributes)
{
  std::vector<Point3> out;
  mfem::Array<int> vertices;
  for (int be = 0; be < mesh.GetNBE(); be++)
  {
    if (!std::binary_search(attributes.begin(), attributes.end(), mesh.GetBdrAttribute(be)))
    {
      continue;
    }
    mesh.GetBdrElementVertices(be, vertices);
    Point3 centroid = {0.0, 0.0, 0.0};
    for (const int v : vertices)
    {
      const Point3 &x = out.emplace_back(WalkVertex(mesh, v));
      for (int d = 0; d < 3; d++)
      {
        centroid[d] += x[d] / vertices.Size();
      }
    }
    out.push_back(centroid);
  }
  return out;
}

namespace
{

// ServeMaxwellRun's part on the root after the run's last collective: the lines of each
// field, the batch's metadata and rows.
void MaxwellServingOnRoot(const ResponseCorrection &request,
                          std::span<const MaxwellFieldRaw> raw,
                          const MaxwellRunInputs &inputs,
                          const std::map<int, std::string> &types,
                          const std::set<int> &regions, MPI_Comm comm, MaxwellServing &out);

}  // namespace

MaxwellServing ServeMaxwellRun(const IoData &iodata, const ResponseCorrection &request,
                               const MaterialOperator &mat_op,
                               const SurfacePostOperator &surf, mfem::ParMesh &mesh,
                               const ServingRoute &route,
                               std::span<const MaxwellSolvedField> fields,
                               std::span<const MaxwellFieldRaw> raw,
                               const std::map<int, std::string> &types,
                               const std::set<int> &regions, const ServingPlan *kept_plan)
{
  if (raw.size() != fields.size())
  {
    throw std::logic_error(fmt::format(
        "identification v2 serving: raw energies of {} fields for {} solved fields",
        raw.size(), fields.size()));
  }
  std::vector<MaxwellSolvedField> solved(fields.begin(), fields.end());
  // THE BATCH'S FIRST ACT (PROTOTYPE, class one): what the solver freed and the process
  // kept goes back to the system before the serving forms its lists.
  GiveBackFreedMemory(mesh.GetComm());
  // The stage lines of this function's own code (log only): PrintServingStageWithParts.
  auto lap = std::chrono::steady_clock::now();
  const auto since = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  const MaxwellRunInputs inputs =
      MaxwellRunInputsOf(iodata, request, mat_op, surf, mesh, solved);
  for (std::size_t F = 0; F < solved.size(); F++)
  {
    // SolvedPartOf's rule (W6b-1): the field energy and each target entry's energy.
    solved[F].raw_total = raw[F].energies.domain;
    solved[F].raw_entry.clear();
    for (const auto &entry : inputs.run.entries)
    {
      const auto it = raw[F].energies.interfaces.find(entry.index);
      if (it == raw[F].energies.interfaces.end())
      {
        throw std::logic_error(fmt::format(
            "identification v2 serving: no energy of target interface {} at field {}",
            entry.index, F));
      }
      solved[F].raw_entry.push_back(it->second.energy);
    }
  }
  ServingPartAdd("the run's inputs and the fields' raw energies", since(lap));
  {
    // THE EDGE-DISTANCE TREES THIS RANK HOLDS (log only; ruling CP-R39): the segments this
    // rank keeps of the distinct trees the surface post-processing holds for its
    // interfaces (a trimmed tree: its kept segments), and the trees' heap bytes.
    std::set<const EdgeDistanceTree *> seen;
    double segments = 0.0, bytes = 0.0;
    for (const auto &[index, data] : surf.eps_surfs)
    {
      for (const auto &tree : {data.edge_distance_tree, data.classified_edge_distance_tree})
      {
        if (tree && seen.insert(tree.get()).second)
        {
          segments += static_cast<double>(tree->KeptSize());
          bytes += static_cast<double>(tree->HeapBytes());
        }
      }
    }
    ServingPartAdd("the edge-distance trees' segments held (count)", segments);
    ServingPartAdd("the edge-distance trees' heap bytes (count)", bytes);
  }
  const auto walk_started = std::chrono::steady_clock::now();
  WalkMesh walk(mesh);
  ServingPartAdd("the walk's mesh tables", since(walk_started));
  PrintServingStageWithParts(mesh.GetComm(),
                             "the batch's inputs and the walk's mesh tables", lap);
  MaxwellServing out;
  out.solve = ServeMaxwellSolvedRun(mesh, route, solved, inputs.run, walk, inputs.feet,
                                    inputs.port_points, kept_plan);
  lap = std::chrono::steady_clock::now();  // that stage prints its own lines
  MPI_Comm comm = mesh.GetComm();
  // L5 on Palace's own raw energies (ruling WM-R58 m1): beyond its bar, a stop on every
  // rank.
  StopOnAnyRank(comm, Mpi::Root(comm) ? MaxwellL5Beyond(out.solve.solve.parts) : "");
  // The root's part after the run's last collective: a stop there is told on every rank.
  std::string root_error;
  if (Mpi::Root(comm))
  {
    try
    {
      MaxwellServingOnRoot(request, raw, inputs, types, regions, comm, out);
    }
    catch (const std::exception &e)
    {
      root_error = std::string("IDENTIFICATION v2 STOP in the Maxwell batch: ") + e.what();
    }
  }
  StopOnAnyRank(comm, root_error);
  PrintServingStageWithParts(comm, "L5 and the batch's lines and rows (the root's)", lap);
  return out;
}

namespace
{

void MaxwellServingOnRoot(const ResponseCorrection &request,
                          std::span<const MaxwellFieldRaw> raw,
                          const MaxwellRunInputs &inputs,
                          const std::map<int, std::string> &types,
                          const std::set<int> &regions, MPI_Comm comm, MaxwellServing &out)
{
  const CoverageThresholds bars{request.coverage.build_target,
                                request.coverage.max_uncovered_share};
  const std::string words =
      "Identification v2: p corrected is over the energy-consistent total E_cons and the "
      "column 'p corrected over the raw total' over E_raw; every row of the new route "
      "reads DO-NOT-USE until its resolution census exists; the surface participations "
      "alone are corrected: the frequencies, the quality factors of the ports, the "
      "ports' energy participations, surface-Q.csv's p and Q and a synthesized circuit's "
      "interface matrices are the thin run's";
  for (std::size_t F = 0; F < raw.size(); F++)
  {
    const ServedPartResult &part = out.solve.solve.parts.at(F);
    std::set<std::int64_t> drive;
    for (const auto &r : out.solve.solve.records)
    {
      if (r.record.field.field == static_cast<std::int32_t>(F) &&
          r.record.by == ServedBy::kSectionDrive)
      {
        drive.insert(r.record.owner);
      }
    }
    std::int64_t without_d = 0;
    for (const auto &[word, count] : part.totals.pieces_without_d)
    {
      without_d += count;
    }
    const int point = raw[F].energies.source;
    Mpi::Print(comm,
               "Identification v2 totals, field {} (point {}, Re f {:.9e} GHz, excitation "
               "{}): E_raw {:.9e} J, E_cons {:.9e} J (covered share {:.4f}; served pieces "
               "without D {}); owners read DRIVE {}\n",
               F, point, raw[F].frequency, raw[F].excitation, part.totals.raw_total,
               part.totals.consistent_total, part.totals.covered_share, without_d,
               drive.size());
    Mpi::Print(comm, "{}\n{}\n", ServingLedgerLine(part.check, F),
               V2RowsLine(part.rows, F));
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      if (part.check.entries[T] > 0)
      {
        Mpi::Print(comm, "{}\n", V2CoverageLine(point, T, part.totals, part.ma));
      }
    }
    const MaxwellSectionScale &scale = out.solve.scales.at(F);
    Mpi::Print(
        comm,
        "Identification v2 Maxwell reading, field {}: the sections' A_max {:.6e} V, "
        "the scale {:.6e} V ({:.0f} 3D owners read CONDUCTORS within the bar of it), "
        "the 3D pass's A_max {:.6e} V; PORT-IN-CELL {:.0f} served owners (a port or "
        "absorbing face in the cell, of {:.0f} port-face points; information)\n",
        F, scale.sections, scale.scale, scale.stricter, out.solve.amax.at(F),
        out.solve.port_in_cell.at(F), out.solve.port_points);
    double conductors = 0.0;
    for (const auto &r : out.solve.solve.records)
    {
      conductors += (r.record.field.field == static_cast<std::int32_t>(F) &&
                     r.record.word == kConductorsWord)  // a section run's: by kRaw
                        ? 1.0
                        : 0.0;
    }
    const auto word = part.totals.raw_by_word.find(kConductorsWord);
    const auto share = [&](std::size_t T)
    {
      return (word == part.totals.raw_by_word.end() || !(part.totals.near_edge[T] > 0.0))
                 ? 0.0
                 : word->second[T] / part.totals.near_edge[T];
    };
    Mpi::Print(
        comm,
        "Identification v2 Maxwell contact runs, field {} (WM-R12, WM-R13; the bar "
        "{:.0f} % INTERIM): CONDUCTORS by their contact runs {:.0f} section runs and "
        "{:.0f} 3D owners (CONDUCTORS in all {:.0f} records: N_T share SA {:.6f}, MS "
        "{:.6f}, MA {:.6f}); served holding a CONTACT-SLIVER {:.0f} section runs and "
        "{:.0f} 3D owners; the largest departure passed {:.6e}, the smallest refused "
        "{:.6e}\n",
        F, 100.0 * kContactRunBar, scale.contact_runs, scale.contact_3d, conductors,
        share(0), share(1), share(2), scale.sliver_runs, scale.sliver_3d,
        scale.largest_passing, scale.smallest_refused);
    out.metadata["Fields"].push_back(FieldMetadata(raw[F], part,
                                                   static_cast<std::int64_t>(drive.size()),
                                                   scale, out.solve.amax.at(F)));
    out.metadata["Fields"].back()["PortInCell"] = out.solve.port_in_cell.at(F);
    // THE PREMISE (M1 MAJOR-2 step 1; MINORS-OWED 213; QM7 (A)): information, no bar.
    const MaxwellPremise &pm = out.solve.premise.at(F);
    const double kR = 2.0 * M_PI * raw[F].frequency * 1.0e9 * inputs.refractive_max *
                      inputs.run.settings.R_um * 1.0e-6 / electromagnetics::c0_;
    Mpi::Print(comm,
               "Identification v2 Maxwell premise, field {} (information, no bar): kR "
               "{:.3e}; over its served owners the largest loop residual {:.3e} (3D), "
               "misclosure over the wall's own scale {:.3e} (sections), reading over the "
               "owner's own wall scale {:.3e}, Im share {:.3e} (3D)\n",
               F, kR, pm.loop_residual, pm.misclosure_own, pm.reading_own,
               pm.imaginary_share);
    auto &reading = out.metadata["Fields"].back()["Reading"];
    reading["kR"] = kR;
    reading["LargestLoopResidual3D"] = pm.loop_residual;
    reading["LargestMisclosureOwnSections"] = pm.misclosure_own;
    reading["LargestReadingOwn"] = pm.reading_own;
    reading["LargestImaginaryShare"] = pm.imaginary_share;
    // Ruling WM-R63 (information; MINORS 224): the served energy's share, by Type, in
    // owners whose reading over their own wall scale passes the reading's bar.
    std::string shares;
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      const double s = (pm.served[T] > 0.0) ? pm.served_beyond[T] / pm.served[T] : 0.0;
      reading["ServedShareReadingOwnBeyondBar"][kServedTypeNames[T]] = s;
      shares += fmt::format("{}{} {:.4f}", T ? ", " : "", kServedTypeNames[T], s);
    }
    Mpi::Print(comm,
               "Identification v2 Maxwell premise, field {}: the served energy in owners "
               "whose reading over their own wall scale passes {:.0f} % (served at the "
               "run's scale; information, MINORS 224): {}\n",
               F, 100.0 * kMaxwellReadingBar, shares);
  }
  out.rows = MaxwellBatchRows(raw, out.solve.solve.parts, types, regions,
                              inputs.run.entries, bars);
  Mpi::Print(
      comm,
      "Identification v2 Maxwell feet: {:.0f} off the metal, {:.0f} beyond the metal "
      "thickness (no anchor)\n",
      out.solve.feet_off_metal, out.solve.feet_beyond_thickness);
  Mpi::Print(comm, "{}\n", words);
  out.metadata["Words"] = words;
  out.metadata["Records"] = out.solve.solve.records.size();
  out.metadata["MaLibraryConvergenceBar"] = kMaLibraryConvergenceBar;
  out.metadata["FeetOffMetal"] = out.solve.feet_off_metal;
  out.metadata["FeetBeyondThickness"] = out.solve.feet_beyond_thickness;
  out.metadata["PortFacePoints"] = out.solve.port_points;
}

}  // namespace

std::vector<SurfaceParticipationRow> MaxwellBatchRows(
    std::span<const MaxwellFieldRaw> raw, std::span<const ServedPartResult> parts,
    const std::map<int, std::string> &types, const std::set<int> &regions,
    std::span<const owners::TargetEntry> entries, const CoverageThresholds &bars)
{
  if (raw.size() != parts.size())
  {
    throw std::logic_error(
        fmt::format("identification v2 serving: the rows of {} fields with {} part results",
                    raw.size(), parts.size()));
  }
  std::vector<SurfaceParticipationRow> rows;
  for (std::size_t F = 0; F < raw.size(); F++)
  {
    for (auto &row :
         V2ParticipationRows(raw[F].energies, types, regions, entries, parts[F], bars))
    {
      row.frequency = raw[F].frequency;
      row.excitation = raw[F].excitation;
      rows.push_back(std::move(row));
    }
  }
  return rows;
}

std::array<std::unique_ptr<mfem::ParGridFunction>, 2>
MaxwellPartsInVolts(const ComplexVector &E, mfem::ParFiniteElementSpace &nd, double volt)
{
  std::array<std::unique_ptr<mfem::ParGridFunction>, 2> parts;
  for (std::size_t p = 0; p < 2; p++)
  {
    parts[p] = std::make_unique<mfem::ParGridFunction>(&nd);
    parts[p]->SetFromTrueDofs(p == 0 ? E.Real() : E.Imag());
    *parts[p] *= volt;
  }
  return parts;
}

void AddMaxwellBatch(MaxwellRunRecord &record, const MaxwellServing &served,
                     std::span<const MaxwellFieldRaw> raw)
{
  const auto fields = served.metadata.find("Fields");
  if (served.solve.solve.parts.size() != raw.size() || fields == served.metadata.end() ||
      fields->size() != raw.size())
  {
    throw std::logic_error(fmt::format(
        "identification v2 serving: a batch of {} whole fields with raw energies of {}",
        served.solve.solve.parts.size(), raw.size()));
  }
  const auto base = static_cast<std::int32_t>(record.sources.size());
  // The boxes' columns (WR-R31's addition): the same boxed entries in every batch, each
  // record's box energy appended with its record.
  const ServedSolve &batch = served.solve.solve;
  if (record.owners.records.empty())
  {
    record.owners.boxed_entries = batch.boxed_entries;
    record.owners.box_thin.assign(batch.boxed_entries.size(), {});
  }
  bool boxes = record.owners.boxed_entries == batch.boxed_entries &&
               batch.box_thin.size() == batch.boxed_entries.size();
  for (std::size_t j = 0; boxes && j < batch.box_thin.size(); j++)
  {
    boxes = batch.box_thin[j].size() == batch.records.size();
    auto &column = record.owners.box_thin[j];
    column.insert(column.end(), batch.box_thin[j].begin(), batch.box_thin[j].end());
  }
  if (!boxes)
  {
    throw std::logic_error("identification v2 serving: a batch of other boxes' columns");
  }
  for (const auto &field : *fields)
  {
    record.metadata["Fields"].push_back(field);
  }
  for (ServedRecord r : served.solve.solve.records)
  {
    r.record.field.field += base;
    record.owners.records.push_back(std::move(r));
  }
  for (MaxwellRunCheck c : served.solve.run_checks)
  {
    c.field += base;
    record.run_checks.push_back(std::move(c));
  }
  for (const auto &field : raw)
  {
    record.sources.push_back(field.energies);
    record.source_points.push_back(
        {field.frequency, static_cast<double>(field.excitation)});
  }
  auto &m = record.metadata;
  m["Words"] = served.metadata.at("Words");
  m["MaLibraryConvergenceBar"] = served.metadata.at("MaLibraryConvergenceBar");
  m["Records"] = m.value("Records", std::size_t(0)) + served.solve.solve.records.size();
  // The feet are the walls' (geometry alone): every batch reads the same counts.
  m["FeetOffMetal"] = served.solve.feet_off_metal;
  m["FeetBeyondThickness"] = served.solve.feet_beyond_thickness;
  m["PortFacePoints"] = served.solve.port_points;
}

void ServeMaxwellBatch(const IoData &iodata, const ResponseCorrection &request,
                       const MaterialOperator &mat_op, const SurfacePostOperator &surf,
                       mfem::ParMesh &mesh, const ServingRoute &route,
                       std::span<const MaxwellSolvedField> fields,
                       std::span<const MaxwellFieldRaw> raw,
                       SurfaceParticipationTable &table, MaxwellRunRecord &record,
                       const ServingPlan *kept_plan)
{
  auto lap = std::chrono::steady_clock::now();  // this function's own parts (log only)
  std::map<int, std::string> types;
  for (const auto &[idx, data] : surf.eps_surfs)
  {
    types[idx] = palace::ToString(data.type);
  }
  std::set<int> indices;
  for (const auto &field : raw)
  {
    for (const auto &[interface, energy] : field.energies.interfaces)
    {
      indices.insert(interface);
    }
  }
  const std::set<int> regions = surf.GetRegionInterfaces(indices);
  ServingPartAdd(
      "the batch's Types and region interfaces (before this line's seconds)",
      std::chrono::duration<double>(std::chrono::steady_clock::now() - lap).count());
  const MaxwellServing served = ServeMaxwellRun(iodata, request, mat_op, surf, mesh, route,
                                                fields, raw, types, regions, kept_plan);
  lap = std::chrono::steady_clock::now();  // that stage prints its own lines
  // The batch's rows and record on the root; a defect there is told on every rank before
  // the run goes on (ruling WM-R58 m10).
  std::string local_error;
  try
  {
    if (Mpi::Root(mesh.GetComm()))
    {
      for (const auto &row : served.rows)
      {
        table.AddRow(row);
      }
      AddMaxwellBatch(record, served, raw);
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("IDENTIFICATION v2 STOP in the Maxwell batch: ") + e.what();
  }
  StopOnAnyRank(mesh.GetComm(), local_error);
  PrintServingStageWithParts(
      mesh.GetComm(), "the batch's rows into the table and the run's record (the root's)",
      lap);
}

MaxwellFieldBatch::MaxwellFieldBatch(
    const IoData &iodata, const ResponseCorrection &request, const MaterialOperator &mat_op,
    const SurfacePostOperator &surf, mfem::ParMesh &mesh, const ServingRoute &route,
    SurfaceParticipationTable &table, MaxwellRunRecord &record)
  : iodata(iodata), request(request), mat_op(mat_op), surf(surf), mesh(mesh), route(route),
    table(table), record(record)
{
}

std::size_t MaxwellBatchFields(double headroom_bytes, double field_bytes, double once_bytes,
                               double share)
{
  if (!(headroom_bytes > 0.0) || !(field_bytes > 0.0))
  {
    return 1;  // nothing read, or nothing left: one field a batch
  }
  const double n = std::floor((share * headroom_bytes - once_bytes) / field_bytes);
  return !(n >= 1.0) ? 1
         : n >= static_cast<double>(kMaxwellFieldsPerBatchMost)
             ? kMaxwellFieldsPerBatchMost
             : static_cast<std::size_t>(n);
}

void MaxwellFieldBatch::Add(std::array<std::unique_ptr<mfem::ParGridFunction>, 2> parts,
                            const MaxwellFieldRaw &raw)
{
  if (cap == 0)  // the run's first field: the byte law's fields a batch, once
  {
    BlockTimer bt(Timer::POSTPRO_RESPONSE);
    auto started = std::chrono::steady_clock::now();  // its stage line (log only)
    // THE PLAN, ONCE A RUN (the root's; kept for every batch). Not formed: none is kept,
    // the law reads 0 triangles and the batch forms it and tells its own stop.
    {
      const ServingPartTimer timer("the serving plan formed once and kept (the root's)");
      const double heap = ServingHeapBytes()[0];  // log only: the kept plan's bytes
      try
      {
        if (Mpi::Root(mesh.GetComm()))
        {
          plan = std::make_unique<ServingPlan>(PlanServing(route));
        }
      }
      catch (const std::exception &)
      {
        plan.reset();
      }
      ServingPartAdd("the kept plan's bytes (count)", ServingHeapBytes()[0] - heap);
    }
    const long field = 8L * (static_cast<long>(parts[0]->Size()) + parts[1]->Size());
    const NodeHeadroom node = GetNodeHeadroom(mesh.GetComm());
    const auto most =
        memory_reporting::ComputeNodeMemoryStats("a held field", field, mesh.GetComm());
    // One chunk of the stored models in flight on a node: the mean placement's stored
    // triangles on each of the node's ranks (0: no placement, or nothing read).
    StoreReadOptions options;
    options.developer = request.developer;
    options.run = StoreRunKind::kMaxwell;
    const double triangles =
        MeanPlacementTriangles(route, plan.get(), options, mesh.GetComm());
    const double round = triangles * static_cast<double>(std::max(1L, node.ranks));
    const double once = round * kChunkBytesLines.once,
                 pieces = round * 2.0 * kChunkBytesLines.a_part;
    cap = MaxwellBatchFields(node.bytes, static_cast<double>(most.max) + pieces, once);
    Mpi::Print(
        mesh.GetComm(),
        "Identification v2 Maxwell batch law: the held fields and one chunk of the stored "
        "models may take 1 / {:.0f} of the headroom at the first field ({:.0f} bytes on "
        "the node with the least: over the nodes the least total {:.0f}, the resident "
        "{:.0f} to {:.0f}, the least available {:.0f}; -1: not read); once a batch: "
        "{:.0f} bytes (the mean placement's {:.0f} stored triangles on each of {} ranks); "
        "a field: its vectors {} bytes on the node with the most and its line pieces' "
        "values {:.0f} bytes: {} fields a batch (at most {})\n",
        1.0 / kHeadroomShare, node.bytes, node.total, node.resident_least,
        node.resident_most, node.available, once, triangles, node.ranks, most.max, pieces,
        cap, kMaxwellFieldsPerBatchMost);
    PrintServingStageWithParts(mesh.GetComm(),
                               "the batch law's sized read (the serving plan formed once "
                               "and kept, the index, the placements' stored triangles "
                               "read over the ranks)",
                               started);
  }
  held.push_back(std::move(parts));
  raw_held.push_back(raw);
  if (held.size() >= cap)
  {
    Serve();
  }
}

void MaxwellFieldBatch::Serve()
{
  BlockTimer bt(Timer::POSTPRO_RESPONSE);
  std::vector<MaxwellSolvedField> fields(held.size());
  double bytes = 0.0;
  for (std::size_t F = 0; F < held.size(); F++)
  {
    fields[F].re = held[F][0].get(), fields[F].im = held[F][1].get();
    bytes += 8.0 * static_cast<double>(held[F][0]->Size() + held[F][1]->Size());
  }
  Mpi::GlobalSum(1, &bytes, mesh.GetComm());
  Mpi::Print(
      mesh.GetComm(),
      "Identification v2 Maxwell batch: fields {} to {} ({} held of the cap {}: {:.0f} "
      "bytes over the ranks)\n",
      served, served + held.size() - 1, held.size(), cap, bytes);
  ServingOwnPeakReset();  // PROTOTYPE (log): the batch's own high-water sum
  ServeMaxwellBatch(iodata, request, mat_op, surf, mesh, route, fields, raw_held, table,
                    record, plan.get());
  Mpi::Print(mesh.GetComm(),
             "Identification v2 Maxwell batch (PROTOTYPE), the batch's own high-water "
             "sum: {}\n",
             ServingOwnPeakWords(mesh.GetComm()));
  served += held.size();
  held.clear(), raw_held.clear();
  // The batch's lists are freed: their pages go back to the system before the next solves
  // (a memory step: no value reads it; the bytes into the stage line).
  const auto started = std::chrono::steady_clock::now();
  const double given = GiveBackFreedMemory(mesh.GetComm());
  PrintServingStage(mesh.GetComm(),
                    fmt::format("the batch's end ({:.3f} GB given back to the system, "
                                "summed over the ranks)",
                                given / 1e9),
                    started);
}

void MaxwellFieldBatch::Finish()
{
  if (!held.empty())
  {
    Serve();
  }
  else if (served == 0)  // M2 m7: no converged mode (or no field): a word, no serving
  {
    const std::string word = "Identification v2: no field to serve (no converged mode or "
                             "no post-processed field): nothing is corrected";
    Mpi::Print(mesh.GetComm(), "{}\n", word);
    record.metadata["Words"] = word;
  }
}

}  // namespace palace::identv2
