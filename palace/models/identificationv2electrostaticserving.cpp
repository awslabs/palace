// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2electrostaticserving.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <fmt/format.h>
#include <mfem.hpp>
#include "fem/coefficient.hpp"
#include "fem/gridfunction.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2conductors.hpp"
#include "models/identificationv2elementimage.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wallscensus.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/laplaceoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "models/surfaceresponselocator.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/labels.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/outputfile.hpp"
#include "utils/tablecsv.hpp"

namespace palace::identv2
{

namespace
{

// The density's state of the part being read: Palace's E = -Grad V[f] on the ND space and
// the target entries' coefficients on it (each formed at its first sample).
struct PartDensity
{
  std::size_t f = std::numeric_limits<std::size_t>::max();
  std::unique_ptr<GridFunction> E;
  std::vector<std::unique_ptr<mfem::Coefficient>> coefficients;
};

}  // namespace

double InterfaceDensityAt(mfem::Coefficient &coefficient, mfem::ParMesh &mesh,
                          int interface, int be, const Point3 &x)
{
  mfem::ElementTransformation &T = *mesh.GetBdrElementTransformation(be);
  mfem::InverseElementTransformation inverse(&T);
  inverse.SetSolverType(mfem::InverseElementTransformation::Newton);
  inverse.SetInitialGuessType(mfem::InverseElementTransformation::Center);
  mfem::Vector point(const_cast<double *>(x.data()), 3);
  mfem::IntegrationPoint ip;
  const int found = inverse.Transform(point, ip);
  // THE IMAGE DECIDES: within the image bar
  // (ElementPointLocator::ImageOffAndBar; it sets T's point to ip) the sample is a point of
  // its element whatever the map's flag; a flag other than Inside so accepted is only
  // counted.
  const auto [off, bar, scale] = ElementPointLocator::ImageOffAndBar(T, ip, point, 2);
  if (off <= bar && found != mfem::InverseElementTransformation::Inside)
  {
    CountSampleAcceptedByImage(found);
  }
  if (!(off <= bar))
  {
    throw std::runtime_error(fmt::format(
        "IDENTIFICATION v2 STOP in the serving: a sample of target interface {} is not a "
        "point of the plane of its boundary element {} (its map {}; off by {:.3e}, the "
        "element's scale {:.3e})",
        interface, be,
        (found == mfem::InverseElementTransformation::Unknown) ? "did not converge"
                                                               : "converged",
        off, scale));
  }
  return electromagnetics::TimeAverageWeight(false) * coefficient.Eval(T, ip);
}

const LibraryProcess &RouteProcess(const ServingRoute &route)
{
  if (!route.process)
  {
    throw std::logic_error(
        "identification v2 serving: a route without the process the store "
        "read checked (the route's identification keeps it)");
  }
  return *route.process;
}

SolvedRun ElectrostaticSolvedRun(const IoData &iodata, const ResponseCorrection &request,
                                 LaplaceOperator &laplace_op,
                                 const MaterialOperator &mat_op,
                                 const SurfacePostOperator &surf, std::span<const Vector> V,
                                 const LibraryProcess &process)
{
  SolvedRun run;
  run.entries = owners::OwnerCellsTargetsOf(iodata, request.target_interfaces);
  run.density_degree = owners::DensityDegree(iodata);
  run.um_per_unit = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1.0e6;
  run.nm_per_unit = 1000.0 * run.um_per_unit;
  const PassRadius radius = PassRadiusOf(iodata, process);
  run.settings.models.t_um = kMatchingToleranceR * radius.R_um;
  run.settings.models.length_scale = 1.0 / run.um_per_unit;
  run.settings.models.walk.tau = kInFaceToleranceOverR * radius.R;
  run.settings.models.walk.delta_out = kDeltaOutOverR * radius.R;
  run.settings.models.walk.crack_attributes.insert(
      iodata.boundaries.cracked_attributes.begin(),
      iodata.boundaries.cracked_attributes.end());
  run.settings.order = iodata.solver.order;
  run.settings.R_um = radius.R_um;
  run.volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  run.joule = iodata.units.Dimensionalize<Units::ValueType::ENERGY>(1.0);
  run.options.developer = request.developer;
  run.options.run = StoreRunKind::kElectrostatic;
  run.placing = PlacingSettingsOf(request);  // where the stored 3D models are placed
  const int dim = laplace_op.GetH1Space().GetParMesh().SpaceDimension();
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
  auto state = std::make_shared<PartDensity>();
  run.density_part = [&laplace_op, V, state, n = interface_of.size()](std::size_t f)
  {
    if (f >= V.size())
    {
      throw std::runtime_error(fmt::format(
          "identification v2 serving: part {} of {} solved parts", f, V.size()));
    }
    const Operator &Grad = laplace_op.GetGradMatrix();
    Vector E(Grad.Height());
    E = 0.0;
    Grad.AddMult(V[f], E, -1.0);  // E = -Grad V, as the solve's post-processing forms it
    state->E = std::make_unique<GridFunction>(laplace_op.GetNDSpace());
    state->E->Real().SetFromTrueDofs(E);
    state->E->Real().ExchangeFaceNbrData();
    state->coefficients.clear();
    state->coefficients.resize(n);
    state->f = f;
  };
  run.density = [&laplace_op, &mat_op, &surf, state,
                 interface_of](std::int32_t e, std::size_t f, int be, const Point3 &x)
  {
    if (state->f != f || !state->E)
    {
      throw std::logic_error(fmt::format(
          "identification v2 serving: the density of part {} read before its E", f));
    }
    auto &coefficient = state->coefficients.at(static_cast<std::size_t>(e));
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
      coefficient = data.GetUnfilteredCoefficient(*state->E, nullptr, mat_op,
                                                  InterfaceDielectricComponent::TOTAL);
    }
    return InterfaceDensityAt(*coefficient, laplace_op.GetH1Space().GetParMesh(), interface,
                              be, x);
  };
  return run;
}

SolvedPart SolvedPartOf(const SourceRawEnergies &raw,
                        std::span<const owners::TargetEntry> entries,
                        const mfem::ParGridFunction &potential)
{
  SolvedPart part{&potential, raw.domain, {}};
  for (const auto &entry : entries)
  {
    const auto it = raw.interfaces.find(entry.index);
    if (it == raw.interfaces.end())
    {
      throw std::logic_error(fmt::format(
          "identification v2 serving: no raw energy of target interface {} at source {}",
          entry.index, raw.source));
    }
    part.raw_entry.push_back(it->second.energy);
  }
  return part;
}

V2Coverage V2CoverageOf(const V2Totals &totals, std::size_t type,
                        const CoverageThresholds &thresholds)
{
  const double within = totals.near_edge.at(type);
  if (!(within > 0.0))
  {
    return {CoverageStatus::NO_ENERGY, std::numeric_limits<double>::quiet_NaN()};
  }
  const double share =
      totals.by_cause.at(static_cast<std::size_t>(ServedBy::kRaw)).at(type) / within;
  return {CoverageStatusOfShares(0.0, 0.0, share, 0.0, thresholds), share};
}
V2Coverage V2BoxCoverageOf(const V2Row &row, const CoverageThresholds &thresholds)
{
  if (!(row.box_near > 0.0))
  {
    return {CoverageStatus::NO_ENERGY, std::numeric_limits<double>::quiet_NaN()};
  }
  const double share = row.box_raw / row.box_near;
  return {CoverageStatusOfShares(0.0, 0.0, share, 0.0, thresholds), share};
}

std::vector<SurfaceParticipationRow>
V2ParticipationRows(const SourceRawEnergies &raw, const std::map<int, std::string> &types,
                    const std::set<int> &regions,
                    std::span<const owners::TargetEntry> entries,
                    const ServedPartResult &part, const CoverageThresholds &thresholds)
{
  if (part.rows.rows.size() != entries.size() ||
      part.ma.beyond_entry.size() != entries.size())
  {
    throw std::logic_error(fmt::format(
        "identification v2 serving: {} rows and {} MA values for {} target entries",
        part.rows.rows.size(), part.ma.beyond_entry.size(), entries.size()));
  }
  std::map<int, std::size_t> entry_of;
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    entry_of[entries[e].index] = e;
  }
  bool partial = false;
  for (const auto &[word, count] : part.totals.pieces_without_d)
  {
    partial = partial || count > 0;
  }
  const auto Quality = [](double participation, double loss_tangent)
  {
    return participation == 0.0 || loss_tangent == 0.0
               ? mfem::infinity()
               : 1.0 / (participation * loss_tangent);
  };
  std::vector<SurfaceParticipationRow> rows;
  for (const auto &[interface, energy] : raw.interfaces)
  {
    SurfaceParticipationRow &row = rows.emplace_back();
    row.point = raw.source;
    row.interface = interface;
    const auto type = types.find(interface);
    row.type = type != types.end() ? type->second : std::string("Default");
    row.region = regions.count(interface) > 0;
    row.p_raw = energy.energy / raw.domain;
    row.q_raw = Quality(row.p_raw, energy.loss_tangent);
    const auto entry = entry_of.find(interface);
    if (entry == entry_of.end())
    {
      SetParticipationNotTarget(row);
      continue;
    }
    const std::size_t e = entry->second;
    const V2Row &v2 = part.rows.rows[e];
    row.version4_route = true;
    row.econs_partial = partial;
    row.p_corrected = v2.corrected / part.totals.consistent_total;
    row.p_corrected_raw_total = v2.corrected / part.totals.raw_total;
    row.q_corrected = Quality(row.p_corrected, energy.loss_tangent);
    const V2Coverage coverage = v2.boxed ? V2BoxCoverageOf(v2, thresholds)  // WR-R37
                                         : V2CoverageOf(part.totals, v2.type, thresholds);
    row.coverage = std::string(CoverageStatusName(coverage.status));
    row.uncovered_share = coverage.raw_share;
    row.ma_library_unconverged =
        v2.type == ServedTypeOf(static_cast<int>(InterfaceDielectric::MA)) &&
        part.ma.beyond_entry[e] > 0.0;
    if (part.placing.acted)  // the stored models placed by the solved field
    {
      row.placing_information = PlacingRowInformation(
          part.placing.entry.at(e), part.placing.entry_thin_not_placed.at(e),
          part.placing.entry_holds_not_placed.at(e) != 0, v2.corrected);
      row.placing_type_information =
          (part.placing.near_edge[v2.type] > 0.0)
              ? PlacingRowInformation(
                    part.placing.type[v2.type], part.placing.thin_not_placed[v2.type],
                    part.placing.holds_not_placed[v2.type], part.totals.corrected[v2.type])
              : std::string();
    }
  }
  return rows;
}

namespace
{

// The causes' names (ServedBy's order): the header's one table (named edit E-22).
constexpr const auto &kCauseNames = kServedByNames;

double Of(const V2Totals &totals, ServedBy by, std::size_t type)
{
  return totals.by_cause.at(static_cast<std::size_t>(by)).at(type);
}

}  // namespace

// Every cause of ServedBy named (an array of fewer initializers would hold a null name).
static_assert(
    []
    {
      for (const char *name : kCauseNames)
      {
        if (name == nullptr)
        {
          return false;
        }
      }
      return true;
    }(),
    "a cause of ServedBy without its name");

std::string V2CoverageLine(int source, std::size_t type, const V2Totals &totals,
                           const MaServed &ma)
{
  const double N = totals.near_edge.at(type);
  std::string line = fmt::format(
      "Identification v2 coverage {}, source {}: ", kServedTypeNames.at(type), source);
  if (!(N > 0.0))
  {
    return line + "no near-edge energy";
  }
  const auto pc = [N](double energy) { return 100.0 * energy / N; };
  double served = 0.0, sections = 0.0;
  for (std::size_t b = 0; b < kServedByCount; b++)
  {
    const auto by = static_cast<ServedBy>(b);
    served += (by == ServedBy::kRaw) ? 0.0 : Of(totals, by, type);
    sections +=
        (by == ServedBy::kRaw || by == ServedBy::kStoredModel) ? 0.0 : Of(totals, by, type);
  }
  const double raw = Of(totals, ServedBy::kRaw, type);
  line += fmt::format(
      "served {:.2f} % of the near-edge energy N_T {:.6e} J: 3D models {:.2f} %, sections "
      "{:.2f} % (section owners {:.2f} %, NOT-BUILT {:.2f} %, run-time fallbacks DRIVE "
      "{:.2f} %, SLOTS {:.2f} %, CONDUCTORS {:.2f} %, UNANCHORED {:.2f} %, MODEL-MALFORMED "
      "{:.2f} %); raw {:.2f} % by word {{",
      pc(served), N, pc(Of(totals, ServedBy::kStoredModel, type)), pc(sections),
      pc(Of(totals, ServedBy::kSectionOwner, type)),
      pc(Of(totals, ServedBy::kSectionNotBuilt, type)),
      pc(Of(totals, ServedBy::kSectionDrive, type)),
      pc(Of(totals, ServedBy::kSectionSlots, type)),
      pc(Of(totals, ServedBy::kSectionConductors, type)),
      pc(Of(totals, ServedBy::kSectionUnanchored, type)),
      pc(Of(totals, ServedBy::kSectionMalformed, type)), pc(raw));
  bool first = true;
  for (const auto &[word, energy] : totals.raw_by_word)
  {
    if (energy.at(type) != 0.0)
    {
      line += fmt::format("{}{} {:.2f} %", first ? "" : ", ", word, pc(energy.at(type)));
      first = false;
    }
  }
  line += fmt::format("}}; served + raw {:.2f} %", pc(served) + pc(raw));
  if (type == ServedTypeOf(static_cast<int>(InterfaceDielectric::MA)))
  {
    line +=
        fmt::format("; MA of what was served: beyond the library bar ({:g}) {:.2f} % of "
                    "N_MA, without a convergence record {:.2f} %, b_conv mean {:.4g} "
                    "and largest {:.4g}",
                    kMaLibraryConvergenceBar, pc(ma.beyond), pc(ma.ungraded),
                    ma.mean_b_conv, ma.largest_b_conv);
  }
  return line;
}

namespace
{

nlohmann::json SourceMetadata(int source, const ServedPartResult &part, std::int64_t drive)
{
  const V2Totals &t = part.totals;
  nlohmann::json s;
  s["Source"] = source;
  s["RawTotal"] = t.raw_total;
  s["ConsistentTotal"] = t.consistent_total;
  s["CoveredShare"] = t.covered_share;
  s["PiecesWithoutD"] = t.pieces_without_d;
  s["DriveOwners"] = drive;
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
  for (const V2Row &r : part.rows.rows)  // the boxed rows and their lines (WR-R31, WR-R37)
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
                                {"ClippedShares", r.clipped_shares},  // MAJOR-1 (C)
                                {"ClippedServed", r.clipped_served},
                                {"QuadratureGap", r.box_quadrature_gap},  // C m3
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
  const ContactCounts &c = part.contacts;  // WR-R27, WR-R32: the Maxwell route's names
  const auto finite_or_null = [](double x)
  { return std::isfinite(x) ? nlohmann::json(x) : nlohmann::json(nullptr); };
  s["Reading"] = {{"ContactConductorsSections", c.sections},
                  {"ContactConductors3D", c.placements},
                  {"ContactSliverSections", c.sections_sliver},
                  {"ContactSliver3D", c.placements_sliver},
                  {"ContactLargestPassing", finite_or_null(c.largest_passing)},
                  {"ContactSmallestRefused", finite_or_null(c.smallest_refused)},
                  {"SpreadLargestPassing", finite_or_null(c.spread_largest_passing)},
                  {"SpreadSmallestRefused", finite_or_null(c.spread_smallest_refused)},
                  {"ContactUnreadRows3D", c.unread_rows},
                  {"ContactUnreadPlacements3D", c.unread_placements},
                  {"ContactUnreadRunsSections", c.unread_section_runs},
                  {"ContactUnreadPlacesSections", c.unread_section_places},
                  {"ContactBlindGroupsSections", c.blind_section_groups}};
  for (std::size_t T = 0; T < kServedTypes; T++)  // review B m5: beside the counts
  {
    s["Reading"]["ContactUnreadServedShareSections"][kServedTypeNames[T]] =
        c.unread_served_share[T];
  }
  return s;
}

// WR-R66 (4): the device's conductors at two prescribed potentials, named (all in the json,
// the first three in the line); never a stop.
nlohmann::json TwoPotentialConductorsJson(const WiringRoot &w, const IoData &iodata,
                                          std::string &line)
{
  nlohmann::json named = nlohmann::json::array();
  for (const auto &c : TwoPotentialConductorsOf(
           w.conductor_attributes, PrescribedPotentialWords(iodata.boundaries)))
  {
    const auto i = static_cast<std::size_t>(c.conductor);
    const auto &x = w.conductor_name.at(i);
    const std::array<double, 3> um{x[0] * w.to_um, x[1] * w.to_um, x[2] * w.to_um};
    named.push_back({{"Conductor", c.conductor},
                     {"NameUm", um},
                     {"Potentials", c.potentials},
                     {"Attributes", w.conductor_attributes[i]}});
    std::string words;
    for (const auto &p : c.potentials)
    {
      words += (words.empty() ? "" : ", ") + p;
    }
    line += (named.size() <= 3)
                ? fmt::format("; conductor {} at ({:.6g}, {:.6g}, {:.6g}) um: {}",
                              c.conductor, um[0], um[1], um[2], words)
                : "";
  }
  return named;
}

}  // namespace

namespace
{

// THE ROOT'S ROWS (review C minor 4): the lines, rows and palace.json words a served run
// forms on the root alone after the serving's last collective (ServeElectrostaticRun tells
// a failure here on every rank by name).
void ServedRootRows(const IoData &iodata, const ResponseCorrection &request,
                    const ServingRoute &route, std::span<const SourceRawEnergies> raw,
                    const std::map<int, std::string> &types, const std::set<int> &regions,
                    const SolvedRun &run, MPI_Comm comm, ElectrostaticServing &out)
{
  const CoverageThresholds bars{request.coverage.build_target,
                                request.coverage.max_uncovered_share};
  const std::string words =
      "Identification v2: p corrected is over the energy-consistent total E_cons and the "
      "column 'p corrected over the raw total' over E_raw; a row reads RESOLVED-INTERIM "
      "(CHECK) only when settled under adaptive rounds (the settled test, interim)";
  const std::string route_digest = RouteDigest(route);  // the settled test's
  out.metadata["Resolution"] = ResolutionMetadata(route_digest);
  for (std::size_t k = 0; k < raw.size(); k++)
  {
    const ServedPartResult &part = out.solve.parts.at(k);
    const auto served_set = ServedSetRecordOf(route, out.solve, std::int32_t(k), comm);
    std::set<std::int64_t> drive;
    for (const auto &r : out.solve.records)
    {
      if (r.record.field.field == static_cast<std::int32_t>(k) &&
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
    Mpi::Print(comm,
               "Identification v2 totals, source {}: E_raw {:.9e} J, E_cons {:.9e} J "
               "(covered share {:.4f}; served pieces without D {}); owners read DRIVE {}\n",
               raw[k].source, part.totals.raw_total, part.totals.consistent_total,
               part.totals.covered_share, without_d, drive.size());
    Mpi::Print(comm, "{}\n{}\n", ServingLedgerLine(part.check, k),
               V2RowsLine(part.rows, k));
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      if (part.check.entries[T] > 0)
      {
        Mpi::Print(comm, "{}\n", V2CoverageLine(raw[k].source, T, part.totals, part.ma));
      }
    }
    const auto m90 = WallsM90(out.solve.records, out.solve.walls, std::int32_t(k));
    for (auto &row : V2ParticipationRows(raw[k], types, regions, run.entries, part, bars))
    {
      row.route_digest = route_digest, row.served_digest = served_set->digest;
      row.served_set = served_set;
      row.m90 = RowWallsM90(row.interface, run.entries, m90);  // the walls' h / R
      out.rows.push_back(std::move(row));
    }
    out.metadata["Sources"].push_back(
        SourceMetadata(raw[k].source, part, static_cast<std::int64_t>(drive.size())));
    if (part.placing.acted)  // the stored models placed by the solved field
    {
      out.metadata["Sources"].back()["Placing"] =
          PlacingJson(part.placing, run.entries, part.totals.corrected, part.rows);
    }
  }
  Mpi::Print(comm, "{}\n", words);
  out.metadata["Words"] = words;
  out.metadata["Records"] = out.solve.records.size();
  out.metadata["MaLibraryConvergenceBar"] = kMaLibraryConvergenceBar;
  if (route.root)
  {
    std::string first;
    const auto named = TwoPotentialConductorsJson(*route.root, iodata, first);
    Mpi::Print(
        comm,
        "Identification v2 conductors: {} carry two prescribed potentials (a terminal "
        "configuration made by attribute must hold one potential a connected "
        "conductor){}\n",
        named.size(), first);
    out.metadata["TwoPotentialConductors"] = {{"Count", named.size()},
                                              {"Conductors", named}};
  }
}

}  // namespace

ElectrostaticServing
ServeElectrostaticRun(const IoData &iodata, const ResponseCorrection &request,
                      LaplaceOperator &laplace_op, const SurfacePostOperator &surf,
                      const ServingRoute &route, std::span<const Vector> V,
                      std::span<const SourceRawEnergies> raw,
                      const std::map<int, std::string> &types, const std::set<int> &regions)
{
  if (raw.size() != V.size())
  {
    throw std::logic_error(fmt::format(
        "identification v2 serving: raw energies of {} sources for {} solved sources",
        raw.size(), V.size()));
  }
  const SolvedRun run =
      ElectrostaticSolvedRun(iodata, request, laplace_op, laplace_op.GetMaterialOp(), surf,
                             V, RouteProcess(route));
  mfem::ParFiniteElementSpace &h1 = laplace_op.GetH1Space().Get();
  std::vector<std::unique_ptr<mfem::ParGridFunction>> potentials;
  std::vector<SolvedPart> parts;
  for (std::size_t k = 0; k < V.size(); k++)
  {
    auto &phi = *potentials.emplace_back(std::make_unique<mfem::ParGridFunction>(&h1));
    phi.SetFromTrueDofs(V[k]);
    phi *= run.volt;  // the potential in volts (a stored Q is J per V^2)
    parts.push_back(SolvedPartOf(raw[k], run.entries, phi));
  }
  ElectrostaticServing out;
  const auto serving = std::chrono::steady_clock::now();
  out.solve = ServeSolvedRun(laplace_op.GetH1Space().GetParMesh(), route, parts, run);
  MPI_Comm comm = laplace_op.GetComm();
  NoteSamplesAcceptedByImage(comm, out.metadata);  // E-21a: all ranks
  const std::chrono::duration<double> served = std::chrono::steady_clock::now() - serving;
  Mpi::Print(
      comm,
      "Identification v2 serving, stage times: the serving after the solve (the plan, "
      "the stored models, the sections, the cells' ledgers, the totals) {:.2f} s; the "
      "root's high water {:.3f} GB\n",
      served.count(), double(memory_reporting::GetPeakMemory()) / 1e9);
  out.metadata["PointsUnconvergedAcceptedByImage"] =
      NotePointsAcceptedByImage(comm);  // WR-R81: the walk's and the locators', all ranks
  // The root's rows (review C minor 4): a failure there is told on every rank by name,
  // never an end of the job by std::terminate on the root alone.
  std::string stop;
  if (Mpi::Root(comm))
  {
    try
    {
      ServedRootRows(iodata, request, route, raw, types, regions, run, comm, out);
    }
    catch (const std::exception &e)
    {
      stop = std::string("identification v2 serving, the root's rows: ") + e.what();
    }
  }
  StopOnRootText(comm, stop);
  return out;
}

TableRowStream::TableRowStream(Table &table, std::ostream &os) : table_(table), os_(os)
{
  table_.append_header(row_);
  os_.write(row_.data(), static_cast<std::streamsize>(row_.size()));
  row_.clear();
}

void TableRowStream::EndRow()
{
  for (const Column &column : table_)
  {
    if (column.data.size() != 1 || column.text.size() != (column.print_as_text ? 1 : 0))
    {
      // One cell of the other kind (a text cell also holds a NaN in `data`): its cause.
      const std::string cause =
          (column.data.size() != 1)
              ? fmt::format("{} cells in column {}{}", column.data.size(), column.name,
                            column.print_as_text ? " (text)" : "")
          : column.print_as_text
              ? fmt::format("a number in text column {}", column.name)
              : fmt::format("a text cell in number column {}", column.name);
      throw std::logic_error("identification v2 serving: a table's row with " + cause);
    }
  }
  if (os_)
  {
    table_.append_row(row_, 0);
    os_.write(row_.data(), static_cast<std::streamsize>(row_.size()));
    row_.clear();
  }
  for (Column &column : table_)
  {
    column.data.clear();
    column.text.clear();
  }
}

void WriteServedOwnersTable(const std::string &path, const ServedSolve &solve,
                            std::span<const SourceRawEnergies> raw,
                            std::span<const std::array<double, 2>> source_points)
{
  Table table;
  table.insert(Column::Integer("source", "source"));
  table.insert(Column::Integer("owner_h", "owner h (hand-over index)"));  // WR-R47 (2)
  table.insert(Column::Integer("owner_c", "owner c (canonical index)"));
  table.insert(Column::Integer("row", "OwnerList row"));
  table.insert(Column::Integer("run", "run"));
  table.insert(Column::Text("by", "served by"));
  table.insert(Column::Text("word", "word"));
  table.insert(Column::Text("entry_list", "stored list"));  // WR-R47 (2)
  table.insert(Column::Text("entry_key", "stored key"));
  table.insert(Column::Text("entry_build", "stored build"));
  for (const char *kind : {"served", "thin"})
  {
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      table.insert(fmt::format("{}_{}", kind, kServedTypeNames[T]),
                   fmt::format("{} {} (J)", kind, kServedTypeNames[T]));
    }
  }
  for (std::size_t T = 0; T < kServedTypes; T++)  // review B m4: its target region at T
  {
    table.insert(Column::Integer(fmt::format("holds_{}", kServedTypeNames[T]),
                                 fmt::format("holds target {}", kServedTypeNames[T])));
  }
  if (!source_points.empty())  // a Maxwell run's (named edit E-23)
  {
    if (source_points.size() != raw.size())
    {
      throw std::logic_error("identification v2 serving: a source without its point");
    }
    table.insert("frequency", "frequency (GHz)");
    table.insert(Column::Integer("excitation", "excitation"));
    table.insert("residual", "residual");
    table.insert("departure", "departure");
  }
  table.insert("cell_device", "device cells (J)");
  table.insert("cell_device_d", "device cells with D (J)");
  table.insert("cell_stored", "stored cell energy (J)");
  table.insert(Column::Integer("pieces_without_d", "pieces without D"));
  table.insert(Column::Text("cell_word", "cell form"));
  if (solve.box_thin.size() != solve.boxed_entries.size() ||
      solve.box_served.size() != solve.boxed_entries.size() ||
      solve.owner_c.size() != solve.records.size() ||
      solve.stored_entry.size() != solve.records.size())
  {
    throw std::logic_error(
        "identification v2 serving: a box's column without its entry, or a record without "
        "its canonical owner or its stored entry");
  }
  for (std::size_t j = 0; j < solve.boxed_entries.size(); j++)  // WR-R31 (addition)
  {
    table.insert(fmt::format("box_{}", solve.boxed_entries[j]),
                 fmt::format("thin in box {} (J)", solve.boxed_entries[j]));
    table.insert(fmt::format("box_served_{}", solve.boxed_entries[j]),  // WR-R42
                 fmt::format("served in box {} (J)", solve.boxed_entries[j]));
  }
  // The rows' checks first, in the rows' order: a refused table touches no file.
  for (std::size_t k = 0; k < solve.records.size(); k++)
  {
    const OwnerRecord &r = solve.records[k].record;
    const auto f = static_cast<std::size_t>(r.field.field);
    if (f >= raw.size())
    {
      throw std::logic_error(fmt::format(
          "identification v2 serving: a record of part {} of {} sources", f, raw.size()));
    }
    static_cast<void>(kCauseNames.at(static_cast<std::size_t>(r.by)));
    for (std::size_t j = 0; j < solve.boxed_entries.size(); j++)
    {
      static_cast<void>(solve.box_thin[j].at(k));
      static_cast<void>(solve.box_served[j].at(k));
    }
  }
  // Each column found once by its name (the rows' cells go to them directly).
  Column &source = table["source"], &owner_h = table["owner_h"],
         &owner_c = table["owner_c"], &row = table["row"], &run = table["run"],
         &by = table["by"], &word = table["word"], &cell_device = table["cell_device"],
         &cell_device_d = table["cell_device_d"], &cell_stored = table["cell_stored"],
         &pieces_without_d = table["pieces_without_d"], &cell_word = table["cell_word"];
  const std::array<Column *, 3> entry_col = {&table["entry_list"], &table["entry_key"],
                                             &table["entry_build"]};
  std::array<Column *, kServedTypes> served_col{}, thin_col{}, holds_col{};
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    served_col[T] = &table[fmt::format("served_{}", kServedTypeNames[T])];
    thin_col[T] = &table[fmt::format("thin_{}", kServedTypeNames[T])];
    holds_col[T] = &table[fmt::format("holds_{}", kServedTypeNames[T])];
  }
  std::array<Column *, 4> point_col{};  // frequency, excitation, residual, departure
  if (!source_points.empty())
  {
    point_col = {&table["frequency"], &table["excitation"], &table["residual"],
                 &table["departure"]};
  }
  std::vector<std::array<Column *, 2>> box_col;
  for (int b : solve.boxed_entries)
  {
    box_col.push_back(
        {&table[fmt::format("box_{}", b)], &table[fmt::format("box_served_{}", b)]});
  }
  auto write_rows = [&](std::ostream &os)
  {
    TableRowStream rows(table, os);
    for (std::size_t k = 0; k < solve.records.size(); k++)
    {
      const ServedRecord &served = solve.records[k];
      const OwnerRecord &r = served.record;
      const auto f = static_cast<std::size_t>(r.field.field);
      source << static_cast<double>(raw[f].source);
      owner_h << static_cast<double>(r.owner);
      owner_c << static_cast<double>(solve.owner_c[k]);
      row << static_cast<double>(r.row);
      run << static_cast<double>(served.run);
      by << std::string(kCauseNames.at(static_cast<std::size_t>(r.by)));
      word << (r.word.empty() ? std::string("-") : r.word);
      const StoredEntryName &entry = solve.stored_entry[k];
      const std::array<const std::string *, 3> entry_text = {&entry.list, &entry.key,
                                                             &entry.build};
      for (std::size_t e = 0; e < entry_text.size(); e++)
      {
        *entry_col[e] << (entry_text[e]->empty() ? std::string("-")
                                                 : CsvKey(*entry_text[e]));
      }
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        *served_col[T] << r.served[T];
        *thin_col[T] << r.thin[T];
      }
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        *holds_col[T] << (served.holds[T] ? 1.0 : 0.0);
      }
      if (!source_points.empty())  // a Maxwell run's
      {
        *point_col[0] << source_points[f][0];
        *point_col[1] << source_points[f][1];
        *point_col[2] << r.residual;
        *point_col[3] << r.departure;
      }
      cell_device << r.cell_device;
      cell_device_d << r.cell_device_d;
      cell_stored << r.cell_stored;
      pieces_without_d << static_cast<double>(r.pieces_without_d);
      cell_word << (served.cell_word.empty() ? std::string("-") : served.cell_word);
      for (std::size_t j = 0; j < box_col.size(); j++)
      {
        *box_col[j][0] << solve.box_thin[j][k];
        *box_col[j][1] << solve.box_served[j][k];
      }
      rows.EndRow();
    }
  };
  WriteOutputFile(path, write_rows);
}

void WriteServedOwnersTable(const std::string &path, const ServedSolve &solve,
                            std::span<const SourceRawEnergies> raw)
{
  WriteServedOwnersTable(path, solve, raw, {});  // named edit E-23: an electrostatic run's
}

void WriteServedOwnersFile(MPI_Comm comm, bool write, const std::string &path,
                           const ServedSolve &solve, std::span<const SourceRawEnergies> raw)
{
  std::string stop;
  if (write && Mpi::Root(comm))
  {
    try
    {
      WriteServedOwnersTable(path, solve, raw);
    }
    catch (const std::exception &e)
    {
      stop = std::string("identification v2 serving, the per-owner file: ") + e.what();
    }
  }
  StopOnRootText(comm, stop);
}

}  // namespace palace::identv2
