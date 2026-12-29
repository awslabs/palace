// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2electrostaticserving.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <iterator>
#include <limits>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <fmt/compile.h>
#include <fmt/format.h>
#include <mfem.hpp>
#include "fem/coefficient.hpp"
#include "fem/gridfunction.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/laplaceoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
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
  T.SetIntPoint(&ip);
  mfem::Vector image(3);
  T.Transform(ip, image);
  image -= point;
  const double off = image.Normlinf(), scale = std::sqrt(std::abs(T.Weight()));
  // The bar: 1e-10 of the element's scale, plus 64 ulps of the point (its coordinates'
  // own rounding, which a tiny element far from the origin would not hold).
  const double bar =
      1.0e-10 * scale + 64.0 * std::numeric_limits<double>::epsilon() * point.Normlinf();
  if (found == mfem::InverseElementTransformation::Unknown || !(off <= bar))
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

SolvedRun ElectrostaticSolvedRun(const IoData &iodata, const ResponseCorrection &request,
                                 LaplaceOperator &laplace_op,
                                 const MaterialOperator &mat_op,
                                 const SurfacePostOperator &surf, std::span<const Vector> V)
{
  SolvedRun run;
  run.entries = owners::OwnerCellsTargetsOf(iodata, request.target_interfaces);
  run.density_degree = owners::DensityDegree(iodata);
  run.um_per_unit = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1.0e6;
  run.nm_per_unit = 1000.0 * run.um_per_unit;
  const PassRadius radius = PassRadiusOf(
      iodata, Version4Process(request, iodata.units.GetMeshLengthRelativeScale()));
  run.settings.models.t_um = kMatchingToleranceR * radius.R_um;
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
  run.options.run = StoreRunKind::kElectrostatic;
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
      "{:.2f} %, SLOTS {:.2f} %, CONDUCTORS {:.2f} %, UNANCHORED {:.2f} %); raw {:.2f} % "
      "by "
      "word {{",
      pc(served), N, pc(Of(totals, ServedBy::kStoredModel, type)), pc(sections),
      pc(Of(totals, ServedBy::kSectionOwner, type)),
      pc(Of(totals, ServedBy::kSectionNotBuilt, type)),
      pc(Of(totals, ServedBy::kSectionDrive, type)),
      pc(Of(totals, ServedBy::kSectionSlots, type)),
      pc(Of(totals, ServedBy::kSectionConductors, type)),
      pc(Of(totals, ServedBy::kSectionUnanchored, type)), pc(raw));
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
                  {"ContactUnreadRows3D", c.unread_rows},
                  {"ContactUnreadPlacements3D", c.unread_placements},
                  {"ContactUnreadRunsSections", c.unread_section_runs},
                  {"ContactUnreadPlacesSections", c.unread_section_places},
                  {"ContactBlindGroupsSections", c.blind_section_groups}};
  return s;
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
  const SolvedRun run = ElectrostaticSolvedRun(iodata, request, laplace_op,
                                               laplace_op.GetMaterialOp(), surf, V);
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
  const std::chrono::duration<double> served = std::chrono::steady_clock::now() - serving;
  Mpi::Print(
      comm,
      "Identification v2 serving, stage times: the serving after the solve (the plan, "
      "the stored models, the sections, the cells' ledgers, the totals) {:.2f} s; the "
      "root's high water {:.3f} GB\n",
      served.count(), double(memory_reporting::GetPeakMemory()) / 1e9);
  if (!Mpi::Root(comm))
  {
    return out;
  }
  const CoverageThresholds bars{request.coverage.build_target,
                                request.coverage.max_uncovered_share};
  const std::string words =
      "Identification v2: p corrected is over the energy-consistent total E_cons and the "
      "column 'p corrected over the raw total' over E_raw; every row of the new route "
      "reads DO-NOT-USE until its resolution census exists";
  for (std::size_t k = 0; k < raw.size(); k++)
  {
    const ServedPartResult &part = out.solve.parts.at(k);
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
    for (auto &row : V2ParticipationRows(raw[k], types, regions, run.entries, part, bars))
    {
      out.rows.push_back(std::move(row));
    }
    out.metadata["Sources"].push_back(
        SourceMetadata(raw[k].source, part, static_cast<std::int64_t>(drive.size())));
  }
  Mpi::Print(comm, "{}\n", words);
  out.metadata["Words"] = words;
  out.metadata["Records"] = out.solve.records.size();
  out.metadata["MaLibraryConvergenceBar"] = kMaLibraryConvergenceBar;
  return out;
}

ServedCsvRows::ServedCsvRows(std::string path, Table columns)
  : path_(std::move(path)), columns_(std::move(columns))
{
  const ColumnOptions &defaults = columns_.col_options;
  for (auto it = columns_.cbegin(); it != columns_.cend(); ++it)
  {
    // Column::format_row's width and format strings, once a column.
    const Column &c = *it;
    CellFormat f;
    f.integer = c.print_as_int, f.text = c.print_as_text;
    const std::size_t width = c.col_width(defaults);
    f.width = static_cast<int>(width);
    if (f.integer)
    {
      f.format = fmt::format("{{:>{width}d}}", fmt::arg("width", width));
    }
    else if (!f.text)
    {
      const auto sign = c.fmt_sign.value_or(defaults.fmt_sign);
      const auto prec = c.float_precision.value_or(defaults.float_precision);
      f.format = fmt::format("{{:>{sign:s}{width}.{prec}e}}", fmt::arg("sign", sign),
                             fmt::arg("width", width), fmt::arg("prec", prec));
      f.precision = static_cast<int>(prec);
      f.sign = (sign == "+")  ? CellFormat::Sign::kPlus
               : sign.empty() ? CellFormat::Sign::kNone
                              : CellFormat::Sign::kOther;
    }
    formats_.push_back(std::move(f));
  }
  numbers_.assign(formats_.size(), 0.0);
  texts_.assign(formats_.size(), std::string());
  set_.assign(formats_.size(), 0);
  const std::string header = columns_.format_header();
  block_.append(header.data(), header.data() + header.size());
}

std::size_t ServedCsvRows::IndexOf(std::string_view name) const
{
  std::size_t i = 0;
  for (auto it = columns_.cbegin(); it != columns_.cend(); ++it, i++)
  {
    if (it->name == name)
    {
      return i;
    }
  }
  throw std::out_of_range(fmt::format("Column {} not found in table", name));
}

void ServedCsvRows::Number(std::size_t column, double value)
{
  if (formats_.at(column).text)
  {
    throw std::logic_error("identification v2 serving: a number in a text column");
  }
  numbers_[column] = value, set_[column] = 1;
}

void ServedCsvRows::Text(std::size_t column, std::string_view value)
{
  if (!formats_.at(column).text)
  {
    throw std::logic_error("identification v2 serving: a text in a number's column");
  }
  texts_[column].assign(value), set_[column] = 1;
}

void ServedCsvRows::EndRow()
{
  const auto out = fmt::appender(block_);
  const std::string_view column_end = columns_.print_col_separator,
                         row_end = columns_.print_row_separator;
  for (std::size_t i = 0; i < formats_.size(); i++)
  {
    const CellFormat &f = formats_[i];
    if (set_[i] == 0)
    {
      throw std::logic_error("identification v2 serving: a table's row without a cell");
    }
    set_[i] = 0;
    if (i > 0)
    {
      block_.append(column_end.data(), column_end.data() + column_end.size());
    }
    const double val = numbers_[i];
    if (f.text)
    {
      fmt::format_to(out, FMT_COMPILE("{:>{}}"), std::string_view(texts_[i]), f.width);
    }
    else if (std::isnan(val))
    {
      const std::string_view cell = "nan";
      block_.append(cell.data(), cell.data() + cell.size());
    }
    else if (f.integer && std::isinf(val))
    {
      const std::string_view cell = std::signbit(val) ? "-inf" : "inf";
      block_.append(cell.data(), cell.data() + cell.size());
    }
    else if (f.integer)
    {
      fmt::format_to(out, FMT_COMPILE("{:>{}d}"), int(val), f.width);
    }
    else if (std::isinf(val))
    {
      std::string cell = fmt::format(fmt::runtime(f.format), val);
      cell.erase(0, cell.find_first_not_of(' '));
      block_.append(cell.data(), cell.data() + cell.size());
    }
    else if (f.sign == CellFormat::Sign::kPlus)
    {
      fmt::format_to(out, FMT_COMPILE("{:>+{}.{}e}"), val, f.width, f.precision);
    }
    else if (f.sign == CellFormat::Sign::kNone)
    {
      fmt::format_to(out, FMT_COMPILE("{:>{}.{}e}"), val, f.width, f.precision);
    }
    else
    {
      fmt::format_to(out, fmt::runtime(f.format), val);
    }
  }
  block_.append(row_end.data(), row_end.data() + row_end.size());
  rows_++;
  if (block_.size() >= kBlockBytes)
  {
    Flush();
  }
}

void ServedCsvRows::Flush()
{
  WriteOutputFile(
      path_, [&](std::ostream &os)
      { os.write(block_.data(), static_cast<std::streamsize>(block_.size())); },
      started_ ? std::ios::app : std::ios::trunc);
  started_ = true;
  block_.clear();
}

void ServedCsvRows::Close()
{
  if (closed_)
  {
    return;
  }
  if (!started_ || block_.size() != 0)
  {
    Flush();
  }
  closed_ = true;
}

void WriteServedOwnersTable(const std::string &path, const ServedSolve &solve,
                            std::span<const SourceRawEnergies> raw,
                            std::span<const std::array<double, 2>> source_points)
{
  // The columns on a table as before; the rows through ServedCsvRows (the same bytes,
  // never the whole table held).
  Table table;
  table.insert(Column::Integer("source", "source"));
  table.insert(Column::Integer("owner", "owner"));
  table.insert(Column::Integer("row", "OwnerList row"));
  table.insert(Column::Integer("run", "run"));
  table.insert(Column::Text("by", "served by"));
  table.insert(Column::Text("word", "word"));
  for (const char *kind : {"served", "thin"})
  {
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      table.insert(fmt::format("{}_{}", kind, kServedTypeNames[T]),
                   fmt::format("{} {} (J)", kind, kServedTypeNames[T]));
    }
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
  if (solve.box_thin.size() != solve.boxed_entries.size())
  {
    throw std::logic_error("identification v2 serving: a box's column without its entry");
  }
  for (std::size_t j = 0; j < solve.boxed_entries.size(); j++)  // WR-R31 (addition)
  {
    table.insert(fmt::format("box_{}", solve.boxed_entries[j]),
                 fmt::format("thin in box {} (J)", solve.boxed_entries[j]));
  }
  ServedCsvRows rows(path, std::move(table));
  // Each column's index, once (the names as declared above).
  const std::size_t c_source = rows.IndexOf("source"), c_owner = rows.IndexOf("owner"),
                    c_row = rows.IndexOf("row"), c_run = rows.IndexOf("run"),
                    c_by = rows.IndexOf("by"), c_word = rows.IndexOf("word"),
                    c_cell_device = rows.IndexOf("cell_device"),
                    c_cell_device_d = rows.IndexOf("cell_device_d"),
                    c_cell_stored = rows.IndexOf("cell_stored"),
                    c_pieces = rows.IndexOf("pieces_without_d"),
                    c_cell_word = rows.IndexOf("cell_word");
  std::array<std::size_t, kServedTypes> c_served, c_thin;
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    c_served[T] = rows.IndexOf(fmt::format("served_{}", kServedTypeNames[T]));
    c_thin[T] = rows.IndexOf(fmt::format("thin_{}", kServedTypeNames[T]));
  }
  const bool points = !source_points.empty();
  const std::size_t c_frequency = points ? rows.IndexOf("frequency") : 0,
                    c_excitation = points ? rows.IndexOf("excitation") : 0,
                    c_residual = points ? rows.IndexOf("residual") : 0,
                    c_departure = points ? rows.IndexOf("departure") : 0;
  std::vector<std::size_t> c_box;
  for (std::size_t j = 0; j < solve.boxed_entries.size(); j++)
  {
    c_box.push_back(rows.IndexOf(fmt::format("box_{}", solve.boxed_entries[j])));
  }
  for (std::size_t k = 0; k < solve.records.size(); k++)
  {
    const ServedRecord &served = solve.records[k];
    const OwnerRecord &r = served.record;
    const auto f = static_cast<std::size_t>(r.field.field);
    if (f >= raw.size())
    {
      throw std::logic_error(fmt::format(
          "identification v2 serving: a record of part {} of {} sources", f, raw.size()));
    }
    rows.Number(c_source, static_cast<double>(raw[f].source));
    rows.Number(c_owner, static_cast<double>(r.owner));
    rows.Number(c_row, static_cast<double>(r.row));
    rows.Number(c_run, static_cast<double>(served.run));
    rows.Text(c_by, kCauseNames.at(static_cast<std::size_t>(r.by)));
    rows.Text(c_word, r.word.empty() ? std::string_view("-") : std::string_view(r.word));
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      rows.Number(c_served[T], r.served[T]);
      rows.Number(c_thin[T], r.thin[T]);
    }
    if (points)  // named edit E-23
    {
      rows.Number(c_frequency, source_points[f][0]);
      rows.Number(c_excitation, source_points[f][1]);
      rows.Number(c_residual, r.residual);
      rows.Number(c_departure, r.departure);
    }
    rows.Number(c_cell_device, r.cell_device);
    rows.Number(c_cell_device_d, r.cell_device_d);
    rows.Number(c_cell_stored, r.cell_stored);
    rows.Number(c_pieces, static_cast<double>(r.pieces_without_d));
    rows.Text(c_cell_word, served.cell_word.empty() ? std::string_view("-")
                                                    : std::string_view(served.cell_word));
    for (std::size_t j = 0; j < solve.boxed_entries.size(); j++)
    {
      rows.Number(c_box[j], solve.box_thin[j].at(k));
    }
    rows.EndRow();
  }
  rows.Close();
}

void WriteServedOwnersTable(const std::string &path, const ServedSolve &solve,
                            std::span<const SourceRawEnergies> raw)
{
  WriteServedOwnersTable(path, solve, raw, {});  // named edit E-23: an electrostatic run's
}

}  // namespace palace::identv2
