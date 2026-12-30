// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwellsolve.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2maxwellserving.hpp"
#include "models/identificationv2maxwelltotals.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingdevice.hpp"
#include "models/identificationv2servingplacingpass.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

double Positive(double x, const char *what)
{
  if (!(x > 0.0) || !std::isfinite(x))
  {
    throw std::invalid_argument(fmt::format("the Maxwell serving after the solve: {} {} is "
                                            "not a positive finite number",
                                            what, x));
  }
  return x;
}

// THE MA RECORDS OF THE SERVED BUILDS (the root's; W6a's reading in ServeSolvedRun): each
// served record's build's entry read once, JSON only (MaRecordOf), by build name; with
// `stored`, per record the stored entry that served it (StoredEntriesOf on the same index:
// the per-owner file's entry columns, WR-R47 (2)).
std::map<std::string, std::optional<MaRecord>>
MaRecordsOf(const ServingRoute &route, const StoreReadOptions &options,
            const ServedEnergies &served, std::vector<StoredEntryName> *stored = nullptr)
{
  std::map<std::string, std::optional<MaRecord>> ma;
  StoreReadOptions json = options;
  json.json_only = true;
  const StoreIndex index = ReadStoreIndex(route.store, json);
  for (const ServedRecord &k : served.records)
  {
    const std::string &name = RecordServed(k.record) ? ServedBuildOf(k, served) : "";
    if (name.empty() || ma.count(name) > 0)
    {
      continue;
    }
    const auto row = std::find_if(index.rows.begin(), index.rows.end(),
                                  [&](const StoreIndexRow &r) { return r.name == name; });
    if (index.refusal || row == index.rows.end())
    {
      throw std::logic_error("a served build is not in the store's index: " + name);
    }
    const StoredBuild build = ReadStoredBuild(route.store, index, *row, false, json);
    if (build.refusal)
    {
      throw std::logic_error("a served build's entry is refused at its second read: " +
                             name);
    }
    ma.emplace(name, MaRecordOf(build.entry));
  }
  if (stored != nullptr)
  {
    *stored = StoredEntriesOf(served.records, served, index);
  }
  return ma;
}

// The feet of the run's reads that are no anchor (WM-R5), summed over ranks in double.
std::pair<double, double> FeetCounts(const MaxwellServingState &state, MPI_Comm comm)
{
  double counts[2] = {0.0, 0.0};
  for (const MaxwellPlacementRead &r : state.reads)
  {
    counts[0] += static_cast<double>(r.feet_off_metal);
    counts[1] += static_cast<double>(r.feet_beyond_thickness);
  }
  Mpi::GlobalSum(2, counts, comm);
  return {counts[0], counts[1]};
}

}  // namespace

MaxwellServedSolve ServeMaxwellSolvedRun(mfem::ParMesh &mesh, const ServingRoute &route,
                                         std::span<const MaxwellSolvedField> fields,
                                         const SolvedRun &run, WalkMesh &walk,
                                         const MaxwellFeet &feet,
                                         std::span<const Point3> port_points)
{
  MPI_Comm comm = mesh.GetComm();
  const bool root = Mpi::Root(comm);
  const double volt = Positive(run.volt, "volt"), joule = Positive(run.joule, "joule");
  const double to_um = Positive(run.um_per_unit, "um_per_unit");
  if (std::abs(run.settings.models.length_scale * to_um - 1.0) > 1.0e-12 || !run.density ||
      !run.epsilon || fields.empty())
  {
    throw std::invalid_argument("the Maxwell serving after the solve: the settings' length "
                                "scale is not 1 / um_per_unit, no density or permittivity, "
                                "or no field");
  }
  std::vector<MaxwellFieldParts> parts;
  for (const MaxwellSolvedField &field : fields)
  {
    if (field.re == nullptr || field.im == nullptr ||
        field.re->ParFESpace() != field.im->ParFESpace() ||
        field.re->ParFESpace() != fields.front().re->ParFESpace() ||
        field.raw_entry.size() != run.entries.size())
    {
      throw std::invalid_argument("the Maxwell serving after the solve: a field without "
                                  "both parts on the run's one space or with raw energies "
                                  "not one an entry");
    }
    parts.push_back({field.re, field.im});
  }
  MaxwellServedSolve out;
  ServingPlan plan;
  std::string local_error;
  try
  {
    if (root && (route.root == nullptr || route.cells_input == nullptr))
    {
      throw std::logic_error("the held route has no wiring root or no P4 input");
    }
    plan = root ? PlanServing(route) : ServingPlan();
    out.solve.plan = plan.ledger;
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the serving plan: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  // THE CUT FIRST, in every run: the surface cells are cut before any stored model is
  // served (one order of the passes), and held through the stored models' stage.
  const SurfaceCells cells = CutSurfaceCells(
      comm, mesh, run.entries, run.density_degree, run.nm_per_unit,
      root ? route.cells_input.get() : nullptr,
      root ? nullptr : fields.front().re->ParFESpace()->GetParMesh(), port_points);
  const double tau = run.settings.models.walk.tau;
  // The part density in Palace's units times joule; the whole field's by MaxwellWhole.
  const SurfaceDensity part = [&](std::int32_t e, std::size_t f, int be, const Point3 &x)
  { return joule * run.density(e, f, be, x); };
  // Whole field F's density reads both its parts at every sample: both formed before it.
  DensityPart whole_part;
  if (run.density_part)
  {
    whole_part = [&run](std::size_t F)
    {
      run.density_part(2 * F);
      run.density_part(2 * F + 1);
    };
  }
  const SurfaceDensity whole_density = MaxwellFieldDensity(part);
  // A whole field's ledger over `classify` (its two parts formed first): the key's pass's
  // (its one classifier: its keys kept through the pass; each field's terms kept for its
  // final ledger) and the final (the batch's one table: its keys kept through the fields; a
  // field's terms of the pass read there and dropped).
  LedgerKeys pass_keys, final_keys;
  std::vector<LedgerTerms> field_terms(fields.size());
  bool in_pass = true;
  const auto field_ledger = [&](std::size_t F, const CellClassifier &classify)
  {
    const SurfaceDensity density = [&](std::int32_t e, std::size_t, int be, const Point3 &x)
    { return whole_density(e, F, be, x); };
    const DensityPart field_part =
        whole_part ? DensityPart([&](std::size_t) { whole_part(F); }) : DensityPart();
    LedgerTerms *const terms =
        (in_pass || !field_terms.at(F).empty()) ? &field_terms[F] : nullptr;
    owners::CellLedger ledger =
        std::move(ServingCellLedgers(comm, cells, classify, 1, density, field_part,
                                     in_pass ? &pass_keys : &final_keys, terms, F)
                      .at(0));
    if (!in_pass)
    {
      field_terms[F] = LedgerTerms{};  // read: dropped
    }
    return ledger;
  };
  BatchPlacing placing = PlaceBatchByEnergy(comm, route, plan, cells, run.placing,
                                            fields.size(), 2, to_um, field_ledger);
  in_pass = false, pass_keys = LedgerKeys{};  // the pass's end: its keys released
  MaxwellServingState state = {walk, parts, tau, &feet, {}, {}, {}};
  state.placing = placing.on ? &placing.booked : nullptr;
  MaxwellServedEnergies mx =
      ServeMaxwellEnergies(mesh, route, plan, run.options, run.settings, state);
  placing.booked = PlacingBooked(), state.placing = nullptr;  // read: released
  // THE READS' MEMORY LAW (M1 MAJOR-1, ruling WM-R57): the bytes the reads hold over the
  // ranks at the pass's end, a field; the per-vertex and per-knot vectors emptied once
  // read. A lower bound (MINOR-4): the vectors' elements, not the records' own shells.
  double read_bytes = mx.read_bytes;
  Mpi::GlobalSum(1, &read_bytes, comm);
  Mpi::Print(comm,
             "Identification v2 Maxwell reads: at least {:.0f} bytes held over the ranks "
             "at the pass's end, {:.0f} a field (no per-vertex or per-knot vector kept)\n",
             read_bytes, read_bytes / static_cast<double>(fields.size()));
  out.scales = std::move(mx.scales);
  out.amax = state.amax;
  std::tie(out.feet_off_metal, out.feet_beyond_thickness) = FeetCounts(state, comm);
  const std::size_t n = fields.size();
  ServedEnergies whole = MaxwellFieldServing(comm, mx.served, n);
  // THE BATCH'S ONE CLASS TABLE: field F's call sets F's record columns on it (the first
  // call forms it whole on the root, CellClassTableOfField, and broadcasts it whole; a
  // later call sets F's columns on the root, SetCellClassTableField, and broadcasts them
  // alone): (owners + runs) x 1 field on every rank; the reference holds F's records until
  // the next.
  CellClassTable batch_table;
  bool batch_table_formed = false;
  const auto table_of = [&](std::size_t F) -> const CellClassTable &
  {
    std::string error;
    try
    {
      const auto f = static_cast<std::int32_t>(F);
      if (root && batch_table_formed)
      {
        SetCellClassTableField(plan, whole, f, batch_table);
      }
      else if (root)
      {
        batch_table =
            CellClassTableOfField(route.handover, route.root->stations, plan, whole, f);
      }
    }
    catch (const std::exception &e)
    {
      error = std::string("the cells' class table: ") + e.what();
    }
    StopOnAnyRank(comm, error);
    batch_table_formed ? BroadcastCellClassRecords(comm, batch_table)
                       : BroadcastCellClassTable(comm, batch_table);
    batch_table_formed = true;
    return batch_table;
  };
  // Per whole field: its table and classes, its ledger, and on the root its totals, the
  // ledgers' identities and the per-entry rows.
  std::vector<owners::CellLedger> ledgers;
  std::vector<std::vector<double>> raw_entry(n);
  for (std::size_t F = 0; F < n; F++)
  {
    const CellClassTable &table = table_of(F);
    std::optional<CellClassifier> classify;
    try  // a defect on one rank told on every rank before the ledger's collectives
    {
      classify.emplace(cells.geometry, cells.grid, table, route.handover, route.owner_row,
                       to_um);
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the cells' classes: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    ledgers.push_back(field_ledger(F, *classify));
    try
    {
      for (const double x : root ? fields[F].raw_entry : std::vector<double>{})
      {
        raw_entry[F].push_back(joule * x);
      }
      if (root)
      {
        const auto raw = RawByType(cells.entries, raw_entry[F]);
        ServedPartResult r;
        r.totals =
            V2TotalsOf(F, ledgers[F], cells.entries, table, plan, whole.records, raw);
        r.check = CheckServingLedgers(ledgers[F], cells.result.ledger, cells.entries, raw);
        r.rows =
            V2RowsOf(F, ledgers[F], cells.entries, whole.records, r.totals, raw_entry[F]);
        r.placing = PlacingSummaryOf(placing, F, route, plan, table, 0, ledgers[F],
                                     cells.entries, whole.records, r.rows);
        Mpi::Print(comm, "{}", PlacingEstimateLine(r.placing, F, r.totals.corrected));
        out.solve.parts.push_back(std::move(r));
      }
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the totals: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
  }
  final_keys = LedgerKeys{};  // every field's ledger formed: the keys released
  try  // THE BOXES' COLUMNS (WR-R31's addition; ruling WM-R27): MaxwellBoxColumns.
  {
    if (root)
    {
      MaxwellBoxColumns(cells.entries, ledgers, whole.records, out.solve);
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the totals: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  // The device cells: the pieces once, the rules once a geometry, the energies a field. The
  // pieces' and the port faces' keys are geometry: formed with field 0's classes.
  DevicePieces pieces;
  std::vector<SampleKey> port_keys;
  {
    const CellClassTable &table0 = table_of(0);
    const CellClassifier classify0(cells.geometry, cells.grid, table0, route.handover,
                                   route.owner_row, to_um);
    try
    {
      pieces = DevicePiecesOf(
          cells.geometry, table0, route.handover, route.owner_row, classify0, to_um,
          root ? nullptr : fields.front().re->ParFESpace()->GetParMesh());
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the device pieces: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    Mpi::Print(comm, "{}\n", DevicePiecesKeptLine(comm, pieces));
    try  // PORT-IN-CELL: a port face's point keyed once (P4's rule at a point)
    {
      for (const Point3 &x : port_points)
      {
        const owners::PointOwner po = owners::OwnerOfPoint(cells.geometry.g, cells.grid, x);
        port_keys.push_back(
            classify0.Key(owners::SampleLabelOf(cells.geometry, po.owner), x));
      }
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the port faces' keys: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
  }
  const std::vector<std::uint8_t> record_served = RecordsServedOf(comm, whole.records);
  // Per field: its table and classes again (one field's on every rank), its device cells
  // and its PORT-IN-CELL count (a field at a time; the rules kept while the geometry is
  // one).
  out.port_in_cell.assign(n, 0.0);
  const MaxwellDeviceCellCounts device = MaxwellDeviceCellEnergies(
      comm, fields,
      [&](std::size_t F)
      {
        const CellClassTable &table = table_of(F);
        std::optional<CellClassifier> classify;
        std::string error;  // told on every rank before the collectives below
        try
        {
          classify.emplace(cells.geometry, cells.grid, table, route.handover,
                           route.owner_row, to_um);
        }
        catch (const std::exception &e)
        {
          error = std::string("the cells' classes: ") + e.what();
        }
        StopOnAnyRank(comm, error);
        out.port_in_cell[F] = PortInCellCounts(
            comm, port_keys.size(), 1, record_served.size(),
            [&](std::size_t p, std::size_t) -> std::int64_t
            {
              const std::int32_t k = classify->Class(port_keys[p], 0);
              return (k >= 0 && record_served.at(static_cast<std::size_t>(k)) != 0) ? k
                                                                                    : -1;
            })[0];
        return DeviceCellsAt(pieces, *classify, table, record_served, 0);
      },
      run.epsilon, joule / (volt * volt), whole.records);
  for (std::size_t F = 0; root && F < n; F++)
  {
    out.solve.parts[F].boundary_wedges = device.boundary_wedges[F];
  }
  double port_count = static_cast<double>(port_points.size());
  Mpi::GlobalSum(1, &port_count, comm);
  out.port_points = port_count;
  // E_cons (E_raw = the field's time-averaged electric energy) and MA's numbers.
  try
  {
    const auto ma = root ? MaRecordsOf(route, run.options, whole, &out.solve.stored_entry)
                         : std::map<std::string, std::optional<MaRecord>>{};
    for (std::size_t F = 0; root && F < n; F++)
    {
      ConsistentTotalOf(F, whole.records, joule * fields[F].raw_total,
                        out.solve.parts[F].totals);
      out.solve.parts[F].ma =
          MaServedOf(F, whole.records, whole, ma, ledgers[F], cells.entries);
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the consistent total and MA's numbers: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  out.solve.records = std::move(whole.records);
  out.solve.walls = mx.walls->Readings(out.solve.records);  // the walls census (E-13)
  out.solve.places_pieces = mx.walls->PlacesPieces(out.solve.records);
  try  // the per-owner file's canonical owner a record (WR-R47 (2); ServeSolvedRun's form)
  {
    out.solve.owner_c = CanonicalOwnersOf(cells.geometry.row, out.solve.records);
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the records' canonical owners: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  // THE PER-RUN ROWS (WM-R23 (A)), after V2TotalsOf has formed the records' thin energies.
  out.run_checks = MaxwellRunChecksOnRoot(
      comm, mx.run_checks, route.handover, root ? &route.root->stations.stations : nullptr,
      plan.stretches, out.solve.records, run.settings.models.t_um);
  // THE PREMISE NUMBERS (M1 MAJOR-2 step 1; information): into each whole record, and per
  // field its served records' largest.
  const std::vector<double> own = MaxwellOwnReadingsOnRoot(state.reads, comm);
  try
  {
    out.premise = root ? MaxwellPremiseOf(own, out.run_checks, out.solve.records, n)
                       : std::vector<MaxwellPremise>{};
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the premise numbers: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  return out;
}

MaxwellDeviceCellCounts
MaxwellDeviceCellEnergies(MPI_Comm comm, std::span<const MaxwellSolvedField> fields,
                          const std::function<DeviceCells(std::size_t)> &cells_of,
                          const cutcell::Permittivity &epsilon, double to_joule,
                          std::vector<ServedRecord> &records)
{
  for (const MaxwellSolvedField &field : fields)
  {
    if (field.re == nullptr || field.im == nullptr)
    {
      throw std::invalid_argument("the device cells' energies: a field without both parts");
    }
  }
  // A GROUP: the fields in a row whose cells are one geometry on one space (the root's
  // whole cells decide); ONE build of the rules, never held, serves its energies (its
  // fields' integrands share one table of reference shapes).
  std::optional<DeviceCells> first;
  std::vector<std::vector<std::int64_t>> group_record;
  std::size_t f0 = 0;
  MaxwellDeviceCellCounts out;
  out.boundary_wedges.assign(fields.size(), 0);
  std::string local_error;
  const auto started = std::chrono::steady_clock::now();
  const auto serve = [&](std::size_t end)  // the group's fields f0 to end - 1
  {
    const auto shapes = MaxwellCellShapes();
    std::vector<cutcell::CellIntegrand> q;
    for (std::size_t F = f0; F < end; F++)
    {
      q.push_back(MaxwellCellIntegrand(*fields[F].re, *fields[F].im, shapes));
    }
    DeviceCellEnergiesStreamed(*fields[f0].re->ParFESpace(), q, epsilon, *first,
                               group_record, to_joule, f0, records);
  };
  for (std::size_t F = 0; F < fields.size(); F++)
  {
    DeviceCells at;
    try
    {
      at = cells_of(F);
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the device cells: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    ShareDeviceCellSlots(comm, at);
    out.boundary_wedges[F] = at.boundary_wedges;
    const mfem::ParFiniteElementSpace &fespace = *fields[F].re->ParFESpace();
    bool same = first.has_value() && SameCellGeometry(*first, at) &&
                &fespace == fields[f0].re->ParFESpace();
    Mpi::Broadcast(1, &same, 0, comm);  // the root's whole cells decide
    if (same)
    {
      group_record.push_back(std::move(at.record));
      continue;
    }
    if (first.has_value())
    {
      serve(F);  // the next field's cells are formed before the group's energies
    }
    group_record.clear();
    group_record.push_back(std::move(at.record));
    first = std::move(at);
    f0 = F, out.rule_builds++;
  }
  if (first.has_value())
  {
    serve(fields.size());
  }
  PrintServingStage(comm,
                    fmt::format("the device cells: {} fields on {} rules", fields.size(),
                                out.rule_builds),
                    started);
  return out;
}

std::vector<double>
PortInCellCounts(MPI_Comm comm, std::size_t points, std::size_t fields, std::size_t records,
                 const std::function<std::int64_t(std::size_t, std::size_t)> &served_at)
{
  double any = static_cast<double>(points);
  Mpi::GlobalSum(1, &any, comm);
  std::vector<double> counts(fields, 0.0);
  if (any == 0.0 || records == 0)
  {
    return counts;
  }
  // A field at a time (M2 MAJOR-1, ruling WM-R58): the rank's served records at its points,
  // gathered on the root and counted there once each; no (fields x records) table.
  for (std::size_t F = 0; F < fields; F++)
  {
    std::vector<double> mine;  // record indices, exact in double (< 2^53)
    std::string local_error;
    try
    {
      for (std::size_t p = 0; p < points; p++)
      {
        const std::int64_t k = served_at(p, F);
        if (k < -1 || k >= static_cast<std::int64_t>(records))
        {
          throw std::logic_error(
              fmt::format("record {} of {} at point {}, field {}", k, records, p, F));
        }
        mine.insert(mine.end(), k >= 0 ? 1 : 0, static_cast<double>(k));
      }
    }
    catch (const std::exception &e)
    {
      local_error = std::string("PORT-IN-CELL: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    std::sort(mine.begin(), mine.end());
    mine.erase(std::unique(mine.begin(), mine.end()), mine.end());
    auto all = Mpi::GatherLarge(mine, 0, comm);
    std::sort(all.begin(), all.end());
    counts[F] = static_cast<double>(std::unique(all.begin(), all.end()) - all.begin());
  }
  Mpi::Broadcast(static_cast<int>(fields), counts.data(), 0, comm);
  return counts;
}

std::string MaxwellL5Beyond(std::span<const ServedPartResult> parts)
{
  for (std::size_t F = 0; F < parts.size(); F++)
  {
    const ServingLedgerCheck &check = parts[F].check;
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      if (check.l5_read[T] && !(check.l5_residual[T] <= kMaxwellL5Bar))
      {
        return fmt::format("IDENTIFICATION v2 STOP in the Maxwell serving: L5 of {} at "
                           "field {} is {:.3e}, beyond its round-off bar {:.0e} (the "
                           "serving's density is not Palace's)",
                           kServedTypeNames[T], F, check.l5_residual[T], kMaxwellL5Bar);
      }
    }
  }
  return {};
}

void MaxwellBoxColumns(std::span<const owners::TargetEntry> entries,
                       std::span<const owners::CellLedger> ledgers,
                       std::span<const ServedRecord> records, ServedSolve &solve)
{
  for (std::size_t b = 0; b < entries.size(); b++)
  {
    if (!entries[b].boxed)
    {
      continue;
    }
    solve.boxed_entries.push_back(entries[b].index);
    auto &column = solve.box_thin.emplace_back(records.size(), 0.0);
    auto &given = solve.box_served.emplace_back(records.size(), 0.0);  // WR-R42
    const auto slot = static_cast<std::int32_t>(entries.size() + b);
    for (std::size_t F = 0; F < ledgers.size(); F++)
    {
      for (const auto &[label, energy] : solve.parts.at(F).rows.rows.at(b).box_served)
      {
        given.at(static_cast<std::size_t>(label)) = energy;  // its served energy to the box
      }
      for (const std::int32_t label : ledgers[F].Labels(slot))
      {
        const auto k = static_cast<std::size_t>(label);
        if (label >= 0 &&
            (k >= records.size() || records[k].record.field.field != static_cast<int>(F)))
        {
          throw std::logic_error(
              fmt::format("a box's label {} is not a record of field {}", label, F));
        }
        if (label >= 0)
        {
          column[k] = ledgers[F].Energy(slot, label, 0);
        }
      }
    }
  }
}

namespace
{

// An index carried as a double (an owner or a field): exact and within [0, bound).
std::int64_t IndexOf(double x, std::int64_t bound, const char *what)
{
  const auto i = static_cast<std::int64_t>(x);
  if (!(x >= 0.0) || static_cast<double>(i) != x || i >= bound)
  {
    throw std::logic_error(
        fmt::format("a premise row's {} {} is not an index below {}", what, x, bound));
  }
  return i;
}

}  // namespace

std::vector<MaxwellPremise> MaxwellPremiseOf(std::span<const double> own,
                                             std::span<const MaxwellRunCheck> runs,
                                             std::span<ServedRecord> records,
                                             std::size_t fields)
{
  if (own.size() % kOwnReadingWidth != 0)
  {
    throw std::logic_error("the 3D reads' premise rows are not whole");
  }
  const auto F_max = static_cast<std::int64_t>(fields);
  // Keyed by (the OwnerList row, field): a row carries its read placement's owner, which
  // is the OwnerList row (Placement::owner), and a record carries it as OwnerRecord::row
  // (OwnerRecord::owner is the hand-over's index: another axis).
  std::map<std::pair<std::int64_t, std::int64_t>, std::array<double, 3>> of_row;
  for (std::size_t i = 0; i < own.size(); i += kOwnReadingWidth)
  {
    const auto row =
        IndexOf(own[i], std::numeric_limits<std::int32_t>::max(), "OwnerList row");
    const std::array<double, 3> x = {own[i + 2], own[i + 3], own[i + 4]};
    if (!of_row.emplace(std::make_pair(row, IndexOf(own[i + 1], F_max, "field")), x).second)
    {
      throw std::logic_error("two 3D reads' premise rows of one OwnerList row and field");
    }
  }
  std::map<std::pair<std::int64_t, std::int64_t>, const MaxwellRunCheck *> of_run;
  for (const auto &x : runs)
  {
    of_run[{x.run, x.field}] = &x;
  }
  std::vector<MaxwellPremise> out(fields);
  for (auto &served : records)
  {
    OwnerRecord &o = served.record;
    const auto F = IndexOf(static_cast<double>(o.field.field), F_max, "record's field");
    auto &p = out[static_cast<std::size_t>(F)];
    const bool kept = o.word.empty() && o.by != ServedBy::kRaw;
    const bool counted = kept && (served.run >= 0 || o.by == ServedBy::kStoredModel);
    o.residual = o.departure = MaxwellRunCheck::kNaN;  // no numbers: NaN, never 0
    bool read = false;
    // A record of an owner not placed at its field is raw: a read of its stored model is
    // another field's (in the same batch only), never its own: NaN, as the field alone.
    if (served.run < 0)
    {
      const auto x = of_row.find({o.row, F});  // the OwnerList row on both sides
      read = o.word != kNotPlacedWord && x != of_row.end() && std::isfinite(x->second[0]) &&
             std::isfinite(x->second[1]);  // an own scale 0: NaN, unread (re-check MINOR-A)
      if (read)
      {
        o.residual = x->second[0], o.departure = x->second[1];
        p.loop_residual = counted ? std::max(p.loop_residual, o.residual) : p.loop_residual;
        p.reading_own = counted ? std::max(p.reading_own, o.departure) : p.reading_own;
        p.imaginary_share =
            counted ? std::max(p.imaginary_share, x->second[2]) : p.imaginary_share;
      }
    }
    else
    {
      const auto x = of_run.find({served.run, F});
      read = x != of_run.end() && std::isfinite(x->second->misclosure_own) &&
             std::isfinite(x->second->reading_own);
      if (read)
      {
        o.residual = x->second->misclosure_own, o.departure = x->second->reading_own;
        p.misclosure_own =
            counted ? std::max(p.misclosure_own, o.residual) : p.misclosure_own;
        p.reading_own = counted ? std::max(p.reading_own, o.departure) : p.reading_own;
      }
    }
    for (std::size_t T = 0; counted && T < kServedTypes; T++)  // WM-R63: information
    {
      p.served[T] += o.served[T];
      p.served_beyond[T] += (read && o.departure > kMaxwellReadingBar) ? o.served[T] : 0.0;
    }
    p.unread += (counted && !read) ? 1.0 : 0.0;
  }
  return out;
}

}  // namespace palace::identv2
