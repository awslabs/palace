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

// THE CLASS TABLE OF WHOLE FIELD F ON THE ROOT (M2 MAJOR-1, ruling WM-R58): field F's
// records read in place as part 0 (no copy of the records; its record indices are the
// batch's). The batch's first call forms the whole table (CellClassTableOfField) and the
// root keeps it; a later call sets that field's record columns on it
// (CellClassTableSetField): the other members read the hand-over, the stations, the plan
// and the batch's runs and covers, the same all through a batch.
CellClassTable FieldClassTable(const ServingRoute &route, const ServingPlan &plan,
                               const ServedEnergies &whole, std::size_t F,
                               std::optional<CellClassTable> &kept)
{
  const ServingPartTimer timer("a field's class table formed (the root's)");
  const auto field = static_cast<std::int32_t>(F);
  if (!kept)
  {
    kept = CellClassTableOfField(route.handover, route.root->stations, plan, whole, field);
  }
  else
  {
    CellClassTableSetField(route.handover, plan, whole, field, *kept);
  }
  return *kept;
}

}  // namespace

MaxwellServedSolve ServeMaxwellSolvedRun(mfem::ParMesh &mesh, const ServingRoute &route,
                                         std::span<const MaxwellSolvedField> fields,
                                         const SolvedRun &run, WalkMesh &walk,
                                         const MaxwellFeet &feet,
                                         std::span<const Point3> port_points,
                                         const ServingPlan *kept_plan)
{
  MPI_Comm comm = mesh.GetComm();
  const bool root = Mpi::Root(comm);
  // THE STAGE LINES OF THE CALLER'S OWN CODE between the stages that print theirs (log
  // only): `stage` tells the seconds since the line before or since the last such stage
  // came back (`own_lines`).
  auto lap = std::chrono::steady_clock::now();
  const auto stage = [&](std::string_view what)
  { PrintServingStageWithParts(comm, what, lap); };
  const auto own_lines = [&lap]() { lap = std::chrono::steady_clock::now(); };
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
  // THE PLAN: the run's kept one where the caller holds it (the root's; PlanServing reads
  // the held route alone: the kept plan is the plan formed again); else formed here.
  ServingPlan own_plan;
  const ServingPlan *plan_at = &own_plan;
  std::string local_error;
  try
  {
    if (root && (route.root == nullptr || route.cells_input == nullptr))
    {
      throw std::logic_error("the held route has no wiring root or no P4 input");
    }
    if (root && kept_plan != nullptr)
    {
      plan_at = kept_plan;
    }
    else if (root)
    {
      own_plan = PlanServing(route);
    }
    out.solve.plan = plan_at->ledger;
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the serving plan: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  const ServingPlan &plan = *plan_at;
  stage("the batch's checks and the serving plan (the root's: the run's kept one, or "
        "formed again where none is kept)");
  // PROTOTYPE ONLY (form V3, placing by energy; rulings CP-R18, CP-R19, CP-R21): with the
  // key on, the cut FIRST and the batch's placing (the key's ledgers, a field at a time
  // with the whole field's density) before any stored model is placed.
  // THE BATCH'S ONE CANDIDATE GRID (PROTOTYPE, class one; ruling CP-R14): a rank's own
  // (ServingSegmentGrid over its samples, the device segments its elements reach:
  // `wanted`, and its port face points); the root's the whole. Every classifier, the
  // device pieces and the port faces' keys read it.
  std::vector<std::uint8_t> wanted;
  std::optional<owners::SegmentGrid> grid;
  const auto form_grid = [&](const SurfaceCells &c)
  {
    std::string error;
    try
    {
      const ServingPartTimer timer("the batch's candidate grid");
      const ServingBytesScope bytes("the batch's candidate grid");
      wanted = root ? std::vector<std::uint8_t>{}
                    : DeviceSegmentsWanted(c.geometry,
                                           (fields.empty() || fields[0].re == nullptr)
                                               ? mesh
                                               : *fields[0].re->ParFESpace()->GetParMesh());
      grid.emplace(ServingSegmentGrid(c, wanted, port_points));
    }
    catch (const std::exception &e)
    {
      error = std::string("the serving's candidate grid: ") + e.what();
    }
    StopOnAnyRank(comm, error);
  };
  std::optional<SurfaceCells> early_cells;
  BatchPlacing placing;
  // A field's terms of the key's pass, kept for its ledger (PROTOTYPE, class one: F1).
  std::vector<LedgerTerms> key_terms(fields.size());
  if (run.settings.placing != kPlacingAll)
  {
    early_cells =
        CutSurfaceCells(comm, mesh, run.entries, run.density_degree, run.nm_per_unit,
                        root ? route.cells_input.get() : nullptr);
    form_grid(*early_cells);
    const SurfaceDensity key_part =
        [&](std::int32_t e, std::size_t f, int be, const Point3 &x)
    { return joule * run.density(e, f, be, x); };
    const SurfaceDensity key_whole = MaxwellFieldDensity(key_part);
    placing = PlaceBatchByEnergy(
        comm, route, plan, *early_cells, run.settings.placing, fields.size(), 2, to_um,
        [&](std::size_t F, const CellClassifier &classify, LedgerKeys &keys)
        {
          const SurfaceDensity density =
              [&](std::int32_t e, std::size_t, int be, const Point3 &x)
          { return key_whole(e, F, be, x); };
          DensityPart field_part;
          if (run.density_part)
          {
            field_part = [&](std::size_t)
            {
              run.density_part(2 * F);
              run.density_part(2 * F + 1);
            };
          }
          auto ledger = ServingCellLedgers(comm, *early_cells, classify, 1, density,
                                           field_part, &keys, &key_terms.at(F));
          return std::move(ledger.at(0));
        },
        &*grid);
    GiveBackFreedMemory(comm);  // the key's table, classes and keyed samples: gone
    own_lines();
  }
  const double tau = run.settings.models.walk.tau;
  MaxwellServingState state = {walk, parts, tau, &feet, {}, {}, {}};
  state.placing = placing.On() ? &placing.booked : nullptr;
  MaxwellServedEnergies mx =
      ServeMaxwellEnergies(mesh, route, plan, run.options, run.settings, state);
  own_lines();
  // THE READS' MEMORY LAW (M1 MAJOR-1, ruling WM-R57): the bytes the reads hold over the
  // ranks at the pass's end, a field; the per-vertex and per-knot vectors emptied once
  // read.
  double read_bytes = mx.read_bytes;
  Mpi::GlobalSum(1, &read_bytes, comm);
  Mpi::Print(comm,
             "Identification v2 Maxwell reads: {:.0f} bytes held over the ranks at the "
             "pass's end, {:.0f} a field (no per-vertex or per-knot vector kept)\n",
             read_bytes, read_bytes / static_cast<double>(fields.size()));
  out.scales = std::move(mx.scales);
  out.amax = state.amax;
  std::tie(out.feet_off_metal, out.feet_beyond_thickness) = FeetCounts(state, comm);
  const std::size_t n = fields.size();
  ServedEnergies whole = MaxwellFieldServing(comm, mx.served, n);
  stage("the reads' bytes, the feet's counts and the batch's whole records");
  const SurfaceCells cells =
      early_cells
          ? std::move(*early_cells)  // V3: the cut made before the stored models
          : CutSurfaceCells(comm, mesh, run.entries, run.density_degree, run.nm_per_unit,
                            root ? route.cells_input.get() : nullptr);
  early_cells.reset();
  if (!grid)
  {
    form_grid(cells);
  }
  own_lines();
  // THE CLASS TABLE A FIELD AT A TIME (M2 MAJOR-1, ruling WM-R58): one whole field's
  // records read in place as part 0 (FieldClassTable; their indices the batch's), on the
  // root, broadcast where that field is classed: (owners + runs) x 1 field on every rank.
  std::optional<CellClassTable> kept_table;  // the root's, for the batch
  // `same_members`: whether the table's members that read no record are those of the
  // batch's first table (the root kept it and set this field's record columns on it), told
  // on every rank: the ledgers' keys of the field before then stand.
  const auto table_of = [&](std::size_t F, bool *same_members = nullptr)
  {
    CellClassTable t;
    std::string error;
    int same = 0;
    try
    {
      same = (root && kept_table.has_value()) ? 1 : 0;
      t = root ? FieldClassTable(route, plan, whole, F, kept_table) : CellClassTable{};
    }
    catch (const std::exception &e)
    {
      error = std::string("the cells' class table: ") + e.what();
    }
    StopOnAnyRank(comm, error);
    BroadcastCellClassTable(comm, t, false);  // the runs' words stay on the root (G4a)
    Mpi::Broadcast(1, &same, 0, comm);
    if (same_members)
    {
      *same_members = same != 0;
    }
    return t;
  };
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
  // Per whole field: its table and classes, its ledger, and on the root its totals, the
  // ledgers' identities and the per-entry rows.
  const SurfaceDensity whole_density = MaxwellFieldDensity(part);
  std::vector<owners::CellLedger> ledgers;
  std::vector<std::vector<double>> raw_entry(n);
  LedgerKeys ledger_keys;  // the samples keyed once while the table's key columns stand
  for (std::size_t F = 0; F < n; F++)
  {
    // What the stages before and the field before freed (its table and classes) goes
    // back to the system (PROTOTYPE, class one: G2).
    GiveBackFreedMemory(comm);
    auto part_started = std::chrono::steady_clock::now();
    const auto since = [](std::chrono::steady_clock::time_point t)
    { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
    bool same_members = false;
    double heap = ServingHeapBytes()[0];  // log only: a list's bytes by the heap's count
    const auto bytes = [&heap](std::string_view name)
    {
      const double now = ServingHeapBytes()[0];
      ServingPartAdd(name, now - heap);
      heap = now;
    };
    const CellClassTable table = table_of(F, &same_members);
    bytes("a field's class table bytes (count)");
    if (!same_members)
    {
      ledger_keys = LedgerKeys{};  // other key columns: the samples are keyed again
    }
    ServingPartAdd("a field's class table (the root's, sent)", since(part_started));
    part_started = std::chrono::steady_clock::now();
    heap = ServingHeapBytes()[0];
    const CellClassifier classify(cells.geometry, table, route.handover, route.owner_row,
                                  to_um, &*grid);
    ServingPartAdd("a field's classifier", since(part_started));
    bytes("a field's classifier bytes (count)");
    const SurfaceDensity density = [&](std::int32_t e, std::size_t, int be, const Point3 &x)
    { return whole_density(e, F, be, x); };
    DensityPart field_part;
    if (whole_part)
    {
      field_part = [&](std::size_t) { whole_part(F); };
    }
    stage(fmt::format("field {}'s class table and classes", F));
    heap = ServingHeapBytes()[0];
    // The key's pass formed this field's terms (on every rank or on none): read, not
    // formed again (F1); they are dropped once read.
    auto one_ledger =
        ServingCellLedgers(comm, cells, classify, 1, density, field_part, &ledger_keys,
                           key_terms[F].formed.empty() ? nullptr : &key_terms[F]);
    key_terms[F] = LedgerTerms{};
    own_lines();
    ledgers.push_back(std::move(one_ledger.at(0)));
    bytes("a field's ledger and the kept keys bytes (count)");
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
        {
          const ServingPartTimer timer("a field's totals (the root's)");
          r.totals =
              V2TotalsOf(F, ledgers[F], cells.entries, table, plan, whole.records, raw);
        }
        {
          const ServingPartTimer timer("a field's ledger identities (the root's)");
          r.check =
              CheckServingLedgers(ledgers[F], cells.result.ledger, cells.entries, raw);
        }
        {
          const ServingPartTimer timer("a field's rows (the root's)");
          r.rows =
              V2RowsOf(F, ledgers[F], cells.entries, whole.records, r.totals, raw_entry[F]);
        }
        if (placing.mode != kPlacingAll)  // PROTOTYPE ONLY (form V3): what the run says
        {
          r.placing =
              PlacingSummaryOf(placing, F, route, plan, table, 0, whole.records,
                               RecordGains(F, ledgers[F], cells.entries, whole.records));
          Mpi::Print(comm, "{}", PlacingLine(*r.placing, F, r.totals.corrected));
        }
        out.solve.parts.push_back(std::move(r));
      }
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the totals: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    stage(fmt::format("field {}'s totals, identities and rows (the root's)", F));
  }
  ledger_keys = LedgerKeys{};  // not held beyond the ledgers
  GiveBackFreedMemory(comm);   // the last field's table and classes; the keys (G2)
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
  stage("the boxes' columns (the root's)");
  // The device cells: the pieces once, the rules once a geometry, the energies a field. The
  // pieces' and the port faces' keys are geometry: formed with field 0's classes.
  DevicePieces pieces;
  std::vector<SampleKey> port_keys;
  {
    auto part_started = std::chrono::steady_clock::now();
    const auto part = [&part_started](std::string_view name)
    {
      const auto now = std::chrono::steady_clock::now();
      ServingPartAdd(name, std::chrono::duration<double>(now - part_started).count());
      part_started = now;
    };
    double heap = ServingHeapBytes()[0];  // log only: a list's bytes by the heap's count
    const auto bytes = [&heap](std::string_view name)
    {
      const double now = ServingHeapBytes()[0];
      ServingPartAdd(name, now - heap);
      heap = now;
    };
    const CellClassTable table0 = table_of(0);
    part("a field's class table (the root's, sent)");
    bytes("a field's class table bytes (count)");
    const CellClassifier classify0(cells.geometry, table0, route.handover, route.owner_row,
                                   to_um, &*grid);
    part("a field's classifier");
    bytes("a field's classifier bytes (count)");
    try
    {
      // A rank's own pieces (PROTOTYPE, class one): the segments its elements can reach
      // (`wanted`, formed with the batch's grid); the root's list is the whole (the counts
      // and the slots of the run are its).
      pieces = DevicePiecesOf(cells.geometry, table0, route.handover, route.owner_row,
                              classify0, to_um, wanted, &*grid);
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the device pieces: ") + e.what();
    }
    part("the device pieces");
    bytes("the device pieces bytes (count)");
    StopOnAnyRank(comm, local_error);
    stage("field 0's classes again and the device pieces");
    part_started = std::chrono::steady_clock::now();
    try  // PORT-IN-CELL: a port face's point keyed once (P4's rule at a point)
    {
      for (const Point3 &x : port_points)
      {
        const owners::PointOwner po = owners::OwnerOfPoint(cells.geometry.g, *grid, x);
        port_keys.push_back(
            classify0.Key(owners::SampleLabelOf(cells.geometry, po.owner), x));
      }
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the port faces' keys: ") + e.what();
    }
    part("the port faces' keys");
    StopOnAnyRank(comm, local_error);
  }
  GiveBackFreedMemory(comm);  // field 0's table and classes; the pieces' own lists (G2)
  const std::vector<std::uint8_t> record_served = RecordsServedOf(comm, whole.records);
  stage("the port faces' keys and the records served");
  // Per field: its table and classes again (one field's on every rank), its device cells
  // and its PORT-IN-CELL count (a field at a time; the rules kept while the geometry is
  // one).
  out.port_in_cell.assign(n, 0.0);
  const MaxwellDeviceCellCounts device = MaxwellDeviceCellEnergies(
      comm, fields,
      [&](std::size_t F)
      {
        const auto since = [](std::chrono::steady_clock::time_point t)
        {
          return std::chrono::duration<double>(std::chrono::steady_clock::now() - t)
              .count();
        };
        auto part_started = std::chrono::steady_clock::now();
        double heap = ServingHeapBytes()[0];  // log only: the lists' bytes
        const CellClassTable table = table_of(F);
        ServingPartAdd("a field's class table (the root's, sent)", since(part_started));
        ServingPartAdd("a field's class table bytes (count)", ServingHeapBytes()[0] - heap);
        part_started = std::chrono::steady_clock::now();
        std::optional<CellClassifier> classify;
        std::string error;  // told on every rank before the collectives below
        try
        {
          classify.emplace(cells.geometry, table, route.handover, route.owner_row, to_um,
                           &*grid);
        }
        catch (const std::exception &e)
        {
          error = std::string("the cells' classes: ") + e.what();
        }
        StopOnAnyRank(comm, error);
        ServingPartAdd("a field's classifier", since(part_started));
        const ServingPartTimer timer("a field's PORT-IN-CELL and device cells");
        out.port_in_cell[F] = PortInCellCounts(
            comm, port_keys.size(), 1, record_served.size(),
            [&](std::size_t p, std::size_t) -> std::int64_t
            {
              const std::int32_t k = classify->Class(port_keys[p], 0);
              return (k >= 0 && record_served.at(static_cast<std::size_t>(k)) != 0) ? k
                                                                                    : -1;
            })[0];
        heap = ServingHeapBytes()[0];
        DeviceCells at;
        try
        {
          at = DeviceCellsAt(pieces, *classify, table, record_served, 0);
        }
        catch (const std::exception &e)
        {
          error = std::string("the device cells: ") + e.what();
        }
        StopOnAnyRank(comm, error);
        ShareWholeDeviceCells(comm, at, mesh.SpaceDimension());
        ServingPartAdd(fmt::format("part {}'s device cells bytes (count)", F),
                       ServingHeapBytes()[0] - heap);
        return at;
      },
      run.epsilon, joule / (volt * volt), whole.records);
  own_lines();
  for (std::size_t F = 0; root && F < n; F++)
  {
    out.solve.parts[F].boundary_wedges = device.boundary_wedges[F];
  }
  double port_count = static_cast<double>(port_points.size());
  Mpi::GlobalSum(1, &port_count, comm);
  out.port_points = port_count;
  stage("the boundary wedges and the port faces' count");
  // E_cons (E_raw = the field's time-averaged electric energy) and MA's numbers.
  const auto &ma = ServedMaRecords(comm, route, run.options, whole);
  own_lines();
  try
  {
    for (std::size_t F = 0; root && F < n; F++)
    {
      {
        const ServingPartTimer timer("the consistent totals (the root's)");
        ConsistentTotalOf(F, whole.records, joule * fields[F].raw_total,
                          out.solve.parts[F].totals);
      }
      const ServingPartTimer timer("MA's numbers (the root's)");
      out.solve.parts[F].ma =
          MaServedOf(F, whole.records, whole, ma, ledgers[F], cells.entries);
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the consistent total and MA's numbers: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  stage("the consistent totals and MA's numbers (the root's)");
  out.solve.records = std::move(whole.records);
  // THE PER-RUN ROWS (WM-R23 (A)), after V2TotalsOf has formed the records' thin energies.
  out.run_checks = MaxwellRunChecksOnRoot(
      comm, mx.run_checks, route.handover, root ? &route.root->stations.stations : nullptr,
      plan.stretches, out.solve.records, run.settings.models.t_um);
  stage("the per-run rows (the ranks' checks gathered, the rows on the root)");
  // THE PREMISE NUMBERS (M1 MAJOR-2 step 1; information): into each whole record, and per
  // field its served records' largest.
  const std::vector<double> own = MaxwellOwnReadingsOnRoot(
      state.reads, comm,
      state.placing ? std::span<const std::uint8_t>(state.placing->block)
                    : std::span<const std::uint8_t>());
  stage("the stored models' own readings gathered");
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
  stage("the premise numbers (the root's)");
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
  // THE RULES ARE NEVER HELD (a memory law; no value depends on it): the fields whose
  // cells are one geometry on one space (SameCellGeometry, agreed over the ranks) form a
  // GROUP served by one build, each element's rules read by every field's sums and
  // dropped (DeviceCellEnergiesStreamed). The next field's cells are formed before the
  // group's energies: two fields' cells alive at most, no rules beside them.
  MaxwellDeviceCellCounts out;
  out.boundary_wedges.assign(fields.size(), 0);
  const auto started = std::chrono::steady_clock::now();
  const auto cells_at = [&](std::size_t F)
  {
    DeviceCells at;
    std::string local_error;
    try
    {
      at = cells_of(F);
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the device cells: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    // The field's table and classes are gone: their pages go back before the build.
    GiveBackFreedMemory(comm);
    out.boundary_wedges[F] = at.boundary_wedges;
    return at;
  };
  std::optional<DeviceCells> ahead;  // the next group's first cells, formed looking ahead
  for (std::size_t F = 0; F < fields.size();)
  {
    const DeviceCells first = ahead ? std::move(*ahead) : cells_at(F);
    ahead.reset();
    const mfem::ParFiniteElementSpace &fespace = *fields[F].re->ParFESpace();
    std::vector<std::vector<std::int64_t>> record = {first.record};
    std::size_t last = F + 1;
    for (; last < fields.size(); last++)
    {
      DeviceCells at = cells_at(last);
      bool same = SameCellGeometry(first, at) && &fespace == fields[last].re->ParFESpace();
      Mpi::GlobalAnd(1, &same, comm);
      if (!same)
      {
        ahead = std::move(at);
        break;
      }
      record.push_back(
          std::move(at.record));  // the field's own slot records; the rest goes
    }
    std::vector<cutcell::CellIntegrand> q;
    std::vector<cutcell::GivenIntegrand> given;  // the same integrands, for helping ranks
    for (std::size_t i = F; i < last; i++)
    {
      q.push_back(MaxwellCellIntegrand(*fields[i].re, *fields[i].im));
      given.push_back(MaxwellGivenIntegrand(*fields[i].re, *fields[i].im));
    }
    DeviceCellEnergiesStreamed(fespace, q, epsilon, first, record, to_joule, F, records,
                               false, given);
    out.rule_builds++;
    F = last;
  }
  GiveBackFreedMemory(comm);  // the last field's energies (G2)
  const std::string parts = ServingPartsWords(comm);
  PrintServingStage(
      comm,
      fmt::format("the device cells: {} fields on {} rules; its other parts: {}",
                  fields.size(), out.rule_builds, parts),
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
    const auto slot = static_cast<std::int32_t>(entries.size() + b);
    for (std::size_t F = 0; F < ledgers.size(); F++)
    {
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
  std::map<std::pair<std::int64_t, std::int64_t>, std::array<double, 3>> of_owner;
  for (std::size_t i = 0; i < own.size(); i += kOwnReadingWidth)
  {
    const auto o = IndexOf(own[i], std::numeric_limits<std::int32_t>::max(), "owner");
    of_owner[{o, IndexOf(own[i + 1], F_max, "field")}] = {own[i + 2], own[i + 3],
                                                          own[i + 4]};
  }
  std::map<std::pair<std::int64_t, std::int64_t>, const MaxwellRunCheck *> of_run;
  for (const auto &x : runs)
  {
    of_run[{x.run, x.field}] = &x;
  }
  std::vector<MaxwellPremise> out(fields);
  const auto count = [](MaxwellPremise &p, const OwnerRecord &o)  // WM-R63: information
  {
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      p.served[T] += o.served[T];
      p.served_beyond[T] += (o.departure > kMaxwellReadingBar) ? o.served[T] : 0.0;
    }
  };
  for (auto &served : records)
  {
    OwnerRecord &o = served.record;
    const auto F = IndexOf(static_cast<double>(o.field.field), F_max, "record's field");
    auto &p = out[static_cast<std::size_t>(F)];
    const bool kept = o.word.empty() && o.by != ServedBy::kRaw;
    if (served.run < 0)
    {
      const auto x = of_owner.find({o.owner, F});
      if (x != of_owner.end())
      {
        o.residual = x->second[0], o.departure = x->second[1];
        const bool three_d = kept && o.by == ServedBy::kStoredModel;
        p.loop_residual = three_d ? std::max(p.loop_residual, o.residual) : p.loop_residual;
        p.reading_own = three_d ? std::max(p.reading_own, o.departure) : p.reading_own;
        p.imaginary_share =
            three_d ? std::max(p.imaginary_share, x->second[2]) : p.imaginary_share;
        if (three_d)
        {
          count(p, o);
        }
      }
      continue;
    }
    const auto x = of_run.find({served.run, F});
    if (x != of_run.end() && std::isfinite(x->second->misclosure_own) &&
        std::isfinite(x->second->reading_own))
    {
      o.residual = x->second->misclosure_own, o.departure = x->second->reading_own;
      p.misclosure_own = kept ? std::max(p.misclosure_own, o.residual) : p.misclosure_own;
      p.reading_own = kept ? std::max(p.reading_own, o.departure) : p.reading_own;
      if (kept)
      {
        count(p, o);
      }
    }
  }
  return out;
}

}  // namespace palace::identv2
