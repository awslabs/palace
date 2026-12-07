// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwellsolve.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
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

// THE MA RECORDS OF THE SERVED BUILDS (the root's; W6a's reading in ServeSolvedRun): each
// served record's build's entry read once, JSON only (MaRecordOf), by build name.
std::map<std::string, std::optional<MaRecord>> MaRecordsOf(const ServingRoute &route,
                                                           const StoreReadOptions &options,
                                                           const ServedEnergies &served)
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
                                         const MaxwellFeet &feet)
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
  const double tau = run.settings.models.walk.tau;
  MaxwellServingState state = {walk, parts, tau, &feet, {}, {}, {}};
  MaxwellServedEnergies mx =
      ServeMaxwellEnergies(mesh, route, plan, run.options, run.settings, state);
  out.scales = std::move(mx.scales);
  out.amax = state.amax;
  std::tie(out.feet_off_metal, out.feet_beyond_thickness) = FeetCounts(state, comm);
  const std::size_t n = fields.size();
  ServedEnergies whole = MaxwellFieldServing(comm, mx.served, n);
  const SurfaceCells cells =
      CutSurfaceCells(comm, mesh, run.entries, run.density_degree, run.nm_per_unit,
                      root ? route.cells_input.get() : nullptr);
  CellClassTable table;
  try
  {
    table = root ? CellClassTableOf(route.handover, route.root->stations, plan, whole, n)
                 : CellClassTable{};
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the cells' class table: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  BroadcastCellClassTable(comm, table);
  const CellClassifier classify(cells.geometry, table, route.handover, route.owner_row,
                                to_um);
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
  const std::vector<owners::CellLedger> ledgers =
      ServingCellLedgers(comm, cells, classify, n, MaxwellFieldDensity(part), whole_part);
  // Per whole field on the root: the totals, the ledgers' identities, the per-entry rows.
  std::vector<std::vector<double>> raw_entry(n);
  try
  {
    for (std::size_t F = 0; root && F < n; F++)
    {
      for (const double x : fields[F].raw_entry)
      {
        raw_entry[F].push_back(joule * x);
      }
      const auto raw = RawByType(cells.entries, raw_entry[F]);
      ServedPartResult r;
      r.totals = V2TotalsOf(F, ledgers[F], cells.entries, table, plan, whole.records, raw);
      r.check = CheckServingLedgers(ledgers[F], cells.result.ledger, cells.entries, raw);
      r.rows =
          V2RowsOf(F, ledgers[F], cells.entries, whole.records, r.totals, raw_entry[F]);
      out.solve.parts.push_back(std::move(r));
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the totals: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  // The device cells: the pieces once, per whole field their energies on the Nedelec space.
  DevicePieces pieces;
  try
  {
    pieces = DevicePiecesOf(cells.geometry, table, route.handover, route.owner_row,
                            classify, to_um);
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the device pieces: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  const std::vector<std::uint8_t> record_served = RecordsServedOf(comm, whole.records);
  for (std::size_t F = 0; F < n; F++)
  {
    DeviceCells at;
    try
    {
      at = DeviceCellsAt(pieces, classify, table, record_served, F);
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the device cells: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    DeviceCellEnergies(*fields[F].re->ParFESpace(),
                       MaxwellCellIntegrand(*fields[F].re, *fields[F].im), run.epsilon, at,
                       joule / (volt * volt), F, whole.records);
    if (root)
    {
      out.solve.parts[F].boundary_wedges = at.boundary_wedges;
    }
  }
  // E_cons (E_raw = the field's time-averaged electric energy) and MA's numbers.
  try
  {
    const auto ma = root ? MaRecordsOf(route, run.options, whole)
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
  return out;
}

}  // namespace palace::identv2
