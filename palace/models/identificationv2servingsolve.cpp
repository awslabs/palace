// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2servingsolve.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingdevice.hpp"
#include "models/identificationv2servingplacingpass.hpp"
#include "models/identificationv2wallscensus.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

constexpr std::size_t kMa = 2;  // MA in kServedTypeNames' order of record

double Positive(double x, const char *what)
{
  if (!(x > 0.0) || !std::isfinite(x))
  {
    throw std::invalid_argument(fmt::format("the serving after the solve: {} {} is not a "
                                            "positive finite number",
                                            what, x));
  }
  return x;
}

// A field's largest potential magnitude over the mesh (the group spread's bar).
double LargestPotential(const mfem::ParGridFunction &phi, MPI_Comm comm)
{
  double largest = 0.0;
  for (int i = 0; i < phi.Size(); i++)
  {
    largest = std::max(largest, std::abs(phi(i)));
  }
  Mpi::GlobalMax(1, &largest, comm);
  return largest;
}

}  // namespace

std::optional<MaRecord> MaRecordOf(const nlohmann::json &entry)
{
  const auto c = entry.find("convergence");
  if (c == entry.end() || c->is_null())
  {
    return std::nullopt;
  }
  MaRecord m;
  try
  {
    const nlohmann::json &ma = c->at("types").at("MA");
    m = {ma.at("b_conv").get<double>(), ma.at("r").get<double>(),
         c->at("r_bar").get<double>()};
  }
  catch (const nlohmann::json::exception &e)
  {
    throw std::runtime_error(std::string("an MA convergence record without b_conv, r or "
                                         "r_bar: ") +
                             e.what());
  }
  if (!std::isfinite(m.b_conv) || !std::isfinite(m.r) || !std::isfinite(m.r_bar))
  {
    throw std::runtime_error("an MA convergence record whose numbers are not finite");
  }
  return m;
}

const std::string &ServedBuildOf(const ServedRecord &record, const ServedEnergies &served)
{
  if (record.run >= 0)
  {
    const auto it =
        std::lower_bound(served.runs.begin(), served.runs.end(), record.run,
                         [](const ServedRun &r, std::int64_t run) { return r.run < run; });
    if (it != served.runs.end() && it->run == record.run)
    {
      return it->build;
    }
  }
  else
  {
    const std::int64_t owner = record.record.owner;
    const auto it = std::lower_bound(served.covers.begin(), served.covers.end(), owner,
                                     [](const ServedCover &c, std::int64_t o)
                                     { return c.placement.owner < o; });
    if (it != served.covers.end() && it->placement.owner == owner &&
        it->placement.taken >= 0 &&
        static_cast<std::size_t>(it->placement.taken) < it->placement.candidates.size())
    {
      return it->placement.candidates[static_cast<std::size_t>(it->placement.taken)]
          .placement.build;
    }
  }
  throw std::logic_error(fmt::format("a served record (owner {}, run {}) has no build",
                                     record.record.owner, record.run));
}

std::vector<StoredEntryName> StoredEntriesOf(std::span<const ServedRecord> records,
                                             const ServedEnergies &served,
                                             const StoreIndex &index)
{
  std::map<std::string, const StoreIndexRow *> row_of;  // by build name
  for (const StoreIndexRow &r : index.rows)
  {
    row_of.emplace(r.name, &r);
  }
  std::vector<StoredEntryName> out(records.size());
  for (std::size_t k = 0; k < records.size(); k++)
  {
    if (!RecordServed(records[k].record))
    {
      continue;
    }
    out[k].build = ServedBuildOf(records[k], served);
    const auto it = row_of.find(out[k].build);
    if (it == row_of.end())
    {
      throw std::logic_error("a served build is not in the store's index: " + out[k].build);
    }
    out[k].list = (it->second->family == "SECTION") ? "Sections" : "Entries3D";
    out[k].key = it->second->key;
  }
  return out;
}

std::vector<StoredEntryName> StoredEntriesOf(std::span<const ServedRecord> records,
                                             const ServedEnergies &served,
                                             const ServedBuildRecords &held)
{
  std::vector<StoredEntryName> out(records.size());
  for (std::size_t k = 0; k < records.size(); k++)
  {
    if (RecordServed(records[k].record))
    {
      const std::string &build = ServedBuildOf(records[k], served);
      const auto it = held.entry.find(build);
      if (it == held.entry.end())
      {
        throw std::logic_error("a served build's records are not held: " + build);
      }
      out[k] = it->second;
    }
  }
  return out;
}

void ReadServedBuildRecords(MPI_Comm comm, const ServingRoute &route,
                            const StoreReadOptions &options, const ServedEnergies &served,
                            ServedBuildRecords &held)
{
  const auto started = std::chrono::steady_clock::now();
  const bool root = Mpi::Root(comm);
  const auto P = static_cast<std::size_t>(Mpi::Size(comm));
  const auto rank = static_cast<std::size_t>(Mpi::Rank(comm));
  const std::string site = "the consistent total and MA's numbers: ";
  std::vector<std::string> names;  // the served builds not yet held, in the order met
  std::size_t answered = 0;        // of them, the 3D builds answered on the root (G2)
  std::string local_error, bytes;
  try
  {
    if (!held.store.empty() && held.store != route.store)
    {
      throw std::logic_error("the served builds' records are held for the store " +
                             held.store.string() + ", not for " + route.store.string());
    }
    held.store = route.store;
  }
  catch (const std::exception &e)
  {
    local_error = site + e.what();
  }
  StopOnAnyRank(comm, local_error);
  try
  {
    std::set<std::string> seen;
    for (std::size_t k = 0; root && k < served.records.size(); k++)
    {
      const ServedRecord &record = served.records[k];
      const std::string &name =
          RecordServed(record.record) ? ServedBuildOf(record, served) : std::string();
      if (name.empty() || held.ma.count(name) > 0 || !seen.insert(name).second)
      {
        continue;
      }
      // A 3D BUILD from its checked entry, on the root (ruling CCP-R87, G2): what the store
      // read checked before the solve, from which the stage served it: no file read now.
      const auto c = route.checked.find(name);
      if (c != route.checked.end() && c->second.convergence)
      {
        held.ma.emplace(
            name, MaRecordOf(nlohmann::json{{"convergence", *c->second.convergence}}));
        held.entry[name] = {"Entries3D", c->second.key, name};
        answered++;
        continue;
      }
      names.push_back(name), bytes += name, bytes += '\n';
    }
  }
  catch (const std::exception &e)
  {
    local_error = site + e.what();
  }
  StopOnAnyRank(comm, local_error);
  auto n = static_cast<std::int64_t>(bytes.size());
  Mpi::Broadcast(1, &n, 0, comm);
  bytes.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, bytes.data(), 0, comm);
  for (std::size_t at = 0; !root && at < bytes.size(); at = bytes.find('\n', at) + 1)
  {
    names.push_back(bytes.substr(at, bytes.find('\n', at) - at));
  }
  // The index on the root alone (read when a build is new); a rank's rows of its builds.
  StoreReadOptions json = options;
  json.json_only = true;
  StoreIndex index, rows;
  try
  {
    index = (root && !names.empty()) ? ReadStoreIndex(route.store, json) : StoreIndex();
  }
  catch (const std::exception &e)
  {
    local_error = site + e.what();
  }
  StopOnAnyRank(comm, local_error);
  std::vector<std::string> dealt;  // the i-th new build to rank i mod P
  for (std::size_t i = rank; i < names.size(); i += P)
  {
    dealt.push_back(names[i]);
  }
  std::map<std::string, EntryFiles> files;  // the kept bytes of builds served from them
  try
  {
    rows = names.empty() ? StoreIndex()
                         : IndexRowsOfNames(index, route.checked, dealt, comm, &files,
                                            CheckedFilesSent::kServed);
  }
  catch (const std::exception &e)
  {
    local_error = site + e.what();
  }
  StopOnAnyRank(comm, local_error);
  std::vector<double>
      mine;  // per dealt build: its index in names, a record?, b_conv, r, r_bar
  try
  {
    std::map<std::string, const StoreIndexRow *> row_of;  // a name's first row
    for (const StoreIndexRow &row : rows.rows)
    {
      row_of.emplace(row.name, &row);
    }
    for (std::size_t i = rank; i < names.size(); i += P)
    {
      const auto row = row_of.find(names[i]);
      if (rows.refusal || row == row_of.end())
      {
        throw std::logic_error("a served build is not in the store's index: " + names[i]);
      }
      const auto kept = files.find(names[i]);  // described from the bytes it served from
      const StoredBuild build =
          ReadStoredBuild(route.store, rows, *row->second, false, json,
                          (kept != files.end()) ? &kept->second : nullptr);
      if (build.refusal)
      {
        throw std::logic_error("a served build's entry is refused at its second read: " +
                               names[i]);
      }
      const std::optional<MaRecord> m = MaRecordOf(build.entry);
      mine.insert(mine.end(), {static_cast<double>(i), m ? 1.0 : 0.0, m ? m->b_conv : 0.0,
                               m ? m->r : 0.0, m ? m->r_bar : 0.0});
    }
  }
  catch (const std::exception &e)
  {
    local_error = site + e.what();
  }
  StopOnAnyRank(comm, local_error);
  const std::vector<double> all = Mpi::GatherLarge(mine, 0, comm);
  try  // the root keeps each answer by its build's name with its index row's list and key
  {
    std::map<std::string, const StoreIndexRow *> row_of;
    for (const StoreIndexRow &r : index.rows)
    {
      row_of.emplace(r.name, &r);
    }
    std::size_t read = 0;
    for (std::size_t k = 0; root && k + 4 < all.size(); k += 5, read++)
    {
      if (!(all[k] >= 0.0) || !(all[k] < static_cast<double>(names.size())))
      {
        throw std::logic_error("an MA record's answer names no build of the list");
      }
      const std::string &name = names[static_cast<std::size_t>(all[k])];
      held.ma.emplace(name, (all[k + 1] != 0.0) ? std::optional<MaRecord>(MaRecord{
                                                      all[k + 2], all[k + 3], all[k + 4]})
                                                : std::nullopt);
      const StoreIndexRow &row = *row_of.at(name);
      held.entry[name] = {(row.family == "SECTION") ? "Sections" : "Entries3D", row.key,
                          name};
    }
    const auto unanswered =
        std::count_if(names.begin(), names.end(),
                      [&](const std::string &s) { return held.ma.count(s) == 0; });
    if (root && (read != names.size() || unanswered > 0))
    {
      throw std::logic_error(fmt::format("{} answers for {} served builds, {} unanswered",
                                         read, names.size(), unanswered));
    }
  }
  catch (const std::exception &e)
  {
    local_error = site + e.what();
  }
  StopOnAnyRank(comm, local_error);
  PrintServingStage(comm,
                    fmt::format("the served builds' records (MA's and the stored entries'; "
                                "{} read over the ranks, {} from the store read's checked "
                                "entries, {} held for the run)",
                                names.size(), answered, held.ma.size()),
                    started);
}

MaServed MaServedOf(std::size_t f, std::span<const ServedRecord> records,
                    const ServedEnergies &served,
                    const std::map<std::string, std::optional<MaRecord>> &ma,
                    const owners::CellLedger &ledger,
                    std::span<const owners::TargetEntry> entries)
{
  MaServed out;
  out.beyond_entry.assign(entries.size(), 0.0);
  std::vector<double> beyond, ungraded, graded, weighted;
  std::vector<std::vector<double>> beyond_entry(entries.size());
  for (std::size_t k = 0; k < records.size(); k++)
  {
    const OwnerRecord &o = records[k].record;
    if (o.field.field != static_cast<std::int32_t>(f) || !RecordServed(o))
    {
      continue;
    }
    const auto it = ma.find(ServedBuildOf(records[k], served));
    if (it == ma.end())
    {
      throw std::logic_error(fmt::format("a served record's build has no MA reading"));
    }
    const double theta = o.thin[kMa];
    if (!it->second)
    {
      ungraded.push_back(theta);
      continue;
    }
    graded.push_back(theta), weighted.push_back(theta * it->second->b_conv);
    out.largest_b_conv = std::max(out.largest_b_conv, it->second->b_conv);
    if (it->second->Within())
    {
      continue;
    }
    beyond.push_back(theta);
    for (std::size_t e = 0; e < entries.size(); e++)
    {
      if (ServedTypeOf(entries[e].type) == kMa)  // a boxed entry's inside its box (WR-R31)
      {
        const auto slot =
            static_cast<std::int32_t>(entries[e].boxed ? entries.size() + e : e);
        beyond_entry[e].push_back(ledger.Energy(slot, static_cast<std::int32_t>(k), 0));
      }
    }
  }
  out.beyond = owners::ExactSum(beyond), out.ungraded = owners::ExactSum(ungraded);
  out.graded = owners::ExactSum(graded);
  const double sum_weighted = owners::ExactSum(weighted);
  out.mean_b_conv = (out.graded != 0.0) ? sum_weighted / out.graded : 0.0;
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    out.beyond_entry[e] = owners::ExactSum(beyond_entry[e]);
  }
  return out;
}

void AddSectionContactCounts(std::span<const ServedRun> runs, std::size_t f,
                             ContactCounts &counts)
{
  for (const ServedRun &run : runs)
  {
    const double d = (f < run.contact.size()) ? run.contact[f]
                                              : std::numeric_limits<double>::quiet_NaN();
    const bool refused = d > kRoundOffBar;  // WR-R83; NaN: not read, never refused
    counts.sections += refused ? 1.0 : 0.0;
    counts.sections_sliver += (run.sliver && !refused) ? 1.0 : 0.0;
    counts.unread_section_runs += run.unread_runs;  // WR-R54
    counts.unread_section_places += run.unread_places;
    counts.blind_section_groups += run.blind_groups;
    if (refused && !(counts.smallest_refused <= d))
    {
      counts.smallest_refused = d;
    }
    if (!refused && std::isfinite(d) && !(counts.largest_passing >= d))
    {
      counts.largest_passing = d;
    }
    // The spread check's margin (WR-R83): its largest passing and smallest refused.
    const double g =
        (f < run.spread.size()) ? run.spread[f] : std::numeric_limits<double>::quiet_NaN();
    if (g > kRoundOffBar && !(counts.spread_smallest_refused <= g))
    {
      counts.spread_smallest_refused = g;
    }
    if (g <= kRoundOffBar && !(counts.spread_largest_passing >= g))
    {
      counts.spread_largest_passing = g;
    }
  }
}

std::array<double, kServedTypes>
UnreadRunsServedShare(std::span<const ServedRun> runs,
                      std::span<const ServedRecord> records, std::size_t f)
{
  std::set<std::int64_t> unread;
  for (const ServedRun &run : runs)
  {
    if (run.unread_runs > 0.0 || run.unread_places > 0.0 || run.blind_groups > 0.0)
    {
      unread.insert(run.run);
    }
  }
  std::array<std::vector<double>, kServedTypes> of_unread, all;
  for (const ServedRecord &r : records)
  {
    if (r.record.field.field != static_cast<std::int32_t>(f) || !RecordServed(r.record))
    {
      continue;
    }
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      all[T].push_back(r.record.served[T]);
      if (r.run >= 0 && unread.count(r.run) > 0)
      {
        of_unread[T].push_back(r.record.served[T]);
      }
    }
  }
  std::array<double, kServedTypes> out{};
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    const double total = owners::ExactSum(all[T]);
    out[T] = (total != 0.0) ? owners::ExactSum(of_unread[T]) / total : 0.0;
  }
  return out;
}

namespace internal
{

void SetPartsWedgesAndContacts(bool root, std::span<const SolvedPart> parts,
                               const PotentialDeviceCellCounts &device,
                               const ServedEnergies &served, ServedSolve &out)
{
  for (std::size_t f = 0; f < parts.size(); f++)
  {
    if (root)
    {
      out.parts[f].boundary_wedges = device.boundary_wedges[f];
      out.parts[f].contacts =
          (f < served.contacts.size()) ? served.contacts[f] : ContactCounts{};
      AddSectionContactCounts(served.runs, f, out.parts[f].contacts);
      out.parts[f].contacts.unread_served_share =
          UnreadRunsServedShare(served.runs, served.records, f);  // review B m5
    }
  }
}

}  // namespace internal

ServedSolve ServeSolvedRun(mfem::ParMesh &mesh, const ServingRoute &route,
                           std::span<const SolvedPart> parts, const SolvedRun &run)
{
  MPI_Comm comm = mesh.GetComm();
  const bool root = Mpi::Root(comm);
  const double volt = Positive(run.volt, "volt"), joule = Positive(run.joule, "joule");
  const double to_um = Positive(run.um_per_unit, "um_per_unit");
  if (std::abs(run.settings.models.length_scale * to_um - 1.0) > 1.0e-12 || !run.density ||
      !run.epsilon)
  {
    throw std::invalid_argument("the serving after the solve: the settings' length scale "
                                "is not 1 / um_per_unit, or no density or permittivity");
  }
  std::vector<const mfem::ParGridFunction *> fields;
  std::vector<double> excitation;
  for (const SolvedPart &part : parts)
  {
    if (part.potential == nullptr || part.raw_entry.size() != run.entries.size())
    {
      throw std::invalid_argument("the serving after the solve: a part without its "
                                  "potential or with raw energies not one an entry");
    }
    fields.push_back(part.potential);
    excitation.push_back(LargestPotential(*part.potential, comm));
  }
  ServedSolve out;
  ServingPlan plan;
  std::string local_error;
  try
  {
    if (root && (route.root == nullptr || route.cells_input == nullptr))
    {
      throw std::logic_error("the held route has no wiring root or no P4 input");
    }
    plan = root ? PlanServing(route) : ServingPlan();
    out.plan = plan.ledger;
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the serving plan: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  // THE CUT FIRST, in every run: the surface cells are cut before any stored model is
  // served (one order of the passes), and held through the stored models' stage.
  const SurfaceCells cells =
      CutSurfaceCells(comm, mesh, run.entries, run.density_degree, run.nm_per_unit,
                      root ? route.cells_input.get() : nullptr, root ? nullptr : &mesh);
  const SurfaceDensity density = [&](std::int32_t e, std::size_t f, int be, const Point3 &x)
  { return joule * run.density(e, f, be, x); };
  // THE STORED MODELS' PLACING BY THE SOLVED FIELD: the key's ledger a part at a time (the
  // pass's one classifier: its keys kept through the pass; each part's terms kept for the
  // final ledgers, which read them).
  LedgerKeys pass_keys;
  LedgerTerms part_terms;
  const auto part_ledger = [&](std::size_t F, const CellClassifier &classify)
  {
    const SurfaceDensity one = [&](std::int32_t e, std::size_t, int be, const Point3 &x)
    { return density(e, F, be, x); };
    const DensityPart one_part =
        run.density_part ? DensityPart([&](std::size_t) { run.density_part(F); })
                         : DensityPart();
    LedgerTerms one_terms;
    owners::CellLedger ledger =
        std::move(ServingCellLedgers(comm, cells, classify, 1, one, one_part, &pass_keys,
                                     &one_terms, F)
                      .at(0));
    part_terms.resize(std::max(part_terms.size(), F + 1));
    part_terms[F] = std::move(one_terms.at(0));
    return ledger;
  };
  BatchPlacing placing = PlaceBatchByEnergy(comm, route, plan, cells, run.placing,
                                            parts.size(), 1, to_um, part_ledger);
  pass_keys = LedgerKeys{};  // the pass's end: its keys released
  WallsCensus walls(mesh, run.settings.R_um, run.settings.models.length_scale);
  ServedEnergies served = ServeEnergies(
      mesh, route, plan, run.options, fields, excitation, run.settings, walls.Placements(),
      0, walls.Sections(), {}, {}, placing.on ? &placing.booked : nullptr);
  placing.booked = PlacingBooked();  // read: released
  out.walls = walls.Readings(served.records);
  out.places_pieces = walls.PlacesPieces(served.records);
  CellClassTable table;
  try
  {
    table = root ? CellClassTableOf(route.handover.Whole(), route.root->stations, plan,
                                    served, parts.size())
                 : CellClassTable{};
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the cells' class table: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  BroadcastCellClassTable(comm, table);
  const CellClassifier classify(cells.geometry, cells.grid, table, route.handover,
                                route.owner_row, to_um);
  const std::vector<owners::CellLedger> ledgers =
      ServingCellLedgers(comm, cells, classify, parts.size(), density, run.density_part,
                         nullptr, part_terms.empty() ? nullptr : &part_terms);
  part_terms = LedgerTerms{};  // read: released
  // Per part on the root: the totals, the ledgers' identities, the per-entry rows.
  std::vector<std::vector<double>> raw_entry(parts.size());
  try
  {
    for (std::size_t f = 0; root && f < parts.size(); f++)
    {
      for (const double x : parts[f].raw_entry)
      {
        raw_entry[f].push_back(joule * x);
      }
      const auto raw = RawByType(cells.entries, raw_entry[f]);
      ServedPartResult r;
      r.totals = V2TotalsOf(f, ledgers[f], cells.entries, table, plan, served.records, raw);
      r.check = CheckServingLedgers(ledgers[f], cells.result.ledger, cells.entries, raw);
      r.rows =
          V2RowsOf(f, ledgers[f], cells.entries, served.records, r.totals, raw_entry[f]);
      r.placing = PlacingSummaryOf(placing, f, route, plan, table, f, ledgers[f],
                                   cells.entries, served.records, r.rows);
      Mpi::Print(comm, "{}", PlacingEstimateLine(r.placing, f, r.totals.corrected));
      out.parts.push_back(std::move(r));
      for (std::size_t b = 0, j = 0; b < cells.entries.size(); b++)  // WR-R31 (addition)
      {
        if (!cells.entries[b].boxed)
        {
          continue;
        }
        if (f == 0)
        {
          out.boxed_entries.push_back(cells.entries[b].index);
          out.box_thin.emplace_back(served.records.size(), 0.0);
          out.box_served.emplace_back(served.records.size(), 0.0);
        }
        const auto slot = static_cast<std::int32_t>(cells.entries.size() + b);
        for (const std::int32_t label : ledgers[f].Labels(slot))
        {
          const auto k = static_cast<std::size_t>(label);
          if (label >= 0 && (k >= served.records.size() ||
                             served.records[k].record.field.field != static_cast<int>(f)))
          {
            throw std::logic_error(fmt::format("a box's label {} is not a record", label));
          }
          if (label >= 0)
          {
            out.box_thin[j][k] = ledgers[f].Energy(slot, label, 0);
          }
        }
        for (const auto &[label, energy] : out.parts.back().rows.rows.at(b).box_served)
        {
          out.box_served[j].at(static_cast<std::size_t>(label)) = energy;  // WR-R42
        }
        j++;
      }
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the totals: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  // The device cells (W5b): the pieces once, per part their energies, then E_cons.
  DevicePieces pieces;
  try
  {
    pieces = DevicePiecesOf(cells.geometry, table, route.handover, route.owner_row,
                            classify, to_um, root ? nullptr : &mesh);
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the device pieces: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  Mpi::Print(comm, "{}\n", DevicePiecesKeptLine(comm, pieces));
  const std::vector<std::uint8_t> record_served = RecordsServedOf(comm, served.records);
  // The device cells' rules once a group (PotentialDeviceCellEnergies: the parts in a row
  // whose cells are one geometry on one space, agreed over the ranks), streamed, never
  // held; the root's per-part numbers after the energies (they read none of them).
  std::vector<const mfem::ParGridFunction *> potentials;
  for (const SolvedPart &part : parts)
  {
    potentials.push_back(part.potential);
  }
  const auto cells_started = std::chrono::steady_clock::now();
  const auto cells_of = [&](std::size_t f)
  { return DeviceCellsAt(pieces, classify, table, record_served, f); };
  const PotentialDeviceCellCounts device = PotentialDeviceCellEnergies(
      comm, potentials, cells_of, run.epsilon, joule / (volt * volt), served.records);
  const std::size_t builds = device.rule_builds;
  internal::SetPartsWedgesAndContacts(root, parts, device, served, out);
  PrintServingStage(
      comm, fmt::format("the device cells: {} fields on {} rules", parts.size(), builds),
      cells_started);
  // E_cons and MA's numbers on the root (the served builds' entries read over the ranks,
  // JSON only, once for this serving: ReadServedBuildRecords).
  ServedBuildRecords held;
  ReadServedBuildRecords(comm, route, run.options, served, held);
  try
  {
    if (root)
    {
      out.stored_entry = StoredEntriesOf(served.records, served, held);  // WR-R47 (2)
    }
    for (std::size_t f = 0; root && f < parts.size(); f++)
    {
      ConsistentTotalOf(f, served.records, joule * parts[f].raw_total, out.parts[f].totals);
      out.parts[f].ma =
          MaServedOf(f, served.records, served, held.ma, ledgers[f], cells.entries);
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the consistent total and MA's numbers: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  try
  {
    out.owner_c = CanonicalOwnersOf(cells.geometry.row, served.records);  // WR-R47 (2)
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the records' canonical owners: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  out.records = std::move(served.records);
  return out;
}

std::vector<std::int64_t> CanonicalOwnersOf(std::span<const std::int32_t> row,
                                            std::span<const ServedRecord> records)
{
  std::map<std::int64_t, std::int64_t> c_of_row;
  for (std::size_t c = 0; c < row.size(); c++)
  {
    if (!c_of_row.emplace(row[c], static_cast<std::int64_t>(c)).second)
    {
      throw std::logic_error(fmt::format("the OwnerList row {} of two owners", row[c]));
    }
  }
  std::vector<std::int64_t> out;
  for (const ServedRecord &sr : records)
  {
    const auto it = (sr.record.row >= 0) ? c_of_row.find(sr.record.row) : c_of_row.end();
    out.push_back((it != c_of_row.end()) ? it->second : -1);
  }
  return out;
}

}  // namespace palace::identv2
