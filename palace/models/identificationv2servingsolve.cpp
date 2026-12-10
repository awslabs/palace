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
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingdevice.hpp"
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

const std::map<std::string, std::optional<MaRecord>> &
ServedMaRecords(MPI_Comm comm, const ServingRoute &route, const StoreReadOptions &options,
                const ServedEnergies &served)
{
  // The run's kept records by store (a prototype's holder: the product form keeps them
  // with the held route).
  static std::map<std::string, std::map<std::string, std::optional<MaRecord>>> kept_of;
  auto &kept = kept_of[route.store.string()];
  const auto started = std::chrono::steady_clock::now();
  const bool root = Mpi::Root(comm);
  const auto P = static_cast<std::size_t>(Mpi::Size(comm));
  const auto rank = static_cast<std::size_t>(Mpi::Rank(comm));
  const std::string site = "the consistent total and MA's numbers: ";
  std::vector<std::string> names;  // the served builds not yet kept, in the order met
  std::string local_error, bytes;
  try
  {
    std::set<std::string> seen;
    for (std::size_t k = 0; root && k < served.records.size(); k++)
    {
      const ServedRecord &record = served.records[k];
      const std::string &name =
          RecordServed(record.record) ? ServedBuildOf(record, served) : std::string();
      if (!name.empty() && kept.count(name) == 0 && seen.insert(name).second)
      {
        names.push_back(name);
        bytes += name, bytes += '\n';
      }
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
  for (std::size_t at = 0; !root && at < bytes.size();)
  {
    const std::size_t end = bytes.find('\n', at);
    names.push_back(bytes.substr(at, end - at));
    at = end + 1;
  }
  // Each rank reads the builds dealt to it (the i-th to rank i mod P): per build its
  // index in the list, whether it has a record, b_conv, r, r_bar. The index stays on the
  // root alone (the serving's law): a rank gets the rows of its own builds
  // (IndexRowsOfNames).
  std::vector<double> mine;
  StoreReadOptions json = options;
  json.json_only = true;
  StoreIndex index;  // the whole index, read on the root alone
  try
  {
    if (root && !names.empty())
    {
      index = ReadStoreIndex(route.store, json);
    }
  }
  catch (const std::exception &e)
  {
    local_error = site + e.what();
  }
  StopOnAnyRank(comm, local_error);
  std::vector<std::string> dealt;
  for (std::size_t i = rank; i < names.size(); i += P)
  {
    dealt.push_back(names[i]);
  }
  StoreIndex rows;
  if (!names.empty())  // collective: every rank holds the same list
  {
    rows = IndexRowsOfNames(index, route.store, dealt, comm);
  }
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
      const StoredBuild build =
          ReadStoredBuild(route.store, rows, *row->second, false, json);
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
  // The root keeps each answer by its build's name; an answer that names no build of the
  // list, or a build left without an answer, is told on every rank.
  std::size_t read = 0;
  for (std::size_t k = 0; root && local_error.empty() && k + 4 < all.size(); k += 5)
  {
    const double at = all[k];
    if (!(at >= 0.0) || !(at < static_cast<double>(names.size())))
    {
      local_error = site + "an MA record's answer names no build of the list";
      break;
    }
    kept.emplace(names[static_cast<std::size_t>(at)],
                 (all[k + 1] != 0.0)
                     ? std::optional<MaRecord>(MaRecord{all[k + 2], all[k + 3], all[k + 4]})
                     : std::nullopt);
    read++;
  }
  if (root && local_error.empty() && read != names.size())
  {
    local_error =
        site + fmt::format("{} of {} served builds' records were read", read, names.size());
  }
  StopOnAnyRank(comm, local_error);
  PrintServingStage(
      comm,
      fmt::format("MA's records of the served builds ({} read over the ranks, "
                  "{} kept for the run)",
                  names.size(), kept.size()),
      started);
  return kept;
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
    const bool refused = d > kContactRunBar;  // NaN: not read, never refused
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
  }
}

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
  ServedEnergies served =
      ServeEnergies(mesh, route, plan, run.options, fields, excitation, run.settings);
  const SurfaceCells cells =
      CutSurfaceCells(comm, mesh, run.entries, run.density_degree, run.nm_per_unit,
                      root ? route.cells_input.get() : nullptr);
  CellClassTable table;
  try
  {
    table = root ? CellClassTableOf(route.handover, route.root->stations, plan, served,
                                    parts.size())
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
  const SurfaceDensity density = [&](std::int32_t e, std::size_t f, int be, const Point3 &x)
  { return joule * run.density(e, f, be, x); };
  const std::vector<owners::CellLedger> ledgers =
      ServingCellLedgers(comm, cells, classify, parts.size(), density, run.density_part);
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
                            classify, to_um);
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the device pieces: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  const std::vector<std::uint8_t> record_served = RecordsServedOf(comm, served.records);
  // The device cells' rules once a geometry (WR-R34): a part whose cells are those of the
  // rules' part (SameCellGeometry, one space; agreed over the ranks) is applied to them.
  std::optional<cutcell::PartitionCellRules> rules;
  DeviceCells first;
  std::size_t rules_part = 0, builds = 0;
  const auto cells_started = std::chrono::steady_clock::now();
  for (std::size_t f = 0; f < parts.size(); f++)
  {
    DeviceCells at;
    try
    {
      at = DeviceCellsAt(pieces, classify, table, record_served, f);
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the device cells: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    if (root)
    {
      out.parts[f].boundary_wedges = at.boundary_wedges;
      out.parts[f].contacts =
          (f < served.contacts.size()) ? served.contacts[f] : ContactCounts{};
      AddSectionContactCounts(served.runs, f, out.parts[f].contacts);
    }
    const auto &fespace = *parts[f].potential->ParFESpace();
    bool same = rules.has_value() && SameCellGeometry(first, at) &&
                &fespace == parts[rules_part].potential->ParFESpace();
    Mpi::GlobalAnd(1, &same, comm);
    if (!same)
    {
      // Other cells on the held rules' space: an element whose near segments and owned
      // slots are the held rules' keeps its rules (WR-R41 (2)); else a fresh build.
      const bool held =
          rules.has_value() && &fespace == parts[rules_part].potential->ParFESpace();
      rules = held ? DeviceCellRules(fespace, at, f, std::move(*rules), first)
                   : DeviceCellRules(fespace, at, f);
      rules_part = f, builds++;
    }
    DeviceCellEnergies(*rules, fespace, cutcell::PotentialDensity(*parts[f].potential),
                       run.epsilon, at.record, joule / (volt * volt), f, served.records);
    if (!same)
    {
      first = std::move(at);
    }
  }
  PrintServingStage(
      comm, fmt::format("the device cells: {} fields on {} rules", parts.size(), builds),
      cells_started);
  rules.reset(), first = DeviceCells{};  // the rules' memory freed before E_cons
  // E_cons and MA's numbers on the root (each served build's entry read once, JSON only).
  // MA's records of the served builds: read over the ranks, kept for the run.
  const auto &ma = ServedMaRecords(comm, route, run.options, served);
  try
  {
    for (std::size_t f = 0; root && f < parts.size(); f++)
    {
      ConsistentTotalOf(f, served.records, joule * parts[f].raw_total, out.parts[f].totals);
      out.parts[f].ma =
          MaServedOf(f, served.records, served, ma, ledgers[f], cells.entries);
    }
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the consistent total and MA's numbers: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  out.records = std::move(served.records);
  return out;
}

}  // namespace palace::identv2
