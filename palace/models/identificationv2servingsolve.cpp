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

BatchPlacing PlaceBatchByEnergy(MPI_Comm comm, const ServingRoute &route,
                                const ServingPlan &plan, const SurfaceCells &cells,
                                int mode, std::size_t fields, std::size_t field_parts,
                                double to_um, const PlacingLedgerOf &ledger_of,
                                const owners::SegmentGrid *grid)
{
  const bool root = Mpi::Root(comm);
  BatchPlacing out;
  out.mode = mode;
  if (mode == kPlacingAll)
  {
    return out;
  }
  const bool forced = mode == kPlacingByEnergyForced || mode == kPlacingByEnergyRunsForced;
  out.booked.runs = mode == kPlacingByEnergyRuns || mode == kPlacingByEnergyRunsForced;
  const PlacingConstants constants;
  auto np = static_cast<std::int64_t>(root ? plan.placements.size() : 0);
  Mpi::Broadcast(1, &np, 0, comm);
  out.owners = np;
  const bool boxed = std::any_of(cells.entries.begin(), cells.entries.end(),
                                 [](const auto &e) { return e.boxed; });
  if (!forced && (boxed || np < PlacingSmallCount(constants.m)))
  {
    out.all_why = boxed ? std::string("a boxed target entry in the run (the key is formed "
                                      "on the unboxed entries)")
                        : fmt::format("{} 3D owners, fewer than {}", np,
                                      PlacingSmallCount(constants.m));
    Mpi::Print(comm,
               "Identification v2 placing by energy (PROTOTYPE, key {}): EVERY PLACEMENT "
               "PLACED AND BOOKED: {}\n",
               kPlacingNames.at(static_cast<std::size_t>(mode)), out.all_why);
    return out;
  }
  // The key's records and class table (the root's), sent; one classifier for every field.
  auto lap = std::chrono::steady_clock::now();
  ServedEnergies key_records;
  CellClassTable table;
  std::vector<std::int64_t> row;  // the placements' canonical keys (OwnerList rows)
  std::string error;
  try
  {
    for (std::int64_t i = 0; root && i < np; i++)
    {
      OwnerRecord &o = key_records.records.emplace_back().record;
      o.owner = plan.placements[static_cast<std::size_t>(i)].owner;
      o.row = route.owner_row.at(static_cast<std::size_t>(o.owner));
      o.field = {0, 0}, o.by = ServedBy::kRaw, o.word = kNotPlacedWord;
      row.push_back(o.row);
    }
    if (root)
    {
      table = CellClassTableOf(route.handover, route.root->stations, plan, key_records, 1);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("placing by energy, the key's class table: ") + e.what();
  }
  StopOnAnyRank(comm, error);
  BroadcastCellClassTable(comm, table, false);  // the runs' words stay on the root (G4a)
  const CellClassifier classify(cells.geometry, table, route.handover, route.owner_row,
                                to_um, grid);
  PrintServingStage(
      comm, "placing by energy (PROTOTYPE): the key's class table and classes", lap);
  LedgerKeys keys;
  for (std::size_t F = 0; F < fields; F++)
  {
    const owners::CellLedger ledger = ledger_of(F, classify, keys);
    lap = std::chrono::steady_clock::now();
    try
    {
      if (root)
      {
        std::vector<double> thin;
        const auto near_edge =
            PlacingKeySums(ledger, cells.entries, static_cast<std::size_t>(np), thin);
        out.fields.push_back(PlaceByEnergy(thin, row, near_edge, constants, forced));
        out.near_edge.push_back(near_edge);
      }
    }
    catch (const std::exception &e)
    {
      error = std::string("placing by energy, a field's decision: ") + e.what();
    }
    StopOnAnyRank(comm, error);
  }
  // The booked table (ServeEnergies' argument) and the batch's union; the lines.
  const std::size_t P = fields * field_parts;
  out.booked.booked.assign(root ? static_cast<std::size_t>(np) * P : 0, 0);
  for (std::size_t i = 0; root && i < static_cast<std::size_t>(np); i++)
  {
    bool any = false;
    for (std::size_t F = 0; F < fields; F++)
    {
      const bool on = out.fields[F].state.at(i) != Placed::kNot;
      any = any || on;
      for (std::size_t p = 0; p < field_parts; p++)
      {
        out.booked.booked[i * P + F * field_parts + p] = on ? 1 : 0;
      }
    }
    out.placed += any ? 1 : 0;
  }
  for (std::size_t F = 0; root && F < fields; F++)
  {
    const FieldPlacing &f = out.fields[F];
    const auto &n = out.near_edge[F];
    const auto share = [&](std::size_t T)
    { return (n[T] != 0.0) ? f.thin_not_placed[T] / n[T] : 0.0; };
    Mpi::Print(
        comm,
        "Identification v2 placing by energy (PROTOTYPE, key {}): field {}: {} 3D "
        "owners: kept {}, sampled {} of the {} not kept; the key's near-edge energy "
        "SA {:.6e} MS {:.6e} MA {:.6e}; its share not placed SA {:.3e} MS {:.3e} MA "
        "{:.3e}; THE MARGINS: the line lies between the OwnerList rows {} (key {:.9e}) "
        "and {} (key {:.9e}); the hash closest to its p: row {} (u - p {:+.3e})\n",
        kPlacingNames.at(static_cast<std::size_t>(mode)), F, np, f.kept, f.sampled,
        np - f.kept, n[0], n[1], n[2], share(0), share(1), share(2),
        f.line_last < 0 ? -1 : row.at(static_cast<std::size_t>(f.line_last)), f.line_last_b,
        f.line_first < 0 ? -1 : row.at(static_cast<std::size_t>(f.line_first)),
        f.line_first_b,
        f.sample_closest < 0 ? -1 : row.at(static_cast<std::size_t>(f.sample_closest)),
        f.sample_distance);
  }
  PrintServingStage(comm,
                    "placing by energy (PROTOTYPE): the fields' decisions and the "
                    "booked flags (the root's)",
                    lap);
  Mpi::Print(comm,
             "Identification v2 placing by energy: the batch places {} of {} placements "
             "for its {} fields{}\n",
             out.placed, np, fields,
             out.booked.runs ? " (an owner not booked takes its own station runs)"
                             : " (an owner not booked stays raw)");
  return out;
}

FieldPlacingSummary
PlacingSummaryOf(const BatchPlacing &placing, std::size_t F, const ServingRoute &route,
                 const ServingPlan &plan, const CellClassTable &table, std::size_t part,
                 std::span<const ServedRecord> records,
                 std::span<const std::array<double, kServedTypes>> gains)
{
  FieldPlacingSummary out;
  out.mode = placing.mode, out.all_why = placing.all_why, out.owners = placing.owners;
  if (!placing.On())
  {
    return out;
  }
  const FieldPlacing &f = placing.fields.at(F);
  out.kept = f.kept, out.sampled = f.sampled, out.batch_placed = placing.placed;
  out.near_edge = placing.near_edge.at(F), out.thin_not_placed = f.thin_not_placed;
  const auto P = static_cast<std::size_t>(table.parts);
  const HandOver &h = route.handover;
  std::vector<double> delta(f.state.size() * kServedTypes, 0.0);
  const auto add = [&](std::size_t i, std::int64_t k)
  {
    for (std::size_t T = 0; k >= 0 && T < kServedTypes; T++)
    {
      delta[i * kServedTypes + T] += gains[static_cast<std::size_t>(k)][T];
    }
  };
  for (std::size_t i = 0; i < f.state.size(); i++)
  {
    if (f.state[i] != Placed::kSampled)
    {
      continue;
    }
    const auto o = static_cast<std::size_t>(plan.placements.at(i).owner);
    const std::int64_t k = table.owner_record.at(o * P + part);
    add(i, k);
    const ServedBy by =
        (k >= 0) ? records[static_cast<std::size_t>(k)].record.by : ServedBy::kRaw;
    if (by != ServedBy::kStoredModel && by != ServedBy::kRaw)  // its station runs serve
    {
      for (auto j = h.owner_runs_off.at(o); j < h.owner_runs_off.at(o + 1); j++)
      {
        const auto r =
            static_cast<std::size_t>(h.owner_runs.at(static_cast<std::size_t>(j)));
        add(i, table.run_record.at(r * P + part));
      }
    }
  }
  const PlacingEstimate e = EstimateNotPlaced(f, delta);
  out.D = e.D, out.s = e.s;
  return out;
}

std::string PlacingLine(const FieldPlacingSummary &summary, std::size_t F,
                        const std::array<double, kServedTypes> &corrected)
{
  const char *key = kPlacingNames.at(static_cast<std::size_t>(summary.mode));
  if (!summary.all_why.empty())
  {
    return fmt::format("Identification v2 placing by energy (PROTOTYPE, key {}), field {}: "
                       "every placement placed and booked: {}\n",
                       key, F, summary.all_why);
  }
  const auto of = [&](double x, std::size_t T)
  { return (corrected[T] != 0.0) ? x / corrected[T] : 0.0; };
  const auto left = [&](std::size_t T)
  {
    return (summary.near_edge[T] != 0.0) ? summary.thin_not_placed[T] / summary.near_edge[T]
                                         : 0.0;
  };
  const auto &D = summary.D, &sd = summary.s;
  return fmt::format(
      "Identification v2 placing by energy (PROTOTYPE, key {}), field {}: {} 3D owners: "
      "kept {}, sampled {}; the batch's placements {}; THE ESTIMATE of what the owners not "
      "placed would add, D +- 5 s as shares of the corrected total: SA {:+.3e} +- {:.3e}, "
      "MS {:+.3e} +- {:.3e}, MA {:+.3e} +- {:.3e}; the near-edge thin energy not placed: "
      "SA {:.3e}, MS {:.3e}, MA {:.3e} of the Type's\n",
      key, F, summary.owners, summary.kept, summary.sampled, summary.batch_placed,
      of(D[0], 0), of(5.0 * sd[0], 0), of(D[1], 1), of(5.0 * sd[1], 1), of(D[2], 2),
      of(5.0 * sd[2], 2), left(0), left(1), left(2));
}

nlohmann::json PlacingJson(const FieldPlacingSummary &summary)
{
  nlohmann::json j;
  j["Key"] = kPlacingNames.at(static_cast<std::size_t>(summary.mode));
  j["EveryPlacementPlaced"] = !summary.all_why.empty();
  if (!summary.all_why.empty())
  {
    j["Why"] = summary.all_why;
    return j;
  }
  j["Owners"] = summary.owners;
  j["Kept"] = summary.kept;
  j["Sampled"] = summary.sampled;
  j["BatchPlacements"] = summary.batch_placed;
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    auto &type = j["Types"][kServedTypeNames[T]];
    type["KeyNearEdge"] = summary.near_edge[T];
    type["ThinNotPlaced"] = summary.thin_not_placed[T];
    type["Estimate"] = summary.D[T];
    type["Spread"] = summary.s[T];
  }
  return j;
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
  // THE SERVING'S FIRST ACT (PROTOTYPE, class one: G2): what the solver freed and the
  // process kept goes back to the system before the serving forms its lists.
  GiveBackFreedMemory(comm);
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
  // PROTOTYPE ONLY (form V3, placing by energy; rulings CP-R18, CP-R19, CP-R21): with the
  // key on, the cut FIRST and the batch's placing (the key's ledgers, a part at a time)
  // before any stored model is placed.
  // THE RUN'S ONE CANDIDATE GRID (PROTOTYPE, class one; ruling CP-R14): a rank's own
  // (ServingSegmentGrid over its samples and the device segments its elements reach:
  // `wanted`); the root's the whole. Every classifier and the device pieces read it.
  std::vector<std::uint8_t> wanted;
  std::optional<owners::SegmentGrid> grid;
  const auto form_grid = [&](const SurfaceCells &c)
  {
    std::string error;
    try
    {
      const ServingPartTimer timer("the run's candidate grid");
      const ServingBytesScope bytes("the run's candidate grid");
      wanted = root ? std::vector<std::uint8_t>{} : DeviceSegmentsWanted(c.geometry, mesh);
      grid.emplace(ServingSegmentGrid(c, wanted));
    }
    catch (const std::exception &e)
    {
      error = std::string("the serving's candidate grid: ") + e.what();
    }
    StopOnAnyRank(comm, error);
  };
  std::optional<SurfaceCells> early_cells;
  BatchPlacing placing;
  // The parts' terms of the key's pass, kept for the ledgers (PROTOTYPE, class one: F1).
  LedgerTerms key_terms;
  if (run.settings.placing != kPlacingAll)
  {
    early_cells =
        CutSurfaceCells(comm, mesh, run.entries, run.density_degree, run.nm_per_unit,
                        root ? route.cells_input.get() : nullptr);
    form_grid(*early_cells);
    placing = PlaceBatchByEnergy(
        comm, route, plan, *early_cells, run.settings.placing, parts.size(), 1, to_um,
        [&](std::size_t f, const CellClassifier &classify, LedgerKeys &keys)
        {
          const SurfaceDensity density =
              [&](std::int32_t e, std::size_t, int be, const Point3 &x)
          { return joule * run.density(e, f, be, x); };
          DensityPart part;
          if (run.density_part)
          {
            part = [&](std::size_t) { run.density_part(f); };
          }
          LedgerTerms one;
          auto ledger = ServingCellLedgers(comm, *early_cells, classify, 1, density, part,
                                           &keys, &one);
          key_terms.formed.resize(parts.size(), 0);
          key_terms.of.resize(parts.size());
          key_terms.formed.at(f) = 1, key_terms.of.at(f) = std::move(one.of.at(0));
          return std::move(ledger.at(0));
        },
        &*grid);
    GiveBackFreedMemory(comm);  // the key's table, classes and keyed samples: gone
  }
  ServedEnergies served =
      ServeEnergies(mesh, route, plan, run.options, fields, excitation, run.settings, {}, 0,
                    {}, {}, {}, placing.On() ? &placing.booked : nullptr);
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
  BroadcastCellClassTable(comm, table, false);  // the runs' words stay on the root (G4a)
  const CellClassifier classify(cells.geometry, table, route.handover, route.owner_row,
                                to_um, &*grid);
  const SurfaceDensity density = [&](std::int32_t e, std::size_t f, int be, const Point3 &x)
  { return joule * run.density(e, f, be, x); };
  // The key's pass formed every part's terms (on every rank or on none): read (F1).
  const std::vector<owners::CellLedger> ledgers =
      ServingCellLedgers(comm, cells, classify, parts.size(), density, run.density_part,
                         nullptr, key_terms.formed.empty() ? nullptr : &key_terms);
  key_terms = LedgerTerms{};
  GiveBackFreedMemory(comm);  // the ledgers' keyed samples and the kept terms (G2)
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
      if (placing.mode != kPlacingAll)  // PROTOTYPE ONLY (form V3): what the run says
      {
        r.placing =
            PlacingSummaryOf(placing, f, route, plan, table, f, served.records,
                             RecordGains(f, ledgers[f], cells.entries, served.records));
        Mpi::Print(comm, "{}", PlacingLine(*r.placing, f, r.totals.corrected));
      }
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
    // A rank's own pieces (PROTOTYPE, class one): the segments its elements can reach;
    // the root's list is the whole (the counts and the slots of the run are its).
    pieces = DevicePiecesOf(cells.geometry, table, route.handover, route.owner_row,
                            classify, to_um, wanted, &*grid);
  }
  catch (const std::exception &e)
  {
    local_error = std::string("the device pieces: ") + e.what();
  }
  StopOnAnyRank(comm, local_error);
  GiveBackFreedMemory(comm);  // the pieces' own lists (G2)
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
    ShareWholeDeviceCells(comm, at, mesh.SpaceDimension());
    GiveBackFreedMemory(comm);  // the part before's energies, before the rules (G2)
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
