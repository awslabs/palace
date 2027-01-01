// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2servingenergies.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <unistd.h>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2application.hpp"
#include "models/identificationv2contactruns.hpp"
#include "models/surfaceresponselocator.hpp"
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"

namespace palace::identv2
{

namespace
{

constexpr const char *kEnergiesSite = "the serving";  // every caller's: each text its own

}  // namespace

std::int64_t ChunkTriangleBudget(std::int64_t most, std::size_t parts,
                                 const ChunkBytes &bytes, double rank_bytes)
{
  const double a_triangle = bytes.once + bytes.a_part * static_cast<double>(parts);
  if (!(rank_bytes > 0.0) || !(a_triangle > 0.0) || most < 1)
  {
    return most;  // nothing measured: the settings' budget
  }
  const double n = std::floor(rank_bytes / a_triangle);
  return !(n >= 1.0)                        ? 1
         : (n >= static_cast<double>(most)) ? most
                                            : static_cast<std::int64_t>(n);
}

double HeadroomBytes(double total_bytes, double resident_bytes, double available_bytes)
{
  if (!(total_bytes > 0.0))
  {
    return -1.0;  // nothing read: unknown
  }
  const double left = std::max(total_bytes - std::max(resident_bytes, 0.0), 0.0);
  return (available_bytes > 0.0) ? std::min(left, available_bytes) : left;
}

double CgroupLimitBytes(std::string_view memory_max)
{
  const auto a = memory_max.find_first_not_of(" \t\n");
  const auto b = memory_max.find_last_not_of(" \t\n");
  const std::string_view text =
      (a == std::string_view::npos) ? std::string_view() : memory_max.substr(a, b - a + 1);
  const bool digits =
      !text.empty() && text.find_first_not_of("0123456789") == std::string_view::npos;
  return digits ? std::stod(std::string(text)) : 0.0;  // "max": no limit
}

namespace
{

// This rank's node in bytes {total, available} (0: not read): the physical pages by
// sysconf, never above the least memory.max set on this process's cgroup-v2 path
// (/proc/self/cgroup's "0::" line) or an ancestor of it; /proc/meminfo's MemAvailable.
std::array<double, 2> ReadNodeMemory()
{
  const long pages = sysconf(_SC_PHYS_PAGES), page = sysconf(_SC_PAGE_SIZE);
  double total = (pages > 0 && page > 0) ? static_cast<double>(pages) * page : 0.0;
  std::ifstream cgroup("/proc/self/cgroup");
  for (std::string line; total > 0.0 && std::getline(cgroup, line);)
  {
    fs::path dir = "/sys/fs/cgroup";
    for (const auto &part : fs::path(line.rfind("0::", 0) == 0 ? line.substr(3) : ""))
    {
      dir = (part.empty() || part == "/") ? dir : dir / part;
      std::ifstream max(dir / "memory.max");
      std::string text;
      const double limit = (max >> text) ? CgroupLimitBytes(text) : 0.0;
      total = (limit > 0.0) ? std::min(total, limit) : total;
    }
  }
  double available = 0.0;
  std::ifstream meminfo("/proc/meminfo");
  for (std::string key, unit; meminfo >> key;)
  {
    double kilobytes = 0.0;
    meminfo >> kilobytes, std::getline(meminfo, unit);
    available = (key == "MemAvailable:") ? 1024.0 * kilobytes : available;
  }
  return {total, available};
}

}  // namespace

NodeHeadroom GetNodeHeadroom(MPI_Comm comm, const std::array<double, 3> *own,
                             const NodeMap *nodes)
{
  const auto [total, available] =
      own ? std::array<double, 2>{(*own)[0], (*own)[1]} : ReadNodeMemory();
  double sums[2] = {
      own ? (*own)[2] : static_cast<double>(memory_reporting::GetCurrentMemory()), 1.0};
  if (nodes != nullptr)  // the node's sums from the map (whole bytes: exact in any order)
  {
    const std::size_t P = nodes->node.size();
    std::vector<double> resident(P);
    MPI_Allgather(&sums[0], 1, MPI_DOUBLE, resident.data(), 1, MPI_DOUBLE, comm);
    const int mine = nodes->node.at(static_cast<std::size_t>(Mpi::Rank(comm)));
    sums[0] = 0.0, sums[1] = 0.0;
    for (std::size_t r = 0; r < P; r++)
    {
      sums[0] += (nodes->node[r] == mine) ? resident[r] : 0.0;
      sums[1] += (nodes->node[r] == mine) ? 1.0 : 0.0;
    }
  }
  else
  {
    MPI_Comm node;  // a node's ranks (the processes that share its memory)
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
    Mpi::GlobalSum(2, sums, node);
    MPI_Comm_free(&node);
  }
  const NodeMemory reading = {total, available, sums[0], static_cast<long>(sums[1])};
  const NodeHeadroom mine = NodeHeadroomOf({&reading, 1});
  double least[4] = {mine.bytes, mine.total, mine.available, mine.resident_least};
  double most[2] = {mine.resident_most, static_cast<double>(mine.ranks)};
  Mpi::GlobalMin(4, least, comm);
  Mpi::GlobalMax(2, most, comm);
  return {least[0], least[1], most[0], least[3], least[2], static_cast<long>(most[1])};
}

NodeMap NodeMapOf(MPI_Comm comm)
{
  const int P = Mpi::Size(comm);
  std::array<int, 2> mine = {Mpi::Rank(comm), 0};
  MPI_Comm shared;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, mine[0], MPI_INFO_NULL, &shared);
  mine[1] = Mpi::Rank(shared);
  Mpi::GlobalMin(1, &mine[0], shared);
  MPI_Comm_free(&shared);
  std::vector<int> all(2 * static_cast<std::size_t>(P));
  MPI_Allgather(mine.data(), 2, MPI_INT, all.data(), 2, MPI_INT, comm);
  NodeMap map;
  for (std::size_t r = 0; r < static_cast<std::size_t>(P); r++)
  {
    map.node.push_back(all[2 * r]), map.index.push_back(all[2 * r + 1]);
  }
  return map;
}

NodeHeadroom NodeHeadroomOf(std::span<const NodeMemory> nodes)
{
  if (nodes.empty())
  {
    return {};
  }
  double least[4] = {}, most[2] = {};  // the first node's, then the least and the most
  for (std::size_t k = 0; k < nodes.size(); k++)
  {
    const NodeMemory &m = nodes[k];
    const double h = HeadroomBytes(m.total, m.resident, m.available);
    const double low[4] = {h, m.total, m.available, m.resident};
    const double high[2] = {m.resident, static_cast<double>(m.ranks)};
    for (int i = 0; i < 4; i++)
    {
      least[i] = (k == 0) ? low[i] : std::min(least[i], low[i]);
    }
    for (int i = 0; i < 2; i++)
    {
      most[i] = (k == 0) ? high[i] : std::max(most[i], high[i]);
    }
  }
  return {least[0], least[1], most[0], least[3], least[2], static_cast<long>(most[1])};
}

double ChunkRankBytes(double headroom_bytes, double resident_bytes, long ranks)
{
  const double n = static_cast<double>(std::max(1L, ranks));
  double bytes = (resident_bytes > 0.0) ? kChunkResidentShare * resident_bytes / n : 0.0;
  bytes = std::max(bytes, kChunkBytesLeast);
  if (headroom_bytes >= 0.0)  // known: the bound
  {
    bytes = std::min(bytes, kHeadroomShare * headroom_bytes / n);
  }
  return std::max(bytes, 1.0);
}

std::size_t KeptTermsFields(double slack_bytes, std::span<const double> field_bytes)
{
  // The stored models' chunk (ChunkRankBytes) is read again at their stage with the kept
  // terms resident and grows by kChunkResidentShare of them: they take that much more.
  const double grown = 1.0 + kChunkResidentShare;
  double sum = 0.0;
  std::size_t kept = 0;
  for (; kept < field_bytes.size(); kept++)
  {
    sum += field_bytes[kept];
    if (!(grown * sum <= slack_bytes))  // beyond the slack (or NaN): kept no further
    {
      break;
    }
  }
  return kept;
}

// A defect raised on some ranks (an exception's text), told on every rank before the next
// collective: the root throws with the texts gathered on it, every other rank with the text
// of the lowest rank that has one (sent from it): each names a cause in one text.
void StopOnAnyRank(MPI_Comm comm, const std::string &local_error)
{
  const int P = Mpi::Size(comm);
  int first = local_error.empty() ? P : Mpi::Rank(comm);  // the lowest rank with a text
  Mpi::GlobalMin(1, &first, comm);
  if (first == P)
  {
    return;
  }
  const std::vector<char> mine(local_error.begin(), local_error.end());
  const auto all = Mpi::GatherLarge(mine, 0, comm);
  std::string told = (Mpi::Rank(comm) == first) ? local_error : std::string();
  auto bytes = static_cast<std::int64_t>(told.size());
  Mpi::Broadcast(1, &bytes, first, comm);
  told.resize(static_cast<std::size_t>(bytes));
  Mpi::BroadcastLarge(bytes, told.data(), first, comm);
  const std::string text = Mpi::Root(comm) ? std::string(all.begin(), all.end()) : told;
  throw std::runtime_error(std::string("IDENTIFICATION v2 STOP in ") + kEnergiesSite +
                           ": " + text);
}

double OwnedCellEnergy(const StoredCell &cell, std::span<const double> a,
                       std::span<const int> owned_slots)
{
  if (cell.state != CellState::kRead)
  {
    throw std::logic_error("the cell form's energy of a cell that is not D-READ");
  }
  double energy = 0.0;
  for (const int slot : owned_slots)
  {
    if (slot < 0 || static_cast<std::size_t>(slot) >= cell.sub_slots.size())
    {
      throw std::logic_error(fmt::format("the cell form holds no sub-slot {}", slot));
    }
    energy += ResponseEnergy(cell.sub_slots[static_cast<std::size_t>(slot)].D, a);
  }
  return energy;
}

namespace
{

// The stored triangles a rank's cells receive in a round (log only): its visits (one a
// triangle), else its held points' triangles (ordered by (owner, triangle, q)).
double ReceivedTriangles(const WalkedWalls &walked, bool visits)
{
  if (visits)
  {
    return static_cast<double>(walked.visits.size());
  }
  const auto &h = walked.held_points;
  double n = 0.0;
  for (std::size_t i = 0; i < h.size(); i++)
  {
    n += (i == 0 || h[i].owner != h[i - 1].owner || h[i].triangle != h[i - 1].triangle)
             ? 1.0
             : 0.0;
  }
  return n;
}

// This rank's node (collective): the ranks that share its memory (MPI_COMM_TYPE_SHARED),
// named by the lowest rank among them.
int NodeOfRank(MPI_Comm comm)
{
  int node = Mpi::Rank(comm);
  MPI_Comm shared;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, node, MPI_INFO_NULL, &shared);
  Mpi::GlobalMin(1, &node, shared);
  MPI_Comm_free(&shared);
  return node;
}

// One chunk of a rank's applied placements (`members`, indices into `block`; empty on a
// rank with fewer chunks): located, walked and projected at every field part; per
// placement DRIVE, else per part its groups, amplitudes and energies. Collective.
void ServeChunk(mfem::ParMesh &mesh, const std::vector<ServedPlacement> &block,
                const std::vector<std::size_t> &members, const HeldEntries &held,
                std::span<const mfem::ParGridFunction *const> fields,
                std::span<const double> excitation, const ServingSettings &settings,
                const ChunkConsumer &consumer, std::vector<PlacementServing> &out,
                ChunkRounds &made)
{
  MPI_Comm comm = mesh.GetComm();
  auto lap = std::chrono::steady_clock::now();  // the parts (log only)
  const auto part = [&](std::size_t k)
  {
    const auto now = std::chrono::steady_clock::now();
    made.seconds.at(k) += std::chrono::duration<double>(now - lap).count(), lap = now;
  };
  std::vector<Placement> chunk;
  double owned = 0.0;  // the stored triangles this rank owns in the round
  for (const std::size_t i : members)
  {
    Placement p =
        block[i].candidates.at(static_cast<std::size_t>(block[i].taken)).placement;
    p.owned_slots = block[i].sub_slots;
    const auto b = held.builds.find(p.build);
    owned += (b != held.builds.end())
                 ? static_cast<double>(b->second.stored.cells.size() / 3)
                 : 0.0;
    chunk.push_back(std::move(p));
  }
  const auto located =
      LocatePlacedWalls(mesh, chunk, held, settings.length_scale, settings.walk.delta_out);
  part(0);
  const auto walked = WalkPlacedWalls(mesh, chunk, held, located, settings.walk);
  part(1);
  for (std::size_t k = 0; k < made.walk.size(); k++)  // the walk's parts (log only)
  {
    made.walk[k] += walked.seconds[k];
  }
  made.walk_rounds += walked.exchange_rounds, made.floods += walked.floods;
  made.walk_rounds_most = std::max(made.walk_rounds_most, walked.exchange_rounds);
  made.cells += walked.cells;
  const auto loads = ProjectPlacedWalls(walked, chunk, held, fields, comm);
  part(2);
  const auto values = EvaluatePlacedVertices(located, fields, comm);
  part(3);
  const double um2_per_unit2 = 1.0 / (settings.length_scale * settings.length_scale);
  std::string error;
  std::map<std::string, std::vector<ContactRun>> pieces_of;  // per build (WR-R32)
  try
  {
    for (std::size_t p = 0; p < chunk.size(); p++)
    {
      PlacementServing &s = out[members[p]];
      if (located.unplaced.at(p))
      {
        throw std::logic_error(fmt::format("owner {}: its taken model {} is not placed",
                                           chunk[p].owner, chunk[p].build));
      }
      s.drive = located.drive.at(p) + walked.drive.at(p);
      if (s.drive > 0)
      {
        s.by = ServedBy::kSectionDrive, s.word = kDriveWord;
        continue;
      }
      const StoredBuild &build = held.builds.at(chunk[p].build);
      s.cell_word = CellStateWord(build.cell);
      const bool cell_read = build.cell.state == CellState::kRead;
      const std::size_t v0 = located.offsets.at(p), nv = located.offsets.at(p + 1) - v0;
      // THE WALL'S CONTACT PIECES (WR-R32; the Maxwell route's unit), once a build: a
      // sliver piece is masked out of the pooled mean (counted), the readable ones checked.
      auto it = pieces_of.find(chunk[p].build);
      if (it == pieces_of.end())
      {
        it = pieces_of
                 .emplace(chunk[p].build,
                          WallContactRuns(build.stored.X, build.stored.cells,
                                          build.stored.group, build.sheet, settings.t_um))
                 .first;
      }
      const std::vector<ContactRun> &built = it->second;
      // THE POINTS READ ON THE METAL (WR-R50): the rows the lookup's map read, no other.
      const auto &unread = chunk[p].unread_contacts;
      const auto mask = ContactReadMask(built, build.stored.group.size(), unread);
      const std::vector<ContactRun> pieces = RunsReadAt(built, unread);
      s.unread_contacts = unread.size();
      s.sliver = std::any_of(pieces.begin(), pieces.end(),
                             [](const ContactRun &r) { return !r.readable; });
      for (std::size_t f = 0; f < fields.size(); f++)
      {
        PlacementField &pf = s.fields.emplace_back();
        pf.groups = ReadGroupPotentials(
            build, std::span<const double>(values.at(f)).subspan(v0, nv), excitation[f],
            mask);
        if (pf.groups.conductors)
        {
          continue;  // CONDUCTORS at this part: the fallback's
        }
        // THE CONTACT CHECK (WR-R32, WR-R83): each readable piece's mean against its
        // group's pooled mean V_k over the drive; beyond the round-off bar CONDUCTORS.
        // IMPLIED by the spread check above under the one bar (a piece's points are among
        // the points the spread reads): it cannot refuse alone; kept for its counts.
        const auto at = std::span<const double>(values.at(f)).subspan(v0, nv);
        const std::vector<double> phi(at.begin(), at.end());
        pf.contact = ContactRunDeparture(pieces, std::span(&phi, 1),
                                         std::span(&pf.groups.potential, 1),
                                         std::abs(excitation[f]));
        if (pf.contact > kRoundOffBar)
        {
          pf.groups.conductors = true;
          continue;
        }
        // THE LOAD IN THE STORED WALL'S MEASURE: the walk integrates over the placed
        // triangles, in the mesh's unit; the stored gauge and basis are in um^2 (Z^T M Z =
        // I): the load scaled by (um per mesh unit)^2 before the projection.
        std::vector<double> b(loads.at(p).at(f));
        for (double &x : b)
        {
          x *= um2_per_unit2;
        }
        pf.amplitudes =
            ProjectWallLoad(build.stored, build.prepared, b, pf.groups.potential);
        pf.energies = OwnedSlotEnergies(build.stored, pf.amplitudes, chunk[p].owned_slots);
        for (const int slot : chunk[p].owned_slots)  // the per-entry rows' units (W4d)
        {
          pf.slot_energies.push_back(
              OwnedSlotEnergies(build.stored, pf.amplitudes, std::vector<int>{slot}));
        }
        if (cell_read)  // the energy-consistent total's stored side (W5)
        {
          pf.cell = OwnedCellEnergy(build.cell, pf.amplitudes, chunk[p].owned_slots);
        }
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  part(4);
  StopOnAnyRank(comm, error);
  made.waits.at(1) +=  // the stop's wait (log only)
      std::chrono::duration<double>(std::chrono::steady_clock::now() - lap).count();
  made.owned_most = std::max(made.owned_most, owned);
  made.received_most =
      std::max(made.received_most, ReceivedTriangles(walked, settings.walk.record_visits));
  if (consumer)  // after the chunk's own records (WR-R7): nothing of the consumer's is
                 // overwritten
  {
    consumer(WalkedChunk{members, chunk, located, walked, held, out, false,
                         settings.triangle_budget, &made});
  }
}

// What makes a taken model one the product cannot use (WR-R77 m6, WR-R86), read before its
// placement is walked (empty: none): its wall's sheet flags not one a vertex (what
// WallContactRuns reads beyond the load's STRUCTURE check), or a Type of record of which it
// stores no response (what RecordsOfPlacement reads).
std::string ModelMalformed(const StoredBuild &build)
{
  if (build.sheet.size() != build.stored.group.size())
  {
    return "its wall's sheet flags are not one a vertex";
  }
  for (const char *type : kServedTypeNames)
  {
    const auto &r = build.stored.responses;
    if (std::none_of(r.begin(), r.end(),
                     [&](const StoredResponse &x) { return x.type == type; }))
    {
      return fmt::format("it stores no {} response", type);
    }
  }
  return {};
}

// THE TABLES' WORD OF A PLACEMENT LEFT RAW BECAUSE THE SERVING REFUSED ITS BUILD BY A HASH
// CHECK (kHashChecks): the refusing check's own name, a word of its own for a library that
// changed under the run (JSON-SHA, NPZ-SHA); STAMP keeps its meaning alone.
bool HashRefusalWord(const std::string &word)
{
  return word == kHashChecks[0] || word == kHashChecks[1];
}

}  // namespace

void TakeStoredModel(ServedPlacement &sp, HeldEntries &held, const fs::path &store,
                     const StoreIndex &index, const StoreReadOptions &options, double t_um,
                     PlacementServing &out)
{
  out = PlacementServing{};
  sp.taken = -1, sp.sub_slots.clear(), sp.uncovered = 0.0, sp.excess = {0.0, 0.0};
  bool built = false, not_built = false;  // among the candidates' index rows
  for (std::size_t k = 0; k < sp.candidates.size() && sp.taken < 0; k++)
  {
    std::vector<Placement> one = {sp.candidates[k].placement};
    ServeCandidates(one, held, store, index, options);
    const auto row =
        std::find_if(index.rows.begin(), index.rows.end(), [&](const StoreIndexRow &r)
                     { return r.name == one[0].candidates.at(0).build; });
    built = built || (row != index.rows.end() && row->state == "BUILT");
    not_built = not_built || (row != index.rows.end() && row->state == "NOT-BUILT");
    if (!one[0].build.empty())
    {
      sp.taken = static_cast<int>(k);
    }
    out.passed_over.insert(out.passed_over.end(), one[0].passed_over.begin(),
                           one[0].passed_over.end());
  }
  if (sp.taken < 0)
  {
    const auto &w = out.passed_over;  // a Maxwell run's unanchored walls: its own runs
    if (std::find(w.begin(), w.end(), kNoSharedGroupWord) != w.end())
    {
      out.by = ServedBy::kSectionUnanchored, out.word = kNoSharedGroupWord;
      return;
    }
    const auto hash = std::find_if(w.begin(), w.end(), HashRefusalWord);
    out.by = ServedBy::kRaw;
    out.word = (hash != w.end()) ? *hash : (!built && not_built) ? "NOT-BUILT" : "STAMP";
    return;
  }
  const ServedCandidate &c = sp.candidates[static_cast<std::size_t>(sp.taken)];
  const StoredBuild &build = held.builds.at(c.placement.build);
  if (const auto differs = ServedFrameDiffers(c, build); !differs.empty())
  {
    throw std::logic_error(fmt::format("owner {}: the frame composed again differs from "
                                       "the lookup's: {}",
                                       c.placement.owner, differs));
  }
  for (const auto &polyline : c.stretch)
  {
    const auto a = AssignSubSlots(build.stored, polyline, t_um);
    out.cover.push_back(a.covered);
    out.spans.push_back(a.spans);
    for (const int slot : a.slots)
    {
      if (std::find(sp.sub_slots.begin(), sp.sub_slots.end(), slot) == sp.sub_slots.end())
      {
        sp.sub_slots.push_back(slot);
      }
    }
    auto &unit = out.span_unit.emplace_back();
    for (const int slot : a.slots)
    {
      const auto at = std::find(sp.sub_slots.begin(), sp.sub_slots.end(), slot);
      unit.push_back(static_cast<std::int64_t>(at - sp.sub_slots.begin()));
    }
    sp.uncovered += a.uncovered;
    sp.excess[0] = std::max(sp.excess[0], a.excess[0]);
    sp.excess[1] = std::max(sp.excess[1], a.excess[1]);
  }
  const double bound = kSubSlotEndBound * t_um;
  if (sp.sub_slots.empty() || sp.excess[0] > bound || sp.excess[1] > bound)
  {
    out.by = ServedBy::kSectionSlots, out.word = kSubSlotRefusalReason;
  }
  else if (const auto malformed = ModelMalformed(build); !malformed.empty())
  {
    // Never a stop where a fallback will do; the reason is told (a builders' defect: the
    // load refuses both forms, so this is a guard).
    out.by = ServedBy::kSectionMalformed, out.word = kModelMalformedWord;
    Mpi::Warning(MPI_COMM_SELF,
                 "identification v2: owner {}: its taken model {} is {} ({}): the owner "
                 "goes to its own station runs",
                 c.placement.owner, c.placement.build, kModelMalformedWord, malformed);
  }
}

std::vector<std::int64_t> ScheduleRounds(std::span<const int> owner,
                                         std::span<const std::int64_t> w,
                                         std::span<const int> cell, int ranks,
                                         std::int64_t budget, std::array<double, 2> *load,
                                         std::span<const int> node, double *above_node)
{
  const std::size_t n = w.size();
  const auto bad = [&](int r) { return r < 0 || r >= ranks; };
  if (owner.size() != n || cell.size() != n || ranks < 1 ||
      std::any_of(owner.begin(), owner.end(), bad) ||
      std::any_of(cell.begin(), cell.end(), bad))
  {
    throw std::logic_error("the rounds' schedule: not one rank and one cell's rank a "
                           "placement");
  }
  // THE NODES (where set): a rank's node as an index; a node's bound its ranks x budget.
  const bool by_node = !node.empty();
  if (by_node && node.size() != static_cast<std::size_t>(ranks))
  {
    throw std::logic_error("the rounds' schedule: not one node a rank");
  }
  std::map<int, std::size_t> named;
  std::vector<std::size_t> node_at(by_node ? node.size() : 0);
  std::vector<std::int64_t> bound;
  for (std::size_t r = 0; r < node_at.size(); r++)
  {
    const auto it = named.try_emplace(node[r], bound.size()).first;
    bound.resize(std::max(bound.size(), it->second + 1), 0);
    node_at[r] = it->second, bound[it->second] += budget;
  }
  std::vector<std::vector<std::int64_t>> node_room;  // per round and node: its cells' part
  double above = 0.0;  // the placements above their node's bound
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b)
            { return std::tie(w[b], owner[a], a) < std::tie(w[a], owner[b], b); });
  std::vector<std::vector<std::int64_t>> room;  // per round and rank: its triangles there
  std::vector<std::vector<double>> got;         // per round and rank: its cells' triangles
  std::vector<double> most;                     // per round: the most of `got`
  std::vector<std::int64_t> round(n, -1);
  for (const std::size_t k : order)
  {
    const auto a = static_cast<std::size_t>(owner[k]),
               c = static_cast<std::size_t>(cell[k]);
    std::size_t best = room.size();
    double rise = 0.0, peak = 0.0;
    for (std::size_t r = 0; r < room.size(); r++)
    {
      if (room[r][a] > 0 && room[r][a] + w[k] > budget)
      {
        continue;  // its rank's round is full (or holds a placement above the budget)
      }
      if (by_node && node_room[r][node_at[c]] > 0 &&
          node_room[r][node_at[c]] + w[k] > bound[node_at[c]])
      {
        continue;  // its cells' node's round is full (or holds one above its bound)
      }
      const double p = got[r][c] + static_cast<double>(w[k]);
      const double up = std::max(0.0, p - most[r]);
      if (best == room.size() || up < rise || (up == rise && p < peak))
      {
        best = r, rise = up, peak = p;
      }
    }
    if (best == room.size())
    {
      room.emplace_back(ranks, 0), got.emplace_back(ranks, 0.0), most.push_back(0.0);
      node_room.emplace_back(bound.size(), 0);
    }
    room[best][a] += (w[k] > budget) ? budget + 1 : w[k];
    if (by_node)
    {
      const std::size_t m = node_at[c];
      node_room[best][m] += (w[k] > bound[m]) ? bound[m] + 1 : w[k];
      above += (w[k] > bound[m]) ? 1.0 : 0.0;
    }
    got[best][c] += static_cast<double>(w[k]),
        most[best] = std::max(most[best], got[best][c]);
    round[k] = static_cast<std::int64_t>(best);
  }
  if (load != nullptr)
  {
    std::vector<double> all(static_cast<std::size_t>(ranks),
                            0.0);  // a rank's cells, in all
    for (std::size_t k = 0; k < n; k++)
    {
      all[static_cast<std::size_t>(cell[k])] += static_cast<double>(w[k]);
    }
    *load = {std::accumulate(most.begin(), most.end(), 0.0),
             *std::max_element(all.begin(), all.end())};
  }
  if (above_node != nullptr)
  {
    *above_node = above;
  }
  return round;
}

// THE RUN'S ROUNDS OF THE BLOCKS (ScheduleRounds on the root): each applied placement's
// centre (its stored vertices' mean, placed; the mesh's unit) located, its triangles and
// the cell's rank gathered on the root, its round sent back; a rank's rounds by block
// index, increasing, as many on every rank. Collective; a defect is told on every rank.
std::vector<std::vector<std::size_t>>
RoundsOfBlocks(mfem::ParMesh &mesh, const std::vector<ServedPlacement> &block,
               const std::vector<PlacementServing> &out, const HeldEntries &held,
               const ServingSettings &settings, ChunkRounds &made)
{
  MPI_Comm comm = mesh.GetComm();
  const int P = Mpi::Size(comm), rank = Mpi::Rank(comm);
  auto lap = std::chrono::steady_clock::now();  // the stage's parts (log only)
  const auto since = [&lap]()
  {
    const auto now = std::chrono::steady_clock::now();
    const double s = std::chrono::duration<double>(now - lap).count();
    lap = now;
    return s;
  };
  std::vector<std::size_t> applied;
  std::vector<std::int64_t> mine;  // per applied placement: its triangles, its cell's rank
  std::vector<double> centre;
  std::string error;  // this rank's defect or the root's, told on every rank at the end
  for (std::size_t i = 0; i < block.size(); i++)
  {
    if (out[i].by != ServedBy::kStoredModel)
    {
      continue;
    }
    if (block[i].taken < 0 ||
        static_cast<std::size_t>(block[i].taken) >= block[i].candidates.size())
    {
      error = fmt::format("the rounds' schedule: placement {} of rank {} is served by a "
                          "stored model and takes candidate {} of {}\n",
                          i, rank, block[i].taken, block[i].candidates.size());
      break;  // the placements before it go on to the schedule's collectives
    }
    const auto &c = block[i].candidates.at(static_cast<std::size_t>(block[i].taken));
    const StoredBuild &build = held.builds.at(c.placement.build);
    const auto &X = build.stored.X;
    std::array<double, 3> m = {0.0, 0.0, 0.0};
    for (std::size_t v = 0; v < X.size() / 3; v++)
    {
      m[0] += X[3 * v], m[1] += X[3 * v + 1], m[2] += X[3 * v + 2];
    }
    const double nv = static_cast<double>(std::max<std::size_t>(X.size() / 3, 1));
    m = {m[0] / nv, m[1] / nv, m[2] / nv};
    const auto frame = ComposePlacedFrame(c.placement, c.placement.reading, build);
    const auto u = frame ? PlacedPoint(*frame, m.data()) : m;  // um
    const auto t = static_cast<std::int64_t>(build.stored.cells.size() / 3);
    applied.push_back(i), mine.insert(mine.end(), {t, static_cast<std::int64_t>(rank)});
    for (int d = 0; d < 3; d++)
    {
      centre.push_back(u[d] * settings.length_scale);
    }
    if (t > settings.triangle_budget)  // held whole: a round of its own on its owner
    {
      made.above += 1.0, made.above_triangles += static_cast<double>(t);
      made.above_largest = std::max(made.above_largest, static_cast<double>(t));
    }
  }
  const std::size_t n = applied.size();
  mfem::Vector xyz(static_cast<int>(3 * n));
  for (std::size_t j = 0; j < n; j++)
  {
    for (int d = 0; d < 3; d++)
    {
      xyz(static_cast<int>(d * n + j)) = centre[3 * j + d];
    }
  }
  DistributedPointLocator locator(mesh, 3);  // no fallback: a centre in no cell stays home
  const auto found = locator.Locate(xyz, nullptr, false);
  for (std::size_t j = 0; j < n; j++)
  {
    mine[2 * j + 1] = (found.owners.at(j) < P) ? found.owners.at(j) : rank;
  }
  made.stage[4] += since();  // the centres located
  const bool root = Mpi::Root(comm);
  int count = static_cast<int>(mine.size());
  std::vector<int> counts(root ? P : 0), at(root ? P + 1 : 0, 0);
  MPI_Gather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  const int node =  // each rank's node on the root (the receipts)
      (settings.node >= 0) ? settings.node : NodeOfRank(comm);
  std::vector<int> nodes(root ? P : 0);
  MPI_Gather(&node, 1, MPI_INT, nodes.data(), 1, MPI_INT, 0, comm);
  for (int r = 0; r < P && root; r++)
  {
    at[r + 1] = at[r] + counts[r];
  }
  std::vector<std::int64_t> all(root ? static_cast<std::size_t>(at[P]) : 0);
  MPI_Gatherv(mine.data(), count, MPI_INT64_T, all.data(), counts.data(), at.data(),
              MPI_INT64_T, 0, comm);
  std::vector<std::int64_t> sent;   // the root's: each placement's round, gathered
  std::array<double, 9> head = {};  // the rounds; the schedule's load and receipts
  try
  {
    if (root)
    {
      std::vector<int> owner, cell;
      std::vector<std::int64_t> w;
      for (int r = 0; r < P; r++)
      {
        for (int k = at[r]; k + 1 < at[r + 1]; k += 2)
        {
          owner.push_back(r), w.push_back(all[k]),
              cell.push_back(static_cast<int>(all[k + 1]));
        }
      }
      std::array<double, 2> load = {0.0, 0.0}, plain = {0.0, 0.0};
      double above_node = 0.0;
      const double gathered = since();
      sent = ScheduleRounds(owner, w, cell, P, settings.triangle_budget, &load, nodes,
                            &above_node);
      made.stage[7] += gathered, made.stage[5] += since();
      // THE SCHEDULE WITHOUT THE NODE BOUND (log only: what the bound bought and cost).
      const auto unbounded =
          ScheduleRounds(owner, w, cell, P, settings.triangle_budget, &plain);
      const auto rounds_of = [](const std::vector<std::int64_t> &s)
      {
        const auto last = std::max_element(s.begin(), s.end());
        return (last != s.end()) ? static_cast<double>(*last + 1) : 0.0;
      };
      const auto receipts = RoundReceipts(sent, w, cell, nodes);
      const auto receipts0 = RoundReceipts(unbounded, w, cell, nodes);
      head = {rounds_of(sent),      load[0],      load[1],      receipts[0], receipts[1],
              rounds_of(unbounded), receipts0[0], receipts0[1], above_node};
      made.stage[6] += since();
    }
  }
  catch (const std::exception &e)
  {
    error += std::string(e.what()) + "\n", sent.assign(all.size() / 2, 0), head[0] = 1.0;
  }
  Mpi::Broadcast(9, head.data(), 0, comm);
  std::vector<int> half(root ? P : 0), half_at(root ? P : 0);
  for (int r = 0; r < P && root; r++)
  {
    half[r] = counts[r] / 2, half_at[r] = at[r] / 2;
  }
  std::vector<std::int64_t> got(n);
  MPI_Scatterv(sent.data(), half.data(), half_at.data(), MPI_INT64_T, got.data(),
               static_cast<int>(n), MPI_INT64_T, 0, comm);
  const auto R = static_cast<std::size_t>(head[0]);
  std::vector<std::vector<std::size_t>> rounds(R);
  for (std::size_t j = 0; j < n && error.empty(); j++)
  {
    if (got[j] < 0 || static_cast<std::size_t>(got[j]) >= R)
    {
      error = fmt::format("the rounds' schedule: placement {} of rank {} in no round\n",
                          applied[j], rank);
      break;
    }
    rounds[static_cast<std::size_t>(got[j])].push_back(applied[j]);
  }
  made.stage[7] += since();  // the gathers, before the part's last collective
  StopOnAnyRank(comm, error);
  made.waits.at(1) += since();  // the stop's wait (log only)
  made.rounds = static_cast<double>(R), made.load = {head[1], head[2]};
  made.receipts = {head[3], head[4]};
  made.unbounded = {head[5], head[6], head[7]}, made.above_node = head[8];
  return rounds;
}

std::vector<PlacementServing>
ServeStoredModels(mfem::ParMesh &mesh, std::vector<ServedPlacement> &block,
                  HeldEntries &held, const fs::path &store, const StoreIndex &index,
                  const StoreReadOptions &options,
                  std::span<const mfem::ParGridFunction *const> fields,
                  std::span<const double> excitation, const ServingSettings &settings,
                  const ChunkConsumer &consumer, ChunkRounds *rounds)
{
  MPI_Comm comm = mesh.GetComm();
  const auto high_water = static_cast<double>(memory_reporting::GetPeakMemory());
  auto lap = std::chrono::steady_clock::now();  // the stage's parts (log only)
  const auto since = [&lap]()
  {
    const auto now = std::chrono::steady_clock::now();
    const double s = std::chrono::duration<double>(now - lap).count();
    lap = now;
    return s;
  };
  std::vector<PlacementServing> out(block.size());
  std::string error;
  try
  {
    if (excitation.size() != fields.size())
    {
      throw std::logic_error("one excitation potential a field part is needed");
    }
    for (std::size_t i = 0; i < block.size(); i++)
    {
      TakeStoredModel(block[i], held, store, index, options, settings.t_um, out[i]);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  const double builds_read = since();  // before its part's last collective
  StopOnAnyRank(comm, error);
  const double builds_stop = since();  // the stop's wait (log only)
  // THE RUN'S ROUNDS (ScheduleRounds: by where the applied placements' cells are).
  ChunkRounds made;
  made.stage[3] = builds_read;
  made.waits[1] = builds_stop;
  made.high_water_before = high_water, made.lines = settings.walk.record_visits;
  made.budget = static_cast<double>(settings.triangle_budget);
  const auto chunks = RoundsOfBlocks(mesh, block, out, held, settings, made);
  const int calls = static_cast<int>(chunks.size());  // the same on every rank
  made.above_own = made.above;
  if (rounds != nullptr)
  {
    Mpi::GlobalSum(1, &made.above, comm);
  }
  const std::vector<std::size_t> none;
  for (int k = 0; k < calls; k++)
  {
    const auto &members = (static_cast<std::size_t>(k) < chunks.size()) ? chunks[k] : none;
    ServeChunk(mesh, block, members, held, fields, excitation, settings, consumer, out,
               made);
  }
  // THE LIBRARY CHANGED UNDER THE RUN: the builds held refused by a hash check, counted on
  // every rank and said once (a warning; the stage's summary line names them too).
  made.refused_by_hash = HashRefusedBuilds(held);
  SumHashRefusals(made.refused_by_hash, comm);
  if (const auto words = LibraryChangedWords(made.refused_by_hash); !words.empty())
  {
    Mpi::Warning(comm, "identification v2, the stored models{}", words);
  }
  if (consumer)  // THE LAST CALL (WR-R7): every rank, the whole block's records
  {
    since();
    const std::vector<Placement> no_placements;
    const LocatedWalls no_located;
    const WalkedWalls no_walked;
    consumer(WalkedChunk{none, no_placements, no_located, no_walked, held, out, true,
                         settings.triangle_budget, &made});
    made.stage[8] = since();
  }
  made.high_water_after = static_cast<double>(memory_reporting::GetPeakMemory());
  if (rounds != nullptr)
  {
    *rounds = made;
  }
  return out;
}

std::array<double, 2> RoundReceipts(std::span<const std::int64_t> round,
                                    std::span<const std::int64_t> w,
                                    std::span<const int> cell, std::span<const int> node)
{
  std::map<std::pair<std::int64_t, int>, double> by_rank, by_node;
  std::array<double, 2> most = {0.0, 0.0};
  for (std::size_t k = 0; k < round.size() && k < w.size() && k < cell.size(); k++)
  {
    const int c = cell[k];
    const int n = (c >= 0 && static_cast<std::size_t>(c) < node.size()) ? node[c] : c;
    const auto t = static_cast<double>(w[k]);
    most[0] = std::max(most[0], by_rank[{round[k], c}] += t);
    most[1] = std::max(most[1], by_node[{round[k], n}] += t);
  }
  return most;
}

std::array<double, kStoredModelsRow> StoredModelsRow(const ChunkRounds &rounds, int node)
{
  const auto &r = rounds;
  std::array<double, kStoredModelsRow> row = {static_cast<double>(node)};
  std::copy(r.seconds.begin(), r.seconds.end(), row.begin() + 1);
  const double rest[10] = {
      r.owned_most, r.received_most, r.above_own, r.above_triangles,   r.above_largest,
      r.pieces,     r.given,         r.helped,    r.high_water_before, r.high_water_after};
  std::copy(std::begin(rest), std::end(rest), row.begin() + 1 + r.seconds.size());
  auto at = row.begin() + 1 + r.seconds.size() + 10;  // the walk's and the stage's parts
  at = std::copy(r.walk.begin(), r.walk.end(), at);
  const double walk[4] = {r.walk_rounds, r.walk_rounds_most, r.floods, r.cells};
  at = std::copy(std::begin(walk), std::end(walk), at);
  at = std::copy(r.stage.begin(), r.stage.end(), at);
  *at = r.stage_seconds;
  std::copy(r.waits.begin(), r.waits.end(), at + 1);
  return row;
}

namespace
{

// The walk's parts and the stage's other parts on the parts line (row entries from `a` on
// of `w` a row): per part the most with its rank and the least; the walks' exchange rounds
// (summed over its rounds, the most in one walk), floods and cells tested, the most a rank;
// the named waits (kStoredModelsWaitNames); the seconds no part holds (the stage's own less
// its parts and named waits: the other waits where parts end).
std::string StoredModelsOtherPartsWords(std::span<const double> rows, std::size_t w,
                                        std::size_t a)
{
  const std::size_t P = rows.size() / w, V = kWalkPartNames.size(),
                    G = kStoredModelsStagePartNames.size();
  const auto spread = [&](const auto &value)  // the most (the lowest rank at a tie), least
  {
    std::size_t most = 0;
    double least = (P > 0) ? value(0) : 0.0;
    for (std::size_t r = 0; r < P; r++)
    {
      most = (value(r) > value(most)) ? r : most, least = std::min(least, value(r));
    }
    return std::tuple((P > 0) ? value(most) : 0.0, most, least);
  };
  const auto entry = [&](std::size_t k)
  { return [&, k](std::size_t r) { return rows[w * r + k]; }; };
  std::string words = "; THE WALK'S PARTS (summed over the rounds):";
  for (std::size_t k = 0; k < V; k++)
  {
    const auto [m, r, l] = spread(entry(a + k));
    words += fmt::format("{} {}{} {:.2f} s at most (rank {}), {:.2f} s at least",
                         (k > 0) ? ";" : "", kWalkPartNames[k],
                         kWalkPartWaits[k] ? " (waits in)" : "", m, r, l);
  }
  const char *count[4] = {"its exchange rounds summed", "its exchange rounds in one walk",
                          "its items flooded", "the cells they tested"};
  for (std::size_t k = 0; k < 4; k++)
  {
    const auto [m, r, l] = spread(entry(a + V + k));
    words +=
        fmt::format("; {} {:.0f} at most (rank {}), {:.0f} at least", count[k], m, r, l);
  }
  words += "; THE STAGE OUTSIDE ITS ROUNDS:";
  for (std::size_t k = 0; k < G; k++)
  {
    const auto [m, r, l] = spread(entry(a + V + 4 + k));
    words += fmt::format("{} {}{} {:.2f} s at most (rank {}), {:.2f} s at least",
                         (k > 0) ? ";" : "", kStoredModelsStagePartNames[k],
                         kStoredModelsStagePartWaits[k] ? " (waits in)" : "", m, r, l);
  }
  const auto none = [&](std::size_t r)  // the stage's own seconds less every part's
  {
    double parts = 0.0;
    for (std::size_t k = 1; k <= kStoredModelsPartNames.size(); k++)
    {
      parts += rows[w * r + k];
    }
    for (std::size_t k = 0; k < G; k++)
    {
      parts += rows[w * r + a + V + 4 + k];
    }
    for (std::size_t k = 0; k < kStoredModelsWaitNames.size(); k++)
    {
      parts += rows[w * r + a + V + 4 + G + 1 + k];
    }
    return rows[w * r + a + V + 4 + G] - parts;
  };
  words += "; THE WAITS WHERE PARTS END:";
  for (std::size_t k = 0; k < kStoredModelsWaitNames.size(); k++)
  {
    const auto [m, r, l] = spread(entry(a + V + 4 + G + 1 + k));
    words += fmt::format("{} {} {:.2f} s at most (rank {}), {:.2f} s at least",
                         (k > 0) ? ";" : "", kStoredModelsWaitNames[k], m, r, l);
  }
  const auto [m, r, l] = spread(none);
  words += fmt::format("; under no part (the other waits where parts end) {:.2f} s at most "
                       "(rank {}), {:.2f} s at least",
                       m, r, l);
  return words;
}

}  // namespace

std::string StoredModelsPartsWords(std::span<const double> rows, const ChunkRounds &rounds,
                                   std::size_t parts)
{
  constexpr std::size_t W = kStoredModelsRow, S = kStoredModelsPartNames.size();
  constexpr std::size_t A = 1 + S + 10, V = kWalkPartNames.size(),
                        G = kStoredModelsStagePartNames.size();
  static_assert(
      W == A + V + 4 + G + 1 + kStoredModelsWaitNames.size(),
      "a parts row: its node, the seconds, ten numbers, the walk's parts and four "
      "counts, the stage's, its waits");
  const std::size_t P = rows.size() / W;
  const auto at = [&](std::size_t r, std::size_t k) { return rows[W * r + k]; };
  const auto spread = [&](std::size_t k)  // the most (the lowest rank at a tie), the least
  {
    std::size_t most = 0;
    double least = (P > 0) ? at(0, k) : 0.0;
    for (std::size_t r = 0; r < P; r++)
    {
      most = (at(r, k) > at(most, k)) ? r : most, least = std::min(least, at(r, k));
    }
    return std::tuple((P > 0) ? at(most, k) : 0.0, most, least);
  };
  std::string words;
  for (std::size_t k = 0; k < S; k++)
  {
    const auto [m, r, l] = spread(1 + k);
    words += fmt::format("{}{} {:.2f} s at most (rank {}), {:.2f} s at least",
                         (k > 0) ? "; " : "", kStoredModelsPartNames[k], m, r, l);
  }
  words += "; the parts whose seconds include a wait for the slowest rank (collectives "
           "within them):";
  for (std::size_t k = 0, said = 0; k < S; k++)
  {
    if (kStoredModelsPartWaits[k])
    {
      words += fmt::format("{} {}", (said++ > 0) ? "," : "", kStoredModelsPartNames[k]);
    }
  }
  words += fmt::format(" ({}: the levelled call's own work, its waits out)",
                       kStoredModelsPartNames[6]);
  words += StoredModelsOtherPartsWords(rows, W, A);
  double given = 0.0, helped = 0.0, done = 0.0;  // the line pieces
  std::size_t done_at = 0;
  for (std::size_t r = 0; r < P; r++)
  {
    given += at(r, 17), helped += at(r, 18);
    const double d = at(r, 16) - at(r, 17) + at(r, 18);  // integrated on rank r
    done_at = (d > done) ? r : done_at, done = std::max(done, d);
  }
  const auto [pm, pr, pl] = spread(16);
  words += fmt::format("; the line pieces a rank's cells hold {:.0f} at most (rank {}), "
                       "{:.0f} at least, {:.0f} given to helping ranks, {:.0f} helped, "
                       "{:.0f} integrated on a rank at most (rank {})",
                       pm, pr, pl, given, helped, done, done_at);
  words +=
      fmt::format("; the schedule's receipts (a placement's stored triangles on its "
                  "centre's cell's rank; a node's bound its ranks x the budget): {:.0f} "
                  "on a rank's cells and {:.0f} on a node's ranks in a round at most "
                  "over {:.0f} rounds, {:.0f} placements above their node's bound (a "
                  "round of their own there); as the schedule without the node bound "
                  "would give: {:.0f} and {:.0f} over {:.0f} rounds",
                  rounds.receipts[0], rounds.receipts[1], rounds.rounds, rounds.above_node,
                  rounds.unbounded[1], rounds.unbounded[2], rounds.unbounded[0]);
  struct Node
  {
    double rise = 0.0, moved = 0.0, ranks = 0.0, owned = 0.0, received = 0.0, above = 0.0,
           above_triangles = 0.0, largest = 0.0;
  };
  std::map<std::int64_t, Node> nodes;  // by name: the node's lowest rank
  double moved = 0.0;
  for (std::size_t r = 0; r < P; r++)
  {
    Node &n = nodes[static_cast<std::int64_t>(at(r, 0))];
    const double up = at(r, 20) - at(r, 19);
    n.rise += up, n.moved += (up > 0.0) ? 1.0 : 0.0, moved += (up > 0.0) ? 1.0 : 0.0;
    n.ranks += 1.0, n.owned += at(r, 11), n.received += at(r, 12), n.above += at(r, 13);
    n.above_triangles += at(r, 14), n.largest = std::max(n.largest, at(r, 15));
  }
  const ChunkBytes &law = rounds.lines ? kChunkBytesLines : kChunkBytesProjected;
  const double tb = law.once + law.a_part * static_cast<double>(parts), GB = 1.0e9;
  Node top, most;  // the node with the largest rise (the first named at a tie); the most
  std::int64_t top_name = 0, by[3] = {0, 0, 0};
  double sum = 0.0;
  for (const auto &[name, n] : nodes)
  {
    top_name = (name == nodes.begin()->first || n.rise > top.rise) ? name : top_name;
    top = (name == top_name) ? n : top, sum += n.rise;
    const double side[3] = {n.owned, n.received, n.above_triangles};
    double *kept[3] = {&most.owned, &most.received, &most.above_triangles};
    for (int i = 0; i < 3; i++)
    {
      by[i] = (name == nodes.begin()->first || side[i] > *kept[i]) ? name : by[i];
      *kept[i] = (by[i] == name) ? side[i] : *kept[i];
    }
  }
  const double K = static_cast<double>(nodes.size());
  words += fmt::format(
      "; BY NODE ({:.0f} nodes, each named by its lowest rank): the high water rose {:.3f} "
      "GB at most, on node {} ({:.0f} of its {:.0f} ranks' marks moved), {:.3f} GB on the "
      "mean node, the marks of {:.0f} of {} ranks moved in all",
      K, top.rise / GB, top_name, top.moved, top.ranks, (K > 0.0) ? sum / K / GB : 0.0,
      moved, P);
  words += fmt::format(
      "; on that node the owners' side {:.3f} GB and the cells' side {:.3f} GB a round at "
      "most (its ranks' most rounds summed, {:.0f} B a stored triangle), {:.0f} placements "
      "above the budget held whole ({:.3f} GB, the largest {:.3f} GB), its ranks' chunks "
      "{:.3f} GB; the most over the nodes: the owners' side {:.3f} GB (node {}), the "
      "cells' "
      "side {:.3f} GB (node {}), the placements held whole {:.3f} GB (node {})",
      top.owned * tb / GB, top.received * tb / GB, tb, top.above,
      top.above_triangles * tb / GB, top.largest * tb / GB,
      top.ranks * rounds.budget * tb / GB, most.owned * tb / GB, by[0],
      most.received * tb / GB, by[1], most.above_triangles * tb / GB, by[2]);
  return words;
}

void PrintStoredModelsParts(MPI_Comm comm, const ChunkRounds &rounds, std::size_t parts,
                            int node)
{
  const auto row = StoredModelsRow(rounds, (node >= 0) ? node : NodeOfRank(comm));
  const bool root = Mpi::Root(comm);
  constexpr int W = static_cast<int>(kStoredModelsRow);
  std::vector<double> rows(
      root ? kStoredModelsRow * static_cast<std::size_t>(Mpi::Size(comm)) : 0);
  MPI_Gather(row.data(), W, MPI_DOUBLE, rows.data(), W, MPI_DOUBLE, 0, comm);
  const std::string words = root ? StoredModelsPartsWords(rows, rounds, parts) : "";
  Mpi::Print(comm,
             "Identification v2 serving, the stored models' parts (log only; a rank's own "
             "seconds over the {:.0f} rounds, each read before the collective that ends "
             "it where one does): {}\n",
             rounds.rounds, words);
}

}  // namespace palace::identv2
