// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2servingenergies.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2application.hpp"
#include "models/identificationv2contactruns.hpp"
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"

namespace palace::identv2
{

namespace
{

constexpr const char *kEnergiesSite = "the serving's energies (lane idv2-wire, W3)";

}  // namespace

namespace
{
// The parts a rank added since the last line (ServingPartAdd), in the order first added.
std::vector<std::pair<std::string, double>> &ServingParts()
{
  static std::vector<std::pair<std::string, double>> parts;
  return parts;
}
}  // namespace

namespace
{
// The batch's own high-water sum (PROTOTYPE, log only): this rank's largest current
// resident size since the reset, and when it was last read; BY STAGE (DESIGN-16): its
// largest sample since the last parts line, and its largest at the parts lines so far.
struct OwnPeak
{
  bool on = false;
  double bytes = 0.0;
  double stage = 0.0, before = 0.0;
  std::chrono::steady_clock::time_point last{};
};
OwnPeak &ServingOwnPeak()
{
  static OwnPeak peak;
  return peak;
}
void ServingOwnPeakSample(bool always)
{
  OwnPeak &peak = ServingOwnPeak();
  if (!peak.on)
  {
    return;
  }
  const auto now = std::chrono::steady_clock::now();
  if (!always && now - peak.last < std::chrono::milliseconds(20))
  {
    return;
  }
  peak.last = now;
  const auto read = static_cast<double>(memory_reporting::GetCurrentMemory());
  peak.bytes = std::max(peak.bytes, read);
  peak.stage = std::max(peak.stage, read);
}
}  // namespace

void ServingOwnPeakSampleNow()
{
  ServingOwnPeakSample(true);
}

void ServingOwnPeakReset()
{
  OwnPeak &peak = ServingOwnPeak();
  peak.on = true, peak.bytes = peak.stage = peak.before = 0.0;
  ServingOwnPeakSample(true);
}

std::string ServingOwnPeakWords(MPI_Comm comm)
{
  ServingOwnPeakSample(true);
  OwnPeak &peak = ServingOwnPeak();
  double sum = peak.bytes, most = peak.bytes, node_sum = peak.bytes;
  MPI_Comm node = MPI_COMM_NULL;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, Mpi::Rank(comm), MPI_INFO_NULL, &node);
  int nodes = Mpi::Root(node) ? 1 : 0;
  Mpi::GlobalSum(1, &node_sum, node);
  MPI_Comm_free(&node);
  Mpi::GlobalSum(1, &nodes, comm);
  Mpi::GlobalSum(1, &sum, comm);
  Mpi::GlobalMax(1, &most, comm);
  Mpi::GlobalMax(1, &node_sum, comm);
  peak.on = false;
  constexpr double kGiB = 1073741824.0;
  return fmt::format("the sum over the ranks of each rank's largest current resident "
                     "size at the batch's part points {:.3f} GB in all ({:.1f} GiB a node "
                     "over {:d} nodes), {:.3f} GB on the node with the most ({:.1f} GiB), "
                     "{:.3f} GB at most on a rank",
                     sum / 1e9, sum / kGiB / std::max(nodes, 1), nodes, node_sum / 1e9,
                     node_sum / kGiB, most / 1e9);
}

void ServingPartAdd(std::string_view name, double seconds)
{
  auto &parts = ServingParts();
  ServingOwnPeakSample(false);
  const auto it = std::find_if(parts.begin(), parts.end(),
                               [&](const auto &p) { return p.first == name; });
  if (it != parts.end())
  {
    it->second += seconds;
    return;
  }
  parts.emplace_back(std::string(name), seconds);
}

ServingBytesScope::ServingBytesScope(std::string_view name_)
  : name(std::string(name_) + " bytes (count)"), before(ServingHeapBytes()[0])
{
}

ServingBytesScope::~ServingBytesScope()
{
  ServingPartAdd(name, ServingHeapBytes()[0] - before);
}

std::string ServingPartsWords(MPI_Comm comm)
{
  ServingOwnPeakSample(true);
  auto &parts = ServingParts();
  if (OwnPeak &peak = ServingOwnPeak(); peak.on)
  {
    // PROTOTYPE (log; DESIGN-16): the batch's own high water BY STAGE: this rank's
    // largest sample since the last parts line (the stage's level) and the rise of its
    // own largest size: two counts in the words' own reductions; no value reads them.
    parts.emplace_back("a rank's largest current resident bytes since the last parts "
                       "line (count)",
                       peak.stage);
    parts.emplace_back("a rank's own high water's rise since the last parts line, "
                       "bytes (count)",
                       std::max(0.0, peak.stage - peak.before));
    parts.emplace_back("the ranks whose own high water rose by 1 MiB or more since the "
                       "last parts line (count)",
                       peak.stage - peak.before >= 1048576.0 ? 1.0 : 0.0);
    peak.before = std::max(peak.before, peak.stage);
    peak.stage = 0.0;
  }
  std::string names;  // the root's names, a line each
  for (const auto &[name, seconds] : parts)
  {
    names += name, names += '\n';
  }
  auto n = static_cast<std::int64_t>(Mpi::Root(comm) ? names.size() : 0);
  Mpi::Broadcast(1, &n, 0, comm);
  names.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, names.data(), 0, comm);
  std::vector<std::string> list;
  for (std::size_t at = 0; at < names.size();)
  {
    const std::size_t end = names.find('\n', at);
    list.push_back(names.substr(at, end - at));
    at = end + 1;
  }
  std::vector<double> most(list.size(), 0.0), sum(list.size(), 0.0);
  for (std::size_t k = 0; k < list.size(); k++)
  {
    const auto it = std::find_if(parts.begin(), parts.end(),
                                 [&](const auto &p) { return p.first == list[k]; });
    most[k] = sum[k] = (it != parts.end()) ? it->second : 0.0;
  }
  parts.clear();
  if (list.empty())
  {
    return {};
  }
  Mpi::GlobalMax(static_cast<int>(list.size()), most.data(), comm);
  Mpi::GlobalSum(static_cast<int>(list.size()), sum.data(), comm);
  std::string words;
  for (std::size_t k = 0; k < list.size(); k++)
  {
    // A name ending ' (count)' is a number of things a rank added, not seconds.
    words +=
        std::string_view(list[k]).ends_with(" (count)")
            ? fmt::format("{}{} {:.0f} on the rank with the most, {:.0f} in all",
                          k == 0 ? "" : "; ", list[k], most[k], sum[k])
            : fmt::format("{}{} {:.2f} s on the slowest rank, {:.2f} s on the mean "
                          "rank",
                          k == 0 ? "" : "; ", list[k], most[k], sum[k] / Mpi::Size(comm));
  }
  return words;
}

void PrintServingStageWithParts(MPI_Comm comm, std::string_view what,
                                std::chrono::steady_clock::time_point &lap)
{
  const std::string parts = ServingPartsWords(comm);  // collective: every rank is here
  PrintServingStage(comm,
                    parts.empty() ? std::string(what)
                                  : fmt::format("{} (its parts: {})", what, parts),
                    lap);
  lap = std::chrono::steady_clock::now();  // the line's own collectives are no stage's
}

void ServingLocatorParts(double scan, double calls, double answers, double rounds,
                         double sent, double received)
{
  ServingPartAdd("the point locator's candidate scans", scan);
  ServingPartAdd("the point locator's all-to-all calls", calls);
  ServingPartAdd("the point locator's answers", answers);
  ServingPartAdd("the point locator's exchange rounds (count)", rounds);
  ServingPartAdd("the point locator's queries sent (count)", sent);
  ServingPartAdd("the point locator's queries received (count)", received);
}

std::int64_t ChunkTriangleBudget(std::int64_t most, std::size_t parts,
                                 const ChunkBytes &bytes, double rank_bytes)
{
  const double a_triangle = bytes.once + bytes.a_part * static_cast<double>(parts);
  if (!(rank_bytes > 0.0) || !(a_triangle > 0.0) || most < 1)
  {
    return most;  // nothing measured: the settings' budget
  }
  const double n = std::floor(rank_bytes / a_triangle);
  return !(n >= 1.0)
             ? 1
             : ((n >= static_cast<double>(most)) ? most : static_cast<std::int64_t>(n));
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

namespace
{

// MemTotal and MemAvailable of /proc/meminfo in bytes ("MemTotal:  1557276460 kB"); 0
// for a key that is not read (no such file, no such line).
std::array<double, 2> ReadNodeMemory()
{
  std::array<double, 2> bytes = {0.0, 0.0};
  std::ifstream file("/proc/meminfo");
  std::string key, rest;
  double kilobytes = 0.0;
  while (file >> key >> kilobytes)
  {
    std::getline(file, rest);  // the unit
    if (key == "MemTotal:")
    {
      bytes[0] = 1024.0 * kilobytes;
    }
    else if (key == "MemAvailable:")
    {
      bytes[1] = 1024.0 * kilobytes;
    }
  }
  return bytes;
}

}  // namespace

NodeHeadroom GetNodeHeadroom(MPI_Comm comm)
{
  const auto [total, available] = ReadNodeMemory();
  // A node's ranks (the processes that share its memory): their resident sum and count.
  MPI_Comm node;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
  double sums[2] = {static_cast<double>(memory_reporting::GetCurrentMemory()), 1.0};
  Mpi::GlobalSum(2, sums, node);
  MPI_Comm_free(&node);
  double least[4] = {HeadroomBytes(total, sums[0], available), total, available, sums[0]};
  double most[2] = {sums[0], sums[1]};
  Mpi::GlobalMin(4, least, comm);
  Mpi::GlobalMax(2, most, comm);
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

// A defect raised on some ranks (an exception's text), told on every rank before the next
// collective: every rank throws with the texts gathered on the root (elsewhere the site).
void StopOnAnyRank(MPI_Comm comm, const std::string &local_error)
{
  bool failed = !local_error.empty();
  Mpi::GlobalOr(1, &failed, comm);
  if (!failed)
  {
    return;
  }
  const std::vector<char> mine(local_error.begin(), local_error.end());
  const auto all = Mpi::GatherLarge(mine, 0, comm);
  throw std::runtime_error(std::string("IDENTIFICATION v2 STOP in ") + kEnergiesSite +
                           ": " + std::string(all.begin(), all.end()));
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

// One chunk of a rank's applied placements (`members`, indices into `block`; empty on a
// rank with fewer chunks): located, walked and projected at every field part; per
// placement DRIVE, else per part its groups, amplitudes and energies. Collective.
void ServeChunk(mfem::ParMesh &mesh, const std::vector<ServedPlacement> &block,
                const std::vector<std::size_t> &members, const HeldEntries &held,
                std::span<const mfem::ParGridFunction *const> fields,
                std::span<const double> excitation, const ServingSettings &settings,
                const ChunkConsumer &consumer, std::vector<PlacementServing> &out)
{
  MPI_Comm comm = mesh.GetComm();
  std::vector<Placement> chunk;
  for (const std::size_t i : members)
  {
    Placement p =
        block[i].candidates.at(static_cast<std::size_t>(block[i].taken)).placement;
    p.owned_slots = block[i].sub_slots;
    chunk.push_back(std::move(p));
  }
  const auto part = [](std::string_view name, const auto &work)
  {
    const ServingPartTimer timer(name);
    return work();
  };
  const auto located =
      part("the walls located",
           [&]
           {
             return LocatePlacedWalls(mesh, chunk, held, settings.length_scale,
                                      settings.walk.delta_out);
           });
  const auto walked =
      part("the walk",
           [&] { return WalkPlacedWalls(mesh, chunk, held, located, settings.walk); });
  const auto loads =
      part("the loads and vertex values",
           [&] { return ProjectPlacedWalls(walked, chunk, held, fields, comm); });
  const auto values = part("the loads and vertex values",
                           [&] { return EvaluatePlacedVertices(located, fields, comm); });
  const auto products_started = std::chrono::steady_clock::now();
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
        // THE CONTACT CHECK (WR-R32): each readable piece's mean against its group's pooled
        // mean V_k over the wall's largest |phi - V_0|; beyond the bar CONDUCTORS.
        const auto at = std::span<const double>(values.at(f)).subspan(v0, nv);
        const std::vector<double> phi(at.begin(), at.end());
        const double v_ref = pf.groups.potential.empty()
                                 ? std::numeric_limits<double>::quiet_NaN()
                                 : pf.groups.potential[0];
        double scale = 0.0;  // NaN values (and no group) leave it: then 0, not read
        for (const double x : phi)
        {
          scale = std::max(scale, std::abs(x - v_ref));
        }
        pf.contact = ContactRunDeparture(pieces, std::span(&phi, 1),
                                         std::span(&pf.groups.potential, 1), scale);
        if (pf.contact > kContactRunBar)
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
  StopOnAnyRank(comm, error);
  ServingPartAdd(
      "the chunk's products",
      std::chrono::duration<double>(std::chrono::steady_clock::now() - products_started)
          .count());
  if (consumer)  // after the chunk's own records (WR-R7): nothing of the consumer's is
                 // overwritten
  {
    consumer(WalkedChunk{members, chunk, located, walked, held, out, false});
  }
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
    out.by = ServedBy::kRaw, out.word = (!built && not_built) ? "NOT-BUILT" : "STAMP";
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
}

std::vector<PlacementServing>
ServeStoredModels(mfem::ParMesh &mesh, std::vector<ServedPlacement> &block,
                  HeldEntries &held, const fs::path &store, const StoreIndex &index,
                  const StoreReadOptions &options,
                  std::span<const mfem::ParGridFunction *const> fields,
                  std::span<const double> excitation, const ServingSettings &settings,
                  const ChunkConsumer &consumer)
{
  MPI_Comm comm = mesh.GetComm();
  std::vector<PlacementServing> out(block.size());
  std::string error;
  try
  {
    if (excitation.size() != fields.size())
    {
      throw std::logic_error("one excitation potential a field part is needed");
    }
    const ServingPartTimer timer("the builds taken, read and prepared");
    for (std::size_t i = 0; i < block.size(); i++)
    {
      TakeStoredModel(block[i], held, store, index, options, settings.t_um, out[i]);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  StopOnAnyRank(comm, error);
  // The applied placements in consecutive chunks of the triangle budget.
  std::vector<std::vector<std::size_t>> chunks;
  std::int64_t in_chunk = 0;
  for (std::size_t i = 0; i < block.size(); i++)
  {
    if (out[i].by != ServedBy::kStoredModel)
    {
      continue;
    }
    const auto &c = block[i].candidates[static_cast<std::size_t>(block[i].taken)];
    const auto n = static_cast<std::int64_t>(
        held.builds.at(c.placement.build).stored.cells.size() / 3);
    if (chunks.empty() || (in_chunk > 0 && in_chunk + n > settings.triangle_budget))
    {
      chunks.emplace_back(), in_chunk = 0;
    }
    chunks.back().push_back(i), in_chunk += n;
    ServingPartAdd("the stored triangles applied (count)", static_cast<double>(n));
  }
  int calls = static_cast<int>(chunks.size());
  Mpi::GlobalMax(1, &calls, comm);
  ServingPartAdd("the walk's rounds (count)", static_cast<double>(calls));
  const std::vector<std::size_t> none;
  for (int k = 0; k < calls; k++)
  {
    const auto &members = (static_cast<std::size_t>(k) < chunks.size()) ? chunks[k] : none;
    ServeChunk(mesh, block, members, held, fields, excitation, settings, consumer, out);
  }
  if (consumer)  // THE LAST CALL (WR-R7): every rank, the whole block's records
  {
    const std::vector<Placement> no_placements;
    const LocatedWalls no_located;
    const WalkedWalls no_walked;
    consumer(WalkedChunk{none, no_placements, no_located, no_walked, held, out, true});
  }
  return out;
}

}  // namespace palace::identv2
