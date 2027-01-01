// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2servingcells.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2elementimage.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2servingdevice.hpp"
#include "utils/communication.hpp"
#include "utils/labels.hpp"

namespace palace::identv2
{

namespace
{

[[noreturn]] void TableDefect(const std::string &what)
{
  throw std::logic_error("IDENTIFICATION v2 the cells' class table: " + what);
}

// One array from the root to every rank, its length first (bit for bit).
template <typename T>
void BroadcastArray(std::vector<T> &v, MPI_Comm comm)
{
  std::int64_t n = static_cast<std::int64_t>(v.size());
  Mpi::Broadcast(1, &n, 0, comm);
  v.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, v.data(), 0, comm);
}

// A vector's bytes: its capacity times its element's size.
template <typename T>
double VectorBytes(const std::vector<T> &v)
{
  return static_cast<double>(v.capacity() * sizeof(T));
}

// A holders' line: each (name, this rank's bytes) as the least, the most and the sum over
// the ranks (integers below 2^53: exact in any order). Collective; the same words on every
// rank.
std::string HoldersLine(MPI_Comm comm, const std::string &what,
                        const std::vector<std::pair<std::string, double>> &parts)
{
  const auto n = static_cast<int>(parts.size());
  std::vector<double> least, most, all;
  for (const auto &part : parts)
  {
    least.push_back(part.second), most.push_back(part.second), all.push_back(part.second);
  }
  Mpi::GlobalMin(n, least.data(), comm);
  Mpi::GlobalMax(n, most.data(), comm);
  Mpi::GlobalSum(n, all.data(), comm);
  std::string line = "Identification v2 serving, " + what +
                     " (bytes a rank: the least / the most / in all over the ranks; a log "
                     "line only):";
  for (std::size_t i = 0; i < parts.size(); i++)
  {
    line += fmt::format("{} {} {:.0f} / {:.0f} / {:.0f}", (i == 0) ? "" : ";",
                        parts[i].first, least[i], most[i], all[i]);
  }
  return line;
}

bool SectionCause(ServedBy by)
{
  return by != ServedBy::kStoredModel && by != ServedBy::kRaw;
}

// The batch's candidate grid (SurfaceCells::grid): whole for pieces_for null; else over the
// cell blocks of this process's keys (each a query Near(x, R + delta)), `wanted` the device
// cut's segments (AddDeviceKeyBlocks).
owners::SegmentGrid BatchSegmentGrid(const SurfaceCells &cells,
                                     const mfem::ParMesh *pieces_for,
                                     std::span<const Point3> port_points,
                                     std::vector<std::uint8_t> &wanted)
{
  const owners::OwnerGeometry &g = cells.geometry.g;
  if (pieces_for == nullptr)
  {
    return owners::SegmentGrid(g.segments, g.R);
  }
  const owners::OwnerCellsResult &res = cells.result;
  if (res.sample_off.size() != cells.boundary_elements.size() + 1 ||
      res.frame_off.size() != res.sample_off.size())
  {
    throw std::logic_error("the cut's offsets are not its elements'");
  }
  const double reach = g.R + g.delta;
  owners::CellBlocks blocks(g.R, owners::CellBlocks::SideFor(reach, g.R));
  for (std::size_t k = 0; k + 1 < res.sample_off.size(); k++)
  {
    const auto f0 = static_cast<std::size_t>(res.frame_off[k]);
    const auto i0 = static_cast<std::size_t>(res.sample_off[k]),
               i1 = static_cast<std::size_t>(res.sample_off[k + 1]);
    if (i1 < i0 || i1 > res.samples.size())
    {
      throw std::logic_error("the cut's sample offsets are not its samples'");
    }
    if (i1 == i0)
    {
      continue;  // an element of no sample: no key
    }
    const double inf = std::numeric_limits<double>::infinity();
    Point3 lo{inf, inf, inf}, hi{-inf, -inf, -inf};
    for (auto i = i0; i < i1; i++)  // the point a ledger keys (ServingCellLedgers)
    {
      const owners::OwnedSample &q = res.samples[i];
      const auto t = f0 + static_cast<std::size_t>(q.triangle);
      if (q.triangle < 0 || t >= res.frames.size())
      {
        throw std::logic_error("a sample's triangle is not one of its element's frames");
      }
      const Point3 x = owners::FromFace(res.frames[t], q.x);
      for (std::size_t d = 0; d < 3; d++)
      {
        lo[d] = std::min(lo[d], x[d]), hi[d] = std::max(hi[d], x[d]);
      }
    }
    blocks.Add(lo, hi, reach);
  }
  wanted = AddDeviceKeyBlocks(g, *pieces_for, blocks);
  for (const Point3 &x : port_points)
  {
    blocks.Add(x, x, reach);
  }
  return owners::SegmentGrid(g.segments, g.R, std::move(blocks));
}

// THE SEGMENTS A PROCESS'S LATER QUERIES READ, the rest dropped: those its grid's entries
// name and the device cut's `wanted`, closed by owner (each segment of an owner one of them
// is on: CoverCuts cuts a cover at the nearest of all its owner's segments), in increasing
// order, their numbers in segment_global and the grid's entries renumbered to their
// positions: every list, order and tie of segments a key, piece or site reads is the
// whole's; segment_scale the whole list's DeviceSegmentsScale in `dim` (the device cut's
// scale).
void KeepSegmentsOfReach(SurfaceCells &cells, const std::vector<std::uint8_t> &wanted,
                         int dim)
{
  owners::OwnerGeometry &g = cells.geometry.g;
  std::vector<std::uint8_t> kept_owner(cells.geometry.row.size(), 0);
  if (wanted.size() != g.segments.size() || !cells.geometry.segment_global.empty() ||
      g.segments.size() >
          static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
  {
    throw std::logic_error("the device cut's segments are not the geometry's");
  }
  const auto owner = [&](std::size_t s) -> std::uint8_t &
  {
    const std::int32_t o = g.segments[s].owner;
    if (o < 0 || static_cast<std::size_t>(o) >= kept_owner.size())
    {
      throw std::logic_error(fmt::format("segment {} of owner {}", s, o));
    }
    return kept_owner[static_cast<std::size_t>(o)];
  };
  for (const std::int32_t s : cells.grid.Segments())
  {
    owner(static_cast<std::size_t>(s)) = 1;
  }
  // Implied by the grid's loop, said as the set is defined: AddDeviceKeyBlocks adds each
  // wanted segment's box, widened by R + delta, to the blocks the grid holds, so every
  // wanted segment has an entry there.
  for (std::size_t s = 0; s < wanted.size(); s++)
  {
    owner(s) = (wanted[s] != 0) ? 1 : owner(s);
  }
  std::vector<owners::OwnerSegment> segments;
  std::vector<std::int32_t> global;
  for (std::size_t s = 0; s < g.segments.size(); s++)
  {
    if (owner(s) != 0)
    {
      segments.push_back(g.segments[s]), global.push_back(static_cast<std::int32_t>(s));
    }
  }
  cells.grid.Renumber(global);
  cells.geometry.segment_scale = DeviceSegmentsScale(g, dim);  // the whole list's
  segments.shrink_to_fit(), global.shrink_to_fit();
  g.segments = std::move(segments);
  cells.geometry.segment_global = std::move(global);
}

}  // namespace

SurfaceCells CutSurfaceCells(MPI_Comm comm, const mfem::ParMesh &mesh,
                             std::vector<owners::TargetEntry> entries, int D,
                             double nm_per_unit,
                             const owners::OwnerCellsRootInput *root_input,
                             const mfem::ParMesh *pieces_for,
                             std::span<const Point3> port_points)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R25 (A))
  SurfaceCells out;
  out.entries = std::move(entries);
  std::string local_error;
  try
  {
    out.geometry = owners::BroadcastOwnerGeometry(comm, root_input, nm_per_unit);
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  StopOnAnyRank(comm, local_error);
  if (!out.geometry.stop.ok)  // broadcast: the same on every rank
  {
    throw std::runtime_error("IDENTIFICATION v2 STOP " + out.geometry.stop.stop + ": " +
                             out.geometry.stop.message);
  }
  std::vector<owners::TargetElement> elements;
  try
  {
    elements = owners::LocalTargetElements(mesh, out.entries, out.geometry.g.delta);
    for (const auto &t : elements)
    {
      out.boundary_elements.push_back(t.boundary_element);
    }
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  StopOnAnyRank(comm, local_error);
  try  // a throw on the root after the cut's last collective is told by StopOnAnyRank
  {
    out.result = owners::RunOwnerCells(comm, out.entries, elements, out.geometry,
                                       owners::MfemPieceRules(D), {}, nullptr, root_input);
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  StopOnAnyRank(comm, local_error);
  if (!out.result.stop.ok)  // OWNER-CELLS-DEFECT: set on every rank alike
  {
    throw std::runtime_error("IDENTIFICATION v2 STOP " + out.result.stop.stop + ": " +
                             out.result.stop.message);
  }
  try  // the batch's one candidate grid, formed with the cut
  {
    // The cut's lists held to the last ledger at their own size (appended with no reserve):
    // their spare capacity freed, not a value moved.
    out.boundary_elements.shrink_to_fit(), out.result.samples.shrink_to_fit();
    out.result.frames.shrink_to_fit(), out.result.roots.shrink_to_fit();
    out.result.sample_off.shrink_to_fit(), out.result.frame_off.shrink_to_fit();
    std::vector<std::uint8_t> wanted;
    out.grid = BatchSegmentGrid(out, pieces_for, port_points, wanted);
    if (pieces_for != nullptr)  // a process's own grid: the segments it reads alone kept
    {
      KeepSegmentsOfReach(out, wanted, pieces_for->SpaceDimension());
      out.geometry.segments_cut_for = pieces_for;
    }
  }
  catch (const std::exception &err)
  {
    local_error = std::string("the batch's candidate grid: ") + err.what();
  }
  StopOnAnyRank(comm, local_error);
  PrintServingStage(comm, "the surface cells cut", started);
  Mpi::Print(comm, "{}\n", CutHoldersLine(comm, out));
  return out;
}

std::string CutHoldersLine(MPI_Comm comm, const SurfaceCells &cells)
{
  const owners::OwnerGeometry &g = cells.geometry.g;
  double chains = VectorBytes(g.chains);
  for (const owners::KeptChain &c : g.chains)
  {
    chains += VectorBytes(c.x) + VectorBytes(c.xi) + VectorBytes(c.n_metal);
  }
  const owners::BroadcastGeometry &b = cells.geometry;
  const owners::OwnerCellsResult &res = cells.result;
  return HoldersLine(
      comm, "the surface cells cut's holders",
      {{"the owner geometry's segments", VectorBytes(g.segments)},
       {"its chains", chains},
       {"its keys", VectorBytes(g.keys)},
       {"its owner rows", VectorBytes(b.row) + VectorBytes(b.tier) + VectorBytes(b.raw)},
       {"the samples", VectorBytes(res.samples)},
       {"their frames, roots and offsets",
        VectorBytes(res.frames) + VectorBytes(res.roots) + VectorBytes(res.sample_off) +
            VectorBytes(res.frame_off)},
       {"the boundary elements", VectorBytes(cells.boundary_elements)},
       {"the candidate grid", static_cast<double>(cells.grid.HeldBytes())}});
}

void ReleaseCutSamples(SurfaceCells &cells)
{
  owners::OwnerCellsResult &res = cells.result;
  decltype(res.samples)().swap(res.samples), decltype(res.frames)().swap(res.frames);
  decltype(res.roots)().swap(res.roots), decltype(res.sample_off)().swap(res.sample_off);
  decltype(res.frame_off)().swap(res.frame_off);
  cells.samples_released = true;
}

namespace
{

// A TABLE'S RECORDS: every record of `served` (field < 0) or field `field`'s alone, then
// each read as part 0 of its part word (index: their positions in the whole list).
struct TableRecords
{
  const ServedEnergies &served;
  std::int32_t field = -1;
  std::vector<std::int64_t> index;
  std::size_t Count() const { return (field < 0) ? served.records.size() : index.size(); }
  const ServedRecord &At(std::size_t k) const
  {
    return served.records[(field < 0) ? k : static_cast<std::size_t>(index[k])];
  }
};

TableRecords RecordsOf(const ServedEnergies &served, std::int32_t field)
{
  TableRecords out{served, field, {}};
  for (std::size_t k = 0; field >= 0 && k < served.records.size(); k++)
  {
    (served.records[k].record.field.field == field) ? out.index.push_back(std::int64_t(k))
                                                    : void();
  }
  return out;
}

// The record columns owner_record and run_record: each record at its owner's or its run's
// row of its part (CellClassTableOf's loop; a defect names a record by its count in R).
void RecordColumns(const TableRecords &R, std::size_t no, std::size_t nr, std::size_t P,
                   CellClassTable &t)
{
  t.owner_record.assign(no * P, -1);
  t.run_record.assign(nr * P, -1);
  for (std::size_t k = 0; k < R.Count(); k++)
  {
    const ServedRecord &s = R.At(k);
    const FieldPart fp = (R.field < 0) ? s.record.field : FieldPart{0, s.record.field.part};
    // Its part: 0 (one field part) or a Maxwell field's whole.
    if (fp.field < 0 || static_cast<std::size_t>(fp.field) >= P ||
        (fp.part != 0 && fp.part != kFieldPartWhole))
    {
      TableDefect(fmt::format("record {}: its part ({}, {}) is not one of the run's {}", k,
                              fp.field, fp.part, P));
    }
    const auto f = static_cast<std::size_t>(fp.field);
    const bool own = s.run < 0;
    const std::int64_t i = own ? s.record.owner : s.run;
    if (i < 0 || static_cast<std::size_t>(i) >= (own ? no : nr))
    {
      TableDefect(fmt::format("record {}: its {} {} is not one of the hand-over's", k,
                              own ? "owner" : "run", i));
    }
    std::int64_t &at =
        (own ? t.owner_record : t.run_record)[static_cast<std::size_t>(i) * P + f];
    if (at != -1)
    {
      TableDefect(fmt::format("records {} and {} of one {} at part {}", at, k,
                              own ? "owner" : "run", f));
    }
    at = static_cast<std::int64_t>(k);
  }
}

// The column owner_record_by (after owner_cover): each owner's record's cause at each part,
// none: the plan's (CellClassTableOf's loop).
void OwnerRecordBy(const TableRecords &R, const ServingPlan &plan, std::size_t no,
                   std::size_t P, CellClassTable &t)
{
  t.owner_record_by.clear();
  for (std::size_t o = 0; o < no; o++)
  {
    for (std::size_t f = 0; f < P; f++)
    {
      const std::int64_t k = t.owner_record[o * P + f];
      const ServedBy by =
          (k >= 0) ? R.At(static_cast<std::size_t>(k)).record.by : plan.owner_by[o];
      if (by == ServedBy::kStoredModel && (k < 0 || t.owner_cover[o] < 0))
      {
        TableDefect(fmt::format("owner {} served by its stored model at part {} without "
                                "its record or its cover",
                                o, f));
      }
      t.owner_record_by.push_back(static_cast<std::uint8_t>(by));
    }
  }
}

// The column run_served: each run's record at each part is served (an empty word, a cause
// not kRaw); then, for one field's records, the record columns' positions made the whole
// list's (CellClassTableOf's loop; the indices' map of a field's own list).
void RunServed(const TableRecords &R, std::size_t nr, std::size_t P, CellClassTable &t)
{
  t.run_served.assign(nr * P, 0);
  for (std::size_t r = 0; r < nr; r++)
  {
    for (std::size_t f = 0; f < P; f++)
    {
      const std::int64_t k = t.run_record[r * P + f];
      const OwnerRecord *o = (k >= 0) ? &R.At(std::size_t(k)).record : nullptr;
      t.run_served[r * P + f] = (o && o->word.empty() && o->by != ServedBy::kRaw) ? 1 : 0;
    }
  }
}

void WholeListIndices(const TableRecords &R, CellClassTable &t)
{
  for (auto *v : {&t.owner_record, &t.run_record})
  {
    for (std::size_t i = 0; R.field >= 0 && i < v->size(); i++)
    {
      const std::int64_t k = (*v)[i];
      (*v)[i] = (k >= 0) ? R.index.at(static_cast<std::size_t>(k)) : k;
    }
  }
}

// CellClassTableOf's one body: every record (field < 0) or field `field`'s alone.
CellClassTable ClassTableOf(const HandOver &handover, const HandedStations &stations,
                            const ServingPlan &plan, const ServedEnergies &served,
                            std::size_t parts, std::int32_t field)
{
  const std::size_t no = handover.owners.size(), nr = handover.runs.size(), P = parts;
  if (plan.owner_by.size() != no)
  {
    TableDefect(fmt::format("the plan's {} owners are not the hand-over's {}",
                            plan.owner_by.size(), no));
  }
  const TableRecords R = RecordsOf(served, field);
  // The labels' ranges (counts formed in double, tested against the label's type).
  if (static_cast<double>(no) > static_cast<double>(kClassOwnersMax) ||
      static_cast<double>(nr) > static_cast<double>(kClassRunsMax) ||
      static_cast<double>(R.Count()) >
          static_cast<double>(std::numeric_limits<std::int32_t>::max()))
  {
    TableDefect("more owners, runs or records than the classes' labels hold");
  }
  CellClassTable t;
  t.parts = static_cast<std::int64_t>(P);
  RecordColumns(R, no, nr, P, t);
  t.owner_cover.assign(no, -1);
  for (std::size_t i = 0; i < served.covers.size(); i++)
  {
    const std::int64_t o = served.covers[i].placement.owner;
    if (o < 0 || static_cast<std::size_t>(o) >= no ||
        t.owner_cover[static_cast<std::size_t>(o)] != -1)
    {
      TableDefect(fmt::format("cover {}: its owner {} is not one owner's", i, o));
    }
    t.owner_cover[static_cast<std::size_t>(o)] = static_cast<std::int64_t>(i);
  }
  t.covers = served.covers;
  for (std::size_t o = 0; o < no; o++)
  {
    t.owner_by.push_back(static_cast<std::uint8_t>(plan.owner_by[o]));
  }
  OwnerRecordBy(R, plan, no, P, t);
  // Per run its chain (that of the handed stations whose cells it holds) and its stretch's
  // last run (the largest s_hi of its (claim kind, stretch)).
  std::map<std::pair<std::uint8_t, std::int32_t>, std::vector<std::size_t>> runs_of;
  for (std::size_t r = 0; r < nr; r++)
  {
    runs_of[{handover.runs[r].claim_kind, handover.runs[r].stretch}].push_back(r);
  }
  t.run_chain.assign(nr, -1);
  t.run_closed.assign(nr, 0);
  for (const auto &[key, runs] : runs_of)
  {
    const auto last =
        std::max_element(runs.begin(), runs.end(), [&](auto a, auto b)
                         { return handover.runs[a].s_hi < handover.runs[b].s_hi; });
    t.run_closed[*last] = 1;
  }
  const LookupStations &L = stations.stations;
  const std::size_t ns = L.claim_kind.size();
  if (L.stretch.size() != ns || L.s_lo.size() != ns || L.s_hi.size() != ns ||
      stations.chain.size() != ns)
  {
    TableDefect("the handed stations' columns differ in length");
  }
  for (std::size_t i = 0; i < ns; i++)
  {
    const auto it = runs_of.find({L.claim_kind[i], L.stretch[i]});
    for (const std::size_t r :
         (it == runs_of.end()) ? std::vector<std::size_t>{} : it->second)
    {
      const StationRun &run = handover.runs[r];
      if (run.s_lo <= L.s_lo[i] && L.s_hi[i] <= run.s_hi)
      {
        if (t.run_chain[r] >= 0 && t.run_chain[r] != stations.chain[i])
        {
          TableDefect(fmt::format("run {}: its stations lie on two chains", r));
        }
        t.run_chain[r] = stations.chain[i];
        break;
      }
    }
  }
  // Per run its word (RunCauseOf, its holders as the plan reads them) and per part whether
  // its record is served.
  std::vector<std::vector<std::int64_t>> holders(nr);
  for (std::size_t o = 0; o < no; o++)
  {
    for (auto k = handover.owner_runs_off.at(o); k < handover.owner_runs_off.at(o + 1); k++)
    {
      const std::int64_t r = handover.owner_runs.at(static_cast<std::size_t>(k));
      holders.at(static_cast<std::size_t>(r)).push_back(static_cast<std::int64_t>(o));
    }
  }
  for (std::size_t r = 0; r < nr; r++)
  {
    t.run_word.push_back(
        RunCauseOf(handover.runs[r], holders[r], plan.owner_by, plan.owner_word).word);
  }
  RunServed(R, nr, P, t);
  // Per run its raw sub-intervals (WR-R9; ServedRun's shares of its stretch times its span,
  // the last end the span itself; at most one served run a run).
  std::vector<const ServedRun *> raw_of(nr, nullptr);
  for (const ServedRun &run : served.runs)
  {
    if (run.run < 0 || static_cast<std::size_t>(run.run) >= nr ||
        raw_of[static_cast<std::size_t>(run.run)] != nullptr)
    {
      TableDefect(fmt::format("the served run {} is not one run's", run.run));
    }
    raw_of[static_cast<std::size_t>(run.run)] = &run;
  }
  // Per run its [s_lo, s_hi) in P4's kept arclength: the hand-over's are in the station
  // file's unit (x its length_scale, mesh units per identification unit).
  if (!(stations.length_scale > 0.0) || !std::isfinite(stations.length_scale))
  {
    TableDefect("the handed stations' length scale is not positive and finite");
  }
  for (std::size_t r = 0; r < nr; r++)
  {
    t.run_s.push_back(handover.runs[r].s_lo / stations.length_scale);
    t.run_s.push_back(handover.runs[r].s_hi / stations.length_scale);
  }
  t.run_raw_off.push_back(0);
  for (std::size_t r = 0; r < nr; r++)
  {
    const double span = t.run_s[2 * r + 1] - t.run_s[2 * r];
    for (std::size_t i = 0; raw_of[r] && i < raw_of[r]->raw_intervals.size(); i++)
    {
      for (const double share : raw_of[r]->raw_intervals[i])
      {
        t.run_raw.push_back(share * span);  // a share 1 gives the span itself
      }
    }
    t.run_raw_off.push_back(static_cast<std::int64_t>(t.run_raw.size() / 2));
  }
  // Per run its sub-intervals' ends (W4d; ServedRun's ends times its span).
  t.run_end_off.push_back(0);
  for (std::size_t r = 0; r < nr; r++)
  {
    const double span = t.run_s[2 * r + 1] - t.run_s[2 * r];
    for (std::size_t i = 0; raw_of[r] && i < raw_of[r]->ends.size(); i++)
    {
      t.run_end.push_back(raw_of[r]->ends[i] * span);  // a share 1 gives the span itself
    }
    t.run_end_off.push_back(static_cast<std::int64_t>(t.run_end.size()));
  }
  WholeListIndices(R, t);
  return t;
}

}  // namespace

CellClassTable CellClassTableOf(const HandOver &handover, const HandedStations &stations,
                                const ServingPlan &plan, const ServedEnergies &served,
                                std::size_t parts)
{
  return ClassTableOf(handover, stations, plan, served, parts, -1);
}

CellClassTable CellClassTableOfField(const HandOver &handover,
                                     const HandedStations &stations,
                                     const ServingPlan &plan, const ServedEnergies &served,
                                     std::int32_t field)
{
  if (field < 0)
  {
    throw std::invalid_argument("CellClassTableOfField: a negative field");
  }
  return ClassTableOf(handover, stations, plan, served, 1, field);
}

void SetCellClassTableField(const ServingPlan &plan, const ServedEnergies &served,
                            std::int32_t field, CellClassTable &table)
{
  const std::size_t no = table.owner_by.size(), nr = table.run_chain.size();
  if (field < 0 || table.parts != 1 || plan.owner_by.size() != no ||
      table.owner_cover.size() != no)
  {
    throw std::logic_error("SetCellClassTableField: not a table of one field part of this "
                           "plan's owners");
  }
  const TableRecords R = RecordsOf(served, field);
  if (static_cast<double>(R.Count()) >
      static_cast<double>(std::numeric_limits<std::int32_t>::max()))
  {
    TableDefect("more owners, runs or records than the classes' labels hold");
  }
  RecordColumns(R, no, nr, 1, table);  // the loops of ClassTableOf, in its order
  OwnerRecordBy(R, plan, no, 1, table);
  RunServed(R, nr, 1, table);
  WholeListIndices(R, table);
}

void BroadcastCellClassRecords(MPI_Comm comm, CellClassTable &table)
{
  Mpi::Broadcast(1, &table.parts, 0, comm);
  BroadcastArray(table.owner_record_by, comm);
  BroadcastArray(table.owner_record, comm);
  BroadcastArray(table.run_record, comm);
  BroadcastArray(table.run_served, comm);
}

void BroadcastCellClassTable(MPI_Comm comm, CellClassTable &table)
{
  Mpi::Broadcast(1, &table.parts, 0, comm);
  BroadcastArray(table.owner_by, comm);
  BroadcastArray(table.owner_record_by, comm);
  BroadcastArray(table.owner_record, comm);
  BroadcastArray(table.owner_cover, comm);
  BroadcastArray(table.run_record, comm);
  BroadcastArray(table.run_chain, comm);
  BroadcastArray(table.run_closed, comm);
  BroadcastArray(table.run_served, comm);
  BroadcastArray(table.run_raw_off, comm);
  BroadcastArray(table.run_raw, comm);
  BroadcastArray(table.run_end_off, comm);
  BroadcastArray(table.run_end, comm);
  BroadcastArray(table.run_s, comm);
  // The runs' words stay on the root: their one reader (CellClassWord, the root's totals)
  // runs there; another rank's list is empty.
  if (!Mpi::Root(comm))
  {
    table.run_word.clear();
  }
  const std::string packed = Mpi::Root(comm) ? PackServedCovers(table.covers) : "";
  std::vector<char> bytes(packed.begin(), packed.end());
  BroadcastArray(bytes, comm);
  if (!Mpi::Root(comm))
  {
    table.covers = UnpackServedCovers(std::string_view(bytes.data(), bytes.size()));
  }
}

CellClassifier::CellClassifier(const owners::BroadcastGeometry &geometry,
                               const owners::SegmentGrid &grid, const CellClassTable &table,
                               const RouteHandOver &handover,
                               std::span<const std::int64_t> owner_row, double to_um)
  : geometry(geometry), table(table), handover(handover), grid(grid), to_um(to_um)
{
  const std::size_t no = handover.OwnerCount(), nr = handover.RunCount();
  const auto P = static_cast<std::size_t>(table.parts);
  if (owner_row.size() != no || table.owner_by.size() != no ||
      table.owner_record.size() != no * P || table.owner_record_by.size() != no * P ||
      table.owner_cover.size() != no || table.run_record.size() != nr * P ||
      table.run_chain.size() != nr || table.run_closed.size() != nr ||
      table.run_s.size() != 2 * nr || handover.OwnerRunsOff().size() != no + 1 ||
      geometry.row.size() != geometry.tier.size())
  {
    throw std::logic_error("IDENTIFICATION v2 the cells' classifier: the class table, "
                           "the hand-over and the owner rows differ in their counts");
  }
  for (std::size_t h = 0; h < no; h++)
  {
    if (!owner_of_row.emplace(owner_row[h], static_cast<std::int64_t>(h)).second)
    {
      throw std::logic_error("IDENTIFICATION v2 the cells' classifier: an owner row twice");
    }
  }
  for (std::size_t r = 0; r < nr; r++)
  {
    if (handover.RunClaimKind(r) == 0 && table.run_chain[r] >= 0)
    {
      home_runs[table.run_chain[r]].push_back(static_cast<std::int64_t>(r));
    }
  }
  for (const std::int64_t r : handover.OwnerRuns())
  {
    if (r < 0 || static_cast<std::size_t>(r) >= nr)
    {
      throw std::logic_error("IDENTIFICATION v2 the cells' classifier: an owner's run is "
                             "not one of the hand-over's");
    }
  }
}

bool RunCells::Holds(double s, double lo, double hi, bool chain_closed, double length,
                     bool closed_end)
{
  if (!chain_closed)
  {
    return s >= lo && (s < hi || (closed_end && s == hi));
  }
  const double d = owners::NonNegativeRemainder(s - lo, length), w = hi - lo;
  return d < w || (closed_end && d == w);
}

RunCells::RunCells(std::vector<double> lo_, std::vector<double> hi_,
                   std::vector<std::uint8_t> closed_, bool chain_closed_, double length_)
  : lo(std::move(lo_)), hi(std::move(hi_)), closed(std::move(closed_)),
    chain_closed(chain_closed_), length(length_)
{
  const std::size_t n = lo.size();
  if (hi.size() != n || closed.size() != n)
  {
    throw std::logic_error("IDENTIFICATION v2 the runs' cells: not one span and one flag "
                           "a run");
  }
  if (n == 0 || n > (std::size_t(1) << 24) ||
      (chain_closed && !(std::isfinite(length) && length > 0.0)))
  {
    return;  // walked
  }
  const double inf = std::numeric_limits<double>::infinity();
  double least = inf, most = -inf;
  std::size_t placed = 0;  // the runs that can hold a foot
  for (std::size_t p = 0; p < n; p++)
  {
    if (!std::isfinite(lo[p]) || !std::isfinite(hi[p]) ||
        (chain_closed &&
         (std::abs(lo[p]) > 4.0 * length || std::abs(hi[p]) > 4.0 * length)))
    {
      return;  // walked
    }
    if (hi[p] - lo[p] >= 0.0)  // else it holds no foot (an open chain: lo <= s <= hi; a
    {                          // closed one: the folded offset is never below zero)
      least = std::min(least, lo[p]), most = std::max(most, hi[p]);
      placed++;
    }
  }
  cells = std::max<std::size_t>(placed, 1);
  start = chain_closed ? 0.0 : least, stop = chain_closed ? length : most;
  width = (placed == 0) ? 0.0 : (stop - start) / static_cast<double>(cells);
  if (!(std::isfinite(width) && width > 0.0))
  {
    cells = 1, width = 0.0;  // one cell holds every run
  }
  // A run's cells: [first, first + count) (a closed chain: on the circle, from the cell
  // before lo's to the cell after hi's: a cell is at least 2^-24 of the length (at most
  // 2^24 runs), far wider than the fold's rounding (a few ulp of eight lengths), so a foot
  // the run holds, folded, lies in the run's cells or in the one beyond an end).
  const auto span = [&](std::size_t p, std::size_t &first, std::size_t &count)
  {
    first = 0, count = (hi[p] - lo[p] >= 0.0) ? 1 : 0;
    if (count == 0 || cells == 1)
    {
      return;
    }
    if (!chain_closed)
    {
      first = Cell(lo[p]), count = Cell(hi[p]) - first + 1;  // Cell: non-decreasing
      return;
    }
    const double reach = (hi[p] - lo[p]) / width;  // in cells
    const bool all = !(reach < static_cast<double>(cells) - 4.0);
    first =
        all ? 0 : (Cell(owners::NonNegativeRemainder(lo[p], length)) + cells - 1) % cells;
    count = all ? cells : static_cast<std::size_t>(std::floor(reach)) + 4;  // + its ends
  };
  std::size_t all = 0;  // the registrations: bounded before any cell is touched
  for (std::size_t p = 0, first = 0, count = 0; p < n; p++)
  {
    span(p, first, count);
    all += count;
    if (all > 32 * n + 1024)
    {
      return;  // walked
    }
  }
  off.assign(cells + 1, 0);
  for (std::size_t p = 0, first = 0, count = 0; p < n; p++)
  {
    span(p, first, count);
    for (std::size_t j = 0; j < count; j++)
    {
      off[(first + j) % cells + 1]++;
    }
  }
  for (std::size_t c = 0; c < cells; c++)
  {
    off[c + 1] += off[c];
  }
  at.assign(all, 0);
  std::vector<std::int32_t> next(off.begin(), off.end() - 1);
  for (std::size_t p = 0, first = 0, count = 0; p < n; p++)  // the list's order in a cell
  {
    span(p, first, count);
    for (std::size_t j = 0; j < count; j++)
    {
      at[static_cast<std::size_t>(next[(first + j) % cells]++)] =
          static_cast<std::int32_t>(p);
    }
  }
  walk = false;
}

std::size_t RunCells::Cell(double x) const
{
  if (cells == 1)
  {
    return 0;
  }
  const double c = std::floor((x - start) / width);
  return (c >= static_cast<double>(cells)) ? cells - 1
                                           : static_cast<std::size_t>(std::max(c, 0.0));
}

std::int64_t RunCells::Walk(double s) const
{
  for (const bool closed_end : {false, true})
  {
    for (std::size_t p = 0; p < lo.size(); p++)
    {
      if ((!closed_end || closed[p] != 0) &&
          Holds(s, lo[p], hi[p], chain_closed, length, closed_end))
      {
        return static_cast<std::int64_t>(p);
      }
    }
  }
  return -1;
}

std::int64_t RunCells::First(double s) const
{
  if (walk || (chain_closed && !(std::abs(s) <= 4.0 * length)))
  {
    return Walk(s);
  }
  if (!chain_closed && !(s >= start && s <= stop))  // every holder lies in [start, stop]
  {
    return -1;
  }
  const std::size_t c = Cell(chain_closed ? owners::NonNegativeRemainder(s, length) : s);
  for (const bool closed_end : {false, true})
  {
    for (auto i = off[c]; i < off[c + 1]; i++)
    {
      const auto p = static_cast<std::size_t>(at[static_cast<std::size_t>(i)]);
      if ((!closed_end || closed[p] != 0) &&
          Holds(s, lo[p], hi[p], chain_closed, length, closed_end))
      {
        return static_cast<std::int64_t>(p);
      }
    }
  }
  return -1;
}

std::size_t RunCells::HeldBytes() const
{
  return sizeof(double) * (lo.capacity() + hi.capacity()) + closed.capacity() +
         sizeof(std::int32_t) * (off.capacity() + at.capacity());
}

std::array<std::size_t, 2> CellClassifier::HeldBytes() const
{
  constexpr std::size_t node = 4 * sizeof(void *);  // a map node's colour and three links
  std::size_t maps =
      owner_of_row.size() * (node + sizeof(decltype(owner_of_row)::value_type));
  for (const auto &[chain, runs] : home_runs)
  {
    maps += node + sizeof(decltype(home_runs)::value_type) +
            sizeof(std::int64_t) * runs.capacity();
  }
  std::size_t lists = 0;
  for (const auto &[name, list] : run_lists)
  {
    lists += node + sizeof(decltype(run_lists)::value_type) +
             sizeof(std::int64_t) * list.run.capacity() + list.cells.HeldBytes();
  }
  return {maps, lists};
}

std::int64_t CellClassifier::RunHolding(std::span<const std::int64_t> runs,
                                        const owners::Foot &foot, std::int64_t list) const
{
  if (foot.chain < 0 || static_cast<std::size_t>(foot.chain) >= geometry.g.chains.size())
  {
    return -1;
  }
  const owners::KeptChain &chain = geometry.g.chains[static_cast<std::size_t>(foot.chain)];
  if (runs.size() >= kRunCellsLeast)  // the list's runs on the foot's chain, by their cells
  {
    const std::pair<std::int64_t, std::int32_t> name{list, foot.chain};
    auto it = run_lists.find(name);
    it = (it != run_lists.end())
             ? it
             : run_lists.emplace(name, RunListOf(runs, foot.chain)).first;
    const std::int64_t p = it->second.cells.First(foot.s);
    return (p < 0) ? -1 : it->second.run[static_cast<std::size_t>(p)];
  }
  const auto holds = [&](std::size_t ru, bool closed_end)
  {
    return RunCells::Holds(foot.s, table.run_s[2 * ru], table.run_s[2 * ru + 1],
                           chain.closed, chain.length, closed_end);
  };
  for (const bool closed_end : {false, true})
  {
    for (const std::int64_t r : runs)
    {
      const auto ru = static_cast<std::size_t>(r);
      if (table.run_chain[ru] == foot.chain && (!closed_end || table.run_closed[ru] != 0) &&
          holds(ru, closed_end))
      {
        return r;
      }
    }
  }
  return -1;
}

CellClassifier::RunList CellClassifier::RunListOf(std::span<const std::int64_t> runs,
                                                  std::int32_t c) const
{
  RunList out{{}, RunCells({}, {}, {}, false, 0.0)};
  std::vector<double> lo, hi;
  std::vector<std::uint8_t> closed;
  for (const std::int64_t r : runs)  // the list's order: Walk's
  {
    const auto ru = static_cast<std::size_t>(r);
    if (table.run_chain[ru] == c)
    {
      out.run.push_back(r), lo.push_back(table.run_s[2 * ru]);
      hi.push_back(table.run_s[2 * ru + 1]), closed.push_back(table.run_closed[ru]);
    }
  }
  const owners::KeptChain &chain = geometry.g.chains[static_cast<std::size_t>(c)];
  out.cells =
      RunCells(std::move(lo), std::move(hi), std::move(closed), chain.closed, chain.length);
  return out;
}

SampleKey CellClassifier::Key(std::int32_t label, const Point3 &x) const
{
  SampleKey key;
  if (label < 0)
  {
    key.fixed = label;  // P4's: OUTSIDE, UNCERTIFIED, a raw cause
    return key;
  }
  const auto c = static_cast<std::size_t>(label);
  if (c >= geometry.tier.size())
  {
    throw std::logic_error(
        fmt::format("IDENTIFICATION v2 the cells' classifier: owner {} unknown", label));
  }
  const auto tier = static_cast<owners::Tier>(geometry.tier[c]);
  if (tier == owners::Tier::kContent)
  {
    key.fixed = kClassContent;
    return key;
  }
  const owners::OwnerFoot of = owners::FootOnOwner(geometry.g, grid, x, label);
  if (!of.found)
  {
    key.fixed = kClassNoFoot;
    return key;
  }
  const owners::Foot &foot = of.foot;
  if (tier == owners::Tier::kSectionHome)
  {
    const auto it = home_runs.find(foot.chain);
    const bool wedge = owners::WedgeFoot(foot);
    key.run = (wedge || it == home_runs.end()) ? -1 : RunHolding(it->second, foot, -1);
    key.clipped = key.run >= 0 && InRawInterval(key.run, foot);
    key.run_unit = (key.run >= 0) ? RunUnit(key.run, foot) : -1;
    key.fixed = wedge ? owners::kPartWedge : kClassNoRun;
    return key;
  }
  const auto it = owner_of_row.find(geometry.row[c]);
  if (it == owner_of_row.end())
  {
    key.fixed = kClassNotHanded;
    return key;
  }
  const auto h = static_cast<std::size_t>(it->second);
  key.owner = it->second;
  const std::int64_t cover = table.owner_cover[h];
  key.in_cover = cover >= 0 &&
                 FootInCover(table.covers[static_cast<std::size_t>(cover)], foot.x, to_um);
  if (key.in_cover && !table.covers[static_cast<std::size_t>(cover)].spans.empty())
  {
    key.slot_unit =
        FootSubSlot(table.covers[static_cast<std::size_t>(cover)], foot.x, to_um);
    if (key.slot_unit < 0)
    {
      throw std::logic_error("IDENTIFICATION v2 the cells' classifier: a foot IN a cover "
                             "that no sub-slot's span holds");
    }
  }
  key.wedge = owners::WedgeFoot(foot);
  const auto b = static_cast<std::size_t>(handover.OwnerRunsOff()[h]),
             e = static_cast<std::size_t>(handover.OwnerRunsOff()[h + 1]);
  key.run = RunHolding(handover.OwnerRuns().subspan(b, e - b), foot,
                       static_cast<std::int64_t>(h));
  key.clipped = key.run >= 0 && InRawInterval(key.run, foot);
  key.run_unit = (key.run >= 0) ? RunUnit(key.run, foot) : -1;
  return key;
}

double CellClassifier::RunOffset(std::int64_t r, const owners::Foot &foot) const
{
  const double s_lo = table.run_s[2 * static_cast<std::size_t>(r)];
  const owners::KeptChain &chain = geometry.g.chains[static_cast<std::size_t>(foot.chain)];
  return chain.closed ? owners::NonNegativeRemainder(foot.s - s_lo, chain.length)
                      : foot.s - s_lo;
}

bool CellClassifier::InRawInterval(std::int64_t r, const owners::Foot &foot) const
{
  const auto ru = static_cast<std::size_t>(r);
  const double span = table.run_s[2 * ru + 1] - table.run_s[2 * ru], d = RunOffset(r, foot);
  for (auto i = table.run_raw_off[ru]; i < table.run_raw_off[ru + 1]; i++)
  {
    const double d0 = table.run_raw[2 * std::size_t(i)],
                 d1 = table.run_raw[2 * std::size_t(i) + 1];
    if (d0 <= d && (d < d1 || (d1 == span && d == span)))
    {
      return true;
    }
  }
  return false;
}

std::int64_t CellClassifier::RunUnit(std::int64_t r, const owners::Foot &foot) const
{
  const auto ru = static_cast<std::size_t>(r);
  const auto first = table.run_end.begin() + table.run_end_off[ru],
             last = table.run_end.begin() + table.run_end_off[ru + 1];
  const double d = RunOffset(r, foot);
  if (last - first < 2 || d < *first || d > *(last - 1))
  {
    return -1;
  }
  const auto above = std::upper_bound(first, last, d);  // the first end beyond d
  return (above == last) ? (last - first) - 2 : (above - first) - 1;  // the last closed
}

std::int32_t CellClassifier::RunClass(std::int64_t r, bool clipped, std::size_t f) const
{
  const auto at = static_cast<std::size_t>(r * table.parts) + f;
  const std::int64_t k = table.run_record[at];
  if (clipped && table.run_served[at] != 0)
  {
    return kClassStationClipped;
  }
  return static_cast<std::int32_t>(k >= 0 ? k : kClassRunWord - r);
}

std::int32_t CellClassifier::Class(const SampleKey &key, std::size_t f) const
{
  if (key.owner < 0)
  {
    return (key.run < 0) ? key.fixed : RunClass(key.run, key.clipped, f);
  }
  const auto h = static_cast<std::size_t>(key.owner);
  const std::size_t at = h * static_cast<std::size_t>(table.parts) + f;
  const auto by = static_cast<ServedBy>(table.owner_record_by[at]);
  const std::int64_t k = table.owner_record[at];
  if (by == ServedBy::kStoredModel)
  {
    return key.in_cover ? static_cast<std::int32_t>(k) : kClassOwnStretch;
  }
  if (SectionCause(by) && handover.OwnerRunsOff()[h] < handover.OwnerRunsOff()[h + 1])
  {
    return key.wedge ? owners::kPartWedge
                     : (key.run >= 0 ? RunClass(key.run, key.clipped, f) : kClassNoRun);
  }
  return static_cast<std::int32_t>(k >= 0 ? k : kClassOwnerWord - key.owner);
}

std::int64_t CellClassifier::Unit(const SampleKey &key, std::size_t f) const
{
  const std::int32_t c = Class(key, f);
  if (c < 0)
  {
    return -1;
  }
  if (key.owner >= 0)
  {
    const std::size_t at = static_cast<std::size_t>(key.owner * table.parts) + f;
    if (static_cast<ServedBy>(table.owner_record_by[at]) == ServedBy::kStoredModel)
    {
      return key.slot_unit;  // IN: its record (Class's rule)
    }
  }
  const bool run_record =
      key.run >= 0 &&
      table.run_record[static_cast<std::size_t>(key.run * table.parts) + f] == c;
  return run_record ? key.run_unit : -1;
}

std::int32_t TypeWholeSlot(std::size_t entries, int interface_type)
{
  if (interface_type < static_cast<int>(InterfaceDielectric::DEFAULT) ||
      interface_type > static_cast<int>(InterfaceDielectric::SA))
  {
    throw std::logic_error(fmt::format("a target entry's type {} is none", interface_type));
  }
  return static_cast<std::int32_t>(2 * entries) + interface_type;
}

std::int32_t BoxShareSlot(std::size_t entries, std::size_t b)
{
  if (b >= entries)
  {
    throw std::logic_error(fmt::format("a box's share of entry {} of {}", b, entries));
  }
  return static_cast<std::int32_t>(2 * entries + 4 + b);
}

namespace
{
// A BOX'S PLANES ONCE (WR-R38): its axis box's and each cell's (owners::AxisBoxPlanes,
// CellPlanes); a point is in the box when inside every axis plane and, where the box has
// cells, every plane of one cell (a plane's half-open rule: on it is inside iff closed).
struct BoxTest
{
  std::vector<owners::BoxPlane> axis;
  std::vector<std::array<owners::BoxPlane, 4>> cells;
  bool Contains(const Point3 &x) const
  {
    const auto in = [&](const owners::BoxPlane &p)
    {
      const double c =
          p.nu[0] * (x[0] - p.q[0]) + p.nu[1] * (x[1] - p.q[1]) + p.nu[2] * (x[2] - p.q[2]);
      return c > 0.0 || (c == 0.0 && p.closed);
    };
    return std::all_of(axis.begin(), axis.end(), in) &&
           (cells.empty() || std::any_of(cells.begin(), cells.end(), [&](const auto &c)
                                         { return std::all_of(c.begin(), c.end(), in); }));
  }
};
// THE ENTRY THAT STANDS FOR EACH TYPE'S WHOLE IN ONE ELEMENT (WR-R37): among the entries
// whose faces whole hold samples of the element (slots below n), per type t the lowest
// unboxed one, else the lowest boxed one; -1 none.
std::array<std::int32_t, 4> WholeEntries(std::span<const owners::OwnedSample> samples,
                                         std::span<const owners::TargetEntry> entries)
{
  std::array<std::int32_t, 4> out;
  out.fill(-1);
  const auto n = static_cast<std::int32_t>(entries.size());
  for (const owners::OwnedSample &q : samples)
  {
    if (q.box < 0 || q.box >= n)
    {
      continue;
    }
    const owners::TargetEntry &e = entries[static_cast<std::size_t>(q.box)];
    std::int32_t &w =
        out[static_cast<std::size_t>(TypeWholeSlot(entries.size(), e.type) - 2 * n)];
    const bool w_boxed = w >= 0 && entries[static_cast<std::size_t>(w)].boxed;
    w = (w < 0 || (w_boxed && !e.boxed) || (w_boxed == e.boxed && q.box < w)) ? q.box : w;
  }
  return out;
}
}  // namespace

std::uint64_t KeyedListPrint(std::span<const LedgerKeyedSample> keyed,
                             const owners::OwnerCellsResult &cut)
{
  const auto mix = [](std::uint64_t z)  // SplitMix64's finalizer
  {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  };
  std::uint64_t h = mix(keyed.size());
  for (const LedgerKeyedSample &s : keyed)
  {
    const std::int32_t slot = (s.own && s.sample < cut.samples.size())
                                  ? cut.samples[s.sample].box
                                  : std::int32_t{-1};
    for (const std::int64_t v : {static_cast<std::int64_t>(s.sample), std::int64_t{s.entry},
                                 std::int64_t{slot}, std::int64_t{s.type_whole}})
    {
      h = mix(h ^ (static_cast<std::uint64_t>(v) + 0x9e3779b97f4a7c15ULL));
    }
  }
  return h;
}

std::vector<owners::CellLedger>
ServingCellLedgers(MPI_Comm comm, const SurfaceCells &cells, const CellClassifier &classify,
                   std::size_t parts, const SurfaceDensity &density,
                   const DensityPart &density_part, LedgerKeys *keys, LedgerTerms *terms,
                   std::size_t first_part)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R25 (A))
  const owners::OwnerCellsResult &res = cells.result;
  const auto n = static_cast<std::int32_t>(cells.entries.size());
  LedgerKeys own_keys;  // a call that keeps none: its own
  LedgerKeys &kept = keys ? *keys : own_keys;
  const bool keyed_before = kept.formed;
  std::vector<LedgerKeyedSample> &keyed = kept.keyed;
  std::vector<BoxTest> tests(cells.entries.size());  // the boxed entries' boxes (WR-R38)
  for (std::size_t b = 0; b < cells.entries.size(); b++)
  {
    const owners::Box &box = cells.entries[b].box;
    tests[b].axis = cells.entries[b].boxed ? owners::AxisBoxPlanes(box) : tests[b].axis;
    for (const owners::BoxCell &c :
         cells.entries[b].boxed ? box.cells : decltype(box.cells){})
    {
      tests[b].cells.push_back(owners::CellPlanes(box, c));
    }
  }
  std::vector<std::pair<std::size_t, std::int32_t>> &box_shares = kept.box_shares;
  double largest_area = 0.0;
  std::string local_error;
  try  // each sample's key once, whatever the part (none: kept from the call that formed
       // them)
  {
    if (cells.samples_released)
    {
      throw std::logic_error("the cut's samples were released after the last ledger");
    }
    if (keyed_before && (kept.table != &classify.Table() || kept.cells != &cells))
    {
      throw std::logic_error("the kept keys were formed on another class table or cut");
    }
    if (!keyed_before)
    {
      keyed.clear(), box_shares.clear();
    }
    if (res.sample_off.size() != cells.boundary_elements.size() + 1 ||
        res.frame_off.size() != res.sample_off.size())
    {
      throw std::logic_error("the cut's elements are not the boundary elements'");
    }
    for (std::size_t k = 0; !keyed_before && k + 1 < res.sample_off.size(); k++)
    {
      const auto f0 = static_cast<std::size_t>(res.frame_off[k]);
      const auto i0 = static_cast<std::size_t>(res.sample_off[k]),
                 i1 = static_cast<std::size_t>(res.sample_off[k + 1]);
      if (i1 < i0 || i1 > res.samples.size())
      {
        throw std::logic_error("the cut's sample offsets are not its samples'");
      }
      const auto whole = WholeEntries(
          std::span<const owners::OwnedSample>(res.samples).subspan(i0, i1 - i0),
          cells.entries);
      std::vector<std::int32_t> held;  // the boxed entries holding the element (WR-R38)
      for (auto i = i0; i < i1; i++)
      {
        const std::int32_t e = res.samples[i].box;
        if (e >= 0 && e < n && cells.entries[static_cast<std::size_t>(e)].boxed &&
            std::find(held.begin(), held.end(), e) == held.end())
        {
          held.push_back(e);
        }
      }
      for (auto i = i0; i < i1; i++)
      {
        const owners::OwnedSample &q = res.samples[i];
        if (q.box < 0 || q.box >= 2 * n)
        {
          throw std::logic_error(fmt::format("a sample's slot {} is not one", q.box));
        }
        const std::int32_t e = (q.box < n) ? q.box : q.box - n;
        const owners::TargetEntry &entry = cells.entries[static_cast<std::size_t>(e)];
        const std::int32_t t = TypeWholeSlot(cells.entries.size(), entry.type);
        // A boxed entry's faces whole: its box's copies serve it, its Type's whole may.
        const bool own = q.box >= n || !entry.boxed;
        const std::int32_t type_whole =
            (q.box < n && whole[static_cast<std::size_t>(t - 2 * n)] == e) ? t : -1;
        if (!own && type_whole < 0)
        {
          continue;
        }
        const Point3 x =
            owners::FromFace(res.frames[f0 + static_cast<std::size_t>(q.triangle)], q.x);
        keyed.push_back({i, e, cells.boundary_elements[k], x, classify.Key(q.owner, x),
                         type_whole, own});
        for (const std::int32_t b : held)
        {
          const auto bb = static_cast<std::size_t>(b);
          if (type_whole >= 0 && cells.entries[bb].type == entry.type &&
              tests[bb].Contains(x))
          {
            box_shares.emplace_back(keyed.size() - 1,
                                    BoxShareSlot(cells.entries.size(), bb));
          }
        }
        largest_area = std::max(largest_area, std::abs(q.weight));
      }
    }
  }
  catch (const std::exception &err)
  {
    local_error = err.what();
  }
  StopOnAnyRank(comm, local_error);
  if (!keyed_before)  // the same on every rank: the keys are formed by one call of them all
  {
    Mpi::GlobalMax(1, &largest_area, comm);
    kept.e_area = owners::ScaleExponent(largest_area);  // one value on every rank
    kept.formed = true, kept.table = &classify.Table(), kept.cells = &cells;
    kept.list_print = KeyedListPrint(keyed, res);
    if (keys != nullptr)  // kept to the next call: no spare capacity (96 B a keyed sample)
    {
      keyed.shrink_to_fit(), box_shares.shrink_to_fit();
    }
  }
  const int e_area = kept.e_area;
  std::vector<owners::CellLedger> out;
  std::vector<double> own_term;  // the terms of a part no caller keeps
  // The terms of the call's last part (the holders' line's).
  const std::vector<double> *last_term = &own_term;
  if (terms != nullptr && terms->size() < parts)
  {
    terms->resize(parts);
  }
  for (std::size_t f = 0; f < parts; f++)
  {
    LedgerPartTerms *const part = (terms != nullptr) ? &(*terms)[f] : nullptr;
    const bool read = part != nullptr && part->formed;
    const auto part_index = static_cast<std::int64_t>(first_part + f);  // the caller's part
    std::vector<double> &term = (part != nullptr) ? part->term : own_term;  // booked there
    last_term = &term;
    double largest = 0.0;
    try
    {
      if (density_part && !read)
      {
        density_part(f);  // on every rank, before any term of the part
      }
      if (read && part->term.size() != keyed.size())
      {
        throw std::logic_error("the kept terms are another call's samples'");
      }
      if (read && (part->cells != &cells || part->list_print != kept.list_print))
      {
        throw std::logic_error(part->cells != &cells
                                   ? "the kept terms were formed on another cut"
                                   : "the kept terms were formed on another keyed list");
      }
      if (read && part->part != part_index)
      {
        throw std::logic_error(fmt::format("the kept terms are part {}'s, not part {}'s",
                                           part->part, part_index));
      }
      const std::int64_t outside = SamplesOutsideByDesignOnRank(),
                         unconverged = SamplesUnconvergedOnRank();
      term.resize(keyed.size());  // a read part's: its size already
      for (std::size_t j = 0; j < keyed.size(); j++)
      {
        const LedgerKeyedSample &s = keyed[j];
        if (!read)
        {
          term[j] = res.samples[s.sample].weight * density(s.entry, f, s.be, s.x);
        }
        largest = std::max(largest, std::abs(term[j]));
        if (!std::isfinite(term[j]))
        {
          throw std::runtime_error(
              fmt::format("a density term at part {} is not finite", f));
        }
      }
      if (read)  // the counts of the call that formed them
      {
        RestoreSamplesAcceptedByImage(outside + part->outside,
                                      unconverged + part->unconverged);
      }
      else if (part != nullptr)  // its terms already in place
      {
        part->formed = true, part->outside = SamplesOutsideByDesignOnRank() - outside;
        part->unconverged = SamplesUnconvergedOnRank() - unconverged;
        part->cells = &cells, part->list_print = kept.list_print;
        part->part = part_index;
      }
    }
    catch (const std::exception &err)
    {
      local_error = err.what();
    }
    StopOnAnyRank(comm, local_error);
    Mpi::GlobalMax(1, &largest, comm);
    owners::CellLedger local(e_area, owners::ScaleExponent(largest));
    try
    {
      for (std::size_t j = 0, next = 0; j < keyed.size(); j++)
      {
        const owners::OwnedSample &q = res.samples[keyed[j].sample];
        const std::int32_t label = classify.Class(keyed[j].key, f);
        const std::int64_t u = classify.Unit(keyed[j].key, f);
        const auto book = [&](std::int32_t slot)
        {
          local.AddTerm(slot, label, -1, q.weight);
          local.AddTerm(slot, label, 0, term[j]);
          if (u >= 0)  // the per-entry rows' unit (W4d) and the boxed rows' (WR-R31)
          {
            local.AddTerm(slot, label, static_cast<std::int32_t>(1 + u), term[j]);
          }
        };
        keyed[j].own ? book(q.box) : void();
        keyed[j].type_whole >= 0 ? book(keyed[j].type_whole) : void();
        for (; next < box_shares.size() && box_shares[next].first == j; next++)
        {
          book(box_shares[next].second);  // its boxes' shares (WR-R38)
        }
      }
    }
    catch (const std::exception &err)
    {
      local_error = err.what();
    }
    StopOnAnyRank(comm, local_error);
    out.push_back(owners::ReduceLedger(comm, local));
  }
  PrintServingStage(comm, "the cells' ledgers", started);
  if (!keyed_before)  // the call that formed the keys: on every rank alike
  {
    Mpi::Print(comm, "{}\n", LedgerHoldersLine(comm, classify, kept, *last_term));
  }
  return out;
}

std::string LedgerHoldersLine(MPI_Comm comm, const CellClassifier &classify,
                              const LedgerKeys &keys, const std::vector<double> &term)
{
  const CellClassTable &t = classify.Table();
  const double records = VectorBytes(t.owner_record_by) + VectorBytes(t.owner_record) +
                         VectorBytes(t.run_record) + VectorBytes(t.run_served);
  const double constants =
      VectorBytes(t.owner_by) + VectorBytes(t.owner_cover) + VectorBytes(t.run_raw_off) +
      VectorBytes(t.run_end_off) + VectorBytes(t.run_chain) + VectorBytes(t.run_closed) +
      VectorBytes(t.run_raw) + VectorBytes(t.run_end) + VectorBytes(t.run_s) +
      VectorBytes(t.covers) + VectorBytes(t.run_word);  // the covers' and words' own not
  const auto [maps, lists] = classify.HeldBytes();
  return HoldersLine(
      comm, "the cells' ledgers' holders",
      {{"the class table's constants", constants},
       {"its record columns", records},
       {"the classifier's maps", static_cast<double>(maps)},
       {"its kept run lists", static_cast<double>(lists)},
       {"the keyed samples", VectorBytes(keys.keyed) + VectorBytes(keys.box_shares)},
       {"the terms", VectorBytes(term)}});
}

}  // namespace palace::identv2
