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
#include "models/identificationv2ownercellscut.hpp"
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

bool SectionCause(ServedBy by)
{
  return by != ServedBy::kStoredModel && by != ServedBy::kRaw;
}

}  // namespace

SurfaceCells CutSurfaceCells(MPI_Comm comm, const mfem::ParMesh &mesh,
                             std::vector<owners::TargetEntry> entries, int D,
                             double nm_per_unit,
                             const owners::OwnerCellsRootInput *root_input)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R25 (A))
  // Log only: what the cut leaves alive, told with the next stage line's parts.
  const ServingBytesScope bytes("the cut's result");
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
  PrintServingStage(comm, "the surface cells cut", started);
  return out;
}

namespace
{

// THE RECORD COLUMNS (the table's part that reads the records; one body for a whole table
// and for a field set on a kept table): each owner's and run's record a part.
void RecordColumns(const ServedEnergies &served, std::size_t no, std::size_t nr,
                   std::size_t P, std::int32_t field, CellClassTable &t)
{
  t.owner_record.assign(no * P, -1);
  t.run_record.assign(nr * P, -1);
  for (std::size_t k = 0; k < served.records.size(); k++)
  {
    const ServedRecord &s = served.records[k];
    if (field >= 0 && s.record.field.field != field)
    {
      continue;  // another field's record: not read
    }
    // One field read in place: its part is 0, as in a list of its records alone.
    const FieldPart fp = (field >= 0) ? FieldPart{0, s.record.field.part} : s.record.field;
    // Its part: 0 (one field part) or a Maxwell field's whole (ruling WM-R7 Q2).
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

// Each owner's cause a part: its record's, else the plan's (after the covers: a stored
// model's record needs its cover).
void OwnerRecordBy(const ServingPlan &plan, const ServedEnergies &served, std::size_t no,
                   std::size_t P, CellClassTable &t)
{
  t.owner_record_by.clear();
  for (std::size_t o = 0; o < no; o++)
  {
    for (std::size_t f = 0; f < P; f++)
    {
      const std::int64_t k = t.owner_record[o * P + f];
      const ServedBy by = (k >= 0) ? served.records[static_cast<std::size_t>(k)].record.by
                                   : plan.owner_by[o];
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

// Whether each run's record a part is served.
void RunServed(const ServedEnergies &served, std::size_t nr, std::size_t P,
               CellClassTable &t)
{
  t.run_served.assign(nr * P, 0);
  for (std::size_t r = 0; r < nr; r++)
  {
    for (std::size_t f = 0; f < P; f++)
    {
      const std::int64_t k = t.run_record[r * P + f];
      const OwnerRecord *o = (k >= 0) ? &served.records[std::size_t(k)].record : nullptr;
      t.run_served[r * P + f] = (o && o->word.empty() && o->by != ServedBy::kRaw) ? 1 : 0;
    }
  }
}

// CellClassTableOf's body; `field` >= 0: that field's records alone, each read as part 0
// (CellClassTableOfField).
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
  // The labels' ranges (counts formed in double, tested against the label's type).
  if (static_cast<double>(no) > static_cast<double>(kClassOwnersMax) ||
      static_cast<double>(nr) > static_cast<double>(kClassRunsMax) ||
      static_cast<double>(served.records.size()) >
          static_cast<double>(std::numeric_limits<std::int32_t>::max()))
  {
    TableDefect("more owners, runs or records than the classes' labels hold");
  }
  CellClassTable t;
  t.parts = static_cast<std::int64_t>(P);
  RecordColumns(served, no, nr, P, field, t);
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
  OwnerRecordBy(plan, served, no, P, t);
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
  RunServed(served, nr, P, t);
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

void CellClassTableSetField(const HandOver &handover, const ServingPlan &plan,
                            const ServedEnergies &served, std::int32_t field,
                            CellClassTable &t)
{
  const std::size_t no = handover.owners.size(), nr = handover.runs.size();
  if (field < 0 || t.parts != 1 || plan.owner_by.size() != no || t.owner_by.size() != no ||
      t.owner_cover.size() != no || t.run_chain.size() != nr || t.run_word.size() != nr)
  {
    throw std::invalid_argument("CellClassTableSetField: a negative field, or not a table "
                                "of one part over this hand-over and plan");
  }
  RecordColumns(served, no, nr, 1, field, t);
  OwnerRecordBy(plan, served, no, 1, t);
  RunServed(served, nr, 1, t);
}

void BroadcastCellClassTable(MPI_Comm comm, CellClassTable &table, bool words_sent)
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
  if (!words_sent && !Mpi::Root(comm))
  {
    table.run_word.clear();  // the words stay on the root
  }
  std::string words;  // the runs' words, each ended by a newline (no word holds one)
  for (std::size_t r = 0; words_sent && Mpi::Root(comm) && r < table.run_word.size(); r++)
  {
    words += table.run_word[r] + '\n';
  }
  std::vector<char> word_bytes(words.begin(), words.end());
  if (words_sent)
  {
    BroadcastArray(word_bytes, comm);
    table.run_word.clear();
  }
  for (auto at = word_bytes.begin(); at != word_bytes.end();)
  {
    const auto end = std::find(at, word_bytes.end(), '\n');
    table.run_word.emplace_back(at, end);
    at = (end == word_bytes.end()) ? end : end + 1;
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
                               const CellClassTable &table, const HandOver &handover,
                               std::span<const std::int64_t> owner_row, double to_um,
                               const owners::SegmentGrid *grid)
  : geometry(geometry), table(table), handover(handover), grid(grid), to_um(to_um)
{
  const std::size_t no = handover.OwnerCount(), nr = handover.RunCount();
  const auto P = static_cast<std::size_t>(table.parts);
  if (owner_row.size() != no || table.owner_by.size() != no ||
      table.owner_record.size() != no * P || table.owner_record_by.size() != no * P ||
      table.owner_cover.size() != no || table.run_record.size() != nr * P ||
      table.run_chain.size() != nr || table.run_closed.size() != nr ||
      table.run_s.size() != 2 * nr || handover.owner_runs_off.size() != no + 1 ||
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
  for (const std::int64_t r : handover.owner_runs)
  {
    if (r < 0 || static_cast<std::size_t>(r) >= nr)
    {
      throw std::logic_error("IDENTIFICATION v2 the cells' classifier: an owner's run is "
                             "not one of the hand-over's");
    }
  }
}

const owners::SegmentGrid &CellClassifier::Grid() const
{
  if (grid != nullptr)
  {
    return *grid;
  }
  if (!own_grid)
  {
    own_grid = std::make_unique<owners::SegmentGrid>(geometry.g.segments, geometry.g.R);
  }
  return *own_grid;
}

owners::SegmentGrid ServingSegmentGrid(const SurfaceCells &cells,
                                       std::span<const std::uint8_t> wanted,
                                       std::span<const Point3> points)
{
  const owners::OwnerGeometry &g = cells.geometry.g;
  if (wanted.empty())
  {
    return owners::SegmentGrid(g.segments, g.R);
  }
  const owners::OwnerCellsResult &res = cells.result;
  if (wanted.size() != g.segments.size() ||
      res.sample_off.size() != cells.boundary_elements.size() + 1 ||
      res.frame_off.size() != res.sample_off.size())
  {
    throw std::invalid_argument("the serving's candidate grid: a mask that is not one a "
                                "segment, or the cut's elements are not the boundary "
                                "elements'");
  }
  const double inf = std::numeric_limits<double>::infinity();
  Point3 lo{inf, inf, inf}, hi{-inf, -inf, -inf};
  bool any = false;
  const auto take = [&](const Point3 &x)
  {
    for (std::size_t d = 0; d < 3; d++)
    {
      lo[d] = std::min(lo[d], x[d]);
      hi[d] = std::max(hi[d], x[d]);
    }
    any = true;
  };
  for (std::size_t k = 0; k + 1 < res.sample_off.size(); k++)
  {
    const auto f0 = static_cast<std::size_t>(res.frame_off[k]);
    const auto i0 = static_cast<std::size_t>(res.sample_off[k]),
               i1 = static_cast<std::size_t>(res.sample_off[k + 1]);
    if (i1 < i0 || i1 > res.samples.size())
    {
      throw std::logic_error("the cut's sample offsets are not its samples'");
    }
    for (auto i = i0; i < i1; i++)
    {
      const owners::OwnedSample &q = res.samples[i];
      take(owners::FromFace(res.frames[f0 + static_cast<std::size_t>(q.triangle)], q.x));
    }
  }
  // A piece's first and last segment (DevicePiecesOf's rule): the kept node before a
  // wanted first segment and the one after a wanted last segment are the points of the
  // sites the device pieces key (a site needs its adjacent segments wanted).
  std::map<std::pair<std::int32_t, std::int32_t>, std::array<std::size_t, 2>> of_piece;
  for (std::size_t s = 0; s < wanted.size(); s++)
  {
    const owners::OwnerSegment &seg = g.segments[s];
    if (wanted[s] != 0)
    {
      take(seg.a);
      take(seg.b);
    }
    const auto [it, fresh] =
        of_piece.try_emplace({seg.chain, seg.piece}, std::array<std::size_t, 2>{s, s});
    if (!fresh && seg.t0 < g.segments[it->second[0]].t0)
    {
      it->second[0] = s;
    }
    if (!fresh && seg.t1 > g.segments[it->second[1]].t1)
    {
      it->second[1] = s;
    }
  }
  for (const auto &[at, ends] : of_piece)
  {
    if (at.first < 0 || static_cast<std::size_t>(at.first) >= g.chains.size() ||
        at.second < 0 || static_cast<std::size_t>(at.second) >= g.chains[at.first].x.size())
    {
      throw std::invalid_argument("the serving's candidate grid: a segment of no chain "
                                  "or piece");
    }
    const std::vector<Point3> &x = g.chains[static_cast<std::size_t>(at.first)].x;
    if (wanted[ends[0]] != 0)
    {
      take(x[static_cast<std::size_t>(at.second)]);
    }
    if (wanted[ends[1]] != 0)
    {
      take(x[(static_cast<std::size_t>(at.second) + 1) % x.size()]);
    }
  }
  for (const Point3 &x : points)
  {
    take(x);
  }
  return owners::SegmentGrid(g.segments, g.R,
                             any ? owners::CellBoxOf(lo, hi, g.R + g.delta, g.R)
                                 : owners::CellBox{});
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
    if (hi[p] - lo[p] >= 0.0)  // else: it holds no foot (an open chain: lo <= s <= hi; a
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
  // A run's cells: [first, first + count) (a closed chain: on the circle).
  const double margin = 1e-9 * length;
  const auto span = [&](std::size_t p, std::size_t &first, std::size_t &count)
  {
    if (!(hi[p] - lo[p] >= 0.0))
    {
      first = 0, count = 0;
    }
    else if (cells == 1)
    {
      first = 0, count = 1;
    }
    else if (!chain_closed)
    {
      first = Cell(lo[p]), count = Cell(hi[p]) - first + 1;  // Cell: non-decreasing
    }
    else
    {
      const double reach = ((hi[p] - lo[p]) + 2.0 * margin) / width;  // in cells
      if (!(reach < static_cast<double>(cells) - 4.0))
      {
        first = 0, count = cells;
        return;
      }
      const std::size_t a = Cell(owners::NonNegativeRemainder(lo[p] - margin, length));
      first = (a + cells - 1) % cells;                          // one more cell before
      count = static_cast<std::size_t>(std::floor(reach)) + 4;  // its ends, one more after
    }
  };
  std::size_t all = 0;  // the registrations: bounded before any cell is touched
  for (std::size_t p = 0; p < n; p++)
  {
    std::size_t first = 0, count = 0;
    span(p, first, count);
    all += count;
    if (all > 32 * n + 1024)
    {
      return;  // walked
    }
  }
  off.assign(cells + 1, 0);
  for (std::size_t p = 0; p < n; p++)
  {
    std::size_t first = 0, count = 0;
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
  for (std::size_t p = 0; p < n; p++)  // the list's order: each cell's candidates in it
  {
    std::size_t first = 0, count = 0;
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
  if (walk)
  {
    return Walk(s);
  }
  std::size_t c = 0;
  if (!chain_closed)
  {
    if (!(s >= start && s <= stop))  // every run that can hold lies in [start, stop]
    {
      return -1;
    }
    c = Cell(s);
  }
  else
  {
    if (!std::isfinite(s))  // the folded offset is not a number: no run holds
    {
      return -1;
    }
    if (std::abs(s) > 4.0 * length)
    {
      return Walk(s);
    }
    c = Cell(owners::NonNegativeRemainder(s, length));
  }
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

std::int64_t CellClassifier::RunHolding(std::span<const std::int64_t> runs,
                                        const owners::Foot &foot, std::int64_t list) const
{
  if (foot.chain < 0 || static_cast<std::size_t>(foot.chain) >= geometry.g.chains.size())
  {
    return -1;
  }
  const owners::KeptChain &chain = geometry.g.chains[static_cast<std::size_t>(foot.chain)];
  const auto holds = [&](std::size_t ru, bool closed_end)
  {
    const double s_lo = table.run_s[2 * ru], s_hi = table.run_s[2 * ru + 1];
    if (!chain.closed)
    {
      return foot.s >= s_lo && (foot.s < s_hi || (closed_end && foot.s == s_hi));
    }
    const double d = owners::NonNegativeRemainder(foot.s - s_lo, chain.length),
                 w = s_hi - s_lo;
    return d < w || (closed_end && d == w);
  };
  constexpr std::size_t kRunCellsLeast = 48;
  if (runs.size() >= kRunCellsLeast)  // RUNHOLD: a long list answers by its cells
  {
    const std::pair<std::int64_t, std::int32_t> name{list, foot.chain};
    auto it = run_lists.find(name);
    if (it == run_lists.end())
    {
      RunList of;
      std::vector<double> lo, hi;
      std::vector<std::uint8_t> closed;
      for (const std::int64_t r : runs)
      {
        const auto ru = static_cast<std::size_t>(r);
        if (table.run_chain[ru] == foot.chain)
        {
          of.run.push_back(r);
          lo.push_back(table.run_s[2 * ru]), hi.push_back(table.run_s[2 * ru + 1]);
          closed.push_back(table.run_closed[ru]);
        }
      }
      of.cells = std::make_unique<RunCells>(std::move(lo), std::move(hi), std::move(closed),
                                            chain.closed, chain.length);
      it = run_lists.emplace(name, std::move(of)).first;
    }
    const std::int64_t p = it->second.cells->First(foot.s);
    return (p < 0) ? -1 : it->second.run[static_cast<std::size_t>(p)];
  }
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
  const owners::OwnerFoot of = owners::FootOnOwner(geometry.g, Grid(), x, label);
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
  const auto b = static_cast<std::size_t>(handover.owner_runs_off[h]),
             e = static_cast<std::size_t>(handover.owner_runs_off[h + 1]);
  key.run = RunHolding(std::span(handover.owner_runs).subspan(b, e - b), foot,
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
  if (SectionCause(by) && handover.owner_runs_off[h] < handover.owner_runs_off[h + 1])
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

std::vector<owners::CellLedger>
ServingCellLedgers(MPI_Comm comm, const SurfaceCells &cells, const CellClassifier &classify,
                   std::size_t parts, const SurfaceDensity &density,
                   const DensityPart &density_part, LedgerKeys *kept, LedgerTerms *terms)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R25 (A))
  const owners::OwnerCellsResult &res = cells.result;
  const auto n = static_cast<std::int32_t>(cells.entries.size());
  using Keyed = LedgerKeyedSample;
  // The keys: the caller's kept ones (formed by an earlier call: nothing is keyed again),
  // else formed here (and left in `kept` for the next call).
  LedgerKeys own_keys;
  LedgerKeys &keys = kept ? *kept : own_keys;
  if (!keys.formed)
  {
    keys = LedgerKeys{};
  }
  std::vector<Keyed> &keyed = keys.keyed;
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
  auto &box_shares = keys.box_shares;       // (keyed, its share slot)
  double largest_area = keys.largest_area;  // this rank's: 0 before the keys are formed
  std::string local_error;
  try  // each sample's key once, whatever the part
  {
    if (res.sample_off.size() != cells.boundary_elements.size() + 1 ||
        res.frame_off.size() != res.sample_off.size())
    {
      throw std::logic_error("the cut's elements are not the boundary elements'");
    }
    for (std::size_t k = 0; !keys.formed && k + 1 < res.sample_off.size(); k++)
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
  // A RANK'S OWN SECONDS (log only): read BEFORE the collective below; the parts read
  // after a collective hold the wait for the slowest rank (their slowest and mean agree).
  const auto own_since = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  ServingPartAdd("the samples keyed, a rank's own seconds", own_since(started));
  StopOnAnyRank(comm, local_error);
  keys.largest_area = largest_area, keys.formed = true;  // every rank keyed without a stop
  ServingPartAdd(
      "the samples keyed",
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
  const auto terms_started = std::chrono::steady_clock::now();
  double own_densities = 0.0, own_booking = 0.0, reduction = 0.0;
  Mpi::GlobalMax(1, &largest_area, comm);
  const int e_area = owners::ScaleExponent(largest_area);  // one value on every rank
  std::vector<owners::CellLedger> out;
  std::vector<double> term(keyed.size());
  if (terms != nullptr)
  {
    terms->formed.resize(std::max(parts, terms->formed.size()), 0);
    terms->of.resize(terms->formed.size());
  }
  for (std::size_t f = 0; f < parts; f++)
  {
    // A kept part (the same answer on every rank): its terms are read, no density called.
    const bool read = terms != nullptr && terms->formed[f] != 0;
    double largest = 0.0;
    auto own_started = std::chrono::steady_clock::now();
    try
    {
      if (read && terms->of[f].size() != keyed.size())
      {
        throw std::logic_error(fmt::format("the kept terms of part {} are {} for {} keyed "
                                           "samples",
                                           f, terms->of[f].size(), keyed.size()));
      }
      if (density_part && !read)
      {
        density_part(f);  // on every rank, before any term of the part
      }
      for (std::size_t j = 0; j < keyed.size(); j++)
      {
        const Keyed &s = keyed[j];
        term[j] = read ? terms->of[f][j]
                       : res.samples[s.sample].weight * density(s.entry, f, s.be, s.x);
        largest = std::max(largest, std::abs(term[j]));
        if (!std::isfinite(term[j]))
        {
          throw std::runtime_error(
              fmt::format("a density term at part {} is not finite", f));
        }
      }
    }
    catch (const std::exception &err)
    {
      local_error = err.what();
    }
    own_densities += own_since(own_started);
    StopOnAnyRank(comm, local_error);
    if (terms != nullptr && !read)
    {
      terms->of[f] = term, terms->formed[f] = 1;  // left for a later ledger of the part
    }
    Mpi::GlobalMax(1, &largest, comm);
    owners::CellLedger local(e_area, owners::ScaleExponent(largest));
    own_started = std::chrono::steady_clock::now();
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
    own_booking += own_since(own_started);
    StopOnAnyRank(comm, local_error);
    own_started = std::chrono::steady_clock::now();
    out.push_back(owners::ReduceLedger(comm, local));
    reduction += own_since(own_started);
  }
  ServingPartAdd("the densities, a rank's own seconds", own_densities);
  ServingPartAdd("the booking, a rank's own seconds", own_booking);
  ServingPartAdd("the ledgers' reduction over the ranks", reduction);
  ServingPartAdd(
      "the densities and the booking",
      std::chrono::duration<double>(std::chrono::steady_clock::now() - terms_started)
          .count());
  PrintServingStage(
      comm, fmt::format("the cells' ledgers (its parts: {})", ServingPartsWords(comm)),
      started);
  return out;
}

}  // namespace palace::identv2
