// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2application.hpp"
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"

// THE SERVING'S DRIVER (commit W3d; contract 1 S8, 3, 5): the plan's
// placements to their ranks, the stored models served, the fallback set, the section pass
// and the canonical gather.

namespace palace::identv2
{

namespace
{

// The bytes of the plan's pieces: every field in order, a size before each list.
struct Writer
{
  std::string out;
  template <class T>
  void Put(const T &v)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    out.append(reinterpret_cast<const char *>(&v), sizeof(T));
  }
  void Put(const std::string &s)
  {
    Put(static_cast<std::int64_t>(s.size()));
    out.append(s);
  }
  template <class T>
  void Put(const std::vector<T> &v)
  {
    Put(static_cast<std::int64_t>(v.size()));
    for (const auto &x : v)
    {
      Put(x);
    }
  }
};

struct Reader
{
  std::string_view in;
  std::size_t at = 0;
  void Need(std::size_t bytes)
  {
    if (bytes > in.size() - at)
    {
      throw std::runtime_error("the serving's bytes end inside a field");
    }
  }
  template <class T>
  void Get(T &v)
  {
    static_assert(std::is_trivially_copyable_v<T>);
    Need(sizeof(T));
    std::memcpy(&v, in.data() + at, sizeof(T));
    at += sizeof(T);
  }
  std::size_t Size(std::size_t least_bytes)
  {
    std::int64_t n = 0;
    Get(n);
    if (n < 0 || static_cast<std::size_t>(n) > (in.size() - at) / least_bytes)
    {
      throw std::runtime_error("the serving's bytes give a size beyond their end");
    }
    return static_cast<std::size_t>(n);
  }
  void Get(std::string &s)
  {
    const std::size_t n = Size(1);
    s.assign(in.data() + at, n);
    at += n;
  }
  template <class T>
  void Get(std::vector<T> &v)
  {
    v.resize(Size(std::is_trivially_copyable_v<T> ? sizeof(T) : sizeof(std::int64_t)));
    for (auto &x : v)
    {
      Get(x);
    }
  }
};

void PutPlacement(Writer &w, const Placement &p)
{
  w.Put(p.owner), w.Put(static_cast<std::int64_t>(p.candidates.size()));
  for (const auto &c : p.candidates)
  {
    w.Put(c.build), w.Put(c.reading);
  }
  w.Put(p.origin), w.Put(p.frame), w.Put(p.z), w.Put(p.substrate_side);
  w.Put(p.owned_slots), w.Put(p.build), w.Put(p.reading), w.Put(p.fallback);
  w.Put(p.passed_over), w.Put(p.unread_contacts);
}

void GetPlacement(Reader &r, Placement &p)
{
  r.Get(p.owner);
  p.candidates.resize(r.Size(2 * sizeof(std::int64_t)));
  for (auto &c : p.candidates)
  {
    r.Get(c.build), r.Get(c.reading);
  }
  r.Get(p.origin), r.Get(p.frame), r.Get(p.z), r.Get(p.substrate_side);
  r.Get(p.owned_slots), r.Get(p.build), r.Get(p.reading), r.Get(p.fallback);
  r.Get(p.passed_over), r.Get(p.unread_contacts);
}

void PutStretch(Writer &w, const SectionStretch &s)
{
  w.Put(s.owner), w.Put(s.build), w.Put(s.polyline), w.Put(s.xi0), w.Put(s.xi1);
  w.Put(s.metal_side), w.Put(s.substrate_side), w.Put(s.group_points), w.Put(s.fallback);
  w.Put(s.places_xi), w.Put(s.unread_places);  // WR-R54, R75
}

void GetStretch(Reader &r, SectionStretch &s)
{
  r.Get(s.owner), r.Get(s.build), r.Get(s.polyline), r.Get(s.xi0), r.Get(s.xi1);
  r.Get(s.metal_side), r.Get(s.substrate_side), r.Get(s.group_points), r.Get(s.fallback);
  r.Get(s.places_xi), r.Get(s.unread_places);  // WR-R54, R75
}

// The 3D placements' share of every part's contact counts (WR-R32), over the ranks: sums;
// the largest passing departure by max, the smallest refused by min (NaN: none). `booked`
// (this rank's block flags, PlacingBooked::block; empty: every part): a placement counts at
// its booked parts alone, so that a part's counts do not depend on its batch. Collective.
std::vector<ContactCounts> PlacementContactCounts(std::span<const PlacementServing> served,
                                                  std::size_t parts, MPI_Comm comm,
                                                  std::span<const std::uint8_t> booked)
{
  const double inf = std::numeric_limits<double>::infinity();
  // hi, lo: the departures' (part f) and the spreads' (part parts + f) margins (WR-R83);
  // sums: per part its refused and sliver placements, then its unread rows and placements.
  std::vector<double> sums(4 * parts, 0.0), hi(2 * parts, -inf), lo(2 * parts, inf);
  for (std::size_t i = 0; i < served.size(); i++)
  {
    const PlacementServing &s = served[i];
    const auto at = [&](std::size_t f) { return booked.empty() || booked[i * parts + f]; };
    for (std::size_t f = 0; f < parts; f++)  // WR-R50, at the placement's booked parts
    {
      sums.at(2 * parts + 2 * f) += at(f) ? static_cast<double>(s.unread_contacts) : 0.0;
      sums.at(2 * parts + 2 * f + 1) += (at(f) && s.unread_contacts > 0) ? 1.0 : 0.0;
    }
    for (std::size_t f = 0;
         s.by == ServedBy::kStoredModel && f < parts && f < s.fields.size(); f++)
    {
      if (!at(f))
      {
        continue;
      }
      const double d = s.fields[f].contact;
      const bool refused = d > kRoundOffBar;  // WR-R83; NaN: not read, never refused
      sums.at(2 * f) += refused ? 1.0 : 0.0;
      sums.at(2 * f + 1) += (s.sliver && !refused) ? 1.0 : 0.0;
      lo.at(f) = refused ? std::min(lo[f], d) : lo[f];
      hi.at(f) = (!refused && std::isfinite(d)) ? std::max(hi[f], d) : hi[f];
      const double g = s.fields[f].groups.spread_over_drive;
      const std::size_t gi = parts + f;
      lo.at(gi) = (g > kRoundOffBar) ? std::min(lo[gi], g) : lo[gi];
      hi.at(gi) = (g <= kRoundOffBar) ? std::max(hi[gi], g) : hi[gi];
    }
  }
  Mpi::GlobalSum(static_cast<int>(sums.size()), sums.data(), comm);
  Mpi::GlobalMax(static_cast<int>(hi.size()), hi.data(), comm);
  Mpi::GlobalMin(static_cast<int>(lo.size()), lo.data(), comm);
  std::vector<ContactCounts> out(parts);
  for (std::size_t f = 0; f < parts; f++)
  {
    out[f].placements = sums[2 * f], out[f].placements_sliver = sums[2 * f + 1];
    out[f].unread_rows = sums[2 * parts + 2 * f],
    out[f].unread_placements = sums[2 * parts + 2 * f + 1];
    out[f].largest_passing =
        (hi[f] > -inf) ? hi[f] : std::numeric_limits<double>::quiet_NaN();
    out[f].smallest_refused =
        (lo[f] < inf) ? lo[f] : std::numeric_limits<double>::quiet_NaN();
    out[f].spread_largest_passing =
        (hi[parts + f] > -inf) ? hi[parts + f] : std::numeric_limits<double>::quiet_NaN();
    out[f].spread_smallest_refused =
        (lo[parts + f] < inf) ? lo[parts + f] : std::numeric_limits<double>::quiet_NaN();
  }
  return out;
}

}  // namespace

std::string PackServedPlacements(const std::vector<ServedPlacement> &list)
{
  Writer w;
  w.Put(static_cast<std::int64_t>(list.size()));
  for (const auto &sp : list)
  {
    w.Put(sp.owner), w.Put(static_cast<std::int64_t>(sp.candidates.size()));
    for (const auto &c : sp.candidates)
    {
      PutPlacement(w, c.placement);
      w.Put(c.placed.origin), w.Put(c.placed.frame), w.Put(c.placed.z_member);
      w.Put(c.placed.z0), w.Put(c.placed.s_z), w.Put(c.stretch);
    }
    w.Put(sp.taken), w.Put(sp.sub_slots), w.Put(sp.uncovered), w.Put(sp.excess);
  }
  return std::move(w.out);
}

std::vector<ServedPlacement> UnpackServedPlacements(std::string_view bytes)
{
  Reader r{bytes};
  std::vector<ServedPlacement> list(r.Size(2 * sizeof(std::int64_t)));
  for (auto &sp : list)
  {
    r.Get(sp.owner);
    sp.candidates.resize(r.Size(sizeof(std::int64_t)));
    for (auto &c : sp.candidates)
    {
      GetPlacement(r, c.placement);
      r.Get(c.placed.origin), r.Get(c.placed.frame), r.Get(c.placed.z_member);
      r.Get(c.placed.z0), r.Get(c.placed.s_z), r.Get(c.stretch);
    }
    r.Get(sp.taken), r.Get(sp.sub_slots), r.Get(sp.uncovered), r.Get(sp.excess);
  }
  if (r.at != bytes.size())
  {
    throw std::runtime_error("the serving's placement bytes run past their list");
  }
  return list;
}

namespace
{

// One served stretch's bytes (PackServedStretches's, after its count).
void PutServedStretch(Writer &w, const ServedStretch &s)
{
  w.Put(s.owner), w.Put(s.run), w.Put(s.by), w.Put(s.builds), w.Put(s.unread_places);
  PutStretch(w, s.stretch);
}

}  // namespace

std::string PackServedStretches(const std::vector<ServedStretch> &list)
{
  Writer w;
  w.Put(static_cast<std::int64_t>(list.size()));
  for (const auto &s : list)
  {
    PutServedStretch(w, s);
  }
  return std::move(w.out);
}

std::vector<ServedStretch> UnpackServedStretches(std::string_view bytes)
{
  Reader r{bytes};
  std::vector<ServedStretch> list(r.Size(2 * sizeof(std::int64_t)));
  for (auto &s : list)
  {
    r.Get(s.owner), r.Get(s.run), r.Get(s.by), r.Get(s.builds), r.Get(s.unread_places);
    GetStretch(r, s.stretch);
  }
  if (r.at != bytes.size())
  {
    throw std::runtime_error("the serving's stretch bytes run past their list");
  }
  return list;
}

std::string PackServedCovers(const std::vector<ServedCover> &list)
{
  Writer w;
  w.Put(static_cast<std::int64_t>(list.size()));
  for (const auto &c : list)
  {
    w.Put(PackServedPlacements({c.placement})), w.Put(c.cover);
    w.Put(c.spans), w.Put(c.span_unit);
  }
  return std::move(w.out);
}

std::vector<ServedCover> UnpackServedCovers(std::string_view bytes)
{
  Reader r{bytes};
  std::vector<ServedCover> list(r.Size(2 * sizeof(std::int64_t)));
  for (auto &c : list)
  {
    std::string placement;
    r.Get(placement), r.Get(c.cover), r.Get(c.spans), r.Get(c.span_unit);
    auto one = UnpackServedPlacements(placement);
    if (one.size() != 1)
    {
      throw std::runtime_error("the serving's cover bytes hold no one placement");
    }
    c.placement = std::move(one[0]);
  }
  if (r.at != bytes.size())
  {
    throw std::runtime_error("the serving's cover bytes run past their list");
  }
  return list;
}

namespace
{

// The foot x mapped into the taken candidate's build frame (FootInCover's and FootSubSlot's
// one rule): MappedStretchOf as the plan maps the owner's stretch, z the mapped stretch's.
std::array<double, 3> CoverPoint(const ServedCover &cover, const Point3 &x, double to_um)
{
  const ServedCandidate &c = cover.placement.candidates.at(0);
  const auto mapped = MappedStretchOf(c.placed, {{{x[0] * to_um, x[1] * to_um}}});
  const double z = (c.stretch.empty() || c.stretch[0].size() < 3) ? 0.0 : c.stretch[0][2];
  return {mapped.at(0).at(0)[0], mapped.at(0).at(0)[1], z};
}

}  // namespace

bool FootInCover(const ServedCover &cover, const Point3 &x, double to_um)
{
  const auto p = CoverPoint(cover, x, to_um);
  return CoveredOnStretch(cover.placement.candidates.at(0).stretch, cover.cover, p.data());
}

std::int64_t FootSubSlot(const ServedCover &cover, const Point3 &x, double to_um)
{
  const auto p = CoverPoint(cover, x, to_um);
  const auto [line, k] =
      SpanOnStretch(cover.placement.candidates.at(0).stretch, cover.spans, p.data());
  if (k < 0)
  {
    return -1;
  }
  const auto &units = cover.span_unit.at(static_cast<std::size_t>(line));
  if (static_cast<std::size_t>(k) >= units.size())
  {
    throw std::logic_error("the serving's cover: a span without its unit");
  }
  return units[static_cast<std::size_t>(k)];
}

namespace
{

// THE SECTION PASS-OVER's test of one candidate: held as an accepted BUILT section with its
// arrays and a 1D wall (StretchFallback's tests of the build, in its order).
bool ServesAsSection(const HeldEntries &held, const std::string &name)
{
  const auto it = held.builds.find(name);
  if (it == held.builds.end())
  {
    return false;
  }
  const auto &b = it->second;
  return !b.refusal && b.prepared.accepted && b.row.family == "SECTION" &&
         b.row.state == "BUILT" && b.has_arrays && b.stored.wall_dimension == 1;
}

// The root's placements to their ranks (rank_of, EntryBlocks's), each rank's in plan order.
std::vector<ServedPlacement> ScatterPlacements(const std::vector<ServedPlacement> &all,
                                               const std::vector<int> &rank_of,
                                               MPI_Comm comm)
{
  const int P = Mpi::Size(comm);
  std::vector<char> data;
  std::vector<std::int64_t> counts(static_cast<std::size_t>(P), 0);
  if (Mpi::Root(comm))
  {
    // One bucketing pass (WR-R77 m7): each placement to its rank's list, in plan order; a
    // rank_of outside [0, P) places it on no rank (as before).
    std::vector<std::vector<std::size_t>> of_rank(static_cast<std::size_t>(P));
    for (std::size_t i = 0; i < all.size(); i++)
    {
      if (rank_of[i] >= 0 && rank_of[i] < P)
      {
        of_rank[static_cast<std::size_t>(rank_of[i])].push_back(i);
      }
    }
    for (int r = 0; r < P; r++)
    {
      std::vector<ServedPlacement> block;
      for (const std::size_t i : of_rank[static_cast<std::size_t>(r)])
      {
        block.push_back(all[i]);
      }
      const std::string bytes = PackServedPlacements(block);
      data.insert(data.end(), bytes.begin(), bytes.end());
      counts[static_cast<std::size_t>(r)] = static_cast<std::int64_t>(bytes.size());
    }
  }
  const auto mine = Mpi::ScattervLarge(data, counts, 0, comm);
  return UnpackServedPlacements(std::string_view(mine.data(), mine.size()));
}

// The root's booked flags (`booked`: plan placement x part) of the placements placed
// (`placed_at` their plan indices, rank_of their ranks) to their ranks, each rank's in its
// block's order (ScatterPlacements' bucketing).
std::vector<std::uint8_t> ScatterBlockFlags(const std::vector<std::uint8_t> &booked,
                                            const std::vector<std::size_t> &placed_at,
                                            const std::vector<int> &rank_of,
                                            std::size_t parts, MPI_Comm comm)
{
  const int P = Mpi::Size(comm);
  std::vector<std::vector<std::uint8_t>> of_rank(
      Mpi::Root(comm) ? static_cast<std::size_t>(P) : 0);
  for (std::size_t j = 0; j < placed_at.size() && !of_rank.empty(); j++)
  {
    for (std::size_t f = 0; rank_of[j] >= 0 && rank_of[j] < P && f < parts; f++)
    {
      of_rank[static_cast<std::size_t>(rank_of[j])].push_back(
          booked.at(placed_at[j] * parts + f));
    }
  }
  std::vector<std::uint8_t> data;
  std::vector<std::int64_t> counts(static_cast<std::size_t>(P), 0);
  for (std::size_t r = 0; r < of_rank.size(); r++)
  {
    data.insert(data.end(), of_rank[r].begin(), of_rank[r].end());
    counts[r] = static_cast<std::int64_t>(of_rank[r].size());
  }
  return Mpi::ScattervLarge(data, counts, 0, comm);
}

// A 3D owner's record at a part where it is not booked: raw under kNotPlacedWord.
ServedRecord NotPlacedRecord(std::int64_t owner, std::int64_t row, std::size_t f)
{
  ServedRecord out;
  out.record.owner = owner, out.record.row = row;
  out.record.field = {static_cast<std::int32_t>(f), 0};
  out.record.by = ServedBy::kRaw, out.record.word = kNotPlacedWord;
  return out;
}

// A rank's vertex box `q` (6 doubles: low, then high) meets a run's box `b`: the deal's
// one test and the count's.
bool BoxesMeet(const double *q, const std::array<double, 6> &b)
{
  return q[3] >= b[0] && q[4] >= b[1] && q[5] >= b[2] && q[0] <= b[3] && q[1] <= b[4] &&
         q[2] <= b[5];
}

// A box with a point (low <= high on every axis; false for an empty or NaN box).
bool BoxFilled(const double *b)
{
  return b[0] <= b[3] && b[1] <= b[4] && b[2] <= b[5];
}

}  // namespace

// The root's deal: part[r] = the indices in `all` of rank r's runs (its own, and those
// whose StretchVertexBox meets its vertex box boxes[6 r ..]), increasing; dealt[i] = the
// other ranks run i goes to. The ranks a run's box is tested against come from a grid of
// the ranks' boxes (G = ceil(cbrt P) cells an axis over their hull; a coordinate's cell is
// non-decreasing in it, so two boxes that share a point share a cell): only the time of
// the deal depends on G, the exact test decides.
void DealStretchParts(const std::vector<ServedStretch> &all,
                      const std::vector<int> &rank_of, const std::vector<double> &boxes,
                      double tau, std::vector<std::vector<std::int64_t>> &part,
                      std::vector<std::int64_t> &dealt)
{
  const int P = static_cast<int>(part.size());
  if (rank_of.size() != all.size() || boxes.size() != 6 * part.size())
  {
    throw std::logic_error("not one rank a run or one vertex box a rank");
  }
  std::array<double, 6> hull = StretchVertexBox({}, 0.0);  // empty: +inf / -inf
  for (int r = 0; r < P; r++)
  {
    const double *b = &boxes[6 * static_cast<std::size_t>(r)];
    for (int c = 0; c < 3 && BoxFilled(b); c++)
    {
      hull[c] = std::min(hull[c], b[c]);
      hull[3 + c] = std::max(hull[3 + c], b[3 + c]);
    }
  }
  const int G = std::max(1, static_cast<int>(std::ceil(std::cbrt(double(P)))));
  const auto cell = [&](double x, int c)
  {
    const double h = (hull[3 + c] - hull[c]) / G;
    const double q = (h > 0.0) ? std::floor((x - hull[c]) / h) : 0.0;
    return (q >= G - 1) ? G - 1 : ((q > 0.0) ? static_cast<int>(q) : 0);
  };
  const auto cells_of = [&](const double *b, const auto &visit)
  {
    for (int x = cell(b[0], 0); x <= cell(b[3], 0); x++)
    {
      for (int y = cell(b[1], 1); y <= cell(b[4], 1); y++)
      {
        for (int z = cell(b[2], 2); z <= cell(b[5], 2); z++)
        {
          visit((static_cast<std::size_t>(x) * G + y) * G + z);
        }
      }
    }
  };
  std::vector<std::vector<int>> in_cell(static_cast<std::size_t>(G) * G * G);
  for (int r = 0; r < P; r++)
  {
    const double *b = &boxes[6 * static_cast<std::size_t>(r)];
    if (BoxFilled(b))
    {
      cells_of(b, [&](std::size_t k) { in_cell[k].push_back(r); });
    }
  }
  std::vector<std::int64_t> tested(static_cast<std::size_t>(P), -1);  // the last run
  dealt.assign(all.size(), 0);
  for (std::size_t i = 0; i < all.size(); i++)
  {
    const auto at = static_cast<std::int64_t>(i);
    if (rank_of[i] < 0 || rank_of[i] >= P)
    {
      throw std::logic_error("a run's rank is not a rank of the run");
    }
    const auto own = static_cast<std::size_t>(rank_of[i]);
    part[own].push_back(at), tested[own] = at;
    const auto b = StretchVertexBox(all[i].stretch.polyline, tau);
    if (!BoxFilled(b.data()))
    {
      continue;  // no point: no vertex meets it
    }
    cells_of(b.data(),
             [&](std::size_t k)
             {
               for (const int r : in_cell[k])
               {
                 if (tested[r] != at && BoxesMeet(&boxes[6 * std::size_t(r)], b))
                 {
                   part[r].push_back(at), dealt[i]++;
                 }
                 tested[r] = at;
               }
             });
  }
}

namespace
{

// A run's served energies per sub-interval of `at` at part f (the per-entry rows' units,
// W4d): SUM w_j E_T(j) over its p + 1 stations (set 0) in Gauss order, the station sums'
// own products; a sub-interval holding a clipped station 0 (left out, WR-R9); none where a
// station holds no energies at f.
std::vector<std::array<double, kServedTypes>>
SubIntervalEnergies(const StretchApplication &app, const StretchStations &at, std::size_t f)
{
  const auto &st = at.stations;
  if (at.breakpoints.size() < 2 || app.stations.size() != st.size())
  {
    return {};
  }
  std::vector<char> left_out(at.breakpoints.size() - 1, 0);
  for (std::size_t j = 0; j < st.size(); j++)
  {
    if (app.stations[j].fields.size() <= f)
    {
      return {};
    }
    left_out.at(st[j].interval) |= app.stations[j].clipped ? 1 : 0;
  }
  std::vector<std::array<double, kServedTypes>> out(left_out.size(),
                                                    std::array<double, kServedTypes>{});
  for (std::size_t j = 0; j < st.size(); j++)
  {
    if (st[j].set != 0 || left_out[st[j].interval] != 0)
    {
      continue;
    }
    for (std::size_t t = 0; t < kServedTypes; t++)
    {
      for (const TypeEnergy &e : app.stations[j].fields[f].energies)
      {
        if (e.type == kServedTypeNames[t])
        {
          out[st[j].interval][t] += st[j].weight * e.energy;
        }
      }
    }
  }
  return out;
}

// A run's cell form energy at part f (W5; page F8): SUM w_j a_j^T D a_j (ResponseEnergy on
// the section's one owned sub-slot's D) over its p + 1 stations (set 0) in Gauss order,
// the stations of a left-out sub-interval adding none (SubIntervalEnergies' rule); a
// station's term as the walk formed it where it did (its amplitudes then dropped).
double RunCellEnergy(const StretchApplication &app, const StretchStations &at,
                     std::size_t f, const StoredCell &cell)
{
  const auto &st = at.stations;
  if (at.breakpoints.size() < 2 || app.stations.size() != st.size())
  {
    return 0.0;
  }
  std::vector<char> left_out(at.breakpoints.size() - 1, 0);
  for (std::size_t j = 0; j < st.size(); j++)
  {
    left_out.at(st[j].interval) |= app.stations[j].clipped ? 1 : 0;
  }
  double energy = 0.0;
  for (std::size_t j = 0; j < st.size(); j++)
  {
    if (st[j].set == 0 && left_out[st[j].interval] == 0)
    {
      const auto &x = app.stations[j].fields.at(f);
      energy +=
          st[j].weight *
          (x.cell ? *x.cell : OwnedCellEnergy(cell, x.amplitudes, std::vector<int>{0}));
    }
  }
  return energy;
}

// A run holds a piece where one of its sub-intervals is kept (WR-R77 (iv)): a sub-interval
// holding a clipped station is left out (SubIntervalEnergies' and RunCellEnergy's rule).
bool RunHoldsPiece(const StretchApplication &app, const StretchStations &at)
{
  const auto &st = at.stations;
  std::vector<char> left_out(at.breakpoints.size() < 2 ? 0 : at.breakpoints.size() - 1, 0);
  for (std::size_t j = 0; j < st.size() && j < app.stations.size(); j++)
  {
    left_out.at(st[j].interval) |= app.stations[j].clipped ? 1 : 0;
  }
  return std::find(left_out.begin(), left_out.end(), 0) != left_out.end();
}

// One record a part of an applied section run: its cause, or raw by its word (the
// application's fallback) or by CONDUCTORS at that part; served: the p + 1 station sums by
// Type; departure: its groups' largest spread there (V); the cell form's word and, where
// D-READ, its energy (RunCellEnergy), else one piece without D (W5). `cell`: the held
// section's cell form (none: not held).
std::vector<ServedRecord> RecordsOfRun(const ServedStretch &s,
                                       const StretchApplication &app,
                                       const StretchStations &at, std::int64_t row,
                                       std::size_t parts, const StoredCell *cell)
{
  std::vector<ServedRecord> out;
  for (std::size_t f = 0; f < parts; f++)
  {
    ServedRecord &sr = out.emplace_back();
    OwnerRecord &o = sr.record;
    sr.run = s.run;
    o.owner = s.owner, o.row = row, o.field = {static_cast<std::int32_t>(f), 0};
    o.by = s.by;
    if (!app.fallback.empty())
    {
      o.by = ServedBy::kRaw, o.word = app.fallback;
      continue;
    }
    for (const double spread : app.groups.at(f).spread)
    {
      o.departure = std::max(o.departure, spread);
    }
    if (app.groups[f].conductors)
    {
      o.by = ServedBy::kRaw, o.word = kConductorsWord;
      continue;
    }
    o.served = RunServedSums(app, at, f, s.run);
    sr.units = SubIntervalEnergies(app, at, f);
    sr.pieces = RunHoldsPiece(app, at) ? 1 : 0;
    sr.cell_word = (cell != nullptr) ? CellStateWord(*cell) : std::string();
    if (cell != nullptr && cell->state == CellState::kRead)
    {
      o.cell_stored = RunCellEnergy(app, at, f, *cell);
      continue;
    }
    o.pieces_without_d = 1;
  }
  return out;
}

}  // namespace

std::string DealtRunsNotDealt(const DealtStretches &dealt,
                              std::span<const std::int64_t> went,
                              std::span<const double> boxes, double tau, int rank)
{
  const std::size_t P = boxes.size() / 6;
  if (went.size() != dealt.list.size() || dealt.rank_of.size() != dealt.list.size())
  {
    return "the section pass's dealt runs are not one rank and one count a run\n";
  }
  for (std::size_t k = 0; k < dealt.list.size(); k++)
  {
    if (dealt.rank_of.at(k) != rank)
    {
      continue;
    }
    const auto b = StretchVertexBox(dealt.list[k].stretch.polyline, tau);
    std::int64_t need = 0;
    for (std::size_t r = 0; r < P; r++)
    {
      need += (static_cast<int>(r) != rank && BoxesMeet(&boxes[6 * r], b)) ? 1 : 0;
    }
    if (need != went[k])
    {
      return fmt::format("the section pass's run {} (rank {}) is needed by the vertices of "
                         "{} other ranks and was dealt to {}\n",
                         dealt.global.at(k), rank, need, went[k]);
    }
  }
  return {};
}

DealtStretches DealServedStretches(const std::vector<ServedStretch> &all,
                                   const std::vector<int> &rank_of,
                                   const std::array<double, 6> &mine, double tau,
                                   MPI_Comm comm)
{
  const int P = Mpi::Size(comm), rank = Mpi::Rank(comm);
  const bool root = Mpi::Root(comm);
  std::vector<double> boxes(6 * static_cast<std::size_t>(P));  // every rank's vertex box
  Mpi::Allgather(6, mine.data(), boxes.data(), comm);
  std::vector<std::vector<std::int64_t>> part(root ? static_cast<std::size_t>(P) : 0);
  std::vector<std::int64_t> dealt;  // the root's: the other ranks a run goes to
  Writer whole, near;               // the root's: each run packed once, in two forms
  std::vector<std::size_t> at_whole = {0},
                           at_near = {0};  // run i's bytes: [at[i], at[i+1])
  std::string error;
  try  // the root's deal; a throw empties every part and is told after the rounds
  {
    if (root)
    {
      DealStretchParts(all, rank_of, boxes, tau, part, dealt);
      ServedStretch form;  // the near form: an empty run with the polyline and the ends
      for (std::size_t i = 0; i < all.size(); i++)
      {
        PutServedStretch(whole, all[i]);
        at_whole.push_back(whole.out.size());
        if (dealt[i] > 0)
        {
          form.stretch.polyline = all[i].stretch.polyline;
          form.stretch.xi0 = all[i].stretch.xi0, form.stretch.xi1 = all[i].stretch.xi1;
          PutServedStretch(near, form);
        }
        at_near.push_back(near.out.size());
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("the section pass's runs dealt to their ranks: ") + e.what() + "\n";
    part.assign(part.size(), {});
  }
  // THE ROUNDS: the root packs the pieces of the next ranks until the round holds the
  // packed list's bytes (beyond one piece); a rank reads its one piece.
  DealtStretches out;
  std::vector<std::int64_t> went;  // this rank's: the other ranks each run went to
  std::vector<char> data;
  std::vector<std::int64_t> counts(static_cast<std::size_t>(P), 0);
  const std::size_t bound = std::max<std::size_t>(whole.out.size(), 1);
  int pieces = 0;  // the pieces this rank read (one)
  for (int next = 0;;)
  {
    int more = (root && next < P) ? 1 : 0;
    Mpi::Broadcast(1, &more, 0, comm);
    if (more == 0)
    {
      break;
    }
    out.rounds++, data.clear(), std::fill(counts.begin(), counts.end(), 0);
    while (root && next < P && (data.empty() || data.size() < bound))
    {
      auto &ids = part[static_cast<std::size_t>(next)];
      std::vector<int> ranks;
      std::vector<std::int64_t> to;  // an own run's other ranks; 0 for a near run
      auto body = static_cast<std::int64_t>(sizeof(std::int64_t));
      for (const auto i : ids)
      {
        const auto u = static_cast<std::size_t>(i);
        ranks.push_back(rank_of[u]);
        const bool own = ranks.back() == next;
        to.push_back(own ? dealt[u] : 0);
        body += static_cast<std::int64_t>(own ? at_whole[u + 1] - at_whole[u]
                                              : at_near[u + 1] - at_near[u]);
      }
      Writer w;  // the piece: the indices, the ranks, the counts, then the runs' bytes
      w.Put(ids), w.Put(ranks), w.Put(to);
      w.Put(body), w.Put(static_cast<std::int64_t>(ids.size()));  // PackServedStretches's
      for (std::size_t k = 0; k < ids.size(); k++)
      {
        const auto u = static_cast<std::size_t>(ids[k]);
        const auto &src = (ranks[k] == next) ? whole : near;
        const auto &at = (ranks[k] == next) ? at_whole : at_near;
        w.out.append(src.out, at[u], at[u + 1] - at[u]);
      }
      data.insert(data.end(), w.out.begin(), w.out.end());
      counts[static_cast<std::size_t>(next)] = static_cast<std::int64_t>(w.out.size());
      ids = {}, next++;
    }
    const auto piece = Mpi::ScattervLarge(data, counts, 0, comm);
    try
    {
      if (!piece.empty())
      {
        Reader r{std::string_view(piece.data(), piece.size())};
        std::string bytes;
        r.Get(out.global), r.Get(out.rank_of), r.Get(went), r.Get(bytes);
        out.list = UnpackServedStretches(bytes);
        out.bytes = static_cast<double>(piece.size()), pieces++;
        if (r.at != piece.size() || out.list.size() != out.global.size() ||
            out.rank_of.size() != out.global.size() || went.size() != out.global.size())
        {
          throw std::runtime_error("the serving's dealt runs are not one index, one rank "
                                   "and one count a run");
        }
      }
    }
    catch (const std::exception &e)
    {
      error += std::string(e.what()) + "\n";
    }
  }
  if (pieces != 1 && error.empty())
  {
    error = fmt::format("the section pass's runs dealt to their ranks: rank {} read {} "
                        "pieces, not one\n",
                        rank, pieces);
  }
  // THE COUNT (a run the root's grid leaves out of a rank whose vertex box meets it).
  for (std::size_t k = 0; k < out.list.size(); k++)
  {
    out.near += (out.rank_of[k] != rank) ? 1.0 : 0.0;
  }
  if (error.empty())
  {
    error = DealtRunsNotDealt(out, went, boxes, tau, rank);
  }
  StopOnAnyRank(comm, error);
  return out;
}

void RawIntervalsOf(const StretchApplication &app, const StretchStations &at,
                    const SectionStretch &s, ServedRun &out)
{
  const auto &b = at.breakpoints;
  if (b.size() < 2 || app.stations.size() != at.stations.size())
  {
    return;
  }
  std::vector<char> raw(b.size() - 1, 0);
  for (std::size_t j = 0; j < at.stations.size(); j++)
  {
    raw.at(at.stations[j].interval) |= app.stations[j].clipped ? 1 : 0;
  }
  const double L = s.xi1 - s.xi0;
  const auto offset = [&](std::size_t i)
  { return (i + 1 == b.size()) ? 1.0 : (b[i] - s.xi0) / L; };
  for (std::size_t i = 0; i < raw.size(); i++)
  {
    if (raw[i] != 0)
    {
      out.raw_intervals.push_back({offset(i), offset(i + 1)});
      out.raw_length += b[i + 1] - b[i];
    }
  }
}

std::array<double, kServedTypes> RunServedSums(const StretchApplication &app,
                                               const StretchStations &at, std::size_t f,
                                               std::int64_t run)
{
  const auto &sums = app.sums.at(f)[0];
  std::array<double, kServedTypes> out{};
  if (sums.empty() && !at.stations.empty() && app.stations.size() == at.stations.size())
  {
    std::vector<char> left_out;
    for (std::size_t j = 0; j < at.stations.size(); j++)
    {
      left_out.resize(std::max(left_out.size(), at.stations[j].interval + 1), 0);
      left_out[at.stations[j].interval] |= app.stations[j].clipped ? 1 : 0;
    }
    const bool kept =
        std::any_of(at.stations.begin(), at.stations.end(), [&](const Station &st)
                    { return st.set == 0 && left_out[st.interval] == 0; });
    if (!kept)
    {
      return out;
    }
  }
  for (std::size_t t = 0; t < kServedTypes; t++)
  {
    const auto e = std::find_if(sums.begin(), sums.end(), [&](const TypeEnergy &x)
                                { return x.type == kServedTypeNames[t]; });
    if (e == sums.end())
    {
      throw std::logic_error(fmt::format("run {}: its served section stores no {} "
                                         "response in its owned slot",
                                         run, kServedTypeNames[t]));
    }
    out[t] = e->energy;
  }
  return out;
}

void SubIntervalEndsOf(const StretchApplication &app, const StretchStations &at,
                       const SectionStretch &s, ServedRun &out)
{
  const auto &b = at.breakpoints;
  if (b.size() < 2 || app.stations.size() != at.stations.size())
  {
    return;
  }
  const double L = s.xi1 - s.xi0;
  for (std::size_t i = 0; i < b.size(); i++)
  {
    out.ends.push_back((i + 1 == b.size()) ? 1.0 : (b[i] - s.xi0) / L);
  }
}

double MeanPlacementTriangles(const ServingRoute &route, const StoreReadOptions &options,
                              MPI_Comm comm)
{
  const auto started = std::chrono::steady_clock::now();
  std::vector<Placement> list;  // the plan's placements by their candidates (the root's)
  StoreIndex index;
  try  // the root's: a defect here leaves the list empty (the serving tells it itself)
  {
    if (Mpi::Root(comm))
    {
      const ServingPlan plan = PlanServing(route);
      index = ReadStoreIndex(route.store, options);
      list.resize(plan.placements.size());
      for (std::size_t i = 0; i < list.size(); i++)
      {
        for (const auto &c : plan.placements[i].candidates)
        {
          list[i].candidates.push_back({c.placement.build, c.placement.reading});
        }
      }
    }
  }
  catch (const std::exception &)
  {
    list.clear();
  }
  auto n = static_cast<std::int64_t>(list.size());  // every rank: the list's size
  Mpi::Broadcast(1, &n, 0, comm);
  list.resize(static_cast<std::size_t>(n));
  const auto work = PlacementWork(route.store, index, list, comm);
  double sum = 0.0, count = 0.0;
  for (const auto w : work)
  {
    sum += static_cast<double>(std::max<std::int64_t>(w, 0)), count += (w > 0) ? 1.0 : 0.0;
  }
  const double mean = (count > 0.0) ? sum / count : 0.0;
  PrintServingStage(comm,
                    fmt::format("the batch law's read (the plan's mean placement: {:.1f} "
                                "stored triangles over {:.0f} placements of {})",
                                mean, count, n),
                    started);
  return mean;
}

std::vector<int> RanksByNodeOrder(std::span<const int> node, std::span<const int> index)
{
  const std::size_t P = node.size();
  std::set<std::pair<int, int>> named;
  for (std::size_t r = 0; r < P && index.size() == P; r++)
  {
    named.insert({node[r], index[r]});
  }
  if (index.size() != P || named.size() != P)
  {
    throw std::runtime_error("the deal spread by node: the ranks' nodes and places there "
                             "do not name each rank once");
  }
  std::vector<int> order(P);
  for (std::size_t r = 0; r < P; r++)
  {
    order[r] = static_cast<int>(r);
  }
  const auto key = [&](int r)
  {
    const auto k = static_cast<std::size_t>(r);
    return std::pair(index[k], node[k]);
  };
  std::sort(order.begin(), order.end(), [&](int a, int b) { return key(a) < key(b); });
  return order;
}

std::vector<int> DealBlocksByNode(std::span<const int> rank_of, const NodeMap &nodes)
{
  const auto by_node = RanksByNodeOrder(nodes.node, nodes.index);
  std::vector<int> dealt;
  dealt.reserve(rank_of.size());
  for (const int b : rank_of)
  {
    dealt.push_back(by_node.at(static_cast<std::size_t>(b)));
  }
  return dealt;
}

namespace
{

// THE SECTION PASS'S PARTS (log only): per part a rank's own seconds (read before the
// collective that ends the part where one does), the most over the ranks with its rank and
// the least.
void PrintSectionPassParts(MPI_Comm comm, const std::array<double, 4> &seconds)
{
  const int P = Mpi::Size(comm);
  std::vector<double> all(Mpi::Root(comm) ? 4 * static_cast<std::size_t>(P) : 0);
  MPI_Gather(seconds.data(), 4, MPI_DOUBLE, all.data(), 4, MPI_DOUBLE, 0, comm);
  const std::array<const char *, 4> names = {"the stations",
                                             "the sections read and their group points",
                                             "the application", "the hook and the records"};
  std::string words;
  for (std::size_t k = 0; k < 4 && Mpi::Root(comm); k++)
  {
    std::size_t most = 0;
    double least = all[k];
    for (std::size_t r = 0; r < static_cast<std::size_t>(P); r++)
    {
      most = (all[4 * r + k] > all[4 * most + k]) ? r : most;
      least = std::min(least, all[4 * r + k]);
    }
    words += fmt::format("{}{} {:.2f} s at most (rank {}), {:.2f} s at least",
                         (k > 0) ? "; " : "", names[k], all[4 * most + k], most, least);
  }
  Mpi::Print(comm,
             "Identification v2 serving, the section pass's parts (a rank's own "
             "seconds): {}\n",
             words);
}

template <typename T>
double BytesOf(const std::vector<T> &v)
{
  return static_cast<double>(v.size() * sizeof(T));
}

// A run's application's bytes and, of them, its stations' amplitudes', as their vectors'
// sizes (log only).
std::array<double, 2> ApplicationBytes(const StretchApplication &a)
{
  std::array<double, 2> n = {BytesOf(a.stations) + BytesOf(a.groups) + BytesOf(a.sums) +
                                 BytesOf(a.contact) + BytesOf(a.spread) +
                                 BytesOf(a.knot_edges),
                             0.0};
  for (const auto &s : a.stations)
  {
    n[0] += BytesOf(s.fields);
    for (const auto &f : s.fields)
    {
      n[0] += BytesOf(f.load) + BytesOf(f.amplitudes) + BytesOf(f.energies);
      n[1] += BytesOf(f.amplitudes);
    }
  }
  for (const auto &g : a.groups)
  {
    n[0] += BytesOf(g.potential) + BytesOf(g.spread);
  }
  for (const auto &s : a.sums)
  {
    n[0] += BytesOf(s[0]) + BytesOf(s[1]);
  }
  return n;
}

// The dealt runs', their stretches' and stations' bytes, as their vectors' sizes (log
// only).
double RunsBytes(const std::vector<ServedStretch> &list,
                 const std::vector<SectionStretch> &stretches,
                 const std::vector<StretchStations> &stations)
{
  double n = BytesOf(list) + BytesOf(stretches) + BytesOf(stations);
  const auto stretch = [&n](const SectionStretch &s)
  {
    n += BytesOf(s.polyline) + BytesOf(s.group_points) + BytesOf(s.places_xi) +
         BytesOf(s.unread_places);
    for (const auto &g : s.group_points)
    {
      n += BytesOf(g);
    }
  };
  for (const auto &r : list)
  {
    stretch(r.stretch);
    n += BytesOf(r.builds) + BytesOf(r.unread_places);
  }
  std::for_each(stretches.begin(), stretches.end(), stretch);
  for (const auto &s : stations)
  {
    n += BytesOf(s.breakpoints) + BytesOf(s.stations);
  }
  return n;
}

// A held build's bytes as its vectors' sizes (log only; the entry's JSON tree is not
// counted): [0] the heavy members (the stored rows, the responses' Q, the prepared rows and
// masses, the segments and the sheet flags), [1] the other arrays.
std::array<double, 2> HeldBuildBytes(const StoredBuild &build)
{
  const auto &s = build.stored;
  const auto &p = build.prepared;
  std::array<double, 2> n = {
      BytesOf(s.rows) + BytesOf(p.mode_row) + BytesOf(p.lift_row) +
          BytesOf(p.mass_reference) + BytesOf(p.mass_lift) + BytesOf(build.sheet),
      BytesOf(s.X) + BytesOf(s.cells) + BytesOf(s.group) + BytesOf(s.row_kind) +
          BytesOf(s.row_group) + BytesOf(s.check_combination) +
          BytesOf(build.check2_combination) + BytesOf(build.check_energies) +
          BytesOf(build.cell.DM0) + BytesOf(build.cell.DM1)};
  for (const auto &r : s.responses)
  {
    n[0] += BytesOf(r.Q);
  }
  for (const auto &x : build.segments)
  {
    n[0] += BytesOf(x);
  }
  for (const auto &c : build.components)
  {
    n[1] += BytesOf(c.sheet_groups) + BytesOf(c.contact_groups);
  }
  for (const auto &c : build.cell.sub_slots)
  {
    n[1] += BytesOf(c.D) + BytesOf(c.DX) + BytesOf(c.VM) + BytesOf(c.MR);
  }
  return n;
}

// THE SECTION PASS'S BYTES BY HOLDER (log only: no value, count or choice reads it): a
// rank's `h`, each holder at its largest, summed over the ranks and the most a rank;
// printed after the pass's last part (its two reductions follow the pass's last
// collective).
void PrintSectionPassBytes(MPI_Comm comm, const std::array<double, 15> &h)
{
  auto sum = h, most = h;
  Mpi::GlobalSum(15, sum.data(), comm);
  Mpi::GlobalMax(15, most.data(), comm);
  const std::array<const char *, 15> names = {
      "the sections' heavy members",
      "their residue",
      "the applications",
      "of them the stations' amplitudes",
      "the walked pieces",
      "the exchange's records sent",
      "got",
      "the pieces by item",
      "the seeds",
      "the knot edges",
      "the dealt runs, stretches and stations",
      "the walk's and the locator's tables",
      "the seeds, their records and the walked lists held when the values' exchange starts",
      "the ranks' high water before the pass",
      "after it"};
  std::string words;
  for (std::size_t k = 0; k < names.size(); k++)
  {
    words += fmt::format("{}{} {:.3f} ({:.3f})", (k > 0) ? ", " : "", names[k],
                         sum[k] / 1e9, most[k] / 1e9);
  }
  Mpi::Print(comm,
             "Identification v2 serving, the section pass's bytes by holder (summed over "
             "the ranks, the most a rank; GB): {}\n",
             words);
}

}  // namespace

std::string StoredModelsStageLine(double held, std::size_t distinct, double rows,
                                  std::size_t index_rows, double given_bytes,
                                  const std::string &chunk_words, const ChunkRounds &rounds)
{
  return fmt::format(
      "the stored models (each placement by its candidates' builds, over the "
      "ranks; builds held {:.0f} summed over the ranks, {} distinct; index rows "
      "held {:.0f} summed over the ranks, of {} on the root; {:.3f} GB given "
      "back after them, summed over the ranks; {}; {:.0f} rounds of the walk (by where the "
      "placements' cells are: the rounds' most triangles a rank's cells receive, summed, "
      "{:.0f}, the most in all {:.0f}), {:.0f} placements above a chunk, each a round "
      "of its own){}",
      held, distinct, rows, index_rows, given_bytes / 1e9, chunk_words, rounds.rounds,
      rounds.load[0], rounds.load[1], rounds.above,
      LibraryChangedWords(rounds.refused_by_hash));
}

std::string SectionPassStageLine(double held, std::size_t distinct, double rows,
                                 double given_bytes, const HashRefusals &refused)
{
  return fmt::format(
      "the section pass (the runs over the ranks; sections held {:.0f} summed "
      "over the ranks, {} distinct; index rows held {:.0f} summed over the ranks; "
      "{:.3f} GB given back after them, summed over the ranks){}",
      held, distinct, rows, given_bytes / 1e9, LibraryChangedWords(refused));
}

ServedEnergies ServeEnergies(mfem::ParMesh &mesh, const ServingRoute &route,
                             const ServingPlan &plan, const StoreReadOptions &options,
                             std::span<const mfem::ParGridFunction *const> fields,
                             std::span<const double> excitation,
                             const ServingRunSettings &settings,
                             const ChunkConsumer &consumer, std::size_t field_parts,
                             const SectionConsumer &section_consumer,
                             std::span<const mfem::ParGridFunction *const> section_fields,
                             const SectionIntegrand &integrand, PlacingBooked *placing)
{
  MPI_Comm comm = mesh.GetComm();
  const bool root = Mpi::Root(comm);
  const int P = Mpi::Size(comm), rank = Mpi::Rank(comm);
  auto lap = std::chrono::steady_clock::now();  // the stage lines (WR-R25 (A))
  const auto stage = [&](std::string_view what)
  { PrintServingStage(comm, what, lap), lap = std::chrono::steady_clock::now(); };
  auto stage_lap = lap;  // the stored models' stage outside its rounds (log only)
  std::array<double, kStoredModelsStagePartNames.size()> stage_s = {};
  const auto stage_part = [&](std::size_t k)
  {
    const auto now = std::chrono::steady_clock::now();
    stage_s.at(k) += std::chrono::duration<double>(now - stage_lap).count(),
        stage_lap = now;
  };
  const std::size_t parts = (field_parts == 0) ? fields.size() : field_parts;
  std::string error;
  StoreIndex index;  // M2 (WR-R58): the whole index, read on the root alone
  try
  {
    if (root)
    {
      index = ReadStoreIndex(route.store, options);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  StopOnAnyRank(comm, error);
  // THE PLACEMENTS PLACED (the root's list, before any round): those booked at a part
  // (`placed_at` their plan indices); without a booked table, the plan's.
  std::vector<ServedPlacement> placed_list;
  std::vector<std::size_t> placed_at;
  if (placing && root && placing->booked.size() != plan.placements.size() * parts)
  {
    error = "the booked table is not one flag a plan placement and part\n";
  }
  for (std::size_t i = 0; placing && root && error.empty() && i < plan.placements.size();
       i++)
  {
    const auto at = placing->booked.begin() + static_cast<std::ptrdiff_t>(i * parts);
    if (std::any_of(at, at + static_cast<std::ptrdiff_t>(parts),
                    [](std::uint8_t b) { return b != 0; }))
    {
      placed_list.push_back(plan.placements[i]), placed_at.push_back(i);
    }
  }
  StopOnAnyRank(comm, error);
  const std::vector<ServedPlacement> &to_place = placing ? placed_list : plan.placements;
  // THE STORED MODELS: each placement's work by its candidates' builds; the blocks.
  auto listed = static_cast<std::int64_t>(root ? to_place.size() : 0);
  Mpi::Broadcast(1, &listed, 0, comm);
  std::vector<Placement> work_list(static_cast<std::size_t>(listed));
  std::vector<std::string>
      first;  // M1 (WR-R58): each placement's first candidate, the root's
  std::set<std::string> distinct;  // every candidate's build, the root's
  for (std::size_t i = 0; root && i < work_list.size(); i++)
  {
    for (const auto &c : to_place[i].candidates)
    {
      work_list[i].candidates.push_back({c.placement.build, c.placement.reading});
      distinct.insert(c.placement.build);
    }
    first.push_back(work_list[i].candidates.empty() ? std::string()
                                                    : work_list[i].candidates[0].build);
  }
  stage_part(0);
  auto rank_of = EntryBlocks(PlacementWork(route.store, index, work_list, comm),
                             FirstCandidateRows(index, first, comm), P);
  const NodeMap nodes = NodeMapOf(comm);  // one a serving
  try  // THE DEAL SPREAD BY NODE: block b to its b-th rank
  {
    rank_of = DealBlocksByNode(rank_of, nodes);
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  StopOnAnyRank(comm, error);
  auto block = ScatterPlacements(to_place, rank_of, comm);
  if (placing)  // this rank's booked flags, in its block's order
  {
    placing->block = ScatterBlockFlags(placing->booked, placed_at, rank_of, parts, comm);
  }
  stage_part(1);
  const auto booked_at = [&](std::size_t i, std::size_t f)
  { return !placing || placing->block.at(i * parts + f) != 0; };
  std::vector<PlacementServing> served;
  double held_3d =
      0.0;  // the builds held summed over the ranks (M1's bound, its stage line)
  double rows_3d = 0.0;     // M2: the index rows held summed over the ranks
  std::string chunk_words;  // the chunk's law, for the stage line
  ChunkRounds rounds;       // the walk's rounds and the placements above a chunk
  {
    std::vector<std::string> names;  // every build the rank's block may read
    for (const auto &p : block)
    {
      for (const auto &c : p.candidates)
      {
        for (const auto &b : c.placement.candidates)
        {
          names.push_back(b.build);
        }
      }
    }
    StoreIndex block_rows;  // M2; its stop told on every rank (review A, MINOR-7)
    std::string rows_error;
    try
    {
      block_rows = IndexRowsOfNames(index, route.checked, names, comm);
    }
    catch (const std::exception &e)
    {
      rows_error = std::string(e.what()) + "\n";
    }
    StopOnAnyRank(comm, rows_error);
    rows_3d = static_cast<double>(block_rows.rows.size());
    HeldEntries held;  // the stored 3D models, dropped after their pass
    // THE CHUNK'S TRIANGLE BUDGET BY ITS BYTES (ChunkTriangleBudget; ChunkRankBytes: the
    // run's scale a rank with its floor, inside the share of the node's headroom): a stored
    // triangle's bytes counting the batch's field parts.
    ServingSettings models = settings.models;
    models.node = nodes.node.at(static_cast<std::size_t>(Mpi::Rank(comm)));
    const NodeHeadroom node = GetNodeHeadroom(comm, nullptr, &nodes);
    const double chunk = ChunkRankBytes(node.bytes, node.resident_least, node.ranks);
    models.triangle_budget = ChunkTriangleBudget(
        models.triangle_budget, parts,
        models.walk.record_visits ? kChunkBytesLines : kChunkBytesProjected, chunk);
    chunk_words = fmt::format(
        "chunks of at most {} stored triangles a rank (the byte law: {:.0f} bytes a rank's "
        "chunk, {} field parts; the headroom {:.0f} bytes on the node with the least, -1 "
        "not "
        "read: the least total {:.0f}, available {:.0f}, the resident {:.0f} to {:.0f}, "
        "the "
        "most ranks {})",
        models.triangle_budget, chunk, parts, node.bytes, node.total, node.available,
        node.resident_least, node.resident_most, node.ranks);
    stage_part(2);
    served = ServeStoredModels(mesh, block, held, route.store, block_rows, options, fields,
                               excitation, models, consumer, &rounds);
    held_3d = static_cast<double>(held.builds.size());
  }
  stage_lap = std::chrono::steady_clock::now();       // the rounds' own parts are theirs
  const double given_3d = GiveBackFreedMemory(comm);  // Q4: the held models' pages
  Mpi::GlobalSum(1, &held_3d, comm);
  Mpi::GlobalSum(1, &rows_3d, comm);
  stage_part(9);
  std::vector<ServedRecord> records;
  std::vector<std::int64_t> fallback;  // (owner, part or -1: every part, its cause)
  try
  {
    if (settings.models_given_back)  // after that give-back (a throw: stopped below)
    {
      settings.models_given_back();
    }
    for (std::size_t i = 0; i < block.size(); i++)
    {
      const auto &s = served[i];
      const std::int64_t o = block[i].owner;
      auto r = RecordsOfPlacement(block[i], s, route.owner_row.at(o), parts);
      for (std::size_t f = 0; f < parts; f++)  // raw at a part where it is not booked
      {
        if (!booked_at(i, f))
        {
          r.at(f) = NotPlacedRecord(o, route.owner_row.at(o), f);
        }
      }
      records.insert(records.end(), r.begin(), r.end());
      if (OwnRunsAtEveryPart(s.by))
      {
        for (std::size_t f = 0; placing && f < parts; f++)  // its booked parts alone
        {
          if (booked_at(i, f))
          {
            fallback.insert(fallback.end(), {o, static_cast<std::int64_t>(f),
                                             static_cast<std::int64_t>(s.by)});
          }
        }
        if (!placing)
        {
          fallback.insert(fallback.end(), {o, -1, static_cast<std::int64_t>(s.by)});
        }
      }
      for (std::size_t f = 0; s.by == ServedBy::kStoredModel && f < parts; f++)
      {
        if (booked_at(i, f) && s.fields.at(f).groups.conductors)
        {
          fallback.insert(fallback.end(),
                          {o, static_cast<std::int64_t>(f),
                           static_cast<std::int64_t>(ServedBy::kSectionConductors)});
        }
      }
    }
    // The placements not placed (the root's): raw under the word at every part.
    std::vector<char> is_placed(placing && root ? plan.placements.size() : 0, 0);
    for (const std::size_t i : placed_at)
    {
      is_placed.at(i) = 1;
    }
    for (std::size_t i = 0; i < is_placed.size(); i++)
    {
      const std::int64_t o = plan.placements[i].owner;
      for (std::size_t f = 0; is_placed[i] == 0 && f < parts; f++)
      {
        records.push_back(NotPlacedRecord(o, route.owner_row.at(o), f));
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  stage_part(10);
  StopOnAnyRank(comm, error);
  for (const std::size_t k : std::array<std::size_t, 5>{0, 1, 2, 9, 10})  // the serving's
  {
    rounds.stage.at(k) = stage_s.at(k);
  }
  rounds.stage_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - lap).count();
  stage(StoredModelsStageLine(held_3d, distinct.size(), rows_3d, index.rows.size(),
                              given_3d, chunk_words, rounds));
  PrintStoredModelsParts(comm, rounds, parts,
                         nodes.node.at(static_cast<std::size_t>(Mpi::Rank(comm))));
  auto placement_contacts =
      PlacementContactCounts(served, parts, comm,
                             placing ? std::span<const std::uint8_t>(placing->block)
                                     : std::span<const std::uint8_t>());
  // THE FALLBACK SET on the root: per owner its cause and the parts it needs; the pass's
  // runs: the section homes', the NOT-BUILT owners', the fallback owners' held runs.
  const auto all_fallback = Mpi::GatherLarge(fallback, 0, comm);
  std::map<std::int64_t, std::pair<ServedBy, std::vector<bool>>> needs;
  std::vector<ServedStretch> pass;
  if (root)
  {
    for (std::size_t k = 0; k + 2 < all_fallback.size(); k += 3)
    {
      auto &[by, at] = needs[all_fallback[k]];
      by = static_cast<ServedBy>(all_fallback[k + 2]);
      at.resize(parts, false);
      for (std::size_t f = 0; f < parts; f++)
      {
        at[f] = at[f] || all_fallback[k + 1] < 0 ||
                all_fallback[k + 1] == static_cast<std::int64_t>(f);
      }
    }
    for (const auto &s : plan.stretches)
    {
      const auto it = needs.find(s.owner);
      if (s.by != ServedBy::kStoredModel || it != needs.end())
      {
        pass.push_back(s);
        pass.back().by = (s.by == ServedBy::kStoredModel) ? it->second.first : s.by;
      }
    }
  }
  stage("the fallback set (on the root)");
  // THE SECTION PASS: the runs' ranks on the root (the blocks by entry); the runs dealt to
  // their ranks (a rank holds its own runs and the near form of those its vertices can
  // meet; the whole list stays the root's); their stations; each run's build in rank and
  // its group points on its rank (none: GROUPS, the application's word).
  const double R = settings.R_um, ls = settings.models.length_scale;
  std::set<std::string> run_distinct;  // the root's: every run's builds
  std::vector<int> pass_rank;          // the root's: each run's rank
  try                                  // on the root alone: a throw is told on every rank
  {
    if (root)
    {
      std::vector<SectionStretch> spans(pass.size());  // StretchWork reads the span alone
      std::vector<std::string> run_first;  // M1 (WR-R58): each run's first candidate
      for (std::size_t i = 0; i < pass.size(); i++)
      {
        spans[i].xi0 = pass[i].stretch.xi0, spans[i].xi1 = pass[i].stretch.xi1;
        run_first.push_back(pass[i].builds.empty() ? std::string() : pass[i].builds[0]);
        run_distinct.insert(pass[i].builds.begin(), pass[i].builds.end());
      }
      const auto first = FirstCandidateRows(index, run_first, MPI_COMM_SELF);
      pass_rank = EntryBlocks(StretchWork(spans, R), first, P);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  StopOnAnyRank(comm, error);
  std::array<double, 15> holder = {};  // the bytes by holder (log only)
  holder[13] = static_cast<double>(memory_reporting::GetPeakMemory());
  DealtStretches dealt = DealServedStretches(pass, pass_rank, MeshVertexBox(mesh, ls),
                                             kInFaceToleranceOverR * R, comm);
  std::array<double, 2> dealt_sum = {dealt.near, dealt.bytes}, dealt_most = dealt_sum;
  Mpi::GlobalSum(2, dealt_sum.data(), comm);
  Mpi::GlobalMax(2, dealt_most.data(), comm);
  stage(fmt::format("the section pass's runs dealt to their ranks ({} runs on the root; "
                    "near runs {:.0f} summed over the ranks, {:.0f} at most a rank; {:.0f} "
                    "bytes dealt summed over the ranks, {:.0f} at most a rank; {} rounds)",
                    pass.size(), dealt_sum[0], dealt_most[0], dealt_sum[1], dealt_most[1],
                    dealt.rounds));
  // From here on a run is indexed by its place in the rank's list `local`.
  const std::vector<ServedStretch> &local = dealt.list;
  const std::vector<std::int64_t> &global_of = dealt.global;
  const std::vector<int> &run_rank = dealt.rank_of;
  std::array<double, 4> part_s = {};  // the pass's parts (log only): a rank's own seconds
  auto part_lap = std::chrono::steady_clock::now();
  const auto part_end = [&](std::size_t k)
  {
    const auto now = std::chrono::steady_clock::now();
    part_s[k] += std::chrono::duration<double>(now - part_lap).count(), part_lap = now;
  };
  std::vector<SectionStretch> stretches;
  for (const auto &s : local)
  {
    stretches.push_back(s.stretch);
  }
  const auto stations = StationsOnMesh(mesh, stretches, run_rank, settings.order, ls,
                                       kInFaceToleranceOverR * R, global_of);
  part_end(0);
  HeldEntries sections;
  std::set<std::string> names;  // the builds of this rank's runs
  for (std::size_t i = 0; i < local.size(); i++)
  {
    if (run_rank[i] == rank)
    {
      names.insert(local[i].builds.begin(), local[i].builds.end());
    }
  }
  StoreIndex section_rows;  // M2: the index rows of those builds (collective), their files
  std::map<std::string, EntryFiles> section_files;  // the root's (no entry.json opened)
  double rows_sections = 0.0;
  HashRefusals refused_sections;  // by each hash check
  try
  {
    section_rows = IndexRowsOfNames(index, route.checked, {names.begin(), names.end()},
                                    comm, &section_files);
    rows_sections = static_cast<double>(section_rows.rows.size());
    HoldEntries(sections, route.store, section_rows, {names.begin(), names.end()}, options,
                &section_files);
    refused_sections = HashRefusedBuilds(sections);
    section_files.clear();
    for (std::size_t i = 0; i < local.size(); i++)
    {
      if (run_rank[i] != rank)
      {
        continue;
      }
      const auto &builds = local[i].builds;
      const auto taken = std::find_if(builds.begin(), builds.end(), [&](const auto &b)
                                      { return ServesAsSection(sections, b); });
      auto &s = stretches[i];
      s.build = (taken != builds.end()) ? *taken : (builds.empty() ? "" : builds[0]);
      const auto at = static_cast<std::size_t>(
          ((taken != builds.end()) ? taken : builds.begin()) - builds.begin());
      s.unread_places.clear();  // WR-R54, R75: the served build's places, by piece
      const std::size_t nb = std::max<std::size_t>(builds.size(), 1);
      for (std::size_t p = 0; p < s.places_xi.size(); p++)
      {
        const std::size_t k = p * nb + at;
        s.unread_places.push_back((k < local[i].unread_places.size())
                                      ? local[i].unread_places[k]
                                      : std::uint8_t{0});
      }
      s.group_points.clear();
      if (taken != builds.end())
      {
        try
        {
          s.group_points =
              SectionGroupPoints(sections.builds.at(s.build), stations[i].stations,
                                 s.metal_side, s.substrate_side, settings.models.t_um);
        }
        catch (const std::runtime_error &)
        {
          s.group_points.clear();  // its SMP refused: no group point (GROUPS)
        }
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  part_end(1);
  StopOnAnyRank(comm, error);
  auto held_sections = static_cast<double>(sections.builds.size());  // M1's count
  Mpi::GlobalSum(1, &held_sections, comm);
  Mpi::GlobalSum(1, &rows_sections, comm);
  SumHashRefusals(refused_sections, comm);
  if (const auto words = LibraryChangedWords(refused_sections); !words.empty())
  {
    Mpi::Warning(comm, "identification v2, the section pass{}", words);
  }
  part_lap = std::chrono::steady_clock::now();
  const StationWalkSettings walk = {kInFaceToleranceOverR * R * ls, kDeltaOutOverR * R * ls,
                                    ls, settings.models.t_um, true};
  const bool own = !section_fields.empty();  // a Maxwell run's (WR-R10)
  SectionApplicationBytes passing;           // the call's holders (log only)
  std::vector<StretchApplication> apps;
  try  // a stop one rank raises in the walk leaves it after the walk's last collective step
  {
    apps = ApplySectionsAtStations(
        mesh, stretches, run_rank, stations, sections, own ? section_fields : fields,
        own ? std::span<const double>{} : excitation, walk, integrand, &passing);
  }
  catch (const SectionWalkStop &e)  // any other exception leaves as it comes
  {
    error = "the sections at their stations: " + std::string(e.what()) + "\n";
  }
  part_end(2);
  StopOnAnyRank(comm, error);  // told on every rank by name, before the hook reads a value
  for (const auto &[name, b] : sections.builds)  // the bytes by holder (log only)
  {
    const auto n = HeldBuildBytes(b);
    holder[0] += n[0], holder[1] += n[1];
  }
  for (const auto &a : apps)
  {
    const auto n = ApplicationBytes(a);
    holder[2] += n[0], holder[3] += n[1];
    for (const auto &e : a.knot_edges)
    {
      holder[9] += BytesOf(e);
    }
  }
  holder[4] = passing.walked, holder[5] = passing.sent, holder[6] = passing.got;
  holder[7] = passing.pieces, holder[8] = passing.seeds;
  holder[10] = RunsBytes(local, stretches, stations), holder[11] = passing.tables;
  holder[12] = passing.at_exchange;
  part_lap = std::chrono::steady_clock::now();  // the count is in no part
  if (section_consumer)  // THE SECTION HOOK (WR-R7): before the runs' records are formed
  {
    section_consumer(SectionPass{stretches, stations, sections, apps});
  }
  Writer runs;  // per applied run: its index in the pass, clipped, weight, build, word
  try
  {
    for (const auto &app : apps)
    {
      const auto &s = local[app.stretch];
      const std::int64_t row = (s.owner >= 0) ? route.owner_row.at(s.owner) : -1;
      const auto held = sections.builds.find(stretches[app.stretch].build);
      const StoredCell *cell =
          (held != sections.builds.end()) ? &held->second.cell : nullptr;
      const auto r = RecordsOfRun(s, app, stations.at(app.stretch), row, parts, cell);
      records.insert(records.end(), r.begin(), r.end());
      runs.Put(global_of.at(app.stretch));  // the run's index in the root's whole list
      runs.Put(static_cast<std::int64_t>(app.clipped[0])), runs.Put(app.clipped_weight[0]);
      runs.Put(stretches[app.stretch].build), runs.Put(app.fallback);
      ServedRun raw;
      RawIntervalsOf(app, stations.at(app.stretch), stretches[app.stretch], raw);
      runs.Put(static_cast<std::int64_t>(raw.raw_intervals.size()));
      for (const auto &[d0, d1] : raw.raw_intervals)
      {
        runs.Put(d0), runs.Put(d1);
      }
      runs.Put(raw.raw_length);
      SubIntervalEndsOf(app, stations.at(app.stretch), stretches[app.stretch], raw);
      runs.Put(raw.ends);
      runs.Put(app.contact), runs.Put(app.spread);  // WR-R83: the spread's margin
      runs.Put(static_cast<std::int64_t>(app.sliver ? 1 : 0));
      runs.Put(app.unread_runs), runs.Put(app.unread_places), runs.Put(app.blind_groups);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  // WR-R81: an extended reference refused on any rank (the 3D walks' and this pass's) stops
  // here by name, on every rank, before a value of it is printed.
  part_end(3);
  StopOnAnyRank(comm, error + TakeExtendedReferenceRefusal());
  sections = HeldEntries{};  // Q4: the held sections and the runs' applications dropped
  apps = decltype(apps)();
  dealt = DealtStretches{}, stretches = std::vector<SectionStretch>();  // the rank's runs
  const double given_sections = GiveBackFreedMemory(comm);
  stage(SectionPassStageLine(held_sections, run_distinct.size(), rows_sections,
                             given_sections, refused_sections));
  PrintSectionPassParts(comm, part_s);
  holder[14] = static_cast<double>(memory_reporting::GetPeakMemory());
  PrintSectionPassBytes(comm, holder);
  // THE CANONICAL GATHER; a fallback owner's runs at its fallback's parts only.
  ServedEnergies out;
  out.contacts = std::move(placement_contacts);
  out.sections_refused_by_hash = refused_sections;
  for (auto &g : GatherServedRecords(records, comm))
  {
    const auto it = needs.find(g.record.owner);
    if (g.run >= 0 && it != needs.end() &&
        !it->second.second.at(static_cast<std::size_t>(g.record.field.field)))
    {
      continue;
    }
    out.records.push_back(std::move(g));
  }
  const std::vector<char> mine(runs.out.begin(), runs.out.end());
  const auto all_runs = Mpi::GatherLarge(mine, 0, comm);
  Reader r{std::string_view(all_runs.data(), all_runs.size())};
  while (r.at < all_runs.size())
  {
    std::int64_t i = 0;
    r.Get(i);
    const auto &s = pass.at(static_cast<std::size_t>(i));
    ServedRun &run = out.runs.emplace_back();
    run.run = s.run, run.owner = s.owner, run.by = s.by;
    r.Get(run.clipped), r.Get(run.clipped_weight), r.Get(run.build), r.Get(run.word);
    std::int64_t n = 0;
    r.Get(n);
    run.raw_intervals.resize(static_cast<std::size_t>(n));
    for (auto &[d0, d1] : run.raw_intervals)
    {
      r.Get(d0), r.Get(d1);
    }
    r.Get(run.raw_length), r.Get(run.ends);
    std::int64_t sliver = 0;
    r.Get(run.contact), r.Get(run.spread), r.Get(sliver);
    r.Get(run.unread_runs), r.Get(run.unread_places), r.Get(run.blind_groups);  // WR-R54
    run.sliver = sliver != 0;
  }
  std::sort(out.runs.begin(), out.runs.end(),
            [](const ServedRun &a, const ServedRun &b) { return a.run < b.run; });
  stage("the canonical gather");
  // THE COVERS (W4): each stored-model owner's taken candidate and covered intervals.
  std::vector<ServedCover> covers;
  for (std::size_t i = 0; i < block.size(); i++)
  {
    if (served[i].by == ServedBy::kStoredModel && block[i].taken >= 0)
    {
      ServedCover &c = covers.emplace_back();
      c.placement = block[i];
      c.placement.candidates = {block[i].candidates.at(std::size_t(block[i].taken))};
      c.placement.taken = 0, c.cover = served[i].cover;
      c.spans = served[i].spans, c.span_unit = served[i].span_unit;
    }
  }
  Writer packed;
  packed.Put(PackServedCovers(covers));
  const std::vector<char> my_covers(packed.out.begin(), packed.out.end());
  const auto all_covers = Mpi::GatherLarge(my_covers, 0, comm);
  try
  {
    Reader rc{std::string_view(all_covers.data(), all_covers.size())};
    for (std::string list; rc.at < all_covers.size();)
    {
      rc.Get(list);
      for (auto &c : UnpackServedCovers(list))
      {
        out.covers.push_back(std::move(c));
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  StopOnAnyRank(comm, error);
  std::stable_sort(out.covers.begin(), out.covers.end(),
                   [](const ServedCover &a, const ServedCover &b)
                   { return a.placement.owner < b.placement.owner; });
  stage("the covers");
  return out;
}

}  // namespace palace::identv2
