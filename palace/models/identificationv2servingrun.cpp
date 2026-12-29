// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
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

// THE SERVING'S DRIVER (lane idv2-wire, commit W3d; contract 1 S8, 3, 5): the plan's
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
  w.Put(s.unread_places);  // WR-R54
}

void GetStretch(Reader &r, SectionStretch &s)
{
  r.Get(s.owner), r.Get(s.build), r.Get(s.polyline), r.Get(s.xi0), r.Get(s.xi1);
  r.Get(s.metal_side), r.Get(s.substrate_side), r.Get(s.group_points), r.Get(s.fallback);
  r.Get(s.unread_places);  // WR-R54
}

// The 3D placements' share of every part's contact counts (WR-R32), over the ranks: sums;
// the largest passing departure by max, the smallest refused by min (NaN: none).
// Collective.
std::vector<ContactCounts> PlacementContactCounts(std::span<const PlacementServing> served,
                                                  std::size_t parts, MPI_Comm comm,
                                                  std::span<const std::uint8_t> booked = {})
{
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> sums(2 * parts + 2, 0.0), hi(parts, -inf), lo(parts, inf);
  for (std::size_t i = 0; i < served.size(); i++)
  {
    const PlacementServing &s = served[i];
    sums.at(2 * parts) += static_cast<double>(s.unread_contacts);  // WR-R50
    sums.at(2 * parts + 1) += (s.unread_contacts > 0) ? 1.0 : 0.0;
    for (std::size_t f = 0;
         s.by == ServedBy::kStoredModel && f < parts && f < s.fields.size(); f++)
    {
      if (!booked.empty() && booked[i * parts + f] == 0)
      {
        continue;  // PROTOTYPE ONLY (V3): the booked parts alone
      }
      const double d = s.fields[f].contact;
      const bool refused = d > kContactRunBar;  // NaN: not read, never refused
      sums.at(2 * f) += refused ? 1.0 : 0.0;
      sums.at(2 * f + 1) += (s.sliver && !refused) ? 1.0 : 0.0;
      lo.at(f) = refused ? std::min(lo[f], d) : lo[f];
      hi.at(f) = (!refused && std::isfinite(d)) ? std::max(hi[f], d) : hi[f];
    }
  }
  Mpi::GlobalSum(static_cast<int>(sums.size()), sums.data(), comm);
  Mpi::GlobalMax(static_cast<int>(parts), hi.data(), comm);
  Mpi::GlobalMin(static_cast<int>(parts), lo.data(), comm);
  std::vector<ContactCounts> out(parts);
  for (std::size_t f = 0; f < parts; f++)
  {
    out[f].placements = sums[2 * f], out[f].placements_sliver = sums[2 * f + 1];
    out[f].unread_rows = sums[2 * parts], out[f].unread_placements = sums[2 * parts + 1];
    out[f].largest_passing =
        (hi[f] > -inf) ? hi[f] : std::numeric_limits<double>::quiet_NaN();
    out[f].smallest_refused =
        (lo[f] < inf) ? lo[f] : std::numeric_limits<double>::quiet_NaN();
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
    for (int r = 0; r < P; r++)
    {
      std::vector<ServedPlacement> block;
      for (std::size_t i = 0; i < all.size(); i++)
      {
        if (rank_of[i] == r)
        {
          block.push_back(all[i]);
        }
      }
      const std::string bytes = PackServedPlacements(block);
      data.insert(data.end(), bytes.begin(), bytes.end());
      counts[static_cast<std::size_t>(r)] = static_cast<std::int64_t>(bytes.size());
    }
  }
  const auto mine = Mpi::ScattervLarge(data, counts, 0, comm);
  return UnpackServedPlacements(std::string_view(mine.data(), mine.size()));
}

// PROTOTYPE ONLY (form V3): the root's booked flags (plan placement x part) of the placed
// placements (`placed_at`: their plan indices, rank_of their ranks) to their ranks, each
// rank's in its block's order (ScatterPlacements').
std::vector<std::uint8_t> ScatterBlockFlags(const std::vector<std::uint8_t> &booked,
                                            const std::vector<std::size_t> &placed_at,
                                            const std::vector<int> &rank_of,
                                            std::size_t parts, MPI_Comm comm)
{
  const int P = Mpi::Size(comm);
  std::vector<char> data;
  std::vector<std::int64_t> counts(static_cast<std::size_t>(P), 0);
  for (int r = 0; Mpi::Root(comm) && r < P; r++)
  {
    for (std::size_t j = 0; j < placed_at.size(); j++)
    {
      for (std::size_t f = 0; rank_of[j] == r && f < parts; f++)
      {
        data.push_back(static_cast<char>(booked.at(placed_at[j] * parts + f)));
        counts[static_cast<std::size_t>(r)]++;
      }
    }
  }
  const auto mine = Mpi::ScattervLarge(data, counts, 0, comm);
  return std::vector<std::uint8_t>(mine.begin(), mine.end());
}

// PROTOTYPE ONLY (form V3): a 3D owner's record at a part where it is not booked: raw
// under kNotPlacedWord, or (`runs`) its own station runs' cause under that word.
ServedRecord NotBookedRecord(std::int64_t owner, std::int64_t row, std::size_t f, bool runs)
{
  ServedRecord out;
  out.record.owner = owner, out.record.row = row;
  out.record.field = {static_cast<std::int32_t>(f), 0};
  out.record.by = runs ? ServedBy::kSectionConductors : ServedBy::kRaw;
  out.record.word = kNotPlacedWord;
  return out;
}

// A RANK ITS OWN RUNS (the section pass's list): the root's whole list `all`, each run's
// rank `rank_of` (the root's), dealt so that a rank holds its own runs whole and, for the
// stations' vertex pass alone, the polyline and span of every other run a vertex of its
// mesh can meet (the run's StretchVertexBox at `tau` meets the rank's MeshVertexBox
// `mine`: tested on the root, the ranks to test by a grid of the ranks' boxes), in the
// whole list's order, each with its index there and its rank. No rank but the root holds
// the whole list. The root packs and sends in rounds of at most kDealRoundBytes beyond one
// rank's piece. Collective; a piece that does not read stops the run on every rank.
struct DealtStretches
{
  std::vector<ServedStretch> list;
  std::vector<std::int64_t> global;
  std::vector<int> rank_of;
};
constexpr std::size_t kDealRoundBytes = std::size_t(1) << 28;
// The root's part of DealStretches: part[r] = the indices in `all` of rank r's runs (its
// own and those whose box meets its vertex box boxes[6 r ..]), increasing.
void DealOnRoot(const std::vector<ServedStretch> &all, const std::vector<int> &rank_of,
                const std::vector<double> &boxes, double tau,
                std::vector<std::vector<std::int64_t>> &part)
{
  const int P = static_cast<int>(part.size());
  if (rank_of.size() != all.size() || boxes.size() != 6 * part.size())
  {
    throw std::logic_error("not one rank a run or one vertex box a rank");
  }
  // A box with a point (low <= high on every axis; false for an empty or NaN box).
  const auto filled = [](const double *b)
  { return b[0] <= b[3] && b[1] <= b[4] && b[2] <= b[5]; };
  std::array<double, 6> hull = StretchVertexBox({}, 0.0);  // empty: +inf / -inf
  for (int r = 0; r < P; r++)
  {
    const double *b = &boxes[6 * static_cast<std::size_t>(r)];
    for (int c = 0; c < 3 && filled(b); c++)
    {
      hull[c] = std::min(hull[c], b[c]);
      hull[3 + c] = std::max(hull[3 + c], b[3 + c]);
    }
  }
  // The grid of the ranks' boxes: G cells an axis over their hull; a coordinate's cell is
  // non-decreasing in it (clamped), so two boxes that share a point share a cell.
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
    if (filled(b))
    {
      cells_of(b, [&](std::size_t k) { in_cell[k].push_back(r); });
    }
  }
  std::vector<std::int64_t> tested(static_cast<std::size_t>(P), -1);
  for (std::size_t i = 0; i < all.size(); i++)
  {
    const auto at = static_cast<std::int64_t>(i);
    const auto own = static_cast<std::size_t>(rank_of[i]);
    part.at(own).push_back(at), tested[own] = at;
    const auto b = StretchVertexBox(all[i].stretch.polyline, tau);
    if (!filled(b.data()))
    {
      continue;
    }
    cells_of(b.data(),
             [&](std::size_t k)
             {
               for (const int r : in_cell[k])
               {
                 const double *q = &boxes[6 * static_cast<std::size_t>(r)];
                 if (tested[r] != at && q[3] >= b[0] && q[4] >= b[1] && q[5] >= b[2] &&
                     q[0] <= b[3] && q[1] <= b[4] && q[2] <= b[5])
                 {
                   part[r].push_back(at);
                 }
                 tested[r] = at;
               }
             });
  }
}
DealtStretches DealStretches(const std::vector<ServedStretch> &all,
                             const std::vector<int> &rank_of,
                             const std::array<double, 6> &mine, double tau, MPI_Comm comm)
{
  const int P = Mpi::Size(comm);
  const bool root = Mpi::Root(comm);
  std::vector<double> boxes(root ? 6 * static_cast<std::size_t>(P) : 0);
  MPI_Gather(mine.data(), 6, MPI_DOUBLE, boxes.data(), 6, MPI_DOUBLE, 0, comm);
  std::vector<std::vector<std::int64_t>> part(root ? static_cast<std::size_t>(P) : 0);
  std::string error;
  try  // the root's dealing; a throw empties every part and is told after the rounds
  {
    if (root)
    {
      DealOnRoot(all, rank_of, boxes, tau, part);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("the section pass's runs dealt to their ranks: ") + e.what() + "\n";
    part.assign(part.size(), {});
  }
  DealtStretches out;
  std::vector<char> data;
  std::vector<std::int64_t> counts(static_cast<std::size_t>(P), 0);
  ServedStretch near;  // the near form's one object: an empty run with a polyline and ends
  for (int next = 0;;)
  {
    int more = (root && next < P) ? 1 : 0;
    Mpi::Broadcast(1, &more, 0, comm);
    if (more == 0)
    {
      break;
    }
    data.clear(), std::fill(counts.begin(), counts.end(), 0);
    while (root && next < P && (data.empty() || data.size() < kDealRoundBytes))
    {
      // The rank's runs packed straight from the root's list (PackServedStretches's bytes
      // of the rank's block, no copy of a run held): its own whole; another rank's run as
      // what the vertex pass reads of it (its polyline and ends on an empty run).
      auto &ids = part[static_cast<std::size_t>(next)];
      std::vector<int> ranks;
      Writer block;
      block.Put(static_cast<std::int64_t>(ids.size()));
      for (const auto i : ids)
      {
        const auto &s = all[static_cast<std::size_t>(i)];
        ranks.push_back(rank_of[static_cast<std::size_t>(i)]);
        if (ranks.back() == next)
        {
          PutServedStretch(block, s);
        }
        else
        {
          near.stretch.polyline = s.stretch.polyline;
          near.stretch.xi0 = s.stretch.xi0, near.stretch.xi1 = s.stretch.xi1;
          PutServedStretch(block, near);
        }
      }
      Writer w;
      w.Put(ids), w.Put(ranks), w.Put(block.out);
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
        r.Get(out.global), r.Get(out.rank_of), r.Get(bytes);
        out.list = UnpackServedStretches(bytes);
        if (r.at != piece.size() || out.list.size() != out.global.size() ||
            out.rank_of.size() != out.global.size())
        {
          throw std::runtime_error("the serving's dealt runs are not one index and one "
                                   "rank a run");
        }
      }
    }
    catch (const std::exception &e)
    {
      error = std::string(e.what()) + "\n";
    }
  }
  StopOnAnyRank(comm, error);
  return out;
}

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
// the stations of a left-out sub-interval adding none (SubIntervalEnergies' rule).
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
      const auto &a = app.stations[j].fields.at(f).amplitudes;
      energy += st[j].weight * OwnedCellEnergy(cell, a, std::vector<int>{0});
    }
  }
  return energy;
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

double MeanPlacementTriangles(const ServingRoute &route, const ServingPlan *plan,
                              const StoreReadOptions &options, MPI_Comm comm)
{
  const bool root = Mpi::Root(comm);
  StoreIndex index;  // the whole index, read on the root alone
  auto listed = static_cast<std::int64_t>((root && plan) ? plan->placements.size() : 0);
  bool failed = root && plan == nullptr;  // nothing measured: the serving tells its stop
  try
  {
    const ServingPartTimer timer("the store's index read for the law (the root's)");
    if (root && !failed)
    {
      index = ReadStoreIndex(route.store, options);
    }
  }
  catch (const std::exception &)
  {
    failed = true;
  }
  Mpi::GlobalOr(1, &failed, comm);
  if (failed)
  {
    return 0.0;  // on every rank alike
  }
  Mpi::Broadcast(1, &listed, 0, comm);
  std::vector<Placement> list(static_cast<std::size_t>(listed));
  for (std::size_t i = 0; root && i < list.size(); i++)
  {
    for (const auto &c : plan->placements[i].candidates)
    {
      list[i].candidates.push_back({c.placement.build, c.placement.reading});
    }
  }
  std::vector<std::int64_t> work;
  {
    const ServingPartTimer timer("the placements' stored triangles read over the ranks");
    work = PlacementWork(route.store, index, list, comm);
  }
  double sum = 0.0, count = 0.0;
  for (const auto w : work)
  {
    sum += static_cast<double>(std::max<std::int64_t>(w, 0)), count += (w > 0) ? 1 : 0;
  }
  double mean = (count > 0.0) ? sum / count : 0.0;
  Mpi::Broadcast(1, &mean, 0, comm);  // the root's: the same expression on its numbers
  return mean;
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
  // PROTOTYPE ONLY (form V3): the placements placed = those booked at a part (the root's
  // list; `placed_at` their indices in the plan); without a placing: the plan's.
  std::vector<ServedPlacement> placed_list;
  std::vector<std::size_t> placed_at;
  try
  {
    if (placing && root)
    {
      if (placing->booked.size() != plan.placements.size() * parts)
      {
        throw std::invalid_argument("placing by energy: the booked flags are not one a "
                                    "plan placement and part");
      }
      for (std::size_t i = 0; i < plan.placements.size(); i++)
      {
        const auto at = placing->booked.begin() + static_cast<std::ptrdiff_t>(i * parts);
        if (std::any_of(at, at + static_cast<std::ptrdiff_t>(parts),
                        [](std::uint8_t b) { return b != 0; }))
        {
          placed_list.push_back(plan.placements[i]), placed_at.push_back(i);
        }
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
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
  const auto rank_of = EntryBlocks(PlacementWork(route.store, index, work_list, comm),
                                   FirstCandidateRows(index, first, comm), P);
  auto block = ScatterPlacements(to_place, rank_of, comm);
  if (placing)  // this rank's booked flags, in its block's order
  {
    placing->block = ScatterBlockFlags(placing->booked, placed_at, rank_of, parts, comm);
  }
  const auto booked_at = [&](std::size_t i, std::size_t f)
  { return !placing || placing->block.at(i * parts + f) != 0; };
  std::vector<PlacementServing> served;
  double held_3d =
      0.0;  // the builds held summed over the ranks (M1's bound, its stage line)
  double rows_3d = 0.0;     // M2: the index rows held summed over the ranks
  std::string chunk_words;  // the chunk's byte law, for the stage line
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
    const StoreIndex block_rows = IndexRowsOfNames(index, route.store, names, comm);
    rows_3d = static_cast<double>(block_rows.rows.size());
    HeldEntries held;  // the stored 3D models, dropped after their pass
    // THE CHUNK'S BUDGET BY ITS BYTES (ChunkTriangleBudget; ChunkRankBytes: the run's
    // scale a rank, with its floor, inside the share of the node's headroom), a stored
    // triangle's bytes counting the field parts.
    ServingSettings models = settings.models;
    {
      const NodeHeadroom node = GetNodeHeadroom(comm);
      const double rank_bytes = ChunkRankBytes(node.bytes, node.resident_least, node.ranks);
      models.triangle_budget = ChunkTriangleBudget(
          models.triangle_budget, parts,
          models.walk.record_visits ? kChunkBytesLines : kChunkBytesProjected, rank_bytes);
      chunk_words = fmt::format(
          "chunks of at most {} stored triangles a rank (the byte law: {:.0f} bytes a "
          "rank's chunk, {} field parts; the headroom {:.0f} bytes on the node with the "
          "least: over the nodes the least total {:.0f}, the resident {:.0f} to {:.0f}, "
          "the least available {:.0f}, the most ranks {})",
          models.triangle_budget, rank_bytes, parts, node.bytes, node.total,
          node.resident_least, node.resident_most, node.available, node.ranks);
    }
    served = ServeStoredModels(mesh, block, held, route.store, block_rows, options, fields,
                               excitation, models, consumer);
    held_3d = static_cast<double>(held.builds.size());
  }
  const double given_3d = GiveBackFreedMemory(comm);  // Q4: the held models' pages
  Mpi::GlobalSum(1, &held_3d, comm);
  Mpi::GlobalSum(1, &rows_3d, comm);
  std::vector<ServedRecord> records;
  std::vector<std::int64_t> fallback;  // (owner, part or -1: every part, its cause)
  try
  {
    for (std::size_t i = 0; i < block.size(); i++)
    {
      const auto &s = served[i];
      const std::int64_t o = block[i].owner;
      auto r = RecordsOfPlacement(block[i], s, route.owner_row.at(o), parts);
      // PROTOTYPE ONLY (form V3): a part where the owner is not booked: raw under its word
      // whatever the placement gave (or, `runs`, its own station runs there).
      for (std::size_t f = 0; placing && f < parts; f++)
      {
        if (!booked_at(i, f))
        {
          r.at(f) = NotBookedRecord(o, route.owner_row.at(o), f, placing->runs);
          if (placing->runs)
          {
            fallback.insert(fallback.end(),
                            {o, static_cast<std::int64_t>(f),
                             static_cast<std::int64_t>(ServedBy::kSectionConductors)});
          }
        }
      }
      records.insert(records.end(), r.begin(), r.end());
      if (s.by == ServedBy::kSectionDrive || s.by == ServedBy::kSectionSlots ||
          s.by == ServedBy::kSectionUnanchored)
      {
        if (!placing)
        {
          fallback.insert(fallback.end(), {o, -1, static_cast<std::int64_t>(s.by)});
        }
        for (std::size_t f = 0; placing && f < parts; f++)  // V3: its booked parts
        {
          if (booked_at(i, f))
          {
            fallback.insert(fallback.end(), {o, static_cast<std::int64_t>(f),
                                             static_cast<std::int64_t>(s.by)});
          }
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
    // PROTOTYPE ONLY (form V3): the placements not placed, on the root: their records at
    // every part (and, `runs`, their own station runs).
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
        records.push_back(NotBookedRecord(o, route.owner_row.at(o), f, placing->runs));
        if (placing->runs)
        {
          fallback.insert(fallback.end(),
                          {o, static_cast<std::int64_t>(f),
                           static_cast<std::int64_t>(ServedBy::kSectionConductors)});
        }
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  StopOnAnyRank(comm, error);
  const std::string parts_3d = ServingPartsWords(comm);
  stage(fmt::format(
      "the stored models (each placement by its candidates' builds, over the "
      "ranks; builds held {:.0f} summed over the ranks, {} distinct; index rows "
      "held {:.0f} summed over the ranks, of {} on the root; {}; {:.3f} GB given "
      "back after them, summed over the ranks; its parts: {})",
      held_3d, distinct.size(), rows_3d, index.rows.size(), chunk_words, given_3d / 1e9,
      parts_3d));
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
      const bool known = needs.count(all_fallback[k]) != 0;
      auto &[by, at] = needs[all_fallback[k]];
      const auto cause = static_cast<ServedBy>(all_fallback[k + 2]);
      // (V3's runs form may give an owner two causes: the larger, whatever the ranks.)
      by =
          (placing && known && static_cast<int>(by) > static_cast<int>(cause)) ? by : cause;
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
  // THE SECTION PASS: the runs to their ranks, their stations, each run's build in rank
  // and its group points on its rank (none: GROUPS, the application's word). A RANK ITS
  // OWN RUNS: `pass` stays the root's whole list; every rank holds `local` (DealStretches:
  // its own runs and the polylines its vertices can meet), indexed from here on by a run's
  // place in `local`; global_of gives its index in `pass`.
  const double R = settings.R_um, ls = settings.models.length_scale;
  std::set<std::string> run_distinct;  // the root's: every run's builds
  std::vector<int> pass_rank;          // the root's: each run's rank
  // THE PASS'S PARTS (log only): every collective and every wait of the pass is under a
  // named part; `parted`: this rank's seconds under them; the rest is printed.
  const auto pass_started = std::chrono::steady_clock::now();
  double parted = 0.0;
  {
    std::vector<SectionStretch> whole;   // the root's
    std::vector<std::string> run_first;  // M1 (WR-R58): each run's first candidate
    for (const auto &s : pass)
    {
      whole.push_back(s.stretch);
      run_first.push_back(s.builds.empty() ? std::string() : s.builds[0]);
      run_distinct.insert(s.builds.begin(), s.builds.end());
    }
    const auto first = FirstCandidateRows(index, run_first, comm);
    try  // on the root alone now: a throw is told on every rank
    {
      if (root)
      {
        pass_rank = EntryBlocks(StretchWork(whole, R), first, P);
      }
    }
    catch (const std::exception &e)
    {
      error = std::string(e.what()) + "\n";
    }
    StopOnAnyRank(comm, error);
  }
  const auto since = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  const auto part_add = [&parted](std::string_view name, double seconds)
  {
    ServingPartAdd(name, seconds);
    parted += seconds;
  };
  part_add("the runs' first candidates and blocks", since(pass_started));
  auto part_started = std::chrono::steady_clock::now();
  const DealtStretches dealt = DealStretches(pass, pass_rank, MeshVertexBox(mesh, ls),
                                             kInFaceToleranceOverR * R, comm);
  part_add("the runs dealt to their ranks", since(part_started));
  const std::vector<ServedStretch> &local = dealt.list;
  const std::vector<std::int64_t> &global_of = dealt.global;
  const std::vector<int> &run_rank = dealt.rank_of;
  std::vector<SectionStretch> stretches;
  for (const auto &s : local)
  {
    stretches.push_back(s.stretch);
  }
  part_started = std::chrono::steady_clock::now();
  const auto stations = StationsOnMesh(mesh, stretches, run_rank, settings.order, ls,
                                       kInFaceToleranceOverR * R, global_of);
  part_add("the stations on the mesh", since(part_started));
  HeldEntries sections;
  std::set<std::string> names;  // the builds of this rank's runs
  for (std::size_t i = 0; i < local.size(); i++)
  {
    if (run_rank[i] == rank)
    {
      names.insert(local[i].builds.begin(), local[i].builds.end());
    }
  }
  // A MEASUREMENT LEVER (PROTOTYPE; DESIGN-15 (2); not a product form): the ranks of a
  // node fill the node's file cache with the node's distinct builds' files in equal
  // shares, so that no rank's own first accesses below are a long serial chain; its
  // counts and seconds (log).
  part_started = std::chrono::steady_clock::now();
  const NodeWarmed warmed = WarmNodeFiles(route.store, {names.begin(), names.end()}, comm);
  ServingPartAdd("the node's builds' files warmed, a rank's own seconds", warmed.seconds);
  part_add("the node's warm pass over the ranks", since(part_started));
  ServingPartAdd("the node's distinct builds (count)",
                 static_cast<double>(warmed.distinct));
  ServingPartAdd("the builds a rank warmed (count)", static_cast<double>(warmed.read));
  ServingPartAdd("the runs' builds a rank reads (count)",
                 static_cast<double>(names.size()));
  // A rank's own entry reads apart from the call's collective: one rank's slow reads
  // show as its seconds; a wait of all shows in the call's line alone.
  part_started = std::chrono::steady_clock::now();
  double entries_read = 0.0;
  const StoreIndex section_rows =  // M2: the index rows of those builds (collective)
      IndexRowsOfNames(index, route.store, {names.begin(), names.end()}, comm,
                       &entries_read);
  ServingPartAdd("the runs' builds' entries read, a rank's own seconds", entries_read);
  part_add("the runs' index rows over the ranks", since(part_started));
  {  // the builds read by the rank whose reads were the slowest (log)
    struct
    {
      double seconds;
      int rank;
    } mine{entries_read, rank}, slowest{0.0, 0};
    MPI_Allreduce(&mine, &slowest, 1, MPI_DOUBLE_INT, MPI_MAXLOC, comm);
    ServingPartAdd("the builds read by the slowest reading rank (count)",
                   (slowest.rank == rank) ? static_cast<double>(names.size()) : 0.0);
  }
  auto rows_sections = static_cast<double>(section_rows.rows.size());
  part_started = std::chrono::steady_clock::now();
  try
  {
    const ServingPartTimer timer("the sections held and their group points");
    HoldEntries(sections, route.store, section_rows, {names.begin(), names.end()}, options);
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
      s.unread_places =  // WR-R54: the served build's places the lookup did not read
          (at < local[i].unread_places.size()) ? local[i].unread_places[at] : 0;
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
  parted += since(part_started);  // the sections held (its own part line)
  part_started = std::chrono::steady_clock::now();
  StopOnAnyRank(comm, error);
  auto held_sections = static_cast<double>(sections.builds.size());  // M1's count
  Mpi::GlobalSum(1, &held_sections, comm);
  Mpi::GlobalSum(1, &rows_sections, comm);
  StationWalkSettings walk = {kInFaceToleranceOverR * R * ls, kDeltaOutOverR * R * ls, ls,
                              settings.models.t_um};
  {  // THE PASS'S VALUE ROUNDS by the chunk's byte law: a rank's round may take the
    // chunk's bytes (ChunkRankBytes).
    const NodeHeadroom node = GetNodeHeadroom(comm);
    walk.round_bytes = ChunkRankBytes(node.bytes, node.resident_least, node.ranks);
    ServingPartAdd("the pass's round bytes a rank (count)", walk.round_bytes);
    ServingPartAdd("the headroom bytes on the node with the least (count)", node.bytes);
  }
  // (Its first collective waits for the slowest rank's held sections.)
  part_add("the sections' stop, counts and headroom", since(part_started));
  const bool own = !section_fields.empty();  // a Maxwell run's (WR-R10)
  part_started = std::chrono::steady_clock::now();
  auto apps = ApplySectionsAtStations(
      mesh, stretches, run_rank, stations, sections, own ? section_fields : fields,
      own ? std::span<const double>{} : excitation, walk, integrand);
  part_add("the sections applied", since(part_started));
  part_started = std::chrono::steady_clock::now();
  if (section_consumer)  // THE SECTION HOOK (WR-R7): before the runs' records are formed
  {
    const ServingPartTimer timer("the section hook");
    section_consumer(SectionPass{stretches, stations, sections, apps});
  }
  parted += since(part_started);  // the section hook (its own part line)
  part_started = std::chrono::steady_clock::now();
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
      runs.Put(app.contact), runs.Put(static_cast<std::int64_t>(app.sliver ? 1 : 0));
      runs.Put(app.unread_runs), runs.Put(app.unread_places), runs.Put(app.blind_groups);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string(e.what()) + "\n";
  }
  StopOnAnyRank(comm, error);
  part_add("the runs' records", since(part_started));
  part_started = std::chrono::steady_clock::now();
  sections = HeldEntries{};  // Q4: the held sections and the runs' applications dropped
  apps = decltype(apps)();
  const double given_sections = GiveBackFreedMemory(comm);
  part_add("the pass's sections dropped and memory given back", since(part_started));
  ServingPartAdd("the pass's rest (under no part)", since(pass_started) - parted);
  const std::string parts_pass = ServingPartsWords(comm);
  stage(fmt::format(
      "the section pass (the runs over the ranks; sections held {:.0f} summed "
      "over the ranks, {} distinct; index rows held {:.0f} summed over the ranks; "
      "{:.3f} GB given back after them, summed over the ranks; its parts: {})",
      held_sections, run_distinct.size(), rows_sections, given_sections / 1e9, parts_pass));
  // THE CANONICAL GATHER; a fallback owner's runs at its fallback's parts only.
  ServedEnergies out;
  out.contacts = std::move(placement_contacts);
  part_started = std::chrono::steady_clock::now();
  std::vector<ServedRecord> gathered = GatherServedRecords(records, comm);
  ServingPartAdd("the records gathered and ordered", since(part_started));
  part_started = std::chrono::steady_clock::now();
  for (auto &g : gathered)
  {
    const auto it = needs.find(g.record.owner);
    if (g.run >= 0 && it != needs.end() &&
        !it->second.second.at(static_cast<std::size_t>(g.record.field.field)))
    {
      continue;
    }
    out.records.push_back(std::move(g));
  }
  gathered = {};  // as the temporary it replaces: gone after the loop
  ServingPartAdd("the records taken", since(part_started));
  part_started = std::chrono::steady_clock::now();
  const std::vector<char> mine(runs.out.begin(), runs.out.end());
  const auto all_runs = Mpi::GatherLarge(mine, 0, comm);
  ServingPartAdd("the runs gathered", since(part_started));
  part_started = std::chrono::steady_clock::now();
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
    r.Get(run.contact), r.Get(sliver);
    r.Get(run.unread_runs), r.Get(run.unread_places), r.Get(run.blind_groups);  // WR-R54
    run.sliver = sliver != 0;
  }
  std::sort(out.runs.begin(), out.runs.end(),
            [](const ServedRun &a, const ServedRun &b) { return a.run < b.run; });
  ServingPartAdd("the runs read and ordered", since(part_started));
  const std::string parts_gather = ServingPartsWords(comm);
  stage(fmt::format("the canonical gather (its parts: {})", parts_gather));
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
