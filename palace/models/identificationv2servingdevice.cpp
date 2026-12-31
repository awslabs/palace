// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2servingdevice.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

[[noreturn]] void DeviceDefect(const std::string &what)
{
  throw std::logic_error("IDENTIFICATION v2 the device cells: " + what);
}

// The point at arclength e of a flat xyz polyline (NearestOnPolyline's measure: its
// pieces' lengths from its first point); beyond its length, its last point.
Point3 PointAlong(const std::vector<double> &line, double e)
{
  double start = 0.0;
  for (std::size_t k = 3; k + 2 < line.size(); k += 3)
  {
    const double *a = &line[k - 3], *b = &line[k];
    const double d[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const double piece = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if (piece > 0.0 && e <= start + piece)
    {
      const double t = (e - start) / piece;
      return {a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]};
    }
    start += piece;
  }
  const std::size_t n = line.size();
  return (n >= 3) ? Point3{line[n - 3], line[n - 2], line[n - 1]} : Point3{};
}

// The point at parameter t of a P4 segment (its ends themselves at 0 and 1).
Point3 Along(const owners::OwnerSegment &s, double t)
{
  if (t == 0.0 || t == 1.0)
  {
    return (t == 0.0) ? s.a : s.b;
  }
  return {s.a[0] + t * (s.b[0] - s.a[0]), s.a[1] + t * (s.b[1] - s.a[1]),
          s.a[2] + t * (s.b[2] - s.a[2])};
}

// Per kept chain the positions where a run's class may change (the classifier's
// RunHolding and InRawInterval): every run's s_lo, s_hi and s_lo + d of its raw
// sub-intervals' ends, on a loop mod L_c; sorted, each once.
std::vector<std::vector<double>> ChainCuts(const std::vector<owners::KeptChain> &chains,
                                           const CellClassTable &table,
                                           const RouteHandOver &handover)
{
  std::vector<std::vector<double>> cuts(chains.size());
  for (std::size_t r = 0; r < handover.RunCount(); r++)
  {
    const std::int32_t c = table.run_chain[r];
    if (c < 0 || static_cast<std::size_t>(c) >= chains.size())
    {
      continue;
    }
    const owners::KeptChain &chain = chains[static_cast<std::size_t>(c)];
    const double s_lo = table.run_s.at(2 * r), s_hi = table.run_s.at(2 * r + 1);
    auto &at = cuts[static_cast<std::size_t>(c)];
    const auto put = [&](double s)
    { at.push_back(chain.closed ? owners::NonNegativeRemainder(s, chain.length) : s); };
    put(s_lo);
    put(s_hi);
    for (auto i = table.run_raw_off[r]; i < table.run_raw_off[r + 1]; i++)
    {
      put(s_lo + table.run_raw[2 * static_cast<std::size_t>(i)]);
      put(s_lo + table.run_raw[2 * static_cast<std::size_t>(i) + 1]);
    }
  }
  for (auto &at : cuts)
  {
    std::sort(at.begin(), at.end());
    at.erase(std::unique(at.begin(), at.end()), at.end());
  }
  return cuts;
}

// Per P4 segment the parameters where its owner's cover changes: each cover interval end's
// point on the taken candidate's stretch (build frame, um) against the owner's segments
// mapped into that frame by MappedStretchOf (the classifier's map of a foot), the nearest
// one cut at the end's projection where it falls inside (0, 1).
void CoverCuts(const owners::BroadcastGeometry &geometry, const CellClassTable &table,
               std::span<const std::int64_t> owner_row, double to_um,
               std::vector<std::vector<double>> &lambda)
{
  std::map<std::int64_t, std::size_t> h_of_row;
  for (std::size_t h = 0; h < owner_row.size(); h++)
  {
    h_of_row.emplace(owner_row[h], h);
  }
  std::map<std::int64_t, std::vector<std::size_t>>
      of_cover;  // a cover: its owner's segments
  const auto &segments = geometry.g.segments;
  for (std::size_t s = 0; s < segments.size(); s++)
  {
    const auto it =
        h_of_row.find(geometry.row[static_cast<std::size_t>(segments[s].owner)]);
    if (it != h_of_row.end() && it->second < table.owner_cover.size() &&
        table.owner_cover[it->second] >= 0)
    {
      of_cover[table.owner_cover[it->second]].push_back(s);
    }
  }
  for (const auto &[cover, mine] : of_cover)
  {
    const ServedCover &cv = table.covers.at(static_cast<std::size_t>(cover));
    const ServedCandidate &cand = cv.placement.candidates.at(0);
    std::vector<std::array<double, 4>> mapped;  // per segment a', b' (um, build frame)
    for (const std::size_t s : mine)
    {
      const auto &g = segments[s];
      const auto m = MappedStretchOf(cand.placed, {{{g.a[0] * to_um, g.a[1] * to_um},
                                                    {g.b[0] * to_um, g.b[1] * to_um}}});
      mapped.push_back({m[0][0][0], m[0][0][1], m[0][1][0], m[0][1][1]});
    }
    for (std::size_t line = 0; line < cv.cover.size() && line < cand.stretch.size(); line++)
    {
      for (const auto &interval : cv.cover[line])
      {
        for (const double e : interval)
        {
          const Point3 p = PointAlong(cand.stretch[line], e);
          double best = std::numeric_limits<double>::infinity(), cut = 0.0;
          std::size_t at = 0;
          for (std::size_t i = 0; i < mapped.size(); i++)
          {
            const auto &m = mapped[i];
            const double dx = m[2] - m[0], dy = m[3] - m[1], dd = dx * dx + dy * dy;
            const double t =
                (dd > 0.0) ? ((p[0] - m[0]) * dx + (p[1] - m[1]) * dy) / dd : 0.0;
            const double tc = std::clamp(t, 0.0, 1.0);
            const double d = std::hypot(p[0] - (m[0] + tc * dx), p[1] - (m[1] + tc * dy));
            if (d < best)
            {
              best = d, cut = t, at = i;
            }
          }
          if (!mapped.empty() && cut > 0.0 && cut < 1.0)
          {
            lambda[mine[at]].push_back(cut);
          }
        }
      }
    }
  }
}

// The stage line's words for the device cells' rules of part f (ruling WR-R34): the build's
// counts summed over the ranks, the kept rule points on the largest rank (and their MB),
// the build's seconds at most and on average. Collective.
std::string DeviceCellRulesStage(MPI_Comm comm, std::size_t f,
                                 const cutcell::PartitionWork &work)
{
  long long n[7] = {work.elements, work.slot_elements, work.near_segments, work.balls,
                    work.points,   work.rule_points,   work.kept};
  long long largest = work.rule_points;
  double most = work.seconds, all = work.seconds;
  Mpi::GlobalSum(7, n, comm);
  Mpi::GlobalMax(1, &largest, comm);
  Mpi::GlobalMax(1, &most, comm);
  Mpi::GlobalSum(1, &all, comm);
  const int size = Mpi::Size(comm);
  return fmt::format(
      "the device cells' rules, part {} (elements with owned slots {}, owned "
      "slots {}, near segments {}, balls {}, points {}, rule points {}; elements whose "
      "rules were kept from the part before {}; the largest rank's {} rule points {:.1f} "
      "MB; the build {:.2f} s at most, {:.2f} s on average over {} ranks)",
      f, n[0], n[1], n[2], n[3], n[4], n[5], n[6], largest,
      1e-6 * double(largest) * double(sizeof(mfem::IntegrationPoint)), most, all / size,
      size);
}

// The rules' build on every rank, or a stop told on every rank: cells cut for another mesh
// than the space's (their pieces reach that mesh's elements only), or a refusal of the
// build on any rank (a rank's list is its own share: its refusals are its own). The build
// returns the held rules or, streamed, the energies of its integrands.
template <typename Build>
auto DeviceCellRulesBy(const mfem::ParFiniteElementSpace &fespace, const DeviceCells &cells,
                       const Build &build)
{
  std::string error;
  decltype(build()) rules{};
  if (cells.cut_for != nullptr && cells.cut_for != fespace.GetParMesh())
  {
    error = "IDENTIFICATION v2 the device cells: cut for another mesh than the space's";
  }
  try
  {
    rules = error.empty() ? build() : decltype(build()){};
  }
  catch (const std::exception &e)
  {
    error = e.what();
  }
  StopOnAnyRank(fespace.GetComm(), error);
  return rules;
}

// A segment from a to b (or a point: a = b) meets the reach in every coordinate.
bool Reached(const cutcell::RulesReach &reach, const Point3 &a, const Point3 &b)
{
  for (int d = 0; d < reach.dim; d++)
  {
    if (!reach.Meets(d, a[d], b[d]))
    {
      return false;
    }
  }
  return true;
}

// The reach a list is cut to for the rules on the mesh's local elements (DevicePiecesOf).
cutcell::RulesReach DeviceReach(const owners::OwnerGeometry &g, const mfem::ParMesh &mesh)
{
  const int dim = mesh.SpaceDimension();
  double scale = 1.0;  // the segments' ends and the nodes (a site's point)
  const auto grow = [&](const Point3 &x)
  {
    for (int d = 0; d < dim; d++)
    {
      scale = std::max(scale, std::abs(x[d]));
    }
  };
  for (const owners::OwnerSegment &s : g.segments)
  {
    grow(s.a), grow(s.b);
  }
  for (const owners::KeptChain &chain : g.chains)
  {
    for (const Point3 &x : chain.x)
    {
      grow(x);
    }
  }
  return cutcell::RulesReachOf(mesh, g.R, g.delta, scale);
}

// A site: its chain and node, and the P4 segments of its adjacent pieces (-1: none).
struct DeviceSiteAt
{
  std::size_t chain = 0, node = 0;
  std::int64_t in = -1, out = -1;
};

// The sites: an open chain's ends and the convex kept nodes, in chain and node order, each
// with `in` the last P4 segment of the piece ending there and `out` the first of the piece
// starting there.
std::vector<DeviceSiteAt> DeviceSitesAt(
    const owners::OwnerGeometry &g,
    const std::map<std::pair<std::int32_t, std::int32_t>, std::array<std::size_t, 2>>
        &of_piece)
{
  std::vector<DeviceSiteAt> out;
  for (std::size_t c = 0; c < g.chains.size(); c++)
  {
    const owners::KeptChain &chain = g.chains[c];
    const std::size_t n = chain.x.size(), pieces = owners::PieceCount(chain);
    for (std::size_t v = 0; v < n; v++)
    {
      const bool end = !chain.closed && (v == 0 || v + 1 == n);
      if (!end && owners::TurnSign(chain, v) <= 0)
      {
        continue;
      }
      DeviceSiteAt &at = out.emplace_back();
      at.chain = c, at.node = v;
      const auto ci = static_cast<std::int32_t>(c);
      if (pieces > 0 && (chain.closed || v > 0))
      {
        const auto k = static_cast<std::int32_t>((v + pieces - 1) % pieces);
        const auto it = of_piece.find({ci, k});
        at.in = (it == of_piece.end()) ? -1 : static_cast<std::int64_t>(it->second[1]);
      }
      if (pieces > 0 && (chain.closed || v < pieces))
      {
        const auto it = of_piece.find({ci, static_cast<std::int32_t>(v % pieces)});
        at.out = (it == of_piece.end()) ? -1 : static_cast<std::int64_t>(it->second[0]);
      }
    }
  }
  return out;
}

// A cut list's segments and sites: a segment that meets the reach, a site whose point does,
// and the segments of a kept site's adjacent pieces (their classes decide its point site).
void CutToReach(const cutcell::RulesReach &reach, const owners::OwnerGeometry &g,
                std::vector<DeviceSiteAt> &sites, std::vector<std::uint8_t> &wanted)
{
  for (std::size_t s = 0; s < g.segments.size(); s++)
  {
    wanted[s] = Reached(reach, g.segments[s].a, g.segments[s].b) ? 1 : 0;
  }
  std::erase_if(sites,
                [&](const DeviceSiteAt &at)
                {
                  const Point3 &x = g.chains[at.chain].x[at.node];
                  return !Reached(reach, x, x);
                });
  for (const DeviceSiteAt &at : sites)
  {
    for (const std::int64_t s : {at.in, at.out})
    {
      if (s >= 0)
      {
        wanted[static_cast<std::size_t>(s)] = 1;
      }
    }
  }
}

// THE DEVICE'S CUT (one function for the pieces and for the candidate grid's blocks): the
// sites and the P4 segments wanted (1) for the cut-cell rules on cut_for's local elements;
// none: every site and segment.
struct DeviceCut
{
  std::vector<DeviceSiteAt> sites;
  std::vector<std::uint8_t> wanted;
};
DeviceCut DeviceCutOf(const owners::OwnerGeometry &g, const mfem::ParMesh *cut_for)
{
  // Per (chain, piece) its first and last P4 segment: the segments of the sites' pieces.
  std::map<std::pair<std::int32_t, std::int32_t>, std::array<std::size_t, 2>> of_piece;
  for (std::size_t s = 0; s < g.segments.size(); s++)
  {
    const owners::OwnerSegment &seg = g.segments[s];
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
  DeviceCut out;
  out.sites = DeviceSitesAt(g, of_piece);
  out.wanted.assign(g.segments.size(), 1);
  if (cut_for != nullptr)
  {
    CutToReach(DeviceReach(g, *cut_for), g, out.sites, out.wanted);
  }
  return out;
}

}  // namespace

DevicePieces DevicePiecesOf(const owners::BroadcastGeometry &geometry,
                            const CellClassTable &table, const RouteHandOver &handover,
                            std::span<const std::int64_t> owner_row,
                            const CellClassifier &classify, double to_um,
                            const mfem::ParMesh *cut_for)
{
  const owners::OwnerGeometry &g = geometry.g;
  if (table.run_chain.size() != handover.RunCount() ||
      table.run_raw_off.size() != handover.RunCount() + 1)
  {
    DeviceDefect("the class table is not the hand-over's");
  }
  for (const owners::OwnerSegment &s : g.segments)
  {
    if (s.owner < 0 || static_cast<std::size_t>(s.owner) >= geometry.row.size() ||
        static_cast<std::size_t>(s.owner) >= geometry.raw.size() || s.chain < 0 ||
        static_cast<std::size_t>(s.chain) >= g.chains.size())
    {
      DeviceDefect(fmt::format("a segment of owner {} on chain {}", s.owner, s.chain));
    }
  }
  const auto chain_cuts = ChainCuts(g.chains, table, handover);
  std::vector<std::vector<double>> lambda(g.segments.size());
  CoverCuts(geometry, table, owner_row, to_um, lambda);
  DevicePieces out;
  out.radius = g.R, out.tie_tolerance = g.delta, out.cut_for = cut_for;
  auto [sites, wanted] = DeviceCutOf(g, cut_for);
  std::vector<std::int64_t> first_piece(g.segments.size(), -1),
      last_piece(g.segments.size(), -1);
  for (std::size_t s = 0; s < g.segments.size(); s++)
  {
    if (wanted[s] == 0)
    {
      continue;  // beyond the reach of every rule of this list's mesh: no piece
    }
    const owners::OwnerSegment &seg = g.segments[s];
    auto &lam = lambda[s];
    for (const double p : chain_cuts[static_cast<std::size_t>(seg.chain)])
    {
      if (seg.t0 < p && p < seg.t1)
      {
        lam.push_back((p - seg.t0) / (seg.t1 - seg.t0));
      }
    }
    lam.push_back(0.0);
    lam.push_back(1.0);
    std::sort(lam.begin(), lam.end());
    lam.erase(std::unique(lam.begin(), lam.end()), lam.end());
    const std::int32_t label = owners::SampleLabelOf(geometry, seg.owner);
    first_piece[s] = static_cast<std::int64_t>(out.pieces.size());
    for (std::size_t i = 0; i + 1 < lam.size(); i++)
    {
      DevicePiece &piece = out.pieces.emplace_back();
      piece.segment = static_cast<std::int64_t>(s), piece.owner = seg.owner;
      piece.first = Along(seg, lam[i]), piece.last = Along(seg, lam[i + 1]);
      piece.key = classify.Key(label, Along(seg, 0.5 * (lam[i] + lam[i + 1])));
    }
    last_piece[s] = static_cast<std::int64_t>(out.pieces.size()) - 1;
  }
  // The sites' points, keys and adjacent pieces (on the classifier's candidate grid).
  const owners::SegmentGrid &grid = classify.Grid();
  for (const DeviceSiteAt &at : sites)
  {
    DeviceSite &site = out.sites.emplace_back();
    site.x = g.chains[at.chain].x[at.node];
    const owners::PointOwner po = owners::OwnerOfPoint(g, grid, site.x);
    site.key = classify.Key(owners::SampleLabelOf(geometry, po.owner), site.x);
    site.in = (at.in < 0) ? -1 : last_piece[static_cast<std::size_t>(at.in)];
    site.out = (at.out < 0) ? -1 : first_piece[static_cast<std::size_t>(at.out)];
  }
  return out;
}

void AddDeviceKeyBlocks(const owners::OwnerGeometry &g, const mfem::ParMesh &cut_for,
                        owners::CellBlocks &blocks)
{
  const DeviceCut cut = DeviceCutOf(g, &cut_for);
  const double reach = g.R + g.delta;  // the keys' query: Near(x, R + delta)
  for (std::size_t s = 0; s < g.segments.size(); s++)
  {
    if (cut.wanted[s] != 0)  // its pieces' key points lie on it
    {
      const owners::OwnerSegment &seg = g.segments[s];
      blocks.Add({std::min(seg.a[0], seg.b[0]), std::min(seg.a[1], seg.b[1]),
                  std::min(seg.a[2], seg.b[2])},
                 {std::max(seg.a[0], seg.b[0]), std::max(seg.a[1], seg.b[1]),
                  std::max(seg.a[2], seg.b[2])},
                 reach);
    }
  }
  for (const DeviceSiteAt &at : cut.sites)
  {
    const Point3 &x = g.chains[at.chain].x[at.node];
    blocks.Add(x, x, reach);
  }
}

std::string DevicePiecesKeptLine(MPI_Comm comm, const DevicePieces &pieces)
{
  const bool root = Mpi::Root(comm);
  const auto p = static_cast<long long>(pieces.pieces.size()),
             s = static_cast<long long>(pieces.sites.size());
  constexpr long long none = std::numeric_limits<long long>::max();
  long long least[2] = {root ? none : p, root ? none : s},
            most[2] = {root ? 0 : p, root ? 0 : s};
  long long sum[4] = {root ? 0 : p, root ? 0 : s, root ? p : 0, root ? s : 0};
  Mpi::GlobalMin(2, least, comm);
  Mpi::GlobalMax(2, most, comm);
  Mpi::GlobalSum(4, sum, comm);
  if (Mpi::Size(comm) == 1)
  {
    return fmt::format("Identification v2 serving, the device pieces: one rank, the whole "
                       "lists ({} pieces, {} sites)",
                       p, s);
  }
  const std::string others = (Mpi::Size(comm) == 2)
                                 ? std::string("the one rank")
                                 : fmt::format("the {} ranks", Mpi::Size(comm) - 1);
  return fmt::format(
      "Identification v2 serving, the device pieces kept by {} but the root "
      "(whose lists are whole): pieces {} at least, {} at most, {} in all, of {}; sites "
      "{} at least, {} at most, {} in all, of {}",
      others, least[0], most[0], sum[0], sum[2], least[1], most[1], sum[1], sum[3]);
}

DeviceCells DeviceCellsAt(const DevicePieces &pieces, const CellClassifier &classify,
                          const CellClassTable &table,
                          std::span<const std::uint8_t> record_served, std::size_t f)
{
  if (table.parts < 0 || f >= static_cast<std::size_t>(table.parts))
  {
    throw std::invalid_argument(
        fmt::format("IDENTIFICATION v2 the device cells: part {} of {}", f, table.parts));
  }
  const auto n = static_cast<std::int64_t>(record_served.size());
  if (2 * n + 1 > std::numeric_limits<int>::max())
  {
    throw std::invalid_argument(
        fmt::format("IDENTIFICATION v2 the device cells: {} records exceed the slots", n));
  }
  // A key's SERVED record at f, -1 for every other class.
  const auto served = [&](const SampleKey &key) -> std::int64_t
  {
    const std::int32_t c = classify.Class(key, f);
    if (c >= n)
    {
      DeviceDefect(fmt::format("a class names record {} of {}", c, n));
    }
    return (c >= 0 && record_served[static_cast<std::size_t>(c)] != 0) ? c : -1;
  };
  const auto piece_slot = [n](std::int64_t k)
  { return static_cast<int>(k >= 0 ? n + 1 + k : 2 * n + 1); };
  DeviceCells cells;
  cells.radius = pieces.radius, cells.tie_tolerance = pieces.tie_tolerance;
  cells.cut_for = pieces.cut_for;
  const std::vector<DevicePiece> &p = pieces.pieces;
  std::vector<std::int64_t> of(p.size());
  for (std::size_t i = 0; i < p.size(); i++)
  {
    of[i] = served(p[i].key);
  }
  std::vector<std::uint8_t> used(static_cast<std::size_t>(2 * n + 2), 0);
  for (std::size_t i = 0; i < p.size();)
  {
    std::size_t j = i + 1;
    while (j < p.size() && p[j].segment == p[i].segment && of[j] == of[i])
    {
      j++;
    }
    const Point3 &a = p[i].first, &b = p[j - 1].last;
    cells.segments.push_back(
        {piece_slot(of[i]), a, {b[0] - a[0], b[1] - a[1], b[2] - a[2]}});
    used[static_cast<std::size_t>(piece_slot(of[i]))] = 1;
    i = j;
  }
  for (const DeviceSite &site : pieces.sites)
  {
    const std::int64_t k = served(site.key);
    const auto differs = [&](std::int64_t i)
    { return i >= 0 && of[static_cast<std::size_t>(i)] != k; };
    if (differs(site.in) || differs(site.out))
    {
      const int slot = static_cast<int>(k >= 0 ? k : n);
      cells.segments.push_back({slot, site.x, {0.0, 0.0, 0.0}});
      used[static_cast<std::size_t>(slot)] = 1;
    }
    const auto in = static_cast<std::size_t>(site.in),
               out = static_cast<std::size_t>(site.out);
    if (site.in >= 0 && site.out >= 0 && p[in].owner != p[out].owner && of[in] != of[out])
    {
      cells.boundary_wedges++;
    }
  }
  for (std::int64_t slot = 0; slot < 2 * n + 1; slot++)
  {
    if (slot != n && used[static_cast<std::size_t>(slot)] != 0)
    {
      cells.slots.push_back(static_cast<int>(slot));
      cells.record.push_back(slot < n ? slot : slot - n - 1);
    }
  }
  return cells;
}

bool SameCellGeometry(const DeviceCells &a, const DeviceCells &b)
{
  const auto same = [](double x, double y)
  { return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y); };
  if (a.segments.size() != b.segments.size() || a.slots.size() != b.slots.size() ||
      !same(a.radius, b.radius) || !same(a.tie_tolerance, b.tie_tolerance))
  {
    return false;
  }
  for (std::size_t k = 0; k < a.segments.size(); k++)
  {
    for (int d = 0; d < 3; d++)
    {
      if (!same(a.segments[k].first[d], b.segments[k].first[d]) ||
          !same(a.segments[k].direction[d], b.segments[k].direction[d]))
      {
        return false;
      }
    }
  }
  // Each slot value (the segments' then the wanted) by its rank among the part's values.
  const auto ranks = [](const DeviceCells &c)
  {
    std::vector<int> v;
    for (const auto &s : c.segments)
    {
      v.push_back(s.slot);
    }
    v.insert(v.end(), c.slots.begin(), c.slots.end());
    std::vector<int> sorted = v;
    std::sort(sorted.begin(), sorted.end());
    sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());
    for (int &x : v)
    {
      x = static_cast<int>(std::lower_bound(sorted.begin(), sorted.end(), x) -
                           sorted.begin());
    }
    return v;
  };
  return ranks(a) == ranks(b);
}

void ShareDeviceCellSlots(MPI_Comm comm, DeviceCells &cells)
{
  std::vector<int> slots = cells.slots;
  std::vector<std::int64_t> record = cells.record;
  std::array<double, 3> scale{};
  if (Mpi::Root(comm))
  {
    scale = cutcell::SegmentsScale(cells.segments);
  }
  auto n = static_cast<std::int64_t>(slots.size());
  Mpi::Broadcast(1, &n, 0, comm);
  slots.resize(static_cast<std::size_t>(n)), record.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, slots.data(), 0, comm);
  Mpi::BroadcastLarge(n, record.data(), 0, comm);
  Mpi::Broadcast(3, scale.data(), 0, comm);
  std::string error;
  if (!std::includes(slots.begin(), slots.end(), cells.slots.begin(), cells.slots.end()))
  {
    error = "IDENTIFICATION v2 the device cells: a rank's slot is not among the root's";
  }
  StopOnAnyRank(comm, error);
  cells.slots = std::move(slots), cells.record = std::move(record), cells.scale = scale;
}

std::vector<std::uint8_t> RecordsServedOf(MPI_Comm comm,
                                          std::span<const ServedRecord> records)
{
  std::vector<std::uint8_t> served;
  if (Mpi::Root(comm))
  {
    for (const ServedRecord &r : records)
    {
      served.push_back(RecordServed(r.record) ? 1 : 0);
    }
  }
  auto n = static_cast<std::int64_t>(served.size());
  Mpi::Broadcast(1, &n, 0, comm);
  served.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, served.data(), 0, comm);
  return served;
}

cutcell::PartitionCellRules DeviceCellRules(const mfem::ParFiniteElementSpace &fespace,
                                            const DeviceCells &cells, std::size_t f,
                                            bool axisymmetric)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R34 (2))
  auto rules =
      DeviceCellRulesBy(fespace, cells,
                        [&]
                        {
                          return cutcell::BuildPartitionCellRules(
                              fespace, cells.segments, cells.radius, cells.tie_tolerance,
                              cells.slots, axisymmetric, cells.scale);
                        });
  MPI_Comm comm = fespace.GetComm();
  PrintServingStage(comm, DeviceCellRulesStage(comm, f, rules.work), started);
  return rules;
}

cutcell::PartitionCellRules DeviceCellRules(const mfem::ParFiniteElementSpace &fespace,
                                            const DeviceCells &cells, std::size_t f,
                                            cutcell::PartitionCellRules &&held,
                                            const DeviceCells &held_cells,
                                            bool axisymmetric)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R34 (2))
  auto rules =
      DeviceCellRulesBy(fespace, cells,
                        [&]
                        {
                          return cutcell::RebuildPartitionCellRules(
                              fespace, cells.segments, cells.radius, cells.tie_tolerance,
                              cells.slots, std::move(held), held_cells.segments,
                              held_cells.slots, axisymmetric, cells.scale);
                        });
  MPI_Comm comm = fespace.GetComm();
  PrintServingStage(comm, DeviceCellRulesStage(comm, f, rules.work), started);
  return rules;
}

namespace
{

void EnergyScaleOrThrow(double to_joule)
{
  if (!std::isfinite(to_joule) || !(to_joule > 0.0))
  {
    throw std::invalid_argument(
        fmt::format("IDENTIFICATION v2 the device cells: the energy scale {} J", to_joule));
  }
}

// The root's refusal of part f's slot records (empty: none; another rank's: empty).
std::string SlotRecordsRefusal(MPI_Comm comm, const std::vector<std::int64_t> &record,
                               std::size_t slots, std::size_t f,
                               const std::vector<ServedRecord> &records)
{
  if (!Mpi::Root(comm))
  {
    return {};
  }
  if (record.size() != slots)
  {
    return fmt::format("IDENTIFICATION v2 the device cells: part {} holds {} records for "
                       "{} slots",
                       f, record.size(), slots);
  }
  for (const std::int64_t k : record)
  {
    if (k < 0 || static_cast<std::size_t>(k) >= records.size() ||
        records[static_cast<std::size_t>(k)].record.field.field !=
            static_cast<std::int32_t>(f))
    {
      return fmt::format("IDENTIFICATION v2 the device cells: a slot's record {} is not "
                         "one of the root's {} at part {}",
                         k, records.size(), f);
    }
  }
  return {};
}

// The root's records of a part from its slots' energies e ([slot][level], summed over the
// processes).
void SetDeviceCellRecords(const std::vector<std::array<double, 2>> &e,
                          const std::vector<std::int64_t> &record, double to_joule,
                          std::vector<ServedRecord> &records)
{
  std::map<std::int64_t, std::array<double, 2>> sum;  // per record its levels 2 and 3
  for (std::size_t i = 0; i < record.size(); i++)
  {
    auto &s = sum[record[i]];
    s[0] += e[i][0], s[1] += e[i][1];
  }
  for (const auto &[k, s] : sum)
  {
    ServedRecord &r = records[static_cast<std::size_t>(k)];
    r.record.cell_device = to_joule * s[1];
    r.record.cell_bar = to_joule * std::abs(s[1] - s[0]);
    r.record.cell_device_d = (r.cell_word == kCellReadWord) ? r.record.cell_device : 0.0;
    r.cell_device_evaluated = true;
  }
}

}  // namespace

void DeviceCellEnergies(const mfem::ParFiniteElementSpace &fespace,
                        const cutcell::CellIntegrand &q,
                        const cutcell::Permittivity &epsilon, const DeviceCells &cells,
                        double to_joule, std::size_t f, std::vector<ServedRecord> &records,
                        bool axisymmetric)
{
  const auto rules = DeviceCellRules(fespace, cells, f, axisymmetric);
  DeviceCellEnergies(rules, fespace, q, epsilon, cells.record, to_joule, f, records);
}

void DeviceCellEnergies(const cutcell::PartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace,
                        const cutcell::CellIntegrand &q,
                        const cutcell::Permittivity &epsilon,
                        const std::vector<std::int64_t> &record, double to_joule,
                        std::size_t f, std::vector<ServedRecord> &records,
                        const cutcell::ReferenceValueTable *gradients)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R25 (A))
  EnergyScaleOrThrow(to_joule);
  MPI_Comm comm = fespace.GetComm();
  StopOnAnyRank(comm, SlotRecordsRefusal(comm, record, rules.slots, f, records));
  const std::size_t past_before = gradients ? gradients->PastCap() : 0;
  const auto e = cutcell::ApplyPartitionCellRules(rules, fespace, q, epsilon);
  // The rule points the integrand's table of gradients evaluated past its bound, summed
  // over the ranks (each such point is evaluated as before: slower, not different).
  auto past = static_cast<std::int64_t>(gradients ? gradients->PastCap() - past_before : 0);
  if (gradients != nullptr)
  {
    Mpi::GlobalSum(1, &past, comm);
  }
  if (Mpi::Root(comm))
  {
    SetDeviceCellRecords(e, record, to_joule, records);
  }
  PrintServingStage(
      comm,
      (gradients != nullptr)
          ? fmt::format("the device cells' energies, part {} (rule points past the kept "
                        "gradients' bound: {})",
                        f, past)
          : fmt::format("the device cells' energies, part {}", f),
      started);
}

StreamedDeviceCellCounts DeviceCellEnergiesStreamed(
    const mfem::ParFiniteElementSpace &fespace, std::span<const cutcell::CellIntegrand> q,
    const cutcell::Permittivity &epsilon, const DeviceCells &cells,
    std::span<const std::vector<std::int64_t>> record, double to_joule, std::size_t f0,
    std::vector<ServedRecord> &records, bool axisymmetric,
    const cutcell::ReferenceValueTable *gradients)
{
  const auto started = std::chrono::steady_clock::now();  // the rules' stage line
  const auto seconds = [](double s)
  {
    return std::chrono::duration_cast<std::chrono::steady_clock::duration>(
        std::chrono::duration<double>(s));
  };
  EnergyScaleOrThrow(to_joule);
  if (record.size() != q.size())
  {
    throw std::invalid_argument("IDENTIFICATION v2 the device cells: one slot records "
                                "list an integrand");
  }
  MPI_Comm comm = fespace.GetComm();
  for (std::size_t i = 0; i < q.size(); i++)  // every field's refusal before the build
  {
    StopOnAnyRank(comm,
                  SlotRecordsRefusal(comm, record[i], cells.slots.size(), f0 + i, records));
  }
  const auto streamed = DeviceCellRulesBy(
      fespace, cells,
      [&]
      {
        return cutcell::StreamPartitionCellEnergies(
            fespace, q, epsilon, cells.segments, cells.radius, cells.tie_tolerance,
            cells.slots, axisymmetric, cells.scale, gradients);
      });
  double energy = 0.0;  // the build's line: its own seconds, the energies' apart
  for (const double s : streamed.energy_seconds)
  {
    energy += s;
  }
  PrintServingStage(comm, DeviceCellRulesStage(comm, f0, streamed.work),
                    started + seconds(energy));
  // The rule points the shared table evaluated past its bound a field, summed over the
  // ranks (each such point is evaluated as before: slower, not different).
  StreamedDeviceCellCounts out;
  out.points_past_bound.assign(streamed.past_cap.begin(), streamed.past_cap.end());
  out.blocks = streamed.blocks, out.block_bytes = streamed.block_bytes,
  out.element_bytes = streamed.element_bytes;
  std::vector<std::int64_t> &past = out.points_past_bound;
  if (gradients != nullptr)
  {
    Mpi::GlobalSum(static_cast<int>(past.size()), past.data(), comm);
  }
  for (std::size_t i = 0; i < q.size(); i++)
  {
    const auto at = std::chrono::steady_clock::now();
    const auto e = streamed.Energies(i, comm);
    if (Mpi::Root(comm))
    {
      SetDeviceCellRecords(e, record[i], to_joule, records);
    }
    PrintServingStage(comm,
                      (gradients != nullptr)
                          ? fmt::format("the device cells' energies, part {} (rule points "
                                        "past the kept gradients' bound: {})",
                                        f0 + i, past[i])
                          : fmt::format("the device cells' energies, part {}", f0 + i),
                      at - seconds(streamed.energy_seconds[i]));
  }
  return out;
}

namespace
{

// PotentialDeviceCellEnergies' body, each group's table of gradients of table_bytes.
PotentialDeviceCellCounts
PotentialCellEnergiesOnTables(MPI_Comm comm,
                              std::span<const mfem::ParGridFunction *const> potentials,
                              const std::function<DeviceCells(std::size_t)> &cells_of,
                              const cutcell::Permittivity &epsilon, double to_joule,
                              std::vector<ServedRecord> &records, std::size_t table_bytes)
{
  for (const mfem::ParGridFunction *phi : potentials)
  {
    if (phi == nullptr)
    {
      throw std::invalid_argument(
          "the device cells' energies: a part without its potential");
    }
  }
  // A GROUP: the parts f0 to f - 1 in a row whose cells are one geometry on one space.
  std::optional<DeviceCells> first;
  std::vector<std::vector<std::int64_t>> group_record;
  std::size_t f0 = 0;
  PotentialDeviceCellCounts out;
  out.boundary_wedges.assign(potentials.size(), 0);
  out.points_past_bound.assign(potentials.size(), 0);
  std::string local_error;
  const auto serve = [&](std::size_t end)  // the group's parts f0 to end - 1
  {
    const auto gradients = std::make_shared<cutcell::ReferenceValueTable>(
        cutcell::ReferenceValueTable::Gradients(table_bytes));
    std::vector<cutcell::CellIntegrand> q;
    for (std::size_t f = f0; f < end; f++)
    {
      q.push_back(cutcell::PotentialDensity(*potentials[f], gradients));
    }
    const auto streamed = DeviceCellEnergiesStreamed(
        *potentials[f0]->ParFESpace(), q, epsilon, *first, group_record, to_joule, f0,
        records, false, gradients.get());
    std::copy(streamed.points_past_bound.begin(), streamed.points_past_bound.end(),
              out.points_past_bound.begin() + static_cast<std::ptrdiff_t>(f0));
    out.blocks += streamed.blocks;
    out.block_bytes = std::max(out.block_bytes, streamed.block_bytes);
    out.element_bytes = std::max(out.element_bytes, streamed.element_bytes);
  };
  for (std::size_t f = 0; f < potentials.size(); f++)
  {
    DeviceCells at;
    try
    {
      at = cells_of(f);
    }
    catch (const std::exception &e)
    {
      local_error = std::string("the device cells: ") + e.what();
    }
    StopOnAnyRank(comm, local_error);
    ShareDeviceCellSlots(comm, at);
    out.boundary_wedges[f] = at.boundary_wedges;
    bool same = first.has_value() && SameCellGeometry(*first, at) &&
                potentials[f]->ParFESpace() == potentials[f0]->ParFESpace();
    Mpi::Broadcast(1, &same, 0, comm);  // the root's whole cells decide
    if (same)
    {
      group_record.push_back(std::move(at.record));
      continue;
    }
    if (first.has_value())
    {
      serve(f);  // the next part's cells are formed before the group's energies
    }
    group_record.clear();
    group_record.push_back(std::move(at.record));
    first = std::move(at);
    f0 = f, out.rule_builds++;
  }
  if (first.has_value())
  {
    serve(potentials.size());
  }
  return out;
}

}  // namespace

PotentialDeviceCellCounts
PotentialDeviceCellEnergies(MPI_Comm comm,
                            std::span<const mfem::ParGridFunction *const> potentials,
                            const std::function<DeviceCells(std::size_t)> &cells_of,
                            const cutcell::Permittivity &epsilon, double to_joule,
                            std::vector<ServedRecord> &records)
{
  return PotentialCellEnergiesOnTables(comm, potentials, cells_of, epsilon, to_joule,
                                       records, cutcell::kCellIntegrandTableBytes);
}

namespace internal
{

PotentialDeviceCellCounts PotentialDeviceCellEnergiesOnTables(
    MPI_Comm comm, std::span<const mfem::ParGridFunction *const> potentials,
    const std::function<DeviceCells(std::size_t)> &cells_of,
    const cutcell::Permittivity &epsilon, double to_joule,
    std::vector<ServedRecord> &records, std::size_t table_bytes)
{
  return PotentialCellEnergiesOnTables(comm, potentials, cells_of, epsilon, to_joule,
                                       records, table_bytes);
}

}  // namespace internal

}  // namespace palace::identv2
