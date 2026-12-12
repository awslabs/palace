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
                                           const HandOver &handover)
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

}  // namespace

DevicePieces DevicePiecesOf(const owners::BroadcastGeometry &geometry,
                            const CellClassTable &table, const HandOver &handover,
                            std::span<const std::int64_t> owner_row,
                            const CellClassifier &classify, double to_um,
                            std::span<const std::uint8_t> wanted,
                            const owners::SegmentGrid *grid_given)
{
  const owners::OwnerGeometry &g = geometry.g;
  if (table.run_chain.size() != handover.RunCount() ||
      table.run_raw_off.size() != handover.RunCount() + 1)
  {
    DeviceDefect("the class table is not the hand-over's");
  }
  if (!wanted.empty() && wanted.size() != g.segments.size())
  {
    DeviceDefect("the wanted flags are not the segments'");
  }
  const auto want = [&wanted](std::size_t s) { return wanted.empty() || wanted[s] != 0; };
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
  out.radius = g.R, out.tie_tolerance = g.delta;
  std::vector<std::int64_t> first_piece(g.segments.size()), last_piece(g.segments.size());
  std::map<std::pair<std::int32_t, std::int32_t>, std::array<std::size_t, 2>> of_piece;
  for (std::size_t s = 0; s < g.segments.size(); s++)
  {
    const owners::OwnerSegment &seg = g.segments[s];
    first_piece[s] = last_piece[s] = -1;  // a segment not wanted: no piece
    if (want(s))
    {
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
  // The sites: an open chain's ends and the convex kept nodes, each with its adjacent
  // pieces.
  std::optional<owners::SegmentGrid> own_grid;  // none given: over all segments
  if (grid_given == nullptr)
  {
    own_grid.emplace(g.segments, g.R);
  }
  const owners::SegmentGrid &grid = (grid_given != nullptr) ? *grid_given : *own_grid;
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
      // The adjacent segments the whole list gives this node (-1: none).
      const auto ci = static_cast<std::int32_t>(c);
      std::int64_t in_segment = -1, out_segment = -1;
      if (pieces > 0 && (chain.closed || v > 0))
      {
        const auto k = static_cast<std::int32_t>((v + pieces - 1) % pieces);
        const auto it = of_piece.find({ci, k});
        in_segment = (it == of_piece.end()) ? -1 : static_cast<std::int64_t>(it->second[1]);
      }
      if (pieces > 0 && (chain.closed || v < pieces))
      {
        const auto it = of_piece.find({ci, static_cast<std::int32_t>(v % pieces)});
        out_segment =
            (it == of_piece.end()) ? -1 : static_cast<std::int64_t>(it->second[0]);
      }
      if (!wanted.empty() &&
          ((in_segment < 0 && out_segment < 0) ||
           (in_segment >= 0 && !want(static_cast<std::size_t>(in_segment))) ||
           (out_segment >= 0 && !want(static_cast<std::size_t>(out_segment)))))
      {
        continue;  // a cut list: a site only where its adjacent segments are wanted
      }
      DeviceSite &site = out.sites.emplace_back();
      site.x = chain.x[v];
      const owners::PointOwner po = owners::OwnerOfPoint(g, grid, site.x);
      site.key = classify.Key(owners::SampleLabelOf(geometry, po.owner), site.x);
      site.in = (in_segment < 0) ? -1 : last_piece[static_cast<std::size_t>(in_segment)];
      site.out =
          (out_segment < 0) ? -1 : first_piece[static_cast<std::size_t>(out_segment)];
    }
  }
  return out;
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

std::vector<std::uint8_t> DeviceSegmentsWanted(const owners::BroadcastGeometry &geometry,
                                               const mfem::ParMesh &mesh)
{
  const owners::OwnerGeometry &g = geometry.g;
  // A scale no smaller than any list's cut from these segments (its ends lie on them; a
  // point site is a kept node).
  double scale = 1.0;
  for (const owners::OwnerSegment &s : g.segments)
  {
    for (int d = 0; d < 3; d++)
    {
      scale = std::max({scale, std::abs(s.a[d]), std::abs(s.b[d])});
    }
  }
  for (const owners::KeptChain &chain : g.chains)
  {
    for (const Point3 &x : chain.x)
    {
      scale = std::max({scale, std::abs(x[0]), std::abs(x[1]), std::abs(x[2])});
    }
  }
  scale *= 1.0 + 1e-6;
  const cutcell::ElementsReach reach = cutcell::ElementsReachOf(mesh, g.R, g.delta, scale);
  const double m = reach.reach + 1e-6 * scale;
  std::vector<std::uint8_t> wanted(g.segments.size(), 1);
  for (std::size_t s = 0; s < g.segments.size(); s++)
  {
    const owners::OwnerSegment &seg = g.segments[s];
    for (int d = 0; d < reach.dim; d++)
    {
      if (std::max(seg.a[d], seg.b[d]) < reach.lo[d] - m ||
          std::min(seg.a[d], seg.b[d]) > reach.hi[d] + m)
      {
        wanted[s] = 0;  // also every segment of a rank with no element (lo > hi)
      }
    }
  }
  return wanted;
}

void ShareWholeDeviceCells(MPI_Comm comm, DeviceCells &cells, int dim)
{
  const bool root = Mpi::Root(comm);
  double scale = root ? cutcell::SegmentsScale(cells.segments, dim) : 0.0;
  auto n = static_cast<std::int64_t>(root ? cells.slots.size() : 0);
  if (root && cells.record.size() != cells.slots.size())
  {
    n = -1;  // told on every rank below
  }
  Mpi::Broadcast(1, &n, 0, comm);
  Mpi::Broadcast(1, &scale, 0, comm);
  if (n < 0)
  {
    DeviceDefect("the root's slots and records differ in count");
  }
  cells.slots.resize(static_cast<std::size_t>(n));
  cells.record.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, cells.slots.data(), 0, comm);
  Mpi::BroadcastLarge(n, cells.record.data(), 0, comm);
  cells.scale = scale;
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
  const double heap = ServingHeapBytes()[0];              // log only: the rules' bytes
  auto rules = cutcell::BuildPartitionCellRules(fespace, cells.segments, cells.radius,
                                                cells.tie_tolerance, cells.slots,
                                                axisymmetric, cells.scale);
  ServingPartAdd(fmt::format("part {}'s rules bytes (count)", f),
                 ServingHeapBytes()[0] - heap);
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
  const double heap = ServingHeapBytes()[0];              // log only: the rules' bytes
  auto rules = cutcell::RebuildPartitionCellRules(
      fespace, cells.segments, cells.radius, cells.tie_tolerance, cells.slots,
      std::move(held), held_cells.segments, held_cells.slots, axisymmetric, cells.scale);
  ServingPartAdd(fmt::format("part {}'s rules bytes, net of the held part's (count)", f),
                 ServingHeapBytes()[0] - heap);
  MPI_Comm comm = fespace.GetComm();
  PrintServingStage(comm, DeviceCellRulesStage(comm, f, rules.work), started);
  return rules;
}

void DeviceCellEnergies(const mfem::ParFiniteElementSpace &fespace,
                        const cutcell::CellIntegrand &q,
                        const cutcell::Permittivity &epsilon, const DeviceCells &cells,
                        double to_joule, std::size_t f, std::vector<ServedRecord> &records,
                        bool axisymmetric)
{
  const auto rules = DeviceCellRules(fespace, cells, f, axisymmetric);
  DeviceCellEnergies(rules, fespace, q, epsilon, cells.record, to_joule, f, records);
}

namespace
{

// The root's refusal of part f's slot records (empty: none; elsewhere empty).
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
  for (std::size_t i = 0; i < record.size(); i++)
  {
    const std::int64_t k = record[i];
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

// The root's records set from a part's slot energies e ([slot][level], summed over the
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

void EnergyScaleOrThrow(double to_joule)
{
  if (!std::isfinite(to_joule) || !(to_joule > 0.0))
  {
    throw std::invalid_argument(
        fmt::format("IDENTIFICATION v2 the device cells: the energy scale {} J", to_joule));
  }
}

}  // namespace

void DeviceCellEnergies(const cutcell::PartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace,
                        const cutcell::CellIntegrand &q,
                        const cutcell::Permittivity &epsilon,
                        const std::vector<std::int64_t> &record, double to_joule,
                        std::size_t f, std::vector<ServedRecord> &records)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line (WR-R25 (A))
  EnergyScaleOrThrow(to_joule);
  MPI_Comm comm = fespace.GetComm();
  StopOnAnyRank(comm, SlotRecordsRefusal(comm, record, rules.slots, f, records));
  const auto e = cutcell::ApplyPartitionCellRules(rules, fespace, q, epsilon);
  if (Mpi::Root(comm))
  {
    SetDeviceCellRecords(e, record, to_joule, records);
  }
  PrintServingStage(comm, fmt::format("the device cells' energies, part {}", f), started);
}

void DeviceCellEnergiesStreamed(const mfem::ParFiniteElementSpace &fespace,
                                std::span<const cutcell::CellIntegrand> q,
                                const cutcell::Permittivity &epsilon,
                                const DeviceCells &cells,
                                std::span<const std::vector<std::int64_t>> record,
                                double to_joule, std::size_t f0,
                                std::vector<ServedRecord> &records, bool axisymmetric,
                                std::span<const cutcell::GivenIntegrand> given)
{
  const auto started = std::chrono::steady_clock::now();  // its stage line
  EnergyScaleOrThrow(to_joule);
  if (record.size() != q.size() || q.empty())
  {
    throw std::invalid_argument("IDENTIFICATION v2 the device cells: not one slot "
                                "records list a field of the group");
  }
  MPI_Comm comm = fespace.GetComm();
  std::string error;
  for (std::size_t i = 0; i < q.size() && error.empty(); i++)
  {
    error = SlotRecordsRefusal(comm, record[i], cells.slots.size(), f0 + i, records);
  }
  StopOnAnyRank(comm, error);
  cutcell::StreamedCellEnergies streamed;
  try  // this rank's elements: a throw is told on every rank before the reductions
  {
    streamed = cutcell::StreamPartitionCellEnergiesLevelled(
        fespace, q, epsilon, cells.segments, cells.radius, cells.tie_tolerance, cells.slots,
        axisymmetric, cells.scale, cutcell::kRuleLevelAbove, cutcell::kRuleLevelLeast,
        given);
  }
  catch (const std::exception &e)
  {
    error = std::string("the device cells' rules and energies: ") + e.what() + "\n";
  }
  StopOnAnyRank(comm, error);
  for (std::size_t i = 0; i < q.size(); i++)
  {
    const auto e = streamed.Energies(i, cells.slots.size(), comm);
    if (Mpi::Root(comm))
    {
      SetDeviceCellRecords(e, record[i], to_joule, records);
    }
  }
  double most = streamed.energy_seconds, all = streamed.energy_seconds;
  auto met = static_cast<long long>(streamed.met.size()), met_all = met;
  long long given_sum[2] = {streamed.given, streamed.given > 0 ? 1 : 0};
  long long helped[2] = {streamed.helped, streamed.helped > 0 ? 1 : 0};
  long long valued = streamed.valued;
  Mpi::GlobalSum(1, &valued, comm);
  Mpi::GlobalMax(1, &most, comm);
  Mpi::GlobalSum(1, &all, comm);
  Mpi::GlobalMax(1, &met, comm);
  Mpi::GlobalSum(1, &met_all, comm);
  Mpi::GlobalSum(2, given_sum, comm);
  Mpi::GlobalSum(2, helped, comm);
  const std::string build = DeviceCellRulesStage(comm, f0, streamed.work);
  // THE SLOWEST BUILD'S RANK (log only): its load over the target and what it did.
  struct
  {
    double seconds;
    int rank;
  } slow = {streamed.work.seconds, Mpi::Rank(comm)}, slowest = {0.0, 0};
  MPI_Allreduce(&slow, &slowest, 1, MPI_DOUBLE_INT, MPI_MAXLOC, comm);
  long long of_slowest[3] = {0, 0, 0};
  if (slowest.rank == Mpi::Rank(comm))
  {
    of_slowest[0] = (streamed.target > 0) ? (100 * streamed.load) / streamed.target : 0;
    of_slowest[1] = (streamed.given > 0) ? 1 : ((streamed.helped > 0) ? 2 : 0);
    of_slowest[2] = streamed.given + streamed.helped;
  }
  Mpi::GlobalSum(3, of_slowest, comm);
  PrintServingStage(
      comm,
      fmt::format("the device cells' rules and energies an element at a time, parts {} to "
                  "{} (no rules held; slots met {} on the rank with the most, {} summed "
                  "over the ranks; the energies {:.2f} s at most, {:.2f} s on average; the "
                  "build levelled: {} elements given by {} ranks to {} helping ranks in {} "
                  "rounds, {} of them integrated there; the slowest build's rank held {} % "
                  "of the target load and {} {} elements); its build: {}",
                  f0, f0 + q.size() - 1, met, met_all, most, all / Mpi::Size(comm),
                  given_sum[0], given_sum[1], helped[1], streamed.rounds, valued,
                  of_slowest[0],
                  (of_slowest[1] == 1) ? "gave" : ((of_slowest[1] == 2) ? "took" : "moved"),
                  of_slowest[2], build),
      started);
}

}  // namespace palace::identv2
