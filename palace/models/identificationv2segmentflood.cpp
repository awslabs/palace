// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2segmentflood.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "models/surfaceresponselocator.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// A flooded segment's record: the asking rank, the segment's index there, the start cell (a
// local element of the receiver, or -1 with the sender's face-neighbour slot), its ends p0,
// p1 and m, in the mesh's unit (the station walk's record).
constexpr std::size_t kFloodRecord = 13;

// Whether the segment p0 -> p1 meets the box [low - margin, high + margin] (the slab test;
// the station walk's arithmetic).
bool FloodMeetsBox(const Point3 &p0, const Point3 &p1, const Point3 &low,
                   const Point3 &high, double margin)
{
  double t0 = 0.0, t1 = 1.0;
  for (int d = 0; d < 3; d++)
  {
    const double lo = low[d] - margin, hi = high[d] + margin, v = p1[d] - p0[d];
    if (v == 0.0)
    {
      if (p0[d] < lo || p0[d] > hi)
      {
        return false;
      }
      continue;
    }
    double a = (lo - p0[d]) / v, b = (hi - p0[d]) / v;
    if (a > b)
    {
      std::swap(a, b);
    }
    t0 = std::max(t0, a);
    t1 = std::min(t1, b);
    if (t0 > t1)
    {
      return false;
    }
  }
  return true;
}

// The segments a rank reached, by (owner, id), with their lattice ends and frames.
class Flood
{
public:
  Flood(WalkMesh &walk_, double delta_out_) : walk(walk_), delta_out(delta_out_) {}
  WalkMesh &walk;
  double delta_out;
  std::vector<FloodedSegment> items;
  std::vector<std::array<Lattice3, 2>> ends;
  std::vector<std::array<Lattice3, 3>> frames;
  std::vector<std::vector<int>> forwarded;  // per slot: the ghost cells sent to, sorted
  std::map<std::pair<int, std::int64_t>, std::size_t> slot_of;

  // The slot of a record's segment, made at its first record (the station walk's frame).
  std::size_t Slot(const double *r)
  {
    const std::pair<int, std::int64_t> key = {static_cast<int>(r[0]),
                                              static_cast<std::int64_t>(r[1])};
    const auto [it, made] = slot_of.try_emplace(key, items.size());
    if (made)
    {
      FloodedSegment item;
      item.owner = key.first;
      item.id = key.second;
      item.p0 = {r[4], r[5], r[6]};
      item.p1 = {r[7], r[8], r[9]};
      item.m = {r[10], r[11], r[12]};
      const Point3 d = {item.p1[0] - item.p0[0], item.p1[1] - item.p0[1],
                        item.p1[2] - item.p0[2]};
      const Point3 e = {item.m[1] * d[2] - item.m[2] * d[1],
                        item.m[2] * d[0] - item.m[0] * d[2],
                        item.m[0] * d[1] - item.m[1] * d[0]};
      const double ld = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]),
                   le = std::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
      ends.push_back({walk.lattice.Quantise(item.p0), walk.lattice.Quantise(item.p1)});
      frames.push_back({QuantiseDirection(item.m),
                        QuantiseDirection({d[0] / ld, d[1] / ld, d[2] / ld}),
                        QuantiseDirection({e[0] / le, e[1] / le, e[2] / le})});
      forwarded.emplace_back();
      items.push_back(std::move(item));
    }
    return it->second;
  }

  // The flood of one segment from a local cell (the station walk's): every cell reached
  // through face neighbours whose box expanded by delta_out meets the segment is clipped
  // once; a ghost neighbour gets the segment in the next round, once.
  void Walk(std::size_t slot, int start, std::vector<std::vector<double>> &to)
  {
    auto &item = items[slot];
    std::vector<int> stack = {start};
    while (!stack.empty())
    {
      const int c = stack.back();
      stack.pop_back();
      const auto at = std::lower_bound(item.visited.begin(), item.visited.end(), c);
      if (at != item.visited.end() && *at == c)
      {
        continue;
      }
      item.visited.insert(at, c);
      const auto piece =
          ClipSegment(walk.Cell(c), ends[slot][0], ends[slot][1], frames[slot]);
      if (piece.held)
      {
        item.pieces.emplace_back(c, piece);
      }
      for (int i = walk.offsets[c]; i < walk.offsets[c + 1]; i++)
      {
        const auto &n = walk.neighbours[i];
        if (!FloodMeetsBox(
                item.p0, item.p1, n.ghost ? walk.ghost_low[n.index] : walk.low[n.index],
                n.ghost ? walk.ghost_high[n.index] : walk.high[n.index], delta_out))
        {
          continue;
        }
        if (!n.ghost)
        {
          stack.push_back(n.index);
          continue;
        }
        auto &sent = forwarded[slot];
        const auto f = std::lower_bound(sent.begin(), sent.end(), n.index);
        if (f != sent.end() && *f == n.index)
        {
          continue;
        }
        sent.insert(f, n.index);
        auto &r = to[walk.ghost_rank[n.index]];
        r.insert(r.end(), {double(item.owner), double(item.id), -1.0,
                           double(walk.ghost_slot[n.index])});
        r.insert(r.end(), item.p0.begin(), item.p0.end());
        r.insert(r.end(), item.p1.begin(), item.p1.end());
        r.insert(r.end(), item.m.begin(), item.m.end());
      }
    }
  }
};

}  // namespace

std::vector<FloodSeed> LocateFloodSeeds(mfem::ParMesh &mesh, std::span<const double> points,
                                        std::span<const std::size_t> segment_of)
{
  MPI_Comm comm = mesh.GetComm();
  const int size = Mpi::Size(comm);
  StopOnAnyRank(comm, (points.size() == 3 * segment_of.size())
                          ? std::string()
                          : "LocateFloodSeeds: three coordinates a seed point are needed");
  double count = static_cast<double>(segment_of.size());
  Mpi::GlobalSum(1, &count, comm);
  std::vector<FloodSeed> seeds;
  if (count == 0.0)
  {
    return seeds;
  }
  const std::size_t n = segment_of.size();
  mfem::Vector xyz(static_cast<int>(3 * n));
  for (std::size_t i = 0; i < n; i++)
  {
    for (int d = 0; d < 3; d++)
    {
      xyz(static_cast<int>(d * n + i)) = points[3 * i + d];
    }
  }
  // the candidates by cell, the cell's length taken from the mesh
  DistributedPointLocator locator(mesh, 3, 0, kLocatorReceiveBarBytes, 0.0);
  const auto found = locator.Locate(xyz, nullptr, false);
  for (std::size_t i = 0; i < n; i++)
  {
    if (found.owners[i] < size && found.elements[i] >= 0)
    {
      seeds.push_back({segment_of[i], found.owners[i], found.elements[i]});
    }
  }
  return seeds;
}

std::vector<FloodedSegment> FloodSegments(WalkMesh &walk,
                                          std::span<const FloodSegment> segments,
                                          std::span<const FloodSeed> seeds,
                                          double delta_out)
{
  MPI_Comm comm = walk.mesh.GetComm();
  const int size = Mpi::Size(comm), rank = Mpi::Rank(comm);
  std::string error;
  std::vector<std::vector<double>> to(size);
  for (const auto &s : seeds)
  {
    if (s.segment >= segments.size() || s.rank < 0 || s.rank >= size || s.element < 0)
    {
      error = "FloodSegments: a seed names segment " + std::to_string(s.segment) + " of " +
              std::to_string(segments.size()) + ", rank " + std::to_string(s.rank) +
              ", element " + std::to_string(s.element);
      break;
    }
    const auto &g = segments[s.segment];
    auto &r = to[s.rank];
    r.insert(r.end(), {double(rank), double(s.segment), double(s.element), -1.0});
    r.insert(r.end(), g.p0.begin(), g.p0.end());
    r.insert(r.end(), g.p1.begin(), g.p1.end());
    r.insert(r.end(), g.m.begin(), g.m.end());
  }
  StopOnAnyRank(comm, error);
  // The rounds (the station walk's): the records each rank received start or continue
  // their segments (a ghost slot read as the sender's face-neighbour position), until no
  // rank sends one; a start cell out of range is told on every rank at the next round.
  Flood flood(walk, delta_out);
  const int cells = walk.mesh.GetNE();
  while (true)
  {
    double counts[2] = {0.0, error.empty() ? 0.0 : 1.0};
    for (const auto &r : to)
    {
      counts[0] += static_cast<double>(r.size());
    }
    Mpi::GlobalSum(2, counts, comm);
    if (counts[1] > 0.0)
    {
      StopOnAnyRank(comm, error);
    }
    if (counts[0] == 0.0)
    {
      break;
    }
    const auto from = Exchange(std::move(to), comm);
    to.assign(size, {});
    for (int r = 0; r < size; r++)
    {
      for (std::size_t k = 0; k + kFloodRecord <= from[r].size(); k += kFloodRecord)
      {
        const double *rec = from[r].data() + k;
        const int start = (rec[2] >= 0.0) ? static_cast<int>(rec[2])
                                          : walk.LocalCellOf(r, static_cast<int>(rec[3]));
        if (start < 0 || start >= cells)
        {
          error = "FloodSegments: a record starts in cell " + std::to_string(start) +
                  " of " + std::to_string(cells);
          continue;
        }
        flood.Walk(flood.Slot(rec), start, to);
      }
    }
  }
  std::vector<FloodedSegment> out;
  out.reserve(flood.items.size());
  for (const auto &[key, slot] : flood.slot_of)
  {
    out.push_back(std::move(flood.items[slot]));
  }
  return out;
}

}  // namespace palace::identv2
