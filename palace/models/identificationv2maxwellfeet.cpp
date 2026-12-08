// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwellfeet.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "models/identificationv2items.hpp"
#include "models/identificationv2maxwelllines.hpp"
#include "models/identificationv2segmentflood.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

SheetPlanes EntrySheetPlanes(const StoredEntry &entry, std::span<const std::uint8_t> sheet,
                             double z0)
{
  SheetPlanes out;
  double lo = std::numeric_limits<double>::infinity(), hi = -lo;
  for (std::size_t v = 0; v < sheet.size() && 3 * v + 2 < entry.X.size(); v++)
  {
    const double z = entry.X[3 * v + 2];
    if (sheet[v] == kWallVertexSheet && std::abs(z - z0) > kSheetPlaneTolerance)
    {
      lo = std::min(lo, z);
      hi = std::max(hi, z);
    }
  }
  if (lo <= hi && hi - lo > kSheetPlaneTolerance)
  {
    out.refusal = "SHEET-PLANES: SHEET vertices off z0 lie in z [" + std::to_string(lo) +
                  ", " + std::to_string(hi) + "] um: three sheet planes or more";
    return out;
  }
  out.z = {z0};
  if (lo <= hi)
  {
    out.z.push_back(0.5 * (lo + hi));
  }
  return out;
}

MetalFaces DeviceMetalFaces(mfem::ParMesh &mesh, std::span<const int> metal_attributes)
{
  const int ne = mesh.GetNE();
  std::vector<std::pair<int, std::array<Point3, 3>>> found;
  std::string error;
  mfem::Array<int> vertices;
  for (int be = 0; be < mesh.GetNBE() && error.empty(); be++)
  {
    if (!std::binary_search(metal_attributes.begin(), metal_attributes.end(),
                            mesh.GetBdrAttribute(be)))
    {
      continue;
    }
    const int f = mesh.GetBdrElementFaceIndex(be);
    mesh.GetFaceVertices(f, vertices);
    if (vertices.Size() != 3)
    {
      error = "DeviceMetalFaces: a metal face has " + std::to_string(vertices.Size()) +
              " vertices (a triangle is needed)";
      continue;
    }
    const std::array<Point3, 3> t = {WalkVertex(mesh, vertices[0]),
                                     WalkVertex(mesh, vertices[1]),
                                     WalkVertex(mesh, vertices[2])};
    int e1 = -1, e2 = -1;
    mesh.GetFaceElements(f, &e1, &e2);
    if (e1 >= 0 && e1 < ne)
    {
      found.emplace_back(e1, t);
    }
    if (e2 >= 0 && e2 < ne && e2 != e1)
    {
      found.emplace_back(e2, t);
    }
  }
  StopOnAnyRank(mesh.GetComm(), error);
  std::stable_sort(found.begin(), found.end(),
                   [](const auto &a, const auto &b) { return a.first < b.first; });
  MetalFaces out;
  out.offsets.assign(static_cast<std::size_t>(ne) + 1, 0);
  for (const auto &[e, t] : found)
  {
    out.offsets[static_cast<std::size_t>(e) + 1]++;
    out.faces.push_back(t);
  }
  for (std::size_t e = 0; e < static_cast<std::size_t>(ne); e++)
  {
    out.offsets[e + 1] += out.offsets[e];
  }
  return out;
}

std::vector<MaxwellFootRead>
ReadMaxwellFeet(WalkMesh &walk, const std::vector<Placement> &placements,
                const LocatedWalls &located, const HeldEntries &held,
                std::span<const MaxwellWall *const> walls,
                std::span<const MaxwellFieldParts> fields, const MaxwellFeet &feet)
{
  MPI_Comm comm = walk.mesh.GetComm();
  const int size = Mpi::Size(comm), rank = Mpi::Rank(comm);
  const std::size_t nf = fields.size(), width = 4 + 2 * nf;
  std::vector<MaxwellFootRead> out(placements.size());
  // THE OWNER'S SEGMENTS: per segment within the thickness its (placement, segment), its
  // placed ends and m, and whether its contact was located in a cell (its seed).
  std::vector<std::pair<std::size_t, std::size_t>> asked;
  std::vector<char> seeded;
  std::vector<FloodSegment> segments;
  std::vector<FloodSeed> seeds;
  std::string error;
  try
  {
    if (walls.size() != placements.size())
    {
      throw std::logic_error("the feet need one wall a placement");
    }
    for (std::size_t p = 0; p < placements.size(); p++)
    {
      const MaxwellWall *wall = walls[p];
      if (!wall || !wall->accepted)
      {
        continue;
      }
      const std::size_t ns = wall->segment_vertex.size();
      auto &r = out[p];
      r.off.assign(ns, 0);
      r.s[0].assign(nf * ns, 0.0);
      r.s[1].assign(nf * ns, 0.0);
      if (ns == 0)
      {
        continue;
      }
      const StoredBuild &build = held.builds.at(placements[p].build);
      const auto frame = ComposePlacedFrame(placements[p], placements[p].reading, build);
      if (!frame)
      {
        throw std::logic_error("a placement with R2.3 feet composes no frame");
      }
      const double x_axis[3] = {1.0, 0.0, 0.0};
      const auto m = PlacedNormal(*frame, x_axis);
      for (std::size_t j = 0; j < ns; j++)
      {
        const auto v = static_cast<std::size_t>(wall->segment_vertex[j]);
        const double *foot = &wall->segment_foot[3 * j];
        if (std::abs(build.stored.X.at(3 * v + 2) - foot[2]) >
            feet.metal_thickness + kSheetPlaneTolerance)
        {
          r.off[j] = 1;
          r.beyond_thickness++;
          continue;
        }
        const std::size_t at = located.offsets.at(p) + v;
        const auto f = PlacedPoint(*frame, foot);
        const double ls = feet.length_scale;
        FloodSegment g;
        g.p0 = {located.points.at(3 * at), located.points.at(3 * at + 1),
                located.points.at(3 * at + 2)};
        g.p1 = {f[0] * ls, f[1] * ls, f[2] * ls};
        g.m = {m[0], m[1], m[2]};
        seeded.push_back(located.element.at(at) >= 0);
        if (seeded.back())
        {
          seeds.push_back({segments.size(), located.rank.at(at), located.element.at(at)});
        }
        asked.emplace_back(p, j);
        segments.push_back(g);
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("IDENTIFICATION v2 STOP in the Maxwell feet: ") + e.what();
    asked.clear(), seeded.clear(), segments.clear(), seeds.clear();
  }
  StopOnAnyRank(comm, error);
  const auto flooded = FloodSegments(walk, segments, seeds, feet.delta_out);
  // THE CELL SIDE: per segment reached, THE GUARD (a metal face of a visited cell within
  // delta_out of the placed foot) and each held piece's integrals, one record each to the
  // owner: (segment, 0, on metal, 0, zeros) and (segment, 1, t0, t1, the values).
  std::vector<std::vector<double>> to(size);
  try
  {
    std::vector<LinePiece> pieces;
    std::vector<std::size_t> item_of;
    if (!flooded.empty() &&
        feet.metal.offsets.size() != static_cast<std::size_t>(walk.mesh.GetNE()) + 1)
    {
      throw std::logic_error("the metal faces are not this mesh's (DeviceMetalFaces)");
    }
    const double bar = feet.delta_out * feet.delta_out;
    for (std::size_t i = 0; i < flooded.size(); i++)
    {
      const auto &item = flooded[i];
      bool on_metal = false;
      for (const int c : item.visited)
      {
        for (std::size_t k = feet.metal.offsets[c]; k < feet.metal.offsets[c + 1]; k++)
        {
          on_metal = on_metal ||
                     SegmentTriangleDistance2(item.p1, item.p1, feet.metal.faces[k]) <= bar;
        }
      }
      auto &r = to.at(item.owner);
      r.insert(r.end(), {double(item.id), 0.0, on_metal ? 1.0 : 0.0, 0.0});
      r.insert(r.end(), 2 * nf, 0.0);
      for (const auto &[cell, piece] : item.pieces)
      {
        LinePiece lp;
        lp.owner = item.owner, lp.triangle = item.id, lp.holder = rank, lp.element = cell;
        lp.t0 = piece.t0, lp.t1 = piece.t1;
        pieces.push_back(lp);
        item_of.push_back(i);
      }
    }
    const auto segment_of = [&](std::size_t k)
    {
      LineSegment s;
      s.p0 = flooded[item_of[k]].p0;
      s.p1 = flooded[item_of[k]].p1;
      return s;
    };
    const auto values = IntegrateSegmentPieces(walk.mesh, pieces, fields, segment_of);
    for (std::size_t k = 0; k < pieces.size(); k++)
    {
      auto &r = to.at(pieces[k].owner);
      r.insert(r.end(), {double(pieces[k].triangle), 1.0, pieces[k].t0, pieces[k].t1});
      r.insert(r.end(), values.begin() + 2 * nf * k, values.begin() + 2 * nf * (k + 1));
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("IDENTIFICATION v2 STOP in the Maxwell feet: ") + e.what();
    to.assign(size, {});
  }
  StopOnAnyRank(comm, error);
  const auto from = Exchange(std::move(to), comm);
  // THE OWNER: per segment the guard (any rank's), its pieces sorted by (t0, t1, values)
  // (the order every partition gives), the tiling, the sums in that order.
  try
  {
    std::vector<char> on_metal(asked.size(), 0);
    std::vector<std::vector<std::vector<double>>> got(asked.size());
    for (const auto &r : from)
    {
      for (std::size_t k = 0; k + width <= r.size(); k += width)
      {
        const auto a = static_cast<std::size_t>(r[k]);
        if (a >= asked.size())
        {
          throw std::logic_error("a foot's record names no segment of its owner");
        }
        if (r[k + 1] == 0.0)
        {
          on_metal[a] = on_metal[a] || r[k + 2] > 0.0;
          continue;
        }
        got[a].emplace_back(r.begin() + k + 2, r.begin() + k + width);
      }
    }
    for (std::size_t a = 0; a < asked.size(); a++)
    {
      const auto [p, j] = asked[a];
      auto &f = out[p];
      const std::size_t ns = f.off.size();
      std::sort(got[a].begin(), got[a].end());
      std::vector<LinePiece> tiles;
      for (const auto &g : got[a])
      {
        LinePiece lp;
        lp.t0 = g[0], lp.t1 = g[1];
        tiles.push_back(lp);
      }
      if (!seeded[a])
      {
        f.untiled++;
      }
      else if (!on_metal[a])
      {
        f.off[j] = 1;
        f.off_metal++;
      }
      else if (!TileSegment(tiles).tiled)
      {
        f.untiled++;
      }
      else
      {
        for (std::size_t q = 0; q < nf; q++)
        {
          for (const auto &g : got[a])
          {
            f.s[0][q * ns + j] += g[2 + 2 * q];
            f.s[1][q * ns + j] += g[3 + 2 * q];
          }
        }
      }
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("IDENTIFICATION v2 STOP in the Maxwell feet: ") + e.what();
  }
  StopOnAnyRank(comm, error);
  return out;
}

}  // namespace palace::identv2
