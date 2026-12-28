// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2wallscensus.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <fmt/format.h>
#include <mfem.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "models/identificationv2stations.hpp"
#include "models/surfaceresponselocator.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "models/surfaceresponseresolution.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// Values as (value, count), ascending.
std::vector<std::pair<double, std::int64_t>> CountedValues(std::vector<double> values)
{
  std::sort(values.begin(), values.end());
  std::vector<std::pair<double, std::int64_t>> out;
  for (const double v : values)
  {
    if (out.empty() || out.back().first != v)
    {
      out.emplace_back(v, 0);
    }
    out.back().second++;
  }
  return out;
}

// A run's h when knots were read from their walked leaves: the lower median (the value at
// sorted place (N - 1) / 2, ResolutionLowerMedian's) of those values and of its located
// points' (patches `first` to `end`, one a point); NaN where it has none.
double WalkedLowerMedian(std::vector<std::pair<double, std::int64_t>> values,
                         const std::vector<ResolutionPatchReading> &located,
                         std::size_t first, std::size_t end)
{
  for (std::size_t p = first; p < end; p++)
  {
    if (located.at(p).located > 0)
    {
      values.emplace_back(located[p].h, 1);
    }
  }
  std::sort(values.begin(), values.end());
  std::int64_t total = 0, seen = 0;
  for (const auto &v : values)
  {
    total += v.second;
  }
  for (const auto &[h, count] : values)
  {
    seen += count;
    if (seen > (total - 1) / 2)
    {
      return h;
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

// The signed distances of p0 and p1 from the plane of the face opposite vertex i of the
// tetrahedron of vertices `v`, positive on that vertex's side; false for a flat leaf.
bool FaceDistances(const mfem::Mesh &mesh, const int *v, int i,
                   const std::array<double, 3> &p0, const std::array<double, 3> &p1,
                   double &s0, double &s1)
{
  const double *a = mesh.GetVertex(v[(i + 1) % 4]), *b = mesh.GetVertex(v[(i + 2) % 4]),
               *c = mesh.GetVertex(v[(i + 3) % 4]), *o = mesh.GetVertex(v[i]);
  const std::array<double, 3> n = {
      (b[1] - a[1]) * (c[2] - a[2]) - (b[2] - a[2]) * (c[1] - a[1]),
      (b[2] - a[2]) * (c[0] - a[0]) - (b[0] - a[0]) * (c[2] - a[2]),
      (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])};
  double length = 0.0, toward = 0.0;
  s0 = s1 = 0.0;
  for (int d = 0; d < 3; d++)
  {
    length += n[d] * n[d];
    toward += n[d] * (o[d] - a[d]);
    s0 += n[d] * (p0[d] - a[d]);
    s1 += n[d] * (p1[d] - a[d]);
  }
  length = std::sqrt(length) * ((toward > 0.0) ? 1.0 : -1.0);
  s0 /= length, s1 /= length;
  return toward != 0.0 && std::isfinite(s0) && std::isfinite(s1);
}

// Whether leaf `e`'s corners by GetVertex, which the locator reads, are its nodes' corners,
// bit for bit: not so across the seam of a periodic mesh, whose nodes are discontinuous.
bool CornersAreNodes(const mfem::Mesh &mesh, int e)
{
  const mfem::GridFunction &nodes = *mesh.GetNodes();
  const mfem::FiniteElement &element = *nodes.FESpace()->GetFE(e);
  const mfem::IntegrationRule &at = element.GetNodes(),
                              &corners =
                                  *mfem::Geometries.GetVertices(element.GetGeomType());
  mfem::Array<int> vdofs;
  nodes.FESpace()->GetElementVDofs(e, vdofs);
  mfem::Vector values;
  nodes.GetSubVector(vdofs, values);  // local order: every node's x, then y, then z
  const int n = at.GetNPoints(), *v = mesh.GetElement(e)->GetVertices();
  bool equal = true;
  for (int k = 0; k < corners.GetNPoints() && equal; k++)
  {
    const mfem::IntegrationPoint &c = corners.IntPoint(k);
    int j = 0;  // the node at corner k
    while (j < n &&
           (at.IntPoint(j).x != c.x || at.IntPoint(j).y != c.y || at.IntPoint(j).z != c.z))
    {
      j++;
    }
    for (int d = 0; d < mesh.SpaceDimension() && equal; d++)
    {
      equal = (j < n && values(j + d * n) == mesh.GetVertex(v[k])[d]);
    }
  }
  return equal;
}

// One knot's value from its sub-segment's walked pieces: the edge of the piece whose safe
// part holds the knot's parameter t, when its own point x lies within `departure` of the
// item's line p0 + t (p1 - p0); NaN elsewhere.
double WalkedKnotEdge(const std::array<double, 3> &x, const std::array<double, 3> &p0,
                      const std::array<double, 3> &p1, double t, double departure,
                      const std::vector<std::vector<double>> &pieces)
{
  double off = 0.0;
  for (int d = 0; d < 3; d++)
  {
    const double e = x[d] - (p0[d] + t * (p1[d] - p0[d]));
    off += e * e;
  }
  for (const auto &p : pieces)
  {
    if (p.size() < kWalkedKnotPieceValues)
    {
      continue;  // a short record reads as none
    }
    const std::size_t k = p.size() - kWalkedKnotPieceValues;  // its report's place
    if (std::sqrt(off) <= departure && p[k + 1] <= t && t <= p[k + 2])
    {
      return p[k];
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace

WallsCensus::WallsCensus(mfem::ParMesh &mesh, double R_um, double length_scale)
  : mesh(mesh), R_mesh(R_um * length_scale), length_scale(length_scale),
    pieces(mesh.GetComm())
{
  if (!(R_mesh > 0.0) || !std::isfinite(R_mesh))
  {
    throw std::invalid_argument("WallsCensus: a matching radius and a length scale > 0");
  }
}

ChunkConsumer WallsCensus::Placements()
{
  return [this](const WalkedChunk &chunk)
  {
    const auto &w = chunk.located;
    for (std::size_t p = 0; !chunk.last && p + 1 < w.offsets.size(); p++)
    {
      keys.emplace_back(0, chunk.placements.at(p).owner);  // its OwnerList row
      first_patch.push_back(points.size());
      walked.emplace_back();
      auto &x = points.emplace_back();
      for (std::size_t v = w.offsets[p]; v < w.offsets[p + 1]; v++)
      {
        x.push_back({w.points[3 * v], w.points[3 * v + 1], w.points[3 * v + 2]});
      }
    }
  };
}

SectionConsumer WallsCensus::Knots()
{
  return [this](const SectionPass &pass)
  {
    for (StretchApplication &app : pass.applications)
    {
      if (!app.fallback.empty())
      {
        continue;  // not applied: its records are not read
      }
      const SectionStretch &s = pass.stretches.at(app.stretch);
      const auto &xy = pass.held.builds.at(s.build).stored.X;
      const int s_z = SectionStationSz(s.substrate_side);
      keys.emplace_back(1, s.owner);  // the run's index (PlanServing's unit of a section)
      first_patch.push_back(points.size());
      std::vector<std::array<double, 3>> x;  // the knots it locates
      std::vector<double> edges;             // the knots read from their walked leaves
      const auto &stations = pass.stations.at(app.stretch).stations;
      for (std::size_t j = 0; j < stations.size(); j++)
      {
        const StationFrame frame = FrameOfStation(stations[j], s.metal_side, s_z);
        const auto *read =
            (j < app.knot_edges.size() && app.knot_edges[j].size() == xy.size() / 2)
                ? &app.knot_edges[j]
                : nullptr;
        for (std::size_t k = 0; 2 * k + 1 < xy.size(); k++)
        {
          if (read != nullptr && std::isfinite((*read)[k]))
          {
            edges.push_back((*read)[k]);
            continue;
          }
          x.push_back(PlacedKnot(frame, &xy[2 * k], length_scale));
        }
      }
      std::vector<std::vector<double>>().swap(app.knot_edges);  // read once
      walked.push_back(CountedValues(edges));
      if (walked.back().empty())
      {
        points.push_back(std::move(x));  // one patch, as without the walk's values
        continue;
      }
      for (const auto &point : x)
      {
        points.push_back({point});  // one patch a point: its own value is read
      }
    }
  };
}

ChunkConsumer WallsCensus::Placements(ChunkConsumer next)
{
  return [census = Placements(), next = std::move(next)](const WalkedChunk &chunk)
  {
    census(chunk);
    if (next)
    {
      next(chunk);
    }
  };
}

SectionConsumer WallsCensus::Sections()
{
  return Sections(SectionConsumer{});
}

SectionConsumer WallsCensus::Sections(SectionConsumer next)
{
  return [this, census = Knots(), next = std::move(next)](const SectionPass &pass)
  {
    census(pass);
    if (next)
    {
      next(pass);
    }
    pieces.Record(pass);  // after `next`: a pass's finish may clear a part's sums
  };
}

std::vector<double> WallsCensus::Readings(const std::vector<ServedRecord> &records) const
{
  const auto started = std::chrono::steady_clock::now();
  // Pieces; wall vertices located; knots located; knots read from their walked leaves.
  std::array<long long, 4> count = {static_cast<long long>(keys.size()), 0, 0, 0};
  for (std::size_t k = 0; k < keys.size(); k++)
  {
    const std::size_t end = (k + 1 < keys.size()) ? first_patch.at(k + 1) : points.size();
    for (std::size_t p = first_patch.at(k); p < end; p++)
    {
      count[(keys[k].first == 0) ? 1 : 2] += static_cast<long long>(points[p].size());
    }
    for (const auto &v : walked.at(k))
    {
      count[3] += static_cast<long long>(v.second);
    }
  }
  Mpi::GlobalSum(4, count.data(), mesh.GetComm());
  const auto located = LocateResolutionPatchKnots(mesh, 3, points);
  std::vector<double> mine;  // kind, key, h / R a piece
  for (std::size_t k = 0; k < keys.size(); k++)
  {
    const std::size_t p = first_patch.at(k),
                      end = (k + 1 < keys.size()) ? first_patch.at(k + 1) : points.size();
    const double h =
        !walked.at(k).empty() ? WalkedLowerMedian(walked[k], located, p, end) / R_mesh
        : (p < end && located.at(p).located > 0) ? located[p].h / R_mesh
                                                 : std::numeric_limits<double>::quiet_NaN();
    mine.insert(mine.end(), {double(keys[k].first), double(keys[k].second), h});
  }
  const auto all = Mpi::GatherLarge(mine, 0, mesh.GetComm());
  std::map<std::pair<int, std::int64_t>, double> by_key;
  std::string error;
  for (std::size_t k = 0; k + 2 < all.size(); k += 3)
  {
    const std::pair<int, std::int64_t> key = {int(all[k]), std::int64_t(all[k + 1])};
    if (!by_key.emplace(key, all[k + 2]).second && error.empty())
    {
      error =
          fmt::format("the walls census: piece {} {} read twice", key.first, key.second);
    }
  }
  StopOnAnyRank(mesh.GetComm(), error);
  PrintServingStage(mesh.GetComm(),
                    fmt::format("the walls census ({} pieces, {} points located once)",
                                count[0], count[1] + count[2] + count[3]),
                    started);
  Mpi::Print(mesh.GetComm(),
             "Identification v2 resolution, the walls census: {} knots read from their "
             "walked leaves; located: {} knots and {} wall vertices\n",
             count[3], count[2], count[1]);
  std::vector<double> out;
  for (const ServedRecord &r : records)
  {
    const auto it =
        by_key.find((r.run >= 0) ? std::pair<int, std::int64_t>{1, r.run}
                                 : std::pair<int, std::int64_t>{0, r.record.row});
    out.push_back((it != by_key.end()) ? it->second
                                       : std::numeric_limits<double>::quiet_NaN());
  }
  return out;
}

std::array<double, kServedTypes> WallsM90(const std::vector<ServedRecord> &records,
                                          std::span<const double> readings,
                                          std::int32_t field)
{
  if (readings.size() != records.size())
  {
    throw std::invalid_argument("WallsM90: one h / R a record");
  }
  std::array<double, kServedTypes> out;
  out.fill(std::numeric_limits<double>::quiet_NaN());
  for (std::size_t t = 0; t < kServedTypes; t++)
  {
    std::vector<std::pair<double, double>> pieces;  // h / R, weight
    bool unread = false;
    for (std::size_t k = 0; k < records.size(); k++)
    {
      const double w = records[k].record.served[t];
      if (records[k].record.field.field != field || !(w > 0.0))
      {
        continue;
      }
      unread = unread || !std::isfinite(readings[k]);
      pieces.emplace_back(readings[k], w);
    }
    if (unread || pieces.empty())
    {
      continue;  // WALLS-NOT-READ
    }
    std::sort(pieces.begin(), pieces.end());
    double whole = 0.0, sum = 0.0;
    for (const auto &piece : pieces)
    {
      whole += piece.second;
    }
    for (const auto &[h, w] : pieces)
    {
      sum += w;
      if (sum >= kWallsQuantile * whole)
      {
        out[t] = h;
        break;
      }
    }
  }
  return out;
}

double RowWallsM90(int interface, std::span<const owners::TargetEntry> entries,
                   const std::array<double, kServedTypes> &m90)
{
  for (const owners::TargetEntry &e : entries)
  {
    if (e.index == interface)
    {
      return m90.at(ServedTypeOf(e.type));
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

void SetRowResolutionRecords(std::span<SurfaceParticipationRow> rows,
                             const std::string &route_digest,
                             const std::shared_ptr<const ServedSetRecord> &served_set,
                             const std::array<double, kServedTypes> &m90,
                             std::span<const owners::TargetEntry> entries,
                             const std::map<int, double> &ports)
{
  for (SurfaceParticipationRow &row : rows)
  {
    row.route_digest = route_digest;
    row.served_digest = served_set ? served_set->digest : std::string();
    row.served_set = served_set;
    row.m90 = RowWallsM90(row.interface, entries, m90);  // the walls' h / R
    row.mode_ports = ports;
  }
}

double WalkedKnotUnit(mfem::ParMesh &mesh)
{
  // The locator's barycentric test reads each leaf's corners by GetVertex; it holds on a
  // straight tetrahedral mesh whose leaves tile by those corners: a mesh without nodes, or
  // one whose order-1 nodes are at those corners (not a periodic mesh).
  const bool nodes = mesh.GetNodes() != nullptr;
  int tetrahedral =
      (!nodes || mesh.GetNodes()->FESpace()->GetMaxElementOrder() == 1) ? 1 : 0;
  double longest = 0.0;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    if (tetrahedral == 1 &&
        (mesh.GetElement(e)->GetGeometryType() != mfem::Geometry::TETRAHEDRON ||
         (nodes && !CornersAreNodes(mesh, e))))
    {
      tetrahedral = 0;
    }
    longest = std::max(longest, ResolutionElementLongestEdge(mesh, e));
  }
  Mpi::GlobalMin(1, &tetrahedral, mesh.GetComm());
  Mpi::GlobalMax(1, &longest, mesh.GetComm());
  return (tetrahedral == 1)
             ? ElementPointLocator::kLinearSimplexReferenceTolerance * longest
             : std::numeric_limits<double>::quiet_NaN();
}

std::array<double, kWalkedKnotPieceValues> WalkedKnotPiece(mfem::ParMesh &mesh, int cell,
                                                           const std::array<double, 3> &p0,
                                                           const std::array<double, 3> &p1,
                                                           double unit)
{
  constexpr double kInf = std::numeric_limits<double>::infinity();
  std::array<double, kWalkedKnotPieceValues> out = {
      ResolutionElementLongestEdge(mesh, cell), kInf, -kInf};  // an empty safe part
  const mfem::Element &element = *mesh.GetElement(cell);
  if (!std::isfinite(unit) || element.GetGeometryType() != mfem::Geometry::TETRAHEDRON)
  {
    return out;
  }
  const double band = kWalkedKnotBandUnits * unit;
  const int *v = element.GetVertices();
  double ta = -kInf, tb = kInf;
  for (int i = 0; i < 4;
       i++)  // the face opposite vertex i: s(t) = s0 + t (s1 - s0) >= band
  {
    double s0 = 0.0, s1 = 0.0;
    if (!FaceDistances(mesh, v, i, p0, p1, s0, s1))
    {
      return out;  // a flat leaf
    }
    const double slope = s1 - s0;
    if (slope > 0.0)
    {
      ta = std::max(ta, (band - s0) / slope);
    }
    else if (slope < 0.0)
    {
      tb = std::min(tb, (band - s0) / slope);
    }
    else if (!(s0 >= band))
    {
      return out;
    }
  }
  if (ta <= tb)
  {
    out[1] = ta, out[2] = tb;
  }
  return out;
}

std::vector<double> WalkedKnotEdges(
    std::span<const double> xy, std::span<const WallSubSegment> subs,
    const StationFrame &frame, double length_scale, double unit,
    const std::function<const std::vector<std::vector<double>> &(std::size_t)> &pieces_of)
{
  const std::size_t n = xy.size() / 2;
  std::vector<double> out(n, std::numeric_limits<double>::quiet_NaN());
  for (std::size_t u = 0; u < subs.size() && std::isfinite(unit); u++)
  {
    const WallSubSegment &sub = subs[u];  // the item's ends as the walk places them
    const auto p0 = PlacedKnot(frame, &xy[2 * sub.first], length_scale),
               p1 = PlacedKnot(frame, &xy[2 * ((sub.first + sub.segments) % n)],
                               length_scale);
    const auto &pieces = pieces_of(u);
    for (std::size_t l = 0; l < sub.segments && l < sub.t.size(); l++)
    {
      const std::size_t i = (sub.first + l) % n;
      out[i] = WalkedKnotEdge(PlacedKnot(frame, &xy[2 * i], length_scale), p0, p1, sub.t[l],
                              kWalkedKnotDepartureUnits * unit, pieces);
    }
  }
  return out;
}

}  // namespace palace::identv2
