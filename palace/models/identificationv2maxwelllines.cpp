// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2maxwelllines.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <vector>
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

bool PieceOrder(const LinePiece &a, const LinePiece &b)
{
  return std::tie(a.owner, a.triangle, a.segment, a.t0, a.t1, a.holder) <
         std::tie(b.owner, b.triangle, b.segment, b.t0, b.t1, b.holder);
}

}  // namespace

std::array<LineSegment, kLineSegments> LineSegmentsOf(const PlacedTriangle &triangle,
                                                      const Lattice &lattice, double tau)
{
  const auto &v = triangle.vertex;
  std::array<LineSegment, kLineSegments> s;
  for (int k = 0; k < 3; k++)
  {
    const Point3 &a = v[k], &b = v[(k + 1) % 3], &c = v[(k + 2) % 3];
    // Edge k's decision line: each end moved by 2 tau toward the centroid g, inside the
    // triangle (none on a degenerate triangle: the load refuses it).
    const auto Inward = [&](const Point3 &x)
    {
      Point3 u, y = x;
      for (int i = 0; i < 3; i++)
      {
        u[i] = (a[i] + b[i] + c[i]) / 3.0 - x[i];
      }
      const double lu = std::sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
      for (int i = 0; lu > 0.0 && i < 3; i++)
      {
        y[i] += (2.0 * tau / lu) * u[i];
      }
      return lattice.Quantise(y);
    };
    Point3 m;
    for (int i = 0; i < 3; i++)
    {
      m[i] = kRuleOrbitA * a[i] + (0.5 * (1.0 - kRuleOrbitA)) * (b[i] + c[i]);
    }
    s[k] = {a, b, Inward(a), Inward(b)};
    s[3 + k] = {a, m, lattice.Quantise(a), lattice.Quantise(m)};
  }
  return s;
}

std::vector<LinePiece> ClipVisitedLines(WalkMesh &walk, std::span<const WalkVisit> visits,
                                        double tau)
{
  const int rank = Mpi::Rank(walk.mesh.GetComm());
  std::vector<LinePiece> out;
  for (const auto &visit : visits)
  {
    PlacedTriangle t;
    t.vertex = visit.vertex;
    t.orientation = visit.orientation;
    const auto f = FrameOf(t);
    const std::array<Lattice3, 3> frame = {
        QuantiseDirection(f.normal), QuantiseDirection(f.e1), QuantiseDirection(f.e2)};
    const auto segments = LineSegmentsOf(t, walk.lattice, tau);
    for (int s = 0; s < kLineSegments; s++)
    {
      for (const int e : visit.elements)
      {
        const auto piece = ClipSegment(walk.Cell(e), segments[s].q0, segments[s].q1, frame);
        if (!piece.held)
        {
          continue;
        }
        // An edge's piece whole; a median's cut at its two stations.
        const std::array<double, 3> ends = {(s < 3) ? piece.t1 : kMedianStationB,
                                            kMedianStationCentroid, piece.t1};
        double low = piece.t0;
        for (int j = 0; j < ((s < 3) ? 1 : 3); j++)
        {
          const double high = std::min(ends[j], piece.t1);
          if (high > low)
          {
            out.push_back({visit.owner, visit.triangle, s,
                           (s < 3) ? 0 : MedianStretch(0.5 * (low + high)), rank, e, low,
                           high});
            low = high;
          }
        }
      }
    }
  }
  std::sort(out.begin(), out.end(), PieceOrder);
  return out;
}

int LineGaussCount(int order)
{
  if (order < 1)
  {
    throw std::invalid_argument("LineGaussCount: the field's order must be at least 1");
  }
  return order / 2 + 1;
}

std::vector<LinePoint> PieceGaussPoints(mfem::ParMesh &mesh, const LinePiece &piece,
                                        const LineSegment &segment,
                                        const GaussLegendreRule &rule)
{
  std::vector<LinePoint> points;
  const double h = 0.5 * (piece.t1 - piece.t0);
  for (std::size_t g = 0; g < rule.x.size(); g++)
  {
    const double t = piece.t0 + h * (1.0 + rule.x[g]);
    Point3 x;
    for (int i = 0; i < 3; i++)
    {
      x[i] = segment.p0[i] + t * (segment.p1[i] - segment.p0[i]);
    }
    points.push_back({ExtendedReference(mesh, piece.element, x), h * rule.w[g]});
  }
  return points;
}

std::vector<LinePiece> GatherLinePieces(std::span<const LinePiece> pieces, MPI_Comm comm)
{
  std::vector<double> none;
  return GatherLinePieces(pieces, {}, 0, comm, none);
}

std::vector<LinePiece> GatherLinePieces(std::span<const LinePiece> pieces,
                                        std::span<const double> values, int width,
                                        MPI_Comm comm, std::vector<double> &out_values)
{
  auto gathered = GatherLinePiecesInPlace(
      pieces, std::vector<double>(values.begin(), values.end()), width, comm);
  const std::size_t w = static_cast<std::size_t>(std::max(width, 0));
  out_values.clear();
  for (std::size_t k = 0; k < gathered.pieces.size(); k++)
  {
    out_values.insert(out_values.end(), gathered.Values(k), gathered.Values(k) + w);
  }
  return std::move(gathered.pieces);
}

GatheredLinePieces GatherLinePiecesInPlace(std::span<const LinePiece> pieces,
                                           std::vector<double> values, int width,
                                           MPI_Comm comm)
{
  constexpr std::int64_t kExact = std::int64_t(1) << 53;
  constexpr std::int64_t kMost = std::numeric_limits<int>::max();
  const int size = Mpi::Size(comm), rank = Mpi::Rank(comm);
  const std::size_t w = static_cast<std::size_t>(std::max(width, 0)), record = 7 + w;
  bool defect = width < 0 || values.size() != w * pieces.size();
  // Each destination's records in the pieces' order: counted, then written once.
  std::vector<std::int64_t> count(size, 0);
  for (std::size_t i = 0; i < pieces.size() && !defect; i++)
  {
    const auto &p = pieces[i];
    defect = p.triangle < 0 || p.triangle > kExact || p.owner < 0 || p.owner >= size;
    if (!defect)
    {
      count[p.owner]++;
    }
  }
  // A defect on one rank is told on every rank before the exchange.
  Mpi::GlobalOr(1, &defect, comm);
  if (defect)
  {
    throw std::logic_error("IDENTIFICATION v2 STOP in the Maxwell line pieces: a piece's "
                           "owner or triangle index is out of range, or its values do not "
                           "match the pieces");
  }
  bool beyond =
      static_cast<std::int64_t>(pieces.size()) > kMost / static_cast<std::int64_t>(record);
  Mpi::GlobalOr(1, &beyond, comm);
  if (beyond)
  {
    throw std::logic_error("IDENTIFICATION v2 STOP in the Maxwell line pieces: a rank's "
                           "records exceed one exchange's count");
  }
  std::vector<int> send(size), recv(size), sdispl(size + 1, 0), rdispl(size + 1, 0);
  for (int r = 0; r < size; r++)
  {
    send[r] = static_cast<int>(count[r] * static_cast<std::int64_t>(record));
    sdispl[r + 1] = sdispl[r] + send[r];
  }
  std::vector<double> packed(static_cast<std::size_t>(sdispl[size]));
  std::vector<int> cursor(sdispl.begin(), sdispl.begin() + size);
  for (std::size_t i = 0; i < pieces.size(); i++)
  {
    const auto &p = pieces[i];
    double *r = packed.data() + cursor[p.owner];
    r[0] = static_cast<double>(p.triangle), r[1] = static_cast<double>(p.segment);
    r[2] = static_cast<double>(p.stretch), r[3] = static_cast<double>(p.holder);
    r[4] = static_cast<double>(p.element), r[5] = p.t0, r[6] = p.t1;
    std::copy(values.begin() + w * i, values.begin() + w * (i + 1), r + 7);
    cursor[p.owner] += static_cast<int>(record);
  }
  std::vector<double>().swap(values);  // the values live in the records from here on
  Mpi::Alltoall(1, send.data(), recv.data(), comm);
  bool wide = false;  // what a rank receives is one count too
  for (int r = 0; r < size; r++)
  {
    wide = wide || recv[r] > std::numeric_limits<int>::max() - rdispl[r];
    rdispl[r + 1] = wide ? 0 : rdispl[r] + recv[r];
  }
  Mpi::GlobalOr(1, &wide, comm);
  if (wide)
  {
    throw std::logic_error("IDENTIFICATION v2 STOP in the Maxwell line pieces: a rank's "
                           "records exceed one exchange's count");
  }
  GatheredLinePieces out;
  out.width = width;
  out.records.resize(static_cast<std::size_t>(rdispl[size]));
  Mpi::Alltoallv(packed.data(), send.data(), sdispl.data(), out.records.data(), recv.data(),
                 rdispl.data(), comm);
  std::vector<double>().swap(packed);
  // The pieces in the order they came (source rank after source rank, each source's in
  // its own order), then the owner's order by an index sort: equal pieces keep the order
  // they came in.
  std::vector<LinePiece> got;
  std::vector<std::size_t> where;
  got.reserve(out.records.size() / record), where.reserve(out.records.size() / record);
  for (int s = 0; s < size; s++)
  {
    const auto last = static_cast<std::size_t>(rdispl[s + 1]);
    for (auto a = static_cast<std::size_t>(rdispl[s]); a + record <= last; a += record)
    {
      const double *r = out.records.data() + a;
      got.push_back({rank, static_cast<std::int64_t>(r[0]), static_cast<int>(r[1]),
                     static_cast<int>(r[2]), static_cast<int>(r[3]), static_cast<int>(r[4]),
                     r[5], r[6]});
      where.push_back(a + 7);
    }
  }
  std::vector<std::size_t> order(got.size());
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b)
                   { return PieceOrder(got[a], got[b]); });
  out.pieces.reserve(got.size()), out.at.reserve(got.size());
  for (const auto i : order)
  {
    out.pieces.push_back(got[i]);
    out.at.push_back(where[i]);
  }
  return out;
}

LineTiling TileSegment(std::span<const LinePiece> pieces)
{
  std::vector<std::pair<double, double>> sorted;
  for (const auto &p : pieces)
  {
    sorted.emplace_back(p.t0, p.t1);
  }
  std::sort(sorted.begin(), sorted.end());
  LineTiling tiling;
  double reached = 0.0;
  for (const auto &[t0, t1] : sorted)
  {
    if (t0 > reached + kLineTilingTolerance)
    {
      tiling.uncovered += t0 - reached;
    }
    else if (t0 < reached - kLineTilingTolerance)
    {
      tiling.doubled += std::min(reached, t1) - t0;
    }
    reached = std::max(reached, t1);
  }
  if (reached < 1.0 - kLineTilingTolerance)
  {
    tiling.uncovered += 1.0 - reached;
  }
  tiling.tiled = (tiling.uncovered == 0.0 && tiling.doubled == 0.0);
  return tiling;
}

std::vector<std::vector<EdgeReader>> EdgeReaders(const MaxwellWall &wall,
                                                 std::span<const std::uint8_t> sheet)
{
  const std::size_t edges = wall.edge_owner.size();
  if (wall.edges.size() != 2 * edges || wall.triangle_edges.size() % 3 != 0)
  {
    throw std::invalid_argument("EdgeReaders: the wall's edge tables disagree");
  }
  std::vector<std::vector<EdgeReader>> readers(edges);
  for (std::size_t j = 0; j < wall.triangle_edges.size(); j++)
  {
    const int i = wall.triangle_edges[j];
    if (i < 0 || static_cast<std::size_t>(i) >= edges)
    {
      throw std::invalid_argument("EdgeReaders: a triangle's edge is not of the wall");
    }
    readers[i].push_back({static_cast<int>(j / 3), static_cast<int>(j % 3), 1.0});
  }
  for (std::size_t i = 0; i < edges; i++)
  {
    // The holders in triangle order: the first is the edge owner (the lowest triangle).
    auto &r = readers[i];
    const auto a = static_cast<std::size_t>(wall.edges[2 * i]),
               b = static_cast<std::size_t>(wall.edges[2 * i + 1]);
    if (r.empty() || r.size() > 2 || r[0].triangle != wall.edge_owner[i] ||
        a >= sheet.size() || b >= sheet.size())
    {
      throw std::invalid_argument("EdgeReaders: an edge's holders or ends are not the "
                                  "wall's");
    }
    if (r.size() == 2 && sheet[a] == kWallVertexSheet && sheet[b] == kWallVertexSheet)
    {
      r[0].weight = r[1].weight = 0.5;
    }
    else
    {
      r.resize(1);
    }
  }
  return readers;
}

}  // namespace palace::identv2
