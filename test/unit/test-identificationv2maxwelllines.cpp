// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2maxwelllines.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

constexpr double kTau = 1.0e-5;

// The box [-L/2, L/2]^3 in n^3 cubes of six tetrahedra (its planes at multiples of L / n).
mfem::Mesh LinesBox(int n, double L)
{
  auto mesh = mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::TETRAHEDRON, L, L, L);
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    for (int d = 0; d < 3; d++)
    {
      mesh.GetVertex(v)[d] -= 0.5 * L;
    }
  }
  return mesh;
}

// The box cracked along the whole plane z = 0 (attribute 7 on both sides): every vertex at
// z = 0 twinned for the cells above; the box's own boundary faces follow their cell's side.
mfem::Mesh CrackedLinesBox(int n, double L)
{
  const auto box = LinesBox(n, L);
  std::vector<int> twin(box.GetNV(), -1);
  int nv = box.GetNV();
  for (int v = 0; v < box.GetNV(); v++)
  {
    twin[v] = (box.GetVertex(v)[2] == 0.0) ? nv++ : -1;
  }
  mfem::Mesh mesh(3, nv, box.GetNE(), box.GetNBE() + 4 * n * n);
  for (int v = 0; v < box.GetNV(); v++)
  {
    mesh.AddVertex(box.GetVertex(v));
  }
  for (int v = 0; v < box.GetNV(); v++)
  {
    if (twin[v] >= 0)
    {
      mesh.AddVertex(box.GetVertex(v));
    }
  }
  const auto Above = [&](const mfem::Element *element)
  {
    double z = 0.0;
    for (int k = 0; k < element->GetNVertices(); k++)
    {
      z += box.GetVertex(element->GetVertices()[k])[2];
    }
    return z > 0.0;
  };
  const auto Copy = [&](const mfem::Element *element, bool above)
  {
    auto *copy = element->Duplicate(&mesh);
    int *w = copy->GetVertices();
    for (int k = 0; above && k < copy->GetNVertices(); k++)
    {
      w[k] = (twin[w[k]] >= 0) ? twin[w[k]] : w[k];
    }
    return copy;
  };
  const auto &fv = mfem::Geometry::Constants<mfem::Geometry::TETRAHEDRON>::FaceVert;
  std::vector<std::array<int, 3>> sheet;
  for (int e = 0; e < box.GetNE(); e++)
  {
    auto *copy = Copy(box.GetElement(e), Above(box.GetElement(e)));
    mesh.AddElement(copy);
    const int *w = box.GetElement(e)->GetVertices();
    for (int k = 0; k < 4; k++)
    {
      if (twin[w[fv[k][0]]] >= 0 && twin[w[fv[k][1]]] >= 0 && twin[w[fv[k][2]]] >= 0)
      {
        const int *c = copy->GetVertices();
        sheet.push_back({c[fv[k][0]], c[fv[k][1]], c[fv[k][2]]});
      }
    }
  }
  for (int i = 0; i < box.GetNBE(); i++)
  {
    mesh.AddBdrElement(Copy(box.GetBdrElement(i), Above(box.GetBdrElement(i))));
  }
  for (const auto &f : sheet)
  {
    mesh.AddBdrTriangle(f[0], f[1], f[2], 7);
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, false);
  return mesh;
}

// A visit of the local cells on one side of z = 0 (side +1 above, -1 below; 0: every local
// cell, a superset of the walk's visits: every cell clips), owned by rank 0.
WalkVisit VisitOf(mfem::ParMesh &mesh, const std::array<Point3, 3> &vertex,
                  std::int64_t triangle, int side)
{
  WalkVisit visit;
  visit.triangle = triangle;
  visit.vertex = vertex;
  mfem::Vector c(3);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, c);
    if (side == 0 || side * c(2) > 0.0)
    {
      visit.elements.push_back(e);
    }
  }
  return visit;
}

// In the box of 4^3 cubes of 10 um: a triangle across cells; one with an edge along the
// cubes' edge line y = z = 0; one in the faces' plane x = 10; one with an edge in the
// domain's wall x = -20.
std::vector<std::array<Point3, 3>> LinesTriangles()
{
  return {{{{-13.1, -7.3, -4.9}, {11.7, 3.1, 8.3}, {-2.9, 14.3, -9.7}}},
          {{{-15.0, 0.0, 0.0}, {15.0, 0.0, 0.0}, {2.5, 7.5, 6.5}}},
          {{{10.0, -12.3, -8.1}, {10.0, 13.7, -3.3}, {10.0, -1.1, 14.9}}},
          {{{-20.0, -11.0, -9.0}, {-20.0, 12.0, 7.0}, {-8.0, 1.0, 2.0}}}};
}

using PieceKey = std::tuple<std::int64_t, int, int, double, double>;
std::vector<PieceKey> Keys(const std::vector<LinePiece> &pieces)
{
  std::vector<PieceKey> keys;
  for (const auto &p : pieces)
  {
    keys.emplace_back(p.triangle, p.segment, p.stretch, p.t0, p.t1);
  }
  return keys;
}

// The pieces of one triangle's segment.
std::vector<LinePiece> Of(const std::vector<LinePiece> &pieces, std::int64_t triangle,
                          int segment)
{
  std::vector<LinePiece> out;
  std::copy_if(pieces.begin(), pieces.end(), std::back_inserter(out),
               [&](const LinePiece &p)
               { return p.triangle == triangle && p.segment == segment; });
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell lines: the tiling of a segment (MX1b)",
          "[identificationv2][Serial]")
{
  const auto Tile = [](std::vector<std::pair<double, double>> ends)
  {
    std::vector<LinePiece> pieces;
    for (const auto &[t0, t1] : ends)
    {
      pieces.push_back({0, 0, 0, 0, 0, 0, t0, t1});
    }
    return TileSegment(pieces);
  };
  CHECK(Tile({{0.4, 1.0}, {0.0, 0.4}}).tiled);
  CHECK(Tile({{0.0, 0.4}, {0.4 + 1.0e-12, 1.0}}).tiled);  // a sliver closed
  const auto gap = Tile({{0.0, 0.4}, {0.5, 1.0}});
  CHECK(!gap.tiled);
  CHECK(std::abs(gap.uncovered - 0.1) < 1.0e-15);
  const auto twice = Tile({{0.0, 0.6}, {0.4, 1.0}});
  CHECK(!twice.tiled);
  CHECK(std::abs(twice.doubled - 0.2) < 1.0e-15);
  CHECK(Tile({{0.0, 0.7}}).uncovered == 1.0 - 0.7);
  CHECK(Tile({}).uncovered == 1.0);
}

TEST_CASE("IdentificationV2 Maxwell lines: an edge's readers (MX1b)",
          "[identificationv2][Serial]")
{
  // Triangles (0 1 2) and (0 3 1): edges (0 1) (0 2) (0 3) (1 2) (1 3); (0 1) is held by
  // both.
  MaxwellWall wall;
  wall.edges = {0, 1, 0, 2, 0, 3, 1, 2, 1, 3};
  wall.edge_owner = {0, 0, 1, 0, 1};
  wall.triangle_edges = {0, 3, 1, 2, 4, 0};
  std::vector<std::uint8_t> sheet = {kWallVertexSheet, kWallVertexSheet, kWallVertexFree,
                                     kWallVertexFree};
  const auto r = EdgeReaders(wall, sheet);
  REQUIRE(r.size() == 5);
  REQUIRE(r[0].size() == 2);
  CHECK((r[0][0].triangle == 0 && r[0][0].edge == 0 && r[0][0].weight == 0.5));
  CHECK((r[0][1].triangle == 1 && r[0][1].edge == 2 && r[0][1].weight == 0.5));
  for (std::size_t i = 1; i < r.size(); i++)
  {
    REQUIRE(r[i].size() == 1);
    CHECK((r[i][0].triangle == wall.edge_owner[i] && r[i][0].weight == 1.0));
  }
  sheet[1] = kWallVertexFarFace;  // one end off the sheet: the edge owner alone
  const auto off = EdgeReaders(wall, sheet);
  REQUIRE(off[0].size() == 1);
  CHECK((off[0][0].triangle == 0 && off[0][0].edge == 0 && off[0][0].weight == 1.0));
  wall.edge_owner[0] = 1;
  CHECK_THROWS_AS(EdgeReaders(wall, sheet), std::invalid_argument);
}

TEST_CASE(
    "IdentificationV2 Maxwell lines: the pieces tile every segment, the same at every "
    "rank count (MX1b)",
    "[identificationv2][Serial][Parallel]")
{
  // Every local cell clips (a superset of the walk's visits): the exactly-once rule holds
  // each point of a decision line in one cell; the pieces on their owner tile [0, 1], a
  // median's never straddle a station; the same pieces (t0, t1 bit for bit) from one rank.
  const auto triangles = LinesTriangles();
  const auto Pieces = [&](MPI_Comm comm)
  {
    auto serial = LinesBox(4, 40.0);
    mfem::ParMesh mesh(comm, serial);
    WalkMesh walk(mesh);
    std::vector<WalkVisit> visits;
    for (std::size_t i = 0; i < triangles.size(); i++)
    {
      visits.push_back(VisitOf(mesh, triangles[i], static_cast<std::int64_t>(i), 0));
    }
    const auto local = ClipVisitedLines(walk, visits, kTau);
    for (const auto &p : local)
    {
      CHECK((p.holder == Mpi::Rank(comm) && p.element >= 0 && p.element < mesh.GetNE()));
    }
    return GatherLinePieces(local, comm);
  };
  const auto all = Pieces(MPI_COMM_WORLD);
  const auto one = Pieces(MPI_COMM_SELF);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK(all.empty());
    return;
  }
  CHECK(Keys(all) == Keys(one));
  for (std::size_t i = 0; i < triangles.size(); i++)
  {
    for (int s = 0; s < kLineSegments; s++)
    {
      const auto pieces = Of(all, static_cast<std::int64_t>(i), s);
      const auto tiling = TileSegment(pieces);
      INFO("triangle " << i << " segment " << s);
      CHECK(tiling.tiled);
      CHECK(tiling.uncovered == 0.0);
      CHECK(tiling.doubled == 0.0);
      for (const auto &p : pieces)
      {
        CHECK(p.stretch == ((s < 3) ? 0 : MedianStretch(0.5 * (p.t0 + p.t1))));
        for (const double station : {kMedianStationB, kMedianStationCentroid})
        {
          CHECK(!(s >= 3 && p.t0 < station && station < p.t1));
        }
      }
      // A median has a piece in each of its three stretches.
      for (int j = 0; s >= 3 && j < 3; j++)
      {
        CHECK(std::any_of(pieces.begin(), pieces.end(),
                          [j](const LinePiece &p) { return p.stretch == j; }));
      }
    }
  }
}

TEST_CASE(
    "IdentificationV2 Maxwell lines: an edge on a crack is read on its triangle's side "
    "(MX1b)",
    "[identificationv2][Serial][Parallel]")
{
  // Two edges on the crack z = 0 (one across the sheet's faces, one along the cubes' edge
  // line y = z = 0), each held by a triangle above and one below, in both vertex orders:
  // walked on its own side only (the walk never crosses a crack), each edge's decision line
  // is held there and tiles; with every cell visited, its holders are on its side alone.
  auto serial = CrackedLinesBox(4, 40.0);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  WalkMesh walk(mesh);
  const Point3 a = {-13.3, -4.1, 0.0}, b = {12.9, 6.7, 0.0}, c = {-15.0, 0.0, 0.0},
               d = {15.0, 0.0, 0.0};
  std::vector<std::array<Point3, 3>> triangles;
  std::vector<int> sides;
  for (const int side : {1, -1})
  {
    const double z = 11.1 * side;
    triangles.push_back({a, b, Point3{1.7, -2.3, z}});
    triangles.push_back({b, a, Point3{1.7, -2.3, z}});
    triangles.push_back({c, d, Point3{2.5, 7.5, z}});
    triangles.push_back({d, c, Point3{2.5, 7.5, z}});
    sides.insert(sides.end(), 4, side);
  }
  for (const int visited : {1, 0})
  {
    std::vector<WalkVisit> visits;
    for (std::size_t i = 0; i < triangles.size(); i++)
    {
      visits.push_back(
          VisitOf(mesh, triangles[i], static_cast<std::int64_t>(i), visited * sides[i]));
    }
    const auto local = ClipVisitedLines(walk, visits, kTau);
    mfem::Vector centre(3);
    for (const auto &p : local)
    {
      mesh.GetElementCenter(p.element, centre);
      CHECK((p.segment != 0 || sides[p.triangle] * centre(2) > 0.0));
    }
    const auto pieces = GatherLinePieces(local, MPI_COMM_WORLD);
    for (std::size_t i = 0; Mpi::Root(MPI_COMM_WORLD) && i < triangles.size(); i++)
    {
      INFO("triangle " << i << " visited " << visited);
      CHECK(TileSegment(Of(pieces, static_cast<std::int64_t>(i), 0)).tiled);
    }
  }
}

TEST_CASE("IdentificationV2 Maxwell lines: the Gauss points integrate a field of the space "
          "exactly (MX1b)",
          "[identificationv2][Serial][Parallel]")
{
  // A Nedelec field of order p holding its highest part (x cross a homogeneous q of degree
  // p - 1: E.dl of degree p along a line): the pieces' n = floor(p / 2) + 1 points give
  // each segment's integral of E.dl (an edge read on the edge, its cells' maps extended) to
  // round-off, against the closed form's 6-point rule.
  const auto Field = [](int p, const double *x, double *v)
  {
    const double q[3] = {(p == 2) ? x[2] : x[1] * x[2], (p == 2) ? x[0] : x[2] * x[0],
                         (p == 2) ? x[1] : x[0] * x[1]};
    v[0] = 0.3 + 0.2 * x[1] - 0.1 * x[2] + (x[1] * q[2] - x[2] * q[1]);
    v[1] = -0.4 + 0.5 * x[0] + 0.3 * x[2] + (x[2] * q[0] - x[0] * q[2]);
    v[2] = 0.1 - 0.6 * x[0] + 0.2 * x[1] + (x[0] * q[1] - x[1] * q[0]);
  };
  const auto triangles = LinesTriangles();
  auto serial = LinesBox(4, 40.0);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  WalkMesh walk(mesh);
  std::vector<WalkVisit> visits;
  for (std::size_t i = 0; i < triangles.size(); i++)
  {
    visits.push_back(VisitOf(mesh, triangles[i], static_cast<std::int64_t>(i), 0));
  }
  const auto local = ClipVisitedLines(walk, visits, kTau);
  for (const int p : {2, 3})
  {
    mfem::ND_FECollection fec(p, 3);
    mfem::ParFiniteElementSpace fes(&mesh, &fec);
    mfem::ParGridFunction E(&fes);
    mfem::VectorFunctionCoefficient f(3, [&](const mfem::Vector &x, mfem::Vector &v)
                                      { Field(p, x.GetData(), v.GetData()); });
    E.ProjectCoefficient(f);
    const auto rule = GaussLegendre(LineGaussCount(p));
    std::vector<double> sums(triangles.size() * kLineSegments, 0.0);
    mfem::Vector value(3);
    for (const auto &piece : local)
    {
      PlacedTriangle t;
      t.vertex = triangles[piece.triangle];
      const auto segment = LineSegmentsOf(t, walk.lattice, kTau)[piece.segment];
      for (const auto &point : PieceGaussPoints(mesh, piece, segment, rule))
      {
        E.GetVectorValue(piece.element, point.ip, value);
        double dot = 0.0;
        for (int i = 0; i < 3; i++)
        {
          dot += value(i) * (segment.p1[i] - segment.p0[i]);
        }
        sums[kLineSegments * piece.triangle + piece.segment] += point.weight * dot;
      }
    }
    Mpi::GlobalSum(static_cast<int>(sums.size()), sums.data(), MPI_COMM_WORLD);
    const auto exact = GaussLegendre(6);
    for (std::size_t i = 0; i < triangles.size(); i++)
    {
      PlacedTriangle t;
      t.vertex = triangles[i];
      const auto segments = LineSegmentsOf(t, walk.lattice, kTau);
      for (int s = 0; s < kLineSegments; s++)
      {
        const auto &g = segments[s];
        double integral = 0.0, scale = 0.0;
        for (std::size_t j = 0; j < exact.x.size(); j++)
        {
          const double u = 0.5 * (1.0 + exact.x[j]);
          double x[3], v[3], dot = 0.0;
          for (int k = 0; k < 3; k++)
          {
            x[k] = g.p0[k] + u * (g.p1[k] - g.p0[k]);
          }
          Field(p, x, v);
          for (int k = 0; k < 3; k++)
          {
            dot += v[k] * (g.p1[k] - g.p0[k]);
          }
          integral += 0.5 * exact.w[j] * dot;
          scale += 0.5 * exact.w[j] * std::abs(dot);
        }
        INFO("order " << p << " triangle " << i << " segment " << s);
        CHECK(std::abs(sums[kLineSegments * i + s] - integral) <= 1.0e-10 * scale);
      }
    }
  }
}

}  // namespace palace::identv2
