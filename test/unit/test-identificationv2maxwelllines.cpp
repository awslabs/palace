// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2maxwelllines.hpp"
#include "models/identificationv2maxwellserving.hpp"
#include "models/identificationv2servingenergies.hpp"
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

TEST_CASE("IdentificationV2 Maxwell lines: exact line integrals of both parts from one "
          "basis evaluation (MX2)",
          "[identificationv2][Serial][Parallel]")
{
  // MXT-2: part p of E = -grad V_p (V_p cubic) + c_p (-y, x, 0), in the Nedelec space of
  // order 3 (E.dl of degree 2 along a line: 2 points exact). Each piece's integrals equal
  // GetVectorValue's sum at the same points bit for bit (one basis evaluation feeds both
  // parts), a real field's Im is 0, and on the owner each segment's sum of its partials
  // (AssembleSegmentIntegrals) is V_p(p0) - V_p(p1) + c_p (x0 y1 - y0 x1) to 1e-13 of
  // its scale (the integral of |E| |d|); one rank gives the same pieces and sums to 1e-14.
  const double c[2] = {0.013, -0.021};
  const auto V = [](int p, const double *x)
  {
    return (p == 0) ? 1.0e-3 * (x[0] * x[0] * x[1] - 0.5 * x[1] * x[2] * x[2]) + 0.02 * x[0]
                    : 2.0e-3 * (x[2] * x[2] * x[2] - x[0] * x[1] * x[2]) - 0.01 * x[2];
  };
  const auto Field = [&](int p, const double *x, double *v)
  {
    const double g[3] = {(p == 0) ? 2.0e-3 * x[0] * x[1] + 0.02 : -2.0e-3 * x[1] * x[2],
                         (p == 0) ? 1.0e-3 * (x[0] * x[0] - 0.5 * x[2] * x[2])
                                  : -2.0e-3 * x[0] * x[2],
                         (p == 0) ? -1.0e-3 * x[1] * x[2]
                                  : 2.0e-3 * (3.0 * x[2] * x[2] - x[0] * x[1]) - 0.01};
    v[0] = -g[0] - c[p] * x[1];
    v[1] = -g[1] + c[p] * x[0];
    v[2] = -g[2];
  };
  const auto triangles = LinesTriangles();
  const auto Sums = [&](MPI_Comm comm, std::vector<LinePiece> &owned)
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
    mfem::ND_FECollection fec(3, 3);
    mfem::ParFiniteElementSpace fes(&mesh, &fec);
    mfem::ParGridFunction E[2] = {mfem::ParGridFunction(&fes), mfem::ParGridFunction(&fes)};
    for (int p = 0; p < 2; p++)
    {
      mfem::VectorFunctionCoefficient f(3, [&](const mfem::Vector &x, mfem::Vector &v)
                                        { Field(p, x.GetData(), v.GetData()); });
      E[p].ProjectCoefficient(f);
    }
    const MaxwellFieldParts fields[2] = {{&E[0], &E[1]}, {&E[1], nullptr}};
    const auto values = IntegrateLinePieces(walk, local, visits, fields, kTau);
    REQUIRE(values.size() == 4 * local.size());
    const auto rule = GaussLegendre(LineGaussCount(3));
    mfem::Vector value(3);
    for (std::size_t i = 0; i < local.size(); i++)
    {
      PlacedTriangle t;
      t.vertex = triangles[local[i].triangle];
      const auto segment = LineSegmentsOf(t, walk.lattice, kTau)[local[i].segment];
      double own[2] = {0.0, 0.0};
      for (const auto &point : PieceGaussPoints(mesh, local[i], segment, rule))
      {
        for (int p = 0; p < 2; p++)
        {
          E[p].GetVectorValue(local[i].element, point.ip, value);
          double dot = 0.0;
          for (int k = 0; k < 3; k++)
          {
            dot += value(k) * (segment.p1[k] - segment.p0[k]);
          }
          own[p] += point.weight * dot;
        }
      }
      CHECK((values[4 * i] == own[0] && values[4 * i + 1] == own[1]));
      CHECK((values[4 * i + 2] == own[1] && values[4 * i + 3] == 0.0));
    }
    std::vector<double> carried;
    owned = GatherLinePieces(local, values, 4, comm, carried);
    {
      // THE IN-PLACE FORM (a memory form): the same pieces in the same order, each piece's
      // values where its record came; nothing lost or made between the ranks.
      const auto gathered = GatherLinePiecesInPlace(local, values, 4, comm);
      bool same = gathered.pieces.size() == owned.size() &&
                  gathered.at.size() == owned.size() && gathered.width == 4 &&
                  gathered.records.size() == 11 * owned.size();
      for (std::size_t j = 0; same && j < owned.size(); j++)
      {
        const auto &a = gathered.pieces[j], &b = owned[j];
        same =
            a.owner == b.owner && a.triangle == b.triangle && a.segment == b.segment &&
            a.stretch == b.stretch && a.holder == b.holder && a.element == b.element &&
            a.t0 == b.t0 && a.t1 == b.t1 && gathered.at[j] % 11 == 7 &&
            std::equal(gathered.Values(j), gathered.Values(j) + 4, carried.begin() + 4 * j);
      }
      CHECK(same);
      long sent = static_cast<long>(local.size()),
           got = static_cast<long>(gathered.pieces.size());
      Mpi::GlobalSum(1, &sent, comm);
      Mpi::GlobalSum(1, &got, comm);
      CHECK(sent == got);
    }
    // Per triangle and segment of the first field, both parts, from the partials.
    std::vector<double> sums(2 * kLineSegments * triangles.size(), 0.0);
    for (std::size_t i = 0; i < triangles.size(); i++)
    {
      std::vector<SegmentPartial> partials;
      for (std::size_t j = 0; j < owned.size(); j++)
      {
        if (owned[j].triangle == static_cast<std::int64_t>(i))
        {
          partials.push_back(
              {owned[j].segment, owned[j].t0, carried[4 * j], carried[4 * j + 1]});
        }
      }
      std::vector<double> re, im;
      AssembleSegmentIntegrals(kLineSegments, partials, re, im);
      for (int s = 0; s < kLineSegments; s++)
      {
        sums[2 * (kLineSegments * i + s)] = re[s];
        sums[2 * (kLineSegments * i + s) + 1] = im[s];
      }
    }
    return sums;
  };
  std::vector<LinePiece> all_pieces, one_pieces;
  const auto all = Sums(MPI_COMM_WORLD, all_pieces);
  const auto one = Sums(MPI_COMM_SELF, one_pieces);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK(all_pieces.empty());
    return;
  }
  CHECK(Keys(all_pieces) == Keys(one_pieces));
  auto serial = LinesBox(4, 40.0);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  WalkMesh walk(mesh);
  const auto exact = GaussLegendre(6);
  for (std::size_t i = 0; i < triangles.size(); i++)
  {
    PlacedTriangle t;
    t.vertex = triangles[i];
    const auto segments = LineSegmentsOf(t, walk.lattice, kTau);
    for (int s = 0; s < kLineSegments; s++)
    {
      const auto &g = segments[s];
      for (int p = 0; p < 2; p++)
      {
        double scale = 0.0;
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
            dot += v[k] * v[k];  // |E| |d|: a segment across the field has E.dl = 0
          }
          scale += 0.5 * exact.w[j] * std::sqrt(dot) *
                   std::hypot(g.p1[0] - g.p0[0], g.p1[1] - g.p0[1], g.p1[2] - g.p0[2]);
        }
        const double closed = V(p, g.p0.data()) - V(p, g.p1.data()) +
                              c[p] * (g.p0[0] * g.p1[1] - g.p0[1] * g.p1[0]);
        const double got = all[2 * (kLineSegments * i + s) + p];
        INFO("triangle " << i << " segment " << s << " part " << p);
        CHECK(std::abs(got - closed) <= 1.0e-13 * scale);
        CHECK(std::abs(got - one[2 * (kLineSegments * i + s) + p]) <= 1.0e-14 * scale);
      }
    }
  }
}

// THE GAUSS RULE AT ORDERS 1-4 (the fresh review's case, review-m1/cases/rv-lines.cpp; M1
// MINOR-4, MINOR-7): on a RANDOM Nedelec field of order p over the lines' box, every
// piece's integral by IntegrateLinePieces equals a 10-point rule's to 1e-12 of the largest,
// and so does ceil(p / 2) points' (E.t is of degree p - 1 along a line).
TEST_CASE("IdentificationV2 Maxwell lines: the Gauss count is exact on a random field of "
          "orders 1 to 4, and so is ceil(p / 2)",
          "[identificationv2][Serial][Parallel]")
{
  auto serial = LinesBox(4, 40.0);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  WalkMesh walk(mesh);
  const auto triangles = LinesTriangles();
  std::vector<WalkVisit> visits;
  for (std::size_t i = 0; i < triangles.size(); i++)
  {
    visits.push_back(VisitOf(mesh, triangles[i], static_cast<std::int64_t>(i), 0));
  }
  const auto local = ClipVisitedLines(walk, visits, kTau);
  const auto integral = [&](const mfem::ParGridFunction &E, const LinePiece &piece,
                            const LineSegment &segment, int n)
  {
    double sum = 0.0;
    mfem::Vector value(3);
    for (const auto &point : PieceGaussPoints(mesh, piece, segment, GaussLegendre(n)))
    {
      E.GetVectorValue(piece.element, point.ip, value);
      for (int i = 0; i < 3; i++)
      {
        sum += point.weight * value(i) * (segment.p1[i] - segment.p0[i]);
      }
    }
    return sum;
  };
  for (const int p : {1, 2, 3, 4})
  {
    mfem::ND_FECollection fec(p, 3);
    mfem::ParFiniteElementSpace fes(&mesh, &fec);
    mfem::ParGridFunction E(&fes);
    mfem::Vector tv(fes.GetTrueVSize());
    tv.Randomize(17 + Mpi::Rank(MPI_COMM_WORLD));
    E.SetFromTrueDofs(tv);
    const MaxwellFieldParts parts[1] = {{&E, nullptr}};
    const auto values = IntegrateLinePieces(walk, local, visits, parts, kTau);
    {
      // THE LEVELLED FORM: a rank above the mean piece count gives its pieces beyond it
      // to the ranks below (above = 0: always; the product's bar; never): every value has
      // IntegrateLinePieces's bits, one part and two; at two ranks or more pieces are
      // really given (the stage line's count).
      const MaxwellFieldParts both[1] = {{&E, &E}};
      const auto alone = IntegrateLinePieces(walk, local, visits, both, kTau);
      (void)ServingPartsWords(MPI_COMM_WORLD);  // the counts from here
      CHECK(IntegrateLinePiecesLevelled(walk, local, visits, both, kTau, 0.0) == alone);
      const std::string words = ServingPartsWords(MPI_COMM_WORLD);
      const std::string key = "the line pieces given to helping ranks (count) ";
      const auto at = words.find(key);
      CHECK(at != std::string::npos);
      const auto given =
          (at != std::string::npos) ? std::stod(words.substr(at + key.size())) : 0.0;
      // Pieces are given exactly when a rank holds more than the mean (rounded up) and a
      // rank less: the plan's rule (every cell here a first-order tetrahedron).
      double total = static_cast<double>(local.size());
      Mpi::GlobalSum(1, &total, MPI_COMM_WORLD);
      const double target = std::ceil(total / Mpi::Size(MPI_COMM_WORLD));
      double more = (static_cast<double>(local.size()) > target) ? 1.0 : 0.0,
             less = (static_cast<double>(local.size()) < target) ? 1.0 : 0.0;
      Mpi::GlobalMax(1, &more, MPI_COMM_WORLD);
      Mpi::GlobalMax(1, &less, MPI_COMM_WORLD);
      CHECK((given > 0.0) == (more > 0.0 && less > 0.0));
      CHECK(IntegrateLinePiecesLevelled(walk, local, visits, both, kTau) == alone);
      CHECK(IntegrateLinePiecesLevelled(walk, local, visits, parts, kTau, 0.0) == values);
      CHECK(IntegrateLinePiecesLevelled(walk, local, visits, parts, kTau,
                                        std::numeric_limits<double>::infinity()) == values);
      (void)ServingPartsWords(MPI_COMM_WORLD);
    }
    double worst = 0.0, fewer = 0.0, scale = 0.0;
    for (std::size_t k = 0; k < local.size(); k++)
    {
      PlacedTriangle t;
      t.vertex = triangles[local[k].triangle];
      const auto segment = LineSegmentsOf(t, walk.lattice, kTau)[local[k].segment];
      const double ref = integral(E, local[k], segment, 10);
      worst = std::max(worst, std::abs(values.at(2 * k) - ref));
      fewer = std::max(fewer, std::abs(integral(E, local[k], segment, (p + 1) / 2) - ref));
      scale = std::max(scale, std::abs(ref));
    }
    Mpi::GlobalMax(1, &worst, MPI_COMM_WORLD);
    Mpi::GlobalMax(1, &fewer, MPI_COMM_WORLD);
    Mpi::GlobalMax(1, &scale, MPI_COMM_WORLD);
    INFO("order " << p << ": worst " << worst << ", ceil(p / 2) " << fewer << ", scale "
                  << scale);
    CHECK(scale > 0.0);
    CHECK(worst <= 1.0e-12 * scale);
    CHECK(fewer <= 1.0e-12 * scale);
  }
}

// A WALL CROSSING A CRACKED SHEET (the fresh review's crack case, M1 MINOR-7): two placed
// triangles share the edge a -> b on the crack (z = 0), one above and one below, the field
// A above and B below. Each triangle's pieces of a -> b read its own face (A.dl, B.dl);
// EdgeReaders gives the shared edge, both ends SHEET vertices, to both triangles at 1/2:
// the edge's integral is the mean of the two faces (ruling P7M-R3).
TEST_CASE("IdentificationV2 Maxwell lines: a crack edge read from both faces, the half of "
          "each",
          "[identificationv2][Serial][Parallel]")
{
  auto serial = CrackedLinesBox(4, 40.0);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  WalkMesh walk(mesh);
  const Point3 a = {-13.3, -4.1, 0.0}, b = {12.9, 6.7, 0.0};
  const std::vector<std::array<Point3, 3>> tri = {{{a, b, {0.7, 1.3, 9.1}}},
                                                  {{a, b, {0.7, 1.3, -9.1}}}};
  std::vector<WalkVisit> visits;  // every local cell visited: the chord alone decides
  for (std::size_t i = 0; i < tri.size(); i++)
  {
    visits.push_back(VisitOf(mesh, tri[i], static_cast<std::int64_t>(i), 0));
  }
  const auto local = ClipVisitedLines(walk, visits, kTau);
  mfem::ND_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace fes(&mesh, &fec);
  mfem::ParGridFunction E(&fes), below(&fes);
  mfem::Vector va(3), vb(3);
  va(0) = 1.0, va(1) = 2.0, va(2) = 0.0, vb(0) = 3.0, vb(1) = -1.0, vb(2) = 0.0;
  mfem::VectorConstantCoefficient A(va), B(vb);
  E.ProjectCoefficient(A);
  below.ProjectCoefficient(B);
  mfem::Array<int> vd;
  mfem::Vector x, c(3);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, c);
    if (c(2) < 0.0)
    {
      fes.GetElementVDofs(e, vd);
      below.GetSubVector(vd, x);
      E.SetSubVector(vd, x);
    }
  }
  const MaxwellFieldParts parts[1] = {{&E, nullptr}};
  const auto values = IntegrateLinePieces(walk, local, visits, parts, kTau);
  double face[2] = {0.0, 0.0};
  for (std::size_t k = 0; k < local.size(); k++)
  {
    face[local[k].triangle] += (local[k].segment == 0) ? values.at(2 * k) : 0.0;
  }
  Mpi::GlobalSum(2, face, MPI_COMM_WORLD);
  const double d[2] = {b[0] - a[0], b[1] - a[1]};
  const double up = 1.0 * d[0] + 2.0 * d[1], down = 3.0 * d[0] - 1.0 * d[1];
  CHECK(std::abs(face[0] - up) <= 1.0e-10 * std::abs(up));
  CHECK(std::abs(face[1] - down) <= 1.0e-10 * std::abs(down));
  // The wall of the two triangles: vertices a, b (SHEET), the two apexes (free); triangles
  // (a b c+) and (a c- b) hold edges (a b) (a c+) (a c-) (b c+) (b c-); (a b) both.
  MaxwellWall wall;
  wall.edges = {0, 1, 0, 2, 0, 3, 1, 2, 1, 3};
  wall.edge_owner = {0, 0, 1, 0, 1};
  wall.triangle_edges = {0, 3, 1, 2, 4, 0};
  const std::vector<std::uint8_t> sheet = {kWallVertexSheet, kWallVertexSheet,
                                           kWallVertexFree, kWallVertexFree};
  const auto readers = EdgeReaders(wall, sheet);
  REQUIRE(readers[0].size() == 2);
  double edge = 0.0;
  for (const auto &r : readers[0])
  {
    edge += r.weight * face[r.triangle];
  }
  CHECK(std::abs(edge - 0.5 * (up + down)) <= 1.0e-10 * std::abs(up + down));
}

}  // namespace palace::identv2
