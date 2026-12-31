// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the edge stage's common subdivision (identificationv2edges.cpp) at a
// chip's mix of sizes: one coarse far-field face beside many fine ones, nodes hanging on
// the coarse face's long edge (the fine faces' corners along it) and on fine edges (squares
// refined beside squares that are not). The sub-edges ClassifyBoundaryTriangles returns are
// those of a search by brute force over every corner node and every triangle edge, in exact
// arithmetic (every position a multiple of 1/16), sorted and unique.

#include <algorithm>
#include <array>
#include <cstdint>
#include <set>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2geometry.hpp"

using namespace palace;

namespace
{

using identv2::BoundaryTriangles;
using identv2::EdgeClassification;
using identv2::Point3;
using Segment = std::pair<Point3, Point3>;  // its two ends, the lesser first

void Add(BoundaryTriangles &t, const Point3 &a, const Point3 &b, const Point3 &c,
         std::uint8_t kind, int material_0, int material_1)
{
  t.xyz.insert(t.xyz.end(), {a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]});
  t.attribute.push_back(20);
  t.kind.push_back(kind);
  t.material.insert(t.material.end(), {material_0, material_1});
}

Segment Ends(const Point3 &a, const Point3 &b)
{
  return a < b ? Segment{a, b} : Segment{b, a};
}

// The sub-edges of the triangles' common subdivision by brute force: every corner node
// exactly inside a triangle edge (on its line, strictly between its ends) splits it there.
std::set<Segment> BruteForceSubEdges(const BoundaryTriangles &t)
{
  std::vector<Point3> corner;
  for (std::size_t i = 0; i + 2 < t.xyz.size(); i += 3)
  {
    corner.push_back({t.xyz[i], t.xyz[i + 1], t.xyz[i + 2]});
  }
  std::sort(corner.begin(), corner.end());
  corner.erase(std::unique(corner.begin(), corner.end()), corner.end());
  std::set<Segment> out;
  for (std::size_t f = 0; 9 * f < t.xyz.size(); f++)
  {
    for (int c = 0; c < 3; c++)
    {
      const std::size_t p = 9 * f + 3 * c, q = 9 * f + 3 * ((c + 1) % 3);
      const Point3 A = {t.xyz[p], t.xyz[p + 1], t.xyz[p + 2]},
                   B = {t.xyz[q], t.xyz[q + 1], t.xyz[q + 2]};
      const Point3 d = {B[0] - A[0], B[1] - A[1], B[2] - A[2]};
      const double L2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
      std::vector<std::pair<double, Point3>> inside = {{0.0, A}, {L2, B}};
      for (const Point3 &v : corner)
      {
        const Point3 w = {v[0] - A[0], v[1] - A[1], v[2] - A[2]};
        const double s = w[0] * d[0] + w[1] * d[1] + w[2] * d[2];
        const bool on_line = w[1] * d[2] == w[2] * d[1] && w[2] * d[0] == w[0] * d[2] &&
                             w[0] * d[1] == w[1] * d[0];
        if (on_line && s > 0.0 && s < L2)
        {
          inside.emplace_back(s, v);
        }
      }
      std::sort(inside.begin(), inside.end());
      for (std::size_t k = 0; k + 1 < inside.size(); k++)
      {
        out.insert(Ends(inside[k].second, inside[k + 1].second));
      }
    }
  }
  return out;
}

// THE FIXTURE: an n x n grid of squares of side h in [0, n h]^2 (z = 0), interface faces
// (materials 1 and 2), each square two triangles or, where (3 i + 7 j) % 5 == 0, four
// squares of side h / 2 (their mid-side nodes hang on the neighbours' edges); beside it one
// coarse far-field face of the truncation at y <= 0 and one below the grid's edge in the
// plane y = 0, both on the long edge y = z = 0, where the grid's bottom row's corners hang.
// far_low false: one coarse face above the grid's edge instead (in the plane y = 0 at
// z >= 0), so that the origin is the box's lowest corner and the long edge's lower end.
BoundaryTriangles Fixture(int n, double h, bool far_low = true)
{
  BoundaryTriangles t;
  const auto P = [](double x, double y) { return Point3{x, y, 0.0}; };
  const auto square = [&](double x, double y, double s)
  {
    Add(t, P(x, y), P(x + s, y), P(x + s, y + s), 0, 1, 2);
    Add(t, P(x, y), P(x + s, y + s), P(x, y + s), 0, 1, 2);
  };
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < n; j++)
    {
      const double x = i * h, y = j * h;
      if ((3 * i + 7 * j) % 5 != 0)
      {
        square(x, y, h);
        continue;
      }
      for (int a = 0; a < 2; a++)
      {
        for (int b = 0; b < 2; b++)
        {
          square(x + a * h / 2, y + b * h / 2, h / 2);
        }
      }
    }
  }
  const double W = n * h;
  if (!far_low)
  {
    Add(t, P(0, 0), P(W, 0), {W / 2, 0.0, 30.0}, identv2::kKindTruncation, -1, -1);
    return t;
  }
  Add(t, P(0, 0), P(W, 0), {W / 2, -40.0, 0.0}, identv2::kKindTruncation, -1, -1);
  Add(t, P(0, 0), {W / 2, 0.0, -30.0}, P(W, 0), identv2::kKindTruncation, -1, -1);
  return t;
}

std::set<Segment> SubEdges(const EdgeClassification &e)
{
  std::set<Segment> out;
  for (const auto &[a, b] : e.edge)
  {
    out.insert(
        Ends(e.node[static_cast<std::size_t>(a)], e.node[static_cast<std::size_t>(b)]));
  }
  return out;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 edges at a chip's mix of sizes: beside one coarse far-field face, "
    "the common subdivision's sub-edges are a brute-force search's, sorted and unique",
    "[identificationv2][Serial]")
{
  for (const auto &[n, h] : {std::pair{8, 1.0}, std::pair{40, 0.25}})
  {
    CAPTURE(n);
    const BoundaryTriangles t = Fixture(n, h);
    const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 60.0, 1.9);
    CHECK(std::is_sorted(e.edge.begin(), e.edge.end()));
    CHECK(std::adjacent_find(e.edge.begin(), e.edge.end()) == e.edge.end());
    const std::set<Segment> expected = BruteForceSubEdges(t);
    CHECK(e.edge.size() == expected.size());
    CHECK(SubEdges(e) == expected);
    // The long edge y = z = 0 is split at every corner of the grid's bottom row.
    std::size_t along = 0;
    for (const Segment &s : expected)
    {
      along += (s.first[1] == 0.0 && s.first[2] == 0.0 && s.second[1] == 0.0 &&
                s.second[2] == 0.0);
    }
    CHECK(along > static_cast<std::size_t>(n));
  }
}

TEST_CASE("IdentificationV2 edges: the split search's first node in Morton order is the "
          "lower end of a split edge, and that edge's splits are found",
          "[identificationv2][Serial]")
{
  // The origin is a corner node with every coordinate the least of all nodes: its Morton
  // code is 0, so the search takes its edges first, and its id is the least, so it is the
  // lower end of each of its edges, the coarse face's long edge among them, on which the
  // grid's bottom row's corners hang.
  for (const auto &[n, h] : {std::pair{8, 1.0}, std::pair{40, 0.25}})
  {
    CAPTURE(n);
    const BoundaryTriangles t = Fixture(n, h, false);
    const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 60.0, 1.9);
    const Point3 origin = {0.0, 0.0, 0.0}, far_end = {n * h, 0.0, 0.0};
    REQUIRE(!e.node.empty());
    CHECK(e.node.front() == origin);
    for (const Point3 &v : e.node)
    {
      CHECK((v[0] >= 0.0 && v[1] >= 0.0 && v[2] >= 0.0));
    }
    const std::set<Segment> expected = BruteForceSubEdges(t);
    CHECK(SubEdges(e) == expected);
    CHECK(expected.count(Ends(origin, far_end)) == 0);
    CHECK(SubEdges(e).count(Ends(origin, far_end)) == 0);
    CHECK(expected.count(Ends(origin, {h / 2, 0.0, 0.0})) == 1);
  }
}
