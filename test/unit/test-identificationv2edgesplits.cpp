// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the edge stage's subdivisions (identificationv2edges.cpp): the
// exterior's and the interface surface's subdivisions read their edges' splits from the
// first subdivision (over every boundary triangle) and keep a split node only where it is
// a corner node of their own triangles, as their own search finds it. Hand-made faces with
// a node hanging on an edge, of the other triangles only or of their own.

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2geometry.hpp"

using namespace palace;

namespace
{

using identv2::BoundaryTriangles;
using identv2::EdgeClassification;
using identv2::Point3;

void Add(BoundaryTriangles &t, const std::array<double, 9> &xyz, std::uint8_t kind,
         int material_0, int material_1)
{
  t.xyz.insert(t.xyz.end(), xyz.begin(), xyz.end());
  t.attribute.push_back(20);
  t.kind.push_back(kind);
  t.material.insert(t.material.end(), {material_0, material_1});
}

// The index of the welded node at p (an exact position).
std::int64_t Node(const EdgeClassification &e, const Point3 &p)
{
  return std::find(e.node.begin(), e.node.end(), p) - e.node.begin();
}

std::array<std::int64_t, 2> Key(const EdgeClassification &e, const Point3 &a,
                                const Point3 &b)
{
  return {std::min(Node(e, a), Node(e, b)), std::max(Node(e, a), Node(e, b))};
}

// The dielectric class of the sub-edge between a and b, or -1 when it is none.
int Diel(const EdgeClassification &e, const Point3 &a, const Point3 &b)
{
  const auto it = std::find(e.diel_edge.begin(), e.diel_edge.end(), Key(e, a, b));
  return it == e.diel_edge.end() ? -1 : int(e.diel_class[it - e.diel_edge.begin()]);
}

bool SurfaceEdge(const EdgeClassification &e, const Point3 &a, const Point3 &b)
{
  return std::find(e.surface_edge.begin(), e.surface_edge.end(), Key(e, a, b)) !=
         e.surface_edge.end();
}

}  // namespace

TEST_CASE("IdentificationV2 edges: a later subdivision keeps a split node only where it is "
          "a corner node of its own triangles",
          "[identificationv2][Serial]")
{
  using identv2::kClassDielUndecided;
  using identv2::kKindTruncation;
  BoundaryTriangles t;
  // At x = 40: (41, 0, 0) hangs on the exterior edge 40-42 as a corner node of two
  // interface faces only: the exterior keeps the edge whole, the surface splits it there.
  Add(t, {40, 0, 0, 42, 0, 0, 41, -1, 0}, kKindTruncation, -1, -1);
  Add(t, {40, 0, 0, 41, 0, 0, 41, 0, 1}, 0, 2, 3);
  Add(t, {41, 0, 0, 42, 0, 0, 41, 0, 1}, 0, 2, 3);
  Add(t, {40, 0, 0, 42, 0, 0, 41, 1, 0}, 0, 1, 2);
  // At x = 50: (51, 0, 0) hangs on the interface edge 50-52 as a corner node of two
  // exterior faces only: the surface keeps the edge whole, the exterior splits it there.
  Add(t, {50, 0, 0, 51, 0, 0, 50.5, -1, 0}, kKindTruncation, -1, -1);
  Add(t, {51, 0, 0, 52, 0, 0, 51.5, -1, 0}, kKindTruncation, -1, -1);
  Add(t, {50, 0, 0, 52, 0, 0, 51, 1, 0}, 0, 1, 2);
  Add(t, {50, 0, 0, 52, 0, 0, 51, 0, 1}, 0, 2, 3);
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 60.0, 1.9);
  CHECK(SurfaceEdge(e, {40, 0, 0}, {41, 0, 0}));
  CHECK(SurfaceEdge(e, {41, 0, 0}, {42, 0, 0}));
  CHECK(!SurfaceEdge(e, {40, 0, 0}, {42, 0, 0}));
  CHECK(Diel(e, {40, 0, 0}, {41, 0, 0}) == kClassDielUndecided);  // not on the exterior
  CHECK(Diel(e, {41, 0, 0}, {42, 0, 0}) == kClassDielUndecided);
  CHECK(SurfaceEdge(e, {50, 0, 0}, {52, 0, 0}));
  CHECK(!SurfaceEdge(e, {50, 0, 0}, {51, 0, 0}));
  CHECK(Diel(e, {50, 0, 0}, {52, 0, 0}) == kClassDielUndecided);
  CHECK(Diel(e, {50, 0, 0}, {51, 0, 0}) == -1);
  CHECK(e.diel_edge.size() == 3);
}

TEST_CASE("IdentificationV2 edges: with an untagged face the surface searches its own "
          "splits",
          "[identificationv2][Serial]")
{
  using identv2::kClassDielUndecided;
  using identv2::kKindUntagged;
  BoundaryTriangles t;
  // (61, 0, 0) hangs on the interface edge 60-62 as a corner node of an untagged face
  // alone: no boundary triangle holds it, so the first subdivision keeps no split there,
  // and the surface's own search (untagged faces join it) splits the edge.
  Add(t, {60, 0, 0, 62, 0, 0, 61, 1, 0}, 0, 1, 2);
  Add(t, {60, 0, 0, 62, 0, 0, 61, 0, 1}, 0, 2, 3);
  Add(t, {61, 0, 0, 61, -1, 0, 61, 0, -1}, kKindUntagged, 1, 2);
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 70.0, 1.9);
  CHECK(e.untagged_dropped == 0);
  CHECK(SurfaceEdge(e, {60, 0, 0}, {61, 0, 0}));
  CHECK(SurfaceEdge(e, {61, 0, 0}, {62, 0, 0}));
  CHECK(!SurfaceEdge(e, {60, 0, 0}, {62, 0, 0}));
  CHECK(Diel(e, {60, 0, 0}, {61, 0, 0}) == kClassDielUndecided);
  CHECK(Diel(e, {61, 0, 0}, {62, 0, 0}) == kClassDielUndecided);
}
