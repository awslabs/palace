// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The edge-distance tree's tolerance test (EdgeDistanceTree::WithinSquared, the metal
// perimeter's coincidence test): it answers exactly DistanceSquared(point) <= t^2 for every
// point and tolerance, far points passed over by the box bound, points at the tolerance to
// the last bits, a tolerance above the tree's diagonal, and on a trimmed tree.

#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "edgedistancetesting.hpp"
#include "utils/edgedistance.hpp"

namespace palace
{

namespace
{

// Random short segments in three planes of a 1 x 1 x 0.01 chip-like box, axis-aligned and
// oblique ones, with exact duplicates.
std::vector<mesh::BoundaryEdgeSegment> ChipLikeSegments(unsigned seed)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<mesh::BoundaryEdgeSegment> segments;
  for (int i = 0; i < 6000; i++)
  {
    const double x = unit(rng), y = unit(rng), z = 0.005 * (i % 3);
    const double l = 1.0e-3 * (0.1 + unit(rng));
    switch (i % 3)
    {
      case 0:
        segments.push_back({{x, y, z}, {x + l, y, z}});
        break;
      case 1:
        segments.push_back({{x, y, z}, {x, y + l, z}});
        break;
      default:
        segments.push_back({{x, y, z}, {x + 0.6 * l, y + 0.8 * l, z + 0.1 * l}});
    }
  }
  for (int i = 0; i < 50; i++)
  {
    segments.push_back(segments[static_cast<std::size_t>(97 * i)]);
  }
  return segments;
}

mfem::Vector At(double x, double y, double z)
{
  mfem::Vector point(3);
  point[0] = x;
  point[1] = y;
  point[2] = z;
  return point;
}

// Points near a segment: on it, beside it at about t (a few ulps either side of t along an
// axis normal), beyond its ends, and far away.
std::vector<mfem::Vector>
ProbePoints(const std::vector<mesh::BoundaryEdgeSegment> &segments, double t, unsigned seed)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<mfem::Vector> points;
  for (std::size_t i = 0; i < segments.size(); i += 7)
  {
    const auto &s = segments[i];
    const double w = unit(rng);
    const double x = s.p0[0] + w * (s.p1[0] - s.p0[0]),
                 y = s.p0[1] + w * (s.p1[1] - s.p0[1]),
                 z = s.p0[2] + w * (s.p1[2] - s.p0[2]);
    points.push_back(At(x, y, z));
    for (double offset : {t, std::nextafter(t, 0.0), std::nextafter(t, 1.0),
                          t * (1.0 - 1.0e-15), t * (1.0 + 1.0e-15), 2.0 * t, 0.5 * t})
    {
      points.push_back(At(s.p0[0], s.p0[1], s.p0[2] + offset));
      points.push_back(At(s.p1[0], s.p1[1], s.p1[2] - offset));
      points.push_back(At(x, y, z + offset));
    }
    points.push_back(At(s.p0[0] - t, s.p0[1], s.p0[2]));
  }
  for (int i = 0; i < 20000; i++)
  {
    points.push_back(At(3.0 * unit(rng) - 1.0, 3.0 * unit(rng) - 1.0, 0.02 * unit(rng)));
  }
  return points;
}

std::size_t Differences(const EdgeDistanceTree &tree,
                        const std::vector<mfem::Vector> &points, double t,
                        std::size_t &within)
{
  std::size_t differences = 0;
  for (const auto &point : points)
  {
    const bool expected = tree.DistanceSquared(point) <= t * t;
    differences += (tree.WithinSquared(point, t * t) != expected);
    within += expected;
  }
  return differences;
}

}  // namespace

TEST_CASE("EdgeDistanceTreeWithinSquaredAnswersAsDistanceSquared", "[edgedistance][Serial]")
{
  const auto segments = ChipLikeSegments(11);
  const EdgeDistanceTree tree(segments);
  for (const double t : {1.0e-10, 1.0e-9 * 1.7320508, 2.0e-6, 0.0, 10.0})
  {
    std::size_t within = 0;
    const auto points = ProbePoints(segments, t, 5);
    CHECK(Differences(tree, points, t, within) == 0);
    CHECK(within > 0);
    CHECK((t > 1.0 || within < points.size()));
  }
}

TEST_CASE("EdgeDistanceTreeWithinSquaredOnATrimmedTree", "[edgedistance][Serial]")
{
  // A rank's part (a trimmed tree with stubs): for the points of its box every answer is
  // the whole tree's; a stub is never passed over by the bound, so today's search answers.
  const auto segments = ChipLikeSegments(23);
  const EdgeDistanceTree whole(segments);
  const EdgeDistanceTree::QueryBox box{{0.2, 0.3, 0.0}, {0.25, 0.34, 0.01}};
  const auto part = whole.Trimmed({box}, {whole.TrimReachSquared(box)}, 1, "a test part");
  std::mt19937 rng(3);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::size_t differences = 0, within = 0;
  for (int i = 0; i < 20000; i++)
  {
    const auto point = At(0.2 + 0.05 * unit(rng), 0.3 + 0.04 * unit(rng), 0.01 * unit(rng));
    for (const double t : {1.0e-4, 2.0e-3, 0.02})
    {
      const bool expected = whole.DistanceSquared(point) <= t * t;
      differences += (part->WithinSquared(point, t * t) != expected);
      differences += (whole.WithinSquared(point, t * t) != expected);
      within += expected;
    }
  }
  CHECK(differences == 0);
  CHECK(within > 0);
  CHECK(within < 60000);
  // A point on a segment the part did not keep: the part cannot answer it, and stops by
  // name, as DistanceSquared does: a stub met by the pass-over is never read as a node
  // without a segment within the tolerance.
  using Catch::Matchers::ContainsSubstring;
  std::size_t k = 0;
  while (k < segments.size() && edgedistance::testing::KeptSegment(*part, k) != nullptr)
  {
    k++;
  }
  REQUIRE(k < segments.size());
  const auto &far = segments[k];
  const auto point = At(far.p0[0], far.p0[1], far.p0[2]);
  CHECK_THROWS_WITH(part->WithinSquared(point, 1.0e-12),
                    ContainsSubstring("left the nodes this rank kept (rank 1, the tree of "
                                      "a test part"));
  const auto none = whole.Trimmed({}, {}, 2, "no part");
  CHECK_THROWS_WITH(none->WithinSquared(point, 1.0e-12),
                    ContainsSubstring("(rank 2, the tree of no part"));
}

TEST_CASE("EdgeDistanceTreeWithinSquaredKeepsASegmentBelowItsBox", "[edgedistance][Serial]")
{
  // Points just beyond a segment's end: the segment's computed squared distance can fall
  // below its box's by the roundings. With the tolerance at the segment's distance the
  // answer is "within" (the node must not be passed over: the bound's margin).
  std::mt19937_64 rng(17);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::size_t below = 0, differences = 0;
  for (int i = 0; i < 100000; i++)
  {
    mesh::BoundaryEdgeSegment segment{{0.0123 + 0.01 * unit(rng), 0.0456 * unit(rng), 0.0},
                                      {0.0, 0.0, 1.0e-4 * unit(rng)}};
    for (int d = 0; d < 2; d++)
    {
      segment.p1[d] = segment.p0[d] + 1.0e-3 * (unit(rng) - 0.5);
    }
    const EdgeDistanceTree tree({segment});
    const double gap = 1.0e-15 * (1.0 + 100.0 * unit(rng));
    const auto point = At(segment.p1[0] + gap * (segment.p1[0] > segment.p0[0] ? 1 : -1),
                          segment.p1[1] + gap * (segment.p1[1] > segment.p0[1] ? 1 : -1),
                          segment.p1[2] + gap);
    double box = 0.0;
    for (int d = 0; d < 3; d++)
    {
      const double lo = std::min(segment.p0[d], segment.p1[d]),
                   hi = std::max(segment.p0[d], segment.p1[d]);
      const double delta =
          point[d] < lo ? lo - point[d] : (point[d] > hi ? point[d] - hi : 0.0);
      box += delta * delta;
    }
    const double distance_squared = tree.DistanceSquared(point);
    below += (distance_squared < box);
    differences += !tree.WithinSquared(point, distance_squared);
  }
  CHECK(below > 100);
  CHECK(differences == 0);
}

}  // namespace palace
