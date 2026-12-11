// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The trimmed edge-distance tree of the surface post set-up
// (EdgeDistanceTree::TrimReachSquared, EdgeDistanceTree::Trimmed): every answer it gives is
// the whole tree's, bit for bit; a query it cannot answer stops with its error text, never
// with another answer.

#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <memory>
#include <random>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "utils/edgedistance.hpp"

namespace palace
{

namespace
{

using Box = EdgeDistanceTree::QueryBox;

// A hand-made perimeter in the plane z = 0 (and its copy at z = 0.3 when `layers`):
// random short segments, two far clusters whose joint box passes near the origin, exact
// duplicates (ties by the global index) and collinear chains; with metadata and normals.
std::shared_ptr<const EdgeDistanceTree> MakeWholeTree(unsigned seed, bool layers)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unit(-1.0, 1.0);
  std::vector<mesh::BoundaryEdgeSegment> segments;
  auto Add = [&](double x0, double y0, double x1, double y1, double z)
  { segments.push_back({{x0, y0, z}, {x1, y1, z}}); };
  for (int i = 0; i < 1500; i++)
  {
    const double x = 20.0 * unit(rng), y = 20.0 * unit(rng);
    Add(x, y, x + 0.4 * unit(rng), y + 0.4 * unit(rng), 0.0);
  }
  for (int i = 0; i < 24; i++)
  {
    const double x = (i % 2 ? 30.0 : -30.0) + 0.1 * i;
    Add(x, 0.5, x + 0.05, 0.5, 0.0);
  }
  for (int i = 0; i < 40; i++)
  {
    // Copies of early and of late segments: a tie whose smaller global index is large (many
    // segments before it are not kept) tells the global index from the kept position.
    segments.push_back(segments[static_cast<std::size_t>(i < 20 ? 7 * i : 1499 - 7 * i)]);
    Add(-5.0 + 0.25 * i, 3.0, -4.75 + 0.25 * i, 3.0, 0.0);
  }
  const std::size_t planar = segments.size();
  for (std::size_t i = 0; layers && i < planar; i += 3)
  {
    auto copy = segments[i];
    copy.p0[2] = copy.p1[2] = 0.3;
    segments.push_back(copy);
  }
  std::vector<std::array<double, 3>> normals;
  std::vector<EdgeDistanceTree::SegmentMetadata> metadata;
  for (std::size_t i = 0; i < segments.size(); i++)
  {
    normals.push_back({unit(rng), unit(rng), 1.0});
    EdgeDistanceTree::SegmentMetadata entry;
    entry.component = static_cast<int>(i % 5);
    entry.chain = static_cast<int>(i % 11);
    entry.vertex_distances = {std::abs(unit(rng)), std::abs(unit(rng))};
    metadata.push_back(entry);
  }
  return std::make_shared<EdgeDistanceTree>(std::move(segments), std::move(normals),
                                            std::move(metadata));
}

// The element boxes of a query region: `count` boxes of side `size` near `centre`.
std::vector<Box> MakeBoxes(std::mt19937 &rng, double cx, double cy, double size, int count,
                           bool planar)
{
  std::uniform_real_distribution<double> unit(-1.0, 1.0);
  std::vector<Box> boxes;
  for (int i = 0; i < count; i++)
  {
    const double x = cx + 2.0 * unit(rng), y = cy + 2.0 * unit(rng);
    const double z = planar ? 0.0 : 0.15 + 0.1 * unit(rng);
    boxes.push_back({{x, y, z}, {x + size, y + size, planar ? 0.0 : z + size}});
  }
  return boxes;
}

mfem::Vector PointIn(std::mt19937 &rng, const Box &box, int dimension)
{
  std::uniform_real_distribution<double> fraction(0.0, 1.0);
  mfem::Vector point(dimension);
  for (int d = 0; d < dimension; d++)
  {
    // The corners and faces too (a fraction drawn as exactly 0 or 1 now and then).
    const double f = fraction(rng);
    const double t = f < 0.1 ? 0.0 : (f > 0.9 ? 1.0 : f);
    point(d) = box.min[d] + t * (box.max[d] - box.min[d]);
  }
  return point;
}

}  // namespace

namespace
{

// Compares the trimmed tree's answers with the whole tree's at `points` per box: returns
// {answers compared, answers that differ, queries that stopped}.
std::array<std::size_t, 3> Compare(const EdgeDistanceTree &whole,
                                   const EdgeDistanceTree &trimmed,
                                   const std::vector<Box> &boxes, int points, int dimension,
                                   unsigned seed)
{
  std::mt19937 rng(seed);
  std::array<std::size_t, 3> counts{0, 0, 0};
  for (const auto &box : boxes)
  {
    for (int k = 0; k < points; k++)
    {
      const auto point = PointIn(rng, box, dimension);
      const auto a = whole.Nearest(point);
      EdgeDistanceTree::NearestResult b{};
      try
      {
        b = trimmed.Nearest(point);
      }
      catch (const std::exception &)
      {
        counts[2]++;
        continue;
      }
      counts[0]++;
      const auto &sa = whole.GetSegment(a.segment), &sb = trimmed.GetSegment(b.segment);
      const auto &ma = whole.GetMetadata(a.segment), &mb = trimmed.GetMetadata(b.segment);
      const bool same =
          a.distance_squared == b.distance_squared && a.segment == b.segment &&
          sa.p0 == sb.p0 && sa.p1 == sb.p1 && ma.chain == mb.chain &&
          ma.component == mb.component && ma.vertex_distances == mb.vertex_distances &&
          whole.GetProcessNormal(a.segment) == trimmed.GetProcessNormal(b.segment) &&
          whole.DistanceAlongEdgeToNonregularVertex(point, a.segment) ==
              trimmed.DistanceAlongEdgeToNonregularVertex(point, b.segment);
      counts[1] += same ? 0 : 1;
    }
  }
  return counts;
}

}  // namespace

TEST_CASE("EdgeDistanceTreeTrimAnswersAsWhole", "[edgedistance][Serial]")
{
  for (const unsigned seed : {1u, 2u, 3u})
  {
    for (const bool layers : {false, true})
    {
      const auto whole = MakeWholeTree(seed, layers);
      std::mt19937 rng(seed + 100);
      std::vector<Box> boxes;
      for (const auto &[cx, cy] : {std::pair{0.0, 0.0}, {12.0, -7.0}, {-4.0, 3.0}})
      {
        const auto near = MakeBoxes(rng, cx, cy, 0.3, 8, !layers);
        boxes.insert(boxes.end(), near.begin(), near.end());
      }
      // Boxes on duplicated segments: equal distances broken by the global index.
      for (const std::size_t i : {0, 7, 14, 21, 28, 1359, 1352, 1345, 1338, 1331})
      {
        const auto &s = whole->GetSegment(i);
        boxes.push_back({{std::min(s.p0[0], s.p1[0]), std::min(s.p0[1], s.p1[1]), 0.0},
                         {std::max(s.p0[0], s.p1[0]), std::max(s.p0[1], s.p1[1]), 0.0}});
      }
      std::vector<double> reaches_squared;
      for (const auto &box : boxes)
      {
        reaches_squared.push_back(whole->TrimReachSquared(box));
      }
      const auto trimmed = whole->Trimmed(boxes, reaches_squared, 1, "the test perimeter");
      CHECK(trimmed->IsTrimmed());
      CHECK(trimmed->Size() == whole->Size());
      CHECK(trimmed->KeptSize() < whole->Size() / 2);
      CHECK(trimmed->HeapBytes() < whole->HeapBytes() / 2);
      // Points of a 2D mesh (no z) only on the planar perimeter, as in the product.
      for (const int dimension : layers ? std::vector<int>{3} : std::vector<int>{3, 2})
      {
        const auto counts = Compare(*whole, *trimmed, boxes, 150, dimension, seed);
        CHECK(counts[0] == boxes.size() * 150);
        CHECK(counts[1] == 0);
        CHECK(counts[2] == 0);
      }
    }
  }
}

TEST_CASE("EdgeDistanceTreeTrimStopsAFarQuery", "[edgedistance][Serial]")
{
  // The stop's text: what happened, whose defect, the rank, the tree, the
  // point.
  const auto whole = MakeWholeTree(5, false);
  const Box box{{0.0, 0.0, 0.0}, {0.2, 0.2, 0.0}};
  const auto trimmed =
      whole->Trimmed({box}, {whole->TrimReachSquared(box)}, 3, "interfaces 2, 4");
  mfem::Vector far(3);
  far(0) = 19.0;
  far(1) = -19.0;
  far(2) = 0.0;
  using Catch::Matchers::ContainsSubstring;
  CHECK_THROWS_WITH(
      trimmed->Nearest(far),
      ContainsSubstring("An edge-distance tree query left the nodes this rank "
                        "kept (rank 3, the tree of interfaces 2, 4, ") &&
          ContainsSubstring("1604 segments, kept ") &&
          ContainsSubstring("; the point "
                            "(1.9000000000000000e+01, -1.9000000000000000e+01, "
                            "0.0000000000000000e+00)): a defect of the trimming "
                            "bound of the surface post set-up, not of the "
                            "input: please report it!"));
  CHECK_THROWS_WITH(trimmed->DistanceSquared(far),
                    ContainsSubstring("left the nodes this rank kept"));
  // A segment of the far corner was not kept: reading it stops too.
  const auto far_segment = whole->Nearest(far).segment;
  CHECK_THROWS_WITH(trimmed->GetSegment(far_segment),
                    ContainsSubstring("that this rank did not keep (rank 3, the tree of "
                                      "interfaces 2, 4): a defect of the trimming"));
  // A rank with no box keeps no node: its every query stops.
  const auto none = whole->Trimmed({}, {}, 7, "interface 9");
  CHECK(none->KeptSize() == 0);
  CHECK(none->Size() == whole->Size());
  mfem::Vector origin(3);
  origin = 0.0;
  CHECK_THROWS_WITH(none->Nearest(origin),
                    ContainsSubstring("(rank 7, the tree of interface 9"));
  // Reading a segment of a rank whose trim kept none stops by name too (not a crash).
  CHECK_THROWS_WITH(none->GetSegment(0),
                    ContainsSubstring("that this rank did not keep (rank 7, the tree of "
                                      "interface 9)"));
  CHECK_THROWS_WITH(none->GetMetadata(whole->Size() - 1),
                    ContainsSubstring("that this rank did not keep (rank 7"));
}

TEST_CASE("EdgeDistanceTreeTrimShortReachStopsNeverAnswersWrong", "[edgedistance][Serial]")
{
  // The reach deliberately shortened IN THE TEST (the product always uses
  // TrimReachSquared): the trimmed tree then stops on some queries, and every query it
  // answers is the whole tree's answer.
  const auto whole = MakeWholeTree(11, true);
  std::mt19937 rng(211);
  const auto boxes = MakeBoxes(rng, 1.0, -2.0, 0.3, 10, false);
  std::size_t answered = 0, stopped = 0;
  mfem::err.Disable();  // each stop prints its text before it throws
  for (const double shortening : {0.0, 0.1, 0.25, 0.5, 0.9})
  {
    std::vector<double> reaches_squared;
    for (const auto &box : boxes)
    {
      reaches_squared.push_back(shortening * shortening * whole->TrimReachSquared(box));
    }
    const auto trimmed = whole->Trimmed(boxes, reaches_squared, 2, "the shortened test");
    const auto counts = Compare(*whole, *trimmed, boxes, 200, 3, 17);
    CHECK(counts[1] == 0);
    answered += counts[0];
    stopped += counts[2];
  }
  mfem::err.Enable();
  CHECK(answered > 0);
  CHECK(stopped > 0);
}

TEST_CASE("EdgeDistanceTreeTrimKeepsNodesAtExactlyTheReach", "[edgedistance][Serial]")
{
  // Pure ties: 200 copies of one segment, and 100 points far away. From a point at a
  // squared distance D = 13, 26, 29 or 37 of the segment (a square that its rounded square
  // root, squared again, falls one ulp short of), the search enters every tied leaf, each
  // at exactly the reach: every one must be kept, and the answer is the whole tree's.
  std::vector<mesh::BoundaryEdgeSegment> segments;
  for (int i = 0; i < 300; i++)
  {
    const double x = (i < 200) ? 0.0 : 40.0, y = (i < 200) ? 0.0 : 40.0;
    segments.push_back({{x, y, 0.0}, {(i < 200) ? 1.0 : x, y, 0.0}});
  }
  const EdgeDistanceTree whole(std::move(segments));
  std::size_t cases = 0;
  for (const auto &[a, b] :
       std::vector<std::array<double, 2>>{{2, 3}, {1, 5}, {2, 5}, {1, 6}})
  {
    const double D = a * a + b * b;
    REQUIRE(std::sqrt(D) * std::sqrt(D) < D);
    mfem::Vector point(3);
    point(0) = 0.5;
    point(1) = a;
    point(2) = b;
    const Box box{{0.5, a, b}, {0.5, a, b}};
    REQUIRE(whole.TrimReachSquared(box) == D);
    const auto trimmed = whole.Trimmed({box}, {whole.TrimReachSquared(box)}, 1, "ties");
    REQUIRE(trimmed->IsTrimmed());
    CHECK(trimmed->KeptSize() >= 200);
    CHECK(trimmed->KeptSize() < whole.Size());
    const auto expected = whole.Nearest(point), answer = trimmed->Nearest(point);
    CHECK(answer.distance_squared == D);
    CHECK(answer.distance_squared == expected.distance_squared);
    CHECK(answer.segment == expected.segment);
    // One ulp short of the reach, the tied leaves are dropped: the query stops.
    const auto short_trim =
        whole.Trimmed({box}, {std::nextafter(D, 0.0)}, 1, "ties one ulp short");
    mfem::err.Disable();
    CHECK_THROWS(short_trim->Nearest(point));
    mfem::err.Enable();
    cases++;
  }
  CHECK(cases == 4);
}

}  // namespace palace
