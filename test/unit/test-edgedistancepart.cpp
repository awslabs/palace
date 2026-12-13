// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// A rank's part of an edge-distance tree (EdgeDistanceTree::PartReachSquared, Trimmed and
// TrimReachSquared on a trimmed tree, Pack / Unpack): the reaches and the trim of a rank's
// own boxes computed on its part are the whole tree's, node for node and bit for bit; a
// packed copy answers as its tree; a part cut short is a named stop, never another answer.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "edgedistancetesting.hpp"
#include "utils/edgedistance.hpp"

namespace palace
{

namespace
{

using Box = EdgeDistanceTree::QueryBox;

// A chip-like planar perimeter: short segments of random direction in a thin slab, and a
// few long ones (the nodes whose boxes span many ranks' regions); `wall`: the same with y
// and z swapped (a slab thin in y: a node's box narrower in y than in z).
std::shared_ptr<const EdgeDistanceTree> MakeTree(unsigned seed, std::size_t count,
                                                 bool wall = false)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<mesh::BoundaryEdgeSegment> segments(count);
  std::vector<EdgeDistanceTree::SegmentMetadata> metadata(count);
  for (std::size_t i = 0; i < count; i++)
  {
    const double length = (i % 97 == 0) ? 4.0 : 0.05 + 0.3 * unit(rng);
    const double angle = 6.283185307179586 * unit(rng);
    const std::array<double, 3> p0 = {10.0 * unit(rng), 10.0 * unit(rng), 0.2 * unit(rng)};
    segments[i] = {
        p0, {p0[0] + length * std::cos(angle), p0[1] + length * std::sin(angle), p0[2]}};
    metadata[i].component = static_cast<int>(i % 7);
    metadata[i].chain = static_cast<int>(i / 11);
    metadata[i].vertex_types = {static_cast<int>(i % 3), -1};
    metadata[i].vertex_distances = {unit(rng), 2.0 * unit(rng)};
  }
  for (auto &segment : segments)
  {
    if (wall)
    {
      std::swap(segment.p0[1], segment.p0[2]);
      std::swap(segment.p1[1], segment.p1[2]);
    }
  }
  return std::make_shared<EdgeDistanceTree>(
      std::move(segments), std::vector<std::array<double, 3>>{}, std::move(metadata));
}

// A rank's own query boxes: element-sized boxes in its region (a square of side `side`).
std::vector<Box> OwnBoxes(unsigned seed, double x, double y, double side, int count)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<Box> boxes;
  for (int k = 0; k < count; k++)
  {
    const double size = 0.02 + 0.2 * unit(rng);
    const std::array<double, 3> lo = {x + side * unit(rng), y + side * unit(rng),
                                      0.2 * unit(rng) - 0.1};
    boxes.push_back({lo, {lo[0] + size, lo[1] + size, lo[2] + 0.3 * size}});
  }
  return boxes;
}

Box Union(const std::vector<Box> &boxes)
{
  Box all = boxes.front();
  for (const auto &box : boxes)
  {
    for (int d = 0; d < 3; d++)
    {
      all.min[d] = std::min(all.min[d], box.min[d]);
      all.max[d] = std::max(all.max[d], box.max[d]);
    }
  }
  return all;
}

// Two trees are the same when their packed forms are (every field, every bit) and so are
// their heap bytes.
bool SameTree(const EdgeDistanceTree &a, const EdgeDistanceTree &b)
{
  std::vector<double> ra, rb;
  std::vector<long long int> ia, ib;
  a.Pack(ra, ia);
  b.Pack(rb, ib);
  return ia == ib && ra.size() == rb.size() &&
         std::memcmp(ra.data(), rb.data(), ra.size() * sizeof(double)) == 0 &&
         a.HeapBytes() == b.HeapBytes();
}

}  // namespace

TEST_CASE("EdgeDistancePartGivesTheWholeTreesTrim", "[edgedistance][Serial]")
{
  for (unsigned seed = 1; seed <= 24; seed++)
  {
    const auto whole = MakeTree(seed, 1500 + 37 * seed);
    const double side = 0.3 + 0.1 * (seed % 8);
    const auto boxes = OwnBoxes(seed, 0.4 * (seed % 5), 0.3 * (seed % 7), side, 40);
    const Box part_box = Union(boxes);
    const auto part =
        whole->Trimmed({part_box}, {whole->PartReachSquared(part_box)}, 3, "interfaces 1");
    CHECK(part->KeptSize() < whole->Size());  // a part, not the whole
    std::vector<double> reaches_whole, reaches_part;
    for (const auto &box : boxes)
    {
      reaches_whole.push_back(whole->TrimReachSquared(box));
      reaches_part.push_back(part->TrimReachSquared(box));
    }
    REQUIRE(std::memcmp(reaches_whole.data(), reaches_part.data(),
                        reaches_whole.size() * sizeof(double)) == 0);
    const auto trim_whole = whole->Trimmed(boxes, reaches_whole, 3, "interfaces 1");
    const auto trim_part = part->Trimmed(boxes, reaches_part, 3, "interfaces 1");
    REQUIRE(SameTree(*trim_whole, *trim_part));
    // The answers of the rank's own points: the whole tree's, bit for bit.
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    mfem::Vector point(3);
    for (const auto &box : boxes)
    {
      for (int d = 0; d < 3; d++)
      {
        point(d) = box.min[d] + (box.max[d] - box.min[d]) * unit(rng);
      }
      const auto expected = whole->Nearest(point), found = trim_part->Nearest(point);
      CHECK(std::memcmp(&expected.distance_squared, &found.distance_squared,
                        sizeof(double)) == 0);
      CHECK(expected.segment == found.segment);
    }
  }
}

TEST_CASE("EdgeDistancePartPacksFieldForField", "[edgedistance][Serial]")
{
  // A flat perimeter and a wall: the copy's answers are the tree's made without Pack and
  // Unpack (a field packed wrong and read back as packed leaves the packed forms equal).
  for (const bool wall : {false, true})
  {
    const auto whole = MakeTree(7, 900, wall);
    auto boxes = OwnBoxes(7, 2.0, 2.0, 1.5, 25);
    for (auto &box : boxes)
    {
      box = wall ? edgedistance::testing::SwappedYZ(box) : box;
    }
    std::vector<double> reaches;
    for (const auto &box : boxes)
    {
      reaches.push_back(whole->TrimReachSquared(box));
    }
    const auto trimmed = whole->Trimmed(boxes, reaches, 5, "interfaces 2, 4");
    auto around = whole->RootBox();  // the whole tree answers everywhere
    for (int d = 0; d < 3; d++)
    {
      around.min[d] -= 1.0;
      around.max[d] += 1.0;
    }
    for (const auto *tree : {whole.get(), trimmed.get()})
    {
      std::vector<double> reals;
      std::vector<long long int> ints;
      tree->Pack(reals, ints);
      const auto back = EdgeDistanceTree::Unpack(reals, ints);
      CHECK(SameTree(*tree, *back));
      CHECK(back->Size() == tree->Size());
      CHECK(back->KeptSize() == tree->KeptSize());
      CHECK(back->IsTrimmed() == tree->IsTrimmed());
      auto regions = boxes;
      if (tree == whole.get())
      {
        regions.push_back(around);
      }
      CHECK(edgedistance::testing::AnswerDifferences(*whole, *back, regions, 11) == 0);
    }
  }
}

// A part cut at less than its reach (the margins at zero or below, or a part of another
// region): the rank's reaches and trim on it are the whole tree's or a named stop, never
// another answer; a part of a far region always stops.
TEST_CASE("EdgeDistancePartCutShortIsANamedStop", "[edgedistance][Serial]")
{
  int stops = 0, equal = 0;
  for (unsigned seed = 1; seed <= 16; seed++)
  {
    const auto whole = MakeTree(100 + seed, 1200);
    const auto boxes = OwnBoxes(seed, 3.0, 3.0, 1.0 + 0.1 * seed, 30);
    const Box part_box = Union(boxes);
    const double reach = whole->TrimReachSquared(part_box);
    std::vector<double> reaches;
    for (const auto &box : boxes)
    {
      reaches.push_back(whole->TrimReachSquared(box));
    }
    const auto expected = whole->Trimmed(boxes, reaches, 1, "interfaces 1");
    for (const double cut : {reach, reach * (1.0 - 0x1p-8), 0.5 * reach, 0.0})
    {
      const auto part = whole->Trimmed({part_box}, {cut}, 1, "interfaces 1");
      try
      {
        std::vector<double> part_reaches;
        for (const auto &box : boxes)
        {
          part_reaches.push_back(part->TrimReachSquared(box));
        }
        const auto found = part->Trimmed(boxes, part_reaches, 1, "interfaces 1");
        REQUIRE(SameTree(*expected, *found));
        equal++;
      }
      catch (const std::exception &error)
      {
        CHECK_THAT(error.what(), Catch::Matchers::ContainsSubstring(
                                     "reached a node the root did not send"));
        stops++;
      }
    }
    const Box far = {{20.0, 20.0, 0.0}, {20.1, 20.1, 0.1}};
    const auto far_part = whole->Trimmed({far}, {0.0}, 1, "interfaces 1");
    CHECK_THROWS_WITH(far_part->TrimReachSquared(boxes.front()),
                      Catch::Matchers::ContainsSubstring("did not send"));
  }
  CHECK(stops > 0);
  CHECK(equal > 0);
}

}  // namespace palace
