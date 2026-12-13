// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The share of a whole edge-distance tree across ranks (ShareEdgeDistanceTree): whichever
// ranks cut the parts (the root alone, or helpers holding an exact copy of the root's
// tree: group sizes P, 2 and 1), every rank keeps the trim of its own boxes made on the
// whole tree, field for field, or the root's whole tree field for field where the trim is
// not smaller, and answers as the tree made on that rank without Pack and Unpack; and the
// rule of the helpers' group size.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <random>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "edgedistancetesting.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/edgedistance.hpp"

namespace palace
{

namespace
{

using Box = EdgeDistanceTree::QueryBox;

// Short planar segments of random direction with normals and metadata (every packed field);
// `wall`: the same with y and z swapped (a node's box narrower in y than in z).
std::shared_ptr<const EdgeDistanceTree> MakeShareTree(std::size_t count, bool wall)
{
  std::mt19937 rng(20261212);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<mesh::BoundaryEdgeSegment> segments(count);
  std::vector<std::array<double, 3>> normals(count, {0.0, 0.0, 1.0});
  std::vector<EdgeDistanceTree::SegmentMetadata> metadata(count);
  for (std::size_t i = 0; i < count; i++)
  {
    const double length = (i % 89 == 0) ? 3.0 : 0.05 + 0.3 * unit(rng);
    const double angle = 6.283185307179586 * unit(rng);
    const std::array<double, 3> p0 = {10.0 * unit(rng), 10.0 * unit(rng), 0.1 * unit(rng)};
    segments[i] = {
        p0, {p0[0] + length * std::cos(angle), p0[1] + length * std::sin(angle), p0[2]}};
    metadata[i].component = static_cast<int>(i % 5);
    metadata[i].chain = static_cast<int>(i / 13);
    metadata[i].vertex_types = {static_cast<int>(i % 3), -1};
    metadata[i].vertex_distances = {unit(rng), 2.0 * unit(rng)};
  }
  for (std::size_t i = 0; wall && i < count; i++)
  {
    std::swap(segments[i].p0[1], segments[i].p0[2]);
    std::swap(segments[i].p1[1], segments[i].p1[2]);
    normals[i] = {0.0, 1.0, 0.0};
  }
  return std::make_shared<EdgeDistanceTree>(std::move(segments), std::move(normals),
                                            std::move(metadata));
}

// The packed form of `tree` on every rank equals `reals`, `ints`: bit for bit.
bool SamePacked(const EdgeDistanceTree &tree, const std::vector<double> &reals,
                const std::vector<long long int> &ints)
{
  std::vector<double> r;
  std::vector<long long int> i;
  tree.Pack(r, i);
  return i == ints && r.size() == reals.size() &&
         std::memcmp(r.data(), reals.data(), r.size() * sizeof(double)) == 0;
}

}  // namespace

TEST_CASE("EdgeDistanceTreeGroupSizeRule", "[edgedistance][Serial]")
{
  for (const auto &[ranks, group] : std::vector<std::pair<int, int>>{{1, 1},
                                                                     {2, 2},
                                                                     {8, 8},
                                                                     {15, 15},
                                                                     {16, 4},
                                                                     {17, 4},
                                                                     {100, 10},
                                                                     {3840, 62},
                                                                     {3844, 62},
                                                                     {3845, 62}})
  {
    CHECK(EdgeDistanceTreeGroupSize(ranks) == group);
  }
  for (int ranks = 16; ranks <= 5000; ranks++)
  {
    const int group = EdgeDistanceTreeGroupSize(ranks);
    const int helpers = (ranks + group - 1) / group;
    const int k = static_cast<int>(std::ceil(std::sqrt(static_cast<double>(ranks))));
    CHECK((k * k >= ranks && (k - 1) * (k - 1) < ranks));
    CHECK((group >= 2 && group <= k && helpers <= k && group * k >= ranks));
  }
}

TEST_CASE("EdgeDistanceTreeShareByHelpers", "[edgedistance][Serial][Parallel]")
{
  const MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  const bool root = Mpi::Root(comm);
  // A flat perimeter and a wall. Every rank makes the tree without Pack and Unpack (the
  // reference of the answers); the share's source is the root's.
  for (const bool wall : {false, true})
  {
    const auto original = MakeShareTree(3000, wall);
    const auto whole = root ? original : nullptr;
    // The root's packed tree on every rank (compared below by bytes) and its copy there.
    std::vector<double> root_reals;
    std::vector<long long int> root_ints;
    if (root)
    {
      whole->Pack(root_reals, root_ints);
    }
    long long int sizes[2] = {static_cast<long long int>(root_reals.size()),
                              static_cast<long long int>(root_ints.size())};
    Mpi::Broadcast(2, sizes, 0, comm);
    root_reals.resize(sizes[0]);
    root_ints.resize(sizes[1]);
    Mpi::BroadcastLarge(sizes[0], root_reals.data(), 0, comm);
    Mpi::BroadcastLarge(sizes[1], root_ints.data(), 0, comm);
    REQUIRE(SamePacked(*original, root_reals, root_ints));  // the same tree on every rank
    const auto reference = root ? whole : EdgeDistanceTree::Unpack(root_reals, root_ints);
    long long int heap_bytes = root ? static_cast<long long int>(whole->HeapBytes()) : 0;
    Mpi::Broadcast(1, &heap_bytes, 0, comm);
    const auto root_bytes =
        static_cast<std::size_t>(heap_bytes);  // the root's whole tree's
    for (const bool large : {false, true})
    {
      // A rank's own boxes: element-sized boxes in its strip, or one box over everything
      // (its trim is not smaller than the whole tree: it keeps the whole tree).
      std::vector<Box> boxes;
      std::mt19937 rng(7 + rank);
      std::uniform_real_distribution<double> unit(0.0, 1.0);
      const double strip = 10.0 / size;
      for (int k = 0; !large && k < 40; k++)
      {
        const double s = 0.02 + 0.1 * unit(rng);
        const std::array<double, 3> lo = {rank * strip + strip * unit(rng),
                                          10.0 * unit(rng), -0.05};
        boxes.push_back({lo, {lo[0] + s, lo[1] + s, 0.2}});
      }
      if (large)
      {
        boxes.push_back({{-1.0, -1.0, -1.0}, {14.0, 14.0, 1.0}});
      }
      for (auto &box : boxes)
      {
        box = wall ? edgedistance::testing::SwappedYZ(box) : box;
      }
      std::vector<double> reaches;
      for (const auto &box : boxes)
      {
        reaches.push_back(reference->TrimReachSquared(box));
      }
      const auto expected = reference->Trimmed(boxes, reaches, rank, "the test tree");
      const bool expect_whole = !root && expected->HeapBytes() >= root_bytes;
      CHECK((!large || root || expect_whole));
      for (const int group : {size, 2, 1, EdgeDistanceTreeGroupSize(size)})
      {
        const auto share = ShareEdgeDistanceTree(root ? whole : nullptr, boxes,
                                                 "the test tree", comm, group);
        CHECK(share.whole_bytes == root_bytes);
        CHECK(share.whole == expect_whole);
        REQUIRE(share.tree);
        // Its answers in the rank's boxes and every segment it keeps: the original's.
        CHECK(edgedistance::testing::AnswerDifferences(*original, *share.tree, boxes,
                                                       13 + rank) == 0);
        if (root || expect_whole)
        {
          CHECK(SamePacked(*share.tree, root_reals,
                           root_ints));  // the root's, field for field
          continue;
        }
        std::vector<double> reals;
        std::vector<long long int> ints;
        expected->Pack(reals, ints);
        CHECK(SamePacked(*share.tree, reals, ints));  // the trim on the whole tree
      }
    }
  }
}

}  // namespace palace
