// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The whole edge-distance tree sent from the root at an AMR reuse of the surface post
// set-up (BroadcastWholeEdgeDistanceTree): every other rank rebuilds the root's tree and
// checks it by the root's segment count and input digest (EdgeDistanceTree::InputDigest).

#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <random>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/edgedistance.hpp"

namespace palace
{

namespace
{

struct Inputs
{
  std::vector<mesh::BoundaryEdgeSegment> segments;
  std::vector<std::array<double, 3>> normals;
  std::vector<EdgeDistanceTree::SegmentMetadata> metadata;
};

// A hand-made perimeter of `count` short segments with normals and metadata.
Inputs MakeInputs(unsigned seed, std::size_t count)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  Inputs in;
  for (std::size_t i = 0; i < count; i++)
  {
    const double x = 8.0 * unit(rng), y = 8.0 * unit(rng);
    in.segments.push_back({{x, y, 0.0}, {x + 0.3 * unit(rng), y + 0.3 * unit(rng), 0.0}});
    in.normals.push_back({unit(rng), unit(rng), 1.0});
    EdgeDistanceTree::SegmentMetadata entry;
    entry.component = static_cast<int>(i % 3);
    entry.chain = static_cast<int>(i % 17);
    entry.vertex_types = {static_cast<int>(i % 2), 1};
    entry.vertex_distances = {unit(rng), unit(rng)};
    in.metadata.push_back(entry);
  }
  return in;
}

std::uint64_t Digest(Inputs in)
{
  return EdgeDistanceTree(std::move(in.segments), std::move(in.normals),
                          std::move(in.metadata))
      .InputDigest();
}

}  // namespace

TEST_CASE("EdgeDistanceTreeInputDigestSeesEveryInput", "[edgedistance][Serial]")
{
  const auto in = MakeInputs(3, 500);
  const std::uint64_t digest = Digest(in);
  CHECK(Digest(in) == digest);  // the same inputs, another build of the tree
  auto moved = in;
  moved.segments[250].p1[1] = std::nextafter(moved.segments[250].p1[1], 1e300);
  CHECK(Digest(moved) != digest);
  auto last = in;  // the last segment missing
  last.segments.pop_back();
  last.normals.pop_back();
  last.metadata.pop_back();
  CHECK(Digest(last) != digest);
  auto swapped = in;
  std::swap(swapped.segments[3], swapped.segments[4]);
  CHECK(Digest(swapped) != digest);
  auto normal = in;
  normal.normals[0][2] = -1.0;
  CHECK(Digest(normal) != digest);
  auto chain = in;
  chain.metadata[499].chain += 1;
  CHECK(Digest(chain) != digest);
  auto vertex = in;
  vertex.metadata[7].vertex_distances[1] =
      std::nextafter(vertex.metadata[7].vertex_distances[1], 0.0);
  CHECK(Digest(vertex) != digest);
}

TEST_CASE("EdgeDistanceTreeBroadcastRebuildsTheRootsTree",
          "[edgedistance][Serial][Parallel]")
{
  // Every rank makes the same tree; the root's is sent, and each other rank's rebuilt copy
  // must be its own tree in every input and every answer.
  MPI_Comm comm = Mpi::World();
  auto in = MakeInputs(5, 700);
  const EdgeDistanceTree local(std::move(in.segments), std::move(in.normals),
                               std::move(in.metadata));
  const bool root = Mpi::Root(comm);
  const auto rebuilt =
      BroadcastWholeEdgeDistanceTree(root ? &local : nullptr, comm, "the test perimeter");
  if (root)
  {
    CHECK(rebuilt == nullptr);
    return;
  }
  REQUIRE(rebuilt != nullptr);
  CHECK(rebuilt->Size() == local.Size());
  CHECK(rebuilt->InputDigest() == local.InputDigest());
  std::mt19937 rng(11);
  std::uniform_real_distribution<double> unit(-1.0, 9.0);
  mfem::Vector point(3);
  for (int k = 0; k < 500; k++)
  {
    point(0) = unit(rng);
    point(1) = unit(rng);
    point(2) = 0.1 * unit(rng);
    const auto a = local.Nearest(point), b = rebuilt->Nearest(point);
    CHECK(a.segment == b.segment);
    CHECK(a.distance_squared == b.distance_squared);
  }
}

}  // namespace palace
