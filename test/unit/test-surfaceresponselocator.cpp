// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P7, commit p7-1: the surface-response point locator moved out
// of surfaceresponseoperator.cpp with no change of behaviour (design note 12, C12). On a
// fixture mesh the moved ElementPointLocator and DistributedPointLocator, and main's own
// entry points LocateDistributedPoints and FindMaxwellSegmentIntersections, give the
// answers RECORDED AT MAIN a6df0bdd54 before the move (lane idv2-p7c1's scratch recorder),
// bit for bit: points inside cells, on faces shared by two or more cells (the lowest
// element decides), just beyond the face x = 1 (the rank-local gslib fallback), far
// outside; segment intersections, exact and in-face.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iterator>
#include <memory>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/surfaceresponselocator.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/communication.hpp"

using namespace palace;

namespace
{

struct RecordedLocation
{
  int owner;
  int element;
  std::array<double, 3> reference;
  double owner_value;
};

// The fixture's query points (hexadecimal binary64).
constexpr std::array<std::array<double, 3>, 12> kFixturePoints = {
    {{0x1.3333333333333p-2, 0x1.3333333333333p-1, 0x1.999999999999ap-3},
     {0x1.6b851eb851eb8p-1, 0x1.0a3d70a3d70a4p-3, 0x1.bd70a3d70a3d7p-1},
     {0x1.ccccccccccccdp-2, 0x1.199999999999ap-1, 0x1.4cccccccccccdp-1},
     {0x1.ccccccccccccdp-1, 0x1.ccccccccccccdp-1, 0x1.999999999999ap-4},
     {0x1.5555555555555p-2, 0x1.5555555555555p-2, 0x1.5555555555555p-3},
     {0x1.5555555555555p-3, 0x1.5555555555555p-2, 0x1p-1},
     {0x1p-1, 0x1.3333333333333p-2, 0x1.6666666666666p-1},
     {0x1.999999999999ap-3, 0x1p-1, 0x1.999999999999ap-2},
     {0x1p-1, 0x1p-1, 0x1p-1},
     {0x1p-1, 0x1p-1, 0x1p-2},
     {0x1.000001ad7f29bp+0, 0x1.999999999999ap-2, 0x1.3333333333333p-1},
     {0x1p-1, 0x1p-1, 0x1.8p+1}}};

// Recorded at main a6df0bdd54 by LocateDistributedPoints at 1, 2 and 8 ranks: per point the
// owner rank, its element, the reference coordinates and the owner's element value.
constexpr std::array<RecordedLocation, 12> kMainLocations[3] = {
    {{{0, 13, {0x1.999999999999ap-2, 0x1.9999999999998p-3, 0x1.999999999999cp-3}, 0x1.ap+1},
      {0, 32, {0x1.0a3d70a3d70a4p-2, 0x1.47ae147ae1478p-3, 0x1.47ae147ae147cp-2}, 0x1p+3},
      {0,
       37,
       {0x1.9999999999998p-4, 0x1.3333333333333p-1, 0x1.9999999999998p-3},
       0x1.28p+3},
      {0, 18, {0x1.9999999999998p-3, 0x1.3333333333334p-1, 0x0p+0}, 0x1.2p+2},
      {0, 0, {0x1.5555555555556p-2, 0x1.5555555555556p-2, 0x0p+0}, 0x0p+0},
      {0, 5, {0x0p+0, 0x1.5555555555556p-2, 0x1.5555555555556p-2}, 0x1.4p+0},
      {0, 24, {0x0p+0, 0x1.999999999999cp-3, 0x1.999999999999ap-2}, 0x1.8p+2},
      {0, 4, {0x0p+0, 0x1.999999999999ap-2, 0x1.9999999999998p-3}, 0x1p+0},
      {0, 0, {-0x0p+0, 0x0p+0, 0x0p+0}, 0x0p+0},
      {0, 0, {0x0p+0, 0x1p-1, 0x0p+0}, 0x0p+0},
      {0, 30, {0x0p+0, 0x1.3333333333334p-1, 0x1.9999999999994p-3}, 0x1.ep+2},
      {1, -1, {0x0p+0, 0x0p+0, 0x0p+0}, 0x0p+0}}},
    {{{0, 13, {0x1.999999999999ap-2, 0x1.9999999999998p-3, 0x1.999999999999cp-3}, 0x1.ap+1},
      {1, 8, {0x1.0a3d70a3d70a4p-2, 0x1.47ae147ae1478p-3, 0x1.47ae147ae147cp-2}, 0x1.f5p+9},
      {1,
       13,
       {0x1.9999999999998p-4, 0x1.3333333333333p-1, 0x1.9999999999998p-3},
       0x1.f5ap+9},
      {0, 18, {0x1.9999999999998p-3, 0x1.3333333333334p-1, 0x0p+0}, 0x1.2p+2},
      {0, 0, {0x1.5555555555556p-2, 0x1.5555555555556p-2, 0x0p+0}, 0x0p+0},
      {0, 5, {0x0p+0, 0x1.5555555555556p-2, 0x1.5555555555556p-2}, 0x1.4p+0},
      {1, 0, {0x0p+0, 0x1.999999999999cp-3, 0x1.999999999999ap-2}, 0x1.f4p+9},
      {0, 4, {0x0p+0, 0x1.999999999999ap-2, 0x1.9999999999998p-3}, 0x1p+0},
      {0, 0, {-0x0p+0, 0x0p+0, 0x0p+0}, 0x0p+0},
      {0, 0, {0x0p+0, 0x1p-1, 0x0p+0}, 0x0p+0},
      {1, 6, {0x0p+0, 0x1.3333333333334p-1, 0x1.9999999999994p-3}, 0x1.f4cp+9},
      {2, -1, {0x0p+0, 0x0p+0, 0x0p+0}, 0x0p+0}}},
    {{{2,
       1,
       {0x1.999999999999ap-2, 0x1.9999999999998p-3, 0x1.999999999999cp-3},
       0x1.f41p+10},
      {5,
       2,
       {0x1.0a3d70a3d70a4p-2, 0x1.47ae147ae1478p-3, 0x1.47ae147ae147cp-2},
       0x1.3888p+12},
      {6,
       1,
       {0x1.9999999999998p-4, 0x1.3333333333333p-1, 0x1.9999999999998p-3},
       0x1.7704p+12},
      {3, 0, {0x1.9999999999998p-3, 0x1.3333333333334p-1, 0x0p+0}, 0x1.77p+11},
      {0, 0, {0x1.5555555555556p-2, 0x1.5555555555556p-2, 0x0p+0}, 0x0p+0},
      {0, 5, {0x0p+0, 0x1.5555555555556p-2, 0x1.5555555555556p-2}, 0x1.4p+0},
      {4, 0, {0x0p+0, 0x1.999999999999cp-3, 0x1.999999999999ap-2}, 0x1.f4p+11},
      {0, 4, {0x0p+0, 0x1.999999999999ap-2, 0x1.9999999999998p-3}, 0x1p+0},
      {0, 0, {-0x0p+0, 0x0p+0, 0x0p+0}, 0x0p+0},
      {0, 0, {0x0p+0, 0x1p-1, 0x0p+0}, 0x0p+0},
      {5, 0, {0x0p+0, 0x1.3333333333334p-1, 0x1.9999999999994p-3}, 0x1.388p+12},
      {8, -1, {0x0p+0, 0x0p+0, 0x0p+0}, 0x0p+0}}}};
constexpr long long int kMainQueries[3][2] = {{10, 2}, {24, 4}, {184, 16}};

// Recorded at main by FindMaxwellSegmentIntersections at 1 rank: per segment and kind
// (exact, in-face) the intervals {begin, end, element diameter} in the order returned.
constexpr int kMainSegmentCounts[3][2] = {{6, 0}, {12, 8}, {36, 36}};
constexpr double kMainSegmentIntervals[][3] = {
    {0x1.55555555553abp-2, 0x1.9999999999a9ap-2, 0x1.d906bcf328d47p-1},
    {0x0p+0, 0x1.55555555557p-2, 0x1.d906bcf328d46p-1},
    {0x1.999999999989ap-2, 0x1.000000000005p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff6p-2, 0x1.33333333333b4p-1, 0x1.d906bcf328d46p-1},
    {0x1.5555555555481p-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.33333333332b4p-1, 0x1.555555555562cp-1, 0x1.d906bcf328d47p-1},
    {0x1.55555555553abp-2, 0x1.000000000005p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.55555555557p-2, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff6p-2, 0x1.000000000005p-1, 0x1.d906bcf328d46p-1},
    {0x1.55555555553abp-2, 0x1.000000000005p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.55555555557p-2, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff61p-2, 0x1.33333333333b4p-1, 0x1.d906bcf328d46p-1},
    {0x1.33333333332b4p-1, 0x1.33333333333b4p-1, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff5fp-2, 0x1.000000000005p-1, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff6p-2, 0x1.33333333333b4p-1, 0x1.d906bcf328d46p-1},
    {0x1.33333333332b4p-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.33333333332b5p-1, 0x1.33333333333b5p-1, 0x1.d906bcf328d46p-1},
    {0x1.33333333332b5p-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.55555555553abp-2, 0x1.000000000005p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.55555555557p-2, 0x1.d906bcf328d46p-1},
    {0x1.55555555553abp-2, 0x1.000000000005p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.55555555557p-2, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff61p-2, 0x1.33333333333b4p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff6p-2, 0x1.33333333333b4p-1, 0x1.d906bcf328d46p-1},
    {0x1.33333333332b4p-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.33333333332b5p-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d47p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d47p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d47p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffffcp-1, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d47p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x0p+0, 0x1p-47, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1p+0, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d47p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1},
    {0x1.fffffffffff8p-2, 0x1.000000000004p-1, 0x1.d906bcf328d46p-1}};

// The unit cube in 2 x 2 x 2 x 6 tetrahedra, in contiguous element blocks of the ranks.
std::unique_ptr<mfem::ParMesh> MakeFixtureMesh(MPI_Comm comm)
{
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  const int size = Mpi::Size(comm);
  std::vector<int> partitioning(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    partitioning[e] = (e * size) / serial.GetNE();
  }
  auto mesh = std::make_unique<mfem::ParMesh>(comm, serial, partitioning.data());
  mesh->EnsureNodes();  // the gslib fallback searches the nodal mesh (as Palace's meshes)
  return mesh;
}

// The fixture's points byNODES (every x, then every y, then every z), the same on each
// rank.
mfem::Vector FixtureQueries()
{
  const int n = static_cast<int>(kFixturePoints.size());
  mfem::Vector xyz(3 * n);
  for (int i = 0; i < n; i++)
  {
    for (int d = 0; d < 3; d++)
    {
      xyz(d * n + i) = kFixturePoints[i][d];
    }
  }
  return xyz;
}

bool BitEqual(double a, double b)
{
  return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// The record of the rank count (1, 2, 8), or -1 (another count: the moved class against
// main's entry point only).
int RecordOfSize(int size)
{
  return (size == 1) ? 0 : (size == 2) ? 1 : (size == 8) ? 2 : -1;
}

}  // namespace

TEST_CASE("SurfaceResponseLocator: the moved DistributedPointLocator gives main's answers",
          "[Locator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  auto mesh = MakeFixtureMesh(comm);
  const mfem::Vector xyz = FixtureQueries();
  const std::function<double(int)> element_value = [rank](int element)
  { return 0.25 * element + 1000.0 * rank; };
  const auto through_main = LocateDistributedPoints(*mesh, 3, xyz, 0, &element_value);
  DistributedPointLocator locator(*mesh, 3);
  const auto moved = locator.Locate(xyz, &element_value);
  const auto plain = locator.Locate(xyz);
  const int record = RecordOfSize(size);
  long long int queries[2] = {moved.candidate_queries, moved.fallback_queries};
  Mpi::GlobalSum(2, queries, comm);
  if (record >= 0)
  {
    CHECK(queries[0] == kMainQueries[record][0]);
    CHECK(queries[1] == kMainQueries[record][1]);
  }
  for (std::size_t i = 0; i < kFixturePoints.size(); i++)
  {
    CAPTURE(size, rank, i);
    CHECK(moved.owners[i] == through_main.owners[i]);
    CHECK(moved.elements[i] == through_main.elements[i]);
    CHECK(plain.elements[i] == moved.elements[i]);
    CHECK(BitEqual(moved.owner_values[i], through_main.owner_values[i]));
    for (int d = 0; d < 3; d++)
    {
      CHECK(BitEqual(moved.references[3 * i + d], through_main.references[3 * i + d]));
      CHECK(BitEqual(plain.references[3 * i + d], moved.references[3 * i + d]));
    }
    if (record < 0)
    {
      continue;
    }
    const auto &recorded = kMainLocations[record][i];
    CHECK(moved.owners[i] == recorded.owner);
    CHECK(moved.elements[i] == recorded.element);
    CHECK(BitEqual(moved.owner_values[i], recorded.owner_value));
    for (int d = 0; d < 3; d++)
    {
      CHECK(BitEqual(moved.references[3 * i + d], recorded.reference[d]));
    }
  }
}

TEST_CASE("SurfaceResponseLocator: the candidate exchange's growing rounds give the same "
          "answers at every block and under a bar that declines every grown round",
          "[Locator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  auto mesh = MakeFixtureMesh(comm);
  const mfem::Vector xyz = FixtureQueries();
  const std::function<double(int)> element_value = [rank](int element)
  { return 0.25 * element + 1000.0 * rank; };
  DistributedPointLocator reference(*mesh, 3);
  const auto expected = reference.Locate(xyz, &element_value);
  const auto expected_plain = reference.Locate(xyz, nullptr, false);
  // (block, bar in bytes): a point a round growing 1, 2, 4, ...; two points a round under a
  // bar of one query (a grown round that any rank answers twice is declined and halved);
  // the default block under that bar; a bar nothing reaches.
  const std::pair<int, long long int> forms[] = {
      {1, kLocatorReceiveBarBytes}, {2, 1}, {1, 1}, {0, 1}, {3, 1LL << 40}};
  for (const auto &[block, bar] : forms)
  {
    DistributedPointLocator locator(*mesh, 3, block, bar);
    const auto got = locator.Locate(xyz, &element_value);
    const auto plain = locator.Locate(xyz, nullptr, false);
    CAPTURE(size, rank, block, bar);
    CHECK(got.owners == expected.owners);
    CHECK(got.elements == expected.elements);
    CHECK(plain.owners == expected_plain.owners);
    CHECK(plain.elements == expected_plain.elements);
    bool same = got.references.size() == expected.references.size() &&
                got.owner_values.size() == expected.owner_values.size() &&
                plain.references.size() == expected_plain.references.size();
    for (std::size_t i = 0; same && i < got.references.size(); i++)
    {
      same = BitEqual(got.references[i], expected.references[i]) &&
             BitEqual(plain.references[i], expected_plain.references[i]);
    }
    for (std::size_t i = 0; same && i < got.owner_values.size(); i++)
    {
      same = BitEqual(got.owner_values[i], expected.owner_values[i]);
    }
    CHECK(same);
    long long int queries[2] = {got.candidate_queries, expected.candidate_queries};
    Mpi::GlobalSum(2, queries, comm);
    CHECK(queries[0] == queries[1]);  // every query of a point travelled once
    if (block == 1 && bar > 1 && kFixturePoints.size() >= 8)
    {
      // 1, 2, 4, ... points a round: fewer rounds than points (two Locate calls).
      CHECK(locator.Stats().rounds < 2 * static_cast<long long>(kFixturePoints.size()));
    }
  }
}

TEST_CASE("SurfaceResponseLocator: the moved ElementPointLocator gives main's answers",
          "[Locator][Serial]")
{
  // One rank: Find's element and reference coordinates are the 1-rank record's for every
  // point the candidate search finds (the gslib fallback's and the far point are in no
  // element); the segment intersections, exact and in-face, are the record's, directly and
  // through main's FindMaxwellSegmentIntersections.
  auto mesh = MakeFixtureMesh(Mpi::World());
  ElementPointLocator locator(*mesh, 3);
  const double tolerance = MaxwellLineBoxTolerance(locator.CoordinateScale());
  std::vector<int> candidates;
  for (std::size_t i = 0; i < kFixturePoints.size(); i++)
  {
    CAPTURE(i);
    const auto &recorded = kMainLocations[0][i];
    int element = -1;
    mfem::IntegrationPoint reference;
    const bool found =
        locator.Find(kFixturePoints[i], tolerance, element, reference, candidates);
    CHECK(found == (i < 10));
    if (found)
    {
      CHECK(element == recorded.element);
      double coordinates[3];
      reference.Get(coordinates, 3);
      for (int d = 0; d < 3; d++)
      {
        CHECK(BitEqual(coordinates[d], recorded.reference[d]));
      }
    }
  }
  const std::array<std::array<double, 3>, 6> ends = {{{0.1, 0.2, 0.3},
                                                      {0.9, 0.7, 0.8},
                                                      {0.5, 0.1, 0.2},
                                                      {0.5, 0.9, 0.7},
                                                      {0.0, 0.5, 0.5},
                                                      {1.0, 0.5, 0.5}}};
  std::size_t row = 0;
  for (int s = 0; s < 3; s++)
  {
    const auto through_main =
        FindMaxwellSegmentIntersections(*mesh, 3, ends[2 * s], ends[2 * s + 1], 1.0);
    MaxwellSegmentIntersections moved;
    locator.FindSegmentIntersections(
        ends[2 * s], ends[2 * s + 1], MaxwellLineBoxTolerance(1.0), moved.exact,
        moved.in_face, candidates, &moved.exact_diameters, &moved.in_face_diameters);
    const MaxwellSegmentIntersections *both[2] = {&moved, &through_main};
    for (const auto *hits : both)
    {
      REQUIRE(hits->exact.size() == static_cast<std::size_t>(kMainSegmentCounts[s][0]));
      REQUIRE(hits->in_face.size() == static_cast<std::size_t>(kMainSegmentCounts[s][1]));
    }
    for (int kind = 0; kind < 2; kind++)
    {
      for (int j = 0; j < kMainSegmentCounts[s][kind]; j++, row++)
      {
        CAPTURE(s, kind, j);
        const double *recorded = kMainSegmentIntervals[row];
        for (const auto *hits : both)
        {
          const auto &interval = (kind == 0) ? hits->exact[j] : hits->in_face[j];
          const double diameter =
              (kind == 0) ? hits->exact_diameters[j] : hits->in_face_diameters[j];
          CHECK(BitEqual(interval.first, recorded[0]));
          CHECK(BitEqual(interval.second, recorded[1]));
          CHECK(BitEqual(diameter, recorded[2]));
        }
      }
    }
  }
  CHECK(row == std::size(kMainSegmentIntervals));
}

// THE CANDIDATE GRID OVER THE ROUTING BOXES: the ranks its cell lists, tested by the exact
// box test, are the ranks a scan of all ranks keeps, in the same (increasing) order: for
// boxes small and large, unused (min > max), flat, with infinite bounds; for points inside,
// on the widened bounds, outside; at the grid's tolerance and below; in two and three
// dimensions. A NaN point or a NaN bound gives every rank (the box test rejects no NaN).
TEST_CASE(
    "SurfaceResponseLocator: the routing boxes' candidate grid keeps a full scan's ranks",
    "[Locator][Serial][Parallel]")
{
  const int ranks = 37, boxes = 8;
  const double tolerance = 1.0e-3;
  std::uint64_t state = 0x9E3779B97F4A7C15ull;
  const auto next = [&state]()
  {
    state ^= state << 13, state ^= state >> 7, state ^= state << 17;
    return static_cast<double>(state >> 11) / 9007199254740992.0;  // [0, 1)
  };
  std::vector<double> routing(6 * static_cast<std::size_t>(ranks) * boxes);
  for (int r = 0; r < ranks; r++)
  {
    for (int b = 0; b < boxes; b++)
    {
      double *v = routing.data() + 6 * (static_cast<std::size_t>(r) * boxes + b);
      const double size = (b == 0 && r % 9 == 0) ? 6.0 : (b % 3 == 2 ? 0.0 : 0.05 + next());
      for (int d = 0; d < 3; d++)
      {
        v[d] = -4.0 + 8.0 * next();
        v[3 + d] = v[d] + size * next();
      }
      if (b >= 5 && r % 2 == 0)  // unused
      {
        std::fill(v, v + 3, mfem::infinity()), std::fill(v + 3, v + 6, -mfem::infinity());
      }
    }
  }
  routing[6 * 3 * boxes + 0] = -mfem::infinity();  // rank 3, box 0: unbounded below in x
  const auto scan = [&](const std::vector<double> &boxes_of, const std::array<double, 3> &x,
                        int dimension, double tol)
  {
    std::vector<int> kept;
    for (int r = 0; r < ranks; r++)
    {
      bool in = false;
      for (int b = 0; b < boxes && !in; b++)
      {
        ElementBox box;
        const double *v = boxes_of.data() + 6 * (static_cast<std::size_t>(r) * boxes + b);
        std::copy(v, v + 3, box.min.begin()), std::copy(v + 3, v + 6, box.max.begin());
        in = box.Contains(x, dimension, tol);
      }
      if (in)
      {
        kept.push_back(r);
      }
    }
    return kept;
  };
  std::size_t tested = 0, fewer = 0, nonempty = 0;
  for (const int dimension : {3, 2})
  {
    const RoutingBoxGrid grid(routing, ranks, boxes, dimension, tolerance);
    std::vector<std::array<double, 3>> points;
    for (int k = 0; k < 4000; k++)
    {
      points.push_back({-5.0 + 10.0 * next(), -5.0 + 10.0 * next(), -5.0 + 10.0 * next()});
    }
    for (std::size_t i = 0; i + 5 < routing.size(); i += 6)  // on the widened bounds
    {
      for (const double shift : {0.0, tolerance, 0.5 * tolerance, 1.5 * tolerance})
      {
        points.push_back(
            {routing[i] - shift, routing[i + 1] - shift, routing[i + 2] - shift});
        points.push_back(
            {routing[i + 3] + shift, routing[i + 4] + shift, routing[i + 5] + shift});
      }
    }
    for (const auto &x : points)
    {
      const auto [first, last] = grid.Candidates(x);
      REQUIRE(std::adjacent_find(first, last, [](int a, int b) { return a >= b; }) == last);
      for (const double tol : {tolerance, 0.5 * tolerance, 0.0})
      {
        std::vector<int> kept;
        for (const int *c = first; c != last; ++c)
        {
          ElementBox box;
          bool in = false;
          for (int b = 0; b < boxes && !in; b++)
          {
            const double *v =
                routing.data() + 6 * (static_cast<std::size_t>(*c) * boxes + b);
            std::copy(v, v + 3, box.min.begin()), std::copy(v + 3, v + 6, box.max.begin());
            in = box.Contains(x, dimension, tol);
          }
          if (in)
          {
            kept.push_back(*c);
          }
        }
        const auto full = scan(routing, x, dimension, tol);
        REQUIRE(kept == full);
        tested++, nonempty += full.empty() ? 0 : 1;
      }
      fewer += (last - first < ranks) ? 1 : 0;
    }
    const std::array<double, 3> nan_point = {0.0, std::nan(""), 0.0};
    const auto all = grid.Candidates(nan_point);
    CHECK((all.second - all.first == ranks && all.first == grid.AllRanks().first));
    CHECK(grid.Tolerance() == tolerance);
  }
  CHECK((tested > 20000 && nonempty > 2000 && fewer > 4000));
  std::vector<double> with_nan = routing;
  with_nan[6 * 11 * boxes + 4] = std::nan("");
  const RoutingBoxGrid grid(with_nan, ranks, boxes, 3, tolerance);
  const auto all = grid.Candidates({0.1, 0.2, 0.3});
  CHECK(all.second - all.first == ranks);
}
