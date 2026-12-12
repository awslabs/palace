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
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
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

namespace
{

// The unit cube in 4 x 4 x 4 x 6 tetrahedra, graded toward the corner (0, 0, 0): a node's
// coordinate c becomes c * c on every axis (the nodes 0, 1/16, 1/4, 9/16, 1 an axis: the
// elements at the corner a seventh across of those at the far corner), then less `shift`
// (1 / 2: the cube [-1/2, 1/2]^3 straddling zero; every node still a multiple of 1 / 16).
mfem::Mesh MakeGradedCube(double shift = 0.0)
{
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    for (int d = 0; d < 3; d++)
    {
      x[d] = x[d] * x[d] - shift;
    }
  }
  return serial;
}

// The graded cube's elements in contiguous blocks of the first size - `empty` ranks; the
// last `empty` ranks hold no element.
std::vector<int> GradedCubePartitioning(const mfem::Mesh &serial, int size, int empty)
{
  const int holders = size - empty;
  std::vector<int> partitioning(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    partitioning[e] = (e * holders) / serial.GetNE();
  }
  return partitioning;
}

// The graded cube's elements dealt to the ranks by a hash of their index: every rank's
// elements scattered over the cube, so that its routing boxes overlap every other rank's
// and most faces lie between two ranks.
std::vector<int> DealtPartitioning(const mfem::Mesh &serial, int size)
{
  std::vector<int> partitioning(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    const std::uint64_t mixed = static_cast<std::uint64_t>(e + 1) * 0x9E3779B97F4A7C15ULL;
    partitioning[e] = static_cast<int>((mixed >> 33) % static_cast<std::uint64_t>(size));
  }
  return partitioning;
}

std::unique_ptr<mfem::ParMesh> MakeGradedCubeMesh(MPI_Comm comm, int empty = 0)
{
  mfem::Mesh serial = MakeGradedCube();
  auto partitioning = GradedCubePartitioning(serial, Mpi::Size(comm), empty);
  auto mesh = std::make_unique<mfem::ParMesh>(comm, serial, partitioning.data());
  mesh->EnsureNodes();  // the gslib fallback searches the nodal mesh
  return mesh;
}

// The points of the cells' cases on this rank. First, on every rank, a point OUTSIDE the
// cube whose cell at the length 1 / 2 is the cell of the next point, on the face x = 1 (a
// cell's first point that no rank finds must not hide the later one). Then this rank's
// share (every size-th, from its rank) of: the grid of the coordinates k / 16 (k = 0 to
// 16: the mesh's nodes, points on faces, edges and vertices shared by elements of several
// ranks; every coordinate a multiple of 1 / 16, on a cell's face at the lengths 1 / 16 and
// 1 / 2), k / 16 - 2^-44 and k / 16 + 2^-44 (within the boxes' tolerance below and above a
// face: in the cell below the face's and in the face's own; at the length (1 / 16)(1 +
// 2^-52) a cell line lies between a face and the second), -1/4, 1 + 2^-20 (beyond the faces
// within the gslib border rule's reach) and 5/4; pseudo-random points of the cube; and, on
// rank 0, a NaN and an infinity. Every coordinate less `shift` (the cube's own).
std::vector<std::array<double, 3>> CellCasePoints(int rank, int size, double shift = 0.0)
{
  std::vector<std::array<double, 3>> points = {{1.2 - shift, 0.2 - shift, 0.2 - shift},
                                               {1.0 - shift, 0.2 - shift, 0.2 - shift}};
  std::vector<double> axis = {-0.25, 1.0 + 0x1p-20, 1.25};
  for (int k = 0; k <= 16; k++)
  {
    axis.push_back(k / 16.0);
    axis.push_back(k / 16.0 - 0x1p-44);
    axis.push_back(k / 16.0 + 0x1p-44);
  }
  for (double &x : axis)
  {
    x -= shift;  // exact: multiples of 2^-44 below 4 in magnitude
  }
  std::size_t index = 0;
  for (const double x : axis)
  {
    for (const double y : axis)
    {
      for (const double z : axis)
      {
        if (index++ % size == static_cast<std::size_t>(rank))
        {
          points.push_back({x, y, z});
        }
      }
    }
  }
  std::uint64_t state = 88172645463325252ULL;
  const auto next = [&state]()
  {
    state ^= state << 13, state ^= state >> 7, state ^= state << 17;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  for (int i = 0; i < 2000 * size; i++)
  {
    const std::array<double, 3> p = {next() - shift, next() - shift, next() - shift};
    if (i % size == rank)
    {
      points.push_back(p);
    }
  }
  if (rank == 0)
  {
    points.push_back({std::nan(""), 0.5, 0.5});
    points.push_back({0.5, mfem::infinity(), 0.5});
  }
  return points;
}

mfem::Vector ByNodes(const std::vector<std::array<double, 3>> &points)
{
  const int n = static_cast<int>(points.size());
  mfem::Vector xyz(3 * n);
  for (int i = 0; i < n; i++)
  {
    for (int d = 0; d < 3; d++)
    {
      xyz(d * n + i) = points[i][d];
    }
  }
  return xyz;
}

// Whether two results are the same: owners, elements, and by their bytes the reference
// coordinates, the owners' values and the border distances; the fallback's query counts.
bool SameLocation(const DistributedPointLocator::Result &a,
                  const DistributedPointLocator::Result &b)
{
  bool same = a.owners == b.owners && a.elements == b.elements &&
              a.references.size() == b.references.size() &&
              a.owner_values.size() == b.owner_values.size() &&
              a.border_distances.size() == b.border_distances.size() &&
              a.fallback_queries == b.fallback_queries;
  for (std::size_t i = 0; same && i < a.references.size(); i++)
  {
    same = BitEqual(a.references[i], b.references[i]);
  }
  for (std::size_t i = 0; same && i < a.owner_values.size(); i++)
  {
    same = BitEqual(a.owner_values[i], b.owner_values[i]);
  }
  for (std::size_t i = 0; same && i < a.border_distances.size(); i++)
  {
    same = BitEqual(a.border_distances[i], b.border_distances[i]);
  }
  return same;
}

// The owner a mesh node must have, from the serial mesh alone: the lowest rank holding an
// element at the node (a node lies in the closures of its own elements only); -1 for a
// point that is not a node. A point with a coordinate that is not finite is never looked
// up: under C++20 the arrays' order makes a NaN equivalent to every key.
std::vector<int> NodeOwners(const std::vector<std::array<double, 3>> &points,
                            const mfem::Mesh &serial, const std::vector<int> &partitioning)
{
  std::map<std::array<double, 3>, int> node_owner;
  mfem::Array<int> vertices;
  for (int e = 0; e < serial.GetNE(); e++)
  {
    serial.GetElementVertices(e, vertices);
    for (const int v : vertices)
    {
      const double *x = serial.GetVertex(v);
      const auto at = node_owner.try_emplace({x[0], x[1], x[2]}, partitioning[e]).first;
      at->second = std::min(at->second, partitioning[e]);
    }
  }
  std::vector<int> owners(points.size(), -1);
  for (std::size_t i = 0; i < points.size(); i++)
  {
    const auto &p = points[i];
    if (!std::isfinite(p[0]) || !std::isfinite(p[1]) || !std::isfinite(p[2]))
    {
      continue;
    }
    const auto at = node_owner.find(p);
    owners[i] = (at == node_owner.end()) ? -1 : at->second;
  }
  return owners;
}

}  // namespace

TEST_CASE("SurfaceResponseLocator: the candidates by cell give the routing boxes' answers "
          "at any cell length",
          "[Locator][Serial][Parallel]")
{
  // The form the new route's locators ask for (a cell's first point goes to every rank one
  // of whose routing boxes meets the cell, and each answers besides whether one of its own
  // element boxes meets it; the cell's later points go to those ranks alone) against the
  // routing boxes' form, by the bytes, on three graded cubes: [0, 1]^3 in contiguous
  // blocks, [-1/2, 1/2]^3 (straddling zero) and [-21/16, -5/16]^3 (below zero, its upper
  // faces off the cell lines at the length 1 / 2: a cell toward zero of a point near them
  // meets no element) dealt by a hash (every rank's elements scattered);
  // with the gslib fallback, without it, and under the largest-value owner rule; at the
  // length taken from the mesh, at 1 / 16, (1 / 16)(1 + 2^-52) and 1 / 2, and at two absurd
  // lengths; the mismatches summed over the ranks. A mesh node's owner is the lowest rank
  // holding an element at it, in every form. On three ranks or more rank 1 has no point.
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  const bool none = size > 2 && rank == 1;
  const std::array<double, 6> lengths = {DistributedPointLocator::kCellLengthFromMesh,
                                         1.0 / 16.0,
                                         0x1.0000000000001p-4,
                                         0.5,
                                         1.0e-300,
                                         1.0e+300};
  for (const double shift : {0.0, 0.5, 21.0 / 16.0})
  {
    CAPTURE(size, shift);
    mfem::Mesh serial = MakeGradedCube(shift);
    auto partitioning = (shift == 0.0) ? GradedCubePartitioning(serial, size, 0)
                                       : DealtPartitioning(serial, size);
    const auto points =
        none ? std::vector<std::array<double, 3>>{} : CellCasePoints(rank, size, shift);
    const auto node_owners = NodeOwners(points, serial, partitioning);
    mfem::ParMesh mesh(comm, serial, partitioning.data());
    mesh.EnsureNodes();  // the gslib fallback searches the nodal mesh
    std::vector<std::array<double, 3>> finite;
    std::copy_if(
        points.begin(), points.end(), std::back_inserter(finite),
        [](const std::array<double, 3> &p)
        { return std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]); });
    const mfem::Vector all = ByNodes(points), xyz = ByNodes(finite);
    const std::function<double(int)> element_value = [rank](int element)
    { return 0.25 * element + 1000.0 * rank; };
    DistributedPointLocator boxes(mesh, 3);
    const auto expected = boxes.Locate(xyz, &element_value);
    const auto expected_plain = boxes.Locate(all, nullptr, false);
    const auto expected_largest = boxes.Locate(all, &element_value, false, true);
    int counts[2] = {0, 0};  // nodes, nodes whose owner is not the lowest holder
    for (std::size_t i = 0; i < points.size(); i++)
    {
      counts[0] += (node_owners[i] >= 0) ? 1 : 0;
      counts[1] += (node_owners[i] >= 0 && expected_plain.owners[i] != node_owners[i]);
    }
    Mpi::GlobalSum(2, counts, comm);
    CHECK(counts[1] == 0);
    CHECK(counts[0] > 0);
    if (size <= 2)
    {
      CHECK(counts[0] == 125);  // every node of the 5 x 5 x 5 is in some rank's share
    }
    if (!none)
    {
      CHECK(expected_plain.owners[0] == size);  // outside the cube
      CHECK(expected_plain.owners[1] <
            size);  // on the face x = 1, in the same cell at 1 / 2
    }
    long long int queries[2] = {expected_plain.candidate_queries, 0};
    std::array<int, 6> wrong = {};  // per length: the forms whose result differs, summed
    for (std::size_t l = 0; l < lengths.size(); l++)
    {
      DistributedPointLocator cells(mesh, 3, 0, nullptr, lengths[l]);
      wrong[l] += SameLocation(cells.Locate(xyz, &element_value), expected) ? 0 : 1;
      const auto plain = cells.Locate(all, nullptr, false);
      wrong[l] += SameLocation(plain, expected_plain) ? 0 : 1;
      wrong[l] +=
          SameLocation(cells.Locate(all, &element_value, false, true), expected_largest)
              ? 0
              : 1;
      queries[1] = (l == 0) ? plain.candidate_queries : queries[1];
    }
    Mpi::GlobalSum(static_cast<int>(wrong.size()), wrong.data(), comm);
    Mpi::GlobalSum(2, queries, comm);
    INFO("results differing, per length (summed over the ranks): "
         << wrong[0] << " " << wrong[1] << " " << wrong[2] << " " << wrong[3] << " "
         << wrong[4] << " " << wrong[5] << "; candidate queries: by the routing boxes "
         << queries[0] << ", by cell at the length of the mesh " << queries[1]);
    CHECK(std::accumulate(wrong.begin(), wrong.end(), 0) == 0);
    CHECK(queries[1] > 0);
  }
}

TEST_CASE("SurfaceResponseLocator: ranks that hold no element locate through the others, "
          "by cell as by the routing boxes",
          "[Locator][Serial][Parallel]")
{
  // The last ranks hold no element (one of two to seven ranks, two of eight or more): each
  // locates its own points through the others, owns none, and its empty boxes meet no cell.
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  if (size < 2)
  {
    return;  // one rank holds every element
  }
  const int empty = (size >= 8) ? 2 : 1;
  auto mesh = MakeGradedCubeMesh(comm, empty);
  REQUIRE((mesh->GetNE() == 0) == (rank >= size - empty));
  const auto points = CellCasePoints(rank, size);
  const mfem::Vector all = ByNodes(points);
  const std::function<double(int)> element_value = [rank](int element)
  { return 0.25 * element + 1000.0 * rank; };
  const auto expected =
      DistributedPointLocator(*mesh, 3).Locate(all, &element_value, false);
  const mfem::Mesh serial = MakeGradedCube();
  const auto node_owners =
      NodeOwners(points, serial, GradedCubePartitioning(serial, size, empty));
  for (std::size_t i = 0; i < points.size(); i++)
  {
    CHECK((expected.owners[i] < size - empty || expected.owners[i] == size));
    CHECK((node_owners[i] < 0 || expected.owners[i] == node_owners[i]));
  }
  for (const double length : {DistributedPointLocator::kCellLengthFromMesh, 1.0 / 16.0})
  {
    CAPTURE(size, rank, length);
    DistributedPointLocator cells(*mesh, 3, 0, nullptr, length);
    CHECK(SameLocation(cells.Locate(all, &element_value, false), expected));
  }
}

TEST_CASE("SurfaceResponseLocator: a search that throws on one rank stops every rank by "
          "name",
          "[Locator][Serial][Parallel]")
{
  // The last rank's value throws where it finds a point: every rank gets the same words
  // after the answers' exchange (nobody waits), in both forms; the locator serves again.
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  auto mesh = MakeGradedCubeMesh(comm);
  const mfem::Vector xyz = ByNodes({{0.3, 0.3, 0.3}, {0.9, 0.85, 0.95}, {0.1, 0.9, 0.5}});
  const int thrower = size - 1;
  const std::function<double(int)> throwing = [rank, thrower](int element) -> double
  {
    if (rank == thrower)
    {
      throw std::runtime_error("the value's own words");
    }
    return element;
  };
  const std::function<double(int)> fine = [](int element) { return 1.0 * element; };
  const auto expected = DistributedPointLocator(*mesh, 3).Locate(xyz, &fine, false);
  REQUIRE(expected.owners[1] == thrower);  // the last rank does find a point
  for (const double length :
       {DistributedPointLocator::kCellsOff, DistributedPointLocator::kCellLengthFromMesh})
  {
    CAPTURE(size, rank, length);
    DistributedPointLocator locator(*mesh, 3, 0, nullptr, length);
    std::string what;
    try
    {
      locator.Locate(xyz, &throwing, false);
    }
    catch (const std::exception &e)
    {
      what = e.what();
    }
    CHECK(what == "point locator: the search of the queries received failed on rank " +
                      std::to_string(thrower) + ": the value's own words");
    CHECK(SameLocation(locator.Locate(xyz, &fine, false), expected));
  }
}
