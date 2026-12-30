// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the root's spread in two steps (identificationv2spread.hpp,
// SpreadCall): the results of a call made in two steps are Run's, in the items' order, with
// the root's own work between the steps; a call left before its results, or a throw between
// its steps, leaves every rank ready for the next call; one call is open at a time, its
// results taken once; a kernel's failure is raised once every reply is in. Run at 1, 2, 4
// and 8 ranks: every rank opens the spread; the root alone calls.

#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2sections.hpp"
#include "models/identificationv2spread.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// A section-read job as the kernel kS2ReadItems reads it: the parameters, the reach, a
// claim grid along x (3 stations, 9 samples, each frame the axes), then n items of
// `segments` random segments each.
std::string S2Job(std::mt19937_64 &rng, std::size_t n, std::size_t segments)
{
  std::uniform_real_distribution<double> u(-5.0, 5.0);
  SpreadWriter w;
  S2Params p{};
  p.R = 1.0, p.D = 3.0, p.tau_id = 1.0e-3, p.gamma_max = 0.1, p.r_o = 1.5, p.tau = 0.1;
  p.a_drive = 3.0;
  w.Put(p.R), w.Put(p.D), w.Put(p.tau_id), w.Put(p.gamma_max), w.Put(p.r_o), w.Put(p.tau);
  w.Put(p.a_drive), w.Put<double>(3.0);  // the parameters member by member, then the reach
  for (const int m : {3, 9})             // the station grid, then the sample grid
  {
    std::vector<double> q;
    std::vector<Point3> X;
    std::vector<std::array<Point3, 3>> F;
    for (int k = 0; k < m; k++)
    {
      q.push_back(4.0 * k / (m - 1));
      X.push_back({q.back(), 0.0, 0.0});
      F.push_back({Point3{1.0, 0.0, 0.0}, Point3{0.0, 1.0, 0.0}, Point3{0.0, 0.0, 1.0}});
    }
    w.PutVector(q), w.PutVector(X), w.PutVector(F);
  }
  w.Put<std::uint64_t>(n);
  for (std::size_t i = 0; i < n; i++)
  {
    std::vector<Point3> a(segments), b(segments);
    std::vector<double> lo(segments), hi(segments);
    for (std::size_t k = 0; k < segments; k++)
    {
      a[k] = {u(rng), u(rng), u(rng)}, b[k] = {u(rng), u(rng), u(rng)};
      lo[k] = u(rng), hi[k] = lo[k] + 1.0;
    }
    w.PutVector(a), w.PutVector(b), w.PutVector(lo), w.PutVector(hi);
  }
  return std::move(w.out);
}

// n jobs of skewed sizes (one much larger), each read by the kernel on the root.
std::vector<std::string> Jobs(std::mt19937_64 &rng, std::size_t n)
{
  std::vector<std::string> jobs;
  for (std::size_t i = 0; i < n; i++)
  {
    jobs.push_back(S2Job(rng, 1 + i % 4, (i == 2) ? 300 : 1 + i % 3));
  }
  return jobs;
}

std::vector<std::string> ReadOnRoot(const std::vector<std::string> &jobs)
{
  std::vector<std::string> out;
  for (const auto &job : jobs)
  {
    out.push_back(job.empty() ? std::string() : S2ReadItemsKernel(job));
  }
  return out;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 spread: a call in two steps answers as Run, in the items' order",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(7);
    // 0, 1, fewer and more items than ranks; skewed sizes. Between the steps the root reads
    // the same items itself (its own work while the ranks answer).
    for (const std::size_t n : {0, 1, 3, 17, 64})
    {
      INFO("items " << n);
      const std::vector<std::string> items = Jobs(rng, n);
      SpreadCall call(spread, SpreadKind::kS2ReadItems, items);
      const std::vector<std::string> own = ReadOnRoot(items);
      const std::vector<std::string> got = call.Results();
      CHECK(got == own);
      CHECK(spread.Run(SpreadKind::kS2ReadItems, items) == own);
    }
    // Calls one after the other, each taken before the next is sent.
    for (int k = 0; k < 5; k++)
    {
      const std::vector<std::string> items = Jobs(rng, 5 + 7 * k);
      SpreadCall call(spread, SpreadKind::kS2ReadItems, items);
      CHECK(call.Results() == ReadOnRoot(items));
    }
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 spread: a call left before its results leaves every rank ready",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(13);
    const std::vector<std::string> items = Jobs(rng, 23);
    {
      SpreadCall call(spread, SpreadKind::kS2ReadItems, items);  // its replies dropped
    }
    CHECK(spread.Run(SpreadKind::kS2ReadItems, items) == ReadOnRoot(items));
    // A throw on the root between the steps: the replies owed are dropped as it leaves.
    CHECK_THROWS_AS(
        [&]()
        {
          SpreadCall call(spread, SpreadKind::kS2ReadItems, items);
          throw std::runtime_error("the root's own work failed");
        }(),
        std::runtime_error);
    SpreadCall again(spread, SpreadKind::kS2ReadItems, items);
    CHECK(again.Results() == ReadOnRoot(items));
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 spread: one call is open at a time, its results taken once",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(17);
    const std::vector<std::string> items = Jobs(rng, 9);
    SpreadCall call(spread, SpreadKind::kS2ReadItems, items);
    CHECK_THROWS_AS(SpreadCall(spread, SpreadKind::kS2ReadItems, items), std::logic_error);
    CHECK_THROWS_AS(spread.Run(SpreadKind::kS2ReadItems, items), std::logic_error);
    CHECK(call.Results() == ReadOnRoot(items));
    CHECK_THROWS_AS(call.Results(), std::logic_error);
    CHECK(spread.Run(SpreadKind::kS2ReadItems, items) == ReadOnRoot(items));
  }
  spread.Finish();
}

TEST_CASE(
    "IdentificationV2 spread: a call's kernel failure is raised once every reply is in",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(19);
    for (const std::size_t bad : {0, 5, 9})  // a truncated item: first, inside, last
    {
      std::vector<std::string> items = Jobs(rng, 10);
      items[bad].resize(items[bad].size() / 2);
      SpreadCall call(spread, SpreadKind::kS2ReadItems, items);
      CHECK_THROWS_AS(call.Results(), SpreadFailure);
      items[bad] = S2Job(rng, 1, 1);  // every rank is ready: the next call answers all
      CHECK(spread.Run(SpreadKind::kS2ReadItems, items) == ReadOnRoot(items));
    }
  }
  spread.Finish();
}
