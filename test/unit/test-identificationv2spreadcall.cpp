// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the root's spread in two steps (identificationv2spread.hpp,
// SpreadCall) and the section test's S2 reads in batches (identificationv2sections.hpp,
// S2Batches): the results of a call made in two steps are Run's, in the items' order, with
// the root's own work between the steps; a call left before its results, or a throw while a
// batch is with the ranks, leaves every rank ready for the next call; one call is open at a
// time; a batch is taken before the next is sent, the batches in their order, and their
// results are the reads on the root. Run at 1, 2, 4 and 8 ranks: every rank opens the
// spread; the root alone calls.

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
    const std::vector<std::string> items = Jobs(rng, 23), other = Jobs(rng, 23);
    {
      SpreadCall call(spread, SpreadKind::kS2ReadItems, items);  // its replies dropped
    }
    // Other items each time: a reply of the call left, read in place of the next call's,
    // would differ.
    CHECK(spread.Run(SpreadKind::kS2ReadItems, other) == ReadOnRoot(other));
    // A throw on the root between the steps: the replies owed are dropped as it leaves.
    CHECK_THROWS_AS(
        [&]()
        {
          SpreadCall call(spread, SpreadKind::kS2ReadItems, other);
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

namespace
{

// The takes of the batches: each batch's first job number and size, and every result in
// the order taken.
struct Taken
{
  std::vector<std::size_t> first, count;
  std::vector<std::string> results;
};

S2Batches::Take Into(Taken &t)
{
  return [&t](std::size_t first, std::vector<std::string> &&results)
  {
    t.first.push_back(first), t.count.push_back(results.size());
    for (auto &r : results)
    {
      t.results.push_back(std::move(r));
    }
  };
}

// The batches' first jobs by the bound: a batch ends at the job whose bytes reach it.
std::vector<std::size_t> FirstsOf(const std::vector<std::string> &jobs, std::size_t bound)
{
  std::vector<std::size_t> firsts;
  std::size_t bytes = 0, start = 0;
  for (std::size_t i = 0; i < jobs.size(); i++)
  {
    bytes += jobs[i].size();
    if (bytes >= bound)
    {
      firsts.push_back(start), start = i + 1, bytes = 0;
    }
  }
  if (start < jobs.size())
  {
    firsts.push_back(start);
  }
  return firsts;
}

}  // namespace

TEST_CASE("IdentificationV2 sections: the S2 reads in batches are the reads on the root",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(23);
    std::vector<std::string> jobs = Jobs(rng, 40);  // one job alone over the bound
    for (std::size_t i = 7; i < jobs.size(); i += 9)
    {
      jobs[i].clear();  // a claim with no item to read
    }
    const std::vector<std::string> want = ReadOnRoot(jobs);
    const std::size_t bound = 4096;
    const RootSpread *const with[] = {&spread, nullptr};
    for (const RootSpread *s : with)
    {
      INFO("over the ranks " << (s != nullptr));
      Taken t;
      S2Batches batches(s, bound, Into(t));
      for (const auto &job : jobs)
      {
        batches.Add(job);
      }
      batches.Finish();
      CHECK(t.results == want);
      CHECK(t.first == FirstsOf(jobs, bound));
      REQUIRE(t.first.size() >= 4);
      for (std::size_t k = 0; k < t.first.size(); k++)
      {
        CHECK(t.count[k] ==
              ((k + 1 < t.first.size()) ? t.first[k + 1] : jobs.size()) - t.first[k]);
      }
      batches.Add(jobs[0]);  // after Finish the jobs' numbers go on
      batches.Finish();
      CHECK(t.first.back() == jobs.size());
      CHECK(t.results.back() == want[0]);
    }
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 sections: a full S2 batch is left with the ranks from three "
          "processes on, else read by Run",
          "[identificationv2][Serial][Parallel]")
{
  // At 1 and 2 processes a batch is read by Run once it is full, the root reading its share
  // (at 2 the one other rank would read it all); from 3 on its call in two steps stays open
  // while the root prepares the next, and the batch is taken when the next is sent.
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(29);
    const std::vector<std::string> jobs = Jobs(rng, 6);
    const bool two_steps = spread.Size() >= 3;
    INFO("processes " << spread.Size());
    Taken t;
    S2Batches batches(&spread, 1, Into(t));
    for (std::size_t i = 0; i < jobs.size(); i++)
    {
      batches.Add(jobs[i]);  // every job a full batch
      CHECK(spread.CallOpen() == two_steps);
      CHECK(t.results.size() == (two_steps ? i : i + 1));
    }
    batches.Finish();
    CHECK_FALSE(spread.CallOpen());
    CHECK(t.results == ReadOnRoot(jobs));
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 sections: a throw while an S2 batch is with the ranks takes "
          "that batch first",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(29);
    std::vector<std::string> jobs;
    for (int i = 0; i < 6; i++)
    {
      jobs.push_back(S2Job(rng, 2, 2));
    }
    const std::vector<std::string> want = ReadOnRoot(jobs);
    const std::size_t bound = jobs[0].size() + jobs[1].size();  // batch 1: jobs 0 and 1
    const std::string preparation = "the preparation of the next batch failed";
    // A pass: batch 1 sent with job 1, job 2 prepared, then the caller's throw.
    const auto pass = [&](const std::vector<std::string> &js, Taken &t)
    {
      S2Batches batches(&spread, bound, Into(t));
      try
      {
        batches.Add(js[0]), batches.Add(js[1]), batches.Add(js[2]);
        throw std::runtime_error(preparation);
      }
      catch (...)
      {
        batches.Abandon();
        throw;
      }
    };
    std::string raised;
    Taken t;
    try
    {
      pass(jobs, t);
    }
    catch (const std::exception &e)
    {
      raised = e.what();
    }
    CHECK(raised == preparation);  // batch 1 taken, job 2 dropped
    CHECK(t.first == std::vector<std::size_t>{0});
    CHECK(t.results == std::vector<std::string>(want.begin(), want.begin() + 2));
    // A batch whose read fails raises its own failure first, as before the next was
    // prepared.
    std::vector<std::string> bad = jobs;
    bad[1].resize(bad[1].size() / 2);
    Taken u;
    raised.clear();
    try
    {
      pass(bad, u);
    }
    catch (const std::exception &e)
    {
      raised = e.what();
    }
    CHECK(!raised.empty());
    CHECK(raised != preparation);
    CHECK(u.first.empty());
    // A pass left with a batch sent and no Abandon: its call drops the replies owed.
    {
      Taken v;
      S2Batches batches(&spread, bound, Into(v));
      batches.Add(jobs[0]), batches.Add(jobs[1]);
    }
    // The jobs in another order: a reply of the batch left, read in place of the Run's,
    // would differ.
    const std::vector<std::string> back(jobs.rbegin(), jobs.rend());
    CHECK(spread.Run(SpreadKind::kS2ReadItems, back) == ReadOnRoot(back));
  }
  spread.Finish();
}
