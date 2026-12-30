// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the root's spread (identificationv2spread.hpp): its results in the
// items' order at any rank count, a kernel's failure told once every reply is in, a block
// the root cannot hold leaving every rank ready for the next call, and each stage that
// uses it against its one-by-one form, by the bytes, on hand-made scenes. Run at 1, 2 and 8
// ranks: every rank opens the spread; the root alone calls the stages.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <new>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2guard.hpp"
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2sections.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2stageb.hpp"
#include "models/identificationv2statement.hpp"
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

}  // namespace

TEST_CASE("IdentificationV2 spread: results in the items' order, any number of items",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(7);
    // 0, 1, fewer and more items than ranks; skewed sizes (one item much larger).
    for (const std::size_t n : {0, 1, 3, 17, 64})
    {
      INFO("items " << n);
      std::vector<std::string> items;
      for (std::size_t i = 0; i < n; i++)
      {
        items.push_back(S2Job(rng, i % 5, (i == 2) ? 400 : 1 + i % 3));
      }
      const std::vector<std::string> got = spread.Run(SpreadKind::kS2ReadItems, items);
      REQUIRE(got.size() == n);
      for (std::size_t i = 0; i < n; i++)
      {
        CHECK(got[i] == S2ReadItemsKernel(items[i]));
      }
    }
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 spread: a kernel's failure is told once every reply is in",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(11);
    for (const std::size_t bad : {0, 5, 9})  // a truncated item: first, inside, last
    {
      std::vector<std::string> items;
      for (std::size_t i = 0; i < 10; i++)
      {
        items.push_back(S2Job(rng, 2, 2));
      }
      items[bad].resize(items[bad].size() / 2);
      CHECK_THROWS_AS(spread.Run(SpreadKind::kS2ReadItems, items), SpreadFailure);
      // Every rank is ready for the next call: it answers every item.
      items[bad] = S2Job(rng, 1, 1);
      const std::vector<std::string> got = spread.Run(SpreadKind::kS2ReadItems, items);
      REQUIRE(got.size() == items.size());
      CHECK(got[bad] == S2ReadItemsKernel(items[bad]));
    }
  }
  spread.Finish();
}

// The root's allocations made to fail: this test binary replaces the global operator new.
// While armed (non-zero), the first allocation of at least that many bytes fails and
// disarms it; every other allocation is malloc's.
namespace
{

std::atomic<std::size_t> fail_allocation_from{0};

}  // namespace

void *operator new(std::size_t bytes)
{
  std::size_t armed = fail_allocation_from.load(std::memory_order_relaxed);
  if (armed != 0 && bytes >= armed &&
      fail_allocation_from.compare_exchange_strong(armed, 0))
  {
    throw std::bad_alloc();
  }
  if (void *p = std::malloc(bytes != 0 ? bytes : 1))
  {
    return p;
  }
  throw std::bad_alloc();
}

void operator delete(void *p) noexcept
{
  std::free(p);
}

void operator delete(void *p, std::size_t) noexcept
{
  std::free(p);
}

TEST_CASE("IdentificationV2 spread: a block the root cannot pack leaves every rank ready",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(5);
    // One item a block (as many items as ranks, at least two): item 1 alone is large, so
    // packing block 1 is the call's one allocation of its size. The other replies are small
    // (a reply left unread would be what the next call reads) or longer than one message
    // of the spread (a rank would be left in its send).
    const std::size_t n = std::max(2, Mpi::Size(comm));
    for (const std::size_t answers : {2, 600})
    {
      INFO("items a job " << answers);
      std::vector<std::string> items;
      for (std::size_t i = 0; i < n; i++)
      {
        items.push_back(S2Job(rng, (i == 1) ? 8000 : answers, 1));
      }
      fail_allocation_from = items[1].size();
      CHECK_THROWS_AS(spread.Run(SpreadKind::kS2ReadItems, items), SpreadFailure);
      CHECK(fail_allocation_from == 0);  // the allocation failed
      fail_allocation_from = 0;
      // The next call on the same spread: other items, every one answered in its place.
      std::vector<std::string> next;
      for (std::size_t i = 0; i < n; i++)
      {
        next.push_back(S2Job(rng, answers + i, 2));
      }
      const std::vector<std::string> got = spread.Run(SpreadKind::kS2ReadItems, next);
      REQUIRE(got.size() == n);
      for (std::size_t i = 0; i < n; i++)
      {
        CHECK(got[i] == S2ReadItemsKernel(next[i]));
      }
    }
  }
  spread.Finish();
  MPI_Barrier(comm);
}

TEST_CASE("IdentificationV2 spread: a block a rank cannot hold is that rank's failure, and "
          "the rank stays ready",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  // Rank 1 fails its first allocation of at least 1 MiB: the receive of the first call's
  // block 0 (one item of about 1.2 MB).
  constexpr std::size_t big = std::size_t(1) << 20;
  if (Mpi::Rank(comm) == 1)
  {
    fail_allocation_from = big;
  }
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    std::mt19937_64 rng(13);
    const std::size_t n = std::max(2, Mpi::Size(comm));
    std::vector<std::string> items;
    for (std::size_t i = 0; i < n; i++)
    {
      items.push_back(S2Job(rng, (i == 0) ? 12000 : 3, 1));
    }
    REQUIRE(items[0].size() > big);
    if (Mpi::Size(comm) > 1)
    {
      std::string text;
      try
      {
        spread.Run(SpreadKind::kS2ReadItems, items);
      }
      catch (const SpreadFailure &e)
      {
        text = e.what();
      }
      CHECK(text == "identification v2 spread: a rank could not hold its block");
    }
    const std::vector<std::string> got = spread.Run(SpreadKind::kS2ReadItems, items);
    REQUIRE(got.size() == n);
    for (std::size_t i = 0; i < n; i++)
    {
      CHECK(got[i] == S2ReadItemsKernel(items[i]));
    }
  }
  spread.Finish();
  const bool fired = (fail_allocation_from == 0);
  fail_allocation_from = 0;
  CHECK((Mpi::Rank(comm) != 1 || fired));
  MPI_Barrier(comm);
}

namespace
{

const S2Params kP = {1.0, 1.0 + std::sqrt(2.0), 1e-12, std::sqrt(5e-3), 0.0, 0.1, 3.0};

// A hand kept polyline through the points x (s from 0 at x[0]).
KeptPolyline Polyline(const std::vector<Point3> &x, bool loop)
{
  KeptPolyline kp{loop, x, {0.0}, {}};
  const std::size_t m = loop ? x.size() : x.size() - 1;
  for (std::size_t k = 0; k < m; k++)
  {
    const Point3 &a = x[k], &b = x[(k + 1) % x.size()];
    kp.length.push_back(std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]));
    kp.s.push_back(kp.s.back() + kp.length.back());
  }
  return kp;
}

// A hand scene of the section test: the chain (0, 0) -> (30, 0) in one kept segment (its
// LINE item 0, one LINE run, metal +y), a C item (item 1) through the points c, and items
// added after the sweep (in no claim's context; read by the band's contents).
struct SectionScene
{
  std::vector<KeptPolyline> kept;
  std::vector<GammaPiece> pieces;
  ItemBuild build;
  ContextIntervals intervals;
  ImageSet images;
  ClaimSweep claims;
};

SectionScene MakeSectionScene(const std::vector<Point3> &c)
{
  SectionScene h;
  h.kept = {Polyline({{0.0, 0.0, 0.0}, {30.0, 0.0, 0.0}}, false)};
  h.pieces = {
      {0, 0, 0.0, 30.0, h.kept[0].x[0], h.kept[0].x[1], {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}}};
  h.build.items.kind = {kItemLine, kItemC};
  h.build.item_chain = {0, -1};
  h.build.item_index = {0, -1};
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t k = 0; k < c.size(); k++)
  {
    const bool own = k == 0;
    h.build.items.seg_a.push_back(own ? h.kept[0].x[0] : c[k - 1]);
    h.build.items.seg_b.push_back(own ? h.kept[0].x[1] : c[k]);
    h.build.items.seg_item.push_back(own ? 0 : 1);
    h.build.seg_u0.push_back(own ? 0.0 : nan);
    h.build.seg_u1.push_back(own ? 30.0 : nan);
  }
  for (std::int64_t j = 0; j < static_cast<std::int64_t>(c.size()); j++)
  {
    const auto iv = CapsuleInterval(h.pieces[0].p, h.pieces[0].u, 30.0,
                                    h.build.items.seg_a[j], h.build.items.seg_b[j], kP.D);
    if (iv[1] > iv[0])
    {
      h.intervals.segment.piece.push_back(0);
      h.intervals.segment.part.push_back(j);
      h.intervals.segment.lo.push_back(iv[0]);
      h.intervals.segment.hi.push_back(iv[1]);
    }
  }
  const std::vector<std::int32_t> group = {-1, -1};
  const ImageFilter filter = BuildImageFilter(h.build, h.images, group, {}, 1e-3);
  h.claims = SweepClaims(h.pieces, h.kept, {{{kItemLine, -1, 0.0, 30.0}}}, h.build,
                         h.intervals, h.images, filter, kP.D, kP.tau_id);
  return h;
}

// A hand scene of several C items along the chain (items 1, 2, ...: the polylines cs, the
// first as MakeSectionScene's c): the context changes where an item's capsule begins or
// ends, so that the chain is claimed in several claims.
SectionScene MakeSectionSceneOfItems(const std::vector<std::vector<Point3>> &cs)
{
  SectionScene h = MakeSectionScene(cs[0]);
  for (std::size_t i = 1; i < cs.size(); i++)
  {
    const auto id = static_cast<std::int32_t>(h.build.items.kind.size());
    h.build.items.kind.push_back(kItemC);
    h.build.item_chain.push_back(-1);
    h.build.item_index.push_back(-1);
    for (std::size_t k = 1; k < cs[i].size(); k++)
    {
      const auto j = static_cast<std::int64_t>(h.build.items.seg_a.size());
      h.build.items.seg_a.push_back(cs[i][k - 1]);
      h.build.items.seg_b.push_back(cs[i][k]);
      h.build.items.seg_item.push_back(id);
      h.build.seg_u0.push_back(std::numeric_limits<double>::quiet_NaN());
      h.build.seg_u1.push_back(std::numeric_limits<double>::quiet_NaN());
      const auto iv =
          CapsuleInterval(h.pieces[0].p, h.pieces[0].u, 30.0, cs[i][k - 1], cs[i][k], kP.D);
      if (iv[1] > iv[0])
      {
        h.intervals.segment.piece.push_back(0);
        h.intervals.segment.part.push_back(j);
        h.intervals.segment.lo.push_back(iv[0]);
        h.intervals.segment.hi.push_back(iv[1]);
      }
    }
  }
  const std::vector<std::int32_t> group(h.build.items.kind.size(), -1);
  const ImageFilter filter = BuildImageFilter(h.build, h.images, group, {}, 1e-3);
  h.claims = SweepClaims(h.pieces, h.kept, {{{kItemLine, -1, 0.0, 30.0}}}, h.build,
                         h.intervals, h.images, filter, kP.D, kP.tau_id);
  return h;
}

void AddLateItem(SectionScene &h, std::uint8_t kind, std::int32_t chain,
                 const std::vector<Point3> &x)
{
  const auto id = static_cast<std::int32_t>(h.build.items.kind.size());
  h.build.items.kind.push_back(kind);
  h.build.item_chain.push_back(chain);
  h.build.item_index.push_back(chain >= 0 ? 0 : -1);
  for (std::size_t k = 1; k < x.size(); k++)
  {
    h.build.items.seg_a.push_back(x[k - 1]);
    h.build.items.seg_b.push_back(x[k]);
    h.build.items.seg_item.push_back(id);
    h.build.seg_u0.push_back(std::numeric_limits<double>::quiet_NaN());
    h.build.seg_u1.push_back(std::numeric_limits<double>::quiet_NaN());
  }
}

template <typename T>
bool SameBits(const std::vector<T> &a, const std::vector<T> &b)
{
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

// Every field of two section tests, the numbers by their bits.
void CheckSameSectionTest(const SectionTest &a, const SectionTest &b)
{
  CHECK(SameBits(a.reasons, b.reasons));
  CHECK(SameBits(a.first, b.first));
  CHECK(SameBits(a.flags, b.flags));
  CHECK((a.candidates == b.candidates && a.ties == b.ties));
  CHECK(SameBits(a.cut.claims.t0, b.cut.claims.t0));
  CHECK(SameBits(a.cut.claims.t1, b.cut.claims.t1));
  CHECK((SameBits(a.cut.parent, b.cut.parent) && SameBits(a.cut.piece, b.cut.piece)));
  CHECK(SameBits(a.cut.s_taper, b.cut.s_taper));
  CHECK((a.cut.cut_claims == b.cut.cut_claims && a.cut.rests == b.cut.rests &&
         a.cut.taper_pieces == b.cut.taper_pieces &&
         a.cut.short_rests == b.cut.short_rests));
  REQUIRE(a.items.size() == b.items.size());
  for (std::size_t c = 0; c < a.items.size(); c++)
  {
    REQUIRE(a.items[c].size() == b.items[c].size());
    for (std::size_t k = 0; k < a.items[c].size(); k++)
    {
      const S2ItemRecord &x = a.items[c][k], &y = b.items[c][k];
      CHECK((x.item == y.item && x.kind == y.kind && x.ok == y.ok && x.band == y.band &&
             x.seen == y.seen));
      CHECK(std::memcmp(x.off.data(), y.off.data(), sizeof(x.off)) == 0);
      CHECK(std::memcmp(x.span.data(), y.span.data(), sizeof(x.span)) == 0);
      CHECK(std::memcmp(&x.gamma, &y.gamma, sizeof(double)) == 0);
    }
  }
  REQUIRE(a.band.size() == b.band.size());
  for (std::size_t c = 0; c < a.band.size(); c++)
  {
    CHECK((a.band[c].invariant == b.band[c].invariant &&
           a.band[c].varying == b.band[c].varying));
  }
}

// The hand scenes of the section test over the ranks: a straight C item, a C item rising
// at 2 gamma_max (a taper cut, its rests read again), a zigzag C item (many segments read),
// three C items one after another (several claims); the first, the third and the last
// with items the band's contents read.
std::vector<SectionScene> HandSectionScenes()
{
  const double g = 2.0 * kP.gamma_max;
  std::vector<SectionScene> scenes;
  scenes.push_back(MakeSectionScene({{-10.0, 1.2, 0.0}, {40.0, 1.2, 0.0}}));
  scenes.push_back(MakeSectionScene({{-10.0, 1.2, 0.0},
                                     {12.0, 1.2, 0.0},
                                     {16.0, 1.2 + 4.0 * g, 0.0},
                                     {40.0, 1.2 + 4.0 * g, 0.0}}));
  std::vector<Point3> zig;
  for (int k = 0; k <= 60; k++)
  {
    zig.push_back({-10.0 + 50.0 * k / 60.0, 1.2 + ((k % 2) ? 0.3 : 0.0), 0.0});
  }
  scenes.push_back(MakeSectionScene(zig));
  scenes.push_back(MakeSectionSceneOfItems({{{-10.0, 1.2, 0.0}, {9.0, 1.2, 0.0}},
                                            {{9.0, 1.2, 0.0}, {19.0, 1.2, 0.0}},
                                            {{19.0, 1.2, 0.0}, {40.0, 1.2, 0.0}}}));
  for (SectionScene &s : {std::ref(scenes[0]), std::ref(scenes[2]), std::ref(scenes[3])})
  {
    AddLateItem(s, kItemW, -1, {{-10.0, 2.8, 0.0}, {40.0, 2.8, 0.0}});
    AddLateItem(s, kItemBent, 1, {{-10.0, -2.7, 0.0}, {40.0, -2.7, 0.0}});
    AddLateItem(s, kItemW, -1, {{-10.0, -1.5, -1.4 - 10 * g}, {40.0, -1.5, -1.4 + 40 * g}});
    AddLateItem(s, kItemC, -1, {{-10.0, 5.0, 0.0}, {40.0, 5.0, 0.0}});
  }
  return scenes;
}

}  // namespace

TEST_CASE("IdentificationV2 spread: the section test over the ranks is the one-by-one test",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const std::vector<std::vector<Point3>> nm = {{{0.0, 1.0, 0.0}}};
    const std::vector<std::vector<ChainRun>> line = {{{kItemLine, -1, 0.0, 30.0}}};
    const std::vector<SectionScene> scenes = HandSectionScenes();
    for (std::size_t k = 0; k < scenes.size(); k++)
    {
      INFO("scene " << k);
      const SectionScene &s = scenes[k];
      const S2Sources src = BuildS2Sources(s.build, s.images);
      const SectionTest alone =
          RunSectionTest(s.claims, s.pieces, s.kept, nm, line, src, s.build.items, kP);
      const SectionTest spread_out = RunSectionTest(s.claims, s.pieces, s.kept, nm, line,
                                                    src, s.build.items, kP, &spread);
      CHECK(alone.candidates > 0);
      CheckSameSectionTest(alone, spread_out);
    }
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 spread: the section test's S2 reads in many batches are the "
          "reads in one",
          "[identificationv2][Serial][Parallel]")
{
  // RunSectionTest and its band reads at small S2 bounds, so that a pass runs in several
  // batches: at 0 every job is a batch of its own (an empty one too), at 1 every job that
  // reads (an empty one joins the one after it), at 64 KiB the jobs until their bytes reach
  // it. The callers then take the results by job number batch after batch (both passes of
  // the claims' test, the band reads), pipelined from 3 processes on: the section test of
  // the default bound, every field to the bit, with the spread and without. The last scene
  // has three section claims or more that read, in the first pass (no cut) and in the band
  // reads: there each pass runs in three batches or more at bounds 0 and 1.
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const std::vector<std::vector<Point3>> nm = {{{0.0, 1.0, 0.0}}};
    const std::vector<std::vector<ChainRun>> line = {{{kItemLine, -1, 0.0, 30.0}}};
    const std::vector<SectionScene> scenes = HandSectionScenes();
    for (std::size_t k = 0; k < scenes.size(); k++)
    {
      const SectionScene &s = scenes[k];
      const S2Sources src = BuildS2Sources(s.build, s.images);
      const SectionTest whole = RunSectionTest(s.claims, s.pieces, s.kept, nm, line, src,
                                               s.build.items, kP, &spread);
      if (k + 1 == scenes.size())
      {
        // A section claim with S2 records read a job of the first pass, one with a band a
        // job of the band reads: a batch each at bounds 0 and 1.
        std::size_t read = 0, banded = 0;
        for (std::size_t c = 0; c < whole.first.size(); c++)
        {
          const BandContent &b = whole.band[c];
          read += (whole.first[c] == -1 && !whole.items[c].empty()) ? 1 : 0;
          banded +=
              (whole.first[c] == -1 && (!b.invariant.empty() || b.varying > 0)) ? 1 : 0;
        }
        CHECK(whole.cut.cut_claims == 0);
        CHECK(read >= 3);
        CHECK(banded >= 3);
      }
      for (const std::size_t bound : {std::size_t(0), std::size_t(1), std::size_t(65536)})
      {
        INFO("scene " << k << ", S2 bound " << bound);
        CheckSameSectionTest(whole, RunSectionTest(s.claims, s.pieces, s.kept, nm, line,
                                                   src, s.build.items, kP, &spread, bound));
        CheckSameSectionTest(whole, RunSectionTest(s.claims, s.pieces, s.kept, nm, line,
                                                   src, s.build.items, kP, nullptr, bound));
      }
    }
  }
  spread.Finish();
}

namespace
{

// Hand-made chains (rows x, y in R): a notched rectangle and a 24-gon (closed), an L and
// a sawtooth (open); each chain's context: the other chains' nodes.
StatementInput HandChains()
{
  StatementInput in;
  in.chains.push_back({{0, 0, 12, 0, 12, 5, 7, 5, 7, 3.5, 5, 3.5, 5, 5, 0, 5}, true, true});
  std::vector<double> gon;
  for (int k = 0; k < 24; k++)
  {
    gon.push_back(30.0 + 6.0 * std::cos(k * 3.14159265358979323846 / 12.0));
    gon.push_back(6.0 * std::sin(k * 3.14159265358979323846 / 12.0));
  }
  in.chains.push_back({gon, true, false});
  in.chains.push_back({{-20, 0, -10, 0, -10, 9}, false, true});
  std::vector<double> saw;
  for (int k = 0; k <= 16; k++)
  {
    saw.push_back(k * 1.5), saw.push_back(-12.0 + ((k % 2) ? 1.0 : 0.0));
  }
  in.chains.push_back({saw, false, true});
  for (std::size_t c = 0; c < in.chains.size(); c++)
  {
    in.others.emplace_back();
    for (std::size_t o = 0; o < in.chains.size(); o++)
    {
      if (o != c)
      {
        const auto &P = in.chains[o].P;
        in.others.back().insert(in.others.back().end(), P.begin(), P.end());
      }
    }
  }
  return in;
}

std::string Packed(const ChainReading &r)
{
  SpreadWriter w;
  PackChainReading(w, r);
  return std::move(w.out);
}

}  // namespace

TEST_CASE("IdentificationV2 spread: a chain's reading packed and read back is the same "
          "reading to the bit",
          "[identificationv2][Serial]")
{
  const StatementInput in = HandChains();
  const std::vector<ChainReading> readings = Classify(in);
  REQUIRE(readings.size() == in.chains.size());
  for (const ChainReading &r : readings)
  {
    const std::string bytes = Packed(r);
    SpreadReader back{bytes};
    const ChainReading copy = UnpackChainReading(back);
    CHECK(back.at == bytes.size());  // every byte read, no more
    CHECK(Packed(copy) == bytes);
    // Read on the copy at every 0.1 R of the reading: the original's codes and kR.
    std::vector<double> q;
    for (int k = 0; k < 300; k++)
    {
      q.push_back(0.037 + 0.1 * k);
    }
    const Guard guard(r.guard_X);
    const PointReading a = Read(guard, r, q), b = Read(guard, copy, q);
    CHECK(a.code == b.code);
    CHECK(SameBits(a.kR, b.kR));
  }
}

TEST_CASE(
    "IdentificationV2 spread: the chains' readings and their stations' curvature over "
    "the ranks are the one-by-one ones",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const StatementInput in = HandChains();
    const std::vector<ChainReading> alone = Classify(in);
    const std::vector<ChainReading> over = Classify(in, nullptr, &spread);
    REQUIRE(over.size() == alone.size());
    std::vector<std::string> items;
    for (std::size_t c = 0; c < alone.size(); c++)
    {
      CHECK(Packed(over[c]) == Packed(alone[c]));
      items.push_back(PackStationCurvatureItem(alone[c].guard_X, alone[c],
                                               std::vector<double>{0.5, 2.25, 4.0 + c}));
    }
    const std::vector<std::string> read = spread.Run(SpreadKind::kStationCurvature, items);
    for (std::size_t c = 0; c < alone.size(); c++)
    {
      const PointReading r =
          Read(Guard(alone[c].guard_X), alone[c], std::vector<double>{0.5, 2.25, 4.0 + c});
      SpreadWriter w;
      w.PutVector(r.code), w.PutVector(r.kR);
      CHECK(read[c] == w.out);
    }
  }
  spread.Finish();
}

namespace
{

// Every member of a reading set apart from every other (a counter's next value; two
// elements in every list), so that two members of a type exchanged by the packed form
// would show in the bytes of the reading packed again.
struct Distinct
{
  int next = 1;
};
template <class T>
  requires(std::is_arithmetic_v<T> || std::is_enum_v<T>)
void Fill(T &x, Distinct &d)
{
  if constexpr (std::is_same_v<T, bool>)
  {
    x = (d.next++ % 2) == 0;
  }
  else
  {
    x = static_cast<T>(d.next++ % 100 + 1);
  }
}
void Fill(std::string &x, Distinct &d)
{
  x = "s" + std::to_string(d.next++);
}
void Fill(Core &c, Distinct &d);
void Fill(VertexGroup &g, Distinct &d);
void Fill(SharpGroup &g, Distinct &d);
void Fill(ConcRun &r, Distinct &d);
void Fill(ChordRecord &r, Distinct &d);
void Fill(SubCluster &s, Distinct &d);
void Fill(SectionPart &p, Distinct &d);
template <class T>
void Fill(std::vector<T> &v, Distinct &d);
template <class T, std::size_t N>
void Fill(std::array<T, N> &a, Distinct &d);
template <class T>
void Fill(std::optional<T> &o, Distinct &d);
template <class... T>
void FillAll(Distinct &d, T &...x)
{
  (Fill(x, d), ...);
}
template <class T>
void Fill(std::vector<T> &v, Distinct &d)
{
  v.resize(2);
  for (auto &x : v)
  {
    Fill(x, d);
  }
}
template <class T, std::size_t N>
void Fill(std::array<T, N> &a, Distinct &d)
{
  for (auto &x : a)
  {
    Fill(x, d);
  }
}
template <class T>
void Fill(std::optional<T> &o, Distinct &d)
{
  o.emplace();
  Fill(*o, d);
}
void Fill(VertexGroup &g, Distinct &d)
{
  auto &[idx, a, b, sign, soft] = g;
  FillAll(d, idx, a, b, sign, soft);
}
void Fill(SharpGroup &g, Distinct &d)
{
  auto &[lo, hi, idx, sign, peak, tot, F_pk, F_tot] = g;
  FillAll(d, lo, hi, idx, sign, peak, tot, F_pk, F_tot);
}
void Fill(ConcRun &r, Distinct &d)
{
  auto &[cores, full, i0, i1, gaps_c, F_cores, F_gaps, jn_in, jn_out] = r;
  FillAll(d, cores, full, i0, i1, gaps_c, F_cores, F_gaps, jn_in, jn_out);
}
void Fill(ChordRecord &r, Distinct &d)
{
  auto &[sag, b, joint] = r;
  FillAll(d, sag, b, joint);
}
void Fill(SubCluster &s, Distinct &d)
{
  auto &[a, b, kind, theta, L, mix, cen, cmax, jnear, mnear, n_hull, F_theta, F_mix, F_cmax,
         F_L] = s;
  FillAll(d, a, b, kind, theta, L, mix, cen, cmax, jnear, mnear, n_hull, F_theta, F_mix,
          F_cmax, F_L);
}
void Fill(Core &c, Distinct &d)
{
  auto &[a, b, cmax] = c;
  FillAll(d, a, b, cmax);
}
void Fill(SectionPart &p, Distinct &d)
{
  auto &[lo, hi, ys, weights] = p;
  FillAll(d, lo, hi, ys, weights);
}

}  // namespace

TEST_CASE(
    "IdentificationV2 spread: a reading whose every member is set apart, packed and read "
    "back, is the same reading to the bit",
    "[identificationv2][Serial]")
{
  ChainReading r;
  Distinct d;
  auto &[null, m_in, P, s, c, T, phi, closed, keep_map, folds, short_chords, Fi, Fo, Fn, st,
         groups, gV, PhiV, FPhiV, iso, chain_pts, vband_pts, chain_g, hulls, isV, isV_rec,
         phiD, wA, C, F_C, F_Cmax, hi, lo, runs, record_c, record] = r.atoms;
  FillAll(d, null, m_in, P, s, c, T, phi, closed, keep_map, folds, short_chords, Fi, Fo, Fn,
          st, groups, gV, PhiV, FPhiV, iso, chain_pts, vband_pts, chain_g, hulls, isV,
          isV_rec, phiD, wA, C, F_C, F_Cmax, hi, lo, runs, record_c, record);
  r.clusters.resize(2);
  for (Member &m : r.clusters)
  {
    auto &[a, b, open_end, cls, why, subs, ts, tt, kap, dev, tail, b_dev, b_dev_type, theta,
           L, ctx, n_merged, mnear, near, ring] = m;
    FillAll(d, a, b, open_end, cls, why, subs, ts, tt, kap, dev, tail, b_dev, b_dev_type,
            theta, L, ctx, n_merged, mnear, near, ring);
  }
  auto &[periodic, periodic_a, parts, own_total, fallback] = r.ks;
  FillAll(d, periodic, periodic_a, parts, own_total, fallback);
  FillAll(d, r.cells, r.n_closing, r.loop_window, r.loop_band, r.cons, r.metal_left,
          r.guard_X);
  // The statement's parameters too; their texts stay the constants' (they go as text).
  auto &[ell, ell_S, ell_L, c_hi, c_lo, band, g_merge, L_max, Theta_max, mix_max, P_c, D,
         rec_cap, S_chord, tau_id, g_join, n_sub_max, L_cap, Theta_merge, phi_corner, ell_V,
         dev_max, sigma_stable, rec_lo, coarse_reach, s_dev, g_strong, vtx_reach,
         joint_on_arc, phi_vertex, d_chain, node_max, s_dev_type, closing, sec_density,
         cell, st_uniform, tail] = r.p;
  FillAll(d, ell, ell_S, ell_L, c_hi, c_lo, band, g_merge, L_max, Theta_max, mix_max, P_c,
          D, rec_cap, S_chord, tau_id, g_join, n_sub_max, L_cap, Theta_merge, phi_corner,
          ell_V, dev_max, sigma_stable, rec_lo, coarse_reach, s_dev, g_strong, vtx_reach,
          joint_on_arc, phi_vertex, d_chain, node_max, s_dev_type, closing, cell,
          st_uniform);
  for (TailRow &row : tail)
  {
    FillAll(d, row.length, row.angle, row.convex);
  }
  CHECK(sec_density == kStatementDefaults.sec_density);
  const std::string bytes = Packed(r);
  SpreadReader back{bytes};
  const ChainReading copy = UnpackChainReading(back);
  CHECK(back.at == bytes.size());  // every byte read, no more
  CHECK(Packed(copy) == bytes);    // every member back in its place
  CHECK(copy.atoms.groups.at(1).a != copy.atoms.groups.at(1).b);
}

TEST_CASE("IdentificationV2 spread: a reading's statement parameters go by value, without "
          "their padding bytes or an address of the process",
          "[identificationv2][Serial]")
{
  const std::vector<ChainReading> readings = Classify(HandChains());
  REQUIRE(!readings.empty());
  const ChainReading &a = readings[0];
  // The padding bytes after n_sub_max set apart: the packed bytes do not change.
  ChainReading b = a;
  const std::size_t pad0 = offsetof(StatementDefaults, n_sub_max) + sizeof(int),
                    pad1 = offsetof(StatementDefaults, L_cap);
  REQUIRE(pad1 > pad0);
  auto *rep = reinterpret_cast<unsigned char *>(&b.p);
  for (std::size_t k = pad0; k < pad1; k++)
  {
    rep[k] = static_cast<unsigned char>(~rep[k]);
  }
  const std::string bytes = Packed(a);
  CHECK(Packed(b) == bytes);
  // The texts go as text: no address of theirs is in the bytes, and each is read back as
  // this process's constant.
  std::vector<std::string_view> texts = {a.p.sec_density};
  for (const TailRow &row : a.p.tail)
  {
    texts.push_back(row.name);
  }
  for (const std::string_view text : texts)
  {
    const auto at = reinterpret_cast<std::uintptr_t>(text.data());
    CHECK(bytes.find(std::string(reinterpret_cast<const char *>(&at), sizeof(at))) ==
          std::string::npos);
  }
  SpreadReader back{bytes};
  const ChainReading copy = UnpackChainReading(back);
  CHECK(copy.p.sec_density.data() == kStatementDefaults.sec_density.data());
  for (std::size_t i = 0; i < copy.p.tail.size(); i++)
  {
    CHECK(copy.p.tail[i].name.data() == kStatementDefaults.tail[i].name.data());
  }
  // A text that is not the statement's constant is not read back (a kernel's failure).
  ChainReading other = a;
  other.p.sec_density = "an other density";
  const std::string other_bytes = Packed(other);
  SpreadReader in{other_bytes};
  CHECK_THROWS_AS(UnpackChainReading(in), std::runtime_error);
}

// The fillets' arc-length table, which every rank builds at once before the edges' folds
// (identificationv2.cpp), is the root's to the bit on every rank: a chain read on any rank
// reads the same table.
TEST_CASE("IdentificationV2 spread: every rank's arc-length table is the root's to the bit",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const stageb::ArcLengthTable &t = stageb::ArcLengths();
  std::array<double, 2 * std::tuple_size_v<decltype(t.LA)>> mine{};
  std::copy(t.LA.begin(), t.LA.end(), mine.begin());
  std::copy(t.LR.begin(), t.LR.end(), mine.begin() + t.LA.size());
  auto root = mine;
  MPI_Bcast(root.data(), static_cast<int>(root.size()), MPI_DOUBLE, 0, comm);
  CHECK(std::memcmp(root.data(), mine.data(), sizeof(mine)) == 0);
  CHECK((t.LA[0] == 0.0 && t.LA.back() > t.LA[1]));
}

// An MPI error in a block's messages ends the job with its line, instead of leaving the
// root and a rank out of step. The run's communicator returns MPI errors to the caller
// (PETSc sets MPI_ERRORS_RETURN on it), as this case's copy of it does. Run only by its
// ctest entry failfast-SpreadMpiErrorAbortsAllRanks (PALACE_TEST_SPREAD_MPI_ERROR=1,
// passing on the abort line within its timeout); in a sweep it is skipped.
TEST_CASE("IdentificationV2 spread: an MPI error in a block's messages ends the job",
          "[identificationv2][Parallel]")
{
  const char *enabled = std::getenv("PALACE_TEST_SPREAD_MPI_ERROR");
  if (!enabled || std::string_view(enabled) != "1" || Mpi::Size(Mpi::World()) < 2)
  {
    SKIP("Set PALACE_TEST_SPREAD_MPI_ERROR=1 on 2 or more ranks (the job must abort)");
  }
  MPI_Comm comm;
  MPI_Comm_dup(Mpi::World(), &comm);
  MPI_Comm_set_errhandler(comm, MPI_ERRORS_RETURN);
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    // One value more than a block's head: rank 1's receive of the head is truncated.
    const std::array<std::int64_t, 3> wrong = {1, 0, 0};
    MPI_Send(wrong.data(), 3, MPI_INT64_T, 1, kRootSpreadTag, comm);
  }
  spread.Finish();
  Mpi::Barrier(comm);
  FAIL("An MPI error in the spread's messages did not end the job!");
}
