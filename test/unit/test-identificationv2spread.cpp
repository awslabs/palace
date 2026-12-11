// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the root's spread (identificationv2spread.hpp): its results in the
// items' order at any rank count, a kernel's failure told once every reply is in, and each
// stage that uses it against its one-by-one form, by the bytes, on hand-made scenes. Run at
// 1, 2 and 8 ranks: every rank opens the spread; the root alone calls the stages.

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <random>
#include <string>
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
  w.Put(p), w.Put<double>(3.0);
  for (const int m : {3, 9})  // the station grid, then the sample grid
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
    const double g = 2.0 * kP.gamma_max;
    std::vector<SectionScene> scenes;
    scenes.push_back(MakeSectionScene({{-10.0, 1.2, 0.0}, {40.0, 1.2, 0.0}}));
    // A C item rising at 2 gamma_max: a taper cut, its rests read again.
    scenes.push_back(MakeSectionScene({{-10.0, 1.2, 0.0},
                                       {12.0, 1.2, 0.0},
                                       {16.0, 1.2 + 4.0 * g, 0.0},
                                       {40.0, 1.2 + 4.0 * g, 0.0}}));
    // A zigzag C item (many segments read), then items the band's contents read.
    std::vector<Point3> zig;
    for (int k = 0; k <= 60; k++)
    {
      zig.push_back({-10.0 + 50.0 * k / 60.0, 1.2 + ((k % 2) ? 0.3 : 0.0), 0.0});
    }
    scenes.push_back(MakeSectionScene(zig));
    for (SectionScene &s : {std::ref(scenes[0]), std::ref(scenes[2])})
    {
      AddLateItem(s, kItemW, -1, {{-10.0, 2.8, 0.0}, {40.0, 2.8, 0.0}});
      AddLateItem(s, kItemBent, 1, {{-10.0, -2.7, 0.0}, {40.0, -2.7, 0.0}});
      AddLateItem(s, kItemW, -1,
                  {{-10.0, -1.5, -1.4 - 10 * g}, {40.0, -1.5, -1.4 + 40 * g}});
      AddLateItem(s, kItemC, -1, {{-10.0, 5.0, 0.0}, {40.0, 5.0, 0.0}});
    }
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
