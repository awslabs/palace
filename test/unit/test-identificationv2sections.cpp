// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2sections.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// A hand kept polyline through the points x in walk order (a loop without its first point
// repeated): s from 0 at x[0], one value more than x on a loop.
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

// R = 1, D = 1 + sqrt 2, tau_id 1e-12, gamma_max = sqrt(5e-3), r_o 0, tau 0.1, a_drive 3
// (K1, K3, K5, K6, K19, K12).
const S2Params kP = {1.0, 1.0 + std::sqrt(2.0), 1e-12, std::sqrt(5e-3), 0.0, 0.1, 3.0};

// Segments read whole (another chain's item).
S2Segments Whole(const std::vector<std::array<Point3, 2>> &ab)
{
  S2Segments s;
  for (const auto &[a, b] : ab)
  {
    s.a.push_back(a);
    s.b.push_back(b);
    s.lo.push_back(0.0);
    s.hi.push_back(std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]));
  }
  return s;
}

void CheckPoint(const Point3 &x, const Point3 &y)
{
  for (int k = 0; k < 3; k++)
  {
    CHECK(std::abs(x[k] - y[k]) <= 1e-12);
  }
}

}  // namespace

TEST_CASE("IdentificationV2 sections: the own line, its frame and the chain's one grid",
          "[identificationv2][Serial]")
{
  // An L: (0, 0) -> (10, 0) -> (10, 10); the metal +y on the first leg, -x on the second.
  const KeptPolyline L =
      Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}}, false);
  const OwnLine own = OwnLineOf(L, {{0.0, 1.0, 0.0}, {-1.0, 0.0, 0.0}}, 1.0);
  CheckPoint(own.At(5.0), {5.0, 0.0, 0.0});
  CheckPoint(own.At(-1.0), {0.0, 0.0, 0.0});  // clipped: the end's reading extended
  CheckPoint(own.At(25.0), {10.0, 10.0, 0.0});
  CheckPoint(own.At(12.5), {10.0, 2.5, 0.0});
  const auto f = own.Frame(5.0);
  CheckPoint(f[0], {1.0, 0.0, 0.0});
  CheckPoint(f[1], {0.0, 1.0, 0.0});
  CheckPoint(f[2], {0.0, 0.0, 1.0});
  // At the corner the secant (9.75, 0) -> (10, 0.25) and the segment STARTING there.
  const double r = 1.0 / std::sqrt(2.0);
  const auto c = own.Frame(10.0);
  CheckPoint(c[0], {r, r, 0.0});
  CheckPoint(c[1], {-r, r, 0.0});
  CheckPoint(c[2], {0.0, 0.0, 1.0});
  CheckPoint(own.Frame(-3.0)[0], {1.0, 0.0, 0.0});  // an open end: the secant clipped
  // A square loop of side 4: modulo 16.
  const KeptPolyline Q =
      Polyline({{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}, {0.0, 4.0, 0.0}}, true);
  const OwnLine sq = OwnLineOf(Q, std::vector<Point3>(4, {0.0, 0.0, 1.0}), 1.0);
  CheckPoint(sq.At(-1.0), {0.0, 1.0, 0.0});
  CheckPoint(sq.At(17.0), {1.0, 0.0, 0.0});
  // The grid: open chains beyond their ends too; a loop per period, k step < L.
  const std::vector<double> g = ChainGrid(L, -1.2, 1.1, 0.5);
  CHECK(g == std::vector<double>{-1.0, -0.5, 0.0, 0.5, 1.0});
  CHECK(ChainGrid(Q, 14.0, 20.0, 3.0) == std::vector<double>{15.0, 16.0, 19.0});
  CHECK(ChainGrid(Q, 0.0, 16.0, 16.0) == std::vector<double>{0.0, 16.0});
  CHECK(ChainGrid(L, 1.0 - 1e-10, 1.0, 0.5) == std::vector<double>{1.0});  // the tie
}

TEST_CASE("IdentificationV2 sections: the nearest crossing by the sign test and its ties",
          "[identificationv2][Serial]")
{
  // The own line along x, metal +y: at q = 5 the plane x = 5, d = (y, z).
  const KeptPolyline L = Polyline({{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}}, false);
  const OwnLine own = OwnLineOf(L, {{0.0, 1.0, 0.0}}, 1.0);
  const auto at5 = [&](const S2Segments &s)
  { return NearestCrossing(own, 5.0, s, 2.0, 1e-12); };
  auto x = at5(Whole({{{{4.0, 1.5, 0.0}, {6.0, 1.5, 0.0}}}}));  // a parallel line
  CHECK((x.found && !x.tie && x.d == std::array{1.5, 0.0}));
  x = at5(Whole({{{{5.0, -1.0, 0.5}, {5.0, 3.0, 0.5}}}}));  // in the plane: its two ends
  CHECK((x.found && x.d == std::array{-1.0, 0.5}));
  x = at5(Whole({{{{5.0, 0.5, 0.0}, {7.0, 0.5, 0.0}}}}));  // one end on the plane
  CHECK((x.found && x.d == std::array{0.5, 0.0}));
  CHECK(!at5(Whole({{{{4.0, 0.0, 0.0}, {6.0, 0.0, 0.0}}}})).found);  // at x(q) itself
  CHECK(!at5(Whole({{{{4.0, 2.5, 0.0}, {6.0, 2.5, 0.0}}}})).found);  // beyond the reach
  CHECK(!at5(Whole({{{{6.0, 1.0, 0.0}, {8.0, 1.0, 0.0}}}})).found);  // one side only
  S2Segments part = Whole({{{{4.0, 1.0, 0.0}, {6.0, 1.0, 0.0}}}});
  part.hi[0] = 0.5;  // the part [0, 0.5] of a crossing at length 1
  CHECK(!at5(part).found);
  // Ties within tau_id, in either order: the larger height, then the larger d_nm.
  const std::array<Point3, 2> up = {{{4.0, 0.0, 1.0}, {6.0, 0.0, 1.0}}},
                              dn = {{{4.0, 0.0, -1.0}, {6.0, 0.0, -1.0}}},
                              in = {{{4.0, 1.0, 0.0}, {6.0, 1.0, 0.0}}},
                              out = {{{4.0, -1.0, 0.0}, {6.0, -1.0, 0.0}}};
  for (const auto &pair : {std::vector{up, dn}, std::vector{dn, up}})
  {
    x = at5(Whole(pair));
    CHECK((x.found && x.tie && x.d == std::array{0.0, 1.0}));
  }
  for (const auto &pair : {std::vector{in, out}, std::vector{out, in}})
  {
    x = at5(Whole(pair));
    CHECK((x.found && x.tie && x.d == std::array{1.0, 0.0}));
  }
  // The smaller |d_nm| wins a distance tie; a nearer crossing wins outright.
  const double h = 1.0 / std::sqrt(2.0);
  const std::array<Point3, 2> diag = {{{4.0, h, h}, {6.0, h, h}}};
  x = at5(Whole({diag, up}));
  CHECK((x.found && x.tie && x.d == std::array{0.0, 1.0}));
  x = at5(Whole({{{{4.0, 0.9, 0.0}, {6.0, 0.9, 0.0}}}, up}));
  CHECK((x.found && !x.tie && x.d == std::array{0.9, 0.0}));
}

TEST_CASE("IdentificationV2 sections: the station reading of parallel and tapering lines",
          "[identificationv2][Serial]")
{
  // The own line x = s - 20 (metal +y); the claim [25, 35] (x in [5, 15]); a line y = 1.2 +
  // g (x - 10) crosses every sample's plane within D: d_S linear, gamma = g.
  const KeptPolyline L = Polyline({{-20.0, 0.0, 0.0}, {40.0, 0.0, 0.0}}, false);
  const OwnLine own = OwnLineOf(L, {{0.0, 1.0, 0.0}}, 1.0);
  const double gmax = kP.gamma_max;
  const auto read = [&](double g)
  {
    return ReadStations(
        own, Whole({{{{-10.0, 1.2 - 20.0 * g, 0.0}, {30.0, 1.2 + 20.0 * g, 0.0}}}}), 25.0,
        35.0, false, kP.D, kP);
  };
  // 0.85 and 1.15 gamma_max: 15 % off, outside the S-TAPER band of 10 % (K9; the code
  // review's MAJOR-2: a band of 30 % would flag them).
  for (const double g :
       {0.0, 0.85 * gmax, 0.95 * gmax, 1.05 * gmax, 1.15 * gmax, 1.5 * gmax})
  {
    const S2StationReading r = read(g);
    REQUIRE(r.station.size() == 81);  // the ends and every R / 8 between
    CHECK(r.station.front() == 25.0);
    CHECK(r.station.back() == 35.0);
    const bool band = std::abs(g - gmax) <= 0.1 * gmax;
    for (std::size_t j = 0; j < r.station.size(); j++)
    {
      CHECK(std::abs(r.gamma[j] - g) <= 1e-9);
      CHECK(r.verdict[j] == ((g <= gmax) ? 'S' : 'T'));
      CHECK(static_cast<bool>(r.band[j]) == band);
      CHECK(std::abs(r.d_s[j][0] - (1.2 + g * (r.station[j] - 30.0))) <= 1e-9);
      CHECK(std::abs(r.d_s[j][1]) <= 1e-12);
    }
  }
  // A C item from x = 3 on: the sample before x = 3 is where it enters the reach; the
  // stations within h_K = 2 sqrt 2 of it (s <= 25.797) are banded; gamma 0 everywhere.
  const S2StationReading c = ReadStations(
      own, Whole({{{{3.0, 1.2, 0.0}, {50.0, 1.2, 0.0}}}}), 25.0, 35.0, false, kP.D, kP);
  for (std::size_t j = 0; j < c.station.size(); j++)
  {
    CHECK(c.verdict[j] == 'S');
    CHECK(static_cast<bool>(c.band[j]) == (j < 7));
  }
  // A whole loop reads one period from its canonical node, every R / 8 below lo + L -
  // tau_id.
  const KeptPolyline Q =
      Polyline({{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}, {0.0, 4.0, 0.0}}, true);
  const OwnLine sq = OwnLineOf(Q, std::vector<Point3>(4, {0.0, 0.0, 1.0}), 1.0);
  const S2StationReading w = ReadStations(sq, Whole({}), 0.0, 16.0, true, kP.D, kP);
  REQUIRE(w.station.size() == 128);
  CHECK((w.station.front() == 0.0 && w.station.back() == 15.875));
  CHECK(std::all_of(w.verdict.begin(), w.verdict.end(), [](char v) { return v == '-'; }));
}

TEST_CASE("IdentificationV2 sections: K2's parts of the own chain and the claim's reading",
          "[identificationv2][Serial]")
{
  // A U, open: (0, 0) -> (20, 0) -> (20, 1.5) -> (0, 1.5), one LINE item over its kept
  // segments, and a C item (2, -1) -> (18, -1) beyond the first leg. The claim [2, 12] on
  // the first leg: its window [0, 12 + D] (the open end; the ball's exit) leaves of the
  // own item the first leg beyond 12 + D, the bend and the far leg.
  const KeptPolyline U = Polyline(
      {{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}, {20.0, 1.5, 0.0}, {0.0, 1.5, 0.0}}, false);
  const OwnLine own =
      OwnLineOf(U, {{0.0, -1.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}, 1.0);
  ItemBuild b;
  b.items.kind = {kItemLine, kItemC};
  b.item_chain = {0, -1};
  b.item_index = {0, -1};
  for (std::size_t k = 0; k < 3; k++)
  {
    b.items.seg_a.push_back(U.x[k]);
    b.items.seg_b.push_back(U.x[k + 1]);
    b.items.seg_item.push_back(0);
    b.seg_u0.push_back(U.s[k]);
    b.seg_u1.push_back(U.s[k + 1]);
  }
  b.items.seg_a.push_back({2.0, -1.0, 0.0});
  b.items.seg_b.push_back({18.0, -1.0, 0.0});
  b.items.seg_item.push_back(1);
  b.seg_u0.push_back(std::numeric_limits<double>::quiet_NaN());
  b.seg_u1.push_back(std::numeric_limits<double>::quiet_NaN());
  const S2Sources src = BuildS2Sources(b, ImageSet{});
  CHECK((src.kind == std::vector<std::uint8_t>{kItemLine, kItemC} &&
         src.ptr == std::vector<std::int64_t>{0, 3, 4}));
  const S2Segments own_parts =
      ItemSegmentsForClaim(src, 0, 0, 2.0, 12.0, U, kP.D, kP.tau_id);
  REQUIRE(own_parts.a.size() == 3);
  CHECK(std::abs(own_parts.lo[0] - (12.0 + kP.D)) <= 1e-12);
  CHECK((own_parts.hi[0] == 20.0 && own_parts.lo[1] == 0.0 && own_parts.hi[2] == 20.0));
  CHECK(ItemSegmentsForClaim(src, 0, 1, 2.0, 12.0, U, kP.D, kP.tau_id).lo[0] == 0.0);
  // The reading: the far leg at d = (-1.5, 0) (n_m = -y, n_z = -z), the C at (1, 0).
  const std::vector<std::int32_t> context = {0, 1};
  const S2ClaimReading r = ReadClaimS2(own, 0, 2.0, 12.0, context, src, kP.D, kP);
  REQUIRE(r.items.size() == 2);
  CHECK((r.items[0].seen && r.items[0].ok && r.items[0].kind == kItemLine));
  CHECK((std::abs(r.items[0].off[0] + 1.5) <= 1e-12 &&
         std::abs(r.items[0].span[0]) <= 1e-12));
  CHECK((r.items[1].seen && std::abs(r.items[1].off[0] - 1.0) <= 1e-12));
  CHECK(r.station.size() == 81);
  CHECK(std::none_of(r.taper.begin(), r.taper.end(), [](std::uint8_t t) { return t; }));
}

namespace
{

// A hand scene for the cut: the chain (0, 0) -> (30, 0) in one kept segment (its LINE item
// 0, one LINE run, metal +y) and a C item (item 1) through the points c (its segments
// follow the own one); K3's rows within D; the sweep's claims.
struct CutScene
{
  std::vector<KeptPolyline> kept;
  std::vector<GammaPiece> pieces;
  ItemBuild build;
  ContextIntervals intervals;
  ImageSet images;
  ClaimSweep claims;
};
CutScene MakeCutScene(const std::vector<Point3> &c)
{
  CutScene h;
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

// An item added to a scene after its sweep (so in no context): its kind, chain (a LINE /
// BENT's, its run 0; -1 else) and polyline.
void AddLateItem(CutScene &h, std::uint8_t kind, std::int32_t chain,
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

}  // namespace

TEST_CASE("IdentificationV2 sections: the taper plan and the cut on hand stations",
          "[identificationv2][Serial]")
{
  const double h = 2.0 * std::sqrt(2.0);  // h_K at R = 1
  // Stations 0..10: 'T' at 3, 4 (a LINE) and at 9 (a C): one joined piece, reason CUT.
  S2ClaimReading r;
  for (int j = 0; j <= 10; j++)
  {
    const bool T = j == 3 || j == 4 || j == 9;
    r.station.push_back(j);
    r.taper.push_back(T);
    r.taper_kinds.push_back(
        T ? static_cast<std::uint8_t>(1u << ((j == 9) ? kItemC : kItemLine)) : 0);
  }
  auto plan = TaperPlan(r, 0.0, 10.0, kP);
  REQUIRE(plan.size() == 1);
  CHECK((std::abs(plan[0].a - (3.0 - h)) <= 1e-12 && plan[0].b == 10.0));
  CHECK(plan[0].reason == kReasonCut);
  // One 'T' station read by a DIEL item only: FACE; an F: METAL3D; the snap within tau_id.
  for (const auto &[kind, reason] :
       {std::pair{kItemDiel, kReasonFace}, {kItemF, kReasonMetal3D}})
  {
    std::fill(r.taper.begin(), r.taper.end(), 0);
    std::fill(r.taper_kinds.begin(), r.taper_kinds.end(), 0);
    r.taper[5] = 1;
    r.taper_kinds[5] = static_cast<std::uint8_t>(1u << kind);
    plan = TaperPlan(r, 5.0 - h - 5e-13, 10.0, kP);
    REQUIRE(plan.size() == 1);
    CHECK((plan[0].a == 5.0 - h - 5e-13 && std::abs(plan[0].b - (5.0 + h)) <= 1e-12));
    CHECK(plan[0].reason == reason);
  }
  // The cut of the one claim [0, 30] of a straight C item at y = 1.2.
  const CutScene s = MakeCutScene({{-10.0, 1.2, 0.0}, {40.0, 1.2, 0.0}});
  REQUIRE((s.claims.t0 == std::vector<double>{0.0} &&
           s.claims.t1 == std::vector<double>{30.0}));
  TaperCut cut = CutTapers(s.claims, s.pieces, s.kept, {{{10.0, 14.0, kReasonTaper}}}, kP);
  CHECK((cut.claims.t0 == std::vector<double>{0.0, 10.0, 14.0} && cut.parent.size() == 3));
  CHECK(cut.piece == std::vector<std::int8_t>{kCutRest, kReasonTaper, kCutRest});
  CHECK(cut.s_taper == std::vector<std::uint8_t>{1, 1, 1});
  CHECK((cut.cut_claims == 1 && cut.taper_pieces == 1 && cut.rests == 2 &&
         cut.short_rests == 0));
  cut = CutTapers(s.claims, s.pieces, s.kept,
                  {{{0.0, 4.0, kReasonCut}, {27.0, 30.0, kReasonTaper}}}, kP);
  CHECK(cut.piece == std::vector<std::int8_t>{kReasonCut, kCutRest, kReasonTaper});
  CHECK(cut.s_taper == std::vector<std::uint8_t>{0, 1, 1});
  cut = CutTapers(s.claims, s.pieces, s.kept, {{{3.0, 26.0, kReasonTaper}}}, kP);
  CHECK((cut.short_rests == 2 && std::abs(cut.short_rest_length - 7.0) <= 1e-12));
  cut = CutTapers(s.claims, s.pieces, s.kept, {{}}, kP);
  CHECK((cut.piece == std::vector<std::int8_t>{kCutNone} && cut.s_taper[0] == 0));
}

TEST_CASE(
    "IdentificationV2 sections: a C item rising at 2 gamma_max is cut out of its claim",
    "[identificationv2][Serial]")
{
  // The C item y = 1.2, rising at 2 gamma_max over x in [12, 16], then level: its 'T'
  // stations lie inside [12, 16]; one piece of reason CUT, the rests sections with S_TAPER.
  const double g = 2.0 * kP.gamma_max, h = 2.0 * std::sqrt(2.0);
  const CutScene s = MakeCutScene({{-10.0, 1.2, 0.0},
                                   {12.0, 1.2, 0.0},
                                   {16.0, 1.2 + 4.0 * g, 0.0},
                                   {40.0, 1.2 + 4.0 * g, 0.0}});
  REQUIRE(s.claims.t0.size() == 1);
  const OwnLine own = OwnLineOf(s.kept[0], {{0.0, 1.0, 0.0}}, 1.0);
  const S2Sources src = BuildS2Sources(s.build, s.images);
  const std::vector<std::int32_t> context(
      s.claims.context_ids.begin() + s.claims.context_ptr[s.claims.context[0]],
      s.claims.context_ids.begin() + s.claims.context_ptr[s.claims.context[0] + 1]);
  REQUIRE(context == std::vector<std::int32_t>{1});
  const S2ClaimReading r = ReadClaimS2(own, 0, 0.0, 30.0, context, src, kP.D, kP);
  std::vector<double> T;
  for (std::size_t j = 0; j < r.station.size(); j++)
  {
    if (r.taper[j])
    {
      T.push_back(r.station[j]);
      CHECK(r.taper_kinds[j] == (1u << kItemC));
    }
  }
  REQUIRE(!T.empty());
  CHECK((T.front() >= 12.0 && T.back() <= 16.0 &&
         T.size() == (T.back() - T.front()) * 8 + 1));
  // The kernel's tails beyond the ramp's half-width: the largest gamma is 0.990 g.
  CHECK((!r.items[0].ok && r.items[0].gamma > 0.98 * g && r.items[0].gamma <= g));
  const std::vector<TaperPiece> plan = TaperPlan(r, 0.0, 30.0, kP);
  REQUIRE(plan.size() == 1);
  CHECK((plan[0].a == T.front() - h && plan[0].b == T.back() + h &&
         plan[0].reason == kReasonCut));
  const TaperCut cut = CutTapers(s.claims, s.pieces, s.kept, {plan}, kP);
  CHECK(cut.claims.t0 == std::vector<double>{0.0, plan[0].a, plan[0].b});
  CHECK(cut.piece == std::vector<std::int8_t>{kCutRest, kReasonCut, kCutRest});
  CHECK(cut.s_taper == std::vector<std::uint8_t>{1, 0, 1});
  CHECK(cut.parent == std::vector<std::int64_t>{0, 0, 0});
}

TEST_CASE(
    "IdentificationV2 sections: the face test's grid and the face test on hand planes",
    "[identificationv2][Serial]")
{
  // Two kept segments of 1 and 0.3 at R = 1: 8 + 3 points and the end node; trapezoidal.
  const FaceGrid g =
      FaceGridOf(Polyline({{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.3, 0.0, 0.0}}, false), 1.0);
  REQUIRE(g.s.size() == 12);
  CHECK((g.s[1] == 0.125 && std::abs(g.s[9] - 1.1) <= 1e-15 && g.s[11] == 1.3));
  CHECK((g.w[0] == 0.0625 && g.w[4] == 0.125 && std::abs(g.w[8] - 0.1125) <= 1e-15));
  CHECK((std::abs(g.w[10] - 0.1) <= 1e-15 && std::abs(g.w[11] - 0.05) <= 1e-15));
  const FaceGrid q = FaceGridOf(
      Polyline({{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}, {0.0, 4.0, 0.0}}, true),
      1.0);
  CHECK((q.s.size() == 128 &&
         std::all_of(q.w.begin(), q.w.end(), [](double w) { return w == 0.125; })));
  // The own line along x on [0, 30], the claim [10, 20], r_o = sqrt 2: a plane parallel to
  // it passes; one whose height changes along it at 3 gamma_max fails, at gamma_max / 4
  // passes; a whole loop under a parallel plane passes.
  S2Params p = kP;
  p.r_o = std::sqrt(2.0);
  const FaceGrid line =
      FaceGridOf(Polyline({{0.0, 0.0, 0.0}, {30.0, 0.0, 0.0}}, false), 1.0);
  const auto tilted = [](double slope)
  {
    const double n = std::hypot(slope, 1.0);
    return Point3{-slope / n, 0.0, 1.0 / n};
  };
  const Point3 P0 = {0.0, 0.0, -1.0};
  CHECK(FaceTestPasses(line, 10.0, 20.0, P0, {0.0, 0.0, 1.0}, p));
  const double s3 = 3.0 * p.gamma_max / std::sqrt(1.0 - 9.0 * p.gamma_max * p.gamma_max);
  CHECK(!FaceTestPasses(line, 10.0, 20.0, P0, tilted(s3), p));
  CHECK(FaceTestPasses(line, 10.0, 20.0, P0, tilted(0.25 * p.gamma_max), p));
  CHECK(FaceTestPasses(q, -3.0, 13.0, P0, {0.0, 0.0, 1.0}, p));
  CHECK(FaceTestPasses(line, 40.0, 50.0, P0, tilted(s3), p));  // no point: not read
}

TEST_CASE("IdentificationV2 sections: the other reasons of a claim on hand contexts",
          "[identificationv2][Serial]")
{
  // Items LINE, BENT, END, TRUNC, MFACE, DFACE, C and an image of the BENT (id 7).
  S2Sources src;
  src.n_items = 7;
  src.kind = {kItemLine,  kItemBent,  kItemEnd, kItemTrunc,
              kItemMFace, kItemDFace, kItemC,   kItemBent};
  ItemSet items;
  const double t = std::sqrt(0.5);
  items.plane_p0.assign(7, {0.0, 0.0, -1.0});
  items.plane_n = {{}, {}, {}, {}, {0.0, 0.0, 1.0}, {-t, 0.0, t}, {}};
  S2Params p = kP;
  p.r_o = std::sqrt(2.0);
  const FaceGrid g = FaceGridOf(Polyline({{0.0, 0.0, 0.0}, {30.0, 0.0, 0.0}}, false), 1.0);
  const auto reasons = [&](std::uint8_t run, std::vector<std::int32_t> ctx)
  { return OtherReasons(run, ctx, src, items, g, 10.0, 20.0, p); };
  const auto bit = [](int r) { return 1u << r; };
  CHECK(reasons(kItemLine, {0, 6}) == 0);
  CHECK(reasons(kItemBent, {}) == bit(kReasonBent));
  CHECK(reasons(kItemLine, {2}) == bit(kReasonBent));
  CHECK(reasons(kItemLine, {1}) == bit(kReasonTurnNeighbour));
  CHECK(reasons(kItemLine, {7}) == bit(kReasonTurnNeighbour));
  CHECK(reasons(kItemLine, {3}) == bit(kReasonCut));
  CHECK(reasons(kItemLine, {4}) == 0);                 // a metal face parallel to the line
  CHECK(reasons(kItemLine, {5}) == bit(kReasonFace));  // a dielectric face at 45 degrees
  items.plane_n[4] = items.plane_n[5];
  CHECK(reasons(kItemBent, {4, 5, 3}) ==
        (bit(kReasonMetal3D) | bit(kReasonFace) | bit(kReasonCut) | bit(kReasonBent)));
}

TEST_CASE("IdentificationV2 sections: the section test's two passes on hand scenes",
          "[identificationv2][Serial]")
{
  const double g = 2.0 * kP.gamma_max;
  const std::vector<std::vector<Point3>> nm = {{{0.0, 1.0, 0.0}}};
  const std::vector<std::vector<ChainRun>> line = {{{kItemLine, -1, 0.0, 30.0}}},
                                           bent = {{{kItemBent, 0, 0.0, 30.0}}};
  // A level C item: one section claim, no band, its C record kept.
  const CutScene a = MakeCutScene({{-10.0, 1.2, 0.0}, {40.0, 1.2, 0.0}});
  const S2Sources sa = BuildS2Sources(a.build, a.images);
  SectionTest t =
      RunSectionTest(a.claims, a.pieces, a.kept, nm, line, sa, a.build.items, kP);
  CHECK((t.reasons == std::vector<std::uint16_t>{0} &&
         t.first == std::vector<std::int8_t>{-1}));
  CHECK((t.flags == std::vector<std::uint8_t>{0} && t.candidates == 1));
  REQUIRE(t.items[0].size() == 1);
  CHECK((t.items[0][0].item == 1 && std::abs(t.items[0][0].off[0] - 1.2) <= 1e-12));
  // Its run BENT: non-section, no S2 read.
  t = RunSectionTest(a.claims, a.pieces, a.kept, nm, bent, sa, a.build.items, kP);
  CHECK((t.reasons == std::vector<std::uint16_t>{1u << kReasonBent} &&
         t.first[0] == kReasonBent));
  CHECK((t.candidates == 0 && t.items[0].empty()));
  // The C item rising at 2 gamma_max: cut; the rests sections with S_TAPER and records,
  // the piece CUT; the rests read again (3 readings).
  const CutScene b = MakeCutScene({{-10.0, 1.2, 0.0},
                                   {12.0, 1.2, 0.0},
                                   {16.0, 1.2 + 4.0 * g, 0.0},
                                   {40.0, 1.2 + 4.0 * g, 0.0}});
  const S2Sources sb = BuildS2Sources(b.build, b.images);
  t = RunSectionTest(b.claims, b.pieces, b.kept, nm, line, sb, b.build.items, kP);
  REQUIRE(t.cut.claims.t0.size() == 3);
  CHECK(t.reasons == std::vector<std::uint16_t>{0, 1u << kReasonCut, 0});
  CHECK(t.first == std::vector<std::int8_t>{-1, kReasonCut, -1});
  CHECK(t.flags == std::vector<std::uint8_t>{kClaimSTaper, 0, kClaimSTaper});
  CHECK((t.items[0].size() == 1 && t.items[1].empty() && t.items[2].size() == 1));
  CHECK((t.candidates == 3 && t.cut.rests == 2 && t.cut.taper_pieces == 1));
}

TEST_CASE("IdentificationV2 sections: the content's codes and quantum",
          "[identificationv2][Serial]")
{
  CHECK((Quantum(2.5, 1.0) == 2 && Quantum(3.5, 1.0) == 4 && Quantum(-2.5, 1.0) == -2));
  CHECK((Quantum(2.8, 0.1) == 28 && Quantum(-0.04, 0.1) == 0));
  CHECK((ContentKind(kItemLine, false) == kContentLine &&
         ContentKind(kItemLine, true) == kContentImgLine));
  CHECK((ContentKind(kItemC, false) == kContentC &&
         ContentKind(kItemDiel, true) == kContentDiel));
  CHECK((ContentKind(kItemBent, false) == -1 && ContentKind(kItemTrunc, false) == -1));
}

TEST_CASE("IdentificationV2 sections: the band content of a section claim",
          "[identificationv2][Serial]")
{
  const std::vector<std::vector<Point3>> nm = {{{0.0, 1.0, 0.0}}};
  const std::vector<std::vector<ChainRun>> line = {{{kItemLine, -1, 0.0, 30.0}}};
  // The context's level C at 1.2; beyond D: a level W at 2.8 (invariant), a BENT of chain 1
  // at -2.7 (varying), a W rising at 2 gamma_max at -1.5 (varying), a C at 5 (no reading
  // within a_drive) and a W at 9 (beyond a_drive + 2 h_K).
  CutScene a = MakeCutScene({{-10.0, 1.2, 0.0}, {40.0, 1.2, 0.0}});
  const double g = 2.0 * kP.gamma_max;
  AddLateItem(a, kItemW, -1, {{-10.0, 2.8, 0.0}, {40.0, 2.8, 0.0}});
  AddLateItem(a, kItemBent, 1, {{-10.0, -2.7, 0.0}, {40.0, -2.7, 0.0}});
  AddLateItem(a, kItemW, -1, {{-10.0, -1.5, -1.4 - 10 * g}, {40.0, -1.5, -1.4 + 40 * g}});
  AddLateItem(a, kItemC, -1, {{-10.0, 5.0, 0.0}, {40.0, 5.0, 0.0}});
  AddLateItem(a, kItemW, -1, {{-10.0, 9.0, 0.0}, {40.0, 9.0, 0.0}});
  const S2Sources sa = BuildS2Sources(a.build, a.images);
  SectionTest t =
      RunSectionTest(a.claims, a.pieces, a.kept, nm, line, sa, a.build.items, kP);
  REQUIRE((t.reasons == std::vector<std::uint16_t>{0} && t.band.size() == 1));
  CHECK(t.band[0].invariant ==
        std::vector<std::array<std::int32_t, 3>>{{28, 0, kContentW}});
  CHECK(t.band[0].varying == 2);
  CHECK((t.items[0].size() == 1 && t.flags == std::vector<std::uint8_t>{0}));
  // A non-section claim has no band; the context's trunc_cond flags the claim.
  a.claims.context_trunc_cond[a.claims.context[0]] = 1;
  const std::vector<std::vector<ChainRun>> bent = {{{kItemBent, 0, 0.0, 30.0}}};
  t = RunSectionTest(a.claims, a.pieces, a.kept, nm, bent, sa, a.build.items, kP);
  CHECK((t.reasons[0] != 0 && t.band[0].invariant.empty() && t.band[0].varying == 0));
  CHECK(t.flags == std::vector<std::uint8_t>{kClaimTruncCond});
}

TEST_CASE("IdentificationV2 sections: TAPER_NB and the claim set",
          "[identificationv2][Serial]")
{
  const std::vector<std::vector<Point3>> nm = {{{0.0, 1.0, 0.0}}};
  const std::vector<std::vector<ChainRun>> line = {{{kItemLine, -1, 0.0, 30.0}}};
  const double g = 2.0 * kP.gamma_max;
  // Another chain's LINE rising at 2 gamma_max: the piece TAPER, its rests its neighbours.
  CutScene b = MakeCutScene({{-10.0, 1.2, 0.0},
                             {12.0, 1.2, 0.0},
                             {16.0, 1.2 + 4.0 * g, 0.0},
                             {40.0, 1.2 + 4.0 * g, 0.0}});
  b.build.items.kind[1] = kItemLine;
  b.build.item_chain[1] = 1;
  b.build.item_index[1] = 0;
  const S2Sources sb = BuildS2Sources(b.build, b.images);
  const SectionTest t =
      RunSectionTest(b.claims, b.pieces, b.kept, nm, line, sb, b.build.items, kP);
  REQUIRE(t.cut.claims.t0.size() == 3);
  CHECK(t.reasons == std::vector<std::uint16_t>{0, 1u << kReasonTaper, 0});
  const std::uint8_t nb = kClaimSTaper | kClaimTaperNb;
  CHECK(t.flags == std::vector<std::uint8_t>{nb, kClaimSTaper, nb});
  // LIST ClaimSet: the cut's rows; t0_r / t1_r wait for P2's map (commit 7).
  const ClaimSet s = ClaimSetOf(t);
  CHECK((s.chain == t.cut.claims.chain && s.t0_k == t.cut.claims.t0 &&
         s.t1_k == t.cut.claims.t1));
  CHECK((s.section == std::vector<std::uint8_t>{1, 0, 1} && s.reasons == t.reasons &&
         s.first == std::vector<std::int8_t>{-1, kReasonTaper, -1} && s.flags == t.flags));
  CHECK((s.t0_r.empty() && s.t1_r.empty()));
  // A claim of two reasons (the code review's MAJOR-2): ClaimSetOf hands the SET, both
  // bits, and the first reason as the test gave it.
  SectionTest two = t;
  two.reasons[1] = (1u << kReasonTaper) | (1u << kReasonCut);
  two.first[1] = kReasonCut;
  const ClaimSet s2 = ClaimSetOf(two);
  CHECK((s2.reasons[1] == ((1u << kReasonTaper) | (1u << kReasonCut)) &&
         s2.first[1] == kReasonCut && s2.section[1] == 0));
  // The rests touch the piece (distance 0: neighbours at any D); with no claim of first
  // reason TAPER no claim is one.
  SectionTest u = t;
  u.flags = {kClaimSTaper, kClaimSTaper, kClaimSTaper};
  FlagTaperNeighbours(u, b.pieces, 1e-3);
  CHECK(u.flags == std::vector<std::uint8_t>{nb, kClaimSTaper, nb});
  u.flags = {0, 0, 0};
  u.first = {-1, kReasonCut, -1};
  FlagTaperNeighbours(u, b.pieces, kP.D);
  CHECK(u.flags == std::vector<std::uint8_t>{0, 0, 0});
}

namespace
{

// A hand content scene: the claim [0, 30] of chain 0, kept nodes x = 0, 15, 30 (its
// midpoint ON the node at 15; metal +y, conductors 7 | 9), and a non-section claim; the
// sources: 0 the own LINE, 1 a LINE of chain 1 at (y, z) = (1.2, 0.5) (kept nodes x = 0,
// 10, 30; metal +y | -y, conductors 3 | 7), 2 a V LINE of chain 2 whose two parts both
// reach X = (15, 0, 0) at their shared node (metal -y | +y, conductors 9 | 5), 3 a C, 4 a
// W at y = 9 (beyond D + 2 h_K), 5 a DIEL at y = -4, 6 an image of a LINE (parity -1).
struct ContentScene
{
  std::vector<KeptPolyline> kept;
  std::vector<std::vector<Point3>> n_metal;
  std::vector<std::vector<std::int32_t>> conductor;
  std::vector<GammaPiece> pieces;
  S2Sources src;
  ImageSet images;
  SectionTest st;
};
void AddSource(S2Sources &s, std::uint8_t kind, std::int32_t chain,
               const std::vector<Point3> &x, bool kept_arclength)
{
  s.kind.push_back(kind);
  s.chain.push_back(chain);
  s.run.push_back(chain >= 0 ? 0 : -1);
  double u = 0.0;
  for (std::size_t k = 1; k < x.size(); k++)
  {
    const double L =
        std::hypot(x[k][0] - x[k - 1][0], x[k][1] - x[k - 1][1], x[k][2] - x[k - 1][2]);
    s.a.push_back(x[k - 1]);
    s.b.push_back(x[k]);
    s.u0.push_back(kept_arclength ? u : std::numeric_limits<double>::quiet_NaN());
    s.u1.push_back(kept_arclength ? u + L : std::numeric_limits<double>::quiet_NaN());
    u += L;
  }
  s.ptr.push_back(static_cast<std::int64_t>(s.a.size()));
}

ContentScene MakeContentScene(const std::vector<S2ItemRecord> &records)
{
  ContentScene h;
  const std::vector<Point3> x0 = {{0.0, 0.0, 0.0}, {15.0, 0.0, 0.0}, {30.0, 0.0, 0.0}},
                            x1 = {{0.0, 1.2, 0.5}, {10.0, 1.2, 0.5}, {30.0, 1.2, 0.5}},
                            x2 = {{-10.0, -5.0, 0.0}, {15.0, -2.0, 0.0}, {20.0, -5.0, 0.0}};
  h.kept = {Polyline(x0, false), Polyline(x1, false), Polyline(x2, false)};
  const Point3 y = {0.0, 1.0, 0.0}, my = {0.0, -1.0, 0.0};
  h.n_metal = {{y, y}, {y, my}, {my, y}};
  h.conductor = {{7, 9}, {3, 7}, {9, 5}};
  for (std::int32_t k = 0; k < 2; k++)
  {
    h.pieces.push_back(
        {0, k, 15.0 * k, 15.0, x0[k], x0[k + 1], {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}});
  }
  AddSource(h.src, kItemLine, 0, x0, true);
  AddSource(h.src, kItemLine, 1, x1, true);
  AddSource(h.src, kItemLine, 2, x2, true);
  AddSource(h.src, kItemC, -1, {{0.0, 1.2, -0.5}, {30.0, 1.2, -0.5}}, false);
  AddSource(h.src, kItemW, -1, {{0.0, 9.0, 0.0}, {30.0, 9.0, 0.0}}, false);
  AddSource(h.src, kItemDiel, -1, {{0.0, -4.0, 0.0}, {30.0, -4.0, 0.0}}, false);
  h.src.n_items = 6;
  AddSource(h.src, kItemLine, -1, {{0.0, 0.8, 0.0}, {30.0, 0.8, 0.0}}, false);
  h.images.parity = {-1};
  ClaimSweep &w = h.st.cut.claims;
  w.sub_piece = {0, 1};
  w.sub_claim = {0, 0};
  w.sub_s0 = {0.0, 0.0};
  w.sub_s1 = {15.0, 15.0};
  w.chain = {0, 0};
  w.t0 = {0.0, 30.0};
  w.t1 = {30.0, 30.0};
  h.st.reasons = {0, 1u << kReasonBent};
  h.st.items = {records, {}};
  h.st.band = {{{{28, -3, kContentW}}, 1}, {}};
  return h;
}

}  // namespace

TEST_CASE("IdentificationV2 sections: the section content's entries, sign and counts",
          "[identificationv2][Serial]")
{
  // Records: the LINE of chain 1 at (1.2, 0.5), a C at (1.2, -0.5), the V LINE at -2, the
  // image at 0.8 (seen); the far W and the near DIEL unseen.
  std::vector<S2ItemRecord> r = {
      {1, kItemLine, {1.2, 0.5}, {0.04, 0.0}, 0.0, true, false, true},
      {3, kItemC, {1.2, -0.5}, {0.26, 0.0}, 0.0, true, false, true},
      {2, kItemLine, {-2.0, 0.0}, {0.0, 0.0}, 0.0, true, false, true},
      {6, kItemLine, {0.8, 0.0}, {0.0, 0.0}, 0.0, true, false, true},
      {4, kItemW, {0.0, 0.0}, {0.0, 0.0}, 0.0, true, false, false},
      {5, kItemDiel, {0.0, 0.0}, {0.0, 0.0}, 0.0, true, false, false}};
  ContentScene h = MakeContentScene(r);
  SectionContents s = ReadSectionContents(h.st, h.pieces, h.kept, h.n_metal, h.conductor,
                                          h.src, h.images, {}, kP);
  REQUIRE(s.claim.size() == 2);
  // The unseen W beyond D + 2 h_K dropped, the DIEL kept at 0; the V's foot the part whose
  // middle is nearer X (its second: +y, conductor 5), not the lower one (-y, 9 = SAME);
  // the sign +1: by the NAMES (C < LINE) the entries (12, -5, C) < (12, -5, LINE) choose
  // it, where the codes (LINE 0 < C 2) would choose -1.
  using E = std::array<std::int32_t, 8>;
  const std::vector<E> want = {{-20, 0, kContentLine, 1, kRelationOther, 0, 0, 0},
                               {0, 0, kContentDiel, 0, kRelationNone, 0, 0, 0},
                               {8, 0, kContentImgLine, 0, kRelationNone, 0, 0, -1},
                               {12, -5, kContentC, 0, kRelationNone, 3, 0, 0},
                               {12, 5, kContentLine, -1, kRelationOther, 0, 0, 0}};
  CHECK(s.claim[0].entry == want);
  CHECK(s.claim[0].band == std::vector<std::array<std::int32_t, 3>>{{28, -3, kContentW}});
  CHECK((s.claim[0].varying == 1 && s.claim[0].facing.empty()));
  // The midpoint ON the node at 15: chain 1's foot (conductor 7) reads OTHER against the
  // segment after it (9), SAME against the one before (7): counted once.
  CHECK(s.node_relation_differs == 1);
  CHECK((s.claim[1].entry.empty() && s.claim[1].band.empty() && s.claim[1].varying == 0));
  // The C alone at (1.2, +0.5): the sign -1, the band's height following it.
  h = MakeContentScene({{3, kItemC, {1.2, 0.5}, {0.0, 0.0}, 0.0, true, false, true}});
  s = ReadSectionContents(h.st, h.pieces, h.kept, h.n_metal, h.conductor, h.src, h.images,
                          {}, kP);
  CHECK(s.claim[0].entry == std::vector<E>{{12, -5, kContentC, 0, kRelationNone, 0, 0, 0}});
  CHECK(s.claim[0].band == std::vector<std::array<std::int32_t, 3>>{{28, 3, kContentW}});
  CHECK(s.node_relation_differs == 0);
}

TEST_CASE("IdentificationV2 sections: the section content's facing keys",
          "[identificationv2][Serial]")
{
  // Planes over the claim's sheet (nz = +z; tau 0.1, a_drive 3): MFACE at z = 0.8 and at
  // -0.8 (one key: |h|), DFACE at -1.25 (12.5 tau: half to even 12), DFACE at 4 (beyond
  // a_drive), MFACE at 0.05 (within tau: coplanar, no key).
  const auto plane = [](double z) -> std::array<Point3, 3>
  { return {Point3{0.0, -1.0, z}, Point3{30.0, -1.0, z}, Point3{15.0, -3.0, z}}; };
  FacingTriangles f;
  f.tri = {plane(0.8), plane(-0.8), plane(-1.25), plane(4.0), plane(0.05)};
  f.kind = {kItemMFace, kItemMFace, kItemDFace, kItemDFace, kItemMFace};
  const ContentScene h = MakeContentScene({});
  const SectionContents s = ReadSectionContents(h.st, h.pieces, h.kept, h.n_metal,
                                                h.conductor, h.src, h.images, f, kP);
  CHECK(s.claim[0].facing == std::vector<std::int32_t>{kItemDFace, 12, kItemMFace, 8});
  CHECK(s.claim[1].facing.empty());
  CHECK(s.claim[0].entry.empty());
}

TEST_CASE("IdentificationV2 sections: the T1 homes of hand claims",
          "[identificationv2][Serial]")
{
  // Chain 0 (open, L 30): [0, 10] A, [10, 20] A (TAPER_NB), [20, 25] B, [25, 30] no
  // section; chain 1 (a loop, L 40): [-5, 15] A (wrapping its start), rows 5 | 6 = [20, 35]
  // A | [15, 20] B (out of order); chain 2 (a loop, L 12): the whole loop [0, 12] A.
  SectionTest st;
  ClaimSweep &w = st.cut.claims;
  w.chain = {0, 0, 0, 0, 1, 1, 1, 2};
  w.t0 = {0.0, 10.0, 20.0, 25.0, -5.0, 20.0, 15.0, 0.0};
  w.t1 = {10.0, 20.0, 25.0, 30.0, 15.0, 35.0, 20.0, 12.0};
  st.reasons = {0, 0, 0, 1u << kReasonBent, 0, 0, 0, 0};
  st.flags = {kClaimTruncCond, kClaimTaperNb, 0, 0, 0, 0, 0, 0};
  SectionContent a, b;
  a.entry = {{12, -5, kContentC, 0, kRelationNone, 3, 0, 0}};
  a.facing = {kItemDFace, 12};
  b = a;
  b.varying = 1;
  SectionContents s;
  s.claim = {a, a, b, {}, a, a, b, a};
  const std::vector<KeptPolyline> kept = {
      Polyline({{0.0, 0.0, 0.0}, {30.0, 0.0, 0.0}}, false),
      Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}, {0.0, 10.0, 0.0}},
               true),
      Polyline({{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 2.0, 0.0}, {0.0, 2.0, 0.0}}, true)};
  const SectionHomes h = BuildSectionHomes(st, s, kept, kP.tau_id);
  CHECK(h.span_chain == std::vector<std::int32_t>{0, 0, 1, 1, 1, 2});
  CHECK(h.span_xi0 == std::vector<double>{0.0, 20.0, 35.0, 15.0, 20.0, 0.0});
  CHECK(h.span_xi1 == std::vector<double>{20.0, 25.0, 15.0, 20.0, 35.0, 0.0});
  CHECK(h.span_off == std::vector<std::int64_t>{0, 1, 2, 3, 4, 5, 6});
  CHECK(h.claim == std::vector<std::int32_t>{0, 1, 2, 4, 6, 5, 7});
  CHECK(h.claim_off == std::vector<std::int64_t>{0, 2, 3, 4, 5, 6, 7});
  CHECK(h.flags == std::vector<std::uint8_t>{kClaimTaperNb, 0, 0, 0, 0, 0});
  CHECK((h.entry_off == std::vector<std::int64_t>{0, 1, 2, 3, 4, 5, 6} &&
         h.entry.size() == 6));
  CHECK(h.varying == std::vector<std::uint8_t>{0, 1, 0, 1, 0, 0});
  CHECK(h.facing_off == std::vector<std::int64_t>{0, 2, 4, 6, 8, 10, 12});
  CHECK((h.band_off == std::vector<std::int64_t>(7, 0) && h.band.empty()));
}
