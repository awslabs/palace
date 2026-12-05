// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2claims.hpp"
#include "models/identificationv2kept.hpp"
#include "models/identificationv2mesh.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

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

}  // namespace

TEST_CASE("IdentificationV2 claims: the local curve W(s) of K2 on hand chains",
          "[identificationv2][Serial]")
{
  const double D = 2.0, eps = 1e-12;
  // A straight open chain of unit segments: W = [s - D, s + D], clipped at the chain's
  // start.
  std::vector<Point3> line;
  for (int k = 0; k <= 10; k++)
  {
    line.push_back({static_cast<double>(k), 0.0, 0.0});
  }
  const KeptPolyline straight = Polyline(line, false);
  auto w = LocalExtent(straight, 5.0, D);
  CHECK(w[0] == Catch::Approx(2.0).margin(eps));
  CHECK(w[1] == Catch::Approx(2.0).margin(eps));
  w = LocalExtent(straight, 1.0, D);
  CHECK(w[0] == Catch::Approx(1.0).margin(eps));
  CHECK(w[1] == Catch::Approx(2.0).margin(eps));
  // An L: forward W leaves the ball on the second leg, 0.5 + sqrt(D^2 - 0.25) on.
  const KeptPolyline ell =
      Polyline({{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}}, false);
  w = LocalExtent(ell, 3.5, D);
  CHECK(w[0] == Catch::Approx(2.0).margin(eps));
  CHECK(w[1] == Catch::Approx(0.5 + std::sqrt(3.75)).margin(eps));
  // A unit square loop (L = 4): the arclength limit min(2 D, L / 2) = 2 each way: whole.
  const KeptPolyline small =
      Polyline({{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}}, true);
  w = LocalExtent(small, 0.5, D);
  CHECK(w[0] == Catch::Approx(2.0).margin(eps));
  CHECK(w[1] == Catch::Approx(2.0).margin(eps));
  // A square loop of side 10 at s = 1: backward across the start onto the last side, where
  // the ball of radius D about (1, 0, 0) is left at (0, sqrt 3, 0): a = 1 + sqrt 3.
  const KeptPolyline big = Polyline(
      {{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}, {0.0, 10.0, 0.0}}, true);
  w = LocalExtent(big, 1.0, D);
  CHECK(w[0] == Catch::Approx(1.0 + std::sqrt(3.0)).margin(eps));
  CHECK(w[1] == Catch::Approx(2.0).margin(eps));
  w = LocalExtent(big, 39.0, D);
  CHECK(w[0] == Catch::Approx(2.0).margin(eps));
  CHECK(w[1] == Catch::Approx(1.0 + std::sqrt(3.0)).margin(eps));
}

namespace
{

// A hand scene for K2 and the sweep: chains (kept polylines in ChainSet order) of one LINE
// item each over their kept segments, the kept segments the Gamma pieces, then C items of
// one segment each; every (piece, part) row of K3 within D (CapsuleInterval); no face item,
// no image (the filter of no TRUNC patch).
struct SweepScene
{
  std::vector<KeptPolyline> kept;
  std::vector<GammaPiece> pieces;
  ItemBuild build;
  ContextIntervals intervals;
  ImageSet images;
  ImageFilter filter;
};

// Each value within 1e-12 of the expected one.
void CheckNear(const std::vector<double> &x, const std::vector<double> &expected)
{
  REQUIRE(x.size() == expected.size());
  for (std::size_t i = 0; i < x.size(); i++)
  {
    CHECK(std::abs(x[i] - expected[i]) <= 1e-12);
  }
}

// The ids of context c of the sweep's table.
std::vector<std::int32_t> ContextIds(const ClaimSweep &w, std::int64_t c)
{
  return {w.context_ids.begin() + w.context_ptr[c],
          w.context_ids.begin() + w.context_ptr[c + 1]};
}

void AddPart(ItemBuild &b, std::int32_t item, const Point3 &p, const Point3 &q, double u0,
             double u1)
{
  b.items.seg_a.push_back(p);
  b.items.seg_b.push_back(q);
  b.items.seg_item.push_back(item);
  b.seg_u0.push_back(u0);
  b.seg_u1.push_back(u1);
}

SweepScene MakeScene(const std::vector<KeptPolyline> &kept,
                     const std::vector<std::array<Point3, 2>> &c_items, double D)
{
  SweepScene h{kept, {}, {}, {}, {}, {}};
  for (std::int32_t c = 0; c < static_cast<std::int32_t>(kept.size()); c++)
  {
    const KeptPolyline &kp = kept[c];
    h.build.items.kind.push_back(kItemLine);
    h.build.item_chain.push_back(c);
    h.build.item_index.push_back(0);
    for (std::int32_t k = 0; k < static_cast<std::int32_t>(kp.length.size()); k++)
    {
      const Point3 &p = kp.x[k], &q = kp.x[(k + 1) % kp.x.size()];
      const double L = kp.length[k];
      const Point3 u = {(q[0] - p[0]) / L, (q[1] - p[1]) / L, (q[2] - p[2]) / L};
      h.pieces.push_back({c, k, kp.s[k], L, p, q, u, {0.0, 0.0, 1.0}});
      AddPart(h.build, c, p, q, kp.s[k], kp.s[k + 1]);
    }
  }
  const auto nan = std::numeric_limits<double>::quiet_NaN();
  for (const auto &[p, q] : c_items)
  {
    const auto id = static_cast<std::int32_t>(h.build.items.kind.size());
    h.build.items.kind.push_back(kItemC);
    h.build.item_chain.push_back(-1);
    h.build.item_index.push_back(-1);
    AddPart(h.build, id, p, q, nan, nan);
  }
  PartIntervals &rows = h.intervals.segment;
  for (std::int64_t g = 0; g < static_cast<std::int64_t>(h.pieces.size()); g++)
  {
    for (std::int64_t j = 0; j < static_cast<std::int64_t>(h.build.items.seg_a.size()); j++)
    {
      const GammaPiece &pc = h.pieces[g];
      const auto iv = CapsuleInterval(pc.p, pc.u, pc.L, h.build.items.seg_a[j],
                                      h.build.items.seg_b[j], D);
      if (iv[1] > iv[0])
      {
        rows.piece.push_back(g);
        rows.part.push_back(j);
        rows.lo.push_back(iv[0]);
        rows.hi.push_back(iv[1]);
      }
    }
  }
  const std::vector<std::int32_t> group(h.build.items.kind.size(), -1);
  h.filter = BuildImageFilter(h.build, h.images, group, {}, 1e-3);
  return h;
}

// The scene of a straight chain (0..10, 0, 0.5) in two pieces and a C item (3..7, 1, 0.5)
// over a CONDUCTOR outer face on z = 0 (item 2, one TRUNC patch): K3's rows, K5's images
// (the own line's and the C's, mirrored 1 below) and filter (one plane group present: its
// patch left out, its images kept).
SweepScene FloorScene(double D)
{
  const double tau = 1e-3, nan = std::numeric_limits<double>::quiet_NaN();
  SweepScene h =
      MakeScene({Polyline({{0.0, 0.0, 0.5}, {5.0, 0.0, 0.5}, {10.0, 0.0, 0.5}}, false)},
                {{Point3{3.0, 1.0, 0.5}, Point3{7.0, 1.0, 0.5}}}, D);
  ItemSet &it = h.build.items;
  it.kind.push_back(kItemTrunc);
  h.build.item_chain.push_back(-1);
  h.build.item_index.push_back(-1);
  it.tri = {{-20.0, -20.0, 0.0, 40.0, -20.0, 0.0, 10.0, 40.0, 0.0}};
  it.tri_item = {2};
  it.plane_p0 = {{nan, nan, nan}, {nan, nan, nan}, {10.0, 0.0, 0.0}};
  it.plane_n = {{nan, nan, nan}, {nan, nan, nan}, {0.0, 0.0, 1.0}};
  it.outer_class = {0, 0, kOuterConductor};
  it.flags = {0, 0, 0};
  h.intervals = BuildContextIntervals(h.pieces, it, 1e-12, tau, D, std::sqrt(2.0));
  const auto group = TruncPlaneGroups(it, tau);
  h.images = BuildImages(h.pieces, h.build, h.intervals, group, {}, tau, D);
  h.filter = BuildImageFilter(h.build, h.images, group, {}, tau);
  return h;
}

}  // namespace

TEST_CASE("IdentificationV2 claims: K2's presence and cuts of the own line on hand chains",
          "[identificationv2][Serial]")
{
  const double D = 2.0, tau_id = 1e-12;
  // A hairpin (0,0) -> (10,0) -> (10,1) -> (0,1): one open chain of one LINE item.
  const SweepScene h = MakeScene(
      {Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 1.0, 0.0}, {0.0, 1.0, 0.0}},
                false)},
      {}, D);
  const auto &it = h.build.items;
  // The return leg counts at (5, 0) (1 away, outside W) and at (9, 0), where W ends at the
  // arclength limit 2 D on it, (8, 1) being sqrt 2 away; at (9.5, 0) W ends where it leaves
  // the ball on it, its remainder starts exactly D away: absent. The own piece never
  // counts.
  CHECK(OwnPartPresent(h.kept[0], 5.0, {5.0, 0.0, 0.0}, it.seg_a[2], it.seg_b[2], 11.0,
                       21.0, D, tau_id));
  CHECK(OwnPartPresent(h.kept[0], 9.0, {9.0, 0.0, 0.0}, it.seg_a[2], it.seg_b[2], 11.0,
                       21.0, D, tau_id));
  CHECK(!OwnPartPresent(h.kept[0], 9.5, {9.5, 0.0, 0.0}, it.seg_a[2], it.seg_b[2], 11.0,
                        21.0, D, tau_id));
  CHECK(!OwnPartPresent(h.kept[0], 5.0, {5.0, 0.0, 0.0}, it.seg_a[0], it.seg_b[0], 0.0,
                        10.0, D, tau_id));
  // The change where the ball's exit on the other leg comes within the arclength limit:
  // s + 2 D = 21 - s + sqrt 3 at (17 + sqrt 3) / 2 on the first leg, (3 - sqrt 3) / 2 on
  // the return leg (symmetric in direction); nothing on the bend.
  const OwnCuts cuts =
      OwnChainCuts(h.pieces, h.kept, h.build, h.intervals.segment, D, tau_id);
  CHECK(cuts.own_rows == 9);
  CHECK(cuts.changing_rows == 2);
  REQUIRE(cuts.piece.size() == 2);
  CHECK(cuts.piece[0] == 0);
  CHECK(std::abs(cuts.s[0] - (17.0 + std::sqrt(3.0)) / 2.0) <= 1e-12);
  CHECK(cuts.piece[1] == 2);
  CHECK(std::abs(cuts.s[1] - (3.0 - std::sqrt(3.0)) / 2.0) <= 1e-12);
  // A loop: the last side of a square of side 10 seen from (1, 0): W's copy shifted by +L
  // takes its part near the start, the remainder ends exactly D away: absent; the unit
  // square is covered whole by W: never present; a thin 10 x 1 loop's far side counts at
  // (5, 0).
  const KeptPolyline big = Polyline(
      {{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}, {0.0, 10.0, 0.0}}, true);
  CHECK(!OwnPartPresent(big, 1.0, {1.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 0.0}, 30.0,
                        40.0, D, tau_id));
  const KeptPolyline small =
      Polyline({{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}}, true);
  CHECK(!OwnPartPresent(small, 0.5, {0.5, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, 2.0,
                        3.0, D, tau_id));
  const KeptPolyline thin = Polyline(
      {{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 1.0, 0.0}, {0.0, 1.0, 0.0}}, true);
  CHECK(OwnPartPresent(thin, 5.0, {5.0, 0.0, 0.0}, {10.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, 11.0,
                       21.0, D, tau_id));
}

TEST_CASE("IdentificationV2 claims: K2's two presence changes within D / 2",
          "[identificationv2][Serial]")
{
  // K16 (note 8.3): the own line's presence along a row is read every D / 16 and each
  // change bisected (the code review's MAJOR-2). An open chain (0,0) -> (20,0) -> (20,5) ->
  // (10,5)
  // -> (10,1.99): the first leg sees the last segment's end within D = 2 only for |x - 10|
  // < c = sqrt(4 - 1.99^2) = 0.19975: two changes 0.3995 apart, under D / 2.
  const double D = 2.0, tau_id = 1e-12, c = std::sqrt(4.0 - 1.99 * 1.99);
  const SweepScene h = MakeScene({Polyline({{0.0, 0.0, 0.0},
                                            {20.0, 0.0, 0.0},
                                            {20.0, 5.0, 0.0},
                                            {10.0, 5.0, 0.0},
                                            {10.0, 1.99, 0.0}},
                                           false)},
                                 {}, D);
  const OwnCuts cuts =
      OwnChainCuts(h.pieces, h.kept, h.build, h.intervals.segment, D, tau_id);
  std::vector<double> first;
  for (std::size_t i = 0; i < cuts.piece.size(); i++)
  {
    if (cuts.piece[i] == 0 && cuts.s[i] > 5.0 && cuts.s[i] < 15.0)
    {
      first.push_back(cuts.s[i]);
    }
  }
  REQUIRE(first.size() == 2);
  CHECK(std::abs(first[0] - (10.0 - c)) <= 1e-9);
  CHECK(std::abs(first[1] - (10.0 + c)) <= 1e-9);
}

TEST_CASE("IdentificationV2 claims: the sweep of hand scenes (cuts, contexts, runs, loops)",
          "[identificationv2][Serial]")
{
  const double D = 2.0, tau_id = 1e-12, r3 = std::sqrt(3.0);
  // A straight chain of two pieces, runs LINE [0, 4] and BENT [4, 10], a C item (3..7, 1):
  // its rows reach the first piece from 3 - sqrt 3 and the second to 2 + sqrt 3; the own
  // line never counts (W(s) = [s - D, s + D]: its remainder exactly D away).
  const SweepScene a =
      MakeScene({Polyline({{0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false)},
                {{Point3{3.0, 1.0, 0.0}, Point3{7.0, 1.0, 0.0}}}, D);
  const std::vector<std::vector<ChainRun>> runs_a = {
      {{kItemLine, -1, 0.0, 4.0}, {kItemBent, 0, 4.0, 10.0}}};
  const ClaimSweep w = SweepClaims(a.pieces, a.kept, runs_a, a.build, a.intervals, a.images,
                                   a.filter, D, tau_id);
  CHECK(w.sub_piece == std::vector<std::int64_t>{0, 0, 0, 0, 1, 1, 1});
  CheckNear(w.sub_s0, {0.0, 3.0 - r3, 3.0, 4.0, 0.0, 2.0, 2.0 + r3});
  CHECK(w.sub_run == std::vector<std::int32_t>{0, 0, 0, 1, 1, 1, 1});
  CHECK(w.sub_claim == std::vector<std::int64_t>{0, 1, 1, 2, 2, 2, 3});
  CHECK(w.context_ptr == std::vector<std::int64_t>{0, 0, 1, 1});
  CHECK(w.context_ids == std::vector<std::int32_t>{1});
  CHECK(w.chain == std::vector<std::int32_t>{0, 0, 0, 0});
  CHECK(w.run == std::vector<std::int32_t>{0, 0, 1, 1});
  CHECK(w.context == std::vector<std::int64_t>{0, 1, 1, 2});
  CheckNear(w.t0, {0.0, 3.0 - r3, 4.0, 7.0 + r3});
  CheckNear(w.t1, {3.0 - r3, 4.0, 7.0 + r3, 10.0});
  CHECK(w.own_rows == 4);
  CHECK(w.own_changing_rows == 0);
  CHECK(w.own_cuts == 0);
  CHECK(w.own_left_out == 10);
}

TEST_CASE("IdentificationV2 claims: the sweep reads K5's images through its filter",
          "[identificationv2][Serial]")
{
  // Over a CONDUCTOR face the own line's image (id 3, 1 below the piece) is in every
  // context, the C item's (id 4) where it comes within D, 3 - sqrt 2 .. 7 + sqrt 2; the
  // face's patch (id 2) is left out by the filter.
  const double D = 2.0, r2 = std::sqrt(2.0), r3 = std::sqrt(3.0);
  const SweepScene f = FloorScene(D);
  REQUIRE(f.images.of_item == std::vector<std::int32_t>{0, 1});
  const ClaimSweep w = SweepClaims(f.pieces, f.kept, {{{kItemLine, -1, 0.0, 10.0}}},
                                   f.build, f.intervals, f.images, f.filter, D, 1e-12);
  REQUIRE(w.chain.size() == 5);
  const std::vector<std::vector<std::int32_t>> ids = {{3}, {1, 3}, {1, 3, 4}, {1, 3}, {3}};
  for (std::size_t k = 0; k < 5; k++)
  {
    CHECK(ContextIds(w, w.context[k]) == ids[k]);
    CHECK(w.context_trunc_cond[w.context[k]] == 0);
  }
  CheckNear(w.t0, {0.0, 3.0 - r3, 3.0 - r2, 7.0 + r2, 7.0 + r3});
  CheckNear(w.t1, {3.0 - r3, 3.0 - r2, 7.0 + r2, 7.0 + r3, 10.0});
}

TEST_CASE("IdentificationV2 claims: the sweep joins a loop's last claim to its first",
          "[identificationv2][Serial]")
{
  const double D = 2.0, tau_id = 1e-12, r3 = std::sqrt(3.0);
  const KeptPolyline square = Polyline(
      {{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}, {0.0, 10.0, 0.0}}, true);
  // One LINE run over the loop, a C item (4..6, -1) under the first side: the claim without
  // it runs on across the loop's start (t0 = 6 + sqrt 3 - 40 < 0) and comes first.
  const SweepScene b =
      MakeScene({square}, {{Point3{4.0, -1.0, 0.0}, Point3{6.0, -1.0, 0.0}}}, D);
  const ClaimSweep w = SweepClaims(b.pieces, b.kept, {{{kItemLine, -1, 0.0, 40.0}}},
                                   b.build, b.intervals, b.images, b.filter, D, tau_id);
  REQUIRE(w.chain.size() == 2);
  CHECK(std::abs(w.t0[0] - (6.0 + r3 - 40.0)) <= 1e-12);
  CHECK(std::abs(w.t1[0] - (4.0 - r3)) <= 1e-12);
  CHECK(std::abs(w.t0[1] - (4.0 - r3)) <= 1e-12);
  CHECK(std::abs(w.t1[1] - (6.0 + r3)) <= 1e-12);
  CHECK(w.context_ids == std::vector<std::int32_t>{1});
  // The sub-intervals: the first side's cut by the C rows and the corners' own rows (the
  // adjacent sides within D: never present), each other side's by the corners' rows.
  CHECK(w.sub_claim == std::vector<std::int64_t>{0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0});
  CHECK(w.own_cuts == 0);
  // No item, a BENT run across the loop's start [-3, 5] and a LINE run [5, 37]: cut at 5
  // and 37 (on the last side at 7); the BENT run's two ends join (t0 = -3).
  const SweepScene c = MakeScene({square}, {}, D);
  const ClaimSweep v = SweepClaims(
      c.pieces, c.kept, {{{kItemBent, 0, -3.0, 5.0}, {kItemLine, -1, 5.0, 37.0}}}, c.build,
      c.intervals, c.images, c.filter, D, tau_id);
  CHECK(v.sub_piece == std::vector<std::int64_t>{0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3});
  CheckNear(v.sub_s1,
            {2.0, 5.0, 8.0, 10.0, 2.0, 8.0, 10.0, 2.0, 8.0, 10.0, 2.0, 7.0, 8.0, 10.0});
  CHECK(v.sub_claim == std::vector<std::int64_t>{0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0});
  CHECK(v.run == std::vector<std::int32_t>{0, 1});
  CheckNear(v.t0, {-3.0, 5.0});
  CheckNear(v.t1, {5.0, 37.0});
  CHECK(v.context_ptr == std::vector<std::int64_t>{0, 0});
}

namespace
{

// THE SHARED METAL FIXTURE (P3b design note 5.5; test/data/identificationv2/metal/).
fs::path FixtureDir(const std::string &name)
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

json ReadJson(const fs::path &path)
{
  std::ifstream in(path);
  return json::parse(in);
}

// One case of the fixture through K1, K3 and K5 at the scale R (P1's edge stage at R = 0.1,
// as the items' fixture runs; one LINE run over each chain; tau = 1e-3 R, D = (1 + sqrt 2)
// R, r_o = sqrt 2 R, tau_id = 1e-12): what the sweep reads.
SweepScene FixtureScene(const std::string &name, double R,
                        std::vector<std::vector<ChainRun>> &runs)
{
  const json expected = ReadJson(FixtureDir(name) / "expected.json");
  const json config = ReadJson(FixtureDir(name) / "config.json");
  IoData iodata(Units(1.0, 1.0));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    iodata.domains.materials.emplace_back().attributes =
        material["Attributes"].get<std::vector<int>>();
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const EdgeStageResult stage = RunEdgeStage(iodata, mesh, 0.1);
  const auto &n = expected["block"];
  const std::array<double, 6> box = {0.0, n[0].get<double>(), 0.0, n[1].get<double>(),
                                     0.0, n[2].get<double>()};
  const EdgeClassification &ec = stage.classification;
  const ChainSet &chains = stage.chains;
  const DeviceMetal metal =
      BuildDeviceMetal(ec, chains, ReadBoundaryMaterials(iodata), box);
  SweepScene f;
  runs.clear();
  for (const EdgeChain &chain : chains.chains)
  {
    f.kept.push_back(KeptPolylineOf(ec, chain));
    runs.push_back({{kItemLine, -1, 0.0, f.kept.back().s.back()}});
  }
  f.build = BuildEdgeItems(ec, chains, runs, metal);
  const KeptDevice device =
      BuildKeptDevice(ec, metal, ReadOuterClasses(iodata),
                      std::vector<std::int32_t>(ec.triangle.size(), -1));
  const double tau = 1e-3 * R, D = (1.0 + std::sqrt(2.0)) * R;
  AddFaceItems(f.build, ec, chains, metal, device, box, tau, std::sqrt(2.0) * R);
  f.pieces = GammaPieces(ec, chains);
  f.intervals =
      BuildContextIntervals(f.pieces, f.build.items, 1e-12, tau, D, std::sqrt(2.0) * R);
  const auto group = TruncPlaneGroups(f.build.items, tau);
  const auto ends = RightAngleEnds(f.build, ec, chains, tau, D);
  f.images = BuildImages(f.pieces, f.build, f.intervals, group, ends, tau, D);
  f.filter = BuildImageFilter(f.build, f.images, group, ends, tau);
  return f;
}

}  // namespace

namespace
{

// The context of sub-interval i by base 13's definition, read without the sweep's cut
// lists: every row covering its midpoint strictly, an own row where K2's presence holds
// there, then K5's filter.
FilteredContext OracleContext(const SweepScene &f, const ClaimSweep &w, std::size_t i,
                              double D)
{
  const std::int64_t g = w.sub_piece[i];
  const GammaPiece &pc = f.pieces[g];
  const double mid = (w.sub_s0[i] + w.sub_s1[i]) / 2.0;
  const ItemBuild &b = f.build;
  std::set<std::int32_t> ids;
  const auto scan = [&](const PartIntervals &iv, auto id_of, bool k2)
  {
    for (std::size_t r = 0; r < iv.piece.size(); r++)
    {
      const std::int64_t q = iv.part[r];
      if (iv.piece[r] != g || !(iv.lo[r] < mid && mid < iv.hi[r]))
      {
        continue;
      }
      const bool own =
          k2 && std::isfinite(b.seg_u0[q]) && b.item_chain[b.items.seg_item[q]] == pc.chain;
      const Point3 x = {pc.p[0] + mid * pc.u[0], pc.p[1] + mid * pc.u[1],
                        pc.p[2] + mid * pc.u[2]};
      if (!own || OwnPartPresent(f.kept[pc.chain], pc.t0 + mid, x, b.items.seg_a[q],
                                 b.items.seg_b[q], b.seg_u0[q], b.seg_u1[q], D, 1e-12))
      {
        ids.insert(id_of(q));
      }
    }
  };
  scan(f.intervals.segment, [&](std::int64_t q) { return b.items.seg_item[q]; }, true);
  scan(f.intervals.triangle, [&](std::int64_t q) { return b.items.tri_item[q]; }, false);
  scan(f.images.intervals, [&](std::int64_t q) { return f.images.seg_owner[q]; }, false);
  const std::vector<std::int32_t> v(ids.begin(), ids.end());
  return FilterImages(f.filter, v);
}

}  // namespace

TEST_CASE("IdentificationV2 claims: the sweep on the shared metal fixture against its "
          "definition",
          "[identificationv2][Serial]")
{
  // Every accepted case at R = 0.5 (continued lines) and 1 (images): the sub-intervals tile
  // each piece; each context is the midpoint definition's; the claims are maximal along
  // their chain, in (chain, t0) order, and their lengths sum to the chain's.
  std::int64_t claims = 0, subs = 0, with_image = 0, trunc_cond = 0, own_cuts = 0,
               slivers = 0, splits = 0;
  for (const double R : {0.5, 1.0})
  {
    const double D = (1.0 + std::sqrt(2.0)) * R;
    for (const char *name :
         {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
          "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
          "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
    {
      if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
      {
        continue;
      }
      INFO("case " << name << " R " << R);
      std::vector<std::vector<ChainRun>> runs;
      const SweepScene f = FixtureScene(name, R, runs);
      const ClaimSweep w = SweepClaims(f.pieces, f.kept, runs, f.build, f.intervals,
                                       f.images, f.filter, D, 1e-12);
      const std::size_t n = w.sub_piece.size();
      for (std::size_t i = 0; i < n; i++)
      {
        const std::int64_t g = w.sub_piece[i];
        const bool first = (i == 0 || w.sub_piece[i - 1] != g);
        const bool last = (i + 1 == n || w.sub_piece[i + 1] != g);
        CHECK(w.sub_s0[i] < w.sub_s1[i]);
        CHECK((first ? w.sub_s0[i] == 0.0 : w.sub_s0[i] == w.sub_s1[i - 1]));
        CHECK((!last || w.sub_s1[i] == f.pieces[g].L));
        const FilteredContext o = OracleContext(f, w, i, D);
        if (w.sub_s1[i] - w.sub_s0[i] > 1e-12)  // a sliver takes a neighbour's context
        {
          CHECK(ContextIds(w, w.sub_context[i]) == o.ids);
          CHECK(static_cast<bool>(w.context_trunc_cond[w.sub_context[i]]) == o.trunc_cond);
        }
        CHECK(ContextIds(w, w.context[w.sub_claim[i]]) == ContextIds(w, w.sub_context[i]));
        CHECK(w.sub_run[i] == 0);
        with_image += !o.ids.empty() && o.ids.back() >= f.filter.n_items;
      }
      std::set<std::int64_t> covered(w.sub_piece.begin(), w.sub_piece.end());
      std::size_t nonzero = 0;
      for (const GammaPiece &pc : f.pieces)
      {
        nonzero += (pc.L > 0.0);
      }
      CHECK(covered.size() == nonzero);
      // The claims: maximal along each chain (a loop's ends included), in (chain, t0)
      // order.
      std::vector<double> length(f.kept.size(), 0.0);
      for (std::size_t k = 0; k < w.chain.size(); k++)
      {
        CHECK(w.t0[k] < w.t1[k]);
        length[w.chain[k]] += w.t1[k] - w.t0[k];
        trunc_cond += w.context_trunc_cond[w.context[k]];
        if (k > 0 && w.chain[k - 1] == w.chain[k])
        {
          CHECK(std::abs(w.t0[k] - w.t1[k - 1]) <= 1e-9);
          CHECK((ContextIds(w, w.context[k - 1]) != ContextIds(w, w.context[k]) ||
                 w.context_trunc_cond[w.context[k - 1]] !=
                     w.context_trunc_cond[w.context[k]]));
        }
        CHECK((k == 0 || w.chain[k - 1] <= w.chain[k]));
      }
      for (std::size_t c = 0; c < f.kept.size(); c++)
      {
        CHECK(std::abs(length[c] - f.kept[c].s.back()) <= 1e-9);
      }
      for (std::size_t k = 0, e = 0; k < w.chain.size(); k = e)
      {
        for (e = k; e < w.chain.size() && w.chain[e] == w.chain[k]; e++)
        {
        }
        if (f.kept[w.chain[k]].loop && e - k > 1)
        {
          CHECK((ContextIds(w, w.context[k]) != ContextIds(w, w.context[e - 1]) ||
                 w.context_trunc_cond[w.context[k]] !=
                     w.context_trunc_cond[w.context[e - 1]]));
        }
      }
      claims += static_cast<std::int64_t>(w.chain.size());
      subs += static_cast<std::int64_t>(n);
      own_cuts += w.own_cuts;
      slivers += w.sliver_runs;
      splits += w.sliver_splits;
    }
  }
  INFO("claims " << claims << " sub-intervals " << subs << " with an image " << with_image
                 << " trunc_cond " << trunc_cond << " own cuts " << own_cuts << " slivers "
                 << slivers << " split " << splits);
  // On the fixture every image lies where patches of several planes are within D (a film
  // near a box's edge or corner): the filter leaves them all out (FloorScene keeps one).
  CHECK(claims > 0);
  CHECK(with_image == 0);
  CHECK(trunc_cond > 0);
}

namespace
{

// A hand sweep of chain 0 in one piece: sub-intervals by their ends, each with its own
// entry of the table holding the one id given, all in run 0.
ClaimSweep HandSweep(const std::vector<double> &ends, const std::vector<std::int32_t> &ids)
{
  ClaimSweep w;
  for (std::size_t i = 0; i + 1 < ends.size(); i++)
  {
    w.sub_piece.push_back(0);
    w.sub_s0.push_back(ends[i]);
    w.sub_s1.push_back(ends[i + 1]);
    w.sub_run.push_back(0);
    w.sub_context.push_back(static_cast<std::int64_t>(i));
    w.context_ids.push_back(ids[i]);
    w.context_ptr.push_back(static_cast<std::int64_t>(w.context_ids.size()));
    w.context_trunc_cond.push_back(0);
  }
  return w;
}

// The one id of each sub-interval's context.
std::vector<std::int32_t> SubIds(const ClaimSweep &w)
{
  std::vector<std::int32_t> out;
  for (const std::int64_t c : w.sub_context)
  {
    out.push_back(w.context_ids[w.context_ptr[c]]);
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 claims: the slivers of hand sweeps",
          "[identificationv2][Serial]")
{
  const double tau_id = 1e-12, e = 1e-13;
  const std::vector<GammaPiece> piece = {{0, 0, 0.0, 10.0, {}, {}, {1.0, 0.0, 0.0}, {}}};
  const std::vector<KeptPolyline> open = {{false, {}, {0.0, 10.0}, {10.0}}},
                                  loop = {{true, {}, {0.0, 10.0}, {10.0}}};
  // A sliver of its own context between two others: split at its exact half-length.
  ClaimSweep w = HandSweep({0.0, 4.0, 4.0 + 5 * e, 10.0}, {1, 2, 3});
  ResolveSlivers(w, piece, open, tau_id);
  CHECK(SubIds(w) == std::vector<std::int32_t>{1, 1, 3, 3});
  CheckNear(w.sub_s1, {4.0, 4.0 + 2.5 * e, 4.0 + 5 * e, 10.0});
  CHECK(w.sliver_runs == 1);
  CHECK(w.sliver_splits == 1);
  CHECK(w.sliver_splits_moved == 0);
  // Two slivers with the right neighbour's context: they take it (no split).
  w = HandSweep({0.0, 4.0, 4.0 + e, 4.0 + 3 * e, 10.0}, {1, 2, 2, 2});
  ResolveSlivers(w, piece, open, tau_id);
  CHECK(SubIds(w) == std::vector<std::int32_t>{1, 2, 2, 2});
  CHECK(w.sliver_splits == 0);
  // A run of two slivers of two contexts: the half-length point inside the first: cut
  // there.
  w = HandSweep({0.0, 4.0, 4.0 + 3 * e, 4.0 + 4 * e, 10.0}, {1, 2, 3, 4});
  ResolveSlivers(w, piece, open, tau_id);
  CHECK(SubIds(w) == std::vector<std::int32_t>{1, 1, 4, 4, 4});
  CheckNear(w.sub_s1, {4.0, 4.0 + 2 * e, 4.0 + 3 * e, 4.0 + 4 * e, 10.0});
  // An open chain's first sub-interval a sliver: its one neighbour's context.
  w = HandSweep({0.0, e, 10.0}, {2, 1});
  ResolveSlivers(w, piece, open, tau_id);
  CHECK(SubIds(w) == std::vector<std::int32_t>{1, 1});
  // On a loop the left neighbour of the first sub-interval is the last: split between them.
  w = HandSweep({0.0, e, 5.0, 10.0}, {2, 1, 3});
  ResolveSlivers(w, piece, loop, tau_id);
  CHECK(SubIds(w) == std::vector<std::int32_t>{3, 1, 1, 3});
  CheckNear(w.sub_s1, {0.5 * e, e, 5.0, 10.0});
  // A chain of one sliver: no neighbour, unchanged.
  w = HandSweep({0.0, e}, {2});
  ResolveSlivers(w, {{0, 0, 0.0, e, {}, {}, {1.0, 0.0, 0.0}, {}}}, open, tau_id);
  CHECK(SubIds(w) == std::vector<std::int32_t>{2});
  CHECK(w.sliver_runs == 1);
}

TEST_CASE("IdentificationV2 claims: a sliver of the sweep split between its neighbours",
          "[identificationv2][Serial]")
{
  // Two C items (2..6, 1) and (2 + 5e-13..8, 1) over a straight chain: between the first's
  // row start 2 - sqrt 3 and the second's lies a sliver holding the first alone, split at
  // its half-length between the claim of none and the claim of both.
  const double D = 2.0, r3 = std::sqrt(3.0), d = 5e-13;
  const SweepScene f = MakeScene({Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false)},
                                 {{Point3{2.0, 1.0, 0.0}, Point3{6.0, 1.0, 0.0}},
                                  {Point3{2.0 + d, 1.0, 0.0}, Point3{8.0, 1.0, 0.0}}},
                                 D);
  const ClaimSweep w = SweepClaims(f.pieces, f.kept, {{{kItemLine, -1, 0.0, 10.0}}},
                                   f.build, f.intervals, f.images, f.filter, D, 1e-12);
  CHECK(w.sliver_runs == 1);
  CHECK(w.sliver_splits == 1);
  REQUIRE(w.chain.size() == 4);
  CHECK(ContextIds(w, w.context[0]).empty());
  CHECK(ContextIds(w, w.context[1]) == std::vector<std::int32_t>{1, 2});
  CHECK(ContextIds(w, w.context[2]) == std::vector<std::int32_t>{2});
  CHECK(ContextIds(w, w.context[3]).empty());
  CHECK(std::abs(w.t1[0] - (2.0 - r3 + 0.5 * d)) <= 1e-14);
  CheckNear(w.t1, {2.0 - r3, 6.0 + r3, 8.0 + r3, 10.0});
}

TEST_CASE("IdentificationV2 claims: the cut of claims at given arclengths",
          "[identificationv2][Serial]")
{
  const double D = 2.0, tau_id = 1e-12, r3 = std::sqrt(3.0);
  // The straight scene's third claim [4, 7 + sqrt 3] cut at 6 (inside a sub-interval:
  // split) and 7 (on a sub-interval's end: none split there).
  const SweepScene a =
      MakeScene({Polyline({{0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false)},
                {{Point3{3.0, 1.0, 0.0}, Point3{7.0, 1.0, 0.0}}}, D);
  const ClaimSweep w = SweepClaims(a.pieces, a.kept,
                                   {{{kItemLine, -1, 0.0, 4.0}, {kItemBent, 0, 4.0, 10.0}}},
                                   a.build, a.intervals, a.images, a.filter, D, tau_id);
  std::vector<std::int64_t> parent;
  const ClaimSweep v =
      SplitClaims(w, a.pieces, a.kept, {{}, {}, {6.0, 7.0}, {}}, tau_id, parent);
  CHECK(parent == std::vector<std::int64_t>{0, 1, 2, 2, 2, 3});
  CHECK(v.context == std::vector<std::int64_t>{0, 1, 1, 1, 1, 2});
  CHECK(v.run == std::vector<std::int32_t>{0, 0, 1, 1, 1, 1});
  CheckNear(v.t1, {3.0 - r3, 4.0, 6.0, 7.0, 7.0 + r3, 10.0});
  CHECK(v.sub_claim == std::vector<std::int64_t>{0, 1, 1, 2, 2, 3, 4, 5});
  CheckNear(v.sub_s1, {3.0 - r3, 3.0, 4.0, 5.0, 1.0, 2.0, 2.0 + r3, 5.0});
  // The square loop's claim across its start [6 + sqrt 3 - 40, 4 - sqrt 3] cut at -10 (a
  // sub-interval's end) and 1: its sub-intervals at the loop's end read one length back.
  const KeptPolyline square = Polyline(
      {{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}, {0.0, 10.0, 0.0}}, true);
  const SweepScene b =
      MakeScene({square}, {{Point3{4.0, -1.0, 0.0}, Point3{6.0, -1.0, 0.0}}}, D);
  const ClaimSweep u = SweepClaims(b.pieces, b.kept, {{{kItemLine, -1, 0.0, 40.0}}},
                                   b.build, b.intervals, b.images, b.filter, D, tau_id);
  const ClaimSweep x = SplitClaims(u, b.pieces, b.kept, {{-10.0, 1.0}, {}}, tau_id, parent);
  CHECK(parent == std::vector<std::int64_t>{0, 0, 0, 1});
  CheckNear(x.t0, {6.0 + r3 - 40.0, -10.0, 1.0, 4.0 - r3});
  CHECK(x.sub_claim ==
        std::vector<std::int64_t>{1, 2, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1});
  CheckNear(x.sub_s1, {1.0, 2.0, 4.0 - r3, 6.0 + r3, 8.0, 10.0, 2.0, 8.0, 10.0, 2.0, 8.0,
                       10.0, 2.0, 8.0, 10.0});
}
