// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2sections.hpp"
#include "models/identificationv2stationlist.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"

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

// A metal quadrilateral p0 p1 p2 p3 (in order) as two triangles of one conductor and law.
void AddQuad(SheetMetal &sheet, const std::array<Point3, 4> &p, std::int32_t conductor,
             std::uint8_t law)
{
  sheet.tri.push_back({p[0], p[1], p[2]});
  sheet.tri.push_back({p[0], p[2], p[3]});
  sheet.conductor.insert(sheet.conductor.end(), 2, conductor);
  sheet.law.insert(sheet.law.end(), 2, law);
}

}  // namespace

TEST_CASE("IdentificationV2 stations: the one tolerance, the cell count and the cells",
          "[identificationv2][Serial]")
{
  const StationParams p{3.0, 0.04, 1e-9};
  CHECK(StationTolerance(p) == 0.04);
  CHECK(StationCells(0.0, 5.0, p) == 1);                   // nothing varies: the midpoint
  CHECK(StationCells(0.5, 0.04, p) == 2);                  // 4 v l / t = 2 exactly
  CHECK(StationCells(0.5, 0.04 * (1.0 + 1e-14), p) == 2);  // within the guard
  CHECK(StationCells(0.5, 0.04 * (1.0 + 1e-9), p) == 3);
  for (const double v : {0.013, 0.2, 1.7})
  {
    const double l = 0.37;
    const std::int32_t n = StationCells(v, l, p);
    CHECK(v * l / (2.0 * n) <= StationTolerance(p) / 8.0 * (1.0 + 1e-12));  // the rule
    CHECK(v * l / (2.0 * (n - 1)) > StationTolerance(p) / 8.0);  // and no cell more
  }
  const std::vector<double> b = CellBounds(1.0, 1.3, 3);
  REQUIRE(b.size() == 4);
  CHECK(b.front() == 1.0);
  CHECK(b.back() == 1.3);
  CHECK(b[1] == Catch::Approx(1.1).margin(1e-15));
  CHECK(b[2] == Catch::Approx(1.2).margin(1e-15));
  CHECK(CellBounds(2.0, 2.5, 1) == std::vector<double>{2.0, 2.5});
}

TEST_CASE("IdentificationV2 stations: the straight pieces of open stretches",
          "[identificationv2][Serial]")
{
  const double tau = 1e-9;
  const KeptPolyline kp =
      Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}}, false);
  std::vector<StretchPiece> q = StretchPieces(kp, 2.0, 15.0, tau);
  REQUIRE(q.size() == 2);
  CHECK((q[0].s0 == 2.0 && q[0].s1 == 10.0 && q[0].seg == 0));
  CHECK((q[0].kind0 == kEventStretchEnd && q[0].kind1 == kEventKeptNode));
  CHECK((q[0].node0 == -1 && q[0].node1 == 1));
  CHECK((q[1].s0 == 10.0 && q[1].s1 == 15.0 && q[1].seg == 1 && q[1].node0 == 1));
  // The stretch's end wins over a kept node within tau_id of it; so does its start.
  q = StretchPieces(kp, 2.0, 10.0 + 0.5 * tau, tau);
  REQUIRE(q.size() == 1);
  CHECK((q[0].s1 == 10.0 + 0.5 * tau && q[0].kind1 == kEventStretchEnd && q[0].seg == 0));
  q = StretchPieces(kp, 10.0 - 0.5 * tau, 15.0, tau);
  REQUIRE(q.size() == 1);
  CHECK((q[0].s0 == 10.0 - 0.5 * tau && q[0].kind0 == kEventStretchEnd && q[0].seg == 1));
  // A stretch ending on a kept node ends there as a STRETCH-END (erratum E5: node -1).
  q = StretchPieces(kp, 0.0, 10.0, tau);
  REQUIRE(q.size() == 1);
  CHECK((q[0].node0 == -1 && q[0].node1 == -1 && q[0].seg == 0));
}

TEST_CASE("IdentificationV2 stations: the straight pieces of a loop's stretches",
          "[identificationv2][Serial]")
{
  const double tau = 1e-9;
  const KeptPolyline kp = Polyline(
      {{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}, {0.0, 4.0, 0.0}}, true);  // L 16
  // A wrap through the canonical start: it ends at L, the next piece begins at 0.
  std::vector<StretchPiece> q = StretchPieces(kp, 14.0, 2.0, tau);
  REQUIRE(q.size() == 2);
  CHECK((q[0].s0 == 14.0 && q[0].s1 == 16.0 && q[0].seg == 3 && q[0].node1 == 0));
  CHECK((q[1].s0 == 0.0 && q[1].s1 == 2.0 && q[1].seg == 0 && q[1].node0 == 0));
  CHECK((q[0].kind1 == kEventKeptNode && q[1].kind0 == kEventKeptNode));
  // The whole loop from 6, and from the canonical start.
  q = StretchPieces(kp, 6.0, 6.0, tau);
  REQUIRE(q.size() == 5);
  const std::vector<double> s0 = {6.0, 8.0, 12.0, 0.0, 4.0},
                            s1 = {8.0, 12.0, 16.0, 4.0, 6.0};
  for (std::size_t i = 0; i < 5; i++)
  {
    CHECK((q[i].s0 == s0[i] && q[i].s1 == s1[i]));
  }
  CHECK((q[0].node1 == 2 && q[1].node1 == 3 && q[2].node1 == 0 && q[3].node1 == 1));
  q = StretchPieces(kp, 0.0, 0.0, tau);
  REQUIRE(q.size() == 4);
  CHECK((q[0].s0 == 0.0 && q[3].s1 == 16.0 && q[0].node0 == -1 && q[3].node1 == -1));
  // A closing node within tau_id of the start, or of the end, hands its wrap over.
  q = StretchPieces(kp, 16.0 - 0.5 * tau, 2.0, tau);
  REQUIRE(q.size() == 1);
  CHECK((q[0].s0 == 0.0 && q[0].s1 == 2.0 && q[0].seg == 0 && q[0].node0 == -1));
  q = StretchPieces(kp, 14.0, 0.5 * tau, tau);
  REQUIRE(q.size() == 1);
  CHECK((q[0].s0 == 14.0 && q[0].s1 == 16.0 && q[0].seg == 3 && q[0].node1 == -1));
}

TEST_CASE("IdentificationV2 stations: the events and the sub-stretches of a piece",
          "[identificationv2][Serial]")
{
  const double tau = 1e-9, a = 3.0;
  const KeptPolyline kp = Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false);
  const StretchPiece piece = StretchPieces(kp, 0.0, 10.0, tau)[0];
  const PieceFrame f = PieceFrameOf(kp, {{0.2, 0.9, 0.0}}, piece);  // n_m made orthogonal
  CHECK((f.n_m == Point3{0.0, 1.0, 0.0} && f.n_z == Point3{0.0, 0.0, 1.0} && f.L == 10.0));
  // A metal edge from (4, 2) (inside the box) to (6, 5) crosses x = +a at e = 14 / 3.
  std::vector<StationEvent> ev;
  const std::vector<std::array<Point3, 2>> metal = {{{{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}},
                                                    {{{4.0, 2.0, 0.0}, {6.0, 5.0, 0.0}}}};
  MetalEvents(f, metal, a, ev);
  REQUIRE(ev.size() == 2);  // the own edge's ends lie at the piece's ends: no event
  CHECK((ev[0].e == 4.0 && ev[0].kind == kEventMetalNode));
  CHECK((ev[1].e == Catch::Approx(14.0 / 3.0) && ev[1].kind == kEventMetalBox));
  // A DIEL segment through the box in height: two crossings of h = -+a at e = 7 (one
  // event), and one ending inside the box at (8.5, -1, 1).
  const std::vector<std::array<Point3, 2>> diel = {{{{7.0, -1.0, -4.0}, {7.0, -1.0, 4.0}}},
                                                   {{{8.5, -1.0, 1.0}, {8.5, -5.0, 1.0}}}};
  DielEvents(f, diel, a, ev);
  REQUIRE(ev.size() == 6);
  CHECK((ev[2].e == 7.0 && ev[2].kind == kEventDielBox && ev[3].e == 7.0));
  CHECK((ev[4].e == 8.5 && ev[4].kind == kEventDielEnd && ev[5].kind == kEventDielBox));
  ev.push_back({4.0 + 0.5 * tau, kEventKeptNode});  // within tau_id of the node at 4: one
  const std::vector<SubStretchSpan> sub = PieceSubStretches(piece, ev, tau);
  REQUIRE(sub.size() == 5);
  CHECK((sub[0].s_ev0 == 0.0 && sub[0].s_ev1 == 4.0 && sub[0].kind1 == kEventMetalNode));
  CHECK((sub[1].kind1 == kEventMetalBox && sub[2].kind1 == kEventDielBox));
  CHECK((sub[3].s_ev1 == 8.5 && sub[3].kind1 == kEventDielEnd && sub[4].s_ev1 == 10.0));
  for (std::size_t i = 1; i < sub.size(); i++)
  {
    CHECK(sub[i].s_ev0 == sub[i - 1].s_ev1);  // one number at a shared event
  }
}

TEST_CASE("IdentificationV2 stations: the metal intervals and their exact rates",
          "[identificationv2][Serial]")
{
  const StationParams p{3.0, 0.04, 1e-9};
  const KeptPolyline kp = Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false);
  const StretchPiece piece = StretchPieces(kp, 0.0, 10.0, p.tau_id)[0];
  const PieceFrame f = PieceFrameOf(kp, {{0.0, 1.0, 0.0}}, piece);
  // The own strip y in [0, 2] (conductor 0, PEC); a tapering strip of conductor 1 (Ls)
  // from y = 2.4 + 0.04 x to y = 5 (beyond the box).
  SheetMetal own;
  own.edge = {{{{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}},
              {{{0.0, 2.0, 0.0}, {10.0, 2.0, 0.0}}},
              {{{0.0, 2.4, 0.0}, {10.0, 2.8, 0.0}}},
              {{{0.0, 5.0, 0.0}, {10.0, 5.0, 0.0}}}};
  AddQuad(own, {{{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 2.0, 0.0}, {0.0, 2.0, 0.0}}}, 0,
          0);
  AddQuad(own, {{{0.0, 2.4, 0.0}, {10.0, 2.8, 0.0}, {10.0, 5.0, 0.0}, {0.0, 5.0, 0.0}}}, 1,
          1);
  std::vector<MetalInterval> m = SheetIntervals(own, f, 5.0, p.a, true, p.tau_id);
  REQUIRE(m.size() == 2);
  CHECK((m[0].x_lo == 0.0 && m[0].x_hi == 2.0 && m[0].conductor == 0 && m[0].law == 0));
  CHECK((m[0].rate_lo == 0.0 && m[0].rate_hi == 0.0));
  CHECK((m[1].x_lo == Catch::Approx(2.6) && m[1].x_hi == 3.0 && m[1].conductor == 1));
  CHECK((m[1].law == 1 && m[1].rate_lo == Catch::Approx(0.04) && m[1].rate_hi == 0.0));
  // The rate is exact: the end read at e = 8 is the end at 5 moved by rate x 3.
  const std::vector<MetalInterval> m8 = SheetIntervals(own, f, 8.0, p.a, true, p.tau_id);
  CHECK(m8[1].x_lo ==
        Catch::Approx(m[1].x_lo + 3.0 * m[1].rate_lo).epsilon(0.0).margin(1e-14));
  // With no own metal at x = 0 the own sheet holds only the other strip.
  SheetMetal bare = own;
  bare.tri.erase(bare.tri.begin(), bare.tri.begin() + 2);
  bare.conductor.erase(bare.conductor.begin(), bare.conductor.begin() + 2);
  bare.law.erase(bare.law.begin(), bare.law.begin() + 2);
  CHECK(SheetIntervals(bare, f, 5.0, p.a, true, p.tau_id).size() == 1);
  // ReadPiece with a facing sheet at z = 1 (conductor 2) whose edge tapers at rate 0.2.
  SheetMetal facing;
  facing.edge = {{{{0.0, -2.0, 1.0}, {10.0, 0.0, 1.0}}},
                 {{{0.0, 1.0, 1.0}, {10.0, 1.0, 1.0}}}};
  AddQuad(facing, {{{0.0, -2.0, 1.0}, {10.0, 0.0, 1.0}, {10.0, 1.0, 1.0}, {0.0, 1.0, 1.0}}},
          2, 0);
  const std::vector<SubStretchReading> r = ReadPiece(piece, f, own, &facing, {}, {}, {}, p);
  REQUIRE(r.size() == 1);  // no event inside the piece: one sub-stretch
  CHECK((r[0].span.s_ev0 == 0.0 && r[0].span.s_ev1 == 10.0 && r[0].own_conductor == 0));
  REQUIRE(r[0].metal.size() == 3);
  CHECK((r[0].metal[0].sheet == 0 && r[0].metal[0].relation == kRelationSame));
  CHECK((r[0].metal[1].sheet == 0 && r[0].metal[1].relation == kRelationOther));
  const MetalInterval &g = r[0].metal[2];
  CHECK((g.sheet == 1 && g.conductor == 2 && g.relation == kRelationOther));
  CHECK(
      (g.x_lo == Catch::Approx(-1.0) && g.x_hi == 1.0 && g.rate_lo == Catch::Approx(0.2)));
  CHECK(r[0].v == Catch::Approx(0.2));
  CHECK(r[0].n_cells == 200);  // ceil(4 x 0.2 x 10 / 0.04)
}
TEST_CASE("IdentificationV2 stations: the two sheets and the image entries",
          "[identificationv2][Serial]")
{
  // The facing sheet: the nearest other layer within kModelCutR R (R = 1.9: 8.38).
  const std::vector<std::array<double, 2>> ext = {{0.0, 0.0}, {4.8, 4.8}, {20.0, 20.0}};
  StationSheets sh = StationSheetsOf(ext, 0.3, 1.9, 0.5);  // within link of layer 0
  CHECK((sh.own == 0 && sh.facing == 1 && sh.z_facing == 4.8));
  sh = StationSheetsOf(ext, 4.8, 1.9, 0.5);  // layer 2 lies 15.2 away: beyond the reach
  CHECK((sh.own == 1 && sh.facing == 0 && sh.z_facing == 0.0));
  sh = StationSheetsOf(ext, 20.0, 1.9, 0.5);
  CHECK((sh.own == 2 && sh.facing == -1 && std::isnan(sh.z_facing)));
  const std::vector<std::array<double, 2>> tie = {{-2.0, -2.0}, {0.0, 0.0}, {2.0, 2.0}};
  sh = StationSheetsOf(tie, 0.0, 1.0, 0.5);  // equal gaps: the lower plane
  CHECK((sh.own == 1 && sh.facing == 0 && sh.z_facing == -2.0));
  const std::vector<std::array<double, 2>> wide = {{0.0, 0.4}, {3.0, 3.6}};
  sh = StationSheetsOf(wide, 3.3, 1.0, 0.5);  // the other extent's nearer end
  CHECK((sh.own == 1 && sh.facing == 0 && sh.z_facing == 0.4));
  sh = StationSheetsOf(wide, 9.0, 2.0, 0.5);  // R = 2: both within 8.82, 3.6 nearer
  CHECK((sh.own == -1 && sh.facing == 1 && sh.z_facing == 3.6));
  // The image entries at x = (5, 0, 0), u = +x, n_m = +y (n_items 4: owners 4.. are images
  // 0.., parities -1, 0, +1).
  const KeptPolyline kp = Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false);
  const PieceFrame f =
      PieceFrameOf(kp, {{0.0, 1.0, 0.0}}, StretchPieces(kp, 0.0, 10.0, 0.0)[0]);
  ImageSet im;
  im.parity = {-1, 0, 1};
  im.seg_a = {{4.0, 1.0, 0.5},  {4.0, -1.0, 0.0}, {4.0, 2.0, 0.0}, {4.0, -2.0, 1.0},
              {5.0, -2.0, 1.0}, {4.0, 4.0, 0.0},  {6.0, 0.0, 0.0}};
  im.seg_b = {{6.0, 1.0, 0.5},  {6.0, -1.0, 0.0}, {6.0, 2.0, 0.0}, {5.0, -2.0, 1.0},
              {6.0, -2.0, 1.0}, {6.0, 4.0, 0.0},  {7.0, 0.0, 0.0}};
  im.seg_owner = {4, 2, 5, 6, 6, 4, 4};  // 2: a continued line's (not an image)
  const std::vector<std::size_t> all = {0, 1, 2, 3, 4, 5, 6};
  std::vector<ImageEntry> e;
  StationImages(im, 4, all, {5.0, 0.0, 0.0}, f, 3.0, e);
  REQUIRE(e.size() == 2);  // the shared end at x = 5 once; |x| = 4 beyond the box
  CHECK((e[0].x == 1.0 && e[0].h == 0.5 && e[0].parity == -1));
  CHECK((e[1].x == -2.0 && e[1].h == 1.0 && e[1].parity == 1));
}

TEST_CASE("IdentificationV2 stations: the lists of the homes and of a 3D claim",
          "[identificationv2][Serial]")
{
  // Chain 0: (0,0,0) -> (10,0,0) -> (20,0,0), metal +y; chain 1: a loop of length 40 at
  // y = 30..40 with no metal near it. Layer 0 (z = 0): the own strip y in [0, 2] (conductor
  // 0, PEC) and a taper of conductor 1 (Ls) from y = 2.4 + 0.02 x to y = 5 (inside the box
  // all along: no event); layer 1 (z
  // = 1.5, within kModelCutR R, R = 1): a strip y in [-1, 1] of conductor 2.
  const StationParams p{3.0, 0.2, 1e-9};
  const std::vector<KeptPolyline> kept = {
      Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {20.0, 0.0, 0.0}}, false),
      Polyline({{0.0, 30.0, 0.0}, {10.0, 30.0, 0.0}, {10.0, 40.0, 0.0}, {0.0, 40.0, 0.0}},
               true)};
  const std::vector<std::vector<Point3>> n_metal = {
      {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}},
      {{0.0, 1.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}}};
  SheetMetal own, facing;
  own.edge = {{{{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}}},
              {{{0.0, 2.0, 0.0}, {20.0, 2.0, 0.0}}},
              {{{0.0, 2.4, 0.0}, {20.0, 2.8, 0.0}}}};
  AddQuad(own, {{{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}, {20.0, 2.0, 0.0}, {0.0, 2.0, 0.0}}}, 0,
          0);
  AddQuad(own, {{{0.0, 2.4, 0.0}, {20.0, 2.8, 0.0}, {20.0, 5.0, 0.0}, {0.0, 5.0, 0.0}}}, 1,
          1);
  facing.edge = {{{{0.0, -1.0, 1.5}, {20.0, -1.0, 1.5}}},
                 {{{0.0, 1.0, 1.5}, {20.0, 1.0, 1.5}}}};
  AddQuad(facing,
          {{{0.0, -1.0, 1.5}, {20.0, -1.0, 1.5}, {20.0, 1.0, 1.5}, {0.0, 1.0, 1.5}}}, 2, 0);
  const std::vector<std::array<double, 2>> extent = {{0.0, 0.0}, {1.5, 1.5}};
  // One image segment crossing the plane x = 17 (image 0 of parity -1; n_items 5) and a
  // continued line's segment beside it (owner 3: not an image).
  ImageSet im;
  im.parity = {-1};
  im.seg_a = {{16.5, -1.0, 0.5}, {16.5, 1.0, 0.5}};
  im.seg_b = {{17.5, -1.0, 0.5}, {17.5, 1.0, 0.5}};
  im.seg_owner = {5, 3};
  StationSources src;
  src.kept = &kept;
  src.n_metal = &n_metal;
  src.sheet_metal = [&](const PieceFrame &, std::int32_t layer)
  {
    return (layer == 0) ? own : (layer == 1) ? facing : SheetMetal{};
  };
  src.extent = extent;
  src.link = 0.5;
  src.R = 1.0;
  src.images = &im;
  src.n_items = 5;
  // Claims (chain, t0_k) order: chain 0 [0, 12) S_TAPER, [12, 16) TAPER_NB (sections),
  // [16, 20] TRUNC_COND (not a section); chain 1 [-5, 5] (a section across the start).
  ClaimSet claims;
  claims.chain = {0, 0, 0, 1};
  claims.t0_k = {0.0, 12.0, 16.0, -5.0};
  claims.t1_k = {12.0, 16.0, 20.0, 5.0};
  claims.section = {1, 1, 0, 1};
  claims.flags = {kClaimSTaper, kClaimTaperNb, kClaimTruncCond, 0};
  SectionHomes homes;  // home 0: claims 0, 1 on [0, 16]; home 1: claim 3, the span wraps
  homes.span_off = {0, 1, 2};
  homes.span_chain = {0, 1};
  homes.span_xi0 = {0.0, 35.0};
  homes.span_xi1 = {16.0, 5.0};
  homes.claim_off = {0, 2, 3};
  homes.claim = {0, 1, 3};
  const StationLists L = BuildStationLists(homes, claims, src, p);
  const StationList &S = L.stations;
  const SubStretches &B = L.subs;
  // Cells: [0, 10] 4 (ceil(4 x 0.02 x 10 / 0.2)), [10, 16] 3, the loop's [35, 40] and [0,
  // 5] 1 each (no metal: v = 0), the 3D claim's [16, 20] 2.
  CHECK(B.n_cells == std::vector<std::int32_t>{4, 3, 1, 1, 2});
  REQUIRE(S.s.size() == 11);
  REQUIRE(B.chain.size() == 5);
  CHECK(B.station0 == std::vector<std::int64_t>{0, 4, 7, 8, 9});
  CHECK(S.claim_kind == std::vector<std::uint8_t>{0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1});
  CHECK(S.stretch == std::vector<std::int32_t>{0, 0, 0, 0, 0, 0, 0, 1, 1, 2, 2});
  CHECK(S.claim == std::vector<std::int32_t>{0, 0, 0, 0, 0, 1, 1, 3, 3, 2, 2});
  CHECK(S.flags == std::vector<std::uint8_t>{4, 4, 4, 4, 4, 8, 8, 0, 0, 16, 16});
  CHECK(S.sub_stretch == std::vector<std::int32_t>{0, 0, 0, 0, 1, 1, 1, 2, 3, 4, 4});
  CHECK((L.no_claim == 0 && L.no_own_interval == 2));
  // The cells partition each stretch with ONE stored number at each shared end; a station
  // at each cell's midpoint, on the kept polyline, in its sub-stretch.
  for (std::size_t i = 0; i < S.s.size(); i++)
  {
    const std::size_t b = static_cast<std::size_t>(S.sub_stretch[i]);
    CHECK((B.s_ev0[b] <= S.s_lo[i] && S.s_lo[i] < S.s_hi[i] && S.s_hi[i] <= B.s_ev1[b]));
    CHECK(S.s[i] == 0.5 * (S.s_lo[i] + S.s_hi[i]));
    CHECK((std::isnan(S.kR[i]) && std::isnan(S.kap[i])));  // kR not given: NaN (E12)
  }
  for (const std::size_t i : {0, 1, 2, 3, 4, 5, 9})
  {
    CHECK(S.s_hi[i] == S.s_lo[i + 1]);
  }
  CHECK((S.s_lo[0] == 0.0 && S.s_hi[6] == 16.0 && S.s_lo[9] == 16.0 && S.s_hi[10] == 20.0));
  CHECK((S.s[7] == 37.5 && S.s[8] == 2.5 && S.s[9] == 17.0));
  CHECK((S.x[5] == Point3{13.0, 0.0, 0.0} && S.x[7] == Point3{0.0, 32.5, 0.0}));
  CHECK((S.u[7] == Point3{0.0, -1.0, 0.0} && S.n_m[7] == Point3{1.0, 0.0, 0.0}));
  CHECK(S.n_z[7] == Point3{0.0, 0.0, 1.0});
  // Erratum E5's node ids: chain 0's kept node 1 between sub-stretches 0 and 1; the loop's
  // closing node 0 between 2 and 3; a stretch end -1.
  CHECK((B.ev_kind1[0] == kEventKeptNode && B.ev_node1[0] == 1 && B.ev_node0[1] == 1));
  CHECK((B.ev_node1[2] == 0 && B.ev_node0[3] == 0 && B.ev_kind0[3] == kEventKeptNode));
  CHECK((B.ev_node0[0] == -1 && B.ev_kind0[0] == kEventStretchEnd && B.ev_node1[4] == -1));
  // The content: own strip (SAME), taper (OTHER, Ls), facing strip (OTHER) at every station
  // of chain 0, moved by its exact rate; none on the loop.
  CHECK(S.m_off == std::vector<std::int64_t>{0, 3, 6, 9, 12, 15, 18, 21, 21, 21, 24, 27});
  CHECK(B.r_off == std::vector<std::int64_t>{0, 6, 12, 12, 12, 18});
  CHECK(
      (B.rate[2] == Catch::Approx(0.02) && B.v[0] == Catch::Approx(0.02) && B.v[2] == 0.0));
  for (const std::size_t i : {0, 3, 4, 6, 9, 10})
  {
    const std::size_t m = static_cast<std::size_t>(S.m_off[i]);
    CHECK((S.m_sheet[m] == 0 && S.m_sheet[m + 1] == 0 && S.m_sheet[m + 2] == 1));
    CHECK((S.m_relation[m] == 1 && S.m_relation[m + 1] == 2 && S.m_relation[m + 2] == 2));
    CHECK((S.m_conductor[m + 1] == 1 && S.m_law[m + 1] == 1 && S.m_conductor[m + 2] == 2));
    CHECK((S.m_x_lo[m] == 0.0 && S.m_x_hi[m] == 2.0 && S.m_x_hi[m + 1] == 3.0));
    CHECK(S.m_x_lo[m + 1] == Catch::Approx(2.4 + 0.02 * S.s[i]).epsilon(0.0).margin(1e-13));
    CHECK((S.m_x_lo[m + 2] == -1.0 && S.m_x_hi[m + 2] == 1.0));
    // Exact against the section test's reading at the station itself.
    const PieceFrame f = PieceFrameOf(
        kept[0], n_metal[0], StretchPieces(kept[0], S.s[i], S.s[i] + 0.5, p.tau_id)[0]);
    const auto direct = SheetIntervals(own, f, 0.0, p.a, true, p.tau_id);
    CHECK(S.m_x_lo[m + 1] == Catch::Approx(direct[1].x_lo).epsilon(0.0).margin(1e-13));
    CHECK(S.h_facing[i] == 1.5);
  }
  CHECK(S.h_facing[7] == 1.5);  // the loop's sheets are chain 0's: layer 1 faces it
  // The facing sheet at 4 R (R = 0.375: layer 1 lies 1.5 = 4 R away, between 3 R and
  // kModelCutR R; the code review's MAJOR-2): m_sheet 1 and h_facing; at R = 0.34 (1.5 =
  // 4.412 R, just beyond kModelCutR R = 4.4105 R): none.
  StationSources far = src;
  far.R = 0.375;
  const StationList S4 = BuildStationLists(homes, claims, far, p).stations;
  const std::size_t m4 = static_cast<std::size_t>(S4.m_off[0]);
  CHECK(
      (S4.m_off[1] - S4.m_off[0] == 3 && S4.m_sheet[m4 + 2] == 1 && S4.h_facing[0] == 1.5));
  far.R = 0.34;
  const StationList S5 = BuildStationLists(homes, claims, far, p).stations;
  CHECK((S5.m_off[1] - S5.m_off[0] == 2 && std::isnan(S5.h_facing[0])));
  // The image entry on the plane x = 17 only (station 9); no wall (none given).
  CHECK(S.i_off == std::vector<std::int64_t>{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1});
  CHECK((S.i_x[0] == -1.0 && S.i_h[0] == 0.5 && S.i_parity[0] == -1));
  CHECK((S.w_off == std::vector<std::int64_t>(12, 0) && S.w_seg.empty()));
  CHECK((B.wall == std::vector<std::uint8_t>(5, 0) && B.n_m[4] == Point3{0.0, 1.0, 0.0}));
  // kR from P2's reading where it reads SECTION (a test's stand-in: chain 0 below s = 12),
  // NaN elsewhere; kap = kR / R.
  src.kR = [](std::int32_t chain, double s)
  { return (chain == 0 && s < 12.0) ? 0.25 : std::numeric_limits<double>::quiet_NaN(); };
  src.R = 2.0;
  const StationLists K = BuildStationLists(homes, claims, src, p);
  CHECK((K.stations.kR[4] == 0.25 && K.stations.kap[4] == 0.125));
  CHECK((std::isnan(K.stations.kR[5]) && std::isnan(K.stations.kap[9])));
  // R = 2 moves the reach to 8.82 but not the sheets: the same stations.
  CHECK(K.stations.s == S.s);
}

TEST_CASE("IdentificationV2 stations: the station files", "[identificationv2][Serial]")
{
  // Two stations of one sub-stretch, one metal interval each, no wall, one image entry.
  StationLists L;
  StationList &S = L.stations;
  S.claim_kind = {0, 0};
  S.stretch = S.claim = S.chain = S.sub_stretch = {0, 0};
  S.s = {0.25, 0.75};
  S.s_lo = {0.0, 0.5};
  S.s_hi = {0.5, 1.0};
  S.x = {{0.25, 0.0, 0.0}, {0.75, 0.0, 0.0}};
  S.u = {{1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
  S.n_m = {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};
  S.n_z = {{0.0, 0.0, 1.0}, {0.0, 0.0, 1.0}};
  S.kap = S.kR = {std::numeric_limits<double>::quiet_NaN(), 0.5};
  S.m_off = {0, 1, 2};
  S.m_sheet = {0, 0};
  S.m_relation = {1, 1};
  S.m_x_lo = {0.0, 0.0};
  S.m_x_hi = {2.0, 2.0};
  S.m_conductor = {3, 3};
  S.m_law = {0, 0};
  S.h_facing = {1.5, 1.5};
  S.w_off = {0, 0, 0};
  S.i_off = {0, 1, 1};
  S.i_x = {-1.0};
  S.i_h = {0.5};
  S.i_parity = {-1};
  S.flags = {4, 4};
  SubStretches &B = L.subs;
  B.chain = B.stretch = {0};
  B.claim_kind = {0};
  B.s_ev0 = {0.0};
  B.s_ev1 = {1.0};
  B.ev_kind0 = B.ev_kind1 = {kEventStretchEnd};
  B.ev_node0 = B.ev_node1 = {-1};
  B.n_m = {{0.0, 1.0, 0.0}};
  B.r_off = {0, 2};
  B.rate = {0.0, 0.0};
  B.v = {0.0};
  B.n_cells = {2};
  B.wall = {0};
  B.station0 = {0};
  const StationFileFacts facts{1.9, 0.02, 3.0, "ab12", "cd34", 4};
  const auto files = StationFiles(L, facts);
  REQUIRE(files.size() == 31 + 16 + 1);  // every field of both lists and the header
  const npy::NpyArray x = npy::ParseNpy(files.at("StationList.x.npy"));
  CHECK((x.descr == "<f8" && x.shape == std::vector<std::size_t>{2, 3}));
  CHECK(x.data == std::string(reinterpret_cast<const char *>(S.x.data()), 48));
  CHECK(npy::ParseNpy(files.at("StationList.flags.npy")).descr == "|u1");
  CHECK(npy::ParseNpy(files.at("StationList.i_parity.npy")).descr == "|i1");
  CHECK(npy::ParseNpy(files.at("StationList.claim.npy")).descr == "<i4");
  CHECK(npy::ParseNpy(files.at("SubStretches.station0.npy")).descr == "<i8");
  const npy::NpyArray w = npy::ParseNpy(files.at("StationList.w_seg.npy"));
  CHECK((w.shape == std::vector<std::size_t>{0, 4} && w.data.empty()));
  CHECK(std::isnan(npy::Float64Values(npy::ParseNpy(files.at("StationList.kap.npy")))[0]));
  // The header: the schema, the facts, the counts and each array's entry.
  const auto h = nlohmann::json::parse(files.at("header.json"));
  CHECK((h["schema"] == "p3b-stations-1" && h["R"] == 1.9 && h["t_R"] == 0.02));
  CHECK((h["delta"] == 0.02 * 1.9 / 8.0 && h["a_R"] == 3.0 && h["n_conductors"] == 4));
  CHECK((h["n_stations"] == 2 && h["n_sub"] == 1 && h["arrays"].size() == 47));
  CHECK((h["mesh_sha256"] == "ab12" && h["identification_digest"] == "cd34"));
  CHECK(h["check_findings"] == nlohmann::json::array());  // P3B-R55 (2): none here
  StationFileFacts told = facts;
  told.check_findings = {"StationList.m_*: a finding (first at row 0; 1 rows)"};
  CHECK(nlohmann::json::parse(StationFiles(L, told).at("header.json"))["check_findings"] ==
        nlohmann::json::array({"StationList.m_*: a finding (first at row 0; 1 rows)"}));
  CHECK(h["units"].get<std::string>().rfind("mesh units", 0) == 0);
  const auto &a23 = h["arrays"][23];  // StationList.w_seg: empty, NumPy's (0, 4)
  CHECK((a23["file"] == "StationList.w_seg.npy" && a23["dtype"] == "<f8"));
  CHECK(a23["sha256"] ==
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
  CHECK((h["arrays"][31]["file"] == "SubStretches.chain.npy" &&
         h["arrays"][31]["list"] == "SubStretches"));
  CHECK(h["arrays"][8]["shape"] == nlohmann::json::array({2, 3}));
  CHECK(h["arrays"][8]["sha256"] == Sha256Hex(x.data));
  // Written through the checked writer, read back byte for byte.
  const auto dir = std::filesystem::temp_directory_path() / "palace-idv2-stations-files";
  std::filesystem::create_directories(dir);
  WriteStationFiles(dir, files);
  for (const auto &[name, bytes] : files)
  {
    std::ifstream in(dir / name, std::ios::binary);
    CHECK(std::string(std::istreambuf_iterator<char>(in), {}) == bytes);
  }
  std::filesystem::remove_all(dir);
}

namespace
{

// The check's fixture: the lists' case with own metal at every station. Chain 0 (0,0,0) ->
// (20,0,0) with its own strip y in [0, 2] (conductor 0), a taper (conductor 1, Ls) and the
// facing strip of layer 1 (conductor 2); the loop chain 1 round the own square [0, 10] x
// [30, 40] (conductor 3); one image segment crossing x = 17.
struct CheckFixture
{
  StationParams p{3.0, 0.2, 1e-9};
  std::vector<KeptPolyline> kept = {
      Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {20.0, 0.0, 0.0}}, false),
      Polyline({{0.0, 30.0, 0.0}, {10.0, 30.0, 0.0}, {10.0, 40.0, 0.0}, {0.0, 40.0, 0.0}},
               true)};
  std::vector<std::vector<Point3>> n_metal = {
      {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}},
      {{0.0, 1.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}}};
  ClaimSet claims;
  StationLists lists;
  CheckFixture();
};

CheckFixture::CheckFixture()
{
  SheetMetal own, facing;
  own.edge = {
      {{{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}}},    {{{0.0, 2.0, 0.0}, {20.0, 2.0, 0.0}}},
      {{{0.0, 2.4, 0.0}, {20.0, 2.8, 0.0}}},    {{{0.0, 30.0, 0.0}, {10.0, 30.0, 0.0}}},
      {{{10.0, 30.0, 0.0}, {10.0, 40.0, 0.0}}}, {{{10.0, 40.0, 0.0}, {0.0, 40.0, 0.0}}},
      {{{0.0, 40.0, 0.0}, {0.0, 30.0, 0.0}}}};
  AddQuad(own, {{{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}, {20.0, 2.0, 0.0}, {0.0, 2.0, 0.0}}}, 0,
          0);
  AddQuad(own, {{{0.0, 2.4, 0.0}, {20.0, 2.8, 0.0}, {20.0, 5.0, 0.0}, {0.0, 5.0, 0.0}}}, 1,
          1);
  AddQuad(own, {{{0.0, 30.0, 0.0}, {10.0, 30.0, 0.0}, {10.0, 40.0, 0.0}, {0.0, 40.0, 0.0}}},
          3, 0);
  facing.edge = {{{{0.0, -1.0, 1.5}, {20.0, -1.0, 1.5}}},
                 {{{0.0, 1.0, 1.5}, {20.0, 1.0, 1.5}}}};
  AddQuad(facing,
          {{{0.0, -1.0, 1.5}, {20.0, -1.0, 1.5}, {20.0, 1.0, 1.5}, {0.0, 1.0, 1.5}}}, 2, 0);
  const std::vector<std::array<double, 2>> extent = {{0.0, 0.0}, {1.5, 1.5}};
  ImageSet im;
  im.parity = {-1};
  im.seg_a = {{16.5, -1.0, 0.5}};
  im.seg_b = {{17.5, -1.0, 0.5}};
  im.seg_owner = {5};
  StationSources src;
  src.kept = &kept;
  src.n_metal = &n_metal;
  src.sheet_metal = [&](const PieceFrame &, std::int32_t layer)
  {
    return (layer == 0) ? own : (layer == 1) ? facing : SheetMetal{};
  };
  src.extent = extent;
  src.link = 0.5;
  src.R = 1.0;
  src.images = &im;
  src.n_items = 5;
  // Chain 0: [0, 12) S_TAPER, [12, 16) TAPER_NB (home 0), [16, 20] TRUNC_COND (a 3D claim);
  // chain 1: [-5, 5] (home 1, its span wrapping the loop's start).
  claims.chain = {0, 0, 0, 1};
  claims.t0_k = {0.0, 12.0, 16.0, -5.0};
  claims.t1_k = {12.0, 16.0, 20.0, 5.0};
  claims.t0_r = claims.t0_k;
  claims.t1_r = claims.t1_k;
  claims.section = {1, 1, 0, 1};
  claims.flags = {kClaimSTaper, kClaimTaperNb, kClaimTruncCond, 0};
  SectionHomes homes;
  homes.span_off = {0, 1, 2};
  homes.span_chain = {0, 1};
  homes.span_xi0 = {0.0, 35.0};
  homes.span_xi1 = {16.0, 5.0};
  homes.claim_off = {0, 2, 3};
  homes.claim = {0, 1, 3};
  lists = BuildStationLists(homes, claims, src, p);
}

// A planted fault (check_stations.py's _plants form): the words one finding must hold and
// the change, made on a copy of the lists.
struct Plant
{
  const char *finding;
  std::function<void(StationLists &)> change;
};

bool Finds(const StationCheck &c, const char *words)
{
  return std::any_of(c.findings.begin(), c.findings.end(), [&](const std::string &f)
                     { return f.find(words) != std::string::npos; });
}

}  // namespace

TEST_CASE("IdentificationV2 stations: the check of a complete station record",
          "[identificationv2][Serial]")
{
  const CheckFixture fx;
  const StationLists &L = fx.lists;
  REQUIRE(L.stations.s.size() == 11);
  REQUIRE(L.subs.n_cells == std::vector<std::int32_t>{4, 3, 1, 1, 2});
  REQUIRE(L.stations.i_off ==
          std::vector<std::int64_t>{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1});
  CHECK((L.no_own_interval == 0 && L.no_claim == 0));
  // A complete record: no finding. The loop's canonical start between stations 7 ([35, 40])
  // and 8 ([0, 5]) is a shared end (both sides kept node 0); every kap NaN (no kR given),
  // counted by claim kind with the cells' length (erratum E12): T1 9 stations, 16 + 10; 3D
  // 2, 4.
  const StationCheck ok = CheckStationLists(L, fx.claims, fx.kept, fx.p, 4);
  for (const auto &f : ok.findings)
  {
    UNSCOPED_INFO(f);
  }
  CHECK(ok.findings.empty());
  CHECK((L.stations.s_hi[7] == 40.0 && L.stations.s_lo[8] == 0.0));
  CHECK((ok.kap_nan[0] == 9 && ok.kap_nan[1] == 2));
  CHECK((ok.kap_nan_length[0] == Catch::Approx(26.0) &&
         ok.kap_nan_length[1] == Catch::Approx(4.0)));
  // A caller's kR at station 0 (kap = kR / R) is finite and not counted; a conductor id at
  // n_conductors is outside.
  StationLists given = L;
  given.stations.kap[0] = given.stations.kR[0] = 0.5;
  const StationCheck one = CheckStationLists(given, fx.claims, fx.kept, fx.p, 4);
  CHECK((one.findings.empty() && one.kap_nan[0] == 8));
  CHECK(one.kap_nan_length[0] == Catch::Approx(26.0 - 2.5));
  CHECK(
      Finds(CheckStationLists(L, fx.claims, fx.kept, fx.p, 3), "StationList.m_conductor"));
  // One planted fault a rule, each named by its field (the recorder's twelve and the
  // C++'s).
  const double inf = std::numeric_limits<double>::infinity();
  const std::vector<Plant> plants = {
      {"StationList.s_lo: a cell", [&](StationLists &l)
       { l.stations.s_lo[1] = std::nextafter(l.stations.s_lo[1], inf); }},
      {"StationList.s_lo: a cell",  // the loop's start no longer at 0: not exempt
       [&](StationLists &l) { l.stations.s_lo[8] = std::nextafter(0.0, inf); }},
      {"StationList.s_hi - s_lo", [](StationLists &l) { l.stations.s_hi[0] = 0.0; }},
      {"StationList.n_m: not its sub-stretch's",
       [](StationLists &l) { l.stations.n_m[0][1] = -1.0; }},
      {"StationList.m_conductor",
       [](StationLists &l) { l.stations.m_conductor[0] += 1000000; }},
      {"StationList.flags bits 0-1", [](StationLists &l) { l.stations.flags[0] ^= 1; }},
      {"(SubStretches.rate)", [](StationLists &l) { l.subs.rate[0] += 1e-3; }},
      {"SubStretches.ev_node0 / ev_node1", [](StationLists &l) { l.subs.ev_node0[0] = 3; }},
      {"SubStretches.n_cells: not",
       [](StationLists &l) { l.subs.v[0] = 2.0 * l.subs.v[0] + 1.0; }},
      {"no claim holds", [](StationLists &l) { l.stations.claim[10] = -1; }},
      {"StationList.sub_stretch", [](StationLists &l) { l.stations.sub_stretch[0] += 1; }},
      {"not sorted", [](StationLists &l) { l.stations.stretch[0] = 1 << 30; }},
      {"StationList.flags bits 2-4",
       [](StationLists &l) { l.stations.flags[0] ^= kStationTruncCond; }},
      {"StationList.i_parity", [](StationLists &l) { l.stations.i_parity[0] = 0; }},
      {"StationList.i_x / i_h", [](StationLists &l) { l.stations.i_x[0] = 10.0; }},
      {"StationList.kap / kR", [](StationLists &l) { l.stations.kap[0] = 0.5; }},
      {"StationList.x: not the chain's kept point",
       [](StationLists &l) { l.stations.x[0][2] += 1e-3; }},
      {"a 3D stretch's station", [](StationLists &l) { l.stations.claim[9] = 0; }},
      {"StationList.m_relation / m_law / m_sheet",
       [](StationLists &l) { l.stations.m_relation[0] = 3; }},
      {"no own-sheet interval", [](StationLists &l) { l.stations.m_x_lo[0] = 0.5; }},
      {"a value not finite (kap", [](StationLists &l)
       { l.stations.u[0][0] = std::numeric_limits<double>::quiet_NaN(); }},
      {"SubStretches.wall: not",
       [](StationLists &l) { l.subs.wall[0] = kStationWallInside; }},
      {"SubStretches.s_ev0: an event not shared",
       [&](StationLists &l) { l.subs.s_ev0[1] = std::nextafter(l.subs.s_ev0[1], inf); }},
      {"SubStretches.ev_kind0: a stretch's first",
       [](StationLists &l) { l.subs.ev_kind0[0] = kEventMetalNode; }},
      {"StationList.m_off: not a CSR",
       [](StationLists &l) { l.stations.m_off.back() += 1; }},
      {"StationList sizes", [](StationLists &l) { l.stations.chain.pop_back(); }},
      {"SubStretches.n_cells: their sum", [](StationLists &l) { l.subs.n_cells[0] += 1; }},
      {"no claim holds", [](StationLists &l) { l.stations.claim[0] = -1; }},
      {"StationList.claim: not an id",
       [](StationLists &l) { l.stations.claim[0] = 1 << 30; }},
      // Sub-stretch 0 gives its stations to 1: a finding names sub-stretch 0, of no
      // station.
      {"SubStretches.n_cells: not max(1, ceil", [](StationLists &l)
       {
         l.subs.n_cells[1] += l.subs.n_cells[0];
         l.subs.n_cells[0] = 0;
         l.subs.station0[1] = l.subs.station0[0];
         for (auto &s : l.stations.sub_stretch)
         {
           s = (s == 0) ? 1 : s;
         }
       }}};
  // A finding that names no row (a size, a CSR's offsets, the n_cells sum) or rows that
  // hold no claim (a claim below 0 or not an id; a sub-stretch of no station) is marked so
  // (the stage then flags every claim: MINORS-OWED 81); every other rule names its rows'
  // claims.
  const auto rowless = [](const std::string &finding)
  {
    return finding == "StationList.m_off: not a CSR" || finding == "StationList sizes" ||
           finding == "SubStretches.n_cells: their sum" || finding == "no claim holds" ||
           finding == "StationList.claim: not an id" ||
           finding == "SubStretches.n_cells: not max(1, ceil";
  };
  CHECK(!ok.rowless_finding);
  for (const Plant &plant : plants)
  {
    StationLists bad = L;
    plant.change(bad);
    const StationCheck c = CheckStationLists(bad, fx.claims, fx.kept, fx.p, 4);
    INFO(plant.finding);
    CHECK(Finds(c, plant.finding));
    CHECK(c.rowless_finding == rowless(plant.finding));
  }
  // A broken size stops the rest: one finding.
  StationLists cut = L;
  cut.subs.wall.pop_back();
  const StationCheck sized = CheckStationLists(cut, fx.claims, fx.kept, fx.p, 4);
  CHECK((sized.findings.size() == 1 && Finds(sized, "SubStretches sizes")));
  CHECK((sized.rowless_finding && sized.claims.empty()));
}

TEST_CASE("IdentificationV2 stations: the wall traces at a station",
          "[identificationv2][Serial]")
{
  // The piece along x from the origin, n_m = +y, n_z = +z; the station's plane x = 5; a
  // = 3.
  const PieceFrame f{
      {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 10.0};
  const auto face = [](Point3 p, Point3 q, Point3 r, std::int64_t interface)
  { return WallFace{{p, q, r}, {0.0, 0.0, 1.0}, interface, 1, false}; };
  const std::vector<WallFace> faces = {
      // 0, 1: a wall y = 1.5, z in [-2, 0] (interface 7): two traces, one line, touching.
      face({0.0, 1.5, -2.0}, {10.0, 1.5, -2.0}, {10.0, 1.5, 0.0}, 7),
      face({0.0, 1.5, -2.0}, {10.0, 1.5, 0.0}, {0.0, 1.5, 0.0}, 7),
      // 2, 3: its floor z = -2, y in [1.5, 5]: clipped at x = a; face 3 beyond the box.
      face({0.0, 1.5, -2.0}, {10.0, 1.5, -2.0}, {10.0, 5.0, -2.0}, 7),
      face({0.0, 1.5, -2.0}, {10.0, 5.0, -2.0}, {0.0, 5.0, -2.0}, 7),
      // 4: crossed at a corner on the plane (interface 9): its two edge crossings.
      face({5.0, -1.0, -1.0}, {4.0, -2.0, -1.0}, {6.0, -2.0, 0.0}, 9),
      // 5: touching the plane at a corner from the - side: a point, none; 6: above the box.
      face({5.0, 0.0, -1.0}, {4.0, 0.0, -2.0}, {4.0, 1.0, -1.0}, 9),
      face({4.0, 0.0, 5.0}, {6.0, 0.0, 5.0}, {6.0, 1.0, 6.0}, 9),
      // 7, 8: one line y = -2.5 of interface 8 with a gap of 0.25: two segments.
      face({0.0, -2.5, -1.0}, {10.0, -2.5, -1.0}, {10.0, -2.5, 0.0}, 8),
      face({0.0, -2.5, -0.25}, {10.0, -2.5, -0.25}, {10.0, -2.5, 0.75}, 8)};
  const std::vector<std::int32_t> ids = {0, 1, 2, 3, 4, 5, 6, 7, 8};
  const WallTraces w = WallTracesAt(faces, ids, f, 5.0, 3.0, 1e-9);
  // Ordered by (interface, angle, offset): 7's floor (angle 0), 7's wall (pi / 2), 8's two
  // pieces of one line in their order along it, 9's corner-crossed face.
  REQUIRE(w.trace.size() == 5);
  const std::vector<std::array<double, 4>> seg = {{1.5, -2.0, 3.0, -2.0},
                                                  {1.5, -2.0, 1.5, 0.0},
                                                  {-2.5, -1.0, -2.5, -0.5},
                                                  {-2.5, -0.25, -2.5, 0.25},
                                                  {-1.0, -1.0, -2.0, -0.5}};
  const std::vector<std::vector<std::int32_t>> by = {{2}, {0, 1}, {7}, {8}, {4}};
  for (std::size_t k = 0; k < seg.size(); k++)
  {
    for (std::size_t q = 0; q < 4; q++)
    {
      CHECK(w.trace[k].seg[q] == Catch::Approx(seg[k][q]).epsilon(0.0).margin(1e-12));
    }
    CHECK(w.trace[k].face == by[k]);
  }
  // One bend: 7's floor and wall meet at (1.5, -2); 8's pieces do not touch.
  CHECK(w.bent == 1);
  // The plane x = 10 through corners of faces 0-3: a corner on the plane counts on its +
  // side, so faces 0 and 2 give their whole traces and faces 1 and 3 a point (none).
  const WallTraces w0 =
      WallTracesAt(faces, std::vector<std::int32_t>{0, 1, 2, 3}, f, 10.0, 3.0, 1e-9);
  REQUIRE(w0.trace.size() == 2);
  CHECK((w0.trace[0].face == std::vector<std::int32_t>{2} &&
         w0.trace[1].face == std::vector<std::int32_t>{0} && w0.bent == 1));
  CHECK((w0.trace[1].seg == std::array<double, 4>{1.5, -2.0, 1.5, 0.0}));
  // None near: empty.
  CHECK(WallTracesAt(faces, std::vector<std::int32_t>{5, 6}, f, 5.0, 3.0, 1e-9)
            .trace.empty());
}

TEST_CASE("IdentificationV2 stations: the wall faces of gathered triangles",
          "[identificationv2][Serial]")
{
  // Materials: 0 vacuum, 1 substrate, 2 the substrate's permittivity again, 3 crossing 0's.
  const std::vector<std::array<double, 3>> eps = {
      {1.0, 1.0, 1.0}, {11.7, 11.7, 11.7}, {11.7, 11.7, 11.7}, {2.0, 0.5, 2.0}};
  const double X = 20.0, R = 1.0, tau = FilterTolerance(X, R);
  BoundaryTriangles g;
  const auto add = [&](const Point3 &p, const Point3 &q, const Point3 &r, std::uint8_t kind,
                       int m0, int m1)
  {
    for (const Point3 &x : {p, q, r})
    {
      g.xyz.insert(g.xyz.end(), x.begin(), x.end());
    }
    g.attribute.push_back(kind == kKindUntagged ? 0 : 5);
    g.kind.push_back(kind);
    g.material.insert(g.material.end(), {m0, m1});
  };
  constexpr std::uint8_t U = kKindUntagged;
  // The wall x = 1 under the sheet z = 0 (vacuum at x < 1; the pack winds a face out of
  // element[0]): two faces, the second also from another rank (winding and materials
  // swapped); a wall whose two copies disagree; a TAGGED wall (wound out of element[0] as
  // an untagged face: P1's pack, ruling P3B-R45) and its untagged copy.
  add({1.0, 0.0, -1.0}, {1.0, 2.0, -1.0}, {1.0, 2.0, 0.0}, U, 0, 1);
  add({1.0, 0.0, -1.0}, {1.0, 2.0, 0.0}, {1.0, 0.0, 0.0}, U, 0, 1);
  add({1.0, 0.0, -1.0}, {1.0, 0.0, 0.0}, {1.0, 2.0, 0.0}, U, 1, 0);
  add({1.0, 4.0, -1.0}, {1.0, 6.0, -1.0}, {1.0, 6.0, 0.0}, U, 0, 1);
  add({1.0, 4.0, -1.0}, {1.0, 6.0, -1.0}, {1.0, 6.0, 0.0}, U, 1, 0);
  add({1.0, 8.0, -1.0}, {1.0, 10.0, -1.0}, {1.0, 10.0, 0.0}, 0, 0, 1);
  add({1.0, 8.0, -1.0}, {1.0, 10.0, -1.0}, {1.0, 10.0, 0.0}, U, 1, 0);
  // In the sheet plane: none. A floor 0.6 below (beyond link; substrate below) and its copy
  // with a corner tau / 4 off; a wall beyond a; an equal pair; a crossing pair.
  add({2.0, 0.0, 0.0}, {3.0, 0.0, 0.0}, {3.0, 1.0, 0.0}, U, 0, 1);
  add({2.0, 2.0, -0.6}, {3.0, 2.0, -0.6}, {3.0, 3.0, -0.6}, U, 1, 0);
  add({2.0 + tau / 4, 2.0, -0.6}, {3.0, 2.0, -0.6}, {3.0, 3.0, -0.6}, U, 1, 0);
  add({4.0, 0.0, -10.0}, {4.0, 1.0, -10.0}, {4.0, 1.0, -9.0}, U, 0, 1);
  add({5.0, 0.0, -1.0}, {5.0, 1.0, -1.0}, {5.0, 1.0, 0.0}, U, 1, 2);
  add({6.0, 0.0, -1.0}, {6.0, 1.0, -1.0}, {6.0, 1.0, 0.0}, U, 0, 3);
  // A metal triangle and its untagged copy; a one-sided truncation face: none.
  add({7.0, 0.0, -1.0}, {7.0, 1.0, -1.0}, {7.0, 1.0, 0.0}, kKindMetal, 0, 1);
  add({7.0, 0.0, -1.0}, {7.0, 1.0, -1.0}, {7.0, 1.0, 0.0}, U, 0, 1);
  add({8.0, 0.0, -1.0}, {8.0, 1.0, -1.0}, {8.0, 1.0, 0.0}, kKindTruncation, 0, -1);
  const EdgeClassification c = ClassifyBoundaryTriangles(g, X, R);
  // Beside the classified copies: a face of three collinear welded nodes (zero area) and
  // one with a corner of no welded node.
  add({1.0, 0.0, -1.0}, {1.0, 2.0, -1.0}, {1.0, 4.0, -1.0}, U, 0, 1);
  add({1.0, 0.0, -1.0}, {1.0, 2.0, -1.0}, {15.0, 15.0, -1.0}, U, 0, 1);
  const std::vector<std::array<double, 2>> extent = {{0.0, 0.0}};
  const WallFaceSet w =
      BuildWallFaces(g, c, extent, 3.0, tau, 0.5, 1e-3 * R, [&](int m) { return eps[m]; });
  CHECK((w.equal == 1 && w.zero_area == 1 && w.crossing == 1 && w.copies_differ == 1 &&
         w.unmatched == 1));
  // In the order of their welded triples: the wall's two faces (the second first), the
  // disagreeing and the tagged wall (its side read as the untagged faces': R45), the floor,
  // the crossing pair; each normal by its corners in that order, so low_side x normal is
  // the vacuum's way: -x, -x, -x, then +z.
  REQUIRE(w.face.size() == 6);
  const std::vector<Point3> normal = {{-1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 0.0, 0.0},
                                      {1.0, 0.0, 0.0},  {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}};
  const std::vector<int> side = {1, -1, 0, -1, 1, 0};
  const std::vector<bool> outline = {true, true, true, true, false, true};
  const std::int64_t key01 = (std::int64_t(1) << 32) | 2;  // classes (0.5, 2, 2) < 1 < 11.7
  for (std::size_t i = 0; i < w.face.size(); i++)
  {
    INFO("face " << i);
    CHECK(w.face[i].normal == normal[i]);
    CHECK(w.face[i].low_side == side[i]);
    CHECK(w.face[i].outline == outline[i]);
    CHECK(w.face[i].interface == ((i < 5) ? key01 : std::int64_t(1)));
  }
  CHECK((w.face[0].corner ==
         std::array<Point3, 3>{{{1.0, 0.0, -1.0}, {1.0, 0.0, 0.0}, {1.0, 2.0, 0.0}}}));
  CHECK((w.face[4].corner[0] == Point3{2.0, 2.0, -0.6}));
  // The outline's reach is tau (P3B-R38 (4)): the floor's farthest corner lies 2 from the
  // extent's lines, on the outline under 2.
  CHECK(BuildWallFaces(g, c, extent, 3.0, tau, 0.5, 2.0, [&](int m) { return eps[m]; })
            .face[4]
            .outline);
  // A face spanning two opposite lines of the extent (y = 0 and y = 10, at x = 2) is NOT on
  // the outline; the walls on the lines x = 1 and x = 3 are (the code review's MINOR-5).
  g = BoundaryTriangles{};
  for (const double x : {1.0, 2.0, 3.0})
  {
    add({x, 0.0, -1.0}, {x, 10.0, -1.0}, {x, 10.0, 0.0}, U, 0, 1);
  }
  const WallFaceSet across =
      BuildWallFaces(g, ClassifyBoundaryTriangles(g, X, R), extent, 3.0, tau, 0.5, 1e-3 * R,
                     [&](int m) { return eps[m]; });
  REQUIRE(across.face.size() == 3);
  CHECK((across.face[0].outline && !across.face[1].outline && across.face[2].outline));
  // The layer rule of one z range: on two layers the lower; a wall's range on none.
  int found = 0;
  const std::vector<std::array<double, 2>> two = {{0.0, 0.0}, {0.3, 0.3}};
  CHECK((LayerOfZRange(0.1, 0.1, two, tau, 0.5, &found) == 0 && found == 2));
  CHECK(LayerOfZRange(-1.0, 0.0, two, tau, 0.5) == -1);
}

TEST_CASE("IdentificationV2 stations: the wall faces of a two-material mesh",
          "[identificationv2][Serial]")
{
  // A tetrahedral block [0, 2]^3 of 2 x 2 x 2 cubes, finalized as Palace's loader does,
  // vacuum (attribute 1) at x < 1 and substrate (attribute 2) beyond, on P1's pack: the
  // faces x = 1 are untagged interface faces, wound out of element[0]; one layer z = 2.
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 2.0, 2.0, 2.0);
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector x;
    serial.GetElementCenter(e, x);
    serial.SetAttribute(e, (x(0) < 1.0) ? 1 : 2);
  }
  serial.SetAttributes();
  serial.Finalize(true, true);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  IoData iodata(Units(1.0, 1.0));
  iodata.domains.materials.emplace_back().attributes = {1};
  iodata.domains.materials.emplace_back().attributes = {2};
  const BoundaryTriangles g = PackLocalTriangles(iodata, mesh).triangles;
  const double X = 2.0, R = 0.1, tau = FilterTolerance(X, R);
  const EdgeClassification c = ClassifyBoundaryTriangles(g, X, R);
  const std::vector<std::array<double, 2>> extent = {{2.0, 2.0}};
  const WallFaceSet w = BuildWallFaces(
      g, c, extent, 3.0, tau, 0.5, 1e-3 * R, [](int m)
      { return (m == 0) ? std::array{1.0, 1.0, 1.0} : std::array{11.7, 11.7, 11.7}; });
  CHECK((w.equal == 0 && w.zero_area == 0 && w.crossing == 0 && w.copies_differ == 0 &&
         w.unmatched == 0));
  REQUIRE(w.face.size() == 8);
  for (const WallFace &f : w.face)
  {
    CHECK((std::abs(f.normal[0]) == 1.0 && f.low_side * f.normal[0] == -1.0));
    CHECK((f.corner[0][0] == 1.0 && f.corner[1][0] == 1.0 && f.corner[2][0] == 1.0));
  }
}

TEST_CASE("IdentificationV2 stations: the walls of a sub-stretch and the box lines",
          "[identificationv2][Serial]")
{
  // The piece along x from the origin, n_m = +y, n_z = +z, L = 10, a = 3.
  const PieceFrame f{
      {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 10.0};
  const double s = 1.0 / std::sqrt(1.01);
  const std::vector<WallFace> faces = {
      // 0, 1: a wall y = 1 + 0.1 x, z in [-2, 0], its vacuum on +normal: one trace a plane.
      {{{{0.0, 1.0, -2.0}, {10.0, 2.0, -2.0}, {10.0, 2.0, 0.0}}}, {-0.1 * s, s, 0.0}, 7, 1},
      {{{{0.0, 1.0, -2.0}, {10.0, 2.0, 0.0}, {0.0, 1.0, 0.0}}}, {-0.1 * s, s, 0.0}, 7, 1},
      // 2, 3: a wall y = -1.5 whose two faces disagree on the side.
      {{{{0.0, -1.5, -2.0}, {10.0, -1.5, -2.0}, {10.0, -1.5, 0.0}}}, {0.0, 1.0, 0.0}, 8, 1},
      {{{{0.0, -1.5, -2.0}, {10.0, -1.5, 0.0}, {0.0, -1.5, 0.0}}}, {0.0, 1.0, 0.0}, 8, -1},
      // 4: a floor z = -2.5 on the outline: no side along n_m.
      {{{{0.0, -2.5, -2.5}, {10.0, -2.5, -2.5}, {10.0, -2.0, -2.5}}},
       {0.0, 0.0, 1.0},
       9,
       1,
       true},
      // 5: a wall y = 1 whose top corner (4, 1, 0) bends its trace's end; 6: from x = 5 on.
      {{{{0.0, 1.0, -2.0}, {10.0, 1.0, -2.0}, {4.0, 1.0, 0.0}}}, {0.0, 1.0, 0.0}, 7, 1},
      {{{{5.0, 2.5, -2.0}, {10.0, 2.5, -2.0}, {10.0, 2.5, 0.0}}}, {0.0, 1.0, 0.0}, 7, 1},
      // 7: a face across the box line (x = 3, h = -3) at along 5; 8: the same at along 12.
      {{{{5.0, 2.0, -4.0}, {5.0, 4.0, -4.0}, {5.0, 3.0, -1.0}}}, {1.0, 0.0, 0.0}, 7, 1},
      {{{{12.0, 2.0, -4.0}, {12.0, 4.0, -4.0}, {12.0, 3.0, -1.0}}}, {1.0, 0.0, 0.0}, 7, 1}};
  // The sub-stretch [2, 6]: at its midpoint x = 4 three traces in (interface, angle) order;
  // the slanted wall's ends move by 0.1, the floor's far end by 0.05 a unit of e.
  const WallReading w =
      ReadWalls(faces, std::vector<std::int32_t>{0, 1, 2, 3, 4}, f, 2.0, 6.0, 3.0, 1e-9);
  REQUIRE(w.seg.size() == 3);
  const std::vector<std::array<double, 4>> seg = {
      {1.4, -2.0, 1.4, 0.0}, {-1.5, -2.0, -1.5, 0.0}, {-2.5, -2.5, -2.3, -2.5}};
  const std::vector<std::array<double, 4>> rate = {
      {0.1, 0.0, 0.1, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.05, 0.0}};
  for (std::size_t i = 0; i < 3; i++)
  {
    INFO("trace " << i);
    for (std::size_t k = 0; k < 4; k++)
    {
      CHECK(w.seg[i][k] == Catch::Approx(seg[i][k]).epsilon(0.0).margin(1e-12));
      CHECK(w.rate[i][k] == Catch::Approx(rate[i][k]).epsilon(0.0).margin(1e-12));
    }
  }
  CHECK((w.side == std::vector<std::int8_t>{1, 0, 0}));
  CHECK((w.flags == std::vector<std::uint8_t>{kStationWallInside, kStationWallInside,
                                              kStationWallOutline}));
  CHECK((!w.curved && w.bent == 0));
  // A wall at 45 degrees (y = 1 + z, z in [-2, 0]; normal (0, -1, 1) / sqrt 2, its vacuum
  // on +normal): |normal . n_m| = 0.71 > kWallSideCos, so it has a side, -1 (the code
  // review's MAJOR-2: a bound of 0.9 would read it 0).
  const double r2 = 1.0 / std::sqrt(2.0);
  const std::vector<WallFace> slope = {
      {{{{0.0, -1.0, -2.0}, {10.0, -1.0, -2.0}, {10.0, 1.0, 0.0}}}, {0.0, -r2, r2}, 7, 1},
      {{{{0.0, -1.0, -2.0}, {10.0, 1.0, 0.0}, {0.0, 1.0, 0.0}}}, {0.0, -r2, r2}, 7, 1}};
  const WallReading w45 =
      ReadWalls(slope, std::vector<std::int32_t>{0, 1}, f, 2.0, 6.0, 3.0, 1e-9);
  REQUIRE(w45.seg.size() == 1);
  CHECK((w45.side == std::vector<std::int8_t>{-1} && !w45.curved));
  // A trace's end not linear between the planes (the top corner at x = 4): WALL-CURVED,
  // every rate 0; a face that begins inside the sub-stretch: the counts differ.
  const WallReading bend =
      ReadWalls(faces, std::vector<std::int32_t>{5}, f, 2.0, 6.0, 3.0, 1e-9);
  REQUIRE(bend.seg.size() == 1);
  CHECK((bend.curved && bend.rate[0] == std::array<double, 4>{0.0, 0.0, 0.0, 0.0}));
  CHECK(bend.seg[0][3] == Catch::Approx(0.0).epsilon(0.0).margin(1e-12));
  const WallReading late =
      ReadWalls(faces, std::vector<std::int32_t>{6}, f, 0.0, 8.0, 3.0, 1e-9);
  CHECK((late.curved && late.seg.empty() && late.rate.empty()));
  // The box lines: face 7 meets (x, h) = (3, -3) at along 5; faces seen edge-on in the
  // normal plane give none, face 8's crossing lies beyond L.
  std::vector<StationEvent> ev;
  std::vector<std::int32_t> all(faces.size());
  std::iota(all.begin(), all.end(), 0);
  WallBoxLineEvents(faces, all, f, 10.0, 3.0, ev);
  REQUIRE(ev.size() == 1);
  CHECK((ev[0].kind == kEventDielBox &&
         ev[0].e == Catch::Approx(5.0).epsilon(0.0).margin(1e-12)));
}

TEST_CASE("IdentificationV2 stations: the lists with walls", "[identificationv2][Serial]")
{
  // Two 3D claims, each a chain along +x of length 10 with metal +y (own strip, conductor
  // 0) and one layer (z = 0). Chain 0 (y = 0): a wall y = -1 + 0.05 x, z in [-2, 0]
  // (interface 7, low side -n_m) and from x = 4 a wall y = -2 on the outline (interface 8,
  // low side +n_m); P1's DIEL edge from (2, -2.5, 0) out of the box. Chain 1 (y = 10): two
  // faces of one plane y = 9 whose traces overlap below x = 5 and part above it:
  // WALL-CURVED.
  const StationParams p{3.0, 0.2, 1e-9};
  const std::vector<KeptPolyline> kept = {
      Polyline({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false),
      Polyline({{0.0, 10.0, 0.0}, {10.0, 10.0, 0.0}}, false)};
  const std::vector<std::vector<Point3>> n_metal = {{{0.0, 1.0, 0.0}}, {{0.0, 1.0, 0.0}}};
  SheetMetal own;
  for (const double y : {0.0, 10.0})
  {
    own.edge.push_back({{{0.0, y, 0.0}, {10.0, y, 0.0}}});
    own.edge.push_back({{{0.0, y + 2.0, 0.0}, {10.0, y + 2.0, 0.0}}});
    AddQuad(own,
            {{{0.0, y, 0.0}, {10.0, y, 0.0}, {10.0, y + 2.0, 0.0}, {0.0, y + 2.0, 0.0}}}, 0,
            0);
  }
  const double c = 1.0 / std::sqrt(1.0025);
  const Point3 slant{-0.05 * c, c, 0.0}, wy{0.0, 1.0, 0.0};
  const std::vector<WallFace> faces = {
      {{{{0.0, -1.0, -2.0}, {10.0, -0.5, -2.0}, {10.0, -0.5, 0.0}}}, slant, 7, -1},
      {{{{0.0, -1.0, -2.0}, {10.0, -0.5, 0.0}, {0.0, -1.0, 0.0}}}, slant, 7, -1},
      {{{{4.0, -2.0, -1.0}, {10.0, -2.0, -1.0}, {10.0, -2.0, 0.0}}}, wy, 8, 1, true},
      {{{{4.0, -2.0, -1.0}, {10.0, -2.0, 0.0}, {4.0, -2.0, 0.0}}}, wy, 8, 1, true},
      {{{{0.0, 9.0, -2.0}, {10.0, 9.0, -2.0}, {10.0, 9.0, 0.0}}}, wy, 9, 1},
      {{{{0.0, 9.0, 1.0}, {10.0, 9.0, 1.0}, {0.0, 9.0, -3.0}}}, wy, 9, 1}};
  const std::vector<std::array<double, 2>> extent = {{0.0, 0.0}};
  StationSources src;
  src.kept = &kept;
  src.n_metal = &n_metal;
  src.sheet_metal = [&](const PieceFrame &, std::int32_t) { return own; };
  src.extent = extent;
  src.link = 0.5;
  src.R = 1.0;
  src.walls = faces;
  src.walls_near = [](const PieceFrame &f)
  {
    return (f.A[1] < 5.0) ? std::vector<std::int32_t>{0, 1, 2, 3}
                          : std::vector<std::int32_t>{4, 5};
  };
  src.diel_near = [](const PieceFrame &f)
  {
    return (f.A[1] < 5.0)
               ? std::vector<std::array<Point3, 2>>{{{{2.0, -2.5, 0.0}, {2.0, -5.0, 0.0}}}}
               : std::vector<std::array<Point3, 2>>{};
  };
  ClaimSet claims;
  claims.chain = {0, 1};
  claims.t0_k = {0.0, 0.0};
  claims.t1_k = {10.0, 10.0};
  claims.section = {0, 0};
  claims.flags = {0, 0};
  SectionHomes homes;
  homes.span_off = {0};
  homes.claim_off = {0};
  const StationLists L = BuildStationLists(homes, claims, src, p);
  const StationList &S = L.stations;
  const SubStretches &B = L.subs;
  // Chain 0 cut by P1's DIEL edge (DIEL-END at 2) and the outline wall's corners (4): v the
  // slanted wall's 0.05, cells ceil(4 x 0.05 l / 0.2); chain 1 curved: its rates 0, v 0.
  REQUIRE(B.n_cells == std::vector<std::int32_t>{2, 2, 6, 1});
  REQUIRE(S.s.size() == 11);
  CHECK((B.ev_kind1[0] == kEventDielEnd && B.s_ev1[0] == 2.0 && B.s_ev0[2] == 4.0));
  CHECK((B.ev_kind0[2] == kEventDielEnd && B.ev_kind1[2] == kEventStretchEnd));
  CHECK(B.r_off == std::vector<std::int64_t>{0, 6, 12, 22, 28});
  CHECK(B.wall == std::vector<std::uint8_t>{1, 1, 3, 1});
  CHECK((B.v[0] == Catch::Approx(0.05) && B.v[3] == 0.0));
  CHECK(S.w_off == std::vector<std::int64_t>{0, 1, 2, 3, 4, 6, 8, 10, 12, 14, 16, 17});
  CHECK(S.flags == std::vector<std::uint8_t>{1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 33});
  CHECK(S.w_flags[4] == kStationWallInside);
  CHECK(S.w_flags[5] == kStationWallOutline);
  CHECK((S.w_side[0] == -1 && S.w_side[5] == 1 && S.w_side[16] == 1));
  // The recorder's fields by hand: the slanted wall's trace (-1 + 0.05 s, -2) -> (-1 + 0.05
  // s, 0) moved by its rates (0.05, 0, 0.05, 0) from the sub-stretch's midpoint; the
  // outline wall's (-2, -1) -> (-2, 0); chain 1's one merged trace (-1, -2) -> (-1, 1).
  for (std::size_t i = 0; i < 10; i++)
  {
    const auto w = static_cast<std::size_t>(S.w_off[i]);
    const auto r =
        static_cast<std::size_t>(B.r_off[static_cast<std::size_t>(S.sub_stretch[i])]);
    const std::array<double, 4> want = {-1.0 + 0.05 * S.s[i], -2.0, -1.0 + 0.05 * S.s[i],
                                        0.0};
    for (std::size_t k = 0; k < 4; k++)
    {
      CHECK(S.w_seg[w][k] == Catch::Approx(want[k]).epsilon(0.0).margin(1e-12));
      CHECK(B.rate[r + 2 + k] ==
            Catch::Approx(k % 2 ? 0.0 : 0.05).epsilon(0.0).margin(1e-12));
    }
  }
  const auto near4 = [](const std::array<double, 4> &a, const std::array<double, 4> &b)
  {
    return std::equal(a.begin(), a.end(), b.begin(),
                      [](double x, double y) { return std::abs(x - y) <= 1e-12; });
  };
  CHECK(near4(S.w_seg[5], {-2.0, -1.0, -2.0, 0.0}));
  CHECK(near4(S.w_seg[16], {-1.0, -2.0, -1.0, 1.0}));
  CHECK(std::all_of(B.rate.begin() + 22, B.rate.end(), [](double r) { return r == 0.0; }));
  // A complete record (one conductor); then one planted fault a wall rule, bit 5's two
  // halves among them (the C++'s rule beside the recorder's).
  const StationCheck ok = CheckStationLists(L, claims, kept, p, 1);
  for (const auto &f : ok.findings)
  {
    UNSCOPED_INFO(f);
  }
  CHECK(ok.findings.empty());
  const std::vector<Plant> plants = {
      {"StationList.flags bit 5",
       [](StationLists &l) { l.stations.flags[5] ^= kStationWallCurved; }},
      {"StationList.flags bit 5", [](StationLists &l) { l.subs.rate[24] = 0.1; }},
      {"StationList.w_seg: a segment end",
       [](StationLists &l) { l.stations.w_seg[0][0] = 3.5; }},
      {"StationList.w_side", [](StationLists &l) { l.stations.w_side[0] = 2; }},
      {"StationList.flags bits 0-1",
       [](StationLists &l) { l.stations.flags[4] ^= kStationWallOutline; }},
      {"(SubStretches.rate)", [](StationLists &l) { l.subs.rate[2] += 1e-3; }}};
  for (const Plant &plant : plants)
  {
    StationLists bad = L;
    plant.change(bad);
    INFO(plant.finding);
    CHECK(Finds(CheckStationLists(bad, claims, kept, p, 1), plant.finding));
  }
}

TEST_CASE("IdentificationV2 stations: the narrow widths (erratum E11)",
          "[identificationv2][Serial]")
{
  // The widths of one reading (a = 3): the gap to the nearest own-sheet end across the edge
  // (either conductor; the facing sheet's apart), the strip to the far end of the metal the
  // edge bounds; a strip clipped at the box is none.
  std::vector<MetalInterval> m(4);
  m[0] = {0, 2, 0, 1, -3.0, -1.5, 0.0, 0.3};
  m[1] = {0, 2, 0, 1, -1.2, -0.8, 0.0, 0.1};
  m[2] = {0, 1, 0, 0, 0.0, 2.0, 0.0, -0.05};
  m[3] = {1, 2, 0, 2, -1.0, -0.5, 0.0, 0.7};
  const std::array<NarrowWidth, 2> w = NarrowWidths(m, 3.0);
  CHECK((w[0].present && w[0].d == 0.8 && w[0].rate == -0.1));
  CHECK((w[1].present && w[1].d == 2.0 && w[1].rate == -0.05));
  m[2].x_hi = 3.0;
  CHECK((!NarrowWidths(m, 3.0)[1].present && NarrowWidths({}, 3.0)[0].present == false));
  // The tolerance min(t, eps d / c) and a width that closes on its sub-stretch (no term).
  const StationParams q{5.7, 0.038, 1e-9};
  CHECK(NarrowTolerance(q, kNarrowGapC, 1.0) == 0.01 / 1.76);
  CHECK(NarrowTolerance(q, kNarrowStripC, 1.0) == 0.01 / 0.53);  // the strip's c, 0.53
  CHECK(NarrowTolerance(q, kNarrowStripC, 5.0) == 0.038);
  // A strip 1 wide narrowing by 0.1 over l = 1: d_min 0.95, tol 0.0095 / 0.53, 23 cells.
  CHECK(NarrowCells({true, 1.0, -0.1}, kNarrowStripC, 1.0, q) == 23);
  CHECK(NarrowCells({true, 0.1, 1.0}, kNarrowGapC, 0.5, q) == 0);
  // THE FIVE SUB-STRETCH VECTORS of the clause's reference (CLAUSE.md (f),
  // tests/clause_vectors.json: l, v, the widths at s_ev0 with their signed rates, null =
  // none (NaN here), the construction's stations; t = 0.038 um, a = 5.7 um).
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<std::array<double, 7>> vec = {
      {1.6899494936608335, 0.41421356237319745, 5.700000000000064, -0.41421356237319745,
       nan, 0.0, 99},
      {1.2722337175546272, 0.42330772993680993, 5.519598370462789, -0.42330772993680993,
       5.0, -0.0, 77},
      {0.01837740131850296, 0.008100538913906854, 1.9999444140835145, -7.39041938237602e-05,
       1.992382398427251, -0.008100538913906854, 1},
      {16.757056840369387, 2.1779774565586075e-11, 3.9999999998175175,
       2.1779774565586075e-11, nan, 0.0, 1},
      {0.125, 37.6, nan, 0.0, nan, 0.0, 495}};
  for (const auto &[l, v, g0, r_g, w0, r_w, n] : vec)
  {
    std::int32_t cells = StationCells(v, l, q);
    for (const auto &[d0, r, c] :
         {std::tuple{g0, r_g, kNarrowGapC}, std::tuple{w0, r_w, kNarrowStripC}})
    {
      if (!std::isnan(d0))
      {
        cells = std::max(cells, NarrowCells({true, d0 + 0.5 * r * l, r}, c, l, q));
      }
    }
    CHECK(cells == static_cast<std::int32_t>(n));
  }
  // The lists: a section claim's home on a chain of length 2 (metal +y, its strip y in [0,
  // 2]) facing across a gap of 1 + 0.02 x another conductor: tol(1) = 0.01 / 1.76, n =
  // ceil(4 x 0.02 x 2 / tol) = 29 against the t-rule's 1 (t = 0.2); the check holds, and
  // refuses the t-rule's count by the narrow width's rules; as a 3D claim the t-rule's 1
  // (erratum E11b).
  const StationParams p{3.0, 0.2, 1e-9};
  const std::vector<KeptPolyline> kept = {
      Polyline({{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}}, false)};
  const std::vector<std::vector<Point3>> n_metal = {{{0.0, 1.0, 0.0}}};
  SheetMetal own;
  own.edge = {{{{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}}},
              {{{0.0, 2.0, 0.0}, {2.0, 2.0, 0.0}}},
              {{{0.0, -1.0, 0.0}, {2.0, -1.04, 0.0}}}};
  AddQuad(own, {{{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {2.0, 2.0, 0.0}, {0.0, 2.0, 0.0}}}, 0,
          0);
  AddQuad(own, {{{0.0, -5.0, 0.0}, {2.0, -5.0, 0.0}, {2.0, -1.04, 0.0}, {0.0, -1.0, 0.0}}},
          1, 0);
  const std::vector<std::array<double, 2>> extent = {{0.0, 0.0}};
  StationSources src;
  src.kept = &kept;
  src.n_metal = &n_metal;
  src.sheet_metal = [&](const PieceFrame &, std::int32_t) { return own; };
  src.extent = extent;
  src.link = 0.5;
  src.R = 1.0;
  ClaimSet claims;
  claims.chain = {0};
  claims.t0_k = {0.0};
  claims.t1_k = {2.0};
  claims.section = {1};
  claims.flags = {0};
  SectionHomes homes;
  homes.span_off = {0, 1};
  homes.span_chain = {0};
  homes.span_xi0 = {0.0};
  homes.span_xi1 = {2.0};
  homes.claim_off = {0, 1};
  homes.claim = {0};
  const StationLists L = BuildStationLists(homes, claims, src, p);
  REQUIRE(L.subs.n_cells == std::vector<std::int32_t>{29});
  CHECK(L.subs.claim_kind[0] == kClaimKindT1);
  CHECK((L.stations.s.size() == 29 && L.narrow_closing == 0));
  CHECK(L.subs.v[0] == Catch::Approx(0.02));
  const StationCheck ok = CheckStationLists(L, claims, kept, p, 2);
  for (const auto &f : ok.findings)
  {
    UNSCOPED_INFO(f);
  }
  CHECK(ok.findings.empty());
  StationLists bad = L;
  bad.subs.n_cells[0] = 1;
  const StationCheck c = CheckStationLists(bad, claims, kept, p, 2);
  CHECK(Finds(c, "each narrow width's cells"));
  CHECK(Finds(c, "a narrow width moves above an eighth"));
  // P3B-R55 (2): a finding names its rows' claims (a sub-stretch's: its stations'); a
  // claim's bits 3-4 (STATION-CHECK, OPEN-FACE) are its own: the stations' bits read 0-2.
  CHECK((ok.claims.empty() && c.claims == std::vector<std::int32_t>{0}));
  ClaimSet flagged = claims;
  flagged.flags = {kClaimStationCheck | kClaimOpenFace};
  CHECK(CheckStationLists(L, flagged, kept, p, 2).findings.empty());
  StationLists no_own = L;
  for (std::int64_t k = no_own.stations.m_off[0]; k < no_own.stations.m_off[1]; k++)
  {
    no_own.stations.m_relation[k] = kRelationOther;
  }
  const StationCheck o = CheckStationLists(no_own, claims, kept, p, 2);
  CHECK((Finds(o, "no own-sheet interval") && o.claims == std::vector<std::int32_t>{0}));
  claims.section = {0};
  SectionHomes none;
  none.span_off = none.claim_off = {0};
  const StationLists D = BuildStationLists(none, claims, src, p);
  CHECK((D.subs.n_cells == std::vector<std::int32_t>{1} &&
         D.subs.claim_kind[0] == kClaimKind3D));
  CHECK(CheckStationLists(D, claims, kept, p, 2).findings.empty());
}

TEST_CASE(
    "IdentificationV2 stations: a width zero to the stage's rounding; a count beyond int32",
    "[identificationv2][Serial]")
{
  // P3B-R55 (1), erratum E16: a narrow width whose smallest d_min on its sub-stretch is
  // within tau_id closes (0 cells, as d_min <= 0 does); the first float above tau_id takes
  // the formula's cells; a count that the int32 of n_cells cannot hold is a named stop.
  using Catch::Matchers::ContainsSubstring;
  const StationParams q{5.7, 0.038, 1e-9};
  const double r = -706.0, l = 1e-11, h = 0.5 * std::abs(r) * l;     // a gap closing over l
  CHECK(NarrowCells({true, h + 2e-17, r}, kNarrowGapC, l, q) == 0);  // d_min 2e-17
  CHECK(NarrowCells({true, h + 0.5e-9, r}, kNarrowGapC, l, q) == 0);  // d_min 5e-10
  CHECK(NarrowCells({true, h, r}, kNarrowGapC, l, q) == 0);
  // d_min exactly tau_id closes (MINORS-OWED 79: the guard is <=, not <).
  CHECK(NarrowCells({true, q.tau_id, 0.0}, kNarrowGapC, l, q) == 0);
  // A d_min not finite is a named stop, never a count (MINORS-OWED 80): a NaN or infinite
  // width, an infinite rate, a NaN length.
  const double nan = std::numeric_limits<double>::quiet_NaN(),
               inf = std::numeric_limits<double>::infinity();
  for (const auto &[w, length] :
       {std::pair{NarrowWidth{true, nan, 0.0}, l}, std::pair{NarrowWidth{true, inf, r}, l},
        std::pair{NarrowWidth{true, h + 1.0, inf}, l},
        std::pair{NarrowWidth{true, h + 1.0, r}, nan}})
  {
    CHECK_THROWS_WITH(NarrowCells(w, kNarrowGapC, length, q),
                      ContainsSubstring("the narrow width's d_min ") &&
                          ContainsSubstring(" of a sub-stretch is not finite (d "));
  }
  double d = q.tau_id + h;
  while (d - h <= q.tau_id)
  {
    d = std::nextafter(d, 1.0);
  }
  const double d_min = d - h;
  CHECK((d_min > q.tau_id && d_min <= q.tau_id * (1.0 + 1e-15)));  // ulps of d above it
  CHECK(NarrowCells({true, std::nextafter(q.tau_id, 1.0), 0.0}, kNarrowGapC, l, q) == 1);
  const double n = std::ceil(4.0 * 706.0 * l / (0.01 * d_min / 1.76) - 1e-12);
  CHECK((n == 4971.0 && NarrowCells({true, d, r}, kNarrowGapC, l, q) == 4971));
  CHECK(NarrowCells({true, d, r}, kNarrowStripC, l, q) == 1497);  // the strip's c, 0.53
  // Planted counts beyond int32: the narrow term's (d_min 1e-6 at a rate of 1e3 over l = 1)
  // and the t-rule's; NaN the same.
  CHECK_THROWS_WITH(NarrowCells({true, 500.0 + 1e-6, 1e3}, kNarrowGapC, 1.0, q),
                    ContainsSubstring("the narrow width's cell count 7.04") &&
                        ContainsSubstring("beyond int32 (rate 1.000000e+03, l "
                                          "1.000000e+00, d_min 1.0"));
  CHECK_THROWS_WITH(StationCells(1e6, 1e4, q),
                    ContainsSubstring("the t-rule's cell count 1.052632e+12 of a "
                                      "sub-stretch is beyond int32"));
  CHECK_THROWS(StationCells(std::numeric_limits<double>::quiet_NaN(), 1.0, q));
  const StationParams four{5.7, 4.0, 1e-9};
  CHECK(StationCells(1.0, 2147483647.0, four) == 2147483647);  // INT32_MAX: held
  CHECK_THROWS(StationCells(1.0, 2147483648.0, four));
  const std::vector<double> b = CellBounds(0.0, 1.0, 4);
  CHECK((b.size() == 5 && b[2] == 0.5 && b.back() == 1.0));
}
