// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P4, commit 1: the array core's types, the load check with its
// named stop (T-SEAM), the exact accumulator, the canonical key, the owner segments and the
// owner of a point with its foot (T-FOOT) on planted arrays (design note version
// 7, 3.2-3.6, 7.2, 8.4, 10.2, 10.3; rulings P4-R2, R11, R15, R18, R23, R28). Each case
// names the mutation of 10.3 it must fail.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numbers>
#include <optional>
#include <random>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2ownercells.hpp"

using namespace palace::identv2;
using namespace palace::identv2::owners;

namespace
{

// The integer oracle's 128-bit type (a GCC / Clang extension, named once).
__extension__ typedef __int128 Int128;

// A kept chain from plan points (z = 0) in canonical order, metal on the left of each
// piece, its xi summed piece by piece (the producer's stored numbers).
KeptChain PlanChain(const std::vector<std::array<double, 2>> &p, bool closed)
{
  KeptChain c;
  c.closed = closed;
  const std::size_t n = p.size(), m = closed ? n : n - 1;
  for (const auto &q : p)
  {
    c.x.push_back({q[0], q[1], 0.0});
  }
  c.xi.push_back(0.0);
  for (std::size_t k = 0; k < m; k++)
  {
    const auto &a = p[k], &b = p[(k + 1) % n];
    const double dx = b[0] - a[0], dy = b[1] - a[1], L = std::sqrt(dx * dx + dy * dy);
    (k + 1 < n) ? c.xi.push_back(c.xi.back() + L) : void(c.length = c.xi.back() + L);
    c.n_metal.push_back({-dy / L, dx / L, 0.0});
  }
  c.length = closed ? c.length : c.xi.back();
  return c;
}

OwnerRecord Owner(Tier tier, std::int64_t id, std::vector<Span> spans, bool whole = false)
{
  return {tier, std::move(spans), whole, id, {}};
}

// T-SEAM's layout: an open chain, a loop with a wrapping span, a whole loop by its flag.
std::vector<KeptChain> SeamChains()
{
  return {PlanChain({{0.0, 0.0}, {1.0, 0.0}, {2.5, 0.0}}, false),
          PlanChain({{0.0, 2.0}, {1.0, 2.0}, {1.0, 3.0}, {0.0, 3.0}}, true),
          PlanChain({{3.0, 0.0}, {4.0, 0.0}, {4.0, 1.0}, {3.0, 1.0}}, true)};
}

std::vector<OwnerRecord> SeamOwners()
{
  return {Owner(Tier::kCornerMember, 10, {{0, 0.0, 1.25}}),
          Owner(Tier::kWindow, 11, {{0, 1.25, 2.5}}),
          Owner(Tier::kContent, 12, {{1, 3.5, 0.5}}),
          Owner(Tier::kSectionHome, 13, {{1, 0.5, 3.5}}),
          Owner(Tier::kRawTruncCond, 14, {{2, 0.0, 0.0}}, true)};
}

// The owners' geometry of planted chains and owners: keys, the canonical order, the owner
// segments; R = 1 and delta = tau_id at the layout's largest coordinate X (C3).
struct Built
{
  OwnerGeometry g;
  CanonicalOrder order;
  std::vector<OwnerRecord> owners;
  std::int64_t Id(std::int32_t k) const
  {
    return (k < 0) ? -1 : owners[order.row[k]].owner_id;
  }
};

Built Build(const std::vector<KeptChain> &chains, const std::vector<OwnerRecord> &owners,
            double X)
{
  Built b;
  b.owners = owners;
  std::vector<OwnerKey> keys;
  for (const auto &o : owners)
  {
    keys.push_back(CanonicalKey(o, chains));
  }
  b.order = OrderOwners(keys);
  b.g.chains = chains;
  b.g.segments = BuildOwnerSegments(owners, chains, b.order);
  b.g.keys.resize(keys.size());
  for (std::size_t r = 0; r < keys.size(); r++)
  {
    b.g.keys[b.order.index[r]] = keys[r];
  }
  b.g.R = 1.0;
  b.g.delta = FilterTolerance(X, 1.0);
  return b;
}

// The load check stops by name, its message holding the words given.
void RequireSeamStop(const std::vector<OwnerRecord> &owners, const std::string &words)
{
  const auto chains = SeamChains();
  const NamedStop s = CheckOwnerListPartition(owners, chains, 1000.0);
  INFO(s.message);
  REQUIRE_FALSE(s.ok);
  REQUIRE(s.stop == "OWNER-LIST-PARTITION");
  REQUIRE(s.message.find(words) != std::string::npos);
}

}  // namespace

TEST_CASE("IdentificationV2 P4 T-SEAM: a partitioning owner list passes the load check",
          "[identificationv2][Serial]")
{
  const auto chains = SeamChains();
  const NamedStop s = CheckOwnerListPartition(SeamOwners(), chains, 1000.0);
  INFO(s.message);
  REQUIRE(s.ok);
  // The owners in any row order: the check reads no numbering.
  auto owners = SeamOwners();
  std::reverse(owners.begin(), owners.end());
  REQUIRE(CheckOwnerListPartition(owners, chains, 1000.0).ok);
}

TEST_CASE(
    "IdentificationV2 P4 T-SEAM: each defect stops as OWNER-LIST-PARTITION (M21, M36)",
    "[identificationv2][Serial]")
{
  auto o = SeamOwners();
  o[1].spans[0].t0 = std::nextafter(1.25, 2.0);  // a 1-ulp gap
  RequireSeamStop(o, "chain 0: a gap of");
  o = SeamOwners();
  o[1].spans[0].t0 = std::nextafter(1.25, 0.0);  // a 1-ulp overlap
  RequireSeamStop(o, "chain 0: an overlap of");
  o = SeamOwners();
  o.pop_back();  // the whole loop's owner missing: chain 2 uncovered
  RequireSeamStop(o, "chain 2: covered by no span");
  o = SeamOwners();
  o[4].whole_loop = false;  // M36: equal ends without the flag are a zero-length span
  RequireSeamStop(o, "chain 2: a zero-length span");
  o = SeamOwners();
  o.push_back(
      Owner(Tier::kSectionHome, 15, {{1, 0.5, 3.5}}));  // M21: a T1 list beside P5's
  RequireSeamStop(o, "chain 1: an overlap of");
  o = SeamOwners();
  o[0].spans[0].t1 = o[1].spans[0].t0 = 1.25 * 1.001;  // ends in another arclength
  o[1].spans[0].t1 = 2.5 * 1.001;
  RequireSeamStop(o, "chain 0: the chain end at 2.5");
  o = SeamOwners();
  o[3].spans[0].chain = 7;
  RequireSeamStop(o, "chain 7, which does not exist");
}

TEST_CASE("IdentificationV2 P4: LIST OwnerList read with WHOLE_LOOP as flags bit 2",
          "[identificationv2][Serial]")
{
  // Two owners: a span of a loop (flags 3: bits 0 and 1, S_TAPER and TAPER_NB, no whole
  // loop) and a whole loop (flags 4).
  const std::vector<std::uint8_t> tier = {1, 5}, flags = {3, 4};
  const std::vector<std::int64_t> id = {0, 1}, span_off = {0, 1, 2}, prov_off = {0, 2, 3};
  const std::vector<std::int32_t> span_chain = {1, 2}, prov = {7, 8, 9};
  const std::vector<double> xi0 = {3.5, 0.0}, xi1 = {0.5, 0.0};
  const auto owners =
      ReadOwnerList({tier, flags, id, span_off, prov_off, span_chain, prov, xi0, xi1});
  REQUIRE(owners.size() == 2);
  CHECK((owners[0].tier == Tier::kSectionHome && !owners[0].whole_loop));
  CHECK((owners[1].tier == Tier::kRawTruncCond && owners[1].whole_loop));
  CHECK((owners[0].prov == std::vector<std::int32_t>{7, 8}));
  CHECK((owners[0].spans[0].t0 == 3.5 && owners[0].spans[0].t1 == 0.5));
  const std::vector<std::uint8_t> bad_tier = {1, 6};
  CHECK_THROWS(
      ReadOwnerList({bad_tier, flags, id, span_off, prov_off, span_chain, prov, xi0, xi1}));
}

TEST_CASE("IdentificationV2 P4: the exact accumulator is order-free and rounds once (8.4)",
          "[identificationv2][Serial]")
{
  CHECK(ExactSum(std::vector<double>{1e16, 1.0, -1e16}) == 1.0);  // naive: 0
  // Ties to even on the one rounding: 2^53 + 1 -> 2^53, 2^53 + 3 -> 2^53 + 4.
  CHECK(ExactSum(std::vector<double>{9007199254740992.0, 1.0}) == 9007199254740992.0);
  CHECK(ExactSum(std::vector<double>{9007199254740992.0, 1.0, 2.0}) == 9007199254740996.0);
  // Terms k 2^-30 (|k| < 2^40): their exact sum is an integer below 2^63 times 2^-30, whose
  // conversion to binary64 is rounded once by the hardware: the oracle.
  std::mt19937_64 rng(4711);
  std::vector<double> t;
  std::int64_t K = 0;
  for (int i = 0; i < 20000; i++)
  {
    const std::int64_t k = static_cast<std::int64_t>(rng() % (std::uint64_t(1) << 40)) -
                           (std::int64_t(1) << 39);
    K += k;
    t.push_back(std::ldexp(static_cast<double>(k), -30));
  }
  const double exact = std::ldexp(static_cast<double>(K), -30);
  CHECK(ExactSum(t) == exact);
  auto r = t;
  std::reverse(r.begin(), r.end());
  CHECK(ExactSum(r) == exact);
  std::shuffle(r.begin(), r.end(), rng);
  CHECK(ExactSum(r) == exact);
  // Three accumulators of one scale merged (three ranks) = one; limbs round trip.
  const int e = ScaleExponent(std::ldexp(1.0, 10));
  ExactAccumulator a(e), b(e), c(e), whole(e);
  for (std::size_t i = 0; i < t.size(); i++)
  {
    (i % 3 == 0 ? a : (i % 3 == 1 ? b : c)).Add(t[i]);
    whole.Add(t[i]);
  }
  a.Merge(c);
  a.Merge(b);
  CHECK(a.Value() == whole.Value());
  CHECK(ExactAccumulator::FromLimbs(e, whole.Limbs()).Value() == exact);
  CHECK_THROWS(ExactAccumulator(0).Add(1.0));  // a term at the scale 2^0
  CHECK_THROWS(a.Merge(ExactAccumulator(e + 1)));
  ExactAccumulator tail(0);
  tail.Add(std::ldexp(1.0, -130));  // below the unit 2^-128: dropped (the tail)
  CHECK(tail.Value() == 0.0);
  CHECK(ExactSum(std::vector<double>{-0.75, -0.5}) == -1.25);
}

TEST_CASE("IdentificationV2 P4 T-FOOT: the exact turn sign where binary64 errs (M28)",
          "[identificationv2][Serial]")
{
  // Kettner et al.'s nearly collinear points: p = (0.5 + i u, 0.5 + j u), u = 2^-53,
  // q = (12, 12), r = (24, 24). Scaled by 2^53 they are integers below 2^58: the oracle is
  // the integer orientation in 128 bits.
  const double u = std::ldexp(1.0, -53);
  int naive_wrong = 0, exact_wrong = 0, first_i = -1, first_j = -1, first_truth = 0;
  for (int i = 0; i < 256; i++)
  {
    for (int j = 0; j < 256; j++)
    {
      const double px = 0.5 + i * u, py = 0.5 + j * u, qx = 12.0, qy = 12.0, rx = 24.0,
                   ry = 24.0;
      using I = Int128;
      const I P = I(1) << 52, Q = I(12) << 53, Rr = I(24) << 53;
      const I o = (Q - (P + i)) * (Rr - (P + j)) - (Q - (P + j)) * (Rr - (P + i));
      const int truth = (o > 0) - (o < 0);
      // binary64 in the note's form (v - v_prev) x (v_next - v), the form M28 plants
      const double nv = (qx - px) * (ry - qy) - (qy - py) * (rx - qx);
      if (((nv > 0) - (nv < 0)) != truth)
      {
        naive_wrong++;
        first_truth = (first_i < 0) ? truth : first_truth;
        first_j = (first_i < 0) ? j : first_j;
        first_i = (first_i < 0) ? i : first_i;
      }
      exact_wrong += (Orient2dSign(px, py, qx, qy, rx, ry) != truth) ? 1 : 0;
    }
  }
  CHECK(naive_wrong > 0);  // the case can see a binary64 turn sign
  CHECK(exact_wrong == 0);
  // Integer points where the products' rounding decides: b = (B1, B2) coprime below 2^30,
  // c = k b + (e1, e2) with B1 e2 - B2 e1 = +-1 (extended Euclid), below 2^53: the exact
  // orientation of (0, b, c) is +-1 against products near 2^83 (an ulp of 2^31).
  std::mt19937_64 rng(8642);
  int rounded_wrong = 0, exact_wrong2 = 0;
  for (int trial = 0; trial < 2000; trial++)
  {
    const std::int64_t B1 = static_cast<std::int64_t>(rng() >> 34) | 1,
                       B2 = static_cast<std::int64_t>(rng() >> 34) | 1;
    std::int64_t r0 = B1, r1 = B2, s0 = 1, s1 = 0, t0 = 0, t1 = 1;  // s B1 + t B2 = gcd
    while (r1 != 0)
    {
      const std::int64_t q = r0 / r1;
      std::tie(r0, r1) = std::make_pair(r1, r0 - q * r1);
      std::tie(s0, s1) = std::make_pair(s1, s0 - q * s1);
      std::tie(t0, t1) = std::make_pair(t1, t0 - q * t1);
    }
    if (r0 != 1)
    {
      continue;
    }
    const std::int64_t k = std::int64_t(1) << 22, e1 = -t0, e2 = s0;  // B1 e2 - B2 e1 = 1
    const double bx = B1, by = B2, cx = k * B1 + e1, cy = k * B2 + e2;
    using I = Int128;
    const I o = I(B1) * I(k * B2 + e2) - I(B2) * I(k * B1 + e1);
    const int truth = (o > 0) - (o < 0);
    const double rv = bx * cy - by * cx;  // the products rounded, their difference
    rounded_wrong += (((rv > 0) - (rv < 0)) != truth) ? 1 : 0;
    exact_wrong2 += (Orient2dSign(0.0, 0.0, bx, by, cx, cy) != truth) ? 1 : 0;
  }
  CHECK(rounded_wrong > 0);
  CHECK(exact_wrong2 == 0);
  // The same three points as a kept chain's node: TurnSign is the exact sign (metal on the
  // left, n_z = +e_z) at the first case found where binary64 errs.
  REQUIRE(first_i >= 0);
  const double px = 0.5 + first_i * u, py = 0.5 + first_j * u;
  const KeptChain c = PlanChain({{px, py}, {12.0, 12.0}, {24.0, 24.0}}, false);
  CHECK(TurnSign(c, 1) == Orient2dSign(px, py, 12.0, 12.0, 24.0, 24.0));
  CHECK(TurnSign(c, 1) == first_truth);
}

TEST_CASE("IdentificationV2 P4 T-FOOT: U1 and U2 on an L corner (3.6 (5); M22, M23)",
          "[identificationv2][Serial]")
{
  // Metal x < 0 < y; v = 0 the kept node 1 at xi = 2; R = 1. The owner one (A) or changing
  // at v (A incoming, B outgoing).
  const std::vector<KeptChain> L = {
      PlanChain({{-2.0, 0.0}, {0.0, 0.0}, {0.0, 2.0}}, false)};
  const Built one = Build(L, {Owner(Tier::kCornerMember, 1, {{0, 0.0, 4.0}})}, 2.0);
  const Built two = Build(L,
                          {Owner(Tier::kCornerMember, 1, {{0, 0.0, 2.0}}),
                           Owner(Tier::kWindow, 2, {{0, 2.0, 4.0}})},
                          2.0);
  CHECK(TurnSign(L[0], 1) == 1);  // convex
  const StationCellColumns no_st{};
  const SubStretchColumns no_sub{};
  for (const Built *b : {&one, &two})
  {
    const SegmentGrid grid(b->g.segments, 1.0);
    // U1 (0.5, -0.5): on the wedge plane outside the metal: one foot, v, convex: WEDGE
    // (M23).
    const PointOwner u1 = OwnerOfPoint(b->g, grid, {0.5, -0.5, 0.0});
    CHECK((u1.foot.kind == FootKind::kKeptNode && u1.foot.kept_node == 1));
    CHECK((u1.foot.s == 2.0 && u1.foot.turn == 1));
    CHECK(FootCell(u1.foot, L[0], no_st, {}, no_sub, {}) == kFootCellWedge);
    // The + side of u_in + u_out = (1, 1): just across, the incoming line is nearer: A.
    CHECK(b->Id(u1.owner) == 1);
  }
  // Within delta of the wedge plane but on its - side (where the outgoing line is nearer):
  // still the + side's owner, A (M3: no margin gives B).
  {
    const double d = two.g.delta;
    const PointOwner w = OwnerOfPoint(two.g, SegmentGrid(two.g.segments, 1.0),
                                      {0.5 - 0.25 * d, -0.5 - 0.25 * d, 0.0});
    CHECK(two.Id(w.owner) == 1);
    CHECK(two.Id(OwnerOfPoint(two.g, SegmentGrid(two.g.segments, 1.0), {0.4, -0.6, 0.0})
                     .owner) == 2);
  }
  // U2 (-0.5, 0.5) inside the metal on the bisector: two normal feet at 0.5. One owner: the
  // lexicographically smaller, (-0.5, 0) at s = s_v - 0.5 (M22 takes (0, 0.5)); the owner
  // changing at v: the + side owner, B, and its foot (0, 0.5) at s = s_v + 0.5.
  const PointOwner a =
      OwnerOfPoint(one.g, SegmentGrid(one.g.segments, 1.0), {-0.5, 0.5, 0.0});
  CHECK((a.foot.kind == FootKind::kPiece && a.foot.s == 1.5));
  CHECK((a.foot.x == Point3{-0.5, 0.0, 0.0}));
  const PointOwner b =
      OwnerOfPoint(two.g, SegmentGrid(two.g.segments, 1.0), {-0.5, 0.5, 0.0});
  CHECK(two.Id(b.owner) == 2);
  CHECK((b.foot.kind == FootKind::kPiece && b.foot.s == 2.5));
  CHECK((b.foot.x == Point3{0.0, 0.5, 0.0}));
  // Beside the outgoing piece 1e-6 from v's normal line (outside the wedge): the node is
  // within delta of the nearest distance but no second foot: the foot lies inside the
  // piece.
  const PointOwner s =
      OwnerOfPoint(one.g, SegmentGrid(one.g.segments, 1.0), {0.5, 1e-6, 0.0});
  CHECK((s.foot.kind == FootKind::kPiece && s.foot.x == Point3{0.0, 1e-6, 0.0}));
  // A point beyond the open chain's start: a chain end, WEDGE; a far point is outside N.
  const PointOwner e =
      OwnerOfPoint(one.g, SegmentGrid(one.g.segments, 1.0), {-2.5, 0.3, 0.0});
  CHECK((e.foot.kind == FootKind::kChainEnd && e.foot.kept_node == 0 &&
         one.Id(e.owner) == 1));
  CHECK(FootCell(e.foot, L[0], no_st, {}, no_sub, {}) == kFootCellWedge);
  CHECK(OwnerOfPoint(one.g, SegmentGrid(one.g.segments, 1.0), {2.0, -2.0, 0.0}).owner ==
        -1);
}

TEST_CASE("IdentificationV2 P4 T-FOOT: the foot on a given owner (the wiring's cells, C34)",
          "[identificationv2][Serial]")
{
  // The L corner of U1 / U2 with its owner changing at v (A [0, 2], B [2, 4]); R = 1. The
  // foot on the owner OwnerOfPoint decides is OwnerOfPoint's own; on the other owner it is
  // that owner's nearest kept foot, or none where its candidates lie beyond delta.
  const std::vector<KeptChain> L = {
      PlanChain({{-2.0, 0.0}, {0.0, 0.0}, {0.0, 2.0}}, false)};
  const Built two = Build(L,
                          {Owner(Tier::kCornerMember, 1, {{0, 0.0, 2.0}}),
                           Owner(Tier::kWindow, 2, {{0, 2.0, 4.0}})},
                          2.0);
  const SegmentGrid grid(two.g.segments, 1.0);
  const std::int32_t A = (two.Id(0) == 1) ? 0 : 1, B = 1 - A;
  for (const Point3 &x : std::vector<Point3>{
           {-1.0, 0.3, 0.0}, {0.5, -0.5, 0.0}, {-0.5, 0.5, 0.0}, {0.3, 1.2, 0.0}})
  {
    const PointOwner p = OwnerOfPoint(two.g, grid, x);
    const OwnerFoot f = FootOnOwner(two.g, grid, x, p.owner);
    REQUIRE(f.found);
    CHECK((f.foot.x == p.foot.x && f.foot.s == p.foot.s && f.foot.kind == p.foot.kind));
    CHECK(f.foot.kept_node == p.foot.kept_node);
  }
  // U2 (-0.5, 0.5): two normal feet at 0.5; OwnerOfPoint decides B (the + side), foot
  // (0, 0.5); on A the foot is A's own, (-0.5, 0) at s = 1.5.
  const OwnerFoot a = FootOnOwner(two.g, grid, {-0.5, 0.5, 0.0}, A);
  REQUIRE(a.found);
  CHECK((a.foot.x == Point3{-0.5, 0.0, 0.0} && a.foot.s == 1.5));
  CHECK(FootOnOwner(two.g, grid, {-0.5, 0.5, 0.0}, B).foot.s == 2.5);
  // (-1, 0.3): A's foot at 0.3; B's segment at 1.0 is beyond delta of it: none.
  CHECK(FootOnOwner(two.g, grid, {-1.0, 0.3, 0.0}, A).foot.s == 1.0);
  CHECK_FALSE(FootOnOwner(two.g, grid, {-1.0, 0.3, 0.0}, B).found);
  CHECK_FALSE(FootOnOwner(two.g, grid, {-1.0, 0.3, 0.0}, 7).found);
}

TEST_CASE("IdentificationV2 P4 T-FOOT: a junction of three chain ends is WEDGE (3.3)",
          "[identificationv2][Serial]")
{
  // Three chains end at 0 (P1 ends chains at a node of three pieces), at 0, 30 and 60 deg.
  std::vector<KeptChain> chains;
  std::vector<OwnerRecord> owners;
  std::vector<Point3> u;
  for (int i = 0; i < 3; i++)
  {
    const double a = i * std::numbers::pi / 6.0;
    chains.push_back(
        PlanChain({{0.0, 0.0}, {2.0 * std::cos(a), 2.0 * std::sin(a)}}, false));
    owners.push_back(Owner(Tier::kWindow, 20 + i, {{i, 0.0, chains.back().length}}));
    u.push_back({std::cos(a), std::sin(a), 0.0});
  }
  const Built b = Build(chains, owners, 2.0);
  const SegmentGrid grid(b.g.segments, 1.0);
  for (const double deg : {185.0, 200.0, 235.0, 250.0})
  {
    const Point3 x{0.5 * std::cos(deg * std::numbers::pi / 180.0),
                   0.5 * std::sin(deg * std::numbers::pi / 180.0), 0.0};
    const PointOwner p = OwnerOfPoint(b.g, grid, x);
    // The owner of the nearest incident LINE, by brute force.
    int best = 0;
    double dmin = 1e300;
    for (int i = 0; i < 3; i++)
    {
      const double d = std::fabs(x[0] * u[i][1] - x[1] * u[i][0]);
      best = (d < dmin) ? i : best;
      dmin = std::min(d, dmin);
    }
    CHECK((p.foot.kind == FootKind::kChainEnd && p.foot.x == Point3{0.0, 0.0, 0.0}));
    CHECK(FootCell(p.foot, chains[p.foot.chain], {}, {}, {}, {}) == kFootCellWedge);
    CHECK(b.Id(p.owner) == 20 + best);
  }
}

TEST_CASE("IdentificationV2 P4 T-FOOT: a concave node's cell by its integer (P4-R23; M27)",
          "[identificationv2][Serial]")
{
  // An open chain turning concavely at node 1 (xi = 2): its wedge lies inside the metal.
  const std::vector<KeptChain> L = {
      PlanChain({{-2.0, 0.0}, {0.0, 0.0}, {0.0, -2.0}}, false)};
  CHECK(TurnSign(L[0], 1) == -1);
  const Built b = Build(L, {Owner(Tier::kSectionHome, 1, {{0, 0.0, 4.0}})}, 2.0);
  const PointOwner p = OwnerOfPoint(b.g, SegmentGrid(b.g.segments, 1.0), {0.3, 0.4, 0.0});
  REQUIRE(
      (p.foot.kind == FootKind::kKeptNode && p.foot.kept_node == 1 && p.foot.turn == -1));
  // P3b's cells: [0, 1), [1, s1), [s1, 3), [3, 4] with s1 ONE ULP above the node's stored
  // xi = 2 (another path's number); sub-stretches [0, s1] (its end event the node) and
  // [s1, 4] (its start event the node).
  const double s1 = std::nextafter(2.0, 3.0);
  const std::vector<std::int32_t> st_chain = {0, 0, 0, 0};
  const std::vector<double> lo = {0.0, 1.0, s1, 3.0}, hi = {1.0, s1, 3.0, 4.0};
  const std::vector<std::int32_t> sub_chain = {0, 0}, ev0 = {-1, 1}, ev1 = {1, -1},
                                  ncell = {2, 2};
  const std::vector<std::int64_t> station0 = {0, 2}, stations = {0, 1, 2, 3}, subs = {0, 1};
  const StationCellColumns st{st_chain, lo, hi};
  const SubStretchColumns sb{sub_chain, ev0, ev1, ncell, station0};
  CHECK(FootCell(p.foot, L[0], st, stations, sb, subs) == 2);  // by s it would be cell 1
  // Where the node ENDS the owner's stretch (no row starts at it): its last cell.
  const std::vector<std::int64_t> first = {0};
  CHECK(FootCell(p.foot, L[0], st, stations, sb, first) == 1);
  // A foot inside a piece by s; the stretch's last cell closed at its end.
  Foot f = p.foot;
  f.kind = FootKind::kPiece;
  f.kept_node = -1;
  f.s = 2.0;
  CHECK(FootCell(f, L[0], st, stations, sb, subs) == 1);
  f.s = 4.0;
  CHECK(FootCell(f, L[0], st, stations, sb, subs) == 3);
}

TEST_CASE("IdentificationV2 P4 T-FOOT: a stretch across a loop's start (P4-R23; M27, M30)",
          "[identificationv2][Serial]")
{
  // A loop (metal inside, counter-clockwise) whose node 4 = (1, 2) turns concavely just
  // before the canonical start (0, 0); owner A's stretch [xi_3, 2] runs across the start.
  const std::vector<KeptChain> C = {
      PlanChain({{0.0, 0.0}, {4.0, 0.0}, {4.0, 4.0}, {0.0, 4.0}, {1.0, 2.0}}, true)};
  const KeptChain &c = C[0];
  CHECK((TurnSign(c, 4) == -1 && TurnSign(c, 0) == 1));
  const std::vector<OwnerRecord> owners = {
      Owner(Tier::kSectionHome, 1, {{0, c.xi[3], 2.0}}),
      Owner(Tier::kCornerMember, 2, {{0, 2.0, c.xi[3]}})};
  REQUIRE(CheckOwnerListPartition(owners, C, 1000.0).ok);
  const Built b = Build(C, owners, 4.0);
  const SegmentGrid grid(b.g.segments, 1.0);
  // A's cells in P3b's form (s < 0 before the start), one a piece and two on piece 0.
  const double L = c.length;
  const std::vector<std::int32_t> st_chain = {0, 0, 0, 0};
  const std::vector<double> lo = {c.xi[3] - L, c.xi[4] - L, 0.0, 1.0},
                            hi = {c.xi[4] - L, 0.0, 1.0, 2.0};
  const std::vector<std::int32_t> sub_chain = {0, 0, 0}, ev0 = {3, 4, 0}, ev1 = {4, 0, -1},
                                  ncell = {1, 1, 2};
  const std::vector<std::int64_t> station0 = {0, 1, 2}, down = {3, 2, 1, 0},
                                  subs = {0, 1, 2};
  const StationCellColumns st{st_chain, lo, hi};
  const SubStretchColumns sb{sub_chain, ev0, ev1, ncell, station0};
  // The concave node 4's wedge (inside the metal): its cell by ev_node0 although no row's
  // s_lo equals its stored xi.
  const PointOwner p = OwnerOfPoint(b.g, grid, {1.3, 2.0, 0.0});
  REQUIRE((p.foot.kind == FootKind::kKeptNode && p.foot.kept_node == 4));
  CHECK(std::find(lo.begin(), lo.end(), p.foot.s) == lo.end());
  CHECK(FootCell(p.foot, c, st, down, sb, subs) == 1);
  // A foot inside piece 4, before the start, and one just after it (stations searched from
  // the last: C's fmod of a negative s - s_lo would take cell 3 there, M30).
  const double h = 0.3 / std::sqrt(5.0);
  const PointOwner q = OwnerOfPoint(b.g, grid, {0.5 - 2.0 * h, 1.0 + h, 0.0});
  REQUIRE((q.foot.kind == FootKind::kPiece && q.foot.s > c.xi[4]));
  CHECK(FootCell(q.foot, c, st, down, sb, subs) == 1);
  const PointOwner r = OwnerOfPoint(b.g, grid, {0.5, -0.3, 0.0});
  REQUIRE((r.foot.kind == FootKind::kPiece && r.foot.s == 0.5));
  CHECK(FootCell(r.foot, c, st, down, sb, subs) == 2);
  CHECK((b.Id(p.owner) == 1 && b.Id(q.owner) == 1 && b.Id(r.owner) == 1));
}

TEST_CASE(
    "IdentificationV2 P4: the canonical key reads geometry, never numbering (3.4; M5)",
    "[identificationv2][Serial]")
{
  const auto chains = SeamChains();
  const auto owners = SeamOwners();
  // Owner 13 on the square (0,2)-(1,2)-(1,3)-(0,3), [0.5, 3.5]: its ends (0.5, 2) and
  // (0, 2.5); P_min = (0, 2.5), from it into the span along +y, the metal side +x there.
  const OwnerKey k = CanonicalKey(owners[3], chains);
  CHECK((k.tier == 1 && k.p_min == Point3{0.0, 2.5, 0.0}));
  CHECK((k.direction == Point3{0.0, 1.0, 0.0} && k.metal_side == Point3{1.0, 0.0, 0.0}));
  CHECK(k.length == 3.0);
  // The whole loop: from node 0 along piece 0, (1, 0), or back along its last piece,
  // (0, 1): the smaller.
  const OwnerKey w = CanonicalKey(owners[4], chains);
  CHECK((w.p_min == Point3{3.0, 0.0, 0.0} && w.direction == Point3{0.0, 1.0, 0.0}));
  CHECK(w.length == 4.0);
  // Chains and owner rows renumbered: the same owner at each canonical index.
  std::vector<KeptChain> rc(chains.rbegin(), chains.rend());
  std::vector<OwnerRecord> ro(owners.rbegin(), owners.rend());
  for (auto &o : ro)
  {
    o.spans[0].chain = 2 - o.spans[0].chain;
  }
  const Built b = Build(chains, owners, 4.0), r = Build(rc, ro, 4.0);
  REQUIRE((b.order.stop.ok && r.order.stop.ok));
  for (std::int32_t i = 0; i < 5; i++)
  {
    CHECK(b.Id(i) == r.Id(i));
  }
  // Two owners with one key: the named stop.
  std::vector<OwnerKey> keys = {k, k};
  const CanonicalOrder t = OrderOwners(keys);
  CHECK((!t.stop.ok && t.stop.stop == "CANONICAL-KEY-TIE"));
}

TEST_CASE("IdentificationV2 P4 T-WALL: points on an owner wall and a medial wall (3.5 (d); "
          "M3, M5)",
          "[identificationv2][Serial]")
{
  // An owner wall at x = 2 inside one piece, the chain in either direction: within delta of
  // it the + side of the lexicographically positive normal (+x) owns, Q.
  for (const bool reversed : {false, true})
  {
    const KeptChain c = reversed ? PlanChain({{4.0, 0.0}, {0.0, 0.0}}, false)
                                 : PlanChain({{0.0, 0.0}, {4.0, 0.0}}, false);
    const std::int64_t left = reversed ? 2 : 1, right = reversed ? 1 : 2;  // P = 1, Q = 2
    const Built b = Build({c},
                          {Owner(Tier::kWindow, left, {{0, 0.0, 2.0}}),
                           Owner(Tier::kWindow, right, {{0, 2.0, 4.0}})},
                          4.0);
    const SegmentGrid grid(b.g.segments, 1.0);
    const double d = b.g.delta;
    CHECK(b.Id(OwnerOfPoint(b.g, grid, {2.0, 0.5, 0.0}).owner) == 2);
    CHECK(b.Id(OwnerOfPoint(b.g, grid, {2.0 - 0.5 * d, 0.5, 0.0}).owner) == 2);  // M3
    CHECK(b.Id(OwnerOfPoint(b.g, grid, {2.0 - 1e-3, 0.5, 0.0}).owner) == 1);
    CHECK(b.Id(OwnerOfPoint(b.g, grid, {2.0 + 1e-3, -0.5, 0.0}).owner) == 2);
  }
  // A medial wall between two facing chains at y = 0 and y = 1: on it the smaller canonical
  // key (X, its P_min (0, 0)); the same after the chains and rows are renumbered (M5).
  const KeptChain lo = PlanChain({{0.0, 0.0}, {4.0, 0.0}}, false),
                  up = PlanChain({{4.0, 1.0}, {0.0, 1.0}}, false);
  const Built m = Build(
      {lo, up},
      {Owner(Tier::kWindow, 1, {{0, 0.0, 4.0}}), Owner(Tier::kWindow, 2, {{1, 0.0, 4.0}})},
      4.0);
  const Built n = Build(
      {up, lo},
      {Owner(Tier::kWindow, 2, {{0, 0.0, 4.0}}), Owner(Tier::kWindow, 1, {{1, 0.0, 4.0}})},
      4.0);
  for (const Built *b : {&m, &n})
  {
    const SegmentGrid grid(b->g.segments, 1.0);
    CHECK(b->Id(OwnerOfPoint(b->g, grid, {2.0, 0.5, 0.0}).owner) == 1);
    CHECK(b->Id(OwnerOfPoint(b->g, grid, {2.0, 0.5 + 1e-3, 0.0}).owner) == 2);
  }
}

TEST_CASE("IdentificationV2 the candidate grid restricted to a process's cell blocks: the "
          "whole grid's candidates inside, a stop outside",
          "[identificationv2][Serial]")
{
  // Segments of a zigzag, a long diagonal (more than 64 cells: the distance rule), a short
  // vertical one, one in the highest held cell row alone, and one whose whole range is
  // above 64 cells but whose part in the held blocks' box is not (the rule is the whole
  // range's); cell R = 1.9, queries of radius R + delta.
  const double R = 1.9, delta = 0.05, r = R + delta;
  std::vector<OwnerSegment> segs;
  for (int i = 0; i < 24; i++)
  {
    OwnerSegment s;
    s.a = {2.0 * i, (i % 2 == 0) ? 0.0 : 3.1, 0.0};
    s.b = {2.0 * (i + 1), (i % 2 == 0) ? 3.1 : 0.0, 0.0};
    segs.push_back(s);
  }
  segs.push_back({{-5.0, -7.0, -1.0}, {41.0, 29.0, 1.5}});
  segs.push_back({{9.5, 1.0, -4.0}, {9.5, 1.0, 4.0}});
  segs.push_back({{10.0, 7.0, 0.0}, {14.0, 7.0, 0.0}});
  segs.push_back({{2.5, -100.0, -3.0}, {2.5, 100.0, 3.0}});
  const auto top = static_cast<std::int32_t>(segs.size() - 2),
             tall = static_cast<std::int32_t>(segs.size() - 1);
  const SegmentGrid whole(segs, R);
  const std::int64_t side = CellBlocks::SideFor(r, R);
  CHECK(side == 4);  // floor(2 (R + delta) / R) + 2
  // Two boxes far apart: a process whose points are in two places.
  CellBlocks blocks(R, side);
  const Point3 lo1{0.5, -0.5, 0.0}, hi1{4.5, 2.5, 0.0}, lo2{40.0, 0.0, 0.0},
      hi2{43.0, 3.0, 0.0};
  blocks.Add(lo1, hi1, r);
  blocks.Add(lo2, hi2, r);
  const SegmentGrid mine(segs, R, blocks);
  std::mt19937_64 gen(7);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (int k = 0; k < 400; k++)
  {
    const bool first = (k % 2 == 0);
    const Point3 &lo = first ? lo1 : lo2, &hi = first ? hi1 : hi2;
    const Point3 x{lo[0] + u(gen) * (hi[0] - lo[0]), lo[1] + u(gen) * (hi[1] - lo[1]), 0.0};
    const double rk = (k % 3 == 0) ? r : u(gen) * r;
    CHECK(mine.Near(x, rk) == whole.Near(x, rk));
  }
  // The boxes' corners exactly, and a point one ulp outside a corner: the margin cell.
  for (const Point3 &x : {lo1, hi1, lo2, hi2})
  {
    CHECK(mine.Near(x, r) == whole.Near(x, r));
  }
  const Point3 off{std::nextafter(lo1[0], -1.0), std::nextafter(lo1[1], -1.0), 0.0};
  CHECK(mine.Near(off, r) == whole.Near(off, r));
  // Every query of the held blocks' whole box stops or reads the whole grid's list: the
  // highest held cell row (the segment `top` there alone) and a cell where the distance
  // rule leaves `tall` out among them.
  const Point3 at_top{12.5, 5.0, 0.0}, above{2.5, 1.0, 4.5};
  const auto top_list = whole.Near(at_top, r), above_list = whole.Near(above, r);
  CHECK(std::find(top_list.begin(), top_list.end(), top) != top_list.end());
  CHECK(std::find(above_list.begin(), above_list.end(), tall) == above_list.end());
  CHECK(mine.Near(at_top, r) == top_list);
  CHECK(mine.Near(above, r) == above_list);
  int lists = 0, stops = 0;
  for (int k = 0; k < 2000; k++)
  {
    const Point3 x{-7.6 + u(gen) * 60.8, -7.6 + u(gen) * 15.2, -7.6 + u(gen) * 15.2};
    try
    {
      const auto found = mine.Near(x, r);
      CHECK(found == whole.Near(x, r));
      lists++;
    }
    catch (const std::logic_error &)
    {
      stops++;
    }
  }
  CHECK((lists > 0 && stops > 0));
  // Between the two boxes, and beyond the reach: a stop by name, never a shorter list.
  for (const Point3 &x : {Point3{22.0, 1.5, 0.0}, Point3{4.5, 2.5, 6.0}})
  {
    try
    {
      (void)mine.Near(x, r);
      FAIL("a query outside the blocks returned");
    }
    catch (const std::logic_error &e)
    {
      CHECK(std::string(e.what()).find("the candidate grid") != std::string::npos);
    }
  }
  // A radius beyond the reach at a held point reads cells of blocks not held: a stop.
  CHECK_THROWS_AS(mine.Near(hi1, 4.0 * r), std::logic_error);
  // No block: every query stops; the refusals.
  const SegmentGrid none(segs, R, CellBlocks(R, side));
  CHECK_THROWS_AS(none.Near(lo1, r), std::logic_error);
  CHECK_THROWS_AS(CellBlocks(R, 0), std::invalid_argument);
  CHECK_THROWS_AS(CellBlocks(0.0, 4), std::invalid_argument);
  CHECK_THROWS_AS(SegmentGrid(segs, R, CellBlocks(2.0 * R, side)), std::invalid_argument);
  CellBlocks bad(R, side);
  CHECK_THROWS_AS(bad.Add(lo1, {std::numeric_limits<double>::infinity(), 0.0, 0.0}, r),
                  std::invalid_argument);
}

TEST_CASE(
    "IdentificationV2 the candidate grid's cell blocks held as runs: the set a list of "
    "every block holds",
    "[identificationv2][Serial]")
{
  // The listed form (every block of every box, as the set was once held) is kept here
  // alone. Random boxes (flat, upright and solid; far apart, overlapping or touching) and
  // reaches: every block of their region and one more a side is held exactly when the list
  // holds it (a query of one cell at the block's first cell lists or stops), and every
  // query of the restricted grid returns the whole grid's list or stops at the first block,
  // in the order (b_0, b_1, b_2), that the list lacks, naming it. A box of n0 x n1 x n2
  // blocks adds n0 n1 runs of 32 B.
  const double R = 0.5, r = R + 1e-9;
  const std::int64_t side = CellBlocks::SideFor(r, R);
  const auto floor_div = [](std::int64_t k, std::int64_t s)
  { return (k >= 0) ? k / s : -((-k + s - 1) / s); };
  const auto cell = [&](double v) { return static_cast<std::int64_t>(std::floor(v / R)); };
  std::mt19937_64 gen(13);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<OwnerSegment> segs;
  for (int i = 0; i < 80; i++)
  {
    OwnerSegment s;
    s.a = {-16.0 + 32.0 * u(gen), -16.0 + 32.0 * u(gen), -8.0 + 16.0 * u(gen)};
    s.b = {s.a[0] + 6.0 * (u(gen) - 0.5), s.a[1] + 6.0 * (u(gen) - 0.5),
           s.a[2] + 2.0 * (u(gen) - 0.5)};
    segs.push_back(s);
  }
  const SegmentGrid whole(segs, R);
  STATIC_REQUIRE(sizeof(CellBlocks::Run) == 32);
  int lists = 0, stops = 0;
  for (int trial = 0; trial < 24; trial++)
  {
    CellBlocks blocks(R, side);
    std::set<std::array<std::int64_t, 3>> listed;
    std::size_t columns = 0;
    for (int k = 0; k < 1 + trial % 7; k++)
    {
      Point3 lo{}, hi{};
      for (std::size_t d = 0; d < 3; d++)
      {
        lo[d] = -12.0 + 24.0 * u(gen);
        hi[d] = lo[d] + (((k + d + trial) % 3 == 0) ? 0.0 : 10.0 * u(gen));
      }
      const double reach = (k % 2 == 0) ? r : 4.0 * u(gen);
      blocks.Add(lo, hi, reach);
      std::array<std::int64_t, 3> b0{}, b1{};
      for (std::size_t d = 0; d < 3; d++)
      {
        b0[d] = floor_div(cell(lo[d] - reach) - 1, side);
        b1[d] = floor_div(cell(hi[d] + reach) + 1, side);
      }
      columns += static_cast<std::size_t>((b1[0] - b0[0] + 1) * (b1[1] - b0[1] + 1));
      for (auto i0 = b0[0]; i0 <= b1[0]; i0++)
      {
        for (auto i1 = b0[1]; i1 <= b1[1]; i1++)
        {
          for (auto i2 = b0[2]; i2 <= b1[2]; i2++)
          {
            listed.insert({i0, i1, i2});
          }
        }
      }
    }
    const SegmentGrid mine(segs, R, blocks);
    const std::size_t runs = blocks.Runs();
    CHECK(runs <= columns);
    CHECK(runs < listed.size());
    std::array<std::int64_t, 3> lo = *listed.begin(), hi = lo;
    for (const auto &k : listed)
    {
      for (std::size_t d = 0; d < 3; d++)
      {
        lo[d] = std::min(lo[d], k[d] - 1), hi[d] = std::max(hi[d], k[d] + 1);
      }
    }
    std::int64_t unlike = 0;
    for (auto j0 = lo[0]; j0 <= hi[0]; j0++)
    {
      for (auto j1 = lo[1]; j1 <= hi[1]; j1++)
      {
        for (auto j2 = lo[2]; j2 <= hi[2]; j2++)
        {
          const Point3 c{(j0 * side + 0.5) * R, (j1 * side + 0.5) * R,
                         (j2 * side + 0.5) * R};
          bool stopped = false;
          try
          {
            (void)mine.Near(c, 0.25 * R);
          }
          catch (const std::logic_error &)
          {
            stopped = true;
          }
          unlike += (stopped == (listed.count({j0, j1, j2}) > 0)) ? 1 : 0;
        }
      }
    }
    CHECK(unlike == 0);
    for (int q = 0; q < 400; q++)
    {
      const Point3 x{-16.0 + 32.0 * u(gen), -16.0 + 32.0 * u(gen), -16.0 + 32.0 * u(gen)};
      const double rq = 3.0 * R * u(gen);
      std::optional<std::array<std::int64_t, 3>> lack;  // the listed form's first lacking
      std::array<std::int64_t, 3> q0{}, q1{};
      for (std::size_t d = 0; d < 3; d++)
      {
        q0[d] = floor_div(cell(x[d] - rq), side), q1[d] = floor_div(cell(x[d] + rq), side);
      }
      for (auto j0 = q0[0]; j0 <= q1[0] && !lack; j0++)
      {
        for (auto j1 = q0[1]; j1 <= q1[1] && !lack; j1++)
        {
          for (auto j2 = q0[2]; j2 <= q1[2] && !lack; j2++)
          {
            if (listed.count({j0, j1, j2}) == 0)
            {
              lack = std::array<std::int64_t, 3>{j0, j1, j2};
            }
          }
        }
      }
      try
      {
        const auto found = mine.Near(x, rq);
        CHECK(!lack);
        CHECK(found == whole.Near(x, rq));
        lists++;
      }
      catch (const std::logic_error &e)
      {
        REQUIRE(lack);
        char named[96];
        std::snprintf(named, sizeof(named), "reads the cell block (%lld, %lld, %lld), ",
                      static_cast<long long>((*lack)[0]),
                      static_cast<long long>((*lack)[1]),
                      static_cast<long long>((*lack)[2]));
        CHECK(std::string(e.what()).find(named) != std::string::npos);
        stops++;
      }
    }
  }
  CHECK((lists > 0 && stops > 0));
}

TEST_CASE("IdentificationV2 the candidate grid's cell blocks held as runs: runs that touch "
          "in a column are one run, and a filled gap joins three",
          "[identificationv2][Serial]")
{
  // One column (b_0, b_1) = (0, 0) of blocks of 4 cells (R = 0.5: a block is 2.0 long): box
  // A adds b_2 in [0, 2] and B [3, 5] (they touch at the seam 2 | 3); C adds [7, 8] and D
  // [10, 11], compacted apart; then E fills the gap [9, 9]; block 6 stays out. The set is
  // two runs; a query across each seam lists the whole grid's candidates, and a query that
  // meets block 6 stops naming it. A join that is missed stops a seam's query at a block
  // the set holds; a join made across a gap lists where the query must stop.
  const double R = 0.5, r = R + 1e-9;
  const std::int64_t side = CellBlocks::SideFor(r, R);
  REQUIRE(side == 4);
  std::vector<OwnerSegment> segs(1);
  segs[0].a = {1.0, 1.0, 0.0};
  segs[0].b = {1.25, 1.0, 24.0};
  const SegmentGrid whole(segs, R);
  CellBlocks blocks(R, side);
  // A box at x = y = 1 with the reach 0.1 takes the cells 0 to 3 there (block 0) and the
  // cells [floor((z_lo - 0.1) / R) - 1, floor((z_hi + 0.1) / R) + 1] along the column.
  const auto add = [&](double z_lo, double z_hi)
  { blocks.Add({1.0, 1.0, z_lo}, {1.0, 1.0, z_hi}, 0.1); };
  add(1.0, 5.0);              // A: cells 0 to 11, blocks 0 to 2
  add(7.0, 10.0);             // B: cells 12 to 21, blocks 3 to 5
  add(15.0, 16.5);            // C: cells 28 to 34, blocks 7 to 8
  add(21.0, 22.5);            // D: cells 40 to 46, blocks 10 to 11
  CHECK(blocks.Runs() == 3);  // [0, 5], [7, 8], [10, 11]
  add(19.0, 19.0);            // E: cells 36 to 39, block 9
  const SegmentGrid mine(segs, R, blocks);
  CHECK(blocks.Runs() == 2);                // [0, 5], [7, 11]
  for (const double z : {6.0, 18.0, 20.0})  // the seams 2 | 3, 8 | 9 and 9 | 10
  {
    const Point3 x{1.0, 1.0, z};
    CAPTURE(z);
    std::vector<std::int32_t> found;
    CHECK_NOTHROW(found = mine.Near(x, 0.6));
    CHECK(!found.empty());
    CHECK(found == whole.Near(x, 0.6));
  }
  for (const double z : {12.0, 14.0})  // blocks 5 and 6, then 6 and 7
  {
    CAPTURE(z);
    bool named = false;
    try
    {
      (void)mine.Near({1.0, 1.0, z}, 0.6);
    }
    catch (const std::logic_error &e)
    {
      named = std::string(e.what()).find("reads the cell block (0, 0, 6), ") !=
              std::string::npos;
    }
    CHECK(named);
  }
}

// PieceDirection is called or inlined by the owner rules of identificationv2ownercells.cpp
// (PlusSideOwner's wall and wedge, KeptCandidates' dominated feet, WedgeOwner) as the
// compiler chooses. That file is compiled with -ffp-contract=off (palace/CMakeLists.txt),
// so that every copy is the written arithmetic: the out-of-line result equals the written
// formula's unfused operations bit for bit, at piece vectors where a fused sum of squares
// gives another length (counted: the case sees a fused copy).
TEST_CASE("IdentificationV2 owner cells: PieceDirection is its written arithmetic, unfused",
          "[identificationv2][Serial]")
{
  std::mt19937_64 gen(20261229);
  std::uniform_real_distribution<double> u(-3.0, 3.0);
  const auto bits = [](const Point3 &p)
  { return std::bit_cast<std::array<std::uint64_t, 3>>(p); };
  std::size_t fused_differs = 0;
  for (int n = 0; n < 20000; n++)
  {
    KeptChain chain;
    chain.x = {{u(gen), u(gen), u(gen)}, {u(gen), u(gen), u(gen)}};
    const Point3 &a = chain.x[0], &b = chain.x[1];
    const double d0 = b[0] - a[0], d1 = b[1] - a[1], d2 = b[2] - a[2];
    // Each product rounded on its own (a fused multiply-add of an exact zero rounds once),
    // then the two sums in the written order.
    const double p0 = std::fma(d0, d0, 0.0), p1 = std::fma(d1, d1, 0.0),
                 p2 = std::fma(d2, d2, 0.0);
    const double L = std::sqrt((p0 + p1) + p2);
    fused_differs += (L != std::sqrt(std::fma(d2, d2, std::fma(d1, d1, p0)))) ? 1 : 0;
    CHECK(bits(PieceDirection(chain, 0, true)) == bits(Point3{d0 / L, d1 / L, d2 / L}));
    CHECK(bits(PieceDirection(chain, 0, false)) == bits(Point3{-d0 / L, -d1 / L, -d2 / L}));
  }
  CAPTURE(fused_differs);
  CHECK(fused_differs > 100);
}
