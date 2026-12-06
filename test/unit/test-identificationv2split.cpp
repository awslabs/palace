// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P5 (the window split and the caps): the unit cases of design
// note 13.1 on small layouts written here (U1-U4: X1's stretches and regions, X3's cut; U5,
// U6: X4's joins and merge; X2: the region template test; U7 and X6: the content; U8-U17
// with U9b: the cut, its causes and THE OWNER LIST) and the recorded layouts of base 13
// (13.0 (a)) read through the npy bridge.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include "models/identificationv2split.hpp"
#include "utils/npyarray.hpp"

using namespace palace::identv2::split;

namespace
{

constexpr double kR = 1.0;    // the matching radius in mesh units
constexpr double kX = 100.0;  // the largest coordinate of the layouts below

// A chain whose reading arclength is its kept arclength (the recorded form's).
SplitChain MakeChain(const std::vector<Point3> &x, bool loop, std::int32_t layer = 0)
{
  SplitChain c;
  c.loop = loop;
  c.x = x;
  c.layer = layer;
  c.q = {0.0};
  const std::size_t n = x.size(), segs = loop ? n : n - 1;
  for (std::size_t k = 0; k < segs; k++)
  {
    const Point3 &a = x[k], &b = x[(k + 1) % n];
    c.q.push_back(c.q.back() +
                  std::sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1]) +
                            (b[2] - a[2]) * (b[2] - a[2])));
  }
  return c;
}

// Claims of one chain from their bounds (reading = kept arclength), section and TRUNC_COND
// marks per claim; appended to cl in (chain, t0) order.
void AddClaims(ClaimSet &cl, std::int32_t chain, const std::vector<double> &bounds,
               const std::vector<int> &section, const std::vector<int> &trunc = {})
{
  for (std::size_t i = 0; i + 1 < bounds.size(); i++)
  {
    const bool t = !trunc.empty() && trunc[i];
    cl.chain.push_back(chain);
    cl.t0_k.push_back(bounds[i]);
    cl.t1_k.push_back(bounds[i + 1]);
    cl.t0_r.push_back(bounds[i]);
    cl.t1_r.push_back(bounds[i + 1]);
    cl.section.push_back(static_cast<std::uint8_t>(section[i]));
    cl.reasons.push_back(static_cast<std::uint16_t>(section[i] ? 0 : (t ? 2 : 4)));
    cl.first.push_back(static_cast<std::int8_t>(section[i] ? -1 : (t ? 1 : 2)));
    cl.flags.push_back(t ? kClaimTruncCond : 0);
  }
}

// THE TEST-ONLY LINEAR SCAN with MetalInBox's signature (note 18 (l)): every kept segment
// of a chain on a queried layer whose plan box meets the query's box.
MetalInBoxFunction ScanOf(const std::vector<SplitChain> &chains)
{
  return [&chains](const MetalInBoxQuery &box)
  {
    MetalInBox out;
    for (std::size_t c = 0; c < chains.size(); c++)
    {
      const SplitChain &ch = chains[c];
      if (std::find(box.layers.begin(), box.layers.end(), ch.layer) == box.layers.end())
      {
        continue;
      }
      const std::size_t n = ch.x.size(), segs = ch.loop ? n : n - 1;
      for (std::size_t k = 0; k < segs; k++)
      {
        const Point3 &a = ch.x[k], &b = ch.x[(k + 1) % n];
        if (std::max(a[0], b[0]) >= box.x0 && std::min(a[0], b[0]) <= box.x1 &&
            std::max(a[1], b[1]) >= box.y0 && std::min(a[1], b[1]) <= box.y1)
        {
          out.kept_chain.push_back(static_cast<std::int32_t>(c));
          out.kept_seg.push_back(static_cast<std::int32_t>(k));
        }
      }
    }
    return out;
  };
}

}  // namespace

TEST_CASE("IdentificationV2 split CutInterval at k L_cap +- tau_id (U1)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const double L = 4.0 * kR;  // K3 as the note writes it
  const double a = 3.0;
  for (int k = 1; k <= 6; k++)
  {
    for (const double g : {k * L - p.tau_id, k * L + p.tau_id})
    {
      INFO("k = " << k << ", g - k L = " << g - k * L);
      const double b = a + g;
      const auto pieces = CutInterval(a, b, p.l_cap, p.tau_id);
      REQUIRE(pieces.size() == static_cast<std::size_t>(k));
      CHECK(pieces.front()[0] == a);
      CHECK(pieces.back()[1] == b);
      const double ge = b - a;  // the interval's length as the cut reads it
      const long j = ge <= L + p.tau_id
                         ? 0
                         : static_cast<long>(std::floor((ge - L + p.tau_id) / (2 * L)));
      for (std::size_t i = 0; i < pieces.size(); i++)
      {
        const double len = pieces[i][1] - pieces[i][0];
        CHECK(len >= L / 2);
        CHECK(len <= L + p.tau_id);
        if (i + 1 < pieces.size())
        {
          CHECK(pieces[i][1] == pieces[i + 1][0]);  // shared bit for bit
        }
        if (static_cast<long>(i) < j || static_cast<long>(pieces.size() - i) <= j)
        {
          CHECK(std::abs(len - L) <= 1e-12 * L);  // exactly L_cap from EACH end
        }
        else
        {
          const double mid = pieces[j][1] - pieces[j][0];
          CHECK(std::abs(len - mid) <= 1e-12 * L);  // the middle in equal pieces
        }
      }
    }
  }
  // Between the band and 4.1 R the interval is two pieces; below L_cap / 2 it is whole.
  CHECK(CutInterval(0.0, 4.05 * kR, p.l_cap, p.tau_id).size() == 2);
  CHECK(CutInterval(0.0, 1.0 * kR, p.l_cap, p.tau_id).size() == 1);
  CHECK(CutInterval(0.0, 12.5 * kR, p.l_cap, p.tau_id).size() == 4);
}

TEST_CASE("IdentificationV2 split Stretches: runs, loops and TRUNC_COND runs (X1)",
          "[identificationv2][Serial]")
{
  const std::vector<Point3> square = {{0, 0, 0}, {10, 0, 0}, {10, 10, 0}, {0, 10, 0}};
  std::vector<SplitChain> chains = {MakeChain({{0, 0, 0}, {70, 0, 0}}, false),
                                    MakeChain(square, true), MakeChain(square, true),
                                    MakeChain(square, true), MakeChain(square, true)};
  ClaimSet cl;
  AddClaims(cl, 0, {0, 10, 20, 30, 40, 50, 60, 70}, {1, 0, 0, 1, 0, 0, 0},
            {0, 0, 0, 0, 1, 1, 0});
  AddClaims(cl, 1, {-2, 8, 16, 24, 30, 38}, {0, 1, 0, 0, 0}, {0, 0, 1, 0, 0});
  AddClaims(cl, 2, {0, 20, 40}, {0, 0});
  AddClaims(cl, 3, {0, 15, 40}, {0, 0}, {1, 1});
  AddClaims(cl, 4, {-1, 9, 30, 39}, {0, 0, 0}, {1, 0, 1});
  const StretchSet st = Stretches(cl, chains);
  REQUIRE(st.stretches.size() == 5);
  CHECK(st.stretches[0].claims == std::vector<std::int32_t>{1, 2});
  CHECK(st.stretches[1].claims == std::vector<std::int32_t>{6});
  // the runs at both ends of loop 1 join across its start: claims 10, 11, then 7
  CHECK(st.stretches[2].claims == std::vector<std::int32_t>{10, 11, 7});
  CHECK(st.stretches[2].t0 == 24.0 - 40.0);
  CHECK(st.stretches[2].t1 == 8.0);
  CHECK_FALSE(st.stretches[2].closed);
  CHECK(st.stretches[3].claims == std::vector<std::int32_t>{12, 13});
  CHECK(st.stretches[3].closed);  // a whole non-section loop
  CHECK(st.stretches[4].claims == std::vector<std::int32_t>{17});
  REQUIRE(st.trunc_runs.size() == 4);
  CHECK(st.trunc_runs[0].claims == std::vector<std::int32_t>{4, 5});
  CHECK(st.trunc_runs[1].claims == std::vector<std::int32_t>{9});
  CHECK(st.trunc_runs[2].claims == std::vector<std::int32_t>{14, 15});
  CHECK(st.trunc_runs[2].whole_loop);  // every claim of loop 3 flagged: ONE tier-5 owner
  CHECK(st.trunc_runs[3].claims ==
        std::vector<std::int32_t>{18, 16});  // joined across start
  CHECK_FALSE(st.trunc_runs[3].whole_loop);
  ClaimSet bad;
  AddClaims(bad, 0, {0, 10}, {1}, {1});
  CHECK_THROWS(Stretches(bad, chains));
}

TEST_CASE("IdentificationV2 split slivers are never dropped (U2)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const double s = 0.5 * p.tau_id;
  const std::vector<SplitChain> chains = {
      MakeChain({{0, 0, 0}, {5, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false)};
  const auto check_cover = [&](const std::vector<SplitPiece> &pieces, double t0, double t1)
  {
    REQUIRE_FALSE(pieces.empty());
    CHECK(pieces.front().lo.t == t0);
    CHECK(pieces.back().hi.t == t1);
    for (std::size_t i = 0; i < pieces.size(); i++)
    {
      CHECK(pieces[i].hi.t - pieces[i].lo.t > p.tau_id);  // no sliver piece
      if (i + 1 < pieces.size())
      {
        CHECK(pieces[i].hi.t == pieces[i + 1].lo.t);
      }
    }
  };
  // (a) an inner sliver between two claim bounds: both anchors become their midpoint
  ClaimSet a;
  AddClaims(a, 0, {0, 5, 5 + s, 20}, {0, 0, 0});
  const StretchSet sa = Stretches(a, chains);
  REQUIRE(sa.stretches.size() == 1);
  const auto pa = SplitStretch(sa.stretches[0], chains[0], a, p);
  check_cover(pa, 0.0, 20.0);
  CHECK(pa.size() == 6);
  CHECK(pa[1].hi.t == 0.5 * (5.0 + (5.0 + s)));
  CHECK(pa[1].hi.claim == -1);  // P5's own end
  CHECK(pa.front().lo.claim == 0);
  CHECK(pa.back().hi.claim == 2);
  CHECK(pa.back().hi.side == 1);
  // (b) a sliver at the stretch's end joins its neighbour: the end is kept
  ClaimSet b;
  AddClaims(b, 0, {0, 10, 10 + s, 20}, {0, 0, 1});
  const StretchSet sb = Stretches(b, chains);
  REQUIRE(sb.stretches.size() == 1);
  const auto pb = SplitStretch(sb.stretches[0], chains[0], b, p);
  check_cover(pb, 0.0, 10.0 + s);
  CHECK(pb.size() == 3);
  CHECK(pb.back().hi.claim == 1);
  // (c) a sliver that is no claim's bound is removed into its neighbour
  // (JoinSliverIntervals)
  const auto joined = JoinSliverIntervals({{0.0, 0}, {4.0, -1}, {4.0 + s, 1}, {9.0, 2, 1}},
                                          {0.0, 9.0}, 0.0, p.tau_id);
  REQUIRE(joined.size() == 3);
  CHECK(joined[1].t == 4.0 + s);
}

namespace
{

using Segment = std::array<Point3, 2>;

std::vector<Segment> PieceSegments(const std::vector<SplitPiece> &pieces,
                                   const SplitChain &chain)
{
  std::vector<Segment> out;
  for (const SplitPiece &pc : pieces)
  {
    out.push_back({ChainPosition(chain, pc.lo.t), ChainPosition(chain, pc.hi.t)});
  }
  return out;
}

bool Near(const Point3 &a, const Point3 &b)
{
  return std::abs(a[0] - b[0]) + std::abs(a[1] - b[1]) + std::abs(a[2] - b[2]) <= 1e-9;
}

// The same set of pieces, each in either orientation.
bool SameSegments(const std::vector<Segment> &u, const std::vector<Segment> &v)
{
  if (u.size() != v.size())
  {
    return false;
  }
  for (const Segment &s : u)
  {
    const bool found = std::any_of(v.begin(), v.end(),
                                   [&s](const Segment &w)
                                   {
                                     return (Near(s[0], w[0]) && Near(s[1], w[1])) ||
                                            (Near(s[0], w[1]) && Near(s[1], w[0]));
                                   });
    if (!found)
    {
      return false;
    }
  }
  return true;
}

// The pieces of every stretch of one chain whose claims are all non-section.
std::vector<SplitPiece> SplitAll(const SplitChain &chain, const std::vector<double> &bounds)
{
  const SplitParams p = MakeSplitParams(kR, kX);
  ClaimSet cl;
  AddClaims(cl, 0, bounds, std::vector<int>(bounds.size() - 1, 0));
  std::vector<SplitPiece> out;
  for (const Stretch &s : Stretches(cl, {chain}).stretches)
  {
    const auto pcs = SplitStretch(s, chain, cl, p);
    out.insert(out.end(), pcs.begin(), pcs.end());
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 split a stretch read reversed and mirrored (U3)",
          "[identificationv2][Serial]")
{
  const std::vector<Point3> x = {{0, 0, 0}, {7, 0, 0}, {7, 5, 0}, {15, 5, 0}, {15, 12, 0}};
  const SplitChain fwd = MakeChain(x, false);
  const double L = fwd.q.back();
  REQUIRE(L == 27.0);
  const std::vector<double> bounds = {0.0, 3.0, 12.5, 21.0, 27.0};
  const auto pf = PieceSegments(SplitAll(fwd, bounds), fwd);
  CHECK(pf.size() == 9);
  std::vector<double> rbounds;
  for (auto it = bounds.rbegin(); it != bounds.rend(); ++it)
  {
    rbounds.push_back(L - *it);
  }
  // read reversed: the same pieces
  const SplitChain rev = MakeChain({x.rbegin(), x.rend()}, false);
  CHECK(SameSegments(pf, PieceSegments(SplitAll(rev, rbounds), rev)));
  // mirrored (x -> -x; P1's walk keeps the metal on the left, so it reverses): mirrored
  // pieces
  std::vector<Point3> xm;
  for (auto it = x.rbegin(); it != x.rend(); ++it)
  {
    xm.push_back({-(*it)[0], (*it)[1], (*it)[2]});
  }
  const SplitChain mir = MakeChain(xm, false);
  auto pm = PieceSegments(SplitAll(mir, rbounds), mir);
  for (Segment &s : pm)
  {
    s[0][0] = -s[0][0];
    s[1][0] = -s[1][0];
  }
  CHECK(SameSegments(pf, pm));
}

TEST_CASE("IdentificationV2 split an anchor-free loop from its A10 start (U4)",
          "[identificationv2][Serial]")
{
  // An irregular octagon; its A10 node (P2's, an input) is the node (9, 7).
  const std::vector<Point3> x0 = {{0, 0, 0}, {6, -1, 0}, {11, 2, 0}, {9, 7, 0},
                                  {5, 9, 0}, {1, 8, 0},  {-2, 5, 0}, {-1, 2, 0}};
  const Point3 a10 = {9, 7, 0};
  const auto build = [&](int r, bool mirror, double angle)
  {
    std::vector<Point3> x;
    for (std::size_t i = 0; i < x0.size(); i++)
    {
      const std::size_t k = mirror ? (x0.size() - i + r) % x0.size() : (i + r) % x0.size();
      const double px = mirror ? -x0[k][0] : x0[k][0], py = x0[k][1];
      x.push_back({std::cos(angle) * px - std::sin(angle) * py,
                   std::sin(angle) * px + std::cos(angle) * py, 0.0});
    }
    SplitChain c = MakeChain(x, true);
    for (std::size_t i = 0; i < x.size(); i++)
    {
      const std::size_t k = mirror ? (x0.size() - i + r) % x0.size() : (i + r) % x0.size();
      if (x0[k] == a10)
      {
        c.a10 = c.q[i];
      }
    }
    auto seg = PieceSegments(SplitAll(c, {0.0, c.q.back()}), c);
    for (Segment &s : seg)  // back to the first frame
    {
      for (Point3 &P : s)
      {
        const double px = std::cos(angle) * P[0] + std::sin(angle) * P[1];
        const double py = -std::sin(angle) * P[0] + std::cos(angle) * P[1];
        P = {mirror ? -px : px, py, 0.0};
      }
    }
    return seg;
  };
  const auto ref = build(0, false, 0.0);
  CHECK(ref.size() >= 8);
  for (int r = 0; r < 8; r++)
  {
    INFO("rotation " << r);
    CHECK(SameSegments(ref, build(r, false, r * std::atan(1.0))));
    CHECK(SameSegments(ref, build(r, true, r * std::atan(1.0))));
  }
}

TEST_CASE("IdentificationV2 split Regions link within D - tau_id on one layer (X1)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const auto line = [](double y, std::int32_t layer)
  { return MakeChain({{0, y, 0}, {10, y, 0}}, false, layer); };
  const std::vector<SplitChain> chains = {
      line(0.0, 0),
      line(2.0, 0),
      line(6.0, 0),
      line(-1.0, 1),  // another layer, 1 R from the first in plan: no link (K19)
      line(20.0, 0),
      line(20.0 + p.D, 0),  // exactly D apart: no link (strict, banded)
      line(30.0, 0),
      line(30.0 + (p.D - 2 * p.tau_id), 0)};
  ClaimSet cl;
  for (std::int32_t c = 0; c < static_cast<std::int32_t>(chains.size()); c++)
  {
    AddClaims(cl, c, {0.0, 10.0}, {0});
  }
  const StretchSet st = Stretches(cl, chains);
  REQUIRE(st.stretches.size() == chains.size());
  const auto lab = Regions(st.stretches, chains, p, ScanOf(chains));
  CHECK(lab == std::vector<std::int64_t>{0, 0, 1, 2, 3, 4, 5, 5});
}

namespace
{

// A meander along x (segments of width 0.5 R and height h), rotated by angle: its arclength
// folds by about 1.7, so a 6-R union stays within the 4-R diameter and an 8-R one does not.
SplitChain Meander(double angle, int nseg = 40, double h = 0.6875)
{
  std::vector<Point3> x;
  for (int i = 0; i <= nseg; i++)
  {
    const double px = 0.5 * i, py = (i % 2) ? h : 0.0;
    x.push_back({std::cos(angle) * px - std::sin(angle) * py,
                 std::sin(angle) * px + std::cos(angle) * py, 0.0});
  }
  return MakeChain(x, false);
}

// Pieces of chain 0 from consecutive ends (P5's own ends).
std::vector<SplitPiece> PiecesAt(const std::vector<double> &ends)
{
  std::vector<SplitPiece> out;
  for (std::size_t i = 0; i + 1 < ends.size(); i++)
  {
    out.push_back({0, SplitEnd{ends[i]}, SplitEnd{ends[i + 1]}});
  }
  return out;
}

// The units as lists of their pieces' starts.
std::vector<std::vector<double>> Starts(const std::vector<std::vector<SplitPiece>> &units)
{
  std::vector<std::vector<double>> out;
  for (const auto &u : units)
  {
    out.emplace_back();
    for (const SplitPiece &pc : u)
    {
      out.back().push_back(pc.lo.t);
    }
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 split short - long - short over the caps, order-free (U5)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  using V = std::vector<std::vector<double>>;
  for (int r = 0; r < 8; r++)
  {
    INFO("rotation " << r);
    const std::vector<SplitChain> ch = {Meander(r * std::atan(1.0))};
    const auto units = [&](const std::vector<double> &ends)
    { return Starts(JoinShort(PiecesAt(ends), ch, p, false)); };
    // the conflict: each pair holds the caps, the triple breaks the diameter cap
    const auto pcs = PiecesAt({5.0, 6.8, 10.8, 12.7});
    REQUIRE(SpansDiameter({pcs[0], pcs[1]}, ch) <= p.l_cap);
    REQUIRE(SpansDiameter({pcs[1], pcs[2]}, ch) <= p.l_cap);
    REQUIRE(SpansDiameter(pcs, ch) > p.l_cap + p.tau_id);
    CHECK(units({5.0, 6.8, 10.8, 12.7}) == V{{5.0, 6.8}, {10.8}});  // the shorter joins
    CHECK(units({5.0, 6.9, 10.9, 12.7}) == V{{5.0}, {6.9, 10.9}});  // in either order
    CHECK(units({5.0, 6.9, 10.9, 12.8 + 0.5 * p.tau}) ==
          V{{5.0}, {6.9}, {10.9}});  // tie: none
    CHECK(units({5.0, 6.9, 10.9, 12.8 + 2.0 * p.tau}) == V{{5.0, 6.9}, {10.9}});
    // C14's band at 2 R: a piece within tau_id below 2 R is not short; beyond the band it
    // is
    CHECK(units({5.0, 7.0 - 0.5 * p.tau_id, 11.0}) == V{{5.0}, {7.0 - 0.5 * p.tau_id}});
    CHECK(units({5.0, 7.0 + p.tau_id, 11.0}) == V{{5.0}, {7.0 + p.tau_id}});
    CHECK(units({5.0, 7.0 - 2.0 * p.tau_id, 11.0}) == V{{5.0, 7.0 - 2.0 * p.tau_id}});
    // two shorts that chose each other join (the second chose its shorter neighbour back)
    CHECK(units({5.0, 6.0, 7.5, 11.5}) == V{{5.0, 6.0}, {7.5}});
    // a short whose shorter neighbour chose another does not join it (no choice back)
    CHECK(units({5.0, 6.5, 7.5, 8.0, 12.0}) == V{{5.0}, {6.5, 7.5}, {8.0}});
    CHECK(units({5.0, 6.5, 7.5, 9.0, 13.0}) == V{{5.0}, {6.5}, {7.5}, {9.0}});
    // the arclength cap: a triple of 7.97 R on a tighter fold (diameter within 4 R) joins
    // whole
    const std::vector<SplitChain> tight = {Meander(r * std::atan(1.0), 40, 0.98)};
    const auto tpcs = PiecesAt({5.0, 6.98, 10.98, 12.97});
    REQUIRE(SpansDiameter(tpcs, tight) <= p.l_cap);
    CHECK(Starts(JoinShort(tpcs, tight, p, false)) == V{{5.0, 6.98, 10.98}});
  }
}

TEST_CASE("IdentificationV2 split no merge across regions; equidistant units (U6)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  std::mt19937 gen(20261203);
  std::uniform_real_distribution<double> pos(0.0, 15.0), ang(0.0, 6.283185307179586),
      len(0.5, 3.0);
  std::vector<SplitChain> chains;
  ClaimSet cl;
  for (std::int32_t c = 0; c < 60; c++)
  {
    const double x = pos(gen), y = pos(gen), a = ang(gen), l = len(gen);
    chains.push_back(
        MakeChain({{x, y, 0}, {x + l * std::cos(a), y + l * std::sin(a), 0}}, false));
    AddClaims(cl, c, {0.0, chains.back().q.back()}, {0});
  }
  const StretchSet st = Stretches(cl, chains);
  const auto lab = Regions(st.stretches, chains, p, ScanOf(chains));
  std::vector<SplitPiece> units;
  std::vector<std::int64_t> unit_region;
  for (std::size_t s = 0; s < st.stretches.size(); s++)
  {
    const auto pcs = SplitStretch(st.stretches[s], chains[st.stretches[s].chain], cl, p);
    for (const auto &u : JoinShort(pcs, chains, p, st.stretches[s].closed))
    {
      AppendUnitSpans(u, p, units);
    }
    unit_region.resize(units.size(), lab[s]);
  }
  int close = 0;
  for (std::size_t i = 0; i < units.size(); i++)
  {
    for (std::size_t j = i + 1; j < units.size(); j++)
    {
      const Point3 a =
          ChainPosition(chains[units[i].chain], (units[i].lo.t + units[i].hi.t) / 2);
      const Point3 b =
          ChainPosition(chains[units[j].chain], (units[j].lo.t + units[j].hi.t) / 2);
      if (std::hypot(a[0] - b[0], a[1] - b[1]) < p.d_merge - p.tau_id)
      {
        close++;
        CHECK(unit_region[i] == unit_region[j]);  // regions never block a merge (8.3)
      }
    }
  }
  CHECK(close > 10);
  // three units with equidistant midpoints (2 R): no unique nearest, no merge (C5)
  const auto unit_at = [](double x, double y, double a)
  {
    return MakeChain({{x - 0.5 * std::cos(a), y - 0.5 * std::sin(a), 0},
                      {x + 0.5 * std::cos(a), y + 0.5 * std::sin(a), 0}},
                     false);
  };
  const double h = std::sqrt(3.0);
  const std::vector<SplitChain> tri = {unit_at(0, 0, 0.3), unit_at(2, 0, 1.1),
                                       unit_at(1, h, 2.0)};
  const std::vector<SplitPiece> tu = {
      {0, {0.0}, {1.0}}, {1, {0.0}, {1.0}}, {2, {0.0}, {1.0}}};
  CHECK(Merge(tu, tri, p, p.l_cap, p.lambda_cap).size() == 3);
  // three in a row 2 R apart: the middle one has two nearest, so neither pair merges
  const std::vector<SplitChain> row = {unit_at(0, 0, 0.3), unit_at(2, 0, 1.1),
                                       unit_at(4, 0, 2.0)};
  CHECK(Merge(tu, row, p, p.l_cap, p.lambda_cap).size() == 3);
  const std::vector<SplitChain> row2 = {unit_at(4, 0, 0.3), unit_at(2, 0, 1.1),
                                        unit_at(0, 0, 2.0)};
  CHECK(Merge(tu, row2, p, p.l_cap, p.lambda_cap).size() == 3);
  // two units 2 R apart merge; 2.5 R apart (beyond D, within 1.1 D) do not
  CHECK(Merge({tu[0], tu[1]}, tri, p, p.l_cap, p.lambda_cap).size() == 1);
  const std::vector<SplitChain> far = {unit_at(0, 0, 0.3), unit_at(2.5, 0, 1.1)};
  CHECK(Merge({tu[0], tu[1]}, far, p, p.l_cap, p.lambda_cap).size() == 2);
}

TEST_CASE("IdentificationV2 split joins read reversed: the same units (U3, X4)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const SplitChain fwd = Meander(0.0);
  const SplitChain rev = MakeChain({fwd.x.rbegin(), fwd.x.rend()}, false);
  const double L = fwd.q.back();
  const auto spans = [&](const SplitChain &c, const std::vector<double> &ends, bool back)
  {
    std::vector<std::array<double, 2>> out;
    for (const auto &u : JoinShort(PiecesAt(ends), {c}, p, false))
    {
      const double lo = u.front().lo.t, hi = u.back().hi.t;
      out.push_back(back ? std::array<double, 2>{L - hi, L - lo}
                         : std::array<double, 2>{lo, hi});
    }
    std::sort(out.begin(), out.end());
    return out;
  };
  for (const double e :
       {14.0, 13.5})  // a short between two equal neighbours (tau: no choice)
  {
    INFO("last end " << e);
    const auto f = spans(fwd, {5.0, 9.0, 10.0, e}, false);
    const auto r = spans(rev, {L - e, L - 10.0, L - 9.0, L - 5.0}, true);
    REQUIRE(f.size() == r.size());
    for (std::size_t i = 0; i < f.size(); i++)
    {
      CHECK(std::abs(f[i][0] - r[i][0]) <= 1e-9);
      CHECK(std::abs(f[i][1] - r[i][1]) <= 1e-9);
    }
    CHECK(f.size() == (e == 14.0 ? 3 : 2));
  }
}

namespace
{

// X2's layouts: a chain along +x on z = 0, metal on its left (+y): sheet normal +z.
SplitChain SheetChain(const std::vector<Point3> &x, bool loop)
{
  SplitChain c = MakeChain(x, loop);
  const double dx = x[1][0] - x[0][0], dy = x[1][1] - x[0][1];
  const double n = std::sqrt(dx * dx + dy * dy);
  c.n_metal0 = {-dy / n, dx / n, 0.0};
  return c;
}

ChainMembers Members(const std::vector<std::array<double, 2>> &ab,
                     const std::vector<int> &turn)
{
  ChainMembers m;
  for (std::size_t j = 0; j < ab.size(); j++)
  {
    m.a.push_back(ab[j][0]);
    m.b.push_back(ab[j][1]);
    m.turn.push_back(static_cast<std::uint8_t>(turn[j]));
  }
  return m;
}

// One edge item of a kind with its segments, or one face item with its triangles.
void AddEdgeItem(ItemSet &it, std::uint8_t kind,
                 const std::vector<std::array<Point3, 2>> &s)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (const auto &e : s)
  {
    it.seg_a.push_back(e[0]);
    it.seg_b.push_back(e[1]);
    it.seg_item.push_back(static_cast<std::int32_t>(it.kind.size()));
  }
  it.kind.push_back(kind);
  it.plane_p0.push_back({nan, nan, nan});
  it.plane_n.push_back({nan, nan, nan});
  it.outer_class.push_back(0);
  it.flags.push_back(0);
}
void AddFaceItem(ItemSet &it, std::uint8_t kind,
                 const std::vector<std::array<double, 9>> &t)
{
  for (const auto &tri : t)
  {
    it.tri.push_back(tri);
    it.tri_item.push_back(static_cast<std::int32_t>(it.kind.size()));
  }
  it.kind.push_back(kind);
  it.plane_p0.push_back({t[0][0], t[0][1], t[0][2]});
  it.plane_n.push_back({0.0, 0.0, 1.0});
  it.outer_class.push_back(kind == kItemTrunc ? kOuterOther : 0);
  it.flags.push_back(0);
}

// A horizontal triangle over x in [x0, x1] at height z (and its tilt: z + dz at the apex).
std::array<double, 9> Flat(double x0, double x1, double z, double dz = 0.0)
{
  return {x0, -1.0, z, x1, -1.0, z, 0.5 * (x0 + x1), 1.0, z + dz};
}

std::vector<Stretch> OneStretch(std::int32_t chain, double t0, double t1,
                                bool closed = false)
{
  Stretch s;
  s.chain = chain;
  s.t0 = t0;
  s.t1 = t1;
  s.closed = closed;
  return {s};
}

}  // namespace

TEST_CASE("IdentificationV2 split ReadingRuns as base 13's CurveShape runs (X2)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const double tol = p.tau_id;
  const auto check =
      [](const std::vector<ReadingRun> &r, const std::vector<std::array<double, 3>> &want)
  {
    REQUIRE(r.size() == want.size());
    for (std::size_t i = 0; i < r.size(); i++)
    {
      INFO("run " << i);
      CHECK(r[i].member == static_cast<std::int32_t>(want[i][0]));
      CHECK(r[i].a == want[i][1]);
      CHECK(r[i].b == want[i][2]);
    }
  };
  const SplitChain open = SheetChain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false);
  check(ReadingRuns(Members({{6, 8}, {2, 4}}, {1, 0}), open, tol),
        {{-1, 0, 2}, {1, 2, 4}, {-1, 4, 6}, {0, 6, 8}, {-1, 8, 20}});
  // a start within tol of the previous end starts there; an end within tol of L reaches L
  check(ReadingRuns(Members({{2, 4}, {4 + 0.5 * tol, 20 - 0.5 * tol}}, {1, 1}), open, tol),
        {{-1, 0, 2}, {0, 2, 4}, {1, 4, 20}});
  check(ReadingRuns(Members({}, {}), open, tol), {{-1, 0, 20}});
  // a loop: the member passing L first, one turn back; a loop window: one run
  const SplitChain loop = SheetChain({{0, 0, 0}, {5, 0, 0}, {5, 5, 0}, {0, 5, 0}}, true);
  check(ReadingRuns(Members({{18, 22}, {5, 7}}, {1, 0}), loop, tol),
        {{0, -2, 2}, {-1, 2, 5}, {1, 5, 7}, {-1, 7, 18}});
  ChainMembers whole = Members({{5, 7}}, {1});
  whole.loop_window = true;
  check(ReadingRuns(whole, loop, tol), {{-2, 0, 20}});
}

TEST_CASE("IdentificationV2 split the region template test: ONE TURN run (X2)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const double tau_id = p.tau_id;
  const std::vector<SplitChain> open = {
      SheetChain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false)};
  const std::vector<ChainMembers> m = {Members({{6, 8}, {12, 14}}, {1, 0})};
  CHECK(TurnMemberOf(OneStretch(0, 6, 8), open, m, p) == 0);
  CHECK(TurnMemberOf(OneStretch(0, 6 + 0.9 * tau_id, 8 - 0.9 * tau_id), open, m, p) == 0);
  CHECK(TurnMemberOf(OneStretch(0, 6 + 1.1 * tau_id, 8), open, m, p) == -1);
  CHECK(TurnMemberOf(OneStretch(0, 6, 8 + 1.1 * tau_id), open, m, p) == -1);
  CHECK(TurnMemberOf(OneStretch(0, 12, 14), open, m, p) == -1);  // a WINDOW member
  CHECK(TurnMemberOf(OneStretch(0, 0, 6), open, m, p) == -1);    // a LINE run
  std::vector<Stretch> two = OneStretch(0, 6, 8);
  two.push_back(OneStretch(0, 12, 14)[0]);
  CHECK(TurnMemberOf(two, open, m, p) == -1);
  // a loop: the member across the start matches as X1 hands it (t0 < 0) and one turn on
  const std::vector<SplitChain> loop = {
      SheetChain({{0, 0, 0}, {5, 0, 0}, {5, 5, 0}, {0, 5, 0}}, true)};
  const std::vector<ChainMembers> ml = {Members({{18, 22}, {5, 7}}, {1, 1})};
  CHECK(TurnMemberOf(OneStretch(0, -2, 2), loop, ml, p) == 0);
  CHECK(TurnMemberOf(OneStretch(0, 18, 22), loop, ml, p) == 0);
  CHECK(TurnMemberOf(OneStretch(0, 5, 7), loop, ml, p) == 1);
  CHECK(TurnMemberOf(OneStretch(0, 0, 20, true), loop, ml, p) == -1);  // closed
  std::vector<ChainMembers> mw = ml;
  mw[0].loop_window = true;
  CHECK(TurnMemberOf(OneStretch(0, 5, 7), loop, mw, p) == -1);
}

TEST_CASE("IdentificationV2 split SegmentTriangleDistance exact (X2)",
          "[identificationv2][Serial]")
{
  const std::array<double, 9> t = {0, 0, 0, 4, 0, 0, 0, 4, 0};
  CHECK(SegmentTriangleDistance({1, 1, -1}, {1, 1, 1}, t) == 0.0);   // crosses
  CHECK(SegmentTriangleDistance({1, 1, 2}, {2, 1, 2}, t) == 2.0);    // above: height
  CHECK(SegmentTriangleDistance({1, -3, 0}, {2, -3, 0}, t) == 3.0);  // beside an edge
  CHECK(std::abs(SegmentTriangleDistance({5, 5, 0}, {5, 5, 0}, t) - std::sqrt(18.0)) <=
        1e-15);  // a point beside the hypotenuse
  CHECK(SegmentTriangleDistance({1, 1, 2}, {1, 1, 2}, t) == 2.0);  // a point above
  const std::array<double, 9> flat = {0, 0, 0, 1, 0, 0, 2, 0, 0};  // no area
  CHECK(SegmentTriangleDistance({1, 1, 0}, {1, 2, 0}, flat) == 1.0);
}

TEST_CASE("IdentificationV2 split the region template test: the domain at a_drive (X2)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const double a = kTemplateRadiusR * kR;  // a_drive = 3 R
  const std::vector<SplitChain> ch = {
      SheetChain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false)};
  const std::vector<ChainMembers> m = {Members({{8, 12}, {14, 16}}, {1, 0})};
  const std::vector<Stretch> reg = OneStretch(0, 8, 12);
  const auto test = [&](const ItemSet &it) { return TemplateTest(reg, ch, m, it, p); };
  {
    const RegionTemplate r = test(ItemSet{});
    CHECK(r.member == 0);
    CHECK(std::isnan(r.facing_gap));
    CHECK(test(ItemSet{}).member == TurnMemberOf(reg, ch, m, p));
  }
  // a part (LINE, BENT) is context; END, C, F, W, DIEL within a_drive block (strictly)
  for (const std::uint8_t kind :
       {kItemLine, kItemBent, kItemEnd, kItemC, kItemF, kItemW, kItemDiel})
  {
    INFO("edge kind " << int(kind));
    const bool part = kind == kItemLine || kind == kItemBent;
    ItemSet in, at;
    AddEdgeItem(in, kind, {{Point3{9, a - 1e-9, 0}, Point3{11, a - 1e-9, 0}}});
    AddEdgeItem(at, kind, {{Point3{10, a, 0}, Point3{10, a, 0}}});
    CHECK(DomainClear(reg, ch, in, p) == part);
    CHECK(test(in).member == (part ? 0 : -1));
    CHECK(DomainClear(reg, ch, at, p));
  }
  // a TRUNC triangle within a_drive blocks, at a_drive it does not; a face beyond the
  // stretch's end is measured from it
  for (const double x : {12 + a - 1e-9, 12 + a})
  {
    ItemSet it;
    AddFaceItem(it, kItemTrunc, {{x, -1, -1, x, 1, -1, x, 0, 1}});
    CHECK(DomainClear(reg, ch, it, p) == (x == 12 + a));
  }
  {
    ItemSet it;  // an END beyond the stretch's end, within a_drive of it, blocks
    AddEdgeItem(it, kItemEnd, {{Point3{12 + a - 1e-9, 0, 0}, Point3{12 + a - 1e-9, 0, 0}}});
    CHECK(!DomainClear(reg, ch, it, p));
  }
}

TEST_CASE("IdentificationV2 split the region template test: faces and the facing gap (X2)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const double a = kTemplateRadiusR * kR, tau = p.tau;
  const std::vector<SplitChain> ch = {
      SheetChain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false)};
  const std::vector<ChainMembers> m = {Members({{8, 12}, {14, 16}}, {1, 0})};
  const std::vector<Stretch> reg = OneStretch(0, 8, 12);
  const auto faces = [](std::uint8_t kind, const std::vector<std::array<double, 9>> &t)
  {
    ItemSet it;
    AddFaceItem(it, kind, t);
    return it;
  };
  // a parallel metal plane is the facing plane: clear, its gap the least height
  {
    const ItemSet it = faces(kItemMFace, {Flat(9, 11, 1.5), Flat(9, 11, -0.8)});
    const RegionTemplate r = TemplateTest(reg, ch, m, it, p);
    CHECK(r.member == 0);
    CHECK(r.facing_gap == 0.8);
  }
  CHECK(std::isnan(FacingGap(reg, ch, faces(kItemMFace, {Flat(9, 11, a + 0.2)}), p)));
  CHECK(FacingGap(reg, ch, faces(kItemMFace, {Flat(9, 11, a)}), p) == a);  // <= a_drive
  CHECK(
      DomainClear(reg, ch, faces(kItemMFace, {Flat(9, 11, a, 1.0)}), p));  // tilted, beyond
  // the sheet's own plane (|h| <= tau): clear, no gap
  {
    const ItemSet it = faces(kItemMFace, {Flat(9, 11, 0.5 * tau)});
    CHECK(DomainClear(reg, ch, it, p));
    CHECK(std::isnan(FacingGap(reg, ch, it, p)));
  }
  // a tilt within tau is parallel; beyond it the metal face blocks (and gives no gap)
  CHECK(DomainClear(reg, ch, faces(kItemMFace, {Flat(9, 11, 1.5, 0.5 * tau)}), p));
  {
    const ItemSet it = faces(kItemMFace, {Flat(9, 11, 1.5, 2.0 * tau)});
    CHECK(!DomainClear(reg, ch, it, p));
    CHECK(TemplateTest(reg, ch, m, it, p).member == -1);
    CHECK(std::isnan(TemplateTest(reg, ch, m, it, p).facing_gap));
    CHECK(std::isnan(FacingGap(reg, ch, it, p)));
  }
  // a dielectric face blocks even when parallel; a TRUNC patch blocks; neither is a gap
  for (const std::uint8_t kind : {kItemDFace, kItemTrunc})
  {
    const ItemSet it = faces(kind, {Flat(9, 11, 1.5)});
    CHECK(!DomainClear(reg, ch, it, p));
    CHECK(std::isnan(FacingGap(reg, ch, it, p)));
  }
  // a WINDOW member with a clear domain is no template; the sheet read from the chain's
  // first segment, a zero normal refused by name when a face must be read
  CHECK(TemplateTest(OneStretch(0, 14, 16), ch, m, ItemSet{}, p).member == -1);
  std::vector<SplitChain> bare = ch;
  bare[0].n_metal0 = {0.0, 0.0, 0.0};
  CHECK(DomainClear(reg, bare, ItemSet{}, p));
  CHECK_THROWS(DomainClear(reg, bare, faces(kItemMFace, {Flat(9, 11, 1.5)}), p));
  // a chain in the plane y = 0 (metal on +z): its sheet normal is y, the face x = 10.5
  // parallel to it is no facing plane of a z sheet: it blocks there and reads here
  {
    SplitChain v = MakeChain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false);
    v.n_metal0 = {0.0, 0.0, 1.0};
    const std::vector<SplitChain> vc = {v};
    const ItemSet it = faces(kItemMFace, {{9, 1.2, -1, 11, 1.2, -1, 10, 1.2, 1}});
    CHECK(TemplateTest(reg, vc, m, it, p).facing_gap == 1.2);
    CHECK(!DomainClear(reg, ch, it, p));
  }
}

namespace
{

// X6's recorded metal: straight sub-edges (one each) of a class on a layer, P1's form.
struct Metal
{
  palace::identv2::EdgeClassification ec;
  std::vector<std::int32_t> layer;
  void Add(const Point3 &a, const Point3 &b, std::int8_t cls, std::int32_t l = 0)
  {
    const auto n = static_cast<std::int64_t>(ec.node.size());
    ec.node.push_back(a);
    ec.node.push_back(b);
    ec.edge.push_back({n, n + 1});
    ec.edge_class.push_back(cls);
    layer.push_back(l);
  }
  // A line parallel to x at (y, z) from x = -10 to 14, of class S.
  void Line(double y, double z = 0.0, std::int8_t cls = palace::identv2::kClassS,
            std::int32_t l = 0)
  {
    Add({-10.0, y, z}, {14.0, y, z}, cls, l);
  }
};

// THE TEST-ONLY SCAN with MetalInBox's signature: the kept segments as ScanOf, and every
// sub-edge on a queried layer whose plan box meets the query's box.
MetalInBoxFunction ScanWith(const std::vector<SplitChain> &chains, const Metal &m)
{
  const MetalInBoxFunction kept = ScanOf(chains);
  return [kept, &m](const MetalInBoxQuery &box)
  {
    MetalInBox out = kept(box);
    for (std::size_t e = 0; e < m.ec.edge.size(); e++)
    {
      const Point3 &a = m.ec.node[m.ec.edge[e][0]], &b = m.ec.node[m.ec.edge[e][1]];
      const bool on =
          std::find(box.layers.begin(), box.layers.end(), m.layer[e]) != box.layers.end();
      if (on && std::max(a[0], b[0]) >= box.x0 && std::min(a[0], b[0]) <= box.x1 &&
          std::max(a[1], b[1]) >= box.y0 && std::min(a[1], b[1]) <= box.y1)
      {
        out.subedge.push_back(static_cast<std::int64_t>(e));
        out.subedge_conductor.push_back(0);
      }
    }
    return out;
  };
}

SplitPiece Span(std::int32_t chain, double t0, double t1)
{
  return {chain, {t0, -1, 0, 0}, {t1, -1, 0, 0}};
}

// A line at distance d from a straight span of length l covers l + 2 sqrt(r^2 - d^2).
double Covered(double l, double d, double r = 3.0)
{
  return l + 2.0 * std::sqrt(r * r - d * d);
}

}  // namespace

TEST_CASE("IdentificationV2 split Content: E_in in the 3D capsule, once per sub-edge (X6)",
          "[identificationv2][Serial]")
{
  using palace::identv2::kClassC, palace::identv2::kClassDiel, palace::identv2::kClassF,
      palace::identv2::kClassInterior, palace::identv2::kClassP, palace::identv2::kClassS,
      palace::identv2::kClassW;
  const SplitParams p = MakeSplitParams(kR, kX);
  const std::vector<SplitChain> ch = {SheetChain({{0, 0, 0}, {2, 0, 0}, {4, 0, 0}}, false)};
  const std::vector<double> layer_z = {0.0, 2.53, 3.5};
  Metal m;
  m.Line(0.3);
  m.Line(-2.1);
  m.Add({-10, 1.0, 0}, {1, 1.0, 0}, kClassS);  // one line in two sub-edges
  m.Add({1, 1.0, 0}, {14, 1.0, 0}, kClassC);
  m.Line(0.5, 0.0, kClassF);
  m.Line(-0.5, 0.0, kClassW);
  m.Line(0.7, 0.0, kClassP);         // P read as S
  m.Line(0.0, 2.53, kClassS, 1);     // the facing sheet within r_E counts
  m.Line(0.0, 3.5, kClassS, 2);      // beyond r_E
  m.Line(0.1, 0.0, kClassInterior);  // never an interior edge
  m.Line(-0.1, 0.0, kClassDiel);     // nor a dielectric one
  const WindowContent c = Content({Span(0, 0, 4)}, ch, m.ec, layer_z, ScanWith(ch, m), p);
  const double want = Covered(4, 0.3) + Covered(4, 2.1) + Covered(4, 1.0) +
                      Covered(4, 0.5) + Covered(4, 0.5) + Covered(4, 0.7) +
                      Covered(4, 2.53);
  CHECK(std::abs(c.e_in - want) <= 1e-12 * want);
  CHECK(c.terms == 8);
  // two spans over one sub-edge: its union counted once
  const WindowContent two =
      Content({Span(0, 0, 2), Span(0, 1, 4)}, ch, m.ec, layer_z, ScanWith(ch, m), p);
  CHECK(std::abs(two.e_in - want) <= 1e-12 * want);
  // CapsuleInterval: a parallel edge inside the cylinder, one that misses, a crossing one
  const auto ci = CapsuleInterval({-10, 1, 0}, {1, 0, 0}, 24.0, {0, 0, 0}, {4, 0, 0}, 3.0);
  CHECK(std::abs(ci[0] - (10 - std::sqrt(8.0))) <= 1e-12);
  CHECK(std::abs(ci[1] - (14 + std::sqrt(8.0))) <= 1e-12);
  const auto miss =
      CapsuleInterval({-10, 3, 0}, {1, 0, 0}, 24.0, {0, 0, 0}, {4, 0, 0}, 3.0);
  CHECK(!(miss[1] > miss[0]));
  const auto x = CapsuleInterval({2, -5, 0}, {0, 1, 0}, 10.0, {0, 0, 0}, {4, 0, 0}, 3.0);
  CHECK(std::abs(x[0] - 2.0) <= 1e-12);
  CHECK(std::abs(x[1] - 8.0) <= 1e-12);
}

TEST_CASE("IdentificationV2 split the zero claim and ONE halving (U7)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const std::vector<SplitChain> ch = {SheetChain({{0, 0, 0}, {2, 0, 0}, {4, 0, 0}}, false)};
  const std::vector<double> layer_z = {0.0};
  // E_cap = 60 R; a line at y covers 4 + 2 c(y) of the span, 2 + 2 c(y) of a half and about
  // 2 c(y) of the zero claim (c = sqrt(9 - y^2)).
  const std::vector<double> base = {0.3, -0.3, 0.9, -0.9, 1.5, -1.5, 2.1, -2.1};
  const auto run = [&](const std::vector<double> &ys)
  {
    Metal m;
    for (const double y : ys)
    {
      m.Line(y);
    }
    const SplitPiece sp = {0, {0.0, 0, 0, 0}, {4.0, 0, 1, 0}};
    return CappedGroups({{7, {sp}}}, ch, m.ec, layer_z, ScanWith(ch, m), p);
  };
  {  // 4 lines (39.4 R): one T3 window at the full cap
    const auto g = run({0.3, -0.3, 0.9, -0.9});
    REQUIRE(g.size() == 1);
    CHECK(g[0].tier == kTierWindow);
    CHECK(!g[0].halved);
    CHECK(g[0].l_cap == p.l_cap);
    CHECK(g[0].region == 7);
    CHECK(g[0].arclength == 4.0);
    CHECK(g[0].diameter == 4.0);
  }
  {  // 8 lines: 74.3 R over; zero claim 42.3 R; halves of 58.3 R: two T3 at 2 R, unmerged
    const auto g = run(base);
    REQUIRE(g.size() == 2);
    for (const CappedGroup &x : g)
    {
      CHECK(x.tier == kTierWindow);
      CHECK(x.halved);
      CHECK(x.l_cap == 0.5 * p.l_cap);
      CHECK(x.e_in < kContentCapR * kR);
      REQUIRE(x.spans.size() == 1);
    }
    // the halving's ends: the span's own ends kept (claim 0), the inner end shared
    CHECK(g[0].spans[0].lo.t == 0.0);
    CHECK(g[0].spans[0].lo.claim == 0);
    CHECK(g[0].spans[0].hi.t == g[1].spans[0].lo.t);
    CHECK(g[0].spans[0].hi.claim == -1);
    CHECK(g[1].spans[0].hi.t == 4.0);
    CHECK(g[1].spans[0].hi.claim == 0);
    CHECK(g[1].spans[0].hi.side == 1);
  }
  {  // 10 lines: zero claim 49.6 R, halves 69.6 R: ONE halving only, both T4
    std::vector<double> ys = base;
    ys.insert(ys.end(), {2.4, -2.4});
    const auto g = run(ys);
    REQUIRE(g.size() == 2);
    for (const CappedGroup &x : g)
    {
      CHECK(x.tier == kTierContent);
      CHECK(x.halved);
      CHECK(!x.zero_claim);
      CHECK(x.arclength == 2.0);
    }
  }
  {  // 16 lines: the zero claim alone is over (81.9 R): T4 at once, not halved
    std::vector<double> ys = base;
    ys.insert(ys.end(), {0.6, -0.6, 1.2, -1.2, 1.8, -1.8, 2.4, -2.4});
    const auto g = run(ys);
    REQUIRE(g.size() == 1);
    CHECK(g[0].tier == kTierContent);
    CHECK(g[0].zero_claim);
    CHECK(!g[0].halved);
    CHECK(g[0].spans[0].lo.t == 0.0);
    CHECK(g[0].spans[0].hi.t == 4.0);
    CHECK(g[0].e_in > kContentCapR * kR);
    CHECK(g[0].e_in < 82.0);
  }
}

TEST_CASE("IdentificationV2 split Split: X1 to X6 on one chain (X2, X3, X6)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const std::vector<SplitChain> ch = {
      SheetChain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false)};
  ClaimSet cl;
  AddClaims(cl, 0, {0, 6, 8, 12, 16, 20}, {1, 0, 1, 0, 1});
  const std::vector<ChainMembers> m = {Members({{6, 8}, {12, 16}}, {1, 0})};
  Metal metal;
  metal.Add({0, 0, 0}, {20, 0, 0}, palace::identv2::kClassS);
  const SplitOutcome out =
      Split(cl, ch, m, ItemSet{}, metal.ec, {0.0}, ScanWith(ch, metal), p);
  REQUIRE(out.stretches.stretches.size() == 2);
  CHECK(out.region == std::vector<std::int64_t>{0, 1});
  REQUIRE(out.t2.size() == 1);
  CHECK(out.t2_region[0] == 0);
  CHECK(out.t2[0].member == 0);
  REQUIRE(out.groups.size() == 1);
  CHECK(out.groups[0].region == 1);
  CHECK(out.groups[0].tier == kTierWindow);
  CHECK(std::abs(out.groups[0].e_in - 10.0) <= 1e-12);  // its own edge from x = 9 to 19
  REQUIRE(out.groups[0].spans.size() == 1);
  CHECK(out.groups[0].spans[0].lo.t == 12.0);
  CHECK(out.groups[0].spans[0].hi.t == 16.0);
}

// THE CUT AND THE OWNER LIST (note 4.6, 4.7, 5.3, 7.1; commit 5): hand-made devices.
namespace
{

// A HAND-MADE DEVICE: chains whose kept segments each lie on a sub-edge of their own (P1's
// EdgeClassification edge, class S unless given, its attribute field `conductor` set apart
// from P3b's map so that a reader of the attribute fails, U9b), P3b's conductor of each
// sub-edge; S2's triangles (EdgeClassification.triangle / node) with their conductor,
// layer and outer class; and THE TEST-ONLY SCAN with MetalInBox's signature (note 18 (l)).
struct Device
{
  std::vector<SplitChain> chains;
  palace::identv2::EdgeClassification ec;
  std::vector<std::int32_t> edge_layer;
  DeviceConductors dc;
  KeptDevice kd;
  std::vector<double> layer_z = {0.0};

  std::int32_t Chain(const std::vector<Point3> &x, bool loop, std::int32_t layer,
                     const std::vector<std::int32_t> &cond, int attribute = 7,
                     std::int8_t cls = palace::identv2::kClassS)
  {
    SplitChain c = MakeChain(x, loop, layer);
    for (std::size_t k = 0; k < cond.size(); k++)
    {
      const auto n = static_cast<std::int64_t>(ec.node.size());
      ec.node.push_back(x[k]);
      ec.node.push_back(x[(k + 1) % x.size()]);
      c.seg_subedge.push_back(static_cast<std::int64_t>(ec.edge.size()));
      ec.edge.push_back({n, n + 1});
      ec.edge_class.push_back(cls);
      ec.metal_attribute.push_back(attribute);
      edge_layer.push_back(layer);
      dc.conductor_of_subedge.push_back(cond[k]);
    }
    chains.push_back(c);
    return static_cast<std::int32_t>(chains.size() - 1);
  }
  std::int64_t Triangle(const std::array<Point3, 3> &t, std::int32_t cond,
                        std::int32_t layer, std::uint8_t outer = kOuterNone)
  {
    const auto n = static_cast<std::int64_t>(ec.node.size());
    ec.node.insert(ec.node.end(), t.begin(), t.end());
    ec.triangle.push_back({n, n + 1, n + 2});
    dc.conductor_of_triangle.push_back(cond);
    kd.layer.push_back(layer);
    kd.outer_class.push_back(outer);
    return static_cast<std::int64_t>(ec.triangle.size() - 1);
  }
  // A flat plan rectangle [x0, x1] x [y0, y1] at height z as two triangles.
  void Rectangle(double x0, double x1, double y0, double y1, double z, std::int32_t cond,
                 std::int32_t layer, std::uint8_t outer = kOuterNone)
  {
    Triangle({Point3{x0, y0, z}, Point3{x1, y0, z}, Point3{x1, y1, z}}, cond, layer, outer);
    Triangle({Point3{x0, y0, z}, Point3{x1, y1, z}, Point3{x0, y1, z}}, cond, layer, outer);
  }
  MetalInBoxFunction Scan() const
  {
    const MetalInBoxFunction kept = ScanOf(chains);
    return [this, kept](const MetalInBoxQuery &q)
    {
      MetalInBox out = kept(q);
      const auto meets = [&q](const std::vector<Point3> &v)
      {
        double x0 = v[0][0], x1 = x0, y0 = v[0][1], y1 = y0;
        for (const Point3 &p : v)
        {
          x0 = std::min(x0, p[0]), x1 = std::max(x1, p[0]);
          y0 = std::min(y0, p[1]), y1 = std::max(y1, p[1]);
        }
        return x1 >= q.x0 && x0 <= q.x1 && y1 >= q.y0 && y0 <= q.y1;
      };
      const auto asked = [&q](std::int32_t l)
      { return std::find(q.layers.begin(), q.layers.end(), l) != q.layers.end(); };
      for (std::size_t e = 0; e < ec.edge.size(); e++)
      {
        if (asked(edge_layer[e]) && meets({ec.node[ec.edge[e][0]], ec.node[ec.edge[e][1]]}))
        {
          out.subedge.push_back(static_cast<std::int64_t>(e));
          out.subedge_conductor.push_back(dc.conductor_of_subedge[e]);
        }
      }
      for (std::size_t t = 0; t < ec.triangle.size(); t++)
      {
        const auto &v = ec.triangle[t];
        const std::vector<Point3> p = {ec.node[v[0]], ec.node[v[1]], ec.node[v[2]]};
        const double zlo = std::min({p[0][2], p[1][2], p[2][2]}),
                     zhi = std::max({p[0][2], p[1][2], p[2][2]});
        if (kd.outer_class[t] == kOuterNone && asked(kd.layer[t]) && meets(p))
        {
          out.triangle.push_back(static_cast<std::int64_t>(t));
          out.conductor.push_back(dc.conductor_of_triangle[t]);
        }
        if (kd.outer_class[t] != kOuterNone && !std::isnan(q.z_lo) && meets(p) &&
            zhi >= q.z_lo && zlo <= q.z_hi)
        {
          out.outer_triangle.push_back(static_cast<std::int64_t>(t));
        }
      }
      return out;
    };
  }
};

// LIST SectionHomes in P3b's code's form (identificationv2sections.cpp: a home = a run of
// adjacent section claims, ONE span from its first claim's t0_k to its last claim's t1_k;
// on a loop + L once where it starts below 0, the whole loop by PyMod).
SectionHomes HomesOf(const ClaimSet &cl, const std::vector<SplitChain> &chains)
{
  SectionHomes h;
  h.span_off = h.claim_off = h.entry_off = h.band_off = h.facing_off = {0};
  for (std::size_t c = 0; c < cl.chain.size(); c++)
  {
    if (!cl.section[c])
    {
      continue;
    }
    if (c == 0 || !cl.section[c - 1] || cl.chain[c - 1] != cl.chain[c] ||
        cl.t1_k[c - 1] != cl.t0_k[c])
    {
      h.span_chain.push_back(cl.chain[c]);
      h.span_xi0.push_back(cl.t0_k[c]);
      h.span_xi1.push_back(cl.t1_k[c]);
      h.span_off.push_back(h.span_off.back() + 1);
      h.claim_off.push_back(h.claim_off.back());
      h.flags.push_back(1);
      h.entry.push_back({1, 2, 0, 0, 0, 0, 0, 0});
      h.entry_off.push_back(static_cast<std::int64_t>(h.entry.size()));
      h.band_off.push_back(0);
      h.varying.push_back(0);
      h.facing.push_back(5);
      h.facing_off.push_back(static_cast<std::int64_t>(h.facing.size()));
    }
    h.span_xi1.back() = cl.t1_k[c];
    h.claim.push_back(static_cast<std::int32_t>(c));
    h.claim_off.back()++;
  }
  for (std::size_t k = 0; k < h.span_chain.size(); k++)
  {
    const SplitChain &ch = chains[h.span_chain[k]];
    const double L = KeptArclength(ch).back();
    if (ch.loop && h.span_xi1[k] - h.span_xi0[k] >= L - 1e-9)
    {
      h.span_xi0[k] = h.span_xi1[k] = std::fmod(std::fmod(h.span_xi0[k], L) + L, L);
    }
    else if (ch.loop && h.span_xi0[k] < 0.0)
    {
      h.span_xi0[k] += L;
    }
  }
  return h;
}

// THE SEAM'S TEST (note 7.1 (d), 13.1 U15): every array of the list has its rows; per kept
// chain the spans, sorted by start, meet end to start BIT FOR BIT (a loop closing on its
// first span, an open chain from 0 to its kept length), a whole loop alone and flagged with
// xi0 = xi1; no zero-length span; every T1 row equals its home bit for bit; the lengths sum
// to |Gamma| within 1e-12 relative. The first failure, empty when none.
std::string CheckSeam(const OwnerList &o, const SectionHomes &h,
                      const std::vector<SplitChain> &chains)
{
  const std::size_t n = o.tier.size();
  for (const std::size_t m :
       {o.owner_id.size(), o.reason.size(), o.flags.size(), o.region.size(), o.e_in.size(),
        o.l_cap.size(), o.diameter.size(), o.arclength.size(), o.varying.size()})
  {
    if (m != n)
    {
      return "a field without n_owners rows";
    }
  }
  for (const std::size_t m : {o.span_off.size(), o.prov_off.size(), o.entry_off.size(),
                              o.band_off.size(), o.facing_off.size()})
  {
    if (m != n + 1)
    {
      return "a CSR without n_owners + 1 offsets";
    }
  }
  struct Span
  {
    double a, b;
    bool whole;
  };
  std::vector<std::vector<Span>> per(chains.size());
  for (std::size_t r = 0; r < n; r++)
  {
    for (auto s = o.span_off[r]; s < o.span_off[r + 1]; s++)
    {
      per[o.span_chain[s]].push_back(
          {o.span_xi0[s], o.span_xi1[s], (o.flags[r] & kOwnerWholeLoop) != 0});
    }
  }
  double total = 0.0, gamma = 0.0;
  for (std::size_t c = 0; c < chains.size(); c++)
  {
    const double L = KeptArclength(chains[c]).back();
    const std::string at = "chain " + std::to_string(c) + ": ";
    gamma += L;
    auto &v = per[c];
    std::sort(v.begin(), v.end(), [](const Span &u, const Span &w) { return u.a < w.a; });
    if (v.empty())
    {
      return at + "not covered";
    }
    if (v.size() == 1 && v[0].whole)
    {
      if (!chains[c].loop || v[0].a != v[0].b)
      {
        return at + "a whole span off a loop or with xi0 != xi1";
      }
      total += L;
      continue;
    }
    for (std::size_t i = 0; i < v.size(); i++)
    {
      double len = v[i].b - v[i].a;
      len = (chains[c].loop && len < 0.0) ? len + L : len;
      if (v[i].whole || !(len > 0.0))
      {
        return at + "a whole span beside others, or a span of no length";
      }
      total += len;
      if (i + 1 < v.size() && v[i].b != v[i + 1].a)
      {
        return at + "a gap or an overlap at " + std::to_string(v[i].b);
      }
    }
    if (chains[c].loop ? v.back().b != v.front().a
                       : (v.front().a != 0.0 || v.back().b != L))
    {
      return at + "the chain's ends are not its first and last span's";
    }
  }
  if (!(std::abs(total - gamma) <= 1e-12 * gamma))
  {
    return "the lengths sum to " + std::to_string(total) + ", |Gamma| " +
           std::to_string(gamma);
  }
  for (std::size_t r = 0; r < n; r++)
  {
    if (o.tier[r] != kTierSectionHome)
    {
      continue;
    }
    // The row's home: the one whose first claim is the row's first provenance.
    std::size_t home = 0;
    while (home + 1 < h.claim_off.size() &&
           h.claim[h.claim_off[home]] != o.prov[o.prov_off[r]])
    {
      home++;
    }
    const std::size_t s = static_cast<std::size_t>(o.span_off[r]);
    if (home + 1 >= h.claim_off.size() || o.span_off[r + 1] - o.span_off[r] != 1 ||
        o.prov_off[r + 1] - o.prov_off[r] != h.claim_off[home + 1] - h.claim_off[home] ||
        o.span_chain[s] != h.span_chain[home] || o.span_xi0[s] != h.span_xi0[home] ||
        o.span_xi1[s] != h.span_xi1[home] || (o.flags[r] & 3) != h.flags[home] ||
        o.reason[r] != -1)
    {
      return "a T1 row differs from its home " + std::to_string(home);
    }
  }
  return "";
}

// Every span end of the list on chain c that lies at a claim boundary (within tau of a
// claim end, read modulo a loop) is one of ClaimSet's or the homes' values there BIT FOR
// BIT, and every other end is conv(t) of one of the given own ends (KeptOfReading, computed
// once here); the count of ends of each kind in out.
std::string CheckEnds(const OwnerList &o, const ClaimSet &cl, const SectionHomes &h,
                      const std::vector<SplitChain> &chains,
                      const std::vector<std::pair<std::int32_t, double>> &own_ends,
                      std::array<std::size_t, 2> &out)
{
  for (std::size_t s = 0; s < o.span_chain.size(); s++)
  {
    const std::int32_t c = o.span_chain[s];
    const SplitChain &ch = chains[c];
    const std::vector<double> xi = KeptArclength(ch);
    const double L = xi.back();
    for (const double v : {o.span_xi0[s], o.span_xi1[s]})
    {
      std::vector<double> bound;
      for (std::size_t k = 0; k < cl.chain.size(); k++)
      {
        if (cl.chain[k] == c)
        {
          bound.push_back(cl.t0_k[k]);
          bound.push_back(cl.t1_k[k]);
        }
      }
      for (std::size_t k = 0; k < h.span_chain.size(); k++)
      {
        if (h.span_chain[k] == c)
        {
          bound.push_back(h.span_xi0[k]);
          bound.push_back(h.span_xi1[k]);
        }
      }
      const double tau = 1e-6 * L;
      bool near = false, exact = false;
      for (const double b : bound)
      {
        for (const double k : {-1.0, 0.0, 1.0})
        {
          near = near || (std::abs(v - (b + k * L)) <= tau && (ch.loop || k == 0.0));
        }
        exact = exact || v == b;
      }
      if (near)
      {
        if (!exact && v != 0.0)
        {
          return "chain " + std::to_string(c) + ": an end at a claim boundary converted (" +
                 std::to_string(v) + ")";
        }
        out[0]++;
        continue;
      }
      bool converted = false;
      for (const auto &[oc, t] : own_ends)
      {
        converted = converted || (oc == c && v == KeptOfReading(ch, xi, t));
      }
      if (!converted)
      {
        return "chain " + std::to_string(c) + ": an end inside a claim not conv(t) once (" +
               std::to_string(v) + ")";
      }
      out[1]++;
    }
  }
  return "";
}

// The own ends of a split (claim -1), each as the owner list reads it: its reading
// arclength before any turn (SplitEnd.base), wrapped into [0, L) on a loop.
std::vector<std::pair<std::int32_t, double>> OwnEnds(const SplitOutcome &out,
                                                     const std::vector<SplitChain> &chains)
{
  std::vector<std::pair<std::int32_t, double>> e;
  for (const CappedGroup &g : out.groups)
  {
    for (const SplitPiece &s : g.spans)
    {
      for (const SplitEnd &x : {s.lo, s.hi})
      {
        if (x.claim < 0)
        {
          const double L = chains[s.chain].q.back();
          double t = std::isnan(x.base) ? x.t : x.base;
          t = chains[s.chain].loop ? (t < 0.0 ? t + L : (t >= L ? t - L : t)) : t;
          e.emplace_back(s.chain, t);
        }
      }
    }
  }
  return e;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 split CutOf: the gather, OWN of 1, 2 and 3, no GROUND (X5, U8, U9, "
    "U14)",
    "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  Device d;
  d.Chain({{0, 0, 0}, {2, 0, 0}, {4, 0, 0}}, false, 0, {0, 0});  // the claim's chain
  d.Chain({{0, 2, 0}, {4, 2, 0}}, false, 0, {1});                // in the cut
  d.Chain({{0, 10, 0}, {4, 10, 0}}, false, 0, {1});              // beyond the margin
  d.Chain({{0, 4.45, 0}, {4, 4.45, 0}}, false, 0, {0});  // in the margin, not the cut
  d.Chain({{0, -2, 0}, {4, -2, 0}}, false, 0, {2});
  const MetalInBoxFunction scan = d.Scan();
  const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
  const auto one = [](std::int32_t c) { return SplitPiece{c, {0.0}, {4.0}}; };
  const CutProblem a = CutOf({one(0)}, cut);
  CHECK(a.lab == std::vector<std::int8_t>{1, 1, 3, 1, 3, 0, 0});
  CHECK(a.cond == std::vector<std::int32_t>{0, 0, 1, 0, 2, 0, 0});
  CHECK(a.own == std::vector<std::int32_t>{0});
  CHECK(!a.refused_own_count);
  CHECK(a.A.size() == 7);
  CHECK(a.B[2] == Point2{4.0, 2.0});
  REQUIRE(a.S.size() == 1);
  CHECK(a.S[0] == std::vector<Point2>{{0, 0}, {2, 0}, {4, 0}});
  CHECK(std::isnan(a.zf));
  CHECK(a.w1 == kW1None);
  CHECK(!a.jgap);
  CHECK(!a.leaves_device);
  // OWN of two conductors: the other chain's piece is OWN; of three: refused (OWN-COUNT).
  const CutProblem b = CutOf({one(0), one(1)}, cut);
  CHECK(b.own == std::vector<std::int32_t>{0, 1});
  CHECK(b.lab[2] == kLabOwn);
  CHECK(!b.refused_own_count);
  const CutProblem c = CutOf({one(0), one(1), one(4)}, cut);
  CHECK(c.own == std::vector<std::int32_t>{0, 1, 2});
  CHECK(c.refused_own_count);
  // U14: no lab of kind 2 (GROUND) is ever written.
  for (const CutProblem *x : {&a, &b, &c})
  {
    for (const std::int8_t l : x->lab)
    {
      CHECK((l & 3) != 2);
    }
  }
  // U9: the conductor ids permuted (0 -> 2, 1 -> 0, 2 -> 1): lab, facts and pieces
  // unchanged, cond permuted.
  Device e = d;
  for (std::int32_t &k : e.dc.conductor_of_subedge)
  {
    k = (k + 2) % 3;
  }
  const MetalInBoxFunction scan_e = e.Scan();
  const CutContext cut_e{e.chains, e.ec, e.dc, e.kd, e.layer_z, scan_e, p};
  const CutProblem ae = CutOf({one(0)}, cut_e);
  CHECK(ae.lab == a.lab);
  CHECK(ae.A == a.A);
  CHECK(ae.B == a.B);
  CHECK(ae.cond == std::vector<std::int32_t>{2, 2, 0, 2, 1, 2, 2});
  CHECK(ae.own == std::vector<std::int32_t>{2});
  CHECK(ae.jgap == a.jgap);
  CHECK(ae.w1 == a.w1);
}

TEST_CASE("IdentificationV2 split CutOf: JGAP by the metal, conductor -1 (U9b, U17)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  // (y of the second chain, its conductor, its attribute, JGAP): ONE ATTRIBUTE ON TWO METAL
  // PIECES finds the gap; ONE PIECE UNDER TWO ATTRIBUTES has none; 0.3 R is no gap; a
  // sub-edge of conductor -1 is no JGAP side.
  for (const auto &[y, cond, attr, jgap] :
       std::vector<std::tuple<double, std::int32_t, int, bool>>{
           {0.2, 1, 7, true}, {0.2, 0, 8, false}, {0.3, 1, 7, false}, {0.2, -1, 7, false}})
  {
    Device d;
    d.Chain({{0, 0, 0}, {4, 0, 0}}, false, 0, {0}, 7);
    d.Chain({{0, y, 0}, {4, y, 0}}, false, 0, {cond}, attr);
    const MetalInBoxFunction scan = d.Scan();
    const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
    const CutProblem a = CutOf({SplitPiece{0, {0.0}, {4.0}}}, cut);
    INFO("y " << y << ", conductor " << cond << ", attribute " << attr);
    CHECK(a.jgap == jgap);
    CHECK(a.own == std::vector<std::int32_t>{0});
    const CutProblem b =
        CutOf({SplitPiece{0, {0.0}, {4.0}}, SplitPiece{1, {0.0}, {4.0}}}, cut);
    CHECK(b.own ==
          (cond == 1 ? std::vector<std::int32_t>{0, 1} : std::vector<std::int32_t>{0}));
    CHECK(b.cond[1] == cond);
    CHECK(b.lab[1] == (cond >= 0 ? kLabOwn : kLabOther));
  }
}

TEST_CASE("IdentificationV2 split CutOf: the facing layer and W1 by edge and by area (U10, "
          "U17)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const SplitPiece s{0, {0.0}, {4.0}};
  // A facing sheet 2 R above the claim's (layer 1); a layer 10 R away is never facing.
  const auto device = []
  {
    Device d;
    d.layer_z = {0.0, 2.0, 10.0};
    d.Chain({{0, 0, 0}, {4, 0, 0}}, false, 0, {0});
    return d;
  };
  const auto w1_of = [&](const Device &d)
  {
    const MetalInBoxFunction scan = d.Scan();
    const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
    return CutOf({s}, cut);
  };
  {
    Device d = device();
    d.Rectangle(1, 3, -1, 1, 2.0, 1, 1);  // another conductor's patch, no edge in the cut
    const CutProblem a = w1_of(d);
    CHECK(a.zf == 2.0);
    CHECK(a.dz_R == 2.0);
    CHECK(a.w1 == kW1ByArea);
    CHECK(a.A.size() == 2);  // the own piece and the SERVED one: no facing edge
  }
  for (const auto &[x0, cond, w1] :
       std::vector<std::tuple<double, std::int32_t, std::uint8_t>>{
           {1.0, 0, kW1None},    // the own conductor's patch
           {8.0, 1, kW1ByArea},  // 4 R from S's end: in the cut
           {8.5, 1, kW1None},    // 4.5 R: beyond MODEL_CUT_R R
           {1.0, -1, kW1None}})  // conductor -1: never W1 (U17)
  {
    Device d = device();
    d.Rectangle(x0, x0 + 2, -1, 1, 2.0, cond, 1);
    INFO("patch at x " << x0 << ", conductor " << cond);
    CHECK(w1_of(d).w1 == w1);
  }
  {
    // THE LARGEST CONDUCTOR (the review's plant fx3, 'W1 without the ground', fails here):
    // a wide plane of conductor 2 under a small own patch is W1.
    Device d = device();
    d.Rectangle(-50, 50, -50, 50, 2.0, 2, 1);
    d.Rectangle(1, 3, -1, 1, 2.0, 0, 1);
    CHECK(w1_of(d).w1 == kW1ByArea);
  }
  for (const auto &[cond, w1] : std::vector<std::pair<std::int32_t, std::uint8_t>>{
           {1, kW1ByEdge}, {0, kW1None}, {-1, kW1None}})
  {
    Device d = device();
    d.Chain({{0, 1, 2}, {4, 1, 2}}, false, 1, {cond});  // a facing edge in the cut
    const CutProblem a = w1_of(d);
    INFO("facing edge of conductor " << cond);
    CHECK(a.w1 == w1);
    REQUIRE(a.lab.size() == 3);
    CHECK(a.lab[1] == kLabFacingSheet + (cond == 0 ? kLabOwn : kLabOther));
  }
  {
    // The nearest other layer within MODEL_CUT_R R; a tie by the lower z.
    Device d = device();
    d.layer_z = {0.0, 2.0, -2.0};
    CHECK(w1_of(d).zf == -2.0);
    d.layer_z = {0.0, 4.5};
    CHECK(std::isnan(w1_of(d).zf));
  }
}

TEST_CASE("IdentificationV2 split CutOf: the gather's band, W1 by the facing layer, the "
          "facing sheet gathered in plan (4.6, 5.3)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  const SplitPiece s{0, {0.0}, {4.0}};
  const auto cut_of = [&](const Device &d)
  {
    const MetalInBoxFunction scan = d.Scan();
    const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
    return CutOf({s}, cut);
  };
  // JGAP only IN THE CUT (within MODEL_CUT_R R of S): two own-sheet chains of different
  // conductors 0.2 R apart end to end, gathered in the band 4.45 R from S: no JGAP; at 4 R:
  // JGAP.
  for (const auto &[y, jgap] :
       std::vector<std::pair<double, bool>>{{4.45, false}, {4.0, true}})
  {
    Device d;
    d.Chain({{0, 0, 0}, {4, 0, 0}}, false, 0, {0});
    d.Chain({{0, y, 0}, {2, y, 0}}, false, 0, {1});
    d.Chain({{2.2, y, 0}, {4, y, 0}}, false, 0, {2});
    const CutProblem a = cut_of(d);
    INFO("the pair at y " << y);
    CHECK(a.lab.size() == 4);  // the own piece, the pair, the SERVED one
    CHECK(a.jgap == jgap);
  }
  // W1 BY EDGE only in the cut: a facing chain of another conductor gathered in the band
  // (4.45 R in plan from S), its metal on the far side from S: W1 none; at 4 R: by edge.
  for (const auto &[y, w1] :
       std::vector<std::pair<double, std::uint8_t>>{{4.45, kW1None}, {4.0, kW1ByEdge}})
  {
    Device d;
    d.layer_z = {0.0, 2.0};
    d.Chain({{0, 0, 0}, {4, 0, 0}}, false, 0, {0});
    d.Chain({{0, y, 2}, {4, y, 2}}, false, 1, {1});
    d.Rectangle(0, 4, y, y + 2, 2.0, 1, 1);
    const CutProblem a = cut_of(d);
    INFO("the facing edge at y " << y);
    CHECK(a.lab.size() == 3);  // gathered in plan (4.88 R from S in 3D at 4.45 R)
    CHECK(a.lab[1] == kLabFacingSheet + kLabOther);
    CHECK(a.w1 == w1);
  }
  {
    // W1 BY AREA reads the facing layer only: an own-layer chain of another conductor in
    // the cut with its metal, and facing metal of the own conductor only: W1 none.
    Device d;
    d.layer_z = {0.0, 2.0};
    d.Chain({{0, 0, 0}, {4, 0, 0}}, false, 0, {0});
    d.Chain({{0, 2, 0}, {4, 2, 0}}, false, 0, {1});
    d.Rectangle(0, 4, 2, 3, 0.0, 1, 0);
    d.Rectangle(0, 4, -1, 1, 2.0, 0, 1);
    const CutProblem a = cut_of(d);
    CHECK(a.zf == 2.0);
    CHECK(a.w1 == kW1None);
  }
  {
    // THE GATHER IS IN PLAN: a facing piece 4.3 R in plan from S and 2 R above it (4.74 R
    // in 3D) is gathered and in the cut: W1 by edge.
    Device d;
    d.layer_z = {0.0, 2.0};
    d.Chain({{0, 0, 0}, {4, 0, 0}}, false, 0, {0});
    d.Chain({{0, 4.3, 2}, {4, 4.3, 2}}, false, 1, {1});
    const CutProblem a = cut_of(d);
    REQUIRE(a.lab.size() == 3);
    CHECK(a.lab[1] == kLabFacingSheet + kLabOther);
    CHECK(a.B[1] == Point2{4.0, 4.3});
    CHECK(a.cond[1] == 1);
    CHECK(a.w1 == kW1ByEdge);
  }
}

TEST_CASE("IdentificationV2 split CutOf: LEAVES-DEVICE with the outer class (U13, U16)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  Device d;
  d.Chain({{0, 0, 0}, {4, 0, 0}}, false, 0, {0});
  const auto run = [&]
  {
    const MetalInBoxFunction scan = d.Scan();
    const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
    return CutOf({SplitPiece{0, {0.0}, {4.0}}}, cut);
  };
  CHECK(!run().leaves_device);
  // An OPEN face 4.48 R below S: in the query's 3D box, beyond MODEL_CUT_R R in 3D.
  d.Rectangle(-2, 6, -2, 2, -4.48, -1, -1, kOuterOpen);
  CHECK(!run().leaves_device);
  // A wall of class OTHER 2 R beyond S's end, and an exterior CONDUCTOR face 4 R from it.
  const auto t = d.Triangle({Point3{6, -2, -2}, Point3{6, 2, -2}, Point3{6, 2, 2}}, -1, -1,
                            kOuterOther);
  const auto u = d.Triangle({Point3{8, -2, 0}, Point3{8, 2, 0}, Point3{8, 2, 1}}, 0, -1,
                            kOuterConductor);
  d.Triangle({Point3{9, -2, 0}, Point3{9, 2, 0}, Point3{9, 2, 1}}, 0, -1, kOuterConductor);
  const CutProblem a = run();
  CHECK(a.leaves_device);
  CHECK(a.truncation_triangle == std::vector<std::int64_t>{t, u});
  CHECK(a.truncation_class == std::vector<std::uint8_t>{kOuterOther, kOuterConductor});
}

TEST_CASE("IdentificationV2 split CutOf: a chain walked metal-right cuts as the same "
          "geometry walked metal-left (P5-R38)",
          "[identificationv2][Serial]")
{
  // MINORS-OWED 139 (rulings P5-R37, R38; the lane's METAL-SIDE note 4): the served open
  // chain and the facing loop walked metal-left (flag true) and metal-right (their kept
  // nodes backward, the loop from the same start, flag false, spans s -> L - s), a
  // metal-left chain beside them: every field CutOf forms is BYTE-EQUAL (dyadic
  // coordinates, so both walks' interpolated span ends are exact), S of two spans included;
  // the metal- right walk counts its rows stored end to start; the flag, not the walk,
  // decides.
  const SplitParams p = MakeSplitParams(kR, kX);
  const std::vector<Point3> a = {{0, 0, 0}, {4, 0, 0}, {4, 4, 0}};
  const std::vector<Point3> c = {{0, -2, 1}, {8, -2, 1}, {8, 6, 1}, {0, 6, 1}};
  const auto device = [&](bool right, bool flag)
  {
    Device d;
    d.layer_z = {0.0, 1.0};
    d.Chain(right ? std::vector<Point3>(a.rbegin(), a.rend()) : a, false, 0,
            right ? std::vector<std::int32_t>{1, 0} : std::vector<std::int32_t>{0, 1});
    d.Chain({{6, -1, 0}, {6, 3, 0}, {7, 3, 0}}, false, 0, {2, 2});
    d.Chain(right ? std::vector<Point3>{c[0], c[3], c[2], c[1]} : c, true, 1,
            right ? std::vector<std::int32_t>{3, 0, 3, 3}
                  : std::vector<std::int32_t>{3, 3, 0, 3});
    d.chains[0].side = d.chains[2].side =
        flag ? PlanSide::kMetalLeft : PlanSide::kMetalRight;
    return d;
  };
  const auto bytes = [](const CutProblem &q)
  {
    std::string out;
    const auto put = [&out](const void *v, std::size_t n)
    { out.append(static_cast<const char *>(v), n); };
    const auto vec = [&put](const auto &v)
    {
      const std::size_t n = v.size();
      put(&n, sizeof n);
      put(v.data(), n * sizeof(typename std::decay_t<decltype(v)>::value_type));
    };
    const std::size_t ns = q.S.size();
    put(&ns, sizeof ns);
    for (const auto &s : q.S)
    {
      vec(s);
    }
    vec(q.A), vec(q.B), vec(q.lab), vec(q.cond), vec(q.own);
    vec(q.truncation_triangle), vec(q.truncation_class);
    for (const double x : {q.z0, q.zf, q.dz_R})
    {
      put(&x, sizeof x);
    }
    const std::array<std::uint8_t, 4> f = {q.w1, q.jgap, q.refused_own_count,
                                           q.leaves_device};
    put(f.data(), f.size());
    return out;
  };
  const Device left = device(false, true), right = device(true, false);
  const Device ignored = device(true, true);  // walked metal-right, the flag not read
  const MetalInBoxFunction scan_l = left.Scan(), scan_r = right.Scan(),
                           scan_i = ignored.Scan();
  const CutContext cl{left.chains, left.ec, left.dc, left.kd, left.layer_z, scan_l, p};
  const CutContext cr{right.chains, right.ec, right.dc, right.kd, right.layer_z, scan_r, p};
  const CutContext ci{ignored.chains,  ignored.ec, ignored.dc, ignored.kd,
                      ignored.layer_z, scan_i,     p};
  using Cut = std::vector<SplitPiece>;
  const std::vector<std::tuple<Cut, Cut, std::int64_t>> cuts = {
      {{{0, {1.0}, {6.0}}}, {{0, {2.0}, {7.0}}}, 8},
      {{{0, {0.5}, {1.5}}, {0, {3.0}, {6.0}}}, {{0, {2.0}, {5.0}}, {0, {6.5}, {7.5}}}, 9},
      {{{2, {28.0}, {34.0}}}, {{2, {-2.0}, {4.0}}}, 7}};
  for (const auto &[l, r, rows] : cuts)
  {
    const CutProblem pl = CutOf(l, cl), pr = CutOf(r, cr), pi = CutOf(r, ci);
    INFO("the cut on chain " << l.front().chain << " of " << l.size() << " span(s)");
    CHECK(pl.A.size() >= 7);
    CHECK(bytes(pr) == bytes(pl));
    CHECK(pl.metal_side_reversed == 0);
    CHECK(pr.metal_side_reversed == rows);
    CHECK(bytes(pi) != bytes(pl));
    CHECK(pi.metal_side_reversed == 0);
  }
}

TEST_CASE("IdentificationV2 split the corner cut: S with the class arms, E_in information "
          "(4.7, U11)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  // U11 NO PORT ANYWHERE: the claim's metal given as class S and as class P (a port face's
  // edge): the same problem and the same E_in.
  std::vector<CutProblem> got;
  for (const std::int8_t cls : {palace::identv2::kClassS, palace::identv2::kClassP})
  {
    Device d;
    d.Chain({{0, 0, 0}, {5, 0, 0}, {10, 0, 0}}, false, 0, {0, 0}, 7, cls);
    d.Chain({{0, 1, 0}, {10, 1, 0}}, false, 0, {1}, 7, cls);
    d.Chain({{20, 0, 0}, {24, 0, 0}, {24, 4, 0}, {20, 4, 0}}, true, 0, {2, 2, 2, 2}, 7,
            cls);
    const MetalInBoxFunction scan = d.Scan();
    const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
    const std::vector<CornerMember> corners = {{0, 3, 2.0, 4.0, 3.0, 2.0, "V90", false},
                                               {2, 0, 1.0, 2.0, 1.0, 1.0, "", true}};
    const SplitOutcome none;
    SplitOwners no_owners;
    const std::vector<CutProblem> pb =
        CutProblems(no_owners, none, corners, ClaimSet{}, cut);
    REQUIRE(pb.size() == 2);
    got.push_back(pb[0]);
    const CutProblem &a = pb[0];
    CHECK(a.family == kFamilyCorner);
    CHECK(a.member == 3);
    CHECK(a.owner == -1);
    CHECK(a.cls == "V90");
    CHECK((a.ga == 2.0 && a.gb == 4.0 && a.arm_l == 3.0 && a.arm_r == 2.0));
    // S = [ga - arm_l, gb + arm_r] clipped to the open chain: [0, 6].
    CHECK(a.S == std::vector<std::vector<Point2>>{{{0, 0}, {5, 0}, {6, 0}}});
    CHECK(a.own == std::vector<std::int32_t>{0});
    CHECK(a.jgap == false);
    // E_in in the capsule of r_E = 3 R about S: the own edge over x in [0, 9] and the other
    // chain's over x in [0, 6 + sqrt 8].
    CHECK(std::abs(a.e_in - (9.0 + 6.0 + std::sqrt(8.0))) <= 1e-12 * a.e_in);
    // A loop model's S is its whole loop (C11).
    CHECK(pb[1].S[0].front() == pb[1].S[0].back());
    CHECK(pb[1].S[0].size() == 5);
  }
  CHECK(got[0].A == got[1].A);
  CHECK(got[0].lab == got[1].lab);
  CHECK(got[0].cond == got[1].cond);
  CHECK(got[0].e_in == got[1].e_in);
}

TEST_CASE("IdentificationV2 split the corner cut's owner: its own member's T2 row (4.7, "
          "7.1)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  Device d;
  d.Chain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false, 0, {0, 0});
  d.Chain({{0, 8, 0}, {20, 8, 0}}, false, 0, {1});
  const MetalInBoxFunction scan = d.Scan();
  const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
  // Three T2 rows: member 4 on chain 1 (row 0), members 3 and 5 on chain 0 (rows 1, 2),
  // handed in SplitOutcome.t2's order 3, 5, 4; a corner member 9 without a T2 row.
  SplitOutcome split;
  split.t2 = {RegionTemplate{3}, RegionTemplate{5}, RegionTemplate{4}};
  SplitOwners owners;
  owners.t2_row = {1, 2, 0};
  owners.list.span_off = {0, 1, 2, 3};
  owners.list.span_chain = {1, 0, 0};
  owners.list.flags = {0, 0, 0};
  const std::vector<CornerMember> corners = {{0, 3, 2.0, 4.0, 1.0, 1.0, "V90", false},
                                             {0, 5, 12.0, 14.0, 1.0, 1.0, "V90", false},
                                             {1, 9, 2.0, 4.0, 1.0, 1.0, "", false}};
  const std::vector<CutProblem> pb = CutProblems(owners, split, corners, ClaimSet{}, cut);
  REQUIRE(pb.size() == 3);
  CHECK(pb[0].member == 3);
  CHECK(pb[0].owner == 1);
  CHECK(pb[1].member == 5);
  CHECK(pb[1].owner == 2);
  CHECK(pb[2].member == 9);
  CHECK(pb[2].owner == -1);
}

TEST_CASE("IdentificationV2 split the seam's conversion conv(t) (7.1 (c))",
          "[identificationv2][Serial]")
{
  // A reading arclength unlike the kept one: conv is exact at kept nodes and linear
  // between.
  SplitChain c = MakeChain({{0, 0, 0}, {3, 0, 0}, {3, 4, 0}}, false);
  const std::vector<double> xi = KeptArclength(c);
  CHECK(xi == std::vector<double>{0.0, 3.0, 7.0});
  c.q = {0.0, 2.0, 10.0};
  CHECK(KeptOfReading(c, xi, 2.0) == 3.0);
  CHECK(KeptOfReading(c, xi, 10.0) == 7.0);
  CHECK(KeptOfReading(c, xi, 6.0) == 5.0);
  CHECK(KeptOfReading(c, xi, 1.0) == 1.5);
  // A loop: its t wrapped into [0, L) by one addition or subtraction.
  SplitChain l = MakeChain({{0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {0, 4, 0}}, true);
  const std::vector<double> xl = KeptArclength(l);
  CHECK(xl.back() == 16.0);
  CHECK(KeptOfReading(l, xl, -2.0) == 14.0);
  CHECK(KeptOfReading(l, xl, 18.0) == 2.0);
  CHECK(KeptOfReading(l, xl, 0.0) == 0.0);
  // A t outside the chain throws (the review's MINOR-7): an open chain's [0, L], a loop's
  // [-L, 2L); their ends are inside.
  CHECK(KeptOfReading(c, xi, 0.0) == 0.0);
  CHECK_THROWS_WITH(KeptOfReading(c, xi, -0.5), "KeptOfReading: t outside the chain");
  CHECK_THROWS_AS(KeptOfReading(c, xi, 10.5), std::invalid_argument);
  CHECK(KeptOfReading(l, xl, -16.0) == 0.0);
  CHECK(KeptOfReading(l, xl, 31.0) == 15.0);
  CHECK_THROWS_AS(KeptOfReading(l, xl, -16.5), std::invalid_argument);
  CHECK_THROWS_AS(KeptOfReading(l, xl, 32.0), std::invalid_argument);
}

TEST_CASE("IdentificationV2 split THE OWNER LIST on an open chain: homes copied, own ends "
          "converted once (7.1, U15)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  Device d;
  d.Chain({{0, 0, 0}, {7, 0, 0}, {13, 0, 0}, {20, 0, 0}}, false, 0, {0, 0, 0});
  // P2's reading arclength unlike the kept one; the claims' t_r from their t_k by the map.
  SplitChain &c = d.chains[0];
  c.q = {0.0, 7.5, 13.25, 21.0};
  const std::vector<double> xi = KeptArclength(c);
  const auto reading = [&](double v)
  {
    std::size_t k = 0;
    while (k + 2 < xi.size() && xi[k + 1] <= v)
    {
      k++;
    }
    return c.q[k] + (v - xi[k]) * (c.q[k + 1] - c.q[k]) / (xi[k + 1] - xi[k]);
  };
  ClaimSet cl;
  AddClaims(cl, 0, {0, 3, 12, 15, 20}, {1, 0, 1, 0});
  for (std::size_t k = 0; k < cl.chain.size(); k++)
  {
    cl.t0_r[k] = reading(cl.t0_k[k]);
    cl.t1_r[k] = reading(cl.t1_k[k]);
  }
  const MetalInBoxFunction scan = d.Scan();
  const SplitOutcome out =
      Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
  const SectionHomes homes = HomesOf(cl, d.chains);
  const SplitOwners own = MakeOwnerList(out, cl, homes, d.chains, p.tau_id);
  const OwnerList &o = own.list;
  CHECK(CheckSeam(o, homes, d.chains) == "");
  std::array<std::size_t, 2> ends{0, 0};
  CHECK(CheckEnds(o, cl, homes, d.chains, OwnEnds(out, d.chains), ends) == "");
  CHECK(ends[0] > 0);
  CHECK(ends[1] > 0);  // X3's cuts inside the claim [3, 12]
  // The rows in (layer, chain, xi0) order: T1 [0, 3], the windows, T1 [12, 15], ...
  REQUIRE(o.tier.size() >= 5);
  CHECK(o.tier.front() == kTierSectionHome);
  CHECK(o.span_xi0[0] == 0.0);
  for (std::size_t r = 0; r < o.tier.size(); r++)
  {
    INFO("row " << r);
    CHECK(o.owner_id[r] == static_cast<std::int64_t>(r));
    const bool home = o.tier[r] == kTierSectionHome;
    CHECK((home ? (o.entry_off[r + 1] - o.entry_off[r] == 1 && o.flags[r] == 1)
                : (o.entry_off[r + 1] == o.entry_off[r] && o.flags[r] == 0)));
    CHECK(o.facing_off[r + 1] - o.facing_off[r] == (home ? 1 : 0));
    CHECK(o.reason[r] == (home ? -1 : kReasonBent));
    CHECK((home ? o.region[r] == -1 && o.e_in[r] == -1.0 && o.l_cap[r] == -1.0
                : o.region[r] >= 0 && o.e_in[r] > 0.0 && o.l_cap[r] > 0.0));
    CHECK(o.prov_off[r + 1] - o.prov_off[r] >= 1);
    if (r > 0)
    {
      CHECK(o.span_xi0[o.span_off[r]] > o.span_xi0[o.span_off[r - 1]]);
    }
  }
  for (std::size_t g = 0; g < out.groups.size(); g++)
  {
    CHECK(o.prov[o.prov_off[own.group_row[g]]] ==
          (out.groups[g].spans[0].lo.t < cl.t1_r[1] ? 1 : 3));
  }
}

namespace
{

// A square loop of side 4 from its node r (kept = reading arclength, L = 16) with claims of
// the cyclic kinds ('T' TRUNC_COND, 'S' section, 'N' non-section) over the bounds b of the
// walk from node 0, read from node r's start: the claim over the start gets t0 < 0.
std::pair<Device, ClaimSet> RotatedLoop(int r, const std::string &kinds,
                                        const std::vector<double> &b)
{
  std::vector<Point3> x = {{0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {0, 4, 0}};
  std::rotate(x.begin(), x.begin() + r, x.end());
  Device d;
  d.Chain(x, true, 0, {0, 0, 0, 0});
  d.chains[0].a10 = 0.0;
  const double s = 4.0 * r, L = 16.0;
  std::vector<std::array<double, 3>> rows;  // t0, t1, kind index
  for (std::size_t i = 0; i < kinds.size(); i++)
  {
    const double len = b[i + 1] - b[i];
    double t0 = b[i] - s;
    t0 = t0 < 0.0 ? t0 + L : t0;
    t0 = (t0 + len > L) ? t0 - L : t0;
    rows.push_back({t0, t0 + len, static_cast<double>(i)});
  }
  std::sort(rows.begin(), rows.end());
  ClaimSet cl;
  for (const auto &w : rows)
  {
    const char k = kinds[static_cast<std::size_t>(w[2])];
    AddClaims(cl, 0, {w[0], w[1]}, {k == 'S' ? 1 : 0}, {k == 'T' ? 1 : 0});
  }
  return {d, cl};
}

}  // namespace

TEST_CASE(
    "IdentificationV2 split THE OWNER LIST on a loop: T5 RAW owners across the start, "
    "for every start of the walk (U16, U15)",
    "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  for (int r = 0; r < 4; r++)
  {
    INFO("walk from node " << r);
    // TRUNC_COND runs at both ends of the walk from node 0 join across its start into ONE
    // tier-5 owner (P5-R23 (4)); two section claims make one home.
    {
      const auto [d, cl] = RotatedLoop(r, "TSSNT", {0, 2, 6, 10, 14, 16});
      const MetalInBoxFunction scan = d.Scan();
      const SplitOutcome out =
          Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
      const SectionHomes homes = HomesOf(cl, d.chains);
      const OwnerList o = MakeOwnerList(out, cl, homes, d.chains, p.tau_id).list;
      CHECK(CheckSeam(o, homes, d.chains) == "");
      std::array<std::size_t, 2> ends{0, 0};
      CHECK(CheckEnds(o, cl, homes, d.chains, OwnEnds(out, d.chains), ends) == "");
      REQUIRE(std::count(o.tier.begin(), o.tier.end(), kTierRawTruncCond) == 1);
      const std::size_t t5 = static_cast<std::size_t>(
          std::find(o.tier.begin(), o.tier.end(), kTierRawTruncCond) - o.tier.begin());
      REQUIRE(o.span_off[t5 + 1] - o.span_off[t5] == 1);
      const double a = o.span_xi0[o.span_off[t5]], b = o.span_xi1[o.span_off[t5]];
      CHECK((b > a ? b - a : b - a + 16.0) == 4.0);
      CHECK((r == 0 ? a > b : a < b));  // it wraps where the walk starts inside it
      CHECK(o.flags[t5] == 0);
      CHECK(o.reason[t5] == kReasonCut);
      CHECK(o.prov_off[t5 + 1] - o.prov_off[t5] == 2);
      // P3b's homes do not join across a loop's start (its code, as base 13's T1): from
      // node 2 the two section claims lie on both sides of the start.
      CHECK(std::count(o.tier.begin(), o.tier.end(), kTierSectionHome) == (r == 2 ? 2 : 1));
    }
    // A loop all of whose claims are flagged is ONE tier-5 owner: WHOLE_LOOP, xi0 = xi1 =
    // 0.
    {
      const auto [d, cl] = RotatedLoop(r, "TTT", {1, 5, 11, 17});
      const MetalInBoxFunction scan = d.Scan();
      const SplitOutcome out =
          Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
      const OwnerList o =
          MakeOwnerList(out, cl, HomesOf(cl, d.chains), d.chains, p.tau_id).list;
      CHECK(CheckSeam(o, SectionHomes{}, d.chains) == "");
      REQUIRE(o.tier == std::vector<std::uint8_t>{kTierRawTruncCond});
      CHECK(o.flags[0] == kOwnerWholeLoop);
      CHECK((o.span_xi0[0] == 0.0 && o.span_xi1[0] == 0.0));
      CHECK(o.prov == std::vector<std::int32_t>{0, 1, 2});
    }
    // A section home round the whole loop is copied with WHOLE_LOOP (bit 2 on every tier).
    {
      const auto [d, cl] = RotatedLoop(r, "SS", {0, 8, 16});
      const SectionHomes homes = HomesOf(cl, d.chains);
      const MetalInBoxFunction scan = d.Scan();
      const SplitOutcome out =
          Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
      const OwnerList o = MakeOwnerList(out, cl, homes, d.chains, p.tau_id).list;
      REQUIRE(o.tier == std::vector<std::uint8_t>{kTierSectionHome});
      CHECK(o.flags[0] == (1 | kOwnerWholeLoop));
      CHECK(o.span_xi0[0] == homes.span_xi0[0]);
    }
  }
}

TEST_CASE("IdentificationV2 split THE OWNER LIST on an anchor-free loop: ends in [L, 2L), "
          "for every start of the walk (7.1 (c), U15)",
          "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  std::size_t after_start = 0;
  for (int r = 0; r < 4; r++)
  {
    INFO("walk from node " << r);
    // ONE non-section claim round the whole loop: X3 cuts it from P2's A10 start, 6.5 R
    // after node 0 (a10 > 0 from every start); from node 0 its inner end 18.5 lies in
    // [L, 2L), from node 3 one lies below 0: each converted once, wrapped by one
    // subtraction or addition.
    auto [d, cl] = RotatedLoop(r, "N", {0, 16});
    d.chains[0].a10 = std::fmod(6.5 - 4.0 * r + 16.0, 16.0);
    const MetalInBoxFunction scan = d.Scan();
    const SplitOutcome out =
        Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
    const OwnerList o = MakeOwnerList(out, cl, SectionHomes{}, d.chains, p.tau_id).list;
    CHECK(CheckSeam(o, SectionHomes{}, d.chains) == "");
    const auto own = OwnEnds(out, d.chains);
    for (const CappedGroup &g : out.groups)
    {
      for (const SplitPiece &s : g.spans)
      {
        for (const SplitEnd &x : {s.lo, s.hi})
        {
          after_start += x.claim < 0 && std::isnan(x.base) && x.t >= 16.0;
        }
      }
    }
    std::array<std::size_t, 2> ends{0, 0};
    CHECK(CheckEnds(o, cl, SectionHomes{}, d.chains, own, ends) == "");
    CHECK(ends[1] > 0);
    for (const double x : o.span_xi0)
    {
      CHECK((x >= 0.0 && x < 16.0));
    }
  }
  CHECK(after_start > 0);  // P5's own ends in [L, 2L), not moved by a turn, were converted
}

TEST_CASE(
    "IdentificationV2 split a window across a loop's start: C10's reason and prov from "
    "both sides (3.4, 7.1, W46)",
    "[identificationv2][Serial]")
{
  const SplitParams p = MakeSplitParams(kR, kX);
  // Claims meeting at the walk's start: [0, 2.5) of reason METAL_3D after it, [15, 16) of
  // reason CURVED before it, BENT between. The short piece [15, 16] joins [0, 2.5] across
  // the start (X4 (a)): the window's span runs from 15 to 18.5, in [L, 2L), and C10 reads
  // the claim [0, 2.5) by the loop's shift.
  auto [d, cl] = RotatedLoop(0, "NNNNN", {0, 2.5, 6.5, 11, 15, 16});
  cl.reasons = {1 << kReasonMetal3D, 1 << kReasonBent, 1 << kReasonBent, 1 << kReasonBent,
                1 << kReasonCurved};
  const MetalInBoxFunction scan = d.Scan();
  const SplitOutcome out =
      Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
  SplitOwners owners = MakeOwnerList(out, cl, SectionHomes{}, d.chains, p.tau_id);
  const OwnerList &o = owners.list;
  CHECK(CheckSeam(o, SectionHomes{}, d.chains) == "");
  std::vector<std::int64_t> across;  // the windows whose one span wraps
  for (std::size_t r = 0; r < o.tier.size(); r++)
  {
    const auto s = o.span_off[r];
    if (o.tier[r] == kTierWindow && o.span_off[r + 1] - s == 1 &&
        o.span_xi0[s] > o.span_xi1[s])
    {
      across.push_back(static_cast<std::int64_t>(r));
    }
  }
  REQUIRE(across.size() == 1);
  const std::int64_t w = across[0];
  CHECK(o.span_xi0[o.span_off[w]] == 15.0);
  CHECK(o.span_xi1[o.span_off[w]] == 2.5);
  CHECK(o.reason[w] == kReasonMetal3D);
  CHECK(std::vector<std::int32_t>(o.prov.begin() + o.prov_off[w],
                                  o.prov.begin() + o.prov_off[w + 1]) ==
        std::vector<std::int32_t>{0, 4});
  // The window's problem carries the same reason.
  const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
  const std::vector<CutProblem> pb = CutProblems(owners, out, {}, cl, cut);
  const auto it =
      std::find_if(pb.begin(), pb.end(), [w](const CutProblem &x) { return x.owner == w; });
  REQUIRE(it != pb.end());
  CHECK(it->reason == kReasonMetal3D);
}

TEST_CASE("IdentificationV2 split THE HELD CLAIMS across a loop's start: covered longer "
          "than tau_id, the chain's length one ulp off (P5-R34)",
          "[identificationv2][Serial]")
{
  // P5-R34 (P5's erratum E3): a claim is held by an owner if and only if the owner's spans
  // cover more than tau_id of it; touching at a point is never holding. The claims are read
  // on a loop of 16 while the chain's reading length q.back() is 16 or one ulp off it
  // either way (at a loop's start P3b's start claim t0_r + L and the claim before's t1_r
  // differ by round-off): every claim is held by exactly the owners whose converted spans
  // cover a piece of it, T1 homes and T5 runs included, for every start of the walk.
  const SplitParams p = MakeSplitParams(kR, kX);
  const std::vector<std::pair<std::string, std::vector<double>>> layouts = {
      {"SNNNN", {0, 2, 6, 10, 14, 16}},
      {"NNNSN", {0, 2.5, 6.5, 11, 15, 16}},
      {"NSNNT", {0, 3, 5, 9, 13, 16}}};
  std::size_t claims_checked = 0;
  for (const auto &[kinds, bounds] : layouts)
  {
    for (int r = 0; r < 4; r++)
    {
      for (const double L : {std::nextafter(16.0, 0.0), 16.0, std::nextafter(16.0, 32.0)})
      {
        INFO(kinds << " from node " << r << ", q.back() - 16 = " << L - 16.0);
        auto [d, cl] = RotatedLoop(r, kinds, bounds);
        d.chains[0].q.back() = L;
        const MetalInBoxFunction scan = d.Scan();
        const SplitOutcome out =
            Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
        const SectionHomes homes = HomesOf(cl, d.chains);
        const OwnerList o = MakeOwnerList(out, cl, homes, d.chains, p.tau_id).list;
        CHECK(CheckSeam(o, homes, d.chains) == "");
        for (std::size_t c = 0; c < cl.chain.size(); c++)
        {
          INFO("claim " << c << " [" << cl.t0_k[c] << ", " << cl.t1_k[c] << ")");
          std::vector<std::size_t> want, got;
          for (std::size_t w = 0; w < o.tier.size(); w++)
          {
            double cover = 0.0;  // on the owner's spans, xi = t on this loop
            for (auto s = o.span_off[w]; s < o.span_off[w + 1]; s++)
            {
              const double a = o.span_xi0[s], b = o.span_xi1[s];
              const std::vector<std::array<double, 2>> iv =
                  a == b  ? std::vector<std::array<double, 2>>{{0.0, 16.0}}
                  : a < b ? std::vector<std::array<double, 2>>{{a, b}}
                          : std::vector<std::array<double, 2>>{{a, 16.0}, {0.0, b}};
              for (const auto &[lo, hi] : iv)
              {
                for (const double k : {-16.0, 0.0, 16.0})
                {
                  cover += std::max(
                      std::min(cl.t1_k[c] + k, hi) - std::max(cl.t0_k[c] + k, lo), 0.0);
                }
              }
            }
            if (cover > 0.5)
            {
              want.push_back(w);
            }
            const auto p0 = o.prov.begin() + o.prov_off[w],
                       p1 = o.prov.begin() + o.prov_off[w + 1];
            if (o.tier[w] != kTierCornerMember &&
                std::find(p0, p1, static_cast<std::int32_t>(c)) != p1)
            {
              got.push_back(w);
            }
          }
          CHECK(!want.empty());
          CHECK(got == want);
          claims_checked++;
        }
      }
    }
  }
  CHECK(claims_checked == 3 * 4 * 3 * 5);
}

TEST_CASE("IdentificationV2 split a claim no longer than tau_id is held by the span that "
          "holds its midpoint, once (P5-R34)",
          "[identificationv2][Serial]")
{
  // Claims [0, 4), the sliver [4, 4 + tau_id / 2) and [4 + tau_id / 2, 8) on an open chain:
  // the sliver's two bounds become their midpoint m (U2), the pieces [0, m] and [m, 8] are
  // two windows; the sliver is held by the one starting at m ([lo, hi)), never by both.
  const SplitParams p = MakeSplitParams(kR, kX);
  Device d;
  d.Chain({{0, 0, 0}, {4, 0, 0}, {8, 0, 0}}, false, 0, {0, 0});
  ClaimSet cl;
  AddClaims(cl, 0, {0, 4, 4 + p.tau_id / 2, 8}, {0, 0, 0});
  const MetalInBoxFunction scan = d.Scan();
  const SplitOutcome out =
      Split(cl, d.chains, {ChainMembers{}}, ItemSet{}, d.ec, d.layer_z, scan, p);
  const OwnerList o = MakeOwnerList(out, cl, SectionHomes{}, d.chains, p.tau_id).list;
  REQUIRE(o.tier == std::vector<std::uint8_t>{kTierWindow, kTierWindow});
  CHECK(o.span_xi1[0] == o.span_xi0[1]);
  CHECK(o.span_xi0[1] > 4.0);
  CHECK(o.prov == std::vector<std::int32_t>{0, 1, 2});
  CHECK(o.prov_off == std::vector<std::int64_t>{0, 1, 3});
}

TEST_CASE(
    "IdentificationV2 split THE HELD CLAIMS: one owner covering a claim in two pieces "
    "holds it by their sum (P5-R34)",
    "[identificationv2][Serial]")
{
  // MINORS-OWED 128: the claim [0, 8) of an open chain met by one owner's two spans in two
  // pieces of 0.75 tau_id each: neither alone covers more than tau_id, their sum does, so
  // the owner holds the claim (the cover summed over the spans, never the last one's).
  const SplitParams p = MakeSplitParams(kR, kX);
  Device d;
  d.Chain({{0, 0, 0}, {4, 0, 0}, {8, 0, 0}}, false, 0, {0, 0});
  ClaimSet cl;
  AddClaims(cl, 0, {0, 8}, {0});
  const double h = 0.75 * p.tau_id;
  const SplitPiece first{0, {4.0 - h}, {4.0}}, second{0, {6.0}, {6.0 + h}};
  std::vector<std::int32_t> held;
  SpansReason({first, second}, cl, d.chains, p.tau_id, &held);
  CHECK(held == std::vector<std::int32_t>{0});
  for (const SplitPiece &one : {first, second})
  {
    SpansReason({one}, cl, d.chains, p.tau_id, &held);
    CHECK(held.empty());
  }
}

// THE RECORDED LAYOUTS (note 13.0 (a)): base 13's split on test_caps' random layouts, as
// test/identificationv2/split/record_split.py writes them (the inputs in P5's recorded
// form, the reference's non-section owners), read through the npy bridge.
namespace
{

namespace fs = std::filesystem;

// A non-section owner: tier 2, 3 or 4, region, spans (chain, t0, t1), E_in and L_cap (NaN
// on a T2).
struct RecordedOwner
{
  std::uint8_t tier = 0;
  std::int64_t region = -1;
  std::vector<std::array<double, 3>> spans;
  double e_in = std::numeric_limits<double>::quiet_NaN(),
         l_cap = std::numeric_limits<double>::quiet_NaN();
};

// Base 13's cut of one T3 window (commit 5's recorder): its first span (chain, t0, t1), its
// pieces (plan A, B; kind 0 own sheet, 1 facing, 2 SERVED; the conductor by the metal),
// OWN and JGAP.
struct RecordedCut
{
  std::array<double, 3> first;
  std::vector<std::array<double, 4>> ab;
  std::vector<std::uint8_t> kind;
  std::vector<std::int32_t> cond, own;
  bool jgap = false;
};

struct RecordedLayout
{
  SplitParams p;
  double tau_id = 0.0;
  std::vector<SplitChain> chains;
  ClaimSet claims;
  std::vector<ChainMembers> members;
  ItemSet items;
  Metal metal;
  std::vector<double> layer_z;
  std::vector<RecordedOwner> owners;
  DeviceConductors dc;
  SectionHomes homes;
  std::vector<RecordedCut> cuts;
};

Point3 Row3(const std::vector<double> &v, std::size_t k)
{
  return {v[3 * k], v[3 * k + 1], v[3 * k + 2]};
}

RecordedLayout ReadRecorded(const fs::path &file)
{
  namespace npy = palace::npy;
  const auto a = npy::ReadNpz(file);
  const auto f = [&a](const char *k) { return npy::Float64Values(a.at(k)); };
  const auto i = [&a](const char *k) { return npy::Int32Values(a.at(k)); };
  const auto u = [&a](const char *k) { return npy::UInt8Values(a.at(k)); };
  RecordedLayout r;
  const auto meta = f("meta");
  r.p = MakeSplitParams(meta[0], meta[1]);
  r.tau_id = meta[2];
  const auto xo = i("ch_x_off"), qo = i("ch_q_off"), lay = i("ch_layer");
  const auto x = f("ch_x"), q = f("ch_q"), a10 = f("ch_a10"), nm = f("ch_nmetal0");
  const auto loop = u("ch_loop");
  const auto mo = i("mem_off");
  const auto ma = f("mem_a"), mb = f("mem_b");
  const auto mt = u("mem_turn"), mw = u("mem_loop_window");
  for (std::size_t c = 0; c + 1 < xo.size(); c++)
  {
    SplitChain ch;
    ch.loop = loop[c] != 0;
    for (auto k = xo[c]; k < xo[c + 1]; k++)
    {
      ch.x.push_back(Row3(x, k));
    }
    ch.q.assign(q.begin() + qo[c], q.begin() + qo[c + 1]);
    ch.layer = lay[c];
    ch.a10 = ch.loop ? a10[c] : std::numeric_limits<double>::quiet_NaN();
    ch.n_metal0 = Row3(nm, c);
    r.chains.push_back(ch);
    ChainMembers m;
    m.a.assign(ma.begin() + mo[c], ma.begin() + mo[c + 1]);
    m.b.assign(mb.begin() + mo[c], mb.begin() + mo[c + 1]);
    m.turn.assign(mt.begin() + mo[c], mt.begin() + mo[c + 1]);
    m.loop_window = mw[c] != 0;
    r.members.push_back(m);
  }
  // Base 13 keeps one arclength (t_k = t_r) and the first reason alone (its one bit).
  r.claims.chain = i("cl_chain");
  r.claims.t0_k = r.claims.t0_r = f("cl_t0");
  r.claims.t1_k = r.claims.t1_r = f("cl_t1");
  r.claims.section = u("cl_section");
  for (const std::int32_t b : i("cl_first"))
  {
    r.claims.first.push_back(static_cast<std::int8_t>(b));
    r.claims.reasons.push_back(b >= 0 ? static_cast<std::uint16_t>(1u << b) : 0);
    r.claims.flags.push_back(0);
  }
  // The items of K1 (no image: C12); the planes and classes X2 does not read left NaN / 0.
  const auto kind = u("it_kind");
  r.items.kind = kind;
  const auto sa = f("it_seg_a"), sb = f("it_seg_b"), tri = f("it_tri");
  r.items.seg_item = i("it_seg_item");
  for (std::size_t k = 0; k < r.items.seg_item.size(); k++)
  {
    r.items.seg_a.push_back(Row3(sa, k));
    r.items.seg_b.push_back(Row3(sb, k));
  }
  r.items.tri_item = i("it_tri_item");
  for (std::size_t k = 0; k < r.items.tri_item.size(); k++)
  {
    std::array<double, 9> t;
    std::copy(tri.begin() + 9 * k, tri.begin() + 9 * k + 9, t.begin());
    r.items.tri.push_back(t);
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  r.items.plane_p0.assign(kind.size(), {nan, nan, nan});
  r.items.plane_n.assign(kind.size(), {nan, nan, nan});
  r.items.outer_class.assign(kind.size(), kOuterNone);
  r.items.flags.assign(kind.size(), 0);
  // P1's metal sub-edges of the counted classes, with a layer each; the layers' z.
  const auto ea = f("ec_a"), eb = f("ec_b");
  const auto ecls = u("ec_class");
  const auto elay = i("ec_layer");
  for (std::size_t e = 0; e < ecls.size(); e++)
  {
    r.metal.Add(Row3(ea, e), Row3(eb, e), static_cast<std::int8_t>(ecls[e]), elay[e]);
  }
  r.layer_z = f("layer_z");
  // Commit 5: the sub-edge under each kept segment, the map, the homes, base 13's cuts.
  const auto so = i("ch_seg_off"), ss = i("ch_seg_subedge");
  for (std::size_t c = 0; c < r.chains.size(); c++)
  {
    r.chains[c].seg_subedge.assign(ss.begin() + so[c], ss.begin() + so[c + 1]);
  }
  r.dc.conductor_of_subedge = i("dc_subedge");
  const auto hc = i("hm_span_chain"), hco = i("hm_claim_off");
  r.homes.span_off = r.homes.claim_off = r.homes.entry_off = r.homes.band_off =
      r.homes.facing_off = {0};
  for (std::size_t h = 0; h < hc.size(); h++)
  {
    for (auto *v :
         {&r.homes.span_off, &r.homes.entry_off, &r.homes.band_off, &r.homes.facing_off})
    {
      v->push_back(v == &r.homes.span_off ? static_cast<std::int64_t>(h + 1) : 0);
    }
    r.homes.claim_off.push_back(hco[h + 1]);
    r.homes.flags.push_back(0);
    r.homes.varying.push_back(0);
  }
  r.homes.span_chain = hc;
  r.homes.span_xi0 = f("hm_span_xi0");
  r.homes.span_xi1 = f("hm_span_xi1");
  r.homes.claim = i("hm_claim");
  const auto cf = f("cut_first"), ca = f("cut_a"), cb = f("cut_b");
  const auto co = i("cut_off"), cc = i("cut_cond"), coo = i("cut_own_off"),
             cown = i("cut_own");
  const auto ck = u("cut_kind"), cj = u("cut_jgap");
  for (std::size_t w = 0; w < cj.size(); w++)
  {
    RecordedCut x;
    x.first = {cf[3 * w], cf[3 * w + 1], cf[3 * w + 2]};
    for (auto k = co[w]; k < co[w + 1]; k++)
    {
      x.ab.push_back({ca[2 * k], ca[2 * k + 1], cb[2 * k], cb[2 * k + 1]});
      x.kind.push_back(ck[k]);
      x.cond.push_back(cc[k]);
    }
    x.own.assign(cown.begin() + coo[w], cown.begin() + coo[w + 1]);
    x.jgap = cj[w] != 0;
    r.cuts.push_back(x);
  }
  // Base 13's non-section owners, in its order.
  const auto ot = u("own_tier");
  const auto oreg = i("own_region"), ooff = i("own_span_off"), och = i("own_span_chain");
  const auto o0 = f("own_span_t0"), o1 = f("own_span_t1"), oe = f("own_e_in"),
             ol = f("own_l_cap");
  for (std::size_t k = 0; k < ot.size(); k++)
  {
    RecordedOwner o;
    o.tier = ot[k];
    o.region = oreg[k];
    for (auto s = ooff[k]; s < ooff[k + 1]; s++)
    {
      o.spans.push_back({static_cast<double>(och[s]), o0[s], o1[s]});
    }
    o.e_in = oe[k];
    o.l_cap = ol[k];
    r.owners.push_back(o);
  }
  return r;
}

}  // namespace

namespace
{

// The C++ split's non-section owners in the recorded form: each T2 (its region's stretches
// in their order), then each capped group.
std::vector<RecordedOwner> OwnersOf(const SplitOutcome &out)
{
  std::vector<RecordedOwner> own;
  for (std::size_t k = 0; k < out.t2.size(); k++)
  {
    RecordedOwner o;
    o.tier = kTierCornerMember;
    o.region = out.t2_region[k];
    for (std::size_t s = 0; s < out.region.size(); s++)
    {
      const Stretch &st = out.stretches.stretches[s];
      if (out.region[s] == o.region)
      {
        o.spans.push_back({static_cast<double>(st.chain), st.t0, st.t1});
      }
    }
    own.push_back(o);
  }
  for (const CappedGroup &g : out.groups)
  {
    RecordedOwner o;
    o.tier = g.tier;
    o.region = g.region;
    for (const SplitPiece &s : g.spans)
    {
      o.spans.push_back({static_cast<double>(s.chain), s.lo.t, s.hi.t});
    }
    o.e_in = g.e_in;
    o.l_cap = g.l_cap;
    own.push_back(o);
  }
  return own;
}

// The first difference of two owner sets (empty when equal): owners matched by their first
// span after sorting spans by (chain, t0); tiers, regions and L_cap exact, span ends to
// tau_id, E_in to 1e-12 relative (13.0 (a)).
std::string FirstDifference(std::vector<RecordedOwner> got, std::vector<RecordedOwner> want,
                            double tau_id)
{
  const auto sorted = [](std::vector<RecordedOwner> &v)
  {
    for (auto &o : v)
    {
      std::sort(o.spans.begin(), o.spans.end());
    }
    std::sort(v.begin(), v.end(), [](const RecordedOwner &a, const RecordedOwner &b)
              { return a.spans < b.spans; });
  };
  sorted(got);
  sorted(want);
  if (got.size() != want.size())
  {
    return "owners " + std::to_string(got.size()) + " against " +
           std::to_string(want.size());
  }
  for (std::size_t k = 0; k < got.size(); k++)
  {
    const RecordedOwner &g = got[k], &w = want[k];
    const std::string at = "owner " + std::to_string(k) + " (chain " +
                           std::to_string(w.spans.empty() ? -1.0 : w.spans[0][0]) +
                           ", t0 " + std::to_string(w.spans.empty() ? 0.0 : w.spans[0][1]) +
                           "): ";
    if (g.tier != w.tier || g.region != w.region || g.spans.size() != w.spans.size())
    {
      return at + "tier " + std::to_string(g.tier) + " / " + std::to_string(w.tier) +
             ", region " + std::to_string(g.region) + " / " + std::to_string(w.region) +
             ", spans " + std::to_string(g.spans.size()) + " / " +
             std::to_string(w.spans.size());
    }
    for (std::size_t s = 0; s < g.spans.size(); s++)
    {
      if (g.spans[s][0] != w.spans[s][0] ||
          std::abs(g.spans[s][1] - w.spans[s][1]) > tau_id ||
          std::abs(g.spans[s][2] - w.spans[s][2]) > tau_id)
      {
        return at + "span " + std::to_string(s) + " differs";
      }
    }
    const bool both_nan = std::isnan(g.e_in) && std::isnan(w.e_in);
    if (!both_nan && !(std::abs(g.e_in - w.e_in) <= 1e-12 * std::abs(w.e_in)))
    {
      return at + "E_in " + std::to_string(g.e_in) + " / " + std::to_string(w.e_in);
    }
    if (!(g.l_cap == w.l_cap || (std::isnan(g.l_cap) && std::isnan(w.l_cap))))
    {
      return at + "L_cap " + std::to_string(g.l_cap) + " / " + std::to_string(w.l_cap);
    }
  }
  return "";
}

}  // namespace

namespace
{

// The first difference of a C++ window's cut from base 13's (empty when equal): OWN and
// JGAP exact; the pieces as multisets, kind (own sheet, facing, SERVED) and conductor
// exact, ends within tau_id (13.0 (a): problem pieces as sets to tau_id).
std::string CutDifference(const CutProblem &pb, const RecordedCut &rc, double tau)
{
  if (pb.own != rc.own || pb.jgap != rc.jgap)
  {
    return "OWN or JGAP";
  }
  std::vector<bool> used(rc.ab.size(), false);
  for (std::size_t k = 0; k < pb.A.size(); k++)
  {
    const std::uint8_t kind =
        pb.lab[k] == kLabServed ? 2 : (pb.lab[k] >= kLabFacingSheet ? 1 : 0);
    bool found = false;
    for (std::size_t j = 0; j < rc.ab.size() && !found; j++)
    {
      const auto &w = rc.ab[j];
      found = !used[j] && rc.kind[j] == kind && rc.cond[j] == pb.cond[k] &&
              std::abs(pb.A[k][0] - w[0]) <= tau && std::abs(pb.A[k][1] - w[1]) <= tau &&
              std::abs(pb.B[k][0] - w[2]) <= tau && std::abs(pb.B[k][1] - w[3]) <= tau;
      used[j] = used[j] || found;
    }
    if (!found)
    {
      return "piece " + std::to_string(k) + " has no partner";
    }
  }
  // The recorded pieces without a C++ partner (the first named: its ends, kind, conductor).
  for (std::size_t j = 0; j < rc.ab.size(); j++)
  {
    if (!used[j])
    {
      const auto &w = rc.ab[j];
      char text[200];
      std::snprintf(
          text, sizeof(text),
          "the piece count (%zu / %zu): recorded (%.17g, %.17g)-(%.17g, %.17g) kind "
          "%d cond %d has no partner",
          pb.A.size(), rc.ab.size(), w[0], w[1], w[2], w[3], int(rc.kind[j]),
          int(rc.cond[j]));
      return text;
    }
  }
  return "";
}

// The C++ owners of one layout for the split bridge (cpp_split.py), every field as '<f8'
// through the checked writer: <dir>/own_*.npy in the recorded owners' form.
void WriteOwners(const fs::path &dir, const std::vector<RecordedOwner> &owners)
{
  namespace npy = palace::npy;
  fs::create_directories(dir);
  std::vector<double> tier, region, off = {0.0}, chain, t0, t1, e_in, l_cap;
  for (const RecordedOwner &o : owners)
  {
    tier.push_back(o.tier);
    region.push_back(static_cast<double>(o.region));
    for (const auto &s : o.spans)
    {
      chain.push_back(s[0]);
      t0.push_back(s[1]);
      t1.push_back(s[2]);
    }
    off.push_back(static_cast<double>(chain.size()));
    e_in.push_back(o.e_in);
    l_cap.push_back(o.l_cap);
  }
  const auto put = [&dir](const char *name, const std::vector<double> &v)
  { npy::WriteNpy(dir / name, npy::Float64Array({v.size()}, v)); };
  put("own_tier.npy", tier);
  put("own_region.npy", region);
  put("own_span_off.npy", off);
  put("own_span_chain.npy", chain);
  put("own_span_t0.npy", t0);
  put("own_span_t1.npy", t1);
  put("own_e_in.npy", e_in);
  put("own_l_cap.npy", l_cap);
}

}  // namespace

TEST_CASE("IdentificationV2 split the recorded layouts: base 13's owners and cuts (13.0)",
          "[identificationv2][Serial]")
{
  // 30 layouts of test_caps' random_layout (seeds 0-29), recorded with no port declared;
  // PALACE_IDV2_SPLIT_OUT=<dir> writes the C++ owners of each for the split bridge;
  // PALACE_IDV2_SPLIT_IN=<dir> reads the recordings of another set (commit 7: the 10k).
  const char *in_dir = std::getenv("PALACE_IDV2_SPLIT_IN");
  const fs::path dir = in_dir
                           ? fs::path(in_dir)
                           : fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "split";
  std::vector<fs::path> files;
  for (const auto &e : fs::directory_iterator(dir))
  {
    if (e.path().extension() == ".npz")
    {
      files.push_back(e.path());
    }
  }
  std::sort(files.begin(), files.end());
  REQUIRE((in_dir != nullptr || files.size() == 30));
  const char *out_dir = std::getenv("PALACE_IDV2_SPLIT_OUT");
  std::size_t owners = 0, windows = 0, t2 = 0, claim_ends = 0, own_ends = 0, cuts = 0,
              recorded_cuts = 0, jgaps = 0;
  for (const fs::path &file : files)
  {
    INFO(file.filename().string());
    const RecordedLayout r = ReadRecorded(file);
    CHECK(r.p.tau_id == r.tau_id);
    const SplitOutcome out = Split(r.claims, r.chains, r.members, r.items, r.metal.ec,
                                   r.layer_z, ScanWith(r.chains, r.metal), r.p);
    const std::vector<RecordedOwner> got = OwnersOf(out);
    CHECK(FirstDifference(got, r.owners, r.p.tau_id) == "");
    // Commit 5: THE OWNER LIST (U15 on the recorded layouts) and base 13's cuts of the T3
    // windows, matched by their first span within tau_id.
    SplitOwners so = MakeOwnerList(out, r.claims, r.homes, r.chains, r.p.tau_id);
    CHECK(CheckSeam(so.list, r.homes, r.chains) == "");
    std::array<std::size_t, 2> ends{0, 0};
    CHECK(CheckEnds(so.list, r.claims, r.homes, r.chains, OwnEnds(out, r.chains), ends) ==
          "");
    claim_ends += ends[0];
    own_ends += ends[1];
    const MetalInBoxFunction scan = ScanWith(r.chains, r.metal);
    const KeptDevice kept;
    const CutContext cut{r.chains, r.metal.ec, r.dc, kept, r.layer_z, scan, r.p};
    const std::vector<CutProblem> pbs = CutProblems(so, out, {}, r.claims, cut);
    CHECK(pbs.size() == r.cuts.size());
    recorded_cuts += r.cuts.size();
    for (const CutProblem &pb : pbs)
    {
      const auto g = std::find(so.group_row.begin(), so.group_row.end(), pb.owner) -
                     so.group_row.begin();
      std::vector<SplitPiece> sp = out.groups[g].spans;
      std::sort(sp.begin(), sp.end(), [](const SplitPiece &u, const SplitPiece &v)
                { return std::tie(u.chain, u.lo.t) < std::tie(v.chain, v.lo.t); });
      const auto rc = std::find_if(r.cuts.begin(), r.cuts.end(),
                                   [&](const RecordedCut &x)
                                   {
                                     return x.first[0] == sp[0].chain &&
                                            std::abs(x.first[1] - sp[0].lo.t) <= r.tau_id &&
                                            std::abs(x.first[2] - sp[0].hi.t) <= r.tau_id;
                                   });
      if (rc == r.cuts.end())
      {
        FAIL_CHECK("a window's cut has no recorded cut of its first span");
        continue;
      }
      const std::string difference = CutDifference(pb, *rc, r.tau_id);
      if (!difference.empty() && in_dir != nullptr)
      {
        std::printf("P5 10k cut: %s: %s\n", file.stem().string().c_str(),
                    difference.c_str());
      }
      CHECK(difference == "");
      cuts++;
      jgaps += pb.jgap;
    }
    for (const RecordedOwner &o : got)
    {
      owners++;
      windows += o.tier == kTierWindow;
      t2 += o.tier == kTierCornerMember;
    }
    if (out_dir != nullptr)
    {
      WriteOwners(fs::path(out_dir) / file.stem(), got);
    }
  }
  // The recorded layouts reach every non-section tier but T4 (none on the 30; U7 holds it).
  CHECK(owners > 0);
  CHECK(windows > 0);
  CHECK(t2 > 0);
  CHECK(cuts == recorded_cuts);
  CHECK(cuts == windows);
  CHECK((in_dir != nullptr || jgaps > 0));  // another set (the env's) may hold no JGAP
  CHECK(claim_ends > 0);
  CHECK(own_ends > 0);
}

TEST_CASE("IdentificationV2 split Lambda_cap at 6 / 8 / 12 R on a recorded set (P5-R17)",
          "[identificationv2][Serial]")
{
  // Commit 7 (P5-R17): the split of every recording of PALACE_IDV2_SPLIT_IN (the 10k
  // layouts of test_caps) at Lambda_cap = 6, 8 and 12 R, every other constant as recorded:
  // per cap the T3 windows and T4 pieces, their edge in R, the largest E_in in R, and the
  // T3 windows whose spans are not those of a window at 8 R (the windows that move).
  // Printed, not judged; skipped without the variable.
  const char *in_dir = std::getenv("PALACE_IDV2_SPLIT_IN");
  if (!in_dir)
  {
    SKIP("Set PALACE_IDV2_SPLIT_IN (a directory of recordings) to run it");
  }
  std::vector<fs::path> files;
  for (const auto &e : fs::directory_iterator(in_dir))
  {
    if (e.path().extension() == ".npz")
    {
      files.push_back(e.path());
    }
  }
  std::sort(files.begin(), files.end());
  using Spans = std::vector<std::array<double, 3>>;
  const auto spans_of = [](const CappedGroup &g)
  {
    Spans s;
    for (const SplitPiece &p : g.spans)
    {
      s.push_back({double(p.chain), p.lo.t, p.hi.t});
    }
    return s;
  };
  std::array<std::int64_t, 3> n3{}, n4{}, moved{};
  std::array<double, 3> e3{}, e4{}, emax{}, moved_edge{};
  for (const fs::path &file : files)
  {
    const RecordedLayout r = ReadRecorded(file);
    std::vector<Spans> at8;
    // 8 R first: the windows the other caps are read against.
    for (const std::size_t c : {1, 0, 2})
    {
      SplitParams p = r.p;
      p.lambda_cap = std::array<double, 3>{6.0, 8.0, 12.0}[c] * p.R;
      const SplitOutcome out = Split(r.claims, r.chains, r.members, r.items, r.metal.ec,
                                     r.layer_z, ScanWith(r.chains, r.metal), p);
      std::vector<Spans> windows;
      for (const CappedGroup &g : out.groups)
      {
        const bool w = g.tier == kTierWindow;
        (w ? n3 : n4)[c]++;
        (w ? e3 : e4)[c] += g.arclength / p.R;
        emax[c] = std::max(emax[c], g.e_in / p.R);
        if (w)
        {
          windows.push_back(spans_of(g));
        }
      }
      if (c == 1)
      {
        at8 = windows;
      }
      for (const CappedGroup &g : out.groups)
      {
        const bool m = g.tier == kTierWindow && c != 1 &&
                       std::find(at8.begin(), at8.end(), spans_of(g)) == at8.end();
        moved[c] += m ? 1 : 0;
        moved_edge[c] += m ? g.arclength / p.R : 0.0;
      }
    }
  }
  for (std::size_t c = 0; c < 3; c++)
  {
    std::printf("P5 Lambda_cap %.0f R on %zu layouts: T3 %lld (%.3f R of edge), T4 %lld "
                "(%.3f R), the largest E_in %.3f R, T3 not a window at 8 R %lld (%.3f R)\n",
                std::array<double, 3>{6.0, 8.0, 12.0}[c], files.size(), (long long)n3[c],
                e3[c], (long long)n4[c], e4[c], emax[c], (long long)moved[c],
                moved_edge[c]);
  }
  CHECK(moved[1] == 0);
}

TEST_CASE(
    "IdentificationV2 split the owner list's STATION-CHECK and OPEN-FACE bits by tier "
    "(P5-R33)",
    "[identificationv2][Serial]")
{
  // P5-R32 (1), P5-R33 (C2): an owner's flags bits 3-4 are the union of ClaimSet.flags bits
  // 3-4 over the claims it holds: a section home (T1) its claims, a corner member (T2) its
  // stretch's claims, a TRUNC_COND run (T5) its claims; an owner holding none has neither.
  // A hand-made split of one chain: homes [0, 4] and [12, 16], the T2 stretch [4, 12] of
  // two claims (the second flagged STATION-CHECK and OPEN-FACE), the T5 run [16, 20]
  // (flagged STATION-CHECK), the first home's claim flagged STATION-CHECK.
  Device d;
  d.Chain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}}, false, 0, {0, 0});
  ClaimSet cl;
  AddClaims(cl, 0, {0, 4, 8, 12, 16, 20}, {1, 0, 0, 1, 0}, {0, 0, 0, 0, 1});
  cl.flags[0] |= kClaimStationCheck;
  cl.flags[2] |= kClaimStationCheck | kClaimOpenFace;
  cl.flags[4] |= kClaimStationCheck;
  SplitOutcome out;
  out.stretches = Stretches(cl, d.chains);
  REQUIRE(out.stretches.stretches.size() == 1);
  REQUIRE(out.stretches.trunc_runs.size() == 1);
  out.region = {0};
  out.t2_region = {0};
  out.t2 = {RegionTemplate{7}};
  const SplitOwners own = MakeOwnerList(out, cl, HomesOf(cl, d.chains), d.chains,
                                        MakeSplitParams(kR, kX).tau_id);
  const OwnerList &o = own.list;
  REQUIRE(o.tier.size() == 4);
  const std::uint8_t both = kOwnerStationCheck | kOwnerOpenFace;
  for (std::size_t r = 0; r < o.tier.size(); r++)
  {
    INFO("row " << r << " tier " << int(o.tier[r]) << " from "
                << o.span_xi0[o.span_off[r]]);
    const double x0 = o.span_xi0[o.span_off[r]];
    const std::uint8_t want = x0 == 0.0    ? kOwnerStationCheck
                              : x0 == 4.0  ? both
                              : x0 == 16.0 ? kOwnerStationCheck
                                           : std::uint8_t(0);
    CHECK((o.flags[r] & both) == want);
  }
  CHECK(o.tier[own.t2_row[0]] == kTierCornerMember);
  CHECK(o.tier[own.trunc_row[0]] == kTierRawTruncCond);
}

TEST_CASE(
    "IdentificationV2 split PlanSideOf: the plan side decided by the pieces, unanimous "
    "(P5-R41)",
    "[identificationv2][Serial]")
{
  // Ten raw pieces along +x (u = e_x); a piece's n_metal (0, 1, 0) is left, (0, -1, 0)
  // right, (0, 0, 1) or NaN zero-cross (no decider). P2's 'at least half' would read the
  // first two chains metal-right and turn them; unanimity reads left / undecided.
  const Point3 L{0, 1, 0}, Rt{0, -1, 0}, Z{0, 0, 1}, N{std::nan(""), 0, 0};
  const auto side = [&](const std::vector<Point3> &m, bool loop, bool z_plane)
  {
    palace::identv2::EdgeClassification c;
    palace::identv2::EdgeChain ch;
    ch.loop = loop;
    const std::size_t n = loop ? m.size() : m.size() + 1;
    for (std::size_t k = 0; k < n; k++)
    {
      // an open chain along x; a loop on the unit square's corners (four pieces)
      c.node.push_back(loop ? Point3{double(k == 1 || k == 2), double(k >= 2), 0.0}
                            : Point3{double(k), 0.0, 0.0});
      ch.node.push_back(static_cast<std::int64_t>(k));
    }
    for (std::size_t k = 0; k < m.size(); k++)
    {
      c.n_metal.push_back(m[k]);
      ch.piece.push_back(static_cast<std::int64_t>(k));
    }
    return PlanSideOf(c, ch, z_plane);
  };
  const std::vector<Point3> mixed = {L, Rt, Rt, Rt, Rt,
                                     Z, Z,  Z,  Z,  Z};  // the review's 1 / 4 / 5
  CHECK(side(mixed, false, true) == PlanSide::kUndecidedBothSides);
  CHECK(side({L, L, Z, Z, N}, false, true) == PlanSide::kMetalLeft);
  CHECK(side({Rt, Z, Rt, Rt}, false, true) == PlanSide::kMetalRight);
  CHECK(side({Z, N, Z}, false, true) == PlanSide::kUndecidedNoDecider);
  CHECK(side({L, L, Z, Z, N}, false, false) == PlanSide::kOffPlane);
  CHECK(Undecided(PlanSide::kUndecidedBothSides));
  CHECK(Undecided(PlanSide::kUndecidedNoDecider));
  CHECK(!Undecided(PlanSide::kMetalRight));
  // the unit square walked counterclockwise, every n_metal inward (left); the closing piece
  // (node 3 back to node 0, u = -e_y) outward instead: its side decides too.
  const Point3 in0{0, 1, 0}, in1{-1, 0, 0}, in2{0, -1, 0}, in3{1, 0, 0};
  CHECK(side({in0, in1, in2, in3}, true, true) == PlanSide::kMetalLeft);
  CHECK(side({in0, in1, in2, Point3{-1, 0, 0}}, true, true) ==
        PlanSide::kUndecidedBothSides);
  CHECK(side({Point3{0, -1, 0}, Point3{1, 0, 0}, Point3{0, 1, 0}, Point3{-1, 0, 0}}, true,
             true) == PlanSide::kMetalRight);
}

TEST_CASE(
    "IdentificationV2 split CutProblems: no problem for an owner raw by its plan side, "
    "nor for a cut holding off-plane metal or an undecided piece (P5-R41, R42)",
    "[identificationv2][Serial]")
{
  // Served chains on layer 0, 40 R apart in y: 0 the control (an off-plane segment 5.7 R
  // off in plan, inside the query's box, beyond r_g = 4.51 R); 1 with an OFF-PLANE chain's
  // vertical segment 2 R beside it in plan at z 3..4 (any z); 3 with an UNDECIDED chain's
  // segment 2 R beside it on its layer; 5 UNDECIDED itself; 6 OFF-PLANE itself. Windows on
  // chains 0, 1, 3, 5, 6 (rows 0-4); corner members 10, 11, 12 on chains 0, 1, 6 (rows
  // 5-7).
  const SplitParams p = MakeSplitParams(kR, kX);
  Device d;
  d.Chain({{0, 0, 0}, {10, 0, 0}}, false, 0, {0});
  d.Chain({{0, 40, 0}, {10, 40, 0}}, false, 0, {1});
  d.Chain({{5, 42, 3}, {5, 42, 4}}, false, -1, {2});
  d.Chain({{0, 80, 0}, {10, 80, 0}}, false, 0, {3});
  d.Chain({{2, 82, 0}, {8, 82, 0}}, false, 0, {4});
  d.Chain({{0, 120, 0}, {10, 120, 0}}, false, 0, {5});
  d.Chain({{0, 160, 1}, {10, 160, 2}}, false, -1, {6});
  d.Chain({{14, 4, 0}, {14, 4, 1}}, false, -1, {7});
  for (const std::size_t c : {2, 6, 7})
  {
    d.chains[c].side = PlanSide::kOffPlane;
  }
  d.chains[4].side = PlanSide::kUndecidedNoDecider;
  d.chains[5].side = PlanSide::kUndecidedBothSides;
  const MetalInBoxFunction scan = d.Scan();
  const CutContext cut{d.chains, d.ec, d.dc, d.kd, d.layer_z, scan, p};
  SplitOutcome split;
  for (const std::int32_t c : {0, 1, 3, 5, 6})
  {
    CappedGroup g;
    g.spans = {{c, {2.0}, {8.0}}};
    split.groups.push_back(g);
  }
  split.t2 = {RegionTemplate{10}, RegionTemplate{11}, RegionTemplate{12}};
  SplitOwners owners;
  owners.group_row = {0, 1, 2, 3, 4};
  owners.t2_row = {5, 6, 7};
  owners.list.span_off = {0, 1, 2, 3, 4, 5, 6, 7, 8};
  owners.list.span_chain = {0, 1, 3, 5, 6, 0, 1, 6};
  // the own words as MakeOwnerList sets them (rows 3 and 4; row 7 OFF-PLANE by its chain)
  owners.list.flags = {
      0, 0, 0, kOwnerMetalSideUndecided, kOwnerOffPlane, 0, 0, kOwnerOffPlane};
  const std::vector<CornerMember> corners = {{0, 10, 4.0, 6.0, 1.0, 1.0, "V90", false},
                                             {1, 11, 4.0, 6.0, 1.0, 1.0, "V90", false},
                                             {6, 12, 4.0, 6.0, 1.0, 1.0, "V90", false}};
  CHECK(CutOf({{1, {2.0}, {8.0}}}, cut).side_raw == kOwnerOffPlane);
  CHECK(CutOf({{3, {2.0}, {8.0}}}, cut).side_raw == kOwnerMetalSideUndecided);
  CHECK(CutOf({{0, {0.0}, {10.0}}}, cut).side_raw == 0);
  const std::vector<CutProblem> pb = CutProblems(owners, split, corners, ClaimSet{}, cut);
  REQUIRE(pb.size() == 2);
  CHECK((pb[0].family == kFamilyWindow && pb[0].owner == 0));
  CHECK((pb[1].family == kFamilyCorner && pb[1].owner == 5 && pb[1].member == 10));
  CHECK(owners.list.flags ==
        std::vector<std::uint8_t>{0, kOwnerOffPlane, kOwnerMetalSideUndecided,
                                  kOwnerMetalSideUndecided, kOwnerOffPlane, 0,
                                  kOwnerOffPlane, kOwnerOffPlane});
  // the control's problem is the one formed without the off-plane chains beside it
  Device far = d;
  far.chains.resize(1);
  const MetalInBoxFunction scan_far = far.Scan();
  const CutContext cut_far{far.chains, far.ec, far.dc, far.kd, far.layer_z, scan_far, p};
  const CutProblem alone = CutOf({{0, {2.0}, {8.0}}}, cut_far);
  CHECK(alone.A == pb[0].A);
  CHECK(alone.B == pb[0].B);
  CHECK(alone.lab == pb[0].lab);
  CHECK(alone.S == pb[0].S);
}
