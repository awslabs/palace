// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P5 (the window split and the caps): the unit cases of design
// note 13.1 on small layouts written here (U1-U4: X1's stretches and regions, X3's cut; U5,
// U6: X4's joins and merge; X2: the region template test; U7 and X6: the content) and the
// recorded layouts of base 13 (13.0 (a)) read through the npy bridge.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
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

TEST_CASE(
    "IdentificationV2 split the recorded layouts: base 13's non-section owners (13.0)",
    "[identificationv2][Serial]")
{
  // 30 layouts of test_caps' random_layout (seeds 0-29), recorded with no port declared;
  // PALACE_IDV2_SPLIT_OUT=<dir> writes the C++ owners of each for the split bridge.
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "split";
  std::vector<fs::path> files;
  for (const auto &e : fs::directory_iterator(dir))
  {
    if (e.path().extension() == ".npz")
    {
      files.push_back(e.path());
    }
  }
  std::sort(files.begin(), files.end());
  REQUIRE(files.size() == 30);
  const char *out_dir = std::getenv("PALACE_IDV2_SPLIT_OUT");
  std::size_t owners = 0, windows = 0, t2 = 0;
  for (const fs::path &file : files)
  {
    INFO(file.filename().string());
    const RecordedLayout r = ReadRecorded(file);
    CHECK(r.p.tau_id == r.tau_id);
    const SplitOutcome out = Split(r.claims, r.chains, r.members, r.items, r.metal.ec,
                                   r.layer_z, ScanWith(r.chains, r.metal), r.p);
    const std::vector<RecordedOwner> got = OwnersOf(out);
    CHECK(FirstDifference(got, r.owners, r.p.tau_id) == "");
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
}
