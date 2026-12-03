// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P5 (the window split and the caps): the unit cases of design
// note 13.1 on small layouts written here (U1-U4: X1's stretches and regions, X3's cut; U5,
// U6: X4's joins and merge).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2split.hpp"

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
