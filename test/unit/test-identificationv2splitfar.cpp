// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the split's domain test with its far test: Split passes over the items
// whose computed distances to a region are all shown above the radius; its corner-member
// decisions and facing gaps must be those of the unfiltered TemplateTest on every region,
// on hand-made scenes of segments and triangles about the radius, needle triangles (the
// sine of the angle at the first vertex from 1e-2 to 1e-13), degenerate ones and NaN
// coordinates.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2split.hpp"

using namespace palace::identv2::split;
using palace::identv2::EdgeClassification;

namespace
{

constexpr double kR = 1.0;    // the matching radius in mesh units
constexpr double kX = 100.0;  // the largest coordinate of the layouts below

// A chain along +x on z = 0 whose reading arclength is its kept arclength, metal on +y.
SplitChain SheetChain(const std::vector<Point3> &x)
{
  SplitChain c;
  c.loop = false;
  c.x = x;
  c.layer = 0;
  c.q = {0.0};
  for (std::size_t k = 0; k + 1 < x.size(); k++)
  {
    c.q.push_back(c.q.back() + std::abs(x[k + 1][0] - x[k][0]));
  }
  c.n_metal0 = {0.0, 1.0, 0.0};
  return c;
}

// Claims of chain 0 from their bounds, section marks per claim.
void AddClaims(ClaimSet &cl, const std::vector<double> &bounds,
               const std::vector<int> &section)
{
  for (std::size_t i = 0; i + 1 < bounds.size(); i++)
  {
    cl.chain.push_back(0);
    cl.t0_k.push_back(bounds[i]);
    cl.t1_k.push_back(bounds[i + 1]);
    cl.t0_r.push_back(bounds[i]);
    cl.t1_r.push_back(bounds[i + 1]);
    cl.section.push_back(static_cast<std::uint8_t>(section[i]));
    cl.reasons.push_back(static_cast<std::uint16_t>(section[i] ? 0 : 4));
    cl.first.push_back(static_cast<std::int8_t>(section[i] ? -1 : 2));
    cl.flags.push_back(0);
  }
}

void AddSegment(ItemSet &it, std::uint8_t kind, const Point3 &a, const Point3 &b)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  it.seg_a.push_back(a);
  it.seg_b.push_back(b);
  it.seg_item.push_back(static_cast<std::int32_t>(it.kind.size()));
  it.kind.push_back(kind);
  it.plane_p0.push_back({nan, nan, nan});
  it.plane_n.push_back({nan, nan, nan});
  it.outer_class.push_back(0);
  it.flags.push_back(0);
}

void AddTriangle(ItemSet &it, std::uint8_t kind, const std::array<double, 9> &t)
{
  it.tri.push_back(t);
  it.tri_item.push_back(static_cast<std::int32_t>(it.kind.size()));
  it.kind.push_back(kind);
  it.plane_p0.push_back({t[0], t[1], t[2]});
  it.plane_n.push_back({0.0, 0.0, 1.0});
  it.outer_class.push_back(kind == kItemTrunc ? kOuterOther : 0);
  it.flags.push_back(0);
}

// The kept segments of the chain and the one metal line, as MetalInBox hands them.
MetalInBoxFunction ScanOf(const std::vector<SplitChain> &chains,
                          const EdgeClassification &metal)
{
  return [&chains, &metal](const MetalInBoxQuery &box)
  {
    MetalInBox out;
    if (std::find(box.layers.begin(), box.layers.end(), 0) == box.layers.end())
    {
      return out;  // the chain and the metal line lie on layer 0
    }
    const auto meets = [&box](const Point3 &a, const Point3 &b)
    {
      return std::max(a[0], b[0]) >= box.x0 && std::min(a[0], b[0]) <= box.x1 &&
             std::max(a[1], b[1]) >= box.y0 && std::min(a[1], b[1]) <= box.y1;
    };
    for (std::size_t k = 0; k + 1 < chains[0].x.size(); k++)
    {
      if (meets(chains[0].x[k], chains[0].x[k + 1]))
      {
        out.kept_chain.push_back(0);
        out.kept_seg.push_back(static_cast<std::int32_t>(k));
      }
    }
    for (std::size_t e = 0; e < metal.edge.size(); e++)
    {
      if (meets(metal.node[metal.edge[e][0]], metal.node[metal.edge[e][1]]))
      {
        out.subedge.push_back(static_cast<std::int64_t>(e));
        out.subedge_conductor.push_back(0);
      }
    }
    return out;
  };
}

bool SameBits(double a, double b)
{
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

// THE LAYOUT: one sheet chain along +x, claims 0-6-8-12-16-20 (sections at 0-6, 8-12,
// 16-20), members 6-8 (one turn) and 12-16; one metal line under the chain. Without items
// its region 0 (the stretch 6-8) is a corner member (T2).
struct Layout
{
  SplitParams p = MakeSplitParams(kR, kX);
  std::vector<SplitChain> chains = {SheetChain({{0, 0, 0}, {10, 0, 0}, {20, 0, 0}})};
  ClaimSet claims;
  std::vector<ChainMembers> members;
  EdgeClassification metal;
  Layout()
  {
    AddClaims(claims, {0, 6, 8, 12, 16, 20}, {1, 0, 1, 0, 1});
    ChainMembers m;
    m.a = {6.0, 12.0};
    m.b = {8.0, 16.0};
    m.turn = {1, 0};
    members.push_back(m);
    metal.node = {{0, 0, 0}, {20, 0, 0}};
    metal.edge = {{0, 1}};
    metal.edge_class = {palace::identv2::kClassS};
  }
};

// Split's corner decisions on items against TemplateTest's (no far test) on each of its
// regions; counts the scenes whose region 0 is T2 and those with a facing gap.
void CheckSplitAgainstTemplateTest(const Layout &l, const ItemSet &items, int &t2,
                                   int &gaps)
{
  const SplitOutcome out = Split(l.claims, l.chains, l.members, items, l.metal, {0.0},
                                 ScanOf(l.chains, l.metal), l.p);
  std::int64_t n_regions = 0;
  for (const std::int64_t r : out.region)
  {
    n_regions = std::max(n_regions, r + 1);
  }
  std::vector<std::vector<Stretch>> by_region(static_cast<std::size_t>(n_regions));
  for (std::size_t i = 0; i < out.stretches.stretches.size(); i++)
  {
    by_region[out.region[i]].push_back(out.stretches.stretches[i]);
  }
  for (std::int64_t rid = 0; rid < n_regions; rid++)
  {
    const RegionTemplate tpl =
        TemplateTest(by_region[rid], l.chains, l.members, items, l.p);
    const auto at = std::find(out.t2_region.begin(), out.t2_region.end(), rid);
    REQUIRE((at != out.t2_region.end()) == (tpl.member >= 0));
    if (tpl.member >= 0)
    {
      const RegionTemplate &got = out.t2[at - out.t2_region.begin()];
      CHECK(got.member == tpl.member);
      CHECK(SameBits(got.facing_gap, tpl.facing_gap));
      t2 += (rid == 0) ? 1 : 0;
      gaps += std::isnan(tpl.facing_gap) ? 0 : 1;
    }
  }
}

}  // namespace

TEST_CASE("IdentificationV2 split far test: an item at the radius exactly is met",
          "[identificationv2][Serial]")
{
  const Layout l;
  const double r = kTemplateRadiusR * kR;
  int t2 = 0, gaps = 0;
  CheckSplitAgainstTemplateTest(l, ItemSet{}, t2, gaps);
  CHECK(t2 == 1);
  // A flat metal face at height r over the whole stretch: the feet of its ends inside it,
  // their heights r exactly (its normal is +z exactly), its box's gap r.
  ItemSet face;
  AddTriangle(face, kItemMFace, {2.0, -2.0, r, 12.0, -2.0, r, 7.0, 3.0, r});
  CheckSplitAgainstTemplateTest(l, face, t2, gaps);
  CHECK(gaps == 1);
  // An END just inside the radius blocks; just beyond it (inside the far test's slack) it
  // does not.
  for (const double y : {r - 1.0e-9, r + 1.0e-9})
  {
    ItemSet end;
    AddSegment(end, kItemEnd, {6.5, y, 0.0}, {7.5, y, 0.0});
    CheckSplitAgainstTemplateTest(l, end, t2, gaps);
  }
  CHECK(t2 == 3);
  // An END at the radius exactly along one axis (its box's gap r, its distance r): it does
  // not block (an END blocks below r), passed over or not, as the unfiltered test says.
  ItemSet at_r;
  AddSegment(at_r, kItemEnd, {6.5, r, 0.0}, {7.5, r, 0.0});
  CheckSplitAgainstTemplateTest(l, at_r, t2, gaps);
}

TEST_CASE("IdentificationV2 split far test: an item whose box gap is the radius but whose "
          "computed distance is below it is met",
          "[identificationv2][Serial]")
{
  const double r = kTemplateRadiusR * kR;
  // The chain off y = 0 at y = Yp; an END from (7, Q0y) down to (7, Q1y) over region 0:
  // the box gap fl(Q1y - Yp) is r, then one ulp above r, while the distance computed from
  // fl(Yp - Q0y) and fl(Q1y - Q0y) (each rounded) is below r. The unfiltered test blocks,
  // so the far test must not pass the END over: a reach of r without the slack would.
  for (const std::array<double, 3> &s :
       {std::array<double, 3>{0.109, 16.142152023692002, 3.109},
        std::array<double, 3>{0.234, 17.863770977295164, 3.2340000000000004}})
  {
    const double Yp = s[0];
    INFO("Yp " << Yp);
    Layout l;
    l.chains = {SheetChain({{0.0, Yp, 0.0}, {10.0, Yp, 0.0}, {20.0, Yp, 0.0}})};
    l.metal.node = {{0.0, Yp, 0.0}, {20.0, Yp, 0.0}};
    int t2 = 0, gaps = 0;
    CheckSplitAgainstTemplateTest(l, ItemSet{}, t2, gaps);
    REQUIRE(t2 == 1);  // region 0 is a corner member without items
    ItemSet end;
    AddSegment(end, kItemEnd, {7.0, s[1], 0.0}, {7.0, s[2], 0.0});
    CHECK(s[2] - Yp >= r);
    CHECK(SegmentSegmentDistance({6.0, Yp, 0.0}, {8.0, Yp, 0.0}, end.seg_a[0],
                                 end.seg_b[0]) < r);
    CheckSplitAgainstTemplateTest(l, end, t2, gaps);
    CHECK(t2 == 1);  // blocked: region 0 is no corner member
  }
}

TEST_CASE("IdentificationV2 split far test: Split's corner decisions are the unfiltered "
          "test's on scenes of needles, degenerate items and NaN about the radius",
          "[identificationv2][Serial]")
{
  const Layout l;
  std::mt19937_64 rng(20261211);
  std::uniform_real_distribution<double> u(-1.0, 1.0), unit(0.0, 1.0);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  // A point about the stretch 6-8: within 6 of it along y and z, within 7 along x.
  const auto near = [&]() -> Point3
  { return {7.0 + 7.0 * u(rng), 6.0 * u(rng), 6.0 * u(rng)}; };
  const auto direction = [&]() -> Point3
  {
    Point3 d = {u(rng), u(rng), u(rng)};
    const double n = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    return {d[0] / n, d[1] / n, d[2] / n};
  };
  int t2 = 0, gaps = 0, needles = 0;
  for (int scene = 0; scene < 4000; scene++)
  {
    ItemSet items;
    const int n = 1 + static_cast<int>(4.0 * unit(rng));
    for (int i = 0; i < n; i++)
    {
      const Point3 a = near();
      const double len = std::pow(10.0, -6.0 + 7.0 * unit(rng));
      const double pick = unit(rng);
      if (pick < 0.3)
      {
        const std::uint8_t kind = (unit(rng) < 0.8) ? kItemEnd : kItemLine;
        const Point3 d = direction();
        AddSegment(items, kind, a,
                   {a[0] + len * d[0], a[1] + len * d[1], a[2] + len * d[2]});
        continue;
      }
      // A triangle: ordinary, a needle at its first vertex, collinear, flat (a face
      // parallel to the sheet, which the domain test lets through to the facing gap), or
      // a point.
      const bool flat = pick >= 0.8 && pick < 0.94;
      Point3 e = direction();
      if (flat)
      {
        const double phi = 3.14159 * u(rng);
        e = {std::cos(phi), std::sin(phi), 0.0};
      }
      Point3 f = flat ? Point3{-e[1], e[0], 0.0} : direction();
      const double fe = f[0] * e[0] + f[1] * e[1] + f[2] * e[2];
      Point3 v = {f[0] - fe * e[0], f[1] - fe * e[1], f[2] - fe * e[2]};
      const double vn = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
      v = {v[0] / vn, v[1] / vn, v[2] / vn};
      double s = unit(rng);  // the sine of the angle at the first vertex
      if (pick < 0.7)
      {
        s = std::pow(10.0, -13.0 + 11.0 * unit(rng));
        needles++;
      }
      else if (pick < 0.8)
      {
        s = 0.0;
      }
      const double c = std::sqrt(1.0 - s * s), len2 = len * (0.5 + unit(rng));
      std::array<double, 9> t = {a[0],
                                 a[1],
                                 a[2],
                                 a[0] + len * e[0],
                                 a[1] + len * e[1],
                                 a[2] + len * e[2],
                                 a[0] + len2 * (c * e[0] + s * v[0]),
                                 a[1] + len2 * (c * e[1] + s * v[1]),
                                 a[2] + len2 * (c * e[2] + s * v[2])};
      if (pick > 0.97)
      {
        t[static_cast<std::size_t>(9.0 * unit(rng)) % 9] = nan;
      }
      else if (pick > 0.94)
      {
        t = {a[0], a[1], a[2], a[0], a[1], a[2], a[0], a[1], a[2]};
      }
      AddTriangle(items, (flat || unit(rng) < 0.5) ? kItemMFace : kItemTrunc, t);
    }
    CheckSplitAgainstTemplateTest(l, items, t2, gaps);
  }
  // The scenes met both answers of the corner test, facing gaps and needles.
  CHECK(t2 > 100);
  CHECK(t2 < 3900);
  CHECK(gaps > 10);
  CHECK(needles > 1000);
}
