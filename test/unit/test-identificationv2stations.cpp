// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// THE SECTIONS AT THEIR STATIONS (package P7, commit p7-5; design note 7.1, 7.3, 7.4, 7.5,
// 19.6; rulings P7-R4, P7-R5): the Gauss-Legendre rule, the breakpoints of a stretch on the
// current mesh, the stations; then the placed wall, the 1D walk with exact clipping, the
// per-piece form, the K-vector and the owner's station sum (T-QUAD stations; no station
// served twice; ranks 1, 2, 5, 8 bit-equal).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <set>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2stations.hpp"

using namespace palace::identv2;

TEST_CASE("IdentificationV2 stations: the Gauss-Legendre rule is exact to degree 2n - 1",
          "[identificationv2][Serial]")
{
  // Every monomial x^d, d <= 2n - 1, integrates to its closed form on [-1, 1] within 4 ulp
  // of 2; the nodes ascend and are symmetric bit for bit; x^(2n) is NOT integrated exactly
  // (the rule has n points, not more).
  for (int n = 1; n <= 9; n++)
  {
    const auto r = GaussLegendre(n);
    REQUIRE(r.x.size() == static_cast<std::size_t>(n));
    for (int d = 0; d <= 2 * n; d++)
    {
      double s = 0.0;
      for (int i = 0; i < n; i++)
      {
        s += r.w[i] * std::pow(r.x[i], d);
      }
      const double exact = (d % 2 == 1) ? 0.0 : 2.0 / (d + 1);
      if (d <= 2 * n - 1)
      {
        CHECK(std::abs(s - exact) <= 1.0e-15);
      }
      else
      {
        CHECK(std::abs(s - exact) > 1.0e-6);
      }
    }
    for (int i = 0; i < n; i++)
    {
      CHECK(r.x[i] == -r.x[n - 1 - i]);
      CHECK(r.w[i] == r.w[n - 1 - i]);
      CHECK((i == 0 || r.x[i - 1] < r.x[i]));
    }
  }
  CHECK_THROWS(GaussLegendre(0));
}

TEST_CASE("IdentificationV2 stations: the breakpoints of a stretch on the current mesh",
          "[identificationv2][Serial]")
{
  // A polyline of two segments (3 and 4 um, a right angle at xi = 3); the span [1, 6].
  const std::vector<double> polyline = {0, 0, 0, 3, 0, 0, 3, 4, 0};
  const auto s = PolylineArclengths(polyline);
  REQUIRE(s == std::vector<double>{0.0, 3.0, 7.0});
  const double tol = 1.0e-5;
  // Mesh nodes: 2 and 5 kept; 3 + 1e-9 within tol of the anchor 3 (the polyline's vertex);
  // 1 + 1e-7 within tol of the span's end; 2 + 1e-8 a second read of the node 2 (dropped);
  // 0.5 and 6.5 outside the span. Any order gives the same bits.
  std::vector<double> nodes = {5.0, 3.0 + 1e-9, 2.0, 1.0 + 1e-7, 0.5, 6.5, 2.0 + 1e-8, 4.5};
  const std::vector<double> want = {1.0, 2.0, 3.0, 4.5, 5.0, 6.0};
  CHECK(StationBreakpoints(s, 1.0, 6.0, nodes, tol) == want);
  std::reverse(nodes.begin(), nodes.end());
  CHECK(StationBreakpoints(s, 1.0, 6.0, nodes, tol) == want);
  CHECK_THROWS(StationBreakpoints(s, 6.0, 1.0, nodes, tol));
  // A mesh node off the polyline by more than tol is no node of the stretch; on it, its
  // arclength (the nearest segment; the first of equal distance: the corner reads xi 3).
  CHECK(!ArclengthOnPolyline(polyline, s, {3.0, 2.0, 2.0 * tol}, tol).has_value());
  CHECK(*ArclengthOnPolyline(polyline, s, {3.0, 2.0, 0.5 * tol}, tol) == 5.0);
  CHECK(*ArclengthOnPolyline(polyline, s, {3.0, 0.0, 0.0}, tol) == 3.0);
}

TEST_CASE("IdentificationV2 stations: p + 1 and p + 2 stations tile every sub-interval",
          "[identificationv2][Serial]")
{
  // Per sub-interval its p + 1 stations then its p + 2 (design note 7.1), each on the
  // polyline segment holding it with that segment's tangent; the weights of each set sum to
  // the span's length; a polynomial in xi of degree 2p + 1 integrates exactly by set 0.
  const std::vector<double> polyline = {0, 0, 0, 3, 0, 0, 3, 4, 0};
  const auto s = PolylineArclengths(polyline);
  const std::vector<double> bp = {1.0, 2.0, 3.0, 4.5, 5.0, 6.0};
  for (int p = 1; p <= 4; p++)
  {
    const auto st = MakeStations(polyline, s, bp, p);
    REQUIRE(st.size() == (bp.size() - 1) * static_cast<std::size_t>(2 * p + 3));
    double w[2] = {0.0, 0.0}, f[2] = {0.0, 0.0};
    for (const auto &x : st)
    {
      w[x.set] += x.weight;
      f[x.set] += x.weight * std::pow(x.xi - 3.5, 2 * p + 1 + x.set);
      CHECK(x.xi > bp[x.interval]);
      CHECK(x.xi < bp[x.interval + 1]);
      const bool first = x.xi < 3.0;
      CHECK(x.tangent ==
            (first ? std::array<double, 3>{1, 0, 0} : std::array<double, 3>{0, 1, 0}));
      CHECK(x.point[first ? 0 : 1] == (first ? x.xi : x.xi - 3.0));
    }
    for (int set = 0; set < 2; set++)
    {
      const int d = 2 * p + 1 + set;
      const double exact = (std::pow(2.5, d + 1) - std::pow(-2.5, d + 1)) / (d + 1);
      CHECK(std::abs(w[set] - 5.0) <= 1.0e-14);
      CHECK(std::abs(f[set] - exact) <= 1.0e-12 * std::abs(std::pow(2.5, d + 1)));
    }
  }
}

namespace
{
// A closed square wall of half-width a in the section frame as the builder draws it
// (sections2d drive.perimeter_xy: counterclockwise from (-a, -a)), its knots at perimeter
// coordinates `s` (ascending in [0, 8a)), each knot's group: `contacts` = (s0, s1, group).
struct SectionWall
{
  std::vector<double> xy;
  std::vector<int> group;
};
std::array<double, 2> PerimeterPoint(double a, double s)
{
  s = std::fmod(s, 8.0 * a);
  if (s < 2.0 * a)
  {
    return {-a + s, -a};
  }
  if (s < 4.0 * a)
  {
    return {a, -a + (s - 2.0 * a)};
  }
  if (s < 6.0 * a)
  {
    return {a - (s - 4.0 * a), a};
  }
  return {-a, a - (s - 6.0 * a)};
}
SectionWall SquareWall(double a, int per_side,
                       const std::vector<std::array<double, 3>> &contacts)
{
  std::set<double> s;
  for (int k = 0; k < 4 * per_side; k++)
  {
    s.insert(2.0 * a * k / per_side);
  }
  for (const auto &c : contacts)
  {
    s.insert(c[0]);
    s.insert(c[1]);
  }
  SectionWall w;
  for (const double x : s)
  {
    const auto p = PerimeterPoint(a, x);
    w.xy.insert(w.xy.end(), p.begin(), p.end());
    int g = -1;
    for (const auto &c : contacts)
    {
      g = (x >= c[0] && x <= c[1]) ? static_cast<int>(c[2]) : g;
    }
    w.group.push_back(g);
  }
  return w;
}
}  // namespace

TEST_CASE("IdentificationV2 stations: a section wall's sub-segments and seeds",
          "[identificationv2][Serial]")
{
  // a = 3 um, 6 knots a side; the own film on the right side (y in [0, 0.1]: s in [9, 9.1],
  // group 1) and a ground film on the left side (s in [20.9, 21], group 0). Breaks: the 4
  // corners and the 4 ends of the 2 contact runs: 8 sub-segments, each straight, t from 0
  // to 1 ascending, its inward normal toward the square's inside.
  const double a = 3.0;
  const auto w = SquareWall(a, 6, {{9.0, 9.1, 1.0}, {20.9, 21.0, 0.0}});
  const auto subs = WallSubSegments(w.xy, w.group);
  REQUIRE(subs.size() == 8);
  const std::size_t n = w.group.size();
  std::size_t total = 0;
  for (const auto &s : subs)
  {
    total += s.segments;
    REQUIRE(s.t.size() == s.segments + 1);
    CHECK(s.t.front() == 0.0);
    CHECK(s.t.back() == 1.0);
    for (std::size_t j = 1; j < s.t.size(); j++)
    {
      CHECK(s.t[j] > s.t[j - 1]);
    }
    const std::size_t first = s.first, last = (s.first + s.segments) % n;
    const double mx = 0.5 * (w.xy[2 * first] + w.xy[2 * last]),
                 my = 0.5 * (w.xy[2 * first + 1] + w.xy[2 * last + 1]);
    CHECK(s.inward[0] * (0.0 - mx) + s.inward[1] * (0.0 - my) > 0.0);
    CHECK(std::abs(std::hypot(s.inward[0], s.inward[1]) - 1.0) <= 1.0e-15);
  }
  CHECK(total == n);
  // The placement (design note 7.3): a station at (5, 2, 0.5) with tangent +x, the metal on
  // its left (n = +y), s_z = -1 (a mirrored substrate side): the knot (x, y) goes to (5, 2
  // + x, 0.5 - y) x 2 (the length scale).
  Station st;
  st.point = {5.0, 2.0, 0.5};
  st.tangent = {1.0, 0.0, 0.0};
  const auto f = FrameOfStation(st, 1, -1);
  const double knot[2] = {1.5, -0.25};
  CHECK(PlacedKnot(f, knot, 2.0) == std::array<double, 3>{10.0, 7.0, 1.5});
  CHECK(FrameOfStation(st, -1, 1).normal == std::array<double, 3>{-0.0, -1.0, 0.0});
  CHECK_THROWS(FrameOfStation(st, 0, 1));
  const auto seeds = SubSegmentSeeds({0, 0, 0}, {4, 0, 0}, {0, 1, 0}, 0.5);
  CHECK(seeds[0] == std::array<double, 3>{1.0, 1.0, 0.0});
  CHECK(seeds[1] == std::array<double, 3>{3.0, 1.0, 0.0});
  // A wall with a zero-length segment or under three knots is refused.
  CHECK_THROWS(WallSubSegments(std::vector<double>{0, 0, 1, 0}, std::vector<int>{-1, -1}));
  CHECK_THROWS(WallSubSegments(std::vector<double>{0, 0, 1, 0, 1, 0, 0, 1},
                               std::vector<int>{-1, -1, -1, -1}));
}

TEST_CASE(
    "IdentificationV2 stations: the exact clip of a sub-segment by two cells of a face",
    "[identificationv2][Serial]")
{
  // Two tetrahedra sharing the face {(0,0,0), (8,0,0), (0,8,0)} (z = 0) on the lattice; a
  // segment from (1, 1, -4) to (1, 1, 4) crosses it at t = 1/2: the lower cell holds [t,
  // ...] up to its own top, the upper from the same t: THE SAME BITS; a segment in the
  // shared face's plane is held by exactly one of them (the perturbed sign along the
  // frame).
  const Lattice3 a = {0, 0, 0}, b = {8, 0, 0}, c = {0, 8, 0}, up = {0, 0, 8},
                 dn = {0, 0, -8};
  const LatticeCell lower =
      LatticeCellOf({a, b, c, dn}, {nullptr, nullptr, nullptr, nullptr});
  const LatticeCell upper =
      LatticeCellOf({a, b, c, up}, {nullptr, nullptr, nullptr, nullptr});
  const Lattice3 q0 = {1, 1, -4}, q1 = {1, 1, 4};
  const std::array<Lattice3, 3> frame = {Lattice3{0, 0, 1}, Lattice3{1, 0, 0},
                                         Lattice3{0, 1, 0}};
  const auto lo = ClipSegment(lower, q0, q1, frame), hi = ClipSegment(upper, q0, q1, frame);
  REQUIRE(lo.held);
  REQUIRE(hi.held);
  CHECK(lo.t1 == hi.t0);
  CHECK(lo.t1 == 0.5);
  CHECK(lo.t0 == 0.0);  // (1, 1, -4) lies inside the lower cell: no cut there
  CHECK(hi.t1 == 1.0);  // nor (1, 1, 4) in the upper
  // In the plane z = 0: the frame's +z decides for the upper cell, -z for the lower.
  const Lattice3 f0 = {1, 1, 0}, f1 = {5, 1, 0};
  CHECK(ClipSegment(upper, f0, f1, frame).held);
  CHECK(!ClipSegment(lower, f0, f1, frame).held);
  const std::array<Lattice3, 3> down = {Lattice3{0, 0, -1}, Lattice3{1, 0, 0},
                                        Lattice3{0, 1, 0}};
  CHECK(!ClipSegment(upper, f0, f1, down).held);
  CHECK(ClipSegment(lower, f0, f1, down).held);
  // A segment that only touches the cell at an end point is held by none.
  CHECK(!ClipSegment(upper, Lattice3{1, 1, -4}, Lattice3{1, 1, 0}, frame).held);
  // A degenerate cell (four coplanar corners) holds nothing.
  const LatticeCell flat =
      LatticeCellOf({a, b, c, Lattice3{8, 8, 0}}, {nullptr, nullptr, nullptr, nullptr});
  CHECK(!ClipSegment(flat, f0, f1, frame).held);
}

TEST_CASE("IdentificationV2 stations: the per-piece form is exact for a degree-p trace",
          "[identificationv2][Serial]")
{
  // A sub-segment of 6 um with knots at t = 0, 0.2, 0.5, 1 (three wall segments) and two
  // pieces [0, 0.35], [0.35, 1]; g(t) = a degree-p polynomial: the load against its closed
  // form (the exact integrals of the hats times g, by an 8-point rule a segment) to 1e-14;
  // the p + 1 parameters lie strictly inside the piece; the interpolant reproduces g.
  WallSubSegment sub;
  sub.first = 3;
  sub.segments = 3;
  sub.t = {0.0, 0.2, 0.5, 1.0};
  const std::size_t knots = 5;
  const double length = 6.0;
  for (int p = 1; p <= 5; p++)
  {
    const auto g = [p](double t) { return std::pow(t - 0.3, p) + 0.5 * t - 2.0; };
    std::vector<PieceValues> pieces;
    for (const auto &[t0, t1] : {std::pair{0.0, 0.35}, std::pair{0.35, 1.0}})
    {
      PieceValues v{t0, t1, {}};
      for (const double t : PieceParameters(t0, t1, p))
      {
        CHECK((t > t0 && t < t1));
        v.values.push_back(g(t));
      }
      CHECK(std::abs(InterpolatePiece(v.values, t0, t1, 0.9 * t0 + 0.1 * t1) -
                     g(0.9 * t0 + 0.1 * t1)) <= 1.0e-14);
      pieces.push_back(v);
    }
    std::vector<double> b(knots, 0.0), want(knots, 0.0);
    AddSubSegmentLoad(sub, knots, length, pieces, p, b);
    const auto rule = GaussLegendre(8);
    for (std::size_t j = 0; j < 3; j++)
    {
      const double ta = sub.t[j], tb = sub.t[j + 1], mid = 0.5 * (ta + tb),
                   half = 0.5 * (tb - ta);
      for (std::size_t q = 0; q < rule.x.size(); q++)
      {
        const double t = mid + half * rule.x[q], lam = (t - ta) / (tb - ta);
        want[(3 + j) % knots] += half * rule.w[q] * length * g(t) * (1.0 - lam);
        want[(4 + j) % knots] += half * rule.w[q] * length * g(t) * lam;
      }
    }
    for (std::size_t k = 0; k < knots; k++)
    {
      CHECK(std::abs(b[k] - want[k]) <= 1.0e-14 * 6.0);
    }
    CHECK(UncoveredFraction(pieces) <= 1.0e-16);
  }
  // A gap of 0.1 between pieces is uncovered; overlapping pieces count once.
  const std::vector<PieceValues> gap = {{0.0, 0.4, {}}, {0.5, 1.0, {}}},
                                 overlap = {{0.0, 0.6, {}}, {0.5, 1.0, {}}};
  CHECK(std::abs(UncoveredFraction(gap) - 0.1) <= 1.0e-15);
  CHECK(UncoveredFraction(overlap) == 0.0);
}
