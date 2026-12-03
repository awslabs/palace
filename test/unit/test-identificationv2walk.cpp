// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE RULED PROJECTION FORM (package P7, commit p7-4b; design note 19.4, 19.8, 19.9;
// rulings P7-R11, P7-R12): the 7-point rule a stored triangle, the exact test of a rule
// point's cell (the lattice, the orientation, the perturbation: exactly one cell a point,
// the + side of the stored normal), the contraction canary; then the walk through a device
// mesh (T-QUAD (q1)-(q5), T-RANK (c) and the mirror at a Natural truncation plane).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2walk.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// The integral of l0^a l1^b l2^c over a triangle over its area: 2 a! b! c! / (a + b + c +
// 2)!.
double MonomialMean(int a, int b, int c)
{
  const auto F = [](int n) { return std::tgamma(n + 1.0); };
  return 2.0 * F(a) * F(b) * F(c) / F(a + b + c + 2);
}

double RuleMean(int a, int b, int c)
{
  double s = 0.0;
  for (const auto &p : TriangleRule())
  {
    const auto &l = p.barycentric;
    s += p.weight * std::pow(l[0], a) * std::pow(l[1], b) * std::pow(l[2], c);
  }
  return s;
}

}  // namespace

TEST_CASE("IdentificationV2 walk: the 7-point rule a stored triangle (P7-R11)",
          "[identificationv2][Serial]")
{
  // The Maxwell core's constants (P7M-R18), in drive3.py's order: the centroid, the b-orbit
  // at vertex 2, 1, 0, the a-orbit at vertex 2, 1, 0.
  const auto &rule = TriangleRule();
  CHECK(rule[0].weight == kRuleWeightCentroid);
  for (int j = 0; j < 3; j++)
  {
    CHECK(rule[1 + j].barycentric[2 - j] == kRuleOrbitB);
    CHECK(rule[4 + j].barycentric[2 - j] == kRuleOrbitA);
    CHECK(rule[1 + j].weight == kRuleWeightB);
    CHECK(rule[4 + j].weight == kRuleWeightA);
    CHECK(rule[1 + j].barycentric[(3 - j) % 3] == 0.5 * (1.0 - kRuleOrbitB));
  }
  // Degree 5 exactly (every monomial to 1e-15), not degree 6.
  double worst5 = 0.0, worst6 = 0.0;
  for (int a = 0; a <= 6; a++)
  {
    for (int b = 0; a + b <= 6; b++)
    {
      for (int c = 0; a + b + c <= 6; c++)
      {
        const double e = std::abs(RuleMean(a, b, c) - MonomialMean(a, b, c));
        double &worst = (a + b + c <= 5) ? worst5 : worst6;
        worst = std::max(worst, e);
      }
    }
  }
  CHECK(worst5 <= 1.0e-15);
  CHECK(worst6 >= 1.0e-6);
}

TEST_CASE("IdentificationV2 walk: a placed triangle's frame and decision points",
          "[identificationv2][Serial]")
{
  PlacedTriangle t;
  t.vertex = {Point3{1.0, 2.0, 3.0}, Point3{4.0, 2.0, 3.0}, Point3{1.0, 6.0, 3.0}};
  auto frame = FrameOf(t);
  CHECK(frame.area == 6.0);
  CHECK(frame.normal == Point3{0.0, 0.0, 1.0});
  CHECK(frame.e1 == Point3{1.0, 0.0, 0.0});
  CHECK(frame.e2 == Point3{0.0, 1.0, 0.0});
  t.orientation = -1;  // a placement with a reflection: the stored normal flips
  frame = FrameOf(t);
  CHECK(frame.normal == Point3{-0.0, -0.0, -1.0});
  CHECK(frame.e2 == Point3{0.0, -1.0, 0.0});
  const auto x = RulePointsOf(t);
  CHECK(std::abs(x[0][0] - 2.0) <= 1.0e-15);
  CHECK(std::abs(x[0][1] - 10.0 / 3.0) <= 1.0e-15);
  const double B = kRuleOrbitB, b = 0.5 * (1.0 - B);
  CHECK(x[1][1] == (b * 2.0 + b * 2.0) + B * 6.0);  // the b-orbit point at vertex 2
  CHECK(DecisionPoint(x[0], frame.normal, 0.25)[2] == 2.5);
}

TEST_CASE("IdentificationV2 walk: the lattice of the exact test",
          "[identificationv2][Serial]")
{
  const auto lattice = LatticeOfBox({-30.0, -30.0, -10.0}, {30.0, 30.0, 10.0});
  CHECK(lattice.unit == std::ldexp(60.0, -40));
  CHECK(lattice.Quantise({-30.0, -30.0, -10.0}) == Lattice3{0, 0, 0});
  CHECK(lattice.Quantise({30.0, 30.0, 10.0}) == Lattice3{std::int64_t(1) << 40,
                                                         std::int64_t(1) << 40,
                                                         (std::int64_t(1) << 40) / 3});
  CHECK(lattice.Quantise({0.0, 0.0, 0.0})[0] == std::int64_t(1) << 39);
  CHECK(QuantiseDirection({1.0, -1.0, 0.5}) ==
        Lattice3{std::int64_t(1) << 30, -(std::int64_t(1) << 30), std::int64_t(1) << 29});
  // Far points are clipped, never wrapped.
  CHECK(lattice.Quantise({1.0e300, -1.0e300, NAN})[1] == -(std::int64_t(1) << 62));
}

TEST_CASE("IdentificationV2 walk: the exact orientation and its perturbation",
          "[identificationv2][Serial]")
{
  // Near 2^40 a binary64 determinant of these differences rounds; the integers do not.
  const std::int64_t M = std::int64_t(1) << 40;
  const Lattice3 a = {0, 0, 0}, b = {M, 1, 0}, c = {M - 1, 0, M};
  const Lattice3 on = {2 * M - 1, 1, M};  // b + c - a: in the plane
  CHECK(OrientationSign(a, b, c, on) == 0);
  // N = (M, -M^2, 1 - M): one lattice unit off the plane along y or z is decided.
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 2, M}) == -1);
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 0, M}) == 1);
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 1, M + 1}) == -1);
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 1, M - 1}) == 1);
  // In the plane z = 0 (N along z): the perturbation reads n, then e1, then e2.
  const Lattice3 f0 = {0, 0, 0}, f1 = {4, 0, 0}, f2 = {0, 4, 0}, in = {1, 1, 0};
  const Lattice3 up = {0, 0, 1 << 30}, x = {1 << 30, 0, 0}, y = {0, 1 << 30, 0};
  CHECK(DecidedSign(f0, f1, f2, in, {up, x, y}) == 1);
  CHECK(DecidedSign(f0, f1, f2, in, {Lattice3{0, 0, -1}, x, y}) == -1);
  CHECK(DecidedSign(f0, f1, f2, in, {x, y, up}) == 1);  // n and e1 in the plane: e2 decides
  CHECK(DecidedSign(f0, f1, f2, {1, 1, -1}, {up, x, y}) == -1);  // off the plane: no tie
  CHECK(PerturbedSign(f0, f1, f1, {up, x, y}) == 0);             // a degenerate face
}

namespace
{

// The Kuhn split of an n^3 block of cubes of side s lattice units (6 tetrahedra a cube
// along its main diagonal, conforming across cubes), with each cell's corner sum (4 x
// centroid).
std::vector<std::pair<LatticeCell, Lattice3>> KuhnCells(int n, std::int64_t s)
{
  std::vector<std::pair<LatticeCell, Lattice3>> cells;
  const std::array<std::array<int, 3>, 6> order = {
      {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}};
  for (int i = 0; i < n * n * n; i++)
  {
    for (const auto &pi : order)
    {
      std::array<Lattice3, 4> corner;
      corner[0] = {s * (i % n), s * (i / n % n), s * (i / (n * n))};
      for (int k = 0; k < 3; k++)
      {
        corner[k + 1] = corner[k];
        corner[k + 1][pi[k]] += s;
      }
      Lattice3 sum = {0, 0, 0};
      for (const auto &v : corner)
      {
        for (int d = 0; d < 3; d++)
        {
          sum[d] += v[d];
        }
      }
      cells.emplace_back(LatticeCellOf(corner, {nullptr, nullptr, nullptr, nullptr}), sum);
    }
  }
  return cells;
}

}  // namespace

TEST_CASE("IdentificationV2 walk: exactly one cell a point, ties on a lattice (P7-R12)",
          "[identificationv2][Serial]")
{
  // Design note 19.8 (2), (3); T-QUAD (q4) on data: points on vertices, edges (axis, face
  // diagonal, cube diagonal), faces (the cube's and the split's) and inside, against
  // axis-aligned and random frames: exactly one cell holds each; a point in a face plane
  // goes to the + side of n.
  const std::int64_t s = std::int64_t(1) << 20, h = s / 2, f = s / 4;
  const auto cells = KuhnCells(3, s);
  const std::vector<Lattice3> points = {{s, s, s},
                                        {2 * s, s, 2 * s},
                                        {s + h, s, s},
                                        {s + h, s + h, s},
                                        {s + h, s + h, s + h},
                                        {s + f, s + h, s},
                                        {s + h, s + h, s + f},
                                        {s + 3, s + 5, s + 7}};
  std::vector<std::array<Lattice3, 3>> frames;
  const auto Q = [](const Point3 &v) { return QuantiseDirection(v); };
  for (int d = 0; d < 3; d++)
  {
    for (const double sign : {1.0, -1.0})
    {
      Point3 n = {0.0, 0.0, 0.0}, e1 = {0.0, 0.0, 0.0}, e2 = {0.0, 0.0, 0.0};
      n[d] = sign;
      e1[(d + 1) % 3] = 1.0;
      e2[(d + 2) % 3] = sign;
      frames.push_back({Q(n), Q(e1), Q(e2)});
    }
  }
  std::mt19937 rng(20261203);
  std::normal_distribution<double> g;
  for (int r = 0; r < 24; r++)
  {
    PlacedTriangle t;
    t.vertex = {Point3{0.0, 0.0, 0.0}, Point3{g(rng), g(rng), g(rng)},
                Point3{g(rng), g(rng), g(rng)}};
    const auto frame = FrameOf(t);
    frames.push_back({Q(frame.normal), Q(frame.e1), Q(frame.e2)});
  }
  for (const auto &y : points)
  {
    for (const auto &frame : frames)
    {
      int holders = 0;
      for (const auto &[cell, sum] : cells)
      {
        holders += (FacesBeyond(cell, y, frame) == 0);
      }
      CAPTURE(y[0], y[1], y[2], frame[0][0], frame[0][1], frame[0][2]);
      CHECK(holders == 1);
    }
  }
  // The + side of the stored normal: a point in the cube face z = s, and one in the split's
  // face x = y, each with n one way and the other.
  const auto Holder = [&](const Lattice3 &y, const std::array<Lattice3, 3> &frame)
  {
    std::vector<Lattice3> sums;
    for (const auto &[cell, sum] : cells)
    {
      if (FacesBeyond(cell, y, frame) == 0)
      {
        sums.push_back(sum);
      }
    }
    REQUIRE(sums.size() == 1);
    return sums[0];
  };
  CHECK(Holder({s + f, s + h, s}, frames[4])[2] > 4 * s);  // n = +z
  CHECK(Holder({s + f, s + h, s}, frames[5])[2] < 4 * s);  // n = -z
  const double r = std::sqrt(0.5);
  for (const double sign : {1.0, -1.0})
  {
    const Point3 n = {sign * r, -sign * r, 0.0}, e1 = {0.0, 0.0, 1.0},
                 e2 = {-sign * r, -sign * r, 0.0};
    const auto sum = Holder({s + h, s + h, s + f}, {Q(n), Q(e1), Q(e2)});
    CHECK((sign > 0) == (sum[0] > sum[1]));
  }
}

TEST_CASE("IdentificationV2 walk: the contraction canary of the rule's arithmetic",
          "[identificationv2][Serial]")
{
  // The decision point y = x + (2 tau) n with every product and sum rounded (the unit is
  // compiled with contraction off): for inputs where a fused multiply-add rounds otherwise,
  // the unit's bits are the unfused ones. A contracted build of the unit fails here.
  std::mt19937_64 rng(1128);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  int found = 0;
  for (int i = 0; i < 1000 && found < 8; i++)
  {
    const Point3 x = {u(rng), u(rng), u(rng)}, n = {u(rng), u(rng), u(rng)};
    const double tau = 0.37 * std::abs(u(rng)) + 0.01, shift = 2.0 * tau;
    volatile double product = shift * n[0];
    const double unfused = x[0] + product;
    if (std::fma(shift, n[0], x[0]) == unfused)
    {
      continue;
    }
    found++;
    CHECK(DecisionPoint(x, n, tau)[0] == unfused);
  }
  CHECK(found == 8);
}

TEST_CASE("IdentificationV2 walk: a triangle against a cell's box",
          "[identificationv2][Serial]")
{
  // A thin diagonal triangle whose bounding box holds the unit box but which passes it by.
  const std::array<Point3, 3> t = {Point3{3.2, -1.0, 0.5}, Point3{-1.0, 3.2, 0.5},
                                   Point3{3.2, -1.0, 0.6}};
  CHECK(!TriangleMeetsBox(t, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.0));
  CHECK(TriangleMeetsBox(t, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.6));
  CHECK(TriangleMeetsBox(t, {0.0, 0.0, 0.0}, {1.5, 1.5, 1.0}, 0.0));
  const std::array<Point3, 3> above = {Point3{0.0, 0.0, 1.2}, Point3{1.0, 0.0, 1.2},
                                       Point3{0.0, 1.0, 1.2}};
  CHECK(!TriangleMeetsBox(above, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.1));
  CHECK(TriangleMeetsBox(above, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.25));
}

TEST_CASE("IdentificationV2 walk: the point loads and the wall load",
          "[identificationv2][Serial]")
{
  // g = 1: a triangle's loads are |T| / 3 at each vertex, so b = M 1 of the P1 mass
  // (two triangles of areas 0.5 and 2 sharing the vertices 1 and 2).
  const std::vector<int> triangles = {0, 1, 2, 2, 1, 3};
  const double area[2] = {0.5, 2.0};
  std::vector<double> loads(6, 0.0);
  for (int t = 0; t < 2; t++)
  {
    for (int q = 0; q < kRulePoints; q++)
    {
      AddPointLoad(q, area[t], 1.0, std::span<double, 3>(loads.data() + 3 * t, 3));
    }
  }
  const auto b = AssembleWallLoad(triangles, loads, 4);
  const double expected[4] = {0.5 / 3, 2.5 / 3, 2.5 / 3, 2.0 / 3};
  for (int i = 0; i < 4; i++)
  {
    CHECK(std::abs(b[i] - expected[i]) <= 1.0e-15);
  }
}
