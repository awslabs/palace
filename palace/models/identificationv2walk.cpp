// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The arithmetic on data of the ruled projection form (design note 19.8): compiled with
// floating-point contraction off (palace/CMakeLists.txt), so that every rank and the
// offline reference round every product and sum alike; the exact test is in integers.

#include "identificationv2walk.hpp"

#include <algorithm>
#include <cmath>
#include "models/identificationv2maxwell.hpp"

namespace palace::identv2
{

namespace
{

__extension__ typedef __int128 Wide;

Point3 Sub(const Point3 &x, const Point3 &y)
{
  return {x[0] - y[0], x[1] - y[1], x[2] - y[2]};
}

Point3 Cross(const Point3 &x, const Point3 &y)
{
  return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}

double Norm(const Point3 &x)
{
  return std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
}

// N = (b - a) x (c - a) on the lattice. A face's vertices lie in the box ([0, 2^40] a
// coordinate): its differences are below 2^41 and N's components below 2^82, so N . (p - a)
// for |p| below kLatticeReach stays below 2^125 and N . v for a frame vector below 2^114.
std::array<Wide, 3> LatticeNormal(const Lattice3 &a, const Lattice3 &b, const Lattice3 &c)
{
  const Wide u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const Wide w[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
  return {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
}

int SignOf(Wide s)
{
  return (s > 0) - (s < 0);
}

}  // namespace

const std::array<RulePoint, kRulePoints> &TriangleRule()
{
  static const std::array<RulePoint, kRulePoints> rule = []
  {
    const double c = 1.0 / 3.0, b = 0.5 * (1.0 - kRuleOrbitB),
                 a = 0.5 * (1.0 - kRuleOrbitA);
    std::array<RulePoint, kRulePoints> r;
    r[0] = {{c, c, c}, kRuleWeightCentroid};
    for (int j = 0; j < 3; j++)
    {
      const int k = 2 - j;  // the orbit point at vertex 2, 1, 0
      r[1 + j] = {{b, b, b}, kRuleWeightB};
      r[1 + j].barycentric[k] = kRuleOrbitB;
      r[4 + j] = {{a, a, a}, kRuleWeightA};
      r[4 + j].barycentric[k] = kRuleOrbitA;
    }
    return r;
  }();
  return rule;
}

TriangleFrame FrameOf(const PlacedTriangle &triangle)
{
  const auto &v = triangle.vertex;
  const Point3 u = Sub(v[1], v[0]), w = Sub(v[2], v[0]), c = Cross(u, w);
  const double twice = Norm(c), edge = Norm(u);
  TriangleFrame frame;
  frame.area = 0.5 * twice;
  for (int d = 0; d < 3; d++)
  {
    frame.normal[d] = triangle.orientation * (c[d] / twice);
    frame.e1[d] = u[d] / edge;
  }
  frame.e2 = Cross(frame.normal, frame.e1);
  return frame;
}

std::array<Point3, kRulePoints> RulePointsOf(const PlacedTriangle &triangle)
{
  const auto &v = triangle.vertex;
  std::array<Point3, kRulePoints> x;
  for (int q = 0; q < kRulePoints; q++)
  {
    const auto &l = TriangleRule()[q].barycentric;
    for (int d = 0; d < 3; d++)
    {
      x[q][d] = (l[0] * v[0][d] + l[1] * v[1][d]) + l[2] * v[2][d];
    }
  }
  return x;
}

Point3 DecisionPoint(const Point3 &x, const Point3 &normal, double tau)
{
  const double shift = 2.0 * tau;
  return {x[0] + shift * normal[0], x[1] + shift * normal[1], x[2] + shift * normal[2]};
}

Lattice LatticeOfBox(const Point3 &low, const Point3 &high)
{
  const double extent =
      std::max({high[0] - low[0], high[1] - low[1], high[2] - low[2], 0.0});
  Lattice lattice;
  lattice.low = low;
  lattice.unit = (extent > 0.0) ? std::ldexp(extent, -kLatticeBits) : 1.0;
  return lattice;
}

namespace
{

// The nearest integer, clipped to +/- 2^62 (far beyond kLatticeReach; NaN to the bound).
std::int64_t LatticeRound(double s)
{
  constexpr double bound = 4611686018427387904.0;  // 2^62
  return (s > -bound && s < bound)
             ? std::llround(s)
             : ((s < 0.0) ? -(std::int64_t(1) << 62) : (std::int64_t(1) << 62));
}

}  // namespace

Lattice3 Lattice::Quantise(const Point3 &x) const
{
  return {LatticeRound((x[0] - low[0]) / unit), LatticeRound((x[1] - low[1]) / unit),
          LatticeRound((x[2] - low[2]) / unit)};
}

Lattice3 QuantiseDirection(const Point3 &v)
{
  return {LatticeRound(std::ldexp(v[0], kFrameBits)),
          LatticeRound(std::ldexp(v[1], kFrameBits)),
          LatticeRound(std::ldexp(v[2], kFrameBits))};
}

int OrientationSign(const Lattice3 &a, const Lattice3 &b, const Lattice3 &c,
                    const Lattice3 &p)
{
  const auto N = LatticeNormal(a, b, c);
  return SignOf(N[0] * Wide(p[0] - a[0]) + N[1] * Wide(p[1] - a[1]) +
                N[2] * Wide(p[2] - a[2]));
}

int PerturbedSign(const Lattice3 &a, const Lattice3 &b, const Lattice3 &c,
                  const std::array<Lattice3, 3> &frame)
{
  const auto N = LatticeNormal(a, b, c);
  for (const auto &v : frame)
  {
    if (const int s = SignOf(N[0] * Wide(v[0]) + N[1] * Wide(v[1]) + N[2] * Wide(v[2])))
    {
      return s;
    }
  }
  return 0;
}

int DecidedSign(const Lattice3 &a, const Lattice3 &b, const Lattice3 &c, const Lattice3 &p,
                const std::array<Lattice3, 3> &frame)
{
  const int s = OrientationSign(a, b, c, p);
  return (s != 0) ? s : PerturbedSign(a, b, c, frame);
}

LatticeFace CanonicalFace(LatticeFace face)
{
  std::sort(face.begin(), face.end());
  return face;
}

LatticeCell LatticeCellOf(const std::array<Lattice3, 4> &corner,
                          const std::array<const LatticeFace *, 4> &master)
{
  LatticeCell cell;
  for (int k = 0; k < 4; k++)
  {
    cell.face[k] =
        CanonicalFace(master[k] ? *master[k]
                                : LatticeFace{corner[(k + 1) % 4], corner[(k + 2) % 4],
                                              corner[(k + 3) % 4]});
    const auto &f = cell.face[k];
    cell.inside[k] = OrientationSign(f[0], f[1], f[2], corner[k]);
    cell.degenerate = cell.degenerate || cell.inside[k] == 0;
  }
  return cell;
}

int FacesBeyond(const LatticeCell &cell, const Lattice3 &y,
                const std::array<Lattice3, 3> &frame)
{
  const auto far = [](std::int64_t s) { return s > kLatticeReach || s < -kLatticeReach; };
  if (cell.degenerate || std::any_of(y.begin(), y.end(), far))
  {
    return 0xF;
  }
  int beyond = 0;
  for (int k = 0; k < 4; k++)
  {
    const auto &f = cell.face[k];
    if (DecidedSign(f[0], f[1], f[2], y, frame) != cell.inside[k])
    {
      beyond |= 1 << k;
    }
  }
  return beyond;
}

bool TriangleMeetsBox(const std::array<Point3, 3> &triangle, const Point3 &low,
                      const Point3 &high, double margin)
{
  Point3 centre, half;
  for (int d = 0; d < 3; d++)
  {
    centre[d] = 0.5 * (low[d] + high[d]);
    half[d] = 0.5 * (high[d] - low[d]) + margin;
  }
  const std::array<Point3, 3> v = {Sub(triangle[0], centre), Sub(triangle[1], centre),
                                   Sub(triangle[2], centre)};
  const std::array<Point3, 3> edge = {Sub(v[1], v[0]), Sub(v[2], v[1]), Sub(v[0], v[2])};
  const auto Separated = [&](const Point3 &a)
  {
    double p[3];
    for (int k = 0; k < 3; k++)
    {
      p[k] = a[0] * v[k][0] + a[1] * v[k][1] + a[2] * v[k][2];
    }
    const double r =
        half[0] * std::abs(a[0]) + half[1] * std::abs(a[1]) + half[2] * std::abs(a[2]);
    return std::min({p[0], p[1], p[2]}) > r || std::max({p[0], p[1], p[2]}) < -r;
  };
  for (int i = 0; i < 3; i++)
  {
    Point3 axis = {0.0, 0.0, 0.0};
    axis[i] = 1.0;
    if (Separated(axis) || Separated(Cross(axis, edge[0])) ||
        Separated(Cross(axis, edge[1])) || Separated(Cross(axis, edge[2])))
    {
      return false;
    }
  }
  return !Separated(Cross(edge[0], edge[1]));
}

void AddPointLoad(int q, double area, double value, std::span<double, 3> load)
{
  const auto &point = TriangleRule()[q];
  const double wg = (point.weight * area) * value;
  for (int k = 0; k < 3; k++)
  {
    load[k] += wg * point.barycentric[k];
  }
}

std::vector<double> AssembleWallLoad(std::span<const int> triangles,
                                     std::span<const double> loads, std::size_t vertices)
{
  std::vector<double> b(vertices, 0.0);
  for (std::size_t i = 0; i < triangles.size(); i++)
  {
    b[triangles[i]] += loads[i];
  }
  return b;
}

double HeldWeight(const WalkedTriangle &triangle)
{
  const int counted = triangle.held | triangle.extended | triangle.mirrored;
  double weight = 0.0;
  for (int q = 0; q < kRulePoints; q++)
  {
    if (counted & (1 << q))
    {
      weight += TriangleRule()[q].weight * triangle.area;
    }
  }
  return weight;
}

}  // namespace palace::identv2
