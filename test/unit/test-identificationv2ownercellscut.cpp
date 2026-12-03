// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P4, commit 2a: the exact leaf cut at ONE site and the piece
// rules (design note version 7, 4.3 (i), (i'), (ii), 4.4, 3.5 (c1); C6, C7, C21, C27, C29;
// 10.2, 10.3). The known answers: closed-form areas (a strip, a disk, a quarter and half
// disk, a square capped by a disk, L1's face in an owner wall: TIE-AREA pi R^2 / 2 to the +
// side), polynomial densities integrated exactly (the triangle rule, the arcs to 6.2e-15 of
// the integral on 800 random arcs of 0.01 rad to pi and densities of degree 4 to 10: 4.4's
// measurement), each against an independent rule.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <random>
#include <span>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellscut.hpp"

using namespace palace::identv2;
using namespace palace::identv2::owners;

namespace
{

constexpr double kPi = std::numbers::pi;

// A kept chain through 3D points, its xi summed piece by piece (the producer's numbers),
// metal on the left of each piece in its plane z = const.
KeptChain Chain(const std::vector<Point3> &p, bool closed)
{
  KeptChain c;
  c.closed = closed;
  c.x = p;
  c.xi.push_back(0.0);
  const std::size_t n = p.size(), m = closed ? n : n - 1;
  for (std::size_t k = 0; k < m; k++)
  {
    const auto &a = p[k], &b = p[(k + 1) % n];
    const double dx = b[0] - a[0], dy = b[1] - a[1], dz = b[2] - a[2];
    const double L = std::sqrt(dx * dx + dy * dy + dz * dz), h = std::hypot(dx, dy);
    (k + 1 < n) ? c.xi.push_back(c.xi.back() + L) : void(c.length = c.xi.back() + L);
    c.n_metal.push_back({-dy / h, dx / h, 0.0});
  }
  c.length = closed ? c.length : c.xi.back();
  return c;
}

// The owners' geometry of planted chains and owners (owner k = the k-th record's canonical
// index is read through Index): R and delta = tau_id at X (C3).
struct Layout
{
  OwnerGeometry g;
  CanonicalOrder order;
  std::int32_t Index(std::size_t row) const { return order.index[row]; }
};

Layout Build(const std::vector<KeptChain> &chains, const std::vector<OwnerRecord> &owners,
             double R, double X)
{
  Layout b;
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
  b.g.R = R;
  b.g.delta = FilterTolerance(X, R);
  return b;
}

OwnerRecord Owner(std::int64_t id, std::vector<Span> spans)
{
  return {Tier::kCornerMember, std::move(spans), false, id, {}};
}

std::vector<std::int32_t> AllSegments(const OwnerGeometry &g)
{
  std::vector<std::int32_t> s(g.segments.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    s[i] = static_cast<std::int32_t>(i);
  }
  return s;
}

// A Gauss-Legendre rule of n points on [0, 1], weights summing to 1 (MFEM's).
std::vector<std::array<double, 2>> Gauss(int n)
{
  std::vector<std::array<double, 2>> out;
  const mfem::IntegrationRule &g = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2 * n - 1);
  for (int i = 0; i < g.GetNPoints(); i++)
  {
    out.push_back({g.IntPoint(i).x, g.IntPoint(i).weight});
  }
  return out;
}

// The piece rules of degree D as the mesh unit fills them (NOTES W10): MFEM's triangle rule
// of order D and its Gauss-Legendre rules of RadialPoints(D) and ArcPoints(D) points.
PieceRules MfemRules(int D)
{
  PieceRules r;
  const mfem::IntegrationRule &t = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, D);
  for (int i = 0; i < t.GetNPoints(); i++)
  {
    r.triangle.push_back({t.IntPoint(i).x, t.IntPoint(i).y, t.IntPoint(i).weight});
  }
  r.radial = Gauss(RadialPoints(D));
  r.arc = Gauss(ArcPoints(D));
  return r;
}

// A positive density of degree D: the product of the D factors 1 + a_k . (x - x0) / s, each
// component of a_k in [-amp, amp] (amp <= 0.65: every factor positive within s of x0).
struct Density
{
  Point2 x0{};
  double s = 1.0;
  std::vector<Point2> a;
  double operator()(const Point2 &x) const
  {
    double v = 1.0;
    for (const auto &ak : a)
    {
      v *= 1.0 + (ak[0] * (x[0] - x0[0]) + ak[1] * (x[1] - x0[1])) / s;
    }
    return v;
  }
};

Density RandomDensity(std::mt19937_64 &rng, int D, const Point2 &x0, double s,
                      double amp = 0.35)
{
  std::uniform_real_distribution<double> u(-amp, amp);
  Density f{x0, s, {}};
  for (int k = 0; k < D; k++)
  {
    f.a.push_back({u(rng), u(rng)});
  }
  return f;
}

double Integral(std::span<const Sample> samples, const Density &f)
{
  double s = 0.0;
  for (const auto &q : samples)
  {
    s += q.weight * f(q.x);
  }
  return s;
}

double Cross2(const Point2 &a, const Point2 &b, const Point2 &c)
{
  return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
}

// THE ORACLES (independent of the core's rules): a triangle by the collapsed Gauss product
// x = p0 + u ((1 - v) (p1 - p0) + v (p2 - p0)), Jacobian 2 |T| u (exact to degree 2n - 2).
double TriangleOracle(const Point2 &p0, const Point2 &p1, const Point2 &p2,
                      const Density &f, int n)
{
  const auto g = Gauss(n);
  const double J = Cross2(p0, p1, p2);
  double s = 0.0;
  for (const auto &[u, wu] : g)
  {
    for (const auto &[v, wv] : g)
    {
      const Point2 x{p0[0] + u * ((1.0 - v) * (p1[0] - p0[0]) + v * (p2[0] - p0[0])),
                     p0[1] + u * ((1.0 - v) * (p1[1] - p0[1]) + v * (p2[1] - p0[1]))};
      s += wu * wv * u * J * f(x);
    }
  }
  return s;
}

// A convex polygon by a fan from its LAST vertex (the core fans from its first).
double PolygonOracle(std::span<const Point2> P, const Density &f, int n)
{
  double s = 0.0;
  for (std::size_t i = 0; i + 2 < P.size(); i++)
  {
    s += TriangleOracle(P.back(), P[i], P[i + 1], f, n);
  }
  return s;
}

// A circular segment in chord coordinates: s = a sin(theta) along the chord (a = w sin
// beta), t from the chord to the arc over the height a^2 cos^2(theta) / (sqrt(w^2 - s^2) +
// w cos beta) (no cancellation on a thin segment; smooth in theta).
double SegmentOracle(const CircularSegment &cs, const Density &f, int n_theta, int n_t)
{
  const auto gth = Gauss(n_theta), gt = Gauss(n_t);
  const double a = cs.w * std::sin(cs.beta), cb = cs.w * std::cos(cs.beta);
  const Point2 m = cs.u_mid, tt{-m[1], m[0]}, M{cs.c[0] + cb * m[0], cs.c[1] + cb * m[1]};
  double sum = 0.0;
  for (const auto &[x, wx] : gth)
  {
    const double th = kPi * (x - 0.5), s = a * std::sin(th), ct = std::cos(th);
    const double h = a * a * ct * ct / (std::sqrt(cs.w * cs.w - s * s) + cb);
    for (const auto &[y, wy] : gt)
    {
      const double t = h * y;
      const Point2 q{M[0] + s * tt[0] + t * m[0], M[1] + s * tt[1] + t * m[1]};
      sum += kPi * wx * a * ct * h * wy * f(q);
    }
  }
  return sum;
}

// A sector of the circle (c, w) of half angle beta about the unit direction u, by converged
// rules (64 points in the angle psi from -beta to beta about u, 12 in r): the reference
// that 4.4's measurement of n_arc is read against (angles relative to u: an absolute angle
// would carry a round-off of 1e-15 rad, 4e-14 of a sector of 0.04 rad).
double SectorOracle(const Point2 &c, double w, const Point2 &u, double beta,
                    const Density &f)
{
  const auto gp = Gauss(64), gr = Gauss(12);
  double sum = 0.0;
  for (const auto &[x, wx] : gp)
  {
    const double psi = beta * (2.0 * x - 1.0), cp = std::cos(psi), sp = std::sin(psi);
    for (const auto &[y, wy] : gr)
    {
      const double r = w * y;
      const Point2 q{c[0] + r * (cp * u[0] - sp * u[1]),
                     c[1] + r * (cp * u[1] + sp * u[0])};
      sum += 2.0 * beta * wx * w * wy * r * f(q);
    }
  }
  return sum;
}

double RegionOracle(const ConvexRegion &r, const Density &f)
{
  double s = PolygonOracle(r.chord, f, 12);
  for (const auto &cs : r.circular)
  {
    s += SegmentOracle(cs, f, 64, 12);
  }
  return s;
}

double RegionIntegral(const ConvexRegion &r, const PieceRules &rules, const Density &f)
{
  std::vector<Sample> q;
  AppendRegionSamples(r, 1.0, rules, q);
  return Integral(q, f);
}

// A face's frame from its vertices in canonical order, and a leaf's vertices in it made
// counter-clockwise.
FaceFrame FrameOf(std::vector<Point3> v)
{
  std::sort(v.begin(), v.end());
  return MakeFaceFrame(v[0], v[1], v[2]);
}

std::vector<Point2> Leaf(const FaceFrame &f, const std::vector<Point3> &v)
{
  std::vector<Point2> p;
  for (const auto &x : v)
  {
    p.push_back(InFace(f, x));
  }
  double a = 0.0;
  for (std::size_t i = 0; i < p.size(); i++)
  {
    const auto &u = p[i], &w = p[(i + 1) % p.size()];
    a += u[0] * w[1] - u[1] * w[0];
  }
  if (a < 0.0)
  {
    std::reverse(p.begin(), p.end());
  }
  return p;
}

// The areas and integrals of a cut by bucket: [0] OUTSIDE, [k + 1] owner k; the TIE area
// apart (its owner's bucket holds it too).
struct Tally
{
  std::vector<double> area, energy;
  double tie = 0.0;
  std::int32_t tie_owner = -2, tie_other = -2;
};

Tally TallyCut(const LeafCut &cut, std::size_t n_owners, const PieceRules &rules,
               const Density &f)
{
  Tally t{std::vector<double>(n_owners + 1, 0.0), std::vector<double>(n_owners + 1, 0.0)};
  for (const auto &part : cut.parts)
  {
    std::vector<Sample> q;
    AppendRegionSamples(part.region, part.sign, rules, q);
    double a = 0.0;
    for (const auto &s : q)
    {
      a += s.weight;
    }
    t.area[part.owner + 1] += a;
    t.energy[part.owner + 1] += Integral(q, f);
    if (part.tie)
    {
      t.tie += a;
      t.tie_owner = part.owner;
      t.tie_other = part.tie_other;
    }
  }
  return t;
}

double Sum(const std::vector<double> &v)
{
  double s = 0.0;
  for (double x : v)
  {
    s += x;
  }
  return s;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 P4 2a: a polygon split by a line in one pass shares its cut points",
    "[identificationv2][Serial]")
{
  // C27: both sides from one pass; the crossing read from the edge's lexicographically
  // smaller end, so a rotated polygon and the reversed line give the same bits.
  const std::vector<Point2> P{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}};
  const std::vector<Point2> Q{{2.0, 2.0}, {0.0, 2.0}, {0.0, 0.0}, {2.0, 0.0}};
  const FaceLine L{{0.8, 0.6}, -1.3}, M{{-0.8, -0.6}, 1.3};
  const auto a = SplitPolygon(P, L), b = SplitPolygon(Q, L), c = SplitPolygon(P, M);
  auto area = [](const std::vector<Point2> &p)
  {
    double s = 0.0;
    for (std::size_t i = 0; i < p.size(); i++)
    {
      s += p[i][0] * p[(i + 1) % p.size()][1] - p[i][1] * p[(i + 1) % p.size()][0];
    }
    return 0.5 * s;
  };
  CHECK(std::fabs(area(a.plus) + area(a.minus) - 4.0) <= 1e-15);
  auto cuts = [&P](const std::vector<Point2> &p)
  {
    std::vector<Point2> x;
    for (const auto &q : p)
    {
      (std::find(P.begin(), P.end(), q) == P.end()) ? x.push_back(q) : void();
    }
    std::sort(x.begin(), x.end());
    return x;
  };
  REQUIRE(cuts(a.plus).size() == 2);
  CHECK(cuts(a.plus) == cuts(a.minus));
  CHECK(cuts(a.plus) == cuts(b.plus));
  CHECK(cuts(a.plus) == cuts(c.minus));
  CHECK(area(a.plus) == area(c.minus));
  // A vertex on the line goes to both sides.
  const std::vector<Point2> T{{0.0, 0.0}, {2.0, 0.0}, {0.0, 2.0}};
  const auto d = SplitPolygon(T, FaceLine{{1.0, -1.0}, 0.0});
  CHECK(std::fabs(area(d.plus) - 1.0) <= 1e-15);
  CHECK(std::fabs(area(d.minus) - 1.0) <= 1e-15);
  CHECK(SplitPolygon(T, FaceLine{{1.0, 0.0}, 1.0}).minus.empty());
}

TEST_CASE("IdentificationV2 P4 2a: a polygon cap a disk against its closed forms",
          "[identificationv2][Serial]")
{
  // 4.3 (ii): the chord polygon + circular segments; the areas by the piece rules (M7: an
  // arc integrated as its chord fails every case with an arc).
  const auto rules = MfemRules(4);
  const std::vector<Point2> S{{-3.0, -3.0}, {3.0, -3.0}, {3.0, 3.0}, {-3.0, 3.0}},
      U{{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}},
      Z{{0.0, 0.0}, {2.0, 0.0}, {2.0, 2.0}, {0.0, 2.0}};
  auto area = [&rules](std::span<const Point2> P, const Point2 &c, double w)
  {
    std::vector<Sample> q;
    AppendRegionSamples(CapDisk(P, c, w), 1.0, rules, q);
    double s = 0.0;
    for (const auto &x : q)
    {
      s += x.weight;
    }
    return s;
  };
  auto cap = [](double d, double w)
  { return w * w * std::acos(d / w) - d * std::sqrt(w * w - d * d); };
  auto rel = [](double x, double y) { return std::fabs(x - y) / std::fabs(y); };
  CHECK(rel(area(S, {0.4, -0.2}, 0.8), kPi * 0.64) <= 1e-14);          // inside
  CHECK(rel(area(S, {0.5, -3.0}, 1.0), kPi / 2.0) <= 1e-14);           // on an edge
  CHECK(rel(area(S, {3.0, 3.0}, 1.0), kPi / 4.0) <= 1e-14);            // at a vertex
  CHECK(rel(area(S, {0.0, 3.6}, 1.0), cap(0.6, 1.0)) <= 1e-14);        // a cap
  CHECK(rel(area(S, {0.0, 2.4}, 1.0), kPi - cap(0.6, 1.0)) <= 1e-14);  // an arc above pi
  CHECK(rel(area(U, {0.0, 0.0}, 1.2), kPi * 1.44 - 4.0 * cap(1.0, 1.2)) <= 1e-14);
  CHECK(CapDisk(U, {0.0, 0.0}, 1.5).circular.empty());
  CHECK(rel(area(U, {0.0, 0.0}, 1.5), 4.0) <= 1e-15);  // the polygon inside the disk
  CHECK(area(S, {5.0, 5.0}, 1.0) == 0.0);              // disjoint
  CHECK(rel(area(Z, {0.0, 0.0}, 2.0), kPi) <= 1e-14);  // the circle through two vertices
  // The corners on the circle within an ulp: no arc read the long way round.
  for (double w : {std::nextafter(std::sqrt(2.0), 0.0), std::sqrt(2.0),
                   std::nextafter(std::sqrt(2.0), 2.0)})
  {
    CHECK(rel(area(U, {0.0, 0.0}, w), 4.0) <= 1e-14);
  }
}

TEST_CASE("IdentificationV2 P4 2a: the piece rules integrate a degree-D density exactly",
          "[identificationv2][Serial]")
{
  // C6: a fan of the triangle rule of degree D on random convex polygons against the
  // collapsed Gauss oracle fanned from the other end; D = 2 (p - 1) and 2 p for p = 1..4.
  std::mt19937_64 rng(4711);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  double worst = 0.0;
  for (int D : {0, 2, 4, 6, 8})
  {
    const auto rules = MfemRules(D);
    for (int trial = 0; trial < 40; trial++)
    {
      std::vector<double> th;
      for (int k = 0; k < 3 + trial % 6; k++)
      {
        th.push_back(2.0 * kPi * u(rng));
      }
      std::sort(th.begin(), th.end());
      const double ax = 0.5 + 2.0 * u(rng), ay = 0.5 + 2.0 * u(rng);
      const Point2 c{u(rng) - 0.5, u(rng) - 0.5};
      ConvexRegion r;
      for (double t : th)
      {
        r.chord.push_back({c[0] + ax * std::cos(t), c[1] + ay * std::sin(t)});
      }
      const Density f = RandomDensity(rng, D, c, std::max(ax, ay));
      const double e = RegionIntegral(r, rules, f), o = PolygonOracle(r.chord, f, 12);
      worst = std::max(worst, std::fabs(e - o) / std::fabs(o));
    }
  }
  INFO("worst relative error " << worst);
  CHECK(worst <= 1e-13);
}

TEST_CASE("IdentificationV2 P4 2a: arcs' sectors to 6.2e-15 of the integral (C7)",
          "[identificationv2][Serial]")
{
  // 4.4's measurement reproduced: 800 random arcs of 0.01 rad to pi and positive densities
  // of degree 4 to 10, each arc's sector (its segment plus the triangle of the centre and
  // its ends) against the converged polar rule; n_arc = D + 10 points in the angle. D / 2 +
  // 8 points err at least 1,000 times more on the same draws (the note's draws: 1.3e-6).
  std::mt19937_64 rng(8642);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  double worst = 0.0, worst_short = 0.0;
  for (int trial = 0; trial < 800; trial++)
  {
    const int D = 4 + trial % 7;
    const double phi = 2.0 * kPi * u(rng);
    const CircularSegment cs{{2.0 * u(rng) - 1.0, 2.0 * u(rng) - 1.0},
                             {std::cos(phi), std::sin(phi)},
                             0.5 + 1.5 * u(rng),
                             0.005 + (kPi / 2.0 - 0.005) * u(rng)};
    const Density f = RandomDensity(rng, D, cs.c, cs.w, 0.65);
    // The arc's sector: the triangle of the centre and the arc's ends plus the segment.
    const Point2 t{-cs.u_mid[1], cs.u_mid[0]};
    const double cb = cs.w * std::cos(cs.beta), sb = cs.w * std::sin(cs.beta);
    const Point2 E{cs.c[0] + cb * cs.u_mid[0] - sb * t[0],
                   cs.c[1] + cb * cs.u_mid[1] - sb * t[1]},
        A{cs.c[0] + cb * cs.u_mid[0] + sb * t[0], cs.c[1] + cb * cs.u_mid[1] + sb * t[1]};
    const ConvexRegion r{{cs.c, E, A}, {cs}};
    auto rules = MfemRules(D);
    const double o = SectorOracle(cs.c, cs.w, cs.u_mid, cs.beta, f),
                 e = RegionIntegral(r, rules, f);
    worst = std::max(worst, std::fabs(e - o) / std::fabs(o));
    rules.arc = Gauss(D / 2 + 8);
    worst_short =
        std::max(worst_short, std::fabs(RegionIntegral(r, rules, f) - o) / std::fabs(o));
  }
  INFO("worst relative error " << worst << " (D / 2 + 8 points: " << worst_short << ")");
  CHECK(worst <= 6.2e-15);
  CHECK(worst_short > 1000.0 * worst);
  CHECK(RadialPoints(4) == 3);
  CHECK(RadialPoints(10) == 6);
  CHECK(ArcPoints(8) == 18);
}

namespace
{

// 5.1's closure of one cut leaf: its parts' signed areas and integrals sum to the leaf's.
void CheckClosure(const Tally &t, std::span<const Point2> leaf, const PieceRules &rules,
                  const Density &f)
{
  const ConvexRegion whole{std::vector<Point2>(leaf.begin(), leaf.end()), {}};
  std::vector<Sample> q;
  AppendRegionSamples(whole, 1.0, rules, q);
  double a = 0.0;
  for (const auto &s : q)
  {
    a += s.weight;
  }
  CHECK(std::fabs(Sum(t.area) - a) <= 1e-14 * a);
  CHECK(std::fabs(Sum(t.energy) - Integral(q, f)) <= 1e-13 * std::fabs(Integral(q, f)));
}

// The square of half side s about (x, y) at height z (z = const), and the vertical square
// x = const, y in [y0, y1], z in [0, 2].
std::vector<Point3> Flat(double x, double y, double s, double z)
{
  return {{x - s, y - s, z}, {x + s, y - s, z}, {x + s, y + s, z}, {x - s, y + s, z}};
}

}  // namespace

TEST_CASE(
    "IdentificationV2 P4 2a: a piece parallel to the face cuts a strip at its owner wall",
    "[identificationv2][Serial]")
{
  // 4.3 (i): the strip of half width sqrt(R^2 - h^2) about the piece's trace, the owner
  // wall a half-plane clip normal to the piece at x = 0.5.
  const auto L = Build({Chain({{-5.0, 0.0, 0.0}, {5.0, 0.0, 0.0}}, false)},
                       {Owner(1, {{0, 0.0, 5.5}}), Owner(2, {{0, 5.5, 10.0}})}, 1.0, 10.0);
  const auto all = AllSegments(L.g);
  const auto site = PieceSite(L.g, all, 0, 0);
  REQUIRE(site.segments.size() == 2);
  const auto rules = MfemRules(6);
  std::mt19937_64 rng(13031);
  for (double h : {0.0, 0.6})
  {
    const auto face = Flat(0.0, 0.0, 2.0, h);
    const auto F = FrameOf(face);
    const auto leaf = Leaf(F, face);
    const Density f = RandomDensity(rng, 6, InFace(F, {0.0, 0.0, h}), 3.0);
    const auto cut = CutLeafOneSite(F, leaf, site, L.g);
    REQUIRE(cut.exact);
    const auto t = TallyCut(cut, 2, rules, f);
    const double w = std::sqrt(1.0 - h * h);
    const std::int32_t A = L.Index(0), B = L.Index(1);
    CHECK(std::fabs(t.area[A + 1] - 5.0 * w) <= 1e-14 * 5.0 * w);
    CHECK(std::fabs(t.area[B + 1] - 3.0 * w) <= 1e-14 * 3.0 * w);
    CHECK(std::fabs(t.area[0] - (16.0 - 8.0 * w)) <= 1e-14 * 16.0);
    CHECK(t.tie == 0.0);
    const auto ra = Leaf(F, {{-2.0, -w, h}, {0.5, -w, h}, {0.5, w, h}, {-2.0, w, h}}),
               rb = Leaf(F, {{0.5, -w, h}, {2.0, -w, h}, {2.0, w, h}, {0.5, w, h}});
    const double ea = PolygonOracle(ra, f, 12), eb = PolygonOracle(rb, f, 12);
    CHECK(std::fabs(t.energy[A + 1] - ea) <= 1e-13 * std::fabs(ea));
    CHECK(std::fabs(t.energy[B + 1] - eb) <= 1e-13 * std::fabs(eb));
    CheckClosure(t, leaf, rules, f);
  }
}

TEST_CASE(
    "IdentificationV2 P4 2a: a node cuts the disk about its projection by its wedge plane",
    "[identificationv2][Serial]")
{
  // 4.3 (ii): an L corner, the leaf in the node's wedge (x >= 0 >= y); the wedge plane
  // normal to u_in + u_out halves the quarter disk between the two owners; one owner takes
  // it whole.
  const std::vector<KeptChain> chains{
      Chain({{-5.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 5.0, 0.0}}, false)};
  const auto two = Build(chains, {Owner(1, {{0, 0.0, 5.0}}), Owner(2, {{0, 5.0, 10.0}})},
                         1.0, 10.0),
             one = Build(chains, {Owner(1, {{0, 0.0, 10.0}})}, 1.0, 10.0);
  const auto rules = MfemRules(4);
  std::mt19937_64 rng(13032);
  for (double h : {0.0, 0.6})
  {
    const double w2 = 1.0 - h * h, w = std::sqrt(w2);
    const auto face = Flat(1.5, -1.5, 1.5, h);
    const auto F = FrameOf(face);
    const auto leaf = Leaf(F, face);
    const Density f = RandomDensity(rng, 4, InFace(F, {0.0, 0.0, h}), 1.5);
    const auto cut = CutLeafOneSite(
        F, leaf, NodeSite(two.g, AllSegments(two.g), {0.0, 0.0, 0.0}), two.g);
    REQUIRE(cut.exact);
    const auto t = TallyCut(cut, 2, rules, f);
    const std::int32_t A = two.Index(0), B = two.Index(1);
    CHECK(std::fabs(t.area[A + 1] - kPi * w2 / 8.0) <= 1e-14);
    CHECK(std::fabs(t.area[B + 1] - kPi * w2 / 8.0) <= 1e-14);
    CHECK(std::fabs(t.area[0] - (9.0 - kPi * w2 / 4.0)) <= 1e-14 * 9.0);
    // A's sector from -pi / 4 to 0 and B's from -pi / 2 to -pi / 4, by the oracles.
    auto sector = [&](double t0)
    {
      const Point3 c{0.0, 0.0, h}, p{w * std::cos(t0), w * std::sin(t0), h},
          q{w * std::cos(t0 + kPi / 4.0), w * std::sin(t0 + kPi / 4.0), h},
          m{std::cos(t0 + kPi / 8.0), std::sin(t0 + kPi / 8.0), 0.0};
      const ConvexRegion r{
          Leaf(F, {c, p, q}),
          {{InFace(F, c),
            {m[0] * F.e1[0] + m[1] * F.e1[1], m[0] * F.e2[0] + m[1] * F.e2[1]},
            w,
            kPi / 8.0}}};
      return RegionOracle(r, f);
    };
    CHECK(std::fabs(t.energy[A + 1] - sector(-kPi / 4.0)) <= 1e-13 * t.energy[A + 1]);
    CHECK(std::fabs(t.energy[B + 1] - sector(-kPi / 2.0)) <= 1e-13 * t.energy[B + 1]);
    CheckClosure(t, leaf, rules, f);
    const auto c1 = CutLeafOneSite(
        F, leaf, NodeSite(one.g, AllSegments(one.g), {0.0, 0.0, 0.0}), one.g);
    const auto t1 = TallyCut(c1, 1, rules, f);
    CHECK(std::fabs(t1.area[1] - kPi * w2 / 4.0) <= 1e-14);
    CheckClosure(t1, leaf, rules, f);
  }
}

TEST_CASE("IdentificationV2 P4 2a: a chain end's whole disk and a junction's nearest lines",
          "[identificationv2][Serial]")
{
  // A chain end (k = 1): the disk of radius sqrt(R^2 - h^2) inside the leaf, the arc of 2
  // pi. A junction of three chain ends (k = 3, NOTES W13) at 0, 45 and 90 deg, the leaf in
  // its wedge: the nearest incident line gives pi / 16, pi / 8, pi / 16.
  const auto rules = MfemRules(4);
  const auto end = Build({Chain({{0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}}, false)},
                         {Owner(1, {{0, 0.0, 5.0}})}, 1.0, 10.0);
  const auto face = Flat(0.0, 0.0, 3.0, 0.6);
  const auto F = FrameOf(face);
  const auto leaf = Leaf(F, face);
  const Density f{{0.0, 0.0}, 1.0, {}};
  const auto t = TallyCut(
      CutLeafOneSite(F, leaf, NodeSite(end.g, AllSegments(end.g), {0.0, 0.0, 0.0}), end.g),
      1, rules, f);
  CHECK(std::fabs(t.area[1] - 0.64 * kPi) <= 1e-14);
  CHECK(std::fabs(t.area[0] - (36.0 - 0.64 * kPi)) <= 1e-13);
  const std::vector<KeptChain> star{Chain({{0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}}, false),
                                    Chain({{0.0, 0.0, 0.0}, {0.0, 5.0, 0.0}}, false),
                                    Chain({{0.0, 0.0, 0.0}, {3.0, 3.0, 0.0}}, false)};
  const auto J = Build(star,
                       {Owner(1, {{0, 0.0, 5.0}}), Owner(2, {{1, 0.0, 5.0}}),
                        Owner(3, {{2, 0.0, star[2].length}})},
                       1.0, 10.0);
  const auto jf = Flat(-1.5, -1.5, 1.5, 0.0);
  const auto G = FrameOf(jf);
  const auto jl = Leaf(G, jf);
  const auto site = NodeSite(J.g, AllSegments(J.g), {0.0, 0.0, 0.0});
  REQUIRE(site.segments.size() == 3);
  const auto tj = TallyCut(CutLeafOneSite(G, jl, site, J.g), 3, rules, f);
  CHECK(std::fabs(tj.area[J.Index(0) + 1] - kPi / 16.0) <= 1e-14);
  CHECK(std::fabs(tj.area[J.Index(1) + 1] - kPi / 16.0) <= 1e-14);
  CHECK(std::fabs(tj.area[J.Index(2) + 1] - kPi / 8.0) <= 1e-14);
  CheckClosure(tj, jl, rules, f);
}

TEST_CASE("IdentificationV2 P4 2a: L1's face in an owner wall is TIE-AREA pi R^2 / 2 to "
          "the + side",
          "[identificationv2][Serial]")
{
  // 4.3 (i'), 3.5 (c1), C21, C29: the piece along x is normal to the vertical face x = 0, a
  // point site at its piercing point; the face lies in the owner wall at x = 0: its part
  // inside N (half the disk) goes whole to the + side of +x, B, as TIE; the rest is
  // OUTSIDE, not TIE (M19); translated together by (1234.5678, -987.6543, 0.25) the same
  // (T-WALL); a wall moved by 0.1 off the face is no TIE. The point API gives the same
  // owner on the wall (3.5 (d)).
  const auto rules = MfemRules(4);
  const Density f{{0.0, 0.0}, 1.0, {}};
  for (const Point3 T : {Point3{0.0, 0.0, 0.0}, Point3{1234.5678, -987.6543, 0.25}})
  {
    auto at = [&T](double x, double y, double z)
    { return Point3{x + T[0], y + T[1], z + T[2]}; };
    const std::vector<KeptChain> chains{
        Chain({at(-5.0, 0.0, 0.0), at(5.0, 0.0, 0.0)}, false)};
    const auto face = std::vector<Point3>{at(0.0, -2.0, 0.0), at(0.0, 2.0, 0.0),
                                          at(0.0, 2.0, 2.0), at(0.0, -2.0, 2.0)};
    const auto F = FrameOf(face);
    const auto leaf = Leaf(F, face);
    const double L = chains[0].length, X = 1240.0;
    const auto W =
        Build(chains, {Owner(1, {{0, 0.0, 0.5 * L}}), Owner(2, {{0, 0.5 * L, L}})}, 1.0, X);
    const auto cut = CutLeafOneSite(F, leaf, PieceSite(W.g, AllSegments(W.g), 0, 0), W.g);
    REQUIRE(cut.exact);
    const auto t = TallyCut(cut, 2, rules, f);
    const std::int32_t A = W.Index(0), B = W.Index(1);
    CHECK(std::fabs(t.tie - kPi / 2.0) <= 1e-12);
    CHECK(t.tie_owner == B);
    CHECK(t.tie_other == A);
    CHECK(std::fabs(t.area[B + 1] - kPi / 2.0) <= 1e-12);
    CHECK(t.area[A + 1] == 0.0);
    CHECK(std::fabs(t.area[0] - (8.0 - kPi / 2.0)) <= 1e-12);
    const SegmentGrid grid(W.g.segments, 1.0);
    CHECK(OwnerOfPoint(W.g, grid, at(0.0, 0.3, 0.2)).owner == B);
    for (const double x : {0.1, -0.1})
    {
      const auto V = Build(
          chains, {Owner(1, {{0, 0.0, 0.5 * L + x}}), Owner(2, {{0, 0.5 * L + x, L}})}, 1.0,
          X);
      const auto tv =
          TallyCut(CutLeafOneSite(F, leaf, PieceSite(V.g, AllSegments(V.g), 0, 0), V.g), 2,
                   rules, f);
      CHECK(tv.tie == 0.0);
      CHECK(std::fabs(tv.area[V.Index(x > 0.0 ? 0 : 1) + 1] - kPi / 2.0) <= 1e-12);
    }
  }
}

TEST_CASE("IdentificationV2 P4 2a: a face in a node's wedge plane goes whole to the + side",
          "[identificationv2][Serial]")
{
  // 3.5 (c1): the L corner's wedge plane x + y = 0, normal (1, 1, 0) lexicographically
  // positive: its + side is the in-piece's owner A. The vertical face in it: the quarter
  // disk pi / 4 to A as TIE, the point API the same; the face moved 0.05 off the plane: no
  // TIE, the owner of its side.
  const std::vector<KeptChain> chains{
      Chain({{-5.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 5.0, 0.0}}, false)};
  const auto W =
      Build(chains, {Owner(1, {{0, 0.0, 5.0}}), Owner(2, {{0, 5.0, 10.0}})}, 1.0, 10.0);
  const std::int32_t A = W.Index(0), B = W.Index(1);
  const auto site = NodeSite(W.g, AllSegments(W.g), {0.0, 0.0, 0.0});
  const auto rules = MfemRules(4);
  const Density f{{0.0, 0.0}, 1.0, {}};
  for (const double s : {0.0, 0.05, -0.05})
  {
    const double d = s / std::sqrt(2.0);
    const std::vector<Point3> face{
        {d, d, 0.0}, {2.0 + d, -2.0 + d, 0.0}, {2.0 + d, -2.0 + d, 2.0}, {d, d, 2.0}};
    const auto F = FrameOf(face);
    const auto leaf = Leaf(F, face);
    const auto t = TallyCut(CutLeafOneSite(F, leaf, site, W.g), 2, rules, f);
    const double q = kPi * (1.0 - s * s) / 4.0;
    const std::int32_t o = (s < 0.0) ? B : A;
    CHECK(std::fabs(t.area[o + 1] - q) <= 1e-14);
    CHECK(std::fabs(t.area[0] - (4.0 * std::sqrt(2.0) - q)) <= 1e-13);
    CHECK((s == 0.0) == (t.tie > 0.0));
    if (s == 0.0)
    {
      CHECK(t.tie_owner == A);
      CHECK(t.tie_other == B);
      const SegmentGrid grid(W.g.segments, 1.0);
      CHECK(OwnerOfPoint(W.g, grid, {0.3, -0.3, 0.2}).owner == A);
    }
  }
}

TEST_CASE(
    "IdentificationV2 P4 2a: a piece neither parallel nor normal to the face is split",
    "[identificationv2][Serial]")
{
  // 4.3: the cut applies only where every wall is a line, circle or parabola; a piece at 45
  // deg to a vertical face gives a conic boundary: not exact, the caller splits the leaf
  // (4.2).
  const auto W = Build({Chain({{-5.0, -5.0, 0.0}, {5.0, 5.0, 0.0}}, false)},
                       {Owner(1, {{0, 0.0, std::sqrt(200.0)}})}, 1.0, 10.0);
  const std::vector<Point3> face{
      {0.0, -2.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 2.0, 2.0}, {0.0, -2.0, 2.0}};
  const auto F = FrameOf(face);
  const auto cut =
      CutLeafOneSite(F, Leaf(F, face), PieceSite(W.g, AllSegments(W.g), 0, 0), W.g);
  CHECK(!cut.exact);
  CHECK(cut.parts.empty());
}
