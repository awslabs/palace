// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P4, commit 3: THE CERTIFIED SUBDIVISION OF ONE ELEMENT (design
// note version 7, 4.1, 4.2, 4.3b, 4.5-4.7; C4, C8, C16, C17, C20, C23, C29, C30; 10.2,
// 10.3). The known answers: the reference's analytic regions (Steiner outside a rectangle
// and a 64-gon, the inner bands, two owners at a convex corner: test_integration_exact.py)
// to 1e-12 with U = 0; the partition of every face (owned + TIE + outside + uncertified =
// |F| to 1e-12, in energy too: test_partition.py); check L1's faces in an owner wall (U 0,
// 16 leaves, TIE-AREA pi R^2 / 2) and in a wedge plane (U 1.206994057e-3 R^2, 72,352
// leaves); check L8's node classes on generic meshes at 5e3 R (0 wrong owners against the
// point API, U = 0); R21's T node at a gap of pi, +-1e-12 and +-1 ulp; R22's hand leaves;
// rho_max.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <numbers>
#include <random>
#include <span>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "identificationv2ownercellstesting.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2ownercellssubdivision.hpp"

using namespace palace::identv2;
using namespace palace::identv2::owners;
using namespace palace::identv2::owners::testing;

namespace
{

constexpr double kPi = std::numbers::pi;
using Triangles = std::vector<std::array<Point3, 3>>;

double Cross(const Point2 &a, const Point2 &b)
{
  return a[0] * b[1] - a[1] * b[0];
}

double Area2(const Point2 &a, const Point2 &b, const Point2 &c)
{
  return 0.5 * Cross({b[0] - a[0], b[1] - a[1]}, {c[0] - a[0], c[1] - a[1]});
}

// A rigid motion of the plan (turn, then shift), applied to a layout and its mesh alike.
struct Motion
{
  double turn = 0.0;
  Point2 shift{};
  Point3 operator()(const Point3 &x) const
  {
    const double c = std::cos(turn), s = std::sin(turn);
    return {shift[0] + c * x[0] - s * x[1], shift[1] + s * x[0] + c * x[1], x[2]};
  }
};

// A rectangle's mesh conforming to its sides: a grid of about h, every vertex jittered by
// up to 0.2 of a cell (a side's vertices along it only, the corners fixed: no triangle
// flips), the cells split by alternating diagonals.
Triangles RectMesh(double x0, double x1, double y0, double y1, double h, std::uint64_t seed,
                   double z = 0.0)
{
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> J(-0.2, 0.2);
  const int nx = std::max(1, static_cast<int>(std::ceil((x1 - x0) / h))),
            ny = std::max(1, static_cast<int>(std::ceil((y1 - y0) / h)));
  const double dx = (x1 - x0) / nx, dy = (y1 - y0) / ny;
  std::vector<Point3> V;
  for (int j = 0; j <= ny; j++)
  {
    for (int i = 0; i <= nx; i++)
    {
      const double jx = (i == 0 || i == nx) ? 0.0 : J(rng),
                   jy = (j == 0 || j == ny) ? 0.0 : J(rng);
      V.push_back(
          {(i == nx) ? x1 : x0 + (i + jx) * dx, (j == ny) ? y1 : y0 + (j + jy) * dy, z});
    }
  }
  Triangles T;
  for (int j = 0; j < ny; j++)
  {
    for (int i = 0; i < nx; i++)
    {
      const auto &a = V[j * (nx + 1) + i], &b = V[j * (nx + 1) + i + 1],
                 &c = V[(j + 1) * (nx + 1) + i + 1], &d = V[(j + 1) * (nx + 1) + i];
      if ((i + j) % 2 == 0)
      {
        T.push_back({a, b, c});
        T.push_back({a, c, d});
      }
      else
      {
        T.push_back({a, b, d});
        T.push_back({b, c, d});
      }
    }
  }
  return T;
}

// A generic mesh of a convex counter-clockwise polygon of the plan (design note 4.8's
// generic meshes without a mesher): a grid of cell h turned and shifted at random, its
// vertices jittered by up to 0.2 h, each grid triangle clipped to the polygon and fanned;
// slivers below 1e-9 h^2 are left out (the face is the union of the triangles kept).
Triangles ClippedMesh(const std::vector<Point2> &poly, double h, std::uint64_t seed,
                      double z = 0.0)
{
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  const double turn = 2.0 * kPi * U(rng), c = std::cos(turn), s = std::sin(turn);
  const Point2 sh{h * U(rng), h * U(rng)};
  double lo1 = 1e300, hi1 = -1e300, lo2 = 1e300, hi2 = -1e300;
  for (const auto &p : poly)
  {
    const double a = c * p[0] + s * p[1], b = -s * p[0] + c * p[1];
    lo1 = std::min(lo1, a), hi1 = std::max(hi1, a), lo2 = std::min(lo2, b),
    hi2 = std::max(hi2, b);
  }
  const int i0 = static_cast<int>(std::floor((lo1 - sh[0]) / h)) - 1,
            j0 = static_cast<int>(std::floor((lo2 - sh[1]) / h)) - 1,
            ni = static_cast<int>(std::ceil((hi1 - lo1) / h)) + 4,
            nj = static_cast<int>(std::ceil((hi2 - lo2) / h)) + 4;
  std::vector<Point2> V;
  for (int j = 0; j < nj; j++)
  {
    for (int i = 0; i < ni; i++)
    {
      const double a = sh[0] + (i0 + i + 0.4 * U(rng) - 0.2) * h,
                   b = sh[1] + (j0 + j + 0.4 * U(rng) - 0.2) * h;
      V.push_back({c * a - s * b, s * a + c * b});
    }
  }
  std::vector<FaceLine> sides;
  for (std::size_t k = 0; k < poly.size(); k++)
  {
    const auto &p = poly[k], &q = poly[(k + 1) % poly.size()];
    const double dx = q[0] - p[0], dy = q[1] - p[1], n = std::hypot(dx, dy);
    sides.push_back({{-dy / n, dx / n}, (dy * p[0] - dx * p[1]) / n});
  }
  Triangles T;
  auto keep = [&](std::vector<Point2> q)
  {
    for (std::size_t k = 0; k < sides.size() && q.size() >= 3; k++)
    {
      q = SplitPolygon(q, sides[k]).plus;
    }
    for (std::size_t k = 1; k + 1 < q.size(); k++)
    {
      (Area2(q[0], q[k], q[k + 1]) > 1e-9 * h * h)
          ? T.push_back({Point3{q[0][0], q[0][1], z}, Point3{q[k][0], q[k][1], z},
                         Point3{q[k + 1][0], q[k + 1][1], z}})
          : void();
    }
  };
  for (int j = 0; j + 1 < nj; j++)
  {
    for (int i = 0; i + 1 < ni; i++)
    {
      const auto &a = V[j * ni + i], &b = V[j * ni + i + 1], &cc = V[(j + 1) * ni + i + 1],
                 &d = V[(j + 1) * ni + i];
      keep({a, b, cc});
      keep({a, cc, d});
    }
  }
  return T;
}

// A point of the face frame in a part's region (the chord polygon, a circular segment, a
// parabolic segment of 4.4's map). A side shorter than 1e-9 (a clip's repeated vertex) has
// no direction and is skipped: the test's tolerance, as check L8's margin().
bool InRegion(const ConvexRegion &r, const Point2 &x)
{
  bool in = true;
  int sides = 0;
  for (std::size_t k = 0; in && k < r.chord.size(); k++)
  {
    const auto &p = r.chord[k], &q = r.chord[(k + 1) % r.chord.size()];
    const bool side = std::hypot(q[0] - p[0], q[1] - p[1]) >= 1e-9;
    sides += side ? 1 : 0;
    in = !side || Cross({q[0] - p[0], q[1] - p[1]}, {x[0] - p[0], x[1] - p[1]}) >= 0.0;
  }
  in = in && sides >= 3;
  for (const auto &cs : r.circular)
  {
    const Point2 d{x[0] - cs.c[0], x[1] - cs.c[1]};
    in = in || (d[0] * d[0] + d[1] * d[1] < cs.w * cs.w &&
                d[0] * cs.u_mid[0] + d[1] * cs.u_mid[1] > cs.w * std::cos(cs.beta));
  }
  for (const auto &ps : r.parabolic)
  {
    const Point2 d{ps.Q[0] - ps.P[0], ps.Q[1] - ps.P[1]}, e{x[0] - ps.P[0], x[1] - ps.P[1]};
    const double det = Cross(d, ps.b), s = Cross(e, ps.b) / det, mu = Cross(d, e) / det;
    in = in || (s >= 0.0 && s <= 1.0 && mu >= 0.0 && mu <= s * (1.0 - s));
  }
  return in;
}

// The distance of X from an owner's segments (OUTSIDE: R, N's boundary), as the tie bands
// of 3.5 (d) read it (P4-R37, R38).
double OwnerDistance(const OwnerGeometry &g, std::int32_t o, const Point3 &X)
{
  double d = (o == kPartOutside) ? g.R : 1e300;
  for (const auto &sg : g.segments)
  {
    d = (sg.owner == o) ? std::min(d, SegmentDistance(X, sg.a, sg.b)) : d;
  }
  return d;
}

// The tallies of a mesh's elements (design note 4.5, 5.1, 10.2): areas by label (an owner's
// canonical index, kPartOutside, kPartUncertified) and their TIE share, |F|, the energy of
// a random positive Bernstein density of degree D on each triangle against its closed form
// (|T| times the mean coefficient), b_int, the counts, and Monte Carlo points (mc_per_area
// a unit area) whose label in the parts is compared with the point API's owner (3.5 (d)).
struct Tally
{
  std::map<std::int32_t, double> area, tie;
  double F = 0.0, energy = 0.0, energy_whole = 0.0, b_int = 0.0;
  std::int64_t leaves = 0, cut = 0, split_roots = 0, area_checks = 0, stops = 0, roots = 0;
  std::int64_t net = 0, premise = 0;  // P4-R44's net refusals, P4-R45's premise refusals
  std::int64_t mc = 0, wrong = 0, brute_wrong = 0, unresolved = 0, mc_uncertified = 0;
  std::int64_t band_points = 0, band_strip = 0, band_fail = 0, strips = 0;
  double strip_max = 0.0, strip_sum = 0.0;  // strip widths: the largest in delta, their sum
  double strip_ratio = 0.0;                 // the largest width over its bound
  double Owned() const
  {
    double a = 0.0;
    for (const auto &[o, v] : area)
    {
      a += (o >= 0) ? v : 0.0;
    }
    return a;
  }
  double Of(std::int32_t label) const
  {
    const auto it = area.find(label);
    return (it == area.end()) ? 0.0 : it->second;
  }
  double Total() const
  {
    double a = 0.0;
    for (const auto &[o, v] : area)
    {
      a += v;
    }
    return a;
  }
};

Tally Run(const Layout &L, const Triangles &T, double mc_per_area = 0.0,
          std::uint64_t seed = 1, int D = 4)
{
  Tally t;
  const SegmentGrid grid(L.g.segments, L.g.R);
  const PieceRules rules = MfemRules(D);
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> U(0.0, 1.0), C(0.5, 1.5);
  std::vector<OwnedSample> s;
  for (const auto &tri : T)
  {
    const auto cells = SubdivideElement(tri, 1, L.g, grid);
    if (!cells.stop.ok)
    {
      t.stops++;
      continue;
    }
    t.roots++;
    t.leaves += cells.leaves;
    t.cut += cells.cut_leaves;
    t.split_roots += cells.split_roots;
    t.area_checks += cells.area_check_splits;
    t.net += cells.net_splits;
    t.premise += cells.premise_splits;
    BernsteinDensity rho{D, {}};
    double mean = 0.0;
    for (int k = 0; k < (D + 1) * (D + 2) / 2; k++)
    {
      rho.c.push_back(C(rng));
      mean += rho.c.back() / ((D + 1) * (D + 2) / 2);
    }
    const auto &root = cells.roots[0];
    const double A = Area2(root[0], root[1], root[2]);
    t.F += A;
    t.energy_whole += A * mean;
    s.clear();
    AppendElementSamples(cells, rules, s);
    for (const auto &q : s)
    {
      t.area[q.owner] += q.weight;
      q.tie ? void(t.tie[q.owner] += q.weight) : void();
      t.energy += q.weight * BernsteinValue(rho, FaceBarycentric(root, q.x));
    }
    t.b_int += IntegrationBound(cells, std::span<const BernsteinDensity>(&rho, 1));
    const auto n = static_cast<std::int64_t>(std::ceil(mc_per_area * A));
    // The net label of a point in the parts (found: the number of labels of net weight 1).
    auto net_label = [&cells](const Point2 &z, std::int32_t &found)
    {
      std::map<std::int32_t, double> net;
      for (const auto &p : cells.parts)
      {
        InRegion(p.cut.region, z) ? void(net[p.cut.owner] += p.cut.sign) : void();
      }
      std::int32_t label = 0;
      found = 0;
      for (const auto &[o, v] : net)
      {
        (v > 0.5) ? (label = o, found++) : 0;
      }
      return label;
    };
    Point2 prev{};
    std::int32_t prev_label = kPartUncertified;
    for (std::int64_t i = 0; i < n; i++)
    {
      double r1 = U(rng), r2 = U(rng);
      (r1 + r2 > 1.0) ? (r1 = 1.0 - r1, r2 = 1.0 - r2) : 0.0;
      const Point2 x{
          root[0][0] + r1 * (root[1][0] - root[0][0]) + r2 * (root[2][0] - root[0][0]),
          root[0][1] + r1 * (root[1][1] - root[0][1]) + r2 * (root[2][1] - root[0][1])};
      std::int32_t found = 0;
      const std::int32_t label = net_label(x, found);
      t.mc++;
      if (found != 1)
      {
        t.unresolved++;
        continue;
      }
      if (label == kPartUncertified)
      {
        t.mc_uncertified++;
        continue;
      }
      const Point3 X = FromFace(cells.frames[0], x);
      const auto api = OwnerOfPoint(L.g, grid, X).owner;
      t.wrong += (label != api) ? 1 : 0;
      // The nearest point of Gamma by brute force (check L8's reference): where its owner
      // is unique beyond 2 delta and the point is not within 2 delta of R, it is the
      // label's.
      std::map<std::int32_t, double> best;
      for (const auto &sg : L.g.segments)
      {
        const double d = SegmentDistance(X, sg.a, sg.b);
        best[sg.owner] = best.count(sg.owner) ? std::min(best[sg.owner], d) : d;
      }
      double d1 = 1e300, d2 = 1e300;
      std::int32_t o1 = -1;
      for (const auto &[o, d] : best)
      {
        (d < d1) ? (d2 = d1, d1 = d, o1 = o) : (d2 = std::min(d2, d), 0);
      }
      const bool clear =
          d2 - d1 > 2.0 * L.g.delta && std::fabs(d1 - L.g.R) > 2.0 * L.g.delta;
      t.brute_wrong += (clear && label != ((d1 < L.g.R) ? o1 : kPartOutside)) ? 1 : 0;
      // POINTS PLACED IN A WALL'S BAND (P4-R37): the boundary between this point's label
      // and the previous one's by bisection, its normal from two more boundary points 1e-3
      // R aside, then offsets k delta (k = -3..3) along the normal: API = cut at |k| >= 2;
      // within delta a difference on ONE side only (the named strip).
      auto boundary = [&](Point2 lo, std::int32_t la, Point2 hi)
      {
        for (int it = 0; it < 64; it++)
        {
          const Point2 mid{0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])};
          std::int32_t fm = 0;
          const std::int32_t lm = net_label(mid, fm);
          (fm == 1 && lm == la) ? void(lo = mid) : void(hi = mid);
        }
        return lo;
      };
      if (prev_label != kPartUncertified && prev_label != label)
      {
        const Point2 b0 = boundary(prev, prev_label, x);
        const double len = std::hypot(x[0] - prev[0], x[1] - prev[1]), e = 1e-3;
        const Point2 dir{(x[0] - prev[0]) / len, (x[1] - prev[1]) / len},
            m{-dir[1], dir[0]};
        std::array<Point2, 2> bs{};
        bool ok = true;
        for (int sgn = 0; sgn < 2 && ok; sgn++)
        {
          const double sm = (sgn == 0) ? -e : e;
          const Point2 p0{b0[0] + sm * m[0] - 4 * e * dir[0],
                          b0[1] + sm * m[1] - 4 * e * dir[1]},
              p1{b0[0] + sm * m[0] + 4 * e * dir[0], b0[1] + sm * m[1] + 4 * e * dir[1]};
          std::int32_t f0 = 0, f1 = 0;
          ok = net_label(p0, f0) == prev_label && f0 == 1 && net_label(p1, f1) == label &&
               f1 == 1;
          bs[sgn] = ok ? boundary(p0, prev_label, p1) : b0;
        }
        const double tl = std::hypot(bs[1][0] - bs[0][0], bs[1][1] - bs[0][1]);
        if (ok && tl > 1e-6 * e)
        {
          // A (c1) wall: the two owners hold consecutive segments of one chain (their band
          // is spatial); else (c2): the band is |d1 - d2| <= delta in distance (P4-R38).
          bool c1 = false;
          for (const auto &sa : L.g.segments)
          {
            for (const auto &sb : L.g.segments)
            {
              c1 = c1 || (sa.owner == prev_label && sb.owner == label &&
                          sa.chain == sb.chain && (sa.b == sb.a || sb.b == sa.a));
            }
          }
          auto dist = [&](std::int32_t o, const Point3 &Z)
          { return OwnerDistance(L.g, o, Z); };
          const Point2 nrm{-(bs[1][1] - bs[0][1]) / tl, (bs[1][0] - bs[0][0]) / tl};
          auto at = [&](double r, std::int32_t &lz, std::int32_t &api)
          {
            const Point2 z{b0[0] + r * nrm[0], b0[1] + r * nrm[1]};
            std::int32_t fz = 0;
            lz = net_label(z, fz);
            lz = (fz == 1) ? lz : -3;
            api = OwnerOfPoint(L.g, grid, FromFace(cells.frames[0], z)).owner;
            return FromFace(cells.frames[0], z);
          };
          int side[2] = {0, 0};
          for (int k = -3; k <= 3; k++)
          {
            std::int32_t lz = 0, api = 0;
            const Point3 Z = at(k * L.g.delta, lz, api);
            if (k == 0 || lz == kPartUncertified ||
                lz == api)  // k 0: on the wall (no label)
            {
              continue;
            }
            // Every differing point lies inside a tie band: |d_cut owner - d_API owner| <=
            // delta.
            t.band_fail +=
                (lz == -3 || std::fabs(dist(lz, Z) - dist(api, Z)) > L.g.delta) ? 1 : 0;
            t.band_strip++;
            (k != 0 && lz == label && api == prev_label) ? void(side[1] = 1) : void();
            (k != 0 && lz == prev_label && api == label) ? void(side[0] = 1) : void();
          }
          t.band_points += 6;
          // The boundary's own pair differs on one side at most ((c2): the smaller key's
          // side agrees).
          t.band_fail += (side[0] && side[1]) ? 1 : 0;
          // The strip's width on its side: the offset where the API turns to the cut's
          // owner (doubling, then bisection), beside its bound delta / |grad(d1 - d2)|
          // ((c2)).
          std::int32_t l3 = 0, a3 = 0;
          at(3.0 * L.g.delta, l3, a3);
          if (side[0] != side[1] && !c1 && (l3 == label || l3 == prev_label))
          {
            // The differing side: the label's (side[1]) or the previous label's (side[0]).
            const double sg = ((l3 == label) == (side[1] == 1)) ? 1.0 : -1.0;
            double lo = 0.0, hi = L.g.delta;
            std::int32_t lz = 0, api = 0;
            for (at(sg * hi, lz, api); lz != api && hi < 1e6 * L.g.delta;
                 at(sg * hi, lz, api))
            {
              lo = hi;
              hi *= 2.0;
            }
            for (int it = 0; it < 40; it++)
            {
              at(sg * 0.5 * (lo + hi), lz, api);
              (lz != api) ? void(lo = 0.5 * (lo + hi)) : void(hi = 0.5 * (lo + hi));
            }
            const double h = 1e-7;
            std::int32_t l1 = 0, a1 = 0;
            const Point3 Zp = at(h, l1, a1), Zm = at(-h, l1, a1);
            const double grad = std::fabs((dist(prev_label, Zp) - dist(label, Zp)) -
                                          (dist(prev_label, Zm) - dist(label, Zm))) /
                                (2.0 * h);
            const double bound = c1 ? L.g.delta : L.g.delta / grad;
            t.strip_max = std::max(t.strip_max, hi / L.g.delta);
            t.strip_sum += hi;
            t.strips++;
            t.strip_ratio = std::max(t.strip_ratio, hi / bound);
          }
        }
      }
      prev = x;
      prev_label = label;
    }
  }
  return t;
}

// Every face's partition (design note 5.1, 10.2 O4): owned + TIE + outside + uncertified =
// |F| to 1e-12, and the density's energy over every part = its closed form to 1e-12.
void CheckPartition(const Tally &t)
{
  CHECK(t.stops == 0);
  CHECK(std::fabs(t.Total() - t.F) <= 1e-12 * t.F);
  CHECK(std::fabs(t.energy - t.energy_whole) <= 1e-12 * t.energy_whole);
}

// Check L1's root triangles (checks/leafsim.py grid(), diag 0): the cells of h over [x0,
// x1) x [y0, y1) of the plane o + x e1 + y e2, the coordinates in its order of operations.
Triangles L1Grid(double x0, double x1, double y0, double y1, double h, const Point3 &e1,
                 const Point3 &e2)
{
  Triangles T;
  for (int a = 0; x0 + a * h < x1 - 1e-12; a++)
  {
    for (int b = 0; y0 + b * h < y1 - 1e-12; b++)
    {
      const double x = x0 + a * h, y = y0 + b * h;
      std::array<Point3, 4> p{};
      const double di[4] = {0.0, h, h, 0.0}, dj[4] = {0.0, 0.0, h, h};
      for (int k = 0; k < 4; k++)
      {
        for (int m = 0; m < 3; m++)
        {
          p[k][m] = (0.0 + (x + di[k]) * e1[m]) + (y + dj[k]) * e2[m];
        }
      }
      T.push_back({p[0], p[1], p[2]});
      T.push_back({p[0], p[2], p[3]});
    }
  }
  return T;
}

}  // namespace

TEST_CASE("IdentificationV2 P4 3: flat triangles, the flat quad and the curved stop (C16, "
          "C17, C23)",
          "[identificationv2][Serial]")
{
  const double delta = FilterTolerance(8.0, 1.0);
  const Point3 a{0.0, 0.0, 0.0}, b{2.0, 0.0, 0.0}, c{2.0, 1.0, 0.0}, d{0.0, 1.0, 0.0};
  const std::vector<Point3> tri{c, a, b};
  const auto t = FlatTriangles(tri, 1, delta);
  REQUIRE(t.stop.ok);
  CHECK(t.triangles == std::vector<std::array<Point3, 3>>{{a, b, c}});
  // A flat quad in either cyclic direction and from any first vertex: the same two
  // triangles at its lexicographically smallest vertex a, each sorted, in lexicographic
  // order.
  const std::vector<std::array<Point3, 3>> want{{a, d, c}, {a, b, c}};
  for (const auto &q : {std::vector<Point3>{a, b, c, d}, std::vector<Point3>{c, b, a, d},
                        std::vector<Point3>{d, a, b, c}})
  {
    const auto s = FlatTriangles(q, 1, delta);
    REQUIRE(s.stop.ok);
    CHECK(s.triangles == want);
  }
  // The fourth vertex within delta of the plane: flat; 2 delta off it: the named stop.
  const auto flat =
      FlatTriangles(std::vector<Point3>{a, b, {2.0, 1.0, 0.5 * delta}, d}, 1, delta);
  CHECK(flat.stop.ok);
  const auto bent =
      FlatTriangles(std::vector<Point3>{a, b, {2.0, 1.0, 2.0 * delta}, d}, 1, delta);
  CHECK((!bent.stop.ok && bent.stop.stop == kStopCurvedTargetElement));
  CHECK(bent.stop.message.find(
            "curved target element: not served by identification v2 in v1") == 0);
  const auto curved = FlatTriangles(tri, 2, delta);
  CHECK((!curved.stop.ok && curved.stop.stop == kStopCurvedTargetElement));
  // The subdivision of a curved element carries the stop and no part.
  const auto L = Build({Chain({{-5.0, 0.0, 0.0}, {5.0, 0.0, 0.0}}, false)},
                       {Owner(1, {{0, 0.0, 10.0}})}, 1.0, 8.0);
  const SegmentGrid grid(L.g.segments, 1.0);
  const auto cells = SubdivideElement(tri, 2, L.g, grid);
  CHECK((!cells.stop.ok && cells.parts.empty()));
}

TEST_CASE("IdentificationV2 P4 3: the Bernstein density and rho_max (C30)",
          "[identificationv2][Serial]")
{
  // A product of D linear factors in Bernstein form (their blossom by averaging over the
  // orders), its value against the product, its maximum on a leaf >= every sampled value
  // and on the whole triangle the largest coefficient.
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> U(0.0, 1.0), A(-0.4, 0.4);
  for (int D : {0, 1, 2, 4, 6})
  {
    std::vector<std::array<double, 3>> ell(static_cast<std::size_t>(D));
    for (auto &l : ell)
    {
      l = {1.0 + A(rng), 1.0 + A(rng), 1.0 + A(rng)};
    }
    BernsteinDensity rho{
        D, std::vector<double>(static_cast<std::size_t>((D + 1) * (D + 2) / 2))};
    for (int a1 = 0; a1 <= D; a1++)
    {
      for (int a2 = 0; a1 + a2 <= D; a2++)
      {
        // The blossom of a product of linear forms: the mean over the assignments of the
        // vertex indices (a0 zeros, a1 ones, a2 twos) to the factors.
        std::vector<int> idx;
        idx.insert(idx.end(), static_cast<std::size_t>(D - a1 - a2), 0);
        idx.insert(idx.end(), static_cast<std::size_t>(a1), 1);
        idx.insert(idx.end(), static_cast<std::size_t>(a2), 2);
        double sum = 0.0;
        int count = 0;
        do
        {
          double p = 1.0;
          for (int k = 0; k < D; k++)
          {
            p *= ell[static_cast<std::size_t>(k)]
                    [static_cast<std::size_t>(idx[static_cast<std::size_t>(k)])];
          }
          sum += p;
          count++;
        } while (std::next_permutation(idx.begin(), idx.end()));
        rho.c[BernsteinIndex(D, a1, a2)] = sum / count;
      }
    }
    auto value = [&](const std::array<double, 3> &l)
    {
      double p = 1.0;
      for (const auto &e : ell)
      {
        p *= e[0] * l[0] + e[1] * l[1] + e[2] * l[2];
      }
      return p;
    };
    const std::array<std::array<double, 3>, 3> leaf{
        {{0.6, 0.3, 0.1}, {0.5, 0.45, 0.05}, {0.55, 0.3, 0.15}}};
    const double m = BernsteinMaximum(rho, leaf);
    for (int i = 0; i < 200; i++)
    {
      double r1 = U(rng), r2 = U(rng);
      (r1 + r2 > 1.0) ? (r1 = 1.0 - r1, r2 = 1.0 - r2) : 0.0;
      std::array<double, 3> l{};
      for (int k = 0; k < 3; k++)
      {
        l[k] = (1.0 - r1 - r2) * leaf[0][k] + r1 * leaf[1][k] + r2 * leaf[2][k];
      }
      CHECK(std::fabs(BernsteinValue(rho, l) - value(l)) <= 1e-14 * value(l));
      CHECK(value(l) <= m * (1.0 + 1e-14));
    }
    const double whole =
        BernsteinMaximum(rho, {{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}});
    CHECK(whole == *std::max_element(rho.c.begin(), rho.c.end()));
    CHECK(m <= whole * (1.0 + 1e-14));
  }
}

TEST_CASE("IdentificationV2 P4 3: check L1's faces in an owner wall and in a wedge plane "
          "(C29, 4.6)",
          "[identificationv2][Serial]")
{
  const double s2 = std::sqrt(0.5);
  // A vertical face x = 0, z < 0 in the owner wall of a straight piece cut at x = 0: every
  // leaf whole or cut by the piercing point's disk, the half disk pi R^2 / 2 TIE to the +
  // side (owner 1: the piece runs along +x), U = 0, L1's 16 leaves and 6 cut.
  const auto W = Build({Chain({{-4.0, 0.0, 0.0}, {4.0, 0.0, 0.0}}, false)},
                       {Owner(1, {{0, 0.0, 4.0}}), Owner(2, {{0, 4.0, 8.0}})}, 1.0, 8.0);
  const auto tw =
      Run(W, L1Grid(-3.0, 3.0, -3.0, 0.0, 1.5, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}), 400.0);
  CheckPartition(tw);
  CHECK(tw.leaves == 16);
  CHECK(tw.cut == 6);
  CHECK(tw.Of(kPartUncertified) == 0.0);
  CHECK(std::fabs(tw.tie.at(W.Index(1)) - kPi / 2) <= 1e-12 * kPi);
  CHECK(std::fabs(tw.Of(W.Index(1)) - kPi / 2) <= 1e-12 * kPi);
  CHECK(tw.Of(W.Index(0)) == 0.0);
  CHECK((tw.wrong == 0 && tw.unresolved == 0));
  // A vertical face x + y = 0, z < 0 in the wedge plane of a corner whose owner changes:
  // the pieces are oblique to it (4.6), N's boundary there a conic: subdivided. L1 (rule
  // DWPT, version 7: no mirror): 72,352 leaves, U = 1.2069940567016602e-3 R^2. The owned +
  // TIE area and U bracket |N cap F| = pi (1 + sqrt 2) / 4 (a quarter disk of the node, a
  // quarter ellipse of the pieces); every owned part TIE (the face lies in the plane).
  const auto V = Build({Chain({{-4.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 4.0, 0.0}}, false)},
                       {Owner(1, {{0, 0.0, 4.0}}), Owner(2, {{0, 4.0, 8.0}})}, 1.0, 8.0);
  const auto tv =
      Run(V, L1Grid(-3.0, 3.0, -3.0, 0.0, 1.5, {s2, -s2, 0.0}, {0.0, 0.0, 1.0}), 200.0);
  CheckPartition(tv);
  CHECK(tv.leaves == 72352);
  const double U = tv.Of(kPartUncertified), n_f = kPi * (1.0 + std::sqrt(2.0)) / 4.0;
  CHECK(std::fabs(U - 1.2069940567016602e-3) <= 1e-12 * 1.2069940567016602e-3);
  CHECK(tv.Owned() <= n_f * (1.0 + 1e-12));
  CHECK(n_f <= (tv.Owned() + U) * (1.0 + 1e-12));
  double tie = 0.0;
  for (const auto &[o, a] : tv.tie)
  {
    tie += (o >= 0) ? a : 0.0;
  }
  CHECK(std::fabs(tie - tv.Owned()) <= 1e-12 * n_f);
  CHECK(tv.wrong == 0);
  CHECK(tv.unresolved == 0);
  CHECK(tv.mc > 0);
}

TEST_CASE(
    "IdentificationV2 P4 3: the reference's analytic regions (test_integration_exact)",
    "[identificationv2][Serial]")
{
  // A 20 x 10 rectangle, metal inside (its loop counter-clockwise), one owner: outside N =
  // P R + pi R^2 (Steiner), inside 2 R (w + h) - 4 R^2, to 1e-12 with U = 0; then the
  // loop's bottom side one owner, the rest another: outside side R + pi R^2 / 4 and (P -
  // side) R + 3 pi R^2 / 4 (the convex corners' wedges halved), inside 19 R^2 and 37 R^2
  // (the concave corners' squares halved by their bisectors). Generic meshes of 1.5 R
  // and 1.0 R, 3 seeds.
  const auto loop =
      Chain({{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}, {20.0, 10.0, 0.0}, {0.0, 10.0, 0.0}}, true);
  OwnerRecord whole = Owner(1, {{0, 0.0, 0.0}});
  whole.whole_loop = true;
  const auto L1o = Build({loop}, {whole}, 1.0, 30.0);
  const auto L2o =
      Build({loop}, {Owner(1, {{0, 0.0, 20.0}}), Owner(2, {{0, 20.0, 0.0}})}, 1.0, 30.0);
  for (double h : {1.5, 1.0})
  {
    for (std::uint64_t seed : {1u, 2u, 3u})
    {
      Triangles out, in = RectMesh(0.0, 20.0, 0.0, 10.0, h, seed);
      for (const auto &r : {std::array<double, 4>{-2.0, 22.0, -2.0, 0.0},
                            {-2.0, 22.0, 10.0, 12.0},
                            {-2.0, 0.0, 0.0, 10.0},
                            {20.0, 22.0, 0.0, 10.0}})
      {
        const auto m = RectMesh(r[0], r[1], r[2], r[3], h, seed + 10);
        out.insert(out.end(), m.begin(), m.end());
      }
      const auto o1 = Run(L1o, out, 2.0, seed), i1 = Run(L1o, in, 2.0, seed);
      const auto o2 = Run(L2o, out, 0.0, seed), i2 = Run(L2o, in, 0.0, seed);
      for (const auto *t : {&o1, &i1, &o2, &i2})
      {
        CheckPartition(*t);
        CHECK(t->Of(kPartUncertified) == 0.0);
        CHECK(t->area_checks == 0);
      }
      CHECK(std::fabs(o1.Owned() - (60.0 + kPi)) <= 1e-12 * (60.0 + kPi));
      CHECK(std::fabs(i1.Owned() - 56.0) <= 1e-12 * 56.0);
      CHECK(std::fabs(o2.Of(L2o.Index(0)) - (20.0 + kPi / 4)) <= 1e-12 * (60.0 + kPi));
      CHECK(std::fabs(o2.Of(L2o.Index(1)) - (40.0 + 3.0 * kPi / 4)) <=
            1e-12 * (60.0 + kPi));
      CHECK(std::fabs(i2.Of(L2o.Index(0)) - 19.0) <= 1e-12 * 56.0);
      CHECK(std::fabs(i2.Of(L2o.Index(1)) - 37.0) <= 1e-12 * 56.0);
      CHECK((o1.wrong == 0 && i1.wrong == 0 && o1.unresolved == 0 && i1.unresolved == 0));
    }
  }
}

TEST_CASE("IdentificationV2 P4 3: a regular 64-gon's bands (test_integration_exact)",
          "[identificationv2][Serial]")
{
  // The 64-gon of circumradius 6 (the reference's Point(0, 0).buffer(6, 16)), metal inside,
  // one owner (the whole loop): outside N = P R + pi R^2, inside P R - 64 R^2 tan(pi / 64),
  // to 1e-12, U = 0; inside a fan of 64 triangles from the centre (elements of 6 R),
  // outside a ring to circumradius 8.5, turned and shifted (X 5e3 R).
  const int n = 64;
  const Motion mo{0.37, {4321.5, -2876.25}};
  std::vector<Point3> P, Q;
  for (int k = 0; k < n; k++)
  {
    const double t = 2.0 * kPi * k / n;
    P.push_back(mo({6.0 * std::cos(t), 6.0 * std::sin(t), 0.0}));
    Q.push_back(mo({8.5 * std::cos(t), 8.5 * std::sin(t), 0.0}));
  }
  OwnerRecord whole = Owner(1, {{0, 0.0, 0.0}});
  whole.whole_loop = true;
  const auto L = Build({Chain(P, true)}, {whole}, 1.0, 5300.0);
  Triangles in, out;
  for (int k = 0; k < n; k++)
  {
    const int j = (k + 1) % n;
    in.push_back({mo({0.0, 0.0, 0.0}), P[k], P[j]});
    out.push_back({P[k], Q[k], Q[j]});
    out.push_back({P[k], Q[j], P[j]});
  }
  const double perim = 2.0 * n * 6.0 * std::sin(kPi / n);
  const auto ti = Run(L, in, 1.0), to = Run(L, out, 1.0);
  for (const auto *t : {&ti, &to})
  {
    CheckPartition(*t);
    CHECK(t->Of(kPartUncertified) == 0.0);
    CHECK((t->wrong == 0 && t->unresolved == 0));
  }
  CHECK(std::fabs(to.Owned() - (perim + kPi)) <= 1e-12 * (perim + kPi));
  CHECK(std::fabs(ti.Owned() - (perim - n * std::tan(kPi / n))) <= 1e-12 * perim);
}

TEST_CASE(
    "IdentificationV2 P4 3: a dense layout against the point API (test_integration_exact "
    "l.56-67; M13)",
    "[identificationv2][Serial]")
{
  // The reference's dense layout at its R = 1.9: a notched strip (box(0, 0, 30, 4) minus
  // box(10, 2, 13, 4)) of three owners and a strip box(0, 5.2, 30, 8) of one, 1.2 apart:
  // every Monte Carlo point's label in the parts = the point API's owner (0 wrong), U (the
  // notch's three-site point of sites with no common node, C8) below 1e-3 of the owned
  // area. Faces: the gap and the metal, in convex rectangles, meshes of 1.5 and 1.0 R.
  const double R = 1.9;
  const auto s1 = Chain({{0.0, 0.0, 0.0},
                         {30.0, 0.0, 0.0},
                         {30.0, 4.0, 0.0},
                         {13.0, 4.0, 0.0},
                         {13.0, 2.0, 0.0},
                         {10.0, 2.0, 0.0},
                         {10.0, 4.0, 0.0},
                         {0.0, 4.0, 0.0}},
                        true);
  const auto s2 =
      Chain({{0.0, 5.2, 0.0}, {30.0, 5.2, 0.0}, {30.0, 8.0, 0.0}, {0.0, 8.0, 0.0}}, true);
  OwnerRecord d = Owner(4, {{1, 0.0, 0.0}});
  d.whole_loop = true;
  const auto L = Build({s1, s2},
                       {Owner(1, {{0, 0.0, 34.0}}), Owner(2, {{0, 34.0, 58.0}}),
                        Owner(3, {{0, 58.0, 0.0}}), d},
                       R, 40.0);
  const std::vector<std::array<double, 4>> gap{
      {-4.0, 34.0, -4.0, 0.0}, {-4.0, 34.0, 8.0, 12.0}, {-4.0, 0.0, 0.0, 8.0},
      {30.0, 34.0, 0.0, 8.0},  {0.0, 30.0, 4.0, 5.2},   {10.0, 13.0, 2.0, 4.0}},
      metal{{0.0, 10.0, 0.0, 4.0},
            {10.0, 13.0, 0.0, 2.0},
            {13.0, 30.0, 0.0, 4.0},
            {0.0, 30.0, 5.2, 8.0}};
  for (double h : {1.5 * R, 1.0 * R})
  {
    for (const auto *face : {&gap, &metal})
    {
      Triangles T;
      for (const auto &r : *face)
      {
        const auto m = RectMesh(r[0], r[1], r[2], r[3], h, 7);
        T.insert(T.end(), m.begin(), m.end());
      }
      const auto t = Run(L, T, 200.0, 5);
      CheckPartition(t);
      CHECK(t.wrong == 0);
      CHECK(t.unresolved == 0);
      CHECK(t.Of(kPartUncertified) <= 1e-3 * t.Owned());
      CHECK(t.b_int <= 1.5 * t.Of(kPartUncertified) + 1e-300);
      WARN("dense layout h " << h << ": U " << t.Of(kPartUncertified) << " owned "
                             << t.Owned() << " leaves " << t.leaves << " roots " << t.roots
                             << " mc " << t.mc);
      CHECK(t.mc > 0);
    }
  }
}

namespace
{

using Density2 = double (*)(double, double);

// A rectangle's integral of a polynomial of degree <= 15 by the tensor Gauss rule (exact).
double RectIntegral(Density2 f, double x0, double x1, double y0, double y1)
{
  double s = 0.0;
  for (const auto &[u, wu] : Gauss(8))
  {
    for (const auto &[v, wv] : Gauss(8))
    {
      s += wu * wv * f(x0 + u * (x1 - x0), y0 + v * (y1 - y0));
    }
  }
  return s * (x1 - x0) * (y1 - y0);
}

// A sector's integral (centre c, radius w, angles t0..t1) in polar coordinates: Gauss in r
// (8 points: exact for degree <= 14 in r) and 40 points a quarter turn in the angle (a
// trigonometric polynomial of degree <= 6: an error below 1e-16 of the integral).
double SectorIntegral(Density2 f, double cx, double cy, double w, double t0, double t1)
{
  double s = 0.0;
  const int n = static_cast<int>(std::ceil(40.0 * std::fabs(t1 - t0) / (kPi / 2)));
  for (const auto &[u, wu] : Gauss(n))
  {
    const double t = t0 + u * (t1 - t0);
    for (const auto &[v, wv] : Gauss(8))
    {
      const double r = v * w;
      s += wu * wv * r * f(cx + r * std::cos(t), cy + r * std::sin(t));
    }
  }
  return s * (t1 - t0) * w;
}

// A face's energies by label (design note 4.7, 10.2 T14 ported by P4-R34): OUTSIDE, owned
// (TIE included) and UNCERTIFIED, a density of the plan evaluated at the samples (rules of
// degree D).
struct Energies
{
  double out = 0.0, in = 0.0, unc = 0.0;
};
Energies FaceEnergies(const Layout &L, const Triangles &T, int D, Density2 f)
{
  Energies e;
  const SegmentGrid grid(L.g.segments, L.g.R);
  const PieceRules rules = MfemRules(D);
  std::vector<OwnedSample> s;
  for (const auto &tri : T)
  {
    const auto cells = SubdivideElement(tri, 1, L.g, grid);
    s.clear();
    AppendElementSamples(cells, rules, s);
    for (const auto &q : s)
    {
      const auto X = FromFace(cells.frames[static_cast<std::size_t>(q.triangle)], q.x);
      double &to = (q.owner == kPartOutside) ? e.out : (q.owner >= 0) ? e.in : e.unc;
      to += q.weight * f(X[0], X[1]);
    }
  }
  return e;
}

double Constant(double, double)
{
  return 1.0;
}
double Quadratic(double x, double y)
{
  return 1.0 + 0.01 * x + 0.02 * y * y;
}
// Degree 6, large near the rectangle's sides (inside N of the inner face), small inside.
double InnerSix(double x, double y)
{
  const double q = (x - 10.0) * (x - 10.0) / 100.0 + (y - 5.0) * (y - 5.0) / 25.0;
  return 4.0 * q * q * q;
}
// Degree 6, 1 at the bottom side y = 0, 1 / 64 at y = -1 (N's outer edge), 0 at y = -2.
double BandSix(double, double y)
{
  return std::pow((y + 2.0) / 2.0, 6);
}

}  // namespace

TEST_CASE("IdentificationV2 P4 3: E_out of polynomial densities and the identity (T14 by "
          "P4-R34; test_partition l.64-90)",
          "[identificationv2][Serial]")
{
  // The 20 x 10 rectangle, R = 1, one owner, rules of degree 6 (Order 4's highest): on the
  // inner face E_out = the integral over [1, 19] x [1, 9]; on the outer bottom band [-2,
  // 22] x [-2, 0] E_out = the band's integral minus the strip [0, 20] x [-1, 0] and two
  // quarter disks; each to 1e-12, and E_in + E_out = the face's integral to 1e-12 (U = 0).
  const auto loop =
      Chain({{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}, {20.0, 10.0, 0.0}, {0.0, 10.0, 0.0}}, true);
  OwnerRecord whole = Owner(1, {{0, 0.0, 0.0}});
  whole.whole_loop = true;
  const auto L = Build({loop}, {whole}, 1.0, 30.0);
  for (std::uint64_t seed : {1u, 2u})
  {
    const auto inner = RectMesh(0.0, 20.0, 0.0, 10.0, 1.5, seed),
               band = RectMesh(-2.0, 22.0, -2.0, 0.0, 1.5, seed + 10);
    for (Density2 f : {&Constant, &Quadratic, &InnerSix})
    {
      const auto e = FaceEnergies(L, inner, 6, f);
      const double total = RectIntegral(f, 0.0, 20.0, 0.0, 10.0),
                   out = RectIntegral(f, 1.0, 19.0, 1.0, 9.0);
      CHECK(std::fabs(e.out - out) <= 1e-12 * total);
      CHECK(std::fabs(e.in + e.out - total) <= 1e-12 * total);
      CHECK(e.unc == 0.0);
    }
    for (Density2 f : {&Constant, &Quadratic, &BandSix})
    {
      const auto e = FaceEnergies(L, band, 6, f);
      const double total = RectIntegral(f, -2.0, 22.0, -2.0, 0.0),
                   in = RectIntegral(f, 0.0, 20.0, -1.0, 0.0) +
                        SectorIntegral(f, 0.0, 0.0, 1.0, kPi, 1.5 * kPi) +
                        SectorIntegral(f, 20.0, 0.0, 1.0, 1.5 * kPi, 2.0 * kPi);
      CHECK(std::fabs(e.out - (total - in)) <= 1e-12 * total);
      CHECK(std::fabs(e.in - in) <= 1e-12 * total);
      CHECK(std::fabs(e.in + e.out - total) <= 1e-12 * total);
      CHECK(e.unc == 0.0);
    }
  }
}

TEST_CASE("IdentificationV2 P4 3: the signed outside of a sliver is bounded (P4-R34 (3))",
          "[identificationv2][Serial]")
{
  // One leaf of a chain end's disk (R = 1): two vertices on the circle at -0.6 and 0.6 rad,
  // the third at 1 + 5.5e-6 on the axis, so that the outside is a sliver of 1e-9 of the
  // leaf. The outside part (the leaf minus its inside, W12) against the sliver's integral
  // in polar coordinates (r from 1 to each edge, Gauss in r exact, 40 points in the angle):
  // within 1e-14 of the leaf's own integral (the bound, NOTES C35), for a constant, a
  // quadratic and a degree-6 non-negative density, at the origin and turned and shifted; a
  // non-negative density's outside part never below minus that bound.
  double worst = 0.0;
  for (const Motion mo : {Motion{}, Motion{0.83, {4000.25, -3000.5}}})
  {
    const auto end = Chain({mo({0.0, 0.0, 0.0}), mo({-5.0, 0.0, 0.0})}, false);
    const auto L = Build({end}, {Owner(1, {{0, 0.0, end.length}})}, 1.0, 5000.0);
    const Point3 A = mo({std::cos(-0.6), std::sin(-0.6), 0.0}),
                 B = mo({1.0 + 5.5e-6, 0.0, 0.0}),
                 C = mo({std::cos(0.6), std::sin(0.6), 0.0});
    // The sliver in the case's own frame: the angles where the edges A-B and C-B leave the
    // circle, then r from 1 to the edge.
    const Point2 a{std::cos(-0.6), std::sin(-0.6)}, b{1.0 + 5.5e-6, 0.0},
        c{std::cos(0.6), std::sin(0.6)};
    auto exit_angle = [&](const Point2 &p)
    {
      const Point2 d{b[0] - p[0], b[1] - p[1]};
      const double s = -2.0 * (p[0] * d[0] + p[1] * d[1]) / (d[0] * d[0] + d[1] * d[1]);
      return std::atan2(p[1] + s * d[1], p[0] + s * d[0]);
    };
    for (Density2 f : {&Constant, &Quadratic, &BandSix})
    {
      // The density of the plan read in the case's frame (turned, not shifted).
      auto g = [&](double x, double y)
      {
        const double ct = std::cos(mo.turn), st = std::sin(mo.turn);
        return f(ct * x - st * y, st * x + ct * y);
      };
      auto part = [&](const Point2 &p, double t0, double t1)
      {
        const Point2 d{b[0] - p[0], b[1] - p[1]};
        double s = 0.0;
        for (const auto &[u, wu] : Gauss(40))
        {
          const double t = t0 + u * (t1 - t0), ct = std::cos(t), st = std::sin(t);
          const double re = Cross(p, d) / Cross({ct, st}, d);
          for (const auto &[v, wv] : Gauss(8))
          {
            const double r = 1.0 + v * (re - 1.0);
            s += wu * wv * (t1 - t0) * (re - 1.0) * r * g(r * ct, r * st);
          }
        }
        return s;
      };
      const double sliver = part(a, exit_angle(a), 0.0) + part(c, 0.0, exit_angle(c));
      double leaf = 0.0;
      const Point2 e1{b[0] - a[0], b[1] - a[1]}, e2{c[0] - a[0], c[1] - a[1]};
      for (const auto &[u, wu] : Gauss(8))
      {
        for (const auto &[v, wv] : Gauss(8))
        {
          const double s = u, t = v * (1.0 - u);
          leaf += wu * wv * (1.0 - u) * Cross(e1, e2) *
                  g(a[0] + s * e1[0] + t * e2[0], a[1] + s * e1[1] + t * e2[1]);
        }
      }
      const SegmentGrid grid(L.g.segments, 1.0);
      const auto cells = SubdivideElement(std::vector<Point3>{A, B, C}, 1, L.g, grid);
      std::vector<OwnedSample> s;
      AppendElementSamples(cells, MfemRules(6), s);
      // The density read at each sample through its barycentric coordinates on the leaf (as
      // the mesh unit reads a field through the element's reference map), in the case's own
      // frame: no cancellation of the shift.
      const auto T = FlatTriangles(std::vector<Point3>{A, B, C}, 1, L.g.delta).triangles[0];
      std::array<Point2, 3> local{};
      for (int k = 0; k < 3; k++)
      {
        local[k] = (T[k] == A) ? a : (T[k] == B) ? b : c;
      }
      double out = 0.0;
      for (const auto &q : s)
      {
        const auto l = FaceBarycentric(cells.roots[0], q.x);
        const double x = l[0] * local[0][0] + l[1] * local[1][0] + l[2] * local[2][0],
                     y = l[0] * local[0][1] + l[1] * local[1][1] + l[2] * local[2][1];
        out += (q.owner == kPartOutside) ? q.weight * g(x, y) : 0.0;
      }
      CHECK(cells.cut_leaves == 1);
      CHECK(sliver > 0.5e-9 * leaf);
      CHECK(sliver < 2e-9 * leaf);
      CHECK(std::fabs(out - sliver) <= 1e-14 * leaf);
      CHECK(out >= -1e-14 * leaf);
      worst = std::max(worst, std::fabs(out - sliver) / leaf);
    }
  }
  WARN("the sliver's outside part: largest error " << worst << " of the leaf's integral");
}

namespace
{

// A convex face part (plan, counter-clockwise): the square [-b, b]^2 on the left of each
// directed line (a point, a direction).
std::vector<Point2> Part(double b, const std::vector<std::array<Point2, 2>> &lines)
{
  std::vector<Point2> q{{-b, -b}, {b, -b}, {b, b}, {-b, b}};
  for (const auto &[p, d] : lines)
  {
    const double n = std::hypot(d[0], d[1]);
    q = SplitPolygon(q, {{-d[1] / n, d[0] / n}, (d[1] * p[0] - d[0] * p[1]) / n}).plus;
  }
  return q;
}

Point2 Dir(double t)
{
  return {std::cos(t), std::sin(t)};
}

// CHECK L8's NODE CLASSES PORTED (design note 4.8 (2)-(3), 10.2): a case's chains and
// owners (span ends as kept-node indices) in its own frame, its faces as convex parts at
// height H, meshed generically at cells of 1.5 and 1.0 R with 3 seeds each, the case turned
// at random and shifted by about 5e3 R: every face's partition, 0 wrong owners against the
// point API, every Monte Carlo point resolved; returns the tallies' sums (U, split roots,
// leaves, area-check splits).
struct NodeCase
{
  std::vector<std::vector<Point3>> chains;
  std::vector<bool> closed;
  std::vector<OwnerRecord> owners;
  std::vector<std::vector<Point2>> faces;
  double H = 0.0;
  std::int64_t split_roots = 0;  // the roots 4.3b's rule splits (two active kept nodes)
};
Tally RunNodeCase(const NodeCase &c, std::uint64_t seed0)
{
  Tally sum;
  for (double h : {1.5, 1.0})
  {
    for (std::uint64_t seed = seed0; seed < seed0 + 3; seed++)
    {
      std::mt19937_64 rng(seed);
      std::uniform_real_distribution<double> U(0.0, 1.0);
      const Motion mo{2.0 * kPi * U(rng),
                      {4500.0 + 1000.0 * U(rng), -4500.0 - 1000.0 * U(rng)}};
      std::vector<KeptChain> chains;
      for (std::size_t k = 0; k < c.chains.size(); k++)
      {
        std::vector<Point3> p;
        for (const auto &x : c.chains[k])
        {
          p.push_back(mo(x));
        }
        chains.push_back(Chain(p, c.closed[k]));
      }
      // The spans' ends are kept-node indices of the case, read as the moved chains' stored
      // xi (bit for bit, as the load check requires: NOTES W3).
      auto owners = c.owners;
      for (auto &o : owners)
      {
        for (auto &sp : o.spans)
        {
          const auto &ch = chains[static_cast<std::size_t>(sp.chain)];
          auto xi = [&](double i)
          {
            const auto k = static_cast<std::size_t>(i);
            return (k < ch.xi.size()) ? ch.xi[k] : ch.length;
          };
          sp.t0 = o.whole_loop ? 0.0 : xi(sp.t0);
          sp.t1 = o.whole_loop ? 0.0 : xi(sp.t1);
        }
      }
      const auto L = Build(chains, owners, 1.0, 5600.0);
      Triangles T;
      for (const auto &face : c.faces)
      {
        for (const auto &t : ClippedMesh(face, h, seed * 7 + 1, c.H))
        {
          T.push_back({mo(t[0]), mo(t[1]), mo(t[2])});
        }
      }
      const auto t = Run(L, T, 300.0, seed);
      CheckPartition(t);
      CHECK(t.wrong == 0);
      CHECK(t.brute_wrong == 0);
      CHECK(t.unresolved == 0);
      CHECK(t.band_fail == 0);
      sum.band_points += t.band_points;
      sum.band_strip += t.band_strip;
      sum.band_fail += t.band_fail;
      sum.strips += t.strips;
      sum.strip_sum += t.strip_sum;
      sum.strip_max = std::max(sum.strip_max, t.strip_max);
      sum.strip_ratio = std::max(sum.strip_ratio, t.strip_ratio);
      // POINTS PLACED ON EVERY KEPT NODE'S NORMAL LINES (P4-R35..R37, the domination
      // family): at d = 0.2, 0.5, 0.8 R on both sides, offsets k delta (k = -3..3) and
      // +-0.3, +-0.95 of sqrt(2 d delta) along the piece: API = cut, except within delta of
      // a wall through a node whose owner changes (the named strip).
      const SegmentGrid grid(L.g.segments, L.g.R);
      std::map<std::size_t, ElementCells> cache;
      for (std::size_t k = 0; k < c.chains.size(); k++)
      {
        const auto &P = c.chains[k];
        for (std::size_t i = 0; i < P.size(); i++)
        {
          const Point3 V = mo(P[i]);
          std::vector<std::int32_t> at;
          for (const auto &sg : L.g.segments)
          {
            (sg.a == V || sg.b == V) ? at.push_back(sg.owner) : void();
          }
          const bool change =
              std::any_of(at.begin(), at.end(), [&](std::int32_t o) { return o != at[0]; });
          for (std::size_t j : {i + P.size() - 1, i + 1})
          {
            const auto &Q = P[j % P.size()];
            if ((!c.closed[k] && (j == i + P.size() - 1 ? i == 0 : i + 1 == P.size())) ||
                &Q == &P[i])
            {
              continue;
            }
            const double dx = Q[0] - P[i][0], dy = Q[1] - P[i][1], n = std::hypot(dx, dy);
            const Point2 u{dx / n, dy / n};
            for (double d : {0.2, 0.5, 0.8})
            {
              const double w = std::sqrt(2.0 * d * L.g.delta);
              for (double side : {-1.0, 1.0})
              {
                for (double off : {-3.0 * L.g.delta, -2.0 * L.g.delta, -L.g.delta, 0.0,
                                   L.g.delta, 2.0 * L.g.delta, 3.0 * L.g.delta, -0.95 * w,
                                   -0.3 * w, 0.3 * w, 0.95 * w})
                {
                  const Point3 X = mo({P[i][0] - side * d * u[1] + off * u[0],
                                       P[i][1] + side * d * u[0] + off * u[1], c.H});
                  for (std::size_t e = 0; e < T.size(); e++)
                  {
                    const auto &tr = T[e];
                    const Point2 a{tr[0][0], tr[0][1]}, b{tr[1][0], tr[1][1]},
                        cc{tr[2][0], tr[2][1]}, x{X[0], X[1]};
                    const double s0 = Area2(a, b, x), s1 = Area2(b, cc, x),
                                 s2 = Area2(cc, a, x);
                    if (!((s0 > 0 && s1 > 0 && s2 > 0) || (s0 < 0 && s1 < 0 && s2 < 0)))
                    {
                      continue;
                    }
                    if (!cache.count(e))
                    {
                      cache.emplace(e, SubdivideElement(tr, 1, L.g, grid));
                    }
                    const auto &cells = cache.at(e);
                    const Point2 z = InFace(cells.frames[0], X);
                    std::map<std::int32_t, double> net;
                    for (const auto &p : cells.parts)
                    {
                      InRegion(p.cut.region, z) ? void(net[p.cut.owner] += p.cut.sign)
                                                : void();
                    }
                    std::int32_t label = -3, found = 0;
                    for (const auto &[o, v] : net)
                    {
                      (v > 0.5) ? (label = o, found++) : 0;
                    }
                    // Exactly on the line (off 0) a point may lie on a wall between two
                    // parts, where the cut has no label (measure zero): not compared. Else
                    // a difference must lie inside a tie band (|d_cut - d_API| <= delta),
                    // and none at the sqrt(2 d delta) offsets (the domination family:
                    // P4-R35, R36).
                    if (off == 0.0)
                    {
                      break;
                    }
                    const std::int32_t api = OwnerOfPoint(L.g, grid, X).owner;
                    const bool differ =
                        label != kPartUncertified && found == 1 && label != api;
                    const bool fail =
                        found != 1 ||
                        (differ && (std::fabs(off) > 3.5 * L.g.delta ||
                                    std::fabs(OwnerDistance(L.g, label, X) -
                                              OwnerDistance(L.g, api, X)) > L.g.delta));
                    sum.band_points++;
                    sum.band_strip += (differ && !fail) ? 1 : 0;
                    sum.band_fail += fail ? 1 : 0;
                    CHECK(!fail);
                    (void)change;
                    break;
                  }
                }
              }
            }
          }
        }
      }
      sum.area[kPartUncertified] += t.Of(kPartUncertified);
      sum.split_roots += t.split_roots;
      sum.leaves += t.leaves;
      sum.roots += t.roots;
      sum.area_checks += t.area_checks;
      sum.mc += t.mc;
      sum.wrong += t.wrong;
    }
  }
  return sum;
}

OwnerRecord WholeLoopOwner(std::int64_t id, std::int32_t chain)
{
  OwnerRecord o = Owner(id, {{chain, 0.0, 0.0}});
  o.whole_loop = true;
  return o;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 P4 3: check L8's node classes on generic meshes at 5e3 R (4.3b; "
    "T-OBLIQUE-T)",
    "[identificationv2][Serial]")
{
  // T nodes (the stem at 90, 70 and 30 deg: one owner, the stem another, three owners), the
  // k = 3 arrow, the owner change at a nearly straight node (1e-3, 0.1, 0.5 rad), the one-
  // owner node (1e-5, 1e-3 rad), the 90-deg corner (one owner and a change at it), the
  // strip end (w = 0.8 R): 0 wrong owners, U = 0, no root split (leaves = roots; the strip
  // end: at most one a mesh, L8's 4 of 1,454: two active kept nodes), no area check.
  const Point3 O{0.0, 0.0, 0.0};
  const Point2 o{0.0, 0.0}, E{1.0, 0.0}, Wd{-1.0, 0.0}, S{0.0, -1.0}, Nd{0.0, 1.0};
  std::vector<NodeCase> cases;
  for (double phi : {kPi / 2, 70.0 * kPi / 180, 30.0 * kPi / 180})
  {
    const std::vector<std::vector<Point3>> ch{
        {{-12.0, 0.0, 0.0}, O, {12.0, 0.0, 0.0}},
        {O, {12.0 * std::cos(phi), 12.0 * std::sin(phi), 0.0}}};
    const std::vector<std::vector<Point2>> faces{
        Part(3.0, {{o, Wd}}), Part(3.0, {{o, E}, {o, {-std::cos(phi), -std::sin(phi)}}}),
        Part(3.0, {{o, Dir(phi)}, {o, E}})};
    cases.push_back(
        {ch, {false, false}, {Owner(1, {{0, 0.0, 2.0}, {1, 0.0, 1.0}})}, faces});
    cases.push_back({ch,
                     {false, false},
                     {Owner(1, {{0, 0.0, 2.0}}), Owner(2, {{1, 0.0, 1.0}})},
                     faces});
    cases.push_back(
        {ch,
         {false, false},
         {Owner(1, {{0, 0.0, 1.0}}), Owner(3, {{0, 1.0, 2.0}}), Owner(2, {{1, 0.0, 1.0}})},
         faces});
  }
  const double d35 = 35.0 * kPi / 180, d70 = 70.0 * kPi / 180;
  const std::vector<std::vector<Point3>> arrow{
      {O, {12.0, 0.0, 0.0}},
      {O, {12.0 * std::cos(d35), 12.0 * std::sin(d35), 0.0}},
      {O, {12.0 * std::cos(d70), 12.0 * std::sin(d70), 0.0}}};
  const std::vector<std::vector<Point2>> arrow_faces{
      Part(3.0, {{o, E}, {o, Dir(d35 + kPi)}}),
      Part(3.0, {{o, Dir(d35)}, {o, Dir(d70 + kPi)}}), Part(3.0, {{o, Dir(d70)}}),
      Part(3.0, {{o, Dir(250.0 * kPi / 180)}, {o, Dir(140.0 * kPi / 180)}}),
      Part(3.0, {{o, Dir(320.0 * kPi / 180)}, {o, Wd}})};
  cases.push_back({arrow,
                   {false, false, false},
                   {Owner(1, {{0, 0.0, 1.0}, {1, 0.0, 1.0}, {2, 0.0, 1.0}})},
                   arrow_faces});
  cases.push_back(
      {arrow,
       {false, false, false},
       {Owner(1, {{0, 0.0, 1.0}}), Owner(2, {{1, 0.0, 1.0}}), Owner(3, {{2, 0.0, 1.0}})},
       arrow_faces});
  for (const auto &[theta, change] : std::vector<std::pair<double, bool>>{
           {1e-3, true}, {0.1, true}, {0.5, true}, {1e-5, false}, {1e-3, false}})
  {
    const double b = theta / 2;
    const std::vector<std::vector<Point3>> ch{
        {{-12.0 * std::cos(b), 12.0 * std::sin(b), 0.0},
         O,
         {12.0 * std::cos(b), 12.0 * std::sin(b), 0.0}}};
    const std::vector<std::vector<Point2>> faces{
        Part(3.0, {{o, Dir(b)}, {o, Dir(-b)}}),
        Part(3.0, {{o, Dir(1.5 * kPi + 0.3)}, {o, Dir(b + kPi)}}),
        Part(3.0, {{o, Dir(kPi - b)}, {o, Dir(0.5 * kPi + 0.3)}})};
    cases.push_back({ch,
                     {false},
                     change ? std::vector<OwnerRecord>{Owner(1, {{0, 0.0, 1.0}}),
                                                       Owner(2, {{0, 1.0, 2.0}})}
                            : std::vector<OwnerRecord>{Owner(1, {{0, 0.0, 2.0}})},
                     faces});
  }
  const std::vector<std::vector<Point3>> corner{{{12.0, 0.0, 0.0}, O, {0.0, 12.0, 0.0}}};
  const std::vector<std::vector<Point2>> corner_faces{
      Part(3.0, {{o, E}, {o, S}}), Part(3.0, {{o, Nd}, {o, Dir(20.0 * kPi / 180)}}),
      Part(3.0, {{o, Dir(200.0 * kPi / 180)}, {o, Wd}})};
  cases.push_back({corner, {false}, {Owner(1, {{0, 0.0, 2.0}})}, corner_faces});
  cases.push_back({corner,
                   {false},
                   {Owner(1, {{0, 0.0, 1.0}}), Owner(2, {{0, 1.0, 2.0}})},
                   corner_faces});
  const Point2 top{0.0, 0.8};
  cases.push_back(
      {{{{-12.0, 0.0, 0.0}, O, {0.0, 0.8, 0.0}, {-12.0, 0.8, 0.0}}},
       {true},
       {WholeLoopOwner(1, 0)},
       {Part(3.0, {{o, E}, {o, Nd}, {top, Wd}}),
        Part(3.0, {{o, S}, {o, Dir(-70.0 * kPi / 180)}, {top, Dir(250.0 * kPi / 180)}}),
        Part(3.0, {{o, Wd}, {o, Dir(110.0 * kPi / 180)}}),
        Part(3.0, {{top, E}, {top, Dir(70.0 * kPi / 180)}})},
       0.0,
       6});
  std::uint64_t seed = 100;
  for (std::size_t k = 0; k < cases.size(); k++)
  {
    INFO("node class case " << k);
    const auto &c = cases[k];
    const auto t = RunNodeCase(c, seed += 10);
    WARN("node class case " << k << ": U " << t.Of(kPartUncertified) << ", split roots "
                            << t.split_roots << ", band points " << t.band_points
                            << ", in-band " << t.band_strip << ", strips " << t.strips
                            << ", widest " << t.strip_max << " delta, mean width "
                            << (t.strips ? t.strip_sum / t.strips : 0.0) << " R");
    CHECK(t.band_fail == 0);
    CHECK(t.Of(kPartUncertified) == 0.0);
    CHECK(t.split_roots <= c.split_roots);
    CHECK((c.split_roots > 0 || t.leaves == t.roots));
    CHECK(t.area_checks == 0);
  }
}

namespace
{

// The cut's label at a point of a triangle element (the net owner of the parts holding it).
std::int32_t CutLabel(const OwnerGeometry &g, const SegmentGrid &grid,
                      const std::array<Point3, 3> &tri, const Point3 &X)
{
  const auto cells = SubdivideElement(tri, 1, g, grid);
  const Point2 x = InFace(cells.frames[0], X);
  std::map<std::int32_t, double> net;
  for (const auto &p : cells.parts)
  {
    InRegion(p.cut.region, x) ? void(net[p.cut.owner] += p.cut.sign) : void();
  }
  std::int32_t label = -3;
  for (const auto &[o, v] : net)
  {
    label = (v > 0.5) ? o : label;
  }
  return label;
}

}  // namespace

TEST_CASE("IdentificationV2 P4 3: a dominated candidate is no tie partner (P4-R35; T band)",
          "[identificationv2][Serial]")
{
  // A chain A through O (a vertex: both its pieces end at O; or O an interior point of its
  // one piece) and a chain B ending at O on A's left, two owners, B's key smaller (B from
  // (-6, 5)) or larger (B from (0, 5)). A point (t, -d) on A's straight side, d = 0.3, 0.6,
  // 0.9 R, |t| = 0.3, 0.6, 0.95 of the old band's half width sqrt(2 d delta) on both sides:
  // its nearest point is A's piece; B's end O is dominated (P4-R35): the point API's owner
  // and the cut's label are A's. Exactly on O's normal line (t = 0) the tie stays as it
  // was: at A's vertex every foot is O (the wedge: B's line is the nearest, 3.3); at A's
  // interior point A's foot is O inside its piece and B's end O: the medial tie, the
  // smaller index.
  for (bool vertex : {true, false})
  {
    for (const Point3 b0 : {Point3{-6.0, 5.0, 0.0}, Point3{0.0, 5.0, 0.0}})
    {
      const auto A =
          vertex ? Chain({{-5.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}}, false)
                 : Chain({{-5.0, 0.0, 0.0}, {5.0, 0.0, 0.0}}, false);
      const auto B = Chain({b0, {0.0, 0.0, 0.0}}, false);
      const auto L =
          Build({A, B}, {Owner(1, {{0, 0.0, A.length}}), Owner(2, {{1, 0.0, B.length}})},
                1.0, 8.0);
      const SegmentGrid grid(L.g.segments, 1.0);
      const std::int32_t a = L.Index(0), b = L.Index(1);
      CHECK(((b0[0] < -5.0) == (b < a)));
      for (double d : {0.3, 0.6, 0.9})
      {
        const double w = std::sqrt(2.0 * d * L.g.delta);
        const std::array<Point3, 3> tri{Point3{-0.4, -d - 0.3, 0.0},
                                        Point3{0.5, -d - 0.2, 0.0},
                                        Point3{0.05, -d + 0.25, 0.0}};
        for (double f : {-0.95, -0.6, -0.3, 0.3, 0.6, 0.95})
        {
          const Point3 X{f * w, -d, 0.0};
          CHECK(OwnerOfPoint(L.g, grid, X).owner == a);
          CHECK(CutLabel(L.g, grid, tri, X) == a);
        }
        const Point3 X0{0.0, -d, 0.0};
        CHECK(OwnerOfPoint(L.g, grid, X0).owner == (vertex ? b : std::min(a, b)));
      }
    }
  }
}

TEST_CASE("IdentificationV2 P4 3: jogs, two nodes turning the same way, the near-line jog, "
          "the gap class (T-SBEND; M31)",
          "[identificationv2][Serial]")
{
  // Check L8's jog (4.8 (2)): p_a from -x to v1 = O, p_s of length s turning right by th to
  // v2, p_b back to +x (or right again: the same way); one owner or one a piece; the face
  // above (split at v1's reflex angle by a ray) and below (split at v2's): 0 wrong, U = 0,
  // the roots split only by 4.3b's rule. The near-line jog (P4-R27, C24): s = f delta with
  // s sin(th) = delta / 2 (f 0.5, 2, 10) or (1 + f) delta / 2 (f 2, 10): 0 wrong, U
  // reported. The gap class at its maxima (4.8 (3)): a node turning 0.03 rad facing another
  // owner's edge across 1.5 R (the inner side), and across 2 R of one owner: 0 wrong, U =
  // 0.
  const Point2 o{0.0, 0.0}, E{1.0, 0.0}, Wd{-1.0, 0.0};
  const double delta = FilterTolerance(5600.0, 1.0);
  struct Jog
  {
    double s, th;
    bool same, three, out, near;
  };
  std::vector<Jog> jogs;
  for (double sl : {0.05, 0.3, 0.6})
  {
    for (double th : {0.2, kPi / 2})
    {
      for (int k = 0; k < 4; k++)
      {
        jogs.push_back({sl, th, false, k % 2 == 1, k / 2 == 1, false});
      }
    }
  }
  for (double sl : {0.05, 0.3})
  {
    for (double th : {0.5, kPi / 2})
    {
      for (int k = 0; k < 4; k++)
      {
        jogs.push_back({sl, th, true, k % 2 == 1, k / 2 == 1, false});
      }
    }
  }
  for (const auto &[f, th] :
       std::vector<std::pair<double, double>>{{0.5, kPi / 2},
                                              {2.0, std::asin(0.25)},
                                              {10.0, std::asin(0.05)},
                                              {2.0, std::asin(0.75)},
                                              {10.0, std::asin(0.55)}})
  {
    for (int k = 0; k < 4; k++)
    {
      jogs.push_back({f * delta, th, false, k % 2 == 1, k / 2 == 1, true});
    }
  }
  std::uint64_t seed = 300;
  for (const auto &j : jogs)
  {
    const Point2 v2{j.s * std::cos(-j.th), j.s * std::sin(-j.th)};
    const double tb = j.same ? -2.0 * j.th : 0.0;
    const Point3 V2{v2[0], v2[1], 0.0};
    NodeCase c{{{{-12.0, 0.0, 0.0},
                 {0.0, 0.0, 0.0},
                 V2,
                 {v2[0] + 12.0 * std::cos(tb), v2[1] + 12.0 * std::sin(tb), 0.0}}},
               {false},
               j.three ? std::vector<OwnerRecord>{Owner(1, {{0, 0.0, 1.0}}),
                                                  Owner(2, {{0, 1.0, 2.0}}),
                                                  Owner(3, {{0, 2.0, 3.0}})}
                       : std::vector<OwnerRecord>{Owner(1, {{0, 0.0, 3.0}})},
               {},
               0.0,
               100};
    if (!j.out &&
        !j.same)  // below: convex at v1, reflex at v2 (the ray at pi + 0.3 from v2)
    {
      c.faces = {Part(3.0, {{v2, Dir(kPi - j.th)}, {v2, Dir(0.3)}, {o, Wd}}),
                 Part(3.0, {{v2, Dir(kPi + 0.3)}, {v2, Wd}})};
    }
    else if (!j.out)  // below, the same way: convex at both nodes
    {
      c.faces = {Part(3.0, {{o, Wd}, {o, Dir(kPi - j.th)}, {v2, Dir(kPi + tb)}})};
    }
    else if (!j.same)  // above: reflex at v1 (the ray at 0.5 from v1), convex at v2
    {
      c.faces = {Part(3.0, {{o, Dir(0.5)}, {o, E}}),
                 Part(3.0, {{o, Dir(-j.th)}, {o, Dir(0.5 + kPi)}, {v2, E}})};
    }
    else  // above, the same way: reflex at both (rays at 0.5 from v1 and -0.2 or -0.5 from
          // v2)
    {
      const double f2 = (j.th > 1.0) ? -0.5 : -0.2;
      c.faces = {Part(3.0, {{o, Dir(0.5)}, {o, E}}),
                 Part(3.0, {{v2, Dir(f2)}, {v2, Dir(-j.th)}, {o, Dir(0.5 + kPi)}}),
                 Part(3.0, {{v2, Dir(tb)}, {v2, Dir(f2 + kPi)}})};
    }
    INFO("jog s " << j.s << " th " << j.th << " same " << j.same << " three " << j.three
                  << " out " << j.out);
    const auto t = RunNodeCase(c, seed += 10);
    WARN("jog s " << j.s << " th " << j.th << " same " << j.same << " three " << j.three
                  << " out " << j.out << ": U " << t.Of(kPartUncertified)
                  << ", split roots " << t.split_roots << ", leaves " << t.leaves
                  << ", band points " << t.band_points << ", in-band " << t.band_strip
                  << ", strips " << t.strips << ", widest " << t.strip_max
                  << " delta, mean width " << (t.strips ? t.strip_sum / t.strips : 0.0)
                  << " R");
    CHECK(t.band_fail == 0);
    CHECK(t.Of(kPartUncertified) <= (j.near ? 1e-4 : 0.0));
    CHECK(t.area_checks == 0);
  }
  for (const auto &[g, change] :
       std::vector<std::pair<double, bool>>{{1.5, true}, {2.0, false}})
  {
    const double b = 0.015;
    NodeCase c{{{{-12.0 * std::cos(b), 12.0 * std::sin(b), 0.0},
                 {0.0, 0.0, 0.0},
                 {12.0 * std::cos(b), 12.0 * std::sin(b), 0.0}},
                {{12.0, g, 0.0}, {-12.0, g, 0.0}}},
               {false, false},
               change ? std::vector<OwnerRecord>{Owner(1, {{0, 0.0, 2.0}}),
                                                 Owner(2, {{1, 0.0, 1.0}})}
                      : std::vector<OwnerRecord>{Owner(1, {{0, 0.0, 2.0}, {1, 0.0, 1.0}})},
               {Part(3.0, {{o, Dir(b)}, {o, Dir(-b)}, {Point2{0.0, g}, Wd}})}};
    const auto t = RunNodeCase(c, seed += 10);
    CHECK(t.Of(kPartUncertified) == 0.0);
    CHECK(t.split_roots == 0);
  }
}

TEST_CASE("IdentificationV2 P4 3: R21's T node at a gap of pi and R22's hand leaves",
          "[identificationv2][Serial]")
{
  // R21 (P4-R21, M32's target): a T node at (5000, -5000) R whose two arms meet at pi
  // exactly, or turned by 1 ulp or 1e-12 rad either way (the far node moved off the line),
  // the stem another owner: the exact orientation sign (0 at pi: a zero-width wedge), no
  // area lost, U = 0, no area check, 0 wrong. R22 (P4-R22): check c25flat.py's three hand
  // leaves (a 90-deg corner of one owner facing another owner's edge 0.5 R away) at the
  // origin and shifted by (5000, -5000) R, 20,000 points a leaf; and the gap node on a face
  // at H = 0.35 R (pieces at pi and -th, the other owner's edge at y = g; (th, g) of check
  // L8).
  const Point3 O{0.0, 0.0, 0.0};
  const Point2 o{0.0, 0.0}, E{1.0, 0.0}, Wd{-1.0, 0.0};
  const double ulp = 5004.0 - std::nextafter(5004.0, 0.0);
  for (double dy : {0.0, ulp, -ulp, 1.2e-11, -1.2e-11})
  {
    for (int pattern = 0; pattern < 2; pattern++)
    {
      const std::vector<Point3> arms{
          {4988.0, -5000.0, 0.0}, {5000.0, -5000.0, 0.0}, {5012.0, -5000.0 + dy, 0.0}},
          stem{{5000.0, -5000.0, 0.0}, {5000.0, -4988.0, 0.0}};
      const auto a = Chain(arms, false), s = Chain(stem, false);
      const auto L =
          Build({a, s},
                pattern ? std::vector<OwnerRecord>{Owner(1, {{0, 0.0, a.length}}),
                                                   Owner(2, {{1, 0.0, s.length}})}
                        : std::vector<OwnerRecord>{Owner(1, {{0, 0.0, a.xi[1]}}),
                                                   Owner(3, {{0, a.xi[1], a.length}}),
                                                   Owner(2, {{1, 0.0, s.length}})},
                1.0, 5100.0);
      Triangles T;
      for (const auto &face : {Part(3.0, {{o, Wd}}), Part(3.0, {{o, E}, {o, {0.0, -1.0}}}),
                               Part(3.0, {{o, {0.0, 1.0}}, {o, E}})})
      {
        for (const auto &t : ClippedMesh(face, 1.0, 17))
        {
          T.push_back({Point3{t[0][0] + 5000.0, t[0][1] - 5000.0, 0.0},
                       Point3{t[1][0] + 5000.0, t[1][1] - 5000.0, 0.0},
                       Point3{t[2][0] + 5000.0, t[2][1] - 5000.0, 0.0}});
        }
      }
      const auto t = Run(L, T, 300.0, 3);
      CheckPartition(t);
      CHECK(t.Of(kPartUncertified) == 0.0);
      CHECK(t.area_checks == 0);
      CHECK((t.wrong == 0 && t.brute_wrong == 0 && t.unresolved == 0 && t.band_fail == 0));
    }
  }
  const auto corner = Chain({{-12.0, 0.0, 0.0}, O, {0.0, -12.0, 0.0}}, false),
             edge = Chain({{-12.0, 0.5, 0.0}, {12.0, 0.5, 0.0}}, false);
  for (const Point2 sh : {Point2{0.0, 0.0}, Point2{5000.0, -5000.0}})
  {
    auto moved = [&](const KeptChain &c)
    {
      std::vector<Point3> p;
      for (const auto &x : c.x)
      {
        p.push_back({x[0] + sh[0], x[1] + sh[1], 0.0});
      }
      return Chain(p, false);
    };
    const auto c1 = moved(corner), c2 = moved(edge);
    const auto L =
        Build({c1, c2}, {Owner(1, {{0, 0.0, c1.length}}), Owner(2, {{1, 0.0, c2.length}})},
              1.0, 5100.0);
    Triangles T;
    for (const auto &leaf :
         {std::array<Point2, 3>{{{-0.2, 0.45}, {1.0, -0.9}, {1.3, -0.5}}},
          std::array<Point2, 3>{{{-0.3, 0.4}, {0.9, -1.1}, {1.4, -0.6}}},
          std::array<Point2, 3>{{{-0.15, 0.3}, {0.6, -1.2}, {1.2, -0.9}}}})
    {
      T.push_back({Point3{leaf[0][0] + sh[0], leaf[0][1] + sh[1], 0.0},
                   Point3{leaf[1][0] + sh[0], leaf[1][1] + sh[1], 0.0},
                   Point3{leaf[2][0] + sh[0], leaf[2][1] + sh[1], 0.0}});
    }
    const auto t = Run(L, T, 20000.0 / 0.42, 9);
    CheckPartition(t);
    CHECK((t.wrong == 0 && t.brute_wrong == 0 && t.unresolved == 0 && t.band_fail == 0));
  }
  std::uint64_t seed = 700;
  for (const auto &[th, g] :
       std::vector<std::pair<double, double>>{{0.3, 0.95}, {0.05, 0.6}, {1.0, 0.45}})
  {
    NodeCase c{{{{-12.0, 0.0, 0.0}, O, {12.0 * std::cos(th), -12.0 * std::sin(th), 0.0}},
                {{-12.0, g, 0.0}, {12.0, g, 0.0}}},
               {false, false},
               {Owner(1, {{0, 0.0, 2.0}}), Owner(2, {{1, 0.0, 1.0}})},
               {Part(3.0, {})},
               0.35};
    const auto t = RunNodeCase(c, seed += 10);
    WARN("gap node at H = 0.35 R, th " << th << " g " << g << ": U "
                                       << t.Of(kPartUncertified) << ", split roots "
                                       << t.split_roots << ", in-band " << t.band_strip);
    CHECK(t.band_fail == 0);
  }
}

TEST_CASE("IdentificationV2 P4 3: a node and a line symmetric about the face: the API and "
          "the cut differ inside the (c2) band only (P4-R40; NOTES W18, W24)",
          "[IdentificationV2][Serial]")
{
  // A chain end at the origin and a straight edge x = 0.7 (y in [-3, 3]); the vertical face
  // x = 0.35 midway. In 3D the node is 0.7 from the line (no domination: the API's (c2) tie
  // goes to the smaller key); in the face the node's projection lies ON the line's (C24
  // read in the face, W18: the segment's). Points at d_node - d_line = t (y = +-sqrt(2 t d
  // + t^2)) differ only where t <= delta, by at most delta in distance; none beyond.
  // Mirrored too.
  std::int64_t differ = 0, compared = 0;
  for (const double s : {1.0, -1.0})
  {
    const auto line = Chain({{s * 0.7, -3.0, 0.0}, {s * 0.7, 3.0, 0.0}}, false),
               stub = Chain({{-s * 3.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}, false);
    const Layout L = Build(
        {line, stub}, {Owner(0, {{0, 0.0, 6.0}}), Owner(1, {{1, 0.0, 3.0}})}, 1.0, 10.0);
    const SegmentGrid grid(L.g.segments, L.g.R);
    const double xf = s * 0.35;
    const std::array<Point3, 3> tri{Point3{xf, -2.0, -1.0}, Point3{xf, 2.0, -1.0},
                                    Point3{xf, 0.0, 1.2}};
    const auto cells = SubdivideElement(tri, 1, L.g, grid);
    REQUIRE(cells.stop.ok);
    for (const double z : {-0.4, 0.0, 0.3, 0.6})
    {
      const double dl = std::hypot(0.35, z);
      for (const double k : {0.2, 0.5, 0.8, 1.2, 1.6, 2.0, 3.0})
      {
        const double t = k * L.g.delta;
        for (const double sy : {-1.0, 1.0})
        {
          const Point3 X{xf, sy * std::sqrt(2.0 * t * dl + t * t), z};
          const Point2 p = InFace(cells.frames[0], X);
          std::map<std::int32_t, double> net;
          for (const auto &q : cells.parts)
          {
            InRegion(q.cut.region, p) ? void(net[q.cut.owner] += q.cut.sign) : void();
          }
          std::int32_t label = -3, found = 0;
          for (const auto &[o, v] : net)
          {
            (v > 0.5) ? (label = o, found++) : 0;
          }
          CHECK(found == 1);
          if (found != 1 || label == kPartUncertified)
          {
            continue;
          }
          const std::int32_t api = OwnerOfPoint(L.g, grid, X).owner;
          compared++;
          differ += (api != label) ? 1 : 0;
          CHECK((api == label ||
                 (k < 1.0 && std::fabs(OwnerDistance(L.g, label, X) -
                                       OwnerDistance(L.g, api, X)) <= L.g.delta)));
        }
      }
    }
  }
  WARN("symmetric pair: " << compared << " points compared, " << differ
                          << " differ (all inside the band)");
  CHECK(compared >= 100);
  CHECK(differ > 0);
}

TEST_CASE("IdentificationV2 P4 3: a kept node without an incident candidate segment is not "
          "active (P4-R45; the twin's failing leaf)",
          "[identificationv2][Serial]")
{
  // A root of r_K = sqrt(80) R whose candidates (the grid's find within R + r_K of its
  // centroid) hold the far owner segment B-M of a kept piece B-A but not the owner segment
  // M-A at its kept end A, which lies beyond the find's range: A enters as a kept node of
  // the piece, active by 4.3's window, with no incident candidate segment (the pocket
  // twin's failing leaves, REPORT steps 71-73: their area came back as no part). B comes
  // first in the nodes' order, so B's fan hands the region beyond A's normal to {A, B}. The
  // piece's line passes 4.17 R from the root: every point of it is OUTSIDE N.
  const double R = 1.0;
  const Point3 B{5.0, 9.5, 0.0}, A{10.5, 0.0, 0.0};
  const auto c = Chain({B, A}, false);
  const auto L =
      Build({c}, {Owner(1, {{0, 0.0, 10.0}}), Owner(2, {{0, 10.0, c.length}})}, R, 40.0);
  Triangles T;
  T.push_back({Point3{-8.0, -4.0, 0.0}, Point3{8.0, -4.0, 0.0}, Point3{0.0, 8.0, 0.0}});
  const SegmentGrid grid(L.g.segments, R);
  // The premise: the find holds owner 1's segment B-M only.
  const auto found = grid.Near({0.0, 0.0, 0.0}, R + std::sqrt(80.0));
  REQUIRE(found.size() == 1);
  CHECK(L.g.segments[found[0]].owner == L.Index(0));
  CHECK(L.g.segments[found[0]].a == B);
  const auto cells = SubdivideElement(T[0], 1, L.g, grid);
  REQUIRE(cells.stop.ok);
  CHECK(cells.leaves == 1);
  CHECK(cells.cut_leaves == 1);
  CHECK(cells.uncertified.empty());
  CHECK(cells.net_splits == 0);
  CHECK(cells.premise_splits == 0);
  const Tally t = Run(L, T, 200.0);
  CHECK(t.mc > 15000);
  CHECK(t.unresolved == 0);
  CHECK(t.wrong == 0);
  CHECK(t.brute_wrong == 0);
  CHECK(std::fabs(t.Total() - t.F) <= 1e-12 * t.F);
  CHECK(std::fabs(t.Of(kPartOutside) - t.F) <= 1e-12 * t.F);
}

TEST_CASE("IdentificationV2 P4 3: leaves of 4, 8 and 16 R and an element larger than every "
          "feature against brute force (P4-R44 (2))",
          "[identificationv2][Serial]")
{
  // The dense layout of test_integration_exact l.56-67 (R = 1.9) under roots far larger
  // than R: equilateral triangles of circumradius 4, 8 and 16 R, centres on a 3 R grid
  // over the layout, each turned by a seeded angle, and one of 24 R holding the whole
  // layout. Each root alone: its parts' signed areas sum to it (1e-12), every Monte Carlo
  // point's label is the point API's and, where clear by 2 delta, the brute-force owner's;
  // U below 1e-3 of the owned area (the dense layout's own bar).
  const double R = 1.9;
  const auto s1 = Chain({{0.0, 0.0, 0.0},
                         {30.0, 0.0, 0.0},
                         {30.0, 4.0, 0.0},
                         {13.0, 4.0, 0.0},
                         {13.0, 2.0, 0.0},
                         {10.0, 2.0, 0.0},
                         {10.0, 4.0, 0.0},
                         {0.0, 4.0, 0.0}},
                        true);
  const auto s2 =
      Chain({{0.0, 5.2, 0.0}, {30.0, 5.2, 0.0}, {30.0, 8.0, 0.0}, {0.0, 8.0, 0.0}}, true);
  OwnerRecord d = Owner(4, {{1, 0.0, 0.0}});
  d.whole_loop = true;
  const auto L = Build({s1, s2},
                       {Owner(1, {{0, 0.0, 34.0}}), Owner(2, {{0, 34.0, 58.0}}),
                        Owner(3, {{0, 58.0, 0.0}}), d},
                       R, 40.0);
  const auto equilateral = [](double x, double y, double r, double turn)
  {
    std::array<Point3, 3> t{};
    for (int k = 0; k < 3; k++)
    {
      const double a = turn + 2.0 * kPi * k / 3.0;
      t[k] = {x + r * std::cos(a), y + r * std::sin(a), 0.0};
    }
    return t;
  };
  std::mt19937_64 rng(56);
  std::uniform_real_distribution<double> turn(0.0, 2.0 * kPi);
  Triangles roots;
  for (const double r : {4.0 * R, 8.0 * R, 16.0 * R})
  {
    for (double x = -2.0; x <= 32.0; x += 3.0 * R)
    {
      for (double y = -2.0; y <= 10.0; y += 3.0 * R)
      {
        roots.push_back(equilateral(x, y, r, turn(rng)));
      }
    }
  }
  roots.push_back(equilateral(15.0, 4.0, 24.0 * R, turn(rng)));
  double worst = 0.0, owned = 0.0, U = 0.0;
  std::int64_t mc = 0, unresolved = 0, wrong = 0, brute = 0, stops = 0, leaves = 0, net = 0;
  for (const auto &tri : roots)
  {
    const Tally t = Run(L, {tri}, 0.5, 7);
    worst = std::max(worst, std::fabs(t.Total() - t.F) / t.F);
    owned += t.Owned();
    U += t.Of(kPartUncertified);
    mc += t.mc;
    unresolved += t.unresolved;
    wrong += t.wrong;
    brute += t.brute_wrong;
    stops += t.stops;
    leaves += t.leaves;
    net += t.net + t.premise;
  }
  WARN("large leaves: " << roots.size() << " roots, " << leaves << " leaves, " << mc
                        << " points; closure " << worst << "; U / owned " << U / owned);
  CHECK(stops == 0);
  CHECK(net == 0);
  CHECK(mc > 8000);
  CHECK(unresolved == 0);
  CHECK(wrong == 0);
  CHECK(brute == 0);
  CHECK(worst <= 1e-12);
  CHECK(U <= 1e-3 * owned);
}

TEST_CASE("IdentificationV2 P4 3: where the find and the candidate rule disagree the leaf "
          "is not cut and its area is kept (P4-R45's premise)",
          "[identificationv2][Serial]")
{
  // The failing leaf's piece under a grid that disagrees with the owner segments: the grid
  // is built on a copy whose segment M-A lies far away, so the find never holds it while
  // A's cell is in the find's range around a small root holding A. A leaf whose window
  // reaches A is not cut (the premise), split, and at the floor UNCERTIFIED by its own
  // cause; the samples of every part still sum to the root.
  const double R = 1.0;
  const Point3 B{5.0, 9.5, 0.0}, A{10.5, 0.0, 0.0};
  const auto c = Chain({B, A}, false);
  const auto L =
      Build({c}, {Owner(1, {{0, 0.0, 10.0}}), Owner(2, {{0, 10.0, c.length}})}, R, 40.0);
  auto moved = L.g.segments;
  const auto ma = std::find_if(moved.begin(), moved.end(),
                               [&](const OwnerSegment &s) { return s.b == A; });
  REQUIRE(ma != moved.end());
  ma->a = {500.0, 500.0, 0.0};
  ma->b = {501.0, 500.0, 0.0};
  const SegmentGrid grid(moved, R);
  const std::array<Point3, 3> root{Point3{10.0, -0.5, 0.0}, Point3{11.0, -0.5, 0.0},
                                   Point3{10.5, 0.5, 0.0}};
  const auto cells = SubdivideElement(root, 1, L.g, grid);
  REQUIRE(cells.stop.ok);
  CHECK(cells.premise_splits > 0);
  CHECK(cells.net_splits == 0);
  REQUIRE(!cells.uncertified.empty());
  CHECK(std::all_of(cells.uncertified.begin(), cells.uncertified.end(),
                    [](const UncertifiedLeaf &u)
                    { return u.cause == UncertifiedCause::kSitePremise; }));
  std::vector<OwnedSample> s;
  AppendElementSamples(cells, MfemRules(2), s);
  double sum = 0.0, U = 0.0;
  for (const auto &q : s)
  {
    sum += q.weight;
    U += (q.owner == kPartUncertified) ? q.weight : 0.0;
  }
  WARN("premise: " << cells.leaves << " leaves, " << cells.premise_splits << " refused, "
                   << cells.uncertified.size() << " uncertified, U " << U);
  CHECK(std::fabs(sum - 0.5) <= 1e-12);
  CHECK(U > 0.0);
}

TEST_CASE("IdentificationV2 P4 3: the area net in closed form (P4-R44 (1))",
          "[identificationv2][Serial]")
{
  // RegionArea against closed forms (a disk inside a polygon: pi w^2; the square [-1, 1]^2
  // above the parabola y = x^2 / 2: 5 / 3) and against the samples of degree 2 (a disk
  // across two edges); PartsSumToLeaf on a leaf of area 8: the whole leaf, and a disk's
  // inside with the leaf and the disk subtracted (signed parts, NOTES W12), hold; the same
  // without the subtracted disk (pi / 4 too much), the inside alone or no part do not.
  const std::array<Point2, 3> leaf{Point2{0.0, 0.0}, Point2{4.0, 0.0}, Point2{0.0, 4.0}};
  const double delta = FilterTolerance(40.0, 1.0);
  const ConvexRegion disk = CapDisk(leaf, {1.0, 1.0}, 0.5);
  REQUIRE(!disk.circular.empty());
  CHECK(std::fabs(RegionArea(disk) - kPi / 4.0) <= 1e-14);
  const ConvexRegion whole{{leaf.begin(), leaf.end()}, {}, {}};
  CHECK(std::fabs(RegionArea(whole) - 8.0) <= 1e-15);
  const std::vector<Point2> sq{{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}};
  const ConvexRegion cap = CapParabola(sq, {0.0, 0.5}, FaceLine{{0.0, 1.0}, 0.5});
  REQUIRE(cap.parabolic.size() == 1);
  CHECK(std::fabs(RegionArea(cap) - 5.0 / 3.0) <= 1e-14);
  const auto rules = MfemRules(2);
  for (const auto &r : {CapDisk(leaf, {0.5, 0.2}, 1.0), cap})
  {
    std::vector<Sample> s;
    AppendRegionSamples(r, 1.0, rules, s);
    double w = 0.0;
    for (const auto &q : s)
    {
      w += q.weight;
    }
    CHECK(w > 0.5);
    CHECK(std::fabs(RegionArea(r) - w) <= 1e-13);
  }
  const CutPart in{0, 1.0, false, -1, disk}, all{kPartOutside, 1.0, false, -1, whole},
      minus{kPartOutside, -1.0, false, -1, disk};
  CHECK(PartsSumToLeaf(leaf, std::vector<CutPart>{all}, delta));
  CHECK(PartsSumToLeaf(leaf, std::vector<CutPart>{in, all, minus}, delta));
  CHECK(!PartsSumToLeaf(leaf, std::vector<CutPart>{in, all}, delta));
  CHECK(!PartsSumToLeaf(leaf, std::vector<CutPart>{in}, delta));
  CHECK(!PartsSumToLeaf(leaf, std::vector<CutPart>{}, delta));
}

TEST_CASE("IdentificationV2 P4 3: a degenerate element is its own cause (P4-R46)",
          "[identificationv2][Serial]")
{
  // A face frame that is not finite is DEGENERATE-TARGET-ELEMENT, not curved and never cut:
  // two corners at one point; sides of 1e-300 (a side's length underflows); sides of 1e200
  // (the normal overflows); a quadrilateral whose normal at its smallest vertex is 0 (a
  // corner repeated) and one with a straight angle (its half {a, b, c} collinear). A
  // triangle of sides 1e-60 (its frame finite) stays flat; a non-planar quadrilateral
  // stays curved.
  const double delta = FilterTolerance(8.0, 1.0);
  const Point3 a{0.0, 0.0, 0.0}, b{1.0, 0.0, 0.0}, c{2.0, 0.0, 0.0}, d{0.0, 1.0, 0.0};
  for (const auto &v :
       {std::vector<Point3>{a, a, b},
        std::vector<Point3>{a, {1e-300, 0.0, 0.0}, {0.0, 1e-300, 0.0}},
        std::vector<Point3>{a, {1e200, 0.0, 0.0}, {0.0, 1e200, 0.0}},
        std::vector<Point3>{a, b, {1.0, 1.0, 0.0}, a}, std::vector<Point3>{a, b, c, d}})
  {
    CAPTURE(v.size(), v[1][0]);
    const auto t = FlatTriangles(v, 1, delta);
    CHECK((!t.stop.ok && t.stop.stop == kStopDegenerateTargetElement));
    CHECK(t.triangles.empty());
    CHECK(t.stop.message.find("degenerate target element") == 0);
  }
  const auto small =
      FlatTriangles(std::vector<Point3>{a, {1e-60, 0.0, 0.0}, {0.0, 1e-60, 0.0}}, 1, delta);
  CHECK(small.stop.ok);
  const auto bent = FlatTriangles(std::vector<Point3>{a, b, {1.0, 1.0, 1.0}, d}, 1, delta);
  CHECK((!bent.stop.ok && bent.stop.stop == kStopCurvedTargetElement));
}
