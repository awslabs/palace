// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2ownercellscut.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <tuple>
#include <utility>

namespace palace::identv2::owners
{

namespace
{

Point3 Sub3(const Point3 &a, const Point3 &b)
{
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

double Dot3(const Point3 &a, const Point3 &b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

Point3 Cross3(const Point3 &a, const Point3 &b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

Point3 Unit3(const Point3 &a)
{
  const double L = std::sqrt(Dot3(a, a));
  return {a[0] / L, a[1] / L, a[2] / L};
}

Point2 Sub2(const Point2 &a, const Point2 &b)
{
  return {a[0] - b[0], a[1] - b[1]};
}

double Dot2(const Point2 &a, const Point2 &b)
{
  return a[0] * b[0] + a[1] * b[1];
}

double Cross2(const Point2 &a, const Point2 &b)
{
  return a[0] * b[1] - a[1] * b[0];
}

// u turned counter-clockwise by the angle t.
Point2 Turn2(const Point2 &u, double t)
{
  const double c = std::cos(t), s = std::sin(t);
  return {c * u[0] - s * u[1], s * u[0] + c * u[1]};
}

// The crossing of edge p-q (values vp, vq of opposite signs) with a line, read from the
// edge's lexicographically smaller end (C27).
Point2 LineCrossing(Point2 p, double vp, Point2 q, double vq)
{
  if (q < p)
  {
    std::swap(p, q);
    std::swap(vp, vq);
  }
  const double s = vp / (vp - vq);
  return {p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])};
}

}  // namespace

FaceFrame MakeFaceFrame(const Point3 &v0, const Point3 &v1, const Point3 &v2)
{
  const Point3 e1 = Unit3(Sub3(v1, v0)), n = Unit3(Cross3(Sub3(v1, v0), Sub3(v2, v0)));
  return {v0, e1, Cross3(n, e1), n};
}

Point2 InFace(const FaceFrame &f, const Point3 &x)
{
  const Point3 d = Sub3(x, f.o);
  return {Dot3(d, f.e1), Dot3(d, f.e2)};
}

double HeightOverFace(const FaceFrame &f, const Point3 &x)
{
  return Dot3(Sub3(x, f.o), f.n);
}

Point3 FromFace(const FaceFrame &f, const Point2 &p)
{
  return {f.o[0] + p[0] * f.e1[0] + p[1] * f.e2[0],
          f.o[1] + p[0] * f.e1[1] + p[1] * f.e2[1],
          f.o[2] + p[0] * f.e1[2] + p[1] * f.e2[2]};
}

FaceLine PlaneTrace(const FaceFrame &f, const Point3 &q, const Point3 &nu)
{
  return {{Dot3(nu, f.e1), Dot3(nu, f.e2)}, Dot3(nu, Sub3(f.o, q))};
}

double LineValue(const FaceLine &line, const Point2 &p)
{
  return line.m[0] * p[0] + line.m[1] * p[1] + line.c;
}

PolygonSplit SplitPolygon(std::span<const Point2> polygon, const FaceLine &line)
{
  PolygonSplit out;
  const std::size_t n = polygon.size();
  std::vector<double> v(n);
  for (std::size_t i = 0; i < n; i++)
  {
    v[i] = LineValue(line, polygon[i]);
  }
  for (std::size_t i = 0; i < n; i++)
  {
    const std::size_t j = (i + 1) % n;
    if (v[i] >= 0.0)
    {
      out.plus.push_back(polygon[i]);
    }
    if (v[i] <= 0.0)
    {
      out.minus.push_back(polygon[i]);
    }
    if ((v[i] > 0.0 && v[j] < 0.0) || (v[i] < 0.0 && v[j] > 0.0))
    {
      const Point2 x = LineCrossing(polygon[i], v[i], polygon[j], v[j]);
      out.plus.push_back(x);
      out.minus.push_back(x);
    }
  }
  if (out.plus.size() < 3)
  {
    out.plus.clear();
  }
  if (out.minus.size() < 3)
  {
    out.minus.clear();
  }
  return out;
}

namespace
{

// The boundary of a convex set of the face as the zero set of a quadric (C27): the open
// disk |x - c| < w (value |x - c|^2 - w2, w2 = w^2), or the convex side of the parabola of
// focus c and directrix line (value |x - c|^2 - line(x)^2); inside where the value is
// negative.
struct Quadric
{
  Point2 c{};
  bool parabola = false;
  double w2 = 0.0;
  FaceLine line{};
};

double QuadricValue(const Quadric &g, const Point2 &x)
{
  const Point2 e = Sub2(x, g.c);
  const double l = g.parabola ? LineValue(g.line, x) : 0.0;
  return g.parabola ? Dot2(e, e) - l * l : Dot2(e, e) - g.w2;
}

// A crossing of a polygon's boundary with a circle: its point, its edge and whether the
// walk enters the disk there.
struct CircleHit
{
  Point2 x{};
  std::size_t edge = 0;
  bool entry = false;
};

// The crossings of edge i (p to q, the vertices' values fp, fq of the quadric computed
// once) with the quadric's zero set, in the walk's order: along the edge from its
// lexicographically smaller end a the value is A tau^2 + 2 B tau + f(a) (a circle: A = d .
// d, B = (a - c) . d; a parabola: A = (t . d)^2, B = (a - c) . d - line(a) (m . d)), its
// roots by their stable forms (no difference of nearly equal terms), clamped to [0, 1].
// Both ends outside: two crossings where the edge's extremum lies inside its open span and
// the set.
void EdgeHits(const Point2 &p, double fp, const Point2 &q, double fq, const Quadric &g,
              std::size_t i, std::vector<CircleHit> &hits)
{
  const bool pin = fp < 0.0, qin = fq < 0.0;
  if (pin && qin)
  {
    return;
  }
  const bool flip = q < p;
  const Point2 &a = flip ? q : p, &b = flip ? p : q;
  const double fa = flip ? fq : fp;
  const bool ain = flip ? qin : pin;
  const Point2 d = Sub2(b, a), e = Sub2(a, g.c), dir{-g.line.m[1], g.line.m[0]};
  const double A = g.parabola ? Dot2(dir, d) * Dot2(dir, d) : Dot2(d, d);
  const double B =
      g.parabola ? Dot2(e, d) - LineValue(g.line, a) * Dot2(g.line.m, d) : Dot2(e, d);
  const double disc = B * B - A * fa;
  const double sq = std::sqrt(std::max(disc, 0.0));
  auto at = [&a, &d](double t)
  {
    t = (t > 0.0) ? std::min(t, 1.0) : 0.0;
    return Point2{a[0] + t * d[0], a[1] + t * d[1]};
  };
  std::vector<CircleHit> h;  // along a -> b
  if (pin != qin)
  {
    // a inside: the positive root; a outside (or on the circle): the smaller root.
    const double t = ain ? ((B <= 0.0) ? (sq - B) / A : -fa / (sq + B))
                         : ((B < 0.0) ? fa / (sq - B) : (-B - sq) / A);
    h.push_back({at(t), i, !ain});
  }
  else if (disc > 0.0 && B < 0.0 && -B < A)
  {
    const double t0 = fa / (sq - B), t1 = (sq - B) / A;
    if (t0 < t1)
    {
      h.push_back({at(t0), i, true});
      h.push_back({at(t1), i, false});
    }
  }
  if (flip)
  {
    std::reverse(h.begin(), h.end());
    for (auto &x : h)
    {
      x.entry = !x.entry;
    }
  }
  hits.insert(hits.end(), h.begin(), h.end());
}

// The boundary walk of a polygon cap a quadric's inside (C27): each vertex's value once;
// in the polygon's order, kind 0 an inside vertex, 1 an entry, 2 an exit.
struct WalkPoint
{
  Point2 x{};
  std::size_t edge = 0;
  int kind = 0;
};
struct PolygonWalk
{
  std::vector<WalkPoint> walk;
  bool all_in = true, any_hit = false;
};
PolygonWalk WalkPolygon(std::span<const Point2> polygon, const Quadric &g)
{
  PolygonWalk w;
  const std::size_t n = polygon.size();
  std::vector<double> f(n);
  for (std::size_t i = 0; i < n; i++)
  {
    f[i] = QuadricValue(g, polygon[i]);
    w.all_in = w.all_in && f[i] < 0.0;
  }
  std::vector<CircleHit> hits;
  for (std::size_t i = 0; i < n; i++)
  {
    if (f[i] < 0.0)
    {
      w.walk.push_back({polygon[i], i, 0});
    }
    hits.clear();
    EdgeHits(polygon[i], f[i], polygon[(i + 1) % n], f[(i + 1) % n], g, i, hits);
    for (const auto &h : hits)
    {
      w.walk.push_back({h.x, i, h.entry ? 1 : 2});
      w.any_hit = true;
    }
  }
  return w;
}

}  // namespace

ConvexRegion CapDisk(std::span<const Point2> polygon, const Point2 &c, double w)
{
  ConvexRegion r;
  const std::size_t n = polygon.size();
  if (n < 3 || !(w > 0.0))
  {
    return r;
  }
  const PolygonWalk pw = WalkPolygon(polygon, Quadric{c, false, w * w, {}});
  const auto &walk = pw.walk;
  const bool all_in = pw.all_in, any_hit = pw.any_hit;
  if (!any_hit)
  {
    bool c_in = !all_in;
    for (std::size_t i = 0; i < n && c_in; i++)
    {
      c_in = Cross2(Sub2(polygon[(i + 1) % n], polygon[i]), Sub2(c, polygon[i])) > 0.0;
    }
    if (all_in)
    {
      r.chord.assign(polygon.begin(), polygon.end());
    }
    else if (c_in)
    {
      // The disk inside the polygon: the arc of 2 pi from c + w e1, split at its midpoint.
      r.circular.push_back({c, {0.0, 1.0}, w, std::numbers::pi / 2.0});
      r.circular.push_back({c, {0.0, -1.0}, w, std::numbers::pi / 2.0});
    }
    return r;
  }
  for (std::size_t k = 0; k < walk.size(); k++)
  {
    r.chord.push_back(walk[k].x);
    if (walk[k].kind != 2)
    {
      continue;
    }
    // The arc from this exit E counter-clockwise to the next entry A: its angle is the
    // sweep, seen from c, of the polygon's path outside the disk: E, the vertices after E's
    // edge up to A's edge (all n when A precedes E on E's own edge), A.
    std::size_t m = (k + 1) % walk.size();
    while (walk[m].kind != 1)
    {
      m = (m + 1) % walk.size();
    }
    const std::size_t i = walk[k].edge, count = (walk[m].edge + n - i) % n;
    const std::size_t n_path = (count == 0) ? n : count;
    Point2 prev = Sub2(walk[k].x, c);
    double alpha = 0.0;
    for (std::size_t s = 1; s <= n_path + 1; s++)
    {
      const Point2 next = Sub2((s <= n_path) ? polygon[(i + s) % n] : walk[m].x, c);
      alpha += std::atan2(Cross2(prev, next), Dot2(prev, next));
      prev = next;
    }
    if (!(alpha > 0.0))
    {
      continue;
    }
    const Point2 e = Sub2(walk[k].x, c);
    const double L = std::sqrt(Dot2(e, e));
    const Point2 u{e[0] / L, e[1] / L};
    if (alpha <= std::numbers::pi)
    {
      r.circular.push_back({c, Turn2(u, 0.5 * alpha), w, 0.5 * alpha});
      continue;
    }
    // An arc above pi: split at its midpoint M, which joins the chord polygon (NOTES W11).
    const Point2 um = Turn2(u, 0.5 * alpha);
    r.chord.push_back({c[0] + w * um[0], c[1] + w * um[1]});
    r.circular.push_back({c, Turn2(u, 0.25 * alpha), w, 0.25 * alpha});
    r.circular.push_back({c, Turn2(u, 0.75 * alpha), w, 0.25 * alpha});
  }
  if (r.chord.size() < 3)
  {
    r.chord.clear();
  }
  return r;
}

ConvexRegion CapParabola(std::span<const Point2> polygon, const Point2 &focus,
                         const FaceLine &line)
{
  ConvexRegion r;
  const double p = LineValue(line, focus);
  if (polygon.size() < 3 || p == 0.0)
  {
    return r;
  }
  const PolygonWalk pw = WalkPolygon(polygon, Quadric{focus, true, 0.0, line});
  if (!pw.any_hit)
  {
    // The convex side is unbounded: no polygon holds it; a polygon is inside or outside.
    if (pw.all_in)
    {
      r.chord.assign(polygon.begin(), polygon.end());
    }
    return r;
  }
  // Each exit E to the next entry Q: the arc is the parabola's graph over the directrix
  // between them (no sweep, no split), b = -(((Q - E) . t)^2 / (2 p)) m (4.4).
  const auto &walk = pw.walk;
  const Point2 t{-line.m[1], line.m[0]};
  for (std::size_t k = 0; k < walk.size(); k++)
  {
    r.chord.push_back(walk[k].x);
    if (walk[k].kind != 2)
    {
      continue;
    }
    std::size_t m = (k + 1) % walk.size();
    while (walk[m].kind != 1)
    {
      m = (m + 1) % walk.size();
    }
    const double dx = Dot2(Sub2(walk[m].x, walk[k].x), t), kb = -dx * dx / (2.0 * p);
    r.parabolic.push_back({walk[k].x, walk[m].x, {kb * line.m[0], kb * line.m[1]}});
  }
  if (r.chord.size() < 3)
  {
    r.chord.clear();
  }
  return r;
}

int RadialPoints(int degree)
{
  // ceil((D + 2) / 2): Gauss-Legendre of n points is exact to degree 2 n - 1 >= D + 1, the
  // degree in r of the density times the polar Jacobian r (4.4).
  return (degree + 3) / 2;
}

int ArcPoints(int degree)
{
  // C7: n_arc = D + 10, MEASURED (4.4: <= 6.2e-15 of the integral on 800 random arcs; D / 2
  // + 8 points give 1.3e-6).
  return degree + 10;
}

int ParabolaPoints(int degree)
{
  // 4.4: along a parabolic segment's chord the density times the Jacobian s (1 - s) has
  // degree <= 2 D + 3: D + 2 Gauss-Legendre points are exact.
  return degree + 2;
}

void AppendRegionSamples(const ConvexRegion &region, double sign, const PieceRules &rules,
                         std::vector<Sample> &samples)
{
  const auto &P = region.chord;
  for (std::size_t i = 1; i + 1 < P.size(); i++)
  {
    const Point2 &a = P[0], &b = P[i], &c = P[i + 1];
    const double J = sign * Cross2(Sub2(b, a), Sub2(c, a));
    for (const auto &[x, y, wt] : rules.triangle)
    {
      samples.push_back({{a[0] + x * (b[0] - a[0]) + y * (c[0] - a[0]),
                          a[1] + x * (b[1] - a[1]) + y * (c[1] - a[1])},
                         wt * J});
    }
  }
  for (const auto &cs : region.circular)
  {
    // The sector of the arc in polar coordinates about c (psi from -beta to beta about
    // u_mid, r from 0 to w: exact in r), minus the triangle (c, E, A) of its ends by the
    // triangle rule (NOTES W11).
    const Point2 t{-cs.u_mid[1], cs.u_mid[0]};
    for (const auto &[xa, wa] : rules.arc)
    {
      const double psi = cs.beta * (2.0 * xa - 1.0), cp = std::cos(psi), sp = std::sin(psi);
      const Point2 e{cp * cs.u_mid[0] + sp * t[0], cp * cs.u_mid[1] + sp * t[1]};
      for (const auto &[xr, wr] : rules.radial)
      {
        const double r = cs.w * xr;
        samples.push_back({{cs.c[0] + r * e[0], cs.c[1] + r * e[1]},
                           sign * 2.0 * cs.beta * wa * cs.w * wr * r});
      }
    }
    const double cb = cs.w * std::cos(cs.beta), sb = cs.w * std::sin(cs.beta);
    const Point2 E{cs.c[0] + cb * cs.u_mid[0] - sb * t[0],
                   cs.c[1] + cb * cs.u_mid[1] - sb * t[1]},
        A{cs.c[0] + cb * cs.u_mid[0] + sb * t[0], cs.c[1] + cb * cs.u_mid[1] + sb * t[1]};
    AppendRegionSamples({{cs.c, E, A}, {}, {}}, -sign, rules, samples);
  }
  for (const auto &ps : region.parabolic)
  {
    // The map x(s, l) = P + s (Q - P) + l s (1 - s) b, Jacobian s (1 - s) |(Q - P) x b|
    // (4.4): ParabolaPoints in s, RadialPoints in l, exact for the degree-D density.
    const Point2 d = Sub2(ps.Q, ps.P);
    const double K = std::fabs(Cross2(d, ps.b));
    for (const auto &[s, ws] : rules.parabola)
    {
      const double q = s * (1.0 - s);
      for (const auto &[l, wl] : rules.radial)
      {
        samples.push_back(
            {{ps.P[0] + s * d[0] + l * q * ps.b[0], ps.P[1] + s * d[1] + l * q * ps.b[1]},
             sign * ws * wl * q * K});
      }
    }
  }
}

LeafSite PieceSite(const OwnerGeometry &g, std::span<const std::int32_t> candidates,
                   std::int32_t chain, std::int32_t piece)
{
  const auto &ch = g.chains[chain];
  const auto k = static_cast<std::size_t>(piece);
  LeafSite s{false, ch.x[k], ch.x[(k + 1) % ch.x.size()], PieceDirection(ch, k, true),
             {},    {}};
  for (const auto c : candidates)
  {
    if (g.segments[c].chain == chain && g.segments[c].piece == piece)
    {
      s.segments.push_back(c);
    }
  }
  std::sort(s.segments.begin(), s.segments.end(), [&g](std::int32_t a, std::int32_t b)
            { return g.segments[a].t0 < g.segments[b].t0; });
  return s;
}

LeafSite NodeSite(const OwnerGeometry &g, std::span<const std::int32_t> candidates,
                  const Point3 &v)
{
  LeafSite s{true, v, v, {}, {}, {}};
  for (const auto c : candidates)
  {
    const auto &seg = g.segments[c];
    const auto &ch = g.chains[seg.chain];
    const auto k = static_cast<std::size_t>(seg.piece);
    const bool at_a = seg.a == v && ch.x[k] == v,
               at_b = seg.b == v && ch.x[(k + 1) % ch.x.size()] == v;
    if (at_a || at_b)
    {
      s.segments.push_back(c);
      s.out.push_back(PieceDirection(ch, k, at_a));
    }
  }
  return s;
}

namespace
{

// A polygon of a leaf with one owner after the owner walls, and its TIE (3.5 (c1)).
struct OwnedPolygon
{
  std::int32_t owner = kPartOutside;
  bool tie = false;
  std::int32_t tie_other = -1;
  std::vector<Point2> polygon;
};

// Every vertex of the polygon within delta of the line (a signed 3D distance).
bool InWall(std::span<const Point2> polygon, const FaceLine &line, double delta)
{
  return !polygon.empty() &&
         std::all_of(polygon.begin(), polygon.end(), [&](const Point2 &p)
                     { return std::fabs(LineValue(line, p)) <= delta; });
}

// A piece's owner walls: the planes normal to u at each owner boundary, in increasing t,
// each split in one pass; a polygon in a wall goes whole to the owner on the + side of
// LexPositive(u) (the later owner when u is lexicographically positive), as TIE.
std::vector<OwnedPolygon> PieceWalls(const FaceFrame &f, std::span<const Point2> leaf,
                                     const LeafSite &site, const OwnerGeometry &g)
{
  std::vector<OwnedPolygon> owned;
  std::vector<Point2> rest(leaf.begin(), leaf.end());
  const bool forward_plus = LexPositive(site.u) == site.u;
  for (std::size_t j = 1; j < site.segments.size() && !rest.empty(); j++)
  {
    const auto &below = g.segments[site.segments[j - 1]],
               &above = g.segments[site.segments[j]];
    if (below.owner == above.owner)
    {
      continue;
    }
    const FaceLine wall = PlaneTrace(f, above.a, site.u);
    if (InWall(rest, wall, g.delta))
    {
      const auto plus = forward_plus ? above.owner : below.owner;
      owned.push_back(
          {plus, true, (plus == above.owner) ? below.owner : above.owner, rest});
      rest.clear();
      break;
    }
    auto split = SplitPolygon(rest, wall);
    if (!split.minus.empty())
    {
      owned.push_back({below.owner, false, -1, std::move(split.minus)});
    }
    rest = std::move(split.plus);
  }
  if (!rest.empty() && !site.segments.empty())
  {
    owned.push_back({g.segments[site.segments.back()].owner, false, -1, std::move(rest)});
  }
  return owned;
}

// Two incident segments of a node that are consecutive pieces of one chain.
bool ConsecutiveAt(const OwnerSegment &a, const OwnerSegment &b)
{
  return a.chain == b.chain && (a.b == b.a || b.b == a.a);
}

// A node's walls (NOTES W13): the cell of incident piece i is {x : (x - v) . (w_j - w_i) >=
// 0 for every j} (the nearest incident LINE, 3.3); one owner: the leaf whole. A polygon
// within delta of the plane between cells i and j of two owners goes whole to the + side of
// the plane's lexicographically positive normal where i and j are consecutive pieces of one
// chain (a wedge plane, c1), else to the smaller canonical index, as TIE; equal directions:
// the smaller (owner, i) takes the region.
std::vector<OwnedPolygon> NodeWalls(const FaceFrame &f, std::span<const Point2> leaf,
                                    const LeafSite &site, const OwnerGeometry &g)
{
  const std::size_t k = site.segments.size();
  std::vector<OwnedPolygon> owned;
  bool one = true;
  for (std::size_t i = 1; i < k; i++)
  {
    one = one && g.segments[site.segments[i]].owner == g.segments[site.segments[0]].owner;
  }
  if (k == 0)
  {
    return owned;
  }
  if (one)
  {
    owned.push_back(
        {g.segments[site.segments[0]].owner, false, -1, {leaf.begin(), leaf.end()}});
    return owned;
  }
  for (std::size_t i = 0; i < k; i++)
  {
    const auto &si = g.segments[site.segments[i]];
    OwnedPolygon cell{si.owner, false, -1, {leaf.begin(), leaf.end()}};
    for (std::size_t j = 0; j < k && !cell.polygon.empty(); j++)
    {
      const auto &sj = g.segments[site.segments[j]];
      const Point3 m = Sub3(site.out[j], site.out[i]);
      if (j == i || !(Dot3(m, m) > 0.0))
      {
        const bool other_first = j != i && std::tie(sj.owner, j) < std::tie(si.owner, i);
        other_first ? cell.polygon.clear() : void();
        continue;
      }
      const Point3 nu = Unit3(m);
      const FaceLine wall = PlaneTrace(f, site.p, nu);
      if (si.owner != sj.owner && InWall(leaf, wall, g.delta))
      {
        // (c1) read on the leaf, so that cells i and j decide alike.
        const std::int32_t plus = ConsecutiveAt(si, sj)
                                      ? ((LexPositive(nu) == nu) ? si.owner : sj.owner)
                                      : std::min(si.owner, sj.owner);
        (plus == si.owner) ? void(cell.tie = true) : cell.polygon.clear();
        cell.tie_other = (plus == si.owner) ? sj.owner : cell.tie_other;
        continue;
      }
      cell.polygon = SplitPolygon(cell.polygon, wall).plus;
    }
    if (!cell.polygon.empty())
    {
      owned.push_back(std::move(cell));
    }
  }
  return owned;
}

}  // namespace

namespace
{

// An owned polygon cut by a strip (4.3 (i)): outside above, outside below, inside; all
// positive polygons, each split from one pass.
void StripParts(OwnedPolygon q, const FaceLine &lateral, double w,
                std::vector<CutPart> &parts)
{
  auto upper = SplitPolygon(q.polygon, {lateral.m, lateral.c - w});
  auto lower = SplitPolygon(upper.minus, {{-lateral.m[0], -lateral.m[1]}, -lateral.c - w});
  for (auto *out : {&upper.plus, &lower.plus})
  {
    if (!out->empty())
    {
      parts.push_back({kPartOutside, 1.0, false, -1, {std::move(*out), {}, {}}});
    }
  }
  if (!lower.minus.empty())
  {
    parts.push_back({q.owner, 1.0, q.tie, q.tie_other, {std::move(lower.minus), {}, {}}});
  }
}

// An owned polygon cut by a disk (4.3 (ii)): its inside (chord polygon + circular segments)
// to the owner; its outside the polygon minus the inside (NOTES W12), OUTSIDE.
void DiskParts(OwnedPolygon q, const Point2 &c, double w, std::vector<CutPart> &parts)
{
  ConvexRegion inside = CapDisk(q.polygon, c, w);
  if (inside.chord.empty() && inside.circular.empty())
  {
    parts.push_back({kPartOutside, 1.0, false, -1, {std::move(q.polygon), {}, {}}});
    return;
  }
  if (!(inside.circular.empty() && inside.chord == q.polygon))
  {
    parts.push_back({kPartOutside, 1.0, false, -1, {q.polygon, {}, {}}});
    parts.push_back({kPartOutside, -1.0, false, -1, inside});
  }
  parts.push_back({q.owner, 1.0, q.tie, q.tie_other, std::move(inside)});
}

// A site's form in the face (design note 4.3 (i), (i'), (ii)): a LINE (a piece parallel to
// the face, C10: its ends' heights within delta; the strip about its trace at the mean
// height) or a POINT (a node at its projection; a piece normal to the face, C21: its
// in-face direction within delta / R, at its piercing point, h = 0); w2 = R^2 - h^2.
// exact = false for a piece neither parallel nor normal to the face.
struct SiteForm
{
  bool exact = false, line = false;
  Point2 c{};
  FaceLine lateral{};
  double h = 0.0, w2 = 0.0;
};
SiteForm FormOf(const FaceFrame &f, const LeafSite &site, const OwnerGeometry &g)
{
  SiteForm s;
  const double R = g.R;
  if (site.node)
  {
    s.h = HeightOverFace(f, site.p);
    s.w2 = R * R - s.h * s.h;
    s.c = InFace(f, site.p);
    s.exact = true;
    return s;
  }
  const double ha = HeightOverFace(f, site.p), hb = HeightOverFace(f, site.q);
  const Point2 uf{Dot3(site.u, f.e1), Dot3(site.u, f.e2)};
  if (std::fabs(hb - ha) <= g.delta)
  {
    s.h = 0.5 * (ha + hb);
    s.w2 = R * R - s.h * s.h;
    s.exact = s.line = true;
    s.lateral = PlaneTrace(f, site.p, Unit3(Cross3(f.n, site.u)));
  }
  else if (std::sqrt(Dot2(uf, uf)) <= g.delta / R)
  {
    const double tau = -ha / Dot3(site.u, f.n);
    s.c = InFace(f, {site.p[0] + tau * site.u[0], site.p[1] + tau * site.u[1],
                     site.p[2] + tau * site.u[2]});
    s.w2 = R * R;
    s.exact = true;
  }
  return s;
}

// A site's owner walls (design note 4.3, NOTES W13): a node's wedge cells, a piece's owner
// walls.
std::vector<OwnedPolygon> SiteWalls(const FaceFrame &f, std::span<const Point2> polygon,
                                    const LeafSite &site, const OwnerGeometry &g)
{
  return site.node ? NodeWalls(f, polygon, site, g) : PieceWalls(f, polygon, site, g);
}

// An owned polygon cut by N's boundary of one site's form: the strip of a line, the disk of
// a point (its radius sqrt(w2)); all OUTSIDE where w2 <= 0.
void BoundaryParts(OwnedPolygon q, const SiteForm &s, std::vector<CutPart> &parts)
{
  if (!(s.w2 > 0.0))
  {
    parts.push_back({kPartOutside, 1.0, false, -1, {std::move(q.polygon), {}, {}}});
    return;
  }
  const double w = std::sqrt(s.w2);
  s.line ? StripParts(std::move(q), s.lateral, w, parts)
         : DiskParts(std::move(q), s.c, w, parts);
}

// C26: the order of two sites in the two-site formulas: a node before a piece; else the
// lexicographically smaller point (a piece: its smaller end, then its other end) first.
bool SiteBefore(const LeafSite &a, const LeafSite &b)
{
  if (a.node != b.node)
  {
    return a.node;
  }
  auto key = [](const LeafSite &s) -> std::pair<Point3, Point3>
  {
    const bool flip = !s.node && s.q < s.p;
    return {flip ? s.q : s.p, s.node ? s.p : (flip ? s.p : s.q)};
  };
  return key(a) < key(b);
}

// The distance of x from a site as the cut reads it: a node's point, a piece's line.
double SiteDistance(const LeafSite &s, const Point3 &x)
{
  const Point3 e = Sub3(x, s.p);
  const double t = s.node ? 0.0 : Dot3(e, s.u);
  const Point3 r{e[0] - t * s.u[0], e[1] - t * s.u[1], e[2] - t * s.u[2]};
  return std::sqrt(Dot3(r, r));
}

// A polygon after both sites' owner walls: a's owner and b's owner of the same polygon.
struct TwoOwned
{
  OwnedPolygon a, b;
};
std::vector<TwoOwned> BothWalls(const FaceFrame &f, std::span<const Point2> leaf,
                                const LeafSite &a, const LeafSite &b,
                                const OwnerGeometry &g)
{
  std::vector<TwoOwned> out;
  for (auto &qa : SiteWalls(f, leaf, a, g))
  {
    for (auto &qb : SiteWalls(f, qa.polygon, b, g))
    {
      OwnedPolygon pa{qa.owner, qa.tie, qa.tie_other, qb.polygon};
      out.push_back({std::move(pa), std::move(qb)});
    }
  }
  return out;
}

// 3.5 (c2): a polygon of a leaf in the medial plane of a planar pair goes whole to the
// smaller owner index, cut by N's boundary of that owner's site; its inside is TIE where
// the owners differ ((c1) first: a polygon already in an owner wall keeps its TIE).
void MedialTieParts(TwoOwned q, const SiteForm &fa, const SiteForm &fb,
                    std::vector<CutPart> &parts)
{
  const bool first = q.a.owner <= q.b.owner;
  const std::int32_t other = first ? q.b.owner : q.a.owner;
  OwnedPolygon w = first ? std::move(q.a) : std::move(q.b);
  if (!w.tie && other != w.owner)
  {
    w.tie = true;
    w.tie_other = other;
  }
  BoundaryParts(std::move(w), first ? fa : fb, parts);
}

// A two-owner polygon split by a medial line (its value > 0 on b's side, from one pass),
// each side cut by N's boundary of its own site; a polygon lying in the line (every value
// 0: both sides the whole polygon) to a.
void MedialLineParts(TwoOwned q, const FaceLine &wall, const SiteForm &fa,
                     const SiteForm &fb, std::vector<CutPart> &parts)
{
  auto split = SplitPolygon(q.a.polygon, wall);
  if (!split.plus.empty() && split.plus == split.minus)
  {
    split.plus.clear();
  }
  if (!split.minus.empty())
  {
    q.a.polygon = std::move(split.minus);
    BoundaryParts(std::move(q.a), fa, parts);
  }
  if (!split.plus.empty())
  {
    q.b.polygon = std::move(split.plus);
    BoundaryParts(std::move(q.b), fb, parts);
  }
}

// C25 (P4-R22): two lines' medial wall. The polygon is clipped by each site's line first,
// so that in each part the signed values keep their signs sigma_a, sigma_b (those of the
// clip's sides, no normal oriented by a centroid); there |line_a| - |line_b| = sigma_a
// line_a - sigma_b line_b is one line, positive on b's side.
void LineLineParts(const TwoOwned &q, const SiteForm &fa, const SiteForm &fb,
                   std::vector<CutPart> &parts)
{
  const FaceLine &la = fa.lateral, &lb = fb.lateral;
  auto sa = SplitPolygon(q.a.polygon, la);
  for (auto *pa : {&sa.plus, &sa.minus})
  {
    if (pa->empty())
    {
      continue;
    }
    const double ga = (pa == &sa.plus) ? 1.0 : -1.0;
    auto sb = SplitPolygon(*pa, lb);
    for (auto *pb : {&sb.plus, &sb.minus})
    {
      if (pb->empty())
      {
        continue;
      }
      const double gb = (pb == &sb.plus) ? 1.0 : -1.0;
      const FaceLine wall{{ga * la.m[0] - gb * lb.m[0], ga * la.m[1] - gb * lb.m[1]},
                          ga * la.c - gb * lb.c};
      TwoOwned part{{q.a.owner, q.a.tie, q.a.tie_other, *pb}, q.b};
      part.b.polygon = *pb;
      MedialLineParts(std::move(part), wall, fa, fb, parts);
    }
  }
}

// The strip part of ParabolaParts: P owns the strip polygon cap the parabola's convex side
// (focus P', directrix L's trace), L the strip polygon minus it (NOTES W12).
void ParabolaStripParts(OwnedPolygon qp, OwnedPolygon ql, std::vector<Point2> mid,
                        const SiteForm &fp, const SiteForm &fl, std::vector<CutPart> &parts)
{
  if (mid.empty())
  {
    return;
  }
  ConvexRegion inside = CapParabola(mid, fp.c, fl.lateral);
  if (inside.chord.empty() && inside.parabolic.empty())
  {
    parts.push_back({ql.owner, 1.0, ql.tie, ql.tie_other, {std::move(mid), {}, {}}});
    return;
  }
  if (!(inside.parabolic.empty() && inside.chord == mid))
  {
    parts.push_back({ql.owner, 1.0, ql.tie, ql.tie_other, {mid, {}, {}}});
    parts.push_back({ql.owner, -1.0, ql.tie, ql.tie_other, inside});
  }
  parts.push_back({qp.owner, 1.0, qp.tie, qp.tie_other, std::move(inside)});
}

// 4.3 (iii), P4-R1 (vii): a point site P (form fp, its owned polygon qp) and another line
// site L (fl, ql) at one height: N = P's disk + L's strip |line| < w. Inside the strip
// every point is in N and nearer P exactly on the parabola's convex side (CapParabola);
// beyond it the strip is out of reach and P owns its disk (there |x - P'| < w <=
// |line(x)|), the rest OUTSIDE.
void ParabolaParts(OwnedPolygon qp, OwnedPolygon ql, const SiteForm &fp, const SiteForm &fl,
                   std::vector<CutPart> &parts)
{
  const FaceLine &l = fl.lateral;
  const double w = (fl.w2 > 0.0) ? std::sqrt(fl.w2) : 0.0;
  auto upper = SplitPolygon(qp.polygon, {l.m, l.c - w});
  auto lower = SplitPolygon(upper.minus, {{-l.m[0], -l.m[1]}, -l.c - w});
  for (auto *band : {&upper.plus, &lower.plus})
  {
    if (!band->empty())
    {
      BoundaryParts({qp.owner, qp.tie, qp.tie_other, std::move(*band)}, fp, parts);
    }
  }
  ParabolaStripParts(std::move(qp), std::move(ql), std::move(lower.minus), fp, fl, parts);
}

// C24 (P4-R27): a point site P (at xp) within delta of the line of another line site L. L's
// near end e (the end nearer xp; equal: the lexicographically smaller) and the plane
// through e normal to L: on L's side of it (L's slab, and beyond its far end) L takes the
// point; beyond it the wall is the bisector of P and e's node site (a two-site cut of
// points).
void NearLineParts(const FaceFrame &f, std::span<const Point2> leaf, const LeafSite &P,
                   const Point3 &xp, const LeafSite &L, const OwnerGeometry &g,
                   std::span<const std::int32_t> candidates, LeafCut &cut)
{
  const Point3 dp = Sub3(xp, L.p), dq = Sub3(xp, L.q);
  const bool near_p =
      Dot3(dp, dp) < Dot3(dq, dq) || (Dot3(dp, dp) == Dot3(dq, dq) && L.p < L.q);
  const double side = near_p ? 1.0 : -1.0;
  const Point3 &e = near_p ? L.p : L.q, nu{side * L.u[0], side * L.u[1], side * L.u[2]};
  auto split = SplitPolygon(leaf, PlaneTrace(f, e, nu));
  if (!split.plus.empty() && split.plus == split.minus)
  {
    split.minus.clear();
  }
  LeafCut slab{true, {}}, beyond{true, {}};
  if (!split.plus.empty())
  {
    slab = CutLeafOneSite(f, split.plus, L, g);
  }
  if (!split.minus.empty())
  {
    beyond = CutLeafTwoSites(f, split.minus, P, NodeSite(g, candidates, e), g, candidates);
  }
  cut.exact = slab.exact && beyond.exact;
  for (const auto *c : {&slab, &beyond})
  {
    cut.parts.insert(cut.parts.end(), c->parts.begin(), c->parts.end());
  }
  if (!cut.exact)
  {
    cut.parts.clear();
  }
}

// A point site and another line site (4.3 (iii)): the parabola, or C24 where the point's
// projection lies within delta of the line's trace (the parabola's focal distance p).
LeafCut PointLineCut(const FaceFrame &f, std::span<const Point2> leaf, const LeafSite &a,
                     const LeafSite &b, const SiteForm &fa, const SiteForm &fb,
                     const OwnerGeometry &g, std::span<const std::int32_t> candidates)
{
  const bool a_point = !fa.line;
  const LeafSite &P = a_point ? a : b, &L = a_point ? b : a;
  const SiteForm &fp = a_point ? fa : fb, &fl = a_point ? fb : fa;
  LeafCut cut{true, {}};
  // C24's condition by the predicate the point API shares (P4-R36), on the projections onto
  // the face (NOTES W18): the point's and the line's.
  const double un = Dot3(L.u, f.n);
  const Point3 u_face =
      Unit3({L.u[0] - un * f.n[0], L.u[1] - un * f.n[1], L.u[2] - un * f.n[2]});
  if (WithinDeltaOfLine(FromFace(f, fp.c), FromFace(f, InFace(f, L.p)), u_face, g.delta))
  {
    NearLineParts(f, leaf, P, P.node ? P.p : FromFace(f, fp.c), L, g, candidates, cut);
    return cut;
  }
  for (auto &q : BothWalls(f, leaf, a, b, g))
  {
    ParabolaParts(a_point ? std::move(q.a) : std::move(q.b),
                  a_point ? std::move(q.b) : std::move(q.a), fp, fl, cut.parts);
  }
  return cut;
}

}  // namespace

CutPart PolygonInSiteWall(const FaceFrame &f, std::span<const Point2> polygon,
                          const LeafSite &site, const OwnerGeometry &g)
{
  auto owned = SiteWalls(f, polygon, site, g);
  CutPart part;
  if (owned.size() == 1 && owned[0].tie)
  {
    part = {owned[0].owner,
            1.0,
            true,
            owned[0].tie_other,
            {std::move(owned[0].polygon), {}, {}}};
  }
  return part;
}

LeafCut CutLeafOneSite(const FaceFrame &f, std::span<const Point2> leaf,
                       const LeafSite &site, const OwnerGeometry &g)
{
  LeafCut cut;
  const SiteForm s = FormOf(f, site, g);
  if (!s.exact)
  {
    return cut;
  }
  cut.exact = true;
  for (auto &q : SiteWalls(f, leaf, site, g))
  {
    BoundaryParts(std::move(q), s, cut.parts);
  }
  return cut;
}

LeafCut CutLeafTwoSites(const FaceFrame &f, std::span<const Point2> leaf,
                        const LeafSite &a0, const LeafSite &b0, const OwnerGeometry &g,
                        std::span<const std::int32_t> candidates)
{
  LeafCut cut;
  const bool swap = SiteBefore(b0, a0);
  const LeafSite &a = swap ? b0 : a0, &b = swap ? a0 : b0;
  const SiteForm fa = FormOf(f, a, g), fb = FormOf(f, b, g);
  if (!fa.exact || !fb.exact || std::fabs(std::fabs(fa.h) - std::fabs(fb.h)) > g.delta)
  {
    return cut;
  }
  const bool own = a.node && fb.line && (a.p == b.p || a.p == b.q);
  if (fa.line != fb.line && !own)
  {
    return PointLineCut(f, leaf, a, b, fa, fb, g, candidates);
  }
  cut.exact = true;
  // A planar pair (3.5 (c2)) with |d_a - d_b| <= delta at every vertex of the leaf.
  bool medial = !own;
  for (const auto &x : leaf)
  {
    const Point3 y = FromFace(f, x);
    medial = medial && std::fabs(SiteDistance(a, y) - SiteDistance(b, y)) <= g.delta;
  }
  // The medial line, positive on b's side: a node and its own piece, the piece's normal at
  // the node; two points, their perpendicular bisector (two lines: C25, part by part).
  FaceLine wall{};
  if (own)
  {
    const double side = (a.p == b.p) ? 1.0 : -1.0;
    wall = PlaneTrace(f, a.p, {side * b.u[0], side * b.u[1], side * b.u[2]});
  }
  else if (!fa.line)
  {
    const Point2 m = Sub2(fb.c, fa.c);
    wall = {m, -0.5 * (Dot2(m, fa.c) + Dot2(m, fb.c))};
  }
  for (auto &q : BothWalls(f, leaf, a, b, g))
  {
    if (medial)
    {
      MedialTieParts(std::move(q), fa, fb, cut.parts);
    }
    else if (fa.line)
    {
      LineLineParts(q, fa, fb, cut.parts);
    }
    else
    {
      MedialLineParts(std::move(q), wall, fa, fb, cut.parts);
    }
  }
  return cut;
}

}  // namespace palace::identv2::owners
