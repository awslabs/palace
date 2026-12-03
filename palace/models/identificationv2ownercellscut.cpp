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

// A crossing of a polygon's boundary with a circle: its point, its edge and whether the
// walk enters the disk there.
struct CircleHit
{
  Point2 x{};
  std::size_t edge = 0;
  bool entry = false;
};

// The crossings of edge i (p to q, the vertices' values fp, fq = |x - c|^2 - w^2 computed
// once) with the circle, in the walk's order: the quadratic |a - c + tau (b - a)|^2 - w^2
// read from the edge's lexicographically smaller end a, its roots by their stable forms (no
// difference of nearly equal terms), clamped to [0, 1]. Both ends outside: two crossings
// where the edge's nearest point to c lies inside its open span and the disk.
void EdgeHits(const Point2 &p, double fp, const Point2 &q, double fq, const Point2 &c,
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
  const Point2 d = Sub2(b, a), e = Sub2(a, c);
  const double A = Dot2(d, d), B = Dot2(e, d), disc = B * B - A * fa;
  const double sq = std::sqrt(std::max(disc, 0.0));
  auto at = [&a, &d](double t)
  {
    t = std::clamp(t, 0.0, 1.0);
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

}  // namespace

ConvexRegion CapDisk(std::span<const Point2> polygon, const Point2 &c, double w)
{
  ConvexRegion r;
  const std::size_t n = polygon.size();
  if (n < 3 || !(w > 0.0))
  {
    return r;
  }
  std::vector<double> f(n);
  bool all_in = true;
  for (std::size_t i = 0; i < n; i++)
  {
    const Point2 e = Sub2(polygon[i], c);
    f[i] = Dot2(e, e) - w * w;
    all_in = all_in && f[i] < 0.0;
  }
  // The boundary walk: kind 0 an inside vertex, 1 an entry, 2 an exit.
  struct WalkPoint
  {
    Point2 x{};
    std::size_t edge = 0;
    int kind = 0;
  };
  std::vector<WalkPoint> walk;
  std::vector<CircleHit> hits;
  bool any_hit = false;
  for (std::size_t i = 0; i < n; i++)
  {
    if (f[i] < 0.0)
    {
      walk.push_back({polygon[i], i, 0});
    }
    hits.clear();
    EdgeHits(polygon[i], f[i], polygon[(i + 1) % n], f[(i + 1) % n], c, i, hits);
    for (const auto &h : hits)
    {
      walk.push_back({h.x, i, h.entry ? 1 : 2});
      any_hit = true;
    }
  }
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
    AppendRegionSamples({{cs.c, E, A}, {}}, -sign, rules, samples);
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
      parts.push_back({kPartOutside, 1.0, false, -1, {std::move(*out), {}}});
    }
  }
  if (!lower.minus.empty())
  {
    parts.push_back({q.owner, 1.0, q.tie, q.tie_other, {std::move(lower.minus), {}}});
  }
}

// An owned polygon cut by a disk (4.3 (ii)): its inside (chord polygon + circular segments)
// to the owner; its outside the polygon minus the inside (NOTES W12), OUTSIDE.
void DiskParts(OwnedPolygon q, const Point2 &c, double w, std::vector<CutPart> &parts)
{
  ConvexRegion inside = CapDisk(q.polygon, c, w);
  if (inside.chord.empty() && inside.circular.empty())
  {
    parts.push_back({kPartOutside, 1.0, false, -1, {std::move(q.polygon), {}}});
    return;
  }
  if (!(inside.circular.empty() && inside.chord == q.polygon))
  {
    parts.push_back({kPartOutside, 1.0, false, -1, {q.polygon, {}}});
    parts.push_back({kPartOutside, -1.0, false, -1, inside});
  }
  parts.push_back({q.owner, 1.0, q.tie, q.tie_other, std::move(inside)});
}

}  // namespace

LeafCut CutLeafOneSite(const FaceFrame &f, std::span<const Point2> leaf,
                       const LeafSite &site, const OwnerGeometry &g)
{
  LeafCut cut;
  const double R = g.R;
  bool strip = false;
  Point2 c{};
  FaceLine lateral;
  double w2 = 0.0;
  std::vector<OwnedPolygon> owned;
  if (site.node)
  {
    // (ii) a node at height h: the disk of radius sqrt(R^2 - h^2) about its projection.
    const double h = HeightOverFace(f, site.p);
    w2 = R * R - h * h;
    c = InFace(f, site.p);
    owned = NodeWalls(f, leaf, site, g);
  }
  else
  {
    const double ha = HeightOverFace(f, site.p), hb = HeightOverFace(f, site.q);
    const Point2 uf{Dot3(site.u, f.e1), Dot3(site.u, f.e2)};
    if (std::fabs(hb - ha) <= g.delta)
    {
      // (i) parallel (C10): the strip about the piece's trace at the mean height.
      const double h = 0.5 * (ha + hb);
      w2 = R * R - h * h;
      strip = true;
      lateral = PlaneTrace(f, site.p, Unit3(Cross3(f.n, site.u)));
    }
    else if (std::sqrt(Dot2(uf, uf)) <= g.delta / R)
    {
      // (i') normal (C21): a point site at its piercing point, h = 0.
      const double tau = -ha / Dot3(site.u, f.n);
      c = InFace(f, {site.p[0] + tau * site.u[0], site.p[1] + tau * site.u[1],
                     site.p[2] + tau * site.u[2]});
      w2 = R * R;
    }
    else
    {
      return cut;
    }
    owned = PieceWalls(f, leaf, site, g);
  }
  cut.exact = true;
  const double w = (w2 > 0.0) ? std::sqrt(w2) : 0.0;
  for (auto &q : owned)
  {
    if (!(w2 > 0.0))
    {
      cut.parts.push_back({kPartOutside, 1.0, false, -1, {std::move(q.polygon), {}}});
    }
    else
    {
      strip ? StripParts(std::move(q), lateral, w, cut.parts)
            : DiskParts(std::move(q), c, w, cut.parts);
    }
  }
  return cut;
}

}  // namespace palace::identv2::owners
