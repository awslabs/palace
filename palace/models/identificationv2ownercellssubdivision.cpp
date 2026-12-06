// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2ownercellssubdivision.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include "models/identificationv2geometry.hpp"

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

double Norm3(const Point3 &a)
{
  return std::sqrt(Dot3(a, a));
}

Point2 Sub2(const Point2 &a, const Point2 &b)
{
  return {a[0] - b[0], a[1] - b[1]};
}

double Cross2(const Point2 &a, const Point2 &b)
{
  return a[0] * b[1] - a[1] * b[0];
}

double Dist2(const Point2 &a, const Point2 &b)
{
  return std::hypot(a[0] - b[0], a[1] - b[1]);
}

// A polygon's area about its first vertex (design note 4.3b's area check).
double PolygonArea(std::span<const Point2> q)
{
  double a = 0.0;
  for (std::size_t i = 1; i + 1 < q.size(); i++)
  {
    a += Cross2(Sub2(q[i], q[0]), Sub2(q[i + 1], q[0]));
  }
  return 0.5 * a;
}

NamedStop CurvedStop(std::span<const Point3> vertices, int order, bool degenerate = false)
{
  std::ostringstream msg;
  msg.precision(17);
  msg << (degenerate ? "degenerate target element (a face frame that is not finite)"
                     : "curved target element")
      << ": not served by identification v2 in v1 (order " << order << ", vertices";
  for (const auto &v : vertices)
  {
    msg << " (" << v[0] << ", " << v[1] << ", " << v[2] << ")";
  }
  msg << ")";
  return {false,
          std::string(degenerate ? kStopDegenerateTargetElement : kStopCurvedTargetElement),
          msg.str()};
}

std::array<Point3, 3> Sorted(std::array<Point3, 3> t)
{
  std::sort(t.begin(), t.end());
  return t;
}

}  // namespace

TargetTriangles FlatTriangles(std::span<const Point3> vertices, int order, double delta)
{
  TargetTriangles out;
  const std::size_t n = vertices.size();
  if (order == 1 && n == 3)
  {
    out.triangles.push_back(Sorted({vertices[0], vertices[1], vertices[2]}));
  }
  else if (order == 1 && n == 4)
  {
    const auto s = static_cast<std::size_t>(
        std::min_element(vertices.begin(), vertices.end()) - vertices.begin());
    const Point3 &v = vertices[s], &next = vertices[(s + 1) % 4],
                 &opp = vertices[(s + 2) % 4], &prev = vertices[(s + 3) % 4];
    const Point3 nrm = Cross3(Sub3(next, v), Sub3(prev, v));
    const double len = Norm3(nrm);
    const bool normal = std::isfinite(len) && len > 0.0;  // P4-R46: else degenerate
    if (!normal || !(std::fabs(Dot3(Sub3(opp, v), nrm)) <= delta * len))
    {
      out.stop = CurvedStop(vertices, order, !normal);
      return out;
    }
    out.triangles = {Sorted({v, next, opp}), Sorted({v, opp, prev})};
    std::sort(out.triangles.begin(), out.triangles.end());
  }
  else
  {
    out.stop = CurvedStop(vertices, order);
    return out;
  }
  // P4-R46: each triangle's face frame (SubdivideElement's, from the same sorted corners)
  // finite in every component, else the element is degenerate: raw and counted, not cut.
  for (const auto &t : out.triangles)
  {
    const FaceFrame f = MakeFaceFrame(t[0], t[1], t[2]);
    for (const Point3 &p : {f.o, f.e1, f.e2, f.n})
    {
      if (!(std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2])))
      {
        out.triangles.clear();
        out.stop = CurvedStop(vertices, order, true);
        return out;
      }
    }
  }
  return out;
}

namespace
{

constexpr double kInf = std::numeric_limits<double>::infinity();

// A site of a leaf (design note 3.1, 4.3): a kept node (its point, bitwise: a junction of
// chain ends is one node) or a kept piece (chain, piece); nodes first, in lexicographic
// order, then pieces.
struct SiteRef
{
  bool node = false;
  Point3 p{};
  std::int32_t chain = -1, piece = -1;
};
bool SiteLess(const SiteRef &a, const SiteRef &b)
{
  if (a.node != b.node)
  {
    return a.node;
  }
  return std::tie(a.p, a.chain, a.piece) < std::tie(b.p, b.chain, b.piece);
}
bool SiteEqual(const SiteRef &a, const SiteRef &b)
{
  return a.node == b.node && a.p == b.p && a.chain == b.chain && a.piece == b.piece;
}

// The sites within reach of one flat triangle (design note 4.1): its candidate owner
// segments, their kept pieces, the pieces' kept nodes, and the sites with an owner change
// (their walls, C29). A kept node without an incident candidate segment (P4-R45): beyond
// the find's range it is NOT ACTIVE (beyond R + r_K of the root's centroid, so at least R
// from every point of the root: where it is the nearest site every site is at least R
// away, OUTSIDE by 4.2); in the range (the two rules disagree) a leaf it reaches is not
// cut.
enum class NodeState : std::int8_t
{
  kAttached,
  kBeyond,
  kInRange
};
struct ElementSites
{
  std::vector<std::int32_t> candidates;
  std::vector<SiteRef> pieces, nodes;
  std::vector<NodeState> node_state;
  std::vector<LeafSite> wall_sites;
};

bool OwnerChanges(const LeafSite &s, const OwnerGeometry &g)
{
  return std::any_of(s.segments.begin(), s.segments.end(), [&](std::int32_t c)
                     { return g.segments[c].owner != g.segments[s.segments[0]].owner; });
}

ElementSites SitesOf(const OwnerGeometry &g, const SegmentGrid &grid, const Point3 &cK,
                     double radius)
{
  ElementSites es;
  const std::vector<std::int32_t> candidates = grid.Near(cK, radius);
  for (const auto c : candidates)
  {
    const auto &seg = g.segments[c];
    const auto &ch = g.chains[seg.chain];
    const auto k = static_cast<std::size_t>(seg.piece);
    es.pieces.push_back({false, {}, seg.chain, seg.piece});
    es.nodes.push_back({true, ch.x[k], -1, -1});
    es.nodes.push_back({true, ch.x[(k + 1) % ch.x.size()], -1, -1});
  }
  for (auto *v : {&es.pieces, &es.nodes})
  {
    std::sort(v->begin(), v->end(), SiteLess);
    v->erase(std::unique(v->begin(), v->end(), SiteEqual), v->end());
  }
  for (const auto &s : es.nodes)
  {
    auto site = NodeSite(g, candidates, s.p);
    es.node_state.push_back(!site.segments.empty()        ? NodeState::kAttached
                            : grid.Reads(cK, radius, s.p) ? NodeState::kInRange
                                                          : NodeState::kBeyond);
    OwnerChanges(site, g) ? es.wall_sites.push_back(std::move(site)) : void();
  }
  for (const auto &s : es.pieces)
  {
    auto site = PieceSite(g, candidates, s.chain, s.piece);
    OwnerChanges(site, g) ? es.wall_sites.push_back(std::move(site)) : void();
  }
  es.candidates = candidates;
  return es;
}

// A leaf's tests (design note 4.2, 4.3): its centroid c, r_L, d1 (over the candidate owner
// segments, closed), OUTSIDE, inside N, its ACTIVE sites (dist(c, s) - r_L < d1 + r_L +
// delta; an open piece whose three vertices all project at t <= delta or all at t >= L -
// delta is not active: the DOMINANCE RULE, C20; a kept node is active only with an incident
// candidate segment, P4-R45) and the owners of the active owner segments. premise: a kept
// node in the window without an incident candidate segment inside the find's range
// (P4-R45: the leaf is not cut).
struct LeafInfo
{
  Point3 c{};
  double r_L = 0.0, d1 = kInf;
  bool outside = false, in_n = false, premise = false;
  std::vector<SiteRef> active;
  std::vector<std::int32_t> owners;
};

LeafInfo InfoOf(const FaceFrame &f, const std::array<Point2, 3> &leaf,
                const ElementSites &es, const OwnerGeometry &g)
{
  LeafInfo L;
  const Point2 c2{(leaf[0][0] + leaf[1][0] + leaf[2][0]) / 3.0,
                  (leaf[0][1] + leaf[1][1] + leaf[2][1]) / 3.0};
  L.c = FromFace(f, c2);
  for (const auto &v : leaf)
  {
    L.r_L = std::max(L.r_L, Dist2(v, c2));
  }
  std::vector<double> d(es.candidates.size());
  for (std::size_t i = 0; i < d.size(); i++)
  {
    const auto &seg = g.segments[es.candidates[i]];
    d[i] = SegmentDistance(L.c, seg.a, seg.b);
    L.d1 = std::min(L.d1, d[i]);
  }
  L.outside = L.d1 - L.r_L >= g.R + g.delta;
  L.in_n = L.d1 + L.r_L < g.R - g.delta;
  if (L.outside)
  {
    return L;
  }
  const double lim = L.d1 + L.r_L + g.delta;
  for (std::size_t i = 0; i < d.size(); i++)
  {
    (d[i] - L.r_L < lim) ? L.owners.push_back(g.segments[es.candidates[i]].owner) : void();
  }
  std::sort(L.owners.begin(), L.owners.end());
  L.owners.erase(std::unique(L.owners.begin(), L.owners.end()), L.owners.end());
  for (std::size_t i = 0; i < es.nodes.size(); i++)
  {
    if (!(Norm3(Sub3(L.c, es.nodes[i].p)) - L.r_L < lim))
    {
      continue;
    }
    const NodeState st = es.node_state[i];
    (st == NodeState::kAttached) ? L.active.push_back(es.nodes[i]) : void();
    L.premise = L.premise || st == NodeState::kInRange;
  }
  const std::array<Point3, 3> x{FromFace(f, leaf[0]), FromFace(f, leaf[1]),
                                FromFace(f, leaf[2])};
  for (const auto &s : es.pieces)
  {
    const auto &ch = g.chains[s.chain];
    const auto k = static_cast<std::size_t>(s.piece);
    const Point3 &a = ch.x[k], &b = ch.x[(k + 1) % ch.x.size()];
    if (!(SegmentDistance(L.c, a, b) - L.r_L < lim))
    {
      continue;
    }
    const Point3 u = PieceDirection(ch, k, true);
    const double len = Norm3(Sub3(b, a));
    int before = 0, beyond = 0;
    for (const auto &xj : x)
    {
      const double t = Dot3(Sub3(xj, a), u);
      before += (t <= g.delta) ? 1 : 0;
      beyond += (t >= len - g.delta) ? 1 : 0;
    }
    (before == 3 || beyond == 3) ? void() : L.active.push_back(s);
  }
  return L;
}

// d2 (design note 4.2): the distance from c to the nearest ACTIVE site of another owner
// than o1: a piece by its closed owner segments of another owner; a node when an incident
// owner segment at it has another owner.
double OtherOwnerDistance(const LeafInfo &L, std::int32_t o1, const ElementSites &es,
                          const OwnerGeometry &g)
{
  double d2 = kInf;
  for (const auto &s : L.active)
  {
    for (const auto c : es.candidates)
    {
      const auto &seg = g.segments[c];
      if (seg.owner == o1)
      {
        continue;
      }
      if (!s.node && seg.chain == s.chain && seg.piece == s.piece)
      {
        d2 = std::min(d2, SegmentDistance(L.c, seg.a, seg.b));
      }
      if (s.node && (seg.a == s.p || seg.b == s.p))
      {
        d2 = std::min(d2, Norm3(Sub3(L.c, s.p)));
      }
    }
  }
  return d2;
}

// The exact orientation sign of (a, b, c) seen from the face normal n (design note 3.6
// (1)'s predicate, P4-R21): Orient2dSign on the coordinate pair normal to n's largest
// component (cyclic, so right-handed with it), times that component's sign (NOTES W6).
int FaceOrientation(const Point3 &n, const Point3 &a, const Point3 &b, const Point3 &c)
{
  int k = 0;
  for (int i = 1; i < 3; i++)
  {
    k = (std::fabs(n[i]) > std::fabs(n[k])) ? i : k;
  }
  const int i = (k + 1) % 3, j = (k + 2) % 3;
  return ((n[k] > 0.0) ? 1 : -1) * Orient2dSign(a[i], a[j], b[i], b[j], c[i], c[j]);
}

Point2 Rot90(const Point2 &u)
{
  return {-u[1], u[0]};
}

Point2 Neg2(const Point2 &u)
{
  return {-u[0], -u[1]};
}

// The face line through p whose + side is the left of the unit direction d.
FaceLine LeftOf(const Point2 &p, const Point2 &d)
{
  const Point2 m = Rot90(d);
  return {m, -(m[0] * p[0] + m[1] * p[1])};
}

// A piece of a leaf after 4.3b's fans and the sites it holds (sorted, SiteLess).
struct FanPiece
{
  std::vector<Point2> polygon;
  std::vector<SiteRef> sites;
};

bool IncidentAt(const SiteRef &s, const Point3 &v, const OwnerGeometry &g)
{
  const auto &ch = g.chains[s.chain];
  const auto k = static_cast<std::size_t>(s.piece);
  return !s.node && (ch.x[k] == v || ch.x[(k + 1) % ch.x.size()] == v);
}

std::vector<SiteRef> WithSite(std::vector<SiteRef> S, const SiteRef &s)
{
  S.insert(std::upper_bound(S.begin(), S.end(), s, SiteLess), s);
  return S;
}

// One kept node's active incident piece seen from the node (design note 4.3b): its site,
// its unit kept direction out of v in the face, its angle and its far kept node.
struct StarPiece
{
  double angle = 0.0;
  SiteRef site;
  Point2 a{};
  Point3 far{};
};

// v's FAN (design note 4.3b; P4-R20, R21, R26) on one piece w holding at least two sites of
// v's star: the walls through v between consecutive active pieces a, b (counter-clockwise
// in the face) by the exact orientation sign of v and their far kept nodes: + (a gap below
// pi) the line along rot90(a) - rot90(b); - each piece's normal line at v with v's wedge
// between them; 0 the two normals coincide (a zero-width wedge); one active piece: its
// normal line, v's wedge behind it. Each sector (<= pi: two half-plane clips) of a piece p
// is split at p's FAR-END NORMAL: before it p and the sites not of v's star, beyond it
// every site but p; v's wedge keeps v and the sites not of v's star. False where a star
// piece does not lie at v's height over the face (4.6: the leaf is split).
bool ApplyFan(const FaceFrame &f, const Point3 &v, const FanPiece &w,
              const OwnerGeometry &g, std::vector<FanPiece> &next)
{
  const SiteRef node{true, v, -1, -1};
  std::vector<SiteRef> rest;
  std::vector<StarPiece> ks;
  const double hv = HeightOverFace(f, v);
  for (const auto &s : w.sites)
  {
    if (!IncidentAt(s, v, g))
    {
      (s.node && s.p == v) ? void() : rest.push_back(s);
      continue;
    }
    const auto &ch = g.chains[s.chain];
    const auto k = static_cast<std::size_t>(s.piece);
    const bool forward = ch.x[k] == v;
    const Point3 u = PieceDirection(ch, k, forward);
    const Point3 far = forward ? ch.x[(k + 1) % ch.x.size()] : ch.x[k];
    if (!(std::fabs(HeightOverFace(f, far) - hv) <= g.delta))
    {
      return false;
    }
    const Point2 a{Dot3(u, f.e1), Dot3(u, f.e2)};
    const double na = std::hypot(a[0], a[1]);
    ks.push_back({std::atan2(a[1], a[0]), s, {a[0] / na, a[1] / na}, far});
  }
  std::sort(
      ks.begin(), ks.end(), [](const StarPiece &x, const StarPiece &y)
      { return x.angle < y.angle || (x.angle == y.angle && SiteLess(x.site, y.site)); });
  struct Sector
  {
    bool node = false;
    std::size_t piece = 0;
    Point2 u0{}, u1{};
  };
  std::vector<Sector> sectors;
  const std::size_t n = ks.size();
  std::vector<Point2> lo(n), hi(n);
  for (std::size_t i = 0; i < n && n > 1; i++)
  {
    const std::size_t j = (i + 1) % n;
    const Point2 ra = Rot90(ks[i].a), rb = Rot90(ks[j].a);
    const int gap = FaceOrientation(f.n, v, ks[i].far, ks[j].far);
    if (gap > 0)
    {
      const Point2 m = Sub2(ra, rb);
      const double nm = std::hypot(m[0], m[1]);
      hi[i] = lo[j] = {m[0] / nm, m[1] / nm};
      continue;
    }
    hi[i] = ra;
    lo[j] = Neg2(rb);
    (gap < 0) ? sectors.push_back({true, 0, ra, Neg2(rb)}) : void();
  }
  if (n == 1)
  {
    lo[0] = Neg2(Rot90(ks[0].a));
    hi[0] = Rot90(ks[0].a);
    sectors.push_back({true, 0, hi[0], lo[0]});
  }
  for (std::size_t i = 0; i < n; i++)
  {
    sectors.push_back({false, i, lo[i], hi[i]});
  }
  const Point2 vf = InFace(f, v);
  auto positive = [](const std::vector<Point2> &q)
  { return q.size() >= 3 && PolygonArea(q) > 0.0; };
  for (const auto &sec : sectors)
  {
    auto q = SplitPolygon(SplitPolygon(w.polygon, LeftOf(vf, sec.u0)).plus,
                          LeftOf(vf, Neg2(sec.u1)))
                 .plus;
    if (!positive(q))
    {
      continue;
    }
    if (sec.node)
    {
      next.push_back({std::move(q), WithSite(rest, node)});
      continue;
    }
    const auto &p = ks[sec.piece];
    const Point2 wf = InFace(f, p.far);
    auto split = SplitPolygon(q, {p.a, -(p.a[0] * wf[0] + p.a[1] * wf[1])});
    if (positive(split.plus))
    {
      std::vector<SiteRef> beyond;
      std::copy_if(w.sites.begin(), w.sites.end(), std::back_inserter(beyond),
                   [&](const SiteRef &s) { return !SiteEqual(s, p.site); });
      next.push_back({std::move(split.plus), std::move(beyond)});
    }
    positive(split.minus) ? next.push_back({std::move(split.minus), WithSite(rest, p.site)})
                          : void();
  }
  return true;
}

// THE EXACT CUT AT A NODE (design note 4.3b) of a leaf with three or more active sites: the
// fans of the element's kept nodes in the lexicographic order of their coordinates, each
// applied to every piece still holding two of its star sites; THE AREA CHECK: the pieces'
// areas sum to the leaf's within delta x the leaf's perimeter (C3's scale), else false
// (area_check set) and the leaf is split.
bool NodeFans(const FaceFrame &f, const std::array<Point2, 3> &leaf, const LeafInfo &L,
              const ElementSites &es, const OwnerGeometry &g, std::vector<FanPiece> &work,
              bool &area_check)
{
  work = {{{leaf.begin(), leaf.end()}, L.active}};
  for (const auto &v : es.nodes)
  {
    std::vector<FanPiece> next;
    for (auto &w : work)
    {
      const auto in_star =
          std::count_if(w.sites.begin(), w.sites.end(), [&](const SiteRef &s)
                        { return SiteEqual(s, v) || IncidentAt(s, v.p, g); });
      if (in_star < 2)
      {
        next.push_back(std::move(w));
        continue;
      }
      if (!ApplyFan(f, v.p, w, g, next))
      {
        return false;
      }
    }
    work = std::move(next);
  }
  double sum = 0.0, perimeter = 0.0;
  for (const auto &w : work)
  {
    sum += PolygonArea(w.polygon);
  }
  for (std::size_t i = 0; i < 3; i++)
  {
    perimeter += Dist2(leaf[i], leaf[(i + 1) % 3]);
  }
  area_check = std::fabs(PolygonArea(leaf) - sum) > g.delta * perimeter;
  return !area_check;
}

LeafSite SiteOf(const SiteRef &s, const ElementSites &es, const OwnerGeometry &g)
{
  return s.node ? NodeSite(g, es.candidates, s.p)
                : PieceSite(g, es.candidates, s.chain, s.piece);
}

// The exact cut of a polygon holding one or two sites (design note 4.3 (i)-(iii)).
LeafCut CutWithSites(const FaceFrame &f, std::span<const Point2> polygon,
                     std::span<const SiteRef> sites, const ElementSites &es,
                     const OwnerGeometry &g)
{
  if (sites.size() == 1)
  {
    return CutLeafOneSite(f, polygon, SiteOf(sites[0], es, g), g);
  }
  if (sites.size() == 2)
  {
    return CutLeafTwoSites(f, polygon, SiteOf(sites[0], es, g), SiteOf(sites[1], es, g), g,
                           es.candidates);
  }
  return {};
}

// THE EXACT LEAF CUT (design note 4.3, 4.3b; C8): at most two active sites, the leaf cut
// whole; else 4.3b's pieces, each holding at most two sites, each cut; else not exact.
LeafCut CutLeaf(const FaceFrame &f, const std::array<Point2, 3> &leaf, const LeafInfo &L,
                const ElementSites &es, const OwnerGeometry &g, bool &area_check)
{
  if (L.active.size() <= 2)
  {
    return CutWithSites(f, leaf, L.active, es, g);
  }
  std::vector<FanPiece> work;
  LeafCut cut;
  if (!NodeFans(f, leaf, L, es, g, work, area_check) ||
      std::any_of(work.begin(), work.end(),
                  [](const FanPiece &w) { return w.sites.size() > 2; }))
  {
    return cut;
  }
  for (const auto &w : work)
  {
    auto part = CutWithSites(f, w.polygon, w.sites, es, g);
    if (!part.exact)
    {
      return {};
    }
    std::move(part.parts.begin(), part.parts.end(), std::back_inserter(cut.parts));
  }
  cut.exact = true;
  return cut;
}

}  // namespace

// THE AREA NET (P4-R44 (1)): an exact cut's parts' signed areas (chord polygons, circular
// and parabolic segments in closed form, 4.4's maps) sum to the leaf's within delta x its
// perimeter (4.3b's check, C3's scale), else the cut is not taken (split; at the floor
// UNCERTIFIED): no area is dropped silently.
double RegionArea(const ConvexRegion &r)
{
  double a = PolygonArea(r.chord);
  for (const auto &s : r.circular)
  {
    a += s.w * s.w * (s.beta - std::sin(s.beta) * std::cos(s.beta));
  }
  for (const auto &s : r.parabolic)
  {
    a += std::fabs(Cross2(Sub2(s.Q, s.P), s.b)) / 6.0;
  }
  return a;
}
bool PartsSumToLeaf(const std::array<Point2, 3> &leaf, std::span<const CutPart> parts,
                    double delta)
{
  double sum = 0.0, perimeter = 0.0;
  for (const auto &p : parts)
  {
    sum += p.sign * RegionArea(p.region);
  }
  for (std::size_t i = 0; i < 3; i++)
  {
    perimeter += Dist2(leaf[i], leaf[(i + 1) % 3]);
  }
  return std::fabs(PolygonArea(leaf) - sum) <= delta * perimeter;
}

namespace
{

double LongestEdge(const std::array<Point2, 3> &t)
{
  return std::max({Dist2(t[0], t[1]), Dist2(t[1], t[2]), Dist2(t[2], t[0])});
}

CutPart WholeLeaf(const std::array<Point2, 3> &t, std::int32_t owner)
{
  return {owner, 1.0, false, -1, {{t.begin(), t.end()}, {}, {}}};
}

}  // namespace

ElementCells SubdivideElement(std::span<const Point3> vertices, int order,
                              const OwnerGeometry &g, const SegmentGrid &grid)
{
  ElementCells cells;
  auto tt = FlatTriangles(vertices, order, g.delta);
  if (!tt.stop.ok)
  {
    cells.stop = std::move(tt.stop);
    return cells;
  }
  const double tau_int = kLeafFloorOverR * g.R;
  for (std::size_t ti = 0; ti < tt.triangles.size(); ti++)
  {
    const auto &T = tt.triangles[ti];
    const auto tri = static_cast<std::int32_t>(ti);
    const FaceFrame f = MakeFaceFrame(T[0], T[1], T[2]);
    const std::array<Point2, 3> root{InFace(f, T[0]), InFace(f, T[1]), InFace(f, T[2])};
    cells.frames.push_back(f);
    cells.roots.push_back(root);
    const Point3 cK{(T[0][0] + T[1][0] + T[2][0]) / 3.0,
                    (T[0][1] + T[1][1] + T[2][1]) / 3.0,
                    (T[0][2] + T[1][2] + T[2][2]) / 3.0};
    double rK = 0.0;
    for (const auto &v : T)
    {
      rK = std::max(rK, Norm3(Sub3(v, cK)));
    }
    const ElementSites es = SitesOf(g, grid, cK, g.R + rK);
    std::vector<std::array<Point2, 3>> level{root};
    for (int depth = 0; !level.empty(); depth++)
    {
      std::vector<std::array<Point2, 3>> next;
      for (const auto &leaf : level)
      {
        cells.leaves++;
        const LeafInfo L = InfoOf(f, leaf, es, g);
        if (L.outside)
        {
          cells.parts.push_back({tri, WholeLeaf(leaf, kPartOutside)});
          continue;
        }
        const std::int32_t o1 = L.in_n ? OwnerOfPoint(g, grid, L.c).owner : -1;
        if (L.in_n && L.d1 + L.r_L + g.delta <= OtherOwnerDistance(L, o1, es, g) - L.r_L)
        {
          cells.parts.push_back({tri, WholeLeaf(leaf, o1)});
          continue;
        }
        // C29: a leaf in an owner wall or wedge plane whose two owners are the only active
        // ones, inside N: whole as TIE to the wall's + side, read as the point API reads it
        // at the centroid (3.5 (d): a wedge plane's + side owner differs between the node's
        // wedge and the pieces' slabs); across N's boundary: the cut.
        bool whole = false;
        for (std::size_t w = 0; L.in_n && w < es.wall_sites.size() && !whole; w++)
        {
          auto t = PolygonInSiteWall(f, leaf, es.wall_sites[w], g);
          whole = t.tie && (o1 == t.owner || o1 == t.tie_other) &&
                  std::all_of(L.owners.begin(), L.owners.end(), [&](std::int32_t o)
                              { return o == t.owner || o == t.tie_other; });
          if (whole)
          {
            t.tie_other = (o1 == t.owner) ? t.tie_other : t.owner;
            t.owner = o1;
            cells.parts.push_back({tri, std::move(t)});
          }
        }
        if (whole)
        {
          continue;
        }
        bool area_check = false;
        auto cut = L.premise ? LeafCut{} : CutLeaf(f, leaf, L, es, g, area_check);
        cells.area_check_splits += area_check ? 1 : 0;
        cells.premise_splits += L.premise ? 1 : 0;
        const bool net = cut.exact && !PartsSumToLeaf(leaf, cut.parts, g.delta);
        cells.net_splits += net ? 1 : 0;
        if (cut.exact && !net)
        {
          cells.cut_leaves++;
          for (auto &p : cut.parts)
          {
            cells.parts.push_back({tri, std::move(p)});
          }
          continue;
        }
        if (LongestEdge(leaf) > tau_int)
        {
          const auto mid = [&](int i, int j) -> Point2
          { return {0.5 * (leaf[i][0] + leaf[j][0]), 0.5 * (leaf[i][1] + leaf[j][1])}; };
          const Point2 m01 = mid(0, 1), m12 = mid(1, 2), m20 = mid(2, 0);
          next.push_back({leaf[0], m01, m20});
          next.push_back({m01, leaf[1], m12});
          next.push_back({m20, m12, leaf[2]});
          next.push_back({m01, m12, m20});
          cells.split_roots += (depth == 0) ? 1 : 0;
          continue;
        }
        UncertifiedLeaf u{tri,
                          leaf,
                          PolygonArea(leaf),
                          {},
                          L.premise ? UncertifiedCause::kSitePremise
                          : net     ? UncertifiedCause::kAreaNet
                                    : UncertifiedCause::kFloor};
        for (const auto c : es.candidates)
        {
          const auto &seg = g.segments[c];
          (SegmentDistance(L.c, seg.a, seg.b) - L.r_L < g.R + g.delta)
              ? u.owners.push_back(seg.owner)
              : void();
        }
        std::sort(u.owners.begin(), u.owners.end());
        u.owners.erase(std::unique(u.owners.begin(), u.owners.end()), u.owners.end());
        cells.uncertified.push_back(std::move(u));
        cells.parts.push_back({tri, WholeLeaf(leaf, kPartUncertified)});
      }
      level = std::move(next);
    }
  }
  return cells;
}

void AppendElementSamples(const ElementCells &cells, const PieceRules &rules,
                          std::vector<OwnedSample> &samples)
{
  std::vector<Sample> s;
  for (const auto &p : cells.parts)
  {
    s.clear();
    AppendRegionSamples(p.cut.region, p.cut.sign, rules, s);
    for (const auto &q : s)
    {
      samples.push_back(
          {p.triangle, q.x, q.weight, p.cut.owner, p.cut.tie, p.cut.tie_other, -1});
    }
  }
}

std::size_t BernsteinIndex(int degree, int a1, int a2)
{
  return static_cast<std::size_t>(a1 * (degree + 1) - a1 * (a1 - 1) / 2 + a2);
}

std::array<double, 3> FaceBarycentric(const std::array<Point2, 3> &root, const Point2 &x)
{
  const Point2 e1 = Sub2(root[1], root[0]), e2 = Sub2(root[2], root[0]),
               r = Sub2(x, root[0]);
  const double det = Cross2(e1, e2), l1 = Cross2(r, e2) / det, l2 = Cross2(e1, r) / det;
  return {1.0 - l1 - l2, l1, l2};
}

namespace
{

// The blossom of the density at the arguments lambda[0], ..., lambda[D - 1] (de Casteljau,
// one argument a level): the density's value when all are equal, a Bernstein coefficient
// on a leaf when they are its vertices with multiplicities.
double Blossom(const BernsteinDensity &rho, std::span<const std::array<double, 3>> lambda)
{
  std::vector<double> b = rho.c;
  for (int d = rho.degree; d > 0; d--)
  {
    const auto &l = lambda[static_cast<std::size_t>(rho.degree - d)];
    std::vector<double> c(static_cast<std::size_t>(d * (d + 1) / 2));
    for (int a1 = 0; a1 < d; a1++)
    {
      for (int a2 = 0; a1 + a2 < d; a2++)
      {
        c[BernsteinIndex(d - 1, a1, a2)] = l[0] * b[BernsteinIndex(d, a1, a2)] +
                                           l[1] * b[BernsteinIndex(d, a1 + 1, a2)] +
                                           l[2] * b[BernsteinIndex(d, a1, a2 + 1)];
      }
    }
    b = std::move(c);
  }
  return b[0];
}

}  // namespace

double BernsteinValue(const BernsteinDensity &rho, const std::array<double, 3> &lambda)
{
  const std::vector<std::array<double, 3>> args(static_cast<std::size_t>(rho.degree),
                                                lambda);
  return Blossom(rho, args);
}

double BernsteinMaximum(const BernsteinDensity &rho,
                        const std::array<std::array<double, 3>, 3> &leaf)
{
  const int D = rho.degree;
  double m = -kInf;
  std::vector<std::array<double, 3>> args;
  for (int b1 = 0; b1 <= D; b1++)
  {
    for (int b2 = 0; b1 + b2 <= D; b2++)
    {
      args.assign(static_cast<std::size_t>(D - b1 - b2), leaf[0]);
      args.insert(args.end(), static_cast<std::size_t>(b1), leaf[1]);
      args.insert(args.end(), static_cast<std::size_t>(b2), leaf[2]);
      m = std::max(m, Blossom(rho, args));
    }
  }
  return m;
}

double IntegrationBound(const ElementCells &cells, std::span<const BernsteinDensity> rho)
{
  double b = 0.0;
  for (const auto &u : cells.uncertified)
  {
    const auto &root = cells.roots[static_cast<std::size_t>(u.triangle)];
    b += u.area *
         BernsteinMaximum(rho[static_cast<std::size_t>(u.triangle)],
                          {FaceBarycentric(root, u.v[0]), FaceBarycentric(root, u.v[1]),
                           FaceBarycentric(root, u.v[2])});
  }
  return b;
}

}  // namespace palace::identv2::owners
