// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P3b, THE ITEMS OF K1 (design note 8.1, 12.7; base 13
// identv2/items.py:142-196, curve.py:613-680; rulings P3B-R7, R32, R33): the kept
// polyline and its arclength, the runs of a chain's curve from P2's reading, the edge
// items of LIST ItemSet, its face items and the context intervals of K3 (note 8.2; base 13
// identv2/intervals.py). Compiled with floating-point contraction off (the contraction
// list of palace/CMakeLists.txt): every product and sum is rounded as written.

#include "identificationv2items.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>

namespace palace::identv2
{

namespace
{

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// The length of the segment [a, b].
double SegmentLength(const Point3 &a, const Point3 &b)
{
  const double dx = b[0] - a[0], dy = b[1] - a[1], dz = b[2] - a[2];
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

// The kept arclength at a kept segment and fraction: s[k] + f length[k] (f = 1 gives the
// segment's end node's s bit for bit, f = 0 its start's).
double KeptArclengthAt(const KeptPolyline &kept, std::size_t segment, double fraction)
{
  return kept.s[segment] + fraction * kept.length[segment];
}

// The connected components of the edges (node pairs) through shared nodes: per edge its
// component's smallest node (union-find over the nodes met, the smaller root kept, so a
// root is its component's smallest node id).
std::vector<std::int64_t> ComponentRoots(std::span<const std::array<std::int64_t, 2>> edges,
                                         std::size_t n_nodes)
{
  std::vector<std::int64_t> parent(n_nodes, -1);
  const auto find = [&](std::int64_t v)
  {
    while (parent[v] != v)
    {
      parent[v] = parent[parent[v]];
      v = parent[v];
    }
    return v;
  };
  for (const auto &e : edges)
  {
    for (const std::int64_t v : e)
    {
      if (parent[v] < 0)
      {
        parent[v] = v;
      }
    }
    const std::int64_t a = find(e[0]), b = find(e[1]);
    parent[std::max(a, b)] = std::min(a, b);
  }
  std::vector<std::int64_t> root;
  root.reserve(edges.size());
  for (const auto &e : edges)
  {
    root.push_back(find(e[0]));
  }
  return root;
}

// A new item of the kind (an edge item: no plane, no outer class) with its chain and its
// run or end (-1 for none); returns its id.
std::int32_t AddItem(ItemBuild &out, std::uint8_t kind, std::int32_t chain,
                     std::int32_t index)
{
  out.items.kind.push_back(kind);
  out.items.plane_p0.push_back({kNaN, kNaN, kNaN});
  out.items.plane_n.push_back({kNaN, kNaN, kNaN});
  out.items.outer_class.push_back(kOuterNone);
  out.items.flags.push_back(0);
  out.item_chain.push_back(chain);
  out.item_index.push_back(index);
  return static_cast<std::int32_t>(out.items.kind.size() - 1);
}

// A segment [A, B] of the item (a point when A == B) and its kept arclength ends (NaN for
// a part that is not a run's).
void AddSegment(ItemBuild &out, std::int32_t item, const Point3 &A, const Point3 &B,
                double u0 = kNaN, double u1 = kNaN)
{
  out.items.seg_a.push_back(A);
  out.items.seg_b.push_back(B);
  out.items.seg_item.push_back(item);
  out.seg_u0.push_back(u0);
  out.seg_u1.push_back(u1);
}

// The kept segments of the chain between kept arclength lo < hi (0 <= lo < hi <= the
// chain's length), clipped, each with its arclength ends (base 13's _clip_chain
// [items.py:94-110]): from the segment holding lo (the last kept node at or before it) to
// the first whose end reaches hi; a clipped end is the convex combination of the segment's
// nodes, an end AT a kept node that node bit for bit.
void ClipKept(ItemBuild &out, std::int32_t item, const KeptPolyline &kept, double lo,
              double hi)
{
  const std::size_t n = kept.x.size(), m = kept.length.size();
  const auto above = std::upper_bound(kept.s.begin(), kept.s.end(), lo);
  std::size_t k = (above == kept.s.begin()) ? 0 : (above - kept.s.begin()) - 1;
  for (; k < m; k++)
  {
    const double a = std::max(lo, kept.s[k]), b = std::min(hi, kept.s[k + 1]);
    if (b > a)
    {
      const Point3 &p = kept.x[k], &q = kept.x[(k + 1) % n];
      const double L = kept.s[k + 1] - kept.s[k], ta = (a - kept.s[k]) / L,
                   tb = (b - kept.s[k]) / L;
      const auto at = [&](double t, bool node, const Point3 &end) -> Point3
      {
        return node ? end
                    : Point3{p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]),
                             p[2] + t * (q[2] - p[2])};
      };
      AddSegment(out, item, at(ta, a == kept.s[k], p), at(tb, b == kept.s[k + 1], q), a, b);
    }
    if (kept.s[k + 1] >= hi)
    {
      break;
    }
  }
}

// One item of the kind per component of the edges (welded node pairs, in their order)
// through shared nodes, in the order of the components' smallest nodes; an item's segments
// in the edges' order.
void AddComponentItems(ItemBuild &out, std::uint8_t kind,
                       const std::vector<std::array<std::int64_t, 2>> &edges,
                       const std::vector<Point3> &node)
{
  const std::vector<std::int64_t> root = ComponentRoots(edges, node.size());
  std::vector<std::size_t> order(edges.size());
  for (std::size_t i = 0; i < order.size(); i++)
  {
    order[i] = i;
  }
  std::stable_sort(order.begin(), order.end(),
                   [&](std::size_t i, std::size_t j) { return root[i] < root[j]; });
  std::int32_t item = -1;
  for (std::size_t i = 0; i < order.size(); i++)
  {
    if (i == 0 || root[order[i]] != root[order[i - 1]])
    {
      item = AddItem(out, kind, -1, -1);
    }
    const auto &e = edges[order[i]];
    AddSegment(out, item, node[e[0]], node[e[1]]);
  }
}

// The point a + t d.
Point3 Along(const Point3 &a, double t, const Point3 &d)
{
  return {a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]};
}

// The squared distance from p to the segment [a, b].
double PointSegment2(const Point3 &p, const Point3 &a, const Point3 &b)
{
  const Point3 d = Minus(b, a), w = Minus(p, a);
  const double dd = Dot(d, d);
  const double t = (dd > 0.0) ? std::clamp(Dot(w, d) / dd, 0.0, 1.0) : 0.0;
  const Point3 r = Minus(w, Along({0.0, 0.0, 0.0}, t, d));
  return Dot(r, r);
}

// Whether the point x of the plane of t (normal n = (t1 - t0) x (t2 - t0)) lies in t, its
// boundary included (the three edge sign tests).
bool InTriangle(const Point3 &x, const std::array<Point3, 3> &t, const Point3 &n)
{
  for (int i = 0; i < 3; i++)
  {
    if (Dot(Cross(Minus(t[(i + 1) % 3], t[i]), Minus(x, t[i])), n) < 0.0)
    {
      return false;
    }
  }
  return true;
}

// The squared distance between the segments [p, q] and [a, b] (their closest points by the
// clamped closed form of Ericson, Real-Time Collision Detection, 5.1.9).
double SegmentSegment2(const Point3 &p, const Point3 &q, const Point3 &a, const Point3 &b)
{
  const Point3 d1 = Minus(q, p), d2 = Minus(b, a), r = Minus(p, a);
  const double A = Dot(d1, d1), E = Dot(d2, d2), F = Dot(d2, r);
  double s = 0.0, t = 0.0;
  if (A <= 0.0 && E <= 0.0)
  {
    return Dot(r, r);
  }
  if (A <= 0.0)
  {
    t = std::clamp(F / E, 0.0, 1.0);
  }
  else if (E <= 0.0)
  {
    s = std::clamp(-Dot(d1, r) / A, 0.0, 1.0);
  }
  else
  {
    const double B = Dot(d1, d2), C = Dot(d1, r), den = A * E - B * B;
    s = (den > 0.0) ? std::clamp((B * F - C * E) / den, 0.0, 1.0) : 0.0;
    t = (B * s + F) / E;
    if (t < 0.0)
    {
      t = 0.0;
      s = std::clamp(-C / A, 0.0, 1.0);
    }
    else if (t > 1.0)
    {
      t = 1.0;
      s = std::clamp((B - C) / A, 0.0, 1.0);
    }
  }
  const Point3 w = Minus(Along(p, s, d1), Along(a, t, d2));
  return Dot(w, w);
}

// The squared distance from p to the triangle t: to its plane where the foot lies in t,
// else to its nearest edge (a degenerate triangle: its edges).
double PointTriangle2(const Point3 &p, const std::array<Point3, 3> &t)
{
  const Point3 n = Cross(Minus(t[1], t[0]), Minus(t[2], t[0]));
  const double nn = Dot(n, n);
  if (nn > 0.0)
  {
    const double h = Dot(Minus(p, t[0]), n);
    if (InTriangle(Along(p, -h / nn, n), t, n))
    {
      return h * h / nn;
    }
  }
  return std::min({PointSegment2(p, t[0], t[1]), PointSegment2(p, t[1], t[2]),
                   PointSegment2(p, t[2], t[0])});
}

// The squared distance between the segment [p, q] and the triangle t: 0 where the segment
// crosses t (its ends on opposite sides of the plane or one on it, the crossing in t), else
// the least of its ends' distances to t and its distances to t's three edges.
double SegmentTriangle2(const Point3 &p, const Point3 &q, const std::array<Point3, 3> &t)
{
  const Point3 n = Cross(Minus(t[1], t[0]), Minus(t[2], t[0]));
  const double hp = Dot(Minus(p, t[0]), n), hq = Dot(Minus(q, t[0]), n);
  if (Dot(n, n) > 0.0 && hp != hq && ((hp <= 0.0 && hq >= 0.0) || (hp >= 0.0 && hq <= 0.0)))
  {
    if (InTriangle(Along(p, hp / (hp - hq), Minus(q, p)), t, n))
    {
      return 0.0;
    }
  }
  return std::min({PointTriangle2(p, t), PointTriangle2(q, t),
                   SegmentSegment2(p, q, t[0], t[1]), SegmentSegment2(p, q, t[1], t[2]),
                   SegmentSegment2(p, q, t[2], t[0])});
}

}  // namespace

double SegmentSegmentDistance2(const Point3 &p, const Point3 &q, const Point3 &a,
                               const Point3 &b)
{
  return SegmentSegment2(p, q, a, b);
}

double SegmentTriangleDistance2(const Point3 &p, const Point3 &q,
                                const std::array<Point3, 3> &t)
{
  return SegmentTriangle2(p, q, t);
}

std::vector<GammaPiece> GammaPieces(const EdgeClassification &classification,
                                    const ChainSet &chains)
{
  std::vector<GammaPiece> out;
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    const EdgeChain &chain = chains.chains[c];
    const KeptPolyline kept = KeptPolylineOf(classification, chain);
    for (std::size_t k = 0; k < kept.length.size(); k++)
    {
      const Point3 &p = kept.x[k], &q = kept.x[(k + 1) % kept.x.size()];
      const double L = kept.length[k];
      const Point3 u = (L > 0.0)
                           ? Point3{(q[0] - p[0]) / L, (q[1] - p[1]) / L, (q[2] - p[2]) / L}
                           : Point3{0.0, 0.0, 0.0};
      const Point3 &m = classification.n_metal[chain.piece[chain.kept[k]]];
      Point3 nm = Minus(m, Along({0.0, 0.0, 0.0}, Dot(m, u), u));
      const double nn = std::sqrt(Dot(nm, nm));
      nm = (nn > 0.0) ? Point3{nm[0] / nn, nm[1] / nn, nm[2] / nn} : Point3{0.0, 0.0, 0.0};
      out.push_back({static_cast<std::int32_t>(c), static_cast<std::int32_t>(k), kept.s[k],
                     L, p, q, u, Cross(u, nm)});
    }
  }
  return out;
}

std::array<Point3, 2> NearBox(const std::array<Point3, 3> &t, double r)
{
  Point3 lo = t[0], hi = t[0];
  for (int a = 0; a < 3; a++)
  {
    lo[a] = std::min({t[0][a], t[1][a], t[2][a]}) - r;
    hi[a] = std::max({t[0][a], t[1][a], t[2][a]}) + r;
  }
  return {lo, hi};
}

bool NonCoplanarSheet(const std::array<Point3, 3> &t, const GammaPiece &g, double tau)
{
  return std::max({std::abs(Dot(Minus(t[0], g.p), g.nz)),
                   std::abs(Dot(Minus(t[1], g.p), g.nz)),
                   std::abs(Dot(Minus(t[2], g.p), g.nz))}) > tau;
}

bool ParallelSheet(const std::array<Point3, 3> &t, const GammaPiece &g, double tau)
{
  std::array<double, 3> h;
  for (int v = 0; v < 3; v++)
  {
    h[v] = Dot(Minus(t[v], g.p), g.nz);
  }
  return std::max({h[0], h[1], h[2]}) - std::min({h[0], h[1], h[2]}) <= tau &&
         std::min({std::abs(h[0]), std::abs(h[1]), std::abs(h[2])}) > tau;
}

namespace
{

std::size_t BuildPieceCell(PieceTree &tree, const std::vector<GammaPiece> &pieces,
                           std::size_t begin, std::size_t end)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  Point3 lo{inf, inf, inf}, hi{-inf, -inf, -inf}, mlo = lo, mhi = hi;
  const auto mid = [&](std::size_t i, int a)
  { return 0.5 * (pieces[i].p[a] + pieces[i].q[a]); };
  for (std::size_t k = begin; k < end; k++)
  {
    const GammaPiece &g = pieces[tree.id[k]];
    for (int a = 0; a < 3; a++)
    {
      lo[a] = std::min({lo[a], g.p[a], g.q[a]});
      hi[a] = std::max({hi[a], g.p[a], g.q[a]});
      mlo[a] = std::min(mlo[a], mid(tree.id[k], a));
      mhi[a] = std::max(mhi[a], mid(tree.id[k], a));
    }
  }
  const std::size_t c = tree.cell.size();
  tree.cell.push_back({lo, hi, begin, end});
  if (end - begin > 8)
  {
    int axis = 0;
    for (int a = 1; a < 3; a++)
    {
      axis = (mhi[a] - mlo[a] > mhi[axis] - mlo[axis]) ? a : axis;
    }
    const std::size_t half = begin + (end - begin) / 2;
    std::nth_element(tree.id.begin() + begin, tree.id.begin() + half, tree.id.begin() + end,
                     [&](std::size_t i, std::size_t j)
                     {
                       const double mi = mid(i, axis), mj = mid(j, axis);
                       return (mi < mj) || (mi == mj && i < j);
                     });
    const std::size_t left = BuildPieceCell(tree, pieces, begin, half);
    const std::size_t right = BuildPieceCell(tree, pieces, half, end);
    tree.cell[c].left = left;
    tree.cell[c].right = right;
  }
  return c;
}

// Whether the triangle t lies within r (exact) of a piece g for which near(g) holds, the
// candidates the tree's leaves whose box meets t's box widened by r.
template <typename F>
bool AnyPieceNear(const std::array<Point3, 3> &t, const std::vector<GammaPiece> &pieces,
                  const PieceTree &tree, double r, F &&near)
{
  const auto [lo, hi] = NearBox(t, r);
  std::vector<std::size_t> stack;
  if (!tree.cell.empty())
  {
    stack.push_back(0);
  }
  while (!stack.empty())
  {
    const PieceTree::Cell &c = tree.cell[stack.back()];
    stack.pop_back();
    if (c.lo[0] > hi[0] || c.hi[0] < lo[0] || c.lo[1] > hi[1] || c.hi[1] < lo[1] ||
        c.lo[2] > hi[2] || c.hi[2] < lo[2])
    {
      continue;
    }
    if (c.left != 0)
    {
      stack.push_back(c.left);
      stack.push_back(c.right);
      continue;
    }
    for (std::size_t k = c.begin; k < c.end; k++)
    {
      const GammaPiece &g = pieces[tree.id[k]];
      if (near(g) && SegmentTriangle2(g.p, g.q, t) <= r * r)
      {
        return true;
      }
    }
  }
  return false;
}

// Whether the triangle t lies within r_o of a piece whose sheet it is not coplanar with
// within tau (some vertex farther than tau from the piece's sheet plane): the exact
// relation of W-c2-6.
bool NearNonCoplanar(const std::array<Point3, 3> &t, const std::vector<GammaPiece> &pieces,
                     const PieceTree &tree, double tau, double r_o)
{
  return AnyPieceNear(t, pieces, tree, r_o,
                      [&](const GammaPiece &g) { return NonCoplanarSheet(t, g, tau); });
}

// The planar patches of the member triangles (key >= 0; base 13's _planar_patches
// [items.py:112-141]): two members incident on one sub-edge (the CSR off / inc over the
// sub-edges sub) are joined when their keys are equal and each one's far node (its vertex
// farthest from the sub-edge's line) lies within tau of the other's plane; per triangle its
// patch's smallest member index (union-find, the smaller root kept), -1 for a non-member.
std::vector<std::int64_t> PlanarPatches(const std::vector<Point3> &node,
                                        const std::vector<std::array<std::int64_t, 3>> &tri,
                                        const std::vector<std::array<std::int64_t, 2>> &sub,
                                        const std::vector<std::int64_t> &off,
                                        const std::vector<std::int64_t> &inc,
                                        const std::vector<int> &key, double tau)
{
  std::vector<std::int64_t> root(tri.size(), -1);
  std::vector<Point3> normal(tri.size(), Point3{0.0, 0.0, 0.0});
  for (std::size_t t = 0; t < tri.size(); t++)
  {
    if (key[t] >= 0)
    {
      root[t] = static_cast<std::int64_t>(t);
      const Point3 n = Cross(Minus(node[tri[t][1]], node[tri[t][0]]),
                             Minus(node[tri[t][2]], node[tri[t][0]]));
      const double nn = std::max(std::sqrt(Dot(n, n)), 1e-300);
      normal[t] = {n[0] / nn, n[1] / nn, n[2] / nn};
    }
  }
  const auto find = [&](std::int64_t v)
  {
    while (root[v] != v)
    {
      root[v] = root[root[v]];
      v = root[v];
    }
    return v;
  };
  const auto far = [&](std::int64_t t,
                       const std::array<std::int64_t, 2> &e) -> const Point3 &
  {
    const Point3 d = Minus(node[e[1]], node[e[0]]);
    std::size_t best = 0;
    double best2 = -1.0;
    for (std::size_t i = 0; i < 3; i++)
    {
      const Point3 c = Cross(Minus(node[tri[t][i]], node[e[0]]), d);
      if (Dot(c, c) > best2)
      {
        best2 = Dot(c, c);
        best = i;
      }
    }
    return node[tri[t][best]];
  };
  for (std::size_t e = 0; e < sub.size(); e++)
  {
    for (std::int64_t i = off[e]; i < off[e + 1]; i++)
    {
      for (std::int64_t j = i + 1; j < off[e + 1]; j++)
      {
        const std::int64_t ta = inc[i], tb = inc[j];
        if (ta == tb || key[ta] < 0 || key[ta] != key[tb])
        {
          continue;
        }
        const double d1 =
            std::abs(Dot(Minus(far(tb, sub[e]), node[tri[ta][0]]), normal[ta]));
        const double d2 =
            std::abs(Dot(Minus(far(ta, sub[e]), node[tri[tb][0]]), normal[tb]));
        if (std::max(d1, d2) <= tau)
        {
          const std::int64_t a = find(ta), b = find(tb);
          root[std::max(a, b)] = std::min(a, b);
        }
      }
    }
  }
  for (std::size_t t = 0; t < tri.size(); t++)
  {
    root[t] = (root[t] < 0) ? -1 : find(static_cast<std::int64_t>(t));
  }
  return root;
}

// The cross product (t1 - t0) x (t2 - t0) of a triangle given by welded ids.
Point3 TriangleCross(const std::vector<Point3> &node, const std::array<std::int64_t, 3> &t)
{
  return Cross(Minus(node[t[1]], node[t[0]]), Minus(node[t[2]], node[t[0]]));
}

// A patch's plane (14.2 P7; P3B-R32 (1), erratum E9): its area centroid p0 and its
// area-weighted unit normal n, each triangle's normal turned to agree with the patch's
// largest triangle's (a tie by the smaller welded triple); its sign on a box plane (K26)
// the box's outward axis, else the canonical one (the largest-magnitude component positive,
// a tie by the lower axis). Returns whether the patch lies on a box plane.
bool PatchPlane(const std::vector<Point3> &node,
                const std::vector<std::array<std::int64_t, 3>> &tri,
                const std::vector<std::size_t> &members, const std::array<double, 6> &box,
                Point3 &p0, Point3 &n)
{
  std::size_t ref = members.front();
  for (const std::size_t t : members)
  {
    const double a = Dot(TriangleCross(node, tri[t]), TriangleCross(node, tri[t])),
                 b = Dot(TriangleCross(node, tri[ref]), TriangleCross(node, tri[ref]));
    ref = (a > b || (a == b && tri[t] < tri[ref])) ? t : ref;
  }
  const Point3 cref = TriangleCross(node, tri[ref]);
  Point3 sum{0.0, 0.0, 0.0}, cen{0.0, 0.0, 0.0};
  double area = 0.0;
  for (const std::size_t t : members)
  {
    const Point3 c = TriangleCross(node, tri[t]);
    const double a = 0.5 * std::sqrt(Dot(c, c)), sign = (Dot(c, cref) < 0.0) ? -0.5 : 0.5;
    sum = Along(sum, sign, c);
    for (int k = 0; k < 3; k++)
    {
      cen[k] += a * ((node[tri[t][0]][k] + node[tri[t][1]][k] + node[tri[t][2]][k]) / 3.0);
    }
    area += a;
  }
  const double nn = std::sqrt(Dot(sum, sum));
  n = (nn > 0.0) ? Point3{sum[0] / nn, sum[1] / nn, sum[2] / nn} : Point3{0.0, 0.0, 0.0};
  p0 = (area > 0.0) ? Point3{cen[0] / area, cen[1] / area, cen[2] / area}
                    : node[tri[members.front()][0]];
  for (int a = 0; a < 3; a++)
  {
    const double tol = 1e-9 * std::max(1.0, box[2 * a + 1] - box[2 * a]);
    for (int side = 0; side < 2; side++)
    {
      bool on = true;
      for (const std::size_t t : members)
      {
        for (const std::int64_t v : tri[t])
        {
          on = on && std::abs(node[v][a] - box[2 * a + side]) <= tol;
        }
      }
      if (on)
      {
        const double outward = side ? 1.0 : -1.0;
        n = (n[a] * outward < 0.0) ? Point3{-n[0], -n[1], -n[2]} : n;
        return true;
      }
    }
  }
  int axis = 0;
  for (int a = 1; a < 3; a++)
  {
    axis = (std::abs(n[a]) > std::abs(n[axis])) ? a : axis;
  }
  n = (n[axis] < 0.0) ? Point3{-n[0], -n[1], -n[2]} : n;
  return false;
}

// One item of the kind per patch (root >= 0) holding a triangle marked near (every patch
// when near is empty), in the order of the patches' smallest sorted welded triples; its
// triangles in their index order and its plane; a TRUNC item's class from cls, SIDE_UNREAD
// off the box.
void AddPatchItems(ItemBuild &out, std::uint8_t kind, const std::vector<Point3> &node,
                   const std::vector<std::array<std::int64_t, 3>> &tri,
                   const std::vector<std::int64_t> &root,
                   const std::vector<std::uint8_t> &near, const std::array<double, 6> &box,
                   const std::vector<std::uint8_t> *cls)
{
  std::map<std::int64_t, std::vector<std::size_t>> patch;
  for (std::size_t t = 0; t < tri.size(); t++)
  {
    if (root[t] >= 0)
    {
      patch[root[t]].push_back(t);
    }
  }
  std::vector<std::pair<std::array<std::int64_t, 3>, std::int64_t>> order;
  for (const auto &[r, members] : patch)
  {
    bool keep = near.empty();
    std::array<std::int64_t, 3> smallest = tri[members.front()];
    for (const std::size_t t : members)
    {
      keep = keep || near[t];
      smallest = std::min(smallest, tri[t]);
    }
    if (keep)
    {
      order.emplace_back(smallest, r);
    }
  }
  std::sort(order.begin(), order.end());
  for (const auto &[smallest, r] : order)
  {
    const std::vector<std::size_t> &members = patch.at(r);
    const std::int32_t item = AddItem(out, kind, -1, -1);
    const bool on_box = PatchPlane(node, tri, members, box, out.items.plane_p0[item],
                                   out.items.plane_n[item]);
    if (kind == kItemTrunc)
    {
      out.items.outer_class[item] = (*cls)[members.front()];
      out.items.flags[item] = on_box ? 0 : kItemSideUnread;
      out.side_unread += !on_box;
    }
    for (const std::size_t t : members)
    {
      const auto &v = tri[t];
      out.items.tri.push_back({node[v[0]][0], node[v[0]][1], node[v[0]][2], node[v[1]][0],
                               node[v[1]][1], node[v[1]][2], node[v[2]][0], node[v[2]][1],
                               node[v[2]][2]});
      out.items.tri_item.push_back(item);
    }
  }
}

// The members (0; -1 not) of MFACE, the chain metal (W-c2-7), over the classification's
// triangles, and of DFACE, P1's dielectric-flood surface less P1's metal (the interface
// triangles and the untagged faces), over its surface triangles.
std::array<std::vector<int>, 2> FaceMembers(const EdgeClassification &c,
                                            const DeviceMetal &metal)
{
  std::array<std::vector<int>, 2> out;
  std::vector<std::array<std::int64_t, 3>> p1_metal;
  for (std::size_t t = 0; t < c.triangle.size(); t++)
  {
    out[0].push_back((metal.metal_kind[t] && !metal.exterior[t]) ? 0 : -1);
    if (c.triangle_kind[t] & kKindMetal)
    {
      p1_metal.push_back(c.triangle[t]);
    }
  }
  std::sort(p1_metal.begin(), p1_metal.end());
  for (const auto &s : c.surface_triangle)
  {
    out[1].push_back(std::binary_search(p1_metal.begin(), p1_metal.end(), s) ? -1 : 0);
  }
  return out;
}
}  // namespace

std::vector<std::size_t> LeavesMeeting(const PieceTree &tree, const Point3 &lo,
                                       const Point3 &hi)
{
  std::vector<std::size_t> out, stack;
  if (!tree.cell.empty())
  {
    stack.push_back(0);
  }
  while (!stack.empty())
  {
    const PieceTree::Cell &c = tree.cell[stack.back()];
    const std::size_t at = stack.back();
    stack.pop_back();
    if (c.lo[0] > hi[0] || c.hi[0] < lo[0] || c.lo[1] > hi[1] || c.hi[1] < lo[1] ||
        c.lo[2] > hi[2] || c.hi[2] < lo[2])
    {
      continue;
    }
    if (c.left != 0)
    {
      stack.push_back(c.right);
      stack.push_back(c.left);
      continue;
    }
    out.push_back(at);
  }
  return out;
}

bool NearAmongLeaves(const std::array<Point3, 3> &t, NearKind kind, double tau, double r,
                     std::span<const NearLeaf> leaves, std::span<const GammaPiece> pieces)
{
  const auto [lo, hi] = NearBox(t, r);
  for (const NearLeaf &c : leaves)
  {
    if (c.lo[0] > hi[0] || c.hi[0] < lo[0] || c.lo[1] > hi[1] || c.hi[1] < lo[1] ||
        c.lo[2] > hi[2] || c.hi[2] < lo[2])
    {
      continue;
    }
    for (std::size_t k = c.begin; k < c.end; k++)
    {
      const GammaPiece &g = pieces[k];
      const bool holds = (kind == NearKind::kParallel) ? ParallelSheet(t, g, tau)
                                                       : NonCoplanarSheet(t, g, tau);
      if (holds && SegmentTriangle2(g.p, g.q, t) <= r * r)
      {
        return true;
      }
    }
  }
  return false;
}

bool NearInTree(const std::array<Point3, 3> &t, NearKind kind, double tau, double r,
                const PieceTree &tree, const std::vector<GammaPiece> &pieces)
{
  return (kind == NearKind::kParallel)
             ? AnyPieceNear(t, pieces, tree, r,
                            [&](const GammaPiece &g) { return ParallelSheet(t, g, tau); })
             : AnyPieceNear(t, pieces, tree, r, [&](const GammaPiece &g)
                            { return NonCoplanarSheet(t, g, tau); });
}

KeptPolyline KeptPolylineOf(const EdgeClassification &classification,
                            const EdgeChain &chain)
{
  KeptPolyline out;
  out.loop = chain.loop;
  for (const std::size_t k : chain.kept)
  {
    out.x.push_back(classification.node[chain.node[k]]);
  }
  const std::size_t n = out.x.size();
  if (n == 0)
  {
    return out;
  }
  const std::size_t m = chain.loop ? n : n - 1;
  out.s.assign(1, 0.0);
  for (std::size_t k = 0; k < m; k++)
  {
    out.length.push_back(SegmentLength(out.x[k], out.x[(k + 1) % n]));
    out.s.push_back(out.s[k] + out.length[k]);
  }
  return out;
}

std::vector<ChainRun> ChainRuns(const StatementChainResult &result,
                                const KeptPolyline &kept, double tol)
{
  // Base 13's CurveShape [curve.py:626-660] on the reading arclength: the members by their
  // extent's start (a stable sort), a loop window as one WINDOW over the whole loop, on a
  // loop the member passing s = L first (shifted by -L); LINE runs between them.
  const ChainReading &rd = result.reading;
  const double L = rd.atoms.T;
  std::vector<ChainRun> cl;
  for (std::size_t j = 0; j < rd.clusters.size(); j++)
  {
    cl.push_back(
        {kItemBent, static_cast<std::int32_t>(j), rd.clusters[j].a, rd.clusters[j].b});
  }
  std::stable_sort(cl.begin(), cl.end(),
                   [](const ChainRun &x, const ChainRun &y) { return x.a < y.a; });
  if (!rd.loop_window.empty())
  {
    cl.assign(1, {kItemBent, -2, 0.0, L});
  }
  double start = 0.0, end = L;
  if (kept.loop && !cl.empty())
  {
    if (cl.back().b > L)
    {
      const ChainRun c = cl.back();
      cl.pop_back();
      cl.insert(cl.begin(), {kItemBent, c.cluster, c.a - L, c.b - L});
    }
    start = cl.front().a;
    end = start + L;
  }
  std::vector<ChainRun> runs;
  double cur = start;
  for (const ChainRun &c : cl)
  {
    if (c.a > cur + tol)
    {
      runs.push_back({kItemLine, -1, cur, c.a});
    }
    runs.push_back({kItemBent, c.cluster, (c.a <= cur + tol) ? cur : c.a, c.b});
    cur = c.b;
  }
  if (cur < end - tol)
  {
    runs.push_back({kItemLine, -1, cur, end});
  }
  else if (!runs.empty() && cur != end)
  {
    runs.back().b = end;  // an extent within tol of the end reaches it
  }
  if (kept.loop)
  {
    // Path order with base 13's convention: a run across the loop's start has a < 0.
    for (ChainRun &r : runs)
    {
      if (r.b > L)
      {
        r.a -= L;
        r.b -= L;
      }
    }
    std::stable_sort(runs.begin(), runs.end(),
                     [](const ChainRun &x, const ChainRun &y) { return x.a < y.a; });
  }
  // The ends to kept arclength, once (W-c2-8): a loop's end L is the chain's whole length;
  // a start below 0 the kept arclength of a + L less it.
  const double Lk = kept.s.empty() ? 0.0 : kept.s.back();
  const auto to_kept = [&](double x)
  {
    if (kept.loop && x >= L)
    {
      return Lk;
    }
    const auto at = KeptPositionAt(result.kept_s, kept.loop, L, x);
    const double k = KeptArclengthAt(kept, at.segment, at.fraction);
    return (kept.loop && x < 0.0) ? k - Lk : k;
  };
  for (ChainRun &r : runs)
  {
    if (kept.length.empty())
    {
      r.a = r.b = 0.0;
      continue;
    }
    r.a = to_kept(r.a);
    r.b = to_kept(r.b);
  }
  return runs;
}

ItemBuild BuildEdgeItems(const EdgeClassification &classification, const ChainSet &chains,
                         std::span<const std::vector<ChainRun>> runs,
                         const DeviceMetal &metal)
{
  ItemBuild out;
  std::vector<KeptPolyline> kept;
  for (const EdgeChain &chain : chains.chains)
  {
    kept.push_back(KeptPolylineOf(classification, chain));
  }
  // LINE, then BENT: chains in ChainSet's order, runs in path order; a run across a loop's
  // start in two parts, [a + L, L] then [0, b] (base 13's spans).
  for (const std::uint8_t kind : {kItemLine, kItemBent})
  {
    for (std::size_t c = 0; c < kept.size() && c < runs.size(); c++)
    {
      for (std::size_t r = 0; r < runs[c].size(); r++)
      {
        const ChainRun &run = runs[c][r];
        if (run.kind != kind || kept[c].length.empty())
        {
          continue;
        }
        const std::int32_t item =
            AddItem(out, kind, static_cast<std::int32_t>(c), static_cast<std::int32_t>(r));
        const double L = kept[c].s.back();
        if (run.a < 0.0)
        {
          ClipKept(out, item, kept[c], run.a + L, L);
          ClipKept(out, item, kept[c], 0.0, run.b);
        }
        else
        {
          ClipKept(out, item, kept[c], run.a, run.b);
        }
      }
    }
  }
  // END: per open chain end, by (its welded node, chain, end).
  std::vector<std::tuple<std::int64_t, std::int32_t, std::int32_t>> ends;
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    const EdgeChain &chain = chains.chains[c];
    if (!chain.loop && !chain.kept.empty())
    {
      ends.emplace_back(chain.node[chain.kept.front()], static_cast<std::int32_t>(c), 0);
      ends.emplace_back(chain.node[chain.kept.back()], static_cast<std::int32_t>(c), 1);
    }
  }
  std::sort(ends.begin(), ends.end());
  for (const auto &[node, c, end] : ends)
  {
    const std::int32_t item = AddItem(out, kItemEnd, c, end);
    AddSegment(out, item, classification.node[node], classification.node[node]);
  }
  // C, F, W: the sub-edges of the class less those an exterior face bounds (W-c2-4).
  const auto exterior_bounded = [&](std::size_t e)
  {
    for (std::int64_t i = classification.edge_tri_offsets[e];
         i < classification.edge_tri_offsets[e + 1]; i++)
    {
      if (metal.exterior[classification.edge_tri[i]])
      {
        return true;
      }
    }
    return false;
  };
  constexpr std::array<std::pair<std::int8_t, std::uint8_t>, 3> kComponentClasses = {
      {{kClassC, kItemC}, {kClassF, kItemF}, {kClassW, kItemW}}};
  for (const auto &[cls, kind] : kComponentClasses)
  {
    std::vector<std::array<std::int64_t, 2>> edges;
    for (std::size_t e = 0; e < classification.edge.size(); e++)
    {
      if (classification.edge_class[e] != cls)
      {
        continue;
      }
      if (exterior_bounded(e))
      {
        out.exterior_subedges++;
        continue;
      }
      edges.push_back(classification.edge[e]);
    }
    AddComponentItems(out, kind, edges, classification.node);
  }
  // DIEL: P1's DIEL edges (the interface surface's own subdivision; after P2's fold
  // decision no DIEL-UNDECIDED edge is left: one left makes no item and is counted).
  std::vector<std::array<std::int64_t, 2>> diel;
  for (std::size_t e = 0; e < classification.diel_edge.size(); e++)
  {
    if (classification.diel_class[e] == kClassDiel)
    {
      diel.push_back(classification.diel_edge[e]);
    }
    else if (classification.diel_class[e] == kClassDielUndecided)
    {
      out.undecided_subedges++;
    }
  }
  AddComponentItems(out, kItemDiel, diel, classification.node);
  for (const std::int8_t cls : classification.edge_class)
  {
    out.undecided_subedges += (cls == kClassUndecided);
  }
  return out;
}

void AddFaceItems(ItemBuild &build, const EdgeClassification &classification,
                  const ChainSet &chains, const DeviceMetal &metal,
                  const KeptDevice &device, const std::array<double, 6> &box, double tau,
                  double r_o, const NearTester *tester)
{
  const EdgeClassification &c = classification;
  const std::size_t n = c.triangle.size();
  // TRUNC: the outer faces' patches, one class each; every patch is an item.
  std::vector<int> key(n, -1);
  for (std::size_t t = 0; t < n; t++)
  {
    key[t] = (device.outer_class[t] != kOuterNone) ? device.outer_class[t] : -1;
  }
  AddPatchItems(
      build, kItemTrunc, c.node, c.triangle,
      PlanarPatches(c.node, c.triangle, c.edge, c.edge_tri_offsets, c.edge_tri, key, tau),
      {}, box, &device.outer_class);
  // The kept segments of the chains and their tree; a member triangle is NEAR when the
  // exact relation of W-c2-6 holds for one of them.
  const std::vector<GammaPiece> pieces = GammaPieces(c, chains);
  PieceTree tree;
  for (std::size_t i = 0; i < pieces.size(); i++)
  {
    tree.id.push_back(i);
  }
  if (!pieces.empty())
  {
    BuildPieceCell(tree, pieces, 0, pieces.size());
  }
  const auto near_of = [&](const std::vector<std::array<std::int64_t, 3>> &tri,
                           const std::vector<int> &member)
  {
    if (tester != nullptr && *tester)
    {
      std::optional<std::vector<std::uint8_t>> given = (*tester)(
          {&c.node, &tri, &member, &pieces, &tree, NearKind::kNonCoplanar, tau, r_o});
      if (given)
      {
        if (given->size() != tri.size())
        {
          throw std::logic_error("identification v2: the near triangles' flags are not one "
                                 "a triangle");
        }
        return std::move(*given);
      }
    }
    std::vector<std::uint8_t> near(tri.size(), 0);
    for (std::size_t t = 0; t < tri.size(); t++)
    {
      near[t] = (member[t] >= 0) &&
                NearNonCoplanar({c.node[tri[t][0]], c.node[tri[t][1]], c.node[tri[t][2]]},
                                pieces, tree, tau, r_o);
    }
    return near;
  };
  // MFACE: the chain metal's patches (W-c2-7), those holding a near triangle.
  const std::array<std::vector<int>, 2> members = FaceMembers(c, metal);
  AddPatchItems(build, kItemMFace, c.node, c.triangle,
                PlanarPatches(c.node, c.triangle, c.edge, c.edge_tri_offsets, c.edge_tri,
                              members[0], tau),
                near_of(c.triangle, members[0]), box, nullptr);
  // DFACE: P1's dielectric-flood surface less P1's metal (the interface triangles and the
  // untagged faces), on the surface's own subdivision; those holding a near triangle.
  AddPatchItems(build, kItemDFace, c.node, c.surface_triangle,
                PlanarPatches(c.node, c.surface_triangle, c.surface_edge,
                              c.surface_edge_tri_offsets, c.surface_edge_tri, members[1],
                              tau),
                near_of(c.surface_triangle, members[1]), box, nullptr);
}

namespace
{

// The interval along p + s u of the cylinder of radius r about A + x v (|v| = 1) within its
// slab 0 <= x <= M (base 13 [intervals.py:25-55]): the quadratic of the distance to the
// axis, the slab's two linear bounds; {lo, hi} of the unbounded line, empty when hi <= lo.
std::array<double, 2> CylinderInterval(const Point3 &p, const Point3 &u, const Point3 &A,
                                       const Point3 &v, double M, double r)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  const Point3 w = Minus(p, A);
  const double a = Dot(w, v), b = Dot(u, v);
  const Point3 wp = Along(w, -a, v), up = Along(u, -b, v);
  const double qa = Dot(up, up), qb = 2.0 * Dot(wp, up), qc = Dot(wp, wp) - r * r;
  double lo = (qa <= 1e-30 && qc < 0.0) ? -inf : inf, hi = -lo;
  if (const double disc = qb * qb - 4.0 * qa * qc; qa > 1e-30 && disc > 0.0)
  {
    lo = (-qb - std::sqrt(disc)) / (2.0 * qa);
    hi = (-qb + std::sqrt(disc)) / (2.0 * qa);
  }
  if (std::abs(b) > 0.0)
  {
    const double s1 = (0.0 - a) / b, s2 = (M - a) / b;
    return {std::max(lo, std::min(s1, s2)), std::min(hi, std::max(s1, s2))};
  }
  return (a >= 0.0 && a <= M) ? std::array<double, 2>{lo, hi}
                              : std::array<double, 2>{inf, -inf};
}

// The interval along p + s u of the prism of half-height r over the triangle t: the foot in
// t (on the inner side of each edge e_i, by N x e_i with N = (t1 - t0) x (t2 - t0)) and the
// height |h| < r over t's plane; {lo, hi} of the unbounded line, empty when hi <= lo or t
// is degenerate to round-off (N = 0, or t1 or t2 farther than tau_id from the plane N
// gives: a normal its vertices do not define; W-c3-2).
std::array<double, 2> PrismInterval(const Point3 &p, const Point3 &u,
                                    const std::array<Point3, 3> &t, double r, double tau_id)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  const Point3 N = Cross(Minus(t[1], t[0]), Minus(t[2], t[0]));
  const double nn = std::sqrt(Dot(N, N));
  double lo = -inf, hi = inf;
  // g0 + s g1 above low (strictly when strict): one linear bound on s.
  const auto bound = [&](double g0, double g1, double low, bool strict)
  {
    if (g1 > 0.0)
    {
      lo = std::max(lo, (low - g0) / g1);
    }
    else if (g1 < 0.0)
    {
      hi = std::min(hi, (low - g0) / g1);
    }
    else if (g0 < low || (strict && g0 == low))
    {
      lo = inf;
    }
  };
  if (!(nn > 0.0))
  {
    return {inf, -inf};
  }
  const Point3 n{N[0] / nn, N[1] / nn, N[2] / nn};
  if (std::abs(Dot(Minus(t[1], t[0]), n)) > tau_id ||
      std::abs(Dot(Minus(t[2], t[0]), n)) > tau_id)
  {
    return {inf, -inf};
  }
  const double h0 = Dot(Minus(p, t[0]), n), h1 = Dot(u, n);
  bound(h0, h1, -r, true);
  bound(-h0, -h1, -r, true);
  for (int i = 0; i < 3; i++)
  {
    const Point3 m = Cross(N, Minus(t[(i + 1) % 3], t[i]));
    bound(Dot(Minus(p, t[i]), m), Dot(u, m), 0.0, false);
  }
  return {lo, hi};
}

}  // namespace

std::array<double, 2> CapsuleInterval(const Point3 &p, const Point3 &u, double L,
                                      const Point3 &A, const Point3 &B, double r)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  double lo = inf, hi = -inf;
  for (const Point3 &Q : {A, B})
  {
    const Point3 w = Minus(p, Q);
    const double b = Dot(w, u), disc = b * b - (Dot(w, w) - r * r);
    if (disc > 0.0)
    {
      lo = std::min(lo, -b - std::sqrt(disc));
      hi = std::max(hi, -b + std::sqrt(disc));
    }
  }
  const Point3 d = Minus(B, A);
  if (const double M = std::sqrt(Dot(d, d)); M > 0.0)
  {
    const auto c = CylinderInterval(p, u, A, {d[0] / M, d[1] / M, d[2] / M}, M, r);
    lo = (c[1] > c[0]) ? std::min(lo, c[0]) : lo;
    hi = (c[1] > c[0]) ? std::max(hi, c[1]) : hi;
  }
  return {std::max(lo, 0.0), std::min(hi, L)};
}

std::array<double, 2> TriangleInterval(const Point3 &p, const Point3 &u, double L,
                                       const std::array<Point3, 3> &t, double r,
                                       double tau_id)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  double lo = inf, hi = -inf;
  const auto take = [&](const std::array<double, 2> &c)
  {
    lo = (c[1] > c[0]) ? std::min(lo, c[0]) : lo;
    hi = (c[1] > c[0]) ? std::max(hi, c[1]) : hi;
  };
  const std::array<double, 2> prism = PrismInterval(p, u, t, r, tau_id);
  take({std::max(prism[0], 0.0), std::min(prism[1], L)});
  for (int i = 0; i < 3; i++)
  {
    take(CapsuleInterval(p, u, L, t[i], t[(i + 1) % 3], r));
  }
  return {lo, hi};
}

namespace
{

// The tree over every piece (BuildPieceCell's rule).
PieceTree BuildPieceTree(const std::vector<GammaPiece> &pieces)
{
  PieceTree tree;
  for (std::size_t i = 0; i < pieces.size(); i++)
  {
    tree.id.push_back(i);
  }
  if (!pieces.empty())
  {
    BuildPieceCell(tree, pieces, 0, pieces.size());
  }
  return tree;
}

// f(i) for each piece i of a leaf whose box meets the box of the points widened by reach
// (every piece nearer to them than the reach is met), in the tree's order.
template <typename F>
void ForPiecesNear(const PieceTree &tree, std::span<const Point3> points, double reach,
                   F &&f)
{
  Point3 lo = points[0], hi = points[0];
  for (const Point3 &x : points)
  {
    for (int a = 0; a < 3; a++)
    {
      lo[a] = std::min(lo[a], x[a]);
      hi[a] = std::max(hi[a], x[a]);
    }
  }
  for (int a = 0; a < 3; a++)
  {
    lo[a] -= reach;
    hi[a] += reach;
  }
  std::vector<std::size_t> stack;
  if (!tree.cell.empty())
  {
    stack.push_back(0);
  }
  while (!stack.empty())
  {
    const PieceTree::Cell &c = tree.cell[stack.back()];
    stack.pop_back();
    if (c.lo[0] > hi[0] || c.hi[0] < lo[0] || c.lo[1] > hi[1] || c.hi[1] < lo[1] ||
        c.lo[2] > hi[2] || c.hi[2] < lo[2])
    {
      continue;
    }
    if (c.left != 0)
    {
      stack.push_back(c.left);
      stack.push_back(c.right);
      continue;
    }
    for (std::size_t k = c.begin; k < c.end; k++)
    {
      f(tree.id[k]);
    }
  }
}

// A RIM (K1 (b); base 13 [intervals.py:121-128]): the parts of the segment's ends across
// the piece (their components along u removed) lie within tau of each other.
bool IsRim(const GammaPiece &g, const Point3 &A, const Point3 &B, double tau)
{
  const Point3 wa = Minus(A, g.p), wb = Minus(B, g.p);
  const Point3 d = Minus(Along(wa, -Dot(wa, g.u), g.u), Along(wb, -Dot(wb, g.u), g.u));
  return std::sqrt(Dot(d, d)) <= tau;
}

// K1 (a) for an MFACE / DFACE triangle and a piece (base 13 [intervals.py:143-148]), by its
// vertices' heights h over the piece's sheet plane: 1 coplanar (every |h| <= tau), 2
// parallel (max h - min h <= tau), 0 an item.
int FaceDrop(const GammaPiece &g, const std::array<Point3, 3> &t, double tau)
{
  const double h0 = Dot(Minus(t[0], g.p), g.nz), h1 = Dot(Minus(t[1], g.p), g.nz),
               h2 = Dot(Minus(t[2], g.p), g.nz);
  if (std::max({std::abs(h0), std::abs(h1), std::abs(h2)}) <= tau)
  {
    return 1;
  }
  return (std::max({h0, h1, h2}) - std::min({h0, h1, h2}) <= tau) ? 2 : 0;
}

// The (piece, part, lo, hi) rows as LIST arrays in (piece, part) order (each pair once).
using IntervalRow = std::tuple<std::int64_t, std::int64_t, double, double>;
PartIntervals SortedIntervals(std::vector<IntervalRow> &rows)
{
  std::sort(rows.begin(), rows.end(),
            [](const IntervalRow &x, const IntervalRow &y)
            {
              return std::tie(std::get<0>(x), std::get<1>(x)) <
                     std::tie(std::get<0>(y), std::get<1>(y));
            });
  PartIntervals out;
  for (const auto &[i, q, lo, hi] : rows)
  {
    out.piece.push_back(i);
    out.part.push_back(q);
    out.lo.push_back(lo);
    out.hi.push_back(hi);
  }
  return out;
}

}  // namespace

ContextIntervals BuildContextIntervals(const std::vector<GammaPiece> &pieces,
                                       const ItemSet &items, double tau_id, double tau,
                                       double D, double r_o)
{
  ContextIntervals out;
  const PieceTree tree = BuildPieceTree(pieces);
  std::vector<IntervalRow> seg, tri;
  for (std::size_t q = 0; q < items.seg_item.size(); q++)
  {
    const std::array<Point3, 2> ab = {items.seg_a[q], items.seg_b[q]};
    const bool diel = items.kind[items.seg_item[q]] == kItemDiel;
    ForPiecesNear(tree, ab, D,
                  [&](std::size_t i)
                  {
                    const GammaPiece &g = pieces[i];
                    const auto iv = CapsuleInterval(g.p, g.u, g.L, ab[0], ab[1], D);
                    if (!(iv[1] > iv[0]))
                    {
                      return;
                    }
                    const bool rim = diel && IsRim(g, ab[0], ab[1], tau);
                    out.rims += rim;
                    if (!rim)
                    {
                      seg.emplace_back(i, q, iv[0], iv[1]);
                    }
                  });
  }
  for (std::size_t q = 0; q < items.tri_item.size(); q++)
  {
    const auto &v = items.tri[q];
    const std::array<Point3, 3> t = {Point3{v[0], v[1], v[2]}, Point3{v[3], v[4], v[5]},
                                     Point3{v[6], v[7], v[8]}};
    const std::uint8_t kind = items.kind[items.tri_item[q]];
    const bool face = (kind == kItemMFace || kind == kItemDFace);
    const double reach = face ? r_o : D;
    ForPiecesNear(tree, t, reach,
                  [&](std::size_t i)
                  {
                    const GammaPiece &g = pieces[i];
                    const auto iv = TriangleInterval(g.p, g.u, g.L, t, reach, tau_id);
                    const int drop = (face && iv[1] > iv[0]) ? FaceDrop(g, t, tau) : 0;
                    out.face_coplanar += (drop == 1);
                    out.face_parallel += (drop == 2);
                    if (iv[1] > iv[0] && drop == 0)
                    {
                      tri.emplace_back(i, q, iv[0], iv[1]);
                    }
                  });
  }
  out.segment = SortedIntervals(seg);
  out.triangle = SortedIntervals(tri);
  return out;
}

FacingTriangles FacingFaces(const EdgeClassification &classification,
                            const DeviceMetal &metal, const std::vector<GammaPiece> &pieces,
                            double tau, double a_drive, const NearTester *tester)
{
  const EdgeClassification &c = classification;
  const std::array<std::vector<int>, 2> members = FaceMembers(c, metal);
  const PieceTree tree = BuildPieceTree(pieces);
  FacingTriangles out;
  for (int m = 0; m < 2; m++)
  {
    const auto &tri = (m == 0) ? c.triangle : c.surface_triangle;
    std::optional<std::vector<std::uint8_t>> given;
    if (tester != nullptr && *tester)
    {
      given = (*tester)(
          {&c.node, &tri, &members[m], &pieces, &tree, NearKind::kParallel, tau, a_drive});
    }
    if (given && given->size() != tri.size())
    {
      throw std::logic_error("identification v2: the facing triangles' flags are not one a "
                             "triangle");
    }
    for (std::size_t s = 0; s < tri.size(); s++)
    {
      const std::array<Point3, 3> t = {c.node[tri[s][0]], c.node[tri[s][1]],
                                       c.node[tri[s][2]]};
      const auto parallel = [&](const GammaPiece &g) { return ParallelSheet(t, g, tau); };
      if (given ? ((*given)[s] != 0)
                : (members[m][s] >= 0 && AnyPieceNear(t, pieces, tree, a_drive, parallel)))
      {
        out.tri.push_back(t);
        out.kind.push_back(m == 0 ? kItemMFace : kItemDFace);
      }
    }
  }
  return out;
}

std::vector<std::int32_t> TruncPlaneGroups(const ItemSet &items, double tau)
{
  const std::size_t n = items.kind.size();
  std::vector<std::int32_t> group(n, -1), parent(n, -1);
  std::vector<std::vector<Point3>> vertex(n);
  for (std::size_t q = 0; q < items.tri_item.size(); q++)
  {
    const auto &v = items.tri[q];
    for (int j = 0; j < 3; j++)
    {
      vertex[items.tri_item[q]].push_back({v[3 * j], v[3 * j + 1], v[3 * j + 2]});
    }
  }
  // Every vertex of patch i within tau of patch j's plane.
  const auto within = [&](std::size_t i, std::size_t j)
  {
    return std::all_of(
        vertex[i].begin(), vertex[i].end(), [&](const Point3 &x)
        { return std::abs(Dot(Minus(x, items.plane_p0[j]), items.plane_n[j])) <= tau; });
  };
  const auto find = [&](std::int32_t k)
  {
    while (parent[k] != k)
    {
      k = parent[k] = parent[parent[k]];
    }
    return k;
  };
  std::vector<std::int32_t> trunc;
  for (std::size_t k = 0; k < n; k++)
  {
    if (items.kind[k] == kItemTrunc)
    {
      trunc.push_back(static_cast<std::int32_t>(k));
      parent[k] = static_cast<std::int32_t>(k);
    }
  }
  for (std::size_t x = 0; x < trunc.size(); x++)
  {
    for (std::size_t y = x + 1; y < trunc.size(); y++)
    {
      const std::int32_t i = trunc[x], j = trunc[y];
      if (items.outer_class[i] == items.outer_class[j] && within(i, j) && within(j, i))
      {
        const std::int32_t ri = find(i), rj = find(j);
        parent[std::max(ri, rj)] = std::min(ri, rj);
      }
    }
  }
  // A component's root is its smallest item: the groups rank by it.
  std::int32_t next = 0;
  for (const std::int32_t k : trunc)
  {
    group[k] = (find(k) == k) ? next++ : group[find(k)];
  }
  return group;
}

std::vector<std::array<std::int32_t, 2>>
RightAngleEnds(const ItemBuild &build, const EdgeClassification &classification,
               const ChainSet &chains, double tau, double D)
{
  const ItemSet &items = build.items;
  std::vector<std::array<std::int32_t, 2>> out;
  for (std::size_t k = 0; k < items.kind.size(); k++)
  {
    const KeptPolyline kept =
        (items.kind[k] == kItemEnd)
            ? KeptPolylineOf(classification, chains.chains[build.item_chain[k]])
            : KeptPolyline{};
    const std::size_t m = kept.x.size();
    if (m < 2)
    {
      continue;
    }
    // The END's node and its chain's last kept segment's direction there.
    const bool first = (build.item_index[k] == 0);
    const Point3 &X = first ? kept.x[0] : kept.x[m - 1];
    const Point3 d =
        first ? Minus(kept.x[1], kept.x[0]) : Minus(kept.x[m - 1], kept.x[m - 2]);
    const double nd = std::sqrt(Dot(d, d));
    const Point3 u = {d[0] / nd, d[1] / nd, d[2] / nd};
    for (std::size_t t = 0; t < items.kind.size(); t++)
    {
      const Point3 c = Cross(u, items.plane_n[t]);
      if (items.kind[t] == kItemTrunc &&
          std::abs(Dot(Minus(X, items.plane_p0[t]), items.plane_n[t])) <= tau &&
          std::sqrt(Dot(c, c)) * D <= tau)
      {
        out.push_back({static_cast<std::int32_t>(t), static_cast<std::int32_t>(k)});
      }
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

namespace
{

// The mirror image of x in the plane through P0 with unit normal n (base 13's _mirror).
Point3 Mirror(const Point3 &x, const Point3 &P0, const Point3 &n)
{
  return Along(x, -2.0 * Dot(Minus(x, P0), n), n);
}

// The distance from x to the line p + s u (|u| = 1; base 13's _line_dist).
double LineDistance(const Point3 &x, const Point3 &p, const Point3 &u)
{
  const Point3 w = Minus(x, p), d = Along(w, -Dot(w, u), u);
  return std::sqrt(Dot(d, d));
}

// The unit vector along b - a (0 when a == b).
Point3 UnitAlong(const Point3 &a, const Point3 &b)
{
  const Point3 d = Minus(b, a);
  const double nd = std::sqrt(Dot(d, d));
  return (nd > 0.0) ? Point3{d[0] / nd, d[1] / nd, d[2] / nd} : Point3{0.0, 0.0, 0.0};
}

// A part q that makes no image in the plane (P0, n) for the piece g (base 13
// [images.py:51-70]): a part on the plane (both ends within tau), or a part of g's own
// chain (its LINE, BENT or END) whose mirror runs along g's line (an end within tau of it,
// parallel within tau over D).
bool ImageLeftOut(const ItemBuild &build, std::size_t q, const GammaPiece &g,
                  const Point3 &P0, const Point3 &n, double tau, double D)
{
  const ItemSet &items = build.items;
  const Point3 &a = items.seg_a[q], &b = items.seg_b[q];
  if (std::abs(Dot(Minus(a, P0), n)) <= tau && std::abs(Dot(Minus(b, P0), n)) <= tau)
  {
    return true;
  }
  const std::int32_t k = items.seg_item[q];
  const std::uint8_t kind = items.kind[k];
  if ((kind != kItemLine && kind != kItemBent && kind != kItemEnd) ||
      build.item_chain[k] != g.chain)
  {
    return false;
  }
  const Point3 ia = Mirror(a, P0, n), ib = Mirror(b, P0, n);
  const Point3 c = Cross(UnitAlong(ia, ib), g.u);
  return std::min(LineDistance(ia, g.p, g.u), LineDistance(ib, g.p, g.u)) <= tau &&
         std::sqrt(Dot(c, c)) * D <= tau;
}

}  // namespace

ImageSet BuildImages(const std::vector<GammaPiece> &pieces, const ItemBuild &build,
                     const ContextIntervals &intervals, std::span<const std::int32_t> group,
                     std::span<const std::array<std::int32_t, 2>> right_angle_ends,
                     double tau, double D)
{
  const ItemSet &items = build.items;
  const auto n_items = static_cast<std::int32_t>(items.kind.size());
  // The item segments' tree, each item's segments in order and each segment's rank there.
  std::vector<GammaPiece> segment(items.seg_item.size());
  std::vector<std::vector<std::size_t>> segments_of(items.kind.size());
  std::vector<std::size_t> rank(items.seg_item.size());
  for (std::size_t q = 0; q < items.seg_item.size(); q++)
  {
    segment[q].p = items.seg_a[q];
    segment[q].q = items.seg_b[q];
    rank[q] = segments_of[items.seg_item[q]].size();
    segments_of[items.seg_item[q]].push_back(q);
  }
  const PieceTree tree = BuildPieceTree(segment);
  // Per TRUNC patch the pieces its triangles reach, in order.
  std::map<std::int32_t, std::vector<std::size_t>> reached;
  for (std::size_t j = 0; j < intervals.triangle.piece.size(); j++)
  {
    const std::int32_t t = items.tri_item[intervals.triangle.part[j]];
    if (items.kind[t] == kItemTrunc)
    {
      reached[t].push_back(static_cast<std::size_t>(intervals.triangle.piece[j]));
    }
  }
  // The CONTINUED lines: per right-angle END the LINE item of its chain whose segment ends
  // at the END's node (its first segment's start at end 0, its last's end at end 1).
  std::set<std::array<std::int32_t, 2>> continued;
  for (const auto &[t, e] : right_angle_ends)
  {
    const Point3 &X = items.seg_a[segments_of[e].front()];
    for (std::size_t k = 0; k < items.kind.size(); k++)
    {
      for (const std::size_t q : segments_of[k])
      {
        if (items.kind[k] == kItemLine && build.item_chain[k] == build.item_chain[e] &&
            ((build.item_index[e] == 0) ? items.seg_a[q] : items.seg_b[q]) == X)
        {
          continued.insert({t, static_cast<std::int32_t>(k)});
        }
      }
    }
  }
  // The mirrored parts of item k in patch t, made once (a new image unless the line is
  // continued there); returns the index of its first part.
  ImageSet out;
  std::map<std::array<std::int32_t, 2>, std::size_t> first_part;
  const auto parts_of = [&](std::int32_t t, std::int32_t k, bool line_continued)
  {
    const auto [it, fresh] =
        first_part.emplace(std::array<std::int32_t, 2>{t, k}, out.seg_owner.size());
    const std::int32_t owner =
        line_continued ? k : n_items + static_cast<std::int32_t>(out.of_item.size());
    if (fresh && !line_continued)
    {
      const std::uint8_t c = items.outer_class[t];
      out.of_item.push_back(k);
      out.plane_item.push_back(t);
      out.group.push_back(group[t]);
      out.parity.push_back((c == kOuterConductor) ? -1 : ((c == kOuterOpen) ? 1 : 0));
    }
    for (const std::size_t q : fresh ? segments_of[k] : std::vector<std::size_t>{})
    {
      out.seg_a.push_back(Mirror(items.seg_a[q], items.plane_p0[t], items.plane_n[t]));
      out.seg_b.push_back(Mirror(items.seg_b[q], items.plane_p0[t], items.plane_n[t]));
      out.seg_owner.push_back(owner);
      out.seg_plane.push_back(t);
    }
    return it->second;
  };
  std::vector<IntervalRow> rows;
  for (auto &[t, reach] : reached)
  {
    reach.erase(std::unique(reach.begin(), reach.end()), reach.end());
    const Point3 &P0 = items.plane_p0[t], &n = items.plane_n[t];
    for (const std::size_t i : reach)
    {
      const GammaPiece &g = pieces[i];
      const std::array<Point3, 2> ab = {Mirror(g.p, P0, n), Mirror(g.q, P0, n)};
      const Point3 u = UnitAlong(ab[0], ab[1]);
      ForPiecesNear(tree, ab, D,
                    [&](std::size_t q)
                    {
                      const auto iv =
                          CapsuleInterval(ab[0], u, g.L, items.seg_a[q], items.seg_b[q], D);
                      const std::int32_t k = items.seg_item[q];
                      if (iv[1] > iv[0] && !ImageLeftOut(build, q, g, P0, n, tau, D))
                      {
                        const bool line = continued.count({t, k}) > 0;
                        rows.emplace_back(i, parts_of(t, k, line) + rank[q], iv[0], iv[1]);
                      }
                    });
    }
  }
  out.intervals = SortedIntervals(rows);
  return out;
}

ImageFilter BuildImageFilter(const ItemBuild &build, const ImageSet &images,
                             std::span<const std::int32_t> group,
                             std::span<const std::array<std::int32_t, 2>> right_angle_ends,
                             double tau)
{
  const ItemSet &items = build.items;
  ImageFilter f;
  f.n_items = static_cast<std::int32_t>(items.kind.size());
  f.group.assign(group.begin(), group.end());
  f.image_group = images.group;
  for (std::size_t k = 0; k < items.kind.size(); k++)
  {
    if (group[k] >= 0)
    {
      f.group_class.resize(std::max<std::size_t>(f.group_class.size(), group[k] + 1));
      f.group_class[group[k]] = items.outer_class[k];
    }
  }
  for (const auto &[t, e] : right_angle_ends)
  {
    f.end_right_angle.push_back({e, group[t]});
  }
  // A C / F / W item on a member's plane: its every segment end within tau of that plane
  // (off: per item and TRUNC patch, some end farther).
  std::vector<std::int32_t> trunc;
  for (std::size_t t = 0; t < items.kind.size(); t++)
  {
    if (items.kind[t] == kItemTrunc)
    {
      trunc.push_back(static_cast<std::int32_t>(t));
    }
  }
  const std::size_t m = trunc.size();
  std::vector<char> off(items.kind.size() * m, 0);
  for (std::size_t q = 0; q < items.seg_item.size(); q++)
  {
    for (std::size_t x = 0; x < m; x++)
    {
      const Point3 &P0 = items.plane_p0[trunc[x]], &n = items.plane_n[trunc[x]];
      off[items.seg_item[q] * m + x] |= std::abs(Dot(Minus(items.seg_a[q], P0), n)) > tau ||
                                        std::abs(Dot(Minus(items.seg_b[q], P0), n)) > tau;
    }
  }
  for (std::size_t k = 0; k < items.kind.size(); k++)
  {
    const std::uint8_t kind = items.kind[k];
    for (std::size_t x = 0; (kind == kItemC || kind == kItemF || kind == kItemW) && x < m;
         x++)
    {
      if (!off[k * m + x])
      {
        f.on_plane.push_back({static_cast<std::int32_t>(k), group[trunc[x]]});
      }
    }
  }
  for (auto *pairs : {&f.on_plane, &f.end_right_angle})
  {
    std::sort(pairs->begin(), pairs->end());
    pairs->erase(std::unique(pairs->begin(), pairs->end()), pairs->end());
  }
  return f;
}

FilteredContext FilterImages(const ImageFilter &filter, std::span<const std::int32_t> ids)
{
  const std::int32_t n = filter.n_items;
  std::set<std::int32_t> groups;
  for (const std::int32_t id : ids)
  {
    if (id < n && filter.group[id] >= 0)
    {
      groups.insert(filter.group[id]);
    }
  }
  FilteredContext out;
  if (groups.size() != 1)
  {
    // No plane or several: every image left out; TRUNC-COND on an OTHER patch kept.
    for (const std::int32_t id : ids)
    {
      if (id < n)
      {
        out.ids.push_back(id);
        out.trunc_cond =
            out.trunc_cond ||
            (filter.group[id] >= 0 && filter.group_class[filter.group[id]] == kOuterOther);
      }
    }
    return out;
  }
  // One plane group g: its patches, the C / F / W items on its plane, the right-angle ENDs
  // on a member and every other group's images left out; at an OTHER group its images kept
  // are replaced by its patches present (7.2 (b)).
  const std::int32_t g = *groups.begin();
  const auto has = [](const std::vector<std::array<std::int32_t, 2>> &pairs,
                      std::int32_t id, std::int32_t group)
  {
    return std::binary_search(pairs.begin(), pairs.end(),
                              std::array<std::int32_t, 2>{id, group});
  };
  const bool other = filter.group_class[g] == kOuterOther;
  bool image_of_g = false;
  for (const std::int32_t id : ids)
  {
    const bool image = id >= n, of_g = image && filter.image_group[id - n] == g;
    image_of_g = image_of_g || of_g;
    if (image ? (of_g && !other)
              : !(filter.group[id] == g || has(filter.on_plane, id, g) ||
                  has(filter.end_right_angle, id, g)))
    {
      out.ids.push_back(id);
    }
  }
  if (other && image_of_g)
  {
    for (const std::int32_t id : ids)
    {
      if (id < n && filter.group[id] == g)
      {
        out.ids.push_back(id);
      }
    }
    std::sort(out.ids.begin(), out.ids.end());
    out.trunc_cond = true;
  }
  return out;
}

OuterFaceCensus CountOuterFaces(const ItemSet &items, const ContextIntervals &intervals)
{
  OuterFaceCensus out;
  for (std::size_t q = 0; q < items.tri_item.size(); q++)
  {
    const std::int32_t t = items.tri_item[q];
    const std::uint8_t c = items.outer_class[t];
    const Point3 &n = items.plane_n[t];
    int axis = 0;
    for (int a = 1; items.kind[t] == kItemTrunc && a < 3; a++)
    {
      axis = (std::abs(n[a]) > std::abs(n[axis])) ? a : axis;
    }
    if (items.kind[t] == kItemTrunc)
    {
      ((items.flags[t] & kItemSideUnread) ? out.off_box
                                          : out.box[2 * axis + (n[axis] > 0.0)])[c]++;
    }
  }
  // L: per piece (the rows are in piece order) the union of its OTHER faces' intervals.
  const PartIntervals &tri = intervals.triangle;
  for (std::size_t j = 0; j < tri.piece.size();)
  {
    std::vector<std::array<double, 2>> iv;
    const std::int64_t piece = tri.piece[j];
    for (; j < tri.piece.size() && tri.piece[j] == piece; j++)
    {
      const std::int32_t t = items.tri_item[tri.part[j]];
      if (items.kind[t] == kItemTrunc && items.outer_class[t] == kOuterOther)
      {
        iv.push_back({tri.lo[j], tri.hi[j]});
      }
    }
    std::sort(iv.begin(), iv.end());
    double end = -std::numeric_limits<double>::infinity();
    for (const auto &[lo, hi] : iv)
    {
      out.other_length += std::max(0.0, hi - std::max(lo, end));
      end = std::max(end, hi);
    }
  }
  return out;
}

std::string OuterFaceLine(const OuterFaceCensus &census, double um_per_unit,
                          double trunc_cond_length, std::int64_t trunc_cond_claims)
{
  constexpr std::array<const char *, 4> name = {"NONE", "CONDUCTOR", "OPEN", "OTHER"};
  constexpr std::array<const char *, 6> plane = {"x-", "x+", "y-", "y+", "z-", "z+"};
  std::ostringstream line;
  line << "identification v2: outer faces";
  for (int p = 0; p < 6; p++)
  {
    const auto &n = census.box[p];
    const int classes = (n[1] > 0) + (n[2] > 0) + (n[3] > 0);
    line << " " << plane[p] << ((classes == 0) ? " none" : "");
    for (int c = 1, written = 0; c < 4; c++)
    {
      if (n[c] > 0)
      {
        line << ((written++ > 0) ? ", " : " ") << name[c];
        line << ((classes > 1) ? " " + std::to_string(n[c]) : std::string());
      }
    }
  }
  const std::int64_t off = census.off_box[1] + census.off_box[2] + census.off_box[3];
  line << "; off the box " << off << " outer faces";
  for (int c = 1, written = 0; c < 4; c++)
  {
    if (census.off_box[c] > 0)
    {
      line << ((written++ > 0) ? ", " : " (") << name[c] << ": " << census.off_box[c];
    }
  }
  line << ((off > 0) ? ")" : "") << std::fixed << std::setprecision(3)
       << "; edge within D of a face of class OTHER " << census.other_length * um_per_unit
       << " um, of which TRUNC-COND " << trunc_cond_length * um_per_unit << " um in "
       << trunc_cond_claims << " claims (served raw)";
  return line.str();
}
}  // namespace palace::identv2
