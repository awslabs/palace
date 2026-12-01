// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2geometry.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <tuple>

namespace palace::identv2
{

namespace
{

// A total order on binary64 bit patterns that agrees with '<' on numbers (-0.0 before
// +0.0), so that the order of positions never depends on how a copy compares as equal.
std::uint64_t OrderKey(double x)
{
  const auto u = std::bit_cast<std::uint64_t>(x);
  return (u >> 63) ? ~u : (u | (std::uint64_t(1) << 63));
}

bool PositionLess(const Point3 &a, const Point3 &b)
{
  return std::make_tuple(OrderKey(a[0]), OrderKey(a[1]), OrderKey(a[2])) <
         std::make_tuple(OrderKey(b[0]), OrderKey(b[1]), OrderKey(b[2]));
}

Point3 Minus(const Point3 &a, const Point3 &b)
{
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

double Dot(const Point3 &a, const Point3 &b)
{
  return (a[0] * b[0] + a[1] * b[1]) + a[2] * b[2];
}

double Norm(const Point3 &a)
{
  return std::sqrt(Dot(a, a));
}

Point3 Cross(const Point3 &a, const Point3 &b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

// a - s b, component by component.
Point3 MinusScaled(const Point3 &a, double s, const Point3 &b)
{
  return {a[0] - s * b[0], a[1] - s * b[1], a[2] - s * b[2]};
}

std::size_t FindRoot(std::vector<std::size_t> &parent, std::size_t i)
{
  while (parent[i] != i)
  {
    parent[i] = parent[parent[i]];
    i = parent[i];
  }
  return i;
}

// The pairs of distinct positions within tol (distance <= tol) joined in parent, by a grid
// of cell 2 tol: two such positions lie in neighbouring cells whatever the rounding of x /
// cell.
void JoinPairsWithin(const std::vector<Point3> &unique, double tol,
                     std::vector<std::size_t> &parent)
{
  using Cell = std::array<std::int64_t, 3>;
  const double cell = 2.0 * tol;
  std::vector<std::pair<Cell, std::size_t>> grid(unique.size());
  for (std::size_t i = 0; i < unique.size(); i++)
  {
    for (int k = 0; k < 3; k++)
    {
      const double c = std::floor(unique[i][k] / cell);
      if (!(std::abs(c) < 4.0e18))
      {
        throw std::invalid_argument("ClassifyBoundaryTriangles: a position beyond X");
      }
      grid[i].first[k] = static_cast<std::int64_t>(c);
    }
    grid[i].second = i;
  }
  std::sort(grid.begin(), grid.end());
  for (const auto &[c, i] : grid)
  {
    for (int n = 0; n < 27; n++)
    {
      const Cell key = {c[0] + n % 3 - 1, c[1] + (n / 3) % 3 - 1, c[2] + n / 9 - 1};
      auto it =
          std::lower_bound(grid.begin(), grid.end(), std::make_pair(key, std::size_t(0)));
      for (; it != grid.end() && it->first == key; ++it)
      {
        const std::size_t j = it->second;
        const Point3 d = Minus(unique[i], unique[j]);
        if (j > i && Dot(d, d) <= tol * tol)
        {
          const std::size_t ri = FindRoot(parent, i), rj = FindRoot(parent, j);
          parent[std::max(ri, rj)] = std::min(ri, rj);
        }
      }
    }
  }
}

// THE WELD (design note 1.3 (a); W1, C1): the welded node id of every copy, the classes of
// the transitive closure of the pairs within tol. The welded nodes (node) are numbered in
// the order of their positions, each at its class's smallest copy, so no gather order
// enters.
std::vector<std::int64_t> Weld(const std::vector<Point3> &copy, double tol,
                               std::vector<Point3> &node)
{
  std::vector<std::size_t> order(copy.size());
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::sort(order.begin(), order.end(),
            [&](std::size_t i, std::size_t j) { return PositionLess(copy[i], copy[j]); });
  std::vector<Point3> unique;
  std::vector<std::size_t> unique_of(copy.size());
  for (const std::size_t i : order)
  {
    if (unique.empty() || PositionLess(unique.back(), copy[i]))
    {
      unique.push_back(copy[i]);
    }
    unique_of[i] = unique.size() - 1;
  }
  std::vector<std::size_t> parent(unique.size());
  std::iota(parent.begin(), parent.end(), std::size_t(0));
  if (tol > 0.0)
  {
    JoinPairsWithin(unique, tol, parent);
  }
  // A class's smallest copy is its first in order: its root's id is given there.
  std::vector<std::int64_t> id_of_root(unique.size(), -1), unique_id(unique.size());
  node.clear();
  for (std::size_t i = 0; i < unique.size(); i++)
  {
    const std::size_t r = FindRoot(parent, i);
    if (id_of_root[r] < 0)
    {
      id_of_root[r] = static_cast<std::int64_t>(node.size());
      node.push_back(unique[i]);
    }
    unique_id[i] = id_of_root[r];
  }
  std::vector<std::int64_t> welded(copy.size());
  for (std::size_t i = 0; i < copy.size(); i++)
  {
    welded[i] = unique_id[unique_of[i]];
  }
  return welded;
}

// Whether the segment [A, B] meets the box [lo - pad, hi + pad] (the slab test).
bool SegmentMeetsBox(const Point3 &A, const Point3 &B, const Point3 &lo, const Point3 &hi,
                     double pad)
{
  double s0 = 0.0, s1 = 1.0;
  for (int k = 0; k < 3; k++)
  {
    const double a = A[k], d = B[k] - A[k], l = lo[k] - pad, h = hi[k] + pad;
    if (d == 0.0)
    {
      if (a < l || a > h)
      {
        return false;
      }
      continue;
    }
    const double t0 = (l - a) / d, t1 = (h - a) / d;
    s0 = std::max(s0, std::min(t0, t1));
    s1 = std::min(s1, std::max(t0, t1));
    if (s0 > s1)
    {
      return false;
    }
  }
  return true;
}

// A static k-d tree over the candidate nodes of the subdivision (design note 1.3 (d),
// MINOR-5): median splits on the widest axis, leaves of at most 8 nodes, so that a long
// edge of the air box visits the few cells along its own face and not the chip's.
class KdTree
{
public:
  KdTree(const std::vector<Point3> &point, std::vector<std::int64_t> ids)
    : point(point), id(std::move(ids))
  {
    if (!id.empty())
    {
      Build(0, id.size());
    }
  }

  // Calls f(node id) for every node in a cell whose box, widened by pad, meets [A, B].
  template <typename F>
  void Visit(const Point3 &A, const Point3 &B, double pad, F &&f) const;

private:
  struct Cell
  {
    Point3 lo, hi;
    std::size_t begin, end, left = 0, right = 0;  // children: 0 = a leaf
  };
  const std::vector<Point3> &point;
  std::vector<std::int64_t> id;
  std::vector<Cell> cell;
  std::size_t Build(std::size_t begin, std::size_t end);
};

std::size_t KdTree::Build(std::size_t begin, std::size_t end)
{
  const std::size_t c = cell.size();
  cell.push_back({point[id[begin]], point[id[begin]], begin, end});
  for (std::size_t i = begin; i < end; i++)
  {
    for (int k = 0; k < 3; k++)
    {
      cell[c].lo[k] = std::min(cell[c].lo[k], point[id[i]][k]);
      cell[c].hi[k] = std::max(cell[c].hi[k], point[id[i]][k]);
    }
  }
  if (end - begin > 8)
  {
    const Point3 span = Minus(cell[c].hi, cell[c].lo);
    const int axis =
        (span[0] >= span[1] && span[0] >= span[2]) ? 0 : (span[1] >= span[2] ? 1 : 2);
    const std::size_t mid = begin + (end - begin) / 2;
    std::nth_element(
        id.begin() + begin, id.begin() + mid, id.begin() + end,
        [&](std::int64_t a, std::int64_t b)
        { return std::make_pair(point[a][axis], a) < std::make_pair(point[b][axis], b); });
    const std::size_t left = Build(begin, mid), right = Build(mid, end);
    cell[c].left = left;
    cell[c].right = right;
  }
  return c;
}

template <typename F>
void KdTree::Visit(const Point3 &A, const Point3 &B, double pad, F &&f) const
{
  std::array<std::size_t, 256> stack;
  std::size_t depth = 0;
  if (!cell.empty())
  {
    stack[depth++] = 0;
  }
  while (depth > 0)
  {
    const Cell &c = cell[stack[--depth]];
    if (!SegmentMeetsBox(A, B, c.lo, c.hi, pad))
    {
      continue;
    }
    if (c.left == 0)
    {
      for (std::size_t i = c.begin; i < c.end; i++)
      {
        f(id[i]);
      }
    }
    else
    {
      stack[depth++] = c.left;
      stack[depth++] = c.right;
    }
  }
}

using Triangle = std::array<std::int64_t, 3>;

// One edge incidence of a triangle: its (sub-)edge lo < hi, the triangle's far node and the
// triangle, an index into a list in canonical order.
struct Incidence
{
  std::int64_t lo, hi, far, tri;
  auto operator<=>(const Incidence &) const = default;
};

// seq = a, the nodes strictly inside [a, b] within tol (base 12's points_on_segments:
// distance
// <= tol, 0 < t < 1, t L > tol and (1 - t) L > tol) in the order of t, ties by id, then b.
void SplitSequence(const std::vector<Point3> &node, const KdTree &tree, std::int64_t a,
                   std::int64_t b, double tol,
                   std::vector<std::pair<double, std::int64_t>> &hit,
                   std::vector<std::int64_t> &seq)
{
  const Point3 &A = node[a], d = Minus(node[b], A);
  const double L2 = Dot(d, d), L = std::sqrt(L2);
  hit.clear();
  tree.Visit(A, node[b], 2.0 * tol,
             [&](std::int64_t v)
             {
               const double t = (v == a || v == b) ? 0.0 : Dot(Minus(node[v], A), d) / L2;
               const double c = std::clamp(t, 0.0, 1.0);
               const Point3 r =
                   Minus(node[v], {A[0] + c * d[0], A[1] + c * d[1], A[2] + c * d[2]});
               if (t > 0.0 && t < 1.0 && Norm(r) <= tol && t * L > tol &&
                   (1.0 - t) * L > tol)
               {
                 hit.emplace_back(t, v);
               }
             });
  std::sort(hit.begin(), hit.end());
  seq.assign(1, a);
  for (const auto &h : hit)
  {
    seq.push_back(h.second);
  }
  seq.push_back(b);
}

// THE COMMON SUBDIVISION (design note 1.3 (d)): the edge incidences of the triangles after
// every edge is split at every node of the triangles strictly inside it, each sub-edge
// keeping its triangle's far node; sorted, so an edge's incidences are consecutive in C3's
// order.
std::vector<Incidence> SubdividedIncidences(const std::vector<Point3> &node,
                                            const std::vector<Triangle> &tri, double tol)
{
  std::vector<Incidence> inc;
  std::vector<std::int64_t> candidate;
  inc.reserve(3 * tri.size());
  for (std::size_t t = 0; t < tri.size(); t++)
  {
    for (int c = 0; c < 3; c++)
    {
      const std::int64_t a = tri[t][c], b = tri[t][(c + 1) % 3];
      inc.push_back({std::min(a, b), std::max(a, b), tri[t][(c + 2) % 3],
                     static_cast<std::int64_t>(t)});
      candidate.push_back(a);
    }
  }
  std::sort(inc.begin(), inc.end());
  std::sort(candidate.begin(), candidate.end());
  candidate.erase(std::unique(candidate.begin(), candidate.end()), candidate.end());
  const KdTree tree(node, std::move(candidate));
  std::vector<Incidence> out;
  out.reserve(inc.size());
  std::vector<std::pair<double, std::int64_t>> hit;
  std::vector<std::int64_t> seq;
  for (std::size_t i = 0, j = 0; i < inc.size(); i = j)
  {
    while (j < inc.size() && inc[j].lo == inc[i].lo && inc[j].hi == inc[i].hi)
    {
      j++;
    }
    SplitSequence(node, tree, inc[i].lo, inc[i].hi, tol, hit, seq);
    for (std::size_t k = i; k < j; k++)
    {
      for (std::size_t s = 0; s + 1 < seq.size(); s++)
      {
        out.push_back({std::min(seq[s], seq[s + 1]), std::max(seq[s], seq[s + 1]),
                       inc[k].far, inc[k].tri});
      }
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

Point3 Unit(const Point3 &w)
{
  const double n = Norm(w);
  return {w[0] / n, w[1] / n, w[2] / n};
}

// The part of an incidence's far node perpendicular to its edge (base 12's _halfplane_w).
Point3 FarPerpendicular(const std::vector<Point3> &node, const Incidence &e)
{
  const Point3 d = Unit(Minus(node[e.hi], node[e.lo])), v = Minus(node[e.far], node[e.lo]);
  return MinusScaled(v, Dot(v, d), d);
}

struct HalfPlanes
{
  int m = 0;
  bool opposite = false;
  Point3 n_metal = {0.0, 0.0, 0.0};
};

// Whether w lies in the half-plane of the unit vector n: w - max(0, w . n) n within tol.
bool SameHalfPlane(const Point3 &w, const Point3 &n, double tol)
{
  return Norm(MinusScaled(w, std::max(0.0, Dot(w, n)), n)) <= tol;
}

// m(e), OPPOSITE and n_metal of one edge of unit direction d (design note 1.4; base 12's
// _metal_halfplanes and _count_halfplanes) from the w of its selected incidences, in C3's
// order.
HalfPlanes CountHalfPlanes(const std::vector<Point3> &w, const Point3 &d, double tol)
{
  HalfPlanes h;
  std::vector<Point3> rep;
  if (w.size() <= 2)
  {
    rep = w;
    if (w.size() == 2 &&
        (SameHalfPlane(w[0], Unit(w[1]), tol) || SameHalfPlane(w[1], Unit(w[0]), tol)))
    {
      rep.pop_back();
    }
  }
  for (std::size_t i = 0; w.size() > 2 && i < w.size(); i++)
  {
    const bool zero = Norm(w[i]) == 0.0;
    if (!zero && std::none_of(rep.begin(), rep.end(), [&](const Point3 &r)
                              { return SameHalfPlane(w[i], Unit(r), tol); }))
    {
      rep.push_back(w[i]);
    }
  }
  h.m = static_cast<int>(rep.size());
  if (!rep.empty())
  {
    h.n_metal = Unit(rep[0]);
  }
  if (rep.size() == 2)
  {
    const Point3 pn = Cross(d, h.n_metal);
    h.opposite = Dot(rep[1], h.n_metal) < 0.0 && std::abs(Dot(rep[1], pn)) <= tol;
  }
  return h;
}

// A welded triangle: its sorted node ids, kind bits, attribute and side materials (sorted).
struct WeldedTriangle
{
  Triangle v;
  std::uint8_t kind;
  int attribute;
  std::array<int, 2> material;
  auto operator<=>(const WeldedTriangle &) const = default;
};

// THE MERGE (design note 1.3 (c), C2): coincident triangles of the same kind bits count
// once; the kept copy has the smallest attribute (then side materials), never the gather's
// first.
void MergeBoundaryTriangles(std::vector<WeldedTriangle> &tri, EdgeClassification &out)
{
  std::sort(tri.begin(), tri.end());
  std::size_t kept = 0;
  for (std::size_t i = 0; i < tri.size(); i++)
  {
    if (kept > 0 && tri[kept - 1].v == tri[i].v && tri[kept - 1].kind == tri[i].kind)
    {
      out.merged++;
      out.merged_different_attribute += (tri[i].attribute != tri[kept - 1].attribute);
      continue;
    }
    tri[kept++] = tri[i];
  }
  tri.resize(kept);
}

// THE UNTAGGED FACES (design note 1.1, MAJOR-2): copies count once, and every face whose
// sorted welded nodes equal those of a gathered boundary triangle (sorted) is dropped, so
// the rank that holds a face's boundary element never matters.
void DropUntagged(std::vector<WeldedTriangle> &untagged,
                  const std::vector<WeldedTriangle> &boundary, EdgeClassification &out)
{
  std::sort(untagged.begin(), untagged.end());
  std::size_t kept = 0;
  for (std::size_t i = 0; i < untagged.size(); i++)
  {
    const Triangle &v = untagged[i].v;
    const auto b = std::lower_bound(boundary.begin(), boundary.end(), v,
                                    [](const WeldedTriangle &t, const Triangle &u)
                                    { return t.v < u; });
    if (b != boundary.end() && b->v == v)
    {
      out.untagged_dropped++;
    }
    else if (kept == 0 || untagged[kept - 1].v != v)
    {
      untagged[kept++] = untagged[i];
    }
  }
  untagged.resize(kept);
}

// THE CLASSES (design note 1.5; SPEC S1.2), from m(e) and the non-metal incidences.
std::int8_t EdgeClassOf(const HalfPlanes &h, bool truncation, bool port)
{
  switch (h.m)
  {
    case 0:
      return kClassNone;
    case 1:
      return truncation ? kClassC : (port ? kClassP : kClassS);
    case 2:
      return h.opposite ? kClassInterior : kClassUndecided;
    default:
      return kClassW;
  }
}

// The incidences [i, j) of one sub-edge: j past the last with the same lo and hi.
std::size_t EdgeEnd(const std::vector<Incidence> &inc, std::size_t i)
{
  std::size_t j = i;
  while (j < inc.size() && inc[j].lo == inc[i].lo && inc[j].hi == inc[i].hi)
  {
    j++;
  }
  return j;
}

// The sub-edges of the merged boundary triangles with their classes (design note 1.3-1.5);
// the conductor is the smallest attribute over the edge's metal incidences (C2, MINOR-2).
void ClassifyEdges(const std::vector<WeldedTriangle> &tri, double tol,
                   EdgeClassification &out)
{
  std::vector<Triangle> v(tri.size());
  std::transform(tri.begin(), tri.end(), v.begin(),
                 [](const WeldedTriangle &t) { return t.v; });
  const std::vector<Incidence> inc = SubdividedIncidences(out.node, v, tol);
  std::vector<Point3> w;
  for (std::size_t i = 0, j = 0; i < inc.size(); i = j)
  {
    j = EdgeEnd(inc, i);
    bool truncation = false, port = false;
    int lowest = -1, highest = -1;
    w.clear();
    for (std::size_t k = i; k < j; k++)
    {
      const WeldedTriangle &t = tri[inc[k].tri];
      if (!(t.kind & kKindMetal))
      {
        truncation |= (t.kind & kKindTruncation) != 0;
        port |= (t.kind & kKindPort) != 0;
        continue;
      }
      w.push_back(FarPerpendicular(out.node, inc[k]));
      lowest = (w.size() == 1) ? t.attribute : std::min(lowest, t.attribute);
      highest = (w.size() == 1) ? t.attribute : std::max(highest, t.attribute);
    }
    const Point3 d = Unit(Minus(out.node[inc[i].hi], out.node[inc[i].lo]));
    const HalfPlanes h = CountHalfPlanes(w, d, tol);
    out.edge.push_back({inc[i].lo, inc[i].hi});
    out.edge_class.push_back(EdgeClassOf(h, truncation, port));
    out.edge_m.push_back(static_cast<std::int8_t>(std::min(h.m, 127)));
    out.conductor.push_back(lowest);
    out.n_metal.push_back(h.n_metal);
    out.edge_attribute_differs += (lowest != highest);
  }
}

// THE DIELECTRIC FOLDS (design note 1.5; base 12's _dielectric_edges without smooth_folds,
// P2's): the interface triangles, the untagged faces left and the metal triangles (MINOR-1)
// on their own common subdivision; the exterior and the metal edges (m >= 1) removed.
void ClassifyDielectricEdges(const std::vector<WeldedTriangle> &boundary,
                             const std::vector<WeldedTriangle> &untagged, double tol,
                             EdgeClassification &out)
{
  constexpr std::uint8_t kinds = kKindMetal | kKindTruncation | kKindPort;
  std::vector<Triangle> surface, exterior;
  for (const WeldedTriangle &t : boundary)
  {
    const bool metal = (t.kind & kKindMetal) != 0;
    if (metal ||
        ((t.kind & kinds) == 0 && t.material[0] >= 0 && t.material[0] != t.material[1]))
    {
      surface.push_back(t.v);
    }
    if (!metal && (t.kind & kKindTruncation))
    {
      exterior.push_back(t.v);
    }
  }
  for (const WeldedTriangle &t : untagged)
  {
    surface.push_back(t.v);
  }
  std::sort(surface.begin(), surface.end());
  const std::vector<Incidence> ext = SubdividedIncidences(out.node, exterior, tol);
  const std::vector<Incidence> inc = SubdividedIncidences(out.node, surface, tol);
  std::vector<Point3> w;
  for (std::size_t i = 0, j = 0; i < inc.size(); i = j)
  {
    j = EdgeEnd(inc, i);
    w.clear();
    for (std::size_t k = i; k < j; k++)
    {
      w.push_back(FarPerpendicular(out.node, inc[k]));
    }
    const HalfPlanes h =
        CountHalfPlanes(w, Unit(Minus(out.node[inc[i].hi], out.node[inc[i].lo])), tol);
    const std::array<std::int64_t, 2> e = {inc[i].lo, inc[i].hi};
    const auto x = std::lower_bound(ext.begin(), ext.end(), Incidence{e[0], e[1], -1, -1});
    const auto y = std::lower_bound(out.edge.begin(), out.edge.end(), e);
    const bool on_exterior = x != ext.end() && x->lo == e[0] && x->hi == e[1];
    const bool on_metal =
        y != out.edge.end() && *y == e && out.edge_m[y - out.edge.begin()] >= 1;
    if ((h.m >= 3 || (h.m == 2 && !h.opposite)) && !on_exterior && !on_metal)
    {
      out.diel_edge.push_back(e);
      out.diel_class.push_back(h.m >= 3 ? kClassDiel : kClassDielUndecided);
      out.diel_m.push_back(static_cast<std::int8_t>(std::min(h.m, 127)));
    }
  }
}

}  // namespace

EdgeClassification ClassifyBoundaryTriangles(const BoundaryTriangles &triangles, double X,
                                             double R)
{
  const std::size_t n = triangles.attribute.size();
  if (triangles.xyz.size() != 9 * n || triangles.kind.size() != n ||
      triangles.material.size() != 2 * n)
  {
    throw std::invalid_argument(
        "ClassifyBoundaryTriangles: 9 coordinates, one kind and two "
        "materials a triangle");
  }
  const double tol = FilterTolerance(X, R);
  EdgeClassification out;
  std::vector<Point3> copy(3 * n);
  for (std::size_t i = 0; i < 3 * n; i++)
  {
    copy[i] = {triangles.xyz[3 * i], triangles.xyz[3 * i + 1], triangles.xyz[3 * i + 2]};
  }
  const std::vector<std::int64_t> welded = Weld(copy, tol, out.node);
  std::vector<WeldedTriangle> boundary, untagged;
  for (std::size_t t = 0; t < n; t++)
  {
    Triangle v = {welded[3 * t], welded[3 * t + 1], welded[3 * t + 2]};
    std::sort(v.begin(), v.end());
    if (v[0] == v[1] || v[1] == v[2])
    {
      out.degenerate_dropped++;
      continue;
    }
    const int a = triangles.material[2 * t], b = triangles.material[2 * t + 1];
    const WeldedTriangle w = {
        v, triangles.kind[t], triangles.attribute[t], {std::min(a, b), std::max(a, b)}};
    ((triangles.kind[t] & kKindUntagged) ? untagged : boundary).push_back(w);
  }
  MergeBoundaryTriangles(boundary, out);
  DropUntagged(untagged, boundary, out);
  ClassifyEdges(boundary, tol, out);
  ClassifyDielectricEdges(boundary, untagged, tol, out);
  return out;
}

PerimeterLengths EdgeLengths(const EdgeClassification &c)
{
  PerimeterLengths p;
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    const double L = Norm(Minus(c.node[c.edge[e][1]], c.node[c.edge[e][0]]));
    const std::int8_t k = c.edge_class[e];
    p.s += (k == kClassS) ? L : 0.0;
    p.p += (k == kClassP) ? L : 0.0;
    p.c += (k == kClassC) ? L : 0.0;
    p.w += (k == kClassW) ? L : 0.0;
    p.undecided += (k == kClassUndecided) ? L : 0.0;
    const bool metal = c.edge_m[e] >= 1;
    p.metal += (metal && k != kClassInterior && k != kClassNone) ? L : 0.0;
    p.unclassified += (metal && k == kClassNone) ? L : 0.0;
  }
  for (std::size_t e = 0; e < c.diel_edge.size(); e++)
  {
    const double L = Norm(Minus(c.node[c.diel_edge[e][1]], c.node[c.diel_edge[e][0]]));
    p.diel += (c.diel_class[e] == kClassDiel) ? L : 0.0;
    p.diel_undecided += (c.diel_class[e] == kClassDielUndecided) ? L : 0.0;
  }
  p.gamma = p.s + p.p;
  return p;
}

}  // namespace palace::identv2
