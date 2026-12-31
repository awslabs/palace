// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2geometry.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include "models/identificationv2kdtree.hpp"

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

// The 21 low bits of q spread to every third bit (bit i to bit 3 i).
std::uint64_t SpreadBits(std::uint64_t q)
{
  std::uint64_t x = q & 0x1fffffULL;
  x = (x | (x << 32)) & 0x1f00000000ffffULL;
  x = (x | (x << 16)) & 0x1f0000ff0000ffULL;
  x = (x | (x << 8)) & 0x100f00f00f00f00fULL;
  x = (x | (x << 4)) & 0x10c30c30c30c30c3ULL;
  x = (x | (x << 2)) & 0x1249249249249249ULL;
  return x;
}

// The nodes `ids` in the order of their Morton codes (each coordinate's offset from the
// box's lowest, in 21 bits of the box's widest span; ties by id): the search below visits
// the edges by their lower node in this order, so that edges searched one after another
// meet the same cells of the tree. The order alone: no position is changed or compared.
std::vector<std::int64_t> MortonOrder(const std::vector<Point3> &node,
                                      const std::vector<std::int64_t> &ids)
{
  Point3 lo = {0.0, 0.0, 0.0}, hi = lo;
  for (std::size_t i = 0; i < ids.size(); i++)
  {
    for (int k = 0; k < 3; k++)
    {
      const double x = node[static_cast<std::size_t>(ids[i])][k];
      lo[k] = (i == 0) ? x : std::min(lo[k], x);
      hi[k] = (i == 0) ? x : std::max(hi[k], x);
    }
  }
  const double span = std::max({hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]});
  const double scale = (span > 0.0) ? 2097151.0 / span : 0.0;
  std::vector<std::pair<std::uint64_t, std::int64_t>> key(ids.size());
  for (std::size_t i = 0; i < ids.size(); i++)
  {
    std::uint64_t code = 0;
    for (int k = 0; k < 3; k++)
    {
      const double s = (node[static_cast<std::size_t>(ids[i])][k] - lo[k]) * scale;
      const auto q = (s > 0.0) ? static_cast<std::uint64_t>(std::min(s, 2097151.0)) : 0;
      code |= SpreadBits(q) << k;
    }
    key[i] = {code, ids[i]};
  }
  std::sort(key.begin(), key.end());
  std::vector<std::int64_t> order(ids.size());
  for (std::size_t i = 0; i < key.size(); i++)
  {
    order[i] = key[i].second;
  }
  return order;
}

// THE SPLITS' SEARCH, the edges taken by their lower nodes in `order` (MortonOrder; every
// lower node of `inc` once): for each edge of `inc` (sorted: an edge's incidences
// consecutive, the edges of one lower node together) that holds a node inside, the index of
// its first incidence and its nodes inside in SplitSequence's order, by that index (first:
// where each lower node's incidences begin in `inc`, one more entry than the nodes). An
// edge's nodes inside are SplitSequence's of that edge alone (the tree and the test do not
// depend on the edges searched before it): the order changes no edge's answer.
std::vector<std::pair<std::size_t, std::vector<std::int64_t>>>
SearchedSplits(const std::vector<Point3> &node, const KdTree &tree,
               const std::vector<Incidence> &inc, const std::vector<std::size_t> &first,
               const std::vector<std::int64_t> &order, double tol)
{
  std::vector<std::pair<std::size_t, std::vector<std::int64_t>>> found;
  std::vector<std::pair<double, std::int64_t>> hit;
  std::vector<std::int64_t> seq;
  for (const std::int64_t v : order)
  {
    const std::size_t end = first[static_cast<std::size_t>(v) + 1];
    for (std::size_t i = first[static_cast<std::size_t>(v)], j = i; i < end; i = j)
    {
      while (j < end && inc[j].hi == inc[i].hi)
      {
        j++;
      }
      SplitSequence(node, tree, inc[i].lo, inc[i].hi, tol, hit, seq);
      if (seq.size() > 2)
      {
        found.emplace_back(i, std::vector<std::int64_t>(seq.begin() + 1, seq.end() - 1));
      }
    }
  }
  std::sort(found.begin(), found.end());
  return found;
}

// THE COMMON SUBDIVISION (design note 1.3 (d)): the edge incidences of the triangles after
// every edge is split at every node of the triangles strictly inside it, each sub-edge
// keeping its triangle's far node; sorted, so an edge's incidences are consecutive in C3's
// order.
// keep: the edges of this subdivision that hold a node inside, each with its nodes inside
// in SplitSequence's order, are kept there. kept: the triangles are a SUBSET of those of
// the subdivision that kept it (so are their corner nodes): the nodes inside one of their
// edges are then the kept ones of that edge that are corner nodes of the subset, in the
// kept order, and no tree is visited. A node lies inside an edge by one test of three
// positions whatever the triangles, and the tree's visit (padded by twice the test's
// distance) meets every node the test accepts: the splits are those of the subset's own
// search.
using SplitMemo = std::map<std::array<std::int64_t, 2>, std::vector<std::int64_t>>;

std::vector<Incidence> SubdividedIncidences(const std::vector<Point3> &node,
                                            const std::vector<Triangle> &tri, double tol,
                                            SplitMemo *keep = nullptr,
                                            const SplitMemo *kept = nullptr)
{
  // The incidences by their lower nodes (counted, placed, then each node's few sorted: the
  // order one sort of all gives) and the corner nodes, increasing.
  std::vector<std::size_t> first(node.size() + 1, 0);  // where a lower node's ones begin
  std::vector<std::uint8_t> corner(node.size(), 0);
  for (const Triangle &f : tri)
  {
    for (int c = 0; c < 3; c++)
    {
      first[static_cast<std::size_t>(std::min(f[c], f[(c + 1) % 3])) + 1]++;
      corner[static_cast<std::size_t>(f[c])] = 1;
    }
  }
  std::partial_sum(first.begin(), first.end(), first.begin());
  std::vector<Incidence> inc(first.back());
  std::vector<std::size_t> at(first.begin(), first.end() - 1);
  for (std::size_t t = 0; t < tri.size(); t++)
  {
    for (int c = 0; c < 3; c++)
    {
      const std::int64_t a = tri[t][c], b = tri[t][(c + 1) % 3];
      inc[at[static_cast<std::size_t>(std::min(a, b))]++] = {std::min(a, b), std::max(a, b),
                                                             tri[t][(c + 2) % 3],
                                                             static_cast<std::int64_t>(t)};
    }
  }
  std::vector<std::size_t>().swap(at);
  for (std::size_t v = 0; v < node.size(); v++)
  {
    std::sort(inc.begin() + first[v], inc.begin() + first[v + 1]);
  }
  std::vector<std::int64_t> candidate;
  for (std::size_t v = 0; v < node.size(); v++)
  {
    if (corner[v])
    {
      candidate.push_back(static_cast<std::int64_t>(v));
    }
  }
  std::vector<std::uint8_t>().swap(corner);
  std::vector<std::uint8_t> own;  // with kept: the subset's corner nodes
  if (kept)
  {
    own.assign(node.size(), 0);
    for (const std::int64_t v : candidate)
    {
      own[static_cast<std::size_t>(v)] = 1;
    }
    candidate.clear();
  }
  const std::vector<std::int64_t> order =
      kept ? std::vector<std::int64_t>{} : MortonOrder(node, candidate);
  const KdTree tree(node, std::move(candidate));
  const auto found = kept ? std::vector<std::pair<std::size_t, std::vector<std::int64_t>>>{}
                          : SearchedSplits(node, tree, inc, first, order, tol);
  std::size_t next = 0;  // the next edge of `found`
  // out: the incidences of the edges not split, inc's own (so in inc's order); split: the
  // sub-edges of the others; the two merged at the end in the order of a sort of both.
  std::vector<Incidence> out, split;
  out.reserve(inc.size());
  std::vector<std::int64_t> seq;
  for (std::size_t i = 0, j = 0; i < inc.size(); i = j)
  {
    while (j < inc.size() && inc[j].lo == inc[i].lo && inc[j].hi == inc[i].hi)
    {
      j++;
    }
    if (kept)
    {
      seq.assign(1, inc[i].lo);
      if (const auto at = kept->find({inc[i].lo, inc[i].hi}); at != kept->end())
      {
        for (const std::int64_t v : at->second)
        {
          if (own[static_cast<std::size_t>(v)])
          {
            seq.push_back(v);
          }
        }
      }
      seq.push_back(inc[i].hi);
    }
    else
    {
      seq.assign(1, inc[i].lo);
      if (next < found.size() && found[next].first == i)
      {
        seq.insert(seq.end(), found[next].second.begin(), found[next].second.end());
        next++;
      }
      seq.push_back(inc[i].hi);
      if (keep && seq.size() > 2)
      {
        (*keep)[{inc[i].lo, inc[i].hi}].assign(seq.begin() + 1, seq.end() - 1);
      }
    }
    if (seq.size() == 2)
    {
      out.insert(out.end(), inc.begin() + i, inc.begin() + j);
      continue;
    }
    for (std::size_t k = i; k < j; k++)
    {
      for (std::size_t s = 0; s + 1 < seq.size(); s++)
      {
        split.push_back({std::min(seq[s], seq[s + 1]), std::max(seq[s], seq[s + 1]),
                         inc[k].far, inc[k].tri});
      }
    }
  }
  // The merge from the back: the sorted sequence of both (equal incidences are alike).
  std::sort(split.begin(), split.end());
  std::size_t a = out.size(), b = split.size();
  out.resize(a + b);
  for (std::size_t w = a + b; b > 0;)
  {
    out[--w] = (a > 0 && split[b - 1] < out[a - 1]) ? out[--a] : split[--b];
  }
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
// order. THE FLAT TEST (OPPOSITE) by a physical angle (round 19i, R19I-R19, the measured
// form ref13f): |w . pn| <= max(tol, alpha_F |w|) with alpha_F = 2e-4 rad, so that flat
// faces turning by less than alpha_F are read flat whatever digits the mesh file holds; the
// same-half-plane test keeps tol.
constexpr double kFlatAngleRad = 2e-4;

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
    h.opposite = Dot(rep[1], h.n_metal) < 0.0 &&
                 std::abs(Dot(rep[1], pn)) <= std::max(tol, kFlatAngleRad * Norm(rep[1]));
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
// first; the dropped copies' attributes are kept per kept triangle (P3B-R31).
void MergeBoundaryTriangles(std::vector<WeldedTriangle> &tri, EdgeClassification &out)
{
  std::sort(tri.begin(), tri.end());
  std::size_t kept = 0;
  out.merged_attribute_offsets.clear();
  out.merged_attributes.clear();
  for (std::size_t i = 0; i < tri.size(); i++)
  {
    if (kept > 0 && tri[kept - 1].v == tri[i].v && tri[kept - 1].kind == tri[i].kind)
    {
      out.merged++;
      out.merged_different_attribute += (tri[i].attribute != tri[kept - 1].attribute);
      out.merged_attributes.push_back(tri[i].attribute);
      continue;
    }
    out.merged_attribute_offsets.push_back(
        static_cast<std::int64_t>(out.merged_attributes.size()));
    tri[kept++] = tri[i];
  }
  out.merged_attribute_offsets.push_back(
      static_cast<std::int64_t>(out.merged_attributes.size()));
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
std::int8_t EdgeClassOf(const HalfPlanes &h, bool truncation)
{
  switch (h.m)
  {
    case 0:
      return kClassNone;
    case 1:
      return truncation ? kClassC : kClassS;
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
// the metal attribute is the smallest attribute over the edge's metal incidences (C2,
// MINOR-2; not a conductor: P5-R1).
void ClassifyEdges(const std::vector<WeldedTriangle> &tri, double tol,
                   EdgeClassification &out, SplitMemo &split)
{
  std::vector<Triangle> v(tri.size());
  std::transform(tri.begin(), tri.end(), v.begin(),
                 [](const WeldedTriangle &t) { return t.v; });
  const std::vector<Incidence> inc = SubdividedIncidences(out.node, v, tol, &split);
  std::vector<Point3> w;
  out.edge_tri_offsets.assign(1, 0);
  for (std::size_t i = 0, j = 0; i < inc.size(); i = j)
  {
    j = EdgeEnd(inc, i);
    for (std::size_t k = i; k < j; k++)
    {
      out.edge_tri.push_back(inc[k].tri);
    }
    out.edge_tri_offsets.push_back(static_cast<std::int64_t>(out.edge_tri.size()));
    bool truncation = false;
    int lowest = -1, highest = -1;
    w.clear();
    for (std::size_t k = i; k < j; k++)
    {
      const WeldedTriangle &t = tri[inc[k].tri];
      if (!(t.kind & kKindMetal))
      {
        truncation |= (t.kind & kKindTruncation) != 0;
        continue;
      }
      w.push_back(FarPerpendicular(out.node, inc[k]));
      lowest = (w.size() == 1) ? t.attribute : std::min(lowest, t.attribute);
      highest = (w.size() == 1) ? t.attribute : std::max(highest, t.attribute);
    }
    const Point3 d = Unit(Minus(out.node[inc[i].hi], out.node[inc[i].lo]));
    const HalfPlanes h = CountHalfPlanes(w, d, tol);
    out.edge.push_back({inc[i].lo, inc[i].hi});
    out.edge_class.push_back(EdgeClassOf(h, truncation));
    out.edge_m.push_back(static_cast<std::int8_t>(std::min(h.m, 127)));
    out.metal_attribute.push_back(lowest);
    out.n_metal.push_back(h.n_metal);
    out.edge_attribute_differs += (lowest != highest);
    out.edge_truncation.push_back(truncation);
  }
  out.triangle = v;
  for (const WeldedTriangle &t : tri)
  {
    out.triangle_kind.push_back(t.kind);
    out.triangle_attribute.push_back(t.attribute);
  }
}

// THE DIELECTRIC FOLDS (design note 1.5; base 12's _dielectric_edges without smooth_folds,
// P2's): the interface triangles, the untagged faces left and the metal triangles (MINOR-1)
// on their own common subdivision; the exterior and the metal edges (m >= 1) removed.
void ClassifyDielectricEdges(const std::vector<WeldedTriangle> &boundary,
                             const std::vector<WeldedTriangle> &untagged, double tol,
                             EdgeClassification &out, const SplitMemo &split)
{
  constexpr std::uint8_t kinds = kKindMetal | kKindTruncation;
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
  out.surface_triangle = surface;
  // The exterior triangles are triangles of ClassifyEdges' subdivision (split); so are
  // the surface's when no untagged face joins them: their splits are read from it.
  const std::vector<Incidence> ext =
      SubdividedIncidences(out.node, exterior, tol, nullptr, &split);
  const std::vector<Incidence> inc = SubdividedIncidences(
      out.node, surface, tol, nullptr, untagged.empty() ? &split : nullptr);
  std::vector<Point3> w;
  out.surface_edge_tri_offsets.assign(1, 0);
  for (std::size_t i = 0, j = 0; i < inc.size(); i = j)
  {
    j = EdgeEnd(inc, i);
    w.clear();
    out.surface_edge.push_back({inc[i].lo, inc[i].hi});
    for (std::size_t k = i; k < j; k++)
    {
      w.push_back(FarPerpendicular(out.node, inc[k]));
      out.surface_edge_tri.push_back(inc[k].tri);
    }
    out.surface_edge_tri_offsets.push_back(
        static_cast<std::int64_t>(out.surface_edge_tri.size()));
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
  SplitMemo split;
  ClassifyEdges(boundary, tol, out, split);
  ClassifyDielectricEdges(boundary, untagged, tol, out, split);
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
