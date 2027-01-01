// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2kept.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace palace::identv2
{

namespace
{

using Plan = std::array<double, 2>;

}  // namespace

// Whether the convex hull of the n plan points p (a triangle's projection, possibly flat,
// or a segment) meets the closed box [x0, x1] x [y0, y1]: the separating-axis test over the
// box's two axes and the normal of every edge of the hull's points (a zero edge has none).
bool PlanMeetsBox(const Plan *p, int n, const MetalInBoxQuery &box)
{
  const std::array<double, 2> lo = {box.x0, box.y0}, hi = {box.x1, box.y1};
  for (int k = 0; k < 2; k++)
  {
    double a = p[0][k], b = p[0][k];
    for (int i = 1; i < n; i++)
    {
      a = std::min(a, p[i][k]);
      b = std::max(b, p[i][k]);
    }
    if (b < lo[k] || a > hi[k])
    {
      return false;
    }
  }
  const std::array<Plan, 4> corner = {Plan{lo[0], lo[1]}, Plan{hi[0], lo[1]},
                                      Plan{hi[0], hi[1]}, Plan{lo[0], hi[1]}};
  for (int i = 0; i < (n == 2 ? 1 : n); i++)
  {
    const Plan &a = p[i], &b = p[(i + 1) % n];
    const double nx = a[1] - b[1], ny = b[0] - a[0];
    if (nx == 0.0 && ny == 0.0)
    {
      continue;
    }
    double pmin = nx * p[0][0] + ny * p[0][1], pmax = pmin;
    for (int j = 1; j < n; j++)
    {
      const double v = nx * p[j][0] + ny * p[j][1];
      pmin = std::min(pmin, v);
      pmax = std::max(pmax, v);
    }
    double bmin = nx * corner[0][0] + ny * corner[0][1], bmax = bmin;
    for (int j = 1; j < 4; j++)
    {
      const double v = nx * corner[j][0] + ny * corner[j][1];
      bmin = std::min(bmin, v);
      bmax = std::max(bmax, v);
    }
    if (pmax < bmin || pmin > bmax)
    {
      return false;
    }
  }
  return true;
}

namespace
{

// One cell of the index over id[begin, end) (S1's rule, as KdTree::Build): a leaf of at
// most 8 triangles holds their union box; a larger cell splits at the median of the
// centroids on the widest axis of their box (ties: x, then y; equal centroids by id) and
// holds the union of its children's boxes.
std::size_t BuildCell(KeptIndex &index, const std::vector<Point3> &centroid,
                      std::size_t begin, std::size_t end)
{
  const std::size_t c = index.cell.size();
  index.cell.push_back({{}, {}, begin, end});
  if (end - begin <= 8)
  {
    const auto &cl = *index.classification;
    Point3 lo = cl.node[cl.triangle[index.id[begin]][0]], hi = lo;
    for (std::size_t i = begin; i < end; i++)
    {
      for (const std::int64_t v : cl.triangle[index.id[i]])
      {
        for (int k = 0; k < 3; k++)
        {
          lo[k] = std::min(lo[k], cl.node[v][k]);
          hi[k] = std::max(hi[k], cl.node[v][k]);
        }
      }
    }
    index.cell[c].lo = lo;
    index.cell[c].hi = hi;
    return c;
  }
  Point3 lo = centroid[index.id[begin]], hi = lo;
  for (std::size_t i = begin; i < end; i++)
  {
    for (int k = 0; k < 3; k++)
    {
      lo[k] = std::min(lo[k], centroid[index.id[i]][k]);
      hi[k] = std::max(hi[k], centroid[index.id[i]][k]);
    }
  }
  const Point3 span = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]};
  const int axis =
      (span[0] >= span[1] && span[0] >= span[2]) ? 0 : (span[1] >= span[2] ? 1 : 2);
  const std::size_t mid = begin + (end - begin) / 2;
  std::nth_element(
      index.id.begin() + begin, index.id.begin() + mid, index.id.begin() + end,
      [&](std::int64_t a, std::int64_t b)
      { return std::pair(centroid[a][axis], a) < std::pair(centroid[b][axis], b); });
  const std::size_t left = BuildCell(index, centroid, begin, mid);
  const std::size_t right = BuildCell(index, centroid, mid, end);
  KeptIndex::Cell &cell = index.cell[c];
  cell.left = left;
  cell.right = right;
  for (int k = 0; k < 3; k++)
  {
    cell.lo[k] = std::min(index.cell[left].lo[k], index.cell[right].lo[k]);
    cell.hi[k] = std::max(index.cell[left].hi[k], index.cell[right].hi[k]);
  }
  return c;
}

}  // namespace

std::int32_t LayerOfZRange(double lo, double hi,
                           std::span<const std::array<double, 2>> extent, double tau_id,
                           double link, int *found)
{
  std::int32_t layer = -1;
  int n = 0;
  for (std::size_t k = 0; hi - lo <= tau_id && k < extent.size(); k++)
  {
    if (lo >= extent[k][0] - link && hi <= extent[k][1] + link && n++ == 0)
    {
      layer = static_cast<std::int32_t>(k);
    }
  }
  if (found)
  {
    *found = n;
  }
  return layer;
}

KeptLayers KeptTriangleLayers(const EdgeClassification &classification,
                              std::span<const std::array<double, 2>> extent, double tau_id,
                              double link)
{
  KeptLayers out;
  out.layer.assign(classification.triangle.size(), -1);
  for (std::size_t t = 0; t < classification.triangle.size(); t++)
  {
    const auto &v = classification.triangle[t];
    const double z0 = classification.node[v[0]][2], z1 = classification.node[v[1]][2],
                 z2 = classification.node[v[2]][2];
    const double lo = std::min({z0, z1, z2}), hi = std::max({z0, z1, z2});
    int found = 0;
    out.layer[t] = LayerOfZRange(lo, hi, extent, tau_id, link, &found);
    out.ties += (found > 1);
  }
  return out;
}

KeptDevice BuildKeptDevice(const EdgeClassification &classification,
                           const DeviceMetal &metal,
                           const std::map<int, std::uint8_t> &outer_class,
                           std::vector<std::int32_t> layer)
{
  KeptDevice out;
  out.outer_class.assign(classification.triangle.size(), kOuterNone);
  for (std::size_t t = 0; t < classification.triangle.size(); t++)
  {
    const bool one_sided = (classification.triangle_kind[t] & kKindTruncation) != 0;
    if (!one_sided || (metal.metal_kind[t] && !metal.exterior[t]))
    {
      continue;  // not an outer face: two-sided, or chain metal (a hole-bump's walls)
    }
    const auto c = outer_class.find(classification.triangle_attribute[t]);
    out.outer_class[t] = metal.exterior[t]          ? kOuterConductor
                         : (c == outer_class.end()) ? kOuterOpen
                                                    : c->second;
  }
  out.layer = std::move(layer);
  return out;
}

KeptIndex BuildKeptIndex(const EdgeClassification &classification, const ChainSet &chains,
                         const DeviceMetal &metal, const std::vector<std::int32_t> &layer)
{
  const std::size_t nt = classification.triangle.size(), ne = classification.edge.size();
  if (classification.edge_tri_offsets.size() != ne + 1 || metal.metal_kind.size() != nt ||
      layer.size() != nt || metal.conductors.conductor_of_triangle.size() != nt ||
      metal.conductors.conductor_of_subedge.size() != ne)
  {
    throw std::invalid_argument("identification v2: KeptIndex: the classification, the "
                                "device's metal and the layers differ in size");
  }
  KeptIndex index;
  index.classification = &classification;
  index.metal = &metal;
  index.layer = &layer;
  // The triangle -> sub-edge CSR, each row increasing (sub-edges visited in order).
  index.tri_sub_off.assign(nt + 1, 0);
  for (const std::int64_t t : classification.edge_tri)
  {
    index.tri_sub_off[t + 1]++;
  }
  std::partial_sum(index.tri_sub_off.begin(), index.tri_sub_off.end(),
                   index.tri_sub_off.begin());
  index.tri_sub.resize(index.tri_sub_off.back());
  std::vector<std::int64_t> fill(index.tri_sub_off.begin(), index.tri_sub_off.end() - 1);
  for (std::size_t e = 0; e < ne; e++)
  {
    for (std::int64_t j = classification.edge_tri_offsets[e];
         j < classification.edge_tri_offsets[e + 1]; j++)
    {
      index.tri_sub[fill[classification.edge_tri[j]]++] = static_cast<std::int64_t>(e);
    }
  }
  // Per sub-edge the kept segment of the chain whose raw piece it is: segment k runs from
  // kept node k to kept node k + 1 (a loop's last one wraps to kept node 0).
  index.sub_chain.assign(ne, -1);
  index.sub_seg.assign(ne, -1);
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    const EdgeChain &chain = chains.chains[c];
    for (std::size_t p = 0; p < chain.piece.size(); p++)
    {
      const auto at = std::upper_bound(chain.kept.begin(), chain.kept.end(), p);
      const std::size_t k = (at == chain.kept.begin()) ? chain.kept.size() - 1
                                                       : (at - chain.kept.begin()) - 1;
      index.sub_chain[chain.piece[p]] = static_cast<std::int32_t>(c);
      index.sub_seg[chain.piece[p]] = static_cast<std::int32_t>(k);
    }
  }
  // The tree over every kept triangle by its centroid (x, then y, then z, each the sum of
  // the three corners in order over 3).
  std::vector<Point3> centroid(nt);
  for (std::size_t t = 0; t < nt; t++)
  {
    const auto &v = classification.triangle[t];
    for (int k = 0; k < 3; k++)
    {
      centroid[t][k] = (classification.node[v[0]][k] + classification.node[v[1]][k] +
                        classification.node[v[2]][k]) /
                       3.0;
    }
  }
  index.id.resize(nt);
  std::iota(index.id.begin(), index.id.end(), std::int64_t{0});
  if (nt > 0)
  {
    index.cell.reserve(2 * (nt / 4 + 1));
    BuildCell(index, centroid, 0, nt);
  }
  // The metal by layer: each layer's metal triangles (increasing id within a layer) and
  // their tree by the same rule, built in an index of their own whose cells and ids become
  // metal_cell and metal_id (a tree of n holds at most 2 (n / 4 + 1) cells: its leaves hold
  // 4 to 8).
  KeptIndex by_layer;
  by_layer.classification = &classification;
  for (std::size_t t = 0; t < nt; t++)
  {
    if (metal.metal_kind[t])
    {
      by_layer.id.push_back(static_cast<std::int64_t>(t));
    }
  }
  std::vector<std::int64_t> &ids = by_layer.id;
  std::stable_sort(ids.begin(), ids.end(),
                   [&](std::int64_t a, std::int64_t b) { return layer[a] < layer[b]; });
  std::size_t layers = 0;
  for (std::size_t i = 0; i < ids.size(); i++)
  {
    layers += (i == 0 || layer[ids[i]] != layer[ids[i - 1]]) ? 1 : 0;
  }
  by_layer.cell.reserve(2 * (ids.size() / 4 + layers));
  for (std::size_t i = 0; i < ids.size();)
  {
    const std::int32_t l = layer[ids[i]];
    const std::size_t begin = i;
    while (i < ids.size() && layer[ids[i]] == l)
    {
      i++;
    }
    index.metal_layer.push_back(l);
    index.metal_root.push_back(BuildCell(by_layer, centroid, begin, i));
  }
  index.metal_cell = std::move(by_layer.cell);
  index.metal_id = std::move(by_layer.id);
  return index;
}

MetalInBox QueryMetalInBox(const KeptIndex &index, const MetalInBoxQuery &query)
{
  if (!(query.x0 <= query.x1 && query.y0 <= query.y1))
  {
    throw std::invalid_argument("identification v2: MetalInBox: the plan box needs x0 <= "
                                "x1 and y0 <= y1");
  }
  const auto &cl = *index.classification;
  const auto &metal = *index.metal;
  std::vector<std::int32_t> layers = query.layers;
  std::sort(layers.begin(), layers.end());
  layers.erase(std::unique(layers.begin(), layers.end()), layers.end());
  const auto Plan2 = [&](std::int64_t v) { return Plan{cl.node[v][0], cl.node[v][1]}; };
  const double inf = std::numeric_limits<double>::infinity();
  MetalInBox out;
  // Each query layer's metal tree (metal_kind set and the layer by construction), so that
  // the plan test alone keeps a triangle; the set is the same as the whole tree's, sorted.
  for (const std::int32_t l : layers)
  {
    const auto at = std::lower_bound(index.metal_layer.begin(), index.metal_layer.end(), l);
    if (at == index.metal_layer.end() || *at != l)
    {
      continue;  // no metal on the layer
    }
    index.VisitMetal(static_cast<std::size_t>(at - index.metal_layer.begin()),
                     {query.x0, query.y0, -inf}, {query.x1, query.y1, inf},
                     [&](std::int64_t t)
                     {
                       const auto &v = cl.triangle[t];
                       const std::array<Plan, 3> p = {Plan2(v[0]), Plan2(v[1]),
                                                      Plan2(v[2])};
                       if (PlanMeetsBox(p.data(), 3, query))
                       {
                         out.triangle.push_back(t);
                       }
                     });
  }
  std::sort(out.triangle.begin(), out.triangle.end());
  for (const std::int64_t t : out.triangle)
  {
    out.conductor.push_back(metal.conductors.conductor_of_triangle[t]);
    for (std::int64_t j = index.tri_sub_off[t]; j < index.tri_sub_off[t + 1]; j++)
    {
      const std::int64_t e = index.tri_sub[j];
      const std::array<Plan, 2> p = {Plan2(cl.edge[e][0]), Plan2(cl.edge[e][1])};
      if (metal.conductors.conductor_of_subedge[e] >= 0 && PlanMeetsBox(p.data(), 2, query))
      {
        out.subedge.push_back(e);
      }
    }
  }
  std::sort(out.subedge.begin(), out.subedge.end());
  out.subedge.erase(std::unique(out.subedge.begin(), out.subedge.end()), out.subedge.end());
  std::vector<std::pair<std::int32_t, std::int32_t>> seg;
  for (const std::int64_t e : out.subedge)
  {
    out.subedge_conductor.push_back(metal.conductors.conductor_of_subedge[e]);
    if (index.sub_chain[e] >= 0)
    {
      seg.emplace_back(index.sub_chain[e], index.sub_seg[e]);
    }
  }
  std::sort(seg.begin(), seg.end());
  seg.erase(std::unique(seg.begin(), seg.end()), seg.end());
  for (const auto &[chain, k] : seg)
  {
    out.kept_chain.push_back(chain);
    out.kept_seg.push_back(k);
  }
  return out;
}

bool OuterFaceNear(const KeptIndex &index, const KeptDevice &device, const Point3 &X,
                   double a, std::uint8_t cls)
{
  const auto &cl = *index.classification;
  const MetalInBoxQuery q{X[0] - a, X[0] + a, X[1] - a, X[1] + a, {}};
  bool found = false;
  index.Visit({q.x0, q.y0, X[2] - a}, {q.x1, q.y1, X[2] + a},
              [&](std::int64_t t)
              {
                if (found || device.outer_class[t] != cls)
                {
                  return;
                }
                const auto &v = cl.triangle[t];
                const std::array<Plan, 3> p = {Plan{cl.node[v[0]][0], cl.node[v[0]][1]},
                                               Plan{cl.node[v[1]][0], cl.node[v[1]][1]},
                                               Plan{cl.node[v[2]][0], cl.node[v[2]][1]}};
                const double z0 = cl.node[v[0]][2], z1 = cl.node[v[1]][2],
                             z2 = cl.node[v[2]][2];
                found = std::min({z0, z1, z2}) <= X[2] + a &&
                        X[2] - a <= std::max({z0, z1, z2}) && PlanMeetsBox(p.data(), 3, q);
              });
  return found;
}

}  // namespace palace::identv2
