// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_KEPT_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_KEPT_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <vector>
#include "models/identificationv2conductors.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2p3btypes.hpp"

namespace palace::identv2
{

//
// WHAT THE ROOT KEEPS OF THE DEVICE AND THE ONE INDEX OVER IT (package P3b, design note
// sec. 6, 12.5, 12.6; rulings P3B-R1, R11, R31; wording W-c2-1): the layer of every kept
// triangle (S2's merged boundary triangles, P1's EdgeClassification.triangle), KeptIndex
// and the one box query MetalInBox. Root only; nothing calls it with the switch off.
//

// THE LAYER OF A KEPT TRIANGLE (note 6.1 (iii); P3B-R31 (2), W-c2-2): a triangle is ON
// LAYER L when the spread of its three z is within tau_id and every z lies within link of
// L's extent [least, largest plane]; on two layers, the LOWER index (a tie, counted); every
// other triangle -1, ON NO LAYER (tilted walls and flat faces off every layer). extent:
// the layers' extents in increasing order (P3's ProviderLayers.extent at the join, commit
// 7), tau_id = FilterTolerance(X, R), link = kLayerLinkUm, all in the classification's
// units.
struct KeptLayers
{
  std::vector<std::int32_t> layer;  // per kept triangle; -1 on no layer
  std::int64_t ties = 0;            // triangles within link of two layers' extents
};
KeptLayers KeptTriangleLayers(const EdgeClassification &classification,
                              std::span<const std::array<double, 2>> extent, double tau_id,
                              double link);
// The layer of ONE triangle by its z range [lo, hi] (KeptTriangleLayers' rule, also read
// for the wall faces of the stations): the lowest index L with hi - lo <= tau_id and [lo,
// hi] within link of L's extent, -1 for none; found (when given) the number of such L.
std::int32_t LayerOfZRange(double lo, double hi,
                           std::span<const std::array<double, 2>> extent, double tau_id,
                           double link, int *found = nullptr);

// LIST KeptDevice (note 6.1 (i), (iii), 12.6; decision 2494): per kept triangle its OUTER
// CLASS (an outer face is a one-sided kept triangle, S2's truncation bit, that is not
// chain metal: an exterior face CONDUCTOR, any other by its attribute's word through
// ReadOuterClasses, OPEN where the map holds none; every other triangle NONE) and its
// layer (KeptTriangleLayers).
KeptDevice BuildKeptDevice(const EdgeClassification &classification,
                           const DeviceMetal &metal,
                           const std::map<int, std::uint8_t> &outer_class,
                           std::vector<std::int32_t> layer);

// THE ONE INDEX, KeptIndex (note 12.5; P3B-R11, P5-R18 = P6-R23): a static bounding-box
// tree over EVERY kept triangle (metal, interface, truncation), built once on the root
// after S2 by S1's rule (median split of the centroids on their widest axis, ties by the
// triangle id; leaves of at most 8 triangles), each cell holding the union box of its
// triangles; the triangle -> sub-edge CSR (the inverse of P1's edge_tri, each row
// increasing); per sub-edge the chain and the kept segment k (from the chain's kept node 0)
// whose raw pieces hold it, -1 for none. It reads the classification, the device's metal
// and the layers in place: they outlive it.
struct KeptIndex
{
  struct Cell
  {
    Point3 lo, hi;
    std::size_t begin, end, left = 0, right = 0;  // children: 0 = a leaf
  };
  const EdgeClassification *classification = nullptr;
  const DeviceMetal *metal = nullptr;
  const std::vector<std::int32_t> *layer = nullptr;
  std::vector<std::int64_t> tri_sub_off, tri_sub;
  std::vector<std::int32_t> sub_chain, sub_seg;
  std::vector<Cell> cell;
  std::vector<std::int64_t> id;  // the triangles in the cells' order
  // THE METAL BY LAYER, apart from the tree above: one tree per layer over that layer's
  // metal triangles (metal_kind set), built by the same rule, in cells and ids of its own:
  // metal_cell and metal_id hold the layers' trees one after another (each metal triangle
  // once), metal_layer the layers in increasing order, metal_root[i] the root cell in
  // metal_cell of metal_layer[i]'s tree.
  std::vector<Cell> metal_cell;
  std::vector<std::int64_t> metal_id;
  std::vector<std::int32_t> metal_layer;
  std::vector<std::size_t> metal_root;
  // Calls f(triangle) for every triangle of every leaf whose box meets the closed box, in
  // the tree whose root cell is root (0: the tree over every kept triangle).
  template <typename F>
  void Visit(const Point3 &lo, const Point3 &hi, F &&f, std::size_t root = 0) const;
  // The same in layer metal_layer[i]'s metal tree.
  template <typename F>
  void VisitMetal(std::size_t i, const Point3 &lo, const Point3 &hi, F &&f) const;
};

KeptIndex BuildKeptIndex(const EdgeClassification &classification, const ChainSet &chains,
                         const DeviceMetal &metal, const std::vector<std::int32_t> &layer);

// THE BOX QUERY, LIST MetalInBox (note 12.5): the chain-metal and exterior triangles on the
// query's layers whose plan projection meets the closed plan box (an exact 2D separating-
// axis test, contraction off), with their conductors, sorted by triangle id; their metal
// sub-edges whose plan projection meets the box, with their conductors, sorted by sub-edge
// id; the kept segments holding those sub-edges, sorted by (chain, k). Every list is in an
// order of positions, the same for every rank count.
MetalInBox QueryMetalInBox(const KeptIndex &index, const MetalInBoxQuery &query);

// THE BOX QUERY's PLAN TEST (the one definition; package P5's stage calls it too, P5-R33):
// whether the convex hull of the n plan points p (a triangle's projection or a segment)
// meets the closed plan box of box, by the separating-axis test.
bool PlanMeetsBox(const std::array<double, 2> *p, int n, const MetalInBoxQuery &box);

// AN OUTER FACE NEAR A POINT (P3B-R56; erratum E17): whether a kept triangle of outer class
// cls (KeptDevice.outer_class) meets the cube of half-side a about X, read as its plan
// projection meeting the plan square (the box query's test) and its z range [z - a, z + a].
bool OuterFaceNear(const KeptIndex &index, const KeptDevice &device, const Point3 &X,
                   double a, std::uint8_t cls);

// THE ONE TRAVERSAL of the index's trees (the tree over every kept triangle and each
// layer's metal tree alike, given its cells and ids): f(triangle) for every triangle of
// every leaf whose box meets the closed box, from the root cell.
template <typename F>
void VisitCells(const std::vector<KeptIndex::Cell> &cell,
                const std::vector<std::int64_t> &id, std::size_t root, const Point3 &lo,
                const Point3 &hi, F &&f)
{
  std::array<std::size_t, 256> stack;
  std::size_t depth = 0;
  if (!cell.empty())
  {
    stack[depth++] = root;
  }
  while (depth > 0)
  {
    const KeptIndex::Cell &c = cell[stack[--depth]];
    if (c.lo[0] > hi[0] || c.hi[0] < lo[0] || c.lo[1] > hi[1] || c.hi[1] < lo[1] ||
        c.lo[2] > hi[2] || c.hi[2] < lo[2])
    {
      continue;
    }
    if (c.left == 0)
    {
      for (std::size_t i = c.begin; i < c.end; i++)
      {
        f(id[i]);
      }
      continue;
    }
    stack[depth++] = c.left;
    stack[depth++] = c.right;
  }
}

template <typename F>
void KeptIndex::Visit(const Point3 &lo, const Point3 &hi, F &&f, std::size_t root) const
{
  VisitCells(cell, id, root, lo, hi, f);
}

template <typename F>
void KeptIndex::VisitMetal(std::size_t i, const Point3 &lo, const Point3 &hi, F &&f) const
{
  VisitCells(metal_cell, metal_id, metal_root[i], lo, hi, f);
}

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_KEPT_HPP
