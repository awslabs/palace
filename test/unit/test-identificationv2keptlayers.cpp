// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2kept.hpp"

namespace palace::identv2
{

namespace
{

// A HAND-MADE KEPT SET: an n x n grid of unit squares on each of three planes (z = 0, 0.5,
// 1), two triangles a square; each triangle's layer (-1, 0, 1 or 3: layer 2 holds none),
// metal kind and conductor drawn from the seed; every triangle edge a sub-edge with its
// triangles (a metal sub-edge's conductor drawn); one chain over the first plane's first
// row of edges, a kept node at every third piece.
struct KeptSet
{
  EdgeClassification ec;
  ChainSet chains;
  DeviceMetal metal;
  std::vector<std::int32_t> layer;
};

KeptSet MakeKeptSet(int n, unsigned seed, double metal_share = 0.6, bool with_edges = true)
{
  KeptSet s;
  std::mt19937 gen(seed);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const auto node = [&](int p, int i, int j)
  { return static_cast<std::int64_t>((p * (n + 1) + j) * (n + 1) + i); };
  for (int p = 0; p < 3; p++)
  {
    for (int j = 0; j <= n; j++)
    {
      for (int i = 0; i <= n; i++)
      {
        s.ec.node.push_back({double(i), double(j), 0.5 * p});
      }
    }
  }
  const std::array<std::int32_t, 4> layers = {-1, 0, 1, 3};
  for (int p = 0; p < 3; p++)
  {
    for (int j = 0; j < n; j++)
    {
      for (int i = 0; i < n; i++)
      {
        const auto a = node(p, i, j), b = node(p, i + 1, j), c = node(p, i + 1, j + 1),
                   d = node(p, i, j + 1);
        const std::array<std::array<std::int64_t, 3>, 2> two = {{{a, b, c}, {a, c, d}}};
        for (const auto &t : two)
        {
          s.ec.triangle.push_back(t);
          s.layer.push_back(layers[static_cast<std::size_t>(u(gen) * 4.0) % 4]);
          s.metal.metal_kind.push_back(u(gen) < metal_share ? 1 : 0);
          s.metal.conductors.conductor_of_triangle.push_back(
              static_cast<std::int32_t>(u(gen) * 5.0));
        }
      }
    }
  }
  std::map<std::pair<std::int64_t, std::int64_t>, std::vector<std::int64_t>> edges;
  for (std::size_t t = 0; with_edges && t < s.ec.triangle.size(); t++)
  {
    const auto &v = s.ec.triangle[t];
    for (int k = 0; k < 3; k++)
    {
      edges[std::minmax(v[k], v[(k + 1) % 3])].push_back(static_cast<std::int64_t>(t));
    }
  }
  std::map<std::pair<std::int64_t, std::int64_t>, std::int64_t> edge_id;
  s.ec.edge_tri_offsets.push_back(0);
  for (const auto &[e, tris] : edges)
  {
    edge_id[e] = static_cast<std::int64_t>(s.ec.edge.size());
    s.ec.edge.push_back({e.first, e.second});
    s.ec.edge_tri.insert(s.ec.edge_tri.end(), tris.begin(), tris.end());
    s.ec.edge_tri_offsets.push_back(static_cast<std::int64_t>(s.ec.edge_tri.size()));
    const bool metal = std::any_of(tris.begin(), tris.end(), [&](std::int64_t t)
                                   { return s.metal.metal_kind[t] != 0; });
    s.metal.conductors.conductor_of_subedge.push_back(
        (metal && u(gen) < 0.7) ? static_cast<std::int32_t>(u(gen) * 5.0) : -1);
  }
  EdgeChain chain;
  for (int i = 0; with_edges && i < n; i++)
  {
    chain.node.push_back(node(0, i, 0));
    chain.piece.push_back(edge_id.at(std::minmax(node(0, i, 0), node(0, i + 1, 0))));
    if (i % 3 == 0)
    {
      chain.kept.push_back(static_cast<std::size_t>(i));
    }
  }
  chain.node.push_back(node(0, n, 0));
  if (with_edges && n > 0)
  {
    s.chains.chains.push_back(chain);
  }
  return s;
}

using Plan2 = std::array<double, 2>;

// THE WHOLE TREE'S VISIT WITH ITS OWN TEST (the query as it was before the layer trees,
// kept here as the reference): every kept triangle of the leaves meeting the box, then
// metal kind, layer and plan; the same sort and derived lists.
MetalInBox WholeTreeQuery(const KeptIndex &index, const MetalInBoxQuery &query)
{
  const auto &cl = *index.classification;
  const auto &metal = *index.metal;
  std::vector<std::int32_t> layers = query.layers;
  std::sort(layers.begin(), layers.end());
  const auto P = [&](std::int64_t v) { return Plan2{cl.node[v][0], cl.node[v][1]}; };
  const double inf = std::numeric_limits<double>::infinity();
  MetalInBox out;
  index.Visit({query.x0, query.y0, -inf}, {query.x1, query.y1, inf},
              [&](std::int64_t t)
              {
                const auto &v = cl.triangle[t];
                const std::array<Plan2, 3> p = {P(v[0]), P(v[1]), P(v[2])};
                if (metal.metal_kind[t] &&
                    std::binary_search(layers.begin(), layers.end(), (*index.layer)[t]) &&
                    PlanMeetsBox(p.data(), 3, query))
                {
                  out.triangle.push_back(t);
                }
              });
  std::sort(out.triangle.begin(), out.triangle.end());
  for (const std::int64_t t : out.triangle)
  {
    out.conductor.push_back(metal.conductors.conductor_of_triangle[t]);
    for (std::int64_t j = index.tri_sub_off[t]; j < index.tri_sub_off[t + 1]; j++)
    {
      const std::int64_t e = index.tri_sub[j];
      const std::array<Plan2, 2> p = {P(cl.edge[e][0]), P(cl.edge[e][1])};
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

// THE BRUTE FORCE on the set itself: the metal triangles of the query's layers whose plan
// projection meets the box, in id order (the sub-edges and segments then as the query's).
std::vector<std::int64_t> BruteTriangles(const KeptSet &s, const MetalInBoxQuery &q)
{
  std::vector<std::int64_t> out;
  for (std::size_t t = 0; t < s.ec.triangle.size(); t++)
  {
    const auto &v = s.ec.triangle[t];
    const std::array<Plan2, 3> p = {Plan2{s.ec.node[v[0]][0], s.ec.node[v[0]][1]},
                                    Plan2{s.ec.node[v[1]][0], s.ec.node[v[1]][1]},
                                    Plan2{s.ec.node[v[2]][0], s.ec.node[v[2]][1]}};
    if (s.metal.metal_kind[t] &&
        std::find(q.layers.begin(), q.layers.end(), s.layer[t]) != q.layers.end() &&
        PlanMeetsBox(p.data(), 3, q))
    {
      out.push_back(static_cast<std::int64_t>(t));
    }
  }
  return out;
}

// Every list of the answer equal; the count of queries whose answers differ.
bool Same(const MetalInBox &a, const MetalInBox &b)
{
  return a.triangle == b.triangle && a.conductor == b.conductor && a.subedge == b.subedge &&
         a.subedge_conductor == b.subedge_conductor && a.kept_chain == b.kept_chain &&
         a.kept_seg == b.kept_seg;
}

MetalInBoxQuery RandomQuery(std::mt19937 &gen, int n, double max_side)
{
  static const std::vector<std::vector<std::int32_t>> kLayerSets = {
      {}, {0}, {1}, {0, 1}, {1, 0, 1}, {2}, {-1}, {3}, {0, 2, 3}, {3, 2, 1, 0, -1}};
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const auto at = [&](double lo, double hi)  // half the corners on the grid's lines
  {
    return (u(gen) < 0.5) ? std::round(lo + u(gen) * (hi - lo)) : lo + u(gen) * (hi - lo);
  };
  MetalInBoxQuery q;
  q.x0 = at(-1.5, n + 1.5);
  q.y0 = at(-1.5, n + 1.5);
  q.x1 = (u(gen) < 0.1) ? q.x0 : q.x0 + at(0.0, max_side);  // a box of no width too
  q.y1 = (u(gen) < 0.1) ? q.y0 : q.y0 + at(0.0, max_side);
  q.layers =
      kLayerSets[static_cast<std::size_t>(u(gen) * kLayerSets.size()) % kLayerSets.size()];
  return q;
}

}  // namespace

TEST_CASE("IdentificationV2 kept layers: each layer's tree holds that layer's metal",
          "[identificationv2][Serial]")
{
  const KeptSet s = MakeKeptSet(9, 11);
  const KeptIndex index = BuildKeptIndex(s.ec, s.chains, s.metal, s.layer);
  const std::size_t nt = s.ec.triangle.size();
  std::map<std::int32_t, std::vector<std::int64_t>> metal;
  for (std::size_t t = 0; t < nt; t++)
  {
    if (s.metal.metal_kind[t])
    {
      metal[s.layer[t]].push_back(static_cast<std::int64_t>(t));
    }
  }
  std::vector<std::int32_t> layers;
  for (const auto &[l, ids] : metal)
  {
    layers.push_back(l);
  }
  REQUIRE(index.metal_layer == layers);  // increasing; layer 2 holds no metal: no tree
  REQUIRE(index.metal_root.size() == layers.size());
  REQUIRE(index.id.size() == nt);  // the index's own vectors: the one tree
  std::vector<std::int64_t> whole(index.id.begin(), index.id.end());
  std::sort(whole.begin(), whole.end());
  for (std::size_t t = 0; t < nt; t++)
  {
    CHECK(whole[t] == static_cast<std::int64_t>(t));  // the whole tree: every triangle once
  }
  std::vector<int> leaf_of(nt, 0);  // each metal triangle in one leaf of the layer trees
  for (const auto &cell : index.metal_cell)
  {
    for (std::size_t i = cell.begin; i < cell.end && cell.left == 0; i++)
    {
      leaf_of[index.metal_id[i]]++;
    }
  }
  const double inf = std::numeric_limits<double>::infinity();
  std::size_t held = 0;
  for (std::size_t i = 0; i < layers.size(); i++)
  {
    std::vector<std::int64_t> got;
    index.VisitMetal(i, {-inf, -inf, -inf}, {inf, inf, inf},
                     [&](std::int64_t t) { got.push_back(t); });
    std::sort(got.begin(), got.end());
    CHECK(got == metal.at(layers[i]));
    held += got.size();
    for (const std::int64_t t : got)
    {
      CHECK(leaf_of[t] == 1);
    }
  }
  CHECK(index.metal_id.size() == held);
}

TEST_CASE("IdentificationV2 kept layers: MetalInBox against the brute force and the whole "
          "tree's visit",
          "[identificationv2][Serial]")
{
  for (const unsigned seed : {1u, 2u, 3u, 4u})
  {
    const int n = 10;
    const KeptSet s = MakeKeptSet(n, seed);
    const KeptIndex index = BuildKeptIndex(s.ec, s.chains, s.metal, s.layer);
    std::mt19937 gen(100 + seed);
    int differ = 0, brute_differ = 0, nonempty = 0, with_segments = 0;
    for (int k = 0; k < 1500; k++)
    {
      const MetalInBoxQuery q = RandomQuery(gen, n, 4.0);
      const MetalInBox a = QueryMetalInBox(index, q), b = WholeTreeQuery(index, q);
      differ += Same(a, b) ? 0 : 1;
      brute_differ += (a.triangle == BruteTriangles(s, q)) ? 0 : 1;
      nonempty += a.triangle.empty() ? 0 : 1;
      with_segments += a.kept_seg.empty() ? 0 : 1;
    }
    CHECK(differ == 0);
    CHECK(brute_differ == 0);
    CHECK(nonempty > 300);      // the cases reach answers
    CHECK(with_segments > 10);  // and kept segments
  }
}

TEST_CASE("IdentificationV2 kept layers: no triangle, and triangles without metal",
          "[identificationv2][Serial]")
{
  const KeptSet none = MakeKeptSet(0, 5), bare = MakeKeptSet(6, 5, 0.0);
  for (const KeptSet *s : {&none, &bare})
  {
    const KeptIndex index = BuildKeptIndex(s->ec, s->chains, s->metal, s->layer);
    CHECK(index.metal_layer.empty());
    CHECK(index.metal_root.empty());
    CHECK(index.metal_cell.empty());
    CHECK(index.metal_id.empty());
    MetalInBoxQuery q{-10.0, 10.0, -10.0, 10.0, {-1, 0, 1, 2, 3}};
    const MetalInBox a = QueryMetalInBox(index, q);
    CHECK(a.triangle.empty());
    CHECK(Same(a, WholeTreeQuery(index, q)));
  }
}

TEST_CASE("IdentificationV2 kept layers: at the scale of a chip's kept set",
          "[identificationv2][Serial]")
{
  // About 1 M kept triangles (a chip's 3.69 M in kind: three planes, metal on two layers
  // and off them) and 100,000 queries: every answer the whole tree's.
  const int n = 408;
  const KeptSet s = MakeKeptSet(n, 21, 0.55, false);
  const auto t0 = std::chrono::steady_clock::now();
  const KeptIndex index = BuildKeptIndex(s.ec, s.chains, s.metal, s.layer);
  const auto t1 = std::chrono::steady_clock::now();
  std::mt19937 gen(77);
  std::vector<MetalInBoxQuery> queries;
  for (int k = 0; k < 100000; k++)
  {
    queries.push_back(RandomQuery(gen, n, 6.0));
  }
  double by_layer = 0.0, whole = 0.0;
  int differ = 0;
  std::size_t kept = 0;
  for (const auto &q : queries)
  {
    const auto a0 = std::chrono::steady_clock::now();
    const MetalInBox a = QueryMetalInBox(index, q);
    const auto a1 = std::chrono::steady_clock::now();
    const MetalInBox b = WholeTreeQuery(index, q);
    const auto a2 = std::chrono::steady_clock::now();
    by_layer += std::chrono::duration<double>(a1 - a0).count();
    whole += std::chrono::duration<double>(a2 - a1).count();
    differ += Same(a, b) ? 0 : 1;
    kept += a.triangle.size();
  }
  CHECK(differ == 0);
  CHECK(kept > 100000);
  WARN(s.ec.triangle.size() << " kept triangles, " << queries.size()
                            << " queries: the index with its layer trees built in "
                            << std::chrono::duration<double>(t1 - t0).count()
                            << " s; the layer trees' queries " << by_layer
                            << " s, the whole tree's visit " << whole << " s");
}

}  // namespace palace::identv2
