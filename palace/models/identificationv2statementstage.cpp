// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, THE STATEMENT STAGE ON A MESH (worker B from the shared
// tip on): the profile line, the scaling, the 2D frames, the context prefilter and
// ClassifyChains [design note 2.2 (c), 2.3, 8]. Standard headers only (an array source,
// contraction off): the seam (identificationv2.cpp) times the stage and makes its stops.

#include "identificationv2statement.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <span>
#include <vector>
#include "models/identificationv2kdtree.hpp"
#include "models/identificationv2kernels.hpp"

namespace palace::identv2
{

namespace
{

// A chain's raw nodes as rows x, y, z in statement units (x scale): the plane rule's input
// (base 13 planar_z reads the chain's own nodes).
std::vector<double> RawRows(const EdgeClassification &c, const EdgeChain &ch, double scale)
{
  std::vector<double> xyz;
  xyz.reserve(3 * ch.node.size());
  for (const auto id : ch.node)
  {
    const Point3 &p = c.node[id];
    xyz.insert(xyz.end(), {p[0] * scale, p[1] * scale, p[2] * scale});
  }
  return xyz;
}

// The statement's metal_left of a chain in a plane z = const (design note 2.2 (d); base 12
// curve.py metal_left and read_chain's oracle form): the metal to the left (u x n_metal . z
// > 0) of at least half of its raw pieces, P1's own count (chains.cpp MajorityDirection).
bool MetalLeft(const EdgeClassification &c, const EdgeChain &ch)
{
  const std::size_t n = ch.node.size();
  std::size_t left = 0;
  for (std::size_t k = 0; k < ch.piece.size(); k++)
  {
    const Point3 &a = c.node[ch.node[k]], &b = c.node[ch.node[(k + 1) % n]];
    const Point3 &m = c.n_metal[ch.piece[k]];
    left += ((b[0] - a[0]) * m[1] - (b[1] - a[1]) * m[0] > 0.0) ? 1 : 0;
  }
  return 2 * left >= ch.piece.size();
}

// The reading arclength of each kept node (statement um; the position map q <-> kept node,
// design note 4.2; base 12 read_chain's qk): the running sum of its chords, as
// PrepareGeometry sums them; a loop without its closing chord's end.
std::vector<double> KeptArclength(std::span<const double> P, bool closed)
{
  const std::size_t n = P.size() / 2;
  std::vector<double> s(n ? 1 : 0, 0.0);
  double sum = 0.0;
  for (std::size_t k = 1; k < n; k++)
  {
    sum += ChordNorm(P[2 * k] - P[2 * k - 2], P[2 * k + 1] - P[2 * k - 1]);
    s.push_back(sum);
  }
  return s;
}

// THE CONTEXT of the chains of one layer (design note 2.3; ruling P2-R8; base 13
// context_nodes): per chain the kept nodes (rows x, y) of the layer's OTHER chains within
// reach = D R + gL of one of its kept nodes, by a k-d tree over the layer's kept nodes (its
// box test conservative) and the statement's own hypot; the guarded compare at 10a:815:86
// decides (a node within D R + gL is never pruned). In the order of the layer's nodes.
void LayerContext(std::span<const std::size_t> ids, const std::vector<StatementChain> &in,
                  double reach, std::vector<std::vector<double>> &others)
{
  std::vector<Point3> point;
  std::vector<std::size_t> owner;
  for (const auto k : ids)
  {
    for (std::size_t i = 0; 2 * i + 1 < in[k].P.size(); i++)
    {
      point.push_back({in[k].P[2 * i], in[k].P[2 * i + 1], 0.0});
      owner.push_back(k);
    }
  }
  std::vector<std::int64_t> all(point.size());
  std::iota(all.begin(), all.end(), 0);
  const KdTree tree(point, std::move(all));
  std::vector<std::uint8_t> mark(point.size(), 0);
  std::vector<std::int64_t> hit;
  for (const auto k : ids)
  {
    hit.clear();
    for (std::size_t i = 0; 2 * i + 1 < in[k].P.size(); i++)
    {
      const Point3 q{in[k].P[2 * i], in[k].P[2 * i + 1], 0.0};
      tree.Visit(q, q, reach,
                 [&](std::int64_t j)
                 {
                   if (owner[j] != k && !mark[j] &&
                       std::hypot(point[j][0] - q[0], point[j][1] - q[1]) <= reach)
                   {
                     mark[j] = 1;
                     hit.push_back(j);
                   }
                 });
    }
    std::sort(hit.begin(), hit.end());
    for (const auto j : hit)
    {
      others[k].insert(others[k].end(), {point[j][0], point[j][1]});
      mark[j] = 0;
    }
  }
}

}  // namespace

// The profile line of version 1 [design note 8.4; base 12 params.py SC_UNIT]: the library
// radius R_um must equal the statement's 1.9 um to |R_um / 1.9 - 1| <= 1e-12.
bool ProfileAccepted(double R_um)
{
  return std::abs(R_um / kRStatementUm - 1.0) <= kProfileUnitTolerance;
}

StatementStageResult ClassifyChains(const EdgeClassification &classification,
                                    const ChainSet &chains, double X, double R)
{
  StatementStageResult out;
  out.scale = kRStatementUm / R;
  out.X = X * out.scale;
  const Guard guard(out.X);
  StatementInput input;  // the chains read (in a plane z = const), in P1's order
  input.X = out.X;
  std::vector<std::size_t> read;  // their indices in P1's order
  std::vector<double> zlo;        // their planes' heights: the smallest z of the raw nodes
  out.chains.resize(chains.chains.size());
  for (std::size_t k = 0; k < chains.chains.size(); k++)
  {
    const EdgeChain &ch = chains.chains[k];
    StatementChainResult &res = out.chains[k];
    res.chain = k;
    res.kept = ch.kept;
    const std::vector<double> raw = RawRows(classification, ch, out.scale);
    if (!PlanarChain(guard, raw))
    {
      // Off the z planes: listed, not read (ruling P2-R27 (2): the seam stops on it).
      res.frame.planar = res.frame.z_plane = false;
      out.non_planar.push_back(k);
      continue;
    }
    double z = raw.empty() ? 0.0 : raw[2];
    for (std::size_t i = 1; 3 * i + 2 < raw.size(); i++)
    {
      z = NumpyMinimum(z, raw[3 * i + 2]);
    }
    StatementChain in{{}, ch.loop, MetalLeft(classification, ch)};
    for (const auto i : ch.kept)
    {
      in.P.insert(in.P.end(), {raw[3 * i], raw[3 * i + 1]});
    }
    res.frame.z = z;
    res.kept_s = KeptArclength(in.P, in.closed);
    read.push_back(k);
    zlo.push_back(z);
    input.chains.push_back(std::move(in));
  }
  // The layers of the read chains' planes (ruling P3-R1 (b)) and each layer's context.
  const std::vector<int> layer = PlaneLayers(guard, zlo, kLayerLinkUm);
  std::vector<std::vector<std::size_t>> by_layer;
  for (std::size_t j = 0; j < read.size(); j++)
  {
    by_layer.resize(std::max<std::size_t>(by_layer.size(), layer[j] + 1));
    by_layer[layer[j]].push_back(j);
  }
  input.others.resize(read.size());
  const double reach = kStatementDefaults.D * kRStatementUm + guard.gL();
  for (const auto &ids : by_layer)
  {
    LayerContext(ids, input.chains, reach, input.others);
  }
  std::vector<ChainReading> readings = Classify(input);
  for (std::size_t j = 0; j < read.size(); j++)
  {
    out.chains[read[j]].reading = std::move(readings[j]);
  }
  return out;
}

}  // namespace palace::identv2
