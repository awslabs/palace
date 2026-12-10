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
#include <limits>
#include <numeric>
#include <span>
#include <vector>
#include "models/identificationv2foldframe.hpp"
#include "models/identificationv2kdtree.hpp"
#include "models/identificationv2kernels.hpp"

namespace palace::identv2
{

// A chain's raw nodes as rows x, y, z in statement units (declared in the statement header:
// ruling P3-R25 (Q2)).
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

namespace
{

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

// The component of p along the unit vector e (a frame's projection): FrameAlong, the one
// form the provider's FramePlaceOf calls too (MINORS-OWED 30).
double Along(const Point3 &p, const Point3 &e)
{
  return FrameAlong(p, e);
}

// The same count for a chain off the z planes, in its plane's frame (base 13 curve.py
// plane_coords and metal_left): the raw nodes and P1's metal normals projected on e1, e2
// (mesh units), then the 2D cross product per piece.
bool MetalLeftInFrame(const EdgeClassification &c, const EdgeChain &ch, const Point3 &e1,
                      const Point3 &e2)
{
  const std::size_t n = ch.node.size();
  std::size_t left = 0;
  for (std::size_t k = 0; k < ch.piece.size(); k++)
  {
    const Point3 &a = c.node[ch.node[k]], &b = c.node[ch.node[(k + 1) % n]];
    const Point3 &m = c.n_metal[ch.piece[k]];
    const double ux = Along(b, e1) - Along(a, e1), uy = Along(b, e2) - Along(a, e2);
    left += (ux * Along(m, e2) - uy * Along(m, e1) > 0.0) ? 1 : 0;
  }
  return 2 * left >= ch.piece.size();
}

// The reading arclength of each kept node (statement um; the position map q <-> kept node,
// design note 4.2; base 12 read_chain's qk): the running sum of its chords, as
// PrepareGeometry sums them (each prefix by the one sum rule); a loop without its closing
// chord's end.
std::vector<double> KeptArclength(std::span<const double> P)
{
  const std::size_t n = P.size() / 2;
  std::vector<double> c;
  for (std::size_t k = 1; k < n; k++)
  {
    c.push_back(ChordNorm(P[2 * k] - P[2 * k - 2], P[2 * k + 1] - P[2 * k - 1]));
  }
  std::vector<double> s(n ? 1 : 0, 0.0);
  const auto prefix = CumsumCr(c);
  s.insert(s.end(), prefix.begin(), prefix.end());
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

// THE CONTEXT of a chain off the z planes (base 13 curve.py context_nodes; ruling P2-R27
// (1)): of the candidate nodes (mesh units; the kept nodes of the planar chains of the
// layers it meets) those within reach (statement um, 3D) of one of its own kept nodes, by
// the k-d tree's box and then the hypot, in the candidates' order, as rows (x . e1,
// x . e2) x scale of its own frame; such a chain is no other of any chain.
std::vector<double> OffPlaneContext(std::span<const Point3> own,
                                    std::span<const Point3> candidate, const Point3 &e1,
                                    const Point3 &e2, double scale, double reach)
{
  const auto scaled = [&](const Point3 &p)
  { return Point3{p[0] * scale, p[1] * scale, p[2] * scale}; };
  std::vector<Point3> point;
  for (const auto &p : candidate)
  {
    point.push_back(scaled(p));
  }
  std::vector<std::int64_t> all(point.size());
  std::iota(all.begin(), all.end(), 0);
  const KdTree tree(point, std::move(all));
  std::vector<std::uint8_t> hit(point.size(), 0);
  for (const auto &p : own)
  {
    const Point3 q = scaled(p);
    tree.Visit(q, q, reach,
               [&](std::int64_t j)
               {
                 hit[j] |= std::hypot(point[j][0] - q[0], point[j][1] - q[1],
                                      point[j][2] - q[2]) <= reach;
               });
  }
  std::vector<double> others;
  for (std::size_t j = 0; j < point.size(); j++)
  {
    if (hit[j])
    {
      others.insert(others.end(),
                    {Along(candidate[j], e1) * scale, Along(candidate[j], e2) * scale});
    }
  }
  return others;
}

// A chain's frame off the z planes (ruling P2-R27 (2); design note 2.3): the fold page's
// N2-N3 (FrameOffZPlane, worker A's; sites FP-NORM, FP-NAXIS) on its raw nodes and P1's
// metal normals of its pieces, in the classification's units with its X and R; planar when
// every node lies within the length guard of that plane (else read in it anyway, counted).
ChainFrame OffPlaneFrame(const EdgeClassification &c, const EdgeChain &ch, double X,
                         double R)
{
  std::vector<double> x, nm;
  for (const auto id : ch.node)
  {
    x.insert(x.end(), c.node[id].begin(), c.node[id].end());
  }
  for (const auto p : ch.piece)
  {
    nm.insert(nm.end(), c.n_metal[p].begin(), c.n_metal[p].end());
  }
  const PlaneFrame f = FrameOffZPlane(x, nm, X, R);
  ChainFrame frame;
  frame.z_plane = false;
  frame.planar = f.planar;
  frame.e1 = f.e1;
  frame.e2 = f.e2;
  frame.normal = f.n;
  return frame;
}
}  // namespace

double FrameAlong(const std::array<double, 3> &p, const std::array<double, 3> &e)
{
  return p[0] * e[0] + p[1] * e[1] + p[2] * e[2];
}

// The profile line of version 1 [design note 8.4; base 12 params.py SC_UNIT]: the library
// radius R_um must equal the statement's 1.9 um to |R_um / 1.9 - 1| <= 1e-12.
bool ProfileAccepted(double R_um)
{
  return std::abs(R_um / kRStatementUm - 1.0) <= kProfileUnitTolerance;
}

StatementStageInput StatementInputOf(const EdgeClassification &classification,
                                     const ChainSet &chains, double X, double R)
{
  StatementStageInput stage;
  StatementStageResult &out = stage.result;
  out.scale = kRStatementUm / R;
  out.X = X * out.scale;
  const Guard guard(out.X);
  StatementInput &input = stage.input;  // every chain read, in P1's order
  input.X = out.X;
  std::vector<std::size_t> &read = stage.read;  // their indices in P1's order
  std::vector<double> zlo, zhi;  // the smallest and largest z of their raw nodes
  out.chains.resize(chains.chains.size());
  for (std::size_t k = 0; k < chains.chains.size(); k++)
  {
    const EdgeChain &ch = chains.chains[k];
    StatementChainResult &res = out.chains[k];
    res.chain = k;
    res.kept = ch.kept;
    const std::vector<double> raw = RawRows(classification, ch, out.scale);
    double z = raw.empty() ? 0.0 : raw[2], z_top = z;
    for (std::size_t i = 1; 3 * i + 2 < raw.size(); i++)
    {
      z = NumpyMinimum(z, raw[3 * i + 2]);
      z_top = NumpyMaximum(z_top, raw[3 * i + 2]);
    }
    StatementChain in{{}, ch.loop, true};
    if (PlanarChain(guard, raw))
    {
      in.metal_left = MetalLeft(classification, ch);
      for (const auto i : ch.kept)
      {
        in.P.insert(in.P.end(), {raw[3 * i], raw[3 * i + 1]});
      }
    }
    else
    {
      // Off the z planes: read in its plane's frame (x . e1, x . e2) x scale.
      res.frame = OffPlaneFrame(classification, ch, X, R);
      if (!res.frame.planar)
      {
        out.non_planar.push_back(k);
      }
      in.metal_left = MetalLeftInFrame(classification, ch, res.frame.e1, res.frame.e2);
      for (const auto i : ch.kept)
      {
        const Point3 &p = classification.node[ch.node[i]];
        in.P.insert(in.P.end(), {Along(p, res.frame.e1) * out.scale,
                                 Along(p, res.frame.e2) * out.scale});
      }
    }
    res.frame.z = z;
    res.kept_s = KeptArclength(in.P);
    read.push_back(k);
    zlo.push_back(z);
    zhi.push_back(z_top);
    input.chains.push_back(std::move(in));
  }
  // The layers of the planar chains' planes (ruling P3-R1 (b)) and each layer's context; a
  // chain off the z planes reads the layers it meets (P3-R1 (c), P2-R27 (1)).
  std::vector<std::size_t> planar;  // the chains in a plane z = const (indices into input)
  std::vector<double> plane_z;
  for (std::size_t j = 0; j < read.size(); j++)
  {
    if (out.chains[read[j]].frame.z_plane)
    {
      planar.push_back(j);
      plane_z.push_back(zlo[j]);
    }
  }
  const std::vector<int> layer = PlaneLayers(guard, plane_z, kLayerLinkUm);
  std::vector<std::vector<std::size_t>> by_layer;
  std::vector<double> lo, hi;  // each layer's extent: its planes' smallest and largest z
  for (std::size_t i = 0; i < planar.size(); i++)
  {
    const auto m = std::size_t(layer[i]);
    if (m >= by_layer.size())
    {
      by_layer.resize(m + 1);
      lo.resize(m + 1, std::numeric_limits<double>::infinity());
      hi.resize(m + 1, -std::numeric_limits<double>::infinity());
    }
    by_layer[m].push_back(planar[i]);
    lo[m] = NumpyMinimum(lo[m], plane_z[i]);
    hi[m] = NumpyMaximum(hi[m], plane_z[i]);
  }
  input.others.resize(read.size());
  const double reach = kStatementDefaults.D * kRStatementUm + guard.gL();
  for (const auto &ids : by_layer)
  {
    LayerContext(ids, input.chains, reach, input.others);
  }
  for (std::size_t j = 0; j < read.size(); j++)
  {
    const StatementChainResult &res = out.chains[read[j]];
    if (res.frame.z_plane)
    {
      continue;
    }
    std::vector<Point3> own, candidate;
    const auto kept_nodes = [&](std::size_t i, std::vector<Point3> &to)
    {
      for (const auto r : chains.chains[read[i]].kept)
      {
        to.push_back(classification.node[chains.chains[read[i]].node[r]]);
      }
    };
    kept_nodes(j, own);
    for (const auto m : LayersMet(guard, lo, hi, zlo[j], zhi[j], kLayerLinkUm))
    {
      for (const auto i : by_layer[m])
      {
        kept_nodes(i, candidate);
      }
    }
    input.others[j] =
        OffPlaneContext(own, candidate, res.frame.e1, res.frame.e2, out.scale, reach);
  }
  return stage;
}

StatementStageResult ClassifyStatementInput(StatementStageInput stage,
                                            const RootSpread *spread)
{
  std::vector<ChainReading> readings = Classify(stage.input, nullptr, spread);
  for (std::size_t j = 0; j < stage.read.size(); j++)
  {
    stage.result.chains[stage.read[j]].reading = std::move(readings[j]);
  }
  return std::move(stage.result);
}

StatementStageResult ClassifyChains(const EdgeClassification &classification,
                                    const ChainSet &chains, double X, double R)
{
  return ClassifyStatementInput(StatementInputOf(classification, chains, X, R));
}

}  // namespace palace::identv2
