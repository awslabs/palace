// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P1: THE CHAIN BUILDER (SPEC S1.5; design note 2). An array
// translation unit: standard headers and identificationv2geometry.hpp only, compiled with
// floating-point contraction off (palace/CMakeLists.txt). Every choice reads positions only
// (node ids are ranks of welded positions), so the chains are the same under any mesh
// numbering and partition.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>
#include "identificationv2geometry.hpp"
#include "identificationv2statement.hpp"

namespace palace::identv2
{

namespace
{

bool GammaClass(std::int8_t k)
{
  return k == kClassS || k == kClassP;
}

// A contact ends a chain: C, UNDECIDED, W, and F (a fold stays a contact: package P2's
// design note 4.3; P1 itself never writes kClassF).
bool ContactClass(std::int8_t k)
{
  return k == kClassC || k == kClassUndecided || k == kClassW || k == kClassF;
}

// The Gamma edges at each welded node (compressed rows; edge ids increasing in each row).
struct NodeEdges
{
  std::vector<std::size_t> offset;
  std::vector<std::int64_t> edge;
};

NodeEdges GammaEdgesByNode(const EdgeClassification &c)
{
  NodeEdges out;
  out.offset.assign(c.node.size() + 1, 0);
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    if (GammaClass(c.edge_class[e]))
    {
      out.offset[c.edge[e][0] + 1]++;
      out.offset[c.edge[e][1] + 1]++;
    }
  }
  for (std::size_t v = 0; v < c.node.size(); v++)
  {
    out.offset[v + 1] += out.offset[v];
  }
  out.edge.resize(out.offset.back());
  std::vector<std::size_t> next(out.offset.begin(), out.offset.end() - 1);
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    if (GammaClass(c.edge_class[e]))
    {
      out.edge[next[c.edge[e][0]]++] = static_cast<std::int64_t>(e);
      out.edge[next[c.edge[e][1]]++] = static_cast<std::int64_t>(e);
    }
  }
  return out;
}

// A raw walk: its welded nodes and, per raw piece k (node k to node k + 1, cyclic on a
// loop), the sub-edge that is the piece.
struct RawWalk
{
  std::vector<std::int64_t> node, piece;
  bool loop = false;
};

// The walk from node v0 along the Gamma edge e0 to the next break node or back to v0
// (design note 2.1; base 12 chains.py:155-169).
RawWalk Walk(const EdgeClassification &c, const NodeEdges &at, const std::vector<char> &brk,
             std::vector<char> &visited, std::int64_t v0, std::int64_t e0)
{
  RawWalk w;
  w.node.push_back(v0);
  for (std::int64_t v = v0, e = e0;;)
  {
    visited[e] = 1;
    w.piece.push_back(e);
    const std::int64_t u = (c.edge[e][0] == v) ? c.edge[e][1] : c.edge[e][0];
    w.node.push_back(u);
    if (brk[u] || u == v0)
    {
      return w;
    }
    const std::int64_t *row = at.edge.data() + at.offset[u];
    const std::int64_t f = (row[0] == e) ? row[1] : row[0];
    if (visited[f])
    {
      return w;
    }
    v = u;
    e = f;
  }
}

// The walk the other way (design note 2.4): an open chain end for end; a loop keeps its
// node 0 and runs the other way round.
void Reverse(EdgeChain &ch)
{
  const std::size_t n = ch.node.size();
  if (!ch.loop)
  {
    std::reverse(ch.node.begin(), ch.node.end());
    std::reverse(ch.piece.begin(), ch.piece.end());
    std::reverse(ch.fixed.begin(), ch.fixed.end());
    std::reverse(ch.nearband.begin(), ch.nearband.end());
    for (auto &k : ch.kept)
    {
      k = n - 1 - k;
    }
    std::reverse(ch.kept.begin(), ch.kept.end());
    std::swap(ch.ends[0], ch.ends[1]);
    return;
  }
  EdgeChain r = ch;
  for (std::size_t j = 0; j < n; j++)
  {
    r.node[j] = ch.node[(n - j) % n];
    r.fixed[j] = ch.fixed[(n - j) % n];
    r.nearband[j] = ch.nearband[(n - j) % n];
    r.piece[j] = ch.piece[(2 * n - j - 1) % n];
  }
  for (auto &k : r.kept)
  {
    k = (n - k) % n;
  }
  std::sort(r.kept.begin(), r.kept.end());
  ch = std::move(r);
}

// A loop rotated so that its raw node s becomes node 0.
void Rotate(EdgeChain &ch, std::size_t s)
{
  const std::size_t n = ch.node.size();
  std::rotate(ch.node.begin(), ch.node.begin() + s, ch.node.end());
  std::rotate(ch.piece.begin(), ch.piece.begin() + s, ch.piece.end());
  std::rotate(ch.fixed.begin(), ch.fixed.begin() + s, ch.fixed.end());
  std::rotate(ch.nearband.begin(), ch.nearband.begin() + s, ch.nearband.end());
  for (auto &k : ch.kept)
  {
    k = (k + n - s) % n;
  }
  std::sort(ch.kept.begin(), ch.kept.end());
}

// The reference's direction (design note 2.4; base 12 chains.py:108-125), its plane by THE
// ONE PLANE RULE (round 19i item 25, P2-R31): on a chain that P2's plane rule reads as
// planar (PlanarChain on RawRows at the statement's scale and guard, as P2's stage reads
// it), -1 (reverse) when fewer than half of its raw pieces have the metal on the left, +1
// when more; 0 at exactly half or off the plane (C4 decides then).
int MajorityDirection(const EdgeClassification &c, const EdgeChain &ch, double X, double R)
{
  const std::size_t n = ch.node.size();
  const double scale = kRStatementUm / R;
  if (!PlanarChain(Guard(X * scale), RawRows(c, ch, scale)))
  {
    return 0;
  }
  std::size_t left = 0;
  for (std::size_t k = 0; k < ch.piece.size(); k++)
  {
    const Point3 &a = c.node[ch.node[k]], &b = c.node[ch.node[(k + 1) % n]];
    const Point3 &m = c.n_metal[ch.piece[k]];
    const double ux = b[0] - a[0], uy = b[1] - a[1];
    left += (ux * m[1] - uy * m[0] > 0.0) ? 1 : 0;
  }
  return (2 * left == ch.piece.size()) ? 0 : ((2 * left < ch.piece.size()) ? -1 : 1);
}

// The raw index of a loop's PROVISIONAL start (ruling P1-R5): its lexicographically
// smallest kept node.
std::size_t ProvisionalStart(const EdgeChain &ch)
{
  return *std::min_element(ch.kept.begin(), ch.kept.end(),
                           [&ch](std::size_t a, std::size_t b)
                           { return ch.node[a] < ch.node[b]; });
}

// C4 (ruling P1-R4), where the majority does not decide: true when the walk is to be
// reversed. An open chain runs from its lexicographically smaller end; one that returns to
// its own break node by the smaller of its two walks as sequences of nodes (W16). A loop
// runs in the sense whose kept node after its start is smaller than the kept node before.
bool C4Reverses(const EdgeChain &ch)
{
  if (!ch.loop)
  {
    return std::lexicographical_compare(ch.node.rbegin(), ch.node.rend(), ch.node.begin(),
                                        ch.node.end());
  }
  const std::size_t K = ch.kept.size();
  const auto p =
      std::find(ch.kept.begin(), ch.kept.end(), ProvisionalStart(ch)) - ch.kept.begin();
  return ch.node[ch.kept[(p + K - 1) % K]] < ch.node[ch.kept[(p + 1) % K]];
}

// One walk made a chain (design note 2.2-2.4): its fixed nodes (a class or metal attribute
// change between consecutive raw pieces, cyclic on a loop), THE EXACT FILTER on the whole
// chain, the metal-side counter (ruling P1-R1, W10), the ends, the direction, a loop's
// start.
EdgeChain FinishChain(const EdgeClassification &c, const std::vector<char> &contact,
                      RawWalk w, double X, double R, std::int64_t &metal_side_nodes)
{
  EdgeChain ch;
  ch.loop = w.loop;
  if (ch.loop && w.node.front() == w.node.back())
  {
    w.node.pop_back();
  }
  ch.node = std::move(w.node);
  ch.piece = std::move(w.piece);
  const std::size_t n = ch.node.size(), m = ch.piece.size();
  auto Changes = [&](std::size_t i, std::size_t j)
  {
    return c.edge_class[ch.piece[i]] != c.edge_class[ch.piece[j]] ||
           c.metal_attribute[ch.piece[i]] != c.metal_attribute[ch.piece[j]];
  };
  ch.fixed.assign(n, 0);
  for (std::size_t k = 1; k < m; k++)
  {
    ch.fixed[k] = Changes(k - 1, k) ? 1 : 0;
  }
  if (ch.loop)
  {
    ch.fixed[0] = Changes(m - 1, 0) ? 1 : 0;
  }
  std::vector<double> P;
  P.reserve(3 * n);
  for (const std::int64_t v : ch.node)
  {
    P.insert(P.end(), c.node[v].begin(), c.node[v].end());
  }
  ch.kept = KeptNodes(P, ch.loop, X, R, ch.fixed);
  // The near-tolerance band (SPEC S1.10 (2)): phase 1's offset of every raw node with two
  // raw neighbours from their segment, within [tol / 4, 4 tol].
  const double tol = FilterTolerance(X, R);
  ch.nearband.assign(n, 0);
  for (std::size_t k = ch.loop ? 0 : 1; k < (ch.loop ? n : n - 1); k++)
  {
    const double d = SegmentDistance(c.node[ch.node[k]], c.node[ch.node[(k + n - 1) % n]],
                                     c.node[ch.node[(k + 1) % n]]);
    ch.nearband[k] = (0.25 * tol <= d && d <= 4.0 * tol) ? 1 : 0;
  }
  // A raw node the filter removes, between two raw pieces whose metal sides differ by more
  // than 60 degrees (n_metal . n_metal < 1/2: a flip reads -1, the same hand 1 to
  // round-off): counted, and with the switch on a non-zero count stops the run.
  std::vector<char> kept(n, 0);
  for (const std::size_t k : ch.kept)
  {
    kept[k] = 1;
  }
  for (std::size_t k = ch.loop ? 0 : 1; k < (ch.loop ? n : n - 1); k++)
  {
    const Point3 &a = c.n_metal[ch.piece[(k + m - 1) % m]], &b = c.n_metal[ch.piece[k % m]];
    metal_side_nodes += (!kept[k] && a[0] * b[0] + a[1] * b[1] + a[2] * b[2] < 0.5) ? 1 : 0;
  }
  if (!ch.loop)
  {
    ch.ends = {contact[ch.node.front()] ? kEndEnd : kEndJunction,
               contact[ch.node.back()] ? kEndEnd : kEndJunction};
  }
  const int direction = MajorityDirection(c, ch, X, R);
  if (direction < 0 || (direction == 0 && C4Reverses(ch)))
  {
    Reverse(ch);
  }
  if (ch.loop)
  {
    Rotate(ch, ProvisionalStart(ch));
  }
  return ch;
}

// One chain's rows of the dump (EdgeStageDump): its raw nodes, pieces, kept indices, ends;
// a loop is stored from its start, so its start is raw node 0.
void AppendChain(const EdgeClassification &c, const EdgeChain &ch, EdgeStageDump &d)
{
  for (std::size_t i = 0; i < ch.node.size(); i++)
  {
    const Point3 &x = c.node[ch.node[i]];
    d.raw_xyz.insert(d.raw_xyz.end(), x.begin(), x.end());
    d.raw_fixed.push_back(ch.fixed[i]);
    d.raw_nearband.push_back(ch.nearband[i]);
  }
  for (const std::int64_t e : ch.piece)
  {
    d.piece_class.push_back(c.edge_class[e]);
    d.piece_metal_attribute.push_back(c.metal_attribute[e]);
    d.piece_nmetal.insert(d.piece_nmetal.end(), c.n_metal[e].begin(), c.n_metal[e].end());
  }
  for (const std::size_t k : ch.kept)
  {
    d.kept.push_back(std::int64_t(k));
  }
  d.chain_offsets.push_back(d.chain_offsets.back() + std::int64_t(ch.node.size()));
  d.kept_offsets.push_back(d.kept_offsets.back() + std::int64_t(ch.kept.size()));
  d.chain_loop.push_back(ch.loop ? 1 : 0);
  d.chain_ends.insert(d.chain_ends.end(), ch.ends.begin(), ch.ends.end());
  d.loop_start.push_back(ch.loop ? 0 : -1);
  d.start_rule.push_back(ch.start_rule);
}

// The dumped edges (EdgeStageDump), their class, m and metal attribute, and node_xyz: the
// nodes they use, in node order. Returns their welded node ids.
std::vector<std::array<std::int64_t, 2>> AppendEdges(const EdgeClassification &c,
                                                     EdgeStageDump &d)
{
  std::vector<std::array<std::int64_t, 2>> edges;
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    if (c.edge_class[e] != kClassInterior && c.edge_class[e] != kClassNone)
    {
      edges.push_back(c.edge[e]);
      d.edge_class.push_back(c.edge_class[e]);
      d.edge_m.push_back(c.edge_m[e]);
      d.edge_metal_attribute.push_back(c.metal_attribute[e]);
    }
  }
  edges.insert(edges.end(), c.diel_edge.begin(), c.diel_edge.end());
  d.edge_class.insert(d.edge_class.end(), c.diel_class.begin(), c.diel_class.end());
  d.edge_m.insert(d.edge_m.end(), c.diel_m.begin(), c.diel_m.end());
  d.edge_metal_attribute.resize(edges.size(), -1);
  std::vector<std::int64_t> id(c.node.size(), -1);
  for (const auto &e : edges)
  {
    id[e[0]] = id[e[1]] = 0;
  }
  std::int64_t used = 0;
  for (std::size_t i = 0; i < id.size(); i++)
  {
    if (id[i] == 0)
    {
      id[i] = used++;
      d.node_xyz.insert(d.node_xyz.end(), c.node[i].begin(), c.node[i].end());
    }
  }
  for (const auto &e : edges)
  {
    d.edge_nodes.insert(d.edge_nodes.end(), {id[e[0]], id[e[1]]});
  }
  return edges;
}

// The rows of the UNDECIDED and DIEL-UNDECIDED edges (EdgeStageDump): the edge's rank, its
// midpoint and its unit direction from a to b (a < b, so a is the lexicographically smaller
// end). Returns (welded node, row) of the UNDECIDED edges' nodes, sorted.
std::vector<std::array<std::int64_t, 2>>
AppendUndecidedEdges(const EdgeClassification &c,
                     const std::vector<std::array<std::int64_t, 2>> &edges,
                     EdgeStageDump &d)
{
  std::vector<std::array<std::int64_t, 2>> at;
  for (std::size_t e = 0; e < edges.size(); e++)
  {
    const std::int8_t k = d.edge_class[e];
    if (k != kClassUndecided && k != kClassDielUndecided)
    {
      continue;
    }
    const std::int64_t row = std::int64_t(d.undecided_edge.size());
    d.undecided_edge.push_back(std::int64_t(e));
    const Point3 &a = c.node[edges[e][0]], &b = c.node[edges[e][1]];
    const Point3 v = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    const double n = std::sqrt((v[0] * v[0] + v[1] * v[1]) + v[2] * v[2]);
    for (int i = 0; i < 3; i++)
    {
      d.undecided_mid.push_back((a[i] + b[i]) / 2.0);
      d.undecided_dir.push_back(v[i] / n);
    }
    if (k == kClassUndecided)
    {
      at.insert(at.end(), {{edges[e][0], row}, {edges[e][1], row}});
    }
  }
  std::sort(at.begin(), at.end());
  return at;
}

// (edge row, chain, end) of every chain end of kind END at a node of an UNDECIDED edge
// (ruling R16: such a chain ENDs there), sorted.
void AppendUndecidedEnds(const ChainSet &chains,
                         const std::vector<std::array<std::int64_t, 2>> &at,
                         EdgeStageDump &d)
{
  std::vector<std::array<std::int64_t, 3>> ends;
  for (std::size_t i = 0; i < chains.chains.size(); i++)
  {
    const EdgeChain &ch = chains.chains[i];
    for (std::int64_t j = 0; j < 2; j++)
    {
      const std::int64_t node = (j == 0) ? ch.node.front() : ch.node.back();
      auto it =
          std::lower_bound(at.begin(), at.end(), std::array<std::int64_t, 2>{node, -1});
      for (; ch.ends[j] == kEndEnd && it != at.end() && (*it)[0] == node; ++it)
      {
        ends.push_back({(*it)[1], std::int64_t(i), j});
      }
    }
  }
  std::sort(ends.begin(), ends.end());
  for (const auto &t : ends)
  {
    d.undecided_ends.insert(d.undecided_ends.end(), t.begin(), t.end());
  }
}

}  // namespace

ChainSet BuildChains(const EdgeClassification &c, double X, double R)
{
  ChainSet out;
  const std::size_t nn = c.node.size();
  const NodeEdges at = GammaEdgesByNode(c);
  std::vector<char> contact(nn, 0), brk(nn, 0), visited(c.edge.size(), 0);
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    if (ContactClass(c.edge_class[e]))
    {
      contact[c.edge[e][0]] = contact[c.edge[e][1]] = 1;
    }
  }
  for (std::size_t v = 0; v < nn; v++)
  {
    brk[v] = (at.offset[v + 1] - at.offset[v] != 2 || contact[v]) ? 1 : 0;
  }
  // Open chains from the break nodes in the order of their positions, then loops from the
  // edges left (design note 2.1).
  std::vector<RawWalk> walks;
  for (std::size_t v = 0; v < nn; v++)
  {
    for (std::size_t i = at.offset[v]; brk[v] && i < at.offset[v + 1]; i++)
    {
      if (!visited[at.edge[i]])
      {
        walks.push_back(Walk(c, at, brk, visited, std::int64_t(v), at.edge[i]));
      }
    }
  }
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    if (GammaClass(c.edge_class[e]) && !visited[e])
    {
      walks.push_back(Walk(c, at, brk, visited, c.edge[e][0], std::int64_t(e)));
      walks.back().loop = true;
    }
  }
  for (RawWalk &w : walks)
  {
    out.chains.push_back(FinishChain(c, contact, std::move(w), X, R, out.metal_side_nodes));
    const EdgeChain &ch = out.chains.back();
    out.loops += ch.loop ? 1 : 0;
    out.raw_nodes += std::int64_t(ch.node.size());
    out.kept_nodes += std::int64_t(ch.kept.size());
    const auto band = std::count(ch.nearband.begin(), ch.nearband.end(), 1);
    out.nearband_nodes += band;
    out.nearband_chains += (band > 0) ? 1 : 0;
    for (const auto end : ch.ends)
    {
      out.end_ends += (end == kEndEnd) ? 1 : 0;
      out.junction_ends += (end == kEndJunction) ? 1 : 0;
    }
  }
  // The chains listed by their first two nodes: the same list under any numbering.
  std::sort(out.chains.begin(), out.chains.end(),
            [](const EdgeChain &a, const EdgeChain &b)
            {
              return std::make_pair(a.node[0], a.node[1]) <
                     std::make_pair(b.node[0], b.node[1]);
            });
  return out;
}

EdgeStageDump DumpArrays(const EdgeClassification &classification, const ChainSet &chains)
{
  EdgeStageDump d;
  d.chain_offsets = {0};
  d.kept_offsets = {0};
  for (const EdgeChain &ch : chains.chains)
  {
    AppendChain(classification, ch, d);
  }
  const auto edges = AppendEdges(classification, d);
  AppendUndecidedEnds(chains, AppendUndecidedEdges(classification, edges, d), d);
  return d;
}

}  // namespace palace::identv2
