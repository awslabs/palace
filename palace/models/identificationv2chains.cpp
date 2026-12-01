// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P1: THE CHAIN BUILDER (SPEC S1.5; design note 2). An array
// translation unit: standard headers and identificationv2geometry.hpp only, compiled with
// floating-point contraction off (palace/CMakeLists.txt). Every choice reads positions only
// (node ids are ranks of welded positions), so the chains are the same under any mesh
// numbering and partition.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>
#include "identificationv2geometry.hpp"

namespace palace::identv2
{

namespace
{

bool GammaClass(std::int8_t k)
{
  return k == kClassS || k == kClassP;
}

bool ContactClass(std::int8_t k)
{
  return k == kClassC || k == kClassUndecided || k == kClassW;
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

// The reference's direction (design note 2.4; base 12 chains.py:108-125): on a chain in one
// plane z = const, -1 (reverse) when fewer than half of its raw pieces have the metal on
// the left, +1 when more; 0 at exactly half or off one plane (C4 decides then).
int MajorityDirection(const EdgeClassification &c, const EdgeChain &ch)
{
  const std::size_t n = ch.node.size();
  for (std::size_t k = 1; k < n; k++)
  {
    if (c.node[ch.node[k]][2] != c.node[ch.node[0]][2])
    {
      return 0;
    }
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

// One walk made a chain (design note 2.2-2.4): its fixed nodes (a class or conductor change
// between consecutive raw pieces, cyclic on a loop), THE EXACT FILTER on the whole chain,
// the metal-side counter (ruling P1-R1, W10), the ends, the direction, a loop's start.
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
           c.conductor[ch.piece[i]] != c.conductor[ch.piece[j]];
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
  const int direction = MajorityDirection(c, ch);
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

}  // namespace palace::identv2
