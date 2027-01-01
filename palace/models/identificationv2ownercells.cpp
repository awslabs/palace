// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P4: the array core (design note version 7, 8.6): the owner
// records and their load check, the exact accumulator, the canonical key, the owner
// segments and the owner of a point with its foot.

#include "identificationv2ownercells.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <functional>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include "models/identificationv2split.hpp"

namespace palace::identv2::owners
{

namespace
{

// The accumulator's 128-bit integers (a GCC / Clang extension, named once).
__extension__ typedef unsigned __int128 UInt128;

// W x 2^exp2 rounded once to the nearest binary64, ties to even; W = w2 2^128 + w1 2^64 +
// w0.
double RoundedMagnitude(const std::array<std::uint64_t, 3> &w, int exp2)
{
  int top = -1;
  for (int j = 2; j >= 0 && top < 0; j--)
  {
    top = (w[j] != 0) ? 64 * j + 63 - __builtin_clzll(w[j]) : -1;
  }
  if (top <= 52)
  {
    return (top < 0) ? 0.0 : std::ldexp(static_cast<double>(w[0]), exp2);  // exact
  }
  auto bit = [&w](int i) { return (w[i / 64] >> (i % 64)) & std::uint64_t(1); };
  int low = top - 52;  // the mantissa's lowest bit, >= 1
  std::uint64_t m = 0, sticky = 0;
  for (int i = top; i >= low; i--)
  {
    m = (m << 1) | bit(i);
  }
  for (int i = 0; i < low - 1; i++)
  {
    sticky |= bit(i);
  }
  if (bit(low - 1) != 0 && (sticky != 0 || (m & 1) != 0))
  {
    m++;
  }
  return std::ldexp(static_cast<double>(m), exp2 + low);  // m <= 2^53: exact as a double
}

}  // namespace

std::vector<OwnerRecord> ReadOwnerList(const OwnerListColumns &list)
{
  const std::size_t n = list.tier.size();
  if (list.flags.size() != n || list.owner_id.size() != n ||
      list.span_off.size() != n + 1 || list.prov_off.size() != n + 1 ||
      list.span_off[0] != 0 || list.prov_off[0] != 0 ||
      list.span_xi0.size() != list.span_chain.size() ||
      list.span_xi1.size() != list.span_chain.size() ||
      static_cast<std::size_t>(list.span_off[n]) != list.span_chain.size() ||
      static_cast<std::size_t>(list.prov_off[n]) != list.prov.size())
  {
    throw std::invalid_argument("ReadOwnerList: the list's columns do not match");
  }
  std::vector<OwnerRecord> owners(n);
  for (std::size_t o = 0; o < n; o++)
  {
    if (list.tier[o] < 1 || list.tier[o] > 5 || list.span_off[o + 1] < list.span_off[o] ||
        list.prov_off[o + 1] < list.prov_off[o])
    {
      throw std::invalid_argument("ReadOwnerList: a tier or an offset is out of range");
    }
    OwnerRecord &r = owners[o];
    r.tier = static_cast<Tier>(list.tier[o]);
    r.whole_loop = (list.flags[o] & kOwnerFlagWholeLoop) != 0;
    r.owner_id = list.owner_id[o];
    for (auto k = list.span_off[o]; k < list.span_off[o + 1]; k++)
    {
      r.spans.push_back({list.span_chain[k], list.span_xi0[k], list.span_xi1[k],
                         r.whole_loop && list.span_xi0[k] == list.span_xi1[k]});
    }
    r.prov.assign(list.prov.begin() + list.prov_off[o],
                  list.prov.begin() + list.prov_off[o + 1]);
  }
  return owners;
}

std::size_t PieceCount(const KeptChain &chain)
{
  const std::size_t n = chain.x.size();
  return chain.closed ? n : (n > 0 ? n - 1 : 0);
}

namespace
{

// A piece's end arclengths: xi_k and xi_{k+1}, the closing piece of a loop ending at L_c.
std::pair<double, double> PieceArclengths(const KeptChain &chain, std::size_t piece)
{
  const std::size_t n = chain.x.size();
  return {chain.xi[piece], (piece + 1 < n) ? chain.xi[piece + 1] : chain.length};
}

}  // namespace

Point3 PointAtArclength(const KeptChain &chain, std::size_t piece, double t)
{
  const std::size_t n = chain.x.size();
  const auto [s0, s1] = PieceArclengths(chain, piece);
  const Point3 &a = chain.x[piece], &b = chain.x[(piece + 1) % n];
  if (t == s0)
  {
    return a;
  }
  if (t == s1)
  {
    return b;
  }
  const double f = (t - s0) / (s1 - s0);
  return {a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), a[2] + f * (b[2] - a[2])};
}

namespace
{

// One span on its chain, for the load check.
struct ChainSpan
{
  double t0, t1;
  std::size_t owner, span;
  bool whole;
};

NamedStop PartitionStop(const std::string &message)
{
  return {false, std::string(kStopOwnerListPartition),
          std::string(kStopOwnerListPartition) + ": " + message};
}

std::string SpanText(const ChainSpan &s)
{
  char b[160];
  std::snprintf(b, sizeof(b), "owner row %zu span %zu [%.17g, %.17g]", s.owner, s.span,
                s.t0, s.t1);
  return b;
}

// The exact length terms of a span (t1, -t0; + L_c across a wrap or for a whole loop).
void SpanLengthTerms(const Span &s, bool whole, const KeptChain &chain,
                     std::vector<double> &terms)
{
  if (!whole)
  {
    terms.insert(terms.end(), {s.t1, -s.t0});
  }
  if (whole || s.t0 > s.t1)
  {
    terms.push_back(chain.length);
  }
}

// "" when the end of span a meets the start of span b bit for bit; else the gap or overlap.
std::string Meeting(const ChainSpan &a, double end, const ChainSpan &b, double start,
                    std::int32_t c, double nm)
{
  if (end == start)
  {
    return "";
  }
  char g[160];
  std::snprintf(g, sizeof(g), "chain %d: %s of %.6g nm between ", static_cast<int>(c),
                (end < start) ? "a gap" : "an overlap", std::fabs(start - end) * nm);
  return std::string(g) + SpanText(a) + " and " + SpanText(b);
}

// "" when an open chain's end at arclength xi_end is met by a span's end bit for bit.
std::string EndMeeting(const ChainSpan &a, double end, double xi_end, std::int32_t c,
                       double nm)
{
  if (end == xi_end)
  {
    return "";
  }
  char g[200];
  std::snprintf(g, sizeof(g), "chain %d: the chain end at %.17g is %s by %.6g nm at ",
                static_cast<int>(c), xi_end, "not met", std::fabs(end - xi_end) * nm);
  return std::string(g) + SpanText(a);
}

// The cover of one chain by its spans, sorted here by t0 by exact comparison: "" or the
// failure. A loop closes across the wrap (the last span wraps to the first start) or runs
// from node 0's xi to the stored L_c.
std::string ChainCover(std::vector<ChainSpan> &s, const KeptChain &chain, std::int32_t c,
                       double nm)
{
  const std::string at = "chain " + std::to_string(c) + ": ";
  if (s.empty())
  {
    return at + "covered by no span";
  }
  std::sort(s.begin(), s.end(), [](const ChainSpan &a, const ChainSpan &b)
            { return std::tie(a.t0, a.owner, a.span) < std::tie(b.t0, b.owner, b.span); });
  for (const auto &x : s)
  {
    if (x.whole)
    {
      return (s.size() == 1) ? "" : at + "a WHOLE_LOOP span beside another: " + SpanText(x);
    }
    if (!std::isfinite(x.t0) || !std::isfinite(x.t1) || x.t0 == x.t1 ||
        (x.t0 > x.t1 && !chain.closed))
    {
      return at +
             ((x.t0 == x.t1)
                  ? "a zero-length span: "
                  : ((x.t0 > x.t1) ? "a span runs backwards: " : "an end not finite: ")) +
             SpanText(x);
    }
  }
  for (std::size_t i = 0; i + 1 < s.size(); i++)
  {
    if (auto m = Meeting(s[i], s[i].t1, s[i + 1], s[i + 1].t0, c, nm); !m.empty())
    {
      return m;
    }
  }
  const ChainSpan &f = s.front(), &l = s.back();
  if (chain.closed && l.t0 > l.t1)
  {
    return Meeting(l, l.t1, f, f.t0, c, nm);
  }
  if (auto m = EndMeeting(l, l.t1, chain.closed ? chain.length : chain.xi.back(), c, nm);
      !m.empty())
  {
    return m;
  }
  return EndMeeting(f, f.t0, chain.xi.front(), c, nm);
}

}  // namespace

namespace
{

// A span is its whole loop (P4-R43 (2)) by the split's one reading of the WHOLE_LOOP flag
// (split::WholeSpanOf; ReadOwnerList's span.whole is its equal-ends half).
bool WholeSpan(const OwnerRecord &o, const Span &s)
{
  return split::WholeSpanOf(o.whole_loop ? split::kOwnerWholeLoop : 0,
                            static_cast<std::int64_t>(o.spans.size()), s.t0, s.t1);
}

}  // namespace

NamedStop CheckOwnerListPartition(std::span<const OwnerRecord> owners,
                                  std::span<const KeptChain> chains, double nm_per_unit)
{
  for (const auto &ch : chains)
  {
    if (ch.x.size() < 2 || ch.xi.size() != ch.x.size() ||
        ch.n_metal.size() != PieceCount(ch))
    {
      throw std::invalid_argument("CheckOwnerListPartition: a kept chain is malformed");
    }
  }
  std::vector<std::vector<ChainSpan>> on(chains.size());
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    const auto &spans = owners[o].spans;
    bool whole = false;
    for (std::size_t k = 0; k < spans.size(); k++)
    {
      const std::int32_t c = spans[k].chain;
      const ChainSpan x{spans[k].t0, spans[k].t1, o, k, WholeSpan(owners[o], spans[k])};
      if (c < 0 || static_cast<std::size_t>(c) >= chains.size())
      {
        return PartitionStop("a span on chain " + std::to_string(c) +
                             ", which does not exist: " + SpanText(x));
      }
      if (x.whole && !chains[c].closed)
      {
        return PartitionStop("a WHOLE_LOOP span not on a loop: " + SpanText(x));
      }
      whole = whole || x.whole;
      on[c].push_back(x);
    }
    if (owners[o].whole_loop && !whole)
    {
      return PartitionStop("a WHOLE_LOOP owner without a whole-loop span: owner row " +
                           std::to_string(o));
    }
  }
  for (std::size_t c = 0; c < chains.size(); c++)
  {
    for (const auto &x : on[c])
    {
      if (x.whole && on[c].size() != 1)
      {
        return PartitionStop("a WHOLE_LOOP span not alone on its loop: " + SpanText(x));
      }
    }
  }
  for (std::size_t c = 0; c < chains.size(); c++)
  {
    if (auto m = ChainCover(on[c], chains[c], static_cast<std::int32_t>(c), nm_per_unit);
        !m.empty())
    {
      return PartitionStop(m);
    }
  }
  // The lengths summed exactly (t1 - t0 as two terms, + L_c across a wrap or for a whole
  // loop), against |Gamma| summed exactly: C19's bar on exactly summed numbers.
  std::vector<double> terms, gamma;
  for (std::size_t c = 0; c < chains.size(); c++)
  {
    gamma.push_back(chains[c].length);
    for (const auto &x : on[c])
    {
      SpanLengthTerms({static_cast<std::int32_t>(c), x.t0, x.t1}, x.whole, chains[c],
                      terms);
    }
  }
  const double S = ExactSum(terms), G = ExactSum(gamma);
  if (!(std::fabs(S - G) <= kLengthSumRelativeBar * G))
  {
    char b[160];
    std::snprintf(b, sizeof(b),
                  "the owners' lengths sum to %.17g, |Gamma| = %.17g (%.3g nm)", S, G,
                  (S - G) * nm_per_unit);
    return PartitionStop(b);
  }
  return {};
}

namespace
{

// The kept piece holding an end at t: forward, the piece of [t, t+) (the largest k with
// xi_k <= t); backward, the piece of (t-, t] (the smallest k whose end xi_{k+1} >= t). On a
// loop the canonical start read forward is 0 and read backward L_c. Order comparisons with
// the stored xi only. Returns the piece and t as read on it.
std::pair<std::size_t, double> PieceAt(const KeptChain &chain, double t, bool forward)
{
  const std::size_t m = PieceCount(chain);
  if (chain.closed)
  {
    t = (forward && t >= chain.length) ? 0.0 : ((!forward && t <= 0.0) ? chain.length : t);
  }
  if (forward)
  {
    const auto k = static_cast<std::size_t>(
        std::upper_bound(chain.xi.begin(), chain.xi.begin() + m, t) - chain.xi.begin());
    return {(k == 0) ? 0 : k - 1, t};
  }
  const auto j = static_cast<std::size_t>(
      std::lower_bound(chain.xi.begin() + 1, chain.xi.end(), t) - chain.xi.begin());
  return {std::min(j - 1, m - 1), t};  // j == n: past the last node, the closing piece
}

}  // namespace

Point3 PieceDirection(const KeptChain &chain, std::size_t k, bool forward)
{
  const Point3 &a = chain.x[k], &b = chain.x[(k + 1) % chain.x.size()];
  const double d0 = b[0] - a[0], d1 = b[1] - a[1], d2 = b[2] - a[2];
  const double L = std::sqrt(d0 * d0 + d1 * d1 + d2 * d2);
  return forward ? Point3{d0 / L, d1 / L, d2 / L} : Point3{-d0 / L, -d1 / L, -d2 / L};
}

OwnerKey CanonicalKey(const OwnerRecord &owner, std::span<const KeptChain> chains)
{
  OwnerKey key;
  key.tier = static_cast<std::uint8_t>(owner.tier);
  std::vector<double> terms;
  bool first = true;
  for (const auto &sp : owner.spans)
  {
    const KeptChain &ch = chains[sp.chain];
    const bool whole = WholeSpan(owner, sp);
    SpanLengthTerms(sp, whole, ch, terms);
    for (const bool forward : {true, false})
    {
      const double t = sp.whole ? (forward ? 0.0 : ch.length) : (forward ? sp.t0 : sp.t1);
      const auto [k, tk] = PieceAt(ch, t, forward);
      const OwnerKey end{0, PointAtArclength(ch, k, tk), PieceDirection(ch, k, forward),
                         ch.n_metal[k], 0.0};
      if (first || std::tie(end.p_min, end.direction, end.metal_side) <
                       std::tie(key.p_min, key.direction, key.metal_side))
      {
        std::tie(key.p_min, key.direction, key.metal_side) =
            std::tie(end.p_min, end.direction, end.metal_side);
      }
      first = false;
    }
  }
  key.length = ExactSum(terms);
  return key;
}

bool KeyLess(const OwnerKey &a, const OwnerKey &b)
{
  return std::tie(a.tier, a.p_min, a.direction, a.metal_side, a.length) <
         std::tie(b.tier, b.p_min, b.direction, b.metal_side, b.length);
}

CanonicalOrder OrderOwners(std::span<const OwnerKey> keys)
{
  CanonicalOrder order;
  order.row.resize(keys.size());
  order.index.resize(keys.size());
  for (std::size_t r = 0; r < keys.size(); r++)
  {
    order.row[r] = static_cast<std::int32_t>(r);
  }
  std::stable_sort(order.row.begin(), order.row.end(),
                   [&keys](std::int32_t a, std::int32_t b)
                   { return KeyLess(keys[a], keys[b]); });
  for (std::size_t k = 0; k < keys.size(); k++)
  {
    order.index[order.row[k]] = static_cast<std::int32_t>(k);
    if (k > 0 && !KeyLess(keys[order.row[k - 1]], keys[order.row[k]]))
    {
      order.stop = {false, std::string(kStopCanonicalKeyTie),
                    std::string(kStopCanonicalKeyTie) + ": owner rows " +
                        std::to_string(order.row[k - 1]) + " and " +
                        std::to_string(order.row[k]) + " have one key"};
    }
  }
  return order;
}

std::vector<OwnerSegment> BuildOwnerSegments(std::span<const OwnerRecord> owners,
                                             std::span<const KeptChain> chains,
                                             const CanonicalOrder &order)
{
  std::vector<OwnerSegment> out;
  auto run =
      [&out](const KeptChain &ch, std::int32_t c, std::int32_t k, double t0, double t1)
  {
    const auto [p0, a0] = PieceAt(ch, t0, true);
    const auto [p1, b1] = PieceAt(ch, t1, false);
    for (std::size_t p = p0; p <= p1; p++)
    {
      const auto [s0, s1] = PieceArclengths(ch, p);
      const double lo = (p == p0) ? a0 : s0, hi = (p == p1) ? b1 : s1;
      out.push_back({PointAtArclength(ch, p, lo), PointAtArclength(ch, p, hi), lo, hi, c,
                     static_cast<std::int32_t>(p), k});
    }
  };
  for (std::size_t r = 0; r < owners.size(); r++)
  {
    const std::int32_t k = order.index[r];
    for (const auto &sp : owners[r].spans)
    {
      const KeptChain &ch = chains[sp.chain];
      if (WholeSpan(owners[r], sp))
      {
        run(ch, sp.chain, k, 0.0, ch.length);
      }
      else if (sp.t0 > sp.t1)  // a loop's span across its start: [t0, L_c], then [0, t1]
      {
        run(ch, sp.chain, k, sp.t0, ch.length);
        if (sp.t1 > 0.0)
        {
          run(ch, sp.chain, k, 0.0, sp.t1);
        }
      }
      else
      {
        run(ch, sp.chain, k, sp.t0, sp.t1);
      }
    }
  }
  std::sort(out.begin(), out.end(), [](const OwnerSegment &a, const OwnerSegment &b)
            { return std::tie(a.chain, a.t0, a.t1) < std::tie(b.chain, b.t0, b.t1); });
  return out;
}

namespace
{

// floor(k / side) for side >= 1.
std::int64_t FloorDiv(std::int64_t k, std::int64_t side)
{
  const std::int64_t q = k / side;
  return (k % side != 0 && k < 0) ? q - 1 : q;
}

}  // namespace

CellBlocks::CellBlocks(double cell, std::int64_t side) : h(cell), side(side)
{
  if (side < 1 || !(cell > 0.0) || !std::isfinite(cell))
  {
    throw std::invalid_argument("the candidate grid's blocks: a side of at least one cell "
                                "of a positive finite size");
  }
}

std::int64_t CellBlocks::SideFor(double radius, double cell)
{
  const double cells = std::floor(2.0 * radius / cell);
  if (!(cells >= 0.0) || !(cells < static_cast<double>(std::numeric_limits<int>::max())))
  {
    throw std::invalid_argument("the candidate grid's blocks: a query radius that is not "
                                "a finite number of cells");
  }
  return static_cast<std::int64_t>(cells) + 2;
}

std::array<std::int64_t, 3> CellBlocks::BlockOf(const std::array<std::int64_t, 3> &k) const
{
  return {FloorDiv(k[0], side), FloorDiv(k[1], side), FloorDiv(k[2], side)};
}

void CellBlocks::Add(const Point3 &lo, const Point3 &hi, double reach)
{
  std::array<std::int64_t, 3> b0{}, b1{};
  for (std::size_t d = 0; d < 3; d++)
  {
    const double a = std::floor((lo[d] - reach) / h), b = std::floor((hi[d] + reach) / h);
    if (!std::isfinite(a) || !std::isfinite(b) || b < a)
    {
      throw std::invalid_argument("the candidate grid's blocks: a box that is not finite");
    }
    b0[d] = FloorDiv(static_cast<std::int64_t>(a) - 1, side);
    b1[d] = FloorDiv(static_cast<std::int64_t>(b) + 1, side);
  }
  for (auto i0 = b0[0]; i0 <= b1[0]; i0++)
  {
    for (auto i1 = b0[1]; i1 <= b1[1]; i1++)
    {
      runs.push_back({i0, i1, b0[2], b1[2]});
    }
  }
  peak = std::max(peak, runs.size());
  if (runs.size() > 2 * compact)  // amortised: the list stays within twice its set
  {
    Compact();
  }
}

void CellBlocks::Compact()
{
  const auto mid = runs.begin() + static_cast<std::ptrdiff_t>(compact);
  std::sort(mid, runs.end());
  std::inplace_merge(runs.begin(), mid, runs.end());
  std::size_t n = 0;
  for (std::size_t i = 0; i < runs.size(); i++)
  {
    const Run r = runs[i];
    Run *last = (n > 0) ? &runs[n - 1] : nullptr;
    if (last && (*last)[0] == r[0] && (*last)[1] == r[1] && r[2] <= (*last)[3] + 1)
    {
      (*last)[3] = std::max((*last)[3], r[3]);  // overlapping or touching: one run
    }
    else
    {
      runs[n++] = r;
    }
  }
  runs.resize(n);
  compact = n;
}

bool CellBlocks::Holds(const std::array<std::int64_t, 3> &block) const
{
  return !FirstLacking(block[0], block[1], block[2], block[2]).has_value();
}

std::optional<std::int64_t> CellBlocks::FirstLacking(std::int64_t b0, std::int64_t b1,
                                                     std::int64_t first,
                                                     std::int64_t last) const
{
  // The run that holds `first`, if any, is the last one whose (b_0, b_1, first b_2) is at
  // most (b0, b1, first): a column's runs are disjoint and sorted by their first b_2.
  const Run key{b0, b1, first, std::numeric_limits<std::int64_t>::max()};
  const auto it = std::upper_bound(runs.begin(), runs.end(), key);
  if (it != runs.begin())
  {
    const Run &r = *std::prev(it);
    if (r[0] == b0 && r[1] == b1 && r[3] >= first)
    {
      return (r[3] >= last) ? std::nullopt : std::optional<std::int64_t>(r[3] + 1);
    }
  }
  return first;
}

std::size_t CellBlocks::Runs()
{
  Compact();
  return runs.size();
}

SegmentGrid::SegmentGrid() : h(1.0), only(CellBlocks(1.0, 1))  // any cell: no block
{
}

SegmentGrid::SegmentGrid(std::span<const OwnerSegment> segments, double cell) : h(cell)
{
  Fill(segments);
}

SegmentGrid::SegmentGrid(std::span<const OwnerSegment> segments, double cell,
                         CellBlocks blocks)
  : h(cell), only(std::move(blocks))
{
  if (std::bit_cast<std::uint64_t>(only->h) != std::bit_cast<std::uint64_t>(cell))
  {
    throw std::invalid_argument("the candidate grid: blocks of another cell size");
  }
  only->Compact();
  Fill(segments);
}

void SegmentGrid::Fill(std::span<const OwnerSegment> segments)
{
  // A restricted grid walks a segment's cells inside its blocks' box alone, and keeps the
  // cells of held blocks (`all` stays the WHOLE range's: the entries are the whole grid's).
  std::array<std::int64_t, 3> held_lo{}, held_hi{};
  if (only)
  {
    if (only->runs.empty())
    {
      return;  // no block: no cell, no entry
    }
    held_lo.fill(std::numeric_limits<std::int64_t>::max());
    held_hi.fill(std::numeric_limits<std::int64_t>::min());
    for (const auto &r : only->runs)  // the blocks (r_0, r_1, r_2 ... r_3)
    {
      const std::array<std::int64_t, 3> first{r[0], r[1], r[2]}, last{r[0], r[1], r[3]};
      for (int d = 0; d < 3; d++)
      {
        held_lo[d] = std::min(held_lo[d], first[d] * only->side);
        held_hi[d] = std::max(held_hi[d], last[d] * only->side + only->side - 1);
      }
    }
  }
  std::vector<std::pair<std::array<std::int64_t, 3>, std::int32_t>> entries;
  for (std::size_t i = 0; i < segments.size(); i++)
  {
    const auto &s = segments[i];
    std::array<std::int64_t, 3> lo{}, hi{};
    for (int d = 0; d < 3; d++)
    {
      lo[d] = static_cast<std::int64_t>(std::floor(std::min(s.a[d], s.b[d]) / h));
      hi[d] = static_cast<std::int64_t>(std::floor(std::max(s.a[d], s.b[d]) / h));
    }
    const bool all = (hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1) <= 64;
    for (int d = 0; only && d < 3; d++)
    {
      lo[d] = std::max(lo[d], held_lo[d]), hi[d] = std::min(hi[d], held_hi[d]);
    }
    for (auto i0 = lo[0]; i0 <= hi[0]; i0++)
    {
      for (auto i1 = lo[1]; i1 <= hi[1]; i1++)
      {
        for (auto i2 = lo[2]; i2 <= hi[2]; i2++)
        {
          if (only && !only->Holds(only->BlockOf({i0, i1, i2})))
          {
            continue;
          }
          // A cell the segment crosses has its centre within 0.87 h of it: a superset.
          const Point3 c{(i0 + 0.5) * h, (i1 + 0.5) * h, (i2 + 0.5) * h};
          if (all || SegmentDistance(c, s.a, s.b) <= h)
          {
            entries.push_back({{i0, i1, i2}, static_cast<std::int32_t>(i)});
          }
        }
      }
    }
  }
  std::sort(entries.begin(), entries.end());
  for (const auto &[k, i] : entries)
  {
    key.push_back(k);
    seg.push_back(i);
  }
}

void SegmentGrid::Range(const Point3 &x, double radius, std::array<std::int64_t, 3> &lo,
                        std::array<std::int64_t, 3> &hi) const
{
  for (int d = 0; d < 3; d++)
  {
    lo[d] = static_cast<std::int64_t>(std::floor((x[d] - radius) / h));
    hi[d] = static_cast<std::int64_t>(std::floor((x[d] + radius) / h));
  }
}

bool SegmentGrid::Reads(const Point3 &x, double radius, const Point3 &v) const
{
  std::array<std::int64_t, 3> lo{}, hi{};
  Range(x, radius, lo, hi);
  for (int d = 0; d < 3; d++)
  {
    const auto k = static_cast<std::int64_t>(std::floor(v[d] / h));
    if (k < lo[d] || k > hi[d])
    {
      return false;
    }
  }
  return true;
}

std::vector<std::int32_t> SegmentGrid::Near(const Point3 &x, double radius) const
{
  std::array<std::int64_t, 3> lo{}, hi{};
  Range(x, radius, lo, hi);
  if (only)  // every cell it reads must be held: else a stop, never a shorter list
  {
    const auto b0 = only->BlockOf(lo), b1 = only->BlockOf(hi);
    for (auto j0 = b0[0]; j0 <= b1[0]; j0++)
    {
      for (auto j1 = b0[1]; j1 <= b1[1]; j1++)
      {
        // The first block it reads and the set lacks, column by column: the first in the
        // order (b_0, b_1, b_2).
        if (const auto j2 = only->FirstLacking(j0, j1, b0[2], b1[2]))
        {
          char b[256];
          std::snprintf(b, sizeof(b),
                        "IDENTIFICATION v2 the candidate grid: a query at (%.17g, %.17g, "
                        "%.17g) of radius %.17g reads the cell block (%lld, %lld, %lld), "
                        "which this process's grid does not hold",
                        x[0], x[1], x[2], radius, static_cast<long long>(j0),
                        static_cast<long long>(j1), static_cast<long long>(*j2));
          throw std::logic_error(b);
        }
      }
    }
  }
  std::vector<std::int32_t> found;
  for (auto i0 = lo[0]; i0 <= hi[0]; i0++)
  {
    for (auto i1 = lo[1]; i1 <= hi[1]; i1++)
    {
      const std::array<std::int64_t, 3> k0{i0, i1, lo[2]}, k1{i0, i1, hi[2]};
      auto b = std::lower_bound(key.begin(), key.end(), k0);
      for (; b != key.end() && *b <= k1; ++b)
      {
        found.push_back(seg[b - key.begin()]);
      }
    }
  }
  std::sort(found.begin(), found.end());
  found.erase(std::unique(found.begin(), found.end()), found.end());
  return found;
}

std::size_t SegmentGrid::HeldBytes() const
{
  return key.capacity() * sizeof(key[0]) + seg.capacity() * sizeof(seg[0]) +
         (only ? only->runs.capacity() * sizeof(CellBlocks::Run) : 0);
}

std::vector<std::int32_t> SegmentGrid::Segments() const
{
  std::vector<std::int32_t> out(seg.begin(), seg.end());
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}

void SegmentGrid::Renumber(std::span<const std::int32_t> kept)
{
  if (std::adjacent_find(kept.begin(), kept.end(), std::greater_equal<>()) != kept.end())
  {
    throw std::logic_error("IDENTIFICATION v2 the candidate grid: kept segments not "
                           "strictly increasing");
  }
  for (std::int32_t &i : seg)
  {
    const auto it = std::lower_bound(kept.begin(), kept.end(), i);
    if (it == kept.end() || *it != i)
    {
      throw std::logic_error("IDENTIFICATION v2 the candidate grid: its segment " +
                             std::to_string(i) + " is not among the kept ones");
    }
    i = static_cast<std::int32_t>(it - kept.begin());
  }
}

namespace
{

// The sign of the exact sum of n <= 12 binary64 terms: Shewchuk's grow-expansion with zero
// elimination (error-free TwoSum, unfused: this unit is compiled with contraction off); the
// sign of a nonoverlapping expansion is its largest component's.
int ExactSumSign(const std::array<double, 12> &terms)
{
  std::array<double, 13> e{}, h{};
  std::size_t ne = 0;
  for (const double b : terms)
  {
    double q = b;
    std::size_t nh = 0;
    for (std::size_t i = 0; i < ne; i++)
    {
      const double s = q + e[i], bv = s - q, err = (q - (s - bv)) + (e[i] - bv);
      h[nh] = err;
      nh += (err != 0.0) ? 1 : 0;
      q = s;
    }
    h[nh] = q;
    nh += (q != 0.0) ? 1 : 0;
    std::swap(e, h);
    ne = nh;
  }
  return (ne == 0) ? 0 : ((e[ne - 1] > 0.0) ? 1 : -1);
}

}  // namespace

int Orient2dSign(double ax, double ay, double bx, double by, double cx, double cy)
{
  // (b - a) x (c - a) = bx cy - bx ay - ax cy - by cx + by ax + ay cx, each product split
  // exactly as p + err (err = fma(x, y, -p), an error-free transformation).
  const std::array<std::array<double, 3>, 6> prod = {{{bx, cy, 1.0},
                                                      {bx, ay, -1.0},
                                                      {ax, cy, -1.0},
                                                      {by, cx, -1.0},
                                                      {by, ax, 1.0},
                                                      {ay, cx, 1.0}}};
  std::array<double, 12> terms{};
  for (std::size_t i = 0; i < 6; i++)
  {
    const double x = prod[i][0] * prod[i][2], y = prod[i][1];  // the sign moved exactly
    const double p = x * y;
    terms[2 * i] = p;
    terms[2 * i + 1] = std::fma(x, y, -p);
  }
  return ExactSumSign(terms);
}

int TurnSign(const KeptChain &chain, std::size_t node)
{
  const std::size_t n = chain.x.size();
  if (!chain.closed && (node == 0 || node + 1 == n))
  {
    return 0;  // a chain end
  }
  const std::size_t in = (node + n - 1) % n;  // the incoming piece, from v_prev to v
  const Point3 &p = chain.x[in], &v = chain.x[node], &q = chain.x[(node + 1) % n];
  const Point3 &m = chain.n_metal[in];
  const Point3 u{v[0] - p[0], v[1] - p[1], v[2] - p[2]};
  const Point3 nz{u[1] * m[2] - u[2] * m[1], u[2] * m[0] - u[0] * m[2],
                  u[0] * m[1] - u[1] * m[0]};
  std::size_t k = 0;
  for (std::size_t d = 1; d < 3; d++)
  {
    k = (std::fabs(nz[d]) > std::fabs(nz[k])) ? d : k;
  }
  const std::size_t i = (k + 1) % 3, j = (k + 2) % 3;
  const int orient = Orient2dSign(p[i], p[j], v[i], v[j], q[i], q[j]);
  return (nz[k] > 0.0) ? orient : -orient;
}

namespace
{

Point3 V3Sub(const Point3 &a, const Point3 &b)
{
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

double V3Dot(const Point3 &a, const Point3 &b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

double V3Norm(const Point3 &a)
{
  return std::sqrt(V3Dot(a, a));
}

Point3 V3Cross(const Point3 &a, const Point3 &b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

}  // namespace

Point3 LexPositive(const Point3 &n)
{
  const bool pos = (n[0] != 0.0) ? n[0] > 0.0 : ((n[1] != 0.0) ? n[1] > 0.0 : n[2] > 0.0);
  return pos ? n : Point3{-n[0], -n[1], -n[2]};
}

bool WithinDeltaOfLine(const Point3 &p, const Point3 &a, const Point3 &u, double delta)
{
  const Point3 r = V3Sub(p, a);
  const double t = V3Dot(r, u);
  return V3Norm(V3Sub(r, {t * u[0], t * u[1], t * u[2]})) <= delta;
}

namespace
{

// A point's candidate segment: its distance (P1's SegmentDistance), its foot f at the
// parameter tau of a -> b and where f lies (0 at a, 1 at b, -1 inside).
struct Candidate
{
  std::int32_t seg = -1;
  double d = 0.0, tau = 0.0;
  Point3 f{};
  int end = 0;
};

Candidate MakeCandidate(const Point3 &x, const OwnerSegment &s, std::int32_t i)
{
  Candidate c{i, SegmentDistance(x, s.a, s.b), 0.0, s.a, 0};
  const Point3 ab = V3Sub(s.b, s.a);
  const double t = V3Dot(V3Sub(x, s.a), ab) / V3Dot(ab, ab);
  if (t >= 1.0)
  {
    c = {i, c.d, 1.0, s.b, 1};
  }
  else if (t > 0.0)
  {
    c = {i, c.d, t, {s.a[0] + t * ab[0], s.a[1] + t * ab[1], s.a[2] + t * ab[2]}, -1};
  }
  return c;
}

// The kept node at a candidate's foot, or -1 (inside the segment, or an owner boundary).
std::int32_t FootNode(const Candidate &c, const OwnerSegment &s, const KeptChain &chain)
{
  const auto [s0, s1] = PieceArclengths(chain, static_cast<std::size_t>(s.piece));
  if ((c.end == 0 && s.t0 == s0) || (c.end == 1 && s.t1 == s1))
  {
    return static_cast<std::int32_t>((s.piece + c.end) % static_cast<int>(chain.x.size()));
  }
  return -1;
}

// The owner on the + side (C13) of the wall at p between segment in (ending at p) and out
// (starting at p) when x lies within delta of it (design note 3.5 (d)): an owner wall
// inside one piece (normal to it; n+ its direction made lexicographically positive) or a
// kept node's wedge plane (normal to u_in + u_out; the side whose incident line is nearer
// just across, by the lines' distance rates along n+); -1 when x is not within delta of the
// wall or the rates tie. It calls PieceDirection (or holds a copy: the compiler's choice,
// one bit for bit by this file's -ffp-contract=off; see PieceDirection).
std::int32_t PlusSideOwner(const Point3 &x, const OwnerSegment &in, const OwnerSegment &out,
                           const OwnerGeometry &g)
{
  const Point3 w = V3Sub(x, in.b);
  const Point3 ui = PieceDirection(g.chains[in.chain], in.piece, true),
               uo = PieceDirection(g.chains[out.chain], out.piece, true);
  if (in.chain == out.chain && in.piece == out.piece)
  {
    return (std::fabs(V3Dot(w, ui)) > g.delta)
               ? -1
               : ((LexPositive(ui) == ui) ? out.owner : in.owner);
  }
  const Point3 s{ui[0] + uo[0], ui[1] + uo[1], ui[2] + uo[2]};
  const double ns = V3Norm(s);
  if (!(ns > 0.0) || std::fabs(V3Dot(w, s)) > g.delta * ns)
  {
    return -1;
  }
  const Point3 np = LexPositive(s);
  const double gi = V3Dot(w, np) - V3Dot(w, ui) * V3Dot(ui, np),
               go = V3Dot(w, np) - V3Dot(w, uo) * V3Dot(uo, np);
  return (gi < go) ? in.owner : ((go < gi) ? out.owner : -1);
}

// Segments a and b meet at p with a ending and b starting there (a.b == b.a, bitwise).
bool Consecutive(const OwnerSegment &a, const OwnerSegment &b)
{
  return a.chain == b.chain && a.b == b.a;
}

// The owner of a point in the WEDGE of v (every candidate's foot is v; design note 3.3):
// the owner of the nearest incident LINE; against the nearest line of another owner, two
// consecutive pieces of one chain take the + side of their wedge plane (c1), other lines
// within delta (k >= 3 pieces, chain ends) the smaller canonical key.
std::int32_t WedgeOwner(const Point3 &x, const Point3 &v, std::span<const Candidate> W,
                        const OwnerGeometry &g)
{
  std::vector<double> ell(W.size());
  std::size_t i1 = 0;
  for (std::size_t i = 0; i < W.size(); i++)
  {
    const auto &s = g.segments[W[i].seg];
    ell[i] = V3Norm(V3Cross(V3Sub(x, v), PieceDirection(g.chains[s.chain], s.piece, true)));
    const auto &b = g.segments[W[i1].seg];
    i1 = (std::tie(ell[i], s.owner) < std::tie(ell[i1], b.owner)) ? i : i1;
  }
  const std::int32_t o1 = g.segments[W[i1].seg].owner;
  std::size_t i2 = W.size();
  for (std::size_t i = 0; i < W.size(); i++)
  {
    const auto o = g.segments[W[i].seg].owner;
    if (o != o1 && (i2 == W.size() ||
                    std::tie(ell[i], o) < std::tie(ell[i2], g.segments[W[i2].seg].owner)))
    {
      i2 = i;
    }
  }
  if (i2 == W.size())
  {
    return o1;
  }
  const auto &a = g.segments[W[i1].seg], &b = g.segments[W[i2].seg];
  if (Consecutive(a, b) || Consecutive(b, a))
  {
    const std::int32_t o =
        Consecutive(a, b) ? PlusSideOwner(x, a, b, g) : PlusSideOwner(x, b, a, g);
    return (o >= 0) ? o : o1;
  }
  return (ell[i2] - ell[i1] <= g.delta) ? std::min(o1, b.owner) : o1;
}

// THE DOMINATED CANDIDATE (P4-R35, R36, the note's errata E2, E3 to 3.5 (d); NOTES W8): a
// candidate whose foot is an end p of its segment is dominated by a candidate whose foot
// lies inside its segment farther than delta from p and whose kept piece's LINE passes
// within delta of p (C24's predicate: inside that tie band the segment takes the point). A
// dominated candidate is no tie partner and no foot; both feet at p (within delta) stay a
// tie.
void DropDominatedFeet(std::vector<Candidate> &S, const OwnerGeometry &g)
{
  std::vector<Candidate> kept;
  for (const auto &c : S)
  {
    bool dominated = false;
    for (const auto &o : S)
    {
      const auto &s = g.segments[o.seg];
      const auto &ch = g.chains[s.chain];
      const auto k = static_cast<std::size_t>(s.piece);
      dominated = dominated ||
                  (c.end != -1 && o.seg != c.seg && o.end == -1 &&
                   WithinDeltaOfLine(c.f, ch.x[k], PieceDirection(ch, k, true), g.delta) &&
                   V3Norm(V3Sub(o.f, c.f)) > g.delta);
    }
    if (!dominated)
    {
      kept.push_back(c);
    }
  }
  S.swap(kept);
}

// The owner from the candidates within delta of the nearest (design note 3.5 (d)): c1 the
// nearest (an inside foot before an end on equal distance, then the smaller owner), c2 the
// nearest of another owner; the wedge of a shared foot, a wall between consecutive
// segments, else a medial wall within delta (the smaller canonical key).
std::int32_t DecideOwner(const Point3 &x, const std::vector<Candidate> &S,
                         const OwnerGeometry &g)
{
  auto rank = [&g](const Candidate &c)
  { return std::make_tuple(c.d, c.end != -1, g.segments[c.seg].owner); };
  std::size_t i1 = 0, i2 = S.size();
  for (std::size_t i = 1; i < S.size(); i++)
  {
    i1 = (rank(S[i]) < rank(S[i1])) ? i : i1;
  }
  const std::int32_t o1 = g.segments[S[i1].seg].owner;
  for (std::size_t i = 0; i < S.size(); i++)
  {
    if (g.segments[S[i].seg].owner != o1 && (i2 == S.size() || rank(S[i]) < rank(S[i2])))
    {
      i2 = i;
    }
  }
  if (i2 == S.size())
  {
    return o1;
  }
  const Candidate &c1 = S[i1], &c2 = S[i2];
  if (c1.end != -1 && c2.end != -1 && c1.f == c2.f)
  {
    std::vector<Candidate> W;
    std::copy_if(S.begin(), S.end(), std::back_inserter(W),
                 [&c1](const Candidate &c) { return c.end != -1 && c.f == c1.f; });
    return WedgeOwner(x, c1.f, W, g);
  }
  const auto &a = g.segments[c1.seg], &b = g.segments[c2.seg];
  if (Consecutive(a, b) || Consecutive(b, a))
  {
    const std::int32_t o =
        Consecutive(a, b) ? PlusSideOwner(x, a, b, g) : PlusSideOwner(x, b, a, g);
    return (o >= 0) ? o : o1;
  }
  return (c2.d - c1.d <= g.delta) ? std::min(o1, b.owner) : o1;
}

// The foot of a chosen candidate (design note 3.6 (1), (4)): a kept node by its identity
// (its index, its STORED xi, its exact turn sign; a chain end of an open chain), else a
// point of a piece at s = t0 + tau (t1 - t0) (an owner boundary at its span end, bit for
// bit).
Foot MakeFoot(const Candidate &c, const OwnerGeometry &g)
{
  const OwnerSegment &s = g.segments[c.seg];
  const KeptChain &ch = g.chains[s.chain];
  Foot f;
  f.chain = s.chain;
  f.x = c.f;
  const std::int32_t v = FootNode(c, s, ch);
  if (v >= 0)
  {
    const bool end =
        !ch.closed && (v == 0 || v + 1 == static_cast<std::int32_t>(ch.x.size()));
    f.kind = end ? FootKind::kChainEnd : FootKind::kKeptNode;
    f.kept_node = v;
    f.s = ch.xi[v];
    f.turn = TurnSign(ch, static_cast<std::size_t>(v));
    return f;
  }
  f.s = (c.end == 0) ? s.t0 : ((c.end == 1) ? s.t1 : s.t0 + c.tau * (s.t1 - s.t0));
  return f;
}

// The candidates OwnerOfPoint decides among: within delta of the nearest (its distance in
// `nearest`), the dominated feet dropped (DropDominatedFeet's PieceDirection called or
// copied here: one bit for bit by this file's -ffp-contract=off; see PieceDirection).
std::vector<Candidate> KeptCandidates(const OwnerGeometry &geometry,
                                      const SegmentGrid &grid, const Point3 &x,
                                      double &nearest)
{
  nearest = std::numeric_limits<double>::infinity();
  std::vector<Candidate> S;
  for (const auto i : grid.Near(x, geometry.R + geometry.delta))
  {
    S.push_back(MakeCandidate(x, geometry.segments[i], i));
    nearest = std::min(nearest, S.back().d);
  }
  std::erase_if(S, [&](const Candidate &c) { return c.d > nearest + geometry.delta; });
  if (!S.empty())
  {
    DropDominatedFeet(S, geometry);
  }
  return S;
}

// The foot (C34): the nearest point within owner o's candidates of S; two within delta: the
// lexicographically smaller. nullptr: none of o's.
const Candidate *FootAmong(const std::vector<Candidate> &S, std::int32_t o,
                           const OwnerGeometry &geometry)
{
  double d_o = std::numeric_limits<double>::infinity();
  for (const auto &c : S)
  {
    d_o = (geometry.segments[c.seg].owner == o) ? std::min(d_o, c.d) : d_o;
  }
  const Candidate *f = nullptr;
  for (const auto &c : S)
  {
    f = (geometry.segments[c.seg].owner == o && c.d <= d_o + geometry.delta &&
         (f == nullptr || c.f < f->f))
            ? &c
            : f;
  }
  return f;
}

}  // namespace

PointOwner OwnerOfPoint(const OwnerGeometry &geometry, const SegmentGrid &grid,
                        const Point3 &x)
{
  PointOwner r;
  std::vector<Candidate> S = KeptCandidates(geometry, grid, x, r.distance);
  if (S.empty())
  {
    return r;
  }
  const std::int32_t o = DecideOwner(x, S, geometry);
  // The foot (C34): the nearest point within the owner's candidates (the dominated dropped
  // above); two within delta: the lexicographically smaller.
  const Candidate *f = FootAmong(S, o, geometry);
  r.owner = (r.distance < geometry.R) ? o : -1;
  r.foot = MakeFoot(*f, geometry);
  return r;
}

OwnerFoot FootOnOwner(const OwnerGeometry &geometry, const SegmentGrid &grid,
                      const Point3 &x, std::int32_t owner)
{
  double nearest = 0.0;
  const std::vector<Candidate> S = KeptCandidates(geometry, grid, x, nearest);
  OwnerFoot out;
  if (const Candidate *f = FootAmong(S, owner, geometry))
  {
    out.found = true, out.foot = MakeFoot(*f, geometry);
  }
  return out;
}

double NonNegativeRemainder(double a, double L)
{
  double r = std::fmod(a, L);  // exact, with the sign of a
  r = (r < 0.0) ? r + L : r;
  return (r >= L) ? std::nextafter(L, 0.0) : r;
}

bool WedgeFoot(const Foot &foot)
{
  return foot.kind == FootKind::kChainEnd ||
         (foot.kind == FootKind::kKeptNode && foot.turn > 0);
}

std::int64_t FootCell(const Foot &foot, const KeptChain &chain,
                      const StationCellColumns &stations,
                      std::span<const std::int64_t> owner_stations,
                      const SubStretchColumns &subs,
                      std::span<const std::int64_t> owner_subs)
{
  if (WedgeFoot(foot))
  {
    return kFootCellWedge;
  }
  if (foot.kind == FootKind::kKeptNode)  // by its integer, never by an arclength
  {
    for (const auto r : owner_subs)
    {
      if (subs.chain[r] == foot.chain && subs.ev_node0[r] == foot.kept_node)
      {
        return subs.station0[r];
      }
    }
    for (const auto r : owner_subs)
    {
      if (subs.chain[r] == foot.chain && subs.ev_node1[r] == foot.kept_node)
      {
        return subs.station0[r] + subs.n_cells[r] - 1;
      }
    }
    return kFootCellNone;
  }
  // A foot inside a piece: s_lo <= s < s_hi, on a loop (s - s_lo) mod L_c < s_hi - s_lo;
  // then the stretch's last cell closed at its s_hi.
  auto holds = [&](std::int64_t i, bool closed_end)
  {
    const double lo = stations.s_lo[i], hi = stations.s_hi[i];
    if (!chain.closed)
    {
      return foot.s >= lo && (foot.s < hi || (closed_end && foot.s == hi));
    }
    const double r = NonNegativeRemainder(foot.s - lo, chain.length), w = hi - lo;
    return r < w || (closed_end && r == w);
  };
  for (const bool closed_end : {false, true})
  {
    for (const auto i : owner_stations)
    {
      if (stations.chain[i] == foot.chain && holds(i, closed_end))
      {
        return i;
      }
    }
  }
  return kFootCellNone;
}

int ScaleExponent(double max_abs)
{
  if (!(max_abs >= 0.0) || !std::isfinite(max_abs))
  {
    throw std::invalid_argument("ScaleExponent: not a finite magnitude");
  }
  if (max_abs < std::numeric_limits<double>::min())
  {
    return std::numeric_limits<double>::min_exponent - 1;
  }
  int e = 0;
  std::frexp(max_abs, &e);  // max_abs = f 2^e, f in [0.5, 1): max_abs < 2^e
  return e;
}

ExactAccumulator::ExactAccumulator(int scale_exponent) : e(scale_exponent) {}

void ExactAccumulator::Add(double term)
{
  if (!std::isfinite(term))
  {
    throw std::invalid_argument("ExactAccumulator::Add: a term is not finite");
  }
  if (term == 0.0)
  {
    return;
  }
  int ex = 0;
  const double f = std::frexp(std::fabs(term), &ex);  // |term| = f 2^ex, f in [0.5, 1)
  if (ex > e)
  {
    throw std::invalid_argument("ExactAccumulator::Add: a term at or above the scale");
  }
  const auto M = static_cast<std::uint64_t>(std::ldexp(f, 53));  // exact, below 2^53
  const int k = ex - 53 - (e - 128);  // |term| = M 2^k units of 2^(e - 128); k <= 75
  UInt128 v = 0;
  if (k >= 0)
  {
    v = static_cast<UInt128>(M) << k;
  }
  else if (k > -64)
  {
    v = M >> (-k);  // the tail below the unit is dropped
  }
  const std::int64_t sign = (term < 0.0) ? -1 : 1;
  for (int j = 0; j < 4; j++)
  {
    limb[j] += sign * static_cast<std::int64_t>((v >> (32 * j)) & 0xffffffffu);
  }
  if (++adds == (std::int64_t(1) << 30))
  {
    Normalize();
  }
}

void ExactAccumulator::Normalize()
{
  for (int j = 0; j < 3; j++)
  {
    const std::int64_t carry = limb[j] >> 32;  // floor(limb / 2^32): an arithmetic shift
    limb[j] -= carry * (std::int64_t(1) << 32);
    limb[j + 1] += carry;
  }
  if (limb[3] >= (std::int64_t(1) << 62) || limb[3] <= -(std::int64_t(1) << 62))
  {
    throw std::invalid_argument("ExactAccumulator: the carry headroom is exhausted");
  }
  adds = 0;
}

void ExactAccumulator::Merge(const ExactAccumulator &other)
{
  if (other.e != e)
  {
    throw std::invalid_argument("ExactAccumulator::Merge: two scales");
  }
  const auto o = other.Limbs();
  Normalize();
  for (int j = 0; j < 4; j++)
  {
    limb[j] += o[j];
  }
  Normalize();
}

std::array<std::int64_t, 4> ExactAccumulator::Limbs() const
{
  ExactAccumulator c = *this;
  c.Normalize();
  return c.limb;
}

ExactAccumulator ExactAccumulator::FromLimbs(int scale_exponent,
                                             const std::array<std::int64_t, 4> &limbs)
{
  ExactAccumulator a(scale_exponent);
  a.limb = limbs;
  a.Normalize();
  return a;
}

double ExactAccumulator::Value() const
{
  const auto L = Limbs();  // V = L3 2^96 + lo, lo = L2 2^64 + L1 2^32 + L0 < 2^96
  using U128 = UInt128;
  const U128 lo = (static_cast<U128>(L[2]) << 64) | (static_cast<U128>(L[1]) << 32) |
                  static_cast<U128>(L[0]);
  const bool negative = L[3] < 0;
  std::uint64_t H = static_cast<std::uint64_t>(L[3]);  // |V| = H 2^96 + mlo
  U128 mlo = lo;
  if (negative)
  {
    H = static_cast<std::uint64_t>(-L[3]) - ((lo != 0) ? 1 : 0);
    mlo = (lo != 0) ? (static_cast<U128>(1) << 96) - lo : 0;
  }
  const std::array<std::uint64_t, 3> w = {static_cast<std::uint64_t>(mlo),
                                          static_cast<std::uint64_t>(mlo >> 64) | (H << 32),
                                          H >> 32};
  const double m = RoundedMagnitude(w, e - 128);
  return negative ? -m : m;
}

double ExactSum(std::span<const double> terms)
{
  double max_abs = 0.0;
  for (const double t : terms)
  {
    max_abs = std::max(max_abs, std::fabs(t));
  }
  ExactAccumulator acc(ScaleExponent(max_abs));
  for (const double t : terms)
  {
    acc.Add(t);
  }
  return acc.Value();
}

}  // namespace palace::identv2::owners
