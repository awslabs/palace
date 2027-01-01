// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P3b, THE CLAIMS OF K4 (design note 8.4-8.6; base 13
// identv2/claims.py, shape.py:29-176; ruling P3B-R7): K2's own line, the sweep, the
// slivers. Compiled with floating-point contraction off (the contraction list of
// palace/CMakeLists.txt): every product and sum is rounded as written.

#include "identificationv2claims.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <utility>

namespace palace::identv2
{

namespace
{

// The point a + t d.
Point3 Along(const Point3 &a, double t, const Point3 &d)
{
  return {a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]};
}

// A chain's kept polyline unrolled (base 13 _unroll [shape.py:29-38]): on a loop of n kept
// nodes and length L, node j of any index in [-n, 2 n] is node j mod n of copy q = floor(j
// / n), at arclength s[j mod n] + q L; on an open chain the nodes 0 .. n - 1 as they are.
struct UnrolledChain
{
  const KeptPolyline &kept;
  std::int64_t n = 0;
  double L = 0.0;
  std::int64_t Wrap(std::int64_t j) const { return kept.loop ? ((j % n) + n) % n : j; }
  double S(std::int64_t j) const
  {
    const std::int64_t k = Wrap(j);
    return kept.loop ? kept.s[k] + static_cast<double>((j - k) / n) * L : kept.s[k];
  }
  const Point3 &X(std::int64_t j) const { return kept.x[Wrap(j)]; }
};

// W(s)'s end on one side (sgn +1 forward, -1 backward; base 13 local_extent
// [shape.py:151-174]) once the walk from the point p at arclength s stopped at node j: the
// arclength where the segment (j - 1, j) forward or (j, j + 1) backward leaves the ball of
// radius D about p when node j lies outside it, else node j's; at most arc away from s.
double WalkEnd(const UnrolledChain &c, std::int64_t first, std::int64_t last,
               const Point3 &p, double s, int sgn, std::int64_t j, double D, double arc)
{
  const std::int64_t ka = std::clamp(sgn > 0 ? j - 1 : j, first, last - 1);
  const Point3 &A = c.X(ka), &B = c.X(ka + 1);
  const double Lk = std::max(c.S(ka + 1) - c.S(ka), 1e-300);
  const Point3 u = {(B[0] - A[0]) / Lk, (B[1] - A[1]) / Lk, (B[2] - A[2]) / Lk};
  const Point3 w = Minus(A, p);
  const double bb = Dot(w, u), cc = Dot(w, w) - D * D;
  const double root = std::sqrt(std::max(bb * bb - cc, 0.0));
  const double exit_s = c.S(ka) + ((sgn > 0) ? -bb + root : -bb - root);
  const Point3 v = Minus(c.X(j), p);
  const bool outside = std::sqrt(Dot(v, v)) >= D;
  const double lim = (sgn > 0) ? s + arc : s - arc, at = outside ? exit_s : c.S(j);
  return (sgn > 0) ? std::min(at, lim) : std::max(at, lim);
}

// K2's presence of the own segment part at the piece-local position loc of the piece.
bool OwnPresentAt(const GammaPiece &piece, const KeptPolyline &kept, const ItemBuild &build,
                  std::int64_t part, double loc, double D, double tau_id)
{
  return OwnPartPresent(kept, piece.t0 + loc, Along(piece.p, loc, piece.u),
                        build.items.seg_a[part], build.items.seg_b[part],
                        build.seg_u0[part], build.seg_u1[part], D, tau_id);
}

// The rows of one list of intervals grouped by piece (a counting sort, stable): the rows of
// piece g are order[ptr[g]] .. order[ptr[g + 1] - 1].
struct RowsOfPiece
{
  std::vector<std::int64_t> ptr, order;
};
RowsOfPiece GroupRows(const std::vector<std::int64_t> &piece, std::size_t n_pieces)
{
  RowsOfPiece g{std::vector<std::int64_t>(n_pieces + 1, 0), {}};
  for (const std::int64_t p : piece)
  {
    g.ptr[p + 1]++;
  }
  for (std::size_t p = 0; p < n_pieces; p++)
  {
    g.ptr[p + 1] += g.ptr[p];
  }
  g.order.resize(piece.size());
  std::vector<std::int64_t> next(g.ptr.begin(), g.ptr.end() - 1);
  for (std::size_t r = 0; r < piece.size(); r++)
  {
    g.order[next[piece[r]]++] = static_cast<std::int64_t>(r);
  }
  return g;
}

// The run of one chain's runs (path order; on a loop they cover [a_0, a_0 + L]) holding the
// kept arclength t: the last starting at or before t (base 13 _smooth_at
// [claims.py:29-38]); on a loop a t at or beyond a_0 + L is read one length back. -1 when
// there is no run.
std::int32_t RunAt(const std::vector<ChainRun> &runs, bool loop, double L, double t)
{
  if (runs.empty())
  {
    return -1;
  }
  if (loop && t >= runs.front().a + L)
  {
    t -= L;
  }
  const auto above = std::upper_bound(runs.begin(), runs.end(), t,
                                      [](double x, const ChainRun &r) { return x < r.a; });
  return static_cast<std::int32_t>(above == runs.begin() ? 0 : (above - runs.begin()) - 1);
}

// Whether the contexts a and b of the sweep's table hold the same ids and trunc_cond.
bool SameContext(const ClaimSweep &w, std::int64_t a, std::int64_t b)
{
  const auto ids = w.context_ids.begin();
  return a == b || (w.context_trunc_cond[a] == w.context_trunc_cond[b] &&
                    std::equal(ids + w.context_ptr[a], ids + w.context_ptr[a + 1],
                               ids + w.context_ptr[b], ids + w.context_ptr[b + 1]));
}

// The cuts that are no interval's end (base 13 sweep [claims.py:63-75]): the ends of every
// run of every chain (wrapped into [0, L] on a loop), on the chain's last piece starting at
// or before them, and K2's cuts; sorted by (piece, s).
std::vector<std::pair<std::int64_t, double>>
RunAndOwnCuts(const std::vector<GammaPiece> &pieces, const std::vector<KeptPolyline> &kept,
              const std::vector<std::vector<ChainRun>> &runs, const OwnCuts &own)
{
  std::vector<std::pair<std::int64_t, double>> cuts;
  for (std::size_t f = 0, e = 0; f < pieces.size(); f = e)
  {
    const std::int32_t c = pieces[f].chain;
    for (e = f; e < pieces.size() && pieces[e].chain == c; e++)
    {
    }
    const double L = kept[c].s.back();
    for (const ChainRun &r : runs[c])
    {
      for (double t : {r.a, r.b})
      {
        t = (kept[c].loop && t < 0.0) ? t + L : ((kept[c].loop && t > L) ? t - L : t);
        const auto above =
            std::upper_bound(pieces.begin() + f, pieces.begin() + e, t,
                             [](double x, const GammaPiece &p) { return x < p.t0; });
        const std::size_t k =
            (above == pieces.begin() + f) ? f : (above - pieces.begin()) - 1;
        cuts.emplace_back(static_cast<std::int64_t>(k), t - pieces[k].t0);
      }
    }
  }
  for (std::size_t j = 0; j < own.piece.size(); j++)
  {
    cuts.emplace_back(own.piece[j], own.s[j]);
  }
  std::sort(cuts.begin(), cuts.end());
  return cuts;
}

// The ends of the rows of piece g in one list, clipped to [0, L], appended to cut.
void AddRowEnds(std::vector<double> &cut, const RowsOfPiece &rows, const PartIntervals &iv,
                std::size_t g, double L)
{
  for (std::int64_t j = rows.ptr[g]; j < rows.ptr[g + 1]; j++)
  {
    cut.push_back(std::clamp(iv.lo[rows.order[j]], 0.0, L));
    cut.push_back(std::clamp(iv.hi[rows.order[j]], 0.0, L));
  }
}

// The covers (sub-interval q of the piece, id) of piece g's rows of one list: a row covers
// the sub-intervals between its clipped ends (both cuts: exact), each where keep(part,
// midpoint) holds (K2's presence on an own row; else true).
template <typename IdOf, typename Keep>
void AddCovers(std::vector<std::pair<std::int64_t, std::int32_t>> &cover,
               const std::vector<double> &cut, const RowsOfPiece &rows,
               const PartIntervals &iv, std::size_t g, double L, IdOf id_of, Keep keep)
{
  for (std::int64_t j = rows.ptr[g]; j < rows.ptr[g + 1]; j++)
  {
    const std::int64_t r = rows.order[j];
    const auto at = [&](double s)
    {
      return std::lower_bound(cut.begin(), cut.end(), std::clamp(s, 0.0, L)) - cut.begin();
    };
    for (std::int64_t q = at(iv.lo[r]), e = at(iv.hi[r]); q < e; q++)
    {
      if (keep(iv.part[r], (cut[q] + cut[q + 1]) / 2.0))
      {
        cover.emplace_back(q, id_of(iv.part[r]));
      }
    }
  }
}

// The index of a sub-interval's filtered context in the sweep's table: the last one's when
// it holds the same ids and trunc_cond, else a new entry.
std::int64_t TableContext(ClaimSweep &w, const FilteredContext &fc)
{
  const std::int64_t n = static_cast<std::int64_t>(w.context_trunc_cond.size());
  const auto ids = w.context_ids.begin();
  if (n > 0 && w.context_trunc_cond[n - 1] == fc.trunc_cond &&
      std::equal(ids + w.context_ptr[n - 1], ids + w.context_ptr[n], fc.ids.begin(),
                 fc.ids.end()))
  {
    return n - 1;
  }
  w.context_ids.insert(w.context_ids.end(), fc.ids.begin(), fc.ids.end());
  w.context_ptr.push_back(static_cast<std::int64_t>(w.context_ids.size()));
  w.context_trunc_cond.push_back(fc.trunc_cond);
  return n;
}

// The claims (base 13 _assemble [claims.py:334-346]): a new claim where the chain, the run
// or the context changes from the sub-interval before (contents compared: a sliver that
// took a neighbour's context holds that neighbour's entry).
void AssembleClaims(ClaimSweep &w, const std::vector<GammaPiece> &pieces)
{
  const std::size_t n = w.sub_piece.size();
  w.sub_claim.resize(n);
  for (std::size_t i = 0; i < n; i++)
  {
    const GammaPiece &pc = pieces[w.sub_piece[i]];
    if (i == 0 || pieces[w.sub_piece[i - 1]].chain != pc.chain ||
        w.sub_run[i - 1] != w.sub_run[i] ||
        !SameContext(w, w.sub_context[i - 1], w.sub_context[i]))
    {
      w.chain.push_back(pc.chain);
      w.run.push_back(w.sub_run[i]);
      w.context.push_back(w.sub_context[i]);
      w.t0.push_back(pc.t0 + w.sub_s0[i]);
      w.t1.push_back(0.0);
    }
    w.t1.back() = pc.t0 + w.sub_s1[i];
    w.sub_claim[i] = static_cast<std::int64_t>(w.chain.size()) - 1;
  }
}

// A loop's last claim joins its first when both have one run and one context (base 13
// [claims.py:347-358]): the first then starts at the last's t0 - L; the claims renumbered.
void JoinLoopEnds(ClaimSweep &w, const std::vector<KeptPolyline> &kept)
{
  std::vector<std::int64_t> id(w.chain.size());
  std::size_t m = 0;
  for (std::size_t f = 0, e = 0; f < w.chain.size(); f = e)
  {
    for (e = f; e < w.chain.size() && w.chain[e] == w.chain[f]; e++)
    {
    }
    const std::size_t l = e - 1;
    const KeptPolyline &kp = kept[w.chain[f]];
    const bool join = kp.loop && l > f && w.run[f] == w.run[l] &&
                      SameContext(w, w.context[f], w.context[l]);
    if (join)
    {
      w.t0[f] = w.t0[l] - kp.s.back();
    }
    for (std::size_t k = f; k < e; k++)
    {
      if (join && k == l)
      {
        id[k] = id[f];
        continue;
      }
      w.chain[m] = w.chain[k];
      w.run[m] = w.run[k];
      w.context[m] = w.context[k];
      w.t0[m] = w.t0[k];
      w.t1[m] = w.t1[k];
      id[k] = static_cast<std::int64_t>(m++);
    }
  }
  w.chain.resize(m);
  w.run.resize(m);
  w.context.resize(m);
  w.t0.resize(m);
  w.t1.resize(m);
  for (std::int64_t &c : w.sub_claim)
  {
    c = id[c];
  }
}

}  // namespace

// Whether segment part of ItemSet is OWN to the piece (K2): a LINE / BENT part (its kept
// arclength ends finite) of the piece's own chain.
bool IsOwnPart(const GammaPiece &piece, const ItemBuild &build, std::int64_t part)
{
  return std::isfinite(build.seg_u0[part]) &&
         build.item_chain[build.items.seg_item[part]] == piece.chain;
}

std::array<double, 2> LocalExtent(const KeptPolyline &kept, double s, double D)
{
  const std::int64_t n = static_cast<std::int64_t>(kept.x.size());
  if (n < 2)
  {
    return {0.0, 0.0};
  }
  const UnrolledChain c{kept, n, kept.s.back()};
  const std::int64_t first = kept.loop ? -n : 0, last = kept.loop ? 2 * n : n - 1;
  // The segment holding s: the last node at or before it, in [first, last - 1].
  std::int64_t lo = first, hi = last - 1;
  while (lo < hi)
  {
    const std::int64_t mid = lo + (hi - lo + 1) / 2;
    (c.S(mid) <= s) ? lo = mid : hi = mid - 1;
  }
  const std::int64_t i = lo;
  const double Li = std::max(c.S(i + 1) - c.S(i), 1e-300);
  const Point3 &A = c.X(i), &B = c.X(i + 1);
  const Point3 p =
      Along(A, s - c.S(i), {(B[0] - A[0]) / Li, (B[1] - A[1]) / Li, (B[2] - A[2]) / Li});
  const double arc = kept.loop ? std::min(2.0 * D, c.L / 2.0) : 2.0 * D;
  // The walk each way to its first node far (D or more from p), arc or more away in
  // arclength, or at the unrolled range's end (base 13 _sample_ranges [shape.py:70-95]).
  const auto stops = [&](std::int64_t j, bool at_end)
  {
    const Point3 v = Minus(c.X(j), p);
    return std::sqrt(Dot(v, v)) >= D || std::abs(c.S(j) - s) >= arc || at_end;
  };
  std::int64_t jf = i + 1, jb = i;
  while (!stops(jf, jf >= last))
  {
    jf++;
  }
  while (!stops(jb, jb <= first))
  {
    jb--;
  }
  double fwd = WalkEnd(c, first, last, p, s, 1, jf, D, arc),
         bwd = WalkEnd(c, first, last, p, s, -1, jb, D, arc);
  if (!kept.loop)
  {
    fwd = std::min(fwd, kept.s.back());
    bwd = std::max(bwd, kept.s.front());
  }
  return {std::max(s - bwd, 0.0), std::max(fwd - s, 0.0)};
}

bool OwnPartPresent(const KeptPolyline &kept, double s, const Point3 &x, const Point3 &A,
                    const Point3 &B, double u0, double u1, double D, double tau_id)
{
  const auto [a, b] = LocalExtent(kept, s, D);
  const double L = kept.s.back();
  if (kept.loop && a + b >= L - tau_id)
  {
    return false;
  }
  // [u0, u1] less W(s) and, on a loop, its copies shifted by -L and +L: at most 8 parts.
  std::array<std::array<double, 2>, 8> part{}, next{};
  part[0] = {u0, u1};
  std::size_t m = 1;
  for (int k = -1; k <= 1; k++)
  {
    if (!kept.loop && k != 0)
    {
      continue;
    }
    const double shift = kept.loop ? static_cast<double>(k) * L : 0.0;
    const double wlo = s - a + shift, whi = s + b + shift;
    std::size_t q = 0;
    for (std::size_t j = 0; j < m; j++)
    {
      const auto [lo, hi] = part[j];
      if (std::min(hi, wlo) > lo)
      {
        next[q++] = {lo, std::min(hi, wlo)};
      }
      if (hi > std::max(lo, whi))
      {
        next[q++] = {std::max(lo, whi), hi};
      }
    }
    part = next;
    m = q;
  }
  // The remainder's distance to x: its parts on [A, B] by their kept arclength.
  const double span = std::max(u1 - u0, 1e-300);
  const Point3 d = Minus(B, A);
  double best = std::numeric_limits<double>::infinity();
  for (std::size_t j = 0; j < m; j++)
  {
    const Point3 P0 = Along(A, (part[j][0] - u0) / span, d),
                 P1 = Along(A, (part[j][1] - u0) / span, d);
    best = std::min(best, SegmentDistance(x, P0, P1));
  }
  return best < D - tau_id;
}

OwnRowCuts OwnRowCutsOf(const GammaPiece &pc, const KeptPolyline &kp, const OwnRowPart &own,
                        double row_lo, double row_hi, double D, double tau_id)
{
  OwnRowCuts out;
  const auto present = [&](double loc)
  {
    return OwnPartPresent(kp, pc.t0 + loc, Along(pc.p, loc, pc.u), own.a, own.b, own.u0,
                          own.u1, D, tau_id);
  };
  const double lo = std::clamp(row_lo, 0.0, pc.L), hi = std::clamp(row_hi, 0.0, pc.L);
  const auto n =
      std::max<std::int64_t>(
          static_cast<std::int64_t>(std::ceil(((hi - lo) - tau_id) / (D / 16.0))), 1) +
      1;
  const auto at = [&](std::int64_t i)
  { return lo + (static_cast<double>(i) / static_cast<double>(n - 1)) * (hi - lo); };
  bool prev = present(at(0));
  for (std::int64_t i = 1; i < n; i++)
  {
    const bool cur = present(at(i));
    if (cur != prev)
    {
      // The change bisected to round-off: the bracket [a, b] keeps prev at a.
      double a = at(i - 1), b = at(i);
      for (int k = 0; k < 200; k++)
      {
        const double m = 0.5 * (a + b);
        if (!(m > a && m < b))
        {
          break;
        }
        (present(m) == prev) ? a = m : b = m;
      }
      out.s.push_back(0.5 * (a + b));
      out.changed = true;
    }
    prev = cur;
  }
  return out;
}

OwnCuts OwnChainCuts(const std::vector<GammaPiece> &pieces,
                     const std::vector<KeptPolyline> &kept, const ItemBuild &build,
                     const PartIntervals &segment, double D, double tau_id)
{
  OwnCuts out;
  for (std::size_t r = 0; r < segment.piece.size(); r++)
  {
    const GammaPiece &pc = pieces[segment.piece[r]];
    const std::int64_t part = segment.part[r];
    if (!IsOwnPart(pc, build, part))
    {
      continue;
    }
    out.own_rows++;
    const OwnRowCuts row = OwnRowCutsOf(pc, kept[pc.chain],
                                        {build.items.seg_a[part], build.items.seg_b[part],
                                         build.seg_u0[part], build.seg_u1[part]},
                                        segment.lo[r], segment.hi[r], D, tau_id);
    for (const double s : row.s)
    {
      out.piece.push_back(segment.piece[r]);
      out.s.push_back(s);
    }
    out.changing_rows += row.changed;
  }
  return out;
}

void ResolveSlivers(ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                    const std::vector<KeptPolyline> &kept, double tau_id)
{
  const std::size_t n = w.sub_piece.size();
  const auto chain = [&](std::size_t i) { return pieces[w.sub_piece[i]].chain; };
  const auto sliver = [&](std::size_t i) { return w.sub_s1[i] - w.sub_s0[i] <= tau_id; };
  const auto same = [&](std::int64_t x, std::size_t r)
  {
    return w.sub_run[x] == w.sub_run[r] &&
           SameContext(w, w.sub_context[x], w.sub_context[r]);
  };
  // Per sub-interval its source (itself unless a sliver); per split one its piece-local
  // point and the right part's source (the left part's is src).
  std::vector<std::int64_t> src(n);
  for (std::size_t i = 0; i < n; i++)
  {
    src[i] = static_cast<std::int64_t>(i);
  }
  std::map<std::size_t, std::pair<double, std::int64_t>> split;
  for (std::size_t f = 0, e = 0; f < n; f = e)
  {
    for (e = f; e < n && chain(e) == chain(f); e++)
    {
    }
    const bool loop = kept[chain(f)].loop;
    for (std::size_t i = f, j = f; i < e; i = j + 1)
    {
      for (j = i; j < e && !sliver(j); j++)
      {
      }
      if (j == e)
      {
        break;
      }
      for (i = j; j + 1 < e && sliver(j + 1); j++)
      {
      }
      const std::int64_t lft = (i > f) ? static_cast<std::int64_t>(i) - 1
                                       : ((loop && !sliver(e - 1)) ? e - 1 : -1);
      const std::int64_t rgt =
          (j + 1 < e) ? static_cast<std::int64_t>(j) + 1 : ((loop && !sliver(f)) ? f : -1);
      const auto all = [&](std::int64_t x)
      {
        bool ok = x >= 0;
        for (std::size_t r = i; ok && r <= j; r++)
        {
          ok = same(x, r);
        }
        return ok;
      };
      w.sliver_runs++;
      if (lft < 0 && rgt < 0)
      {
        continue;  // no neighbour: unchanged
      }
      // The one neighbour whose context and run every sliver has, else the only neighbour.
      const std::int64_t one =
          all(lft) ? lft
                   : (all(rgt) ? rgt : ((lft < 0 || rgt < 0) ? std::max(lft, rgt) : -1));
      if (one >= 0)
      {
        for (std::size_t r = i; r <= j; r++)
        {
          src[r] = one;
        }
        continue;
      }
      // Split at the run's exact half-length; base 13's point (the midpoint of the
      // sub-interval where the cumulative length first reaches half) counted when farther.
      const auto at = [&](std::size_t r, double x)
      { return pieces[w.sub_piece[r]].t0 + x; };
      const double mid = (at(i, w.sub_s0[i]) + at(j, w.sub_s1[j])) / 2.0;
      double total = 0.0, cum = 0.0;
      for (std::size_t r = i; r <= j; r++)
      {
        total += w.sub_s1[r] - w.sub_s0[r];
      }
      std::size_t mb = j;
      for (std::size_t r = i; r <= j && mb == j; r++)
      {
        cum += w.sub_s1[r] - w.sub_s0[r];
        mb = (cum >= 0.5 * total) ? r : j;
      }
      w.sliver_splits++;
      w.sliver_splits_moved +=
          std::abs(at(mb, (w.sub_s0[mb] + w.sub_s1[mb]) / 2.0) - mid) > tau_id;
      for (std::size_t r = i; r <= j; r++)
      {
        const double m = mid - pieces[w.sub_piece[r]].t0;
        src[r] = (m <= w.sub_s0[r]) ? rgt : lft;
        if (m > w.sub_s0[r] && m < w.sub_s1[r])
        {
          split[r] = {m, rgt};
        }
      }
    }
  }
  if (w.sliver_runs == 0)
  {
    return;
  }
  // The sub-intervals rebuilt: each with its source's run and context, a split one twice.
  const std::vector<std::int64_t> piece = std::move(w.sub_piece),
                                  ctx = std::move(w.sub_context);
  const std::vector<double> s0 = std::move(w.sub_s0), s1 = std::move(w.sub_s1);
  const std::vector<std::int32_t> run = std::move(w.sub_run);
  w.sub_piece.clear();
  w.sub_context.clear();
  w.sub_s0.clear();
  w.sub_s1.clear();
  w.sub_run.clear();
  const auto push = [&](std::size_t i, double a, double b, std::int64_t from)
  {
    w.sub_piece.push_back(piece[i]);
    w.sub_s0.push_back(a);
    w.sub_s1.push_back(b);
    w.sub_run.push_back(run[from]);
    w.sub_context.push_back(ctx[from]);
  };
  for (std::size_t i = 0; i < n; i++)
  {
    const auto at = split.find(i);
    const double m = (at == split.end()) ? s1[i] : at->second.first;
    push(i, s0[i], m, src[i]);
    if (at != split.end())
    {
      push(i, m, s1[i], at->second.second);
    }
  }
}
ClaimSweep SweepClaims(const std::vector<GammaPiece> &pieces,
                       const std::vector<KeptPolyline> &kept,
                       const std::vector<std::vector<ChainRun>> &runs,
                       const ItemBuild &build, const ContextIntervals &intervals,
                       const ImageSet &images, const ImageFilter &filter, double D,
                       double tau_id, const OwnCuts *own_cuts)
{
  ClaimSweep w;
  const OwnCuts own = (own_cuts != nullptr)
                          ? *own_cuts
                          : OwnChainCuts(pieces, kept, build, intervals.segment, D, tau_id);
  w.own_rows = own.own_rows;
  w.own_changing_rows = own.changing_rows;
  w.own_cuts = static_cast<std::int64_t>(own.piece.size());
  const auto extra = RunAndOwnCuts(pieces, kept, runs, own);
  const RowsOfPiece seg = GroupRows(intervals.segment.piece, pieces.size()),
                    tri = GroupRows(intervals.triangle.piece, pieces.size()),
                    img = GroupRows(images.intervals.piece, pieces.size());
  std::vector<double> cut;
  std::vector<std::pair<std::int64_t, std::int32_t>> cover;
  std::vector<std::int32_t> ids;
  for (std::size_t g = 0, x = 0; g < pieces.size(); g++)
  {
    const GammaPiece &pc = pieces[g];
    cut.assign({0.0, pc.L});
    for (; x < extra.size() && extra[x].first == static_cast<std::int64_t>(g); x++)
    {
      cut.push_back(std::clamp(extra[x].second, 0.0, pc.L));
    }
    AddRowEnds(cut, seg, intervals.segment, g, pc.L);
    AddRowEnds(cut, tri, intervals.triangle, g, pc.L);
    AddRowEnds(cut, img, images.intervals, g, pc.L);
    std::sort(cut.begin(), cut.end());
    cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
    // The covers: K2 on the own segment rows at each sub-interval's midpoint.
    cover.clear();
    const KeptPolyline &kp = kept[pc.chain];
    const auto own_keep = [&](std::int64_t part, double mid)
    {
      const bool kept_here =
          !IsOwnPart(pc, build, part) || OwnPresentAt(pc, kp, build, part, mid, D, tau_id);
      w.own_left_out += !kept_here;
      return kept_here;
    };
    const auto all = [](std::int64_t, double) { return true; };
    AddCovers(
        cover, cut, seg, intervals.segment, g, pc.L,
        [&](std::int64_t p) { return build.items.seg_item[p]; }, own_keep);
    AddCovers(
        cover, cut, tri, intervals.triangle, g, pc.L,
        [&](std::int64_t p) { return build.items.tri_item[p]; }, all);
    AddCovers(
        cover, cut, img, images.intervals, g, pc.L,
        [&](std::int64_t p) { return images.seg_owner[p]; }, all);
    std::sort(cover.begin(), cover.end());
    cover.erase(std::unique(cover.begin(), cover.end()), cover.end());
    // Each sub-interval: its sorted ids filtered by K5, its context, its run.
    for (std::size_t q = 0, c = 0; q + 1 < cut.size(); q++)
    {
      ids.clear();
      for (; c < cover.size() && cover[c].first == static_cast<std::int64_t>(q); c++)
      {
        ids.push_back(cover[c].second);
      }
      w.sub_piece.push_back(static_cast<std::int64_t>(g));
      w.sub_s0.push_back(cut[q]);
      w.sub_s1.push_back(cut[q + 1]);
      w.sub_context.push_back(TableContext(w, FilterImages(filter, ids)));
      w.sub_run.push_back(
          RunAt(runs[pc.chain], kp.loop, kp.s.back(), pc.t0 + (cut[q] + cut[q + 1]) / 2.0));
    }
  }
  ResolveSlivers(w, pieces, kept, tau_id);
  AssembleClaims(w, pieces);
  JoinLoopEnds(w, kept);
  return w;
}

ClaimSweep SplitClaims(const ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                       const std::vector<KeptPolyline> &kept,
                       const std::vector<std::vector<double>> &cuts, double tau_id,
                       std::vector<std::int64_t> &parent)
{
  ClaimSweep out = w;
  out.sub_piece.clear();
  out.sub_s0.clear();
  out.sub_s1.clear();
  out.sub_run.clear();
  out.sub_context.clear();
  out.sub_claim.clear();
  out.chain.clear();
  out.run.clear();
  out.context.clear();
  out.t0.clear();
  out.t1.clear();
  parent.clear();
  // The new claims: each parent's parts between its ends and its cuts, in order.
  std::vector<std::int64_t> first(w.chain.size());
  for (std::size_t c = 0; c < w.chain.size(); c++)
  {
    first[c] = static_cast<std::int64_t>(out.chain.size());
    double a = w.t0[c];
    for (std::size_t k = 0; k <= cuts[c].size(); k++)
    {
      const double b = (k < cuts[c].size()) ? cuts[c][k] : w.t1[c];
      out.chain.push_back(w.chain[c]);
      out.run.push_back(w.run[c]);
      out.context.push_back(w.context[c]);
      out.t0.push_back(a);
      out.t1.push_back(b);
      parent.push_back(static_cast<std::int64_t>(c));
      a = b;
    }
  }
  // The sub-intervals: in the claim's unwrapped arclength [a, b], split at the cuts inside,
  // each part in the new claim holding its midpoint (the cuts below it counted).
  const auto push = [&](std::size_t j, double s0, double s1, std::int64_t claim)
  {
    out.sub_piece.push_back(w.sub_piece[j]);
    out.sub_s0.push_back(s0);
    out.sub_s1.push_back(s1);
    out.sub_run.push_back(w.sub_run[j]);
    out.sub_context.push_back(w.sub_context[j]);
    out.sub_claim.push_back(claim);
  };
  for (std::size_t j = 0; j < w.sub_piece.size(); j++)
  {
    const std::int64_t c = w.sub_claim[j];
    const std::vector<double> &cs = cuts[c];
    const double t0 = pieces[w.sub_piece[j]].t0, L = kept[w.chain[c]].s.back();
    const double shift = (w.t0[c] < 0.0 && t0 + w.sub_s0[j] >= w.t1[c] - tau_id) ? -L : 0.0;
    const double a = t0 + w.sub_s0[j] + shift, b = t0 + w.sub_s1[j] + shift;
    double s0 = w.sub_s0[j], e0 = a;
    for (auto x = std::upper_bound(cs.begin(), cs.end(), a); x != cs.end() && *x < b; x++)
    {
      const double s1 = w.sub_s0[j] + (*x - a);
      push(j, s0, s1,
           first[c] +
               (std::lower_bound(cs.begin(), cs.end(), (e0 + *x) / 2.0) - cs.begin()));
      s0 = s1;
      e0 = *x;
    }
    push(j, s0, w.sub_s1[j],
         first[c] + (std::lower_bound(cs.begin(), cs.end(), (e0 + b) / 2.0) - cs.begin()));
  }
  return out;
}

}  // namespace palace::identv2
