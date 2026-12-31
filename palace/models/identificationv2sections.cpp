// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2sections.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include "models/identificationv2spread.hpp"

namespace palace::identv2
{

namespace
{

// a / max(|a|, 1e-300) (base 13's guard).
Point3 Unit(const Point3 &a)
{
  const double n = std::max(std::sqrt(Dot(a, a)), 1e-300);
  return {a[0] / n, a[1] / n, a[2] / n};
}

// numpy's floating mod: the result has the sign of b (a loop's position in [0, L)).
double PyMod(double a, double b)
{
  double m = std::fmod(a, b);
  if (m != 0.0 && ((b < 0.0) != (m < 0.0)))
  {
    m += b;
  }
  return (m == 0.0) ? std::copysign(0.0, b) : m;
}

// K2's remainders of an own part [u0, u1] outside [W0, W1] shifted by -L, 0, +L in that
// order (on a loop; 0 only on an open chain), each kept while longer than tau_id (base 13
// own_window_parts); none for NaN ends.
std::vector<std::array<double, 2>> OwnRemainders(double u0, double u1, double W0, double W1,
                                                 double L, bool loop, double tau_id)
{
  std::vector<std::array<double, 2>> rem = {{u0, u1}}, next;
  for (const double k : {-1.0, 0.0, 1.0})
  {
    next.clear();
    const bool cut = loop || k == 0.0;
    const double wl = cut ? W0 + k * L : std::numeric_limits<double>::infinity();
    const double wh = cut ? W1 + k * L : std::numeric_limits<double>::infinity();
    for (const auto &[r0, r1] : rem)
    {
      for (const std::array<double, 2> r :
           {std::array{r0, std::min(r1, wl)}, std::array{std::max(r0, wh), r1}})
      {
        if (r[1] > r[0] + tau_id)
        {
          next.push_back(r);
        }
      }
    }
    std::swap(rem, next);
  }
  return rem;
}

// The nearest of the crossings found (14.2 P2, P11; W-c5-2), staged so that the answer does
// not depend on their order: within tau_id of the smallest distance, then of the smallest
// |d_nm|, then of the smallest |d_nz|; of those the largest (d_nz, d_nm).
struct Candidate
{
  double dist;
  std::array<double, 2> d;
};
S2Crossing Nearest(std::vector<Candidate> &c, double tau_id)
{
  S2Crossing out;
  if (c.empty())
  {
    return out;
  }
  const auto keep_within = [&](auto value)
  {
    double m = std::numeric_limits<double>::infinity();
    for (const Candidate &x : c)
    {
      m = std::min(m, value(x));
    }
    std::erase_if(c, [&](const Candidate &x) { return value(x) > m + tau_id; });
  };
  keep_within([](const Candidate &x) { return x.dist; });
  out.found = true;
  if (c.size() == 1)
  {
    out.d = c[0].d;
    return out;
  }
  const std::vector<Candidate> near = c;
  keep_within([](const Candidate &x) { return std::abs(x.d[0]); });
  keep_within([](const Candidate &x) { return std::abs(x.d[1]); });
  const Candidate best =
      *std::max_element(c.begin(), c.end(), [](const Candidate &x, const Candidate &y)
                        { return (x.d[1] != y.d[1]) ? x.d[1] < y.d[1] : x.d[0] < y.d[0]; });
  out.d = best.d;
  out.tie = std::any_of(near.begin(), near.end(),
                        [&](const Candidate &x)
                        {
                          return std::abs(x.d[0] - best.d[0]) > tau_id ||
                                 std::abs(x.d[1] - best.d[1]) > tau_id;
                        });
  return out;
}

// Every crossing of the segments `which` with the normal plane (frame F) at X (P3B-R16's
// sign test), then the nearest.
S2Crossing CrossingAt(const Point3 &X, const std::array<Point3, 3> &F, const S2Segments &s,
                      std::span<const std::int64_t> which, double reach, double tau_id,
                      std::vector<Candidate> &found)
{
  found.clear();
  const auto offer = [&](const Point3 &Y)
  {
    const Point3 V = Minus(Y, X);
    const double dist = std::sqrt(Dot(V, V));
    if (dist > tau_id && dist <= reach + tau_id)
    {
      found.push_back({dist, {Dot(V, F[1]), Dot(V, F[2])}});
    }
  };
  for (const std::int64_t j : which)
  {
    const Point3 &A = s.a[j], &B = s.b[j];
    const double sa = Dot(F[0], Minus(A, X)), sb = Dot(F[0], Minus(B, X));
    if ((sa > 0.0 && sb > 0.0) || (sa < 0.0 && sb < 0.0))
    {
      continue;
    }
    const double len = std::sqrt(Dot(Minus(B, A), Minus(B, A)));
    const auto inside = [&](double w)
    { return w * len >= s.lo[j] - tau_id && w * len <= s.hi[j] + tau_id; };
    const double w = (sa == sb) ? 0.0 : sa / (sa - sb);
    if (inside(w))
    {
      offer({(1.0 - w) * A[0] + w * B[0], (1.0 - w) * A[1] + w * B[1],
             (1.0 - w) * A[2] + w * B[2]});
    }
    if (sa == 0.0 && sb == 0.0 && inside(1.0))
    {
      offer(B);
    }
  }
  return Nearest(found, tau_id);
}

}  // namespace

Point3 OwnLine::At(double q) const
{
  const std::vector<double> &s = kept->s;
  const double L = s.back();
  q = kept->loop ? PyMod(q, L) : std::clamp(q, 0.0, L);
  const auto node = [&](std::size_t j) -> const Point3 &
  { return kept->x[j % kept->x.size()]; };
  if (q <= s.front() || s.size() == 1)
  {
    return node(0);
  }
  const std::size_t j = std::upper_bound(s.begin(), s.end(), q) - s.begin() - 1;
  if (j + 1 >= s.size() || s[j] == q)
  {
    return node(j);
  }
  // np.interp's form: slope (y1 - y0) / (s1 - s0), then slope (q - s0) + y0.
  Point3 out;
  for (int i = 0; i < 3; i++)
  {
    const double slope = (node(j + 1)[i] - node(j)[i]) / (s[j + 1] - s[j]);
    out[i] = slope * (q - s[j]) + node(j)[i];
  }
  return out;
}

std::array<Point3, 3> OwnLine::Frame(double q) const
{
  const std::vector<double> &s = kept->s;
  const double L = s.back();
  double a = q - H, b = q + H;
  if (!kept->loop)
  {
    q = std::clamp(q, 0.0, L);
    a = std::max(q - H, 0.0);
    b = std::min(q + H, L);
  }
  const Point3 u = Unit(Minus(At(b), At(a)));
  const double qq = kept->loop ? PyMod(q, L) : q;
  const std::ptrdiff_t k = std::upper_bound(s.begin(), s.end(), qq) - s.begin() - 1;
  const Point3 &m = n_metal[std::clamp<std::ptrdiff_t>(k, 0, n_metal.size() - 1)];
  const double mu = Dot(m, u);
  const Point3 nm = Unit({m[0] - mu * u[0], m[1] - mu * u[1], m[2] - mu * u[2]});
  return {u, nm, Cross(u, nm)};
}

OwnLine OwnLineOf(const KeptPolyline &kept, std::vector<Point3> n_metal, double R)
{
  return {&kept, std::move(n_metal), kS2SecantR * R};
}

std::vector<Point3> KeptMetalNormals(const EdgeClassification &classification,
                                     const EdgeChain &chain)
{
  std::vector<Point3> out;
  const std::size_t n = chain.loop ? chain.kept.size() : chain.kept.size() - 1;
  for (std::size_t k = 0; k < n && !chain.kept.empty(); k++)
  {
    out.push_back(classification.n_metal[chain.piece[chain.kept[k]]]);
  }
  return out;
}

std::vector<double> ChainGrid(const KeptPolyline &kept, double a, double b, double step)
{
  const double L = kept.s.back(), tie = kGridTie * std::max(L, 1.0);
  a -= tie;
  b += tie;
  std::vector<double> g;
  if (!kept.loop)
  {
    for (double k = std::ceil(a / step); k <= std::floor(b / step); k += 1.0)
    {
      g.push_back(k * step);
    }
    return g;
  }
  const double K = std::ceil(L / step);
  for (double m = std::floor(a / L) - 1.0; m < std::floor(b / L) + 2.0; m += 1.0)
  {
    const double o = m * L;
    const double k1 = std::min(std::floor((b - o) / step) + 1.0, K - 1.0);
    for (double k = std::max(std::ceil((a - o) / step) - 1.0, 0.0); k <= k1; k += 1.0)
    {
      if (k * step < L && o + k * step >= a && o + k * step <= b)
      {
        g.push_back(o + k * step);
      }
    }
  }
  std::sort(g.begin(), g.end());
  return g;
}

S2Sources BuildS2Sources(const ItemBuild &build, const ImageSet &images)
{
  const ItemSet &items = build.items;
  S2Sources out;
  out.n_items = static_cast<std::int32_t>(items.kind.size());
  const std::size_t n = items.kind.size() + images.of_item.size();
  std::vector<std::vector<std::int64_t>> own(n), mirrored(n);
  for (std::size_t q = 0; q < items.seg_item.size(); q++)
  {
    own[items.seg_item[q]].push_back(static_cast<std::int64_t>(q));
  }
  for (std::size_t q = 0; q < images.seg_owner.size(); q++)
  {
    mirrored[images.seg_owner[q]].push_back(static_cast<std::int64_t>(q));
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t i = 0; i < n; i++)
  {
    const bool image = i >= items.kind.size();
    const std::uint8_t k = items.kind[image ? images.of_item[i - items.kind.size()] : i];
    const bool line = !image && (k == kItemLine || k == kItemBent);
    out.kind.push_back(k);
    out.chain.push_back(line ? build.item_chain[i] : -1);
    out.run.push_back(line ? build.item_index[i] : -1);
    for (const std::int64_t q : own[i])
    {
      out.a.push_back(items.seg_a[q]);
      out.b.push_back(items.seg_b[q]);
      out.u0.push_back(line ? build.seg_u0[q] : nan);
      out.u1.push_back(line ? build.seg_u1[q] : nan);
    }
    for (const std::int64_t q : mirrored[i])
    {
      out.a.push_back(images.seg_a[q]);
      out.b.push_back(images.seg_b[q]);
      out.u0.push_back(nan);
      out.u1.push_back(nan);
    }
    out.ptr.push_back(static_cast<std::int64_t>(out.a.size()));
  }
  return out;
}

S2Segments ItemSegmentsForClaim(const S2Sources &src, std::int32_t i, std::int32_t c,
                                double t0, double t1, const KeptPolyline &kept, double D,
                                double tau_id)
{
  S2Segments out;
  const bool own = src.chain[i] >= 0 && src.chain[i] == c;
  const double L = kept.s.back(), below_L = std::nextafter(L, 0.0);
  double W0 = 0.0, W1 = 0.0;
  if (own)
  {
    const double s1 = PyMod(t1, L);
    W0 = t0 - LocalExtent(kept, std::min(PyMod(t0, L), below_L), D)[0];
    W1 = t1 + LocalExtent(kept, std::min((s1 == 0.0) ? L - 1e-300 : s1, below_L), D)[1];
  }
  for (std::int64_t q = src.ptr[i]; q < src.ptr[i + 1]; q++)
  {
    const Point3 &A = src.a[q], &B = src.b[q];
    const double len = std::sqrt(Dot(Minus(B, A), Minus(B, A)));
    const auto add = [&](double lo, double hi)
    {
      out.a.push_back(A);
      out.b.push_back(B);
      out.lo.push_back(lo);
      out.hi.push_back(hi);
    };
    if (!own)
    {
      add(0.0, len);
      continue;
    }
    for (const auto &[r0, r1] :
         OwnRemainders(src.u0[q], src.u1[q], W0, W1, L, kept.loop, tau_id))
    {
      const double span = std::max(src.u1[q] - src.u0[q], 1e-300);
      add((r0 - src.u0[q]) / span * len, (r1 - src.u0[q]) / span * len);
    }
  }
  return out;
}

S2Crossing NearestCrossing(const OwnLine &own, double q, const S2Segments &segs,
                           double reach, double tau_id)
{
  std::vector<std::int64_t> all(segs.a.size());
  std::iota(all.begin(), all.end(), 0);
  std::vector<Candidate> found;
  return CrossingAt(own.At(q), own.Frame(q), segs, all, reach, tau_id, found);
}

namespace
{

// Sample positions on the own line with their points and frames, computed once a claim.
struct Samples
{
  std::vector<double> q;
  std::vector<Point3> X;
  std::vector<std::array<Point3, 3>> F;
};
Samples FramesAt(const OwnLine &own, std::vector<double> q)
{
  Samples s{std::move(q), {}, {}};
  for (const double x : s.q)
  {
    s.X.push_back(own.At(x));
    s.F.push_back(own.Frame(x));
  }
  return s;
}

// d at the samples (S2-1 / S2-8), through base 13's finder: per block of 512 samples only
// the segments whose box meets the block's box grown by reach + tau_id (a superset).
void ReadSamples(const Samples &s, const S2Segments &segs, double reach, double tau_id,
                 std::vector<std::uint8_t> &ok, std::vector<std::array<double, 2>> &d,
                 std::int64_t &ties)
{
  const std::vector<Point3> &X = s.X;
  ok.assign(X.size(), 0);
  d.assign(X.size(), {0.0, 0.0});
  std::vector<std::int64_t> which;
  std::vector<Candidate> found;
  for (std::size_t c0 = 0; c0 < X.size(); c0 += 512)
  {
    const std::size_t c1 = std::min(X.size(), c0 + 512);
    Point3 lo = {1e300, 1e300, 1e300}, hi = {-1e300, -1e300, -1e300};
    for (std::size_t i = c0; i < c1; i++)
    {
      for (int k = 0; k < 3; k++)
      {
        lo[k] = std::min(lo[k], X[i][k] - reach - tau_id);
        hi[k] = std::max(hi[k], X[i][k] + reach + tau_id);
      }
    }
    which.clear();
    for (std::size_t j = 0; j < segs.a.size(); j++)
    {
      bool meets = true;
      for (int k = 0; k < 3; k++)
      {
        meets = meets && std::max(segs.a[j][k], segs.b[j][k]) >= lo[k] &&
                std::min(segs.a[j][k], segs.b[j][k]) <= hi[k];
      }
      if (meets)
      {
        which.push_back(static_cast<std::int64_t>(j));
      }
    }
    for (std::size_t i = c0; i < c1 && !which.empty(); i++)
    {
      const S2Crossing x = CrossingAt(X[i], s.F[i], segs, which, reach, tau_id, found);
      ok[i] = x.found;
      d[i] = x.d;
      ties += x.tie;
    }
  }
}

double Kernel(double x, double st)
{
  const double z = std::abs(x) / st;
  return ((z < 1.0) ? 2.0 / 3.0 - z * z + 0.5 * z * z * z
                    : ((z < 2.0) ? (2.0 - z) * (2.0 - z) * (2.0 - z) / 6.0 : 0.0)) /
         st;
}

// d_S at q (S2-3 / S2-4): sum d K / sum K over the samples uo with a crossing within the
// kernel's support, in ascending arclength (14.2 P3); NaN where the sum of K is 0.
std::array<double, 2> SmoothedOffset(double q, std::span<const double> uo,
                                     std::span<const std::array<double, 2>> du, double st_k)
{
  const auto i0 = std::lower_bound(uo.begin(), uo.end(), q - 2.0 * st_k) - uo.begin();
  const auto i1 = std::upper_bound(uo.begin(), uo.end(), q + 2.0 * st_k) - uo.begin();
  double den = 0.0, n0 = 0.0, n1 = 0.0;
  for (auto i = i0; i < i1; i++)
  {
    const double K = Kernel(q - uo[i], st_k);
    den += K;
    n0 += K * du[i][0];
    n1 += K * du[i][1];
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  return (den > 0.0) ? std::array<double, 2>{n0 / den, n1 / den} : std::array{nan, nan};
}

// S2-5..S2-7 at the stations of out from the samples u0 (ok, d) and the crossings at the
// stations (at).
S2StationReading ReadKernel(S2StationReading &out, const std::vector<double> &u0,
                            const std::vector<std::uint8_t> &ok,
                            const std::vector<std::array<double, 2>> &d,
                            const std::vector<std::uint8_t> &at, double st_k, double e,
                            const S2Params &p)
{
  std::vector<double> uo, change;
  std::vector<std::array<double, 2>> du;
  for (std::size_t i = 0; i < u0.size(); i++)
  {
    if (ok[i])
    {
      uo.push_back(u0[i]);
      du.push_back(d[i]);
    }
    if (i + 1 < u0.size() && ok[i] != ok[i + 1])
    {
      change.push_back(u0[i]);
    }
  }
  const double h = std::sqrt(2.0) * kS2EllSR * p.R, gmax = p.gamma_max;
  for (std::size_t j = 0; j < out.station.size(); j++)
  {
    const double s = out.station[j];
    const auto a = SmoothedOffset(s - e, uo, du, st_k),
               b = SmoothedOffset(s + e, uo, du, st_k);
    const double g =
        std::sqrt((b[0] - a[0]) * (b[0] - a[0]) + (b[1] - a[1]) * (b[1] - a[1])) /
        (2.0 * e);
    out.gamma.push_back(g);
    out.d_s.push_back(SmoothedOffset(s, uo, du, st_k));
    out.verdict.push_back((!std::isfinite(g) || !at[j]) ? '-' : ((g <= gmax) ? 'S' : 'T'));
    bool band = std::isfinite(g) && std::abs(g - gmax) <= kS2BandRel * gmax;
    const auto c = std::lower_bound(change.begin(), change.end(), s);
    band = band || (c != change.end() && *c - s <= h) ||
           (c != change.begin() && s - *(c - 1) <= h);
    out.band.push_back(band);
  }
  return std::move(out);
}

// One item's record and its share of the claim's station flags (base 13 s2_items' loop):
// gamma -inf and off, span 0 where no station reads.
void AddItemReading(S2ClaimReading &out, const S2StationReading &r, std::int32_t i,
                    std::uint8_t kind)
{
  S2ItemRecord x{i, kind, {0.0, 0.0}, {0.0, 0.0}, -std::numeric_limits<double>::infinity()};
  std::array<double, 2> sum = {0.0, 0.0}, mn = {1e300, 1e300}, mx = {-1e300, -1e300};
  double n = 0.0;
  out.station = r.station;
  out.taper.resize(r.station.size(), 0);
  out.band.resize(r.station.size(), 0);
  out.taper_kinds.resize(r.station.size(), 0);
  for (std::size_t j = 0; j < r.station.size(); j++)
  {
    const bool has = r.verdict[j] != '-', T = r.verdict[j] == 'T';
    x.ok = x.ok && !T;
    x.band = x.band || (r.band[j] && has);
    out.taper[j] |= T;
    out.band[j] |= (r.band[j] && has);
    out.taper_kinds[j] |= T ? static_cast<std::uint8_t>(1u << kind) : 0;
    if (has)
    {
      n += 1.0;
      x.gamma = std::max(x.gamma, r.gamma[j]);
      for (int k = 0; k < 2; k++)
      {
        sum[k] += r.d_s[j][k];
        mn[k] = std::min(mn[k], r.d_s[j][k]);
        mx[k] = std::max(mx[k], r.d_s[j][k]);
      }
    }
  }
  x.seen = n > 0.0;
  for (int k = 0; k < 2 && x.seen; k++)
  {
    x.off[k] = sum[k] / n;
    x.span[k] = mx[k] - mn[k];
  }
  out.items.push_back(x);
  out.ties += r.ties;
}

// The pieces' ends snapped to the claim's within tau_id and their reasons (base 13's plan
// [strata6.py:93-105]): the smallest reason bit of the kinds reading 'T' at a station
// inside [a - tau_id, b + tau_id], else TAPER.
std::vector<TaperPiece> PieceReasons(const S2ClaimReading &r, std::vector<TaperPiece> out,
                                     double t0, double t1, double tau_id)
{
  if (!out.empty() && out.front().a - t0 <= tau_id)
  {
    out.front().a = t0;
  }
  if (!out.empty() && t1 - out.back().b <= tau_id)
  {
    out.back().b = t1;
  }
  const auto reason_of = [](int kind) -> std::uint8_t
  {
    return (kind == kItemLine)                  ? kReasonTaper
           : (kind == kItemF || kind == kItemW) ? kReasonMetal3D
           : (kind == kItemC)                   ? kReasonCut
                                                : kReasonFace;
  };
  for (TaperPiece &x : out)
  {
    std::uint8_t kinds = 0, reason = 255;
    for (std::size_t j = 0; j < r.station.size(); j++)
    {
      const double s = r.station[j];
      kinds |= (s >= x.a - tau_id && s <= x.b + tau_id) ? r.taper_kinds[j] : 0;
    }
    for (int k = 0; k < 8; k++)
    {
      reason = ((kinds >> k) & 1u) ? std::min(reason, reason_of(k)) : reason;
    }
    x.reason = (reason == 255) ? static_cast<std::uint8_t>(kReasonTaper) : reason;
  }
  return out;
}

}  // namespace

namespace
{

// A claim's stations and samples (S2-4 / S2-5) with their points and frames.
struct ClaimGrid
{
  Samples station, sample;
};
ClaimGrid MakeClaimGrid(const OwnLine &own, double lo, double hi, bool whole,
                        const S2Params &p)
{
  const KeptPolyline &kept = *own.kept;
  const double L = kept.s.back(), tie = kGridTie * std::max(L, 1.0);
  const double w = 2.0 * std::sqrt(2.0) * kS2EllSR * p.R;
  std::vector<double> st;
  const double top = whole ? lo + L : hi;
  if (whole)
  {
    st = ChainGrid(kept, lo, top, kS2StationR * p.R);
    std::erase_if(st, [&](double x) { return !(x < top - p.tau_id); });
  }
  else
  {
    st = {lo};
    for (const double x : ChainGrid(kept, lo, hi, kS2StationR * p.R))
    {
      if (x > lo + tie && x < hi - tie && x - st.back() > tie)
      {
        st.push_back(x);
      }
    }
    if (hi - st.back() > tie)
    {
      st.push_back(hi);
    }
  }
  return {FramesAt(own, std::move(st)),
          FramesAt(own, ChainGrid(kept, lo - w, top + w, kS2SampleR * p.R))};
}

// One item's reading on a claim's grid.
S2StationReading ReadItem(const ClaimGrid &g, const S2Segments &segs, double reach,
                          const S2Params &p)
{
  const double st_k = kS2EllSR * p.R / std::sqrt(2.0), e = kS2DiffR * p.R;
  S2StationReading out;
  out.station = g.station.q;
  std::vector<std::uint8_t> ok, at;
  std::vector<std::array<double, 2>> d, d_at;
  ReadSamples(g.sample, segs, reach, p.tau_id, ok, d, out.ties);
  std::int64_t station_ties = 0;  // decide nothing: only whether a crossing exists
  ReadSamples(g.station, segs, reach, p.tau_id, at, d_at, station_ties);
  return ReadKernel(out, g.sample.q, ok, d, at, st_k, e, p);
}

// THE S2 READ OF ONE CLAIM AS AN ITEM OF THE ROOT'S SPREAD (identificationv2spread.hpp):
// in, the read's parameters and reach, the claim's grid and each item's segments; out,
// each item's reading. ReadItem runs on these numbers wherever the item is answered.
// S2Params member by member (a member added fails to compile here).
void PutS2Params(SpreadWriter &w, const S2Params &p)
{
  const auto &[R, D, tau_id, gamma_max, r_o, tau, a_drive] = p;
  w.Put(R), w.Put(D), w.Put(tau_id), w.Put(gamma_max), w.Put(r_o), w.Put(tau);
  w.Put(a_drive);
}

S2Params GetS2Params(SpreadReader &r)
{
  S2Params p;
  auto &[R, D, tau_id, gamma_max, r_o, tau, a_drive] = p;
  R = r.Get<double>(), D = r.Get<double>(), tau_id = r.Get<double>();
  gamma_max = r.Get<double>(), r_o = r.Get<double>(), tau = r.Get<double>();
  a_drive = r.Get<double>();
  return p;
}

void PutSamples(SpreadWriter &w, const Samples &s)
{
  w.PutVector(s.q), w.PutVector(s.X), w.PutVector(s.F);
}

Samples GetSamples(SpreadReader &r)
{
  Samples s;
  s.q = r.Vector<double>(), s.X = r.Vector<Point3>();
  s.F = r.Vector<std::array<Point3, 3>>();
  return s;
}

std::string PackS2Job(const ClaimGrid &g, const std::vector<S2Segments> &segs, double reach,
                      const S2Params &p)
{
  SpreadWriter w;
  PutS2Params(w, p);
  w.Put<double>(reach);
  PutSamples(w, g.station), PutSamples(w, g.sample);
  w.Put<std::uint64_t>(segs.size());
  for (const S2Segments &s : segs)
  {
    w.PutVector(s.a), w.PutVector(s.b), w.PutVector(s.lo), w.PutVector(s.hi);
  }
  return std::move(w.out);
}

// The readings of a job's items, from the kernel's packed result.
std::vector<S2StationReading> S2ReadingsOf(std::string_view result, std::size_t items)
{
  SpreadReader r{result};
  if (r.Get<std::uint64_t>() != items)
  {
    throw std::runtime_error("the section test: an S2 job's readings are not one an item");
  }
  std::vector<S2StationReading> out(items);
  for (S2StationReading &x : out)
  {
    x.station = r.Vector<double>(), x.gamma = r.Vector<double>();
    x.verdict = r.Vector<char>(), x.band = r.Vector<std::uint8_t>();
    x.d_s = r.Vector<std::array<double, 2>>(), x.ties = r.Get<std::int64_t>();
  }
  return out;
}

// The S2 reads of a batch of jobs on the root, job by job (where no spread is given, or a
// spread call did not complete), so that a failure is raised as the read itself raises it;
// the same kernel as over the ranks (S2Batches).
std::vector<std::string> ReadS2JobsOnRoot(const std::vector<std::string> &jobs)
{
  std::vector<std::string> out;
  out.reserve(jobs.size());
  for (const std::string &job : jobs)
  {
    out.push_back(S2ReadItemsKernel(job));
  }
  return out;
}

// A claim's S2 read in two steps (ReadClaimS2 below is one after the other): the items
// that read, with their segments and the claim's grid, packed (no item: an empty job);
// then the claim's reading from the items' readings, added in the items' order.
struct ClaimS2Job
{
  std::vector<std::int32_t> id;
  std::vector<std::uint8_t> kind;
  std::string packed;
};

ClaimS2Job PrepareClaimS2(const OwnLine &own, std::int32_t chain, double t0, double t1,
                          std::span<const std::int32_t> context, const S2Sources &src,
                          double reach, const S2Params &p)
{
  const KeptPolyline &kept = *own.kept;
  const double L = kept.s.back();
  const bool whole = kept.loop && t1 - t0 >= L - p.tau_id;
  const std::vector<double> origin =
      whole ? ChainGrid(kept, t0, t0 + L, L) : std::vector<double>{};
  const double lo = origin.empty() ? t0 : origin.front();
  ClaimS2Job job;
  std::vector<S2Segments> read;
  for (const std::int32_t i : context)
  {
    const std::uint8_t k = src.kind[i];
    if (k != kItemLine && k != kItemC && k != kItemF && k != kItemW && k != kItemDiel)
    {
      continue;
    }
    S2Segments segs = ItemSegmentsForClaim(src, i, chain, t0, t1, kept, p.D, p.tau_id);
    if (!segs.a.empty())
    {
      job.id.push_back(i), job.kind.push_back(k);
      read.push_back(std::move(segs));
    }
  }
  if (!read.empty())
  {
    job.packed = PackS2Job(MakeClaimGrid(own, lo, t1, whole, p), read, reach, p);
  }
  return job;
}

S2ClaimReading FinishClaimS2(const ClaimS2Job &job, std::string_view result)
{
  S2ClaimReading out;
  if (job.id.empty())
  {
    return out;
  }
  const auto readings = S2ReadingsOf(result, job.id.size());
  for (std::size_t k = 0; k < job.id.size(); k++)
  {
    AddItemReading(out, readings[k], job.id[k], job.kind[k]);
  }
  return out;
}

}  // namespace

S2Batches::S2Batches(const RootSpread *spread, std::size_t bound, Take take)
  : spread_(spread), bound_(bound), take_(std::move(take))
{
}

S2Batches::~S2Batches() = default;  // a call still open drops the replies it is owed

void S2Batches::Add(std::string job)
{
  bytes_ += job.size();
  pending_.push_back(std::move(job));
  added_++;
  if (bytes_ >= bound_)
  {
    const bool pipelined = spread_ && spread_->Size() >= 3;
    Send(pipelined);
    if (!pipelined)
    {
      TakeSent();  // read now, as the last batch is
    }
  }
}

void S2Batches::Finish()
{
  if (!pending_.empty())
  {
    Send(false);  // nothing is left to prepare: the root reads its share
  }
  TakeSent();
}

void S2Batches::Abandon()
{
  pending_.clear(), bytes_ = 0;
  TakeSent();
}

void S2Batches::Send(bool pipelined)
{
  TakeSent();  // a rank takes no block before its reply of the batch before is read
  sent_first_ = added_ - pending_.size(), sent_count_ = pending_.size();
  sent_jobs_.clear(), sent_at_.clear();
  for (std::size_t k = 0; k < pending_.size(); k++)
  {
    if (!pending_[k].empty())
    {
      sent_at_.push_back(k);
      sent_jobs_.push_back(std::move(pending_[k]));
    }
  }
  pending_.clear(), bytes_ = 0;
  in_flight_ = true, by_run_ = !pipelined;
  if (pipelined && !sent_jobs_.empty())
  {
    try
    {
      call_ = std::make_unique<SpreadCall>(*spread_, SpreadKind::kS2ReadItems, sent_jobs_);
    }
    catch (const std::exception &)
    {
      call_.reset();  // read on the root when taken
    }
  }
}

void S2Batches::TakeSent()
{
  if (!in_flight_)
  {
    return;
  }
  in_flight_ = false;
  std::vector<std::string> read;
  bool over_the_ranks = false;
  if (call_)
  {
    try
    {
      read = call_->Results();
      over_the_ranks = true;
    }
    catch (const std::exception &)
    {
      // read below, job by job
    }
    call_.reset();
  }
  else if (by_run_ && spread_ && !sent_jobs_.empty())
  {
    try
    {
      read = spread_->Run(SpreadKind::kS2ReadItems, sent_jobs_);
      over_the_ranks = true;
    }
    catch (const std::exception &)
    {
      // read below, job by job
    }
  }
  if (!over_the_ranks)
  {
    read = ReadS2JobsOnRoot(sent_jobs_);
  }
  std::vector<std::string> results(sent_count_);
  for (std::size_t j = 0; j < sent_at_.size(); j++)
  {
    results[sent_at_[j]] = std::move(read[j]);
  }
  sent_jobs_.clear(), sent_at_.clear();
  take_(sent_first_, std::move(results));
}

std::string S2ReadItemsKernel(std::string_view item)
{
  SpreadReader r{item};
  const S2Params p = GetS2Params(r);
  const double reach = r.Get<double>();
  ClaimGrid g;
  g.station = GetSamples(r), g.sample = GetSamples(r);
  const auto n = r.Get<std::uint64_t>();
  SpreadWriter w;
  w.Put<std::uint64_t>(n);
  for (std::uint64_t k = 0; k < n; k++)
  {
    S2Segments s;
    s.a = r.Vector<Point3>(), s.b = r.Vector<Point3>();
    s.lo = r.Vector<double>(), s.hi = r.Vector<double>();
    const S2StationReading x = ReadItem(g, s, reach, p);
    w.PutVector(x.station), w.PutVector(x.gamma), w.PutVector(x.verdict);
    w.PutVector(x.band), w.PutVector(x.d_s), w.Put<std::int64_t>(x.ties);
  }
  return std::move(w.out);
}

S2StationReading ReadStations(const OwnLine &own, const S2Segments &segs, double lo,
                              double hi, bool whole, double reach, const S2Params &p)
{
  return ReadItem(MakeClaimGrid(own, lo, hi, whole, p), segs, reach, p);
}

S2ClaimReading ReadClaimS2(const OwnLine &own, std::int32_t chain, double t0, double t1,
                           std::span<const std::int32_t> context, const S2Sources &src,
                           double reach, const S2Params &p)
{
  const ClaimS2Job job = PrepareClaimS2(own, chain, t0, t1, context, src, reach, p);
  return FinishClaimS2(job, job.id.empty() ? std::string() : S2ReadItemsKernel(job.packed));
}

std::vector<TaperPiece> TaperPlan(const S2ClaimReading &r, double t0, double t1,
                                  const S2Params &p)
{
  const double h = std::sqrt(2.0) * kS2EllSR * p.R;
  const std::vector<double> &st = r.station;
  std::vector<TaperPiece> out;
  for (std::size_t i = 0; i < st.size(); i++)
  {
    if (!r.taper[i])
    {
      continue;
    }
    std::size_t j = i;
    while (j + 1 < st.size() && r.taper[j + 1])
    {
      j++;
    }
    const double a = std::max(t0, st[i] - h), b = std::min(t1, st[j] + h);
    if (!out.empty() && a <= out.back().b + p.tau_id)
    {
      out.back().b = std::max(out.back().b, b);
    }
    else
    {
      out.push_back({a, b});
    }
    i = j;
  }
  return PieceReasons(r, std::move(out), t0, t1, p.tau_id);
}

TaperCut CutTapers(const ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                   const std::vector<KeptPolyline> &kept,
                   const std::vector<std::vector<TaperPiece>> &plans, const S2Params &p)
{
  TaperCut out;
  const auto plan = [&](std::int64_t c) -> const std::vector<TaperPiece> *
  {
    return (c < static_cast<std::int64_t>(plans.size()) && !plans[c].empty()) ? &plans[c]
                                                                              : nullptr;
  };
  std::vector<std::vector<double>> cuts(w.t0.size());
  for (std::size_t c = 0; c < w.t0.size(); c++)
  {
    for (const TaperPiece &x : plan(c) ? *plan(c) : std::vector<TaperPiece>{})
    {
      for (const double e : {x.a, x.b})
      {
        if (w.t0[c] + p.tau_id < e && e < w.t1[c] - p.tau_id)
        {
          cuts[c].push_back(e);
        }
      }
    }
    std::sort(cuts[c].begin(), cuts[c].end());
    cuts[c].erase(std::unique(cuts[c].begin(), cuts[c].end()), cuts[c].end());
    out.cut_claims += plan(c) != nullptr;
  }
  out.claims = SplitClaims(w, pieces, kept, cuts, p.tau_id, out.parent);
  const double two_h = 2.0 * std::sqrt(2.0) * kS2EllSR * p.R;
  for (std::size_t k = 0; k < out.parent.size(); k++)
  {
    const auto *pl = plan(out.parent[k]);
    const double t0 = out.claims.t0[k], t1 = out.claims.t1[k], mid = 0.5 * (t0 + t1);
    const auto hit =
        pl ? std::find_if(pl->begin(), pl->end(), [&](const TaperPiece &x)
                          { return x.a - p.tau_id <= mid && mid <= x.b + p.tau_id; })
           : std::vector<TaperPiece>::const_iterator{};
    const bool piece = pl && hit != pl->end();
    out.piece.push_back(!pl ? kCutNone
                            : (piece ? static_cast<std::int8_t>(hit->reason) : kCutRest));
    out.s_taper.push_back(pl && (!piece || hit->reason == kReasonTaper));
    out.taper_pieces += piece;
    out.rests += pl && !piece;
    if (pl && !piece && t1 - t0 < two_h)
    {
      out.short_rests++;
      out.short_rest_length += t1 - t0;
    }
  }
  return out;
}

namespace
{

// d(d_S)/ds at q of the heights h at the points s with weights w (base 13 smoothed
// [offsets.py:42-76]: K and K' of the cubic B-spline, the quotient's derivative); 0 where
// no point has kernel mass (not read).
double FaceSlope(double q, std::span<const double> s, std::span<const double> w,
                 std::span<const double> h, double st)
{
  double M = 0.0, Md = 0.0, N = 0.0, Nd = 0.0;
  const auto i0 = std::lower_bound(s.begin(), s.end(), q - 2.0 * st) - s.begin();
  const auto i1 = std::upper_bound(s.begin(), s.end(), q + 2.0 * st) - s.begin();
  for (auto i = i0; i < i1; i++)
  {
    const double x = q - s[i], t = std::abs(x) / st;
    const double K =
        ((t <= 1.0) ? 2.0 / 3.0 - t * t + 0.5 * t * t * t
                    : ((t <= 2.0) ? (2.0 - t) * (2.0 - t) * (2.0 - t) / 6.0 : 0.0)) /
        st;
    const double Kd = ((x > 0.0) - (x < 0.0)) *
                      ((t <= 1.0) ? -2.0 * t + 1.5 * t * t
                                  : ((t <= 2.0) ? -0.5 * (2.0 - t) * (2.0 - t) : 0.0)) /
                      (st * st);
    M += K * w[i];
    Md += Kd * w[i];
    N += K * w[i] * h[i];
    Nd += Kd * w[i] * h[i];
  }
  return (M > 0.0) ? (Nd * M - N * Md) / (M * M) : 0.0;
}

}  // namespace

FaceGrid FaceGridOf(const KeptPolyline &kept, double R)
{
  const double h = kFaceGridR * R;
  FaceGrid g{kept.loop, kept.s.back(), {}, {}, {}};
  std::vector<double> sp;
  for (std::size_t k = 0; k < kept.length.size(); k++)
  {
    const double Lk = kept.s[k + 1] - kept.s[k], m = std::max(std::ceil(Lk / h), 1.0);
    const Point3 &A = kept.x[k], &B = kept.x[(k + 1) % kept.x.size()];
    const Point3 u = {(B[0] - A[0]) / std::max(Lk, 1e-300),
                      (B[1] - A[1]) / std::max(Lk, 1e-300),
                      (B[2] - A[2]) / std::max(Lk, 1e-300)};
    for (double j = 0.0; j < m; j += 1.0)
    {
      const double fL = j / m * Lk;
      g.s.push_back(kept.s[k] + fL);
      g.x.push_back({A[0] + fL * u[0], A[1] + fL * u[1], A[2] + fL * u[2]});
      sp.push_back(Lk / m);
    }
  }
  if (!kept.loop && !kept.length.empty())
  {
    g.s.push_back(kept.s.back());
    g.x.push_back(kept.x.back());
  }
  for (std::size_t i = 0; i < g.s.size(); i++)
  {
    const double prev = (i > 0) ? sp[i - 1] : (kept.loop ? sp.back() : 0.0);
    g.w.push_back(0.5 * (((i < sp.size()) ? sp[i] : 0.0) + prev));
  }
  return g;
}

bool FaceTestPasses(const FaceGrid &grid, double t0, double t1, const Point3 &P0,
                    const Point3 &n, const S2Params &p)
{
  const double st = kS2EllSR * p.R / std::sqrt(2.0), lo = t0 - p.r_o, hi = t1 + p.r_o;
  std::vector<double> s, w, h;  // the points of [lo, hi] (sorted), weights, heights
  const double L = grid.L;
  const double m0 = grid.loop ? std::floor(lo / L) - 1.0 : 0.0;
  const double m1 = grid.loop ? std::floor(hi / L) + 1.0 : 0.0;
  for (double m = m0; m <= m1; m += 1.0)
  {
    for (std::size_t i = 0; i < grid.s.size(); i++)
    {
      const double x = grid.s[i] + m * L;
      if (x >= lo && x <= hi)
      {
        s.push_back(x);
        w.push_back(grid.w[i]);
        h.push_back(Dot(Minus(grid.x[i], P0), n));
      }
    }
  }
  std::vector<double> read = {t0, t1};
  for (const double x : s)
  {
    if (x >= t0 - p.tau_id && x <= t1 + p.tau_id)
    {
      read.push_back(x);
    }
  }
  std::sort(read.begin(), read.end());
  read.erase(std::unique(read.begin(), read.end()), read.end());
  return s.empty() ||
         std::all_of(read.begin(), read.end(), [&](double q)
                     { return std::abs(FaceSlope(q, s, w, h, st)) <= p.gamma_max; });
}

std::uint16_t OtherReasons(std::uint8_t run_kind, std::span<const std::int32_t> context,
                           const S2Sources &src, const ItemSet &items, const FaceGrid &grid,
                           double t0, double t1, const S2Params &p)
{
  const auto bit = [](int r) { return static_cast<std::uint16_t>(1u << r); };
  std::uint16_t r = (run_kind == kItemBent) ? bit(kReasonBent) : 0;
  for (const std::int32_t i : context)
  {
    const std::uint8_t k = src.kind[i];
    r |= (k == kItemEnd)     ? bit(kReasonBent)
         : (k == kItemBent)  ? bit(kReasonTurnNeighbour)
         : (k == kItemTrunc) ? bit(kReasonCut)
                             : 0;
    if ((k == kItemMFace || k == kItemDFace) && i < src.n_items &&
        !FaceTestPasses(grid, t0, t1, items.plane_p0[i], items.plane_n[i], p))
    {
      r |= bit((k == kItemMFace) ? kReasonMetal3D : kReasonFace);
    }
  }
  return r;
}

namespace
{

// One claim's pass of the section test: its reasons and, for a candidate read by S2, its
// band, whether a station reads 'T', its plan and its records.
struct ClaimTest
{
  std::uint16_t reasons = 0;
  bool band = false, taper = false;
  std::vector<TaperPiece> plan;
  std::vector<S2ItemRecord> items;
};

}  // namespace

SectionTest RunSectionTest(const ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                           const std::vector<KeptPolyline> &kept,
                           const std::vector<std::vector<Point3>> &n_metal,
                           const std::vector<std::vector<ChainRun>> &runs,
                           const S2Sources &src, const ItemSet &items, const S2Params &p,
                           const RootSpread *spread, std::size_t s2_bound)
{
  std::vector<OwnLine> own;
  std::vector<FaceGrid> grids;
  for (std::size_t c = 0; c < kept.size(); c++)
  {
    own.push_back(OwnLineOf(kept[c], n_metal[c], p.R));
    grids.push_back(FaceGridOf(kept[c], p.R));
  }
  SectionTest out;
  // The claims' S2 reads in batches (S2Batches: over the ranks where the root's spread is
  // given, the next batch prepared while one is read), each claim's test completed from
  // its results in the claims' order. A waiting claim's test and sweep stay where they are
  // until then. A batch ends where its jobs reach s2_bound.
  struct Pending
  {
    const ClaimSweep *x;
    std::size_t c;
    ClaimTest *t;
    ClaimS2Job job;
  };
  std::vector<Pending> sent;  // by job number
  const auto take = [&](std::size_t first, std::vector<std::string> &&results)
  {
    for (std::size_t k = 0; k < results.size(); k++)
    {
      const Pending q = std::move(sent[first + k]);
      S2ClaimReading r = FinishClaimS2(
          q.job, q.job.id.empty() ? std::string_view() : std::string_view(results[k]));
      ClaimTest &t = *q.t;
      t.band = std::any_of(r.band.begin(), r.band.end(), [](std::uint8_t b) { return b; });
      t.taper =
          std::any_of(r.taper.begin(), r.taper.end(), [](std::uint8_t b) { return b; });
      t.plan =
          t.taper ? TaperPlan(r, q.x->t0[q.c], q.x->t1[q.c], p) : std::vector<TaperPiece>{};
      t.items = std::move(r.items);
      out.candidates++;
      out.ties += r.ties;
    }
  };
  S2Batches batches(spread, s2_bound, take);
  const auto test = [&](const ClaimSweep &x, std::size_t c, ClaimTest &t, bool read_s2)
  {
    const std::span<const std::int32_t> ctx(
        x.context_ids.data() + x.context_ptr[x.context[c]],
        x.context_ids.data() + x.context_ptr[x.context[c] + 1]);
    const std::int32_t ch = x.chain[c];
    t.reasons = OtherReasons(runs[ch][x.run[c]].kind, ctx, src, items, grids[ch], x.t0[c],
                             x.t1[c], p);
    if (t.reasons == 0 && read_s2)
    {
      sent.push_back(
          {&x, c, &t, PrepareClaimS2(own[ch], ch, x.t0[c], x.t1[c], ctx, src, p.D, p)});
      ClaimS2Job &job = sent.back().job;
      batches.Add(job.id.empty() ? std::string() : std::move(job.packed));
    }
  };
  // A throw while a batch is with the ranks: that batch is taken first (its failure
  // raised), as it was taken before the next batch was prepared.
  const auto in_batches = [&](const auto &loop)
  {
    try
    {
      loop();
      batches.Finish();
    }
    catch (...)
    {
      batches.Abandon();
      throw;
    }
  };
  std::vector<ClaimTest> first(w.t0.size());
  std::vector<std::vector<TaperPiece>> plans(w.t0.size());
  in_batches(
      [&]()
      {
        for (std::size_t c = 0; c < w.t0.size(); c++)
        {
          test(w, c, first[c], true);
        }
      });
  for (std::size_t c = 0; c < w.t0.size(); c++)
  {
    plans[c] = first[c].plan;
  }
  out.cut = CutTapers(w, pieces, kept, plans, p);
  // The second pass on the cut's parts: a TAPER piece its other reasons and its own (no
  // S2), a rest read by S2 for its band and records (its 'T' stations judge nothing).
  std::vector<ClaimTest> second(out.cut.parent.size());
  in_batches(
      [&]()
      {
        for (std::size_t k = 0; k < out.cut.parent.size(); k++)
        {
          const std::int8_t piece = out.cut.piece[k];
          if (piece == kCutNone)
          {
            second[k] = std::move(first[out.cut.parent[k]]);
          }
          else
          {
            test(out.cut.claims, k, second[k], piece == kCutRest);
          }
        }
      });
  for (std::size_t k = 0; k < out.cut.parent.size(); k++)
  {
    const std::int8_t piece = out.cut.piece[k];
    ClaimTest &t = second[k];
    t.reasons |= (piece >= 0) ? static_cast<std::uint16_t>(1u << piece) : 0;
    const bool section = t.reasons == 0;
    out.reasons.push_back(t.reasons);
    out.first.push_back(section ? -1
                                : static_cast<std::int8_t>(std::countr_zero(t.reasons)));
    const ClaimSweep &cw = out.cut.claims;
    const bool trunc_cond = cw.context_trunc_cond[cw.context[k]] != 0;
    out.flags.push_back((((section && t.band) || out.cut.s_taper[k]) ? kClaimSTaper : 0) |
                        (trunc_cond ? kClaimTruncCond : 0));
    out.items.push_back(section ? std::move(t.items) : std::vector<S2ItemRecord>{});
  }
  ReadBandContents(out, pieces, own, src, p, spread, s2_bound);
  FlagTaperNeighbours(out, pieces, p.D);
  return out;
}

std::int32_t ContentKind(std::uint8_t item_kind, bool image)
{
  switch (item_kind)
  {
    case kItemLine:
      return image ? kContentImgLine : kContentLine;
    case kItemC:
      return kContentC;
    case kItemF:
      return kContentF;
    case kItemW:
      return kContentW;
    case kItemDiel:
      return kContentDiel;
    default:
      return -1;
  }
}

std::int32_t Quantum(double x, double tau)
{
  return static_cast<std::int32_t>(std::nearbyint(x / tau));  // half to even (FE_TONEAREST)
}

namespace
{

// A uniform grid of cell h over boxes (the proximity candidates of the band and of
// TAPER_NB): Add puts an id in every cell its box meets; Visit calls f once per id in the
// cells that [lo, hi] meets (a superset: the caller decides by the exact distance).
struct BoxGrid
{
  double h = 1.0;
  std::unordered_map<std::uint64_t, std::vector<std::int64_t>> cell;
  std::vector<std::int64_t> stamp;
  std::int64_t query = 0;
  template <typename F>
  void Cells(const Point3 &lo, const Point3 &hi, F &&f) const
  {
    std::array<std::int64_t, 3> a, b;
    for (int d = 0; d < 3; d++)
    {
      a[d] = static_cast<std::int64_t>(std::floor(lo[d] / h));
      b[d] = static_cast<std::int64_t>(std::floor(hi[d] / h));
    }
    const std::uint64_t m = (std::uint64_t{1} << 21) - 1;
    for (auto i = a[0]; i <= b[0]; i++)
    {
      for (auto j = a[1]; j <= b[1]; j++)
      {
        for (auto k = a[2]; k <= b[2]; k++)
        {
          f(((static_cast<std::uint64_t>(i) & m) << 42) |
            ((static_cast<std::uint64_t>(j) & m) << 21) |
            (static_cast<std::uint64_t>(k) & m));
        }
      }
    }
  }
  void Add(std::int64_t id, const Point3 &lo, const Point3 &hi)
  {
    stamp.resize(std::max(stamp.size(), static_cast<std::size_t>(id + 1)), -1);
    Cells(lo, hi, [&](std::uint64_t key) { cell[key].push_back(id); });
  }
  template <typename F>
  void Visit(const Point3 &lo, const Point3 &hi, F &&f)
  {
    query++;
    Cells(lo, hi,
          [&](std::uint64_t key)
          {
            const auto it = cell.find(key);
            for (std::size_t n = 0; it != cell.end() && n < it->second.size(); n++)
            {
              const std::int64_t id = it->second[n];
              if (stamp[id] != query)
              {
                stamp[id] = query;
                f(id);
              }
            }
          });
  }
};

// The box of the segment [a, b] grown by r.
std::array<Point3, 2> BoxOf(const Point3 &a, const Point3 &b, double r)
{
  return {
      Point3{std::min(a[0], b[0]) - r, std::min(a[1], b[1]) - r, std::min(a[2], b[2]) - r},
      Point3{std::max(a[0], b[0]) + r, std::max(a[1], b[1]) + r, std::max(a[2], b[2]) + r}};
}

// The sub-segments of every claim of w (its sub-intervals on their pieces, in the sweep's
// order), CSR by claim, each with its piece.
struct ClaimSegments
{
  std::vector<std::int64_t> ptr, piece;
  std::vector<Point3> a, b;
};
ClaimSegments ClaimSegmentsOf(const ClaimSweep &w, const std::vector<GammaPiece> &pieces)
{
  ClaimSegments out;
  out.ptr.assign(w.t0.size() + 1, 0);
  for (const std::int64_t c : w.sub_claim)
  {
    out.ptr[c + 1]++;
  }
  std::partial_sum(out.ptr.begin(), out.ptr.end(), out.ptr.begin());
  out.a.resize(w.sub_claim.size());
  out.b.resize(w.sub_claim.size());
  out.piece.resize(w.sub_claim.size());
  std::vector<std::int64_t> next(out.ptr.begin(), out.ptr.end() - 1);
  for (std::size_t j = 0; j < w.sub_claim.size(); j++)
  {
    const GammaPiece &g = pieces[w.sub_piece[j]];
    const std::int64_t k = next[w.sub_claim[j]]++;
    out.piece[k] = w.sub_piece[j];
    for (int d = 0; d < 3; d++)
    {
      out.a[k][d] = g.p[d] + w.sub_s0[j] * g.u[d];
      out.b[k][d] = g.p[d] + w.sub_s1[j] * g.u[d];
    }
  }
  return out;
}

}  // namespace

void ReadBandContents(SectionTest &st, const std::vector<GammaPiece> &pieces,
                      const std::vector<OwnLine> &own, const S2Sources &src,
                      const S2Params &p, const RootSpread *spread, std::size_t s2_bound)
{
  const ClaimSweep &w = st.cut.claims;
  const double reach = p.a_drive + 2.0 * std::sqrt(2.0) * kS2EllSR * p.R;
  st.band.assign(w.t0.size(), {});
  // The own run's item per (chain, run); the band's sources' segments in one grid.
  std::map<std::pair<std::int32_t, std::int32_t>, std::int32_t> own_item;
  BoxGrid grid;
  grid.h = reach;
  std::vector<std::int32_t> seg_id(src.a.size(), -1);
  for (std::int32_t i = 0; i + 1 < static_cast<std::int32_t>(src.ptr.size()); i++)
  {
    if (i < src.n_items && src.run[i] >= 0)
    {
      own_item[{src.chain[i], src.run[i]}] = i;
    }
    for (auto q = src.ptr[i]; q < src.ptr[i + 1] && src.kind[i] <= kItemDiel; q++)
    {
      const auto box = BoxOf(src.a[q], src.b[q], 0.0);
      grid.Add(q, box[0], box[1]);
      seg_id[q] = i;
    }
  }
  // Per section claim: the segments within reach of its sub-segments, per id (ascending).
  const ClaimSegments cs = ClaimSegmentsOf(w, pieces);
  // The claims' reads in batches (S2Batches: over the ranks where the root's spread is
  // given, the next batch prepared while one is read), each claim's band filled from its
  // results in the claims' order; a batch ends where its jobs reach s2_bound.
  std::vector<std::pair<std::size_t, ClaimS2Job>> sent;  // by job number
  const auto take = [&](std::size_t first, std::vector<std::string> &&results)
  {
    for (std::size_t k = 0; k < results.size(); k++)
    {
      const auto [c, job] = std::move(sent[first + k]);
      const auto readings = S2ReadingsOf(results[k], job.id.size());
      S2ClaimReading r;
      for (std::size_t j = 0; j < job.id.size(); j++)
      {
        AddItemReading(r, readings[j], job.id[j], job.kind[j]);
        const S2ItemRecord &x = r.items.back();
        const std::int32_t kind = ContentKind(x.kind, false);
        if (x.seen && x.ok && kind >= 0)
        {
          st.band[c].invariant.push_back(
              {Quantum(x.off[0], p.tau), Quantum(x.off[1], p.tau), kind});
        }
        st.band[c].varying += (x.seen && !(x.ok && kind >= 0)) ? 1 : 0;
      }
    }
  };
  S2Batches batches(spread, s2_bound, take);
  const auto prepare = [&](std::size_t c)
  {
    const std::int32_t *c0 = w.context_ids.data() + w.context_ptr[w.context[c]],
                       *c1 = w.context_ids.data() + w.context_ptr[w.context[c] + 1];
    const auto oi = own_item.find({w.chain[c], w.run[c]});
    const std::int32_t self = (oi == own_item.end()) ? -1 : oi->second;
    std::vector<std::int64_t> near;
    for (auto j = cs.ptr[c]; j < cs.ptr[c + 1] && st.reasons[c] == 0; j++)
    {
      const auto box = BoxOf(cs.a[j], cs.b[j], reach);
      grid.Visit(box[0], box[1], [&](std::int64_t q) { near.push_back(q); });
    }
    std::sort(near.begin(), near.end());
    near.erase(std::unique(near.begin(), near.end()), near.end());
    std::map<std::int32_t, S2Segments> parts;
    for (const std::int64_t q : near)
    {
      bool in = false;
      for (auto j = cs.ptr[c]; j < cs.ptr[c + 1] && !in; j++)
      {
        in = SegmentSegmentDistance2(cs.a[j], cs.b[j], src.a[q], src.b[q]) <= reach * reach;
      }
      const std::int32_t i = seg_id[q];
      if (in && i != self && !std::binary_search(c0, c1, i))
      {
        S2Segments &s = parts[i];
        s.a.push_back(src.a[q]);
        s.b.push_back(src.b[q]);
        s.lo.push_back(0.0);
        s.hi.push_back(
            std::sqrt(Dot(Minus(src.b[q], src.a[q]), Minus(src.b[q], src.a[q]))));
      }
    }
    if (parts.empty())
    {
      return;
    }
    // Read at reach a_drive on the claim's grid (a whole loop from its canonical node).
    const std::int32_t ch = w.chain[c];
    const KeptPolyline &kept = *own[ch].kept;
    const double L = kept.s.back();
    const bool whole = kept.loop && w.t1[c] - w.t0[c] >= L - p.tau_id;
    const std::vector<double> origin =
        whole ? ChainGrid(kept, w.t0[c], w.t0[c] + L, L) : std::vector<double>{};
    const ClaimGrid g = MakeClaimGrid(own[ch], origin.empty() ? w.t0[c] : origin.front(),
                                      w.t1[c], whole, p);
    ClaimS2Job job;
    std::vector<S2Segments> read;
    for (auto &[i, s] : parts)
    {
      job.id.push_back(i), job.kind.push_back(src.kind[i]);
      read.push_back(std::move(s));
    }
    std::string packed = PackS2Job(g, read, p.a_drive, p);
    sent.emplace_back(c, std::move(job));
    batches.Add(std::move(packed));
  };
  // A throw while a batch is with the ranks: that batch is taken first (its failure
  // raised), as it was taken before the next batch was prepared.
  try
  {
    for (std::size_t c = 0; c < w.t0.size(); c++)
    {
      prepare(c);
    }
    batches.Finish();
  }
  catch (...)
  {
    batches.Abandon();
    throw;
  }
}

void FlagTaperNeighbours(SectionTest &st, const std::vector<GammaPiece> &pieces, double D)
{
  const ClaimSweep &w = st.cut.claims;
  const ClaimSegments cs = ClaimSegmentsOf(w, pieces);
  BoxGrid grid;
  grid.h = (D > 0.0) ? D : 1.0;
  for (std::size_t c = 0; c < w.t0.size(); c++)
  {
    for (auto j = cs.ptr[c]; j < cs.ptr[c + 1] && st.first[c] == kReasonTaper; j++)
    {
      const auto box = BoxOf(cs.a[j], cs.b[j], 0.0);
      grid.Add(j, box[0], box[1]);
    }
  }
  for (std::size_t c = 0; c < w.t0.size() && !grid.cell.empty(); c++)
  {
    bool near = false;
    for (auto j = cs.ptr[c]; j < cs.ptr[c + 1] && st.reasons[c] == 0 && !near; j++)
    {
      const auto box = BoxOf(cs.a[j], cs.b[j], D);
      grid.Visit(box[0], box[1],
                 [&](std::int64_t q)
                 {
                   near = near || SegmentSegmentDistance2(cs.a[j], cs.b[j], cs.a[q],
                                                          cs.b[q]) <= D * D;
                 });
    }
    st.flags[c] |= near ? kClaimTaperNb : 0;
  }
}

ClaimSet ClaimSetOf(const SectionTest &st)
{
  const ClaimSweep &w = st.cut.claims;
  ClaimSet out;
  out.chain = w.chain;
  out.t0_k = w.t0;
  out.t1_k = w.t1;
  for (const std::uint16_t r : st.reasons)
  {
    out.section.push_back(r == 0 ? 1 : 0);
  }
  out.reasons = st.reasons;
  out.first = st.first;
  out.flags = st.flags;
  return out;
}

std::vector<std::int32_t> KeptConductors(const DeviceConductors &conductors,
                                         const EdgeChain &chain)
{
  std::vector<std::int32_t> out;
  const std::size_t n = chain.loop ? chain.kept.size() : chain.kept.size() - 1;
  for (std::size_t k = 0; k < n && !chain.kept.empty(); k++)
  {
    out.push_back(conductors.conductor_of_subedge[chain.piece[chain.kept[k]]]);
  }
  return out;
}

namespace
{

// Base 13's tuple order of the codes (W-c5-11): a kind's rank by its NAME (C < DIEL < F <
// IMG-LINE < LINE < W) and back, a relation's by its string ('' < other < same).
constexpr std::array<std::int32_t, 6> kKindNameRank = {4, 3, 0, 2, 5, 1},
                                      kKindOfNameRank = {2, 5, 3, 1, 0, 4};
constexpr std::array<std::int32_t, 3> kRelationNameRank = {0, 2, 1};

// The FOOT of item i on X (base 13 _foot_piece [strata.py:513-543]): of its parts with a
// kept arclength (u1 > u0), the nearest to X, a tie within 1e-12 (1 + d) the one whose
// middle is nearer X, then the lower kept segment; its kept segment (0 when none).
std::size_t FootSegment(const S2Sources &src, std::int32_t i, const KeptPolyline &kept,
                        const Point3 &X)
{
  std::vector<std::array<double, 3>> cand;  // (distance, middle's distance, kept segment)
  for (auto q = src.ptr[i]; q < src.ptr[i + 1]; q++)
  {
    if (!(src.u1[q] > src.u0[q]))
    {
      continue;
    }
    const Point3 &P0 = src.a[q], d = Minus(src.b[q], src.a[q]);
    const double w =
        std::clamp(Dot(Minus(X, P0), d) / std::max(Dot(d, d), 1e-300), 0.0, 1.0);
    const Point3 f = {P0[0] + w * d[0] - X[0], P0[1] + w * d[1] - X[1],
                      P0[2] + w * d[2] - X[2]};
    const Point3 m = Minus({0.5 * (P0[0] + src.b[q][0]), 0.5 * (P0[1] + src.b[q][1]),
                            0.5 * (P0[2] + src.b[q][2])},
                           X);
    const double u = 0.5 * (src.u0[q] + src.u1[q]);
    cand.push_back({std::sqrt(Dot(f, f)), std::sqrt(Dot(m, m)),
                    double(KeptPositionAt(kept.s, kept.loop, kept.s.back(), u).segment)});
  }
  double d_min = std::numeric_limits<double>::infinity();
  for (const auto &c : cand)
  {
    d_min = std::min(d_min, c[0]);
  }
  std::array<double, 3> best = {0.0, std::numeric_limits<double>::infinity(), 0.0};
  for (const auto &c : cand)
  {
    const bool tie = c[0] <= d_min + 1e-12 * (1.0 + d_min);
    best = (tie && std::tie(c[1], c[0], c[2]) < std::tie(best[1], best[0], best[2])) ? c
                                                                                     : best;
  }
  return static_cast<std::size_t>(best[2]);
}

// The claim's entries e and band b in base 13's canonical sign and order (W-c5-11): the
// heights' sign whose (sorted entries, sorted band) is the smaller, codes by their names.
void CanonicalContent(SectionContent &out,
                      const std::vector<std::array<std::int32_t, 8>> &e,
                      const std::vector<std::array<std::int32_t, 3>> &b)
{
  using Keys = std::pair<std::vector<std::array<std::int32_t, 8>>,
                         std::vector<std::array<std::int32_t, 3>>>;
  Keys best;
  for (const std::int32_t sg : {1, -1})
  {
    Keys x;
    for (auto y : e)
    {
      y = {y[0], sg * y[1], kKindNameRank[y[2]], y[3], kRelationNameRank[y[4]], y[5],
           y[6], y[7]};
      x.first.push_back(y);
    }
    for (auto y : b)
    {
      x.second.push_back({y[0], sg * y[1], kKindNameRank[y[2]]});
    }
    std::sort(x.first.begin(), x.first.end());
    std::sort(x.second.begin(), x.second.end());
    if (sg == 1 || x < best)
    {
      best = std::move(x);
    }
  }
  for (auto y : best.first)
  {
    y[2] = kKindOfNameRank[y[2]];
    y[4] = kRelationNameRank[y[4]];
    out.entry.push_back(y);
  }
  for (auto y : best.second)
  {
    out.band.push_back({y[0], y[1], kKindOfNameRank[y[2]]});
  }
}

// The facing keys of claim c (base 13 _facing_keys [strata.py:619-640]) on its
// sub-segments joined as base 13's (the consecutive ones on one piece): (code, g) pairs.
std::vector<std::int32_t> FacingKeys(const ClaimSegments &cs, std::size_t c,
                                     const Point3 &nz, BoxGrid &grid,
                                     const FacingTriangles &facing, const S2Params &p)
{
  std::vector<std::array<std::int32_t, 2>> keys;  // (0 DFACE, 1 MFACE; g): base 13's order
  for (auto j = cs.ptr[c], e = j; j < cs.ptr[c + 1]; j = ++e)
  {
    while (e + 1 < cs.ptr[c + 1] && cs.piece[e + 1] == cs.piece[j])
    {
      e++;
    }
    const Point3 &A = cs.a[j], &B = cs.b[e];
    const auto box = BoxOf(A, B, p.a_drive);
    grid.Visit(box[0], box[1],
               [&](std::int64_t t)
               {
                 const auto &T = facing.tri[t];
                 const double h = std::min({std::abs(Dot(Minus(T[0], A), nz)),
                                            std::abs(Dot(Minus(T[1], A), nz)),
                                            std::abs(Dot(Minus(T[2], A), nz))});
                 if (p.tau < h && h < p.a_drive &&
                     SegmentTriangleDistance2(A, B, T) <= p.a_drive * p.a_drive)
                 {
                   keys.push_back(
                       {facing.kind[t] == kItemDFace ? 0 : 1, Quantum(h, p.tau)});
                 }
               });
  }
  std::sort(keys.begin(), keys.end());
  keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
  std::vector<std::int32_t> out;
  for (const auto &k : keys)
  {
    out.insert(out.end(),
               {k[0] == 0 ? std::int32_t(kItemDFace) : std::int32_t(kItemMFace), k[1]});
  }
  return out;
}

}  // namespace

SectionContents ReadSectionContents(const SectionTest &st,
                                    const std::vector<GammaPiece> &pieces,
                                    const std::vector<KeptPolyline> &kept,
                                    const std::vector<std::vector<Point3>> &n_metal,
                                    const std::vector<std::vector<std::int32_t>> &conductor,
                                    const S2Sources &src, const ImageSet &images,
                                    const FacingTriangles &facing, const S2Params &p)
{
  const ClaimSweep &w = st.cut.claims;
  const ClaimSegments cs = ClaimSegmentsOf(w, pieces);
  const double reach = p.D + 2.0 * std::sqrt(2.0) * kS2EllSR * p.R;  // base 13's pairs
  BoxGrid grid;
  grid.h = (p.a_drive > 0.0) ? p.a_drive : 1.0;
  for (std::size_t t = 0; t < facing.tri.size(); t++)
  {
    const auto &T = facing.tri[t];
    const auto ab = BoxOf(T[0], T[1], 0.0), c2 = BoxOf(T[2], T[2], 0.0);
    grid.Add(t,
             {std::min(ab[0][0], c2[0][0]), std::min(ab[0][1], c2[0][1]),
              std::min(ab[0][2], c2[0][2])},
             {std::max(ab[1][0], c2[1][0]), std::max(ab[1][1], c2[1][1]),
              std::max(ab[1][2], c2[1][2])});
  }
  SectionContents out;
  out.claim.resize(w.t0.size());
  for (std::size_t c = 0; c < w.t0.size(); c++)
  {
    if (st.reasons[c] != 0)
    {
      continue;
    }
    // The midpoint (base 13's chain_pos), its kept segment k (a node takes the one after
    // it), the segment before when it lies ON a node.
    const std::int32_t ch = w.chain[c];
    const KeptPolyline &kp = kept[ch];
    const KeptPosition f =
        KeptPositionAt(kp.s, kp.loop, kp.s.back(), 0.5 * (w.t0[c] + w.t1[c]));
    const std::size_t k = f.segment, n = n_metal[ch].size();
    const Point3 &A = kp.x[k], &B = kp.x[(k + 1) % kp.x.size()];
    const Point3 X = {A[0] + f.fraction * (B[0] - A[0]), A[1] + f.fraction * (B[1] - A[1]),
                      A[2] + f.fraction * (B[2] - A[2])};
    const bool on_node = f.fraction == 0.0 && (k > 0 || kp.loop);
    const std::size_t before = (n > 0) ? (k + n - 1) % n : 0;
    const auto paired = [&](std::int32_t i)  // a K2 part's segment within reach
    {
      const S2Segments s =
          ItemSegmentsForClaim(src, i, ch, w.t0[c], w.t1[c], kp, p.D, p.tau_id);
      for (std::size_t q = 0; q < s.a.size(); q++)
      {
        for (auto j = cs.ptr[c]; j < cs.ptr[c + 1]; j++)
        {
          if (SegmentSegmentDistance2(cs.a[j], cs.b[j], s.a[q], s.b[q]) <= reach * reach)
          {
            return true;
          }
        }
      }
      return false;
    };
    std::vector<std::array<std::int32_t, 8>> e;
    for (const S2ItemRecord &x : st.items[c])
    {
      const bool image = x.item >= src.n_items;
      const std::int32_t kind = ContentKind(x.kind, image);
      std::int32_t side = 0, rel = kRelationNone;
      if (!x.seen && !paired(x.item))
      {
        continue;
      }
      if (kind == kContentLine)
      {
        const std::int32_t ic = src.chain[x.item];
        const std::size_t foot = FootSegment(src, x.item, kept[ic], X);
        const double s = Dot(n_metal[ic][foot], n_metal[ch][k]);
        side = (s > 0.0) - (s < 0.0);
        const auto relation = [&](std::size_t own)
        {
          return conductor[ic][foot] == conductor[ch][own] ? kRelationSame : kRelationOther;
        };
        rel = relation(k);
        out.node_relation_differs += (on_node && relation(before) != rel) ? 1 : 0;
      }
      e.push_back({Quantum(x.off[0], p.tau), Quantum(x.off[1], p.tau), kind, side, rel,
                   Quantum(x.span[0], p.tau), Quantum(x.span[1], p.tau),
                   image ? images.parity[x.item - src.n_items] : 0});
    }
    CanonicalContent(out.claim[c], e, st.band[c].invariant);
    out.claim[c].varying = st.band[c].varying > 0 ? 1 : 0;
    const bool none = cs.ptr[c] == cs.ptr[c + 1];
    out.claim[c].facing = FacingKeys(
        cs, c, none ? Point3{} : pieces[cs.piece[cs.ptr[c]]].nz, grid, facing, p);
  }
  return out;
}

SectionHomes BuildSectionHomes(const SectionTest &st, const SectionContents &contents,
                               const std::vector<KeptPolyline> &kept, double tau_id)
{
  const ClaimSweep &w = st.cut.claims;
  std::vector<std::size_t> order(w.t0.size());
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::stable_sort(
      order.begin(), order.end(), [&](std::size_t a, std::size_t b)
      { return std::tie(w.chain[a], w.t0[a]) < std::tie(w.chain[b], w.t0[b]); });
  const auto same = [](const SectionContent &a, const SectionContent &b)
  {
    return a.entry == b.entry && a.band == b.band && a.varying == b.varying &&
           a.facing == b.facing;
  };
  SectionHomes h;
  h.span_off = h.claim_off = h.entry_off = h.band_off = h.facing_off = {0};
  std::int64_t last = -1;  // the claim before, while the run of section claims lasts
  for (const std::size_t c : order)
  {
    const SectionContent &x = contents.claim[c];
    if (st.reasons[c] != 0)
    {
      last = -1;
      continue;
    }
    if (last < 0 || !same(contents.claim[last], x) || w.chain[last] != w.chain[c] ||
        w.t1[last] != w.t0[c])
    {
      h.span_chain.push_back(w.chain[c]);
      h.span_xi0.push_back(w.t0[c]);
      h.span_xi1.push_back(w.t1[c]);
      h.span_off.push_back(h.span_off.back() + 1);
      h.claim_off.push_back(h.claim_off.back());
      h.flags.push_back(0);
      h.entry.insert(h.entry.end(), x.entry.begin(), x.entry.end());
      h.entry_off.push_back(static_cast<std::int64_t>(h.entry.size()));
      h.band.insert(h.band.end(), x.band.begin(), x.band.end());
      h.band_off.push_back(static_cast<std::int64_t>(h.band.size()));
      h.varying.push_back(x.varying);
      h.facing.insert(h.facing.end(), x.facing.begin(), x.facing.end());
      h.facing_off.push_back(static_cast<std::int64_t>(h.facing.size()));
    }
    h.span_xi1.back() = w.t1[c];
    h.claim.push_back(static_cast<std::int32_t>(c));
    h.claim_off.back()++;
    h.flags.back() |= st.flags[c] & (kClaimSTaper | kClaimTaperNb);
    last = static_cast<std::int64_t>(c);
  }
  // The span ends: a loop's whole loop, or its wrap of the start.
  for (std::size_t k = 0; k < h.span_chain.size(); k++)
  {
    const KeptPolyline &kp = kept[h.span_chain[k]];
    const double L = kp.s.back();
    if (kp.loop && h.span_xi1[k] - h.span_xi0[k] >= L - tau_id)
    {
      h.span_xi0[k] = h.span_xi1[k] = PyMod(h.span_xi0[k], L);
    }
    else if (kp.loop && h.span_xi0[k] < 0.0)
    {
      h.span_xi0[k] += L;
    }
  }
  return h;
}
}  // namespace palace::identv2
