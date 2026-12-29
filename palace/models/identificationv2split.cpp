// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2split.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include "models/identificationv2geometry.hpp"

namespace palace::identv2::split
{

SplitParams MakeSplitParams(double R, double X)
{
  if (!(R > 0.0) || !(X >= 0.0))
  {
    throw std::invalid_argument("MakeSplitParams: R must be positive and X not negative");
  }
  SplitParams p;
  p.R = R;
  p.X = X;
  p.D = R + std::sqrt(2.0) * R;      // K2: R + r_o, r_o = sqrt(2) R [B13 params.py:156-157]
  p.tau = kTieTauOverR * R;          // K6
  p.tau_id = FilterTolerance(X, R);  // K7: 4096 eps (X + R)
  p.l_cap = kWindowCapR * R;
  p.lambda_cap = kArclengthCapR * R;
  p.d_merge = p.D;
  return p;
}

namespace
{

// numpy's floor modulo of a float (npy_divmod): fmod, then + b when the signs differ.
double FloorMod(double a, double b)
{
  double mod = std::fmod(a, b);
  if (mod != 0.0)
  {
    if ((b < 0.0) != (mod < 0.0))
    {
      mod += b;
    }
  }
  else
  {
    mod = std::copysign(0.0, b);
  }
  return mod;
}

// A COUNT FORMED IN DOUBLE (ruling P5-R32 (4)): v as the long it names when it is one of
// [0, 2^53] (the conversion exact and in range); else (NaN, negative, beyond) a named stop.
long CountOf(double v, const char *what)
{
  if (!(v >= 0.0 && v <= 9007199254740992.0))
  {
    throw std::invalid_argument(std::string("the count of ") + what +
                                " formed in double is " + std::to_string(v) +
                                ", beyond its type");
  }
  return static_cast<long>(v);
}

}  // namespace

Point3 ChainPosition(const SplitChain &chain, double t)
{
  const std::size_t n = chain.x.size();
  const std::size_t npieces = chain.loop ? n : n - 1;
  const double L = chain.q.back();
  const double tt = chain.loop ? FloorMod(t, L) : std::clamp(t, 0.0, L);
  const auto it = std::upper_bound(chain.q.begin(), chain.q.end(), tt);
  std::ptrdiff_t k = (it - chain.q.begin()) - 1;
  k = std::clamp<std::ptrdiff_t>(k, 0, static_cast<std::ptrdiff_t>(npieces) - 1);
  const Point3 &A = chain.x[k];
  const Point3 &B = chain.x[(k + 1) % n];
  const double seg = chain.q[k + 1] - chain.q[k];
  const double w = seg > 0.0 ? (tt - chain.q[k]) / seg : 0.0;
  return {A[0] + w * (B[0] - A[0]), A[1] + w * (B[1] - A[1]), A[2] + w * (B[2] - A[2])};
}

// The positions of a chain between reading arclengths a < b (any reals on a loop), the kept
// nodes strictly inside included, in order [B13 split.py:58-75].
std::vector<double> ChainTimes(const SplitChain &chain, double a, double b)
{
  const std::size_t n = chain.x.size();
  const double L = chain.q.back();
  std::vector<double> ts = {a};
  if (chain.loop)
  {
    const double base = std::floor(a / L) * L;
    const double rd = std::ceil((b - base) / L);
    const long reps = CountOf(rd < 0.0 ? 0.0 : rd, "a loop's turns") + 1;
    for (long rep = 0; rep < reps; rep++)
    {
      for (std::size_t k = 0; k < n; k++)
      {
        const double t = base + static_cast<double>(rep) * L + chain.q[k];
        if (a < t && t < b)
        {
          ts.push_back(t);
        }
      }
    }
  }
  else
  {
    for (std::size_t k = 1; k + 1 < n; k++)
    {
      if (a < chain.q[k] && chain.q[k] < b)
      {
        ts.push_back(chain.q[k]);
      }
    }
  }
  ts.push_back(b);
  std::sort(ts.begin(), ts.end());
  return ts;
}

std::vector<Point3> ChainPoints(const SplitChain &chain, double a, double b)
{
  const std::vector<double> ts = ChainTimes(chain, a, b);
  std::vector<Point3> P;
  P.reserve(ts.size());
  for (const double t : ts)
  {
    P.push_back(ChainPosition(chain, t));
  }
  return P;
}

namespace
{

// The claim kinds of X1: 0 section, 1 a plain non-section claim, 2 TRUNC_COND (P3b 7.4:
// such a claim is non-section; a section claim flagged TRUNC_COND is refused by name).
struct ClaimRun
{
  int kind = 0;
  std::vector<std::int32_t> claims;
};
std::vector<ClaimRun> ClaimRuns(const ClaimSet &claims, std::size_t i0, std::size_t i1)
{
  std::vector<ClaimRun> runs;
  for (std::size_t c = i0; c < i1; c++)
  {
    const bool trunc = (claims.flags[c] & kClaimTruncCond) != 0;
    if (claims.section[c] && trunc)
    {
      throw std::invalid_argument("Stretches: a section claim flagged TRUNC_COND");
    }
    const int kind = claims.section[c] ? 0 : (trunc ? 2 : 1);
    if (kind != 0 && (runs.empty() || runs.back().kind != kind ||
                      runs.back().claims.back() != static_cast<int>(c) - 1))
    {
      runs.push_back({kind, {}});
    }
    if (kind != 0)
    {
      runs.back().claims.push_back(static_cast<std::int32_t>(c));
    }
  }
  return runs;
}

// The runs of one chain as stretches (kind 1) and tier-5 runs (kind 2); a run whose first
// claim follows its last in the walk is the one joined across a loop's start.
void AppendRuns(const ClaimSet &claims, const SplitChain &chain, std::int32_t ch,
                std::vector<ClaimRun> &runs, bool whole, StretchSet &out)
{
  for (ClaimRun &run : runs)
  {
    if (run.kind == 2)
    {
      out.trunc_runs.push_back({ch, std::move(run.claims), whole && chain.loop});
      continue;
    }
    Stretch s;
    s.chain = ch;
    s.t0 = claims.t0_r[run.claims.front()];
    if (run.claims.front() > run.claims.back())
    {
      s.t0 -= chain.q.back();
    }
    s.t1 = claims.t1_r[run.claims.back()];
    s.closed = whole && chain.loop;
    s.claims = std::move(run.claims);
    out.stretches.push_back(std::move(s));
  }
}

}  // namespace

StretchSet Stretches(const ClaimSet &claims, const std::vector<SplitChain> &chains)
{
  StretchSet out;
  const std::size_t n = claims.chain.size();
  for (std::size_t i0 = 0, i1 = 0; i0 < n; i0 = i1)
  {
    const std::int32_t ch = claims.chain[i0];
    for (i1 = i0; i1 < n && claims.chain[i1] == ch; i1++)
    {
      if (i1 > i0 && !(claims.t0_r[i1] > claims.t0_r[i1 - 1]))
      {
        throw std::invalid_argument("Stretches: claims not in (chain, t0) order");
      }
    }
    if (i1 < n && claims.chain[i1] < ch)
    {
      throw std::invalid_argument("Stretches: claims not in (chain, t0) order");
    }
    std::vector<ClaimRun> runs = ClaimRuns(claims, i0, i1);
    const SplitChain &chain = chains[ch];
    const bool whole = runs.size() == 1 && runs[0].claims.size() == i1 - i0;
    // On a loop the runs at both ends of the walk join across the start (t0 < 0 then).
    if (chain.loop && runs.size() > 1 && runs.front().kind == runs.back().kind &&
        runs.front().claims.front() == static_cast<std::int32_t>(i0) &&
        runs.back().claims.back() == static_cast<std::int32_t>(i1 - 1))
    {
      ClaimRun &last = runs.back();
      last.claims.insert(last.claims.end(), runs.front().claims.begin(),
                         runs.front().claims.end());
      runs.front() = std::move(last);
      runs.pop_back();
    }
    AppendRuns(claims, chain, ch, runs, whole, out);
  }
  return out;
}

namespace
{

double Dot(const Point3 &u, const Point3 &v)
{
  return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
}

Point3 Sub(const Point3 &u, const Point3 &v)
{
  return {u[0] - v[0], u[1] - v[1], u[2] - v[2]};
}

}  // namespace

// The distance of two closed segments [P0, P1], [Q0, Q1]: the clamped closest-point
// solution of the reference [B13 spatial.py:81-102] (a point segment handled; parallel: s =
// 0).
double SegmentSegmentDistance(const Point3 &P0, const Point3 &P1, const Point3 &Q0,
                              const Point3 &Q1)
{
  const Point3 d1 = Sub(P1, P0), d2 = Sub(Q1, Q0), r = Sub(P0, Q0);
  const double a = Dot(d1, d1), e = Dot(d2, d2), f = Dot(d2, r), c = Dot(d1, r),
               b = Dot(d1, d2);
  const double den = a * e - b * b;
  double s = den > 0.0 ? std::clamp((b * f - c * e) / den, 0.0, 1.0) : 0.0;
  double t = e > 0.0 ? (b * s + f) / e : 0.0;
  if (t < 0.0)
  {
    s = a > 0.0 ? std::clamp(-c / a, 0.0, 1.0) : 0.0;
  }
  else if (t > 1.0)
  {
    s = a > 0.0 ? std::clamp((b - c) / a, 0.0, 1.0) : 0.0;
  }
  t = std::clamp(t, 0.0, 1.0);
  if (e <= 0.0 && a > 0.0)
  {
    s = std::clamp(-c / a, 0.0, 1.0);
  }
  if (a <= 0.0 && e > 0.0)
  {
    t = std::clamp(f / e, 0.0, 1.0);
  }
  const Point3 w = {r[0] + s * d1[0] - t * d2[0], r[1] + s * d1[1] - t * d2[1],
                    r[2] + s * d1[2] - t * d2[2]};
  return std::sqrt(Dot(w, w));
}

namespace
{

// True when two polylines come closer than d (strictly).
bool PolylinesCloser(const std::vector<Point3> &P, const std::vector<Point3> &Q, double d)
{
  for (std::size_t i = 0; i + 1 < P.size(); i++)
  {
    for (std::size_t j = 0; j + 1 < Q.size(); j++)
    {
      if (SegmentSegmentDistance(P[i], P[i + 1], Q[j], Q[j + 1]) < d)
      {
        return true;
      }
    }
  }
  return false;
}

// The plan box of a polyline dilated by r, on one layer.
MetalInBoxQuery DilatedBox(const std::vector<Point3> &P, double r, std::int32_t layer)
{
  MetalInBoxQuery box{P[0][0], P[0][0], P[0][1], P[0][1], {layer}};
  for (const Point3 &x : P)
  {
    box.x0 = std::min(box.x0, x[0]);
    box.x1 = std::max(box.x1, x[0]);
    box.y0 = std::min(box.y0, x[1]);
    box.y1 = std::max(box.y1, x[1]);
  }
  box.x0 -= r;
  box.x1 += r;
  box.y0 -= r;
  box.y1 += r;
  return box;
}

}  // namespace

namespace
{

// The stretches (indices, sorted, unique) that overlap a kept segment the query found.
std::vector<std::int32_t>
StretchesOnSegments(const MetalInBox &found, const std::vector<Stretch> &stretches,
                    const std::vector<SplitChain> &chains,
                    const std::vector<std::vector<std::int32_t>> &on_chain)
{
  std::vector<std::int32_t> out;
  for (std::size_t m = 0; m < found.kept_chain.size(); m++)
  {
    const SplitChain &chain = chains[found.kept_chain[m]];
    const double qa = chain.q[found.kept_seg[m]], qb = chain.q[found.kept_seg[m] + 1];
    const double L = chain.q.back();
    for (const std::int32_t j : on_chain[found.kept_chain[m]])
    {
      for (int turn = chain.loop ? -1 : 0; turn <= (chain.loop ? 1 : 0); turn++)
      {
        if (qa + turn * L <= stretches[j].t1 && qb + turn * L >= stretches[j].t0)
        {
          out.push_back(j);
          break;
        }
      }
    }
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}

}  // namespace

std::vector<std::int64_t> Regions(const std::vector<Stretch> &stretches,
                                  const std::vector<SplitChain> &chains,
                                  const SplitParams &p, const MetalInBoxFunction &metal)
{
  const std::size_t n = stretches.size();
  std::vector<std::vector<Point3>> poly(n);
  std::vector<std::vector<std::int32_t>> on_chain(chains.size());
  for (std::size_t i = 0; i < n; i++)
  {
    poly[i] = ChainPoints(chains[stretches[i].chain], stretches[i].t0, stretches[i].t1);
    on_chain[stretches[i].chain].push_back(static_cast<std::int32_t>(i));
  }
  std::vector<std::int64_t> parent(n);
  std::iota(parent.begin(), parent.end(), std::int64_t{0});
  const auto find = [&parent](std::int64_t a)
  {
    while (parent[a] != a)
    {
      parent[a] = parent[parent[a]];
      a = parent[a];
    }
    return a;
  };
  for (std::size_t i = 0; i < n; i++)
  {
    const std::int32_t layer = chains[stretches[i].chain].layer;  // K19: one layer
    const MetalInBox found = metal(DilatedBox(poly[i], p.D, layer));
    for (const std::int32_t j : StretchesOnSegments(found, stretches, chains, on_chain))
    {
      const std::int64_t ri = find(static_cast<std::int64_t>(i)), rj = find(j);
      if (static_cast<std::size_t>(j) > i && chains[stretches[j].chain].layer == layer &&
          ri != rj && PolylinesCloser(poly[i], poly[j], p.D - p.tau_id))  // C14's band
      {
        parent[std::max(ri, rj)] = std::min(ri, rj);
      }
    }
  }
  std::vector<std::int64_t> label(n, -1), of_root(n, -1);
  std::int64_t next = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    const std::int64_t r = find(static_cast<std::int64_t>(i));
    label[i] = of_root[r] >= 0 ? of_root[r] : (of_root[r] = next++);
  }
  return label;
}

std::vector<std::array<double, 2>> CutInterval(double a, double b, double l_cap,
                                               double tau_id)
{
  const double g = b - a;
  if (g <= l_cap + tau_id)
  {
    return {{a, b}};
  }
  const double jd = std::floor((g - l_cap + tau_id) / (2.0 * l_cap));
  const long j = CountOf(jd < 0.0 ? 0.0 : jd, "X3's pieces from each end");
  const double lo = a + static_cast<double>(j) * l_cap,
               hi = b - static_cast<double>(j) * l_cap;
  const double m = hi - lo;
  const double kd = std::ceil((m - tau_id) / l_cap);
  const long k = std::max(CountOf(kd < 0.0 ? 0.0 : kd, "X3's middle pieces"), 1L);
  std::vector<double> ends = {a};
  for (long i = 1; i <= j; i++)
  {
    ends.push_back(a + static_cast<double>(i) * l_cap);  // the last of them is lo
  }
  for (long i = 1; i < k; i++)
  {
    ends.push_back(lo + m * static_cast<double>(i) / static_cast<double>(k));
  }
  for (long i = j; i >= 1; i--)
  {
    ends.push_back(b - static_cast<double>(i) * l_cap);  // the first of them is hi
  }
  ends.push_back(b);
  std::vector<std::array<double, 2>> pieces;
  for (std::size_t i = 0; i + 1 < ends.size(); i++)
  {
    pieces.push_back({ends[i], ends[i + 1]});
  }
  return pieces;
}

namespace
{

// True when t lies within tol of a claim bound (on a loop, of a bound moved by -2..2
// turns), as the reference reads it [B13 split.py:224-231]. cb sorted.
bool IsClaimBound(double t, const std::vector<double> &cb, double loop_length, double tol)
{
  const int turns = loop_length > 0.0 ? 2 : 0;
  for (int k = -turns; k <= turns; k++)
  {
    const double tk = t + static_cast<double>(k) * (loop_length > 0.0 ? loop_length : 0.0);
    const auto it = std::lower_bound(cb.begin(), cb.end(), tk - tol);
    if (it != cb.end() && std::abs(*it - tk) <= tol)
    {
      return true;
    }
  }
  return false;
}

}  // namespace

std::vector<SplitEnd> JoinSliverIntervals(std::vector<SplitEnd> a,
                                          const std::vector<double> &claim_bounds,
                                          double loop_length, double tau_id)
{
  std::vector<double> cb = claim_bounds;
  std::sort(cb.begin(), cb.end());
  std::size_t i = 0;
  while (a.size() > 2 && i < a.size() - 1)
  {
    if (a[i + 1].t - a[i].t > tau_id)
    {
      i++;
      continue;
    }
    const bool inner_l = 0 < i, inner_r = i + 1 < a.size() - 1;
    if (inner_l && !IsClaimBound(a[i].t, cb, loop_length, tau_id))
    {
      a.erase(a.begin() + i);  // joins the left interval
    }
    else if (inner_r && !IsClaimBound(a[i + 1].t, cb, loop_length, tau_id))
    {
      a.erase(a.begin() + i + 1);  // joins the right interval
    }
    else if (inner_l && inner_r)
    {
      a[i] = SplitEnd{0.5 * (a[i].t + a[i + 1].t)};  // P5's own end
      a.erase(a.begin() + i + 1);
    }
    else
    {
      a.erase(a.begin() + (inner_l ? i : i + 1));
    }
    i = i > 0 ? i - 1 : 0;
  }
  return a;
}

namespace
{

// The claim bounds of a stretch inside its span, each with its claim (tiers.py:74-81,
// split.py: 148-158): a closed stretch's bound within tau_id of its start IS its start; a
// closed stretch of one whole-loop claim has none. Sorted; equal values kept once (the
// first in walk order).
std::vector<SplitEnd> InnerAnchors(const Stretch &s, const SplitChain &chain,
                                   const ClaimSet &claims, const SplitParams &p,
                                   std::vector<double> &bound_values)
{
  const double L = chain.q.back();
  const std::int32_t c0 = s.claims.front();
  if (s.closed && s.claims.size() == 1 && claims.t1_r[c0] - claims.t0_r[c0] >= L - p.tau_id)
  {
    return {};
  }
  const double span0 = s.t0, span1 = s.closed ? s.t0 + L : s.t1;
  std::vector<SplitEnd> out;
  for (const std::int32_t c : s.claims)
  {
    for (std::uint8_t side = 0; side < 2; side++)
    {
      const double t = side == 0 ? claims.t0_r[c] : claims.t1_r[c];
      bound_values.push_back(t);
      for (int k = chain.loop ? -2 : 0; k <= (chain.loop ? 2 : 0); k++)
      {
        const double tt = t + static_cast<double>(k) * L;
        const bool at_start = s.closed && std::abs(tt - span0) <= p.tau_id;
        if (at_start)
        {
          out.push_back({span0, c0, 0, 0});
        }
        else if (span0 < tt && tt < span1)
        {
          out.push_back({tt, c, side, static_cast<std::int8_t>(k)});
        }
      }
    }
  }
  std::stable_sort(out.begin(), out.end(),
                   [](const SplitEnd &u, const SplitEnd &v) { return u.t < v.t; });
  out.erase(std::unique(out.begin(), out.end(),
                        [](const SplitEnd &u, const SplitEnd &v) { return u.t == v.t; }),
            out.end());
  return out;
}

}  // namespace

std::vector<SplitPiece> SplitStretch(const Stretch &s, const SplitChain &chain,
                                     const ClaimSet &claims, const SplitParams &p)
{
  const double L = chain.q.back();
  std::vector<double> bound_values;
  std::vector<SplitEnd> anchors = InnerAnchors(s, chain, claims, p, bound_values);
  if (s.closed)
  {
    if (anchors.empty())
    {
      if (!std::isfinite(chain.a10))
      {
        throw std::invalid_argument(
            "SplitStretch: an anchor-free loop without its A10 start");
      }
      anchors.push_back({s.t0 + FloorMod(chain.a10 - s.t0, L)});  // C2: P2's A10 start
    }
    SplitEnd end = anchors.front();
    end.base = std::isnan(end.base) ? end.t : end.base;
    end.t += L;
    end.turn = static_cast<std::int8_t>(end.claim >= 0 ? end.turn + 1 : 0);
    anchors.push_back(end);
  }
  else
  {
    const bool joined = s.claims.front() > s.claims.back();  // across a loop's start
    anchors.insert(anchors.begin(), SplitEnd{s.t0, s.claims.front(), 0,
                                             static_cast<std::int8_t>(joined ? -1 : 0)});
    anchors.push_back({s.t1, s.claims.back(), 1, 0});
  }
  anchors =
      JoinSliverIntervals(std::move(anchors), bound_values, chain.loop ? L : 0.0, p.tau_id);
  std::vector<SplitPiece> pieces;
  for (std::size_t i = 0; i + 1 < anchors.size(); i++)
  {
    const auto cut = CutInterval(anchors[i].t, anchors[i + 1].t, p.l_cap, p.tau_id);
    for (std::size_t k = 0; k < cut.size(); k++)
    {
      const SplitEnd lo = k == 0 ? anchors[i] : SplitEnd{cut[k][0]};
      const SplitEnd hi = k + 1 == cut.size() ? anchors[i + 1] : SplitEnd{cut[k][1]};
      if (hi.t > lo.t)
      {
        pieces.push_back({s.chain, lo, hi});
      }
    }
  }
  return pieces;
}

double SpansDiameter(const std::vector<SplitPiece> &spans,
                     const std::vector<SplitChain> &chains)
{
  std::vector<Point3> P;
  for (const SplitPiece &s : spans)
  {
    const std::vector<Point3> Q = ChainPoints(chains[s.chain], s.lo.t, s.hi.t);
    P.insert(P.end(), Q.begin(), Q.end());
  }
  double d = 0.0;
  for (std::size_t i = 0; i < P.size(); i++)
  {
    for (std::size_t j = i + 1; j < P.size(); j++)
    {
      const Point3 w = Sub(P[i], P[j]);
      d = std::max(d, std::sqrt(Dot(w, w)));
    }
  }
  return d;
}

namespace
{

// The caps of a union (note 4.4): arclength (span order) <= lambda_cap + tau_id, then the
// diameter <= l_cap + tau_id [B13 split.py:338, 393].
bool HoldsCaps(const std::vector<SplitPiece> &spans, const std::vector<SplitChain> &chains,
               const SplitParams &p, double l_cap, double lambda_cap)
{
  double arc = 0.0;
  for (const SplitPiece &s : spans)
  {
    arc += s.hi.t - s.lo.t;
  }
  return arc <= lambda_cap + p.tau_id && SpansDiameter(spans, chains) <= l_cap + p.tau_id;
}

// X4 (a)'s choices: a short piece's shorter along-chain neighbour; none when its two
// neighbours' lengths are within tau (orientation-free) [B13 split.py:291-306].
std::vector<std::int64_t> ShortChoices(const std::vector<double> &len,
                                       const std::vector<bool> &is_short, double tau,
                                       bool closed)
{
  const std::size_t n = len.size();
  std::vector<std::int64_t> choice(n, -1);
  for (std::size_t i = 0; i < n; i++)
  {
    std::vector<std::size_t> nb;
    if (is_short[i] && (i > 0 || closed))
    {
      nb.push_back((i + n - 1) % n);
    }
    if (is_short[i] && (i + 1 < n || closed))
    {
      nb.push_back((i + 1) % n);
    }
    nb.erase(std::remove(nb.begin(), nb.end(), i), nb.end());
    if (nb.empty() || (nb.size() == 2 && std::abs(len[nb[0]] - len[nb[1]]) <= tau))
    {
      continue;  // (on a closed stretch of two pieces both neighbours are one: no choice)
    }
    choice[i] = static_cast<std::int64_t>(
        nb.size() == 2 && len[nb[1]] < len[nb[0]] ? nb[1] : nb[0]);
  }
  return choice;
}

// One turn of the loop added to an end (a claim's end keeps its claim, one more turn).
SplitEnd NextTurn(SplitEnd e, double L)
{
  e.base = std::isnan(e.base) ? e.t : e.base;
  e.t += L;
  e.turn = static_cast<std::int8_t>(e.claim >= 0 ? e.turn + 1 : 0);
  return e;
}

}  // namespace

namespace
{

// The units of the join: one per root (its smallest piece), in index order; a unit across a
// closed stretch's start is read in loop order [B13 split.py:344-355].
std::vector<std::vector<SplitPiece>> UnitsOf(const std::vector<SplitPiece> &pieces,
                                             const std::vector<std::size_t> &parent,
                                             const std::vector<SplitChain> &chains,
                                             bool closed)
{
  const std::size_t n = pieces.size();
  std::vector<std::vector<std::size_t>> groups;
  std::vector<std::int64_t> group_of(n, -1);
  for (std::size_t k = 0; k < n; k++)
  {
    std::int64_t &g = group_of[parent[k]];
    if (g < 0)
    {
      g = static_cast<std::int64_t>(groups.size());
      groups.emplace_back();
    }
    groups[g].push_back(k);
  }
  std::vector<std::vector<SplitPiece>> units;
  for (const std::vector<std::size_t> &g : groups)
  {
    std::size_t cut = 0;
    if (closed && g.front() == 0 && g.back() == n - 1 && g.size() < n)
    {
      for (cut = 1; g[cut] == g[cut - 1] + 1; cut++)
      {
      }
    }
    const double L = chains[pieces[g.front()].chain].q.back();
    std::vector<SplitPiece> unit;
    for (std::size_t q = cut; q < g.size(); q++)
    {
      unit.push_back(pieces[g[q]]);
    }
    for (std::size_t q = 0; q < cut; q++)  // after the wrap: one turn on
    {
      const SplitPiece &pc = pieces[g[q]];
      unit.push_back({pc.chain, NextTurn(pc.lo, L), NextTurn(pc.hi, L)});
    }
    units.push_back(std::move(unit));
  }
  return units;
}

}  // namespace

void AppendUnitSpans(const std::vector<SplitPiece> &unit, const SplitParams &p,
                     std::vector<SplitPiece> &out)
{
  bool contiguous = true;
  for (std::size_t k = 0; k + 1 < unit.size(); k++)
  {
    contiguous = contiguous && std::abs(unit[k].hi.t - unit[k + 1].lo.t) <= p.tau_id;
  }
  if (contiguous)
  {
    out.push_back({unit.front().chain, unit.front().lo, unit.back().hi});
  }
  else
  {
    out.insert(out.end(), unit.begin(), unit.end());
  }
}

std::vector<std::vector<SplitPiece>> JoinShort(const std::vector<SplitPiece> &pieces,
                                               const std::vector<SplitChain> &chains,
                                               const SplitParams &p, bool closed)
{
  const std::size_t n = pieces.size();
  std::vector<double> len(n);
  std::vector<bool> is_short(n);
  for (std::size_t i = 0; i < n; i++)
  {
    len[i] = pieces[i].hi.t - pieces[i].lo.t;
    is_short[i] = len[i] < p.l_cap / 2.0 - p.tau_id;  // K5 with C14's band
  }
  const std::vector<std::int64_t> choice =
      n < 2 ? std::vector<std::int64_t>(n, -1) : ShortChoices(len, is_short, p.tau, closed);
  // into[j]: the shorts that join j (a long piece, or the short that chose j back: once)
  std::vector<std::vector<std::size_t>> into(n);
  for (std::size_t i = 0; i < n; i++)
  {
    const std::int64_t j = choice[i];
    if (j >= 0 && (!is_short[j] || (choice[j] == static_cast<std::int64_t>(i) &&
                                    static_cast<std::size_t>(j) > i)))
    {
      into[j].push_back(i);
    }
  }
  std::vector<std::size_t> parent(n);
  std::iota(parent.begin(), parent.end(), std::size_t{0});
  const auto caps = [&](std::vector<std::size_t> g)
  {
    std::sort(g.begin(), g.end());
    std::vector<SplitPiece> spans;
    for (const std::size_t k : g)
    {
      spans.push_back(pieces[k]);
    }
    return HoldsCaps(spans, chains, p, p.l_cap, p.lambda_cap);
  };
  const auto unite = [&parent](const std::vector<std::size_t> &g)
  {
    const std::size_t root = *std::min_element(g.begin(), g.end());
    for (const std::size_t k : g)
    {
      parent[k] = root;
    }
  };
  for (std::size_t j = 0; j < n; j++)
  {
    if (into[j].size() == 1 && caps({j, into[j][0]}))
    {
      unite({j, into[j][0]});
    }
    else if (into[j].size() == 2)
    {
      const std::size_t a = into[j][0], b = into[j][1];
      if (caps({a, j, b}))
      {
        unite({a, j, b});
        continue;
      }
      const bool ca = caps({a, j}), cb = caps({b, j});
      if (ca && cb &&
          std::abs(len[a] - len[b]) > p.tau)  // C4: the shorter; within tau none
      {
        unite({len[a] < len[b] ? a : b, j});
      }
      else if (ca != cb)
      {
        unite({ca ? a : b, j});
      }
    }
  }
  return UnitsOf(pieces, parent, chains, closed);
}

std::vector<std::vector<SplitPiece>> Merge(const std::vector<SplitPiece> &units,
                                           const std::vector<SplitChain> &chains,
                                           const SplitParams &p, double l_cap,
                                           double lambda_cap)
{
  const std::size_t n = units.size();
  std::vector<Point3> mid(n);
  std::vector<std::size_t> order(n);
  for (std::size_t i = 0; i < n; i++)
  {
    mid[i] = ChainPosition(chains[units[i].chain], (units[i].lo.t + units[i].hi.t) / 2.0);
    order[i] = i;
  }
  std::sort(order.begin(), order.end(), [&mid](std::size_t a, std::size_t b)
            { return mid[a][0] < mid[b][0] || (mid[a][0] == mid[b][0] && a < b); });
  const double r = p.d_merge - p.tau_id;  // C14's band
  std::vector<std::array<std::size_t, 2>> pair;
  std::vector<double> pair_d, best(n, std::numeric_limits<double>::infinity());
  for (std::size_t a = 0; a < n; a++)  // a sweep along x finds every pair closer than r
  {
    for (std::size_t b = a + 1; b < n && mid[order[b]][0] - mid[order[a]][0] < r; b++)
    {
      const std::size_t i = std::min(order[a], order[b]), j = std::max(order[a], order[b]);
      const Point3 w = Sub(mid[i], mid[j]);
      const double d = std::sqrt(Dot(w, w));
      if (d < r)
      {
        pair.push_back({i, j});
        pair_d.push_back(d);
        best[i] = std::min(best[i], d);
        best[j] = std::min(best[j], d);
      }
    }
  }
  std::vector<std::vector<std::size_t>> nearest(n);
  for (std::size_t k = 0; k < pair.size(); k++)  // C5: within tau of the best
  {
    const auto [i, j] = pair[k];
    if (pair_d[k] <= best[i] + p.tau)
    {
      nearest[i].push_back(j);
    }
    if (pair_d[k] <= best[j] + p.tau)
    {
      nearest[j].push_back(i);
    }
  }
  std::vector<bool> used(n, false);
  std::vector<std::vector<SplitPiece>> groups;
  for (std::size_t i = 0; i < n; i++)
  {
    if (used[i])
    {
      continue;
    }
    used[i] = true;
    if (nearest[i].size() == 1)
    {
      const std::size_t j = nearest[i][0];
      if (!used[j] && nearest[j].size() == 1 && nearest[j][0] == i &&
          HoldsCaps({units[i], units[j]}, chains, p, l_cap, lambda_cap))
      {
        used[j] = true;
        groups.push_back({units[i], units[j]});
        continue;
      }
    }
    groups.push_back({units[i]});
  }
  return groups;
}

std::vector<ReadingRun> ReadingRuns(const ChainMembers &members, const SplitChain &chain,
                                    double tol)
{
  const double L = chain.q.back();
  const auto by_start = [](const ReadingRun &x, const ReadingRun &y) { return x.a < y.a; };
  std::vector<ReadingRun> cl;
  for (std::size_t j = 0; j < members.a.size(); j++)
  {
    cl.push_back({static_cast<std::int32_t>(j), members.a[j], members.b[j]});
  }
  std::stable_sort(cl.begin(), cl.end(), by_start);
  if (members.loop_window)
  {
    cl.assign(1, {-2, 0.0, L});
  }
  double start = 0.0, end = L;
  if (chain.loop && !cl.empty())
  {
    if (cl.back().b > L)
    {
      const ReadingRun c = cl.back();
      cl.pop_back();
      cl.insert(cl.begin(), {c.member, c.a - L, c.b - L});
    }
    start = cl.front().a;
    end = start + L;
  }
  std::vector<ReadingRun> runs;
  double cur = start;
  for (const ReadingRun &c : cl)
  {
    if (c.a > cur + tol)
    {
      runs.push_back({-1, cur, c.a});
    }
    runs.push_back({c.member, c.a <= cur + tol ? cur : c.a, c.b});
    cur = c.b;
  }
  if (cur < end - tol)
  {
    runs.push_back({-1, cur, end});
  }
  else if (!runs.empty() && cur != end)
  {
    runs.back().b = end;
  }
  if (chain.loop)
  {
    for (ReadingRun &r : runs)
    {
      if (r.b > L)
      {
        r.a -= L;
        r.b -= L;
      }
    }
    std::stable_sort(runs.begin(), runs.end(), by_start);
  }
  return runs;
}

std::int32_t TurnMemberOf(const std::vector<Stretch> &region,
                          const std::vector<SplitChain> &chains,
                          const std::vector<ChainMembers> &members, const SplitParams &p)
{
  if (region.size() != 1 || region[0].closed)
  {
    return -1;
  }
  const Stretch &s = region[0];
  const SplitChain &chain = chains[s.chain];
  const ChainMembers &m = members[s.chain];
  const double L = chain.q.back();
  const std::vector<double> shifts =
      chain.loop ? std::vector<double>{-L, 0.0, L} : std::vector<double>{0.0};
  for (const ReadingRun &r : ReadingRuns(m, chain, p.tau_id))
  {
    for (const double sft : shifts)
    {
      if (std::abs(s.t0 - (r.a + sft)) <= p.tau_id &&
          std::abs(s.t1 - (r.b + sft)) <= p.tau_id)
      {
        return (r.member >= 0 && m.turn[r.member]) ? r.member : -1;
      }
    }
  }
  return -1;
}

namespace
{

Point3 Cross(const Point3 &u, const Point3 &v)
{
  return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
}

Point3 Vertex(const std::array<double, 9> &t, int i)
{
  return {t[3 * i], t[3 * i + 1], t[3 * i + 2]};
}

// X2's sheet normal of a chain (templates.py:33-34, 85-86): (x_1 - x_0) x n_metal0, unit;
// zero is refused by name (the reference's 1e-300 guard would read every face parallel).
Point3 SheetNormal(const SplitChain &chain)
{
  const Point3 nz = chain.x.size() < 2 ? Point3{0.0, 0.0, 0.0}
                                       : Cross(Sub(chain.x[1], chain.x[0]), chain.n_metal0);
  const double n = std::sqrt(Dot(nz, nz));
  if (!(n > 0.0))
  {
    throw std::invalid_argument("X2: a chain whose sheet normal is zero");
  }
  return {nz[0] / n, nz[1] / n, nz[2] / n};
}

// A triangle's spread of heights over the sheet through x0 (normal nz) and its least |h|.
std::array<double, 2> SpreadAndLeast(const std::array<double, 9> &t, const Point3 &x0,
                                     const Point3 &nz)
{
  std::array<double, 3> h;
  for (int v = 0; v < 3; v++)
  {
    h[v] = Dot(Sub(Vertex(t, v), x0), nz);
  }
  const double lo = std::min({h[0], h[1], h[2]}), hi = std::max({h[0], h[1], h[2]});
  return {hi - lo, std::min({std::abs(h[0]), std::abs(h[1]), std::abs(h[2])})};
}

// The segments of a region's stretch polylines (split.py's chain_points).
std::vector<std::array<Point3, 2>> RegionSegments(const std::vector<Stretch> &region,
                                                  const std::vector<SplitChain> &chains)
{
  std::vector<std::array<Point3, 2>> segs;
  for (const Stretch &s : region)
  {
    const std::vector<Point3> P = ChainPoints(chains[s.chain], s.t0, s.t1);
    for (std::size_t i = 0; i + 1 < P.size(); i++)
    {
      segs.push_back({P[i], P[i + 1]});
    }
  }
  return segs;
}

}  // namespace

double SegmentTriangleDistance(const Point3 &P0, const Point3 &P1,
                               const std::array<double, 9> &t)
{
  const std::array<Point3, 3> T = {Vertex(t, 0), Vertex(t, 1), Vertex(t, 2)};
  double d = std::numeric_limits<double>::infinity();
  for (int i = 0; i < 3; i++)
  {
    d = std::min(d, SegmentSegmentDistance(P0, P1, T[i], T[(i + 1) % 3]));
  }
  const Point3 e1 = Sub(T[1], T[0]), e2 = Sub(T[2], T[0]);
  const Point3 c = Cross(e1, e2);
  const double nn = std::sqrt(Dot(c, c));
  const double d00 = Dot(e1, e1), d01 = Dot(e1, e2), d11 = Dot(e2, e2);
  const double den = d00 * d11 - d01 * d01;
  if (!(nn > 0.0) || !(den > 0.0))
  {
    return d;
  }
  const Point3 n = {c[0] / nn, c[1] / nn, c[2] / nn};
  const auto inside = [&](const Point3 &Q)
  {
    const Point3 w = Sub(Q, T[0]);
    const double d20 = Dot(w, e1), d21 = Dot(w, e2);
    const double v = (d11 * d20 - d01 * d21) / den, u = (d00 * d21 - d01 * d20) / den;
    return v >= 0.0 && u >= 0.0 && u + v <= 1.0;
  };
  for (const Point3 &Q : {P0, P1})
  {
    const double h = Dot(Sub(Q, T[0]), n);
    if (inside({Q[0] - h * n[0], Q[1] - h * n[1], Q[2] - h * n[2]}))
    {
      d = std::min(d, std::abs(h));
    }
  }
  const double h0 = Dot(Sub(P0, T[0]), n), h1 = Dot(Sub(P1, T[0]), n);
  if (h0 * h1 < 0.0)
  {
    const double f = h0 / (h0 - h1);
    if (inside({P0[0] + f * (P1[0] - P0[0]), P0[1] + f * (P1[1] - P0[1]),
                P0[2] + f * (P1[2] - P0[2])}))
    {
      d = 0.0;
    }
  }
  return d;
}

namespace
{

// THE FAR TEST OF THE DOMAIN TEST'S SCANS (it changes no decision). DomainClear and
// FacingGap measure every stretch segment of a region against every item segment and
// triangle of the chip; an item whose box lies farther from the region's box than the
// radius plus a reach is passed over, by bounds on the values the two distance routines
// COMPUTE (u = 2^-53; M the largest coordinate met; this unit keeps every operation as
// written):
//  (a) SegmentSegmentDistance returns |w| of w = (P0 - Q0) + s d1 - t d2 with s and t in
//      [0, 1] after their clamps: the difference of a point of each segment, each inside
//      its segment's box up to the rounding of five operations (20 u M in all): a gap g of
//      the two boxes along one axis gives a value >= (g - 20 u M)(1 - 3 u).
//  (b) SegmentTriangleDistance is the least of three such values (the triangle's edges)
//      and, for a triangle of positive normal and Gram determinant, of |h| at a segment
//      end whose foot passes the barycentric test, and 0 when the crossing point passes
//      it. With sigma the computed sin^2 of the angle at the first vertex (>= 1e-8) and
//      eta = 64 u W / (sigma min(|e1|, |e2|)) <= 1 / 8 (W: a bound of every |X - T0|
//      met), the computed coordinates v, u of a point X differ from the exact ones of its
//      projection onto the triangle's plane by at most eta / 3.99 + 1.8e-7 (|v| or |u|),
//      and X leaves that plane by at most 0.49 eta L (L the longer of e1, e2): a point
//      passing the computed test lies within (3 eta + 8e-7) L of a point of the triangle.
//      The foot of an end Q with |h| <= r lies within r (1 + 6 u) of Q, and the crossing
//      point in the segment's box up to 5 u M: a triangle whose box is farther than r +
//      slack + (4 eta + 1e-5) L from the region's answers a value > r for every segment.
// A triangle of positive normal without that certificate is never passed over; the slack
// 1e-6 (M + r) is 4e8 times the rounding terms. A NaN anywhere compares false: not far.
class ItemFar
{
public:
  struct RegionBox
  {
    std::array<double, 6> box = {};  // lo x y z, hi x y z of the region's segments
    double reach = 0.0;              // r + slack
    double W = 0.0;                  // the bound of every distance met, for eta
  };

  explicit ItemFar(const ItemSet &items)
  {
    seg_.resize(items.seg_a.size());
    for (std::size_t q = 0; q < seg_.size(); q++)
    {
      seg_[q] = BoxOf(std::array<Point3, 2>{items.seg_a[q], items.seg_b[q]});
    }
    tri_.resize(items.tri.size());
    tri_long_.resize(tri_.size());
    tri_eta_.resize(tri_.size());
    constexpr double inf = std::numeric_limits<double>::infinity();
    for (std::size_t t = 0; t < tri_.size(); t++)
    {
      const std::array<Point3, 3> T = {Vertex(items.tri[t], 0), Vertex(items.tri[t], 1),
                                       Vertex(items.tri[t], 2)};
      tri_[t] = BoxOf(T);
      // The routine's own numbers, by its own expressions.
      const Point3 e1 = Sub(T[1], T[0]), e2 = Sub(T[2], T[0]);
      const Point3 c = Cross(e1, e2);
      const double nn = std::sqrt(Dot(c, c));
      const double d00 = Dot(e1, e1), d01 = Dot(e1, e2), d11 = Dot(e2, e2);
      const double den = d00 * d11 - d01 * d01;
      tri_long_[t] = inf, tri_eta_[t] = inf;
      if (!(nn > 0.0) || !(den > 0.0) || !(den >= 1.0e-8 * (d00 * d11)))
      {
        continue;  // never passed over
      }
      const double sigma = den / (d00 * d11);
      const double longer = std::sqrt(std::max(d00, d11)),
                   shorter = std::sqrt(std::min(d00, d11));
      tri_long_[t] = longer;
      tri_eta_[t] = 64.0 * (0.5 * std::numeric_limits<double>::epsilon()) /
                    (sigma * shorter);  // eta / W
    }
    for (const auto &b : seg_)
    {
      Grow(b);
    }
    for (const auto &b : tri_)
    {
      Grow(b);
    }
  }

  RegionBox Box(const std::vector<std::array<Point3, 2>> &segs, double r) const
  {
    RegionBox out;
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    out.box = {nan, nan, nan, nan, nan, nan};  // no segment: nothing is far
    double m = max_abs_;
    bool first = true;
    for (const auto &s : segs)
    {
      const std::array<double, 6> b = BoxOf(s);
      for (int i = 0; i < 3; i++)
      {
        out.box[i] = first ? b[i] : std::min(out.box[i], b[i]);
        out.box[3 + i] = first ? b[3 + i] : std::max(out.box[3 + i], b[3 + i]);
        m = std::max({m, std::abs(b[i]), std::abs(b[3 + i])});
      }
      first = false;
    }
    out.reach = r + 1.0e-6 * (m + r);
    out.W = 8.0 * m + 2.0 * r;
    return out;
  }

  // No stretch segment of the region comes within r of item segment q (computed value).
  bool SegmentFar(std::size_t q, const RegionBox &region) const
  {
    return q < seg_.size() && Apart(seg_[q], region.box, region.reach);
  }

  // No stretch segment of the region comes within r of triangle t (computed value).
  bool TriangleFar(std::size_t t, const RegionBox &region) const
  {
    if (t >= tri_.size())
    {
      return false;
    }
    const double eta = tri_eta_[t] * region.W;
    return eta <= 0.125 &&
           Apart(tri_[t], region.box, region.reach + (4.0 * eta + 1.0e-5) * tri_long_[t]);
  }

private:
  template <class Points>
  static std::array<double, 6> BoxOf(const Points &P)
  {
    std::array<double, 6> b = {P[0][0], P[0][1], P[0][2], P[0][0], P[0][1], P[0][2]};
    for (const Point3 &x : P)
    {
      for (int i = 0; i < 3; i++)
      {
        b[i] = std::min(b[i], x[i]);
        b[3 + i] = std::max(b[3 + i], x[i]);
      }
    }
    return b;
  }

  // The boxes lie farther apart than `reach` along one axis.
  static bool Apart(const std::array<double, 6> &a, const std::array<double, 6> &b,
                    double reach)
  {
    for (int i = 0; i < 3; i++)
    {
      if (a[i] - b[3 + i] > reach || b[i] - a[3 + i] > reach)
      {
        return true;
      }
    }
    return false;
  }

  void Grow(const std::array<double, 6> &b)
  {
    for (const double v : b)
    {
      max_abs_ = std::max(max_abs_, std::abs(v));
    }
  }

  std::vector<std::array<double, 6>> seg_, tri_;
  std::vector<double> tri_long_, tri_eta_;  // L; eta / W (+inf: never passed over)
  double max_abs_ = 0.0;
};

// DomainClear; far (given): the items it shows far from the region are passed over.
bool DomainClearWith(const std::vector<Stretch> &region,
                     const std::vector<SplitChain> &chains, const ItemSet &items,
                     const SplitParams &p, const ItemFar *far)
{
  const double r = kTemplateRadiusR * p.R;
  const std::vector<std::array<Point3, 2>> segs = RegionSegments(region, chains);
  const ItemFar::RegionBox box = far ? far->Box(segs, r) : ItemFar::RegionBox{};
  for (std::size_t q = 0; q < items.seg_item.size(); q++)
  {
    const std::uint8_t kind = items.kind[items.seg_item[q]];
    if (kind == kItemLine || kind == kItemBent)
    {
      continue;  // a part: the member's context (X2_PARTS_BLOCK False; no image, C12)
    }
    if (far && far->SegmentFar(q, box))
    {
      continue;  // every distance below is >= r
    }
    for (const auto &s : segs)
    {
      if (SegmentSegmentDistance(s[0], s[1], items.seg_a[q], items.seg_b[q]) < r)
      {
        return false;
      }
    }
  }
  const SplitChain &ch = chains[region.front().chain];
  std::optional<Point3> nz;
  for (std::size_t t = 0; t < items.tri_item.size(); t++)
  {
    if (far && far->TriangleFar(t, box))
    {
      continue;  // no segment meets it
    }
    bool meets = false;
    for (const auto &s : segs)
    {
      const Point3 u = Sub(s[1], s[0]);
      if (Dot(u, u) > 0.0 && SegmentTriangleDistance(s[0], s[1], items.tri[t]) < r)
      {
        meets = true;
        break;
      }
    }
    if (!meets)
    {
      continue;
    }
    if (items.kind[items.tri_item[t]] != kItemMFace)
    {
      return false;  // a TRUNC item, or a dielectric face (never a facing metal plane)
    }
    if (!nz)
    {
      nz = SheetNormal(ch);
    }
    if (!(SpreadAndLeast(items.tri[t], ch.x[0], *nz)[0] <= p.tau))
    {
      return false;  // a metal face not parallel to the sheet
    }
  }
  return true;
}

// FacingGap; far (given): the triangles it shows far from the region are passed over.
double FacingGapWith(const std::vector<Stretch> &region,
                     const std::vector<SplitChain> &chains, const ItemSet &items,
                     const SplitParams &p, const ItemFar *far)
{
  const double r = kTemplateRadiusR * p.R;
  const std::vector<std::array<Point3, 2>> segs = RegionSegments(region, chains);
  const ItemFar::RegionBox box = far ? far->Box(segs, r) : ItemFar::RegionBox{};
  const SplitChain &ch = chains[region.front().chain];
  std::optional<Point3> nz;
  double g = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t t = 0; t < items.tri_item.size(); t++)
  {
    if (items.kind[items.tri_item[t]] != kItemMFace || (far && far->TriangleFar(t, box)) ||
        std::none_of(segs.begin(), segs.end(), [&](const std::array<Point3, 2> &s)
                     { return SegmentTriangleDistance(s[0], s[1], items.tri[t]) <= r; }))
    {
      continue;
    }
    if (!nz)
    {
      nz = SheetNormal(ch);
    }
    const std::array<double, 2> sl = SpreadAndLeast(items.tri[t], ch.x[0], *nz);
    if (sl[0] <= p.tau && sl[1] > p.tau && !(g <= sl[1]))
    {
      g = sl[1];
    }
  }
  return g;
}

// TemplateTest; far as above.
RegionTemplate TemplateTestWith(const std::vector<Stretch> &region,
                                const std::vector<SplitChain> &chains,
                                const std::vector<ChainMembers> &members,
                                const ItemSet &items, const SplitParams &p,
                                const ItemFar *far)
{
  RegionTemplate out;
  const std::int32_t m = TurnMemberOf(region, chains, members, p);
  if (m < 0 || !DomainClearWith(region, chains, items, p, far))
  {
    return out;
  }
  out.member = m;
  out.facing_gap = FacingGapWith(region, chains, items, p, far);
  return out;
}

}  // namespace

bool DomainClear(const std::vector<Stretch> &region, const std::vector<SplitChain> &chains,
                 const ItemSet &items, const SplitParams &p)
{
  return DomainClearWith(region, chains, items, p, nullptr);
}

double FacingGap(const std::vector<Stretch> &region, const std::vector<SplitChain> &chains,
                 const ItemSet &items, const SplitParams &p)
{
  return FacingGapWith(region, chains, items, p, nullptr);
}

RegionTemplate TemplateTest(const std::vector<Stretch> &region,
                            const std::vector<SplitChain> &chains,
                            const std::vector<ChainMembers> &members, const ItemSet &items,
                            const SplitParams &p)
{
  return TemplateTestWith(region, chains, members, items, p, nullptr);
}

std::array<double, 2> CapsuleInterval(const Point3 &p0, const Point3 &u, double L,
                                      const Point3 &A, const Point3 &B, double r)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  double lo = inf, hi = -inf;
  for (const Point3 &Q : {A, B})
  {
    const Point3 w = Sub(p0, Q);
    const double b = Dot(w, u), c = Dot(w, w) - r * r, disc = b * b - c;
    if (disc > 0.0)
    {
      const double sq = std::sqrt(disc);
      lo = std::min(lo, -b - sq);
      hi = std::max(hi, -b + sq);
    }
  }
  const Point3 d = Sub(B, A);
  const double M = std::sqrt(Dot(d, d));
  if (M > 0.0)
  {
    const Point3 v = {d[0] / M, d[1] / M, d[2] / M}, w = Sub(p0, A);
    const double a_ = Dot(w, v), b_ = Dot(u, v);
    const Point3 wp = {w[0] - a_ * v[0], w[1] - a_ * v[1], w[2] - a_ * v[2]};
    const Point3 up = {u[0] - b_ * v[0], u[1] - b_ * v[1], u[2] - b_ * v[2]};
    const double qa = Dot(up, up), qb = 2.0 * Dot(wp, up), qc = Dot(wp, wp) - r * r;
    double c_lo = inf, c_hi = -inf;
    if (qa > 0.0)
    {
      const double disc = qb * qb - 4.0 * qa * qc;
      if (disc > 0.0)
      {
        const double sq = std::sqrt(disc);
        c_lo = (-qb - sq) / (2.0 * qa);
        c_hi = (-qb + sq) / (2.0 * qa);
      }
    }
    else if (qc < 0.0)
    {
      c_lo = -inf;
      c_hi = inf;
    }
    const bool in_slab = a_ >= 0.0 && a_ <= M;
    double sl_lo = in_slab ? -inf : inf, sl_hi = in_slab ? inf : -inf;
    if (std::abs(b_) > 0.0)
    {
      const double s1 = (0.0 - a_) / b_, s2 = (M - a_) / b_;
      sl_lo = std::min(s1, s2);
      sl_hi = std::max(s1, s2);
    }
    const double cl = std::max(c_lo, sl_lo), ch = std::min(c_hi, sl_hi);
    if (ch > cl)
    {
      lo = std::min(lo, cl);
      hi = std::max(hi, ch);
    }
  }
  return {std::max(lo, 0.0), std::min(hi, L)};
}

namespace
{

// E_in from the query's sub-edges (P1's order: by id): per sub-edge of a counted class the
// union of its capsule intervals, sorted by (start, end), its pieces summed in that order.
WindowContent ContentOf(std::vector<std::int64_t> subedges,
                        const std::vector<std::array<Point3, 2>> &segs,
                        const EdgeClassification &ec, double r)
{
  std::sort(subedges.begin(), subedges.end());
  subedges.erase(std::unique(subedges.begin(), subedges.end()), subedges.end());
  WindowContent out;
  std::vector<std::array<double, 2>> iv;
  for (const std::int64_t e : subedges)
  {
    const std::int8_t cls = ec.edge_class[e];
    if (cls != kClassS && cls != kClassP && cls != kClassC && cls != kClassF &&
        cls != kClassW)
    {
      continue;
    }
    const Point3 &a = ec.node[ec.edge[e][0]], &b = ec.node[ec.edge[e][1]];
    const Point3 d = Sub(b, a);
    const double L = std::sqrt(Dot(d, d));
    if (!(L > 0.0))
    {
      continue;
    }
    const Point3 u = {d[0] / L, d[1] / L, d[2] / L};
    iv.clear();
    for (const auto &s : segs)
    {
      const std::array<double, 2> c = CapsuleInterval(a, u, L, s[0], s[1], r);
      if (c[1] > c[0])
      {
        iv.push_back(c);
      }
    }
    if (iv.empty())
    {
      continue;
    }
    std::sort(iv.begin(), iv.end());
    double cur = -std::numeric_limits<double>::infinity(), len = 0.0;
    for (const auto &c : iv)
    {
      if (c[1] > cur)
      {
        len += c[1] - std::max(c[0], cur);
        cur = c[1];
      }
    }
    out.e_in += len;
    out.terms++;
  }
  return out;
}

}  // namespace

WindowContent Content(const std::vector<SplitPiece> &spans,
                      const std::vector<SplitChain> &chains,
                      const EdgeClassification &metal_edges,
                      const std::vector<double> &layer_z, const MetalInBoxFunction &metal,
                      const SplitParams &p)
{
  const double r = kContentRadiusR * p.R;
  std::vector<std::array<Point3, 2>> segs;
  std::vector<Point3> P;
  for (const SplitPiece &s : spans)
  {
    const std::vector<Point3> Q = ChainPoints(chains[s.chain], s.lo.t, s.hi.t);
    for (std::size_t i = 0; i + 1 < Q.size(); i++)
    {
      segs.push_back({Q[i], Q[i + 1]});
    }
    P.insert(P.end(), Q.begin(), Q.end());
  }
  WindowContent out;
  if (P.empty())
  {
    return out;
  }
  MetalInBoxQuery box = DilatedBox(P, r, -1);
  double z0 = P[0][2], z1 = P[0][2];
  for (const Point3 &x : P)
  {
    z0 = std::min(z0, x[2]);
    z1 = std::max(z1, x[2]);
  }
  for (std::size_t l = 0; l < layer_z.size(); l++)
  {
    if (layer_z[l] >= z0 - r && layer_z[l] <= z1 + r)
    {
      box.layers.push_back(static_cast<std::int32_t>(l));
    }
  }
  return ContentOf(metal(box).subedge, segs, metal_edges, r);
}

namespace
{

bool OverCap(const WindowContent &c, const SplitParams &p)
{
  return c.e_in > kContentCapR * p.R + static_cast<double>(c.terms) * p.tau_id;
}

// A group's arclength (its spans' lengths summed in (chain, t0) order) and diameter.
void Measure(CappedGroup &g, const std::vector<SplitChain> &chains)
{
  std::vector<std::size_t> o(g.spans.size());
  std::iota(o.begin(), o.end(), std::size_t{0});
  std::stable_sort(o.begin(), o.end(),
                   [&g](std::size_t i, std::size_t j)
                   {
                     const SplitPiece &x = g.spans[i], &y = g.spans[j];
                     return x.chain != y.chain ? x.chain < y.chain : x.lo.t < y.lo.t;
                   });
  g.arclength = 0.0;
  for (const std::size_t i : o)
  {
    g.arclength += g.spans[i].hi.t - g.spans[i].lo.t;
  }
  g.diameter = SpansDiameter(g.spans, chains);
}

// One span cut into m equal parts [B13 split.py:489-492]: its own ends kept, the inner ends
// lo + (hi - lo) j / m each formed once and shared by its two parts.
std::vector<SplitPiece> Halve(const SplitPiece &sp, double half, double tau_id)
{
  const double a = sp.lo.t, b = sp.hi.t;
  const double md = std::ceil((b - a - tau_id) / half);
  const long m = std::max(CountOf(md < 0.0 ? 0.0 : md, "a halving's parts"), 1L);
  std::vector<SplitPiece> out;
  SplitEnd lo = sp.lo;
  for (long j = 1; j <= m; j++)
  {
    const SplitEnd hi =
        j == m ? sp.hi
               : SplitEnd{a + (b - a) * static_cast<double>(j) / static_cast<double>(m), -1,
                          0, 0};
    out.push_back({sp.chain, lo, hi});
    lo = hi;
  }
  return out;
}

}  // namespace

std::vector<CappedGroup> CappedGroups(const std::vector<RegionPieces> &regions,
                                      const std::vector<SplitChain> &chains,
                                      const EdgeClassification &metal_edges,
                                      const std::vector<double> &layer_z,
                                      const MetalInBoxFunction &metal, const SplitParams &p)
{
  const auto content = [&](const std::vector<SplitPiece> &spans)
  { return Content(spans, chains, metal_edges, layer_z, metal, p); };
  std::vector<CappedGroup> out, over, halved;
  for (const RegionPieces &rp : regions)
  {
    for (std::vector<SplitPiece> &spans :
         Merge(rp.pieces, chains, p, p.l_cap, p.lambda_cap))
    {
      CappedGroup g;
      g.spans = std::move(spans);
      g.l_cap = p.l_cap;
      g.region = rp.region;
      const WindowContent c = content(g.spans);
      g.e_in = c.e_in;
      (OverCap(c, p) ? over : out).push_back(std::move(g));
    }
  }
  for (const CappedGroup &g : over)
  {
    std::vector<SplitPiece> sub;
    for (const SplitPiece &sp : g.spans)
    {
      const double m = (sp.lo.t + sp.hi.t) / 2.0;
      const WindowContent c0 =
          content({SplitPiece{sp.chain, {m, -1, 0, 0}, {m + p.tau_id, -1, 0, 0}}});
      if (OverCap(c0, p))
      {
        CappedGroup t4;
        t4.spans = {sp};
        t4.l_cap = g.l_cap;
        t4.region = g.region;
        t4.e_in = c0.e_in;
        t4.tier = kTierContent;
        t4.zero_claim = true;
        out.push_back(std::move(t4));
        continue;
      }
      const std::vector<SplitPiece> h = Halve(sp, g.l_cap / 2.0, p.tau_id);
      sub.insert(sub.end(), h.begin(), h.end());
    }
    const double half = g.l_cap / 2.0;
    for (std::vector<SplitPiece> &spans : Merge(sub, chains, p, half, 2.0 * half))
    {
      CappedGroup h;
      h.spans = std::move(spans);
      h.l_cap = half;
      h.region = g.region;
      h.halved = true;
      const WindowContent c = content(h.spans);
      h.e_in = c.e_in;
      h.tier = OverCap(c, p) ? kTierContent : kTierWindow;
      halved.push_back(std::move(h));
    }
  }
  out.insert(out.end(), std::make_move_iterator(halved.begin()),
             std::make_move_iterator(halved.end()));
  for (CappedGroup &g : out)
  {
    Measure(g, chains);
  }
  return out;
}

SplitOutcome Split(const ClaimSet &claims, const std::vector<SplitChain> &chains,
                   const std::vector<ChainMembers> &members, const ItemSet &items,
                   const EdgeClassification &metal_edges,
                   const std::vector<double> &layer_z, const MetalInBoxFunction &metal,
                   const SplitParams &p)
{
  SplitOutcome out;
  out.stretches = Stretches(claims, chains);
  const std::vector<Stretch> &strs = out.stretches.stretches;
  out.region = Regions(strs, chains, p, metal);
  std::int64_t n_regions = 0;
  for (const std::int64_t r : out.region)
  {
    n_regions = std::max(n_regions, r + 1);
  }
  std::vector<std::vector<Stretch>> by_region(static_cast<std::size_t>(n_regions));
  for (std::size_t i = 0; i < strs.size(); i++)
  {
    by_region[out.region[i]].push_back(strs[i]);
  }
  std::vector<RegionPieces> pieces;
  const ItemFar far(items);  // the domain test's far items, passed over (no decision moves)
  for (std::int64_t rid = 0; rid < n_regions; rid++)
  {
    const std::vector<Stretch> &ss = by_region[rid];
    const RegionTemplate tpl = TemplateTestWith(ss, chains, members, items, p, &far);
    if (tpl.member >= 0)
    {
      out.t2_region.push_back(rid);
      out.t2.push_back(tpl);
      continue;
    }
    RegionPieces rp;
    rp.region = rid;
    for (const Stretch &s : ss)
    {
      const std::vector<SplitPiece> ordered = SplitStretch(s, chains[s.chain], claims, p);
      for (const std::vector<SplitPiece> &unit : JoinShort(ordered, chains, p, s.closed))
      {
        AppendUnitSpans(unit, p, rp.pieces);
      }
    }
    pieces.push_back(std::move(rp));
  }
  out.groups = CappedGroups(pieces, chains, metal_edges, layer_z, metal, p);
  return out;
}

}  // namespace palace::identv2::split
