// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B from the shared tip on): the tail class,
// read(), classify() and suite_read() [10ah:1119-1141, 1247-1372].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include "models/identificationv2readingpack.hpp"
#include "models/identificationv2sites.hpp"
#include "models/identificationv2stageb.hpp"

namespace palace::identv2
{

using namespace sites_statement;

namespace
{

// np.radians / math.radians: x x (pi / 180).
double Radians(double x)
{
  return x * (std::numbers::pi / 180.0);
}

// Python's max(x, y) of two floats.
double PyMax(double x, double y)
{
  return (y > x) ? y : x;
}

// A tail row's code by its name (P_DEFAULT['tail']'s keys).
TailCode CodeOfName(std::string_view name)
{
  return name == "V90x"   ? TailCode::kV90x
         : name == "V45x" ? TailCode::kV45x
         : name == "V90c" ? TailCode::kV90c
         : name == "F2"   ? TailCode::kF2
                          : TailCode::kUnmeasured;
}

// tail_class's fillet member [10ah:1133-1141]: its smallest radius L / |theta| (with A-2's
// ratio factor, PQ23) at least 2 R (10a:1017:20) and its whole turning at most 100 deg.
TailCode FilletTail(const Guard &guard, std::span<const SubCluster> keys)
{
  std::vector<double> neg(keys.size()), Fr(keys.size()), Fth(keys.size()), ath(keys.size());
  double r_min = 0.0;
  for (std::size_t i = 0; i < keys.size(); i++)
  {
    const SubCluster &k = keys[i];
    const double ang = PyMax(Radians(std::abs(k.theta)), 1e-300), r = k.L / ang;
    r_min = (i == 0 || r < r_min) ? r : r_min;
    neg[i] = -r;
    Fr[i] = r * (1.0 / PyMax(k.L * kRStatementUm, 1e-300) + k.F_theta.value_or(0.0) / ang);
    ath[i] = std::abs(k.theta);
    Fth[i] = k.F_theta.value_or(0.0);
  }
  // [10ah:1141; 10a_i:1293]: both sums by the one sum rule (sum19i)
  const double th_sum = Fsum(ath), F_sum = Fsum(Fth);
  const bool wide = guard.Cmp(k10a_1017_20, r_min, CmpOp::kGe, 2.0 - 1e-9, 2.0, -1e-9,
                              FAtMax(guard, GuardKind::kLR, neg, Fr));
  return (wide &&
          guard.Cmp(k10a_1017_41, th_sum, CmpOp::kLe, 100.0, std::nullopt, 0.0, F_sum))
             ? TailCode::kF2
             : TailCode::kUnmeasured;
}

}  // namespace

// tail_class [10ah:1119-1141]: a lone vertex within 5 deg of a measured angle and of its
// convexity; a fillet member of smallest radius >= 2 R turning <= 100 deg in all: F2.
TailCode TailClass(const Guard &guard, std::span<const SubCluster> keys, bool metal_left,
                   const StatementDefaults &p)
{
  const bool V =
      std::any_of(keys.begin(), keys.end(), [](const auto &k) { return k.kind == 'V'; });
  const bool F =
      std::any_of(keys.begin(), keys.end(), [](const auto &k) { return k.kind == 'F'; });
  if (!V && !F)
  {
    return TailCode::kNone;
  }
  if (keys.size() == 1 && keys[0].kind == 'V')
  {
    const double th = keys[0].theta;
    for (const TailRow &row : p.tail)
    {
      if (row.name.empty() || row.name[0] != 'V')
      {
        continue;
      }
      if (guard.Cmp(k10a_1010_15, std::abs(std::abs(th) - row.angle), CmpOp::kLe, 5.0,
                    std::nullopt, 0.0, keys[0].F_theta) &&
          ((guard.Cmp(k10a_1010_48, th, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                      keys[0].F_theta) == metal_left) == (row.convex == 1)))
      {
        return CodeOfName(row.name);
      }
    }
    return TailCode::kUnmeasured;
  }
  return V ? TailCode::kUnmeasured : FilletTail(guard, keys);
}

namespace
{

// mask |= np.where(hit, bit, 0).
void OrBits(std::vector<std::uint32_t> &mask, std::span<const std::uint8_t> hit,
            std::uint32_t bit)
{
  for (std::size_t i = 0; i < mask.size(); i++)
  {
    mask[i] |= hit[i] ? bit : 0u;
  }
}

// The points within reach of pts along the chain (site at its call string).
std::vector<std::uint8_t> NearPoints(const Guard &guard, SiteRef site,
                                     std::span<const double> q, std::span<const double> pts,
                                     double T, bool closed, double reach)
{
  return guard.Cmp(site, Operand(DistTo(q, pts, T, closed)), CmpOp::kLe, Operand(reach));
}

// S-CONC [10ah:1263-1265] (sites 10a:1139:15, 1139:44): the stations whose concentration
// lies within +-25 % of c_hi (F: F_C, PQ10); a chain-level part of Read (ReadBands).
std::vector<double> ConcStations(const Guard &guard, const ChainReading &res)
{
  const auto &at = res.atoms;
  const auto &p = res.p;
  const double m = p.band;
  CmpExtra f;
  f.F = Operand(at.F_C);
  const auto lo =
      guard.Cmp(k10a_1139_15, Operand(at.C), CmpOp::kGe, Operand(p.c_hi * (1 - m)), f);
  const auto hi =
      guard.Cmp(k10a_1139_44, Operand(at.C), CmpOp::kLe, Operand(p.c_hi * (1 + m)), f);
  std::vector<double> near;
  for (std::size_t i = 0; i < at.st.size(); i++)
  {
    if (lo[i] && hi[i])
    {
      near.push_back(at.st[i]);
    }
  }
  return near;
}

// The points within ell + edge of those stations (site 10a:1140:21).
void ConcBand(const Guard &guard, const ChainReading &res, std::span<const double> q,
              std::span<const double> near, std::vector<std::uint32_t> &mask)
{
  const auto &at = res.atoms;
  const double R = kRStatementUm;
  OrBits(mask,
         NearPoints(guard, k10a_1140_21, q, near, at.T, at.closed,
                    res.p.ell * R + kReadEdge * R),
         kSeamConc);
}

// One component's peak [10ah:1275-1276] (site 10a:1150:15, F = FAtMax over it): within
// phi_corner (1 + band), its grid points join the band.
void PeakInBand(const Guard &guard, const ReadingAtoms &at, std::span<const double> sP,
                std::span<const std::size_t> idx, double hi_t, std::vector<double> &cb)
{
  std::vector<double> v, Fv;
  for (const auto i : idx)
  {
    v.push_back(sP[i]);
    Fv.push_back(at.FPhiV[i]);
  }
  double mx = v.front();
  for (const double x : v)
  {
    mx = NumpyMaximum(mx, x);
  }
  if (guard.Cmp(k10a_1150_15, mx, CmpOp::kLe, hi_t, std::nullopt, 0.0,
                FAtMax(guard, GuardKind::kA, v, Fv)))
  {
    for (const auto i : idx)
    {
      cb.push_back(at.gV[i]);
    }
  }
}

// The S-VTX band's points [10ah:1271-1279] (sites 10a:1148:40, 1150:15; F: FPhiV, PQ6): the
// grid of every component of sign x Phi_V >= phi_corner (1 - band) whose peak stays within
// phi_corner (1 + band), then the sharp-node reading's band points.
std::vector<double> VertexBandPoints(const Guard &guard, const ChainReading &res)
{
  const auto &at = res.atoms;
  const double m = res.p.band;
  const double lo_t = Radians(res.p.phi_corner * (1 - m)),
               hi_t = Radians(res.p.phi_corner * (1 + m));
  std::vector<double> cb;
  for (const double sg : {1.0, -1.0})
  {
    std::vector<double> sP(at.PhiV.size());
    for (std::size_t i = 0; i < sP.size(); i++)
    {
      sP[i] = sg * at.PhiV[i];
    }
    CmpExtra f;
    f.F = Operand(at.FPhiV);
    const auto mk = guard.Cmp(k10a_1148_40, Operand(sP), CmpOp::kGe, Operand(lo_t), f);
    for (const auto &run : Components(mk, at.closed))
    {
      std::vector<std::size_t> idx;
      for (std::size_t i = run.i0; run.i0 <= run.i1 ? i <= run.i1 : i < sP.size(); i++)
      {
        idx.push_back(i);
      }
      for (std::size_t i = 0; run.i0 > run.i1 && i <= run.i1; i++)
      {
        idx.push_back(i);
      }
      PeakInBand(guard, at, sP, idx, hi_t, cb);
    }
  }
  cb.insert(cb.end(), at.vband_pts.begin(), at.vband_pts.end());
  return cb;
}

// S-VTX on a member [10ah:1168-1175] (sites 10a:1170:17, 1171:23, 1171:40, 1172:24,
// 1172:49, 1174:29): a member holding a band point is banded over its extent + ell + edge.
void VertexOnMember(const Guard &guard, const ChainReading &res, const Member &cl,
                    std::span<const double> rel, std::span<const double> cb,
                    std::vector<std::uint32_t> &mask)
{
  const auto &at = res.atoms;
  const double ell = res.p.ell * kRStatementUm, edge = kReadEdge * kRStatementUm;
  const double span = cl.b - cl.a, ee = ell + edge;
  std::vector<double> rc(cb.size());
  for (std::size_t i = 0; i < cb.size(); i++)
  {
    rc[i] = cb[i] - cl.a;
  }
  rc = at.closed ? guard.Mod(k10a_1170_17, Operand(rc), at.T) : rc;
  CmpExtra a, b;
  a.t = 0.0;
  a.eps = -1e-12;
  b.t = span;
  b.eps = 1e-12;
  const auto r0 = guard.Cmp(k10a_1171_23, Operand(rc), CmpOp::kGe, Operand(-1e-12), a);
  const auto r1 =
      guard.Cmp(k10a_1171_40, Operand(rc), CmpOp::kLe, Operand(span + 1e-12), b);
  bool any = false;
  for (std::size_t i = 0; i < rc.size(); i++)
  {
    any = any || (r0[i] && r1[i]);
  }
  if (!any)
  {
    return;
  }
  auto wide = guard.Cmp(k10a_1172_24, Operand(rel), CmpOp::kGe, Operand(-ee));
  const auto w1 =
      guard.Cmp(k10a_1172_49, Operand(rel), CmpOp::kLe, Operand(span + ell + edge));
  std::vector<double> relT(rel.begin(), rel.end());
  for (auto &x : relT)
  {
    x = x - at.T;
  }
  const auto w2 = at.closed
                      ? guard.Cmp(k10a_1174_29, Operand(relT), CmpOp::kGe, Operand(-ee))
                      : std::vector<std::uint8_t>(rel.size(), 0);
  for (std::size_t i = 0; i < rel.size(); i++)
  {
    wide[i] = (wide[i] && w1[i]) || w2[i];
  }
  OrBits(mask, wide, kSeamVtx);
}

// The sub-cluster that gives an in-member point its theta and L [10ah:1177-1182] (site
// 10a:1179:13): the nearest hull, a tie by the larger |theta| (its factor F_theta, PQ18),
// the larger L, a vertex first; on the ring (W, 10a_i:1459-1461) every distance the shorter
// way round the loop of length T.
void MemberKeysAt(const Guard &guard, const Member &cl, std::span<const double> rel,
                  std::span<const std::uint8_t> ins, double T, PointReading &out)
{
  const std::size_t n = rel.size(), nk = cl.subs.size();
  std::vector<double> dd(nk * n), ath(nk), Ls(nk), isv(nk), Fth(nk);
  for (std::size_t k = 0; k < nk; k++)
  {
    const auto &sb = cl.subs[k];
    for (std::size_t i = 0; i < n; i++)
    {
      const double r = cl.a + rel[i];
      dd[k * n + i] = NumpyMaximum(NumpyMaximum(sb.a - r, r - sb.b), 0.0);
      for (int j = -1; cl.ring && j <= 1; j++)
      {
        const double rj = r + j * T;
        const double dj = NumpyMaximum(NumpyMaximum(sb.a - rj, rj - sb.b), 0.0);
        dd[k * n + i] = (j == -1) ? dj : NumpyMinimum(dd[k * n + i], dj);
      }
    }
    ath[k] = std::abs(sb.theta);
    Ls[k] = sb.L;
    isv[k] = (sb.kind == 'V') ? 1.0 : 0.0;
    Fth[k] = sb.F_theta.value_or(0.0);
  }
  const std::array<ArgMinKey, 3> keys{ArgMinKey{ath, GuardKind::kD, 1, Fth},
                                      ArgMinKey{Ls, GuardKind::kLR, 1, {}},
                                      ArgMinKey{isv, std::nullopt, 1, {}}};
  const auto kk = guard.ArgMin0(k10a_1179_13, dd, nk, keys);
  for (std::size_t i = 0; i < n; i++)
  {
    if (ins[i])
    {
      out.theta[i] = cl.subs[kk[i]].theta;
      out.L[i] = cl.subs[kk[i]].L;
      out.nsub[i] = static_cast<int>(nk);
    }
  }
}

// SEAM_BITS[name] (kSeamBits).
std::uint32_t SeamBitOf(std::string_view name)
{
  for (const auto &sb : kSeamBits)
  {
    if (sb.name == name)
    {
      return sb.bit;
    }
  }
  return 0;
}

// S-EDGE within edge of a member's ends and its own bits on its points [10ah:1183-1191]
// (sites 10a:1183:14, 1183:38, 1185:18).
void MemberEdgeAndBits(const Guard &guard, const Member &cl, std::span<const double> rel,
                       std::span<const std::uint8_t> ins, double T, bool closed,
                       double edge, std::vector<std::uint32_t> &mask)
{
  const std::size_t n = rel.size();
  const double span = cl.b - cl.a;
  std::vector<double> r0(n), r1(n), r2(n);
  for (std::size_t i = 0; i < n; i++)
  {
    r0[i] = std::abs(rel[i]);
    r1[i] = std::abs(rel[i] - span);
    r2[i] = std::abs(rel[i] - T);
  }
  auto ne = guard.Cmp(k10a_1183_14, Operand(r0), CmpOp::kLe, Operand(edge));
  const auto n1 = guard.Cmp(k10a_1183_38, Operand(r1), CmpOp::kLe, Operand(edge));
  const auto n2 = closed ? guard.Cmp(k10a_1185_18, Operand(r2), CmpOp::kLe, Operand(edge))
                         : std::vector<std::uint8_t>(n, 0);
  std::uint32_t bits = cl.mnear ? kSeamMerge : 0u;
  for (const auto &nm : std::set<std::string>(cl.near.begin(), cl.near.end()))
  {
    bits += SeamBitOf(nm);
  }
  const bool banded = std::find(cl.near.begin(), cl.near.end(), cl.why) != cl.near.end();
  bits |= (!cl.why.empty() && (banded || cl.mnear)) ? SeamBitOf(cl.why) : 0u;
  for (std::size_t i = 0; i < n; i++)
  {
    // W [10a_i:1470-1471]: the ring has no end
    mask[i] |= (!cl.ring && (ne[i] || n1[i] || n2[i])) ? kSeamEdge : 0u;
    mask[i] |= ins[i] ? bits : 0u;
  }
}

// One member at the points [10ah:1162-1191] (sites 10a:1163:14, 1165:15, 1165:39, 1183:14,
// 1183:38, 1185:18): its class on its owned extent, S-VTX, its keys, S-EDGE within edge of
// its ends, and its seam bits (its near names, S-MERGE, and its reason where banded).
void MemberAt(const Guard &guard, const ChainReading &res, const Member &cl,
              std::span<const double> q, std::span<const double> cb, PointReading &out)
{
  const auto &at = res.atoms;
  const std::size_t n = q.size();
  const double span = cl.b - cl.a, edge = kReadEdge * kRStatementUm;
  std::vector<double> rel(n);
  for (std::size_t i = 0; i < n; i++)
  {
    rel[i] = q[i] - cl.a;
  }
  rel = at.closed ? guard.Mod(k10a_1163_14, Operand(rel), at.T) : rel;
  CmpExtra a, b;
  a.t = span;
  a.eps = 1e-12;
  b.t = 0.0;
  b.eps = -1e-12;
  auto ins = guard.Cmp(k10a_1165_15, Operand(rel), CmpOp::kLe, Operand(span + 1e-12), a);
  const auto i1 = guard.Cmp(k10a_1165_39, Operand(rel), CmpOp::kGe, Operand(-1e-12), b);
  for (std::size_t i = 0; i < n; i++)
  {
    ins[i] = ins[i] && i1[i];
  }
  if (!cb.empty())
  {
    VertexOnMember(guard, res, cl, rel, cb, out.mask);
  }
  for (std::size_t i = 0; i < n; i++)
  {
    out.code[i] = ins[i] ? (cl.cls == MemberClass::kTurn ? 1 : 2) : out.code[i];
  }
  MemberKeysAt(guard, cl, rel, ins, at.T, out);
  MemberEdgeAndBits(guard, cl, rel, ins, at.T, at.closed, edge, out.mask);
}

// A member's keys are finite (its sub-clusters' ends, theta, L, F_theta): MemberKeysAt's
// tie-break meets no NaN, so it cannot throw at a point that a window leaves out.
bool FiniteKeys(const Member &cl)
{
  return std::all_of(cl.subs.begin(), cl.subs.end(),
                     [](const SubCluster &sb)
                     {
                       return std::isfinite(sb.a) && std::isfinite(sb.b) &&
                              std::isfinite(sb.theta) && std::isfinite(sb.L) &&
                              std::isfinite(sb.F_theta.value_or(0.0));
                     });
}

// MemberAt at the points pos of q only: their q and the five fields MemberAt writes (code,
// theta, L, nsub, mask) gathered into sub, read, and written back.
void MemberAtPoints(const Guard &guard, const ChainReading &res, const Member &cl,
                    std::span<const double> q, std::span<const double> cb,
                    std::span<const std::size_t> pos, std::vector<double> &qs,
                    PointReading &sub, PointReading &out)
{
  const std::size_t k = pos.size();
  qs.resize(k), sub.code.resize(k), sub.theta.resize(k), sub.L.resize(k);
  sub.nsub.resize(k), sub.mask.resize(k);
  for (std::size_t j = 0; j < k; j++)
  {
    const std::size_t i = pos[j];
    qs[j] = q[i], sub.code[j] = out.code[i], sub.theta[j] = out.theta[i];
    sub.L[j] = out.L[i], sub.nsub[j] = out.nsub[i], sub.mask[j] = out.mask[i];
  }
  MemberAt(guard, res, cl, qs, cb, sub);
  for (std::size_t j = 0; j < k; j++)
  {
    const std::size_t i = pos[j];
    out.code[i] = sub.code[j], out.theta[i] = sub.theta[j], out.L[i] = sub.L[j];
    out.nsub[i] = sub.nsub[j], out.mask[i] = sub.mask[j];
  }
}

// The members at the points [10ah:1162-1191] by the point windows (speed-up S-C, plan step
// 4; the margin's note INDEX-MARGIN): a member writes no point farther than D from [a, b]
// (on the loop), so MemberAt reads the points of its window [a - m, b + m] only, members in
// the file's order; each point's arithmetic is its own, so every answer is the full loop's.
// Every point with a guard sink (its record holds every value of a call), and for a member
// whose margin or keys are not finite or whose b < a.
void MembersAt(const Guard &guard, const ChainReading &res, std::span<const double> q,
               std::span<const double> cb, PointReading &out)
{
  const double ee = res.p.ell * kRStatementUm + kReadEdge * kRStatementUm;
  std::optional<PointWindows> pw;
  if (!guard.Sink() && q.size() > 1)
  {
    pw.emplace(q);
  }
  std::vector<double> qs;
  PointReading sub;
  for (const auto &cl : res.clusters)
  {
    const double m = WindowMargin(ee, guard.gL(), res.atoms.T, cl.a, cl.b);
    const bool windowed = pw && std::isfinite(m) && cl.a <= cl.b && FiniteKeys(cl);
    const auto pos = windowed ? pw->Of(cl.a - m, cl.b + m, res.atoms.T, res.atoms.closed)
                              : std::span<const std::size_t>{};
    if (!windowed || pos.size() == q.size())
    {
      MemberAt(guard, res, cl, q, cb, out);
    }
    else if (!pos.empty())
    {
      MemberAtPoints(guard, res, cl, q, cb, pos, qs, sub, out);
    }
  }
}

// COARSE-CURVE [10ah:1195-1199] (sites 10a:1196:19, 1199:13): the points within
// coarse_reach ell + edge of the ends of a recorded chord whose sagitta exceeds rec_lo
// sigma_stable R.
std::vector<std::uint8_t> CoarseAt(const Guard &guard, const ChainReading &res,
                                   std::span<const double> q)
{
  const auto &at = res.atoms;
  const auto &p = res.p;
  const double R = kRStatementUm;
  std::vector<double> sag(at.record_c.sag);
  for (auto &x : sag)
  {
    x = std::isnan(x) ? 0.0
                      : std::clamp(x, -std::numeric_limits<double>::max(),
                                   std::numeric_limits<double>::max());
  }
  const auto bad = guard.Cmp(k10a_1196_19, Operand(sag), CmpOp::kGt,
                             Operand(p.rec_lo * p.sigma_stable * R));
  const std::size_t n = at.s.size();
  std::vector<double> ends, after;
  for (std::size_t k = 0; k < bad.size(); k++)
  {
    if (bad[k])
    {
      ends.push_back(at.s[k]);
      after.push_back(at.s[at.closed ? (k + 1) % n : std::min(k + 1, n - 1)]);
    }
  }
  ends.insert(ends.end(), after.begin(), after.end());
  return NearPoints(guard, k10a_1199_13, q, ends, at.T, at.closed,
                    p.coarse_reach * (p.ell * R) + kReadEdge * R);
}

// One owned end's tail [10ah:1217-1220] (sites 10a:1217:33, 1217:49).
void TailHits(const Guard &guard, std::span<const double> d, double Lt, TailCode tc,
              PointReading &out)
{
  CmpExtra a, b;
  a.t = 0.0;
  a.eps = -1e-12;
  b.t = Lt;
  b.eps = 1e-12;
  const auto h0 = guard.Cmp(k10a_1217_33, Operand(d), CmpOp::kGe, Operand(-1e-12), a);
  const auto h1 = guard.Cmp(k10a_1217_49, Operand(d), CmpOp::kLe, Operand(Lt + 1e-12), b);
  for (std::size_t i = 0; i < d.size(); i++)
  {
    const bool hit = out.code[i] == 0 && h0[i] && h1[i], tail = out.tail[i];
    const bool fresh = hit && (!tail || out.tail_cls[i] != TailCode::kUnmeasured);
    if (fresh && tail && out.tail_cls[i] != tc)
    {
      out.tail_cls[i] = TailCode::kUnmeasured;
    }
    else if (fresh && !tail)
    {
      out.tail_cls[i] = tc;
    }
    out.tail[i] = tail || hit;
  }
}

// S-VTX-TAIL [10ah:1205-1220] (sites 10a:1216:17, 1217:33, 1217:49): the SECTION points
// from a member's owned ends out to its class's tail length (UNMEASURED: the longest); a
// point that two classes reach reads UNMEASURED.
void TailAt(const Guard &guard, const ChainReading &res, std::span<const double> q,
            PointReading &out)
{
  const auto &at = res.atoms;
  const auto &rows = res.p.tail;
  double longest = rows[0].length;
  for (const auto &r : rows)
  {
    longest = std::max(longest, r.length);
  }
  for (const auto &cl : res.clusters)
  {
    const auto tc = cl.tail;
    if (tc == TailCode::kNone)
    {
      continue;
    }
    const int row = static_cast<int>(tc) - 1;
    const double Lt =
        ((tc == TailCode::kUnmeasured) ? longest : rows[row].length) * kRStatementUm;
    for (const auto &[end, sg] : {std::pair{cl.b, 1.0}, std::pair{cl.a, -1.0}})
    {
      std::vector<double> d(q.size());
      for (std::size_t i = 0; i < q.size(); i++)
      {
        d[i] = sg * (q[i] - end);
      }
      d = at.closed ? guard.Mod(k10a_1216_17, Operand(d), at.T) : d;
      TailHits(guard, d, Lt, tc, out);
    }
  }
}

// read()'s end [10ah:1192-1222]: the loop window and band, COARSE-CURVE, kR on SECTION and
// theta, L on TURN points only (NaN elsewhere), S-POLY (site 10a:1204:26), S-VTX-TAIL,
// band.
void ReadTail(const Guard &guard, const ChainReading &res, std::span<const double> q,
              std::span<const double> ks, PointReading &out)
{
  const auto &at = res.atoms;
  const auto &p = res.p;
  const double R = kRStatementUm, nan = std::numeric_limits<double>::quiet_NaN();
  const std::size_t n = q.size();
  std::uint32_t loop_bits = 0;
  if (res.loop_band)
  {
    loop_bits =
        guard.Cmp(k10a_1194_39, std::abs(at.T - p.P_c * R), CmpOp::kLe, 0.1 * p.P_c * R)
            ? kSeamLoop
            : kSeamAll;
  }
  out.coarse = CoarseAt(guard, res, q);
  for (std::size_t i = 0; i < n; i++)
  {
    out.code[i] = res.loop_window.empty() ? out.code[i] : 2;
    out.mask[i] |= loop_bits;
    out.kR[i] = (out.code[i] == 0) ? ks[i] * R : nan;
    out.theta[i] = (out.code[i] == 1) ? out.theta[i] : nan;
    out.L[i] = (out.code[i] == 1) ? out.L[i] : nan;
  }
  const auto pp = NearPoints(guard, k10a_1204_26, q, at.chain_pts, at.T, at.closed,
                             p.ell * R + kReadEdge * R);
  for (std::size_t i = 0; i < n; i++)
  {
    out.poly[i] = (out.code[i] == 0) && pp[i];
  }
  TailAt(guard, res, q, out);
  for (std::size_t i = 0; i < n; i++)
  {
    out.band[i] = out.mask[i] > 0;
  }
}

}  // namespace

// read(res, q) [10ah:1247-1350] (its S-VTX band reach site 10a:1158:21, S-FOLD's 1161:21,
// the loop band's 1194:39, S-POLY's 1204:26). Python's read() first rebinds the guard to
// the classification's (_G.use(res)): a guard of another domain is refused here.
namespace
{

// read(res, q) with its chain-level parts given (bands) or made here in the file's order.
PointReading ReadWith(const Guard &guard, const ChainReading &res, const ReadBands *bands,
                      std::span<const double> q_in)
{
  if (guard.X() != res.guard_X)
  {
    throw std::invalid_argument("Read: the guard's domain X is not the classification's");
  }
  const auto &at = res.atoms;
  const auto &p = res.p;
  const std::size_t n = q_in.size();
  const double R = kRStatementUm, ell = p.ell * R, edge = kReadEdge * R;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  PointReading out{std::vector<std::int8_t>(n, 0),
                   std::vector<double>(n, nan),
                   std::vector<double>(n, nan),
                   std::vector<int>(n, 0),
                   std::vector<double>(n, nan),
                   std::vector<std::uint8_t>(n, 0),
                   std::vector<std::uint32_t>(n, 0),
                   std::vector<std::uint8_t>(n, 0),
                   std::vector<std::uint8_t>(n, 0),
                   std::vector<std::uint8_t>(n, 0),
                   std::vector<TailCode>(n, TailCode::kNone)};
  if (at.null || n == 0)
  {
    return out;  // no length, or no point to read
  }
  std::vector<double> q(n);
  for (std::size_t i = 0; i < n; i++)
  {
    q[i] = at.closed ? NumpyMod(q_in[i], at.T) : stageb::NumpyClip(q_in[i], 0.0, at.T);
  }
  const auto ks =
      stageb::SectionDensityAt(guard, res.ks, at.s, p.ell_S * R, at.closed, at.T, q);
  std::vector<double> own_conc, own_vtx;  // made here, in the file's order, when not given
  if (!bands)
  {
    own_conc = ConcStations(guard, res);
  }
  ConcBand(guard, res, q, bands ? bands->conc : own_conc, out.mask);
  if (!bands)
  {
    own_vtx = VertexBandPoints(guard, res);
  }
  const std::vector<double> &cb = bands ? bands->vtx : own_vtx;
  OrBits(out.mask,
         NearPoints(guard, k10a_1158_21, q, cb, at.T, at.closed, p.vtx_reach * ell + edge),
         kSeamVtx);
  OrBits(out.mask,
         NearPoints(guard, k10a_1161_21, q, at.folds, at.T, at.closed, ell + edge),
         kSeamFold);
  MembersAt(guard, res, q, cb, out);
  ReadTail(guard, res, q, ks, out);
  return out;
}

}  // namespace

PointReading Read(const Guard &guard, const ChainReading &res, std::span<const double> q)
{
  return ReadWith(guard, res, nullptr, q);
}

ReadBands ReadBandsOf(const Guard &guard, const ChainReading &res)
{
  if (guard.X() != res.guard_X)
  {
    throw std::invalid_argument("Read: the guard's domain X is not the classification's");
  }
  return res.atoms.null ? ReadBands{}
                        : ReadBands{ConcStations(guard, res), VertexBandPoints(guard, res)};
}

PointReading ReadWithBands(const Guard &guard, const ChainReading &res,
                           const ReadBands &bands, std::span<const double> q)
{
  return ReadWith(guard, res, &bands, q);
}

// classify(chains) [10ah:1352-1363]: the guard set once (begin(): the stated domain X, else
// the largest absolute coordinate of every chain), then per chain StageA and StageB with
// its context nodes and metal_left; StageB keeps the guard's X (res['guard_X']).
std::vector<ChainReading> Classify(const StatementInput &input, GuardSink *sink,
                                   const RootSpread *spread)
{
  double X = input.X;
  for (std::size_t k = 0; !(input.X > 0.0) && k < input.chains.size(); k++)
  {
    for (const double v : input.chains[k].P)
    {
      X = std::max(X, std::abs(v));
    }
  }
  std::vector<ChainReading> out;
  out.reserve(input.chains.size());
  const auto others_of = [&input](std::size_t k)
  {
    return (k < input.others.size()) ? std::span<const double>(input.others[k])
                                     : std::span<const double>();
  };
  if (spread && !sink)
  {
    // A chain's reading is a function of X, the chain and its context nodes alone: the
    // chains go over the ranks in calls of at most kSpreadCallBytes, each with its own
    // numbers, and come back in their order. Where a call did not complete, every chain is
    // read again below, one by one, so that a stop is raised where the loop raises it.
    try
    {
      std::vector<std::string> items;
      std::size_t bytes = 0;
      for (std::size_t k = 0; k < input.chains.size(); k++)
      {
        items.push_back(PackChainReadingItem(X, input.chains[k], others_of(k)));
        bytes += items.back().size();
        if (bytes >= kSpreadCallBytes || k + 1 == input.chains.size())
        {
          for (const std::string &packed : spread->Run(SpreadKind::kChainReading, items))
          {
            SpreadReader in{packed};
            out.push_back(UnpackChainReading(in));
          }
          items.clear(), bytes = 0;
        }
      }
      return out;
    }
    catch (const std::exception &)
    {
      out.clear();
    }
  }
  const Guard guard(X, sink);
  for (std::size_t k = 0; k < input.chains.size(); k++)
  {
    const StatementChain &chain = input.chains[k];
    out.push_back(StageB(guard, StageA(guard, chain), others_of(k), chain.metal_left));
  }
  return out;
}

}  // namespace palace::identv2
