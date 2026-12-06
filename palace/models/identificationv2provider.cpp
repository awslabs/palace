// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2provider.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iterator>
#include <limits>
#include <numeric>
#include <tuple>
#include "models/identificationv2firstorder.hpp"
#include "models/identificationv2kernels.hpp"
#include "models/identificationv2sitesprovider.hpp"

namespace palace::identv2
{

namespace
{

namespace S = sites_provider;
constexpr double kR = kRStatementUm;

// np.clip(x, lo, hi): lo below lo, hi above hi, else x itself (a -0.0 and a NaN kept).
double Clip(double x, double lo, double hi)
{
  return x < lo ? lo : (x > hi ? hi : x);
}

}  // namespace

PositionTangent PosTan(const Guard &guard, const ChainReading &reading,
                       std::span<const double> q)
{
  const auto &at = reading.atoms;
  const double T = at.T;
  std::vector<double> Pe = at.P, se = at.s, qq(q.begin(), q.end());
  if (at.closed)
  {
    Pe.insert(Pe.end(), at.P.begin(), at.P.begin() + 2), se.push_back(T);
    std::transform(qq.begin(), qq.end(), qq.begin(),
                   [T](double x) { return NumpyMod(x, T); });
  }
  else
  {
    std::transform(qq.begin(), qq.end(), qq.begin(),
                   [T](double x) { return Clip(x, 0.0, T); });
  }
  const auto idx = guard.SearchSorted(S::kprov_117_16, se, qq, SearchSide::kRight);
  PositionTangent out{std::vector<double>(2 * qq.size()),
                      std::vector<double>(2 * qq.size())};
  const auto top = static_cast<std::ptrdiff_t>(se.size()) - 2;
  for (std::size_t i = 0; i < qq.size(); i++)
  {
    // np.clip(k, 0, len(se) - 2) = minimum(maximum(k, 0), len(se) - 2)
    const auto k =
        std::min(std::max(static_cast<std::ptrdiff_t>(idx[i]) - 1, std::ptrdiff_t(0)), top);
    const double ex = Pe[2 * k + 2] - Pe[2 * k], ey = Pe[2 * k + 3] - Pe[2 * k + 1];
    const double nrm = NumpyMaximum(ChordNorm(ex, ey), 1e-300);
    out.t[2 * i] = ex / nrm, out.t[2 * i + 1] = ey / nrm;
    out.X[2 * i] = Pe[2 * k] + out.t[2 * i] * (qq[i] - se[k]);
    out.X[2 * i + 1] = Pe[2 * k + 1] + out.t[2 * i + 1] * (qq[i] - se[k]);
  }
  return out;
}

std::vector<std::uint8_t> Inside(const Guard &guard, std::span<const double> q, double a,
                                 double b, double T, bool closed, bool last)
{
  std::vector<double> r(q.begin(), q.end());
  if (closed)
  {
    // half-open [a, b) with ONE tolerance at both ends: a point on a boundary (to rounding)
    // is in exactly one piece; a point a rounding below a reads r < 0, not a period away
    std::transform(r.begin(), r.end(), r.begin(),
                   [a, T](double x) { return NumpyMod(x - a, T); });
    const auto wrap = guard.Cmp(S::kprov_747_21, r, CmpOp::kGt, T - 1e-6, Tied(T, -1e-6));
    for (std::size_t i = 0; i < r.size(); i++)
    {
      r[i] = wrap[i] ? r[i] - T : r[i];
    }
    if (!guard.Cmp(S::kprov_748_56, b - a, CmpOp::kLt, T - 1e-12, T, -1e-12))
    {
      return std::vector<std::uint8_t>(q.size(), 1);
    }
    auto m = guard.Cmp(S::kprov_748_17, r, CmpOp::kGe, -1e-9, Tied(0.0, -1e-9));
    const auto m2 =
        guard.Cmp(S::kprov_748_32, r, CmpOp::kLt, (b - a) - 1e-9, Tied(b - a, -1e-9));
    for (std::size_t i = 0; i < m.size(); i++)
    {
      m[i] = m[i] & m2[i];
    }
    return m;
  }
  auto m = guard.Cmp(S::kprov_749_12, q, CmpOp::kGe, a - 1e-12, Tied(a, -1e-12));
  const auto m2 = guard.Cmp(S::kprov_749_32, q, CmpOp::kLt, b - 1e-12, Tied(b, -1e-12));
  const auto m3 = guard.Cmp(S::kprov_749_58, q, CmpOp::kLe, b + 1e-12, Tied(b, 1e-12));
  for (std::size_t i = 0; i < m.size(); i++)
  {
    m[i] = m[i] & (m2[i] | (last & m3[i]));
  }
  return m;
}

std::vector<std::uint8_t> InsideOf(const Guard &guard, PointWindows &pw,
                                   std::span<const double> q, double a, double b, double T,
                                   bool closed, bool last)
{
  const double m = WindowMargin(0.0, guard.gL(), T, a, b);
  const auto pos = (!guard.Sink() && std::isfinite(m) && a <= b)
                       ? pw.Of(a - m, b + m, T, closed)
                       : std::span<const std::size_t>{};
  if (pos.size() == q.size() || guard.Sink() || !std::isfinite(m) || !(a <= b))
  {
    return Inside(guard, q, a, b, T, closed, last);
  }
  std::vector<std::uint8_t> out(q.size(), 0);
  if (pos.empty())
  {
    return out;
  }
  std::vector<double> qs(pos.size());
  for (std::size_t j = 0; j < pos.size(); j++)
  {
    qs[j] = q[pos[j]];
  }
  const auto in = Inside(guard, qs, a, b, T, closed, last);
  for (std::size_t j = 0; j < pos.size(); j++)
  {
    out[pos[j]] = in[j];
  }
  return out;
}

namespace
{

// The stretch's neighbours [PRh:679-680]: the first member (in the map's order) whose end
// (a member's b at lo, its a at hi) lies within 1e-9 um of x (a loop: modulo T).
std::optional<std::size_t> Neighbour(const Guard &guard, const ChainReading &reading,
                                     const std::vector<Member> &mem, double x, bool end)
{
  const double T = reading.atoms.T;
  for (std::size_t k = 0; k < mem.size(); k++)
  {
    const auto &cl = mem[k];
    const double y = end ? cl.b : cl.a;
    const bool near =
        reading.atoms.closed
            ? guard.Cmp(S::kprov_677_24, std::abs(NumpyMod(y - x + T / 2, T) - T / 2),
                        CmpOp::kLe, 1e-9, 0.0, 1e-9)
            : guard.Cmp(S::kprov_677_82, std::abs(y - x), CmpOp::kLe, 1e-9, 0.0, 1e-9);
    if (near)
    {
      return k;
    }
  }
  return std::nullopt;
}

}  // namespace

namespace
{

// provider_map's stretches [PRh:708-760]: per section stretch the split, the loop model,
// the pieces, the provider edges, the unmeasured arms, the tails and the bands (a merge
// pair's stretch, the appear bands, the variant bands from vb, the members' variants).
void MapStretches(const Guard &guard, const ChainReading &reading, const ArmTable &table,
                  const StatementCalls &calls, const std::vector<ArmVariants> &vb,
                  ProviderMap &pm);

// sorted(set(a) | set(b)) of two lists of floats.
std::vector<double> SortedUnion(std::vector<double> a, const std::vector<double> &b)
{
  a.insert(a.end(), b.begin(), b.end());
  std::sort(a.begin(), a.end());
  a.erase(std::unique(a.begin(), a.end()), a.end());
  return a;
}

// A merge pair's union [PRh:680-681]: member_arms over both members' sub-clusters (the
// second's shifted by sh) from the first's hull start to the second's hull end.
ArmRecord UnionArms(const Guard &guard, const ChainReading &reading, const ArmTable &table,
                    const StatementCalls &calls, const ProviderMap &pm, std::size_t k,
                    std::size_t k2, double sh)
{
  std::vector<ArmSub> gr;
  for (const auto &sb : pm.unrolled[k].subs)
  {
    gr.push_back(ArmSubOf(sb));
  }
  for (const auto &sb : pm.unrolled[k2].subs)
  {
    gr.push_back(ArmSubOf(sb));
    gr.back().a = sb.a + sh, gr.back().b = sb.b + sh;
  }
  return MemberArms(guard, gr, reading.metal_left, reading.p.ell * kR, pm.arms[k].ga,
                    pm.arms[k2].gb + sh, table, calls);
}

// R12.A-6 'merge' [PRh:672-683] (site prov:544:15 by MergeGap): two neighbours (k, k + 1; a
// loop closes) near g_strong may be one member in another mesh: the union's outer arms are
// variants of their outer ends. Returns which members are in such a pair (nb_near).
std::vector<std::uint8_t> MergePairs(const Guard &guard, const ChainReading &reading,
                                     const ArmTable &table, const StatementCalls &calls,
                                     const ProviderMap &pm, std::vector<ArmVariants> &var)
{
  const std::size_t n = pm.members.size();
  const bool closed = reading.atoms.closed;
  std::vector<std::uint8_t> nb_near(n, 0);
  for (std::size_t k = 0; n > 1 && k < n - (closed ? 0 : 1); k++)
  {
    const std::size_t k2 = (k + 1) % n;
    const double sh = closed && k2 <= k ? reading.atoms.T : 0.0;
    if (!(pm.risks[k].count("merge") || pm.risks[k2].count("merge")) ||
        !MergeGap(guard, pm.arms[k2].ga + sh - pm.arms[k].gb, reading.p))
    {
      continue;
    }
    nb_near[k] = nb_near[k2] = 1;
    const auto mg = UnionArms(guard, reading, table, calls, pm, k, k2, sh);
    var[k].L = SortedUnion(var[k].L, {mg.mL});
    var[k2].R = SortedUnion(var[k2].R, {mg.mR});
  }
  return nb_near;
}

// provider_map's risks and variants [PRh:669-689]: per member its risks, then its variant
// arms (a member at no risk but 'merge': its own arms); the merge pairs; a member whose
// S-MERGE nearness is inside it (in no pair) takes the 'decomp' variants and risk too.
std::vector<ArmVariants> RisksAndVariants(const Guard &guard, const ChainReading &reading,
                                          const ArmTable &table,
                                          const StatementCalls &calls, ProviderMap &pm)
{
  // Every member reads the chain (MemberRisks): its chain-level bands made once (speed-up
  // S-C), a read of this reading by this guard with them, any other through calls.read;
  // a guard with a sink (the records) reads as before.
  StatementCalls once = calls;
  std::optional<ReadBands> bands;
  if (calls.read_bands && calls.read_with_bands && guard.Sink() == nullptr)
  {
    bands = calls.read_bands(guard, reading);
    once.read = [&](const Guard &g, const ChainReading &r, std::span<const double> q)
    {
      return (&g == &guard && &r == &reading) ? calls.read_with_bands(g, r, *bands, q)
                                              : calls.read(g, r, q);
    };
  }
  for (const Member &cl : pm.unrolled)
  {
    pm.risks.push_back(MemberRisks(guard, reading, cl, table, once));
  }
  std::vector<ArmVariants> var;
  for (std::size_t k = 0; k < pm.members.size(); k++)
  {
    const auto &rk = pm.risks[k];
    const bool other = rk.size() > rk.count("merge");  // rk - {'merge'}
    var.push_back(other
                      ? MemberArmVariants(guard, pm.unrolled[k], reading, table, calls, rk)
                      : ArmVariants{pm.arms[k], {pm.arms[k].mL}, {pm.arms[k].mR}});
  }
  const auto nb_near = MergePairs(guard, reading, table, calls, pm, var);
  for (std::size_t k = 0; k < pm.members.size(); k++)
  {
    if (pm.risks[k].count("merge") && !nb_near[k])
    {
      const auto v =
          MemberArmVariants(guard, pm.unrolled[k], reading, table, calls, {"decomp"});
      var[k].L = SortedUnion(var[k].L, v.L), var[k].R = SortedUnion(var[k].R, v.R);
      pm.risks[k].insert("decomp");
    }
  }
  return var;
}

// THE ENVELOPE (R15.C-5b, 'keep') [PRh:694-703]: a member at a 'decomp' / 'vjoin' / 'merge'
// risk is provided by the longest of its variant arms at each end; its bands stay the
// variants' (vb = var).
void Envelope(const std::vector<ArmVariants> &var, ProviderMap &pm)
{
  for (std::size_t k = 0; kRulesEnvelope && k < pm.members.size(); k++)
  {
    const auto &rk = pm.risks[k];
    if (rk.count("decomp") || rk.count("vjoin") || rk.count("merge"))
    {
      const auto last = [](const std::vector<double> &v)
      { return std::accumulate(v.begin(), v.end(), v.front(), PyMax); };  // max(v)
      pm.arms[k].mL = last(var[k].L), pm.arms[k].mR = last(var[k].R);
      pm.arms[k].envelope = true;
    }
  }
}

}  // namespace

bool MergeGap(const Guard &guard, double g, const StatementDefaults &p)
{
  for (double x : {p.g_strong, p.g_merge})
  {
    if (guard.Cmp(S::kprov_544_15, std::abs(g - x * kR), CmpOp::kLe, p.band * x * kR))
    {
      return true;  // any(): the first True ends it
    }
  }
  return false;
}

namespace
{

// One node group of _free_sources [PRh:593-595] (site prov:563:15): a source when its
// signed Phi_V peaks (np.max) within hi_t; the factor at the maximum (_f_at_max, R19H.A-2).
void GroupSource(const Guard &guard, const ReadingAtoms &at, const std::vector<double> &sph,
                 const std::vector<std::size_t> &idx, double hi_t, std::vector<double> &cb)
{
  std::vector<double> v, F;
  for (auto i : idx)
  {
    v.push_back(sph[i]);
    F.insert(F.end(), at.FPhiV.empty() ? 0 : 1, at.FPhiV.empty() ? 0.0 : at.FPhiV[i]);
  }
  double vmax = v.front();
  for (double x : v)
  {
    vmax = NumpyMaximum(vmax, x);
  }
  const auto Fm = at.FPhiV.empty()
                      ? std::nullopt
                      : std::optional<double>(FAtMax(guard, GuardKind::kA, v, F));
  if (guard.Cmp(S::kprov_563_15, vmax, CmpOp::kLe, hi_t, std::nullopt, 0.0, Fm))
  {
    for (auto i : idx)
    {
      cb.push_back(at.gV[i]);
    }
  }
}

// _free_sources' vertex sources [PRh:589-595] (sites prov:561:44, 563:15): per sign the
// node groups whose signed Phi_V reaches phi_corner (1 - band) and peaks within phi_corner
// (1 + band), their grid positions gV.
std::vector<double> VertexSources(const Guard &guard, const ChainReading &reading)
{
  const auto &at = reading.atoms;
  const double m = reading.p.band;
  const std::size_t n = at.PhiV.size();
  const double lo_t = Radians(reading.p.phi_corner * (1 - m));
  const double hi_t = Radians(reading.p.phi_corner * (1 + m));
  CmpExtra fv;  // res.get('FPhiV')
  fv.F = at.FPhiV.empty() ? std::nullopt : std::optional<Operand>(at.FPhiV);
  std::vector<double> cb, sph(at.PhiV.size());
  for (double sg : {1.0, -1.0})
  {
    std::transform(at.PhiV.begin(), at.PhiV.end(), sph.begin(),
                   [&](double v) { return sg * v; });
    const auto on = guard.Cmp(S::kprov_561_44, sph, CmpOp::kGe, lo_t, fv);
    for (const auto &run : Components(on, at.closed))
    {
      std::vector<std::size_t>
          idx;  // arange(i0, i1 + 1), or r_[arange(i0, n), arange(0, i1 + 1)]
      for (std::size_t i = run.i0; i < (run.i0 <= run.i1 ? run.i1 + 1 : n); i++)
      {
        idx.push_back(i);
      }
      for (std::size_t i = 0; run.i0 > run.i1 && i <= run.i1; i++)
      {
        idx.push_back(i);
      }
      GroupSource(guard, at, sph, idx, hi_t, cb);
    }
  }
  return cb;
}

// _free_sources' free(x) [PRh:599-605] (sites prov:571:18, 572:20 / 37): the x outside
// every cluster's owned extent (the statement's clusters in its order).
std::vector<double> FreeOfClusters(const Guard &guard, const ChainReading &reading,
                                   const std::vector<double> &x)
{
  const double T = reading.atoms.T;
  std::vector<std::uint8_t> ins(x.size(), 0);
  std::vector<double> rel(x.size());
  for (const auto &cl : reading.clusters)
  {
    std::transform(x.begin(), x.end(), rel.begin(), [&](double v) { return v - cl.a; });
    rel = reading.atoms.closed ? guard.Mod(S::kprov_571_18, rel, T) : rel;
    const double w = cl.b - cl.a;
    const auto m1 = guard.Cmp(S::kprov_572_20, rel, CmpOp::kGe, -1e-9, Tied(0.0, -1e-9));
    const auto m2 = guard.Cmp(S::kprov_572_37, rel, CmpOp::kLe, w + 1e-9, Tied(w, 1e-9));
    for (std::size_t i = 0; i < x.size(); i++)
    {
      ins[i] |= m1[i] & m2[i];
    }
  }
  std::vector<double> out;
  for (std::size_t i = 0; i < x.size(); i++)
  {
    out.insert(out.end(), ins[i] ? 0 : 1, x[i]);
  }
  return out;
}

}  // namespace

FreeSources FreeSourcesOf(const Guard &guard, const ChainReading &reading)
{
  const auto &at = reading.atoms;
  const auto &p = reading.p;
  const double m = p.band;
  CmpExtra fc;  // res.get('F_C'): none when the reading has no factor
  fc.F = at.F_C.empty() ? std::nullopt : std::optional<Operand>(at.F_C);
  const auto lo = guard.Cmp(S::kprov_556_15, at.C, CmpOp::kGe, p.c_hi * (1 - m), fc);
  const auto hi = guard.Cmp(S::kprov_556_44, at.C, CmpOp::kLe, p.c_hi * (1 + m), fc);
  std::vector<double> conc;
  for (std::size_t i = 0; i < lo.size(); i++)
  {
    conc.insert(conc.end(), lo[i] && hi[i] ? 1 : 0, at.st[i]);
  }
  auto vtx = VertexSources(guard, reading);
  vtx.insert(vtx.end(), at.vband_pts.begin(), at.vband_pts.end());
  auto free_conc = FreeOfClusters(guard, reading, conc);
  return {std::move(free_conc), FreeOfClusters(guard, reading, vtx)};
}

namespace
{

// _appear_bands' intervals [PRi:666-677] (VERSION 3, AP, R19I-R22: exact, no grid): sorted,
// the [max(lo, x - r), min(hi, x + r)] of the free S-CONC sources (r = ell_C + edge) and
// the free S-VTX sources (r = vtx_reach ell_C + edge) that meet [lo, hi], a loop's sources
// at each period k T, k from floor(lo / T) - 1 to floor(hi / T) + 1 (r14_appear_free; its
// off form is not ported); then merged into runs where one starts within the last.
static_assert(kAppearFree, "r14_appear_free = False is not ported");
std::vector<std::array<double, 2>> AppearRuns(const ChainReading &reading,
                                              const FreeSources &fs, double lo, double hi)
{
  const double T = reading.atoms.T, ell = reading.p.ell * kR, edge = kProviderEdgeR * kR;
  const bool closed = reading.atoms.closed;
  const long k0 = closed ? static_cast<long>(std::floor(lo / T)) - 1 : 0;
  const long k1 = closed ? static_cast<long>(std::floor(hi / T)) + 2 : 1;
  std::vector<std::array<double, 2>> iv, runs;
  for (const auto &[xs, r] : {std::pair(&fs.conc, ell + edge),
                              std::pair(&fs.vtx, reading.p.vtx_reach * ell + edge)})
  {
    for (const double x0 : *xs)
    {
      for (long k = k0; k < k1; k++)
      {
        const double x = closed ? NumpyMod(x0, T) + static_cast<double>(k) * T : x0;
        if (x + r >= lo && x - r <= hi)
        {
          iv.push_back({PyMax(lo, x - r), PyMin(hi, x + r)});
        }
      }
    }
  }
  std::sort(iv.begin(), iv.end());
  for (const auto &[a, b] : iv)
  {
    if (!runs.empty() && a <= runs.back()[1])
    {
      runs.back()[1] = PyMax(runs.back()[1], b);
    }
    else
    {
      runs.push_back({a, b});
    }
  }
  return runs;
}

}  // namespace

std::vector<std::array<double, 2>> AppearBands(const Guard &guard,
                                               const ChainReading &reading, double lo,
                                               double hi, const ArmTable &table,
                                               std::optional<FreeSources> &held)
{
  if (guard.Cmp(S::kprov_581_7, hi - lo, CmpOp::kLe, 1e-9, 0.0, 1e-9))
  {
    return {};
  }
  // The free sources are the chain's (FreeSourcesOf reads the guard and the reading only):
  // made at the chain's first call that reaches them into `held` and read by every later
  // one (package S-B); a recording sink (tests only) is shown the pinned file's one
  // _free_sources a stretch [PRi:667], made again and dropped.
  if (!held)
  {
    held = FreeSourcesOf(guard, reading);
  }
  else if (guard.Sink())
  {
    FreeSourcesOf(guard, reading);
  }
  const auto runs = AppearRuns(reading, *held, lo, hi);
  double reach = table.classes.front().arm;  // max(v[3] for v in p['arms'].values())
  for (const auto &c : table.classes)
  {
    reach = PyMax(reach, c.arm);
  }
  reach = reach * kR + kPbER * kR;
  std::vector<std::array<double, 2>> out;  // each run's ends banded within [lo, hi]
  for (const auto &[a, b] : runs)
  {
    out.push_back({PyMax(lo, a - reach), a}), out.push_back({b, PyMin(hi, b + reach)});
  }
  return out;
}

namespace
{

// provider_map's _wm [PRi:714-718] (VERSION 2, WM, R19I-R8): a loop's member moved by the
// whole periods d = round((a - m) / T) T that bring its start a to its routed position m
// (its extent, its template atoms ts, its sub-clusters' a, b and cen); d = 0: the member
// itself.
Member Unrolled(const Member &cl, double m, double T)
{
  const double d = std::nearbyint((cl.a - m) / T) * T;
  if (d == 0.0)
  {
    return cl;
  }
  Member out = cl;
  out.a = cl.a - d, out.b = cl.b - d;
  std::transform(cl.ts.begin(), cl.ts.end(), out.ts.begin(),
                 [d](double x) { return x - d; });
  for (auto &sb : out.subs)
  {
    sb.a -= d, sb.b -= d, sb.cen -= d;
  }
  return out;
}

}  // namespace

ProviderMap BuildProviderMap(const Guard &guard, const ChainReading &reading,
                             const ArmTable &table, const StatementCalls &calls)
{
  const double T = reading.atoms.T;
  const bool closed = reading.atoms.closed;
  ProviderMap pm;
  if (reading.atoms.null)
  {
    pm.pieces = {{0.0, T, 0, -1}};
    return pm;
  }
  pm.members.resize(reading.clusters.size());
  std::iota(pm.members.begin(), pm.members.end(), std::size_t(0));
  // the order by a, on a loop by the routed position max(mod(a, T), 0) (form (c)): the keys
  // in the clusters' order first (sorted()'s), then the unrolling's own reads (WM)
  const auto pos = [&](const Member &cl)
  { return PyMax(guard.Mod(S::kprov_643_c, cl.a, T), 0.0); };
  std::vector<double> key;
  for (const auto &cl : reading.clusters)
  {
    key.push_back(closed ? pos(cl) : cl.a);
  }
  std::stable_sort(pm.members.begin(), pm.members.end(),
                   [&](std::size_t x, std::size_t y) { return key[x] < key[y]; });
  for (std::size_t k : pm.members)
  {
    const Member &cl = reading.clusters[k];
    pm.unrolled.push_back(closed ? Unrolled(cl, pos(cl), T) : cl);
  }
  if (!reading.loop_window.empty() || (closed && pm.members.empty()))
  {
    pm.pieces = {{0.0, T, reading.loop_window.empty() ? 0 : 2, -1}};
    return pm;
  }
  for (const Member &cl : pm.unrolled)
  {
    pm.arms.push_back(MemberArm(guard, cl, reading, table, calls));
  }
  const auto var = RisksAndVariants(guard, reading, table, calls, pm);
  Envelope(var, pm);
  for (std::size_t k = 0; k < pm.members.size(); k++)
  {
    const auto &cl = pm.unrolled[k];
    pm.pieces.push_back({cl.a, cl.b, 2, static_cast<int>(k)});
  }
  MapStretches(guard, reading, table, calls, var, pm);
  for (const Member &cl : pm.unrolled)  // flags [PRi:841]
  {
    pm.mesh_dependent.push_back(MeshDependent(guard, cl, table, calls));
  }
  return pm;
}

namespace
{

// The provider edges of one stretch [PRi:797-805]: every boundary x strictly inside it (an
// arm end, a cut) carries a band of +- edge (revision 10's S-EDGE), the boundaries in value
// order, two within the guard read as ONE, the smaller (round 19i form (b), R19I-R2 (b)).
void ProviderEdges(const Guard &guard, double lo, double hi, double p1, double p2,
                   ProviderMap &pm)
{
  const double e = kProviderEdgeR * kR;
  const auto xs = guard.Cmp(S::kprov_724_b, std::abs(p2 - p1), CmpOp::kLe, 0.0)
                      ? std::vector<double>{PyMin(p1, p2)}
                      : (p2 < p1 ? std::vector<double>{p2, p1}  // sorted((p1, p2))
                                 : std::vector<double>{p1, p2});
  for (double x : xs)
  {
    if (guard.Cmp(S::kprov_693_15, x, CmpOp::kGt, lo + 1e-9, lo, 1e-9) &&
        guard.Cmp(S::kprov_693_15b, x, CmpOp::kLt, hi - 1e-9, hi, -1e-9))
    {
      pm.pb.push_back({PyMax(lo, x - e), PyMin(hi, x + e)});
      pm.pb_src.push_back("edge");
    }
  }
}

// The pieces and tails longer than 1e-12 um [PRh:727-728].
void ProviderFilters(const Guard &guard, ProviderMap &pm)
{
  std::erase_if(
      pm.pieces, [&](const ProviderPiece &x)
      { return !guard.Cmp(S::kprov_727_35, x.b - x.a, CmpOp::kGt, 1e-12, 0.0, 1e-12); });
  std::erase_if(
      pm.tails, [&](const ProviderTail &x)
      { return !guard.Cmp(S::kprov_728_33, x.b - x.a, CmpOp::kGt, 1e-12, 0.0, 1e-12); });
}

// The unmeasured arms and the own tails of one stretch [PRh:696-703] (R12.A-7: the own tail
// beyond an arm's end, on the stretch's own-section piece).
void ArmsUnmeasuredAndTails(const Guard &guard, double lo, double hi, double p1, double p2,
                            std::optional<std::size_t> kl, std::optional<std::size_t> kr,
                            std::optional<double> hb, std::optional<double> ha,
                            ProviderMap &pm)
{
  for (const auto &[k, x0, x1] : {std::tuple(kl, lo, p1), std::tuple(kr, p2, hi)})
  {
    if (k && pm.arms[*k].unmeas && guard.Cmp(S::kprov_697_55, x1, CmpOp::kGt, x0))
    {
      pm.unm.push_back({x0, x1});
    }
  }
  if (kl && guard.Cmp(S::kprov_700_30, p2, CmpOp::kGt, p1))
  {
    const auto &a = pm.arms[*kl];
    pm.tails.push_back(
        {p1, PyMin(p2, *hb + a.tR), a.cls.value_or(""), *hb, 1.0, static_cast<int>(*kl)});
  }
  if (kr && guard.Cmp(S::kprov_702_30, p2, CmpOp::kGt, p1))
  {
    const auto &a = pm.arms[*kr];
    pm.tails.push_back(
        {PyMax(p1, *ha - a.tL), p2, a.cls.value_or(""), *ha, -1.0, static_cast<int>(*kr)});
  }
}

// One end's variant band [PRi:858-865]: its edge 2.25 R at 'decomp' / 'merge' or no member,
// else _edge_kind; banded where the ends differ by > 1e-9 or that end's own member reads
// 'kind' (MB0, R19I-R22: no band from a missing member).
void VariantBandAt(const Guard &guard, const ChainReading &reading, double lo, double hi,
                   std::size_t j, std::optional<std::size_t> kl,
                   std::optional<std::size_t> kr, double vmin, double vmax, ProviderMap &pm)
{
  const auto kk = j == 0 ? kl : kr;
  const bool wide = !kk || pm.risks[*kk].count("decomp") || pm.risks[*kk].count("merge");
  const double e = wide ? kPbER * kR : EdgeKind(pm.unrolled[*kk]);
  static const std::set<std::string> kNoRisk;
  const auto &rr = kk ? pm.risks[*kk] : kNoRisk;
  if (guard.Cmp(S::kprov_724_19, vmax - vmin, CmpOp::kGt, 1e-9, 0.0, 1e-9) ||
      rr.count("kind"))
  {
    pm.pb.push_back({PyMax(lo, vmin - e), PyMin(hi, vmax + e)});
    std::string src = kk ? "var:" : "var:none";
    for (const auto &r : kk ? pm.risks[*kk] : kNoRisk)  // '+'.join(sorted(risks[kk]))
    {
      src += (src.size() > 4 ? "+" : "") + r;
    }
    pm.pb_src.push_back(src);
  }
}

// R12.A-6 / R13.G-6: the variant bands of one stretch [PRh:746-759] (site prov:724:19): the
// split over every pair of variants (the left member's right arms x the right member's left
// arms); at each end (j) a band where the ends differ, or where the member reads 'kind'.
void VariantBands(const Guard &guard, const ChainReading &reading, double lo, double hi,
                  std::optional<std::size_t> kl, std::optional<std::size_t> kr,
                  std::optional<double> hb, std::optional<double> ha,
                  const std::vector<ArmVariants> &vb, ProviderMap &pm)
{
  const std::vector<double> none = {0.0};
  std::vector<std::array<double, 2>> cand;
  for (double x : kl ? vb[*kl].R : none)
  {
    for (double y : kr ? vb[*kr].L : none)
    {
      cand.push_back(Split(guard, lo, hi, hb, x, ha, y));
    }
  }
  for (std::size_t j = 0; j < 2; j++)
  {
    double vmax = cand.front()[j], vmin = cand.front()[j];
    for (const auto &c : cand)
    {
      vmax = PyMax(vmax, c[j]), vmin = PyMin(vmin, c[j]);
    }
    VariantBandAt(guard, reading, lo, hi, j, kl, kr, vmin, vmax, pm);
  }
}

void MapStretches(const Guard &guard, const ChainReading &reading, const ArmTable &table,
                  const StatementCalls &calls, const std::vector<ArmVariants> &vb,
                  ProviderMap &pm)
{
  const double T = reading.atoms.T;
  const bool closed = reading.atoms.closed;
  std::vector<std::array<double, 2>> ext;
  for (const Member &cl : pm.unrolled)
  {
    ext.push_back({cl.a, cl.b});
  }
  std::optional<FreeSources> held;  // the chain's free sources, from its first stretch
  for (const auto &[lo, hi] : calls.section_stretches(guard, ext, T, closed))
  {
    const auto kl = Neighbour(guard, reading, pm.unrolled, lo, true);
    const auto kr = Neighbour(guard, reading, pm.unrolled, hi, false);
    std::optional<double> hb, ha;
    if (kl)
    {
      hb = closed ? lo - NumpyMod(lo - pm.arms[*kl].gb, T) : pm.arms[*kl].gb;
    }
    if (kr)
    {
      ha = closed ? hi + NumpyMod(pm.arms[*kr].ga - hi, T) : pm.arms[*kr].ga;
    }
    const double aR = kl ? pm.arms[*kl].mR : 0.0, aL = kr ? pm.arms[*kr].mL : 0.0;
    const auto [p1, p2] = Split(guard, lo, hi, hb, aR, ha, aL);
    if (closed && kl == kr &&
        guard.Cmp(S::kprov_687_35, p1, CmpOp::kGe, p2 - 1e-12, p2, -1e-12))
    {
      pm.loop_model = true;
    }
    const int il = kl ? static_cast<int>(*kl) : -1, ir = kr ? static_cast<int>(*kr) : -1;
    pm.pieces.insert(pm.pieces.end(), {{lo, p1, 1, il}, {p1, p2, 0, -1}, {p2, hi, 1, ir}});
    ProviderEdges(guard, lo, hi, p1, p2, pm);
    ArmsUnmeasuredAndTails(guard, lo, hi, p1, p2, kl, kr, hb, ha, pm);
    // a merge pair's stretch whole [PRh:738-740]
    const bool merge = kl && kr && *kl != *kr &&
                       (pm.risks[*kl].count("merge") || pm.risks[*kr].count("merge"));
    if (merge && MergeGap(guard, *ha - *hb, reading.p))
    {
      pm.pb.push_back({lo, hi}), pm.pb_src.push_back("merge-stretch");
    }
    for (const auto &band : AppearBands(guard, reading, lo, hi, table, held))
    {
      pm.pb.push_back(band), pm.pb_src.push_back("appear");
    }
    if ((kl && !pm.risks[*kl].empty()) || (kr && !pm.risks[*kr].empty()))
    {
      VariantBands(guard, reading, lo, hi, kl, kr, hb, ha, vb, pm);
    }
  }
  ProviderFilters(guard, pm);
}

}  // namespace

namespace
{

// read's pieces by position [PRi:877-882]: sorted by their start, a tie of starts within
// the guard by the end (round 19i form (e)); a loop re-based on its first piece's start,
// modulo T, and sorted again so.
std::vector<ProviderPiece> ReadPieces(const Guard &guard, const ProviderMap &pm, double T,
                                      bool closed)
{
  const auto sorted = [&](SiteRef site, const std::vector<ProviderPiece> &x)
  {
    std::vector<double> a;
    std::transform(x.begin(), x.end(), std::back_inserter(a), [](auto &y) { return y.a; });
    std::vector<ProviderPiece> out;
    for (auto i : guard.SortBy(site, a, [&](auto u, auto v) { return x[u].b < x[v].b; }))
    {
      out.push_back(x[i]);
    }
    return out;
  };
  auto pcs = sorted(S::kprov_799_e, pm.pieces);
  if (closed && !pcs.empty())
  {
    const double a0 = pcs.front().a;
    for (auto &x : pcs)
    {
      const double a = a0 + NumpyMod(x.a - a0, T);
      x.b = a + (x.b - x.a), x.a = a;
    }
    pcs = sorted(S::kprov_802_e, pcs);
  }
  return pcs;
}

// prov_hits [PRh:800-811]: per point the pieces holding it inside by 1e-9 at both ends (a
// whole-loop piece: every point), plus one where it lies within 1e-9 of a piece's start or
// of an open chain's end T (P1 reads it).
std::vector<int> Hits(const Guard &guard, const std::vector<ProviderPiece> &pcs,
                      const std::vector<double> &q, double T, bool closed)
{
  const std::size_t n = q.size();
  std::vector<int> hit(n, 0);
  std::vector<std::uint8_t> near_b(n, 0);
  std::vector<double> ra(n), w(n);
  for (const auto &pc : pcs)
  {
    const double ln = pc.b - pc.a;
    if (closed && guard.Cmp(S::kprov_778_22, ln, CmpOp::kGe, T - 1e-12, T, -1e-12))
    {
      std::for_each(hit.begin(), hit.end(), [](int &h) { h += 1; });
      continue;
    }
    for (std::size_t i = 0; i < n; i++)
    {
      ra[i] = closed ? NumpyMod(q[i] - pc.a, T) : q[i] - pc.a;
      w[i] = std::abs(ra[i]);
    }
    const auto m1 = guard.Cmp(S::kprov_782_16, ra, CmpOp::kGe, 1e-9, Tied(0.0, 1e-9));
    const auto m2 = guard.Cmp(S::kprov_782_31, ra, CmpOp::kLt, ln - 1e-9, Tied(ln, -1e-9));
    auto nb = guard.Cmp(S::kprov_784_19, w, CmpOp::kLe, 1e-9, Tied(0.0, 1e-9));
    for (std::size_t i = 0; i < n; i++)
    {
      hit[i] += m1[i] & m2[i];
      w[i] = closed ? std::abs(ra[i] - T) : std::abs(q[i] - T);
    }
    const auto nb2 = guard.Cmp(closed ? S::kprov_784_43 : S::kprov_784_84, w, CmpOp::kLe,
                               1e-9, Tied(0.0, 1e-9));
    const bool at_end = closed || guard.Cmp(S::kprov_784_110, std::abs(pc.b - T),
                                            CmpOp::kLe, 1e-9, 0.0, 1e-9);
    for (std::size_t i = 0; i < n; i++)
    {
      near_b[i] |= nb[i] | (nb2[i] & at_end);
    }
  }
  for (std::size_t i = 0; i < n; i++)
  {
    hit[i] += near_b[i];
  }
  return hit;
}

// Revision 10's owned extents take their points [PRh:814-819]: read CLOSED to 1e-12 um.
void OwnedPoints(const Guard &guard, const std::vector<ProviderPiece> &pcs,
                 const std::vector<double> &q, double T, bool closed,
                 std::vector<std::int8_t> &prov, std::vector<int> &kk)
{
  std::vector<double> rel(q.size());
  for (const auto &pc : pcs)
  {
    if (pc.prov != 2)
    {
      continue;
    }
    std::transform(q.begin(), q.end(), rel.begin(), [&](double x) { return x - pc.a; });
    if (closed)
    {
      rel = guard.Mod(S::kprov_791_14, rel, T);
    }
    const double ln = pc.b - pc.a;
    const auto m1 =
        guard.Cmp(S::kprov_792_13, rel, CmpOp::kLe, ln + 1e-12, Tied(ln, 1e-12));
    const auto m2 = guard.Cmp(S::kprov_792_40, rel, CmpOp::kGe, -1e-12, Tied(0.0, -1e-12));
    for (std::size_t i = 0; i < q.size(); i++)
    {
      prov[i] = (m1[i] & m2[i]) ? 2 : prov[i], kk[i] = (m1[i] & m2[i]) ? pc.member : kk[i];
    }
  }
}

// One provider member's points [PRh:828-840]: argmin0 over its sub-clusters' centres by the
// distance along the chain (a loop: the shorter way round), ties by the larger |theta| (its
// F_theta), the larger L, a vertex first, then the smaller x and y of the centre.
void MemberCorners(const Guard &guard, const ChainReading &reading, const ProviderMap &pm,
                   int k, const std::vector<double> &q, const std::vector<std::size_t> &pts,
                   const std::vector<std::int8_t> &prov, std::vector<double> &pc)
{
  const double T = reading.atoms.T;
  const bool closed = reading.atoms.closed;
  const auto &subs = pm.unrolled[k].subs;
  const std::size_t ns = subs.size(), np = pts.size();
  std::vector<double> cen(ns), cq(ns), th(ns), Fth(ns), L(ns), isV(ns), dd(ns * np);
  for (std::size_t s = 0; s < ns; s++)
  {
    cen[s] = 0.5 * (subs[s].a + subs[s].b), cq[s] = closed ? NumpyMod(cen[s], T) : cen[s];
    th[s] = std::abs(subs[s].theta), Fth[s] = OrZero(subs[s].F_theta), L[s] = subs[s].L;
    isV[s] = subs[s].kind == 'V' ? 1.0 : 0.0;
    for (std::size_t p = 0; p < np; p++)
    {
      const double d = std::abs(q[pts[p]] - cen[s]);
      dd[s * np + p] = closed ? NumpyMinimum(NumpyMod(d, T), T - NumpyMod(d, T)) : d;
    }
  }
  const auto Xc = PosTan(guard, reading, cq).X;
  std::vector<double> xc(ns), yc(ns);
  for (std::size_t s = 0; s < ns; s++)
  {
    xc[s] = Xc[2 * s], yc[s] = Xc[2 * s + 1];
  }
  const std::array<ArgMinKey, 5> keys = {
      ArgMinKey{th, GuardKind::kD, 1, Fth}, ArgMinKey{L, GuardKind::kLR, 1, {}},
      ArgMinKey{isV, std::nullopt, 1, {}}, ArgMinKey{xc, GuardKind::kL, -1, {}},
      ArgMinKey{yc, GuardKind::kL, -1, {}}};
  const auto idx = guard.ArgMin0(S::kprov_802_20, dd, ns, keys);
  // an OWNED point's provider is its member as a whole (revision 10's owner): its hull
  // centre
  const double hull = 0.5 * (pm.arms[k].ga + pm.arms[k].gb);
  std::vector<double> c(np);
  for (std::size_t p = 0; p < np; p++)
  {
    c[p] = prov[pts[p]] == 2 ? hull : cen[idx[p]];
  }
  // round 19i form (c) (R19I-R2 (c)) on a loop: the seam as ONE value, routed, read 0 (not
  // T)
  c = closed ? guard.Mod(S::kprov_840_c, c, T) : c;
  for (std::size_t p = 0; p < np; p++)
  {
    pc[pts[p]] = closed ? NumpyMaximum(c[p], 0.0) : c[p];
  }
}

// THE PROVIDER'S IDENTITY (R12.A-9) [PRi:915-932]: per point the centre of the provider
// member's sub-cluster nearest along the chain (ties by the guard's intrinsic order), an
// owned point its member's hull centre, NaN with no member; the members taken in value
// order (round 19i form (b): sorted(set(kk))).
std::vector<double> ProviderCorners(const Guard &guard, const ChainReading &reading,
                                    const ProviderMap &pm, const std::vector<double> &q,
                                    const std::vector<std::int8_t> &prov,
                                    const std::vector<int> &kk)
{
  std::vector<double> pc(q.size(), std::numeric_limits<double>::quiet_NaN());
  std::vector<int> members(kk.begin(), kk.end());
  std::sort(members.begin(), members.end());
  members.erase(std::unique(members.begin(), members.end()), members.end());
  for (int k : members)
  {
    if (k < 0)
    {
      continue;
    }
    std::vector<std::size_t> pts;
    for (std::size_t i = 0; i < q.size(); i++)
    {
      if (kk[i] == k)
      {
        pts.push_back(i);
      }
    }
    MemberCorners(guard, reading, pm, k, q, pts, prov, pc);
  }
  return pc;
}

// Any of the intervals iv holds the point (flag [PRh:842]); pw holds the points of q.
std::vector<std::uint8_t> Flag(const Guard &guard, PointWindows &pw,
                               const std::vector<std::array<double, 2>> &iv,
                               const std::vector<double> &q, double T, bool closed)
{
  std::vector<std::uint8_t> out(q.size(), 0);
  for (const auto &[a, b] : iv)
  {
    const auto m = InsideOf(guard, pw, q, a, b, T, closed, true);
    for (std::size_t i = 0; i < q.size(); i++)
    {
      out[i] |= m[i];
    }
  }
  return out;
}

// The own tails (R12.A-7) [PRh:843-846]: own-section points within a tail carry it; two
// tails of different class on one point: UNMEASURED.
void TailPoints(const Guard &guard, PointWindows &pw, const ProviderMap &pm,
                const std::vector<double> &q, double T, bool closed, ProviderReading &out)
{
  out.tail12.assign(q.size(), 0), out.tail12_cls.assign(q.size(), "");
  for (const auto &tl : pm.tails)
  {
    const auto m = InsideOf(guard, pw, q, tl.a, tl.b, T, closed, true);
    for (std::size_t i = 0; i < q.size(); i++)
    {
      const bool mi = m[i] && out.prov[i] == 0;
      if (mi)
      {
        out.tail12_cls[i] =
            out.tail12[i] ? (out.tail12_cls[i] != tl.cls ? "UNMEASURED" : out.tail12_cls[i])
                          : tl.cls;
      }
      out.tail12[i] |= mi;
    }
  }
}

// read()'s offset part [PRh:884-896] (R12.A-8): own-section points of an offset interval
// are flagged with its class (the last interval in the file's order wins) and not provided
// by the facing model (prov 3 -> 0); a banded interval bands its points, else its reach's
// far end +- 0.25 R is banded (offb, returned).
std::vector<std::uint8_t> OffsetPoints(const Guard &guard, PointWindows &pw,
                                       const ProviderMap &pm, const std::vector<double> &q,
                                       double T, bool closed, ProviderReading &out)
{
  const std::size_t n = q.size();
  std::vector<std::uint8_t> off(n), offb(n);
  for (const auto &iv : pm.offsets)
  {
    auto m = InsideOf(guard, pw, q, iv.a, iv.b, T, closed, true);
    for (std::size_t i = 0; i < n; i++)
    {
      m[i] = m[i] && out.statement.code[i] == 0;
      if (!iv.cls.empty() && m[i] && (out.prov[i] == 0 || out.prov[i] == 3))
      {
        off[i] = 1, out.ctx12_cls[i] = iv.cls;
      }
    }
    const auto e = iv.band ? m
                           : InsideOf(guard, pw, q, iv.xe - 0.25 * kR, iv.xe + 0.25 * kR, T,
                                      closed, true);
    std::transform(offb.begin(), offb.end(), e.begin(), offb.begin(), std::logical_or<>());
  }
  for (std::size_t i = 0; i < n; i++)
  {
    out.prov[i] = off[i] && out.prov[i] == 3 ? std::int8_t(0) : out.prov[i];
    out.ctx12[i] = out.ctx12[i] || off[i];
  }
  return offb;
}

// The distance along the chain (a loop: the shorter way round) from x to the nearest
// sub-cluster centre 0.5 (a + b) of the unrolled member k (Python's min: the first least).
double CentreDistance(const ProviderMap &pm, int k, double x, double T, bool closed)
{
  const auto &subs = pm.unrolled.at(static_cast<std::size_t>(k)).subs;
  double best = std::numeric_limits<double>::quiet_NaN();
  for (std::size_t s = 0; s < subs.size(); s++)
  {
    const double d = std::abs(x - 0.5 * (subs[s].a + subs[s].b));
    const double v = closed ? PyMin(d, T - d) : d;
    best = s == 0 ? v : PyMin(best, v);
  }
  return best;
}

// ONE STATED SIDE AT AN EXACT PIECE BOUNDARY [PRi:886-894] (VERSION 3, R19I-R25; sites
// prov:773:SD, SDc): a point within the guard of its piece j's start whose previous piece
// jm is a member's arm takes that arm when j is the own section, and the arm of the nearer
// member centre when j is an arm too (the walk's side otherwise).
void StatedSide(const Guard &guard, const ProviderMap &pm,
                const std::vector<ProviderPiece> &pcs, const std::vector<double> &qu,
                double T, bool closed, std::vector<std::size_t> &j)
{
  const std::size_t n = j.size(), m = pcs.size();
  std::vector<std::size_t> jm(n);
  std::vector<double> d(n);
  for (std::size_t i = 0; i < n; i++)
  {
    jm[i] = closed ? (j[i] + m - 1) % m : (j[i] == 0 ? 0 : j[i] - 1);
    d[i] = std::abs(qu[i] - pcs[j[i]].a);
  }
  const auto at = guard.Cmp(S::kprov_773_SD, d, CmpOp::kLe, 0.0);
  for (std::size_t i = 0; i < n; i++)
  {
    if (!at[i] || jm[i] == j[i] || pcs[jm[i]].prov != 1 || pcs[j[i]].prov > 1)
    {
      continue;
    }
    if (pcs[j[i]].prov == 0 ||
        guard.Cmp(S::kprov_773_SDc, CentreDistance(pm, pcs[jm[i]].member, qu[i], T, closed),
                  CmpOp::kLt, CentreDistance(pm, pcs[j[i]].member, qu[i], T, closed)))
    {
      j[i] = jm[i];
    }
  }
}

}  // namespace

ProviderReading ReadProvider(const Guard &guard, const ChainReading &reading,
                             const ProviderMap &map, std::span<const double> q,
                             const StatementCalls &calls, const ChainContext &context)
{
  ProviderReading out;
  out.statement = calls.read(guard, reading, q);
  const double T = reading.atoms.T;
  const bool closed = reading.atoms.closed;
  std::vector<double> qq(q.begin(), q.end());
  std::transform(qq.begin(), qq.end(), qq.begin(),
                 [&](double x) { return closed ? NumpyMod(x, T) : Clip(x, 0.0, T); });
  const std::size_t n = qq.size();
  const auto pcs = ReadPieces(guard, map, T, closed);
  std::vector<double> st, qu(qq);
  std::transform(pcs.begin(), pcs.end(), std::back_inserter(st),
                 [](const auto &x) { return x.a; });
  if (closed)
  {
    std::transform(qq.begin(), qq.end(), qu.begin(), [&](double x) { return x - st[0]; });
    qu = guard.Mod(S::kprov_772_18, qu, T);
    std::transform(qu.begin(), qu.end(), qu.begin(), [&](double x) { return st[0] + x; });
  }
  std::vector<double> qe(qu);
  std::transform(qe.begin(), qe.end(), qe.begin(), [](double x) { return x + 1e-12; });
  const auto js = guard.SearchSorted(S::kprov_773_16, st, qe, SearchSide::kRight);
  const auto top = static_cast<std::ptrdiff_t>(pcs.size()) - 1;
  std::vector<std::size_t> j(n);
  for (std::size_t i = 0; i < n; i++)  // np.clip(searchsorted - 1, 0, len(pcs) - 1)
  {
    j[i] =
        std::min(std::max(static_cast<std::ptrdiff_t>(js[i]) - 1, std::ptrdiff_t(0)), top);
  }
  if (pcs.size() > 1)
  {
    StatedSide(guard, map, pcs, qu, T, closed, j);
  }
  out.prov_hits = Hits(guard, pcs, qq, T, closed);
  std::vector<int> kk(n);
  out.prov.resize(n);
  for (std::size_t i = 0; i < n; i++)
  {
    kk[i] = pcs[j[i]].member, out.prov[i] = static_cast<std::int8_t>(pcs[j[i]].prov);
  }
  OwnedPoints(guard, pcs, qq, T, closed, out.prov, kk);
  out.prov_c = ProviderCorners(guard, reading, map, qq, out.prov, kk);
  PointWindows pw(qq);  // the intervals' index: Inside by windows (speed-up S-C)
  TailPoints(guard, pw, map, qq, T, closed, out);
  const auto cr = ReadContext(guard, reading, context, qq, out.statement.code, out.prov);
  out.ctx12 = cr.main.ctx, out.ctx12_cls = cr.main.cls;
  const auto offb = OffsetPoints(guard, pw, map, qq, T, closed, out);
  // mdep and mband [PRh:897-901]: the points of a MESH-DEPENDENT member's pieces (mdep: its
  // provided points); the table's band flags every one
  const auto &table = context.table ? *context.table : StatementArmTable();
  out.mesh_dep.resize(n);
  std::vector<std::uint8_t> mband(n);
  for (std::size_t i = 0; i < n; i++)
  {
    const bool md = kk[i] >= 0 &&
                    static_cast<std::size_t>(kk[i]) < map.mesh_dependent.size() &&
                    map.mesh_dependent[kk[i]];
    out.mesh_dep[i] = md && (out.prov[i] == 1 || out.prov[i] == 2);
    mband[i] = md && table.scope_limit.band;
  }
  out.prov_band = Flag(guard, pw, map.pb, qq, T, closed);
  out.arm_unm = Flag(guard, pw, map.unm, qq, T, closed);
  out.ctx12_dom.resize(n);
  for (std::size_t i = 0; i < n; i++)
  {
    out.prov_band[i] = out.prov_band[i] || cr.unst[i] || offb[i] || mband[i];
    out.arm_unm[i] &= out.prov[i] == 1;
    out.ctx12_dom[i] = out.prov[i] == 3;
  }
  return out;
}

std::vector<std::array<std::size_t, 2>> Needles(const Guard &guard,
                                                std::span<const StatementChain> chains)
{
  std::vector<std::array<std::size_t, 2>> out;
  const double back_cos = -std::cos(Radians(kNeedleDeg));  // -np.cos(np.radians(0.01))
  for (std::size_t i = 0; i < chains.size(); i++)
  {
    const auto &P = chains[i].P;
    const bool cl = chains[i].closed;
    const std::size_t n = P.size() / 2;
    for (std::size_t k = cl ? 0 : 1; n >= 3 && k < (cl ? n : n - 1); k++)
    {
      const std::size_t ka = (k + n - 1) % n, kc = (k + 1) % n;  // (k - 1) % n, (k + 1) % n
      const double ux = P[2 * k] - P[2 * ka], uy = P[2 * k + 1] - P[2 * ka + 1];
      const double vx = P[2 * kc] - P[2 * k], vy = P[2 * kc + 1] - P[2 * k + 1];
      // np.linalg.norm and np.dot of 2-vectors: the plain sums (OpenBLAS's ddot, measured)
      const double nu = std::sqrt(ux * ux + uy * uy), nv = std::sqrt(vx * vx + vy * vy);
      if (guard.Cmp(S::kprov_896_15, PyMin(nu, nv), CmpOp::kLe, kNeedleMinUm))
      {
        continue;
      }
      const bool back =
          guard.Cmp(S::kprov_898_19, (ux * vx + uy * vy) / (nu * nv), CmpOp::kLe, back_cos,
                    std::nullopt, 0.0, 1.0 / nu + 1.0 / nv);
      const double cx = P[2 * kc] - P[2 * ka], cy = P[2 * kc + 1] - P[2 * ka + 1];
      if (back || guard.Cmp(S::kprov_899_23, std::sqrt(cx * cx + cy * cy), CmpOp::kLe,
                            kNeedleTolUm))
      {
        out.push_back({i, k});
      }
    }
  }
  return out;
}

std::string NeedleStopText(std::span<const std::array<std::size_t, 2>> needles)
{
  std::string s =
      "IDENTIFICATION v2 REFUSED (R15.M-8, ruling R19): input rejected: a chain "
      "turns back on itself (A-B-A) at (chain, node) [";
  for (std::size_t k = 0; k < std::min<std::size_t>(needles.size(), 20); k++)
  {
    s += (k ? ", (" : "(") + std::to_string(needles[k][0]) + ", " +
         std::to_string(needles[k][1]) + ")";
  }
  return s + "]";
}

MemberSpans Spans(const Guard &guard, const ChainReading &reading, const ProviderMap &map,
                  std::size_t k)
{
  const Member &cl = map.unrolled[k];
  const ArmRecord &ar = map.arms[k];
  const double T = reading.atoms.T;
  MemberSpans sp{ar.ga - cl.a, cl.b - ar.gb, {}, {}};
  for (const ProviderPiece &pc : map.pieces)
  {
    if (pc.prov != 1 || pc.member != static_cast<int>(k))
    {
      continue;
    }
    const bool right = reading.atoms.closed
                           ? guard.Cmp(S::kprov_1039_16,
                                       std::abs(NumpyMod(pc.a - cl.b + T / 2, T) - T / 2),
                                       CmpOp::kLe, 1e-9, 0.0, 1e-9)
                           : guard.Cmp(S::kprov_1039_81, std::abs(pc.a - cl.b), CmpOp::kLe,
                                       1e-9, 0.0, 1e-9);
    (right ? sp.sR : sp.sL) += pc.b - pc.a;
    (right ? sp.right : sp.left).push_back({pc.a, pc.b});
  }
  return sp;
}

namespace
{

// member_status's tokens [PRi:210-214] (site prov:st:1): a vertex / fillet sub-cluster's
// token is its own arm_class ('~' inherited; the bare name unmeasured); the shape: the
// tokens by position (a tie within the guard: a fillet first), '+'-joined, the smaller of
// the two readings; first: the first such sub-cluster's token (read again, as the file).
std::pair<std::string, std::string> StatusTokens(const Guard &guard,
                                                 std::span<const SubCluster *const> subs,
                                                 bool metal_left, const ArmTable &table,
                                                 const StatementCalls &calls, bool shape)
{
  const auto token = [&](const SubCluster &sb)
  {
    const auto c = ArmClassOf(guard, ArmSubOf(sb), metal_left, table, calls);
    return !c.arm ? c.name : (c.inherited ? "~" : "") + c.name;
  };
  std::vector<double> a;
  std::transform(subs.begin(), subs.end(), std::back_inserter(a),
                 [](auto *s) { return s->a; });
  std::string f, r;
  const auto order =
      guard.SortBy(S::kprov_st_1, a, [&](std::size_t u, std::size_t v)
                   { return (subs[u]->kind != 'F') < (subs[v]->kind != 'F'); });
  for (std::size_t i = 0; i < order.size(); i++)
  {
    const std::string t = token(*subs[order[i]]);
    f += (i ? "+" : "") + t, r = t + (i ? "+" : "") + r;
  }
  return {std::min(f, r), shape || subs.empty() ? std::string() : token(*subs.front())};
}

}  // namespace

MemberStatusReading MemberStatus(const Guard &guard, const Member &cl, const ArmRecord &ar,
                                 bool metal_left, const ArmTable &table,
                                 const StatementCalls &calls)
{
  const std::string cls = ar.cls.value_or("").empty() ? "NONE" : *ar.cls;
  const std::string kind = ar.unmeas               ? "UNMEASURED"
                           : cls == "COMPOUND"     ? "COMPOUND"
                           : cls == "WINDOW-CLASS" ? "WINDOW"
                           : cls.back() == '+'     ? "INHERITED"
                           : cls != "NONE"         ? "EXACT"
                                                   : "NONE";
  std::vector<const SubCluster *> subs;
  for (const SubCluster &sb : cl.subs)
  {
    subs.insert(subs.end(), sb.kind == 'V' || sb.kind == 'F' ? 1 : 0, &sb);
  }
  const bool shape = kind == "COMPOUND" || kind == "UNMEASURED";
  auto [joined, first] = StatusTokens(guard, subs, metal_left, table, calls, shape);
  const std::string x = shape ? joined : first;
  const std::string base = cls.substr(0, cls.find_last_not_of('+') + 1);
  const ArmClass *c = table.Find(base);
  if (kind == "EXACT")
  {
    return {kind, x, c && c->status == "PROVEN" ? 'b' : 'd'};
  }
  if (kind == "INHERITED" && !subs.empty())
  {
    const double th = std::abs(subs.front()->theta);
    const auto F = subs.front()->F_theta;
    const bool held = std::any_of(
        table.brackets.begin(), table.brackets.end(),
        [&](const ArmBracket &b)
        {
          return b.cls == base &&
                 (b.kind != "V" ||
                  (c && b.convex == c->convex &&
                   guard.Cmp(S::kprov_st_2, b.lo, CmpOp::kLt, th, std::nullopt, 0.0, F) &&
                   guard.Cmp(S::kprov_st_3, th, CmpOp::kLt, b.hi, std::nullopt, 0.0, F)));
        });
    return {kind, x, held ? 'c' : 'd'};
  }
  const auto &cp = table.compound_proven;
  if (kind == "COMPOUND")
  {
    return {kind, x, std::find(cp.begin(), cp.end(), x) != cp.end() ? 'b' : 'd'};
  }
  return {kind, x, kind == "WINDOW" ? 'f' : 'd'};
}

namespace
{

// status14.py status_of(label, ...) [l.24-55] on the labels that are no member's, and a
// member's label ('ARM|' or 'TURN|' kind|x|letter, FORM A) by its own letter: the letter
// and the status word.
std::pair<char, std::string> LabelStatus(const std::string &lab)
{
  if (lab == "PLAIN" || lab == "OWN-TAIL" || lab == "FLAG-CTX" || lab == "WINDOW")
  {
    return lab == "PLAIN"
               ? std::pair{'a', "plain"}
               : (lab == "WINDOW" ? std::pair{'f', "window"} : std::pair{'e', "flag"});
  }
  if (lab.starts_with("FACE|"))
  {
    return {'b', "PROVEN"};
  }
  if (!lab.starts_with("ARM|") && !lab.starts_with("TURN|"))
  {
    return {'d', "UNPROVEN"};
  }
  const char letter = lab.back();
  return {letter, letter == 'b'   ? "PROVEN"
                  : letter == 'c' ? "BRACKETED"
                  : letter == 'f' ? "window"
                                  : "UNPROVEN"};
}

// device()'s piece scan [shares_r15.py:163-186]: a TURN member's owned piece labels its
// code-1 points (a later piece over an earlier), an arm piece its unlabelled provided
// points (the first piece holding a point); the provider's _inside closed at both ends.
// Each labelling member's status read once, in member order (np.unique; FORM A).
void PieceLabels(const Guard &guard, const ChainReading &reading, const ProviderMap &map,
                 std::span<const double> q, const ProviderReading &o, const ArmTable &table,
                 const StatementCalls &calls, std::vector<std::string> &lab)
{
  const auto &code = o.statement.code;
  std::vector<int> member(q.size(), -1);
  std::vector<std::string> prefix(q.size());
  for (const ProviderPiece &pc : map.pieces)
  {
    const Member *cl = pc.member >= 0 ? &map.unrolled[pc.member] : nullptr;
    const bool turn = pc.prov == 2 && cl && cl->cls == MemberClass::kTurn;
    if (!turn && (pc.prov != 1 || !cl))
    {
      continue;
    }
    const auto in =
        Inside(guard, q, pc.a, pc.b, reading.atoms.T, reading.atoms.closed, true);
    for (std::size_t i = 0; i < q.size(); i++)
    {
      if (in[i] &&
          (turn ? code[i] == 1 : o.prov[i] == 1 && lab[i].empty() && member[i] < 0))
      {
        member[i] = pc.member, prefix[i] = turn ? "TURN|" : "ARM|";
      }
    }
  }
  std::map<int, std::string> status;  // kind|x|letter of each labelling member
  for (const int k : member)
  {
    status.insert(status.end(), {k, ""});
  }
  for (auto &[k, text] : status)
  {
    const auto st = k < 0 ? MemberStatusReading{}
                          : MemberStatus(guard, map.unrolled[k], map.arms[k],
                                         reading.metal_left, table, calls);
    text = st.kind + "|" + st.x + "|" + std::string(1, st.letter);
  }
  for (std::size_t i = 0; i < q.size(); i++)
  {
    lab[i] = member[i] < 0 ? lab[i] : prefix[i] + status.at(member[i]);
  }
}

// The labels in first use, their letters and words (status_of), each point's label.
PointStatus StatusTable(const std::vector<std::string> &lab)
{
  PointStatus st;
  std::map<std::string, int> index;
  for (const std::string &l : lab)
  {
    const auto [it, added] = index.try_emplace(l, static_cast<int>(st.labels.size()));
    if (added)
    {
      const auto [letter, word] = LabelStatus(l);
      st.labels.push_back(l), st.letter.push_back(letter), st.status.push_back(word);
    }
    st.label.push_back(it->second);
  }
  return st;
}

}  // namespace

PointStatus StatusOf(const Guard &guard, const ChainReading &reading,
                     const ProviderMap &map, std::span<const double> q,
                     const ProviderReading &o, const ArmTable &table,
                     const StatementCalls &calls)
{
  const auto &code = o.statement.code;
  std::vector<std::string> lab(q.size());
  for (std::size_t i = 0; i < q.size(); i++)
  {
    const bool own = code[i] == 0 && o.prov[i] == 0;
    lab[i] = code[i] == 1   ? "TURN"
             : code[i] == 2 ? "WINDOW"
             : !own         ? ""
             : o.ctx12[i]   ? "FLAG-CTX"
             : o.tail12[i]  ? "OWN-TAIL"
                            : "PLAIN";
  }
  PieceLabels(guard, reading, map, q, o, table, calls, lab);
  for (std::size_t i = 0; i < q.size(); i++)
  {
    lab[i] = !lab[i].empty() ? lab[i] : (o.prov[i] == 3 ? "FACE|" : "OTHER");
  }
  return StatusTable(lab);
}

}  // namespace palace::identv2
