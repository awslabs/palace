// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B): numpy's array builders as the pinned
// file calls them, the arc-length table, fillets and sub-cluster keys, and THE MEMBER PASS
// (the fidelity join, the weights, the compound pass, the closing rule, the merge band,
// all_loop, owned extents, the keys on the owned cells) [10ah:407-507, 716-874].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>
#include "models/identificationv2sites.hpp"
#include "models/identificationv2stageb.hpp"

namespace palace::identv2
{

using namespace sites_statement;

// plateau [10ah:487-490]: np.clip(np.minimum(rel + ell, (b - a) + ell - rel) / (ell / 2),
// 0, 1).
std::vector<double> Plateau(std::span<const double> s, double T, bool closed, double a,
                            double b, double ell)
{
  std::vector<double> w(s.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    const double rel = closed ? NumpyMod(s[i] - (a - ell), T) - ell : s[i] - a;
    const double x = NumpyMinimum(rel + ell, (b - a) + ell - rel) / (ell / 2);
    w[i] = stageb::NumpyClip(x, 0.0, 1.0);
  }
  return w;
}

// in_span [10ah:493-495]: numpy's '&' of the two guarded compares (both read).
SpanMask InSpan(const Guard &guard, std::span<const double> s, double T, bool closed,
                double a, double b)
{
  std::vector<double> rel(s.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    rel[i] = s[i] - a;
  }
  if (closed)
  {
    rel = guard.Mod(k10a_405_10, Operand(rel), T);
  }
  CmpExtra lo, hi;
  lo.t = 0.0;
  lo.eps = -1e-12;
  hi.t = b - a;
  hi.eps = 1e-12;
  const auto m0 = guard.Cmp(k10a_406_12, Operand(rel), CmpOp::kGe, -1e-12, lo);
  const auto m1 = guard.Cmp(k10a_406_30, Operand(rel), CmpOp::kLe, (b - a) + 1e-12, hi);
  SpanMask out{std::vector<std::uint8_t>(s.size()), std::vector<double>(s.size())};
  for (std::size_t i = 0; i < s.size(); i++)
  {
    out.mask[i] = m0[i] && m1[i];
    out.pos[i] = a + rel[i];
  }
  return out;
}

// owned [10ah:498-505]: an open end drops a node at the cut (10a:415:13; numpy's '&=').
SpanMask Owned(const Guard &guard, std::span<const double> s, double T, bool closed,
               double a, double b, bool open_end)
{
  SpanMask out = InSpan(guard, s, T, closed, a, b);
  if (open_end)
  {
    std::vector<double> d(s.size());
    for (std::size_t i = 0; i < s.size(); i++)
    {
      d[i] = out.pos[i] - a;
    }
    CmpExtra cut;
    cut.t = b - a;
    cut.eps = -1e-12;
    const auto before =
        guard.Cmp(k10a_415_13, Operand(d), CmpOp::kLt, (b - a) - 1e-12, cut);
    for (std::size_t i = 0; i < s.size(); i++)
    {
      out.mask[i] = out.mask[i] && before[i];
    }
  }
  return out;
}

namespace stageb
{

std::vector<double> Linspace(double lo, double hi, std::size_t num)
{
  std::vector<double> y(num);
  const double step = (num > 1) ? (hi - lo) / static_cast<double>(num - 1) : 0.0;
  for (std::size_t i = 0; i < num; i++)
  {
    y[i] = static_cast<double>(i) * step + lo;
  }
  if (num > 1)
  {
    y[num - 1] = hi;
  }
  return y;
}

std::vector<double> NumpyArange(double lo, double hi, double h)
{
  const double len = std::ceil((hi - lo) / h);
  const std::size_t n = (len > 0.0) ? static_cast<std::size_t>(len) : 0;
  std::vector<double> a(n);
  if (n > 0)
  {
    a[0] = lo;
  }
  if (n > 1)
  {
    a[1] = lo + h;
  }
  const double delta = (n > 1) ? a[1] - a[0] : 0.0;
  for (std::size_t i = 2; i < n; i++)
  {
    a[i] = lo + static_cast<double>(i) * delta;
  }
  return a;
}

double Interp(double x, std::span<const double> xp, std::span<const double> fp)
{
  const std::size_t n = xp.size();
  if (n == 1)
  {
    return fp[0];
  }
  if (std::isnan(x))
  {
    return x;
  }
  if (x < xp[0])
  {
    return fp[0];
  }
  if (x > xp[n - 1])
  {
    return fp[n - 1];
  }
  // the last j with xp[j] <= x (numpy's binary_search_with_guess)
  const std::size_t j =
      static_cast<std::size_t>(std::upper_bound(xp.begin(), xp.end(), x) - xp.begin() - 1);
  if (j == n - 1 || xp[j] == x)
  {
    return fp[j];
  }
  const double slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
  double y = slope * (x - xp[j]) + fp[j];
  if (std::isnan(y))
  {
    y = slope * (x - xp[j + 1]) + fp[j + 1];
    if (std::isnan(y) && fp[j] == fp[j + 1])
    {
      y = fp[j];
    }
  }
  return y;
}

double NumpyClip(double x, double lo, double hi)
{
  const double y = (x < lo) ? lo : x;
  return (hi < y) ? hi : y;
}

namespace
{

// _fine_L_of_arc(La, hL) [10ah:407-420; 10a_i:470-480]: the sums of K's rows, of K and of
// the two moments and the cumsum of pw, each by the one sum rule.
double FineLOfArc(double La, double hL)
{
  const double st = hL / std::sqrt(2.0);
  const double dx = std::min(st, std::max(La, st)) / 64.0;
  const auto x = NumpyArange(-2.0 * st - dx, La + 2.0 * st + dx, dx);
  const auto t = (La > 0) ? NumpyArange(0.0, La + dx / 2, dx) : std::vector<double>{0.0};
  std::vector<double> K(x.size()), row(t.size()), m1(x.size()), m0(x.size()), pw(x.size());
  for (std::size_t i = 0; i < x.size(); i++)
  {
    for (std::size_t j = 0; j < t.size(); j++)
    {
      row[j] = BSplineWeight(std::abs(x[i] - t[j]) / st);
    }
    K[i] = Fsum(row);
  }
  const double Ks = Fsum(K);
  for (std::size_t i = 0; i < x.size(); i++)
  {
    pw[i] = K[i] / Ks;
  }
  const auto o = CumsumCr(pw);
  for (std::size_t i = 0; i < x.size(); i++)
  {
    const double pos = x[i] - x[0];
    m1[i] = pw[i] * pos * (o[i] - 0.5 * pw[i]);
    m0[i] = pw[i] * pos;
  }
  return 12.0 * Fsum(m1) - 6.0 * Fsum(m0);
}

// sub_keys' Gini reading [10ah:479-481; 10a_i:555-557]: o = cumsum(pw) / Pm, L, cen (each
// sum and prefix by the one sum rule).
void SubKeysGini(SubKeyValues &out, std::span<const double> pw, std::span<const double> pos,
                 std::span<const double> qs, double Pm)
{
  std::vector<double> t1(pw.size()), t2(pw.size()), t3(pw.size());
  const auto cs = CumsumCr(pw);
  for (std::size_t i = 0; i < pw.size(); i++)
  {
    t1[i] = pw[i] * pos[i] * (cs[i] / Pm - 0.5 * pw[i] / Pm);
    t2[i] = pw[i] * pos[i];
    t3[i] = pw[i] * qs[i];
  }
  out.L = 12.0 * Fsum(t1) / Pm - 6.0 * Fsum(t2) / Pm;
  out.cen = Fsum(t3) / Pm;
}

// sub_keys' mix and F_mix (PQ17) [10ah:484-486]; L = max(L, 0).
SubKeyValues SubKeysMix(SubKeyValues out, std::span<const double> dens,
                        std::span<const double> neg, std::span<const double> F_d, double sg,
                        double sa)
{
  std::vector<double> Fn;
  for (std::size_t i = 0; i < dens.size(); i++)
  {
    if (-sg * dens[i] > 0)
    {
      Fn.push_back(F_d[i]);
    }
  }
  const double den = std::max(sa, 1e-300);
  out.mix = Fsum(neg) / den;
  out.F_mix = (Fsum(Fn) + out.mix * Fsum(F_d)) / den;
  out.L = std::max(out.L, 0.0);
  return out;
}

// What sub_keys' factor of L reads beyond its density on the grid [10a_i:566-581]: the
// sub's HatSum kf (of w phi at ell_L), the nodes s with |phi|, w, the weights' slope du,
// the chords' factors Fi, Fo, and the grid qm as the density was read (a loop's: mod T).
struct FLInputs
{
  const HatSum &kf;
  std::span<const double> s, aphi, w, du, Fi, Fo, qm;
  double hL, T;
  bool closed;
};

// The Gini form's gradients of L at each grid point [10a_i:567-575]: dL / dpw (dLw) and the
// grid's own term (dLx), from cw = cumsum(pw), cwp = cumsum(pw pos) by the one sum rule.
std::array<std::vector<double>, 2>
GiniGradients(std::span<const double> pw, std::span<const double> pos, double L, double Pm)
{
  const std::size_t m = pw.size();
  std::vector<double> pwpos(m), dLw(m), dLx(m);
  for (std::size_t i = 0; i < m; i++)
  {
    pwpos[i] = pw[i] * pos[i];
  }
  const auto cw = CumsumCr(pw), cwp = CumsumCr(pwpos);
  const double P2 = ScalarSquare(Pm);  // the file's Pm ** 2 (a numpy float64 scalar)
  for (std::size_t i = 0; i < m; i++)
  {
    const double gj =
        pos[i] * cw[i] - cwp[i] + (cwp[m - 1] - cwp[i]) - pos[i] * (Pm - cw[i]);
    dLw[i] = 6.0 * (gj - L * Pm / 3.0) / P2;
    dLx[i] = 6.0 * pw[i] * (2.0 * cw[i] - pw[i] - Pm) / P2;
  }
  return {dLw, dLx};
}

// sub_keys' factor of L [10a_i:566-581] (R19I-R10; FIX ROUND, ERRATA-19I E8): sum |dL /
// dpw| F_d3 (F_d3: _f_hat with 3 x the weights' slope, the plateau's edges) + 2 (|A_a| +
// |A_b|) (the grid's placement through the kernel's own slope). F_cen is not ported (read
// by none).
double SubKeysFL(const FLInputs &in, std::span<const double> pw,
                 std::span<const double> pos, double L, double Pm, double sg)
{
  const std::size_t m = pw.size();
  const auto [dLw, dLx] = GiniGradients(pw, pos, L, Pm);
  std::vector<double> du3(in.du.size());
  for (std::size_t i = 0; i < du3.size(); i++)
  {
    du3[i] = 3.0 * in.du[i];
  }
  const auto F_d3 =
      FHat(in.s, in.aphi, in.w, du3, in.Fi, in.Fo, in.hL, in.closed, in.T, in.qm);
  const auto slope = HatSlope(in.kf, in.qm);
  const auto t = Linspace(0.0, 1.0, m);
  std::vector<double> e(m), Aa(m), Ab(m);
  for (std::size_t i = 0; i < m; i++)
  {
    const double dd = sg * slope[i] * ((pw[i] > 0) ? 1.0 : 0.0);
    e[i] = std::abs(dLw[i]) * F_d3[i];
    Ab[i] = t[i] * (dLw[i] * dd + dLx[i]);
    Aa[i] = (1.0 - t[i]) * dLw[i] * dd - t[i] * dLx[i];
  }
  return Fsum(e) + 2.0 * (std::abs(Fsum(Aa)) + std::abs(Fsum(Ab)));
}

// sub_keys' reading of its density on the grid qs [10a_i:549-581] (sites 10a:384:16,
// 388:7): L (Gini) and cen, mix and F_mix (PQ17), and F_L where Pm > 0 and L > 0.
SubKeyValues SubKeysTail(const Guard &guard, SubKeyValues out, std::span<const double> qs,
                         std::span<const double> dens, std::span<const double> F_d,
                         double a, double b, const FLInputs &fl)
{
  const std::size_t m = qs.size();
  const double sg =
      guard.Cmp(k10a_384_16, out.Th, CmpOp::kGe, 0.0, std::nullopt, 0.0, out.F_Th) ? 1.0
                                                                                   : -1.0;
  std::vector<double> pw(m), pos(m), adens(m), neg(m);
  for (std::size_t i = 0; i < m; i++)
  {
    pw[i] = NumpyMaximum(0.0, sg * dens[i]);
    pos[i] = qs[i] - qs[0];
    adens[i] = std::abs(dens[i]);
    neg[i] = NumpyMaximum(0.0, -sg * dens[i]);
  }
  const double Pm = Fsum(pw), sa = Fsum(adens);
  CmpExtra extra;
  extra.scale = Operand(sa);
  extra.F = Operand(Fsum(F_d));
  out.L = 0.0;
  out.cen = 0.5 * (a + b);
  if (guard.Cmp(k10a_388_7, Operand(Pm), CmpOp::kGt, Operand(0.0), extra)[0])
  {
    SubKeysGini(out, pw, pos, qs, Pm);
  }
  out = SubKeysMix(out, dens, neg, F_d, sg, sa);
  if (Pm > 0 && out.L > 0)
  {
    out.F_L = SubKeysFL(fl, pw, pos, out.L, Pm, sg);
  }
  return out;
}

}  // namespace

SubCluster PublicKey(const WorkSub &sb)
{
  SubCluster k;
  k.a = sb.a;
  k.b = sb.b;
  k.kind = sb.kind;
  k.theta = Degrees(sb.Th);
  k.L = sb.L / kRStatementUm;
  k.mix = sb.mix;
  k.cen = sb.cen;
  k.cmax = sb.cmax;
  k.jnear = sb.jnear;
  k.mnear = sb.mnear;
  k.n_hull = 1;
  k.F_theta = sb.F_Th;
  k.F_mix = sb.F_mix;
  k.F_cmax = sb.F_cmax;
  k.F_L = sb.F_L;
  return k;
}

const ArcLengthTable &ArcLengths()
{
  static const ArcLengthTable table = []
  {
    ArcLengthTable t{};
    // np.geomspace(0.01, 12.0, 60): 10 ** np.linspace(log10 0.01, log10 12, 60), its ends
    // set to 0.01 and 12; then np.r_[0.0, .] x R.
    const auto y = Linspace(std::log10(0.01), std::log10(12.0), kArcTableRows - 1);
    t.LA[0] = 0.0 * kRStatementUm;
    for (std::size_t k = 0; k + 1 < kArcTableRows; k++)
    {
      const double g = (k == 0)                   ? 0.01
                       : (k + 2 == kArcTableRows) ? 12.0
                                                  : std::pow(10.0, y[k]);
      t.LA[k + 1] = g * kRStatementUm;
    }
    for (std::size_t k = 0; k < kArcTableRows; k++)
    {
      t.LR[k] = FineLOfArc(t.LA[k], 0.125 * kRStatementUm);
    }
    return t;
  }();
  return table;
}

// fillet_length [10a_i:494-501] with kpk = 0 (joint_on_arc off): arc_length_of(L); its
// curvature branch (round 19i's L2 test La > 0, R19I-R25) needs kpk > 0 and is not reached.
double FilletLength(double, double L)
{
  return ArcLengthOf(L);
}

// fillet_atoms [10ah:448-457] with kpk = 0: (c - La / 2) + La (k + 0.5) / 16, th / 16 each.
TurningAtoms FilletAtoms(const Guard &guard, double c, double th, double L)
{
  const double La = FilletLength(th, L);
  if (guard.Cmp(k10a_370_7, La, CmpOp::kLe, 1e-6 * kRStatementUm, 0.0,
                1e-6 * kRStatementUm))
  {
    return {{c}, {th}};
  }
  constexpr std::size_t n = 16;
  TurningAtoms out{std::vector<double>(n), std::vector<double>(n, th / n)};
  const double c0 = c - La / 2;
  for (std::size_t k = 0; k < n; k++)
  {
    out.ts[k] = c0 + La * (static_cast<double>(k) + 0.5) / n;
  }
  return out;
}

// sub_keys [10a_i:536-582].
SubKeyValues SubKeys(const Guard &guard, std::span<const double> s, double T, bool closed,
                     std::span<const double> w, std::span<const double> phi,
                     const StatementDefaults &p, double a, double b,
                     std::span<const double> Fi, std::span<const double> Fo)
{
  const std::size_t n = s.size();
  const double ell = p.ell * kRStatementUm, hL = p.ell_L * kRStatementUm;
  std::vector<double> wphi(n), aphi(n), du(n);
  for (std::size_t i = 0; i < n; i++)
  {
    wphi[i] = w[i] * phi[i];
    aphi[i] = std::abs(phi[i]);
    du[i] = (2.0 / ell) * static_cast<double>((w[i] > 0) && (w[i] < 1));
  }
  const HatSum kf(s, wphi, hL, closed, T);
  SubKeyValues out;
  out.Th = Fsum(wphi);
  const double count =
      guard.Count(k10a_382_55, (b - a + ell / 2) / (ell / 64), ell / 64, CountHow::kInt);
  const auto qs = Linspace(a - ell / 4, b + ell / 4,
                           std::max<std::size_t>(17, static_cast<std::size_t>(count) + 1));
  std::vector<double> qm(qs);
  for (auto &q : qm)
  {
    q = closed ? NumpyMod(q, T) : q;
  }
  const auto dens = kf(qm);
  out.F_Th = FLin(w, aphi, Fi, Fo, closed, Operand(du));
  const auto F_d = FHat(s, aphi, w, du, Fi, Fo, hL, closed, T, qm);
  return SubKeysTail(guard, out, qs, dens, F_d, a, b,
                     FLInputs{kf, s, aphi, w, du, Fi, Fo, qm, hL, T, closed});
}

namespace
{

// The member pass's context: the atoms, the constants, ell = ell_C R, gm = g_merge R, the
// band m, and per node 1.0 where it is no vertex atom (numpy's ~isV in a product).
struct PassContext
{
  const Guard &guard;
  const ReadingAtoms &at;
  const StatementDefaults &p;
  double ell, gm, m;
  std::vector<double> notV;
};

// The template deviation of a fillet joined over [a, b] [10ah:721-725]: the plateau weights
// off the vertex atoms, its keys and atoms, and the spare turning of the nodes in span.
double JoinDev(const PassContext &cx, double a, double b)
{
  const auto &at = cx.at;
  auto w = Plateau(at.s, at.T, at.closed, a, b, cx.ell);
  for (std::size_t i = 0; i < w.size(); i++)
  {
    w[i] = w[i] * cx.notV[i];
  }
  const auto k = SubKeys(cx.guard, at.s, at.T, at.closed, w, at.phi, cx.p, a - cx.ell,
                         b + cx.ell, at.Fi, at.Fo);
  auto atoms = FilletAtoms(cx.guard, k.cen, k.Th, k.L);
  const auto mm = InSpan(cx.guard, at.s, at.T, at.closed, a - cx.ell, b + cx.ell);
  for (std::size_t i = 0; i < w.size(); i++)
  {
    if (mm.mask[i])
    {
      atoms.ts.push_back(mm.pos[i]);
      atoms.tt.push_back((1 - w[i]) * at.phi[i]);
    }
  }
  return TemplateDev(cx.guard, at.P, at.s, at.T, at.closed, a - cx.ell, b + cx.ell,
                     atoms.ts, atoms.tt);
}

// The fidelity join of one run's cores [10ah:717-735] (sites 10a:624:19, 624:65, 625:15).
void JoinRun(const PassContext &cx, const ConcRun &r, std::vector<WorkSub> &subs)
{
  const auto &p = cx.p;
  WorkSub cur;
  cur.a = r.cores[0].a;
  cur.b = r.cores[0].b;
  cur.cmax = r.cores[0].cmax;
  cur.jnear = r.jn_in;
  cur.F_cmax = r.F_cores[0];
  for (std::size_t q = 1; q < r.cores.size(); q++)
  {
    const Core &cq = r.cores[q];
    const double dv = JoinDev(cx, cur.a, cq.b);
    const bool near =
        cx.guard.Cmp(k10a_624_19, std::abs(dv - p.dev_max), CmpOp::kLe, cx.m * p.dev_max) ||
        cx.guard.Cmp(k10a_624_65, r.gaps_c[q - 1], CmpOp::kLe, p.c_lo * (1 + cx.m),
                     std::nullopt, 0.0, r.F_gaps[q - 1]);
    if (cx.guard.Cmp(k10a_625_15, dv, CmpOp::kLe, p.dev_max))
    {
      cur.b = cq.b;
      cur.cmax = std::max(cur.cmax, cq.cmax);
      cur.jnear = cur.jnear || near;
      cur.F_cmax = std::max(cur.F_cmax, r.F_cores[q]);
      continue;
    }
    cur.jnear = cur.jnear || near;
    subs.push_back(cur);
    cur = WorkSub{};
    cur.a = cq.a;
    cur.b = cq.b;
    cur.cmax = cq.cmax;
    cur.jnear = near;
    cur.F_cmax = r.F_cores[q];
  }
  cur.jnear = cur.jnear || r.jn_out;
  subs.push_back(cur);
}

// The sub-clusters [10ah:716-737]: each run's fidelity-joined fillets, then a vertex per
// group, sorted by a with a fillet first at a tie (site 10a:635:4).
std::vector<WorkSub> SubClusters(const PassContext &cx)
{
  std::vector<WorkSub> subs;
  for (const auto &r : cx.at.runs)
  {
    JoinRun(cx, r, subs);
  }
  for (const auto &gr : cx.at.groups)
  {
    WorkSub v;
    v.a = gr.a;
    v.b = gr.b;
    v.cmax = std::numeric_limits<double>::infinity();
    v.kind = 'V';
    v.idx = gr.idx;
    subs.push_back(std::move(v));
  }
  std::vector<double> keys(subs.size());
  for (std::size_t i = 0; i < subs.size(); i++)
  {
    keys[i] = subs[i].a;
  }
  const auto order =
      cx.guard.SortBy(k10a_635_4, keys, [&subs](std::size_t i, std::size_t j)
                      { return (subs[i].kind != 'F') < (subs[j].kind != 'F'); });
  std::vector<WorkSub> out;
  out.reserve(subs.size());
  for (const auto i : order)
  {
    out.push_back(std::move(subs[i]));
  }
  return out;
}

// A sub's keys from its weights w [10ah:756-760, 869-872]: sub_keys on [a - ell, b + ell].
void ReKey(const PassContext &cx, WorkSub &sb)
{
  const auto &at = cx.at;
  const auto k = SubKeys(cx.guard, at.s, at.T, at.closed, sb.w, at.phi, cx.p, sb.a - cx.ell,
                         sb.b + cx.ell, at.Fi, at.Fo);
  sb.Th = k.Th;
  sb.L = k.L;
  sb.mix = k.mix;
  sb.cen = k.cen;
  sb.strength = std::abs(k.Th);
  sb.F_Th = k.F_Th;
  sb.F_mix = k.F_mix;
  sb.F_L = k.F_L;
}

// The shares and the keys [10ah:752-760]: np.where(anyh, ih, w), / np.maximum(1, wtot) (the
// subs' weights summed in their order), then sub_keys on [a - ell, b + ell] per sub.
void ShareWeights(const PassContext &cx, std::vector<WorkSub> &subs,
                  const std::vector<std::vector<std::uint8_t>> &IH,
                  std::span<const std::uint8_t> anyh)
{
  const auto &at = cx.at;
  const std::size_t n = at.s.size();
  std::vector<double> wtot(n), w(subs.size());
  for (std::size_t k = 0; k < subs.size(); k++)
  {
    for (std::size_t i = 0; i < n; i++)
    {
      subs[k].w[i] = anyh[i] ? static_cast<double>(IH[k][i]) : subs[k].w[i];
    }
  }
  for (std::size_t i = 0; i < n; i++)
  {
    for (std::size_t k = 0; k < subs.size(); k++)
    {
      w[k] = subs[k].w[i];
    }
    wtot[i] = Fsum(w);  // by the one sum rule (10a_i:891)
  }
  for (auto &sb : subs)
  {
    for (std::size_t i = 0; i < n; i++)
    {
      sb.w[i] = sb.w[i] / NumpyMaximum(1.0, wtot[i]);
    }
    ReKey(cx, sb);
  }
}

// The weights and keys [10ah:740-760]: a vertex owns its atoms (weight 1); a fillet r6's
// plateau on the nodes that are no vertex atoms; a node inside a hull belongs to that hull
// alone; other nodes are shared in proportion (/ max(1, the total)).
void WeighSubs(const PassContext &cx, std::vector<WorkSub> &subs)
{
  const auto &at = cx.at;
  const std::size_t n = at.s.size();
  std::vector<std::vector<std::uint8_t>> IH;
  std::vector<std::uint8_t> anyh(n, 0);
  for (auto &sb : subs)
  {
    std::vector<std::uint8_t> ih(n, 0);
    if (sb.kind == 'V')
    {
      sb.w.assign(n, 0.0);
      for (const auto i : sb.idx)
      {
        sb.w[i] = 1.0;
      }
      for (std::size_t i = 0; i < n; i++)
      {
        ih[i] = sb.w[i] > 0;
      }
    }
    else
    {
      sb.w = Plateau(at.s, at.T, at.closed, sb.a, sb.b, cx.ell);
      const auto span = InSpan(cx.guard, at.s, at.T, at.closed, sb.a, sb.b);
      for (std::size_t i = 0; i < n; i++)
      {
        sb.w[i] = sb.w[i] * cx.notV[i];
        ih[i] = span.mask[i] && !at.isV[i];
      }
    }
    for (std::size_t i = 0; i < n; i++)
    {
      anyh[i] = anyh[i] || ih[i];
    }
    IH.push_back(std::move(ih));
  }
  ShareWeights(cx, subs, IH, anyh);
}

double Radians(double x)
{
  return x * (std::numbers::pi / 180.0);
}

// strong(x) and reach(x, y) [10ah:764-772]: a STRONG sub-cluster (a vertex, or |Theta| >=
// Theta_merge: site 10a:663:35 with F_Th) reaches g_strong R, two weak ones g_merge R.
bool Strong(const PassContext &cx, const WorkSub &x)
{
  return x.kind == 'V' ||
         cx.guard.Cmp(k10a_663_35, x.strength, CmpOp::kGe, Radians(cx.p.Theta_merge),
                      std::nullopt, 0.0, x.F_Th);
}

double Reach(const PassContext &cx, const WorkSub &x, const WorkSub &y)
{
  return (Strong(cx, x) || Strong(cx, y)) ? cx.p.g_strong * kRStatementUm : cx.gm;
}

// any pair x of X, y of Y with (y.a + shift) - x.b below their reach (Python's any(): it
// stops at the first).
bool AnyAcross(const PassContext &cx, SiteRef site, const std::vector<WorkSub> &X,
               const std::vector<WorkSub> &Y, double shift)
{
  for (const auto &x : X)
  {
    for (const auto &y : Y)
    {
      if (cx.guard.Cmp(site, y.a + shift - x.b, CmpOp::kLt, Reach(cx, x, y)))
      {
        return true;
      }
    }
  }
  return false;
}

// The last member taken round the loop's start [10ah:684-686, 703-706]: its subs moved by
// -T.
void WrapLast(std::vector<std::vector<WorkSub>> &comps, double T)
{
  auto last = std::move(comps.back());
  comps.pop_back();
  for (auto &sb : last)
  {
    sb.a = sb.a - T;
    sb.b = sb.b - T;
    sb.cen = sb.cen - T;
  }
  for (auto &sb : comps.front())
  {
    last.push_back(std::move(sb));
  }
  comps.front() = std::move(last);
}

// The COMPOUND pass [10ah:778-788] (sites 10a:678:25, 682:41): a sub joins the member being
// built when its gap to ANY sub already in it is below that pair's reach.
std::vector<std::vector<WorkSub>> Compound(const PassContext &cx, std::vector<WorkSub> subs)
{
  std::vector<std::vector<WorkSub>> comps;
  for (auto &sb : subs)
  {
    bool join = false;
    for (std::size_t k = 0; !comps.empty() && k < comps.back().size() && !join; k++)
    {
      const auto &x = comps.back()[k];
      join = cx.guard.Cmp(k10a_678_25, sb.a - x.b, CmpOp::kLt, Reach(cx, x, sb));
    }
    if (!join)
    {
      comps.emplace_back();
    }
    comps.back().push_back(std::move(sb));
  }
  if (cx.at.closed && comps.size() > 1 &&
      AnyAcross(cx, k10a_682_41, comps.back(), comps.front(), cx.at.T))
  {
    WrapLast(comps, cx.at.T);
  }
  return comps;
}

// THE CLOSING RULE [10ah:795-809] (site 10a:696:48): two neighbouring members are one
// while any pair across their boundary (the loop's wrap included) is within its reach.
int Closing(const PassContext &cx, std::vector<std::vector<WorkSub>> &comps)
{
  int n_closing = 0;
  while (cx.p.closing && comps.size() > 1)
  {
    const std::size_t nbd = cx.at.closed ? comps.size() : comps.size() - 1;
    std::optional<std::size_t> hit;
    for (std::size_t k = 0; k < nbd && !hit; k++)
    {
      const double shift = (k == comps.size() - 1) ? cx.at.T : 0.0;
      if (AnyAcross(cx, k10a_696_48, comps[k], comps[(k + 1) % comps.size()], shift))
      {
        hit = k;
      }
    }
    if (!hit)
    {
      break;
    }
    n_closing++;
    if (*hit == comps.size() - 1)
    {
      WrapLast(comps, cx.at.T);
      continue;
    }
    for (auto &sb : comps[*hit + 1])
    {
      comps[*hit].push_back(std::move(sb));
    }
    comps.erase(comps.begin() + static_cast<std::ptrdiff_t>(*hit + 1));
  }
  return n_closing;
}

// _loop_comp's crossed boundaries [10a_i:605-614]: every pair x = gr[o[i]] -> y = gr[o[j]]
// forward from x (the gap y.a - x.b the forward way on the circular order) below its reach
// crosses the boundaries after o[i] .. o[j - 1]; every pair read (the site's record).
std::vector<std::uint8_t> LoopCrossings(const PassContext &cx,
                                        const std::vector<WorkSub> &gr,
                                        std::span<const double> A,
                                        std::span<const std::size_t> o)
{
  const std::size_t n = gr.size();
  std::vector<std::uint8_t> cross(n, 0);
  for (std::size_t i = 0; i < n; i++)
  {
    const WorkSub &x = gr[o[i]];
    for (std::size_t d = 1; d < n; d++)
    {
      const std::size_t j = (i + d) % n;
      const WorkSub &y = gr[o[j]];
      const double g = A[o[j]] + ((j <= i) ? cx.at.T : 0.0) - (A[o[i]] + (x.b - x.a));
      if (cx.guard.Cmp(k10a_W_1, g, CmpOp::kLt, Reach(cx, x, y)))
      {
        for (std::size_t k = i; k < i + d; k++)
        {
          cross[k % n] = 1;
        }
      }
    }
  }
  return cross;
}

// _loop_comp's answer [10a_i:615-627]: the ring (every boundary crossed: gr kept) or the
// arc beginning after the first boundary left uncrossed, each sub re-based by q = round((A
// - (T past the walk's origin) - a) / T) whole periods (Python's round: half to even).
bool LoopRebase(std::vector<WorkSub> &gr, std::span<const double> A,
                std::span<const std::size_t> o, std::span<const std::uint8_t> cross,
                double T)
{
  const std::size_t n = gr.size();
  const auto first = std::find(cross.begin(), cross.end(), 0);
  if (first == cross.end())
  {
    return true;
  }
  const std::size_t k0 = (static_cast<std::size_t>(first - cross.begin()) + 1) % n;
  std::vector<WorkSub> out;
  out.reserve(n);
  for (std::size_t m = 0; m < n; m++)
  {
    const std::size_t i = (k0 + m) % n;
    WorkSub x = std::move(gr[o[i]]);
    const double q = std::nearbyint((A[o[i]] - ((k0 > 0 && i >= k0) ? T : 0.0) - x.a) / T);
    if (q != 0.0)
    {
      x.a = x.a + q * T;
      x.b = x.b + q * T;
      x.cen = x.cen + q * T;
    }
    out.push_back(std::move(x));
  }
  gr = std::move(out);
  return false;
}

// _loop_comp [10a_i:596-627] (W, R19I-R8; site 10a:W:1): one component of a loop read
// periodically, its subs in circular order (by a mod T, then length). The boundary after
// each sub is crossed when some pair x -> y, forward from x, has its gap below reach(x, y);
// no boundary left uncrossed: THE RING (true; gr as it was); one left: the arc beginning
// after it, its subs re-based by whole periods to run in walk order from there.
bool LoopComp(const PassContext &cx, std::vector<WorkSub> &gr)
{
  const std::size_t n = gr.size();
  const double T = cx.at.T;
  std::vector<double> A(n);
  std::vector<std::size_t> o(n);
  for (std::size_t i = 0; i < n; i++)
  {
    A[i] = NumpyMod(gr[i].a, T);
    o[i] = i;
  }
  std::stable_sort(
      o.begin(), o.end(), [&](std::size_t i, std::size_t j)
      { return std::pair(A[i], gr[i].b - gr[i].a) < std::pair(A[j], gr[j].b - gr[j].a); });
  const std::vector<std::uint8_t> cross = LoopCrossings(cx, gr, A, o);
  return LoopRebase(gr, A, o, cross, T);
}

// merge_near(x, y, g) [10ah:819-822] (sites 10a:719:16, 719:44, 720:44): a gap within +-25
// % of the pair's reach, or two fillets inside 1.25 g_strong whose stronger one turns
// within
// +-25 % of Theta_merge.
bool MergeNear(const PassContext &cx, const WorkSub &x, const WorkSub &y, double g)
{
  const double rch = Reach(cx, x, y), tm = Radians(cx.p.Theta_merge);
  if (cx.guard.Cmp(k10a_719_16, std::abs(g - rch), CmpOp::kLe, cx.m * rch))
  {
    return true;
  }
  if (!cx.guard.Cmp(k10a_719_44, g, CmpOp::kLt,
                    cx.p.g_strong * kRStatementUm * (1 + cx.m)) ||
      x.kind == 'V' || y.kind == 'V')
  {
    return false;
  }
  const std::array<double, 2> sv{x.strength, y.strength}, Fv{x.F_Th, y.F_Th};
  return cx.guard.Cmp(k10a_720_44, std::abs(std::max(x.strength, y.strength) - tm),
                      CmpOp::kLe, cx.m * tm, std::nullopt, 0.0,
                      FAtMax(cx.guard, GuardKind::kA, sv, Fv));
}

// A pair of subs and its gap, for the S-MERGE band.
struct SubPair
{
  const WorkSub *x, *y;
  double g;
};

// the pairs across boundary j [10ah:825-826]: (x, y, y.a + (T at the wrap) - x.b).
void AcrossPairs(const PassContext &cx, const std::vector<std::vector<WorkSub>> &comps,
                 std::size_t j, std::vector<SubPair> &out)
{
  const std::size_t nc = comps.size();
  const double shift = (cx.at.closed && j == nc - 1) ? cx.at.T : 0.0;
  for (const auto &x : comps[j])
  {
    for (const auto &y : comps[(j + 1) % nc])
    {
      out.push_back({&x, &y, y.a + shift - x.b});
    }
  }
}

// THE S-MERGE BAND [10ah:810-831]: every pair of subs inside a member and every pair across
// its boundaries to its neighbours; each sub of the member carries the answer.
void MergeBand(const PassContext &cx, std::vector<std::vector<WorkSub>> &comps)
{
  const std::size_t nc = comps.size();
  const std::size_t nbd = (nc > 0 ? nc - 1 : 0) + ((cx.at.closed && nc > 1) ? 1 : 0);
  std::vector<std::uint8_t> mn(nc, 0);
  for (std::size_t k = 0; k < nc; k++)
  {
    const auto &gr = comps[k];
    std::vector<SubPair> pairs;
    for (std::size_t i = 0; i < gr.size(); i++)
    {
      for (std::size_t j = i + 1; j < gr.size(); j++)
      {
        pairs.push_back({&gr[i], &gr[j], gr[j].a - gr[i].b});
      }
    }
    for (std::size_t i = 0; cx.at.closed && nc == 1 && i < gr.size(); i++)
    {
      for (std::size_t j = i + 1; j < gr.size(); j++)
      {
        // W [10a_i:969-970]: one component on a loop read the other way round too
        pairs.push_back({&gr[j], &gr[i], gr[i].a + cx.at.T - gr[j].b});
      }
    }
    for (std::size_t j = 0; j < nbd; j++)
    {
      if (j == k || (j + 1) % std::max<std::size_t>(nc, 1) == k)
      {
        AcrossPairs(cx, comps, j, pairs);
      }
    }
    for (std::size_t q = 0; q < pairs.size() && !mn[k]; q++)
    {
      mn[k] = MergeNear(cx, *pairs[q].x, *pairs[q].y, pairs[q].g);
    }
  }
  for (std::size_t k = 0; k < nc; k++)
  {
    for (auto &sb : comps[k])
    {
      sb.mnear = mn[k];
    }
  }
}

// all_loop [10a_i:975-976] (site 10a:731:20): a loop read whole by one run, or THE RING
// (W), or one member whose hull + 2 ell reaches T - g_merge R.
bool AllLoop(const PassContext &cx, const std::vector<std::vector<WorkSub>> &comps,
             bool ring)
{
  if (!cx.at.closed)
  {
    return false;
  }
  if (ring)
  {
    return true;
  }
  for (const auto &r : cx.at.runs)
  {
    if (r.full)
    {
      return true;
    }
  }
  return comps.size() == 1 && !comps[0].empty() &&
         cx.guard.Cmp(k10a_731_20, HullB(comps[0]) - HullA(comps[0]) + 2 * cx.ell,
                      CmpOp::kGe, cx.at.T - cx.gm);
}

// THE OWNED EXTENTS [10ah:837-850] (sites 10a:742:12, 743:11): hull +- ell, cut in
// proportion at a gap shorter than the two margins (the member before it then has an open
// end); an open chain's extents clipped to [0, T].
void OwnedExtents(const PassContext &cx, MemberPassResult &out)
{
  const auto &comps = out.comps;
  const std::size_t nc = comps.size();
  const double T = cx.at.T, mg = cx.ell;
  out.ext.clear();
  for (const auto &gr : comps)
  {
    out.ext.push_back({HullA(gr) - mg, HullB(gr) + mg});
  }
  if (out.ring)
  {
    out.ext[0][1] = out.ext[0][0] + T;  // W [10a_i:982-983]: the ring owns the whole loop
  }
  out.open_end.assign(nc, 0);
  for (std::size_t k = 0; nc >= 2 && k < nc - (cx.at.closed ? 0 : 1); k++)
  {
    const std::size_t k2 = (k + 1) % nc;
    const double g0 = HullA(comps[k2]) - HullB(comps[k]);
    const double g = cx.at.closed ? cx.guard.Mod(k10a_742_12, g0, T) : g0;
    if (cx.guard.Cmp(k10a_743_11, g, CmpOp::kLt, mg + mg))
    {
      out.ext[k][1] = HullB(comps[k]) + g * mg / (mg + mg);
      out.ext[k2][0] = HullA(comps[k2]) - g * mg / (mg + mg);
      out.open_end[k] = 1;
    }
  }
  for (auto &e : out.ext)
  {
    e = cx.at.closed ? e : std::array<double, 2>{std::max(0.0, e[0]), std::min(T, e[1])};
  }
}

// THE CELLS AND THE KEYS ON THE OWNED CELLS [10ah:857-874]: the cells (wl, wr); per member
// the fraction f of each node's cell it owns and its piece's centre; a sub whose weights
// that fraction cuts is keyed again on w f; wsum = min(the members' weights, 1).
void CutKeys(const PassContext &cx, MemberPassResult &out)
{
  const auto &at = cx.at;
  const std::size_t n = at.s.size();
  const auto cg = CellGroups(cx.guard, at.s, at.T, at.closed, at.gV, at.PhiV, at.phi, cx.p,
                             at.FPhiV, at.Fi, at.Fo);
  out.cw = NodeCells(cx.guard, at.s, at.c, at.T, at.closed, at.isV, cg.groups, cg.hulls,
                     cx.p.ell_S * kRStatementUm);
  std::vector<double> wsum2(n, 0.0);
  for (std::size_t k = 0; k < out.comps.size(); k++)
  {
    const auto &e = out.ext[k];
    const auto om = Owned(cx.guard, at.s, at.T, at.closed, e[0], e[1], out.open_end[k]);
    out.fr.push_back(
        CellFrac(cx.guard, at.s, out.cw, at.T, at.closed, e[0], e[1], om.mask));
    const auto &f = out.fr.back().f;
    for (auto &sb : out.comps[k])
    {
      std::vector<double> w2(n);
      bool cut = false;
      for (std::size_t i = 0; i < n; i++)
      {
        w2[i] = sb.w[i] * f[i];
        cut = cut || (w2[i] != sb.w[i]);
      }
      if (cut)
      {
        sb.w = std::move(w2);
        ReKey(cx, sb);
      }
      for (std::size_t i = 0; i < n; i++)
      {
        wsum2[i] = wsum2[i] + sb.w[i];
      }
    }
  }
  out.wsum.resize(n);
  for (std::size_t i = 0; i < n; i++)
  {
    out.wsum[i] = NumpyMinimum(wsum2[i], 1.0);
  }
}

}  // namespace

double HullA(const std::vector<WorkSub> &gr)
{
  double a = gr.front().a;
  for (const auto &x : gr)
  {
    a = (x.a < a) ? x.a : a;
  }
  return a;
}

double HullB(const std::vector<WorkSub> &gr)
{
  double b = gr.front().b;
  for (const auto &x : gr)
  {
    b = (x.b > b) ? x.b : b;
  }
  return b;
}

MemberPassResult MemberPass(const Guard &guard, const ReadingAtoms &atoms,
                            const StatementDefaults &p)
{
  const double R = kRStatementUm;
  PassContext cx{guard,
                 atoms,
                 p,
                 p.ell * R,
                 p.g_merge * R,
                 p.band,
                 std::vector<double>(atoms.s.size())};
  for (std::size_t i = 0; i < atoms.s.size(); i++)
  {
    cx.notV[i] = atoms.isV[i] ? 0.0 : 1.0;
  }
  MemberPassResult out;
  auto subs = SubClusters(cx);
  WeighSubs(cx, subs);
  out.comps = Compound(cx, std::move(subs));
  out.n_closing = Closing(cx, out.comps);
  // W [10a_i:948-950]: one component on a loop is the ring or one arc, read periodically
  out.ring = cx.at.closed && out.comps.size() == 1 && out.comps[0].size() > 1 &&
             LoopComp(cx, out.comps[0]);
  MergeBand(cx, out.comps);
  out.all_loop = AllLoop(cx, out.comps, out.ring);
  OwnedExtents(cx, out);
  CutKeys(cx, out);
  return out;
}

}  // namespace stageb

// arc_length_of(L) [10ah:426-431]: np.interp(L, _LR, _LA) above L0 = _LR[0], else 0.
double ArcLengthOf(double L_um)
{
  const auto &t = stageb::ArcLengths();
  return (L_um > t.LR[0]) ? stageb::Interp(L_um, t.LR, t.LA) : 0.0;
}

std::optional<double> FArcLength(const Guard &guard, double L_um, std::optional<double> F_L)
{
  if (!F_L)
  {
    return std::nullopt;
  }
  const auto &t = stageb::ArcLengths();
  const double e = guard.gL() * *F_L;
  if (L_um + e <= t.LR[0])
  {
    return 0.0;
  }
  const auto at = [&](double x)  // int(np.clip(np.searchsorted(_LR, x), 1, len(_LR) - 1))
  {
    const auto i = std::lower_bound(t.LR.begin(), t.LR.end(), x) - t.LR.begin();
    return std::clamp<std::ptrdiff_t>(i, 1, std::ssize(t.LR) - 1);
  };
  double slope = 0.0;  // max(...) of the segments' |slopes|: Python's, the first largest
  const auto k0 = at(L_um - e), k1 = at(L_um + e);
  for (auto k = k0; k <= k1; k++)
  {
    const double v = std::abs((t.LA[k] - t.LA[k - 1]) / (t.LR[k] - t.LR[k - 1]));
    slope = (k == k0 || v > slope) ? v : slope;
  }
  return slope * *F_L;
}

}  // namespace palace::identv2
