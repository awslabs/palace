// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B from the shared tip on): the members'
// keys, templates and windows, the reasons, the context, the loop window and StageB
// [10ah:105-133, 776-949; r6h:306-315].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <set>
#include <string>
#include "models/identificationv2sites.hpp"
#include "models/identificationv2stageb.hpp"

namespace palace::identv2
{

using namespace sites_statement;

// _near [r6_i:310-321]; O180 (R19I-R6): the S-THMAX band open at its 180-deg edge.
std::vector<std::string> Near(const Guard &guard, double L, double theta, double mix,
                              std::optional<double> F_th, std::optional<double> F_mix,
                              const StatementDefaults &p)
{
  const double m = p.band;
  std::vector<std::string> out;
  if (guard.Cmp(kr6_304_7, std::abs(L - p.L_max), CmpOp::kLe, m * p.L_max))
  {
    out.push_back("S-LMAX");
  }
  if (guard.Cmp(kr6_306_O1, std::abs(theta), CmpOp::kGt, p.Theta_max - 20.0, std::nullopt,
                0.0, F_th) &&
      guard.Cmp(kr6_306_O2, std::abs(theta), CmpOp::kLe, p.Theta_max + 20.0, std::nullopt,
                0.0, F_th))
  {
    out.push_back("S-THMAX");
  }
  if (guard.Cmp(kr6_308_7, std::abs(mix - p.mix_max), CmpOp::kLe, 0.1, std::nullopt, 0.0,
                F_mix))
  {
    out.push_back("S-MIX");
  }
  return out;
}

namespace
{

// The polyline at q [10ah:113-120]: np.interp of x and y on the arclengths (a loop: its
// closed polyline unrolled once each way).
std::array<std::vector<double>, 2> PolylineAt(std::span<const double> P,
                                              std::span<const double> s, double T,
                                              bool closed, std::span<const double> q)
{
  const std::size_t n = s.size();
  std::vector<double> xs, fx, fy;
  for (int j = (closed ? -1 : 0); j <= (closed ? 1 : 0); j++)
  {
    for (std::size_t i = (closed && j >= 0) ? 1 : 0; i <= (closed ? n : n - 1); i++)
    {
      const double si = (i == n) ? s[0] + T : s[i];
      xs.push_back(j == 0 ? si : (j < 0 ? si - T : si + T));
      fx.push_back(P[2 * (i % n)]);
      fy.push_back(P[2 * (i % n) + 1]);
    }
  }
  std::array<std::vector<double>, 2> X{std::vector<double>(q.size()),
                                       std::vector<double>(q.size())};
  for (std::size_t k = 0; k < q.size(); k++)
  {
    X[0][k] = stageb::Interp(q[k], xs, fx);
    X[1][k] = stageb::Interp(q[k], xs, fy);
  }
  return X;
}

// np.interp of both coordinates of a curve given at xs, at q.
std::array<std::vector<double>, 2> CurveAt(const std::array<std::vector<double>, 2> &Y,
                                           std::span<const double> xs,
                                           std::span<const double> q)
{
  std::array<std::vector<double>, 2> out{std::vector<double>(q.size()),
                                         std::vector<double>(q.size())};
  for (std::size_t k = 0; k < q.size(); k++)
  {
    out[0][k] = stageb::Interp(q[k], xs, Y[0]);
    out[1][k] = stageb::Interp(q[k], xs, Y[1]);
  }
  return out;
}

// The curve of turning atoms (ts, tt) at q [10ah:121-129]: from (0, 0) at the first break,
// each piece between breaks (q and the atoms inside (a, b)) straight at the heading of the
// atoms at or before its start (cumsum of tt in the stable order of ts: tied atoms in
// storage order, round 19i's e; each prefix and each column's prefix by the one sum rule,
// 10a_i:131, 135).
std::array<std::vector<double>, 2> AtomCurveAt(std::span<const double> ts,
                                               std::span<const double> tt, double a,
                                               double b, std::span<const double> q)
{
  std::vector<double> brk(q.begin(), q.end()), tso(ts.begin(), ts.end()), tto;
  for (const double t : ts)
  {
    if (t > a && t < b)
    {
      brk.push_back(t);
    }
  }
  std::sort(brk.begin(), brk.end());
  brk.erase(std::unique(brk.begin(), brk.end()), brk.end());
  std::vector<std::size_t> o(ts.size());
  std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(),
                   [&ts](std::size_t i, std::size_t j) { return ts[i] < ts[j]; });
  for (const auto i : o)
  {
    tto.push_back(tt[i]);
  }
  const auto cs = CumsumCr(tto);
  std::sort(tso.begin(), tso.end());
  std::vector<double> dx, dy;
  for (std::size_t j = 0; j + 1 < brk.size(); j++)
  {
    const auto k = std::upper_bound(tso.begin(), tso.end(), brk[j]) - tso.begin();
    const double head = (k > 0) ? cs[static_cast<std::size_t>(k - 1)] : 0.0;
    const double d = brk[j + 1] - brk[j];
    dx.push_back(d * std::cos(head));
    dy.push_back(d * std::sin(head));
  }
  std::array<std::vector<double>, 2> Y{std::vector<double>{0.0}, std::vector<double>{0.0}};
  for (int c = 0; c < 2; c++)
  {
    const auto col = CumsumCr(c == 0 ? dx : dy);
    Y[c].insert(Y[c].end(), col.begin(), col.end());
  }
  return CurveAt(Y, brk, q);
}

// The largest distance between X and Y after the least-squares proper rigid fit of Y to X
// [10ah:130-133; 10a_i:137-142, form (l)]: the means, H = (Y - my)^T (X - mx) (each by the
// one sum rule), the rotation by th = atan2(H01 - H10, H00 + H11) as cos th, sin th (H = 0
// reads the identity).
double RigidFitDev(const std::array<std::vector<double>, 2> &X,
                   const std::array<std::vector<double>, 2> &Y)
{
  const std::size_t m = X[0].size();
  const double mx0 = MeanCr(X[0]), mx1 = MeanCr(X[1]), my0 = MeanCr(Y[0]),
               my1 = MeanCr(Y[1]);
  std::vector<double> h00(m), h01(m), h10(m), h11(m);
  for (std::size_t i = 0; i < m; i++)
  {
    const double y0 = Y[0][i] - my0, y1 = Y[1][i] - my1;
    const double x0 = X[0][i] - mx0, x1 = X[1][i] - mx1;
    h00[i] = y0 * x0;
    h01[i] = y0 * x1;
    h10[i] = y1 * x0;
    h11[i] = y1 * x1;
  }
  const double th = std::atan2(Fsum(h01) - Fsum(h10), Fsum(h00) + Fsum(h11));
  const double c = std::cos(th), s = std::sin(th);
  double dev = 0.0;
  for (std::size_t i = 0; i < m; i++)
  {
    const double y0 = Y[0][i] - my0, y1 = Y[1][i] - my1;
    const double e0 = (c * y0 - s * y1) + mx0 - X[0][i];
    const double e1 = (s * y0 + c * y1) + mx1 - X[1][i];
    dev = std::max(dev, std::sqrt(e0 * e0 + e1 * e1));
  }
  return dev;
}

// A member's template [10ah:508-542]: its atoms ts, tt, the arm curvatures kap (rad per um)
// and dev (R).
struct MemberTemplateValues
{
  std::vector<double> ts, tt, kap;
  double dev = 0.0;
};

// The turning no sub takes, per owned node (frac - sum of the subs' w) phi at its position
// (a whole cell: the node; a cut cell: its piece's centre) [10ah:524-530] (sites
// 10a:437:13, 439:25; Ffrac = PQ19).
void SpareTurning(const Guard &guard, std::span<const double> phi,
                  const std::vector<stageb::WorkSub> &subs, const SpanMask &own,
                  const CellFraction &fr, std::span<const double> Ffrac,
                  std::vector<double> &res_t, std::vector<double> &res_s)
{
  const std::size_t n = phi.size();
  CmpExtra ex;
  ex.F = Operand(Ffrac);
  const auto mk = guard.Cmp(k10a_437_13, Operand(fr.f), CmpOp::kGt, Operand(0.0), ex);
  const auto whole = guard.Cmp(k10a_439_25, Operand(fr.f), CmpOp::kGe, Operand(1.0), ex);
  std::vector<double> w(subs.size());
  for (std::size_t i = 0; i < n; i++)
  {
    for (std::size_t k = 0; k < subs.size(); k++)
    {
      w[k] = subs[k].w[i];
    }
    const double sw = Fsum(w);  // the subs' weights by the one sum rule (10a_i:655)
    if (mk[i])
    {
      res_t.push_back((fr.f[i] - sw) * phi[i]);
      res_s.push_back(whole[i] ? own.pos[i] : fr.cen[i]);
    }
  }
}

// The pieces of [A, B] between the fillets' spans [10ah:531-532] (sites 10a:440:61,
// 440:61b, 441:70).
std::vector<std::array<double, 2>>
TemplatePieces(const Guard &guard, std::span<const std::array<double, 2>> spans, double A,
               double B)
{
  std::vector<double> cuts{A, B};
  for (const auto &sp : spans)
  {
    for (const double x : sp)
    {
      if (guard.Cmp(k10a_440_61, A, CmpOp::kLt, x) &&
          guard.Cmp(k10a_440_61b, x, CmpOp::kLt, B))
      {
        cuts.push_back(x);
      }
    }
  }
  std::sort(cuts.begin(), cuts.end());
  std::vector<std::array<double, 2>> pieces;
  for (std::size_t k = 0; k + 1 < cuts.size(); k++)
  {
    if (guard.Cmp(k10a_441_70, cuts[k + 1], CmpOp::kGt, cuts[k] + 1e-9, cuts[k], 1e-9))
    {
      pieces.push_back({cuts[k], cuts[k + 1]});
    }
  }
  return pieces;
}

// The spare turning of one piece [lo, hi) spread uniformly as max(2, ceil(len / (R / 8)))
// atoms ([10a_i:664-671]; sites 10a:444:62 (once, first, as the 19i file writes it),
// 444:15, 444:39, 446:24); returns the piece's turning.
double SpreadPiece(const Guard &guard, std::span<const double> res_t,
                   std::span<const double> res_s, double lo, double hi, double B,
                   MemberTemplateValues &out)
{
  const double e62 = guard.Cmp(k10a_444_62, hi, CmpOp::kGe, B) ? 1e-12 : 0.0;
  CmpExtra lx, hx;
  lx.t = lo;
  lx.eps = -1e-12;
  const auto m0 =
      guard.Cmp(k10a_444_15, Operand(res_s), CmpOp::kGe, Operand(lo - 1e-12), lx);
  hx.t = hi;
  hx.eps = e62;
  const auto m1 = guard.Cmp(k10a_444_39, Operand(res_s), CmpOp::kLt, Operand(hi + e62), hx);
  std::vector<double> sel;
  for (std::size_t i = 0; i < res_s.size(); i++)
  {
    if (m0[i] && m1[i])
    {
      sel.push_back(res_t[i]);
    }
  }
  const double tot = Fsum(sel), h8 = kRStatementUm / 8;
  const double c = guard.Count(k10a_446_24, (hi - lo) / h8, h8, CountHow::kCeil);
  const std::size_t nn = std::max<std::size_t>(2, static_cast<std::size_t>(c));
  for (std::size_t k = 0; k < nn; k++)
  {
    out.ts.push_back(lo +
                     (hi - lo) * (static_cast<double>(k) + 0.5) / static_cast<double>(nn));
    out.tt.push_back(tot / static_cast<double>(nn));
  }
  return tot;
}

// member_template(P, s, T, closed, phi, wsum, subs, A, B, open_end, frac, pcen, Ffrac)
// [10ah:508-542] (frac given: the cell rule): each sub's fillet / vertex atoms at its
// centroid, then the spare turning spread over the pieces between the fillets' spans.
MemberTemplateValues MemberTemplate(const Guard &guard, const ReadingAtoms &at,
                                    const std::vector<stageb::WorkSub> &subs, double A,
                                    double B, bool open_end, const CellFraction &fr,
                                    std::span<const double> Ffrac)
{
  MemberTemplateValues out;
  std::vector<std::array<double, 2>> spans;
  for (const auto &sb : subs)
  {
    const auto atoms = stageb::FilletAtoms(guard, sb.cen, sb.Th, sb.L);
    out.ts.insert(out.ts.end(), atoms.ts.begin(), atoms.ts.end());
    out.tt.insert(out.tt.end(), atoms.tt.begin(), atoms.tt.end());
    const double La = stageb::FilletLength(sb.Th, sb.L);
    spans.push_back({sb.cen - La / 2, sb.cen + La / 2});
  }
  const auto own = Owned(guard, at.s, at.T, at.closed, A, B, open_end);
  std::vector<double> res_t, res_s;
  SpareTurning(guard, at.phi, subs, own, fr, Ffrac, res_t, res_s);
  for (const auto &pc : TemplatePieces(guard, spans, A, B))
  {
    out.kap.push_back(SpreadPiece(guard, res_t, res_s, pc[0], pc[1], B, out) /
                      (pc[1] - pc[0]));
  }
  out.dev = TemplateDev(guard, at.P, at.s, at.T, at.closed, A, B, out.ts, out.tt);
  return out;
}

// The corners of a member [10a_i:1040-1047] (sites 10a:792:15, W:2): its subs' hulls hs
// (sorted), a new corner where a hull starts past the end of those before it; on the ring
// (W) the first hull and the last one overlapping across the origin are one corner.
int Corners(const Guard &guard, const std::vector<std::array<double, 2>> &hs, bool ring,
            double T)
{
  int ncorner = 0;
  double end = -std::numeric_limits<double>::infinity();
  for (const auto &h : hs)
  {
    if (guard.Cmp(k10a_792_15, h[0], CmpOp::kGt, end + 1e-9, end, 1e-9))
    {
      ncorner++;
    }
    end = std::max(end, h[1]);
  }
  if (ring && ncorner > 1 &&
      guard.Cmp(k10a_W_2, hs[0][0] + T, CmpOp::kLe, end + 1e-9, end, 1e-9))
  {
    ncorner--;
  }
  return ncorner;
}

// A member's subs' hulls (a, b), sorted [10a_i:1040].
std::vector<std::array<double, 2>> SortedHulls(const std::vector<stageb::WorkSub> &gr)
{
  std::vector<std::array<double, 2>> hs;
  for (const auto &sb : gr)
  {
    hs.push_back({sb.a, sb.b});
  }
  std::sort(hs.begin(), hs.end());
  return hs;
}

// The ring's hull [10a_i:1050-1051] (W): the loop less its largest gap between the sorted
// hulls hs (each gap from the farthest end so far to the next start, the last across the
// origin; Python's max, the first largest).
double RingHull(const std::vector<std::array<double, 2>> &hs, double T)
{
  const std::size_t n = hs.size();
  double bmax = 0.0, gap = 0.0;
  for (std::size_t k = 0; k < n; k++)
  {
    bmax = (k == 0 || hs[k][1] > bmax) ? hs[k][1] : bmax;
    const double d = hs[(k + 1) % n][0] + ((k == n - 1) ? T : 0.0) - bmax;
    const double v = (d > 0.0) ? d : 0.0;
    gap = (k == 0 || v > gap) ? v : gap;
  }
  return T - gap;
}

// A member's first reason [10ah:888-907] (sites 10a:781:15, 783:17, 785:17, 792:15, 797:11,
// 799:11): per sub S-LMAX, else S-THMAX, else S-MIX; S-NSUB (more than n_sub_max CORNERS:
// subs whose hulls overlap are one), S-LCAP (the hull span; the ring's: the loop less its
// largest gap), S-DEV (the template).
std::string FirstReason(const Guard &guard, const std::vector<stageb::WorkSub> &gr,
                        double dev, const StatementDefaults &p, bool ring, double T)
{
  const double R = kRStatementUm;
  std::string why;
  const auto first = [&why](const char *name) { why = why.empty() ? name : why; };
  for (const auto &sb : gr)
  {
    if (guard.Cmp(k10a_781_15, sb.L / R, CmpOp::kGt, p.L_max))
    {
      first("S-LMAX");
    }
    else if (guard.Cmp(k10a_783_17, std::abs(Degrees(sb.Th)), CmpOp::kGt, p.Theta_max,
                       std::nullopt, 0.0, sb.F_Th))
    {
      first("S-THMAX");
    }
    else if (guard.Cmp(k10a_785_17, sb.mix, CmpOp::kGt, p.mix_max, std::nullopt, 0.0,
                       sb.F_mix))
    {
      first("S-MIX");
    }
  }
  const auto hs = SortedHulls(gr);
  if (Corners(guard, hs, ring, T) > p.n_sub_max)
  {
    first("S-NSUB");
  }
  const double hull = ring ? RingHull(hs, T) : stageb::HullB(gr) - stageb::HullA(gr);
  if (guard.Cmp(k10a_797_11, hull / R, CmpOp::kGt, p.L_cap))
  {
    first("S-LCAP");
  }
  if (guard.Cmp(k10a_799_11, dev, CmpOp::kGt, p.dev_max))
  {
    first("S-DEV");
  }
  return why;
}

// The member context [10ah:908-910]: the nearest context node (others, rows x, y) to a node
// of the member's span [A, B] (np.hypot), inf when there is none.
double MemberContext(const Guard &guard, const ReadingAtoms &at,
                     std::span<const double> others, double A, double B)
{
  const auto span = InSpan(guard, at.s, at.T, at.closed, A, B);
  double ctx = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < span.mask.size(); i++)
  {
    for (std::size_t j = 0; span.mask[i] && 2 * j + 1 < others.size(); j++)
    {
      ctx = std::min(ctx, std::hypot(others[2 * j] - at.P[2 * i],
                                     others[2 * j + 1] - at.P[2 * i + 1]));
    }
  }
  return ctx;
}

// A member's seam names [10ah:911-917] (sites 10a:805:36, 809:11; r6's _near per key): the
// keys' near names sorted, then S-CONC, S-JOIN and S-DEV in the file's order.
std::vector<std::string> NearNames(const Guard &guard, const std::vector<SubCluster> &keys,
                                   double dev, const StatementDefaults &p)
{
  std::set<std::string> names;
  for (const auto &k : keys)
  {
    for (auto &nm : Near(guard, k.L, k.theta, k.mix, k.F_theta, k.F_mix, p))
    {
      names.insert(std::move(nm));
    }
  }
  std::vector<std::string> near(names.begin(), names.end());
  const auto conc = [&](const SubCluster &k)
  {
    return k.kind == 'F' && guard.Cmp(k10a_805_36, k.cmax, CmpOp::kLe,
                                      p.c_hi * (1 + p.band), std::nullopt, 0.0, k.F_cmax);
  };
  if (std::any_of(keys.begin(), keys.end(), conc))
  {
    near.push_back("S-CONC");
  }
  if (std::any_of(keys.begin(), keys.end(), [](const SubCluster &k) { return k.jnear; }))
  {
    near.push_back("S-JOIN");
  }
  if (guard.Cmp(k10a_809_11, std::abs(dev - p.dev_max), CmpOp::kLe, p.band * p.dev_max))
  {
    near.push_back("S-DEV");
  }
  return near;
}

// A member's numbers from its keys and template [10ah:918-920]: dev, b_dev = s_dev dev and
// per type, theta (the keys' sum by the one sum rule, deg; 10a_i:1069), L (R: the one
// key's, else NaN), n_merged, mnear.
void MemberValues(Member &mb, double dev, const StatementDefaults &p)
{
  mb.dev = dev;
  mb.b_dev = p.s_dev * dev;
  for (std::size_t k = 0; k < mb.b_dev_type.size(); k++)
  {
    mb.b_dev_type[k] = p.s_dev_type[k] * dev;
  }
  std::vector<double> theta;
  mb.mnear = false;
  for (const auto &k : mb.subs)
  {
    theta.push_back(k.theta);
    mb.mnear = mb.mnear || k.mnear;
  }
  mb.theta = Fsum(theta);
  mb.L = (mb.subs.size() == 1) ? mb.subs[0].L : std::numeric_limits<double>::quiet_NaN();
  mb.n_merged = static_cast<int>(mb.subs.size());
}

// One member [10ah:876-920]: its template (Ffrac = PQ19), keys, reason, context (site
// 10a:815:86: kept within D R), seam names and tail class.
Member BuildMember(const Guard &guard, const ReadingAtoms &at,
                   std::span<const double> others, const std::vector<stageb::WorkSub> &gr,
                   const std::array<double, 2> &e, bool oe, const CellFraction &fr,
                   const std::array<std::vector<double>, 2> &cw, bool metal_left, bool ring,
                   const StatementDefaults &p)
{
  const double R = kRStatementUm;
  std::vector<double> Ffrac(at.s.size());
  for (std::size_t i = 0; i < Ffrac.size(); i++)
  {
    const double wd = cw[0][i] + cw[1][i];
    Ffrac[i] = (wd > 0) ? (1.0 + fr.f[i]) / NumpyMaximum(wd, 1e-300) : 0.0;
  }
  auto tm = MemberTemplate(guard, at, gr, e[0], e[1], oe, fr, Ffrac);
  if (ring)
  {
    tm.dev =
        0.0;  // W [10a_i:1025-1026]: the ring's template, cut at no origin, is not read
  }
  Member mb;
  mb.ring = ring;
  for (const auto &sb : gr)
  {
    mb.subs.push_back(stageb::PublicKey(sb));
  }
  mb.why = FirstReason(guard, gr, tm.dev, p, ring, at.T);
  const double ctx = MemberContext(guard, at, others, e[0], e[1]);
  mb.near = NearNames(guard, mb.subs, tm.dev, p);
  mb.tail = TailClass(guard, mb.subs, metal_left, p);
  mb.a = e[0];
  mb.b = e[1];
  mb.open_end = oe;
  mb.cls = mb.why.empty() ? MemberClass::kTurn : MemberClass::kWindow;
  MemberValues(mb, tm.dev, p);
  mb.ctx = guard.Cmp(k10a_815_86, ctx, CmpOp::kLe, p.D * R) ? std::optional<double>(ctx / R)
                                                            : std::nullopt;
  mb.ts = std::move(tm.ts);
  mb.tt = std::move(tm.tt);
  mb.kap = std::move(tm.kap);
  return mb;
}

// The section density and the conservation [10ah:921-933]: the nodes inside some member's
// owned extent; a loop with no member one periodic HatSum(s, phi (1 - wsum), ell_S R), else
// the 'cut' density of the stretches; cons = degrees(|sum phi - the members' template
// turning - the stretches' own|).
void SectionAndCons(const Guard &guard, const ReadingAtoms &at,
                    const stageb::MemberPassResult &mp, const StatementDefaults &p,
                    ChainReading &res)
{
  const std::size_t n = at.s.size();
  std::vector<std::uint8_t> outside(n, 1);
  std::vector<std::array<double, 2>> ext;
  std::vector<double> tt_sums;
  for (const auto &o : res.clusters)
  {
    const auto om = Owned(guard, at.s, at.T, at.closed, o.a, o.b, o.open_end);
    for (std::size_t i = 0; i < n; i++)
    {
      outside[i] = outside[i] && !om.mask[i];
    }
    ext.push_back({o.a, o.b});
    tt_sums.push_back(Fsum(o.tt));
  }
  const double h = p.ell_S * kRStatementUm;
  double sec_own = 0.0;
  if (at.closed && res.clusters.empty())
  {
    res.ks.periodic = true;
    std::vector<double> own;
    for (std::size_t i = 0; i < n; i++)
    {
      res.ks.periodic_a.push_back(at.phi[i] * (1 - mp.wsum[i]));
      if (outside[i])
      {
        own.push_back(at.phi[i]);
      }
    }
    sec_own = Fsum(own);
  }
  else
  {
    res.ks = stageb::SectionDensityCut(guard, at.s, at.phi, outside, ext, h, at.closed,
                                       at.T, mp.cw);
    sec_own = res.ks.own_total;
  }
  // the members' template turning: the sum of each member's sum [10ah:933; 10a_i:1085]
  const double tts = Fsum(tt_sums);
  res.cons = Degrees(std::abs(Fsum(at.phi) - tts - sec_own));
}

// LOOP_WINDOW and loop_band [10ah:934-940] (sites 10a:830:41 on Python's round(T / R, 6)
// (the plain rounding 10a:830:41r), 835:32, 836:21): a loop of perimeter at most P_c R is
// one window (S-LOOP), else a loop merged all round (S-ALL); either holds the loop's
// turning.
void LoopWindow(const Guard &guard, const ReadingAtoms &at,
                const stageb::MemberPassResult &mp, const StatementDefaults &p,
                ChainReading &res)
{
  const double R = kRStatementUm;
  if (at.closed && guard.Cmp(k10a_830_41, PyRound(at.T / R, 6), CmpOp::kLe, p.P_c))
  {
    res.loop_window = "S-LOOP";
  }
  else if (mp.all_loop)
  {
    res.loop_window = "S-ALL";
  }
  res.cons = res.loop_window.empty() ? res.cons : 0.0;
  res.loop_band = at.closed && guard.Cmp(k10a_835_32, std::abs(at.T - p.P_c * R),
                                         CmpOp::kLe, 0.1 * p.P_c * R);
  if (!mp.all_loop)
  {
    return;
  }
  double cmin = at.C.empty() ? std::numeric_limits<double>::infinity() : at.C[0];
  for (const double c : at.C)
  {
    cmin = NumpyMinimum(cmin, c);
  }
  bool mnear = false;
  for (const auto &gr : mp.comps)
  {
    for (const auto &sb : gr)
    {
      mnear = mnear || sb.mnear;
    }
  }
  if (guard.Cmp(k10a_836_21, cmin, CmpOp::kLe, p.c_lo * (1 + p.band), std::nullopt, 0.0,
                at.F_Cmax) ||
      mnear)
  {
    res.loop_band = true;
  }
}

}  // namespace

// STAGE B [10ah:716-949]: the member pass, the members, the section density and the
// conservation, the loop window; the record is stage A's (the atoms carry it). A null chain
// [10ah:605-611] reads no member and zero cells.
ChainReading StageB(const Guard &guard, ReadingAtoms atoms, std::span<const double> others,
                    bool metal_left, const StatementDefaults &p)
{
  ChainReading res;
  res.p = p;
  res.metal_left = metal_left;
  res.guard_X = guard.X();
  if (atoms.null)
  {
    res.cells = {std::vector<double>(atoms.P.size() / 2, 0.0),
                 std::vector<double>(atoms.P.size() / 2, 0.0)};
    res.atoms = std::move(atoms);
    return res;
  }
  const auto mp = stageb::MemberPass(guard, atoms, p);
  for (std::size_t k = 0; k < mp.comps.size(); k++)
  {
    res.clusters.push_back(BuildMember(guard, atoms, others, mp.comps[k], mp.ext[k],
                                       mp.open_end[k], mp.fr[k], mp.cw, metal_left, mp.ring,
                                       p));
  }
  SectionAndCons(guard, atoms, mp, p, res);
  LoopWindow(guard, atoms, mp, p, res);
  res.cells = mp.cw;
  res.n_closing = mp.n_closing;
  res.atoms = std::move(atoms);
  return res;
}

// template_dev [10ah:108-133] (sites 10a:105:7, 109:34).
double TemplateDev(const Guard &guard, std::span<const double> P, std::span<const double> s,
                   double T, bool closed, double a, double b, std::span<const double> ts,
                   std::span<const double> tt)
{
  if (guard.Cmp(k10a_105_7, b - a, CmpOp::kLe, 0.0))
  {
    return 0.0;
  }
  const double h = kRStatementUm / 32;
  const double count = guard.Count(k10a_109_34, (b - a) / h, h, CountHow::kInt);
  const auto q = stageb::Linspace(
      a, b, std::max<std::size_t>(33, static_cast<std::size_t>(count) + 1));
  return RigidFitDev(PolylineAt(P, s, T, closed, q), AtomCurveAt(ts, tt, a, b, q)) /
         kRStatementUm;
}

}  // namespace palace::identv2
