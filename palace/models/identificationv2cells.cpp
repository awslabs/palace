// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B from the shared tip on): node cells,
// cell groups and the section stretches with their 'cut' density [10ah:1056-1117,
// 1144-1233].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include "models/identificationv2sites.hpp"
#include "models/identificationv2stageb.hpp"

namespace palace::identv2
{

using namespace sites_statement;

namespace
{

// cell_frac's fractions [10ah:1114-1116]: ov / wd (at most 1) on a cell, pt on a point; a
// cell covered to 1e-12 of its width is whole (10a:993:17, 994:18, 994:29; numpy's '&').
void CellFractionOf(const Guard &guard, const std::vector<double> &wd,
                    const std::vector<double> &ov, std::span<const std::uint8_t> pt,
                    std::vector<double> &f)
{
  const std::size_t n = wd.size();
  const auto cell = guard.Cmp(k10a_993_17, Operand(wd), CmpOp::kGt, 0.0);
  std::vector<double> lim(n), tie(n);
  for (std::size_t i = 0; i < n; i++)
  {
    f[i] = cell[i] ? NumpyMinimum(ov[i] / NumpyMaximum(wd[i], 1e-300), 1.0)
           : pt[i] ? 1.0
                   : 0.0;
    lim[i] = wd[i] * (1 - 1e-12);
    tie[i] = -1e-12 * wd[i];
  }
  CmpExtra whole;
  whole.t = Operand(wd);
  whole.eps = Operand(tie);
  const auto c0 = guard.Cmp(k10a_994_18, Operand(wd), CmpOp::kGt, 0.0);
  const auto c1 = guard.Cmp(k10a_994_29, Operand(ov), CmpOp::kGe, Operand(lim), whole);
  for (std::size_t i = 0; i < n; i++)
  {
    f[i] = (c0[i] && c1[i]) ? 1.0 : f[i];
  }
}

}  // namespace

// cell_frac [10ah:1101-1117].
CellFraction CellFrac(const Guard &guard, std::span<const double> s,
                      const std::array<std::vector<double>, 2> &cw, double T, bool closed,
                      double A, double B, std::span<const std::uint8_t> pt)
{
  const std::size_t n = s.size();
  const auto &wl = cw[0], &wr = cw[1];
  const double L = B - A;
  std::vector<double> wd(n), rel(n), ov(n, 0.0), lo(n), hi(n), o(n);
  CellFraction out{std::vector<double>(n), std::vector<double>(n)};
  for (std::size_t i = 0; i < n; i++)
  {
    wd[i] = wl[i] + wr[i];
    rel[i] = closed ? NumpyMod(s[i] - A, T) : s[i] - A;
    out.cen[i] = A + rel[i];
  }
  for (const double sh : closed ? std::vector<double>{0.0, -T} : std::vector<double>{0.0})
  {
    for (std::size_t i = 0; i < n; i++)
    {
      lo[i] = NumpyMaximum(rel[i] + sh - wl[i], 0.0);
      hi[i] = NumpyMinimum(rel[i] + sh + wr[i], L);
      o[i] = NumpyMaximum(hi[i] - lo[i], 0.0);
    }
    const auto more = guard.Cmp(k10a_991_23, Operand(o), CmpOp::kGt, Operand(ov));
    for (std::size_t i = 0; i < n; i++)
    {
      out.cen[i] = more[i] ? A + (lo[i] + hi[i]) / 2 : out.cen[i];
      ov[i] = ov[i] + o[i];
    }
  }
  CellFractionOf(guard, wd, ov, pt, out.f);
  return out;
}

namespace stageb
{

namespace
{

// rel = s - lo (a loop: the guarded mod at mod_site) and the nodes with rel on [0, hi - lo]
// within 1e-12 (two guarded compares, numpy's '&': both read) [10ah:1064-1065, 1090-1091].
std::pair<std::vector<double>, std::vector<std::uint8_t>>
NodesOnHull(const Guard &guard, SiteRef mod_site, SiteRef lo_site, SiteRef hi_site,
            std::span<const double> s, double T, bool closed, double lo, double hi)
{
  std::vector<double> rel(s.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    rel[i] = s[i] - lo;
  }
  if (closed)
  {
    rel = guard.Mod(mod_site, Operand(rel), T);
  }
  CmpExtra a, b;
  a.t = 0.0;
  a.eps = -1e-12;
  b.t = hi - lo;
  b.eps = 1e-12;
  const auto m0 = guard.Cmp(lo_site, Operand(rel), CmpOp::kGe, Operand(-1e-12), a);
  const auto m1 = guard.Cmp(hi_site, Operand(rel), CmpOp::kLe, Operand(hi - lo + 1e-12), b);
  std::vector<std::uint8_t> sel(s.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    sel[i] = m0[i] && m1[i];
  }
  return {std::move(rel), std::move(sel)};
}

// One component's node group [10ah:1064-1067] (sites 10a:946:18, 947:40, 947:58, 948:15,
// 948:48): compact (hull <= node_max R) and turning at least PHI_NOISE (F: FRun, PQ8).
void CellGroupOf(const Guard &guard, std::span<const double> s, double T, bool closed,
                 std::span<const double> phi, const StatementDefaults &p,
                 std::span<const double> Fi, std::span<const double> Fo, double lo,
                 double hi, std::vector<std::array<double, 2>> &groups)
{
  const auto [rel, sel] =
      NodesOnHull(guard, k10a_946_18, k10a_947_40, k10a_947_58, s, T, closed, lo, hi);
  std::vector<double> ph;
  for (std::size_t i = 0; i < s.size(); i++)
  {
    if (sel[i])
    {
      ph.push_back(phi[i]);
    }
  }
  const double tot = std::abs(Sum(ph, SumOrder::kSequential));
  if (guard.Cmp(k10a_948_15, hi - lo, CmpOp::kLe, p.node_max * kRStatementUm) &&
      guard.Cmp(k10a_948_48, tot, CmpOp::kGe, kPhiNoise, std::nullopt, 0.0,
                FRunMask(sel, Fi, Fo, closed)))
  {
    groups.push_back({lo, hi});
  }
}

// A node group's POLYGON CELL ends (clo, chi) [10ah:1083-1088] (sites 10a:965:37, 965:87,
// 966:37, 966:87): halfway to the previous / next hull, at most cap / 2 beyond its own.
std::array<double, 2> PolygonCell(const Guard &guard,
                                  std::span<const std::array<double, 2>> hs, double lo,
                                  double hi, double T, bool closed, double cap)
{
  std::vector<double> prv, nxt;
  for (const auto &h : hs)
  {
    if (guard.Cmp(k10a_965_37, h[1], CmpOp::kLt, lo - 1e-12, lo, -1e-12))
    {
      prv.push_back(h[1]);
    }
  }
  for (const auto &h : hs)
  {
    if (closed && guard.Cmp(k10a_965_87, h[1], CmpOp::kGt, hi + 1e-12, hi, 1e-12))
    {
      prv.push_back(h[1] - T);
    }
  }
  for (const auto &h : hs)
  {
    if (guard.Cmp(k10a_966_37, h[0], CmpOp::kGt, hi + 1e-12, hi, 1e-12))
    {
      nxt.push_back(h[0]);
    }
  }
  for (const auto &h : hs)
  {
    if (closed && guard.Cmp(k10a_966_87, h[0], CmpOp::kLt, lo - 1e-12, lo, -1e-12))
    {
      nxt.push_back(h[0] + T);
    }
  }
  const double inf = std::numeric_limits<double>::infinity();
  const double pm =
      prv.empty() ? -inf : (lo + *std::max_element(prv.begin(), prv.end())) / 2;
  const double nm =
      nxt.empty() ? inf : (hi + *std::min_element(nxt.begin(), nxt.end())) / 2;
  return {std::max(pm, lo - cap / 2), std::min(nm, hi + cap / 2)};
}

}  // namespace

std::array<std::vector<double>, 2> NodeCells(const Guard &guard, std::span<const double> s,
                                             std::span<const double> c, double T,
                                             bool closed, std::span<const std::uint8_t> isV,
                                             std::span<const std::array<double, 2>> groups,
                                             std::span<const std::array<double, 2>> hulls,
                                             double cap)
{
  const std::size_t n = s.size();
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> wl(n), wr(n);
  for (std::size_t i = 0; i < n; i++)
  {
    const double cl = closed ? c[(i + n - 1) % n] : (i == 0 ? inf : c[i - 1]);
    const double cr = (closed || i + 1 < n) ? c[i] : inf;
    wl[i] = wr[i] = NumpyMinimum(NumpyMinimum(cl, cr), cap) / 2.0;
  }
  std::vector<std::array<double, 2>> hs(hulls.begin(), hulls.end());
  std::sort(hs.begin(), hs.end());
  for (const auto &q : groups)
  {
    const auto cell = PolygonCell(guard, hs, q[0], q[1], T, closed, cap);
    const auto [rel, idx] =
        NodesOnHull(guard, k10a_969_14, k10a_970_24, k10a_970_42, s, T, closed, q[0], q[1]);
    for (std::size_t i = 0; i < n; i++)
    {
      if (idx[i])
      {
        const double x = q[0] + rel[i];
        wl[i] = x - cell[0];
        wr[i] = cell[1] - x;
      }
    }
  }
  for (std::size_t i = 0; i < n; i++)
  {
    wl[i] = isV[i] ? 0.0 : (closed ? wl[i] : NumpyMinimum(wl[i], s[i] - s[0]));
    wr[i] = isV[i] ? 0.0 : (closed ? wr[i] : NumpyMinimum(wr[i], s[n - 1] - s[i]));
  }
  return {std::move(wl), std::move(wr)};
}

namespace
{

// The part's kernel weights and order [10ah:1221-1225]: w = a / max(M, 1e-300), M =
// cdf(hi - x) - cdf(lo - x) at st = h / sqrt 2; np.argsort(ys, kind='stable').
SectionPart CutPartSorted(std::span<const double> xs, std::span<const double> a, double lo,
                          double hi, double h)
{
  const double st = h / std::sqrt(2.0);
  std::vector<std::size_t> o(xs.size());
  for (std::size_t i = 0; i < o.size(); i++)
  {
    o[i] = i;
  }
  std::stable_sort(o.begin(), o.end(),
                   [&xs](std::size_t i, std::size_t j) { return NumpyLess(xs[i], xs[j]); });
  SectionPart part{lo, hi, {}, {}};
  for (const auto i : o)
  {
    const double M = BSplineCdf(hi - xs[i], st) - BSplineCdf(lo - xs[i], st);
    part.ys.push_back(xs[i]);
    part.w.push_back(a[i] / NumpyMaximum(M, 1e-300));
  }
  return part;
}

// One stretch's own nodes and weights [10ah:1209-1225] (sites 10a:1079:18, 1080:29; Ff =
// PQ24): position (a whole cell: the node; a cut cell: its piece's centre), turning f phi,
// weight / M (the kernel's mass on (lo, hi)), sorted by position (stable).
SectionPart CutPartNodes(const Guard &guard, std::span<const double> phi,
                         std::span<const double> rel, const CellFraction &fr, double lo,
                         double hi, double h, const std::array<std::vector<double>, 2> &cw,
                         double &own_total)
{
  const std::size_t n = phi.size();
  std::vector<double> Ff(n);
  for (std::size_t i = 0; i < n; i++)
  {
    const double wd = cw[0][i] + cw[1][i];
    Ff[i] = (wd > 0) ? (1.0 + fr.f[i]) / NumpyMaximum(wd, 1e-300) : 0.0;
  }
  CmpExtra ex;
  ex.F = Operand(Ff);
  const auto sel = guard.Cmp(k10a_1079_18, Operand(fr.f), CmpOp::kGt, Operand(0.0), ex);
  const auto whole = guard.Cmp(k10a_1080_29, Operand(fr.f), CmpOp::kGe, Operand(1.0), ex);
  std::vector<double> xs, a;
  for (std::size_t i = 0; i < n; i++)
  {
    if (sel[i])
    {
      xs.push_back(whole[i] ? lo + rel[i] : fr.cen[i]);
      a.push_back(fr.f[i] * phi[i]);
    }
  }
  own_total = own_total + Sum(a, SumOrder::kSequential);
  return CutPartSorted(xs, a, lo, hi, h);
}

// One stretch's 'cut' part [10ah:1198-1225] (sites 10a:1075:18, 1078:63, 1078:75, 1079:18,
// 1080:29): its own nodes (a point strictly inside, a cell's fraction inside it), each
// kernel renormalised by its mass M on (lo, hi); the part's nodes sorted (stable).
SectionPart CutPart(const Guard &guard, std::span<const double> s,
                    std::span<const double> phi, std::span<const std::uint8_t> own,
                    double lo, double hi, double h, bool closed, double T,
                    const std::array<std::vector<double>, 2> &cw, double &own_total)
{
  const std::size_t n = s.size();
  std::vector<double> rel(n);
  for (std::size_t i = 0; i < n; i++)
  {
    rel[i] = s[i] - lo;
  }
  if (closed)
  {
    rel = guard.Mod(k10a_1075_18, Operand(rel), T);
  }
  const auto in0 = guard.Cmp(k10a_1078_63, Operand(rel), CmpOp::kGt, Operand(0.0));
  const auto in1 = guard.Cmp(k10a_1078_75, Operand(rel), CmpOp::kLt, Operand(hi - lo));
  std::vector<std::uint8_t> pt(n);
  for (std::size_t i = 0; i < n; i++)
  {
    pt[i] = own[i] && in0[i] && in1[i];
  }
  const auto fr = CellFrac(guard, s, cw, T, closed, lo, hi, pt);
  return CutPartNodes(guard, phi, rel, fr, lo, hi, h, cw, own_total);
}

// SectionDensity.__call__ on one part [10ah:1229-1233] (sites 10a:1105:23, 1106:28,
// 1106:40): the points strictly inside (lo, hi) (a loop: lo + their guarded mod) read the
// part's HatSum (open, width h); a part with no own node reads nothing.
void PartAt(const Guard &guard, const SectionPart &part, double h, bool closed, double T,
            std::span<const double> q, std::vector<double> &qq, std::vector<double> &out)
{
  if (closed)
  {
    std::vector<double> d(q.size());
    for (std::size_t i = 0; i < q.size(); i++)
    {
      d[i] = q[i] - part.lo;
    }
    const auto m = guard.Mod(k10a_1105_23, Operand(d), T);
    for (std::size_t i = 0; i < q.size(); i++)
    {
      qq[i] = part.lo + m[i];
    }
  }
  const auto a = guard.Cmp(k10a_1106_28, Operand(qq), CmpOp::kGt, Operand(part.lo));
  const auto b = guard.Cmp(k10a_1106_40, Operand(qq), CmpOp::kLt, Operand(part.hi));
  std::vector<std::size_t> sel;
  std::vector<double> qs;
  for (std::size_t i = 0; i < q.size(); i++)
  {
    if (a[i] && b[i])
    {
      sel.push_back(i);
      qs.push_back(qq[i]);
    }
  }
  if (!sel.empty() && !part.ys.empty())
  {
    const auto v = HatSum(part.ys, part.w, h, false, T)(qs);
    for (std::size_t k = 0; k < sel.size(); k++)
    {
      out[sel[k]] = v[k];
    }
  }
}

}  // namespace

SectionDensityReading SectionDensityCut(const Guard &guard, std::span<const double> s,
                                        std::span<const double> phi,
                                        std::span<const std::uint8_t> own,
                                        std::span<const std::array<double, 2>> ext,
                                        double h, bool closed, double T,
                                        const std::array<std::vector<double>, 2> &cw)
{
  SectionDensityReading ks;
  for (const auto &st : SectionStretches(guard, ext, T, closed))
  {
    ks.parts.push_back(
        CutPart(guard, s, phi, own, st[0], st[1], h, closed, T, cw, ks.own_total));
  }
  return ks;
}

std::vector<double> SectionDensityAt(const Guard &guard, const SectionDensityReading &ks,
                                     std::span<const double> s, double h, bool closed,
                                     double T, std::span<const double> q)
{
  if (ks.periodic)
  {
    return HatSum(s, ks.periodic_a, h, closed, T)(q);
  }
  std::vector<double> out(q.size(), 0.0), qq(q.begin(), q.end());
  for (const auto &part : ks.parts)
  {
    PartAt(guard, part, h, closed, T, q, qq, out);
  }
  return out;
}

CellGroupHulls CellGroups(const Guard &guard, std::span<const double> s, double T,
                          bool closed, std::span<const double> g,
                          std::span<const double> Phi, std::span<const double> phi,
                          const StatementDefaults &p, std::span<const double> FPhi,
                          std::span<const double> Fi, std::span<const double> Fo)
{
  CellGroupHulls out;
  for (const double sg : {1.0, -1.0})
  {
    std::vector<double> sP(Phi.size());
    for (std::size_t i = 0; i < Phi.size(); i++)
    {
      sP[i] = sg * Phi[i];
    }
    CmpExtra fp;
    fp.F = Operand(FPhi);
    const auto mask =
        guard.Cmp(k10a_944_43, Operand(sP), CmpOp::kGe, Operand(kPhiNoise), fp);
    for (const auto &run : CompsOn(g, mask, T, closed))
    {
      out.hulls.push_back({run.lo, run.hi});
      CellGroupOf(guard, s, T, closed, phi, p, Fi, Fo, run.lo, run.hi, out.groups);
    }
  }
  return out;
}

}  // namespace stageb

namespace
{

// section_stretches on a loop [10ah:1151-1160]: from the end of the extents that reach past
// each extent to the next one's start.
std::vector<std::array<double, 2>>
LoopStretches(const Guard &guard, std::span<const std::array<double, 2>> iv, double T)
{
  std::vector<std::array<double, 2>> out;
  for (std::size_t k = 0; k < iv.size(); k++)
  {
    const double nxt = iv[(k + 1) % iv.size()][0] + (k == iv.size() - 1 ? T : 0.0);
    double end = iv[k][1];
    for (const auto &v : iv)
    {
      if (guard.Cmp(k10a_1031_52, v[0], CmpOp::kLe, iv[k][1]))
      {
        end = std::max(end, v[1]);
      }
    }
    if (guard.Cmp(k10a_1032_15, nxt, CmpOp::kGt, end))
    {
      out.push_back({end, nxt});
    }
  }
  return out;
}

// section_stretches on an open chain [10ah:1161-1167]: the gaps between the extents and the
// ends 0 and T.
std::vector<std::array<double, 2>>
OpenStretches(const Guard &guard, std::span<const std::array<double, 2>> iv, double T)
{
  std::vector<std::array<double, 2>> out;
  double cur = 0.0;
  for (const auto &v : iv)
  {
    if (guard.Cmp(k10a_1038_11, v[0], CmpOp::kGt, cur))
    {
      out.push_back({cur, v[0]});
    }
    cur = std::max(cur, v[1]);
  }
  if (guard.Cmp(k10a_1041_7, cur, CmpOp::kLt, T))
  {
    out.push_back({cur, T});
  }
  return out;
}

}  // namespace

// section_stretches(ext, T, closed) [10ah:1144-1167] (sites 10a:1031:52, 1032:15, 1038:11,
// 1041:7).
std::vector<std::array<double, 2>>
SectionStretches(const Guard &guard, std::span<const std::array<double, 2>> ext, double T,
                 bool closed)
{
  std::vector<std::array<double, 2>> out;
  if (ext.empty())
  {
    return closed ? out : std::vector<std::array<double, 2>>{{0.0, T}};
  }
  std::vector<std::array<double, 2>> iv;
  for (const auto &e : ext)
  {
    const double am = NumpyMod(e[0], T);
    iv.push_back(closed ? std::array<double, 2>{am, am + (e[1] - e[0])}
                        : std::array<double, 2>{std::max(0.0, e[0]), std::min(T, e[1])});
  }
  std::sort(iv.begin(), iv.end());
  return closed ? LoopStretches(guard, iv, T) : OpenStretches(guard, iv, T);
}

}  // namespace palace::identv2
