// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE A (worker A from the shared tip on): vertices, sharp
// nodes, the curve reading and the concentration [10ah:296-406, 543-715].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

// STAGE A's functions defined in identificationv2polyline.cpp (the shared statement.hpp,
// frozen after the shared commits, declares only the functions that cross stages; these
// two units are one stage and one owner).
void Collapse(const Guard &guard, const PreparedChain &prep, bool closed, double theta_max,
              ReadingAtoms &atoms, double h = kCollapseH);
std::optional<std::vector<std::size_t>> Turnless(const Guard &guard, PreparedChain &prep,
                                                 bool closed, double tau);
std::vector<double> StraightRunGrid(const Guard &guard, const ReadingAtoms &atoms,
                                    double ell);
ChordRecord Record(const Guard &guard, std::span<const double> phi,
                   std::span<const double> c, bool closed, const StatementDefaults &p,
                   std::span<const std::uint8_t> isV, std::span<const double> Fi,
                   std::span<const double> Fo);

// THE FACTOR AT AN EXTREMUM OF COMPUTED KEYS (gap G-U32, ruling P2-R14). Stage A reads
// every factor taken at a maximum (a node group's F_pk [10ah:368], a core's F_cores [:695])
// or at a minimum (F_Cmax [:678], a gap's F_gaps [:701], S-JOIN's [:713]) of keys through
// these two, each with the kind of its site: round 19i's _f_at_max (a2, R19I-R5: the
// largest F among the stations that tie the extremum within their own guard; ruling
// P2-R12's ties are read by this form).
double FactorAtMaximum(const Guard &guard, GuardKind kind, std::span<const double> keys,
                       std::span<const double> F)
{
  return FAtMax(guard, kind, keys, F);
}

double FactorAtMinimum(const Guard &guard, GuardKind kind, std::span<const double> keys,
                       std::span<const double> F)
{
  std::vector<double> negated(keys.size());
  std::transform(keys.begin(), keys.end(), negated.begin(), [](double x) { return -x; });
  return FAtMax(guard, kind, negated, F);
}

namespace
{

constexpr double kPi = std::numbers::pi;

// np.radians / math.radians: x x (pi / 180) in binary64.
double Radians(double x)
{
  return x * (kPi / 180.0);
}

// A guarded call's factor operand (the vector outlives the call).
CmpExtra WithF(std::span<const double> F)
{
  CmpExtra x;
  x.F = Operand(F);
  return x;
}

// vertex_groups' grid [10ah:302-311]: the nodes, 8 points inside every chord shorter than
// 4 st_V (10a:229:12), and points st_V and 2 st_V from each end of a longer chord; on a
// loop taken mod T; sorted.
std::vector<double> VertexGrid(const Guard &guard, std::span<const double> s, double T,
                               bool closed, double stV)
{
  const std::size_t n = s.size(), m = closed ? n : n - 1;
  std::vector<double> cur(s.begin(), s.begin() + m), nxt(m), d(m);
  for (std::size_t i = 0; i < m; i++)
  {
    nxt[i] = (i + 1 < n) ? s[i + 1] : s[0] + T;
    d[i] = nxt[i] - cur[i];
  }
  const auto shrt = guard.Cmp(k10a_229_12, Operand(d), CmpOp::kLt, Operand(4 * stV));
  std::vector<double> g(s.begin(), s.end());
  for (std::size_t i = 0; i < m; i++)
  {
    for (int k = 1; shrt[i] && k < 9; k++)
    {
      g.push_back(cur[i] + (nxt[i] - cur[i]) * static_cast<double>(k) / 9.0);
    }
  }
  for (const double f : {1.0, 2.0})
  {
    for (std::size_t i = 0; i < m; i++)
    {
      if (!shrt[i])
      {
        g.push_back(cur[i] + f * stV);
      }
    }
  }
  for (const double f : {1.0, 2.0})
  {
    for (std::size_t i = 0; i < m; i++)
    {
      if (!shrt[i])
      {
        g.push_back(nxt[i] - f * stV);
      }
    }
  }
  for (double &x : g)
  {
    x = closed ? NumpyMod(x, T) : x;
  }
  std::sort(g.begin(), g.end());
  return g;
}

// The nodes inside a hull [lo, hi] along the chain (vertex_groups' 10a:240:18, 241:28,
// 241:46; sharp_nodes' node groups 285:18, 286:40, 286:58 and isolated groups 311:21,
// 312:32, 312:49): rel = s - lo (mod T on a loop, guarded), inside when within [0, hi - lo]
// with the file's 1e-12 ties (both bounds read on every node: numpy's '&').
struct HullNodes
{
  std::vector<double> rel;
  std::vector<std::uint8_t> in;
};

HullNodes InHull(const Guard &guard, const std::array<SiteRef, 3> &site,
                 std::span<const double> s, double T, bool closed, double lo, double hi)
{
  HullNodes out{std::vector<double>(s.size()), {}};
  for (std::size_t i = 0; i < s.size(); i++)
  {
    out.rel[i] = s[i] - lo;
  }
  if (closed)
  {
    out.rel = guard.Mod(site[0], Operand(out.rel), T);
  }
  CmpExtra from, to;
  from.t = 0.0;
  from.eps = -1e-12;
  to.t = hi - lo;
  to.eps = 1e-12;
  out.in = guard.Cmp(site[1], Operand(out.rel), CmpOp::kGe, Operand(-1e-12), from);
  const auto b =
      guard.Cmp(site[2], Operand(out.rel), CmpOp::kLe, Operand(hi - lo + 1e-12), to);
  for (std::size_t i = 0; i < s.size(); i++)
  {
    out.in[i] = out.in[i] && b[i];
  }
  return out;
}

// Those nodes as a group in arc order (none when the hull holds no node).
std::optional<VertexGroup> NodesInHull(const Guard &guard,
                                       const std::array<SiteRef, 3> &site,
                                       std::span<const double> s, double T, bool closed,
                                       double lo, double hi, double sign, bool soft)
{
  const auto [rel, in] = InHull(guard, site, s, T, closed, lo, hi);
  VertexGroup out;
  for (std::size_t i = 0; i < s.size(); i++)
  {
    if (in[i])
    {
      out.idx.push_back(i);
    }
  }
  if (out.idx.empty())
  {
    return std::nullopt;
  }
  std::stable_sort(out.idx.begin(), out.idx.end(),
                   [&rel](std::size_t x, std::size_t y) { return rel[x] < rel[y]; });
  out.a = lo + rel[out.idx.front()];
  out.b = lo + rel[out.idx.back()];
  out.sign = sign;
  out.soft = soft;
  return out;
}

// The vertex groups of Phi_V [10ah:316-325], sign +1 first, each with its nodes in arc
// order.
void VertexComponents(const Guard &guard, const StatementDefaults &p, ReadingAtoms &atoms)
{
  const double thr = Radians(p.phi_corner - kPhiTieDeg);
  for (const double sg : {1.0, -1.0})
  {
    std::vector<double> v(atoms.PhiV.size());
    for (std::size_t k = 0; k < v.size(); k++)
    {
      v[k] = sg * atoms.PhiV[k];
    }
    const auto mask =
        guard.Cmp(k10a_238_40, Operand(v), CmpOp::kGe, Operand(thr), WithF(atoms.FPhiV));
    for (const MaskRun &r : Components(mask, atoms.closed))
    {
      const double lo = atoms.gV[r.i0];
      const double hi = atoms.gV[r.i1] + ((atoms.closed && r.i0 > r.i1) ? atoms.T : 0.0);
      if (auto g = NodesInHull(guard, {k10a_240_18, k10a_241_28, k10a_241_46}, atoms.s,
                               atoms.T, atoms.closed, lo, hi, sg, false))
      {
        atoms.groups.push_back(std::move(*g));
      }
    }
  }
}

// vertex_groups [10ah:296-326] (P4 (1)): Phi_V = 1.5 st_V HatSum(s, phi, h_V) on the grid
// gV with its factor FPhiV = 1.5 st_V FHat(s, |phi|, 1, 0) (PQ6), and the VERTEX groups:
// the components of sign x Phi_V >= phi_corner - 1e-9 deg (10a:238:40), sign +1 first.
void VertexGroups(const Guard &guard, const StatementDefaults &p, ReadingAtoms &atoms)
{
  const std::vector<double> &s = atoms.s;
  const std::size_t n = s.size();
  const double hV = p.ell_V * kRStatementUm, stV = hV / std::sqrt(2.0), T = atoms.T;
  atoms.gV = VertexGrid(guard, s, T, atoms.closed, stV);
  atoms.PhiV = HatSum(s, atoms.phi, hV, atoms.closed, T)(atoms.gV);
  std::vector<double> aphi(n), ones(n, 1.0), zeros(n, 0.0);
  for (std::size_t i = 0; i < n; i++)
  {
    aphi[i] = std::abs(atoms.phi[i]);
  }
  atoms.FPhiV =
      FHat(s, aphi, ones, zeros, atoms.Fi, atoms.Fo, hV, atoms.closed, T, atoms.gV);
  for (std::size_t k = 0; k < atoms.gV.size(); k++)
  {
    atoms.PhiV[k] = 1.5 * stV * atoms.PhiV[k];
    atoms.FPhiV[k] = 1.5 * stV * atoms.FPhiV[k];
  }
  VertexComponents(guard, p, atoms);
}

// One node group of a component r of the mask on the grid [10ah:362-369] (v = sign x
// Phi_V).
SharpGroup LowGroup(const Guard &guard, const ReadingAtoms &atoms,
                    std::span<const double> v, const GridRun &r, double sg)
{
  SharpGroup q;
  q.lo = r.lo;
  q.hi = r.hi;
  q.sign = sg;
  for (std::size_t k = r.i0;; k = (k + 1) % atoms.gV.size())
  {
    q.idx.push_back(k);
    if (k == r.i1)
    {
      break;
    }
  }
  const auto [rel, sel] = InHull(guard, {k10a_285_18, k10a_286_40, k10a_286_58}, atoms.s,
                                 atoms.T, atoms.closed, q.lo, q.hi);
  std::vector<double> phis, vs, Fs;
  for (std::size_t i = 0; i < sel.size(); i++)
  {
    if (sel[i])
    {
      phis.push_back(atoms.phi[i]);
    }
  }
  q.tot = std::abs(Fsum(phis));
  for (const std::size_t k : q.idx)
  {
    vs.push_back(v[k]);
    Fs.push_back(atoms.FPhiV[k]);
  }
  q.peak = vs.front();
  for (const double x : vs)
  {
    q.peak = NumpyMaximum(q.peak, x);
  }
  q.F_pk = FactorAtMaximum(guard, GuardKind::kA, vs, Fs);
  q.F_tot = FRunMask(sel, atoms.Fi, atoms.Fo, atoms.closed);
  return q;
}

// sharp_nodes' NODE GROUPS [10ah:360-370]: the components of sign x Phi_V >= 0.75
// phi_vertex (10a:283:43), sign +1 first, with their hull on the grid, its grid indices,
// the peak of sign x Phi_V, the turning |sum phi| of the nodes inside the hull, and the
// factors F_pk (PQ7: FAtMax) and F_tot (PQ8: FRun over those nodes).
std::vector<SharpGroup> LowGroups(const Guard &guard, const StatementDefaults &p,
                                  const ReadingAtoms &atoms)
{
  const double t_v = Radians(p.phi_vertex);
  std::vector<SharpGroup> low;
  for (const double sg : {1.0, -1.0})
  {
    std::vector<double> v(atoms.PhiV.size());
    for (std::size_t k = 0; k < v.size(); k++)
    {
      v[k] = sg * atoms.PhiV[k];
    }
    const auto mask = guard.Cmp(k10a_283_43, Operand(v), CmpOp::kGe,
                                Operand((1 - p.band) * t_v), WithF(atoms.FPhiV));
    for (const GridRun &r : CompsOn(atoms.gV, mask, atoms.T, atoms.closed))
    {
      low.push_back(LowGroup(guard, atoms, v, r, sg));
    }
  }
  return low;
}

// One vertex component r of a 20-40-deg node group q [10ah:392-399]: an ISOLATED group's
// nodes inside r's hull (10a:311:21, 312:32, 312:49), or the CHAIN node's grid points.
void GroupComponent(const Guard &guard, ReadingAtoms &atoms, const SharpGroup &q,
                    const GridRun &r, bool isolated, bool &in_chain)
{
  if (isolated)
  {
    if (auto g = NodesInHull(guard, {k10a_311_21, k10a_312_32, k10a_312_49}, atoms.s,
                             atoms.T, atoms.closed, r.lo, r.hi, q.sign, true))
    {
      atoms.iso.push_back(std::move(*g));
    }
    return;
  }
  for (const std::size_t k : q.idx)
  {
    atoms.chain_pts.push_back(atoms.gV[k]);
  }
  if (!in_chain)
  {
    atoms.chain_g.push_back(q);
    in_chain = true;
  }
}

// A 20-40-deg node group's own vertex nodes [10ah:384-399]: each component of its sign x
// Phi_V >= phi_vertex (10a:303:43) inside its hull (10a:304:18, 308:15, 308:31) is an
// ISOLATED vertex group (soft) when no other group lies within d_chain (10a:310:15), else
// the group is a CHAIN node: its grid points join chain_pts (once per component) and the
// group chain_g (once).
void GroupComponents(const Guard &guard, const StatementDefaults &p, ReadingAtoms &atoms,
                     const SharpGroup &q, double dn)
{
  const double t_vt = Radians(p.phi_vertex - kPhiTieDeg), dch = p.d_chain * kRStatementUm;
  bool in_chain = false;
  std::vector<double> v(atoms.PhiV.size());
  for (std::size_t k = 0; k < v.size(); k++)
  {
    v[k] = q.sign * atoms.PhiV[k];
  }
  const auto mask =
      guard.Cmp(k10a_303_43, Operand(v), CmpOp::kGe, Operand(t_vt), WithF(atoms.FPhiV));
  for (const GridRun &r : CompsOn(atoms.gV, mask, atoms.T, atoms.closed))
  {
    const double rel =
        atoms.closed ? guard.Mod(k10a_304_18, r.lo - q.lo, atoms.T) : r.lo - q.lo;
    if (guard.Cmp(k10a_308_15, rel, CmpOp::kLt, -1e-12, 0.0, -1e-12) ||
        guard.Cmp(k10a_308_31, rel, CmpOp::kGt, (q.hi - q.lo) + 1e-12, q.hi - q.lo, 1e-12))
    {
      continue;
    }
    const bool isolated = guard.Cmp(k10a_310_15, dn, CmpOp::kGt, dch);
    GroupComponent(guard, atoms, q, r, isolated, in_chain);
  }
}

// A node group's grid points join the S-VTX band (vband_pts) [10ah:377, 381].
void BandPoints(ReadingAtoms &atoms, const SharpGroup &q)
{
  for (const std::size_t k : q.idx)
  {
    atoms.vband_pts.push_back(atoms.gV[k]);
  }
}

// The distance along the chain from node group j to the nearest other group, hull to hull
// (inf when there is none) [10ah:372].
double NearestGroup(const Guard &guard, std::span<const SharpGroup> low, std::size_t j,
                    double T, bool closed)
{
  double dn = std::numeric_limits<double>::infinity();
  for (std::size_t k = 0; k < low.size(); k++)
  {
    const double g =
        (k != j) ? HullGap(guard, low[j].lo, low[j].hi, low[k].lo, low[k].hi, T, closed)
                 : dn;
    dn = (g < dn) ? g : dn;
  }
  return dn;
}

// sharp_nodes [10ah:345-406] (P4 [R9] (1')): per node group its S-VTX band points
// (10a:292:14, 292:14b, 294:19, 298:12, 298:41, 298:73); a COMPACT group (10a:296:11) whose
// peak reaches phi_vertex and whose turning is below phi_corner (10a:300:16, 300:31) gives
// its vertex components; every group's hull kept.
void SharpNodes(const Guard &guard, const StatementDefaults &p, ReadingAtoms &atoms)
{
  const std::vector<SharpGroup> low = LowGroups(guard, p, atoms);
  const double m = p.band, dch = p.d_chain * kRStatementUm,
               nmax = p.node_max * kRStatementUm;
  const double t_v = Radians(p.phi_vertex), t_c = Radians(p.phi_corner);
  const double t_vt = Radians(p.phi_vertex - kPhiTieDeg);
  for (std::size_t j = 0; j < low.size(); j++)
  {
    const SharpGroup &q = low[j];
    const double dn = NearestGroup(guard, low, j, atoms.T, atoms.closed);
    const double pk = q.peak, tot = q.tot, span = q.hi - q.lo;
    const bool may =
        guard.Cmp(k10a_292_14, (1 - m) * t_v, CmpOp::kLe, tot, std::nullopt, 0.0,
                  q.F_tot) &&
        guard.Cmp(k10a_292_14b, tot, CmpOp::kLt, t_c, std::nullopt, 0.0, q.F_tot);
    if (may && guard.Cmp(k10a_294_19, std::abs(span - nmax), CmpOp::kLe, m * nmax))
    {
      BandPoints(atoms, q);
    }
    if (guard.Cmp(k10a_296_11, span, CmpOp::kGt, nmax))
    {
      continue;
    }
    if ((guard.Cmp(k10a_298_12, std::abs(pk - t_v), CmpOp::kLe, m * t_v, std::nullopt, 0.0,
                   q.F_pk) &&
         guard.Cmp(k10a_298_41, dn, CmpOp::kGt, (1 - m) * dch)) ||
        (may && guard.Cmp(k10a_298_73, std::abs(dn - dch), CmpOp::kLe, m * dch)))
    {
      BandPoints(atoms, q);
    }
    if (!(guard.Cmp(k10a_300_16, pk, CmpOp::kGe, t_vt, std::nullopt, 0.0, q.F_pk) &&
          guard.Cmp(k10a_300_31, tot, CmpOp::kLt, t_c, std::nullopt, 0.0, q.F_tot)))
    {
      continue;
    }
    GroupComponents(guard, p, atoms, q, dn);
  }
  for (const SharpGroup &o : low)
  {
    atoms.hulls.push_back({o.lo, o.hi});
  }
}

// arc_spread's run of a diffuse node i [10ah:557-572]: rho = the shorter of its two
// straight runs to the nearest turning node of tn (or an open end), when one of them ends
// at a node of the SAME SIGN turning by at least a quarter of node i's (10a:479:48, 479:67,
// 479:87; PQ5); none otherwise.
std::optional<double> SpreadRun(const Guard &guard, const ReadingAtoms &atoms,
                                std::span<const std::size_t> tn, std::size_t i)
{
  const std::vector<double> &s = atoms.s, &phi = atoms.phi, &Fn = atoms.Fn;
  const double T = atoms.T;
  const std::size_t j = std::lower_bound(tn.begin(), tn.end(), i) - tn.begin();
  std::optional<std::size_t> ip, inx;
  if (j > 0 || atoms.closed)
  {
    ip = (j > 0) ? tn[j - 1] : tn.back();
  }
  if (j + 1 < tn.size() || atoms.closed)
  {
    inx = (j + 1 < tn.size()) ? tn[j + 1] : tn.front();
  }
  auto turns = [&](std::optional<std::size_t> k)
  {
    return k && *k != i &&
           guard.Sign(k10a_479_48, phi[*k], Fn[*k]) ==
               guard.Sign(k10a_479_67, phi[i], Fn[i]) &&
           guard.Cmp(k10a_479_87, std::abs(phi[*k]), CmpOp::kGe, std::abs(phi[i]) / 4.0,
                     std::nullopt, 0.0, Fn[*k] + Fn[i] / 4.0);
  };
  if (!(turns(ip) || turns(inx)))
  {
    return std::nullopt;
  }
  double dp, dn;
  if (atoms.closed)
  {
    dp = NumpyMod(s[i] - s[*ip], T);
    dn = NumpyMod(s[*inx] - s[i], T);
    dp = (dp == 0.0) ? T : dp;  // Python's 'or T'
    dn = (dn == 0.0) ? T : dn;
  }
  else
  {
    dp = s[i] - (ip ? s[*ip] : 0.0);
    dn = (inx ? s[*inx] : T) - s[i];
  }
  return (dn < dp) ? dn : dp;
}

// arc_spread [10ah:543-577] ([R10a] (a), THE CURVE READING): per node the half-width w of
// the cell over which its turning is read in the concentration: a node neither a vertex nor
// at or above phi_vertex and above PHI_NOISE (10a:465:18, 467:30, 467:58; PQ5) whose run
// SpreadRun reads: w = 0.5 rho min(1, max(0, rho / ell - 1)); below 1e-9 ell 0 (10a:484:6).
std::vector<double> ArcSpread(const Guard &guard, const StatementDefaults &p,
                              const ReadingAtoms &atoms, std::span<const std::uint8_t> isV)
{
  const std::size_t n = atoms.s.size();
  const double ell = p.ell * kRStatementUm, t_v = Radians(p.phi_vertex);
  std::vector<double> w(n, 0.0), aphi(n);
  if (n < 2)
  {
    return w;
  }
  for (std::size_t i = 0; i < n; i++)
  {
    aphi[i] = std::abs(atoms.phi[i]);
  }
  const auto noisy = guard.Cmp(k10a_465_18, Operand(aphi), CmpOp::kGt, Operand(kPhiNoise),
                               WithF(atoms.Fn));
  std::vector<std::size_t> tn;
  for (std::size_t i = 0; i < n; i++)
  {
    if (noisy[i])
    {
      tn.push_back(i);
    }
  }
  const auto a1 = guard.Cmp(k10a_467_30, Operand(aphi), CmpOp::kGt, Operand(kPhiNoise),
                            WithF(atoms.Fn));
  const auto a2 =
      guard.Cmp(k10a_467_58, Operand(aphi), CmpOp::kLt, Operand(t_v), WithF(atoms.Fn));
  for (std::size_t i = 0; i < n; i++)
  {
    const auto rho =
        (!isV[i] && a1[i] && a2[i]) ? SpreadRun(guard, atoms, tn, i) : std::nullopt;
    if (rho)
    {
      w[i] = 0.5 * *rho * std::min(1.0, std::max(0.0, *rho / ell - 1.0));
    }
  }
  CmpExtra tie;
  tie.t = 0.0;
  tie.eps = 1e-9 * ell;
  const auto small =
      guard.Cmp(k10a_484_6, Operand(w), CmpOp::kLt, Operand(1e-9 * ell), tie);
  for (std::size_t i = 0; i < n; i++)
  {
    w[i] = small[i] ? 0.0 : w[i];
  }
  return w;
}

// MC1 [R9] [10ah:651-665]: an ISOLATED 20-40-deg vertex ends a bend only between STRAIGHT
// SIDES: its nodes lose the record's vertex flag when a node beside the group turns by at
// least a quarter of the group's turning (10a:571:19, F = Fn + Ftg / 4: PQ9; numpy's any()
// stops at the first).
std::vector<std::uint8_t> RecordVertices(const Guard &guard, const ReadingAtoms &atoms)
{
  const auto n = static_cast<std::ptrdiff_t>(atoms.s.size());
  std::vector<std::uint8_t> rec = atoms.isV;
  for (const VertexGroup &gr : atoms.groups)
  {
    std::vector<double> ph;
    for (const std::size_t k : gr.idx)
    {
      ph.push_back(atoms.phi[k]);
    }
    const double tg = std::abs(Fsum(ph));
    const double Ftg = FRun(gr.idx, atoms.Fi, atoms.Fo, atoms.closed);
    bool drop = false;
    for (const std::ptrdiff_t k : {static_cast<std::ptrdiff_t>(gr.idx.front()) - 1,
                                   static_cast<std::ptrdiff_t>(gr.idx.back()) + 1})
    {
      const std::size_t kk = static_cast<std::size_t>((k + n) % n);
      drop = drop || (gr.soft && (atoms.closed || (k >= 0 && k < n)) &&
                      guard.Cmp(k10a_571_19, std::abs(atoms.phi[kk]), CmpOp::kGe, tg / 4.0,
                                std::nullopt, 0.0, atoms.Fn[kk] + Ftg / 4.0));
    }
    for (const std::size_t k : gr.idx)
    {
      rec[k] = drop ? 0 : rec[k];
    }
  }
  return rec;
}

// The concentration of the turning WITHOUT the vertices [10ah:666-679]: C = degrees(ell
// max(0, |k1| - |k2|)) on st, k1 and k2 conc_sum at ell and 2 ell of phiD spread by wA; its
// factor F_C = ell (FHat at ell + FHat at 2 ell) over the nodes that are no vertex (PQ10),
// F_Cmax = the factor of C's min (PQ11); hi / lo = C > c_hi / c_lo (10a:581:13, 581:28).
void Concentration(const Guard &guard, const StatementDefaults &p, ReadingAtoms &atoms)
{
  const double ell = p.ell * kRStatementUm;
  const std::size_t n = atoms.s.size(), ns = atoms.st.size();
  const ConcSum K1(guard, atoms.s, atoms.phiD, atoms.wA, ell, atoms.closed, atoms.T);
  const ConcSum K2(guard, atoms.s, atoms.phiD, atoms.wA, 2 * ell, atoms.closed, atoms.T);
  const auto k1 = K1(atoms.st), k2 = K2(atoms.st);
  std::vector<double> aphiD(n), uD(n), zeros(n, 0.0);
  for (std::size_t i = 0; i < n; i++)
  {
    aphiD[i] = std::abs(atoms.phiD[i]);
    uD[i] = atoms.isV[i] ? 0.0 : 1.0;
  }
  const auto f1 = FHat(atoms.s, aphiD, uD, zeros, atoms.Fi, atoms.Fo, ell, atoms.closed,
                       atoms.T, atoms.st);
  const auto f2 = FHat(atoms.s, aphiD, uD, zeros, atoms.Fi, atoms.Fo, 2 * ell, atoms.closed,
                       atoms.T, atoms.st);
  atoms.C.resize(ns);
  atoms.F_C.resize(ns);
  for (std::size_t k = 0; k < ns; k++)
  {
    atoms.C[k] = Degrees(ell * NumpyMaximum(0.0, std::abs(k1[k]) - std::abs(k2[k])));
    atoms.F_C[k] = ell * (f1[k] + f2[k]);
  }
  atoms.F_Cmax = ns ? FactorAtMinimum(guard, GuardKind::kD, atoms.C, atoms.F_C) : 0.0;
  atoms.hi = guard.Cmp(k10a_581_13, Operand(atoms.C), CmpOp::kGt, Operand(p.c_hi),
                       WithF(atoms.F_C));
  atoms.lo = guard.Cmp(k10a_581_28, Operand(atoms.C), CmpOp::kGt, Operand(p.c_lo),
                       WithF(atoms.F_C));
}

// The cores of a run [10ah:686-697] (pos its stations unrolled from its first, Cs / Fs its
// C and F_C): each maximal stretch of hi, its extent, largest C and factor (PQ12).
void RunCores(const Guard &guard, std::span<const double> pos, std::span<const double> Cs,
              std::span<const double> Fs, std::span<const std::uint8_t> hix, ConcRun &run)
{
  for (std::size_t j = 0; j < hix.size(); j++)
  {
    if (hix[j])
    {
      std::size_t k = j;
      while (k + 1 < hix.size() && hix[k + 1])
      {
        k++;
      }
      double cmax = Cs[j];
      for (std::size_t i = j; i <= k; i++)
      {
        cmax = NumpyMaximum(cmax, Cs[i]);
      }
      run.cores.push_back(Core{pos[j], pos[k], cmax});
      run.F_cores.push_back(FactorAtMaximum(guard, GuardKind::kD, Cs.subspan(j, k + 1 - j),
                                            Fs.subspan(j, k + 1 - j)));
      j = k;
    }
  }
}

// The gaps between a run's cores [10ah:698-701]: the smallest C of each (inf when empty)
// and its factor (at that minimum; 0 for an empty gap).
void RunGaps(const Guard &guard, std::span<const double> pos, std::span<const double> Cs,
             std::span<const double> Fs, ConcRun &run)
{
  for (std::size_t q = 0; q + 1 < run.cores.size(); q++)
  {
    const std::size_t g0 =
        std::lower_bound(pos.begin(), pos.end(), run.cores[q].b) - pos.begin() + 1;
    const std::size_t g1 =
        std::lower_bound(pos.begin(), pos.end(), run.cores[q + 1].a) - pos.begin();
    double cmin = std::numeric_limits<double>::infinity();
    for (std::size_t i = g0; i < g1; i++)
    {
      cmin = NumpyMinimum(cmin, Cs[i]);
    }
    run.gaps_c.push_back(cmin);
    run.F_gaps.push_back((g1 > g0) ? FactorAtMinimum(guard, GuardKind::kD,
                                                     Cs.subspan(g0, g1 - g0),
                                                     Fs.subspan(g0, g1 - g0))
                                   : 0.0);
  }
}

// The concentration's runs [10ah:680-703]: each component of lo holding a core, on its
// stations unrolled from its first; sorted by their first core's start (a stable sort).
void ConcRuns(const Guard &guard, ReadingAtoms &atoms)
{
  for (const MaskRun &r : Components(atoms.lo, atoms.closed))
  {
    std::vector<std::uint8_t> hix;
    std::vector<double> Cs, Fs, pos;
    for (std::size_t k = r.i0;; k = (k + 1) % atoms.st.size())
    {
      hix.push_back(atoms.hi[k]);
      Cs.push_back(atoms.C[k]);
      Fs.push_back(atoms.F_C[k]);
      const double d = atoms.st[k] - atoms.st[r.i0];
      pos.push_back(atoms.st[r.i0] + (atoms.closed ? NumpyMod(d, atoms.T) : d));
      if (k == r.i1)
      {
        break;
      }
    }
    if (std::none_of(hix.begin(), hix.end(), [](std::uint8_t h) { return h; }))
    {
      continue;
    }
    ConcRun run;
    run.full = r.full;
    run.i0 = r.i0;
    run.i1 = r.i1;
    RunCores(guard, pos, Cs, Fs, hix, run);
    RunGaps(guard, pos, Cs, Fs, run);
    atoms.runs.push_back(std::move(run));
  }
  std::stable_sort(atoms.runs.begin(), atoms.runs.end(),
                   [](const ConcRun &x, const ConcRun &y)
                   { return x.cores.front().a < y.cores.front().a; });
}

// One gap between two runs A, B (the station indices gap): S-JOIN when its smallest C is at
// or above c_lo (1 - band) [10ah:712-714] (10a:611:24; F = the factor at seg's minimum:
// PQ13).
void SJoinGap(const Guard &guard, const StatementDefaults &p, const ReadingAtoms &atoms,
              std::span<const std::size_t> gap, ConcRun &A, ConcRun &B)
{
  if (gap.empty())
  {
    return;
  }
  std::vector<double> seg, F_seg;
  double smin = atoms.C[gap.front()];
  for (const std::size_t k : gap)
  {
    smin = NumpyMinimum(smin, atoms.C[k]);
    seg.push_back(atoms.C[k]);
    F_seg.push_back(atoms.F_C[k]);
  }
  if (guard.Cmp(k10a_611_24, smin, CmpOp::kGe, p.c_lo * (1 - p.band), std::nullopt, 0.0,
                FactorAtMinimum(guard, GuardKind::kD, seg, F_seg)))
  {
    A.jn_out = B.jn_in = true;
  }
}

// r6's S-JOIN on runs [10ah:704-714]: a run's end could join the next run in another mesh
// when C stays at or above c_lo (1 - band) across the gap between them (10a:611:24 with the
// gap's factor, PQ13); a loop's last run against its first.
void SJoin(const Guard &guard, const StatementDefaults &p, ReadingAtoms &atoms)
{
  const auto nr = static_cast<std::ptrdiff_t>(atoms.runs.size());
  const std::size_t ns = atoms.C.size();
  for (std::ptrdiff_t q = 0; q < nr - (atoms.closed ? 0 : 1); q++)
  {
    ConcRun &A = atoms.runs[q], &B = atoms.runs[(q + 1) % nr];
    if (&A == &B)
    {
      continue;
    }
    const std::size_t j0 = A.i1, j1 = B.i0;
    std::vector<std::size_t> gap;  // C[j0 + 1:j1], or on a loop C[j0 + 1:] then C[:j1]
    if (j1 > j0 + 1)
    {
      for (std::size_t k = j0 + 1; k < j1; k++)
      {
        gap.push_back(k);
      }
    }
    else if (atoms.closed)
    {
      for (std::size_t k = j0 + 1; k < ns; k++)
      {
        gap.push_back(k);
      }
      for (std::size_t k = 0; k < j1; k++)
      {
        gap.push_back(k);
      }
    }
    SJoinGap(guard, p, atoms, gap, A, B);
  }
}

}  // namespace

// groups = sort_by(10a:649:e, groups + iso, key a, kind L, tie (soft, b)): round 19i's form
// (outside the unit's own namespace: its unit case reads it)
// e (items 10, 16): groups within the guard of each other's a ordered by their stated keys;
// and the vertex nodes isV [10a_i:787-790].
void JoinGroups(const Guard &guard, ReadingAtoms &atoms)
{
  std::vector<VertexGroup> all = std::move(atoms.groups);
  all.insert(all.end(), atoms.iso.begin(), atoms.iso.end());
  std::vector<double> keys(all.size());
  for (std::size_t i = 0; i < all.size(); i++)
  {
    keys[i] = all[i].a;
  }
  const auto order = guard.SortBy(
      k10a_649_e, keys, [&all](std::size_t i, std::size_t j)
      { return std::pair(all[i].soft, all[i].b) < std::pair(all[j].soft, all[j].b); });
  atoms.groups.clear();
  for (const auto i : order)
  {
    atoms.groups.push_back(std::move(all[i]));
  }
  atoms.isV.assign(atoms.s.size(), 0);
  for (const VertexGroup &gr : atoms.groups)
  {
    for (const std::size_t k : gr.idx)
    {
      atoms.isV[k] = 1;
    }
  }
}

namespace
{

// The record of a reading chord given back to each prepared chord inside it [10ah:943-945].
ChordRecord RecordThrough(const ChordRecord &rec, std::span<const std::size_t> keep_map)
{
  ChordRecord out;
  for (const std::size_t j : keep_map)
  {
    out.sag.push_back(rec.sag[j]);
    out.b.push_back(rec.b[j]);
    out.joint.push_back(rec.joint[std::min(j, rec.joint.size() - 1)]);
  }
  return out;
}

// Stage A after the collapse [10ah:614-715, 942-945]: Fn (PQ5), the run grid, the vertices
// and sharp nodes, the record's vertex nodes, the curve reading (wA, C, runs, S-JOIN), the
// record.
void ReadAtoms(const Guard &guard, const StatementDefaults &p, ReadingAtoms &atoms)
{
  const std::size_t n = atoms.s.size();
  atoms.Fn.resize(n);
  for (std::size_t i = 0; i < n; i++)
  {
    atoms.Fn[i] = atoms.Fi[i] + atoms.Fo[i];
  }
  atoms.st = StraightRunGrid(guard, atoms, p.ell * kRStatementUm);
  VertexGroups(guard, p, atoms);
  SharpNodes(guard, p, atoms);
  JoinGroups(guard, atoms);
  atoms.isV_rec = RecordVertices(guard, atoms);
  atoms.phiD.resize(n);
  for (std::size_t i = 0; i < n; i++)
  {
    atoms.phiD[i] = atoms.isV[i] ? 0.0 : atoms.phi[i];
  }
  atoms.wA = ArcSpread(guard, p, atoms, atoms.isV);
  Concentration(guard, p, atoms);
  ConcRuns(guard, atoms);
  SJoin(guard, p, atoms);
  atoms.record_c =
      Record(guard, atoms.phi, atoms.c, atoms.closed, p, atoms.isV_rec, atoms.Fi, atoms.Fo);
  atoms.record =
      atoms.keep_map ? RecordThrough(atoms.record_c, *atoms.keep_map) : atoms.record_c;
}

}  // namespace

// conc_sum's spread mask [10ah:581-582]: box = w > 0 (10a:491:10, one element-wise call).
ConcSum::Spread ConcSum::Boxes(const Guard &guard, std::span<const double> a,
                               std::span<const double> w)
{
  Spread out;
  out.box = guard.Cmp(k10a_491_10, Operand(w), CmpOp::kGt, 0.0);
  out.point_a.resize(a.size());
  for (std::size_t i = 0; i < a.size(); i++)
  {
    out.point_a[i] = out.box[i] ? 0.0 : a[i];
  }
  return out;
}

// conc_sum(s, a, w, h, closed, T) [10ah:578-599].
ConcSum::ConcSum(const Guard &guard, std::span<const double> s, std::span<const double> a,
                 std::span<const double> w, double h, bool closed, double T)
  : ConcSum(Boxes(guard, a, w), s, a, w, h, closed, T)
{
}

ConcSum::ConcSum(Spread spread, std::span<const double> s, std::span<const double> a,
                 std::span<const double> w, double h, bool closed, double T)
  : base_(s, spread.point_a, h, closed, T), st_(h / std::sqrt(2.0))
{
  double wmax = 0.0;
  bool any = false;
  for (std::size_t i = 0; i < s.size(); i++)
  {
    wmax = (spread.box[i] && (!any || w[i] > wmax)) ? w[i] : wmax;
    any = any || spread.box[i];
  }
  const long k =
      (closed && any) ? static_cast<long>(std::ceil((2 * st_ + wmax) / T)) + 1 : 0;
  for (long j = -k; j <= k; j++)
  {
    for (std::size_t i = 0; i < s.size(); i++)
    {
      if (spread.box[i])
      {
        xs_.push_back(closed ? s[i] + static_cast<double>(j) * T : s[i]);
        xa_.push_back(a[i]);
        xw_.push_back(w[i]);
      }
    }
  }
  // operator()'s window (ruling P2-R16) needs the spread nodes ascending: s is, and so are
  // its images period by period.
  for (std::size_t k = 1; k < xs_.size(); k++)
  {
    if (!(xs_[k - 1] <= xs_[k]))
    {
      throw std::logic_error(
          "identification v2: conc_sum's spread nodes are not ascending");
    }
  }
}

// conc_sum's f(q) [10ah:591-597]: the point nodes' HatSum, then each spread node in turn,
// in the windowed form of ruling P2-R16: station q visits only the spread nodes within r =
// 2 st + max w (and a pad far above rounding) of it. BSplineCdf is exactly 0 or 1 beyond 2
// st, so a skipped term is an exact zero, and each station's sum keeps its order (the nodes
// ascending): the full form's value bit for bit but the sign of an exact zero. A non-finite
// amplitude (no skipped term would be a zero) reads every node, as the full form.
std::vector<double> ConcSum::operator()(std::span<const double> q) const
{
  std::vector<double> out = base_(q);
  double wmax = 0.0;
  bool finite = true;
  for (std::size_t k = 0; k < xs_.size(); k++)
  {
    wmax = std::max(wmax, xw_[k]);
    finite = finite && std::isfinite(xa_[k]);
  }
  const double r = finite ? 2 * st_ + wmax : std::numeric_limits<double>::infinity();
  for (std::size_t j = 0; j < q.size(); j++)
  {
    const double pad = 1e-9 * (std::abs(q[j]) + r) + 1e-12;
    const auto lo = std::lower_bound(xs_.begin(), xs_.end(), q[j] - r - pad) - xs_.begin();
    const auto hi = std::upper_bound(xs_.begin(), xs_.end(), q[j] + r + pad) - xs_.begin();
    for (auto k = lo; k < hi; k++)
    {
      const double x0 = xs_[k], a0 = xa_[k], w0 = xw_[k];
      out[j] = out[j] +
               a0 * (BSplineCdf(q[j] - x0 + w0, st_) - BSplineCdf(q[j] - x0 - w0, st_)) /
                   (2 * w0);
    }
  }
  return out;
}

// STAGE A: classify_chain [10ah:600-715] up to the members (the cut of design note 3.1) and
// the record [10ah:942-945], which reads stage-A arrays only. A chain of no length
// (10a:515:25) reads the null atoms: its prepared nodes, T = 0 and NaN sagittas.
ReadingAtoms StageA(const Guard &guard, const StatementChain &chain,
                    const StatementDefaults &p)
{
  ReadingAtoms atoms;
  const std::size_t rows = chain.P.size() / 2;
  atoms.m_in = chain.closed ? rows : (rows > 0 ? rows - 1 : 0);
  atoms.closed = chain.closed;
  PreparedChain prep = PrepareChain(guard, chain.P, chain.closed, p.tau_id * kRStatementUm);
  if (prep.P.size() / 2 < 2 || !guard.Cmp(k10a_515_25, prep.T, CmpOp::kGt, 0.0))
  {
    atoms.null = true;
    atoms.P = std::move(prep.P);
    atoms.s = std::move(prep.s);
    atoms.phi = std::move(prep.phi);
    atoms.record_c.sag.assign(atoms.m_in, std::numeric_limits<double>::quiet_NaN());
    atoms.record = atoms.record_c;
    return atoms;
  }
  atoms.T = prep.T;
  // NTN before the collapse; a raw chord's record: its NTN chord's, then that chord's
  // reading chord [10a_i:748-751]
  const auto ntn_map = Turnless(guard, prep, chain.closed, p.tau_id * kRStatementUm);
  Collapse(guard, prep, chain.closed, p.Theta_max, atoms);
  if (ntn_map)
  {
    std::vector<std::size_t> composed(ntn_map->size());
    for (std::size_t j = 0; j < composed.size(); j++)
    {
      composed[j] = atoms.keep_map ? (*atoms.keep_map)[(*ntn_map)[j]] : (*ntn_map)[j];
    }
    atoms.keep_map = std::move(composed);
  }
  ReadAtoms(guard, p, atoms);
  return atoms;
}

}  // namespace palace::identv2
