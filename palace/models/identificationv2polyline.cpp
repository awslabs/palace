// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE A (worker A from the shared tip on): the reading
// polyline, its collapse, the straight-run grid and the MC1 record [10ah:201-293,
// 952-1052].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <type_traits>
#include <utility>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

namespace
{

constexpr double kPi = std::numbers::pi;
constexpr double kInf = std::numeric_limits<double>::infinity();

// np.radians / math.radians: x x (pi / 180) in binary64.
double Radians(double x)
{
  return x * (kPi / 180.0);
}

// Python's index i % n of a signed i (a loop's index before its start).
std::size_t PyIndex(std::ptrdiff_t i, std::size_t n)
{
  const auto k = static_cast<std::ptrdiff_t>(n);
  return static_cast<std::size_t>(((i % k) + k) % k);
}

// The record's shifted copies [10ah:966-1006]: w[i] = v[i + k] for i < len, cyclic on a
// loop (np.roll(v, -k)[:len]); an open chain's places beyond v read fill (np.r_ with 0 or
// inf).
template <class T>
std::vector<T> Shifted(std::span<const T> v, std::ptrdiff_t k, bool closed, T fill,
                       std::size_t len)
{
  const auto N = static_cast<std::ptrdiff_t>(v.size());
  std::vector<T> w(len, fill);
  for (std::size_t i = 0; i < len; i++)
  {
    const std::ptrdiff_t j = static_cast<std::ptrdiff_t>(i) + k;
    if (closed && N > 0)
    {
      w[i] = v[((j % N) + N) % N];
    }
    else if (j >= 0 && j < N)
    {
      w[i] = v[j];
    }
  }
  return w;
}

// _prep's second half [r6h:46-61]: chords E, c = |E|, s = [0, cumsum(c)] (a loop drops the
// last; each prefix by the one sum rule of round 19i), T, the unit chords t = E / c and
// each inner node's turning atan2(cross, dot).
void PrepareGeometry(PreparedChain &out, bool closed)
{
  const std::size_t n = out.P.size() / 2, m = closed ? n : (n ? n - 1 : 0);
  std::vector<double> ex(m), ey(m);
  for (std::size_t k = 0; k < m; k++)
  {
    const std::size_t b = (k + 1) % n;
    ex[k] = out.P[2 * b] - out.P[2 * k];
    ey[k] = out.P[2 * b + 1] - out.P[2 * k + 1];
    out.c.push_back(ChordNorm(ex[k], ey[k]));
  }
  const auto prefix = CumsumCr(out.c);
  out.s.assign(1, 0.0);
  out.s.insert(out.s.end(), prefix.begin(), prefix.end());
  out.T = out.s.back();
  if (closed)
  {
    out.s.pop_back();
  }
  out.phi.assign(n, 0.0);
  for (std::size_t k = closed ? 0 : 1; k + (closed ? 0 : 1) < n; k++)
  {
    const std::size_t i = closed ? (k + m - 1) % m : k - 1;  // the entering chord
    out.phi[k] =
        Turning(ex[i] / out.c[i], ey[i] / out.c[i], ex[k] / out.c[k], ey[k] / out.c[k]);
  }
}

// collapse's runs of consecutive short chords [10ah:220-231]: (j0, j1) inclusive; a loop's
// run through its start is joined to its last run (j0 < 0 then).
std::vector<std::array<std::ptrdiff_t, 2>> ShortRuns(std::span<const std::uint8_t> shrt,
                                                     bool closed)
{
  const auto m = static_cast<std::ptrdiff_t>(shrt.size());
  std::vector<std::array<std::ptrdiff_t, 2>> runs;
  for (std::ptrdiff_t j = 0; j < m; j++)
  {
    if (shrt[j])
    {
      std::ptrdiff_t k = j;
      while (k + 1 < m && shrt[k + 1])
      {
        k++;
      }
      runs.push_back({j, k});
      j = k;
    }
  }
  if (closed && runs.size() > 1 && runs.front()[0] == 0 && runs.back()[1] == m - 1)
  {
    runs.front()[0] = runs.back()[0] - m;
    runs.pop_back();
  }
  return runs;
}

// What collapse builds run by run [10ah:233-239]: the chord directions, the turnings, the
// fold positions, the absorbed and nil nodes and the nodes' factors (PQ1, PQ3).
struct CollapseState
{
  std::vector<double> P, s;  // the polyline as its runs move their kept heads (D:midc)
  std::vector<double> ang, phi_n, folds;
  std::vector<std::uint8_t> absorbed, isnil;
  NodeFactors F;
};

// One run's chords and node turnings in its order, its head and last node, and the chords
// entering and leaving it [10ah:241-245].
struct ShortRun
{
  std::vector<double> ch, phis;
  std::size_t head, last, cin, cout;
};

ShortRun RunOf(const PreparedChain &prep, std::ptrdiff_t j0, std::ptrdiff_t j1)
{
  const std::size_t m = prep.c.size(), n = prep.s.size();
  ShortRun r{
      {}, {}, PyIndex(j0, n), PyIndex(j1 + 1, n), PyIndex(j0 - 1, m), PyIndex(j1 + 1, m)};
  for (std::ptrdiff_t j = j0; j <= j1; j++)
  {
    r.ch.push_back(prep.c[PyIndex(j, m)]);
  }
  for (std::ptrdiff_t j = j0; j <= j1 + 1; j++)
  {
    r.phis.push_back(prep.phi[PyIndex(j, n)]);
  }
  return r;
}

// The chords' directions atan2(E_y, E_x) [10ah:232-233] (a loop's last chord closes it).
std::vector<double> ChordAngles(const PreparedChain &prep)
{
  const std::size_t n = prep.s.size(), m = prep.c.size();
  std::vector<double> ang(m);
  for (std::size_t k = 0; k < m; k++)
  {
    const std::size_t b = (k + 1) % n;
    ang[k] =
        std::atan2(prep.P[2 * b + 1] - prep.P[2 * k + 1], prep.P[2 * b] - prep.P[2 * k]);
  }
  return ang;
}

// The kept heads of absorbing runs whose turning is nil [10ah:276-283] (heads & isnil; an
// open chain's ends never).
std::vector<std::uint8_t> NilHeads(bool closed,
                                   std::span<const std::array<std::ptrdiff_t, 2>> runs,
                                   const CollapseState &st,
                                   std::span<const std::size_t> keep)
{
  const std::size_t n = st.absorbed.size();
  std::vector<std::uint8_t> nil(keep.size(), 0);
  for (const auto &[j0, j1] : runs)
  {
    const std::size_t i =
        std::lower_bound(keep.begin(), keep.end(), PyIndex(j0, n)) - keep.begin();
    if (st.absorbed[PyIndex(j0 + 1, n)] && i < keep.size())
    {
      nil[i] = st.isnil[keep[i]];
    }
  }
  if (!closed && !nil.empty())
  {
    nil.front() = nil.back() = 0;
  }
  return nil;
}

// A nil head disappears and its turning and factors go to the next kept node (an open
// chain's: never past its last) when at least 3 other nodes remain [10ah:284-289; PQ4].
void MergeNilHeads(bool closed, std::span<const std::uint8_t> nil,
                   std::vector<std::size_t> &keep, std::vector<double> &phi_k,
                   std::vector<double> &Fk_i, std::vector<double> &Fk_o)
{
  std::vector<std::size_t> kk;
  for (std::size_t i = 0; i < nil.size(); i++)
  {
    if (!nil[i])
    {
      kk.push_back(i);
    }
  }
  if (kk.size() == nil.size() || kk.size() < 3)
  {
    return;
  }
  for (std::size_t i = 0; i < nil.size(); i++)
  {
    if (nil[i])
    {
      const std::size_t j = std::lower_bound(kk.begin(), kk.end(), i) - kk.begin();
      const std::size_t r = closed ? kk[j % kk.size()] : kk[std::min(j, kk.size() - 2)];
      phi_k[r] += phi_k[i];
      Fk_i[r] += Fk_i[i] + Fk_o[i];
    }
  }
  auto at_kk = [&kk](auto &v)
  {
    std::remove_reference_t<decltype(v)> out;
    for (const std::size_t i : kk)
    {
      out.push_back(v[i]);
    }
    v = std::move(out);
  };
  at_kk(keep);
  at_kk(phi_k);
  at_kk(Fk_i);
  at_kk(Fk_o);
}

// The reading polyline of the kept nodes [10a_i:329-332]: their positions P and arclengths
// s as the runs left them (D:midc), the chords from them, and keep_map = each prepared
// chord's reading chord.
void SetKept(const PreparedChain &prep, bool closed, std::span<const std::size_t> keep,
             std::span<const double> P, std::span<const double> s, ReadingAtoms &atoms)
{
  atoms.P.clear();
  atoms.s.clear();
  atoms.c.clear();
  for (const std::size_t k : keep)
  {
    atoms.P.insert(atoms.P.end(), {P[2 * k], P[2 * k + 1]});
    atoms.s.push_back(s[k]);
  }
  for (std::size_t i = 0; i + 1 < atoms.s.size(); i++)
  {
    atoms.c.push_back(atoms.s[i + 1] - atoms.s[i]);
  }
  if (closed)
  {
    atoms.c.push_back(prep.T - atoms.s.back() + atoms.s.front());
  }
  const auto nk = static_cast<std::ptrdiff_t>(keep.size());
  const auto nc = static_cast<std::ptrdiff_t>(atoms.c.size());
  std::vector<std::size_t> owner(prep.c.size());
  for (std::size_t j = 0; j < owner.size(); j++)
  {
    const std::ptrdiff_t o =
        (std::upper_bound(keep.begin(), keep.end(), j) - keep.begin()) - 1;
    owner[j] = static_cast<std::size_t>(
        closed ? (o < 0 ? nk - 1 : o) : std::min(std::max<std::ptrdiff_t>(o, 0), nc - 1));
  }
  atoms.keep_map = std::move(owner);
}

// The stations of the straight runs between the break nodes brk [10ah:625-641].
std::vector<double> RunStations(const Guard &guard, const ReadingAtoms &atoms,
                                std::span<const std::uint8_t> brk, double ell)
{
  const std::vector<double> &s = atoms.s;
  const std::size_t n = s.size();
  std::vector<std::size_t> bi;
  for (std::size_t i = 0; i < n; i++)
  {
    if (brk[i])
    {
      bi.push_back(i);
    }
  }
  if (bi.empty())
  {
    bi.push_back(0);
  }
  std::vector<double> st;
  const double h16 = ell / 16;
  for (std::size_t q = 0; q + (atoms.closed ? 0 : 1) < bi.size(); q++)
  {
    const std::size_t i0 = bi[q], i1 = (q + 1 < bi.size()) ? bi[q + 1] : bi[0] + n;
    const double a0 = s[i0];
    double Lr = atoms.closed ? (s[i1 % n] + (i1 >= n ? atoms.T : 0.0)) - a0 : s[i1] - a0;
    if (atoms.closed && bi.size() == 1)
    {
      Lr = atoms.T;
    }
    const auto m_ = std::max(
        static_cast<long long>(guard.Count(k10a_544_25, Lr / h16, h16, CountHow::kCeil)),
        1LL);
    for (long long k = 0; k < m_; k++)
    {
      const double v = a0 + static_cast<double>(k) * Lr / static_cast<double>(m_);
      st.push_back(atoms.closed ? NumpyMod(v, atoms.T) : v);
    }
  }
  if (atoms.closed)
  {
    std::sort(st.begin(), st.end());
  }
  else
  {
    st.push_back(atoms.T);
  }
  return st;
}

// The per-chord operands of _record_joint [10ah:987-1012] (chord i joins the nodes a = i
// and b = i + 1): the end turnings pa, pb, their neighbours ppa, pnb and factors (PQ21),
// the neighbour chords cp, cn, the joint and vertex flags at both ends; then the
// straight-side tests st_a, st_b with the shares sa, sb, and the bend-end flags oka, okb
// and same.
struct ChordEnds
{
  std::vector<double> Fa, Fb, Fpa, Fnb, cp, cn, pa, pb, ppa, pnb, sa, sb;
  std::vector<std::uint8_t> ja, jb, va, vb, st_a, st_b, oka, okb, same;
};

ChordEnds EndsOf(std::span<const double> phi, std::span<const double> c, bool closed,
                 std::span<const std::uint8_t> joint, std::span<const std::uint8_t> isV,
                 std::span<const double> Fn)
{
  const std::size_t m = c.size();
  const std::uint8_t no = 0;
  ChordEnds e;
  e.Fa = Shifted(Fn, 0, closed, 0.0, m);
  e.Fb = Shifted(Fn, 1, closed, 0.0, m);
  e.Fpa = Shifted(Fn, -1, closed, 0.0, m);
  e.Fnb = Shifted(Fn, 2, closed, 0.0, m);
  e.cp = Shifted(c, -1, closed, kInf, m);
  e.cn = Shifted(c, 1, closed, kInf, m);
  e.pa = Shifted(phi, 0, closed, 0.0, m);
  e.pb = Shifted(phi, 1, closed, 0.0, m);
  e.ppa = Shifted(phi, -1, closed, 0.0, m);
  e.pnb = Shifted(phi, 2, closed, 0.0, m);
  e.ja = Shifted(joint, 0, closed, no, m);
  e.jb = Shifted(joint, 1, closed, no, m);
  e.va = Shifted(isV, 0, closed, no, m);
  e.vb = Shifted(isV, 1, closed, no, m);
  return e;
}

// A guarded call's factor operand (the vector outlives the call).
CmpExtra WithF(std::span<const double> F)
{
  CmpExtra x;
  x.F = Operand(F);
  return x;
}

// A neighbour chord is a STRAIGHT SIDE beside this bend (its far node beyond rec_cap, or
// turning by less than a quarter of the shared node): the bend's chord keeps that end's
// whole turning [10ah:1007-1012] (10a:893:12, 893:34, 894:12, 894:34; PQ21).
void StraightSides(const Guard &guard, std::span<const double> c, bool closed, double cap,
                   ChordEnds &e)
{
  const std::size_t m = c.size();
  std::vector<double> appa(m), apnb(m), qa(m), qb(m), Fqa(m), Fqb(m);
  for (std::size_t i = 0; i < m; i++)
  {
    appa[i] = std::abs(e.ppa[i]);
    apnb[i] = std::abs(e.pnb[i]);
    qa[i] = std::abs(e.pa[i]) / 4;
    qb[i] = std::abs(e.pb[i]) / 4;
    Fqa[i] = e.Fpa[i] + e.Fa[i] / 4;
    Fqb[i] = e.Fnb[i] + e.Fb[i] / 4;
  }
  const auto a1 =
      guard.Cmp(k10a_893_12, Operand(appa), CmpOp::kGt, Operand(cap), WithF(e.Fpa));
  const auto a2 =
      guard.Cmp(k10a_893_34, Operand(appa), CmpOp::kLt, Operand(qa), WithF(Fqa));
  const auto b1 =
      guard.Cmp(k10a_894_12, Operand(apnb), CmpOp::kGt, Operand(cap), WithF(e.Fnb));
  const auto b2 =
      guard.Cmp(k10a_894_34, Operand(apnb), CmpOp::kLt, Operand(qb), WithF(Fqb));
  e.st_a.resize(m);
  e.st_b.resize(m);
  e.sa.resize(m);
  e.sb.resize(m);
  for (std::size_t i = 0; i < m; i++)
  {
    e.st_a[i] = a1[i] || a2[i];
    e.st_b[i] = b1[i] || b2[i];
    e.sa[i] = std::abs(e.pa[i]) * (e.st_a[i] ? 1.0 : c[i] / (e.cp[i] + c[i]));
    e.sb[i] = std::abs(e.pb[i]) * (e.st_b[i] ? 1.0 : c[i] / (c[i] + e.cn[i]));
  }
  if (!closed && m > 0)
  {
    e.sa.front() = 0.0;
    e.sb.back() = 0.0;
  }
}

// A node ENDS A BEND when it turns by more than rec_cap or is a vertex node, unless it is a
// joint; same = the chord's two ends turn the same way [10ah:1013-1017] (PQ21).
void BendEnds(const Guard &guard, double cap, ChordEnds &e)
{
  const std::size_t m = e.pa.size();
  std::vector<double> apa(m), apb(m);
  for (std::size_t i = 0; i < m; i++)
  {
    apa[i] = std::abs(e.pa[i]);
    apb[i] = std::abs(e.pb[i]);
  }
  const auto ca =
      guard.Cmp(k10a_901_13, Operand(apa), CmpOp::kGt, Operand(cap), WithF(e.Fa));
  const auto cb =
      guard.Cmp(k10a_902_13, Operand(apb), CmpOp::kGt, Operand(cap), WithF(e.Fb));
  const auto sga = guard.Sign(k10a_903_12, Operand(e.pa), Operand(e.Fa));
  const auto sgb = guard.Sign(k10a_903_27, Operand(e.pb), Operand(e.Fb));
  const auto za =
      guard.Cmp(k10a_903_43, Operand(e.pa), CmpOp::kEq, Operand(0.0), WithF(e.Fa));
  const auto zb =
      guard.Cmp(k10a_903_55, Operand(e.pb), CmpOp::kEq, Operand(0.0), WithF(e.Fb));
  e.oka.resize(m);
  e.okb.resize(m);
  e.same.resize(m);
  for (std::size_t i = 0; i < m; i++)
  {
    e.oka[i] = !(ca[i] || e.va[i]) || e.ja[i];
    e.okb[i] = !(cb[i] || e.vb[i]) || e.jb[i];
    e.same[i] = (sga[i] == sgb[i]) || za[i] || zb[i];
  }
}

// _record_joint's curvature(oka, okb) [10ah:1018-1025]: both ends shared, the sum over the
// chord; one end a bend end, the other's whole turning when the chord is not long against
// its neighbour or the neighbour is a straight side (10a:910:43, 911:46); neither: NaN.
std::vector<double> Curvature(const Guard &guard, const ChordEnds &e,
                              std::span<const double> c, std::span<const std::uint8_t> oka,
                              std::span<const std::uint8_t> okb)
{
  const std::size_t m = c.size();
  std::vector<double> cp2(m), cn2(m), k(m);
  for (std::size_t i = 0; i < m; i++)
  {
    cp2[i] = 2 * e.cp[i];
    cn2[i] = 2 * e.cn[i];
  }
  const auto near_a = guard.Cmp(k10a_910_43, Operand(c), CmpOp::kLe, Operand(cp2));
  const auto near_b = guard.Cmp(k10a_911_46, Operand(c), CmpOp::kLe, Operand(cn2));
  for (std::size_t i = 0; i < m; i++)
  {
    k[i] = (oka[i] && okb[i]) ? (e.same[i] ? (e.sa[i] + e.sb[i]) / c[i] : 0.0)
                              : std::numeric_limits<double>::quiet_NaN();
    k[i] =
        (oka[i] && !okb[i]) ? ((near_a[i] || e.st_a[i]) ? 2 * e.sa[i] / c[i] : 0.0) : k[i];
    k[i] =
        (okb[i] && !oka[i]) ? ((near_b[i] || e.st_b[i]) ? 2 * e.sb[i] / c[i] : 0.0) : k[i];
  }
  return k;
}

// A chord inside a bend: its two end turnings within a factor 3 and the chord not long
// against its neighbours [10ah:1044] (10a:924:14, 924:95; the factor of the operand that
// is the min, a tie 4/3 of the larger: PQ22).
std::vector<std::uint8_t> InsideBend(const Guard &guard, const ChordEnds &e,
                                     std::span<const double> c)
{
  const std::size_t m = c.size();
  std::vector<double> mn(m), mx3(m), F(m), c45(m);
  for (std::size_t i = 0; i < m; i++)
  {
    const double a = std::abs(e.pa[i]), b = std::abs(e.pb[i]);
    mn[i] = NumpyMinimum(a, b);
    mx3[i] = NumpyMaximum(a, b) / 3;
    F[i] = (a < b)   ? e.Fa[i] + e.Fb[i] / 3
           : (b < a) ? e.Fb[i] + e.Fa[i] / 3
                     : 4.0 / 3.0 * NumpyMaximum(e.Fa[i], e.Fb[i]);
    c45[i] = 4.5 * NumpyMinimum(e.cp[i], e.cn[i]);
  }
  auto in = guard.Cmp(k10a_924_14, Operand(mn), CmpOp::kGe, Operand(mx3), WithF(F));
  const auto comp = guard.Cmp(k10a_924_95, Operand(c), CmpOp::kLe, Operand(c45));
  for (std::size_t i = 0; i < m; i++)
  {
    in[i] = in[i] && comp[i];
  }
  return in;
}

// A chord's curvature against its neighbours' [10ah:1033-1043]: lo_ / hi_ the smaller /
// larger neighbour, F_kz its first-order factor (PQ22), smooth = a smooth continuation
// (10a:923:19, 923:37) and low = under half the sharper neighbour (10a:925:20).
struct NeighbourTest
{
  std::vector<std::uint8_t> smooth, low;
};

NeighbourTest Neighbours(const Guard &guard, const ChordEnds &e, std::span<const double> c,
                         bool closed, std::span<const double> kz)
{
  const std::size_t m = c.size();
  const auto k_p = Shifted(kz, -1, closed, 0.0, m), k_n = Shifted(kz, 1, closed, 0.0, m);
  std::vector<double> F_kz(m);
  for (std::size_t i = 0; i < m; i++)
  {
    F_kz[i] = (e.Fa[i] + e.Fb[i]) / c[i] +
              3.0 * (std::abs(e.pa[i]) + std::abs(e.pb[i])) / (c[i] * c[i]);
  }
  const auto F_p = Shifted<double>(F_kz, -1, closed, 0.0, m);
  const auto F_n = Shifted<double>(F_kz, 1, closed, 0.0, m);
  std::vector<double> lo(m), kz_2(m), kz2(m), hi_2(m), F1(m), F2(m), F3(m);
  for (std::size_t i = 0; i < m; i++)
  {
    const double F_lo = (k_p[i] <= k_n[i]) ? F_p[i] : F_n[i];
    const double F_hi = (k_p[i] >= k_n[i]) ? F_p[i] : F_n[i];
    lo[i] = NumpyMinimum(k_p[i], k_n[i]);
    hi_2[i] = NumpyMaximum(k_p[i], k_n[i]) / 2.0;
    kz_2[i] = kz[i] / 2;
    kz2[i] = 2 * kz[i];
    F1[i] = F_lo + F_kz[i] / 2;
    F2[i] = F_lo + 2 * F_kz[i];
    F3[i] = F_kz[i] + F_hi / 2;
  }
  NeighbourTest out{
      guard.Cmp(k10a_923_19, Operand(lo), CmpOp::kGe, Operand(kz_2), WithF(F1)), {}};
  const auto up = guard.Cmp(k10a_923_37, Operand(lo), CmpOp::kLe, Operand(kz2), WithF(F2));
  for (std::size_t i = 0; i < m; i++)
  {
    out.smooth[i] = out.smooth[i] && up[i];
  }
  out.low = guard.Cmp(k10a_925_20, Operand(kz), CmpOp::kLt, Operand(hi_2), WithF(F3));
  return out;
}

std::vector<double> Abs(std::span<const double> v)
{
  std::vector<double> a(v.size());
  for (std::size_t i = 0; i < v.size(); i++)
  {
    a[i] = std::abs(v[i]);
  }
  return a;
}

// A chord between two vertex nodes, one of them at or below rec_cap, is a straight side: it
// records 0 [10ah:1027-1028] (10a:914:45, 914:67).
void VertexSides(const Guard &guard, double cap, const ChordEnds &e,
                 std::vector<double> &kap)
{
  const auto apa = Abs(e.pa), apb = Abs(e.pb);
  const auto la =
      guard.Cmp(k10a_914_45, Operand(apa), CmpOp::kLe, Operand(cap), WithF(e.Fa));
  const auto lb =
      guard.Cmp(k10a_914_67, Operand(apb), CmpOp::kLe, Operand(cap), WithF(e.Fb));
  for (std::size_t i = 0; i < kap.size(); i++)
  {
    kap[i] =
        (!e.oka[i] && !e.okb[i] && e.va[i] && e.vb[i] && (la[i] || lb[i])) ? 0.0 : kap[i];
  }
}

// Which chords are bend chords is decided on r7's curvature, every node at or below rec_cap
// sharing, vertex nodes too [10ah:1032] (10a:918:34, 918:60): np.nan_to_num of it.
std::vector<double> ShareCurvature(const Guard &guard, double cap, const ChordEnds &e,
                                   std::span<const double> c)
{
  const auto apa = Abs(e.pa), apb = Abs(e.pb);
  auto ra = guard.Cmp(k10a_918_34, Operand(apa), CmpOp::kLe, Operand(cap), WithF(e.Fa));
  auto rb = guard.Cmp(k10a_918_60, Operand(apb), CmpOp::kLe, Operand(cap), WithF(e.Fb));
  for (std::size_t i = 0; i < ra.size(); i++)
  {
    ra[i] = ra[i] || e.ja[i];
    rb[i] = rb[i] || e.jb[i];
  }
  auto kz = Curvature(guard, e, c, ra, rb);
  for (double &k : kz)
  {
    k = std::isnan(k)   ? 0.0
        : std::isinf(k) ? std::copysign(std::numeric_limits<double>::max(), k)
                        : k;
  }
  return kz;
}

// _record_joint(phi, c, closed, p, joint, isV, Fn) [10ah:986-1052]: per chord the sagitta
// (NaN where no curvature is recorded), b = S_chord x sag / R and the nodes' joint flags.
ChordRecord RecordJoint(const Guard &guard, std::span<const double> phi,
                        std::span<const double> c, bool closed, const StatementDefaults &p,
                        std::span<const std::uint8_t> joint,
                        std::span<const std::uint8_t> isV, std::span<const double> Fn)
{
  const std::size_t m = c.size();
  const double cap = Radians(p.rec_cap);
  ChordEnds e = EndsOf(phi, c, closed, joint, isV, Fn);
  StraightSides(guard, c, closed, cap, e);
  BendEnds(guard, cap, e);
  auto kap = Curvature(guard, e, c, e.oka, e.okb);
  VertexSides(guard, cap, e, kap);
  const auto kz = ShareCurvature(guard, cap, e, c);
  const NeighbourTest nb = Neighbours(guard, e, c, closed, kz);
  const auto inside = InsideBend(guard, e, c);
  std::vector<double> c2m(m);
  for (std::size_t i = 0; i < m; i++)
  {
    c2m[i] = 2 * NumpyMinimum(e.cp[i], e.cn[i]);
  }
  const auto comp = guard.Cmp(k10a_927_11, Operand(c), CmpOp::kLe, Operand(c2m));
  ChordRecord out;
  for (std::size_t i = 0; i < m; i++)
  {
    const double c2 = c[i] * c[i];
    double sag = (nb.low[i] && !nb.smooth[i] && !inside[i]) ? 0.0 : kap[i] * c2 / 8.0;
    const double keq = (e.oka[i] && e.okb[i] && e.same[i])
                           ? (std::abs(e.pa[i]) + std::abs(e.pb[i])) / (2 * c[i])
                           : 0.0;
    sag = (comp[i] && std::isfinite(sag)) ? NumpyMaximum(sag, keq * c2 / 8.0) : sag;
    out.sag.push_back(std::isfinite(kap[i]) ? sag
                                            : std::numeric_limits<double>::quiet_NaN());
    out.b.push_back(p.S_chord * out.sag.back() / kRStatementUm);
  }
  out.joint.assign(joint.begin(), joint.end());
  return out;
}

// The factor of the min (low) or the max of two outer turnings: the operand's, a tie the
// larger [10ah:978-980] (PQ20).
double OuterFactor(double pp, double pn, double Fpp, double Fpn, bool low)
{
  const double a = std::abs(pp), b = std::abs(pn);
  if (low ? (a < b) : (a > b))
  {
    return Fpp;
  }
  return (low ? (b < a) : (b > a)) ? Fpn : NumpyMaximum(Fpp, Fpn);
}

// S-FOLD [10a_i:285-291]: the run's raw turning winds by a whole turn more than its
// direction change (an exact spike node takes the sign that does not wind: C:NW,
// R19I-R6), or its path is crumpled beyond 1.25 x the arc of its own turning over its
// chord, at every chord length (CRa, R19I-R22; xr == 0 reads 1: L2, R19I-R25).
bool IsFold(const Guard &guard, double raw, double wrapped, double Fw, bool spike,
            double chord, double path, double h)
{
  const double xr = 0.5 * std::abs(raw);
  double arc_f = 1.0;
  if (xr != 0.0)
  {
    arc_f = guard.Cmp(k10a_182_60, xr, CmpOp::kLt, kPi - 1e-6, kPi, -1e-6, 0.5 * Fw)
                ? xr / std::sin(xr)
                : kInf;
  }
  bool wind = guard.Cmp(k10a_185_11, std::abs(raw - wrapped), CmpOp::kGt, kPi, std::nullopt,
                        0.0, Fw);
  if (spike)
  {
    wind = wind && std::abs(raw - 2 * kPi * NumpySign(raw - wrapped) - wrapped) > kPi;
  }
  return wind || (guard.Cmp(k10a_185_42, chord, CmpOp::kGt, 0.0) &&
                  guard.Cmp(k10a_185_56, path, CmpOp::kGt, 1.25 * chord * arc_f) &&
                  guard.Cmp(k10a_185_88, path, CmpOp::kGt, h / 4));
}

// One run of short chords [10ah:240-266]: its direction change across the run (the guarded
// half turn: the raw turning's side within its guard of 180 deg), the fold test, and its
// absorption into its head when its path is at most h. An open chain's end runs stay.
void CollapseRun(const Guard &guard, const PreparedChain &prep, bool closed, double h,
                 double theta_max, std::ptrdiff_t j0, std::ptrdiff_t j1, CollapseState &st)
{
  const auto m = static_cast<std::ptrdiff_t>(prep.c.size());
  const ShortRun r = RunOf(prep, j0, j1);
  const double path = Fsum(r.ch);
  if (!closed && (j0 - 1 < 0 || j1 + 1 >= m))
  {
    return;
  }
  // PQ2 [10a_i:276], round 19i's f2: both ends of a chord move
  const double Fw = 2.0 * (1.0 / prep.c[r.cin] + 1.0 / prep.c[r.cout]);
  const double raw = Fsum(r.phis);
  const double dir = NumpyMod(st.ang[r.cout] - st.ang[r.cin] + kPi, 2 * kPi) - kPi;
  double wrapped = guard.HalfTurn(k10a_177_18, k10a_177_18r, dir, raw, Fw, r.phis);
  // C:NW [10a_i:279-282] (R19I-R6): a run node within its own guard of a half turn is a
  // spike; a run turning against its raw side within Theta_max keeps its winding
  const double gA = guard.Of(GuardKind::kA);
  bool spike = false;
  for (std::ptrdiff_t j = j0; j <= j1 + 1; j++)
  {
    const std::size_t i = PyIndex(j, prep.s.size());
    spike = spike || std::abs(kPi - std::abs(prep.phi[i])) <=
                         guard.Raised(GuardKind::kA, gA, st.F.in[i] + st.F.out[i]);
  }
  if (raw * wrapped < 0 && guard.Cmp(k10a_185_Cb, std::abs(raw), CmpOp::kLe,
                                     Radians(theta_max), std::nullopt, 0.0, Fw))
  {
    wrapped = wrapped + 2 * kPi * NumpySign(raw);
  }
  st.F.out[r.head] = 2.0 / prep.c[r.cout];  // PQ3 [10a_i:283] (f2)
  const double chord = ChordNorm(st.P[2 * r.last] - st.P[2 * r.head],
                                 st.P[2 * r.last + 1] - st.P[2 * r.head + 1]);
  // D:midc [10a_i:292-301] (R19I-R7): the run's arclength midpoint; a loop's run across
  // the seam keeps its first node (and its fold position)
  const double smid = st.s[r.head] + 0.5 * path;
  const bool seam = closed && smid >= prep.T;
  if (IsFold(guard, raw, wrapped, Fw, spike, chord, path, h))
  {
    st.folds.push_back(seam ? st.s[r.head] : smid);
  }
  if (guard.Cmp(k10a_187_11, path, CmpOp::kLe, h))
  {
    for (std::ptrdiff_t j = j0 + 1; j <= j1 + 1; j++)
    {
      st.absorbed[PyIndex(j, prep.s.size())] = 1;
    }
    if (!seam)
    {
      // the kept head at the run's end-to-end chord midpoint
      st.P[2 * r.head] = 0.5 * (st.P[2 * r.head] + st.P[2 * r.last]);
      st.P[2 * r.head + 1] = 0.5 * (st.P[2 * r.head + 1] + st.P[2 * r.last + 1]);
      st.s[r.head] = smid;
    }
    st.phi_n[r.head] = wrapped;
    st.isnil[r.head] = guard.Cmp(k10a_192_26, std::abs(wrapped), CmpOp::kLt, Radians(0.01),
                                 std::nullopt, 0.0, Fw);
  }
}

// _turnless19i's reduced chain [10a_i:348-357]: r6's _prep on the kept positions Pk (its
// turnings; never met: a kept pair within tau leaves the chain whole), the mesh's
// arclengths of the kept nodes kk and their chords; each prepared chord's owner.
std::optional<std::vector<std::size_t>> ReduceTo(const Guard &guard, PreparedChain &prep,
                                                 bool closed, double tau,
                                                 std::span<const std::size_t> kk,
                                                 std::vector<double> &Pk)
{
  PreparedChain red = PrepareChain(guard, Pk, closed, tau);
  if (red.P.size() != Pk.size())
  {
    return std::nullopt;
  }
  std::vector<double> sn, cn;
  for (const std::size_t k : kk)
  {
    sn.push_back(prep.s[k]);
  }
  for (std::size_t i = 0; i + 1 < sn.size(); i++)
  {
    cn.push_back(sn[i + 1] - sn[i]);
  }
  if (closed)
  {
    cn.push_back(prep.T - sn.back() + sn.front());
  }
  const auto nk = static_cast<std::ptrdiff_t>(kk.size());
  const auto nc = static_cast<std::ptrdiff_t>(cn.size());
  std::vector<std::size_t> own(prep.c.size());
  for (std::size_t j = 0; j < own.size(); j++)
  {
    const std::ptrdiff_t o = (std::upper_bound(kk.begin(), kk.end(), j) - kk.begin()) - 1;
    own[j] = static_cast<std::size_t>(closed ? (o < 0 ? nk - 1 : o) : std::min(o, nc - 1));
  }
  prep.P = std::move(Pk);
  prep.s = std::move(sn);
  prep.c = std::move(cn);
  prep.phi = std::move(red.phi);
  return own;
}

}  // namespace

// _prep [r6h:39-62].
PreparedChain PrepareChain(const Guard &guard, std::span<const double> P, bool closed,
                           double tau)
{
  const std::size_t m = P.size() / 2;
  std::vector<std::size_t> keep;
  for (std::size_t k = 0; k < m; k++)
  {
    const std::size_t j = keep.empty() ? 0 : keep.back();
    if (k == 0 ||
        guard.Cmp(kr6_38_11, ChordNorm(P[2 * k] - P[2 * j], P[2 * k + 1] - P[2 * j + 1]),
                  CmpOp::kGt, tau))
    {
      keep.push_back(k);
    }
  }
  if (closed && keep.size() > 2)
  {
    const std::size_t a = keep.front(), z = keep.back();
    if (guard.Cmp(kr6_41_33, ChordNorm(P[2 * z] - P[2 * a], P[2 * z + 1] - P[2 * a + 1]),
                  CmpOp::kLe, tau))
    {
      keep.pop_back();
    }
  }
  PreparedChain out;
  for (const std::size_t k : keep)
  {
    out.P.insert(out.P.end(), {P[2 * k], P[2 * k + 1]});
  }
  PrepareGeometry(out, closed);
  return out;
}

// collapse [10a_i:229-332]: the reading polyline (atoms.P, s, c, phi), keep_map, the S-FOLD
// positions and the nodes' factors Fi, Fo (PQ1-PQ4) of the prepared chain; theta_max (deg)
// the statement's Theta_max (C:NW).
void Collapse(const Guard &guard, const PreparedChain &prep, bool closed, double theta_max,
              ReadingAtoms &atoms, double h)
{
  const std::size_t n = prep.s.size(), m = prep.c.size();
  const auto shrt = guard.Cmp(k10a_144_12, Operand(prep.c), CmpOp::kLt, Operand(h));
  const auto n_long = static_cast<std::size_t>(std::count(shrt.begin(), shrt.end(), 0));
  atoms.short_chords = m - n_long;  // L-FOLD's count (R19I-R39 (2))
  CollapseState st{prep.P,
                   prep.s,
                   {},
                   prep.phi,
                   {},
                   std::vector<std::uint8_t>(n, 0),
                   std::vector<std::uint8_t>(n, 0),
                   FIo(prep.c, closed, n)};
  std::vector<std::array<std::ptrdiff_t, 2>> runs;
  if (n_long < m && n_long >= (closed ? 3u : 2u))
  {
    runs = ShortRuns(shrt, closed);
    st.ang = ChordAngles(prep);
  }
  for (const auto &[j0, j1] : runs)
  {
    CollapseRun(guard, prep, closed, h, theta_max, j0, j1, st);
  }
  if (!closed)
  {
    st.absorbed.front() = st.absorbed.back() = 0;
  }
  atoms.folds = st.folds;
  if (std::none_of(st.absorbed.begin(), st.absorbed.end(),
                   [](std::uint8_t a) { return a; }))
  {
    // Nothing absorbed: the prepared polyline and fresh factors [10ah:217-218, 268-269].
    atoms.P = prep.P;
    atoms.s = prep.s;
    atoms.c = prep.c;
    atoms.phi = prep.phi;
    atoms.keep_map.reset();
    NodeFactors F = FIo(prep.c, closed, n);
    atoms.Fi = std::move(F.in);
    atoms.Fo = std::move(F.out);
    return;
  }
  std::vector<std::size_t> keep;
  atoms.phi.clear();
  atoms.Fi.clear();
  atoms.Fo.clear();
  for (std::size_t i = 0; i < n; i++)
  {
    if (!st.absorbed[i])
    {
      keep.push_back(i);
      atoms.phi.push_back(st.phi_n[i]);
      atoms.Fi.push_back(st.F.in[i]);
      atoms.Fo.push_back(st.F.out[i]);
    }
  }
  MergeNilHeads(closed, NilHeads(closed, runs, st, keep), keep, atoms.phi, atoms.Fi,
                atoms.Fo);
  SetKept(prep, closed, keep, st.P, st.s, atoms);
}

// _turnless19i [10a_i:335-357] (NTN, R19I-R29, R34 (1)), read on the prepared chain BEFORE
// collapse: a node whose turning is within its angle guard of 0 (10a:NTN:1, F = Fi + Fo) is
// not a node of the reading (an open chain's ends stay): prep becomes the chain without it,
// the kept nodes' turnings r6's _prep's on the kept positions, their arclengths the mesh's.
// Returns each prepared chord's reduced chord; nothing when no node leaves.
std::optional<std::vector<std::size_t>> Turnless(const Guard &guard, PreparedChain &prep,
                                                 bool closed, double tau)
{
  const std::size_t n = prep.s.size();
  const NodeFactors F = FIo(prep.c, closed, n);
  std::vector<double> aphi(n), Fn(n);
  for (std::size_t i = 0; i < n; i++)
  {
    aphi[i] = std::abs(prep.phi[i]);
    Fn[i] = F.in[i] + F.out[i];
  }
  CmpExtra x;
  x.F = Operand(Fn);
  auto nul = guard.Cmp(k10a_NTN_1, Operand(aphi), CmpOp::kLe, Operand(0.0), x);
  if (!closed && n > 0)
  {
    nul.front() = nul.back() = 0;
  }
  std::vector<std::size_t> kk;
  std::vector<double> Pk;
  for (std::size_t i = 0; i < n; i++)
  {
    if (!nul[i])
    {
      kk.push_back(i);
      Pk.insert(Pk.end(), {prep.P[2 * i], prep.P[2 * i + 1]});
    }
  }
  if (kk.size() == n || kk.size() < (closed ? 3u : 2u))
  {
    return std::nullopt;
  }
  return ReduceTo(guard, prep, closed, tau, kk, Pk);
}

// The straight-run grid of the concentration [10ah:616-643] (st_uniform, the one option
// ported): the stations placed straight run by straight run (a run = consecutive chords
// joined at nodes of no turning, |phi| <= 1e-6 rad, 10a:531:14 with PQ5's Fn), each run in
// max(ceil(Lr / (ell / 16)), 1) equal steps (10a:544:25); a loop's stations sorted, an open
// chain's end T appended. Reads atoms.s, phi, Fn, T, closed.
std::vector<double> StraightRunGrid(const Guard &guard, const ReadingAtoms &atoms,
                                    double ell)
{
  const std::size_t n = atoms.s.size();
  std::vector<double> aphi(n);
  for (std::size_t i = 0; i < n; i++)
  {
    aphi[i] = std::abs(atoms.phi[i]);
  }
  CmpExtra tie;
  tie.t = 0.0;
  tie.eps = 1e-6;
  tie.F = Operand(atoms.Fn);
  auto brk = guard.Cmp(k10a_531_14, Operand(aphi), CmpOp::kGt, Operand(1e-6), tie);
  if (!atoms.closed)
  {
    brk.front() = brk.back() = 1;
  }
  return RunStations(guard, atoms, brk, ell);
}

// record [10ah:952-985] (MC1): a node turning by more than rec_cap is a BEND JOINT when its
// two chords are comparable (10a:868:11) and its two outer nodes turn the same way by at
// least a third of it and by at most rec_cap (10a:869:*, 870:14, 870:50, 871:16; PQ20);
// then _record_joint. isV: the nodes the record treats as vertex nodes.
ChordRecord Record(const Guard &guard, std::span<const double> phi,
                   std::span<const double> c, bool closed, const StatementDefaults &p,
                   std::span<const std::uint8_t> isV, std::span<const double> Fi,
                   std::span<const double> Fo)
{
  const std::size_t n = phi.size();
  const double cap = Radians(p.rec_cap);
  std::vector<double> Fn(n), cmx(n), cmn2(n), aphi(n), a3(n), mn(n), mx(n), F1(n), F2(n);
  for (std::size_t i = 0; i < n; i++)
  {
    Fn[i] = Fi[i] + Fo[i];
  }
  const auto pp = Shifted(phi, -1, closed, 0.0, n), pn = Shifted(phi, 1, closed, 0.0, n);
  const auto Fpp = Shifted<double>(Fn, -1, closed, 0.0, n);
  const auto Fpn = Shifted<double>(Fn, 1, closed, 0.0, n);
  const auto cin = Shifted(c, -1, closed, kInf, n), cout = Shifted(c, 0, closed, kInf, n);
  for (std::size_t i = 0; i < n; i++)
  {
    cmx[i] = NumpyMaximum(cin[i], cout[i]);
    cmn2[i] = 2 * NumpyMinimum(cin[i], cout[i]);
    aphi[i] = std::abs(phi[i]);
    a3[i] = aphi[i] / 3;
    mn[i] = NumpyMinimum(std::abs(pp[i]), std::abs(pn[i]));
    mx[i] = NumpyMaximum(std::abs(pp[i]), std::abs(pn[i]));
    F1[i] = OuterFactor(pp[i], pn[i], Fpp[i], Fpn[i], true) + Fn[i] / 3;
    F2[i] = OuterFactor(pp[i], pn[i], Fpp[i], Fpn[i], false);
  }
  const auto comp = guard.Cmp(k10a_868_11, Operand(cmx), CmpOp::kLe, Operand(cmn2));
  const auto s1 = guard.Sign(k10a_869_12, Operand(pp), Operand(Fpp));
  const auto s2 = guard.Sign(k10a_869_27, Operand(phi), Operand(Fn));
  const auto s3 = guard.Sign(k10a_869_44, Operand(pn), Operand(Fpn));
  const auto s4 = guard.Sign(k10a_869_59, Operand(phi), Operand(Fn));
  const auto big =
      guard.Cmp(k10a_870_14, Operand(aphi), CmpOp::kGt, Operand(cap), WithF(Fn));
  const auto third =
      guard.Cmp(k10a_870_50, Operand(mn), CmpOp::kGe, Operand(a3), WithF(F1));
  const auto capped =
      guard.Cmp(k10a_871_16, Operand(mx), CmpOp::kLe, Operand(cap), WithF(F2));
  std::vector<std::uint8_t> joint(n);
  for (std::size_t i = 0; i < n; i++)
  {
    joint[i] =
        big[i] && comp[i] && s1[i] == s2[i] && s3[i] == s4[i] && third[i] && capped[i];
  }
  return RecordJoint(guard, phi, c, closed, p, joint, isV, Fn);
}

}  // namespace palace::identv2
