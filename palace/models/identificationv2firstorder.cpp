// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2firstorder.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace palace::identv2
{

// _f_io [10a_i:145-152]: inv = 2.0 / c (round 19i's f2); a loop: (np.roll(inv, 1)[:n],
// inv[:n]); an open chain: (np.r_[0.0, inv], np.r_[inv, 0.0]).
NodeFactors FIo(std::span<const double> chords, bool closed, std::size_t n)
{
  const std::size_t m = chords.size();
  std::vector<double> inv(m);
  for (std::size_t i = 0; i < m; i++)
  {
    inv[i] = 2.0 / chords[i];
  }
  NodeFactors f;
  if (closed)
  {
    for (std::size_t i = 0; i < std::min(n, m); i++)
    {
      f.in.push_back(inv[(i + m - 1) % m]);
      f.out.push_back(inv[i]);
    }
    return f;
  }
  f.in.push_back(0.0);
  f.in.insert(f.in.end(), inv.begin(), inv.end());
  f.out = inv;
  f.out.push_back(0.0);
  return f;
}

namespace
{

// One kernel column of _f_hat [10ah:162-166]: B and dB (/ st) at x = |q - x0| / st, 0
// masked.
void HatColumn(double x, bool ok, double st, double &B, double &dB)
{
  B = ok ? BSplineWeight(x) : 0.0;
  const double d =
      (x <= 1) ? 2 * x - 1.5 * (x * x) : ((x <= 2) ? 0.5 * ((2 - x) * (2 - x)) : 0.0);
  dB = (ok ? d : 0.0) / st;
}

// _f_hat at one q [10ah:159-168]: the jumps of u B across the chords x F_out (the column
// after the last 0) + |u B| of the first column x F_in, plus u |phi| dB + |phi| B du, / st.
// Its four vectors are FHat's, made once a call (speed-up S-C, SP-R9 (2)): every entry it
// reads is written here first but uB[M], which stays 0.0.
struct FHatColumns
{
  std::vector<double> uB, FO, jumps, pos;
};
double FHatAt(const UnrolledNodes &un, std::span<const double> aphi,
              std::span<const double> u, std::span<const double> du,
              std::span<const double> Fi, std::span<const double> Fo, double st, double q,
              std::size_t lo, std::size_t hi, std::size_t M, FHatColumns &w)
{
  const std::size_t n = un.x.size();
  std::vector<double> &uB = w.uB, &FO = w.FO, &jumps = w.jumps, &pos = w.pos;
  std::size_t first = 0;
  for (std::size_t m = 0; m < M; m++)
  {
    const std::size_t i = std::min(lo + m, n - 1), k = un.node[i];
    first = (m == 0) ? k : first;
    double B = 0.0, dB = 0.0;
    HatColumn(std::abs(q - un.x[i]) / st, lo + m < hi, st, B, dB);
    uB[m] = u[k] * B;
    FO[m] = Fo[k];
    pos[m] = u[k] * aphi[k] * dB + aphi[k] * B * du[k];
  }
  for (std::size_t m = 0; m < M; m++)
  {
    jumps[m] = std::abs(uB[m] - uB[m + 1]) * FO[m];
  }
  const double jump = Fsum(jumps) + std::abs(uB[0]) * Fi[first];
  return (jump + Fsum(pos)) / st;
}

}  // namespace

// _f_hat [10ah:147-169].
std::vector<double> FHat(std::span<const double> s, std::span<const double> aphi,
                         std::span<const double> u, std::span<const double> du,
                         std::span<const double> Fi, std::span<const double> Fo, double h,
                         bool closed, double T, std::span<const double> q)
{
  const UnrolledNodes un = Unroll(s, h, closed, T);
  const std::vector<double> &x0 = un.x;
  const double st = h / std::sqrt(2.0);
  std::vector<std::size_t> lo(q.size()), hi(q.size());
  std::size_t M = 1;
  for (std::size_t j = 0; j < q.size(); j++)
  {
    const double ql = q[j] - 2 * st, qh = q[j] + 2 * st;
    lo[j] = std::partition_point(x0.begin(), x0.end(),
                                 [&](double x) { return NumpyLess(x, ql); }) -
            x0.begin();
    hi[j] = std::partition_point(x0.begin(), x0.end(),
                                 [&](double x) { return !NumpyLess(qh, x); }) -
            x0.begin();
    M = std::max(M, hi[j] > lo[j] ? hi[j] - lo[j] : 0);
  }
  std::vector<double> out(q.size(), 0.0);
  FHatColumns w{std::vector<double>(M + 1, 0.0), std::vector<double>(M),
                std::vector<double>(M), std::vector<double>(M)};
  for (std::size_t j = 0; j < q.size() && !x0.empty(); j++)
  {
    out[j] = FHatAt(un, aphi, u, du, Fi, Fo, st, q[j], lo[j], hi[j], M, w);
  }
  return out;
}

// _f_lin [10ah:172-178].
double FLin(std::span<const double> w, std::span<const double> aphi,
            std::span<const double> Fi, std::span<const double> Fo, bool closed,
            const Operand &du)
{
  const std::size_t n = w.size();
  std::vector<double> jumps(n), pos(aphi.size());
  for (std::size_t i = 0; i < n; i++)
  {
    const double nxt = closed ? w[(i + 1) % n] : (i + 1 < n ? w[i + 1] : 0.0);
    jumps[i] = std::abs(w[i] - nxt) * Fo[i];
  }
  for (std::size_t i = 0; i < aphi.size(); i++)
  {
    pos[i] = aphi[i] * du[i];
  }
  return Fsum(jumps) + ((closed || n == 0) ? 0.0 : std::abs(w[0]) * Fi[0]) + Fsum(pos);
}

// _f_at_max [10a_i:204-213] with its kind: sel = v >= np.max(v) - raised(kind, guard(kind),
// F); np.max(F[sel]).
double FAtMax(const Guard &guard, GuardKind kind, std::span<const double> v,
              std::span<const double> F)
{
  if (v.empty())
  {
    throw std::invalid_argument("identification v2: the factor of the max of no value");
  }
  double vmax = v[0];
  for (const double x : v)
  {
    vmax = NumpyMaximum(vmax, x);
  }
  const double g0 = guard.Of(kind);
  bool any = false;
  double f = 0.0;
  for (std::size_t i = 0; i < v.size(); i++)
  {
    if (v[i] >= vmax - guard.Raised(kind, g0, F[i]))
    {
      f = any ? NumpyMaximum(f, F[i]) : F[i];
      any = true;
    }
  }
  if (!any)
  {
    throw std::invalid_argument("identification v2: the max of the values is NaN");
  }
  return f;
}

// _f_run [10ah:187-198], on node indices.
double FRun(std::span<const std::size_t> sel, std::span<const double> Fi,
            std::span<const double> Fo, bool closed)
{
  std::vector<std::size_t> k(sel.begin(), sel.end());
  std::sort(k.begin(), k.end());
  if (k.empty())
  {
    return 0.0;
  }
  std::vector<std::size_t> gaps;
  for (std::size_t i = 0; i + 1 < k.size(); i++)
  {
    if (k[i + 1] - k[i] != 1)
    {
      gaps.push_back(i);
    }
  }
  if (gaps.empty())
  {
    return Fi[k.front()] + Fo[k.back()];
  }
  if (closed && gaps.size() == 1 && k.front() == 0 && k.back() == Fi.size() - 1)
  {
    return Fi[k[gaps[0] + 1]] + Fo[k[gaps[0]]];
  }
  std::vector<double> terms;
  for (const std::size_t i : k)
  {
    terms.push_back(Fi[i] + Fo[i]);
  }
  return Fsum(terms);
}

// _f_run of a boolean mask: np.where(sel)[0].
double FRunMask(std::span<const std::uint8_t> mask, std::span<const double> Fi,
                std::span<const double> Fo, bool closed)
{
  std::vector<std::size_t> k;
  for (std::size_t i = 0; i < mask.size(); i++)
  {
    if (mask[i])
    {
      k.push_back(i);
    }
  }
  return FRun(k, Fi, Fo, closed);
}

// _hat_slope [10a_i:180-192]: the support [q - 2 st, q + 2 st] by HatSum's searchsorted;
// B'(x) = -2 x + 1.5 x^2 (x <= 1), -0.5 (2 - x)^2 (x <= 2), else 0.
std::vector<double> HatSlope(const HatSum &kf, std::span<const double> q)
{
  const auto x = kf.Nodes(), a = kf.Weights();
  const double st = kf.Step();
  const std::size_t n = x.size();
  std::vector<std::size_t> lo(q.size()), hi(q.size());
  std::size_t M = 1;
  for (std::size_t j = 0; j < q.size(); j++)
  {
    lo[j] = std::partition_point(x.begin(), x.end(),
                                 [&](double v) { return NumpyLess(v, q[j] - 2 * st); }) -
            x.begin();
    hi[j] = std::partition_point(x.begin(), x.end(),
                                 [&](double v) { return !NumpyLess(q[j] + 2 * st, v); }) -
            x.begin();
    M = std::max(M, hi[j] > lo[j] ? hi[j] - lo[j] : 0);
  }
  std::vector<double> out(q.size(), 0.0), terms(M);
  for (std::size_t j = 0; j < q.size() && n; j++)
  {
    for (std::size_t m = 0; m < M; m++)
    {
      const std::size_t i = std::min(lo[j] + m, n - 1);
      const double d = q[j] - x[i], u = std::abs(d) / st;
      const double dB = (u <= 1) ? -2.0 * u + 1.5 * (u * u)
                                 : ((u <= 2) ? -0.5 * ((2 - u) * (2 - u)) : 0.0);
      terms[m] = (lo[j] + m < hi[j]) ? dB * NumpySign(d) * a[i] : 0.0;
    }
    out[j] = Fsum(terms) / ScalarSquare(st);  // st ** 2 (a numpy float64 scalar)
  }
  return out;
}

}  // namespace palace::identv2
