// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_AAA_HPP
#define PALACE_UTILS_AAA_HPP

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>
#include <Eigen/Dense>
#include <mfem.hpp>
#include "utils/precision.hpp"

// LAPACK ZGGEV — used to extract poles from the AAA denominator companion pencil.
// Declared at file scope (not inside a function or namespace) so it is plain C
// linkage; the symbol is provided by the LAPACK library on the link line.
extern "C" void zggev_(char *, char *, int *, std::complex<double> *, int *,
                       std::complex<double> *, int *, std::complex<double> *,
                       std::complex<double> *, std::complex<double> *, int *,
                       std::complex<double> *, int *, std::complex<double> *, int *,
                       double *, int *);

namespace palace::utils
{

using CVector = Eigen::Matrix<std::complex<real_t>, Eigen::Dynamic, 1>;
using CMatrix = Eigen::Matrix<std::complex<real_t>, Eigen::Dynamic, Eigen::Dynamic>;
using CRowVector = Eigen::Matrix<std::complex<real_t>, 1, Eigen::Dynamic>;
using RVector = Eigen::Matrix<real_t, Eigen::Dynamic, 1>;
using RMatrix = Eigen::Matrix<real_t, Eigen::Dynamic, Eigen::Dynamic>;

// AAA rational approximation (Nakatsukasa, Sète, Trefethen, 2018). Given samples
// {(zₖ, Fₖ)}, the algorithm greedily selects support points and weights so that
// the barycentric form
//
//   r(z) = Σⱼ wⱼ Fⱼ / (z − zⱼ)  /  Σⱼ wⱼ / (z − zⱼ)
//
// matches F at the support points exactly and minimises the max residual on the
// non-support samples. Iteration stops when the residual is below `tol·‖F‖∞`
// or `m_max` support points have been chosen.
//
// Use case in Palace: rational fit of the wave-port modal propagation residual
// δkₙ(ω) = kₙ(ω) − (α₀ + α₁ω + α₂ω²) for circuit synthesis, augmenting L⁻¹/R⁻¹/C
// with one aux state per support point so the synthesised matrices remain
// quadratic in ω while reproducing the exact dispersion (cf. prom-waveport.md).
struct AAAResult
{
  CVector zj;           // support points (selected from samples)
  CVector fj;           // function values at support points (= F at zj)
  CVector wj;           // barycentric weights (real-only-on-real-axis when
                        // F is real-on-real-axis, but typed complex)
  RVector err_history;  // max-residual history at each iteration
  bool converged = false;
};

// Polynomial-plus-pole–residue form of the AAA rational interpolant:
//
//   x = (z − polynomial_center) / polynomial_scale,
//   r(z) = Σₖ polynomial(k) xᵏ + Σⱼ residues(j) / (z − poles(j)).
//
// A constant asymptote is the common proper-rational case, but a barycentric denominator
// can lose one or more leading coefficients. The resulting interpolant is improper and
// has a nonconstant polynomial quotient, which must be retained when converting to partial
// fractions. Keeping that quotient in the normalized coordinate prevents catastrophic
// cancellation when the support points have a large common translation. Used to build the
// augmented L⁻¹/R⁻¹/C state-space realisation: polynomial terms are folded into the base
// pencil, while each pole becomes an auxiliary state.
struct AAAPoleResidue
{
  CVector poles;                                 // finite poles in physical z
  CVector residues;                              // one residue per finite pole
  CVector polynomial;                            // quotient in x, low-degree first
  std::complex<real_t> polynomial_center = 0.0;  // affine origin for x
  real_t polynomial_scale = 1.0;                 // positive affine scale for x
};

// Evaluate the AAA barycentric interpolant at a (set of) point(s). Numerically
// stable form: at z exactly at a support point, return the corresponding fj.
inline std::complex<real_t> EvaluateAAA(const AAAResult &r, std::complex<real_t> z)
{
  const auto m = static_cast<std::size_t>(r.zj.size());
  if (m == 0)
  {
    return 0.0;
  }
  std::complex<real_t> num = 0.0, den = 0.0;
  for (std::size_t j = 0; j < m; j++)
  {
    auto diff = z - r.zj(j);
    if (std::abs(diff) < 1.0e-14 * std::max(std::abs(r.zj(j)), real_t{1}))
    {
      return r.fj(j);
    }
    auto inv = real_t{1} / diff;
    num += r.wj(j) * r.fj(j) * inv;
    den += r.wj(j) * inv;
  }
  return num / den;
}

// Run AAA. The samples z must be distinct; F has the same size. The algorithm
// is real-on-real symmetric for real-on-real-axis F (weights and values are real
// up to floating point round-off) but the storage type is std::complex<double>
// so the same routine handles general complex-valued F (e.g. evanescent kₙ).
inline AAAResult RunAAA(const CVector &z, const CVector &F, real_t tol, std::size_t m_max)
{
  AAAResult r;
  const auto M = static_cast<std::size_t>(z.size());
  if (M == 0)
  {
    return r;
  }
#if defined(MFEM_DEBUG)
  // Duplicate sample points produce 1/0 = NaN inside the Loewner build; fail loudly.
  for (std::size_t i = 0; i < M; i++)
  {
    for (std::size_t j = i + 1; j < M; j++)
    {
      MFEM_VERIFY(z(static_cast<long>(i)) != z(static_cast<long>(j)),
                  "AAA sample points must be distinct!");
    }
  }
#endif
  const real_t F_norm = F.cwiseAbs().maxCoeff();
  if (F_norm == 0.0)
  {
    // F is zero — return an empty interpolant; EvaluateAAA returns 0.
    r.converged = true;
    return r;
  }
  const real_t abs_tol = tol * F_norm;

  std::vector<bool> is_support(M, false);
  // Greedy iteration.
  CVector R = CVector::Constant(M, F.mean());
  std::vector<std::size_t> support_indices;
  support_indices.reserve(m_max);
  CVector zj_buf(m_max), fj_buf(m_max);
  CVector wj_buf;
  r.err_history.resize(static_cast<long>(m_max));
  long n_hist = 0;
  for (std::size_t m = 0; m < m_max; m++)
  {
    // Pick the index in {non-support} that maximises |F − R|.
    std::size_t j_pick = 0;
    real_t max_err = -1.0;
    for (std::size_t i = 0; i < M; i++)
    {
      if (is_support[i])
      {
        continue;
      }
      real_t e = std::abs(F(i) - R(i));
      if (e > max_err)
      {
        max_err = e;
        j_pick = i;
      }
    }
    is_support[j_pick] = true;
    support_indices.push_back(j_pick);
    zj_buf(static_cast<long>(m)) = z(j_pick);
    fj_buf(static_cast<long>(m)) = F(j_pick);

    // Build the Loewner matrix on the non-support rows.
    const std::size_t M_J = M - support_indices.size();
    if (M_J == 0)
    {
      // All samples are now support points; trivial perfect fit.
      wj_buf = CVector::Ones(m + 1);
      r.err_history(n_hist++) = 0.0;
      break;
    }
    CMatrix A(M_J, m + 1);
    {
      std::size_t row = 0;
      for (std::size_t i = 0; i < M; i++)
      {
        if (is_support[i])
        {
          continue;
        }
        for (std::size_t k = 0; k <= m; k++)
        {
          auto inv = real_t{1} / (z(i) - zj_buf(static_cast<long>(k)));
          A(row, k) = (F(i) - fj_buf(static_cast<long>(k))) * inv;
        }
        row++;
      }
    }
    Eigen::JacobiSVD<CMatrix> svd(A, Eigen::ComputeFullV);
    wj_buf = svd.matrixV().col(static_cast<long>(m));

    // Update R on all samples (support points: r = F by construction).
    real_t cur_err = 0.0;
    for (std::size_t i = 0; i < M; i++)
    {
      if (is_support[i])
      {
        R(i) = F(i);
        continue;
      }
      std::complex<real_t> num = 0.0, den = 0.0;
      for (std::size_t k = 0; k <= m; k++)
      {
        auto inv = real_t{1} / (z(i) - zj_buf(static_cast<long>(k)));
        num += wj_buf(static_cast<long>(k)) * fj_buf(static_cast<long>(k)) * inv;
        den += wj_buf(static_cast<long>(k)) * inv;
      }
      R(i) = num / den;
      cur_err = std::max(cur_err, std::abs(F(i) - R(i)));
    }
    r.err_history(n_hist++) = cur_err;
    if (cur_err <= abs_tol)
    {
      r.converged = true;
      break;
    }
  }
  r.err_history.conservativeResize(n_hist);

  const auto m_used = static_cast<long>(support_indices.size());
  r.zj = zj_buf.head(m_used);
  r.fj = fj_buf.head(m_used);
  r.wj = wj_buf;
  return r;
}

// Set-valued AAA: fit all columns of F with one barycentric denominator. The returned
// support points and weights define that common denominator; fj is intentionally zero and
// EvaluateAAA must not be used on this result. This is used to obtain basis-covariant
// common poles for a matrix-valued rational fit. Support selection and convergence use the
// maximum row 2-norm, and the stacked Loewner matrix uses every component.
inline AAAResult RunAAA(const CVector &z, const CMatrix &F, real_t tol, std::size_t m_max)
{
  AAAResult r;
  const auto M = static_cast<std::size_t>(z.size());
  const auto N = static_cast<std::size_t>(F.cols());
  MFEM_VERIFY(F.rows() == z.size(), "Set-valued AAA sample-size mismatch!");
  if (M == 0 || N == 0)
  {
    r.converged = true;
    return r;
  }
  real_t F_norm = 0.0;
  for (long i = 0; i < F.rows(); i++)
  {
    F_norm = std::max(F_norm, F.row(i).norm());
  }
  if (F_norm == 0.0)
  {
    r.converged = true;
    return r;
  }
  const real_t abs_tol = tol * F_norm;

  std::vector<bool> is_support(M, false);
  std::vector<std::size_t> support_indices;
  support_indices.reserve(m_max);
  CMatrix R = F.colwise().mean().replicate(static_cast<long>(M), 1);
  CVector zj_buf(m_max), wj_buf;
  r.err_history.resize(static_cast<long>(m_max));
  long n_hist = 0;
  for (std::size_t m = 0; m < m_max; m++)
  {
    std::size_t j_pick = 0;
    real_t max_err = -1.0;
    for (std::size_t i = 0; i < M; i++)
    {
      if (!is_support[i])
      {
        const real_t e = (F.row(static_cast<long>(i)) - R.row(static_cast<long>(i))).norm();
        if (e > max_err)
        {
          max_err = e;
          j_pick = i;
        }
      }
    }
    is_support[j_pick] = true;
    support_indices.push_back(j_pick);
    zj_buf(static_cast<long>(m)) = z(static_cast<long>(j_pick));

    const std::size_t M_J = M - support_indices.size();
    if (M_J == 0)
    {
      wj_buf = CVector::Ones(static_cast<long>(m + 1));
      r.err_history(n_hist++) = 0.0;
      break;
    }
    CMatrix A(static_cast<long>(M_J * N), static_cast<long>(m + 1));
    std::size_t sample_row = 0;
    for (std::size_t i = 0; i < M; i++)
    {
      if (is_support[i])
      {
        continue;
      }
      for (std::size_t c = 0; c < N; c++)
      {
        const long row = static_cast<long>(sample_row * N + c);
        for (std::size_t k = 0; k <= m; k++)
        {
          const auto jk = support_indices[k];
          A(row, static_cast<long>(k)) =
              (F(static_cast<long>(i), static_cast<long>(c)) -
               F(static_cast<long>(jk), static_cast<long>(c))) /
              (z(static_cast<long>(i)) - z(static_cast<long>(jk)));
        }
      }
      sample_row++;
    }
    Eigen::JacobiSVD<CMatrix> svd(A, Eigen::ComputeFullV);
    wj_buf = svd.matrixV().col(static_cast<long>(m));

    real_t cur_err = 0.0;
    for (std::size_t i = 0; i < M; i++)
    {
      if (is_support[i])
      {
        R.row(static_cast<long>(i)) = F.row(static_cast<long>(i));
        continue;
      }
      std::complex<real_t> den = 0.0;
      CRowVector num = CRowVector::Zero(static_cast<long>(N));
      for (std::size_t k = 0; k <= m; k++)
      {
        const auto jk = support_indices[k];
        const auto term = wj_buf(static_cast<long>(k)) /
                          (z(static_cast<long>(i)) - z(static_cast<long>(jk)));
        den += term;
        num += term * F.row(static_cast<long>(jk));
      }
      R.row(static_cast<long>(i)) = num / den;
      cur_err = std::max(
          cur_err, (F.row(static_cast<long>(i)) - R.row(static_cast<long>(i))).norm());
    }
    r.err_history(n_hist++) = cur_err;
    if (cur_err <= abs_tol)
    {
      r.converged = true;
      break;
    }
  }
  r.err_history.conservativeResize(n_hist);
  r.zj = zj_buf.head(static_cast<long>(support_indices.size()));
  r.fj = CVector::Zero(r.zj.size());
  r.wj = wj_buf;
  return r;
}

// Extract the polynomial quotient, poles, and residues from an AAA result.
//
// Clear the barycentric denominators in the affine-normalized coordinate
// x = (z-center)/scale, trim roundoff-level leading coefficients, and divide the resulting
// numerator by denominator. The poles are the roots of that same trimmed denominator,
// found from its companion pencil; residues come from the retained remainder R as
// scale*R(xₖ)/D'(xₖ). Keeping division, root extraction, and residue evaluation on one
// polynomial representation is essential when trimming lowers the denominator degree.
inline AAAPoleResidue AAAToPoleResidue(const AAAResult &r)
{
  AAAPoleResidue out;
  const auto m = r.zj.size();
  if (m == 0)
  {
    return out;
  }
  // Clear the barycentric denominators in the dimensionless coordinate
  // x = (z-center)/scale, where the support points are O(1):
  //
  //   N(x) = Σⱼ wⱼ (fⱼ-f_center) ∏ₗ₍ₗ≠ⱼ₎ (x-xₗ),
  //   D(x) = Σⱼ wⱼ              ∏ₗ₍ₗ≠ⱼ₎ (x-xₗ).
  //
  // Centering both z and f avoids cancellation from a large translation. Their leading
  // coefficients are Σw(f-f_center) and Σw, respectively. In particular, Σw ≈ 0 lowers
  // deg(D); it does NOT make the interpolant strictly proper. Coefficients below are stored
  // low-degree first.
  const std::complex<real_t> center = r.zj.mean();
  const std::complex<real_t> f_center = r.fj.mean();
  real_t support_scale = 0.0;
  CVector xj(m);
  for (long j = 0; j < m; j++)
  {
    support_scale = std::max(support_scale, std::abs(r.zj(j) - center));
  }
  if (support_scale == 0.0)
  {
    support_scale = 1.0;
  }
  for (long j = 0; j < m; j++)
  {
    xj(j) = (r.zj(j) - center) / support_scale;
  }
  out.polynomial_center = center;
  out.polynomial_scale = support_scale;

  std::vector<std::complex<real_t>> numerator(static_cast<std::size_t>(m), 0.0);
  std::vector<std::complex<real_t>> denominator(static_cast<std::size_t>(m), 0.0);
  for (long j = 0; j < m; j++)
  {
    std::vector<std::complex<real_t>> factor{1.0};
    for (long l = 0; l < m; l++)
    {
      if (l == j)
      {
        continue;
      }
      std::vector<std::complex<real_t>> next(factor.size() + 1, 0.0);
      for (std::size_t k = 0; k < factor.size(); k++)
      {
        next[k] -= xj(l) * factor[k];
        next[k + 1] += factor[k];
      }
      factor = std::move(next);
    }
    for (std::size_t k = 0; k < factor.size(); k++)
    {
      numerator[k] += r.wj(j) * (r.fj(j) - f_center) * factor[k];
      denominator[k] += r.wj(j) * factor[k];
    }
  }
  // In powers of dimensionless x, coefficients within each polynomial have comparable
  // units, so one relative trimming criterion remains meaningful across each vector.
  auto trim_leading_zeros = [m](std::vector<std::complex<real_t>> &p)
  {
    real_t scale = 0.0;
    for (const auto &c : p)
    {
      scale = std::max(scale, std::abs(c));
    }
    if (scale == 0.0)
    {
      p.clear();
      return;
    }
    const real_t tol =
        64.0 * std::numeric_limits<real_t>::epsilon() * std::max<long>(m, 1) * scale;
    while (!p.empty() && std::abs(p.back()) <= tol)
    {
      p.pop_back();
    }
  };
  const auto untrimmed_denominator = denominator;
  trim_leading_zeros(denominator);
  MFEM_VERIFY(!denominator.empty(), "AAA interpolant has an identically zero denominator!");
  // The centered numerator absorbs -f_center*D at every degree, so a denominator
  // coefficient dropped by trimming leaves a -f_center*d_k centering artifact in the
  // numerator's top coefficients. Transfer f_center*d_k back before trimming the
  // numerator: the resulting representation is r*(D/D_trimmed), a relative perturbation
  // at the trimming tolerance. Without it the division turns the artifact into a
  // polynomial quotient and pole of size ~1/tol whose cancellation costs |q|*eps at
  // every evaluation away from the support points.
  for (std::size_t k = denominator.size(); k < untrimmed_denominator.size(); k++)
  {
    numerator[k] += f_center * untrimmed_denominator[k];
  }
  trim_leading_zeros(numerator);

  auto remainder = numerator;
  std::vector<std::complex<real_t>> quotient;
  if (numerator.size() >= denominator.size())
  {
    quotient.assign(numerator.size() - denominator.size() + 1, 0.0);
    const long degree_den = static_cast<long>(denominator.size()) - 1;
    for (long k = static_cast<long>(quotient.size()) - 1; k >= 0; k--)
    {
      const auto q = remainder[static_cast<std::size_t>(degree_den + k)] /
                     denominator[static_cast<std::size_t>(degree_den)];
      quotient[static_cast<std::size_t>(k)] = q;
      for (long j = 0; j <= degree_den; j++)
      {
        remainder[static_cast<std::size_t>(j + k)] -=
            q * denominator[static_cast<std::size_t>(j)];
      }
    }
    // The cancelled high-order entries retain division roundoff and are not part of the
    // mathematical remainder. Dropping them is especially important when evaluating at a
    // large-magnitude pole produced by a small leading denominator coefficient.
    remainder.resize(static_cast<std::size_t>(degree_den));
    trim_leading_zeros(quotient);
  }

  // Restore the function centering while coefficients still share the same units. Use the
  // scale from before the addition so a proper rational whose shifted quotient is
  // -f_center is recognized as having no polynomial quotient despite roundoff.
  real_t quotient_scale = std::abs(f_center);
  for (const auto &c : quotient)
  {
    quotient_scale = std::max(quotient_scale, std::abs(c));
  }
  if (quotient.empty())
  {
    quotient.push_back(f_center);
  }
  else
  {
    quotient[0] += f_center;
  }
  const real_t quotient_tol =
      64.0 * std::numeric_limits<real_t>::epsilon() * std::max<long>(m, 1) * quotient_scale;
  while (!quotient.empty() && std::abs(quotient.back()) <= quotient_tol)
  {
    quotient.pop_back();
  }

  // Retain q in the normalized coordinate. Expanding q((z-center)/scale) into powers of
  // physical z would immediately reintroduce the large, mutually cancelling coefficients
  // that the affine normalization above was chosen to avoid.
  out.polynomial.resize(static_cast<long>(quotient.size()));
  for (long k = 0; k < out.polynomial.size(); k++)
  {
    out.polynomial(k) = quotient[static_cast<std::size_t>(k)];
  }

  const auto evaluate_polynomial =
      [](const std::vector<std::complex<real_t>> &p, std::complex<real_t> x)
  {
    std::complex<real_t> value = 0.0;
    for (auto it = p.rbegin(); it != p.rend(); ++it)
    {
      value = value * x + *it;
    }
    return value;
  };
  const auto evaluate_polynomial_derivative =
      [](const std::vector<std::complex<real_t>> &p, std::complex<real_t> x)
  {
    std::complex<real_t> value = 0.0;
    for (std::size_t k = p.size(); k-- > 1;)
    {
      value = value * x + static_cast<real_t>(k) * p[k];
    }
    return value;
  };

  // Solve the companion pencil for the roots of the trimmed denominator in x. Its
  // dimension is exactly deg(D), so a degree-deficient denominator introduces no
  // artificial infinite eigenvalues to classify. Scale the coefficients before forming
  // the pencil so its coefficient row is O(1).
  const long degree_den = static_cast<long>(denominator.size()) - 1;
  std::vector<std::complex<real_t>> x_poles(static_cast<std::size_t>(degree_den));
  if (degree_den == 1)
  {
    // Avoid sending the scalar pencil through QZ. A retained leading coefficient can be
    // near the trimming threshold, making the root very large; direct division preserves
    // substantially more relative accuracy in the resulting pole-polynomial cancellation.
    x_poles[0] = -denominator[0] / denominator[1];
  }
  else if (degree_den > 1)
  {
    real_t coefficient_scale = 0.0;
    for (const auto &coefficient : denominator)
    {
      coefficient_scale = std::max(coefficient_scale, std::abs(coefficient));
    }
    MFEM_VERIFY(coefficient_scale > 0.0, "AAA denominator has zero coefficient scale!");

    CMatrix A_geig = CMatrix::Zero(degree_den, degree_den);
    CMatrix B_geig = CMatrix::Identity(degree_den, degree_den);
    for (long j = 0; j + 1 < degree_den; j++)
    {
      A_geig(j, j + 1) = 1.0;
    }
    for (long j = 0; j < degree_den; j++)
    {
      A_geig(degree_den - 1, j) =
          -denominator[static_cast<std::size_t>(j)] / coefficient_scale;
    }
    B_geig(degree_den - 1, degree_den - 1) =
        denominator[static_cast<std::size_t>(degree_den)] / coefficient_scale;

    // The companion pencil is solved in double precision (zggev_ is double only).
    Eigen::MatrixXcd A_d = A_geig.cast<std::complex<double>>();
    Eigen::MatrixXcd B_d = B_geig.cast<std::complex<double>>();
    char jobvl = 'N', jobvr = 'N';
    int n = static_cast<int>(degree_den);
    int lwork = 4 * n;
    std::vector<std::complex<double>> alpha(n), beta(n), work(lwork);
    std::vector<double> rwork(8 * n);
    std::complex<double> vl_dummy = 0.0, vr_dummy = 0.0;
    int ldvl = 1, ldvr = 1, info = 0;
    zggev_(&jobvl, &jobvr, &n, A_d.data(), &n, B_d.data(), &n, alpha.data(), beta.data(),
           &vl_dummy, &ldvl, &vr_dummy, &ldvr, work.data(), &lwork, rwork.data(), &info);
    MFEM_VERIFY(info == 0, "zggev failed with info = " << info);
    for (int k = 0; k < n; k++)
    {
      MFEM_VERIFY(std::abs(beta[static_cast<std::size_t>(k)]) > 0.0,
                  "AAA denominator companion pencil produced an infinite root!");
      x_poles[static_cast<std::size_t>(k)] = static_cast<std::complex<real_t>>(
          alpha[static_cast<std::size_t>(k)] / beta[static_cast<std::size_t>(k)]);
    }
  }

  out.poles.resize(degree_den);
  out.residues.resize(degree_den);
  for (long k = 0; k < degree_den; k++)
  {
    const auto x_pole = x_poles[static_cast<std::size_t>(k)];
    const auto pole = center + support_scale * x_pole;
    const auto denominator_derivative = evaluate_polynomial_derivative(denominator, x_pole);
    MFEM_VERIFY(std::isfinite(pole.real()) && std::isfinite(pole.imag()),
                "AAA pole extraction produced a non-finite pole!");
    MFEM_VERIFY(std::abs(denominator_derivative) > 0.0,
                "AAA pole extraction encountered a multiple denominator root!");
    out.poles(k) = pole;
    out.residues(k) =
        support_scale * evaluate_polynomial(remainder, x_pole) / denominator_derivative;
  }
  return out;
}

// Evaluate the polynomial-plus-pole–residue partial-fraction form. Used in tests.
inline std::complex<real_t> EvaluatePoleResidue(const AAAPoleResidue &pr,
                                                std::complex<real_t> z)
{
  const std::complex<real_t> x = (z - pr.polynomial_center) / pr.polynomial_scale;
  std::complex<real_t> sum = 0.0;
  for (long k = pr.polynomial.size(); k-- > 0;)
  {
    sum = sum * x + pr.polynomial(k);
  }
  for (long k = 0; k < pr.poles.size(); k++)
  {
    sum += pr.residues(k) / (z - pr.poles(k));
  }
  return sum;
}

}  // namespace palace::utils

#endif  // PALACE_UTILS_AAA_HPP
