// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "romoperator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <string_view>
#include <tuple>
#include <utility>
#include <mfem.hpp>
#include "fem/bilinearform.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "linalg/operator.hpp"
#include "linalg/orthog.hpp"
#include "linalg/rap.hpp"
#include "models/floquetportoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/aaa.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/filesystem.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/permittivitymodel.hpp"
#include "utils/tablecsv.hpp"
#include "utils/timer.hpp"
#include "utils/units.hpp"

extern "C"
{
  void zggev_(char *, char *, int *, std::complex<double> *, int *, std::complex<double> *,
              int *, std::complex<double> *, std::complex<double> *, std::complex<double> *,
              int *, std::complex<double> *, int *, std::complex<double> *, int *, double *,
              int *);
  void dgeev_(char *, char *, int *, double *, int *, double *, double *, double *, int *,
              double *, int *, double *, int *, int *);
}

namespace palace
{

using namespace std::complex_literals;

namespace
{

constexpr auto ORTHOG_TOL = 1.0e-12;
constexpr std::size_t WAVEPORT_AAA_ORDER_MAX = 12;
constexpr double WAVEPORT_SYNTHESIS_RANK_TOL_MAX = 1.0e-6;
// Cross-section EVP tolerances for sampling kₙ(ω)/M(ω) during synthesis, decoupled from the
// user's EigenTol/KSPTol so the fit is not resolved below the port-mode accuracy floor
// (fitting eigensolver noise makes the synthesized pencil MPI-partition dependent). The fit
// and rank tolerances below are floored at WAVEPORT_SYNTHESIS_EIG_TOL to match.
constexpr double WAVEPORT_SYNTHESIS_EIG_TOL = 1.0e-11;
constexpr double WAVEPORT_SYNTHESIS_KSP_TOL = 1.0e-12;
// Wave-port modal-correction synthesis subspace: band samples used to build the per-port
// subspace Q (each is one small cross-section EVP solve), and a rank cap (r(r+1)/2 scalar
// fits follow). The modal correction is low-rank for tested TM/hybrid modes (iris resolves
// at rank 6), so these are generous headroom, not tuned limits; the realized residual below
// reports whether the resulting circuit actually meets tolerance.
constexpr int WAVEPORT_SYNTHESIS_SUBSPACE_SAMPLES = 16;
constexpr int WAVEPORT_SYNTHESIS_SUBSPACE_RANK_MAX = 12;
// Rank floor for signed auxiliary residue factorizations. The previous 3e-3 cutoff dropped
// physical directions in modal-correction and boundary-mass residues, changing the realized
// Schur complement by percent-level amounts. A 1e-6 floor retains those directions while
// avoiding rank decisions in the numerical tail when AdaptiveTol is much tighter.
constexpr double WAVEPORT_SYNTHESIS_AUX_RANK_TOL = 1.0e-6;
// Absolute floor for a modal-correction residue part, guarding the phase-noise Im(Q_p Q_qᵀ)
// (machine-eps) from spending aux states. Significance itself is measured by the part's
// in-band contribution ‖part‖/dist(p, band) against max_ω ‖M(ω)‖, not the pole's own
// residue norm (a far pole's residue can be O(10-100)×W via near-cancellation with the poly
// part).
constexpr double WAVEPORT_SYNTHESIS_MODAL_PART_FLOOR = 1.0e-10;
// Chebyshev nodes of the fits of the frequency-dependent PML terms, and of the independent
// grid to check them.
constexpr int PML_FIT_SAMPLES = 30, PML_CHECK_SAMPLES = 20;
// Index of `target` in `labels`, or -1 when absent. Used to address rows of the
// synthesized matrices by their node label.
inline long LabelIndex(const std::vector<std::string> &labels, const std::string &target)
{
  auto it = std::ranges::find(labels, target);
  return (it == labels.end()) ? -1 : static_cast<long>(std::distance(labels.begin(), it));
}

// Shared sampling grids for the synthesis dispersion fits. Fit grids use
// Chebyshev–Gauss–Lobatto nodes (endpoints included, well-conditioned LSQ); dense
// validation grids use Chebyshev–Gauss (interior) nodes, which interlace the CGL fit
// nodes so validation points never coincide with fit points.
inline std::vector<double> SampleChebyshevLobatto(double w_lo, double w_hi, int n)
{
  const double w_mid = 0.5 * (w_lo + w_hi), w_half = 0.5 * (w_hi - w_lo);
  std::vector<double> ws(n);
  if (n == 1)
  {
    ws[0] = w_mid;
    return ws;
  }
  for (int i = 0; i < n; i++)
  {
    ws[i] = w_mid - w_half * std::cos(std::numbers::pi * i / (n - 1));
  }
  return ws;
}

inline std::vector<double> SampleChebyshevGauss(double w_lo, double w_hi, int n)
{
  const double w_mid = 0.5 * (w_lo + w_hi), w_half = 0.5 * (w_hi - w_lo);
  std::vector<double> ws(n);
  for (int j = 0; j < n; j++)
  {
    ws[j] = w_mid - w_half * std::cos(std::numbers::pi * (2 * j + 1) / (2.0 * n));
  }
  return ws;
}

// Complex LSQ quadratic fit y(ω) ≈ c0 + c1·ω + c2·ω² on the given nodes (real inputs
// come through with zero imaginary parts and produce real coefficients).
// With weights, each row is divided by its weight (a weighted least-squares fit).
inline Eigen::Vector3cd FitQuadratic(const std::vector<double> &omegas,
                                     const Eigen::VectorXcd &y,
                                     const std::vector<double> &weights = {})
{
  const auto n = static_cast<long>(omegas.size());
  Eigen::MatrixXcd vandermonde(n, 3);
  Eigen::VectorXcd rhs = y;
  for (long i = 0; i < n; i++)
  {
    const double w = omegas[static_cast<std::size_t>(i)];
    const double s = weights.empty() ? 1.0 : weights[static_cast<std::size_t>(i)];
    vandermonde(i, 0) = 1.0 / s;
    vandermonde(i, 1) = w / s;
    vandermonde(i, 2) = w * w / s;
    rhs(i) /= s;
  }
  return vandermonde.colPivHouseholderQr().solve(rhs);
}

// The pointwise scale of the fit residual of f at ω: |f(ω)|, floored at a fraction of
// max |f| over the band so that a zero of f does not demand an exact fit there.
constexpr double SCALAR_FIT_SCALE_FLOOR = 1.0e-8;
inline double PointwiseScale(std::complex<double> f, double f_max)
{
  return std::max(std::abs(f), SCALAR_FIT_SCALE_FLOOR * f_max);
}

// AAA rational fit of a residual sampled on the fit grid, with the synthesis tolerance
// converted from "relative to the full function" (scale = max |truth| on the grid) to
// AAA's internal "relative to max |residual|" convention.
inline utils::AAAPoleResidue FitResidualPoles(const std::vector<double> &omegas,
                                              const Eigen::VectorXcd &residual, double tol,
                                              double truth_scale, std::size_t order_max)
{
  const auto n = static_cast<long>(omegas.size());
  Eigen::VectorXcd z(n);
  for (long i = 0; i < n; i++)
  {
    z(i) = omegas[static_cast<std::size_t>(i)];
  }
  const double aaa_tol_rel =
      (truth_scale > 0.0)
          ? tol * truth_scale / std::max(residual.cwiseAbs().maxCoeff(), 1.0e-300)
          : tol;
  auto aaa = utils::RunAAA(z, residual, aaa_tol_rel, std::max<std::size_t>(order_max, 1));
  return utils::AAAToPoleResidue(aaa);
}

// Unpack an AAAPoleResidue into the std::vector storage used by WavePortAuxBlock.
inline std::pair<std::vector<std::complex<double>>, std::vector<std::complex<double>>>
ToPoleResidueVectors(const utils::AAAPoleResidue &pr)
{
  std::vector<std::complex<double>> poles(pr.poles.data(),
                                          pr.poles.data() + pr.poles.size());
  std::vector<std::complex<double>> residues(pr.residues.data(),
                                             pr.residues.data() + pr.residues.size());
  return {std::move(poles), std::move(residues)};
}

// Fold the centered polynomial quotient from an AAA conversion into the quadratic
// synthesis pencil. Higher-degree quotients cannot be represented by K + iωC − ω²M and
// must not be silently discarded.
inline void FoldAAAPolynomialIntoQuadratic(const utils::AAAPoleResidue &pr,
                                           std::complex<double> &a0,
                                           std::complex<double> &a1,
                                           std::complex<double> &a2)
{
  MFEM_VERIFY(pr.polynomial.size() <= 3,
              "AAA polynomial quotient has degree "
                  << pr.polynomial.size() - 1
                  << ", which cannot be represented by a quadratic synthesis pencil!");
  MFEM_VERIFY(pr.polynomial_scale > 0.0,
              "AAA polynomial quotient must have a positive affine scale!");

  const std::complex<double> q0 = pr.polynomial.size() > 0 ? pr.polynomial(0) : 0.0;
  const std::complex<double> q1 = pr.polynomial.size() > 1 ? pr.polynomial(1) : 0.0;
  const std::complex<double> q2 = pr.polynomial.size() > 2 ? pr.polynomial(2) : 0.0;
  const double inverse_scale = 1.0 / pr.polynomial_scale;

  // AAA stores q in x = (ω-ωc)/s. Equivalently, x = ω/s-ω̂c with the nondimensional
  // center ω̂c = ωc/s. Compose q0+q1*x+q2*x² analytically into powers of the physical
  // omega used by the existing synthesis pencil; do not first expand it into an
  // ill-conditioned temporary vector of physical-omega monomial coefficients.
  const std::complex<double> nondimensional_center = pr.polynomial_center * inverse_scale;
  a0 +=
      q0 - q1 * nondimensional_center + q2 * nondimensional_center * nondimensional_center;
  a1 += (q1 - 2.0 * q2 * nondimensional_center) * inverse_scale;
  a2 += q2 * inverse_scale * inverse_scale;
}

// Evaluate the complex synthesis model α₀ + α₁ω + α₂ω² + Σₖ rₖ/(ω − pₖ).
inline std::complex<double> EvaluatePolyPlusPoles(std::complex<double> a0,
                                                  std::complex<double> a1,
                                                  std::complex<double> a2,
                                                  const utils::AAAPoleResidue &pr, double w)
{
  std::complex<double> val = a0 + a1 * w + a2 * w * w;
  for (long k = 0; k < pr.poles.size(); k++)
  {
    val += pr.residues(k) / (std::complex<double>(w, 0.0) - pr.poles(k));
  }
  return val;
}

// Projections onto the real basis V for the new basis dimension n0 -> n: rows [i0, n) of
// Vᵀ x for real vectors x, given or an operator applied to a basis vector, stored in the
// real or imaginary parts of complex columns, replicated on every process. The operators
// are applied in groups, the inner products of a group with the basis are computed in one
// pass over it, and all are summed over the processes in one reduction.
class BasisProjection
{
private:
  struct Column
  {
    const Operator *A;  // Applied to x if not null
    const Vector *x;
    int i0;
    std::complex<double> *out;  // Row i0
    bool imag;
  };
  const std::vector<Vector> &V;
  const int n0, n;
  std::vector<Column> columns;
  std::vector<Eigen::MatrixXcd *> symmetric;

public:
  BasisProjection(const std::vector<Vector> &V, int n0)
    : V(V), n0(n0), n(static_cast<int>(V.size()))
  {
    MFEM_VERIFY(0 <= n0 && n0 <= n, "Invalid dimensions in PROM projection!");
  }

  void Add(const Operator *A, const Vector &x, int i0, std::complex<double> *out, bool imag)
  {
    columns.push_back({A, &x, i0, out, imag});
  }

  // Update Ar = Vᴴ A V. Without symmetry the lower-left block (rows [n0, n), columns
  // [0, n0)) is computed directly, so this works for Hermitian, anti-symmetric, or general
  // operators.
  void AddOperator(const ComplexOperator &A, Eigen::MatrixXcd &Ar, bool sym)
  {
    MFEM_VERIFY(A.Real() || A.Imag(), "Invalid zero ComplexOperator for PROM projection!");
    MFEM_VERIFY(Ar.rows() == n && Ar.cols() == n, "Invalid dimensions in PROM projection!");
    Ar.rightCols(n - n0).setZero();
    if (sym)
    {
      symmetric.push_back(&Ar);
    }
    else
    {
      Ar.bottomLeftCorner(n - n0, n0).setZero();
    }
    for (bool imag : {false, true})
    {
      if (const auto *Ap = imag ? A.Imag() : A.Real())
      {
        for (int j = sym ? n0 : 0; j < n; j++)
        {
          const int i0 = (j < n0) ? n0 : 0;
          Add(Ap, V[j], i0, &Ar(i0, j), imag);
        }
      }
    }
  }

  // Update rows [n0, n) of Vᴴ b, starting at out.
  void AddVector(const ComplexVector &b, std::complex<double> *out)
  {
    Add(nullptr, b.Real(), n0, out, false);
    Add(nullptr, b.Imag(), n0, out, true);
  }

  void Compute(MPI_Comm comm) const
  {
    constexpr std::size_t max_group = 8;
    std::vector<Vector> Z;  // Operator applications of a group
    std::vector<double> H;
    std::vector<std::size_t> offset;
    for (std::size_t c0 = 0; c0 < columns.size(); c0 += max_group)
    {
      const std::size_t c1 = std::min(columns.size(), c0 + max_group);
      Z.resize(std::max(Z.size(), c1 - c0));
      std::vector<const Vector *> Y;
      int i0 = n;
      for (std::size_t c = c0; c < c1; c++)
      {
        const auto &col = columns[c];
        Y.push_back(col.x);
        if (col.A)
        {
          auto &z = Z[c - c0];
          z.SetSize(col.x->Size());
          z.UseDevice(true);
          col.A->Mult(*col.x, z);
          Y.back() = &z;
        }
        i0 = std::min(i0, col.i0);
      }
      const auto m = static_cast<std::size_t>(n - i0), k = H.size();
      H.resize(k + m * Y.size());
      linalg::LocalDots(std::span<const Vector>(V.data() + i0, m), Y, H.data() + k);
      for (std::size_t c = c0; c < c1; c++)
      {
        offset.push_back(k + (c - c0) * m + (columns[c].i0 - i0));
      }
    }
    MFEM_VERIFY(H.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
                "Too many projections onto the PROM basis in one reduction!");
    Mpi::GlobalSum(static_cast<int>(H.size()), H.data(), comm);
    for (std::size_t c = 0; c < columns.size(); c++)
    {
      const auto &col = columns[c];
      for (int i = 0; i < n - col.i0; i++)
      {
        const double h = H[offset[c] + i];
        if (col.imag)
        {
          col.out[i].imag(h);
        }
        else
        {
          col.out[i].real(h);
        }
      }
    }
    for (auto *Ar : symmetric)
    {
      Ar->bottomLeftCorner(n - n0, n0) = Ar->topRightCorner(n0, n - n0).transpose();
    }
  }
};

// Vᴴ b of complex vectors b, one column each.
Eigen::MatrixXcd ProjectVectors(MPI_Comm comm, const std::vector<Vector> &V,
                                std::initializer_list<const ComplexVector *> b)
{
  Eigen::MatrixXcd B(V.size(), b.size());
  BasisProjection proj(V, 0);
  for (Eigen::Index l = 0; const auto *x : b)
  {
    proj.AddVector(*x, B.col(l++).data());
  }
  proj.Compute(comm);
  return B;
}

inline void ComputeMRI(const Eigen::MatrixXcd &R, Eigen::VectorXcd &q)
{
  // Compute the coefficients of the minimal rational interpolation (MRI):
  // u = [sum_i u_i q_i / (z - z_i)] / [sum_i q_i / (z - z_i)]. The coefficients are given
  // by the right singular vector of R corresponding to the minimum singular value, skipping
  // those below the orthogonalization tolerance relative to the largest one (R is then rank
  // deficient, for example with a sample in the span of the previous ones), with a warning.
  const auto S = R.rows();
  MFEM_ASSERT(S > 0 && R.cols() == S, "Invalid dimension mismatch when computing MRI!");
  Eigen::JacobiSVD<Eigen::MatrixXcd, Eigen::ComputeFullV> svd;
  svd.compute(R);
  const auto &sigma = svd.singularValues();
  auto m = S - 1;
  while (m > 0 && sigma[m] < ORTHOG_TOL * sigma[0])
  {
    m--;
  }
  if (const auto k = S - 1 - m; k > 0)
  {
    Mpi::Warning("Minimal rational interpolation encountered a rank-deficient matrix: {:d} "
                 "of its {:d} singular values {} below {:.0e} σ[0], down to σ[{:d}] = "
                 "{:.3e} (σ[0] = {:.3e}). This can indicate that the adaptive "
                 "interpolation is near the accuracy limit of the HDM solves; if adaptive "
                 "convergence is poor, try tightening "
                 "config[\"Solver\"][\"Linear\"][\"Tol\"] or using a looser "
                 "config[\"Solver\"][\"Driven\"][\"AdaptiveTol\"].\n",
                 k, S, (k == 1) ? "is" : "are", ORTHOG_TOL, S - 1, sigma[S - 1], sigma[0]);
  }
  q = svd.matrixV().col(m);
}

}  // namespace

std::vector<Eigen::MatrixXd> ProjectSymmetricOperators(MPI_Comm comm,
                                                       const std::vector<Vector> &V,
                                                       std::span<const Operator *const> A)
{
  // The lower triangle, one operator at a time, which bounds the temporary storage.
  const auto n = static_cast<Eigen::Index>(V.size());
  std::vector<Eigen::MatrixXd> result;
  Eigen::MatrixXcd Ar(n, n);
  for (const auto *At : A)
  {
    BasisProjection proj(V, 0);
    for (Eigen::Index j = 0; j < n; j++)
    {
      proj.Add(At, V[j], static_cast<int>(j), &Ar(j, j), false);
    }
    proj.Compute(comm);
    auto &R = result.emplace_back(Ar.real());
    R.triangularView<Eigen::StrictlyUpper>() = R.transpose().eval();
  }
  return result;
}

bool SolveReducedSystem(MPI_Comm comm, const Eigen::MatrixXcd &A, Eigen::MatrixXcd &B)
{
  Eigen::MatrixXcd X = A.partialPivLu().solve(B);
  // The tolerance has headroom over the round-off of the residual itself at small n.
  const double tol =
      std::max<Eigen::Index>(A.rows(), 16) * std::numeric_limits<double>::epsilon();
  // ‖A‖∞ within √2 from the real and imaginary parts, cheaper than every |aᵢⱼ|.
  const double norm_A =
      (A.real().cwiseAbs() + A.imag().cwiseAbs()).rowwise().sum().maxCoeff();
  const Eigen::MatrixXd error = (B - A * X).cwiseAbs();
  const Eigen::RowVectorXd bound =
      norm_A * X.cwiseAbs().colwise().maxCoeff() + B.cwiseAbs().colwise().maxCoeff();
  // Not finite, also if the residual overflows, or inaccurate (a NaN residual fails).
  bool use_qr = !X.allFinite() || !bound.allFinite() ||
                !(error.array() <= (tol * bound).replicate(error.rows(), 1).array()).all();
  Mpi::GlobalOr(1, &use_qr, comm);
  if (use_qr)
  {
    X = A.fullPivHouseholderQr().solve(B);
  }
  B = std::move(X);
  return use_qr;
}

void MinimalRationalInterpolation::AddSolutionSample(double omega,
                                                     const Eigen::VectorXcd &c)
{
  // Compute the coefficients for the minimal rational interpolation of the state u = V c
  // used as an error indicator. The complex-valued snapshot matrix U = [{u_i, (iω) u_i}] is
  // stored by its QR decomposition, computed from the coefficients since V is orthonormal.
  MFEM_VERIFY(std::ranges::find(z, omega) == z.end(),
              "Minimal rational interpolation sample at a support point (the same "
              "frequency added twice)!");
  const auto S = static_cast<Eigen::Index>(z.size());
  const auto m = std::max(Q.rows(), 2 * c.size());
  Eigen::VectorXcd x = Eigen::VectorXcd::Zero(m);
  x(Eigen::seqN(0, c.size(), 2)) = c;
  x(Eigen::seqN(1, c.size(), 2)) = (1i * omega) * c;
  const double x_norm = x.norm();
  MFEM_VERIFY(std::isfinite(x_norm),
              "Minimal rational interpolation sample is not finite!");
  Q.conservativeResizeLike(Eigen::MatrixXcd::Zero(m, S + 1));
  R.conservativeResizeLike(Eigen::MatrixXcd::Zero(S + 1, S + 1));
  for (int pass = 0; pass < 2; pass++)  // CGS2
  {
    const Eigen::VectorXcd h = Q.leftCols(S).adjoint() * x;
    x -= Q.leftCols(S) * h;
    R.col(S).head(S) += h;
  }
  // The snapshot at a new frequency can be in the span of the previous ones, to the
  // orthogonalization tolerance: the snapshot matrix is then rank deficient, as for samples
  // of a rational function with few poles, or samples dominated by the same few high-Q
  // modes. The sample still adds a support point, which FindMaxError does not return again,
  // but no direction: its column of Q and its diagonal entry of R stay zero, and ComputeMRI
  // skips the zero singular value of R.
  if (const double x_rem = x.norm(); x_rem > ORTHOG_TOL * x_norm)
  {
    R(S, S) = x_rem;
    Q.col(S) = x / x_rem;
  }
  ComputeMRI(R, q);
  z.push_back(omega);
}

double MinimalRationalInterpolation::FindMaxError(MPI_Comm comm) const
{
  return FindMaxError(comm, {}, {});
}

double MinimalRationalInterpolation::FindMaxError(
    MPI_Comm comm, const std::vector<std::pair<double, double>> &exclude,
    const std::vector<double> &candidates) const
{
  // Return an estimate for argmax_z ||u(z) - V y(z)|| as argmin_z |Q(z)| with Q(z) =
  // sum_i q_z / (z - z_i) (denominator of the barycentric interpolation of u), on a uniform
  // grid over the sampled range. |Q| is taken as infinite where it is not finite (at the
  // support points), and ties go to the smaller z.
  BlockTimer bt(Timer::CONSTRUCT_PROM);
  MFEM_VERIFY(z.size() >= 2, "Maximum error can only be found once two sample points have "
                             "been added to the PROM to define the parameter domain!");
  const double start = *std::ranges::min_element(z);
  const double end = *std::ranges::max_element(z);
  Eigen::Map<const Eigen::VectorXd> z_map(z.data(), z.size());
  auto AbsQ = [&](double z_sample)
  { return std::abs((q.array() / (z_map.array() - z_sample)).sum()); };

  // Number of uniformly spaced sample points for brute-force minimization of |Q(z)|. TODO:
  // Consider making configurable or scaling with the parameter range, so that it is e.g.
  // always 1 kHz.
  constexpr int nr_sample = 1000000;
  const double delta = (end - start) / nr_sample;

  // With a communicator, each process scans a contiguous part of the grid.
  int i_begin = 0, i_end = nr_sample + 1;
  if (comm != MPI_COMM_NULL)
  {
    const long np = Mpi::Size(comm), rank = Mpi::Rank(comm);
    i_begin = static_cast<int>((nr_sample + 1L) * rank / np);
    i_end = static_cast<int>((nr_sample + 1L) * (rank + 1) / np);
  }
  double best_v = std::numeric_limits<double>::infinity();
  int best_i = i_begin;
  std::size_t k = 0;
  for (int i = i_begin; i < i_end; i++)
  {
    // Index the points rather than accumulate delta, which can be below the spacing of
    // doubles near z. A value which is not finite is never smaller.
    const double z_sample = start + i * delta;
    while (k < exclude.size() && exclude[k].second < z_sample)
    {
      k++;
    }
    if (k < exclude.size() && exclude[k].first <= z_sample)
    {
      continue;
    }
    const double v = AbsQ(z_sample);
    if (v < best_v)
    {
      best_v = v;
      best_i = i;
    }
  }
  if (comm != MPI_COMM_NULL)
  {
    Mpi::GlobalMinLoc(1, &best_v, &best_i, comm);
  }
  double z_best = start + best_i * delta;
  for (auto z_sample : candidates)
  {
    if (z_sample >= start && z_sample <= end && std::ranges::find(z, z_sample) == z.end())
    {
      if (const double v = AbsQ(z_sample); v < best_v)
      {
        best_v = v;
        z_best = z_sample;
      }
    }
  }
  if (!std::isfinite(best_v) && !exclude.empty())
  {
    return FindMaxError(comm, {}, candidates);  // Everything was excluded
  }
  return z_best;
}

std::vector<std::complex<double>> QuadraticEigenvalues(const Eigen::MatrixXcd &K,
                                                       const Eigen::MatrixXcd *C,
                                                       const Eigen::MatrixXcd &M)
{
  // Companion linearization of (K + s C + s² M) x = 0 in s = iω, scaled by s = ω₀ s' with
  // ω₀ = √(‖K‖/‖M‖): [0 I; -K' -C'] [x; s' x] = s' [I 0; 0 M] [x; s' x] with K' = K / ω₀²,
  // C' = C / ω₀. For real matrices with M symmetric positive definite (lossless materials),
  // the standard real eigenvalue problem for M⁻¹ times the second block row is ~15x cheaper
  // than the complex generalized one.
  const int n = static_cast<int>(K.rows());
  MFEM_VERIFY(K.cols() == n && M.rows() == n && M.cols() == n &&
                  (!C || (C->rows() == n && C->cols() == n)),
              "Invalid matrix sizes for the quadratic eigenvalue problem!");
  std::vector<std::complex<double>> eig;
  if (n == 0)
  {
    return eig;
  }
  const double norm_K = K.cwiseAbs().maxCoeff(), norm_M = M.cwiseAbs().maxCoeff();
  const double w0 = (norm_K > 0.0 && norm_M > 0.0) ? std::sqrt(norm_K / norm_M) : 1.0;
  int N = 2 * n, info = 0, one = 1;
  char jobN = 'N';
  const bool real =
      (K.imag().cwiseAbs().maxCoeff() == 0.0 && M.imag().cwiseAbs().maxCoeff() == 0.0 &&
       (!C || C->imag().cwiseAbs().maxCoeff() == 0.0));
  if (real)
  {
    Eigen::LLT<Eigen::MatrixXd> llt(M.real());
    if (llt.info() == Eigen::Success)
    {
      Eigen::MatrixXd A = Eigen::MatrixXd::Zero(N, N);
      A.topRightCorner(n, n).setIdentity();
      A.bottomLeftCorner(n, n) = llt.solve(K.real()) / (-w0 * w0);
      if (C)
      {
        A.bottomRightCorner(n, n) = llt.solve(C->real()) / (-w0);
      }
      Eigen::VectorXd wr(N), wi(N), dummy(1);
      int lwork = 4 * N;
      Eigen::VectorXd work(lwork);
      dgeev_(&jobN, &jobN, &N, A.data(), &N, wr.data(), wi.data(), dummy.data(), &one,
             dummy.data(), &one, work.data(), &lwork, &info);
      MFEM_VERIFY(info == 0, "dgeev failed with info = " << info);
      eig.reserve(N);
      for (int i = 0; i < N; i++)
      {
        eig.emplace_back(w0 * wi(i), -w0 * wr(i));  // ω = s / i
      }
      return eig;
    }
  }
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Zero(N, N), B = Eigen::MatrixXcd::Zero(N, N);
  A.topRightCorner(n, n).setIdentity();
  A.bottomLeftCorner(n, n) = K / (-w0 * w0);
  if (C)
  {
    A.bottomRightCorner(n, n) = *C / (-w0);
  }
  B.topLeftCorner(n, n).setIdentity();
  B.bottomRightCorner(n, n) = M;
  Eigen::VectorXcd alpha(N), beta(N), work(4 * N), dummy(1);
  Eigen::VectorXd rwork(8 * N);
  int lwork = 4 * N;
  zggev_(&jobN, &jobN, &N, A.data(), &N, B.data(), &N, alpha.data(), beta.data(),
         dummy.data(), &one, dummy.data(), &one, work.data(), &lwork, rwork.data(), &info);
  MFEM_VERIFY(info == 0, "zggev failed with info = " << info);
  eig.reserve(N);
  for (int i = 0; i < N; i++)
  {
    if (std::abs(beta(i)) > 0.0)
    {
      eig.push_back(w0 * alpha(i) / beta(i) * std::complex<double>(0.0, -1.0));
    }
  }
  return eig;
}

std::pair<std::vector<std::complex<double>>, Eigen::MatrixXcd>
QuadraticEigenpairs(const Eigen::MatrixXcd &K, const Eigen::MatrixXcd *C,
                    const Eigen::MatrixXcd &M)
{
  // The complex companion linearization of QuadraticEigenvalues: the first block of the
  // right eigenvectors [x; s' x].
  const int n = static_cast<int>(K.rows());
  MFEM_VERIFY(K.cols() == n && M.rows() == n && M.cols() == n &&
                  (!C || (C->rows() == n && C->cols() == n)),
              "Invalid matrix sizes for the quadratic eigenvalue problem!");
  std::vector<std::complex<double>> eig;
  if (n == 0)
  {
    return {eig, Eigen::MatrixXcd(0, 0)};
  }
  const double norm_K = K.cwiseAbs().maxCoeff(), norm_M = M.cwiseAbs().maxCoeff();
  const double w0 = (norm_K > 0.0 && norm_M > 0.0) ? std::sqrt(norm_K / norm_M) : 1.0;
  int N = 2 * n, info = 0, one = 1;
  char jobN = 'N', jobV = 'V';
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Zero(N, N), B = Eigen::MatrixXcd::Zero(N, N);
  A.topRightCorner(n, n).setIdentity();
  A.bottomLeftCorner(n, n) = K / (-w0 * w0);
  if (C)
  {
    A.bottomRightCorner(n, n) = *C / (-w0);
  }
  B.topLeftCorner(n, n).setIdentity();
  B.bottomRightCorner(n, n) = M;
  Eigen::MatrixXcd Z(N, N);
  Eigen::VectorXcd alpha(N), beta(N), work(4 * N), dummy(1);
  Eigen::VectorXd rwork(8 * N);
  int lwork = 4 * N;
  zggev_(&jobN, &jobV, &N, A.data(), &N, B.data(), &N, alpha.data(), beta.data(),
         dummy.data(), &one, Z.data(), &N, work.data(), &lwork, rwork.data(), &info);
  MFEM_VERIFY(info == 0, "zggev failed with info = " << info);
  Eigen::MatrixXcd X(n, N);
  int m = 0;
  for (int i = 0; i < N; i++)
  {
    if (std::abs(beta(i)) > 0.0)
    {
      eig.push_back(w0 * alpha(i) / beta(i) * std::complex<double>(0.0, -1.0));
      X.col(m++) = Z.col(i).head(n);
    }
  }
  return {eig, X.leftCols(m)};
}

std::vector<std::pair<double, double>>
NarrowPoleIntervals(const std::vector<std::complex<double>> &poles,
                    const std::vector<std::complex<double>> &prev_poles, double omega_min,
                    double omega_max, double w, double tol)
{
  // A pole moved by δ changes the PROM outside of its interval by about δ / (w |p|)
  // relative to the resonance: it is converged when the last sample moved it by less than
  // tol w |p|.
  std::vector<std::pair<double, double>> intervals;
  for (const auto &p : poles)
  {
    const double r = w * std::abs(p);
    if (!std::isfinite(r) || p.real() < omega_min || p.real() > omega_max ||
        !(std::abs(p.imag()) < r))
    {
      continue;
    }
    if (std::ranges::any_of(prev_poles,
                            [&](const auto &q) { return std::abs(q - p) < tol * r; }))
    {
      intervals.emplace_back(p.real() - r, p.real() + r);
    }
  }
  std::ranges::sort(intervals);
  std::vector<std::pair<double, double>> merged;
  for (const auto &interval : intervals)
  {
    if (!merged.empty() && interval.first <= merged.back().second)
    {
      merged.back().second = std::max(merged.back().second, interval.second);
    }
    else
    {
      merged.push_back(interval);
    }
  }
  return merged;
}

std::vector<std::size_t> ResonanceIndices(const std::vector<std::complex<double>> &poles,
                                          double omega_min, double omega_max, double max_Q)
{
  std::vector<std::size_t> idx;
  for (std::size_t i = 0; i < poles.size(); i++)
  {
    const auto &p = poles[i];
    if (p.real() >= omega_min && p.real() <= omega_max &&
        std::abs(p) < 2.0 * max_Q * std::abs(p.imag()))
    {
      idx.push_back(i);
    }
  }
  return idx;
}

// Hybrid inner-product matrix. This is made from MassIntegrator of the domain and port
// boundaries summed together. However:
// - We zero out the domain mass matrix on the dof of the boundary, leaving on the boundary
//   mass matrix.
// - We weight the mass matrix by 1 / \eta with reference impedance \vert Z_R \vert = 1, so
//   that power orthogonality of modes is enforced.
// - We don't weight by material coefficients so that is fully real and corresponds to to
//   full space overlap (except excised bulk part).
//
// Zero out port dofs of bulk in ctor.
HybridBulkBoundaryOperator::HybridBulkBoundaryOperator(
    const SpaceOperator &space_op, DomainOrthogonalizationWeight domain_orthog_type)
{
  const auto &mat_op = space_op.GetMaterialOp();

  // Port attrs: To zero out true dof corresponding to attrs in bulk
  mfem::Array<int> port_attr_list_local{};

  // Ports:
  BilinearForm w_port(space_op.GetNDSpace());
  MaterialPropertyCoefficient fb_port(mat_op.MaxCeedBdrAttribute());

  for (const auto &[idx, data] : space_op.GetLumpedPortOp())
  {
    for (const auto &elem : data.elems)
    {
      // Want to add eta corresponding to a nominal Z_r = 1
      double eta_norm = data.GetToSquare(*elem);
      fb_port.AddMaterialProperty(data.mat_op.GetCeedBdrAttributes(elem->GetAttrList()),
                                  1.0 / eta_norm);
      port_attr_list_local.Append(elem->GetAttrList());
    }
  }
  // Add wave-port boundaries. The waveport modal field is added to the basis as a
  // synthesis port mode (see RomOperator::AddWavePortModesForSynthesis); to enforce
  // power orthogonality consistently the waveport boundary contributes the same kind of
  // overlap integral as the lumped ports. Using a unit weight here corresponds to a
  // reference impedance Z_R = 1 (in internal units) for the waveport, matching the
  // lumped-port convention. The exact value only affects diagonal scaling of synthesis
  // matrices, not their off-diagonal structure or the recovered S-parameters. Several wave
  // ports can observe different modes of the same boundary (for example an inactive port
  // extracting the S-parameters of a second mode at the boundary of an active port), so
  // each port boundary attribute is weighted once.
  mfem::Array<int> wave_port_attr_list;
  for (const auto &[idx, data] : space_op.GetWavePortOp())
  {
    for (auto attr : data.GetAttrList())
    {
      if (wave_port_attr_list.Find(attr) < 0)
      {
        wave_port_attr_list.Append(attr);
      }
    }
  }
  fb_port.AddMaterialProperty(mat_op.GetCeedBdrAttributes(wave_port_attr_list), 1.0);
  port_attr_list_local.Append(wave_port_attr_list);
  // Need to check this as this per MPI rank. Ranks where the material property is empty
  // should not add this integrator.
  if (!fb_port.empty())
  {
    w_port.AddBoundaryIntegrator<VectorFEMassIntegrator>(fb_port);
  }
  auto w_port_assemble = w_port.Assemble(false);
  W_inner_product_weight_port =
      std::make_unique<ParOperator>(std::move(w_port_assemble), space_op.GetNDSpace());

  // Convert port_attr_list into essential tdof
  int bdr_attr_max = (space_op.GetMesh().Get().bdr_attributes.Size() != 0)
                         ? space_op.GetMesh().Get().bdr_attributes.Max()
                         : 0;
  auto port_attr_marker = mesh::AttrToMarker(bdr_attr_max, port_attr_list_local);
  space_op.GetNDSpace().Get().GetEssentialTrueDofs(port_attr_marker, port_tdof_list);

  // Bulk, based on configuration (skip for FE_BASIS_IDENTITY)
  if (domain_orthog_type == DomainOrthogonalizationWeight::ENERGY ||
      domain_orthog_type == DomainOrthogonalizationWeight::SPACE_OVERLAP)
  {
    MaterialPropertyCoefficient epsilon_func = [&mat_op, &domain_orthog_type]()
    {
      if (domain_orthog_type == DomainOrthogonalizationWeight::ENERGY)
      {
        // With the background permittivity in PML regions, so that the weight is positive
        // definite.
        return MaterialPropertyCoefficient{mat_op.GetAttributeToMaterial(),
                                           mat_op.GetPermittivityReal()};
      }
      // SPACE_OVERLAP: Integrate \int dx E(x) E(x)
      // Use Palace existing palace machinery, but make a trivial bulk material.
      MaterialPropertyCoefficient eps_func_local(mat_op.MaxCeedAttribute());
      const auto &eps_ref = mat_op.GetPermittivityReal();
      mfem::DenseTensor eps_id(eps_ref.SizeI(), eps_ref.SizeJ(), eps_ref.SizeK());
      eps_id = 0.0;
      for (int k = 0; k < eps_id.SizeK(); k++)
      {
        for (int i = 0; i < eps_id.SizeI(); i++)
        {
          eps_id(i, i, k) = 1.0;
        }
      }
      eps_func_local.AddCoefficient(mat_op.GetAttributeToMaterial(), eps_id, 1.0);
      return eps_func_local;
    }();

    BilinearForm w_bulk(space_op.GetNDSpace());
    // Need to check this as this per MPI rank. Ranks where the material property is empty
    // should not add this integrator.
    if (!epsilon_func.empty())
    {
      w_bulk.AddDomainIntegrator<VectorFEMassIntegrator>(epsilon_func);
    }
    auto w_bulk_assemble = w_bulk.Assemble(false);
    W_inner_product_weight_bulk =
        std::make_unique<ParOperator>(std::move(w_bulk_assemble), space_op.GetNDSpace());
  }
  // Zero out port dofs of bulk in validation.
  validate_operators_zero_bulk_tdof();
}

RomOperator::RomOperator(const IoData &iodata, SpaceOperator &space_op,
                         std::size_t max_size_per_excitation)
  : space_op(space_op), orthog_type(iodata.solver.driven.adaptive_solver_gs_orthog_type),
    coarse_reuse(iodata.solver.driven.coarse_reuse_tol)
{
  // Construct the system matrices defining the linear operator. PEC boundaries are
  // handled simply by setting diagonal entries of the system matrix for the corresponding
  // dofs. Because the Dirichlet BC is always homogeneous, no special elimination is
  // required on the RHS. The damping matrix may be nullptr.
  K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ONE);
  C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  MFEM_VERIFY(K && M, "Invalid empty HDM matrices when constructing PROM!");

  // Frequency-dependent terms, projected onto the basis as it grows.
  auto add_term = [this](BoundaryTermKind kind, int idx,
                         std::unique_ptr<ComplexOperator> op, bool symmetric)
  {
    if (op)
    {
      bdr_terms.push_back({kind, idx, std::move(op), symmetric, {}});
    }
  };
  for (const auto &[idx, data] : space_op.GetWavePortOp())
  {
    if (data.active || data.include_in_synthesis)
    {
      add_term(
          BoundaryTermKind::WavePort, idx,
          space_op.GetWavePortBoundaryMassMatrix<ComplexOperator>(idx, Operator::DIAG_ZERO),
          true);
    }
  }
  // With a Floquet wave vector which does not depend on frequency, M_ff is Hermitian.
  const auto &mat_op = space_op.GetMaterialOp();
  add_term(BoundaryTermKind::Farfield, 0,
           space_op.GetFarfieldBoundaryCurlCurlMatrix<ComplexOperator>(Operator::DIAG_ZERO,
                                                                       /*imag_slot=*/true),
           !mat_op.HasWaveVector() || mat_op.HasFloquetFrequencyScaling());
  for (int i = 0; i < space_op.GetSurfaceTerms().GetNumExtraSystemBdrMassTerms(); i++)
  {
    add_term(BoundaryTermKind::SurfaceTerm, i,
             space_op.GetExtraSystemBdrMassTermMatrix<ComplexOperator>(
                 i, Operator::DIAG_ZERO, /*imag_slot=*/true),
             true);
  }
  for (const auto &[idx, port] : space_op.GetFloquetPortOp())
  {
    add_term(BoundaryTermKind::FloquetPort, idx,
             space_op.GetFloquetRobinBoundaryMassMatrix<ComplexOperator>(
                 idx, Operator::DIAG_ZERO),
             true);
    for (const auto &order : port.GetOrders())
    {
      if (HasFlag(order.use, FloquetModeUse::Dtn) || (order.m == 0 && order.n == 0))
      {
        floquet_orders.emplace_back(idx, &order);
      }
    }
  }
  // The second-order terms of the absorbing boundaries next to frequency-dependent
  // materials (their first-order terms are terms of SurfaceTerms, above). With k = ω k₀,
  // the rotated trace and mixed curl carry ω/r_k and 1/r_k in A2, not in the static C and
  // K.
  for (std::size_t k = 0;
       k < space_op.GetSurfaceTerms().GetFarfieldOp().NumDispersiveMaterials(); k++)
  {
    const int idx = static_cast<int>(k);
    add_term(BoundaryTermKind::FarfieldPermittivityCurlCurl, idx,
             space_op.GetFarfieldDispersiveCurlCurlMatrix(k, Operator::DIAG_ZERO),
             !mat_op.HasWaveVector() || mat_op.HasFloquetFrequencyScaling());
    add_term(BoundaryTermKind::FarfieldPermittivityRotatedTrace, idx,
             space_op.GetFarfieldDispersiveDampingFloquetMatrix(k, Operator::DIAG_ZERO),
             true);
    add_term(BoundaryTermKind::FarfieldPermittivityMixedCurl, idx,
             space_op.GetFarfieldDispersiveStiffnessFloquetMatrix(k, Operator::DIAG_ZERO),
             false);
  }
  // The unit mass of each frequency-dependent material, borrowed from SpaceOperator.
  for (std::size_t m = 0; m < mat_op.NumFrequencyDependentPermittivityMaterials(); m++)
  {
    add_term(BoundaryTermKind::Permittivity, static_cast<int>(m),
             space_op.GetFrequencyDependentPermittivityMassMatrix(m, Operator::DIAG_ZERO),
             true);
  }
  has_pml_A2 = mat_op.HasFrequencyDependentPML();
  {
    // The terms other than the wave ports and the frequency-dependent PML terms reproduce
    // the assembled A2(ω): check on a random vector at the ends of the sweep, so that a
    // frequency-dependent term without a factored form here (one added to
    // SpaceOperator::GetExtraSystemMatrix but not here) stops the simulation instead of
    // being dropped from the PROM. The tolerance leaves room for the round-off of partial
    // assembly on devices.
    const auto &sample_f = iodata.solver.driven.sample_f;
    ComplexVector x(K->Height()), y(K->Height()), z(K->Height());
    x.UseDevice(true);
    y.UseDevice(true);
    z.UseDevice(true);
    linalg::SetRandom(space_op.GetComm(), x);
    for (double omega : sample_f.empty()
                            ? std::vector<double>{1.0}
                            : std::vector<double>{sample_f.front(), sample_f.back()})
    {
      auto A2 = space_op.GetExtraSystemMatrix<ComplexOperator>(
          omega, Operator::DIAG_ZERO, /*include_wave_ports=*/false, /*include_pml=*/false);
      y = 0.0;
      double scale = 0.0;
      if (A2)
      {
        A2->Mult(x, y);
        scale = linalg::Norml2(space_op.GetComm(), y);
      }
      for (const auto &term : bdr_terms)
      {
        if (term.kind != BoundaryTermKind::WavePort)
        {
          const auto f = GetBoundaryTermCoefficient(term, omega);
          term.op->Mult(x, z);
          y.Add(-f, z);
          scale += std::abs(f) * linalg::Norml2(space_op.GetComm(), z);
        }
      }
      const double error = linalg::Norml2(space_op.GetComm(), y);
      MFEM_VERIFY(
          error <= 1.0e-10 * scale,
          "PROM factored terms do not reproduce the frequency-dependent system matrix "
          "(relative error "
              << error / scale << ")!");
    }
  }

  // Capture sweep band and synthesis controls for later use in
  // CalculateNormalizedPROMMatrices. After config::Nondimensionalize, sample_f stores
  // 2π·f_nondim, i.e. ω in nondimensional units. Use AdaptiveTol for the scalar fit
  // tolerance. Keep the SVD rank cutoff conservative for loose sweeps, but tighten it
  // automatically when the requested adaptive tolerance is below 1e-6.
  const auto &sample_f = iodata.solver.driven.sample_f;
  if (!sample_f.empty())
  {
    sweep_omega_samples = sample_f;
    sweep_omega_min = *std::ranges::min_element(sample_f);
    sweep_omega_max = *std::ranges::max_element(sample_f);
  }
  conductor_terms = permittivity::ConductorTerms(iodata.domains, iodata.boundaries);
  if (iodata.solver.driven.adaptive_circuit_synthesis)
  {
    // The response of a wave port or absorbing boundary next to a frequency-dependent
    // material is fit (FitWavePortDispersion, FitScalarDispersion). Near a resonance of the
    // material it is not rational and the fit can miss AdaptiveTol: warn before the sweep.
    const double unit_GHz = iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) /
                            (2.0 * std::numbers::pi);
    auto WarnResonances = [&](const std::string &boundary, const mfem::Array<int> &attrs)
    {
      std::vector<std::string> resonances;
      const auto split =
          mat_op.SplitCeedBdrAttributesByFrequencyDependentPermittivity(attrs);
      for (const auto &[m, ceed_attrs] : split.materials)
      {
        for (double w :
             mat_op.GetPermittivityResonances(m, sweep_omega_min, sweep_omega_max, 0.0))
        {
          resonances.push_back(
              fmt::format("{:.6g} GHz (material {:d})", w * unit_GHz, m + 1));
        }
      }
      if (!resonances.empty())
      {
        Mpi::Warning("{} is next to a frequency-dependent material with a resonance inside "
                     "the band of the sweep, at {}!\nCircuit synthesis fits the response "
                     "of the boundary, which is not rational near a resonance, and can "
                     "miss AdaptiveTol there.\n",
                     boundary, fmt::join(resonances, ", "));
      }
    };
    for (const auto &[port_idx, port_data] : space_op.GetWavePortOp())
    {
      if (port_data.active || port_data.include_in_synthesis)
      {
        WarnResonances(fmt::format("Wave port {:d}", port_idx), port_data.GetAttrList());
      }
    }
    const auto &farfield_attrs = space_op.GetSurfaceTerms().GetFarfieldOp().GetAttrList();
    WarnResonances(fmt::format("The absorbing boundary (attributes {})",
                               fmt::join(farfield_attrs, ", ")),
                   farfield_attrs);

    // The conductivity of a Mattis-Bardeen term changes abruptly at the gap frequency 2Δ/h,
    // the onset of pair breaking, which the fits of the conductor terms do not represent.
    std::vector<std::string> gaps;
    auto AddGaps = [&](const std::vector<config::PermittivityTermData> &terms,
                       const std::string &name, const std::vector<int> &attrs)
    {
      for (const auto &term : terms)
      {
        const auto *mb = std::get_if<config::MattisBardeenData>(&term);
        if (mb && 2.0 * mb->omega_gap >= sweep_omega_min &&
            2.0 * mb->omega_gap <= sweep_omega_max)
        {
          gaps.push_back(fmt::format("{:.6g} GHz ({} with attributes {})",
                                     2.0 * mb->omega_gap * unit_GHz, name,
                                     fmt::join(attrs, ", ")));
        }
      }
    };
    for (const auto &material : iodata.domains.materials)
    {
      AddGaps(material.permittivity_terms, "material", material.attributes);
    }
    for (const auto &data : iodata.boundaries.conductivity)
    {
      if (data.permittivity)
      {
        AddGaps(data.permittivity->terms, "conductivity boundary", data.attributes);
      }
    }
    if (!gaps.empty())
    {
      Mpi::Warning(
          "The gap frequency 2Δ/h of a MattisBardeen permittivity term lies inside "
          "the band of the sweep, at {}!\nCircuit synthesis fits the conductor "
          "terms, which change abruptly at the gap, and can miss AdaptiveTol "
          "there: split the band at the gap frequency.\n",
          fmt::join(gaps, ", "));
    }
  }
  // Floor the fit/rank tolerances at the synthesis EVP accuracy floor: resolving finer than
  // the port modes are solved just chases eigensolver noise (see
  // WAVEPORT_SYNTHESIS_EIG_TOL).
  waveport_synthesis_tol =
      std::max(iodata.solver.driven.adaptive_tol, WAVEPORT_SYNTHESIS_EIG_TOL);
  waveport_synthesis_order_max = WAVEPORT_AAA_ORDER_MAX;
  for (const auto &[idx, data] : iodata.boundaries.waveport)
  {
    waveport_mode_tol[idx] = data.eig_tol;
  }
  waveport_synthesis_rank_tol = std::clamp(
      waveport_synthesis_tol, WAVEPORT_SYNTHESIS_EIG_TOL, WAVEPORT_SYNTHESIS_RANK_TOL_MAX);

  // Initialize working vector storage, and the frequency-linear excitation vectors.
  r.SetSize(K->Height());
  r.UseDevice(true);
  for (const auto &[excitation_idx, data] : space_op.GetPortExcitations())
  {
    has_RHS1.push_back(space_op.GetExcitationVector1(excitation_idx, RHS1.emplace_back()));
    if (!has_RHS1.back())
    {
      RHS1.back().SetSize(0);
    }
  }

  // Incident plane waves: their PROM excitation only takes the coupling of K, C, and M
  // between the dofs of the closure of the total-field region and the others, so the
  // frequency-dependent terms of A(ω) must not couple them, as for a boundary with a
  // frequency-dependent condition across the boundary of the region. Each term is checked
  // on an arbitrary vector.
  for (const auto &[idx, src] : space_op.GetPlaneWaveOp())
  {
    const auto &plane_wave_op = space_op.GetPlaneWaveOp();
    const auto &nd_fespace = space_op.GetNDSpace();
    // Not the structured binding: Clang cannot capture one in a lambda with OpenMP.
    const auto &attr_marker = src.attr_marker;
    auto shared = std::ranges::find_if(
        plane_wave_terms, [&](const PlaneWaveTerm &pw)
        { return plane_wave_op.GetSource(pw.excitations[0]).attr_marker == attr_marker; });
    if (shared != plane_wave_terms.end())
    {
      shared->excitations.push_back(idx);
      continue;
    }
    auto &pw = plane_wave_terms.emplace_back();
    pw.excitations = {idx};
    pw.tf_marker = &plane_wave_op.GetTotalFieldMarker(idx, nd_fespace);
    plane_wave_op.GetLayer(idx, nd_fespace, pw.tdofs, pw.elements);
    ComplexVector z(r.Size()), y(r.Size());
    z.UseDevice(true);
    y.UseDevice(true);
    {
      auto *zr = z.Real().HostWrite();
      auto *zi = z.Imag().HostWrite();
      for (int i = 0; i < z.Size(); i++)
      {
        zr[i] = 1.0 + std::sin(1.0 + i);
        zi[i] = std::cos(2.0 * i);
      }
    }
    for (const auto &term : bdr_terms)
    {
      term.op->Mult(z, y);
      const double norm = linalg::Norml2(space_op.GetComm(), y);
      ApplyPlaneWaveCoupling(*term.op, *pw.tf_marker, z, y, false);
      const double coupling = linalg::Norml2(space_op.GetComm(), y);
      MFEM_VERIFY(coupling <= 1.0e-12 * norm,
                  "Plane wave " << idx
                                << ": a frequency-dependent boundary condition or "
                                   "material term couples the total-field region and the "
                                   "rest of the domain, which the adaptive frequency sweep "
                                   "does not support (relative coupling "
                                << coupling / norm
                                << "). Boundaries with a frequency-dependent condition "
                                   "(wave and Floquet ports, conductivity, rational "
                                   "impedance, second-order absorbing) must not cross the "
                                   "boundary of the total-field region!");
    }
  }

  // Set up the linear solver and set operators but don't set the operators yet (this will
  // be done during an HDM solve at a given parameter point). The preconditioner for the
  // complex linear system is constructed from a real approximation to the complex system
  // matrix.
  ksp = std::make_unique<ComplexKspSolver>(
      iodata.solver.linear, GetPreconditionerMatrixSymmetry(iodata), iodata.problem.verbose,
      space_op.GetNDSpaces(), &space_op.GetH1Spaces());

  // A PROM solution whose true residual is at least half that of zero (the bound of the
  // true residual check) is no initial guess for a certification solve: on multiscale
  // models its residual is dominated by stiff rows, which the preconditioned residual of
  // GMRES does not see, so that the solve would fail the true residual check. The solve
  // then starts from zero (see GmresSolver::SetInitialGuessCheck).
  ksp->SetInitialGuessCheck(0.5);

  MFEM_VERIFY(max_size_per_excitation > 0, "Reduced order basis must have > 0 size!");

  auto max_prom_size = 2 * max_size_per_excitation * space_op.GetPortExcitations().Size();
  if (iodata.solver.driven.adaptive_circuit_synthesis)
  {
    // Each lumped port included in synthesis contributes one real basis vector; ports
    // flagged out via IncludeInSynthesis = false add nothing. Reserve against the
    // included count, not the total port count, to avoid over-reserving basis storage
    // (one full-FE-space vector per excluded port would otherwise be reserved).
    max_prom_size += NumSynthesisPortModes();
    // Wave-port modes are added once per INCLUDED port (ports with IncludeInSynthesis =
    // false add nothing). The seeded basis vector at the reference frequency is generally
    // complex (mode field has both real and imaginary parts), so reserve up to two slots
    // per included port.
    max_prom_size += 2 * NumSynthesisWavePortModes();

    // Each anchor-flagged port adds exactly one real basis vector per screening frequency
    // (the anchor solve keeps only the real response; see
    // AddLumpedPortAnchorModesForSynthesis).
    max_prom_size += NumSynthesisAnchorPorts() *
                     iodata.solver.driven.adaptive_circuit_synthesis_anchor_freq.size();

    // Build inner-product weight matrix.
    weight_op_W = HybridBulkBoundaryOperator{
        space_op, iodata.solver.driven.adaptive_circuit_synthesis_domain_orthog};
  }

  // Reserve empty vectors.
  V.reserve(max_prom_size);
  v_node_label.reserve(max_prom_size);

  // Set up MinimalRationalInterpolation.
  for (const auto &[excitation_idx, data] : space_op.GetPortExcitations())
  {
    mri.try_emplace(excitation_idx);
  }
}

std::complex<double> RomOperator::GetBoundaryTermCoefficient(const BoundaryTerm &term,
                                                             double omega) const
{
  // The i of each term is in its operator (imaginary slot).
  switch (term.kind)
  {
    case BoundaryTermKind::WavePort:
      return space_op.GetWavePortOp().GetPort(term.idx).active
                 ? space_op.GetWavePortOp().GetWavePortKn(term.idx, omega)
                 : 0.0;
    case BoundaryTermKind::Farfield:
      return 0.5 / omega;
    case BoundaryTermKind::SurfaceTerm:
      return space_op.GetSurfaceTerms().GetExtraSystemBdrMassTermScale(term.idx, omega) /
             1i;
    case BoundaryTermKind::FloquetPort:
      space_op.GetFloquetPortOp().Initialize(omega);
      return space_op.GetFloquetPortOp().GetPort(term.idx).GetGamma0();
    case BoundaryTermKind::FarfieldPermittivityCurlCurl:
      return 0.5 / (omega * space_op.GetSurfaceTerms().GetFarfieldOp().GetDispersiveScale(
                                term.idx, omega));
    case BoundaryTermKind::FarfieldPermittivityRotatedTrace:
      return omega /
             space_op.GetSurfaceTerms().GetFarfieldOp().GetDispersiveScale(term.idx, omega);
    case BoundaryTermKind::FarfieldPermittivityMixedCurl:
      return 1.0 /
             space_op.GetSurfaceTerms().GetFarfieldOp().GetDispersiveScale(term.idx, omega);
    case BoundaryTermKind::Permittivity:
      return space_op.GetMaterialOp().EvaluateFrequencyDependentPermittivityA2(term.idx,
                                                                               1i * omega) /
             1i;
  }
  return 0.0;
}

Eigen::VectorXcd RomOperator::GetFloquetModeProjection(std::size_t k, bool is_te) const
{
  // v = Σ_d e_d v_d for the polarization e at the current frequency.
  const auto &e = floquet_orders[k].second->e_pol[is_te ? 0 : 1];
  return floquet_comp_V.middleCols(3 * k, 3) * Eigen::Vector3cd(e(0), e(1), e(2));
}

Eigen::Index RomOperator::GetExcitationColumn(int excitation_idx) const
{
  Eigen::Index k = 0;
  for (const auto &[idx, data] : space_op.GetPortExcitations())
  {
    if (idx == excitation_idx)
    {
      return k;
    }
    k++;
  }
  MFEM_ABORT("Unknown excitation index " << excitation_idx << "!");
  return -1;
}

void RomOperator::AddWavePortModalCorrection(double omega)
{
  auto &wave_port_op = space_op.GetWavePortOp();
  if (wave_port_op.Size() == 0)
  {
    return;
  }
  BlockTimer bt(Timer::WAVE_PORT);

  // Extend the port-restricted basis to the current basis, then pair it with the full and
  // the scalar-admittance modal n×H of every port, in one reduction.
  const auto n = static_cast<Eigen::Index>(V.size());
  if (V_wp_dim < V.size())
  {
    mfem::ParGridFunction v(&space_op.GetNDSpace().Get());
    for (std::size_t j = V_wp_dim; j < V.size(); j++)
    {
      v.SetFromTrueDofs(V[j]);
      for (const auto &[port_idx, port_data] : wave_port_op)
      {
        auto &vp = V_wp[port_idx];
        vp.resize(V.size());
        port_data.RestrictToPort(v, vp[j]);
      }
    }
    V_wp_dim = V.size();
  }
  wave_port_op.PrepareFrequency(omega);
  Eigen::MatrixXcd sV(n, 2 * wave_port_op.Size());
  for (Eigen::Index p = 0; const auto &[port_idx, port_data] : wave_port_op)
  {
    const auto &vp = V_wp.at(port_idx);
    for (Eigen::Index j = 0; j < n; j++)
    {
      const auto pairing = port_data.LocalModePairing(vp[j]);
      sV(j, 2 * p) = pairing.full;
      sV(j, 2 * p + 1) = pairing.scalar;
    }
    p++;
  }
  Mpi::GlobalSum(static_cast<int>(sV.size()), sV.data(), space_op.GetComm());
  Eigen::MatrixXcd Wr = Eigen::MatrixXcd::Zero(n, n);
  for (Eigen::Index p = 0; const auto &[port_idx, port_data] : wave_port_op)
  {
    const auto s_full = sV.col(2 * p), s_scalar = sV.col(2 * p + 1);
    sV_wp_full[port_idx] = s_full;
    p++;
    if (!port_data.active)
    {
      continue;
    }
    // Mirror WavePortOperator::GetModalCorrectionTerms: skip the correction (falling back
    // to the scalar-admittance baseline) for a port with vanishing modal reaction.
    if (!(std::abs(port_data.modal_reaction) > 0.0) ||
        !(std::abs(port_data.modal_reaction_scalar) > 0.0))
    {
      if (warned_modal_reaction.insert(port_idx).second)
      {
        Mpi::Warning(space_op.GetComm(),
                     "Wave port {:d} has zero modal reaction; skipping its modal "
                     "correction (further occurrences are not reported)!\n",
                     port_idx);
      }
      continue;
    }
    Wr.noalias() += (std::complex<double>(0.0, -omega) / port_data.modal_reaction) *
                    s_full * s_full.transpose();
    Wr.noalias() += (std::complex<double>(0.0, omega) / port_data.modal_reaction_scalar) *
                    s_scalar * s_scalar.transpose();
  }
  if (wp_pairing_error < 0.0 && n > 0)
  {
    CheckWavePortModePairings(omega, Wr);
  }
  Ar += Wr;
}

void RomOperator::CheckWavePortModePairings(double omega, const Eigen::MatrixXcd &Wr)
{
  // The same integrals as the port-space pairings, assembled on the full space.
  MPI_Comm comm = space_op.GetComm();
  auto &wave_port_op = space_op.GetWavePortOp();
  Eigen::MatrixXcd Wr_hdm = Eigen::MatrixXcd::Zero(Wr.rows(), Wr.cols());
  for (const auto &term : wave_port_op.GetModalCorrectionTerms(
           omega, space_op.GetNDSpace(), space_op.GetNDDbcTDofLists().back()))
  {
    const Eigen::VectorXcd sV = ProjectVectors(comm, V, {term.s.get()}).col(0);
    Wr_hdm.noalias() += term.g * sV * sV.transpose();
  }
  double err = (Wr - Wr_hdm).cwiseAbs().maxCoeff();
  double ref = std::max(Wr.cwiseAbs().maxCoeff(), Wr_hdm.cwiseAbs().maxCoeff());
  for (const auto &[port_idx, port_data] : wave_port_op)
  {
    if (port_data.active)
    {
      const auto s = space_op.GetWavePortModeVector(port_idx, omega);
      const Eigen::VectorXcd sV = ProjectVectors(comm, V, {s.get()}).col(0);
      const auto &sV_port = sV_wp_full.at(port_idx);
      err = std::max(err, (sV_port - sV).cwiseAbs().maxCoeff());
      ref = std::max({ref, sV_port.cwiseAbs().maxCoeff(), sV.cwiseAbs().maxCoeff()});
    }
  }
  if (!(ref > 0.0))
  {
    return;
  }
  wp_pairing_error = err / ref;
  if (!(wp_pairing_error <= 1.0e-8))
  {
    Mpi::Warning(comm,
                 "Wave port mode pairings of the PROM disagree with the assembled mode "
                 "vectors (relative error {:.3e})!\n",
                 wp_pairing_error);
  }
}

void RomOperator::ApplyPlaneWaveCoupling(const ComplexOperator &X, const Vector &tf_marker,
                                         const ComplexVector &x, ComplexVector &y,
                                         bool transpose) const
{
  // D x = P_O X P_T x - P_T X P_O x and Dᵀ x = P_T Xᵀ P_O x - P_O Xᵀ P_T x.
  const int n = x.Size();
  ComplexVector t(n), u(n);
  t.UseDevice(true);
  u.UseDevice(true);
  y.SetSize(n);
  y.UseDevice(true);
  const auto *m = tf_marker.HostRead();
  auto Mask = [&](const ComplexVector &in, ComplexVector &out, bool tf)
  {
    const auto *ir = in.Real().HostRead();
    const auto *ii = in.Imag().HostRead();
    auto *or_ = out.Real().HostWrite();
    auto *oi = out.Imag().HostWrite();
    for (int i = 0; i < n; i++)
    {
      const double w = tf ? m[i] : 1.0 - m[i];
      or_[i] = w * ir[i];
      oi[i] = w * ii[i];
    }
  };
  auto Apply = [&](const ComplexVector &in, ComplexVector &out)
  {
    if (transpose)
    {
      X.MultTranspose(in, out);
    }
    else
    {
      X.Mult(in, out);
    }
  };
  // First term P_a X P_b x, with (a, b) = (O, T) for D and (T, O) for Dᵀ.
  Mask(x, t, !transpose);
  Apply(t, u);
  Mask(u, y, transpose);
  // Second term -P_b X P_a x.
  Mask(x, t, transpose);
  Apply(t, u);
  Mask(u, t, !transpose);
  linalg::AXPY(-1.0, t, y);
}

bool RomOperator::SolveHDM(int excitation_idx, double omega, ComplexVector &u,
                           bool initial_guess, double max_rel_correction)
{
  // Compute HDM solution at the given frequency. The HDM system operator is applied through
  // the preconditioner (see SpaceOperator::GetSystemOperator), or else built locally with
  // the full frequency-dependent operator (A2 + low-rank Floquet DtN). A refers to P and
  // A2_full, so both must outlive it.
  bool new_operators = false;
  if (omega != hdm_omega || !hdm_A)
  {
    hdm_A.reset();
    hdm_A2_full.reset();
    hdm_P.reset();
    hdm_P = space_op.GetPreconditionerMatrix<ComplexOperator>(1.0 + 0.0i, 1i * omega,
                                                              -omega * omega + 0.0i, omega);
    hdm_A = space_op.GetSystemOperator(omega, *hdm_P);
    if (!hdm_A)
    {
      hdm_A2_full = space_op.GetExtraSystemOperator(omega, Operator::DIAG_ZERO);
      hdm_A = space_op.GetSystemMatrix(std::complex<double>(1.0, 0.0), 1i * omega,
                                       std::complex<double>(-omega * omega, 0.0), K.get(),
                                       C.get(), M.get(), hdm_A2_full.get());
    }
    hdm_omega = omega;
    new_operators = true;
  }

  // The HDM excitation vector is computed as RHS = iω RHS1 + RHS2(ω).
  Mpi::Print("\n");
  space_op.GetExcitationVector2(excitation_idx, omega, r);
  if (const auto k = GetExcitationColumn(excitation_idx); has_RHS1[k])
  {
    r.Add(1i * omega, RHS1[k]);
  }
  space_op.AddPlaneWaveExcitationVector(excitation_idx, omega, *hdm_A, r);

  // Solve the linear system. A solve started from u with a correction limit (to certify u)
  // uses the tighter of the linear solver tolerance and the limit: with a looser solver
  // tolerance, a guess which already meets it would be returned after no iteration, with a
  // zero correction, however far from the solution it is within this tolerance (with an
  // exact preconditioner, the relative preconditioned residual of u is its relative error).
  const double rel_tol = ksp->GetRelTol();
  const bool limit_correction = initial_guess && max_rel_correction > 0.0;
  ksp->SetInitialGuess(initial_guess);
  ksp->SetMaxRelativeCorrection(limit_correction ? max_rel_correction : 0.0);
  if (limit_correction && max_rel_correction < rel_tol)
  {
    ksp->SetRelTol(max_rel_correction);
  }
  if (new_operators)
  {
    // Set the operators, keeping the coarse factorization of a nearby frequency (see
    // CoarseReuse).
    coarse_reuse.Solve(*ksp, *hdm_A, *hdm_P, omega, r, u, initial_guess);
  }
  else
  {
    ksp->Mult(r, u);
  }
  hdm_b.SetSize(r.Size());
  hdm_b.UseDevice(true);
  hdm_b = r;
  ksp->SetRelTol(rel_tol);
  ksp->SetMaxRelativeCorrection(0.0);
  ksp->SetInitialGuess(false);
  return ksp->GetConverged() && !ksp->GetCorrectionExceeded();
}

void RomOperator::ReleaseHDMOperators()
{
  hdm_A.reset();
  hdm_A2_full.reset();
  hdm_P.reset();
  hdm_omega = std::numeric_limits<double>::quiet_NaN();
  hdm_b.Real().Destroy();
  hdm_b.Imag().Destroy();
}

void RomOperator::RefineHDM(ComplexVector &u)
{
  MFEM_VERIFY(hdm_A, "No HDM system to refine the solution of!");
  ComplexVector res(u.Size()), d(u.Size());
  res.UseDevice(true);
  d.UseDevice(true);
  hdm_A->Mult(u, res);
  linalg::AXPBY(1.0, hdm_b, -1.0, res);
  d = 0.0;
  // The correction is solved from zero: GMRES restarted on the residual can stall for a few
  // iterations before it converges again, so a correction often costs as many iterations
  // as the solve of the sample itself. An absolute tolerance would end it at once if the
  // residual of u is below it.
  const double rel_tol = ksp->GetRelTol(), abs_tol = ksp->GetAbsTol();
  ksp->SetRelTol(std::max(rel_tol, 1.0e-2));
  ksp->SetAbsTol(0.0);
  ksp->Mult(res, d);
  ksp->SetRelTol(rel_tol);
  ksp->SetAbsTol(abs_tol);
  u += d;
}

std::size_t RomOperator::NumSynthesisPortModes() const
{
  // Each lumped port included in synthesis contributes exactly one real basis vector
  // (lumped port fields are real). Ports flagged out via IncludeInSynthesis = false
  // contribute nothing. Keep this the single source of truth for the port-mode count so
  // the reservation and the port-port block scaling cannot drift apart.
  std::size_t n = 0;
  for (const auto &[port_idx, port_data] : space_op.GetLumpedPortOp())
  {
    if (port_data.include_in_synthesis)
    {
      n++;
    }
  }
  return n;
}

std::size_t RomOperator::NumSynthesisWavePortModes() const
{
  // Each wave port included in synthesis contributes one port mode (the modal field at the
  // reference frequency). Ports flagged out via IncludeInSynthesis = false contribute
  // nothing. The mode is generally complex, so the caller reserves up to two basis vectors
  // (real + imaginary) per included port; see AddWavePortModesForSynthesis.
  std::size_t n = 0;
  for (const auto &[port_idx, port_data] : space_op.GetWavePortOp())
  {
    if (port_data.include_in_synthesis)
    {
      n++;
    }
  }
  return n;
}

std::size_t RomOperator::NumSynthesisAnchorPorts() const
{
  std::size_t n = 0;
  for (const auto &[port_idx, port_data] : space_op.GetLumpedPortOp())
  {
    if (port_data.synthesis_anchor)
    {
      n++;
    }
  }
  return n;
}

void RomOperator::AddLumpedPortModesForSynthesis()
{
  // Add modes for lumped port to use them a circuit matrices.
  //
  // The excitation vector that we expect to add to the PROM is just the GridFunction
  // (primary vector) E_t which is the tangential electric field associated with that
  // port. The field is normalized according with an effective reference impedance of
  // \vert Z_R
  // \vert = 1, see SpaceOp::GetLumpedPortExcitationVectorPrimaryEt &
  // LumpedPortData::GetExcitationFieldEtNormSqWithUnityZR().
  //
  // The lumped ports currently implemented (rectangular and coax) are purely real.
  //
  // The hybrid weight matrix used for normalization weight_op_W will guarantee that the
  // generic vectors added to the ROM will be orthogonal with respect to the boundary
  // bilinear v_rom * g_port_boundary * e_t = 0 (unless v_rom == e_t). If we used a
  // conventional mass matrix of the space, this orthogonality would not be true as DoFs
  // of the boundary also contribute the bulk integral ('leak into the bulk').
  //
  // To have a sensible scattering matrix, we ensure port modes are orthogonal. Ports that
  // neighbor each other in space could fail this since they share DoFs on the finite
  // element mesh, even if they would be orthogonal in continuous space.

  ComplexVector vec;  // Workspace vector:  UpdatePROM interface requires ComplexVectors
  vec.SetSize(space_op.GetNDSpace().GetTrueVSize());
  vec.UseDevice(true);
  vec = 0.0;

  for (const auto &[port_idx, port_data] : space_op.GetLumpedPortOp())
  {
    if (!port_data.include_in_synthesis)
    {
      // The boundary condition for this port is still applied (see
      // LumpedPortOperator), but no port-mode vector is added to the PROM basis.
      // Excited ports always have include_in_synthesis = true (enforced by the config
      // parser) so the excitation vector is never silently dropped here.
      continue;
    }
    space_op.GetLumpedPortExcitationVectorPrimaryEt(port_idx, vec);
    UpdatePROM(vec, fmt::format("port_{:d}", port_idx));
  }

  // Check that the ports don't have any overlap. These should be exactly zero, if the ports
  // are distinct. But add this here for future case where lumped ports could on same attrs.
  // Mix orthogonalization error and reduction error.
  auto diag_tol = std::max(ORTHOG_TOL, std::numeric_limits<double>::epsilon() *
                                           std::sqrt(Mpi::Size(space_op.GetComm())));
  MFEM_VERIFY(orth_R.isDiagonal(diag_tol),
              "Lumped port fields on the mesh should have exactly zero overlap. This may "
              "be non-zero if attributes share edges.");
}

void RomOperator::AddWavePortModesForSynthesis(double omega_ref)
{
  // Add the modal field of each wave port to the basis as a port mode for synthesis,
  // analogous to AddLumpedPortModesForSynthesis. The modal field is evaluated at a
  // single reference frequency (typically the band center) and projected onto the
  // parent ND space, restricted to the port boundary attributes.
  //
  // The mode field is generally complex; UpdatePROM splits it into real and imaginary
  // basis vectors as needed (only those that pass the orthogonalisation tolerance are
  // retained). The hybrid weight matrix W (now extended to include wave-port boundary
  // mass, see HybridBulkBoundaryOperator::HybridBulkBoundaryOperator) enforces the
  // boundary-overlap orthogonality condition for synthesis.
  ComplexVector vec;
  vec.SetSize(space_op.GetNDSpace().GetTrueVSize());
  vec.UseDevice(true);
  vec = 0.0;

  for (const auto &[port_idx, port_data] : space_op.GetWavePortOp())
  {
    if (!port_data.include_in_synthesis)
    {
      // The boundary condition for this port is still applied (see WavePortOperator),
      // but no port-mode vector is added to the PROM basis. Excited ports always have
      // include_in_synthesis = true (enforced by the config parser) so the excitation
      // vector is never silently dropped here.
      continue;
    }
    space_op.GetWavePortFieldVectorPrimaryEt(port_idx, omega_ref, vec);
    // A mode whose imaginary part is below the tolerance of its mode solve is real (a TE or
    // TEM mode of a homogeneous lossy medium, after the phase normalization of the mode),
    // and that part is noise of the solve. As a basis vector it would be a node of the
    // synthesized circuit, scaled by its Gram-Schmidt norm (of the size of the noise),
    // which leaves the synthesized pencil numerically singular.
    if (linalg::Norml2(space_op.GetComm(), vec.Imag()) <=
        waveport_mode_tol.at(port_idx) * linalg::Norml2(space_op.GetComm(), vec.Real()))
    {
      vec.Imag() = 0.0;
    }
    UpdatePROM(vec, fmt::format("waveport_{:d}", port_idx));
  }
}

void RomOperator::AddLumpedPortAnchorModesForSynthesis(const std::vector<double> &nu)
{
  MFEM_VERIFY(!nu.empty() && nu.front() > 0.0 &&
                  std::ranges::adjacent_find(nu, std::ranges::greater_equal{}) == nu.end(),
              "Anchor solves require distinct positive screening frequencies in ascending "
              "order!");
  if (NumSynthesisAnchorPorts() == 0)
  {
    return;
  }

  // The anchor is the screened quasistatic response (K₀ + ν²M) x(ν) = b_p to the drive b_p
  // of the port node (see below), where K₀ = K + A2(0) is the static system stiffness: the
  // ω → 0 limit of the system matrix A(ω) = K + iωC − ω²M + A2(ω) without its mass term.
  // Damping (iωC) vanishes in this limit, and so do the frequency-dependent terms A2(ω) of
  // frequency-dependent permittivity (whose ε∞ is part of M), and of surface conductivity,
  // which enters at s = ν instead, where a good conductor is nearly PEC; an inductive
  // rational surface impedance (Zs ~ s·L as s → 0) keeps a finite DC Robin term,
  // the capacitive (s²) terms of the rational surface impedances, which synthesis puts in
  // the capacitance matrix, are evaluated at s = ν with the screening term ν²M, and the
  // wave ports (whose DC limit this is for TEM modes only) and the second-order
  // farfield pole at ω = 0 are omitted (see
  // SpaceOperator::AddExtraSystemBdrCoefficients(QuasistaticLimit, ...)). When no port or
  // boundary inductance is negative, the positive mass coefficient makes the (real part of
  // the) system positive definite — unlike the driven system at real frequency ω, which is
  // indefinite (K − ω²M) and can resonate with band or near-degenerate modes — and gives a
  // positive-definite preconditioner without the sign-shift heuristic used for the driven
  // case. A negative port inductance (the linearized inductance of a Josephson junction
  // biased at a phase beyond π/2, for example) makes both indefinite, and the system
  // singular when ν² = −ω_m² for a mode of the linearized model with ω_m² < 0; the anchor
  // is otherwise still the quasistatic response of the port. The preconditioner is
  // assembled from the same quasistatic boundary terms (no boundary is evaluated at ω = 0,
  // where the second-order farfield and surface conductivity terms are singular and a wave
  // port has no mode).
  //
  // The screening biases the anchor away from the unscreened (bare inductive-limit)
  // response x₀ solving K₀ x₀ = b_p: in ε = ν² the resolvent expansion is
  //
  //   x(ε) = x₀ − ε K₀⁻¹ M x₀ + O(ε²),
  //
  // so the exported column satisfies L⁻¹ v + ν² C v = s e_p rather than L⁻¹ v = s e_p, an
  // O((ν/ω)²) relative deviation from the bare L-column identity. With x(ν) in the basis,
  // the static response b_pᵀ K₀⁻¹ b_p of the reduced model is accurate to O(ν⁴) all the
  // same, since the Galerkin error of a quadratic form is the square of the field error.
  //
  // Each further screening frequency ν_k adds the screened response x(ν_k) of every
  // anchored port, the response of the lossless DC-limit model at the imaginary frequency
  // s = ν_k, as its own basis vector.
  // As the reduced system is a Galerkin projection of a symmetric system, the synthesized
  // matrices then reproduce the screened port response b_pᵀ (K₀ + ν_k²M)⁻¹ b_p and its
  // derivative in ν_k² exactly, and, when no port inductance is negative (the system is
  // then positive definite), the response at every other imaginary frequency is a lower
  // bound which each added vector raises toward the full one. This is useful above the
  // sweep band, where the samples do not resolve the response.
  Mpi::Print("\nComputing anchor solves for {:d} lumped port{} at {:d} screening "
             "frequenc{} (ν² screening)\n",
             NumSynthesisAnchorPorts(), (NumSynthesisAnchorPorts() > 1) ? "s" : "",
             nu.size(), (nu.size() > 1) ? "ies" : "y");

  ComplexVector rhs, u;
  rhs.SetSize(space_op.GetNDSpace().GetTrueVSize());
  rhs.UseDevice(true);
  u.SetSize(space_op.GetNDSpace().GetTrueVSize());
  u.UseDevice(true);

  // One (expensive) operator and preconditioner assembly for each frequency, shared by all
  // anchored ports: the quasistatic anchors at the lowest frequency, and the screened ones
  // at the others. The DC limit of the frequency-dependent boundary terms (null when none
  // contributes) has the capacitive terms of the rational surface impedances at s = ν.
  for (std::size_t k = 0; k < nu.size(); k++)
  {
    const SpaceOperator::QuasistaticLimit qs{nu[k] * nu[k]};
    auto A2_qs = space_op.GetExtraSystemMatrix(qs, Operator::DIAG_ZERO);
    auto A = space_op.GetSystemMatrix(
        std::complex<double>(1.0, 0.0), std::complex<double>(0.0, 0.0),
        std::complex<double>(nu[k] * nu[k], 0.0), K.get(), C.get(), M.get(), A2_qs.get());
    auto P = space_op.GetPreconditionerMatrix<ComplexOperator>(1.0 + 0.0i, 0.0 + 0.0i,
                                                               nu[k] * nu[k] + 0.0i, qs);
    // The solver of the HDM solves, repurposed for the anchor solves. Each starts from
    // zero, not from the response of the previous port (or the contents of u before the
    // first solve).
    ksp->SetOperators(*A, *P);
    ksp->SetInitialGuess(false);
    for (const auto &[port_idx, port_data] : space_op.GetLumpedPortOp())
    {
      if (!port_data.synthesis_anchor)
      {
        continue;
      }
      // The drive of the port node: b_p = W v_p for the basis vector v_p of the port, the
      // boundary load of the port mode as represented in the basis (W does not couple the
      // port and bulk dofs), whose projection onto the W-orthonormal basis is e_p.
      const long j = LabelIndex(v_node_label, fmt::format("port_{:d}_re", port_idx));
      MFEM_VERIFY(j >= 0 && weight_op_W,
                  "Lumped port " << port_idx
                                 << " has no basis vector for its anchor solve!");
      weight_op_W->Mult(V[j], rhs.Real());
      rhs.Imag() = 0.0;
      linalg::SetSubVector(rhs.Real(), space_op.GetNDDbcTDofLists().back(), 0.0);
      ksp->Mult(rhs, u);
      if (!ksp->GetConverged())
      {
        Mpi::Warning(space_op.GetComm(),
                     "The anchor solve of lumped port {:d} at screening frequency {:d} of "
                     "{:d} did not converge!\n",
                     port_idx, k + 1, nu.size());
      }
      // Keep only the real part, a real field configuration: the drive is real, and so is
      // the system, except with a material loss tangent, whose complex mass matrix gives
      // the response an imaginary part of O(tan δ) and changes its real part by O(tan²δ).
      u.Imag() = 0.0;
      UpdatePROM(u, (k == 0) ? fmt::format("anchor_{:d}", port_idx)
                             : fmt::format("anchor_{:d}_nu{:d}", port_idx, k));
    }
  }

  // The solver still refers to the operators of the last anchor solves, which no longer
  // exist: release the HDM operators too, so that the next HDM solve sets its operators.
  ReleaseHDMOperators();
}

Eigen::VectorXcd RomOperator::UpdatePROM(const ComplexVector &u,
                                         std::string_view node_label,
                                         bool abort_if_dependent)
{
  // Update PROM basis V. The basis is always real (each complex solution adds two basis
  // vectors, if it has a nonzero real and imaginary parts).
  BlockTimer bt(Timer::CONSTRUCT_PROM);
  MPI_Comm comm = space_op.GetComm();
  pml_samples.reset();
  pml_online_fit.reset();

  const auto norm_re = linalg::Norml2(comm, u.Real());
  const auto norm_im = linalg::Norml2(comm, u.Imag());
  const auto norm_tol = ORTHOG_TOL * std::sqrt(norm_re * norm_re + norm_im * norm_im);
  const bool has_real = (norm_re > norm_tol);
  const bool has_imag = (norm_im > norm_tol);

  const std::size_t dim_V_old = V.size();
  const auto dim_V_max = static_cast<Eigen::Index>(dim_V_old + has_real + has_imag);
  orth_R.conservativeResizeLike(Eigen::MatrixXd::Zero(dim_V_max, dim_V_max));

  // Small lambda to add the real or imaginary part of u to the basis. It returns the
  // coefficients of the part in the basis, its column of R: the projections onto the
  // previous basis vectors, and the norm of the remainder, which is the new basis vector. A
  // part whose remainder is below the linear dependence tolerance is in the span of the
  // basis to the orthogonalization tolerance: it is not added, and its coefficients are its
  // projections. The abort for a dependent part happens after the lambda. This is done for
  // MPI syncronization reasons. If the MFEM_ABORT throws / aborts on one rank why others
  // are in an inconsistent state, this could lead to MPI communication failures in the
  // memory unwinding and global MPI hard crash (e.g. in the unit tests).
  bool dependent = false;
  auto add_real_vector_to_basis = [&](const Vector &vector, bool imag)
  {
    auto dim_V = V.size();
    MFEM_VERIFY(dim_V < V.capacity(),
                "PROM basis storage exceeded. Please increase maximum number of prom "
                "vector per excitation using AdaptiveMaxSamples.");
    auto &v = V.emplace_back(vector);
    // MGS and DEFAULT are applied as CGS2, which is as stable with two reductions instead
    // of one per basis vector.
    const bool refine = (orthog_type != Orthogonalization::CGS);
    double *H = orth_R.col(dim_V).data();
    const auto [pre_norm, norm] = linalg::OrthogonalizeColumnCGS(
        comm, std::span(V), H, refine, weight_op_W ? &*weight_op_W : nullptr, &r);
    if (norm <= ORTHOG_TOL * pre_norm)
    {
      V.pop_back();
      dependent = true;
      if (!abort_if_dependent)
      {
        Mpi::Print(" {} part of {} is in the span of the PROM basis to the "
                   "orthogonalization tolerance (relative remainder {:.3e}): not added\n",
                   imag ? "Imaginary" : "Real", node_label, norm / pre_norm);
      }
      return Eigen::VectorXd(orth_R.col(dim_V));
    }
    orth_R(dim_V, dim_V) = norm;
    v *= 1.0 / norm;
    v_node_label.emplace_back(fmt::format("{}_{}", node_label, imag ? "im" : "re"));
    return Eigen::VectorXd(orth_R.col(dim_V));
  };

  // Coefficients of u in the updated basis (a part below the tolerance relative to u is
  // dropped).
  Eigen::VectorXcd c = Eigen::VectorXcd::Zero(dim_V_max);
  if (has_real)
  {
    c.real() = add_real_vector_to_basis(u.Real(), false);
  }
  if (has_imag && !(dependent && abort_if_dependent))
  {
    c.imag() = add_real_vector_to_basis(u.Imag(), true);
  }
  if (dependent && abort_if_dependent)
  {
    // Leave the basis unchanged, so that the PROM is consistent if the error is caught.
    V.resize(dim_V_old);
    v_node_label.resize(dim_V_old);
    orth_R.conservativeResize(dim_V_old, dim_V_old);
    MFEM_ABORT("Linearly dependent vector added to PROM basis. This indicates a "
               "convergence issue or a code error (the same vector was added multiple "
               "times accidentally).");
  }
  const std::size_t dim_V_new = V.size();
  orth_R.conservativeResize(dim_V_new, dim_V_new);
  c.conservativeResize(dim_V_new);
  if (dim_V_new == dim_V_old)
  {
    return c;
  }

  // Update the projections for the new basis vectors (the resized matrices keep those for
  // the previous ones): the operators, the excitations, the Floquet port mode components,
  // and the Gram matrix, together. With a Floquet wave vector, the stiffness matrix can be
  // nonsymmetric: Hermitian (domain Floquet terms) or with an antisymmetric real part
  // (Floquet terms of second-order farfield boundaries, with a frequency dependent wave
  // vector).
  const auto n0 = static_cast<int>(dim_V_old), n = static_cast<int>(dim_V_new);
  BasisProjection proj(V, n0);
  Kr.conservativeResize(n, n);
  proj.AddOperator(*K, Kr, space_op.HasSymmetricStiffnessMatrix());
  if (C)
  {
    Cr.conservativeResize(n, n);
    proj.AddOperator(*C, Cr, !space_op.GetMaterialOp().HasFloquetFrequencyScaling());
  }
  Mr.conservativeResize(n, n);
  proj.AddOperator(*M, Mr, true);
  for (auto &term : bdr_terms)
  {
    term.Ar.conservativeResize(n, n);
    proj.AddOperator(*term.op, term.Ar, term.symmetric);
  }
  RHS1r.conservativeResizeLike(Eigen::MatrixXcd::Zero(n, RHS1.size()));
  for (std::size_t k = 0; k < RHS1.size(); k++)
  {
    if (has_RHS1[k])
    {
      proj.AddVector(RHS1[k], &RHS1r(n0, k));
    }
  }
  for (auto &pw : plane_wave_terms)
  {
    // Rows of U_X = D_Xᵀ V on the layer dofs, for the new basis vectors.
    const std::array<const ComplexOperator *, 3> X = {K.get(), C.get(), M.get()};
    ComplexVector v(r.Size()), y(r.Size());
    v.UseDevice(true);
    y.UseDevice(true);
    mfem::Array<bool> in_layer(r.Size());
    in_layer = false;
    for (int i = 0; i < pw.tdofs.Size(); i++)
    {
      in_layer[pw.tdofs[i]] = true;
    }
    for (std::size_t x = 0; x < X.size(); x++)
    {
      if (!X[x])
      {
        continue;
      }
      pw.U[x].conservativeResize(pw.tdofs.Size(), n);
      for (int j = n0; j < n; j++)
      {
        v.Real() = V[j];
        v.Imag() = 0.0;
        ApplyPlaneWaveCoupling(*X[x], *pw.tf_marker, v, y, true);
        const auto *yr = y.Real().HostRead();
        const auto *yi = y.Imag().HostRead();
        for (int i = 0; i < pw.tdofs.Size(); i++)
        {
          pw.U[x](i, j) = std::complex<double>(yr[pw.tdofs[i]], yi[pw.tdofs[i]]);
        }
        // The rows outside of the layer must vanish (see PlaneWaveOperator::GetLayer):
        // they have no contribution at all, so their norm is computed directly (not as a
        // difference of norms, which is only zero up to roundoff).
        double norm2[2] = {0.0, 0.0};  // Of D_Xᵀ V[j], everywhere and outside of the layer
        for (int i = 0; i < y.Size(); i++)
        {
          const double yi2 = yr[i] * yr[i] + yi[i] * yi[i];
          norm2[0] += yi2;
          norm2[1] += in_layer[i] ? 0.0 : yi2;
        }
        Mpi::GlobalSum(2, norm2, space_op.GetComm());
        MFEM_VERIFY(norm2[1] <= 1.0e-24 * norm2[0],
                    "Plane wave " << pw.excitations[0]
                                  << ": the coupling of the total-field region and the "
                                     "rest of the domain has rows outside of the layer of "
                                     "dofs of its excitation (relative norm "
                                  << std::sqrt(norm2[1] / norm2[0]) << ")!");
      }
    }
  }
  floquet_comp_V.conservativeResize(n, 3 * floquet_orders.size());
  for (std::size_t k = 0; k < floquet_orders.size(); k++)
  {
    for (std::size_t d = 0; d < 3; d++)
    {
      proj.AddVector(floquet_orders[k].second->v_comp[d], &floquet_comp_V(n0, 3 * k + d));
    }
  }
  // Inner products of the new basis vectors with the basis, for the Gram matrix.
  Eigen::MatrixXcd G = Eigen::MatrixXcd::Zero(n, n - n0);
  if (weight_op_W)
  {
    for (int j = n0; j < n; j++)
    {
      proj.Add(nullptr, V[j], 0, &G(0, j - n0), false);
    }
  }
  proj.Compute(comm);

  if (weight_op_W)
  {
    // Extend the Cholesky factor of VᵀV.
    const Eigen::MatrixXd Gr = G.real();
    gram_L.conservativeResizeLike(Eigen::MatrixXd::Zero(n, n));
    auto L21 = gram_L.bottomLeftCorner(n - n0, n0);
    L21 = gram_L.topLeftCorner(n0, n0)
              .triangularView<Eigen::Lower>()
              .solve(Gr.topRows(n0))
              .transpose();
    // The Schur complement is positive definite, unless the new vectors are dependent on
    // the previous ones to round-off in the Euclidean inner product (W is ill-conditioned
    // on the basis). Then its eigenvalues are clamped, which only affects the error
    // estimate.
    Eigen::MatrixXd S = Gr.bottomRows(n - n0) - L21 * L21.transpose();
    Eigen::LLT<Eigen::MatrixXd> llt(S);
    if (llt.info() != Eigen::Success)
    {
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(S);
      const double floor = n * std::numeric_limits<double>::epsilon() *
                           Gr.bottomRows(n - n0).diagonal().maxCoeff();
      Mpi::Warning("Euclidean Gram matrix of the PROM basis is not positive definite to "
                   "round-off (smallest eigenvalue {:.3e}, floor {:.3e}); the adaptive "
                   "error estimate may be less accurate!\n",
                   eig.eigenvalues().minCoeff(), floor);
      llt.compute(eig.eigenvectors() * eig.eigenvalues().cwiseMax(floor).asDiagonal() *
                  eig.eigenvectors().transpose());
    }
    gram_L.bottomRightCorner(n - n0, n - n0) = llt.matrixL();
  }
  return c;
}

void RomOperator::TruncatePROM(std::size_t n)
{
  MFEM_VERIFY(n <= V.size(), "Cannot truncate the PROM basis to more vectors than it has!");
  const auto ne = static_cast<Eigen::Index>(n);
  pml_samples.reset();
  pml_online_fit.reset();
  V.resize(n);
  v_node_label.resize(n);
  orth_R.conservativeResize(ne, ne);
  Kr.conservativeResize(ne, ne);
  if (C)
  {
    Cr.conservativeResize(ne, ne);
  }
  Mr.conservativeResize(ne, ne);
  for (auto &term : bdr_terms)
  {
    term.Ar.conservativeResize(ne, ne);
  }
  RHS1r.conservativeResize(ne, Eigen::NoChange);
  for (auto &pw : plane_wave_terms)
  {
    for (auto &U : pw.U)
    {
      if (U.size() > 0)
      {
        U.conservativeResize(Eigen::NoChange, ne);
      }
    }
  }
  floquet_comp_V.conservativeResize(ne, Eigen::NoChange);
  if (weight_op_W)
  {
    // The Cholesky factor of the leading block of the Gram matrix is the leading block of
    // its factor.
    gram_L.conservativeResize(ne, ne);
  }
  if (V_wp_dim > n)
  {
    for (auto &[port_idx, vp] : V_wp)
    {
      vp.resize(n);
    }
    V_wp_dim = n;
  }

  // The PROM system and solutions of the last SolvePROM, and the port pairings cached with
  // them, are those of the larger basis.
  Ar.resize(0, 0);
  Y.resize(0, 0);
  sV_wp_full.clear();
}

RomOperator::SampleUpdate RomOperator::AddSamplePROM(int excitation_idx, double omega,
                                                     ComplexVector &u,
                                                     std::string_view node_label,
                                                     double tol)
{
  MPI_Comm comm = space_op.GetComm();
  SampleUpdate update;
  const std::size_t n0 = V.size();

  // PROM solution at ω before the update. TruncatePROM restores this PROM exactly, so only
  // the sample changes between the attempts below.
  SolvePROM(omega, excitation_idx);
  const Eigen::VectorXcd x0 = GetReducedSolution(excitation_idx);
  while (true)
  {
    // Relative PROM error at ω before the update, from the coefficients of u in the updated
    // basis. The error decides whether to sample again, so it must be the same on every
    // process, while the replicated dense computations can differ in round-off between
    // them.
    Eigen::VectorXcd d = -x0;
    update.c = UpdatePROM(u, node_label, false);
    d.conservativeResizeLike(Eigen::VectorXcd::Zero(update.c.size()));
    update.error = BasisNorm(update.c + d) / BasisNorm(update.c);
    Mpi::GlobalMax(1, &update.error, comm);
    // Relative PROM error at ω with u in the basis: the Galerkin PROM reproduces an
    // accurate sample in its basis. If it does not reproduce u to tol, remove u, refine it
    // and add it again. If u is in the span of the basis, the PROM is unchanged and this is
    // the error before the update.
    double error_full = update.error;
    if (V.size() > n0)
    {
      SolvePROM(omega, excitation_idx);
      const Eigen::VectorXcd y = GetReducedSolution(excitation_idx);
      error_full = BasisNorm(update.c - y) / BasisNorm(update.c);
      Mpi::GlobalMax(1, &error_full, comm);
    }
    update.reproduced = (error_full < tol);
    if (update.reproduced || update.num_refined == max_refine)
    {
      break;
    }
    TruncatePROM(n0);
    RefineHDM(u);
    update.num_refined++;
  }

  // The system of the HDM solve is no longer needed.
  ReleaseHDMOperators();
  return update;
}

double RomOperator::FindMaxError(int excitation_idx) const
{
  return mri.at(excitation_idx).FindMaxError(space_op.GetComm());
}

double RomOperator::FindMaxError(int excitation_idx,
                                 const std::vector<std::pair<double, double>> &exclude,
                                 const std::vector<double> &candidates) const
{
  return mri.at(excitation_idx).FindMaxError(space_op.GetComm(), exclude, candidates);
}

void RomOperator::UpdateMRI(int excitation_idx, double omega, const Eigen::VectorXcd &c)
{
  BlockTimer bt(Timer::CONSTRUCT_PROM);
  // The MRI needs the coefficients in an orthonormal basis: with a weight operator, those
  // in the basis Q of V = Q Lᵀ.
  auto &mri_e = mri.at(excitation_idx);
  if (weight_op_W)
  {
    mri_e.AddSolutionSample(omega, gram_L.topRows(c.size()).transpose() * c);
  }
  else
  {
    mri_e.AddSolutionSample(omega, c);
  }
}

double RomOperator::BasisNorm(const Eigen::VectorXcd &c) const
{
  return weight_op_W ? (gram_L.topRows(c.size()).transpose() * c).norm() : c.norm();
}

void RomOperator::PrepareOnlinePhase()
{
  // Rational fit of the frequency-dependent PML terms for the final basis, which replaces
  // their per-frequency assembly and projection if it is accurate to near machine
  // precision and cheaper (fewer samples than online frequencies).
  pml_online_fit.reset();
  if (has_pml_A2 && !V.empty() && sweep_omega_max > sweep_omega_min)
  {
    constexpr double online_tol = 1.0e-10;
    constexpr int max_poles = 16;
    if (sweep_omega_samples.size() > PML_FIT_SAMPLES + PML_CHECK_SAMPLES)
    {
      for (int m = 0; m <= max_poles; m++)
      {
        auto fit = FitPMLExtraSystem(GetPMLPoles(m));
        if (fit.rel_err <= online_tol)
        {
          Mpi::Print(" Frequency-dependent PML: online rational fit with {:d} pole{} "
                     "(residual {:.3e})\n",
                     m, (m == 1) ? "" : "s", fit.rel_err);
          pml_online_fit = std::move(fit);
          break;
        }
      }
      if (!pml_online_fit)
      {
        Mpi::Print(" Frequency-dependent PML: no accurate online rational fit, using "
                   "per-frequency projection\n");
      }
    }
  }
}

void RomOperator::SolvePROM(double omega, std::optional<int> only_excitation)
{
  BlockTimer bt(Timer::SOLVE_PROM);

  // Assemble the PROM linear system at the given frequency. The PROM system is defined by
  // the matrix Aᵣ(ω) = Kᵣ + iω Cᵣ - ω² Mᵣ + Vᴴ (A2(ω) + F(ω)) V and source vectors
  // RHSᵣ(ω) = iω RHS1ᵣ + Vᴴ RHS2(ω), all from reduced quantities (no HDM-size work), except
  // for the incident field of plane waves, which is interpolated on the layer of elements
  // around their total-field region. It is factored once and solved for every excitation.
  // The PROM is solved on every process so the matrix-vector product for vector expansion
  // does not require communication.
  const auto &excitations = space_op.GetPortExcitations();
  Y.resize(V.size(), excitations.Size());
  if (V.empty())
  {
    return;
  }

  // Refresh the wave and Floquet port states (propagation constants, modes, and the
  // Floquet mode vectors when k_F scales with frequency) for the boundary terms, the
  // corrections, the excitations, and the postprocessing. The wave port modes are solved
  // here (timed and reported as for the HDM), not on first use.
  space_op.GetWavePortOp().PrepareFrequency(omega);
  space_op.GetFloquetPortOp().Initialize(omega);

  // The frequency-dependent boundary terms are added in factored form, as a scalar times
  // a projected ω-independent operator. For wave ports, the scalar is the propagation
  // constant of the port mode prepared above (GetWavePortKn).
  Ar = Kr;
  if (C)
  {
    Ar += (1i * omega) * Cr;
  }
  Ar += (-omega * omega) * Mr;
  for (const auto &term : bdr_terms)
  {
    const auto f = GetBoundaryTermCoefficient(term, omega);
    if (f != 0.0)
    {
      Ar += f * term.Ar;
    }
  }
  if (has_pml_A2)
  {
    // Frequency-dependent PML regions: the PML tensors are not separable in ω, so their
    // terms are evaluated from the rational fit for the final basis during the online
    // phase, or otherwise assembled and projected at each frequency (n HDM operator
    // applications).
    Ar += pml_online_fit ? pml_online_fit->Evaluate(omega) : ProjectPMLExtraSystem(omega);
  }

  // Add the low-rank wave-port modal correction Wᵣ(ω) = Σ_k g_k(ω) (Vᵀs_k)(Vᵀs_k)ᵀ, the
  // Galerkin projection of the complex-symmetric W = Σ_k g_k s_k s_kᵀ that the uniform
  // path applies via GetExtraSystemOperator (V is real, so Vᴴ = Vᵀ). Reassembled per ω
  // since the modal fields and reactions change with frequency, but independent of the
  // excitation so it is shared by every excitation at this ω. Without it Aᵣ carries only
  // i·kₙ·M while the reduced RHS carries the full modal n×H, breaking unitarity for
  // reactive/TM modes; for TEM modes s_full = s_scalar and Wᵣ ≡ 0.
  AddWavePortModalCorrection(omega);

  // Add the low-rank Floquet port DtN correction Fᵣ = Σ_k g_k(ω) (Vᵀv_k)(Vᵀv_k)ᴴ.
  for (std::size_t k = 0; k < floquet_orders.size(); k++)
  {
    const auto &[port_idx, order] = floquet_orders[k];
    if (!HasFlag(order->use, FloquetModeUse::Dtn))
    {
      continue;
    }
    const auto &port = space_op.GetFloquetPortOp().GetPort(port_idx);
    for (bool is_te : {true, false})
    {
      const auto g = port.ComputeDtNCorrectionCoeff(*order, is_te);
      if (g != 0.0)
      {
        const Eigen::VectorXcd vV = GetFloquetModeProjection(k, is_te);
        Ar.noalias() += g * vV * vV.adjoint();
      }
    }
  }

  for (Eigen::Index k = 0; const auto &[idx, data] : excitations)
  {
    if (only_excitation && *only_excitation != idx)
    {
      Y.col(k++).setZero();
      continue;
    }
    const int excitation_idx = idx;

    // Wave-port excitation RHS2(ω) = −2iω sqrt(2) Σ_p s_full,p over the ports excited by
    // this excitation index (see WavePortOperator::AddExcitationBdrCoefficients), from the
    // pairings Vᵀs_full,p at this frequency.
    Eigen::VectorXcd b = (1i * omega) * RHS1r.col(k);
    for (const auto &[port_idx, port_data] : space_op.GetWavePortOp())
    {
      if (port_data.excitation == excitation_idx)
      {
        b += std::complex<double>(0.0, -2.0 * omega *
                                           electromagnetics::UnitPowerAmplitude(true)) *
             sV_wp_full.at(port_idx);
      }
    }
    // Floquet port excitation Σ_p s_p conj(v_p) over the (0,0) modes of the ports excited
    // by this excitation index (see FloquetPortData::AddExcitationVector).
    for (std::size_t l = 0; l < floquet_orders.size(); l++)
    {
      const auto &[port_idx, order] = floquet_orders[l];
      const auto &port = space_op.GetFloquetPortOp().GetPort(port_idx);
      if (port.excitation != excitation_idx || order->m != 0 || order->n != 0)
      {
        continue;
      }
      const auto s = port.GetExcitationCoefficients(omega);
      for (bool is_te : {true, false})
      {
        if (s[is_te ? 0 : 1] != 0.0)
        {
          b += s[is_te ? 0 : 1] * GetFloquetModeProjection(l, is_te).conjugate();
        }
      }
    }
    // Plane wave excitation Σ_X c_X U_Xᵀ g(ω), with the incident field on the layer dofs
    // only, summed over the processes.
    for (const auto &pw : plane_wave_terms)
    {
      if (std::ranges::find(pw.excitations, excitation_idx) == pw.excitations.end())
      {
        continue;
      }
      ComplexVector g;
      space_op.GetPlaneWaveOp().GetIncidentField(excitation_idx, omega,
                                                 space_op.GetNDSpace(), pw.elements, g);
      Eigen::VectorXcd gl(pw.tdofs.Size());
      const auto *gr = g.Real().HostRead();
      const auto *gi = g.Imag().HostRead();
      for (int i = 0; i < pw.tdofs.Size(); i++)
      {
        gl(i) = std::complex<double>(gr[pw.tdofs[i]], gi[pw.tdofs[i]]);
      }
      const std::array<std::complex<double>, 3> c_X = {1.0, 1i * omega, -omega * omega};
      Eigen::VectorXcd bl = Eigen::VectorXcd::Zero(b.size());
      for (std::size_t x = 0; x < c_X.size(); x++)
      {
        if (pw.U[x].size() > 0)
        {
          bl.noalias() += c_X[x] * (pw.U[x].transpose() * gl);
        }
      }
      Mpi::GlobalSum(2 * static_cast<int>(bl.size()), reinterpret_cast<double *>(bl.data()),
                     space_op.GetComm());
      b += bl;
    }
    Y.col(k++) = b;
  }
  if (SolveReducedSystem(space_op.GetComm(), Ar, Y) && !warned_qr)
  {
    Mpi::Warning(space_op.GetComm(),
                 "PROM system is singular or its LU solution is inaccurate at ω = "
                 "{:.3e}; using rank-revealing QR (further occurrences are not "
                 "reported)!\n",
                 omega);
    warned_qr = true;
  }
}

void RomOperator::ExpandPROMSolution(int excitation_idx, ComplexVector &u) const
{
  BlockTimer bt(Timer::SOLVE_PROM);
  if (V.empty())
  {
    u = 0.0;
    return;
  }
  const Eigen::VectorXcd y = Y.col(GetExcitationColumn(excitation_idx));
  linalg::LinearCombination(V, {y.data(), static_cast<std::size_t>(y.size())}, u);
}

RomOperator::WavePortDispersionFit
RomOperator::FitWavePortDispersion(int port_idx, const Eigen::MatrixXcd &Mp_r) const
{
  // Sample kₙ,p on the sweep band, fit a quadratic, optionally augment with AAA on the
  // residual. Returns a packed result describing the chosen regime and the fit data.
  WavePortDispersionFit fit;
  fit.port_idx = port_idx;

  // kₙ(ω) is sampled by re-solving the per-port cross-section EVP at each ω (the
  // dominant cost here), so the sample counts are deliberately small. The model is at most
  // an order-2 polynomial plus a few AAA poles, so a modest fit grid suffices, and a
  // smooth analytic kₙ(ω) needs only a handful of out-of-sample points to bound the fit
  // residual. n_fit is AAA's candidate pool (it greedily selects support points FROM these
  // samples — it does not sample new ω), so it must comfortably exceed the pole budget.
  //
  // Both grids are Chebyshev–Gauss–Lobatto nodes on [w_lo, w_hi].
  const int n_fit = std::max(12, 2 * static_cast<int>(waveport_synthesis_order_max) + 4);
  const int n_dense = 2 * n_fit;
  auto fit_omegas = SampleChebyshevLobatto(sweep_omega_min, sweep_omega_max, n_fit);
  auto dense_omegas = SampleChebyshevGauss(sweep_omega_min, sweep_omega_max, n_dense);

  // Sample kₙ,p on the fit and validation grids. Each call triggers (or hits the cache of)
  // WavePortData::Initialize. Cheap because the cross-section EVP is small. kₙ is complex
  // for a lossy port mode: its imaginary part, the attenuation of the mode, is fit along
  // with the real part so the synthesized port load carries it like the full and
  // reduced-order models. For a lossless port mode, the imaginary part is roundoff: drop it
  // when it is below the fit tolerance, so that a lossless port line keeps a real fit (and
  // real-valued port load matrices).
  Eigen::VectorXcd y_fit(n_fit), y_dense(n_dense);
  for (int i = 0; i < n_fit; i++)
  {
    y_fit(i) = space_op.GetWavePortOp().GetWavePortKn(port_idx, fit_omegas[i]);
  }
  for (int i = 0; i < n_dense; i++)
  {
    y_dense(i) = space_op.GetWavePortOp().GetWavePortKn(port_idx, dense_omegas[i]);
  }
  const double max_abs_kn =
      std::max(y_fit.cwiseAbs().maxCoeff(), y_dense.cwiseAbs().maxCoeff());
  const double max_abs_imag =
      std::max(y_fit.imag().cwiseAbs().maxCoeff(), y_dense.imag().cwiseAbs().maxCoeff());
  if (max_abs_imag <= waveport_synthesis_tol * max_abs_kn)
  {
    y_fit = y_fit.real().cast<std::complex<double>>();
    y_dense = y_dense.real().cast<std::complex<double>>();
  }
  const double max_abs_truth = y_dense.cwiseAbs().maxCoeff();

  // LSQ polynomial fit at order 2 in ω. Higher orders cannot be absorbed into the
  // K + iωC − ω²M synthesis structure (cf. design notes). Real samples give real
  // coefficients (imaginary parts exactly zero).
  Eigen::Vector3cd coeffs = FitQuadratic(fit_omegas, y_fit);
  fit.alpha0c = coeffs(0);
  fit.alpha1c = coeffs(1);
  fit.alpha2c = coeffs(2);

  // Residual on the dense grid: relative error on kₙ. The 1/(ωμ) factor in the
  // wave-port admittance Y_p(ω) = kₙ,p(ω)/(iωμ) cancels in the ratio, so kₙ is the
  // right proxy for the user-visible synthesis accuracy (no HDM data required).
  double max_rel = 0.0;
  for (int i = 0; i < n_dense; i++)
  {
    // fit.aux is still empty here, so EvaluateWavePortKnFit returns the bare polynomial.
    max_rel = std::max(max_rel,
                       std::abs(EvaluateWavePortKnFit(fit, dense_omegas[i]) - y_dense(i)));
  }
  fit.rel_err_polynomial = (max_abs_truth > 0.0) ? max_rel / max_abs_truth : 0.0;
  fit.rel_err_augmented = fit.rel_err_polynomial;
  const bool meets_tol = (fit.rel_err_polynomial <= waveport_synthesis_tol);

  fit.regime = meets_tol ? WavePortRegime::Polynomial : WavePortRegime::Augmented;

  if (fit.regime == WavePortRegime::Polynomial)
  {
    Mpi::Print(" Wave port {:d}: polynomial synthesis residual {:.3e} (tol {:.3e}, "
               "α₀={:.3e}{:+.3e}i, α₁={:.3e}{:+.3e}i, α₂={:.3e}{:+.3e}i)\n",
               port_idx, fit.rel_err_polynomial, waveport_synthesis_tol, fit.alpha0c.real(),
               fit.alpha0c.imag(), fit.alpha1c.real(), fit.alpha1c.imag(),
               fit.alpha2c.real(), fit.alpha2c.imag());
    return fit;
  }

  // Augmented regime: AAA rational fit on the polynomial residual δkₙ(ω). Cap the
  // pole count at the internal guard waveport_synthesis_order_max.
  Eigen::VectorXcd F_aaa(n_fit);
  for (int i = 0; i < n_fit; i++)
  {
    F_aaa(i) = y_fit(i) - EvaluateWavePortKnFit(fit, fit_omegas[i]);
  }
  auto pr = FitResidualPoles(fit_omegas, F_aaa, waveport_synthesis_tol, max_abs_truth,
                             waveport_synthesis_order_max);

  // Fold any polynomial quotient from the barycentric-to-pole conversion into the base
  // quadratic.
  FoldAAAPolynomialIntoQuadratic(pr, fit.alpha0c, fit.alpha1c, fit.alpha2c);
  const std::complex<double> aaa_q0 = pr.polynomial.size() > 0 ? pr.polynomial(0) : 0.0;

  auto [poles, residues] = ToPoleResidueVectors(pr);

  WavePortAuxBlock blk;
  blk.port_idx = port_idx;
  AddAuxBlockDirections(blk, Mp_r, waveport_synthesis_rank_tol);
  blk.poles = std::move(poles);
  blk.residues = std::move(residues);
  // Attach the aux block now so EvaluateWavePortKnFit picks up the AAA poles for the
  // augmented-model residual check below.
  fit.aux = std::move(blk);

  // Re-evaluate residual on the dense grid using the augmented model, via the shared
  // evaluator (α-polynomial + Σ rₖ/(ω−pₖ)).
  max_rel = 0.0;
  for (int i = 0; i < n_dense; i++)
  {
    max_rel = std::max(max_rel,
                       std::abs(EvaluateWavePortKnFit(fit, dense_omegas[i]) - y_dense(i)));
  }
  fit.rel_err_augmented = (max_abs_truth > 0.0) ? max_rel / max_abs_truth : 0.0;

  const std::size_t n_poles = fit.aux->poles.size();
  const std::size_t rank_used = fit.aux->weights.size();
  const std::size_t aux_per_port = n_poles * rank_used;
  Mpi::Print(" Wave port {:d}: augmented synthesis residual {:.3e} → {:.3e} "
             "(tol {:.3e}, {:d} pole{} × rank-{:d} mass = +{:d} aux state{}, "
             "α₀={:.3e}{:+.3e}i, α₁={:.3e}{:+.3e}i, α₂={:.3e}{:+.3e}i, "
             "q₀={:.3e}{:+.3e}i)\n",
             port_idx, fit.rel_err_polynomial, fit.rel_err_augmented,
             waveport_synthesis_tol, n_poles, n_poles == 1 ? "" : "s", rank_used,
             aux_per_port, aux_per_port == 1 ? "" : "s", fit.alpha0c.real(),
             fit.alpha0c.imag(), fit.alpha1c.real(), fit.alpha1c.imag(), fit.alpha2c.real(),
             fit.alpha2c.imag(), aaa_q0.real(), aaa_q0.imag());
  if (fit.rel_err_augmented > waveport_synthesis_tol)
  {
    Mpi::Warning("Wave port {:d}: augmented synthesis residual {:.3e} exceeds "
                 "AdaptiveTol={:.3e}; synthesized L/R/C matrices may be less accurate "
                 "for this port.\n",
                 port_idx, fit.rel_err_augmented, waveport_synthesis_tol);
  }
  return fit;
}

std::complex<double> RomOperator::EvaluateWavePortKnFit(const WavePortDispersionFit &fit,
                                                        std::complex<double> omega)
{
  // Wave-port dispersion model: kₙ(ω) ≈ α₀ + α₁ω + α₂ω² + Σₖ rₖ/(ω−pₖ). The pole sum is
  // present only in the Augmented regime (fit.aux holds the AAA poles/residues); in the
  // Polynomial regime fit.aux is empty and this reduces to the quadratic. This is the same
  // analytic expression the synthesis pencil realizes via Kr/Cr/Mr (α-part) plus aux states
  // (pole part).
  std::complex<double> kn = fit.alpha0c + fit.alpha1c * omega + fit.alpha2c * omega * omega;
  if (fit.aux)
  {
    for (std::size_t k = 0; k < fit.aux->poles.size(); k++)
    {
      kn += fit.aux->residues[k] / (omega - fit.aux->poles[k]);
    }
  }
  return kn;
}

void RomOperator::ApplyComplexPolynomialFitCorrections(
    std::complex<double> alpha0, std::complex<double> alpha1, std::complex<double> alpha2,
    const Eigen::MatrixXcd &Mp_r, Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr,
    Eigen::MatrixXcd &Mr_corr)
{
  // Mp_r = i·M_proj. The target contribution to Aᵣ(ω) is i·(α₀+α₁ω+α₂ω²)·M_proj·v =
  // (α₀+α₁ω+α₂ω²)·Mp_r·v, matched into K + iωC − ω²M by: α₀ → Kr (constant), α₁ → Cr via
  // iω·(α₁/i)·Mp_r so Cr_corr gets -i·α₁·Mp_r, and α₂ → Mr via −ω²·(−α₂)·Mp_r so Mr_corr
  // gets −α₂·Mp_r. For real α (a lossless wave port), α₀·M_proj lands in the imaginary part
  // of Kr (which becomes Im(L⁻¹)), α₁·M_proj in the real part of Cr (Re(R⁻¹)), and
  // −α₂·M_proj in the imaginary part of Mr (Im(C)).
  Kr_corr += alpha0 * Mp_r;
  Cr_corr += std::complex<double>(0.0, -1.0) * alpha1 * Mp_r;
  Mr_corr += (-alpha2) * Mp_r;
}

Eigen::MatrixXcd RomOperator::KeptDirectionsMass(const WavePortAuxBlock &blk, long n)
{
  // i Σⱼ λⱼ uⱼuⱼᵀ: the part of the imaginary-slot mass on which the poles are realized.
  Eigen::MatrixXcd M = Eigen::MatrixXcd::Zero(n, n);
  for (std::size_t j = 0; j < blk.weights.size(); j++)
  {
    M += (std::complex<double>(0.0, 1.0) * blk.weights[j]) *
         (blk.u_dirs[j] * blk.u_dirs[j].transpose()).cast<std::complex<double>>();
  }
  return M;
}

bool RomOperator::AddAuxBlockDirections(WavePortAuxBlock &blk, const Eigen::MatrixXcd &Mp_r,
                                        double rank_tol)
{
  // Mp_r = i M_proj by convention. M_proj is real symmetric, but modal-correction
  // matrices are generally indefinite (for example q_p q_qᵀ + q_q q_pᵀ). An SVD with
  // unsigned singular values would realize |M_proj| rather than M_proj in the auxiliary
  // Schur complement. Use a signed self-adjoint eigendecomposition instead:
  //                         M_proj = Σ_j λ_j u_j u_jᵀ.
  const double matrix_scale = std::max(Mp_r.cwiseAbs().maxCoeff(), 1.0e-300);
  const double real_rel = Mp_r.real().cwiseAbs().maxCoeff() / matrix_scale;
  MFEM_VERIFY(real_rel <= 1.0e-10,
              "Synthesis residue direction matrix must use the purely imaginary slot "
                  << "(relative real part " << real_rel << ")!");
  Eigen::MatrixXd M_proj = Mp_r.imag().eval();
  const double sym_scale = std::max(M_proj.cwiseAbs().maxCoeff(), 1.0e-300);
  const double skew_rel = (M_proj - M_proj.transpose()).cwiseAbs().maxCoeff() / sym_scale;
  // Fit noise leaves ~1e-10 relative skew (backend/int-width dependent); symmetrized next,
  // so tolerate it while still catching an O(1) sign/index bug.
  MFEM_VERIFY(skew_rel <= 1.0e-8, "Synthesis residue direction matrix must be symmetric "
                                      << "(relative skew part " << skew_rel << ")!");
  M_proj = 0.5 * (M_proj + M_proj.transpose()).eval();
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(M_proj);
  MFEM_VERIFY(eig.info() == Eigen::Success,
              "Failed symmetric eigendecomposition of synthesis residue matrix!");
  if (eig.eigenvalues().size() == 0)
  {
    return false;
  }
  const double weight_max = eig.eigenvalues().cwiseAbs().maxCoeff();
  // Do not let an extremely tight fit tolerance resolve the partition-dependent numerical
  // tail, but retain physical modal-correction directions below the old 3e-3 floor.
  const double eff_tol = std::max(rank_tol, WAVEPORT_SYNTHESIS_AUX_RANK_TOL);
  // SelfAdjointEigenSolver orders eigenvalues increasingly. Iterate from largest absolute
  // weight only for deterministic labels; the factorization itself is order independent.
  std::vector<long> order(static_cast<std::size_t>(eig.eigenvalues().size()));
  std::iota(order.begin(), order.end(), 0);
  std::ranges::stable_sort(
      order, [&](long a, long b)
      { return std::abs(eig.eigenvalues()(a)) > std::abs(eig.eigenvalues()(b)); });
  for (long j : order)
  {
    const double weight = eig.eigenvalues()(j);
    if (weight_max > 0.0 && std::abs(weight) / weight_max > eff_tol)
    {
      blk.weights.push_back(weight);
      blk.u_dirs.push_back(eig.eigenvectors().col(j));
    }
  }
  return !blk.weights.empty();
}

std::optional<RomOperator::WavePortAuxBlock>
RomOperator::MakeAuxBlock(std::string label, const Eigen::MatrixXcd &Mp_r,
                          const std::vector<std::complex<double>> &poles,
                          const std::vector<std::complex<double>> &residues,
                          double rank_tol)
{
  // Build an aux block from a projected boundary mass Mp_r (purely imaginary = i·M_proj)
  // and a pole-residue list: eigendecompose the real symmetric M_proj into signed coupling
  // directions, then
  // attach the poles. The label prefixes the aux-state row names in the synthesized
  // matrices; requiring it here (rather than patching blk.label afterwards) prevents an
  // unlabeled non-wave-port block from colliding with the waveport_<idx> label space.
  MFEM_VERIFY(!label.empty(), "MakeAuxBlock requires a nonempty aux-state label!");
  if (poles.empty())
  {
    return std::nullopt;
  }
  WavePortAuxBlock blk;
  blk.port_idx = -1;
  blk.label = std::move(label);
  AddAuxBlockDirections(blk, Mp_r, rank_tol);
  if (blk.weights.empty())
  {
    return std::nullopt;
  }
  blk.poles = poles;
  blk.residues = residues;
  return blk;
}

RomOperator::WavePortDispersionFit RomOperator::FitScalarDispersion(
    const std::string &label, const Eigen::MatrixXcd &Mp_r,
    const std::function<std::complex<double>(std::complex<double>)> &f,
    bool allow_augment) const
{
  // Generalized scalar-dispersion fit for a non-wave-port frequency-dependent BC. Mirrors
  // FitWavePortDispersion but samples an arbitrary (generally complex) scalar f(ω) instead
  // of the wave-port kₙ(ω). The aux block (when augmenting) is built from Mp_r via
  // MakeAuxBlock. NOTE: this routine only sets the fit metadata (regime + residuals), the
  // complex coefficients alpha0c/alpha1c/alpha2c, and the aux block; the polynomial part is
  // applied by the caller via ApplyComplexPolynomialFitCorrections.
  WavePortDispersionFit fit;
  fit.port_idx = -1;  // not a wave port

  constexpr int n_fit = 30;
  constexpr int n_dense = 200;
  // Chebyshev nodes match FitWavePortDispersion: better-conditioned LSQ than uniform
  // sampling, and validation nodes interlace the fit nodes.
  auto fit_omegas = SampleChebyshevLobatto(sweep_omega_min, sweep_omega_max, n_fit);
  auto dense_omegas = SampleChebyshevGauss(sweep_omega_min, sweep_omega_max, n_dense);

  // The residuals are pointwise relative, |fit(ω) − f(ω)| / |f(ω)|, with the scale floored
  // at SCALAR_FIT_SCALE_FLOOR max |f| (PointwiseScale). Over a wide band f varies by
  // orders of magnitude (as ω² for a volume term, ω and 1/ω for an absorbing boundary), and
  // a residual relative to max |f| would not bound the error where f is small.
  Eigen::VectorXcd y(n_fit);
  for (int i = 0; i < n_fit; i++)
  {
    y(i) = f(std::complex<double>(fit_omegas[i], 0.0));
  }
  std::vector<std::complex<double>> truth(n_dense);
  double f_max = y.cwiseAbs().maxCoeff();
  for (int i = 0; i < n_dense; i++)
  {
    truth[i] = f(std::complex<double>(dense_omegas[i], 0.0));
    f_max = std::max(f_max, std::abs(truth[i]));
  }
  std::vector<double> fit_scale(n_fit);
  double min_scale = f_max;
  for (int i = 0; i < n_fit; i++)
  {
    fit_scale[i] = PointwiseScale(y(i), f_max);
    min_scale = std::min(min_scale, fit_scale[i]);
  }

  // Weighted complex LSQ polynomial fit of f(ω) ≈ c0 + c1 ω + c2 ω² at order 2.
  Eigen::Vector3cd c = FitQuadratic(fit_omegas, y, fit_scale);
  fit.alpha0c = c(0);
  fit.alpha1c = c(1);
  fit.alpha2c = c(2);
  auto PointwiseResidual = [&](auto &&model)
  {
    double max_rel = 0.0;
    for (int i = 0; i < n_dense; i++)
    {
      max_rel = std::max(max_rel, std::abs(model(dense_omegas[i]) - truth[i]) /
                                      PointwiseScale(truth[i], f_max));
    }
    return max_rel;
  };
  fit.rel_err_polynomial =
      (f_max > 0.0)
          ? PointwiseResidual([&](double w) { return c(0) + c(1) * w + c(2) * w * w; })
          : 0.0;
  fit.rel_err_augmented = fit.rel_err_polynomial;
  const bool meets_tol = (fit.rel_err_polynomial <= waveport_synthesis_tol);

  if (!allow_augment || meets_tol)
  {
    fit.regime = WavePortRegime::Polynomial;
    Mpi::Print(" {}: polynomial synthesis residual {:.3e} (tol {:.3e})\n", label,
               fit.rel_err_polynomial, waveport_synthesis_tol);
    if (!meets_tol)
    {
      Mpi::Warning("{}: polynomial synthesis residual {:.3e} exceeds tolerance {:.3e}!\n",
                   label, fit.rel_err_polynomial, waveport_synthesis_tol);
    }
    return fit;
  }

  // Augmented regime: AAA on the complex polynomial residual, to the tolerance at the
  // smallest pointwise scale of f.
  Eigen::VectorXcd F_aaa(n_fit);
  for (int i = 0; i < n_fit; i++)
  {
    const double w = fit_omegas[i];
    F_aaa(i) = y(i) - (c(0) + c(1) * w + c(2) * w * w);
  }
  auto pr = FitResidualPoles(fit_omegas, F_aaa, waveport_synthesis_tol, min_scale,
                             waveport_synthesis_order_max);
  FoldAAAPolynomialIntoQuadratic(pr, fit.alpha0c, fit.alpha1c, fit.alpha2c);
  fit.rel_err_augmented = PointwiseResidual(
      [&](double w)
      { return EvaluatePolyPlusPoles(fit.alpha0c, fit.alpha1c, fit.alpha2c, pr, w); });

  auto [poles, residues] = ToPoleResidueVectors(pr);
  fit.aux = MakeAuxBlock(label, Mp_r, poles, residues, waveport_synthesis_rank_tol);
  fit.regime = WavePortRegime::Augmented;
  Mpi::Print(
      " {}: augmented synthesis residual {:.3e} → {:.3e} (tol {:.3e}, {:d} pole{})\n",
      label, fit.rel_err_polynomial, fit.rel_err_augmented, waveport_synthesis_tol,
      pr.poles.size(), pr.poles.size() == 1 ? "" : "s");
  if (fit.rel_err_augmented > waveport_synthesis_tol)
  {
    Mpi::Warning("{}: augmented synthesis residual {:.3e} exceeds tolerance {:.3e}!\n",
                 label, fit.rel_err_augmented, waveport_synthesis_tol);
  }
  return fit;
}

RomOperator::WavePortDispersionFit
RomOperator::FitExactSplitDispersion(const std::string &label, const Eigen::MatrixXcd &Mp_r,
                                     const SurfaceTerms::ExactSplit &split) const
{
  // Exact split of the scale of a frequency-dependent boundary mass term, c(s) = P(s) +
  // R(s) with s = iω, for example the long division of the Robin coefficient g(s) =
  // s·D(s)/N(s) = P(s) + R(s)/N(s) of a rational impedance boundary. The full term is
  // c(iω)·M = i·f(ω)·M with f(ω) = c(iω)/i, so the polynomial part contributes f_P(ω) =
  // P(iω)/i = P₀/i + P₁ω + i·P₂ω² + ... — exactly representable in the pencil for
  // deg(P) <= 2 (guaranteed for any passive N/D), which the caller checks. The strictly
  // proper remainder f_R(ω) = R(iω)/i is itself rational in ω with the poles of c (for a
  // rational impedance, the zeros of Zs mapped to the ω plane), so AAA on f_R directly
  // reproduces it to rounding.
  MFEM_ASSERT(split.degree <= 2,
              "The exact split of a synthesized term needs a polynomial part of degree at "
              "most 2!");
  WavePortDispersionFit fit;
  fit.port_idx = -1;

  // Polynomial part, exact: with P(s) = Σ_k P_k s^k, f_P(ω) = Σ_k P_k i^{k-1} ω^k.
  const auto &P = split.polynomial;
  const auto n_P = static_cast<int>(P.size());
  auto P_coeff = [&](int k) -> double  // P_k, coefficient of s^k (stored high-first)
  { return (k < n_P) ? P[n_P - 1 - k] : 0.0; };
  fit.alpha0c = P_coeff(0) / std::complex<double>(0.0, 1.0);
  fit.alpha1c = P_coeff(1);
  fit.alpha2c = P_coeff(2) * std::complex<double>(0.0, 1.0);

  constexpr int n_fit = 30;
  constexpr int n_dense = 200;
  auto fit_omegas = SampleChebyshevLobatto(sweep_omega_min, sweep_omega_max, n_fit);
  auto dense_omegas = SampleChebyshevGauss(sweep_omega_min, sweep_omega_max, n_dense);
  auto f_rem = [&split](double w) -> std::complex<double>
  {
    return split.remainder(std::complex<double>(0.0, w)) / std::complex<double>(0.0, 1.0);
  };
  auto f_full = [&split](double w) -> std::complex<double>
  {
    return split.coefficient(std::complex<double>(0.0, w)) / std::complex<double>(0.0, 1.0);
  };

  // AAA directly on the strictly proper remainder (no LSQ residual step — the
  // polynomial part is already exact from the long division).
  Eigen::VectorXcd F_aaa(n_fit);
  double max_abs_truth = 0.0;
  for (int i = 0; i < n_fit; i++)
  {
    F_aaa(i) = f_rem(fit_omegas[i]);
    max_abs_truth = std::max(max_abs_truth, std::abs(f_full(fit_omegas[i])));
  }
  auto pr = FitResidualPoles(fit_omegas, F_aaa, waveport_synthesis_tol, max_abs_truth,
                             waveport_synthesis_order_max);
  // The exact remainder is strictly proper, but preserve any small polynomial quotient
  // introduced by the numerical AAA conversion instead of silently dropping it.
  FoldAAAPolynomialIntoQuadratic(pr, fit.alpha0c, fit.alpha1c, fit.alpha2c);

  // Dense-grid residual of the full reconstruction (polynomial part + pole-residue).
  double max_rel = 0.0;
  for (int i = 0; i < n_dense; i++)
  {
    const double w = dense_omegas[i];
    max_rel = std::max(max_rel, std::abs(EvaluatePolyPlusPoles(fit.alpha0c, fit.alpha1c,
                                                               fit.alpha2c, pr, w) -
                                         f_full(w)));
  }
  fit.rel_err_polynomial = fit.rel_err_augmented =
      (max_abs_truth > 0.0) ? max_rel / max_abs_truth : 0.0;

  auto [poles, residues] = ToPoleResidueVectors(pr);
  fit.aux = MakeAuxBlock(label, Mp_r, poles, residues, waveport_synthesis_rank_tol);
  fit.regime = fit.aux ? WavePortRegime::Augmented : WavePortRegime::Polynomial;
  Mpi::Print(" {}: exact-split synthesis residual {:.3e} (tol {:.3e}, {:d} pole{})\n",
             label, fit.rel_err_augmented, waveport_synthesis_tol, pr.poles.size(),
             pr.poles.size() == 1 ? "" : "s");
  if (fit.rel_err_augmented > waveport_synthesis_tol)
  {
    Mpi::Warning("{}: exact-split synthesis residual {:.3e} exceeds tolerance {:.3e}!\n",
                 label, fit.rel_err_augmented, waveport_synthesis_tol);
  }
  return fit;
}

void RomOperator::AddScalarDispersionSynthesis(
    const std::string &label, const Eigen::MatrixXcd &Mp_r,
    const std::function<std::complex<double>(std::complex<double>)> &f,
    Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr, Eigen::MatrixXcd &Mr_corr,
    std::vector<WavePortAuxBlock> &aux) const
{
  // The full term is i·f(ω)·M, with the i on the imaginary slot of Mp_r.
  auto fit = FitScalarDispersion(label, Mp_r, f, /*allow_augment=*/true);
  // The polynomial part is realized on the directions of the poles, as for a
  // Djordjevic-Sarkar material: on the full mass, the directions below the rank cutoff
  // carry the complement of the pole part, which can exceed f by orders of magnitude where
  // the two parts cancel (near a resonance of the material).
  const Eigen::MatrixXcd Mp_fit =
      fit.aux ? KeptDirectionsMass(*fit.aux, Mp_r.rows()) : Mp_r;
  ApplyComplexPolynomialFitCorrections(fit.alpha0c, fit.alpha1c, fit.alpha2c, Mp_fit,
                                       Kr_corr, Cr_corr, Mr_corr);
  if (fit.aux)
  {
    aux.push_back(*fit.aux);
  }
}

void RomOperator::AddFrequencyDependentPermittivitySynthesis(
    const std::string &label, const Eigen::MatrixXcd &Mp_r, std::size_t material_idx,
    Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr, Eigen::MatrixXcd &Mr_corr,
    std::vector<WavePortAuxBlock> &aux) const
{
  // The full term is g(iω)·B with g(s) = s²χ(s) and Mp_r = i·VᵀBV = i·Σ_j λ_j u_j u_jᵀ.
  // Each pole term r·s²/(s - p) is realized exactly by one aux state per direction j, with
  // s - p on its diagonal and couplings s·q_j·u_j, q_j² = -r·λ_j (BuildAugmentedPencil).
  // Splitting it instead into r·(s + p) + r·p²/(s - p) cancels catastrophically for a pole
  // far from the band, and the truncation of weak directions would then remove only the
  // proper part. The non-rational terms (Djordjevic-Sarkar and conductor terms) are fit,
  // with their polynomial part restricted to the directions of their aux block for the same
  // reason.
  const auto &mat_op = space_op.GetMaterialOp();
  constexpr std::complex<double> i(0.0, 1.0);
  WavePortAuxBlock exact;
  exact.port_idx = -1;
  exact.label = label;
  exact.frequency_coupled = true;
  for (const auto &term : mat_op.GetPermittivityPoleTerms(material_idx))
  {
    exact.poles.push_back(term.pole);
    exact.residues.push_back(term.residue);
  }
  if (mat_op.HasNonRationalPermittivity(material_idx))
  {
    MFEM_VERIFY(sweep_omega_max > sweep_omega_min,
                "Circuit synthesis of a non-rational permittivity (DjordjevicSarkar, "
                "MattisBardeen, TabulatedConductivity) requires a nonzero frequency band!");
    auto f = [&mat_op, material_idx, i](std::complex<double> omega)
    { return mat_op.EvaluateNonRationalPermittivityA2(material_idx, i * omega) / i; };
    const auto ds = FitScalarDispersion(label + "_nonrational", Mp_r, f,
                                        /*allow_augment=*/true);
    Eigen::MatrixXcd Mp_kept = Mp_r;
    if (ds.aux)
    {
      Mp_kept = KeptDirectionsMass(*ds.aux, Mp_r.rows());
      exact.weights = ds.aux->weights;
      exact.u_dirs = ds.aux->u_dirs;
      aux.push_back(*ds.aux);
    }
    ApplyComplexPolynomialFitCorrections(ds.alpha0c, ds.alpha1c, ds.alpha2c, Mp_kept,
                                         Kr_corr, Cr_corr, Mr_corr);
  }
  if (!exact.poles.empty() &&
      (!exact.weights.empty() ||
       AddAuxBlockDirections(exact, Mp_r, waveport_synthesis_rank_tol)))
  {
    Mpi::Print(" {}: {:d} pole{} realized exactly in {:d} direction{}\n", label,
               exact.poles.size(), exact.poles.size() == 1 ? "" : "s", exact.weights.size(),
               exact.weights.size() == 1 ? "" : "s");
    aux.push_back(std::move(exact));
  }
}

RomOperator::AugmentedPencil RomOperator::BuildAugmentedPencil(
    const Eigen::MatrixXcd &Kr_total, const Eigen::MatrixXcd &Cr_total,
    const Eigen::MatrixXcd &Mr_total, const std::vector<WavePortAuxBlock> &aux_blocks,
    std::vector<std::string> &aux_labels)
{
  // Per pole–residue (pₖ, rₖ) at port p, with the signed symmetric factorization
  // M_proj = Σⱼ λⱼ uⱼuⱼᵀ:
  // for each kept singular vector j, allocate one aux state sₖⱼ. On the state [v; sₖⱼ],
  // the augmented pencil is
  //
  //   A(ω) = [ K      a·uⱼ ] + iω · [ C   0  ] − ω² · [ M   0 ]
  //          [ a·uⱼᵀ  -pₖ  ]        [ 0   -i ]        [ 0   0 ]
  //
  // (K/C/M are the n×n base blocks; the aux row/column carries K_va = K_avᵀ = a·uⱼ,
  // K_aa = -pₖ, C_aa = -i, M_aa = 0). Eliminating sₖⱼ gives the Schur contribution
  // -a²·uⱼuⱼᵀ·v/(ω - pₖ). Choosing a² = -i·rₖ·λⱼ makes the sum over j equal
  // +i·rₖ·M_proj·v/(ω - pₖ), the desired rₖ-residue contribution to the unaugmented
  // wave-port pencil i·kₙ(ω)·Mp_r·v. Both couplings are the same a·uⱼ (no conjugation),
  // so the augmented pencil stays complex-symmetric (not Hermitian — downstream
  // eigensolvers handle this fine).
  std::size_t n_aux_total = 0;
  for (const auto &blk : aux_blocks)
  {
    n_aux_total += blk.poles.size() * blk.weights.size();
  }
  const long n_v = Kr_total.rows();
  const long n_aug = n_v + static_cast<long>(n_aux_total);
  AugmentedPencil aug;
  aug.Kr = Eigen::MatrixXcd::Zero(n_aug, n_aug);
  aug.Cr = Eigen::MatrixXcd::Zero(n_aug, n_aug);
  aug.Mr = Eigen::MatrixXcd::Zero(n_aug, n_aug);
  aug.Kr.topLeftCorner(n_v, n_v) = Kr_total;
  aug.Cr.topLeftCorner(n_v, n_v) = Cr_total;
  aug.Mr.topLeftCorner(n_v, n_v) = Mr_total;
  long aux_row = n_v;
  for (const auto &blk : aux_blocks)
  {
    for (std::size_t k = 0; k < blk.poles.size(); k++)
    {
      auto pk = blk.poles[k];
      auto rk = blk.residues[k];
      for (std::size_t j = 0; j < blk.weights.size(); j++)
      {
        auto u = [&blk, j](long i)
        {
          return blk.u_dirs_c.empty() ? std::complex<double>(blk.u_dirs[j](i))
                                      : blk.u_dirs_c[j](i);
        };
        if (blk.frequency_coupled)
        {
          // Aux diagonal s - pₖ (K_aa = -pₖ, C_aa = 1) and couplings s·q·uⱼ (C_va = C_av =
          // q·uⱼ): eliminating the aux state gives -q²·s²/(s - pₖ)·uⱼuⱼᵀ, which is the term
          // rₖ·λⱼ·s²/(s - pₖ)·uⱼuⱼᵀ for q² = -rₖ·λⱼ.
          const std::complex<double> q = std::sqrt(-rk * blk.weights[j]);
          aug.Kr(aux_row, aux_row) = -pk;
          aug.Cr(aux_row, aux_row) = 1.0;
          for (long i = 0; i < n_v; i++)
          {
            aug.Cr(i, aux_row) = q * u(i);
            aug.Cr(aux_row, i) = q * u(i);
          }
        }
        else
        {
          std::complex<double> coupling =
              std::sqrt(std::complex<double>(0.0, -1.0) * rk * blk.weights[j]);
          aug.Kr(aux_row, aux_row) = -pk;
          aug.Cr(aux_row, aux_row) = std::complex<double>(0.0, -1.0);
          for (long i = 0; i < n_v; i++)
          {
            aug.Kr(i, aux_row) = coupling * u(i);
            aug.Kr(aux_row, i) = coupling * u(i);
          }
        }
        const std::string prefix =
            blk.label.empty() ? fmt::format("waveport_{:d}", blk.port_idx) : blk.label;
        aux_labels.push_back(fmt::format("{}_p{:d}d{:d}", prefix, k, j));
        aux_row++;
      }
    }
  }
  return aug;
}

RomOperator::NormalizedMatrices
RomOperator::CalculateNormalizedPROMMatrices(const Units &units) const
{
  using mat_t = Eigen::MatrixXcd;
  NormalizedMatrices out;

  // Port-row/column scaling (see GetSynthesisPortScaling).
  const Eigen::VectorXd v_conc = GetSynthesisPortScaling();

  // Wave-port dispersion handling. Online, SolvePROM assembles
  //   Ar(ω) = Kr + iω Cr − ω² Mr + Σₚ kₙ,ₚ(ω)·Mp_r,
  // where Mp_r is purely imaginary and kₙ,ₚ(ω) is complex for a lossy port mode. For
  // circuit synthesis we replace kₙ,ₚ(ω) with an approximation that fits inside a
  // quadratic-in-ω pencil, with complex coefficients:
  //
  //   • Polynomial regime: kₙ,ₚ(ω) ≈ α₀ + α₁ω + α₂ω², absorbed into Kr/Cr/Mr.
  //   • Augmented regime: residual δkₙ(ω) = kₙ(ω) − (α₀+α₁ω+α₂ω²) fit by an AAA
  //     rational expansion d + Σₖ rₖ/(ω − pₖ); d folds into α₀, each pole–residue pair
  //     becomes auxiliary scalar states appended as new rows/columns to L⁻¹/R⁻¹/C.
  // FitWavePortDispersion does the per-port sampling, fitting and regime selection;
  // the Apply*FitCorrections helpers accumulate the top-left contributions;
  // BuildAugmentedPencil extends the pencil with the aux states from collected fit results.
  Eigen::MatrixXcd Kr_total_corr = Eigen::MatrixXcd::Zero(Kr.rows(), Kr.cols());
  Eigen::MatrixXcd Cr_total_corr = Eigen::MatrixXcd::Zero(Kr.rows(), Kr.cols());
  Eigen::MatrixXcd Mr_total_corr = Eigen::MatrixXcd::Zero(Kr.rows(), Kr.cols());
  std::vector<WavePortAuxBlock> aux_blocks_total;
  struct PendingPortLoad
  {
    std::string label;
    Eigen::MatrixXcd Kr_corr;
    Eigen::MatrixXcd Cr_corr;
    Eigen::MatrixXcd Mr_corr;
    std::vector<WavePortAuxBlock> aux_blocks;
  };
  std::vector<PendingPortLoad> pending_port_loads;
  const bool has_wave_port_terms =
      std::ranges::any_of(bdr_terms, [](const BoundaryTerm &term)
                          { return term.kind == BoundaryTermKind::WavePort; });
  if (has_wave_port_terms && sweep_omega_max > sweep_omega_min)
  {
    // Sample kₙ(ω)/M(ω) below at a tight, EigenTol-independent EVP tolerance so the fit is
    // not resolved below the port-mode accuracy floor (see WAVEPORT_SYNTHESIS_EIG_TOL).
    space_op.GetWavePortOp().SetSynthesisEigTol(WAVEPORT_SYNTHESIS_EIG_TOL,
                                                WAVEPORT_SYNTHESIS_KSP_TOL);
    for (const auto &term : bdr_terms)
    {
      if (term.kind != BoundaryTermKind::WavePort)
      {
        continue;
      }
      const int port_idx = term.idx;
      const auto &Mp_r = term.Ar;
      auto fit = FitWavePortDispersion(port_idx, Mp_r);
      out.wave_port_fits.push_back(fit);

      // Inactive included ports are matched (unloaded) terminals: build a reference-only
      // per-port load for rom-port-reference.csv, but keep it out of the loaded total
      // pencil.
      const auto &port_data = space_op.GetWavePortOp().GetPort(port_idx);

      // The pole part of an active port is realized on the kept directions of its mass
      // (AddAuxBlockDirections). Its polynomial part is realized on the same directions, as
      // for a Djordjevic-Sarkar material, so that the port load is kₙ(ω) times one matrix,
      // the fit whose residual is reported: on the full mass, the dropped directions carry
      // the complement of the pole part, which can exceed kₙ by orders of magnitude where
      // the two parts cancel (a resonant port material).
      const Eigen::MatrixXcd Mp_fit =
          (port_data.active && fit.aux) ? KeptDirectionsMass(*fit.aux, Mp_r.rows()) : Mp_r;
      PendingPortLoad port_load;
      port_load.label = fmt::format("waveport_{:d}_re", port_idx);
      port_load.Kr_corr = Eigen::MatrixXcd::Zero(Kr.rows(), Kr.cols());
      port_load.Cr_corr = Eigen::MatrixXcd::Zero(Kr.rows(), Kr.cols());
      port_load.Mr_corr = Eigen::MatrixXcd::Zero(Kr.rows(), Kr.cols());
      ApplyComplexPolynomialFitCorrections(fit.alpha0c, fit.alpha1c, fit.alpha2c, Mp_fit,
                                           port_load.Kr_corr, port_load.Cr_corr,
                                           port_load.Mr_corr);
      if (port_data.active)
      {
        // Active ports also load the total pencil and carry their dispersion aux states.
        ApplyComplexPolynomialFitCorrections(fit.alpha0c, fit.alpha1c, fit.alpha2c, Mp_fit,
                                             Kr_total_corr, Cr_total_corr, Mr_total_corr);
        if (fit.aux)
        {
          aux_blocks_total.push_back(*fit.aux);
          port_load.aux_blocks.push_back(*fit.aux);
        }
      }
      // Inactive included ports keep only the polynomial fit: their rational aux states
      // cannot live in the unloaded total pencil, so the exported load and the reported
      // Y_ref stay consistent (both drop the rational tail).
      pending_port_loads.push_back(std::move(port_load));
    }
  }

  // Wave-port modal correction W = Σ_ports (W_full − W_scalar), folded into synthesis. Per
  // active port, sample the recomputed reduced n×H vectors ŝ_full(ω), ŝ_scalar(ω) across
  // the band, build an orthonormal modal subspace Q (truncated SVD), and write
  // Wᵣ(ω)=Q·M(ω)·Qᵀ with M(ω)=g_full·a_full a_fullᵀ + g_scalar·a_scalar a_scalarᵀ,
  // aₓ=Qᴴŝₓ(ω), an r×r complex-symmetric matrix. Since Q(Qᴴŝ)(Qᴴŝ)ᵀQᵀ=ŝŝᵀ for ŝ∈range(Q),
  // this reproduces the eigenmode-path Wᵣ(ω) as Q resolves the mode-shape rotation (a
  // center-frozen rank-2 span cannot). Each unique entry M_pq(ω) is fit with
  // FitScalarDispersion, added to the loaded pencil and the matching removable per-port
  // load.
  if (has_wave_port_terms && sweep_omega_max > sweep_omega_min)
  {
    const double omega_c = 0.5 * (sweep_omega_min + sweep_omega_max);
    const int nr = static_cast<int>(Kr.rows());
    const auto build_omegas = SampleChebyshevLobatto(sweep_omega_min, sweep_omega_max,
                                                     WAVEPORT_SYNTHESIS_SUBSPACE_SAMPLES);
    auto sample_reduced =
        [this, nr](int port_idx, std::complex<double> w, Eigen::VectorXcd &sf,
                   Eigen::VectorXcd &ss) -> WavePortOperator::ModalCorrectionSample
    {
      auto smp = space_op.SampleModalCorrectionVectors(port_idx, w);
      sf = Eigen::VectorXcd::Zero(nr);
      ss = Eigen::VectorXcd::Zero(nr);
      if (smp.active)
      {
        const auto P =
            ProjectVectors(space_op.GetComm(), V, {smp.s_full.get(), smp.s_scalar.get()});
        sf = P.col(0);
        ss = P.col(1);
      }
      return smp;
    };
    for (int port_idx : space_op.GetModalCorrectionSynthesisPorts(omega_c))
    {
      // Stack reduced, unit-normalized samples as columns; truncated-SVD left vectors span
      // Q.
      Eigen::MatrixXcd cols(nr, 2 * static_cast<int>(build_omegas.size()));
      int ncol = 0;
      for (double wr : build_omegas)
      {
        Eigen::VectorXcd sf, ss;
        auto smp = sample_reduced(port_idx, std::complex<double>(wr, 0.0), sf, ss);
        if (!smp.active)
        {
          continue;
        }
        if (double n = sf.norm(); n > 0.0)
        {
          cols.col(ncol++) = sf / n;
        }
        if (double n = ss.norm(); n > 0.0)
        {
          cols.col(ncol++) = ss / n;
        }
      }
      if (ncol == 0)
      {
        continue;
      }
      cols.conservativeResize(nr, ncol);
      Eigen::BDCSVD<Eigen::MatrixXcd, Eigen::ComputeThinU> svd;
      svd.compute(cols);
      const auto &sv = svd.singularValues();
      // Adaptive rank: grow until the discarded SVD tail energy (modal content the subspace
      // cannot represent) falls below the synthesis tolerance.
      const double sv_total = std::sqrt(sv.array().square().sum());
      int r = 0;
      while (r < sv.size() &&
             (sv_total <= 0.0 ||
              std::sqrt(sv.tail(sv.size() - r).array().square().sum()) / sv_total >
                  waveport_synthesis_tol))
      {
        r++;
      }
      if (r == 0)
      {
        continue;
      }
      if (r > WAVEPORT_SYNTHESIS_SUBSPACE_RANK_MAX)
      {
        const double tail =
            std::sqrt(sv.tail(sv.size() - WAVEPORT_SYNTHESIS_SUBSPACE_RANK_MAX)
                          .array()
                          .square()
                          .sum()) /
            sv_total;
        Mpi::Warning(" Wave port {:d} modal-correction subspace needs rank {:d} but is "
                     "capped at {:d} (discarded tail energy {:.3e} > tol {:.3e}); the "
                     "synthesized circuit may not meet AdaptiveTol for this port\n",
                     port_idx, r, WAVEPORT_SYNTHESIS_SUBSPACE_RANK_MAX, tail,
                     waveport_synthesis_tol);
        r = WAVEPORT_SYNTHESIS_SUBSPACE_RANK_MAX;
      }
      const Eigen::MatrixXcd Q = svd.matrixU().leftCols(r);
      Mpi::Print(" Wave port {:d} modal-correction synthesis subspace rank {:d}\n",
                 port_idx, r);
      // M(ω), shared by a common-pole matrix-valued rational fit. Fitting every entry
      // independently is not covariant under rotations of the SVD basis Q and creates a
      // large nonminimal realization with nearly repeated poles. Instead obtain one AAA
      // denominator from the vectorized matrix residual, then solve a linear least-squares
      // problem for all polynomial and residue matrices using those common poles.
      // Cache samples so both the projected fit target M (r×r) and the exact full-space
      // correction Wₑ(ω)=g_f ŝ_f ŝ_fᵀ+g_s ŝ_s ŝ_sᵀ (nr×nr) reuse one EVP solve per ω.
      struct ModalSample
      {
        Eigen::MatrixXcd M;           // Qᴴ correction, r×r
        Eigen::VectorXcd sf, ss;      // full reduced n×H vectors
        std::complex<double> gf, gs;  // scalar dispersion weights
        bool active = false;
      };
      std::map<std::pair<double, double>, ModalSample> M_cache;
      auto sample_at = [&](std::complex<double> w) -> const ModalSample &
      {
        const auto key = std::make_pair(w.real(), w.imag());
        auto it = M_cache.find(key);
        if (it == M_cache.end())
        {
          ModalSample e;
          e.M = Eigen::MatrixXcd::Zero(r, r);
          auto smp = sample_reduced(port_idx, w, e.sf, e.ss);
          e.active = smp.active;
          e.gf = smp.g_full;
          e.gs = smp.g_scalar;
          if (smp.active)
          {
            const Eigen::VectorXcd af = Q.adjoint() * e.sf, as = Q.adjoint() * e.ss;
            e.M = smp.g_full * (af * af.transpose()) + smp.g_scalar * (as * as.transpose());
            e.M = 0.5 * (e.M + e.M.transpose()).eval();
          }
          it = M_cache.emplace(key, std::move(e)).first;
        }
        return it->second;
      };
      auto eval_M = [&](std::complex<double> w) -> const Eigen::MatrixXcd &
      { return sample_at(w).M; };
      // Exact full-space correction Wₑ(ω) in nr coordinates (no subspace projection).
      auto exact_W = [&](std::complex<double> w) -> Eigen::MatrixXcd
      {
        const auto &e = sample_at(w);
        if (!e.active)
        {
          return Eigen::MatrixXcd::Zero(nr, nr);
        }
        return e.gf * (e.sf * e.sf.transpose()) + e.gs * (e.ss * e.ss.transpose());
      };
      auto pack_matrix = [r](const Eigen::MatrixXcd &M)
      {
        Eigen::RowVectorXcd v(r * r);
        for (int i = 0; i < r; i++)
        {
          for (int j = 0; j < r; j++)
          {
            v(i * r + j) = M(i, j);
          }
        }
        return v;
      };
      auto unpack_matrix = [r](const Eigen::RowVectorXcd &v)
      {
        Eigen::MatrixXcd M(r, r);
        for (int i = 0; i < r; i++)
        {
          for (int j = 0; j < r; j++)
          {
            M(i, j) = v(i * r + j);
          }
        }
        return (0.5 * (M + M.transpose())).eval();
      };

      constexpr int n_fit = 30;
      constexpr int n_dense = 60;
      const auto fit_real = SampleChebyshevLobatto(sweep_omega_min, sweep_omega_max, n_fit);
      const auto dense_real =
          SampleChebyshevGauss(sweep_omega_min, sweep_omega_max, n_dense);
      Eigen::VectorXcd z(n_fit);
      Eigen::MatrixXcd Y(n_fit, r * r), poly_design(n_fit, 3);
      for (int i = 0; i < n_fit; i++)
      {
        const std::complex<double> w(fit_real[static_cast<std::size_t>(i)], 0.0);
        z(i) = w;
        Y.row(i) = pack_matrix(eval_M(w));
        poly_design(i, 0) = 1.0;
        poly_design(i, 1) = w;
        poly_design(i, 2) = w * w;
      }
      const Eigen::MatrixXcd poly_coeff = poly_design.colPivHouseholderQr().solve(Y);
      const Eigen::MatrixXcd residual = Y - poly_design * poly_coeff;
      auto aaa = utils::RunAAA(z, residual, waveport_synthesis_tol,
                               std::max<std::size_t>(waveport_synthesis_order_max, 1));
      auto denominator = utils::AAAToPoleResidue(aaa);
      const int n_poles = static_cast<int>(denominator.poles.size());

      Eigen::MatrixXcd design(n_fit, 3 + n_poles);
      design.leftCols(3) = poly_design;
      for (int i = 0; i < n_fit; i++)
      {
        for (int k = 0; k < n_poles; k++)
        {
          design(i, 3 + k) = 1.0 / (z(i) - denominator.poles(k));
        }
      }
      const Eigen::MatrixXcd coeff = design.colPivHouseholderQr().solve(Y);
      const Eigen::MatrixXcd P0 = unpack_matrix(coeff.row(0));
      const Eigen::MatrixXcd P1 = unpack_matrix(coeff.row(1));
      const Eigen::MatrixXcd P2 = unpack_matrix(coeff.row(2));

      // Q·X·Qᵀ is complex symmetric for symmetric X, but the residue of a far pole can be
      // O(10-100)× the correction (near-cancellation with the polynomial part), so the
      // product carries roundoff skew well above machine precision relative to the small
      // in-band result. Symmetrize explicitly so the downstream residue factorization sees
      // the analytic symmetric matrix rather than that noise.
      auto lift_symmetric = [&Q](const Eigen::MatrixXcd &X)
      {
        const Eigen::MatrixXcd X_full = Q * X * Q.transpose();
        return (0.5 * (X_full + X_full.transpose())).eval();
      };
      const Eigen::MatrixXcd P0_full = lift_symmetric(P0);
      const Eigen::MatrixXcd P1_full = lift_symmetric(P1);
      const Eigen::MatrixXcd P2_full = lift_symmetric(P2);
      Kr_total_corr += P0_full;
      Cr_total_corr += std::complex<double>(0.0, -1.0) * P1_full;
      Mr_total_corr -= P2_full;

      const auto load_label = fmt::format("waveport_{:d}_re", port_idx);
      auto pl = std::ranges::find_if(pending_port_loads,
                                     [&](const auto &p) { return p.label == load_label; });
      if (pl != pending_port_loads.end())
      {
        pl->Kr_corr += P0_full;
        pl->Cr_corr += std::complex<double>(0.0, -1.0) * P1_full;
        pl->Mr_corr -= P2_full;
      }

      const std::complex<double> imag_unit(0.0, 1.0);
      // In-band correction scale: ‖M‖_F is invariant under the orthonormal Q, so this
      // equals max ‖W_e(ω)‖_F over the fit grid.
      const double M_scale = Y.rowwise().norm().maxCoeff();
      auto band_distance = [&](std::complex<double> p)
      {
        // Distance from the pole to the real sweep interval, floored so a pole on the band
        // is never treated as insignificant.
        const double dre =
            std::max({sweep_omega_min - p.real(), p.real() - sweep_omega_max, 0.0});
        return std::max(std::hypot(dre, p.imag()),
                        1.0e-3 * (sweep_omega_max - sweep_omega_min));
      };
      // Part significance: max in-band contribution relative to the correction scale, at
      // the requested tolerance (bounded below by the phase-noise floor).
      const double part_tol =
          std::max(0.1 * waveport_synthesis_tol, WAVEPORT_SYNTHESIS_MODAL_PART_FLOOR);
      // Track the actually-realized residues (kept parts only) so the residual below
      // reflects the significance truncation, not the untruncated fit.
      std::vector<std::pair<std::complex<double>, Eigen::MatrixXcd>> realized_poles;
      for (int k = 0; k < n_poles; k++)
      {
        const Eigen::MatrixXcd R = unpack_matrix(coeff.row(3 + k));
        const Eigen::MatrixXcd R_full = lift_symmetric(R);
        const double residue_norm = R_full.norm();
        const std::array<std::pair<Eigen::MatrixXd, std::complex<double>>, 2> parts = {
            std::make_pair(R_full.real(), std::complex<double>(0.0, -1.0)),
            std::make_pair(R_full.imag(), std::complex<double>(1.0, 0.0))};
        const char *suffix[2] = {"re", "im"};
        Eigen::MatrixXcd R_kept = Eigen::MatrixXcd::Zero(nr, nr);
        for (int part = 0; part < 2; part++)
        {
          if (residue_norm == 0.0 || M_scale <= 0.0 ||
              parts[part].first.norm() / band_distance(denominator.poles(k)) <=
                  part_tol * M_scale)
          {
            continue;
          }
          const Eigen::MatrixXcd Mp =
              imag_unit * parts[part].first.cast<std::complex<double>>();
          auto blk = MakeAuxBlock(
              fmt::format("waveport_{:d}_modal_p{:d}_{}", port_idx, k, suffix[part]), Mp,
              {denominator.poles(k)}, {parts[part].second}, waveport_synthesis_rank_tol);
          if (blk)
          {
            // Accumulate the residue from the directions the aux block actually retained
            // (AUX_RANK_TOL applied), not the untruncated part, so the residual below sees
            // the exported pencil rather than a hidden rank floor.
            Eigen::MatrixXd M_kept = Eigen::MatrixXd::Zero(nr, nr);
            for (std::size_t j = 0; j < blk->weights.size(); ++j)
            {
              M_kept.noalias() +=
                  blk->weights[j] * blk->u_dirs[j] * blk->u_dirs[j].transpose();
            }
            R_kept += imag_unit * parts[part].second * M_kept.cast<std::complex<double>>();
            aux_blocks_total.push_back(*blk);
            if (pl != pending_port_loads.end())
            {
              pl->aux_blocks.push_back(*blk);
            }
          }
        }
        if (R_kept.norm() > 0.0)
        {
          realized_poles.emplace_back(denominator.poles(k), std::move(R_kept));
        }
      }

      // Residual of the realized correction (subspace + fit + kept residues) against the
      // exact full W(ω) on an independent grid: the error the eigenmode/S paths actually
      // see.
      double max_err = 0.0, max_ref = 0.0;
      for (const double wr : dense_real)
      {
        const std::complex<double> w(wr, 0.0);
        Eigen::MatrixXcd W_realized = P0_full + w * P1_full + w * w * P2_full;
        for (const auto &[pole, R_kept] : realized_poles)
        {
          W_realized += R_kept / (w - pole);
        }
        const Eigen::MatrixXcd W_ex = exact_W(w);
        max_err = std::max(max_err, (W_realized - W_ex).norm());
        max_ref = std::max(max_ref, W_ex.norm());
      }
      const double rel_err = (max_ref > 0.0) ? max_err / max_ref : 0.0;
      Mpi::Print(" Wave port {:d} common-pole modal synthesis: rank {:d}, {:d} pole{}, "
                 "realized residual {:.3e} (tol {:.3e})\n",
                 port_idx, r, n_poles, n_poles == 1 ? "" : "s", rel_err,
                 waveport_synthesis_tol);
      // The realized metric combines the subspace, the AAA fit (targeted at AdaptiveTol)
      // and the spectral weighting, so it lands a small factor above the fit tolerance even
      // when well-resolved; warn only on a genuine miss (rank cap binding pushes it orders
      // higher).
      if (rel_err > 4.0 * waveport_synthesis_tol)
      {
        Mpi::Warning("Wave port {:d} realized modal synthesis residual {:.3e} far exceeds "
                     "AdaptiveTol={:.3e}; the synthesized circuit for this port is not "
                     "converged to tolerance\n",
                     port_idx, rel_err, waveport_synthesis_tol);
      }
    }
  }

  // Other frequency-dependent BCs, folded into the same aug-pencil form (each contributes
  // i·f(ω)·M_proj·v with M_proj projected onto the basis and the imaginary slot carrying
  // the i). Only meaningful with a nonzero sweep band.
  if (sweep_omega_max > sweep_omega_min)
  {
    for (const auto &term : bdr_terms)
    {
      std::optional<WavePortDispersionFit> fit;
      switch (term.kind)
      {
        case BoundaryTermKind::Farfield:
          {
            // 2nd-order farfield ABC: f(ω) = 0.5/ω is EXACTLY a single pole at ω=0 with
            // residue 0.5 — inject it analytically (no polynomial part, no fit), as a
            // frozen aux block. This is the synthesis analogue of the NLEPS frozen-ABC
            // seed.
            auto blk =
                MakeAuxBlock("farfield", term.Ar, {std::complex<double>(0.0, 0.0)},
                             {std::complex<double>(0.5, 0.0)}, waveport_synthesis_rank_tol);
            if (blk)
            {
              aux_blocks_total.push_back(*blk);
              Mpi::Print(" Second-order farfield ABC: folded into synthesis as 1 pole at "
                         "ω=0 (residue 0.5)\n");
            }
          }
          break;
        case BoundaryTermKind::SurfaceTerm:
          {
            // The frequency-dependent boundary mass terms of SurfaceTerms, one at a time:
            // f_i(ω) = scale_i(ω)/i. A term with an exact split of its scale c(s) = P(s) +
            // R(s) (s = iω) of deg(P) <= 2 (a rational impedance boundary) has its
            // polynomial part put into the pencil and AAA run directly on the strictly
            // proper remainder, which reproduces the coefficient to rounding. The others (a
            // split of deg(P) > 2, from a non-passive impedance, and the terms without a
            // split: a finite conductivity group, or the absorbing boundaries next to a
            // frequency-dependent material, AddScalarDispersionSynthesis) are fit by
            // complex poly + AAA. As for the terms of frequency-dependent materials, the
            // polynomial part of a fit with poles is realized on the directions of its
            // poles: on the full mass, the directions below the rank cutoff carry the
            // polynomial part alone, which can exceed f_i by orders of magnitude where it
            // cancels the pole part (a series RLC sheet below its resonance).
            const auto &surface_terms = space_op.GetSurfaceTerms();
            const auto label = surface_terms.GetExtraSystemBdrMassTermLabel(term.idx);
            const auto split = surface_terms.GetExtraSystemBdrMassTermSplit(term.idx);
            auto f = [&surface_terms, &term](std::complex<double> omega)
            { return surface_terms.GetExtraSystemBdrMassTermScale(term.idx, omega) / 1i; };
            if (!split)
            {
              AddScalarDispersionSynthesis(label, term.Ar, f, Kr_total_corr, Cr_total_corr,
                                           Mr_total_corr, aux_blocks_total);
            }
            else
            {
              fit = (split->degree <= 2)
                        ? FitExactSplitDispersion(label, term.Ar, *split)
                        : FitScalarDispersion(label, term.Ar, f, /*allow_augment=*/true);
            }
          }
          break;
        case BoundaryTermKind::FarfieldPermittivityCurlCurl:
          {
            // The curl-curl term of the absorbing boundary next to frequency-dependent
            // material k, one material at a time.
            const auto &farfield_op = space_op.GetSurfaceTerms().GetFarfieldOp();
            const auto k = static_cast<std::size_t>(term.idx);
            AddScalarDispersionSynthesis(
                fmt::format("farfield_permittivity_curlcurl_{:d}", term.idx), term.Ar,
                [&farfield_op, k](std::complex<double> omega)
                { return 0.5 / (omega * farfield_op.GetDispersiveScale(k, omega)); },
                Kr_total_corr, Cr_total_corr, Mr_total_corr, aux_blocks_total);
          }
          break;
        case BoundaryTermKind::WavePort:
        case BoundaryTermKind::FloquetPort:
        case BoundaryTermKind::FarfieldPermittivityRotatedTrace:
        case BoundaryTermKind::FarfieldPermittivityMixedCurl:
        case BoundaryTermKind::Permittivity:
          // Wave ports are synthesized above and frequency-dependent permittivity below.
          // Floquet ports and a Floquet wave vector, which the rotated trace and mixed curl
          // terms require, are rejected with circuit synthesis.
          break;
      }
      if (fit)
      {
        // The polynomial part on the directions of the poles, as for the terms without a
        // split.
        const Eigen::MatrixXcd Mp_fit =
            fit->aux ? KeptDirectionsMass(*fit->aux, term.Ar.rows()) : term.Ar;
        ApplyComplexPolynomialFitCorrections(fit->alpha0c, fit->alpha1c, fit->alpha2c,
                                             Mp_fit, Kr_total_corr, Cr_total_corr,
                                             Mr_total_corr);
        if (fit->aux)
        {
          aux_blocks_total.push_back(*fit->aux);
        }
      }
    }
  }

  // Frequency-dependent permittivity, one material at a time. Outside the band guard: the
  // pole terms are realized exactly without sampling, and a non-rational term without a
  // band is an error rather than silently omitted.
  for (const auto &term : bdr_terms)
  {
    if (term.kind == BoundaryTermKind::Permittivity)
    {
      AddFrequencyDependentPermittivitySynthesis(
          fmt::format("permittivity_{:d}", term.idx), term.Ar,
          static_cast<std::size_t>(term.idx), Kr_total_corr, Cr_total_corr, Mr_total_corr,
          aux_blocks_total);
    }
  }

  // Frequency-dependent PML regions (part of the device, not a port load).
  if (has_pml_A2 && sweep_omega_max > sweep_omega_min)
  {
    AddPMLSynthesis(Kr_total_corr, Cr_total_corr, Mr_total_corr, aux_blocks_total);
  }

  // Polynomial-only matrices (basis dim n × n). The legacy matrices are loaded by the
  // matched port/reference realization. Per-port load matrices are emitted separately below
  // so downstream tools can remove internal port loads and add back only external loads
  // during matrix-level network assembly.
  Eigen::MatrixXcd Kr_total = Kr + Kr_total_corr;
  Eigen::MatrixXcd Mr_total = Mr + Mr_total_corr;
  Eigen::MatrixXcd Cr_total = Cr_total_corr;
  if (C)
  {
    Cr_total += Cr;
  }

  auto aug =
      BuildAugmentedPencil(Kr_total, Cr_total, Mr_total, aux_blocks_total, out.aux_labels);

  // v_d port-row scaling: extend with 1's for aux rows (no port-impedance scaling on
  // aux states — they're internal circuit nodes).
  auto unit_henry_inv = 1.0 / units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
  auto unit_farad = units.GetScaleFactor<Units::ValueType::CAPACITANCE>();
  auto unit_ohm_inv = 1.0 / units.GetScaleFactor<Units::ValueType::IMPEDANCE>();

  auto normalize_augmented =
      [&](const AugmentedPencil &aug_in, std::unique_ptr<mat_t> &L_inv,
          std::unique_ptr<mat_t> &R_inv, std::unique_ptr<mat_t> &C_out)
  {
    const long n_v = Kr.rows();
    const long n_aug = aug_in.Kr.rows();
    Eigen::VectorXcd v_conc_aug = Eigen::VectorXcd::Ones(n_aug);
    for (long j = 0; j < n_v; j++)
    {
      v_conc_aug(j) = v_conc(j);
    }
    auto v_d_aug = v_conc_aug.asDiagonal();

    L_inv =
        std::make_unique<mat_t>((unit_henry_inv * v_d_aug * aug_in.Kr * v_d_aug).eval());
    C_out = std::make_unique<mat_t>((unit_farad * v_d_aug * aug_in.Mr * v_d_aug).eval());
    // Emit R⁻¹ whenever there's any dissipative contribution: lumped resistance, surface
    // conductivity, wave-port α₁, or aux-state damping.
    if (aug_in.Cr.cwiseAbs().maxCoeff() > 0.0)
    {
      R_inv =
          std::make_unique<mat_t>((unit_ohm_inv * v_d_aug * aug_in.Cr * v_d_aug).eval());
    }
  };

  normalize_augmented(aug, out.L_inv, out.R_inv, out.C);

  std::vector<std::string> total_labels = v_node_label;
  for (const auto &lab : out.aux_labels)
  {
    total_labels.push_back(lab);
  }

  auto make_zero_augmented = [](long n) -> AugmentedPencil
  {
    AugmentedPencil z;
    z.Kr = Eigen::MatrixXcd::Zero(n, n);
    z.Cr = Eigen::MatrixXcd::Zero(n, n);
    z.Mr = Eigen::MatrixXcd::Zero(n, n);
    return z;
  };

  auto embed_augmented = [&](const AugmentedPencil &local_aug,
                             const std::vector<std::string> &local_aux_labels)
  {
    const long n_v = Kr.rows();
    const long n_total = aug.Kr.rows();
    auto full_aug = make_zero_augmented(n_total);
    auto global_index = [&](long i) -> long
    {
      if (i < n_v)
      {
        return i;
      }
      const long aux_i = i - n_v;
      MFEM_VERIFY(aux_i < static_cast<long>(local_aux_labels.size()),
                  "Malformed port-load auxiliary label list!");
      const long gi = LabelIndex(total_labels, local_aux_labels[aux_i]);
      MFEM_VERIFY(gi >= 0, "Missing port-load auxiliary row in total PROM labels!");
      return gi;
    };
    for (long i = 0; i < local_aug.Kr.rows(); i++)
    {
      const long gi = global_index(i);
      for (long j = 0; j < local_aug.Kr.cols(); j++)
      {
        const long gj = global_index(j);
        full_aug.Kr(gi, gj) += local_aug.Kr(i, j);
        full_aug.Cr(gi, gj) += local_aug.Cr(i, j);
        full_aug.Mr(gi, gj) += local_aug.Mr(i, j);
      }
    }
    return full_aug;
  };

  for (const auto &pending : pending_port_loads)
  {
    std::vector<std::string> local_aux_labels;
    auto local_aug = BuildAugmentedPencil(pending.Kr_corr, pending.Cr_corr, pending.Mr_corr,
                                          pending.aux_blocks, local_aux_labels);
    auto full_aug = embed_augmented(local_aug, local_aux_labels);

    NormalizedMatrices::PortLoad load;
    load.label = pending.label;
    normalize_augmented(full_aug, load.L_inv, load.R_inv, load.C);
    out.port_loads.push_back(std::move(load));
  }

  // Lumped-port R/L/C boundary conditions are part of the legacy loaded pencil. Export
  // their terminal admittance as per-port load matrices so downstream tools can form the
  // connectable device by subtracting selected port loads from the legacy total matrices.
  const long n_total = aug.Kr.rows();
  for (const auto &[port_idx, port_data] : space_op.GetLumpedPortOp())
  {
    if (!port_data.active || !port_data.include_in_synthesis)
    {
      continue;
    }
    const auto label = fmt::format("port_{:d}_re", port_idx);
    const long row = LabelIndex(total_labels, label);
    MFEM_VERIFY(row >= 0, "Missing synthesized lumped-port row for port-load export!");

    NormalizedMatrices::PortLoad load;
    load.label = label;
    load.L_inv = std::make_unique<mat_t>(mat_t::Zero(n_total, n_total));
    load.C = std::make_unique<mat_t>(mat_t::Zero(n_total, n_total));
    if (std::abs(port_data.L) > 0.0)
    {
      (*load.L_inv)(row, row) += unit_henry_inv / port_data.L;
    }
    if (std::abs(port_data.C) > 0.0)
    {
      (*load.C)(row, row) += unit_farad * port_data.C;
    }
    if (std::abs(port_data.R) > 0.0)
    {
      load.R_inv = std::make_unique<mat_t>(mat_t::Zero(n_total, n_total));
      (*load.R_inv)(row, row) += unit_ohm_inv / port_data.R;
    }
    out.port_loads.push_back(std::move(load));
  }

  return out;
}

Eigen::MatrixXcd RomOperator::PMLRationalFit::Evaluate(double omega) const
{
  Eigen::MatrixXcd A = P0 + omega * P1 + (omega * omega) * P2;
  for (std::size_t k = 0; k < poles.size(); k++)
  {
    A += residues[k] / (omega - poles[k]);
  }
  return A;
}

Eigen::MatrixXcd RomOperator::ProjectPMLExtraSystem(double omega) const
{
  const auto n = static_cast<long>(V.size());
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Zero(n, n);
  if (auto A2_pml = space_op.GetExtraSystemPMLMatrix(omega, Operator::DIAG_ZERO))
  {
    // All of Vᵀ A2_pml V, which is not symmetric with a Floquet wave vector.
    BasisProjection proj(V, 0);
    proj.AddOperator(*A2_pml, A, false);
    proj.Compute(space_op.GetComm());
  }
  return A;
}

const RomOperator::PMLSamples &RomOperator::GetPMLSamples() const
{
  if (!pml_samples)
  {
    const auto n = static_cast<long>(V.size());
    PMLSamples samples;
    samples.w_fit =
        SampleChebyshevLobatto(sweep_omega_min, sweep_omega_max, PML_FIT_SAMPLES);
    samples.w_check =
        SampleChebyshevGauss(sweep_omega_min, sweep_omega_max, PML_CHECK_SAMPLES);
    for (auto [ws, Y] : {std::pair{&samples.w_fit, &samples.Y_fit},
                         std::pair{&samples.w_check, &samples.Y_check}})
    {
      Y->resize(static_cast<long>(ws->size()), n * n);
      for (std::size_t i = 0; i < ws->size(); i++)
      {
        const Eigen::MatrixXcd A = ProjectPMLExtraSystem((*ws)[i]);
        Y->row(static_cast<long>(i)) =
            Eigen::Map<const Eigen::RowVectorXcd>(A.data(), n * n);
      }
      samples.scale = std::max(samples.scale, Y->rowwise().norm().maxCoeff());
    }
    pml_samples = std::move(samples);
  }
  return *pml_samples;
}

std::vector<std::complex<double>> RomOperator::GetPMLPoles(int num_poles) const
{
  // The stretch factors s(ω) = κ + σ / (α + iω) and their inverses have poles at ω = iα and
  // ω = i(α + σ/κ), which by the grading of the profiles form a continuum on the positive
  // imaginary axis, ω ∈ i[0, τ_max]. Use p₀ = 0 (exact for the pole of s at ω = 0 without
  // frequency shift) and pₖ = iτₖ, k ≥ 1, with τₖ geometrically spaced in
  // [ω_min / 2, τ_max].
  double tau_max = 0.0;
  for (const auto &layer : space_op.GetMaterialOp().GetPMLLayers())
  {
    if (!layer.IsFrequencyDependent())
    {
      continue;
    }
    const auto &p = layer.GetStretch();
    for (int a = 0; a < 3; a++)
    {
      const double sigma_max = std::max(p.sigma_max[2 * a], p.sigma_max[2 * a + 1]);
      tau_max = std::max(tau_max, p.alpha_max[a] + sigma_max / p.kappa_max[a]);
    }
  }
  const double tau_min = 0.5 * sweep_omega_min;
  std::vector<std::complex<double>> poles;
  for (int k = 0; k < num_poles; k++)
  {
    if (k == 0)
    {
      poles.emplace_back(0.0, 0.0);
      continue;
    }
    const double t = (num_poles > 2) ? static_cast<double>(k - 1) / (num_poles - 2) : 0.0;
    poles.emplace_back(0.0, (tau_max > tau_min) ? tau_min * std::pow(tau_max / tau_min, t)
                                                : tau_min);
  }
  return poles;
}

RomOperator::PMLRationalFit
RomOperator::FitPMLExtraSystem(const std::vector<std::complex<double>> &poles) const
{
  // Linear least-squares fit of all matrix coefficients for the given poles.
  const auto &samples = GetPMLSamples();
  const auto n = static_cast<long>(V.size());
  const int n_poles = static_cast<int>(poles.size());
  auto Design = [&](const std::vector<double> &ws)
  {
    Eigen::MatrixXcd D(static_cast<long>(ws.size()), 3 + n_poles);
    for (std::size_t i = 0; i < ws.size(); i++)
    {
      D(i, 0) = 1.0;
      D(i, 1) = ws[i];
      D(i, 2) = ws[i] * ws[i];
      for (int k = 0; k < n_poles; k++)
      {
        D(i, 3 + k) = 1.0 / (ws[i] - poles[k]);
      }
    }
    return D;
  };
  auto Unpack = [n](const Eigen::RowVectorXcd &v)
  { return Eigen::MatrixXcd(Eigen::Map<const Eigen::MatrixXcd>(v.data(), n, n)); };
  const Eigen::MatrixXcd coeff =
      Design(samples.w_fit).colPivHouseholderQr().solve(samples.Y_fit);
  PMLRationalFit fit;
  fit.P0 = Unpack(coeff.row(0));
  fit.P1 = Unpack(coeff.row(1));
  fit.P2 = Unpack(coeff.row(2));
  fit.poles = poles;
  for (int k = 0; k < n_poles; k++)
  {
    fit.residues.push_back(Unpack(coeff.row(3 + k)));
  }
  const Eigen::MatrixXcd err = Design(samples.w_check) * coeff - samples.Y_check;
  fit.rel_err =
      (samples.scale > 0.0) ? err.rowwise().norm().maxCoeff() / samples.scale : 0.0;
  return fit;
}

void RomOperator::AddPMLSynthesis(Eigen::MatrixXcd &Kr_corr, Eigen::MatrixXcd &Cr_corr,
                                  Eigen::MatrixXcd &Mr_corr,
                                  std::vector<WavePortAuxBlock> &aux_blocks) const
{
  // The reduced PML terms A2ᵣ(ω) are a matrix-valued rational function of ω, not of the
  // scalar-times-fixed-matrix form of the boundary terms above, with a continuum of poles
  // on the positive imaginary axis (see GetPMLPoles). As for the other BCs, the polynomial
  // regime is used if it meets the synthesis tolerance on the band, otherwise poles on the
  // imaginary axis are added until it does. These give decaying auxiliary states, while a
  // free rational fit (AAA) of the projected terms can place spurious poles close to the
  // band or in the lower half plane. Each residue is realized with one auxiliary state per
  // significant direction of its Takagi factorization.
  const auto &samples = GetPMLSamples();
  if (samples.scale <= 0.0)
  {
    return;
  }
  const long nr = Kr.rows();
  struct Realization
  {
    PMLRationalFit fit;  // With the truncated residues
    std::vector<WavePortAuxBlock> blocks;
    std::size_t n_aux = 0;
  };
  auto Realize = [&](const std::vector<std::complex<double>> &poles)
  {
    // Without a Floquet wave vector (rejected with circuit synthesis, see IoData), the PML
    // terms are complex symmetric: remove the rounding errors of the fit before the Takagi
    // factorization of the residues.
    Realization out;
    out.fit = FitPMLExtraSystem(poles);
    for (auto *A : {&out.fit.P0, &out.fit.P1, &out.fit.P2})
    {
      *A = (0.5 * (*A + A->transpose())).eval();
    }
    for (auto &R : out.fit.residues)
    {
      R = (0.5 * (R + R.transpose())).eval();
    }
    for (std::size_t k = 0; k < poles.size(); k++)
    {
      // Drop the directions whose maximum contribution on the band is insignificant.
      const auto p = poles[k];
      const double dre =
          std::max({sweep_omega_min - p.real(), p.real() - sweep_omega_max, 0.0});
      const double band_distance =
          std::max(std::hypot(dre, p.imag()), 1.0e-3 * (sweep_omega_max - sweep_omega_min));
      const double weight_tol =
          0.1 * waveport_synthesis_tol * samples.scale * band_distance;

      // Takagi factorization R = Σⱼ σⱼ uⱼ uⱼᵀ of the complex symmetric residue, from the
      // eigendecomposition of the real symmetric embedding [[Re R, Im R], [Im R, -Re R]]
      // with eigenvalue pairs ±σⱼ and eigenvectors [Re uⱼ; Im uⱼ], [-Im uⱼ; Re uⱼ]. Each
      // kept direction gives one auxiliary state (half of those for separate signed
      // factorizations of the real and imaginary parts).
      auto &R = out.fit.residues[k];
      Eigen::MatrixXd E(2 * nr, 2 * nr);
      E << R.real(), R.imag(), R.imag(), -R.real();
      Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(E);
      MFEM_VERIFY(eig.info() == Eigen::Success,
                  "Failed eigendecomposition for PML synthesis residue matrix!");
      WavePortAuxBlock blk;
      blk.port_idx = -1;
      blk.label = fmt::format("pml_p{:d}", k);
      blk.poles = {p};
      blk.residues = {std::complex<double>(0.0, -1.0)};  // i·(-i)·Σⱼ σⱼ uⱼ uⱼᵀ = R
      R.setZero();
      for (long j = 2 * nr - 1; j >= 0 && eig.eigenvalues()(j) > weight_tol; j--)
      {
        const Eigen::VectorXcd u =
            eig.eigenvectors().col(j).head(nr).cast<std::complex<double>>() +
            std::complex<double>(0.0, 1.0) *
                eig.eigenvectors().col(j).tail(nr).cast<std::complex<double>>();
        blk.weights.push_back(eig.eigenvalues()(j));
        blk.u_dirs_c.push_back(u);
        R += eig.eigenvalues()(j) * (u * u.transpose());
      }
      if (!blk.weights.empty())
      {
        out.n_aux += blk.weights.size();
        out.blocks.push_back(std::move(blk));
      }
    }
    // Error of the realized approximation on the check grid.
    double max_err = 0.0;
    for (std::size_t i = 0; i < samples.w_check.size(); i++)
    {
      const Eigen::MatrixXcd A = out.fit.Evaluate(samples.w_check[i]);
      max_err =
          std::max(max_err, (Eigen::Map<const Eigen::RowVectorXcd>(A.data(), nr * nr) -
                             samples.Y_check.row(static_cast<long>(i)))
                                .norm());
    }
    out.fit.rel_err = max_err / samples.scale;
    return out;
  };

  // Polynomial regime, then increasing numbers of poles.
  constexpr int max_poles = 12;
  auto best = Realize({});
  for (int m = 1; best.fit.rel_err > waveport_synthesis_tol && m <= max_poles; m++)
  {
    auto trial = Realize(GetPMLPoles(m));
    if (trial.fit.rel_err < best.fit.rel_err)
    {
      best = std::move(trial);
    }
  }

  // Fold the polynomial part into the pencil: ω P₁ = iω (-i P₁), ω² P₂ = -ω² (-P₂).
  Kr_corr += best.fit.P0;
  Cr_corr += std::complex<double>(0.0, -1.0) * best.fit.P1;
  Mr_corr -= best.fit.P2;
  for (auto &blk : best.blocks)
  {
    aux_blocks.push_back(std::move(blk));
  }
  const auto n_poles = best.fit.poles.size();
  Mpi::Print(" Frequency-dependent PML: {} synthesis residual {:.3e} (tol {:.3e}, {:d} "
             "pole{} on the imaginary axis, +{:d} aux states)\n",
             (n_poles == 0) ? "polynomial" : "augmented", best.fit.rel_err,
             waveport_synthesis_tol, n_poles, (n_poles == 1) ? "" : "s", best.n_aux);
  if (best.fit.rel_err > waveport_synthesis_tol)
  {
    Mpi::Warning("Frequency-dependent PML synthesis residual {:.3e} exceeds the synthesis "
                 "tolerance {:.3e}!\n",
                 best.fit.rel_err, waveport_synthesis_tol);
  }
}

std::vector<long> RomOperator::WavePortLoadRows(const std::vector<std::string> &labels,
                                                std::size_t num_basis, int port_idx)
{
  // The terminal, then the auxiliary states of the port, which follow the basis vectors.
  // The other basis vectors, the imaginary part of the port's mode among them, are held at
  // zero: a basis vector constrains the Schur complement whatever its size in the field,
  // and the load of a port whose fit has poles, realized on the directions of its boundary
  // mass above the rank tolerance (KeptDirectionsMass), is singular on the rows of the
  // samples.
  const long terminal = LabelIndex(labels, fmt::format("waveport_{:d}_re", port_idx));
  MFEM_VERIFY(terminal >= 0 && static_cast<std::size_t>(terminal) < num_basis,
              "Missing wave-port terminal row for port reference output!");
  const auto prefix = fmt::format("waveport_{:d}_", port_idx);
  std::vector<long> rows{terminal};
  for (std::size_t i = num_basis; i < labels.size(); i++)
  {
    if (labels[i].starts_with(prefix))
    {
      rows.push_back(static_cast<long>(i));
    }
  }
  return rows;
}

std::complex<double>
RomOperator::WavePortReferenceAdmittance(const NormalizedMatrices::PortLoad &load,
                                         const std::vector<long> &rows,
                                         std::complex<double> s)
{
  // The auxiliary states are coupled only to the basis vectors (BuildAugmentedPencil), so
  // their block is diagonal and the Schur complement is Y_tt - Σₐ Y_ta Y_at / Y_aa.
  auto Y = [&load, s](long i, long j)
  {
    std::complex<double> y = (*load.L_inv)(i, j) / s + s * (*load.C)(i, j);
    if (load.R_inv)
    {
      y += (*load.R_inv)(i, j);
    }
    return y;
  };
  const long t = rows[0];
  std::complex<double> y_ref = Y(t, t);
  for (std::size_t k = 1; k < rows.size(); k++)
  {
    const long a = rows[k];
    y_ref -= Y(t, a) * Y(a, t) / Y(a, a);
  }
  return y_ref;
}

void RomOperator::PrintPortReferenceData(const Units &units, const fs::path &post_dir,
                                         const NormalizedMatrices &matrices) const
{
  if (sweep_omega_samples.empty())
  {
    return;
  }

  enum class RefType
  {
    Lumped,
    Wave
  };
  struct RefPort
  {
    RefType type;
    int port_idx;
    std::string label;
    // For a wave port, its load and the rows of its reference admittance
    // (WavePortLoadRows).
    const NormalizedMatrices::PortLoad *load = nullptr;
    std::vector<long> rows = {};
  };

  std::vector<RefPort> refs;
  refs.reserve(NumSynthesisPortModes() + NumSynthesisWavePortModes());

  for (const auto &[port_idx, port_data] : space_op.GetLumpedPortOp())
  {
    if (!port_data.include_in_synthesis)
    {
      continue;
    }
    const auto label = fmt::format("port_{:d}_re", port_idx);
    if (LabelIndex(v_node_label, label) >= 0)
    {
      refs.push_back({RefType::Lumped, port_idx, label});
    }
  }
  for (const auto &[port_idx, port_data] : space_op.GetWavePortOp())
  {
    if (!port_data.include_in_synthesis)
    {
      continue;
    }
    const int wp_idx = port_idx;
    const auto fit_it =
        std::ranges::find_if(matrices.wave_port_fits,
                             [wp_idx](const auto &fit) { return fit.port_idx == wp_idx; });
    const auto label = fmt::format("waveport_{:d}_re", port_idx);
    if (fit_it != matrices.wave_port_fits.end() && LabelIndex(v_node_label, label) >= 0)
    {
      refs.push_back({RefType::Wave, port_idx, label});
    }
  }
  if (refs.empty())
  {
    return;
  }

  const double unit_GHz =
      units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) / (2.0 * std::numbers::pi);
  const double unit_ohm_inv = 1.0 / units.GetScaleFactor<Units::ValueType::IMPEDANCE>();

  // Physical frequency scale s_phys = iω·ω0 with ω0 = unit_henry_inv/unit_ohm_inv, so
  // Y(s_phys) = L⁻¹/s_phys + R⁻¹ + s_phys·C reproduces the old scalar reference and also
  // carries the W modal correction and aux states baked into the per-port load pencil.
  const double unit_henry_inv = 1.0 / units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
  const double omega0 = unit_henry_inv / unit_ohm_inv;

  std::vector<std::string> total_labels = v_node_label;
  for (const auto &lab : matrices.aux_labels)
  {
    total_labels.push_back(lab);
  }

  for (auto &ref : refs)
  {
    if (ref.type == RefType::Wave)
    {
      const auto load_it = std::ranges::find_if(matrices.port_loads, [&ref](const auto &pl)
                                                { return pl.label == ref.label; });
      MFEM_VERIFY(load_it != matrices.port_loads.end(),
                  "Missing wave-port load pencil for port reference output!");
      ref.load = &(*load_it);
      ref.rows = WavePortLoadRows(total_labels, v_node_label.size(), ref.port_idx);
    }
  }

  Mpi::Print(" Printing PROM port reference admittance to disk.\n");
  auto out = TableWithCSVFile(post_dir / "rom-port-reference.csv");
  out.table.col_options.float_precision = 17;
  out.table.reserve(sweep_omega_samples.size(), 1 + 4 * refs.size());
  out.table.insert("idx", "f (GHz)", -1, 0, std::size_t{12}, "");
  for (const auto &ref : refs)
  {
    const auto key = ref.label;
    out.table.insert(fmt::format("re_yref_{}", key),
                     fmt::format("Re{{Y_ref[{}]}} (S)", ref.label));
    out.table.insert(fmt::format("im_yref_{}", key),
                     fmt::format("Im{{Y_ref[{}]}} (S)", ref.label));
    out.table.insert(fmt::format("re_zref_{}", key),
                     fmt::format("Re{{Z_ref[{}]}} (Ohm)", ref.label));
    out.table.insert(fmt::format("im_zref_{}", key),
                     fmt::format("Im{{Z_ref[{}]}} (Ohm)", ref.label));
  }

  for (const auto omega : sweep_omega_samples)
  {
    out.table["idx"] << omega * unit_GHz;
    for (const auto &ref : refs)
    {
      std::complex<double> y_ref = 0.0;
      if (ref.type == RefType::Lumped)
      {
        // Use the same real reference resistance as Palace's own S-parameter measurement
        // (GetExcitationRefResistance: R for a resistive port, the unit internal reference
        // for a purely reactive R == 0 port). This keeps the table consistent with its
        // documented purpose — converting synthesized admittances to Palace/Kurokawa S —
        // after reactive lumped excitation referenced direct S to the real R_ref. The
        // physical (complex) RLC port load is exported separately in the rom-portload-*
        // matrices. For resistive ports this coincides with the characteristic impedance.
        const auto &port_data = space_op.GetLumpedPortOp().GetPort(ref.port_idx);
        y_ref = unit_ohm_inv / port_data.GetExcitationRefResistance();
      }
      else if (omega > 0.0)
      {
        // The load pencil is in physical units.
        y_ref = WavePortReferenceAdmittance(*ref.load, ref.rows, 1i * omega * omega0);
      }
      const std::complex<double> z_ref =
          (std::abs(y_ref) > 0.0) ? (1.0 / y_ref) : std::complex<double>{0.0, 0.0};
      out.table[fmt::format("re_yref_{}", ref.label)] << y_ref.real();
      out.table[fmt::format("im_yref_{}", ref.label)] << y_ref.imag();
      out.table[fmt::format("re_zref_{}", ref.label)] << z_ref.real();
      out.table[fmt::format("im_zref_{}", ref.label)] << z_ref.imag();
    }
  }
  out.WriteFullTableTrunc();
}

void RomOperator::PrintPROMMatrices(
    const Units &units, const fs::path &post_dir,
    const std::map<int, Eigen::MatrixXd> &interface_forms) const
{
  BlockTimer bt0(Timer::POSTPRO);
  Mpi::Print(" Printing PROM Matrices to disk.\n");

  // Build the synthesised matrices on every rank, since the polynomial-fit step inside
  // calls into WavePortOperator::GetWavePortKn which triggers the cross-section EVP —
  // a collective operation that would deadlock if only the root participated. The
  // resulting matrices are replicated; only the root will write them to disk below.
  auto matrices = CalculateNormalizedPROMMatrices(units);
  const auto &inductance_L_inv = matrices.L_inv;
  const auto &resistance_R_inv = matrices.R_inv;
  const auto &capacitance_C = matrices.C;

  // Eigenvalue estimates of the synthesized system and their HDM eigenpair errors. The
  // QZ runs redundantly on every rank (replicated dense matrices); the HDM error
  // evaluation is collective (prolongation, operator application, norms), so it must
  // also run on every rank before the root-only output below.
  const double fmin_GHz =
      units.Dimensionalize<Units::ValueType::FREQUENCY>(sweep_omega_min) /
      (2.0 * std::numbers::pi);
  const double fmax_GHz =
      units.Dimensionalize<Units::ValueType::FREQUENCY>(sweep_omega_max) /
      (2.0 * std::numbers::pi);
  auto eigs = ComputeEigenvalueEstimates(*matrices.L_inv, matrices.R_inv.get(), *matrices.C,
                                         fmin_GHz, fmax_GHz);
  ComputeEigenvalueEstimateErrors(units, eigs);
  WarnGrowingEigenvalueEstimates(space_op.GetComm(), eigs);

  // Interface capacitance matrices, C_Γ = 2 u_F D (Vᵀ B V) D for the interface energy form
  // B, with the port-row scaling D and capacitance unit u_F of the synthesized capacitance
  // matrix C = u_F D Mr D: for the synthesized coordinates y of a real field, ½ yᵀ C_Γ y is
  // its interface energy just as ½ yᵀ Re{C} y is its electric energy (¼ yᴴ C_Γ y and
  // ¼ yᴴ Re{C} y, the time averages, for a peak phasor y), so yᴴ C_Γ y / yᴴ Re{C} y is its
  // surface participation ratio, and the loss of the interface enters the circuit as
  // C − i tan δ_Γ C_Γ, as that of a material with Im{ε} = −ε tan δ. Auxiliary states have
  // zero rows and columns.
  std::map<int, Eigen::MatrixXd> interface_C;
  // Participations of the synthesized eigenvectors in the interfaces, from the exported
  // matrices (rom-C-re.csv for the electric energy), printed with the eigenvalue estimates.
  std::vector<std::vector<double>> participations(eigs.size());
  if (!interface_forms.empty())
  {
    const long n = static_cast<long>(V.size());
    const long na = matrices.C->rows();
    const Eigen::VectorXd d = GetSynthesisPortScaling();
    const double unit_farad = units.GetScaleFactor<Units::ValueType::CAPACITANCE>();
    const Eigen::MatrixXd C_re = matrices.C->real();
    std::vector<double> energies(eigs.size());
    for (std::size_t k = 0; k < eigs.size(); k++)
    {
      const auto &y = eigs[k].eigvec;
      energies[k] = (y.adjoint() * C_re * y)(0).real();
    }
    std::vector<std::string> causes;
    if (space_op.GetMaterialOp().HasFrequencyDependentPermittivity())
    {
      causes.emplace_back("with the high-frequency permittivity of the frequency-dependent "
                          "materials and without their polarization energy");
    }
    if (space_op.GetMaterialOp().HasPML())
    {
      causes.emplace_back("with the energy of the PML regions");
    }
    if (!causes.empty())
    {
      Mpi::Warning(space_op.GetComm(),
                   "The interface participations of the synthesized eigenvectors are "
                   "relative to the electric energy of rom-C-re.csv, {}, so they differ "
                   "from those of surface-Q.csv!\n",
                   fmt::join(causes, ", and "));
    }
    for (const auto &[idx, B] : interface_forms)
    {
      MFEM_VERIFY(B.rows() == n && B.cols() == n,
                  "Interface energy form " << idx << " does not match the PROM basis!");
      // Symmetrize exactly (the scaled entries d_i B_ij d_j round differently from d_j B_ji
      // d_i).
      const Eigen::MatrixXd C_b = (2.0 * unit_farad) * d.asDiagonal() * B * d.asDiagonal();
      Eigen::MatrixXd C_i = Eigen::MatrixXd::Zero(na, na);
      C_i.topLeftCorner(n, n) = 0.5 * (C_b + C_b.transpose());

      for (std::size_t k = 0; k < eigs.size(); k++)
      {
        const auto &y = eigs[k].eigvec;
        participations[k].push_back((energies[k] > 0.0)
                                        ? (y.adjoint() * C_i * y)(0).real() / energies[k]
                                        : std::numeric_limits<double>::quiet_NaN());
      }
      interface_C.emplace(idx, std::move(C_i));
    }
  }

  // Synthesized port realization Y_syn(ω) y = G(ω) a, b = H(ω) y - a, so
  // S(ω) = H(ω) Y_syn(ω)⁻¹ G(ω) - I. Each map column is √y_ref times the port's coupling
  // vector (a wave port's projected n×H, or a lumped port's voltage functional), the
  // symmetric power-wave form that mixes lumped/wave references. rom-coupled-S is the
  // reconstructed S; rom-coupled-G/H export the maps for external reconstruction off the
  // pencil.
  struct CoupledPort
  {
    bool is_wave;
    int idx;
  };
  std::vector<CoupledPort> coupled_ports;
  for (const auto &[port_idx, port] : space_op.GetLumpedPortOp())
  {
    if (port.active && port.include_in_synthesis)
    {
      coupled_ports.push_back({false, port_idx});
    }
  }
  for (const auto &[port_idx, port] : space_op.GetWavePortOp())
  {
    if (port.active && port.include_in_synthesis)
    {
      coupled_ports.push_back({true, port_idx});
    }
  }
  const std::size_t n_ports = coupled_ports.size();
  std::vector<Eigen::MatrixXcd> coupled_g,
      coupled_h;  // per freq: na x n_ports, n_ports x na (boundary-plane maps)
  std::vector<std::vector<std::complex<double>>> coupled_s;
  // Per-port de-embedding factor exp(i·kₙ·d_offset), applied to rom-coupled-S so it matches
  // Palace's offset-de-embedded port-S; G/H stay boundary-plane and are exported unphased.
  std::vector<std::vector<std::complex<double>>> coupled_deembed;
  if (n_ports > 0)
  {
    const long nr = static_cast<long>(V.size());
    const long na = matrices.L_inv->rows();
    Eigen::VectorXd d = Eigen::VectorXd::Ones(na);
    d.head(nr) = GetSynthesisPortScaling();
    const double unit_ohm_inv = 1.0 / units.GetScaleFactor<Units::ValueType::IMPEDANCE>();
    const double unit_henry_inv =
        1.0 / units.GetScaleFactor<Units::ValueType::INDUCTANCE>();
    const double omega0 = unit_henry_inv / unit_ohm_inv;
    // A lumped port couples through its voltage functional on the basis vectors: S + 1 is
    // V/√R_ref, and its drive is 2/√R_ref times the same mode overlap. This is not a unit
    // selector on the terminal row: the port basis vector is the L2 projection of the port
    // mode, normalized in the W norm, so its voltage is orth_R(row, row), not 1, and the
    // other basis vectors carry small voltages.
    std::map<int, Eigen::VectorXd> lumped_voltage;
    for (const auto &[is_wave, port_idx] : coupled_ports)
    {
      if (is_wave)
      {
        continue;
      }
      const auto &port = space_op.GetLumpedPortOp().GetPort(port_idx);
      GridFunction E(space_op.GetNDSpace(), true);
      E.Imag() = 0.0;
      Eigen::VectorXd voltage(nr);
      for (long j = 0; j < nr; j++)
      {
        E.Real().SetFromTrueDofs(V[j]);
        voltage(j) = port.GetVoltage(E).real();  // A real basis vector has a real voltage
      }
      lumped_voltage.emplace(port_idx, std::move(voltage));
    }
    const std::size_t n_freq = sweep_omega_samples.size();
    coupled_g.assign(n_freq, Eigen::MatrixXcd::Zero(na, n_ports));
    coupled_h.assign(n_freq, Eigen::MatrixXcd::Zero(n_ports, na));
    coupled_s.resize(n_freq);
    coupled_deembed.assign(n_freq, std::vector<std::complex<double>>(n_ports, {1.0, 0.0}));
    for (std::size_t fi = 0; fi < n_freq; fi++)
    {
      const double omega = sweep_omega_samples[fi];
      // Source map G forces the reduced circuit from an incident wave; observation map H
      // reads the outgoing wave off the circuit state, for a wave port with the
      // unconjugated modal reaction of WavePortData::GetSParameter (relative to the
      // reaction R of the mode, R = -1 for a lossless mode). Aux rows carry no port
      // coupling.
      Eigen::MatrixXcd &G = coupled_g[fi];
      Eigen::MatrixXcd &H = coupled_h[fi];
      for (std::size_t p = 0; p < n_ports; p++)
      {
        Eigen::VectorXcd cvec = Eigen::VectorXcd::Zero(nr);
        double y_ref = unit_ohm_inv;  // wave-port modal (unit-overlap) reference
        std::complex<double> h_scale = 1.0;
        if (coupled_ports[p].is_wave)
        {
          auto s = space_op.GetWavePortModeVector(coupled_ports[p].idx, omega);
          cvec = ProjectVectors(space_op.GetComm(), V, {s.get()}).col(0);
          // kn0 is current (GetWavePortModeVector just Initialized at omega).
          const auto &pd = space_op.GetWavePortOp().GetPort(coupled_ports[p].idx);
          coupled_deembed[fi][p] = std::exp(1i * pd.kn0 * pd.d_offset);
          if (std::abs(pd.modal_reaction) > 0.0)
          {
            h_scale = -1.0 / pd.modal_reaction;
          }
        }
        else
        {
          // Lumped port: its voltage on each basis vector, referenced to R_ref. The sign
          // aligns the terminal current polarity with the wave-port n×H convention so mixed
          // lumped↔wave cross-terms match Palace's port-S.
          cvec = -lumped_voltage.at(coupled_ports[p].idx).cast<std::complex<double>>();
          y_ref = unit_ohm_inv / space_op.GetLumpedPortOp()
                                     .GetPort(coupled_ports[p].idx)
                                     .GetExcitationRefResistance();
        }
        const Eigen::VectorXcd dsv =
            d.head(nr).cast<std::complex<double>>().cwiseProduct(cvec);
        const double root_y = std::sqrt(y_ref);
        G.col(p).head(nr) = -2.0 * root_y * dsv;
        H.row(p).head(nr) = -root_y * h_scale * dsv.transpose();
      }
      const std::complex<double> s_phys = 1i * omega * omega0;
      Eigen::MatrixXcd Y = (*matrices.L_inv) / s_phys + s_phys * (*matrices.C);
      if (matrices.R_inv)
      {
        Y += *matrices.R_inv;
      }
      Eigen::MatrixXcd s_mat = H * Y.fullPivLu().solve(G);  // boundary-plane S + I
      s_mat.diagonal().array() -= 1.0;
      auto &vals = coupled_s[fi];
      vals.resize(n_ports * n_ports);
      for (std::size_t obs = 0; obs < n_ports; obs++)
      {
        for (std::size_t drive = 0; drive < n_ports; drive++)
        {
          // De-embed to the offset reference planes so rom-coupled-S matches port-S.
          s_mat(obs, drive) *= coupled_deembed[fi][obs] * coupled_deembed[fi][drive];
          vals[obs * n_ports + drive] = s_mat(obs, drive);
        }
      }
    }
  }

  if (!Mpi::Root(space_op.GetComm()))
  {
    return;
  }
  // Row/column labels for the augmented matrices: basis labels followed by any
  // regime-2 aux state labels. The synthesised matrices have one row per basis
  // vector + one row per aux state (waveport_<idx>_aux_<k>).
  std::vector<std::string> labels = v_node_label;
  for (const auto &lab : matrices.aux_labels)
  {
    labels.push_back(lab);
  }
  if (!coupled_s.empty())
  {
    auto out = TableWithCSVFile(post_dir / "rom-coupled-S.csv");
    out.table.col_options.float_precision = 17;
    out.table.insert("f", "f (GHz)");
    for (std::size_t obs = 0; obs < coupled_ports.size(); obs++)
    {
      for (std::size_t drive = 0; drive < coupled_ports.size(); drive++)
      {
        const auto key =
            fmt::format("S[{:d}][{:d}]", coupled_ports[obs].idx, coupled_ports[drive].idx);
        out.table.insert(fmt::format("re_{}", key), fmt::format("Re{{{}}}", key));
        out.table.insert(fmt::format("im_{}", key), fmt::format("Im{{{}}}", key));
      }
    }
    // Export the per-port de-embed factor: S[q][p] = (H Y⁻¹ G -
    // I)[q][p]·deembed[q]·deembed[p].
    for (std::size_t p = 0; p < coupled_ports.size(); p++)
    {
      const auto key = fmt::format("deembed[{:d}]", coupled_ports[p].idx);
      out.table.insert(fmt::format("re_{}", key), fmt::format("Re{{{}}}", key));
      out.table.insert(fmt::format("im_{}", key), fmt::format("Im{{{}}}", key));
    }
    const double unit_GHz =
        units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) / (2.0 * std::numbers::pi);
    for (std::size_t fi = 0; fi < sweep_omega_samples.size(); fi++)
    {
      out.table["f"] << sweep_omega_samples[fi] * unit_GHz;
      for (std::size_t obs = 0; obs < coupled_ports.size(); obs++)
      {
        for (std::size_t drive = 0; drive < coupled_ports.size(); drive++)
        {
          const auto key = fmt::format("S[{:d}][{:d}]", coupled_ports[obs].idx,
                                       coupled_ports[drive].idx);
          const auto value = coupled_s[fi][obs * coupled_ports.size() + drive];
          out.table[fmt::format("re_{}", key)] << value.real();
          out.table[fmt::format("im_{}", key)] << value.imag();
        }
      }
      for (std::size_t p = 0; p < coupled_ports.size(); p++)
      {
        const auto key = fmt::format("deembed[{:d}]", coupled_ports[p].idx);
        out.table[fmt::format("re_{}", key)] << coupled_deembed[fi][p].real();
        out.table[fmt::format("im_{}", key)] << coupled_deembed[fi][p].imag();
      }
    }
    out.WriteFullTableTrunc();
  }
  // Export the frequency-dependent coupling maps themselves (na = L/R/C dimension, aux rows
  // zero) so an external user can rebuild S = H Y_syn^{-1} G - I off the exported pencil.
  if (!coupled_g.empty())
  {
    const double unit_GHz =
        units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) / (2.0 * std::numbers::pi);
    auto write_coupling = [&](std::string_view filename, bool source)
    {
      auto out = TableWithCSVFile(post_dir / filename);
      out.table.col_options.float_precision = 17;
      out.table.insert("f", "f (GHz)");
      for (std::size_t p = 0; p < n_ports; p++)
      {
        for (std::size_t i = 0; i < labels.size(); i++)
        {
          const auto key =
              source ? fmt::format("G[{}][{:d}]", labels[i], coupled_ports[p].idx)
                     : fmt::format("H[{:d}][{}]", coupled_ports[p].idx, labels[i]);
          out.table.insert(fmt::format("re_{}_{}", p, i), fmt::format("Re{{{}}}", key));
          out.table.insert(fmt::format("im_{}_{}", p, i), fmt::format("Im{{{}}}", key));
        }
      }
      for (std::size_t fi = 0; fi < sweep_omega_samples.size(); fi++)
      {
        out.table["f"] << sweep_omega_samples[fi] * unit_GHz;
        for (std::size_t p = 0; p < n_ports; p++)
        {
          for (std::size_t i = 0; i < labels.size(); i++)
          {
            const std::complex<double> value =
                source ? coupled_g[fi](static_cast<long>(i), static_cast<long>(p))
                       : coupled_h[fi](static_cast<long>(p), static_cast<long>(i));
            out.table[fmt::format("re_{}_{}", p, i)] << value.real();
            out.table[fmt::format("im_{}_{}", p, i)] << value.imag();
          }
        }
      }
      out.WriteFullTableTrunc();
    };
    write_coupling("rom-coupled-G.csv", /*source=*/true);
    write_coupling("rom-coupled-H.csv", /*source=*/false);
  }
  auto print_table = [post_dir](const Eigen::MatrixXd &mat, std::string_view filename,
                                const std::vector<std::string> &table_labels)
  {
    MFEM_VERIFY((table_labels.size() == mat.cols()) && (table_labels.size() == mat.rows()),
                "Inconsistent PROM size!");

    auto out = TableWithCSVFile(post_dir / filename);
    out.table.col_options.float_precision = 17;
    for (long i = 0; i < mat.cols(); i++)
    {
      out.table.insert(table_labels[i], table_labels[i]);
      auto &col = out.table[i];
      for (long j = 0; j < mat.rows(); j++)
      {
        col << mat(j, i);
      }
    }
    out.WriteFullTableTrunc();
  };

  // For each synthesised matrix, emit the real part if its content is nonzero, and
  // similarly for the imaginary part. The HDM nullptr (e.g. K->Imag()) is not a
  // reliable proxy: the wave-port polynomial-fit corrections inject α₀ into Im(L⁻¹)
  // and α₂ into Im(C) even when the underlying HDM K/M have no imaginary part, and
  // wave-port dissipation fills R⁻¹ even when no Palace damping matrix exists. Gate
  // exclusively on the synthesised content so nothing is silently dropped.
  auto print_if_nonzero = [&](const Eigen::MatrixXd &mat, std::string_view filename,
                              const std::vector<std::string> &table_labels)
  {
    if (mat.cwiseAbs().maxCoeff() > 0.0)
    {
      print_table(mat, filename, table_labels);
    }
  };
  print_if_nonzero(inductance_L_inv->real(), "rom-Linv-re.csv", labels);
  print_if_nonzero(inductance_L_inv->imag(), "rom-Linv-im.csv", labels);
  print_if_nonzero(capacitance_C->real(), "rom-C-re.csv", labels);
  print_if_nonzero(capacitance_C->imag(), "rom-C-im.csv", labels);
  if (resistance_R_inv)
  {
    print_if_nonzero(resistance_R_inv->real(), "rom-Rinv-re.csv", labels);
    print_if_nonzero(resistance_R_inv->imag(), "rom-Rinv-im.csv", labels);
  }
  for (const auto &[idx, C_i] : interface_C)
  {
    // Written even when zero (an interface which the basis fields do not reach).
    print_table(C_i, fmt::format("rom-interface-{:d}-C.csv", idx), labels);
  }

  // Port-load matrices decompose the legacy loaded rom-* matrices into selectable
  // per-port terminations. Each file has the same row/column labels and dimension as the
  // total matrices, so downstream tools can form device matrices by subtracting any subset
  // of these loads from rom-* and can add back only the external loads after connecting
  // internal ports.
  for (const auto &load : matrices.port_loads)
  {
    const auto prefix = fmt::format("rom-portload-{}", load.label);
    print_if_nonzero(load.L_inv->real(), fmt::format("{}-Linv-re.csv", prefix), labels);
    print_if_nonzero(load.L_inv->imag(), fmt::format("{}-Linv-im.csv", prefix), labels);
    print_if_nonzero(load.C->real(), fmt::format("{}-C-re.csv", prefix), labels);
    print_if_nonzero(load.C->imag(), fmt::format("{}-C-im.csv", prefix), labels);
    if (load.R_inv)
    {
      print_if_nonzero(load.R_inv->real(), fmt::format("{}-Rinv-re.csv", prefix), labels);
      print_if_nonzero(load.R_inv->imag(), fmt::format("{}-Rinv-im.csv", prefix), labels);
    }
  }

  // Print orth-R. Don't divide by diagonal to keep state normalization info.
  // Pad with identity for aux states (regime 2): aux rows are synthetic circuit
  // nodes with no basis-orthogonality content; identity preserves the diagonal
  // form expected by downstream consumers.
  Eigen::MatrixXd orth_R_padded = Eigen::MatrixXd::Identity(labels.size(), labels.size());
  orth_R_padded.topLeftCorner(orth_R.rows(), orth_R.cols()) = orth_R;
  print_table(orth_R_padded, "rom-orthogonalization-matrix-R.csv", labels);

  PrintPortReferenceData(units, post_dir, matrices);

  // Write the synthesized-system eigenvalue estimates (computed above, before the
  // root-only guard) together with their HDM eigenpair errors.
  if (!eigs.empty())
  {
    auto out = TableWithCSVFile(post_dir / "rom-eigenvalues.csv");
    out.table.col_options.float_precision = 12;
    out.table.reserve(eigs.size(), 5);
    out.table.insert("re_f", "Re{f} (GHz)");
    out.table.insert("im_f", "Im{f} (GHz)");
    out.table.insert("Q", "Q");
    out.table.insert("err_bkwd", "Error (Bkwd.)");
    out.table.insert("err_abs", "Error (Abs.)");
    for (const auto &e : eigs)
    {
      out.table["re_f"] << e.freq_re_GHz;
      out.table["im_f"] << e.freq_im_GHz;
      out.table["Q"] << e.Q;
      out.table["err_bkwd"] << e.error_bkwd;
      out.table["err_abs"] << e.error_abs;
    }
    out.WriteFullTableTrunc();

    // Write the matching eigenvectors in the synthesized node space: one column per node
    // (basis + aux, same labels and order as the rom-Linv/Rinv/C matrix columns), one row
    // per mode (row k is the eigenvector of row k in rom-eigenvalues.csv). Unit 2-norm,
    // phase fixed so the largest-magnitude entry is real-positive. A consumer can check
    // (L⁻¹ + iωR⁻¹ − ω²C)·y ≈ 0 directly from the printed artifacts.
    auto print_eigvecs = [&](auto accessor, std::string_view filename)
    {
      auto vec_out = TableWithCSVFile(post_dir / filename);
      vec_out.table.col_options.float_precision = 17;
      vec_out.table.reserve(eigs.size(), labels.size());
      for (std::size_t i = 0; i < labels.size(); i++)
      {
        vec_out.table.insert(labels[i], labels[i]);
        auto &col = vec_out.table[static_cast<long>(i)];
        for (const auto &e : eigs)
        {
          // The estimates are computed on the augmented pencil, so the eigenvector
          // dimension always equals the label count (basis + aux).
          MFEM_VERIFY(e.eigvec.size() == static_cast<Eigen::Index>(labels.size()),
                      "Synthesized eigenvector dimension does not match the node count!");
          col << accessor(e.eigvec(static_cast<Eigen::Index>(i)));
        }
      }
      vec_out.WriteFullTableTrunc();
    };
    print_eigvecs([](std::complex<double> v) { return v.real(); },
                  "rom-eigenvectors-re.csv");
    print_eigvecs([](std::complex<double> v) { return v.imag(); },
                  "rom-eigenvectors-im.csv");
    std::vector<int> interface_idx;
    for (const auto &[idx, C_i] : interface_C)
    {
      interface_idx.push_back(idx);
    }
    Mpi::Print("\n Synthesized-system eigenvalue estimates ({:d} modes in [{:.3f}, "
               "{:.3f}] GHz){}:\n",
               eigs.size(), fmin_GHz, fmax_GHz,
               interface_idx.empty()
                   ? ""
                   : fmt::format(", with their participations p in the interfaces {}",
                                 fmt::join(interface_idx, ", ")));
    for (std::size_t k = 0; k < eigs.size(); k++)
    {
      const auto &e = eigs[k];
      Mpi::Print("   f = {:+.6e} {:+.6e}i GHz,  Q = {:.3e},  bkwd. error = {}{}\n",
                 e.freq_re_GHz, e.freq_im_GHz, e.Q,
                 e.errors_available ? fmt::format("{:.3e}", e.error_bkwd) : "unavailable",
                 participations[k].empty()
                     ? ""
                     : fmt::format(",  p = {:.3e}", fmt::join(participations[k], ", ")));
    }
  }
}

std::vector<std::complex<double>> RomOperator::ComputePoles() const
{
  BlockTimer bt(Timer::CONSTRUCT_PROM);

  // The frequency-dependent terms of Aᵣ(ω) (boundary terms, frequency-dependent
  // permittivity, PML, wave and Floquet ports, see SolvePROM) are not part of the quadratic
  // pencil.
  if (V.empty() || !bdr_terms.empty() || has_pml_A2 || !floquet_orders.empty() ||
      space_op.GetWavePortOp().Size() > 0)
  {
    return {};
  }
  return QuadraticEigenvalues(Kr, C ? &Cr : nullptr, Mr);
}

std::optional<std::vector<std::pair<std::complex<double>, double>>>
RomOperator::ComputePoleResiduals(double omega_min, double omega_max, double max_Q) const
{
  BlockTimer bt(Timer::CONSTRUCT_PROM);
  if (V.empty() || !bdr_terms.empty() || has_pml_A2 || !floquet_orders.empty() ||
      space_op.GetWavePortOp().Size() > 0)
  {
    return std::nullopt;
  }

  // The eigenvectors of the spurious poles of the projection are no eigenvectors of the
  // HDM: the terms of the residual do not cancel.
  const auto [eig, X] = QuadraticEigenpairs(Kr, C ? &Cr : nullptr, Mr);
  MPI_Comm comm = space_op.GetComm();
  ComplexVector u(K->Width()), t(K->Width()), res(K->Width());
  u.UseDevice(true);
  t.UseDevice(true);
  res.UseDevice(true);
  const auto n = std::min(V.size(), static_cast<std::size_t>(X.rows()));
  std::vector<std::pair<std::complex<double>, double>> poles;
  for (auto i : ResonanceIndices(eig, omega_min, omega_max, max_Q))
  {
    u = 0.0;
    for (std::size_t j = 0; j < n; j++)
    {
      const std::complex<double> yj =
          X(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i));
      linalg::AXPY(yj.real(), V[j], u.Real());
      linalg::AXPY(yj.imag(), V[j], u.Imag());
    }
    const std::complex<double> w = eig[i];
    K->Mult(u, res);
    double scale = linalg::Norml2(comm, res);
    if (C)
    {
      C->Mult(u, t);
      scale += std::abs(w) * linalg::Norml2(comm, t);
      C->AddMult(u, res, 1i * w);
    }
    M->Mult(u, t);
    scale += std::norm(w) * linalg::Norml2(comm, t);
    M->AddMult(u, res, -w * w);
    poles.emplace_back(w, (scale > 0.0) ? linalg::Norml2(comm, res) / scale : 1.0);
  }
  std::ranges::sort(poles, [](const auto &a, const auto &b)
                    { return a.first.real() < b.first.real(); });
  return poles;
}

std::vector<RomOperator::EigenvalueEstimate> RomOperator::ComputeEigenvalueEstimates(
    const Eigen::MatrixXcd &L_inv, const Eigen::MatrixXcd *R_inv, const Eigen::MatrixXcd &C,
    double fmin_GHz, double fmax_GHz)
{
  // Solve the quadratic eigenvalue problem (L⁻¹ + iωR⁻¹ − ω²C)v = 0 via companion
  // linearization. SI matrices span ~28 orders of magnitude (L⁻¹ ~ 1e14, C ~ 1e-14), so
  // we nondimensionalize first: substitute ω = ω₀·ω' with ω₀ = √(‖K‖/‖C‖), then divide
  // through by ‖K‖, making both leading blocks O(1). Results are converted back to physical
  // units.
  const int n = static_cast<int>(L_inv.rows());
  MFEM_VERIFY(n > 0 && C.rows() == n, "Empty synthesis matrices in eigenvalue estimate!");

  const double norm_K = L_inv.cwiseAbs().maxCoeff();
  const double norm_C = C.cwiseAbs().maxCoeff();
  const double w0 = (norm_K > 0.0 && norm_C > 0.0) ? std::sqrt(norm_K / norm_C) : 1.0;
  const double scale = (norm_K > 0.0) ? norm_K : 1.0;

  Eigen::MatrixXcd Ks = L_inv / scale;
  Eigen::MatrixXcd Cs = (w0 * w0 / scale) * C;
  Eigen::MatrixXcd Gs = Eigen::MatrixXcd::Zero(n, n);
  if (R_inv)
  {
    Gs = (w0 / scale) * (*R_inv);
  }

  // First-companion linearization in s = iω: substituting s into the physical pencil
  // (L⁻¹ + iωR⁻¹ − ω²C) v = 0 gives P(s) = Ks + s·Gs + s²·Cs (all coefficient signs
  // positive), so with x = [v; s·v]:
  //   [0 I; -Ks -Gs] x = s [I 0; 0 Cs] x.
  // The eigenvalue is s = iω, converted back below via ω = s / i.
  Eigen::MatrixXcd A = Eigen::MatrixXcd::Zero(2 * n, 2 * n);
  Eigen::MatrixXcd B = Eigen::MatrixXcd::Zero(2 * n, 2 * n);
  A.topRightCorner(n, n) = Eigen::MatrixXcd::Identity(n, n);
  A.bottomLeftCorner(n, n) = -Ks;
  A.bottomRightCorner(n, n) = -Gs;
  B.topLeftCorner(n, n) = Eigen::MatrixXcd::Identity(n, n);
  B.bottomRightCorner(n, n) = Cs;

  // Dense generalized eigenvalue solve via LAPACK zggev (complex QZ). B may be singular
  // (augmented-state rows with zero capacitance → infinite eigenvalues), which a B⁻¹A
  // standard-EVP approach cannot handle; the QZ factorization returns inf for those
  // and finite values for physical modes.
  int N2 = 2 * n;
  Eigen::MatrixXcd A_col = A;  // zggev overwrites; column-major by default
  Eigen::MatrixXcd B_col = B;
  Eigen::VectorXcd alpha(N2), beta(N2);
  Eigen::MatrixXcd vl_dummy(1, 1), vr(N2, N2);
  int ldvl = 1, ldvr = N2;
  int lwork = 4 * N2;
  Eigen::VectorXcd work(lwork);
  Eigen::VectorXd rwork(8 * N2);
  int info = 0;
  char jobN = 'N', jobV = 'V';
  zggev_(&jobN, &jobV, &N2, A_col.data(), &N2, B_col.data(), &N2, alpha.data(), beta.data(),
         vl_dummy.data(), &ldvl, vr.data(), &ldvr, work.data(), &lwork, rwork.data(),
         &info);
  MFEM_VERIFY(info == 0, "zggev failed with info = " << info);

  // Eigenvalues are alpha/beta; infinite when |beta| ≈ 0.
  Eigen::VectorXcd s(N2);
  for (int k = 0; k < N2; k++)
  {
    s(k) = (std::abs(beta(k)) > 1.0e-300) ? alpha(k) / beta(k)
                                          : std::complex<double>(1.0e300, 0.0);
  }

  // Convert eigenvalues back to physical frequencies (GHz): the companion eigenvalue is
  // s = iω' (nondimensional), so ω = w0 · s / i, then f = ω / (2π·1e9). The pencil is
  // complex symmetric (not Hermitian), so roots do not come in conjugate pairs: each
  // physical mode contributes one root whose Im{f} is positive for decay, matching the
  // eigenmode solver's eig.csv convention directly. Filter to the trained band only; the
  // reported HDM absolute/backward residuals let the user reject spurious roots (including
  // the aux-state near-critically-damped ones) rather than a fixed Q or coordinate cutoff.
  const std::complex<double> inv_i(0.0, -1.0);  // 1/i = -i
  std::vector<EigenvalueEstimate> modes;
  for (int k = 0; k < s.size(); k++)
  {
    if (!std::isfinite(s(k).real()) || !std::isfinite(s(k).imag()))
    {
      continue;
    }
    const std::complex<double> omega_phys = w0 * (s(k) * inv_i);
    const double f_re = omega_phys.real() / (2.0 * std::numbers::pi * 1.0e9);
    const double f_im = omega_phys.imag() / (2.0 * std::numbers::pi * 1.0e9);
    if (f_re < fmin_GHz || f_re > fmax_GHz)
    {
      continue;
    }
    // Match the eigenmode postprocessor's convention Q = |ω| / (2 |Im ω|) (full complex
    // magnitude in the numerator, not |Re ω|) so synthesized and eigensolver Q agree.
    const double abs_omega = std::abs(omega_phys);
    const double abs_omega_im = std::abs(omega_phys.imag());
    const double Q = (abs_omega_im > 1.0e-20) ? abs_omega / (2.0 * abs_omega_im)
                                              : std::numeric_limits<double>::infinity();
    EigenvalueEstimate est;
    est.freq_re_GHz = f_re;
    est.freq_im_GHz = f_im;
    est.Q = Q;
    // The companion eigenvector is x = [v; s·v]; keep the "v" block (the synthesized
    // pencil's node coordinates: basis + aux rows), normalized to unit 2-norm with the
    // largest-magnitude entry rotated to be real and positive. The LAPACK phase is
    // arbitrary (and MPI-partition dependent), so fixing it makes the printed
    // eigenvectors reproducible across runs.
    est.eigvec = vr.col(k).head(n);
    const double vnorm = est.eigvec.norm();
    if (vnorm > 0.0)
    {
      est.eigvec /= vnorm;
      // Retain all finite candidates: a coordinate-norm split of physical vs aux energy is
      // gauge-dependent, so the reported HDM residuals classify aux-pole artifacts instead.
      Eigen::Index i_max;
      est.eigvec.cwiseAbs().maxCoeff(&i_max);
      const std::complex<double> pivot = est.eigvec(i_max);
      if (std::abs(pivot) > 0.0)
      {
        est.eigvec *= std::abs(pivot) / pivot;
      }
    }
    modes.push_back(std::move(est));
  }
  std::ranges::sort(modes, [](const auto &a, const auto &b)
                    { return a.freq_re_GHz < b.freq_re_GHz; });

  // No frequency-based deduplication: the complex eigenfrequency is not a unique mode
  // identifier (a genuinely degenerate eigenspace yields one QZ eigenvalue per
  // multiplicity, each with its own eigenvector, and all must be reported). The pencil is
  // complex-symmetric, so roots do not come in conjugate pairs and there is no redundant
  // numerical representation to remove here; if one is ever observed it needs an
  // eigenvector/rank-aware policy, not frequency clustering.
  return modes;
}

void RomOperator::WarnGrowingEigenvalueEstimates(
    MPI_Comm comm, const std::vector<EigenvalueEstimate> &estimates)
{
  // The fits of the frequency-dependent boundaries (AAA) do not constrain their poles to
  // the stable half-plane, so a circuit which matches the reduced-order model on the band
  // can have roots with Im{f} < 0 on their auxiliary states.
  const EigenvalueEstimate *fastest = nullptr;
  std::size_t num_growing = 0;
  for (const auto &est : estimates)
  {
    if (est.freq_im_GHz < 0.0)
    {
      num_growing++;
      if (!fastest || est.freq_im_GHz < fastest->freq_im_GHz)
      {
        fastest = &est;
      }
    }
  }
  if (fastest)
  {
    Mpi::Warning(comm,
                 "{:d} of {:d} synthesized-system eigenvalue estimates have Im{{f}} < 0, "
                 "down to f = {:+.6e} {:+.6e}i GHz!\nThese roots grow in time: the circuit "
                 "matches the reduced-order model on the band, but it is not stable, for "
                 "example in a transient circuit simulation.\n",
                 num_growing, estimates.size(), fastest->freq_re_GHz, fastest->freq_im_GHz);
  }
}

Eigen::VectorXd RomOperator::GetSynthesisPortScaling() const
{
  // Port-row/column scaling of the synthesized matrices. The port block of the synthesised
  // admittance matrices is independent of HDM solutions; for HDM rows we leave v_conc = 1
  // (orth_R(j,j) can be tiny for nearly degenerate vectors and would make the matrices
  // ill-conditioned). Lumped ports come first in the basis (real-valued, in order);
  // wave-port basis vectors follow (real and imag parts each count separately, see
  // AddWavePortModesForSynthesis → UpdatePROM).
  Eigen::VectorXd v_conc = Eigen::VectorXd::Ones(GetReducedDimension());

  // Only ports with include_in_synthesis contribute a basis row, so the number of leading
  // lumped-port rows is NumSynthesisPortModes(), NOT the total number of lumped ports.
  const long n_port_modes = static_cast<long>(NumSynthesisPortModes());
  MFEM_ASSERT(n_port_modes <= GetReducedDimension(),
              "More lumped port modes than PROM basis vectors; basis is inconsistent!");
  // Wave-port basis vectors come right after the lumped-port rows; count how many were
  // actually added (real + imaginary parts each count separately, see
  // AddWavePortModesForSynthesis → UpdatePROM).
  long n_waveport_rows = 0;
  for (long j = n_port_modes; j < static_cast<long>(v_node_label.size()); j++)
  {
    if (v_node_label[j].starts_with("waveport_"))
    {
      n_waveport_rows++;
    }
    else
    {
      break;
    }
  }
  // The scan above assumes the wave-port rows form one contiguous block directly after
  // the lumped-port rows (AddWavePortModesForSynthesis runs immediately after
  // AddLumpedPortModesForSynthesis, before any HDM sample). Verify no waveport_ label
  // appears later, which would mean the block was split and undercounted. Row existence is
  // independent of Active: an inactive included port is still an unloaded synthesis node.
  for (long j = n_port_modes + n_waveport_rows; j < static_cast<long>(v_node_label.size());
       j++)
  {
    MFEM_VERIFY(v_node_label[j].rfind("waveport_", 0) != 0,
                "Wave-port basis rows are not contiguous after the lumped-port rows!");
  }
  for (long j = 0; j < n_port_modes + n_waveport_rows; j++)
  {
    v_conc[j] = orth_R(j, j);
  }
  return v_conc;
}

void RomOperator::ComputeEigenvalueEstimateErrors(
    const Units &units, std::vector<EigenvalueEstimate> &estimates) const
{
  // Evaluate each synthesized eigenpair on the HDM, following the eigensolver residual
  // conventions (cf. QuasiNewtonSolver::GetResidualNorm / GetBackwardScaling):
  //   error_abs  = ‖(K + iωC − ω²M + A2(ω)) u‖₂ / ‖u‖₂,
  //   error_bkwd = error_abs / (‖K‖₂ + |ω|‖C‖₂ + |ω|²‖M‖₂),
  // with ω the complex eigenfrequency in nondimensional angular units and u = V·y the
  // prolongation of the eigenvector's basis block. The frequency-dependent A2(ω) — wave
  // ports, second-order farfield ABC, the terms of SurfaceTerms — is evaluated exactly
  // at complex ω via SpaceOperator::GetExtraSystemMatrix, so this also validates the
  // rational dispersion fit content that the aux rows encode. The aux entries of the
  // eigenvector have no HDM image and are dropped from the prolongation; for a converged
  // physical mode their rational contribution is reproduced by the true A2(ω), while for
  // a spurious aux-dominated root the truncated u cannot satisfy the HDM equation and the
  // backward error is O(1). The wave-port modal correction W is included via
  // GetExtraSystemOperator (not GetExtraSystemMatrix) so the residual accounts for it.
  // Collective on the space communicator.
  if (estimates.empty() || V.empty())
  {
    return;
  }
  MPI_Comm comm = space_op.GetComm();
  const std::size_t n_basis = V.size();

  // The synthesized matrices are the reduced pencil conjugated by the diagonal port
  // scaling v_d (CalculateNormalizedPROMMatrices: L⁻¹ = h⁻¹·v_d·Kr·v_d etc., with
  // v_conc(j) = orth_R(j,j) on the port rows and 1 elsewhere). An eigenvector y of the
  // synthesized pencil therefore corresponds to reduced-basis coordinates
  // y_reduced = v_conc ∘ y.
  const Eigen::VectorXd v_conc = GetSynthesisPortScaling();

  // Spectral norms of the ω-independent operators (SLEPc/ARPACK use these for backward
  // scaling too). Computed once.
  const double normK = linalg::SpectralNorm(comm, *K, K->IsReal());
  const double normC = C ? linalg::SpectralNorm(comm, *C, C->IsReal()) : 0.0;
  const double normM = linalg::SpectralNorm(comm, *M, M->IsReal());

  ComplexVector u(K->Width()), res(K->Width());
  u.UseDevice(true);
  res.UseDevice(true);
  const double freq_to_omega_nd =
      2.0 * std::numbers::pi * units.Nondimensionalize<Units::ValueType::FREQUENCY>(1.0);
  std::string unavailable, inaccurate;
  for (auto &est : estimates)
  {
    // Physical complex frequency f (GHz) → nondimensional complex angular frequency.
    // Palace's driven/eigenmode time convention is e^{iωt}: a decaying mode (positive
    // Im{f} in eig.csv) has eigenfrequency ω = 2π(Re{f} + i·Im{f})·tc.
    const std::complex<double> omega(freq_to_omega_nd * est.freq_re_GHz,
                                     freq_to_omega_nd * est.freq_im_GHz);
    est.errors_available = true;  // Unless a wave port mode does not converge, below

    // Prolongate the basis block: u = Σ_j (v_conc_j y_j) V[j] (V real, y complex; the
    // v_conc factor undoes the port-row scaling baked into the synthesized pencil).
    const auto m = std::min(n_basis, static_cast<std::size_t>(est.eigvec.size()));
    std::vector<std::complex<double>> y(m);
    for (std::size_t j = 0; j < m; j++)
    {
      y[j] = v_conc[static_cast<long>(j)] * est.eigvec(j);
    }
    linalg::LinearCombination(std::span(V).first(m), y, u);
    const double unorm = linalg::Norml2(comm, u);
    if (unorm == 0.0)
    {
      // Pure aux-state root: no basis content at all; flag with an O(1) sentinel since
      // the mode has no HDM representation.
      est.error_abs = est.error_bkwd = 1.0;
      continue;
    }

    // Outside a table of the conductor terms, or where the first-order continuation of
    // their conductivity is inaccurate, the residual does not measure the error.
    if (permittivity::GetConductorTermAccuracy(conductor_terms, omega) !=
        permittivity::ConductorTermAccuracy::ACCURATE)
    {
      est.errors_available = false;
      est.error_abs = est.error_bkwd = std::numeric_limits<double>::quiet_NaN();
      inaccurate +=
          fmt::format("\n f = {:+.6e} {:+.6e}i GHz", est.freq_re_GHz, est.freq_im_GHz);
      continue;
    }

    // The frequency-dependent boundary terms at complex ω (null when absent), including
    // the wave-port modal correction W (GetExtraSystemOperator, not GetExtraSystemMatrix).
    // Without a wave port mode at ω there is no residual: the errors are not evaluated.
    auto A2_omega = space_op.TryGetExtraSystemOperator(omega, Operator::DIAG_ZERO);
    if (!A2_omega.available)
    {
      est.errors_available = false;
      est.error_abs = est.error_bkwd = std::numeric_limits<double>::quiet_NaN();
      unavailable += fmt::format("\n f = {:+.6e} {:+.6e}i GHz: wave port {:d} has {:d} of "
                                 "{:d} modes",
                                 est.freq_re_GHz, est.freq_im_GHz, A2_omega.port_idx,
                                 A2_omega.num_converged, A2_omega.requested);
      continue;
    }

    // res = (K + iωC − ω²M) u.
    K->Mult(u, res);
    if (C)
    {
      C->AddMult(u, res, 1i * omega);
    }
    M->AddMult(u, res, -omega * omega);
    if (A2_omega.A2)
    {
      A2_omega.A2->AddMult(u, res, 1.0);
    }

    est.error_abs = linalg::Norml2(comm, res) / unorm;
    const double t = std::abs(omega);
    est.error_bkwd = est.error_abs / (normK + t * normC + t * t * normM);
  }
  if (!unavailable.empty())
  {
    Mpi::Warning(comm,
                 "Errors of synthesized-system eigenvalue estimates not evaluated (NaN), "
                 "as a wave port mode did not converge at the complex frequency:{}\n",
                 unavailable);
  }
  if (!inaccurate.empty())
  {
    Mpi::Warning(comm,
                 "Errors of synthesized-system eigenvalue estimates not evaluated (NaN), "
                 "as the conductor permittivity terms are not accurate at the complex "
                 "frequency: outside a TabulatedConductivity table, or at Q < 10 or above "
                 "the gap frequency 2Δ/h of a MattisBardeen term, for the first-order "
                 "continuation of the conductivity:{}\n",
                 inaccurate);
  }
}

}  // namespace palace
