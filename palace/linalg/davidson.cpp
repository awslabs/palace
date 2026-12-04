// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "davidson.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <fmt/format.h>
#include <mfem.hpp>
#include "linalg/rap.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// Experimental parameter from the environment of the root process.
double GetEnv(MPI_Comm comm, const char *name, double value)
{
  if (Mpi::Root(comm))
  {
    if (const char *s = std::getenv(name))
    {
      value = std::atof(s);
    }
  }
  Mpi::Broadcast(1, &value, 0, comm);
  return value;
}

void InitVector(ComplexVector &x, int n)
{
  if (x.Size() != n)
  {
    x.SetSize(n);
    x.UseDevice(true);
  }
}

}  // namespace

DavidsonEigenSolver::DavidsonEigenSolver(MPI_Comm comm, int print,
                                         std::unique_ptr<EigenvalueSolver> &&krylov,
                                         const mfem::Array<int> &dbc_tdof_list)
  : comm(comm), print(print), krylov(std::move(krylov)), dbc_tdof_list(dbc_tdof_list)
{
  keep = GetEnv(comm, "PALACE_EIGC_KEEP", keep);
  skip_tol = GetEnv(comm, "PALACE_EIGC_SKIP", skip_tol);
  shift_mode = static_cast<int>(GetEnv(comm, "PALACE_EIGC_SHIFT", shift_mode));
  stall = GetEnv(comm, "PALACE_EIGC_STALL", stall);
  track_mode = static_cast<int>(GetEnv(comm, "PALACE_EIGC_TRACK", track_mode));
  keep_rule = static_cast<int>(GetEnv(comm, "PALACE_EIGC_KEEPRULE", keep_rule));
  debug = static_cast<int>(GetEnv(comm, "PALACE_EIGC_DEBUG", debug));
  this->print = std::max(print, debug);
  side_test = static_cast<int>(GetEnv(comm, "PALACE_EIGC_SIDE", side_test));
  look_ahead = static_cast<int>(GetEnv(comm, "PALACE_EIGC_LOOK", look_ahead));
  certify = static_cast<int>(GetEnv(comm, "PALACE_EIGC_CERTIFY", certify));
}

void DavidsonEigenSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &M,
                                       ScaleType type)
{
  terms.resize(2);
  terms[0].A = &K;
  terms[1].A = &M;
  quadratic = false;
  if (krylov)
  {
    krylov->SetOperators(K, M, type);
  }
}

void DavidsonEigenSolver::SetOperators(const ComplexOperator &K, const ComplexOperator &C,
                                       const ComplexOperator &M, ScaleType type)
{
  terms.resize(3);
  terms[0].A = &K;
  terms[1].A = &C;
  terms[2].A = &M;
  quadratic = true;
  if (krylov)
  {
    krylov->SetOperators(K, C, M, type);
  }
}

void DavidsonEigenSolver::SetLinearSolver(ComplexKspSolver &ksp)
{
  opInv = &ksp;
  if (krylov)
  {
    krylov->SetLinearSolver(ksp);
  }
}

void DavidsonEigenSolver::SetDivFreeProjector(const DivFreeSolver<ComplexVector> &divfree)
{
  if (krylov)
  {
    krylov->SetDivFreeProjector(divfree);
  }
}

void DavidsonEigenSolver::SetBMat(const Operator &B)
{
  opB = &B;
  if (krylov)
  {
    krylov->SetBMat(B);
  }
}

double DavidsonEigenSolver::GetScalingGamma() const
{
  return krylov ? krylov->GetScalingGamma() : 1.0;
}

double DavidsonEigenSolver::GetScalingDelta() const
{
  return krylov ? krylov->GetScalingDelta() : 1.0;
}

void DavidsonEigenSolver::SetNumModes(int num_eig, int num_vec)
{
  nev = num_eig;
  // At least 20 vectors beyond the requested eigenpairs (the default of the Krylov solvers
  // is 15 below 6 eigenpairs; measured with 10 / 20 / 40: 0 to 18% more, 0 to 26% fewer
  // preconditioner cycles than with 20).
  max_size = std::max(num_vec, nev + 20);
  if (krylov)
  {
    krylov->SetNumModes(num_eig, num_vec);
  }
}

void DavidsonEigenSolver::SetTol(double tol_)
{
  tol = tol_;
  if (krylov)
  {
    krylov->SetTol(tol_);
  }
}

void DavidsonEigenSolver::SetMaxIter(int max_it_)
{
  max_it = max_it_;
  if (krylov)
  {
    krylov->SetMaxIter(max_it_);
  }
}

void DavidsonEigenSolver::SetWhichEigenpairs(WhichType type)
{
  if (krylov)
  {
    krylov->SetWhichEigenpairs(type);
  }
}

void DavidsonEigenSolver::SetShiftInvert(std::complex<double> s, bool precond)
{
  sigma = tau = s;
  if (krylov)
  {
    krylov->SetShiftInvert(s, precond);
  }
}

void DavidsonEigenSolver::SetTarget(std::complex<double> t)
{
  tau = t;
  if (krylov && krylov->SupportsTarget())
  {
    krylov->SetTarget(t);
  }
}

void DavidsonEigenSolver::ResetInitialSpace()
{
  if (krylov)
  {
    krylov->ResetInitialSpace();
  }
}

void DavidsonEigenSolver::SetInitialSpace(const ComplexVector &v)
{
  if (krylov)
  {
    krylov->SetInitialSpace(v);
  }
}

void DavidsonEigenSolver::SetInitialSpaceBlocks(const ComplexVector &v,
                                                const ComplexVector &v_lambda)
{
  if (krylov)
  {
    krylov->SetInitialSpaceBlocks(v, v_lambda);
  }
}

void DavidsonEigenSolver::SetLinearSolverRelaxation(double c)
{
  if (krylov)
  {
    krylov->SetLinearSolverRelaxation(c);
  }
}

void DavidsonEigenSolver::SetFirstCycleLinearSolverTol(double tol_)
{
  if (krylov)
  {
    krylov->SetFirstCycleLinearSolverTol(tol_);
  }
}

void DavidsonEigenSolver::SetWarmStart(bool warm)
{
  if (krylov)
  {
    krylov->SetWarmStart(warm);
  }
}

void DavidsonEigenSolver::SetConvergenceCheckInterval(int k)
{
  if (krylov)
  {
    krylov->SetConvergenceCheckInterval(k);
  }
}

void DavidsonEigenSolver::SetEigenvalueEstimates(
    const std::vector<std::complex<double>> &lambda)
{
  if (krylov)
  {
    krylov->SetEigenvalueEstimates(lambda);
  }
}

void DavidsonEigenSolver::SetMinQualityFactor(double q)
{
  q_min = q;
  if (krylov)
  {
    krylov->SetMinQualityFactor(q);
  }
}

bool DavidsonEigenSolver::BeyondTarget(std::complex<double> l) const
{
  if (!std::isfinite(l.real()) || !std::isfinite(l.imag()))
  {
    return false;
  }
  if (!quadratic)
  {
    return (tau.real() >= 0.0) ? (l.real() >= tau.real()) : (l.real() <= tau.real());
  }
  return (tau.imag() < 0.0) ? (l.imag() <= tau.imag()) : (l.imag() >= tau.imag());
}

bool DavidsonEigenSolver::Candidate(std::complex<double> l) const
{
  // On the other side of the target: at least half of the target in ω² (the eigenvalues are
  // ω² for the linear problem and i ω for the quadratic one), and inside the quality factor
  // bounds of the search region, which a Ritz pair of an eigenpair next to the target
  // satisfies (the components of eigenvectors far below move its Ritz value along the real
  // axis of ω², not into the damped region).
  if (BeyondTarget(l))
  {
    return true;
  }
  if (side_test == 0 || !std::isfinite(l.real()) || !std::isfinite(l.imag()))
  {
    return false;
  }
  if (!quadratic)
  {
    return (tau.real() >= 0.0) ? (l.real() >= 0.5 * tau.real())
                               : (l.real() <= 0.5 * tau.real());
  }
  return InQualityRegion(l) &&
         ((tau.imag() < 0.0) ? (l.imag() <= std::sqrt(0.5) * tau.imag())
                             : (l.imag() >= std::sqrt(0.5) * tau.imag()));
}

bool DavidsonEigenSolver::InQualityRegion(std::complex<double> l) const
{
  // Quality factor bounds of the search region of the SLEPc solvers (see
  // SlepcEigenvalueSolver::Customize).
  if (!quadratic || tau.imag() < 0.0 || !(q_min > 0.5))
  {
    return true;
  }
  constexpr double q_grow = 10.0;
  const double a = 0.5 / std::sqrt(q_min * q_min - 0.25);
  const double b = 0.5 / std::sqrt(q_grow * q_grow - 0.25);
  return l.real() >= -a * l.imag() && l.real() <= b * l.imag();
}

bool DavidsonEigenSolver::InRegion(std::complex<double> l) const
{
  return BeyondTarget(l) && InQualityRegion(l);
}

double DavidsonEigenSolver::Distance(std::complex<double> l) const
{
  if (!std::isfinite(l.real()) || !std::isfinite(l.imag()))
  {
    return mfem::infinity();
  }
  return quadratic ? std::abs(l.imag() - tau.imag()) : std::abs(l.real() - tau.real());
}

std::complex<double> DavidsonEigenSolver::Coefficient(int k, std::complex<double> l) const
{
  if (k == 0)
  {
    return 1.0;
  }
  return quadratic ? ((k == 1) ? l : l * l) : -l;
}

std::complex<double> DavidsonEigenSolver::Root(const std::complex<double> *a,
                                               std::complex<double> l) const
{
  if (!quadratic)
  {
    return a[0] / a[1];
  }
  const auto s = std::sqrt(a[1] * a[1] - 4.0 * a[2] * a[0]);
  const auto l1 = (-a[1] + s) / (2.0 * a[2]), l2 = (-a[1] - s) / (2.0 * a[2]);
  return (std::abs(l1 - l) <= std::abs(l2 - l)) ? l1 : l2;
}

void DavidsonEigenSolver::Apply(int k, const ComplexVector &z, ComplexVector &p,
                                ComplexVector &q) const
{
  const auto &T = terms[k];
  auto tick =
      Tally((k == 0) ? OP_K : ((k + 1 == static_cast<int>(terms.size())) ? OP_M : OP_C));
  if (!T.split)
  {
    T.A->Mult(z, p);
    return;
  }
  if (const auto *Ar = T.A->Real())
  {
    Ar->Mult(z.Real(), p.Real());
    Ar->Mult(z.Imag(), p.Imag());
  }
  else
  {
    p = 0.0;
  }
  const auto *Ai = T.A->Imag();
  Ai->Mult(z.Real(), q.Real());
  Ai->Mult(z.Imag(), q.Imag());
}

void DavidsonEigenSolver::ApplyAll(const ComplexVector &z, bool ritz)
{
  const int nt = terms.size();
  if (!one_prolongation)
  {
    for (int k = 0; k < nt; k++)
    {
      auto &T = terms[k];
      Apply(k, z, ritz ? T.xp : T.tp, ritz ? T.xq : T.tq);
    }
    return;
  }
  auto tick = Tally(OP_K, nt);
  std::vector<const Operator *> A;
  std::vector<ComplexVector *> y;
  for (auto &T : terms)
  {
    const auto &local = static_cast<const ComplexParOperator *>(T.A)->LocalOperator();
    if (const auto *Ar = local.Real())
    {
      A.push_back(Ar);
      y.push_back(ritz ? &T.xp : &T.tp);
    }
    else
    {
      (ritz ? T.xp : T.tp) = 0.0;
    }
    if (T.split)
    {
      A.push_back(local.Imag());
      y.push_back(ritz ? &T.xq : &T.tq);
    }
  }
  static_cast<const ComplexParOperator *>(terms[0].A)->MultLocal(A, z, y);
}

void DavidsonEigenSolver::Precondition(const ComplexVector &r, ComplexVector &t) const
{
  auto tick = Tally(PC);
  if (pc)
  {
    pc(r, t);
  }
  else
  {
    opInv->MultPreconditioner(r, t);
  }
}

std::complex<double> DavidsonEigenSolver::Residual(std::complex<double> l,
                                                   const ComplexVector &x, ComplexVector &r)
{
  // xᴴ Aₖ x from the images of x: the root of xᴴ T(l) x is the Ritz value of x, without the
  // rounding errors of the projected matrices.
  const int nt = terms.size();
  const std::complex<double> I(0.0, 1.0);
  std::vector<const ComplexVector *> W = {&x};
  ApplyAll(x, true);
  for (const auto &T : terms)
  {
    W.push_back(&T.xp);
    if (T.split)
    {
      W.push_back(&T.xq);
    }
  }
  dots.resize(W.size());
  {
    auto tick = Tally(DOTS, W.size());
    linalg::LocalBlockDot(V, 0, W, nullptr, dots.data());
    Mpi::GlobalSum(static_cast<int>(dots.size()), dots.data(), comm);
  }
  x_norm = std::sqrt(dots[0].real());
  std::complex<double> a[3];
  for (int k = 0, iw = 1; k < nt; k++)
  {
    a[k] = dots[iw++];
    if (terms[k].split)
    {
      a[k] += I * dots[iw++];
    }
  }
  const auto root = Root(a, l);
  if (std::isfinite(root.real()) && std::isfinite(root.imag()))
  {
    l = root;
  }
  Assemble(l, r);
  return l;
}

void DavidsonEigenSolver::Assemble(std::complex<double> l, ComplexVector &r) const
{
  const int nt = terms.size();
  const std::complex<double> I(0.0, 1.0);
  auto tick = Tally(OTHER, nt);
  for (int k = 0; k < nt; k++)
  {
    const auto &T = terms[k];
    const auto c = Coefficient(k, l);
    if (k == 0)
    {
      r = T.xp;
    }
    else
    {
      r.AXPY(c, T.xp);
    }
    if (T.split)
    {
      r.AXPY(I * c, T.xq);
    }
  }
}

std::complex<double> DavidsonEigenSolver::RayleighFunctional(std::complex<double> l,
                                                             const ComplexVector &x)
{
  // The root of wᴴ T(l) x = 0 nearest to l, with the left eigenvector w, which is the
  // conjugate of x for (complex) symmetric operators: its error is of second order in that
  // of x. With w = x, the error is of first order unless the operators are Hermitian; it is
  // used for the other problems, and when xᵀ M x nearly vanishes (as for a complex
  // combination of the eigenvectors of a degenerate eigenvalue).
  const int nt = terms.size();
  const std::complex<double> I(0.0, 1.0);
  std::vector<const ComplexVector *> W = {&x};
  for (const auto &T : terms)
  {
    W.push_back(&T.xp);
    if (T.split)
    {
      W.push_back(&T.xq);
    }
  }
  const int nw = W.size();
  std::vector<std::complex<double>> d(2 * nw);
  {
    auto tick = Tally(DOTS, 2 * nw);
    linalg::LocalBlockDot(V, 0, W, nullptr, d.data());
    if (x_conj.Size() != x.Size())
    {
      x_conj.SetSize(x.Size());
      x_conj.UseDevice(true);
    }
    x_conj = x;
    x_conj.Conj();
    W[0] = &x_conj;
    linalg::LocalBlockDot(V, 0, W, nullptr, d.data() + nw);
    Mpi::GlobalSum(2 * nw, d.data(), comm);
  }
  std::complex<double> a[2][3];
  for (int s = 0; s < 2; s++)
  {
    for (int k = 0, iw = 1; k < nt; k++)
    {
      a[s][k] = d[s * nw + iw++];
      if (terms[k].split)
      {
        a[s][k] += I * d[s * nw + iw++];
      }
    }
  }
  const bool two_sided =
      (symmetric && 2.0 * std::abs(a[1][nt - 1]) >= std::abs(a[0][nt - 1]));
  return Root(a[two_sided ? 1 : 0], l);
}

double DavidsonEigenSolver::StartExpansion(ComplexVector &t)
{
  MFEM_VERIFY(!pending, "The search space has a pending vector!");
  linalg::SetSubVector(t, dbc_tdof_list, 0.0);
  h_start.resize(m + 1);
  auto tick = Tally(DOTS, m);
  linalg::LocalBlockDot(V, m, {&t}, h_start.data(), &h_start[m]);
  Mpi::GlobalSum(m + 1, h_start.data(), comm);
  return std::sqrt(h_start[m].real());
}

bool DavidsonEigenSolver::Expand(ComplexVector &t, double norm)
{
  MFEM_VERIFY(!pending && m < static_cast<int>(V.size()), "Search space is full!");
  const int nt = terms.size();
  const std::complex<double> I(0.0, 1.0);

  // Gram-Schmidt: the coefficients of the first sweep are subtracted, the operators are
  // applied to the result, and one sweep gives the coefficients of the second
  // orthogonalization and the projections of the images. The second subtraction is left
  // for Finish; its effect on the images is accounted for with the projected matrices.
  // The sweep is repeated when the second one still removes more than half of the squared
  // norm (Daniel, Gragg, Kaufman and Stewart).
  std::vector<const ComplexVector *> W;
  int nw = 0;
  double nu2 = 0.0;
  for (int pass = 0;; pass++)
  {
    {
      auto tick = Tally(SUBTRACT, m);
      linalg::MultiSubtract(V, m, t, h_start.data(), 1.0);
    }
    W = {&t};
    ApplyAll(t, false);
    for (const auto &T : terms)
    {
      W.push_back(&T.tp);
      if (T.split)
      {
        W.push_back(&T.tq);
      }
    }
    nw = W.size();
    dots.resize((m + 1) * nw);
    {
      auto tick = Tally(DOTS, m);
      linalg::LocalBlockDot(V, m, W, dots.data(), dots.data() + m * nw);
      Mpi::GlobalSum(static_cast<int>(dots.size()), dots.data(), comm);
    }
    const double gtt = dots[m * nw].real();
    if (!(gtt > 1.0e-20 * norm * norm))
    {
      return false;
    }
    double hh = 0.0;
    for (int j = 0; j < m; j++)
    {
      hh += std::norm(dots[j]);
    }
    nu2 = gtt - hh;
    if (2.0 * nu2 >= gtt)
    {
      break;
    }
    if (pass == 2)
    {
      return false;
    }
    std::copy(dots.begin(), dots.begin() + m, h_start.begin());
    num_reorth++;
  }

  // Row and column of v = (t - V h) / ν in the projected matrices, with a = Vᴴ A t,
  // bⱼ = tᴴ A V[j] and tᴴ A t.
  Eigen::Map<const Eigen::VectorXcd> hv(dots.data(), m);
  const double nu = std::sqrt(nu2);
  for (int k = 0, iw = 1; k < nt; k++)
  {
    auto &T = terms[k];
    Eigen::VectorXcd a = Eigen::Map<const Eigen::VectorXcd>(dots.data() + m * iw, m);
    Eigen::VectorXcd b = a.conjugate();
    std::complex<double> att = dots[m * nw + iw];
    iw++;
    if (T.split)
    {
      Eigen::Map<const Eigen::VectorXcd> cq(dots.data() + m * iw, m);
      a += I * cq;
      b += I * cq.conjugate();
      att += I * dots[m * nw + iw];
      iw++;
    }
    if (!symmetric)
    {
      std::vector<std::complex<double>> bb(m);
      {
        auto tick = Tally(DOTS, m);
        linalg::LocalMultiDot(T.AV, m, t, nullptr, bb.data(), nullptr);
        Mpi::GlobalSum(m, bb.data(), comm);
      }
      for (int j = 0; j < m; j++)
      {
        b(j) = std::conj(bb[j]);
      }
    }
    const Eigen::MatrixXcd Hm = T.H.topLeftCorner(m, m);
    const Eigen::VectorXcd Hh = Hm * hv;
    T.H.col(m).head(m) = (a - Hh) / nu;
    T.H.row(m).head(m) = (b.transpose() - hv.adjoint() * Hm) / nu;
    T.H(m, m) = (att - hv.dot(a) - b.cwiseProduct(hv).sum() + hv.dot(Hh)) / nu2;
    if (!symmetric)
    {
      // Image of the new vector.
      auto tick = Tally(SUBTRACT, m);
      linalg::MultiSubtract(T.AV, m, T.tp, hv.data(), 1.0 / nu);
      T.AV[m].Real().Swap(T.tp.Real());
      T.AV[m].Imag().Swap(T.tp.Imag());
    }
  }
  h_pend = hv;
  nu_pend = nu;
  t.Real().Swap(t_pend.Real());
  t.Imag().Swap(t_pend.Imag());
  pending = true;
  return true;
}

void DavidsonEigenSolver::Finish(const std::complex<double> *y, ComplexVector *x)
{
  std::vector<std::complex<double>> c(m);
  for (int j = 0; y && j < m; j++)
  {
    c[j] = -y[j];
  }
  if (!pending)
  {
    if (y)
    {
      auto tick = Tally(COMBINE, m);
      *x = 0.0;
      linalg::MultiSubtract(V, m, *x, c.data(), 1.0);
    }
    return;
  }
  InitVector(V[m], t_pend.Size());
  if (y)
  {
    // One pass: the pending vector loses its components in V and is normalized, and x is
    // combined from V and from it.
    auto tick = Tally(COMBINE, m);
    *x = 0.0;
    linalg::MultiSubtract(V, m, t_pend, h_pend.data(), 1.0 / nu_pend, x, c.data(), -y[m],
                          1.0, 1024);
  }
  else
  {
    auto tick = Tally(SUBTRACT, m);
    linalg::MultiSubtract(V, m, t_pend, h_pend.data(), 1.0 / nu_pend);
  }
  V[m].Real().Swap(t_pend.Real());
  V[m].Imag().Swap(t_pend.Imag());
  m++;
  pending = false;
}

void DavidsonEigenSolver::SolveProjected()
{
  // Dense shift-and-invert of the projected problem: with l = σ + 1 / θ,
  //   (K - σ M)⁻¹ M y = θ y , or
  //   (θ² A₀ + θ A₁ + A₂) y = 0 , A₀ = K + σ C + σ² M , A₁ = C + 2 σ M , A₂ = M ,
  // the latter through the companion matrix with eigenvectors [θ y; y].
  {
    auto tick = Tally(DENSE);
    const int mp = m + pending;
    const auto K = terms.front().H.topLeftCorner(mp, mp);
    const auto M = terms.back().H.topLeftCorner(mp, mp);
    Eigen::MatrixXcd S;
    if (!quadratic)
    {
      S = (K - sigma * M).partialPivLu().solve(M);
    }
    else
    {
      const auto C = terms[1].H.topLeftCorner(mp, mp);
      Eigen::PartialPivLU<Eigen::MatrixXcd> lu(K + sigma * C + (sigma * sigma) * M);
      S = Eigen::MatrixXcd::Zero(2 * mp, 2 * mp);
      S.topLeftCorner(mp, mp) = -lu.solve(C + (2.0 * sigma) * M);
      S.topRightCorner(mp, mp) = -lu.solve(M);
      S.bottomLeftCorner(mp, mp).setIdentity();
    }
    Eigen::ComplexEigenSolver<Eigen::MatrixXcd> es(S);
    MFEM_VERIFY(es.info() == Eigen::Success, "Projected eigenvalue problem solve failed!");
    const int num_ritz = S.rows();
    std::vector<std::complex<double>> l(num_ritz);
    for (int j = 0; j < num_ritz; j++)
    {
      l[j] = sigma + 1.0 / es.eigenvalues()(j);
    }
    std::vector<int> perm(num_ritz);
    std::iota(perm.begin(), perm.end(), 0);
    std::stable_sort(perm.begin(), perm.end(),
                     [&](int i, int j)
                     {
                       const bool in_i = Candidate(l[i]), in_j = Candidate(l[j]);
                       return (in_i != in_j) ? in_i : Distance(l[i]) < Distance(l[j]);
                     });
    ritz.resize(num_ritz);
    Y.resize(mp, num_ritz);
    for (int j = 0; j < num_ritz; j++)
    {
      const auto z = es.eigenvectors().col(perm[j]);
      ritz[j] = l[perm[j]];
      if (!quadratic)
      {
        Y.col(j) = z;
      }
      else
      {
        Y.col(j) = (z.head(mp).norm() >= z.tail(mp).norm()) ? z.head(mp) : z.tail(mp);
      }
      Y.col(j).normalize();
    }
  }
  MarkAccepted();
}

bool DavidsonEigenSolver::FollowProjected(std::complex<double> &l, Eigen::VectorXcd &y)
{
  // Inverse iteration for the projected problem T(l) y = 0 from the Ritz pair of the
  // previous iteration (Newton's method for the pair, with the normalization eᴴ y = 1 for
  // the start vector e): the pair found is taken if its Ritz vector continues the start
  // vector and its residual is at the rounding level of the projected matrices.
  auto tick = Tally(DENSE);
  const int mp = m + pending, nt = terms.size();
  const Eigen::VectorXcd e = [&]()
  {
    Eigen::VectorXcd e0 = Eigen::VectorXcd::Zero(mp);
    e0.head(std::min<int>(y.size(), mp)) = y.head(std::min<int>(y.size(), mp));
    return Eigen::VectorXcd(e0.normalized());
  }();
  if (!std::isfinite(l.real()) || !std::isfinite(l.imag()) || !(e.norm() > 0.0))
  {
    return false;
  }
  Eigen::MatrixXcd T(mp, mp), Tp(mp, mp);
  auto Form = [&](std::complex<double> s)
  {
    T.setZero();
    Tp.setZero();
    for (int k = 0; k < nt; k++)
    {
      const auto H = terms[k].H.topLeftCorner(mp, mp);
      T += Coefficient(k, s) * H;
      if (k > 0)
      {
        Tp += (quadratic ? ((k == 1) ? 1.0 : 2.0 * s) : -1.0) * H;
      }
    }
  };
  Eigen::VectorXcd u = e;
  std::complex<double> s = l;
  bool converged = false;
  for (int it = 0; it < 10 && !converged; it++)
  {
    Form(s);
    const Eigen::VectorXcd z = T.partialPivLu().solve(Tp * u);
    const auto d = e.dot(u) / e.dot(z);
    if (!std::isfinite(d.real()) || !std::isfinite(d.imag()))
    {
      // T(s) is singular to working precision: s is the Ritz value.
      break;
    }
    u = z.normalized();
    converged = (std::abs(d) <= 4.0 * std::numeric_limits<double>::epsilon() * std::abs(s));
    s -= d;
  }
  Form(s);
  double scale = 0.0;
  for (int k = 0; k < nt; k++)
  {
    scale += std::abs(Coefficient(k, s)) * terms[k].H.topLeftCorner(mp, mp).norm();
  }
  const bool found =
      std::norm(e.dot(u)) > 0.5 &&
      (T * u).norm() <= 1.0e3 * std::numeric_limits<double>::epsilon() * scale;
  // A pair which is not a candidate any more is not followed (a Ritz value which goes down
  // towards zero is that of a gradient). A pair which is, for more than half, in the span
  // of the accepted vectors may be one of them: it is not followed either (all the Ritz
  // pairs are computed and those of the accepted vectors marked).
  if (!found || !Candidate(s) || OutsideAccepted(u) < std::sqrt(0.5))
  {
    return false;
  }
  l = s;
  y = u;
  return true;
}

double DavidsonEigenSolver::OutsideAccepted(const Eigen::VectorXcd &y) const
{
  // Norm of the component of y / ‖y‖ which is orthogonal to the accepted vectors.
  if (accepted.empty())
  {
    return 1.0;
  }
  const int len = y.size(), k = accepted.size();
  Eigen::MatrixXcd Ya(len, k);
  for (int j = 0; j < k; j++)
  {
    Ya.col(j) = accepted[j].y.head(len);
  }
  const Eigen::MatrixXcd Qa = Eigen::HouseholderQR<Eigen::MatrixXcd>(Ya).householderQ() *
                              Eigen::MatrixXcd::Identity(len, std::min(len, k));
  return (y - Qa * (Qa.adjoint() * y)).norm() / y.norm();
}

void DavidsonEigenSolver::MarkAccepted()
{
  // The Ritz pairs of the accepted vectors: as many as there are, on the side of the target
  // of the search, with the largest projections on their span (for a multiple eigenvalue,
  // the Ritz vectors are arbitrary combinations of an accepted vector and the others).
  auto tick = Tally(DENSE, 0);
  const int mp = Y.rows(), num_ritz = Y.cols();
  is_accepted.assign(num_ritz, false);
  if (accepted.empty())
  {
    return;
  }
  const int k = accepted.size();
  Eigen::MatrixXcd Ya(mp, k);
  for (int j = 0; j < k; j++)
  {
    Ya.col(j) = accepted[j].y.head(mp);
  }
  const Eigen::MatrixXcd Qa = Eigen::HouseholderQR<Eigen::MatrixXcd>(Ya).householderQ() *
                              Eigen::MatrixXcd::Identity(mp, k);
  std::vector<std::pair<double, int>> proj;
  for (int j = 0; j < num_ritz; j++)
  {
    if (Candidate(ritz[j]))
    {
      proj.emplace_back(-(Qa.adjoint() * Y.col(j)).squaredNorm(), j);
    }
  }
  std::sort(proj.begin(), proj.end());
  for (int j = 0; j < std::min<int>(k, proj.size()); j++)
  {
    is_accepted[proj[j].second] = true;
  }
}

void DavidsonEigenSolver::Restart(const Eigen::VectorXcd *y_first, const ComplexVector &x)
{
  // New basis: the Ritz vector worked on, the accepted vectors, then the candidate Ritz
  // vectors nearest to the target which are not among them, for a fraction of the
  // dimensions which the accepted vectors do not use. (PALACE_EIGC_KEEPRULE=0: up to that
  // fraction of the maximum dimension, at least one more than the accepted and the
  // missing eigenpairs. On the 12-mode production case at 3072 ranks keeping 20 instead
  // of 20 to 25 of 40 vectors needs 7% fewer iterations, on a 5-mode case 10% fewer; on a
  // 6-mode case with eigenvalues at 3 to 5 times the target 13 to 45% more.)
  MFEM_VERIFY(!pending, "The search space has a pending vector!");
  const int phase0 = phase;
  phase = RESTART;
  const int nt = terms.size();
  const std::complex<double> I(0.0, 1.0);
  const int num_acc = accepted.size();
  const int num_in = std::count_if(accepted.begin(), accepted.end(),
                                   [this](const auto &a) { return InRegion(a.l); });
  const int k =
      std::clamp((keep_rule > 0) ? num_acc + static_cast<int>(keep * (max_size - num_acc))
                                 : std::max(static_cast<int>(keep * max_size),
                                            num_acc + std::max(nev - num_in, 0) + 1),
                 num_acc + 1, m);
  Eigen::MatrixXcd Yk(m, k);
  int j = 0, first = -1;
  if (y_first)
  {
    // The Ritz vector which is the given one, if any, is not taken twice.
    Yk.col(j++) = *y_first;
    double best = 0.5;
    for (int i = 0; i < Y.cols(); i++)
    {
      if (const double o = std::norm(y_first->dot(Y.col(i))); o > best)
      {
        best = o;
        first = i;
      }
    }
  }
  for (const auto &a : accepted)
  {
    if (j < k)
    {
      Yk.col(j++) = a.y.head(m);
    }
  }
  for (int i = 0; i < Y.cols() && j < k; i++)
  {
    if (!is_accepted[i] && i != first)
    {
      Yk.col(j++) = Y.col(i);
    }
  }

  // Orthonormal basis of these coefficient vectors, the first of them kept.
  Eigen::MatrixXcd Q(m, j);
  int r = 0;
  Eigen::MatrixXcd Rest = Yk.leftCols(j);
  if (y_first)
  {
    Q.col(0) = Yk.col(0).normalized();
    r = 1;
    Rest = Yk.middleCols(1, j - 1);
    Rest -= Q.col(0) * (Q.col(0).adjoint() * Rest);
  }
  if (Rest.cols() > 0)
  {
    Eigen::ColPivHouseholderQR<Eigen::MatrixXcd> qr(Rest);
    const int r1 = qr.rank();
    Q.middleCols(r, r1) = qr.householderQ() * Eigen::MatrixXcd::Identity(m, r1);
    r += r1;
  }
  Q.conservativeResize(m, r);

  // Search space and images in place, projected matrices, coefficients.
  {
    auto tick = Tally(TRANSFORM, m);
    linalg::BasisTransform(V, m, r, Q.data());
    for (auto &T : terms)
    {
      if (!symmetric)
      {
        linalg::BasisTransform(T.AV, m, r, Q.data());
      }
    }
  }
  for (auto &T : terms)
  {
    T.H.topLeftCorner(r, r) = (Q.adjoint() * T.H.topLeftCorner(m, m) * Q).eval();
  }
  for (auto &a : accepted)
  {
    a.y.head(r) = (Q.adjoint() * a.y.head(m)).eval();
    a.y.tail(a.y.size() - r).setZero();
  }
  Y = (Q.adjoint() * Y).eval();
  if (y_track.size() > 0)
  {
    y_track = (Q.adjoint() * y_track.head(m)).eval();
  }
  if (static_cast<int>(h_start.size()) > m)
  {
    const Eigen::VectorXcd hs =
        Q.adjoint() * Eigen::Map<const Eigen::VectorXcd>(h_start.data(), m);
    const auto norm2 = h_start[m];
    std::copy(hs.data(), hs.data() + r, h_start.begin());
    h_start[r] = norm2;
    h_start.resize(r + 1);
  }
  m = r;

  // The first basis vector is the Ritz vector x, whose images are known: its row and
  // column of the projected matrices are computed from them. The Ritz pair worked on is
  // then not affected by the rounding errors of the transformations.
  if (y_first)
  {
    const double s = 1.0 / x_norm;
    {
      auto tick = Tally(OTHER, 1);
      V[0] = x;
      V[0] *= s;
    }
    std::vector<const ComplexVector *> W;
    for (const auto &T : terms)
    {
      W.push_back(&T.xp);
      if (T.split)
      {
        W.push_back(&T.xq);
      }
    }
    const int nw = W.size();
    dots.resize(m * nw);
    {
      auto tick = Tally(DOTS, m);
      linalg::LocalBlockDot(V, m, W, dots.data());
      Mpi::GlobalSum(m * nw, dots.data(), comm);
    }
    for (int k = 0, iw = 0; k < nt; k++)
    {
      auto &T = terms[k];
      Eigen::VectorXcd a = s * Eigen::Map<const Eigen::VectorXcd>(dots.data() + m * iw, m);
      Eigen::VectorXcd b = a.conjugate();
      iw++;
      if (T.split)
      {
        const Eigen::VectorXcd cq =
            s * Eigen::Map<const Eigen::VectorXcd>(dots.data() + m * iw, m);
        a += I * cq;
        b += I * cq.conjugate();
        iw++;
      }
      if (!symmetric)
      {
        std::vector<std::complex<double>> bb(m);
        auto tick = Tally(DOTS, m);
        T.AV[0] = T.xp;
        T.AV[0] *= s;
        linalg::LocalMultiDot(T.AV, m, V[0], nullptr, bb.data(), nullptr);
        Mpi::GlobalSum(m, bb.data(), comm);
        for (int i = 0; i < m; i++)
        {
          b(i) = std::conj(bb[i]);
        }
      }
      T.H.row(0).head(m) = b.transpose();
      T.H.col(0).head(m) = a;
    }
  }
  phase = phase0;
}

bool DavidsonEigenSolver::ReturnedSet(double &dist, double &rho) const
{
  std::vector<std::pair<double, double>> in;
  for (const auto &a : accepted)
  {
    if (InRegion(a.l))
    {
      in.emplace_back(Distance(a.l), std::abs(a.l - sigma));
    }
  }
  if (static_cast<int>(in.size()) < nev)
  {
    return false;
  }
  std::sort(in.begin(), in.end());
  dist = rho = 0.0;
  for (int i = 0; i < nev; i++)
  {
    dist = std::max(dist, in[i].first);
    rho = std::max(rho, in[i].second);
  }
  return true;
}

const char *DavidsonEigenSolver::Certify(const std::vector<int> &perm, ComplexVector &r,
                                         ComplexVector &t)
{
  // Checks of the returned set before it is returned (the search space and the Ritz pairs
  // of the last iteration are still there). They can only reject it.
  const int mp = Y.rows(), num_ret = perm.size();
  double dist = 0.0, rho = 0.0;
  if (num_ret < nev || !ReturnedSet(dist, rho))
  {
    return "fewer eigenpairs inside the search region than requested";
  }

  // The returned vectors are different eigenvectors: none is in the span of the others to
  // the square root of the tolerance.
  Eigen::MatrixXcd Yr(mp, num_ret);
  for (int j = 0; j < num_ret; j++)
  {
    Yr.col(j) = accepted[perm[j]].y.head(mp).normalized();
  }
  const Eigen::MatrixXcd G = Yr.adjoint() * Yr;
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> es(G, Eigen::EigenvaluesOnly);
  if (!(es.eigenvalues().minCoeff() > tol))
  {
    return "the same eigenpair twice";
  }

  // No candidate of the last projected problem which is not accepted is nearer to the
  // target than the farthest returned pair.
  for (int i = 0; i < static_cast<int>(ritz.size()); i++)
  {
    if (!is_accepted[i] && BeyondTarget(ritz[i]) && Distance(ritz[i]) < dist)
    {
      return "a Ritz pair nearer to the target than the returned ones is not accepted";
    }
  }

  // The eigenpairs on the side of the target are resolved beyond the returned set, and no
  // Ritz pair nearer to the target in the complex plane than the look-ahead pair is left
  // which is not accepted.
  if (look_ahead > 0 && !(rho_look > rho))
  {
    return "no eigenpair resolved beyond the returned ones";
  }
  for (int i = 0; i < static_cast<int>(ritz.size()) && look_ahead > 0; i++)
  {
    if (!is_accepted[i] && BeyondTarget(ritz[i]) && std::abs(ritz[i] - sigma) < rho_look)
    {
      return "a Ritz pair nearer to the target in the complex plane than the resolved "
             "one beyond the returned ones is not accepted";
    }
  }

  // Every returned pair passes the test of an approximate eigenpair again, with the
  // eigenvalue which is returned (the root of the Rayleigh functional, where the pair was
  // accepted with its Ritz value), to the square root of the tolerance.
  for (int j = 0; j < num_ret; j++)
  {
    const auto &a = accepted[perm[j]];
    ApplyAll(a.x, true);
    Assemble(a.l, r);
    Precondition(r, t);
    num_cycles++;
    linalg::SetSubVector(t, dbc_tdof_list, 0.0);
    if (!(linalg::Norml2(comm, t) <= std::sqrt(tol) * linalg::Norml2(comm, a.x)))
    {
      return "a returned eigenpair fails the test with its eigenvalue";
    }
  }
  return nullptr;
}

double DavidsonEigenSolver::AllowedBackwardError(std::complex<double> l,
                                                 double tol_eig) const
{
  const double amplification =
      (std::abs(sigma) > 0.0) ? std::max(1.0, std::abs(l - sigma) / std::abs(sigma)) : 1.0;
  return 2.0 * amplification * tol_eig;
}

int DavidsonEigenSolver::HandOver(const char *reason, int num_acc)
{
  Mpi::Print(
      comm,
      " Davidson eigenvalue solver: {} after {:d} iterations and {:d} preconditioner "
      "cycles, {:d} of {:d} eigenpairs accepted{}\n",
      reason, num_its, num_cycles, (num_acc < 0) ? accepted.size() : num_acc, nev,
      krylov ? ": handing the problem over to the Krylov solver" : "");
  V.clear();
  for (auto &T : terms)
  {
    T.AV.clear();
  }
  accepted.clear();
  pending = false;
  if (!krylov)
  {
    eig.clear();
    X.clear();
    return 0;
  }
  use_krylov = true;
  return krylov->Solve();
}

int DavidsonEigenSolver::Solve()
{
  MFEM_VERIFY(!terms.empty() && (opInv || pc), "Operators and linear solver must be set!");
  const int n = terms[0].A->Height();
  const auto omega = [this](std::complex<double> l)
  { return quadratic ? l / std::complex<double>(0.0, 1.0) : std::sqrt(l); };
  const double shift0 = omega(sigma).real();
  const std::complex<double> tau0 = tau;
  auto RestoreShift = [&]()
  {
    if (reshift && num_setups > 0)
    {
      reshift(shift0);
      tau = tau0;
    }
  };
  use_krylov = false;
  ComplexVector t, x, r, t_skip;
  for (auto *u : {&t, &x, &r, &t_skip, &t_pend})
  {
    InitVector(*u, n);
  }
  one_prolongation = symmetric && (GetEnv(comm, "PALACE_EIGC_FUSE", 1.0) > 0.0);
  for (const auto &T : terms)
  {
    const auto *A = dynamic_cast<const ComplexParOperator *>(T.A);
    const auto *A0 = dynamic_cast<const ComplexParOperator *>(terms[0].A);
    auto NumEssential = [](const ComplexParOperator &op)
    { return op.GetEssentialTrueDofs() ? op.GetEssentialTrueDofs()->Size() : 0; };
    one_prolongation = one_prolongation && A && A->Height() == A->Width() &&
                       &A->TrialFiniteElementSpace() == &A0->TrialFiniteElementSpace() &&
                       &A->TestFiniteElementSpace() == &A0->TestFiniteElementSpace() &&
                       NumEssential(*A) == NumEssential(*A0);
  }
  for (auto &T : terms)
  {
    T.split = symmetric && !T.A->IsReal();
    InitVector(T.xp, n);
    InitVector(T.tp, n);
    if (T.split)
    {
      InitVector(T.xq, n);
      InitVector(T.tq, n);
    }
    T.H = Eigen::MatrixXcd::Zero(max_size, max_size);
    T.AV.resize(symmetric ? 0 : max_size);
    for (auto &u : T.AV)
    {
      InitVector(u, n);
    }
  }
  V.resize(max_size);
  m = 0;
  pending = false;
  Y_prev.resize(0, 0);
  y_track.resize(0);
  accepted.clear();
  num_cycles = num_restarts = num_setups = num_reorth = num_side = num_look = 0;
  rho_look = 0.0;
  for (int p = 0; p < NUM_PHASE; p++)
  {
    for (int k = 0; k < NUM_KIND; k++)
    {
      tally_time[p][k] = 0.0;
      tally_count[p][k] = 0;
    }
  }
  phase = START;
  const double time0 = MPI_Wtime();

  // Initial search space: the given vectors, completed by random ones.
  auto Append = [&](ComplexVector &v)
  {
    Finish();
    const double norm = StartExpansion(v);
    return norm > 0.0 && Expand(v, norm);
  };
  for (auto &v : init)
  {
    if (m + pending < max_size - 2)
    {
      Append(v);
    }
  }
  init.clear();
  for (int i = 0; i < nev && m + pending < nev; i++)
  {
    linalg::SetRandom(comm, t, i + 1);
    Append(t);
  }
  if (print > 0)
  {
    Mpi::Print(comm, "\n Davidson eigenvalue solver: search space dimension <= {:d}\n",
               max_size);
  }

  // Progress: the smallest ‖B T(θ) x‖₂ since the last accepted pair, and the number of
  // iterations without a smaller one. The iteration has stagnated when that number reaches
  // four times the dimension of the search space (the residuals do not decrease
  // monotonically).
  double res_min = mfem::infinity();
  int num_stall = 0;

  // Shift update (optional): preconditioner cycles of the cheapest accepted pair, cycle
  // counts at the last accepted pair and at the last of that or a shift update, and whether
  // the shift was moved for the pair worked on.
  int cycles_near = std::numeric_limits<int>::max() / 2, cycles_accept = 0, cycles_mark = 0;
  bool shifted = false;
  // Coefficients of the last pair tested, Ritz value of the pair worked on, and its
  // smallest residuals since the last restart and before it.
  Eigen::VectorXcd y_last;
  std::complex<double> l_track = 0.0;
  double track_res = mfem::infinity(), track_res_prev = mfem::infinity();
  for (num_its = 0;; num_its++)
  {
    phase = ITER;
    const int mp = m + pending;
    auto Overlap = [&](const Eigen::VectorXcd &y, int i)
    {
      const int len = std::min<int>(y.size(), mp);
      return std::norm(y.head(len).dot(Y.col(i).head(len)));
    };
    // Whether Ritz pair i continues a Ritz pair of the last iteration which computed all of
    // them (it lasts), and the Ritz pair on the side of the target which continues y, is
    // not accepted and is still wanted: fewer lasting pairs which are not accepted are
    // nearer to the target than accepted pairs are missing (-1 if there is none).
    auto Lasting = [&](int i)
    {
      if (Y_prev.cols() == 0)
      {
        return true;
      }
      for (int j = 0; j < Y_prev.cols(); j++)
      {
        if (Overlap(Y_prev.col(j), i) > 0.5)
        {
          return true;
        }
      }
      return false;
    };
    auto Continuation = [&](const Eigen::VectorXcd &y)
    {
      int c = -1, nearer = 0;
      double best = 0.5;
      for (int i = 0; i < static_cast<int>(ritz.size()) && Candidate(ritz[i]); i++)
      {
        if (const double o = is_accepted[i] ? 0.0 : Overlap(y, i); o > best)
        {
          best = o;
          c = i;
        }
      }
      for (int i = 0; i < c; i++)
      {
        nearer += (!is_accepted[i] && Lasting(i));
      }
      const int num_in = std::count_if(accepted.begin(), accepted.end(),
                                       [this](const auto &a) { return InRegion(a.l); });
      return (nearer < nev - num_in || (look_ahead > 0 && num_in >= nev)) ? c : -1;
    };
    // The returned set as it would be now (the nev accepted eigenpairs nearest to the
    // target inside the search region; false if there are fewer): its largest distance to
    // the target as the pairs are ordered (dist), and in the complex plane (rho), which is
    // the order in which the iteration resolves eigenpairs (that of the amplification 1 /
    // |λ - σ| of the shifted and inverted operator).
    auto Returned = [&](double &dist, double &rho) { return ReturnedSet(dist, rho); };
    // Look-ahead: whether the Ritz pair (l, x) with ‖B T(l) x‖₂ = res ‖x‖₂ is resolved
    // beyond the returned set. With B the inverse of the shifted operator and a normal
    // problem, an eigenvalue λ satisfies |λ - l| <= res |λ - σ| (the residual bound of
    // shift-and-invert): it lies within res |l - σ| / (1 - res) of l and not nearer to the
    // shift than |l - σ| / (1 + res). The pair is resolved when res is at most √tol (half
    // of the digits of an accepted pair, which leaves the other half for a preconditioner
    // which is not the inverse and for a problem which is not normal), and beyond the
    // returned set if it is on the side of the target and that eigenvalue is outside of
    // the window of the returned set and farther from the shift in the complex plane than
    // every returned pair. Returns the lower bound of |λ - σ| then, 0 otherwise. A pair
    // which may be inside the window is so iterated until it is accepted, inside the
    // search region or not (its quality factor says nothing before).
    auto Beyond = [&](std::complex<double> l, double res)
    {
      double dist, rho;
      if (look_ahead == 0 || !(res <= std::sqrt(tol)) || !BeyondTarget(l) ||
          !Returned(dist, rho))
      {
        return 0.0;
      }
      const double r = std::abs(l - sigma);
      return (Distance(l) - res * r / (1.0 - res) <= dist || !(r / (1.0 + res) > rho))
                 ? 0.0
                 : r / (1.0 + res);
    };
    int num_skip = 0;
    bool done = false, accepted_now = false, worked = false, tested = false;
    bool skipped_lasting = false, duplicate_now = false;
    bool all_pairs = false;
    std::complex<double> w_test = 0.0;
    double res_test = mfem::infinity(), norm_t = 0.0;

    // Residual of the Ritz pair (l, y), preconditioner and test. Returns 1 if the pair is
    // accepted, -1 if it is passed over, 0 otherwise (the pair to work on).
    auto Test = [&](std::complex<double> l, const Eigen::VectorXcd &y)
    {
      Finish(y.data(), &x);
      const auto theta = Residual(l, x, r);
      Precondition(r, t);
      num_cycles++;
      norm_t = StartExpansion(t);
      const double res_pc = norm_t / x_norm;
      y_last = y;
      l_track = theta;
      res_last = res_pc;
      tested = true;
      if (res_pc < res_test)
      {
        w_test = omega(theta);
        res_test = res_pc;
      }
      if (res_pc <= tol && Candidate(l) && OutsideAccepted(y) < std::sqrt(tol))
      {
        // An accepted eigenpair again (the Ritz pairs of the accepted vectors are marked by
        // their projections on them; a pair which is in their span to the square root of
        // the tolerance, half of the digits, and passes the test is no new eigenpair).
        duplicate_now = true;
        return 2;
      }
      if (res_pc <= tol && Candidate(l))
      {
        // Accepted: keep the vector as tested.
        phase = ACCEPT;
        auto &a = accepted.emplace_back();
        InitVector(a.x, n);
        {
          auto tick = Tally(OTHER, 1);
          a.x = x;
        }
        a.y = Eigen::VectorXcd::Zero(max_size);
        a.y.head(mp) = y;
        a.l = RayleighFunctional(theta, x);
        a.res = res_pc;
        phase = ITER;
        accepted_now = true;
        cycles_near = std::min(cycles_near, num_cycles - cycles_accept);
        cycles_accept = cycles_mark = num_cycles;
        shifted = false;
        return 1;
      }
      return (res_pc > skip_tol) ? -1 : 0;
    };

    // The Ritz pair worked on in the previous iteration is followed with the projected
    // problem alone (no other Ritz pair is needed as long as it is neither accepted nor
    // lost); otherwise all the Ritz pairs are computed.
    Eigen::VectorXcd y_work = y_track;
    y_track.resize(0);
    if (track_mode > 0 && y_work.size() > 0 && FollowProjected(l_track, y_work))
    {
      // A pair which is followed and fails the test is used all the same, and all the Ritz
      // pairs are computed in the next iteration.
      const int result = Test(l_track, y_work);
      if (result == 0 && Beyond(l_track, res_last) > 0.0)
      {
        // The pair is resolved beyond the returned set: all the Ritz pairs are computed
        // next, and the iteration ends if no wanted pair is left.
        duplicate_now = true;
      }
      else
      {
        worked = (result <= 0);
        if (result == 0)
        {
          y_track = y_work;
        }
      }
    }
    else
    {
      // The wanted Ritz pairs are the nev nearest to the target, not counting those passed
      // over or accepted outside of the search region: those which are not accepted are
      // tested, one after the other, until one of them is neither accepted nor passed over,
      // which is then used to expand the search space. A pair which passes the test outside
      // of the search region (quality factor) is kept as the others and not returned: the
      // quality factor of a Ritz pair which does not pass the test yet says nothing. The
      // iteration ends when all the wanted pairs are accepted.
      SolveProjected();
      const int num_ritz = ritz.size();
      std::vector<bool> skipped(num_ritz, false);
      std::vector<double> resolved(num_ritz, 0.0);
      if (debug > 0)
      {
        // The Ritz values nearest to the target on both sides (a: accepted).
        std::vector<int> order(num_ritz);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int i, int j)
                         { return Distance(ritz[i]) < Distance(ritz[j]); });
        std::string line;
        for (int j = 0; j < std::min(num_ritz, nev + 8); j++)
        {
          const auto w = omega(ritz[order[j]]);
          line += fmt::format(" {:.5e}{:+.1e}i{}{}", w.real(), w.imag(),
                              BeyondTarget(ritz[order[j]]) ? "" : "<",
                              is_accepted[order[j]] ? "a" : "");
        }
        Mpi::Print(comm, " Ritz values (dim {:d}):{}\n", m + pending, line);
      }
      for (;;)
      {
        std::vector<int> wanted;
        int num_seen = 0;
        for (int i = 0; i < num_ritz && num_seen < nev; i++)
        {
          if (skipped[i])
          {
            continue;
          }
          if (is_accepted[i])
          {
            num_seen += InRegion(ritz[i]);
            continue;
          }
          if (!BeyondTarget(ritz[i]) && !Lasting(i))
          {
            // A candidate on the other side of the target only if it lasts.
            continue;
          }
          wanted.push_back(i);
          num_seen++;
        }
        if (wanted.empty())
        {
          // All the wanted pairs are accepted, unless a pair was passed over in this
          // iteration (its preconditioned residual then expands the search space): no
          // candidate which is not accepted is nearer to the target than the farthest
          // returned pair.
          double dist = 0.0, rho = 0.0;
          if (num_seen != nev || skipped_lasting || (certify > 0 && num_skip > 0) ||
              !Returned(dist, rho))
          {
            break;
          }

          // Look-ahead. The Ritz value of a pair which is not converged is not its
          // eigenvalue (that of a damped mode is off by as much as its distance from the
          // shift in the complex plane), so that an eigenpair inside the window of the
          // returned ones may have its Ritz pair outside of it. The iteration resolves
          // eigenpairs in the order of their distance |λ - σ| from the shift in the complex
          // plane: it goes on with the Ritz pair on the side of the target which is the
          // nearest in that order among those not accepted, until that pair is resolved
          // beyond the returned set (see Beyond), or until an accepted pair which is not
          // returned is beyond the returned set and not farther than it. Every Ritz pair
          // nearer than this look-ahead pair is then accepted, and the returned set is the
          // nearest one among the eigenpairs up to its distance. (A pair which passed the
          // test in the span of the accepted ones is an accepted eigenpair again.)
          if (look_ahead == 0)
          {
            done = true;
            break;
          }
          int c = -1;
          for (int i = 0; i < num_ritz; i++)
          {
            if (!is_accepted[i] && BeyondTarget(ritz[i]) &&
                (!skipped[i] || resolved[i] > 0.0) &&
                (c < 0 || std::abs(ritz[i] - sigma) < std::abs(ritz[c] - sigma)))
            {
              c = i;
            }
          }
          const double r_c = (c < 0) ? mfem::infinity() : std::abs(ritz[c] - sigma);
          double look = (c < 0) ? 0.0 : resolved[c];
          for (const auto &a : accepted)
          {
            const double r = std::abs(a.l - sigma);
            if (BeyondTarget(a.l) && !(InRegion(a.l) && Distance(a.l) <= dist) && r > rho &&
                r <= r_c)
            {
              look = std::max(look, r);
            }
          }
          if (look > 0.0)
          {
            rho_look = look;
            done = true;
            break;
          }
          for (int i = 0; i < num_ritz; i++)
          {
            if (!skipped[i] && !is_accepted[i] && BeyondTarget(ritz[i]))
            {
              wanted.push_back(i);
            }
          }
          if (wanted.empty())
          {
            break;
          }
          std::stable_sort(
              wanted.begin(), wanted.end(), [&](int i, int j)
              { return std::abs(ritz[i] - sigma) < std::abs(ritz[j] - sigma); });
          wanted.resize(std::min<std::size_t>(wanted.size(), 3));
          num_look++;
        }

        // The pair to test: the one which continues the pair worked on, if it is still
        // wanted when the pairs which do not last are not counted; else the nearest wanted
        // pair which lasts; else the nearest wanted pair. A wanted pair which appears
        // between the target and the pair worked on is so not tested before the latter is
        // accepted, unless it lasts.
        int p = -1;
        bool continued = false;
        if (track_mode > 0)
        {
          if (y_work.size() > 0)
          {
            p = Continuation(y_work);
            continued = (p >= 0);
          }
          for (std::size_t c = 0; p < 0 && c < wanted.size(); c++)
          {
            if (Lasting(wanted[c]))
            {
              p = wanted[c];
            }
          }
        }
        if (p < 0)
        {
          p = wanted[0];
        }
        if (!continued)
        {
          track_res = track_res_prev = mfem::infinity();
        }
        y_work.resize(0);
        int result = Test(ritz[p], Y.col(p));
        if (result > 0)
        {
          // Accepted, or an accepted eigenpair again (not counted).
          is_accepted[p] = (result == 1);
          skipped[p] = (result == 2);
          continue;
        }
        if (const double r = (result == 0) ? Beyond(l_track, res_last) : 0.0; r > 0.0)
        {
          // The pair is resolved beyond the returned set.
          skipped[p] = true;
          resolved[p] = r;
          duplicate_now = true;
          continue;
        }
        const bool lasting = (side_test > 0 && Lasting(p));
        if (result < 0 && lasting &&
            std::count_if(
                accepted.begin(), accepted.end(),
                [this](const auto &a) { return InRegion(a.l); }) >= nev)
        {
          // Once the number of accepted pairs is reached, a wanted pair which lasts is
          // worked on even if it is not an approximation of an eigenpair yet: the iteration
          // does not end with it passed over.
          result = 0;
          num_side++;
        }
        skipped_lasting = skipped_lasting || (result < 0 && lasting);
        if (result < 0)
        {
          // Not an approximation of an eigenpair: pass over (at most two per iteration).
          skipped[p] = true;
          if (num_skip++ == 0)
          {
            t.Real().Swap(t_skip.Real());
            t.Imag().Swap(t_skip.Imag());
          }
          if (num_skip > 1)
          {
            break;
          }
          continue;
        }
        worked = true;
        y_track = Y.col(p);
        break;
      }
      all_pairs = true;
    }
    if (print > 0)
    {
      const int num_in = std::count_if(accepted.begin(), accepted.end(),
                                       [this](const auto &a) { return InRegion(a.l); });
      const int num_out = static_cast<int>(accepted.size()) - num_in;
      Mpi::Print(comm,
                 " {:4d}  dim {:3d}  cycles {:5d}  accepted {:d}  ω = {:.9e}{:+.3e}i  "
                 "‖B r‖ = {:.3e}{}{}\n",
                 num_its, m, num_cycles, num_in, w_test.real(), w_test.imag(), res_test,
                 (num_skip > 0 && !worked) ? "  (passed over)" : "",
                 (num_out > 0) ? fmt::format("  ({:d} outside)", num_out) : "");
    }
    if (done)
    {
      break;
    }
    if (accepted_now || res_test < res_min)
    {
      res_min = accepted_now ? mfem::infinity() : res_test;
      num_stall = 0;
    }
    else if (++num_stall >= stall * max_size)
    {
      RestoreShift();
      return HandOver("no progress");
    }

    // Expansion: with the preconditioned residual of the pair worked on, else with that of
    // the first pair passed over or, if no pair was tested or accepted, with a random
    // vector (as at the start). An iteration which only accepted pairs is followed by one
    // without a new vector.
    bool expanded = false;
    const bool from_skip = (!worked && num_skip > 0);
    track_res = std::min(track_res, res_test);
    if (worked || from_skip || !(accepted_now || duplicate_now))
    {
      Finish();
      if (m == max_size)
      {
        if (num_restarts++ == max_it)
        {
          RestoreShift();
          return HandOver("iteration limit reached");
        }
        if (static_cast<int>(Y.rows()) != m)
        {
          // The Ritz vectors of the search space as it is now.
          SolveProjected();
        }

        // The pair worked on is not followed further if it is not wanted any more, or if
        // its residual has not decreased since the previous restart.
        track_res = std::min(track_res, res_test);
        if (y_track.size() > 0 &&
            (Continuation(y_track) < 0 || track_res >= track_res_prev))
        {
          y_track.resize(0);
        }
        track_res_prev = track_res;
        track_res = mfem::infinity();
        Restart(tested ? &y_last : nullptr, x);
        all_pairs = true;
      }
      if (worked)
      {
        expanded = Expand(t, norm_t);
      }
      else if (from_skip)
      {
        expanded = Append(t_skip);
      }
      if (!expanded)
      {
        linalg::SetRandom(comm, t_skip, num_its + nev + 1);
        terms.back().A->Mult(t_skip, r);
        Precondition(r, t_skip);
        num_cycles++;
        Append(t_skip);
        y_track.resize(0);
      }
    }
    if (all_pairs)
    {
      Y_prev = Y;
    }
    if (shift_mode > 0 && reshift && worked && expanded && !accepted_now && !shifted &&
        !accepted.empty())
    {
      // When the pair worked on has cost more preconditioner cycles than the cheapest
      // accepted one and a new setup of the linear solver together, move the shift halfway
      // between the nearest accepted eigenvalue below it and its Ritz value (once per
      // pair).
      double times[2] = {setup_time, tally_time[ITER][PC]};
      Mpi::GlobalMax(2, times, comm);
      if (num_cycles - cycles_mark <= cycles_near + times[0] * num_cycles / times[1])
      {
        continue;
      }
      const double w_work = w_test.real();
      double w_acc = -mfem::infinity();
      for (const auto &a : accepted)
      {
        const double w = omega(a.l).real();
        if (w < w_work)
        {
          w_acc = std::max(w_acc, w);
        }
      }
      const double s = 0.5 * (w_acc + w_work);
      if (std::isfinite(s) && s > omega(sigma).real())
      {
        const double t0 = MPI_Wtime();
        reshift(s);
        setup_time = MPI_Wtime() - t0;
        tau = tau0;
        num_setups++;
        shifted = true;
        cycles_mark = num_cycles;
        res_min = mfem::infinity();
        num_stall = 0;
        if (print > 0)
        {
          Mpi::Print(comm, " Shift moved to {:.6e} ({:.2f} s)\n", omega(sigma).real(),
                     setup_time);
        }
      }
    }
  }
  RestoreShift();

  // The accepted eigenpairs nearest to the target.
  std::vector<int> perm(accepted.size());
  std::iota(perm.begin(), perm.end(), 0);
  std::erase_if(perm, [&](int i) { return !InRegion(accepted[i].l); });
  std::stable_sort(perm.begin(), perm.end(), [&](int i, int j)
                   { return Distance(accepted[i].l) < Distance(accepted[j].l); });
  perm.resize(std::min<std::size_t>(perm.size(), nev));
  const int num_eig = perm.size();
  phase = ACCEPT;
  if (const char *failure = (certify > 0) ? Certify(perm, r, t) : nullptr)
  {
    return HandOver(fmt::format("certification failed ({})", failure).c_str());
  }
  if (print > 0 && look_ahead > 0)
  {
    // What the look-ahead shows: the eigenpairs on the side of the target are resolved up
    // to the distance rho_look from it in the complex plane, so that an eigenpair inside
    // the window of the returned ones which is not returned is farther than that: more
    // strongly damped than the given quality factor.
    double dist = 0.0, rho = 0.0;
    ReturnedSet(dist, rho);
    std::string q;
    const double d = dist + std::abs(tau.imag() - sigma.imag());
    if (quadratic && rho_look > d)
    {
      const double y = std::sqrt(rho_look * rho_look - d * d);
      const double w = std::abs(tau.imag()) + dist;
      q = fmt::format(": complete for Q > {:.3g}", std::sqrt(w * w + y * y) / (2.0 * y));
    }
    Mpi::Print(comm,
               " Davidson eigenvalue solver: eigenpairs resolved up to |λ - σ| = {:.6e} "
               "(returned ones within {:.6e}){}\n",
               rho_look, rho, q);
  }
  eig.resize(num_eig);
  X.resize(num_eig);
  for (int i = 0; i < num_eig; i++)
  {
    eig[i] = accepted[perm[i]].l;
    X[i] = std::move(accepted[perm[i]].x);
  }
  V.clear();
  for (auto &T : terms)
  {
    T.AV.clear();
  }
  accepted.clear();
  pending = false;
  phase = ACCEPT;
  RescaleEigenvectors(num_eig);
  for (int i = 0; i < num_eig && certify > 0; i++)
  {
    // The residual of the eigenpair itself (the acceptance test has seen the preconditioned
    // one only) is within what the tolerance allows.
    if (!(GetError(i, ErrorType::BACKWARD) <= AllowedBackwardError(eig[i], tol)))
    {
      return HandOver("certification failed (backward error of an accepted eigenpair "
                      "above what the tolerance allows)",
                      num_eig);
    }
  }
  if (print > 0)
  {
    Mpi::Print(comm,
               " Davidson eigenvalue solver: {:d} eigenpair{} in {:d} iteration{} and {:d} "
               "preconditioner cycles{}\n",
               num_eig, (num_eig == 1) ? "" : "s", num_its, (num_its == 1) ? "" : "s",
               num_cycles,
               (num_setups > 0) ? fmt::format(" ({:d} shift updates)", num_setups) : "");
    PrintTally(MPI_Wtime() - time0);
  }
  if (num_eig < nev)
  {
    return HandOver("eigenpairs outside of the search region");
  }
  return num_eig;
}

void DavidsonEigenSolver::PrintTally(double time) const
{
  // One line per phase: time [s] / count of each kind of work (preconditioner cycles;
  // applications of K, C, M; basis vectors streamed by linear combinations, inner products,
  // subtractions and restarts; other vectors; dense eigenproblems), then the time not
  // covered.
  static const char *phases[] = {"start", "iterations", "restarts", "acceptance"};
  static const char *kinds[] = {"pc",   "K",        "C",         "M",     "combine",
                                "dots", "subtract", "transform", "other", "dense"};
  double sum = 0.0;
  for (int p = 0; p < NUM_PHASE; p++)
  {
    std::string line;
    for (int k = 0; k < NUM_KIND; k++)
    {
      sum += tally_time[p][k];
      line += fmt::format(" {} {:.3f}/{:d}", kinds[k], tally_time[p][k], tally_count[p][k]);
    }
    Mpi::Print(comm, " Tally {}:{}\n", phases[p], line);
  }
  Mpi::Print(comm,
             " Tally total {:.3f} s, other {:.3f} s, iterations {:d}, restarts {:d}, "
             "repeated orthogonalization sweeps {:d}, lasting pairs not passed over {:d}, "
             "look-ahead selections {:d}, dofs {:d}\n",
             time, time - sum, num_its, num_restarts, num_reorth, num_side, num_look,
             linalg::GlobalSize(comm, terms[0].xp));
}

int DavidsonEigenSolver::GetNumIterations() const
{
  return use_krylov ? krylov->GetNumIterations() : num_its;
}

std::complex<double> DavidsonEigenSolver::GetEigenvalue(int i) const
{
  return use_krylov ? krylov->GetEigenvalue(i) : eig[i];
}

void DavidsonEigenSolver::GetEigenvector(int i, ComplexVector &x) const
{
  if (use_krylov)
  {
    krylov->GetEigenvector(i, x);
    return;
  }
  x = X[i];
  if (xscale[i] > 0.0)
  {
    x *= xscale[i];
  }
}

double DavidsonEigenSolver::GetError(int i, ErrorType type) const
{
  if (use_krylov)
  {
    return krylov->GetError(i, type);
  }
  switch (type)
  {
    case ErrorType::ABSOLUTE:
      return res[i];
    case ErrorType::RELATIVE:
      return res[i] / std::abs(eig[i]);
    case ErrorType::BACKWARD:
      {
        if (normK <= 0.0)
        {
          const auto &K = *terms.front().A, &M = *terms.back().A;
          normK = linalg::SpectralNorm(comm, K, K.IsReal());
          normM = linalg::SpectralNorm(comm, M, M.IsReal());
          normC = quadratic ? linalg::SpectralNorm(comm, *terms[1].A, terms[1].A->IsReal())
                            : 0.0;
        }
        const double a = std::abs(eig[i]);
        return res[i] / (normK + (quadratic ? a * normC + a * a * normM : a * normM));
      }
  }
  return 0.0;
}

void DavidsonEigenSolver::RescaleEigenvectors(int num_eig)
{
  if (use_krylov)
  {
    krylov->RescaleEigenvectors(num_eig);
    return;
  }
  res.assign(num_eig, 0.0);
  xscale.assign(num_eig, 0.0);
  if (num_eig == 0)
  {
    return;
  }
  ComplexVector r(X[0].Size());
  r.UseDevice(true);
  for (int i = 0; i < num_eig; i++)
  {
    const auto &x = X[i];
    const double norm_x = linalg::Norml2(comm, x);
    xscale[i] = 1.0 / (opB ? linalg::Norml2(comm, x, *opB, r) : norm_x);
    ApplyAll(x, true);
    Assemble(eig[i], r);
    res[i] = linalg::Norml2(comm, r) / norm_x;
  }
}

}  // namespace palace
