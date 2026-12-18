// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "iterative.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <string>
#include <type_traits>
#include <typeinfo>
#include "linalg/jacobi.hpp"
#include "linalg/orthog.hpp"
#include "utils/communication.hpp"
#include "utils/perfstats.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

// Apply update(i) for all i in [0, N) and return the sum of the terms f(i) after the
// updates, in one pass over memory: each chunk is updated by a simple loop, which compilers
// vectorize, and its terms are then summed from cache with several partial sums.
template <typename UpdateFunction, typename TermFunction>
double UpdateAndSum(int N, UpdateFunction &&update, TermFunction &&f)
{
  constexpr int chunk = 256;
  double sum = 0.0;
  for (int begin = 0; begin < N; begin += chunk)
  {
    const int end = std::min(begin + chunk, N);
    for (int i = begin; i < end; i++)
    {
      update(i);
    }
    sum += linalg::HostSums<1>(begin, end, f)[0];
  }
  return sum;
}

// r -= a z, z = D r, and return the local inner product (z, r), in one pass.
double CgUpdateJacobi(double a, Vector &r, Vector &z, const Vector &dinv)
{
  const int N = r.Size();
  MFEM_VERIFY(z.Size() == N && dinv.Size() == N, "Size mismatch for fused CG update!");
  const auto *D = dinv.HostRead();
  auto *R = r.HostReadWrite(), *Z = z.HostReadWrite();
  return UpdateAndSum(
      N,
      [=](int i)
      {
        R[i] -= a * Z[i];
        Z[i] = D[i] * R[i];
      },
      [=](int i) { return std::array{R[i] * Z[i]}; });
}

// The same for complex vectors and a real D, for which (z, r) = rᴴ D r is real. The step
// size a is complex unless the operator is Hermitian (and then only up to rounding).
std::complex<double> CgUpdateJacobi(std::complex<double> a, ComplexVector &r,
                                    ComplexVector &z, const Vector &dinv)
{
  const int N = r.Size();
  MFEM_VERIFY(z.Size() == N && dinv.Size() == N, "Size mismatch for fused CG update!");
  const double ar = a.real(), ai = a.imag();
  const auto *D = dinv.HostRead();
  auto *RR = r.Real().HostReadWrite(), *RI = r.Imag().HostReadWrite();
  auto *ZR = z.Real().HostReadWrite(), *ZI = z.Imag().HostReadWrite();
  return UpdateAndSum(
      N,
      [=](int i)
      {
        RR[i] -= ar * ZR[i] - ai * ZI[i];
        RI[i] -= ai * ZR[i] + ar * ZI[i];
        ZR[i] = D[i] * RR[i];
        ZI[i] = D[i] * RI[i];
      },
      [=](int i) { return std::array{RR[i] * ZR[i] + RI[i] * ZI[i]}; });
}

template <typename T>
inline void CheckDot(T dot, const char *msg)
{
  MFEM_ASSERT(std::isfinite(dot) && dot >= 0.0, msg << dot << "!");
}

template <typename T>
inline void CheckDot(std::complex<T> dot, const char *msg)
{
  MFEM_ASSERT(std::isfinite(dot.real()) && std::isfinite(dot.imag()) && dot.real() >= 0.0,
              msg << dot << "!");
}

template <typename T>
inline void GeneratePlaneRotation(const T dx, const T dy, T &cs, T &sn)
{
  // See LAPACK's s/dlartg.
  const T safmin = std::numeric_limits<T>::min();
  const T safmax = 1 / safmin;
  const T root_min = std::sqrt(safmin);
  const T root_max = std::sqrt(safmax / 2);
  if (dy == 0.0)
  {
    cs = 1.0;
    sn = 0.0;
    return;
  }
  if (dx == 0.0)
  {
    cs = 0.0;
    sn = std::copysign(1.0, dy);
    return;
  }
  T dx1 = std::abs(dx);
  T dy1 = std::abs(dy);
  if (dx1 > root_min && dx1 < root_max && dy1 > root_min && dy1 < root_max)
  {
    T d = std::sqrt(dx * dx + dy * dy);
    cs = dx1 / d;
    sn = dy / std::copysign(d, dx);
  }
  else
  {
    T u = std::clamp(std::max(dx1, dy1), safmin, safmax);
    T dxs = dx / u;
    T dys = dy / u;
    T d = std::sqrt(dxs * dxs + dys * dys);
    cs = std::abs(dxs) / d;
    sn = dys / std::copysign(d, dx);
  }
}

template <typename T>
inline void GeneratePlaneRotation(const std::complex<T> dx, const std::complex<T> dy, T &cs,
                                  std::complex<T> &sn)
{
  // Generates a plane rotation so that:
  //   [  cs        sn ] [ dx ]  =  [ r ]
  //   [ -conj(sn)  cs ] [ dy ]     [ 0 ]
  // where cs is real and cs² + |sn|² = 1. See LAPACK's c/zlartg.
  const T safmin = std::numeric_limits<T>::min();
  const T safmax = 1 / safmin;
  if (dy == 0.0)
  {
    cs = 1.0;
    sn = 0.0;
    return;
  }
  if (dx == 0.0)
  {
    cs = 0.0;
    if (dy.real() == 0.0)
    {
      sn = std::conj(dy) / std::abs(dy.imag());
    }
    else if (dy.imag() == 0.0)
    {
      sn = std::conj(dy) / std::abs(dy.real());
    }
    else
    {
      const T root_min = std::sqrt(safmin);
      const T root_max = std::sqrt(safmax / 2);
      T dy1 = std::max(std::abs(dy.real()), std::abs(dy.imag()));
      if (dy1 > root_min && dy1 < root_max)
      {
        sn = std::conj(dy) / std::sqrt(dy.real() * dy.real() + dy.imag() * dy.imag());
      }
      else
      {
        T u = std::clamp(dy1, safmin, safmax);
        std::complex<T> dys = dy / u;
        sn = std::conj(dys) / std::sqrt(dys.real() * dys.real() + dys.imag() * dys.imag());
      }
    }
    return;
  }
  const T root_min = std::sqrt(safmin);
  const T root_max = std::sqrt(safmax / 4);
  T dx1 = std::max(std::abs(dx.real()), std::abs(dx.imag()));
  T dy1 = std::max(std::abs(dy.real()), std::abs(dy.imag()));
  if (dx1 > root_min && dx1 < root_max && dy1 > root_min && dy1 < root_max)
  {
    T dx2 = dx.real() * dx.real() + dx.imag() * dx.imag();
    T dy2 = dy.real() * dy.real() + dy.imag() * dy.imag();
    T dz2 = dx2 + dy2;
    if (dx2 >= dz2 * safmin)
    {
      cs = std::sqrt(dx2 / dz2);
      if (dx2 > root_min && dz2 < root_max * 2)
      {
        sn = std::conj(dy) * (dx / std::sqrt(dx2 * dz2));
      }
      else
      {
        sn = std::conj(dy) * ((dx / cs) / dz2);
      }
    }
    else
    {
      T d = std::sqrt(dx2 * dz2);
      cs = dx2 / d;
      sn = std::conj(dy) * (dx / d);
    }
  }
  else
  {
    T u = std::clamp(std::max(dx1, dy1), safmin, safmax), w;
    std::complex<T> dys = dy / u, dxs;
    T dy2 = dys.real() * dys.real() + dys.imag() * dys.imag(), dx2, dz2;
    if (dx1 / u < root_min)
    {
      T v = std::clamp(dx1, safmin, safmax);
      w = v / u;
      dxs = dx / v;
      dx2 = dxs.real() * dxs.real() + dxs.imag() * dxs.imag();
      dz2 = dx2 * w * w + dy2;
    }
    else
    {
      w = 1.0;
      dxs = dx / u;
      dx2 = dxs.real() * dxs.real() + dxs.imag() * dxs.imag();
      dz2 = dx2 + dy2;
    }
    if (dx2 >= dz2 * safmin)
    {
      cs = std::sqrt(dx2 / dz2);
      if (dx2 > root_min && dz2 < root_max * 2)
      {
        sn = std::conj(dys) * (dxs / std::sqrt(dx2 * dz2));
      }
      else
      {
        sn = std::conj(dys) * ((dxs / cs) / dz2);
      }
    }
    else
    {
      T d = std::sqrt(dx2 * dz2);
      cs = dx2 / d;
      sn = std::conj(dys) * (dxs / d);
    }
    cs *= w;
  }
}

template <typename T>
inline void ApplyPlaneRotation(T &dx, T &dy, const T cs, const T sn)
{
  T t = cs * dx + sn * dy;
  dy = -sn * dx + cs * dy;
  dx = t;
}

template <typename T>
inline void ApplyPlaneRotation(std::complex<T> &dx, std::complex<T> &dy, const T cs,
                               const std::complex<T> sn)
{
  std::complex<T> t = cs * dx + sn * dy;
  dy = -std::conj(sn) * dx + cs * dy;
  dx = t;
}

// Solve R y = s in place for the upper triangular rows and columns 0, ..., j of R, stored
// by columns with leading dimension ld.
template <typename T>
inline void BackSubstitute(const std::vector<T> &R, std::size_t ld, int j,
                           std::vector<T> &s)
{
  for (int i = j; i >= 0; i--)
  {
    const T *Ri = R.data() + i * ld;
    s[i] /= Ri[i];
    for (int k = i - 1; k >= 0; k--)
    {
      s[k] -= Ri[k] * s[i];
    }
  }
}

template <typename OperType, typename VecType>
inline void ApplyB(const Solver<OperType> *B, const VecType &x, VecType &y,
                   bool use_timer = true)
{
  BlockTimer bt(Timer::KSP_PRECONDITIONER, use_timer);
  MFEM_ASSERT(B, "Missing preconditioner in ApplyB!");
  B->Mult(x, y);
}

// Local inner products (z, r) and (D r, r) for a real diagonal D, in one pass on the host.
inline std::array<double, 2> LocalDotNorm(const Vector &z, const Vector &r, const Vector &d)
{
  const auto *Z = z.HostRead(), *R = r.HostRead(), *D = d.HostRead();
  return linalg::HostSums<2>(0, r.Size(), [=](int i)
                             { return std::array{R[i] * Z[i], D[i] * R[i] * R[i]}; });
}

inline std::array<std::complex<double>, 2>
LocalDotNorm(const ComplexVector &z, const ComplexVector &r, const Vector &d)
{
  const auto *ZR = z.Real().HostRead(), *ZI = z.Imag().HostRead();
  const auto *RR = r.Real().HostRead(), *RI = r.Imag().HostRead(), *D = d.HostRead();
  const auto s = linalg::HostSums<3>(
      0, r.Size(),
      [=](int i)
      {
        return std::array{RR[i] * ZR[i] + RI[i] * ZI[i], RR[i] * ZI[i] - RI[i] * ZR[i],
                          D[i] * (RR[i] * RR[i] + RI[i] * RI[i])};
      });
  return {std::complex<double>(s[0], s[1]), s[2]};
}

template <typename OperType, typename VecType>
inline void InitialResidual(PreconditionerSide side, const OperType *A,
                            const Solver<OperType> *B, const VecType &b, VecType &x,
                            VecType &r, VecType &z, bool initial_guess,
                            bool use_timer = true)
{
  if (B && side == PreconditionerSide::LEFT)
  {
    if (initial_guess)
    {
      A->Mult(x, z);
      linalg::AXPBY(1.0, b, -1.0, z);
      ApplyB(B, z, r, use_timer);
    }
    else
    {
      ApplyB(B, b, r, use_timer);
      x = 0.0;
    }
  }
  else  // !B || side == PreconditionerSide::RIGHT
  {
    if (initial_guess)
    {
      A->Mult(x, r);
      linalg::AXPBY(1.0, b, -1.0, r);
    }
    else
    {
      r = b;
      x = 0.0;
    }
  }
}

// Replaces the nonzero initial guess x by α x, with α = (u, w) / (u, u) minimizing the
// initial residual r = w - α u in the norm of the stopping test (w = B b and u = B A x for
// left preconditioning, else w = b and u = A x), sets r, and returns ||w||, the residual
// norm of a zero initial guess. Then ||r||² = ||w||² - |(u, w)|² / ||u||² ≤ ||w||², and an
// exact guess stays exact (α = 1); products which are not finite give α = 0. With left
// preconditioning, u = w - r₁ reuses the residual r₁ = B (b - A x), so B is applied as for
// the unscaled guess, and r = (1 - α) w + α r₁ carries the rounding error of B relative to
// about |1 - α| ||w|| + |α| ||r₁|| (relative to ||w|| with u = B A x). That is amplified
// for |α| > 1 with an inexact preconditioner, so for |α| > 2, the residual B (b - α A x) is
// computed instead (one more application of A and B).
template <typename OperType, typename VecType>
inline double ScaledInitialResidual(MPI_Comm comm, PreconditionerSide side,
                                    const OperType *A, const Solver<OperType> *B,
                                    const VecType &b, VecType &x, VecType &r, VecType &z,
                                    bool use_timer = true)
{
  using ScalarType = decltype(linalg::LocalDot(r, r));
  const bool left = (B && side == PreconditionerSide::LEFT);
  if (left)
  {
    InitialResidual(side, A, B, b, x, r, z, true, use_timer);  // r = r₁
    ApplyB(B, b, z, use_timer);
    linalg::AXPBY(1.0, z, -1.0, r);  // r = u
  }
  else
  {
    A->Mult(x, r);  // r = u
  }
  const VecType &w = left ? z : b, &u = r;

  // The inner products (w, w), (u, w) = uᴴ w, and (u, u) in one reduction.
  ScalarType dot[3] = {linalg::LocalDot(w, w), linalg::LocalDot(w, u),
                       linalg::LocalDot(u, u)};
  Mpi::GlobalSum(3, dot, comm);
  const double uu = std::real(dot[2]);
  ScalarType alpha = (uu > 0.0) ? ScalarType(dot[1] / uu) : ScalarType(0.0);
  if (!std::isfinite(std::abs(alpha)))
  {
    alpha = 0.0;
  }
  if (alpha == 0.0)
  {
    x = 0.0;
    r = w;
  }
  else if (left && std::abs(alpha) > 2.0)
  {
    x *= alpha;
    InitialResidual(side, A, B, b, x, r, z, true, use_timer);
  }
  else
  {
    x *= alpha;
    linalg::AXPBY(ScalarType(1.0), w, -alpha, r);
  }
  return std::sqrt(std::abs(dot[0]));
}

// Sets the residual r of x at the start of a GMRES cycle and returns its norm. The first
// cycle starts from zero without an initial guess, else from the initial guess unless it is
// zero, scaled as above with scale_guess, and sets initial_res, the reference of the
// stopping test (the residual norm of a zero initial guess).
template <typename OperType, typename VecType>
inline double CycleResidual(MPI_Comm comm, PreconditionerSide side, const OperType *A,
                            const Solver<OperType> *B, const VecType &b, VecType &x,
                            VecType &r, VecType &z, bool first_cycle, bool initial_guess,
                            bool scale_guess, double &initial_res, bool use_timer = true)
{
  if (first_cycle && initial_guess && linalg::Norml2(comm, x) != 0.0)
  {
    if (scale_guess)
    {
      initial_res = ScaledInitialResidual(comm, side, A, B, b, x, r, z, use_timer);
    }
    else
    {
      InitialResidual(side, A, B, b, x, r, z, true, use_timer);
      const bool left = (B && side == PreconditionerSide::LEFT);
      if (left)
      {
        ApplyB(B, b, z, use_timer);
      }
      initial_res = linalg::Norml2(comm, left ? z : b);
    }
    return linalg::Norml2(comm, r);
  }
  InitialResidual(side, A, B, b, x, r, z, !first_cycle, use_timer);
  const double beta = linalg::Norml2(comm, r);
  if (first_cycle)
  {
    initial_res = beta;
  }
  return beta;
}

template <typename OperType, typename VecType>
inline void ApplyBA(PreconditionerSide side, const OperType *A, const Solver<OperType> *B,
                    const VecType &x, VecType &y, VecType &z, bool use_timer = true)
{
  if (B && side == PreconditionerSide::LEFT)
  {
    A->Mult(x, z);
    ApplyB(B, z, y, use_timer);
  }
  else if (B && side == PreconditionerSide::RIGHT)
  {
    ApplyB(B, x, z, use_timer);
    A->Mult(z, y);
  }
  else
  {
    A->Mult(x, y);
  }
}

}  // namespace

template <OperatorType OperType>
IterativeSolver<OperType>::IterativeSolver(MPI_Comm comm, int print)
  : Solver<OperType>(), comm(comm), A(nullptr), B(nullptr), final_restarts(0)
{
  print_opts.Warnings();
  if (print > 0)
  {
    print_opts.Summary();
    if (print > 1)
    {
      print_opts.Iterations();
      if (print > 2)
      {
        print_opts.All();
      }
    }
  }
  int_width = 3;
  tab_width = 0;

  rel_tol = abs_tol = 0.0;
  max_it = 100;

  converged = false;
  initial_res = 1.0;
  final_res = 0.0;
  final_it = 0;

  use_timer = false;
}

template <OperatorType OperType>
void IterativeSolver<OperType>::SetPerfTallies(const std::string &prefix,
                                               Timer::Index parent)
{
  perf_apply = perf::RegisterTally(prefix + "/ApplyBA", parent);
  perf_orth = perf::RegisterTally(prefix + "/Orthogonalize", parent);
}

template <OperatorType OperType>
void CgSolver<OperType>::Mult(const VecType &b, VecType &x) const
{
  // Set up workspace.
  ScalarType beta, beta_prev = 0.0, alpha, denom;
  RealType res, eps;
  MFEM_VERIFY(A, "Operator must be set for CgSolver::Mult!");
  MFEM_ASSERT(A->Width() == x.Size() && A->Height() == b.Size(),
              "Size mismatch for CgSolver::Mult!");
  r.SetSize(A->Height());
  z.SetSize(A->Height());
  p.SetSize(A->Height());
  r.UseDevice(true);
  z.UseDevice(true);
  p.UseDevice(true);

  // A Jacobi preconditioner may be applied in the same pass as the residual update and the
  // inner product (not a subclass, which may change the application), unless the stopping
  // test uses the Jacobi norm, which the unfused pass computes.
  const Vector *dinv = nullptr;
  if (B && !dinv_norm && typeid(*B) == typeid(JacobiSmoother<OperType>))
  {
    dinv = static_cast<const JacobiSmoother<OperType> *>(B)->GetHostRealScaling();
  }

  // Initialize.
  if (this->initial_guess)
  {
    A->Mult(x, r);
    linalg::AXPBY(1.0, b, -1.0, r);
  }
  else
  {
    r = b;
    x = 0.0;
  }
  if (B)
  {
    ApplyB(B, r, z, this->use_timer);
  }
  else
  {
    z = r;
  }
  // For a residual v and u = B v, the inner product (u, v) and the residual norm of the
  // stopping test, √|(u, v)| or the Jacobi norm √(D⁻¹ v, v), with one reduction.
  auto DotNorm = [this](const VecType &u, const VecType &v, RealType &norm)
  {
    if (!dinv_norm)
    {
      const auto dot = linalg::Dot(comm, u, v);
      norm = std::sqrt(std::abs(dot));
      return dot;
    }
    auto dot = LocalDotNorm(u, v, *dinv_norm);
    Mpi::GlobalSum(2, dot.data(), comm);
    norm = std::sqrt(std::abs(dot[1]));
    return dot[0];
  };
  beta = DotNorm(z, r, res);
  CheckDot(beta, "PCG preconditioner is not positive definite: (Br, r) = ");
  if (this->initial_guess && dinv_norm)
  {
    DotNorm(b, b, initial_res);
  }
  else if (this->initial_guess)
  {
    ScalarType beta_rhs;
    if (B)
    {
      ApplyB(B, b, p, this->use_timer);
      beta_rhs = linalg::Dot(comm, p, b);
    }
    else
    {
      beta_rhs = linalg::Dot(comm, b, b);
    }
    CheckDot(beta_rhs, "PCG preconditioner is not positive definite: (Bb, b) = ");
    initial_res = std::sqrt(std::abs(beta_rhs));
  }
  else
  {
    initial_res = res;
  }
  eps = std::max(rel_tol * initial_res, abs_tol);
  converged = (res <= eps);

  // Begin iterations. x is updated with each search direction in the same pass as the next
  // one is computed, and with the last one after the iterations.
  int it = 0;
  if (print_opts.iterations)
  {
    Mpi::Print(comm, "{}Residual norms for PCG solve\n",
               std::string(tab_width + int_width - 1, ' '));
  }
  for (; it < max_it && !converged; it++)
  {
    if (print_opts.iterations)
    {
      Mpi::Print(comm, "{}{:{}d} KSP residual norm ||r||_B = {:.6e}\n",
                 std::string(tab_width, ' '), it, int_width, res);
    }
    if (!it)
    {
      p = z;
    }
    else
    {
      linalg::AXPYAndAYPX(alpha, p, x, beta / beta_prev, z);
    }

    {
      perf::ScopedTally t(this->perf_apply);
      A->Mult(p, z);
    }
    denom = linalg::Dot(comm, z, p);
    CheckDot(denom, "PCG operator is not positive definite: (Ap, p) = ");
    MFEM_VERIFY(denom != 0.0,
                "PCG operator is not positive definite: (Ap, p) = " << denom << "!");
    alpha = beta / denom;

    beta_prev = beta;
    if (dinv)
    {
      // The fused loop costs no more than the residual update and inner product alone, so
      // it is not timed as a preconditioner application.
      beta = CgUpdateJacobi(alpha, r, z, *dinv);
      Mpi::GlobalSum(1, &beta, comm);
      res = std::sqrt(std::abs(beta));
    }
    else
    {
      r.Add(-alpha, z);
      if (B)
      {
        perf::ScopedTally t(this->perf_apply);
        ApplyB(B, r, z, this->use_timer);
      }
      else
      {
        z = r;
      }
      beta = DotNorm(z, r, res);
    }
    CheckDot(beta, "PCG preconditioner is not positive definite: (Br, r) = ");
    converged = (res <= eps);
  }
  if (it > 0)
  {
    x.Add(alpha, p);
  }
  if (print_opts.iterations)
  {
    Mpi::Print(comm, "{}{:{}d} KSP residual norm ||r||_B = {:.6e}\n",
               std::string(tab_width, ' '), it, int_width, res);
  }
  if (print_opts.summary || (print_opts.warnings && eps > 0.0 && !converged))
  {
    Mpi::Print(comm, "{}PCG solver {} in {:d} iteration{}", std::string(tab_width, ' '),
               converged ? "converged" : "did NOT converge", it, (it == 1) ? "" : "s");
    if (it > 0)
    {
      Mpi::Print(comm, " (avg. reduction factor: {:.3e})\n",
                 std::pow(res / initial_res, 1.0 / it));
    }
    else
    {
      Mpi::Print(comm, "\n");
    }
  }
  final_res = res;
  final_it = it;
}

template <OperatorType OperType>
void GmresSolver<OperType>::Initialize() const
{
  if (!V.empty())
  {
    MFEM_ASSERT(V.size() == static_cast<std::size_t>(max_dim + 1) &&
                    V[0].Size() == A->Height(),
                "Repeated solves with GmresSolver should not modify the operator size or "
                "restart dimension!");
    return;
  }
  if (max_dim < 0)
  {
    max_dim = max_it;
  }
  constexpr int init_size = 5;
  V.resize(max_dim + 1);
  for (int j = 0; j < std::min(init_size, max_dim + 1); j++)
  {
    V[j].SetSize(A->Height());
    V[j].UseDevice(true);
  }
  // H, s, cs, sn are allocated incrementally in Update() to avoid O(max_dim^2) upfront
  // cost when max_dim is large (e.g., defaulting to max_it).
  s.resize(std::min(init_size + 1, max_dim + 1));
  cs.resize(std::min(init_size + 1, max_dim + 1));
  sn.resize(std::min(init_size + 1, max_dim + 1));
  H.resize(static_cast<std::size_t>(max_dim + 1) * std::min(init_size, max_dim));
  Hraw.resize(H.size());
}

template <OperatorType OperType>
void GmresSolver<OperType>::Update(int j) const
{
  // Add storage for basis vectors, Hessenberg columns, and rotations in increments.
  constexpr int add_size = 10;
  for (int k = j + 1; k < std::min(j + 1 + add_size, max_dim + 1); k++)
  {
    V[k].SetSize(A->Height());
    V[k].UseDevice(true);
  }
  int needed_cols = std::min(j + 1 + add_size, max_dim);
  int current_cols = static_cast<int>(H.size()) / (max_dim + 1);
  if (needed_cols > current_cols)
  {
    H.resize(static_cast<std::size_t>(max_dim + 1) * needed_cols);
    Hraw.resize(H.size());
  }
  auto needed_size = static_cast<std::size_t>(std::min(j + 2 + add_size, max_dim + 1));
  if (needed_size > s.size())
  {
    s.resize(needed_size);
    cs.resize(needed_size);
    sn.resize(needed_size);
  }
}

template <OperatorType OperType>
typename GmresSolver<OperType>::RealType GmresSolver<OperType>::CorrectionNorm(int j) const
{
  // Back substitution on a copy of the rotated right-hand side: O(j²) scalar operations, no
  // vector operations.
  std::vector<ScalarType> y(s.begin(), s.begin() + j + 1);
  BackSubstitute(H, max_dim + 1, j, y);
  RealType norm2 = 0.0;
  for (const auto &yi : y)
  {
    norm2 += std::norm(yi);
  }
  return std::sqrt(norm2);
}

template <OperatorType OperType>
void GmresSolver<OperType>::Arnoldi(int j) const
{
  perf::ScopedTally t(this->perf_orth);
  const std::size_t ld = max_dim + 1;
  auto rotate = [&](int i)
  {
    ScalarType *Hi = H.data() + i * ld;
    for (int k = 0; k < i; k++)
    {
      ApplyPlaneRotation(Hi[k], Hi[k + 1], cs[k], sn[k]);
    }
    GeneratePlaneRotation(Hi[i], Hi[i + 1], cs[i], sn[i]);
    ApplyPlaneRotation(Hi[i], Hi[i + 1], cs[i], sn[i]);
    ApplyPlaneRotation(s[i], s[i + 1], cs[i], sn[i]);
  };
  if (gs_orthog != Orthogonalization::CGS2)
  {
    ScalarType *Hj = H.data() + j * ld;
    Hj[j + 1] = linalg::OrthogonalizeColumn(gs_orthog, comm, std::span(V).first(j + 2), Hj);
    V[j + 1] *= 1.0 / Hj[j + 1];
    std::copy_n(Hj, j + 2, Hraw.data() + j * ld);
    rotate(j);
    return;
  }

  // On entry, V[j] = u is the previous vector after one Gram-Schmidt pass, divided by a
  // power of two τ close to its norm (V[0] is final), and V[j + 1] = y = M u. All inner
  // products, a = Qᴴ u and b = Qᴴ y for Q = [V[0], ..., V[j - 1]], uᴴ u, uᴴ y and yᴴ y,
  // take one pass and one reduction.
  constexpr std::size_t p = std::is_same_v<VecType, ComplexVector> ? 2 : 1;
  std::vector<Vector> parts;
  const auto X = linalg::internal::RealParts(std::span(V).first(j + 2), parts);
  std::array<const Vector *, 2 * p> Y;  // Parts of u and y
  std::ranges::transform(X.last(2 * p), Y.begin(), [](const Vector &x) { return &x; });
  const auto G = linalg::internal::InnerProducts<VecType>(comm, X, Y);
  const ScalarType *b = G.data() + j + 2;
  VecType &u = V[j], &y = V[j + 1];
  Hraw.resize(H.size());
  U.resize(full_u ? H.size() : ld);
  ScalarType *a = U.data() + (full_u ? j * ld : 0), *Hc = Hraw.data() + j * ld, g = b[j];
  std::copy_n(G.data(), j, a);
  RealType nu = 1.0;
  bool updated = false;
  if (j > 0)
  {
    // Reorthogonalize and normalize u, with ‖u - Q a‖² = uᴴ u - ‖a‖² unless that removes
    // most of u: then u takes two more Gram-Schmidt passes.
    RealType nu2 = std::real(G[j]);
    for (int l = 0; l < j; l++)
    {
      nu2 -= std::norm(a[l]);
    }
    updated = !(nu2 >= 0.5 * std::real(G[j]));
    nu = updated
             ? linalg::OrthogonalizeColumnCGS(comm, std::span(V).first(j + 1), a, true)[1]
             : std::sqrt(nu2);

    // With V[j] = q = (u - Q a) / ν, M V[j - 1] = Q (h + τ a) + τ ν q completes column
    // j - 1, and qᴴ y = (uᴴ y - aᴴ b) / ν.
    ScalarType *Hp = Hraw.data() + (j - 1) * ld;
    for (int l = 0; l < j; l++)
    {
      Hp[l] += tau * a[l];
      if constexpr (p == 1)
      {
        g -= a[l] * b[l];
      }
      else
      {
        g -= std::conj(a[l]) * b[l];
      }
    }
    Hp[j] = tau * nu;
    g /= nu;
  }
  a[j] = nu;

  // With the completed columns H̄ of Hraw, M q = (y - M Q a) / ν = (y - [Q q] H̄ a) / ν, so
  // the projections of M q are [Q q]ᴴ M q = (h - H̄ a) / ν for h = [b; g]. Then, in one pass
  // over Q, V[j + 1] = (y - Q b - g q) / ν = (y - (g / ν) u - Q (b - (g / ν) a)) / ν and
  // V[j] = q = (u - Q a) / ν (with a = 0 if u is already updated), and ‖V[j + 1]‖² =
  // (yᴴ y - ‖h‖²) / ν². V[j + 1] is also divided by a new τ, a power of two close to its
  // norm (or to the bound ‖y‖ / ν when the norm is computed explicitly), which is exact, so
  // that the inner products of the next iteration scale with M as those of MGS.
  const RealType d = std::real(b[j + 1]);
  RealType h2 = 0.0;
  for (int r = 0; r <= j; r++)
  {
    ScalarType t = (r < j) ? b[r] : g;
    h2 += std::norm(t);
    for (int l = std::max(r - 1, 0); l < j; l++)
    {
      t -= Hraw[l * ld + r] * a[l];
    }
    Hc[r] = t / nu;
  }
  std::vector<ScalarType> c(2 * (j + 1));  // Coefficients for y, then for u
  for (int l = 0; l < j; l++)
  {
    c[l] = (updated ? 0.0 : g / nu * a[l]) - b[l];
    c[j + 1 + l] = updated ? 0.0 : -a[l];
  }
  c[j] = -g / nu;
  // An explicit norm when the one from the inner products has lost more than six digits.
  const bool implicit = (d - h2 > 1.0e-6 * d);
  const RealType bound = std::sqrt(implicit ? d - h2 : d) / nu;
  tau = std::isnormal(bound) ? std::ldexp(1.0, std::ilogb(bound)) : 1.0;
  linalg::internal::AddCombination(X, c, {&y, &u}, {1.0 / (nu * tau), 1.0 / nu});
  Hc[j + 1] = implicit ? std::sqrt(d - h2) / nu : tau * linalg::Norml2(comm, y);

  // Rotate the completed column j - 1 again, from s before its provisional rotation, and
  // then the new column.
  if (j > 0)
  {
    std::copy_n(Hraw.data() + (j - 1) * ld, j + 1, H.data() + (j - 1) * ld);
    s[j - 1] = s_prev;
    s[j] = 0.0;
    rotate(j - 1);
  }
  std::copy_n(Hc, j + 2, H.data() + j * ld);
  s_prev = s[j];
  rotate(j);
}

template <OperatorType OperType>
void GmresSolver<OperType>::Mult(const VecType &b, VecType &x) const
{
  // Set up workspace.
  RealType beta = 0.0, true_beta, eps = 0.0;
  MFEM_VERIFY(A, "Operator must be set for GmresSolver::Mult!");
  MFEM_ASSERT(A->Width() == x.Size() && A->Height() == b.Size(),
              "Size mismatch for GmresSolver::Mult!");
  r.SetSize(A->Height());
  r.UseDevice(true);
  Initialize();

  // Start from zero instead of an initial guess whose true residual is too large (see
  // SetInitialGuessCheck). The residual of a zero initial guess is b.
  if (this->initial_guess && guess_tol > 0.0)
  {
    A->Mult(x, r);
    linalg::AXPBY(1.0, b, -1.0, r);
    const RealType res0 = linalg::Norml2(comm, r), norm_b0 = linalg::Norml2(comm, b);
    if (norm_b0 > 0.0 && res0 != norm_b0 && res0 >= guess_tol * norm_b0)
    {
      x = 0.0;
      if (print_opts.summary || print_opts.warnings)
      {
        Mpi::Print(comm,
                   "{}GMRES initial guess discarded: its true residual is {:.3e} "
                   "norm(b), solving from zero\n",
                   std::string(tab_width, ' '), res0 / norm_b0);
      }
    }
  }

  // Monitor the correction to a nonzero initial guess, if requested: x - x₀ = V y with
  // orthonormal V for left or no preconditioning (first cycle only). With a correction
  // limit, the guess is not scaled, so that the correction is to x₀ as given.
  correction_exceeded = false;
  RealType x0_norm = 0.0;
  const bool monitor_correction = max_rel_correction > 0.0 && this->initial_guess &&
                                  (!B || pc_side == PreconditionerSide::LEFT) &&
                                  (x0_norm = linalg::Norml2(comm, x)) > 0.0;

  // Begin iterations. A left-preconditioned solve whose true residual check fails (see
  // SetTrueResidualCheck) is solved again from zero if it started from a nonzero initial
  // guess (phase 1). If the check still fails, the iterate is continued with right
  // preconditioning (phase 2), on the true residual, to test whether a nearby vector
  // satisfies the check; the iterate is kept if one does, else the solve is falsely
  // converged.
  converged = false;
  this->false_converged = false;
  stagnated = false;
  res_hist.clear();
  int it = 0, restart = 0, phase = 0;
  PreconditionerSide side = pc_side;
  bool nonzero_guess = false;
  RealType res_bound = 0.0, norm_b = 0.0, res_left = 0.0, pres_left = 0.0;
  VecType x_left;
  if (print_opts.iterations)
  {
    Mpi::Print(comm, "{}Residual norms for GMRES solve\n",
               std::string(tab_width + int_width - 1, ' '));
  }
  arnoldi_dim = 0;
  while (true)
  {
    const int restart0 = restart, it_max = (phase == 0) ? max_it : it + max_it;
    const bool from_x = (phase == 2);
    for (; it < it_max; restart++)
    {
      // Initialize.
      arnoldi_dim = 0;
      if (phase == 0)
      {
        true_beta =
            CycleResidual(comm, side, A, B, b, x, r, V[0], it == 0, this->initial_guess,
                          max_rel_correction <= 0.0, initial_res, this->use_timer);
      }
      else
      {
        InitialResidual(side, A, B, b, x, r, V[0], (from_x || restart > restart0),
                        this->use_timer);
        true_beta = linalg::Norml2(comm, r);
      }
      CheckDot(true_beta, "GMRES residual norm is not valid: beta = ");
      if (it == 0)
      {
        CheckDot(initial_res, "GMRES residual norm is not valid: initial_res = ");
        eps = std::max(rel_tol * initial_res, abs_tol);

        // The residual of a zero initial guess is initial_res.
        nonzero_guess = (true_beta != initial_res);
      }
      else if (restart > restart0 && beta > 0.0 &&
               std::abs(beta - true_beta) > 0.1 * true_beta && print_opts.warnings)
      {
        Mpi::Print(
            comm,
            "{}GMRES residual at restart ({:.6e}) is far from the residual norm estimate "
            "from the recursion formula ({:.6e}) (initial residual = {:.6e})\n",
            std::string(tab_width, ' '), true_beta, beta, initial_res);
      }
      beta = true_beta;
      if (beta <= eps)
      {
        converged = true;
        break;
      }
      if (it == 0 || restart == restart0)
      {
        res_hist.push_back(beta);
      }

      V[0] = 0.0;
      V[0].Add(1.0 / beta, r);
      std::ranges::fill(s, 0.0);
      s[0] = beta;

      int j = 0;
      for (;; j++, it++)
      {
        if (print_opts.iterations)
        {
          Mpi::Print(comm, "{}{:{}d} (restart {:d}) KSP residual norm {:.6e}\n",
                     std::string(tab_width, ' '), it, int_width, restart, beta);
        }
        VecType &w = V[j + 1];
        if (w.Size() == 0)
        {
          Update(j);
        }
        {
          perf::ScopedTally t(this->perf_apply);
          ApplyBA(side, A, B, V[j], w, r, this->use_timer);
        }
        Arnoldi(j);

        beta = std::abs(s[j + 1]);
        CheckDot(beta, "GMRES residual norm is not valid: beta = ");
        converged = (beta <= eps);
        if (monitor_correction && restart == 0)
        {
          const RealType corr = CorrectionNorm(j);
          correction_exceeded = (corr > max_rel_correction * (x0_norm + corr));
        }
        if (converged || correction_exceeded || Stagnated(beta) || j + 1 == max_dim ||
            it + 1 == it_max || (phase == 2 && !std::isfinite(beta)))
        {
          it++;
          break;
        }
      }

      // Columns 0, ..., j - 1 of the Hessenberg matrix and the basis vectors V[0], ...,
      // V[j] are final (with CGS2, column j and V[j + 1] miss their reorthogonalization).
      // The right-preconditioned continuation of a left-preconditioned solve has no Arnoldi
      // relation for B A (see GetArnoldiRelation).
      arnoldi_dim = (side == pc_side) ? j : 0;

      // Reconstruct the solution (for restart or due to convergence or maximum iterations).
      BackSubstitute(H, max_dim + 1, j, s);
      if (!B || side == PreconditionerSide::LEFT)
      {
        for (int k = 0; k <= j; k++)
        {
          x.Add(s[k], V[k]);
        }
      }
      else  // B && side == PreconditionerSide::RIGHT
      {
        r = 0.0;
        for (int k = 0; k <= j; k++)
        {
          r.Add(s[k], V[k]);
        }
        ApplyB(B, r, V[0], this->use_timer);
        x += V[0];
      }
      if (converged || correction_exceeded || stagnated ||
          (phase == 2 && !std::isfinite(beta)))
      {
        break;
      }
    }
    if (phase == 0 && !(converged && it > 0 && B && side == PreconditionerSide::LEFT &&
                        true_res_tol > 0.0 && rel_tol * initial_res >= abs_tol))
    {
      break;
    }

    // Check the true residual (see SetTrueResidualCheck). A solve from zero (phase 1) which
    // does not converge leaves the converged iterate from the initial guess to continue.
    RealType res = res_left;
    if (phase == 1 && !converged)
    {
      x = x_left;
    }
    else
    {
      A->Mult(x, r);
      linalg::AXPBY(1.0, b, -1.0, r);
      res = linalg::Norml2(comm, r);
    }
    if (phase == 0)
    {
      norm_b = linalg::Norml2(comm, b);
      res_bound = std::max(true_res_tol, 1.0e7 * rel_tol) * norm_b;
    }
    if (phase < 2)
    {
      if (res <= res_bound)
      {
        break;
      }
      if (phase == 0 || converged)
      {
        // Keep the left-preconditioned iterate and its explicit preconditioned residual.
        if (x_left.Size() != x.Size())
        {
          x_left.SetSize(x.Size());
          x_left.UseDevice(true);
        }
        x_left = x;
        res_left = res;
        ApplyB(B, r, V[0], this->use_timer);
        pres_left = linalg::Norml2(comm, V[0]);
      }
      if (std::isfinite(res))
      {
        // A nonzero initial guess can leave residual components which the preconditioned
        // residual does not see: solve again from zero first.
        const bool resolve = (phase == 0 && nonzero_guess);
        Mpi::Warning(comm,
                     "GMRES converged on the preconditioned residual ({:.3e} relative) but "
                     "the true residual norm(b-Ax)/norm(b) is {:.3e}: {}!\n",
                     pres_left / initial_res, res / norm_b,
                     resolve
                         ? "solving again from zero"
                         : "continuing on the true residual with right preconditioning");
        phase = resolve ? 1 : 2;
        if (phase == 2)
        {
          side = PreconditionerSide::RIGHT;
          eps = 0.5 * res_bound;
        }
        beta = 0.0;
        converged = stagnated = false;
        res_hist.clear();
        restart++;
        continue;
      }
    }
    else
    {
      // The continuation must satisfy the check close to the iterate, which is kept (the
      // continuation only minimizes the true residual and can drift along the resonant
      // components which the preconditioned residual resolves).
      V[0] = x;
      V[0] -= x_left;
      const RealType dx = linalg::Norml2(comm, V[0]), norm_x = linalg::Norml2(comm, x_left);
      x = x_left;
      if (res <= res_bound && dx <= 1.0e-4 * norm_x)
      {
        Mpi::Warning(comm,
                     "GMRES with right preconditioning reduced the true residual "
                     "norm(b-Ax)/norm(b) to {:.3e} within {:.1e} of the solution, which is "
                     "kept (true residual {:.3e}, preconditioned residual {:.3e} relative, "
                     "{:d} iterations in total)!\n",
                     res / norm_b, dx / norm_x, res_left / norm_b, pres_left / initial_res,
                     it);
        converged = true;
        beta = pres_left;
        break;
      }
      Mpi::Warning(comm,
                   "GMRES with right preconditioning reached a true residual "
                   "norm(b-Ax)/norm(b) of {:.3e} at {:.1e} of the solution!\n",
                   res / norm_b, dx / norm_x);
    }
    converged = false;
    this->false_converged = true;
    Mpi::Warning(comm,
                 "GMRES converged on the preconditioned residual ({:.3e} relative) but the "
                 "true residual norm(b-Ax)/norm(b) is {:.3e}: the preconditioner is "
                 "unstable (false convergence)!\n",
                 pres_left / initial_res, res_left / norm_b);
    beta = pres_left;
    break;
  }
  if (print_opts.iterations)
  {
    Mpi::Print(comm, "{}{:{}d} (restart {:d}) KSP residual norm {:.6e}\n",
               std::string(tab_width, ' '), it, int_width, restart, beta);
  }
  if (correction_exceeded)
  {
    if (print_opts.summary || print_opts.warnings)
    {
      Mpi::Print(
          comm,
          "{}GMRES solver stopped in {:d} iteration{}: the correction to the initial "
          "guess exceeds {:.3e} of the solution\n",
          std::string(tab_width, ' '), it, (it == 1) ? "" : "s", max_rel_correction);
    }
  }
  else if ((converged || print_unconverged) &&
           (print_opts.summary || (print_opts.warnings && eps > 0.0 && !converged)))
  {
    Mpi::Print(comm, "{}GMRES solver {} in {:d} iteration{}", std::string(tab_width, ' '),
               converged ? "converged" : "did NOT converge", it, (it == 1) ? "" : "s");
    if (it > 0)
    {
      Mpi::Print(comm, " (avg. reduction factor: {:.3e}){}\n",
                 std::pow(beta / initial_res, 1.0 / it),
                 stagnated ? fmt::format(", stagnated: residual reduced by less than "
                                         "{:.1e} over the last {:d} iterations",
                                         stag_tol, stag_it)
                           : "");
    }
    else
    {
      Mpi::Print(comm, "\n");
    }
  }
  final_res = beta;
  final_it = it;
  final_restarts = converged ? restart : std::max(restart - 1, 0);
}

template <OperatorType OperType>
void FgmresSolver<OperType>::Initialize() const
{
  GmresSolver<OperType>::Initialize();
  constexpr int init_size = 5;
  Z.resize(max_dim + 1);
  for (int j = 0; j < std::min(init_size, max_dim + 1); j++)
  {
    Z[j].SetSize(A->Height());
    Z[j].UseDevice(true);
  }
}

template <OperatorType OperType>
void FgmresSolver<OperType>::Update(int j) const
{
  // Add storage for basis vectors in increments.
  GmresSolver<OperType>::Update(j);
  constexpr int add_size = 10;
  for (int k = j + 1; k < std::min(j + 1 + add_size, max_dim + 1); k++)
  {
    Z[k].SetSize(A->Height());
    Z[k].UseDevice(true);
  }
}

template <OperatorType OperType>
void FgmresSolver<OperType>::Mult(const VecType &b, VecType &x) const
{
  // Set up workspace.
  RealType beta = 0.0, true_beta, eps = 0.0;
  MFEM_VERIFY(A && B, "Operator and preconditioner must be set for FgmresSolver::Mult!");
  MFEM_ASSERT(A->Width() == x.Size() && A->Height() == b.Size(),
              "Size mismatch for FgmresSolver::Mult!");
  Initialize();

  // Begin iterations.
  converged = false;
  this->stagnated = false;
  this->res_hist.clear();
  int it = 0, restart = 0;
  if (print_opts.iterations)
  {
    Mpi::Print(comm, "{}Residual norms for FGMRES solve\n",
               std::string(tab_width + int_width - 1, ' '));
  }
  for (; it < max_it; restart++)
  {
    // Initialize.
    true_beta = CycleResidual(comm, PreconditionerSide::RIGHT, A, B, b, x, Z[0], V[0],
                              it == 0, this->initial_guess, max_rel_correction <= 0.0,
                              initial_res, this->use_timer);
    CheckDot(true_beta, "FGMRES residual norm is not valid: beta = ");
    if (it == 0)
    {
      CheckDot(initial_res, "FGMRES residual norm is not valid: initial_res = ");
      eps = std::max(rel_tol * initial_res, abs_tol);
    }
    else if (beta > 0.0 && std::abs(beta - true_beta) > 0.1 * true_beta &&
             print_opts.warnings)
    {
      Mpi::Print(
          comm,
          "{}FGMRES residual at restart ({:.6e}) is far from the residual norm estimate "
          "from the recursion formula ({:.6e}) (initial residual = {:.6e})\n",
          std::string(tab_width, ' '), true_beta, beta, initial_res);
    }
    beta = true_beta;
    if (beta <= eps)
    {
      converged = true;
      break;
    }
    if (it == 0)
    {
      this->res_hist.push_back(beta);
    }

    V[0] = 0.0;
    V[0].Add(1.0 / beta, Z[0]);
    std::ranges::fill(s, 0.0);
    s[0] = beta;

    int j = 0;
    for (;; j++, it++)
    {
      if (print_opts.iterations)
      {
        Mpi::Print(comm, "{}{:{}d} (restart {:d}) KSP residual norm {:.6e}\n",
                   std::string(tab_width, ' '), it, int_width, restart, beta);
      }
      VecType &w = V[j + 1];
      if (w.Size() == 0)
      {
        Update(j);
      }
      {
        perf::ScopedTally t(this->perf_apply);
        ApplyBA(PreconditionerSide::RIGHT, A, B, V[j], w, Z[j], this->use_timer);
      }
      this->Arnoldi(j);

      beta = std::abs(s[j + 1]);
      CheckDot(beta, "FGMRES residual norm is not valid: beta = ");
      converged = (beta <= eps);
      if (converged || this->Stagnated(beta) || j + 1 == max_dim || it + 1 == max_it)
      {
        it++;
        break;
      }
    }

    // Reconstruct the solution (for restart or due to convergence or maximum iterations).
    // With CGS2, Z[k] preconditions V[k] before its reorthogonalization, so the
    // preconditioned final basis is Z U⁻¹.
    BackSubstitute(H, max_dim + 1, j, s);
    if (gs_orthog == Orthogonalization::CGS2)
    {
      BackSubstitute(U, max_dim + 1, j, s);
    }
    for (int k = 0; k <= j; k++)
    {
      x.Add(s[k], Z[k]);
    }
    if (converged || this->stagnated)
    {
      break;
    }
  }
  if (print_opts.iterations)
  {
    Mpi::Print(comm, "{}{:{}d} (restart {:d}) KSP residual norm {:.6e}\n",
               std::string(tab_width, ' '), it, int_width, restart, beta);
  }
  if ((converged || print_unconverged) &&
      (print_opts.summary || (print_opts.warnings && eps > 0.0 && !converged)))
  {
    Mpi::Print(comm, "{}FGMRES solver {} in {:d} iteration{}", std::string(tab_width, ' '),
               converged ? "converged" : "did NOT converge", it, (it == 1) ? "" : "s");
    if (it > 0)
    {
      Mpi::Print(comm, " (avg. reduction factor: {:.3e}){}\n",
                 std::pow(beta / initial_res, 1.0 / it),
                 this->stagnated ? fmt::format(", stagnated: residual reduced by less than "
                                               "{:.1e} over the last {:d} iterations",
                                               this->stag_tol, this->stag_it)
                                 : "");
    }
    else
    {
      Mpi::Print(comm, "\n");
    }
  }
  final_res = beta;
  final_it = it;
  final_restarts = converged ? restart : std::max(restart - 1, 0);
}

template class IterativeSolver<Operator>;
template class IterativeSolver<ComplexOperator>;
template class CgSolver<Operator>;
template class CgSolver<ComplexOperator>;
template class GmresSolver<Operator>;
template class GmresSolver<ComplexOperator>;
template class FgmresSolver<Operator>;
template class FgmresSolver<ComplexOperator>;

}  // namespace palace
