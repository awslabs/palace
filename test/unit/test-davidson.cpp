// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>
#include <Eigen/Dense>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "linalg/davidson.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "utils/communication.hpp"

namespace palace
{

using namespace Catch::Matchers;

namespace
{

// The stencil [s - a, dᵢ, s + a] on the local rows of each process (a block diagonal
// matrix): symmetric for a = 0, skew-symmetric for d = 0 and s = 0.
class StencilOperator : public Operator
{
  const std::vector<double> d;
  const double s, a;

public:
  StencilOperator(std::vector<double> d, double s = 0.0, double a = 0.0)
    : Operator(d.size()), d(std::move(d)), s(s), a(a)
  {
  }

  void Mult(const Vector &x, Vector &y) const override
  {
    const auto *X = x.HostRead();
    auto *Y = y.HostWrite();
    for (int i = 0; i < height; i++)
    {
      Y[i] = d[i] * X[i] + ((i > 0) ? (s - a) * X[i - 1] : 0.0) +
             ((i < height - 1) ? (s + a) * X[i + 1] : 0.0);
    }
  }

  void MultTranspose(const Vector &x, Vector &y) const override
  {
    const auto *X = x.HostRead();
    auto *Y = y.HostWrite();
    for (int i = 0; i < height; i++)
    {
      Y[i] = d[i] * X[i] + ((i > 0) ? (s + a) * X[i - 1] : 0.0) +
             ((i < height - 1) ? (s - a) * X[i + 1] : 0.0);
    }
  }

  // Local block as a dense matrix (real part re, imaginary part im).
  static Eigen::MatrixXcd Dense(const StencilOperator *re, const StencilOperator *im)
  {
    const int n = re ? re->height : im->height;
    Eigen::MatrixXcd A = Eigen::MatrixXcd::Zero(n, n);
    auto Add = [&](const StencilOperator &op, std::complex<double> c)
    {
      for (int i = 0; i < n; i++)
      {
        A(i, i) += c * op.d[i];
        if (i > 0)
        {
          A(i, i - 1) += c * (op.s - op.a);
        }
        if (i < n - 1)
        {
          A(i, i + 1) += c * (op.s + op.a);
        }
      }
    };
    if (re)
    {
      Add(*re, 1.0);
    }
    if (im)
    {
      Add(*im, std::complex<double>(0.0, 1.0));
    }
    return A;
  }
};

// Global indices of the local rows.
std::vector<double> GlobalIndices(MPI_Comm comm, int n)
{
  int offset = 0;
  MPI_Exscan(&n, &offset, 1, MPI_INT, MPI_SUM, comm);
  if (Mpi::Rank(comm) == 0)
  {
    offset = 0;
  }
  std::vector<double> g(n);
  for (int i = 0; i < n; i++)
  {
    g[i] = offset + i;
  }
  return g;
}

// All the values of every process, on every process.
std::vector<std::complex<double>> GatherAll(MPI_Comm comm,
                                            const std::vector<std::complex<double>> &local)
{
  const int np = Mpi::Size(comm);
  int n = local.size();
  std::vector<int> counts(np), displs(np + 1, 0);
  MPI_Allgather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);
  for (int p = 0; p < np; p++)
  {
    displs[p + 1] = displs[p] + counts[p];
  }
  std::vector<std::complex<double>> all(displs[np]);
  MPI_Allgatherv(local.data(), n, MPI_C_DOUBLE_COMPLEX, all.data(), counts.data(),
                 displs.data(), MPI_C_DOUBLE_COMPLEX, comm);
  return all;
}

// Diagonal preconditioner z -> zᵢ fᵢ / tᵢ: the inverse of a diagonal approximation t of the
// shifted operator, made inexact by the factors f.
DavidsonEigenSolver::Preconditioner
DiagonalPreconditioner(std::vector<std::complex<double>> t, std::vector<double> f)
{
  return [t = std::move(t), f = std::move(f)](const ComplexVector &r, ComplexVector &z)
  {
    const auto *RR = r.Real().HostRead(), *RI = r.Imag().HostRead();
    auto *ZR = z.Real().HostWrite(), *ZI = z.Imag().HostWrite();
    for (int i = 0; i < r.Size(); i++)
    {
      const auto v = f[i] * std::complex<double>(RR[i], RI[i]) / t[i];
      ZR[i] = v.real();
      ZI[i] = v.imag();
    }
  };
}

std::vector<double> Factors(const std::vector<double> &g, double eps)
{
  std::vector<double> f(g.size());
  for (std::size_t i = 0; i < g.size(); i++)
  {
    f[i] = 1.0 + eps * std::cos(1.7 * g[i]);
  }
  return f;
}

}  // namespace

TEST_CASE("Davidson kernels", "[davidson][Serial][Parallel]")
{
  // LocalBlockDot and BasisTransform against inner products and linear combinations of
  // single vectors.
  const int n = 3001, m = 7, nw = 4, r = 3;
  std::vector<ComplexVector> V(m), W(nw);
  std::vector<const ComplexVector *> Wp;
  for (int j = 0; j < m + nw; j++)
  {
    auto &v = (j < m) ? V[j] : W[j - m];
    v.SetSize(n);
    v.UseDevice(true);
    linalg::SetRandom(Mpi::World(), v, j + 1);
  }
  for (const auto &w : W)
  {
    Wp.push_back(&w);
  }
  std::vector<std::complex<double>> h(m * nw), g(nw);
  linalg::LocalBlockDot(V, m, Wp, h.data(), g.data());
  for (int b = 0; b < nw; b++)
  {
    for (int j = 0; j < m; j++)
    {
      const auto ref = linalg::LocalDot(W[b], V[j]);
      CHECK(std::abs(h[j + m * b] - ref) <= 1.0e-12 * n);
    }
    const auto ref = linalg::LocalDot(W[b], W[0]);
    CHECK(std::abs(g[b] - ref) <= 1.0e-12 * n);
  }

  Eigen::MatrixXcd Q = Eigen::MatrixXcd::Random(m, r);
  std::vector<ComplexVector> X(r);
  for (int i = 0; i < r; i++)
  {
    X[i].SetSize(n);
    X[i].UseDevice(true);
    X[i] = 0.0;
    for (int j = 0; j < m; j++)
    {
      X[i].AXPY(Q(j, i), V[j]);
    }
  }
  linalg::BasisTransform(V, m, r, Q.data());
  for (int i = 0; i < r; i++)
  {
    X[i].AXPY(-1.0, V[i]);
    CHECK(std::sqrt(linalg::LocalDot(X[i], X[i]).real()) <= 1.0e-12 * n);
  }
}

TEST_CASE("Davidson eigensolver: linear problem", "[davidson][Serial][Parallel]")
{
  // K x = μ M x with K a real symmetric stencil and M = c I, c complex (an operator applied
  // by its real and imaginary parts): μ = κ / c for the eigenvalues κ of K. The iteration
  // restarts several times.
  MPI_Comm comm = Mpi::World();
  const int n = 300, nev = 6;
  const double sigma = 10.5;
  const std::complex<double> c(1.0, 0.001);
  const auto g = GlobalIndices(comm, n);
  std::vector<double> d(n);
  for (int i = 0; i < n; i++)
  {
    d[i] = 1.0 + g[i];
  }
  StencilOperator Kr(d, 0.02), Mr(std::vector<double>(n, c.real())),
      Mi(std::vector<double>(n, c.imag()));
  ComplexWrapperOperator K(&Kr, nullptr), M(&Mr, &Mi);

  // Reference: the eigenvalues of the local blocks.
  std::vector<std::complex<double>> ref;
  {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(
        StencilOperator::Dense(&Kr, nullptr).real(), Eigen::EigenvaluesOnly);
    std::vector<std::complex<double>> local(n);
    for (int i = 0; i < n; i++)
    {
      local[i] = es.eigenvalues()(i) / c;
    }
    ref = GatherAll(comm, local);
    std::erase_if(ref, [&](auto l) { return l.real() < sigma; });
    std::sort(ref.begin(), ref.end(), [](auto a, auto b) { return a.real() < b.real(); });
  }

  std::vector<std::complex<double>> t(n);
  for (int i = 0; i < n; i++)
  {
    t[i] = d[i] - sigma * c;
  }
  mfem::Array<int> dbc_tdof_list;
  for (int track : {1, 0})
  {
    DavidsonEigenSolver eigen(comm, 0, nullptr, dbc_tdof_list);
    eigen.SetOperators(K, M, EigenvalueSolver::ScaleType::NONE);
    eigen.SetNumModes(nev, 10);
    eigen.SetTol(1.0e-10);
    eigen.SetMaxIter(200);
    eigen.SetShiftInvert(sigma);
    eigen.SetPreconditioner(DiagonalPreconditioner(t, Factors(g, 0.2)));
    eigen.SetTracking(track);
    REQUIRE(eigen.Solve() == nev);
    REQUIRE(!eigen.HandedOver());
    for (int i = 0; i < nev; i++)
    {
      const auto l = eigen.GetEigenvalue(i);
      CHECK(std::abs(l - ref[i]) <= 1.0e-8 * std::abs(ref[i]));
      CHECK(eigen.GetError(i, EigenvalueSolver::ErrorType::ABSOLUTE) <= 1.0e-6);
    }
  }
}

TEST_CASE("Davidson eigensolver: quadratic problem", "[davidson][Serial][Parallel]")
{
  // (K + λ C + λ² M) x = 0 with K a real symmetric stencil, C = c I and M = m I (complex):
  // m λ² + c λ + κ = 0 for the eigenvalues κ of K.
  MPI_Comm comm = Mpi::World();
  const int n = 250, nev = 5;
  const double target = 3.2, cd = 0.05;
  const std::complex<double> I(0.0, 1.0), sigma = I * target, mc(1.0, -0.002);
  const auto g = GlobalIndices(comm, n);
  std::vector<double> d(n);
  for (int i = 0; i < n; i++)
  {
    d[i] = 1.0 + g[i];
  }
  StencilOperator Kr(d, 0.02), Cr(std::vector<double>(n, cd)),
      Mr(std::vector<double>(n, mc.real())), Mi(std::vector<double>(n, mc.imag()));
  ComplexWrapperOperator K(&Kr, nullptr), C(&Cr, nullptr), M(&Mr, &Mi);

  std::vector<std::complex<double>> ref;
  {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(
        StencilOperator::Dense(&Kr, nullptr).real(), Eigen::EigenvaluesOnly);
    std::vector<std::complex<double>> local(n);
    for (int i = 0; i < n; i++)
    {
      local[i] = (-cd + std::sqrt(std::complex<double>(cd * cd, 0.0) -
                                  4.0 * mc * es.eigenvalues()(i))) /
                 (2.0 * mc);
    }
    ref = GatherAll(comm, local);
    std::erase_if(ref, [&](auto l) { return l.imag() < target; });
    std::sort(ref.begin(), ref.end(), [](auto a, auto b) { return a.imag() < b.imag(); });
  }

  std::vector<std::complex<double>> t(n);
  for (int i = 0; i < n; i++)
  {
    t[i] = d[i] + sigma * cd + sigma * sigma * mc;
  }
  mfem::Array<int> dbc_tdof_list;
  DavidsonEigenSolver eigen(comm, 0, nullptr, dbc_tdof_list);
  eigen.SetOperators(K, C, M, EigenvalueSolver::ScaleType::NONE);
  eigen.SetNumModes(nev, 12);
  eigen.SetTol(1.0e-10);
  eigen.SetMaxIter(200);
  eigen.SetShiftInvert(sigma);
  eigen.SetPreconditioner(DiagonalPreconditioner(t, Factors(g, 0.2)));
  REQUIRE(eigen.Solve() == nev);
  for (int i = 0; i < nev; i++)
  {
    CHECK(std::abs(eigen.GetEigenvalue(i) - ref[i]) <= 1.0e-8 * std::abs(ref[i]));
  }

  // Without a restart allowed and without a solver to hand the problem over to, no
  // eigenpair is returned.
  eigen.SetMaxIter(0);
  CHECK(eigen.Solve() == 0);
}

TEST_CASE("Davidson eigensolver: nearest eigenvalue and search region",
          "[davidson][Serial][Parallel]")
{
  // Diagonal quadratic problem with one strongly damped mode (quality factor 2) which is
  // the nearest to the target, the others with a quality factor of thousands. One mode is
  // requested: the damped one must be returned as long as the search region allows it (it
  // is not to be passed by for a farther mode which converges first), and the next one
  // when the minimum quality factor excludes it.
  MPI_Comm comm = Mpi::World();
  const int n = 200;
  const double target = 3.9;
  const std::complex<double> I(0.0, 1.0), sigma = I * target;
  const auto g = GlobalIndices(comm, n);
  std::vector<double> k(n), cd(n);
  std::vector<std::complex<double>> t(n);
  for (int i = 0; i < n; i++)
  {
    const double w = 3.0 + 0.5 * g[i];
    const bool damped = (g[i] == 2.0);
    k[i] = damped ? 4.2 * 4.2 : w * w;
    cd[i] = damped ? 2.0 : 1.0e-3;
    t[i] = k[i] + sigma * cd[i] + sigma * sigma;
  }
  StencilOperator Kr(k), Cr(cd), Mr(std::vector<double>(n, 1.0));
  ComplexWrapperOperator K(&Kr, nullptr), C(&Cr, nullptr), M(&Mr, nullptr);
  const std::complex<double> l_damped = -1.0 + I * std::sqrt(4.2 * 4.2 - 1.0);
  const std::complex<double> l_next = -5.0e-4 + I * std::sqrt(4.5 * 4.5 - 2.5e-7);

  mfem::Array<int> dbc_tdof_list;
  for (double q_min : {1.0, 5.0})
  {
    DavidsonEigenSolver eigen(comm, 0, nullptr, dbc_tdof_list);
    eigen.SetOperators(K, C, M, EigenvalueSolver::ScaleType::NONE);
    eigen.SetNumModes(1, 12);
    eigen.SetTol(1.0e-10);
    eigen.SetMaxIter(200);
    eigen.SetShiftInvert(sigma);
    eigen.SetMinQualityFactor(q_min);
    eigen.SetPreconditioner(DiagonalPreconditioner(t, Factors(g, 0.3)));
    REQUIRE(eigen.Solve() == 1);
    const auto ref = (q_min < 2.0) ? l_damped : l_next;
    CHECK(std::abs(eigen.GetEigenvalue(0) - ref) <= 1.0e-8 * std::abs(ref));
  }
}

TEST_CASE("Davidson eigensolver: Ritz value on the wrong side of the target",
          "[davidson][Serial][Parallel]")
{
  // The eigenvalue nearest to the target (10.45 for the target 10.4, the next one near 11)
  // starts with a Ritz vector which has a component of the lowest eigenvector: its Ritz
  // value is below the target. With a start vector for the next eigenpair too, that one
  // is accepted first; the nearest one must still be found and returned (a Ritz pair on
  // the wrong side of the target is not wanted, and was never worked on).
  MPI_Comm comm = Mpi::World();
  const int n = 300;
  const double sigma = 10.4;
  const auto g = GlobalIndices(comm, n);
  std::vector<double> d(n);
  std::vector<std::complex<double>> t(n);
  for (int i = 0; i < n; i++)
  {
    d[i] = (g[i] == 9.0) ? 10.45 : 1.0 + g[i];
    t[i] = d[i] - sigma;
  }
  StencilOperator Kr(d, 0.002), Mr(std::vector<double>(n, 1.0));
  ComplexWrapperOperator K(&Kr, nullptr), M(&Mr, nullptr);

  double ref = 0.0;
  {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(
        StencilOperator::Dense(&Kr, nullptr).real(), Eigen::EigenvaluesOnly);
    double local = 1.0e300;
    for (int i = 0; i < n; i++)
    {
      if (es.eigenvalues()(i) >= sigma)
      {
        local = std::min(local, es.eigenvalues()(i));
      }
    }
    MPI_Allreduce(&local, &ref, 1, MPI_DOUBLE, MPI_MIN, comm);
  }
  REQUIRE(std::abs(ref - 10.45) < 1.0e-3);

  ComplexVector v1(n), v2(n);
  v1.UseDevice(true);
  v2.UseDevice(true);
  v1 = 0.0;
  v2 = 0.0;
  for (int i = 0; i < n; i++)
  {
    if (g[i] == 10.0)
    {
      v1.Real()[i] = 1.0;
    }
    if (g[i] == 9.0)
    {
      v2.Real()[i] = 1.0;
    }
    if (g[i] == 0.0)
    {
      v2.Real()[i] = 0.1;
    }
  }
  mfem::Array<int> dbc_tdof_list;
  DavidsonEigenSolver eigen(comm, 0, nullptr, dbc_tdof_list);
  eigen.SetOperators(K, M, EigenvalueSolver::ScaleType::NONE);
  eigen.SetNumModes(1, 12);
  eigen.SetTol(1.0e-10);
  eigen.SetMaxIter(200);
  eigen.SetShiftInvert(sigma);
  eigen.SetPreconditioner(DiagonalPreconditioner(t, Factors(g, 0.2)));
  eigen.AddInitialVector(v1);
  eigen.AddInitialVector(v2);
  REQUIRE(eigen.Solve() == 1);
  CHECK(std::abs(eigen.GetEigenvalue(0) - ref) <= 1.0e-8 * ref);
}

TEST_CASE("Davidson eigensolver: operators which are not symmetric",
          "[davidson][Serial][Parallel]")
{
  // K Hermitian with an imaginary skew-symmetric part (as with Floquet periodic boundary
  // conditions), M = I: the images of the search space are stored.
  MPI_Comm comm = Mpi::World();
  const int n = 120, nev = 4;
  const double sigma = 20.5;
  const auto g = GlobalIndices(comm, n);
  std::vector<double> d(n);
  for (int i = 0; i < n; i++)
  {
    d[i] = 1.0 + g[i];
  }
  StencilOperator Kr(d, 0.02), Ki(std::vector<double>(n, 0.0), 0.0, 0.05),
      Mr(std::vector<double>(n, 1.0));
  ComplexWrapperOperator K(&Kr, &Ki), M(&Mr, nullptr);

  std::vector<std::complex<double>> ref;
  {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> es(StencilOperator::Dense(&Kr, &Ki),
                                                       Eigen::EigenvaluesOnly);
    std::vector<std::complex<double>> local(n);
    for (int i = 0; i < n; i++)
    {
      local[i] = es.eigenvalues()(i);
    }
    ref = GatherAll(comm, local);
    std::erase_if(ref, [&](auto l) { return l.real() < sigma; });
    std::sort(ref.begin(), ref.end(), [](auto a, auto b) { return a.real() < b.real(); });
  }

  std::vector<std::complex<double>> t(n);
  for (int i = 0; i < n; i++)
  {
    t[i] = d[i] - sigma;
  }
  mfem::Array<int> dbc_tdof_list;
  DavidsonEigenSolver eigen(comm, 0, nullptr, dbc_tdof_list);
  eigen.SetOperators(K, M, EigenvalueSolver::ScaleType::NONE);
  eigen.SetSymmetric(false);
  eigen.SetNumModes(nev, 9);
  eigen.SetTol(1.0e-10);
  eigen.SetMaxIter(200);
  eigen.SetShiftInvert(sigma);
  eigen.SetPreconditioner(DiagonalPreconditioner(t, Factors(g, 0.2)));
  REQUIRE(eigen.Solve() == nev);
  for (int i = 0; i < nev; i++)
  {
    CHECK(std::abs(eigen.GetEigenvalue(i) - ref[i]) <= 1.0e-8 * std::abs(ref[i]));
  }
}

TEST_CASE("Davidson eigensolver: backward error of the returned eigenpairs",
          "[davidson][Serial][Parallel]")
{
  // The quadratic problem above with a preconditioner which is 10⁻⁴ times an approximate
  // inverse of the shifted operator: the acceptance test, which sees the preconditioned
  // residual, passes pairs whose residual is 10⁴ times too large. With the certification
  // they are not returned (no eigenpair without a solver to hand the problem over to);
  // without it they are, with backward errors above what the tolerance allows.
  MPI_Comm comm = Mpi::World();
  const int n = 250, nev = 3;
  const double target = 3.2, cd = 0.05, tol = 1.0e-10;
  const std::complex<double> I(0.0, 1.0), sigma = I * target;
  const auto g = GlobalIndices(comm, n);
  std::vector<double> d(n);
  std::vector<std::complex<double>> t(n);
  for (int i = 0; i < n; i++)
  {
    d[i] = 1.0 + g[i];
    t[i] = d[i] + sigma * cd + sigma * sigma;
  }
  StencilOperator Kr(d, 0.02), Cr(std::vector<double>(n, cd)),
      Mr(std::vector<double>(n, 1.0));
  ComplexWrapperOperator K(&Kr, nullptr), C(&Cr, nullptr), M(&Mr, nullptr);
  auto scaled = Factors(g, 0.2);
  for (auto &f : scaled)
  {
    f *= 1.0e-4;
  }
  mfem::Array<int> dbc_tdof_list;
  for (bool certify : {false, true})
  {
    DavidsonEigenSolver eigen(comm, 0, nullptr, dbc_tdof_list);
    eigen.SetOperators(K, C, M, EigenvalueSolver::ScaleType::NONE);
    eigen.SetNumModes(nev, 12);
    eigen.SetTol(tol);
    eigen.SetMaxIter(200);
    eigen.SetShiftInvert(sigma);
    eigen.SetPreconditioner(DiagonalPreconditioner(t, scaled));
    eigen.SetCertification(certify);
    const int num_conv = eigen.Solve();
    if (certify)
    {
      CHECK(num_conv == 0);
      continue;
    }
    REQUIRE(num_conv == nev);
    double worst = 0.0;
    for (int i = 0; i < nev; i++)
    {
      worst = std::max(worst, eigen.GetError(i, EigenvalueSolver::ErrorType::BACKWARD));
    }
    CHECK(worst > 100.0 * tol);
  }
}

}  // namespace palace
