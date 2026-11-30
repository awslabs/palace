// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <complex>
#include <functional>
#include <limits>
#include <memory>
#include <Eigen/Dense>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "linalg/energybalance.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "utils/communication.hpp"

namespace palace
{

using namespace std::complex_literals;

namespace
{

// Dense complex matrix as a ComplexOperator, for small serial tests.
class DenseTestOperator : public ComplexOperator
{
  Eigen::MatrixXcd A;

public:
  DenseTestOperator(const Eigen::MatrixXcd &A) : ComplexOperator(A.rows(), A.cols()), A(A)
  {
  }

  void Mult(const ComplexVector &x, ComplexVector &y) const override
  {
    y.SetSize(height);
    const auto *XR = x.Real().HostRead(), *XI = x.Imag().HostRead();
    Eigen::VectorXcd v(width);
    for (int i = 0; i < width; i++)
    {
      v(i) = {XR[i], XI[i]};
    }
    const Eigen::VectorXcd w = A * v;
    auto *YR = y.Real().HostWrite(), *YI = y.Imag().HostWrite();
    for (int i = 0; i < height; i++)
    {
      YR[i] = w(i).real();
      YI[i] = w(i).imag();
    }
  }

  void AddMult(const ComplexVector &x, ComplexVector &y,
               const std::complex<double> a = 1.0) const override
  {
    ComplexVector t;
    Mult(x, t);
    y.Add(a, t);
  }
};

ComplexVector ToComplexVector(const Eigen::VectorXcd &v)
{
  ComplexVector x(v.size());
  auto *XR = x.Real().HostWrite(), *XI = x.Imag().HostWrite();
  for (int i = 0; i < v.size(); i++)
  {
    XR[i] = v(i).real();
    XI[i] = v(i).imag();
  }
  return x;
}

// Quality factor Q = |ω| / (2 |Im{ω}|), as in eig.csv.
double QualityFactor(std::complex<double> omega)
{
  return 0.5 * std::abs(omega) / std::abs(omega.imag());
}

// Root of k + iω c - ω² m + a(ω) = 0 near ω₀, by Newton's method with the exact derivative.
std::complex<double>
NewtonRoot(std::complex<double> k, std::complex<double> c, std::complex<double> m,
           const std::function<std::complex<double>(std::complex<double>)> &a,
           const std::function<std::complex<double>(std::complex<double>)> &da,
           std::complex<double> omega0)
{
  std::complex<double> w = omega0;
  for (int it = 0; it < 50; it++)
  {
    w -= (k + 1i * w * c - w * w * m + a(w)) / (1i * c - 2.0 * w * m + da(w));
  }
  return w;
}

// Weakly damped test matrices: K Hermitian positive definite, M real symmetric positive
// definite with a small lossy (imaginary) part, and a low-rank real damping matrix C, so
// that the modes have Q ~ 1e6.
struct TestMatrices
{
  Eigen::MatrixXcd K, C, M;
};

TestMatrices MakeTestMatrices(int n)
{
  std::srand(1234);
  const Eigen::MatrixXcd R = Eigen::MatrixXcd::Random(n, n);
  const Eigen::MatrixXcd S = Eigen::MatrixXcd::Random(n, n);
  TestMatrices T;
  const Eigen::MatrixXd Sr = S.real();
  const Eigen::VectorXd u = Eigen::VectorXcd::Random(n).real();
  T.K = R * R.adjoint() + static_cast<double>(n) * Eigen::MatrixXcd::Identity(n, n);
  T.M = (Sr * Sr.transpose() + static_cast<double>(n) * Eigen::MatrixXd::Identity(n, n))
            .cast<std::complex<double>>();
  T.M -= std::complex<double>(0.0, 1.0e-7) * Eigen::MatrixXcd::Identity(n, n);
  T.C = (1.0e-6 * u * u.transpose()).cast<std::complex<double>>();
  return T;
}

// All eigenpairs (λ, x), λ = iω, of the quadratic eigenvalue problem (K + λ C + λ² M) x =
// 0, from its companion linearization.
Eigen::ComplexEigenSolver<Eigen::MatrixXcd> SolveQuadratic(const TestMatrices &T)
{
  const int n = T.K.rows();
  Eigen::MatrixXcd L = Eigen::MatrixXcd::Zero(2 * n, 2 * n);
  const Eigen::MatrixXcd Minv = T.M.inverse();
  L.topRightCorner(n, n) = Eigen::MatrixXcd::Identity(n, n);
  L.bottomLeftCorner(n, n) = -Minv * T.K;
  L.bottomRightCorner(n, n) = -Minv * T.C;
  return Eigen::ComplexEigenSolver<Eigen::MatrixXcd>(L);
}

}  // namespace

TEST_CASE("Energy balance decay rate", "[energybalance][Serial]")
{
  // Real forms (damping only): the decay rate is c / (2 m), whatever the frequency and the
  // stiffness form, to round-off relative to it although Q = 5e9.
  {
    const double c = 4.0e-10, m = 1.0;
    for (const double w_r : {2.0, 2.1})
    {
      for (const double k : {4.0, 3.0})
      {
        const auto g = DecayRateRoot(k, c, m, w_r, 0.0);
        REQUIRE(g.has_value());
        CHECK_THAT(*g, Catch::Matchers::WithinRel(0.5 * c / m, 1.0e-14));
      }
    }
  }

  // Lossy mass form (loss tangent t): at the frequency of the exact root, the decay rate is
  // that of the root, and at another frequency the quality factor is unchanged.
  {
    const double t = 4.0e-4, w0 = 2.0;
    const std::complex<double> k = w0 * w0, m = 1.0 - 1i * t;
    const auto w = w0 / std::sqrt(m);  // k - ω² m = 0
    REQUIRE(w.imag() > 0.0);
    const auto g = DecayRateRoot(k, 0.0, m, w.real(), 0.0);
    REQUIRE(g.has_value());
    CHECK_THAT(*g, Catch::Matchers::WithinRel(w.imag(), 1.0e-12));
    const auto g_off = DecayRateRoot(k, 0.0, m, 1.001 * w.real(), 0.0);
    REQUIRE(g_off.has_value());
    CHECK_THAT(QualityFactor({1.001 * w.real(), *g_off}),
               Catch::Matchers::WithinRel(QualityFactor(w), 1.0e-12));
  }

  // No real root: Im{k + iω c - ω² m} = γ² + 1 for k = 2i, c = 0, m = i, ω_r = 1.
  CHECK_FALSE(DecayRateRoot(2.0i, 0.0, 1.0i, 1.0, 0.0).has_value());

  // Frequency-dependent terms: a(ω) = β √(iω) (finite conductivity), β / (iω) (pole of the
  // second-order absorbing boundary condition), or a pole off the real axis (rational
  // impedance). At the frequency of the exact root, the decay rate is that of the root,
  // from a start with a 50% error.
  const int type = GENERATE(0, 1, 2, 3);
  const double beta = 1.0e-3;
  const std::complex<double> w_p = 3.0 + 0.2i;
  std::function<std::complex<double>(std::complex<double>)> a, da;
  switch (type)
  {
    case 0:
      a = [](std::complex<double>) { return 0.0; };
      da = [](std::complex<double>) { return 0.0; };
      break;
    case 1:
      a = [=](std::complex<double> w) { return beta * std::sqrt(1i * w); };
      da = [=](std::complex<double> w) { return 0.5i * beta / std::sqrt(1i * w); };
      break;
    case 2:
      a = [=](std::complex<double> w) { return beta / (1i * w); };
      da = [=](std::complex<double> w) { return -beta / (1i * w * w); };
      break;
    case 3:
      a = [=](std::complex<double> w) { return beta * w / (w - w_p); };
      da = [=](std::complex<double> w) { return -beta * w_p / ((w - w_p) * (w - w_p)); };
      break;
  }
  CAPTURE(type);
  const std::complex<double> k = 4.0, c = 2.0e-9, m = 1.0;
  const auto w = NewtonRoot(k, c, m, a, da, 2.0);
  REQUIRE(std::abs(k + 1i * w * c - w * w * m + a(w)) <= 1.0e-14 * std::abs(k));
  const auto [g, num_it] = EnergyBalanceDecayRate(k, c, m, a, w.real(), 1.5 * w.imag());
  CHECK(num_it > 0);
  CHECK(num_it <= 8);
  CHECK_THAT(g, Catch::Matchers::WithinRel(w.imag(), 1.0e-8));
}

TEST_CASE("Energy balance of eigenvectors", "[energybalance][Serial]")
{
  // Weakly damped quadratic eigenvalue problem with a lossy mass term: with the frequency
  // of an exact eigenpair, the energy balance of the eigenvector gives the eigenvalue,
  // whatever the error of its imaginary part. The relative error of its quality factor is
  // of the order of an error of the eigenvector, while an error of the same relative size
  // of the eigenvalue is amplified by 2Q in its quality factor.
  constexpr int n = 12;
  const auto T = MakeTestMatrices(n);
  const auto es = SolveQuadratic(T);
  DenseTestOperator K(T.K), C(T.C), M(T.M);
  MPI_Comm comm = Mpi::World();
  ComplexVector y(n);
  int num_checked = 0;
  for (int j = 0; j < 2 * n; j++)
  {
    const std::complex<double> w = es.eigenvalues()(j) / 1i;
    if (w.real() <= 0.0)
    {
      continue;
    }
    const ComplexVector x = ToComplexVector(es.eigenvectors().col(j).head(n));
    const double Q = QualityFactor(w);
    REQUIRE(Q > 1.0e5);

    // Exact eigenvector, with a 20% error of the imaginary part of the eigenvalue.
    int num_it = -1;
    const auto w_eb = GetEnergyBalanceFrequency(comm, x, {w.real(), 1.2 * w.imag()}, K, &C,
                                                M, nullptr, y, &num_it);
    CHECK(num_it == 0);
    CHECK(w_eb.real() == w.real());
    CHECK_THAT(w_eb.imag(), Catch::Matchers::WithinRel(w.imag(), 1.0e-7));

    // Perturbed eigenvector x + ε r: a first-order error of the energy balance quality
    // factor, against an error amplified by 2Q for a much smaller relative perturbation of
    // the eigenvalue.
    constexpr double eps = 1.0e-6;
    ComplexVector r(n), xp(n);
    linalg::SetRandom(comm, r, j);
    xp = x;
    xp.Add(eps * linalg::Norml2(comm, x) / linalg::Norml2(comm, r), r);
    const auto wp_eb = GetEnergyBalanceFrequency(comm, xp, w, K, &C, M, nullptr, y);
    CHECK(std::abs(QualityFactor(wp_eb) / Q - 1.0) <= 1.0e2 * eps);
    const double eps_w = 1.0e-3 / Q;
    CHECK(std::abs(QualityFactor(w * (1.0 + eps_w * (1.0 - 1.0i))) / Q - 1.0) >= Q * eps_w);
    num_checked++;
  }
  CHECK(num_checked == n);

  // Linear problem (K - ω² M) x = 0 with a lossy mass term.
  {
    const Eigen::ComplexEigenSolver<Eigen::MatrixXcd> les(T.M.inverse() * T.K);
    for (int j = 0; j < n; j++)
    {
      const std::complex<double> w = std::sqrt(les.eigenvalues()(j));
      const ComplexVector x = ToComplexVector(les.eigenvectors().col(j));
      const auto w_eb =
          GetEnergyBalanceFrequency(comm, x, {w.real(), 0.0}, K, nullptr, M, nullptr, y);
      CHECK(std::abs(w_eb - w) <= 1.0e-13 * std::abs(w));
      CHECK_THAT(QualityFactor(w_eb), Catch::Matchers::WithinRel(QualityFactor(w), 1.0e-7));
    }
  }

  // Lossless problem: real symmetric K and M, and an eigenvector with an arbitrary complex
  // phase. The decay rate vanishes to round-off.
  {
    const Eigen::MatrixXd Kr = T.K.real() + T.K.real().transpose(), Mr = T.M.real();
    const Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> ges(Kr, Mr);
    DenseTestOperator Kop(Kr.cast<std::complex<double>>()),
        Mop(Mr.cast<std::complex<double>>());
    for (int j = 0; j < n; j++)
    {
      const double w = std::sqrt(ges.eigenvalues()(j));
      const Eigen::VectorXcd v = std::exp(0.7i + 0.1i * static_cast<double>(j)) *
                                 ges.eigenvectors().col(j).cast<std::complex<double>>();
      const ComplexVector x = ToComplexVector(v);
      const auto w_eb = GetEnergyBalanceFrequency(comm, x, {w, 1.0e-9 * w}, Kop, nullptr,
                                                  Mop, nullptr, y);
      CHECK(w_eb.real() == w);
      CHECK(std::abs(w_eb.imag()) <= 1.0e-14 * w);
    }
  }

  // Nonlinear problem (K + iω C - ω² M + β √(iω) B) x = 0 with diagonal matrices, whose
  // eigenvectors are the unit vectors: the energy balance with the frequency-dependent term
  // gives the eigenvalue from a start with a 50% error of the decay rate.
  {
    Eigen::MatrixXcd Kd = Eigen::MatrixXcd::Zero(n, n), Cd = Kd, Md = Kd, Bd = Kd;
    for (int i = 0; i < n; i++)
    {
      Kd(i, i) = 1.0 + i;
      Cd(i, i) = 1.0e-8 * (1.0 + 0.5 * i);
      Md(i, i) = 1.0 - 1.0e-9i;
      Bd(i, i) = 1.0e-4 * (2.0 + i);
    }
    DenseTestOperator Kop(Kd), Cop(Cd), Mop(Md);
    // The function of λ = iω, as for the eigenvalue solver.
    const ExtraSystemMatrixFunction funcA2 =
        [&Bd](std::complex<double> l) -> std::unique_ptr<ComplexOperator>
    { return std::make_unique<DenseTestOperator>(std::sqrt(l) * Bd); };
    for (int i = 0; i < n; i++)
    {
      Eigen::VectorXcd e = Eigen::VectorXcd::Zero(n);
      e(i) = 1.0;
      const ComplexVector x = ToComplexVector(e);
      const auto b = Bd(i, i);
      const auto w = NewtonRoot(
          Kd(i, i), Cd(i, i), Md(i, i), [b](std::complex<double> v)
          { return b * std::sqrt(1i * v); }, [b](std::complex<double> v)
          { return 0.5i * b / std::sqrt(1i * v); }, std::sqrt(Kd(i, i)));
      int num_it = 0;
      const auto w_eb = GetEnergyBalanceFrequency(comm, x, {w.real(), 1.5 * w.imag()}, Kop,
                                                  &Cop, Mop, &funcA2, y, &num_it);
      CHECK(num_it > 0);
      CHECK(std::abs(w_eb - w) <= 1.0e-13 * std::abs(w));
      CHECK_THAT(w_eb.imag(), Catch::Matchers::WithinRel(w.imag(), 1.0e-8));
    }
  }
}

}  // namespace palace
