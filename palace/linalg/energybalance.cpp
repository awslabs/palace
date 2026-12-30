// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "energybalance.hpp"

#include <cmath>
#include <limits>

namespace palace
{

using namespace std::complex_literals;

std::optional<double> DecayRateRoot(std::complex<double> k, std::complex<double> c,
                                    std::complex<double> m, double omega_r, double gamma0)
{
  // Im{k + iω c - ω² m} with ω = ω_r + iγ is a γ² + b γ + d, with a = Im{m},
  // b = -(Im{c} + 2 ω_r Re{m}) and d = Im{k} + ω_r Re{c} - ω_r² Im{m}.
  const double a = m.imag(), b = -(c.imag() + 2.0 * omega_r * m.real()),
               d = k.imag() + omega_r * c.real() - omega_r * omega_r * m.imag();
  if (a == 0.0)
  {
    if (b == 0.0)
    {
      return std::nullopt;
    }
    return -d / b;
  }
  const double disc = b * b - 4.0 * a * d;
  if (disc < 0.0)
  {
    return std::nullopt;
  }
  // The roots are q / a and d / q with q = -(b ± √disc) / 2, where the sign avoids
  // cancellation. For a weakly damped mode, the decay rate is d / q, accurate to round-off
  // relative to it although it is much smaller than the frequency.
  const double q = -0.5 * (b + std::copysign(std::sqrt(disc), b));
  if (q == 0.0)
  {
    return 0.0;  // Double root at zero (b = d = 0)
  }
  const double g1 = q / a, g2 = d / q;
  return (std::abs(g1 - gamma0) <= std::abs(g2 - gamma0)) ? g1 : g2;
}

DecayRateResult EnergyBalanceDecayRate(
    std::complex<double> k, std::complex<double> c, std::complex<double> m,
    const std::function<std::optional<std::complex<double>>(std::complex<double>)> &a,
    double omega_r, double gamma0, int max_it)
{
  // Fixed-point map: the root nearest to γ of the imaginary part of the energy balance with
  // the frequency-dependent term frozen at ω_r + iγ. Its fixed points are roots of the
  // imaginary part, and since it depends on γ only through a(ω_r + iγ), the secant method
  // applied to h(γ) = γ - F(γ) converges in a few iterations.
  DecayRateResult result = {gamma0, 0.0, 0, EnergyBalanceStatus::CONVERGED};
  auto F = [&](double g)
  {
    result.num_it++;
    const auto a_g = a(std::complex<double>(omega_r, g));
    if (!a_g)
    {
      result.status = EnergyBalanceStatus::NOT_EVALUATED;
      return g;
    }
    result.a = *a_g;
    const auto root = DecayRateRoot(k + *a_g, c, m, omega_r, g);
    if (!root)
    {
      result.status = EnergyBalanceStatus::NO_ROOT;
      return g;
    }
    return *root;
  };
  auto Root = [&result, gamma0](double g)
  {
    result.gamma = (result.status == EnergyBalanceStatus::CONVERGED) ? g : gamma0;
    return result;
  };

  // The iteration has converged when the step changes the decay rate by a small fraction
  // of it, or by round-off relative to the frequency (for a mode without losses).
  auto Converged = [omega_r](double g, double dg)
  {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    return std::abs(dg) <= 1.0e-10 * std::abs(g) + 1.0e2 * eps * std::abs(omega_r);
  };
  double g0 = gamma0, h0 = g0 - F(g0);
  double g1 = g0 - h0;
  if (result.status != EnergyBalanceStatus::CONVERGED || Converged(g1, h0))
  {
    return Root(g1);
  }
  while (result.num_it < max_it)
  {
    const double f1 = F(g1), h1 = g1 - f1;
    if (result.status != EnergyBalanceStatus::CONVERGED || Converged(f1, h1))
    {
      return Root(f1);
    }
    const double dh = h1 - h0;
    const double g2 = (dh != 0.0) ? g1 - h1 * (g1 - g0) / dh : f1;
    g0 = g1;
    h0 = h1;
    g1 = g2;
  }
  result.status = EnergyBalanceStatus::NOT_CONVERGED;
  return Root(g1);
}

namespace
{

// Energy form xᴴ A x, using y as workspace.
std::complex<double> EnergyForm(MPI_Comm comm, const ComplexVector &x,
                                const ComplexOperator &A, ComplexVector &y)
{
  A.Mult(x, y);
  return linalg::Dot(comm, y, x);
}

}  // namespace

EnergyBalanceResult
GetEnergyBalanceFrequency(MPI_Comm comm, const ComplexVector &x, std::complex<double> omega,
                          const ComplexOperator &K, const ComplexOperator *C,
                          const ComplexOperator &M, const ExtraSystemMatrixFunction *funcA2,
                          ComplexVector &y)
{
  const auto k = EnergyForm(comm, x, K, y), m = EnergyForm(comm, x, M, y);
  const std::complex<double> c = C ? EnergyForm(comm, x, *C, y) : 0.0;
  EnergyBalanceResult result = {omega, EnergyBalanceStatus::CONVERGED, 0, 0.0};
  double gamma = omega.imag();
  std::complex<double> a = 0.0;
  if (!funcA2 || !*funcA2)
  {
    const auto root = DecayRateRoot(k, c, m, omega.real(), omega.imag());
    if (!root)
    {
      result.status = EnergyBalanceStatus::NO_ROOT;
      return result;
    }
    gamma = *root;
  }
  else
  {
    auto a_w = [&](std::complex<double> w) -> std::optional<std::complex<double>>
    {
      auto A2 = (*funcA2)(1i * w);
      if (!A2)
      {
        return std::nullopt;
      }
      return *A2 ? EnergyForm(comm, x, **A2, y) : 0.0;
    };
    const auto decay = EnergyBalanceDecayRate(k, c, m, a_w, omega.real(), omega.imag());
    result.num_it = decay.num_it;
    if (decay.status != EnergyBalanceStatus::CONVERGED)
    {
      result.status = decay.status;
      return result;
    }
    gamma = decay.gamma;
    a = decay.a;
  }

  // The real part of the energy balance at ω_EB vanishes for an eigenpair: its imbalance is
  // of the order of the relative error of the frequency for an accurate eigenpair, and near
  // one for a field without magnetic energy at the frequency of the eigenvalue, such as a
  // spurious gradient field, for which the energy balance has no meaning.
  constexpr double max_imbalance = 0.5;
  const std::complex<double> w(omega.real(), gamma), t_c = 1i * w * c, t_m = -w * w * m;
  const double scale = std::abs(k) + std::abs(t_c) + std::abs(t_m) + std::abs(a);
  result.imbalance = (scale > 0.0) ? std::abs((k + t_c + t_m + a).real()) / scale : 0.0;
  if (!(result.imbalance <= max_imbalance))
  {
    result.status = EnergyBalanceStatus::UNBALANCED;
    return result;
  }
  result.omega = w;
  return result;
}

}  // namespace palace
