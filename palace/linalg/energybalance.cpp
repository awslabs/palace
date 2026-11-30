// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "energybalance.hpp"

#include <cmath>
#include <limits>
#include <tuple>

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

std::pair<double, int>
EnergyBalanceDecayRate(std::complex<double> k, std::complex<double> c,
                       std::complex<double> m,
                       const std::function<std::complex<double>(std::complex<double>)> &a,
                       double omega_r, double gamma0, int max_it)
{
  // Fixed-point map: the root nearest to γ of the imaginary part of the energy balance with
  // the frequency-dependent term frozen at ω_r + iγ. Its fixed points are roots of the
  // imaginary part, and since it depends on γ only through a(ω_r + iγ), the secant method
  // applied to h(γ) = γ - F(γ) converges in a few iterations.
  int num_it = 0;
  bool exists = true;
  auto F = [&](double g)
  {
    num_it++;
    const auto root =
        DecayRateRoot(k + a(std::complex<double>(omega_r, g)), c, m, omega_r, g);
    exists = exists && root.has_value();
    return root.value_or(g);
  };

  // The iteration has converged when the step changes the decay rate by a small fraction
  // of it, or by round-off relative to the frequency (for a mode without losses).
  auto Converged = [omega_r](double g, double dg)
  {
    constexpr double eps = std::numeric_limits<double>::epsilon();
    return std::abs(dg) <= 1.0e-10 * std::abs(g) + 1.0e2 * eps * std::abs(omega_r);
  };
  double g0 = gamma0, h0 = g0 - F(g0);
  if (!exists)
  {
    return {gamma0, -num_it};
  }
  double g1 = g0 - h0;
  if (Converged(g1, h0))
  {
    return {g1, num_it};
  }
  while (num_it < max_it)
  {
    const double f1 = F(g1), h1 = g1 - f1;
    if (!exists)
    {
      return {gamma0, -num_it};
    }
    if (Converged(f1, h1))
    {
      return {f1, num_it};
    }
    const double dh = h1 - h0;
    const double g2 = (dh != 0.0) ? g1 - h1 * (g1 - g0) / dh : f1;
    g0 = g1;
    h0 = h1;
    g1 = g2;
  }
  return {gamma0, -num_it};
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

std::complex<double>
GetEnergyBalanceFrequency(MPI_Comm comm, const ComplexVector &x, std::complex<double> omega,
                          const ComplexOperator &K, const ComplexOperator *C,
                          const ComplexOperator &M, const ExtraSystemMatrixFunction *funcA2,
                          ComplexVector &y, int *num_it)
{
  const auto k = EnergyForm(comm, x, K, y), m = EnergyForm(comm, x, M, y);
  const std::complex<double> c = C ? EnergyForm(comm, x, *C, y) : 0.0;
  double gamma = omega.imag();
  int it = 0;
  if (!funcA2 || !*funcA2)
  {
    const auto root = DecayRateRoot(k, c, m, omega.real(), omega.imag());
    gamma = root.value_or(omega.imag());
    it = root ? 0 : -1;
  }
  else
  {
    auto a = [&](std::complex<double> w) -> std::complex<double>
    {
      auto A2 = (*funcA2)(1i * w);
      return A2 ? EnergyForm(comm, x, *A2, y) : 0.0;
    };
    std::tie(gamma, it) = EnergyBalanceDecayRate(k, c, m, a, omega.real(), omega.imag());
  }
  if (num_it)
  {
    *num_it = it;
  }
  return {omega.real(), gamma};
}

}  // namespace palace
