// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_ENERGY_BALANCE_HPP
#define PALACE_LINALG_ENERGY_BALANCE_HPP

#include <complex>
#include <functional>
#include <memory>
#include <optional>
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "utils/communication.hpp"

namespace palace
{

//
// Energy balance of a computed eigenpair (ω, x) of the eigenvalue problem
//
//                      T(ω) x = (K + iω C - ω² M + A2(ω)) x = 0,
//
// where the damping operator C and the frequency-dependent operator A2 may be absent. For
// an exact eigenpair, xᴴ T(ω) x = 0. Its real part balances the magnetic and electric
// energies of the field x, and its imaginary part balances the power the field dissipates
// against the decay of its stored energy. The frequency of the energy balance is
//
//                      ω_EB = Re{ω} + iγ,   Im{xᴴ T(Re{ω} + iγ) x} = 0,
//
// the decay rate γ of the imaginary part at the frequency of the eigenvalue, which is the
// eigenvalue for an exact eigenpair. An error of the eigenvalue solve, for example from the
// inexact linear solves of the spectral transformation, perturbs the eigenvalue by an
// absolute error which is shared by its real and imaginary parts, and so amplified by 2Q in
// the quality factor Q = |ω| / (2 |Im{ω}|) of a weakly damped mode. γ depends on the
// eigenvector through quadratic forms: an error of the eigenvector perturbs the loss rate
// to first order, without that amplification. The frequency is kept from the eigenvalue:
// the real part of the energy balance involves the magnetic energy, which amplifies the
// error of the eigenvector at the scale of the mesh, and the shift-and-invert eigenvalue
// solve suppresses it.
//

// Outcome of the energy balance of an eigenpair. Unless it converged, the eigenvalue is
// kept.
enum class EnergyBalanceStatus
{
  CONVERGED,  // ω_EB is the frequency of the energy balance
  NO_ROOT,    // The imaginary part has no real root γ at the frequency of the eigenvalue
  NOT_CONVERGED,  // The iteration with the frequency-dependent terms did not converge
  NOT_EVALUATED,  // The frequency-dependent terms could not be evaluated
  UNBALANCED      // The real part is not small at ω_EB: the eigenvector does not solve the
                  // problem at the frequency of its eigenvalue
};

// Function returning A2 at λ = iω, as for the eigenvalue solver: nullptr where it vanishes,
// and no value where it cannot be evaluated (a wave port mode solve which does not
// converge).
using ExtraSystemMatrixFunction =
    std::function<std::optional<std::unique_ptr<ComplexOperator>>(std::complex<double>)>;

// Real root γ nearest to γ₀ of Im{k + iω c - ω² m} = 0, ω = ω_r + iγ, a quadratic equation
// for γ. Returns no value if it has no real root.
std::optional<double> DecayRateRoot(std::complex<double> k, std::complex<double> c,
                                    std::complex<double> m, double omega_r, double gamma0);

// Root near γ₀ of Im{k + iω c - ω² m + a(ω)} = 0, ω = ω_r + iγ, where a(ω) is analytic and
// varies slowly with ω compared to the quadratic terms, and returns no value where it
// cannot be evaluated. The secant method is applied to the fixed-point map γ ↦
// DecayRateRoot with a frozen at ω_r + iγ, for at most max_it evaluations of a(ω). Unless
// the status is CONVERGED, the root is γ₀.
struct DecayRateResult
{
  double gamma;
  std::complex<double> a;  // a(ω) at the last evaluation
  int num_it;              // Number of evaluations of a(ω)
  EnergyBalanceStatus status;
};
DecayRateResult EnergyBalanceDecayRate(
    std::complex<double> k, std::complex<double> c, std::complex<double> m,
    const std::function<std::optional<std::complex<double>>(std::complex<double>)> &a,
    double omega_r, double gamma0, int max_it = 20);

// Frequency ω_EB = Re{ω} + iγ of the energy balance of the computed eigenpair (ω, x) of the
// eigenvalue problem (K + iω C - ω² M + A2(ω)) x = 0, with C and funcA2 possibly null. The
// vector y is used as workspace. Unless the status is CONVERGED, the frequency is ω. The
// imbalance is |Re{xᴴ T(ω_EB) x}| relative to the sum of the magnitudes of its terms, at
// most 1/2 for a converged status, and near zero for an accurate eigenpair.
struct EnergyBalanceResult
{
  std::complex<double> omega;
  EnergyBalanceStatus status;
  int num_it;  // Number of evaluations of A2
  double imbalance;
};
EnergyBalanceResult
GetEnergyBalanceFrequency(MPI_Comm comm, const ComplexVector &x, std::complex<double> omega,
                          const ComplexOperator &K, const ComplexOperator *C,
                          const ComplexOperator &M, const ExtraSystemMatrixFunction *funcA2,
                          ComplexVector &y);

}  // namespace palace

#endif  // PALACE_LINALG_ENERGY_BALANCE_HPP
