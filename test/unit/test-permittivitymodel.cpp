// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <random>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "utils/conductivitymodel.hpp"
#include "utils/configfile.hpp"
#include "utils/permittivitymodel.hpp"

using namespace palace;
using namespace std::complex_literals;
using Catch::Matchers::WithinRel;

namespace
{

// A section of the model in its auxiliary differential equation form, driven by E(t) =
// cos(ωt): a relaxation ẋ + a₀x = E with P = b₀x, or an oscillator ẍ + a₁ẋ + a₀x = E with
// P = b₀x + b₁ẋ (ε₀ = 1).
struct Section
{
  bool oscillator;
  double a0, a1, b0, b1;
};

// Stored energy and dissipated power of the section's state, the forms of
// utils/permittivitymodel.hpp, and the power E Ṗ delivered to the polarization, along the
// steady state at time t.
struct Powers
{
  double W, dW, D, EdP;
};
Powers SteadyState(const Section &sec, double omega, double t)
{
  const std::complex<double> s(0.0, omega), phase = std::exp(s * t);
  const std::complex<double> xh =
      sec.oscillator ? 1.0 / (s * s + sec.a1 * s + sec.a0) : 1.0 / (s + sec.a0);
  const double x = (xh * phase).real(), xd = (s * xh * phase).real(),
               xdd = (s * s * xh * phase).real(), xddd = (s * s * s * xh * phase).real();
  const double E = std::cos(omega * t);
  if (!sec.oscillator)
  {
    return {0.5 * sec.a0 * sec.b0 * x * x, sec.a0 * sec.b0 * x * xd, sec.b0 * xd * xd,
            E * sec.b0 * xd};
  }
  const double c = sec.b0 + sec.a1 * sec.b1;
  return {0.5 * c * xd * xd + sec.a0 * sec.b1 * x * xd + 0.5 * sec.a0 * sec.b0 * x * x,
          c * xd * xdd + sec.a0 * sec.b1 * (xd * xd + x * xdd) + sec.a0 * sec.b0 * x * xd,
          sec.b1 * xdd * xdd + (sec.a1 * sec.b0 - sec.a0 * sec.b1) * xd * xd,
          E * (sec.b0 * xd + sec.b1 * xdd)};
}

// Time average of the stored energy over a period, by the trapezoidal rule (exact for a
// trigonometric polynomial of this degree).
double AverageStoredEnergy(const Section &sec, double omega)
{
  constexpr int n = 64;
  const double period = 2.0 * std::numbers::pi / omega;
  double sum = 0.0;
  for (int k = 0; k < n; k++)
  {
    const auto p = SteadyState(sec, omega, period * k / n);
    sum += p.W;
    // The exact power balance E Ṗ = dW/dt + D at every time.
    CHECK_THAT(p.EdP, Catch::Matchers::WithinAbs(
                          p.dW + p.D, 1.0e-12 * (std::abs(p.EdP) + std::abs(p.D))));
  }
  return sum / n;
}

}  // namespace

TEST_CASE("Permittivity model stored energy is that of each term's model",
          "[permittivitymodel][Serial]")
{
  // The time-averaged stored energy of E(t) = cos(ωt) is ¼ε₀ w(ω), for a permittivity
  // ε∞ + w(ω), so the time average of each section's W is w/4.
  const double omega = 1.7;
  auto Check = [omega](const config::PermittivityTermData &term, const Section &sec)
  {
    const std::vector<config::PermittivityTermData> terms = {term};
    CHECK_THAT(4.0 * AverageStoredEnergy(sec, omega),
               WithinRel(permittivity::StoredEnergySusceptibility(terms, omega), 1.0e-12));
  };
  SECTION("Typed terms")
  {
    // Debye Δε/(1 + sτ) = (Δε/τ)/(s + 1/τ).
    Check(config::DebyeData{1.5, 0.4}, {false, 1.0 / 0.4, 0.0, 1.5 / 0.4, 0.0});
    // Lorentz Δε ω₀²/(s² + γs + ω₀²), under- and overdamped.
    for (const double gamma : {0.3, 7.0})
    {
      Check(config::LorentzData{0.8, 2.5, gamma},
            {true, 2.5 * 2.5, gamma, 0.8 * 2.5 * 2.5, 0.0});
    }
    // Drude ω_p²/(s² + γs), with the kinetic energy of the carriers.
    Check(config::DrudeData{3.0, 0.2}, {true, 0.0, 0.2, 9.0, 0.0});
  }
  SECTION("PoleResidue terms specify no stored energy")
  {
    // A termwise energy would depend on how the susceptibility is split into poles.
    const std::vector<config::PermittivityTermData> terms = {
        config::DebyeData{1.5, 0.4}, config::PermittivityPoleData{{-0.7, 0.0}, {2.0, 0.0}}};
    CHECK_FALSE(permittivity::HasStoredEnergy(terms));
    CHECK_THROWS(permittivity::StoredEnergySusceptibility(terms, omega));
    CHECK(permittivity::HasStoredEnergy(
        {config::DebyeData{1.5, 0.4}, config::DjordjevicSarkarData{0.2, 0.01, 100.0}}));
    // An exact zero pole alone has zero additional stored energy, by convention.
    const std::vector<config::PermittivityTermData> zero = {
        config::PermittivityPoleData{{0.0, 0.0}, {2.0, 0.0}}};
    CHECK(permittivity::HasStoredEnergy(zero));
    CHECK(permittivity::StoredEnergySusceptibility(zero, omega) == 0.0);
  }
  SECTION("Djordjevic-Sarkar terms are a continuum of relaxations")
  {
    // Strength log((s + ω_hi)/(s + ω_lo)) = ∫ Strength/(s + a) da over [ω_lo, ω_hi], with
    // the energies of the relaxations b₀/(s + a₀) = Strength/(s + a) summed by
    // Gauss-Legendre quadrature in log a.
    const double strength = 0.2, lo = 0.01, hi = 100.0;
    const std::vector<config::PermittivityTermData> terms = {
        config::DjordjevicSarkarData{strength, lo, hi}};
    constexpr int n = 400;
    double w = 0.0;
    for (int k = 0; k < n; k++)
    {
      // Midpoint rule in u = log a, with da = a du.
      const double a = lo * std::exp((k + 0.5) * std::log(hi / lo) / n);
      const double da = a * std::log(hi / lo) / n;
      w += 4.0 * AverageStoredEnergy({false, a, 0.0, strength * da, 0.0}, omega);
    }
    CHECK_THAT(w,
               WithinRel(permittivity::StoredEnergySusceptibility(terms, omega), 1.0e-4));
  }
}

TEST_CASE("Permittivity model pole form and susceptibility agree",
          "[permittivitymodel][Serial]")
{
  const std::vector<config::PermittivityTermData> terms = {
      config::DrudeData{3.0, 0.2},
      config::DebyeData{1.5, 0.4},
      config::LorentzData{0.8, 2.5, 0.3},
      config::LorentzData{0.5, 1.0, 3.0},
      config::PermittivityPoleData{{-0.4, 2.2}, {0.3, -1.1}},
      config::PermittivityPoleData{{-0.7, 0.0}, {-2.0, 0.0}},
      config::DjordjevicSarkarData{0.2, 0.01, 100.0}};
  for (const std::complex<double> s : {std::complex<double>(0.0, 1.7), {0.3, 0.9}})
  {
    std::complex<double> chi = 0.0;
    for (const auto &term : permittivity::PoleTerms(terms))
    {
      chi += term.residue / (s - term.pole);
      if (term.pole.imag() > 0.0)
      {
        chi += std::conj(term.residue) / (s - std::conj(term.pole));
      }
    }
    for (const auto &term : permittivity::NonRationalTerms(terms))
    {
      const auto &t = std::get<config::DjordjevicSarkarData>(term);
      chi += t.strength * std::log((s + t.omega_upper) / (s + t.omega_lower));
    }
    CHECK(std::abs(chi - permittivity::Susceptibility(terms, s)) <=
          1.0e-12 * std::abs(chi));
  }
  // χ(0) is the static susceptibility, infinite with free carriers.
  const std::vector<config::PermittivityTermData> bound(terms.begin() + 1, terms.end());
  CHECK_THAT(permittivity::StaticSusceptibility(bound),
             WithinRel(permittivity::Susceptibility(bound, 0.0).real(), 1.0e-12));
  CHECK(std::isinf(permittivity::StaticSusceptibility(terms)));
}

TEST_CASE("Permittivity model conductor terms", "[permittivitymodel][Serial]")
{
  // A conductor term is the current of its carriers, χ(iω) = σ(ω)/(iω): it dissipates σ₁/ω
  // and stores the kinetic energy σ₂/ω = -Re χ of its carriers, as a Drude term.
  const config::MattisBardeenData mb{5.0, 2.0, 0.05};
  const config::TabulatedConductivityData table{
      {0.5, 1.0, 2.0, 4.0}, {0.0, 0.1, 0.4, 0.4}, {8.0, 4.0, 2.0, 1.0}};
  const std::vector<config::PermittivityTermData> terms = {mb, table};
  for (double omega : {0.6, 1.5, 3.0})
  {
    const std::complex<double> s(0.0, omega);
    const auto sigma =
        conductivity::Conductivity(mb, omega) + conductivity::Conductivity(table, omega);
    CHECK(std::abs(permittivity::Susceptibility(terms, s) - sigma / s) <=
          1.0e-14 * std::abs(sigma / s));
    CHECK_THAT(permittivity::DissipationSusceptibility(terms, omega),
               WithinRel(sigma.real() / omega, 1.0e-12));
    CHECK_THAT(permittivity::StoredEnergySusceptibility(terms, omega),
               WithinRel(-sigma.imag() / omega, 1.0e-12));
  }

  // The conductivity σ₀/(1 + iωτ) of a Drude conductor as a table stores, at its nodes, the
  // kinetic energy σ₀τ/(1 + ω²τ²) of the Drude term with ω_p² = σ₀/τ and γ = 1/τ.
  {
    constexpr double sigma0 = 3.0, tau = 2.0;
    config::TabulatedConductivityData drude_table;
    for (double omega : {0.1, 0.3, 1.0, 3.0})
    {
      const auto sigma = sigma0 / std::complex<double>(1.0, omega * tau);
      drude_table.omega.push_back(omega);
      drude_table.sigma1.push_back(sigma.real());
      drude_table.sigma2.push_back(-sigma.imag());
    }
    const config::DrudeData drude{std::sqrt(sigma0 / tau), 1.0 / tau};
    for (double omega : drude_table.omega)
    {
      CHECK_THAT(
          permittivity::StoredEnergySusceptibility({drude_table}, omega),
          WithinRel(permittivity::StoredEnergySusceptibility({drude}, omega), 1.0e-12));
    }
  }

  // ωσ₂ = 4 in the table is a London superconductor, which stores the kinetic energy of a
  // Drude term with ω_p² = 4 and no collisions.
  const std::vector<config::PermittivityTermData> drude = {config::DrudeData{2.0, 1.0e-9}};
  CHECK_THAT(permittivity::StoredEnergySusceptibility({table}, 1.5),
             WithinRel(permittivity::StoredEnergySusceptibility(drude, 1.5), 1.0e-12));

  // At a complex frequency, the first-order continuation from Re ω of the two-fluid
  // conductivity σ₁ - 4i/ω, constant σ₁ and ωσ₂ in a table, approaches the exact
  // χ(s) = σ₁/s + 4/s² to second order in Im ω / Re ω, and χ(s*) = χ(s)*.
  {
    const std::vector<config::PermittivityTermData> two_fluid = {
        config::TabulatedConductivityData{{0.5, 4.0}, {0.3, 0.3}, {8.0, 1.0}}};
    auto Error = [&](double q)
    {
      const std::complex<double> s = std::complex<double>(0.0, 1.5) * (1.0 + 0.5i / q);
      const auto chi = 0.3 / s + 4.0 / (s * s);
      return std::abs(permittivity::Susceptibility(two_fluid, s) - chi) / std::abs(chi);
    };
    CHECK(Error(100.0) < 1.0 / (100.0 * 100.0));
    CHECK_THAT(Error(100.0) / Error(1000.0), WithinRel(100.0, 1.0e-2));
    const std::complex<double> s(-0.02, 1.5);
    CHECK(std::abs(permittivity::Susceptibility(two_fluid, std::conj(s)) -
                   std::conj(permittivity::Susceptibility(two_fluid, s))) <=
          1.0e-14 * std::abs(permittivity::Susceptibility(two_fluid, s)));

    // At a real s = ν > 0, σ₁(ν) + |σ₂(ν)| is exact for the two-fluid conductivity and for
    // a constant permittivity, here χ = 3, and close to the London limit π σₙ Δ/ħν of a
    // cold superconductor far below the gap.
    constexpr double nu = 0.02;
    CHECK_THAT(permittivity::Susceptibility(two_fluid, nu).real(),
               WithinRel(0.3 / nu + 4.0 / (nu * nu), 1.0e-14));
    CHECK(permittivity::Susceptibility(two_fluid, nu).imag() == 0.0);
    const config::TabulatedConductivityData capacitive{
        {0.5 * nu, nu, 2.0 * nu}, {0.0, 0.0, 0.0}, {-1.5 * nu, -3.0 * nu, -6.0 * nu}};
    CHECK_THAT(permittivity::Susceptibility({capacitive}, nu).real(),
               WithinRel(3.0, 1.0e-14));
    CHECK_THAT(permittivity::Susceptibility({mb}, nu).real(),
               WithinRel(std::numbers::pi * mb.sigma_n * mb.omega_gap / (nu * nu), 1.0e-3));
    // At 0.15 of the gap frequency 2Δ, √σ is within 1% of its exact value for T = 0,
    // σ/σₙ = 10.53063, from the integral of σ₁ over all real frequencies (Kramers-Kronig).
    const double nu_gap = 0.3 * mb.omega_gap;
    CHECK_THAT(std::sqrt(permittivity::Susceptibility({mb}, nu_gap).real()),
               WithinRel(std::sqrt(10.53063 * mb.sigma_n / nu_gap), 1.0e-2));
    CHECK_THROWS(permittivity::Susceptibility({mb}, 0.0));
  }

  // Free carriers, without a pole-residue form.
  CHECK(std::isinf(permittivity::StaticSusceptibility(terms)));
  CHECK(permittivity::PoleTerms(terms).empty());
  CHECK(permittivity::NonRationalTerms(terms).size() == 2);
  CHECK(permittivity::IsConductorTerm(terms[0]));
  CHECK(permittivity::IsConductorTerm(terms[1]));
  CHECK_FALSE(permittivity::IsConductorTerm(drude[0]));
  CHECK(permittivity::IsPassiveByConstruction(terms));

  // Parameter checks.
  CHECK_NOTHROW(permittivity::CheckTerms(1.0, terms));
  CHECK_THROWS(permittivity::CheckTerms(1.0, {config::MattisBardeenData{5.0, 0.0, 0.05}}));
  auto bad = table;
  bad.sigma1[1] = -0.1;
  CHECK_THROWS(permittivity::CheckTerms(1.0, {bad}));
  bad = table;
  bad.omega[2] = 0.9;
  CHECK_THROWS(permittivity::CheckTerms(1.0, {bad}));
  bad = table;
  bad.sigma2.pop_back();
  CHECK_THROWS(permittivity::CheckTerms(1.0, {bad}));
}

TEST_CASE("Permittivity model conductor term accuracy", "[permittivitymodel][Serial]")
{
  // The conductor terms of a material and of a conductivity boundary: a table over
  // ω ∈ [0.5, 8], which holds σ constant outside, and a Mattis-Bardeen term with the gap
  // 2Δ/ħ = 4, above which, as for a quality factor below 10, the first-order continuation
  // of σ to complex ω is inaccurate.
  config::DomainData domains;
  domains.materials.resize(2);
  domains.materials[0].permittivity_terms = {
      config::DrudeData{2.0, 0.1},
      config::TabulatedConductivityData{{0.5, 8.0}, {0.3, 0.3}, {8.0, 0.5}}};
  config::BoundaryData boundaries;
  boundaries.conductivity.resize(2);
  boundaries.conductivity[0].permittivity = config::PermittivityModelData{};
  boundaries.conductivity[0].permittivity->terms = {
      config::MattisBardeenData{5.0, 2.0, 0.05}};
  const auto terms = permittivity::ConductorTerms(domains, boundaries);
  REQUIRE(terms.size() == 2);
  CHECK(std::holds_alternative<config::TabulatedConductivityData>(terms[0]));
  CHECK(std::holds_alternative<config::MattisBardeenData>(terms[1]));

  using Accuracy = permittivity::ConductorTermAccuracy;
  auto Get = [&terms](std::complex<double> omega)
  { return permittivity::GetConductorTermAccuracy(terms, omega); };
  CHECK(Get(1.5) == Accuracy::ACCURATE);
  CHECK(Get({1.5, 0.05}) == Accuracy::ACCURATE);  // Q = 15
  CHECK(Get({-1.5, 0.05}) == Accuracy::ACCURATE);
  CHECK(Get({1.5, 0.1}) == Accuracy::INACCURATE_CONTINUATION);  // Q = 7.5
  CHECK(Get(5.0) == Accuracy::ACCURATE);
  CHECK(Get({5.0, 0.01}) == Accuracy::INACCURATE_CONTINUATION);
  CHECK(Get({9.0, 0.01}) == Accuracy::OUTSIDE_TABLE);
  CHECK(Get(0.4) == Accuracy::OUTSIDE_TABLE);
  CHECK(permittivity::GetConductorTermAccuracy({}, {1.5, 1.0}) == Accuracy::ACCURATE);
}

TEST_CASE("Permittivity model defects", "[permittivitymodel][Serial]")
{
  SECTION("Typed models are passive")
  {
    const std::vector<config::PermittivityTermData> terms = {
        config::DrudeData{3.0, 0.2}, config::DebyeData{1.5, 0.4},
        config::LorentzData{0.8, 2.5, 0.3}, config::LorentzData{0.8, 2.5, 0.0},
        config::DjordjevicSarkarData{0.2, 0.01, 100.0}};
    CHECK(permittivity::IsPassiveByConstruction(terms));
    const auto defects = permittivity::FindDefects(1.0, terms);
    CHECK(defects.gain.empty());
  }

  SECTION("A negative relaxation has gain at every frequency")
  {
    const std::vector<config::PermittivityTermData> terms = {
        config::PermittivityPoleData{{-1.0, 0.0}, {-0.5, 0.0}}};
    const auto defects = permittivity::FindDefects(1.0, terms);
    REQUIRE(defects.gain.size() == 1);
    CHECK(defects.gain[0].lower == 0.0);
    CHECK(std::isinf(defects.gain[0].upper));
  }

  SECTION("Gain is that of the whole response")
  {
    // A negative raw relaxation is compensated by a typed Debye term with the same rate:
    // the PoleResidue term alone is not passive, but the material has no gain.
    const std::vector<config::PermittivityTermData> terms = {
        config::DebyeData{1.0, 1.0},
        config::PermittivityPoleData{{-1.0, 0.0}, {-0.5, 0.0}}};
    CHECK(permittivity::FindDefects(1.0, terms).gain.empty());
    // A Drude written as two raw poles has a negative residue and no gain.
    const std::vector<config::PermittivityTermData> drude = {
        config::PermittivityPoleData{{0.0, 0.0}, {10.0, 0.0}},
        config::PermittivityPoleData{{-0.1, 0.0}, {-10.0, 0.0}}};
    CHECK(permittivity::FindDefects(1.0, drude).gain.empty());
  }

  SECTION("Intervals match dense sampling")
  {
    // Passive Lorentz terms with a narrow negative pair, whose gain is not compensated near
    // its resonance, and a negative relaxation.
    const std::vector<config::PermittivityTermData> terms = {
        config::LorentzData{0.8, 2.5, 0.3},
        config::PermittivityPoleData{{-1.0e-3, 4.0}, {0.0, 1.0e-3}},
        config::PermittivityPoleData{{-0.05, 0.0}, {-0.1, 0.0}},
        config::DjordjevicSarkarData{0.05, 0.01, 100.0}};
    const auto defects = permittivity::FindDefects(0.5, terms);
    REQUIRE_FALSE(defects.gain.empty());

    auto Inside = [](const std::vector<permittivity::FrequencyInterval> &intervals,
                     double omega, double margin)
    {
      for (const auto &i : intervals)
      {
        if (omega > i.lower * (1.0 + margin) && omega < i.upper * (1.0 - margin))
        {
          return 1;
        }
        if (omega >= i.lower * (1.0 - margin) && omega <= i.upper * (1.0 + margin))
        {
          return 0;  // At an endpoint, within the margin
        }
      }
      return -1;
    };
    constexpr int n = 200000;
    int checked = 0;
    for (int k = 0; k < n; k++)
    {
      const double omega = 1.0e-6 * std::pow(10.0, 12.0 * k / n);
      const double d = permittivity::DissipationSusceptibility(terms, omega);
      const int in_gain = Inside(defects.gain, omega, 1.0e-6);
      if (in_gain != 0)
      {
        CAPTURE(omega, d);
        CHECK((d < 0.0) == (in_gain == 1));
        checked++;
      }
    }
    CHECK(checked > n / 2);
  }
}
