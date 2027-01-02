// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_PERMITTIVITY_MODEL_HPP
#define PALACE_UTILS_PERMITTIVITY_MODEL_HPP

#include <complex>
#include <vector>
#include "utils/configfile.hpp"

namespace palace::permittivity
{

//
// Frequency-dependent relative permittivity ε(s) = ε∞ + Σₖ χₖ(s), s = iω, of a material
// with additive terms (config::PermittivityTermData). Rates may be in any consistent unit.
//
// Each term is the polarization P = ε₀χE of an auxiliary differential equation driven by E,
// for which the power delivered to the polarization splits exactly as E·∂P/∂t = dW/dt + D,
// with W the stored energy and D ≥ 0 the dissipated power:
//
//   Relaxation  ẋ + a₀x = E, P = ε₀b₀x:  W = ½ε₀a₀b₀x², D = ε₀b₀ẋ².
//   Oscillator  ẍ + a₁ẋ + a₀x = E, P = ε₀(b₀x + b₁ẋ):
//               W = ε₀(½(b₀ + a₁b₁)ẋ² + a₀b₁xẋ + ½a₀b₀x²), D = ε₀(b₁ẍ² + (a₁b₀ − a₀b₁)ẋ²).
//
// Debye is a relaxation and Djordjevic-Sarkar a positive continuum of them; Lorentz and
// Drude (a₀ = 0) are oscillators with b₁ = 0. For these, W is the only quadratic form of
// the state for which the identity holds for every E, so the stored energy is that of the
// physical model, and positive parameters make W and D nonnegative.
//
// A conductor term (MattisBardeen, TabulatedConductivity) is the current J = σ(ω)E of its
// carriers, χ(s) = σ(ω)/(ε₀s), with σ(ω) given at real frequencies. Its stored energy is
// the kinetic energy of the carriers, −Re χ(iω) = σ₂/(ωε₀), as for a Drude term: that of
// Drude and London carriers, nonnegative for an inductive σ₂. At a complex frequency, σ is
// continued from Re ω to first order, σ(Re ω) + i Im ω σ'(Re ω), which is accurate to
// second order in Im ω / Re ω, so to O(1/Q²) for a mode of quality factor Q, and less near
// the gap of a Mattis-Bardeen superconductor, where σ changes on a scale of Re ω. At a
// real s = ν > 0, as in the static anchor solves of circuit synthesis, σ(s) is real and
// positive, and is taken as σ₁(ν) + |σ₂(ν)|, exact for the two-fluid model of a constant σ₁
// and London carriers, σ₂ ∝ 1/ω, and within a table for a constant permittivity, σ₂ ∝ -ω.
// For a cold Mattis-Bardeen superconductor, √σ is then within 1% of its exact value for ν
// below 0.15 of the gap frequency, and within 30% above it.
//
// The wave number of a medium with the admittivity y(s) = σ + s ε(s) is k = √(s μ) √y(s),
// with principal roots. For a passive medium, Re y ≥ 0 at a real ω, which is off the branch
// cut, and Re k ≥ 0: a decaying or outgoing wave. A lossless dielectric, k = iω√(με), is on
// the branch cut of √(s μ y). At the complex ω of a damped mode, k is that of the larger
// part of the Lorentzian line of the mode, with center Re ω and half width Im ω: a decaying
// wave if most of the line is in a band with Re ε < 0, and an outgoing one otherwise. This
// is exact for a lossless medium, up to the tail of the line at negative frequencies: arg y
// is harmonic at Re s > 0, with the boundary values ±π/2, and y(s) = −y(−s̄)*.
//
// A PoleResidue term specifies a susceptibility, not a model of the polarization: the same
// χ(s) has many realizations with different stored energies, and termwise energies depend
// on how χ(s) is split into poles (a passive fit can have a negative residue). A material
// with a PoleResidue term of nonzero pole therefore has no specified stored electric energy
// (HasStoredEnergy). An exact zero pole r/s with real r has zero additional stored energy,
// by convention: its harmonic current r E is non-reactive, and its signed power is
// dissipated (r > 0) or supplied (r < 0). It is assembled in conductivity form in the wave
// operator, but remains configured polarization in ε and D; the user Conductivity σ is
// separate and added once. The field solve is unaffected; use typed terms where the
// physical stored energy is needed.
//

// Pole-residue form of the terms other than Djordjevic-Sarkar, for the solver: real poles
// and upper-half-plane poles, whose conjugates are implied, including exact zero poles.
std::vector<config::PermittivityPoleData>
PoleTerms(const std::vector<config::PermittivityTermData> &terms);

// The terms without a pole-residue form, for the solver: Djordjevic-Sarkar and the
// conductor terms.
std::vector<config::PermittivityTermData>
NonRationalTerms(const std::vector<config::PermittivityTermData> &terms);

// Whether a term is a conductor term (MattisBardeen, TabulatedConductivity).
bool IsConductorTerm(const config::PermittivityTermData &term);

// The conductor terms of the materials and of the conductivity boundaries.
std::vector<config::PermittivityTermData>
ConductorTerms(const config::DomainData &domains, const config::BoundaryData &boundaries);

// The accuracy of conductor terms at the frequency ω of a mode. A TabulatedConductivity
// term holds σ constant outside its table, and the first-order continuation of σ from Re ω
// to complex ω is inaccurate for a quality factor |Re ω| / (2|Im ω|) below 10, with a
// relative error of the order of 1/(4Q²), and above the gap frequency 2Δ/h of a
// MattisBardeen term.
enum class ConductorTermAccuracy
{
  ACCURATE,
  INACCURATE_CONTINUATION,
  OUTSIDE_TABLE
};
ConductorTermAccuracy
GetConductorTermAccuracy(const std::vector<config::PermittivityTermData> &terms,
                         std::complex<double> omega);

// Susceptibility χ(s) = Σₖ χₖ(s) at complex s.
std::complex<double> Susceptibility(const std::vector<config::PermittivityTermData> &terms,
                                    std::complex<double> s);

// χ(0), infinite for free carriers (Drude, or a PoleResidue pole at zero).
double StaticSusceptibility(const std::vector<config::PermittivityTermData> &terms);

// Whether the terms specify a stored electric energy: true unless one is a PoleResidue term
// with a nonzero pole.
bool HasStoredEnergy(const std::vector<config::PermittivityTermData> &terms);

// The stored electric energy of the polarization at real ω > 0, as a susceptibility: the
// time-averaged stored energy of a field E e^{iωt} in a material with these terms is that
// of a constant permittivity ε∞ + StoredEnergySusceptibility(terms, ω). For a relaxation
// this is Re χ; an oscillator adds the kinetic energy of its motion. Requires
// HasStoredEnergy(terms).
double StoredEnergySusceptibility(const std::vector<config::PermittivityTermData> &terms,
                                  double omega);

// The dissipated power at real ω > 0, as a susceptibility: −Im χ(iω), so that the
// time-averaged dissipated power of the field is that of a loss ω ε₀ (−Im χ) |E|²/2.
double DissipationSusceptibility(const std::vector<config::PermittivityTermData> &terms,
                                 double omega);

// Verify the parameters of the terms. A typed term must be passive on its own: a negative
// strength has gain at every frequency. ε∞ must be positive for a positive field energy.
void CheckTerms(double eps_inf, const std::vector<config::PermittivityTermData> &terms);

// Whether every term is a typed, passive model. Otherwise, use FindDefects.
bool IsPassiveByConstruction(const std::vector<config::PermittivityTermData> &terms);

// Frequency ranges ω ∈ [lower, upper] (upper possibly infinite, lower possibly zero) where
// the whole response of the material, all its terms together, has gain: a negative
// dissipated power −Im χ(iω) < 0. Sampled on a logarithmic grid spanning the model's
// rates, refined at every resonance on the scale of its linewidth, with bisected endpoints.
// This does not depend on the stored energy, and a PoleResidue term with a negative
// residue alone is not gain if the other terms compensate it. ε∞ > 0 does not enter the
// dissipated power.
struct FrequencyInterval
{
  double lower, upper;
};
struct ModelDefects
{
  std::vector<FrequencyInterval> gain;
};
ModelDefects FindDefects(double eps_inf,
                         const std::vector<config::PermittivityTermData> &terms);

// Whether ω lies in one of the intervals.
bool Contains(const std::vector<FrequencyInterval> &intervals, double omega);

}  // namespace palace::permittivity

#endif  // PALACE_UTILS_PERMITTIVITY_MODEL_HPP
