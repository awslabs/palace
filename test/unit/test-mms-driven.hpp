// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_MMS_DRIVEN_HPP
#define PALACE_TEST_MMS_DRIVEN_HPP

// Shared declarations for the driven (frequency-domain) MMS test backends. The
// magnetostatic MMS test runs on the same cases (see test-mms-magnetostatic.hpp).

#include <array>
#include <functional>

#include <mfem.hpp>

namespace palace::testing::mms::driven
{

using VectorFunction = std::function<void(const mfem::Vector &, mfem::Vector &)>;
// ∇×(μ⁻¹∇×F) at a point, for the given diagonal μ_r.
using CurlCurlFunction = std::function<void(const mfem::Vector &,
                                            const std::array<double, 3> &, mfem::Vector &)>;

// Distinct anisotropic diagonal μ_r and ε_r, so that swapping them, dropping either, or
// applying one component to the wrong direction changes the right-hand side.
inline constexpr std::array<double, 3> kAnisotropicMuR = {2.0, 3.0, 5.0};
inline constexpr std::array<double, 3> kAnisotropicEpsilonR = {4.0, 2.0, 3.0};

// Nondimensional angular frequency. The mass term ω²εE is then of the same size as the
// curl-curl term ∇×(μ⁻¹∇×E) for the trigonometric field (both O(1) to O(10)), so an error
// in either term is visible.
//
// ω² lies below the first PEC cavity eigenvalue of the unit cube. For diagonal tensors
// the modes have E_x ∝ cos mπx sin nπy sin lπz (and cyclically) with wave vector
// k = π(m, n, l), and ω² an eigenvalue of ε^(−1/2) [k×]ᵀ μ⁻¹ [k×] ε^(−1/2). If one index
// is zero, only the component along that axis survives. The lowest mode is
// E = x̂ sin πy sin πz with
//   ω₁² = π² (1/μ_y + 1/μ_z) / ε_x = π² (1/3 + 1/5) / 4 ≈ 1.32
// (next: the lower (1, 1, 1) mode at ≈ 2.37, then ẑ sin πx sin πy at ≈ 2.74), so
// ω²/ω₁² ≈ 0.76 and the error constant is amplified by roughly 1/(1 − 0.76) ≈ 4.
// The system K − ω²M is nonetheless indefinite: K vanishes on the discrete gradients in
// ND_p, where the operator is −ω²M. Placing ω² above ω₁² would only add a few negative
// curl modes, at the cost of a worse-conditioned solve.
//
// The Neumann-face problem makes x = 1 a PMC face. With PEC at x = 0 and PMC at x = 1 the
// x wavenumber becomes (m + ½)π, so the x̂ sin πy sin πz mode above (tangential H on
// x = 1) is gone. The lowest eigenvalue is then the (½, 1, 1) mode at ≈ 1.58, followed by
// (½, 1, 0) at ≈ 1.92 and (½, 0, 1) at ≈ 2.71, so ω² = 1 is again below the first
// resonance, at ω²/ω₁² ≈ 0.63.
//
// The impedance problem needs no such margin: its face always has a resistive branch
// R_s > 0, which dissipates energy, so the operator has no real eigenvalues and is
// nonsingular at any real ω (it is also checked at ω = 0.8).
inline constexpr double kOmega = 1.0;

// A manufactured vector field F with n×F = 0 on the PEC boundary (every face, except
// x = 1 for the Neumann-face cases, which the impedance problem also uses): the electric
// field E of the driven problems, or the vector potential A of the magnetostatic one. With
// it come its curl ∇×F, the curl-curl term ∇×(μ⁻¹∇×F) of the strong-form source, and the
// constant diagonal material properties and frequency of the solve. The magnetostatic
// problem uses only the field, its curl, and μ_r; the mass projection only the field, its
// curl, and ε_r.
struct MmsCase
{
  VectorFunction field;
  VectorFunction curl;
  CurlCurlFunction curl_curl;
  std::array<double, 3> mu_r;
  std::array<double, 3> epsilon_r;
  double omega;
};

namespace analytic
{

const MmsCase &PolynomialCase();
const MmsCase &TrigCase();

// Fields for the Neumann-face problem: n×E = 0 on every face except x = 1, where both the
// tangential trace of E and the Neumann data n×(μ⁻¹∇×E) are nonzero.
const MmsCase &NeumannPolynomialCase();
const MmsCase &NeumannTrigCase();

}  // namespace analytic

// Which of the paper's tests to run on the common setup.
enum class Problem
{
  MASS_PROJECTION,           // M E = b, the ε-weighted L2 projection.
  CURL_CURL_MASS,            // (K − ω²M) E = b, the driven operator, all faces PEC.
  CURL_CURL_MASS_NEUMANN,    // As CURL_CURL_MASS, but the x = 1 face is natural (PMC).
  CURL_CURL_MASS_IMPEDANCE,  // As CURL_CURL_MASS, but the x = 1 face is an impedance face.
};

// The Neumann-face and impedance problems take the Neumann-face cases; the others take the
// cases that vanish tangentially on every face. The impedance face combines a resistive,
// an inductive, and a capacitive branch; its exactness check also runs the branches one at
// a time.
void CheckExactness(const MmsCase &polynomial, Problem problem);
void CheckConvergence(const MmsCase &smooth, Problem problem);

// Exactness of the impedance problem with the combined face at a second frequency,
// ω = 0.8, with the Neumann-face polynomial case.
void CheckImpedanceExactnessAtOmega08(const MmsCase &polynomial);

// End-to-end comparison of two backends' data for the same problem.
void CheckAgreement(const MmsCase &candidate, const MmsCase &reference, Problem problem);

}  // namespace palace::testing::mms::driven

#endif  // PALACE_TEST_MMS_DRIVEN_HPP
