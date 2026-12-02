// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SURFACE_RATIONAL_IMPEDANCE_OPERATOR_HPP
#define PALACE_MODELS_SURFACE_RATIONAL_IMPEDANCE_OPERATOR_HPP

#include <complex>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <mfem.hpp>
#include "utils/configfile.hpp"
#include "utils/precision.hpp"

namespace palace
{

class IoData;
class MaterialOperator;
class MaterialPropertyCoefficient;
class Units;

enum class ProblemType : char;

//
// A class handling general rational surface impedance boundaries.
//
// The surface impedance per square is a user-provided rational function of frequency,
//
//     Zs(s) = N(s) / D(s),    s = iω,
//
// with N and D real polynomials given as coefficient lists (highest-degree-first). The
// roots of N are the zeros and the roots of D are the poles of Zs, so any passive lumped
// (RLC / network) response can be represented. Unlike the parallel-RLC impedance handled by
// SurfaceImpedanceOperator (which maps onto the constant stiffness/damping/mass matrices),
// a general Zs(ω) is an arbitrary function of frequency and therefore contributes to the
// frequency-dependent "extra" system matrix A2(ω), exactly like the finite-conductivity
// Robin BC (SurfaceConductivityOperator). It is consequently available only for
// frequency-domain driven and boundary mode problems.
//
class SurfaceRationalImpedanceOperator
{
private:
  // Reference to material property data (not owned).
  const MaterialOperator &mat_op;

  // Frequency scale factor [GHz], used to report physical frequencies in warnings.
  real_t freq_scale = 1.0;

  // Rational surface impedance per boundary: Zs(s) = N(s)/D(s), s = iω, with N and D real
  // polynomial coefficients stored nondimensionalized and highest-degree-first.
  struct RationalImpedanceData
  {
    std::vector<real_t> num, den;
    // Long division s·D(s) = P(s)·N(s) + R(s) with deg(R) < deg(N), splitting the Robin
    // coefficient g(s) = s·D/N = P + R/N into a polynomial part P (exactly representable
    // in a polynomial eigenvalue pencil) and a strictly proper remainder R/N (the pole
    // part). Highest-degree-first; an empty vector is the zero polynomial.
    std::vector<real_t> robin_quotient, robin_remainder;
    mfem::Array<int> attr_list;
    std::unordered_map<int, real_t> attr_scaling;
    bool warned_passivity = false;  // One-shot guard for the per-frequency passivity check.
  };
  std::vector<RationalImpedanceData> boundaries;

  void SetUpBoundaryProperties(const std::vector<config::RationalImpedanceData> &impedance,
                               const std::unordered_set<int> &split_attributes,
                               ProblemType problem_type, const mfem::ParMesh &mesh);
  void PrintBoundaryInfo(const Units &units, const mfem::ParMesh &mesh);

public:
  SurfaceRationalImpedanceOperator(
      const std::vector<config::RationalImpedanceData> &impedance,
      const std::unordered_set<int> &split_attributes, ProblemType problem_type,
      const Units &units, const MaterialOperator &mat_op, const mfem::ParMesh &mesh);
  SurfaceRationalImpedanceOperator(const IoData &iodata, const MaterialOperator &mat_op,
                                   const mfem::ParMesh &mesh);

  // Returns array of rational surface impedance attributes.
  mfem::Array<int> GetAttrList() const;

  // Number of configured rational impedance boundaries.
  int GetNumBoundaries() const { return static_cast<int>(boundaries.size()); }

  // Mesh boundary attributes of boundary index idx (as given in the configuration file).
  const mfem::Array<int> &GetAttrList(int idx) const { return boundaries[idx].attr_list; }

  // Stamp a unit coefficient (including the per-attribute crack scaling) for boundary
  // index idx, times coeff, so that for coeff = 1 the assembled boundary mass matrix M_b
  // satisfies: contribution of boundary idx to A2(λ) = g(λ)·M_b with
  // g = EvalRobinCoefficient(idx, ·). Used for the frequency-dependent boundary mass terms
  // of SurfaceTerms.
  void AddUnitBdrCoefficients(int idx, MaterialPropertyCoefficient &fb,
                              real_t coeff = 1.0) const;

  // Evaluate the scalar Robin coefficient g(s) = s·D(s)/N(s) of boundary idx at complex
  // s = iω = λ (nondimensional): the term iω / Zs(iω) per square which the Robin BC adds
  // to the frequency-dependent system matrix A2(ω), exactly as the parallel admittance Ys =
  // 1/Rs + 1/(iωLs) + iωCs contributes iω·Ys to K + iωC - ω²M. Errors when the admittance
  // is singular (Zs = 0) at s.
  std::complex<real_t> EvalRobinCoefficient(int idx, std::complex<real_t> s) const;

  // The static limit of the Robin coefficient of boundary idx, lim g(s) as s → 0: nonzero
  // when Zs has a simple zero at s = 0 (Zs ~ s·L, an inductive sheet, which carries DC
  // current; D(0)/N'(0) in lowest terms), and zero when Zs(0) is nonzero or infinite.
  // Errors for a zero of higher order, where the admittance iω/Zs is singular at s = 0.
  double GetStaticRobinCoefficient(int idx) const;

  // Warn (once for each boundary) when the impedance of boundary idx is not passive at the
  // real frequency ω: Re{Zs(iω)} < 0. Returns whether it warned.
  bool CheckPassivity(int idx, double omega);

  // Evaluate the strictly proper (pole) part R(s)/N(s) of the Robin coefficient of
  // boundary idx, from the long division g = P + R/N. The polynomial part P = g - R/N is
  // exactly representable in a polynomial eigenvalue pencil whenever deg(P) <= 2.
  std::complex<real_t> EvalRobinRemainder(int idx, std::complex<real_t> s) const;

  // Effective degree of the polynomial part P of the Robin coefficient of boundary idx
  // (-1 for the zero polynomial).
  int GetRobinQuotientDegree(int idx) const;

  // Coefficients of the polynomial part P of the Robin coefficient of boundary idx
  // (highest-degree-first, nondimensionalized; empty is the zero polynomial).
  const std::vector<real_t> &GetRobinQuotient(int idx) const
  {
    return boundaries[idx].robin_quotient;
  }
};

}  // namespace palace

#endif  // PALACE_MODELS_SURFACE_RATIONAL_IMPEDANCE_OPERATOR_HPP
