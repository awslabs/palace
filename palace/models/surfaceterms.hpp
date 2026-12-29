// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_SURFACE_TERMS_HPP
#define PALACE_MODELS_SURFACE_TERMS_HPP

#include <complex>
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "models/farfieldboundaryoperator.hpp"
#include "models/surfaceconductivityoperator.hpp"
#include "models/surfaceimpedanceoperator.hpp"
#include "models/surfacerationalimpedanceoperator.hpp"

namespace palace
{

class IoData;
class MaterialOperator;
class MaterialPropertyCoefficient;
class Units;

namespace config
{

struct BoundaryData;

}  // namespace config

enum class ProblemType : char;

//
// The surface boundary conditions of one mesh (the 3D mesh, the face mesh of a wave port,
// or a 2D cross-section): absorbing (farfield), finite conductivity, impedance, and
// rational impedance boundaries. Each method adds the terms of all of these boundaries, so
// an assembler which calls it has the terms of every type.
//
// Inside this class, each type is named in each method to which it contributes. To add a
// surface boundary type, edit the member and both constructors, GetAttrList, HasDamping if
// it has a damping term, each Add* method to which it contributes a term, and if a term
// depends on frequency, the list of frequency-dependent terms (sigma_terms and the
// ExtraSystemBdrMassTerm methods, from which the summed ExtraSystemBdrMass methods and
// their preconditioner forms are built) and, if the term has a nonzero static limit,
// AddStaticExtraSystemBdrMassCoefficients. Outside this class, SpaceOperator and
// BoundaryModeOperator name each type for their boundary checks (CheckBoundaryProperties),
// and config::BoundaryData::GetCrossSectionEdgeAttributes for the boundary edges of 2D
// cross-sections.
//
// Next to a dispersive material k, with a frequency-dependent permittivity, a conductivity,
// or a loss tangent, the terms of an absorbing boundary have the scale r_k(ω) of its
// material (FarfieldBoundaryOperator::GetDispersiveScale). Its first-order term is one of
// the frequency-dependent boundary mass terms, or with only a loss tangent, where r_k is
// constant, a damping term with a complex coefficient. Its second-order terms are added
// with those of the other absorbing boundaries (AddExtraSystemBdrCoefficients), and in a 2D
// mode solve are second-order absorbing boundary terms of their own (the
// SecondOrderFarfieldTerm methods). The real and imaginary parts of their scales have no
// sign where r_k is not real (a lossy material, or a Drude medium below its plasma
// frequency), so the real preconditioner of the 3D solve and both preconditioners of a 2D
// mode solve take the magnitudes of these terms, and the coarse level of the complex
// preconditioner of the 3D solve, where a real-valued coarse solve flips the sign of the
// second-order curl-curl term, the magnitude of that term
// (AddFlippedPreconditionerBdrCoefficients); otherwise, the complex preconditioner of the
// 3D solve has the terms of the system.
//
class SurfaceTerms
{
private:
  FarfieldBoundaryOperator farfield_op;
  SurfaceConductivityOperator surf_sigma_op;
  SurfaceImpedanceOperator surf_z_op;
  SurfaceRationalImpedanceOperator surf_rz_op;

  // Surface conductivity groups with nonzero conductivity, the first of the
  // frequency-dependent boundary mass terms.
  std::vector<std::size_t> sigma_terms;

  // Add the frequency-dependent boundary mass terms at the (possibly complex) frequency ω,
  // split into real and imaginary parts, to the boundary coefficient of a vector field or
  // of a scalar field (see AddExtraSystemBdrMassCoefficients), or their preconditioner
  // form (see AddPreconditionerExtraSystemBdrMassCoefficients).
  void AddExtraSystemBdrMassImpl(std::complex<double> omega, bool scalar,
                                 bool preconditioner, MaterialPropertyCoefficient &fbr,
                                 MaterialPropertyCoefficient &fbi);

public:
  // The boundary attributes are checked on mesh (which also gives the surface normals of
  // the printed summary), and mat_op maps them to the boundary elements of the mesh which
  // is assembled: for a wave port, mesh is the parent 3D mesh and mat_op the material
  // operator of the face mesh of the port. The constructor from IoData also warns when the
  // second-order absorbing boundary is not passive for the Floquet wave vector
  // (FarfieldBoundaryOperator::CheckFloquetPassivity).
  SurfaceTerms(const config::BoundaryData &boundaries, ProblemType problem_type,
               const Units &units, const MaterialOperator &mat_op,
               const mfem::ParMesh &mesh);
  SurfaceTerms(const IoData &iodata, const MaterialOperator &mat_op,
               const mfem::ParMesh &mesh);

  // Returns the attributes of all surface boundaries.
  mfem::Array<int> GetAttrList() const;

  // Whether there are damping terms (resistive impedance or absorbing boundaries).
  bool HasDamping() const;

  // Add the stiffness (inductance), damping (resistance and first-order absorbing
  // boundaries), and mass (capacitance) terms to the boundary coefficient of a vector field
  // (the tangential trace). The damping terms are split into real and imaginary parts: that
  // of an absorbing boundary is complex next to a material with a loss tangent. The
  // overload with one coefficient, for a real-valued preconditioner, adds their sum.
  void AddStiffnessBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb);
  void AddDampingBdrCoefficients(std::complex<double> coeff,
                                 MaterialPropertyCoefficient &fbr,
                                 MaterialPropertyCoefficient &fbi);
  void AddDampingBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb)
  {
    AddDampingBdrCoefficients(coeff, fb, fb);
  }
  void AddMassBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb);

  // Add the damping terms to the boundary coefficient of a scalar field (the out-of-plane
  // field component of a 2D mode solve): as AddDampingBdrCoefficients, but with the scalar
  // inverse impedance of the material next to the absorbing boundaries.
  //
  // Both damping methods add the absorbing terms before the impedance terms. The order
  // changes a coefficient only where MaterialPropertyCoefficient::AddMaterialProperty finds
  // a stored coefficient equal to a new one to a relative 1e-9, which then takes the new
  // value for the boundaries of both.
  void AddScalarDampingBdrCoefficients(std::complex<double> coeff,
                                       MaterialPropertyCoefficient &fbr,
                                       MaterialPropertyCoefficient &fbi);
  void AddScalarDampingBdrCoefficients(double coeff, MaterialPropertyCoefficient &fb)
  {
    AddScalarDampingBdrCoefficients(coeff, fb, fb);
  }

  // Add the frequency-dependent boundary mass terms (finite conductivity and rational
  // impedance boundaries, and the first-order term of absorbing boundaries next to a
  // material with a frequency-dependent r_k) at the frequency ω, split into real and
  // imaginary parts, to the boundary coefficient of a vector field (the tangential trace)
  // or of a scalar field (the out-of-plane field component of a 2D mode solve), as the
  // damping methods. These are the frequency-dependent terms of a 2D mode solve. They are
  // the terms of the list below, each its unit coefficient times the real part of its scale
  // at ω in fbr, then times the imaginary part in fbi. At a real frequency, a rational
  // impedance boundary which is not passive warns once.
  void AddExtraSystemBdrMassCoefficients(double omega, MaterialPropertyCoefficient &fbr,
                                         MaterialPropertyCoefficient &fbi);
  void AddScalarExtraSystemBdrMassCoefficients(double omega,
                                               MaterialPropertyCoefficient &fbr,
                                               MaterialPropertyCoefficient &fbi);

  // The same terms for the preconditioners of a 2D mode solve, with fbi their loss part
  // (fbr for a real-valued preconditioner): as above, except that the term of the
  // absorbing boundaries next to a frequency-dependent material k adds the magnitude
  // |ω r_k(ω)| of its scale to fbi, like the damping of the other absorbing boundaries.
  void AddPreconditionerExtraSystemBdrMassCoefficients(double omega,
                                                       MaterialPropertyCoefficient &fbr,
                                                       MaterialPropertyCoefficient &fbi);
  void AddScalarPreconditionerExtraSystemBdrMassCoefficients(
      double omega, MaterialPropertyCoefficient &fbr, MaterialPropertyCoefficient &fbi);

  // Add all frequency-dependent terms at the frequency ω: the boundary mass terms of
  // AddExtraSystemBdrMassCoefficients (fb) and the second-order absorbing boundary terms
  // (see FarfieldBoundaryOperator::AddExtraSystemBdrCoefficients): boundary curl-curl
  // (dfb), rotated boundary mass (frb), and mixed boundary curl (fpb, dropped when null).
  // The complex-ω overload is the analytic continuation, which reduces to the other one for
  // real ω.
  void AddExtraSystemBdrCoefficients(
      double omega, MaterialPropertyCoefficient &dfbr, MaterialPropertyCoefficient &dfbi,
      MaterialPropertyCoefficient &fbr, MaterialPropertyCoefficient &fbi,
      MaterialPropertyCoefficient &frbr, MaterialPropertyCoefficient &frbi,
      MaterialPropertyCoefficient *fpbr, MaterialPropertyCoefficient *fpbi);
  void AddExtraSystemBdrCoefficients(
      std::complex<double> omega, MaterialPropertyCoefficient &dfbr,
      MaterialPropertyCoefficient &dfbi, MaterialPropertyCoefficient &fbr,
      MaterialPropertyCoefficient &fbi, MaterialPropertyCoefficient &frbr,
      MaterialPropertyCoefficient &frbi, MaterialPropertyCoefficient *fpbr,
      MaterialPropertyCoefficient *fpbi);

  // Add the static limits (ω → 0) of the frequency-dependent boundary mass terms to the
  // boundary coefficient of a vector field (the tangential trace), for the static system
  // stiffness K + A2(0) of the quasistatic anchor solves of circuit synthesis. Only a
  // rational impedance boundary whose Robin coefficient has a nonzero static limit
  // contributes (SurfaceRationalImpedanceOperator::GetStaticRobinCoefficient, for example
  // an inductive sheet, Zs ~ s·L): the scales of finite conductivity boundaries and of the
  // absorbing boundaries next to a dispersive material vanish as ω → 0, and the
  // second-order absorbing terms, whose pole at ω = 0 has no static limit, are left out.
  // No term is evaluated at ω = 0. For the screening s² = nu2 of the anchor solves, the
  // capacitive term nu2 q₂ of the polynomial part q₀ + q₁ s + q₂ s² of the Robin
  // coefficient of each rational impedance boundary is added too, as circuit synthesis puts
  // q₂ in the capacitance matrix (a parallel LC sheet, g(s) = 1/L + C s², is then the
  // Impedance sheet with the same L and C), and so are the finite conductivity terms at
  // s = ν, where they are real and positive: a good conductor, whose term vanishes at DC,
  // is nearly PEC at the screening frequency.
  void AddStaticExtraSystemBdrMassCoefficients(MaterialPropertyCoefficient &fb,
                                               double nu2 = 0.0) const;

  // The frequency-dependent terms of a real-valued preconditioner of the 3D solve at ω,
  // in one coefficient each: the boundary curl-curl (dfb), boundary mass (fb), and rotated
  // boundary mass (frb) terms of AddExtraSystemBdrCoefficients, without the mixed boundary
  // curl terms. The second-order absorbing boundary terms are those of
  // FarfieldBoundaryOperator::AddPreconditionerBdrCoefficients, and each boundary mass term
  // adds the sum of the real and imaginary parts of its scale, except that of the
  // absorbing boundaries next to a frequency-dependent material, which adds the magnitude
  // of its scale (as AddPreconditionerExtraSystemBdrMassCoefficients).
  void AddRealPreconditionerExtraSystemBdrCoefficients(double omega,
                                                       MaterialPropertyCoefficient &dfb,
                                                       MaterialPropertyCoefficient &fb,
                                                       MaterialPropertyCoefficient &frb);
  void AddRealPreconditionerExtraSystemBdrCoefficients(std::complex<double> omega,
                                                       MaterialPropertyCoefficient &dfb,
                                                       MaterialPropertyCoefficient &fb,
                                                       MaterialPropertyCoefficient &frb);

  // For the coarse level of the complex preconditioner of the 3D solve, when its
  // coarse-level solver is applied to the sum of its real and imaginary parts: the
  // coefficients which, added to the boundary curl-curl coefficients of
  // AddExtraSystemBdrCoefficients after their sign is flipped there, replace the terms next
  // to dispersive materials by their magnitudes on the imaginary part
  // (FarfieldBoundaryOperator::AddFlippedPreconditionerBdrCoefficients).
  void AddFlippedPreconditionerBdrCoefficients(std::complex<double> omega,
                                               MaterialPropertyCoefficient &dfbr,
                                               MaterialPropertyCoefficient &dfbi) const;

  // The frequency-dependent boundary mass terms one at a time, for the index 0 <= i <
  // GetNumExtraSystemBdrMassTerms(): each a boundary mass with a unit coefficient which is
  // scaled by a function of the (possibly complex) frequency ω. The terms are one for each
  // surface conductivity group with nonzero conductivity, scaled by i ω / Z(ω), then one
  // for each rational impedance boundary, scaled by i ω / Zs(iω), then one for the
  // absorbing boundaries next to each dispersive material k with a frequency-dependent r_k,
  // scaled by i ω r_k(ω) (FarfieldBoundaryOperator::GetDispersiveScale). A term gives the
  // unit coefficient of a vector field (the tangential trace, as AddDampingBdrCoefficients)
  // and that of a scalar field (the out-of-plane field component of a 2D mode solve, as
  // AddScalarDampingBdrCoefficients), times coeff; for finite conductivity and rational
  // impedance boundaries the two are the same, and for an absorbing boundary they are the
  // inverse impedance of the material at ε∞, as a tensor and as a scalar.
  int GetNumExtraSystemBdrMassTerms() const;
  void AddExtraSystemBdrMassTermCoefficients(int i, MaterialPropertyCoefficient &fb,
                                             double coeff = 1.0) const;
  void AddScalarExtraSystemBdrMassTermCoefficients(int i, MaterialPropertyCoefficient &fb,
                                                   double coeff = 1.0) const;
  std::complex<double> GetExtraSystemBdrMassTermScale(int i,
                                                      std::complex<double> omega) const;

  // The rational approximation of the scale of a term over a range of |ω| with a relative
  // error of at most tol, for an absorbing boundary next to a material with a conductivity
  // (FarfieldBoundaryOperator::GetDispersiveDampingPoles). None for the other terms.
  std::optional<FarfieldBoundaryOperator::DampingPoles>
  GetExtraSystemBdrMassTermPoles(int i, double omega_min, double omega_max,
                                 double tol) const;

  // The second-order absorbing boundary terms of a 2D mode solve one at a time, for the
  // index 0 <= i < GetNumSecondOrderFarfieldTerms() (none without second-order absorbing
  // boundaries): one for the absorbing boundaries next to lossless constant materials, then
  // one for those next to each dispersive material k (in the order of
  // FarfieldBoundaryOperator::GetDispersiveMaterial). A term is the curl-curl coefficient
  // of the absorbing boundary condition, μ⁻¹c₀, times coeff (see the
  // CurlCurlBdrCoefficients methods of FarfieldBoundaryOperator), scaled by β(ω) = 1/(2iω),
  // or 1/(2iω r_k(ω)) next to material k (FarfieldBoundaryOperator::GetDispersiveScale), at
  // the (possibly complex) frequency ω: the coefficient β μ⁻¹c₀ of the boundary curl-curl
  // term of the 3D solve (AddExtraSystemBdrCoefficients), without Floquet terms. A term can
  // have no boundary elements on the mesh.
  int GetNumSecondOrderFarfieldTerms() const;
  void AddSecondOrderFarfieldTermCoefficients(int i, MaterialPropertyCoefficient &fb,
                                              double coeff = 1.0) const;
  std::complex<double> GetSecondOrderFarfieldTermScale(int i,
                                                       std::complex<double> omega) const;

  // The label of term i in output files and log lines (surfsigma_<group>,
  // rationalz_<boundary>, and farfield_permittivity_<k>), and the name of its boundary in
  // messages, for example "rational impedance boundary (attribute 5)".
  std::string GetExtraSystemBdrMassTermLabel(int i) const;
  std::string GetExtraSystemBdrMassTermName(int i) const;

  // An exact split of the scale of a term, as a function c(s) of s = iω (the scale at ω is
  // c(iω)): c(s) = P(s) + R(s), with a polynomial P and a strictly proper rational
  // remainder R. GetExtraSystemBdrMassTermSplit returns it for the terms which have one:
  // a rational impedance boundary, for which it is the long division of the Robin
  // coefficient s D(s) / N(s), and not a surface conductivity group or an absorbing
  // boundary. Its functions refer to this SurfaceTerms.
  struct ExactSplit
  {
    // Coefficients of P, highest degree first (empty for the zero polynomial), and the
    // degree of P without leading zero coefficients (-1 for the zero polynomial).
    std::vector<double> polynomial;
    int degree;

    // c(s) and R(s).
    std::function<std::complex<double>(std::complex<double>)> coefficient, remainder;
  };
  std::optional<ExactSplit> GetExtraSystemBdrMassTermSplit(int i) const;

  // Access to the operators of each type, for operations which only one solve has.
  auto &GetFarfieldOp() { return farfield_op; }
  auto &GetRationalImpedanceOp() { return surf_rz_op; }
  const auto &GetFarfieldOp() const { return farfield_op; }
  const auto &GetSurfaceConductivityOp() const { return surf_sigma_op; }
  const auto &GetSurfaceImpedanceOp() const { return surf_z_op; }
  const auto &GetRationalImpedanceOp() const { return surf_rz_op; }
};

}  // namespace palace

#endif  // PALACE_MODELS_SURFACE_TERMS_HPP
