// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_FARFIELD_BOUNDARY_OPERATOR_HPP
#define PALACE_MODELS_FARFIELD_BOUNDARY_OPERATOR_HPP

#include <complex>
#include <optional>
#include <utility>
#include <vector>
#include <mfem.hpp>

namespace palace
{

class IoData;
class MaterialOperator;
class MaterialPropertyCoefficient;
class Units;

namespace config
{

struct FarfieldBoundaryData;
struct SolverData;

}  // namespace config

enum class MaterialProperty : char;
enum class ProblemType : char;

//
// A class handling farfield, or absorbing, boundaries.
//
class FarfieldBoundaryOperator
{
private:
  // Reference to material property data (not owned).
  const MaterialOperator &mat_op;

  // List of all absorbing boundary condition attributes.
  mfem::Array<int> farfield_attr;

  // First- or second-order absorbing boundary condition.
  int order;

  // libCEED boundary attributes of the absorbing boundaries next to lossless constant
  // materials, and those next to every other material, called dispersive here: one with a
  // frequency-dependent permittivity, a conductivity, or a loss tangent. The boundary
  // condition uses the wave number and admittance of the material, which are those of the
  // lossless material with the permittivity ε∞ times the scale r(ω) of its wave
  // permittivity (MaterialOperator::EvaluateWaveScale), for each of its wave axes
  // (MaterialOperator::WaveAxes): one entry for a scalar material. The entries with a
  // constant r (a loss tangent) are last, and their first-order term is a damping term,
  // with a complex coefficient.
  struct DispersiveAttributes
  {
    std::size_t material, axes;
    mfem::Array<int> attrs;
  };
  mfem::Array<int> ceed_attr_other;
  std::vector<DispersiveAttributes> ceed_attr_dispersive;
  std::size_t num_dispersive_damping = 0;

  // Coefficient μ⁻¹c₀ of the second-order absorbing BC on the farfield attributes, as a map
  // from the libCEED boundary attributes to materials and the material properties, and with
  // a Floquet wave vector k (or k₀ with frequency scaling), its products with k kᵀ and [k
  // x]. Built once, when order >= 2.
  mfem::Array<int> curlcurl_attr_mat;
  mfem::DenseTensor curlcurl_mat, curlcurl_kkT_mat, curlcurl_kx_mat;

  mfem::Array<int> SetUpBoundaryProperties(const config::FarfieldBoundaryData &farfield,
                                           ProblemType problem_type,
                                           const mfem::ParMesh &mesh);

  void SetUpCurlCurlCoefficients();

  // The part of the coefficients of the absorbing boundaries next to dispersive material k
  // on its wave axes: the inverse impedance on this process, and the fraction of the
  // second-order coefficient μ⁻¹c₀.
  mfem::DenseMatrix GetDispersiveInvImpedance(std::size_t k) const;
  double GetDispersiveLightSpeedWeight(std::size_t k) const;
  void AddCurlCurlBdrCoefficients(const mfem::Array<int> &attrs, std::complex<double> a,
                                  std::complex<double> wave_vector_scale,
                                  MaterialPropertyCoefficient &dfr,
                                  MaterialPropertyCoefficient &dfi,
                                  MaterialPropertyCoefficient &frr,
                                  MaterialPropertyCoefficient &fri,
                                  MaterialPropertyCoefficient *fpr,
                                  MaterialPropertyCoefficient *fpi) const;

public:
  FarfieldBoundaryOperator(const config::FarfieldBoundaryData &farfield,
                           ProblemType problem_type, const MaterialOperator &mat_op,
                           const mfem::ParMesh &mesh);
  FarfieldBoundaryOperator(const IoData &iodata, const MaterialOperator &mat_op,
                           const mfem::ParMesh &mesh);

  // Returns array of farfield BC attributes.
  const auto &GetAttrList() const { return farfield_attr; }

  // Returns order of absorbing BC approximation.
  int GetOrder() const { return order; }

  // Warn when the tangential part k_t of the Floquet wave vector makes the second-order
  // absorbing BC non-passive: for TE fields, it imposes the effective wavenumber
  // k - k_t²/(2k), which is negative for k_t > √2 k, with k the wavenumber of the material
  // at the boundary at the lowest frequency of the simulation.
  void CheckFloquetPassivity(const config::SolverData &solver, ProblemType problem_type,
                             const Units &units, const mfem::ParMesh &mesh) const;

  // Add contributions to system matrices from first- or second-order absorbing boundary
  // condition. The damping coefficients are the real and imaginary parts of coeff times the
  // inverse impedance, on the boundaries where it does not depend on frequency: it is
  // complex next to a material with a loss tangent. The extra system coefficients include
  // the rest.
  void AddDampingBdrCoefficients(std::complex<double> coeff,
                                 MaterialPropertyCoefficient &fbr,
                                 MaterialPropertyCoefficient &fbi) const;

  // The damping coefficients with the scalar inverse impedance of the domain material
  // adjacent to each absorbing boundary element, for the boundary coefficient of a scalar
  // field (the out-of-plane field component of a 2D mode solve). Assumes an isotropic
  // material at the absorbing boundaries.
  void AddScalarDampingBdrCoefficients(std::complex<double> coeff,
                                       MaterialPropertyCoefficient &fbr,
                                       MaterialPropertyCoefficient &fbi) const;

  // Add the second-order absorbing BC term at the frequency ω (see
  // AddCurlCurlBdrCoefficients with a = β = 1/(2iω)) to the real and imaginary parts of the
  // system matrix, also next to dispersive materials. Without a Floquet wave vector, frbr,
  // frbi, fpbr, fpbi are unchanged. The first-order term next to a dispersive material
  // with a frequency-dependent scale is a frequency-dependent boundary mass term of
  // SurfaceTerms (from AddDispersiveDampingBdrCoefficients and GetDispersiveScale).
  void AddExtraSystemBdrCoefficients(double omega, MaterialPropertyCoefficient &dfbr,
                                     MaterialPropertyCoefficient &dfbi,
                                     MaterialPropertyCoefficient &frbr,
                                     MaterialPropertyCoefficient &frbi,
                                     MaterialPropertyCoefficient *fpbr,
                                     MaterialPropertyCoefficient *fpbi);

  // Complex-ω overload, used by the eigenmode nonlinear solve where the second-order
  // absorbing-BC coefficient β = 1/(2iω) is evaluated at the genuinely complex eigenvalue
  // (ω = -i·λ). For real ω (imag = 0) this produces the same split as the double overload.
  void AddExtraSystemBdrCoefficients(std::complex<double> omega,
                                     MaterialPropertyCoefficient &dfbr,
                                     MaterialPropertyCoefficient &dfbi,
                                     MaterialPropertyCoefficient &frbr,
                                     MaterialPropertyCoefficient &frbi,
                                     MaterialPropertyCoefficient *fpbr,
                                     MaterialPropertyCoefficient *fpbi);

  // Absorbing boundaries next to dispersive material k (of NumDispersiveMaterials, the
  // material of index GetDispersiveMaterial(k) of the material operator, which has one k
  // for each of its wave axes): the first-order term is iω·r_k(ω) times the damping
  // coefficient, and the second-order term i·(0.5/ω)/r_k(ω) times the curl-curl
  // coefficient, both with the high-frequency permittivity. The first-order term is a term
  // of the extra system matrix for the first NumDispersiveDampingTerms() of them, whose r_k
  // depends on frequency, and of the damping matrix for the others.
  std::size_t NumDispersiveMaterials() const { return ceed_attr_dispersive.size(); }
  std::size_t NumDispersiveDampingTerms() const { return num_dispersive_damping; }
  std::size_t GetDispersiveMaterial(std::size_t k) const
  {
    return ceed_attr_dispersive.at(k).material;
  }

  // The second-order extra system terms for a real-valued preconditioner, in one
  // coefficient each: the boundary curl-curl term next to lossless constant materials as
  // the negative sum of its real and imaginary parts, and the terms next to dispersive
  // materials by their magnitudes |0.5/(ω r_k(ω))|, which stay positive also where r_k is
  // not real (lossy, or a Drude medium below its plasma frequency). The first-order terms
  // with a frequency-dependent r_k are added by SurfaceTerms
  // (SurfaceTerms::AddRealPreconditionerExtraSystemBdrCoefficients). The system operator is
  // unchanged.
  void AddPreconditionerBdrCoefficients(std::complex<double> omega,
                                        MaterialPropertyCoefficient &df,
                                        MaterialPropertyCoefficient &fr) const;
  // For the coarse level of the complex preconditioner, when its coarse-level solver is
  // applied to the sum of its real and imaginary parts (UseRealCoarseApproximation): added
  // to the curl-curl coefficients of AddExtraSystemBdrCoefficients after their sign is
  // flipped there (SpaceOperator::AssemblePreconditioner), these replace the terms next to
  // dispersive materials, 0.5/(iω r_k(ω)), by their magnitudes |0.5/(ω r_k(ω))| on the
  // imaginary part, as in AddPreconditionerBdrCoefficients: flipped, they are negative
  // where Re ε < 0 (a Drude medium below its plasma frequency, or a reststrahlen band). The
  // other levels keep the terms of the system.
  void AddFlippedPreconditionerBdrCoefficients(std::complex<double> omega,
                                               MaterialPropertyCoefficient &dfr,
                                               MaterialPropertyCoefficient &dfi) const;
  std::complex<double> GetDispersiveScale(std::size_t k, std::complex<double> omega) const;
  // The relative derivative d ln r_k / d ln p of the scale with respect to a property p of
  // a constant material.
  std::complex<double> GetDispersiveScaleDerivative(std::size_t k,
                                                    MaterialProperty property,
                                                    std::complex<double> omega) const;
  // A rational approximation of the scale s r_k of a first-order term next to a material
  // with a conductivity, d s + Σⱼ cⱼ s/(s - pⱼ), for the eigensolvers which linearize it
  // (EigenvalueSolver::AddPoleTerms). It is passive, with d, cⱼ > 0 and pⱼ < 0.
  struct DampingPoles
  {
    double damping;
    std::vector<std::complex<double>> poles, coeffs;

    std::complex<double> Evaluate(std::complex<double> s) const;
  };
  // The approximation with a relative error of at most tol at s = iω, for a complex ω with
  // a magnitude in the given range and a quality factor of at least 1. None if this takes
  // too many poles, or if the frequency dependence of the material is not that of a
  // conductivity only.
  std::optional<DampingPoles> GetDispersiveDampingPoles(std::size_t k, double omega_min,
                                                        double omega_max, double tol) const;
  void AddDispersiveDampingBdrCoefficients(std::size_t k, double coeff,
                                           MaterialPropertyCoefficient &fb) const;
  // Add coeff times the curl-curl coefficient μ⁻¹c₀ of the second-order absorbing BC, with
  // neither the scale a of the complex overloads nor the Floquet terms, on the absorbing
  // boundaries next to lossless constant materials, or next to dispersive material k, to
  // df. No-op when order < 2.
  void AddCurlCurlBdrCoefficients(double coeff, MaterialPropertyCoefficient &df) const;
  void AddDispersiveCurlCurlBdrCoefficients(std::size_t k, double coeff,
                                            MaterialPropertyCoefficient &df) const;
  // Full second-order form of material k, with a unit material scale. The curl-curl
  // matrix includes the negative sign of β. Frequency-scaled Floquet terms are factored
  // separately into damping and stiffness forms below.
  void AddDispersiveCurlCurlBdrCoefficients(std::size_t k, std::complex<double> a,
                                            MaterialPropertyCoefficient &dfr,
                                            MaterialPropertyCoefficient &dfi,
                                            MaterialPropertyCoefficient &frr,
                                            MaterialPropertyCoefficient &fri,
                                            MaterialPropertyCoefficient *fpr,
                                            MaterialPropertyCoefficient *fpi) const;
  void AddDispersiveDampingFloquetBdrCoefficients(std::size_t k, double coeff,
                                                  MaterialPropertyCoefficient &fr) const;
  void AddDispersiveStiffnessFloquetBdrCoefficients(std::size_t k, double coeff,
                                                    MaterialPropertyCoefficient &fp) const;
  // The scalar version of the damping coefficient for the H1 block of the mode problem, on
  // each libCEED boundary attribute of material k.
  void AddDispersiveScalarDampingBdrCoefficients(std::size_t k, double coeff,
                                                 MaterialPropertyCoefficient &fb) const;

  // With a Floquet wave vector k = ω k₀ which depends on frequency
  // (FloquetReferenceFrequency), the Floquet terms of the second-order absorbing BC (see
  // AddCurlCurlBdrCoefficients) scale as iω (rotated boundary mass) and 1 (mixed boundary
  // curl), and are added with coefficient coeff to the damping and stiffness matrices
  // instead of the extra system matrix. No-op without a frequency dependent Floquet wave
  // vector.
  void AddDampingFloquetBdrCoefficients(double coeff, MaterialPropertyCoefficient &frb);
  void AddStiffnessFloquetBdrCoefficients(double coeff, MaterialPropertyCoefficient &fpb);

  // Add a·(μ⁻¹c₀ n·∇ₖ×u, n·∇₋ₖ×v) on nondispersive absorbing boundaries for scalar a,
  // with μ⁻¹c₀ normal projected. For a = β = 1/(2iω), this is the second-order absorbing BC
  // term (see docs/src/reference.md). With the Floquet wave vector k, the surface curl of
  // the field u exp(-i k·x) is exp(-i k·x) n·∇ₖ×u, where n·∇ₖ×u = n·∇×u - i n·(k x u),
  // which splits the Hermitian form into
  //   (μ⁻¹c₀ n·∇ₖ×u, n·∇₋ₖ×v) = (μ⁻¹c₀ n·∇×u, n·∇×v) + (μ⁻¹c₀ k kᵀ n x u, n x v)
  //       + i [(μ⁻¹c₀ [k x]ᵀ ∇×u, v) - (μ⁻¹c₀ [k x] u, ∇×v)],
  // with the boundary curl ∇×u = (n·∇×u) n of the tangential trace. The boundary curl-curl
  // term is added to dfr, dfi, the rotated boundary mass term
  // (RotatedVectorFEMassIntegrator) to frr, fri, and the mixed boundary curl terms
  // (transposed MixedVectorCurlIntegrator and MixedVectorWeakCurlIntegrator) to fpr, fpi,
  // unless null. The Floquet terms are only included with a Floquet wave vector which does
  // not depend on frequency (see AddDampingFloquetBdrCoefficients). No-op when order < 2 or
  // there are no farfield attributes.
  void AddCurlCurlBdrCoefficients(std::complex<double> a, MaterialPropertyCoefficient &dfr,
                                  MaterialPropertyCoefficient &dfi,
                                  MaterialPropertyCoefficient &frr,
                                  MaterialPropertyCoefficient &fri,
                                  MaterialPropertyCoefficient *fpr,
                                  MaterialPropertyCoefficient *fpi) const;
};

}  // namespace palace

#endif  // PALACE_MODELS_FARFIELD_BOUNDARY_OPERATOR_HPP
