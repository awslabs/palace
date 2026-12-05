// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_ERROR_ESTIMATOR_HPP
#define PALACE_LINALG_ERROR_ESTIMATOR_HPP

#include <complex>
#include <memory>
#include <optional>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "fem/errorindicator.hpp"
#include "fem/fespace.hpp"
#include "fem/libceed/operator.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace palace
{

class MaterialPropertyCoefficient;
class MaterialOperator;

// The flux recovery space of the error estimators: a view of the given space which is
// broken (discontinuous) across the interior boundaries formed by the boundary attributes
// in crack_attr_list (see FiniteElementSpace's broken-view constructor), or nullptr when
// the mesh has no such interior boundaries (then the recovery uses the given space itself).
// The estimators and the postprocessing of the recovered flux (PostOperator) build it with
// this one rule from the same space and list, so that they hold D on the same space
// (SD-403, SD-3202). Collective.
std::unique_ptr<FiniteElementSpace>
BuildBrokenFluxSpace(FiniteElementSpace &fespace, const std::vector<int> &crack_attr_list);

//
// Classes used in the estimation of element-wise solution errors via a global L2 projection
// of a discontinuous flux onto a smooth space (flux recovery).
//

template <typename VecType>
class TimeDependentFluxErrorEstimator;

// This solver computes a smooth recovery of a discontinuous flux. The difference between
// this resulting smooth flux and the original non-smooth flux provides a localizable error
// estimate.
//
// The recovery of the flux coeff F is the projection which is orthogonal in the
// coeff⁻¹-weighted inner product. The projection of a frequency-dependent flux,
// coeff (1 + Σₖ wₖ(ω) fₖ) F, uses the same frequency-independent mass matrix, solver, and
// preconditioner of the smooth space, with the constant flux operator F₀ and the flux
// operators Fₖ of the coefficients fₖ (given relative to coeff) assembled once and only
// their complex scalar weights wₖ given at each frequency.
template <typename VecType>
class FluxProjector
{
  using OperType =
      std::conditional_t<std::is_same_v<VecType, ComplexVector>, ComplexOperator, Operator>;

private:
  // Operator for the mass matrix inversion.
  std::unique_ptr<OperType> Flux, M;

  // Flux operators Fₖ for the weighted terms.
  std::vector<std::unique_ptr<OperType>> Flux_k;

  // Linear solver and preconditioner for the projected linear system.
  std::unique_ptr<BaseKspSolver<OperType>> ksp;

  // Workspace object for solver application.
  mutable VecType rhs;

public:
  // The constant flux F₀ only, and with the weighted terms Fₖ of the coefficients coeff_k,
  // relative to coeff. Not a default argument: the coefficient type is incomplete here.
  FluxProjector(const MaterialPropertyCoefficient &coeff,
                const FiniteElementSpaceHierarchy &smooth_fespaces,
                const FiniteElementSpace &rhs_fespace, double tol, int max_it, int print,
                bool use_mg);
  FluxProjector(const MaterialPropertyCoefficient &coeff,
                const FiniteElementSpaceHierarchy &smooth_fespaces,
                const FiniteElementSpace &rhs_fespace, double tol, int max_it, int print,
                bool use_mg, const std::vector<MaterialPropertyCoefficient> &coeff_k);

  // y = M⁻¹ F₀ x.
  void Mult(const VecType &x, VecType &y) const;

  // y = M⁻¹ (F₀ + Σₖ wₖ Fₖ) x, with one weight per term.
  void Mult(const VecType &x, VecType &y, const std::vector<std::complex<double>> &w) const
    requires std::is_same_v<VecType, ComplexVector>;

  // Recovery CG uses the preconditioned residual norm, not the Euclidean norm.
  bool GetConverged() const { return ksp->GetConverged(); }
  int GetTotalIterations() const { return ksp->NumTotalMultIterations(); }
  double GetFinalRelativeResidual() const { return ksp->GetFinalRelativeResidual(); }
  double GetInitialResidual() const { return ksp->GetInitialResidual(); }
  double GetFinalResidual() const { return ksp->GetFinalResidual(); }
};

// Retained libCEED QFunction contexts (one per element geometry sub-operator and libCEED
// context), owned for in-place updates of their values.
class CeedContextList
{
private:
  std::vector<std::pair<Ceed, CeedQFunctionContext>> ctx;

public:
  CeedContextList() = default;
  CeedContextList(CeedContextList &&other) noexcept : ctx(std::move(other.ctx))
  {
    other.ctx.clear();
  }
  CeedContextList &operator=(CeedContextList &&) = delete;
  CeedContextList(const CeedContextList &) = delete;
  CeedContextList &operator=(const CeedContextList &) = delete;
  ~CeedContextList();

  void Append(Ceed ceed, CeedQFunctionContext c);
  bool Empty() const { return ctx.empty(); }

  // Overwrite the values of every context, all of the given size.
  void Update(const void *data, std::size_t size) const;
};

// Forward declarations for friend access.
template <typename VecType>
class BoundaryModeFluxErrorEstimator;

// Class used for computing gradient flux error estimate, η_K = || ε Eₕ - D ||_K, where D
// denotes a smooth reconstruction of ε Eₕ = ε ∇Vₕ with continuous normal component, in
// the energy norm || F ||²_K = ∫_K Fᴴ ε⁻¹ F dx.
//
// With a frequency-dependent material (complex fields only), the discontinuous flux is
// the complete constitutive Dₕ = ε(iω) Eₕ, with the complex permittivity of every
// material, including the loss tangent of a constant one, and the recovered D its
// projection. The indicator is η²_K = ∫_K (Dₕ - D)ᴴ W⁻¹ (Dₕ - D) dx, with the positive
// stored-energy permittivity W(ω) of each model (Re{ε} for a constant material): a
// positive, energy-scaled recovery indicator, not a stored-energy error bound. W E is not a
// displacement (εE, not WE, has a continuous normal component), so it is not recovered.
// A material without a stored electric energy (MaterialOperator::HasStoredElectricEnergy)
// uses ε∞ instead, a numerical weight, with a warning. Without a frequency-dependent
// material, the established indicator above with Re{ε} is unchanged.
template <typename VecType = Vector>
class GradFluxErrorEstimator
{
  friend class TimeDependentFluxErrorEstimator<VecType>;
  friend class BoundaryModeFluxErrorEstimator<VecType>;

private:
  // Recovery space which is discontinuous across interior boundaries, when there are any.
  std::unique_ptr<FiniteElementSpaceHierarchy> broken_rt_fespaces;

  // Finite element spaces used to represent E and the recovered D.
  const FiniteElementSpace &nd_fespace, &rt_fespace;

  // Material properties (not owned), and the globally supported frequency-dependent
  // materials (configured models), which select the complex constitutive route. With a
  // loss tangent, that route also projects Im{ε} of the constant materials.
  const MaterialOperator &mat_op;
  std::vector<std::size_t> fd_materials;
  bool fd_loss_tangent = false;

  // Global L2 projection solver.
  FluxProjector<VecType> projector;

  // Operator which performs the integration of the flux error on each element, and its
  // retained contexts (ε', ε'', W⁻¹ tables) on the complex constitutive route, at the
  // real angular frequency fd_omega.
  ceed::Operator integ_op;
  CeedContextList integ_ctx;
  mutable double fd_omega = 0.0;

  // Temporary vectors for error estimation.
  mutable VecType E_gf, D, D_gf;

  // Squared elemental indicators, and the squared elemental energy norms of the recovered
  // flux of the last estimate (for a fallback normalization).
  Vector ComputeEstimates(const VecType &E) const;
  Vector ComputeEstimates(const VecType &E, double omega) const
    requires std::is_same_v<VecType, ComplexVector>;
  Vector RecoveredFluxNorms() const;
  void SetFrequency(double omega) const
    requires std::is_same_v<VecType, ComplexVector>;

public:
  // The recovered D is allowed to be discontinuous across the interior boundaries formed
  // by the boundary attributes in crack_attr_list (which are treated as physically
  // separating the two sides, e.g. thin conducting sheets), using a broken finite element
  // space as for a mesh cut along these interior boundaries.
  GradFluxErrorEstimator(const MaterialOperator &mat_op, FiniteElementSpace &nd_fespace,
                         FiniteElementSpaceHierarchy &rt_fespaces, double tol, int max_it,
                         int print, bool use_mg,
                         const std::vector<int> &crack_attr_list = {});

  // Compute elemental error indicators given the electric field as a vector of true dofs,
  // and fold into an existing indicator. The indicators are nondimensionalized using the
  // total field energy. For real (static or transient) fields only, which do not see a
  // frequency-dependent material.
  void AddErrorIndicator(const VecType &E, double Et, ErrorIndicator &indicator) const
    requires(!std::is_same_v<VecType, ComplexVector>);

  // The same for complex fields at their required real angular frequency ω. A constant
  // material does not depend on ω. Et is empty exactly when the total field energy is not
  // available (MaterialOperator::HasStoredElectricEnergy); the indicators are then
  // normalized by the energy norm of the recovered flux, a numerical norm.
  void AddErrorIndicator(const VecType &E, std::optional<double> Et, double omega,
                         ErrorIndicator &indicator) const
    requires std::is_same_v<VecType, ComplexVector>;
  // With the electric flux D recovered by RecoverFlux: real (electrostatic) fields only, so
  // that a complex field's call is never taken for it.
  void AddErrorIndicator(const VecType &E, const VecType &D, double Et,
                         ErrorIndicator &indicator) const
    requires(!std::is_same_v<VecType, ComplexVector>);

  // Recover D = epsilon E in the H(div)-conforming flux space.
  void RecoverFlux(const VecType &E, VecType &D) const;

  // The space of the recovered D (true dofs): broken across the interior boundaries of
  // crack_attr_list when the mesh has any, else the finest space of rt_fespaces.
  const FiniteElementSpace &GetFluxSpace() const { return rt_fespace; }

  const FluxProjector<VecType> &GetFluxProjector() const { return projector; }
};

// Class used for computing curl flux error estimate, η_K = || μ⁻¹ Bₕ - H ||_K where H
// denotes a smooth reconstruction of μ⁻¹ Bₕ = μ⁻¹ ∇ × Eₕ with continuous tangential
// component.
template <typename VecType = Vector>
class CurlFluxErrorEstimator
{
  friend class TimeDependentFluxErrorEstimator<VecType>;
  friend class BoundaryModeFluxErrorEstimator<VecType>;

private:
  // Recovery space which is discontinuous across interior boundaries, when there are any.
  std::unique_ptr<FiniteElementSpaceHierarchy> broken_nd_fespaces;

  // Finite element space used to represent B and the recovered H.
  const FiniteElementSpace &rt_fespace, &nd_fespace;

  // Global L2 projection solver.
  FluxProjector<VecType> projector;

  // Operator which performs the integration of the flux error on each element.
  ceed::Operator integ_op;

  // Temporary vectors for error estimation.
  mutable VecType B_gf, H, H_gf;

  Vector ComputeEstimates(const VecType &B) const;
  Vector RecoveredFluxNorms() const;

public:
  // The recovered H is allowed to be discontinuous across the interior boundaries formed
  // by the boundary attributes in crack_attr_list, see GradFluxErrorEstimator.
  CurlFluxErrorEstimator(const MaterialOperator &mat_op, FiniteElementSpace &rt_fespace,
                         FiniteElementSpaceHierarchy &nd_fespaces, double tol, int max_it,
                         int print, bool use_mg,
                         const std::vector<int> &crack_attr_list = {});

  // Compute elemental error indicators given the magnetic flux density as a vector of true
  // dofs, and fold into an existing indicator. The indicators are nondimensionalized using
  // the total field energy.
  void AddErrorIndicator(const VecType &B, double Et, ErrorIndicator &indicator) const;
};

// Class used for computing sum of the gradient flux and curl flux error estimates for 3D,
// η²_K = || ε Eₕ - D ||²_K + || μ⁻¹ Bₕ - H ||²_K, where D and H denote smooth
// reconstructions of ε Eₕ = ε ∇Vₕ with continuous normal component and μ⁻¹ Bₕ = μ⁻¹ ∇ × Eₕ
// with continuous tangential component.
template <typename VecType>
class TimeDependentFluxErrorEstimator
{
private:
  GradFluxErrorEstimator<VecType> grad_estimator;
  CurlFluxErrorEstimator<VecType> curl_estimator;

public:
  TimeDependentFluxErrorEstimator(const MaterialOperator &mat_op,
                                  FiniteElementSpaceHierarchy &nd_fespaces,
                                  FiniteElementSpaceHierarchy &rt_fespaces, double tol,
                                  int max_it, int print, bool use_mg,
                                  const std::vector<int> &crack_attr_list = {});

  // Real fields only; complex fields require their frequency, below.
  void AddErrorIndicator(const VecType &E, const VecType &B, double Et,
                         ErrorIndicator &indicator) const
    requires(!std::is_same_v<VecType, ComplexVector>);

  // The same for complex fields at their required real angular frequency ω, with Et empty
  // without a total field energy (see GradFluxErrorEstimator).
  void AddErrorIndicator(const VecType &E, const VecType &B, std::optional<double> Et,
                         double omega, ErrorIndicator &indicator) const
    requires std::is_same_v<VecType, ComplexVector>;
  // With the electric flux D recovered by RecoverElectricFlux, for real and complex fields
  // (D is recovered with the frequency-independent permittivity, so Et is always given).
  void AddErrorIndicator(const VecType &E, const VecType &B, const VecType &D,
                         std::optional<double> Et, ErrorIndicator &indicator) const;
  void RecoverElectricFlux(const VecType &E, VecType &D) const;
  const FiniteElementSpace &GetElectricFluxSpace() const
  {
    return grad_estimator.GetFluxSpace();
  }

  // The same for a total-field/scattered-field solution: the indicators of the total field
  // E_t, B_t on the elements with an attribute of tf_attr_marker (the total-field region),
  // where the discrete solution is the total field, and of the scattered field E_s, B_s on
  // all other elements, where it is the scattered field. They are normalized by the energy
  // norm of the recovered fluxes of the same fields, element by element.
  void AddErrorIndicator(const VecType &E_t, const VecType &B_t, const VecType &E_s,
                         const VecType &B_s, const mfem::Array<int> &tf_attr_marker,
                         double omega, ErrorIndicator &indicator) const
    requires std::is_same_v<VecType, ComplexVector>;
};

// 2D boundary mode error estimator. Owns its own single-level FE spaces for flux
// recovery. Uses L2 curl space (scalar Bz) + H1 hierarchy (smooth H projection)
// instead of RT/ND.
template <typename VecType>
class BoundaryModeFluxErrorEstimator
{
private:
  GradFluxErrorEstimator<VecType> grad_estimator;
  CurlFluxErrorEstimator<VecType> curl_estimator;

public:
  BoundaryModeFluxErrorEstimator(const MaterialOperator &mat_op,
                                 FiniteElementSpaceHierarchy &nd_fespaces,
                                 FiniteElementSpaceHierarchy &rt_fespaces,
                                 FiniteElementSpace &curl_fespace,
                                 FiniteElementSpaceHierarchy &h1_fespaces, double tol,
                                 int max_it, int print, bool use_mg,
                                 const std::vector<int> &crack_attr_list = {});

  // Real (transient) fields only; complex fields require their frequency, below.
  void AddErrorIndicator(const VecType &E, const VecType &B, double Et,
                         ErrorIndicator &indicator) const
    requires(!std::is_same_v<VecType, ComplexVector>);

  // The same for complex fields at their required real angular frequency ω, with Et empty
  // without a total field energy (see GradFluxErrorEstimator).
  void AddErrorIndicator(const VecType &E, const VecType &B, std::optional<double> Et,
                         double omega, ErrorIndicator &indicator) const
    requires std::is_same_v<VecType, ComplexVector>;
  // With the electric flux D recovered by RecoverElectricFlux, for real and complex fields
  // (D is recovered with the frequency-independent permittivity, so Et is always given).
  void AddErrorIndicator(const VecType &E, const VecType &B, const VecType &D,
                         std::optional<double> Et, ErrorIndicator &indicator) const;
  void RecoverElectricFlux(const VecType &E, VecType &D) const;
  const FiniteElementSpace &GetElectricFluxSpace() const
  {
    return grad_estimator.GetFluxSpace();
  }
};

}  // namespace palace

#endif  // PALACE_LINALG_ERROR_ESTIMATOR_HPP
