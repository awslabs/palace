// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_INTEGRATOR_HPP
#define PALACE_FEM_INTEGRATOR_HPP

#include <memory>
#include <optional>
#include <vector>
#include <mfem.hpp>
#include "fem/libceed/ceed.hpp"

namespace palace
{

class MaterialPropertyCoefficient;

//
// Classes which implement or extend bilinear and linear form integrators. In doc strings u
// refers to the trial function, and v the test function.
//

namespace fem
{

// Helper functions for creating an integration rule to exactly integrate polynomials of
// order 2 * p_trial + order(|J|) + q_extra.
struct DefaultIntegrationOrder
{
  inline static int p_trial = -1;  // Must be initialized before use
  inline static bool q_order_jac = true;
  inline static int q_order_extra_pk = 0;
  inline static int q_order_extra_qk = 0;
  static int Get(const mfem::IsoparametricTransformation &T);
  static int Get(const mfem::ElementTransformation &T);
  static int Get(const mfem::Mesh &mesh, mfem::Geometry::Type geom);
};

}  // namespace fem

// Base class for libCEED-based bilinear form integrators.
class BilinearFormIntegrator
{
protected:
  const MaterialPropertyCoefficient *Q;
  bool assemble_q_data;
  bool transpose;

public:
  BilinearFormIntegrator(const MaterialPropertyCoefficient *Q = nullptr,
                         const bool transpose = false)
    : Q(Q), assemble_q_data(false), transpose(transpose)
  {
  }
  BilinearFormIntegrator(const MaterialPropertyCoefficient &Q, const bool transpose = false)
    : Q(&Q), assemble_q_data(false), transpose(transpose)
  {
  }
  virtual ~BilinearFormIntegrator() = default;

  virtual void Assemble(Ceed ceed, CeedElemRestriction trial_restr,
                        CeedElemRestriction test_restr, CeedBasis trial_basis,
                        CeedBasis test_basis, CeedVector geom_data,
                        CeedElemRestriction geom_data_restr, CeedOperator *op) const = 0;

  virtual void SetMapTypes(int trial_type, int test_type) {}

  // Sorted list of the (libCEED, 1-based) attributes on which the integrator's coefficients
  // are not identically zero, or no value if the integrator may contribute on every
  // attribute. Element contributions from the other attributes are exactly zero, so
  // assembly can skip those elements.
  virtual std::optional<std::vector<int>> GetNonzeroCoefficientAttributes() const;

  void AssembleQuadratureData() { assemble_q_data = true; }

  // Whether the form is symmetric, a(u, v) = a(v, u), with the same trial and test spaces.
  virtual bool IsSymmetric() const { return false; }

  // The integrator of the transposed form, aᵀ(u, v) = a(v, u), with the same trial and test
  // spaces, or nullptr if it is not available.
  virtual std::unique_ptr<BilinearFormIntegrator> GetTranspose() const { return nullptr; }
};

// Integrator for a(u, v) = (Q u, v) for H1 and L2 elements (also for vector (H1)ᵈ
// spaces).
class MassIntegrator : public BilinearFormIntegrator
{
protected:
  int trial_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  int test_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  void SetMapTypes(int trial_type, int test_type) override
  {
    trial_map_type = trial_type;
    test_map_type = test_type;
  }

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Q u, v) for vector finite elements.
class VectorFEMassIntegrator : public BilinearFormIntegrator
{
protected:
  int trial_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  int test_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  void SetMapTypes(int trial_type, int test_type) override
  {
    trial_map_type = trial_type;
    test_map_type = test_type;
  }

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Q n x u, n x v) for Nedelec elements on the boundary of a 3D
// domain, where n x u is the tangential trace of u rotated by 90° about the boundary normal
// n. For H1 elements, it integrates a(u, v) = (Q n x grad u, n x grad v) instead, the
// corresponding term of the auxiliary space operator (like DiffusionIntegrator for
// VectorFEMassIntegrator).
class RotatedVectorFEMassIntegrator : public BilinearFormIntegrator
{
protected:
  int trial_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  int test_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  void SetMapTypes(int trial_type, int test_type) override
  {
    trial_map_type = trial_type;
    test_map_type = test_type;
  }

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Q grad u, grad v) for H1 elements.
class DiffusionIntegrator : public BilinearFormIntegrator
{
public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Q curl u, curl v) for Nedelec elements.
class CurlCurlIntegrator : public BilinearFormIntegrator
{
public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrators for the PML terms. The PML material tensors μ̃⁻¹ and ε̃ are evaluated at each
// quadrature point from the physical coordinate (and for an extruded PML the depth into the
// layer, both cached in the geometry data) and a packed QFunction context (layout in
// fem/qfunctions/coeff/pml_qf.h) which also holds the complex prefactor c, the output part
// (real, imaginary, or magnitude), and the frequency of the stretch. Attributes outside of
// the PML regions get no contribution. These are used alongside the standard integrators,
// whose material coefficients exclude the PML attributes (see
// MaterialOperator::GetBulkAttributeToMaterial). Only 3D elements are supported.
//
// The tensors cost far more to evaluate than a material coefficient (complex stretch
// factors and, for an extruded PML, the complex Jacobian of the stretch, its adjugate, and
// for α > 0 a Gauss-Legendre rule for the stretched depth), so unlike the other integrators
// the PML integrators always store them at the quadrature points, in every operator and on
// every device: after assembly, a PML point costs what an anisotropic material point with
// stored quadrature data costs.
//
// The PML tensors are complex symmetric, so the real and imaginary parts of the forms are
// symmetric, except for the Floquet cross term, which is antisymmetric.
class PMLIntegratorBase : public BilinearFormIntegrator
{
protected:
  const void *ctx;
  std::size_t ctx_size;

  // Context owned by the integrator, as for a transpose with another prefactor.
  std::shared_ptr<std::vector<char>> owned_ctx;

public:
  PMLIntegratorBase(const void *ctx, std::size_t ctx_size)
    : BilinearFormIntegrator(nullptr), ctx(ctx), ctx_size(ctx_size)
  {
  }

  bool IsSymmetric() const override { return true; }
};

// a(u, v) = (c μ̃⁻¹ curl u, curl v) for H(curl) elements.
class CurlCurlPMLIntegrator : public PMLIntegratorBase
{
public:
  using PMLIntegratorBase::PMLIntegratorBase;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// a(u, v) = (c ε̃ u, v) for H(curl) elements.
class VectorFEMassPMLIntegrator : public PMLIntegratorBase
{
public:
  using PMLIntegratorBase::PMLIntegratorBase;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// a(u, v) = (c_μ μ̃⁻¹ curl u, curl v) + (c_ε ε̃ u, v) for H(curl) elements.
class CurlCurlMassPMLIntegrator : public PMLIntegratorBase
{
public:
  using PMLIntegratorBase::PMLIntegratorBase;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// a(u, v) = (c ε̃ ∇u, ∇v) for H1 elements: the auxiliary space (gradient subspace)
// projection of the H(curl) PML mass term, used by the multigrid auxiliary space smoothers.
class DiffusionPMLIntegrator : public PMLIntegratorBase
{
public:
  using PMLIntegratorBase::PMLIntegratorBase;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// a(u, v) = (c [k ×]ᵀ μ̃⁻¹ [k ×] u, v) for H(curl) elements, where [k ×] is the matrix
// representation of the cross product with the Floquet wave vector.
class FloquetMassPMLIntegrator : public PMLIntegratorBase
{
public:
  using PMLIntegratorBase::PMLIntegratorBase;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// a(u, v) = (c [k ×]ᵀ μ̃⁻¹ [k ×] ∇u, ∇v) for H1 elements: the auxiliary space projection of
// the Floquet PML mass term.
class FloquetDiffusionPMLIntegrator : public PMLIntegratorBase
{
public:
  using PMLIntegratorBase::PMLIntegratorBase;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// a(u, v) = (c [k ×]ᵀ μ̃⁻¹ curl u, v) - (c μ̃⁻¹ [k ×] u, curl v) for H(curl) elements,
// mirroring the pair of MixedVectorCurl/MixedVectorWeakCurl integrators used for the
// Floquet terms outside of the PML.
class FloquetCrossPMLIntegrator : public PMLIntegratorBase
{
public:
  using PMLIntegratorBase::PMLIntegratorBase;

  // The transpose of the antisymmetric form is the form with the opposite prefactor.
  bool IsSymmetric() const override { return false; }
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// Integrator for a(u, v) = (Q div u, div v) for Raviart-Thomas elements.
class DivDivIntegrator : public BilinearFormIntegrator
{
public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Qd grad u, grad v) + (Qm u, v) for H1 elements.
class DiffusionMassIntegrator : public BilinearFormIntegrator
{
protected:
  const MaterialPropertyCoefficient *Q_mass = nullptr;
  bool transpose_mass = false;

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;
  DiffusionMassIntegrator(const MaterialPropertyCoefficient &Q,
                          const MaterialPropertyCoefficient &Q_mass,
                          const bool transpose = false, const bool transpose_mass = false)
    : BilinearFormIntegrator(Q, transpose), Q_mass(&Q_mass), transpose_mass(transpose_mass)
  {
  }

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  std::optional<std::vector<int>> GetNonzeroCoefficientAttributes() const override;

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Qc curl u, curl v) + (Qm u, v) for Nedelec elements.
class CurlCurlMassIntegrator : public BilinearFormIntegrator
{
protected:
  const MaterialPropertyCoefficient *Q_mass = nullptr;
  bool transpose_mass = false;

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;
  CurlCurlMassIntegrator(const MaterialPropertyCoefficient &Q,
                         const MaterialPropertyCoefficient &Q_mass,
                         const bool transpose = false, const bool transpose_mass = false)
    : BilinearFormIntegrator(Q, transpose), Q_mass(&Q_mass), transpose_mass(transpose_mass)
  {
  }

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  std::optional<std::vector<int>> GetNonzeroCoefficientAttributes() const override;

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Qd div u, div v) + (Qm u, v) for Raviart-Thomas elements.
class DivDivMassIntegrator : public BilinearFormIntegrator
{
protected:
  const MaterialPropertyCoefficient *Q_mass = nullptr;
  bool transpose_mass = false;

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;
  DivDivMassIntegrator(const MaterialPropertyCoefficient &Q,
                       const MaterialPropertyCoefficient &Q_mass,
                       const bool transpose = false, const bool transpose_mass = false)
    : BilinearFormIntegrator(Q, transpose), Q_mass(&Q_mass), transpose_mass(transpose_mass)
  {
  }

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  std::optional<std::vector<int>> GetNonzeroCoefficientAttributes() const override;

  // Symmetric for symmetric coefficients, with the transposed coefficients as transpose.
  bool IsSymmetric() const override;
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;
};

// Integrator for a(u, v) = (Q grad u, v) for u in H1 and v in H(curl) or H(div).
class MixedVectorGradientIntegrator : public BilinearFormIntegrator
{
protected:
  int trial_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  int test_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  void SetMapTypes(int trial_type, int test_type) override
  {
    trial_map_type = trial_type;
    test_map_type = test_type;
  }
};

// Integrator for a(u, v) = -(Q u, grad v) for u in H(curl) and v in H1.
class MixedVectorWeakDivergenceIntegrator : public BilinearFormIntegrator
{
public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// Integrator for a(u, v) = (Q curl u, v) for u in H(curl) and v in H(div) or H(curl), times
// a scale (one by default). On the boundary of a 3D domain (u and v in H(curl)), curl u is
// the curl of the tangential trace of u, (n · curl u) n with the boundary normal n.
class MixedVectorCurlIntegrator : public BilinearFormIntegrator
{
protected:
  int trial_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  int test_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  double scale = 1.0;  // Factor of the form

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  void SetMapTypes(int trial_type, int test_type) override
  {
    trial_map_type = trial_type;
    test_map_type = test_type;
  }

  // The transpose of the form, with the transposed coefficient (see
  // MixedVectorWeakCurlIntegrator).
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;

  void SetScale(double a) { scale = a; }
};

// Integrator for a(u, v) = -(Q u, curl v) for u in H(div) or H(curl) and v in H(curl),
// times a scale (one by default). On the boundary of a 3D domain (u and v in H(curl)), curl
// v is the curl of the tangential trace of v, as for MixedVectorCurlIntegrator.
class MixedVectorWeakCurlIntegrator : public BilinearFormIntegrator
{
protected:
  int trial_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  int test_map_type = mfem::FiniteElement::UNKNOWN_MAP_TYPE;
  double scale = 1.0;  // Factor of the form

public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;

  void SetMapTypes(int trial_type, int test_type) override
  {
    trial_map_type = trial_type;
    test_map_type = test_type;
  }

  // The transpose of the form, with the transposed coefficient (see
  // MixedVectorCurlIntegrator).
  std::unique_ptr<BilinearFormIntegrator> GetTranspose() const override;

  void SetScale(double a) { scale = a; }
};

// Integrator for a(u, v) = (Q grad u, v) for u in H1 and v in (H1)ᵈ.
class GradientIntegrator : public BilinearFormIntegrator
{
public:
  using BilinearFormIntegrator::BilinearFormIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis trial_basis, CeedBasis test_basis, CeedVector geom_data,
                CeedElemRestriction geom_data_restr, CeedOperator *op) const override;
};

// Base class for libCEED-based integrators of the derivative of a form a(u, w) with respect
// to the positions of the mesh nodes, for given fields u and w. Each has the coefficient of
// the integrator whose form it differentiates.
class ShapeDerivativeIntegrator
{
protected:
  const MaterialPropertyCoefficient *Q;
  bool transpose;

public:
  ShapeDerivativeIntegrator(const MaterialPropertyCoefficient *Q = nullptr,
                            const bool transpose = false)
    : Q(Q), transpose(transpose)
  {
  }
  ShapeDerivativeIntegrator(const MaterialPropertyCoefficient &Q,
                            const bool transpose = false)
    : Q(&Q), transpose(transpose)
  {
  }
  virtual ~ShapeDerivativeIntegrator() = default;

  virtual void Assemble(Ceed ceed, CeedElemRestriction restr, CeedBasis basis, CeedVector u,
                        CeedVector w, CeedElemRestriction mesh_restr, CeedBasis mesh_basis,
                        CeedVector geom_data, CeedElemRestriction geom_data_restr,
                        CeedOperator *op) const = 0;
};

// Integrator for the shape derivative of a(u, v) = (Q grad u, grad v) for H1 elements
// (DiffusionIntegrator).
class DiffusionShapeIntegrator : public ShapeDerivativeIntegrator
{
public:
  using ShapeDerivativeIntegrator::ShapeDerivativeIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction restr, CeedBasis basis, CeedVector u,
                CeedVector w, CeedElemRestriction mesh_restr, CeedBasis mesh_basis,
                CeedVector geom_data, CeedElemRestriction geom_data_restr,
                CeedOperator *op) const override;
};

// Integrator for the shape derivative of a(u, v) = (Q u, v) for scalar H1 elements, on
// domain or boundary elements (MassIntegrator).
class MassShapeIntegrator : public ShapeDerivativeIntegrator
{
public:
  using ShapeDerivativeIntegrator::ShapeDerivativeIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction restr, CeedBasis basis, CeedVector u,
                CeedVector w, CeedElemRestriction mesh_restr, CeedBasis mesh_basis,
                CeedVector geom_data, CeedElemRestriction geom_data_restr,
                CeedOperator *op) const override;
};

// Integrator for the shape derivative of a(u, v) = (Q u, v) for H(curl) elements, on
// domain or boundary elements (VectorFEMassIntegrator).
class VectorFEMassShapeIntegrator : public ShapeDerivativeIntegrator
{
public:
  using ShapeDerivativeIntegrator::ShapeDerivativeIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction restr, CeedBasis basis, CeedVector u,
                CeedVector w, CeedElemRestriction mesh_restr, CeedBasis mesh_basis,
                CeedVector geom_data, CeedElemRestriction geom_data_restr,
                CeedOperator *op) const override;
};

// Integrator for the shape derivative of a(u, v) = (Q curl u, curl v) for H(curl)
// elements, on domain or boundary elements (CurlCurlIntegrator).
class CurlCurlShapeIntegrator : public ShapeDerivativeIntegrator
{
public:
  using ShapeDerivativeIntegrator::ShapeDerivativeIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction restr, CeedBasis basis, CeedVector u,
                CeedVector w, CeedElemRestriction mesh_restr, CeedBasis mesh_basis,
                CeedVector geom_data, CeedElemRestriction geom_data_restr,
                CeedOperator *op) const override;
};

// Integrator for the shape derivative of the linear form (f, v) for H(curl) elements on
// boundary elements, with f constant on each attribute (VectorFEBoundaryLFIntegrator). The
// vector f is the first column of the coefficient, and the field u is unused.
class VectorFEBoundaryLFShapeIntegrator : public ShapeDerivativeIntegrator
{
public:
  using ShapeDerivativeIntegrator::ShapeDerivativeIntegrator;

  void Assemble(Ceed ceed, CeedElemRestriction restr, CeedBasis basis, CeedVector u,
                CeedVector w, CeedElemRestriction mesh_restr, CeedBasis mesh_basis,
                CeedVector geom_data, CeedElemRestriction geom_data_restr,
                CeedOperator *op) const override;
};

// Base class for all discrete interpolators.
class DiscreteInterpolator
{
public:
  void Assemble(Ceed ceed, CeedElemRestriction trial_restr, CeedElemRestriction test_restr,
                CeedBasis interp_basis, CeedOperator *op, CeedOperator *op_t);
};

// Interpolator for the identity map, where the domain space is a subspace of the range
// space (discrete embedding matrix).
using IdentityInterpolator = DiscreteInterpolator;

// Interpolator for the discrete gradient map from an H1 space to an H(curl) space.
using GradientInterpolator = DiscreteInterpolator;

// Interpolator for the discrete curl map from an H(curl) space to an H(div) space.
using CurlInterpolator = DiscreteInterpolator;

// Interpolator for the discrete divergence map from an H(div) space to an L2 space.
using DivergenceInterpolator = DiscreteInterpolator;

// Similar to MFEM's VectorFEBoundaryTangentLFIntegrator for ND spaces, but instead of
// computing (n x f, v), this just computes (f, v). Also eliminates the a and b quadrature
// parameters and uses fem::DefaultIntegrationOrder instead.
class VectorFEBoundaryLFIntegrator : public mfem::LinearFormIntegrator
{
private:
  mfem::VectorCoefficient &Q;
  mfem::DenseMatrix vshape;
  mfem::Vector f_loc, f_hat;

public:
  VectorFEBoundaryLFIntegrator(mfem::VectorCoefficient &QG) : Q(QG) {}

  void AssembleRHSElementVect(const mfem::FiniteElement &fe, mfem::ElementTransformation &T,
                              mfem::Vector &elvect) override;
};

// Similar to MFEM's BoundaryLFIntegrator for H1 spaces, but eliminates the a and b
// quadrature parameters and uses fem::DefaultIntegrationOrder instead.
class BoundaryLFIntegrator : public mfem::LinearFormIntegrator
{
private:
  mfem::Coefficient &Q;
  mfem::Vector shape;

public:
  BoundaryLFIntegrator(mfem::Coefficient &QG) : Q(QG) {}

  void AssembleRHSElementVect(const mfem::FiniteElement &fe, mfem::ElementTransformation &T,
                              mfem::Vector &elvect) override;
};

using VectorFEDomainLFIntegrator = VectorFEBoundaryLFIntegrator;
using DomainLFIntegrator = BoundaryLFIntegrator;

}  // namespace palace

#endif  // PALACE_FEM_INTEGRATOR_HPP
