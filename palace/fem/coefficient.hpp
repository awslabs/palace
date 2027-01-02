// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_COEFFICIENT_HPP
#define PALACE_FEM_COEFFICIENT_HPP

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <memory>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "fem/gridfunction.hpp"
#include "fem/interfacegram.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "utils/geodata.hpp"
#include "utils/labels.hpp"

// XX TODO: Add bulk element Eval() overrides to speed up postprocessing (also needed in
//          mfem::DataCollection classes.

namespace palace
{

//
// Derived coefficients which compute single values on internal boundaries where a possibly
// discontinuous function is given as an input grid function. These are all cheap to
// construct by design. All methods assume the provided grid function is ready for parallel
// comm on shared faces after a call to ExchangeFaceNbrData.
//

// Base class for coefficients which need to evaluate a GridFunction in a domain element
// attached to a boundary element, or both domain elements on either side for internal
// boundaries, with optional scaling factor.
class BdrGridFunctionCoefficient
{
protected:
  // XX TODO: For thread-safety (multiple threads evaluating a coefficient simultaneously),
  //          the FET, FET.Elem1, and FET.Elem2 objects cannot be shared.
  const mfem::ParMesh &mesh;
  mfem::FaceElementTransformations FET;
  mfem::IsoparametricTransformation T1, T2;
  const double scaling;  // scaling factor used for unit conversions

  bool GetBdrElementNeighborTransformations(int i, const mfem::IntegrationPoint &ip)
  {
    // Get the element transformations neighboring the element, and optionally set the
    // integration point too.
    return GetBdrElementNeighborTransformations(i, mesh, FET, T1, T2, &ip);
  }

public:
  BdrGridFunctionCoefficient(const mfem::ParMesh &mesh, double scaling = 1.0)
    : mesh(mesh), scaling(scaling)
  {
  }

  // For a boundary element, return the element transformation objects for the neighboring
  // domain elements. FET.Elem2 may be nullptr if the boundary is a true one-sided boundary,
  // but if it is shared with another subdomain then it will be populated. Expects
  // ParMesh::ExchangeFaceNbrData has been called already.
  static bool GetBdrElementNeighborTransformations(
      int i, const mfem::ParMesh &mesh, mfem::FaceElementTransformations &FET,
      mfem::IsoparametricTransformation &T1, mfem::IsoparametricTransformation &T2,
      const mfem::IntegrationPoint *ip = nullptr);

  // Return normal vector to the boundary element at an integration point. For a face
  // element, the normal points out of the element (from element 1 into element 2, if it
  // exists). This convention can be flipped with the optional parameter. It is assumed
  // that the element transformation has already been configured at the integration point
  // of interest.
  static void GetNormal(mfem::ElementTransformation &T, mfem::Vector &normal,
                        bool invert = false)
  {
    MFEM_ASSERT(normal.Size() == T.GetSpaceDim(),
                "Size mismatch for normal vector (space dimension = " << T.GetSpaceDim()
                                                                      << ")!");
    mfem::CalcOrtho(T.Jacobian(), normal);
    normal /= invert ? -normal.Norml2() : normal.Norml2();
  }
};

// Computes surface current Jₛ = n x H = n x μ⁻¹ B on boundaries from B as a vector grid
// function where n is an inward normal (computes -n x H for outward normal n). For a
// two-sided internal boundary, the contributions from both sides add.
class BdrSurfaceCurrentVectorCoefficient : public mfem::VectorCoefficient,
                                           public BdrGridFunctionCoefficient
{
private:
  const mfem::ParGridFunction &B;
  const MaterialOperator &mat_op;

public:
  BdrSurfaceCurrentVectorCoefficient(const mfem::ParGridFunction &B,
                                     const MaterialOperator &mat_op, double scaling = 1.0)
    : mfem::VectorCoefficient(B.ParFESpace()->GetParMesh()->SpaceDimension()),
      BdrGridFunctionCoefficient(*B.ParFESpace()->GetParMesh(), scaling), B(B),
      mat_op(mat_op)
  {
  }

  using mfem::VectorCoefficient::Eval;
  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    // Get neighboring elements.
    MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
                "Unexpected element type in BdrSurfaceCurrentVectorCoefficient!");
    bool ori = GetBdrElementNeighborTransformations(T.ElementNo, ip);

    // For interior faces, compute Jₛ = n x H = n x μ⁻¹ (B1 - B2), where B1 (B2) is B in
    // element 1 (element 2) and n points into element 1.
    if (vdim == 2)
    {
      // In 2D, B is a scalar (out-of-plane component). H_z = μ⁻¹_zz B_z. The surface
      // current on a 1D boundary edge is Jₛ = n x (H_z ẑ), which gives a tangential
      // 2D vector: Jₛ = H_z * (n_y, -n_x).
      double Hz = B.GetValue(*FET.Elem1, FET.Elem1->GetIntPoint());
      Hz *= mat_op.GetInvPermeabilityZZ(FET.Elem1->Attribute);
      if (FET.Elem2)
      {
        double Hz2 = B.GetValue(*FET.Elem2, FET.Elem2->GetIntPoint());
        Hz2 *= mat_op.GetInvPermeabilityZZ(FET.Elem2->Attribute);
        Hz -= Hz2;
      }
      double normal_data[2];
      mfem::Vector normal(normal_data, 2);
      GetNormal(T, normal, ori);
      V.SetSize(2);
      V[0] = Hz * normal[1];
      V[1] = -Hz * normal[0];
    }
    else
    {
      double W_data[3], VU_data[3];
      mfem::Vector W(W_data, vdim), VU(VU_data, vdim);
      B.GetVectorValue(*FET.Elem1, FET.Elem1->GetIntPoint(), W);
      mat_op.GetInvPermeability(FET.Elem1->Attribute).Mult(W, VU);
      if (FET.Elem2)
      {
        // Double-sided, not a true boundary. Add result with opposite normal.
        double VL_data[3];
        mfem::Vector VL(VL_data, vdim);
        B.GetVectorValue(*FET.Elem2, FET.Elem2->GetIntPoint(), W);
        mat_op.GetInvPermeability(FET.Elem2->Attribute).Mult(W, VL);
        VU -= VL;
      }

      // Orient with normal pointing into element 1.
      double normal_data[3];
      mfem::Vector normal(normal_data, vdim);
      GetNormal(T, normal, ori);
      V.SetSize(vdim);
      linalg::Cross3(normal, VU, V);
    }

    V *= scaling;
  }
};

// Computes the flux Φₛ = F ⋅ n with F = B or ε E on interior boundary elements using B or
// E given as a vector grid function. For a two-sided internal boundary, the contributions
// from both sides can either add or be averaged.
template <SurfaceFlux Type>
class BdrSurfaceFluxCoefficient : public mfem::Coefficient,
                                  public BdrGridFunctionCoefficient
{
private:
  const mfem::ParGridFunction *E, *B;
  const MaterialOperator &mat_op;
  bool two_sided;
  const mfem::Vector &x0;
  const mfem::Vector *ref_dir;  // Optional reference direction for normal orientation
  // ELECTRIC flux permittivity table (layout of MaterialOperator::GetPermittivityReal(),
  // not owned), in place of Re{ε}: Im{ε} for assembling the complex D = ε E of a lossy
  // dielectric from real-valued evaluations, or a table at the frequency of the fields
  // (see SurfacePostOperator::GetSurfaceFlux). nullptr for Re{ε} of mat_op.
  const mfem::DenseTensor *epsilon;

  void GetLocalFlux(mfem::ElementTransformation &T, mfem::Vector &V) const;

public:
  // Orientation modes
  enum class OrientationMode
  {
    CENTER_BASED,
    DIRECTION_BASED
  };

  // Constructor with center-based orientation
  BdrSurfaceFluxCoefficient(const mfem::ParGridFunction *E, const mfem::ParGridFunction *B,
                            const MaterialOperator &mat_op, bool two_sided,
                            const mfem::Vector &x0, double scaling = 1.0,
                            const mfem::DenseTensor *epsilon = nullptr)
    : mfem::Coefficient(),
      BdrGridFunctionCoefficient(
          E ? *E->ParFESpace()->GetParMesh() : *B->ParFESpace()->GetParMesh(), scaling),
      E(E), B(B), mat_op(mat_op), two_sided(two_sided), x0(x0), ref_dir(nullptr),
      epsilon(epsilon)
  {
    MFEM_VERIFY((E || (Type != SurfaceFlux::ELECTRIC && Type != SurfaceFlux::POWER)) &&
                    (B || (Type != SurfaceFlux::MAGNETIC && Type != SurfaceFlux::POWER)),
                "Missing E or B field grid function for surface flux coefficient!");
  }

  // Constructor with direction-based orientation
  BdrSurfaceFluxCoefficient(const mfem::ParGridFunction *E, const mfem::ParGridFunction *B,
                            const MaterialOperator &mat_op, bool two_sided,
                            const mfem::Vector &reference_direction, OrientationMode mode,
                            double scaling = 1.0)
    : mfem::Coefficient(),
      BdrGridFunctionCoefficient(
          E ? *E->ParFESpace()->GetParMesh() : *B->ParFESpace()->GetParMesh(), scaling),
      E(E), B(B), mat_op(mat_op), two_sided(two_sided), x0(reference_direction),
      ref_dir(mode == OrientationMode::DIRECTION_BASED ? &reference_direction : nullptr),
      epsilon(nullptr)
  {
    MFEM_VERIFY((E || (Type != SurfaceFlux::ELECTRIC && Type != SurfaceFlux::POWER)) &&
                    (B || (Type != SurfaceFlux::MAGNETIC && Type != SurfaceFlux::POWER)),
                "Missing E or B field grid function for surface flux coefficient!");
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    // Get neighboring elements.
    MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
                "Unexpected element type in BdrSurfaceFluxCoefficient!");
    bool ori = GetBdrElementNeighborTransformations(T.ElementNo, ip);

    // For interior faces, compute either F ⋅ n as the average or by adding the
    // contributions from opposite sides with opposite normals.
    const int vdim = T.GetSpaceDim();
    double VU_data[3];
    mfem::Vector VU(VU_data, vdim);
    GetLocalFlux(*FET.Elem1, VU);
    if (FET.Elem2)
    {
      // Double-sided, not a true boundary.
      double VL_data[3];
      mfem::Vector VL(VL_data, vdim);
      GetLocalFlux(*FET.Elem2, VL);
      if (two_sided)
      {
        // Add result with opposite normal. This happens on interior boundaries which are
        // not cracked, such as metal sheets (two_sided = true doesn't make sense for an
        // interior boundary without an associated BC).
        VU -= VL;
      }
      else
      {
        // Take the average of the values on both sides.
        add(0.5, VU, VL, VU);
      }
    }

    // Dot with normal direction and assign appropriate sign. The normal is oriented to
    // point into element 1.
    double normal_data[3];
    mfem::Vector normal(normal_data, vdim);
    GetNormal(T, normal, ori);
    double flux = VU * normal;
    if (two_sided)
    {
      return flux;
    }
    else
    {
      if (ref_dir && Type == SurfaceFlux::MAGNETIC)
      {
        // The reference direction selects the sign of the geometric normal; it is not a
        // projection axis for the field. This preserves the B ⋅ n surface-flux magnitude
        // for tilted and curved surfaces.
        const double alignment = normal * (*ref_dir);
        MFEM_VERIFY(
            std::abs(alignment) > 1.0e-12 * ref_dir->Norml2(),
            "Surface flux reference direction is tangent to the surface and cannot orient "
            "its normal!");
        return (alignment < 0.0) ? -flux : flux;
      }
      else
      {
        // Orient outward from the surface with the given center
        double x_data[3];
        mfem::Vector x(x_data, vdim);
        T.Transform(ip, x);
        x -= x0;
        return (x * normal < 0.0) ? -flux : flux;
      }
    }
  }
};

template <>
inline void BdrSurfaceFluxCoefficient<SurfaceFlux::ELECTRIC>::GetLocalFlux(
    mfem::ElementTransformation &T, mfem::Vector &V) const
{
  // Flux D = ε E, with the real or imaginary part of the permittivity.
  double W_data[3];
  mfem::Vector W(W_data, T.GetSpaceDim());
  E->GetVectorValue(T, T.GetIntPoint(), W);
  if (epsilon)
  {
    mat_op.GetMaterialEntry(*epsilon, T.Attribute).Mult(W, V);
  }
  else
  {
    mat_op.GetPermittivityReal(T.Attribute).Mult(W, V);
  }
  V *= scaling;
}

template <>
inline void BdrSurfaceFluxCoefficient<SurfaceFlux::MAGNETIC>::GetLocalFlux(
    mfem::ElementTransformation &T, mfem::Vector &V) const
{
  // Flux B.
  B->GetVectorValue(T, T.GetIntPoint(), V);
  V *= scaling;
}

template <>
inline void
BdrSurfaceFluxCoefficient<SurfaceFlux::POWER>::GetLocalFlux(mfem::ElementTransformation &T,
                                                            mfem::Vector &V) const
{
  // Flux E x H = E x μ⁻¹ B.
  const int sdim = T.GetSpaceDim();
  if (sdim == 2)
  {
    // In 2D, E is in-plane (2-component) and H = μ⁻¹_zz B is a scalar (out-of-plane).
    // Poynting vector S = E × (H_z ẑ) = H_z * (E_y, -E_x).
    double Hz = B->GetValue(T, T.GetIntPoint());
    Hz *= mat_op.GetInvPermeabilityZZ(T.Attribute);
    double E_data[2];
    mfem::Vector Ev(E_data, 2);
    E->GetVectorValue(T, T.GetIntPoint(), Ev);
    V.SetSize(2);
    V[0] = Ev[1] * Hz;
    V[1] = -Ev[0] * Hz;
  }
  else
  {
    double W1_data[3], W2_data[3];
    mfem::Vector W1(W1_data, sdim), W2(W2_data, sdim);
    B->GetVectorValue(T, T.GetIntPoint(), W1);
    mat_op.GetInvPermeability(T.Attribute).Mult(W1, W2);
    E->GetVectorValue(T, T.GetIntPoint(), W1);
    V.SetSize(W1.Size());
    linalg::Cross3(W1, W2, V);
  }
  V *= scaling;
}

// The sides of a boundary element at which an interface dielectric energy is evaluated,
// from the attributes of its attached elements, attr1 of FET.Elem1 and attr2 of FET.Elem2
// (0 when there is none): both sides for a generic interface, the vacuum sides for MA and
// SA, and the other (substrate) sides for MS, where a frequency-dependent material is not
// vacuum (MaterialOperator::IsVacuum). On a boundary which separates the fields on its two
// sides (sum_sides, such as a thin metal sheet), the energies of two evaluated sides add,
// except for SA, and otherwise the energy of their average field is evaluated. This is the
// convention of InterfaceDielectricCoefficient, the interface energy functional
// (SurfaceFunctional), and the interface energy matrices
// (SurfacePostOperator::GetInterfaceElectricFieldEnergyMatrices).
struct InterfaceDielectricSides
{
  // Evaluated sides, 1 for FET.Elem1 and 2 for FET.Elem2: first is 0 when neither side
  // qualifies, and second is 0 for a single side.
  int first = 0, second = 0;

  // Whether the energies of the two sides are summed, rather than evaluating the energy of
  // their average field.
  bool sum = false;
};

inline InterfaceDielectricSides GetInterfaceDielectricSides(InterfaceDielectric type,
                                                            const MaterialOperator &mat_op,
                                                            int attr1, int attr2,
                                                            bool sum_sides)
{
  InterfaceDielectricSides sides;
  if (type == InterfaceDielectric::DEFAULT)
  {
    sides.first = 1;
    sides.second = (attr2 > 0) ? 2 : 0;
  }
  else
  {
    const bool vacuum_side = (type != InterfaceDielectric::MS);
    const bool use1 = (mat_op.IsVacuum(attr1) == vacuum_side);
    const bool use2 = (attr2 > 0 && mat_op.IsVacuum(attr2) == vacuum_side);
    sides.first = use1 ? 1 : (use2 ? 2 : 0);
    sides.second = (use1 && use2) ? 2 : 0;
  }
  sides.sum = (sides.second > 0 && sum_sides && type != InterfaceDielectric::SA);
  return sides;
}

// Computes a single-valued α Eᵀ E on boundaries from E given as a vector grid function.
// Uses the neighbor element on a user specified side to compute a single-sided value for
// potentially discontinuous solutions for an interior boundary element. The four cases
// correspond to a generic interface vs. specializations for metal-air, metal-substrate,
// and substrate-air interfaces following:
//   J. Wenner et al., Surface loss simulations of superconducting coplanar waveguide
//     resonators, Appl. Phys. Lett. (2011).
enum class InterfaceDielectricComponent
{
  TOTAL,
  NORMAL,
  TANGENTIAL
};

template <InterfaceDielectric Type>
class InterfaceDielectricCoefficient : public mfem::Coefficient,
                                       public BdrGridFunctionCoefficient
{
private:
  const GridFunction &E;
  const GridFunction *D;
  const MaterialOperator &mat_op;
  const double t_i, epsilon_i;
  const InterfaceDielectricComponent component;
  // Substrate permittivity table for MS (layout of MaterialOperator::GetPermittivityReal(),
  // not owned), in place of Re{ε}: |ε(iω)| for a frequency-dependent substrate at the
  // frequency of the fields (see MetalSubstratePermittivity). nullptr for Re{ε}.
  const mfem::DenseTensor *epsilon_s;

  // Substrate permittivity of the element with the given attribute, for MS.
  auto GetSubstratePermittivity(int attr) const
  {
    return epsilon_s ? mat_op.GetMaterialEntry(*epsilon_s, attr)
                     : mat_op.GetPermittivityReal(attr);
  }

  // Boundary attributes of interior boundaries separating the fields on their two sides,
  // for which the energies of both (qualifying) sides are summed instead of evaluating the
  // energy of the average field (optional).
  const mfem::Array<int> *sum_sides_marker = nullptr;

  // The vector shapes shared with the coefficients of the other fields of a batched pass
  // (SetVectorShapeCache; not owned). nullptr: MFEM's evaluation.
  ElementVectorShapeCache *vector_shapes = nullptr;

  // The coefficient of the first field of a batched pass (SetGeometrySource; not owned): at
  // the sample it made last, this coefficient reads its neighbour transformations and
  // normal instead of making them again (functions of the mesh, the boundary element and
  // the point alone: the same values bit for bit). At another sample, or nullptr: its own.
  const InterfaceDielectricCoefficient *geometry_source = nullptr;
  bool source_geometry = false;  // Whether the current sample's geometry is the source's
  // The sample of this coefficient's own last Initialize, read by the coefficients whose
  // geometry source it is.
  int sample_element = -1;
  double sample_point[3] = {0.0, 0.0, 0.0}, sample_normal[3] = {0.0, 0.0, 0.0};
  bool sample_has_normal = false;

  bool MadeSample(int element, const double (&point)[3], bool with_normal) const
  {
    return !source_geometry && sample_element == element &&
           std::memcmp(sample_point, point, sizeof(sample_point)) == 0 &&
           (sample_has_normal || !with_normal);
  }

  const mfem::FaceElementTransformations &SampleFET() const
  {
    return source_geometry ? geometry_source->FET : FET;
  }
  // The evaluation sides at the boundary element of T (see GetInterfaceDielectricSides).
  InterfaceDielectricSides GetSides(const mfem::ElementTransformation &T) const
  {
    const auto &fet = SampleFET();
    const bool sum_sides = fet.Elem2 && sum_sides_marker &&
                           T.Attribute <= sum_sides_marker->Size() &&
                           (*sum_sides_marker)[T.Attribute - 1];
    return GetInterfaceDielectricSides(Type, mat_op, fet.Elem1->Attribute,
                                       fet.Elem2 ? fet.Elem2->Attribute : 0, sum_sides);
  }

  // Calls f(V, attr) for the real and then the imaginary part of the field at the
  // evaluation sides, with the attribute of the element it is evaluated on: for each of the
  // two sides when their energies are summed, and otherwise once for the field of the first
  // side, averaged with that of the second side if there is one (with the attribute of the
  // first side).
  template <typename F>
  void ForEachSideValue(const InterfaceDielectricSides &sides, int dim, F &&f) const
  {
    ForEachSideValue(sides, E, dim, std::forward<F>(f));
  }

  // The same for a field U on the mesh of E: E itself, or the recovered electric flux D for
  // the normal part (the recovered-flux evaluation of the surface-response product).
  template <typename F>
  void ForEachSideValue(const InterfaceDielectricSides &sides, const GridFunction &U,
                        int dim, F &&f) const
  {
    if (!sides.first)
    {
      return;  // Neither side qualifies: no contribution
    }
    double V_data[3], W_data[3];
    mfem::Vector V(V_data, dim), W(W_data, dim);
    auto GetSideValue = [this](const mfem::ParGridFunction &U, int side, mfem::Vector &V)
    {
      const auto &fet = SampleFET();
      auto &elem = (side == 1) ? *fet.Elem1 : *fet.Elem2;
      if (vector_shapes)
      {
        vector_shapes->GetVectorValue(U, elem, V);  // The same value bit for bit
      }
      else
      {
        U.GetVectorValue(elem, elem.GetIntPoint(), V);
      }
      return elem.Attribute;
    };
    if (sides.sum)
    {
      for (int side : {sides.first, sides.second})
      {
        int attr = GetSideValue(U.Real(), side, V);
        f(V, attr);
        if (U.HasImag())
        {
          attr = GetSideValue(U.Imag(), side, V);
          f(V, attr);
        }
      }
      return;
    }
    auto Average = [&](const mfem::ParGridFunction &U)
    {
      const int attr = GetSideValue(U, sides.first, V);
      if (sides.second)
      {
        // Double-sided, not a true boundary. Just average the solution from both sides.
        GetSideValue(U, sides.second, W);
        add(0.5, V, W, V);
      }
      f(V, attr);
    };
    Average(U.Real());
    if (U.HasImag())
    {
      Average(U.Imag());
    }
  }

  void Initialize(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip,
                  mfem::Vector *normal)
  {
    // Get neighboring elements and the normal vector, oriented to point into element 1.
    MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
                "Unexpected element type in InterfaceDielectricCoefficient!");
    const double point[3] = {ip.x, ip.y, ip.z};
    source_geometry = geometry_source &&
                      geometry_source->MadeSample(T.ElementNo, point, normal != nullptr);
    if (source_geometry)
    {
      if (normal)
      {
        std::copy(geometry_source->sample_normal,
                  geometry_source->sample_normal + normal->Size(), normal->begin());
      }
      return;
    }
    bool ori = GetBdrElementNeighborTransformations(T.ElementNo, ip);
    sample_element = T.ElementNo;
    std::memcpy(sample_point, point, sizeof(sample_point));
    sample_has_normal = (normal != nullptr);
    if (normal)
    {
      GetNormal(T, *normal, ori);
      std::copy(normal->begin(), normal->end(), sample_normal);
    }
  }

public:
  InterfaceDielectricCoefficient(
      const GridFunction &E, const MaterialOperator &mat_op, double t_i, double epsilon_i,
      const mfem::Array<int> *sum_sides_marker = nullptr, const GridFunction *D = nullptr,
      InterfaceDielectricComponent component = InterfaceDielectricComponent::TOTAL,
      const mfem::DenseTensor *epsilon_s = nullptr)
    : mfem::Coefficient(), BdrGridFunctionCoefficient(*E.ParFESpace()->GetParMesh()), E(E),
      D(D), mat_op(mat_op), t_i(t_i), epsilon_i(epsilon_i), component(component),
      epsilon_s(epsilon_s), sum_sides_marker(sum_sides_marker)
  {
    MFEM_ASSERT(!D || D->ParFESpace()->GetParMesh() == E.ParFESpace()->GetParMesh(),
                "Recovered electric flux must use the electric-field mesh!");
    MFEM_ASSERT(!D || D->HasImag() == E.HasImag(),
                "Recovered electric flux and electric field must have matching value "
                "types!");
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override;

  // Evaluate real field amplitudes scaled so that one half of their Euclidean inner
  // product is the interface energy density. Entry zero is the normal amplitude and the
  // remaining entries store tangential amplitudes. This supports batched response-matrix
  // Gram assembly without reevaluating a quadratic coefficient for every basis pair.
  void EvalEnergyField(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip,
                       mfem::Vector &field);

  // Evaluate the fields through the shapes of a cache shared by the coefficients of the N
  // fields of one batched pass at the same samples (the values are equal bit for bit to
  // MFEM's; nullptr restores MFEM's evaluation).
  void SetVectorShapeCache(ElementVectorShapeCache *cache) { vector_shapes = cache; }

  // Read the neighbour transformations and the normal of a sample from the coefficient of
  // another field on the same mesh when it made that sample last (the batched pass
  // evaluates its N coefficients at each sample in turn; the values are equal bit for bit;
  // nullptr restores this coefficient's own).
  void SetGeometrySource(const InterfaceDielectricCoefficient *source)
  {
    MFEM_VERIFY(!source ||
                    (source != this && !source->geometry_source && &source->mesh == &mesh),
                "A geometry source must be another coefficient on the same mesh with its "
                "own geometry!");
    geometry_source = source;
    source_geometry = false;
  }

  // Whether the energies of both sides are summed at a sample: a marked interior sheet face
  // whose two sides both qualify (vacuum for MA, non-vacuum for MS; any marked interior
  // face for DEFAULT; never for SA). EvalEnergyField refuses exactly these samples (one
  // amplitude vector cannot hold two sides, SD-401 (d)); the runs that use it refuse them
  // before the solve with this test (SurfacePostOperator::VerifyBatchedInterfaceResponse).
  bool IsSummedSample(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip);
};

template <>
inline double InterfaceDielectricCoefficient<InterfaceDielectric::DEFAULT>::Eval(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
{
  MFEM_VERIFY(component == InterfaceDielectricComponent::TOTAL,
              "Polarized interface energy is unavailable for a generic dielectric!");
  Initialize(T, ip, nullptr);
  double V2 = 0.0;
  ForEachSideValue(GetSides(T), T.GetSpaceDim(),
                   [&V2](const mfem::Vector &V, int) { V2 += V * V; });

  // No specific interface, use full field evaluation: 0.5 * t * ε * |E|² .
  return 0.5 * t_i * epsilon_i * V2;
}

template <>
inline double InterfaceDielectricCoefficient<InterfaceDielectric::MA>::Eval(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
{
  // Solution on the air (vacuum) side.
  double normal_data[3];
  mfem::Vector normal(normal_data, T.GetSpaceDim());
  Initialize(T, ip, &normal);
  // With a recovered flux D, its normal part in place of E_n.
  const auto sides = GetSides(T);
  // A GridFunction D lives on the continuous RT space (a broken space carries no grid
  // function, SD-605), whose normal trace is single-valued across the sheet: the per-side
  // reads would count one D_n twice instead of two sides once. Refused until the per-side D
  // of the broken recovery space exists (SD-407 (3)).
  MFEM_VERIFY(!D || !sides.sum, "A recovered electric flux on a two-sided interface sheet "
                                "is not supported yet!");
  double Vn2 = 0.0;
  ForEachSideValue(sides, D ? *D : E, T.GetSpaceDim(),
                   [&](const mfem::Vector &V, int)
                   {
                     const double Vn = V * normal;
                     Vn2 += Vn * Vn;
                   });

  // Metal-air interface: 0.5 * t / ε_MA * |E_n|² .
  if (component == InterfaceDielectricComponent::TANGENTIAL)
  {
    return 0.0;
  }
  return 0.5 * (t_i / epsilon_i) * Vn2;
}

template <>
inline double InterfaceDielectricCoefficient<InterfaceDielectric::MS>::Eval(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
{
  // Solution on the substrate side, with the permittivity of its element.
  double W_data[3], normal_data[3];
  mfem::Vector W(W_data, T.GetSpaceDim()), normal(normal_data, T.GetSpaceDim());
  Initialize(T, ip, &normal);
  // With a recovered flux D, its normal part in place of (ε_S E)_n.
  const auto sides = GetSides(T);
  // A GridFunction D lives on the continuous RT space (a broken space carries no grid
  // function, SD-605), whose normal trace is single-valued across the sheet: the per-side
  // reads would count one D_n twice instead of two sides once. Refused until the per-side D
  // of the broken recovery space exists (SD-407 (3)).
  MFEM_VERIFY(!D || !sides.sum, "A recovered electric flux on a two-sided interface sheet "
                                "is not supported yet!");
  double Vn2 = 0.0;
  ForEachSideValue(sides, D ? *D : E, T.GetSpaceDim(),
                   [&](const mfem::Vector &V, int attr)
                   {
                     if (D)
                     {
                       W = V;
                     }
                     else
                     {
                       GetSubstratePermittivity(attr).Mult(V, W);
                     }
                     const double Vn = W * normal;
                     Vn2 += Vn * Vn;
                   });

  // Metal-substrate interface: 0.5 * t / ε_MS * |(ε_S E)_n|² .
  if (component == InterfaceDielectricComponent::TANGENTIAL)
  {
    return 0.0;
  }
  return 0.5 * (t_i / epsilon_i) * Vn2;
}

template <>
inline double InterfaceDielectricCoefficient<InterfaceDielectric::SA>::Eval(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
{
  // Solution on the air (vacuum) side.
  double normal_data[3];
  mfem::Vector normal(normal_data, T.GetSpaceDim());
  Initialize(T, ip, &normal);
  // The tangential part from E; the normal part from the recovered flux D if given, else
  // from E.
  const auto sides = GetSides(T);
  double Vn2 = 0.0, Vt2 = 0.0;
  ForEachSideValue(sides, T.GetSpaceDim(),
                   [&](mfem::Vector &V, int)
                   {
                     const double Vn = V * normal;
                     V.Add(-Vn, normal);
                     if (!D)
                     {
                       Vn2 += Vn * Vn;
                     }
                     Vt2 += V * V;
                   });
  if (D)
  {
    ForEachSideValue(sides, *D, T.GetSpaceDim(),
                     [&](const mfem::Vector &V, int)
                     {
                       const double Vn = V * normal;
                       Vn2 += Vn * Vn;
                     });
  }

  // Substrate-air interface: 0.5 * t * (ε_SA * |E_t|² + 1 / ε_SA * |E_n|²) .
  const double normal_energy = 0.5 * t_i * Vn2 / epsilon_i;
  const double tangential_energy = 0.5 * t_i * epsilon_i * Vt2;
  if (component == InterfaceDielectricComponent::NORMAL)
  {
    return normal_energy;
  }
  if (component == InterfaceDielectricComponent::TANGENTIAL)
  {
    return tangential_energy;
  }
  return normal_energy + tangential_energy;
}

template <>
inline void InterfaceDielectricCoefficient<InterfaceDielectric::DEFAULT>::EvalEnergyField(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip, mfem::Vector &field)
{
  MFEM_VERIFY(!E.HasImag(), "Batched interface response matrices require real fields!");
  const int sdim = T.GetSpaceDim();
  field.SetSize(sdim + 1);
  field = 0.0;
  Initialize(T, ip, nullptr);
  const auto sides = GetSides(T);
  MFEM_VERIFY(!sides.sum,
              "Batched interface response fields cannot represent the summed energies "
              "of both sides of an interior sheet (boundary attribute "
                  << T.Attribute << ")!");
  const double scale = std::sqrt(t_i * epsilon_i);
  ForEachSideValue(sides, sdim,
                   [&](const mfem::Vector &V, int)
                   {
                     for (int d = 0; d < sdim; d++)
                     {
                       field[d + 1] = scale * V[d];
                     }
                   });
}

template <>
inline void InterfaceDielectricCoefficient<InterfaceDielectric::MA>::EvalEnergyField(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip, mfem::Vector &field)
{
  MFEM_VERIFY(!E.HasImag() && (!D || !D->HasImag()),
              "Batched interface response matrices require real fields!");
  const int sdim = T.GetSpaceDim();
  field.SetSize(sdim + 1);
  field = 0.0;
  double normal_data[3];
  mfem::Vector normal(normal_data, sdim);
  Initialize(T, ip, &normal);
  const auto sides = GetSides(T);
  MFEM_VERIFY(!sides.sum,
              "Batched interface response fields cannot represent the summed energies "
              "of both sides of an interior sheet (boundary attribute "
                  << T.Attribute << ")!");
  ForEachSideValue(sides, D ? *D : E, sdim, [&](const mfem::Vector &V, int)
                   { field[0] = std::sqrt(t_i / epsilon_i) * (V * normal); });
}

template <>
inline void InterfaceDielectricCoefficient<InterfaceDielectric::MS>::EvalEnergyField(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip, mfem::Vector &field)
{
  MFEM_VERIFY(!E.HasImag() && (!D || !D->HasImag()),
              "Batched interface response matrices require real fields!");
  const int sdim = T.GetSpaceDim();
  field.SetSize(sdim + 1);
  field = 0.0;
  double displacement_data[3], normal_data[3];
  mfem::Vector displacement(displacement_data, sdim), normal(normal_data, sdim);
  Initialize(T, ip, &normal);
  const auto sides = GetSides(T);
  MFEM_VERIFY(!sides.sum,
              "Batched interface response fields cannot represent the summed energies "
              "of both sides of an interior sheet (boundary attribute "
                  << T.Attribute << ")!");
  ForEachSideValue(sides, D ? *D : E, sdim,
                   [&](const mfem::Vector &V, int attr)
                   {
                     if (D)
                     {
                       displacement = V;
                     }
                     else
                     {
                       mat_op.GetPermittivityReal(attr).Mult(V, displacement);
                     }
                     field[0] = std::sqrt(t_i / epsilon_i) * (displacement * normal);
                   });
}

template <>
inline void InterfaceDielectricCoefficient<InterfaceDielectric::SA>::EvalEnergyField(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip, mfem::Vector &field)
{
  MFEM_VERIFY(!E.HasImag() && (!D || !D->HasImag()),
              "Batched interface response matrices require real fields!");
  const int sdim = T.GetSpaceDim();
  field.SetSize(sdim + 1);
  field = 0.0;
  double normal_data[3];
  mfem::Vector normal(normal_data, sdim);
  Initialize(T, ip, &normal);
  // The tangential amplitudes from E; the normal one from the recovered flux D if given.
  const auto sides = GetSides(T);
  const double tangential_scale = std::sqrt(t_i * epsilon_i);
  ForEachSideValue(sides, sdim,
                   [&](mfem::Vector &V, int)
                   {
                     const double normal_value = V * normal;
                     V.Add(-normal_value, normal);
                     field[0] = std::sqrt(t_i / epsilon_i) * normal_value;
                     for (int d = 0; d < sdim; d++)
                     {
                       field[d + 1] = tangential_scale * V[d];
                     }
                   });
  if (D)
  {
    ForEachSideValue(sides, *D, sdim, [&](const mfem::Vector &V, int)
                     { field[0] = std::sqrt(t_i / epsilon_i) * (V * normal); });
  }
}

template <>
inline bool InterfaceDielectricCoefficient<InterfaceDielectric::DEFAULT>::IsSummedSample(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
{
  Initialize(T, ip, nullptr);
  return GetSides(T).sum;
}

template <>
inline bool InterfaceDielectricCoefficient<InterfaceDielectric::MA>::IsSummedSample(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
{
  Initialize(T, ip, nullptr);
  return GetSides(T).sum;
}

template <>
inline bool InterfaceDielectricCoefficient<InterfaceDielectric::MS>::IsSummedSample(
    mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip)
{
  Initialize(T, ip, nullptr);
  return GetSides(T).sum;
}

template <>
inline bool InterfaceDielectricCoefficient<InterfaceDielectric::SA>::IsSummedSample(
    mfem::ElementTransformation &, const mfem::IntegrationPoint &)
{
  return false;
}

// Helper for EnergyDensityCoefficient.
enum class EnergyDensityType
{
  ELECTRIC,
  MAGNETIC
};

// Returns the local energy density evaluated as 1/2 Dᴴ E or 1/2 Hᴴ B for real-valued
// material coefficients. For internal boundary elements, the solution is averaged across
// the interface.
template <EnergyDensityType Type>
class EnergyDensityCoefficient : public mfem::Coefficient, public BdrGridFunctionCoefficient
{
private:
  const GridFunction &U;
  const MaterialOperator &mat_op;
  // ELECTRIC: permittivity table of the stored energy (layout of
  // MaterialOperator::GetPermittivityReal()), Re{ε} until SetStoredEnergyPermittivity.
  mfem::DenseTensor epsilon;
  double GetLocalEnergyDensity(mfem::ElementTransformation &T) const;

public:
  EnergyDensityCoefficient(const GridFunction &U, const MaterialOperator &mat_op,
                           double scaling = 1.0)
    : mfem::Coefficient(),
      BdrGridFunctionCoefficient(*U.ParFESpace()->GetParMesh(), scaling), U(U),
      mat_op(mat_op)
  {
    if constexpr (Type == EnergyDensityType::ELECTRIC)
    {
      epsilon = mat_op.GetPermittivityReal();
    }
  }

  // The electric energy density at the frequency of the fields uses the stored-energy
  // permittivity of each material (MaterialOperator::EvaluateStoredEnergyPermittivity).
  void SetStoredEnergyPermittivity(const mfem::DenseTensor &epsilon_w)
    requires(Type == EnergyDensityType::ELECTRIC)
  {
    MFEM_VERIFY(epsilon_w.SizeI() == epsilon.SizeI() &&
                    epsilon_w.SizeK() == epsilon.SizeK(),
                "Invalid stored-energy permittivity table for the energy density!");
    epsilon = epsilon_w;
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    if (T.ElementType == mfem::ElementTransformation::ELEMENT)
    {
      return GetLocalEnergyDensity(T);
    }
    else if (T.ElementType == mfem::ElementTransformation::BDR_ELEMENT)
    {
      // Get neighboring elements.
      GetBdrElementNeighborTransformations(T.ElementNo, ip);

      // For interior faces, compute the average value.
      if (FET.Elem2)
      {
        return 0.5 *
               (GetLocalEnergyDensity(*FET.Elem1) + GetLocalEnergyDensity(*FET.Elem2));
      }
      else
      {
        return GetLocalEnergyDensity(*FET.Elem1);
      }
    }
    MFEM_ABORT("Unsupported element type in EnergyDensityCoefficient!");
    return 0.0;
  }
};

template <>
inline double EnergyDensityCoefficient<EnergyDensityType::ELECTRIC>::GetLocalEnergyDensity(
    mfem::ElementTransformation &T) const
{
  // Only the real part of the permittivity contributes to the energy (imaginary part
  // cancels out in the inner product due to symmetry). A frequency-dependent material
  // uses the stored energy of its model, which includes that of the polarization.
  double V_data[3];
  mfem::Vector V(V_data, T.GetSpaceDim());
  const auto eps = mat_op.GetMaterialEntry(epsilon, T.Attribute);
  U.Real().GetVectorValue(T, T.GetIntPoint(), V);
  double dot = eps.InnerProduct(V, V);
  if (U.HasImag())
  {
    U.Imag().GetVectorValue(T, T.GetIntPoint(), V);
    dot += eps.InnerProduct(V, V);
  }
  return 0.5 * dot * scaling;
}

template <>
inline double EnergyDensityCoefficient<EnergyDensityType::MAGNETIC>::GetLocalEnergyDensity(
    mfem::ElementTransformation &T) const
{
  if (T.GetSpaceDim() == 2)
  {
    // In 2D, B is the scalar out-of-plane component Bz (L2). The magnetic energy density
    // is 1/2 μ⁻¹_zz |Bz|², matching the integrated domain energy.
    double Bz = U.Real().GetValue(T, T.GetIntPoint());
    double dot = Bz * Bz;
    if (U.HasImag())
    {
      Bz = U.Imag().GetValue(T, T.GetIntPoint());
      dot += Bz * Bz;
    }
    return 0.5 * mat_op.GetInvPermeabilityZZ(T.Attribute) * dot * scaling;
  }
  double V_data[3];
  mfem::Vector V(V_data, T.GetSpaceDim());
  U.Real().GetVectorValue(T, T.GetIntPoint(), V);
  double dot = mat_op.GetInvPermeability(T.Attribute).InnerProduct(V, V);
  if (U.HasImag())
  {
    U.Imag().GetVectorValue(T, T.GetIntPoint(), V);
    dot += mat_op.GetInvPermeability(T.Attribute).InnerProduct(V, V);
  }
  return 0.5 * dot * scaling;
}

// Compute the raw Poynting product Re{E x H⋆}; the owner supplies the time-average
// weight and unit conversion through scaling. For
// internal boundary elements, the solution is taken as the average.
class PoyntingVectorCoefficient : public mfem::VectorCoefficient,
                                  public BdrGridFunctionCoefficient
{
private:
  const GridFunction &E, &B;
  const MaterialOperator &mat_op;

  void GetLocalPower(mfem::ElementTransformation &T, mfem::Vector &V) const
  {
    const int sdim = T.GetSpaceDim();
    if (sdim == 2)
    {
      // In 2D, E is in-plane (2-component) and H = μ⁻¹_zz B is a scalar (out-of-plane).
      // Poynting vector S = Re{E × H⋆} with E × (H_z ẑ) = H_z * (E_y, -E_x).
      double Hz = B.Real().GetValue(T, T.GetIntPoint());
      Hz *= mat_op.GetInvPermeabilityZZ(T.Attribute);
      double E_data[2];
      mfem::Vector Ev(E_data, 2);
      E.Real().GetVectorValue(T, T.GetIntPoint(), Ev);
      V.SetSize(vdim);
      V[0] = Ev[1] * Hz;
      V[1] = -Ev[0] * Hz;
      if (E.HasImag())
      {
        double Hzi = B.Imag().GetValue(T, T.GetIntPoint());
        Hzi *= mat_op.GetInvPermeabilityZZ(T.Attribute);
        E.Imag().GetVectorValue(T, T.GetIntPoint(), Ev);
        V[0] += Ev[1] * Hzi;
        V[1] += -Ev[0] * Hzi;
      }
    }
    else
    {
      double W1_data[3], W2_data[3];
      mfem::Vector W1(W1_data, sdim), W2(W2_data, sdim);
      B.Real().GetVectorValue(T, T.GetIntPoint(), W1);
      mat_op.GetInvPermeability(T.Attribute).Mult(W1, W2);
      E.Real().GetVectorValue(T, T.GetIntPoint(), W1);
      V.SetSize(vdim);
      linalg::Cross3(W1, W2, V);
      if (E.HasImag())
      {
        B.Imag().GetVectorValue(T, T.GetIntPoint(), W1);
        mat_op.GetInvPermeability(T.Attribute).Mult(W1, W2);
        E.Imag().GetVectorValue(T, T.GetIntPoint(), W1);
        linalg::Cross3(W1, W2, V, true);
      }
    }
    V *= scaling;
  }

public:
  PoyntingVectorCoefficient(const GridFunction &E, const GridFunction &B,
                            const MaterialOperator &mat_op, double scaling = 1.0)
    : mfem::VectorCoefficient(E.VectorDim()),
      BdrGridFunctionCoefficient(*E.ParFESpace()->GetParMesh(), scaling), E(E), B(B),
      mat_op(mat_op)
  {
  }

  using mfem::VectorCoefficient::Eval;
  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    if (T.ElementType == mfem::ElementTransformation::ELEMENT)
    {
      GetLocalPower(T, V);
      return;
    }
    else if (T.ElementType == mfem::ElementTransformation::BDR_ELEMENT)
    {
      // Get neighboring elements.
      GetBdrElementNeighborTransformations(T.ElementNo, ip);

      // For interior faces, compute the value on the desired side.
      GetLocalPower(*FET.Elem1, V);
      if (FET.Elem2)
      {
        double W_data[3];
        mfem::Vector W(W_data, V.Size());
        GetLocalPower(*FET.Elem2, W);
        add(0.5, V, W, V);
      }
      return;
    }
    MFEM_ABORT("Unsupported element type in PoyntingVectorCoefficient!");
  }
};

// Returns the local vector field evaluated on a boundary element. For internal boundary
// elements the solution is the average.
class BdrFieldVectorCoefficient : public mfem::VectorCoefficient,
                                  public BdrGridFunctionCoefficient
{
private:
  const mfem::ParGridFunction &U;

public:
  BdrFieldVectorCoefficient(const mfem::ParGridFunction &U)
    : mfem::VectorCoefficient(U.VectorDim()),
      BdrGridFunctionCoefficient(*U.ParFESpace()->GetParMesh()), U(U)
  {
  }

  using mfem::VectorCoefficient::Eval;
  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    // Get neighboring elements.
    MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
                "Unexpected element type in BdrFieldVectorCoefficient!");
    GetBdrElementNeighborTransformations(T.ElementNo, ip);

    // For interior faces, compute the average.
    U.GetVectorValue(*FET.Elem1, FET.Elem1->GetIntPoint(), V);
    if (FET.Elem2)
    {
      double W_data[3];
      mfem::Vector W(W_data, V.Size());
      U.GetVectorValue(*FET.Elem2, FET.Elem2->GetIntPoint(), W);
      add(0.5, V, W, V);
    }
  }
};

// Returns the local scalar field evaluated on a boundary element. For internal boundary
// elements the solution is the average.
class BdrFieldCoefficient : public mfem::Coefficient, public BdrGridFunctionCoefficient
{
private:
  const mfem::ParGridFunction &U;

public:
  BdrFieldCoefficient(const mfem::ParGridFunction &U)
    : mfem::Coefficient(), BdrGridFunctionCoefficient(*U.ParFESpace()->GetParMesh()), U(U)
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    // Get neighboring elements.
    MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
                "Unexpected element type in BdrFieldCoefficient!");
    GetBdrElementNeighborTransformations(T.ElementNo, ip);

    // For interior faces, compute the average.
    if (FET.Elem2)
    {
      return 0.5 * (U.GetValue(*FET.Elem1, FET.Elem1->GetIntPoint()) +
                    U.GetValue(*FET.Elem2, FET.Elem2->GetIntPoint()));
    }
    else
    {
      return U.GetValue(*FET.Elem1, FET.Elem1->GetIntPoint());
    }
  }
};

//
// More helpful coefficient types. Wrapper coefficients allow additions of scalar and vector
// or matrix coefficients. Restricted coefficients only compute the coefficient if for the
// given list of attributes. Sum coefficients own a list of coefficients to add.
//

class VectorWrappedCoefficient : public mfem::VectorCoefficient
{
private:
  std::unique_ptr<mfem::Coefficient> coeff;

public:
  VectorWrappedCoefficient(int dim, std::unique_ptr<mfem::Coefficient> &&coeff)
    : mfem::VectorCoefficient(dim), coeff(std::move(coeff))
  {
  }

  using mfem::VectorCoefficient::Eval;
  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    V.SetSize(vdim);
    V = coeff->Eval(T, ip);
  }
};

class MatrixWrappedCoefficient : public mfem::MatrixCoefficient
{
private:
  std::unique_ptr<mfem::Coefficient> coeff;

public:
  MatrixWrappedCoefficient(int dim, std::unique_ptr<mfem::Coefficient> &&coeff)
    : mfem::MatrixCoefficient(dim), coeff(std::move(coeff))
  {
  }

  void Eval(mfem::DenseMatrix &K, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    K.Diag(coeff->Eval(T, ip), height);
  }
};

template <typename Coefficient>
class RestrictedCoefficient : public Coefficient
{
private:
  mfem::Array<int> attr_marker;

public:
  template <typename... T>
  RestrictedCoefficient(const mfem::Array<int> &attr_list, T &&...args)
    : Coefficient(std::forward<T>(args)...),
      attr_marker(mesh::AttrToMarker(attr_list.Size() ? attr_list.Max() : 0, attr_list))
  {
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    return (T.Attribute > attr_marker.Size() || !attr_marker[T.Attribute - 1])
               ? 0.0
               : Coefficient::Eval(T, ip);
  }
};

template <typename Coefficient>
class RestrictedVectorCoefficient : public Coefficient
{
private:
  mfem::Array<int> attr_marker;

public:
  template <typename... T>
  RestrictedVectorCoefficient(const mfem::Array<int> &attr_list, T &&...args)
    : Coefficient(std::forward<T>(args)...),
      attr_marker(mesh::AttrToMarker(attr_list.Size() ? attr_list.Max() : 0, attr_list))
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    // Before the attribute test, since MFEM gives every edge and face attribute 1.
    MFEM_VERIFY(
        T.ElementType != mfem::ElementTransformation::EDGE &&
            T.ElementType != mfem::ElementTransformation::FACE,
        "Boundary coefficients cannot be evaluated on the edges or faces of a mesh!");
    if (T.Attribute > attr_marker.Size() || !attr_marker[T.Attribute - 1])
    {
      V.SetSize(this->vdim);
      V = 0.0;
    }
    else
    {
      Coefficient::Eval(V, T, ip);
    }
  }
};

template <typename Coefficient>
class RestrictedMatrixCoefficient : public Coefficient
{
private:
  mfem::Array<int> attr_marker;

public:
  template <typename... T>
  RestrictedMatrixCoefficient(const mfem::Array<int> &attr_list, T &&...args)
    : Coefficient(std::forward<T>(args)...),
      attr_marker(mesh::AttrToMarker(attr_list.Size() ? attr_list.Max() : 0, attr_list))
  {
  }

  void Eval(mfem::DenseMatrix &K, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    if (T.Attribute > attr_marker.Size() || !attr_marker[T.Attribute - 1])
    {
      K.SetSize(this->height, this->width);
      K = 0.0;
    }
    else
    {
      Coefficient::Eval(K, T, ip);
    }
  }
};

class SumCoefficient : public mfem::Coefficient
{
private:
  std::vector<std::pair<std::unique_ptr<mfem::Coefficient>, double>> c;

public:
  SumCoefficient() : mfem::Coefficient() {}

  bool empty() const { return c.empty(); }

  void AddCoefficient(std::unique_ptr<mfem::Coefficient> &&coeff, double a = 1.0)
  {
    c.emplace_back(std::move(coeff), a);
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    double val = 0.0;
    for (auto &[coeff, a] : c)
    {
      val += a * coeff->Eval(T, ip);
    }
    return val;
  }
};

class SumVectorCoefficient : public mfem::VectorCoefficient
{
private:
  std::vector<std::pair<std::unique_ptr<mfem::VectorCoefficient>, double>> c;

public:
  SumVectorCoefficient(int d) : mfem::VectorCoefficient(d) {}

  bool empty() const { return c.empty(); }

  void AddCoefficient(std::unique_ptr<mfem::VectorCoefficient> &&coeff, double a = 1.0)
  {
    MFEM_VERIFY(coeff->GetVDim() == vdim,
                "Invalid VectorCoefficient dimensions for SumVectorCoefficient!");
    c.emplace_back(std::move(coeff), a);
  }

  void AddCoefficient(std::unique_ptr<mfem::Coefficient> &&coeff, double a = 1.0)
  {
    c.emplace_back(std::make_unique<VectorWrappedCoefficient>(vdim, std::move(coeff)), a);
  }

  using mfem::VectorCoefficient::Eval;
  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    double U_data[3];
    mfem::Vector U(U_data, vdim);
    V.SetSize(vdim);
    V = 0.0;
    for (auto &[coeff, a] : c)
    {
      coeff->Eval(U, T, ip);
      V.Add(a, U);
    }
  }
};

class SumMatrixCoefficient : public mfem::MatrixCoefficient
{
private:
  std::vector<std::pair<std::unique_ptr<mfem::MatrixCoefficient>, double>> c;

public:
  SumMatrixCoefficient(int d) : mfem::MatrixCoefficient(d) {}
  SumMatrixCoefficient(int h, int w) : mfem::MatrixCoefficient(h, w) {}

  bool empty() const { return c.empty(); }

  void AddCoefficient(std::unique_ptr<mfem::MatrixCoefficient> &&coeff, double a)
  {
    MFEM_VERIFY(coeff->GetHeight() == height && coeff->GetWidth() == width,
                "Invalid MatrixCoefficient dimensions for SumMatrixCoefficient!");
    c.emplace_back(std::move(coeff), a);
  }

  void AddCoefficient(std::unique_ptr<mfem::Coefficient> &&coeff, double a)
  {
    MFEM_VERIFY(width == height, "MatrixWrappedCoefficient can only be constructed for "
                                 "square MatrixCoefficient objects!");
    c.emplace_back(std::make_unique<MatrixWrappedCoefficient>(height, std::move(coeff)), a);
  }

  void Eval(mfem::DenseMatrix &K, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    double M_data[9];
    mfem::DenseMatrix M(M_data, height, width);
    K.SetSize(height, width);
    K = 0.0;
    for (auto &[coeff, a] : c)
    {
      coeff->Eval(M, T, ip);
      K.Add(a, M);
    }
  }
};

// Compute the in-plane B field of a waveguide mode propagating as exp(ikn z):
//   Bt = -(kn/ω)(ẑ × Et) + (1/(iω))(∇t Ez × ẑ)
// Evaluates the real or imaginary part at any point given grid functions for Et and Ez.
class ModeInPlaneBCoefficient : public mfem::VectorCoefficient
{
  const mfem::ParGridFunction &et_r, &et_i;
  const mfem::ParGridFunction &ez_r, &ez_i;
  double kn_r, kn_i, inv_omega;
  bool compute_real;

public:
  ModeInPlaneBCoefficient(const mfem::ParGridFunction &et_r,
                          const mfem::ParGridFunction &et_i,
                          const mfem::ParGridFunction &ez_r,
                          const mfem::ParGridFunction &ez_i, double kn_r, double kn_i,
                          double omega, bool compute_real)
    : mfem::VectorCoefficient(2), et_r(et_r), et_i(et_i), ez_r(ez_r), ez_i(ez_i),
      kn_r(kn_r), kn_i(kn_i), inv_omega(1.0 / omega), compute_real(compute_real)
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector etr(2), eti(2), grad_ezr(2), grad_ezi(2);
    et_r.GetVectorValue(T, ip, etr);
    et_i.GetVectorValue(T, ip, eti);
    ez_r.GetGradient(T, grad_ezr);
    ez_i.GetGradient(T, grad_ezi);

    // ẑ × (vx, vy) = (-vy, vx); ∇f × ẑ = (∂f/∂y, -∂f/∂x).
    V.SetSize(2);
    if (compute_real)
    {
      // Bt_r = -(kn_r/ω) ẑ × Et_r + (kn_i/ω) ẑ × Et_i + (1/ω) ∇(Ez_i) × ẑ
      V(0) = (kn_r * etr(1) - kn_i * eti(1) + grad_ezi(1)) * inv_omega;
      V(1) = (-kn_r * etr(0) + kn_i * eti(0) - grad_ezi(0)) * inv_omega;
    }
    else
    {
      // Bt_i = -(kn_r/ω) ẑ × Et_i - (kn_i/ω) ẑ × Et_r - (1/ω) ∇(Ez_r) × ẑ
      V(0) = (kn_r * eti(1) + kn_i * etr(1) - grad_ezr(1)) * inv_omega;
      V(1) = (-kn_r * eti(0) - kn_i * etr(0) + grad_ezr(0)) * inv_omega;
    }
  }
};

// Compute the in-plane H field of a waveguide mode, Ht = μ⁻¹ Bt, with the μ⁻¹ of the
// element (on a 2D mesh, the inverse of the in-plane block of μ, as in the mode solve).
class ModeInPlaneHCoefficient : public mfem::VectorCoefficient
{
  ModeInPlaneBCoefficient bt;
  const MaterialOperator &mat_op;

public:
  ModeInPlaneHCoefficient(const MaterialOperator &mat_op, const mfem::ParGridFunction &et_r,
                          const mfem::ParGridFunction &et_i,
                          const mfem::ParGridFunction &ez_r,
                          const mfem::ParGridFunction &ez_i, double kn_r, double kn_i,
                          double omega, bool compute_real)
    : mfem::VectorCoefficient(2),
      bt(et_r, et_i, ez_r, ez_i, kn_r, kn_i, omega, compute_real), mat_op(mat_op)
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    double B_data[2];
    mfem::Vector B(B_data, 2);
    bt.Eval(B, T, ip);
    V.SetSize(2);
    mat_op.GetInvPermeability(T.Attribute).Mult(B, V);
  }
};

}  // namespace palace

#endif  // PALACE_FEM_COEFFICIENT_HPP
