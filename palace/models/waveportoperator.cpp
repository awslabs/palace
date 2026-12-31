// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "waveportoperator.hpp"
#include <algorithm>
#include <limits>
#include <numbers>
#include <tuple>
#include <fmt/ranges.h>
#include "fem/bilinearform.hpp"
#include "fem/coefficient.hpp"
#include "fem/integrator.hpp"
#include "fem/output_functionals.hpp"
#include "linalg/amg.hpp"
#include "linalg/ams.hpp"
#include "linalg/arpack.hpp"
#include "linalg/blockprecond.hpp"
#include "linalg/gmg.hpp"
#include "linalg/hypre.hpp"
#include "linalg/iterative.hpp"
#include "linalg/lowrank.hpp"
#include "linalg/mumps.hpp"
#include "linalg/rap.hpp"
#include "linalg/slepc.hpp"
#include "linalg/solver.hpp"
#include "linalg/strumpack.hpp"
#include "linalg/superlu.hpp"
#include "models/materialoperator.hpp"
#include "models/modeoperatorassembly.hpp"
#include "models/surfaceterms.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/timer.hpp"

namespace palace
{

using namespace std::complex_literals;

namespace
{

// The reduced wave-port model is only used with a basis of at most this factor times √N
// vectors, for N port unknowns: at the limit, a reduced solve, dominated by the O(n³) dense
// eigenvalue problem on the basis of n vectors, costs a fraction of an exact solve of the
// sparse cross-section problem, roughly O(N^{3/2}): from about 1/15 to 1/2 for the wave
// ports of the regression cases and the lossy microstrip of issue 1109, at their
// eigenvalue tolerances.
constexpr double WAVEPORT_REDUCED_BASIS_LIMIT_FACTOR = 2.0;

// Rank-k, complex-symmetric wave-port operator K = Σ_k g_k s_k s_kᵀ. Unlike the Hermitian
// Floquet DtN (v vᴴ), the outer product is unconjugated (s sᵀ), which preserves the Maxwell
// system operator's complex-symmetry and hence S-parameter reciprocity. Used to add the
// modal correction W_full − W_scalar to the sparse local boundary mass: per port a
// +g·s_full s_fullᵀ term (full modal n×H, incl. ∇ₜEₙ) and a −g·s_scalar s_scalarᵀ term
// (scalar-admittance n×H, matching the local mass). On the port's own mode the sum
// reproduces the full modal n×H; for a TEM mode (E_n≈0) s_full=s_scalar so the correction
// vanishes and the baseline is recovered exactly. s_k lives on the ND true-dof space with
// essential dofs eliminated; g_k = −iω / R_k with R_k the unconjugated modal reaction ∫_Γ
// (n×H_k)·E_k. With a Floquet wave vector, s_kᵀ is replaced by its partner w_kᵀ, see
// WavePortOperator::ModalCorrectionTerm.
class WavePortModalCorrection : public ComplexOperator
{
private:
  LowRankComplexUpdate<false> update;

public:
  // The term vectors are copied, so they need not outlive the operator. Term k belongs to
  // port block[k].
  WavePortModalCorrection(MPI_Comm comm, int n, const std::vector<const ComplexVector *> &s,
                          const std::vector<std::complex<double>> &g,
                          const std::vector<int> &block, const std::vector<int> &partner)
    : ComplexOperator(n), update(comm, n, s, g, block, partner)
  {
  }

  void Mult(const ComplexVector &x, ComplexVector &y) const override
  {
    y = 0.0;
    AddMult(x, y, 1.0);
  }

  void AddMult(const ComplexVector &x, ComplexVector &y,
               const std::complex<double> a) const override
  {
    // Unconjugated contraction y += a Σ_k g_k s_k (w_kᵀx), complex-symmetric with w_k = s_k
    // for the terms without a partner.
    update.AddMult(x, y, a);
  }
};

}  // namespace

namespace
{

// Essential true DoFs of a port finite element space for the given boundary attribute
// marker. The interior boundary edges added to the port submesh by
// mesh::AddSubMeshInternalBoundaryElements (where an uncracked PEC sheet crosses the port,
// for example) are boundary elements of the submesh but not of its nonconforming mesh, so
// MFEM does not mark the master edge on the unrefined side of such an edge refined on one
// side only, which has no boundary element. A true DoF is essential if an essential L-DoF
// depends on it through the prolongation, which includes these masters (on any rank).
void GetEssentialTrueDofs(const mfem::ParFiniteElementSpace &fespace,
                          const mfem::Array<int> &dbc_marker,
                          mfem::Array<int> &dbc_tdof_list)
{
  if (!fespace.Nonconforming())
  {
    fespace.GetEssentialTrueDofs(dbc_marker, dbc_tdof_list);
    return;
  }
  mfem::Array<int> ess_ldofs, ess_tdofs(fespace.GetTrueVSize());
  fespace.GetEssentialVDofs(dbc_marker, ess_ldofs);
  fespace.Dof_TrueDof_Matrix()->BooleanMultTranspose(1, ess_ldofs.HostRead(), 0,
                                                     ess_tdofs.HostWrite());
  mfem::FiniteElementSpace::MarkerToList(ess_tdofs, dbc_tdof_list);
}

void GetEssentialTrueDofs(mfem::ParFiniteElementSpace &port_nd_fespace,
                          mfem::ParFiniteElementSpace &port_h1_fespace,
                          const mfem::Array<int> &dbc_attr,
                          mfem::Array<int> &port_nd_dbc_tdof_list,
                          mfem::Array<int> &port_h1_dbc_tdof_list)
{
  const auto &port_mesh = *port_nd_fespace.GetParMesh();

  // Parent and extracted-surface master/slave relations differ on NC meshes, so
  // transferring a parent boundary marker can constrain interior port DoFs. Extract the
  // essential DoFs directly from the remapped port boundary instead.
  const int max_bdr_attr =
      std::max(mesh::GetMaxBdrAttribute(port_mesh), dbc_attr.Size() ? dbc_attr.Max() : 0);
  mfem::Array<int> dbc_marker;
  mesh::AttrToMarker(max_bdr_attr, dbc_attr, dbc_marker);
  GetEssentialTrueDofs(port_nd_fespace, dbc_marker, port_nd_dbc_tdof_list);
  GetEssentialTrueDofs(port_h1_fespace, dbc_marker, port_h1_dbc_tdof_list);
}

std::complex<double> Normalize(const GridFunction &S0t, GridFunction &E0t,
                               GridFunction &E0n, mfem::LinearForm &sr,
                               mfem::LinearForm &si)
{
  // Normalize grid functions to unit power overlap, |∫ (E x H⋆) ⋅ n dS| = 1, over the port
  // surface (+n is the outward mesh normal), and a chosen phase and polarization direction.
  // This is the basis mode of the port: the physical incident wave carrying unit
  // time-averaged power is sqrt(2) times this mode (see
  // WavePortOperator::AddExcitationBdrCoefficients and WavePortData::GetSParameter). The
  // phase is chosen so that the unconjugated reaction (E x H) ⋅ n, under which the modes of
  // a reciprocal cross-section are orthogonal also when they are lossy, is real and
  // positive: it is then unity for a lossless propagating mode, and close to unity for a
  // lossy mode, whose complex power has a phase. The n x H coefficients are updated
  // implicitly as they only store references to the Et, En grid functions. We choose a
  // (rather arbitrary) sign constraint to at least make results for the same port
  // consistent between frequencies/meshes.

  // |E x H⋆| ⋅ n = |E ⋅ (-n x H⋆)| and (E x H) ⋅ n = -E ⋅ (n x H): with the power P = -sᴴe
  // and the reaction R = sᵀe, scale such that |scale|² |P| = 1 and scale² R < 0. This also
  // updates the n x H coefficients depending on Et, En. Update linear forms for
  // postprocessing too.
  std::complex<double> dot[3] = {
      {sr * S0t.Real(), si * S0t.Real()},
      {-(sr * E0t.Real()) - (si * E0t.Imag()), -(sr * E0t.Imag()) + (si * E0t.Real())},
      {(sr * E0t.Real()) - (si * E0t.Imag()), (sr * E0t.Imag()) + (si * E0t.Real())}};
  Mpi::GlobalSum(3, dot, S0t.ParFESpace()->GetComm());
  MFEM_VERIFY(std::abs(dot[1]) > 0.0,
              "Wave port mode with zero power cannot be normalized!");
  std::complex<double> scale = 1.0 / std::sqrt(std::abs(dot[1]));
  if (std::abs(dot[2]) > 0.0)
  {
    scale *= std::sqrt(-std::abs(dot[2]) / dot[2]);
  }
  if ((scale * dot[0]).real() < 0.0)
  {
    scale = -scale;
  }
  ComplexVector::AXPBY(scale, E0t.Real(), E0t.Imag(), 0.0, E0t.Real(), E0t.Imag());
  ComplexVector::AXPBY(scale, E0n.Real(), E0n.Imag(), 0.0, E0n.Real(), E0n.Imag());
  ComplexVector::AXPBY(scale, sr, si, 0.0, sr, si);

  // This parallel communication is not required since wave port boundaries are true one-
  // sided boundaries.
  // E0t.Real().ExchangeFaceNbrData();  // Ready for parallel comm on shared faces for n x H
  // E0t.Imag().ExchangeFaceNbrData();  // coefficients evaluation
  // E0n.Real().ExchangeFaceNbrData();
  // E0n.Imag().ExchangeFaceNbrData();
  return scale;
}

// Helper for BdrSubmeshEVectorCoefficient and BdrSubmeshHVectorCoefficient.
enum class ValueType
{
  REAL,
  IMAG
};

// Return as a vector coefficient the boundary mode electric field.
template <ValueType Type>
class BdrSubmeshEVectorCoefficient : public mfem::VectorCoefficient
{
private:
  const GridFunction &Et, &En;
  const mfem::ParSubMesh &submesh;
  const std::unordered_map<int, int> &submesh_parent_elems;
  mfem::IsoparametricTransformation T_loc;
  const double scaling;

public:
  BdrSubmeshEVectorCoefficient(const GridFunction &Et, const GridFunction &En,
                               const mfem::ParSubMesh &submesh,
                               const std::unordered_map<int, int> &submesh_parent_elems,
                               double scaling = 1.0)
    : mfem::VectorCoefficient(Et.Real().VectorDim()), Et(Et), En(En), submesh(submesh),
      submesh_parent_elems(submesh_parent_elems), scaling(scaling)
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    // Always do the GridFunction evaluation in the submesh.
    mfem::ElementTransformation *T_submesh = nullptr;
    if (T.mesh == submesh.GetParent())
    {
      MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
                  "BdrSubmeshEVectorCoefficient requires ElementType::BDR_ELEMENT when not "
                  "used on a SubMesh!");
      auto it = submesh_parent_elems.find(T.ElementNo);
      if (it == submesh_parent_elems.end())
      {
        // Just return zero for a parent boundary element not in the submesh.
        V.SetSize(vdim);
        V = 0.0;
        return;
      }
      else
      {
        submesh.GetElementTransformation(it->second, &T_loc);
        T_loc.SetIntPoint(&ip);
        T_submesh = &T_loc;
      }
    }
    else if (T.mesh == &submesh)
    {
      MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::ELEMENT,
                  "BdrSubmeshEVectorCoefficient requires ElementType::ELEMENT when used on "
                  "a SubMesh!");
      T_submesh = &T;
    }
    else
    {
      MFEM_ABORT("Invalid mesh for BdrSubmeshEVectorCoefficient!");
    }

    // Compute Eₜ + n ⋅ Eₙ . The normal returned by GetNormal points out of the
    // computational domain, so we reverse it (direction of propagation is into the domain).
    double normal_data[3];
    mfem::Vector normal(normal_data, vdim);
    BdrGridFunctionCoefficient::GetNormal(*T_submesh, normal);
    if constexpr (Type == ValueType::REAL)
    {
      Et.Real().GetVectorValue(*T_submesh, ip, V);
      auto Vn = En.Real().GetValue(*T_submesh, ip);
      V.Add(-Vn, normal);
    }
    else
    {
      Et.Imag().GetVectorValue(*T_submesh, ip, V);
      auto Vn = En.Imag().GetValue(*T_submesh, ip);
      V.Add(-Vn, normal);
    }
    V *= scaling;
  }
};

// Computes boundary mode n x H, where +n is the outward mesh normal: n x H =
// -1/(iωμ) (ik_n Eₜ + ∇ₜ Eₙ), using the tangential and normal electric field component grid
// functions evaluated on the (single-sided) boundary element. With IncludeGradient=false
// the ∇ₜEₙ longitudinal-gradient term is dropped, leaving the scalar-admittance part
// -1/(iωμ) ik_n Eₜ only, which matches the sparse local boundary mass i·k_n·M_{μ⁻¹} stamped
// on the LHS, and is used to form the modal correction W_full − W_scalar. Multiplied by
// the given wave, if any (FloquetPhase).
template <ValueType Type, bool IncludeGradient = true>
class BdrSubmeshHVectorCoefficient : public mfem::VectorCoefficient
{
private:
  const GridFunction &Et, &En;
  const MaterialOperator &mat_op;
  const mfem::ParSubMesh &submesh;
  const std::unordered_map<int, int> &submesh_parent_elems;
  mfem::IsoparametricTransformation T_loc;
  std::complex<double> kn;
  std::complex<double> omega;
  const FloquetPhase::Wave wave;

public:
  BdrSubmeshHVectorCoefficient(const GridFunction &Et, const GridFunction &En,
                               const MaterialOperator &mat_op,
                               const mfem::ParSubMesh &submesh,
                               const std::unordered_map<int, int> &submesh_parent_elems,
                               std::complex<double> kn, std::complex<double> omega,
                               const FloquetPhase::Wave &wave = {})
    : mfem::VectorCoefficient(Et.Real().VectorDim()), Et(Et), En(En), mat_op(mat_op),
      submesh(submesh), submesh_parent_elems(submesh_parent_elems), kn(kn), omega(omega),
      wave(wave)
  {
  }

  void Eval(mfem::Vector &V, mfem::ElementTransformation &T,
            const mfem::IntegrationPoint &ip) override
  {
    // Always do the GridFunction evaluation in the submesh.
    mfem::ElementTransformation *T_submesh = nullptr;
    if (T.mesh == submesh.GetParent())
    {
      MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
                  "BdrSubmeshHVectorCoefficient requires ElementType::BDR_ELEMENT when not "
                  "used on a SubMesh!");
      auto it = submesh_parent_elems.find(T.ElementNo);
      if (it == submesh_parent_elems.end())
      {
        // Just return zero for a parent boundary element not in the submesh.
        V.SetSize(vdim);
        V = 0.0;
        return;
      }
      else
      {
        submesh.GetElementTransformation(it->second, &T_loc);
        T_loc.SetIntPoint(&ip);
        T_submesh = &T_loc;
      }
    }
    else if (T.mesh == &submesh)
    {
      MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::ELEMENT,
                  "BdrSubmeshHVectorCoefficient requires ElementType::ELEMENT when used on "
                  "a SubMesh!");
      T_submesh = &T;
    }
    else
    {
      MFEM_ABORT("Invalid mesh for BdrSubmeshHVectorCoefficient!");
    }

    // Get the attribute in the neighboring domain element of the parent mesh.
    int attr = [&T, this]()
    {
      int i = -1, o, iel1, iel2;
      if (T.mesh == submesh.GetParent())
      {
        MFEM_ASSERT(
            T.ElementType == mfem::ElementTransformation::BDR_ELEMENT,
            "BdrSubmeshHVectorCoefficient requires ElementType::BDR_ELEMENT when not "
            "used on a SubMesh!");
        T.mesh->GetBdrElementFace(T.ElementNo, &i, &o);
      }
      else if (T.mesh == &submesh)
      {
        MFEM_ASSERT(T.ElementType == mfem::ElementTransformation::ELEMENT,
                    "BdrSubmeshHVectorCoefficient requires ElementType::ELEMENT when used "
                    "on a SubMesh!");
        submesh.GetParent()->GetBdrElementFace(submesh.GetParentElementIDMap()[T.ElementNo],
                                               &i, &o);
      }
      else
      {
        MFEM_ABORT("Invalid mesh for BdrSubmeshHVectorCoefficient!");
      }
      submesh.GetParent()->GetFaceElements(i, &iel1, &iel2);
      return submesh.GetParent()->GetAttribute(iel1);
    }();

    // Compute U = -1/i (ik_n Eₜ + ∇ₜ Eₙ) = -kₙEₜ + i∇ₜEₙ (t-gradient in boundary element).
    // The ∇ₜEₙ term is omitted when IncludeGradient=false (scalar-admittance-only n×H). kₙ
    // is the full (complex) propagation constant of the mode, matching the i·kₙ·M boundary
    // mass of the port: for a lossy port mode it carries the line attenuation, which the
    // mode must carry for the port to be matched. ω may be complex (eigenmode nonlinear
    // solve), so carry both parts of U: with Eₜ = Etr + i·Eti, -kₙEₜ =
    // -(kr·Etr - ki·Eti) - i·(kr·Eti + ki·Etr), and i∇ₜEₙ = -∇ₜEni + i·∇ₜEnr.
    const double kr = kn.real(), ki = kn.imag();
    double Etr_data[3], Eti_data[3];
    mfem::Vector Etr(Etr_data, vdim), Eti(Eti_data, vdim);
    Et.Real().GetVectorValue(*T_submesh, ip, Etr);
    Et.Imag().GetVectorValue(*T_submesh, ip, Eti);
    double Ure_data[3], Uim_data[3];
    mfem::Vector Ure(Ure_data, vdim), Uim(Uim_data, vdim);
    for (int d = 0; d < vdim; d++)
    {
      Ure[d] = -(kr * Etr[d] - ki * Eti[d]);
      Uim[d] = -(kr * Eti[d] + ki * Etr[d]);
    }
    if constexpr (IncludeGradient)
    {
      double dU_data[3];
      mfem::Vector dU(dU_data, vdim);
      En.Imag().GetGradient(*T_submesh, dU);
      Ure -= dU;
      En.Real().GetGradient(*T_submesh, dU);
      Uim += dU;
    }

    // Scale by 1/(ωμ) with μ (real) evaluated in the neighboring element: n×H = n×(μ⁻¹B)
    // has the inverse permeability of the cross-section rotated by 90 degrees about its
    // normal, ν = [n×]ᵀ μ⁻¹ [n×] (mode_assembly::GetTransverseInvPermeability), as the mode
    // eigenproblem. With complex 1/ω = a + i·b the real/imag parts of n×H =
    // (1/ω)·ν·(Ure + i·Uim) couple:
    //   Re = a·νUre - b·νUim,  Im = a·νUim + b·νUre.
    // Note U uses the scalar kₙ from the cross-section EVP; for a μ tensor that couples
    // the normal axis to the plane of the port this reconstruction is approximate.
    double normal_data[3], MUre_data[3], MUim_data[3];
    mfem::Vector normal(normal_data, vdim), MUre(MUre_data, vdim), MUim(MUim_data, vdim);
    BdrGridFunctionCoefficient::GetNormal(*T_submesh, normal);
    const auto nu = mode_assembly::GetTransverseInvPermeability(
        mat_op.GetInvPermeability(attr), &normal);
    nu.Mult(Ure, MUre);
    nu.Mult(Uim, MUim);
    const std::complex<double> inv_omega = wave.Eval(*T_submesh, ip) / omega;
    const double a = inv_omega.real(), b = inv_omega.imag();
    V.SetSize(vdim);
    if constexpr (Type == ValueType::REAL)
    {
      for (int d = 0; d < vdim; d++)
      {
        V[d] = a * MUre[d] - b * MUim[d];
      }
    }
    else
    {
      for (int d = 0; d < vdim; d++)
      {
        V[d] = a * MUim[d] + b * MUre[d];
      }
    }
  }
};

// Assemble the port-space mode forms s = ∫_Γ φ·(n×H_mode) for the full modal n×H (with the
// ∇ₜEₙ longitudinal-gradient term) and the scalar-admittance n×H (−kₙEₜ only), real and
// imaginary parts, in a single sweep over the port submesh elements. Equivalent to
// assembling four LinearForms with VectorFEDomainLFIntegrator and
// BdrSubmeshHVectorCoefficient<REAL/IMAG, true/false> at complex kₙ and real ω, but
// evaluates the mode field, transformation, and shape functions once per quadrature point
// instead of once per form (the per-call overhead of the generic grid function evaluation
// dominates the per-frequency wave port refresh on GPU builds). The mode is multiplied by
// the given wave, if any (FloquetPhase).
void AssembleModeForms(const GridFunction &Et, const GridFunction &En,
                       const MaterialOperator &mat_op, const mfem::ParSubMesh &submesh,
                       std::complex<double> kn, double omega, mfem::LinearForm &sr,
                       mfem::LinearForm &si, mfem::LinearForm &sr_scalar,
                       mfem::LinearForm &si_scalar, const FloquetPhase::Wave &wave = {})
{
  const mfem::ParFiniteElementSpace &nd_fes = *Et.Real().ParFESpace();
  const mfem::ParFiniteElementSpace &h1_fes = *En.Real().ParFESpace();
  MFEM_VERIFY(sr.FESpace() == &nd_fes && si.FESpace() == &nd_fes &&
                  sr_scalar.FESpace() == &nd_fes && si_scalar.FESpace() == &nd_fes,
              "Mismatch in finite element spaces for wave port mode form assembly!");
  const mfem::Mesh &parent = *submesh.GetParent();
  const auto &parent_elem_ids = submesh.GetParentElementIDMap();
  const int sdim = parent.SpaceDimension();
  const double inv_omega = 1.0 / omega;

  mfem::LinearForm *forms[4] = {&sr, &si, &sr_scalar, &si_scalar};
  for (auto *lf : forms)
  {
    lf->UseDevice(false);
    *lf = 0.0;
  }
  const auto *Etr_data = Et.Real().HostRead();
  const auto *Eti_data = Et.Imag().HostRead();
  const auto *Enr_data = En.Real().HostRead();
  const auto *Eni_data = En.Imag().HostRead();

  mfem::Array<int> vdofs, h1_dofs;
  mfem::DofTransformation doftrans, h1_doftrans;
  mfem::DenseMatrix vshape, vshape_phys, dshape;
  mfem::Vector elvect[4], loc_tr, loc_ti, loc_nr, loc_ni, gh, f_hat;
  double Etr_data_loc[3], Eti_data_loc[3], dUr_data[3], dUi_data[3], U_data[4][3],
      MU_data[4][3];
  mfem::Vector Etr(Etr_data_loc, sdim), Eti(Eti_data_loc, sdim), dUr(dUr_data, sdim),
      dUi(dUi_data, sdim);
  mfem::Vector U[4] = {
      {U_data[0], sdim}, {U_data[1], sdim}, {U_data[2], sdim}, {U_data[3], sdim}};
  mfem::Vector MU[4] = {
      {MU_data[0], sdim}, {MU_data[1], sdim}, {MU_data[2], sdim}, {MU_data[3], sdim}};
  auto gather = [](const double *data, const mfem::Array<int> &dofs, mfem::Vector &loc)
  {
    loc.SetSize(dofs.Size());
    for (int i = 0; i < dofs.Size(); i++)
    {
      const int dof = dofs[i];
      loc[i] = (dof >= 0) ? data[dof] : -data[-dof - 1];
    }
  };

  for (int e = 0; e < nd_fes.GetNE(); e++)
  {
    const mfem::FiniteElement &fe = *nd_fes.GetFE(e);
    const mfem::FiniteElement &h1_fe = *h1_fes.GetFE(e);
    mfem::ElementTransformation &T = *nd_fes.GetElementTransformation(e);
    nd_fes.GetElementVDofs(e, vdofs, doftrans);
    h1_fes.GetElementVDofs(e, h1_dofs, h1_doftrans);
    const int dof = fe.GetDof(), dim = fe.GetDim(), h1_dof = h1_fe.GetDof();
    const int q_order = fem::DefaultIntegrationOrder::Get(T);
    const mfem::IntegrationRule &ir = mfem::IntRules.Get(fe.GetGeomType(), q_order);

    // Mode field element dofs (same primal transformation as GridFunction::GetVectorValue
    // and GridFunction::GetGradient), and the permeability of the neighboring parent domain
    // element, rotated about the normal of the port element (as in
    // BdrSubmeshHVectorCoefficient).
    gather(Etr_data, vdofs, loc_tr);
    gather(Eti_data, vdofs, loc_ti);
    doftrans.InvTransformPrimal(loc_tr);
    doftrans.InvTransformPrimal(loc_ti);
    gather(Enr_data, h1_dofs, loc_nr);
    gather(Eni_data, h1_dofs, loc_ni);
    h1_doftrans.InvTransformPrimal(loc_nr);
    h1_doftrans.InvTransformPrimal(loc_ni);
    int face, o, iel1, iel2;
    parent.GetBdrElementFace(parent_elem_ids[e], &face, &o);
    parent.GetFaceElements(face, &iel1, &iel2);
    T.SetIntPoint(&mfem::Geometries.GetCenter(fe.GetGeomType()));
    mfem::Vector normal(sdim);
    BdrGridFunctionCoefficient::GetNormal(T, normal);
    const auto nu = mode_assembly::GetTransverseInvPermeability(
        mat_op.GetInvPermeability(parent.GetAttribute(iel1)), &normal);

    vshape.SetSize(dof, dim);
    vshape_phys.SetSize(dof, sdim);
    dshape.SetSize(h1_dof, dim);
    gh.SetSize(dim);
    f_hat.SetSize(dim);
    for (auto &v : elvect)
    {
      v.SetSize(dof);
      v = 0.0;
    }
    for (int i = 0; i < ir.GetNPoints(); i++)
    {
      const mfem::IntegrationPoint &ip = ir.IntPoint(i);
      T.SetIntPoint(&ip);

      // Eₜ = Etr + i·Eti and ∇ₜEₙ in physical coordinates.
      fe.CalcVShape(T, vshape_phys);
      vshape_phys.MultTranspose(loc_tr, Etr);
      vshape_phys.MultTranspose(loc_ti, Eti);
      h1_fe.CalcDShape(ip, dshape);
      dshape.MultTranspose(loc_nr, gh);
      T.InverseJacobian().MultTranspose(gh, dUr);
      dshape.MultTranspose(loc_ni, gh);
      T.InverseJacobian().MultTranspose(gh, dUi);

      // U = -kₙEₜ + i∇ₜEₙ (full) and U = -kₙEₜ (scalar-admittance), then n×H = νU/ω.
      // With Eₜ = Etr + i·Eti, -kₙEₜ = -(kr·Etr - ki·Eti) - i·(kr·Eti + ki·Etr).
      for (int d = 0; d < sdim; d++)
      {
        U[2][d] = -(kn.real() * Etr[d] - kn.imag() * Eti[d]);
        U[3][d] = -(kn.real() * Eti[d] + kn.imag() * Etr[d]);
        U[0][d] = U[2][d] - dUi[d];
        U[1][d] = U[3][d] + dUr[d];
      }
      if (wave)
      {
        const auto phase = wave.Eval(T, ip);
        for (int d = 0; d < sdim; d++)
        {
          for (int k : {0, 2})
          {
            const auto u = phase * std::complex<double>(U[k][d], U[k + 1][d]);
            U[k][d] = u.real();
            U[k + 1][d] = u.imag();
          }
        }
      }
      fe.CalcVShape(ip, vshape);
      const double w = ip.weight * T.Weight();
      for (int k = 0; k < 4; k++)
      {
        nu.Mult(U[k], MU[k]);
        MU[k] *= inv_omega;
        T.InverseJacobian().Mult(MU[k], f_hat);
        f_hat *= w;
        vshape.AddMult(f_hat, elvect[k]);
      }
    }
    for (int k = 0; k < 4; k++)
    {
      doftrans.TransformDual(elvect[k]);
      forms[k]->AddElementVector(vdofs, elvect[k]);
    }
  }
  for (auto *lf : forms)
  {
    lf->UseDevice(true);
  }
}

// The term of the second-order absorbing boundary condition along the local edge `edge` of
// a port face, which the absorbing face beyond the port gives the port boundary condition:
// adds scale ∫ (t·w)(φ·t) dl to elvect_r + i elvect_i for the basis functions φ of fe on
// the face with the transformation T, where w = ∇ₜEₙ + ikₙEₜ is evaluated from the mode on
// the submesh element with the transformation T_sub, of the same reference coordinates,
// and t = n_p × n_a for the outward normal n_p of the port and the outward normal n_a of
// the face at the edge, in its plane. For the outgoing mode, (t·w) is the normal component
// n_a·∇×E of its curl on the absorbing face, and t the tangent of the boundary of that face
// beyond the port. The term is quadratic in t, so n_p may have either sign: that of the
// orientation of the face.
void AddPortEdgeFormElement(const mfem::FiniteElement &fe, mfem::ElementTransformation &T,
                            mfem::ElementTransformation &T_sub, const GridFunction &Et,
                            const GridFunction &En, int edge, std::complex<double> kn,
                            std::complex<double> scale, mfem::Vector &elvect_r,
                            mfem::Vector &elvect_i)
{
  const int geom = fe.GetGeomType(), sdim = T.GetSpaceDim(), dof = fe.GetDof();
  MFEM_VERIFY(geom == mfem::Geometry::TRIANGLE || geom == mfem::Geometry::SQUARE,
              "Unexpected geometry of a wave port element!");
  const int *ev = (geom == mfem::Geometry::TRIANGLE)
                      ? mfem::Geometry::Constants<mfem::Geometry::TRIANGLE>::Edges[edge]
                      : mfem::Geometry::Constants<mfem::Geometry::SQUARE>::Edges[edge];
  const mfem::IntegrationRule &verts = *mfem::Geometries.GetVertices(geom);
  const mfem::IntegrationPoint &P0 = verts.IntPoint(ev[0]), &P1 = verts.IntPoint(ev[1]);
  mfem::Vector xc(sdim), x(sdim), dxdt(sdim), n_p(sdim), n_a(sdim), t(sdim), Etr(sdim),
      Eti(sdim), gnr(sdim), gni(sdim);
  T.SetIntPoint(&mfem::Geometries.GetCenter(geom));
  T.Transform(mfem::Geometries.GetCenter(geom), xc);
  mfem::DenseMatrix vshape(dof, sdim);
  const auto &ir = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 2 * fe.GetOrder() + 2);
  for (int q = 0; q < ir.GetNPoints(); q++)
  {
    const double s = ir.IntPoint(q).x;
    mfem::IntegrationPoint ip;
    ip.Set2(P0.x + s * (P1.x - P0.x), P0.y + s * (P1.y - P0.y));
    T.SetIntPoint(&ip);
    const auto &J = T.Jacobian();
    for (int d = 0; d < sdim; d++)
    {
      dxdt(d) = J(d, 0) * (P1.x - P0.x) + J(d, 1) * (P1.y - P0.y);
    }
    const double dl = dxdt.Norml2();
    mfem::CalcOrtho(J, n_p);
    n_p /= n_p.Norml2();
    T.Transform(ip, x);
    // n_a = τ × n_p, outward from the face at the edge.
    n_a(0) = dxdt(1) * n_p(2) - dxdt(2) * n_p(1);
    n_a(1) = dxdt(2) * n_p(0) - dxdt(0) * n_p(2);
    n_a(2) = dxdt(0) * n_p(1) - dxdt(1) * n_p(0);
    n_a /= n_a.Norml2();
    x -= xc;
    if (n_a * x < 0.0)
    {
      n_a *= -1.0;
    }
    t(0) = n_p(1) * n_a(2) - n_p(2) * n_a(1);
    t(1) = n_p(2) * n_a(0) - n_p(0) * n_a(2);
    t(2) = n_p(0) * n_a(1) - n_p(1) * n_a(0);
    fe.CalcVShape(T, vshape);
    T_sub.SetIntPoint(&ip);
    Et.Real().GetVectorValue(T_sub, ip, Etr);
    Et.Imag().GetVectorValue(T_sub, ip, Eti);
    En.Real().GetGradient(T_sub, gnr);
    En.Imag().GetGradient(T_sub, gni);
    // t·w with w = ∇ₜEₙ + ikₙEₜ, ikₙEₜ = -(kr·Eti + ki·Etr) + i (kr·Etr - ki·Eti).
    const std::complex<double> tw((t * gnr) - kn.real() * (t * Eti) - kn.imag() * (t * Etr),
                                  (t * gni) + kn.real() * (t * Etr) -
                                      kn.imag() * (t * Eti));
    const std::complex<double> val = scale * tw * (ir.IntPoint(q).weight * dl);
    for (int i = 0; i < dof; i++)
    {
      double vt = 0.0;
      for (int d = 0; d < sdim; d++)
      {
        vt += vshape(i, d) * t(d);
      }
      elvect_r(i) += val.real() * vt;
      elvect_i(i) += val.imag() * vt;
    }
  }
}

// The scale of the term of the second-order absorbing boundary condition along the edges of
// a port next to a material, coeff/(2ω² r) (see WavePortData::GetModeEdgeIntegrator), with
// the dispersive scale r of FarfieldBoundaryOperator::GetDispersiveScale.
std::complex<double> FarfieldEdgeScale(const MaterialOperator &mat_op,
                                       const WavePortData::FarfieldEdges &data,
                                       std::complex<double> omega)
{
  std::complex<double> r = 1.0;
  if (data.material >= 0)
  {
    const auto m = static_cast<std::size_t>(data.material);
    auto eps = mat_op.EvaluateFrequencyDependentWavePermittivity(
                   m, std::complex<double>(0.0, 1.0) * omega) /
               mat_op.GetFrequencyDependentPermittivityHighFrequency(m);
    if (eps.imag() == 0.0)
    {
      eps.imag(-0.0);
    }
    r = std::sqrt(eps);
  }
  return data.coeff / (2.0 * omega * omega * r);
}

// The term of AddPortEdgeFormElement as a boundary integrator of the parent ND space, over
// the faces of a port, of the real or the imaginary part.
class PortEdgeLFIntegrator : public mfem::LinearFormIntegrator
{
private:
  const GridFunction &Et, &En;
  const MaterialOperator &mat_op;
  const mfem::ParSubMesh &submesh;
  const std::unordered_map<int, int> &submesh_parent_elems;
  const std::unordered_map<int, WavePortData::FarfieldEdges> &farfield_edges;
  std::complex<double> kn, omega, scale;
  bool imag;
  mfem::IsoparametricTransformation T_loc;
  mfem::Vector elvect_r, elvect_i;

public:
  PortEdgeLFIntegrator(const GridFunction &Et, const GridFunction &En,
                       const MaterialOperator &mat_op, const mfem::ParSubMesh &submesh,
                       const std::unordered_map<int, int> &submesh_parent_elems,
                       const std::unordered_map<int, WavePortData::FarfieldEdges> &edges,
                       std::complex<double> kn, std::complex<double> omega, bool imag)
    : Et(Et), En(En), mat_op(mat_op), submesh(submesh),
      submesh_parent_elems(submesh_parent_elems), farfield_edges(edges), kn(kn),
      omega(omega), scale(1.0), imag(imag)
  {
  }

  void SetScale(std::complex<double> s) { scale = s; }

  void AssembleRHSElementVect(const mfem::FiniteElement &fe, mfem::ElementTransformation &T,
                              mfem::Vector &elvect) override
  {
    elvect.SetSize(fe.GetDof());
    elvect = 0.0;
    const auto it = submesh_parent_elems.find(T.ElementNo);
    if (it == submesh_parent_elems.end())
    {
      return;
    }
    const auto jt = farfield_edges.find(it->second);
    if (jt == farfield_edges.end())
    {
      return;
    }
    submesh.GetElementTransformation(it->second, &T_loc);
    elvect_r.SetSize(fe.GetDof());
    elvect_i.SetSize(fe.GetDof());
    elvect_r = 0.0;
    elvect_i = 0.0;
    const auto edge_scale = scale * FarfieldEdgeScale(mat_op, jt->second, omega);
    for (const int edge : jt->second.edges)
    {
      AddPortEdgeFormElement(fe, T, T_loc, Et, En, edge, kn, edge_scale, elvect_r,
                             elvect_i);
    }
    elvect = imag ? elvect_i : elvect_r;
  }
};

// Distribute a back-transformed mode true-dof vector e = [Eₜ (nd); Eₙ (h1)] into the
// submesh grid functions Et, En (parallel scatter). Mirrors the field distribution in
// WavePortData::Initialize.
void DistributeModeField(ComplexVector &e, int nd_size, int h1_size, GridFunction &Et,
                         GridFunction &En)
{
  e.Real().Read();  // Ensure memory is allocated on device before aliasing
  e.Imag().Read();
  Vector etr(e.Real(), 0, nd_size), eti(e.Imag(), 0, nd_size);
  Vector enr(e.Real(), nd_size, h1_size), eni(e.Imag(), nd_size, h1_size);
  etr.UseDevice(true);
  eti.UseDevice(true);
  enr.UseDevice(true);
  eni.UseDevice(true);
  Et.Real().SetFromTrueDofs(etr);
  Et.Imag().SetFromTrueDofs(eti);
  En.Real().SetFromTrueDofs(enr);
  En.Imag().SetFromTrueDofs(eni);
}

// Unconjugated modal reaction R = sᵀe = ∫_Γ (n×H)·Eₜ for the mode field in (Et, En) at
// (kn, omega), where s is the modal n×H (full n×H with IncludeGradient=true, scalar-
// admittance n×H with false). Global sum over comm. Mirrors the reaction assembly in
// WavePortData::Initialize but for arbitrary complex kn/omega and no normalization.
template <bool IncludeGradient>
std::complex<double>
AssembleReaction(const GridFunction &Et, const GridFunction &En,
                 const MaterialOperator &mat_op, const mfem::ParSubMesh &submesh,
                 const std::unordered_map<int, int> &submesh_parent_elems,
                 std::complex<double> kn, std::complex<double> omega,
                 mfem::ParFiniteElementSpace &fes, MPI_Comm comm)
{
  BdrSubmeshHVectorCoefficient<ValueType::REAL, IncludeGradient> nxHr(
      Et, En, mat_op, submesh, submesh_parent_elems, kn, omega);
  BdrSubmeshHVectorCoefficient<ValueType::IMAG, IncludeGradient> nxHi(
      Et, En, mat_op, submesh, submesh_parent_elems, kn, omega);
  mfem::LinearForm sr(&fes), si(&fes);
  sr.AddDomainIntegrator(new VectorFEDomainLFIntegrator(nxHr));
  si.AddDomainIntegrator(new VectorFEDomainLFIntegrator(nxHi));
  for (auto *lf : {&sr, &si})
  {
    lf->UseFastAssembly(false);
    lf->UseDevice(false);
    lf->Assemble();
    lf->UseDevice(true);
  }
  std::complex<double> R = {sr * Et.Real() - si * Et.Imag(),
                            sr * Et.Imag() + si * Et.Real()};
  Mpi::GlobalSum(1, &R, comm);
  return R;
}

// Restricted modal n×H coefficient, with or without the ∇ₜEₙ gradient term.
template <ValueType Type>
std::unique_ptr<mfem::VectorCoefficient>
MakeModeHCoefficient(bool include_gradient, const mfem::Array<int> &attr_list,
                     const GridFunction &Et, const GridFunction &En,
                     const MaterialOperator &mat_op, const mfem::ParSubMesh &port_submesh,
                     const std::unordered_map<int, int> &submesh_parent_elems,
                     std::complex<double> kn, std::complex<double> omega,
                     const FloquetPhase::Wave &wave = {})
{
  if (include_gradient)
  {
    return std::make_unique<
        RestrictedVectorCoefficient<BdrSubmeshHVectorCoefficient<Type, true>>>(
        attr_list, Et, En, mat_op, port_submesh, submesh_parent_elems, kn, omega, wave);
  }
  return std::make_unique<
      RestrictedVectorCoefficient<BdrSubmeshHVectorCoefficient<Type, false>>>(
      attr_list, Et, En, mat_op, port_submesh, submesh_parent_elems, kn, omega, wave);
}

}  // namespace

WavePortData::WavePortData(const config::WavePortData &data,
                           const config::BoundaryData &boundaries,
                           const config::DomainData &domains, ProblemType problem_type,
                           const config::LinearSolverData &linear, const Units &units,
                           const MaterialOperator &mat_op,
                           mfem::ParFiniteElementSpace &nd_fespace,
                           mfem::ParFiniteElementSpace &h1_fespace,
                           const mfem::Array<int> &dbc_attr)
  : mat_op(mat_op), excitation(data.excitation), active(data.active),
    include_in_synthesis(data.include_in_synthesis), port_linear(linear),
    port_eig_tol(data.eig_tol)
{
  port_linear.max_it = data.ksp_max_its;
  port_linear.tol = data.ksp_tol;
  if (data.complex_coarse_solve)
  {
    // An explicit per-port choice takes precedence over an inherited real-valued
    // preconditioner approximation, which would otherwise silently discard it.
    port_linear.complex_coarse_solve = *data.complex_coarse_solve;
    port_linear.pc_mat_real = false;
  }
  mode_idx = data.mode_idx;
  d_offset = data.d_offset;
  kn0 = 0.0;
  omega0 = 0.0;

  // Construct the SubMesh.
  MFEM_VERIFY(!data.attributes.empty(), "Wave port boundary found with no attributes!");
  const auto &mesh = *nd_fespace.GetParMesh();
  attr_list.Append(data.attributes.data(), data.attributes.size());
  attr_marker = mesh::AttrToMarker(
      mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0, attr_list);
  auto port_submesh_ptr = std::make_unique<mfem::ParSubMesh>(
      mfem::ParSubMesh::CreateFromBoundary(mesh, attr_list));

  // Add internal boundary elements for edges where the port face intersects other boundary
  // faces (see config::BoundaryData::GetCrossSectionEdgeAttributes).
  // ParSubMesh::CreateFromBoundary only creates boundary elements at the geometric boundary
  // of the selected face region, but internal intersections need boundary elements for the
  // 2D eigenvalue problem BCs.
  mesh::AddSubMeshInternalBoundaryElements(*port_submesh_ptr, attr_list,
                                           boundaries.GetCrossSectionEdgeAttributes());

  port_mesh = std::make_unique<Mesh>(std::move(port_submesh_ptr));
  port_normal = mesh::GetSurfaceNormal(*port_mesh);

  port_nd_fec = std::make_unique<mfem::ND_FECollection>(nd_fespace.GetMaxElementOrder(),
                                                        port_mesh->Dimension());
  port_h1_fec = std::make_unique<mfem::H1_FECollection>(h1_fespace.GetMaxElementOrder(),
                                                        port_mesh->Dimension());
  port_nd_fespace = std::make_unique<FiniteElementSpace>(*port_mesh, port_nd_fec.get());
  port_h1_fespace = std::make_unique<FiniteElementSpace>(*port_mesh, port_h1_fec.get());

  GridFunction E0t(nd_fespace);
  port_E0t = std::make_unique<GridFunction>(*port_nd_fespace, true);
  port_E0n = std::make_unique<GridFunction>(*port_h1_fespace, true);
  port_E = std::make_unique<GridFunction>(*port_nd_fespace, true);

  port_nd_transfer = std::make_unique<mfem::ParTransferMap>(
      mfem::ParSubMesh::CreateTransferMap(E0t.Real(), port_E0t->Real()));

  // Remap submesh attributes so that domain elements get the adjacent volume element
  // attribute (matching material definitions) and boundary edges get the adjacent boundary
  // face attribute (matching BC definitions). This must happen AFTER CreateTransferMap
  // (which depends on the original parent-child attribute relationship). Then rebuild the
  // CEED attribute maps from the remapped submesh.
  {
    auto &port_submesh = static_cast<mfem::ParSubMesh &>(port_mesh->Get());
    mesh::RemapSubMeshAttributes(port_submesh);
    mesh::RemapSubMeshBdrAttributes(port_submesh, attr_list);
  }
  port_mesh->RebuildCeedAttributes();

  // Construct submesh-specific MaterialOperator (uses remapped submesh for CEED attribute
  // mapping) and boundary condition operators. The surface operators are constructed with
  // the parent 3D mesh for bdr_attributes validation (modifying a ParSubMesh's
  // bdr_attributes corrupts MFEM internal state), but use port_mat_op for CEED boundary
  // attribute lookups which correctly reference the remapped submesh.
  port_mat_op = std::make_unique<MaterialOperator>(domains.materials, boundaries.periodic,
                                                   problem_type, *port_mesh);
  // The port elements carry the attributes of the neighboring domain elements.
  WarnTiltedPermeability(
      domains.materials, port_normal, &port_mesh->Get(), port_mesh->GetComm(),
      fmt::format("the wave port with attributes {}", fmt::join(attr_list, ", ")));
  // The absorbing boundaries of the mode solve leave out the essential attributes of the
  // port (PEC, WavePortPEC, and the other ports), where the mode vanishes: WavePortPEC
  // overrides an absorbing boundary of the 3D model for the port, and the second-order
  // terms of such edges, which elimination would zero, would only make B depend on ω.
  config::BoundaryData port_boundaries = boundaries;
  std::erase_if(port_boundaries.farfield.attributes,
                [&](int attr) { return dbc_attr.Find(attr) >= 0; });
  port_surface_terms = std::make_unique<SurfaceTerms>(port_boundaries, problem_type, units,
                                                      *port_mat_op, mesh);
  if (port_boundaries.farfield.order > 1)
  {
    const auto &farfield_attrs = port_boundaries.farfield.attributes;
    const auto &port_pmesh = port_mesh->Get();
    for (int be = 0; be < port_pmesh.GetNBE() && !second_order_farfield_edges; be++)
    {
      second_order_farfield_edges =
          std::ranges::find(farfield_attrs, port_pmesh.GetBdrAttribute(be)) !=
          farfield_attrs.end();
    }
    Mpi::GlobalOr(1, &second_order_farfield_edges, port_mesh->GetComm());
  }

  // Construct mapping from parent (boundary) element indices to submesh (domain)
  // elements.
  {
    const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
    const mfem::Array<int> &parent_elems = port_submesh.GetParentElementIDMap();
    for (int i = 0; i < parent_elems.Size(); i++)
    {
      submesh_parent_elems[parent_elems[i]] = i;
    }
  }

  // The edges of the port on second-order absorbing boundaries (see FarfieldEdges), from
  // the boundary elements of the submesh, which carry the attributes of the neighboring
  // boundary faces of the parent mesh, and the material of the port elements, which carry
  // the attributes of the neighboring domain elements.
  if (second_order_farfield_edges)
  {
    const auto &port_submesh = port_mesh->Get();
    const auto &farfield_attrs = port_boundaries.farfield.attributes;
    for (int be = 0; be < port_submesh.GetNBE(); be++)
    {
      if (std::ranges::find(farfield_attrs, port_submesh.GetBdrAttribute(be)) ==
          farfield_attrs.end())
      {
        continue;
      }
      int e, info;
      port_submesh.GetBdrElementAdjacentElement(be, e, info);
      auto &data = farfield_edges[e];
      data.edges.push_back(info / 64);
      if (data.edges.size() > 1)
      {
        continue;
      }
      // The coefficient μ⁻¹c of the material, as for the absorbing boundaries
      // (FarfieldBoundaryOperator).
      const int attr = port_submesh.GetAttribute(e);
      data.coeff = mat_op.GetInvPermeability(attr)(0, 0) * mat_op.GetLightSpeed(attr)(0, 0);
      data.material = mat_op.GetFrequencyDependentPermittivityModelMaterial(attr);
    }
  }

  // Extract Dirichlet BC true dofs for the port FE spaces.
  {
    mfem::Array<int> port_nd_dbc_tdof_list, port_h1_dbc_tdof_list;
    GetEssentialTrueDofs(*port_E0t->Real().ParFESpace(), *port_E0n->Real().ParFESpace(),
                         dbc_attr, port_nd_dbc_tdof_list, port_h1_dbc_tdof_list);
    int nd_tdof_offset = port_nd_fespace->GetTrueVSize();
    port_dbc_tdof_list.Reserve(port_nd_dbc_tdof_list.Size() + port_h1_dbc_tdof_list.Size());
    for (auto tdof : port_nd_dbc_tdof_list)
    {
      port_dbc_tdof_list.Append(tdof);
    }
    for (auto tdof : port_h1_dbc_tdof_list)
    {
      port_dbc_tdof_list.Append(tdof + nd_tdof_offset);
    }
  }

  // Create vector for the eigenmode solution.
  e0.SetSize(port_nd_fespace->GetTrueVSize() + port_h1_fespace->GetTrueVSize());
  e0.UseDevice(true);

  // Set the shift-and-invert target at the given effective index, or above the bulk
  // propagation constants of materials present on this port. For anisotropic media the
  // electric and magnetic polarizations can sample different material axes, so max(mu_r *
  // epsilon_r) is not a safe bound; use max(mu_r) * max(epsilon_r) instead. The bound does
  // not hold for the slow-wave modes of superconducting lines (kinetic inductance), so the
  // modes are sought on both sides of the shift (LARGEST_MAGNITUDE).
  has_target = (data.target > 0.0);
  n_target_sq =
      has_target ? data.target * data.target : port_mat_op->GetMaxMuEpsilon() * 1.1;

  // Configure a communicator for the processes which own true dofs of this port. A process
  // with port elements can own none (#1317), and ARPACK needs unknowns on every process.
  MPI_Comm comm = nd_fespace.GetComm();
  int color = (port_nd_fespace->GetTrueVSize() + port_h1_fespace->GetTrueVSize() > 0)
                  ? 0
                  : MPI_UNDEFINED;
  MPI_Comm_split(comm, color, Mpi::Rank(comm), &port_comm);
  MFEM_VERIFY((color == 0 && port_comm != MPI_COMM_NULL) ||
                  (color == MPI_UNDEFINED && port_comm == MPI_COMM_NULL),
              "Unexpected error splitting communicator for wave port boundaries!");
  port_root = (color == MPI_UNDEFINED) ? Mpi::Size(comm) : Mpi::Rank(comm);
  Mpi::GlobalMin(1, &port_root, comm);
  MFEM_VERIFY(port_root < Mpi::Size(comm), "No root process found for port!");

  // Configure the boundary mode solver. Matrix assembly is MPI-collective on the FE space
  // communicator (all processes), so the config + construction must happen on all
  // processes. The solver_comm (port_comm) restricts solver setup to port processes only.
  {
    mode_solver = std::make_unique<ModeEigenSolver>(
        *port_mat_op, &port_normal, *port_surface_terms, *port_nd_fespace, *port_h1_fespace,
        port_dbc_tdof_list, mode_idx, data.max_size, port_eig_tol,
        EigenvalueSolver::WhichType::LARGEST_MAGNITUDE, port_linear, data.eigen_solver,
        data.verbose, port_comm);
  }

  // Configure port mode sign convention: 1ᵀ Re{-n x H} >= 0 on the "upper-right quadrant"
  // of the wave port boundary, in order to deal with symmetry effectively. The user can
  // override this convention by providing a VoltagePath; see the post-Normalize step in
  // Initialize() which flips the mode sign such that ∫ E · dl > 0 along the path.
  {
    Vector bbmin, bbmax;
    mesh::GetAxisAlignedBoundingBox(*port_mesh, bbmin, bbmax);
    const int dim = port_mesh->SpaceDimension();

    double la = 0.0, lb = 0.0;
    int da = -1, db = -1;
    for (int d = 0; d < dim; d++)
    {
      double diff = bbmax(d) - bbmin(d);
      if (diff > la)
      {
        lb = la;
        la = diff;
        db = da;
        da = d;
      }
      else if (diff > lb)
      {
        lb = diff;
        db = d;
      }
    }
    MFEM_VERIFY(da >= 0 && db >= 0 && da != db,
                "Unexpected wave port geometry for normalization!");
    double ca = 0.5 * (bbmax[da] + bbmin[da]), cb = 0.5 * (bbmax[db] + bbmin[db]);

    auto TDirection = [da, db, ca, cb, dim](const Vector &x, Vector &f)
    {
      MFEM_ASSERT(x.Size() == dim,
                  "Invalid dimension mismatch for wave port mode normalization!");
      f.SetSize(dim);
      if (x[da] >= ca && x[db] >= cb)
      {
        f = 1.0;
      }
      else
      {
        f = 0.0;
      }
    };
    mfem::VectorFunctionCoefficient tfunc(dim, TDirection);
    port_S0t = std::make_unique<GridFunction>(*port_nd_fespace);
    port_S0t->Real().ProjectCoefficient(tfunc);
  }

  // Store voltage path coordinates if provided.
  // Coordinates are already nondimensionalized in IoData::NondimensionalizeInputs.
  if (data.voltage_path.size() >= 2)
  {
    has_voltage_coords = true;
    std::vector<mfem::Vector> voltage_path;
    for (const auto &pt : data.voltage_path)
    {
      mfem::Vector p(pt.size());
      for (int d = 0; d < static_cast<int>(pt.size()); d++)
      {
        p(d) = pt[d];
      }
      voltage_path.push_back(std::move(p));
    }
    SetUpExcitationVoltagePath(voltage_path);
  }

  // Store polarity attributes [high, low]. The config parser enforces that this is
  // mutually exclusive with VoltagePath, and zero means "not set".
  polarity_attributes = data.polarity_attributes;
}

WavePortData::~WavePortData()
{
  // Free the solver before the communicator on which it is based.
  mode_solver.reset();
  if (port_comm != MPI_COMM_NULL)
  {
    MPI_Comm_free(&port_comm);
  }
}

void WavePortData::SetSynthesisEigTol(double eig_tol, double ksp_tol)
{
  mode_solver->SetSynthesisTol(eig_tol, ksp_tol);
  // Invalidate both the cached real-ω solve (omega0 == 0 initially, physical ω > 0) and the
  // complex mode cache so the next solve re-runs the cross-section EVP at the new
  // tolerance instead of reusing a result computed at the old one.
  omega0 = -1.0;
  mode_cache.converged = false;
}

void WavePortData::SetUpExcitationVoltagePath(const std::vector<mfem::Vector> &voltage_path)
{
  auto &port_submesh = static_cast<mfem::ParSubMesh &>(port_mesh->Get());
  MFEM_VERIFY(port_submesh.Dimension() == 2 && port_submesh.SpaceDimension() == 3,
              "Wave port VoltagePath requires a two-dimensional surface in 3D!");
  for (const auto &point : voltage_path)
  {
    MFEM_VERIFY(point.Size() == 3,
                "Wave port VoltagePath points must be three-dimensional!");
  }

  // Use one physical point on the port to define its plane. All ranks need identical path
  // coordinates, so broadcast it from the first rank that owns the port. Projecting the
  // configured path onto this plane matches the previous flattened representation without
  // introducing a second mesh or finite element space.
  mfem::Vector plane_point(3);
  plane_point = 0.0;
  if (Mpi::Rank(port_submesh.GetComm()) == port_root)
  {
    MFEM_VERIFY(port_submesh.GetNE() > 0, "Wave port root has no local surface elements!");
    auto *transformation = port_submesh.GetElementTransformation(0);
    const auto &center = mfem::Geometries.GetCenter(transformation->GetGeometryType());
    transformation->Transform(center, plane_point);
  }
  Mpi::Broadcast(3, plane_point.HostReadWrite(), port_root, port_submesh.GetComm());

  std::vector<mfem::Vector> projected_path;
  projected_path.reserve(voltage_path.size());
  for (const auto &point : voltage_path)
  {
    mfem::Vector projected(point);
    mfem::Vector offset(point);
    offset -= plane_point;
    projected.Add(-(offset * port_normal), port_normal);
    projected_path.push_back(std::move(projected));
  }

  // Split the path at the port submesh element boundaries and integrate each piece with a
  // Gauss rule exact for the field on affine elements, so the voltage is the exact line
  // integral of the discrete field regardless of the local mesh size.
  voltage_integrator = std::make_unique<fem::LineIntegrator>(
      port_submesh, projected_path, false, port_nd_fespace->Get().GetMaxElementOrder());
  const double rel_uncovered =
      voltage_integrator->GetUncoveredLength() / voltage_integrator->GetPathLength();
  MFEM_VERIFY(rel_uncovered < 1.0 - 1.0e-12,
              "Wave port VoltagePath does not intersect the port surface!");
  if (rel_uncovered > 1.0e-9)
  {
    Mpi::Warning(port_submesh.GetComm(),
                 "{:.3e}% of the wave port VoltagePath length lies outside the port "
                 "surface mesh and does not contribute to the port voltage!\n",
                 100.0 * rel_uncovered);
  }
}

void WavePortData::UpdateFailure()
{
  if (const auto *ksp = mode_solver->GetLinearSolver())
  {
    failure = ksp->TakeFailure();
  }
  Mpi::Broadcast(2, failure.data(), port_root, port_mesh->GetComm());
}

double WavePortData::ModeShift(std::complex<double> omega) const
{
  // A dispersive material on the port exceeds its high-frequency permittivity below its
  // resonances, so the default bound on k_n²/ω² is taken at ω. At a complex ω it bounds
  // Re(ω² μ ε(ω)), which near a resonance can exceed (Re ω)² μ Re ε(Re ω) by far more than
  // the margin. A given Target is kept.
  const double w = omega.real();
  if (has_target)
  {
    return -w * w * n_target_sq;
  }
  return -w * w *
         std::max(n_target_sq, 1.1 * port_mat_op->GetFrequencyDependentMaxMuEpsilon(omega));
}

void WavePortData::Initialize(double omega)
{
  if (omega == omega0)
  {
    return;
  }

  // Solve the generalized eigenvalue problem for the desired wave port mode using the
  // ModeEigenSolver. Frequency-independent matrices were assembled in the constructor.
  const double sigma = ModeShift(omega);
  std::complex<double> lambda;
  {
    BlockTimer bt(Timer::WAVE_PORT_SOLVE);
    const bool has_solver = (port_comm != MPI_COMM_NULL);
    auto result = mode_solver->Solve(omega, sigma);
    UpdateFailure();
    if (has_solver)
    {
      MFEM_VERIFY(result.num_converged >= mode_idx,
                  "Wave port eigensolver did not converge!");
      lambda = mode_solver->GetEigenvalue(mode_idx - 1);
    }
    Mpi::Broadcast(1, &lambda, port_root, port_mesh->GetComm());
  }

  // Extract the eigenmode solution and postprocess. The extracted eigenvalue is λ =
  // 1 / (-k_n² - σ).
  kn0 = mode_assembly::PropagationConstant(-sigma - 1.0 / lambda, omega);
  omega0 = omega;
  WarnEvanescent(kn0, omega);

  // Separate the computed field out into eₜ and eₙ and transform back to the physical
  // electric field variables Eₜ = eₜ and Eₙ = eₙ / (i·k_n). Order: load raw eigenvector,
  // check it against the edges of second-order absorbing boundaries, phase-normalize, then
  // apply the shared VD back-transform.
  {
    BlockTimer bt(Timer::WAVE_PORT_FIELD);
    if (port_comm != MPI_COMM_NULL)
    {
      mode_solver->GetEigenvector(mode_idx - 1, e0);
    }
    WarnNonPassiveFarfield(kn0, omega);
    WarnRoundoff(kn0, omega);
    if (port_comm != MPI_COMM_NULL)
    {
      linalg::NormalizePhase(port_comm, e0);
      ComplexVector et_view, en_view;
      mode_assembly::ApplyVDBackTransform(e0, kn0, port_nd_fespace->GetTrueVSize(),
                                          port_h1_fespace->GetTrueVSize(), et_view,
                                          en_view);
    }
    else
    {
      MFEM_ASSERT(e0.Size() == 0,
                  "Unexpected wave port eigenvector off the port communicator!");
    }
    e0.Real().Read();  // Ensure memory is allocated on device before aliasing
    e0.Imag().Read();
    Vector e0tr(e0.Real(), 0, port_nd_fespace->GetTrueVSize());
    Vector e0nr(e0.Real(), port_nd_fespace->GetTrueVSize(),
                port_h1_fespace->GetTrueVSize());
    Vector e0ti(e0.Imag(), 0, port_nd_fespace->GetTrueVSize());
    Vector e0ni(e0.Imag(), port_nd_fespace->GetTrueVSize(),
                port_h1_fespace->GetTrueVSize());
    e0tr.UseDevice(true);
    e0nr.UseDevice(true);
    e0ti.UseDevice(true);
    e0ni.UseDevice(true);
    port_E0t->Real().SetFromTrueDofs(e0tr);  // Parallel distribute
    port_E0t->Imag().SetFromTrueDofs(e0ti);
    port_E0n->Real().SetFromTrueDofs(e0nr);
    port_E0n->Imag().SetFromTrueDofs(e0ni);
  }

  // Configure the linear forms for computing S-parameters (projection of the field onto the
  // port mode). Normalize the mode for a chosen polarization direction and unit power
  // overlap, |E x H⋆| ⋅ n, integrated over the port surface (+n is the outward mesh
  // normal), with a real unconjugated reaction (E x H) ⋅ n.
  {
    BlockTimer bt(Timer::WAVE_PORT_POSTPRO);
    const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
    for (auto *lf : {&port_sr, &port_si, &port_sr_scalar, &port_si_scalar})
    {
      if (!*lf)
      {
        *lf = std::make_unique<mfem::LinearForm>(&port_nd_fespace->Get());
      }
    }
    // Full modal n×H forms (s = sr + i·si) for the excitation, S-parameter projection, and
    // modal reaction, and scalar-admittance forms (∇ₜEₙ dropped) for the scalar reaction,
    // all from the unnormalized mode with its complex propagation constant. The forms are
    // linear in the mode field, so the normalization and polarity fix below apply to them
    // as well.
    AssembleModeForms(*port_E0t, *port_E0n, mat_op, port_submesh, kn0, omega0, *port_sr,
                      *port_si, *port_sr_scalar, *port_si_scalar);
    const auto scale = Normalize(*port_S0t, *port_E0t, *port_E0n, *port_sr, *port_si);
    ComplexVector::AXPBY(scale, *port_sr_scalar, *port_si_scalar, 0.0, *port_sr_scalar,
                         *port_si_scalar);

    // If the user provided a VoltagePath, use it to fix the mode polarity such that
    // V_exc = ∫ E_mode · dl is real-positive along the path. This ties the wave port
    // mode polarity to a physically meaningful direction (the path direction, like a
    // lumped port's Direction), enabling consistent S-parameter signs in mixed lumped
    // + wave port simulations. PolarityAttributes provides a lightweight alternative when
    // only polarity is needed.
    int sign = 0;
    if (has_voltage_coords)
    {
      auto V_exc = GetExcitationVoltage();
      sign = (V_exc.real() < 0.0) ? -1 : (V_exc.real() > 0.0 ? +1 : 0);
    }
    else if (polarity_attributes[0] != 0 && polarity_attributes[1] != 0)
    {
      sign = GetModePolaritySign(polarity_attributes[0], polarity_attributes[1]);
    }
    if (sign < 0)
    {
      ComplexVector::AXPBY(std::complex<double>(-1.0, 0.0), port_E0t->Real(),
                           port_E0t->Imag(), 0.0, port_E0t->Real(), port_E0t->Imag());
      ComplexVector::AXPBY(std::complex<double>(-1.0, 0.0), port_E0n->Real(),
                           port_E0n->Imag(), 0.0, port_E0n->Real(), port_E0n->Imag());
      ComplexVector::AXPBY(std::complex<double>(-1.0, 0.0), *port_sr, *port_si, 0.0,
                           *port_sr, *port_si);
      ComplexVector::AXPBY(std::complex<double>(-1.0, 0.0), *port_sr_scalar,
                           *port_si_scalar, 0.0, *port_sr_scalar, *port_si_scalar);
    }

    // Complex power overlap of the normalized mode, P = ∫_Γ (E_mode x H_mode⋆)·n = -sᴴe,
    // twice its complex time-averaged power, for the characteristic impedance: unity for a
    // lossless propagating mode, and complex (of unit magnitude) for a lossy one.
    modal_power = {-((*port_sr) * port_E0t->Real()) - ((*port_si) * port_E0t->Imag()),
                   -((*port_sr) * port_E0t->Imag()) + ((*port_si) * port_E0t->Real())};
    Mpi::GlobalSum(1, &modal_power, port_nd_fespace->GetComm());

    // The term along the edges of the port on second-order absorbing boundaries, in the
    // full form s of the mode for the reaction, the S-parameter projection and, on the
    // parent space, the excitation and the modal correction (GetModeEdgeIntegrator).
    AddModeEdgeForms(*port_E0t, *port_E0n, kn0, omega0, *port_sr, *port_si);

    // Unconjugated modal reaction R = sᵀe = ∫_Γ (n×H_mode)·E_mode, which scales the rank-1
    // terms of the modal correction W = (−iω/R) s sᵀ. Computed from the same normalized,
    // sign-fixed submesh forms/field that define the excitation n×H, so R matches the 3D-
    // assembled s. Real and negative by the normalization, with R = -1 for a lossless
    // propagating mode. Sign-flip invariant (s and E both flip). s = (sr + i·si), e =
    // (E0t.Re + i·E0t.Im).
    modal_reaction = {(*port_sr) * port_E0t->Real() - (*port_si) * port_E0t->Imag(),
                      (*port_sr) * port_E0t->Imag() + (*port_si) * port_E0t->Real()};
    Mpi::GlobalSum(1, &modal_reaction, port_nd_fespace->GetComm());
    WarnReaction();

    // Scalar-admittance reaction R_scalar = s_scalarᵀe from the scalar-only n×H (∇ₜEₙ
    // dropped), scaling the W_scalar term that cancels the local boundary mass's modal
    // action so the correction W_full − W_scalar adds only the ∇ₜEₙ contribution. Uses the
    // normalized, sign-fixed forms and mode field so it is consistent with modal_reaction.
    modal_reaction_scalar = {
        (*port_sr_scalar) * port_E0t->Real() - (*port_si_scalar) * port_E0t->Imag(),
        (*port_sr_scalar) * port_E0t->Imag() + (*port_si_scalar) * port_E0t->Real()};
    Mpi::GlobalSum(1, &modal_reaction_scalar, port_nd_fespace->GetComm());

    // The integrals above are those of the mode itself. From here on, the forms project the
    // solution, which is the envelope of the field with a Floquet wave vector. Those of the
    // mode as a source of it are assembled when they are needed (LocalModePairing).
    if (floquet_phase)
    {
      AssembleModeForms(*port_E0t, *port_E0n, mat_op, port_submesh, kn0, omega0, *port_sr,
                        *port_si, *port_sr_scalar, *port_si_scalar,
                        floquet_phase.GetWave(omega0, -1));
      port_ur.reset();
    }
  }
}

void WavePortData::SetUpFloquetPhase(UnfoldedBoundary boundary)
{
  // The mode is evaluated on the elements of the port mesh.
  std::unordered_map<int, mfem::Vector> shifts;
  for (auto &[be, shift] : boundary.shifts)
  {
    shifts.emplace(submesh_parent_elems.at(be), std::move(shift));
  }
  boundary.shifts = std::move(shifts);
  floquet_phase = FloquetPhase(mat_op, std::move(boundary));
}

void WavePortData::ConfigureReducedModelTraining(std::size_t max_samples,
                                                 std::size_t num_excitations,
                                                 bool synthesis_seed)
{
  // With circuit synthesis, the seeded reference mode plus the exact band samples used to
  // fit kₙ(ω) and the modal correction (a few dozen cross-section solves per port) also
  // train the basis before the online sweep; reserve room so they are not dropped.
  constexpr std::size_t synthesis_snapshots = 128;
  const std::size_t seed = synthesis_seed ? synthesis_snapshots : 0;
  MFEM_VERIFY(num_excitations > 0, "Wave-port PROM training requires an excitation!");
  MFEM_VERIFY(max_samples <=
                  (std::numeric_limits<std::size_t>::max() - seed) / num_excitations,
              "Wave-port PROM training snapshot capacity overflow!");
  const std::size_t snapshots = max_samples * num_excitations + seed;
  MFEM_VERIFY(static_cast<std::size_t>(mode_idx) <=
                  std::numeric_limits<std::size_t>::max() /
                      std::max(snapshots, std::size_t{1}),
              "Wave-port PROM basis capacity overflow!");
  const std::size_t capacity = static_cast<std::size_t>(mode_idx) * snapshots;
  mode_solver->ConfigureReducedModelTraining(
      std::max(capacity, static_cast<std::size_t>(mode_idx)));
}

void WavePortData::EnableReducedModel(double adaptive_tol)
{
  // Use the reduced model only with a basis small enough for its solves to be cheaper than
  // exact ones: the exact solve of a small port cross-section can be cheaper than the dense
  // reduced solve of a port mode whose shape changes with frequency, with a basis of many
  // vectors.
  mode_solver->EnableReducedModel(adaptive_tol, WAVEPORT_REDUCED_BASIS_LIMIT_FACTOR);
}

ModeEigenSolver::ReducedModelStats WavePortData::GetReducedModelStats() const
{
  auto stats = mode_solver->GetReducedModelStats();
  unsigned long long counts[] = {
      stats.exact_solves,       stats.reduced_solves,   stats.fallbacks,
      stats.offline_basis_rank, stats.online_basis_cap, stats.basis_limit,
  };
  Mpi::Broadcast(static_cast<int>(std::size(counts)), counts, port_root,
                 port_mesh->GetComm());
  Mpi::Broadcast(1, &stats.worst_residual, port_root, port_mesh->GetComm());
  stats.exact_solves = counts[0];
  stats.reduced_solves = counts[1];
  stats.fallbacks = counts[2];
  stats.offline_basis_rank = counts[3];
  stats.online_basis_cap = counts[4];
  stats.basis_limit = counts[5];
  Mpi::Broadcast(1, &stats.over_basis_limit, port_root, port_mesh->GetComm());
  return stats;
}

std::size_t WavePortData::GetReducedBasisSize() const
{
  unsigned long long size = mode_solver->GetReducedBasisSize();
  Mpi::Broadcast(1, &size, port_root, port_mesh->GetComm());
  return static_cast<std::size_t>(size);
}

double WavePortData::GetReducedTolerance() const
{
  double tol = mode_solver->GetReducedTolerance();
  Mpi::Broadcast(1, &tol, port_root, port_mesh->GetComm());
  return tol;
}

WavePortData::ModeSolve WavePortData::SolveComplexMode(std::complex<double> omega)
{
  // Solve the cross-section EVP at complex ω. Mirrors the EVP solve + recovery in
  // Initialize() but skips field reconstruction / normalization and does NOT touch the
  // cached real-ω state (omega0, kn0, port_E0t/E0n). The spectral shift sigma stays REAL —
  // it is a pure algebraic centering of the linearization (exact for any real sigma), but
  // it selects and converges the mode, so its bound uses the material at the complex ω
  // (ModeShift); the cross-section EVP carries the full complex ω.
  if (mode_cache.converged && mode_cache.omega == omega)
  {
    return mode_cache;
  }
  const double sigma = ModeShift(omega);
  const bool has_solver = (port_comm != MPI_COMM_NULL);
  const auto result = mode_solver->Solve(omega, sigma);
  UpdateFailure();
  // Agree on every rank whether the mode converged, before the eigenpair is read. Ranks
  // without the port solver return no modes and do not vote.
  ModeSolve mode;
  mode.omega = omega;
  int converged = has_solver ? (result.num_converged >= mode_idx) : 1;
  Mpi::GlobalMin(1, &converged, port_mesh->GetComm());
  mode.num_converged = has_solver ? result.num_converged : 0;
  Mpi::Broadcast(1, &mode.num_converged, port_root, port_mesh->GetComm());
  if (!converged)
  {
    return mode;
  }
  std::complex<double> lambda;
  if (has_solver)
  {
    lambda = mode_solver->GetEigenvalue(mode_idx - 1);
    mode.e.SetSize(port_nd_fespace->GetTrueVSize() + port_h1_fespace->GetTrueVSize());
    mode.e.UseDevice(true);
    mode_solver->GetEigenvector(mode_idx - 1, mode.e);
  }
  Mpi::Broadcast(1, &lambda, port_root, port_mesh->GetComm());
  // Use the same decaying branch as Initialize() at real ω and its complex continuation.
  mode.kn = mode_assembly::PropagationConstant(-sigma - 1.0 / lambda, omega);
  mode.converged = true;
  WarnEvanescent(mode.kn, omega);
  // Kept for reuse (a copy: ComplexVector assignment does not resize).
  mode_cache.converged = true;
  mode_cache.num_converged = mode.num_converged;
  mode_cache.omega = omega;
  mode_cache.kn = mode.kn;
  mode_cache.e.SetSize(mode.e.Size());
  mode_cache.e.UseDevice(true);
  mode_cache.e = mode.e;
  return mode;
}

void WavePortData::WarnEvanescent(std::complex<double> kn, std::complex<double> omega)
{
  // The port is below cutoff, or "Mode" or "Target" selects a mode other than the intended
  // one. kₙ is the same on all ranks.
  if (warned_evanescent || std::real(kn * kn) >= 0.0)
  {
    return;
  }
  warned_evanescent = true;
  const std::complex<double> n_eff = kn / omega;
  Mpi::Warning("Wave port with attributes {} selected an evanescent mode (n_eff = "
               "{:.3e}{:+.3e}i): the port is below cutoff, or \"Mode\" or \"Target\" does "
               "not select the intended mode!\n",
               fmt::join(attr_list, ", "), n_eff.real(), n_eff.imag());
}

void WavePortData::WarnRoundoff(std::complex<double> kn, double omega)
{
  // The estimate is the same on all ranks, and collective on the FE space communicator (e0
  // is empty on the ranks without true port dofs).
  if (warned_roundoff)
  {
    return;
  }
  const double error = mode_solver->EstimateRoundoffError(e0);
  if (error <= ModeEigenSolver::ROUNDOFF_ERROR_WARNING)
  {
    return;
  }
  warned_roundoff = true;
  const std::complex<double> n_eff = kn / omega;
  Mpi::Warning(
      "Roundoff limits the accuracy of the propagation constant of the mode of the "
      "wave port with attributes {} (n_eff = {:.3e}{:+.3e}i, relative error up to about "
      "{:.0e}). {}\n",
      fmt::join(attr_list, ", "), n_eff.real(), n_eff.imag(), error,
      ModeEigenSolver::RoundoffErrorHint());
}

void WavePortData::WarnNonPassiveFarfield(std::complex<double> kn, double omega)
{
  // kₙ is the same on all ranks, and the check is collective on the FE space communicator
  // (e0 is empty on the ranks without true port dofs).
  if (warned_non_passive_farfield || !mode_solver->IsAffectedByNonPassiveFarfield(kn, e0))
  {
    return;
  }
  warned_non_passive_farfield = true;
  const std::complex<double> n_eff = kn / omega;
  Mpi::Warning("Wave port with attributes {} selected a mode (n_eff = {:.3e}{:+.3e}i) with "
               "field on second-order absorbing edges which are not passive for it. {}\n",
               fmt::join(attr_list, ", "), n_eff.real(), n_eff.imag(),
               ModeEigenSolver::SecondOrderFarfieldGainHint());
}

void WavePortData::WarnReaction()
{
  // The unconjugated reaction of the stored mode, with |∫ (E x H⋆) ⋅ n dS| = 1, is unity
  // for a lossless propagating mode and close to unity for a lossy one, and only small for
  // a (nearly) circularly polarized combination of degenerate modes, which the S-parameter
  // projection cannot separate from its partner. The reaction is the same on all ranks.
  if (warned_reaction || std::abs(modal_reaction) >= 0.5)
  {
    return;
  }
  warned_reaction = true;
  Mpi::Warning("Wave port with attributes {} selected a mode with a small unconjugated "
               "reaction |∫ (E x H) ⋅ n dS| = {:.3e} for |∫ (E x H⋆) ⋅ n dS| = 1, such "
               "as an elliptically polarized combination of degenerate modes: the "
               "S-parameters of the port are ill-conditioned!\n",
               fmt::join(attr_list, ", "), std::abs(modal_reaction));
}

std::complex<double> WavePortData::SolveKnComplex(std::complex<double> omega)
{
  // Complex-frequency propagation constant. For real ω this returns the same k_n as
  // Initialize(ω).
  const auto mode = SolveComplexMode(omega);
  MFEM_VERIFY(mode.converged, "Wave port eigensolver did not converge at complex ω = "
                                  << omega << " (" << mode.num_converged << " of "
                                  << mode_idx << " modes)!");
  return mode.kn;
}

std::unique_ptr<mfem::VectorCoefficient>
WavePortData::GetModeExcitationCoefficientReal(bool include_gradient, int phase_sign) const
{
  const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
  return MakeModeHCoefficient<ValueType::REAL>(
      include_gradient, attr_list, *port_E0t, *port_E0n, mat_op, port_submesh,
      submesh_parent_elems, kn0, omega0, floquet_phase.GetWave(omega0, phase_sign));
}

std::unique_ptr<mfem::VectorCoefficient>
WavePortData::GetModeExcitationCoefficientImag(bool include_gradient, int phase_sign) const
{
  const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
  return MakeModeHCoefficient<ValueType::IMAG>(
      include_gradient, attr_list, *port_E0t, *port_E0n, mat_op, port_submesh,
      submesh_parent_elems, kn0, omega0, floquet_phase.GetWave(omega0, phase_sign));
}

std::unique_ptr<mfem::LinearFormIntegrator>
WavePortData::GetModeEdgeIntegrator(bool imag, double scale) const
{
  auto integ = GetModeEdgeIntegrator(*port_E0t, *port_E0n, kn0, omega0, imag);
  if (integ)
  {
    static_cast<PortEdgeLFIntegrator &>(*integ).SetScale(scale);
  }
  return integ;
}

std::unique_ptr<mfem::LinearFormIntegrator>
WavePortData::GetModeEdgeIntegrator(const GridFunction &Et, const GridFunction &En,
                                    std::complex<double> kn, std::complex<double> omega,
                                    bool imag) const
{
  if (!second_order_farfield_edges)
  {
    return nullptr;
  }
  const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
  return std::make_unique<PortEdgeLFIntegrator>(
      Et, En, mat_op, port_submesh, submesh_parent_elems, farfield_edges, kn, omega, imag);
}

void WavePortData::AddModeEdgeForms(const GridFunction &Et, const GridFunction &En,
                                    std::complex<double> kn, std::complex<double> omega,
                                    mfem::Vector &sr, mfem::Vector &si) const
{
  if (farfield_edges.empty())
  {
    return;
  }
  const auto &fes = port_nd_fespace->Get();
  mfem::Array<int> vdofs;
  mfem::DofTransformation doftrans;
  mfem::Vector er, ei;
  auto *sr_data = sr.HostReadWrite();
  auto *si_data = si.HostReadWrite();
  for (const auto &[e, data] : farfield_edges)
  {
    const mfem::FiniteElement &fe = *fes.GetFE(e);
    mfem::ElementTransformation &T = *fes.GetElementTransformation(e);
    fes.GetElementVDofs(e, vdofs, doftrans);
    er.SetSize(fe.GetDof());
    ei.SetSize(fe.GetDof());
    er = 0.0;
    ei = 0.0;
    const auto scale = FarfieldEdgeScale(mat_op, data, omega);
    for (const int edge : data.edges)
    {
      AddPortEdgeFormElement(fe, T, T, Et, En, edge, kn, scale, er, ei);
    }
    doftrans.TransformDual(er);
    doftrans.TransformDual(ei);
    for (int i = 0; i < vdofs.Size(); i++)
    {
      const int dof = (vdofs[i] >= 0) ? vdofs[i] : -1 - vdofs[i];
      const double sign = (vdofs[i] >= 0) ? 1.0 : -1.0;
      sr_data[dof] += sign * er(i);
      si_data[dof] += sign * ei(i);
    }
  }
}

std::unique_ptr<mfem::VectorCoefficient>
WavePortData::GetModeFieldCoefficientReal(double scaling) const
{
  const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
  return std::make_unique<
      RestrictedVectorCoefficient<BdrSubmeshEVectorCoefficient<ValueType::REAL>>>(
      attr_list, *port_E0t, *port_E0n, port_submesh, submesh_parent_elems, scaling);
}

std::unique_ptr<mfem::VectorCoefficient>
WavePortData::GetModeFieldCoefficientImag(double scaling) const
{
  const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
  return std::make_unique<
      RestrictedVectorCoefficient<BdrSubmeshEVectorCoefficient<ValueType::IMAG>>>(
      attr_list, *port_E0t, *port_E0n, port_submesh, submesh_parent_elems, scaling);
}

double WavePortData::GetExcitationPower() const
{
  // The incident wave, sqrt(2) times the unit-overlap port mode, carries unit time-averaged
  // power: 1/2 |∫ (E_inc x H_inc⋆) ⋅ n dS| = 1.
  return HasExcitation() ? 1.0 : 0.0;
}

std::complex<double> WavePortData::GetPower(GridFunction &E, GridFunction &B) const
{
  // Compute the stationary complex power on the port, E ⋅ (-n x H⋆), integrated over the
  // port surface with +n the outward mesh normal, weighted by 1/2 for the complex peak
  // phasors to give the time-averaged power. Use the libCEED surface functional path when
  // supported to avoid per-call boundary LinearForm assembly in the legacy path.
  MFEM_VERIFY(E.HasImag() && B.HasImag(),
              "Wave ports expect complex-valued E and B fields in port power "
              "calculation!");
  const double weight = electromagnetics::TimeAverageWeight(true);
  auto &nd_fespace = *E.ParFESpace();
  const auto &mesh = *nd_fespace.GetParMesh();

  // Set two_sided = true even on the exterior port surface so the QFunction uses the
  // fixed outward normal directly (no x0-based reorientation).
  if (!power_func)
  {
    mfem::Vector x0(mesh.SpaceDimension());
    x0 = 0.0;
    power_func = std::make_unique<SurfaceFunctional>(
        mat_op.GetMesh(), attr_marker, &nd_fespace, B.ParFESpace(), mat_op,
        SurfaceFlux::POWER, /*two_sided*/ true, x0);
  }
  if (power_func && power_func->IsValid())
  {
    // EvalComplexPower returns the complex Poynting integral with the same normal
    // convention as the legacy BdrSurfaceCurrentVectorCoefficient path (n x H for the
    // outward normal, contributions negated), matching LumpedPortData::GetPower.
    return weight * power_func->EvalComplexPower(E, B);
  }
  if (mesh.Dimension() == 3 && mesh.SpaceDimension() == 3)
  {
    MFEM_VERIFY(power_func && power_func->IsValid(),
                "libCEED wave-port power postprocessing could not assemble for a "
                "supported 3D port surface!");
  }

  BdrSurfaceCurrentVectorCoefficient nxHr_func(B.Real(), mat_op);
  BdrSurfaceCurrentVectorCoefficient nxHi_func(B.Imag(), mat_op);
  mfem::Array<int> marker(attr_marker);
  std::complex<double> dot;
  {
    mfem::LinearForm pr(&nd_fespace);
    pr.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(nxHr_func), marker);
    pr.UseFastAssembly(false);
    pr.UseDevice(false);
    pr.Assemble();
    pr.UseDevice(true);
    dot = -(pr * E.Real()) - 1i * (pr * E.Imag());
  }
  {
    mfem::LinearForm pi(&nd_fespace);
    pi.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(nxHi_func), marker);
    pi.UseFastAssembly(false);
    pi.UseDevice(false);
    pi.Assemble();
    pi.UseDevice(true);
    dot += -(pi * E.Imag()) + 1i * (pi * E.Real());
  }
  Mpi::GlobalSum(1, &dot, nd_fespace.GetComm());
  return weight * dot;
}

void WavePortData::RestrictToPort(const mfem::ParGridFunction &E,
                                  mfem::Vector &e_port) const
{
  port_nd_transfer->Transfer(E, port_E->Real());
  e_port.SetSize(port_E->Real().Size());
  e_port.UseDevice(false);
  const auto *src = port_E->Real().HostRead();
  auto *dst = e_port.HostWrite();
  std::copy(src, src + e_port.Size(), dst);
}

WavePortData::ModePairing WavePortData::LocalModePairing(const mfem::Vector &e_port,
                                                         bool source) const
{
  MFEM_VERIFY(port_sr && port_si && port_sr_scalar && port_si_scalar,
              "Wave port mode pairing requires an initialized port mode!");
  MFEM_ASSERT(e_port.Size() == port_sr->Size(),
              "Invalid size for port-restricted field in wave port mode pairing!");
  const auto *e = e_port.HostRead();
  auto dot = [&](const mfem::LinearForm &s)
  {
    const auto *sd = s.HostRead();
    double d = 0.0;
    for (int i = 0; i < e_port.Size(); i++)
    {
      d += sd[i] * e[i];
    }
    return d;
  };
  if (source && floquet_phase)
  {
    if (!port_ur)
    {
      for (auto *lf : {&port_ur, &port_ui, &port_ur_scalar, &port_ui_scalar})
      {
        *lf = std::make_unique<mfem::LinearForm>(&port_nd_fespace->Get());
      }
      AssembleModeForms(*port_E0t, *port_E0n, mat_op,
                        static_cast<const mfem::ParSubMesh &>(port_mesh->Get()), kn0,
                        omega0, *port_ur, *port_ui, *port_ur_scalar, *port_ui_scalar,
                        floquet_phase.GetWave(omega0));
    }
    return {{dot(*port_ur), dot(*port_ui)}, {dot(*port_ur_scalar), dot(*port_ui_scalar)}};
  }
  return {{dot(*port_sr), dot(*port_si)}, {dot(*port_sr_scalar), dot(*port_si_scalar)}};
}

std::complex<double> WavePortData::GetSParameter(GridFunction &E) const
{
  // Compute port S-parameter, or the projection of the field onto the unit-overlap port
  // mode: the unconjugated reaction (E x H_mode) ⋅ n = E ⋅ (-n x H_mode) of the field with
  // the mode, integrated over the port surface, relative to that of the incident wave,
  // which is sqrt(2) times the mode (reaction -sqrt(2) R), so that the incident wave itself
  // projects to 1. The modes of a reciprocal port cross-section are orthogonal under this
  // pairing, also when they are lossy, unlike under the conjugated (power) pairing
  // (E x H_mode⋆) ⋅ n, which gives the same result for a lossless propagating mode
  // (R = -1, P = 1).
  MFEM_VERIFY(E.HasImag(),
              "Wave ports expect complex-valued E and B fields in port S-parameter "
              "calculation!");
  port_nd_transfer->Transfer(E.Real(), port_E->Real());
  port_nd_transfer->Transfer(E.Imag(), port_E->Imag());
  std::complex<double> dot(((*port_sr) * port_E->Real()) - ((*port_si) * port_E->Imag()),
                           ((*port_sr) * port_E->Imag()) + ((*port_si) * port_E->Real()));
  Mpi::GlobalSum(1, &dot, port_nd_fespace->GetComm());
  // The reaction of the mode is only small for a nearly circularly polarized combination of
  // degenerate modes, for which WarnReaction warns.
  return dot / (electromagnetics::UnitPowerAmplitude(true) * modal_reaction);
}

int WavePortData::GetModePolaritySign(int high_attr, int low_attr) const
{
  // Evaluate the modal E-field at the centroids of two port-submesh
  // boundary elements — one with parent attribute high_attr (signal terminal) and one
  // with low_attr (ground terminal) — and return the sign of
  //   Re( E_avg · (c_low - c_high) ),
  // i.e. positive when E points from the signal (high) terminal toward the ground (low)
  // terminal, matching the lumped-port `+R Direction` convention and VoltagePath
  // ordering. After RemapSubMeshBdrAttributes the submesh boundary element's attribute
  // is the parent boundary attribute, so we can match directly against the user ints.
  const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
  const int sdim = port_submesh.SpaceDimension();

  // Local search: for each target attribute, record the first matching boundary
  // element (lowest local index) and compute its centroid and the modal E vector at
  // that centroid (evaluated through the adjacent 2D submesh element).
  auto LocalFind = [&](int target_attr, mfem::Vector &face_centroid, mfem::Vector &E_re,
                       mfem::Vector &E_im, int &found_rank)
  {
    found_rank = std::numeric_limits<int>::max();
    face_centroid.SetSize(sdim);
    E_re.SetSize(sdim);
    E_im.SetSize(sdim);
    face_centroid = 0.0;
    E_re = 0.0;
    E_im = 0.0;
    for (int b = 0; b < port_submesh.GetNBE(); b++)
    {
      if (port_submesh.GetBdrAttribute(b) != target_attr)
      {
        continue;
      }
      mfem::FaceElementTransformations *FT =
          const_cast<mfem::ParSubMesh &>(port_submesh).GetBdrFaceTransformations(b);
      if (FT == nullptr)
      {
        continue;
      }
      // Use the boundary-face centroid (a physical point ON the terminal) as the
      // direction reference, but evaluate E in the interior of the adjacent element
      // since the modal tangential E vanishes on PEC boundaries.
      mfem::IntegrationPoint ip_face;
      ip_face.x = ip_face.y = ip_face.z = 0.5;
      FT->SetAllIntPoints(&ip_face);
      FT->Transform(ip_face, face_centroid);
      mfem::ElementTransformation *T_elem = FT->Elem1;
      mfem::Geometry::Type geom = T_elem->GetGeometryType();
      const mfem::IntegrationPoint &ip_center = mfem::Geometries.GetCenter(geom);
      T_elem->SetIntPoint(&ip_center);
      port_E0t->Real().GetVectorValue(*T_elem, ip_center, E_re);
      port_E0t->Imag().GetVectorValue(*T_elem, ip_center, E_im);
      found_rank = Mpi::Rank(port_submesh.GetComm());
      return;
    }
  };

  mfem::Vector c_high(sdim), c_low(sdim), E_re_high(sdim), E_im_high(sdim);
  mfem::Vector E_re_low(sdim), E_im_low(sdim);
  int rank_high = 0, rank_low = 0;
  LocalFind(high_attr, c_high, E_re_high, E_im_high, rank_high);
  LocalFind(low_attr, c_low, E_re_low, E_im_low, rank_low);

  // Pick the lowest-rank winner for each attribute deterministically, then broadcast
  // its centroid + E values to all ranks.
  MPI_Comm comm = port_submesh.GetComm();
  Mpi::GlobalMin(1, &rank_high, comm);
  Mpi::GlobalMin(1, &rank_low, comm);
  if (rank_high >= Mpi::Size(comm) || rank_low >= Mpi::Size(comm))
  {
    Mpi::Warning(comm,
                 "WavePort PolarityAttributes [{}, {}] not found on the port boundary; "
                 "skipping polarity fix!\n",
                 high_attr, low_attr);
    return 0;
  }
  Mpi::Broadcast(sdim, c_high.GetData(), rank_high, comm);
  Mpi::Broadcast(sdim, E_re_high.GetData(), rank_high, comm);
  Mpi::Broadcast(sdim, E_im_high.GetData(), rank_high, comm);
  Mpi::Broadcast(sdim, c_low.GetData(), rank_low, comm);
  Mpi::Broadcast(sdim, E_re_low.GetData(), rank_low, comm);
  Mpi::Broadcast(sdim, E_im_low.GetData(), rank_low, comm);

  mfem::Vector dir(sdim);
  for (int d = 0; d < sdim; d++)
  {
    dir(d) = c_low(d) - c_high(d);
  }
  // Sign of Re( ((E_high + E_low)/2) · dir ).
  double dot_re = 0.0;
  for (int d = 0; d < sdim; d++)
  {
    dot_re += 0.5 * (E_re_high(d) + E_re_low(d)) * dir(d);
  }
  return (dot_re < 0.0) ? -1 : (dot_re > 0.0 ? +1 : 0);
}

std::complex<double> WavePortData::GetVoltage(GridFunction &E) const
{
  // Compute voltage V = ∫ E · dl along the configured path segments. Only the tangential
  // trace of E on the port enters, so restrict the field to the port submesh and use the
  // same element-aware quadrature as the modal voltage.
  if (!has_voltage_coords)
  {
    return 0.0;
  }
  MFEM_VERIFY(E.HasImag(),
              "Wave ports expect complex-valued E field in port voltage calculation!");
  port_nd_transfer->Transfer(E.Real(), port_E->Real());
  port_nd_transfer->Transfer(E.Imag(), port_E->Imag());
  if (floquet_phase)
  {
    // The voltage of the field F exp(-i k·x), where F is the solution.
    const auto wave = floquet_phase.GetWave(omega0);
    auto Cos = [&wave](auto &T, const auto &ip) { return wave.Eval(T, ip).real(); };
    auto Sin = [&wave](auto &T, const auto &ip) { return wave.Eval(T, ip).imag(); };
    std::complex<double> V(voltage_integrator->LocalIntegrate(port_E->Real(), Cos) +
                               voltage_integrator->LocalIntegrate(port_E->Imag(), Sin),
                           voltage_integrator->LocalIntegrate(port_E->Imag(), Cos) -
                               voltage_integrator->LocalIntegrate(port_E->Real(), Sin));
    Mpi::GlobalSum(1, &V, port_nd_fespace->GetComm());
    return V;
  }
  return voltage_integrator->Integrate(*port_E);
}

std::complex<double> WavePortData::GetExcitationVoltage() const
{
  if (!has_voltage_coords)
  {
    return 0.0;
  }

  // The modal field already lives on the embedded port submesh, so evaluate it directly
  // at the cached quadrature points.
  return voltage_integrator->Integrate(*port_E0t);
}

std::complex<double> WavePortData::GetCharacteristicImpedance() const
{
  // Z_PV = (V·V*) / (2 P_avg*), where P_avg = 1/2 ∫(E_mode × H_mode*)·n dS is the complex
  // time-averaged power of the mode field over the port boundary, consistent with the
  // total-field impedance |V|² / (2 P*) of the port. The mode is normalized so that
  // |∫(E_mode × H_mode*)·n dS| = |2 P_avg| = 1 (modal_power = 2 P_avg), with 2 P_avg = 1
  // and Z_PV = V·V* for a lossless propagating mode, while P_avg and Z_PV are complex for
  // a lossy mode.
  auto V = GetExcitationVoltage();
  if (std::abs(V) == 0.0 || std::abs(modal_power) == 0.0)
  {
    return 0.0;
  }
  return V * std::conj(V) / std::conj(modal_power);
}

WavePortOperator::WavePortOperator(const config::BoundaryData &boundaries,
                                   const config::DomainData &domains,
                                   const config::SolverData &solver,
                                   ProblemType problem_type, const Units &units,
                                   const MaterialOperator &mat_op,
                                   mfem::ParFiniteElementSpace &nd_fespace,
                                   mfem::ParFiniteElementSpace &h1_fespace)
  : suppress_output(false), fc(units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0)),
    kc(1.0 / units.Dimensionalize<Units::ValueType::LENGTH>(1.0))
{
  MFEM_VERIFY(nd_fespace.GetParMesh() == h1_fespace.GetParMesh(),
              "Mesh mismatch in WavePortOperator FE spaces!");
  SetUpBoundaryProperties(boundaries, domains, solver, problem_type, units, mat_op,
                          nd_fespace, h1_fespace);
  PrintBoundaryInfo(units, *nd_fespace.GetParMesh());
}

WavePortOperator::WavePortOperator(const IoData &iodata, const MaterialOperator &mat_op,
                                   mfem::ParFiniteElementSpace &nd_fespace,
                                   mfem::ParFiniteElementSpace &h1_fespace)
  : WavePortOperator(iodata.boundaries, iodata.domains, iodata.solver, iodata.problem.type,
                     iodata.units, mat_op, nd_fespace, h1_fespace)
{
}

void WavePortOperator::SetUpBoundaryProperties(const config::BoundaryData &boundaries,
                                               const config::DomainData &domains,
                                               const config::SolverData &solver,
                                               ProblemType problem_type, const Units &units,
                                               const MaterialOperator &mat_op,
                                               mfem::ParFiniteElementSpace &nd_fespace,
                                               mfem::ParFiniteElementSpace &h1_fespace)
{

  // Check that wave port boundary attributes have been specified correctly.
  const auto &mesh = *nd_fespace.GetParMesh();
  MFEM_VERIFY(boundaries.waveport.empty() || mesh.Dimension() == 3,
              "Wave port boundaries are only available for 3D simulations!");
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  if (!boundaries.waveport.empty())
  {
    mfem::Array<int> bdr_attr_marker(bdr_attr_max), port_marker(bdr_attr_max);
    bdr_attr_marker = 0;
    port_marker = 0;
    for (auto attr : mesh.bdr_attributes)
    {
      bdr_attr_marker[attr - 1] = 1;
    }
    for (const auto &[idx, data] : boundaries.waveport)
    {
      for (auto attr : data.attributes)
      {
        MFEM_VERIFY(attr > 0 && attr <= bdr_attr_max,
                    "Port boundary attribute tags must be non-negative and correspond to "
                    "boundaries in the mesh!");
        MFEM_VERIFY(bdr_attr_marker[attr - 1],
                    "Unknown port boundary attribute " << attr << "!");
        MFEM_VERIFY(!data.active || !port_marker[attr - 1],
                    "Boundary attribute is assigned to more than one wave port!");
        port_marker[attr - 1] = 1;
      }
    }
  }

  // List of all boundaries which will be marked as essential (Dirichlet) for the purposes
  // of computing wave port modes: PEC and AuxPEC surfaces. Other wave ports are also marked
  // as Dirichlet in case two wave ports are touching and share one or more edges.
  // Impedance, conductivity, and absorbing BCs are handled through their respective
  // boundary operators in the eigenvalue problem.
  mfem::Array<int> dbc_bcs;
  dbc_bcs.Reserve(static_cast<int>(boundaries.pec.attributes.size() +
                                   boundaries.auxpec.attributes.size()));
  for (auto attr : boundaries.pec.attributes)
  {
    if (attr <= 0 || attr > bdr_attr_max)
    {
      continue;
    }
    dbc_bcs.Append(attr);
  }
  for (auto attr : boundaries.auxpec.attributes)
  {
    if (attr <= 0 || attr > bdr_attr_max)
    {
      continue;
    }
    dbc_bcs.Append(attr);
  }
  // If user accidentally specifies a surface as both "PEC" and "WavePortPEC", this is fine
  // so allow for duplicates in the attribute list.
  dbc_bcs.Sort();
  dbc_bcs.Unique();

  // Set up wave port data structures.
  for (const auto &[idx, data] : boundaries.waveport)
  {
    mfem::Array<int> port_dbc_bcs(dbc_bcs);
    for (const auto &[other_idx, other_data] : boundaries.waveport)
    {
      if (other_idx == idx || !other_data.active)
      {
        continue;
      }
      for (auto attr : other_data.attributes)
      {
        if (std::ranges::binary_search(data.attributes, attr))
        {
          continue;
        }
        port_dbc_bcs.Append(attr);
      }
    }
    port_dbc_bcs.Sort();
    port_dbc_bcs.Unique();
    ports.try_emplace(idx, data, boundaries, domains, problem_type, solver.linear, units,
                      mat_op, nd_fespace, h1_fespace, port_dbc_bcs);
  }
  if (mat_op.HasWaveVector() && !ports.empty())
  {
    // The mode of a port which continues in the neighboring cells depends on the component
    // of the Floquet wave vector in this direction, which the mode solve does not include.
    const PeriodicContinuation continuation(h1_fespace);
    std::vector<int> no_phase, no_component;
    for (auto &[idx, data] : ports)
    {
      if (data.second_order_farfield_edges)
      {
        no_phase.push_back(idx);
        continue;
      }
      auto boundary = continuation.Unfold(data.GetAttrList());
      if (HasComponent(mat_op.GetWaveVector(), boundary.continued))
      {
        no_component.push_back(idx);
      }
      data.SetUpFloquetPhase(std::move(boundary));
    }
    if (!no_phase.empty())
    {
      Mpi::Warning(
          "The wave ports {} do not include the phase of the Floquet wave vector: it "
          "is not supported for ports which touch second-order absorbing "
          "boundaries!\n",
          fmt::join(no_phase, ", "));
    }
    if (!no_component.empty())
    {
      Mpi::Warning(
          "The wave ports {} continue across periodic boundaries in a direction in "
          "which the Floquet wave vector has a component: their modes are calculated "
          "without this component!\n",
          fmt::join(no_component, ", "));
    }
  }
  MFEM_VERIFY(
      ports.empty() || problem_type == ProblemType::DRIVEN ||
          problem_type == ProblemType::EIGENMODE,
      "Wave port boundaries are only available for frequency domain driven simulations!");
}

void WavePortOperator::PrintBoundaryInfo(const Units &units, const mfem::ParMesh &mesh)
{
  if (ports.empty())
  {
    return;
  }
  fmt::memory_buffer buffer{};
  auto out = fmt::appender{buffer};

  // Print out BC info for all active port attributes.
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    for (auto attr : data.GetAttrList())
    {
      fmt::format_to(
          out, " {:d}: Index = {:d}, mode = {:d}, d = {:.3e} m,  n = ({:+.1f})\n", attr,
          idx, data.mode_idx, units.Dimensionalize<Units::ValueType::LENGTH>(data.d_offset),
          fmt::join(data.port_normal, ","));
    }
  }
  if (buffer.size() > 0)
  {
    Mpi::Print("\nConfiguring Robin impedance BC for wave ports at attributes:\n");
    Mpi::Print("{}", fmt::to_string(buffer));
    buffer.clear();
  }

  // Print some information for excited wave ports.
  for (const auto &[idx, data] : ports)
  {
    if (!data.HasExcitation())
    {
      continue;
    }
    for (auto attr : data.GetAttrList())
    {
      fmt::format_to(out, " {:d}: Index = {:d}\n", attr, idx);
    }
  }
  if (buffer.size() > 0)
  {
    Mpi::Print("\nConfiguring wave port excitation source term at attributes:\n");
    Mpi::Print("{}", fmt::to_string(buffer));
  }
}

const WavePortData &WavePortOperator::GetPort(int idx) const
{
  auto it = ports.find(idx);
  MFEM_VERIFY(it != ports.end(), "Unknown wave port index requested!");
  return it->second;
}

void WavePortOperator::ConfigureReducedModelTraining(std::size_t max_samples,
                                                     std::size_t num_excitations,
                                                     bool synthesis_seed)
{
  for (auto &[idx, data] : ports)
  {
    data.ConfigureReducedModelTraining(max_samples, num_excitations, synthesis_seed);
  }
}

void WavePortOperator::EnableReducedModel(double adaptive_tol)
{
  if (ports.empty())
  {
    return;
  }
  Mpi::Print("\nEnabling guarded reduced wave-port models after adaptive offline "
             "training:\n");
  for (auto &[idx, data] : ports)
  {
    data.EnableReducedModel(adaptive_tol);
    const auto stats = data.GetReducedModelStats();
    Mpi::Print(" Port {:d}: basis/cap = {:d}/{:d}, backward tolerance = {:.3e}\n", idx,
               stats.offline_basis_rank, stats.online_basis_cap,
               data.GetReducedTolerance());
  }
}

void WavePortOperator::PrintReducedModelStats() const
{
  if (ports.empty())
  {
    return;
  }
  Mpi::Print("\nWave-port reduced model statistics:\n");
  for (const auto &[idx, data] : ports)
  {
    const auto stats = data.GetReducedModelStats();
    Mpi::Print(" Port {:d}: basis/cap = {:d}/{:d}, reduced/exact = {:d}/{:d}, "
               "fallbacks = {:d}, worst residual = {:.3e}\n",
               idx, data.GetReducedBasisSize(), stats.online_basis_cap,
               stats.reduced_solves, stats.exact_solves, stats.fallbacks,
               stats.worst_residual);
    if (stats.over_basis_limit)
    {
      Mpi::Print(
          "  exact solves only: the basis is larger than {:d} = {:.1f}√N vectors for "
          "N = {:d} port unknowns\n",
          stats.basis_limit, WAVEPORT_REDUCED_BASIS_LIMIT_FACTOR,
          data.GlobalTrueNDSize() + data.GlobalTrueH1Size());
    }
  }
}

mfem::Array<int> WavePortOperator::GetAttrList() const
{
  mfem::Array<int> attr_list;
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    attr_list.Append(data.GetAttrList());
  }
  return attr_list;
}

void WavePortOperator::Initialize(double omega)
{
  bool init = false, first = true;
  for (const auto &[idx, data] : ports)
  {
    init = init || (data.omega0 != omega);
    first = first && (data.omega0 == 0.0);
  }
  if (!init)
  {
    return;
  }
  BlockTimer bt(Timer::WAVE_PORT);
  if (!suppress_output)
  {
    Mpi::Print(
        "\nCalculating boundary modes at wave ports for ω/2π = {:.3e} GHz ({:.3e})\n",
        omega * fc / (2.0 * std::numbers::pi), omega);
  }
  for (auto &[idx, data] : ports)
  {
    data.Initialize(omega);
    if (!suppress_output)
    {
      if (first)
      {
        Mpi::Print(" Number of global unknowns for port {:d}:\n"
                   "  H1: {:d}, ND: {:d}\n",
                   idx, data.GlobalTrueH1Size(), data.GlobalTrueNDSize());
      }
      if (data.HasVoltageCoords())
      {
        const auto Z_pv = data.GetCharacteristicImpedance() * electromagnetics::Z0_;
        Mpi::Print(
            " Port {:d}, mode {:d}: kₙ = {:.3e}{:+.3e}i m⁻¹, Z_PV = {:.3e}{:+.3e}i Ω\n",
            idx, data.mode_idx, data.kn0.real() * kc, data.kn0.imag() * kc, Z_pv.real(),
            Z_pv.imag());
      }
      else
      {
        Mpi::Print(" Port {:d}, mode {:d}: kₙ = {:.3e}{:+.3e}i m⁻¹\n", idx, data.mode_idx,
                   data.kn0.real() * kc, data.kn0.imag() * kc);
      }
    }
  }
}

void WavePortOperator::AddExtraSystemBdrCoefficients(double omega,
                                                     MaterialPropertyCoefficient &fbr,
                                                     MaterialPropertyCoefficient &fbi)
{
  // Real-ω wave-port BC (driven path). The contribution looks a lot like the lumped port
  // boundary, except the iω / Z_s coefficient goes to i·k_n / μ where k_n is specific to
  // the port mode at the operating frequency. The full complex k_n = β + iα is used, so
  // that the port is matched to its mode also when the mode is lossy (finite-conductivity,
  // impedance, or lossy dielectric port cross-sections): i·(β + iα) = −α + iβ puts the
  // line attenuation −α·M on the real part (fbr) and the propagating term β·M on the
  // imaginary part (fbi), as in the complex-ω overload below.
  Initialize(omega);
  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    AddBoundaryMassBdrCoefficients(idx, fbr, -data.kn0.imag());
    AddBoundaryMassBdrCoefficients(idx, fbi, data.kn0.real());
  }
}

void WavePortOperator::AddExtraSystemBdrCoefficients(std::complex<double> omega,
                                                     MaterialPropertyCoefficient &fbr,
                                                     MaterialPropertyCoefficient &fbi)
{
  // Complex-ω wave-port BC for the eigenmode nonlinear solve. The system contribution is
  // A2_wp = i·k_n(ω)·M_{μ⁻¹,p} with the EXACT complex k_n(ω) from the cross-section EVP
  // solved at the genuinely complex eigenvalue (ω = -i·λ). For k_n = β + iα, expanding
  // i·(β + iα) = −α + iβ puts the line-attenuation term −α·M on the real slot (fbr) and
  // the propagating term β·M on the imaginary slot (fbi). SolveKnComplex is
  // independent of the cached real-ω state (omega0/kn0/port_E0t), so the real-ω
  // driven/postpro state is preserved. For real ω (imag = 0, α from cross-section loss)
  // this matches the double overload.
  for (auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    const std::complex<double> kn = data.SolveKnComplex(omega);
    AddBoundaryMassBdrCoefficients(idx, fbr, -kn.imag());
    AddBoundaryMassBdrCoefficients(idx, fbi, kn.real());
  }
}

void WavePortOperator::AddExtraSystemBdrCoefficients(
    const std::vector<std::pair<int, std::complex<double>>> &port_kn,
    MaterialPropertyCoefficient &fbr, MaterialPropertyCoefficient &fbi) const
{
  // As the overload above, with the given k_n(ω) of each port.
  for (const auto &[idx, kn] : port_kn)
  {
    AddBoundaryMassBdrCoefficients(idx, fbr, -kn.imag());
    AddBoundaryMassBdrCoefficients(idx, fbi, kn.real());
  }
}

void WavePortOperator::AddBoundaryMassBdrCoefficients(int port_idx,
                                                      MaterialPropertyCoefficient &fb) const
{
  AddBoundaryMassBdrCoefficients(port_idx, fb, 1.0);
}

void WavePortOperator::AddBoundaryMassBdrCoefficients(int port_idx,
                                                      MaterialPropertyCoefficient &fb,
                                                      double scale) const
{
  // Per-port μ⁻¹ boundary mass coefficient with optional scalar scaling. Pulling this out
  // of AddExtraSystemBdrCoefficients gives the reduced-order model access to the
  // ω-independent operator separately from its per-ω scaling k_n(ω).
  auto it = ports.find(port_idx);
  if (it == ports.end())
  {
    return;
  }
  // This helper exposes the unit boundary mass independently of whether the Robin
  // termination is active. AddExtraSystemBdrCoefficients performs the Active check before
  // calling it, while circuit synthesis also needs the mass of an inactive-but-included
  // port to normalize its node and compute reference data.
  const auto &data = it->second;
  const MaterialOperator &mat_op = data.mat_op;
  // The inverse permeability of the cross-section rotated by 90 degrees about the port
  // normal, that of the in-plane magnetic field of the mode.
  MaterialPropertyCoefficient muinv_func(
      mat_op.GetBdrAttributeToMaterial(),
      mode_assembly::GetTransverseInvPermeability(mat_op.GetInvPermeability(),
                                                  &data.port_normal));
  muinv_func.RestrictCoefficient(mat_op.GetCeedBdrAttributes(data.GetAttrList()));
  fb.AddCoefficient(muinv_func.GetAttributeToMaterial(), muinv_func.GetMaterialProperties(),
                    scale);
}

std::complex<double> WavePortOperator::GetWavePortKn(int port_idx, double omega)
{
  auto it = ports.find(port_idx);
  MFEM_VERIFY(it != ports.end(),
              "GetWavePortKn called with unknown port index " << port_idx << "!");
  it->second.Initialize(omega);
  return it->second.kn0;
}

std::complex<double> WavePortOperator::GetWavePortKnComplex(int port_idx,
                                                            std::complex<double> omega)
{
  auto it = ports.find(port_idx);
  MFEM_VERIFY(it != ports.end(),
              "GetWavePortKnComplex called with unknown port index " << port_idx << "!");
  return it->second.SolveKnComplex(omega);
}

void WavePortOperator::AddExcitationBdrCoefficients(int excitation_idx, double omega,
                                                    SumVectorCoefficient &fbr,
                                                    SumVectorCoefficient &fbi)
{
  // Re/Im{-U_inc} = Re/Im{+2 (-iω) n x H_inc}, which is a function of E_inc as computed by
  // the modal solution (stored as a grid function and coefficient during initialization).
  // The incident wave is sqrt(2) times the unit-overlap port mode so that it carries unit
  // time-averaged power (see GetExcitationPower and GetSParameter).
  Initialize(omega);
  const double amplitude = 2.0 * omega * electromagnetics::UnitPowerAmplitude(true);
  for (const auto &[idx, data] : ports)
  {
    if (data.excitation != excitation_idx)
    {
      continue;
    }
    fbr.AddCoefficient(data.GetModeExcitationCoefficientImag(), amplitude);
    fbi.AddCoefficient(data.GetModeExcitationCoefficientReal(), -amplitude);
  }
}

void WavePortOperator::AddExcitationEdgeIntegrators(int excitation_idx, double omega,
                                                    mfem::LinearForm &rhs_r,
                                                    mfem::LinearForm &rhs_i,
                                                    mfem::Array<int> &marker)
{
  // The term of the excited ports along their edges on second-order absorbing boundaries,
  // with the amplitude of AddExcitationBdrCoefficients.
  Initialize(omega);
  const double amplitude = 2.0 * omega * electromagnetics::UnitPowerAmplitude(true);
  for (const auto &[idx, data] : ports)
  {
    if (data.excitation != excitation_idx)
    {
      continue;
    }
    if (auto edge_r = data.GetModeEdgeIntegrator(true, amplitude))
    {
      rhs_r.AddBoundaryIntegrator(edge_r.release(), marker);
      rhs_i.AddBoundaryIntegrator(data.GetModeEdgeIntegrator(false, -amplitude).release(),
                                  marker);
    }
  }
}

mfem::Array<int> WavePortOperator::GetExcitationBdrMarker(int excitation_idx) const
{
  mfem::Array<int> marker;
  for (const auto &[idx, data] : ports)
  {
    if (data.excitation != excitation_idx)
    {
      continue;
    }
    const auto &port_marker = data.GetAttrMarker();
    if (marker.Size() == 0)
    {
      marker = port_marker;
      continue;
    }
    MFEM_ASSERT(marker.Size() == port_marker.Size(), "Inconsistent wave port markers!");
    for (int i = 0; i < marker.Size(); i++)
    {
      marker[i] |= port_marker[i];
    }
  }
  return marker;
}

namespace
{

// Assemble s = ∫_Γ φ·(n×H_mode) on the parent ND true-dof space from an n×H coefficient
// pair, the same n×H the excitation injects (GetModeExcitationCoefficient), so the enforced
// BC, excitation, normalization, and S-projection share one modal calibration. Essential
// (PEC) dofs are eliminated to match the system operator. The boundary integration is
// restricted to the port boundary attributes, where the coefficient is nonzero.
std::unique_ptr<ComplexVector>
AssembleNxHVector(FiniteElementSpace &nd_fespace, const mfem::Array<int> &nd_dbc_tdof_list,
                  const mfem::Array<int> &attr_marker, mfem::VectorCoefficient &cr,
                  mfem::VectorCoefficient &ci,
                  std::unique_ptr<mfem::LinearFormIntegrator> edge_r = nullptr,
                  std::unique_ptr<mfem::LinearFormIntegrator> edge_i = nullptr)
{
  auto s = std::make_unique<ComplexVector>(nd_fespace.GetTrueVSize());
  s->UseDevice(true);
  *s = 0.0;
  mfem::Array<int> marker(attr_marker);
  for (auto [c, tv, edge] :
       {std::tuple{&cr, &s->Real(), &edge_r}, std::tuple{&ci, &s->Imag(), &edge_i}})
  {
    mfem::LinearForm lf(&nd_fespace.Get());
    lf.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(*c), marker);
    if (*edge)
    {
      lf.AddBoundaryIntegrator(edge->release(), marker);
    }
    lf.UseFastAssembly(false);
    lf.UseDevice(false);
    lf.Assemble();
    lf.UseDevice(true);
    nd_fespace.GetProlongationMatrix()->AddMultTranspose(lf, *tv);
  }
  linalg::SetSubVector(s->Real(), nd_dbc_tdof_list, 0.0);
  linalg::SetSubVector(s->Imag(), nd_dbc_tdof_list, 0.0);
  return s;
}

// Wrap the assembled rank-1 terms as the modal-correction operator, or nullptr if none.
std::unique_ptr<ComplexOperator> BuildModalCorrectionOperator(
    const std::vector<WavePortOperator::ModalCorrectionTerm> &terms,
    FiniteElementSpace &nd_fespace)
{
  if (terms.empty())
  {
    return nullptr;
  }
  // The vectors w of the terms g s wᵀ only project: they follow as terms without weight.
  std::vector<const ComplexVector *> s;
  std::vector<std::complex<double>> g;
  std::vector<int> port, partner;
  for (const auto &term : terms)
  {
    partner.push_back(static_cast<int>(s.size()));
    s.push_back(term.s.get());
    g.push_back(term.g);
    port.push_back(term.port);
  }
  for (std::size_t k = 0; k < terms.size(); k++)
  {
    if (terms[k].w)
    {
      partner[k] = static_cast<int>(s.size());
      partner.push_back(partner[k]);
      s.push_back(terms[k].w.get());
      g.push_back(0.0);
      port.push_back(terms[k].port);
    }
  }
  return std::make_unique<WavePortModalCorrection>(
      nd_fespace.GetComm(), nd_fespace.GetTrueVSize(), s, g, port, partner);
}

}  // namespace

std::vector<WavePortOperator::ModalCorrectionTerm>
WavePortOperator::GetModalCorrectionTerms(double omega, FiniteElementSpace &nd_fespace,
                                          const mfem::Array<int> &nd_dbc_tdof_list)
{
  // Assemble the modal correction W = Σ_ports (W_full − W_scalar) over the active wave
  // ports. Needs the current per-port modes and reactions, so refresh them.
  Initialize(omega);
  std::vector<ModalCorrectionTerm> terms;

  for (const auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    // The reaction R = sᵀe is generically nonzero for a propagating mode, but can vanish
    // for an evanescent/degenerate mode. Skip the correction for such a port (falling back
    // to the scalar-admittance baseline) rather than dividing by zero.
    if (!(std::abs(data.modal_reaction) > 0.0) ||
        !(std::abs(data.modal_reaction_scalar) > 0.0))
    {
      Mpi::Warning(
          nd_fespace.GetComm(),
          "Wave port {:d} has zero modal reaction; skipping its modal correction!\n", idx);
      continue;
    }
    // W_port = W_full − W_scalar = (−iω/R_full) s_full s_fullᵀ − (−iω/R_scalar) s_scalar
    // s_scalarᵀ. Added to the sparse local mass i·k_n·M (whose modal action equals W_scalar
    // e_mode), the port sees the full modal n×H on its own mode: a matched port satisfies
    // (i·k_n·M + W_port) e_mode = −iω·s_full, consistent with the −2iω·s_full excitation.
    // For a TEM mode s_full=s_scalar and R_full=R_scalar, so W_port ≡ 0 (baseline
    // preserved).
    auto cr = data.GetModeExcitationCoefficientReal(/*include_gradient=*/true);
    auto ci = data.GetModeExcitationCoefficientImag(/*include_gradient=*/true);
    terms.push_back({AssembleNxHVector(nd_fespace, nd_dbc_tdof_list, data.GetAttrMarker(),
                                       *cr, *ci, data.GetModeEdgeIntegrator(false, 1.0),
                                       data.GetModeEdgeIntegrator(true, 1.0)),
                     std::complex<double>(0.0, -omega) / data.modal_reaction, idx});
    auto cr_s = data.GetModeExcitationCoefficientReal(/*include_gradient=*/false);
    auto ci_s = data.GetModeExcitationCoefficientImag(/*include_gradient=*/false);
    terms.push_back({AssembleNxHVector(nd_fespace, nd_dbc_tdof_list, data.GetAttrMarker(),
                                       *cr_s, *ci_s),
                     std::complex<double>(0.0, omega) / data.modal_reaction_scalar, idx});
    if (data.floquet_phase)
    {
      // The two vectors above are sources. Their projections have the opposite phase.
      for (const bool full : {true, false})
      {
        auto wr = data.GetModeExcitationCoefficientReal(full, -1);
        auto wi = data.GetModeExcitationCoefficientImag(full, -1);
        terms[terms.size() - (full ? 2 : 1)].w =
            AssembleNxHVector(nd_fespace, nd_dbc_tdof_list, data.GetAttrMarker(), *wr, *wi);
      }
    }
  }
  return terms;
}

std::unique_ptr<ComplexVector>
WavePortOperator::GetModeExcitationVector(int port_idx, double omega,
                                          FiniteElementSpace &nd_fespace,
                                          const mfem::Array<int> &nd_dbc_tdof_list)
{
  Initialize(omega);
  auto it = ports.find(port_idx);
  MFEM_VERIFY(it != ports.end(), "Unknown wave port index " << port_idx << "!");
  MFEM_VERIFY(it->second.active, "Cannot assemble mode vector for an inactive wave port!");
  auto cr = it->second.GetModeExcitationCoefficientReal(/*include_gradient=*/true);
  auto ci = it->second.GetModeExcitationCoefficientImag(/*include_gradient=*/true);
  return AssembleNxHVector(nd_fespace, nd_dbc_tdof_list, it->second.GetAttrMarker(), *cr,
                           *ci, it->second.GetModeEdgeIntegrator(false, 1.0),
                           it->second.GetModeEdgeIntegrator(true, 1.0));
}

WavePortData::ModalShape
WavePortData::AssembleModalShape(const ModeSolve &mode, FiniteElementSpace &nd_fespace,
                                 const mfem::Array<int> &nd_dbc_tdof_list)
{
  // The field of the mode, back-transformed from its eigenvector (Eₙ = ẽₙ/(i·kₙ)) on the
  // port_comm ranks; zero size elsewhere, where the scatter and the sums below still take
  // part. The raw reactions are paired with the n×H vectors of this same field, so the
  // arbitrary EVP scale/phase of the mode cancels in W = (−iω/R) s sᵀ.
  MFEM_ASSERT(mode.converged, "The modal shape needs a converged mode!");
  ModalShape shape;
  GridFunction Et(*port_nd_fespace, true), En(*port_h1_fespace, true);
  const int nd = port_nd_fespace->GetTrueVSize();
  const int h1 = port_h1_fespace->GetTrueVSize();
  const MPI_Comm comm = port_mesh->GetComm();
  const auto &port_submesh = static_cast<const mfem::ParSubMesh &>(port_mesh->Get());
  ComplexVector e(mode.e), et_view, en_view;
  mode_assembly::ApplyVDBackTransform(e, mode.kn, nd, h1, et_view, en_view);
  DistributeModeField(e, nd, h1, Et, En);
  std::complex<double> R[2];
  R[0] = AssembleReaction<true>(Et, En, mat_op, port_submesh, submesh_parent_elems, mode.kn,
                                mode.omega, port_nd_fespace->Get(), comm);
  R[1] = AssembleReaction<false>(Et, En, mat_op, port_submesh, submesh_parent_elems,
                                 mode.kn, mode.omega, port_nd_fespace->Get(), comm);
  if (second_order_farfield_edges)
  {
    // The term along the edges on second-order absorbing boundaries of the full form.
    mfem::Vector sr(port_nd_fespace->Get().GetVSize()), si(sr.Size());
    sr = 0.0;
    si = 0.0;
    AddModeEdgeForms(Et, En, mode.kn, mode.omega, sr, si);
    std::complex<double> R_edge = {sr * Et.Real() - si * Et.Imag(),
                                   sr * Et.Imag() + si * Et.Real()};
    Mpi::GlobalSum(1, &R_edge, comm);
    R[0] += R_edge;
  }
  shape.R_full = R[0];
  shape.R_scalar = R[1];
  if (!(std::abs(R[0]) > 0.0) || !(std::abs(R[1]) > 0.0))
  {
    return shape;
  }
  auto Assemble = [&](bool full, int phase_sign)
  {
    const auto wave = floquet_phase.GetWave(mode.omega.real(), phase_sign);
    auto cr = MakeModeHCoefficient<ValueType::REAL>(full, attr_list, Et, En, mat_op,
                                                    port_submesh, submesh_parent_elems,
                                                    mode.kn, mode.omega, wave);
    auto ci = MakeModeHCoefficient<ValueType::IMAG>(full, attr_list, Et, En, mat_op,
                                                    port_submesh, submesh_parent_elems,
                                                    mode.kn, mode.omega, wave);
    return AssembleNxHVector(
        nd_fespace, nd_dbc_tdof_list, attr_marker, *cr, *ci,
        full ? GetModeEdgeIntegrator(Et, En, mode.kn, mode.omega, false) : nullptr,
        full ? GetModeEdgeIntegrator(Et, En, mode.kn, mode.omega, true) : nullptr);
  };
  shape.s_full = Assemble(true, 1);
  shape.s_scalar = Assemble(false, 1);
  if (floquet_phase)
  {
    shape.w_full = Assemble(true, -1);
    shape.w_scalar = Assemble(false, -1);
  }
  return shape;
}

WavePortOperator::ComplexPortContribution
WavePortOperator::EvaluateComplex(std::complex<double> omega, bool modal,
                                  FiniteElementSpace &nd_fespace,
                                  const mfem::Array<int> &nd_dbc_tdof_list)
{
  // Complex-ω contribution for the eigenmode path. Does not call Initialize (ω is
  // complex): the mode of each port is recomputed at ω, and both its k_n and its modal
  // correction come from that one solve. The two rank-1 terms of W_full − W_scalar are
  // (−iω/R_full) s_full s_fullᵀ and −(−iω/R_scalar) s_scalar s_scalarᵀ, exactly as the
  // real-ω baseline but at complex ω, so W tracks the true mode shape at ω instead of
  // freezing it at ω0.
  ComplexPortContribution contribution;
  std::vector<ModalCorrectionTerm> terms;
  for (auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    const auto mode = data.SolveComplexMode(omega);
    if (!mode.converged)
    {
      return {false, idx, mode.num_converged, data.mode_idx, {}, nullptr};
    }
    contribution.kn.emplace_back(idx, mode.kn);
    if (!modal)
    {
      continue;
    }
    // Activity is decided from the recomputed complex reactions, not the frozen real-ω
    // reference state.
    auto smp = SamplePortModalCorrection(data, mode, nd_fespace, nd_dbc_tdof_list);
    if (smp.active)
    {
      terms.push_back({std::move(smp.s_full), smp.g_full, idx, std::move(smp.w_full)});
      terms.push_back(
          {std::move(smp.s_scalar), smp.g_scalar, idx, std::move(smp.w_scalar)});
    }
  }
  contribution.W = BuildModalCorrectionOperator(terms, nd_fespace);
  return contribution;
}

WavePortOperator::ModalCorrectionSample WavePortOperator::SamplePortModalCorrection(
    WavePortData &data, const WavePortData::ModeSolve &mode, FiniteElementSpace &nd_fespace,
    const mfem::Array<int> &nd_dbc_tdof_list)
{
  // The two rank-1 terms of W_full − W_scalar are (−iω/R_full) s_full s_fullᵀ and
  // +(iω/R_scalar) s_scalar s_scalarᵀ, from the full and scalar-admittance n×H of the mode
  // at ω and the raw reactions of the same field. Gate on these recomputed reactions, not
  // the frozen real-ω reference members (which can spuriously disable the correction at a
  // cutoff/degenerate reference).
  ModalCorrectionSample smp;
  auto shape = data.AssembleModalShape(mode, nd_fespace, nd_dbc_tdof_list);
  if (!shape.s_full)
  {
    return smp;
  }
  smp.s_full = std::move(shape.s_full);
  smp.s_scalar = std::move(shape.s_scalar);
  smp.w_full = std::move(shape.w_full);
  smp.w_scalar = std::move(shape.w_scalar);
  smp.g_full = std::complex<double>(0.0, -1.0) * mode.omega / shape.R_full;
  smp.g_scalar = std::complex<double>(0.0, 1.0) * mode.omega / shape.R_scalar;
  smp.active = true;
  return smp;
}

std::unique_ptr<ComplexOperator>
WavePortOperator::GetModalCorrectionOperator(double omega, FiniteElementSpace &nd_fespace,
                                             const mfem::Array<int> &nd_dbc_tdof_list)
{
  auto terms = GetModalCorrectionTerms(omega, nd_fespace, nd_dbc_tdof_list);
  return BuildModalCorrectionOperator(terms, nd_fespace);
}

std::vector<int>
WavePortOperator::GetModalCorrectionSynthesisPorts(double omega_ref,
                                                   FiniteElementSpace &nd_fespace,
                                                   const mfem::Array<int> &nd_dbc_tdof_list)
{
  // Enumerate the ports whose modal correction is active at the band. Initialize once at
  // ω_ref and, per port, skip TE/TEM modes where s_full ≈ s_scalar (Eₙ ≈ 0, and no edges on
  // second-order absorbing boundaries, whose term only s_full has) so synthesis stays
  // exactly at baseline there. The per-ω vectors are recomputed later by
  // SampleModalCorrectionVectors; this only decides which ports participate.
  Initialize(omega_ref);
  std::vector<int> port_idxs;
  for (auto &[idx, data] : ports)
  {
    if (!data.active)
    {
      continue;
    }
    if (!(std::abs(data.modal_reaction) > 0.0) ||
        !(std::abs(data.modal_reaction_scalar) > 0.0) || !(std::abs(data.kn0) > 0.0))
    {
      Mpi::Warning(nd_fespace.GetComm(),
                   "Wave port {:d} has zero modal reaction; skipping its modal correction "
                   "in synthesis!\n",
                   idx);
      continue;
    }
    auto cr = data.GetModeExcitationCoefficientReal(/*include_gradient=*/true);
    auto ci = data.GetModeExcitationCoefficientImag(/*include_gradient=*/true);
    auto s_full = AssembleNxHVector(nd_fespace, nd_dbc_tdof_list, data.GetAttrMarker(), *cr,
                                    *ci, data.GetModeEdgeIntegrator(false, 1.0),
                                    data.GetModeEdgeIntegrator(true, 1.0));
    auto cr_s = data.GetModeExcitationCoefficientReal(/*include_gradient=*/false);
    auto ci_s = data.GetModeExcitationCoefficientImag(/*include_gradient=*/false);
    auto s_scalar =
        AssembleNxHVector(nd_fespace, nd_dbc_tdof_list, data.GetAttrMarker(), *cr_s, *ci_s);
    const double norm_full = linalg::Norml2(nd_fespace.GetComm(), *s_full);
    s_full->Add(std::complex<double>(-1.0, 0.0), *s_scalar);
    if (norm_full == 0.0 ||
        linalg::Norml2(nd_fespace.GetComm(), *s_full) <= 1.0e-9 * norm_full)
    {
      continue;
    }
    port_idxs.push_back(idx);
  }
  return port_idxs;
}

WavePortOperator::ModalCorrectionSample
WavePortOperator::SampleModalCorrectionVectors(int port_idx, std::complex<double> omega,
                                               FiniteElementSpace &nd_fespace,
                                               const mfem::Array<int> &nd_dbc_tdof_list)
{
  auto it = ports.find(port_idx);
  MFEM_VERIFY(it != ports.end(),
              "SampleModalCorrectionVectors called with unknown port index " << port_idx
                                                                             << "!");
  const auto mode = it->second.SolveComplexMode(omega);
  MFEM_VERIFY(mode.converged, "Wave port eigensolver did not converge at complex ω = "
                                  << omega << " (" << mode.num_converged << " of "
                                  << it->second.mode_idx << " modes)!");
  return SamplePortModalCorrection(it->second, mode, nd_fespace, nd_dbc_tdof_list);
}

}  // namespace palace
