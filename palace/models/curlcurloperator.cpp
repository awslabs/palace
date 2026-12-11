// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "curlcurloperator.hpp"

#include <algorithm>
#include <set>
#include "fem/bilinearform.hpp"
#include "fem/coefficient.hpp"
#include "fem/integrator.hpp"
#include "fem/lumpedelement.hpp"
#include "fem/mesh.hpp"
#include "fem/multigrid.hpp"
#include "fem/shapederivativeform.hpp"
#include "linalg/hypre.hpp"
#include "linalg/rap.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/prettyprint.hpp"

namespace palace
{

namespace
{

// ±1 aligning the boundary-face normal with the flux loop direction. A hole aperture is an
// *internal* surface, whose face orientations the mesh need not make consistent
// (EnsureNCMesh scrambles them, and some generators emit them mixed), which would otherwise
// make c measure only part of the aperture. Matches ComputeFluxThroughSurface's
// DIRECTION_BASED convention.
class FluxOrientationCoefficient : public mfem::Coefficient
{
private:
  const mfem::Vector dir;
  mutable mfem::Vector nor;

public:
  FluxOrientationCoefficient(const std::vector<double> &d, int sdim)
    : dir(const_cast<double *>(d.data()), sdim), nor(sdim)
  {
    MFEM_VERIFY(static_cast<int>(d.size()) >= sdim,
                "London flux loop direction must have " << sdim << " components!");
  }

  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    T.SetIntPoint(&ip);
    mfem::CalcOrtho(T.Jacobian(), nor);
    return (nor * dir < 0.0) ? -1.0 : 1.0;
  }
};

// Whether an edge or face of the film is also one of an element of a London domain.
bool FilmTouchesLondonDomain(const FiniteElementSpace &nd_fespace,
                             const MaterialOperator &mat_op,
                             const std::vector<int> &film_attributes)
{
  if (!mat_op.HasLondonDepth())
  {
    return false;
  }
  const auto &mesh = nd_fespace.GetParMesh();
  mfem::Vector london(nd_fespace.GetVSize());
  london.UseDevice(false);
  london = 0.0;
  mfem::Array<int> dofs;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    if (mat_op.GetInvLondonDepth(mesh.GetAttribute(e)).MaxMaxNorm() > 0.0)
    {
      nd_fespace.Get().GetElementDofs(e, dofs);
      for (int d : dofs)
      {
        london((d >= 0) ? d : -1 - d) = 1.0;
      }
    }
  }
  // |P|ᵀ on the host, so that a true DOF of an element on another process is counted.
  const auto &P = *nd_fespace.Get().Dof_TrueDof_Matrix();
  mfem::Vector london_t(P.Width());
  london_t.UseDevice(false);
  P.AbsMultTranspose(1.0, london, 0.0, london_t);
  mfem::Array<int> film_attr(const_cast<int *>(film_attributes.data()),
                             static_cast<int>(film_attributes.size()));
  mfem::Array<int> film_tdofs;
  nd_fespace.GetEssentialTrueDofs(mesh::BdrAttrToMarker(mesh, film_attr, true), film_tdofs);
  int touch = 0;
  for (int t : film_tdofs)
  {
    touch += (london_t(t) > 0.0);
  }
  Mpi::GlobalSum(1, &touch, mesh.GetComm());
  return touch > 0;
}

}  // namespace

CurlCurlOperator::CurlCurlOperator(const config::BoundaryData &boundaries,
                                   const config::SolverData &solver,
                                   const std::vector<config::MaterialData> &materials,
                                   ProblemType problem_type, const Units &units,
                                   const std::vector<std::unique_ptr<Mesh>> &mesh)
  : print_hdr(true),
    dbc_attr(SetUpBoundaryProperties(boundaries.pec, boundaries.fluxloop,
                                     boundaries.superconductor, *mesh.back())),
    nd_fecs(fem::ConstructFECollections<mfem::ND_FECollection>(
        solver.order, mesh.back()->Dimension(), solver.linear.mg_max_levels,
        solver.linear.mg_coarsening, false)),
    h1_fecs(fem::ConstructFECollections<mfem::H1_FECollection>(
        solver.order, mesh.back()->Dimension(), solver.linear.mg_max_levels,
        solver.linear.mg_coarsening, false)),
    rt_fec(std::make_unique<mfem::RT_FECollection>(solver.order - 1,
                                                   mesh.back()->Dimension())),
    nd_fespaces(fem::ConstructFiniteElementSpaceHierarchy<mfem::ND_FECollection>(
        solver.linear.mg_max_levels, mesh, nd_fecs, &dbc_attr, &dbc_tdof_lists)),
    h1_fespaces(fem::ConstructFiniteElementSpaceHierarchy<mfem::H1_FECollection>(
        solver.linear.mg_max_levels, mesh, h1_fecs)),
    rt_fespace(*mesh.back(), rt_fec.get()),
    mat_op(materials, boundaries.periodic, problem_type, *mesh.back()),
    surf_j_op(boundaries.current, *mesh.back()),
    sc_sheet_op(boundaries.superconductor, boundaries.cracked_attributes, units, mat_op,
                *mesh.back()),
    london_pc_shift_(solver.linear.london_pc_shift),
    mg_smooth_aux_(solver.linear.mg_smooth_aux > 0)
{
  // In 2D, curl maps H(curl) → L2 (scalar), so add an L2 space for B = curl A.
  if (mesh.back()->Dimension() == 2)
  {
    l2_curl_fec = std::make_unique<mfem::L2_FECollection>(
        solver.order - 1, mesh.back()->Dimension(), mfem::BasisType::GaussLegendre,
        mfem::FiniteElement::INTEGRAL);
    l2_curl_fespace = std::make_unique<FiniteElementSpace>(*mesh.back(), l2_curl_fec.get());
  }

  // Finalize setup.
  CheckBoundaryProperties();
  SetUpBrokenSpaces();

  // Print essential BC information.
  if (dbc_attr.Size())
  {
    Mpi::Print("\nConfiguring Dirichlet BC at attributes:\n");
    utils::PrettyPrint(dbc_attr);
  }
}

CurlCurlOperator::CurlCurlOperator(const IoData &iodata,
                                   const std::vector<std::unique_ptr<Mesh>> &mesh)
  : CurlCurlOperator(iodata.boundaries, iodata.solver, iodata.domains.materials,
                     iodata.problem.type, iodata.units, mesh)
{
  surf_flux_op = SurfaceFluxOperator(iodata);

  // Identify London flux films (FilmAttributes ∩ Superconductor). For these the whole film
  // is a free unknown governed by the sheet term; the flux excitation uses the shifted
  // London penalty (RHS = M_sheet·a_h in GetFluxExcitationVector), not the whole-film PEC
  // clamp.
  for (const auto &[idx, data] : surf_flux_op)
  {
    for (int attr : data.film_attributes)
    {
      if (london_flux_film_attr_.contains(attr))
      {
        london_flux_loops_.insert(idx);
        break;
      }
    }
  }

  // Build the fluxoid circulation functional c for each London flux loop (needs
  // surf_flux_op, set above, and the discrete curl matrix).
  SetUpLondonFluxConstraints();
}

mfem::Array<int> CurlCurlOperator::SetUpBoundaryProperties(
    const config::PecBoundaryData &pec, const std::map<int, config::FluxLoopData> &fluxloop,
    const std::vector<config::SuperconductorData> &superconductor,
    const mfem::ParMesh &mesh)
{
  // Check that boundary attributes have been specified correctly.
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> bdr_attr_marker(bdr_attr_max);
  bdr_attr_marker = 0;
  for (auto attr : mesh.bdr_attributes)
  {
    bdr_attr_marker[attr - 1] = 1;
  }
  if (!pec.empty())
  {
    std::set<int> bdr_warn_list;
    for (auto attr : pec.attributes)
    {
      if (attr <= 0 || attr > bdr_attr_max || !bdr_attr_marker[attr - 1])
      {
        bdr_warn_list.insert(attr);
      }
    }
    if (!bdr_warn_list.empty())
    {
      Mpi::Print("\n");
      Mpi::Warning("Unknown PEC boundary attributes!\nSolver will just ignore them!");
      utils::PrettyPrint(bdr_warn_list, "Boundary attribute list:");
      Mpi::Print("\n");
    }
  }

  // Mark selected boundary attributes from the mesh as essential (Dirichlet).
  mfem::Array<int> dbc_bcs;
  dbc_bcs.Reserve(static_cast<int>(pec.attributes.size()));
  for (auto attr : pec.attributes)
  {
    if (attr <= 0 || attr > bdr_attr_max || !bdr_attr_marker[attr - 1])
    {
      continue;
    }
    dbc_bcs.Append(attr);
  }
  // Superconductor-sheet attributes (finite-λ films). A film that is also a
  // superconductor sheet is a "London flux film": its whole surface is a free unknown
  // governed by the sheet term, so it is NOT marked essential here. Its hole fluxoid is
  // imposed through the normalized cohomology generator a_h (cᵀa_h = Φ).
  std::set<int> sc_attrs;
  for (const auto &data : superconductor)
  {
    for (auto attr : data.attributes)
    {
      sc_attrs.insert(attr);
    }
  }

  // Add flux loop boundary attributes as essential boundaries, except London flux films.
  std::set<int> flux_attrs;
  for (const auto &[idx, data] : fluxloop)
  {
    for (auto attr : data.film_attributes)
    {
      MFEM_VERIFY(attr > 0 && attr <= bdr_attr_max && bdr_attr_marker[attr - 1],
                  "Unknown FilmAttributes boundary attribute "
                      << attr << " for FluxLoop index " << idx << "!");
      if (sc_attrs.contains(attr))
      {
        // London flux film: keep the interior free (sheet term), do not clamp Dirichlet.
        london_flux_film_attr_.insert(attr);
      }
      else
      {
        flux_attrs.insert(attr);
      }
    }
    for (auto attr : data.hole_attributes)
    {
      MFEM_VERIFY(attr > 0 && attr <= bdr_attr_max && bdr_attr_marker[attr - 1],
                  "Unknown FluxLoop HoleAttributes boundary attribute "
                      << attr << " for FluxLoop index " << idx << "!");
    }
  }
  for (auto attr : flux_attrs)
  {
    dbc_bcs.Append(attr);  // Each attribute added only once
  }
  return dbc_bcs;
}

void CurlCurlOperator::SetUpLondonFluxConstraints()
{
  if (london_flux_loops_.empty())
  {
    return;
  }
  // The fluxoid circulation functional requires B = curl A in an H(div) (RT) space so that
  // ∫_hole B·n is a well-defined face functional. In 2D curl maps to a scalar L2 space and
  // this construction does not apply.
  MFEM_VERIFY(!l2_curl_fespace,
              "London flux films (FilmAttributes ∩ Superconductor) require a 3D mesh!");

  const auto &pmesh = static_cast<const mfem::ParMesh &>(GetMesh());
  const Operator &curl = GetCurlMatrix();
  auto &curl_fespace = GetCurlSpace();
  for (int idx : london_flux_loops_)
  {
    const auto &data = surf_flux_op.GetSource(idx);

    // One generator, one α, one uniform hole functional c ⇒ a single scalar fluxoid per
    // loop. A loop listing several holes can only pin their sum, so model each hole as its
    // own loop.
    MFEM_VERIFY(
        data.hole_attributes.size() == 1,
        "FluxLoop index "
            << idx << " lists " << data.hole_attributes.size()
            << " holes, but the cut-cohomology generator supports exactly one hole per "
               "flux loop. Model each hole as a separate FluxLoop excitation.");

    // A London domain has no phase to carry the fluxoid of the hole.
    MFEM_VERIFY(!FilmTouchesLondonDomain(GetNDSpace(), mat_op, data.film_attributes),
                "FluxLoop index " << idx
                                  << " has a film touching a London domain, which "
                                     "cannot carry the fluxoid of its hole!");

    // Fluxoid functional c = Curlᵀ·f, where f is the hole-cap flux functional on the RT
    // (curl) space: f·B = ∫_hole B·n (assembled via VectorFEBoundaryFluxLFIntegrator over
    // the hole attributes). Then cᵀA = fᵀ(Curl A) = ∫_hole (curl A)·n = ∮_∂hole A·dl
    // (Stokes), exact for any ND order. We zero c on the PEC essential set so the
    // fluxoid-mode solve A_h = K⁻¹c has A_h = 0 there under DIAG_ONE elimination.
    mfem::Array<int> hole_attr(const_cast<int *>(data.hole_attributes.data()),
                               static_cast<int>(data.hole_attributes.size()));
    auto hole_marker = mesh::BdrAttrToMarker(pmesh, hole_attr, true);

    FluxOrientationCoefficient sgn(data.direction, pmesh.SpaceDimension());
    mfem::LinearForm lf(&curl_fespace.Get());
    lf.AddBoundaryIntegrator(new mfem::VectorFEBoundaryFluxLFIntegrator(sgn), hole_marker);
    lf.UseFastAssembly(false);
    lf.UseDevice(false);
    lf.Assemble();
    lf.UseDevice(true);

    Vector f(curl_fespace.GetTrueVSize());
    f.UseDevice(true);
    f = 0.0;
    curl_fespace.GetProlongationMatrix()->AddMultTranspose(lf, f);
    if (IsBroken())
    {
      // The DOFs of the curl space are face DOFs, and the hole faces are not film faces, so
      // the hole flux functional only reads DOFs with a single version.
      Vector fb(GetSolutionCurlSpace().GetTrueVSize());
      fb.UseDevice(true);
      GetSolutionCurlSpace()
          .BuildVersionMap(FiniteElementSpace::VersionMap::FIRST)
          ->MultTranspose(f, fb);
      f = std::move(fb);
    }

    Vector c(GetSolutionNDSpace().GetTrueVSize());
    c.UseDevice(true);
    c = 0.0;
    curl.MultTranspose(f, c);
    linalg::SetSubVector(c, dbc_tdof_lists.back(), 0.0);
    london_flux_constraint_[idx] = std::move(c);
  }
}

void CurlCurlOperator::CheckBoundaryProperties()
{
  // A final check that no boundary attribute is assigned multiple boundary conditions.
  const mfem::ParMesh &mesh = GetMesh();
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  const auto dbc_marker = mesh::AttrToMarker(bdr_attr_max, dbc_attr);
  const auto surf_j_marker = mesh::AttrToMarker(bdr_attr_max, surf_j_op.GetAttrList());
  const auto sc_marker = mesh::AttrToMarker(bdr_attr_max, sc_sheet_op.GetAttrList());
  for (int i = 0; i < dbc_marker.Size(); i++)
  {
    MFEM_VERIFY(dbc_marker[i] + surf_j_marker[i] + sc_marker[i] <= 1,
                "Boundary attributes should not be specified with multiple BC "
                "(PEC, SurfaceCurrent, Superconductor)!");
  }
}

namespace
{

void PrintHeader(const mfem::ParFiniteElementSpace &h1_fespace,
                 const mfem::ParFiniteElementSpace &nd_fespace,
                 const mfem::ParFiniteElementSpace &rt_fespace, bool &print_hdr)
{
  if (print_hdr)
  {
    Mpi::Print("\nAssembling system matrices, number of global unknowns:\n"
               " H1 (p = {:d}): {:d}, ND (p = {:d}): {:d}, RT (p = {:d}): {:d}\n Operator "
               "assembly level: {}\n",
               h1_fespace.GetMaxElementOrder(), h1_fespace.GlobalTrueVSize(),
               nd_fespace.GetMaxElementOrder(), nd_fespace.GlobalTrueVSize(),
               rt_fespace.GetMaxElementOrder(), rt_fespace.GlobalTrueVSize(),
               (nd_fespace.GetMaxElementOrder() >= BilinearForm::pa_order_threshold)
                   ? "Partial"
                   : "Full");

    const auto &mesh = *nd_fespace.GetParMesh();
    const auto geom_types = mesh::CheckElements(mesh).GetGeomTypes(mesh.Dimension());
    Mpi::Print(" Mesh geometries:\n");
    for (auto geom : geom_types)
    {
      const auto *fe = nd_fespace.FEColl()->FiniteElementForGeometry(geom);
      MFEM_VERIFY(fe, "MFEM does not support ND spaces on geometry = "
                          << mfem::Geometry::Name[geom] << "!");
      const int q_order = fem::DefaultIntegrationOrder::Get(mesh, geom);
      Mpi::Print("  {}: P = {:d}, Q = {:d} (quadrature order = {:d}){}\n",
                 mfem::Geometry::Name[geom], fe->GetDof(),
                 mfem::IntRules.Get(geom, q_order).GetNPoints(), q_order,
                 (geom == geom_types.back()) ? "" : ",");
    }

    Mpi::Print("\nAssembling multigrid hierarchy:\n");
  }
}

}  // namespace

std::vector<std::unique_ptr<Operator>>
CurlCurlOperator::AssembleStiffness(double shift, MaterialPropertyCoefficient &f,
                                    MaterialPropertyCoefficient &fb) const
{
  // Contribution from material permeability. In 2D, curl is scalar so the curl-curl
  // coefficient is scalar (1x1).
  MaterialPropertyCoefficient df(mat_op.GetAttributeToMaterial(),
                                 mat_op.GetCurlCurlInvPermeability());

  // Contribution for London superconductors (supercurrent J = −A/(μλ²)), and the gauge
  // shift outside them, where the London mass does not lift the gradients.
  if (mat_op.HasLondonDepth())
  {
    f.AddCoefficient(mat_op.GetAttributeToMaterial(), mat_op.GetInvLondonDepth());
  }
  if (shift > 0.0)
  {
    mfem::DenseTensor muinv(mat_op.GetInvPermeability());
    for (int i = 0; i < muinv.SizeK(); i++)
    {
      if (mat_op.GetInvLondonDepth()(i).MaxMaxNorm() > 0.0)
      {
        muinv(i) = 0.0;
      }
    }
    f.AddCoefficient(mat_op.GetAttributeToMaterial(), muinv, shift);
  }

  // Kinetic sheet term (1/L_ksq) A_t·v_t; on broken spaces, see AddBrokenSheetMatrix.
  if (!IsBroken())
  {
    sc_sheet_op.AddStiffnessBdrCoefficients(1.0, fb);
  }

  BilinearForm k(GetSolutionNDSpace());
  if (f.empty())
  {
    k.AddDomainIntegrator<CurlCurlIntegrator>(df);
  }
  else
  {
    k.AddDomainIntegrator<CurlCurlMassIntegrator>(df, f);
  }
  if (!fb.empty())
  {
    k.AddBoundaryIntegrator<VectorFEMassIntegrator>(fb);
  }
  // k.AssembleQuadratureData();
  constexpr bool skip_zeros = false;
  return k.Assemble(GetSolutionNDSpaces(), skip_zeros);
}

std::vector<std::unique_ptr<Operator>> CurlCurlOperator::AssembleStiffness() const
{
  MaterialPropertyCoefficient f(mat_op.MaxCeedAttribute()),
      fb(mat_op.MaxCeedBdrAttribute());
  return AssembleStiffness(0.0, f, fb);
}

bool CurlCurlOperator::HasShiftedPreconditioner() const
{
  return (mg_smooth_aux_ || !sc_sheet_op.empty() || mat_op.HasLondonDepth()) &&
         london_pc_shift_ > 0.0;
}

std::unique_ptr<Operator> CurlCurlOperator::GetStiffnessMatrix()
{
  // When partially assembled, the coarse operators can reuse the fine operator quadrature
  // data if the spaces correspond to the same mesh.
  PrintHeader(GetH1Space(), GetNDSpace(), GetRTSpace(), print_hdr);

  auto k_vec = AssembleStiffness();
  auto K = std::make_unique<MultigridOperator>(GetSolutionNDSpaces().GetNumLevels());
  for (std::size_t l = 0; l < GetSolutionNDSpaces().GetNumLevels(); l++)
  {
    const auto &nd_fespace_l = GetSolutionNDSpaces().GetFESpaceAtLevel(l);
    if (print_hdr)
    {
      Mpi::Print(" Level {:d} (p = {:d}): {:d} unknowns", l,
                 nd_fespace_l.GetMaxElementOrder(), nd_fespace_l.GlobalTrueVSize());
      if (const auto *k_spm = dynamic_cast<const hypre::HypreCSRMatrix *>(k_vec[l].get()))
      {
        HYPRE_BigInt nnz = k_spm->NNZ();
        Mpi::GlobalSum(1, &nnz, nd_fespace_l.GetComm());
        Mpi::Print(", {:d} NNZ\n", nnz);
      }
      else
      {
        Mpi::Print("\n");
      }
    }
    auto K_l = std::make_unique<ParOperator>(std::move(k_vec[l]), nd_fespace_l);
    K_l->SetEssentialTrueDofs(dbc_tdof_lists[l], Operator::DiagonalPolicy::DIAG_ONE);
    AddBrokenSheetMatrix(l, *K_l);
    K->AddOperator(std::move(K_l));
  }

  print_hdr = false;
  return K;
}

std::unique_ptr<Operator> CurlCurlOperator::AssembleShiftedPreconditioner(
    const std::vector<mfem::Array<int>> &pc_dbc_tdof_lists,
    const mfem::Array<int> &pc_dbc_attr, std::vector<mfem::Array<int>> &h1_dbc_tdof_lists)
{
  // Assemble K̃_pc = K + london_pc_shift_ · (1/µ) ∫|A|² outside the London domains. The
  // volume mass lifts the gradient modes K leaves in its kernel outside the
  // superconductors, so GᵀK̃_pcG is SPD for AMS.
  MaterialPropertyCoefficient f(mat_op.MaxCeedAttribute()),
      fb(mat_op.MaxCeedBdrAttribute());
  auto k_vec = AssembleStiffness(london_pc_shift_, f, fb);
  auto K = std::make_unique<MultigridOperator>(GetSolutionNDSpaces().GetNumLevels());
  for (std::size_t l = 0; l < GetSolutionNDSpaces().GetNumLevels(); l++)
  {
    const auto &nd_fespace_l = GetSolutionNDSpaces().GetFESpaceAtLevel(l);
    auto K_l = std::make_unique<ParOperator>(std::move(k_vec[l]), nd_fespace_l);
    K_l->SetEssentialTrueDofs(pc_dbc_tdof_lists[l], Operator::DiagonalPolicy::DIAG_ONE);
    AddBrokenSheetMatrix(l, *K_l);
    K->AddOperator(std::move(K_l));
  }

  // Gradient-space operator GᵀK̃G for the distributive-relaxation smoother: the shift,
  // London, and sheet terms lift the gradients off the curl-curl kernel, so they must be
  // smoothed. On spaces broken across two-sided films, the sheet terms are GᵀSG with the
  // broken sheet matrix S, which carries both the one-sided and the two-sided sheets.
  if (mg_smooth_aux_)
  {
    const auto &h1_fespaces_aux = GetSolutionH1Spaces();
    BilinearForm a_aux(h1_fespaces_aux.GetFinestFESpace());
    a_aux.AddDomainIntegrator<DiffusionIntegrator>(f);
    if (!fb.empty())
    {
      a_aux.AddBoundaryIntegrator<DiffusionIntegrator>(fb);
    }
    constexpr bool skip_zeros = false;
    auto a_aux_vec = a_aux.Assemble(h1_fespaces_aux, skip_zeros);
    const auto &pmesh = static_cast<const mfem::ParMesh &>(GetMesh());
    auto marker = mesh::BdrAttrToMarker(pmesh, pc_dbc_attr, true);
    h1_dbc_tdof_lists.resize(h1_fespaces_aux.GetNumLevels());
    for (std::size_t l = 0; l < h1_fespaces_aux.GetNumLevels(); l++)
    {
      const auto &h1_fespace_l = h1_fespaces_aux.GetFESpaceAtLevel(l);
      // A list filled by an earlier call may be on the device, where GetEssentialTrueDofs
      // would append to it on the host: start it anew.
      h1_dbc_tdof_lists[l].DeleteAll();
      h1_fespace_l.GetEssentialTrueDofs(marker, h1_dbc_tdof_lists[l]);
      auto A_l = std::make_unique<ParOperator>(std::move(a_aux_vec[l]), h1_fespace_l);
      A_l->SetEssentialTrueDofs(h1_dbc_tdof_lists[l], Operator::DiagonalPolicy::DIAG_ONE);
      if (IsBroken())
      {
        const auto &G = dynamic_cast<const mfem::HypreParMatrix &>(
            GetSolutionNDSpaces().GetDiscreteInterpolatorAtLevel(l, h1_fespace_l));
        std::unique_ptr<mfem::HypreParMatrix> GtSG(mfem::RAP(&GetBrokenSheetMatrix(l), &G));
        A_l->AddParallelMatrix(*GtSG);
      }
      K->AddAuxiliaryOperator(std::move(A_l));
    }
  }
  return K;
}

std::unique_ptr<Operator> CurlCurlOperator::GetPreconditionerMatrix()
{
  // Preconditioner-only gauge shift, null without it (see HasShiftedPreconditioner).
  if (!HasShiftedPreconditioner())
  {
    return nullptr;
  }
  return AssembleShiftedPreconditioner(dbc_tdof_lists, dbc_attr, h1_dbc_tdof_lists_);
}

const Operator *
CurlCurlOperator::GetScreenedPreconditionerMatrix(const mfem::Array<int> &extra_dbc_attr)
{
  if (!HasShiftedPreconditioner())
  {
    return nullptr;
  }
  // Reuse the merged essential DOFs of the screened operator just built for this same set;
  // build the shift into that cache entry so operator and preconditioner share a lifetime.
  std::set<int> unique_attr(extra_dbc_attr.begin(), extra_dbc_attr.end());
  std::vector<int> key(unique_attr.begin(), unique_attr.end());
  MFEM_VERIFY(
      !screened_stiffness_cache.empty() && screened_stiffness_cache.back().key == key,
      "GetScreenedPreconditionerMatrix must follow GetScreenedStiffnessMatrix with the "
      "same shorted-attribute set!");
  auto &entry = screened_stiffness_cache.back();
  if (!entry.P)
  {
    mfem::Array<int> merged_attr(dbc_attr);
    for (int attr : entry.key)
    {
      merged_attr.Append(attr);
    }
    entry.P = AssembleShiftedPreconditioner(entry.dbc_tdof_lists, merged_attr,
                                            entry.h1_dbc_tdof_lists);
  }
  return entry.P.get();
}

const Operator &
CurlCurlOperator::GetScreenedStiffnessMatrix(const mfem::Array<int> &extra_dbc_attr)
{
  // Key the cache on the sorted, deduplicated shorted-attribute set so that different call
  // orderings of the same ports map to one entry. Steps sharing a key are solved
  // back-to-back, so the newest entry is the only reuse candidate.
  std::set<int> unique_attr(extra_dbc_attr.begin(), extra_dbc_attr.end());
  std::vector<int> key(unique_attr.begin(), unique_attr.end());
  if (!screened_stiffness_cache.empty() && screened_stiffness_cache.back().key == key)
  {
    return *screened_stiffness_cache.back().K;
  }

  // Assemble the stiffness matrix with the base plus extra essential attributes. Size the
  // marker from the global max attribute (BdrAttrToMarker) so a rank whose partition lacks
  // the shorted-port boundary does not build an undersized, corrupt marker.
  mfem::Array<int> merged_attr(dbc_attr);
  merged_attr.Append(extra_dbc_attr);

  const auto &pmesh = static_cast<const mfem::ParMesh &>(GetMesh());
  auto merged_marker = mesh::BdrAttrToMarker(pmesh, merged_attr, true);

  auto k_vec = AssembleStiffness();

  // Add the new entry before binding essential DOFs, since SetEssentialTrueDofs keeps a
  // shallow reference to the tdof list and that list must stay put. Drop the older entry
  // once two are cached; the one left behind is untouched, so its operator stays valid.
  if (screened_stiffness_cache.size() == 2)
  {
    screened_stiffness_cache.pop_front();
  }
  auto &entry = screened_stiffness_cache.emplace_back();
  entry.key = std::move(key);
  entry.dbc_tdof_lists.assign(GetSolutionNDSpaces().GetNumLevels(), mfem::Array<int>());
  auto K = std::make_unique<MultigridOperator>(GetSolutionNDSpaces().GetNumLevels());
  for (std::size_t l = 0; l < GetSolutionNDSpaces().GetNumLevels(); l++)
  {
    const auto &nd_fespace_l = GetSolutionNDSpaces().GetFESpaceAtLevel(l);
    nd_fespace_l.GetEssentialTrueDofs(merged_marker, entry.dbc_tdof_lists[l]);
    // London flux films add no essential DOFs (the whole film is free, governed by the
    // sheet term; the hole fluxoid is an integral constraint), so the screened essential
    // set here is exactly the PEC + shorted-port set — no perimeter augmentation.
    auto K_l = std::make_unique<ParOperator>(std::move(k_vec[l]), nd_fespace_l);
    K_l->SetEssentialTrueDofs(entry.dbc_tdof_lists[l], Operator::DiagonalPolicy::DIAG_ONE);
    AddBrokenSheetMatrix(l, *K_l);
    K->AddOperator(std::move(K_l));
  }
  entry.K = std::move(K);
  return *entry.K;
}

void CurlCurlOperator::ZeroEssentialTrueDofs(const mfem::Array<int> &extra_dbc_attr,
                                             Vector &v) const
{
  // Zero the excitation on the merged essential set (base Dirichlet plus shorted-port
  // attributes) so DIAG_ONE elimination sees a zero RHS on every constrained true DOF,
  // including edges an active port shares with a shorted one.
  mfem::Array<int> merged_attr(dbc_attr);
  merged_attr.Append(extra_dbc_attr);

  const auto &pmesh = static_cast<const mfem::ParMesh &>(GetMesh());
  auto merged_marker = mesh::BdrAttrToMarker(pmesh, merged_attr, true);

  mfem::Array<int> tdof_list;
  GetSolutionNDSpace().GetEssentialTrueDofs(merged_marker, tdof_list);
  linalg::SetSubVector(v, tdof_list, 0.0);
}

void CurlCurlOperator::GetCurrentExcitationVector(int idx, Vector &RHS)
{
  // Assemble the surface current excitation +J. The SurfaceCurrentOperator assembles -J
  // (meant for time or frequency domain Maxwell discretization, so we multiply by -1 to
  // retrieve +J).
  SumVectorCoefficient fb(GetMesh().SpaceDimension());
  surf_j_op.AddExcitationBdrCoefficients(idx, fb);
  AssembleCurrentExcitation(fb, RHS);
}

void CurlCurlOperator::GetCurrentExcitationVector(int idx, int elem, Vector &RHS)
{
  // The share of element elem of the excitation, as SurfaceCurrentOperator assembles it.
  const auto &element = surf_j_op.GetSource(idx).elements.at(elem);
  SumVectorCoefficient fb(GetMesh().SpaceDimension());
  fb.AddCoefficient(element.source->GetModeCoefficient(-element.current_fraction /
                                                       element.source->GetGeometryWidth()));
  AssembleCurrentExcitation(fb, RHS);
}

void CurlCurlOperator::AssembleCurrentExcitation(SumVectorCoefficient &fb, Vector &RHS)
{
  RHS.SetSize(GetSolutionNDSpace().GetTrueVSize());
  RHS.UseDevice(true);
  RHS = 0.0;
  int empty = (fb.empty());
  Mpi::GlobalMin(1, &empty, GetComm());
  if (empty)
  {
    return;
  }
  if (IsBroken())
  {
    // On the broken space, each boundary element is assembled into the L-DOFs read by its
    // adjacent element (a source standing on one side of a two-sided film drives that
    // side), as mfem::LinearForm::Assemble does for the boundary integrator.
    const auto &nd_fespace = GetSolutionNDSpace();
    auto &pmesh = const_cast<mfem::ParMesh &>(GetMesh().Get());
    VectorFEBoundaryLFIntegrator integ(fb);
    Vector rhs(nd_fespace.GetVSize()), elvect;
    rhs.UseDevice(false);
    rhs = 0.0;
    mfem::Array<int> dofs;
    mfem::DofTransformation dof_trans;
    for (int be = 0; be < pmesh.GetNBE(); be++)
    {
      const mfem::FiniteElement &fe = *nd_fespace.Get().GetBE(be);
      mfem::ElementTransformation &T = *pmesh.GetBdrElementTransformation(be);
      integ.AssembleRHSElementVect(fe, T, elvect);
      nd_fespace.GetBdrElementDofs(be, dofs, dof_trans);
      if (!dof_trans.IsIdentity())
      {
        dof_trans.TransformDual(elvect);
      }
      rhs.AddElementVector(dofs, elvect);
    }
    rhs.UseDevice(true);
    nd_fespace.GetProlongationMatrix()->AddMultTranspose(rhs, RHS, -1.0);
  }
  else
  {
    mfem::LinearForm rhs(&GetNDSpace().Get());
    rhs.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(fb));
    rhs.UseFastAssembly(false);
    rhs.UseDevice(false);
    rhs.Assemble();
    rhs.UseDevice(true);
    GetNDSpace().GetProlongationMatrix()->AddMultTranspose(rhs, RHS, -1.0);
  }
  // After a solve, a host read of the list through an operator's alias of it leaves MFEM's
  // debug device protecting its device copy, unknown to the list: reading it on the host
  // resets that protection, at no cost elsewhere.
  dbc_tdof_lists.back().HostRead();
  linalg::SetSubVector(RHS, dbc_tdof_lists.back(), 0.0);
}

std::unique_ptr<Operator>
CurlCurlOperator::GetStiffness(const std::vector<int> &attributes) const
{
  const auto ceed_attributes = mat_op.GetCeedAttributes(attributes);
  MaterialPropertyCoefficient muinv_func(mat_op.GetAttributeToMaterial(),
                                         mat_op.GetCurlCurlInvPermeability());
  muinv_func.RestrictCoefficient(ceed_attributes);
  MaterialPropertyCoefficient london_func(mat_op.GetAttributeToMaterial(),
                                          mat_op.GetInvLondonDepth());
  london_func.RestrictCoefficient(ceed_attributes);
  BilinearForm k(GetNDSpace());
  if (mat_op.HasLondonDepth())
  {
    k.AddDomainIntegrator<CurlCurlMassIntegrator>(muinv_func, london_func);
  }
  else
  {
    k.AddDomainIntegrator<CurlCurlIntegrator>(muinv_func);
  }
  return k.PartialAssemble();
}

std::unique_ptr<Operator>
CurlCurlOperator::GetLondonMass(const std::vector<int> &attributes) const
{
  MaterialPropertyCoefficient london_func(mat_op.GetAttributeToMaterial(),
                                          mat_op.GetInvLondonDepth());
  london_func.RestrictCoefficient(mat_op.GetCeedAttributes(attributes));
  BilinearForm m(GetNDSpace());
  m.AddDomainIntegrator<VectorFEMassIntegrator>(london_func);
  return m.PartialAssemble();
}

std::unique_ptr<ShapeDerivativeOperator>
CurlCurlOperator::GetStiffnessShapeDerivative() const
{
  MFEM_VERIFY(sc_sheet_op.empty() && !IsBroken(),
              "Shape derivatives are not available with superconductor sheets!");
  MaterialPropertyCoefficient muinv_func(mat_op.GetAttributeToMaterial(),
                                         mat_op.GetCurlCurlInvPermeability());
  MaterialPropertyCoefficient london_func(mat_op.GetAttributeToMaterial(),
                                          mat_op.GetInvLondonDepth());
  ShapeDerivativeForm dk(GetNDSpace());
  dk.AddDomainIntegrator<CurlCurlShapeIntegrator>(muinv_func);
  if (mat_op.HasLondonDepth())
  {
    dk.AddDomainIntegrator<VectorFEMassShapeIntegrator>(london_func);
  }
  return dk.Assemble();
}

std::unique_ptr<ShapeDerivativeOperator>
CurlCurlOperator::GetCurrentExcitationShapeDerivative(int idx) const
{
  // The source +J of GetCurrentExcitationVector, in the first column of a coefficient.
  MFEM_VERIFY(sc_sheet_op.empty() && !IsBroken(),
              "Shape derivatives are not available with superconductor sheets!");
  const int sdim = GetMesh().SpaceDimension();
  MaterialPropertyCoefficient fb(mat_op.MaxCeedBdrAttribute());
  for (const auto &elem : surf_j_op.GetSource(idx).elements)
  {
    const auto *source = dynamic_cast<const UniformElementData *>(elem.source.get());
    MFEM_VERIFY(source, "Shape derivatives are only available for uniform surface current "
                        "sources!");
    mfem::DenseMatrix J(sdim);
    J = 0.0;
    for (int d = 0; d < sdim; d++)
    {
      J(d, 0) =
          elem.current_fraction / source->GetGeometryWidth() * source->GetDirection()(d);
    }
    fb.AddMaterialProperty(mat_op.GetCeedBdrAttributes(source->GetAttrList()), J);
  }
  ShapeDerivativeForm db(GetNDSpace());
  if (!fb.empty())
  {
    db.AddBoundaryIntegrator<VectorFEBoundaryLFShapeIntegrator>(fb);
  }
  return db.Assemble();
}

void CurlCurlOperator::EnsureSheetMass()
{
  if (M_sheet_)
  {
    return;
  }
  if (IsBroken())
  {
    // All sheet terms, without elimination: a_h is nonzero on film edges at the PEC.
    M_sheet_ = std::make_unique<mfem::HypreParMatrix>(
        GetBrokenSheetMatrix(GetSolutionNDSpaces().GetNumLevels() - 1));
    return;
  }
  MaterialPropertyCoefficient fbr(mat_op.MaxCeedBdrAttribute());
  sc_sheet_op.AddStiffnessBdrCoefficients(1.0, fbr);
  BilinearForm m(GetNDSpace());
  if (!fbr.empty())
  {
    m.AddBoundaryIntegrator<VectorFEMassIntegrator>(fbr);
  }
  auto m_mat = m.Assemble(GetNDSpaces(), false);
  M_sheet_ = std::make_unique<ParOperator>(std::move(m_mat.back()), GetNDSpace());
}

template <ProblemType T>
void CurlCurlOperator::GetFluxExcitationVector(int idx, Vector &RHS,
                                               PostOperator<T> &post_op)
{
  GetFluxExcitationVector(idx, RHS, post_op, nullptr);
}

template <ProblemType T>
void CurlCurlOperator::GetFluxExcitationVector(int idx, Vector &RHS,
                                               PostOperator<T> &post_op,
                                               Vector *boundary_values)
{
  RHS.SetSize(GetSolutionNDSpace().GetTrueVSize());
  RHS.UseDevice(true);
  RHS = 0.0;

  // Solve the surface problem for a_h, the film field carrying the hole fluxoid ∮a_h·dl =
  // Φ, as the curl-free cut cohomology generator (see BuildCutCohomologyGenerator); its
  // gradient part the 3D solve absorbs (no spurious penalty energy). Every flux loop is a
  // London sheet (a bare PEC film is auto-registered as a λ→0 Superconductor in iodata), so
  // there is a single path here.
  Vector flux_solution;
  if (boundary_values)
  {
    SolveSurfaceCurlProblem(idx, post_op, *boundary_values);
    flux_solution = *boundary_values;  // Use the pre-allocated result
  }
  else
  {
    flux_solution = SolveSurfaceCurlProblem(idx, post_op);
  }
  if (IsBroken())
  {
    // a_h is a field of the film surface, the same on both sides of two-sided films.
    Vector a_h(GetSolutionNDSpace().GetTrueVSize());
    a_h.UseDevice(true);
    GetSolutionNDSpace()
        .BuildVersionMap(FiniteElementSpace::VersionMap::ALL)
        ->MultTranspose(flux_solution, a_h);
    flux_solution = std::move(a_h);
    if (boundary_values)
    {
      *boundary_values = flux_solution;
    }
  }

  // Early exit if the generator is zero.
  double boundary_norm = linalg::Norml2(GetComm(), flux_solution);
  if (boundary_norm < 1e-12)
  {
    return;
  }

  // The shifted penalty ½∫_Σ (1/L_ksq)|A_t − a_h|² has Euler-Lagrange equation
  // [K_cc + M_sheet] A = M_sheet·a_h, so with the sheet-inclusive base operator K on the
  // LHS the RHS is M_sheet·a_h. The film is absent from dbc_tdof_lists (only PEC DOFs are
  // pinned), so its interior relaxes freely; as λ→0 the penalty drives A_t → a_h (geometric
  // limit) and at finite λ the film penetrates and stores kinetic energy.
  EnsureSheetMass();
  // Normalize the generator so its exact fluxoid cᵀa_h = ∮a_h·dl equals Φ; the solve A =
  // A_p is then the fluxoid-Φ state directly.
  {
    double c_ah = MeasureLondonHoleFlux(idx, flux_solution);
    double phi = surf_flux_op.GetSource(idx).GetExcitationFlux();
    // A linking generator has cᵀa_h ≈ Φ; near-zero means a degenerate cut (e.g. Direction
    // not normal to the film), and normalizing by it would blow up — fail loud.
    MFEM_VERIFY(std::abs(c_ah) > 1.0e-6 * std::abs(phi),
                "London flux loop "
                    << idx << " generator has near-zero circulation cᵀa_h = " << c_ah
                    << " for fluxoid " << phi
                    << "; check that FluxLoop \"Direction\" is normal to the film.");
    flux_solution *= phi / c_ah;
    if (boundary_values)
    {
      *boundary_values = flux_solution;
    }
  }
  M_sheet_->Mult(flux_solution, RHS);
  linalg::SetSubVector(RHS, dbc_tdof_lists.back(), 0.0);
}

template <ProblemType T>
Vector CurlCurlOperator::SolveSurfaceCurlProblem(int flux_loop_idx,
                                                 PostOperator<T> &post_op) const
{
  // Validate flux loop index exists
  MFEM_VERIFY(surf_flux_op.Size() > 0, "No flux loops configured!");
  surf_flux_op.GetSource(flux_loop_idx);  // Will throw if not found

  Vector result;
  surf_flux_op.SolveSurfaceCurlProblem(flux_loop_idx, GetMesh(), GetNDSpace(), post_op,
                                       result);
  return result;
}

template <ProblemType T>
void CurlCurlOperator::SolveSurfaceCurlProblem(int flux_loop_idx, PostOperator<T> &post_op,
                                               Vector &result) const
{
  // Validate flux loop index exists
  MFEM_VERIFY(surf_flux_op.Size() > 0, "No flux loops configured!");
  surf_flux_op.GetSource(flux_loop_idx);  // Will throw if not found

  surf_flux_op.SolveSurfaceCurlProblem(flux_loop_idx, GetMesh(), GetNDSpace(), post_op,
                                       result);
}

void CurlCurlOperator::SetUpBrokenSpaces()
{
  two_sided_attr = sc_sheet_op.GetTwoSidedAttributes();
  if (two_sided_attr.empty())
  {
    return;
  }
  const std::size_t n = nd_fespaces.GetNumLevels();
  MFEM_VERIFY(h1_fespaces.GetNumLevels() == n,
              "Unexpected multigrid hierarchy for two-sided superconductor films!");
  std::vector<mfem::Array<int>> broken_dbc_tdof_lists;
  for (std::size_t l = 0; l < n; l++)
  {
    // The sides are computed on the coarsest mesh and inherited by each refinement of the
    // hierarchy, so that the side labels agree between the levels (see
    // Mesh::InheritCrackSides, needed by the h-prolongations).
    auto &mesh = nd_fespaces.GetFESpaceAtLevel(l).GetMesh();
    MFEM_VERIFY(&h1_fespaces.GetFESpaceAtLevel(l).GetMesh() == &mesh,
                "Unexpected multigrid hierarchy for two-sided superconductor films!");
    if (l > 0 && &nd_fespaces.GetFESpaceAtLevel(l - 1).GetMesh() != &mesh)
    {
      mesh.InheritCrackSides(two_sided_attr,
                             nd_fespaces.GetFESpaceAtLevel(l - 1).GetMesh());
    }
    const auto &sides = mesh.GetCrackSides(two_sided_attr);
    nd_broken_fespaces.AddLevel(
        std::make_unique<FiniteElementSpace>(nd_fespaces.GetFESpaceAtLevel(l), sides));
    h1_broken_fespaces.AddLevel(
        std::make_unique<FiniteElementSpace>(h1_fespaces.GetFESpaceAtLevel(l), sides));
    const int bdr_attr_max =
        mesh.Get().bdr_attributes.Size() ? mesh.Get().bdr_attributes.Max() : 0;
    nd_broken_fespaces.GetFinestFESpace().GetEssentialTrueDofs(
        mesh::AttrToMarker(bdr_attr_max, dbc_attr), broken_dbc_tdof_lists.emplace_back());
  }
  rt_broken_fespace = std::make_unique<FiniteElementSpace>(
      rt_fespace, nd_fespaces.GetFinestFESpace().GetMesh().GetCrackSides(two_sided_attr));
  dbc_tdof_lists = std::move(broken_dbc_tdof_lists);
  broken_sheet_mats.resize(n);
}

const mfem::HypreParMatrix &CurlCurlOperator::GetBrokenSheetMatrix(std::size_t l) const
{
  MFEM_VERIFY(IsBroken() && l < broken_sheet_mats.size(),
              "Sheet matrices are only assembled on broken spaces!");
  if (broken_sheet_mats[l])
  {
    return *broken_sheet_mats[l];
  }
  const auto &broken_l = nd_broken_fespaces.GetFESpaceAtLevel(l);
  const auto &nd_l = nd_fespaces.GetFESpaceAtLevel(l);
  const auto &sides = broken_l.GetMesh().GetCrackSides(two_sided_attr);
  broken_sheet_mats[l] = sc_sheet_op.AssembleBrokenSheetMatrix(nd_l, broken_l, sides);
  return *broken_sheet_mats[l];
}

void CurlCurlOperator::AddBrokenSheetMatrix(std::size_t l, ParOperator &K_l) const
{
  if (IsBroken())
  {
    K_l.AddParallelMatrix(GetBrokenSheetMatrix(l));
  }
}

void CurlCurlOperator::GetFirstVersion(const FiniteElementSpace &broken_fespace,
                                       const Vector &x, Vector &y) const
{
  if (!broken_fespace.IsBroken())
  {
    y = x;
    return;
  }
  // Version 0 of the true DOFs of each process are its first true DOFs.
  const int n = broken_fespace.Get().GetTrueVSize();
  y.SetSize(n);
  y.UseDevice(true);
  const auto *h_x = x.HostRead();
  auto *h_y = y.HostWrite();
  std::copy(h_x, h_x + n, h_y);
}

// Explicit template instantiations for PostOperator<ProblemType::MAGNETOSTATIC>
template void CurlCurlOperator::GetFluxExcitationVector<ProblemType::MAGNETOSTATIC>(
    int idx, Vector &RHS, PostOperator<ProblemType::MAGNETOSTATIC> &post_op);

template void CurlCurlOperator::GetFluxExcitationVector<ProblemType::MAGNETOSTATIC>(
    int idx, Vector &RHS, PostOperator<ProblemType::MAGNETOSTATIC> &post_op,
    Vector *boundary_values);

template Vector CurlCurlOperator::SolveSurfaceCurlProblem<ProblemType::MAGNETOSTATIC>(
    int flux_loop_idx, PostOperator<ProblemType::MAGNETOSTATIC> &post_op) const;

template void CurlCurlOperator::SolveSurfaceCurlProblem<ProblemType::MAGNETOSTATIC>(
    int flux_loop_idx, PostOperator<ProblemType::MAGNETOSTATIC> &post_op,
    Vector &result) const;

}  // namespace palace
