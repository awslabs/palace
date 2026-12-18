// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "bilinearform.hpp"

#include <algorithm>
#include <optional>
#include "fem/fespace.hpp"
#include "fem/libceed/basis.hpp"
#include "fem/libceed/ceed.hpp"
#include "fem/libceed/integrator.hpp"
#include "fem/mesh.hpp"
#include "utils/omp.hpp"
#include "utils/perfprobes.hpp"
#include "utils/perfstats.hpp"

namespace palace
{

void BilinearForm::AssembleQuadratureData()
{
  for (auto &integ : domain_integs)
  {
    integ->AssembleQuadratureData();
  }
  for (auto &integ : boundary_integs)
  {
    integ->AssembleQuadratureData();
  }
}

std::unique_ptr<ceed::Operator>
BilinearForm::PartialAssemble(const FiniteElementSpace &trial_fespace,
                              const FiniteElementSpace &test_fespace,
                              bool skip_zero_coeff_elems, bool assemble_transpose,
                              bool use_reduced_bases) const
{
  perf::ScopedTally t(perf::AssemblyTally(perf::AssemblyKind::PARTIAL));
  MFEM_VERIFY(&trial_fespace.GetMesh() == &test_fespace.GetMesh(),
              "Trial and test finite element spaces must correspond to the same mesh!");
  const auto &mesh = trial_fespace.GetMesh();

  const bool assemble_q_data_cpu = ceed::AssembleAllQuadratureData();
  if (assemble_q_data_cpu)
  {
    // On CPUs, operators read their quadrature data (stored once per element on affine
    // elements, see ceed::UsePerElementQuadratureData) instead of the geometry factors at
    // every point, which the CPU backends would copy per operator. The integrators of the
    // transposed forms below inherit this.
    for (const auto &integ : domain_integs)
    {
      integ->AssembleQuadratureData();
    }
    for (const auto &integ : boundary_integs)
    {
      integ->AssembleQuadratureData();
    }
  }

  // Initialize the operator. A square operator whose integrators all have symmetric forms
  // applies its transpose as itself. Otherwise, as with the antisymmetric Floquet terms of
  // the curl, the transpose is assembled from the integrators of the transposed forms,
  // where the symmetric integrators share their sub-operators with the operator itself, or
  // it is left out for a full assembly (assemble_transpose = false).
  std::unique_ptr<ceed::Operator> op;
  std::vector<std::unique_ptr<BilinearFormIntegrator>> domain_integs_t, boundary_integs_t;
  const bool square = (&trial_fespace == &test_fespace);
  const bool symmetric = square &&
                         std::ranges::all_of(domain_integs, [](const auto &integ)
                                             { return integ->IsSymmetric(); }) &&
                         std::ranges::all_of(boundary_integs, [](const auto &integ)
                                             { return integ->IsSymmetric(); });
  if (symmetric)
  {
    op = std::make_unique<ceed::SymmetricOperator>(test_fespace.GetVSize(),
                                                   trial_fespace.GetVSize());
  }
  else
  {
    op =
        std::make_unique<ceed::Operator>(test_fespace.GetVSize(), trial_fespace.GetVSize());
    if (square && assemble_transpose)
    {
      for (const auto &[integs, integs_t] :
           {std::pair{&domain_integs, &domain_integs_t},
            std::pair{&boundary_integs, &boundary_integs_t}})
      {
        for (const auto &integ : *integs)
        {
          if (integ->IsSymmetric())
          {
            integs_t->push_back(nullptr);  // Shares the sub-operator of the operator
            continue;
          }
          integs_t->push_back(integ->GetTranspose());
          MFEM_VERIFY(integs_t->back(),
                      "The transpose of a bilinear form with an integrator "
                      "of a nonsymmetric form is not available!");
        }
      }
    }
    else if (square)
    {
      op->SkipTranspose();
    }
  }

  // Classify each integrator once, before the thread/geometry loops. An integrator outside
  // the shared active-domain or active-boundary support union remains unrestricted; an
  // empty support creates no sub-operator. The domain integrators restricted to the
  // elements of given attributes are assembled separately below.
  auto GetIntegratorSubsets = [&](const auto &integs, bool use_bdr)
  {
    std::vector<std::optional<ceed::CeedElementSubset>> subsets;
    subsets.reserve(integs.size());
    for (std::size_t i = 0; i < integs.size(); i++)
    {
      const auto &integ = integs[i];
      if (!use_bdr && !domain_integ_attr[i].empty())
      {
        subsets.emplace_back(std::nullopt);
        continue;
      }
      if (!skip_zero_coeff_elems)
      {
        subsets.emplace_back(ceed::CeedElementSubset::Full);
        continue;
      }
      const auto attr_list = integ->GetNonzeroCoefficientAttributes();
      if (!attr_list)
      {
        subsets.emplace_back(ceed::CeedElementSubset::Full);
      }
      else if (attr_list->empty())
      {
        subsets.emplace_back(std::nullopt);
      }
      else
      {
        const auto &active_attr = mesh.GetCeedActiveAttributes(use_bdr);
        subsets.emplace_back(std::includes(active_attr.begin(), active_attr.end(),
                                           attr_list->begin(), attr_list->end())
                                 ? ceed::CeedElementSubset::Active
                                 : ceed::CeedElementSubset::Full);
      }
    }
    return subsets;
  };
  // On meshes with both affine and curved elements of a type, the two parts of the element
  // list are assembled as separate sub-operators, so that the affine part stores its
  // quadrature data once per element.
  const bool split_parts = assemble_q_data_cpu && ceed::UsePerElementQuadratureData() &&
                           !trial_fespace.IsBroken() && !test_fespace.IsBroken();
  const auto domain_subsets = GetIntegratorSubsets(domain_integs, false);
  const auto boundary_subsets = GetIntegratorSubsets(boundary_integs, true);

  // The distinct attribute lists of the restricted domain integrators.
  std::vector<std::vector<int>> restrictions;
  for (const auto &attr_list : domain_integ_attr)
  {
    if (!attr_list.empty() &&
        std::ranges::find(restrictions, attr_list) == restrictions.end())
    {
      restrictions.push_back(attr_list);
    }
  }

  // Assemble the libCEED operator in parallel, each thread builds a composite operator.
  // This should work fine if some threads create an empty operator (no elements or boundary
  // elements).
  PalacePragmaOmp(parallel if (ceed::internal::NumCeeds() > 1))
  {
    Ceed ceed = ceed::internal::GetCeedObjects()[utils::GetThreadNum()];

    for (const auto &[geom, data] : mesh.GetCeedGeomFactorData(ceed))
    {
      const auto trial_map_type =
          trial_fespace.GetFEColl().GetMapType(mfem::Geometry::Dimension[geom]);
      const auto test_map_type =
          test_fespace.GetFEColl().GetMapType(mfem::Geometry::Dimension[geom]);
      const bool use_bdr = (mfem::Geometry::Dimension[geom] != mesh.Dimension());
      const auto &integs = use_bdr ? boundary_integs : domain_integs;
      const auto &integs_t = use_bdr ? boundary_integs_t : domain_integs_t;
      const auto &subsets = use_bdr ? boundary_subsets : domain_subsets;

      if (mfem::Geometry::Dimension[geom] >= mesh.Dimension() - 1 && !integs.empty())
      {
        // Assemble domain or boundary integrators on this element geometry type.
        CeedBasis trial_basis = trial_fespace.GetCeedBasis(ceed, geom);
        CeedBasis test_basis = test_fespace.GetCeedBasis(ceed, geom);

        MFEM_ASSERT(subsets.size() == integs.size(), "Missing integrator subset data!");
        for (std::size_t i = 0; i < integs.size(); i++)
        {
          const auto &integ = integs[i];
          const auto subset = subsets[i];
          if (!subset)
          {
            continue;
          }
          // Assemble the integrator over the elements of the given geometry data (the full
          // list or a part of it), with the given bases and geometry factors.
          auto AddSubOperator = [&](const ceed::CeedGeomFactorData &elem_data,
                                    CeedBasis integ_trial_basis, CeedBasis integ_test_basis,
                                    const ceed::CeedGeomFactorData &integ_data)
          {
            if (*subset == ceed::CeedElementSubset::Active &&
                elem_data.active_indices.empty())
            {
              return;
            }
            CeedElemRestriction trial_restr =
                trial_fespace.GetCeedElemRestriction(ceed, geom, elem_data, *subset);
            CeedElemRestriction test_restr =
                test_fespace.GetCeedElemRestriction(ceed, geom, elem_data, *subset);
            CeedOperator sub_op, sub_op_t = nullptr;
            integ->SetMapTypes(trial_map_type, test_map_type);
            integ->Assemble(ceed, trial_restr, test_restr, integ_trial_basis,
                            integ_test_basis, integ_data.geom_data,
                            integ_data.GetGeomDataRestriction(*subset), &sub_op);
            if (!integs_t.empty() && integs_t[i])
            {
              // The transposed form maps the test space to the trial space.
              integs_t[i]->SetMapTypes(test_map_type, trial_map_type);
              integs_t[i]->Assemble(ceed, test_restr, trial_restr, integ_test_basis,
                                    integ_trial_basis, integ_data.geom_data,
                                    integ_data.GetGeomDataRestriction(*subset), &sub_op_t);
            }
            else if (!integs_t.empty())
            {
              // A symmetric integrator is its own transpose.
              PalaceCeedCall(ceed, CeedOperatorReferenceCopy(sub_op, &sub_op_t));
            }
            // Sub-operators owned by ceed::Operator.
            op->AddSubOperator(sub_op, sub_op_t);
          };

          // Integrals over affine simplices can use a reduced basis with fewer points and
          // the corresponding geometry factors (on curved meshes, separately from the other
          // elements). This is limited to the domain integrators of vector finite element
          // spaces: H1 and boundary operators on CPUs are mostly applied through their
          // element matrices, which do not depend on the points.
          if (use_reduced_bases && &trial_fespace == &test_fespace && !use_bdr &&
              (trial_map_type == mfem::FiniteElement::H_CURL ||
               trial_map_type == mfem::FiniteElement::H_DIV) &&
              (data.affine_geom_data || !data.parts.empty()))
          {
            CeedBasis reduced_basis =
                trial_fespace.GetCeedReducedBasis(ceed, geom, integ->UsesValues());
            CeedInt num_qpts, num_reduced_qpts = 0;
            PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(trial_basis, &num_qpts));
            if (reduced_basis)
            {
              PalaceCeedCall(
                  ceed, CeedBasisGetNumQuadraturePoints(reduced_basis, &num_reduced_qpts));
            }
            if (reduced_basis && num_reduced_qpts < num_qpts)
            {
              const auto &affine = data.parts.empty() ? data : data.parts[0];
              const auto *reduced_data =
                  mesh.GetCeedAffineGeomFactorData(ceed, geom, affine, num_reduced_qpts);
              if (reduced_data)
              {
                AddSubOperator(affine, reduced_basis, reduced_basis, *reduced_data);
                if (!data.parts.empty())
                {
                  AddSubOperator(data.parts[1], trial_basis, test_basis, data.parts[1]);
                }
                continue;
              }
            }
          }
          if (split_parts && !data.parts.empty())
          {
            AddSubOperator(data.parts[0], trial_basis, test_basis, data.parts[0]);
            AddSubOperator(data.parts[1], trial_basis, test_basis, data.parts[1]);
            continue;
          }
          AddSubOperator(data, trial_basis, test_basis, data);
        }
      }
    }

    // Assemble the domain integrators restricted to the elements of given attributes.
    for (const auto &attr_list : restrictions)
    {
      for (const auto &[geom, data] : mesh.GetCeedGeomFactorData(ceed, attr_list))
      {
        if (mfem::Geometry::Dimension[geom] != mesh.Dimension())
        {
          continue;
        }
        const auto trial_map_type =
            trial_fespace.GetFEColl().GetMapType(mfem::Geometry::Dimension[geom]);
        const auto test_map_type =
            test_fespace.GetFEColl().GetMapType(mfem::Geometry::Dimension[geom]);
        CeedElemRestriction trial_restr =
            trial_fespace.GetCeedElemRestriction(ceed, geom, data, attr_list);
        CeedElemRestriction test_restr =
            test_fespace.GetCeedElemRestriction(ceed, geom, data, attr_list);
        CeedBasis trial_basis = trial_fespace.GetCeedBasis(ceed, geom);
        CeedBasis test_basis = test_fespace.GetCeedBasis(ceed, geom);
        for (std::size_t k = 0; k < domain_integs.size(); k++)
        {
          if (domain_integ_attr[k] != attr_list)
          {
            continue;
          }
          const auto &integ = domain_integs[k];
          CeedOperator sub_op, sub_op_t = nullptr;
          integ->SetMapTypes(trial_map_type, test_map_type);
          integ->Assemble(ceed, trial_restr, test_restr, trial_basis, test_basis,
                          data.geom_data, data.geom_data_restr, &sub_op);
          if (!domain_integs_t.empty() && domain_integs_t[k])
          {
            // The transposed form maps the test space to the trial space.
            domain_integs_t[k]->SetMapTypes(test_map_type, trial_map_type);
            domain_integs_t[k]->Assemble(ceed, test_restr, trial_restr, test_basis,
                                         trial_basis, data.geom_data, data.geom_data_restr,
                                         &sub_op_t);
          }
          else if (!domain_integs_t.empty())
          {
            // A symmetric integrator is its own transpose.
            PalaceCeedCall(ceed, CeedOperatorReferenceCopy(sub_op, &sub_op_t));
          }
          op->AddSubOperator(sub_op, sub_op_t, attr_list);  // Owned by ceed::Operator
        }
      }
    }
  }

  // Finalize the operator (call CeedOperatorCheckReady).
  op->Finalize();

  return op;
}

std::unique_ptr<hypre::HypreCSRMatrix> BilinearForm::FullAssemble(const ceed::Operator &op,
                                                                  bool skip_zeros, bool set)
{
  perf::ScopedTally t(perf::AssemblyTally(perf::AssemblyKind::FULL));
  return ceed::CeedOperatorFullAssemble(op, skip_zeros, set);
}

namespace
{

bool UseFullAssembly(const FiniteElementSpace &trial_fespace,
                     const FiniteElementSpace &test_fespace, int pa_order_threshold)
{
  // Returns order such that the minimum for all element types is 1. MFEM's
  // RT_FECollection actually already returns order + 1 for GetOrder() for historical
  // reasons.
  const auto &trial_fec = trial_fespace.GetFEColl();
  const auto &test_fec = test_fespace.GetFEColl();
  int max_order = std::max(
      dynamic_cast<const mfem::L2_FECollection *>(&trial_fec) ? trial_fec.GetOrder() + 1
                                                              : trial_fec.GetOrder(),
      dynamic_cast<const mfem::L2_FECollection *>(&test_fec) ? test_fec.GetOrder() + 1
                                                             : test_fec.GetOrder());
  return (max_order < pa_order_threshold);
}

bool UseFullAssembly(const FiniteElementSpace &fespace, int pa_order_threshold)
{
  return UseFullAssembly(fespace, fespace, pa_order_threshold);
}

bool HasAffineGeometryData(const Mesh &mesh)
{
  // Whether operators on the mesh may use reduced bases for some elements.
  for (Ceed ceed : ceed::internal::GetCeedObjects())
  {
    for (const auto &[geom, data] : mesh.GetCeedGeomFactorData(ceed))
    {
      if (data.affine_geom_data || !data.parts.empty())
      {
        return true;
      }
    }
  }
  return false;
}

}  // namespace

std::unique_ptr<Operator> BilinearForm::Assemble(bool skip_zeros) const
{
  if (UseFullAssembly(trial_fespace, test_fespace, pa_order_threshold))
  {
    return FullAssemble(skip_zeros);
  }
  else
  {
    return PartialAssemble();
  }
}

std::vector<std::unique_ptr<Operator>>
BilinearForm::Assemble(const FiniteElementSpaceHierarchy &fespaces, bool skip_zeros,
                       std::size_t l0) const
{
  // Only available for square operators (same test and trial spaces).
  MFEM_VERIFY(&trial_fespace == &test_fespace &&
                  &fespaces.GetFinestFESpace() == &trial_fespace,
              "Assembly on a FiniteElementSpaceHierarchy should have the same BilinearForm "
              "spaces and fine space of the hierarchy!");

  // First partially assemble all of the operators. Any level which is fully assembled below
  // needs the contributions of the zero-coefficient elements for its sparsity pattern, and
  // the operators of the other levels are built from the same sub-operators, so element
  // skipping is disabled for all levels in that case.
  MFEM_VERIFY(l0 < fespaces.GetNumLevels(),
              "No levels available for operator coarsening (l0 = " << l0 << ")!");
  bool skip_zero_coeff_elems = this->skip_zero_coeff_elems;
  for (std::size_t l = l0; skip_zero_coeff_elems && l < fespaces.GetNumLevels(); l++)
  {
    skip_zero_coeff_elems =
        !UseFullAssembly(fespaces.GetFESpaceAtLevel(l), pa_order_threshold);
  }
  // Levels on the same mesh share the quadrature data of the first of them, unless the
  // operators use reduced bases, whose points depend on the level.
  std::vector<std::unique_ptr<ceed::Operator>> pa_ops;
  pa_ops.reserve(fespaces.GetNumLevels() - l0);
  for (std::size_t l = l0; l < fespaces.GetNumLevels(); l++)
  {
    if (l > l0 &&
        &fespaces.GetFESpaceAtLevel(l).GetMesh() ==
            &fespaces.GetFESpaceAtLevel(l - 1).GetMesh() &&
        !HasAffineGeometryData(fespaces.GetFESpaceAtLevel(l).GetMesh()))
    {
      pa_ops.push_back(
          ceed::CeedOperatorCoarsen(*pa_ops.back(), fespaces.GetFESpaceAtLevel(l)));
    }
    else
    {
      pa_ops.push_back(PartialAssemble(fespaces.GetFESpaceAtLevel(l),
                                       fespaces.GetFESpaceAtLevel(l), skip_zero_coeff_elems,
                                       true));
    }
  }

  // Construct the final operators using full or partial assemble as needed. We do not
  // force the coarse-level operator to be fully assembled always, it will be only assembled
  // as needed for parallel assembly.
  std::vector<std::unique_ptr<Operator>> ops;
  ops.reserve(fespaces.GetNumLevels() - l0);
  for (std::size_t l = l0; l < fespaces.GetNumLevels(); l++)
  {
    if (UseFullAssembly(fespaces.GetFESpaceAtLevel(l), pa_order_threshold))
    {
      ops.push_back(FullAssemble(*pa_ops[l - l0], skip_zeros));
    }
    else
    {
      ops.push_back(std::move(pa_ops[l - l0]));
    }
  }

  return ops;
}

std::unique_ptr<ceed::Operator> DiscreteLinearOperator::PartialAssemble() const
{
  perf::ScopedTally t(perf::AssemblyTally(perf::AssemblyKind::PARTIAL));
  MFEM_VERIFY(&trial_fespace.GetMesh() == &test_fespace.GetMesh(),
              "Trial and test finite element spaces must correspond to the same mesh!");
  const auto &mesh = trial_fespace.GetMesh();

  // Initialize the operator.
  auto op =
      std::make_unique<ceed::Operator>(test_fespace.GetVSize(), trial_fespace.GetVSize());

  // Assemble the libCEED operator in parallel, each thread builds a composite operator.
  // This should work fine if some threads create an empty operator (no elements or boundary
  // elements).
  PalacePragmaOmp(parallel if (ceed::internal::NumCeeds() > 1))
  {
    Ceed ceed = ceed::internal::GetCeedObjects()[utils::GetThreadNum()];
    for (const auto &[geom, data] : mesh.GetCeedGeomFactorData(ceed))
    {
      if (mfem::Geometry::Dimension[geom] == mesh.Dimension() && !domain_interps.empty())
      {
        // Assemble domain interpolators on this element geometry type.
        CeedElemRestriction trial_restr =
            trial_fespace.GetInterpCeedElemRestriction(ceed, geom, data);
        CeedElemRestriction test_restr =
            test_fespace.GetInterpRangeCeedElemRestriction(ceed, geom, data);

        // Construct the interpolator basis.
        CeedBasis interp_basis;
        const mfem::FiniteElement &trial_fe =
            *trial_fespace.GetFEColl().FiniteElementForGeometry(geom);
        const mfem::FiniteElement &test_fe =
            *test_fespace.GetFEColl().FiniteElementForGeometry(geom);
        const int trial_vdim = trial_fespace.GetVDim();
        const int test_vdim = test_fespace.GetVDim();
        ceed::InitInterpolatorBasis(trial_fe, test_fe, trial_vdim, test_vdim, ceed,
                                    &interp_basis);

        for (const auto &interp : domain_interps)
        {
          CeedOperator sub_op, sub_op_t;
          interp->Assemble(ceed, trial_restr, test_restr, interp_basis, &sub_op, &sub_op_t);
          op->AddSubOperator(sub_op, sub_op_t);  // Sub-operator owned by ceed::Operator
        }

        // Basis is owned by the operator.
        PalaceCeedCall(ceed, CeedBasisDestroy(&interp_basis));
      }
    }
  }

  // Finalize the operator (call CeedOperatorCheckReady).
  op->Finalize();

  // Construct dof multiplicity vector for scaling to account for dofs shared between
  // elements (on host, then copy to device).
  Vector test_multiplicity(test_fespace.GetVSize());
  test_multiplicity = 0.0;
  auto *h_mult = test_multiplicity.HostReadWrite();
  PalacePragmaOmp(parallel)
  {
    mfem::Array<int> dofs;
    mfem::DofTransformation dof_trans;
    PalacePragmaOmp(for schedule(static))
    for (int i = 0; i < test_fespace.GetMesh().GetNE(); i++)
    {
      test_fespace.Get().GetElementVDofs(i, dofs, dof_trans);
      for (int j = 0; j < dofs.Size(); j++)
      {
        const int k = dofs[j];
        PalacePragmaOmp(atomic update)
        h_mult[(k >= 0) ? k : -1 - k] += 1.0;
      }
    }
  }
  test_multiplicity.UseDevice(true);
  test_multiplicity.Reciprocal();
  op->SetDofMultiplicity(std::move(test_multiplicity));

  return op;
}

}  // namespace palace
