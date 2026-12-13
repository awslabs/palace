// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "linearform.hpp"

#include <ceed/backend.h>
#include "fem/ceed_group_operator.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/libceed/ceed.hpp"
#include "fem/mesh.hpp"

namespace palace
{

struct LinearForm::AssemblyData
{
  Ceed ceed;
  CeedBasis basis;
  CeedElemRestriction restriction;
  CeedVector source = nullptr;
  CeedElemRestriction source_restriction = nullptr;
  std::vector<fem::CeedGroupOperator> groups;

  AssemblyData(Ceed ceed, CeedBasis basis, CeedElemRestriction restriction)
    : ceed(ceed), basis(basis), restriction(restriction)
  {
  }

  ~AssemblyData()
  {
    fem::DestroyGroupOperators(groups);
    PalaceCeedCall(ceed, CeedVectorDestroy(&source));
    PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&source_restriction));
  }
};

LinearForm::LinearForm(const FiniteElementSpace &fespace) : fespace(fespace) {}

LinearForm::~LinearForm() = default;

void LinearForm::AddIntegrator(mfem::Coefficient *scalar, mfem::VectorCoefficient *vector,
                               bool boundary, const mfem::Array<int> *marker)
{
  MFEM_VERIFY(!fespace.IsBroken(), "LinearForm does not support broken spaces!");
  MFEM_VERIFY(fespace.GetVDim() == 1, "LinearForm requires a scalar or H(curl) space!");
  MFEM_VERIFY(!boundary || fespace.Dimension() == fespace.SpaceDimension(),
              "LinearForm boundary loads require a full-dimensional mesh!");
  MFEM_VERIFY(!dynamic_cast<mfem::DeltaCoefficient *>(scalar) &&
                  !dynamic_cast<mfem::VectorDeltaCoefficient *>(vector),
              "LinearForm does not support point/delta coefficients!");
  const int dim = fespace.Dimension() - (boundary ? 1 : 0);
  const int map_type = fespace.GetFEColl().GetMapType(dim);
  MFEM_VERIFY(scalar ? map_type == mfem::FiniteElement::VALUE
                     : map_type == mfem::FiniteElement::H_CURL,
              "LinearForm coefficient and finite element map types do not match!");
  MFEM_VERIFY(!vector || vector->GetVDim() == fespace.SpaceDimension(),
              "LinearForm vector coefficient has the wrong dimension!");
  integrators.push_back({scalar, vector, boundary, marker != nullptr, {}});
  if (marker)
  {
    marker->Copy(integrators.back().marker);
  }
}

void LinearForm::Assemble(Vector &rhs) const
{
  rhs.SetSize(fespace.GetVSize());
  rhs.UseDevice(true);
  rhs = 0.0;
  auto &mesh = fespace.GetMesh().Get();

  // Process the context groups serially: MFEM coefficient evaluation may mutate its
  // transformations and is not generally thread safe. libCEED still executes each
  // group's transpose basis and oriented scatter on the selected device.
  for (Ceed ceed : ceed::internal::GetCeedObjects())
  {
    for (const auto &[geom, data] : fespace.GetMesh().GetCeedGeomFactorData(ceed))
    {
      const bool boundary = data.dim != mesh.Dimension();
      if (data.dim < mesh.Dimension() - 1 || data.indices.empty())
      {
        continue;
      }
      bool has_integrator = false;
      for (const auto &integ : integrators)
      {
        has_integrator |= integ.boundary == boundary;
      }
      if (!has_integrator)
      {
        continue;
      }

      CeedBasis basis = fespace.GetCeedBasis(ceed, geom);
      CeedInt nq, ncomp, qcomp;
      PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(basis, &nq));
      PalaceCeedCall(ceed, CeedBasisGetNumComponents(basis, &ncomp));
      PalaceCeedCall(ceed,
                     CeedBasisGetNumQuadratureComponents(basis, CEED_EVAL_INTERP, &qcomp));
      ncomp *= qcomp;
      MFEM_VERIFY(ncomp == 1 || ncomp == data.dim,
                  "LinearForm does not support this basis component layout!");
      const auto &ir =
          mfem::IntRules.Get(geom, fem::DefaultIntegrationOrder::Get(mesh, geom));
      MFEM_VERIFY(nq == ir.GetNPoints(),
                  "LinearForm quadrature rule does not match basis!");
      const int ne = static_cast<int>(data.indices.size());
      mfem::Vector values(ne * nq * ncomp), physical, reference(data.dim);
      values = 0.0;
      mfem::IsoparametricTransformation transformation;
      for (int e = 0; e < ne; e++)
      {
        auto *T = &transformation;
        if (boundary)
        {
          mesh.GetBdrElementTransformation(data.indices[e], T);
        }
        else
        {
          mesh.GetElementTransformation(data.indices[e], T);
        }
        for (const auto &integ : integrators)
        {
          if (integ.boundary != boundary)
          {
            continue;
          }
          if (integ.restricted)
          {
            MFEM_VERIFY(T->Attribute > 0 && T->Attribute <= integ.marker.Size(),
                        "LinearForm attribute marker is too short!");
            if (!integ.marker[T->Attribute - 1])
            {
              continue;
            }
          }
          for (int q = 0; q < nq; q++)
          {
            const auto &ip = ir.IntPoint(q);
            T->SetIntPoint(&ip);
            const double weight = ip.weight * T->Weight();
            if (integ.scalar)
            {
              values[e * nq + q] += weight * integ.scalar->Eval(*T, ip);
            }
            else
            {
              integ.vector->Eval(physical, *T, ip);
              T->InverseJacobian().Mult(physical, reference);
              for (int c = 0; c < ncomp; c++)
              {
                values[(e * ncomp + c) * nq + q] += weight * reference[c];
              }
            }
          }
        }
      }

      const auto restriction = fespace.GetCeedElemRestriction(ceed, geom, data);
      AssemblyData *cached = nullptr;
      for (const auto &entry : assembly_data)
      {
        if (entry->ceed == ceed && entry->basis == basis &&
            entry->restriction == restriction)
        {
          cached = entry.get();
          break;
        }
      }
      if (!cached)
      {
        auto entry = std::make_unique<AssemblyData>(ceed, basis, restriction);
        cached = entry.get();
        PalaceCeedCall(ceed, CeedVectorCreate(ceed, values.Size(), &cached->source));
        const CeedInt strides[] = {1, nq, nq * ncomp};
        PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(ceed, ne, nq, ncomp,
                                                              values.Size(), strides,
                                                              &cached->source_restriction));
        CeedQFunction qf;
        PalaceCeedCall(ceed, CeedQFunctionCreateIdentity(ceed, ncomp, CEED_EVAL_NONE,
                                                         CEED_EVAL_INTERP, &qf));
        cached->groups.resize(1);
        auto &group = cached->groups.front();
        group.ceed = ceed;
        PalaceCeedCall(ceed, CeedOperatorCreate(ceed, qf, nullptr, nullptr, &group.op));
        PalaceCeedCall(ceed, CeedQFunctionDestroy(&qf));
        PalaceCeedCall(ceed,
                       CeedOperatorSetField(group.op, "input", cached->source_restriction,
                                            CEED_BASIS_NONE, cached->source));
        PalaceCeedCall(ceed, CeedOperatorSetField(group.op, "output", restriction, basis,
                                                  CEED_VECTOR_ACTIVE));
        PalaceCeedCall(ceed, CeedOperatorCheckReady(group.op));
        assembly_data.push_back(std::move(entry));
      }
      // Keep the compiled operator, but refresh every coefficient value on each call.
      PalaceCeedCall(ceed, CeedVectorSetArray(cached->source, CEED_MEM_HOST,
                                              CEED_COPY_VALUES, values.GetData()));
      fem::ApplyAddGroupOperators(cached->groups, {}, rhs);
    }
  }
}

}  // namespace palace
