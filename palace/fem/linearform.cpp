// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "linearform.hpp"

#include <ceed/backend.h>
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/libceed/ceed.hpp"
#include "fem/mesh.hpp"
#include "utils/geodata.hpp"

namespace palace
{

void LinearForm::AddIntegrator(mfem::Coefficient *scalar, mfem::VectorCoefficient *vector,
                               bool boundary, std::optional<std::vector<int>> attributes)
{
  MFEM_VERIFY(!fespace.IsBroken(), "LinearForm does not support broken spaces!");
  MFEM_VERIFY(fespace.GetVDim() == 1, "LinearForm requires a scalar or H(curl) space!");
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
  if (attributes)
  {
    MFEM_VERIFY(std::ranges::is_sorted(*attributes) &&
                    (attributes->empty() || attributes->front() > 0),
                "Expected a sorted list of positive global attributes!");
  }
  integrators.push_back({scalar, vector, boundary, std::move(attributes)});
}

void LinearForm::AssembleEmbedded(Vector &rhs) const
{
  mfem::LinearForm form(&fespace.Get());
  std::vector<mfem::Array<int>> markers(integrators.size());
  for (std::size_t i = 0; i < integrators.size(); ++i)
  {
    const auto &load = integrators[i];
    if (load.attributes && load.attributes->empty())
    {
      continue;
    }
    mfem::LinearFormIntegrator *integ;
    if (load.boundary)
    {
      if (load.vector)
      {
        integ = new VectorFEBoundaryLFIntegrator(*load.vector);
      }
      else
      {
        integ = new BoundaryLFIntegrator(*load.scalar);
      }
    }
    else
    {
      if (load.vector)
      {
        integ = new VectorFEDomainLFIntegrator(*load.vector);
      }
      else
      {
        integ = new DomainLFIntegrator(*load.scalar);
      }
    }
    if (load.attributes)
    {
      const auto &attrs = load.boundary ? fespace.GetParMesh().bdr_attributes
                                        : fespace.GetParMesh().attributes;
      markers[i] =
          mesh::AttrToMarker(attrs.Size() ? attrs.Max() : 0, *load.attributes, true);
      if (load.boundary)
      {
        form.AddBoundaryIntegrator(integ, markers[i]);
      }
      else
      {
        form.AddDomainIntegrator(integ, markers[i]);
      }
    }
    else if (load.boundary)
    {
      form.AddBoundaryIntegrator(integ);
    }
    else
    {
      form.AddDomainIntegrator(integ);
    }
  }
  form.UseFastAssembly(false);
  form.UseDevice(false);
  form.Assemble();
  rhs.UseDevice(false);
  rhs = form;
  rhs.UseDevice(true);
}

namespace
{

void ApplyLoad(Ceed ceed, CeedBasis basis, CeedElemRestriction restriction, int ne, int nq,
               int ncomp, const Vector &values, Vector &rhs)
{
  CeedElemRestriction src_restr;
  const CeedInt strides[] = {1, nq, nq * ncomp};
  PalaceCeedCall(ceed, CeedElemRestrictionCreateStrided(ceed, ne, nq, ncomp, values.Size(),
                                                        strides, &src_restr));
  CeedQFunction qf;
  CeedOperator op;
  PalaceCeedCall(ceed, CeedQFunctionCreateIdentity(ceed, ncomp, CEED_EVAL_NONE,
                                                   CEED_EVAL_INTERP, &qf));
  PalaceCeedCall(ceed, CeedOperatorCreate(ceed, qf, nullptr, nullptr, &op));
  PalaceCeedCall(ceed, CeedOperatorSetField(op, "input", src_restr, CEED_BASIS_NONE,
                                            CEED_VECTOR_ACTIVE));
  PalaceCeedCall(
      ceed, CeedOperatorSetField(op, "output", restriction, basis, CEED_VECTOR_ACTIVE));
  CeedVector input, output;
  ceed::InitCeedVector(values, ceed, &input);
  const auto mem = ceed::GetUsableMemType(ceed);
  PalaceCeedCall(ceed, CeedVectorCreate(ceed, rhs.Size(), &output));
  PalaceCeedCall(ceed, CeedVectorSetArray(output, mem, CEED_USE_POINTER,
                                          rhs.ReadWrite(mem == CEED_MEM_DEVICE)));
  PalaceCeedCall(ceed, CeedOperatorApplyAdd(op, input, output, CEED_REQUEST_IMMEDIATE));
  PalaceCeedCall(ceed, CeedVectorDestroy(&output));
  PalaceCeedCall(ceed, CeedVectorDestroy(&input));
  PalaceCeedCall(ceed, CeedOperatorDestroy(&op));
  PalaceCeedCall(ceed, CeedQFunctionDestroy(&qf));
  PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&src_restr));
}

void FillLoad(const mfem::ParMesh &mesh, const ceed::CeedGeomFactorData &data,
              const mfem::IntegrationRule &ir, int ncomp, bool boundary,
              mfem::Coefficient *scalar, mfem::VectorCoefficient *vector, Vector &values)
{
  const int nq = ir.GetNPoints();
  mfem::Vector physical, reference(data.dim);
  mfem::IsoparametricTransformation T;
  for (std::size_t e = 0; e < data.indices.size(); ++e)
  {
    if (boundary)
    {
      mesh.GetBdrElementTransformation(data.indices[e], &T);
    }
    else
    {
      mesh.GetElementTransformation(data.indices[e], &T);
    }
    for (int q = 0; q < nq; ++q)
    {
      const auto &ip = ir.IntPoint(q);
      T.SetIntPoint(&ip);
      const double weight = ip.weight * T.Weight();
      if (scalar)
      {
        values[e * nq + q] = weight * scalar->Eval(T, ip);
      }
      else
      {
        vector->Eval(physical, T, ip);
        T.InverseJacobian().Mult(physical, reference);
        for (int c = 0; c < ncomp; ++c)
        {
          values[(e * ncomp + c) * nq + q] = weight * reference[c];
        }
      }
    }
  }
}

}  // namespace

void LinearForm::Assemble(Vector &rhs) const
{
  if (fespace.Dimension() != fespace.SpaceDimension() &&
      std::ranges::any_of(integrators, &Integrator::boundary))
  {
    AssembleEmbedded(rhs);
    return;
  }
  rhs.SetSize(fespace.GetVSize());
  rhs.UseDevice(true);
  rhs = 0.0;
  const auto &mesh = fespace.GetMesh();
  for (const auto &load : integrators)
  {
    if (load.attributes && load.attributes->empty())
    {
      continue;
    }
    for (Ceed ceed : ceed::internal::GetCeedObjects())
    {
      const auto &groups =
          load.attributes
              ? mesh.GetCeedGeomFactorData(ceed, *load.attributes, load.boundary)
              : mesh.GetCeedGeomFactorData(ceed);
      for (const auto &[geom, data] : groups)
      {
        if (data.dim != mesh.Dimension() - int(load.boundary) || data.indices.empty())
        {
          continue;
        }
        auto basis = fespace.GetCeedBasis(ceed, geom);
        const int ncomp = load.vector ? data.dim : 1;
        const auto &ir =
            mfem::IntRules.Get(geom, fem::DefaultIntegrationOrder::Get(mesh.Get(), geom));
        const int ne = data.indices.size(), nq = ir.GetNPoints();
        CeedInt basis_nq;
        PalaceCeedCall(ceed, CeedBasisGetNumQuadraturePoints(basis, &basis_nq));
        MFEM_VERIFY(basis_nq == nq, "LinearForm quadrature rule does not match basis!");
        Vector values(ne * nq * ncomp);
        FillLoad(mesh.Get(), data, ir, ncomp, load.boundary, load.scalar, load.vector,
                 values);
        auto restriction =
            load.attributes
                ? fespace.GetCeedElemRestriction(ceed, geom, data, *load.attributes)
                : fespace.GetCeedElemRestriction(ceed, geom, data);
        ApplyLoad(ceed, basis, restriction, ne, nq, ncomp, values, rhs);
      }
    }
  }
}

}  // namespace palace
