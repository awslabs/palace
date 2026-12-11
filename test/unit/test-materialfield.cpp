// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <functional>
#include <memory>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "fem/bilinearform.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/libceed/ceed.hpp"
#include "fem/materialfield.hpp"
#include "fem/mesh.hpp"
#include "linalg/hypre.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// Build a per-attribute scalar coefficient using the mesh's local libCEED attribute
// mapping. `value(global_attr)` returns the coefficient for a global domain attribute.
MaterialPropertyCoefficient
MakeAttributeCoefficient(const Mesh &mesh, const std::function<double(int)> &value)
{
  const auto &loc_attr = mesh.GetCeedAttributes();
  mfem::Array<int> attr_mat(loc_attr.size());
  mfem::DenseTensor mat_coeff;
  mat_coeff.SetSize(1, 1, loc_attr.size());
  for (const auto &[global_attr, ceed_attr] : loc_attr)
  {
    attr_mat[ceed_attr - 1] = ceed_attr - 1;
    mat_coeff(0, 0, ceed_attr - 1) = value(global_attr);
  }
  return MaterialPropertyCoefficient(attr_mat, mat_coeff);
}

// Unit scalar coefficient (times `a`) over all attributes, used so that a field supplies
// the property value while the sign/scaling stays in the attribute coefficient.
MaterialPropertyCoefficient UnitCoefficient(const Mesh &mesh, double a)
{
  const auto &loc_attr = mesh.GetCeedAttributes();
  mfem::Array<int> attr_mat(loc_attr.size());
  mfem::DenseTensor mat_coeff;
  mat_coeff.SetSize(1, 1, loc_attr.size());
  for (const auto &[global_attr, ceed_attr] : loc_attr)
  {
    attr_mat[ceed_attr - 1] = ceed_attr - 1;
    mat_coeff(0, 0, ceed_attr - 1) = 1.0;
  }
  return MaterialPropertyCoefficient(attr_mat, mat_coeff, a);
}

// Relative error of the operators A and B applied to a deterministic test vector.
double RelativeOperatorError(const Operator &A, const Operator &B, MPI_Comm comm)
{
  const int in_size = A.Width(), out_size = A.Height();
  Vector x(in_size), y1(out_size), y2(out_size);
  for (int i = 0; i < in_size; i++)
  {
    x[i] = 0.3 + std::sin(1.7 * (i + 1)) + 0.1 * (i % 7);
  }
  A.Mult(x, y1);
  B.Mult(x, y2);
  y1 -= y2;
  double err = y1.Norml2(), ref = y2.Norml2();
  Mpi::GlobalSum(1, &err, comm);
  Mpi::GlobalSum(1, &ref, comm);
  return (ref > 0.0) ? err / ref : err;
}

// Initialize the libCEED integration order, normally configured by
// IoData::CheckConfiguration.
void SetIntegrationOrder(int p)
{
  fem::DefaultIntegrationOrder::p_trial = p;
  fem::DefaultIntegrationOrder::q_order_jac = true;
  fem::DefaultIntegrationOrder::q_order_extra_pk = 0;
  fem::DefaultIntegrationOrder::q_order_extra_qk = 0;
}

}  // namespace

// A grid function that is exactly constant on every element must reproduce the
// attribute-based constant material assembly exactly. Every element is assigned its own
// attribute and an arbitrary value, exercising the full attribute/material mapping.
TEST_CASE("MaterialField elementwise-constant H1 mass equivalence",
          "[materialfield][Serial][Parallel]")
{
  constexpr int nx = 6, ny = 4;
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian2D(nx, ny, mfem::Element::QUADRILATERAL, false, 2.0, 1.0));
  for (int e = 0; e < serial_mesh->GetNE(); e++)
  {
    serial_mesh->SetAttribute(e, 1 + (e % 11));
  }
  serial_mesh->SetAttributes();
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh mesh(std::move(par_mesh));

  constexpr int order = 1;
  SetIntegrationOrder(order);
  auto fec = std::make_unique<mfem::H1_FECollection>(order, mesh.Dimension());
  FiniteElementSpace fespace(mesh, fec.get());

  auto value = [](int attr) { return 0.75 + 0.37 * attr - 0.01 * attr * attr; };
  MaterialPropertyCoefficient Q = MakeAttributeCoefficient(mesh, value);

  BilinearForm a_ref(fespace);
  a_ref.AddDomainIntegrator<MassIntegrator>(Q);
  auto A_ref = a_ref.FullAssemble(false);

  // Elementwise-constant (L2, order 0) material field matching the per-element values.
  mfem::L2_FECollection l2_fec(0, mesh.Dimension());
  mfem::ParFiniteElementSpace l2_fes(&mesh.Get(), &l2_fec);
  mfem::ParGridFunction gf(&l2_fes);
  mfem::Array<int> dofs;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    l2_fes.GetElementDofs(e, dofs);
    gf(dofs[0]) = value(mesh.Get().GetAttribute(e));
  }
  MaterialField field(gf);

  BilinearForm a_field(fespace);
  a_field.AddDomainIntegrator<MassIntegrator>().SetMaterialField(&field);
  auto A_field = a_field.FullAssemble(false);

  CHECK(RelativeOperatorError(*A_ref, *A_field, Mpi::World()) < 1.0e-13);
}

// Use MFEM's independent element assembly to check quadrature association and the
// reciprocal of a varying permeability on both triangles and quadrilaterals.
TEST_CASE("MaterialField varying diffusion matches MFEM",
          "[materialfield][Serial][Parallel]")
{
  const auto type = GENERATE(mfem::Element::QUADRILATERAL, mfem::Element::TRIANGLE);
  auto serial_mesh = mfem::Mesh::MakeCartesian2D(5, 3, type, false, 1.5, 1.0);
  Mesh mesh(Mpi::World(), serial_mesh);

  constexpr int order = 2;
  SetIntegrationOrder(order);
  mfem::H1_FECollection fec(order, mesh.Dimension());
  FiniteElementSpace fespace(mesh, &fec);

  mfem::ParGridFunction gf(&fespace.Get());
  mfem::FunctionCoefficient coeff([](const mfem::Vector &x)
                                  { return 1.25 + 0.5 * x(0) - 0.75 * x(1) * x(1); });
  gf.ProjectCoefficient(coeff);

  mfem::GridFunctionCoefficient gf_coeff(&gf);
  mfem::TransformedCoefficient inv_coeff(&gf_coeff,
                                         [](double value) { return 1.0 / value; });
  const auto geom =
      type == mfem::Element::TRIANGLE ? mfem::Geometry::TRIANGLE : mfem::Geometry::SQUARE;
  const auto &rule =
      mfem::IntRules.Get(geom, fem::DefaultIntegrationOrder::Get(mesh, geom));
  mfem::BilinearForm reference(&fespace.Get());
  reference.AddDomainIntegrator(new mfem::DiffusionIntegrator(inv_coeff, &rule));
  reference.Assemble(0);
  reference.Finalize(0);

  MaterialField reciprocal(gf, true);
  const auto unit = UnitCoefficient(mesh, 1.0);
  BilinearForm form(fespace);
  form.AddDomainIntegrator<DiffusionIntegrator>(unit).SetMaterialField(&reciprocal);
  const auto actual = form.FullAssemble(false);
  CHECK(RelativeOperatorError(reference.SpMat(), *actual, Mpi::World()) < 1.0e-12);
}

// The mode-solver domain integrators must reproduce the constant material assembly when a
// matching constant field is attached and the attribute coefficient is reduced to a unit
// (sign-only) coefficient, for each sign convention used by the mode operator.
TEST_CASE("Mode integrator material field equivalence", "[materialfield][Serial][Parallel]")
{
  constexpr int order = 1;
  SetIntegrationOrder(order);
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian2D(5, 4, mfem::Element::QUADRILATERAL, false, 2.0, 1.0));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh mesh(std::move(par_mesh));

  auto nd_fec = std::make_unique<mfem::ND_FECollection>(order, mesh.Dimension());
  auto h1_fec = std::make_unique<mfem::H1_FECollection>(order, mesh.Dimension());
  FiniteElementSpace nd_fespace(mesh, nd_fec.get());
  FiniteElementSpace h1_fespace(mesh, h1_fec.get());
  MPI_Comm comm = Mpi::World();

  constexpr double muinv = 2.5;
  MaterialPropertyCoefficient mu_pos =
      MakeAttributeCoefficient(mesh, [](int) { return muinv; });
  MaterialPropertyCoefficient mu_neg = mu_pos;
  mu_neg *= -1.0;
  // Named (not temporary) unit coefficients: the integrator stores a pointer to them.
  MaterialPropertyCoefficient mu_unit_pos = UnitCoefficient(mesh, 1.0);
  MaterialPropertyCoefficient mu_unit_neg = UnitCoefficient(mesh, -1.0);

  // Elementwise-constant (L2, order 0) inverse permeability field.
  mfem::L2_FECollection l2_fec(0, mesh.Dimension());
  mfem::ParFiniteElementSpace l2_fes(&mesh.Get(), &l2_fec);
  mfem::ParGridFunction mu_gf(&l2_fes);
  mfem::Array<int> dofs;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    l2_fes.GetElementDofs(e, dofs);
    mu_gf(dofs[0]) = muinv;
  }
  MaterialField mu_field(mu_gf);

  // ND mass: +muinv.
  {
    BilinearForm ref(nd_fespace);
    ref.AddDomainIntegrator<VectorFEMassIntegrator>(mu_pos);
    auto A_ref = ref.FullAssemble(false);
    BilinearForm field(nd_fespace);
    field.AddDomainIntegrator<VectorFEMassIntegrator>(mu_unit_pos)
        .SetMaterialField(&mu_field);
    auto A_field = field.FullAssemble(false);
    CHECK(RelativeOperatorError(*A_ref, *A_field, comm) < 1.0e-13);
  }

  // Curl-curl (2D scalar): +muinv.
  {
    BilinearForm ref(nd_fespace);
    ref.AddDomainIntegrator<CurlCurlIntegrator>(mu_pos);
    auto A_ref = ref.FullAssemble(false);
    BilinearForm field(nd_fespace);
    field.AddDomainIntegrator<CurlCurlIntegrator>(mu_unit_pos).SetMaterialField(&mu_field);
    auto A_field = field.FullAssemble(false);
    CHECK(RelativeOperatorError(*A_ref, *A_field, comm) < 1.0e-13);
  }

  // Mixed gradient (H1 trial, ND test): -muinv.
  {
    BilinearForm ref(h1_fespace, nd_fespace);
    ref.AddDomainIntegrator<MixedVectorGradientIntegrator>(mu_neg);
    auto A_ref = ref.FullAssemble(false);
    BilinearForm field(h1_fespace, nd_fespace);
    field.AddDomainIntegrator<MixedVectorGradientIntegrator>(mu_unit_neg)
        .SetMaterialField(&mu_field);
    auto A_field = field.FullAssemble(false);
    CHECK(RelativeOperatorError(*A_ref, *A_field, comm) < 1.0e-13);
  }

  // H1 diffusion: -muinv.
  {
    BilinearForm ref(h1_fespace);
    ref.AddDomainIntegrator<DiffusionIntegrator>(mu_neg);
    auto A_ref = ref.FullAssemble(false);
    BilinearForm field(h1_fespace);
    field.AddDomainIntegrator<DiffusionIntegrator>(mu_unit_neg).SetMaterialField(&mu_field);
    auto A_field = field.FullAssemble(false);
    CHECK(RelativeOperatorError(*A_ref, *A_field, comm) < 1.0e-13);
  }
}

}  // namespace palace
