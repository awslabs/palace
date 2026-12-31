// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

namespace palace
{

namespace
{

// The electric flux of a uniform field in vacuum through the boundary attribute, without a
// center.
double UniformFieldFlux(mfem::Mesh &serial_mesh, int attribute,
                        const std::vector<double> &field)
{
  test::IntegrationSettingsGuard guard;
  fem::DefaultIntegrationOrder::p_trial = 1;
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial_mesh));

  config::MaterialData material;
  material.attributes = {1};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC, mesh);

  mfem::H1_FECollection h1_fec(1, 3);
  mfem::ND_FECollection nd_fec(1, 3);
  FiniteElementSpace h1_fespace(mesh, &h1_fec), nd_fespace(mesh, &nd_fec);
  GridFunction E(nd_fespace, false);
  mfem::Vector value(3);
  std::copy(field.begin(), field.end(), value.begin());
  mfem::VectorConstantCoefficient coeff(value);
  E.Real().ProjectCoefficient(coeff);

  config::SurfaceFluxData flux;
  flux.type = SurfaceFlux::ELECTRIC;
  flux.attributes = {attribute};
  config::BoundaryPostData postpro;
  postpro.flux.emplace(1, flux);
  SurfacePostOperator surf_post_op(postpro, ProblemType::ELECTROSTATIC, mat_op, h1_fespace,
                                   nd_fespace);
  return surf_post_op.GetSurfaceFlux(1, &E, nullptr, 0.0).real();
}

mfem::Mesh Box()
{
  return mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON, 1.0, 1.0, 0.7);
}

}  // namespace

TEST_CASE("Surface flux without a center points out of a flat exterior boundary",
          "[surfaceflux][Serial][Parallel]")
{
  // On the box of size 1 x 1 x 0.7, attribute 1 is the bottom face and 6 is the top face.
  using Catch::Matchers::WithinRel;
  SECTION("Top and bottom of a box")
  {
    auto mesh = Box();
    CHECK_THAT(UniformFieldFlux(mesh, 6, {0.0, 0.0, 1.0}), WithinRel(1.0, 1.0e-10));
    CHECK_THAT(UniformFieldFlux(mesh, 1, {0.0, 0.0, 1.0}), WithinRel(-1.0, 1.0e-10));
  }
  SECTION("Top of a tilted box")
  {
    // Rotate the box about the x-axis, together with the field.
    auto mesh = Box();
    const double c = std::cos(0.4), s = std::sin(0.4);
    mesh.Transform(
        [&](const mfem::Vector &x, mfem::Vector &y)
        {
          y = x;
          y(1) = c * x(1) - s * x(2);
          y(2) = s * x(1) + c * x(2);
        });
    CHECK_THAT(UniformFieldFlux(mesh, 6, {0.0, -s, c}), WithinRel(1.0, 1.0e-10));
  }
  SECTION("Step of an L-shaped domain")
  {
    // Keep x < 0.25 or z < 0.175 of the box. The step at z = 0.175 is below the center of
    // the mesh, so the domain is on the side of the step away from the center.
    auto box = Box();
    mfem::Array<int> keep(1);
    keep[0] = 1;
    for (int e = 0; e < box.GetNE(); e++)
    {
      mfem::Vector x(3);
      box.GetElementCenter(e, x);
      box.SetAttribute(e, (x(0) < 0.25 || x(2) < 0.175) ? 1 : 2);
    }
    box.SetAttributes();
    auto submesh = mfem::SubMesh::CreateFromDomain(box, keep);
    mfem::Mesh mesh(submesh);
    for (int be = 0; be < mesh.GetNBE(); be++)
    {
      mfem::Vector x(3);
      auto &T = *mesh.GetBdrElementTransformation(be);
      T.Transform(mfem::Geometries.GetCenter(T.GetGeometryType()), x);
      mesh.SetBdrAttribute(be, (std::abs(x(2) - 0.175) < 1.0e-6) ? 2 : 1);
    }
    mesh.SetAttributes();
    CHECK_THAT(UniformFieldFlux(mesh, 2, {0.0, 0.0, 1.0}), WithinRel(0.75, 1.0e-10));
  }
}

TEST_CASE("Surface flux through a flat interior boundary requires a center",
          "[surfaceflux][Serial][Parallel]")
{
  // Add the plane z = 0.35 in the middle of the box as a boundary with attribute 7.
  auto mesh = Box();
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    mfem::Vector x(3);
    auto &T = *mesh.GetFaceTransformation(f);
    T.Transform(mfem::Geometries.GetCenter(T.GetGeometryType()), x);
    if (std::abs(x(2) - 0.35) < 1.0e-6)
    {
      auto *face = mesh.GetFace(f)->Duplicate(&mesh);
      face->SetAttribute(7);
      mesh.AddBdrElement(face);
    }
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  CHECK_THROWS_WITH(UniformFieldFlux(mesh, 7, {0.0, 0.0, 1.0}),
                    Catch::Matchers::ContainsSubstring("requires \"Center\""));
}

}  // namespace palace
