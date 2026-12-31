// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <memory>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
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

TEST_CASE("Surface flux through a flat wall without a center",
          "[surfaceflux][Serial][Parallel]")
{
  // Set the quadrature order here, and restore the old one when the test ends.
  test::IntegrationSettingsGuard guard;
  fem::DefaultIntegrationOrder::p_trial = 1;

  // A box of size 1 x 1 x 0.7 filled with vacuum. The top face (z = 0.7) is attribute 6.
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON, 1.0, 1.0, 0.7));
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh));

  config::MaterialData material;
  material.attributes = {1};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC, mesh);

  mfem::H1_FECollection h1_fec(1, 3);
  mfem::ND_FECollection nd_fec(1, 3);
  FiniteElementSpace h1_fespace(mesh, &h1_fec), nd_fespace(mesh, &nd_fec);

  // A uniform field E = (0, 0, 1), so the flux out of the top face is exactly its area, 1.
  GridFunction E(nd_fespace, false);
  mfem::Vector ez(3);
  ez = 0.0;
  ez(2) = 1.0;
  mfem::VectorConstantCoefficient field(ez);
  E.Real().ProjectCoefficient(field);

  // Entry 1 gives a center inside the box, entry 2 leaves it out.
  config::SurfaceFluxData with_center;
  with_center.type = SurfaceFlux::ELECTRIC;
  with_center.attributes = {6};
  with_center.center = {0.5, 0.5, 0.35};
  with_center.no_center = false;
  config::SurfaceFluxData without_center = with_center;
  without_center.no_center = true;

  config::BoundaryPostData postpro;
  postpro.flux.emplace(1, with_center);
  postpro.flux.emplace(2, without_center);
  SurfacePostOperator surf_post_op(postpro, ProblemType::ELECTROSTATIC, mat_op, h1_fespace,
                                   nd_fespace);

  CHECK_THAT(surf_post_op.GetSurfaceFlux(1, &E, nullptr, 0.0).real(),
             Catch::Matchers::WithinRel(1.0, 1.0e-10));
  CHECK_THAT(surf_post_op.GetSurfaceFlux(2, &E, nullptr, 0.0).real(),
             Catch::Matchers::WithinRel(1.0, 1.0e-10));
}

}  // namespace palace
