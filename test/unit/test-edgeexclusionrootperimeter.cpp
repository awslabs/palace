// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The exclusion of listed segments (EdgeExcludeSegments) of an automatic-edge interface
// without LocalizeEdgeEnergy, whose metal perimeter the surface post set-up holds on the
// root alone: every rank sets up without a stop (the exclusion runs where the perimeter is
// held), and the root's exclusion record is that of the same set-up on one rank; the
// classified trees' form (the exclusion-energy export) likewise.

#include <array>
#include <memory>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/edgedistance.hpp"

namespace palace
{

namespace
{

// The record of the set-up on `comm`: a flat box whose bottom face (attribute 1, the SA
// sheet) holds a checkerboard of PEC squares (attribute 7); one automatic-edge SA entry
// with one listed segment far from the box.
EdgeExclusionRecord SetUpRecord(MPI_Comm comm, bool classified)
{
  auto serial =
      mfem::Mesh::MakeCartesian3D(24, 24, 1, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.25);
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    mfem::Vector c(3);
    mfem::ElementTransformation *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(serial.GetBdrElementGeometry(be)), c);
    const bool metal =
        c(2) < 1.0e-12 && (static_cast<int>(6.0 * c(0)) + static_cast<int>(6.0 * c(1))) % 2;
    serial.SetBdrAttribute(be, metal ? 7 : serial.GetBdrAttribute(be));
  }
  serial.SetAttributes();
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, serial));
  mfem::H1_FECollection h1_fec(1, 3);
  mfem::ND_FECollection nd_fec(1, 3);
  FiniteElementSpace h1_fespace(mesh, &h1_fec), nd_fespace(mesh, &nd_fec);
  config::MaterialData material;
  material.attributes = {1};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC, mesh);
  config::BoundaryData boundaries;
  boundaries.pec.attributes = {7};
  config::InterfaceDielectricData dielectric;
  dielectric.type = InterfaceDielectric::SA;
  dielectric.attributes = {1};
  dielectric.automatic_edges = true;
  dielectric.edge_distances = {0.01};
  dielectric.localize_edge_energy = false;
  dielectric.edge_exclude_segments = {{10.0, 10.0, 10.0, 10.5, 10.0, 10.0}};
  dielectric.edge_exclude_segment_tolerance = 1.0e-3;
  boundaries.postpro.dielectric.emplace(1, std::move(dielectric));
  SurfacePostOperator post(boundaries.postpro, ProblemType::ELECTROSTATIC, mat_op,
                           h1_fespace, nd_fespace, {}, &boundaries, nullptr, classified);
  const auto &data = post.eps_surfs.at(1);
  REQUIRE(data.edge_distance_tree);
  CHECK(data.edge_distance_tree->Size() > 0);
  CHECK(static_cast<bool>(data.classified_edge_distance_tree) == classified);
  REQUIRE(data.edge_exclusion);
  return *data.edge_exclusion;
}

}  // namespace

TEST_CASE("EdgeExclusionBySegmentsWithThePerimeterOnTheRoot",
          "[edgedistance][Serial][Parallel]")
{
  for (const bool classified : {false, true})
  {
    const auto mine = SetUpRecord(Mpi::World(), classified);  // no stop on any rank
    if (!Mpi::Root(Mpi::World()))
    {
      continue;  // the record is the root's
    }
    const auto one = SetUpRecord(MPI_COMM_SELF, classified);
    CHECK(one.perimeter_count > 0);
    CHECK(mine.exclude_segments_count == 1);
    CHECK(mine.perimeter_count == one.perimeter_count);
    CHECK(mine.excluded_perimeter_count == 0);
    CHECK(mine.removed_runs == one.removed_runs);
    CHECK(mine.listed_chains == one.listed_chains);
    CHECK(mine.tolerance == one.tolerance);
    CHECK_THAT(mine.perimeter_length,
               Catch::Matchers::WithinRel(one.perimeter_length, 1.0e-12));
    CHECK(mine.excluded_perimeter_length == 0.0);
  }
}

}  // namespace palace
