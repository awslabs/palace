// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// A stop of the surface post set-up on the root or on a helper is raised on every rank with
// the same named words (StopEveryRankIfAny): an interface whose edge exclusion attributes
// remove its whole perimeter (a perimeter held on the root alone), and a share of an
// edge-distance tree whose source is not a whole tree (its cut stops on the ranks that cut:
// the root alone, or every helper; each other rank's receive gets a failure header).

#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/edgedistance.hpp"
#include "utils/geodata.hpp"

namespace palace
{

using Catch::Matchers::ContainsSubstring;

TEST_CASE("EdgeExclusionOfTheWholePerimeterStopsEveryRank",
          "[edgedistance][Serial][Parallel]")
{
  // A flat box whose bottom face (attribute 1, the SA sheet) holds a checkerboard of PEC
  // squares (attribute 7); an SA entry whose perimeter is the squares' edges and whose
  // exclusion attributes are the squares themselves: no perimeter is left.
  const MPI_Comm comm = Mpi::World();
  auto serial =
      mfem::Mesh::MakeCartesian3D(12, 12, 1, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.25);
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    mfem::Vector c(3);
    mfem::ElementTransformation *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(serial.GetBdrElementGeometry(be)), c);
    const bool metal =
        c(2) < 1.0e-12 && (static_cast<int>(3.0 * c(0)) + static_cast<int>(3.0 * c(1))) % 2;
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
  dielectric.edge_attributes = {7};
  dielectric.edge_exclude_attributes = {7};
  dielectric.edge_distances = {0.01};
  dielectric.localize_edge_energy = false;
  boundaries.postpro.dielectric.emplace(1, std::move(dielectric));
  mfem::err.Disable();  // the root's stop prints its text before it throws
  REQUIRE_THROWS_WITH(
      SurfacePostOperator(boundaries.postpro, ProblemType::ELECTROSTATIC, mat_op,
                          h1_fespace, nd_fespace, {}, &boundaries, nullptr, false),
      ContainsSubstring("The surface post set-up stopped in the edge-distance tree of "
                        "edge attributes") &&
          ContainsSubstring("removed the entire perimeter"));
  mfem::err.Enable();
}

TEST_CASE("EdgeDistanceShareStopIsRaisedOnEveryRank", "[edgedistance][Parallel]")
{
  // The root's source is a trim, not a whole tree: a part's cut from it stops (on the root
  // alone for one group; on every helper for groups of 2 and 1).
  const MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  if (size == 1)
  {
    SKIP("One rank cuts no part: no stop to tell");
  }
  std::shared_ptr<const EdgeDistanceTree> source;
  if (Mpi::Root(comm))
  {
    std::vector<mesh::BoundaryEdgeSegment> segments;
    for (int i = 0; i < 400; i++)
    {
      segments.push_back({{0.025 * i, 0.5, 0.0}, {0.025 * (i + 1), 0.5, 0.0}});
    }
    const auto whole = std::make_shared<EdgeDistanceTree>(std::move(segments));
    const EdgeDistanceTree::QueryBox box{{0.0, 0.4, -0.1}, {1.0, 0.6, 0.1}};
    source = whole->Trimmed({box}, {whole->TrimReachSquared(box)}, 0, "the test tree");
    REQUIRE(source->IsTrimmed());
  }
  const double strip = 10.0 / size;
  const std::vector<EdgeDistanceTree::QueryBox> boxes = {
      {{rank * strip, 0.4, -0.1}, {(rank + 1) * strip, 0.6, 0.1}}};
  mfem::err.Disable();  // each stop prints its text before it throws
  for (const int group : {size, 2, 1})
  {
    REQUIRE_THROWS_WITH(ShareEdgeDistanceTree(source, boxes, "the test tree", comm, group),
                        ContainsSubstring("The surface post set-up stopped in the "
                                          "edge-distance tree of the test tree"));
  }
  mfem::err.Enable();
}

}  // namespace palace
