// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The surface post set-up's edge-distance trees across ranks: a run with one
// LocalizeEdgeEnergy entry and one plain entry keeps the localized entry's tree whole and
// the same on every rank; every other rank receives its part of the plain entry's tree from
// the root and answers the points of its own elements as the whole tree does, bit for bit.

#include <array>
#include <cstring>
#include <memory>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/edgedistance.hpp"

namespace palace
{

TEST_CASE("EdgeDistanceTreesOfALocalizedAndAPlainEntry", "[edgedistance][Serial][Parallel]")
{
  // A flat box; on its bottom face (attribute 1) a checkerboard of PEC squares (attribute
  // 7): a long metal perimeter; the rest of the bottom face is the SA sheet (attribute 1).
  auto serial =
      mfem::Mesh::MakeCartesian3D(64, 64, 1, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.25);
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    mfem::Vector c(3);
    mfem::ElementTransformation *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(serial.GetBdrElementGeometry(be)), c);
    const bool metal =
        c(2) < 1.0e-12 &&
        (static_cast<int>(16.0 * c(0)) + static_cast<int>(16.0 * c(1))) % 2 == 0;
    serial.SetBdrAttribute(be, metal ? 7 : serial.GetBdrAttribute(be));
  }
  serial.SetAttributes();
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::H1_FECollection h1_fec(1, 3);
  mfem::ND_FECollection nd_fec(1, 3);
  FiniteElementSpace h1_fespace(mesh, &h1_fec), nd_fespace(mesh, &nd_fec);
  config::MaterialData material;
  material.attributes = {1};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC, mesh);

  config::BoundaryData boundaries;
  boundaries.pec.attributes = {7};
  for (const auto &[idx, localized] : {std::pair{1, false}, std::pair{2, true}})
  {
    config::InterfaceDielectricData dielectric;
    dielectric.type = localized ? InterfaceDielectric::MS : InterfaceDielectric::SA;
    dielectric.attributes = {localized ? 7 : 1};
    dielectric.automatic_edges = true;
    dielectric.edge_distances = {0.01};
    dielectric.localize_edge_energy = localized;
    if (!localized)
    {
      // Its own tree (a frame normal is part of a tree's key): else both entries share the
      // metal perimeter's one tree, which the localized entry keeps whole.
      dielectric.edge_frame_normal = std::array<double, 3>{0.0, 0.0, 1.0};
    }
    boundaries.postpro.dielectric.emplace(idx, std::move(dielectric));
  }
  SurfacePostOperator post(boundaries.postpro, ProblemType::ELECTROSTATIC, mat_op,
                           h1_fespace, nd_fespace, {}, &boundaries);
  const MPI_Comm comm = mesh.GetComm();
  const bool root = Mpi::Root(comm);

  // The localized entry's tree: whole on every rank and the root's, field for field.
  const auto &localized_tree = *post.eps_surfs.at(2).edge_distance_tree;
  CHECK(!localized_tree.IsTrimmed());
  std::vector<double> reals;
  std::vector<long long int> ints;
  localized_tree.Pack(reals, ints);
  auto root_reals = reals;
  auto root_ints = ints;
  long long int sizes[2] = {static_cast<long long int>(reals.size()),
                            static_cast<long long int>(ints.size())};
  Mpi::Broadcast(2, sizes, 0, comm);
  root_reals.resize(sizes[0]);
  root_ints.resize(sizes[1]);
  Mpi::Broadcast(static_cast<int>(sizes[0]), root_reals.data(), 0, comm);
  Mpi::Broadcast(static_cast<int>(sizes[1]), root_ints.data(), 0, comm);
  CHECK(root_ints == ints);
  CHECK((root_reals.size() == reals.size() &&
         std::memcmp(root_reals.data(), reals.data(), reals.size() * sizeof(double)) == 0));

  // The plain entry's tree: whole on the root; another rank holds its part's trim (or the
  // whole tree where the trim is not smaller) and answers its own points as the whole does.
  const auto &plain_tree = post.eps_surfs.at(1).edge_distance_tree;
  REQUIRE(plain_tree);
  CHECK(plain_tree->IsTrimmed() == (!root && plain_tree->KeptSize() < plain_tree->Size()));
  // The root's whole tree on every rank: its packed form broadcast and unpacked.
  std::vector<double> whole_reals;
  std::vector<long long int> whole_ints;
  if (root)
  {
    plain_tree->Pack(whole_reals, whole_ints);
  }
  long long int whole_sizes[2] = {static_cast<long long int>(whole_reals.size()),
                                  static_cast<long long int>(whole_ints.size())};
  Mpi::Broadcast(2, whole_sizes, 0, comm);
  whole_reals.resize(whole_sizes[0]);
  whole_ints.resize(whole_sizes[1]);
  Mpi::BroadcastLarge(whole_sizes[0], whole_reals.data(), 0, comm);
  Mpi::BroadcastLarge(whole_sizes[1], whole_ints.data(), 0, comm);
  const auto whole = EdgeDistanceTree::Unpack(whole_reals, whole_ints);
  const EdgeDistanceTree &reference = *whole;
  const auto &pmesh = mesh.Get();
  mfem::Vector point(3);
  int checked = 0;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    if (pmesh.GetBdrAttribute(be) != 1)
    {
      continue;
    }
    mfem::IsoparametricTransformation T;
    pmesh.GetBdrElementTransformation(be, &T);
    const auto &ir = mfem::IntRules.Get(pmesh.GetBdrElementGeometry(be), 4);
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      T.Transform(ir.IntPoint(q), point);
      const auto expected = reference.Nearest(point), found = plain_tree->Nearest(point);
      CHECK(std::memcmp(&expected.distance_squared, &found.distance_squared,
                        sizeof(double)) == 0);
      CHECK(expected.segment == found.segment);
      checked++;
    }
  }
  int any_checked = checked > 0 ? 1 : 0, any_trimmed = plain_tree->IsTrimmed() ? 1 : 0;
  Mpi::GlobalMax(1, &any_checked, comm);
  Mpi::GlobalMax(1, &any_trimmed, comm);
  CHECK(any_checked == 1);
  if (Mpi::Size(comm) >= 4)
  {
    CHECK(any_trimmed == 1);  // a part, not the whole tree, on some rank
  }
}

}  // namespace palace
