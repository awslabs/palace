// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <memory>
#include <sstream>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "fixtures.hpp"
#include "test-helpers.hpp"

#include "utils/geodata.hpp"
#include "utils/geodata_impl.hpp"
#include "utils/iodata.hpp"

#include "fem/interpolator.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/filesystem.hpp"

namespace palace
{
using json = nlohmann::json;
namespace fs = std::filesystem;
using namespace Catch::Matchers;

namespace
{

std::unique_ptr<mfem::Mesh> TwoCurvedTets(bool with_interior_boundary)
{
  auto mesh = std::make_unique<mfem::Mesh>(3, 5, 2, with_interior_boundary ? 7 : 0, 3);
  mesh->AddVertex(0.0, 0.0, 0.0);
  mesh->AddVertex(1.0, 0.0, 0.0);
  mesh->AddVertex(0.0, 1.0, 0.0);
  mesh->AddVertex(0.0, 0.0, 1.0);
  mesh->AddVertex(0.0, 0.0, -1.0);
  mesh->AddTet(0, 1, 2, 3, 1);
  mesh->AddTet(0, 2, 1, 4, 2);
  if (with_interior_boundary)
  {
    mesh->AddBdrTriangle(1, 2, 3, 1);
    mesh->AddBdrTriangle(0, 3, 2, 1);
    mesh->AddBdrTriangle(0, 1, 3, 1);
    mesh->AddBdrTriangle(2, 1, 4, 1);
    mesh->AddBdrTriangle(0, 4, 1, 1);
    mesh->AddBdrTriangle(0, 2, 4, 1);
    mesh->AddBdrTriangle(0, 2, 1, 1);
  }
  mesh->FinalizeTopology();
  mesh->SetCurvature(2);
  mesh->Transform(
      [](const mfem::Vector &x, mfem::Vector &y)
      {
        y = x;
        y(2) += 0.125 * x(0) * x(1);
      });
  mesh->Finalize(/*refine=*/true, /*fix_orientation=*/false);
  if (with_interior_boundary)
  {
    // Simulate the relabeling done during serial boundary-mode preprocessing.
    mesh->SetBdrAttribute(6, 7);
    REQUIRE(mesh->bdr_attributes.Find(7) == -1);
  }
  return mesh;
}

std::vector<std::unique_ptr<mfem::ParMesh>>
PartitionAndRefineCurvedTets(IoData &iodata, MPI_Comm comm, bool try_single_rank_direct)
{
  auto serial_mesh = Mpi::Root(comm) ? TwoCurvedTets(Mpi::Size(comm) == 1) : nullptr;
  std::vector<std::unique_ptr<mfem::ParMesh>> meshes;
  iodata.problem.verbose = 2;
  const auto partition_log = test::CaptureStdout(
      [&]
      {
        meshes.push_back(
            mesh::Partition(iodata, std::move(serial_mesh), comm, try_single_rank_direct));
      });
  const bool expected_direct = try_single_rank_direct && Mpi::Size(comm) == 1 &&
                               iodata.model.partitioning.empty() &&
                               iodata.model.refinement.max_it == 0;
  CHECK((partition_log.find("Constructed parallel mesh directly") != std::string::npos) ==
        expected_direct);
  mesh::RefineMesh(iodata, meshes);
  return meshes;
}

void CheckCurvedPartitions(mfem::ParMesh &actual, mfem::ParMesh &reference)
{
  mfem::ND_FECollection nd2(2, 3);
  mfem::ParFiniteElementSpace actual_nd(&actual, &nd2), reference_nd(&reference, &nd2);
  CHECK(actual_nd.GlobalTrueVSize() == reference_nd.GlobalTrueVSize());
  CHECK(actual_nd.GetVSize() == reference_nd.GetVSize());
  CHECK(actual.GetNV() == reference.GetNV());
  CHECK(actual.GetNEdges() == reference.GetNEdges());
  CHECK(actual.GetNumFaces() == reference.GetNumFaces());
  REQUIRE(actual.GetNE() == reference.GetNE());
  REQUIRE(actual.GetNBE() == reference.GetNBE());
  CHECK(actual.attributes == reference.attributes);
  CHECK(actual.bdr_attributes == reference.bdr_attributes);

  const auto *nodes = actual.GetNodes();
  const auto *reference_nodes = reference.GetNodes();
  REQUIRE(nodes);
  REQUIRE(reference_nodes);
  CHECK(dynamic_cast<const mfem::ParGridFunction *>(nodes));
  CHECK(nodes->FESpace()->GetMaxElementOrder() == 2);
  CHECK(nodes->FESpace()->GetMesh() == &actual);
  REQUIRE(nodes->Size() == reference_nodes->Size());
  const auto *x = nodes->HostRead(), *reference_x = reference_nodes->HostRead();
  for (int i = 0; i < nodes->Size(); i++)
  {
    CAPTURE(i);
    CHECK_THAT(x[i], WithinAbs(reference_x[i], 1.0e-12));
  }

  for (int e = 0; e < actual.GetNE(); e++)
  {
    CAPTURE(e);
    CHECK(actual.GetAttribute(e) == reference.GetAttribute(e));
    mfem::Array<int> dofs, reference_dofs, entities, reference_entities, orientation,
        reference_orientation;
    actual.GetElementVertices(e, entities);
    reference.GetElementVertices(e, reference_entities);
    CHECK(entities == reference_entities);
    actual.GetElementEdges(e, entities, orientation);
    reference.GetElementEdges(e, reference_entities, reference_orientation);
    CHECK(entities == reference_entities);
    CHECK(orientation == reference_orientation);
    actual.GetElementFaces(e, entities, orientation);
    reference.GetElementFaces(e, reference_entities, reference_orientation);
    CHECK(entities == reference_entities);
    CHECK(orientation == reference_orientation);
    actual_nd.GetElementVDofs(e, dofs);
    reference_nd.GetElementVDofs(e, reference_dofs);
    CHECK(dofs == reference_dofs);
    CHECK(actual.GetElementVolume(e) > 0.0);
  }
  for (int e = 0; e < actual.GetNBE(); e++)
  {
    CAPTURE(e);
    mfem::Array<int> vertices, reference_vertices;
    actual.GetBdrElementVertices(e, vertices);
    reference.GetBdrElementVertices(e, reference_vertices);
    CHECK(vertices == reference_vertices);
    CHECK(actual.GetBdrAttribute(e) == reference.GetBdrAttribute(e));
  }
}

std::unique_ptr<mfem::Mesh> TwoEdgeFanTetMesh()
{
  auto mesh = std::make_unique<mfem::Mesh>(3, 10, 4, 0, 3);

  mesh->AddVertex(0.0, 0.0, 0.0);
  mesh->AddVertex(1.0, 0.0, 0.0);
  mesh->AddVertex(0.0, 1.0, 0.0);
  mesh->AddVertex(0.0, 0.0, 1.0);
  mesh->AddVertex(0.0, 0.0, -1.0);
  mesh->AddVertex(10.0, 0.0, 0.0);
  mesh->AddVertex(11.0, 0.0, 0.0);
  mesh->AddVertex(10.0, 1.0, 0.0);
  mesh->AddVertex(10.0, 0.0, 1.0);
  mesh->AddVertex(10.0, 0.0, -1.0);

  mesh->AddTet(0, 1, 2, 3, 1);
  mesh->AddTet(0, 2, 1, 4, 1);
  mesh->AddTet(5, 6, 7, 8, 1);
  mesh->AddTet(5, 7, 6, 9, 1);
  mesh->FinalizeTopology();
  return mesh;
}

bool ElementContainsEdge(const mfem::Element &el, int v0, int v1)
{
  bool has_v0 = false, has_v1 = false;
  const int *verts = el.GetVertices();
  for (int i = 0; i < el.GetNVertices(); i++)
  {
    has_v0 = has_v0 || verts[i] == v0;
    has_v1 = has_v1 || verts[i] == v1;
  }
  return has_v0 && has_v1;
}

void CheckVertex(const mfem::Mesh &mesh, int v, const std::array<double, 3> &coord)
{
  const double *actual = mesh.GetVertex(v);
  for (int d = 0; d < 3; d++)
  {
    CAPTURE(v, d);
    CHECK_THAT(actual[d], WithinAbs(coord[d], 1.0e-12));
  }
}

}  // namespace

TEST_CASE("Quiet mesh reports omit the quality statistics", "[geodata][Serial]")
{
  auto serial_mesh = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON);
  mfem::ParMesh parallel_mesh(MPI_COMM_SELF, serial_mesh);
  IoData iodata(Units(1.0, 1.0));

  auto report = [&](int verbosity, bool full)
  {
    iodata.problem.verbose = verbosity;
    std::ostringstream output;
    auto *old_buffer = mfem::out.rdbuf(output.rdbuf());
    mesh::PrintMeshInfo(parallel_mesh, iodata, full);
    mfem::out.rdbuf(old_buffer);
    return output.str();
  };

  // The capture covers the MFEM quality report. The element count, curvature order, and
  // bounding box go to stdout.
  CHECK(report(0, false).empty());
  CHECK(report(0, true).empty());
  CHECK(report(1, false).find("Parallel Mesh Stats") != std::string::npos);
  CHECK(report(1, true).find("Parallel Mesh Stats") != std::string::npos);
}

TEST_CASE_METHOD(test::PerRankTempDir, "Curved tetrahedra single-rank mesh construction",
                 "[geodata][Serial][single-rank-mesh]")
{
  MPI_Comm comm = MPI_COMM_SELF;
  IoData iodata(Units(1.0, 1.0));
  iodata.model.refinement.uniform_ref_levels = GENERATE(0, 1);
  iodata.solver.linear.mg_max_levels = 2;
  auto reference = PartitionAndRefineCurvedTets(iodata, comm, false);

  SECTION("Direct")
  {
    auto actual = PartitionAndRefineCurvedTets(iodata, comm, true);
    REQUIRE(actual.size() == (iodata.model.refinement.uniform_ref_levels == 0 ? 1 : 2));
    REQUIRE(actual.size() == reference.size());
    CHECK(actual.front()->GetNE() == 2);
    CHECK(actual.front()->bdr_attributes.Find(7) != -1);
    CHECK(actual.back()->GetNE() ==
          (iodata.model.refinement.uniform_ref_levels == 0 ? 2 : 16));

    // The quadratic map moves the tetrahedra's centers while fixing their vertices.
    mfem::Vector center;
    for (int e = 0; e < actual.front()->GetNE(); e++)
    {
      actual.front()->GetElementCenter(e, center);
      const double z = actual.front()->GetAttribute(e) == 1 ? 0.25 : -0.25;
      CHECK_THAT(center(2), WithinAbs(z + 0.125 * 0.25 * 0.25, 1.0e-12));
    }
    for (std::size_t l = 0; l < actual.size(); l++)
    {
      CAPTURE(l);
      CheckCurvedPartitions(*actual[l], *reference[l]);
    }
  }

  SECTION("Adaptive refinement fallback")
  {
    iodata.model.refinement.max_it = 1;
    reference = PartitionAndRefineCurvedTets(iodata, comm, false);
    auto actual = PartitionAndRefineCurvedTets(iodata, comm, true);
    REQUIRE(actual.size() == reference.size());
    for (std::size_t l = 0; l < actual.size(); l++)
    {
      CheckCurvedPartitions(*actual[l], *reference[l]);
    }
  }

  SECTION("Explicit partition fallback")
  {
    const auto partition_file = temp_dir / "partition.txt";
    std::ofstream file(partition_file);
    file << "number_of_elements 2\nnumber_of_processors 1\n0\n0\n";
    file.close();
    REQUIRE(file.good());
    iodata.model.partitioning = partition_file.string();
    auto actual = PartitionAndRefineCurvedTets(iodata, comm, true);
    REQUIRE(actual.size() == reference.size());
    for (std::size_t l = 0; l < actual.size(); l++)
    {
      CAPTURE(l);
      CheckCurvedPartitions(*actual[l], *reference[l]);
    }
  }
}

TEST_CASE("Single-rank hexahedral mesh construction", "[geodata][Serial][single-rank-mesh]")
{
  IoData iodata(Units(1.0, 1.0));
  iodata.problem.verbose = 2;
  iodata.model.refinement.uniform_ref_levels = GENERATE(0, 1);
  iodata.solver.linear.mg_max_levels = 2;
  const auto build = [&](bool direct)
  {
    auto serial = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON));
    serial->SetCurvature(2);
    std::vector<std::unique_ptr<mfem::ParMesh>> meshes;
    const auto log = test::CaptureStdout(
        [&]
        {
          meshes.push_back(
              mesh::Partition(iodata, std::move(serial), MPI_COMM_SELF, direct));
        });
    CHECK((log.find("Constructed parallel mesh directly") != std::string::npos) == direct);
    mesh::RefineMesh(iodata, meshes);
    return meshes;
  };
  auto ascii = build(false);
  auto direct = build(true);
  REQUIRE(direct.size() == ascii.size());
  for (std::size_t l = 0; l < direct.size(); l++)
  {
    CheckCurvedPartitions(*direct[l], *ascii[l]);
  }
}

TEST_CASE("Curved tetrahedra two-rank mesh fallback",
          "[geodata][Parallel][single-rank-mesh]")
{
  MPI_Comm comm = Mpi::World();
  if (Mpi::Size(comm) != 2)
  {
    SKIP("Requires two MPI ranks");
  }
  IoData iodata(Units(1.0, 1.0));
  iodata.model.refinement.uniform_ref_levels = GENERATE(0, 1);
  iodata.solver.linear.mg_max_levels = 2;
  auto reference = PartitionAndRefineCurvedTets(iodata, comm, false);
  auto actual = PartitionAndRefineCurvedTets(iodata, comm, true);
  REQUIRE(actual.size() == reference.size());
  CHECK(actual.front()->GetNE() == 1);
  CHECK(actual.front()->GetNSharedFaces() == 1);
  CHECK(actual.back()->GetNE() ==
        (iodata.model.refinement.uniform_ref_levels == 0 ? 1 : 8));
  for (std::size_t l = 0; l < actual.size(); l++)
  {
    CAPTURE(l);
    CheckCurvedPartitions(*actual[l], *reference[l]);
  }
}

// TODO: Add this test when we can access MFEM_DATA_PATH from Spack
// This requires MFEM to move to a CMake-based build system for spack.
// Waiting on https://github.com/spack/spack-packages/pull/143
//
// TEST_CASE("ReferenceTetrahedron", "[geodata][Serial]")
// {
//   auto tet1 = SingleTetMesh();
//   auto ref_tet_path = fs::path(MFEM_DATA_PATH) / "ref-tetrahedron.mesh";
//   mfem::Mesh tet2(ref_tet_path.string());

//   REQUIRE(tet1.GetNV() == tet2.GetNV());
//   REQUIRE(tet1.GetNE() == tet2.GetNE());
//   for (int i = 0; i < tet1.GetNV(); i++)
//   {
//     REQUIRE_THAT(tet1.GetVertex(i)[0], WithinAbs(tet2.GetVertex(i)[0], 1.0e-12));
//     REQUIRE_THAT(tet1.GetVertex(i)[1], WithinAbs(tet2.GetVertex(i)[1], 1.0e-12));
//     REQUIRE_THAT(tet1.GetVertex(i)[2], WithinAbs(tet2.GetVertex(i)[2], 1.0e-12));
//   }
//   for (int i = 0; i < tet1.GetNE(); i++)
//   {
//     for (int j = 0; j < 4; j++)
//     {
//       CHECK(tet1.GetElement(i)->GetVertices()[j] ==
//       tet2.GetElement(i)->GetVertices()[j]);
//     }
//   }
//   for (int i = 0; i < tet1.GetNBE(); i++)
//   {
//     for (int j = 0; j < 3; j++)
//     {
//       CHECK(tet1.GetBdrElement(i)->GetVertices()[j] ==
//               tet2.GetBdrElement(i)->GetVertices()[j]);
//     }
//   }
// }

TEST_CASE("TetToHex", "[geodata][Serial]")
{
  // The DOF layout below assumes the vertex order (3, 2, 1, 0) of the tetrahedron of
  // SingleTetMesh(): set it, as the marking for refinement may order its equal edges
  // otherwise.
  mfem::Mesh single_tet(SingleTetMesh());
  const int order_3210[4] = {3, 2, 1, 0};
  single_tet.GetElement(0)->SetVertices(order_3210);
  single_tet.FinalizeTopology();
  single_tet.Finalize(false, false);

  SECTION("Linear")
  {
    int order = 1;
    single_tet.EnsureNodes();
    single_tet.SetCurvature(order);
    auto four_hex = mesh::MeshTetToHex(single_tet);
    CHECK(four_hex.GetNE() == 4);

    // DOFs are added in vert -> edge -> face order, based on local ordering in vertex,
    // which has dofs (3,2,1,0).
    const std::vector<std::array<double, 3>> global_dof_vals{
        {0.0, 0.0, 0.0},              // in elem 3
        {1.0, 0.0, 0.0},              // in elem 2
        {0.0, 1.0, 0.0},              // in elem 1
        {0.0, 0.0, 1.0},              // in elem 0
        {0.0, 0.5, 0.5},              // 3 -> 2
        {0.5, 0.0, 0.5},              // 3 -> 1
        {0.0, 0.0, 0.5},              // 3 -> 0
        {0.5, 0.5, 0.0},              // 2 -> 1
        {0.0, 0.5, 0.0},              // 2 -> 0
        {0.5, 0.0, 0.0},              // 1 -> 0
        {1.0 / 3, 1.0 / 3, 0.0},      // opp 3
        {1.0 / 3, 0.0, 1.0 / 3},      // opp 2
        {0.0, 1.0 / 3, 1.0 / 3},      // opp 1
        {1.0 / 3, 1.0 / 3, 1.0 / 3},  // opp 0
        {0.25, 0.25, 0.25}};
    // From drawing out dof diagram.
    const std::vector<std::array<int, 8>> elem_dofs{{3, 4, 13, 5, 6, 12, 14, 11},
                                                    {2, 7, 13, 4, 8, 10, 14, 12},
                                                    {1, 5, 13, 7, 9, 11, 14, 10},
                                                    {0, 9, 10, 8, 6, 11, 14, 12}};

    for (int i = 0; i < 14; i++)
      for (int j = 0; j < 3; j++)
      {
        // margin(1e-12) for comparing zeros.
        CHECK_THAT((*four_hex.GetNodes())(j + 3 * i),
                   WithinAbs(global_dof_vals[i][j], 1e-12));
      }

    mfem::Vector vdof_vals, col;
    four_hex.GetNodes()->GetElementDofValues(0, vdof_vals);
    REQUIRE(four_hex.GetNodes()->FESpace()->GetOrdering() == mfem::Ordering::byVDIM);
    REQUIRE(vdof_vals.Size() == 3 * 8);
    mfem::DenseMatrix vdof_vals_mat(vdof_vals.GetData(), 8, 3);

    auto check_mat =
        [&col, &global_dof_vals, &vdof_vals_mat](const std::array<int, 8> &verts)
    {
      for (std::size_t i = 0; i < 3; i++)
      {
        vdof_vals_mat.GetColumn(i, col);
        for (int j = 0; j < col.Size(); j++)
        {
          CAPTURE(i, j, global_dof_vals[verts[j]][i], col(j));
          // margin(1e-12) for comparing zeros.
          CHECK_THAT(col(j), WithinAbs(global_dof_vals[verts[j]][i], 1e-12));
        }
      }
    };

    for (int i = 0; i < 4; i++)
    {
      four_hex.GetNodes()->GetElementDofValues(i, vdof_vals);
      check_mat(elem_dofs[i]);
    }
  }
#if defined(PALACE_WITH_GSLIB)
  SECTION("UniformSampler")
  {
    // Use GSLIB to find a mapping for the single tet mesh, with some randomly perturbed
    // position data.
    int order = GENERATE(2, 3);
    const int sdim = 3;
    // Create linear meshes, to copy the nodes to.
    mfem::Mesh linear_single_tet(single_tet);
    auto linear_four_hex = mesh::MeshTetToHex(linear_single_tet);
    linear_single_tet.EnsureNodes();
    linear_four_hex.EnsureNodes();
    REQUIRE(linear_single_tet.GetNodes());
    REQUIRE(linear_single_tet.GetNodes()->FESpace()->GetMaxElementOrder() == 1);
    REQUIRE(linear_four_hex.GetNodes());
    REQUIRE(linear_four_hex.GetNodes()->FESpace()->GetMaxElementOrder() == 1);

    single_tet.EnsureNodes();
    single_tet.SetCurvature(order);

    // Randomly perturb the non-vertex data with positive values (ensures non-zeros in later
    // comparison).
    for (int i = 0; i < single_tet.GetNodes()->Size(); i++)
    {
      (*single_tet.GetNodes())(i) += 0.05 * (1.0 + static_cast<double>(rand()) / RAND_MAX);
    }

    auto four_hex = mesh::MeshTetToHex(single_tet);
    REQUIRE(four_hex.GetNE() == 4);

    // Helper to generate a set of locations to sample tet at.
    // n_sample is number of points along an edge, thus >= 2.
    // In byVDIM ordering [x1,y1,z1,x2,y2,z2,...]
    auto gen_samples = [](int n_sample)
    {
      REQUIRE(n_sample >= 2);
      mfem::Vector xyz_samples(3 * (n_sample * (n_sample + 1) * (n_sample + 2) / 6));
      int o = 0;
      for (double k = 0; k < n_sample; k++)
        for (double j = 0; j < n_sample - k; j++)
          for (double i = 0; i < n_sample - j - k; i++)
          {
            xyz_samples(o) = i / (n_sample - 1);
            xyz_samples(o + 1) = j / (n_sample - 1);
            xyz_samples(o + 2) = k / (n_sample - 1);
            o++;
          }
      return xyz_samples;
    };

    // Uniform sampling over the tet as "xyz" coords of the original reference tet.
    auto xyz_samples = gen_samples(order + 2);

    // Create FiniteElementSpace on the linear meshes, with the same dofs from the higher
    // mesh nodes, then sample the node functions using coordinates from the linear meshes.
    // These should be equal to each other, as the sample points correspond to the original
    // reference space on the tet.
    const auto &tet_FESpace = single_tet.GetNodes()->FESpace();
    const auto &hex_FESpace = four_hex.GetNodes()->FESpace();
    mfem::FiniteElementSpace linear_tet_FESpace(&linear_single_tet, tet_FESpace->FEColl(),
                                                sdim, tet_FESpace->GetOrdering());
    mfem::FiniteElementSpace linear_hex_FESpace(&linear_four_hex, hex_FESpace->FEColl(),
                                                sdim, hex_FESpace->GetOrdering());
    mfem::GridFunction tet_nodes_on_linear_tet(&linear_tet_FESpace);
    mfem::GridFunction hex_nodes_on_linear_hex(&linear_hex_FESpace);
    REQUIRE(tet_nodes_on_linear_tet.Size() == single_tet.GetNodes()->Size());
    REQUIRE(hex_nodes_on_linear_hex.Size() == four_hex.GetNodes()->Size());
    tet_nodes_on_linear_tet = *single_tet.GetNodes();
    hex_nodes_on_linear_hex = *four_hex.GetNodes();

    mfem::Vector tet_vals(xyz_samples.Size()), hex_vals(xyz_samples.Size());
    fem::InterpolateFunction(xyz_samples, tet_nodes_on_linear_tet, tet_vals,
                             tet_FESpace->GetOrdering());
    fem::InterpolateFunction(xyz_samples, hex_nodes_on_linear_hex, hex_vals,
                             hex_FESpace->GetOrdering());
    const auto *T = tet_vals.HostRead();
    const auto *H = hex_vals.HostRead();
    for (int i = 0; i < tet_vals.Size(); i++)
    {
      CHECK_THAT(T[i], WithinAbs(H[i], 1e-9));
    }
  }
#endif
}

TEST_CASE("LocalEdgeSplit", "[geodata][Serial]")
{
  auto mesh = TwoEdgeFanTetMesh();

  REQUIRE(mesh->GetNV() == 10);
  REQUIRE(mesh->GetNE() == 4);
  REQUIRE(mesh->GetNBE() == 12);

  const std::vector<std::pair<int, int>> split_edges{{5, 6}, {0, 1}};
  REQUIRE(mesh::LocalEdgeSplit(mesh, split_edges) == 2);

  CHECK(mesh->GetNV() == 12);
  CHECK(mesh->GetNE() == 8);
  CHECK(mesh->GetNBE() == 16);

  CheckVertex(*mesh, 10, {0.5, 0.0, 0.0});
  CheckVertex(*mesh, 11, {10.5, 0.0, 0.0});

  for (int e = 0; e < mesh->GetNE(); e++)
  {
    CAPTURE(e);
    CHECK(!ElementContainsEdge(*mesh->GetElement(e), 0, 1));
    CHECK(!ElementContainsEdge(*mesh->GetElement(e), 5, 6));
  }
  for (int be = 0; be < mesh->GetNBE(); be++)
  {
    CAPTURE(be);
    CHECK(!ElementContainsEdge(*mesh->GetBdrElement(be), 0, 1));
    CHECK(!ElementContainsEdge(*mesh->GetBdrElement(be), 5, 6));

    int f, o, e1, e2;
    mesh->GetBdrElementFace(be, &f, &o);
    mesh->GetFaceElements(f, &e1, &e2);
    CAPTURE(f, e1, e2);
    CHECK((e1 >= 0) != (e2 >= 0));
  }

  CHECK(mesh->CheckElementOrientation(false) == 0);
  CHECK(mesh->CheckBdrElementOrientation(false) == 0);
}

TEST_CASE("ConformalRefinementAfterUniformRefinement", "[geodata][Serial][Parallel]")
{
  // Prisms over equilateral triangles, split into tetrahedra: many shared triangles have
  // edges of equal length, so the marking of the tetrahedra after a uniform refinement (as
  // before adaptive refinement) must break the ties between edges the same way on all
  // processes. The mesh refined locally must then be conforming across the processes: the
  // lowest-order Nédélec and Raviart-Thomas interpolants of a smooth field are continuous,
  // and it must have as many elements as the same mesh refined in serial. Without a
  // consistent marking the count differs from 2 processes on, the interpolants from 3.
  mfem::Mesh wedges = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::WEDGE);
  for (int v = 0; v < wedges.GetNV(); v++)
  {
    double *x = wedges.GetVertex(v);
    x[0] -= 0.5 * x[1];
    x[1] *= std::sqrt(0.75);
  }
  mfem::Mesh serial = mfem::Mesh::MakeSimplicial(wedges);
  serial.Finalize(true);
  mfem::Mesh serial_ref(serial);
  mfem::ParMesh mesh(Mpi::World(), serial);
  const auto RefineLeft = [](mfem::Mesh &m)
  {
    m.UniformRefinement();
    m.Finalize(true);
    mfem::Array<int> marked;
    mfem::Vector c;
    for (int e = 0; e < m.GetNE(); e++)
    {
      m.GetElementCenter(e, c);
      if (c(0) < 0.5)
      {
        marked.Append(e);
      }
    }
    m.GeneralRefinement(marked, 0);
  };
  RefineLeft(mesh);
  RefineLeft(serial_ref);
  CHECK(mesh.GetGlobalNE() == serial_ref.GetNE());
  mfem::ND_FECollection nd(1, 3);
  mfem::RT_FECollection rt(0, 3);
  mfem::VectorFunctionCoefficient f(3,
                                    [](const mfem::Vector &x, mfem::Vector &y)
                                    {
                                      y(0) = 1.0 + x(1);
                                      y(1) = 2.0 + x(2);
                                      y(2) = 3.0 + x(0);
                                    });
  for (mfem::FiniteElementCollection *fec :
       {static_cast<mfem::FiniteElementCollection *>(&nd),
        static_cast<mfem::FiniteElementCollection *>(&rt)})
  {
    mfem::ParFiniteElementSpace fespace(&mesh, fec);
    mfem::ParGridFunction u(&fespace), v(&fespace);
    u.ProjectCoefficient(f);
    mfem::Vector t(fespace.GetTrueVSize());
    u.GetTrueDofs(t);
    v.SetFromTrueDofs(t);
    v -= u;
    double error = v.Normlinf();
    Mpi::GlobalMax(1, &error, Mpi::World());
    CAPTURE(fec->Name());
    CHECK(error < 1.0e-12);
  }
}

TEST_CASE("TetrahedronMarkingWithNearlyEqualEdges", "[geodata][Serial]")
{
  // A tetrahedron with a boundary triangle on each face, whose face 0-1-2 has edges of
  // squared lengths 1, 1 + 0.6e-6 and 1 + 1.2e-6 (a relative tolerance of 1e-6 would take
  // the first two and the last two as equal, but not the first and the last, and its result
  // would depend on the order of the comparisons). The boundary triangles must be marked as
  // the faces of the tetrahedron whatever the orders of their vertices, or the refinement
  // aborts.
  const double x = 0.5 - 0.3e-6, y = std::sqrt(1.0 + 0.6e-6 - x * x);
  const double p[4][3] = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {x, y, 0.0}, {0.5, 0.3, 0.8}};
  int tv[4] = {0, 1, 2, 3};
  do
  {
    for (int rot = 0; rot < 3; rot++)
    {
      mfem::Mesh mesh(3, 4, 1, 4);
      for (int v = 0; v < 4; v++)
      {
        mesh.AddVertex(p[v]);
      }
      mesh.AddTet(tv);
      for (int f = 0; f < 4; f++)
      {
        const int *fv = mfem::Geometry::Constants<mfem::Geometry::TETRAHEDRON>::FaceVert[f];
        const int bv[3] = {tv[fv[rot]], tv[fv[(rot + 1) % 3]], tv[fv[(rot + 2) % 3]]};
        mesh.AddBdrTriangle(bv, 1 + f);
      }
      mesh.FinalizeTopology();
      mesh.Finalize(true);
      mfem::Array<int> marked(1);
      marked[0] = 0;
      mesh.GeneralRefinement(marked, 0);
      CHECK(mesh.GetNE() == 8);
    }
  } while (std::next_permutation(tv, tv + 4));
}

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "Mesh loader removes boundary elements which are not faces of the mesh",
                 "[geodata][Serial]")
{
  // Gmsh mesh of the unit square, with two triangles split along the diagonal from (0, 0)
  // to (1, 1), and four boundary elements on its boundary. Three more boundary elements are
  // not an edge of any triangle: the other diagonal of the square (attribute 2), the edge
  // from (2, 0) to (2, 1) whose vertices are not vertices of any triangle (attribute 3),
  // and the edge from (1, 0) to (2, 0) with the attribute 1 of the square boundary. A
  // second order mesh has a curved edge from (0, 0) to (1, 0) through (0.5, -0.1), which
  // adds 2/3 * 0.1 to the area of the square.
  const int order = GENERATE(1, 2);
  const bool clean_unused_elements = GENERATE(false, true);
  CAPTURE(order, clean_unused_elements);
  std::vector<std::array<double, 2>> nodes = {{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0},
                                              {0.0, 1.0}, {2.0, 0.0}, {2.0, 1.0}};
  std::vector<std::array<int, 3>> edge_nodes;  // Vertices and second order node of edges
  auto EdgeNode = [&](int v0, int v1)
  {
    for (const auto &[w0, w1, node] : edge_nodes)
    {
      if ((w0 == v0 && w1 == v1) || (w0 == v1 && w1 == v0))
      {
        return node;
      }
    }
    edge_nodes.push_back({v0, v1, static_cast<int>(nodes.size())});
    nodes.push_back({0.5 * (nodes[v0][0] + nodes[v1][0]),
                     0.5 * (nodes[v0][1] + nodes[v1][1]) - (v0 + v1 == 1 ? 0.1 : 0.0)});
    return edge_nodes.back()[2];
  };
  struct GmshElement
  {
    int type, attr;
    std::vector<int> nodes;
  };
  std::vector<GmshElement> elements;
  for (auto [v0, v1, attr] : std::vector<std::array<int, 3>>{
           {0, 1, 1}, {1, 2, 1}, {2, 3, 1}, {3, 0, 1}, {1, 3, 2}, {4, 5, 3}, {1, 4, 1}})
  {
    elements.push_back({order == 1 ? 1 : 8, attr,
                        order == 1 ? std::vector<int>{v0, v1}
                                   : std::vector<int>{v0, v1, EdgeNode(v0, v1)}});
  }
  for (auto [v0, v1, v2] : std::vector<std::array<int, 3>>{{0, 1, 2}, {0, 2, 3}})
  {
    elements.push_back({order == 1 ? 2 : 9, 1,
                        order == 1 ? std::vector<int>{v0, v1, v2}
                                   : std::vector<int>{v0, v1, v2, EdgeNode(v0, v1),
                                                      EdgeNode(v1, v2), EdgeNode(v2, v0)}});
  }
  const auto mesh_file = temp_dir / "mesh.msh";
  {
    std::ofstream fo(mesh_file);
    fo << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << nodes.size() << "\n";
    for (std::size_t i = 0; i < nodes.size(); i++)
    {
      fo << i + 1 << " " << nodes[i][0] << " " << nodes[i][1] << " 0\n";
    }
    fo << "$EndNodes\n$Elements\n" << elements.size() << "\n";
    for (std::size_t i = 0; i < elements.size(); i++)
    {
      fo << i + 1 << " " << elements[i].type << " 2 " << elements[i].attr << " "
         << elements[i].attr;
      for (auto v : elements[i].nodes)
      {
        fo << " " << v + 1;
      }
      fo << "\n";
    }
    fo << "$EndElements\n";
  }

  Units units(1.0, 1.0);
  IoData iodata(units);
  iodata.model.mesh = mesh_file.string();
  iodata.model.clean_unused_elements = clean_unused_elements;
  iodata.domains.attributes = {1};
  auto mesh = mesh::Load(iodata, Mpi::World());
  REQUIRE(mesh);

  // The boundary elements which are not edges of the mesh are removed, together with the
  // vertices of only these boundary elements.
  CHECK(mesh->GetNE() == 2);
  CHECK(mesh->GetNV() == 4);
  REQUIRE(mesh->GetNBE() == 4);
  REQUIRE(mesh->bdr_attributes.Size() == 1);
  CHECK(mesh->bdr_attributes[0] == 1);
  double length = 0.0;
  for (int be = 0; be < mesh->GetNBE(); be++)
  {
    CAPTURE(be);
    int e1, e2;
    REQUIRE(mesh->GetBdrElementFaceIndex(be) >= 0);
    mesh->GetFaceElements(mesh->GetBdrElementFaceIndex(be), &e1, &e2);
    CHECK(e1 >= 0);
    CHECK(e2 < 0);
    auto *T = mesh->GetBdrElementTransformation(be);
    const auto &ir = mfem::IntRules.Get(T->GetGeometryType(), 10);
    for (int q = 0; q < ir.GetNPoints(); q++)
    {
      T->SetIntPoint(&ir.IntPoint(q));
      length += ir.IntPoint(q).weight * T->Weight();
    }
  }
  CHECK(mesh->CheckBdrElementOrientation(false) == 0);

  // The geometry of the mesh is unchanged.
  if (order == 1)
  {
    CHECK(!mesh->GetNodes());
  }
  else
  {
    REQUIRE(mesh->GetNodes());
    CHECK(mesh->GetNodes()->FESpace()->GetMaxElementOrder() == order);
  }
  double area = 0.0;
  for (int e = 0; e < mesh->GetNE(); e++)
  {
    area += mesh->GetElementVolume(e);
  }
  CHECK_THAT(area, WithinRel(order == 1 ? 1.0 : 1.0 + 0.2 / 3.0, 1.0e-12));
  const double curved_length = 0.5 * std::sqrt(1.16) + std::asinh(0.4) / 0.8;
  CHECK_THAT(length, WithinRel(order == 1 ? 4.0 : 3.0 + curved_length, 1.0e-8));
}

TEST_CASE("PeriodicGmsh", "[geodata][Serial]")
{
  auto torus_path = fs::path(PALACE_TEST_DATA_DIR) / "mesh" / "periodic-torus-sector.msh";
  std::ifstream fi(torus_path.string());
  std::unique_ptr<mfem::Mesh> mesh = std::make_unique<mfem::Mesh>(fi, false, false, true);

  json boundaries = {
      {"Periodic",
       {{"BoundaryPairs", {{{"DonorAttributes", {1}}, {"ReceiverAttributes", {2}}}}}}}};
  config::BoundaryData boundary_torus(boundaries);

  for (const auto &data : boundary_torus.periodic.boundary_pairs)
  {
    auto periodic_mapping = mesh::DeterminePeriodicVertexMapping(mesh, data);
    REQUIRE(periodic_mapping.empty());
  }

  // Round-trip the periodic mesh through the nonconformal (AMR) save format. The NCMesh
  // conversion stores a single boundary attribute per face, so the donor/receiver pair
  // sharing each seam face collapses to one attribute; the reloaded mesh must still be
  // detected as already periodic.
  mesh->EnsureNCMesh(true);
  std::stringstream buffer;
  mesh->Print(buffer);
  buffer.seekg(0);
  mesh = std::make_unique<mfem::Mesh>(buffer, false, true, false);
  REQUIRE((mesh->bdr_attributes.Find(1) >= 0) != (mesh->bdr_attributes.Find(2) >= 0));
  REQUIRE(mesh::DeterminePeriodicVertexMapping(
              mesh, boundary_torus.periodic.boundary_pairs.front())
              .empty());
}

TEST_CASE_METHOD(palace::test::SharedTempDir, "Interior boundary mesh cracking",
                 "[geodata][Serial]")
{
  // Unit cube hexahedral mesh with interior boundary elements (attribute 7) on z = 0.5,
  // spanning the domain (exterior boundary attributes 1-6).
  auto base = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
  std::vector<int> sheet_faces;
  mfem::Array<int> fv;
  for (int f = 0; f < base.GetNumFaces(); f++)
  {
    int e1, e2;
    base.GetFaceElements(f, &e1, &e2);
    base.GetFaceVertices(f, fv);
    bool on_sheet = (e2 >= 0);
    for (auto v : fv)
    {
      on_sheet = on_sheet && std::abs(base.GetVertex(v)[2] - 0.5) < 1.0e-12;
    }
    if (on_sheet)
    {
      sheet_faces.push_back(f);
    }
  }
  REQUIRE(sheet_faces.size() == 4);
  mfem::Mesh mesh(3, base.GetNV(), base.GetNE(),
                  base.GetNBE() + static_cast<int>(sheet_faces.size()));
  for (int v = 0; v < base.GetNV(); v++)
  {
    mesh.AddVertex(base.GetVertex(v));
  }
  for (int e = 0; e < base.GetNE(); e++)
  {
    mesh.AddElement(base.GetElement(e)->Duplicate(&mesh));
  }
  for (int be = 0; be < base.GetNBE(); be++)
  {
    mesh.AddBdrElement(base.GetBdrElement(be)->Duplicate(&mesh));
  }
  for (auto f : sheet_faces)
  {
    auto *el = base.GetFace(f)->Duplicate(&mesh);
    el->SetAttribute(7);
    mesh.AddBdrElement(el);
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  mesh.SetAttributes();
  const auto mesh_path = temp_dir / "interior-sheet.mesh";
  {
    std::ofstream fo(mesh_path);
    mesh.Print(fo);
  }
  const int nv = mesh.GetNV(), nv_cut = nv + 9;  // 3 x 3 vertices on the sheet

  auto LoadMesh = [&](const json &boundaries, const json &model, const fs::path &path,
                      bool parallel_nc = true)
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Verbose", 0}}},
                   {"Model", {{"Mesh", path.string()}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", boundaries},
                   {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
    config["Model"].update(model);
    IoData iodata(config, false);
    return mesh::Load(iodata, Mpi::World(), parallel_nc);
  };
  auto NumVertices = [&](const json &boundaries, const json &model)
  { return LoadMesh(boundaries, model, mesh_path)->GetNV(); };
  const json none = json::object();
  const json legacy = {{"CrackInternalBoundaryElements", true}};
  const json off = {{"CrackInternalBoundaryElements", false}};
  auto Impedance = [](json crack)
  {
    json data = {{"Attributes", {7}}, {"Ls", 1.0e-12}};
    if (!crack.is_null())
    {
      data["Crack"] = crack;
    }
    return json{{"Impedance", {data}}};
  };
  auto Conductivity = [](json crack)
  {
    json data = {{"Attributes", {7}}, {"Conductivity", 1.0e7}};
    if (!crack.is_null())
    {
      data["Crack"] = crack;
    }
    return json{{"Conductivity", {data}}};
  };
  auto RationalImpedance = [](json crack)
  {
    json data = {{"Attributes", {7}}, {"Numerator", {1.0}}, {"Denominator", {1.0}}};
    if (!crack.is_null())
    {
      data["Crack"] = crack;
    }
    return json{{"RationalImpedance", {data}}};
  };

  // Sheets with a surface impedance: thin film (not cracked) or thick conductor (cracked).
  CHECK(NumVertices(Impedance(nullptr), none) == nv);
  CHECK(NumVertices(Impedance(false), none) == nv);
  CHECK(NumVertices(Impedance(true), none) == nv_cut);
  CHECK(NumVertices(Conductivity(nullptr), none) == nv);
  CHECK(NumVertices(Conductivity(true), none) == nv_cut);
  CHECK(NumVertices(RationalImpedance(nullptr), none) == nv);
  CHECK(NumVertices(RationalImpedance(true), none) == nv_cut);

  // Perfect conductors are never cracked, one-sided boundary conditions always are.
  CHECK(NumVertices({{"PEC", {{"Attributes", {7}}}}}, none) == nv);
  CHECK(NumVertices({{"PMC", {{"Attributes", {7}}}}}, none) == nv_cut);

  // ExportPrerefinedMesh saves the mesh before cracking to the output directory, as an
  // adapted mesh is saved.
  {
    const auto output = temp_dir / "postpro";
    fs::create_directories(output);
    json config = {
        {"Problem", {{"Type", "Eigenmode"}, {"Verbose", 0}, {"Output", output.string()}}},
        {"Model", {{"Mesh", mesh_path.string()}, {"ExportPrerefinedMesh", true}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", {{"PMC", {{"Attributes", {7}}}}}},
        {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
    IoData iodata(config, false);
    REQUIRE(mesh::Load(iodata, Mpi::World())->GetNV() == nv_cut);
    const auto exported = mesh::PreprocessedMeshPath(iodata);
#if defined(MFEM_USE_ZLIB)
    CHECK(exported == output / "interior-sheet_preprocessed.meshgz");
    std::ifstream raw(exported, std::ios::binary);
    CHECK((raw.get() == 0x1f && raw.get() == 0x8b));  // gzip magic bytes
#else
    CHECK(exported == output / "interior-sheet_preprocessed.mesh");
#endif
    CHECK(mfem::Mesh(exported.string()).GetNV() == nv);
  }

  // Deprecated global option. Disabling mesh cracking contradicts boundaries which request
  // it.
  CHECK(NumVertices({{"PEC", {{"Attributes", {7}}}}}, legacy) == nv_cut);
  CHECK(NumVertices(Impedance(false), legacy) == nv_cut);
  CHECK(NumVertices(Impedance(true), legacy) == nv_cut);
  CHECK(NumVertices(Conductivity(nullptr), off) == nv);
  CHECK(NumVertices(Impedance(false), off) == nv);
  CHECK(NumVertices({{"PMC", {{"Attributes", {7}}}}}, off) == nv);
  CHECK_THROWS(NumVertices(Impedance(true), off));
  CHECK_THROWS(NumVertices(Conductivity(true), off));
  CHECK_THROWS(NumVertices(RationalImpedance(true), off));

  // Each face of a cracked impedance boundary has the given surface impedance, except with
  // the deprecated global option, which splits it between the two faces.
  auto SplitAttributes = [&](const json &boundaries, const json &model)
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Verbose", 0}}},
                   {"Model", {{"Mesh", mesh_path.string()}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", boundaries},
                   {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
    config["Model"].update(model);
    IoData iodata(config, false);
    mesh::ReadMesh(iodata, Mpi::World());
    REQUIRE(iodata.boundaries.cracked_attributes == std::unordered_set<int>{7});
    return iodata.boundaries.split_impedance_attributes;
  };
  CHECK(SplitAttributes(Impedance(true), none).empty());
  CHECK(SplitAttributes(RationalImpedance(true), none).empty());
  CHECK(SplitAttributes(Impedance(false), legacy) == std::unordered_set<int>{7});
  CHECK(SplitAttributes(Impedance(true), legacy) == std::unordered_set<int>{7});

  // Refinement boxes make the hexahedral mesh nonconformal, which cannot be cracked.
  const json box = {{"Refinement",
                     {{"Boxes",
                       {{{"Levels", 1},
                         {"BoundingBoxMin", {0.0, 0.0, 0.0}},
                         {"BoundingBoxMax", {0.5, 0.5, 1.0}}}}}}}};
  CHECK_THROWS(NumVertices(Impedance(true), box));
  CHECK_THROWS(NumVertices({{"PMC", {{"Attributes", {7}}}}}, box));
  CHECK_NOTHROW(NumVertices(Impedance(false), box));
  CHECK_NOTHROW(NumVertices(
      {{"PMC", {{"Attributes", {7}}}}},
      {{"CrackInternalBoundaryElements", false}, {"Refinement", box["Refinement"]}}));

  // A nonconformal input mesh, for example from a previous adaptive simulation, cannot be
  // cracked: it must already be cracked along the boundaries which are to be cracked.
  // Refine the element below the sheet next to the origin, such that it has hanging faces.
  auto WriteNonconformal = [](mfem::Mesh &&m, const fs::path &path)
  {
    m.EnsureNCMesh(true);
    mfem::Array<int> marked;
    mfem::Vector c;
    for (int e = 0; e < m.GetNE(); e++)
    {
      m.GetElementCenter(e, c);
      if (c(0) < 0.5 && c(1) < 0.5 && c(2) < 0.5)
      {
        marked.Append(e);
      }
    }
    REQUIRE(marked.Size() == 1);
    m.GeneralRefinement(marked, 1, 0);
    std::ofstream fo(path);
    fo.precision(17);
    m.Print(fo);
    return m.GetNV();
  };
  const auto nc_path = temp_dir / "interior-sheet-nc.mesh";
  const auto nc_cut_path = temp_dir / "interior-sheet-nc-cracked.mesh";
  WriteNonconformal(mfem::Mesh(mesh), nc_path);
  const int nv_nc_cut = WriteNonconformal(
      std::move(*LoadMesh(Impedance(true), none, mesh_path)), nc_cut_path);
  CHECK_THROWS(LoadMesh(Impedance(true), none, nc_path));
  CHECK_THROWS(LoadMesh(Conductivity(true), none, nc_path));
  CHECK_THROWS(LoadMesh({{"PMC", {{"Attributes", {7}}}}}, none, nc_path));
  CHECK_THROWS(LoadMesh({{"PEC", {{"Attributes", {7}}}}}, legacy, nc_path));
  CHECK_NOTHROW(LoadMesh(Impedance(false), none, nc_path));
  CHECK_NOTHROW(LoadMesh({{"PEC", {{"Attributes", {7}}}}}, none, nc_path));
  CHECK_NOTHROW(LoadMesh({{"PMC", {{"Attributes", {7}}}}}, off, nc_path));
  CHECK(LoadMesh(Impedance(true), none, nc_cut_path, false)->GetNV() == nv_nc_cut);
  CHECK(LoadMesh({{"PMC", {{"Attributes", {7}}}}}, none, nc_cut_path, false)->GetNV() ==
        nv_nc_cut);
}

TEST_CASE("Default conductivity sheet warning", "[geodata][Serial]")
{
  // Unit cube hexahedral mesh with interior boundary elements (attribute 7) on z = 0.5,
  // spanning the domain (exterior boundary attributes 1-6). One exterior element and one
  // element on z = 0.5 have attribute 8, which is both exterior and interior.
  auto base = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
  std::vector<int> sheet_faces;
  mfem::Array<int> fv;
  for (int f = 0; f < base.GetNumFaces(); f++)
  {
    int e1, e2;
    base.GetFaceElements(f, &e1, &e2);
    base.GetFaceVertices(f, fv);
    bool on_sheet = (e2 >= 0);
    for (auto v : fv)
    {
      on_sheet = on_sheet && std::abs(base.GetVertex(v)[2] - 0.5) < 1.0e-12;
    }
    if (on_sheet)
    {
      sheet_faces.push_back(f);
    }
  }
  REQUIRE(sheet_faces.size() == 4);
  mfem::Mesh mesh(3, base.GetNV(), base.GetNE(),
                  base.GetNBE() + static_cast<int>(sheet_faces.size()));
  for (int v = 0; v < base.GetNV(); v++)
  {
    mesh.AddVertex(base.GetVertex(v));
  }
  for (int e = 0; e < base.GetNE(); e++)
  {
    mesh.AddElement(base.GetElement(e)->Duplicate(&mesh));
  }
  for (int be = 0; be < base.GetNBE(); be++)
  {
    auto *el = base.GetBdrElement(be)->Duplicate(&mesh);
    if (be == 0)
    {
      el->SetAttribute(8);
    }
    mesh.AddBdrElement(el);
  }
  for (auto f : sheet_faces)
  {
    auto *el = base.GetFace(f)->Duplicate(&mesh);
    el->SetAttribute(f == sheet_faces.back() ? 8 : 7);
    mesh.AddBdrElement(el);
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  mesh.SetAttributes();

  config::ConductivityData cond;
  cond.sigma = 5.8e7;
  cond.attributes = {7};
  auto Sheets = [&](const config::ConductivityData &data)
  {
    return mesh::GetDefaultConductivitySheetAttributes(
        mesh, std::vector<config::ConductivityData>{data});
  };

  // Interior boundary without "Crack", also with a "Thickness".
  CHECK(Sheets(cond) == std::vector<int>{7});
  config::ConductivityData film = cond;
  film.h = 1.0e-3;
  CHECK(Sheets(film) == std::vector<int>{7});

  // Exterior boundaries, and attributes with an exterior element, are not reported.
  cond.attributes = {1};
  CHECK(Sheets(cond).empty());
  cond.attributes = {8};
  CHECK(Sheets(cond).empty());
  cond.attributes = {1, 7, 8};
  CHECK(Sheets(cond) == std::vector<int>{7});
  cond.attributes = {7, 12};  // No boundary elements with attribute 12.
  CHECK(Sheets(cond) == std::vector<int>{7});
  cond.attributes = {7};

  // An explicit "Crack", either way, is an informed choice.
  config::ConductivityData given = cond;
  given.crack_given = true;
  CHECK(Sheets(given).empty());
  given.crack = true;
  CHECK(Sheets(given).empty());

  // Nothing is reported without conductivity boundaries.
  CHECK(mesh::GetDefaultConductivitySheetAttributes(mesh,
                                                    std::vector<config::ConductivityData>{})
            .empty());
}

// MFEM identifies a face by its three smallest vertex numbers. A cracked quadrilateral with
// three vertices on the crack front (at a corner of the crack) merges with its twin and the
// crack closes there, unless the front vertices are numbered last.
TEST_CASE_METHOD(palace::test::SharedTempDir, "CrackQuadrilateralCorners",
                 "[geodata][Serial]")
{
  // Hexahedral mesh with an interior boundary (attribute 7) made of the four quadrilaterals
  // of z = 0.5 around the center of the domain: each has three vertices on the crack front
  // and one (the center) in its interior.
  auto base = mfem::Mesh::MakeCartesian3D(4, 4, 2, mfem::Element::HEXAHEDRON);
  std::vector<int> sheet_faces;
  mfem::Array<int> fv;
  for (int f = 0; f < base.GetNumFaces(); f++)
  {
    int e1, e2;
    base.GetFaceElements(f, &e1, &e2);
    base.GetFaceVertices(f, fv);
    bool on_sheet = (e2 >= 0);
    for (auto v : fv)
    {
      const double *x = base.GetVertex(v);
      on_sheet = on_sheet && std::abs(x[2] - 0.5) < 1.0e-12 && x[0] > 0.25 - 1.0e-12 &&
                 x[0] < 0.75 + 1.0e-12 && x[1] > 0.25 - 1.0e-12 && x[1] < 0.75 + 1.0e-12;
    }
    if (on_sheet)
    {
      sheet_faces.push_back(f);
    }
  }
  REQUIRE(sheet_faces.size() == 4);
  mfem::Mesh mesh(3, base.GetNV(), base.GetNE(),
                  base.GetNBE() + static_cast<int>(sheet_faces.size()));
  for (int v = 0; v < base.GetNV(); v++)
  {
    mesh.AddVertex(base.GetVertex(v));
  }
  for (int e = 0; e < base.GetNE(); e++)
  {
    mesh.AddElement(base.GetElement(e)->Duplicate(&mesh));
  }
  for (int be = 0; be < base.GetNBE(); be++)
  {
    mesh.AddBdrElement(base.GetBdrElement(be)->Duplicate(&mesh));
  }
  for (auto f : sheet_faces)
  {
    auto *el = base.GetFace(f)->Duplicate(&mesh);
    el->SetAttribute(7);
    mesh.AddBdrElement(el);
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  mesh.SetAttributes();
  const auto mesh_path = temp_dir / "crack-quad-corners.mesh";
  {
    std::ofstream fo(mesh_path);
    mesh.Print(fo);
  }

  // Crack the mesh along the interior boundary. Only the center vertex is duplicated.
  json config = {
      {"Problem", {{"Type", "Eigenmode"}, {"Verbose", 0}}},
      {"Model", {{"Mesh", mesh_path.string()}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries",
       {{"Impedance", {{{"Attributes", {7}}, {"Ls", 1.0e-12}, {"Crack", true}}}}}},
      {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
  IoData iodata(config, false);
  auto cracked = mesh::Load(iodata, Mpi::World());
  REQUIRE(cracked);
  CHECK(cracked->GetNV() == mesh.GetNV() + 1);

  // Every boundary element of the crack must border a single element, on its own side.
  // Without the renumbering, the quadrilateral whose center vertex has the largest number
  // of its four merges with its twin, and its 2 boundary elements lie on the same face.
  int n_crack = 0, n_merged = 0;
  for (int be = 0; be < cracked->GetNBE(); be++)
  {
    if (cracked->GetBdrAttribute(be) != 7)
    {
      continue;
    }
    int e1, e2;
    cracked->GetFaceElements(cracked->GetBdrElementFaceIndex(be), &e1, &e2);
    n_crack++;
    n_merged += (e2 >= 0);
  }
  CHECK(n_crack == 8);
  CHECK(n_merged == 0);
}

TEST_CASE_METHOD(palace::test::SharedTempDir, "CrackDisplacement2D", "[geodata][Serial]")
{
  // An interior boundary (attribute 5) made of the two edges of x = 0.5 around the center
  // of the unit square. Cracked, only the center vertex is duplicated, and its copies are
  // moved apart, with and without nodes.
  const auto type = GENERATE(mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL);
  const int order = GENERATE(1, 2);
  CAPTURE(type, order);
  auto mesh = mfem::Mesh::MakeCartesian2D(4, 4, type);
  mfem::Array<mfem::Element *> sheet;
  mfem::Array<int> sheet_faces, fv;
  for (int f = 0; f < mesh.GetNumFaces(); f++)
  {
    mesh.GetFaceVertices(f, fv);
    const double *x0 = mesh.GetVertex(fv[0]), *x1 = mesh.GetVertex(fv[1]);
    if (x0[0] == 0.5 && x1[0] == 0.5 && std::abs(0.5 * (x0[1] + x1[1]) - 0.5) < 0.2)
    {
      sheet.Append(mesh.GetFace(f)->Duplicate(&mesh));
      sheet.Last()->SetAttribute(5);
      sheet_faces.Append(f);
    }
  }
  REQUIRE(sheet.Size() == 2);
  mesh.AddBdrElements(sheet, sheet_faces);
  mesh.SetAttributes();
  if (order > 1)
  {
    mesh.SetCurvature(order);
  }
  const auto mesh_path = temp_dir / "crack-2d.mesh";
  {
    std::ofstream fo(mesh_path);
    mesh.Print(fo);
  }

  json config = {
      {"Problem", {{"Type", "Eigenmode"}, {"Verbose", 0}}},
      {"Model", {{"Mesh", mesh_path.string()}, {"CrackDisplacementFactor", 1.0e-3}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries",
       {{"Impedance", {{{"Attributes", {5}}, {"Ls", 1.0e-12}, {"Crack", true}}}}}},
      {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
  IoData iodata(config, false);
  auto cracked = mesh::Load(iodata, Mpi::World());
  REQUIRE(cracked);
  REQUIRE(cracked->GetNV() == mesh.GetNV() + 1);
  if (const auto *nodes = cracked->GetNodes())
  {
    nodes->HostRead();
  }
  std::vector<double> x_center;
  for (int v = 0; v < cracked->GetNV(); v++)
  {
    double x[3] = {0.0, 0.0, 0.0};
    cracked->GetNode(v, x);
    if (std::abs(x[0] - 0.5) < 0.1 && std::abs(x[1] - 0.5) < 0.1)
    {
      x_center.push_back(x[0]);
    }
  }
  REQUIRE(x_center.size() == 2);
  CHECK(std::abs(x_center[0] - x_center[1]) > 1.0e-4);
}

TEST_CASE_METHOD(palace::test::SharedTempDir, "Mesh without nodes", "[geodata][Serial]")
{
  // The square 0.25 < x, y < 0.75 of the unit square has attribute 1, the rest 2.
  auto mesh = mfem::Mesh::MakeCartesian2D(4, 4, mfem::Element::TRIANGLE);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::Vector c;
    mesh.GetElementCenter(e, c);
    c -= 0.5;
    mesh.SetAttribute(e, (c.Normlinf() < 0.25) ? 1 : 2);
  }
  mesh.SetAttributes();
  json config = {{"Problem", {{"Type", "Eigenmode"}, {"Verbose", 0}}},
                 {"Model", json::object()},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", json::object()},
                 {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};

  SECTION("No boundary elements left")
  {
    // The boundary elements are removed with the elements of attribute 2, and none are
    // added. With RemoveCurvature, the distributed mesh has no nodes either.
    const bool remove_curvature = GENERATE(false, true);
    CAPTURE(remove_curvature);
    config["Model"]["RemoveCurvature"] = remove_curvature;
    config["Model"]["AddInterfaceBoundaryElements"] = false;
    const auto path = temp_dir / "inner.mesh";
    {
      std::ofstream fo(path);
      mesh.Print(fo);
    }
    config["Model"]["Mesh"] = path.string();
    IoData iodata(config, false);
    const auto inner = mesh::ReadMesh(iodata, Mpi::World());
    CHECK(inner->GetNE() == 8);
    CHECK((inner->GetNodes() == nullptr) == remove_curvature);
    if (!remove_curvature)
    {
      CHECK(inner->GetNBE() == 0);
    }
  }

  SECTION("Unused vertex")
  {
    mesh.AddVertex(100.0, 0.0);
    const auto path = temp_dir / "unused.vtk";
    {
      std::ofstream fo(path);
      mesh.PrintVTK(fo);
    }
    config["Model"]["Mesh"] = path.string();
    config["Domains"]["Materials"][0]["Attributes"] = {1, 2};
    IoData iodata(config, false);
    const auto used = mesh::Load(iodata, Mpi::World());
    REQUIRE(used);
    mfem::Vector bbmin, bbmax;
    used->GetBoundingBox(bbmin, bbmax);
    CHECK(bbmax(0) == 1.0);
  }
}

TEST_CASE("Mesh with fewer elements than processes", "[geodata][Serial][Parallel]")
{
  // A mesh of a single hexahedron: on more processes, the others have no elements. The
  // conformal mesh is distributed by parts, the nonconformal one for adaptation whole.
  const bool nonconformal = GENERATE(false, true);
  CAPTURE(nonconformal);
  const auto mesh_path =
      fs::path(PALACE_TEST_DATA_DIR) / "lumpedport_mesh" / "cube_mesh_1_1_1_hex.msh";
  json config = {{"Problem", {{"Type", "Electrostatic"}, {"Verbose", 0}}},
                 {"Model", {{"Mesh", mesh_path.string()}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries",
                  {{"Ground", {{"Attributes", {100}}}},
                   {"Terminal", {{{"Index", 1}, {"Attributes", {101}}}}}}}};
  if (nonconformal)
  {
    config["Model"]["Refinement"] = {{"MaxIts", 1}, {"Nonconformal", true}};
  }
  IoData iodata(config, false);
  MPI_Comm comm = Mpi::World();
  auto mesh = mesh::ReadMesh(iodata, comm);
  REQUIRE(mesh);
  CHECK(mesh->Nonconforming() == nonconformal);
  CHECK(mesh->GetGlobalNE() == 1);
  CHECK(mesh->GetNE() == (Mpi::Root(comm) ? 1 : 0));
  REQUIRE(mesh->GetNodes());
  CHECK(mesh->SpaceDimension() == 3);

  // At most one element on a process is as balanced as the mesh can be.
  CHECK(mesh::GetImbalanceRatio(*mesh) == 1.0);

  // Refined, its eight elements are on the first process: a process without elements makes
  // the rebalancing of either mesh due.
  mesh->UniformRefinement();
  const double ratio = mesh::RebalanceMesh(iodata, mesh);
  CHECK((ratio > iodata.model.refinement.maximum_imbalance) == (Mpi::Size(comm) > 1));
  CHECK(mesh->Nonconforming() == nonconformal);
  CHECK(mesh->GetGlobalNE() == 8);
  int ne = mesh->GetNE();
  Mpi::GlobalSum(1, &ne, comm);
  CHECK(ne == 8);
  REQUIRE(mesh->GetNodes());
  CHECK_THAT(mesh::GetVolume(*mesh, mesh::AttrToMarker(1, std::vector<int>{1})),
             WithinRel(1.0, 1.0e-12));
}

TEST_CASE("Nonconforming prism mesh spaces in parallel", "[geodata][Serial][Parallel]")
{
  // An edge inside a refined quadrilateral face of a prism mesh also belongs to prisms
  // which touch the face only along this edge. With the refinement trees split between the
  // processes (round robin over the leaves), these prisms are on another process than the
  // refined prisms of the face, and the edge must still be constrained there (mfem#5817):
  // otherwise the parallel space has more unknowns than the serial one.
  auto smesh = mfem::Mesh::MakeCartesian3D(6, 6, 2, mfem::Element::WEDGE, 1.0, 1.0, 0.1);
  smesh.EnsureNCMesh(true);
  for (int l = 0; l < 2; l++)
  {
    // Refine the prisms touching a slab, without limiting the level difference.
    mfem::Array<mfem::Refinement> refinements;
    for (int e = 0; e < smesh.GetNE(); e++)
    {
      mfem::Array<int> v;
      smesh.GetElementVertices(e, v);
      if (std::any_of(v.begin(), v.end(),
                      [&smesh](int i)
                      {
                        const double *x = smesh.GetVertex(i);
                        return x[0] >= 0.3 && x[0] <= 0.35 && x[2] <= 0.05;
                      }))
      {
        refinements.Append(mfem::Refinement(e));
      }
    }
    smesh.GeneralRefinement(refinements, 1, 0);
  }
  std::vector<int> partitioning(smesh.GetNE());
  for (int e = 0; e < smesh.GetNE(); e++)
  {
    partitioning[e] = e % Mpi::Size(Mpi::World());
  }
  mfem::ParMesh pmesh(Mpi::World(), smesh, partitioning.data());
  for (int p = 1; p <= 3; p++)
  {
    CAPTURE(p);
    mfem::H1_FECollection h1_fec(p + 1, 3);
    mfem::ND_FECollection nd_fec(p, 3);
    for (const mfem::FiniteElementCollection *fec :
         std::array<const mfem::FiniteElementCollection *, 2>{&h1_fec, &nd_fec})
    {
      CAPTURE(fec->Name());
      mfem::FiniteElementSpace fespace(&smesh, fec);
      mfem::ParFiniteElementSpace pfespace(&pmesh, fec);
      CHECK(pfespace.GlobalTrueVSize() == fespace.GetTrueVSize());
    }
  }
}

TEST_CASE("Default IOData", "[iodata][Serial]")
{
  config::MaterialData material;
  material.attributes = {1};

  config::PeriodicBoundaryData periodic;

  // Pull from the mfem externals data folder.
  mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON);
  mfem::ParMesh pmesh(Mpi::World(), mesh);

  MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC, pmesh);

  REQUIRE(mat_op.HasLossTangent() == false);
}

}  // namespace palace
