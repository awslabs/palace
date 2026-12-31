// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <fstream>
#include <memory>
#include <numeric>
#include <random>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include "fixtures.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/ncmeshio.hpp"
#include "utils/partition.hpp"

namespace palace
{
using json = nlohmann::json;

namespace
{

// Partition the mesh as if the processes with the same color were a node. Checks that every
// process gets the same answer, and elements if it is true.
bool Partition(mfem::ParMesh &mesh, int color, mfem::Array<int> &partitioning)
{
  MPI_Comm comm = mesh.GetComm(), node_comm;
  MPI_Comm_split(comm, color, Mpi::Rank(comm), &node_comm);
  const bool ok = mesh::PartitionOnNodes(comm, node_comm, mesh, partitioning);
  MPI_Comm_free(&node_comm);
  bool all = ok, any = ok;
  Mpi::GlobalAnd(1, &all, comm);
  Mpi::GlobalOr(1, &any, comm);
  CHECK(all == any);
  if (ok)
  {
    REQUIRE(partitioning.Size() == mesh.GetNE());
    std::vector<int> count(Mpi::Size(comm), 0);
    for (int p : partitioning)
    {
      REQUIRE((p >= 0 && p < Mpi::Size(comm)));
      count[p]++;
    }
    Mpi::GlobalSum(Mpi::Size(comm), count.data(), comm);
    CHECK(std::ranges::min(count) > 0);
  }
  return ok;
}

// The number of faces between processes with different colors.
int CountFaces(mfem::ParMesh &mesh, int color)
{
  mfem::L2_FECollection fec(0, mesh.Dimension());
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ParGridFunction x(&fespace);
  x = color;
  x.ExchangeFaceNbrData();
  const double *colors = x.FaceNbrData().HostRead();
  int count = 0;
  for (int f = 0; f < mesh.GetNumFacesWithGhost(); f++)
  {
    const auto info = mesh.GetFaceInformation(f);
    count += info.IsShared() && colors[info.element[1].index] != color;
  }
  Mpi::GlobalSum(1, &count, mesh.GetComm());
  return count / 2;
}

// Rebalance the mesh as an adaptive simulation does.
void Rebalance(std::unique_ptr<mfem::ParMesh> &mesh)
{
  IoData iodata(json{{"Problem", {{"Type", "Electrostatic"}, {"Verbose", 0}}},
                     {"Model", {{"Mesh", "unused.mesh"}}},
                     {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                     {"Boundaries", json::object()}},
                false);
  mesh::RebalanceMesh(iodata, mesh);
}

// A unit cube, refined twice towards a corner, which leaves hanging nodes between the
// processes and most elements on a few of them.
mfem::ParMesh MakeRefinedCube(MPI_Comm comm, mfem::Element::Type type)
{
  const int n = (type == mfem::Element::HEXAHEDRON) ? 10 : 6;
  auto smesh = mfem::Mesh::MakeCartesian3D(n, n, n, type);
  smesh.EnsureNCMesh(true);
  mfem::ParMesh mesh(comm, smesh);
  for (double r : {0.6, 0.3})
  {
    mfem::Array<int> marked;
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      mfem::Vector x(3);
      mesh.GetElementCenter(e, x);
      if (x.Norml2() < r)
      {
        marked.Append(e);
      }
    }
    mesh.GeneralRefinement(marked, 1, 1);
  }
  return mesh;
}

}  // namespace

// CI runs [Parallel] tests on 2 processes, on which every layout is one node or one process
// per node: [Regression] runs these on more.
TEST_CASE("Partition of a nonconforming mesh on nodes", "[partition][Parallel][Regression]")
{
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  auto mesh = MakeRefinedCube(
      comm, GENERATE(mfem::Element::HEXAHEDRON, mfem::Element::TETRAHEDRON));
  if (GENERATE(false, true))
  {
    // Start with processes, and nodes, without elements.
    mfem::Array<int> on_root(mesh.GetNE());
    on_root = 0;
    mesh.Rebalance(on_root);
  }
  const auto ne = mesh.GetGlobalNE();
  mfem::H1_FECollection fec(2, 3);
  const auto num_dofs = mfem::ParFiniteElementSpace(&mesh, &fec).GlobalTrueVSize();

  // One node, one process per node, and two nodes: as many consecutive processes on each,
  // one process on the first, and alternate processes. Then one process beside two nodes.
  const int color = GENERATE_COPY(0, rank, 2 * rank / size, std::min(rank, 1), rank % 2,
                                  std::min(rank, 1 + 2 * rank / size));
  mfem::Array<int> partitioning, again;
  REQUIRE(Partition(mesh, color, partitioning));
  REQUIRE(Partition(mesh, color, again));
  CHECK(std::ranges::equal(partitioning, again));
  mfem::ParMesh consecutive(mesh);
  auto rebalanced = std::make_unique<mfem::ParMesh>(mesh);
  mesh.Rebalance(partitioning);
  CHECK(mesh.GetGlobalNE() == ne);
  CHECK(mfem::ParFiniteElementSpace(&mesh, &fec).GlobalTrueVSize() == num_dofs);
  CHECK(mesh::GetImbalanceRatio(mesh) < 1.1 + 8.0 * size / ne);  // Or a few elements

  // Fewer faces between processes, and between nodes, than with consecutive elements.
  consecutive.Rebalance();
  for (int c : {rank, color})
  {
    const int faces = CountFaces(mesh, c), faces_consecutive = CountFaces(consecutive, c);
    CAPTURE(size, faces, faces_consecutive);
    CHECK((faces < faces_consecutive || faces_consecutive == 0));
  }
  Rebalance(rebalanced);
  CHECK(CountFaces(*rebalanced, rank) < CountFaces(consecutive, rank));

  // Alternate processes share most of their faces with processes of their node.
  bool alternate = color == rank % 2;
  Mpi::GlobalAnd(1, &alternate, comm);
  if (alternate && size > 3)
  {
    CHECK(2 * CountFaces(mesh, color) < CountFaces(mesh, rank));
  }
}

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "Partition of a saved nonconforming mesh when it is read",
                 "[partition][Parallel][Regression]")
{
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm);
  auto mesh = MakeRefinedCube(
      comm, GENERATE(mfem::Element::HEXAHEDRON, mfem::Element::TETRAHEDRON));

  mesh.Rebalance();
  const int faces_consecutive = CountFaces(mesh, rank);

  // Scatter the elements over the processes, so that consecutive elements of the file are
  // far from each other.
  mfem::Array<int> scattered(mesh.GetNE());
  for (int i = 0; i < scattered.Size(); i++)
  {
    scattered[i] = i % Mpi::Size(comm);
  }
  mesh.Rebalance(scattered);
  IoData iodata(Units(1.0, 1.0));
  iodata.model.mesh = (temp_dir / "cube.mesh").string();
  iodata.model.clean_unused_elements = false;
  REQUIRE(mesh::PrintParallelNCMesh(mesh, 1.0, iodata.model.mesh, false));

  auto smesh = mesh::Load(iodata, comm);
  REQUIRE(static_cast<bool>(iodata.nc_mesh_file));  // Read in parallel
  auto read = mesh::Partition(iodata, std::move(smesh), comm);
  CHECK(read->GetGlobalNE() == mesh.GetGlobalNE());
  const int faces = CountFaces(*read, rank);
  CAPTURE(faces, faces_consecutive);
  CHECK(faces < faces_consecutive);
}

TEST_CASE("Partition of a serial mesh", "[partition][Parallel][Regression]")
{
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  auto smesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
      8, 8, 8, GENERATE(mfem::Element::HEXAHEDRON, mfem::Element::TETRAHEDRON)));

  // Shuffle the elements, so that consecutive elements are far from each other.
  mfem::Array<int> order(smesh->GetNE());
  std::iota(order.begin(), order.end(), 0);
  std::shuffle(order.begin(), order.end(), std::mt19937(1));
  smesh->ReorderElements(order);
  if (GENERATE(false, true))
  {
    smesh->EnsureNCMesh(true);
    smesh->GeneralRefinement(mfem::Array<int>({0, 1, 2, 3}), 1, 1);
  }
  const int ne = smesh->GetNE();
  mfem::Array<int> consecutive(ne);
  for (int e = 0; e < ne; e++)
  {
    consecutive[e] = e * size / ne;
  }
  mfem::ParMesh reference(comm, *smesh, consecutive.GetData());
  IoData iodata(Units(1.0, 1.0));
  const auto mesh = mesh::Partition(iodata, std::move(smesh), comm);
  CHECK(mesh->GetGlobalNE() == ne);
  CHECK(mesh::GetImbalanceRatio(*mesh) < 1.1 + 8.0 * size / ne);  // Or a few elements
  const int faces = CountFaces(*mesh, rank),
            faces_consecutive = CountFaces(reference, rank);
  CAPTURE(size, faces, faces_consecutive);
  CHECK(2 * faces < faces_consecutive);
}

TEST_CASE_METHOD(test::SharedTempDir, "Partition of a mesh from a file",
                 "[partition][Parallel][Regression]")
{
  // Element e is between x = e and e + 1. The processes take the elements in turn.
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm), ne = 4 * size;
  auto smesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
      ne, 1, 1, mfem::Element::HEXAHEDRON, ne, 1.0, 1.0, /*sfc_ordering=*/false));
  IoData iodata(Units(1.0, 1.0));
  iodata.model.partitioning = (temp_dir / "partitioning.txt").string();
  iodata.model.refinement.max_it = GENERATE(0, 1);  // Sent by parts, or whole
  if (rank == 0)
  {
    std::ofstream file(iodata.model.partitioning);
    file << "number_of_elements " << ne << "\nnumber_of_processors " << size << "\n";
    for (int e = 0; e < ne; e++)
    {
      file << e % size << "\n";
    }
  }
  const auto mesh = mesh::Partition(iodata, std::move(smesh), comm);
  REQUIRE(mesh->GetNE() == 4);
  for (int e = 0; e < 4; e++)
  {
    mfem::Vector center;
    mesh->GetElementCenter(e, center);
    CHECK(static_cast<int>(center[0]) % size == rank);
  }
}

TEST_CASE("Partition of a mesh with few elements on nodes",
          "[partition][Parallel][Regression]")
{
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  const int color = GENERATE_COPY(0, rank, 2 * rank / size, std::min(rank, 1), rank % 2);
  auto MakeMesh = [&](int n)
  {
    auto smesh = mfem::Mesh::MakeCartesian3D(n, 1, 1, mfem::Element::HEXAHEDRON);
    smesh.EnsureNCMesh();
    return std::make_unique<mfem::ParMesh>(comm, smesh);
  };
  mfem::Array<int> partitioning;

  // From one element per process on, a partition may fail, but on all processes.
  for (int n = size; n < 4 * size; n++)
  {
    CAPTURE(n);
    Partition(*MakeMesh(n), color, partitioning);
  }

  // With fewer it does, and the elements are still distributed.
  if (size > 2)
  {
    auto mesh = MakeMesh(size - 1);
    CHECK(!Partition(*mesh, color, partitioning));
    mfem::Array<int> on_root(mesh->GetNE());
    on_root = 0;
    mesh->Rebalance(on_root);
    Rebalance(mesh);
    CHECK(mesh->GetGlobalNE() == size - 1);
    CHECK(mesh->GetNE() <= 1);

    auto smesh = mfem::Mesh::MakeCartesian3D(size - 1, 1, 1, mfem::Element::HEXAHEDRON);
    const auto part = mesh::GetMeshPartitioning(comm, rank == 0 ? &smesh : nullptr);
    CHECK(std::ranges::adjacent_find(part) == part.end());
  }
}

}  // namespace palace
