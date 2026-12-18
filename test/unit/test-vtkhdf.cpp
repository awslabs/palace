// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <filesystem>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "linalg/vector.hpp"
#include "utils/ceedparaviewdatacollection.hpp"
#include "utils/communication.hpp"

#if defined(PALACE_WITH_HDF5)
#include <hdf5.h>
#endif

namespace palace
{

#if defined(PALACE_WITH_HDF5)

namespace
{

// Read a whole dataset, converted to double, or an empty vector if it does not exist.
std::vector<double> ReadDataset(hid_t file, const std::string &path)
{
  if (H5Lexists(file, path.c_str(), H5P_DEFAULT) <= 0)
  {
    return {};
  }
  const hid_t dset = H5Dopen2(file, path.c_str(), H5P_DEFAULT);
  const hid_t space = H5Dget_space(dset);
  std::vector<double> values(static_cast<std::size_t>(H5Sget_simple_extent_npoints(space)));
  H5Dread(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, values.data());
  H5Sclose(space);
  H5Dclose(dset);
  return values;
}

}  // namespace

TEST_CASE_METHOD(test::SharedTempDir, "CeedParaView writes VTKHDF time steps",
                 "[vtkhdf][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const int num_parts = Mpi::Size(comm), rank = Mpi::Rank(comm);
  auto serial_mesh =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  mfem::ParMesh pmesh(comm, serial_mesh);
  const auto file_path = (temp_dir / "vtkhdf" / "domain.vtkhdf").string();
  CeedParaViewDataCollection collection(temp_dir / "paraview", &pmesh);
  collection.SetOutputFormats(false, file_path);
  collection.SetDataFormat(mfem::VTKFormat::BINARY32);
  collection.SetCompressionLevel(0);
  collection.SetHighOrderOutput(true);
  collection.SetLevelsOfDetail(2);

  // A coefficient field equal to the x coordinate, and a point-major point field equal to
  // the rank, for the first step only. The second step adds the cell field Rank.
  std::vector<int> bases;
  int num_points = 0;
  for (int i = 0; i < pmesh.GetNE(); i++)
  {
    bases.push_back(num_points);
    num_points += mfem::GlobGeometryRefiner.Refine(pmesh.GetElementBaseGeometry(i), 2, 1)
                      ->RefPts.GetNPoints();
  }
  mfem::FunctionCoefficient x([](const mfem::Vector &p) { return p(0); });
  collection.RegisterCoeffField("X", &x);
  collection.RegisterDomainPointEvaluator(
      "P", [&](Vector &values) { values = rank + 1.0; }, bases, 2, 2 * num_points, true);
  collection.SetCycle(0);
  collection.SetTime(1.0);
  collection.Save();
  collection.DeregisterDomainPointFields();
  Vector rank_cells(pmesh.GetNE());
  rank_cells = rank + 1.0;
  collection.RegisterDomainCellField("Rank", rank_cells);
  collection.SetCycle(1);
  collection.SetTime(2.0);
  collection.Save();

  int global[2] = {num_points, pmesh.GetNE()};
  Mpi::GlobalSum(2, global, comm);
  const std::size_t np = global[0], nc = global[1];
  CHECK(!std::filesystem::exists(temp_dir / "paraview"));
  if (rank != 0)
  {
    return;
  }
  const hid_t file = H5Fopen(file_path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
  REQUIRE(file >= 0);
  auto Read = [&](const std::string &path) { return ReadDataset(file, "/VTKHDF/" + path); };

  // The mesh of the first step, used by both steps, with unused part entries at the second.
  const auto num_points_parts = Read("NumberOfPoints");
  const auto num_cells_parts = Read("NumberOfCells");
  REQUIRE(num_points_parts.size() == 2 * static_cast<std::size_t>(num_parts));
  REQUIRE(num_cells_parts.size() == 2 * static_cast<std::size_t>(num_parts));
  double sum_points = 0.0, sum_cells = 0.0, sum_unused = 0.0;
  for (int p = 0; p < num_parts; p++)
  {
    sum_points += num_points_parts[p];
    sum_cells += num_cells_parts[p];
    sum_unused += num_points_parts[num_parts + p] + num_cells_parts[num_parts + p];
  }
  CHECK(sum_points == np);
  CHECK(sum_cells == nc);
  CHECK(sum_unused == 0.0);
  const auto points = Read("Points");
  REQUIRE(points.size() == 3 * np);
  CHECK(Read("Types") == std::vector<double>(nc, 71.0));  // VTK_LAGRANGE_TETRAHEDRON
  CHECK(Read("Connectivity").size() == np);
  CHECK(Read("Offsets").size() == nc + 2 * num_parts);
  CHECK(Read("CellData/attribute") == std::vector<double>(nc, 1.0));

  // The steps, with the offsets of each data array.
  CHECK(Read("Steps/Values") == std::vector<double>{1.0, 2.0});
  CHECK(Read("Steps/NumberOfParts") == std::vector<double>(2, num_parts));
  for (const char *name :
       {"Steps/PartOffsets", "Steps/PointOffsets", "Steps/CellOffsets",
        "Steps/ConnectivityIdOffsets", "Steps/CellDataOffsets/attribute"})
  {
    CHECK(Read(name) == std::vector<double>{0.0, 0.0});
  }
  CHECK(Read("Steps/PointDataOffsets/X") == std::vector<double>{0.0, double(np)});
  CHECK(Read("Steps/PointDataOffsets/P") == std::vector<double>{0.0, 0.0});
  CHECK(Read("Steps/CellDataOffsets/Rank") == std::vector<double>{0.0, 0.0});
  const auto x_values = Read("PointData/X");
  REQUIRE(x_values.size() == 2 * np);
  for (std::size_t i = 0; i < np; i++)
  {
    CHECK(std::abs(x_values[i] - points[3 * i]) < 1.0e-6);
    CHECK(x_values[np + i] == x_values[i]);
  }
  const auto p_values = Read("PointData/P");
  REQUIRE(p_values.size() == 2 * np);
  const auto rank_values = Read("CellData/Rank");
  REQUIRE(rank_values.size() == nc);
  std::size_t point = 0, cell = 0;
  for (int p = 0; p < num_parts; p++)
  {
    for (int i = 0; i < num_points_parts[p] * 2; i++, point++)
    {
      CHECK(p_values[point] == p + 1.0);
    }
    for (int i = 0; i < num_cells_parts[p]; i++, cell++)
    {
      CHECK(rank_values[cell] == p + 1.0);
    }
  }
  hsize_t nsteps = 0;
  const hid_t steps = H5Gopen2(file, "/VTKHDF/Steps", H5P_DEFAULT);
  const hid_t attr = H5Aopen(steps, "NSteps", H5P_DEFAULT);
  H5Aread(attr, H5T_NATIVE_HSIZE, &nsteps);
  CHECK(nsteps == 2);
  H5Aclose(attr);
  H5Gclose(steps);
  H5Fclose(file);
}

#endif

}  // namespace palace
