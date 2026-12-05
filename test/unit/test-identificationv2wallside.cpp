// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2stationlist.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

// The wall's side through P1's pack (ruling P3B-R45): a TWO-SIDED boundary triangle is
// packed wound out of its first material (element[0]) as an untagged face is, so the wall
// faces read their low side on a tagged interface too, at every rank count and partition,
// and on the interface elements Palace's own loader adds.

using namespace palace;
using namespace palace::identv2;

namespace
{

// The unit cube in 2 x 2 x 2 cells of tetrahedra: domain attribute 1 at x < 1/2 and 2
// beyond (swapped by `swap_materials`), the box's sides MakeCartesian3D's attributes 1 to
// 6; with `interface`, the plane x = 1/2 tagged (boundary attribute 7, 8 triangles), each
// wound as its face or reversed (`reverse_interface`); the elements in MakeCartesian3D's
// order or reversed (`reverse_elements`: the other element is element[0]).
mfem::Mesh WallMesh(bool swap_materials, bool reverse_elements, bool reverse_interface,
                    bool interface = true)
{
  auto box = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON);
  auto MeanX = [&box](const mfem::Array<int> &v)
  {
    double x = 0.0;
    for (int i = 0; i < v.Size(); i++)
    {
      x += box.GetVertex(v[i])[0] / v.Size();
    }
    return x;
  };
  mfem::Mesh mesh(3, box.GetNV(), box.GetNE(), box.GetNBE() + (interface ? 8 : 0));
  for (int v = 0; v < box.GetNV(); v++)
  {
    mesh.AddVertex(box.GetVertex(v));
  }
  mfem::Array<int> v;
  for (int i = 0; i < box.GetNE(); i++)
  {
    const int e = reverse_elements ? box.GetNE() - 1 - i : i;
    box.GetElementVertices(e, v);
    auto *element = box.GetElement(e)->Duplicate(&mesh);
    element->SetAttribute(((MeanX(v) < 0.5) != swap_materials) ? 1 : 2);
    mesh.AddElement(element);
  }
  for (int be = 0; be < box.GetNBE(); be++)
  {
    mesh.AddBdrElement(box.GetBdrElement(be)->Duplicate(&mesh));
  }
  for (int f = 0; interface && f < box.GetNumFaces(); f++)
  {
    box.GetFaceVertices(f, v);
    if (std::abs(box.GetVertex(v[0])[0] - 0.5) + std::abs(box.GetVertex(v[1])[0] - 0.5) +
            std::abs(box.GetVertex(v[2])[0] - 0.5) ==
        0.0)
    {
      mesh.AddBdrTriangle(v[0], reverse_interface ? v[2] : v[1],
                          reverse_interface ? v[1] : v[2], 7);
    }
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  return mesh;
}

IoData WallIoData()
{
  IoData iodata(Units(1.0, 1.0));
  iodata.domains.materials.resize(2);
  iodata.domains.materials[0].attributes = {1};
  iodata.domains.materials[1].attributes = {2};
  return iodata;
}

// Material 0 (attribute 1) vacuum, 1 (attribute 2) the substrate.
std::array<double, 3> WallPermittivity(int m)
{
  return (m == 0) ? std::array{1.0, 1.0, 1.0} : std::array{11.7, 11.7, 11.7};
}

// Over the packed triangles of the plane x = 1/2 with two materials (tagged, or an
// untagged copy of a shared face): counts[0] += the tagged ones, counts[1] += those whose
// winding's normal does not point out of material[0] (`low_x` is the material at x < 1/2).
void CountOutOfFirst(const BoundaryTriangles &t, int low_x, std::int64_t counts[2])
{
  for (std::size_t i = 0; i < t.kind.size(); i++)
  {
    const double *p = &t.xyz[9 * i];
    if (p[0] != 0.5 || p[3] != 0.5 || p[6] != 0.5 || t.material[2 * i + 1] < 0)
    {
      continue;
    }
    const double nx = (p[4] - p[1]) * (p[8] - p[2]) - (p[5] - p[2]) * (p[7] - p[1]);
    counts[0] += (t.kind[i] == 0);
    counts[1] += ((nx > 0.0) != (t.material[2 * i] == low_x));
  }
}

// On the root: the 8 wall faces of the plane, each side decided, the lower permittivity's
// way (low_side x normal) along x `lower_way`.
void CheckWallSides(const EdgeStageResult &stage, double lower_way)
{
  const double tau = FilterTolerance(stage.X, stage.R);
  const std::vector<std::array<double, 2>> extent = {{1.0, 1.0}};
  const WallFaceSet w = BuildWallFaces(stage.gathered, stage.classification, extent, 3.0,
                                       tau, 0.5, 1e-3 * stage.R, WallPermittivity);
  CHECK((w.equal == 0 && w.zero_area == 0 && w.crossing == 0 && w.copies_differ == 0 &&
         w.unmatched == 0));
  REQUIRE(w.face.size() == 8);
  for (const WallFace &f : w.face)
  {
    CHECK((std::abs(f.normal[0]) == 1.0 && f.low_side * f.normal[0] == lower_way));
  }
}

}  // namespace

TEST_CASE("IdentificationV2 wall side: a tagged interface packed out of its first material",
          "[identificationv2][Serial][Parallel]")
{
  const IoData iodata = WallIoData();
  const int np = Mpi::Size(MPI_COMM_WORLD);
  for (const bool swap_materials : {false, true})
  {
    for (const int order : {0, 1, 2, 3})
    {
      const bool reverse_elements = order & 1, reverse_interface = order & 2;
      auto whole = WallMesh(swap_materials, reverse_elements, reverse_interface);
      // The partitions: METIS's; a rank wall on the interface (x < 1/2 on rank 0, the rest
      // on rank 1: every interface face shared); every element on its own stride.
      std::vector<int> wall, strided;
      mfem::Array<int> v;
      for (int e = 0; e < whole.GetNE(); e++)
      {
        whole.GetElementVertices(e, v);
        double x = 0.0;
        for (int i = 0; i < v.Size(); i++)
        {
          x += whole.GetVertex(v[i])[0] / v.Size();
        }
        wall.push_back((x < 0.5) ? 0 : 1 % np);
        strided.push_back(e % np);
      }
      for (const auto &[name, partition] :
           std::vector<std::pair<std::string, std::vector<int>>>{
               {"metis", {}}, {"wall", wall}, {"strided", strided}})
      {
        CAPTURE(swap_materials, reverse_elements, reverse_interface, name, np);
        auto serial = WallMesh(swap_materials, reverse_elements, reverse_interface);
        mfem::ParMesh mesh(MPI_COMM_WORLD, serial,
                           partition.empty() ? nullptr : partition.data());
        std::int64_t counts[2] = {0, 0};
        CountOutOfFirst(PackLocalTriangles(iodata, mesh).triangles, swap_materials ? 1 : 0,
                        counts);
        Mpi::GlobalSum(2, counts, MPI_COMM_WORLD);
        CHECK(counts[0] == 8);  // each tagged triangle on one rank
        CHECK(counts[1] == 0);
        const auto stage = RunEdgeStage(iodata, mesh, 1.9e-6);
        if (Mpi::Root(MPI_COMM_WORLD))
        {
          CheckWallSides(stage, swap_materials ? 1.0 : -1.0);
        }
      }
    }
  }
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 wall side: on the interface elements Palace's loader adds",
    "[identificationv2][Serial][Parallel]")
{
  // The file holds no element on the plane x = 1/2: mesh::ReadMesh adds them (the default
  // AddInterfaceBoundaryElements), tagged and two-sided, as on a chip; each side decided.
  for (const bool swap_materials : {false, true})
  {
    CAPTURE(swap_materials, Mpi::Size(MPI_COMM_WORLD));
    auto serial = WallMesh(swap_materials, true, false, false);
    REQUIRE(serial.GetNBE() == 48);
    const auto path = temp_dir / "wall.mesh";
    {
      std::ofstream os(path);
      os.precision(17);
      serial.Print(os);
    }
    IoData iodata = WallIoData();
    iodata.model.mesh = path.string();
    iodata.model.clean_unused_elements = false;
    const auto loaded = mesh::ReadMesh(iodata, MPI_COMM_WORLD);
    std::int64_t counts[2] = {0, 0};
    CountOutOfFirst(PackLocalTriangles(iodata, *loaded).triangles, swap_materials ? 1 : 0,
                    counts);
    Mpi::GlobalSum(2, counts, MPI_COMM_WORLD);
    CHECK(counts[0] == 8);
    CHECK(counts[1] == 0);
    const auto stage = RunEdgeStage(iodata, *loaded, 1.9e-6);
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      CheckWallSides(stage, swap_materials ? 1.0 : -1.0);
    }
  }
}
