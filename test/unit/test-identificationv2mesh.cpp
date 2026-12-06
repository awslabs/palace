// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <utility>
#include <vector>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fixtures.hpp"
#include "models/identificationv2mesh.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"

// Identification v2, package P1: the mesh side of the edge stage (the packer, X, the gather
// and the root assembly) on small volume meshes, at every rank count of the case and under
// several partitions (design note 3.1-3.6; the review's MAJOR-2).

using namespace palace;
using namespace palace::identv2;

namespace
{

// The unit cube in 4 x 4 x 4 cells of tetrahedra, material 1 below z = 1/2 and 2 above;
// on the plane z = 1/2 a PEC sheet (boundary attribute 10) over 1/2 < x < 1,
// 1/4 < y < 3/4 (8 triangles) beside a lumped port (attribute 11) over 1/4 < x < 1/2
// (4 triangles); the rest of the plane holds no boundary element (20 untagged faces). The
// box's sides keep attributes 1 to 6 (192 triangles). The sheet's edge on the side x = 1
// is C, its three others S (the port leaves no class: decision 2493). `offset` moves every
// vertex by (1, 1, 1) x offset; `renumbered` writes the same mesh in another numbering.
mfem::Mesh SheetMesh(double offset = 0.0, bool renumbered = false)
{
  auto box = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON);
  auto Centroid = [&box](const mfem::Array<int> &v)
  {
    std::array<double, 3> c{};
    for (int i = 0; i < v.Size(); i++)
    {
      for (int d = 0; d < 3; d++)
      {
        c[d] += box.GetVertex(v[i])[d] / v.Size();
      }
    }
    return c;
  };
  std::vector<std::pair<std::array<int, 3>, int>> plane;
  mfem::Array<int> v;
  for (int f = 0; f < box.GetNumFaces(); f++)
  {
    box.GetFaceVertices(f, v);
    const auto c = Centroid(v);
    const int attribute = (std::abs(c[2] - 0.5) > 1e-12 || c[1] < 0.25 || c[1] > 0.75)
                              ? 0
                              : ((c[0] > 0.5) ? 10 : ((c[0] > 0.25) ? 11 : 0));
    if (attribute)
    {
      plane.push_back({{v[0], v[1], v[2]}, attribute});
    }
  }
  mfem::Mesh mesh(3, box.GetNV(), box.GetNE(), box.GetNBE() + int(plane.size()));
  // Renumbered: vertices, elements and boundary elements in reversed order, each boundary
  // triangle's corners rotated once (its orientation kept).
  const auto Old = [&](int i, int n) { return renumbered ? n - 1 - i : i; };
  const auto Remap = [&](mfem::Element *element)
  {
    int *w = element->GetVertices(), n = element->GetNVertices();
    std::vector<int> r(w, w + n);
    for (int k = 0; k < n; k++)
    {
      w[k] = Old(r[(renumbered && n == 3) ? (k + 1) % 3 : k], box.GetNV());
    }
    return element;
  };
  for (int i = 0; i < box.GetNV(); i++)
  {
    const double *x = box.GetVertex(Old(i, box.GetNV()));
    mesh.AddVertex(x[0] + offset, x[1] + offset, x[2] + offset);
  }
  for (int i = 0; i < box.GetNE(); i++)
  {
    const int e = Old(i, box.GetNE());
    box.GetElementVertices(e, v);
    mfem::Element *element = Remap(box.GetElement(e)->Duplicate(&mesh));
    element->SetAttribute((Centroid(v)[2] < 0.5) ? 1 : 2);
    mesh.AddElement(element);
  }
  for (int i = 0; i < box.GetNBE(); i++)
  {
    mesh.AddBdrElement(Remap(box.GetBdrElement(Old(i, box.GetNBE()))->Duplicate(&mesh)));
  }
  for (int i = 0; i < int(plane.size()); i++)
  {
    const auto &[corners, attribute] = plane[Old(i, int(plane.size()))];
    mfem::Element *element = new mfem::Triangle(corners.data(), attribute);
    mesh.AddBdrElement(Remap(element));
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, true);
  return mesh;
}

// The configuration of SheetMesh: two materials, the sheet PEC, the port a lumped port.
void ConfigureSheet(IoData &iodata)
{
  iodata.domains.materials.resize(2);
  iodata.domains.materials[0].attributes = {1};
  iodata.domains.materials[1].attributes = {2};
  iodata.boundaries.pec.attributes = {10};
  iodata.boundaries.lumpedport[1].elements.resize(1);
  iodata.boundaries.lumpedport[1].elements[0].attributes = {11};
}

// The array core's output, compared bit for bit (positions and n_metal by their bytes).
void CheckSameClassification(const EdgeClassification &a, const EdgeClassification &b)
{
  // No REQUIRE: a failure on the root alone must not make it skip the collectives that
  // follow in the case.
  CHECK((a.node.size() == b.node.size() &&
         std::memcmp(a.node.data(), b.node.data(), a.node.size() * sizeof(Point3)) == 0));
  CHECK(a.edge == b.edge);
  CHECK(a.edge_class == b.edge_class);
  CHECK(a.edge_m == b.edge_m);
  CHECK(a.metal_attribute == b.metal_attribute);
  CHECK((a.n_metal.size() == b.n_metal.size() &&
         std::memcmp(a.n_metal.data(), b.n_metal.data(),
                     a.n_metal.size() * sizeof(Point3)) == 0));
  CHECK(a.diel_edge == b.diel_edge);
  CHECK(a.diel_class == b.diel_class);
  CHECK(a.diel_m == b.diel_m);
}

// The files of a stage's dump but stage.json, which holds what depends on the partition.
std::map<std::string, std::string> PartitionFreeDump(const EdgeStageResult &stage)
{
  auto files = EdgeStageDumpFiles(stage, 1.0, 1, 0.0);
  CHECK(files.erase("stage.json") == 1);
  return files;
}

}  // namespace

TEST_CASE("IdentificationV2 packer reads kinds, materials and untagged faces",
          "[identificationv2][Serial]")
{
  auto serial = SheetMesh();
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  IoData iodata(Units(1.0, 1.0));
  ConfigureSheet(iodata);
  auto Count = [](const BoundaryTriangles &t, std::uint8_t kind, std::array<int, 2> m)
  {
    int n = 0;
    for (std::size_t i = 0; i < t.kind.size(); i++)
    {
      const std::array<int, 2> s = {t.material[2 * i], t.material[2 * i + 1]};
      n += (t.kind[i] == kind && (s == m || s == std::array<int, 2>{m[1], m[0]}));
    }
    return n;
  };
  const auto pack = PackLocalTriangles(iodata, mesh);
  const auto &t = pack.triangles;
  REQUIRE(t.kind.size() == 224);
  CHECK(t.xyz.size() == 9 * 224);
  CHECK(Count(t, kKindMetal, {0, 1}) == 8);
  CHECK(Count(t, 0, {0, 1}) == 4);  // the port: no kind bit (decision 2493)
  CHECK(Count(t, kKindUntagged, {0, 1}) == 20);
  CHECK(Count(t, kKindTruncation, {0, -1}) + Count(t, kKindTruncation, {1, -1}) == 192);
  CHECK(pack.quadrilateral_boundary + pack.quadrilateral_other == 0);

  // A face of an attribute Palace cracked is one-sided but no truncation (the reference
  // reads the uncracked file; the review's MINOR-3): here the side z = 0 (attribute 1).
  iodata.boundaries.cracked_attributes = {1};
  const auto cracked = PackLocalTriangles(iodata, mesh).triangles;
  CHECK(Count(cracked, kKindTruncation, {0, -1}) +
            Count(cracked, kKindTruncation, {1, -1}) ==
        160);
  CHECK(Count(cracked, 0, {0, -1}) == 32);

  // Quadrilateral faces are counted, never sent: a cube of 8 hexahedra has 24 boundary
  // quadrilaterals (truncation) and 12 interior ones (one material: not counted).
  auto hexes = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
  mfem::ParMesh hex_mesh(MPI_COMM_SELF, hexes);
  IoData hex_iodata(Units(1.0, 1.0));
  hex_iodata.domains.materials.resize(1);
  hex_iodata.domains.materials[0].attributes = {1};
  const auto quads = PackLocalTriangles(hex_iodata, hex_mesh);
  CHECK(quads.triangles.kind.empty());
  CHECK(quads.quadrilateral_boundary == 24);
  CHECK(quads.quadrilateral_other == 0);
}

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 load line: the file's coordinate digits and its quantum",
                 "[identificationv2][Serial]")
{
  // T9 (a), (b): a cube at 5000 + x / 3 written at 12 and at 17 significant digits (its
  // values then need 16) and read
  // by mesh::Load, which keeps the digits as parsed (before x / Lc). The 12-digit file has
  // a 1e-8 lattice at 5,000, above the filter's tolerance there: the line fires; the
  // full-precision file does not. Zeros carry no digits.
  auto cube = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON);
  CHECK(mesh::CoordinateDigits(cube) == std::pair<int, double>{1, 1.0});
  for (int v = 0; v < cube.GetNV(); v++)
  {
    for (int d = 0; d < 3; d++)
    {
      cube.GetVertex(v)[d] = 5000.0 + cube.GetVertex(v)[d] / 3.0;
    }
  }
  auto Load = [&](int precision)
  {
    const auto path = temp_dir / ("cube-" + std::to_string(precision) + ".mesh");
    {
      std::ofstream os(path);
      os.precision(precision);
      cube.Print(os);
    }
    IoData iodata(Units(1.0, 1.0));
    iodata.model.mesh = path.string();
    iodata.model.clean_unused_elements = false;
    mesh::Load(iodata, MPI_COMM_WORLD);
    return std::pair<int, double>{iodata.mesh_file_digits, iodata.mesh_file_max_abs};
  };
  const auto [d12, v12] = Load(12);
  const auto [d17, v17] = Load(17);
  CHECK(d12 == 12);
  CHECK(d17 == 16);
  CHECK((v12 > 5000.33 && v12 < 5000.34 && v17 == 5000.0 + 1.0 / 3.0));
  const double tol = FilterTolerance(v17, 1.9e-6);
  CHECK_THAT(CoordinateQuantumLine(d12, v12, tol),
             Catch::Matchers::StartsWith("IDENTIFICATION v2: re-mesh reproducibility not "
                                         "guaranteed for this file (coordinate quantum "
                                         "1.000e-08 > filter tolerance"));
  CHECK_THAT(
      CoordinateQuantumLine(d17, v17, tol),
      Catch::Matchers::StartsWith("IDENTIFICATION v2: coordinate quantum 1.000e-12 <="));
  CHECK(CoordinateQuantumLine(0, 0.0, tol).find("quantum 0.000e+00 <=") !=
        std::string::npos);
}

TEST_CASE("IdentificationV2 edge stage is the same at every rank count and partition",
          "[identificationv2][Serial][Parallel]")
{
  IoData iodata(Units(1.0, 1.0));
  ConfigureSheet(iodata);
  const double R = 1.9e-6;
  // The reference: the whole mesh on one process.
  auto whole_serial = SheetMesh();
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunEdgeStage(iodata, whole, R);
  std::array<int, 9> by_class{};
  for (const auto k : reference.classification.edge_class)
  {
    by_class[k]++;
  }
  CHECK(by_class[kClassC] == 2);
  CHECK(by_class[kClassP] == 0);
  CHECK(by_class[kClassS] == 6);
  CHECK(by_class[kClassW] + by_class[kClassUndecided] == 0);
  CHECK(reference.triangles == 224);
  CHECK(reference.gathered_bytes == 224 * 88);
  CHECK(reference.classification.untagged_dropped == 0);
  CHECK(reference.X == 1.0);
  // The perimeter table's lengths (design note 6): S 3 x 1/2, P 0 (no port), C 1/2; metal
  // = S + P + C.
  const PerimeterLengths lengths = EdgeLengths(reference.classification);
  CHECK((lengths.s == 1.5 && lengths.p == 0.0 && lengths.c == 0.5 && lengths.gamma == 1.5));
  CHECK((lengths.metal == 2.0 && lengths.unclassified == 0.0));
  CHECK(lengths.w + lengths.undecided + lengths.diel + lengths.diel_undecided == 0.0);

  // The dump (design note 7; T6 (a)): 22 arrays and two tables whose bytes every partition
  // and numbering below must give again.
  const auto reference_dump = PartitionFreeDump(reference);
  CHECK(reference_dump.size() == 24);
  // The partitions: METIS's; a rank wall on the sheet's plane (z < 1/2 on rank 0, the rest
  // on rank 1, any other rank empty); every element on its own stride; an empty root.
  const int np = Mpi::Size(MPI_COMM_WORLD);
  std::vector<int> wall, strided, empty_root;
  mfem::Array<int> v;
  for (int e = 0; e < whole_serial.GetNE(); e++)
  {
    whole_serial.GetElementVertices(e, v);
    double z = 0.0;
    for (int i = 0; i < v.Size(); i++)
    {
      z += whole_serial.GetVertex(v[i])[2] / v.Size();
    }
    wall.push_back((z < 0.5) ? 0 : 1 % np);
    strided.push_back(e % np);
    empty_root.push_back((np > 1) ? 1 + e % (np - 1) : 0);
  }
  for (const auto &[name, partition] :
       std::vector<std::pair<std::string, std::vector<int>>>{
           {"metis", {}}, {"wall", wall}, {"strided", strided}, {"empty root", empty_root}})
  {
    CAPTURE(name, np);
    auto serial = SheetMesh();
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial,
                       partition.empty() ? nullptr : partition.data());
    const auto stage = RunEdgeStage(iodata, mesh, R);
    CHECK(stage.X == 1.0);
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      CheckSameClassification(stage.classification, reference.classification);
      CHECK(PartitionFreeDump(stage) == reference_dump);
    }
    else
    {
      CHECK(stage.classification.node.empty());
    }
    if (np == 2 && name == "wall")
    {
      // THE REVIEW'S MAJOR-2: the rank across the wall sends an untagged copy of each of
      // the 12 sheet and port faces, both ranks send the 20 untagged faces of the plane;
      // the root drops the 12 copies against the gathered boundary triangles.
      CHECK(stage.triangles == 192 + 12 + 12 + 2 * 20);
      CHECK((!Mpi::Root(MPI_COMM_WORLD) || stage.classification.untagged_dropped == 12));
    }
  }
  // The same mesh renumbered (vertices, elements and faces reversed, corners rotated), in
  // METIS's partition of that numbering: the same classification and the same dump.
  auto renumbered_serial = SheetMesh(0.0, true);
  CHECK((renumbered_serial.GetVertex(0)[0] == 1.0 && whole_serial.GetVertex(0)[0] == 0.0));
  mfem::ParMesh renumbered(MPI_COMM_WORLD, renumbered_serial);
  const auto stage = RunEdgeStage(iodata, renumbered, R);
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    CheckSameClassification(stage.classification, reference.classification);
    CHECK(PartitionFreeDump(stage) == reference_dump);
  }
}

TEST_CASE("IdentificationV2 edge stage on refined meshes keeps the same kept chains",
          "[identificationv2][Serial][Parallel]")
{
  // T8's claim at P1 level, IN MEMORY: the stage is called on the refined ParMesh itself
  // (ruling P0-R5: an adaptive run passes the seam once, so no run reaches this). On a
  // linear mesh refinement adds nodes on chords only: the kept positions of every chain are
  // the same, uniformly refined and nonconformingly refined (hanging nodes on the sheet).
  IoData iodata(Units(1.0, 1.0));
  ConfigureSheet(iodata);
  auto Kept = [](const EdgeStageResult &s)
  {
    std::vector<std::vector<Point3>> kept;
    for (const auto &ch : s.chains.chains)
    {
      kept.emplace_back();
      for (const auto k : ch.kept)
      {
        kept.back().push_back(s.classification.node[ch.node[k]]);
      }
    }
    return kept;
  };
  auto serial = SheetMesh();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const auto before = RunEdgeStage(iodata, mesh, 1.9e-6);
  mesh.UniformRefinement();
  const auto uniform = RunEdgeStage(iodata, mesh, 1.9e-6);
  auto nc_serial = SheetMesh();
  nc_serial.EnsureNCMesh(true);
  mfem::ParMesh nc_mesh(MPI_COMM_WORLD, nc_serial);
  mfem::Array<int> marked;
  for (int e = 0; e < nc_mesh.GetNE(); e++)
  {
    mfem::Vector c;
    nc_mesh.GetElementCenter(e, c);
    if (c(0) > 0.6)
    {
      marked.Append(e);
    }
  }
  nc_mesh.GeneralRefinement(marked, 1);
  const auto nonconforming = RunEdgeStage(iodata, nc_mesh, 1.9e-6);
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    REQUIRE(before.chains.chains.size() == 1);
    CHECK(Kept(before).front().size() == 4);
    CHECK(Kept(uniform) == Kept(before));
    CHECK(Kept(nonconforming) == Kept(before));
    CHECK(uniform.chains.raw_nodes > before.chains.raw_nodes);
    CHECK(nonconforming.chains.raw_nodes > before.chains.raw_nodes);
  }
}

TEST_CASE("IdentificationV2 named stops of version 2",
          "[identificationv2][Serial][Parallel]")
{
  using Catch::Matchers::ContainsSubstring;
  // P1-R7: quadrilateral truncation faces (a cube of hexahedra): refused by name on every
  // process, after the global count.
  auto hexes = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
  mfem::ParMesh hex_mesh(MPI_COMM_WORLD, hexes);
  IoData hex_iodata(Units(1.0, 1.0));
  hex_iodata.domains.materials.resize(1);
  hex_iodata.domains.materials[0].attributes = {1};
  CHECK_THROWS_WITH(RunEdgeStage(hex_iodata, hex_mesh, 1.9e-6),
                    ContainsSubstring("IDENTIFICATION v2 REFUSED (ruling P1-R7)"));
  // P1-R15 (the code review's MINOR-6): a periodic tetrahedral cube (periodic in x: its
  // nodes a discontinuous space) is refused by name on every process, after the global OR.
  auto tets = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON);
  mfem::Vector shift(3);
  shift = 0.0;
  shift(0) = 1.0;
  auto periodic = mfem::Mesh::MakePeriodic(tets, tets.CreatePeriodicVertexMapping({shift}));
  mfem::ParMesh periodic_mesh(MPI_COMM_WORLD, periodic);
  CHECK_THROWS_WITH(RunEdgeStage(hex_iodata, periodic_mesh, 1.9e-6),
                    ContainsSubstring("IDENTIFICATION v2 REFUSED (ruling P1-R15)"));
  CHECK_NOTHROW(StopOnPeriodicMesh(false));
  // P1-R8: a crack displacement bound at a quarter of tol_G1 stops; below it the stage
  // runs.
  IoData iodata(Units(1.0, 1.0));
  ConfigureSheet(iodata);
  auto serial = SheetMesh();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const double tol = FilterTolerance(1.0, 1.9e-6);
  iodata.crack_displacement = Mpi::Root(MPI_COMM_WORLD) ? 0.25 * tol : 0.0;
  CHECK_THROWS_WITH(RunEdgeStage(iodata, mesh, 1.9e-6),
                    ContainsSubstring("IDENTIFICATION v2 STOP (ruling P1-R8)"));
  iodata.crack_displacement = Mpi::Root(MPI_COMM_WORLD) ? 0.24 * tol : 0.0;
  CHECK_NOTHROW(RunEdgeStage(iodata, mesh, 1.9e-6));
  // P1-R1: a welded mesh has no metal-side flip (design note 2.3), so the stop is shown on
  // its function; the stage calls it with the root's count on every process.
  CHECK_THROWS_WITH(StopOnMetalSideNodes(1),
                    ContainsSubstring("IDENTIFICATION v2 STOP (ruling P1-R1)"));
  CHECK_NOTHROW(StopOnMetalSideNodes(0));
  CHECK_NOTHROW(StopOnQuadrilateralFaces(0));
}

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 a cracked sheet gives the classes of its uncracked file",
                 "[identificationv2][Serial]")
{
  // The review's MINOR-3 through Palace's own load: the sheet (PEC) beside a PMC face where
  // the port was (an interior PMC face is cracked by default), the mesh moved to
  // 1000 + x (so the default crack displacement stays below tol_G1 / 4). The cracked PMC
  // faces are one-sided but no truncation: the sheet's side on them stays S, as in the
  // uncracked file; mesh::Load records the displacement bound it applied.
  auto sheet = SheetMesh(1000.0);
  const auto path = temp_dir / "sheet.mesh";
  {
    std::ofstream os(path);
    os.precision(17);
    sheet.Print(os);
  }
  auto Classes = [&](bool crack, double &displacement)
  {
    IoData iodata(Units(1.0, 1.0));
    ConfigureSheet(iodata);
    iodata.boundaries.lumpedport.clear();
    iodata.boundaries.pmc.attributes = {11};
    iodata.model.mesh = path.string();
    iodata.model.clean_unused_elements = false;
    if (!crack)
    {
      iodata.model.crack_bdr_elements = false;  // else the default: interior PMC cracked
    }
    auto loaded = mesh::Load(iodata, MPI_COMM_SELF);
    mfem::ParMesh mesh(MPI_COMM_SELF, *loaded);
    const auto stage = RunEdgeStage(iodata, mesh, 1.9e-6);
    displacement = iodata.crack_displacement;
    CHECK(iodata.boundaries.cracked_attributes.contains(11) == crack);
    std::array<int, 9> n{};
    for (const auto k : stage.classification.edge_class)
    {
      n[k]++;
    }
    return n;
  };
  double cracked_displacement = -1.0, uncracked_displacement = -1.0;
  const auto cracked = Classes(true, cracked_displacement);
  const auto uncracked = Classes(false, uncracked_displacement);
  // Palace refines the elements at a crack (3 new vertices in the PMC strip here), so the
  // NONE and dielectric sub-edges differ; every METAL class is the uncracked file's.
  for (const int k : {kClassS, kClassP, kClassC, kClassW, kClassUndecided, kClassInterior})
  {
    CAPTURE(k);
    CHECK(cracked[k] == uncracked[k]);
  }
  CHECK((cracked[kClassS] == 6 && cracked[kClassC] == 2 && cracked[kClassP] == 0));
  CHECK((cracked_displacement > 0.0 && cracked_displacement < 1.0e-11));
  CHECK(uncracked_displacement == 0.0);
}

// The root's high-water mark is read AFTER the stage (the closing check of package P1,
// MINOR-1; ruling P1-R18). The process peak is first reset to the resident size (Linux: "5"
// to /proc/self/clear_refs, after malloc_trim returns the free heap pages, so the case does
// not depend on the cases before it in the same process); the stage then packs, gathers and
// classifies the 58,560 boundary triangles of a slab, about 10 MB of new pages on the root,
// so the mark read after the stage is above the one read before. Skipped where the reset is
// not available or leaves the mark above the resident size.
TEST_CASE("IdentificationV2 edge stage reads the root's high-water mark after the stage",
          "[identificationv2][Serial][Parallel]")
{
  auto slab =
      mfem::Mesh::MakeCartesian3D(120, 120, 1, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.01);
  mfem::ParMesh mesh(MPI_COMM_WORLD, slab);
  slab.Clear();
  IoData iodata(Units(1.0, 1.0));
  bool reset = false;
#if defined(__linux__) && defined(__GLIBC__)
  malloc_trim(0);
  std::ofstream clear_refs("/proc/self/clear_refs");
  clear_refs << "5";
  clear_refs.close();
  reset = !clear_refs.fail() && memory_reporting::GetPeakMemory() <=
                                    memory_reporting::GetCurrentMemory() + (1L << 20);
#endif
  const auto stage = RunEdgeStage(iodata, mesh, 1.9e-6);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  if (!reset)
  {
    SKIP("The process high-water mark cannot be reset here (Linux with glibc only)");
  }
  CHECK(stage.triangles == 58560);
  CHECK(stage.root_high_water_before > 0);
  CHECK(stage.root_high_water_after > stage.root_high_water_before);
  CHECK(stage.root_high_water_after <= memory_reporting::GetPeakMemory());
}
