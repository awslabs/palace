// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <set>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2conductors.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2mesh.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

// THE SHARED METAL FIXTURE (P3b design note 5.5), written by
// test/identificationv2/metal/make_metal_fixture.py.
fs::path FixtureDir(const std::string &name)
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

json ReadJson(const fs::path &path)
{
  std::ifstream in(path);
  REQUIRE(in.good());
  return json::parse(in);
}

// A case's inputs as the stage reads them: the domain attributes of its materials, its
// boundaries and L0, as configured (not nondimensionalized).
void ReadCaseInputs(const json &config, IoData &iodata)
{
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    iodata.domains.materials.emplace_back().attributes =
        material["Attributes"].get<std::vector<int>>();
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
}

// A kept triangle's centroid key, as the generator writes it: round(c / 1e-9) per axis.
std::vector<long long> Key(const EdgeClassification &ec, std::size_t t)
{
  const auto &v = ec.triangle[t];
  std::vector<long long> key(3);
  for (int a = 0; a < 3; a++)
  {
    key[a] =
        std::llround((ec.node[v[0]][a] + ec.node[v[1]][a] + ec.node[v[2]][a]) / 3.0 / 1e-9);
  }
  return key;
}

// THE ONE TABLE's row of each attribute against the case's hand class (note 5.1; P3B-R26).
void CheckMaterials(const std::map<int, BoundaryMaterial> &materials, const json &expected)
{
  for (const auto &[attribute, row] : expected["materials"].items())
  {
    INFO("attribute " << attribute);
    const auto it = materials.find(std::stoi(attribute));
    const std::string word = row["class"];
    const auto material = (word == "METAL")     ? kMaterialMetal
                          : (word == "REFUSED") ? kMaterialRefused
                                                : kMaterialNone;
    CHECK((it == materials.end() ? kMaterialNone : it->second.material) == material);
    if (it != materials.end() && material != kMaterialNone)
    {
      CHECK(it->second.word == row["word"].get<std::string>());
      CHECK(it->second.law == (row["law"] == "LS_SHEET" ? kLawLsSheet : kLawPec));
      CHECK(it->second.ls == row["ls"].get<double>());
    }
  }
}

// BuildDeviceMetal's answer AS A PARTITION (note 5.5): every metal triangle in the expected
// piece of its id (ids in name order) and no other, the names and the exterior faces.
void CheckPieces(const EdgeClassification &ec, const DeviceMetal &metal,
                 const json &expected)
{
  const DeviceConductors &c = metal.conductors;
  REQUIRE(c.n_conductors == expected["n_conductors"].get<std::int32_t>());
  REQUIRE(c.conductor_of_triangle.size() == ec.triangle.size());
  std::map<std::vector<long long>, std::int32_t> conductor_of_key;
  std::set<std::vector<long long>> exterior;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    CHECK((metal.metal_kind[t] || c.conductor_of_triangle[t] == kConductorNone));
    if (metal.metal_kind[t])
    {
      CHECK(conductor_of_key.emplace(Key(ec, t), c.conductor_of_triangle[t]).second);
    }
    if (metal.exterior[t])
    {
      exterior.insert(Key(ec, t));
    }
  }
  CHECK(conductor_of_key.size() == expected["metal_triangles"].get<std::size_t>());
  CHECK(exterior == expected["exterior"].get<std::set<std::vector<long long>>>());
  for (std::int32_t id = 0; id < c.n_conductors; id++)
  {
    INFO("conductor " << id);
    for (const auto &key : expected["pieces"][id])
    {
      const auto it = conductor_of_key.find(key.get<std::vector<long long>>());
      CHECK((it != conductor_of_key.end() && it->second == id));
    }
    CHECK(c.name[id] == expected["names"][id].get<std::array<double, 3>>());
  }
}

// The counts the stage prints: TWO-PIECES nodes, JOINED, ALONE, the junction (note 5.2),
// and the per-sub-edge and per-chain-piece conductors (12.4).
void CheckCounts(const EdgeStageResult &stage, const DeviceMetal &metal,
                 const json &expected)
{
  const EdgeClassification &ec = stage.classification;
  const DeviceConductors &c = metal.conductors;
  std::vector<std::vector<double>> two_pieces;
  for (std::size_t v = 0; v < ec.node.size(); v++)
  {
    if (c.conductor_of_node[v] == kConductorTwoPieces)
    {
      two_pieces.push_back({ec.node[v][0], ec.node[v][1], ec.node[v][2]});
    }
  }
  CHECK(two_pieces == expected["two_pieces_nodes"].get<std::vector<std::vector<double>>>());
  CHECK(metal.two_pieces_nodes == static_cast<std::int64_t>(two_pieces.size()));
  CHECK(metal.joined == expected["joined"].get<std::vector<std::int32_t>>());
  std::vector<std::int32_t> alone;
  for (std::int32_t id = 0; id < c.n_conductors; id++)
  {
    (c.alone[id] != 0) ? alone.push_back(id) : void();
  }
  CHECK(alone == expected["alone"].get<std::vector<std::int32_t>>());
  CHECK(metal.junction_subedges == expected["junction_edges"].get<std::int64_t>());
  CHECK(c.conductor_of_subedge.size() == ec.edge.size());
  std::size_t pieces = 0;
  for (const EdgeChain &chain : stage.chains.chains)
  {
    pieces += chain.piece.size();
  }
  REQUIRE(c.conductor_of_piece.size() == pieces);
  for (const std::int32_t id : c.conductor_of_piece)
  {
    CHECK((id >= kConductorNone && id < c.n_conductors));
  }
}

// One case of the fixture on the product's path: the one table, P1's edge stage on the
// case's mesh (one process), BuildDeviceMetal with the block's bounding box.
void CheckCase(const std::string &name)
{
  INFO("case " << name);
  const json config = ReadJson(FixtureDir(name) / "config.json");
  const json expected = ReadJson(FixtureDir(name) / "expected.json");
  IoData iodata(Units(1.0, 1.0));
  ReadCaseInputs(config, iodata);
  const auto materials = ReadBoundaryMaterials(iodata);
  CheckMaterials(materials, expected);
  mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const auto stage = RunEdgeStage(iodata, mesh, 0.1);
  const auto &n = expected["block"];
  const std::array<double, 6> box = {0.0, n[0].get<double>(), 0.0, n[1].get<double>(),
                                     0.0, n[2].get<double>()};
  if (!expected["refusal"].is_null())
  {
    for (const auto &words : expected["refusal"]["contains"])
    {
      CHECK_THROWS_WITH(
          BuildDeviceMetal(stage.classification, stage.chains, materials, box),
          Catch::Matchers::ContainsSubstring(words.get<std::string>()));
    }
    return;
  }
  const auto metal = BuildDeviceMetal(stage.classification, stage.chains, materials, box);
  CheckPieces(stage.classification, metal, expected);
  CheckCounts(stage, metal, expected);
  const json &note = expected["note"];
  for (const auto &[attribute, m] : materials)
  {
    INFO("attribute " << attribute);
    if (note.is_null() || note["attribute"].get<int>() != attribute)
    {
      CHECK(m.note.empty());
      continue;
    }
    for (const auto &words : note["contains"])
    {
      CHECK_THAT(m.note, Catch::Matchers::ContainsSubstring(words.get<std::string>()));
    }
  }
}

// Raw native-endian arrays for the lane's reader (numpy.fromfile), one file each.
template <typename T>
void WriteRaw(const fs::path &path, const std::vector<T> &v)
{
  std::ofstream os(path, std::ios::binary);
  os.write(reinterpret_cast<const char *>(v.data()),
           static_cast<std::streamsize>(v.size() * sizeof(T)));
  REQUIRE(os.good());
}

// Ruling P3B-R51: per kept triangle (S2's order) its three welded nodes' positions (mesh
// units, its sorted node ids' order) and (attribute, kind bits, metal kind, conductor).
void WriteKeptSet(const fs::path &dir, const EdgeClassification &ec,
                  const DeviceMetal &metal, double scale)
{
  std::vector<double> xyz;
  std::vector<std::int32_t> ints;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    for (const std::int64_t n : ec.triangle[t])
    {
      xyz.insert(xyz.end(),
                 {ec.node[n][0] * scale, ec.node[n][1] * scale, ec.node[n][2] * scale});
    }
    ints.insert(ints.end(),
                {ec.triangle_attribute[t], ec.triangle_kind[t], metal.metal_kind[t],
                 metal.conductors.conductor_of_triangle[t]});
  }
  WriteRaw(dir / "kept_xyz.f64", xyz);
  WriteRaw(dir / "kept_int.i32", ints);
}

// The gathered triangles before P1's merge (EdgeStageResult.gathered, on the root): their
// positions (mesh units) and (attribute, kind bits, the two side materials).
void WriteGathered(const fs::path &dir, const BoundaryTriangles &g, double scale)
{
  std::vector<double> xyz(g.xyz);
  for (double &x : xyz)
  {
    x *= scale;
  }
  std::vector<std::int32_t> ints;
  for (std::size_t t = 0; t < g.kind.size(); t++)
  {
    ints.insert(ints.end(),
                {g.attribute[t], g.kind[t], g.material[2 * t], g.material[2 * t + 1]});
  }
  WriteRaw(dir / "gathered_xyz.f64", xyz);
  WriteRaw(dir / "gathered_int.i32", ints);
}

// Ruling P3B-R51 (3): a cube of 4 x 4 x 4 cells of tetrahedra, material 1 at x < 1/2 and 2
// beyond, an Ls sheet (attribute 7) on the interior plane x = 1/2: the strip 1/4 <= y <=
// 1/2 (8 faces), whose every node is on its free rim, so that Palace's crack pass bisects
// the elements beside its seam edges before it cracks.
mfem::Mesh CrackedSheetMesh()
{
  auto box = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON);
  mfem::Mesh mesh(3, box.GetNV(), box.GetNE(), box.GetNBE() + 8);
  for (int v = 0; v < box.GetNV(); v++)
  {
    mesh.AddVertex(box.GetVertex(v));
  }
  mfem::Array<int> v;
  for (int e = 0; e < box.GetNE(); e++)
  {
    box.GetElementVertices(e, v);
    double x = 0.0;
    for (int i = 0; i < v.Size(); i++)
    {
      x += box.GetVertex(v[i])[0] / v.Size();
    }
    auto *element = box.GetElement(e)->Duplicate(&mesh);
    element->SetAttribute((x < 0.5) ? 1 : 2);
    mesh.AddElement(element);
  }
  for (int be = 0; be < box.GetNBE(); be++)
  {
    mesh.AddBdrElement(box.GetBdrElement(be)->Duplicate(&mesh));
  }
  for (int f = 0; f < box.GetNumFaces(); f++)
  {
    box.GetFaceVertices(f, v);
    bool strip = true;
    for (int i = 0; i < 3; i++)
    {
      const double *p = box.GetVertex(v[i]);
      strip = strip && p[0] == 0.5 && p[1] >= 0.25 && p[1] <= 0.5;
    }
    if (strip)
    {
      mesh.AddBdrTriangle(v[0], v[1], v[2], 7);
    }
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  return mesh;
}

// The kept set's counts: (kept triangles, metal-kind ones, then each conductor's
// triangles).
std::vector<std::int64_t> KeptCounts(const EdgeClassification &ec, const DeviceMetal &metal)
{
  std::vector<std::int64_t> n = {static_cast<std::int64_t>(ec.triangle.size()), 0};
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    n[1] += metal.metal_kind[t];
    const std::int32_t c = metal.conductors.conductor_of_triangle[t];
    if (c >= 0)
    {
      n.resize(std::max<std::size_t>(n.size(), 3 + c), 0);
      n[2 + c]++;
    }
  }
  return n;
}

// The cracked sheet read from `path` through Palace's loader on `comm` (the global crack
// key: the sheet's faces become two boundary elements), on its root: (the gathered
// triangles, the loaded mesh's elements, then KeptCounts).
std::vector<std::int64_t> CrackedSheetCounts(const fs::path &path, MPI_Comm comm)
{
  IoData iodata(Units(1.0, 1.0));
  ReadCaseInputs(json::parse(R"({"Model": {"L0": 1e-6},
    "Domains": {"Materials": [{"Attributes": [1]}, {"Attributes": [2]}]},
    "Boundaries": {"Impedance": [{"Attributes": [7], "Ls": 4.5e-14}]}})"),
                 iodata);
  iodata.model.mesh = path.string();
  iodata.model.clean_unused_elements = false;
  iodata.model.crack_bdr_elements = true;
  const auto mesh = mesh::ReadMesh(iodata, comm);
  const auto stage = RunEdgeStage(iodata, *mesh, 0.1);
  const std::int64_t elements = mesh->GetGlobalNE();
  if (!Mpi::Root(comm))
  {
    return {};
  }
  const EdgeClassification &ec = stage.classification;
  auto n = KeptCounts(
      ec, BuildDeviceMetal(ec, stage.chains, ReadBoundaryMaterials(iodata), NodeBox(ec)));
  n.insert(n.begin(), {static_cast<std::int64_t>(stage.gathered.kind.size()), elements});
  return n;
}

}  // namespace

TEST_CASE("IdentificationV2 conductors: the shared metal fixture M1-M16",
          "[identificationv2][Serial]")
{
  for (const char *name :
       {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
        "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
        "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
  {
    CheckCase(name);
  }
}

TEST_CASE("IdentificationV2 conductors: a metal sheet's Ls in SI, H / square",
          "[identificationv2][Serial]")
{
  // P3B-R26: MetalSheetLs returns the configured Ls whether or not the inputs are
  // nondimensionalized, and reads an Impedance only (M12s: a Superconductor's Ls is not).
  for (const char *name : {"M11", "M13", "M12s"})
  {
    INFO("case " << name);
    const json config = ReadJson(FixtureDir(name) / "config.json");
    const double ls = ReadJson(FixtureDir(name) / "expected.json")["materials"]["10"]["ls"];
    IoData raw(Units(1.0, 1.0)), scaled(Units(1.0, 1.0));
    ReadCaseInputs(config, raw);
    ReadCaseInputs(config, scaled);
    scaled.model.Lc = 250.0;  // in L0: a scale that changes every scaled value
    std::unique_ptr<mfem::Mesh> no_mesh;
    scaled.NondimensionalizeInputs(no_mesh);
    CHECK((scaled.boundaries.impedance.empty() || scaled.boundaries.impedance[0].Ls != ls));
    CHECK(MetalSheetLs(raw, 10) == ls);
    CHECK(MetalSheetLs(scaled, 10) == ls);
    CHECK(MetalSheetLs(scaled, 11) == 0.0);
    const auto a = ReadBoundaryMaterials(raw), b = ReadBoundaryMaterials(scaled);
    CHECK(a.at(10).ls == ls);
    CHECK(b.at(10).ls == ls);
    CHECK(a.at(10).note == b.at(10).note);
    CHECK(a.at(10).refusal == b.at(10).refusal);
  }
}

TEST_CASE("IdentificationV2 conductors: a metal face 1e-6 off a box plane is not exterior",
          "[identificationv2][Serial]")
{
  // K26 (note 5.1 (iv)): a metal face is EXTERIOR only within 1e-9 max(1, the axis's
  // extent) of a box plane (the code review's MAJOR-2). M3's exterior faces on the block's
  // box; the box moved out by 1e-12 on every side: the same faces; by 1e-6: none.
  const json config = ReadJson(FixtureDir("M3") / "config.json");
  const json expected = ReadJson(FixtureDir("M3") / "expected.json");
  IoData iodata(Units(1.0, 1.0));
  ReadCaseInputs(config, iodata);
  const auto materials = ReadBoundaryMaterials(iodata);
  mfem::Mesh serial((FixtureDir("M3") / "mesh.msh2").string());
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const auto stage = RunEdgeStage(iodata, mesh, 0.1);
  const auto &n = expected["block"];
  const auto exterior = [&](double off)
  {
    const std::array<double, 6> box = {-off, n[0].get<double>() + off,
                                       -off, n[1].get<double>() + off,
                                       -off, n[2].get<double>() + off};
    const auto metal = BuildDeviceMetal(stage.classification, stage.chains, materials, box);
    return std::count(metal.exterior.begin(), metal.exterior.end(), 1);
  };
  const auto faces = static_cast<std::ptrdiff_t>(expected["exterior"].size());
  REQUIRE(faces == 18);
  CHECK(exterior(0.0) == faces);
  CHECK(exterior(1e-12) == faces);
  CHECK(exterior(1e-6) == 0);
}

TEST_CASE("IdentificationV2 conductors: a chip's kept set read lane-side (ruling P3B-R51)",
          "[identificationv2][Parallel]")
{
  // The lane's check of a cracked chip: the run's own configuration read as Palace reads it
  // (its mesh cracked by mesh::ReadMesh), P1's edge stage, BuildDeviceMetal on the root;
  // the kept and the gathered triangles written to PALACE_IDV2_P3B_KEPT_DIR.
  const char *config = std::getenv("PALACE_IDV2_P3B_CHIP_CONFIG");
  const char *dir = std::getenv("PALACE_IDV2_P3B_KEPT_DIR");
  if (!config || !dir)
  {
    SKIP("Set PALACE_IDV2_P3B_CHIP_CONFIG (a run's configuration) and "
         "PALACE_IDV2_P3B_KEPT_DIR (an output directory) to run it");
  }
  IoData iodata(config, false);
  const auto mesh = mesh::ReadMesh(iodata, MPI_COMM_WORLD);
  const double R = PassRadiusOf(iodata, {}).R;
  const auto stage = RunEdgeStage(iodata, *mesh, R);
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    const EdgeClassification &ec = stage.classification;
    const auto metal =
        BuildDeviceMetal(ec, stage.chains, ReadBoundaryMaterials(iodata), NodeBox(ec));
    const double scale = iodata.units.GetMeshLengthRelativeScale();
    WriteKeptSet(dir, ec, metal, scale);
    WriteGathered(dir, stage.gathered, scale);
    CHECK(metal.metal_kind.size() == ec.triangle.size());
  }
}

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 conductors: a cracked Ls sheet's kept set is the same "
                 "on any partition",
                 "[identificationv2][Serial][Parallel]")
{
  // Ruling P3B-R51 (3): the kept triangles and each conductor's triangles of a sheet
  // cracked by Palace's loader across the partition, against the same file read on the root
  // alone.
  auto serial = CrackedSheetMesh();
  const auto path = temp_dir / "sheet.mesh";
  {
    std::ofstream os(path);
    os.precision(17);
    serial.Print(os);
  }
  const auto parallel = CrackedSheetCounts(path, MPI_COMM_WORLD);
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    const auto alone = CrackedSheetCounts(path, MPI_COMM_SELF);
    CAPTURE(Mpi::Size(MPI_COMM_WORLD), parallel, alone);
    // All but the gathered count, which holds the untagged faces other ranks send and the
    // root drops (it depends on the partition by design: identificationv2mesh.hpp).
    REQUIRE(parallel.size() >= 5);
    REQUIRE(alone.size() == parallel.size());
    CHECK(std::equal(parallel.begin() + 1, parallel.end(), alone.begin() + 1));
    // The loader bisected beside the strip's seam edges (the second chip's case): more
    // elements than the file's 384 and more metal triangles than the file's 8 faces.
    CHECK(parallel[1] > serial.GetNE());
    CHECK(parallel[3] > 8);
    WARN("P3B-R51 cracked sheet at "
         << Mpi::Size(MPI_COMM_WORLD) << " ranks: gathered " << parallel[0] << ", elements "
         << parallel[1] << ", kept " << parallel[2] << ", metal kind " << parallel[3]
         << ", conductors " << parallel.size() - 4);
  }
}

TEST_CASE("IdentificationV2 conductors: a conductor at two prescribed potentials is named, "
          "by every attribute its triangles and their merged copies hold (WR-R66 (4))",
          "[identificationv2][Serial]")
{
  // Seven kept triangles of four conductors: 0 a terminal pad with one piece of a ground
  // attribute (the first chip's 27 mixed conductors); 1 Terminal 2 on two attributes and an
  // attribute no potential lists (an Ls sheet's, 15); 2 a ground triangle whose MERGED copy
  // carries Terminal 1; 3 the pads of two terminals. Triangle 5 is not metal.
  DeviceConductors dc;
  dc.n_conductors = 4;
  dc.conductor_of_triangle = {0, 0, 1, 1, 2, kConductorNone, 3, 1};
  EdgeClassification ec;
  ec.triangle_attribute = {11, 1, 12, 13, 1, 99, 14, 15};
  ec.merged_attribute_offsets = {0, 0, 0, 0, 0, 1, 1, 2, 2};
  ec.merged_attributes = {11, 12};
  const auto held = ConductorAttributesOf(dc, ec);
  REQUIRE(held.size() == 4);
  CHECK(held[0] == std::vector<int>{1, 11});
  CHECK(held[1] == std::vector<int>{12, 13, 15});
  CHECK(held[2] == std::vector<int>{1, 11});
  CHECK(held[3] == std::vector<int>{12, 14});
  config::BoundaryData b;
  b.pec.attributes = {1};
  b.terminal[1].attributes = {11};
  b.terminal[2].attributes = {12, 13};
  b.terminal[3].attributes = {14};
  const auto two = TwoPotentialConductorsOf(held, PrescribedPotentialWords(b));
  REQUIRE(two.size() == 3);
  CHECK(two[0].conductor == 0);
  CHECK(two[0].potentials == std::vector<std::string>{"PEC / Ground", "Terminal 1"});
  CHECK(two[1].conductor == 2);
  CHECK(two[1].potentials == std::vector<std::string>{"PEC / Ground", "Terminal 1"});
  CHECK(two[2].conductor == 3);
  CHECK(two[2].potentials == std::vector<std::string>{"Terminal 2", "Terminal 3"});
  // An attribute listed under two words is two potentials by itself; a prescribed
  // potential's 1-V terminal attributes are a word of their own.
  b.terminal[4].attributes = {13};
  b.prescribed_potential[1].attributes = {99};
  b.prescribed_potential[1].terminal_attributes = {15};
  const auto words = PrescribedPotentialWords(b);
  CHECK(words.at(13) == std::vector<std::string>{"Terminal 2", "Terminal 4"});
  CHECK(words.at(15) == std::vector<std::string>{"PrescribedPotential 1 terminal"});
  const auto more = TwoPotentialConductorsOf(held, words);
  REQUIRE(more.size() == 4);
  CHECK(more[1].potentials == std::vector<std::string>{"PrescribedPotential 1 terminal",
                                                       "Terminal 2", "Terminal 4"});
  // The corrected input's form (every conductor one potential): nothing named.
  const std::vector<std::vector<int>> corrected = {{1, 137}, {12, 13}, {1}, {14, 136}};
  config::BoundaryData c;
  c.pec.attributes = {1, 137};
  c.terminal[2].attributes = {12, 13};
  c.terminal[3].attributes = {14, 136};
  CHECK(TwoPotentialConductorsOf(corrected, PrescribedPotentialWords(c)).empty());
  CHECK(TwoPotentialConductorsOf({}, PrescribedPotentialWords(c)).empty());
}
