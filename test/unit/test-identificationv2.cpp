// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P0: its one developer switch ("IdentificationV2") and its test
// bridge (palace/utils/npyarray.hpp). No identification code exists yet: with the switch on
// the seam prints one line and nothing else runs.

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <unistd.h>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "embedded_schema.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/laplaceoperator.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "surfaceresponse-fixtures.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/npyarray.hpp"

using json = nlohmann::json;
using namespace palace;
namespace fs = std::filesystem;

namespace
{

using Block = config::ElectrostaticSolverData::ResponseCorrectionBlock;
using Request = config::ElectrostaticSolverData::ResponseCorrectionData;

// A response-correction block of the v1 default path, with `keys` added.
json Correction(const json &keys = json::object())
{
  json correction = {{"Library", "fabrication-process.json"}, {"TargetInterfaces", {1}}};
  correction.update(keys);
  return correction;
}

// The parsed block, read as the electrostatic or the Maxwell block.
Request Parse(const json &correction, Block block)
{
  const config::ElectrostaticSolverData parsed(json{{"ResponseCorrection", correction}},
                                               block);
  REQUIRE(parsed.response_correction);
  return *parsed.response_correction;
}

// The seam's mesh for the switch's own cases: a unit cube of 6 tetrahedra (12 boundary
// triangles), no metal, on every process of the case.
std::unique_ptr<mfem::ParMesh> SwitchCaseMesh()
{
  auto serial = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON);
  return std::make_unique<mfem::ParMesh>(MPI_COMM_WORLD, serial);
}

// The text a callable writes to the process's standard output
// (test-conductorconsistency.cpp).
template <typename F>
std::string CaptureStdout(const fs::path &file, F &&run)
{
  std::fflush(stdout);
  const int saved = dup(fileno(stdout));
  std::FILE *target = std::fopen(file.c_str(), "w");
  REQUIRE(target);
  dup2(fileno(target), fileno(stdout));
  auto Restore = [&]()
  {
    std::fflush(stdout);
    dup2(saved, fileno(stdout));
  };
  try
  {
    run();
  }
  catch (...)
  {
    Restore();  // stdout back before the exception leaves the case
    close(saved);
    std::fclose(target);
    throw;
  }
  Restore();
  close(saved);
  std::fclose(target);
  std::ifstream input(file);
  return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

// How often `part` occurs in `text`.
int Occurrences(const std::string &text, std::string_view part)
{
  int count = 0;
  for (auto at = text.find(part); at != std::string::npos; at = text.find(part, at + 1))
  {
    count++;
  }
  return count;
}

}  // namespace

TEST_CASE_METHOD(test::PerRankTempDir, "IdentificationV2 switch is off by default",
                 "[identificationv2][Serial]")
{
  for (const auto block : {Block::ELECTROSTATIC, Block::MAXWELL})
  {
    CAPTURE(static_cast<int>(block));
    for (const json &keys : {json::object(), json{{"Developer", true}}})
    {
      CAPTURE(keys.dump());
      const auto request = Parse(Correction(keys), block);
      CHECK_FALSE(identv2::SwitchOn(request));
      const auto mesh = SwitchCaseMesh();
      const IoData iodata(Units(1.0, 1.0));
      const auto log =
          CaptureStdout(temp_dir / "off.log", [&]()
                        { identv2::RouteIdentification(request, iodata, *mesh, {}); });
      CHECK(log.empty());
    }
  }
}

TEST_CASE("IdentificationV2 switch is refused by name without Developer",
          "[identificationv2][Serial]")
{
  for (const auto block : {Block::ELECTROSTATIC, Block::MAXWELL})
  {
    CAPTURE(static_cast<int>(block));
    CHECK_THROWS_WITH(Parse(Correction({{"IdentificationV2", true}}), block),
                      Catch::Matchers::ContainsSubstring("\"IdentificationV2\": true") &&
                          Catch::Matchers::ContainsSubstring("\"Developer\": true"));
    CHECK_THROWS_WITH(Parse(Correction({{"IdentificationV2", 1}}), block),
                      Catch::Matchers::ContainsSubstring("must be a boolean"));
    // Off needs no switch: the default, spelled out.
    CHECK_FALSE(identv2::SwitchOn(Parse(Correction({{"IdentificationV2", false}}), block)));
  }
}

// THE KEY "StoredModelPlacing" as both blocks read it: absent, the one default
// (kStoredModelPlacingDefault), which is ByEnergy and which the schema states as the key's
// "default"; "All" and "ByEnergy" as written; another word or a non-string refused.
TEST_CASE("IdentificationV2 StoredModelPlacing: absent reads the default ByEnergy, which "
          "the schema states; All and ByEnergy as written; another word refused",
          "[identificationv2][Serial]")
{
  using Placing = Request::StoredModelPlacing;
  const json schema = json::parse(schema::GetSchemaMap().at("config-schema.json"));
  CHECK(schema.at(json::json_pointer("/$defs/Electrostatic/properties/ResponseCorrection/"
                                     "properties/StoredModelPlacing/default")) ==
        "ByEnergy");
  CHECK(Request::kStoredModelPlacingDefault == Placing::BY_ENERGY);
  for (const auto block : {Block::ELECTROSTATIC, Block::MAXWELL})
  {
    CAPTURE(static_cast<int>(block));
    CHECK(Parse(Correction(), block).stored_model_placing == Placing::BY_ENERGY);
    CHECK(Parse(Correction({{"StoredModelPlacing", "All"}}), block).stored_model_placing ==
          Placing::ALL);
    CHECK(Parse(Correction({{"StoredModelPlacing", "ByEnergy"}}), block)
              .stored_model_placing == Placing::BY_ENERGY);
    for (const json &bad : {json("all"), json("Energy"), json(1), json(true)})
    {
      CAPTURE(bad.dump());
      CHECK_THROWS_WITH(
          Parse(Correction({{"StoredModelPlacing", bad}}), block),
          Catch::Matchers::ContainsSubstring("\"StoredModelPlacing\" must be"));
    }
  }
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 switch with Developer prints its line and records nothing",
    "[identificationv2][Serial]")
{
  for (const auto block : {Block::ELECTROSTATIC, Block::MAXWELL})
  {
    CAPTURE(static_cast<int>(block));
    const auto off = Parse(Correction({{"Developer", true}}), block);
    const auto on =
        Parse(Correction({{"Developer", true}, {"IdentificationV2", true}}), block);
    CHECK(identv2::SwitchOn(on));
    // Not a parked option: the DEVELOPER OPTIONS line and palace.json stay those of off.
    CHECK(on.developer_options == off.developer_options);
    const auto mesh = SwitchCaseMesh();
    IoData iodata(Units(1.0, 1.0));
    iodata.problem.output = (temp_dir / "postpro").string();
    const auto log =
        CaptureStdout(temp_dir / "on.log",
                      [&]() { identv2::RouteIdentification(on, iodata, *mesh, {}); });
    // The pass's dump (package P1, design note 7; package P2, ruling P2-R29): one new
    // iteration<k> holding EXACTLY P1's files, P2's (kStatementDumpFileNames) and P3's
    // (kProviderDumpFileNames) by name,
    // here of no chain; a file of neither list, or a listed file absent, fails with its
    // name (a later package appends its own list in one line).
    const fs::path dumps = temp_dir / "postpro" / "diagnostics" / "identification-v2";
    std::vector<fs::path> passes;
    for (const auto &entry : fs::directory_iterator(dumps))
    {
      passes.push_back(entry.path());
    }
    CHECK(passes.size() == 1);
    std::map<std::string, int>
        names;  // 1 listed and absent, 2 present and unlisted, 3 both
    for (const std::string_view name :
         {"chain_ends.npy",    "chain_loop.npy",     "chain_offsets.npy",
          "edge_class.npy",    "edge_m.npy",         "edge_metal_attribute.npy",
          "edge_nodes.npy",    "kept.npy",           "kept_offsets.npy",
          "lines.json",        "loop_start.npy",     "node_xyz.npy",
          "perimeter.json",    "piece_class.npy",    "piece_metal_attribute.npy",
          "piece_nmetal.npy",  "raw_fixed.npy",      "raw_nearband.npy",
          "raw_xyz.npy",       "stage.json",         "start_rule.npy",
          "undecided_dir.npy", "undecided_edge.npy", "undecided_ends.npy",
          "undecided_mid.npy"})
    {
      names[std::string(name)] |= 1;
    }
    for (const auto name : identv2::kStatementDumpFileNames)
    {
      names[std::string(name)] |= 1;
    }
    for (const auto name : identv2::kProviderDumpFileNames)  // package P3 (P2-R29 (1))
    {
      names[std::string(name)] |= 1;
    }
    for (const auto name : identv2::kDeviceDumpFileNames)  // package P3b (commit 7)
    {
      names[std::string(name)] |= 1;
    }
    for (const auto name : identv2::kSplitDumpFileNames)  // package P5 (commit 6)
    {
      names[std::string(name)] |= 1;
    }
    for (const auto name : identv2::owners::kOwnerCellsDumpFileNames)  // package P4
    {
      names[std::string(name)] |= 1;
    }
    for (const auto name : identv2::kPreflightPassDumpNames)  // package P6 (commit a2)
    {
      names[std::string(name)] |= 1;
    }
    for (const auto &entry : fs::directory_iterator(passes[0]))
    {
      names[entry.path().filename().string()] |= 2;
    }
    for (const auto &[name, seen] : names)
    {
      CAPTURE(name, seen);
      CHECK(seen == 3);
    }
    std::ifstream offsets(passes[0] / "chain_offsets.npy", std::ios::binary);
    const auto chain_offsets = npy::ParseNpy(std::string(
        std::istreambuf_iterator<char>(offsets), std::istreambuf_iterator<char>()));
    CHECK((chain_offsets.descr == "<i8" &&
           chain_offsets.shape == std::vector<std::size_t>{1}));
    std::ifstream table(passes[0] / "perimeter.json");
    const auto perimeter = nlohmann::json::parse(table);
    CHECK((perimeter["MeshLengthRelativeScale"] == 1.0 &&
           perimeter["Chains"]["Chains"] == 0));
    // The root's memory (the code review's MINOR-4): the PROCESS HIGH-WATER MARK, named so,
    // before and after the stage; it never falls and is at most the mark read after.
    std::ifstream stage_file(passes[0] / "stage.json");
    const auto stage = nlohmann::json::parse(stage_file);
    const long before = stage.at("RootProcessHighWaterMarkBefore").get<long>();
    const long after = stage.at("RootProcessHighWaterMarkAfter").get<long>();
    CHECK((0 < before && before <= after && after <= memory_reporting::GetPeakMemory()));
    CHECK(!stage.contains("RootPeakMemory"));
    CHECK(log.find("; process high-water mark " + std::to_string(before) + " B before, " +
                   std::to_string(after) + " B after;") != std::string::npos);
    fs::remove_all(temp_dir / "postpro");
    // The switch's line, then the edge stage's lines (package P1): the cube's 12 boundary
    // triangles, none of them metal.
    CHECK(log.starts_with(std::string(identv2::kSwitchOnLine)));
    CHECK(log.find("; a named stop of version 2 ends the run.\n") != std::string::npos);
    CHECK(log.find("IDENTIFICATION v2: edge stage: 12 triangles") != std::string::npos);
    CHECK(log.starts_with(
        "IDENTIFICATION v2: the developer switch \"IdentificationV2\" is on"));
    // Package P3's lines after P2's: the arm table's stamp, the layers, the map's line.
    CHECK(log.find("identification v2: arm table arms_r18 sha256 ecf0ffc12b726950") !=
          std::string::npos);
    CHECK(log.find("identification v2: layers: 0, planar chains 0") != std::string::npos);
    CHECK(log.find("identification v2: provider map: 0 chains, 0 points") !=
          std::string::npos);
  }
}

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 refused profile writes P1's files and then stops",
                 "[identificationv2][Serial]")
{
  // Ruling P2-R41: at a matching radius other than 1.9 um P1's stage has completed, so the
  // pass holds exactly P1's files as P1's stage makes them, then P2-R2's named stop.
  const auto on = Parse(Correction({{"Developer", true}, {"IdentificationV2", true}}),
                        Block::ELECTROSTATIC);
  const auto mesh = SwitchCaseMesh();
  IoData iodata(Units(1.0, 1.0));
  iodata.problem.output = (temp_dir / "postpro").string();
  const double R = 2e-6;  // 2 um, the case's length unit being 1 m
  std::string stop;
  const auto log = CaptureStdout(temp_dir / "refused.log",
                                 [&]()
                                 {
                                   try
                                   {
                                     identv2::RouteIdentification(on, iodata, *mesh, {R});
                                   }
                                   catch (const std::exception &e)
                                   {
                                     stop = e.what();
                                   }
                                 });
  CHECK_THAT(stop,
             Catch::Matchers::ContainsSubstring(
                 "IDENTIFICATION v2 STOP (ruling P2-R2): the class statement reads "
                 "at the library radius 1.9 um only; this run's matching radius is "));
  CHECK(log.find("IDENTIFICATION v2: edge stage: 12 triangles") != std::string::npos);
  CHECK(log.find("IDENTIFICATION v2: fold decision") == std::string::npos);
  // The one pass: P1's 25 files, each byte for byte as P1's stage makes them (stage.json
  // with its measured keys masked), and nothing of package P2.
  std::vector<fs::path> passes;
  for (const auto &entry :
       fs::directory_iterator(temp_dir / "postpro" / "diagnostics" / "identification-v2"))
  {
    passes.push_back(entry.path());
  }
  REQUIRE(passes.size() == 1);
  const auto expected = identv2::EdgeStageDumpFiles(
      identv2::RunEdgeStage(iodata, *mesh, R), iodata.units.GetMeshLengthRelativeScale(),
      Mpi::Size(MPI_COMM_WORLD), 0.0);
  CHECK(expected.size() == 25);
  std::size_t written = 0;
  for (const auto &entry : fs::directory_iterator(passes[0]))
  {
    const std::string name = entry.path().filename().string();
    CAPTURE(name);
    REQUIRE(expected.count(name) == 1);
    std::ifstream in(entry.path(), std::ios::binary);
    const std::string bytes((std::istreambuf_iterator<char>(in)),
                            std::istreambuf_iterator<char>());
    auto Masked = [](const std::string &text)
    {
      auto run = nlohmann::json::parse(text);
      for (const char *key :
           {"Seconds", "RootMemoryBefore", "RootProcessHighWaterMarkBefore",
            "RootProcessHighWaterMarkAfter"})
      {
        run.erase(key);
      }
      return run;
    };
    CHECK((name == "stage.json" ? Masked(bytes) == Masked(expected.at(name))
                                : bytes == expected.at(name)));
    written++;
  }
  CHECK(written == expected.size());
}

TEST_CASE("IdentificationV2 switch is echoed only as given", "[identificationv2][Serial]")
{
  // The resolved configuration (<config>_resolved.json) of a configuration that does not
  // name the switch is unchanged; one that names it echoes it as given, nothing more.
  auto Resolved = [](const json &keys)
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Eigenmode", {{"Target", 1.0}}},
                     {"SurfaceResponseCorrection", Correction(keys)}}}};
    IoData iodata(config, false);
    return IoData::ConcretizeDefaults(iodata,
                                      config)["Solver"]["SurfaceResponseCorrection"];
  };
  CHECK_FALSE(Resolved(json::object()).contains("IdentificationV2"));
  CHECK_FALSE(Resolved({{"Developer", true}}).contains("IdentificationV2"));
  auto on = Resolved({{"Developer", true}, {"IdentificationV2", true}});
  CHECK(on.at("IdentificationV2") == true);
  on.erase("IdentificationV2");
  CHECK(on == Resolved({{"Developer", true}}));
}

TEST_CASE_METHOD(test::PerRankTempDir, "IdentificationV2 switch is read in one place",
                 "[identificationv2][Serial]")
{
  // The reading of scripts/check-identificationv2-switch (run like check-test-tags): in the
  // code of palace/ the parser alone reads the key and sets the member, identv2::SwitchOn
  // alone reads the member, RouteIdentification alone calls SwitchOn, and the 3D automatic
  // matching calls RouteIdentification once, just before the identification of record: so
  // every stage of identification v2 (and every named setting of it) is reached through the
  // one seam. Without a source tree (an installed test run) the script alone guards it.
  const auto source_dir = fs::path(__FILE__).parent_path().parent_path().parent_path();
  const auto script = source_dir / "scripts" / "check-identificationv2-switch";
  if (!fs::is_regular_file(script) || !fs::is_directory(source_dir / "palace" / "models"))
  {
    SKIP("the source tree is not here: " << source_dir);
  }
  const auto log = temp_dir / "check-identificationv2-switch.out";
  const std::string command = "bash '" + script.string() + "' '" +
                              (source_dir / "palace").string() + "' > '" + log.string() +
                              "' 2>&1";
  const int status = std::system(command.c_str());
  std::ifstream input(log);
  INFO(
      std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()));
  CHECK(status == 0);
  // The switch's texts (the code review's MINOR-1): the developer roadmap page, the
  // schema's description and the parser's comment say what the switch does since package P1
  // (its named stops end the run), none of them that no stage exists.
  for (const auto *text :
       {"docs/src/developer/surface_response_roadmap.md",
        "scripts/schema/config-schema.json", "palace/utils/configfile.cpp"})
  {
    std::ifstream file(source_dir / text);
    const std::string body((std::istreambuf_iterator<char>(file)),
                           std::istreambuf_iterator<char>());
    CAPTURE(text);
    CHECK(body.find("named stop") != std::string::npos);
    CHECK(body.find("No stage of identification v2 exists yet") == std::string::npos);
    CHECK(body.find("No stage\nexists yet") == std::string::npos);
    CHECK(body.find("no stage of identification v2 built") == std::string::npos);
  }
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "IdentificationV2 seam is passed once by the 3D automatic matching",
                 "[identificationv2][Serial]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  // The seam's PLACE: the 3D automatic matching of the island fixture (a closed PEC island
  // on the mid-plane of a box, the concave 3D library, "Developer": true; the operator of
  // "SurfaceResponseOperator island corners") prints the line exactly once with the switch
  // on and never with it off.
  for (const bool on : {false, true})
  {
    CAPTURE(on);
    json config = IslandConfig();
    REQUIRE(config["Solver"]["Electrostatic"]["ResponseCorrection"]["Developer"] == true);
    if (on)
    {
      config["Solver"]["Electrostatic"]["ResponseCorrection"]["IdentificationV2"] = true;
    }
    IoData iodata(config, false);
    iodata.boundaries.cracked_attributes.insert(9);
    const auto log =
        CaptureStdout(temp.temp_dir / "seam.log",
                      [&]()
                      {
                        std::vector<std::unique_ptr<Mesh>> meshes;
                        meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
                        LaplaceOperator laplace(iodata, meshes);
                        if (!on)
                        {
                          SurfaceResponseOperator response(iodata, laplace);
                          return;
                        }
                        // The island is a mesh of hexahedra: past the seam's line, version
                        // 2 refuses it by name (ruling P1-R7).
                        CHECK_THROWS_WITH(SurfaceResponseOperator(iodata, laplace),
                                          Catch::Matchers::ContainsSubstring(
                                              "IDENTIFICATION v2 REFUSED (ruling P1-R7)"));
                      });
    CHECK(Occurrences(log, identv2::kSwitchOnLine) == (on ? 1 : 0));
  }
#endif
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 bridge reads a stored curve-suite array file bit for bit",
    "[identificationv2][Serial]")
{
  // The battery file arcc_r8.npz of the rule lane's curve suite (curve-suite/battery/
  // polylines/, copied unchanged) and its 50 rows of the battery's MANIFEST.tsv: per
  // chording the node array P (binary64, (nodes, 2)) and the sha256 of its bytes.
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  std::ifstream stored(dir / "arcc_r8.npz", std::ios::binary);
  REQUIRE(stored);
  CHECK(Sha256Hex(
            {std::istreambuf_iterator<char>(stored), std::istreambuf_iterator<char>()}) ==
        "30b8b6ca709293825371f0a16ca9d8c1b05eb9579a5c881afb73d0474407df49");
  const auto files = npy::ReadNpzFiles(dir / "arcc_r8.npz");
  const auto arrays = npy::ReadNpz(dir / "arcc_r8.npz");
  CHECK(files.size() == 151);
  REQUIRE(arrays.size() == files.size());
  std::ifstream manifest(dir / "arcc_r8-MANIFEST.tsv");
  std::string line;
  REQUIRE(std::getline(manifest, line));
  int rows = 0;
  while (std::getline(manifest, line))
  {
    std::istringstream row(line);
    std::string shape, chording, sha256;
    std::size_t nodes = 0;
    row >> shape >> chording >> nodes >> sha256;
    CAPTURE(chording);
    const auto &P = arrays.at(chording + "__P");
    CHECK(P.descr == "<f8");
    CHECK(P.shape == std::vector<std::size_t>{nodes, 2});
    CHECK(Sha256Hex(P.data) == sha256);
    // Handed to product code as binary64 values and back: the same bits.
    CHECK(npy::Float64Array(P.shape, npy::Float64Values(P)).data == P.data);
    rows++;
  }
  CHECK(rows == 50);
  // Every member (the meta string, P, U, sag) formats and writes back to its stored bytes.
  for (const auto &[name, bytes] : files)
  {
    CAPTURE(name);
    CHECK(npy::FormatNpy(arrays.at(name)) == bytes);
    npy::WriteNpy(temp_dir / (name + ".npy"), arrays.at(name));
    std::ifstream written(temp_dir / (name + ".npy"), std::ios::binary);
    CHECK(std::string(std::istreambuf_iterator<char>(written),
                      std::istreambuf_iterator<char>()) == bytes);
  }
}

TEST_CASE("IdentificationV2 bridge keeps the bits of edge-case arrays and refuses others",
          "[identificationv2][Serial]")
{
  // bridge-edge-cases.npz (numpy.savez: stored) and bridge-edge-cases-deflated.npz
  // (numpy.savez_compressed), written by NumPy 2.5.5 from these bit patterns (uint64 viewed
  // as '<f8': no value passes through arithmetic), and three arrays Float64Values refuses:
  // '>f8' [1, -0, 2.5], a (2, 3) '<f8' in Fortran order, '<i8' [1, -2, 3].
  const std::map<std::string,
                 std::pair<std::vector<std::size_t>, std::vector<std::uint64_t>>>
      binary64 = {{"signed_zeros", {{2}, {0x0000000000000000, 0x8000000000000000}}},
                  {"subnormals",
                   {{4},
                    {0x0000000000000001, 0x8000000000000001, 0x000FFFFFFFFFFFFF,
                     0x800FFFFFFFFFFFFF}}},
                  {"nan_payloads",
                   {{6},
                    {0x7FF8000000000000, 0xFFF8000000000000, 0x7FF8000000000001,
                     0x7FFFFFFFFFFFFFFF, 0x7FF0000000000001, 0xFFF4000000000000}}},
                  {"empty_rows", {{0, 2}, {}}},
                  {"scalar", {{}, {0x400921FB54442D18}}}};
  const std::map<std::string, std::pair<std::string, bool>> refused = {
      {"big_endian", {">f8", false}},
      {"fortran_order", {"<f8", true}},
      {"integers", {"<i8", false}}};
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const auto stored = npy::ReadNpzFiles(dir / "bridge-edge-cases.npz");
  CHECK(npy::ReadNpzFiles(dir / "bridge-edge-cases-deflated.npz") == stored);
  REQUIRE(stored.size() == binary64.size() + refused.size());
  for (const auto &[name, bytes] : stored)
  {
    CAPTURE(name);
    const auto array = npy::ParseNpy(bytes);
    CHECK(npy::FormatNpy(array) == bytes);
    if (const auto it = refused.find(name); it != refused.end())
    {
      CHECK(array.descr == it->second.first);
      CHECK(array.fortran_order == it->second.second);
      CHECK_THROWS_WITH(npy::Float64Values(array),
                        Catch::Matchers::ContainsSubstring(
                            "'" + array.descr + "' " +
                            (array.fortran_order ? "Fortran" : "C") +
                            "-order data are not little-endian binary64 in C order"));
      continue;
    }
    const auto &[shape, bits] = binary64.at(name);
    CHECK(array.descr == "<f8");
    CHECK(!array.fortran_order);
    CHECK(array.shape == shape);
    const auto values = npy::Float64Values(array);
    std::vector<std::uint64_t> found(values.size());
    if (!values.empty())
    {
      std::memcpy(found.data(), values.data(), values.size() * sizeof(double));
    }
    CHECK(found == bits);
    // Handed back as values: the same file, bit for bit.
    CHECK(npy::FormatNpy(npy::Float64Array(array.shape, values)) == bytes);
  }
}
