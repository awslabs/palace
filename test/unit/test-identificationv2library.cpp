// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P6, lane P6b: the library's seam and the library (design note
// version 4b, sections 7, 10, 14; tests L11, L16). The Version-4 indexes of these cases are
// written here in the form of the schema tool of record's new_index (tools/schema2.py): no
// entry is read, so none is stored.

#include "fixtures.hpp"
#include "surfaceresponse-fixtures.hpp"
#include "test-helpers.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/mesh.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2library.hpp"
#include "models/laplaceoperator.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

namespace palace
{

using json = nlohmann::json;
namespace fs = std::filesystem;
using Catch::Matchers::ContainsSubstring;

namespace
{

// A product index of no entry, as the tool of record's new_index writes one (Test false).
json Version4Index()
{
  json layers = {{"SA", {{"Thickness", 0.002}, {"Permittivity", 4.0}}},
                 {"MS", {{"Thickness", 0.002}, {"Permittivity", 11.45}}},
                 {"MA", {{"Thickness", 0.002}, {"Permittivity", 10.0}}}};
  json fab = {{"MetalThickness", 0.1},       {"OveretchDepth", 0.05},
              {"SidewallAngle", 90.0},       {"TopRoundingRadius", 0.0},
              {"BottomRoundingRadius", 0.0}, {"SubstratePermittivity", 11.45},
              {"LengthUnit", "um"},          {"InterfaceLayers", layers}};
  return {{"Version", 4},
          {"MatchingRadius", 1.9},
          {"MatchingTolerance", 0.02},
          {"Fabrication", fab},
          {"MetalLaw", "PEC"},
          {"CrackForm", "NONE"},
          {"RuleVersion", "10a"},
          {"LimitForm", {{"form", "NONE"}, {"exponents", nullptr}}},
          {"CurvatureTolerance", nullptr},
          {"Test", false},
          {"Entries3D", json::array()},
          {"Sections", json::array()},
          {"Changes", json::array()}};
}

// The file a run's Library names, written by the root (every rank reads it).
void WriteFile(const fs::path &path, const std::string &text, MPI_Comm comm)
{
  if (Mpi::Root(comm))
  {
    fs::create_directories(path.parent_path());
    std::ofstream(path) << text;
  }
  Mpi::Barrier(comm);
}

// A refusal's words, or "" when `f` returns.
std::string Refusal(const std::function<void()> &f)
{
  try
  {
    f();
  }
  catch (const std::exception &e)
  {
    return e.what();
  }
  return "";
}

config::ElectrostaticSolverData::ResponseCorrectionData Request(const fs::path &library,
                                                                bool switch_on)
{
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = library.string();
  request.developer = switch_on;
  request.identification_v2 = switch_on;
  return request;
}

}  // namespace

TEST_CASE("IdentificationV2 library: the library's seam reads the Version alone, switch on "
          "only (L16)",
          "[identificationv2][library][Serial]")
{
  const auto dir = fs::temp_directory_path() / "palace-idv2-library-seam";
  fs::create_directories(dir);
  const auto path = dir / "process-library.json";
  const auto route = [&](const std::string &text, bool switch_on)
  {
    std::ofstream(path) << text;
    return identv2::RouteLibrary(Request(path, switch_on));
  };
  using identv2::LibraryRoute;
  // Switch off: nothing is read, whatever the file holds (m19: the branch reached with the
  // switch off).
  CHECK(route(Version4Index().dump(), false) == LibraryRoute::kRecord);
  // Switch on: the integer 4 alone is the Version-4 route.
  CHECK(route(Version4Index().dump(), true) == LibraryRoute::kVersion4);
  CHECK(route(R"({"Version": 4})", true) == LibraryRoute::kVersion4);
  for (const std::string text :
       {R"({"Version": 3})", R"({"Version": 5})", R"({"Version": 4.0})",
        R"({"Version": "4"})", R"({"Name": "x"})", R"([4])", "{", ""})
  {
    CAPTURE(text);
    CHECK(route(text, true) == LibraryRoute::kRecord);
  }
  fs::remove(path);
  CHECK(identv2::RouteLibrary(Request(path, true)) == LibraryRoute::kRecord);
  fs::remove_all(dir);
}

TEST_CASE("IdentificationV2 library: package P6's rows of the check at load (L11)",
          "[identificationv2][library][Serial]")
{
  const auto rows_of = [](const json &fields)
  {
    identv2::StoreIndex index;
    index.fields = fields;
    return identv2::Version4IndexRows(index, "lib/process-library.json");
  };
  CHECK(rows_of(Version4Index()).empty());
  // Each field exact, no tolerance (m10: t read from anywhere but the product's constant).
  const auto one = [&](const char *field, const json &value, const char *quantity)
  {
    CAPTURE(field);
    auto fields = Version4Index();
    fields[field] = value;
    const auto rows = rows_of(fields);
    REQUIRE(rows.size() == 1);
    CHECK(rows[0].kind == LibraryCheckRow::Kind::STOP);
    CHECK(rows[0].quantity == quantity);
    CHECK(rows[0].entry == "Library \"lib/process-library.json\"");
    CHECK_THAT(rows[0].library_value, ContainsSubstring(field));
  };
  one("MatchingTolerance", std::nextafter(0.02, 1.0), "matching tolerance");
  one("MatchingTolerance", std::nextafter(0.02, 0.0), "matching tolerance");
  one("MatchingTolerance", 0.05, "matching tolerance");
  one("RuleVersion", "10b", "rule version");
  one("MetalLaw", "SURFACE-IMPEDANCE", "metal law of a Version-4 library");
  one("CrackForm", "CRACKED", "metal law of a Version-4 library");
  one("CurvatureTolerance", 0.01, "curvature tolerance");
  auto all = Version4Index();
  all["MatchingTolerance"] = 0.03;
  all["RuleVersion"] = "19i";
  all["MetalLaw"] = "SURFACE-IMPEDANCE";
  all["CurvatureTolerance"] = 0.0;
  CHECK(rows_of(all).size() == 4);
  // A refused index: its refusal is the check's 'library file' row, none of P6's.
  identv2::StoreIndex refused;
  refused.refusal = identv2::StoreRefusal{"VERSION", "Version 5"};
  refused.fields = all;
  CHECK(identv2::Version4IndexRows(refused, "x").empty());
}

TEST_CASE_METHOD(
    test::SurfaceResponseFiles,
    "IdentificationV2 library: a Version-4 library at the three callers and at "
    "DescribeMagneticLeaves, switch off and on (L16)",
    "[identificationv2][library][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  MPI_Comm comm = Mpi::World();
  const fs::path index_path = temp.temp_dir / "idv2-p6b-store" / "process-library.json";
  auto version5 = Version4Index();
  version5["Version"] = 5;
  const auto with_library = [](json config, const fs::path &library)
  {
    config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] = library.string();
    return config;
  };
  const auto set_switch = [](IoData &iodata, bool developer, bool switch_on)
  {
    iodata.solver.electrostatic.response_correction->developer = developer;
    iodata.solver.electrostatic.response_correction->identification_v2 = switch_on;
  };
  // The check at load: the exception's words, then what the root prints.
  const auto at_load = [&](const json &config, bool developer, bool switch_on)
  {
    IoData iodata(config, false);
    set_switch(iodata, developer, switch_on);
    std::string what;
    const std::string printed = test::CaptureStdout(
        [&] { what = Refusal([&] { CheckResponseLibraryAtLoad(iodata, comm, false); }); });
    return what + "\n" + printed;
  };
  const json config = with_library(AutomaticConfig2D(), index_path);
  WriteFile(index_path, version5.dump(), comm);
  const auto today = at_load(config, false, false);
  const auto today_developer = at_load(config, true, false);
  CHECK_THAT(today, ContainsSubstring("has unsupported version!"));
  WriteFile(index_path, Version4Index().dump(), comm);
  // OFF: a Version-4 index is refused with today's bytes (those of any unsupported one).
  CHECK(at_load(config, false, false) == today);
  CHECK(at_load(config, true, false) == today_developer);
  // ON: the index read by the store's reader; P6's rows only where the index differs.
  const auto on = at_load(config, true, true);
  CHECK_THAT(on, !ContainsSubstring("unsupported version"));
  CHECK_THAT(on, !ContainsSubstring("matching tolerance"));
  auto planted = Version4Index();
  planted["MatchingTolerance"] = 0.03;
  planted["CurvatureTolerance"] = 0.1;
  WriteFile(index_path, planted.dump(), comm);
  const auto on_planted = at_load(config, true, true);
  CHECK_THAT(on_planted, ContainsSubstring("library check at load stops the run"));
  if (Mpi::Root(comm))
  {
    CHECK_THAT(on_planted, ContainsSubstring("STOP: matching tolerance"));
    CHECK_THAT(on_planted, ContainsSubstring("STOP: curvature tolerance"));
    CHECK_THAT(on_planted, !ContainsSubstring("unsupported version"));
  }
  // ON, a Version-4 file under another name: the 'library file' row names the index.
  const fs::path other = index_path.parent_path() / "other.json";
  WriteFile(other, Version4Index().dump(), comm);
  const auto on_other = at_load(with_library(config, other), true, true);
  if (Mpi::Root(comm))
  {
    CHECK_THAT(on_other, ContainsSubstring("is read as <store>/process-library.json"));
  }
  // ON, a library of record (Version 1 to 3): today's route and words.
  const json record = AutomaticConfig2D();
  CHECK(at_load(record, true, true) == at_load(record, true, false));
  WriteFile(index_path, Version4Index().dump(), comm);

  // The two- and three-dimensional matching (the operator built from the configuration).
  const auto build_2d = [&](const json &config, bool developer, bool switch_on)
  {
    IoData iodata(config, false);
    iodata.boundaries.cracked_attributes.insert(9);
    iodata.boundaries.cracked_attributes.insert(10);
    set_switch(iodata, developer, switch_on);
    mfem::Mesh serial = MakeAutomatic2DMesh();
    std::vector<std::unique_ptr<Mesh>> meshes;
    meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, serial)));
    LaplaceOperator laplace(iodata, meshes);
    return Refusal([&] { SurfaceResponseOperator response(iodata, laplace); });
  };
  const auto build_3d = [&](const json &config, bool developer, bool switch_on)
  {
    IoData iodata(config, false);
    iodata.boundaries.cracked_attributes.insert(9);
    set_switch(iodata, developer, switch_on);
    std::vector<std::unique_ptr<Mesh>> meshes;
    meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
    LaplaceOperator laplace(iodata, meshes);
    return Refusal([&] { SurfaceResponseOperator response(iodata, laplace); });
  };
  const json config_3d = with_library(ConvexIslandConfig(), index_path);
  for (const bool developer : {false, true})
  {
    CAPTURE(developer);
    const auto off_2d = build_2d(config, developer, false);
    const auto off_3d = build_3d(config_3d, developer, false);
    CHECK_THAT(off_2d, ContainsSubstring("has unsupported version!"));
    CHECK_THAT(off_3d, ContainsSubstring("has unsupported version!"));
    WriteFile(index_path, version5.dump(), comm);
    CHECK(build_2d(config, developer, false) == off_2d);
    CHECK(build_3d(config_3d, developer, false) == off_3d);
    WriteFile(index_path, Version4Index().dump(), comm);
  }
  CHECK_THAT(build_2d(config, true, true),
             ContainsSubstring(std::string(identv2::kVersion4TwoDimensionalRefusal)));
  CHECK_THAT(build_3d(config_3d, true, true),
             ContainsSubstring(std::string(identv2::kVersion4NotWiredStop)));
  // DescribeMagneticLeaves cannot read the switch: today's refusal of a Version-4 index.
  IoData units_of(config_3d, false);
  CHECK_THAT(
      Refusal([&] { DescribeMagneticLeaves(index_path.string(), units_of.units, false); }),
      ContainsSubstring("has unsupported version!"));
#endif
}

}  // namespace palace
