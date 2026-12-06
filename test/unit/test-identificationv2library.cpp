// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P6, lane P6b: the library's seam and the library (design note
// version 4b, sections 7, 10, 14; tests L11, L16). The Version-4 indexes of these cases are
// written here in the form of the schema tool of record's new_index (tools/schema2.py): no
// entry is read, so none is stored.

#include "fixtures.hpp"
#include "surfaceresponse-fixtures.hpp"
#include "test-helpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/mesh.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2library.hpp"
#include "models/laplaceoperator.hpp"
#include "models/surfaceresponseidentification.hpp"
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
          {"RuleVersion", "10a-19i"},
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

// A temporary directory of this process alone (review 1, MINOR-4: unit streams run at once
// on one host share temp_directory_path()).
fs::path ProcessTempDir(const std::string &name)
{
  return fs::temp_directory_path() / (name + "-" + std::to_string(::getpid()));
}

}  // namespace

TEST_CASE("IdentificationV2 library: the library's seam reads the Version alone, switch on "
          "only (L16)",
          "[identificationv2][library][Serial]")
{
  const auto dir = ProcessTempDir("palace-idv2-library-seam");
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
  // The rules before round 19i's (ruling RV-R1): an index of "10a" stops by name, both
  // values in the row; the accepted index above is of "10a-19i".
  one("RuleVersion", "10a", "rule version");
  {
    auto old = Version4Index();
    old["RuleVersion"] = "10a";
    const auto rows = rows_of(old);
    REQUIRE(rows.size() == 1);
    CHECK(rows[0].config_value == "the product's \"10a-19i\"");
    CHECK(rows[0].library_value == "\"10a\" (RuleVersion)");
  }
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

TEST_CASE("IdentificationV2 library: every fixture store is of the product's rule version "
          "(RV-R1)",
          "[identificationv2][library][Serial]")
{
  // Ruling RV-R1: the stores the unit cases load (test/data/identificationv2: their
  // generators or one scripted step made them) carry kRuleVersion in every index and every
  // entry's stamps. The store reader reads a store consistent with itself whole, so a store
  // left at the rules before round 19i's would pass the cases that read it: this case names
  // it.
  const fs::path data = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  std::size_t indexes = 0, entries = 0;
  for (const auto *tree : {"p6", "p6v2", "p7", "p7s"})
  {
    for (const auto &file : fs::recursive_directory_iterator(data / tree))
    {
      const auto name = file.path().filename().string();
      if (name != "process-library.json" && name != "entry.json")
      {
        continue;
      }
      CAPTURE(file.path().string());
      json j;
      std::ifstream(file.path()) >> j;
      const json &rule =
          name == "entry.json" ? j.at("stamps").at("rule_version") : j.at("RuleVersion");
      CHECK(rule == std::string(identv2::kRuleVersion));
      (name == "entry.json" ? entries : indexes)++;
    }
  }
  CHECK(indexes == 15);
  CHECK(entries == 90);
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
  // The rows print on the root; every process stops with the check's own words.
  if (Mpi::Root(comm))
  {
    CHECK_THAT(today, ContainsSubstring("has unsupported version!"));
  }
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
  // The 3D route of a Version-4 library reaches the seam (P6-R101 Q1): on this island of
  // hexahedra the seam's first stage refuses the mesh by name (the wiring's own stop after
  // the hand-over is the preflight test's AT THE SEAM case, on a triangle mesh).
  CHECK_THAT(build_3d(config_3d, true, true),
             ContainsSubstring("IDENTIFICATION v2 REFUSED (ruling P1-R7)"));
  // DescribeMagneticLeaves cannot read the switch: today's refusal of a Version-4 index.
  IoData units_of(config_3d, false);
  CHECK_THAT(
      Refusal([&] { DescribeMagneticLeaves(index_path.string(), units_of.units, false); }),
      ContainsSubstring("has unsupported version!"));
#endif
}

namespace
{

// The synthetic test library of test/identificationv2/p6store/make_store.py (written by the
// schema tool of record from hand-made problems) and what keys/pairs.py makes of it.
const fs::path kP6Store = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6";

json ReadJson(const fs::path &path)
{
  std::ifstream input(path);
  return json::parse(input);
}

double Null(const json &v, double null_value)
{
  return v.is_null() ? null_value : v.get<double>();
}

// What a pairs.py problem dict holds, against the C++ arrays (every number exactly).
void CheckProblem(const identv2::Problem3D &p, const json &x)
{
  CHECK(p.kind == x.at("kind").get<int>());
  for (std::size_t i = 0; i < 5; i++)
  {
    CHECK(p.profile[i] == x.at("profile")[i].get<double>());
  }
  CHECK((std::isnan(p.dz) ? json(nullptr) : json(p.dz)) == x.at("dz"));
  CHECK(p.cut_R == x.at("cut").get<double>());
  CHECK(json(p.lab) == x.at("lab"));
  CHECK(json(p.cond) == x.at("cond"));
  CHECK(json(p.maxdepth) == x.at("maxdepth"));
  CHECK(json(p.own) == x.at("own"));
  CHECK(p.ground.empty());
  REQUIRE(p.readings.size() == x.at("readings").size());
  for (std::size_t j = 0; j < p.readings.size(); j++)
  {
    const auto &r = p.readings[j];
    const auto &q = x.at("readings")[j];
    CHECK(json(r.O) == q.at("O"));
    CHECK(json(r.M) == q.at("M"));
    std::vector<double> a, b, s;
    std::vector<std::int64_t> s_off = {0};
    for (const auto &pt : q.at("a"))
    {
      a.insert(a.end(), {pt[0].get<double>(), pt[1].get<double>()});
    }
    for (const auto &pt : q.at("b"))
    {
      b.insert(b.end(), {pt[0].get<double>(), pt[1].get<double>()});
    }
    for (const auto &poly : q.at("s"))
    {
      for (const auto &pt : poly)
      {
        s.insert(s.end(), {pt[0].get<double>(), pt[1].get<double>()});
      }
      s_off.push_back(static_cast<std::int64_t>(s.size() / 2));
    }
    CHECK(r.a == a);
    CHECK(r.b == b);
    CHECK(r.s == s);
    CHECK(r.s_off == s_off);
    for (std::size_t k = 0; k < r.occ.size(); k++)
    {
      CHECK(r.occ[k] == q.at("occ")[k].get<int>());
      CHECK(r.dn[k] == Null(q.at("dn")[k], std::numeric_limits<double>::infinity()));
      CHECK(r.oc[k] == q.at("oc")[k].get<int>());
    }
  }
}

// What pairs.py section_from_smp makes, against the C++ section problem.
void CheckSection(const identv2::SectionProblem &p, const json &x)
{
  CHECK(p.disc == x.at("disc").get<std::string>());
  CHECK(p.R == x.at("R").get<double>());
  CHECK(p.a == x.at("a").get<double>());
  CHECK(p.facing == x.at("facing").get<bool>());
  CHECK((std::isnan(p.g) ? json(nullptr) : json(p.g)) == x.at("g"));
  for (int j = 0; j < 2; j++)
  {
    CHECK(json(p.x0[j]) == x.at("x0")[j]);
    CHECK(json(p.x1[j]) == x.at("x1")[j]);
    CHECK(json(p.kind[j]) == x.at("kind")[j]);
    CHECK(json(p.group[j]) == x.at("group")[j]);
  }
  CHECK(p.own_group == x.at("own_group").get<int>());
  CHECK(p.kappa == x.at("kappa").get<double>());
  REQUIRE(p.wall_x.size() == x.at("walls").size());
  for (std::size_t w = 0; w < p.wall_x.size(); w++)
  {
    const auto &q = x.at("walls")[w];
    CHECK(p.wall_sheet[w] == q[0].get<int>());
    CHECK(p.wall_x[w] == q[1].get<double>());
    CHECK(p.wall_side[w] == q[2].get<int>());
    CHECK(p.wall_depth[w] == q[3].get<double>());
  }
  CHECK(p.image_x.empty());
  CHECK(x.at("images").empty());
}

}  // namespace

TEST_CASE("IdentificationV2 library: the served builds' key data of the synthetic library "
          "(b2)",
          "[identificationv2][library][Serial]")
{
  const auto expected = ReadJson(kP6Store / "expected.json");
  const auto library =
      identv2::ReadLibrary(kP6Store / "store", identv2::StoreReadOptions{});
  REQUIRE(!library.index.refusal);
  // Review 1, MAJOR-1: the entries read are EXACTLY the index's served rows (SCH-R22), one
  // a key; of the two keys published twice (c80, s80) the newest build b0002, never b0001.
  const auto index = ReadJson(kP6Store / "store" / "process-library.json");
  std::set<std::string> keys, served, read;
  for (const char *list : {"Entries3D", "Sections"})
  {
    for (const auto &row : index.at(list))
    {
      keys.insert(std::string(list) + " " + row.at("key").get<std::string>());
      if (row.at("served").get<bool>())
      {
        served.insert(row.at("name").get<std::string>());
      }
    }
  }
  for (const auto &entry : library.entries)
  {
    read.insert(entry.build.row.name);
  }
  CHECK(library.entries.size() == keys.size());
  CHECK(read == served);
  for (const std::string tag : {"c80", "s80"})
  {
    const auto name = expected.at(tag).at("name").get<std::string>();
    CHECK(name.substr(name.size() - 5) == "b0002");
    CHECK(read.count(name) == 1);
    CHECK(read.count(expected.at(tag + "-b0001").at("name").get<std::string>()) == 0);
  }
  std::size_t listed_served = 0;
  for (const auto &[tag, x] : expected.items())
  {
    listed_served += x.at("word").get<std::string>() != "NOT SERVED";
  }
  REQUIRE(library.entries.size() == listed_served);
  std::map<std::string, std::string> tag_of;
  for (const auto &[tag, x] : expected.items())
  {
    tag_of[x.at("name").get<std::string>()] = tag;
  }
  for (const auto &entry : library.entries)
  {
    const auto &x = expected.at(tag_of.at(entry.build.row.name));
    CAPTURE(entry.build.row.name, x.at("word").dump());
    // Every refusal of an entry is the entry's alone, by its check's name (m22: a
    // JSON-level refusal that stops the run would end this read).
    const std::string word = entry.refusal ? "REFUSED " + entry.refusal->check : "READ";
    CHECK(word == x.at("word").get<std::string>());
    if (entry.refusal)
    {
      // A refused entry keeps its problem where the inner form reads (commit b3: within t
      // it is the candidate named STAMP).
      CHECK(!(entry.problem && entry.section));
      CHECK((!entry.problem || identv2::CheckProblem3D(*entry.problem).empty()));
      continue;
    }
    CHECK(json::array({entry.record.K, entry.record_cause, entry.record.w_um}) ==
          x.at("record"));
    CHECK(!entry.record_box);
    CHECK(entry.raised == x.at("raised").get<bool>());
    if (entry.build.row.family == "3D")
    {
      REQUIRE(entry.problem);
      CHECK(!entry.section);
      CheckProblem(*entry.problem, x.at("problem"));
      // Both readings of the stored problem against each other and themselves (the parsed
      // arrays are the problem's: a reading is within t of itself).
      CHECK(identv2::Within3D(*entry.problem, 0, *entry.problem, 0, 0.02).within);
      CHECK(identv2::Within3DAny(*entry.problem, *entry.problem, 0.02).within);
    }
    else
    {
      REQUIRE(entry.section);
      CheckSection(*entry.section, x.at("section"));
      CHECK(identv2::Within2D(*entry.section, *entry.section, 0.02).within);
    }
  }
  CHECK(library.refused == std::map<std::string, std::int64_t>{
                               {"K-RECORD", 3}, {"STAMP", 2}, {"FIELD-TYPE", 2}});
  // K-RAISED (m32: a raised entry refused would be counted refused, not raised).
  CHECK(library.raised == 1);
}

TEST_CASE(
    "IdentificationV2 library: a 3D entry's frame not of B's form is refused FIELD-TYPE "
    "(review 1, MINOR-3)",
    "[identificationv2][library][Serial]")
{
  // The synthetic store copied; c80's served build re-written with its frame edited and the
  // index's sha made again: refused FIELD-TYPE by its frame, its problem kept (within t it
  // is the candidate named STAMP), the other entries as before; unedited, it reads.
  const auto expected = ReadJson(kP6Store / "expected.json");
  const auto name = expected.at("c80").at("name").get<std::string>();
  const auto dir = ProcessTempDir("palace-idv2-library-frame");
  fs::remove_all(dir);
  fs::create_directories(dir);
  fs::copy(kP6Store / "store", dir / "store", fs::copy_options::recursive);
  using Edit = std::function<void(json &)>;
  const auto read = [&](const Edit &edit)
  {
    auto e = ReadJson(kP6Store / "store" / name / "entry.json");
    edit(e.at("frame"));
    const auto text = e.dump();
    std::ofstream(dir / "store" / name / "entry.json") << text;
    auto index = ReadJson(kP6Store / "store" / "process-library.json");
    for (auto &row : index.at("Entries3D"))
    {
      if (row.at("name") == name)
      {
        row["entry_json_sha256"] = Sha256Hex(text);
      }
    }
    std::ofstream(dir / "store" / "process-library.json") << index.dump();
    const auto library = identv2::ReadLibrary(dir / "store", identv2::StoreReadOptions{});
    REQUIRE(!library.index.refusal);
    const auto it = std::find_if(library.entries.begin(), library.entries.end(),
                                 [&](const auto &x) { return x.build.row.name == name; });
    REQUIRE(it != library.entries.end());
    REQUIRE(it->problem);
    return std::make_pair(it->refusal, library.refused);
  };
  const auto [unedited, before] = read([](json &) {});
  CHECK(!unedited);
  for (const auto &[what, edit] :
       std::vector<std::pair<std::string, Edit>>{
           {"M two rows of four",
            [](json &f) { f["M"] = {{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}}; }},
           {"M one row", [](json &f) { f["M"] = json::array({json::array({1.0, 0.0})}); }},
           {"O three numbers", [](json &f) { f["O"] = {0.0, 0.0, 0.0}; }}})
  {
    CAPTURE(what);
    const auto [refusal, refused] = read(edit);
    REQUIRE(refusal);
    CHECK(refusal->check == "FIELD-TYPE");
    CHECK_THAT(refusal->what, ContainsSubstring("frame {"));
    auto counted = before;
    counted["FIELD-TYPE"]++;
    CHECK(refused == counted);
  }
  fs::remove_all(dir);
}

TEST_CASE("IdentificationV2 library: the inner form's and the SMP's refusals by name (b2)",
          "[identificationv2][library][Serial]")
{
  const auto expected = ReadJson(kP6Store / "expected.json");
  const auto entry_of = [&](const char *tag)
  {
    return ReadJson(kP6Store / "store" / expected.at(tag).at("name").get<std::string>() /
                    "entry.json");
  };
  const auto word = [](const std::optional<identv2::StoreRefusal> &r)
  { return r ? r->check + ": " + r->what : std::string("READ"); };
  const json good = entry_of("j160");
  identv2::Problem3D problem;
  REQUIRE(word(identv2::ReadEntryProblem3D(good, problem)) == "READ");
  const auto refused = [&](const std::function<void(json &)> &edit, const char *what)
  {
    json e = good;
    edit(e);
    identv2::Problem3D p;
    const auto r = identv2::ReadEntryProblem3D(e, p);
    CAPTURE(what);
    REQUIRE(r);
    CHECK(r->check == "FIELD-TYPE");
    CHECK_THAT(r->what, ContainsSubstring(what));
  };
  const auto readings = [](json &e) -> json & { return e["problem"]["readings"]; };
  refused(
      [&](json &e)
      {
        readings(e)[1]["dn2"] = readings(e)[1]["dn"];
        readings(e)[1].erase("dn");
      },
      "dn missing");
  refused([&](json &e) { readings(e)[0]["tag"] = 1; }, "twelve fields");
  refused([&](json &e) { readings(e)[0]["dn"].erase(0); }, "2 x 25");
  // The shared fields are read from EVERY reading (a mutant that reads reading 0's alone
  // serves a problem whose second reading describes other conductors).
  refused([&](json &e) { readings(e)[1]["own"] = {7}; }, "own differs");
  refused([&](json &e) { readings(e)[1]["dz"] = nullptr; }, "dz differs");
  refused(
      [&](json &e)
      {
        for (auto &r : readings(e))
        {
          r["cond"][0] = std::int64_t(1) << 40;
        }
      },
      "beyond 32 bits");
  // Review 1, MINOR-1: an unsigned JSON integer above 2^63 - 1 (18446744073709551615) is
  // refused, never wrapped to -1 (cond in every reading; occ in reading 0).
  constexpr auto kU64Max = std::numeric_limits<std::uint64_t>::max();
  refused(
      [&](json &e)
      {
        for (auto &r : readings(e))
        {
          r["cond"][0] = kU64Max;
        }
      },
      "18446744073709551615 beyond 64 bits");
  refused([&](json &e) { readings(e)[0]["occ"][0] = kU64Max; },
          "18446744073709551615 beyond 64 bits");
  refused(
      [&](json &e)
      {
        for (auto &r : readings(e))
        {
          r["lab"][0] = 9;
        }
      },
      "label above 7");
  refused([&](json &e) { e["kind"] = "section"; }, "not a 3D model kind");
  refused([&](json &e) { e["problem"]["frames"].erase(1); }, "one frame a reading");
  refused([&](json &e) { e["problem"]["frames"][0]["M"] = {1.0, 0.0}; }, "two numbers");
  refused([&](json &e) { e["stamps"]["profile"].erase("SidewallAngle"); }, "SidewallAngle");

  const json smp = entry_of("s160").at("smp");
  identv2::SectionProblem section;
  REQUIRE(word(identv2::ReadSmpSectionProblem(smp, section)) == "READ");
  const auto smp_refused = [&](const std::function<void(json &)> &edit, const char *what)
  {
    json m = smp;
    edit(m);
    identv2::SectionProblem q;
    const auto r = identv2::ReadSmpSectionProblem(m, q);
    CAPTURE(what);
    REQUIRE(r);
    CHECK_THAT(r->what, ContainsSubstring(what));
  };
  smp_refused([](json &m) { m["own"][1][0] = 0.5; }, "no OWN interval at x0 = 0");
  smp_refused([](json &m) { m["facing"]["intervals"][0][2] = "GROUND"; },
              "not its group's");
  smp_refused([](json &m) { m["walls"][0][2] = 0; }, "side not -1 or +1");
  smp_refused([](json &m) { m["walls"][0][0] = "top"; }, "a step");
}

TEST_CASE("IdentificationV2 library: Python's json.dumps written by the C++ (b2)",
          "[identificationv2][library][Serial]")
{
  const json value = json::array(
      {0.1, 1e-05, 0.0001, 1e16, 9999999999999998.0, 123456789012345678.0, 2.5, -0.0, 0.0,
       3, -7, 1.9, 5e-324, 1.7976931348623157e308, "a\xc3\xa9\x7f\"\\\n",
       json{{"b", 1}, {"a", json::array({true, nullptr})}},
       std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()});
  // The bytes of the reference Python 3.13's json.dumps(value, sort_keys=True).
  CHECK(identv2::PythonJsonDumps(value) ==
        R"([0.1, 1e-05, 0.0001, 1e+16, 9999999999999998.0, 1.2345678901234568e+17, 2.5, )"
        R"(-0.0, 0.0, 3, -7, 1.9, 5e-324, 1.7976931348623157e+308, "a\u00e9\u007f\"\\\n", )"
        R"({"a": [true, null], "b": 1}, NaN, Infinity])");
}

TEST_CASE(
    "IdentificationV2 library: a candidate's contact rows and the stand-in problems of "
    "the store reader's product test store (b2)",
    "[identificationv2][library][Serial]")
{
  // The store reader's own product test store
  // (test/identificationv2/p7store/make_store.py): its 3D problems are STAND-INS ({S, tag}
  // readings), so the inner form refuses them by name; its sections are read; the archive
  // of a 3D build gives its SHEET contacts.
  const fs::path store =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store-product";
  const auto library = identv2::ReadLibrary(store, identv2::StoreReadOptions{});
  REQUIRE(!library.index.refusal);
  REQUIRE(library.entries.size() == 4);
  int sections = 0;
  for (const auto &entry : library.entries)
  {
    CAPTURE(entry.build.row.name);
    CHECK(!entry.build.refusal);
    if (entry.build.row.family == "3D")
    {
      REQUIRE(entry.refusal);
      CHECK(entry.refusal->check == "FIELD-TYPE");
      CHECK_THAT(entry.refusal->what, ContainsSubstring("twelve fields"));
      const auto contacts = identv2::ReadCandidateContacts(store, entry);
      CHECK(!contacts.refusal);
      CHECK(!contacts.rows.empty());
    }
    else
    {
      CHECK(!entry.refusal);
      CHECK(entry.section);
      sections++;
    }
  }
  CHECK(sections == 2);
  CHECK(library.refused == std::map<std::string, std::int64_t>{{"FIELD-TYPE", 2}});
}

// PAGE 7e's VERSION-2 BATTERY (test/identificationv2/p6store/make_store.py run with the
// page's tool, tools/schema2-r13.py = r12 with the rule version moved; rulings P6-R67,
// RV-R2): the product's JSON-only word on every index and build = the tool's, but for the
// plants only lane idv2-p7r's items can see (ruling P6-R68: the cell stamp's interior, the
// 3D flag JUNCTION-GAP, the version-1 LEVELS), printed and counted.
const fs::path kP6V2 = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6v2";
std::string Word(const std::optional<identv2::StoreRefusal> &refusal)
{
  return refusal ? "REFUSED " + refusal->check : "READ";
}

TEST_CASE(
    "IdentificationV2 library: page 7e's version-2 read, the product's word = the tool "
    "of record's on every store it made (the oracle)",
    "[identificationv2][library][Serial]")
{
  const auto exp = ReadJson(kP6V2 / "expected-v2.json");
  int files = 0, agree = 0, theirs = 0;
  for (const auto &[store, x] : exp.at("stores").items())
  {
    CAPTURE(store);
    const auto library = identv2::ReadLibrary(kP6V2 / store, identv2::StoreReadOptions{});
    const auto index = Word(library.index.refusal);
    files++, agree += (index == x.at("index").get<std::string>()) ? 1 : 0;
    CHECK(index == x.at("index").get<std::string>());
    if (index != "READ")
    {
      CHECK(library.entries.empty());
      continue;
    }
    std::map<std::string, std::string> words;
    for (const auto &entry : library.entries)
    {
      words[entry.build.row.name] = Word(entry.refusal);
    }
    for (const auto &[tag, b] : x.at("builds").items())
    {
      CAPTURE(tag);
      const auto tool = b.at("tool_word").get<std::string>();
      const auto found = words.find(b.at("name").get<std::string>());
      const std::string mine = (found == words.end()) ? "not read" : found->second;
      if (b.at("whose") != "P6b")
      {
        WARN("lane idv2-p7r's plant " << tag << ": the tool " << tool << ", the product "
                                      << mine);
        CHECK(mine == tool);  // idv2-p7r's read of the cell and the flag is joined
        theirs++;
        continue;
      }
      files++, agree += (mine == tool) ? 1 : 0;
      CHECK(mine == tool);
    }
  }
  WARN("THE ORACLE: the product's word = the tool's on "
       << agree << " of " << files << " (lane idv2-p7r's plants: " << theirs << ")");
  CHECK(agree == files);
  // 10 index words; store-v2's 33 builds less idv2-p7r's 3; 3 builds in each of mc, mc-255,
  // mc-80 and mc-none.
  CHECK(files == 10 + 30 + 12);
  CHECK(theirs == 3);
  // The version-1 stores of record (r10's): the page's tool reads every build as before.
  for (const auto &[store, file] : {std::pair{"store", "expected.json"},
                                    std::pair{"store-built", "expected-built.json"}})
  {
    const auto &r12 = exp.at("v1").at(store).at("words");
    const auto r10 = ReadJson(kP6Store / file);  // held: items() of a temporary dangles
    for (const auto &[tag, x] : r10.items())
    {
      CAPTURE(store, tag);
      CHECK(r12.at(x.at("name").get<std::string>()) == x.at("tool_word"));
    }
  }
}

TEST_CASE("IdentificationV2 library: a version-2 entry's K record filled from its problem, "
          "the corners in the tool's order (page 7e)",
          "[identificationv2][library][Serial]")
{
  const auto exp = ReadJson(kP6V2 / "expected-v2.json");
  const auto library =
      identv2::ReadLibrary(kP6V2 / "store-v2", identv2::StoreReadOptions{});
  REQUIRE(!library.index.refusal);
  const auto entry_of = [&](const std::string &tag)
  {
    const auto name =
        exp.at("stores").at("store-v2").at("builds").at(tag).at("name").get<std::string>();
    const auto it = std::find_if(library.entries.begin(), library.entries.end(),
                                 [&](const auto &e) { return e.build.row.name == name; });
    REQUIRE(it != library.entries.end());
    return *it;
  };
  for (const char *tag : {"built2", "ok2"})  // ok2's frame a rotation: row-major is seen
  {
    CAPTURE(tag);
    const auto e = entry_of(tag);
    const auto &k = exp.at("k_records").at(tag);
    REQUIRE(!e.refusal);
    CHECK(e.record_box);
    CHECK(e.record.K == identv2::kModeCount);
    CHECK(e.record_cause == "ONE-COUNT");
    CHECK(json(e.record.frame_M) == k.at("frame_M"));
    CHECK(json(e.record.frame_O) == k.at("frame_O"));
    CHECK(json(e.record.box) == k.at("K_box"));
    CHECK(json(e.record.corners) == k.at("corners"));
    CHECK(e.record.w_um == k.at("K_grow").get<double>());
  }
  // A version-1 entry holds no box: its reading is the first matched pair (READING-NO-BOX).
  CHECK(!entry_of("ok1").record_box);
  CHECK(entry_of("ok1").record_cause == "OTHER-PLANE-METAL");
}

TEST_CASE("IdentificationV2 library: the load row of the index's ModeCount (page 7e)",
          "[identificationv2][library][Serial]")
{
  const auto rows_of = [](const char *store)
  {
    const auto index = identv2::ReadStoreIndex(kP6V2 / store, identv2::StoreReadOptions{});
    REQUIRE(!index.refusal);
    return identv2::Version4IndexRows(index, "lib/process-library.json");
  };
  CHECK(rows_of("store-v2").empty());
  CHECK(rows_of("mc-none").empty());  // no ModeCount: a version-1 library, no row
  for (const char *store : {"mc-80", "mc-255"})
  {
    CAPTURE(store);
    const auto rows = rows_of(store);
    REQUIRE(rows.size() == 1);
    CHECK(rows[0].kind == LibraryCheckRow::Kind::STOP);
    CHECK(rows[0].quantity == "mode count");
    CHECK(rows[0].entry == "Library \"lib/process-library.json\"");
    CHECK_THAT(rows[0].library_value, ContainsSubstring("(ModeCount)"));
    CHECK_THAT(rows[0].config_value, ContainsSubstring("160"));
  }
  // Exact on either side of the one count.
  for (const int count : {1, 159, 160, 161})
  {
    CAPTURE(count);
    identv2::StoreIndex index;
    index.fields = Version4Index();
    index.fields["ModeCount"] = count;
    CHECK(identv2::Version4IndexRows(index, "lib").size() == (count == 160 ? 0 : 1));
  }
}

TEST_CASE_METHOD(
    test::SurfaceResponseFiles,
    "IdentificationV2 library: a library of another ModeCount stops the run at "
    "load, told on every rank (page 7e)",
    "[identificationv2][library][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  MPI_Comm comm = Mpi::World();
  const auto at_load = [&](const char *store)
  {
    json config = AutomaticConfig2D();
    config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
        (kP6V2 / store / "process-library.json").string();
    IoData iodata(config, false);
    iodata.solver.electrostatic.response_correction->developer = true;
    iodata.solver.electrostatic.response_correction->identification_v2 = true;
    std::string what;
    const std::string printed = test::CaptureStdout(
        [&] { what = Refusal([&] { CheckResponseLibraryAtLoad(iodata, comm, false); }); });
    return std::array<std::string, 2>{what, printed};
  };
  // Every rank stops with the check's words; the root prints the row.
  const auto other = at_load("mc-80");
  CHECK_THAT(other[0], ContainsSubstring("library check at load stops the run"));
  if (Mpi::Root(comm))
  {
    CHECK_THAT(other[1], ContainsSubstring("STOP: mode count"));
  }
  const auto one = at_load("store-v2");
  CHECK_THAT(one[0] + one[1], !ContainsSubstring("mode count"));
#endif
}

}  // namespace palace
