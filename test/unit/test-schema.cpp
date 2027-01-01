// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json-schema.hpp>
#include <nlohmann/json.hpp>
#include "embedded_schema.hpp"
#include "fixtures.hpp"
#include "utils/iodata.hpp"
#include "utils/jsonschema.hpp"

using json = nlohmann::json;
using namespace palace;

namespace fs = std::filesystem;

namespace
{

using json_validator = nlohmann::json_schema::json_validator;

// Collect (JSON-pointer path, subschema) for every object in the schema tree
// that declares a "default". The path is a plain RFC 6901 JSON pointer (with
// "~0"/"~1" escaping) and is used only for diagnostics.
void CollectDefaultNodes(const json &node, const std::string &ptr,
                         std::vector<std::pair<std::string, json>> &out)
{
  if (node.is_object())
  {
    if (node.contains("default"))
    {
      out.emplace_back(ptr, node);
    }
    for (const auto &[key, value] : node.items())
    {
      std::string token = key;
      // RFC 6901 escaping: "~" -> "~0" (must run before the "/" pass), "/" -> "~1".
      for (std::size_t pos = 0; (pos = token.find('~', pos)) != std::string::npos; pos += 2)
      {
        token.replace(pos, 1, "~0");
      }
      for (std::size_t pos = 0; (pos = token.find('/', pos)) != std::string::npos; pos += 2)
      {
        token.replace(pos, 1, "~1");
      }
      CollectDefaultNodes(value, ptr + "/" + token, out);
    }
  }
  else if (node.is_array())
  {
    for (std::size_t i = 0; i < node.size(); i++)
    {
      CollectDefaultNodes(node[i], ptr + "/" + std::to_string(i), out);
    }
  }
}

// Validate every "default" in the embedded config schema against the subschema
// that declares it. Returns a newline-separated report of inconsistencies, or an
// empty string when all defaults are consistent. The root "$defs" is attached to
// each subschema so its internal "#/$defs/..." refs resolve when it is validated
// as a standalone root schema (the schema uses only internal refs).
std::string ValidateSchemaDefaults()
{
  const auto &schema_map = schema::GetSchemaMap();
  auto it = schema_map.find("config-schema.json");
  if (it == schema_map.end())
  {
    return "Root schema not found in embedded schemas";
  }
  const json root = json::parse(it->second);
  const json defs = root.contains("$defs") ? root["$defs"] : json::object();

  std::vector<std::pair<std::string, json>> default_nodes;
  CollectDefaultNodes(root, "", default_nodes);

  std::ostringstream errors;
  for (const auto &[ptr, node] : default_nodes)
  {
    json sub = node;
    sub["$defs"] = defs;
    json_validator validator;
    try
    {
      validator.set_root_schema(sub);
      validator.validate(node.at("default"));
    }
    catch (const std::exception &e)
    {
      errors << "At " << ptr << ": default does not satisfy its schema: " << e.what()
             << "\n";
    }
  }
  return errors.str();
}

}  // namespace

TEST_CASE("Schema Validation - Embedded Schema Matches Source", "[schema][Serial]")
{
  // Verify embedded schemas match source files (catches stale builds). This
  // test only makes sense when PALACE_TEST_DATA_DIR is in the folder where
  // Palace is being developed. E.g., if Palace is being built with Cmake in a
  // palace_repo/build type of folder.
  std::string schema_dir = fmt::format("{}/../../scripts/schema", PALACE_TEST_DATA_DIR);

  if (std::filesystem::exists(schema_dir) && std::filesystem::is_directory(schema_dir))
  {
    for (const auto &[path, embedded_content] : schema::GetSchemaMap())
    {
      SECTION(path)
      {
        std::string full_path = schema_dir + "/" + path;
        std::ifstream f(full_path);
        if (!f.is_open())
        {
          SKIP("Schema source not found (installed build?): " << full_path);
        }
        // Parse both to compare (ignores whitespace differences).
        json embedded = json::parse(embedded_content);
        json source = json::parse(f);
        INFO("Schema file: " << full_path);
        CHECK(embedded == source);
      }
    }
  }
  else
  {
    SKIP("Schema source not found (installed build?): " << schema_dir);
  }
}

TEST_CASE("Schema Validation - Example Configs", "[schema][Serial]")
{
  // Schema directory is relative to test source directory.
  std::string examples_dir = fmt::format("{}/examples", PALACE_TEST_DATA_DIR);

  // Collect JSON config files directly in example subdirectories (not in postpro/output).
  std::vector<std::string> config_files;
  for (const auto &entry : fs::directory_iterator(examples_dir))
  {
    if (entry.is_directory())
    {
      for (const auto &file : fs::directory_iterator(entry.path()))
      {
        if (file.path().extension() == ".json")
        {
          config_files.push_back(file.path().string());
        }
      }
    }
  }

  REQUIRE(!config_files.empty());

  for (const auto &config_file : config_files)
  {
    SECTION(fs::path(config_file).filename().string())
    {
      // Preprocess and parse the config file.
      std::stringstream buffer = PreprocessFile(config_file.c_str());
      json config;
      REQUIRE_NOTHROW(config = json::parse(buffer));

      // Validate against schema.
      std::string err = ValidateConfig(config);
      INFO("Config: " << config_file);
      INFO("Error: " << err);
      CHECK(err.empty());
    }
  }
}

TEST_CASE_METHOD(palace::test::PerRankTempDir, "Schema Validation - Config with Comments",
                 "[schema][Serial]")
{
  // Test that preprocessing (comment stripping) works with schema validation.
  auto temp_path = temp_dir / "palace_test_comments.json";
  {
    std::ofstream f(temp_path);
    f << R"({
      // C++ style comment
      "Problem": { "Type": "Eigenmode" },
      /* C style comment */
      "Model": { "Mesh": "test.msh" },
      "Domains": { "Materials": [{ "Attributes": [1] }] },
      "Boundaries": {},
      "Solver": { "Eigenmode": { "Target": 1.0 } }
    })";
  }

  std::stringstream buffer = PreprocessFile(temp_path.c_str());
  json config;
  REQUIRE_NOTHROW(config = json::parse(buffer));

  std::string err = ValidateConfig(config);
  CHECK(err.empty());
}

TEST_CASE("Schema Validation - Invalid Config", "[schema][Serial]")
{

  SECTION("Missing required field")
  {
    json config = {{"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};
    // Missing "Problem" which is required.

    std::string err = ValidateConfig(config);
    CHECK(!err.empty());
  }

  SECTION("Invalid enum value")
  {
    json config = {{"Problem", {{"Type", "InvalidType"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    std::string err = ValidateConfig(config);
    CHECK(!err.empty());
  }

  SECTION("Additional root section not allowed")
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()},
                   {"UnknownSection", {}}};

    std::string err = ValidateConfig(config);
    CHECK(!err.empty());
  }

  SECTION("Problem.Type requires matching Solver section")
  {
    // Driven type requires Solver.Driven section
    json driven_missing = {{"Problem", {{"Type", "Driven"}}},
                           {"Model", {{"Mesh", "test.msh"}}},
                           {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                           {"Boundaries", json::object()},
                           {"Solver", {{"Linear", {}}}}};
    CHECK(!ValidateConfig(driven_missing).empty());

    // Eigenmode type requires Solver.Eigenmode section
    json eigen_missing = {{"Problem", {{"Type", "Eigenmode"}}},
                          {"Model", {{"Mesh", "test.msh"}}},
                          {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                          {"Boundaries", json::object()},
                          {"Solver", {{"Linear", {}}}}};
    CHECK(!ValidateConfig(eigen_missing).empty());

    // Transient type requires Solver.Transient section
    json transient_missing = {{"Problem", {{"Type", "Transient"}}},
                              {"Model", {{"Mesh", "test.msh"}}},
                              {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                              {"Boundaries", json::object()},
                              {"Solver", {{"Linear", {}}}}};
    CHECK(!ValidateConfig(transient_missing).empty());

    // BoundaryMode type requires Solver.BoundaryMode section.
    json boundarymode_missing = {{"Problem", {{"Type", "BoundaryMode"}}},
                                 {"Model", {{"Mesh", "test.msh"}}},
                                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                                 {"Boundaries", json::object()},
                                 {"Solver", {{"Linear", {}}}}};
    CHECK(!ValidateConfig(boundarymode_missing).empty());

    // Electrostatic and Magnetostatic don't require matching sections (have defaults)
    json electro_ok = {{"Problem", {{"Type", "Electrostatic"}}},
                       {"Model", {{"Mesh", "test.msh"}}},
                       {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                       {"Boundaries", json::object()},
                       {"Solver", json::object()}};
    CHECK(ValidateConfig(electro_ok).empty());

    json magneto_ok = {{"Problem", {{"Type", "Magnetostatic"}}},
                       {"Model", {{"Mesh", "test.msh"}}},
                       {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                       {"Boundaries", json::object()},
                       {"Solver", json::object()}};
    CHECK(ValidateConfig(magneto_ok).empty());
  }
}

TEST_CASE("Schema Validation - Linear Solver Types", "[schema][Serial]")
{
  for (const char *type : {"AMS", "BoomerAMG", "SuperLU", "STRUMPACK", "STRUMPACK-MP",
                           "MUMPS", "Jacobi", "cuDSS"})
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Linear", {{"Type", type}}}}}};
    INFO("Linear.Type = " << type);
    std::string err = ValidateConfig(config);
    CHECK(err.empty());
  }
}

TEST_CASE("Schema Validation - Sub-schema by Key", "[schema][Serial]")
{

  SECTION("Valid LumpedPort")
  {
    json port = {{"Index", 1}, {"Attributes", {1, 2}}, {"R", 50.0}};
    std::string err = ValidateConfig(port, "LumpedPort");
    INFO("Error: " << err);
    CHECK(err.empty());
  }

  SECTION("Valid LumpedPort with optional fields")
  {
    json port = {{"Index", 1}, {"Attributes", {1}}, {"R", 50.0},
                 {"L", 1e-9},  {"C", 1e-12},        {"Excitation", true}};
    std::string err = ValidateConfig(port, "LumpedPort");
    INFO("Error: " << err);
    CHECK(err.empty());
  }

  SECTION("Invalid LumpedPort - negative Index")
  {
    json port = {{"Index", -1}, {"Attributes", {1}}};
    std::string err = ValidateConfig(port, "LumpedPort");
    CHECK(!err.empty());
  }

  SECTION("Invalid WavePort - negative Index")
  {
    json port = {{"Index", -1}, {"Attributes", {1}}};
    std::string err = ValidateConfig(port, "WavePort");
    CHECK(!err.empty());
  }

  SECTION("Invalid postprocessing Impedance and Voltage - zero Index")
  {
    for (const auto *key : {"Impedance", "Voltage"})
    {
      json boundaries = {
          {"Postprocessing",
           {{key, json::array({{{"Index", 1}, {"VoltageAttributes", {1}}}})}}}};
      CHECK(ValidateConfig(boundaries, "Boundaries").empty());
      boundaries["Postprocessing"][key][0]["Index"] = 0;
      CHECK(!ValidateConfig(boundaries, "Boundaries").empty());
    }
  }

  SECTION("RationalImpedance polynomials require a nonzero coefficient")
  {
    json impedance = {
        {"Attributes", {1}}, {"Numerator", {1.0, 0.0}}, {"Denominator", {0.0, 2.0}}};
    CHECK(ValidateConfig(impedance, "RationalImpedance").empty());

    for (const char *polynomial : {"Numerator", "Denominator"})
    {
      CAPTURE(polynomial);
      for (const json &zeros : {json{0, 0}, json{0.0, 0.0}})
      {
        CAPTURE(zeros);
        impedance[polynomial] = zeros;
        CHECK(!ValidateConfig(impedance, "RationalImpedance").empty());
        impedance[polynomial] = {1.0};
      }
    }
  }

  SECTION("Refinement MinElementSize is a non-negative length")
  {
    json refinement = {{"MaxIts", 4}, {"MinElementSize", 0.02}};
    CHECK(ValidateConfig(refinement, "Refinement").empty());
    refinement["MinElementSize"] = 0.0;
    CHECK(ValidateConfig(refinement, "Refinement").empty());
    refinement["MinElementSize"] = -0.02;
    CHECK(!ValidateConfig(refinement, "Refinement").empty());
    refinement["MinElementSize"] = "20nm";
    CHECK(!ValidateConfig(refinement, "Refinement").empty());
  }

  SECTION("Invalid Direction strings")
  {
    std::vector<std::string> invalid_dirs = {"a",  "+a", "-a",  "xx", "~x",
                                             "x+", "xy", "xyz", "abc"};
    for (const auto &dir : invalid_dirs)
    {
      json port = {{"Index", 1}, {"Attributes", {1}}, {"Direction", dir}};
      std::string err = ValidateConfig(port, "LumpedPort");
      INFO("Direction: " << dir);
      CHECK(!err.empty());
    }
  }

  SECTION("SurfaceCurrent InactiveMode enum")
  {
    // Valid values are the enumerated modes; anything else is rejected by the schema.
    json open = {
        {"Index", 1}, {"Attributes", {1}}, {"Direction", "+X"}, {"InactiveMode", "Open"}};
    CHECK(ValidateConfig(open, "SurfaceCurrent").empty());
    json shorted = {
        {"Index", 1}, {"Attributes", {1}}, {"Direction", "+X"}, {"InactiveMode", "Short"}};
    CHECK(ValidateConfig(shorted, "SurfaceCurrent").empty());
    json invalid = {{"Index", 1},
                    {"Attributes", {1}},
                    {"Direction", "+X"},
                    {"InactiveMode", "Floating"}};
    CHECK(!ValidateConfig(invalid, "SurfaceCurrent").empty());
  }

  SECTION("Magnetostatic InactivePorts enum")
  {
    CHECK(ValidateConfig(json{{"InactivePorts", "Open"}}, "Magnetostatic").empty());
    CHECK(ValidateConfig(json{{"InactivePorts", "Short"}}, "Magnetostatic").empty());
    CHECK(!ValidateConfig(json{{"InactivePorts", "Floating"}}, "Magnetostatic").empty());
  }

  SECTION("SurfaceCurrent Aperture has Attributes and Cartesian Direction")
  {
    json current = {{"Index", 1},
                    {"Attributes", {1}},
                    {"Direction", "+X"},
                    {"Aperture", {{"Attributes", {2, 3}}, {"Direction", "+Z"}}}};
    CHECK(ValidateConfig(current, "SurfaceCurrent").empty());

    current["Aperture"]["Direction"] = {0.0, 1.0, 1.0};
    CHECK(ValidateConfig(current, "SurfaceCurrent").empty());
    current["Aperture"]["Direction"] = "+R";
    CHECK(!ValidateConfig(current, "SurfaceCurrent").empty());

    current["Aperture"] = {{"Attributes", {2}}};
    CHECK(!ValidateConfig(current, "SurfaceCurrent").empty());
    current["Aperture"] = {{"Direction", "+Z"}};
    CHECK(!ValidateConfig(current, "SurfaceCurrent").empty());

    current.erase("Aperture");
    current["ApertureAttributes"] = {2};
    CHECK(!ValidateConfig(current, "SurfaceCurrent").empty());
  }

  SECTION("SurfaceCurrent multielement apertures are element-owned")
  {
    json current = {
        {"Index", 1},
        {"Elements",
         json::array(
             {{{"Attributes", {1}},
               {"Direction", "+X"},
               {"Aperture", {{"Attributes", {3}}, {"Direction", "+Z"}}}},
              {{"Attributes", {2}},
               {"Direction", "-X"},
               {"Aperture", {{"Attributes", {4}}, {"Direction", {0.0, 0.0, -1.0}}}}}})}};
    CHECK(ValidateConfig(current, "SurfaceCurrent").empty());

    current["Aperture"] = {{"Attributes", {5}}, {"Direction", "+Z"}};
    CHECK(!ValidateConfig(current, "SurfaceCurrent").empty());

    json lumped = {
        {"Index", 1},
        {"Elements",
         json::array({{{"Attributes", {1}},
                       {"Direction", "+X"},
                       {"Aperture", {{"Attributes", {2}}, {"Direction", "+Z"}}}}})}};
    CHECK(!ValidateConfig(lumped, "LumpedPort").empty());
  }

  SECTION("CurrentDipole rejects cylindrical R direction")
  {
    // CurrentDipole only allows Cartesian directions (X/Y/Z), not cylindrical R.
    // This is enforced by schema enum, not C++ code.
    std::vector<std::string> invalid_dirs = {"R", "+R", "-R", "r", "+r", "-r"};
    for (const auto &dir : invalid_dirs)
    {
      json dipole = {
          {"Index", 1}, {"Moment", 1.0}, {"Center", {0, 0, 0}}, {"Direction", dir}};
      std::string err = ValidateConfig(dipole, "CurrentDipole");
      INFO("Direction: " << dir);
      CHECK(!err.empty());
    }

    // Verify Cartesian directions work.
    json dipole_x = {
        {"Index", 1}, {"Moment", 1.0}, {"Center", {0, 0, 0}}, {"Direction", "+X"}};
    std::string err = ValidateConfig(dipole_x, "CurrentDipole");
    INFO("Error: " << err);
    CHECK(err.empty());
  }

  SECTION("Sensitivity")
  {
    CHECK(ValidateConfig({{"Velocities", "velocities.csv"}}, "Sensitivity").empty());
    CHECK(ValidateConfig(json::object(), "Sensitivity").empty());

    // The velocities are the path of a table, and there are no other keys.
    CHECK(!ValidateConfig({{"Velocities", 1}}, "Sensitivity").empty());
    CHECK(!ValidateConfig({{"MaterialProperties", true}}, "Sensitivity").empty());
  }

  SECTION("Valid Material")
  {
    json mat = {{"Attributes", {1}}, {"Permittivity", 2.0}};
    std::string err = ValidateConfig(mat, "Materials");
    INFO("Error: " << err);
    CHECK(err.empty());
  }

  SECTION("Interface ownership is explicit and complete")
  {
    json dielectric = {
        {"Index", 1},          {"Attributes", {4}},  {"Thickness", .002},
        {"Permittivity", 4.0}, {"Type", "SA"},       {"OwnershipDataFile", "ownership.csv"},
        {"OwnershipGroup", 0}, {"OwnershipSlot", 0}, {"OwnershipQuadratureOrder", 20}};
    CHECK(ValidateConfig(dielectric, "Dielectric").empty());
    for (const auto *key : {"OwnershipDataFile", "OwnershipGroup", "OwnershipSlot",
                            "OwnershipQuadratureOrder", "Type"})
    {
      auto bad = dielectric;
      bad.erase(key);
      CHECK(!ValidateConfig(bad, "Dielectric").empty());
    }
    auto bad = dielectric;
    bad["OwnershipDataFile"] = "";
    CHECK(!ValidateConfig(bad, "Dielectric").empty());
    bad = dielectric;
    bad["OwnershipGroup"] = -1;
    CHECK(!ValidateConfig(bad, "Dielectric").empty());
    bad = dielectric;
    bad["OwnershipSlot"] = 0.5;
    CHECK(!ValidateConfig(bad, "Dielectric").empty());
    bad = dielectric;
    bad["OwnershipQuadratureOrder"] = 101;
    CHECK(!ValidateConfig(bad, "Dielectric").empty());
    bad = dielectric;
    bad["Type"] = "Default";
    CHECK(!ValidateConfig(bad, "Dielectric").empty());
  }

  SECTION("Dielectric edge diagnostics require attributes and distances together")
  {
    json dielectric = {{"Index", 1},
                       {"Attributes", {4}},
                       {"Thickness", 2.0e-3},
                       {"Permittivity", 4.0},
                       {"EdgeAttributes", {1, 2}},
                       {"EdgeExcludeAttributes", {5, 6}},
                       {"EdgeDistances", {0.5, 1.0}},
                       {"EdgeDistanceSmoothing", 0.2},
                       {"LocalizeEdgeEnergy", true},
                       {"EdgeFrameNormal", {0.0, 1.0, 0.0}},
                       {"EdgeRefinement",
                        {{"Radius", 0.5},
                         {"ElementsPerRadius", 3},
                         {"OuterRadiusFactor", 2.0},
                         {"CoreIndicatorWeight", 0.0}}},
                       {"FluxRecovery", true}};
    CHECK(ValidateConfig(dielectric, "Dielectric").empty());

    auto automatic = dielectric;
    automatic.erase("EdgeAttributes");
    automatic.erase("EdgeFrameNormal");
    automatic["AutomaticEdges"] = true;
    automatic["Type"] = "SA";
    CHECK(ValidateConfig(automatic, "Dielectric").empty());

    auto automatic_without_distances = automatic;
    automatic_without_distances.erase("EdgeDistances");
    CHECK(!ValidateConfig(automatic_without_distances, "Dielectric").empty());

    auto automatic_default_type = automatic;
    automatic_default_type["Type"] = "Default";
    CHECK(!ValidateConfig(automatic_default_type, "Dielectric").empty());

    auto mixed_edge_sources = dielectric;
    mixed_edge_sources["AutomaticEdges"] = true;
    mixed_edge_sources["Type"] = "SA";
    CHECK(!ValidateConfig(mixed_edge_sources, "Dielectric").empty());

    auto explicit_manual = dielectric;
    explicit_manual["AutomaticEdges"] = false;
    CHECK(ValidateConfig(explicit_manual, "Dielectric").empty());

    auto missing_distances = dielectric;
    missing_distances.erase("EdgeDistances");
    CHECK(!ValidateConfig(missing_distances, "Dielectric").empty());

    auto missing_attributes = dielectric;
    missing_attributes.erase("EdgeAttributes");
    CHECK(!ValidateConfig(missing_attributes, "Dielectric").empty());

    auto exclusions_without_distances = dielectric;
    exclusions_without_distances.erase("EdgeDistances");
    CHECK(!ValidateConfig(exclusions_without_distances, "Dielectric").empty());

    auto duplicate_distances = dielectric;
    duplicate_distances["EdgeDistances"] = {0.5, 0.5};
    CHECK(!ValidateConfig(duplicate_distances, "Dielectric").empty());

    auto negative_smoothing = dielectric;
    negative_smoothing["EdgeDistanceSmoothing"] = -0.1;
    CHECK(!ValidateConfig(negative_smoothing, "Dielectric").empty());

    auto excessive_smoothing = dielectric;
    excessive_smoothing["EdgeDistanceSmoothing"] = 1.0;
    CHECK(!ValidateConfig(excessive_smoothing, "Dielectric").empty());

    json smoothing_without_edges = {{"Index", 1},
                                    {"Attributes", {4}},
                                    {"Thickness", 2.0e-3},
                                    {"Permittivity", 4.0},
                                    {"EdgeDistanceSmoothing", 0.2}};
    CHECK(!ValidateConfig(smoothing_without_edges, "Dielectric").empty());

    json localization_without_edges = {{"Index", 1},
                                       {"Attributes", {4}},
                                       {"Thickness", 2.0e-3},
                                       {"Permittivity", 4.0},
                                       {"LocalizeEdgeEnergy", true}};
    CHECK(!ValidateConfig(localization_without_edges, "Dielectric").empty());

    auto localization_without_normal = dielectric;
    localization_without_normal.erase("EdgeFrameNormal");
    CHECK(!ValidateConfig(localization_without_normal, "Dielectric").empty());

    auto zero_normal = dielectric;
    zero_normal["EdgeFrameNormal"] = {0.0, 0.0, 0.0};
    CHECK(ValidateConfig(zero_normal, "Dielectric").empty());
    CHECK_THROWS(config::InterfaceDielectricData(zero_normal));

    auto wrong_size_normal = dielectric;
    wrong_size_normal["EdgeFrameNormal"] = {0.0, 1.0};
    CHECK(!ValidateConfig(wrong_size_normal, "Dielectric").empty());

    auto zero_refinement_radius = dielectric;
    zero_refinement_radius["EdgeRefinement"]["Radius"] = 0.0;
    CHECK(!ValidateConfig(zero_refinement_radius, "Dielectric").empty());

    auto zero_elements_per_radius = dielectric;
    zero_elements_per_radius["EdgeRefinement"]["ElementsPerRadius"] = 0;
    CHECK(!ValidateConfig(zero_elements_per_radius, "Dielectric").empty());

    auto small_outer_radius = dielectric;
    small_outer_radius["EdgeRefinement"]["OuterRadiusFactor"] = 0.5;
    CHECK(!ValidateConfig(small_outer_radius, "Dielectric").empty());

    auto invalid_core_weight = dielectric;
    invalid_core_weight["EdgeRefinement"]["CoreIndicatorWeight"] = 1.1;
    CHECK(!ValidateConfig(invalid_core_weight, "Dielectric").empty());

    json refinement_without_edges = {
        {"Index", 1},
        {"Attributes", {4}},
        {"Thickness", 2.0e-3},
        {"Permittivity", 4.0},
        {"EdgeRefinement", {{"Radius", 0.5}, {"ElementsPerRadius", 3}}}};
    CHECK(!ValidateConfig(refinement_without_edges, "Dielectric").empty());

    json recovery_without_edges = {{"Index", 1},          {"Attributes", {4}},
                                   {"Type", "MA"},        {"Thickness", 2.0e-3},
                                   {"Permittivity", 4.0}, {"FluxRecovery", true}};
    CHECK(ValidateConfig(recovery_without_edges, "Dielectric").empty());
  }

  SECTION("Invalid Material - bad Permittivity type")
  {
    json mat = {{"Attributes", {1}}, {"Permittivity", "not a number"}};
    std::string err = ValidateConfig(mat, "Materials");
    CHECK(!err.empty());
  }

  SECTION("Valid WavePort")
  {
    json port = {{"Index", 1}, {"Attributes", {1}}, {"Mode", 2}};
    std::string err = ValidateConfig(port, "WavePort");
    INFO("Error: " << err);
    CHECK(err.empty());
  }

  SECTION("Wrong key - LumpedPort validated as WavePort")
  {
    // LumpedPort has R/L/C which WavePort doesn't allow.
    json port = {{"Index", 1}, {"Attributes", {1}}, {"R", 50.0}};
    std::string err = ValidateConfig(port, "WavePort");
    CHECK(!err.empty());
  }

  SECTION("Wrong key - WavePort validated as LumpedPort")
  {
    // WavePort has Mode which LumpedPort doesn't have.
    json port = {{"Index", 1}, {"Attributes", {1}}, {"Mode", 2}};
    std::string err = ValidateConfig(port, "LumpedPort");
    CHECK(!err.empty());
  }

  SECTION("Nonexistent schema key")
  {
    json data = {{"Index", 1}};
    std::string err = ValidateConfig(data, "NonexistentKey");
    CHECK(!err.empty());
    CHECK(err.find("not found") != std::string::npos);
  }

  SECTION("Ambiguous schema key")
  {
    // "Postprocessing" exists in both the Boundaries and Domains scopes.
    json data = {{"Index", 1}};
    std::string err = ValidateConfig(data, "Postprocessing");
    CHECK(!err.empty());
    CHECK(err.find("not found") != std::string::npos);
  }
}

TEST_CASE("Schema Validation - Empty Arrays", "[schema][Serial]")
{
  // A list which needs an entry rejects [], an optional list accepts it as no entries.
  SECTION("Arrays of entries")
  {
    const std::vector<std::tuple<std::string, std::string, json, bool>> arrays = {
        {"Boundaries", "/Terminal", {{"Index", 1}, {"Attributes", {1}}}, false},
        {"Domains", "/Materials", {{"Attributes", {1}}}, false},
        {"Boundaries",
         "/LumpedPort",
         {{"Index", 1}, {"Attributes", {1}}, {"R", 50.0}, {"Direction", "+X"}},
         true},
        {"Boundaries",
         "/Postprocessing/SurfaceFlux",
         {{"Index", 1}, {"Attributes", {1}}, {"Type", "Electric"}},
         true},
        {"Driven", "/Samples", {{"Type", "Point"}, {"Freq", {1.0}}}, true}};
    for (const auto &[key, pointer, entry, empty_valid] : arrays)
    {
      INFO(key << pointer);
      json config = json::object();
      config[json::json_pointer(pointer)] = json::array({entry});
      CHECK(ValidateConfig(config, key).empty());
      config[json::json_pointer(pointer)] = json::array();
      CHECK(ValidateConfig(config, key).empty() == empty_valid);
    }
  }

  SECTION("Lumped port elements")
  {
    json boundaries = {{"LumpedPort",
                        {{{"Index", 1},
                          {"R", 50.0},
                          {"Elements", {{{"Attributes", {1}}, {"Direction", "+X"}}}}}}}};
    CHECK(ValidateConfig(boundaries, "Boundaries").empty());
    boundaries["LumpedPort"][0]["Elements"] = json::array();
    CHECK(!ValidateConfig(boundaries, "Boundaries").empty());
  }

  SECTION("Flux amounts")
  {
    json boundaries = {{"FluxLoop",
                        {{{"Index", 1},
                          {"FilmAttributes", {1}},
                          {"HoleAttributes", {2}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"}}}}};
    CHECK(ValidateConfig(boundaries, "Boundaries").empty());
    boundaries["FluxLoop"][0]["FluxAmounts"] = json::array();
    CHECK(!ValidateConfig(boundaries, "Boundaries").empty());
  }

  SECTION("Path lengths")
  {
    const json a = {0.0, 0.0, 0.0}, b = {1.0, 0.0, 0.0};
    for (const auto *key : {"Impedance", "Voltage"})
    {
      json boundaries = {
          {"Postprocessing", {{key, {{{"Index", 1}, {"VoltagePath", {a, b}}}}}}}};
      CHECK(ValidateConfig(boundaries, "Boundaries").empty());
      boundaries["Postprocessing"][key][0]["VoltagePath"] = {a};
      CHECK(!ValidateConfig(boundaries, "Boundaries").empty());
      boundaries["Postprocessing"][key][0]["VoltagePath"] = json::array();
      CHECK(!ValidateConfig(boundaries, "Boundaries").empty());
    }
    json boundaries = {{"Postprocessing",
                        {{"Impedance",
                          {{{"Index", 1},
                            {"VoltagePath", {a, b}},
                            {"CurrentPath", {a, b, {0.0, 1.0, 0.0}}}}}}}}};
    CHECK(ValidateConfig(boundaries, "Boundaries").empty());
    boundaries["Postprocessing"]["Impedance"][0]["CurrentPath"] = {a, b};
    CHECK(!ValidateConfig(boundaries, "Boundaries").empty());
    json port = {
        {"WavePort", {{{"Index", 1}, {"Attributes", {1}}, {"VoltagePath", {a, b}}}}}};
    CHECK(ValidateConfig(port, "Boundaries").empty());
    port["WavePort"][0]["VoltagePath"] = {a};
    CHECK(!ValidateConfig(port, "Boundaries").empty());
  }
}

TEST_CASE("Schema Validation - Array Type Checks", "[schema][Serial]")
{

  SECTION("FloquetWaveVector must be array")
  {
    // Valid: array
    json periodic_valid = {{"FloquetWaveVector", {1.0, 0.0, 0.0}},
                           {"BoundaryPairs",
                            {{{"DonorAttributes", {1}},
                              {"ReceiverAttributes", {2}},
                              {"Translation", {1, 0, 0}}}}}};
    std::string err = ValidateConfig(periodic_valid, "Periodic");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Invalid: not an array
    json periodic_invalid = {{"FloquetWaveVector", "not an array"},
                             {"BoundaryPairs",
                              {{{"DonorAttributes", {1}},
                                {"ReceiverAttributes", {2}},
                                {"Translation", {1, 0, 0}}}}}};
    err = ValidateConfig(periodic_invalid, "Periodic");
    CHECK(!err.empty());
  }

  SECTION("BoundaryPairs must be array")
  {
    // Invalid: not an array
    json periodic_invalid = {{"BoundaryPairs", "not an array"}};
    std::string err = ValidateConfig(periodic_invalid, "Periodic");
    CHECK(!err.empty());
  }

  SECTION("Translation must be array")
  {
    // Valid: array
    json periodic_valid = {{"BoundaryPairs",
                            {{{"DonorAttributes", {1}},
                              {"ReceiverAttributes", {2}},
                              {"Translation", {1, 0, 0}}}}}};
    std::string err = ValidateConfig(periodic_valid, "Periodic");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Invalid: not an array
    json periodic_invalid = {{"BoundaryPairs",
                              {{{"DonorAttributes", {1}},
                                {"ReceiverAttributes", {2}},
                                {"Translation", "not array"}}}}};
    err = ValidateConfig(periodic_invalid, "Periodic");
    CHECK(!err.empty());
  }

  SECTION("AffineTransformation must be array")
  {
    // Valid: 16-element array (4x4 matrix)
    json periodic_valid = {
        {"BoundaryPairs",
         {{{"DonorAttributes", {1}},
           {"ReceiverAttributes", {2}},
           {"AffineTransformation", {1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1}}}}}};
    std::string err = ValidateConfig(periodic_valid, "Periodic");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Invalid: not an array
    json periodic_invalid = {{"BoundaryPairs",
                              {{{"DonorAttributes", {1}},
                                {"ReceiverAttributes", {2}},
                                {"AffineTransformation", "not array"}}}}};
    err = ValidateConfig(periodic_invalid, "Periodic");
    CHECK(!err.empty());
  }

  SECTION("ThetaPhis must be array of arrays")
  {
    // Valid: array of [theta, phi] pairs
    json farfield_valid = {{"Attributes", {1}}, {"ThetaPhis", {{0.0, 0.0}, {90.0, 45.0}}}};
    std::string err = ValidateConfig(farfield_valid, "FarField");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Invalid: not an array
    json farfield_invalid = {{"Attributes", {1}}, {"ThetaPhis", "not array"}};
    err = ValidateConfig(farfield_invalid, "FarField");
    CHECK(!err.empty());

    // Invalid: array but inner elements not arrays
    json farfield_invalid2 = {{"Attributes", {1}}, {"ThetaPhis", {1.0, 2.0}}};
    err = ValidateConfig(farfield_invalid2, "FarField");
    CHECK(!err.empty());
  }
}

TEST_CASE_METHOD(palace::test::PerRankTempDir, "Schema Validation - Range Expansion",
                 "[schema][Serial]")
{
  // Test that integer range syntax (e.g., 1-5) is expanded before validation.
  auto temp_path = temp_dir / "palace_test_range.json";
  {
    std::ofstream f(temp_path);
    f << R"({
      "Problem": { "Type": "Eigenmode" },
      "Model": { "Mesh": "test.msh" },
      "Domains": { "Materials": [{ "Attributes": [1-3, 5, 7-9] }] },
      "Boundaries": {},
      "Solver": { "Eigenmode": { "Target": 1.0 } }
    })";
  }

  std::stringstream buffer = PreprocessFile(temp_path.c_str());
  json config = json::parse(buffer);

  // Verify range expansion worked.
  auto attrs = config["Domains"]["Materials"][0]["Attributes"];
  CHECK(attrs == json({1, 2, 3, 5, 7, 8, 9}));

  // Verify schema validation passes.
  std::string err = ValidateConfig(config);
  CHECK(err.empty());
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "Schema Validation - Range Expansion Strings", "[schema][Serial]")
{
  // Brackets inside strings (e.g. file paths) are not integer arrays and must pass through
  // unchanged, including after an escaped quote, while real arrays still expand.
  auto temp_path = temp_dir / "palace_test_range_strings.json";
  {
    std::ofstream f(temp_path);
    f << R"({
      "Problem": { "Type": "Eigenmode", "Output": "postpro/run[2024-09]\"[1-2]\"" },
      "Model": { "Mesh": "mesh[1-3].msh" },
      "Domains": { "Materials": [{ "Attributes": [1-3] }] },
      "Boundaries": {},
      "Solver": { "Eigenmode": { "Target": 1.0 } }
    })";
  }

  std::stringstream buffer = PreprocessFile(temp_path.c_str());
  json config = json::parse(buffer);
  CHECK(config["Model"]["Mesh"] == "mesh[1-3].msh");
  CHECK(config["Problem"]["Output"] == "postpro/run[2024-09]\"[1-2]\"");
  CHECK(config["Domains"]["Materials"][0]["Attributes"] == json({1, 2, 3}));
}

TEST_CASE("Schema Validation - Required Field Checks", "[schema][Serial]")
{

  SECTION("Periodic BoundaryPairs requires DonorAttributes and ReceiverAttributes")
  {
    // Valid: both present
    json periodic_valid = {{"BoundaryPairs",
                            {{{"DonorAttributes", {1}},
                              {"ReceiverAttributes", {2}},
                              {"Translation", {1, 0, 0}}}}}};
    std::string err = ValidateConfig(periodic_valid, "Periodic");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Invalid: missing DonorAttributes
    json periodic_no_donor = {
        {"BoundaryPairs", {{{"ReceiverAttributes", {2}}, {"Translation", {1, 0, 0}}}}}};
    err = ValidateConfig(periodic_no_donor, "Periodic");
    CHECK(!err.empty());

    // Invalid: missing ReceiverAttributes
    json periodic_no_receiver = {
        {"BoundaryPairs", {{{"DonorAttributes", {1}}, {"Translation", {1, 0, 0}}}}}};
    err = ValidateConfig(periodic_no_receiver, "Periodic");
    CHECK(!err.empty());
  }

  SECTION("LumpedPort requires either Attributes or Elements")
  {
    // Valid: with Attributes
    json port_attrs = {{"Index", 1}, {"Attributes", {1}}, {"Direction", "+X"}};
    std::string err = ValidateConfig(port_attrs, "LumpedPort");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Valid: with Elements
    json port_elems = {{"Index", 1},
                       {"Elements", {{{"Attributes", {1}}, {"Direction", "+X"}}}}};
    err = ValidateConfig(port_elems, "LumpedPort");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Invalid: neither Attributes nor Elements
    json port_neither = {{"Index", 1}, {"R", 50.0}};
    err = ValidateConfig(port_neither, "LumpedPort");
    CHECK(!err.empty());
  }

  SECTION("SurfaceCurrent requires either Attributes or Elements")
  {
    // Valid: with Attributes
    json current_attrs = {{"Index", 1}, {"Attributes", {1}}, {"Direction", "+X"}};
    std::string err = ValidateConfig(current_attrs, "SurfaceCurrent");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Valid: with Elements
    json current_elems = {{"Index", 1},
                          {"Elements", {{{"Attributes", {1}}, {"Direction", "+X"}}}}};
    err = ValidateConfig(current_elems, "SurfaceCurrent");
    INFO("Error: " << err);
    CHECK(err.empty());

    // Invalid: neither Attributes nor Elements
    json current_neither = {{"Index", 1}};
    err = ValidateConfig(current_neither, "SurfaceCurrent");
    CHECK(!err.empty());
  }
}

TEST_CASE("Schema Validation - Mutual Exclusion", "[schema][Serial]")
{

  SECTION("PEC and Ground are mutually exclusive")
  {
    // Valid: only PEC
    json boundaries_pec = {{"PEC", {{"Attributes", {1}}}}};
    std::string err = ValidateConfig(boundaries_pec, "Boundaries");
    CHECK(err.empty());

    // Valid: only Ground
    json boundaries_ground = {{"Ground", {{"Attributes", {1}}}}};
    err = ValidateConfig(boundaries_ground, "Boundaries");
    CHECK(err.empty());

    // Invalid: both PEC and Ground
    json boundaries_both = {{"PEC", {{"Attributes", {1}}}},
                            {"Ground", {{"Attributes", {2}}}}};
    err = ValidateConfig(boundaries_both, "Boundaries");
    CHECK(!err.empty());
  }

  SECTION("PMC and ZeroCharge are mutually exclusive")
  {
    // Valid: only PMC
    json boundaries_pmc = {{"PMC", {{"Attributes", {1}}}}};
    std::string err = ValidateConfig(boundaries_pmc, "Boundaries");
    CHECK(err.empty());

    // Valid: only ZeroCharge
    json boundaries_zeroq = {{"ZeroCharge", {{"Attributes", {1}}}}};
    err = ValidateConfig(boundaries_zeroq, "Boundaries");
    CHECK(err.empty());

    // Invalid: both PMC and ZeroCharge
    json boundaries_both = {{"PMC", {{"Attributes", {1}}}},
                            {"ZeroCharge", {{"Attributes", {2}}}}};
    err = ValidateConfig(boundaries_both, "Boundaries");
    CHECK(!err.empty());
  }
}

TEST_CASE("Schema Validation - Error Message Format", "[schema][Serial]")
{

  SECTION("Invalid enum value shows valid options")
  {
    json config = {{"Problem", {{"Type", "InvalidType"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    std::string err = ValidateConfig(config);
    CHECK(err.find("[\"Problem\"][\"Type\"]") != std::string::npos);
    CHECK(err.find("valid values: \"Eigenmode\", \"Driven\", \"Transient\", "
                   "\"Electrostatic\", \"Magnetostatic\", \"BoundaryMode\"") !=
          std::string::npos);
    CHECK(err.find("Did you mean") == std::string::npos);
  }

  SECTION("Enum value with incorrect case suggests canonical spelling")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Linear", {{"Type", "superlu"}}}}}};

    std::string err = ValidateConfig(config);
    INFO(err);
    CHECK(err.find("At [\"Solver\"][\"Linear\"][\"Type\"]: invalid value \"superlu\"") !=
          std::string::npos);
    CHECK(err.find("Did you mean \"SuperLU\"?") != std::string::npos);
    CHECK(err.find("case#") == std::string::npos);
    CHECK(err.find("valid values: \"Default\", \"AMS\", \"BoomerAMG\", \"MUMPS\", "
                   "\"SuperLU\", \"STRUMPACK\", \"STRUMPACK-MP\", \"Jacobi\", "
                   "\"cuDSS\"") != std::string::npos);
  }

  SECTION("Enum lookup follows object alternatives at the exact instance path")
  {
    json config = {{"Problem", {{"Type", "Driven"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Driven",
                      {{"Samples",
                        {{{"Type", "linear"},
                          {"MinFreq", 1.0},
                          {"MaxFreq", 2.0},
                          {"NSample", 2}}}}}}}}};

    std::string err = ValidateConfig(config);
    INFO(err);
    const std::string enum_error =
        "At [\"Solver\"][\"Driven\"][\"Samples\"][0][\"Type\"]: invalid value "
        "\"linear\"; valid values: \"Point\", \"Linear\", \"Log\". Did you mean "
        "\"Linear\"?";
    const auto enum_error_pos = err.find(enum_error);
    REQUIRE(enum_error_pos != std::string::npos);
    CHECK(err.find(enum_error, enum_error_pos + enum_error.size()) == std::string::npos);
    CHECK(err.find("\"SuperLU\"") == std::string::npos);
  }

  SECTION("Enum lookup recurses through nested arrays and references")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries",
                    {{"LumpedPort",
                      {{{"Index", 1},
                        {"Elements",
                         {{{"Attributes", {1}},
                           {"Direction", {1.0, 0.0, 0.0}},
                           {"CoordinateSystem", "cylindrical"}}}}}}}}},
                   {"Solver", json::object()}};

    std::string err = ValidateConfig(config);
    INFO(err);
    CHECK(err.find("[\"Boundaries\"][\"LumpedPort\"][0][\"Elements\"][0]"
                   "[\"CoordinateSystem\"]") != std::string::npos);
    CHECK(err.find("valid values: \"Cartesian\", \"Cylindrical\"") != std::string::npos);
    CHECK(err.find("Did you mean \"Cylindrical\"?") != std::string::npos);
    CHECK(err.find("\"Open\"") == std::string::npos);
  }

  SECTION("Enum lookup resolves references within anyOf")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains",
                    {{"Materials", {{{"Attributes", {1}}}}},
                     {"CurrentDipole",
                      {{{"Index", 1},
                        {"Moment", 1.0},
                        {"Center", {0.0, 0.0, 0.0}},
                        {"Direction", "BadDir"}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    std::string err = ValidateConfig(config);
    INFO(err);
    CHECK(err.find("[\"Domains\"][\"CurrentDipole\"][0][\"Direction\"]") !=
          std::string::npos);
    CHECK(err.find("valid values: \"X\", \"Y\", \"Z\"") != std::string::npos);
    CHECK(err.find("\"-z\"") != std::string::npos);
    CHECK(err.find("Did you mean") == std::string::npos);
  }

  SECTION("Invalid enum in nested array")
  {
    json config = {
        {"Problem", {{"Type", "Driven"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries",
         {{"LumpedPort", {{{"Index", 1}, {"Attributes", {1}}, {"Direction", "BadDir"}}}}}},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}}}};

    std::string err = ValidateConfig(config);
    // Direction uses anyOf (string enum or array), so error shows subschema failures.
    CHECK(err.find("[\"Boundaries\"][\"LumpedPort\"][0][\"Direction\"]") !=
          std::string::npos);
    CHECK(err.find("anyOf") != std::string::npos);
  }

  SECTION("Wrong type shows actual type")
  {
    json port = {{"Index", "not a number"}, {"Attributes", {1}}};
    std::string err = ValidateConfig(port, "LumpedPort");
    // LumpedPort.items is a oneOf over named variants, so the validator
    // reports a per-branch failure plus the oneOf wrapper. Check that the
    // underlying message is present rather than asserting an exact string.
    CHECK(err.find("[\"Index\"]") != std::string::npos);
    CHECK(err.find("unexpected instance type") != std::string::npos);
    CHECK(err.find("(got string)") != std::string::npos);
  }

  SECTION("Value below minimum")
  {
    json port = {{"Index", -1}, {"Attributes", {1}}};
    std::string err = ValidateConfig(port, "LumpedPort");
    CHECK(err.find("[\"Index\"]") != std::string::npos);
    CHECK(err.find("below or equals minimum of 0") != std::string::npos);
  }

  SECTION("Missing required field shows oneOf options")
  {
    json config = {
        {"Problem", {{"Type", "Driven"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", {{"LumpedPort", {{{"Index", 1}, {"R", 50.0}}}}}},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}}}};

    std::string err = ValidateConfig(config);
    CHECK(err ==
          "At [\"Boundaries\"][\"LumpedPort\"][0]: no subschema has succeeded, but one of "
          "them is required to validate. Type: oneOf, number of failed subschemas: 2\n"
          "At [\"Boundaries\"][\"LumpedPort\"][0]: [combination: oneOf / case#0] required "
          "property 'Attributes' not found in object\n"
          "At [\"Boundaries\"][\"LumpedPort\"][0]: [combination: oneOf / case#1] required "
          "property 'Elements' not found in object\n");
  }

  SECTION("Check oneOf child errors shown, if not oneOf + const enum replacement")
  {
    // LumpedPort requires either Attributes or Elements. Here oneOf is not just an enum
    // replacement.
    json config = {
        {"Problem", {{"Type", "Driven"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", {{"LumpedPort", {{{"Index", 1}, {"R", 50.0}}}}}},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}}}};

    std::string err = ValidateConfig(config);
    // Child branch errors for oneOf
    CHECK(err.find("case#0") != std::string::npos);
    CHECK(err.find("case#1") != std::string::npos);
    // Must NOT list "valid values:"
    CHECK(err.find("valid values:") == std::string::npos);
  }

  SECTION("Additional property in nested object not allowed")
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"UnknownField", 123}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};

    std::string err = ValidateConfig(config);
    CHECK(err.find("[\"Problem\"]") != std::string::npos);
    CHECK(err.find("UnknownField") != std::string::npos);
  }
}

TEST_CASE("Schema Validator Smoke Tests", "[schema][Serial]")
{
  SECTION("Electrostatic response correction")
  {
    json electrostatic = {{"ResponseCorrection",
                           {{"FabricatedMatrix", "fabricated.csv"},
                            {"ThinMatrix", "thin.csv"},
                            {"BasisPoints", "points.csv"},
                            {"Edges",
                             {{{"Origin", {1.0, 2.0, 0.0}},
                               {"AxisU", {1.0, 0.0, 0.0}},
                               {"AxisV", {0.0, 1.0, 0.0}}}}}}}};
    CHECK(ValidateConfig(electrostatic, "Electrostatic").empty());

    auto missing_edges = electrostatic;
    missing_edges["ResponseCorrection"].erase("Edges");
    CHECK(!ValidateConfig(missing_edges, "Electrostatic").empty());

    auto empty_edges = electrostatic;
    empty_edges["ResponseCorrection"]["Edges"] = json::array();
    CHECK(!ValidateConfig(empty_edges, "Electrostatic").empty());

    auto malformed_axis = electrostatic;
    malformed_axis["ResponseCorrection"]["Edges"][0]["AxisU"] = {1.0, 0.0};
    CHECK(!ValidateConfig(malformed_axis, "Electrostatic").empty());

    json modern = {{"ResponseCorrection",
                    {{"Models",
                      {{{"Index", 1},
                        {"FabricatedMatrix", "fabricated-domain.csv"},
                        {"ThinMatrix", "thin-domain.csv"},
                        {"FabricatedSurfaceMatrix", "fabricated-surface.csv"},
                        {"ThinSurfaceMatrix", "thin-surface.csv"},
                        {"BasisPoints", "points.csv"},
                        {"Interfaces", {{{"Target", 4}, {"Coupon", 1}}}}}}},
                     {"Patches",
                      {{{"Model", 1},
                        {"Origin", {1.0, 2.0, 0.0}},
                        {"AxisU", {1.0, 0.0, 0.0}},
                        {"AxisV", {0.0, 1.0, 0.0}},
                        {"Reference", {-1.0, 0.0, 0.0}}}}}}}};
    CHECK(ValidateConfig(modern, "Electrostatic").empty());

    auto trace_mesh = modern;
    trace_mesh["ResponseCorrection"]["Models"][0]["TraceMesh"] = {
        {"Vertices", "trace-vertices.csv"}, {"Triangles", "trace-triangles.csv"}};
    CHECK(ValidateConfig(trace_mesh, "Electrostatic").empty());
    trace_mesh["ResponseCorrection"]["Models"][0]["TraceMesh"].erase("Triangles");
    CHECK(!ValidateConfig(trace_mesh, "Electrostatic").empty());

    auto missing_surface_pair = modern;
    missing_surface_pair["ResponseCorrection"]["Models"][0].erase("ThinSurfaceMatrix");
    CHECK(!ValidateConfig(missing_surface_pair, "Electrostatic").empty());

    auto mixed_syntax = modern;
    mixed_syntax["ResponseCorrection"]["FabricatedMatrix"] = "legacy.csv";
    CHECK(!ValidateConfig(mixed_syntax, "Electrostatic").empty());

    json automatic = {{"ResponseCorrection",
                       {{"Library", "fabrication-process.json"},
                        {"TargetInterfaces", {1, 2, 3}},
                        {"UnmatchedPolicy", "Warn"}}}};
    CHECK(ValidateConfig(automatic, "Electrostatic").empty());

    for (const auto *mode : {"PostprocessOnly", "SelfConsistent", "Both"})
    {
      auto mode_config = automatic;
      mode_config["ResponseCorrection"]["CorrectionMode"] = mode;
      CHECK(ValidateConfig(mode_config, "Electrostatic").empty());
    }
    auto invalid_mode = automatic;
    invalid_mode["ResponseCorrection"]["CorrectionMode"] = "postprocessonly";
    CHECK(!ValidateConfig(invalid_mode, "Electrostatic").empty());

    auto response_solve_tol = automatic;
    response_solve_tol["ResponseCorrection"]["SolveTol"] = 1.0e-7;
    CHECK(ValidateConfig(response_solve_tol, "Electrostatic").empty());
    response_solve_tol["ResponseCorrection"]["SolveTol"] = 0.0;
    CHECK(!ValidateConfig(response_solve_tol, "Electrostatic").empty());

    for (const auto *mode : {"Disabled", "FixedTrace", "FixedFlux"})
    {
      auto domain_config = automatic;
      domain_config["ResponseCorrection"]["TranslationalDomainCorrection"] = mode;
      CHECK(ValidateConfig(domain_config, "Electrostatic").empty());
    }
    auto invalid_domain_correction = automatic;
    invalid_domain_correction["ResponseCorrection"]["TranslationalDomainCorrection"] =
        "disabled";
    CHECK(!ValidateConfig(invalid_domain_correction, "Electrostatic").empty());

    for (const auto *coupling : {"Collocated", "SurfaceMortar"})
    {
      auto trace_config = automatic;
      trace_config["ResponseCorrection"]["TraceCoupling"] = coupling;
      CHECK(ValidateConfig(trace_config, "Electrostatic").empty());
    }
    auto invalid_trace_coupling = automatic;
    invalid_trace_coupling["ResponseCorrection"]["TraceCoupling"] = "Mortar";
    CHECK(!ValidateConfig(invalid_trace_coupling, "Electrostatic").empty());

    // Decision 1685: Diagnostics.Directory (one directory name) and
    // Diagnostics.ConductorConsistencyRecords ("Metadata" | "Directory").
    auto diagnostics_directory = automatic;
    diagnostics_directory["ResponseCorrection"]["Diagnostics"] = {
        {"Directory", "diagnostics"}, {"ConductorConsistencyRecords", "Directory"}};
    CHECK(ValidateConfig(diagnostics_directory, "Electrostatic").empty());
    diagnostics_directory["ResponseCorrection"]["Diagnostics"]
                         ["ConductorConsistencyRecords"] = "Metadata";
    CHECK(ValidateConfig(diagnostics_directory, "Electrostatic").empty());
    for (const auto *name :
         {"", "a/b", "../up", ".hidden", "-dash", "with space", "iteration1"})
    {
      CAPTURE(name);
      auto invalid_directory = automatic;
      invalid_directory["ResponseCorrection"]["Diagnostics"] = {{"Directory", name}};
      CHECK(!ValidateConfig(invalid_directory, "Electrostatic").empty());
    }
    auto invalid_records = automatic;
    invalid_records["ResponseCorrection"]["Diagnostics"] = {
        {"ConductorConsistencyRecords", "directory"}};
    CHECK(!ValidateConfig(invalid_records, "Electrostatic").empty());
    auto mortar_oversampling = automatic;
    mortar_oversampling["ResponseCorrection"]["MortarOversampling"] = 2;
    CHECK(ValidateConfig(mortar_oversampling, "Electrostatic").empty());
    mortar_oversampling["ResponseCorrection"]["MortarOversampling"] = 0;
    CHECK(!ValidateConfig(mortar_oversampling, "Electrostatic").empty());

    auto duplicate_targets = automatic;
    duplicate_targets["ResponseCorrection"]["TargetInterfaces"] = {1, 1};
    CHECK(!ValidateConfig(duplicate_targets, "Electrostatic").empty());

    auto mixed_automatic = automatic;
    mixed_automatic["ResponseCorrection"]["Models"] = json::array();
    CHECK(!ValidateConfig(mixed_automatic, "Electrostatic").empty());

    auto automatic_option_without_library = modern;
    automatic_option_without_library["ResponseCorrection"]["UnmatchedPolicy"] = "Warn";
    CHECK(!ValidateConfig(automatic_option_without_library, "Electrostatic").empty());

    for (const auto *construction : {"Features", "Legacy"})
    {
      auto construction_config = automatic;
      construction_config["ResponseCorrection"]["PatchConstruction"] = construction;
      CHECK(ValidateConfig(construction_config, "Electrostatic").empty());
    }
    auto invalid_construction = automatic;
    invalid_construction["ResponseCorrection"]["PatchConstruction"] = "Groups";
    CHECK(!ValidateConfig(invalid_construction, "Electrostatic").empty());
    auto construction_without_library = modern;
    construction_without_library["ResponseCorrection"]["PatchConstruction"] = "Legacy";
    CHECK(!ValidateConfig(construction_without_library, "Electrostatic").empty());

    json maxwell_config = {
        {"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", json::object()},
        {"Solver",
         {{"Eigenmode", {{"Target", 1.0}}},
          {"SurfaceResponseCorrection", automatic["ResponseCorrection"]}}}};
    CHECK(ValidateConfig(maxwell_config).empty());
    for (const auto *mode : {"PostprocessOnly", "SelfConsistent", "Both"})
    {
      auto mode_config = maxwell_config;
      mode_config["Solver"]["SurfaceResponseCorrection"]["CorrectionMode"] = mode;
      CHECK(ValidateConfig(mode_config).empty());
    }
    auto boundary_mode_config = maxwell_config;
    boundary_mode_config["Problem"]["Type"] = "BoundaryMode";
    boundary_mode_config["Solver"].erase("Eigenmode");
    boundary_mode_config["Solver"]["BoundaryMode"] = {{"Freq", 5.0}};
    CHECK(ValidateConfig(boundary_mode_config).empty());

    maxwell_config["Solver"]["SurfaceResponseCorrection"]["Models"] = json::array();
    CHECK(!ValidateConfig(maxwell_config).empty());
  }

  SECTION("Response correction Coverage block (lane L1)")
  {
    // The interim bars, the validated-regime sidecar and Policy "Warn" | "MarkNotApplied"
    // (lane L4, decision 1829; "Abort" is not in this version); the same leaf on both
    // solve families.
    json electrostatic = {{"ResponseCorrection",
                           {{"Library", "library.json"},
                            {"Coverage",
                             {{"Policy", "Warn"},
                              {"MaxUncoveredShare", 0.05},
                              {"BuildTarget", 0.02},
                              {"ValidatedRegime", "validated-regime.json"}}}}}};
    CHECK(ValidateConfig(electrostatic, "Electrostatic").empty());
    auto policy = electrostatic;
    policy["ResponseCorrection"]["Coverage"]["Policy"] = "MarkNotApplied";
    CHECK(ValidateConfig(policy, "Electrostatic").empty());
    policy["ResponseCorrection"]["Coverage"]["Policy"] = "Abort";
    CHECK(!ValidateConfig(policy, "Electrostatic").empty());
    auto bar = electrostatic;
    bar["ResponseCorrection"]["Coverage"]["MaxUncoveredShare"] = 1.5;
    CHECK(!ValidateConfig(bar, "Electrostatic").empty());
    // The bars are fixed (ruling 1689 M-5): a value inside [0, 1] is refused too.
    auto settable = electrostatic;
    settable["ResponseCorrection"]["Coverage"]["BuildTarget"] = 1.0;
    CHECK(!ValidateConfig(settable, "Electrostatic").empty());
    auto unknown = electrostatic;
    unknown["ResponseCorrection"]["Coverage"]["Of"] = "E";
    CHECK(!ValidateConfig(unknown, "Electrostatic").empty());
  }

  SECTION("Numeric bounds - Linear.MaxIts")
  {
    CHECK(!ValidateConfig(json{{"MaxIts", 0}}, "Linear").empty());
    CHECK(ValidateConfig(json{{"MaxIts", 1}}, "Linear").empty());
  }

  SECTION("Material permittivity forms and tagged terms")
  {
    auto ValidateMaterial = [](const json &permittivity)
    {
      json config;
      config["Problem"] = {{"Type", "Driven"}};
      config["Model"] = {{"Mesh", "test.msh"}};
      config["Domains"]["Materials"] = {
          {{"Attributes", {1}}, {"Permittivity", permittivity}}};
      config["Boundaries"] = json::object();
      config["Solver"]["Driven"]["Samples"] = {
          {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 1.0}}};
      return ValidateConfig(config);
    };

    const std::vector<json> valid_terms = {
        {{"Type", "Drude"}, {"PlasmaFrequency", 1.0}, {"CollisionFrequency", 0.1}},
        {{"Type", "Debye"}, {"DeltaPermittivity", 1.5}, {"RelaxationTime", 0.02}},
        {{"Type", "Lorentz"},
         {"DeltaPermittivity", 0.8},
         {"ResonanceFrequency", 6.0},
         {"DampingFrequency", 0.2}},
        {{"Type", "PoleResidue"},
         {"Pole", {-2.0e12, 5.0e12}},
         {"Residue", {1.2e12, -0.4e12}}},
        {{"Type", "DjordjevicSarkar"},
         {"Strength", 0.0575258},
         {"LowerFrequency", 9.07157e-5},
         {"UpperFrequency", 159.154956}},
        {{"Type", "MattisBardeen"},
         {"NormalConductivity", 1.605e7},
         {"Temperature", 4.2},
         {"Gap", 1.343e-3}},
        {{"Type", "MattisBardeen"},
         {"NormalConductivity", 1.605e7},
         {"Temperature", 4.2},
         {"CriticalTemperature", 9.2}},
        {{"Type", "TabulatedConductivity"},
         {"Frequency", {1.0, 2.0}},
         {"Sigma1", {1.0e3, 2.0e3}},
         {"Sigma2", {1.0e5, 5.0e4}}}};
    for (const auto &term : valid_terms)
    {
      CHECK(ValidateMaterial({{"HighFrequencyLimit", 2.08}, {"Terms", {term}}}).empty());
    }
    CHECK(ValidateMaterial(2.08).empty());
    CHECK(ValidateMaterial({2.0, 3.0, 4.0}).empty());

    auto CheckInvalid = [&ValidateMaterial](const json &permittivity)
    { CHECK_FALSE(ValidateMaterial(permittivity).empty()); };
    CheckInvalid({{"HighFrequencyLimit", 2.0}, {"Terms", json::array()}});
    CheckInvalid({{"HighFrequencyLimit", 2.0},
                  {"Terms",
                   {{{"Type", "Drude"},
                     {"PlasmaFrequency", 1.0},
                     {"CollisionFrequency", 0.1},
                     {"Unknown", 1}}}}});
    CheckInvalid({{"HighFrequencyLimit", 2.0}, {"Terms", {{{"Type", "Unknown"}}}}});
    CheckInvalid(
        {{"HighFrequencyLimit", 2.0},
         {"Terms", {{{"Type", "PoleResidue"}, {"Pole", {-1.0}}, {"Residue", 2.0}}}}});
    CheckInvalid({{"HighFrequencyLimit", 2.0},
                  {"Terms", {{{"Type", "Debye"}, {"RelaxationTime", 0.02}}}}});

    // A Mattis-Bardeen term has one of Gap and CriticalTemperature, and a tabulated
    // conductivity a nonnegative Sigma1.
    json both = valid_terms[5];
    both["CriticalTemperature"] = 9.2;
    json neither = valid_terms[5];
    neither.erase("Gap");
    json gain = valid_terms[7];
    gain["Sigma1"] = {-1.0e3, 2.0e3};
    for (const auto &term : {both, neither, gain})
    {
      CheckInvalid({{"HighFrequencyLimit", 1.0}, {"Terms", {term}}});
    }

    // A typed term with a nonpositive strength, or a nonpositive high-frequency value, is
    // not passive (it has gain or a negative stored energy at every frequency).
    for (const double value : {0.0, -0.5})
    {
      CAPTURE(value);
      CheckInvalid({{"HighFrequencyLimit", value}, {"Terms", {valid_terms[0]}}});
      for (const auto &[index, key] :
           {std::pair{1, "DeltaPermittivity"}, std::pair{2, "DeltaPermittivity"},
            std::pair{4, "Strength"}})
      {
        CAPTURE(index, key);
        json term = valid_terms[index];
        term[key] = value;
        CheckInvalid({{"HighFrequencyLimit", 2.08}, {"Terms", {term}}});
      }
    }
  }

  SECTION("Conductivity boundary requires Conductivity or Permittivity")
  {
    auto ValidateBoundary = [](const json &boundary)
    {
      json config;
      config["Problem"] = {{"Type", "Driven"}};
      config["Model"] = {{"Mesh", "test.msh"}};
      config["Domains"]["Materials"] = {{{"Attributes", {1}}}};
      config["Boundaries"]["Conductivity"] = json::array({boundary});
      config["Solver"]["Driven"]["Samples"] = {
          {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 1.0}}};
      return ValidateConfig(config);
    };
    const json mb = {{"Type", "MattisBardeen"},
                     {"NormalConductivity", 1.605e7},
                     {"Temperature", 4.2},
                     {"Gap", 1.343e-3}};
    CHECK(ValidateBoundary({{"Attributes", {1}}, {"Conductivity", 5.8e7}}).empty());
    CHECK(ValidateBoundary(
              {{"Attributes", {1}}, {"Conductivity", 5.8e7}, {"Permittivity", 2.0}})
              .empty());
    CHECK(
        ValidateBoundary({{"Attributes", {1}},
                          {"Permittivity", {{"HighFrequencyLimit", 1.0}, {"Terms", {mb}}}},
                          {"Thickness", 0.2}})
            .empty());
    CHECK_FALSE(ValidateBoundary({{"Attributes", {1}}, {"Thickness", 0.2}}).empty());
    CHECK_FALSE(ValidateBoundary({{"Attributes", {1}}, {"Permittivity", 0.0}}).empty());
  }

  SECTION("Excitation integer minimum - LumpedPort")
  {
    json port = {{"Index", 1}, {"Attributes", {1}}, {"Excitation", -1}};
    CHECK(!ValidateConfig(port, "LumpedPort").empty());
  }

  SECTION("Excitation weight - LumpedPort")
  {
    json port = {{"Index", 1},
                 {"Attributes", {1}},
                 {"Excitation", true},
                 {"ExcitationAmplitude", 2.5},
                 {"ExcitationPhase", -45.0}};
    std::string err = ValidateConfig(port, "LumpedPort");
    INFO("Error: " << err);
    CHECK(err.empty());

    // The same keys on a multielement port.
    json elements = {
        {"Index", 2},
        {"Elements", json::array({json{{"Attributes", {1}}, {"Direction", "+X"}}})},
        {"Excitation", 2},
        {"ExcitationAmplitude", 0.5},
        {"ExcitationPhase", 720}};
    err = ValidateConfig(elements, "LumpedPort");
    INFO("Error: " << err);
    CHECK(err.empty());

    json zero_amplitude = port;
    zero_amplitude["ExcitationAmplitude"] = 0.0;
    CHECK(!ValidateConfig(zero_amplitude, "LumpedPort").empty());

    json negative_amplitude = port;
    negative_amplitude["ExcitationAmplitude"] = -1.0;
    CHECK(!ValidateConfig(negative_amplitude, "LumpedPort").empty());

    json string_phase = port;
    string_phase["ExcitationPhase"] = "30";
    CHECK(!ValidateConfig(string_phase, "LumpedPort").empty());
  }

  SECTION("Excitation weight is not available on WavePort")
  {
    json port = {{"Index", 1}, {"Attributes", {1}}, {"ExcitationAmplitude", 2.0}};
    CHECK(!ValidateConfig(port, "WavePort").empty());
    json phase = {{"Index", 1}, {"Attributes", {1}}, {"ExcitationPhase", 30.0}};
    CHECK(!ValidateConfig(phase, "WavePort").empty());
  }

  SECTION("Log exclusiveMinimum - Driven Samples")
  {
    json driven = {
        {"Samples",
         {{{"Type", "Log"}, {"MinFreq", 0.0}, {"MaxFreq", 1.0}, {"NSample", 5}}}}};
    CHECK(!ValidateConfig(driven, "Driven").empty());
  }

  SECTION("Frequencies must be positive - Driven Samples")
  {
    // A driven solve at 0 GHz is singular, so no sample may be there.
    for (const auto &[min_f, max_f] : {std::pair{0.0, 1.0}, std::pair{1.0, 0.0}})
    {
      json linear = {
          {"Samples", {{{"MinFreq", min_f}, {"MaxFreq", max_f}, {"NSample", 3}}}}};
      CHECK(!ValidateConfig(linear, "Driven").empty());
    }
    json point = {{"Samples", {{{"Freq", {0.0, 1.0}}}}}};
    CHECK(!ValidateConfig(point, "Driven").empty());
    json top_level = {{"MinFreq", 0.0}, {"MaxFreq", 1.0}, {"FreqStep", 0.5}};
    CHECK(!ValidateConfig(top_level, "Driven").empty());
    json positive = {
        {"Samples",
         {{{"MinFreq", 0.1}, {"MaxFreq", 1.0}, {"NSample", 3}}, {{"Freq", {2.0}}}}}};
    CHECK(ValidateConfig(positive, "Driven").empty());
  }

  SECTION("Deprecated FreqStep must be positive when it is read - Driven")
  {
    json zero_step = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.0}};
    CHECK(!ValidateConfig(zero_step, "Driven").empty());
    json negative_step = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", -0.5}};
    CHECK(!ValidateConfig(negative_step, "Driven").empty());
    json positive_step = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}};
    CHECK(ValidateConfig(positive_step, "Driven").empty());
    // Without "MinFreq" and "MaxFreq" the parser ignores "FreqStep".
    json stray_step = {{"FreqStep", 0.0},
                       {"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"NSample", 5}}}}};
    CHECK(ValidateConfig(stray_step, "Driven").empty());
  }

  SECTION("AdaptiveCircuitSynthesis requires positive AdaptiveTol for Driven problems")
  {
    auto Config = [](const std::string &type, const json &driven)
    {
      json config = {{"Problem", {{"Type", type}}},
                     {"Model", {{"Mesh", "test.msh"}}},
                     {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                     {"Boundaries", json::object()},
                     {"Solver", {{"Driven", driven}}}};
      if (type == "Eigenmode")
      {
        config["Solver"]["Eigenmode"] = {{"Target", 1.0}};
      }
      return config;
    };
    json base = {{"Samples", {{{"Freq", {1.0, 2.0}}}}}};
    // Synthesis without AdaptiveTol, or with AdaptiveTol: 0, is invalid.
    json missing_tol = base;
    missing_tol["AdaptiveCircuitSynthesis"] = true;
    CHECK(!ValidateConfig(Config("Driven", missing_tol)).empty());
    json zero_tol = missing_tol;
    zero_tol["AdaptiveTol"] = 0.0;
    CHECK(!ValidateConfig(Config("Driven", zero_tol)).empty());
    // Positive AdaptiveTol or no synthesis are valid.
    json ok = missing_tol;
    ok["AdaptiveTol"] = 1e-3;
    CHECK(ValidateConfig(Config("Driven", ok)).empty());
    CHECK(ValidateConfig(Config("Driven", base)).empty());
    // An unused "Driven" block of another problem type is not checked.
    CHECK(ValidateConfig(Config("Eigenmode", missing_tol)).empty());
  }

  SECTION("Required field - Model without Mesh")
  {
    CHECK(!ValidateConfig(json::object(), "Model").empty());
  }

  SECTION("Enum - Problem Type")
  {
    json config = {{"Problem", {{"Type", "InvalidType"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};
    CHECK(!ValidateConfig(config).empty());
  }
}

TEST_CASE("Schema Version", "[schema][Serial]")
{
  // The root schema must carry a version via the standard "$id" field using a URN
  // (see issue #760). Format: "urn:palace:schema:MODEL-REVISION-ADDITION" (SchemaVer).
  // GetSchemaVersion() extracts that version from the "$id" and is what
  // `palace --version` reports, so testing through it also covers that path.
  const std::string version = GetSchemaVersion();
  INFO("Schema version: " << version);

  // "unknown" means the root schema had no "$id" with the "urn:palace:schema:" prefix.
  REQUIRE(version != "unknown");

  // Must be a "MODEL-REVISION-ADDITION" SchemaVer of non-negative integers.
  std::array<int, 3> parts = {-1, -1, -1};
  const int matched =
      std::sscanf(version.c_str(), "%d-%d-%d", &parts[0], &parts[1], &parts[2]);
  CHECK(matched == 3);
  for (const int p : parts)
  {
    CHECK(p >= 0);
  }

  CHECK(version == fmt::format("{}-{}-{}", parts[0], parts[1], parts[2]));
}

TEST_CASE("Schema Validation - Defaults Match Their Subschemas", "[schema][Serial]")
{
  // JSON Schema treats "default" as an annotation and does NOT check it against
  // the subschema that declares it, so a typo like
  //   {"type": "integer", "default": "many"}
  // passes the schema's own meta-schema and only misbehaves once the default is
  // applied. Guard the embedded config schema: every "default" must be valid
  // against the subschema it sits in.
  std::string err = ValidateSchemaDefaults();
  INFO("Inconsistent schema defaults:\n" << err);
  CHECK(err.empty());
}
