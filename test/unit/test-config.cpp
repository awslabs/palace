// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <iterator>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <string>
#include <utility>
#include <variant>
#include <vector>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "embedded_schema.hpp"
#include "fem/substructuremodel.hpp"
#include "linalg/ksp.hpp"
#include "test-helpers.hpp"
#include "utils/conductivitymodel.hpp"
#include "utils/configfile.hpp"
#include "utils/constants.hpp"
#include "utils/enum_string.hpp"
#include "utils/iodata.hpp"
#include "utils/jsonschema.hpp"
#include "utils/permittivitymodel.hpp"

using json = nlohmann::json;
using namespace palace;

namespace
{

// Returns the names of properties declared in the given schema scope that the
// concretized config does NOT contain, excluding (a) properties marked `required`
// in the schema (the user must provide those at parse time, no default applies)
// and (b) any names in `skip` (intentional omissions — e.g. `Lc` is computed from
// the mesh at runtime, `MaterialAxes`/`Center` carry opt-in semantics where absence
// is meaningful).
//
// `pointer` is a JSON Pointer into the root schema document selecting the scope to walk
// (e.g. "/properties/Model" for the Model section,
// "/properties/Model/properties/Refinement" for a nested object, or
// "/properties/Boundaries/properties/Conductivity/items" for an array element).
//
// Use this in round-trip tests to catch the case where someone adds a new optional
// schema property without wiring `ConcretizeDefaults` to emit it.
std::vector<std::string> SchemaCoverageGaps(const std::string &pointer,
                                            const json &concretized_subtree,
                                            const std::set<std::string> &skip = {})
{
  const auto &schema_map = schema::GetSchemaMap();
  auto it = schema_map.find("config-schema.json");
  REQUIRE(it != schema_map.end());
  const json schema = json::parse(it->second);

  // Resolve an in-document `#/$defs/...` reference against the root schema. After the
  // hoist, named shapes live under `$defs` and are reached via `$ref`, so a raw JSON
  // Pointer lands on the ref node rather than the inline object. Mirrors the production
  // resolver in jsonschema.cpp.
  auto resolve_ref = [&schema](const json &node) -> const json &
  {
    auto rit = node.find("$ref");
    if (rit == node.end())
    {
      return node;
    }
    const std::string ref = rit->get<std::string>();
    const std::string defs_prefix = "#/$defs/";
    REQUIRE(ref.starts_with(defs_prefix));
    const std::string def_name = ref.substr(defs_prefix.size());
    REQUIRE(schema.contains("$defs"));
    REQUIRE(schema.at("$defs").contains(def_name));
    return schema.at("$defs").at(def_name);
  };

  // Gather the arms to inspect. A `oneOf`/`anyOf` of `$ref`s (e.g. LumpedPort, split by
  // the hoist into Attributes/Elements variants) is treated as the union of its arms'
  // properties, with `required` the *intersection* across arms — a field required in
  // only one arm is optional overall, matching the pre-hoist single-object schema.
  const json &resolved = resolve_ref(schema.at(json::json_pointer(pointer)));
  std::vector<json> arms;
  if (auto cit = resolved.find("oneOf"); cit != resolved.end())
  {
    for (const auto &arm : *cit)
    {
      arms.push_back(resolve_ref(arm));
    }
  }
  else if (auto ait = resolved.find("anyOf"); ait != resolved.end())
  {
    for (const auto &arm : *ait)
    {
      arms.push_back(resolve_ref(arm));
    }
  }
  // Arms of only required constraints (one of two keys) validate the object, not split it.
  if (std::ranges::none_of(arms,
                           [](const json &arm) { return arm.contains("properties"); }))
  {
    arms = {resolved};
  }
  REQUIRE(!arms.empty());

  std::set<std::string> property_names;
  std::set<std::string> required_set;
  for (std::size_t i = 0; i < arms.size(); ++i)
  {
    const json &arm = arms[i];
    REQUIRE(arm.contains("properties"));
    for (const auto &[name, _sub] : arm.at("properties").items())
    {
      property_names.insert(name);
    }
    std::set<std::string> arm_required;
    if (auto rit = arm.find("required"); rit != arm.end())
    {
      for (const auto &r : *rit)
      {
        arm_required.insert(r.get<std::string>());
      }
    }
    if (i == 0)
    {
      required_set = std::move(arm_required);
    }
    else
    {
      std::set<std::string> intersection;
      std::set_intersection(required_set.begin(), required_set.end(), arm_required.begin(),
                            arm_required.end(),
                            std::inserter(intersection, intersection.begin()));
      required_set = std::move(intersection);
    }
  }

  std::vector<std::string> gaps;
  for (const auto &name : property_names)
  {
    if (required_set.contains(name) || skip.contains(name))
    {
      continue;
    }
    if (!concretized_subtree.is_object() || !concretized_subtree.contains(name))
    {
      gaps.push_back(name);
    }
  }
  return gaps;
}

// Add the "x-palace-index-pool" of the "Index" of the entries of each array of the given
// object schema, "" without one, keyed by the path of the array below the object (such as
// "LumpedPort" or "Postprocessing/SurfaceFlux").
void CollectIndexPools(const json &root, const json &object, const std::string &prefix,
                       std::map<std::string, std::string> &pools)
{
  auto Resolve = [&root](const json &node) -> const json &
  {
    const auto ref = node.value("$ref", "");
    return ref.empty() ? node : root.at(json::json_pointer(ref.substr(1)));
  };
  for (const auto &[name, field] : Resolve(object).at("properties").items())
  {
    const json &resolved = Resolve(field);
    if (resolved.contains("properties"))
    {
      CollectIndexPools(root, resolved, prefix + name + "/", pools);
    }
    else if (resolved.contains("items"))
    {
      // The variants of the entries ("oneOf") must have the same pool.
      const json &items = Resolve(resolved.at("items"));
      for (const auto &variant : items.value("oneOf", json::array({items})))
      {
        const json &entry = Resolve(variant);
        if (entry.contains("properties") && entry.at("properties").contains("Index"))
        {
          const auto pool =
              Resolve(entry.at("properties").at("Index")).value("x-palace-index-pool", "");
          auto [it, inserted] = pools.try_emplace(prefix + name, pool);
          CHECK(it->second == pool);
        }
      }
    }
  }
}

}  // namespace

TEST_CASE("Config Substructuring", "[config][Serial]")
{
  SECTION("Fields parse and round-trip")
  {
    json solver = {{"Substructuring",
                    {{"Region", {{"Attributes", {1}}}},
                     {"Environment", {{"Attributes", {2, 3}}}},
                     {"ModelFile", "env_dtn.dat"}}}};
    config::SolverData data(solver);
    REQUIRE(data.substructuring.has_value());
    CHECK(data.substructuring->region_attributes == std::vector<int>{1});
    CHECK(data.substructuring->environment_attributes == std::vector<int>{2, 3});
    CHECK(data.substructuring->model_file == "env_dtn.dat");
    CHECK(data.substructuring->Online());
    solver["Substructuring"].erase("Environment");
    CHECK(config::SolverData(solver).substructuring->environment_attributes.empty());
    // Without a model, a run is offline, and saves its model unless told not to.
    solver["Substructuring"].erase("ModelFile");
    CHECK_FALSE(config::SolverData(solver).substructuring->Online());
    CHECK(config::SolverData(solver).substructuring->save_model);
    solver["Substructuring"]["SaveModel"] = false;
    CHECK_FALSE(config::SolverData(solver).substructuring->save_model);
    // The environment is condensed whole, unless hierarchically, over a tree whose groups
    // of processes hold by default a number of unknowns that follows the order (0), unless
    // told otherwise.
    CHECK(config::SolverData(solver).substructuring->condensation ==
          EnvironmentCondensation::MONOLITHIC);
    CHECK(config::SolverData(solver).substructuring->leaf_size == 0);
    CHECK(config::SolverData(solver).substructuring->compression_tol == 0.0);
    solver["Substructuring"]["Condensation"] = "Hierarchical";
    solver["Substructuring"]["LeafSize"] = 1000;
    solver["Substructuring"]["CompressionTol"] = 1.0e-10;
    CHECK(config::SolverData(solver).substructuring->condensation ==
          EnvironmentCondensation::HIERARCHICAL);
    CHECK(config::SolverData(solver).substructuring->leaf_size == 1000);
    CHECK(config::SolverData(solver).substructuring->compression_tol == 1.0e-10);
    solver["Substructuring"]["CompressionTol"] = -1.0;
    CHECK_THROWS(config::SolverData(solver));
    solver["Substructuring"].erase("CompressionTol");
    // A driven model's records are saved and held exact, unless compressed.
    CHECK(config::SolverData(solver).substructuring->model_compression_tol == 0.0);
    solver["Substructuring"]["ModelCompressionTol"] = 1.0e-10;
    CHECK(config::SolverData(solver).substructuring->model_compression_tol == 1.0e-10);
    solver["Substructuring"]["ModelCompressionTol"] = -1.0;
    CHECK_THROWS(config::SolverData(solver));
    solver["Substructuring"].erase("ModelCompressionTol");
    // The adaptive sampling of the environment has its own bound, not that of the driven
    // solver (for each excitation's sweep of the region).
    CHECK(config::SolverData(solver).substructuring->adaptive_max_samples == 100);
    solver["Substructuring"]["AdaptiveMaxSamples"] = 40;
    CHECK(config::SolverData(solver).substructuring->adaptive_max_samples == 40);
    solver["Substructuring"]["AdaptiveMaxSamples"] = 0;
    CHECK_THROWS(config::SolverData(solver));
    solver["Substructuring"].erase("AdaptiveMaxSamples");
    // The environment's modes apart from its rational model, on request, and found by one
    // run and read by another.
    CHECK_FALSE(config::SolverData(solver).substructuring->environment_modes);
    solver["Substructuring"]["EnvironmentModes"] = true;
    CHECK(config::SolverData(solver).substructuring->environment_modes);
    solver["Substructuring"].erase("EnvironmentModes");
    CHECK_FALSE(config::SolverData(solver).substructuring->environment_modes_only);
    CHECK(config::SolverData(solver).substructuring->environment_modes_file.empty());
    solver["Substructuring"]["EnvironmentModesOnly"] = true;
    solver["Substructuring"]["EnvironmentModesFile"] = "modes/environment.model";
    CHECK(config::SolverData(solver).substructuring->environment_modes_only);
    CHECK(config::SolverData(solver).substructuring->environment_modes_file ==
          "modes/environment.model");
    solver["Substructuring"].erase("EnvironmentModesOnly");
    solver["Substructuring"].erase("EnvironmentModesFile");
  }

  SECTION("Hierarchical condensation is for driven sweeps, with MUMPS")
  {
    json config = {{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Driven",
                      {{"MinFreq", 1.0},
                       {"MaxFreq", 2.0},
                       {"FreqStep", 0.25},
                       {"AdaptiveTol", 1.0e-6}}},
                     {"Substructuring",
                      {{"Region", {{"Attributes", {1}}}},
                       {"Environment", {{"Attributes", {2}}}},
                       {"Condensation", "Hierarchical"}}}}}};
    using Catch::Matchers::ContainsSubstring;
#if defined(MFEM_USE_MUMPS)
    CHECK_NOTHROW(IoData(config, false));
    config["Solver"]["Linear"] = {{"Type", "STRUMPACK"}};
    CHECK_THROWS_WITH(IoData(config, false),
                      ContainsSubstring("with MUMPS, not \"Solver.Linear.Type\""));
    config["Solver"].erase("Linear");
    // An exact sweep keeps the factors, to expand the environment's field, also as an
    // adaptive sweep of two frequencies, which DrivenSolver reverts to a uniform one.
    config["Solver"]["Driven"]["FreqStep"] = 1.0;
    CHECK_NOTHROW(IoData(config, false));
    config["Solver"]["Driven"]["FreqStep"] = 0.25;
    config["Solver"]["Driven"].erase("AdaptiveTol");
    CHECK_NOTHROW(IoData(config, false));
    // Online, the environment is not condensed.
    config["Solver"]["Substructuring"]["ModelFile"] = "environment.model";
    CHECK_NOTHROW(IoData(config, false));
    config["Solver"]["Substructuring"].erase("ModelFile");
    // The compression is of the hierarchical condensation.
    config["Solver"]["Substructuring"]["CompressionTol"] = 1.0e-9;
    CHECK_NOTHROW(IoData(config, false));
    config["Solver"]["Substructuring"]["Condensation"] = "Monolithic";
    CHECK_THROWS_WITH(IoData(config, false),
                      ContainsSubstring("compresses the hierarchical condensation"));
    config["Solver"]["Substructuring"]["Condensation"] = "Hierarchical";
    config["Solver"]["Substructuring"].erase("CompressionTol");
    config["Problem"]["Type"] = "Electrostatic";
    config["Solver"].erase("Driven");
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("driven simulations only"));
#else
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("built without"));
#endif
  }

  SECTION("The environment's modes found by one run are read by another")
  {
    json config = {{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Driven",
                      {{"MinFreq", 1.0},
                       {"MaxFreq", 2.0},
                       {"FreqStep", 0.25},
                       {"AdaptiveTol", 1.0e-6}}},
                     {"Substructuring",
                      {{"Region", {{"Attributes", {1}}}},
                       {"Environment", {{"Attributes", {2}}}},
                       {"EnvironmentModes", true}}}}}};
    using Catch::Matchers::ContainsSubstring;
#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)
    auto &sub = config["Solver"]["Substructuring"];
    sub["EnvironmentModesOnly"] = true;
    CHECK_NOTHROW(IoData(config, false));
    // For an offline adaptive sweep.
    config["Solver"]["Driven"].erase("AdaptiveTol");
    CHECK_THROWS_WITH(IoData(config, false),
                      ContainsSubstring("for an offline adaptive driven sweep"));
    config["Solver"]["Driven"]["AdaptiveTol"] = 1.0e-6;
    // Saved in the model.
    sub["SaveModel"] = false;
    CHECK_THROWS_WITH(IoData(config, false),
                      ContainsSubstring("set \"Solver.Substructuring.SaveModel\""));
    sub.erase("SaveModel");
    // Saved, or read: not both.
    sub["EnvironmentModesFile"] = "modes/environment.model";
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("not both"));
    sub.erase("EnvironmentModesOnly");
    CHECK_NOTHROW(IoData(config, false));
    // Not from the model this run saves, which it would replace before reading the modes.
    sub["EnvironmentModesFile"] = "test_output/./environment.model";
    CHECK_THROWS_WITH(IoData(config, false),
                      ContainsSubstring("is the model this run saves"));
    sub["SaveModel"] = false;
    CHECK_NOTHROW(IoData(config, false));
    sub.erase("SaveModel");
    sub["EnvironmentModesFile"] = "modes/environment.model";
    // Of the environment's modes.
    sub["EnvironmentModes"] = false;
    CHECK_THROWS_WITH(IoData(config, false),
                      ContainsSubstring("set \"Solver.Substructuring.EnvironmentModes\""));
    sub.erase("EnvironmentModesFile");
    sub["EnvironmentModesOnly"] = true;
    CHECK_THROWS_WITH(IoData(config, false),
                      ContainsSubstring("set \"Solver.Substructuring.EnvironmentModes\""));
#else
    // Offline, the environment is condensed by MUMPS or STRUMPACK.
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("with MUMPS or STRUMPACK"));
#endif
  }

  SECTION("Absent block leaves substructuring unset")
  {
    config::SolverData data(json::object());
    CHECK(!data.substructuring.has_value());
  }

  SECTION("Substructuring warns about the linear solver options it does not use")
  {
    // The factorizations take the solver type and the column ordering of Solver.Linear
    // only.
    auto output = [](const json &linear)
    {
      json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                     {"Model", {{"Mesh", "test.msh"}}},
                     {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                     {"Boundaries", json::object()},
                     {"Solver",
                      {{"Linear", linear},
                       {"Substructuring",
                        {{"Region", {{"Attributes", {1}}}},
                         {"Environment", {{"Attributes", {2}}}}}}}}};
      return CaptureStdout([&config]() { IoData iodata(config, false); });
    };
    using Catch::Matchers::ContainsSubstring;
    CHECK_THAT(output({{"Type", "AMS"}}),
               ContainsSubstring(
                   "\"Solver.Linear.Type\" \"AMS\" is not used for its factorizations!"));
    CHECK_THAT(
        output({{"STRUMPACKCompressionType", "HSS"}}),
        ContainsSubstring("\"Solver.Linear.STRUMPACKCompressionType\" is not used!"));
    CHECK_THAT(output({{"SuperLU3DCommunicator", true}}),
               ContainsSubstring("\"Solver.Linear.SuperLU3DCommunicator\" is not used!"));
    CHECK_THAT(output({{"ColumnOrdering", "AMD"}}), !ContainsSubstring("Warning"));
  }

  SECTION("Substructuring rejects periodic boundaries")
  {
    json config = {
        {"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
        {"Boundaries", json::object()},
        {"Solver",
         {{"Substructuring",
           {{"Region", {{"Attributes", {1}}}}, {"Environment", {{"Attributes", {2}}}}}}}}};
    CHECK_NOTHROW(IoData(config, false));
    config["Boundaries"]["Periodic"] = {{"BoundaryPairs",
                                         {{{"DonorAttributes", {3}},
                                           {"ReceiverAttributes", {4}},
                                           {"Translation", {1.0, 0.0, 0.0}}}}}};
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring("\"Periodic\" boundaries"));
  }

  SECTION("Overlapping region/environment attributes are rejected")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Substructuring",
                      {{"Region", {{"Attributes", {1, 2}}}},
                       {"Environment", {{"Attributes", {2}}}}}}}}};
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring("must be disjoint"));
  }

  SECTION("Adaptive mesh refinement refines the region of an online run")
  {
    json config = {
        {"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}, {"Refinement", {{"MaxIts", 2}}}}},
        {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
        {"Boundaries", json::object()},
        {"Solver",
         {{"Substructuring",
           {{"Region", {{"Attributes", {1}}}}, {"Environment", {{"Attributes", {2}}}}}}}}};
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring("\"SaveAdaptMesh\""));
    config["Solver"]["Substructuring"]["ModelFile"] = "environment.model";
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring("\"MaxNCLevels\": 0"));
    config["Model"]["Refinement"]["MaxNCLevels"] = 0;
    CHECK_NOTHROW(IoData(config, false));
    config["Problem"]["Type"] = "Magnetostatic";
    CHECK_NOTHROW(IoData(config, false));
    config["Model"]["Refinement"]["Nonconformal"] = false;
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring("nonconforming"));
    config["Model"]["Refinement"]["MaxIts"] = 0;
    CHECK_NOTHROW(IoData(config, false));
  }

  SECTION("Static substructuring runs on any device")
  {
    json config = {
        {"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
        {"Boundaries", json::object()},
        {"Solver",
         {{"Device", "GPU"},
          {"Substructuring",
           {{"Region", {{"Attributes", {1}}}}, {"Environment", {{"Attributes", {2}}}}}}}}};
    CHECK_NOTHROW(IoData(config, false));
    config["Solver"]["Device"] = "Debug";
    CHECK_NOTHROW(IoData(config, false));
  }

  SECTION("An offline run saves its model in its output directory")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "postpro/offline"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Substructuring", {{"Region", {{"Attributes", {1}}}}}}}}};
    CHECK(substructuring::SaveModelPath(IoData(config, false)) ==
          "postpro/offline/environment.model");
    config["Solver"]["Substructuring"]["SaveModel"] = false;
    CHECK(substructuring::SaveModelPath(IoData(config, false)).empty());
    config["Solver"]["Substructuring"]["SaveModel"] = true;
    config["Solver"]["Substructuring"]["ModelFile"] = "postpro/offline/environment.model";
    CHECK(substructuring::SaveModelPath(IoData(config, false)).empty());
  }

  SECTION("Driven substructuring")
  {
    auto make_config = [](const json &driven, const json &extra_boundaries)
    {
      json boundaries = {{"LumpedPort",
                          {{{"Index", 1},
                            {"R", 50.0},
                            {"Attributes", {4}},
                            {"Direction", "+X"},
                            {"Excitation", true}}}}};
      boundaries.update(extra_boundaries);
      return json{{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                  {"Model", {{"Mesh", "test.msh"}}},
                  {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                  {"Boundaries", boundaries},
                  {"Solver",
                   {{"Driven", driven},
                    {"Substructuring",
                     {{"Region", {{"Attributes", {1}}}},
                      {"Environment", {{"Attributes", {2}}}}}}}}};
    };
    const json uniform = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 1.0}};
#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)
    CHECK_NOTHROW(IoData(make_config(uniform, json::object()), false));
    // The region is solved by FGMRES with a direct solve of it, whatever the options of the
    // multigrid preconditioner and of the Krylov solver, which are not used (a warning).
    for (const auto &[key, value] :
         std::vector<std::pair<std::string, json>>{{"MGMaxLevels", 2},
                                                   {"PCMatReal", true},
                                                   {"PCMatShifted", true},
                                                   {"KSPType", "GMRES"},
                                                   {"PCSide", "Right"}})
    {
      CAPTURE(key);
      json config = make_config(uniform, json::object());
      config["Solver"]["Linear"] = {{key, value}};
      CHECK_THAT(
          CaptureStdout([&config]() { IoData iodata(config, false); }),
          Catch::Matchers::ContainsSubstring("\"Solver.Linear." + key + "\" is not used!"));
    }
#endif
    json adaptive = uniform;
    adaptive["AdaptiveTol"] = 1.0e-3;
#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)
    CHECK_NOTHROW(IoData(make_config(adaptive, json::object()), false));
#endif
#if defined(MFEM_USE_SUPERLU)
    // SuperLU_DIST condenses no driven environment, but factors the region online.
    json superlu = make_config(uniform, json::object());
    superlu["Solver"]["Linear"] = {{"Type", "SuperLU"}};
    CHECK_THROWS_WITH(IoData(superlu, false),
                      Catch::Matchers::ContainsSubstring("not SuperLU_DIST"));
    superlu["Solver"]["Substructuring"]["ModelFile"] = "environment.model";
    CHECK_NOTHROW(IoData(superlu, false));
#endif
    adaptive["AdaptiveCircuitSynthesis"] = true;
    CHECK_THROWS_WITH(IoData(make_config(adaptive, json::object()), false),
                      Catch::Matchers::ContainsSubstring("AdaptiveCircuitSynthesis"));
#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)
    json gpu = make_config(uniform, json::object());
    gpu["Solver"]["Device"] = "GPU";
    CHECK_NOTHROW(IoData(gpu, false));
#endif
#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)
    const json wave = {{"WavePort", {{{"Index", 2}, {"Attributes", {5}}}}}};
    CHECK_NOTHROW(IoData(make_config(uniform, wave), false));
#endif
    // Adaptive mesh refinement refines no driven run, offline or online (before the checks
    // of the static substructuring, which ask for an online run and "MaxNCLevels": 0).
    json amr = make_config(uniform, json::object());
    amr["Model"]["Refinement"] = {{"MaxIts", 1}};
    CHECK_THROWS_WITH(IoData(amr, false),
                      Catch::Matchers::ContainsSubstring("driven substructuring refines"));
    amr["Solver"]["Substructuring"]["ModelFile"] = "environment.model";
    CHECK_THROWS_WITH(IoData(amr, false),
                      Catch::Matchers::ContainsSubstring("driven substructuring refines"));
    const json periodic = {
        {"Periodic",
         {{"BoundaryPairs", {{{"DonorAttributes", {5}}, {"ReceiverAttributes", {6}}}}}}}};
    CHECK_THROWS_WITH(IoData(make_config(uniform, periodic), false),
                      Catch::Matchers::ContainsSubstring("\"Periodic\" boundaries"));
#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)
    json saved = make_config(uniform, json::object());
    saved["Solver"]["Substructuring"]["ModelFile"] = "environment.model";
    CHECK_NOTHROW(IoData(saved, false));
    saved["Boundaries"]["Postprocessing"] = {
        {"SurfaceFlux", {{{"Index", 1}, {"Attributes", {4}}, {"Type", "Electric"}}}}};
    CHECK_NOTHROW(IoData(saved, false));
    saved["Solver"]["Substructuring"].erase("ModelFile");
    CHECK_NOTHROW(IoData(saved, false));
    saved["Solver"]["Driven"]["AdaptiveTol"] = 1.0e-6;
    CHECK_NOTHROW(IoData(saved, false));
    saved["Boundaries"]["Postprocessing"] = {{"Dielectric",
                                              {{{"Index", 1},
                                                {"Attributes", {4}},
                                                {"Thickness", 1.0e-3},
                                                {"Permittivity", 10.0}}}}};
    CHECK_NOTHROW(IoData(saved, false));
    saved["Boundaries"]["Postprocessing"] = {
        {"FarField", {{"Attributes", {4}}, {"NSample", 8}}}};
    CHECK_THROWS_WITH(IoData(saved, false),
                      Catch::Matchers::ContainsSubstring(
                          "does not compute \"Boundaries.Postprocessing.FarField\""));
#endif
#if defined(MFEM_USE_MUMPS) || defined(MFEM_USE_STRUMPACK)
    json fields = uniform;
    fields["Save"] = {1.0};
    CHECK_NOTHROW(IoData(make_config(fields, json::object()), false));
#endif
  }

  SECTION("Substructuring takes the postprocessing of the region")
  {
    // Substructuring takes the postprocessing of a regular simulation (that of the region,
    // see SubstructuringSolver::RegionPostprocessing) and saved fields in any format, but
    // no far field.
    auto config =
        [](const std::string &type, const json &postpro, const json &domains_postpro)
    {
      json c = {{"Problem", {{"Type", type}, {"Output", "test_output"}}},
                {"Model", {{"Mesh", "test.msh"}}},
                {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                {"Boundaries", json::object()},
                {"Solver",
                 {{"Substructuring",
                   {{"Region", {{"Attributes", {1}}}},
                    {"Environment", {{"Attributes", {2}}}}}}}}};
      if (!postpro.is_null())
      {
        c["Boundaries"]["Postprocessing"] = postpro;
      }
      if (!domains_postpro.is_null())
      {
        c["Domains"]["Postprocessing"] = domains_postpro;
      }
      return c;
    };
    const json energy = {{"Energy", {{{"Index", 1}, {"Attributes", {1}}}}}};
    const json probe = {{"Probe", {{{"Index", 1}, {"Center", {0.5, 0.5, 0.5}}}}}};
    const json dielectric = {{"Dielectric",
                              {{{"Index", 1},
                                {"Attributes", {3}},
                                {"Thickness", 1.0e-9},
                                {"Permittivity", 4.0}}}}};
    const json farfield = {{"FarField", {{"Attributes", {3}}, {"NSample", 8}}}};
    for (const auto &[type, flux_type] :
         {std::pair{"Electrostatic", "Electric"}, {"Magnetostatic", "Magnetic"}})
    {
      CAPTURE(type);
      const json flux = {
          {"SurfaceFlux", {{{"Index", 1}, {"Attributes", {3}}, {"Type", flux_type}}}}};
      CHECK_NOTHROW(IoData(config(type, nullptr, energy), false));
      CHECK_NOTHROW(IoData(config(type, nullptr, probe), false));
      CHECK_NOTHROW(IoData(config(type, flux, nullptr), false));
      CHECK_THROWS_WITH(
          IoData(config(type, farfield, nullptr), false),
          Catch::Matchers::ContainsSubstring("Boundaries.Postprocessing.FarField"));
    }
    CHECK_NOTHROW(IoData(config("Electrostatic", dielectric, nullptr), false));
    json saved = config("Electrostatic", nullptr, nullptr);
    saved["Solver"]["Electrostatic"] = {{"Save", 1}};
    saved["Problem"]["OutputFormats"] = {{"Paraview", true}, {"GridFunction", true}};
    CHECK_NOTHROW(IoData(saved, false));
  }

  SECTION("Magnetostatic substructuring excitations")
  {
    const json surface_current = {{{"Attributes", {4}}, {"Index", 1}, {"Direction", "+X"}}};
    const json flux_loop = {{{"Index", 2},
                             {"FilmAttributes", {6}},
                             {"HoleAttributes", {7}},
                             {"FluxAmounts", {1.0}},
                             {"Direction", "+Z"}}};
    auto make_config = [](const json &boundaries)
    {
      return json{{"Problem", {{"Type", "Magnetostatic"}, {"Output", "test_output"}}},
                  {"Model", {{"Mesh", "test.msh"}}},
                  {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                  {"Boundaries", boundaries},
                  {"Solver",
                   {{"Substructuring",
                     {{"Region", {{"Attributes", {1}}}},
                      {"Environment", {{"Attributes", {2}}}}}}}}};
    };
    CHECK_NOTHROW(IoData(make_config({{"FluxLoop", flux_loop}}), false));
    // Finite-λ superconducting films are London sheets in the condensation.
    const json superconductor = {
        {{"Attributes", {6}}, {"PenetrationDepth", 0.1}, {"Thickness", 0.05}}};
    CHECK_NOTHROW(IoData(
        make_config({{"FluxLoop", flux_loop}, {"Superconductor", superconductor}}), false));
    CHECK_NOTHROW(IoData(make_config({{"SurfaceCurrent", surface_current}}), false));
    CHECK_NOTHROW(IoData(make_config({{"SurfaceCurrent", surface_current},
                                      {"Superconductor", superconductor}}),
                         false));
    // Mixed extraction (with the apertures the regular solve requires).
    json mixed_current = surface_current;
    mixed_current[0]["Aperture"] = {{"Attributes", {5}}, {"Direction", "+Z"}};
    CHECK_NOTHROW(IoData(
        make_config({{"SurfaceCurrent", mixed_current}, {"FluxLoop", flux_loop}}), false));
    // Inactive ports must be open: a short changes the essential boundary per excitation.
    json two_ports = surface_current;
    two_ports.push_back({{"Attributes", {5}}, {"Index", 2}, {"Direction", "+X"}});
    CHECK_NOTHROW(IoData(make_config({{"SurfaceCurrent", two_ports}}), false));
    two_ports[1]["InactiveMode"] = "Short";
    CHECK_THROWS_WITH(IoData(make_config({{"SurfaceCurrent", two_ports}}), false),
                      Catch::Matchers::ContainsSubstring("\"Open\" inactive surface"));
    json one_short = surface_current;
    one_short[0]["InactiveMode"] = "Short";
    CHECK_NOTHROW(IoData(make_config({{"SurfaceCurrent", one_short}}), false));
    // Flux loops grouped in an excitation or held at zero fluxoid, and two-sided films
    // (checked against the region and the environment by the solver).
    json grouped = flux_loop;
    grouped.push_back({{"Index", 3},
                       {"FilmAttributes", {8}},
                       {"HoleAttributes", {9}},
                       {"FluxAmounts", {1.0}},
                       {"Direction", "+Z"},
                       {"Excitation", 2}});
    CHECK_NOTHROW(IoData(make_config({{"FluxLoop", grouped}}), false));
    json held = flux_loop;
    held[0]["Excitation"] = 0;
    CHECK_NOTHROW(IoData(make_config({{"FluxLoop", held}}), false));
    json two_sided = superconductor;
    two_sided[0]["TwoSided"] = true;
    CHECK_NOTHROW(IoData(
        make_config({{"FluxLoop", flux_loop}, {"Superconductor", two_sided}}), false));
  }
}

TEST_CASE("Config Domain Postprocessing", "[config][Serial]")
{
  auto MakeDomains = [](const std::vector<int> &material_attributes,
                        const std::vector<int> &postprocessing_attributes)
  {
    return json{
        {"Materials", {{{"Attributes", material_attributes}}}},
        {"Postprocessing",
         {{"Energy", {{{"Index", 1}, {"Attributes", postprocessing_attributes}}}}}}};
  };

  SECTION("Postprocessing material domain is accepted")
  {
    CHECK_NOTHROW(config::DomainData(MakeDomains({1, 3}, {1, 3})));
  }

  SECTION("Postprocessing domain between material attributes is rejected")
  {
    // This specifically exercises a missing value whose lower bound is not end().
    CHECK_THROWS_WITH(config::DomainData(MakeDomains({1, 3}, {2})),
                      Catch::Matchers::ContainsSubstring(
                          "Domain postprocessing attribute 2 has no corresponding entry in "
                          "config[\"Domains\"][\"Materials\"]!"));
  }

  SECTION("Postprocessing domain above material attributes is rejected")
  {
    CHECK_THROWS_WITH(config::DomainData(MakeDomains({1, 3}, {4})),
                      Catch::Matchers::ContainsSubstring(
                          "Domain postprocessing attribute 4 has no corresponding entry in "
                          "config[\"Domains\"][\"Materials\"]!"));
  }
}

TEST_CASE("Config Plane Wave", "[config][Serial]")
{
  json domains = {{"Materials", {{{"Attributes", {1, 2, 3}}}}},
                  {"PlaneWave",
                   {{{"Index", 2},
                     {"Excitation", 1},
                     {"Attributes", {3, 1}},
                     {"Direction", "+Z"},
                     {"Polarization", {1.0, 0.0, 0.5}}},
                    {{"Index", 1},
                     {"Excitation", 3},
                     {"Attributes", {2}},
                     {"Direction", {0.0, -1.0, 0.0}},
                     {"Polarization", "-X"},
                     {"Amplitude", 2.5},
                     {"Origin", {0.1, 0.2, 0.3}}}}}};

  SECTION("Plane waves are parsed by index")
  {
    config::DomainData data(domains);
    REQUIRE(data.plane_wave.size() == 2);
    const auto &pw1 = data.plane_wave.at(1);
    CHECK(pw1.excitation == 3);
    CHECK(pw1.attributes == std::vector<int>{2});
    CHECK(pw1.direction == std::array<double, 3>{0.0, -1.0, 0.0});
    CHECK(pw1.polarization == std::array<double, 3>{-1.0, 0.0, 0.0});
    CHECK(pw1.amplitude == 2.5);
    CHECK(pw1.origin == std::array<double, 3>{0.1, 0.2, 0.3});

    // Attributes are sorted; the amplitude and the origin have defaults. The polarization
    // is made orthogonal to the direction by the operator, not by the parser.
    const auto &pw2 = data.plane_wave.at(2);
    CHECK(pw2.excitation == 1);
    CHECK(pw2.attributes == std::vector<int>{1, 3});
    CHECK(pw2.direction == std::array<double, 3>{0.0, 0.0, 1.0});
    CHECK(pw2.polarization == std::array<double, 3>{1.0, 0.0, 0.5});
    CHECK(pw2.amplitude == 1.0);
    CHECK(pw2.origin == std::array<double, 3>{0.0, 0.0, 0.0});
  }

  SECTION("Required fields and unique indices")
  {
    for (const auto *key :
         {"Attributes", "Direction", "Polarization", "Index", "Excitation"})
    {
      json missing = domains;
      missing["PlaneWave"][0].erase(key);
      CHECK_THROWS(config::DomainData(missing));
    }
    json repeated = domains;
    repeated["PlaneWave"][1]["Index"] = 2;
    CHECK_THROWS_WITH(config::DomainData(repeated),
                      Catch::Matchers::ContainsSubstring("Repeated \"Index\""));
  }

  SECTION("Excitation is positive, with one plane wave each")
  {
    json bad = domains;
    bad["PlaneWave"][1]["Excitation"] = 0;
    CHECK_THROWS_WITH(config::DomainData(bad),
                      Catch::Matchers::ContainsSubstring("\"Excitation\" of a plane wave"));
    bad["PlaneWave"][1]["Excitation"] = 1;
    CHECK_THROWS_WITH(config::DomainData(bad),
                      Catch::Matchers::ContainsSubstring(
                          "Plane waves 1 and 2 have the same \"Excitation\" 1"));
  }

  SECTION("Amplitude must be positive and finite")
  {
    for (double amplitude : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()})
    {
      json bad = domains;
      bad["PlaneWave"][1]["Amplitude"] = amplitude;
      CHECK_THROWS_WITH(config::DomainData(bad),
                        Catch::Matchers::ContainsSubstring("\"Amplitude\""));
    }
  }
}

TEST_CASE("Config Interior Boundary Sheets", "[config][Serial]")
{
  // Sheets (for error estimation and interface dielectric postprocessing) and the
  // attributes along which the mesh is cracked, by default and with the deprecated global
  // option.
  json boundaries = {
      {"PEC", {{"Attributes", {1}}}},
      {"PMC", {{"Attributes", {2}}}},
      {"Absorbing", {{"Attributes", {3}}}},
      {"Impedance",
       {{{"Attributes", {4}}, {"Ls", 1.0e-12}},
        {{"Attributes", {5}}, {"Ls", 1.0e-12}, {"Crack", true}}}},
      {"Conductivity",
       {{{"Attributes", {6}}, {"Conductivity", 1.0e7}},
        {{"Attributes", {7}}, {"Conductivity", 1.0e7}, {"Crack", true}}}},
      {"RationalImpedance",
       {{{"Attributes", {8}}, {"Numerator", {1.0}}, {"Denominator", {1.0}}}}},
      {"LumpedPort",
       {{{"Index", 1}, {"Attributes", {9}}, {"R", 50.0}, {"Direction", "+X"}}}},
      {"SurfaceCurrent", {{{"Index", 2}, {"Attributes", {10}}, {"Direction", "+X"}}}},
      {"WavePortPEC", {{"Attributes", {11}}}}};
  config::BoundaryData data(boundaries);
  CHECK_FALSE(data.impedance[0].crack);
  CHECK(data.impedance[1].crack);
  CHECK_FALSE(data.conductivity[0].crack);
  CHECK(data.conductivity[1].crack);
  // Whether "Crack" is given is recorded, to tell an explicit false from the default.
  CHECK_FALSE(data.conductivity[0].crack_given);
  CHECK(data.conductivity[1].crack_given);
  const json explicit_false = {
      {"Attributes", {15}}, {"Conductivity", 1.0e7}, {"Crack", false}};
  const config::ConductivityData cond_false(explicit_false);
  CHECK(cond_false.crack_given);
  CHECK_FALSE(cond_false.crack);
  CHECK_FALSE(data.rational_impedance[0].crack);
  CHECK(data.GetSheetAttributes() == std::vector<int>{1, 4, 5, 6, 7, 8, 9, 10});
  // All impedance sheets are sheets, including purely capacitive ones.
  boundaries["Impedance"][0].erase("Ls");
  boundaries["Impedance"][0]["Cs"] = 1.0e-15;
  config::BoundaryData data_cs(boundaries);
  CHECK(data_cs.GetSheetAttributes() == std::vector<int>{1, 4, 5, 6, 7, 8, 9, 10});
  CHECK(data.GetMeshCrackAttributes(std::nullopt) == std::vector<int>{2, 3, 5, 7});
  CHECK(data.GetMeshCrackAttributes(false).empty());
  CHECK(data.GetMeshCrackAttributes(true) ==
        std::vector<int>{1, 2, 3, 4, 5, 6, 7, 8, 10, 11});

  // Superconductor sheets and flux loop films carry surface currents, but are never
  // cracked (thin films), and flux loop holes are not sheets.
  json sc_boundaries = {
      {"PEC", {{"Attributes", {1}}}},
      {"Superconductor", {{{"Attributes", {12}}, {"KineticInductance", 1.0e-12}}}},
      {"FluxLoop",
       {{{"Index", 1},
         {"FilmAttributes", {13}},
         {"HoleAttributes", {14}},
         {"FluxAmounts", {1.0}}}}}};
  config::BoundaryData sc_data(sc_boundaries);
  CHECK(sc_data.GetSheetAttributes() == std::vector<int>{1, 12, 13});
  CHECK(sc_data.GetMeshCrackAttributes(std::nullopt).empty());
  CHECK(sc_data.GetMeshCrackAttributes(true) == std::vector<int>{1});

  // The option is not available for boundaries which are never cracked.
  json config = {{"Problem", {{"Type", "Eigenmode"}}},
                 {"Model", {{"Mesh", "mesh.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", {{"PEC", {{"Attributes", {1}}}}}},
                 {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
  std::string err = ValidateConfig(config);
  INFO("schema validation error: " << err);
  CHECK(err.empty());
  config["Boundaries"]["PEC"]["Crack"] = true;
  CHECK_FALSE(ValidateConfig(config).empty());
  config["Boundaries"]["PEC"].erase("Crack");
  config["Problem"]["Type"] = "Magnetostatic";
  config["Boundaries"]["Superconductor"] = {
      {{"Attributes", {2}}, {"KineticInductance", 1.0e-12}}};
  CHECK(ValidateConfig(config).empty());
  config["Boundaries"]["Superconductor"][0]["Crack"] = true;
  CHECK_FALSE(ValidateConfig(config).empty());
}

TEST_CASE("Config Boundary Ports", "[config][Serial]")
{
  SECTION("Basic passing config with bool excitation")
  {
    json boundaries = {{"LumpedPort",
                        {{{"Attributes", {5}},
                          {"Index", 1},
                          {"R", 50.0},
                          {"Direction", "+Y"},
                          {"Excitation", true}},
                         {{"Attributes", {16}},
                          {"Index", 2},
                          {"R", 50.0},
                          {"Direction", "-Y"},
                          {"Excitation", false}},
                         {{"Active", false},
                          {"Index", 3},
                          {"Elements",
                           {{{"Attributes", {27}}, {"Direction", "+X"}},
                            {{"Attributes", {38}}, {"Direction", "-X"}}}},
                          {"R", 50.0}}}},
                       {"WavePort",
                        {{{"Attributes", {6}}, {"Index", 4}, {"Excitation", true}},
                         {{"Attributes", {17}}, {"Index", 5}, {"Excitation", false}},
                         {{"Attributes", {18}}, {"Index", 6}, {"Active", false}}}},
                       {"PEC", {{"Attributes", {3}}}},
                       {"Absorbing", {{"Attributes", {4}}}}};
    config::BoundaryData boundary_ex_bool(boundaries);
    CHECK(boundary_ex_bool.waveport.at(4).target == 0.0);
    CHECK(config::WavePortData(json{{"Index", 7}, {"Attributes", {19}}, {"Target", 3.1}})
              .target == 3.1);

    CHECK(boundary_ex_bool.lumpedport.at(1).active);
    CHECK(boundary_ex_bool.lumpedport.at(3).active == false);
    CHECK(boundary_ex_bool.lumpedport.at(1).excitation != 0);
    CHECK(boundary_ex_bool.lumpedport.at(3).excitation == 0);
    CHECK(boundary_ex_bool.waveport.at(5).excitation == 0);
    CHECK(boundary_ex_bool.waveport.at(6).excitation == 0);

    // Equivalent config with int excitation.
    json boundaries_int = {{"LumpedPort",
                            {{{"Attributes", {5}},
                              {"Index", 1},
                              {"R", 50.0},
                              {"Direction", "+Y"},
                              {"Excitation", 1}},
                             {{"Attributes", {16}},
                              {"Index", 2},
                              {"R", 50.0},
                              {"Direction", "-Y"},
                              {"Excitation", 0}},
                             {{"Active", false},
                              {"Index", 3},
                              {"Elements",
                               {{{"Attributes", {27}}, {"Direction", "+X"}},
                                {{"Attributes", {38}}, {"Direction", "-X"}}}},
                              {"R", 50.0}}}},
                           {"WavePort",
                            {{{"Attributes", {6}}, {"Index", 4}, {"Excitation", 1}},
                             {{"Attributes", {17}}, {"Index", 5}, {"Excitation", 0}},
                             {{"Attributes", {18}}, {"Index", 6}, {"Active", false}}}},
                           {"PEC", {{"Attributes", {3}}}},
                           {"Absorbing", {{"Attributes", {4}}}}};
    config::BoundaryData boundary_ex_int(boundaries_int);

    REQUIRE(boundary_ex_bool.lumpedport.size() == boundary_ex_int.lumpedport.size());
    auto it_int = boundary_ex_int.lumpedport.begin();
    auto it_bool = boundary_ex_bool.lumpedport.begin();
    for (; it_int != boundary_ex_int.lumpedport.end(); it_int++, it_bool++)
    {
      CHECK(it_bool->first == it_int->first);
      CHECK(it_bool->second.excitation == it_int->second.excitation);
    }
  }

  SECTION("Repeated index within LumpedPort throws")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}},
           {"Index", 1},
           {"R", 50},
           {"Direction", "+Y"},
           {"Excitation", true}},
          {{"Attributes", {16}},
           {"Index", 1},
           {"R", 50},
           {"Direction", "-Y"},
           {"Excitation", false}}}},
        {"WavePort", {{{"Attributes", {6}}, {"Index", 2}, {"Excitation", true}}}}};
    CHECK_THROWS(config::BoundaryData(boundaries));
  }

  SECTION("Repeated index within WavePort throws")
  {
    json boundaries = {{"LumpedPort",
                        {{{"Attributes", {5}},
                          {"Index", 1},
                          {"R", 50},
                          {"Direction", "+Y"},
                          {"Excitation", true}}}},
                       {"WavePort",
                        {{{"Attributes", {6}}, {"Index", 2}, {"Excitation", true}},
                         {{"Attributes", {7}}, {"Index", 2}, {"Excitation", true}}}}};
    CHECK_THROWS(config::BoundaryData(boundaries));
  }

  SECTION("Repeated index cross-array fails validation")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}},
           {"Index", 1},
           {"R", 50},
           {"Direction", "+Y"},
           {"Excitation", true}},
          {{"Attributes", {16}},
           {"Index", 2},
           {"R", 50},
           {"Direction", "-Y"},
           {"Excitation", false}}}},
        {"WavePort", {{{"Attributes", {6}}, {"Index", 1}, {"Excitation", true}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());
  }

  SECTION("FloquetPort repeated index cross-array fails validation")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}}, {"Index", 1}, {"R", 50}, {"Direction", "+Y"}}}},
        {"FloquetPort", {{{"Attributes", {6}}, {"Index", 1}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());
  }

  SECTION("Mislabeled excitation index fails validation")
  {
    json boundaries1 = {
        {"LumpedPort",
         {{{"Attributes", {5}},
           {"Index", 1},
           {"R", 50},
           {"Direction", "+Y"},
           {"Excitation", 2}}}},
        {"WavePort", {{{"Attributes", {6}}, {"Index", 2}, {"Excitation", 1}}}}};
    config::BoundaryData bd1(boundaries1);
    CHECK(config::Validate(bd1).has_value());

    json boundaries2 = {
        {"LumpedPort",
         {{{"Attributes", {5}},
           {"Index", 1},
           {"R", 50},
           {"Direction", "+Y"},
           {"Excitation", 2}}}},
        {"WavePort", {{{"Attributes", {6}}, {"Index", 2}, {"Excitation", 0}}}}};
    config::BoundaryData bd2(boundaries2);
    CHECK(config::Validate(bd2).has_value());
  }

  SECTION("FloquetPort mislabeled excitation index fails validation")
  {
    json boundaries = {
        {"FloquetPort", {{{"Attributes", {6}}, {"Index", 3}, {"Excitation", 2}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());
  }

  SECTION("FloquetPort bool excitation upgrades to port index")
  {
    json boundaries = {
        {"FloquetPort", {{{"Attributes", {6}}, {"Index", 3}, {"Excitation", true}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(boundary_data.floquetport.at(3).excitation == 3);
    CHECK(!config::Validate(boundary_data).has_value());
  }

  SECTION("FloquetPort excitation is not upgraded for invalid excitation maps")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}},
           {"Index", 2},
           {"R", 50},
           {"Direction", "+Y"},
           {"Excitation", 3}}}},
        {"FloquetPort", {{{"Attributes", {6}}, {"Index", 4}, {"Excitation", true}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(boundary_data.floquetport.at(4).excitation == 1);
    CHECK(config::Validate(boundary_data).has_value());
  }

  SECTION("Upgrade excitation index 1")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}}, {"Index", 1}, {"R", 50}, {"Direction", "+Y"}},
          {{"Attributes", {16}},
           {"Index", 2},
           {"R", 50},
           {"Direction", "-Y"},
           {"Excitation", true}}}},
        {"WavePort",
         {{{"Attributes", {6}}, {"Index", 4}}, {{"Attributes", {17}}, {"Index", 5}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(boundary_data.lumpedport.at(1).excitation == 0);
    CHECK(boundary_data.lumpedport.at(2).excitation == 2);
    CHECK(boundary_data.waveport.at(4).excitation == 0);
    CHECK(boundary_data.waveport.at(5).excitation == 0);
  }

  SECTION("Upgrade excitation index 2")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}}, {"Index", 1}, {"R", 50}, {"Direction", "+Y"}},
          {{"Attributes", {16}},
           {"Index", 2},
           {"R", 50},
           {"Direction", "-Y"},
           {"Excitation", 1}}}},
        {"WavePort",
         {{{"Attributes", {6}}, {"Index", 4}}, {{"Attributes", {17}}, {"Index", 5}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(boundary_data.lumpedport.at(1).excitation == 0);
    CHECK(boundary_data.lumpedport.at(2).excitation == 2);
    CHECK(boundary_data.waveport.at(4).excitation == 0);
    CHECK(boundary_data.waveport.at(5).excitation == 0);
  }

  SECTION("Upgrade excitation index 3")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}}, {"Index", 1}, {"R", 50}, {"Direction", "+Y"}},
          {{"Attributes", {16}}, {"Index", 2}, {"R", 50}, {"Direction", "-Y"}}}},
        {"WavePort",
         {{{"Attributes", {6}}, {"Index", 4}, {"Excitation", true}},
          {{"Attributes", {17}}, {"Index", 5}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(boundary_data.lumpedport.at(1).excitation == 0);
    CHECK(boundary_data.lumpedport.at(2).excitation == 0);
    CHECK(boundary_data.waveport.at(4).excitation == 4);
    CHECK(boundary_data.waveport.at(5).excitation == 0);
  }

  SECTION("Upgrade excitation index 4")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}},
           {"Index", 1},
           {"R", 50},
           {"Direction", "+Y"},
           {"Excitation", true}},
          {{"Attributes", {16}}, {"Index", 2}, {"R", 50}, {"Direction", "-Y"}}}},
        {"WavePort",
         {{{"Attributes", {6}}, {"Index", 4}, {"Excitation", true}},
          {{"Attributes", {17}}, {"Index", 5}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(boundary_data.lumpedport.at(1).excitation == 1);
    CHECK(boundary_data.lumpedport.at(2).excitation == 0);
    CHECK(boundary_data.waveport.at(4).excitation == 1);
    CHECK(boundary_data.waveport.at(5).excitation == 0);
  }

  SECTION("Shared excitation valid")
  {
    json boundaries = {{"LumpedPort",
                        {{{"Attributes", {5}},
                          {"Index", 1},
                          {"R", 50},
                          {"Direction", "+Y"},
                          {"Excitation", 1}},
                         {{"Attributes", {6}},
                          {"Index", 2},
                          {"R", 50},
                          {"Direction", "-Y"},
                          {"Excitation", 1}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    CHECK(boundary_data.lumpedport.at(1).excitation == 1);
    CHECK(boundary_data.lumpedport.at(2).excitation == 1);
  }

  SECTION("Multi-excitation valid")
  {
    json boundaries = {{"LumpedPort",
                        {{{"Attributes", {5}},
                          {"Index", 1},
                          {"R", 50},
                          {"Direction", "+Y"},
                          {"Excitation", 1}},
                         {{"Attributes", {6}},
                          {"Index", 2},
                          {"R", 50},
                          {"Direction", "-Y"},
                          {"Excitation", 2}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    CHECK(boundary_data.lumpedport.at(1).excitation == 1);
    CHECK(boundary_data.lumpedport.at(2).excitation == 2);
  }

  SECTION("Terminal duplicate index fails validation")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}}, {"Index", 1}, {"R", 50}, {"Direction", "+Y"}}}},
        {"Terminal", {{{"Attributes", {6}}, {"Index", 1}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());
  }

  SECTION("SurfaceCurrent duplicate index fails validation")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}}, {"Index", 1}, {"R", 50}, {"Direction", "+Y"}}}},
        {"SurfaceCurrent", {{{"Attributes", {6}}, {"Index", 1}, {"Direction", "+X"}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());
  }

  SECTION("SurfaceCurrent and FluxLoop combination parses")
  {
    json boundaries = {{"SurfaceCurrent",
                        {{{"Attributes", {6}},
                          {"Index", 1},
                          {"Direction", "+X"},
                          {"Aperture", {{"Attributes", {7}}, {"Direction", "+Z"}}}}}},
                       {"FluxLoop",
                        {{{"Index", 2},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {9}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    CHECK(boundary_data.current.size() == 1);
    CHECK(boundary_data.fluxloop.size() == 1);
    REQUIRE(boundary_data.current.at(1).elements.at(0).aperture);
    CHECK(boundary_data.current.at(1).elements.at(0).aperture->attributes ==
          std::vector<int>{7});
  }

  SECTION("FluxLoop excitation defaults to the loop index")
  {
    json boundaries = {{"FluxLoop",
                        {{{"Index", 1},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {9}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"}},
                         {{"Index", 3},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {10}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    CHECK(boundary_data.fluxloop.at(1).excitation == 1);
    CHECK(boundary_data.fluxloop.at(3).excitation == 3);
  }

  SECTION("FluxLoop shared excitation groups the loops")
  {
    json boundaries = {{"FluxLoop",
                        {{{"Index", 1},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {9}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"},
                          {"Excitation", 2}},
                         {{"Index", 3},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {10}},
                          {"FluxAmounts", {-0.5}},
                          {"Direction", "+Z"},
                          {"Excitation", 2}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    CHECK(boundary_data.fluxloop.at(1).excitation == 2);
    CHECK(boundary_data.fluxloop.at(3).excitation == 2);
  }

  SECTION("FluxLoop bool excitation upgrades to the loop index")
  {
    json boundaries = {{"FluxLoop",
                        {{{"Index", 1},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {9}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"},
                          {"Excitation", false}},
                         {{"Index", 3},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {10}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"},
                          {"Excitation", true}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    CHECK(boundary_data.fluxloop.at(1).excitation == 0);
    CHECK(boundary_data.fluxloop.at(3).excitation == 3);
  }

  SECTION("FluxLoop mislabeled single excitation fails validation")
  {
    json boundaries = {{"FluxLoop",
                        {{{"Index", 1},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {9}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"},
                          {"Excitation", 2}},
                         {{"Index", 3},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {10}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());
  }

  SECTION("Grouped FluxLoop excitation must not collide with a SurfaceCurrent index")
  {
    json boundaries = {{"SurfaceCurrent",
                        {{{"Attributes", {6}},
                          {"Index", 2},
                          {"Direction", "+X"},
                          {"Aperture", {{"Attributes", {7}}, {"Direction", "+Z"}}}}}},
                       {"FluxLoop",
                        {{{"Index", 1},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {9}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"},
                          {"Excitation", 2}},
                         {{"Index", 3},
                          {"FilmAttributes", {8}},
                          {"HoleAttributes", {10}},
                          {"FluxAmounts", {1.0}},
                          {"Direction", "+Z"},
                          {"Excitation", 2}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());
    boundaries["SurfaceCurrent"][0]["Index"] = 4;
    CHECK(!config::Validate(config::BoundaryData(boundaries)).has_value());
    // A lone loop under a foreign excitation index next to the group collides too.
    boundaries["FluxLoop"].push_back({{"Index", 5},
                                      {"FilmAttributes", {8}},
                                      {"HoleAttributes", {11}},
                                      {"FluxAmounts", {1.0}},
                                      {"Direction", "+Z"},
                                      {"Excitation", 4}});
    auto error = config::Validate(config::BoundaryData(boundaries));
    REQUIRE(error.has_value());
    CHECK_THAT(*error,
               Catch::Matchers::ContainsSubstring("FluxLoop \"Excitation\" 4 collides"));
  }

  SECTION("Excited FluxLoop must have a nonzero FluxAmounts")
  {
    json loop = {{"Index", 1},
                 {"FilmAttributes", {8}},
                 {"HoleAttributes", {9}},
                 {"FluxAmounts", {0.0}},
                 {"Direction", "+Z"}};
    CHECK_THROWS(config::FluxLoopData(loop));
    loop["Excitation"] = 0;
    CHECK(config::FluxLoopData(loop).excitation == 0);
  }

  SECTION("SurfaceCurrent Aperture is element-owned, sorted, and normalized")
  {
    json boundaries = {
        {"SurfaceCurrent",
         {{{"Attributes", {6}}, {"Index", 1}, {"Direction", "+X"}},
          {{"Attributes", {7}},
           {"Index", 2},
           {"Direction", "+X"},
           {"Aperture", {{"Attributes", {7, 5, 6}}, {"Direction", {0.0, 0.0, 2.0}}}}},
          {{"Index", 3},
           {"Elements",
            {{{"Attributes", {8}},
              {"Direction", "+X"},
              {"Aperture", {{"Attributes", {10}}, {"Direction", "+Z"}}}},
             {{"Attributes", {9}},
              {"Direction", "-X"},
              {"Aperture", {{"Attributes", {12, 11}}, {"Direction", "-Z"}}}}}}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    CHECK(!boundary_data.current.at(1).elements.at(0).aperture);

    const auto &single = boundary_data.current.at(2).elements.at(0).aperture;
    REQUIRE(single);
    CHECK(single->attributes == std::vector<int>{5, 6, 7});
    CHECK(single->direction[0] == 0.0);
    CHECK(single->direction[1] == 0.0);
    CHECK(single->direction[2] == 1.0);

    const auto &multi = boundary_data.current.at(3).elements;
    REQUIRE(multi.size() == 2);
    REQUIRE(multi[0].aperture);
    REQUIRE(multi[1].aperture);
    CHECK(multi[0].aperture->attributes == std::vector<int>{10});
    CHECK(multi[0].aperture->direction[2] == 1.0);
    CHECK(multi[1].aperture->attributes == std::vector<int>{11, 12});
    CHECK(multi[1].aperture->direction[2] == -1.0);
  }

  SECTION("SurfaceCurrent InactiveMode is optional and parses per port")
  {
    json boundaries = {{"SurfaceCurrent",
                        {{{"Attributes", {4}}, {"Index", 1}, {"Direction", "+X"}},
                         {{"Attributes", {5}},
                          {"Index", 2},
                          {"Direction", "+X"},
                          {"InactiveMode", "Open"}},
                         {{"Attributes", {6}},
                          {"Index", 3},
                          {"Direction", "+X"},
                          {"InactiveMode", "Short"}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    // Unset when not specified so the global default applies for that port.
    CHECK(!boundary_data.current.at(1).inactive_port_mode.has_value());
    REQUIRE(boundary_data.current.at(2).inactive_port_mode.has_value());
    CHECK(boundary_data.current.at(2).inactive_port_mode.value() == InactivePortMode::OPEN);
    REQUIRE(boundary_data.current.at(3).inactive_port_mode.has_value());
    CHECK(boundary_data.current.at(3).inactive_port_mode.value() ==
          InactivePortMode::SHORT);
  }

  SECTION("WavePort ComplexCoarseSolve is optional and parses per port")
  {
    json boundaries = {
        {"WavePort",
         {{{"Attributes", {4}}, {"Index", 1}},
          {{"Attributes", {5}}, {"Index", 2}, {"ComplexCoarseSolve", true}},
          {{"Attributes", {6}}, {"Index", 3}, {"ComplexCoarseSolve", false}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(!config::Validate(boundary_data).has_value());
    // Unset when not specified so the global linear solver settings apply for that port.
    CHECK(!boundary_data.waveport.at(1).complex_coarse_solve.has_value());
    REQUIRE(boundary_data.waveport.at(2).complex_coarse_solve.has_value());
    CHECK(boundary_data.waveport.at(2).complex_coarse_solve.value());
    REQUIRE(boundary_data.waveport.at(3).complex_coarse_solve.has_value());
    CHECK_FALSE(boundary_data.waveport.at(3).complex_coarse_solve.value());
  }
}

TEST_CASE("Config Index pools of the schema", "[config][Serial]")
{
  // The "Index" values whose schemas carry the same "x-palace-index-pool" must be unique
  // across those sections, and the others only within their own array. Tools read the
  // pools from the schema: check that config::Validate agrees on every pair of sections.
  const auto &schema_map = schema::GetSchemaMap();
  auto it = schema_map.find("config-schema.json");
  REQUIRE(it != schema_map.end());
  const json root = json::parse(it->second);
  std::map<std::string, std::string> pools, domain_pools;
  CollectIndexPools(root, root.at(json::json_pointer("/properties/Boundaries")), "", pools);
  CollectIndexPools(root, root.at(json::json_pointer("/properties/Domains")), "",
                    domain_pools);

  // config::Validate checks the pools of config["Boundaries"] only.
  CHECK_FALSE(domain_pools.empty());
  for (const auto &[section, pool] : domain_pools)
  {
    INFO("Domains section: " << section);
    CHECK(pool.empty());
  }

  // A minimal entry, without its "Index", of each section of config["Boundaries"] with an
  // "Index".
  const std::map<std::string, json> entries = {
      {"LumpedPort", {{"Attributes", {1}}, {"R", 50.0}, {"Direction", "+X"}}},
      {"WavePort", {{"Attributes", {2}}}},
      {"FloquetPort", {{"Attributes", {3}}}},
      {"SurfaceCurrent", {{"Attributes", {4}}, {"Direction", "+X"}}},
      {"FluxLoop",
       {{"FilmAttributes", {5}},
        {"HoleAttributes", {6}},
        {"FluxAmounts", {1.0}},
        {"Direction", "+Z"}}},
      {"Terminal", {{"Attributes", {7}}}},
      {"Postprocessing/SurfaceFlux", {{"Attributes", {8}}, {"Type", "Electric"}}},
      {"Postprocessing/Dielectric",
       {{"Attributes", {9}}, {"Thickness", 1.0}, {"Permittivity", 1.0}}},
      {"Postprocessing/Impedance", {{"VoltageAttributes", {10}}}},
      {"Postprocessing/Voltage", {{"VoltageAttributes", {11}}}}};
  for (const auto &[section, pool] : pools)
  {
    INFO("Boundaries section with an \"Index\" without an entry in this test: " << section);
    CHECK(entries.contains(section));
  }
  REQUIRE(entries.size() == pools.size());

  // With "Index" 1 in both sections, config::Validate reports a duplicate if and only if
  // they share a pool.
  for (auto a = entries.begin(); a != entries.end(); ++a)
  {
    for (auto b = std::next(a); b != entries.end(); ++b)
    {
      json boundaries = json::object();
      for (auto [section, entry] : {*a, *b})
      {
        entry["Index"] = 1;
        boundaries[json::json_pointer("/" + section)].push_back(entry);
      }
      INFO("Sections: " << a->first << " and " << b->first);
      CHECK(ValidateConfig(boundaries, "Boundaries").empty());
      const auto err = config::Validate(config::BoundaryData(boundaries));
      const auto &pool = pools.at(a->first);
      const bool shared = !pool.empty() && pool == pools.at(b->first);
      CHECK((err && err->find("Duplicate \"Index\"") != std::string::npos) == shared);
    }
  }
}

TEST_CASE("Config port excitations with plane waves", "[config][Serial]")
{
  // A single port with "Excitation" 1 is upgraded to its "Index" for the S-parameters, and
  // otherwise single ports must give their "Index" as "Excitation". There are none with
  // plane waves, which share the excitation indices of the ports: these are kept as given.
  json config = {
      {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
      {"Model", {{"Mesh", "test.msh"}}},
      {"Domains",
       {{"Materials", {{{"Attributes", {1, 2}}}}},
        {"PlaneWave",
         {{{"Index", 2},
           {"Excitation", 1},
           {"Attributes", {1}},
           {"Direction", "+Z"},
           {"Polarization", "+X"}}}}}},
      {"Boundaries",
       {{"LumpedPort",
         {{{"Index", 3},
           {"Attributes", {3}},
           {"R", 50.0},
           {"Direction", "+X"},
           {"Excitation", 1}}}}}},
      {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}}}}}};
  // The excitation index of the port, and whether a warning tells that it is excited with
  // the plane wave.
  auto PortExcitation = [&config]()
  {
    int excitation = 0;
    const auto out = test::CaptureStdout(
        [&] { excitation = IoData(config, false).boundaries.lumpedport.at(3).excitation; });
    return std::pair(excitation,
                     out.find("Port 3 is excited with plane wave 2 (excitation 1)") !=
                         std::string::npos);
  };
  CHECK(PortExcitation() == std::pair(1, true));
  config["Boundaries"]["LumpedPort"][0]["Excitation"] = true;
  CHECK(PortExcitation() == std::pair(1, true));
  config["Boundaries"]["LumpedPort"][0]["Excitation"] = 2;
  CHECK(PortExcitation() == std::pair(2, false));  // Alone in its excitation

  config["Domains"].erase("PlaneWave");
  CHECK_THROWS_WITH(PortExcitation(), Catch::Matchers::ContainsSubstring(
                                          "\"Excitation\" must match \"Index\""));
  config["Boundaries"]["LumpedPort"][0]["Excitation"] = 1;
  CHECK(PortExcitation() == std::pair(3, false));
}

TEST_CASE("LumpedPort excitation weight", "[config][Serial]")
{
  using Catch::Matchers::ContainsSubstring;

  auto MakePort = [](const json &extra)
  {
    json port = {{"Index", 3},
                 {"Attributes", {5}},
                 {"R", 50.0},
                 {"Direction", "+Y"},
                 {"Excitation", true}};
    port.update(extra);
    return port;
  };

  SECTION("Defaults are unit amplitude and zero phase")
  {
    config::LumpedPortData excited(MakePort(json::object()));
    CHECK(excited.excitation_amplitude == 1.0);
    CHECK(excited.excitation_phase == 0.0);

    // A port without excitation also has the default weight.
    json passive = MakePort(json::object());
    passive.erase("Excitation");
    config::LumpedPortData unexcited(passive);
    CHECK(unexcited.excitation == 0);
    CHECK(unexcited.excitation_amplitude == 1.0);
    CHECK(unexcited.excitation_phase == 0.0);
  }

  SECTION("Parsed values")
  {
    config::LumpedPortData port(
        MakePort({{"ExcitationAmplitude", 2.5}, {"ExcitationPhase", -45.0}}));
    CHECK(port.excitation != 0);
    CHECK(port.excitation_amplitude == 2.5);
    CHECK(port.excitation_phase == -45.0);

    // Integer values and a multielement port with an integer excitation index.
    json elements = {{"Index", 4},
                     {"R", 75.0},
                     {"Excitation", 2},
                     {"ExcitationAmplitude", 3},
                     {"ExcitationPhase", 90},
                     {"Elements",
                      {{{"Attributes", {2}}, {"Direction", "+X"}},
                       {{"Attributes", {9}}, {"Direction", "+Y"}}}}};
    config::LumpedPortData multi(elements);
    CHECK(multi.excitation == 2);
    CHECK(multi.excitation_amplitude == 3.0);
    CHECK(multi.excitation_phase == 90.0);
  }

  SECTION("Amplitude must be positive and finite")
  {
    CHECK_THROWS_WITH(config::LumpedPortData(MakePort({{"ExcitationAmplitude", 0.0}})),
                      ContainsSubstring("ExcitationAmplitude"));
    CHECK_THROWS(config::LumpedPortData(MakePort({{"ExcitationAmplitude", -1.0}})));
    CHECK_THROWS(config::LumpedPortData(
        MakePort({{"ExcitationAmplitude", std::numeric_limits<double>::infinity()}})));
    CHECK_THROWS(config::LumpedPortData(
        MakePort({{"ExcitationAmplitude", std::numeric_limits<double>::quiet_NaN()}})));
  }

  SECTION("Phase must be finite")
  {
    CHECK_THROWS_WITH(config::LumpedPortData(MakePort(
                          {{"ExcitationPhase", std::numeric_limits<double>::infinity()}})),
                      ContainsSubstring("ExcitationPhase"));
  }

  SECTION("Weight keys require an excitation")
  {
    for (const auto &key : {"ExcitationAmplitude", "ExcitationPhase"})
    {
      CAPTURE(key);

      // No "Excitation" key.
      json missing = MakePort({{key, 1.0}});
      missing.erase("Excitation");
      CHECK_THROWS_WITH(config::LumpedPortData(missing),
                        ContainsSubstring("require a nonzero \"Excitation\""));

      // Explicitly not excited, as a boolean and as an index.
      CHECK_THROWS(config::LumpedPortData(MakePort({{key, 1.0}, {"Excitation", false}})));
      CHECK_THROWS(config::LumpedPortData(MakePort({{key, 1.0}, {"Excitation", 0}})));
    }
  }

  SECTION("Transient simulations reject a complex weight")
  {
    auto MakeConfig = [&](const json &extra)
    {
      return json{
          {"Problem", {{"Type", "Transient"}, {"Output", "test_output"}}},
          {"Model", {{"Mesh", "test.msh"}}},
          {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
          {"Boundaries", {{"LumpedPort", json::array({MakePort(extra)})}}},
          {"Solver",
           {{"Transient",
             {{"Excitation", "Sinusoidal"}, {"MaxTime", 1.0}, {"TimeStep", 0.01}}}}}};
    };

    CHECK_NOTHROW(IoData(MakeConfig(json::object()), false));
    CHECK_THROWS_WITH(IoData(MakeConfig({{"ExcitationPhase", 30.0}}), false),
                      ContainsSubstring("ExcitationPhase"));
    CHECK_THROWS_WITH(IoData(MakeConfig({{"ExcitationPhase", 30.0}}), false),
                      ContainsSubstring("multiple of 180"));
    CHECK_THROWS(IoData(MakeConfig({{"ExcitationPhase", -90.0}}), false));
    CHECK_THROWS(IoData(MakeConfig({{"ExcitationPhase", 270.0}}), false));

    // A multiple of 180 degrees gives a real weight, and the amplitude is unrestricted.
    CHECK_NOTHROW(IoData(MakeConfig({{"ExcitationPhase", 180.0}}), false));
    CHECK_NOTHROW(IoData(MakeConfig({{"ExcitationPhase", -180.0}}), false));
    CHECK_NOTHROW(IoData(MakeConfig({{"ExcitationPhase", 360.0}}), false));
    CHECK_NOTHROW(IoData(MakeConfig({{"ExcitationAmplitude", 2.0}}), false));

    // Driven simulations accept any phase.
    json driven = MakeConfig({{"ExcitationPhase", 30.0}});
    driven["Problem"]["Type"] = "Driven";
    driven["Solver"] = {
        {"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}};
    CHECK_NOTHROW(IoData(driven, false));
  }

  SECTION("Concretized configuration keeps the weight and re-parses")
  {
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries",
         {{"LumpedPort",
           json::array({MakePort({{"ExcitationAmplitude", 2.0}, {"ExcitationPhase", 30.0}}),
                        json{{"Index", 4},
                             {"Attributes", {6}},
                             {"R", 50.0},
                             {"Direction", "-Y"}}})}}},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    // The weight is emitted for the excited port only, because the parser rejects it on a
    // port without an excitation.
    const auto &j_ports = config["Boundaries"]["LumpedPort"];
    CHECK(j_ports[0]["ExcitationAmplitude"].get<double>() == 2.0);
    CHECK(j_ports[0]["ExcitationPhase"].get<double>() == 30.0);
    CHECK_FALSE(j_ports[1].contains("ExcitationAmplitude"));
    CHECK_FALSE(j_ports[1].contains("ExcitationPhase"));

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);
    CHECK(iodata2.boundaries.lumpedport.at(3).excitation_amplitude == 2.0);
    CHECK(iodata2.boundaries.lumpedport.at(3).excitation_phase == 30.0);
    CHECK(iodata2.boundaries.lumpedport.at(4).excitation_amplitude == 1.0);
  }
}

TEST_CASE("Config Driven Solver", "[config][Serial]")
{
  using namespace Catch::Matchers;
  constexpr double delta_eps = 1.0e-9;

  SECTION("Base uniform sample")
  {
    json driven = {{"MinFreq", 0.1},
                   {"MaxFreq", 1.1},
                   {"FreqStep", 0.1},
                   {"SaveStep", 2},
                   {"Restart", 3}};
    config::DrivenSolverData driven_solver(driven);

    auto sample_f = std::vector{0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1};
    auto save_indices = std::vector<size_t>{0, 2, 4, 6, 8, 10};

    for (size_t i = 0; i < sample_f.size(); ++i)
    {
      CHECK_THAT(driven_solver.sample_f[i], WithinAbs(sample_f[i], delta_eps));
    }
    CHECK(driven_solver.save_indices == save_indices);
    CHECK(driven_solver.prom_indices == std::vector{0, sample_f.size() - 1});
  }

  SECTION("Uniform freq step with Samples")
  {
    json driven = {
        {"MinFreq", 0.1},
        {"MaxFreq", 1.1},
        {"FreqStep", 0.1},
        {"SaveStep", 2},
        {"Samples",
         {{{"MinFreq", 0.1}, {"MaxFreq", 1.1}, {"FreqStep", 0.1}, {"SaveStep", 2}}}}};
    config::DrivenSolverData driven_solver(driven);

    auto sample_f = std::vector{0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1};
    auto save_indices = std::vector<size_t>{0, 2, 4, 6, 8, 10};

    for (size_t i = 0; i < sample_f.size(); ++i)
    {
      CHECK_THAT(driven_solver.sample_f[i], WithinAbs(sample_f[i], delta_eps));
    }
    CHECK(driven_solver.save_indices == save_indices);
    CHECK(driven_solver.prom_indices == std::vector{0, sample_f.size() - 1});
  }

  SECTION("Uniform NSample")
  {
    json driven = {
        {"Samples",
         {{{"MinFreq", 0.0}, {"MaxFreq", 1.0}, {"NSample", 9}, {"SaveStep", 2}}}}};
    config::DrivenSolverData driven_solver(driven);

    auto sample_f = std::vector{0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0};
    auto save_indices = std::vector<size_t>{0, 2, 4, 6, 8};

    for (size_t i = 0; i < sample_f.size(); ++i)
    {
      CHECK_THAT(driven_solver.sample_f[i], WithinAbs(sample_f[i], delta_eps));
    }
    CHECK(driven_solver.save_indices == save_indices);
    CHECK(driven_solver.prom_indices == std::vector{0, sample_f.size() - 1});
  }

  SECTION("Paired uniform sample")
  {
    json driven = {
        {"Samples",
         {{{"MinFreq", 0.0}, {"MaxFreq", 1.0}, {"NSample", 5}, {"SaveStep", 2}},
          {{"MinFreq", 0.0}, {"MaxFreq", 10.0}, {"NSample", 5}, {"SaveStep", 1}}}}};
    config::DrivenSolverData driven_solver(driven);

    auto sample_f = std::vector{0.0, 0.25, 0.5, 0.75, 1.0, 2.5, 5.0, 7.5, 10.0};
    auto save_indices = std::vector<size_t>{0, 2, 4, 5, 6, 7, 8};

    for (size_t i = 0; i < sample_f.size(); ++i)
    {
      CHECK_THAT(driven_solver.sample_f[i], WithinAbs(sample_f[i], delta_eps));
    }
    CHECK(driven_solver.save_indices == save_indices);
    CHECK(driven_solver.prom_indices == std::vector{0, sample_f.size() - 1});
  }

  SECTION("Uniform with point samples")
  {
    json driven = {{"Samples",
                    {{{"MinFreq", 0.0}, {"MaxFreq", 1.0}, {"NSample", 9}, {"SaveStep", 2}},
                     {{"Freq", {0.15, 0.35, 0.55}}, {"SaveStep", 1}, {"AddToPROM", true}}}},
                   {"Save", {0.0, 0.35, 1.0}},
                   {"AdaptiveTol", 1e-3}};
    config::DrivenSolverData driven_solver(driven);

    auto sample_f = std::vector{0.0, 0.125, 0.15,  0.25, 0.35,  0.375,
                                0.5, 0.55,  0.625, 0.75, 0.875, 1.0};
    auto save_indices = std::vector<size_t>{0, 2, 3, 4, 6, 7, 9, 11};
    auto prom_indices = std::vector<size_t>{0, sample_f.size() - 1, 2, 4, 7};

    for (size_t i = 0; i < sample_f.size(); ++i)
    {
      CHECK_THAT(driven_solver.sample_f[i], WithinAbs(sample_f[i], delta_eps));
    }
    CHECK(driven_solver.save_indices == save_indices);
    CHECK(driven_solver.prom_indices == prom_indices);
  }

  SECTION("Log with point samples")
  {
    json driven = {{"Samples",
                    {{{"Type", "Log"},
                      {"MinFreq", 0.1},
                      {"MaxFreq", 1.0},
                      {"NSample", 5},
                      {"SaveStep", 2}},
                     {{"Freq", {0.15, 0.35, 0.55}}, {"SaveStep", 1}, {"AddToPROM", true}}}},
                   {"AdaptiveTol", 1e-3}};
    config::DrivenSolverData driven_solver(driven);

    auto sample_f = std::vector{0.1,  0.15, 0.1778279410038923, 0.31622776601683794,
                                0.35, 0.55, 0.5623413251903491, 1.0};
    auto save_indices = std::vector<size_t>{0, 1, 3, 4, 5, 7};
    auto prom_indices = std::vector<size_t>{0, sample_f.size() - 1, 1, 4, 5};

    for (size_t i = 0; i < sample_f.size(); ++i)
    {
      CHECK_THAT(driven_solver.sample_f[i], WithinAbs(sample_f[i], delta_eps));
    }
    CHECK(driven_solver.save_indices == save_indices);
    CHECK(driven_solver.prom_indices == prom_indices);
  }

  SECTION("Save and PROM samples which differ from the sample frequencies by rounding")
  {
    // Same frequency with different rounding, as from two overlapping ranges.
    const double f_sweep = 7.85, f_prom = std::nextafter(7.85, 8.0);
    REQUIRE(f_prom != f_sweep);
    json driven = {{"Samples",
                    {{{"Freq", {6.0, 7.0, f_sweep, 8.0}}},
                     {{"Freq", {f_prom}}, {"SaveStep", 1}, {"AddToPROM", true}},
                     {{"Freq", {std::nextafter(8.0, 9.0)}}, {"AddToPROM", true}}}},
                   {"AdaptiveTol", 1e-3}};
    config::DrivenSolverData driven_solver(driven);

    CHECK(driven_solver.sample_f == std::vector{6.0, 7.0, f_sweep, 8.0});
    CHECK(driven_solver.save_indices == std::vector<size_t>{2});
    CHECK(driven_solver.prom_indices == std::vector<size_t>{0, 3, 2});
  }

  SECTION("Invalid configs throw")
  {
    // Empty
    CHECK_THROWS(config::DrivenSolverData(json::object()));

    // Mismatch type - Point with range
    json mismatch1 = {{"Samples",
                       {{{"Type", "Point"},
                         {"MinFreq", 0.0},
                         {"MaxFreq", 1.0},
                         {"NSample", 11},
                         {"SaveStep", 2}}}}};
    CHECK_THROWS(config::DrivenSolverData(mismatch1));

    // Mismatch type - Log with FreqStep
    json mismatch2 = {{"Samples",
                       {{{"Type", "Log"},
                         {"MinFreq", 0.1},
                         {"MaxFreq", 1.0},
                         {"FreqStep", 11},
                         {"SaveStep", 2}}}}};
    CHECK_THROWS(config::DrivenSolverData(mismatch2));

    // Mismatch type - Linear with Freq array
    json mismatch3 = {{"Samples", {{{"Type", "Linear"}, {"Freq", {0.11, 0.22, 0.34}}}}}};
    CHECK_THROWS(config::DrivenSolverData(mismatch3));

    // Invalid save frequency
    json invalid_save = {
        {"Samples",
         {{{"MinFreq", 0.0}, {"MaxFreq", 1.0}, {"NSample", 11}, {"SaveStep", 2}},
          {{"Freq", {0.15, 0.35, 0.55}}, {"SaveStep", 1}, {"AddToPROM", true}}}},
        {"Save", {0.05}},
        {"AdaptiveTol", 1e-3}};
    CHECK_THROWS(config::DrivenSolverData(invalid_save));

    // Nonpositive deprecated FreqStep
    json zero_step = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.0}};
    CHECK_THROWS_WITH(config::DrivenSolverData(zero_step),
                      Catch::Matchers::ContainsSubstring("Invalid range"));
    json negative_step = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", -0.5}};
    CHECK_THROWS(config::DrivenSolverData(negative_step));

    // "MaxFreq" below "MinFreq" with a step would sample only "MinFreq".
    json reversed_step = {{"MinFreq", 2.0}, {"MaxFreq", 1.0}, {"FreqStep", 0.5}};
    CHECK_THROWS_WITH(config::DrivenSolverData(reversed_step),
                      ContainsSubstring("Invalid range"));
    json reversed_linear = {
        {"Samples", {{{"MinFreq", 2.0}, {"MaxFreq", 1.0}, {"FreqStep", 0.5}}}}};
    CHECK_THROWS_WITH(config::DrivenSolverData(reversed_linear),
                      ContainsSubstring("Invalid range"));

    // A step too small for the number of steps to fit in an int.
    json tiny_step = {{"MinFreq", 1.0}, {"MaxFreq", 10.0}, {"FreqStep", 1.0e-9}};
    CHECK_THROWS_WITH(config::DrivenSolverData(tiny_step), ContainsSubstring("too small"));

    // Circuit synthesis needs a positive "AdaptiveTol" and two distinct samples, but only
    // for a Driven problem, so the parser accepts both.
    json synthesis_no_tol = {{"Samples", {{{"Freq", {1.0, 2.0}}}}},
                             {"AdaptiveCircuitSynthesis", true}};
    CHECK_NOTHROW(config::DrivenSolverData(synthesis_no_tol));
    json synthesis_single = {{"Samples", {{{"Freq", {3.0}}}}},
                             {"AdaptiveTol", 1e-3},
                             {"AdaptiveCircuitSynthesis", true}};
    CHECK_NOTHROW(config::DrivenSolverData(synthesis_single));
  }

  SECTION("Adaptive basis output")
  {
    json adaptive = {
        {"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}, {"AdaptiveTol", 1e-3}};
    config::DrivenSolverData off(adaptive);
    CHECK_FALSE(off.adaptive_save_basis);

    json on = adaptive;
    on["AdaptiveSaveBasis"] = true;
    config::DrivenSolverData data(on);
    CHECK(data.adaptive_save_basis);

    // The output needs an adaptive sweep.
    json uniform = on;
    uniform.erase("AdaptiveTol");
    CHECK_THROWS_WITH(config::DrivenSolverData(uniform),
                      ContainsSubstring("requires an adaptive frequency sweep"));
  }

  SECTION("Circuit synthesis requires two distinct samples")
  {
    auto Check = [](ProblemType type, const json &driven)
    {
      IoData iodata{Units(1.0, 1.0)};
      iodata.problem.type = type;
      iodata.solver.driven = config::DrivenSolverData(driven);
      iodata.CheckConfiguration();
    };
    json synthesis = {{"AdaptiveTol", 1e-3}, {"AdaptiveCircuitSynthesis", true}};
    json single = synthesis, near_duplicate = synthesis;
    single["Samples"] = {{{"Freq", {3.0}}}};
    // Within the sample deduplication tolerance, so a single distinct sample.
    near_duplicate["Samples"] = {{{"Freq", {3.0, 3.0 + 1.0e-10}}}};
    CHECK_THROWS_WITH(Check(ProblemType::DRIVEN, single),
                      ContainsSubstring("two distinct"));
    CHECK_THROWS_WITH(Check(ProblemType::DRIVEN, near_duplicate),
                      ContainsSubstring("two distinct"));
    // An unused "Driven" block of another problem type is not checked.
    CHECK_NOTHROW(Check(ProblemType::EIGENMODE, single));
  }

  SECTION("Single sample ranges")
  {
    // A single linear or log sample is the interval start (numpy.linspace convention).
    json linear_single = {
        {"Samples", {{{"MinFreq", 2.0}, {"MaxFreq", 5.0}, {"NSample", 1}}}}};
    config::DrivenSolverData linear_solver(linear_single);
    REQUIRE(linear_solver.sample_f.size() == 1);
    CHECK_THAT(linear_solver.sample_f[0], WithinAbs(2.0, delta_eps));

    json log_single = {
        {"Samples",
         {{{"Type", "Log"}, {"MinFreq", 0.1}, {"MaxFreq", 10.0}, {"NSample", 1}}}}};
    config::DrivenSolverData log_solver(log_single);
    REQUIRE(log_solver.sample_f.size() == 1);
    CHECK_THAT(log_solver.sample_f[0], WithinAbs(0.1, delta_eps));

    // A single-sample adaptive sweep without circuit synthesis parses; DrivenSolver
    // reverts it to a uniform sweep at runtime.
    json adaptive_single = {
        {"Samples", {{{"MinFreq", 2.0}, {"MaxFreq", 5.0}, {"NSample", 1}}}},
        {"AdaptiveTol", 1e-3}};
    CHECK_NOTHROW(config::DrivenSolverData(adaptive_single));

    // Deprecated top-level interface with a valid positive step.
    json legacy = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}};
    config::DrivenSolverData legacy_solver(legacy);
    auto sample_f = std::vector{1.0, 1.5, 2.0};
    REQUIRE(legacy_solver.sample_f.size() == sample_f.size());
    for (size_t i = 0; i < sample_f.size(); ++i)
    {
      CHECK_THAT(legacy_solver.sample_f[i], WithinAbs(sample_f[i], delta_eps));
    }
  }
}

TEST_CASE("Config Linear PML subdomain solver", "[config][Serial]")
{
  CHECK(config::LinearSolverData(json::object()).pml_subdomain_solver ==
        PMLSubdomainSolver::DEFAULT);
  CHECK(config::LinearSolverData(json{{"PMLSubdomainSolver", "Direct"}})
            .pml_subdomain_solver == PMLSubdomainSolver::DIRECT);
  CHECK(
      config::LinearSolverData(json{{"PMLSubdomainSolver", "None"}}).pml_subdomain_solver ==
      PMLSubdomainSolver::NONE);
  CHECK_THROWS(config::LinearSolverData(json{{"PMLSubdomainSolver", "Iterative"}}));

  // The default is resolved for the problem: direct when there are PML regions and
  // geometric multigrid is enabled.
  auto Resolve = [](bool pml, json linear)
  {
    json domains = {{"Materials", {{{"Attributes", {1, 2}}}}}};
    if (pml)
    {
      domains["PML"] = json::array({json{{"Attributes", {2}}}});
    }
    json config = {{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", domains},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}},
                     {"Linear", linear}}}};
    IoData iodata(config, false);
    const auto resolved = IoData::ConcretizeDefaults(iodata, config);
    CHECK(resolved["Solver"]["Linear"]["PMLSubdomainSolver"].get<std::string>() ==
          ToString(iodata.solver.linear.pml_subdomain_solver));
    return iodata.solver.linear.pml_subdomain_solver;
  };
#if defined(MFEM_USE_SUPERLU) || defined(MFEM_USE_STRUMPACK) || defined(MFEM_USE_MUMPS)
  CHECK(Resolve(true, json::object()) == PMLSubdomainSolver::DIRECT);
#else
  CHECK(Resolve(true, json::object()) == PMLSubdomainSolver::NONE);
#endif
  CHECK(Resolve(false, json::object()) == PMLSubdomainSolver::NONE);
  CHECK(Resolve(true, json{{"MGMaxLevels", 1}}) == PMLSubdomainSolver::NONE);
  CHECK(Resolve(true, json{{"PMLSubdomainSolver", "None"}}) == PMLSubdomainSolver::NONE);

  // AMS does not support PML regions.
  CHECK_THROWS(Resolve(true, json{{"Type", "AMS"}}));
  CHECK(Resolve(false, json{{"Type", "AMS"}}) == PMLSubdomainSolver::NONE);
}

TEST_CASE("Config Linear PML preconditioner options", "[config][Serial]")
{
  // Threshold of the stretch magnitude for the smoother masks.
  const config::LinearSolverData defaults(json::object());
  CHECK(defaults.pml_smoother_threshold == 2.0);
  CHECK_FALSE(defaults.complex_coarse_solve);
  const config::LinearSolverData linear(
      json{{"PMLSmootherThreshold", 3.0}, {"ComplexCoarseSolve", false}});
  CHECK(linear.pml_smoother_threshold == 3.0);
  CHECK_FALSE(linear.complex_coarse_solve);
  CHECK(config::LinearSolverData(json{{"PMLSmootherThreshold", 0.0}})
            .pml_smoother_threshold == 0.0);

  // PML regions do not change the defaults of the coarse-level solve and of the sparse
  // direct solver.
  auto Resolve = [](bool pml, json linear)
  {
    json domains = {{"Materials", {{{"Attributes", {1, 2}}}}}};
    if (pml)
    {
      domains["PML"] = json::array({json{{"Attributes", {2}}}});
    }
    json config = {{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", domains},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}},
                     {"Linear", linear}}}};
    IoData iodata(config, false);
    const auto resolved = IoData::ConcretizeDefaults(iodata, config);
    CHECK(resolved["Solver"]["Linear"]["ComplexCoarseSolve"].get<bool>() ==
          iodata.solver.linear.complex_coarse_solve);
    CHECK(resolved["Solver"]["Linear"]["PMLSmootherThreshold"].get<double>() ==
          iodata.solver.linear.pml_smoother_threshold);
    return iodata.solver.linear;
  };
  CHECK_FALSE(Resolve(true, json::object()).complex_coarse_solve);
  CHECK(Resolve(true, json{{"ComplexCoarseSolve", true}}).complex_coarse_solve);
  CHECK_FALSE(Resolve(false, json::object()).complex_coarse_solve);
  CHECK(Resolve(true, json::object()).type == Resolve(false, json::object()).type);
}

TEST_CASE("Config preconditioner matrix symmetry", "[config][Serial]")
{
  auto Symmetry = [](json linear, bool floquet)
  {
    json boundaries = json::object();
    if (floquet)
    {
      boundaries["Periodic"] = {
          {"FloquetWaveVector", {0.0, 1.0, 0.0}},
          {"BoundaryPairs", {{{"DonorAttributes", {1}}, {"ReceiverAttributes", {2}}}}}};
    }
    json config = {{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", boundaries},
                   {"Solver",
                    {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}},
                     {"Linear", linear}}}};
    IoData iodata(config, false);
    return GetPreconditionerMatrixSymmetry(iodata);
  };
  CHECK(Symmetry(json::object(), false) == MatrixSymmetry::SYMMETRIC);
  CHECK(Symmetry(json{{"PCMatShifted", true}}, false) == MatrixSymmetry::SPD);
  CHECK(Symmetry(json::object(), true) == MatrixSymmetry::UNSYMMETRIC);
  CHECK(Symmetry(json{{"PCMatShifted", true}}, true) == MatrixSymmetry::UNSYMMETRIC);
}

TEST_CASE("Config adaptive basis output with a Floquet wave vector", "[config][Serial]")
{
  // The written curl of the basis gives B without the k × E term of a Floquet wave vector.
  auto Load = [](bool floquet)
  {
    json boundaries = json::object();
    if (floquet)
    {
      boundaries["Periodic"] = {
          {"FloquetWaveVector", {0.0, 1.0, 0.0}},
          {"BoundaryPairs", {{{"DonorAttributes", {1}}, {"ReceiverAttributes", {2}}}}}};
    }
    json config = {{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", boundaries},
                   {"Solver",
                    {{"Driven",
                      {{"MinFreq", 1.0},
                       {"MaxFreq", 3.0},
                       {"FreqStep", 0.5},
                       {"AdaptiveTol", 1e-3},
                       {"AdaptiveSaveBasis", true}}}}}};
    IoData iodata(config, false);
  };
  CHECK_NOTHROW(Load(false));
  CHECK_THROWS_WITH(Load(true),
                    Catch::Matchers::ContainsSubstring("nonzero Floquet wave vector"));
}

TEST_CASE("Config PML complex frequency shift", "[config][Serial]")
{
  // For a static PML, the complex frequency shift is equivalent to a different real stretch
  // and conductivity, and is rejected.
  CHECK_THROWS(config::PMLData(json{{"Attributes", {2}}, {"AlphaMax", 0.5}}));
  CHECK_THROWS(config::PMLData(json{{"Attributes", {2}}, {"AlphaMax", {0.0, 0.0, 0.5}}}));
  CHECK_NOTHROW(config::PMLData(
      json{{"Attributes", {2}}, {"AlphaMax", 0.5}, {"FrequencyDependent", true}}));
  CHECK_NOTHROW(config::PMLData(json{{"Attributes", {2}}, {"AlphaMax", 0.0}}));
}

TEST_CASE("Config PML conductivity", "[config][Serial]")
{
  // By default, σ_max is computed from the size of the PML elements, unless a reflection
  // target is specified.
  const config::PMLData def(json{{"Attributes", {2}}});
  CHECK(def.sigma_auto);
  const config::PMLData automatic(json{{"Attributes", {2}}, {"SigmaMax", "Auto"}});
  CHECK(automatic.sigma_auto);
  const config::PMLData target(json{{"Attributes", {2}}, {"ReflectionTarget", 1.0e-3}});
  CHECK(!target.sigma_auto);
  CHECK(target.reflection_target == 1.0e-3);
  CHECK_THROWS(config::PMLData(json{{"Attributes", {2}}, {"SigmaMax", "Default"}}));
  CHECK_THROWS(config::PMLData(
      json{{"Attributes", {2}}, {"SigmaMax", "Auto"}, {"ReflectionTarget", 1.0e-3}}));

  // The resolved configurations are valid, and only contain the reflection target if used.
  for (const auto &pml :
       {json{{"Attributes", {2}}}, json{{"Attributes", {2}}, {"ReflectionTarget", 1.0e-3}}})
  {
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains",
         {{"Materials", {{{"Attributes", {1, 2}}}}}, {"PML", json::array({pml})}}},
        {"Boundaries", json::object()},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}}}}};
    IoData iodata(config, false);
    config = IoData::ConcretizeDefaults(iodata, config);
    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());
    const auto &j_pml = config["Domains"]["PML"][0];
    CHECK(j_pml.contains("ReflectionTarget") == pml.contains("ReflectionTarget"));
    CHECK(j_pml["SigmaMax"] == (pml.contains("ReflectionTarget") ? json(nullptr) : "Auto"));
    IoData iodata2(config, false);
    REQUIRE(iodata2.domains.pml.size() == 1);
    CHECK(iodata2.domains.pml[0].sigma_auto == iodata.domains.pml[0].sigma_auto);
  }
}

TEST_CASE("Config PML regions", "[config][Serial]")
{
  const config::PMLData pml(json{{"Attributes", {4, 2, 4}}});
  CHECK(pml.attributes == std::vector<int>{2, 4});
  CHECK(pml.autodetect_geometry);
  CHECK_THROWS(config::PMLData(json::object()));  // Attributes are required

  // The layer geometry is detected, or given by both Direction and Thickness.
  const config::PMLData configured(
      json{{"Attributes", {2}}, {"Direction", {"+X", "-z"}}, {"Thickness", 0.5}});
  CHECK(!configured.autodetect_geometry);
  CHECK(configured.directions ==
        std::array<bool, 6>{false, true, false, false, true, false});
  CHECK(configured.thickness == std::array<double, 6>{0.0, 0.5, 0.0, 0.0, 0.5, 0.0});
  CHECK_THROWS(config::PMLData(json{{"Attributes", {2}}, {"Direction", {"+X"}}}));
  CHECK_THROWS(config::PMLData(json{{"Attributes", {2}}, {"Thickness", 0.5}}));

  // PML attributes need materials.
  json domains = {{"Materials", {{{"Attributes", {1, 2, 3}}}}},
                  {"PML", json::array({json{{"Attributes", {2}}}})}};
  const config::DomainData data(domains);
  REQUIRE(data.pml.size() == 1);
  CHECK(data.pml[0].attributes == std::vector<int>{2});
  domains["PML"][0]["Attributes"] = {4};
  CHECK_THROWS(config::DomainData(domains));

  // Several PML blocks, with their own parameters and disjoint attributes.
  domains["PML"] = json::array({json{{"Attributes", {2}}, {"Order", 2}},
                                json{{"Attributes", {3}}, {"FrequencyDependent", true}}});
  const config::DomainData blocks(domains);
  REQUIRE(blocks.pml.size() == 2);
  CHECK(blocks.pml[0].order == 2);
  CHECK(!blocks.pml[0].frequency_dependent);
  CHECK(blocks.pml[1].order == 3);
  CHECK(blocks.pml[1].frequency_dependent);
  domains["PML"][1]["Attributes"] = {3, 2};
  CHECK_THROWS(config::DomainData(domains));

  // The PML blocks are given as an array.
  domains["PML"] = json{{"Attributes", {2}}};
  CHECK_THROWS(config::DomainData(domains));
}

TEST_CASE("Config PML regions in transient simulations", "[config][Serial]")
{
  // A PML region does not absorb in a transient simulation, which rejects it, while the
  // static simulations treat it as a regular material.
  const json config = {
      {"Problem", {{"Type", "Transient"}, {"Output", "test_output"}}},
      {"Model", {{"Mesh", "test.msh"}}},
      {"Domains",
       {{"Materials", {{{"Attributes", {1, 2}}}}},
        {"PML", json::array({json{{"Attributes", {2}}}})}}},
      {"Boundaries", json::object()},
      {"Solver",
       {{"Transient",
         {{"Excitation", "Sinusoidal"}, {"MaxTime", 1.0}, {"TimeStep", 0.01}}}}}};
  CHECK_THROWS_WITH(
      IoData(config, false),
      Catch::Matchers::ContainsSubstring("is not supported for transient simulations"));
  auto without_pml = config;
  without_pml["Domains"].erase("PML");
  CHECK_NOTHROW(IoData(without_pml, false));
}

TEST_CASE("Config Eigenmode saved modes", "[config][Serial]")
{
  CHECK(config::EigenSolverData(json{{"Target", 1.0}, {"N", 3}, {"Save", 2}}).n_post == 2);
  CHECK(config::EigenSolverData(json{{"Target", 1.0}, {"N", 2}, {"Save", 3}}).n_post == 2);
  CHECK(config::EigenSolverData(json{{"Target", 1.0}, {"N", 2}, {"Save", -1}}).n_post == 0);
}

TEST_CASE("Config Eigenmode minimum quality factor", "[config][Serial]")
{
  CHECK(config::EigenSolverData(json{{"Target", 1.0}}).min_q == 0.54);
  CHECK(config::EigenSolverData(json{{"Target", 1.0}, {"MinQ", 0.0}}).min_q == 0.0);
}

TEST_CASE("Config Eigenmode iteration limits", "[config][Serial]")
{
  // The quasi-Newton iterations of the hybrid nonlinear eigenvalue solver have their own
  // limit, independent of the (large by default) eigenvalue solver iteration limit.
  const config::EigenSolverData defaults(json{{"Target", 1.0}});
  CHECK(defaults.max_it == 1'000'000);
  CHECK(defaults.nonlinear_max_it == 100);

  const config::EigenSolverData linear(json{{"Target", 1.0}, {"MaxIts", 200}});
  CHECK(linear.max_it == 200);
  CHECK(linear.nonlinear_max_it == 100);

  const config::EigenSolverData both(
      json{{"Target", 1.0}, {"MaxIts", 200}, {"NonlinearMaxIts", 30}});
  CHECK(both.max_it == 200);
  CHECK(both.nonlinear_max_it == 30);

  const config::EigenSolverData nonlinear(json{{"Target", 1.0}, {"NonlinearMaxIts", 500}});
  CHECK(nonlinear.max_it == 1'000'000);
  CHECK(nonlinear.nonlinear_max_it == 500);
}

TEST_CASE("Config output formats", "[config][Serial]")
{
  // The standard output of a configuration parse, for its warnings.
  auto Output = [](auto &&parse)
  {
    std::fflush(stdout);
    std::FILE *tmp = std::tmpfile();
    REQUIRE(tmp);
    const int saved = dup(fileno(stdout));
    dup2(fileno(tmp), fileno(stdout));
    parse();
    std::fflush(stdout);
    dup2(saved, fileno(stdout));
    close(saved);
    std::rewind(tmp);
    std::string out;
    for (int c; (c = std::fgetc(tmp)) != EOF;)
    {
      out.push_back(static_cast<char>(c));
    }
    std::fclose(tmp);
    return out;
  };

  const config::ProblemData defaults(json{{"Type", "Eigenmode"}});
  CHECK(defaults.output_formats.paraview);
  CHECK(!defaults.output_formats.gridfunction);
  CHECK(defaults.output_formats.interior_boundaries == InteriorBoundaryOutput::AVERAGE);

  // The two-sided boundary output only applies to the ParaView output, and warns without
  // it. The default representation does not.
  const std::string warning = "has no effect without ParaView output";
  for (const auto *value : {"Average", "TwoSided"})
  {
    for (const bool paraview : {true, false})
    {
      CAPTURE(value, paraview);
      const json problem = {
          {"Type", "Eigenmode"},
          {"OutputFormats", {{"Paraview", paraview}, {"InteriorBoundaries", value}}}};
      auto parsed = InteriorBoundaryOutput::AVERAGE;
      const auto out = Output(
          [&]
          { parsed = config::ProblemData(problem).output_formats.interior_boundaries; });
      const bool two_sided = (std::string(value) == "TwoSided");
      CHECK(parsed == (two_sided ? InteriorBoundaryOutput::TWO_SIDED
                                 : InteriorBoundaryOutput::AVERAGE));
      CHECK((out.find(warning) != std::string::npos) == (two_sided && !paraview));
    }
  }
}

TEST_CASE("Config Magnetostatic InactivePorts", "[config][Serial]")
{
  auto MixedConfig = []()
  {
    return json{{"Problem", {{"Type", "Magnetostatic"}, {"Output", "test_output"}}},
                {"Model", {{"Mesh", "test.msh"}}},
                {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                {"Boundaries",
                 {{"SurfaceCurrent",
                   {{{"Attributes", {4}},
                     {"Index", 1},
                     {"Direction", "+X"},
                     {"Aperture", {{"Attributes", {5}}, {"Direction", "+Z"}}}}}},
                  {"FluxLoop",
                   {{{"Index", 2},
                     {"FilmAttributes", {6}},
                     {"HoleAttributes", {7}},
                     {"FluxAmounts", {1.0}},
                     {"Direction", "+Z"}}}}}},
                {"Solver", json::object()}};
  };

  SECTION("Defaults to Open when unspecified")
  {
    config::MagnetostaticSolverData magnetostatic(json::object());
    CHECK(magnetostatic.inactive_port_mode == InactivePortMode::OPEN);
  }

  SECTION("Global InactivePorts parses Open and Short")
  {
    config::MagnetostaticSolverData open(json{{"InactivePorts", "Open"}});
    CHECK(open.inactive_port_mode == InactivePortMode::OPEN);
    config::MagnetostaticSolverData shorted(json{{"InactivePorts", "Short"}});
    CHECK(shorted.inactive_port_mode == InactivePortMode::SHORT);
  }

  SECTION("Per-port InactiveMode overrides the global default")
  {
    // Global default is Short; port 1 has no override (inherits Short), port 2 overrides
    // to Open. This mirrors the value_or(global) resolution done in the solver.
    config::MagnetostaticSolverData magnetostatic(json{{"InactivePorts", "Short"}});
    const InactivePortMode global_mode = magnetostatic.inactive_port_mode;

    json boundaries = {{"SurfaceCurrent",
                        {{{"Attributes", {4}}, {"Index", 1}, {"Direction", "+X"}},
                         {{"Attributes", {5}},
                          {"Index", 2},
                          {"Direction", "+X"},
                          {"InactiveMode", "Open"}}}}};
    config::BoundaryData boundary_data(boundaries);

    auto resolve = [&](int idx)
    { return boundary_data.current.at(idx).inactive_port_mode.value_or(global_mode); };
    CHECK(resolve(1) == InactivePortMode::SHORT);  // inherits global
    CHECK(resolve(2) == InactivePortMode::OPEN);   // per-port override wins
  }

  SECTION("Mixed extraction requires complete apertures")
  {
    auto config = MixedConfig();
    CHECK_NOTHROW(IoData(config, false));

    config["Boundaries"]["SurfaceCurrent"][0].erase("Aperture");
    CHECK_THROWS(IoData(config, false));
  }

  SECTION("Mixed extraction requires effectively Open current ports")
  {
    auto config = MixedConfig();
    config["Solver"]["Magnetostatic"] = {{"InactivePorts", "Short"}};
    CHECK_THROWS(IoData(config, false));

    config["Boundaries"]["SurfaceCurrent"][0]["InactiveMode"] = "Open";
    CHECK_NOTHROW(IoData(config, false));

    config["Boundaries"]["SurfaceCurrent"][0]["InactiveMode"] = "Short";
    CHECK_THROWS(IoData(config, false));
  }

  SECTION("Aperture is rejected outside mixed extraction")
  {
    auto config = MixedConfig();
    config["Boundaries"].erase("FluxLoop");
    CHECK_THROWS(IoData(config, false));
  }

  SECTION("Aperture direction must be finite, nonzero, and Cartesian")
  {
    CHECK_THROWS(config::SurfaceCurrentApertureData(
        json{{"Attributes", {1}}, {"Direction", {0.0, 0.0, 0.0}}}));
    CHECK_THROWS(
        config::SurfaceCurrentApertureData(json{{"Attributes", {1}}, {"Direction", "+R"}}));

    config::SurfaceCurrentApertureData aperture(
        json{{"Attributes", {1}}, {"Direction", {0.0, 3.0, 4.0}}});
    CHECK(aperture.direction[0] == 0.0);
    CHECK(aperture.direction[1] == Catch::Approx(0.6));
    CHECK(aperture.direction[2] == Catch::Approx(0.8));
  }
}

TEST_CASE("Config Magnetostatic auxiliary smoother", "[config][Serial]")
{
  using Catch::Matchers::ContainsSubstring;
  auto Check = [](int mg_smooth_aux, double london_pc_shift)
  {
    IoData iodata{Units(1.0, 1.0)};
    iodata.problem.type = ProblemType::MAGNETOSTATIC;
    iodata.solver.linear.mg_smooth_aux = mg_smooth_aux;
    iodata.solver.linear.london_pc_shift = london_pc_shift;
    iodata.CheckConfiguration();
  };
  CHECK_THROWS_WITH(Check(1, 0.0), ContainsSubstring("\"LondonPCShift\""));
  CHECK_NOTHROW(Check(1, 0.1));
  CHECK_NOTHROW(Check(-1, 0.0));
}

TEST_CASE("FarField", "[config][Serial]")
{
  constexpr double delta_eps = 1.0e-6;

  SECTION("Default constructor")
  {
    config::FarFieldPostData data;

    CHECK(data.attributes.empty());
    CHECK(data.thetaphis.empty());
  }

  SECTION("Basic setup with attributes only")
  {
    json farfield = {{"Attributes", {1, 3, 5}}};
    config::FarFieldPostData data(farfield);

    CHECK(data.attributes == std::vector<int>{1, 3, 5});
    CHECK(data.thetaphis.empty());
  }

  SECTION("ThetaPhis conversion to radians")
  {
    json farfield = {{"Attributes", {1}}, {"ThetaPhis", {{0.0, 0.0}, {90.0, 180.0}}}};
    config::FarFieldPostData data(farfield);

    CHECK(data.thetaphis.size() == 2);
    CHECK(data.thetaphis[0].first == Catch::Approx(0.0).margin(delta_eps));
    CHECK(data.thetaphis[0].second == Catch::Approx(0.0).margin(delta_eps));
    CHECK(data.thetaphis[1].first == Catch::Approx(std::numbers::pi / 2).margin(delta_eps));
    CHECK(data.thetaphis[1].second == Catch::Approx(std::numbers::pi).margin(delta_eps));
  }

  SECTION("Duplicate removal")
  {
    json farfield = {{"Attributes", {1}},
                     {"ThetaPhis", {{0.0, 0.0}, {90.0, 180.0}, {0.0, 0.0}, {90.0, 180.0}}}};
    config::FarFieldPostData data(farfield);

    CHECK(data.thetaphis.size() == 2);
  }

  SECTION("Spherical coordinate duplicate removal")
  {
    // Test pole singularity: (0°, any φ) should be treated as same point.
    {
      json farfield = {{"Attributes", {1}},
                       {"ThetaPhis", {{0.0, 0.0}, {0.0, 90.0}, {0.0, 180.0}}}};
      config::FarFieldPostData data(farfield);
      CHECK(data.thetaphis.size() == 1);
    }

    // Test phi periodicity: φ and φ+360° are same point.
    {
      json farfield = {{"Attributes", {1}}, {"ThetaPhis", {{45.0, 30.0}, {45.0, 390.0}}}};
      config::FarFieldPostData data(farfield);
      CHECK(data.thetaphis.size() == 1);
    }

    // Test theta reflection: (θ, φ) ≡ (180°-θ, φ+180°).
    {
      json farfield = {{"Attributes", {1}}, {"ThetaPhis", {{60.0, 45.0}, {120.0, 225.0}}}};
      config::FarFieldPostData data(farfield);
      CHECK(data.thetaphis.size() == 1);
    }
  }

  SECTION("Combined NSample and ThetaPhis")
  {
    json farfield = {{"Attributes", {1}}, {"NSample", 10}, {"ThetaPhis", {{33.0, 22.0}}}};
    config::FarFieldPostData data(farfield);

    CHECK(data.thetaphis.size() == 11);
  }

  SECTION("NSample sphere sampling")
  {
    for (int nsample : {2, 6, 10, 15, 20, 25, 64800})
    {
      json farfield = {{"Attributes", {1}}, {"NSample", nsample}};
      config::FarFieldPostData data(farfield);

      // Exact point count.
      CHECK(data.thetaphis.size() == nsample);

      // Poles always included.
      bool has_north_pole = false, has_south_pole = false;
      for (const auto &point : data.thetaphis)
      {
        if (std::abs(point.first) < delta_eps)
          has_north_pole = true;
        if (std::abs(point.first - std::numbers::pi) < delta_eps)
          has_south_pole = true;
      }
      CHECK(has_north_pole);
      CHECK(has_south_pole);

      if (nsample == 2)
        continue;

      int n_theta = std::max(1, static_cast<int>(std::sqrt(nsample - 2)));

      // XZ plane inclusion (excluding poles).
      int xz_plane_count = 0;
      for (const auto &point : data.thetaphis)
      {
        if ((std::abs(point.second) < delta_eps ||
             std::abs(point.second - std::numbers::pi) < delta_eps) &&
            std::abs(point.first) > delta_eps &&
            std::abs(point.first - std::numbers::pi) > delta_eps)
        {
          xz_plane_count++;
        }
      }
      // Each ring contributes two points.
      CHECK(xz_plane_count >= 2 * n_theta);

      // Equator inclusion.
      int equator_count = 0;
      for (const auto &point : data.thetaphis)
      {
        if (std::abs(point.first - std::numbers::pi / 2.0) < delta_eps)
        {
          equator_count++;
        }
      }
      CHECK(equator_count >= std::max(1, (nsample - 2) / (2 * n_theta)));
    }
  }

  SECTION("NSample edge cases")
  {
    // NSample = 0 produces no points.
    {
      json farfield = {{"Attributes", {1}}, {"NSample", 0}};
      config::FarFieldPostData data(farfield);
      CHECK(data.thetaphis.empty());
    }

    // NSample = 1 produces two points (the poles).
    {
      json farfield = {{"Attributes", {1}}, {"NSample", 1}};
      config::FarFieldPostData data(farfield);
      CHECK(data.thetaphis.size() == 2);
    }
  }
}

TEST_CASE("ParseStringAsDirection", "[config][Serial]")
{
  SECTION("Cartesian")
  {
    auto s = GENERATE("x", "+x", "-x", "y", "+y", "-y", "z", "+z", "-z");
    REQUIRE_NOTHROW(config::ParseStringAsDirection(s, true));

    auto [dir, cs] = config::ParseStringAsDirection(s, true);
    CHECK(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2] == 1.0);
    CHECK(cs == CoordinateSystem::CARTESIAN);
    auto val = (s[0] == '-' ? -1 : 1);
    CHECK((dir[0] == val || dir[1] == val || dir[2] == val));
  }

  SECTION("Cylindrical")
  {
    auto s = GENERATE("r", "+r", "-r");
    REQUIRE_NOTHROW(config::ParseStringAsDirection(s, true));

    auto [dir, cs] = config::ParseStringAsDirection(s, true);
    CHECK(dir[0] == (s[0] == '-' ? -1 : 1));
    CHECK(dir[1] == 0);
    CHECK(dir[2] == 0);
    CHECK(cs == CoordinateSystem::CYLINDRICAL);
  }

  CHECK_NOTHROW(config::ParseStringAsDirection("", false));
}

TEST_CASE("Config material permittivity models", "[config][Serial]")
{
  SECTION("Legacy scalar and vector inputs")
  {
    const config::MaterialData scalar({{"Attributes", {1}}, {"Permittivity", 2.5}});
    CHECK(scalar.epsilon_r.s == std::array<double, 3>{2.5, 2.5, 2.5});
    CHECK_FALSE(scalar.HasFrequencyDependentPermittivity());

    const config::MaterialData vector(
        {{"Attributes", {1}}, {"Permittivity", {2.0, 3.0, 4.0}}});
    CHECK(vector.epsilon_r.s == std::array<double, 3>{2.0, 3.0, 4.0});
    CHECK_FALSE(vector.HasFrequencyDependentPermittivity());
  }

  SECTION("Named terms keep their models and expand to canonical poles")
  {
    const json permittivity = {
        {"HighFrequencyLimit", 2.08},
        {"Terms",
         {{{"Type", "Drude"}, {"PlasmaFrequency", 1.0}, {"CollisionFrequency", 0.1}},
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
           {"UpperFrequency", 159.154956}}}}};
    const config::MaterialData data({{"Attributes", {1}}, {"Permittivity", permittivity}});
    CHECK(data.epsilon_r.s == std::array<double, 3>{2.08, 2.08, 2.08});
    REQUIRE(data.permittivity_terms.size() == 5);

    constexpr double scale = 2.0 * std::numbers::pi * 1.0e9;
    const double wp = scale, gamma = 0.1 * scale;
    const auto &drude = std::get<config::DrudeData>(data.permittivity_terms[0]);
    CHECK(drude.omega_p == Catch::Approx(wp));
    CHECK(drude.gamma == Catch::Approx(gamma));
    const auto &debye = std::get<config::DebyeData>(data.permittivity_terms[1]);
    CHECK(debye.delta == 1.5);
    CHECK(debye.tau == Catch::Approx(0.02e-9));
    const double w0 = 6.0 * scale, damping = 0.2 * scale;
    const auto &lorentz = std::get<config::LorentzData>(data.permittivity_terms[2]);
    CHECK(lorentz.delta == 0.8);
    CHECK(lorentz.omega_0 == Catch::Approx(w0));
    CHECK(lorentz.gamma == Catch::Approx(damping));
    const auto &pole = std::get<config::PermittivityPoleData>(data.permittivity_terms[3]);
    CHECK(pole.pole == std::complex<double>{-2.0e12, 5.0e12});
    CHECK(pole.residue == std::complex<double>{1.2e12, -0.4e12});
    const auto &ds = std::get<config::DjordjevicSarkarData>(data.permittivity_terms[4]);
    CHECK(ds.strength == Catch::Approx(0.0575258));
    CHECK(ds.omega_lower == Catch::Approx(scale * 9.07157e-5));
    CHECK(ds.omega_upper == Catch::Approx(scale * 159.154956));
    CHECK_FALSE(permittivity::IsPassiveByConstruction(data.permittivity_terms));

    const auto poles = permittivity::PoleTerms(data.permittivity_terms);
    REQUIRE(poles.size() == 5);
    CHECK(poles[0].pole == std::complex<double>{0.0, 0.0});
    CHECK(poles[0].residue.real() == Catch::Approx(wp * wp / gamma));
    CHECK(poles[1].pole.real() == Catch::Approx(-gamma));
    CHECK(poles[1].residue.real() == Catch::Approx(-wp * wp / gamma));
    CHECK(poles[2].pole.real() == Catch::Approx(-1.0 / 0.02e-9));
    CHECK(poles[2].residue.real() == Catch::Approx(1.5 / 0.02e-9));
    const double wd = std::sqrt(w0 * w0 - 0.25 * damping * damping);
    CHECK(poles[3].pole.real() == Catch::Approx(-0.5 * damping));
    CHECK(poles[3].pole.imag() == Catch::Approx(wd));
    CHECK(poles[3].residue.real() == 0.0);
    CHECK(poles[3].residue.imag() == Catch::Approx(-0.5 * 0.8 * w0 * w0 / wd));
    CHECK(poles[4].pole == std::complex<double>{-2.0e12, 5.0e12});
    CHECK(poles[4].residue == std::complex<double>{1.2e12, -0.4e12});
    CHECK(permittivity::NonRationalTerms(data.permittivity_terms).size() == 1);
  }

  SECTION("Conductor terms are angular rates")
  {
    const json gap = {{"Type", "MattisBardeen"},
                      {"NormalConductivity", 1.605e7},
                      {"Temperature", 4.2},
                      {"Gap", 1.343e-3}};
    json bcs = gap;
    bcs.erase("Gap");
    bcs["CriticalTemperature"] = 9.2;
    const json table = {{"Type", "TabulatedConductivity"},
                        {"Frequency", {1.0, 2.0}},
                        {"Sigma1", {1.0e3, 2.0e3}},
                        {"Sigma2", {1.0e5, 5.0e4}}};
    auto Material = [](const json &terms)
    {
      return config::MaterialData(
          {{"Attributes", {1}},
           {"Permittivity", {{"HighFrequencyLimit", 1.0}, {"Terms", terms}}}});
    };
    const auto data = Material(json::array({gap, bcs, table}));
    REQUIRE(data.permittivity_terms.size() == 3);
    constexpr double ev = electromagnetics::e_ / electromagnetics::hbar_;
    constexpr double kelvin = electromagnetics::kB_ / electromagnetics::hbar_;
    const auto &mb = std::get<config::MattisBardeenData>(data.permittivity_terms[0]);
    CHECK(mb.sigma_n == Catch::Approx(1.605e7 / electromagnetics::epsilon0_));
    CHECK(mb.omega_gap == Catch::Approx(1.343e-3 * ev));
    CHECK(mb.omega_T == Catch::Approx(4.2 * kelvin));
    const auto &mb_bcs = std::get<config::MattisBardeenData>(data.permittivity_terms[1]);
    CHECK(mb_bcs.omega_gap == Catch::Approx(conductivity::BCS_GAP_RATIO * 9.2 * kelvin *
                                            conductivity::BCSGapRatio(4.2 / 9.2)));
    const auto &tab =
        std::get<config::TabulatedConductivityData>(data.permittivity_terms[2]);
    constexpr double scale = 2.0 * std::numbers::pi * 1.0e9;
    CHECK(tab.omega == std::vector<double>{scale, 2.0 * scale});
    CHECK(tab.sigma1[1] == Catch::Approx(2.0e3 / electromagnetics::epsilon0_));
    CHECK(tab.sigma2[0] == Catch::Approx(1.0e5 / electromagnetics::epsilon0_));
    CHECK(permittivity::NonRationalTerms(data.permittivity_terms).size() == 3);

    // One of Gap and CriticalTemperature, above the temperature.
    json both = gap;
    both["CriticalTemperature"] = 9.2;
    CHECK_THROWS_WITH(Material(json::array({both})),
                      Catch::Matchers::ContainsSubstring("one of"));
    json neither = gap;
    neither.erase("Gap");
    CHECK_THROWS_WITH(Material(json::array({neither})),
                      Catch::Matchers::ContainsSubstring("one of"));
    json hot = bcs;
    hot["Temperature"] = 10.0;
    CHECK_THROWS_WITH(Material(json::array({hot})),
                      Catch::Matchers::ContainsSubstring("below the CriticalTemperature"));
  }

  SECTION("Overdamped Lorentz stays one oscillator with two real poles")
  {
    const config::MaterialData data({{"Attributes", {1}},
                                     {"Permittivity",
                                      {{"HighFrequencyLimit", 1.0},
                                       {"Terms",
                                        {{{"Type", "Lorentz"},
                                          {"DeltaPermittivity", 0.5},
                                          {"ResonanceFrequency", 1.0},
                                          {"DampingFrequency", 3.0}}}}}}});
    REQUIRE(data.permittivity_terms.size() == 1);
    CHECK(std::holds_alternative<config::LorentzData>(data.permittivity_terms[0]));
    CHECK(permittivity::IsPassiveByConstruction(data.permittivity_terms));
    const auto poles = permittivity::PoleTerms(data.permittivity_terms);
    REQUIRE(poles.size() == 2);
    CHECK(poles[0].pole.imag() == 0.0);
    CHECK(poles[1].pole.imag() == 0.0);
    CHECK(poles[0].pole.real() < 0.0);
    CHECK(poles[1].pole.real() < poles[0].pole.real());
  }

  SECTION("Invalid term parameters are rejected")
  {
    auto CheckInvalid = [](const json &term, const char *reason, double eps_inf = 1.0)
    {
      const json material = {
          {"Attributes", {1}},
          {"Permittivity", {{"HighFrequencyLimit", eps_inf}, {"Terms", {term}}}}};
      CHECK_THROWS_WITH(config::MaterialData(material),
                        Catch::Matchers::ContainsSubstring(reason));
    };
    CheckInvalid({{"Type", "Drude"}, {"PlasmaFrequency", 0.0}, {"CollisionFrequency", 0.1}},
                 "must be positive");
    CheckInvalid({{"Type", "Debye"}, {"DeltaPermittivity", 1.0}, {"RelaxationTime", 0.0}},
                 "RelaxationTime must be positive");
    CheckInvalid({{"Type", "Lorentz"},
                  {"DeltaPermittivity", 1.0},
                  {"ResonanceFrequency", 1.0},
                  {"DampingFrequency", 2.0}},
                 "critically damped");
    CheckInvalid({{"Type", "Lorentz"},  // Within the near-critical tolerance
                  {"DeltaPermittivity", 1.0},
                  {"ResonanceFrequency", 1.0},
                  {"DampingFrequency", 2.0 * (1.0 + 1.0e-8)}},
                 "critically damped");
    CheckInvalid({{"Type", "PoleResidue"}, {"Pole", {-1.0, -2.0}}, {"Residue", 1.0}},
                 "upper half-plane");
    CheckInvalid({{"Type", "DjordjevicSarkar"},
                  {"Strength", 1.0},
                  {"LowerFrequency", 2.0},
                  {"UpperFrequency", 1.0}},
                 "UpperFrequency > LowerFrequency");
    CheckInvalid({{"Type", "Unknown"}}, "Unknown");

    // Typed terms must be passive on their own.
    for (const double value : {0.0, -0.5})
    {
      CAPTURE(value);
      CheckInvalid(
          {{"Type", "Debye"}, {"DeltaPermittivity", value}, {"RelaxationTime", 0.02}},
          "gain at every frequency");
      CheckInvalid({{"Type", "Lorentz"},
                    {"DeltaPermittivity", value},
                    {"ResonanceFrequency", 1.0},
                    {"DampingFrequency", 0.1}},
                   "gain");
      CheckInvalid({{"Type", "DjordjevicSarkar"},
                    {"Strength", value},
                    {"LowerFrequency", 1.0},
                    {"UpperFrequency", 2.0}},
                   "gain at every frequency");
      CheckInvalid(
          {{"Type", "Debye"}, {"DeltaPermittivity", 1.0}, {"RelaxationTime", 0.02}},
          "HighFrequencyLimit must be positive", value);
    }

    // Terms whose residues cancel at a common pole are a configuration error.
    const json pole = {{"Type", "PoleResidue"}, {"Pole", -1.0}, {"Residue", 1.0}};
    json cancelling = pole;
    cancelling["Residue"] = -1.0;
    const json material = {
        {"Attributes", {1}},
        {"Permittivity", {{"HighFrequencyLimit", 1.0}, {"Terms", {pole, cancelling}}}}};
    CHECK_THROWS_WITH(config::MaterialData(material),
                      Catch::Matchers::ContainsSubstring("cancel exactly"));
  }
}

TEST_CASE("Config conductivity boundary permittivity", "[config][Serial]")
{
  // The conductor of a finite conductivity boundary can have a permittivity, a number or
  // the object form of a frequency-dependent permittivity, in place of or added to its
  // conductivity.
  const json mb = {{"Type", "MattisBardeen"},
                   {"NormalConductivity", 1.605e7},
                   {"Temperature", 4.2},
                   {"Gap", 1.343e-3}};
  const config::ConductivityData film(
      {{"Attributes", {1}},
       {"Permittivity", {{"HighFrequencyLimit", 1.0}, {"Terms", json::array({mb})}}},
       {"Thickness", 0.2}});
  CHECK(film.sigma == 0.0);
  REQUIRE(film.permittivity);
  CHECK(film.permittivity->eps_inf == 1.0);
  REQUIRE(film.permittivity->terms.size() == 1);
  CHECK(std::holds_alternative<config::MattisBardeenData>(film.permittivity->terms[0]));
  const config::ConductivityData metal(
      {{"Attributes", {1}}, {"Conductivity", 5.8e7}, {"Permittivity", 2.0}});
  CHECK(metal.sigma == 5.8e7);
  REQUIRE(metal.permittivity);
  CHECK(metal.permittivity->eps_inf == 2.0);
  CHECK(metal.permittivity->terms.empty());
  CHECK_FALSE(config::ConductivityData({{"Attributes", {1}}, {"Conductivity", 5.8e7}})
                  .permittivity);
  CHECK_THROWS_WITH(
      config::ConductivityData({{"Attributes", {1}}, {"Thickness", 0.2}}),
      Catch::Matchers::ContainsSubstring("requires \"Conductivity\" or \"Permittivity\""));

  // A superconducting film in an eigenmode simulation.
  json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                 {"Model", {{"Mesh", "test.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries",
                  {{"Conductivity",
                    {{{"Attributes", {1}},
                      {"Permittivity",
                       {{"HighFrequencyLimit", 1.0}, {"Terms", json::array({mb})}}}}}}}},
                 {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
  CHECK_NOTHROW(IoData(config, false));
}

TEST_CASE("Config frequency-dependent permittivity support gates", "[config][Serial]")
{
  auto MakeConfig = []
  {
    return json{
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains",
         {{"Materials",
           {{{"Attributes", {1}},
             {"Permittivity",
              {{"HighFrequencyLimit", 2.0},
               {"Terms",
                {{{"Type", "PoleResidue"}, {"Pole", -1.0}, {"Residue", 2.0}}}}}}}}}}},
        {"Boundaries", json::object()},
        {"Solver",
         {{"Driven",
           {{"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 1.0}, {"FreqStep", 1.0}}}}}}}}};
  };

  // Match the message, so that a config rejected for an unrelated reason does not pass.
  const std::string reason = "Frequency-dependent material Permittivity";
  auto CheckRejected = [&reason](const json &config)
  { CHECK_THROWS_WITH(IoData(config, false), Catch::Matchers::ContainsSubstring(reason)); };

  SECTION("Ordinary driven solve is accepted")
  {
    CHECK_NOTHROW(IoData(MakeConfig(), false));
  }
  SECTION("Resolved config preserves the named object exactly")
  {
    auto config = MakeConfig();
    config["Domains"]["Materials"][0]["Permittivity"] = {
        {"HighFrequencyLimit", 2.08},
        {"Terms",
         {{{"Type", "Drude"}, {"PlasmaFrequency", 1.0}, {"CollisionFrequency", 0.1}}}}};
    const json supplied = config["Domains"]["Materials"][0]["Permittivity"];
    const IoData iodata(config, false);
    const auto resolved = IoData::ConcretizeDefaults(iodata, config);
    CHECK(resolved["Domains"]["Materials"][0]["Permittivity"] == supplied);
  }
  SECTION("Unsupported problem types are rejected")
  {
    for (const auto *type : {"Transient"})
    {
      auto config = MakeConfig();
      config["Problem"]["Type"] = type;
      CheckRejected(config);
    }
  }
  SECTION("Static problem types are accepted")
  {
    for (const auto *type : {"Electrostatic", "Magnetostatic", "BoundaryMode"})
    {
      auto config = MakeConfig();
      config["Problem"]["Type"] = type;
      CHECK_NOTHROW(IoData(config, false));
    }
  }
  SECTION("Conductor term tables contain the frequencies of the simulation")
  {
    auto config = MakeConfig();
    config["Domains"]["Materials"][0]["Permittivity"] = {
        {"HighFrequencyLimit", 1.0},
        {"Terms",
         {{{"Type", "TabulatedConductivity"},
           {"Frequency", {0.5, 2.0}},
           {"Sigma1", {1.0e3, 1.0e3}},
           {"Sigma2", {1.0e5, 2.5e4}}}}}};
    CHECK_NOTHROW(IoData(config, false));
    auto mode = config;
    mode["Problem"]["Type"] = "BoundaryMode";
    mode["Solver"]["BoundaryMode"] = {{"Freq", 1.5}};
    CHECK_NOTHROW(IoData(mode, false));
    mode["Solver"]["BoundaryMode"]["Freq"] = 2.5;
    CHECK_THROWS_WITH(IoData(mode, false),
                      Catch::Matchers::ContainsSubstring(
                          "Freq = 2.5 GHz lies outside a TabulatedConductivity"));
    auto eigen = config;
    eigen["Problem"]["Type"] = "Eigenmode";
    eigen["Solver"]["Eigenmode"] = {{"Target", 1.0}, {"TargetUpper", 2.0}};
    CHECK_NOTHROW(IoData(eigen, false));
    eigen["Solver"]["Eigenmode"]["TargetUpper"] = 2.5;
    CHECK_THROWS_WITH(IoData(eigen, false),
                      Catch::Matchers::ContainsSubstring(
                          "TargetUpper = 2.5 GHz lies outside a TabulatedConductivity"));
    eigen["Solver"]["Eigenmode"].erase("TargetUpper");  // 3 Target
    CHECK_THROWS_WITH(IoData(eigen, false),
                      Catch::Matchers::ContainsSubstring(
                          "TargetUpper = 3 GHz (3 × Target by default) lies outside a "
                          "TabulatedConductivity"));
    auto outside = config;
    outside["Solver"]["Driven"]["Samples"] = {
        {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}};
    CHECK_THROWS_WITH(
        IoData(outside, false),
        Catch::Matchers::ContainsSubstring(
            "The frequency sample 3 GHz lies outside a TabulatedConductivity"));
  }
  SECTION("Only problems which use the permittivity warn about its defects")
  {
    // A PoleResidue term with gain. Electrostatics uses its static limit and warns;
    // magnetostatics does not use the permittivity and does not warn.
    auto Output = [](const json &config)
    {
      std::fflush(stdout);
      std::FILE *tmp = std::tmpfile();
      REQUIRE(tmp);
      const int saved = dup(fileno(stdout));
      dup2(fileno(tmp), fileno(stdout));
      IoData iodata(config, false);
      std::fflush(stdout);
      dup2(saved, fileno(stdout));
      close(saved);
      std::rewind(tmp);
      std::string out;
      for (int c; (c = std::fgetc(tmp)) != EOF;)
      {
        out.push_back(static_cast<char>(c));
      }
      std::fclose(tmp);
      return out;
    };
    const std::string warning = "frequency-dependent Permittivity of material 1";
    for (const auto *type : {"Electrostatic", "Magnetostatic"})
    {
      CAPTURE(type);
      auto config = MakeConfig();
      config["Problem"]["Type"] = type;
      config["Domains"]["Materials"][0]["Permittivity"]["Terms"][0]["Residue"] = -1.0;
      CHECK((Output(config).find(warning) != std::string::npos) ==
            (std::string(type) == "Electrostatic"));
    }

    // Gain of the whole material is diagnosed apart from the stored energy, which
    // PoleResidue terms do not specify. A RAW −0.5/(s + 1) compensated by a typed Debye
    // 1/(1 + s) (τ = 1 s) is passive, so not gain, but has no stored energy. Neither is
    // diagnosed for electrostatics, which uses the static permittivity.
    const std::string gain = "has gain", unspecified = "no stored-energy realization";
    auto WithTerms = [&](const json &terms, const char *type)
    {
      auto config = MakeConfig();
      config["Problem"]["Type"] = type;
      config["Domains"]["Materials"][0]["Permittivity"]["Terms"] = terms;
      return Output(config);
    };
    const json compensated = {
        {{"Type", "Debye"}, {"DeltaPermittivity", 1.0}, {"RelaxationTime", 1.0e9}},
        {{"Type", "PoleResidue"}, {"Pole", -1.0}, {"Residue", -0.5}}};
    {
      const auto out = WithTerms(compensated, "Driven");
      CAPTURE(out);
      CHECK(out.find(unspecified) != std::string::npos);
      // The runtime owns the actual omissions: the configuration can only state them as
      // conditional on the material being on the mesh.
      CHECK(out.find("If this material is on the mesh") != std::string::npos);
      CHECK(out.find(gain) == std::string::npos);
      CHECK(WithTerms(compensated, "Electrostatic").find(unspecified) == std::string::npos);
    }
    {
      // A passive PoleResidue Debye states the same, and a typed Debye does not.
      const auto out = WithTerms(
          {{{"Type", "PoleResidue"}, {"Pole", -1.0}, {"Residue", 1.0}}}, "Driven");
      CAPTURE(out);
      CHECK(out.find(unspecified) != std::string::npos);
      CHECK(out.find(gain) == std::string::npos);
      CHECK(
          WithTerms(
              {{{"Type", "Debye"}, {"DeltaPermittivity", 1.0}, {"RelaxationTime", 1.0e9}}},
              "Driven")
              .find(unspecified) == std::string::npos);
    }
    {
      // Gain is reported as such, without a claim that the field solution is invalid.
      const auto out = WithTerms(
          {{{"Type", "PoleResidue"}, {"Pole", -1.0}, {"Residue", -1.0}}}, "Driven");
      CAPTURE(out);
      CHECK(out.find(gain) != std::string::npos);
      CHECK(out.find("not physical") == std::string::npos);
    }
  }
  SECTION("Adaptive circuit synthesis is accepted")
  {
    auto config = MakeConfig();
    // Synthesis requires two distinct samples, independently of the material model.
    config["Solver"]["Driven"]["Samples"][0]["MaxFreq"] = 2.0;
    config["Solver"]["Driven"]["AdaptiveTol"] = 1.0e-3;
    config["Solver"]["Driven"]["AdaptiveCircuitSynthesis"] = true;
    json port;
    port["Index"] = 1;
    port["Attributes"] = {2};
    port["R"] = 50.0;
    port["Direction"] = "+X";
    port["Excitation"] = true;
    config["Boundaries"]["LumpedPort"] = json::array({port});
    CHECK_NOTHROW(IoData(config, false));
  }
  SECTION("Numeric wave ports and absorbing boundaries are accepted")
  {
    // Absorbing boundaries are checked against the neighboring material on the mesh.
    auto config = MakeConfig();
    config["Boundaries"]["WavePort"] = {{{"Index", 1}, {"Attributes", {2}}}};
    config["Boundaries"]["WavePortPEC"] = {{"Attributes", {3}}};
    config["Boundaries"]["Absorbing"] = {{"Attributes", {4}}};
    CHECK_NOTHROW(IoData(config, false));
  }
  SECTION("Floquet ports and nonzero periodic Floquet wave vectors are accepted")
  {
    auto config = MakeConfig();
    config["Boundaries"]["FloquetPort"] = {{{"Index", 1}, {"Attributes", {4}}}};
    config["Boundaries"]["Periodic"] = {
        {"FloquetWaveVector", {0.0, 0.1, 0.0}},
        {"BoundaryPairs", {{{"DonorAttributes", {2}}, {"ReceiverAttributes", {3}}}}}};
    CHECK_NOTHROW(IoData(config, false));
  }
}

TEST_CASE("ConcretizeDefaults", "[config][Serial]")
{
  SECTION("Electrostatic resolves linear solver sentinels")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    IoData iodata(config, false);

    // CheckConfiguration should have resolved the sentinels.
    CHECK(iodata.solver.linear.type == LinearSolver::BOOMER_AMG);
    CHECK(iodata.solver.linear.krylov_solver == KrylovSolver::CG);
    CHECK(iodata.solver.linear.initial_guess == 1);
    CHECK(iodata.solver.linear.pc_mat_shifted == 0);
    CHECK(iodata.solver.linear.mg_smooth_aux == 0);
    CHECK(iodata.solver.linear.mg_cycle == MultigridCycle::SYMMETRIC);
    CHECK(iodata.solver.linear.ams_singular_op == 0);
    CHECK(iodata.solver.linear.amg_agg_coarsen == 1);
    CHECK(iodata.solver.linear.ams_max_it == 1);
    CHECK(iodata.solver.linear.mg_cycle_it == 1);
    CHECK(GetPreconditionerMatrixSymmetry(iodata) == MatrixSymmetry::SPD);

    // ConcretizeDefaults should write resolved values back to JSON.
    config = IoData::ConcretizeDefaults(iodata, config);

    auto &j_linear = config["Solver"]["Linear"];
    CHECK(j_linear["Type"].get<std::string>() == "BoomerAMG");
    CHECK(j_linear["KSPType"].get<std::string>() == "CG");
    CHECK(j_linear["InitialGuess"].get<int>() == 1);
    CHECK(j_linear["PCMatShifted"].get<int>() == 0);
    CHECK(j_linear["MGAuxiliarySmoother"].get<int>() == 0);
    CHECK(j_linear["MGCycleType"].get<std::string>() == "Symmetric");
    CHECK(j_linear["AMSSingularOperator"].get<int>() == 0);
    CHECK(j_linear["AMGAggressiveCoarsening"].get<int>() == 1);
    CHECK(j_linear["AMSMaxIts"].get<int>() == 1);
    CHECK(j_linear["MGCycleIts"].get<int>() == 1);
    CHECK(config["Domains"]["Materials"][0]["Permittivity"] == 1.0);
  }

  SECTION("Omitted Output resolves to default and concretizes (issue #745)")
  {
    // The schema marks Problem.Output optional, so a config without it must parse
    // without aborting and fall back to the documented "postpro" default.
    json config = {{"Problem", {{"Type", "Electrostatic"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    IoData iodata(config, false);
    CHECK(iodata.problem.output == "postpro");

    // ConcretizeDefaults must emit the resolved, non-empty value back to JSON.
    config = IoData::ConcretizeDefaults(iodata, config);
    CHECK(config["Problem"]["Output"].get<std::string>() == "postpro");
  }

  SECTION("Magnetostatic resolves to AMS with singular operator")
  {
    json config = {{"Problem", {{"Type", "Magnetostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    IoData iodata(config, false);
    CHECK(iodata.solver.linear.type == LinearSolver::AMS);
    CHECK(iodata.solver.linear.krylov_solver == KrylovSolver::CG);
    CHECK(iodata.solver.linear.ams_singular_op == 1);
    CHECK(iodata.solver.linear.ams_max_it == 1);
    CHECK(iodata.solver.linear.ams_agglomeration_target == 2048);
    CHECK(iodata.solver.linear.mg_cycle_it == 1);
    CHECK(GetPreconditionerMatrixSymmetry(iodata) == MatrixSymmetry::SPD);

    config = IoData::ConcretizeDefaults(iodata, config);
    CHECK(config["Solver"]["Linear"]["Type"].get<std::string>() == "AMS");
    CHECK(config["Solver"]["Linear"]["AMSSingularOperator"].get<int>() == 1);
    CHECK(config["Solver"]["Linear"]["AMSMaxIts"].get<int>() == 1);
    CHECK(config["Solver"]["Linear"]["AMSAgglomerationTarget"].get<int>() == 2048);
    CHECK(config["Solver"]["Linear"]["MGCycleIts"].get<int>() == 1);
    CHECK(config["Solver"]["Magnetostatic"]["InactivePorts"] == "Open");
  }

  SECTION("AMSAgglomerationTarget is read, with 0 to disable the agglomeration")
  {
    auto Config = [](int target)
    {
      return json{
          {"Problem", {{"Type", "Magnetostatic"}, {"Output", "test_output"}}},
          {"Model", {{"Mesh", "test.msh"}}},
          {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
          {"Boundaries", json::object()},
          {"Solver", {{"Linear", {{"Type", "AMS"}, {"AMSAgglomerationTarget", target}}}}}};
    };
    for (int target : {0, 512})
    {
      json config = Config(target);
      CHECK(ValidateConfig(config).empty());
      IoData iodata(config, false);
      CHECK(iodata.solver.linear.ams_agglomeration_target == target);
      config = IoData::ConcretizeDefaults(iodata, config);
      CHECK(config["Solver"]["Linear"]["AMSAgglomerationTarget"].get<int>() == target);
    }
    CHECK_FALSE(ValidateConfig(Config(-1)).empty());
  }

  SECTION("User-specified values survive concretization")
  {
    json config = {
        {"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", json::object()},
        {"Solver", {{"Order", 3}, {"Linear", {{"Type", "BoomerAMG"}, {"KSPType", "CG"}}}}}};

    IoData iodata(config, false);
    config = IoData::ConcretizeDefaults(iodata, config);

    // User-specified values should be preserved.
    CHECK(config["Solver"]["Order"].get<int>() == 3);
    CHECK(config["Solver"]["Linear"]["Type"].get<std::string>() == "BoomerAMG");
    CHECK(config["Solver"]["Linear"]["KSPType"].get<std::string>() == "CG");
  }

  SECTION("EigenSolverBackend DEFAULT resolves to concrete backend")
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};

    IoData iodata(config, false);

#if defined(PALACE_WITH_SLEPC)
    CHECK(iodata.solver.eigenmode.type == EigenSolverBackend::SLEPC);
#elif defined(PALACE_WITH_ARPACK)
    CHECK(iodata.solver.eigenmode.type == EigenSolverBackend::ARPACK);
#endif

    config = IoData::ConcretizeDefaults(iodata, config);

    // The resolved config should say the concrete backend name, not "Default".
    auto type_str = config["Solver"]["Eigenmode"]["Type"].get<std::string>();
#if defined(PALACE_WITH_SLEPC)
    CHECK(type_str == "SLEPc");
#elif defined(PALACE_WITH_ARPACK)
    CHECK(type_str == "ARPACK");
#endif
  }

  SECTION("WavePort eigen solver DEFAULT resolves to concrete backend")
  {
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries",
         {{"WavePort", {{{"Index", 1}, {"Attributes", {2}}, {"Excitation", true}}}}}},
        {"Solver",
         {{"Driven",
           {{"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}}}}}}}}};

    IoData iodata(config, false);
    config = IoData::ConcretizeDefaults(iodata, config);

    auto type_str = config["Boundaries"]["WavePort"][0]["SolverType"].get<std::string>();
#if defined(PALACE_WITH_SLEPC)
    CHECK(type_str == "SLEPc");
#elif defined(PALACE_WITH_ARPACK)
    CHECK(type_str == "ARPACK");
#endif
  }

  SECTION("mg_smooth_order resolves from solver order")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Order", 5}}}};

    IoData iodata(config, false);
    // max(2 * 5, 4) = 10
    CHECK(iodata.solver.linear.mg_smooth_order == 10);
    // ams_max_it defaults to solver.order = 5
    CHECK(iodata.solver.linear.ams_max_it == 5);

    config = IoData::ConcretizeDefaults(iodata, config);
    CHECK(config["Solver"]["Linear"]["MGSmoothOrder"].get<int>() == 10);
    CHECK(config["Solver"]["Linear"]["AMSMaxIts"].get<int>() == 5);
  }

  SECTION("max_size defaults to max_it")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Linear", {{"MaxIts", 200}}}}}};

    IoData iodata(config, false);
    CHECK(iodata.solver.linear.max_size == 200);

    config = IoData::ConcretizeDefaults(iodata, config);
    CHECK(config["Solver"]["Linear"]["MaxSize"].get<int>() == 200);
  }

  SECTION("Solver.Order default captured")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    IoData iodata(config, false);
    CHECK(iodata.solver.order == 1);

    config = IoData::ConcretizeDefaults(iodata, config);
    CHECK(config["Solver"]["Order"].get<int>() == 1);
  }

  SECTION("Linear default Tol, MaxIts, and orthogonalization captured")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", json::object()}};

    IoData iodata(config, false);
    config = IoData::ConcretizeDefaults(iodata, config);
    auto &j_linear = config["Solver"]["Linear"];

    CHECK(j_linear["Tol"].get<double>() == Catch::Approx(1.0e-6));
    CHECK(j_linear["MaxIts"].get<int>() == 100);
    // PCSide, ColumnOrdering, and GSOrthogonalization default to the DEFAULT enum value
    // (not a compile-time alias); the concretized name records that the user accepted
    // Palace's internal default rather than naming a specific backend option.
    CHECK(j_linear["GSOrthogonalization"].get<std::string>() == "Default");
    CHECK(j_linear["PCSide"].get<std::string>() == "Default");
    CHECK(j_linear["ColumnOrdering"].get<std::string>() == "Default");
  }

  SECTION("Driven resolves InitialGuess to true for uniform and adaptive sweeps")
  {
    auto make_config = [](bool adaptive)
    {
      json driven = {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}};
      if (adaptive)
      {
        driven["AdaptiveTol"] = 1.0e-3;
      }
      return json{{"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
                  {"Model", {{"Mesh", "test.msh"}}},
                  {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                  {"Boundaries", {{"WavePort", {{{"Index", 1}, {"Attributes", {2}}}}}}},
                  {"Solver", {{"Driven", driven}}}};
    };
    for (bool adaptive : {false, true})
    {
      INFO("adaptive = " << adaptive);
      json config = make_config(adaptive);
      IoData iodata(config, false);
      CHECK(iodata.solver.linear.initial_guess == 1);
      config = IoData::ConcretizeDefaults(iodata, config);
      CHECK(config["Solver"]["Linear"]["InitialGuess"].get<int>() == 1);

      // An explicit false is kept.
      config = make_config(adaptive);
      config["Solver"]["Linear"] = {{"InitialGuess", false}};
      IoData iodata_off(config, false);
      CHECK(iodata_off.solver.linear.initial_guess == 0);
    }
  }

  SECTION("Transient resolves Type DEFAULT to GeneralizedAlpha")
  {
    json config = {
        {"Problem", {{"Type", "Transient"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", json::object()},
        {"Solver",
         {{"Transient",
           {{"Excitation", "Sinusoidal"}, {"MaxTime", 1.0}, {"TimeStep", 0.01}}}}}};

    IoData iodata(config, false);
    CHECK(iodata.solver.transient.type == TimeSteppingScheme::GEN_ALPHA);

    config = IoData::ConcretizeDefaults(iodata, config);
    auto &j_transient = config["Solver"]["Transient"];
    // Must resolve to the concrete name, NOT "Default". This depends on the ordering
    // contract in PALACE_JSON_SERIALIZE_ENUM(TimeSteppingScheme, ...).
    CHECK(j_transient["Type"].get<std::string>() == "GeneralizedAlpha");
    // Order is not consumed by GeneralizedAlpha/RungeKutta and triggers a warning at
    // parse time if emitted; ConcretizeTransient must omit it for these schemes.
    CHECK_FALSE(j_transient.contains("Order"));
    CHECK_FALSE(j_transient.contains("RelTol"));
    CHECK_FALSE(j_transient.contains("AbsTol"));
  }

  SECTION("Eigenmode captures additional defaults")
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};

    IoData iodata(config, false);
    config = IoData::ConcretizeDefaults(iodata, config);
    auto &j_eigen = config["Solver"]["Eigenmode"];

    CHECK(j_eigen["Tol"].get<double>() == Catch::Approx(1.0e-6));
    CHECK(j_eigen["N"].get<int>() == 1);
    CHECK(j_eigen["Save"].get<int>() == 0);
    CHECK(j_eigen["PEPLinear"].get<bool>() == true);
    CHECK(j_eigen["Scaling"].get<bool>() == true);
    CHECK(j_eigen["StartVector"].get<bool>() == true);
    CHECK(j_eigen["StartVectorConstant"].get<bool>() == false);
    CHECK(j_eigen["MassOrthogonal"].get<bool>() == false);
  }

  SECTION("ComplexCoarseSolve is disabled with AMS and BoomerAMG")
  {
    // AMS and BoomerAMG cannot be given the complex-valued coarse matrix as a real-valued
    // system of twice the size: an explicit true falls back to false, also when the type
    // is the resolved default, and the resolved configuration says so. Other types keep
    // it, and so does a boundary mode problem without multigrid, which replaces AMS and
    // BoomerAMG by a sparse direct solver.
    auto Resolve = [](const char *problem, json solver)
    {
      json config = {{"Problem", {{"Type", problem}, {"Output", "test_output"}}},
                     {"Model", {{"Mesh", "test.msh"}}},
                     {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                     {"Boundaries", json::object()},
                     {"Solver", std::move(solver)}};
      IoData iodata(config, false);
      config = IoData::ConcretizeDefaults(iodata, config);
      CHECK(config["Solver"]["Linear"]["ComplexCoarseSolve"].get<bool>() ==
            iodata.solver.linear.complex_coarse_solve);
      return iodata.solver.linear;
    };
    auto Linear = [](const char *type, int mg_max_levels = -1)
    {
      json linear = {{"Type", type}, {"ComplexCoarseSolve", true}};
      if (mg_max_levels > 0)
      {
        linear["MGMaxLevels"] = mg_max_levels;
      }
      return linear;
    };
    const json eigenmode = {{"Target", 1.0}}, boundary_mode = {{"Freq", 10.0}};
    for (const char *type : {"AMS", "BoomerAMG"})
    {
      INFO("type " << type);
      CHECK_FALSE(Resolve("Eigenmode", {{"Eigenmode", eigenmode}, {"Linear", Linear(type)}})
                      .complex_coarse_solve);
      CHECK_FALSE(
          Resolve("Eigenmode", {{"Eigenmode", eigenmode}, {"Linear", Linear(type, 1)}})
              .complex_coarse_solve);
      CHECK_FALSE(Resolve("BoundaryMode",
                          {{"BoundaryMode", boundary_mode}, {"Linear", Linear(type, 2)}})
                      .complex_coarse_solve);
      CHECK(Resolve("BoundaryMode",
                    {{"BoundaryMode", boundary_mode}, {"Linear", Linear(type)}})
                .complex_coarse_solve);
    }
    {
      // A real-valued problem does not use the option: it is left as it is, without a
      // warning.
      const auto linear = Resolve("Magnetostatic", {{"Linear", Linear("Default")}});
      CHECK(linear.type == LinearSolver::AMS);
      CHECK(linear.complex_coarse_solve);
    }
    for (const bool pc_mat_real : {false, true})
    {
      // The wave ports of a driven problem keep the inherited value for their mode solver,
      // which uses a sparse direct solver, unless PCMatReal overrides it. An explicit
      // per-port value is kept as it is.
      INFO("PCMatReal " << pc_mat_real);
      auto linear = Linear("AMS");
      linear["PCMatReal"] = pc_mat_real;
      json config = {
          {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
          {"Model", {{"Mesh", "test.msh"}}},
          {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
          {"Boundaries",
           {{"WavePort",
             {{{"Index", 1}, {"Attributes", {2}}, {"Excitation", true}},
              {{"Index", 2}, {"Attributes", {3}}, {"ComplexCoarseSolve", false}}}}}},
          {"Solver",
           {{"Driven",
             {{"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}}}}}},
            {"Linear", linear}}}};
      IoData iodata(config, false);
      CHECK_FALSE(iodata.solver.linear.complex_coarse_solve);
      const auto &port1 = iodata.boundaries.waveport.at(1).complex_coarse_solve;
      const auto &port2 = iodata.boundaries.waveport.at(2).complex_coarse_solve;
      CHECK(port1.has_value() == !pc_mat_real);
      CHECK(port1.value_or(true));
      CHECK(port2.has_value());
      CHECK_FALSE(port2.value_or(true));

      // The resolved configuration has the values which are used, so that it gives the
      // same simulation.
      config = IoData::ConcretizeDefaults(iodata, config);
      const auto &j_ports = config["Boundaries"]["WavePort"];
      CHECK_FALSE(config["Solver"]["Linear"]["ComplexCoarseSolve"].get<bool>());
      CHECK(j_ports[0].contains("ComplexCoarseSolve") == !pc_mat_real);
      CHECK(j_ports[0].value("ComplexCoarseSolve", true));
      CHECK_FALSE(j_ports[1].at("ComplexCoarseSolve").get<bool>());
      IoData iodata2(config, false);
      CHECK_FALSE(iodata2.solver.linear.complex_coarse_solve);
      CHECK(iodata2.boundaries.waveport.at(1).complex_coarse_solve == port1);
      CHECK(iodata2.boundaries.waveport.at(2).complex_coarse_solve == port2);
    }
    {
      // The default of a frequency domain problem is a sparse direct solver if there is
      // one in the build, AMS otherwise.
      const auto linear =
          Resolve("Eigenmode", {{"Eigenmode", eigenmode}, {"Linear", Linear("Default")}});
      CHECK(linear.complex_coarse_solve == (linear.type != LinearSolver::AMS));
    }
    CHECK(Resolve("Eigenmode", {{"Eigenmode", eigenmode}, {"Linear", Linear("Jacobi")}})
              .complex_coarse_solve);
    CHECK_FALSE(
        Resolve("Eigenmode", {{"Eigenmode", eigenmode}, {"Linear", {{"Type", "AMS"}}}})
            .complex_coarse_solve);
  }

  SECTION("Multigrid V-cycles resolve from the problem and the Krylov solver")
  {
    // The first two solves choose the V-cycles by default for eigenmode problems with GMRES
    // and FGMRES, also with an explicit smoothing order. One-sided V-cycles, or the choice,
    // are an error with CG. The smoothing order is that of symmetric V-cycles.
    auto Resolve = [](const char *problem, json linear, int order = 2)
    {
      json solver = {{"Order", order}, {"Linear", std::move(linear)}};
      json boundaries = json::object();
      if (std::string(problem) == "Eigenmode")
      {
        solver["Eigenmode"] = {{"Target", 1.0}};
      }
      else if (std::string(problem) == "BoundaryMode")
      {
        solver["BoundaryMode"] = {{"Freq", 10.0}};
      }
      else if (std::string(problem) == "Driven")
      {
        solver["Driven"] = {
            {"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}}}}};
        boundaries["LumpedPort"] = {{{"Index", 1},
                                     {"Attributes", {2}},
                                     {"R", 50.0},
                                     {"Direction", "+X"},
                                     {"Excitation", true}}};
      }
      else if (std::string(problem) == "Transient")
      {
        solver["Transient"] = {
            {"Excitation", "Sinusoidal"}, {"MaxTime", 1.0}, {"TimeStep", 0.01}};
      }
      json config = {{"Problem", {{"Type", problem}, {"Output", "test_output"}}},
                     {"Model", {{"Mesh", "test.msh"}}},
                     {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                     {"Boundaries", std::move(boundaries)},
                     {"Solver", std::move(solver)}};
      IoData iodata(config, false);
      config = IoData::ConcretizeDefaults(iodata, config);
      CHECK(config["Solver"]["Linear"]["MGCycleType"].get<std::string>() ==
            ToString(iodata.solver.linear.mg_cycle));
      CHECK(config["Solver"]["Linear"]["MGSmoothOrder"].get<int>() ==
            iodata.solver.linear.mg_smooth_order);

      // The resolved configuration, with both settings, resolves to the same V-cycles.
      IoData resolved(config, false);
      CHECK(resolved.solver.linear.mg_cycle == iodata.solver.linear.mg_cycle);
      CHECK(resolved.solver.linear.mg_smooth_order == iodata.solver.linear.mg_smooth_order);
      return iodata.solver.linear;
    };
    const auto eigenmode = Resolve("Eigenmode", json::object());
    CHECK(eigenmode.krylov_solver == KrylovSolver::GMRES);
    CHECK(eigenmode.mg_cycle == MultigridCycle::AUTO);
    CHECK(eigenmode.mg_smooth_order == 4);
    CHECK(Resolve("Eigenmode", json::object(), 3).mg_smooth_order == 6);
    CHECK(Resolve("Eigenmode", {{"KSPType", "FGMRES"}}).mg_cycle == MultigridCycle::AUTO);
    const auto driven = Resolve("Driven", json::object());
    CHECK(driven.krylov_solver == KrylovSolver::GMRES);
    CHECK(driven.mg_cycle == MultigridCycle::SYMMETRIC);
    const auto driven_one_sided = Resolve("Driven", {{"MGCycleType", "OneSided"}});
    CHECK(driven_one_sided.mg_cycle == MultigridCycle::ONE_SIDED);
    CHECK(driven_one_sided.mg_smooth_order == 4);
    const auto boundary_mode = Resolve("BoundaryMode", {{"MGMaxLevels", 2}});
    CHECK(boundary_mode.krylov_solver == KrylovSolver::GMRES);
    CHECK(boundary_mode.mg_cycle == MultigridCycle::SYMMETRIC);
    CHECK(Resolve("BoundaryMode", {{"MGMaxLevels", 2}, {"MGCycleType", "Auto"}}).mg_cycle ==
          MultigridCycle::AUTO);
    for (const char *problem : {"Electrostatic", "Magnetostatic", "Transient"})
    {
      INFO("problem " << problem);
      const auto linear = Resolve(problem, json::object());
      CHECK(linear.krylov_solver == KrylovSolver::CG);
      CHECK(linear.mg_cycle == MultigridCycle::SYMMETRIC);
      CHECK(linear.mg_smooth_order == 4);
    }
    CHECK(Resolve("Eigenmode", {{"KSPType", "CG"}}).mg_cycle == MultigridCycle::SYMMETRIC);
    CHECK(Resolve("Eigenmode", {{"MGCycleType", "Symmetric"}}).mg_cycle ==
          MultigridCycle::SYMMETRIC);
    CHECK(Resolve("Eigenmode", {{"MGCycleType", "OneSided"}}).mg_cycle ==
          MultigridCycle::ONE_SIDED);
    const auto explicit_order = Resolve("Eigenmode", {{"MGSmoothOrder", 6}});
    CHECK(explicit_order.mg_cycle == MultigridCycle::AUTO);
    CHECK(explicit_order.mg_smooth_order == 6);
    CHECK(Resolve("Eigenmode", {{"MGSmoothOrder", 6}, {"MGCycleType", "Auto"}}).mg_cycle ==
          MultigridCycle::AUTO);
    CHECK_THROWS(Resolve("Eigenmode", {{"KSPType", "CG"}, {"MGCycleType", "OneSided"}}));
    CHECK_THROWS(Resolve("Eigenmode", {{"KSPType", "CG"}, {"MGCycleType", "Auto"}}));
    CHECK_THROWS(Resolve("Electrostatic", {{"MGCycleType", "OneSided"}}));
  }

  SECTION("Round-trip: resolved config validates and re-parses identically")
  {
    // Start from a sparse Electrostatic config with one non-default (Order=3) and one
    // user-set Linear field (MaxIts=250). Everything else resolves from defaults.
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Order", 3}, {"Linear", {{"MaxIts", 250}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    // The resolved config must pass schema validation; otherwise a user cannot
    // actually re-run Palace on the produced file.
    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);

    CHECK(iodata2.solver.order == iodata1.solver.order);
    const auto &l1 = iodata1.solver.linear;
    const auto &l2 = iodata2.solver.linear;
    CHECK(l2.type == l1.type);
    CHECK(l2.krylov_solver == l1.krylov_solver);
    CHECK(l2.tol == l1.tol);
    CHECK(l2.max_it == l1.max_it);
    CHECK(l2.max_size == l1.max_size);
    CHECK(l2.initial_guess == l1.initial_guess);
    CHECK(l2.pc_mat_shifted == l1.pc_mat_shifted);
    CHECK(l2.mg_smooth_aux == l1.mg_smooth_aux);
    CHECK(l2.mg_smooth_order == l1.mg_smooth_order);
    CHECK(l2.mg_cycle == l1.mg_cycle);
    CHECK(l2.mg_cycle_it == l1.mg_cycle_it);
    CHECK(l2.ams_singular_op == l1.ams_singular_op);
    CHECK(l2.ams_max_it == l1.ams_max_it);
    CHECK(l2.ams_agglomeration_target == l1.ams_agglomeration_target);
    CHECK(l2.amg_agg_coarsen == l1.amg_agg_coarsen);
    CHECK(l2.reorder_reuse == l1.reorder_reuse);
    CHECK(l2.pc_side == l1.pc_side);
    CHECK(l2.sym_factorization == l1.sym_factorization);
    CHECK(l2.gs_orthog == l1.gs_orthog);
  }

  SECTION("Round-trip: Model, Refinement, and Boundaries are reproducible")
  {
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model",
         {{"Mesh", "test.msh"},
          {"L0", 1.0e-3},
          {"MakeSimplex", true},
          {"Partitioning", "parts.txt"},
          {"Refinement", {{"MaxIts", 4}, {"MaxSize", 1000}, {"UpdateFraction", 0.5}}}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries",
         {{"Absorbing", {{"Attributes", {2}}, {"Order", 2}}},
          {"Conductivity", {{{"Attributes", {3}}, {"Conductivity", 5.8e7}}}},
          {"Impedance",
           {{{"Attributes", {4}}, {"Rs", 50.0}, {"Ls", 1.0e-9}, {"Cs", 1.0e-12}}}},
          {"RationalImpedance",
           {{{"Attributes", {8}},
             {"Numerator", {5.0e-8, 0.0}},
             {"Denominator", {5.0e-20, 1.0e-9, 50.0}}}}},
          {"LumpedPort",
           {{{"Index", 1},
             {"Attributes", {5}},
             {"Direction", "+X"},
             {"R", 50.0},
             {"L", 1.0e-9},
             {"Excitation", true},
             {"Active", false}}}},
          {"FloquetPort", {{{"Index", 2}, {"Attributes", {12}}}}},
          {"Periodic",
           {{"FloquetWaveVector", {0.1, 0.2, 0.3}},
            {"BoundaryPairs",
             {{{"DonorAttributes", {10}}, {"ReceiverAttributes", {11}}}}}}},
          {"Postprocessing",
           {{"SurfaceFlux",
             {{{"Index", 1},
               {"Attributes", {6}},
               {"Type", "Electric"},
               {"TwoSided", true}}}},
            {"Dielectric",
             {{{"Index", 1},
               {"Attributes", {7}},
               {"Type", "MA"},
               {"Thickness", 1.0e-9},
               {"Permittivity", 4.0},
               {"LossTan", 0.002}}}}}}}},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);

    const auto &m1 = iodata1.model;
    const auto &m2 = iodata2.model;
    CHECK(m2.L0 == m1.L0);
    CHECK(m2.Lc == m1.Lc);
    CHECK(m2.remove_curvature == m1.remove_curvature);
    CHECK(m2.make_simplex == m1.make_simplex);
    CHECK(m2.make_hex == m1.make_hex);
    CHECK(m2.reorder_elements == m1.reorder_elements);
    CHECK(m2.clean_unused_elements == m1.clean_unused_elements);
    CHECK(m2.crack_bdr_elements == m1.crack_bdr_elements);
    CHECK(m2.refine_crack_elements == m1.refine_crack_elements);
    CHECK(m2.crack_displ_factor == m1.crack_displ_factor);
    CHECK(m2.add_bdr_elements == m1.add_bdr_elements);
    CHECK(m2.export_prerefined_mesh == m1.export_prerefined_mesh);
    CHECK(m2.reorient_tet_mesh == m1.reorient_tet_mesh);
    CHECK(m2.partitioning == m1.partitioning);
    const auto &r1 = m1.refinement;
    const auto &r2 = m2.refinement;
    CHECK(r2.tol == r1.tol);
    CHECK(r2.max_it == r1.max_it);
    CHECK(r2.max_size == r1.max_size);
    CHECK(r2.nonconformal == r1.nonconformal);
    CHECK(r2.max_nc_levels == r1.max_nc_levels);
    CHECK(r2.update_fraction == r1.update_fraction);
    CHECK(r2.maximum_imbalance == r1.maximum_imbalance);
    CHECK(r2.save_adapt_iterations == r1.save_adapt_iterations);
    CHECK(r2.save_adapt_mesh == r1.save_adapt_mesh);
    CHECK(r2.uniform_ref_levels == r1.uniform_ref_levels);
    CHECK(r2.ser_uniform_ref_levels == r1.ser_uniform_ref_levels);
    CHECK(iodata2.boundaries.farfield.order == iodata1.boundaries.farfield.order);
    REQUIRE(iodata1.boundaries.conductivity.size() == 1);
    REQUIRE(iodata2.boundaries.conductivity.size() == 1);
    CHECK(iodata2.boundaries.conductivity[0].h == iodata1.boundaries.conductivity[0].h);
    CHECK(iodata2.boundaries.conductivity[0].external ==
          iodata1.boundaries.conductivity[0].external);
    REQUIRE(iodata1.boundaries.impedance.size() == 1);
    REQUIRE(iodata2.boundaries.impedance.size() == 1);
    CHECK(iodata2.boundaries.impedance[0].Rs == iodata1.boundaries.impedance[0].Rs);
    CHECK(iodata2.boundaries.impedance[0].Ls == iodata1.boundaries.impedance[0].Ls);
    CHECK(iodata2.boundaries.impedance[0].Cs == iodata1.boundaries.impedance[0].Cs);
    CHECK(iodata2.boundaries.impedance[0].crack == iodata1.boundaries.impedance[0].crack);
    CHECK(iodata2.boundaries.conductivity[0].crack ==
          iodata1.boundaries.conductivity[0].crack);
    REQUIRE(iodata1.boundaries.rational_impedance.size() == 1);
    REQUIRE(iodata2.boundaries.rational_impedance.size() == 1);
    CHECK(iodata2.boundaries.rational_impedance[0].attributes ==
          iodata1.boundaries.rational_impedance[0].attributes);
    CHECK(iodata2.boundaries.rational_impedance[0].num ==
          iodata1.boundaries.rational_impedance[0].num);
    CHECK(iodata2.boundaries.rational_impedance[0].den ==
          iodata1.boundaries.rational_impedance[0].den);
    REQUIRE(iodata2.boundaries.lumpedport.count(1) == 1);
    const auto &lp1 = iodata1.boundaries.lumpedport.at(1);
    const auto &lp2 = iodata2.boundaries.lumpedport.at(1);
    CHECK(lp2.R == lp1.R);
    CHECK(lp2.L == lp1.L);
    CHECK(lp2.C == lp1.C);
    CHECK(lp2.Rs == lp1.Rs);
    CHECK(lp2.Ls == lp1.Ls);
    CHECK(lp2.Cs == lp1.Cs);
    CHECK(lp2.excitation == lp1.excitation);
    CHECK(lp2.active == lp1.active);
    REQUIRE(iodata2.boundaries.floquetport.count(2) == 1);
    const auto &fp1 = iodata1.boundaries.floquetport.at(2);
    const auto &fp2 = iodata2.boundaries.floquetport.at(2);
    CHECK(fp2.excitation == fp1.excitation);
    CHECK(fp2.inc_polarization == fp1.inc_polarization);
    CHECK(fp2.max_order == fp1.max_order);
    CHECK(iodata2.boundaries.periodic.wave_vector ==
          iodata1.boundaries.periodic.wave_vector);
    CHECK(iodata2.boundaries.periodic.floquet_reference_freq ==
          iodata1.boundaries.periodic.floquet_reference_freq);
    REQUIRE(iodata2.boundaries.postpro.flux.count(1) == 1);
    CHECK(iodata2.boundaries.postpro.flux.at(1).two_sided ==
          iodata1.boundaries.postpro.flux.at(1).two_sided);
    REQUIRE(iodata2.boundaries.postpro.dielectric.count(1) == 1);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).type ==
          iodata1.boundaries.postpro.dielectric.at(1).type);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).tandelta ==
          iodata1.boundaries.postpro.dielectric.at(1).tandelta);

    // Coverage gates. Each schema scope this fixture exercises is checked here so a
    // future schema addition without matching Concretize emission fails this section.
    // CrackInternalBoundaryElements is deprecated and only emitted when specified.
    auto model_gaps = SchemaCoverageGaps("/properties/Model", config["Model"],
                                         /*skip=*/{"Lc", "CrackInternalBoundaryElements"});
    INFO("Model missing keys: " << json(model_gaps).dump());
    CHECK(model_gaps.empty());

    // Boxes/Spheres are opt-in arrays of explicit refinement regions; absence means
    // no per-region refinement and there is no scalar default to emit.
    auto ref_gaps = SchemaCoverageGaps("/properties/Model/properties/Refinement",
                                       config["Model"]["Refinement"],
                                       /*skip=*/{"Boxes", "Spheres"});
    INFO("Model.Refinement missing keys: " << json(ref_gaps).dump());
    CHECK(ref_gaps.empty());

    auto abs_gaps = SchemaCoverageGaps("/properties/Boundaries/properties/Absorbing",
                                       config["Boundaries"]["Absorbing"]);
    INFO("Boundaries.Absorbing missing keys: " << json(abs_gaps).dump());
    CHECK(abs_gaps.empty());

    // Permittivity is opt-in: it adds the displacement and polarization currents.
    auto cond_gaps = SchemaCoverageGaps(
        "/properties/Boundaries/properties/Conductivity/items",
        config["Boundaries"]["Conductivity"][0], /*skip=*/{"Permittivity"});
    INFO("Boundaries.Conductivity[] missing keys: " << json(cond_gaps).dump());
    CHECK(cond_gaps.empty());

    auto imp_gaps = SchemaCoverageGaps("/properties/Boundaries/properties/Impedance/items",
                                       config["Boundaries"]["Impedance"][0]);
    INFO("Boundaries.Impedance[] missing keys: " << json(imp_gaps).dump());
    CHECK(imp_gaps.empty());

    auto rz_gaps =
        SchemaCoverageGaps("/properties/Boundaries/properties/RationalImpedance/items",
                           config["Boundaries"]["RationalImpedance"][0]);
    INFO("Boundaries.RationalImpedance[] missing keys: " << json(rz_gaps).dump());
    CHECK(rz_gaps.empty());

    // LumpedPort: Direction/CoordinateSystem/Elements are opt-in alternatives to
    // Attributes for declaring the port geometry; concretize does not synthesize them.
    auto lp_gaps = SchemaCoverageGaps("/properties/Boundaries/properties/LumpedPort/items",
                                      config["Boundaries"]["LumpedPort"][0],
                                      /*skip=*/{"CoordinateSystem", "Elements"});
    INFO("Boundaries.LumpedPort[] missing keys: " << json(lp_gaps).dump());
    CHECK(lp_gaps.empty());

    auto fp_gaps = SchemaCoverageGaps("/properties/Boundaries/properties/FloquetPort/items",
                                      config["Boundaries"]["FloquetPort"][0],
                                      /*skip=*/{"MaxOrder"});
    INFO("Boundaries.FloquetPort[] missing keys: " << json(fp_gaps).dump());
    CHECK(fp_gaps.empty());

    auto per_gaps = SchemaCoverageGaps("/properties/Boundaries/properties/Periodic",
                                       config["Boundaries"]["Periodic"]);
    INFO("Boundaries.Periodic missing keys: " << json(per_gaps).dump());
    CHECK(per_gaps.empty());
  }

  SECTION("User-written \"Default\" is replaced with the resolved concrete value")
  {
    // If the user explicitly writes the sentinel string, we must still concretize —
    // otherwise the resolved config contains a default, defeating the whole feature.
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Eigenmode", {{"Target", 1.0}, {"Type", "Default"}}},
                     {"Linear", {{"Type", "Default"}, {"KSPType", "Default"}}}}}};

    IoData iodata(config, false);
    config = IoData::ConcretizeDefaults(iodata, config);

    auto &j_eigen = config["Solver"]["Eigenmode"];
    auto &j_linear = config["Solver"]["Linear"];
    CHECK(j_eigen["Type"].get<std::string>() != "Default");
    CHECK(j_linear["Type"].get<std::string>() != "Default");
    CHECK(j_linear["KSPType"].get<std::string>() != "Default");
  }

  SECTION("Round-trip: Eigenmode DEFAULT backend resolved concretely")
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);
    CHECK(iodata2.solver.eigenmode.type == iodata1.solver.eigenmode.type);
    // The emitted Type must be the concrete backend name, not the alias "Default".
    CHECK(config["Solver"]["Eigenmode"]["Type"].get<std::string>() != "Default");
    CHECK(iodata2.solver.eigenmode.target == iodata1.solver.eigenmode.target);
    CHECK(iodata2.solver.eigenmode.target_upper == iodata1.solver.eigenmode.target_upper);
    CHECK(iodata2.solver.eigenmode.max_it == iodata1.solver.eigenmode.max_it);
    CHECK(iodata2.solver.eigenmode.max_size == iodata1.solver.eigenmode.max_size);
    CHECK(iodata2.solver.eigenmode.nonlinear_max_it ==
          iodata1.solver.eigenmode.nonlinear_max_it);

    // Coverage gate: every optional schema property under Solver.Eigenmode must be
    // emitted by ConcretizeDefaults. A schema addition without a Concretize update
    // surfaces here.
    auto eigen_gaps = SchemaCoverageGaps("/properties/Solver/properties/Eigenmode",
                                         config["Solver"]["Eigenmode"]);
    INFO("Solver.Eigenmode missing keys: " << json(eigen_gaps).dump());
    CHECK(eigen_gaps.empty());
  }

  SECTION("Round-trip: Substructuring")
  {
    json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver",
                    {{"Substructuring",
                      {{"Region", {{"Attributes", {1}}}},
                       {"Environment", {{"Attributes", {2}}}},
                       {"ModelFile", "environment.model"}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);
    CHECK(iodata2.solver.substructuring->save_model ==
          iodata1.solver.substructuring->save_model);
    CHECK(iodata2.solver.substructuring->model_file ==
          iodata1.solver.substructuring->model_file);
    CHECK(iodata2.solver.substructuring->condensation ==
          iodata1.solver.substructuring->condensation);
    CHECK(iodata2.solver.substructuring->leaf_size ==
          iodata1.solver.substructuring->leaf_size);
    CHECK(iodata2.solver.substructuring->compression_tol ==
          iodata1.solver.substructuring->compression_tol);
    CHECK(iodata2.solver.substructuring->model_compression_tol ==
          iodata1.solver.substructuring->model_compression_tol);
    CHECK(iodata2.solver.substructuring->adaptive_max_samples ==
          iodata1.solver.substructuring->adaptive_max_samples);
    CHECK(iodata2.solver.substructuring->environment_modes ==
          iodata1.solver.substructuring->environment_modes);
    CHECK(iodata2.solver.substructuring->environment_modes_only ==
          iodata1.solver.substructuring->environment_modes_only);

    // A file of the environment's modes is absent by default, as the model's.
    auto sub_gaps =
        SchemaCoverageGaps("/properties/Solver/properties/Substructuring",
                           config["Solver"]["Substructuring"], {"EnvironmentModesFile"});
    INFO("Solver.Substructuring missing keys: " << json(sub_gaps).dump());
    CHECK(sub_gaps.empty());
  }

  SECTION("Round-trip: Transient DEFAULT scheme resolved concretely")
  {
    json config = {
        {"Problem", {{"Type", "Transient"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", json::object()},
        {"Solver",
         {{"Transient",
           {{"Excitation", "Sinusoidal"}, {"MaxTime", 1.0}, {"TimeStep", 0.01}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);
    CHECK(iodata2.solver.transient.type == iodata1.solver.transient.type);
    CHECK(config["Solver"]["Transient"]["Type"].get<std::string>() != "Default");
    CHECK(iodata2.solver.transient.excitation == iodata1.solver.transient.excitation);
    CHECK(iodata2.solver.transient.max_t == iodata1.solver.transient.max_t);
    CHECK(iodata2.solver.transient.delta_t == iodata1.solver.transient.delta_t);

    // Coverage gate. Order/RelTol/AbsTol are intentionally only emitted for the
    // adaptive CVODE/ARKODE schemes (GEN_ALPHA/RUNGE_KUTTA warn if present); this
    // test uses the default GEN_ALPHA, so we skip them here.
    auto trans_gaps = SchemaCoverageGaps("/properties/Solver/properties/Transient",
                                         config["Solver"]["Transient"],
                                         /*skip=*/{"Order", "RelTol", "AbsTol"});
    INFO("Solver.Transient missing keys: " << json(trans_gaps).dump());
    CHECK(trans_gaps.empty());
  }

  SECTION("Round-trip: Magnetostatic and FluxLoop defaulted fields are reproducible")
  {
    json config = {
        {"Problem", {{"Type", "Magnetostatic"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries",
         {{"FluxLoop",
           {{{"Index", 3},
             {"FilmAttributes", {8}},
             {"HoleAttributes", {9}},
             {"FluxAmounts", {1.0}},
             {"Direction", "+Z"}}}},
          {"Superconductor",
           {{{"Attributes", {10}}, {"KineticInductance", 1.0e-12}},
            {{"Attributes", {11}}, {"PenetrationDepth", 0.1}, {"Thickness", 0.2}}}}}},
        {"Solver", json::object()}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    // The default excitation is the loop index, written out as such.
    CHECK(config["Boundaries"]["FluxLoop"][0]["Excitation"] == 3);
    IoData iodata2(config, false);
    CHECK(iodata2.boundaries.fluxloop.at(3).excitation ==
          iodata1.boundaries.fluxloop.at(3).excitation);
    CHECK(iodata2.boundaries.fluxloop.at(3).pec_lperp ==
          iodata1.boundaries.fluxloop.at(3).pec_lperp);

    // TwoSided is written out for every Superconductor. The (PenetrationDepth, Thickness)
    // and KineticInductance forms are mutually exclusive, so the keys of the unused form
    // are not.
    REQUIRE(config["Boundaries"]["Superconductor"].size() == 2);
    // The film of the flux loop is registered as a further Superconductor after the two
    // declared ones, in both IoData objects.
    REQUIRE(iodata1.boundaries.superconductor.size() == 3);
    REQUIRE(iodata2.boundaries.superconductor.size() == 3);
    for (std::size_t i = 0; i < 2; ++i)
    {
      const auto &j_sc = config["Boundaries"]["Superconductor"][i];
      CHECK_FALSE(j_sc.at("TwoSided").get<bool>());
      CHECK(iodata2.boundaries.superconductor[i].two_sided ==
            iodata1.boundaries.superconductor[i].two_sided);
      CHECK(iodata2.boundaries.superconductor[i].Ls ==
            iodata1.boundaries.superconductor[i].Ls);
    }
    CHECK_FALSE(config["Boundaries"]["Superconductor"][0].contains("PenetrationDepth"));
    CHECK_FALSE(config["Boundaries"]["Superconductor"][0].contains("Thickness"));
    CHECK_FALSE(config["Boundaries"]["Superconductor"][1].contains("KineticInductance"));

    auto ms_gaps = SchemaCoverageGaps("/properties/Solver/properties/Magnetostatic",
                                      config["Solver"]["Magnetostatic"], /*skip=*/{});
    INFO("Solver.Magnetostatic missing keys: " << json(ms_gaps).dump());
    CHECK(ms_gaps.empty());
    auto loop_gaps = SchemaCoverageGaps("/properties/Boundaries/properties/FluxLoop/items",
                                        config["Boundaries"]["FluxLoop"][0], /*skip=*/{});
    INFO("Boundaries.FluxLoop[] missing keys: " << json(loop_gaps).dump());
    CHECK(loop_gaps.empty());

    // PenetrationDepth/Thickness and KineticInductance are mutually exclusive forms with
    // no meaningful default (0.0 reads as a value), so they are only emitted as given.
    auto sc_gaps =
        SchemaCoverageGaps("/properties/Boundaries/properties/Superconductor/items",
                           config["Boundaries"]["Superconductor"][0],
                           /*skip=*/{"PenetrationDepth", "Thickness", "KineticInductance"});
    INFO("Boundaries.Superconductor[] missing keys: " << json(sc_gaps).dump());
    CHECK(sc_gaps.empty());
  }

  SECTION("Round-trip: BoundaryMode defaulted fields are reproducible")
  {
    // Freq is required at parse; only defaulted fields need verification.
    json config = {{"Problem", {{"Type", "BoundaryMode"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"BoundaryMode", {{"Freq", 10.0}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);
    const auto &b1 = iodata1.solver.boundary_mode;
    const auto &b2 = iodata2.solver.boundary_mode;
    CHECK(b2.n == b1.n);
    CHECK(b2.n_post == b1.n_post);
    CHECK(b2.target == b1.target);
    CHECK(b2.tol == b1.tol);
    CHECK(b2.max_size == b1.max_size);
    CHECK(b2.type == b1.type);
    CHECK(config["Solver"]["BoundaryMode"]["Type"].get<std::string>() != "Default");

    // Coverage gate. Attributes is opt-in (used to extract a 2D submesh from a 3D
    // mesh); leaving it absent means "use the parent mesh as-is". Target is resolved
    // from the mesh/materials at solve time, so omission remains the auto-selection path.
    auto bm_gaps = SchemaCoverageGaps("/properties/Solver/properties/BoundaryMode",
                                      config["Solver"]["BoundaryMode"],
                                      /*skip=*/{"Attributes", "Target"});
    INFO("Solver.BoundaryMode missing keys: " << json(bm_gaps).dump());
    CHECK(bm_gaps.empty());
  }

  SECTION("Round-trip: WavePort defaulted fields are reproducible")
  {
    // Index, Attributes are required at parse; only defaulted fields need verification.
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", {{"WavePort", {{{"Index", 1}, {"Attributes", {2}}}}}}},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    IoData iodata2(config, false);
    REQUIRE(iodata2.boundaries.waveport.count(1) == 1);
    const auto &w1 = iodata1.boundaries.waveport.at(1);
    const auto &w2 = iodata2.boundaries.waveport.at(1);
    CHECK(w2.mode_idx == w1.mode_idx);
    CHECK(w2.d_offset == w1.d_offset);
    CHECK(w2.eigen_solver == w1.eigen_solver);
    CHECK(config["Boundaries"]["WavePort"][0]["SolverType"].get<std::string>() !=
          "Default");
    CHECK(w2.active == w1.active);
    CHECK(w2.ksp_max_its == w1.ksp_max_its);
    CHECK(w2.ksp_tol == w1.ksp_tol);
    // An omitted per-port ComplexCoarseSolve must stay omitted (see coverage gate below).
    CHECK_FALSE(w2.complex_coarse_solve.has_value());
    CHECK_FALSE(config["Boundaries"]["WavePort"][0].contains("ComplexCoarseSolve"));
    CHECK(w2.eig_tol == w1.eig_tol);
    CHECK(w2.max_size == w1.max_size);
    CHECK(w2.verbose == w1.verbose);

    // Coverage gate. VoltagePath is an opt-in coordinate path for line integral
    // postprocessing on the port face; absence means no voltage line integral.
    // PolarityAttributes is an opt-in [high, low] terminal pair for fixing the mode
    // polarity; absence means the internal polarity convention is used. Both are
    // opt-in features with no meaningful default value to emit (mutually exclusive),
    // so they are deliberately not concretized. ComplexCoarseSolve is an opt-in per-port
    // override: an explicit value also takes precedence over Solver.Linear.PCMatReal, so
    // absence (inherit both global settings) has no equivalent explicit value to emit.
    // Target is opt-in: absence means the eigenvalue target from the port materials.
    auto wp_gaps = SchemaCoverageGaps(
        "/properties/Boundaries/properties/WavePort/items",
        config["Boundaries"]["WavePort"][0],
        /*skip=*/{"VoltagePath", "PolarityAttributes", "ComplexCoarseSolve", "Target"});
    INFO("Boundaries.WavePort[] missing keys: " << json(wp_gaps).dump());
    CHECK(wp_gaps.empty());
  }

  SECTION("Round-trip: Material defaulted physical properties are reproducible")
  {
    // Attributes is required at parse; physical properties (mu_r, epsilon_r, tandelta,
    // sigma, lambda_L) all have scalar defaults that must survive concretize → reparse.
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries", json::object()},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.1}}}}}};

    IoData iodata1(config, false);
    config = IoData::ConcretizeDefaults(iodata1, config);

    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    // The concretized JSON must mention every defaulted physical property.
    auto &j_mat = config["Domains"]["Materials"][0];
    CHECK(j_mat.contains("Permeability"));
    CHECK(j_mat.contains("Permittivity"));
    CHECK(j_mat.contains("LossTan"));
    CHECK(j_mat.contains("Conductivity"));
    CHECK(j_mat.contains("LondonDepth"));

    IoData iodata2(config, false);
    REQUIRE(iodata1.domains.materials.size() == 1);
    REQUIRE(iodata2.domains.materials.size() == 1);
    const auto &m1 = iodata1.domains.materials[0];
    const auto &m2 = iodata2.domains.materials[0];
    for (int k = 0; k < 3; ++k)
    {
      CHECK(m2.mu_r.s[k] == m1.mu_r.s[k]);
      CHECK(m2.epsilon_r.s[k] == m1.epsilon_r.s[k]);
      CHECK(m2.tandelta.s[k] == m1.tandelta.s[k]);
      CHECK(m2.sigma.s[k] == m1.sigma.s[k]);
    }
    CHECK(m2.lambda_L == m1.lambda_L);

    // Coverage gate. MaterialAxes is opt-in: omission means "diagonal in standard
    // basis". Concretize does not synthesize one.
    auto mat_gaps = SchemaCoverageGaps("/properties/Domains/properties/Materials/items",
                                       config["Domains"]["Materials"][0],
                                       /*skip=*/{"MaterialAxes"});
    INFO("Domains.Materials[] missing keys: " << json(mat_gaps).dump());
    CHECK(mat_gaps.empty());
  }

  SECTION("Static PML ReferenceFrequency defaults to the lowest driven frequency")
  {
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains",
         {{"Materials", {{{"Attributes", {1, 2}}}}},
          {"PML", json::array({json{{"Attributes", {2}}}})}}},
        {"Boundaries", json::object()},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}}}}};

    IoData iodata1(config, false);
    REQUIRE(iodata1.domains.pml.size() == 1);
    CHECK(iodata1.domains.pml[0].reference_frequency == 1.0);

    config = IoData::ConcretizeDefaults(iodata1, config);
    std::string err = ValidateConfig(config);
    INFO("schema validation error: " << err);
    CHECK(err.empty());

    auto &j_pml = config["Domains"]["PML"][0];
    CHECK(j_pml["ReferenceFrequency"].get<double>() == 1.0);
    CHECK(j_pml["FrequencyDependent"].get<bool>() == false);
    CHECK(j_pml["AllowRefinement"].get<bool>() == false);
    CHECK(j_pml["SigmaMax"] == "Auto");

    IoData iodata2(config, false);
    REQUIRE(iodata2.domains.pml.size() == 1);
    CHECK(iodata2.domains.pml[0].reference_frequency ==
          iodata1.domains.pml[0].reference_frequency);

    auto pml_gaps =
        SchemaCoverageGaps("/$defs/PML", j_pml,
                           /*skip=*/{"Direction", "Thickness", "ReflectionTarget"});
    INFO("Domains.PML missing keys: " << json(pml_gaps).dump());
    CHECK(pml_gaps.empty());
  }

  SECTION("Static PML ReferenceFrequency defaults to eigenmode target")
  {
    json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                   {"Model", {{"Mesh", "test.msh"}}},
                   {"Domains",
                    {{"Materials", {{{"Attributes", {1, 2}}}}},
                     {"PML", json::array({json{{"Attributes", {2}}}})}}},
                   {"Boundaries", json::object()},
                   {"Solver", {{"Eigenmode", {{"Target", 4.2}}}}}};

    IoData iodata(config, false);
    REQUIRE(iodata.domains.pml.size() == 1);
    CHECK(iodata.domains.pml[0].reference_frequency == 4.2);

    config = IoData::ConcretizeDefaults(iodata, config);
    CHECK(config["Domains"]["PML"][0]["ReferenceFrequency"].get<double>() == 4.2);
  }

  SECTION("Static PML ReferenceFrequency zero is invalid")
  {
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains",
         {{"Materials", {{{"Attributes", {1, 2}}}}},
          {"PML", json::array({json{{"Attributes", {2}}, {"ReferenceFrequency", 0.0}}})}}},
        {"Boundaries", json::object()},
        {"Solver", {{"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 3.0}, {"FreqStep", 1.0}}}}}};

    CHECK_THROWS(IoData(config, false));
  }
}

TEST_CASE("Linear solver ColumnOrdering ParMETIS", "[config][Serial]")
{
  json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                 {"Model", {{"Mesh", "test.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", json::object()},
                 {"Solver", {{"Linear", {{"ColumnOrdering", "ParMETIS"}}}}}};
  IoData iodata(config, false);
#if defined(PALACE_WITH_PARMETIS)
  CHECK(iodata.solver.linear.sym_factorization == SymbolicFactorization::PARMETIS);
#else
  CHECK(iodata.solver.linear.sym_factorization == SymbolicFactorization::METIS);
#endif
}

#if defined(MFEM_USE_CUDSS)
TEST_CASE("Linear solver Type cuDSS parses when built with cuDSS", "[config][Serial]")
{
  // With cuDSS support built in, Solver.Linear.Type = "cuDSS" must parse to the
  // CUDSS enum and not trip the "not built with cuDSS" configuration guard.
  json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                 {"Model", {{"Mesh", "test.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", json::object()},
                 {"Solver", {{"Linear", {{"Type", "cuDSS"}}}}}};
  IoData iodata(config, false);
  CHECK(iodata.solver.linear.type == LinearSolver::CUDSS);
}
#endif
