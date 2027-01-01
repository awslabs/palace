// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>
#include <unistd.h>
#include <fmt/format.h>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "embedded_schema.hpp"
#include "linalg/ksp.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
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
  // The metal sheets: not the lumped port (9) or the surface current source (10).
  CHECK(data.GetMetalSheetAttributes() == std::vector<int>{1, 4, 5, 6, 7, 8});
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
  CHECK(sc_data.GetMetalSheetAttributes() == std::vector<int>{1, 12, 13});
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

TEST_CASE("Config metal sheet attributes are the one list of metal sheets",
          "[config][Serial]")
{
  // Review r2198 m-4: BoundaryData::GetMetalSheetAttributes is the one list of the
  // boundaries which model a metal sheet (the SA vacuum-sheet warning reads it), and
  // GetSheetAttributes is that list with the lumped ports and surface current sources. One
  // boundary of every kind (the parse accepts Terminal with PrescribedPotential; only the
  // validation refuses the pair).
  json boundaries = {
      {"PEC", {{"Attributes", {1}}}},
      {"PMC", {{"Attributes", {2}}}},
      {"Terminal", {{{"Index", 1}, {"Attributes", {3}}}}},
      {"PrescribedPotential",
       {{{"Index", 2},
         {"Attributes", {4}},
         {"DataFile", "trace.csv"},
         {"TerminalAttributes", {5}}}}},
      {"Impedance", {{{"Attributes", {6}}, {"Ls", 1.0e-12}, {"Crack", true}}}},
      {"RationalImpedance",
       {{{"Attributes", {7}}, {"Numerator", {1.0}}, {"Denominator", {1.0}}}}},
      {"Conductivity", {{{"Attributes", {8}}, {"Conductivity", 1.0e7}}}},
      {"Superconductor", {{{"Attributes", {9}}, {"KineticInductance", 1.0e-12}}}},
      {"FluxLoop",
       {{{"Index", 3},
         {"FilmAttributes", {10}},
         {"HoleAttributes", {11}},
         {"FluxAmounts", {1.0}}}}},
      {"LumpedPort",
       {{{"Index", 4}, {"Attributes", {12}}, {"R", 50.0}, {"Direction", "+X"}}}},
      {"SurfaceCurrent", {{{"Index", 5}, {"Attributes", {13}}, {"Direction", "+X"}}}},
      {"Absorbing", {{"Attributes", {14}}}}};
  config::BoundaryData data(boundaries);
  const auto metal = data.GetMetalSheetAttributes();
  CHECK(metal == std::vector<int>{1, 3, 4, 5, 6, 7, 8, 9, 10});
  auto sheets = metal;
  sheets.insert(sheets.end(), {12, 13});
  CHECK(data.GetSheetAttributes() == sheets);

  // Without lumped ports and surface current sources the two lists are equal.
  boundaries.erase("LumpedPort");
  boundaries.erase("SurfaceCurrent");
  config::BoundaryData metal_data(boundaries);
  CHECK(metal_data.GetMetalSheetAttributes() == metal);
  CHECK(metal_data.GetSheetAttributes() == metal);
}

TEST_CASE("Config Terminal and PrescribedPotential are exclusive",
          "[config][prescribedpotential][Serial]")
{
  // A configuration may not specify both Terminal and PrescribedPotential boundaries (the
  // electrostatic terminal excitations and the coupon's prescribed-potential basis): the
  // boundary validation refuses the pair, so IoData does; either one alone passes it.
  json boundaries = {{"Ground", {{"Attributes", {1}}}},
                     {"Terminal", {{{"Index", 1}, {"Attributes", {2}}}}},
                     {"PrescribedPotential",
                      {{{"Index", 2}, {"Attributes", {3}}, {"DataFile", "trace.csv"}}}}};
  const auto error = config::Validate(config::BoundaryData(boundaries));
  REQUIRE(error.has_value());
  CHECK_THAT(*error, Catch::Matchers::ContainsSubstring(
                         "\"Terminal\" and \"PrescribedPotential\" cannot both be "
                         "specified"));
  for (const auto *key : {"Terminal", "PrescribedPotential"})
  {
    INFO("without " << key);
    auto single = boundaries;
    single.erase(key);
    CHECK_FALSE(config::Validate(config::BoundaryData(single)).has_value());
  }
  json config = {{"Problem", {{"Type", "Electrostatic"}}},
                 {"Model", {{"Mesh", "mesh.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", boundaries}};
  CHECK_THROWS_WITH(IoData(config, false),
                    Catch::Matchers::ContainsSubstring(
                        "\"Terminal\" and \"PrescribedPotential\" cannot both be "
                        "specified"));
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

  SECTION("PrescribedPotential duplicate index and terminal mixing fail validation")
  {
    json boundaries = {
        {"LumpedPort",
         {{{"Attributes", {5}}, {"Index", 1}, {"R", 50}, {"Direction", "+Y"}}}},
        {"PrescribedPotential",
         {{{"Attributes", {6}}, {"Index", 1}, {"DataFile", "trace.csv"}}}}};
    config::BoundaryData boundary_data(boundaries);
    CHECK(config::Validate(boundary_data).has_value());

    boundaries.erase("LumpedPort");
    boundaries["Terminal"] = {{{"Attributes", {7}}, {"Index", 2}}};
    boundary_data = config::BoundaryData(boundaries);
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

TEST_CASE("Config LumpedPort Length override", "[config][Serial]")
{
  // Decision 929: the optional "Length" geometry override of a ragged planar element (mesh
  // units, along the element's Direction): parsed on the single-element and the Elements
  // forms, 0 (absent) by default, refused when not positive or on a coaxial element.
  json without = {
      {"LumpedPort",
       {{{"Attributes", {5}}, {"Index", 1}, {"R", 50.0}, {"Direction", "+Y"}}}}};
  config::BoundaryData data_without(without);
  CHECK(data_without.lumpedport.at(1).elements.size() == 1);
  CHECK(data_without.lumpedport.at(1).elements[0].length == 0.0);

  json with = {{"LumpedPort",
                {{{"Attributes", {5}},
                  {"Index", 1},
                  {"R", 50.0},
                  {"Direction", "+Y"},
                  {"Length", 0.745}},
                 {{"Index", 2},
                  {"L", 1.0e-9},
                  {"Elements",
                   {{{"Attributes", {27}}, {"Direction", "+X"}, {"Length", 0.5}},
                    {{"Attributes", {38}}, {"Direction", "-X"}}}}}}}};
  config::BoundaryData data_with(with);
  CHECK(data_with.lumpedport.at(1).elements[0].length == 0.745);
  CHECK(data_with.lumpedport.at(1).R == 50.0);
  REQUIRE(data_with.lumpedport.at(2).elements.size() == 2);
  CHECK(data_with.lumpedport.at(2).elements[0].length == 0.5);
  CHECK(data_with.lumpedport.at(2).elements[1].length == 0.0);
  CHECK(data_with.lumpedport.at(2).L == 1.0e-9);

  json zero = without;
  zero["LumpedPort"][0]["Length"] = 0.0;
  CHECK_THROWS_WITH(config::BoundaryData(zero),
                    Catch::Matchers::ContainsSubstring("\"Length\" must be positive"));
  json negative = without;
  negative["LumpedPort"][0]["Length"] = -1.0;
  CHECK_THROWS_WITH(config::BoundaryData(negative),
                    Catch::Matchers::ContainsSubstring("\"Length\" must be positive"));
  json coaxial = without;
  coaxial["LumpedPort"][0]["Direction"] = "+R";
  coaxial["LumpedPort"][0]["Length"] = 0.745;
  CHECK_THROWS_WITH(config::BoundaryData(coaxial),
                    Catch::Matchers::ContainsSubstring("Cartesian (uniform) element only"));
}

TEST_CASE("Config interface dielectric flux recovery", "[config][Serial]")
{
  json dielectric = {{"Attributes", {1}},
                     {"Thickness", 2.0e-3},
                     {"Permittivity", 4.0},
                     {"FluxRecovery", true}};
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));

  dielectric["Type"] = "SA";
  CHECK_NOTHROW(config::InterfaceDielectricData(dielectric));
}

TEST_CASE(
    "Config refuses a frequency-dependent permittivity with the surface-response keys",
    "[config][Serial]")
{
  // Decision 2383, ruling Q1 and the plan check's MAJOR-4: the correction and the interface
  // postprocessing keys of the surface-response product integrate Re{eps} of a static
  // library and recover D with the static permittivity, so a frequency-dependent
  // "Permittivity" is refused with each of them, for Maxwell (driven and eigenmode) and
  // electrostatic problems, with a message naming the key; without them the material is
  // accepted as upstream's.
  const auto type = GENERATE("Driven", "Eigenmode", "Electrostatic");
  CAPTURE(type);
  const json drude = {
      {"HighFrequencyLimit", 2.08},
      {"Terms",
       {{{"Type", "Drude"}, {"PlasmaFrequency", 1.0}, {"CollisionFrequency", 0.1}}}}};
  auto MakeConfig = [&](const json &dielectric_keys)
  {
    json entry = {{"Index", 1},
                  {"Attributes", {7}},
                  {"Type", "MA"},
                  {"Thickness", 1.0e-9},
                  {"Permittivity", 4.0}};
    entry.update(dielectric_keys);
    return json{
        {"Problem", {{"Type", type}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}, {"Permittivity", drude}}}}}},
        {"Boundaries", {{"Postprocessing", {{"Dielectric", {entry}}}}}},
        {"Solver",
         {{"Driven",
           {{"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 1.0}, {"FreqStep", 1.0}}}}}},
          {"Eigenmode", {{"Target", 1.0}}}}}};
  };
  auto CheckRefused = [](const json &config, const std::string &key)
  {
    CAPTURE(key);
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring(
                          "\"" + key +
                          "\" supports frequency-independent "
                          "permittivities only in this version: material 1"));
  };

  // Without the keys: accepted (upstream's behaviour).
  CHECK_NOTHROW(IoData(MakeConfig(json::object()), false));

  // FluxRecovery with a Drude material (the plan check's named case), then every other key.
  CheckRefused(MakeConfig({{"FluxRecovery", true}}), "Dielectric[1].FluxRecovery");
  CheckRefused(MakeConfig({{"EdgeAttributes", {5}}, {"EdgeDistances", {1.0e-6}}}),
               "Dielectric[1].EdgeDistances");
  CheckRefused(MakeConfig({{"EdgeAttributes", {5}},
                           {"EdgeDistances", {1.0e-6}},
                           {"EdgeFrameNormal", {0.0, 0.0, 1.0}},
                           {"LocalizeEdgeEnergy", true},
                           {"SaveLocalEdgeEnergy", true}}),
               "Dielectric[1].LocalizeEdgeEnergy");
  CheckRefused(MakeConfig({{"OwnershipDataFile", "ownership.json"},
                           {"OwnershipGroup", 0},
                           {"OwnershipSlot", 0},
                           {"OwnershipQuadratureOrder", 4}}),
               "Dielectric[1].Ownership");
  CheckRefused(
      MakeConfig({{"Region", {{"BoxMin", {0.0, 0.0, 0.0}}, {"BoxMax", {1.0, 1.0, 1.0}}}}}),
      "Dielectric[1].Region");

  // The correction itself, on its own path.
  const json correction = {{"Library", "fabrication-process.json"},
                           {"TargetInterfaces", {1}},
                           {"UnmatchedPolicy", "Error"}};
  auto config = MakeConfig(json::object());
  if (std::string(type) != "Electrostatic")
  {
    config["Solver"]["SurfaceResponseCorrection"] = correction;
    CheckRefused(config, "SurfaceResponseCorrection");
  }
  else
  {
    config["Solver"]["Electrostatic"] = {{"ResponseCorrection", correction}};
    CheckRefused(config, "Electrostatic.ResponseCorrection");
  }
}

TEST_CASE("Config refuses a PML with the surface-response keys", "[config][Serial]")
{
  // Decision 2433, ruling Q1: the correction and its interface postprocessing are not
  // validated with PML regions (#1048), so a PML of either form (meshed in Domains,
  // extruded in Boundaries) is refused with each key of the product, naming the PML and
  // the key, as the frequency-dependent permittivity is; without them the PML runs as
  // upstream's.
  // The extruded form is Palace's for driven and eigenmode simulations only.
  const auto [type, extruded] =
      GENERATE(table<std::string, bool>({{"Driven", false},
                                         {"Driven", true},
                                         {"Eigenmode", false},
                                         {"Eigenmode", true},
                                         {"Electrostatic", false}}));
  CAPTURE(type, extruded);
  auto MakeConfig = [&](const json &dielectric_keys)
  {
    json entry = {{"Index", 1},
                  {"Attributes", {7}},
                  {"Type", "MA"},
                  {"Thickness", 1.0e-9},
                  {"Permittivity", 4.0}};
    entry.update(dielectric_keys);
    json config = {
        {"Problem", {{"Type", type}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
        {"Boundaries", {{"Postprocessing", {{"Dielectric", {entry}}}}}},
        {"Solver",
         {{"Driven",
           {{"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 1.0}, {"FreqStep", 1.0}}}}}},
          {"Eigenmode", {{"Target", 1.0}}}}}};
    if (extruded)
    {
      config["Boundaries"]["PML"] = {
          {{"Attributes", {4}}, {"Thickness", 1.0}, {"Layers", 2}}};
    }
    else
    {
      config["Domains"]["PML"] = json::array({json{{"Attributes", {2}}}});
    }
    return config;
  };
  const std::string pml_leaf = extruded ? "Boundaries.PML[0]" : "Domains.PML[0]";
  auto CheckRefused = [&](const json &config, const std::string &key)
  {
    CAPTURE(key);
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring(
                          "\"" + key + "\" is not validated with PML regions") &&
                          Catch::Matchers::ContainsSubstring("\"" + pml_leaf + "\""));
  };

  // A PML and none of the keys: accepted (upstream's behaviour).
  CHECK_NOTHROW(IoData(MakeConfig(json::object()), false));

  // One edge key of an interface entry, then the correction itself.
  CheckRefused(MakeConfig({{"EdgeAttributes", {5}}, {"EdgeDistances", {1.0e-6}}}),
               "Dielectric[1].EdgeDistances");
  const json correction = {{"Library", "fabrication-process.json"},
                           {"TargetInterfaces", {1}},
                           {"UnmatchedPolicy", "Error"}};
  auto config = MakeConfig(json::object());
  if (type != "Electrostatic")
  {
    config["Solver"]["SurfaceResponseCorrection"] = correction;
    CheckRefused(config, "SurfaceResponseCorrection");
  }
  else
  {
    config["Solver"]["Electrostatic"] = {{"ResponseCorrection", correction}};
    CheckRefused(config, "Electrostatic.ResponseCorrection");
  }
}

TEST_CASE("Config refuses a plane wave with the surface-response keys", "[config][Serial]")
{
  // Ruling SY10-R2: with a plane-wave excitation (#1212) the recovered flux and the
  // corrected fields of the product would be those of the scattered field, not of the total
  // field, so a plane wave is refused with each key of the product, naming the plane wave
  // and the key, as a PML is; without them the plane wave runs as upstream's (the
  // electrostatic solver ignores it with a warning, the eigenmode solver refuses it later).
  const auto type = GENERATE(std::string("Driven"), std::string("Eigenmode"),
                             std::string("Electrostatic"));
  CAPTURE(type);
  auto MakeConfig = [&](const json &dielectric_keys)
  {
    json entry = {{"Index", 1},
                  {"Attributes", {7}},
                  {"Type", "MA"},
                  {"Thickness", 1.0e-9},
                  {"Permittivity", 4.0}};
    entry.update(dielectric_keys);
    json plane_wave = {{"Index", 1},
                       {"Attributes", {2}},
                       {"Direction", "+Z"},
                       {"Polarization", "+X"},
                       {"Excitation", 1}};
    return json{
        {"Problem", {{"Type", type}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains",
         {{"Materials", {{{"Attributes", {1, 2}}}}}, {"PlaneWave", {plane_wave}}}},
        {"Boundaries", {{"Postprocessing", {{"Dielectric", {entry}}}}}},
        {"Solver",
         {{"Driven",
           {{"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 1.0}, {"FreqStep", 1.0}}}}}},
          {"Eigenmode", {{"Target", 1.0}}}}}};
  };
  auto CheckRefused = [&](const json &config, const std::string &key)
  {
    CAPTURE(key);
    CHECK_THROWS_WITH(IoData(config, false),
                      Catch::Matchers::ContainsSubstring(
                          "\"" + key + "\" is not validated with plane-wave excitations") &&
                          Catch::Matchers::ContainsSubstring("\"Domains.PlaneWave[0]\""));
  };

  // A plane wave and none of the keys: accepted (upstream's behaviour).
  CHECK_NOTHROW(IoData(MakeConfig(json::object()), false));

  // One edge key of an interface entry, then the correction itself.
  CheckRefused(MakeConfig({{"EdgeAttributes", {5}}, {"EdgeDistances", {1.0e-6}}}),
               "Dielectric[1].EdgeDistances");
  const json correction = {{"Library", "fabrication-process.json"},
                           {"TargetInterfaces", {1}},
                           {"UnmatchedPolicy", "Error"}};
  auto config = MakeConfig(json::object());
  if (type != "Electrostatic")
  {
    config["Solver"]["SurfaceResponseCorrection"] = correction;
    CheckRefused(config, "SurfaceResponseCorrection");
  }
  else
  {
    config["Solver"]["Electrostatic"] = {{"ResponseCorrection", correction}};
    CheckRefused(config, "Electrostatic.ResponseCorrection");
  }
}

TEST_CASE(
    "Config refuses SynthesisAnchor with a self-consistent surface-response correction",
    "[config][Serial]")
{
  // The anchor modes of adaptive circuit synthesis (#1157) go to the raw reduced model
  // only: a self-consistent correction (its corrected reduced model) with an anchor is
  // refused at load, naming the port and the key; the same keys without the correction,
  // or with the post-processing-only correction (the product path), load.
  auto MakeConfig = [](const json &correction)
  {
    json entry = {{"Index", 1},
                  {"Attributes", {7}},
                  {"Type", "MA"},
                  {"Thickness", 1.0e-9},
                  {"Permittivity", 4.0}};
    json port = {{"Index", 1},
                 {"Attributes", {3}},
                 {"R", 50.0},
                 {"L", 1.0e-9},
                 {"Direction", "+X"},
                 {"Excitation", true},
                 {"SynthesisAnchor", true}};
    json config = {
        {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1, 2}}}}}}},
        {"Boundaries",
         {{"LumpedPort", {port}}, {"Postprocessing", {{"Dielectric", {entry}}}}}},
        {"Solver",
         {{"Driven",
           {{"Samples", {{{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}}}},
            {"AdaptiveTol", 1.0e-3},
            {"AdaptiveCircuitSynthesis", true}}}}}};
    if (!correction.is_null())
    {
      config["Solver"]["SurfaceResponseCorrection"] = correction;
    }
    return config;
  };
  auto Correction = [](const std::string &mode)
  {
    json correction = {{"Library", "fabrication-process.json"},
                       {"TargetInterfaces", {1}},
                       {"UnmatchedPolicy", "Error"},
                       {"CorrectionMode", mode}};
    if (mode != "PostprocessOnly")
    {
      correction["Developer"] = true;  // The self-consistent path is parked.
    }
    return correction;
  };

  // The same keys without a correction, and with the post-processing-only correction.
  CHECK_NOTHROW(IoData(MakeConfig(json()), false));
  CHECK_NOTHROW(IoData(MakeConfig(Correction("PostprocessOnly")), false));

  // A self-consistent correction (alone or with the post-processing) and an anchor.
  for (const std::string mode : {"SelfConsistent", "Both"})
  {
    CAPTURE(mode);
    CHECK_THROWS_WITH(
        IoData(MakeConfig(Correction(mode)), false),
        Catch::Matchers::ContainsSubstring("\"SynthesisAnchor\" of lumped port 1 is not "
                                           "supported with a self-consistent "
                                           "\"SurfaceResponseCorrection\""));
    // Without the anchor, the self-consistent correction loads.
    auto config = MakeConfig(Correction(mode));
    config["Boundaries"]["LumpedPort"][0]["SynthesisAnchor"] = false;
    CHECK_NOTHROW(IoData(config, false));
  }
}

TEST_CASE("Config refuses a self-consistent eigenmode correction with the divergence-free "
          "projection",
          "[config][Serial]")
{
  // The corrected eigenmode solve has no divergence-free projection of its own: a
  // self-consistent correction of an eigenmode problem loads only with "DivFreeMaxIts" 0.
  // A loss tangent (a complex mass, which the projection takes) is inside the same refusal.
  auto MakeConfig = [](const std::string &mode, const json &linear, double tan_delta)
  {
    json entry = {{"Index", 1},
                  {"Attributes", {7}},
                  {"Type", "MA"},
                  {"Thickness", 1.0e-9},
                  {"Permittivity", 4.0}};
    json correction = {{"Library", "fabrication-process.json"},
                       {"TargetInterfaces", {1}},
                       {"CorrectionMode", mode}};
    if (mode != "PostprocessOnly")
    {
      correction["Developer"] = true;  // The self-consistent path is parked.
    }
    json material = {{"Attributes", {1, 2}}, {"LossTan", tan_delta}};
    json config = {
        {"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {material}}}},
        {"Boundaries", {{"Postprocessing", {{"Dielectric", {entry}}}}}},
        {"Solver",
         {{"Eigenmode", {{"Target", 1.0}}}, {"SurfaceResponseCorrection", correction}}}};
    if (!linear.is_null())
    {
      config["Solver"]["Linear"] = linear;
    }
    return config;
  };
  const auto refused = Catch::Matchers::ContainsSubstring(
      "of an eigenmode problem has no divergence-free projection of its own");
  for (const std::string mode : {"SelfConsistent", "Both"})
  {
    for (const double tan_delta : {0.0, 1.0e-6})  // a real and a complex mass
    {
      CAPTURE(mode, tan_delta);
      CHECK_THROWS_WITH(IoData(MakeConfig(mode, json(), tan_delta), false), refused);
      CHECK_THROWS_WITH(IoData(MakeConfig(mode, {{"DivFreeMaxIts", 10}}, tan_delta), false),
                        refused);
      CHECK_NOTHROW(IoData(MakeConfig(mode, {{"DivFreeMaxIts", 0}}, tan_delta), false));
    }
  }
  // The post-processing-only correction (the product path) keeps the projection.
  CHECK_NOTHROW(IoData(MakeConfig("PostprocessOnly", json(), 1.0e-6), false));
}

TEST_CASE("Config electrostatic response matrix", "[config][Serial]")
{
  json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                 {"Model", {{"Mesh", "test.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", json::object()},
                 {"Solver", {{"Electrostatic", {{"ResponseMatrix", true}}}}}};
  CHECK_THROWS(IoData(config, false));

  config["Boundaries"]["PrescribedPotential"] = {
      {{"Index", 1}, {"Attributes", {1}}, {"DataFile", "basis.csv"}}};
  CHECK_THROWS(IoData(config, false));

  config["Boundaries"]["Postprocessing"]["Dielectric"] = {
      {{"Index", 1},
       {"Attributes", {2}},
       {"Thickness", 2.0e-3},
       {"Permittivity", 4.0},
       {"EdgeAttributes", {1}},
       {"EdgeDistances", {0.2}},
       {"LocalizeEdgeEnergy", true},
       {"EdgeFrameNormal", {0.0, 1.0, 0.0}}}};
  CHECK_NOTHROW(IoData(config, false));

  config["Solver"]["Electrostatic"]["ResponseMatrix"] = false;
  config["Solver"]["Electrostatic"]["AggregateResponseMatrix"] = true;
  CHECK_THROWS(IoData(config, false));
  config["Solver"]["Electrostatic"]["ResponseMatrix"] = true;

  config["Boundaries"]["PrescribedPotential"][0]["TerminalAttributes"] = {3};
  const IoData conductor_basis(config, false);
  CHECK(conductor_basis.boundaries.prescribed_potential.at(1).terminal_attributes ==
        std::vector<int>{3});

  config["Boundaries"]["PrescribedPotential"][0]["TerminalAttributes"] = {1};
  CHECK_THROWS(IoData(config, false));
}

// Decision 352 follow-up (2): the optional quadrature-level Region of an interface
// dielectric entry (a box and / or translational cells of segments), its defaults and its
// refused inputs; the resolved configuration records the default normal.
TEST_CASE("Config interface dielectric region", "[config][Serial]")
{
  json dielectric = {{"Attributes", {1}},
                     {"Type", "MS"},
                     {"Thickness", 2.0e-3},
                     {"Permittivity", 11.45},
                     {"Region",
                      {{"Segments", {{0.0, 0.0, 0.0, 10.0, 0.0, 0.0}}},
                       {"Distance", 5.0},
                       {"BoxMin", {-1.0, -1.0, -0.5}},
                       {"BoxMax", {11.0, 1.0, 0.5}}}}};
  CHECK_FALSE(config::InterfaceDielectricData(
                  json{{"Attributes", {1}}, {"Thickness", 2.0e-3}, {"Permittivity", 4.0}})
                  .region);
  const config::InterfaceDielectricData data(dielectric);
  REQUIRE(data.region);
  REQUIRE(data.region->box_min);
  CHECK(*data.region->box_min == std::array<double, 3>{-1.0, -1.0, -0.5});
  CHECK(*data.region->box_max == std::array<double, 3>{11.0, 1.0, 0.5});
  REQUIRE(data.region->segments.size() == 1);
  CHECK(data.region->segments[0] == std::array<double, 6>{0.0, 0.0, 0.0, 10.0, 0.0, 0.0});
  CHECK(data.region->distance == 5.0);
  CHECK(data.region->normal == std::array<double, 3>{0.0, 0.0, 1.0});

  // A box alone, segments alone, a custom normal.
  {
    auto box_only = dielectric;
    box_only["Region"].erase("Segments");
    box_only["Region"].erase("Distance");
    const config::InterfaceDielectricData parsed(box_only);
    REQUIRE(parsed.region);
    CHECK(parsed.region->segments.empty());
    CHECK(parsed.region->box_min);
    auto segments_only = dielectric;
    segments_only["Region"].erase("BoxMin");
    segments_only["Region"].erase("BoxMax");
    segments_only["Region"]["Normal"] = {1.0, 0.0, 0.0};
    const config::InterfaceDielectricData cells(segments_only);
    REQUIRE(cells.region);
    CHECK_FALSE(cells.region->box_min);
    CHECK(cells.region->normal == std::array<double, 3>{1.0, 0.0, 0.0});
  }
  // Refused: an empty region, one box bound, segments without a distance (and the
  // converse), a non-positive distance, unordered box bounds, a zero-length segment, a
  // zero normal.
  for (const auto &[reason, mutate] :
       std::vector<std::pair<const char *, std::function<void(json &)>>>{
           {"empty", [](json &r) { r = json::object(); }},
           {"one bound", [](json &r) { r.erase("BoxMax"); }},
           {"no distance", [](json &r) { r.erase("Distance"); }},
           {"distance alone",
            [](json &r)
            {
              r.erase("Segments");
              r.erase("BoxMin");
              r.erase("BoxMax");
            }},
           {"zero distance", [](json &r) { r["Distance"] = 0.0; }},
           {"unordered box", [](json &r) { r["BoxMin"] = {12.0, -1.0, -0.5}; }},
           {"zero segment",
            [](json &r) { r["Segments"] = {{1.0, 1.0, 0.0, 1.0, 1.0, 0.0}}; }},
           {"zero normal", [](json &r) { r["Normal"] = {0.0, 0.0, 0.0}; }}})
  {
    INFO(reason);
    auto refused = dielectric;
    mutate(refused["Region"]);
    CHECK_THROWS(config::InterfaceDielectricData(refused));
  }

  // The parsed region keeps the configured (mesh-unit) values (the scaling with the mesh
  // is config::Nondimensionalize's); the resolved configuration records the default normal.
  dielectric["Index"] = 1;
  json input = {{"Problem", {{"Type", "Electrostatic"}}},
                {"Model", {{"Mesh", "unused.msh"}}},
                {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                {"Boundaries",
                 {{"Ground", {{"Attributes", {2}}}},
                  {"Terminal", {{{"Index", 1}, {"Attributes", {1}}}}},
                  {"Postprocessing", {{"Dielectric", {dielectric}}}}}},
                {"Solver", {{"Electrostatic", {{"Save", 0}}}}}};
  IoData parsed(input, false);
  const auto &region = parsed.boundaries.postpro.dielectric.at(1).region;
  REQUIRE(region);
  CHECK(region->distance == 5.0);
  CHECK(region->segments[0][3] == 10.0);
  CHECK((*region->box_max)[0] == 11.0);
  CHECK(region->normal == std::array<double, 3>{0.0, 0.0, 1.0});
  const auto concrete = IoData::ConcretizeDefaults(parsed, input);
  const auto &entry = concrete["Boundaries"]["Postprocessing"]["Dielectric"][0];
  CHECK(entry.at("Region").at("Normal") == json({0.0, 0.0, 1.0}));
  CHECK(entry.at("Region").at("Distance") == 5.0);
}

TEST_CASE("Config electrostatic response correction", "[config][Serial]")
{
  // The hand-placed form (models and patches instead of the library) is a parked
  // alternative (CUT-PLAN step 5b): refused by name without the developer switch.
  const json correction = {{"Developer", true},
                           {"FabricatedMatrix", "fabricated.csv"},
                           {"ThinMatrix", "thin.csv"},
                           {"BasisPoints", "points.csv"},
                           {"Edges",
                            {{{"Origin", {1.0, 2.0, 0.0}},
                              {"AxisU", {1.0, 0.0, 0.0}},
                              {"AxisV", {0.0, 1.0, 0.0}}}}}};
  {
    auto without_switch = correction;
    without_switch.erase("Developer");
    CHECK_THROWS_WITH(
        config::ElectrostaticSolverData(json{{"ResponseCorrection", without_switch}}),
        Catch::Matchers::ContainsSubstring(
            "without \"Library\" (the hand-placed models and "
            "patches) is a parked developer option"));
  }
  const config::ElectrostaticSolverData electrostatic(
      json{{"ResponseCorrection", correction}});
  REQUIRE(electrostatic.response_correction);
  using CorrectionMode =
      config::ElectrostaticSolverData::ResponseCorrectionData::CorrectionMode;
  using DomainCorrection = config::ElectrostaticSolverData::ResponseCorrectionData::
      TranslationalDomainCorrection;
  // The v1 default path: post-processing only, also with the developer switch.
  CHECK(electrostatic.response_correction->correction_mode ==
        CorrectionMode::POSTPROCESS_ONLY);
  CHECK(electrostatic.response_correction->developer);
  CHECK(
      electrostatic.response_correction->developer_options ==
      std::vector<std::string>{"without \"Library\" (the hand-placed models and patches)"});
  CHECK(electrostatic.response_correction->translational_domain_correction ==
        DomainCorrection::FIXED_TRACE);
  CHECK(electrostatic.response_correction->IncludesPostprocessing());
  CHECK_FALSE(electrostatic.response_correction->IncludesSelfConsistent());
  CHECK(electrostatic.response_correction->solve_tol == 1.0e-6);
  REQUIRE(electrostatic.response_correction->models.size() == 1);
  CHECK(electrostatic.response_correction->models[0].idx == 1);
  CHECK(electrostatic.response_correction->models[0].fabricated_matrix == "fabricated.csv");
  CHECK(electrostatic.response_correction->models[0].thin_matrix == "thin.csv");
  CHECK(electrostatic.response_correction->models[0].basis_points == "points.csv");
  REQUIRE(electrostatic.response_correction->patches.size() == 1);
  CHECK(electrostatic.response_correction->patches[0].model == 1);
  CHECK(electrostatic.response_correction->patches[0].origin ==
        std::array<double, 3>{1.0, 2.0, 0.0});

  json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                 {"Model", {{"Mesh", "test.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", json::object()},
                 {"Solver", {{"Electrostatic", {{"ResponseCorrection", correction}}}}}};
  const IoData iodata(config, false);

  // Concretization must also work when the raw JSON does not already contain the nested
  // correction object, as happens for programmatically assembled configurations.
  json sparse = config;
  sparse["Solver"]["Electrostatic"].erase("ResponseCorrection");
  sparse = IoData::ConcretizeDefaults(iodata, sparse);
  auto concretized_correction = correction;
  concretized_correction["CorrectionMode"] = "PostprocessOnly";
  concretized_correction["SolveTol"] = 1.0e-6;
  concretized_correction["TranslationalDomainCorrection"] = "FixedTrace";
  concretized_correction["TraceCoupling"] = "Collocated";
  concretized_correction["MortarOversampling"] = 2;
  concretized_correction["PatchEnergy"] = false;
  CHECK(sparse["Solver"]["Electrostatic"]["ResponseCorrection"] == concretized_correction);

  config["Problem"]["Type"] = "Magnetostatic";
  CHECK_THROWS(IoData(config, false));

  const json multi_model = {
      {"Developer", true},
      {"Models",
       {{{"Index", 7},
         {"FabricatedMatrix", "fabricated-domain.csv"},
         {"ThinMatrix", "thin-domain.csv"},
         {"FabricatedSurfaceMatrix", "fabricated-surface.csv"},
         {"ThinSurfaceMatrix", "thin-surface.csv"},
         {"BasisPoints", "pair-points.csv"},
         {"TraceMesh",
          {{"Vertices", "trace-vertices.csv"}, {"Triangles", "trace-triangles.csv"}}},
         {"Interfaces", {{{"Target", 4}, {"Coupon", 1}}}}}}},
      {"Patches",
       {{{"Model", 7},
         {"Origin", {3.0, 4.0, 0.0}},
         {"AxisU", {1.0, 0.0, 0.0}},
         {"AxisV", {0.0, 1.0, 0.0}},
         {"Reference", {-1.0, 0.0, 0.0}}}}}};
  const config::ElectrostaticSolverData modern(json{{"ResponseCorrection", multi_model}});
  REQUIRE(modern.response_correction);
  REQUIRE(modern.response_correction->models.size() == 1);
  CHECK(modern.response_correction->models[0].idx == 7);
  REQUIRE(modern.response_correction->models[0].interfaces.size() == 1);
  CHECK(modern.response_correction->models[0].interfaces[0].target == 4);
  CHECK(modern.response_correction->models[0].interfaces[0].coupon == 1);
  CHECK(modern.response_correction->models[0].trace_vertices == "trace-vertices.csv");
  CHECK(modern.response_correction->models[0].trace_triangles == "trace-triangles.csv");
  REQUIRE(modern.response_correction->patches.size() == 1);
  CHECK(modern.response_correction->patches[0].model == 7);
  CHECK(modern.response_correction->patches[0].conductor_references.front() ==
        std::array<double, 3>{-1.0, 0.0, 0.0});

  const json automatic_correction = {{"Library", "fabrication-process.json"},
                                     {"TargetInterfaces", {4, 5, 6}},
                                     {"UnmatchedPolicy", "Error"}};
  const config::ElectrostaticSolverData automatic(
      json{{"ResponseCorrection", automatic_correction}});
  REQUIRE(automatic.response_correction);
  CHECK(automatic.response_correction->IsAutomatic());
  CHECK(automatic.response_correction->library == "fabrication-process.json");
  CHECK(automatic.response_correction->target_interfaces == std::vector<int>{4, 5, 6});
  CHECK(automatic.response_correction->unmatched_policy ==
        config::ElectrostaticSolverData::ResponseCorrectionData::UnmatchedPolicy::ERROR);
  CHECK(automatic.response_correction->solve_tol == 1.0e-6);
  CHECK_FALSE(automatic.response_correction->developer);
  CHECK(automatic.response_correction->developer_options.empty());
  {
    // The magnetic (kinetic) leaves are a parked candidate (CUT-PLAN step 5c): never read
    // without the developer switch, read by default with it; "Magnetic": true,
    // "AllowElectricOnlyFallback": true and the magnetic chain trace's control need the
    // switch; "Magnetic": false and "AllowElectricOnlyFallback": false do not.
    CHECK_FALSE(automatic.response_correction->magnetic_leaves);
    auto developer = automatic_correction;
    developer["Developer"] = true;
    CHECK(config::ElectrostaticSolverData(json{{"ResponseCorrection", developer}})
              .response_correction->magnetic_leaves);
    for (const auto &[key, value, message] :
         std::vector<std::tuple<std::string, json, std::string>>{
             {"Magnetic", true, "\"Magnetic\": true is a parked developer option"},
             {"AllowElectricOnlyFallback", true,
              "\"AllowElectricOnlyFallback\": true is a parked developer option"},
             {"ConductorConsistency",
              {{"RecordOnly", true}, {"ControlStateAnchorSetbackOverR", 0.5}},
              "{\"ControlStateAnchorSetbackOverR\"} is a parked developer option"}})
    {
      INFO(key);
      auto parked = automatic_correction;
      parked[key] = value;
      if (key == "ConductorConsistency")
      {
        parked["CorrectionMode"] = "PostprocessOnly";
      }
      CHECK_THROWS_WITH(
          config::ElectrostaticSolverData(json{{"ResponseCorrection", parked}}),
          Catch::Matchers::ContainsSubstring(message));
      parked["Developer"] = true;
      CHECK_NOTHROW(config::ElectrostaticSolverData(json{{"ResponseCorrection", parked}}));
    }
    for (const char *key : {"Magnetic", "AllowElectricOnlyFallback"})
    {
      auto off = automatic_correction;
      off[key] = false;
      const config::ElectrostaticSolverData data(json{{"ResponseCorrection", off}});
      CHECK_FALSE(data.response_correction->magnetic_leaves);
      CHECK(data.response_correction->developer_options.empty());
    }
  }
  {
    // The gate's falsification control is parked (CUT-PLAN step 5d): refused by name
    // without the developer switch, admitted (with RecordOnly true) with it.
    auto parked = automatic_correction;
    parked["CorrectionMode"] = "PostprocessOnly";
    parked["ConductorConsistency"] = {
        {"RecordOnly", true},
        {"ControlFlipProbePiece", {{{"Model", "m"}, {"Edge", 0}, {"Piece", 2}}}}};
    CHECK_THROWS_WITH(config::ElectrostaticSolverData(json{{"ResponseCorrection", parked}}),
                      Catch::Matchers::ContainsSubstring(
                          "{\"ControlFlipProbePiece\"} is a parked developer option"));
    parked["Developer"] = true;
    CHECK_NOTHROW(config::ElectrostaticSolverData(json{{"ResponseCorrection", parked}}));
  }
  CHECK(automatic.response_correction->correction_mode == CorrectionMode::POSTPROCESS_ONLY);
  {
    // SolveTol configures the self-consistent solve alone: without it the key is not read
    // and is named among the ignored keys; with the (parked) solve it is read.
    auto solve_tol = automatic_correction;
    solve_tol["SolveTol"] = 1.0e-7;
    const config::ElectrostaticSolverData ignored(json{{"ResponseCorrection", solve_tol}});
    REQUIRE(ignored.response_correction);
    CHECK(ignored.response_correction->solve_tol == 1.0e-6);
    CHECK(ignored.response_correction->ignored_keys ==
          std::vector<std::string>{"\"SolveTol\" (no self-consistent solve)"});
    CHECK(ignored.response_correction->developer_options.empty());
    solve_tol["CorrectionMode"] = "Both";
    solve_tol["Developer"] = true;
    const config::ElectrostaticSolverData developer(
        json{{"ResponseCorrection", solve_tol}});
    REQUIRE(developer.response_correction);
    CHECK(developer.response_correction->solve_tol == 1.0e-7);
    CHECK(developer.response_correction->ignored_keys.empty());
    CHECK(developer.response_correction->developer_options ==
          std::vector<std::string>{"\"CorrectionMode\": \"Both\""});
    auto not_boolean = automatic_correction;
    not_boolean["Developer"] = "yes";
    CHECK_THROWS_WITH(
        config::ElectrostaticSolverData(json{{"ResponseCorrection", not_boolean}}),
        Catch::Matchers::ContainsSubstring("\"Developer\" must be a boolean"));
  }
  CHECK(automatic.response_correction->models.empty());
  CHECK(automatic.response_correction->patches.empty());
  // The Features-driven patch construction is the default; Legacy only by explicit request.
  CHECK(
      automatic.response_correction->patch_construction ==
      config::ElectrostaticSolverData::ResponseCorrectionData::PatchConstruction::FEATURES);
  // The legacy patch builder is a parked developer option (CUT-PLAN step 5a); an explicit
  // Features needs no switch.
  auto legacy_construction = automatic_correction;
  legacy_construction["PatchConstruction"] = "Legacy";
  CHECK_THROWS_WITH(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", legacy_construction}}),
      Catch::Matchers::ContainsSubstring(
          "\"PatchConstruction\": \"Legacy\" is a parked developer option"));
  legacy_construction["Developer"] = true;
  CHECK(config::ElectrostaticSolverData(json{{"ResponseCorrection", legacy_construction}})
            .response_correction->patch_construction ==
        config::ElectrostaticSolverData::ResponseCorrectionData::PatchConstruction::LEGACY);
  auto features_construction = automatic_correction;
  features_construction["PatchConstruction"] = "Features";
  CHECK(config::ElectrostaticSolverData(json{{"ResponseCorrection", features_construction}})
            .response_correction->developer_options.empty());
  auto invalid_construction = automatic_correction;
  invalid_construction["PatchConstruction"] = "Groups";
  CHECK_THROWS(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid_construction}}));

  auto duplicate_targets = automatic_correction;
  duplicate_targets["TargetInterfaces"] = {4, 4};
  CHECK_THROWS(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", duplicate_targets}}));

  auto invalid_policy = automatic_correction;
  invalid_policy["UnmatchedPolicy"] = "Ignore";
  CHECK_THROWS(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid_policy}}));

  // The knife-edge census flag (the identification fix round DESIGN section 9 (i); decision
  // 1081): absent = unset (the operator decides: on for the preflight, off for a solve),
  // an explicit boolean overrides, anything else is refused.
  CHECK_FALSE(automatic.response_correction->knife_edge_census.has_value());
  for (const bool census : {true, false})
  {
    auto census_config = automatic_correction;
    census_config["KnifeEdgeCensus"] = census;
    const config::ElectrostaticSolverData census_data(
        json{{"ResponseCorrection", census_config}});
    REQUIRE(census_data.response_correction);
    REQUIRE(census_data.response_correction->knife_edge_census.has_value());
    CHECK(*census_data.response_correction->knife_edge_census == census);
  }
  auto invalid_census = automatic_correction;
  invalid_census["KnifeEdgeCensus"] = "On";
  CHECK_THROWS(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid_census}}));

  for (const auto &[name, mode, postprocess, self_consistent] :
       std::vector<std::tuple<const char *, CorrectionMode, bool, bool>>{
           {"PostprocessOnly", CorrectionMode::POSTPROCESS_ONLY, true, false},
           {"SelfConsistent", CorrectionMode::SELF_CONSISTENT, false, true},
           {"Both", CorrectionMode::BOTH, true, true}})
  {
    // SelfConsistent and Both are parked: refused without the developer switch, accepted
    // and listed with it; PostprocessOnly needs no switch.
    auto mode_config = automatic_correction;
    mode_config["CorrectionMode"] = name;
    if (self_consistent)
    {
      CHECK_THROWS_WITH(
          config::ElectrostaticSolverData(json{{"ResponseCorrection", mode_config}}),
          Catch::Matchers::ContainsSubstring(fmt::format(
              "\"CorrectionMode\": \"{}\" is a parked developer option", name)) &&
              Catch::Matchers::ContainsSubstring("\"Developer\": true"));
      mode_config["Developer"] = true;
    }
    const config::ElectrostaticSolverData mode_data(
        json{{"ResponseCorrection", mode_config}});
    REQUIRE(mode_data.response_correction);
    CHECK(mode_data.response_correction->correction_mode == mode);
    CHECK(mode_data.response_correction->IncludesPostprocessing() == postprocess);
    CHECK(mode_data.response_correction->IncludesSelfConsistent() == self_consistent);
    CHECK(mode_data.response_correction->developer == self_consistent);
    CHECK(mode_data.response_correction->developer_options ==
          (self_consistent
               ? std::vector<std::string>{fmt::format("\"CorrectionMode\": \"{}\"", name)}
               : std::vector<std::string>{}));
  }
  auto invalid_mode = automatic_correction;
  invalid_mode["CorrectionMode"] = "postprocessonly";
  CHECK_THROWS(config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid_mode}}));

  for (const auto &[name, mode] : std::vector<std::pair<const char *, DomainCorrection>>{
           {"Disabled", DomainCorrection::DISABLED},
           {"FixedTrace", DomainCorrection::FIXED_TRACE},
           {"FixedFlux", DomainCorrection::FIXED_FLUX}})
  {
    // A key of the self-consistent solve alone: read with that (parked) solve; without it
    // not read (the default FixedTrace stays) and named among the ignored keys.
    auto domain_config = automatic_correction;
    domain_config["TranslationalDomainCorrection"] = name;
    const config::ElectrostaticSolverData ignored(
        json{{"ResponseCorrection", domain_config}});
    REQUIRE(ignored.response_correction);
    CHECK(ignored.response_correction->translational_domain_correction ==
          DomainCorrection::FIXED_TRACE);
    CHECK(ignored.response_correction->ignored_keys ==
          std::vector<std::string>{
              "\"TranslationalDomainCorrection\" (no self-consistent solve)"});
    domain_config["CorrectionMode"] = "Both";
    domain_config["Developer"] = true;
    const config::ElectrostaticSolverData domain_data(
        json{{"ResponseCorrection", domain_config}});
    REQUIRE(domain_data.response_correction);
    CHECK(domain_data.response_correction->translational_domain_correction == mode);
  }
  auto invalid_domain_mode = automatic_correction;
  invalid_domain_mode["CorrectionMode"] = "Both";
  invalid_domain_mode["Developer"] = true;
  invalid_domain_mode["TranslationalDomainCorrection"] = "disabled";
  CHECK_THROWS(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid_domain_mode}}));

  for (const auto &[name, mode] :
       std::vector<std::pair<const char *, config::ElectrostaticSolverData::
                                               ResponseCorrectionData::TraceCoupling>>{
           {"Collocated", config::ElectrostaticSolverData::ResponseCorrectionData::
                              TraceCoupling::COLLOCATED},
           {"SurfaceMortar", config::ElectrostaticSolverData::ResponseCorrectionData::
                                 TraceCoupling::SURFACE_MORTAR}})
  {
    // SurfaceMortar is a parked alternative (CUT-PLAN step 5b); Collocated needs no switch.
    auto trace_config = automatic_correction;
    trace_config["TraceCoupling"] = name;
    if (mode == config::ElectrostaticSolverData::ResponseCorrectionData::TraceCoupling::
                    SURFACE_MORTAR)
    {
      CHECK_THROWS_WITH(
          config::ElectrostaticSolverData(json{{"ResponseCorrection", trace_config}}),
          Catch::Matchers::ContainsSubstring(
              "\"TraceCoupling\": \"SurfaceMortar\" is a parked developer option"));
      trace_config["Developer"] = true;
    }
    const config::ElectrostaticSolverData trace_data(
        json{{"ResponseCorrection", trace_config}});
    REQUIRE(trace_data.response_correction);
    CHECK(trace_data.response_correction->trace_coupling == mode);
  }
  auto invalid_trace_coupling = automatic_correction;
  invalid_trace_coupling["TraceCoupling"] = "Mortar";
  CHECK_THROWS(config::ElectrostaticSolverData(
      json{{"ResponseCorrection", invalid_trace_coupling}}));
  auto oversampled_mortar = automatic_correction;
  oversampled_mortar["MortarOversampling"] = 3;
  {
    // The quadrature of the (parked) mortar coupling alone: without it not read (the
    // default 2 stays) and named among the ignored keys.
    const config::ElectrostaticSolverData ignored(
        json{{"ResponseCorrection", oversampled_mortar}});
    REQUIRE(ignored.response_correction);
    CHECK(ignored.response_correction->mortar_oversampling == 2);
    CHECK(ignored.response_correction->ignored_keys ==
          std::vector<std::string>{"\"MortarOversampling\" (no surface-mortar coupling)"});
  }
  oversampled_mortar["TraceCoupling"] = "SurfaceMortar";
  oversampled_mortar["Developer"] = true;
  const config::ElectrostaticSolverData oversampled_data(
      json{{"ResponseCorrection", oversampled_mortar}});
  REQUIRE(oversampled_data.response_correction);
  CHECK(oversampled_data.response_correction->mortar_oversampling == 3);
  CHECK(oversampled_data.response_correction->ignored_keys.empty());
  CHECK(oversampled_data.response_correction->developer_options ==
        std::vector<std::string>{"\"TraceCoupling\": \"SurfaceMortar\""});
  oversampled_mortar["MortarOversampling"] = 0;
  CHECK_THROWS(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", oversampled_mortar}}));
  // Decision 352 follow-up (1): the per-patch energy export, off by default; since decision
  // 922 B the Maxwell SurfaceResponseCorrection parses it too (the driven / eigenmode
  // per-patch export; the boundary-mode refusal is IoData's).
  CHECK_FALSE(oversampled_data.response_correction->patch_energy);
  auto patch_energy = automatic_correction;
  patch_energy["PatchEnergy"] = true;
  const config::ElectrostaticSolverData patch_energy_data(
      json{{"ResponseCorrection", patch_energy}});
  REQUIRE(patch_energy_data.response_correction);
  CHECK(patch_energy_data.response_correction->patch_energy);
  CHECK_NOTHROW(
      config::SolverData(json{{"SurfaceResponseCorrection", automatic_correction}}));
  const config::SolverData maxwell_patch_energy(
      json{{"SurfaceResponseCorrection", patch_energy}});
  REQUIRE(maxwell_patch_energy.surface_response_correction);
  CHECK(maxwell_patch_energy.surface_response_correction->patch_energy);
  // Diagnostics.UncoveredFeatureEnergy (decision 1567 (b)): off by default, parsed on the
  // Maxwell path, refused on the electrostatic path (no silent no-op).
  CHECK_FALSE(maxwell_patch_energy.surface_response_correction->uncovered_feature_energy);
  auto uncovered_feature = automatic_correction;
  uncovered_feature["Diagnostics"] = {{"UncoveredFeatureEnergy", true}};
  const config::SolverData maxwell_uncovered_feature(
      json{{"SurfaceResponseCorrection", uncovered_feature}});
  REQUIRE(maxwell_uncovered_feature.surface_response_correction);
  CHECK(maxwell_uncovered_feature.surface_response_correction->uncovered_feature_energy);
  CHECK_THROWS(config::SolverData(
      json{{"Electrostatic", {{"ResponseCorrection", uncovered_feature}}}}));
  uncovered_feature["Diagnostics"] = {{"UncoveredFeatureEnergies", true}};
  CHECK_THROWS(config::SolverData(json{{"SurfaceResponseCorrection", uncovered_feature}}));
  // Coverage (lane L1, decision 1634 (4)): the interim bars by default and FIXED (ruling
  // 1689 M-5: any other value is refused); Policy "Warn" or "MarkNotApplied" (lane L4,
  // decision 1829: the key absent = kDefaultCoveragePolicy = Warn; "Abort" and any other
  // value refused); no unknown key; the same block on both paths.
  CHECK(maxwell_patch_energy.surface_response_correction->coverage.max_uncovered_share ==
        0.05);
  CHECK(maxwell_patch_energy.surface_response_correction->coverage.build_target == 0.02);
  CHECK(
      maxwell_patch_energy.surface_response_correction->coverage.validated_regime.empty());
  auto coverage = automatic_correction;
  coverage["Coverage"] = {
      {"Policy", "Warn"}, {"MaxUncoveredShare", 0.05}, {"BuildTarget", 0.02}};
  // Lane v1wordscode (SUPERVISOR-RULINGS R3): ValidatedRegime is a parked developer option,
  // refused by name on both paths without "Developer": true and read as before with it.
  {
    auto regime = coverage;
    regime["Coverage"]["ValidatedRegime"] = "validated-regime.json";
    const std::string parked =
        "\"Coverage\": {\"ValidatedRegime\"} is a parked developer option";
    CHECK_THROWS_WITH(config::SolverData(json{{"SurfaceResponseCorrection", regime}}),
                      Catch::Matchers::ContainsSubstring(parked));
    CHECK_THROWS_WITH(config::ElectrostaticSolverData(json{{"ResponseCorrection", regime}}),
                      Catch::Matchers::ContainsSubstring(parked));
    regime["Developer"] = true;
    const config::SolverData maxwell_regime(json{{"SurfaceResponseCorrection", regime}});
    REQUIRE(maxwell_regime.surface_response_correction);
    CHECK(maxwell_regime.surface_response_correction->coverage.validated_regime ==
          "validated-regime.json");
    const config::ElectrostaticSolverData electrostatic_regime(
        json{{"ResponseCorrection", regime}});
    REQUIRE(electrostatic_regime.response_correction);
    CHECK(electrostatic_regime.response_correction->coverage.validated_regime ==
          "validated-regime.json");
  }
  const config::SolverData maxwell_coverage(json{{"SurfaceResponseCorrection", coverage}});
  REQUIRE(maxwell_coverage.surface_response_correction);
  CHECK(maxwell_coverage.surface_response_correction->coverage.max_uncovered_share == 0.05);
  CHECK(maxwell_coverage.surface_response_correction->coverage.build_target == 0.02);
  CHECK(maxwell_coverage.surface_response_correction->coverage.validated_regime.empty());
  const config::ElectrostaticSolverData electrostatic_coverage(
      json{{"ResponseCorrection", coverage}});
  REQUIRE(electrostatic_coverage.response_correction);
  CHECK(electrostatic_coverage.response_correction->coverage.build_target == 0.02);
  using CoveragePolicy =
      config::ElectrostaticSolverData::ResponseCorrectionData::CoverageData::Policy;
  CHECK(config::ElectrostaticSolverData::ResponseCorrectionData::CoverageData::
            kDefaultCoveragePolicy == CoveragePolicy::WARN);
  CHECK(maxwell_patch_energy.surface_response_correction->coverage.policy ==
        CoveragePolicy::WARN);
  CHECK(maxwell_coverage.surface_response_correction->coverage.policy ==
        CoveragePolicy::WARN);
  {
    auto marked = coverage;
    marked["Coverage"]["Policy"] = "MarkNotApplied";
    const config::SolverData maxwell_marked(json{{"SurfaceResponseCorrection", marked}});
    REQUIRE(maxwell_marked.surface_response_correction);
    CHECK(maxwell_marked.surface_response_correction->coverage.policy ==
          CoveragePolicy::MARK_NOT_APPLIED);
    const config::ElectrostaticSolverData electrostatic_marked(
        json{{"ResponseCorrection", marked}});
    REQUIRE(electrostatic_marked.response_correction);
    CHECK(electrostatic_marked.response_correction->coverage.policy ==
          CoveragePolicy::MARK_NOT_APPLIED);
  }
  for (const auto &[key, value] :
       std::vector<std::pair<std::string, json>>{{"Policy", "Abort"},
                                                 {"Policy", "markNotApplied"},
                                                 {"Policy", 1},
                                                 {"BuildTarget", 0.2},
                                                 {"BuildTarget", 0.01},
                                                 {"MaxUncoveredShare", 1.5},
                                                 {"MaxUncoveredShare", 0.1},
                                                 {"MaxUncoveredShare", 1.0},
                                                 {"MaxMissingLengthShare", 0.01}})
  {
    auto invalid_coverage = coverage;
    invalid_coverage["Coverage"][key] = value;
    CHECK_THROWS(config::SolverData(json{{"SurfaceResponseCorrection", invalid_coverage}}));
  }

  auto invalid_solve_tol = automatic_correction;
  invalid_solve_tol["CorrectionMode"] = "Both";
  invalid_solve_tol["Developer"] = true;
  invalid_solve_tol["SolveTol"] = 0.0;
  CHECK_THROWS(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid_solve_tol}}));

  const config::SolverData maxwell_solver(
      json{{"SurfaceResponseCorrection", automatic_correction}});
  REQUIRE(maxwell_solver.surface_response_correction);
  CHECK(maxwell_solver.surface_response_correction->IsAutomatic());
  CHECK(maxwell_solver.surface_response_correction->library == "fabrication-process.json");

  json maxwell_config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                         {"Model", {{"Mesh", "test.msh"}}},
                         {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                         {"Boundaries", json::object()},
                         {"Solver",
                          {{"Eigenmode", {{"Target", 1.0}}},
                           {"SurfaceResponseCorrection", automatic_correction}}}};
  CHECK_NOTHROW(IoData(maxwell_config, false));
  auto boundary_mode_config = maxwell_config;
  boundary_mode_config["Problem"]["Type"] = "BoundaryMode";
  boundary_mode_config["Solver"].erase("Eigenmode");
  boundary_mode_config["Solver"]["BoundaryMode"] = {{"Freq", 5.0}};
  // The 2D boundary-mode correction is a parked developer option (CUT-PLAN step 5d).
  CHECK_THROWS_WITH(IoData(boundary_mode_config, false),
                    Catch::Matchers::ContainsSubstring(
                        "on a BoundaryMode problem (the 2D boundary-mode correction) is a "
                        "parked developer option"));
  boundary_mode_config["Solver"]["SurfaceResponseCorrection"]["Developer"] = true;
  CHECK_NOTHROW(IoData(boundary_mode_config, false));
  boundary_mode_config["Solver"]["SurfaceResponseCorrection"]["CorrectionMode"] =
      "PostprocessOnly";
  CHECK_NOTHROW(IoData(boundary_mode_config, false));
  boundary_mode_config["Solver"]["SurfaceResponseCorrection"]["CorrectionMode"] =
      "SelfConsistent";
  CHECK_THROWS_WITH(IoData(boundary_mode_config, false),
                    Catch::Matchers::ContainsSubstring(
                        "Boundary mode does not support SurfaceResponseCorrection"));
  {
    // A cracked sheet of a metal law other than the perfect conductor and the Ls sheet in a
    // correction run is a parked developer option (CUT-PLAN step 5d); uncracked it is not
    // (the correction leaves it uncorrected, as its coverage counts).
    auto conductivity_config = maxwell_config;
    conductivity_config["Boundaries"]["Conductivity"] = {
        {{"Attributes", {2}}, {"Conductivity", 5.8e7}}};
    CHECK_NOTHROW(IoData(conductivity_config, false));
    conductivity_config["Boundaries"]["Conductivity"][0]["Crack"] = true;
    CHECK_THROWS_WITH(IoData(conductivity_config, false),
                      Catch::Matchers::ContainsSubstring(
                          "with \"Crack\": true on a Conductivity or RationalImpedance "
                          "boundary is a parked developer option"));
    conductivity_config["Solver"]["SurfaceResponseCorrection"]["Developer"] = true;
    const IoData developer(conductivity_config, false);
    CHECK(developer.solver.surface_response_correction->developer_options ==
          std::vector<std::string>{
              "with \"Crack\": true on a Conductivity or RationalImpedance boundary"});
  }
  // OI-MAXWELL-TRANSLATIONAL-MODE-INERT (decisions 1237 / 1260): the Maxwell path never
  // reads TranslationalDomainCorrection, so only the default FixedTrace is accepted (an
  // explicit FixedTrace parses; Disabled / FixedFlux are refused by name).
  // TranslationalDomainCorrection is a key of the (parked) self-consistent solve alone:
  // without that solve it is not read, whatever its value.
  auto translational_maxwell = maxwell_config;
  for (const char *mode : {"FixedTrace", "Disabled", "FixedFlux"})
  {
    translational_maxwell["Solver"]["SurfaceResponseCorrection"]
                         ["TranslationalDomainCorrection"] = mode;
    const IoData ignored(translational_maxwell, false);
    CHECK(ignored.solver.surface_response_correction->ignored_keys ==
          std::vector<std::string>{
              "\"TranslationalDomainCorrection\" (no self-consistent solve)"});
  }
  translational_maxwell["Solver"]["SurfaceResponseCorrection"]["CorrectionMode"] = "Both";
  translational_maxwell["Solver"]["SurfaceResponseCorrection"]["Developer"] = true;
  translational_maxwell["Solver"]["Linear"]["DivFreeMaxIts"] =
      0;  // no corrected projection
  translational_maxwell["Solver"]["SurfaceResponseCorrection"]
                       ["TranslationalDomainCorrection"] = "FixedTrace";
  CHECK_NOTHROW(IoData(translational_maxwell, false));
  for (const char *mode : {"Disabled", "FixedFlux"})
  {
    translational_maxwell["Solver"]["SurfaceResponseCorrection"]
                         ["TranslationalDomainCorrection"] = mode;
    CHECK_THROWS_WITH(
        IoData(translational_maxwell, false),
        Catch::Matchers::ContainsSubstring("OI-MAXWELL-TRANSLATIONAL-MODE-INERT"));
  }

  maxwell_config["Problem"]["Type"] = "Electrostatic";
  maxwell_config["Solver"].erase("Eigenmode");
  maxwell_config["Solver"]["Electrostatic"] = json::object();
  CHECK_THROWS(IoData(maxwell_config, false));

  auto explicit_maxwell = maxwell_config;
  explicit_maxwell["Problem"]["Type"] = "Eigenmode";
  explicit_maxwell["Solver"].erase("Electrostatic");
  explicit_maxwell["Solver"]["Eigenmode"] = {{"Target", 1.0}};
  explicit_maxwell["Solver"]["SurfaceResponseCorrection"] = multi_model;
  CHECK_THROWS(IoData(explicit_maxwell, false));
}

// Decision 1685 (lane diagdir): Diagnostics.Directory (one directory name inside
// Problem.Output for the per-patch tables) and Diagnostics.ConductorConsistencyRecords
// ("Metadata" | "Directory"), both absent by default = every output as before; the same
// keys on the Maxwell SurfaceResponseCorrection.
TEST_CASE("Config surface-response Diagnostics.Directory and ConductorConsistencyRecords",
          "[config][Serial]")
{
  using Records = config::ElectrostaticSolverData::ResponseCorrectionData::
      ConductorConsistencyRecordsOutput;
  const json automatic_correction = {{"Library", "fabrication-process.json"},
                                     {"TargetInterfaces", {4, 5, 6}},
                                     {"UnmatchedPolicy", "Error"}};
  const config::ElectrostaticSolverData defaults(
      json{{"ResponseCorrection", automatic_correction}});
  REQUIRE(defaults.response_correction);
  CHECK(defaults.response_correction->diagnostics_directory.empty());
  // The v1 default (CUT-PLAN step 6): the records leave palace.json for their file.
  CHECK(defaults.response_correction->conductor_consistency_records == Records::DIRECTORY);
  auto metadata = automatic_correction;
  metadata["Diagnostics"] = {{"ConductorConsistencyRecords", "Metadata"}};
  CHECK(config::ElectrostaticSolverData(json{{"ResponseCorrection", metadata}})
            .response_correction->conductor_consistency_records == Records::METADATA);

  auto moved = automatic_correction;
  moved["Diagnostics"] = {{"Directory", "diagnostics"},
                          {"ConductorConsistencyRecords", "Directory"}};
  const config::ElectrostaticSolverData electrostatic(json{{"ResponseCorrection", moved}});
  REQUIRE(electrostatic.response_correction);
  CHECK(electrostatic.response_correction->diagnostics_directory == "diagnostics");
  CHECK(electrostatic.response_correction->conductor_consistency_records ==
        Records::DIRECTORY);
  const config::SolverData maxwell(json{{"SurfaceResponseCorrection", moved}});
  REQUIRE(maxwell.surface_response_correction);
  CHECK(maxwell.surface_response_correction->diagnostics_directory == "diagnostics");
  CHECK(maxwell.surface_response_correction->conductor_consistency_records ==
        Records::DIRECTORY);

  auto directory_only = automatic_correction;
  directory_only["Diagnostics"] = {{"Directory", "heavy.tables_1"}};
  const config::ElectrostaticSolverData only(json{{"ResponseCorrection", directory_only}});
  REQUIRE(only.response_correction);
  CHECK(only.response_correction->diagnostics_directory == "heavy.tables_1");
  CHECK(only.response_correction->conductor_consistency_records == Records::DIRECTORY);

  for (const auto *name :
       {"", "a/b", "..", ".", ".hidden", "-dash", "iteration1", "iterations", "with space"})
  {
    CAPTURE(name);
    auto invalid = automatic_correction;
    invalid["Diagnostics"] = {{"Directory", name}};
    CHECK_THROWS_WITH(
        config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid}}),
        Catch::Matchers::ContainsSubstring("Diagnostics.Directory"));
  }
  auto not_a_string = automatic_correction;
  not_a_string["Diagnostics"] = {{"Directory", 1}};
  CHECK_THROWS_WITH(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", not_a_string}}),
      Catch::Matchers::ContainsSubstring("Diagnostics.Directory"));
  // "Directory" without Diagnostics.Directory: the default directory (the v1 cut).
  auto records_without_directory = automatic_correction;
  records_without_directory["Diagnostics"] = {{"ConductorConsistencyRecords", "Directory"}};
  const config::ElectrostaticSolverData records_only(
      json{{"ResponseCorrection", records_without_directory}});
  CHECK(records_only.response_correction->diagnostics_directory.empty());
  CHECK(records_only.response_correction->conductor_consistency_records ==
        Records::DIRECTORY);
  auto invalid_records = automatic_correction;
  invalid_records["Diagnostics"] = {{"Directory", "diagnostics"},
                                    {"ConductorConsistencyRecords", "palace.json"}};
  CHECK_THROWS_WITH(
      config::ElectrostaticSolverData(json{{"ResponseCorrection", invalid_records}}),
      Catch::Matchers::ContainsSubstring("ConductorConsistencyRecords"));
  auto unknown = automatic_correction;
  unknown["Diagnostics"] = {{"Directories", "diagnostics"}};
  CHECK_THROWS_WITH(config::ElectrostaticSolverData(json{{"ResponseCorrection", unknown}}),
                    Catch::Matchers::ContainsSubstring("unknown key"));
}

TEST_CASE("Config axisymmetric model electrostatic only", "[config][Serial]")
{
  // The 2 pi r measure is carried by the libCEED geometry factors and the electrostatic
  // surface post-processing only (curved coupons on (r, z) meshes): every other problem
  // type is refused with Model.Axisymmetric.
  json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
                 {"Model", {{"Mesh", "test.msh"}, {"Axisymmetric", true}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", json::object()},
                 {"Solver", {{"Electrostatic", json::object()}}}};
  const IoData electrostatic(config, false);
  CHECK(electrostatic.model.axisymmetric);

  for (const auto &[type, solver] : std::vector<std::pair<std::string, json>>{
           {"Magnetostatic", json::object()},
           {"Eigenmode", {{"Target", 1.0}}},
           {"Driven", {{"MinFreq", 1.0}, {"MaxFreq", 2.0}, {"FreqStep", 0.5}}},
           {"Transient",
            {{"Excitation", "Gaussian"}, {"MaxTime", 1.0}, {"TimeStep", 0.1}}}})
  {
    json refused = config;
    refused["Problem"]["Type"] = type;
    refused["Solver"] = {{type, solver}};
    CHECK_THROWS_WITH(IoData(refused, false),
                      Catch::Matchers::ContainsSubstring(
                          "\"Model.Axisymmetric\" is only supported for electrostatic"));
    refused["Model"]["Axisymmetric"] = false;
    CHECK_NOTHROW(IoData(refused, false));
  }
}

TEST_CASE("Config interface dielectric edge refinement", "[config][Serial]")
{
  json dielectric = {{"Attributes", {1}},
                     {"Thickness", 2.0e-3},
                     {"Permittivity", 4.0},
                     {"EdgeAttributes", {2}},
                     {"EdgeDistances", {0.2, 0.5}},
                     {"EdgeRefinement", {{"Radius", 0.2}, {"ElementsPerRadius", 3}}}};
  CHECK_NOTHROW(config::InterfaceDielectricData(dielectric));

  dielectric["EdgeRefinement"]["Radius"] = 0.3;
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
}

TEST_CASE("Config refinement MaxSizePredicted", "[config][Serial]")
{
  // Default = upstream's rule (USER decision 1636 (4)): MaxSize is checked only against the
  // last solved size.
  config::RefinementData unset({{"MaxIts", 4}, {"MaxSize", 100000000}});
  CHECK(unset.max_size == 100000000);
  CHECK_FALSE(unset.max_size_predicted);

  // The predictive stop (MaxSize checked against the predicted size of the refined mesh
  // before its solve) is selected explicitly, as the fabrication-response writers do.
  config::RefinementData predicted(
      {{"MaxIts", 4}, {"MaxSize", 100000000}, {"MaxSizePredicted", true}});
  CHECK(predicted.max_size_predicted);
  config::RefinementData upstream(
      {{"MaxIts", 4}, {"MaxSize", 100000000}, {"MaxSizePredicted", false}});
  CHECK_FALSE(upstream.max_size_predicted);
}

TEST_CASE("Config refinement MinElementSize", "[config][Serial]")
{
  // Default: no element-size floor (every element is eligible for marking).
  json unfloored = {{"MaxIts", 4}};
  CHECK(config::RefinementData(unfloored).min_element_size == 0.0);

  // A floor is a length in mesh units; parsed as written (nondimensionalized later).
  json floored = {{"MaxIts", 4}, {"MinElementSize", 0.02}};
  CHECK(config::RefinementData(floored).min_element_size == 0.02);

  // A negative floor is refused.
  json negative = {{"MaxIts", 4}, {"MinElementSize", -0.02}};
  CHECK_THROWS(config::RefinementData(negative));
}

TEST_CASE("Config automatic interface dielectric edges", "[config][Serial]")
{
  json dielectric = {{"Attributes", {1}},
                     {"Type", "SA"},
                     {"Thickness", 2.0e-3},
                     {"Permittivity", 4.0},
                     {"AutomaticEdges", true},
                     {"EdgeDistances", {0.2, 0.5}},
                     {"LocalizeEdgeEnergy", true},
                     {"EdgeRefinement", {{"Radius", 0.2}, {"ElementsPerRadius", 3}}}};
  const config::InterfaceDielectricData automatic(dielectric);
  CHECK(automatic.automatic_edges);
  CHECK(automatic.edge_attributes.empty());
  CHECK(automatic.save_local_edge_energy);

  dielectric["SaveLocalEdgeEnergy"] = false;
  const config::InterfaceDielectricData compact_output(dielectric);
  CHECK_FALSE(compact_output.save_local_edge_energy);
  dielectric.erase("SaveLocalEdgeEnergy");

  dielectric["EdgeAttributes"] = {2};
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric.erase("EdgeAttributes");

  dielectric["EdgeExcludeAttributes"] = {3};
  const config::InterfaceDielectricData excluded(dielectric);
  CHECK(excluded.edge_exclude_attributes == std::vector<int>{3});
  dielectric.erase("EdgeExcludeAttributes");

  // EdgeExcludeSegments (decision 282 rule B5): explicit 3D segments with a default
  // tolerance of 1e-3 of the smallest matching radius.
  dielectric["EdgeExcludeSegments"] = {{0.0, 0.0, 0.0, 1.0, 0.0, 0.0},
                                       {0.0, 1.0, 0.0, 0.0, 1.0, 2.0}};
  const config::InterfaceDielectricData segments(dielectric);
  REQUIRE(segments.edge_exclude_segments.size() == 2);
  CHECK(segments.edge_exclude_segments[1] ==
        std::array<double, 6>{0.0, 1.0, 0.0, 0.0, 1.0, 2.0});
  CHECK_THAT(segments.edge_exclude_segment_tolerance,
             Catch::Matchers::WithinRel(1.0e-3 * 0.2, 1.0e-12));
  dielectric["EdgeExcludeSegmentTolerance"] = 0.01;
  CHECK(config::InterfaceDielectricData(dielectric).edge_exclude_segment_tolerance == 0.01);
  dielectric["EdgeExcludeSegmentTolerance"] = -0.01;
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric.erase("EdgeExcludeSegmentTolerance");
  // EdgeExcludeSegmentSagittas (decision 657 (a)): one chord sagitta per listed segment,
  // finite and nonnegative; absent = every sagitta 0 (the plain rule).
  CHECK(segments.edge_exclude_segment_sagittas.empty());
  dielectric["EdgeExcludeSegmentSagittas"] = {0.0, 4.2e-3};
  CHECK(config::InterfaceDielectricData(dielectric).edge_exclude_segment_sagittas ==
        std::vector<double>{0.0, 4.2e-3});
  dielectric["EdgeExcludeSegmentSagittas"] = {4.2e-3};  // one per segment
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric["EdgeExcludeSegmentSagittas"] = {0.0, -4.2e-3};
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric.erase("EdgeExcludeSegmentSagittas");
  dielectric["EdgeExcludeSegments"] = {{0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};  // zero length
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric.erase("EdgeExcludeSegments");
  dielectric["EdgeExcludeSegmentTolerance"] = 0.01;  // without segments
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric.erase("EdgeExcludeSegmentTolerance");
  CHECK(config::InterfaceDielectricData(dielectric).edge_exclude_segments.empty());

  dielectric["Type"] = "Default";
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric["Type"] = "SA";

  dielectric.erase("EdgeDistances");
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
}

TEST_CASE("Config interface dielectric edge frame", "[config][Serial]")
{
  json dielectric = {{"Attributes", {1}},      {"Thickness", 2.0e-3},
                     {"Permittivity", 4.0},    {"EdgeAttributes", {2}},
                     {"EdgeDistances", {0.2}}, {"LocalizeEdgeEnergy", true}};
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));

  dielectric["EdgeFrameNormal"] = {0.0, 3.0, 4.0};
  const config::InterfaceDielectricData data(dielectric);
  REQUIRE(data.edge_frame_normal);
  CHECK_THAT((*data.edge_frame_normal)[0], Catch::Matchers::WithinAbs(0.0, 1.0e-12));
  CHECK_THAT((*data.edge_frame_normal)[1], Catch::Matchers::WithinAbs(0.6, 1.0e-12));
  CHECK_THAT((*data.edge_frame_normal)[2], Catch::Matchers::WithinAbs(0.8, 1.0e-12));

  dielectric["EdgeFrameNormal"] = {0.0, 0.0, 0.0};
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));

  dielectric.erase("EdgeAttributes");
  dielectric.erase("EdgeDistances");
  dielectric["LocalizeEdgeEnergy"] = false;
  dielectric["EdgeFrameNormal"] = {0.0, 1.0, 0.0};
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
}

TEST_CASE("Config interface dielectric quadrature ownership", "[config][Serial]")
{
  json dielectric = {{"Attributes", {1}},
                     {"Type", "SA"},
                     {"Thickness", 2.0e-3},
                     {"Permittivity", 4.0},
                     {"OwnershipDataFile", "ownership.csv"},
                     {"OwnershipGroup", 0},
                     {"OwnershipSlot", 2},
                     {"OwnershipQuadratureOrder", 20}};
  const config::InterfaceDielectricData data(dielectric);
  CHECK(data.ownership_data_file == "ownership.csv");
  CHECK(data.ownership_group == 0);
  CHECK(data.ownership_slot == 2);
  CHECK(data.ownership_quadrature_order == 20);

  for (const auto *key : {"OwnershipGroup", "OwnershipSlot", "OwnershipQuadratureOrder"})
  {
    auto missing = dielectric;
    missing.erase(key);
    CHECK_THROWS(config::InterfaceDielectricData(missing));
  }
  dielectric["OwnershipQuadratureOrder"] = 101;
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric["OwnershipQuadratureOrder"] = 20;
  dielectric["Type"] = "Default";
  CHECK_THROWS(config::InterfaceDielectricData(dielectric));
  dielectric["Type"] = "SA";
  dielectric["Index"] = 1;
  json input = {{"Problem", {{"Type", "Electrostatic"}}},
                {"Model", {{"Mesh", "unused.msh"}}},
                {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                {"Boundaries",
                 {{"Ground", {{"Attributes", {2}}}},
                  {"Terminal", {{{"Index", 1}, {"Attributes", {1}}}}},
                  {"Postprocessing", {{"Dielectric", {dielectric}}}}}},
                {"Solver", {{"Electrostatic", {{"Save", 0}}}}}};
  IoData parsed(input, false);
  const auto concrete = IoData::ConcretizeDefaults(parsed, input);
  const auto &entry = concrete["Boundaries"]["Postprocessing"]["Dielectric"][0];
  for (const auto *key :
       {"OwnershipDataFile", "OwnershipGroup", "OwnershipSlot", "OwnershipQuadratureOrder"})
  {
    CHECK(entry.at(key) == dielectric.at(key));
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
      {"Postprocessing/Voltage", {{"VoltageAttributes", {11}}}},
      {"PrescribedPotential", {{"Attributes", {12}}, {"DataFile", "trace.csv"}}}};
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
      // Our schema forbids "Terminal" with "PrescribedPotential" (a terminal's potential is
      // uniform, a prescribed one varies): not a configuration to validate.
      if (a->first == "PrescribedPotential" && b->first == "Terminal")
      {
        continue;
      }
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
  // otherwise single ports must give their "Index" as "Excitation". Plane waves share the
  // excitation indices of the ports, which are then kept as given: without Floquet ports,
  // there are no S-parameters with plane waves, and with them, single ports must give their
  // "Index" for the Floquet port S-parameters.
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

  // With a Floquet port, the plane wave has Floquet port S-parameters, and the single ports
  // must then give their "Index", unless one shares the excitation of the plane wave.
  config["Boundaries"]["FloquetPort"] = {
      {{"Index", 4}, {"Attributes", {4}}, {"Excitation", 4}}};
  CHECK_THROWS_WITH(PortExcitation(), Catch::Matchers::ContainsSubstring(
                                          "for single ports next to plane waves"));
  config["Boundaries"]["LumpedPort"][0]["Excitation"] = 3;
  CHECK(PortExcitation() == std::pair(3, false));
  config["Boundaries"]["LumpedPort"][0]["Excitation"] = true;
  CHECK(PortExcitation() == std::pair(1, true));  // Excited with the plane wave
  config["Boundaries"].erase("FloquetPort");

  config["Boundaries"]["LumpedPort"][0]["Excitation"] = 2;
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

TEST_CASE("Config Sensitivity", "[config][Serial]")
{
  auto Config = [](const json &sensitivity)
  {
    return json{
        {"Problem", {{"Type", "Electrostatic"}, {"Output", "test_output"}}},
        {"Model", {{"Mesh", "test.msh"}}},
        {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
        {"Boundaries",
         {{"Ground", {{"Attributes", {1}}}},
          {"Terminal",
           {{{"Index", 1}, {"Attributes", {2}}}, {{"Index", 2}, {"Attributes", {3}}}}}}},
        {"Solver", json::object()},
        {"Sensitivity", sensitivity}};
  };
  using Catch::Matchers::ContainsSubstring;

  SECTION("Velocities and defaults")
  {
    const auto config = Config({{"Velocities", "velocities.csv"}});
    IoData iodata(config, false);
    const auto &sensitivity = iodata.sensitivity;
    CHECK(sensitivity.velocities == "velocities.csv");
    CHECK(!sensitivity.empty());
    const IoData material_only(Config(json::object()), false);
    CHECK(!material_only.sensitivity.empty());
    CHECK(material_only.sensitivity.velocities.empty());
    auto none = Config(json::object());
    none.erase("Sensitivity");
    CHECK(IoData(none, false).sensitivity.empty());

    const auto resolved = IoData::ConcretizeDefaults(iodata, config);
    CHECK(resolved["Sensitivity"] == json{{"Velocities", "velocities.csv"}});
  }

  SECTION("Eigenmode problems")
  {
    auto config = Config(json::object());
    config["Problem"]["Type"] = "Eigenmode";
    config["Boundaries"] = {{"PEC", {{"Attributes", {1}}}}};
    config["Solver"] = {{"Eigenmode", {{"N", 2}, {"Target", 1.0}}}};
    CHECK(!IoData(config, false).sensitivity.empty());

    // With a domain conductivity, the eigenvalue solve does without the divergence-free
    // projection.
    auto conductor = config;
    conductor["Domains"]["Materials"][0]["Conductivity"] = 1.0;
    CHECK_NOTHROW(IoData(conductor, false));

    auto pml = config;
    pml["Domains"]["Materials"][0]["Attributes"] = {1, 2};
    pml["Domains"]["PML"] = json::array({json{{"Attributes", {2}}}});
    CHECK_THROWS_WITH(IoData(pml, false), ContainsSubstring("PML regions"));

    auto dispersive = config;
    dispersive["Domains"]["Materials"][0]["Permittivity"] = {
        {"HighFrequencyLimit", 2.0},
        {"Terms",
         {{{"Type", "Debye"}, {"DeltaPermittivity", 1.5}, {"RelaxationTime", 0.02}}}}};
    CHECK_THROWS_WITH(IoData(dispersive, false),
                      ContainsSubstring("frequency-dependent permittivities"));
  }

  SECTION("Magnetostatic problems")
  {
    auto config = Config({{"Velocities", "velocities.csv"}});
    config["Problem"]["Type"] = "Magnetostatic";
    config["Boundaries"] = {{"PEC", {{"Attributes", {1}}}},
                            {"SurfaceCurrent",
                             {{{"Index", 1}, {"Attributes", {2}}, {"Direction", "+X"}},
                              {{"Index", 2}, {"Attributes", {3}}, {"Direction", "+X"}}}}};
    IoData iodata(config, false);
    CHECK(iodata.sensitivity.velocities == "velocities.csv");

    auto shorted = config;
    shorted["Solver"] = {{"Magnetostatic", {{"InactivePorts", "Short"}}}};
    CHECK_THROWS_WITH(IoData(shorted, false), ContainsSubstring("shorted inactive ports"));
    auto coaxial = config;
    coaxial["Boundaries"]["SurfaceCurrent"][1]["Direction"] = "+R";
    CHECK_THROWS_WITH(IoData(coaxial, false),
                      ContainsSubstring("coaxial surface current sources"));
    // The gradient too, while the material derivatives alone are available.
    coaxial["Sensitivity"] = {{"Gradient", true}};
    CHECK_THROWS_WITH(IoData(coaxial, false),
                      ContainsSubstring("coaxial surface current sources"));
    coaxial["Sensitivity"] = json::object();
    CHECK_NOTHROW(IoData(coaxial, false));
  }

  SECTION("Periodic boundaries")
  {
    auto config = Config({{"Gradient", true}});
    config["Boundaries"]["Periodic"] = {{"BoundaryPairs",
                                         {{{"DonorAttributes", {4}},
                                           {"ReceiverAttributes", {5}},
                                           {"Translation", {1.0, 0.0, 0.0}}}}}};
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("periodic boundaries"));
    config["Sensitivity"] = {{"Velocities", "velocities.csv"}};
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("periodic boundaries"));
    config["Sensitivity"] = json::object();
    CHECK_NOTHROW(IoData(config, false));
  }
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
    CHECK(config["Solver"]["Electrostatic"]["ResponseMatrix"].get<bool>() == false);
  }

  SECTION("Electrostatic response matrix option")
  {
    const config::ElectrostaticSolverData defaults(json::object());
    CHECK_FALSE(defaults.response_matrix);
    CHECK_FALSE(defaults.aggregate_response_matrix);

    const json electrostatic = {{"ResponseMatrix", true},
                                {"AggregateResponseMatrix", true}};
    const config::ElectrostaticSolverData enabled(electrostatic);
    CHECK(enabled.response_matrix);
    CHECK(enabled.aggregate_response_matrix);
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
          {"Refinement",
           {{"MaxIts", 4},
            {"MaxSize", 1000},
            {"MaxSizePredicted", false},
            {"UpdateFraction", 0.5}}}}},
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
               {"LossTan", 0.002},
               {"EdgeAttributes", {5}},
               {"EdgeExcludeAttributes", {6, 7}},
               {"EdgeExcludeSegments", {{0.0, 0.0, 0.0, 1.0e-6, 0.0, 0.0}}},
               {"EdgeExcludeSegmentTolerance", 1.0e-9},
               {"EdgeExcludeSegmentSagittas", {4.2e-9}},
               {"EdgeDistances", {1.0e-6, 2.0e-6}},
               {"EdgeDistanceSmoothing", 0.2},
               {"LocalizeEdgeEnergy", true},
               {"EdgeFrameNormal", {0.0, 0.0, 1.0}},
               {"EdgeRefinement",
                {{"Radius", 1.0e-6},
                 {"ElementsPerRadius", 3},
                 {"OuterRadiusFactor", 2.5},
                 {"CoreIndicatorWeight", 0.1}}},
               {"FluxRecovery", true}}}}}}}},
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
    CHECK(r2.max_size_predicted == r1.max_size_predicted);
    CHECK_FALSE(r2.max_size_predicted);
    CHECK(r2.nonconformal == r1.nonconformal);
    CHECK(r2.max_nc_levels == r1.max_nc_levels);
    CHECK(r2.update_fraction == r1.update_fraction);
    CHECK(r2.maximum_imbalance == r1.maximum_imbalance);
    CHECK(r2.save_adapt_iterations == r1.save_adapt_iterations);
    CHECK(r2.save_adapt_mesh == r1.save_adapt_mesh);
    CHECK(r2.uniform_ref_levels == r1.uniform_ref_levels);
    CHECK(r2.ser_uniform_ref_levels == r1.ser_uniform_ref_levels);
    CHECK(iodata2.boundaries.farfield.order == iodata1.boundaries.farfield.order);
    REQUIRE(iodata1.boundaries.postpro.dielectric.count(1) == 1);
    REQUIRE(iodata2.boundaries.postpro.dielectric.count(1) == 1);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_exclude_attributes ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_exclude_attributes);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_exclude_segments ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_exclude_segments);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_exclude_segment_tolerance ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_exclude_segment_tolerance);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_exclude_segment_sagittas ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_exclude_segment_sagittas);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).automatic_edges ==
          iodata1.boundaries.postpro.dielectric.at(1).automatic_edges);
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
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_attributes ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_attributes);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_distances ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_distances);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_distance_smoothing ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_distance_smoothing);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).localize_edge_energy ==
          iodata1.boundaries.postpro.dielectric.at(1).localize_edge_energy);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).save_local_edge_energy ==
          iodata1.boundaries.postpro.dielectric.at(1).save_local_edge_energy);
    REQUIRE(iodata2.boundaries.postpro.dielectric.at(1).edge_refinement);
    REQUIRE(iodata1.boundaries.postpro.dielectric.at(1).edge_refinement);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).edge_refinement->radius ==
          iodata1.boundaries.postpro.dielectric.at(1).edge_refinement->radius);
    CHECK(
        iodata2.boundaries.postpro.dielectric.at(1).edge_refinement->elements_per_radius ==
        iodata1.boundaries.postpro.dielectric.at(1).edge_refinement->elements_per_radius);
    CHECK(
        iodata2.boundaries.postpro.dielectric.at(1).edge_refinement->outer_radius_factor ==
        iodata1.boundaries.postpro.dielectric.at(1).edge_refinement->outer_radius_factor);
    CHECK(
        iodata2.boundaries.postpro.dielectric.at(1)
            .edge_refinement->core_indicator_weight ==
        iodata1.boundaries.postpro.dielectric.at(1).edge_refinement->core_indicator_weight);
    CHECK(iodata2.boundaries.postpro.dielectric.at(1).flux_recovery ==
          iodata1.boundaries.postpro.dielectric.at(1).flux_recovery);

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
    // Attributes for declaring the port geometry, and Length (decision 929) an opt-in
    // geometry override without a default; concretize does not synthesize them.
    auto lp_gaps = SchemaCoverageGaps("/properties/Boundaries/properties/LumpedPort/items",
                                      config["Boundaries"]["LumpedPort"][0],
                                      /*skip=*/{"CoordinateSystem", "Elements", "Length"});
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

    // Ownership is an opt-in, all-fields-together partition; inactive defaults
    // must not be synthesized into an otherwise unpartitioned interface. Region is the
    // opt-in quadrature-level filter (absent = unfiltered).
    auto dielectric_gaps = SchemaCoverageGaps(
        "/$defs/Dielectric", config["Boundaries"]["Postprocessing"]["Dielectric"][0],
        /*skip=*/
        {"OwnershipDataFile", "OwnershipGroup", "OwnershipSlot", "OwnershipQuadratureOrder",
         "Region"});
    INFO("Boundaries.Postprocessing.Dielectric[] missing keys: "
         << json(dielectric_gaps).dump());
    CHECK(dielectric_gaps.empty());

    auto edge_refinement_gaps = SchemaCoverageGaps(
        "/$defs/EdgeRefinement",
        config["Boundaries"]["Postprocessing"]["Dielectric"][0]["EdgeRefinement"]);
    INFO("Boundaries.Postprocessing.Dielectric[].EdgeRefinement missing keys: "
         << json(edge_refinement_gaps).dump());
    CHECK(edge_refinement_gaps.empty());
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

TEST_CASE("Electrostatic BlockSolveSize refusals at load", "[config][Serial]")
{
  // An electrostatic configuration whose linear solver takes the block solve, and the
  // configurations that change one setting of it.
  json config = {{"Problem", {{"Type", "Electrostatic"}}},
                 {"Model", {{"Mesh", "test.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries", json::object()},
                 {"Solver",
                  {{"Electrostatic", {{"BlockSolveSize", 4}}},
                   {"Linear", {{"KSPType", "FGMRES"}, {"MGMaxLevels", 1}}}}}};
  auto With = [&config](const std::string &key, const json &value)
  {
    auto changed = config;
    changed["Solver"]["Linear"][key] = value;
    return changed;
  };
  auto Refused = [](const json &changed, const std::string &message)
  {
    CHECK_THROWS_WITH(
        IoData(changed, false),
        Catch::Matchers::ContainsSubstring("Electrostatic \"BlockSolveSize\" " + message));
  };

  // STRUMPACK and MUMPS are accepted, with FGMRES or GMRES preconditioned on the right; the
  // key absent or 0 refuses nothing.
  std::vector<std::string> direct;
#if defined(MFEM_USE_STRUMPACK)
  direct.push_back("STRUMPACK");
#endif
#if defined(MFEM_USE_MUMPS)
  direct.push_back("MUMPS");
#endif
  for (const auto &type : direct)
  {
    INFO("Type " << type);
    const IoData iodata(With("Type", type), false);
    CHECK(iodata.solver.electrostatic.block_solve_size == 4);
    auto gmres = With("Type", type);
    gmres["Solver"]["Linear"]["KSPType"] = "GMRES";
    gmres["Solver"]["Linear"]["PCSide"] = "Right";
    CHECK_NOTHROW(IoData(gmres, false));
  }
  auto absent = With("Type", "BoomerAMG");
  absent["Solver"]["Linear"]["KSPType"] = "CG";
  absent["Solver"]["Electrostatic"].erase("BlockSolveSize");
  CHECK(IoData(absent, false).solver.electrostatic.block_solve_size == 0);
  absent["Solver"]["Electrostatic"]["BlockSolveSize"] = 0;
  CHECK_NOTHROW(IoData(absent, false));
  if (direct.empty())
  {
    return;
  }

  // One refusal a setting, by its message.
  config["Solver"]["Linear"]["Type"] = direct.front();
  Refused(With("Type", "BoomerAMG"), "requires the linear solver \"Type\"");
  Refused(With("Type", "Default"), "requires the linear solver \"Type\"");
#if defined(MFEM_USE_STRUMPACK)
  Refused(With("Type", "STRUMPACK-MP"), "requires the linear solver \"Type\"");
#endif
#if defined(MFEM_USE_SUPERLU)
  Refused(With("Type", "SuperLU"), "requires the linear solver \"Type\"");
#endif
  Refused(With("MGMaxLevels", 2), "requires \"MGMaxLevels\": 1");
  for (const auto *ksp : {"CG", "GMRES", "Default", "MINRES", "BiCGSTAB"})
  {
    INFO("KSPType " << ksp);
    Refused(With("KSPType", ksp), "requires \"KSPType\" FGMRES");
  }
  auto left = With("KSPType", "GMRES");
  left["Solver"]["Linear"]["PCSide"] = "Left";
  Refused(left, "requires \"KSPType\" FGMRES");
  Refused(With("InitialGuess", false), "requires \"InitialGuess\" true");
  auto archive = config;
  archive["Solver"]["Electrostatic"]["ResponseArchive"] = {{"Mode", "Archive"},
                                                           {"Directory", "archive"}};
  Refused(archive, "is not supported with a \"ResponseArchive\" mode");
  auto correction = config;
  correction["Solver"]["Electrostatic"]["ResponseCorrection"] = {
      {"Library", "fabrication-process.json"},
      {"TargetInterfaces", {1}},
      {"UnmatchedPolicy", "Error"}};
  Refused(correction, "is not supported with a \"ResponseCorrection\"");
}

TEST_CASE("Identification v2 CorrectedFrequencies: the sweep's samples it names, matched "
          "as Save is; refused by name elsewhere",
          "[config][Serial]")
{
  const json correction = {{"Library", "fabrication-process.json"},
                           {"TargetInterfaces", {1}},
                           {"Developer", true},
                           {"IdentificationV2", true}};
  json config = {
      {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
      {"Model", {{"Mesh", "test.msh"}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries", json::object()},
      {"Solver",
       {{"Driven",
         {{"Samples", {{{"MinFreq", 2.0}, {"MaxFreq", 4.0}, {"FreqStep", 0.5}}}}}},
        {"SurfaceResponseCorrection", correction}}}};
  {
    // The key absent: every post-processed point is corrected.
    const IoData iodata(config, false);
    REQUIRE(iodata.solver.surface_response_correction);
    CHECK(iodata.solver.surface_response_correction->corrected_frequencies.empty());
    CHECK(iodata.solver.surface_response_correction->CorrectsSample(3));
  }
  auto &key = config["Solver"]["SurfaceResponseCorrection"]["CorrectedFrequencies"];
  key = json::array({3.5, 2.0 + 1.0e-12, 2.0, 4.0});
  {
    // Matched within the sweep's tolerance, snapped to its samples, sorted, once each.
    const IoData iodata(config, false);
    const auto &data = *iodata.solver.surface_response_correction;
    CHECK(data.corrected_indices == std::vector<std::size_t>{0, 3, 4});
    CHECK(data.corrected_frequencies == std::vector<double>{2.0, 3.5, 4.0});
    CHECK(data.CorrectsSample(0));
    CHECK_FALSE(data.CorrectsSample(1));
    CHECK_FALSE(data.CorrectsSample(2));
    CHECK(data.CorrectsSample(3));
    CHECK(data.CorrectsSample(4));
  }
  auto Refused = [](const json &changed, const std::string &message)
  {
    CHECK_THROWS_WITH(IoData(changed, false), Catch::Matchers::ContainsSubstring(message));
  };
  auto changed = config;
  changed["Solver"]["SurfaceResponseCorrection"]["CorrectedFrequencies"] =
      json::array({2.25});
  Refused(changed, "in \"CorrectedFrequencies\" must be an explicitly sampled frequency");
  changed["Solver"]["SurfaceResponseCorrection"]["CorrectedFrequencies"] = json::array();
  Refused(changed, "\"CorrectedFrequencies\" must be a non-empty list");
  changed = config;
  // Without the route the key is refused at load, by the library check (not here).
  changed["Solver"]["SurfaceResponseCorrection"].erase("IdentificationV2");
  CHECK_NOTHROW(IoData(changed, false));
  changed = config;
  changed["Problem"]["Type"] = "Eigenmode";
  changed["Solver"].erase("Driven");
  changed["Solver"]["Eigenmode"] = {{"Target", 1.0}};
  Refused(changed, "\"CorrectedFrequencies\" names the points of a driven sweep");
  CHECK_THROWS_WITH(
      config::ElectrostaticSolverData(
          json{{"ResponseCorrection", config["Solver"]["SurfaceResponseCorrection"]}}),
      Catch::Matchers::ContainsSubstring("it is refused in the electrostatic block"));
}

// The problem-type refusal of "CorrectedFrequencies" on every rank, not the root's alone:
// an eigenmode run with the key stops each process by the key's name.
TEST_CASE("Identification v2 CorrectedFrequencies: refused by name on every rank of an "
          "eigenmode run",
          "[config][Serial][Parallel]")
{
  const json config = {{"Problem", {{"Type", "Eigenmode"}, {"Output", "test_output"}}},
                       {"Model", {{"Mesh", "test.msh"}}},
                       {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                       {"Boundaries", json::object()},
                       {"Solver",
                        {{"Eigenmode", {{"Target", 1.0}}},
                         {"SurfaceResponseCorrection",
                          {{"Library", "fabrication-process.json"},
                           {"TargetInterfaces", {1}},
                           {"Developer", true},
                           {"IdentificationV2", true},
                           {"CorrectedFrequencies", {2.0}}}}}}};
  int refused = 0;
  try
  {
    const IoData iodata(config, false);
  }
  catch (const std::exception &e)
  {
    refused = std::string(e.what()).find("\"CorrectedFrequencies\" names the points of a "
                                         "driven sweep") != std::string::npos;
  }
  CHECK(refused == 1);
  int ranks_refused = refused;  // every rank's own refusal, summed over the ranks
  Mpi::GlobalSum(1, &ranks_refused, Mpi::World());
  CHECK(ranks_refused == Mpi::Size(Mpi::World()));
}
