// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P7, commit p7-8b (rulings P7-R63, P7-R64): the store reader's
// read of the flag JUNCTION-GAP and draft 7d's ruled version-1 change (X1's empty form
// holding a level). The store cases plant on the test store of
// test-identificationv2field.cpp in a temporary directory.

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "models/identificationv2field.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/outputfile.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

std::string FileText(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  REQUIRE(in);
  return std::string((std::istreambuf_iterator<char>(in)),
                     std::istreambuf_iterator<char>());
}

void WriteText(const fs::path &path, const std::string &text)
{
  WriteOutputFile(path, [&](std::ostream &out) { out.write(text.data(), text.size()); });
}

// A copy in `dir` of the store reader's test store (test-identificationv2field.cpp's: a
// test library, all builds version 1) with the entry.json of its first build of kind `kind`
// edited, the index row's sha256 re-made (a plant, not the writer's). Returns its name.
std::string PlantEntry(const fs::path &dir, const std::string &kind,
                       const std::function<void(json &, const fs::path &)> &edit)
{
  const fs::path from =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
  fs::copy(from, dir, fs::copy_options::recursive);
  auto index = json::parse(FileText(dir / "process-library.json"));
  for (const char *list : {"Entries3D", "Sections"})
  {
    for (auto &row : index.at(list))
    {
      const fs::path build = dir / row.at("name").get<std::string>();
      auto e = json::parse(FileText(build / "entry.json"));
      if (e.at("kind") != kind && e.at("state") != kind)
      {
        continue;
      }
      edit(e, build);
      WriteText(build / "entry.json", e.dump(1));
      row["entry_json_sha256"] = Sha256Hex(e.dump(1));
      WriteText(dir / "process-library.json", index.dump(1));
      return row.at("name");
    }
  }
  FAIL("no build of kind " << kind);
  return "";
}

StoreReadOptions DeveloperRead()
{
  StoreReadOptions options;
  options.developer = true;  // a test library (TEST-LIBRARY)
  options.check_npz_sha256 = true;
  return options;
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 cell read: JUNCTION-GAP and X1's empty form, version 1",
                 "[identificationv2][Serial]")
{
  const auto options = DeveloperRead();
  const auto store = temp_dir / "store";
  const auto flags = [](const json &f)
  { return [f](json &e, const fs::path &) { e["flags"] = f; }; };
  SECTION("every version-1 build read, its responses held, no flag")
  {
    fs::copy(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store", store,
             fs::copy_options::recursive);
    const auto index = ReadStoreIndex(store, options);
    for (const auto &row : index.rows)
    {
      const auto build = ReadStoredBuild(store, index, row, false, options);
      REQUIRE(!build.refusal);
      CHECK(!build.junction_gap);
      CHECK(build.stored.responses.size() ==
            (row.state == "BUILT" ? 3 * build.entry.at("slots").get<std::size_t>() : 0u));
    }
  }
  SECTION("a 3D entry flagged JUNCTION-GAP is read (SCH-R53) and the flag handed on")
  {
    const auto name =
        PlantEntry(store, "window-plain", flags(json::array({"JUNCTION-GAP"})));
    const auto index = ReadStoreIndex(store, options);
    for (const auto &row : index.rows)
    {
      const auto build = ReadStoredBuild(store, index, row, false, options);
      REQUIRE(!build.refusal);
      CHECK(build.junction_gap == (row.name == name));
    }
    auto json_only = options;  // the JSON-only read hands the flag on
    json_only.json_only = true;
    for (const auto &row : index.rows)
    {
      const auto build = ReadStoredBuild(store, index, row, false, json_only);
      CHECK(build.junction_gap == (row.name == name));
    }
  }
  for (const auto &[kind, f] :
       {std::pair<std::string, json>{"section", json::array({"JUNCTION-GAP"})},
        {"window-plain", json::array({"NARROW-GAP"})},
        {"window-plain", json::array({"JUNCTION-GAP", "JUNCTION-GAP"})},
        {"window-plain", json::array({"CLIPPED-BOX"})}})
  {
    DYNAMIC_SECTION("flags " << f.dump() << " on a " << kind << ": FIELD-TYPE")
    {
      const auto name = PlantEntry(store, kind, flags(f));
      CHECK(ReadStoreWords(store, options).at(name) == "REFUSED FIELD-TYPE");
    }
  }
  SECTION("X1's empty form (no box, no archive, slots 0 / 0): read; holding a level LEVELS")
  {
    for (const auto &[levels, word] : {std::pair<json, std::string>{json::array(), "READ"},
                                       {json::array({0.5}), "REFUSED LEVELS"}})
    {
      fs::remove_all(store);
      const auto name =
          PlantEntry(store, "NOT-BUILT",
                     [levels](json &e, const fs::path &build)
                     {
                       fs::remove(build / "entry.npz");
                       e["npz_sha256"] = nullptr;
                       e["box"] = {{"lo", json::array()}, {"hi", json::array()}};
                       e["slots"] = 0;
                       e["owned_slots"] = 0;
                       e["limit"]["levels_um"] = levels;
                     });
      CHECK(ReadStoreWords(store, options).at(name) == word);
    }
  }
}
