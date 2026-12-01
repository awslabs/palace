// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's seam bands of a key (r6 _near) against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2statement.hpp"

using namespace palace;

namespace
{

std::vector<double> Hexes(const nlohmann::json &j)
{
  std::vector<double> v;
  for (const auto &x : j)
  {
    v.push_back(std::strtod(x.at("hex").get<std::string>().c_str(), nullptr));
  }
  return v;
}

}  // namespace

TEST_CASE("IdentificationV2 statement seam bands of a key are r6's _near",
          "[identificationv2][Serial]")
{
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "statement" / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  // The pinned file read these keys under the guard of its last domain, the open chain's X.
  const identv2::Guard guard(std::strtod(
      doc.at("cases").at("open").at("X").at("hex").get<std::string>().c_str(), nullptr));
  for (const auto &row : doc.at("cases").at("near"))
  {
    auto opt = [](const nlohmann::json &j)
    {
      return j.is_null() ? std::optional<double>()
                         : std::strtod(j.at("hex").get<std::string>().c_str(), nullptr);
    };
    const auto x = [&](int k) { return *opt(row[k]); };
    CHECK(identv2::Near(guard, x(0), x(1), x(2), opt(row[3]), opt(row[4])) ==
          row[5].get<std::vector<std::string>>());
  }
}
