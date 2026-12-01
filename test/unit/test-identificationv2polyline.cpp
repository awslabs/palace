// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage A's polyline: r6 _prep (PrepareChain) against the
// pinned file's own (kernel-cases.json, dump_constants.py).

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

TEST_CASE("IdentificationV2 statement prepares a chain as r6's _prep",
          "[identificationv2][Serial]")
{
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "statement" / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  for (const std::string name : {"loop", "open"})
  {
    INFO(name);
    const auto &c = doc.at("cases").at(name);
    const identv2::Guard guard(
        std::strtod(c.at("X").at("hex").get<std::string>().c_str(), nullptr));
    const auto P =
        identv2::PrepareChain(guard, Hexes(c.at("P_in")), name == "loop", 1e-4 * 1.9);
    CHECK(P.P == Hexes(c.at("P")));
    CHECK(P.s == Hexes(c.at("s")));
    CHECK(P.c == Hexes(c.at("c")));
    CHECK(P.phi == Hexes(c.at("phi")));
  }
}
