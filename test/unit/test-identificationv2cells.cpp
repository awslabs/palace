// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's cell fractions (CellFrac) against the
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

TEST_CASE("IdentificationV2 statement cell fractions are cell_frac's",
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
    const double T = std::strtod(c.at("T").at("hex").get<std::string>().c_str(), nullptr);
    const std::array<std::vector<double>, 2> cw = {Hexes(c.at("cw")[0]),
                                                   Hexes(c.at("cw")[1])};
    std::vector<std::uint8_t> pt;
    for (const double m : Hexes(c.at("mask")))
    {
      pt.push_back(m != 0.0);
    }
    const auto f =
        identv2::CellFrac(guard, Hexes(c.at("s")), cw, T, name == "loop", 1.0, 5.0, pt);
    CHECK(f.f == Hexes(c.at("cell_f")));
    CHECK(f.cen == Hexes(c.at("cell_cen")));
  }
}
