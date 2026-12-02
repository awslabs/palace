// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's cell fractions (CellFrac) against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <array>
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

TEST_CASE("IdentificationV2 statement section stretches are the complement of the extents",
          "[identificationv2][Serial]")
{
  // section_stretches [10ah:1144-1167]: an open chain's gaps between the extents and its
  // ends; a loop's from the end of the extents reaching past each one to the next start (an
  // extent before the start taken modulo T); no extent: the open chain whole, the loop
  // none.
  const identv2::Guard guard(10.0);
  using Ext = std::vector<std::array<double, 2>>;
  CHECK(identv2::SectionStretches(guard, Ext{{1.0, 3.0}, {2.0, 4.0}, {6.0, 7.0}}, 10.0,
                                  false) == Ext{{0.0, 1.0}, {4.0, 6.0}, {7.0, 10.0}});
  CHECK(identv2::SectionStretches(guard, Ext{{-1.0, 2.0}, {5.0, 6.0}}, 10.0, true) ==
        Ext{{6.0, 9.0}, {12.0, 15.0}});
  CHECK(identv2::SectionStretches(guard, Ext{}, 10.0, false) == Ext{{0.0, 10.0}});
  CHECK(identv2::SectionStretches(guard, Ext{}, 10.0, true).empty());
}
