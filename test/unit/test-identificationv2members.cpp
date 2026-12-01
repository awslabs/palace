// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's plateau, in_span and owned against the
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

TEST_CASE("IdentificationV2 statement spans are plateau, in_span and owned's",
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
    const bool closed = (name == "loop");
    const identv2::Guard guard(
        std::strtod(c.at("X").at("hex").get<std::string>().c_str(), nullptr));
    const double T = std::strtod(c.at("T").at("hex").get<std::string>().c_str(), nullptr);
    const auto s = Hexes(c.at("s")), ab = Hexes(c.at("span_ab"));
    CHECK(identv2::Plateau(s, T, closed, 1.0, 3.0, 2 * 1.9) == Hexes(c.at("plateau")));
    const auto span = identv2::InSpan(guard, s, T, closed, ab[0], ab[1]);
    const auto own = identv2::Owned(guard, s, T, closed, ab[0], ab[1], true);
    const auto m = Hexes(c.at("span")), o = Hexes(c.at("own"));
    for (std::size_t i = 0; i < s.size(); i++)
    {
      CHECK(span.mask[i] == (m[i] != 0.0));
      CHECK(own.mask[i] == (o[i] != 0.0));
    }
    CHECK(span.pos == Hexes(c.at("span_pos")));
  }
}
