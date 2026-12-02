// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage A's concentration sum (ConcSum) against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <bit>
#include <cmath>
#include <cstdint>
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

TEST_CASE("IdentificationV2 statement concentration sum is conc_sum's",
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
    const auto s = Hexes(c.at("s")), phi = Hexes(c.at("phi")), w = Hexes(c.at("w"));
    const auto q = Hexes(c.at("q")), want = Hexes(c.at("conc"));
    const auto got = identv2::ConcSum(guard, s, phi, w, 2 * 1.9, name == "loop", T)(q);
    const auto pairwise = identv2::ConcSum(guard, s, phi, w, 2 * 1.9, name == "loop", T,
                                           identv2::SumOrder::kPairwise)(q);
    REQUIRE(got.size() == want.size());
    for (std::size_t k = 0; k < q.size(); k++)
    {
      CHECK(std::abs(got[k] - want[k]) <= 1e-14 * (1.0 + std::abs(want[k])));
      // numpy's order (shared commit S4): conc_sum's own value bit for bit at h = 2 R.
      CHECK(std::bit_cast<std::uint64_t>(pairwise[k]) ==
            std::bit_cast<std::uint64_t>(want[k]));
    }
  }
}
