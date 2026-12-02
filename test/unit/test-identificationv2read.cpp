// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's tail class (TailClass) against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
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

TEST_CASE("IdentificationV2 statement tail classes are tail_class's",
          "[identificationv2][Serial]")
{
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "statement" / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  // The pinned file read these keys under the guard of its last domain, the open chain's X.
  const identv2::Guard guard(std::strtod(
      doc.at("cases").at("open").at("X").at("hex").get<std::string>().c_str(), nullptr));
  const std::vector<std::pair<std::string, identv2::TailCode>> names = {
      {"V90x", identv2::TailCode::kV90x},
      {"V45x", identv2::TailCode::kV45x},
      {"V90c", identv2::TailCode::kV90c},
      {"F2", identv2::TailCode::kF2},
      {"UNMEASURED", identv2::TailCode::kUnmeasured}};
  for (const auto &row : doc.at("cases").at("tail"))
  {
    std::vector<identv2::SubCluster> keys;
    for (const auto &k : row.at("keys"))
    {
      identv2::SubCluster sc;
      sc.kind = k.at("kind").get<std::string>()[0];
      sc.theta = std::strtod(k.at("theta").at("hex").get<std::string>().c_str(), nullptr);
      sc.L = std::strtod(k.at("L").at("hex").get<std::string>().c_str(), nullptr);
      sc.F_theta =
          std::strtod(k.at("F_theta").at("hex").get<std::string>().c_str(), nullptr);
      keys.push_back(sc);
    }
    const auto want = std::find_if(names.begin(), names.end(), [&](const auto &n)
                                   { return n.first == row.at("cls").get<std::string>(); });
    REQUIRE(want != names.end());
    CHECK(identv2::TailClass(guard, keys, true) == want->second);
  }
}

TEST_CASE("IdentificationV2 statement reads a null chain as a section with no keys",
          "[identificationv2][Serial]")
{
  // [10ah:605-611, 1251-1256]: a chain of no length reads no member and zero cells; every
  // point code 0 (SECTION) with theta, L and kR NaN, no band, no flag.
  const identv2::Guard guard(10.0);
  identv2::ReadingAtoms atoms;
  atoms.null = true;
  atoms.P = {1.0, 2.0, 1.0, 2.0};
  const auto res = identv2::StageB(guard, atoms, {}, true);
  CHECK(res.clusters.empty());
  CHECK((res.cells[0] == std::vector<double>{0.0, 0.0} && res.cells[1] == res.cells[0]));
  CHECK((res.loop_window.empty() && !res.loop_band && res.cons == 0.0));
  const std::vector<double> q{0.0, 0.5, 3.0};
  const auto r = identv2::Read(guard, res, q);
  for (std::size_t i = 0; i < q.size(); i++)
  {
    CHECK((r.code[i] == 0 && std::isnan(r.theta[i]) && std::isnan(r.L[i]) &&
           std::isnan(r.kR[i])));
    CHECK((r.nsub[i] == 0 && r.mask[i] == 0 && !r.band[i] && !r.coarse[i] && !r.poly[i]));
    CHECK((!r.tail[i] && r.tail_cls[i] == identv2::TailCode::kNone));
  }
}

TEST_CASE("IdentificationV2 statement read refuses a guard of another domain",
          "[identificationv2][Serial]")
{
  // [10ah:1251]: read() rebinds the guard to the classification's domain (_G.use(res));
  // the C++ Read takes the caller's guard and refuses one of another domain X.
  const identv2::Guard guard(10.0), other(11.0);
  identv2::ReadingAtoms atoms;
  atoms.null = true;
  atoms.P = {1.0, 2.0, 1.0, 2.0};
  const auto res = identv2::StageB(guard, atoms, {}, true);
  const std::vector<double> q{0.0, 0.5};
  CHECK(res.guard_X == 10.0);
  CHECK_NOTHROW(identv2::Read(guard, res, q));
  CHECK_THROWS_AS(identv2::Read(other, res, q), std::invalid_argument);
}
