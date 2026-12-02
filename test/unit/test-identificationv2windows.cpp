// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's seam bands of a key (r6 _near) against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "identificationv2statementio.hpp"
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

// A factor column of the per-chain compare: its last name part starts with 'F' (the part
// before '.none' for an optional's flags); '.off' and '.none' columns are discrete.
bool IsFactor(const std::string &name)
{
  const bool none = name.ends_with(".none");
  const std::string stem = none ? name.substr(0, name.size() - 5) : name;
  const std::string last =
      stem.substr(stem.rfind('.') == std::string::npos ? 0 : stem.rfind('.') + 1);
  return last.starts_with("F") && !none && !name.ends_with(".off");
}

// THE PER-CHAIN COMPARE (compare_chain_reading.py's rule; design note G13): every column of
// the asset present with its dtype and shape; discrete columns exact; a factor within 1e-9
// relative; any other float within tau; NaN where NaN. The names of the columns that
// differ.
std::vector<std::string> ColumnsDiffer(const identv2::io::Columns &ref,
                                       const identv2::io::Columns &got, double tau)
{
  std::vector<std::string> bad;
  for (const auto &[name, a] : ref)
  {
    const auto it = got.find(name);
    if (it == got.end() || it->second.descr != a.descr || it->second.shape != a.shape ||
        it->second.data.size() != a.data.size() ||
        (a.descr != "<f8" && it->second.data != a.data))
    {
      bad.push_back(name);
      continue;
    }
    const std::size_t n = (a.descr == "<f8") ? a.data.size() / sizeof(double) : 0;
    std::vector<double> x(n), y(n);
    std::memcpy(x.data(), a.data.data(), n * sizeof(double));
    std::memcpy(y.data(), it->second.data.data(), n * sizeof(double));
    for (std::size_t i = 0; i < n; i++)
    {
      const double lim =
          IsFactor(name) ? 1e-9 * std::max(std::abs(x[i]), std::abs(y[i])) : tau;
      if (!(x[i] == y[i] || (std::isnan(x[i]) && std::isnan(y[i])) ||
            std::abs(x[i] - y[i]) <= lim))
      {
        bad.push_back(name);
        break;
      }
    }
  }
  return bad;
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

TEST_CASE("IdentificationV2 statement stage B equals the per-chain asset",
          "[identificationv2][Serial]")
{
  // Design note 11.5, G13: STAGE B fed the pinned file's own stage-A arrays. The directory
  // PALACE_IDV2_STAGEB_ASSETS holds per set <set>-a (the stage-A asset) and <set>-r (the
  // per-chain asset), each an .npz or a directory of .npy files; PALACE_IDV2_STAGEB_SETS
  // names the sets (comma-separated; default map).
  const char *dir = std::getenv("PALACE_IDV2_STAGEB_ASSETS");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_STAGEB_ASSETS to a directory of statement assets to run it");
  }
  const char *sets_env = std::getenv("PALACE_IDV2_STAGEB_SETS");
  std::string sets = sets_env ? sets_env : "map";
  const auto path = [dir](const std::string &stem)
  {
    const auto npz = std::filesystem::path(dir) / (stem + ".npz");
    return std::filesystem::exists(npz) ? npz : std::filesystem::path(dir) / stem;
  };
  for (std::size_t p0 = 0; p0 < sets.size();)
  {
    const std::size_t p1 = std::min(sets.find(',', p0), sets.size());
    const std::string set = sets.substr(p0, p1 - p0);
    p0 = p1 + 1;
    auto in = identv2::io::StageAFromColumns(identv2::io::ReadColumns(path(set + "-a")));
    std::vector<identv2::ChainReading> out;
    for (auto &c : in)
    {
      const identv2::Guard guard(c.X);
      out.push_back(identv2::StageB(guard, std::move(c.atoms), c.others, c.metal_left));
    }
    const auto bad = ColumnsDiffer(identv2::io::ReadColumns(path(set + "-r")),
                                   identv2::io::ReadingColumns(out), 1e-7);
    INFO(set << ": " << out.size() << " chains; " << bad.size() << " columns differ"
             << (bad.empty() ? std::string() : ", the first " + bad.front()));
    CHECK(bad.empty());
  }
}
