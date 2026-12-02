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
#include "stageb-testing.hpp"

using namespace palace;
using identv2::stagebtest::ColumnsDiffer;
using identv2::stagebtest::ReadOfAsset;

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

std::filesystem::path StatementData()
{
  return std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
}

// A stage-A asset's chains through StageB, each with its own guard, as io::ReadingColumns.
// With flipped: every exact zero of the concentration C negated first and counted there.
identv2::io::Columns StageBColumns(const std::filesystem::path &asset, std::size_t &chains,
                                   std::size_t *flipped = nullptr)
{
  auto in = identv2::io::StageAFromColumns(identv2::io::ReadColumns(asset));
  std::vector<identv2::ChainReading> out;
  for (auto &c : in)
  {
    for (double &x : c.atoms.C)
    {
      if (flipped && x == 0.0)
      {
        x = -x;
        (*flipped)++;
      }
    }
    const identv2::Guard guard(c.X);
    out.push_back(identv2::StageB(guard, std::move(c.atoms), c.others, c.metal_left));
  }
  chains = out.size();
  return identv2::io::ReadingColumns(out);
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
    std::size_t chains = 0;
    const auto got = StageBColumns(path(set + "-a"), chains);
    const auto bad = ColumnsDiffer(identv2::io::ReadColumns(path(set + "-r")), got, 1e-7);
    INFO(set << ": " << chains << " chains; " << bad.size() << " columns differ"
             << (bad.empty() ? std::string() : ", the first " + bad.front()));
    CHECK(bad.empty());
  }
}

TEST_CASE("IdentificationV2 statement stage B equals the in-tree assets' readings",
          "[identificationv2][Serial]")
{
  // Ruling P2-R18 (review MAJOR-1), ALWAYS ON: the pinned file's own stage-A arrays of the
  // small asset (10 map chains, dump_chain_reading.py) and of stage B's fixture (those 10,
  // 5 more map cases and 36 attack chains, stageb_fixture.py) through StageB equal the
  // file's per-chain readings: discrete columns exact, factors within 1e-9 relative, keys
  // within 1e-7.
  for (const auto &[stem, want] :
       {std::pair<std::string, std::size_t>{"asset-small", 10},
        std::pair<std::string, std::size_t>{"stageb-fixture", 51}})
  {
    std::size_t chains = 0;
    const auto got = StageBColumns(StatementData() / (stem + "-a.npz"), chains);
    const auto ref = identv2::io::ReadColumns(StatementData() / (stem + "-r.npz"));
    const auto bad = ColumnsDiffer(ref, got, 1e-7);
    INFO(stem << ": " << chains << " chains, " << ref.size() << " columns; " << bad.size()
              << " differ" << (bad.empty() ? std::string() : ", the first " + bad.front()));
    CHECK(chains == want);
    CHECK(ref.size() == 114);
    CHECK(bad.empty());
  }
}

TEST_CASE("IdentificationV2 statement stage B reads no sign of a zero concentration",
          "[identificationv2][Serial]")
{
  // Ruling P2-R16: stage A's windowed concentration sums k1, k2 may differ from the full
  // form only in the sign of an exact zero. Stage B reads neither sum: it reads C =
  // degrees( ell max(0, |k1| - |k2|)) [10ah:673], made in stage A, by comparisons and
  // extrema only. With every exact zero of C negated, every column of the reading but C
  // itself is byte-equal (and C carries the negated zeros), and so is read() at the
  // fixture's points.
  for (const std::string stem : {"asset-small", "stageb-fixture"})
  {
    std::size_t chains = 0, flipped = 0;
    const auto path = StatementData() / (stem + "-a.npz");
    const auto a = StageBColumns(path, chains), b = StageBColumns(path, chains, &flipped);
    std::vector<std::string> bad;
    for (const auto &[name, col] : a)
    {
      const auto it = b.find(name);
      if (name != "C" && (it == b.end() || it->second.descr != col.descr ||
                          it->second.shape != col.shape || it->second.data != col.data))
      {
        bad.push_back(name);
      }
    }
    INFO(stem << ": " << flipped << " zeros of C negated; " << bad.size()
              << " columns differ" << (bad.empty() ? std::string() : ", " + bad.front()));
    CHECK(flipped > 0);
    CHECK(a.at("C").data != b.at("C").data);
    CHECK(bad.empty());
  }
  // read() at the fixture's points, the same zeros negated: every per-point field
  // byte-equal.
  std::size_t chains = 0, flipped = 0;
  const auto flip = [&flipped](identv2::ReadingAtoms &at)
  {
    for (double &x : at.C)
    {
      flipped += (x == 0.0) ? 1 : 0;
      x = (x == 0.0) ? -x : x;
    }
  };
  const auto a = StatementData() / "stageb-fixture-a.npz",
             q = StatementData() / "stageb-fixture-q.npz";
  const auto plain = ReadOfAsset(a, q, chains),
             negated = ReadOfAsset(a, q, chains, nullptr, flip);
  std::vector<std::string> bad;
  for (const auto &[name, col] : plain)
  {
    if (!negated.contains(name) || negated.at(name).data != col.data)
    {
      bad.push_back(name);
    }
  }
  INFO("read(): " << flipped << " zeros of C negated; " << bad.size() << " fields differ");
  CHECK(flipped > 0);
  CHECK(bad.empty());
}
