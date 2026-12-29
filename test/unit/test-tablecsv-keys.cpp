// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2maxwellruncheck.hpp"
#include "models/identificationv2sha256.hpp"
#include "utils/tablecsv.hpp"

namespace palace
{
namespace
{

// True when strtod reads a number at the start of WORD (a reader that infers a column's
// type can take the word for a number, or crash on it as pandas' read_csv does).
bool BeginsWithANumber(const std::string &word)
{
  char *end = nullptr;
  std::strtod(word.c_str(), &end);
  return end != word.c_str();
}

// The fixture's pairs (the bare word, the word as written): test/data/csv-keys/words.txt,
// also read by examples/surface_response_library/keys/tests/test_written_keys.py.
std::vector<std::pair<std::string, std::string>> FixtureWords()
{
  std::ifstream in(std::string(PALACE_TEST_DATA_DIR) + "/csv-keys/words.txt");
  std::vector<std::pair<std::string, std::string>> words;
  for (std::string bare, written; in >> bare;)
  {
    if (bare.starts_with("#"))
    {
      std::getline(in, written);
      continue;
    }
    in >> written;
    words.emplace_back(bare, written);
  }
  return words;
}

}  // namespace

TEST_CASE("CsvKey writes each full SHA-256 digest of a cell as sha256:<digits>",
          "[tablecsv][Serial]")
{
  const auto words = FixtureWords();
  REQUIRE(words.size() == 8);
  for (const auto &[bare, written] : words)
  {
    INFO("bare word " << bare);
    CHECK(CsvKey(bare) == written);
  }
  const std::string a = words[0].first;
  CHECK(CsvKey("") == "");
  CHECK(CsvKey(a.substr(0, 63)) == a.substr(0, 63));  // not a full digest
  CHECK(CsvKey(a + "0") == a + "0");
  std::string upper = a;
  upper[3] = 'E';
  CHECK(CsvKey(upper) == upper);  // our digests are lowercase
  CHECK(CsvKey(a + "+") == "sha256:" + a + "+");
  CHECK(CsvKey("+" + a) == "+sha256:" + a);
}

TEST_CASE("CsvKey: no written digest begins with a number", "[tablecsv][Serial]")
{
  // The digests of 0 ... 99,999: bare, every one that begins with a decimal digit begins
  // with a number, and about 6 % begin digits-e-digits (the form that crashes pandas).
  int bare_numbers = 0, bare_exponents = 0;
  for (int i = 0; i < 100000; i++)
  {
    const std::string key = identv2::StationSha256Hex(std::to_string(i));
    REQUIRE(key.size() == 64);
    bare_numbers += BeginsWithANumber(key);
    const auto e = key.find_first_not_of("0123456789");
    bare_exponents += (e > 0 && e + 1 < key.size() && key[e] == 'e' && key[e + 1] >= '0' &&
                       key[e + 1] <= '9');
    const std::string written = CsvKey(key);
    REQUIRE(written == "sha256:" + key);
    REQUIRE(!BeginsWithANumber(written));
  }
  CHECK(bare_numbers > 50000);
  CHECK(bare_exponents > 4000);
}

TEST_CASE_METHOD(test::PerRankTempDir,
                 "The per-run table of the Maxwell runs writes its keys as sha256:<digits>",
                 "[tablecsv][identificationv2][Serial]")
{
  const auto path = temp_dir / "surface-response-maxwell-runs.csv";
  const auto words = FixtureWords();
  std::vector<identv2::MaxwellRunCheck> rows(2);
  rows[0].key = words[0].first;  // a digest that crashes pandas when bare
  std::vector<identv2::SourceRawEnergies> sources(1);
  identv2::WriteMaxwellRunChecks(path.string(), rows, sources);
  std::ifstream in(path);
  std::vector<std::string> keys;
  std::size_t column = 0;
  for (std::string line; std::getline(in, line);)
  {
    std::vector<std::string> cells;
    for (std::size_t start = 0, end = 0; end != std::string::npos; start = end + 1)
    {
      end = line.find(',', start);
      const auto cell = line.substr(start, end == std::string::npos ? end : end - start);
      const auto first = cell.find_first_not_of(' ');  // a text cell is padded
      cells.push_back(first == std::string::npos ? std::string() : cell.substr(first));
    }
    if (keys.empty() && column == 0)
    {
      column = static_cast<std::size_t>(std::find(cells.begin(), cells.end(), "key") -
                                        cells.begin());
      REQUIRE(column < cells.size());
      keys.push_back(cells[column]);
      continue;
    }
    keys.push_back(cells.at(column));
  }
  CHECK(keys == std::vector<std::string>{"key", words[0].second, "-"});
}

}  // namespace palace
