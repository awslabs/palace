// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// Identification v2, package P6, lane P6a, commit a1: THE PRODUCT'S FRAME FUNCTION AND THE
// K RECORD (design note 7.5, 7.6 (a), (f); tests L14 as ruled; rulings ME-R41 (3), P6-R54,
// P6-R74, P6-R76 Q5). THE SHARED FRAME FIXTURE test/data/identificationv2/frame/cases.json
// (written by test/identificationv2/frame/make_frame.py with the library builder's own code
// and read by devcut's Python test alike): the chosen candidate and its ties exactly, M to
// 1e-12, the box (x0, x1, y0, y1, w) BIT FOR BIT, the corners to 1e-9 um.
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2keys.hpp"

using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

nlohmann::json ReadFrameFixture()
{
  std::ifstream in(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "frame" /
                   "cases.json");
  REQUIRE(in.good());
  return nlohmann::json::parse(in);
}

std::vector<std::vector<std::array<double, 2>>> Polylines(const nlohmann::json &S)
{
  std::vector<std::vector<std::array<double, 2>>> out;
  for (const auto &s : S)
  {
    auto &poly = out.emplace_back();
    for (const auto &n : s)
    {
      poly.push_back({n[0].get<double>(), n[1].get<double>()});
    }
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 keys THE FRAME FIXTURE F1-F5, A1, A2: FrameF1 and the box "
          "(L14, 7.6 (f))",
          "[identificationv2][Serial]")
{
  const nlohmann::json fixture = ReadFrameFixture();
  REQUIRE(fixture.at("schema") == "p6a-frame-fixture-1");
  REQUIRE(fixture.at("cases").size() == 7);
  for (const auto &c : fixture.at("cases"))
  {
    INFO(c.at("name").get<std::string>());
    std::vector<double> ab;
    for (const auto &p : c.at("ab"))
    {
      for (const auto &x : p)
      {
        ab.push_back(x.get<double>());
      }
    }
    const auto lab = c.at("lab").get<std::vector<std::uint8_t>>();
    const auto O = c.at("O").get<std::array<double, 2>>();
    const auto chord = c.at("chord").get<std::array<double, 4>>();
    const double R = c.at("R_um").get<double>();
    const auto &e = c.at("expected");
    const FrameChoice f = FrameF1(ab, lab, O, chord, R);
    CHECK(f.candidate == e.at("candidate").get<int>());
    CHECK(f.ties == e.at("ties").get<int>());
    CHECK(f.layout_axis == (e.at("axis") == "layout"));
    if (f.layout_axis)
    {
      CHECK(f.phi == e.at("phi").get<double>());
    }
    const auto M = e.at("M").get<std::array<double, 4>>();
    for (int i = 0; i < 4; i++)
    {
      CHECK(std::abs(f.M[i] - M[i]) <= 1e-12);
    }
    const KRecord k = KRecordOf(Polylines(c.at("S")), O, f.M, R);
    const auto box = e.at("box").get<std::array<double, 4>>();
    for (int i = 0; i < 4; i++)
    {
      CHECK(k.box[i] == box[i]);
    }
    CHECK(k.w_um == e.at("w").get<double>());
    const auto corners = e.at("corners").get<std::array<double, 8>>();
    for (int i = 0; i < 8; i++)
    {
      CHECK(std::abs(k.corners[i] - corners[i]) <= 1e-9);
    }
    CHECK(k.frame_O == O);
    CHECK(k.frame_M == f.M);
  }
}

TEST_CASE("IdentificationV2 keys THE K RECORD: one mode count, the file's cause code, the "
          "box's corners in S0's order (L14, ME-R41 (3))",
          "[identificationv2][Serial]")
{
  // A claim of one segment along e1 of a frame turned by a quarter: the box about it, the
  // corners O + x e1 + y e2 in the order (x0, y0), (x0, y1), (x1, y0), (x1, y1).
  const std::array<double, 2> O = {10.0, -4.0};
  const std::array<double, 4> M = {0.0, 1.0, -1.0, 0.0};
  const KRecord k = KRecordOf({{{10.0, -4.0}, {10.0, 1.0}}, {{10.0, 1.0}}}, O, M, 2.0);
  CHECK(k.K == kOneModeCount);
  CHECK(k.K == 160);
  CHECK(k.cause == KCause::kUndecided);
  CHECK(FileKCause(k.cause) == 4);
  CHECK(FileKCause(KCause::kNone) == 0);
  const double g0 = 3.0 * 2.0 + 2.68,
               g = g0 + 1.9;  // the box's growth, in the code's order
  CHECK(k.box[0] == (0.0 - g0) - 1.9);
  CHECK(k.box[1] == (5.0 + g0) + 1.9);
  CHECK(k.box[2] == (0.0 - g0) - 1.9);
  CHECK(k.box[3] == (0.0 + g0) + 1.9);
  const double want[8] = {10.0 + g, -4.0 - g, 10.0 - g, -4.0 - g,
                          10.0 + g, 1.0 + g,  10.0 - g, 1.0 + g};
  for (int i = 0; i < 8; i++)
  {
    CHECK(std::abs(k.corners[i] - want[i]) <= 1e-12);
  }
  // A claim with no segment longer than 1e-9 um has no box: refused by name.
  CHECK_THROWS_AS(KRecordOf({{{1.0, 1.0}, {1.0, 1.0}}}, O, M, 2.0), std::invalid_argument);
}
