// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// Identification v2, package P6, lane P6a, commit a1: THE PRODUCT'S FRAME FUNCTION AND THE
// K RECORD (design note 7.5, 7.6 (a), (f); tests L14 as ruled; rulings ME-R41 (3), P6-R54,
// P6-R74, P6-R76 Q5, P6-R78: rule F1 made exact, FRAME-F1X). THE SHARED FRAME FIXTURE
// test/data/identificationv2/frame/cases.json (written by
// test/identificationv2/frame/make_frame.py with the library builder's own code and read by
// devcut's Python test alike): the candidate, its ties, the axis, M, the box and its
// corners BIT FOR BIT; CR-SUM against math.fsum; the eight plane images give one box.
#include <algorithm>
#include <array>
#include <bit>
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

bool Bits(double a, double b)
{
  return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// One fixture case's inputs: the pieces (x0, y0, x1, y1 each), labels, O, chord, R, S.
struct FrameCase
{
  std::vector<double> ab;
  std::vector<std::uint8_t> lab;
  std::array<double, 2> O;
  std::array<double, 4> chord;
  double R;
  std::vector<std::vector<std::array<double, 2>>> S;
};

FrameCase CaseOf(const nlohmann::json &c)
{
  FrameCase f{{},
              c.at("lab").get<std::vector<std::uint8_t>>(),
              c.at("O").get<std::array<double, 2>>(),
              c.at("chord").get<std::array<double, 4>>(),
              c.at("R_um").get<double>(),
              Polylines(c.at("S"))};
  for (const auto &p : c.at("ab"))
  {
    for (const auto &x : p)
    {
      f.ab.push_back(x.get<double>());
    }
  }
  return f;
}

// The plane image g = (quarter turn)^k o (mirror x -> -x)^s of a point, and its inverse.
std::array<double, 2> Image(int k, bool s, std::array<double, 2> p)
{
  p[0] = s ? -p[0] : p[0];
  for (int i = 0; i < k; i++)
  {
    p = {-p[1], p[0]};
  }
  return p;
}
std::array<double, 2> Back(int k, bool s, std::array<double, 2> p)
{
  for (int i = 0; i < k; i++)
  {
    p = {p[1], -p[0]};
  }
  p[0] = s ? -p[0] : p[0];
  return p;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 keys THE FRAME FIXTURE: FrameF1 and the K record's box BIT FOR BIT "
    "with the builder's twin (L14, 7.6 (f), P6-R76 Q5, P6-R78)",
    "[identificationv2][Serial]")
{
  const nlohmann::json fixture = ReadFrameFixture();
  REQUIRE(fixture.at("schema") == "p6a-frame-fixture-2");
  REQUIRE(fixture.at("cases").size() == 13);
  for (const auto &c : fixture.at("cases"))
  {
    INFO(c.at("name").get<std::string>());
    const FrameCase in = CaseOf(c);
    const auto &e = c.at("expected");
    const FrameChoice f = FrameF1(in.ab, in.lab, in.O, in.chord, in.R);
    CHECK(f.candidate == e.at("candidate").get<int>());
    CHECK(f.ties == e.at("ties").get<int>());
    CHECK(f.axes == e.at("axes").get<int>());
    CHECK(f.layout_axis == (e.at("axis") == "layout"));
    if (f.layout_axis)
    {
      const auto axis = e.at("axis_e1").get<std::array<double, 2>>();
      CHECK((Bits(f.axis[0], axis[0]) && Bits(f.axis[1], axis[1])));
    }
    const auto M = e.at("M").get<std::array<double, 4>>();
    const KRecord k = KRecordOf(in.S, in.O, f.M, in.R);
    const auto box = e.at("box").get<std::array<double, 4>>();
    const auto corners = e.at("corners").get<std::array<double, 8>>();
    for (int i = 0; i < 4; i++)
    {
      CHECK(Bits(f.M[i], M[i]));
      CHECK(Bits(k.box[i], box[i]));
    }
    for (int i = 0; i < 8; i++)
    {
      CHECK(Bits(k.corners[i], corners[i]));
    }
    CHECK(Bits(k.w_um, e.at("w").get<double>()));
    CHECK(k.frame_O == in.O);
    CHECK(k.frame_M == f.M);
  }
  // CR-SUM against math.fsum's correctly rounded sums, bit for bit.
  for (const auto &s : fixture.at("sums"))
  {
    CHECK(
        Bits(CrSum(s.at("terms").get<std::vector<double>>()), s.at("crsum").get<double>()));
  }
}

TEST_CASE(
    "IdentificationV2 keys THE FRAME UNDER THE 8 PLANE IMAGES: the same box, to the bit "
    "(FRAME-F1X 7, P6-R78 (2))",
    "[identificationv2][Serial]")
{
  // Each image maps the pieces, O, the chord's rows and S exactly; a mirror reverses every
  // piece and polyline (the metal stays on the left). The box's corners mapped back: one
  // set. A case on a bin edge (mirror_exception, FRAME-F1X 7 (f)): its 4 turns only.
  for (const auto &c : ReadFrameFixture().at("cases"))
  {
    INFO(c.at("name").get<std::string>());
    const FrameCase in = CaseOf(c);
    std::vector<std::array<double, 2>> ref;
    for (int s = 0; s < (c.value("mirror_exception", false) ? 1 : 2); s++)
    {
      for (int k = 0; k < 4; k++)
      {
        FrameCase g = in;
        for (std::size_t p = 0; 4 * p < in.ab.size(); p++)
        {
          auto a = Image(k, s, {in.ab[4 * p], in.ab[4 * p + 1]}),
               b = Image(k, s, {in.ab[4 * p + 2], in.ab[4 * p + 3]});
          if (s)
          {
            std::swap(a, b);
          }
          g.ab[4 * p] = a[0], g.ab[4 * p + 1] = a[1], g.ab[4 * p + 2] = b[0],
                   g.ab[4 * p + 3] = b[1];
        }
        g.O = Image(k, s, in.O);
        const auto r0 = Image(k, s, {in.chord[0], in.chord[1]}),
                   r1 = Image(k, s, {in.chord[2], in.chord[3]});
        g.chord = {r0[0], r0[1], r1[0], r1[1]};
        for (auto &poly : g.S)
        {
          for (auto &q : poly)
          {
            q = Image(k, s, q);
          }
          if (s)
          {
            std::reverse(poly.begin(), poly.end());
          }
        }
        const KRecord kr =
            KRecordOf(g.S, g.O, FrameF1(g.ab, g.lab, g.O, g.chord, g.R).M, g.R);
        std::vector<std::array<double, 2>> back;
        for (int j = 0; j < 4; j++)
        {
          back.push_back(Back(k, s, {kr.corners[2 * j], kr.corners[2 * j + 1]}));
        }
        std::sort(back.begin(), back.end());
        ref = ref.empty() ? back : ref;
        for (int j = 0; j < 4; j++)
        {
          CHECK((Bits(back[j][0], ref[j][0]) && Bits(back[j][1], ref[j][1])));
        }
      }
    }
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
