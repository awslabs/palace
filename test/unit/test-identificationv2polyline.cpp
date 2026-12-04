// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage A's polyline: r6 _prep (PrepareChain) against the
// pinned file's own (kernel-cases.json, dump_constants.py); the collapse with its guarded
// half turn, the null chain and the MC1 record: the pinned file's own tests that read stage
// A (test_classify_r10a_h.py, design note G2) and round 19h's ruling R19H-R1.

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numbers>
#include <set>
#include <span>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2statement.hpp"

namespace palace::identv2
{

// record [10ah:952-985], defined in identificationv2polyline.cpp (stage A's; the shared
// statement.hpp declares only the functions that cross stages).
ChordRecord Record(const Guard &guard, std::span<const double> phi,
                   std::span<const double> c, bool closed, const StatementDefaults &p,
                   std::span<const std::uint8_t> isV, std::span<const double> Fi,
                   std::span<const double> Fo);

}  // namespace palace::identv2

using namespace palace;

namespace
{

// The suite's chip offset (test_classify_r10a_h.py OFF): the guard of a chip-sized X.
constexpr double kOffX = 5123.4567, kOffY = -3210.9876;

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

TEST_CASE("IdentificationV2 statement prepares a chain as r6's _prep",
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
    const auto P =
        identv2::PrepareChain(guard, Hexes(c.at("P_in")), name == "loop", 1e-4 * 1.9);
    CHECK(P.P == Hexes(c.at("P")));
    // s by the one sum rule of round 19i (each prefix correctly rounded): within 4 ulps of
    // the 19h file's running sum, the data's (R19I-R4)
    const auto s19h = Hexes(c.at("s"));
    REQUIRE(P.s.size() == s19h.size());
    for (std::size_t i = 0; i < s19h.size(); i++)
    {
      CHECK(std::abs(P.s[i] - s19h[i]) <=
            4 * std::numeric_limits<double>::epsilon() * s19h[i]);
    }
    CHECK(P.c == Hexes(c.at("c")));
    CHECK(P.phi == Hexes(c.at("phi")));
  }
}

namespace
{

double MaxAbs(std::span<const double> P)
{
  double x = 0.0;
  for (const double v : P)
  {
    x = std::max(x, std::abs(v));
  }
  return x;
}

// The rows of P (x, y) in reverse order.
std::vector<double> Reversed(std::span<const double> P)
{
  std::vector<double> Q;
  for (std::size_t k = P.size() / 2; k-- > 0;)
  {
    Q.insert(Q.end(), {P[2 * k], P[2 * k + 1]});
  }
  return Q;
}

// _uturn(sense) of test_classify_r10a_h.py: an open strip end, an arm of 6 R, a U-turn of
// radius 0.4 R in 64 chords (each < R / 32; np.linspace's angles), an arm back, at OFF.
std::vector<double> UTurn(double sense)
{
  const double R = 1.9, r = 0.4 * R, arm = 6.0 * R, pi = std::numbers::pi;
  std::vector<double> P = {0.0, 0.0};
  for (int k = 0; k <= 64; k++)
  {
    const double t = (k == 64) ? pi / 2 : static_cast<double>(k) * (pi / 64) + (-pi / 2);
    P.insert(P.end(), {arm + r * std::cos(t), sense * (r + r * std::sin(t))});
  }
  P.insert(P.end(), {0.0, sense * 2 * r});
  for (std::size_t i = 0; i < P.size(); i += 2)
  {
    P[i] += kOffX;
    P[i + 1] += kOffY;
  }
  return P;
}

}  // namespace

TEST_CASE("IdentificationV2 statement a U-turn of short chords reads no fold either way",
          "[identificationv2][Serial]")
{
  // test_classify_r10a_h.py r1_collapsed_half_turn_reads_alike_both_ways (R19H.A-1): as
  // drawn, mirrored, reversed and both: no S-FOLD; the node turnings sum to +-180 deg.
  for (const double sense : {1.0, -1.0})
  {
    for (const bool reversed : {false, true})
    {
      INFO("sense " << sense << " reversed " << reversed);
      const auto P = reversed ? Reversed(UTurn(sense)) : UTurn(sense);
      const identv2::Guard guard(MaxAbs(P));
      const auto atoms = identv2::StageA(guard, {P, false, true});
      CHECK(atoms.folds.empty());
      double turn = 0.0;
      for (const double x : atoms.phi)
      {
        turn += x;
      }
      CHECK(std::abs(turn - sense * (reversed ? -1.0 : 1.0) * std::numbers::pi) < 1e-9);
    }
  }
}

TEST_CASE(
    "IdentificationV2 statement a collapsed 180-degree turn takes the raw turning's side",
    "[identificationv2][Serial]")
{
  // Round 19h's ruling R19H-R1 [10ah:250; Gh:210-231]: a needle end (an arm of 6 R, a
  // U-turn of three chords of R / 380, an arm back) collapses to its head, which turns by
  // the direction change across the run: exactly 180 deg, read +pi or -pi by the RAW
  // turning's side, so the drawn, mirrored, reversed and mirrored-reversed readings turn by
  // +pi, -pi, -pi and +pi; none reads a fold.
  const double r = 0.005, A = 6.0 * 1.9, pi = std::numbers::pi;
  for (const double sense : {1.0, -1.0})
  {
    for (const bool reversed : {false, true})
    {
      INFO("sense " << sense << " reversed " << reversed);
      std::vector<double> P = {kOffX, kOffY, A + kOffX, kOffY};
      for (const double th : {pi / 3, 2 * pi / 3, pi})
      {
        P.insert(P.end(),
                 {A + r * std::sin(th) + kOffX, sense * (r - r * std::cos(th)) + kOffY});
      }
      P.insert(P.end(), {kOffX, sense * 2 * r + kOffY});
      P = reversed ? Reversed(P) : P;
      const identv2::Guard guard(MaxAbs(P));
      const auto atoms = identv2::StageA(guard, {P, false, true});
      REQUIRE(atoms.phi.size() == 3);
      CHECK(atoms.phi[1] == sense * (reversed ? -1.0 : 1.0) * pi);
      CHECK(atoms.folds.empty());
      REQUIRE(atoms.keep_map);
      CHECK(*atoms.keep_map == std::vector<std::size_t>{0, 1, 1, 1, 1});
    }
  }
}

TEST_CASE("IdentificationV2 statement a chain of no length reads the null atoms",
          "[identificationv2][Serial]")
{
  // [10ah:605-611]: every node within tau_id R of the first: no length, no record.
  const std::vector<double> P = {kOffX, kOffY, kOffX + 1e-6, kOffY, kOffX, kOffY + 1e-6};
  const identv2::Guard guard(MaxAbs(P));
  const auto atoms = identv2::StageA(guard, {P, false, true});
  CHECK(atoms.null);
  CHECK(atoms.T == 0.0);
  CHECK(atoms.m_in == 2);
  REQUIRE(atoms.record.sag.size() == 2);
  CHECK((std::isnan(atoms.record.sag[0]) && std::isnan(atoms.record.sag[1])));
  CHECK(atoms.record.b.empty());
  CHECK(atoms.st.empty());
}

TEST_CASE("IdentificationV2 statement record's joint third holds under one-ulp moves",
          "[identificationv2][Serial]")
{
  // test_classify_r10a_h.py joint_third_under_one_ulp_moves: turnings [0, x, pi/2, x, 0] on
  // four chords of R, x = pi/6 and one ulp either side: node 2 is a BEND JOINT each time
  // (10a:870:50's third decided within its guard; the plain form flips).
  const identv2::Guard guard(MaxAbs(std::vector<double>{kOffX, kOffY}));
  const std::vector<double> c(4, 1.9);
  const std::vector<std::uint8_t> isV(5, 0);
  const auto F = identv2::FIo(c, false, 5);
  const double x0 = std::numbers::pi / 6;
  for (const double x : {std::nextafter(x0, -1.0), x0, std::nextafter(x0, 1.0)})
  {
    const std::vector<double> phi = {0.0, x, std::numbers::pi / 2, x, 0.0};
    const auto rec = identv2::Record(guard, phi, c, false, identv2::kStatementDefaults, isV,
                                     F.in, F.out);
    REQUIRE(rec.joint.size() == 5);
    CHECK(rec.joint[2] == 1.0);
  }
}
