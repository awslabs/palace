// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage A's polyline: r6 _prep (PrepareChain) against the
// pinned file's own (kernel-cases.json, dump_constants.py); the collapse with its guarded
// half turn, the null chain and the MC1 record: the pinned file's own tests that read stage
// A (test_classify_r10a_h.py, design note G2) and round 19h's ruling R19H-R1; the twins of
// round 19i's proof cases of test_classify_r10a_i.py that read the collapse, NTN and the
// loop's reading (with their shapes: Poly, Needle, Rrect).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "identificationv2polylines.hpp"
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
using identv2::polylines::kOffX;
using identv2::polylines::kOffY;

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

namespace
{

constexpr double kR = identv2::kRStatementUm;
using identv2::polylines::Corner;
using identv2::polylines::Moved;
using identv2::polylines::Poly;
using identv2::polylines::Rrect;

// The first node nearest to (x0, y0).
std::size_t Nearest(std::span<const double> P, double x0, double y0)
{
  std::size_t k = 0;
  for (std::size_t i = 1; i < P.size() / 2; i++)
  {
    if (std::hypot(P[2 * i] - x0, P[2 * i + 1] - y0) <
        std::hypot(P[2 * k] - x0, P[2 * k + 1] - y0))
    {
      k = i;
    }
  }
  return k;
}

// test_classify_r10a_i.py _needle(kind, place, ang): a 5-nm zero-width spike (A-B-A) on a
// straight edge, at a 135-deg vertex or at the middle of a strip end, turned by ang deg and
// moved to place.
std::vector<double> Needle(const std::string &kind, Corner place, double ang)
{
  std::vector<double> P;
  std::size_t k = 0;
  if (kind == "edge")
  {
    P = Poly({{-15 * kR, 0.0}, {15 * kR, 0.0}}, false);
    k = P.size() / 4;
  }
  else if (kind == "vertex")
  {
    const double t = 135.0 * (std::numbers::pi / 180.0);
    P = Poly({{-15 * kR, 0.0}, {0.0, 0.0}, {15 * kR * std::cos(t), 15 * kR * std::sin(t)}},
             false);
    k = Nearest(P, 0.0, 0.0);
  }
  else
  {
    P = Poly({{-15 * kR, 4 * kR}, {0.0, 4 * kR}, {0.0, 0.0}, {-15 * kR, 0.0}}, false);
    k = Nearest(P, 0.0, 2 * kR);
  }
  const Corner tip = (kind == "end") ? Corner{P[2 * k] + 5e-3, P[2 * k + 1]}
                                     : Corner{P[2 * k], P[2 * k + 1] + 5e-3};
  std::vector<double> Q(P.begin(), P.begin() + 2 * (k + 1));
  Q.insert(Q.end(), {tip[0], tip[1]});
  Q.insert(Q.end(), P.begin() + 2 * k, P.end());
  const double c = std::cos(ang * (std::numbers::pi / 180.0));
  const double s = std::sin(ang * (std::numbers::pi / 180.0));
  for (std::size_t i = 0; i < Q.size(); i += 2)
  {
    const double x = Q[i], y = Q[i + 1];
    Q[i] = x * c - y * s + place[0];
    Q[i + 1] = x * s + y * c + place[1];
  }
  return Q;
}

std::vector<double> MirroredX(std::vector<double> P)
{
  for (std::size_t i = 0; i < P.size(); i += 2)
  {
    P[i] = -P[i];
  }
  return P;
}

// The arclength stations q = 0.037 R, + 0.1 R, ... below T of a polyline (the test's cum).
std::vector<double> Stations(std::span<const double> P, bool closed)
{
  const std::size_t n = P.size() / 2;
  double T = 0.0;
  for (std::size_t i = 0; i + (closed ? 0 : 1) < n; i++)
  {
    const std::size_t j = (i + 1) % n;
    T += std::hypot(P[2 * j] - P[2 * i], P[2 * j + 1] - P[2 * i + 1]);
  }
  std::vector<double> q;
  for (std::size_t i = 0; 0.037 * kR + i * (0.1 * kR) < T - 1e-9; i++)
  {
    q.push_back(0.037 * kR + i * (0.1 * kR));
  }
  return q;
}

// suite_read's at(q) of one chain.
identv2::PointReading ReadAt(const std::vector<double> &P, bool closed,
                             std::span<const double> q, bool metal_left = true)
{
  const auto readings = identv2::Classify({{{P, closed, metal_left}}, {}, 0.0});
  return identv2::Read(identv2::Guard(MaxAbs(P)), readings.front(), q);
}

}  // namespace

TEST_CASE("IdentificationV2 statement needles do not fold", "[identificationv2][Serial]")
{
  // Proof case 6, test_classify_r10a_i.py test_needles_do_not_fold (round 19i's C:NW,
  // R19I-R6; D:midc, R19I-R7): a 5-nm spike on an edge, at a vertex and at a strip end, at
  // four places and turns, as drawn, reversed, mirrored and both: 48 readings, no S-FOLD.
  const std::array<std::pair<Corner, double>, 4> places = {{{{kOffX, kOffY}, 0.0},
                                                            {{kOffX, kOffY}, 37.0},
                                                            {{35.0, 22.0}, 0.0},
                                                            {{4200.0, -3100.0}, 23.7}}};
  std::size_t readings = 0, folds = 0;
  for (const std::string kind : {"edge", "vertex", "end"})
  {
    for (const auto &[place, ang] : places)
    {
      const auto P = Needle(kind, place, ang);
      const std::array<std::pair<std::vector<double>, bool>, 4> variants = {
          {{P, true},
           {Reversed(P), false},
           {MirroredX(P), false},
           {Reversed(MirroredX(P)), true}}};
      for (const auto &[Q, ml] : variants)
      {
        INFO(kind << " at " << place[0] << ", " << place[1] << " turned " << ang);
        const identv2::Guard guard(MaxAbs(Q));
        const auto atoms = identv2::StageA(guard, {Q, false, ml});
        CHECK(atoms.folds.empty());
        readings++;
        folds += atoms.folds.size();
      }
    }
  }
  CHECK(readings == 48);
  CHECK(folds == 0);
}

TEST_CASE("IdentificationV2 statement strip ends of 50 to 1 nm do not fold",
          "[identificationv2][Serial]")
{
  // Proof case 7, test_classify_r10a_i.py test_strip_ends_of_50_to_1_nm_do_not_fold
  // (round 19i's CRa, R19I-R22: the crumple test by the run's own arc at every chord
  // length): a strip end of width w, as drawn, reversed and mirrored: no S-FOLD.
  for (const double w : {50e-3, 20e-3, 10e-3, 5e-3, 2e-3, 1e-3})
  {
    auto P = Poly({{-20 * kR, w}, {0.0, w}, {0.0, 0.0}, {-20 * kR, 0.0}}, false);
    for (std::size_t i = 0; i < P.size(); i += 2)
    {
      P[i] += kOffX;
      P[i + 1] += kOffY;
    }
    const std::array<std::pair<std::vector<double>, bool>, 3> variants = {
        {{P, true}, {Reversed(P), false}, {MirroredX(P), false}}};
    for (const auto &[Q, ml] : variants)
    {
      INFO("w " << w << " um, metal left " << ml);
      const identv2::Guard guard(MaxAbs(Q));
      CHECK(identv2::StageA(guard, {Q, false, ml}).folds.empty());
    }
  }
}

TEST_CASE("IdentificationV2 statement a node inserted on a chord changes nothing",
          "[identificationv2][Serial]")
{
  // Proof case 9, test_classify_r10a_i.py test_a_node_inserted_on_a_chord_changes_nothing
  // (round 19i's NTN, R19I-R29): a node at a chord's midpoint of a 45-deg open bend, a
  // rectangle and a rounded rectangle (19h moved 128-134 points of its fillet chords)
  // changes no code, band, sub count, coarse flag or mask at any station.
  const double t = 45.0 * (std::numbers::pi / 180.0);
  const std::array<std::pair<std::vector<double>, bool>, 3> chains = {
      {{Moved(Poly({{-15 * kR, 0.0},
                    {0.0, 0.0},
                    {15 * kR * std::cos(t), 15 * kR * std::sin(t)}},
                   false),
              kOffX, kOffY),
        false},
       {Moved(Poly({{0.0, 0.0}, {12 * kR, 0.0}, {12 * kR, 4 * kR}, {0.0, 4 * kR}}, true),
              kOffX, kOffY),
        true},
       {Moved(Rrect(12 * kR, 6 * kR, 0.8 * kR, 4), kOffX, kOffY), true}}};
  for (const auto &[P, closed] : chains)
  {
    const std::size_t n = P.size() / 2;
    const auto q = Stations(P, closed);
    const auto o0 = ReadAt(P, closed, q);
    for (const std::size_t j : {std::size_t(0), std::size_t(2), n / 3, n - 3})
    {
      INFO("closed " << closed << " node inserted after " << j);
      std::vector<double> Q(P.begin(), P.begin() + 2 * (j + 1));
      Q.insert(Q.end(),
               {0.5 * (P[2 * j] + P[2 * j + 2]), 0.5 * (P[2 * j + 1] + P[2 * j + 3])});
      Q.insert(Q.end(), P.begin() + 2 * (j + 1), P.end());
      const auto o = ReadAt(Q, closed, q);
      CHECK(o.code == o0.code);
      CHECK(o.band == o0.band);
      CHECK(o.nsub == o0.nsub);
      CHECK(o.coarse == o0.coarse);
      CHECK(o.mask == o0.mask);
    }
  }
}

TEST_CASE("IdentificationV2 statement a loop reads alike from every start",
          "[identificationv2][Serial]")
{
  // Proof case 8, test_classify_r10a_i.py
  // test_a_loop_reads_alike_from_every_start_mirrored_and_reversed (round 19i's W,
  // R19I-R8): an L-shaped loop read from four other starts, mirrored and reversed gives the
  // same code and sub count at every station outside the bands of either reading.
  const auto P = Moved(Poly({{0.0, 0.0},
                             {12 * kR, 0.0},
                             {12 * kR, 4 * kR},
                             {5 * kR, 4 * kR},
                             {5 * kR, 10 * kR},
                             {0.0, 10 * kR}},
                            true),
                       kOffX, kOffY);
  const std::size_t n = P.size() / 2;
  std::vector<double> s(n, 0.0);
  for (std::size_t i = 1; i < n; i++)
  {
    s[i] = s[i - 1] + std::hypot(P[2 * i] - P[2 * i - 2], P[2 * i + 1] - P[2 * i - 1]);
  }
  const double T = s[n - 1] + std::hypot(P[0] - P[2 * n - 2], P[1] - P[2 * n - 1]);
  const auto q = Stations(P, true);
  const auto o0 = ReadAt(P, true, q);
  const auto same = [&o0](const identv2::PointReading &o)
  {
    for (std::size_t i = 0; i < o0.code.size(); i++)
    {
      if (!o0.band[i] && !o.band[i] && (o.code[i] != o0.code[i] || o.nsub[i] != o0.nsub[i]))
      {
        return false;
      }
    }
    return true;
  };
  const auto modT = [T](double x) { return x - std::floor(x / T) * T; };
  for (const std::size_t k : {std::size_t(3), std::size_t(7), std::size_t(11), n / 2})
  {
    INFO("start " << k);
    std::vector<double> Q(P.begin() + 2 * k, P.end()), qk;
    Q.insert(Q.end(), P.begin(), P.begin() + 2 * k);
    for (const double x : q)
    {
      qk.push_back(modT(x - s[k]));
    }
    CHECK(same(ReadAt(Q, true, qk)));
  }
  CHECK(same(ReadAt(MirroredX(P), true, q, false)));
  std::vector<double> qr;
  for (const double x : q)
  {
    qr.push_back(modT(s[n - 1] - x));
  }
  CHECK(same(ReadAt(Reversed(P), true, qr, false)));
  CHECK(std::count(o0.code.begin(), o0.code.end(), 1) > 0);
}

TEST_CASE("IdentificationV2 statement counts the chords below R / 32",
          "[identificationv2][Serial]")
{
  // The named limit L-FOLD (R19I-R39 (2)): stage A carries the count of the chords below
  // h = R / 32 that the collapse reads (after the exact node filter and NTN): the two 5-nm
  // chords of a needle on an edge; none on the plain edge.
  const auto P = Needle("edge", {kOffX, kOffY}, 0.0);
  CHECK(identv2::StageA(identv2::Guard(MaxAbs(P)), {P, false, true}).short_chords == 2);
  const auto Q = Moved(Poly({{-15 * kR, 0.0}, {15 * kR, 0.0}}, false), kOffX, kOffY);
  CHECK(identv2::StageA(identv2::Guard(MaxAbs(Q)), {Q, false, true}).short_chords == 0);
}

TEST_CASE("IdentificationV2 statement a loop's short run across the seam keeps its head",
          "[identificationv2][Serial]")
{
  // D:midc (R19I-R7; MINORS-OWED 107): a 10-R square whose corner at the origin is cut by
  // two chords below R / 32 (from (0, a) by (0.3 a, 0.3 a) to (2 a, 0), a = R / 128), read
  // from two starts. Started at the cut's middle node, the run crosses the seam with its
  // midpoint past T: its head (0, a) keeps its place and an arclength below T; started at
  // the square's next corner, the same run lies inside the loop and its head moves to the
  // midpoint of the run's end-to-end chord, as on an open chain.
  const double a = kR / 128, d = 0.3 * a, L = 10 * kR;
  const std::vector<double> N = {d, d, 2 * a, 0.0, L, 0.0, L, L, 0.0, L, 0.0, a};
  const auto from = [&N](std::size_t k)
  {
    std::vector<double> P;
    for (std::size_t i = 0; i < 6; i++)
    {
      const std::size_t j = (k + i) % 6;
      P.push_back(kOffX + N[2 * j]), P.push_back(kOffY + N[2 * j + 1]);
    }
    return P;
  };
  const auto node = [](const identv2::ReadingAtoms &at, double x, double y)
  {
    for (std::size_t i = 0; i < at.s.size(); i++)
    {
      if (at.P[2 * i] == x && at.P[2 * i + 1] == y)
      {
        return std::optional<std::size_t>(i);
      }
    }
    return std::optional<std::size_t>();
  };
  const double hx = kOffX + 0.0, hy = kOffY + a, lx = kOffX + 2 * a, ly = kOffY + 0.0;
  const double mx = 0.5 * (hx + lx), my = 0.5 * (hy + ly);
  const auto A = identv2::Classify({{{from(0), true, true}}, {}, 0.0}).front().atoms;
  const auto B = identv2::Classify({{{from(2), true, true}}, {}, 0.0}).front().atoms;
  REQUIRE((A.short_chords == 2 && B.short_chords == 2));
  CHECK((A.s.size() == 4 && B.s.size() == 4));
  const auto head = node(A, hx, hy);
  REQUIRE(head);
  CHECK(A.s[*head] < A.T);
  CHECK(!node(A, mx, my));
  CHECK(node(B, mx, my));
  CHECK(!node(B, hx, hy));
}
