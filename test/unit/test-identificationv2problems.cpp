// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// Identification v2, package P6, its shared first commit S0: the array core of the lookup
// and its exact distance (design note 4b, 5.1-5.4 and the tests L1-L3 of 17; errata E1, E2;
// rulings P6-R13, R41, R42). L1: THE SHARED PAIR SET (test/data/identificationv2/keys/,
// written by examples/surface_response_library/keys/pairset.py) re-decided here: the same
// first failing clause as pairs.py on every pair, both GROUND roles, the five t; the
// fifteen clause vectors of CLAUSE.md (f); the contraction canary. L2: the answers under
// renumbering, reordering and exchange. L3: the planted pairs' intended answers,
// independently of pairs.py. The set holds no chip-drawn pair (rulings P6-R43, R44): the
// case gated on PALACE_IDV2_KEYS_CHIP_PAIRS re-decides a chip-drawn set kept outside.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "identificationv2keysio.hpp"
#include "models/identificationv2problems.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

constexpr GroundRole kRoles[2] = {GroundRole::kMerged, GroundRole::kReferenceTestOnly};

keysio::Arrays ReadPairFile(const std::string &name)
{
  return npy::ReadNpz(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "keys" / name);
}

// The first failing clause per (role, t) in the file's order (5 role + k).
std::vector<std::uint8_t> Causes3D(const Problem3D &A, const Problem3D &B,
                                   const std::vector<double> &T)
{
  std::vector<std::uint8_t> c;
  for (auto role : kRoles)
    for (double t : T)
      c.push_back(Within3DAny(A, B, t, role).cause);
  return c;
}
std::vector<std::uint8_t> Causes2D(const SectionProblem &A, const SectionProblem &B,
                                   const std::vector<double> &T)
{
  std::vector<std::uint8_t> c;
  for (auto role : kRoles)
    for (double t_R : T)
      c.push_back(Within2D(A, B, t_R, role).cause);
  return c;
}

const std::vector<double> kTolerancesR = {0.001, 0.005, 0.0175, 0.02,
                                          0.05};  // 5.4's five t

// L1 on one file: every pair's ten causes equal the stored ones (no tolerance), and the
// decision of B against A equals A against B on every pair.
template <typename Problems, typename Decide>
void CheckPairFile(const Problems &P, const keysio::PairRows &rows, Decide decide)
{
  REQUIRE(rows.tolerances_R == kTolerancesR);
  REQUIRE(rows.cause.size() == 10 * rows.a.size());
  std::size_t equal = 0, symmetric = 0;
  std::string first;
  for (std::size_t i = 0; i < rows.a.size(); i++)
  {
    const auto c = decide(P[rows.a[i]], P[rows.b[i]], kTolerancesR);
    const bool eq = std::equal(c.begin(), c.end(), rows.cause.begin() + 10 * i);
    equal += eq;
    first += (!eq && first.size() < 400) ? rows.name[i] + "; " : "";
    const auto r = decide(P[rows.b[i]], P[rows.a[i]], kTolerancesR);
    symmetric += std::equal(c.begin(), c.end(), r.begin(),
                            [](auto x, auto y) { return (x == 0) == (y == 0); });
  }
  INFO("first pairs that differ: " << first);
  CHECK(equal == rows.a.size());
  CHECK(symmetric == rows.a.size());
}

}  // namespace

TEST_CASE("IdentificationV2 problems: the 3D pair set decided as pairs.py decides it (L1)",
          "[identificationv2][Serial]")
{
  const auto z = ReadPairFile("pairs3d.npz");
  const auto P = keysio::Problems3D(z);
  const auto rows = keysio::Pairs(z);
  REQUIRE(rows.a.size() > 900);
  CheckPairFile(P, rows, Causes3D);
}

TEST_CASE("IdentificationV2 problems: the 2D pair set decided as pairs.py decides it (L1)",
          "[identificationv2][Serial]")
{
  const auto z = ReadPairFile("pairs2d.npz");
  const auto P = keysio::Problems2D(z);
  const auto rows = keysio::Pairs(z);
  REQUIRE(rows.a.size() > 140);
  CheckPairFile(P, rows, Causes2D);
}

TEST_CASE("IdentificationV2 problems: the 2D pair set decided from readings kept across "
          "the pairs",
          "[identificationv2][Serial]")
{
  // A lookup holds ONE reading a problem (SectionReading2D: what Within2D reads of the
  // problem alone, made at first use) and tests it against many others: every stored
  // cause again, from readings shared by all the pairs of a (role, t), in both orders.
  const auto z = ReadPairFile("pairs2d.npz");
  const auto P = keysio::Problems2D(z);
  const auto rows = keysio::Pairs(z);
  REQUIRE(rows.a.size() > 140);
  REQUIRE(rows.cause.size() == 10 * rows.a.size());
  std::size_t equal = 0, reversed = 0, cases = 0;
  for (std::size_t r = 0; r < 2; r++)
  {
    for (std::size_t k = 0; k < kTolerancesR.size(); k++)
    {
      std::vector<SectionReading2D> readings;
      readings.reserve(P.size());
      for (const SectionProblem &p : P)
      {
        readings.emplace_back(p, kTolerancesR[k], kRoles[r]);
      }
      for (std::size_t i = 0; i < rows.a.size(); i++, cases++)
      {
        const auto &A = readings[rows.a[i]], &B = readings[rows.b[i]];
        const std::uint8_t stored = rows.cause[10 * i + 5 * r + k];
        equal += Within2DRead(A, B, false).cause == stored;
        reversed += Within2DRead(B, A, false).cause ==
                    Within2D(P[rows.b[i]], P[rows.a[i]], kTolerancesR[k], kRoles[r]).cause;
      }
    }
  }
  CHECK(equal == cases);
  CHECK(reversed == cases);
  // Two readings of different tolerances are not one decision's.
  const SectionReading2D a(P[0], 0.02), b(P[0], 0.05);
  CHECK_THROWS_AS(Within2DRead(a, b, true), std::logic_error);
}

TEST_CASE("IdentificationV2 problems: a chip-drawn pair set decided as pairs.py decides it "
          "(L1, gated)",
          "[identificationv2][Serial]")
{
  const char *dir = std::getenv("PALACE_IDV2_KEYS_CHIP_PAIRS");
  if (!dir || !*dir)
  {
    SKIP("Set PALACE_IDV2_KEYS_CHIP_PAIRS to a directory holding a chip-drawn pair set");
  }
  const auto z3 = npy::ReadNpz(fs::path(dir) / "pairs3d.npz");
  CheckPairFile(keysio::Problems3D(z3), keysio::Pairs(z3), Causes3D);
  const auto z2 = npy::ReadNpz(fs::path(dir) / "pairs2d.npz");
  CheckPairFile(keysio::Problems2D(z2), keysio::Pairs(z2), Causes2D);
}

TEST_CASE(
    "IdentificationV2 problems: the narrow-feature clause on CLAUSE.md's fifteen vectors",
    "[identificationv2][Serial]")
{
  // E1 (decision 2513): tol-sensitivity's tests/clause_vectors.json (sha16
  // 666fb128d28d166b) as the pair file holds it: g, w, g2, w2 in um (NaN: no such end),
  // others within t, and the first failing clause in CLAUSE.md (f)'s order (0: within); t =
  // 0.02 x 1.9 um.
  const auto z = ReadPairFile("pairs2d.npz");
  const auto cv = keysio::Values<double>(z, "cv", "<f8");
  const auto others = keysio::Values<std::uint8_t>(z, "cv_others", "|u1"),
             want = keysio::Values<std::uint8_t>(z, "cv_cause", "|u1");
  REQUIRE(want.size() == 15);
  std::size_t equal = 0;
  for (std::size_t i = 0; i < want.size(); i++)
  {
    const auto widths = [&](int k)
    {
      NarrowWidths n;
      n.has_g = !std::isnan(cv[4 * i + k]), n.g = n.has_g ? cv[4 * i + k] : 0.0;
      n.has_w = !std::isnan(cv[4 * i + k + 1]), n.w = n.has_w ? cv[4 * i + k + 1] : 0.0;
      return n;
    };
    equal += static_cast<std::uint8_t>(
                 NarrowClause(widths(0), widths(2), others[i] != 0, 0.02, 1.9)) == want[i];
  }
  CHECK(equal == 15);
}

TEST_CASE("IdentificationV2 problems: the predicates' unit is compiled without contraction",
          "[identificationv2][Serial]")
{
  // THE CANARY (mutation m13): rows on which x0 y0 + x1 y1 with each product rounded
  // differs from both fused forms; FilterDot, compiled in the predicates' unit, must give
  // the plain bits on every row.
  const auto z = ReadPairFile("pairs3d.npz");
  const auto c = keysio::Values<double>(z, "canary", "<f8");
  REQUIRE(c.size() == 5 * 256);
  std::size_t equal = 0;
  for (std::size_t i = 0; i < c.size(); i += 5)
  {
    equal += std::bit_cast<std::uint64_t>(FilterDot(c[i], c[i + 1], c[i + 2], c[i + 3])) ==
             std::bit_cast<std::uint64_t>(c[i + 4]);
  }
  CHECK(equal == 256);
}

TEST_CASE("IdentificationV2 problems: the error-free product against the fused form",
          "[identificationv2][Serial]")
{
  // Dekker's product (the expansions' TwoProduct) against x = fl(a b), y = fma(a, b, -x) on
  // full-mantissa doubles over 121 binades (a fixed-seed draw): x + y = a b exactly.
  std::mt19937_64 rng(20261204);
  std::uniform_real_distribution<double> mantissa(1.0, 2.0);
  std::uniform_int_distribution<int> binade(-60, 60);
  const std::size_t n = 20000;
  std::size_t equal = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    const double a = std::ldexp((i % 2 ? -1.0 : 1.0) * mantissa(rng), binade(rng));
    const double b = std::ldexp(mantissa(rng), binade(rng));
    const double x = a * b;
    const auto xy = ErrorFreeProduct(a, b);
    equal += xy[0] == x && xy[1] == std::fma(a, b, -x);
  }
  CHECK(equal == n);
}

TEST_CASE(
    "IdentificationV2 problems: the distance clause decided exactly at 53-bit near-ties",
    "[identificationv2][Serial]")
{
  // keys/pairset.py's interior tie: p = (x0 + da, -t/2) or (x1 - db, -t/2) against the
  // segment from (x0, y) to (x1, y), 53-bit x0, x1, da, db: exactly t away at y = t/2, one
  // float beyond and inside; turned vertical alike. The binary64 value of the clause's
  // polynomial there is a rounding error: the filter alone, or a product not error-free,
  // decides it wrongly.
  const double x0 = -std::numbers::pi / 5.0, x1 = std::numbers::e / 4.0, da = 1.0 / 7.0,
               db = 1.0 / 9.0;
  std::size_t right = 0, checked = 0;
  for (const double t : kTolerancesR)
  {
    const double h = t / 2.0;
    for (const double y : {h, std::nextafter(h, 1.0), std::nextafter(h, 0.0)})
      for (const double xp : {x0 + da, x1 - db})
        for (const bool turn : {false, true})
        {
          const auto at = [turn](double u, double v)
          { return turn ? std::array<double, 2>{v, u} : std::array<double, 2>{u, v}; };
          const bool within = SegmentWithinExactly(at(xp, -h), at(x0, y), at(x1, y), t);
          right += within == (y <= h), checked++;
        }
  }
  CHECK(right == checked);
}

namespace
{

// L2's moves of a problem that must not change an answer: conductor names renamed (a
// partition only), the pieces' order reversed, the readings' order reversed.
Problem3D Renamed(Problem3D p, std::int32_t base)
{
  const auto f = [base](std::int32_t c) { return c < 0 ? c : base + 7 * c; };
  for (auto *v : {&p.cond, &p.own, &p.ground})
    std::transform(v->begin(), v->end(), v->begin(), f);
  for (auto &r : p.readings)
    std::transform(r.oc.begin(), r.oc.end(), r.oc.begin(), f);
  return p;
}
Problem3D Reordered(Problem3D p)
{
  const std::size_t n = p.lab.size();
  std::reverse(p.lab.begin(), p.lab.end()), std::reverse(p.cond.begin(), p.cond.end());
  std::reverse(p.maxdepth.begin(), p.maxdepth.end());
  for (auto &r : p.readings)
    for (auto *v : {&r.a, &r.b})
      for (std::size_t k = 0; k < n / 2; k++)
        std::swap((*v)[2 * k], (*v)[2 * (n - 1 - k)]),
            std::swap((*v)[2 * k + 1], (*v)[2 * (n - 1 - k) + 1]);
  std::reverse(p.readings.begin(), p.readings.end());
  return p;
}

}  // namespace

TEST_CASE("IdentificationV2 problems: answers and bucket bytes under renaming and "
          "reordering (L2)",
          "[identificationv2][Serial]")
{
  // Every pair: A's conductors renamed and its pieces and
  // readings reversed, B's conductors renamed otherwise: the same decision at every (role,
  // t) and the same bucket bytes (the problems' arrays name conductors only as a
  // partition).
  const auto z = ReadPairFile("pairs3d.npz");
  const auto P = keysio::Problems3D(z);
  const auto rows = keysio::Pairs(z);
  std::size_t same = 0, keys = 0, checked = 0;
  for (std::size_t i = 0; i < rows.a.size(); i++)
  {
    const auto &A = P[rows.a[i]], &B = P[rows.b[i]];
    const auto A2 = Reordered(Renamed(A, 100)), B2 = Renamed(B, 5000);
    const auto c = Causes3D(A2, B2, kTolerancesR);
    same += std::equal(c.begin(), c.end(), rows.cause.begin() + 10 * i,
                       [](auto x, auto y) { return (x == 0) == (y == 0); });
    bool k = true;
    for (auto role : kRoles)
      for (double t : kTolerancesR)
        k = k && BucketKey3D(A2, t, role) == BucketKey3D(A, t, role);
    keys += k, checked++;
  }
  CHECK(same == checked);
  CHECK(keys == checked);
}

namespace
{

// L3: the planted pairs' INTENDED first failing clause (merged, reference): those planted
// at one t ('... (t = 0.02 R)', '... (t_R = 0.02)') are read at their t, the others at
// every t.
const std::map<std::string, std::pair<int, int>> kPlanted3D = {
    {"exactly t", {0, 0}},
    {"just beyond t", {6, 6}},
    {"t + t/256", {6, 6}},
    {"t - t/256", {0, 0}},
    {"exactly 90 deg", {6, 6}},
    {"just under 90 deg", {0, 0}},
    {"probe undecided at t", {0, 0}},
    {"probe decided just beyond t", {5, 5}},
    {"dz exactly t apart", {0, 0}},
    {"dz just beyond t", {3, 3}},
    {"largest depth exactly t", {4, 4}},
    {"largest depth just under t", {0, 0}},
    {"K5's prune tie", {0, 0}},
    {"Pythagorean tie", {0, 0}},
    {"Pythagorean tie, its approach read", {11, 11}},
    {"just beyond the Pythagorean tie", {6, 6}},
    {"GROUND piece against OTHER of another conductor", {0, 4}},
    {"GROUND piece against OTHER of the same conductor", {0, 6}},
    {"GROUND probe against OTHER", {0, 5}},
    {"n_own 1 against 2", {2, 2}},
    {"n_own 2 against 2", {0, 0}},
    {"metal beyond the reach", {0, 0}},
    {"domain's small end inside", {0, 0}},
    {"domain's small end outside", {1, 1}},
    {"S0's domain end, beyond the 3D clause's", {1, 1}},
    {"domain's large end outside", {1, 1}},
    {"the 3D clause's domain end inside", {0, 0}},
    {"the 3D clause's domain end outside", {1, 1}},
    {"halving at the rounding's end", {1, 1}},
    // THE NARROW-FEATURE CLAUSE ON A 3D KEY (keys/pairset.py narrow3d_fixed, narrow3d_at);
    // a name's plane symmetry ' [gK]' has its base's answer.
    {"gap 176:177", {0, 0}},
    {"gap just beyond 176:177", {9, 9}},
    {"taper moved within the bound", {0, 0}},
    {"taper opened at its narrow end", {9, 9}},
    {"taper beyond the gap's angle", {11, 11}},
    {"taper beyond the gap's angle, own metal", {0, 0}},
    {"strip 53:54", {0, 0}},
    {"strip just beyond 53:54", {10, 10}},
    {"slot behind a strip", {0, 0}},
    {"a facing sheet is not read", {0, 0}},
    {"gap against an overlap", {8, 8}},
    {"gap against none", {6, 6}},
    {"a convex corner's other arm, tilted either way", {0, 0}},
    {"a concave corner's other arm, tilted either way", {0, 0}},
    {"a convex corner's other arm, tilted by one and two units", {0, 0}},
    {"a concave corner's other arm, tilted by one and two units", {0, 0}},
    {"a rounded end beyond the served piece", {0, 0}},
    {"edge at the gap's angle (binary64, faces)", {9, 9}},
    {"edge at the gap's angle (binary64, the pair reversed, faces)", {9, 9}},
    {"edge at the gap's angle (10 digits, does not face)", {11, 11}},
    {"gap just under D (53-bit)", {9, 9}},
    {"gap at or just over D (53-bit)", {0, 0}},
    {"strip just under D (53-bit)", {10, 10}},
    {"strip at or just over D (53-bit)", {0, 0}},
    {"gap just under D, the pair reversed (53-bit)", {9, 9}},
    {"gap at or just over D, the pair reversed (53-bit)", {0, 0}},
    {"strip just under D, the pair reversed (53-bit)", {10, 10}},
    {"strip at or just over D, the pair reversed (53-bit)", {0, 0}},
    {"gap at 176:177, at (53-bit)", {0, 0}},
    {"gap at 176:177, one float inside (53-bit)", {0, 0}},
    {"gap at 176:177, one float beyond (53-bit)", {9, 9}},
    {"strip at 53:54, at (53-bit)", {0, 0}},
    {"strip at 53:54, one float inside (53-bit)", {0, 0}},
    {"strip at 53:54, one float beyond (53-bit)", {10, 10}},
    {"far point beyond the reach, D below it", {0, 0}},
    {"far point beyond the reach, read", {9, 9}},
    // the closest approach to another conductor (CLAUSE-3D v3 6; keys/pairset.py
    // approach3d_fixed, approach3d_at)
    {"an approach end-on, 176:177", {0, 0}},
    {"an approach end-on, just beyond 176:177", {11, 11}},
    {"an approach to the served piece's end, 176:177", {0, 0}},
    {"an approach to the served piece's end, just beyond 176:177", {11, 11}},
    {"an approach that touches, in both keys", {0, 0}},
    {"an approach that touches, against a gap", {11, 11}},
    {"a second approach is not read", {0, 0}},
    {"an unserved own piece's gap is not read", {0, 0}},
    {"an approach in one key only, at its cut (none)", {0, 0}},
    {"an approach at 177:176, not exact (binary64, holds)", {0, 0}},
    {"an approach at 177:176, not exact (binary64, the pair reversed, holds)", {0, 0}},
    {"an approach at 177:176, not exact (10 digits, holds)", {0, 0}},
    {"approach just under D (53-bit)", {11, 11}},
    {"approach just under D, the pair reversed (53-bit)", {11, 11}},
    {"approach at or just over D (53-bit)", {0, 0}},
    {"approach at or just over D, the pair reversed (53-bit)", {0, 0}},
    {"approach at 176:177, at (53-bit)", {0, 0}},
    {"approach at 176:177, at, the pair reversed (53-bit)", {0, 0}},
    {"approach at 176:177, one float inside (53-bit)", {0, 0}},
    {"approach at 176:177, one float inside, the pair reversed (53-bit)", {0, 0}},
    {"approach at 176:177, one float beyond (53-bit)", {11, 11}},
    {"approach at 176:177, one float beyond, the pair reversed (53-bit)", {11, 11}},
    {"an approach at the cut against one beyond it, read", {11, 11}},
    {"an approach at the cut against one beyond it, beyond D", {0, 0}},
    // the fresh review's planted pairs (ruling P6-R69; keys/pairset.py _exactly_d at each
    // t, review3d_fixed at its t), each also reversed
    {"gap exactly D, B's foot exactly t away (53-bit)", {0, 0}},
    {"gap exactly D, B's foot exactly t away, the pair reversed (53-bit)", {0, 0}},
    {"gap one float under D, B's foot exactly t away (53-bit)", {9, 9}},
    {"gap one float under D, B's foot exactly t away, the pair reversed (53-bit)", {9, 9}},
    {"approach exactly D, B's foot exactly t away (53-bit)", {0, 0}},
    {"approach exactly D, B's foot exactly t away, the pair reversed (53-bit)", {0, 0}},
    {"approach one float under D, B's foot exactly t away (53-bit)", {11, 11}},
    {"approach one float under D, B's foot exactly t away, the pair reversed (53-bit)",
     {11, 11}},
    {"a zero-length own piece, a test point only", {0, 0}},
    {"a zero-length own piece, a test point only, the pair reversed", {0, 0}},
    {"a far piece parallel to the normal", {0, 0}},
    {"a far piece parallel to the normal, the pair reversed", {0, 0}},
    {"a normal grazing a far piece's end", {0, 0}},
    {"a normal grazing a far piece's end, the pair reversed", {0, 0}},
    {"two far pieces at one distance, B 0.3 % wider", {0, 0}},
    {"two far pieces at one distance, B 0.3 % wider, the pair reversed", {0, 0}},
    {"two far pieces at one distance, B 0.6 % wider", {9, 9}},
    {"two far pieces at one distance, B 0.6 % wider, the pair reversed", {9, 9}},
    {"a partner for one far point only", {0, 0}},
    {"a partner for one far point only, the pair reversed", {0, 0}},
    {"B's partner on its foot, against a closing wedge", {9, 9}},
    {"B's partner on its foot, against a closing wedge, the pair reversed", {9, 9}},
    {"B's partner on its foot, against a width of 0.004 R", {9, 9}},
    {"B's partner on its foot, against a width of 0.004 R, the pair reversed", {9, 9}},
    {"a served piece whose ends lie at depth below t", {0, 0}},
    {"a served piece whose ends lie at depth below t, the pair reversed", {0, 0}},
    {"GROUND against another conductor's far edge, 1 %, a closer approach held", {9, 4}},
    {"GROUND against another conductor's far edge, 1 %, a closer approach held, the pair "
     "reversed",
     {9, 4}},
    {"tied far pieces, the own one's partner 1 % apart", {9, 9}},
    {"tied far pieces, the own one's partner 1 % apart, the pair reversed", {9, 9}},
    {"a generated corner, its strip facing within theta_w only (seed 1050)", {10, 10}},
    {"a generated corner, its strip facing within theta_w only (seed 1050), the "
     "pair reversed",
     {10, 10}},
    {"a generated taper, refused at a test point from B's ends (seed 20402)", {8, 8}},
    {"a generated taper, refused at a test point from B's ends (seed 20402), the pair "
     "reversed",
     {8, 8}},
    {"a generated taper, its closest approach to GROUND (seed 1191)", {11, 11}},
    {"a generated taper, its closest approach to GROUND (seed 1191), the pair reversed",
     {11, 11}},
    {"interior tie exactly t (53-bit)", {7, 7}},
    {"interior tie one float beyond (53-bit)", {6, 6}},
    {"interior tie one float inside (53-bit)", {7, 7}},
    {"vertical tie exactly t (53-bit)", {7, 7}},
    {"vertical tie one float beyond (53-bit)", {6, 6}},
    {"vertical tie one float inside (53-bit)", {7, 7}},
    {"probe depth at one float below MODEL_CUT_R - t (53-bit)", {5, 5}},
    {"probe depth at the float below MODEL_CUT_R - t (53-bit)", {5, 5}},
    {"probe depth at the float above MODEL_CUT_R - t (53-bit)", {0, 0}},
    {"probe depth at one float above MODEL_CUT_R - t (53-bit)", {0, 0}}};
const std::map<std::string, std::pair<int, int>> kPlanted2D = {
    {"facing end exactly t", {0, 0}},
    {"facing end just beyond t", {7, 7}},
    {"facing ends fl(t_R R) apart", {7, 7}},
    {"gap exactly t", {0, 0}},
    {"gap just beyond t", {3, 3}},
    {"wall offset exactly t", {0, 0}},
    {"wall offset just beyond t", {9, 9}},
    {"image exactly t", {0, 0}},
    {"image just beyond t", {10, 10}},
    {"curvature at its tie", {0, 0}},
    {"curvature just beyond", {8, 8}},
    {"image odd against even", {2, 2}},
    {"image against none", {2, 2}},
    {"strip end 1 pm inside the box wall", {11, 11}},
    {"gap end 1 pm inside the box wall", {11, 11}},
    {"GROUND facing metal against OTHER", {0, 4}},
    {"curvature at one float inside the tie (53-bit)", {0, 0}},
    {"curvature at the float inside the tie (53-bit)", {0, 0}},
    {"curvature at the float beyond the tie (53-bit)", {8, 8}},
    {"curvature at one float beyond the tie (53-bit)", {8, 8}},
    {"facing ends at one float inside the tie (53-bit)", {0, 0}},
    {"facing ends at the float inside the tie (53-bit)", {0, 0}},
    {"facing ends at the float beyond the tie (53-bit)", {7, 7}},
    {"facing ends at one float beyond the tie (53-bit)", {7, 7}},
    {"domain's small end inside", {0, 0}},
    {"domain's small end outside", {1, 1}},
    {"domain's large end inside", {0, 0}},
    {"domain's large end outside", {1, 1}}};

template <typename Problems, typename Decide>
void CheckPlanted(const Problems &P, const keysio::PairRows &rows, Decide decide,
                  const std::map<std::string, std::pair<int, int>> &intended)
{
  std::size_t planted = 0, known = 0, as_intended = 0;
  for (std::size_t i = 0; i < rows.a.size(); i++)
  {
    if (rows.source[i] != 0)
      continue;
    planted++;
    const std::string name = rows.name[i].substr(0, rows.name[i].rfind(" [g"));
    const auto cut = name.find(" (t");
    const auto it = intended.find(name.substr(0, cut));
    if (it == intended.end())
      continue;
    known++;
    const auto c = decide(P[rows.a[i]], P[rows.b[i]], kTolerancesR);
    bool ok = true;
    for (std::size_t k = 0; k < kTolerancesR.size(); k++)
    {
      const bool at_k = cut == std::string::npos ||
                        std::stod(name.substr(name.find('=', cut) + 1)) == kTolerancesR[k];
      ok = ok && (!at_k || (c[k] == it->second.first && c[5 + k] == it->second.second));
    }
    as_intended += ok;
    INFO("planted pair " << rows.name[i] << (ok ? " as intended" : " NOT as intended"));
    CHECK(ok);
  }
  CHECK(known == planted);
  CHECK(as_intended == planted);
}

}  // namespace

TEST_CASE("IdentificationV2 problems: the planted pairs answer as planted (L3)",
          "[identificationv2][Serial]")
{
  // Exactly t and the next float beyond, exactly 90 deg and just under, a probe undecided
  // at dn = t, |d dz| = t, a largest depth = t, K5's prune tie, a Pythagorean end-case tie
  // off the axes and its next float (where binary64 decides wrongly), GROUND merged against
  // the reference's, n_own, metal beyond the reach, the input domain's ends (P6-R42); in 2D
  // the ends, gap, wall, image and curvature ties, the image parities, THE ONE-QUANTUM CASE
  // (an end 1 pm inside the box wall is an end: E2 (d)).
  const auto z3 = ReadPairFile("pairs3d.npz");
  CheckPlanted(keysio::Problems3D(z3), keysio::Pairs(z3), Causes3D, kPlanted3D);
  const auto z2 = ReadPairFile("pairs2d.npz");
  CheckPlanted(keysio::Problems2D(z2), keysio::Pairs(z2), Causes2D, kPlanted2D);
}

TEST_CASE("IdentificationV2 problems: the finder admits every pair within t (K6)",
          "[identificationv2][Serial]")
{
  // The finder's numbers are necessary conditions: for every reading pair within t of
  // every pair, FinderAdmits3D holds (both roles, the five t).
  const auto z = ReadPairFile("pairs3d.npz");
  const auto P = keysio::Problems3D(z);
  const auto rows = keysio::Pairs(z);
  std::size_t within = 0, admitted = 0;
  for (std::size_t i = 0; i < rows.a.size(); i++)
    for (int ia = 0; ia < static_cast<int>(P[rows.a[i]].readings.size()); ia++)
      for (int ib = 0; ib < static_cast<int>(P[rows.b[i]].readings.size()); ib++)
        for (auto role : kRoles)
          for (double t : kTolerancesR)
            if (Within3D(P[rows.a[i]], ia, P[rows.b[i]], ib, t, role).within)
            {
              within++;
              admitted += FinderAdmits3D(FinderNumbers3D(P[rows.a[i]], ia, role),
                                         FinderNumbers3D(P[rows.b[i]], ib, role), t);
            }
  CHECK(within > 1000);
  CHECK(admitted == within);
}

TEST_CASE("IdentificationV2 problems: the StationSMP columns and the arrays' own checks",
          "[identificationv2][Serial]")
{
  // 11.1's layout: smp_off int64[n + 1] framing the canonical bytes, K 80 | 160, K_cause a
  // KCause that is NONE exactly when K = 80; and the input domain (P6-R42) refused by name.
  StationSMP c;
  c.smp_off = {0, 3, 5}, c.smp = {'{', '1', '}', '{', '}'}, c.K = {80, 160};
  c.K_cause = {0, static_cast<std::uint8_t>(KCause::kJunctionGap)};
  CHECK(CheckStationSMP(c).empty());
  auto bad = c;
  bad.K_cause[0] = 1;
  CHECK(!CheckStationSMP(bad).empty());
  bad = c, bad.K_cause[1] = 0;
  CHECK(!CheckStationSMP(bad).empty());
  bad = c, bad.K[1] = 100;
  CHECK(!CheckStationSMP(bad).empty());
  bad = c, bad.smp_off = {0, 3, 3};
  CHECK(!CheckStationSMP(bad).empty());
  bad = c, bad.smp_off = {0, 3, 6};
  CHECK(!CheckStationSMP(bad).empty());
  const auto z = ReadPairFile("pairs3d.npz");
  const auto P = keysio::Problems3D(z);
  const auto rows = keysio::Pairs(z);
  std::size_t refused = 0, outside = 0;
  for (std::size_t i = 0; i < rows.a.size(); i++)
  {
    // S0's two domain rows (the 3D clause's own domain row is refused by the clause,
    // kInput)
    const bool s0 = rows.name[i].rfind("domain's ", 0) == 0 &&
                    rows.name[i].find("end outside") != std::string::npos;
    outside += s0;
    refused += s0 && !CheckProblem3D(P[rows.a[i]]).empty();
  }
  CHECK(outside == 2);
  CHECK(refused == 2);
}
