// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P6, lane P6b, commit b3: THE LOOKUP on planted libraries
// (design note 6.1, 7.3-7.8, 7.10, 8.2; ruling ME-R41: one mode count). Every problem here
// is hand-made (no chip data): a straight own edge, moved or turned.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "identificationv2keysio.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2lookup.hpp"
#include "models/identificationv2split.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
using json = nlohmann::json;
namespace fs = std::filesystem;

namespace
{

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr std::array<double, 4> kIdentity = {1.0, 0.0, 0.0, 1.0};
constexpr std::array<double, 4> kMirrorX = {-1.0, 0.0, 0.0, 1.0};

// One reading of a straight own edge along y = shift (R) from x = -6 to 6 R, metal above.
Reading3D StraightReading(double shift, std::array<double, 2> O, std::array<double, 4> M)
{
  Reading3D r;
  r.O = O, r.M = M;
  r.a = {-6.0, shift};
  r.b = {6.0, shift};
  r.s_off = {0, 2};
  r.s = {-6.0, shift, 6.0, shift};
  for (int k = 0; k < kProbeCount; k++)
  {
    const auto x = ProbePoint(k);
    const bool metal = x[1] > shift;
    r.occ[2 * k] = metal ? kKindOwn : kOccupancySubstrate;
    r.dn[2 * k] = std::abs(x[1] - shift);
    r.oc[2 * k] = metal ? 0 : -1;
    r.occ[2 * k + 1] = kOccupancyUnread;
    r.dn[2 * k + 1] = kInf;
    r.oc[2 * k + 1] = -1;
  }
  return r;
}

// The problem: its readings' frames (O in um, M); every reading the same arrays (a corner
// symmetric about its bisector has several readings that all match).
Problem3D
Straight(double shift,
         const std::vector<std::pair<std::array<double, 2>, std::array<double, 4>>> &frames)
{
  Problem3D p;
  p.kind = 0;
  p.profile = {0.2, 0.1, 90.0, 0.0, 0.0};
  p.cut_R = 4.0;
  p.lab = {0};
  p.cond = {0};
  p.maxdepth = {4.0};
  p.own = {0};
  for (const auto &[O, M] : frames)
  {
    p.readings.push_back(StraightReading(shift, O, M));
  }
  return p;
}

Problem3D Straight(double shift)
{
  return Straight(shift, {{{0.0, 0.0}, kIdentity}});
}

// A served 3D build of the planted library: its index row, the entry fields the lookup
// reads (problem.frames from the problem's readings, frame z0 0, substrate side +1, one
// group, no box_of), the record's K and the problem.
LibraryEntry Entry3D(const std::string &name, std::int64_t rank, const Problem3D &p,
                     const std::string &state = "BUILT", int K = kModeCount)
{
  LibraryEntry e;
  e.build.row = {"3D", "key-" + name, "corner-single-vertex", name, "", state, true, rank};
  json frames = json::array();
  for (const auto &r : p.readings)
  {
    frames.push_back(json::object({{"O", json::array({r.O[0], r.O[1]})},
                                   {"M", json::array({json::array({r.M[0], r.M[1]}),
                                                      json::array({r.M[2], r.M[3]})})}}));
  }
  e.build.entry = json::object(
      {{"problem", json::object({{"frames", frames}})},
       {"frame", json::object({{"z0", 0.0}})},
       {"substrate_side", 1},
       {"groups", json::array({json::object()})},
       {"flags", json::array()},
       {"box_of", nullptr},
       {"not_built",
        (state == "NOT-BUILT") ? json::object({{"cause", "MESH-GATE"}}) : json(nullptr)}});
  e.record.K = static_cast<std::uint8_t>(K);
  e.record_cause = "OTHER-PLANE-METAL";
  e.problem = p;
  return e;
}

Library Planted(std::vector<LibraryEntry> entries)
{
  Library library;
  library.index.matching_radius = 10.0;  // R, um
  library.entries = std::move(entries);
  return library;
}

LookupOwner3D Owner(const Problem3D &p)
{
  LookupOwner3D o;
  o.owner = 7;
  o.tier = split::kTierCornerMember;
  o.problem = p;
  o.substrate_side = 1;
  o.sheet = "sheet A";
  o.length_pm = 1000;
  return o;
}

// One SHEET contact of group 0 on the own sheet at (0, 1) um of the build frame.
SheetContacts OneContact(const LibraryEntry &)
{
  SheetContacts c;
  c.rows.push_back({0, {0.0, 1.0, 0.0}, 0});
  return c;
}

// Every placed point on conductor 3 of either plane, 5 um from that plane's edges.
PlaneMetal OnConductor3(std::int64_t, int, const std::array<double, 2> &)
{
  return {3, 5.0};
}

std::vector<std::string> Names(const Library &library, const LookupAnswer &answer)
{
  std::vector<std::string> out;
  for (const auto &c : answer.candidates)
  {
    out.push_back(library.entries[c.entry].build.row.name);
  }
  return out;
}

using Codes = std::vector<std::string_view>;

}  // namespace

TEST_CASE("IdentificationV2 lookup: the sentence M in stored rank, every state and refusal "
          "before a BUILT one (L6)",
          "[identificationv2][lookup][Serial]")
{
  const auto near = Straight(0.01), far = Straight(0.05);
  auto refused = Entry3D("r2", 2, near);
  refused.refusal = StoreRefusal{"JSON-SHA", "planted"};
  std::vector<LibraryEntry> all = {Entry3D("r4", 4, near), refused, Entry3D("r0", 0, far),
                                   Entry3D("r3", 3, near),
                                   Entry3D("r1", 1, near, "NOT-BUILT")};
  const auto owner = Owner(Straight(0.0));
  const auto answer_of = [&](std::vector<LibraryEntry> entries, LookupAnswer &answer)
  {
    const auto library = Planted(std::move(entries));
    LibraryLookup lookup(library, {}, OneContact);
    answer = lookup.Find3D(owner, OnConductor3);
    return Names(library, answer);
  };
  LookupAnswer a;
  // Served by the first BUILT in rank; the candidates in rank (P7 passes over an archive
  // refusal); the answer if P7 refuses them all names the first failure in rank.
  CHECK(answer_of(all, a) == std::vector<std::string>{"r3", "r4"});
  CHECK(LookupReasonCode(a.reason) == "SERVED");
  CHECK(Codes{LookupReasonCode(a.fallback)} == Codes{"NOT-BUILT"});
  CHECK(a.fallback_cause == "MESH-GATE");
  CHECK(a.candidates[0].group_off == std::vector<std::int64_t>{0, 1});
  CHECK(a.candidates[0].group_conductors == std::vector<std::int32_t>{3});
  // The order of the entries in the library is not the rank: reversed, the same answer.
  std::vector<LibraryEntry> reversed(all.rbegin(), all.rend());
  CHECK(answer_of(reversed, a) == std::vector<std::string>{"r3", "r4"});
  CHECK(a.fallback == LookupReason::kNotBuilt);
  // None BUILT: the first failure in rank names the answer; none within t: NO-MODEL.
  CHECK(answer_of({all[1], all[4], all[2]}, a).empty());
  CHECK(a.reason == LookupReason::kNotBuilt);
  CHECK(a.cause == "MESH-GATE");
  CHECK(answer_of({all[1], all[2]}, a).empty());
  CHECK(a.reason == LookupReason::kStamp);
  CHECK(a.cause == "JSON-SHA");
  CHECK(a.fallback == LookupReason::kStamp);
  CHECK(answer_of({all[2]}, a).empty());
  CHECK(a.reason == LookupReason::kNoModel);
  CHECK(a.fallback == LookupReason::kNoModel);
  // A served candidate first in rank: the fallback is STAMP (P7's read refused it).
  auto first = Entry3D("q1", 1, near), later = Entry3D("q2", 2, near, "NOT-BUILT");
  CHECK(answer_of({later, first}, a) == std::vector<std::string>{"q1"});
  CHECK(a.fallback == LookupReason::kStamp);
  CHECK(a.fallback_cause.empty());
}

TEST_CASE("IdentificationV2 lookup: the K clause under one mode count (ME-R41)",
          "[identificationv2][lookup][Serial]")
{
  const auto near = Straight(0.01);
  const auto owner = Owner(Straight(0.0));
  LookupCounts counts;
  SECTION("every record of the one count: no K-SHORT and no K reason anywhere")
  {
    // Every answer of a library recorded at kModeCount names no K reason.
    std::vector<LibraryEntry> entries = {Entry3D("a", 1, near), Entry3D("b", 2, near),
                                         Entry3D("c", 3, near, "NOT-BUILT")};
    for (std::size_t drop = 0; drop <= entries.size(); drop++)
    {
      auto subset = entries;
      if (drop < subset.size())
      {
        subset.erase(subset.begin() + static_cast<std::ptrdiff_t>(drop));
      }
      const auto library = Planted(subset);
      LibraryLookup lookup(library, {}, OneContact);
      const auto a = lookup.Find3D(owner, OnConductor3);
      CHECK(a.reason != LookupReason::kKShort);
      CHECK(a.fallback != LookupReason::kKShort);
      CountAnswer(counts, false, owner.problem.kind, owner.length_pm, a);
    }
    for (const auto &[key, n] : counts.answers)
    {
      CHECK(std::get<2>(key) != LookupReason::kKShort);
    }
    CHECK(kModeCount == 160);
  }
  SECTION("a library recorded under another count: K-SHORT by name, passed over in rank")
  {
    const auto library =
        Planted({Entry3D("low", 1, near, "BUILT", 80), Entry3D("one", 2, near)});
    LibraryLookup lookup(library, {}, OneContact);
    const auto a = lookup.Find3D(owner, OnConductor3);
    CHECK(Names(library, a) == std::vector<std::string>{"one"});
    CHECK(a.fallback == LookupReason::kKShort);
    const auto alone = Planted({Entry3D("low", 1, near, "BUILT", 80)});
    LibraryLookup only(alone, {}, OneContact);
    CHECK(only.Find3D(owner, OnConductor3).reason == LookupReason::kKShort);
    // The stored K is never read by the clause: a raised entry serves (K-RAISED counted
    // by the library's read).
    auto raised = Entry3D("raised", 1, near);
    raised.raised = true;
    const auto with_raised = Planted({raised});
    LibraryLookup r(with_raised, {}, OneContact);
    CHECK(r.Find3D(owner, OnConductor3).reason == LookupReason::kServed);
  }
}

TEST_CASE("IdentificationV2 lookup: decided before any search (TRUNC-COND, OWN-COUNT, "
          "SHEET-SIDE) and an owner's problem refused by name",
          "[identificationv2][lookup][Serial]")
{
  const auto library = Planted({Entry3D("a", 1, Straight(0.01))});
  LibraryLookup lookup(library, {}, OneContact);
  auto owner = Owner(Straight(0.0));
  owner.tier = split::kTierRawTruncCond;
  auto a = lookup.Find3D(owner, OnConductor3);
  CHECK(LookupReasonCode(a.reason) == "TRUNC-COND");
  CHECK(a.candidates.empty());
  owner = Owner(Straight(0.0));
  owner.own_count = true;
  CHECK(LookupReasonCode(lookup.Find3D(owner, OnConductor3).reason) == "OWN-COUNT");
  owner = Owner(Straight(0.0));
  owner.substrate_side = 0;
  a = lookup.Find3D(owner, OnConductor3);
  CHECK(LookupReasonCode(a.reason) == "SHEET-SIDE");
  CHECK(a.cause == "sheet A");
  CHECK(a.fallback == LookupReason::kSheetSide);
  owner = Owner(Straight(0.0));
  owner.problem.own.clear();
  CHECK_THROWS_AS(lookup.Find3D(owner, OnConductor3), std::runtime_error);
  owner = Owner(Straight(0.0));
  CHECK(lookup.Find3D(owner, OnConductor3).reason == LookupReason::kServed);
}

TEST_CASE("IdentificationV2 lookup: the reading by the placed box nearest the member's own "
          "box (L10)",
          "[identificationv2][lookup][Serial]")
{
  // A symmetric representative (two readings: its build frame and the mirror in x) and a
  // symmetric member (the same at (100, 50) um): all four pairs match. The representative's
  // box is asymmetric: [-10, 30] x [-10, 10] um in its build frame.
  const auto rep_problem =
      Straight(0.01, {{{0.0, 0.0}, kIdentity}, {{0.0, 0.0}, kMirrorX}});
  auto rep = Entry3D("rep", 1, rep_problem);
  rep.record_box = true;
  rep.record.box = {-10.0, 30.0, -10.0, 10.0};
  auto owner =
      Owner(Straight(0.0, {{{100.0, 50.0}, kIdentity}, {{100.0, 50.0}, kMirrorX}}));
  owner.box = true;
  const auto corners = [](double x0, double x1, double y0, double y1)
  { return std::array<double, 8>{x0, y0, x1, y0, x1, y1, x0, y1}; };
  const auto library = Planted({rep});
  LibraryLookup lookup(library, {}, OneContact);
  const auto reading_of = [&](const LookupOwner3D &o)
  {
    const auto a = lookup.Find3D(o, OnConductor3);
    REQUIRE(a.candidates.size() == 1);
    return std::array<int, 2>{a.candidates[0].reading.i_r, a.candidates[0].reading.i_m};
  };
  // The member's box where the identity places the representative's: pairs (0, 0) and
  // (1, 1) at bottleneck 0, an exact tie: the canonical first, (0, 0).
  owner.problem.k.corners = corners(90.0, 130.0, 40.0, 60.0);
  CHECK(reading_of(owner) == std::array<int, 2>{0, 0});
  // THE TIE (P6-R63 (2)): the member's reading 0 moved by one ulp: (0, 0) lies one ulp
  // off, (1, 1) exactly on; physically equal placements within B: the canonical first.
  auto moved = owner;
  moved.problem.readings[0].O[0] = std::nextafter(100.0, 0.0);
  CHECK(reading_of(moved) == std::array<int, 2>{0, 0});
  // The member's box mirrored: (0, 1) and (1, 0) at 0: (0, 1), which the first matched
  // pair would not take (m30).
  owner.problem.k.corners = corners(70.0, 110.0, 40.0, 60.0);
  CHECK(reading_of(owner) == std::array<int, 2>{0, 1});
  auto a = lookup.Find3D(owner, OnConductor3);
  CHECK(!a.candidates[0].reading_no_box);
  CHECK(a.candidates[0].placed.frame == kMirrorX);
  CHECK(a.candidates[0].placed.origin == std::array<double, 2>{100.0, 50.0});
  // The plan record's reading compared: another pair is READING-DIFFERS (the run's kept).
  owner.plan_reading["rep"] = {0, 0};
  a = lookup.Find3D(owner, OnConductor3);
  CHECK(a.candidates[0].reading_differs);
  CHECK(a.candidates[0].reading.i_m == 1);
  owner.plan_reading["rep"] = {0, 1};
  CHECK(!lookup.Find3D(owner, OnConductor3).candidates[0].reading_differs);
  // No box on the member or on the entry: the first matched pair, READING-NO-BOX.
  owner.box = false;
  a = lookup.Find3D(owner, OnConductor3);
  CHECK(a.candidates[0].reading_no_box);
  CHECK(a.candidates[0].reading.i_m == 0);
  LookupCounts counts;
  CountAnswer(counts, false, 0, 1000, a);
  CHECK(counts.reading_no_box == 1);
  CHECK(counts.answers.at({false, 0, LookupReason::kServed}) ==
        std::array<std::int64_t, 2>{1, 1000});
}

TEST_CASE("IdentificationV2 lookup: the exact comparison of squared distances and the "
          "bottleneck's ties",
          "[identificationv2][lookup][Serial]")
{
  const double o[2] = {0.0, 0.0};
  // 1 + 2^-52 and 1 on one axis: their squares differ below the filter's bound.
  const double p[2] = {1.0 + 0x1p-52, 0.0}, q[2] = {1.0, 0.0};
  CHECK(CompareSquaredDistances(p, o, q, o) == 1);
  CHECK(CompareSquaredDistances(q, o, p, o) == -1);
  CHECK(CompareSquaredDistances(p, o, p, o) == 0);
  // (3, 4) and (5, 0): 25 = 25 exactly, on different axes.
  const double a[2] = {3.0, 4.0}, b[2] = {5.0, 0.0};
  CHECK(CompareSquaredDistances(a, o, b, o) == 0);
  // Equal in binary64, not exactly: |(1 + 2^-52, 0)|^2 against |(1 + 2^-52, 2^-60)|^2
  // differ by 2^-120 (decided by the expansions, not by the rounded values).
  const double c[2] = {1.0 + 0x1p-52, 0.0}, d[2] = {1.0 + 0x1p-52, 0x1p-60};
  CHECK(CompareSquaredDistances(c, o, d, o) == -1);
  CHECK(CompareSquaredDistances(d, o, c, o) == 1);
  const double tiny[2] = {0x1p-120, 0.0};
  CHECK_THROWS_AS(CompareSquaredDistances(tiny, o, p, o), LookupInputError);
  CHECK_THROWS_WITH(CompareSquaredDistances(tiny, o, p, o),
                    "identification v2 lookup: a box corner coordinate 0x1p-120 outside "
                    "the exact predicates' input domain");
  // Equal boxes: an exact tie keeps the earlier; a nearer later one is taken.
  const std::array<double, 8> m = {0, 0, 1, 0, 1, 1, 0, 1};
  const std::array<double, 8> turned = {1, 1, 0, 1, 0, 0, 1, 0},
                              moved = {0, 0, 1, 0, 1, 1, 0, 2};
  CHECK(NearestPlacedBox({turned, m}, m) == 0);
  CHECK(NearestPlacedBox({moved, turned}, m) == 1);
  CHECK(NearestPlacedBox({moved}, m) == 0);
  // THE TIE RULE (READING-TIE.md): a box one ulp off the member's, then the member's own:
  // bound 0 the nearer; within the bound the canonical first; beyond it the nearer.
  const double s = 0x1p-49;  // one ulp at 10 and 11
  const std::array<double, 8> own = {10, 10, 11, 10, 11, 11, 10, 11},
                              off = {10 + s, 10, 11 + s, 10, 11 + s, 11, 10 + s, 11},
                              half = {10.5, 10, 11.5, 10, 11.5, 11, 10.5, 11};
  CHECK(NearestPlacedBox({off, own}, own) == 1);
  CHECK(NearestPlacedBox({off, own}, own, 1.0e-9) == 0);
  CHECK(NearestPlacedBox({half, own}, own, 1.0e-9) == 1);
  CHECK(NearestPlacedBox({half, own}, own, 0.5) == 0);  // d 0.5 = B: tied, exactly
  // d_min > 0 (the rule's second test, A^2 <= 4 B^2 D_min): two boxes 0.5 off, the first
  // 2^-40 farther (within 1e-9: tied, the canonical first) or 2^-20 farther (beyond).
  const std::array<double, 8> near_tie = {10.5 + 0x1p-40, 10, 11.5 + 0x1p-40, 10,
                                          11.5 + 0x1p-40, 11, 10.5 + 0x1p-40, 11},
                              far_tie = {10.5 + 0x1p-20, 10, 11.5 + 0x1p-20, 10,
                                         11.5 + 0x1p-20, 11, 10.5 + 0x1p-20, 11};
  CHECK(NearestPlacedBox({near_tie, half}, own, 1.0e-9) == 0);
  CHECK(NearestPlacedBox({far_tie, half}, own, 1.0e-9) == 1);
  CHECK(NearestPlacedBox({near_tie, half}, own) == 1);
  CHECK(ReadingTieBound(8000.0, 34.4) == 2.0 * (0x1p-47 * 8000.0 + 0x1p-36 * 34.4));
  CHECK(ReadingTieBound(8000.0, 34.4) < 1.2e-9);  // the text's 2E on the chips' records
}

TEST_CASE("IdentificationV2 lookup: the group map by position, each group on its own "
          "contacts' plane (7.7)",
          "[identificationv2][lookup][Serial]")
{
  const auto near = Straight(0.01);
  auto two = Entry3D("two", 1, near), plain = Entry3D("plain", 2, near);
  two.build.entry["groups"] = json::array({json::object(), json::object()});
  const auto library = Planted({two, plain});
  // "two": group 0 on the own sheet (z = z0 = 0), group 1 on the facing sheet (z = 5 um).
  double facing_edge = 5.0;
  std::int32_t facing_conductor = 1;
  std::optional<StoreRefusal> refusal;
  const ContactsFunction contacts = [&](const LibraryEntry &e)
  {
    SheetContacts c;
    c.refusal = refusal;
    c.rows.push_back({0, {0.0, 1.0, 0.0}, 0});
    if (e.build.row.name == "two")
    {
      c.rows.push_back({1, {2.0, 3.0, 5.0}, 1});
    }
    return c;
  };
  // The own plane holds conductor 0 everywhere; the facing plane conductor 1.
  const PlaneMetalFunction metal =
      [&](std::int64_t, int plane, const std::array<double, 2> &)
  { return (plane == 0) ? PlaneMetal{0, 5.0} : PlaneMetal{facing_conductor, facing_edge}; };
  auto owner = Owner(Straight(0.0));
  SECTION("a facing contact reads the facing plane's metal, never the near plane's (m25)")
  {
    LibraryLookup lookup(library, {}, contacts);
    const auto a = lookup.Find3D(owner, metal);
    REQUIRE(Names(library, a) == std::vector<std::string>{"two", "plain"});
    CHECK(a.candidates[0].group_off == std::vector<std::int64_t>{0, 1, 2});
    CHECK(a.candidates[0].group_conductors == std::vector<std::int32_t>{0, 1});
    // The member's substrate on the other side: s_z = -1, the flags keep their meaning.
    owner.substrate_side = -1;
    LibraryLookup mirrored(library, {}, contacts);
    const auto b = mirrored.Find3D(owner, metal);
    CHECK(b.candidates[0].placed.s_z == -1);
    CHECK(b.candidates[0].group_conductors == std::vector<std::int32_t>{0, 1});
  }
  SECTION("a group whose rows are all ambiguous, or off the metal: GROUP-UNMAPPED, passed")
  {
    facing_edge = 0.2;  // closer than delta = t R + OveretchDepth = 0.3 um
    LibraryLookup lookup(library, {}, contacts);
    auto a = lookup.Find3D(owner, metal);
    CHECK(Names(library, a) == std::vector<std::string>{"plain"});
    CHECK(LookupReasonCode(a.fallback) == "GROUP-UNMAPPED");
    facing_edge = 5.0, facing_conductor = -1;
    LibraryLookup off(library, {}, contacts);
    a = off.Find3D(owner, metal);
    CHECK(Names(library, a) == std::vector<std::string>{"plain"});
    CHECK(a.fallback == LookupReason::kGroupUnmapped);
  }
  SECTION("the contact rows refused by the archive's checks: STAMP with the check")
  {
    refusal = StoreRefusal{"ZIP", "planted"};
    LibraryLookup lookup(library, {}, contacts);
    const auto a = lookup.Find3D(owner, metal);
    CHECK(a.reason == LookupReason::kStamp);
    CHECK(a.cause == "ZIP");
  }
}

namespace
{

// A section problem: the own metal on x > 0 to the box's end, curvature kappa (1 / um).
SectionProblem Section(double kappa)
{
  SectionProblem s;
  s.disc = "[\"planted section\"]";
  s.R = 10.0, s.a = 30.0;
  s.x0[0] = {0.0}, s.x1[0] = {30.0};
  s.kind[0] = {kKindOwn};
  s.group[0] = {0};
  s.own_group = 0;
  s.kappa = kappa;
  return s;
}

LibraryEntry EntrySection(const std::string &name, std::int64_t rank,
                          const SectionProblem &s, const std::string &state = "BUILT",
                          int K = kModeCount)
{
  LibraryEntry e;
  e.build.row = {"SECTION", "key-" + name, "", name, "", state, true, rank};
  e.build.entry = json::object(
      {{"smp", json::object()},
       {"substrate_side", 1},
       {"flags", json::array()},
       {"box_of", nullptr},
       {"not_built",
        (state == "NOT-BUILT") ? json::object({{"cause", "CONTENT"}}) : json(nullptr)}});
  e.record.K = static_cast<std::uint8_t>(K);
  e.section = s;
  return e;
}

LookupStation Station()
{
  LookupStation s;
  s.station = 11;
  s.problem = Section(0.0);
  s.substrate_side = 1;
  s.sheet = "sheet A";
  s.length_pm = 500;
  return s;
}

}  // namespace

TEST_CASE("IdentificationV2 lookup: a station's scan in rank ends at its first WALL (M4)",
          "[identificationv2][lookup][Serial]")
{
  const auto near = Section(0.0), far = Section(0.001);  // |dkappa| a^2 / 2 = 0.45 > t
  auto clipped = EntrySection("s2", 2, near);
  clipped.build.entry["flags"] = json::array({"CLIPPED-BOX"});
  const std::vector<LibraryEntry> all = {
      EntrySection("w", 3, near, "WALL"), EntrySection("s4", 4, near), clipped,
      EntrySection("s1", 1, near, "NOT-BUILT"), EntrySection("f", 0, far)};
  const auto answer_of = [](std::vector<LibraryEntry> entries, const LookupStation &s)
  {
    const auto library = Planted(std::move(entries));
    LibraryLookup lookup(library, {}, OneContact);
    auto a = lookup.FindStation(s);
    return std::make_pair(Names(library, a), a);
  };
  auto [names, a] = answer_of(all, Station());
  CHECK(names == std::vector<std::string>{"s2"});  // s4 lies beyond the WALL in rank
  CHECK(a.reason == LookupReason::kServed);
  CHECK(a.fallback == LookupReason::kWall);  // P7 refusing s2: the scan reaches the WALL
  CHECK(a.clipped);
  REQUIRE(a.candidates.size() == 1);
  CHECK(a.candidates[0].placed.s_z == -1);  // WR-R22: up away from the member's substrate
  std::tie(names, a) = answer_of({all[0], all[3], all[4]}, Station());
  CHECK(LookupReasonCode(a.reason) == "WALL");
  std::tie(names, a) = answer_of({all[1], all[3]}, Station());
  CHECK(names == std::vector<std::string>{"s4"});
  CHECK(a.fallback == LookupReason::kNotBuilt);
  CHECK(a.fallback_cause == "CONTENT");
  CHECK(!a.clipped);
  std::tie(names, a) = answer_of({EntrySection("k", 1, near, "BUILT", 80)}, Station());
  CHECK(a.reason == LookupReason::kKShort);
  std::tie(names, a) = answer_of({all[4]}, Station());
  CHECK(a.reason == LookupReason::kNoModel);
  auto other_side = Station();
  other_side.substrate_side = -1;
  std::tie(names, a) = answer_of({all[1]}, other_side);
  CHECK(a.candidates.at(0).placed.s_z == 1);  // the entry's side (+1) decides nothing
  other_side.substrate_side = 0;
  std::tie(names, a) = answer_of({all[1]}, other_side);
  CHECK(LookupReasonCode(a.reason) == "SHEET-SIDE");
  auto broken = Station();
  broken.problem.own_group = 5;
  CHECK_THROWS_AS(answer_of({all[1]}, broken), std::runtime_error);
}

TEST_CASE(
    "IdentificationV2 lookup: an entry built for a box, found by three equalities and "
    "never offered by M (7.10)",
    "[identificationv2][lookup][Serial]")
{
  const json record = json::object({{"readings", json::array({1.5, 2})}, {"K", 160}});
  const json declared = json::object({{"Index", 1}, {"BoundingBox", json::array({0, 1})}});
  const json other = json::object({{"Index", 2}, {"BoundingBox", json::array({0, 1})}});
  const auto box_of = [&](const std::string &parent)
  {
    return json::object({{"parent", parent},
                         {"region", json::object()},
                         {"region_sha256", "0"},
                         {"declared", declared}});
  };
  const auto near = Straight(0.01);
  // The box entry holds the owner's problem record and a problem within t: no rank.
  auto box = Entry3D("p-box", 1, near);
  box.build.row.rank.reset();
  box.build.entry["box_of"] = box_of("p");
  box.build.entry["problem"] = record;
  auto unbuilt = box;
  unbuilt.build.row.name = "q-box", unbuilt.build.row.state = "NOT-BUILT";
  unbuilt.build.entry["box_of"] = box_of("q");
  auto owner = Owner(Straight(0.0));
  owner.record = json::object({{"K", 160}, {"readings", json::array({1.5, 2.0})}});
  LookupOptions options;
  options.boxes = {declared, other};
  SECTION("3D")
  {
    const auto library =
        Planted({box, unbuilt, Entry3D("p", 2, near), Entry3D("q", 1, near)});
    LibraryLookup lookup(library, options, OneContact);
    auto a = lookup.Find3D(owner, OnConductor3);
    REQUIRE(Names(library, a) == std::vector<std::string>{"q", "p"});
    CHECK(a.candidates[0].box_entry == std::vector<std::int64_t>{-1, -1});  // NOT-BUILT
    CHECK(a.candidates[1].box_entry == std::vector<std::int64_t>{0, -1});
    owner.record = nullptr;
    a = lookup.Find3D(owner, OnConductor3);
    CHECK(a.candidates[1].box_entry == std::vector<std::int64_t>{-1, -1});
  }
  SECTION("a station")
  {
    auto sbox = EntrySection("s-box", 1, Section(0.0));
    sbox.build.row.rank.reset();
    sbox.build.entry["box_of"] = box_of("s");
    sbox.build.entry["smp"] = record;
    const auto library = Planted({sbox, EntrySection("s", 1, Section(0.0))});
    LibraryLookup lookup(library, options, OneContact);
    auto station = Station();
    station.smp = owner.record;
    const auto a = lookup.FindStation(station);
    REQUIRE(Names(library, a) == std::vector<std::string>{"s"});
    CHECK(a.candidates[0].box_entry == std::vector<std::int64_t>{0, -1});
  }
}

TEST_CASE(
    "IdentificationV2 lookup: a reading pair the distance refuses by name, and whether "
    "it could change the serving entry (P6-R55)",
    "[identificationv2][lookup][Serial]")
{
  // The owner holds a piece one ulp long at x = X = 2^42 R (an ulp there, 2^-10 R, is
  // longer than the subdivision's t / 64) between two pieces of the representative that
  // each hold one of its ends within t and not the other: its midpoint rounds to an end
  // (cause kInput). The owner also holds the two pieces. The ends are placed in binary128
  // (long double on this platform).
  const double T = kMatchingToleranceR, X = 0x1p42, q = X + 0x1p-10;
  double e1 = static_cast<double>(static_cast<long double>(X) - T);
  if (static_cast<long double>(e1) < static_cast<long double>(X) - T)
  {
    e1 = std::nextafter(e1, 2.0 * X);
  }
  double e2 = static_cast<double>(static_cast<long double>(q) + T);
  if (static_cast<long double>(e2) > static_cast<long double>(q) + T)
  {
    e2 = std::nextafter(e2, 0.0);
  }
  REQUIRE(static_cast<long double>(q) - e1 > T);
  REQUIRE(static_cast<long double>(e2) - X > T);
  const auto with = [&](bool tiny)
  {
    auto p = Straight(0.0);
    auto &r = p.readings[0];
    r.s = {X - 6.0, 0.0, X + 6.0, 0.0};
    r.a = {X - 5.0, 0.0, e2, 0.0}, r.b = {e1, 0.0, X + 5.0, 0.0};
    p.lab = {0, 0}, p.cond = {0, 0}, p.maxdepth = {4.0, 4.0};
    if (tiny)
    {
      r.a.insert(r.a.end(), {X, 0.0}), r.b.insert(r.b.end(), {q, 0.0});
      p.lab.push_back(0), p.cond.push_back(0), p.maxdepth.push_back(4.0);
    }
    return p;
  };
  const auto owner = Owner(with(true));
  REQUIRE(Within3D(owner.problem, 0, with(false), 0, T).cause ==
          static_cast<std::uint8_t>(Cause3D::kInput));
  // Alone: refused, no candidate: it could change the serving entry.
  auto library = Planted({Entry3D("gap", 1, with(false))});
  LibraryLookup alone(library, {}, OneContact);
  auto a = alone.Find3D(owner, OnConductor3);
  CHECK(a.reason == LookupReason::kNoModel);
  CHECK(a.refused == std::vector<std::array<std::int64_t, 3>>{{0, 0, 0}});
  CHECK(a.refused_pairs == 1);
  CHECK(a.refused_serving == 1);
  // Before a served entry in rank: it could; after it: it could not.
  library = Planted({Entry3D("gap", 1, with(false)), Entry3D("same", 2, with(true))});
  LibraryLookup before(library, {}, OneContact);
  a = before.Find3D(owner, OnConductor3);
  CHECK(Names(library, a) == std::vector<std::string>{"same"});
  CHECK(a.refused_serving == 1);
  library = Planted({Entry3D("gap", 3, with(false)), Entry3D("same", 2, with(true))});
  LibraryLookup after(library, {}, OneContact);
  a = after.Find3D(owner, OnConductor3);
  CHECK(a.refused_pairs == 1);
  CHECK(a.refused_serving == 0);
}

TEST_CASE(
    "IdentificationV2 lookup: a pair the finder admits but the distance puts beyond t "
    "is no candidate (M2; P6-R64)",
    "[identificationv2][lookup][Serial]")
{
  const double t = kMatchingToleranceR;
  const auto rep = Straight(t + 1.0e-7), member = Straight(0.0);
  REQUIRE(BucketKey3D(rep, t) == BucketKey3D(member, t));
  REQUIRE(FinderAdmits3D(FinderNumbers3D(rep, 0), FinderNumbers3D(member, 0), t));
  REQUIRE(!Within3D(member, 0, rep, 0, t).within);
  const auto library = Planted({Entry3D("r1", 1, rep)});
  LibraryLookup lookup(library, {}, OneContact);
  const auto a = lookup.Find3D(Owner(member), OnConductor3);
  CHECK(LookupReasonCode(a.reason) == "NO-MODEL");
  CHECK(a.candidates.empty());
  CHECK(a.refused.empty());
}

TEST_CASE("IdentificationV2 lookup: a refused pair ranked after a station's first WALL "
          "cannot change the serving entry (P6-R55, R64)",
          "[identificationv2][lookup][Serial]")
{
  // Two BUILT sections the distance refuses as input (R outside S0's domain), ranked
  // before (1) and after (5) the WALL (3): only the first could change the answer.
  auto bad1 = EntrySection("bad1", 1, Section(0.0)),
       bad5 = EntrySection("bad5", 5, Section(0.0));
  bad1.section->R = 0x1p-200, bad5.section->R = 0x1p-200;
  const auto library = Planted({EntrySection("w", 3, Section(0.0), "WALL"), bad1, bad5});
  LibraryLookup lookup(library, {}, OneContact);
  const auto a = lookup.FindStation(Station());
  CHECK(LookupReasonCode(a.reason) == "WALL");
  CHECK(a.refused_pairs == 2);
  CHECK(a.refused_serving == 1);
}

TEST_CASE("IdentificationV2 lookup: a key published twice is answered by its served build "
          "(SCH-R22; review 1, MAJOR-1)",
          "[identificationv2][lookup][Serial]")
{
  // The synthetic store of test/identificationv2/p6store/make_store.py: c80 (3D) and s80 (a
  // section) hold b0001 (NOT-BUILT, CONDUCTORS: superseded) and b0002 (NOT-BUILT,
  // MESH-GATE: served). A member equal to the served representative (within t) is answered
  // by b0002.
  const auto store = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6" / "store";
  const auto library = ReadLibrary(store, StoreReadOptions{});
  REQUIRE(!library.index.refusal);
  LibraryLookup lookup(library, {}, OneContact);
  std::size_t answered = 0;
  for (const auto &entry : library.entries)
  {
    const auto &name = entry.build.row.name;
    if (name.substr(name.size() - 5) != "b0002")
    {
      continue;
    }
    CAPTURE(name);
    auto station = Station();
    if (entry.section)
    {
      station.problem = *entry.section;
    }
    REQUIRE((entry.problem || entry.section));
    const auto a = entry.problem ? lookup.Find3D(Owner(*entry.problem), OnConductor3)
                                 : lookup.FindStation(station);
    CHECK(LookupReasonCode(a.reason) == "NOT-BUILT");
    CHECK(a.cause == "MESH-GATE");  // b0001's cause is CONDUCTORS
    CHECK(a.candidates.empty());
    answered++;
  }
  CHECK(answered == 2);
}

TEST_CASE(
    "IdentificationV2 lookup: an archive error of a candidate's contacts passes on to "
    "the next candidate in rank; the input checks' own error type (P6-R24, R64)",
    "[identificationv2][lookup][Serial]")
{
  const auto near = Straight(0.01);
  const auto library = Planted({Entry3D("r3", 3, near), Entry3D("r4", 4, near)});
  LibraryLookup lookup(library, {},
                       [](const LibraryEntry &e)
                       {
                         if (e.build.row.name == "r3")
                         {
                           throw std::runtime_error("planted: entry.npz unreadable");
                         }
                         return OneContact(e);
                       });
  const auto a = lookup.Find3D(Owner(Straight(0.0)), OnConductor3);
  CHECK(Names(library, a) == std::vector<std::string>{"r4"});
  CHECK(LookupReasonCode(a.reason) == "SERVED");
  CHECK(LookupReasonCode(a.fallback) == "STAMP");
  CHECK(a.fallback_cause == "ZIP");
  // The input checks throw the lookup's own type; any other error passes on as it is.
  auto bad = Owner(Straight(0.0));
  bad.problem.own.clear();
  CHECK_THROWS_AS(lookup.Find3D(bad, OnConductor3), LookupInputError);
  const PlaneMetalFunction failing = [](std::int64_t, int,
                                        const std::array<double, 2> &) -> PlaneMetal
  { throw std::logic_error("planted metal"); };
  CHECK_THROWS_AS(lookup.Find3D(Owner(Straight(0.0)), failing), std::logic_error);
}

TEST_CASE("IdentificationV2 lookup: the exact turn sign",
          "[identificationv2][lookup][Serial]")
{
  const double a[2] = {0.0, 0.0}, b[2] = {1.0, 0.0}, up[2] = {1.0, 1.0},
               down[2] = {1.0, -1.0}, on[2] = {2.0, 0.0};
  CHECK(ExactTurnSign(a, b, up) == 1);
  CHECK(ExactTurnSign(a, b, down) == -1);
  CHECK(ExactTurnSign(a, b, on) == 0);
  // One ulp off the line: decided exactly.
  const double off[2] = {2.0, 0x1p-60};
  CHECK(ExactTurnSign(a, b, off) == 1);
  // The metal side of the piece a -> b (P6-R64): left, right, along.
  const double left[2] = {0.0, 1.0}, right[2] = {0.0, -1.0}, along[2] = {1.0, 0.0};
  CHECK(ExactSideSign(a, b, left) == 1);
  CHECK(ExactSideSign(a, b, right) == -1);
  CHECK(ExactSideSign(a, b, along) == 0);
  CHECK(ExactSideSign(a, b, off) == 1);
}

TEST_CASE("IdentificationV2 lookup: the lookup timed on a chip's records (gated)",
          "[identificationv2][lookup][Serial]")
{
  // THE TIMING GATE (design note 12.3: at most 30 s a chip for its 3D owners): every
  // problem of each record file of the directory looked up in the library of the record's
  // representatives (rep, in its order: the stored rank), with one contact and one
  // conductor (the group map's cost with real contacts is not timed here). The records are
  // drawn from chips: they never enter the tree.
  const char *dir = std::getenv("PALACE_IDV2_LOOKUP_CHIP_RECORDS");
  if (!dir || !*dir)
  {
    SKIP("Set PALACE_IDV2_LOOKUP_CHIP_RECORDS to a directory holding chip record files");
  }
  std::map<std::string, std::vector<fs::path>> chips;  // chip-<x>-<kind>.npz by chip
  for (const auto &file : fs::directory_iterator(dir))
  {
    const auto name = file.path().filename().string();
    if (name.rfind("chip-", 0) == 0 && file.path().extension() == ".npz")
    {
      chips[name.substr(0, 6)].push_back(file.path());
    }
  }
  REQUIRE(!chips.empty());
  for (auto &[chip, files] : chips)
  {
    std::sort(files.begin(), files.end());
    double seconds = 0.0;
    std::int64_t owners = 0;
    std::map<std::string_view, std::int64_t> reasons;
    for (const auto &path : files)
    {
      const auto z = npy::ReadNpz(path);
      const auto problems = keysio::Problems3D(z);
      const auto rep = keysio::Values<std::int64_t>(z, "rep", "<i8");
      std::vector<LibraryEntry> entries;
      for (std::size_t k = 0; k < rep.size(); k++)
      {
        entries.push_back(Entry3D("rep" + std::to_string(k), static_cast<std::int64_t>(k),
                                  problems.at(static_cast<std::size_t>(rep[k]))));
      }
      const auto library = Planted(std::move(entries));
      const auto t0 = std::chrono::steady_clock::now();
      LibraryLookup lookup(library, {}, OneContact);
      for (std::size_t o = 0; o < problems.size(); o++)
      {
        auto owner = Owner(problems[o]);
        owner.owner = static_cast<std::int64_t>(o);
        reasons[LookupReasonCode(lookup.Find3D(owner, OnConductor3).reason)]++;
      }
      seconds +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      owners += static_cast<std::int64_t>(problems.size());
      UNSCOPED_INFO(path.filename().string() << ": " << problems.size() << " owners, "
                                             << rep.size() << " representatives");
    }
    for (const auto &[code, n] : reasons)
    {
      WARN(chip << " " << code << " " << n);
    }
    WARN(chip << ": " << owners << " 3D owners looked up in " << seconds << " s");
    CHECK(reasons["SERVED"] == owners);  // every member within t of its representative
    CHECK(seconds <= 30.0);
  }
}

TEST_CASE(
    "IdentificationV2 lookup: the reading on a version-2 entry's stored box, at a tie "
    "and one unit in the last place apart (page 7e)",
    "[identificationv2][lookup][Serial]")
{
  // test/identificationv2/p6store/make_store.py's page-7e store (tools/schema2-r13.py): its
  // one BUILT build, version 2, has two readings (the build frame and its mirror in y) with
  // the same arrays, so all four pairs match, and its K record's box [-2, 2] x [-1, 3] um
  // in the frame of problem.frames, READ FROM THE FILE (ruling P6-R67), not planted.
  const auto store =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6v2" / "store-v2";
  const auto library = ReadLibrary(store, StoreReadOptions{});
  REQUIRE(!library.index.refusal);
  const auto rep =
      std::find_if(library.entries.begin(), library.entries.end(),
                   [](const LibraryEntry &e) { return e.build.row.state == "BUILT"; });
  REQUIRE(rep != library.entries.end());
  REQUIRE(!rep->refusal);
  REQUIRE(rep->problem);
  REQUIRE(rep->record_box);
  CHECK(rep->record.box == std::array<double, 4>{-2.0, 2.0, -1.0, 3.0});
  // The member: the representative's problem with both readings at (100, 50) um.
  auto owner = Owner(*rep->problem);
  owner.substrate_side = -1;  // the store's builds'
  for (auto &r : owner.problem.readings)
  {
    r.O = {100.0, 50.0};
  }
  owner.box = true;
  const auto corners = [](double x0, double x1, double y0, double y1)  // the tool's order
  { return std::array<double, 8>{x0, y0, x0, y1, x1, y0, x1, y1}; };
  LibraryLookup lookup(library, {}, OneContact);
  const auto first = [&](const LookupOwner3D &o)
  {
    const auto a = lookup.Find3D(o, OnConductor3);
    REQUIRE(!a.candidates.empty());
    CHECK(a.candidates[0].entry == static_cast<std::size_t>(rep - library.entries.begin()));
    CHECK(!a.candidates[0].reading_no_box);
    return a.candidates[0];
  };
  const auto pair_of = [&](const LookupOwner3D &o)
  {
    const auto c = first(o);
    return std::array<int, 2>{c.reading.i_r, c.reading.i_m};
  };
  // The member's box where the identity places the stored box: (0, 0) and (1, 1) at
  // bottleneck 0, an exact tie: the canonical first.
  owner.problem.k.corners = corners(98.0, 102.0, 49.0, 53.0);
  CHECK(pair_of(owner) == std::array<int, 2>{0, 0});
  // One unit in the last place apart: the member's reading 0 moved by one ulp either way,
  // so (0, 0) lies one ulp off and (1, 1) exactly on: within B, the canonical first.
  for (const double x : {std::nextafter(100.0, 0.0), std::nextafter(100.0, 200.0)})
  {
    auto moved = owner;
    moved.problem.readings[0].O[0] = x;
    CHECK(pair_of(moved) == std::array<int, 2>{0, 0});
  }
  // Beyond B (1e-6 um; B is about 1e-10 um here): the nearer, (1, 1).
  auto far = owner;
  far.problem.readings[0].O[0] = 100.0 + 1e-6;
  CHECK(pair_of(far) == std::array<int, 2>{1, 1});
  // The member's box where the mirror places the stored box (y in [47, 51] um): (0, 1) and
  // (1, 0) at 0, the canonical (0, 1), which the first matched pair would not take.
  owner.problem.k.corners = corners(98.0, 102.0, 47.0, 51.0);
  const auto mirrored = first(owner);
  CHECK(std::array<int, 2>{mirrored.reading.i_r, mirrored.reading.i_m} ==
        std::array<int, 2>{0, 1});
  CHECK(mirrored.placed.frame == std::array<double, 4>{1.0, 0.0, 0.0, -1.0});
  // The same entry without its box (a version-1 entry's case): the first pair,
  // READING-NO-BOX.
  auto without = library;
  without.entries[static_cast<std::size_t>(rep - library.entries.begin())].record_box =
      false;
  LibraryLookup no_box(without, {}, OneContact);
  const auto a = no_box.Find3D(owner, OnConductor3);
  REQUIRE(!a.candidates.empty());
  CHECK(a.candidates[0].reading_no_box);
  CHECK(a.candidates[0].reading.i_m == 0);
}

namespace
{

// THE INDEX'S SYNTHETIC STORE (WR-R25 (B)): sections of a neighbour's gap end at -gap (a
// ground interval from -a; none at gap >= a) and an own strip end at width (clipped at a),
// in two buckets (plain; facing at g = 6 with a facing ground from facing_end). Drawn
// numbers at the store's 1-pm grid (Pm); planted ones as given. An invalid R makes a
// problem its own checks refuse (Within2D's input refusal for every station of its bucket).
double Pm(double x)
{
  return std::round(x * 1e6) / 1e6;
}

SectionProblem Strip(double gap, double width, bool facing = false, double facing_end = 0.0)
{
  auto s = Section(0.0);
  s.x1[0] = {std::min(width, s.a)};
  if (gap < s.a)
  {
    s.x0[0] = {-s.a, 0.0}, s.x1[0] = {-gap, s.x1[0][0]};
    s.kind[0] = {kKindGround, kKindOwn}, s.group[0] = {1, 0};
  }
  if (facing)
  {
    s.disc = "[\"planted facing section\"]";
    s.facing = true, s.g = 6.0;
    s.x0[1] = {facing_end}, s.x1[1] = {s.a}, s.kind[1] = {kKindGround}, s.group[1] = {2};
  }
  return s;
}

struct Lcg  // a fixed sequence: the store is the same on every machine
{
  std::uint64_t x = 88172645463325252ull;
  double operator()(double lo, double hi)
  {
    x = x * 6364136223846793005ull + 1442695040888963407ull;
    return lo + (hi - lo) * static_cast<double>(x >> 11) * 0x1.0p-53;
  }
};

}  // namespace

TEST_CASE("IdentificationV2 lookup: the index inside a section bucket tests a superset of "
          "the representatives within t and of the input refusals, near ties at t's edge "
          "among them (WR-R25 (B))",
          "[identificationv2][lookup][Serial]")
{
  const double a = 30.0, tR = kMatchingToleranceR * 10.0;  // t R = 0.2 um
  Lcg draw;
  Library library;
  std::vector<SectionProblem> made;
  for (int i = 0; i < 20000; i++)
  {
    const bool facing = i % 4 == 3, none = i % 50 == 0, clipped = i % 7 == 0;
    auto s = Strip(none ? a : Pm(draw(0.5, 29.9)), clipped ? a : Pm(draw(0.5, 29.9)),
                   facing, Pm(draw(-29.9, 29.9)));
    s.R = (i % 997 == 5) ? -1.0 : s.R;  // its own checks refuse it
    made.push_back(s);
  }
  // Mode (ii)'s band: representatives with no end within but one at |x| near a - 2 t R.
  for (const double d : {-1e-6, -4e-15, 0.0, 4e-15, 1e-6})
  {
    made.push_back(Strip(a - 2.0 * tR + d, a));
    made.push_back(Strip(a - 2.0 * tR + 0.15 + d, a));  // within t of a shallow end
  }
  for (std::size_t i = 0; i < made.size(); i++)
  {
    library.entries.push_back(
        EntrySection("x" + std::to_string(i), static_cast<std::int64_t>(i) + 1, made[i]));
  }
  // The stations: drawn; near ties (a facing representative's facing end moved by t R
  // and by t R plus or minus 1e-12, 4e-15 um: its sheet-0 widths kept, as the narrow
  // clause would refuse a width moved by t R); mode (ii) stations (no end at depth but
  // the served edge: one shallow ground end, or none).
  std::vector<SectionProblem> stations;
  for (int k = 0; k < 100; k++)
  {
    stations.push_back(
        Strip(Pm(draw(0.5, 29.9)), Pm(draw(0.5, 29.9)), k % 4 == 3, Pm(draw(-29.9, 29.9))));
  }
  const auto tie_of = [](int k) { return static_cast<std::size_t>(4 * (79 * k + 4) + 3); };
  for (int k = 0; k < 60; k++)  // a facing representative, its facing end moved alone
  {
    const auto &e = made[tie_of(k)];  // facing: i % 4 == 3 (none of i % 997 == 5)
    const double d = std::array<double, 6>{0.0, 1e-12, -1e-12, 4e-15, -4e-15, 0.0}[k % 6];
    const double gap = e.x1[0].size() == 2 ? -e.x1[0][0] : a, width = e.x1[0].back();
    const double sign = (e.x0[1][0] > 0.0) ? -1.0 : 1.0;  // inside (-a, a)
    stations.push_back(Strip(gap, width, true, e.x0[1][0] + sign * (tR + d)));
  }
  stations.push_back(Strip(a - tR + 0.05, a));  // a shallow ground end at 29.85
  stations.push_back(Strip(a, a));              // no neighbour, the strip clipped
  LibraryLookup lookup(library, {}, [](const LibraryEntry &) { return SheetContacts{}; });
  std::int64_t tested = 0, within = 0, edge_in = 0, edge_out = 0;
  for (std::size_t k = 0; k < stations.size(); k++)
  {
    const auto &st = stations[k];
    REQUIRE(CheckSectionProblem(st).empty());
    const auto candidates = lookup.SectionCandidates(st);
    tested += static_cast<std::int64_t>(candidates.size());
    std::vector<std::size_t> needed;  // the plain scan's within t and input refusals
    for (std::size_t i = 0; i < made.size(); i++)
    {
      if (BucketKey2D(made[i]) != BucketKey2D(st))
      {
        continue;
      }
      const auto d = Within2D(st, made[i], kMatchingToleranceR);
      if (d.within || d.cause == static_cast<std::uint8_t>(Cause2D::kInput))
      {
        needed.push_back(i);
        within += d.within ? 1 : 0;
      }
      if (k >= 100 && k < 160 && i == tie_of(static_cast<int>(k) - 100))
      {
        (d.within ? edge_in : edge_out)++;
      }
    }
    CAPTURE(k);
    CHECK(
        std::includes(candidates.begin(), candidates.end(), needed.begin(), needed.end()));
  }
  CHECK(within > 0);
  CHECK(edge_in > 0);  // the near ties fall both ways at t's edge
  CHECK(edge_out > 0);
  // The index's reach: tens of representatives tested a station, not the bucket.
  CHECK(tested < 400 * static_cast<std::int64_t>(stations.size()));
  WARN("index: " << tested << " tested over " << stations.size() << " stations; " << within
                 << " within t; near ties " << edge_in << " in, " << edge_out << " out");
}
