// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P6, lane P6b, commit b4: THE HAND-OVER on planted arrays
// (design note 7.9, 8.1, 8.4, 12.6, 13.3; rulings P6-R17, R29, R55). Hand-made problems
// and chains only (no chip data).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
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
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2split.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
using json = nlohmann::json;
using Catch::Matchers::ContainsSubstring;

namespace
{

constexpr double kInf = std::numeric_limits<double>::infinity();
using Codes = std::vector<std::string_view>;

// A straight own edge along y = shift (R), one reading (as the lookup's cases).
Problem3D Edge(double shift)
{
  Problem3D p;
  p.profile = {0.2, 0.1, 90.0, 0.0, 0.0};
  p.cut_R = 4.0;
  p.lab = {0}, p.cond = {0}, p.maxdepth = {4.0}, p.own = {0};
  Reading3D r;
  r.a = {-6.0, shift}, r.b = {6.0, shift};
  r.s_off = {0, 2}, r.s = {-6.0, shift, 6.0, shift};
  for (int k = 0; k < kProbeCount; k++)
  {
    const auto x = ProbePoint(k);
    r.occ[2 * k] = (x[1] > shift) ? kKindOwn : kOccupancySubstrate;
    r.dn[2 * k] = std::abs(x[1] - shift), r.oc[2 * k] = (x[1] > shift) ? 0 : -1;
    r.occ[2 * k + 1] = kOccupancyUnread, r.dn[2 * k + 1] = kInf, r.oc[2 * k + 1] = -1;
  }
  p.readings.push_back(r);
  return p;
}

SectionProblem Section(double kappa)
{
  SectionProblem s;
  s.disc = "[\"planted section\"]";
  s.R = 10.0, s.a = 30.0;
  s.x0[0] = {0.0}, s.x1[0] = {30.0}, s.kind[0] = {kKindOwn}, s.group[0] = {0};
  s.own_group = 0, s.kappa = kappa;
  return s;
}

LibraryEntry Entry(const std::string &name, bool section)
{
  LibraryEntry e;
  e.build.row = {section ? "SECTION" : "3D", "key-" + name, "", name, "", "BUILT", true, 1};
  e.build.entry = json::object(
      {{"problem",
        json::object({{"frames", json::array({json::object(
                                     {{"O", json::array({0.0, 0.0})},
                                      {"M", json::array({json::array({1.0, 0.0}),
                                                         json::array({0.0, 1.0})})}})})}})},
       {"smp", json::object()},
       {"frame", json::object({{"z0", 0.0}})},
       {"substrate_side", 1},
       {"groups", json::array({json::object()})},
       {"flags", json::array()},
       {"box_of", nullptr},
       {"not_built", nullptr}});
  e.record.K = static_cast<std::uint8_t>(kModeCount);
  if (section)
  {
    e.section = Section(0.0);
  }
  else
  {
    e.problem = Edge(0.01);
  }
  return e;
}

// THE PLANTED RUN: four 3D owners (o0 served; o1 NO-MODEL, its stations on stretch 5; o2
// TRUNC-COND; o3 an owner's problem refused by its own checks), stations on stretch 5 (two
// served cells, then one beyond t) and stretch 9 (its sheet undecided), and two chains: a
// counterclockwise unit square (metal inside, on the left: four convex corners) and an
// open chain turning right (concave) at its middle node.
struct PlantedRun
{
  Library library;
  std::vector<LookupOwner3D> owners;
  OwnerSpans spans;
  LookupStations stations;
  std::vector<owners::KeptChain> chains;
  PlantedRun()
  {
    library.index.matching_radius = 10.0;
    library.entries = {Entry("rep", false), Entry("sec", true)};
    const std::array<double, 4> shifts = {0.0, 1.0, 0.0, 0.0};
    for (std::size_t o = 0; o < 4; o++)
    {
      LookupOwner3D owner;
      owner.owner = static_cast<std::int64_t>(o);
      owner.tier = (o == 2) ? split::kTierRawTruncCond : split::kTierCornerMember;
      owner.problem = Edge(shifts[o]);
      owner.substrate_side = 1;
      owner.length_pm = 1000 * static_cast<std::int64_t>(o + 1);
      owner.record = json::object({{"owner", o}, {"x", 0.5}});
      owners.push_back(owner);
    }
    owners[3].problem.own.clear();
    // o0 the whole square; o1 the open chain and the square across its start (xi 2.5 to
    // 0.5: its nodes at 0 and 3); o2 the square (TRUNC-COND: RAW, no WEDGE node); o3 none.
    spans.span_off = {0, 1, 3, 4, 4};
    spans.span_chain = {0, 1, 0, 0};
    spans.span_xi0 = {0.0, 0.0, 2.5, 0.0};
    spans.span_xi1 = {0.0, 2.0, 0.5, 3.0};
    spans.flags = {split::kOwnerWholeLoop, 0, 0, 0};
    spans.stretch_off = {0, 0, 1, 1, 1};
    spans.stretch = {5};
    const std::array<double, 4> kappa = {0.0, 0.0, 0.001, 0.0};
    const std::array<std::int32_t, 4> stretch = {5, 5, 5, 9};
    for (std::size_t s = 0; s < 4; s++)
    {
      LookupStation st;
      st.station = static_cast<std::int64_t>(s);
      st.problem = Section(kappa[s]);
      st.substrate_side = (s == 3) ? 0 : 1;
      st.sheet = "sheet B";
      st.length_pm = 250;
      stations.problems.push_back(st);
      stations.claim_kind.push_back((s == 3) ? 0 : 1);  // o1's 3D claim 5; a section home 9
      stations.stretch.push_back(stretch[s]);
      stations.claim.push_back(stretch[s]);
      stations.s_lo.push_back((s == 3) ? 0.0 : static_cast<double>(s));
      stations.s_hi.push_back((s == 3) ? 4.0 : static_cast<double>(s + 1));
    }
    owners::KeptChain square, open;
    square.x = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
    square.xi = {0, 1, 2, 3}, square.length = 4, square.closed = true;
    square.n_metal = {{0, 1, 0}, {-1, 0, 0}, {0, -1, 0}, {1, 0, 0}};  // inside: the left
    open.x = {{0, 0, 0}, {1, 0, 0}, {1, -1, 0}};
    open.xi = {0, 1, 2}, open.length = 2, open.closed = false;
    open.n_metal = {{0, 1, 0}, {1, 0, 0}};  // the left
    chains = {square, open};
  }
  HandOver Run()
  {
    LibraryLookup lookup(
        library, {}, [](const LibraryEntry &)
        { return SheetContacts{std::nullopt, {{0, {0.0, 1.0, 0.0}, 0}}}; });
    return LookupRun(
        lookup, StoreRunKind::kElectrostatic, owners, spans,
        [](std::int64_t, int, const std::array<double, 2> &) { return PlaneMetal{2, 5.0}; },
        stations, chains);
  }
};

HandOverPolicy Policy(bool error, bool fail_closed)
{
  HandOverPolicy p;
  p.unmatched = error ? ResponseCorrection::UnmatchedPolicy::ERROR
                      : ResponseCorrection::UnmatchedPolicy::WARN;
  p.geometry = fail_closed ? ResponseCorrection::GeometryFailurePolicy::FAIL_CLOSED
                           : ResponseCorrection::GeometryFailurePolicy::RECORD_RAW;
  return p;
}

}  // namespace

TEST_CASE("IdentificationV2 handover: the run's answers, runs, tier-3 answers and WEDGE "
          "nodes (7.9, 8.1, 12.6)",
          "[identificationv2][handover][Serial]")
{
  PlantedRun planted;
  const auto h = planted.Run();
  REQUIRE(h.owners.size() == 4);
  Codes reasons;
  for (const auto &a : h.owners)
  {
    reasons.push_back(LookupReasonCode(a.reason));
  }
  CHECK(reasons == Codes{"SERVED", "NO-MODEL", "TRUNC-COND", "INPUT-REFUSED"});
  CHECK_THAT(h.owners[3].cause, ContainsSubstring("own holds 1 or 2 conductors"));
  // The section home 9 (claim kind 0) SHEET-SIDE, then o1's 3D claim 5 (claim kind 1): two
  // served cells then one beyond t (two runs).
  REQUIRE(h.runs.size() == 3);
  CHECK(h.runs[0].claim_kind == 0);
  CHECK(h.runs[0].stretch == 9);
  CHECK(h.runs[0].answer.reason == LookupReason::kSheetSide);
  CHECK(h.runs[0].answer.cause == "sheet B");
  CHECK(h.runs[1].claim_kind == 1);
  CHECK(h.runs[1].stretch == 5);
  CHECK(h.runs[1].s_lo == 0.0);
  CHECK(h.runs[1].s_hi == 2.0);
  CHECK(h.runs[1].answer.reason == LookupReason::kServed);
  CHECK(h.runs[2].s_lo == 2.0);
  CHECK(h.runs[2].answer.reason == LookupReason::kNoModel);
  // o1's tier-3 answer: the runs of its claim 5.
  CHECK(h.owner_runs_off == std::vector<std::int64_t>{0, 0, 2, 2, 2});
  CHECK(h.owner_runs == std::vector<std::int64_t>{1, 2});
  // WEDGE: o0 the square's four convex corners; o1 the open chain's two ends (its right
  // turn is concave, m34) and the square's nodes at 0 and 3; RAW owners none (m26).
  CHECK(h.wedge_off == std::vector<std::int64_t>{0, 4, 8, 8, 8});
  std::vector<std::pair<std::int32_t, double>> nodes;
  for (const auto &n : h.wedge)
  {
    nodes.emplace_back(n.chain, n.s);
  }
  CHECK(nodes == std::vector<std::pair<std::int32_t, double>>{
                     {0, 0}, {0, 1}, {0, 2}, {0, 3}, {1, 0}, {1, 2}, {0, 0}, {0, 3}});
  // The records (P6-R55): the one input refusal; the counts by family, kind and reason.
  REQUIRE(h.records.size() == 1);
  CHECK(h.records[0].cls == "InputRefused");
  CHECK(h.records[0].owner == 3);
  CHECK(h.counts.answers.at({false, 0, LookupReason::kServed}) ==
        std::array<std::int64_t, 2>{1, 1000});
  CHECK(h.counts.answers.at({true, -1, LookupReason::kServed}) ==
        std::array<std::int64_t, 2>{2, 500});
  CHECK(h.counts.answers.at({true, -1, LookupReason::kSheetSide})[0] == 1);
  // THE SUMMARY LINE prints the input refusals, zero or not (P6-R55).
  CHECK_THAT(h.summary, ContainsSubstring("3D owners 4 (served 1, tier 3 1, RAW 2)"));
  CHECK_THAT(h.summary, ContainsSubstring("stations 4 in 3 runs (served 2, RAW 2)"));
  CHECK_THAT(h.summary, ContainsSubstring(
                            "not counted (claim kind 1, on no tier-3 owner's stretch) 0"));
  // P6-R124 (review MINOR-7): o1 holding stretch 6, the three claim-kind-1 stations of
  // stretch 5 lie on no tier-3 owner's stretch: read, recorded, not counted, said.
  PlantedRun elsewhere;
  elsewhere.spans.stretch = {6};
  CHECK_THAT(
      elsewhere.Run().summary,
      ContainsSubstring("not counted (claim kind 1, on no tier-3 owner's stretch) 3"));
  CHECK_THAT(h.summary,
             ContainsSubstring("input refusals 1 (reading pairs 0, of which could "
                               "change the serving entry 0)"));
  CHECK_THAT(h.summary, ContainsSubstring("WEDGE 4 nodes of 1 tier-3 owners"));
  planted.owners[3].problem.own = {0};
  CHECK_THAT(planted.Run().summary, ContainsSubstring("input refusals 0 (reading pairs 0"));
  // Two cells of equal answer one ulp apart are two runs (12.6: s_hi equal to the next
  // s_lo bit for bit; P6-R64).
  planted.stations.s_lo[1] = std::nextafter(1.0, 2.0);
  const auto gap = planted.Run();
  REQUIRE(gap.runs.size() == 4);
  CHECK(gap.runs[1].s_hi == 1.0);
  CHECK(gap.runs[2].s_lo == std::nextafter(1.0, 2.0));
  CHECK(gap.runs[2].answer.reason == LookupReason::kServed);
}

TEST_CASE("IdentificationV2 handover: the runs keyed by (claim kind, stretch); a tier-1 "
          "owner's stations not counted (P6-R64)",
          "[identificationv2][handover][Serial]")
{
  // o0 served (tier 1) holds the 3D claim 7; o1 NO-MODEL (tier 3) holds the 3D claim 5; a
  // section home has the same number 5. Station 3 (o0's claim 7) is beyond t: RAW.
  PlantedRun planted;
  planted.owners.resize(2);
  planted.spans.span_off = {0, 0, 0}, planted.spans.span_chain.clear();
  planted.spans.span_xi0.clear(), planted.spans.span_xi1.clear();
  planted.spans.flags = {0, 0};
  planted.spans.stretch_off = {0, 1, 2}, planted.spans.stretch = {7, 5};
  auto &st = planted.stations;
  st.claim_kind = {0, 0, 1, 1}, st.stretch = {5, 5, 5, 7}, st.claim = {2, 2, 5, 7};
  st.s_lo = {0.0, 1.0, 0.0, 0.0}, st.s_hi = {1.0, 2.0, 1.0, 1.0};
  st.problems[2].problem = Section(0.0), st.problems[2].substrate_side = 1;
  st.problems[3].problem = Section(0.001), st.problems[3].substrate_side = 1;
  const auto h = planted.Run();
  REQUIRE(h.runs.size() == 3);
  CHECK(std::make_tuple(h.runs[0].claim_kind, h.runs[0].stretch, h.runs[0].s_hi) ==
        std::make_tuple(std::uint8_t{0}, 5, 2.0));
  CHECK(std::make_tuple(h.runs[1].claim_kind, h.runs[1].stretch, h.runs[1].s_hi) ==
        std::make_tuple(std::uint8_t{1}, 5, 1.0));
  CHECK(h.runs[2].answer.reason == LookupReason::kNoModel);
  // Each owner its own claim's runs: o1 never the section home 5's.
  CHECK(h.owner_runs_off == std::vector<std::int64_t>{0, 1, 2});
  CHECK(h.owner_runs == std::vector<std::int64_t>{2, 1});
  // o0's RAW station is not counted (o0 is at tier 1): no UNMATCHED stop under ERROR.
  CHECK(h.counts.answers.at({true, -1, LookupReason::kServed}) ==
        std::array<std::int64_t, 2>{3, 750});
  CHECK(h.counts.answers.count({true, -1, LookupReason::kNoModel}) == 0);
  CHECK(HandOverStop(h, Policy(true, false)).empty());
  CHECK_THAT(h.summary, ContainsSubstring("stations 3 in 2 runs (served 3, RAW 0)"));
  // o0 at tier 3: its station is counted and ERROR stops.
  planted.owners[0].problem = Edge(1.0);
  CHECK_THAT(HandOverStop(planted.Run(), Policy(true, false)),
             ContainsSubstring("with 0 3D owners and 1 stations RAW"));
}

TEST_CASE("IdentificationV2 handover: a kept chain node outside the exact predicates' "
          "domain is an input refusal of its owner (P6-R55, R64)",
          "[identificationv2][handover][Serial]")
{
  // o1's open chain's middle node at y = 2^-101: its turn cannot be decided exactly.
  PlantedRun planted;
  planted.chains[1].x[1] = {1.0, 0x1p-101, 0.0};
  const auto h = planted.Run();
  CHECK(h.owners[1].reason == LookupReason::kInputRefused);
  CHECK_THAT(h.owners[1].cause,
             ContainsSubstring("a kept chain node coordinate 0x1p-101 outside the exact "
                               "predicates' input domain"));
  CHECK(h.wedge_off == std::vector<std::int64_t>{0, 4, 4, 4, 4});
  REQUIRE(h.records.size() == 2);
  CHECK(h.records[0].owner == 1);
  CHECK(h.records[1].owner == 3);
  // RECORD_RAW: the run goes on; FAIL_CLOSED: the one GEOMETRY stop.
  CHECK(HandOverStop(h, Policy(false, false)).empty());
  CHECK_THAT(HandOverStop(h, Policy(false, true)),
             ContainsSubstring("GEOMETRY: GeometryFailurePolicy FailClosed with 2 input "
                               "refusals of the lookup (the first: InputRefused, owner 1"));
}

TEST_CASE("IdentificationV2 handover: the WEDGE test takes the chain's metal side (8.1; "
          "P6-R64)",
          "[identificationv2][handover][Serial]")
{
  // The square clockwise with the metal inside (on the right): its four corners convex,
  // as counterclockwise; the counterclockwise square with the metal outside: none.
  PlantedRun planted;
  auto &square = planted.chains[0];
  square.x = {{0, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 0}};
  square.n_metal = {{1, 0, 0}, {0, -1, 0}, {-1, 0, 0}, {0, 1, 0}};
  auto h = planted.Run();
  CHECK(h.wedge_off == std::vector<std::int64_t>{0, 4, 8, 8, 8});
  CHECK(h.wedge.at(3).s == 3.0);
  square.x = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
  square.n_metal = {{0, -1, 0}, {1, 0, 0}, {0, 1, 0}, {-1, 0, 0}};
  h = planted.Run();
  CHECK(h.wedge_off ==
        std::vector<std::int64_t>{0, 0, 2, 2, 2});  // o1: the open chain's ends
  // A piece's n_metal along it: its side undecided, an input refusal of the owner.
  square.n_metal[0] = {1, 0, 0};
  h = planted.Run();
  CHECK(h.owners[0].reason == LookupReason::kInputRefused);
  // A repeated node (a zero-length piece): no turn, its side never read, nothing refused.
  PlantedRun repeated;
  auto &open = repeated.chains[1];
  open.x = {{0, 0, 0}, {1, 0, 0}, {1, 0, 0}, {1, -1, 0}};
  open.xi = {0, 1, 1, 2}, open.n_metal = {{0, 1, 0}, {0, 0, 0}, {1, 0, 0}};
  h = repeated.Run();
  CHECK(h.owners[1].reason == LookupReason::kNoModel);
  CHECK(h.wedge_off == std::vector<std::int64_t>{0, 4, 8, 8, 8});
}

TEST_CASE(
    "IdentificationV2 handover: a WHOLE_LOOP owner row of two spans takes WEDGE nodes "
    "span by span, by WholeSpanOf, never the row's flag for every span (8.1; P4-R43 "
    "(2), P6-R119 (2))",
    "[identificationv2][handover][Serial]")
{
  // o1 as the window twin's owner of two spans: its row WHOLE_LOOP, the square whole (P5's
  // equal ends) and the open chain from 0 to 0.5 only: the open chain's end at 0 (never its
  // end at 2) and the square's four corners. The row's flag read for every span gave 6.
  PlantedRun planted;
  planted.spans.span_chain = {0, 1, 0, 0};
  planted.spans.span_xi0 = {0.0, 0.0, 0.0, 0.0};
  planted.spans.span_xi1 = {0.0, 0.5, 0.0, 3.0};
  planted.spans.flags = {split::kOwnerWholeLoop, split::kOwnerWholeLoop, 0, 0};
  const auto h = planted.Run();
  CHECK(h.owners[1].reason == LookupReason::kNoModel);
  CHECK(h.wedge_off == std::vector<std::int64_t>{0, 4, 9, 9, 9});
  std::vector<std::pair<std::int32_t, double>> nodes;
  for (std::size_t i = 4; i < h.wedge.size(); i++)
  {
    nodes.emplace_back(h.wedge[i].chain, h.wedge[i].s);
  }
  CHECK(nodes == std::vector<std::pair<std::int32_t, double>>{
                     {1, 0}, {0, 0}, {0, 1}, {0, 2}, {0, 3}});
}

TEST_CASE("IdentificationV2 handover: the policies' stops after the lookup (8.4; P6-R55)",
          "[identificationv2][handover][Serial]")
{
  PlantedRun planted;
  const auto h = planted.Run();
  CHECK(HandOverStop(h, Policy(false, false)).empty());
  CHECK_THAT(HandOverStop(h, Policy(true, false)),
             ContainsSubstring("UNMATCHED: UnmatchedPolicy Error with 2 3D owners and 2 "
                               "stations RAW"));
  CHECK_THAT(HandOverStop(h, Policy(false, true)),
             ContainsSubstring("GEOMETRY: GeometryFailurePolicy FailClosed with 1 input "
                               "refusals of the lookup (the first: InputRefused, owner 3"));
  // Served and tier-3 owners and served stations alone: no stop under ERROR.
  planted.owners.resize(2), planted.spans.span_off.resize(3), planted.spans.flags.resize(2);
  planted.spans.stretch_off.resize(3);
  planted.stations.problems.resize(2), planted.stations.stretch.resize(2);
  planted.stations.claim_kind.resize(2), planted.stations.claim.resize(2);
  planted.stations.s_lo.resize(2), planted.stations.s_hi.resize(2);
  const auto ok = planted.Run();
  CHECK(HandOverStop(ok, Policy(true, true)).empty());
  // The defaults: absent = RECORD_RAW on a solve, FAIL_CLOSED on the preflight.
  ResponseCorrection request;
  CHECK(ReadHandOverPolicy(request, false).geometry ==
        ResponseCorrection::GeometryFailurePolicy::RECORD_RAW);
  CHECK(ReadHandOverPolicy(request, true).geometry ==
        ResponseCorrection::GeometryFailurePolicy::FAIL_CLOSED);
  request.geometry_failure_policy = ResponseCorrection::GeometryFailurePolicy::RECORD_RAW;
  CHECK(ReadHandOverPolicy(request, true).geometry ==
        ResponseCorrection::GeometryFailurePolicy::RECORD_RAW);
  // Only the lookup's own input error is an owner's INPUT-REFUSED (P6-R64): another error
  // of the root's lookup (here the metal function's) passes on as it is.
  PlantedRun other;
  LibraryLookup lookup(other.library, {}, [](const LibraryEntry &)
                       { return SheetContacts{std::nullopt, {{0, {0.0, 1.0, 0.0}, 0}}}; });
  const PlaneMetalFunction failing = [](std::int64_t, int,
                                        const std::array<double, 2> &) -> PlaneMetal
  { throw std::runtime_error("planted metal"); };
  CHECK_THROWS_WITH(LookupRun(lookup, StoreRunKind::kElectrostatic, other.owners,
                              other.spans, failing, other.stations, other.chains),
                    "planted metal");
}

TEST_CASE("IdentificationV2 handover: the packed form reads back field for field (7.9)",
          "[identificationv2][handover][Serial]")
{
  PlantedRun planted;
  const auto h = planted.Run();
  const auto bytes = PackHandOver(h);
  const auto back = UnpackHandOver(bytes);
  CHECK(PackHandOver(back) == bytes);
  CHECK(HandOverDumpFiles(back) == HandOverDumpFiles(h));
  CHECK(back.summary == h.summary);
  CHECK(back.wedge.size() == 8);
  CHECK(back.owners[0].candidates.at(0).group_conductors == std::vector<std::int32_t>{2});
  CHECK_THROWS_AS(UnpackHandOver(std::string_view(bytes).substr(0, bytes.size() - 1)),
                  std::runtime_error);
  CHECK_THROWS_AS(UnpackHandOver(bytes + "x"), std::runtime_error);
  // The dump: the owners' tier (1, 3; 0 RAW) and the problems' canonical bytes.
  const auto files = HandOverDumpFiles(h);
  const auto tier = npy::UInt8Values(npy::ParseNpy(files.at("owner_tier.npy")));
  CHECK(tier == std::vector<std::uint8_t>{1, 3, 0, 0});
  CHECK(npy::UInt8Values(npy::ParseNpy(files.at("run_claim_kind.npy"))) ==
        std::vector<std::uint8_t>{0, 1, 1});
  CHECK(back.runs.at(1).claim_kind == 1);
  // The candidates' placement and group map, the answers' sub-causes (MINOR-6 of review 2).
  const auto placed = npy::ParseNpy(files.at("owner_placed.npy"));
  CHECK(placed.shape == std::vector<std::size_t>{1, 8});
  const auto group_off = npy::ParseNpy(files.at("owner_group_off.npy"));
  CHECK(group_off.descr == "<i8");
  CHECK(group_off.shape == std::vector<std::size_t>{2});  // o0's one candidate: {0, 1}
  CHECK(npy::Int32Values(npy::ParseNpy(files.at("owner_group_conductors.npy"))) ==
        std::vector<std::int32_t>{2});
  const auto cause_off = npy::ParseNpy(files.at("owner_cause_off.npy"));
  const auto cause = npy::UInt8Values(npy::ParseNpy(files.at("owner_cause.npy")));
  REQUIRE(cause_off.shape == std::vector<std::size_t>{9});  // two texts per owner
  const std::string all(cause.begin(), cause.end());
  CHECK_THAT(all, ContainsSubstring("own holds 1 or 2 conductors"));
  const auto problems = ProblemDumpFiles(planted.owners);
  const auto text = npy::UInt8Values(npy::ParseNpy(problems.at("problem_bytes.npy")));
  CHECK(std::string(text.begin(), text.begin() + 22) == "{\"owner\": 0, \"x\": 0.5}");
}

namespace
{

// Every rank's bytes against the root's (one broadcast of the root's, compared on each).
bool SameOnEveryRank(MPI_Comm comm, const std::string &mine)
{
  std::int64_t n = static_cast<std::int64_t>(mine.size());
  MPI_Bcast(&n, 1, MPI_INT64_T, 0, comm);
  std::string root = mine;
  root.resize(static_cast<std::size_t>(n));
  MPI_Bcast(root.data(), static_cast<int>(n), MPI_CHAR, 0, comm);
  int same = (root == mine) ? 1 : 0, all = 0;
  MPI_Allreduce(&same, &all, 1, MPI_INT, MPI_MIN, comm);
  return all == 1;
}

std::string Joined(const std::map<std::string, std::string> &files)
{
  std::string out;
  for (const auto &[name, bytes] : files)
  {
    out += name + "\n" + bytes;
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 handover: the broadcast, every rank the same answers "
          "(UnmatchedPolicy WARN, GeometryFailurePolicy RECORD_RAW; L8 on arrays)",
          "[identificationv2][handover][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const auto work = []() { return PlantedRun().Run(); };
  const auto h = BroadcastHandOver(comm, work, Policy(false, false));
  const auto index = PackHandOverIndex(h);
  CHECK(SameOnEveryRank(comm, index));
  // The same bytes as the lookup made on one process (each rank's own serial run): the
  // index on every rank, the whole on the root.
  CHECK(index == PackHandOverIndex(RouteHandOver(work())));
  if (Mpi::Root(comm))
  {
    CHECK(Joined(HandOverDumpFiles(h.Whole())) == Joined(HandOverDumpFiles(work())));
    CHECK(h.Whole().records.size() == 1);  // RECORD_RAW: recorded, the run goes on
    CHECK(h.Whole().owners.at(3).reason == LookupReason::kInputRefused);
  }
}

namespace
{

std::string StopText(MPI_Comm comm, const std::function<HandOver()> &work,
                     const HandOverPolicy &policy)
{
  try
  {
    BroadcastHandOver(comm, work, policy);
  }
  catch (const std::runtime_error &e)
  {
    return e.what();
  }
  return {};
}

}  // namespace

TEST_CASE("IdentificationV2 handover: UnmatchedPolicy ERROR stops every rank alike",
          "[identificationv2][handover][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const auto text =
      StopText(comm, []() { return PlantedRun().Run(); }, Policy(true, false));
  CHECK_THAT(text, ContainsSubstring("UNMATCHED: UnmatchedPolicy Error"));
  CHECK(SameOnEveryRank(comm, text));
}

TEST_CASE("IdentificationV2 handover: GeometryFailurePolicy FAIL_CLOSED stops every rank "
          "alike",
          "[identificationv2][handover][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const auto text =
      StopText(comm, []() { return PlantedRun().Run(); }, Policy(false, true));
  CHECK_THAT(text, ContainsSubstring("GEOMETRY: GeometryFailurePolicy FailClosed with 1"));
  CHECK(SameOnEveryRank(comm, text));
}

TEST_CASE("IdentificationV2 handover: an exception of the root's lookup told to every rank",
          "[identificationv2][handover][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const auto text = StopText(
      comm, []() -> HandOver { throw std::logic_error("planted"); }, Policy(false, false));
  CHECK(text == "identification v2 lookup: planted");
  CHECK(SameOnEveryRank(comm, text));
}

TEST_CASE("IdentificationV2 handover: on a store of the tool of record, BUILT and WALL "
          "archives, contact rows from the archives, a key built twice, NO-SHARED-GROUP "
          "(review 2, MINOR-7)",
          "[identificationv2][handover][Serial]")
{
  // test/identificationv2/p6store/make_store.py's store-built (hand-made walls): 'built'
  // (b0001 NOT-BUILT, then b0002 BUILT), 'noshared' (BUILT, its two groups' SHEET contacts
  // on two wall components), 'swall' (a WALL section). ReadLibrary, the lookup with the
  // archives' contact rows, the hand-over; the answers against the table below.
  namespace fs = std::filesystem;
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6";
  const auto store = dir / "store-built";
  json expected;
  std::ifstream(dir / "expected-built.json") >> expected;
  const auto library = ReadLibrary(store, StoreReadOptions{});
  REQUIRE(!library.index.refusal);
  REQUIRE(library.entries.size() == 3);  // one served build a key
  CHECK(library.refused.empty());
  std::map<std::string, std::size_t> at;
  for (std::size_t i = 0; i < library.entries.size(); i++)
  {
    at[library.entries[i].build.row.name] = i;
  }
  const auto entry_of = [&](const char *tag) -> const LibraryEntry &
  { return library.entries[at.at(expected[tag]["name"].get<std::string>())]; };
  CHECK(at.count(expected["built"]["superseded"][0].get<std::string>()) == 0);
  CHECK(entry_of("built").build.row.state == "BUILT");
  std::vector<LookupOwner3D> owners;
  for (const char *tag : {"built", "noshared"})
  {
    LookupOwner3D o;
    o.owner = static_cast<std::int64_t>(owners.size());
    o.tier = split::kTierCornerMember;
    o.problem = *entry_of(tag).problem;
    o.substrate_side = -1, o.sheet = "sheet A", o.length_pm = 1000;
    owners.push_back(o);
  }
  LookupStations stations;
  LookupStation st;
  st.station = 0, st.problem = *entry_of("swall").section;
  st.substrate_side = -1, st.sheet = "sheet A", st.length_pm = 250;
  stations.problems = {st}, stations.claim_kind = {0}, stations.stretch = {3};
  stations.claim = {3}, stations.s_lo = {0.0}, stations.s_hi = {1.0};
  OwnerSpans spans;
  spans.span_off = {0, 0, 0}, spans.flags = {0, 0}, spans.stretch_off = {0, 0, 0};
  LibraryLookup lookup(library, {}, [&](const LibraryEntry &e)
                       { return ReadCandidateContacts(store, e); });
  // Every placed contact on the own sheet: conductor 4 where x < 0, 5 elsewhere.
  const PlaneMetalFunction metal =
      [](std::int64_t, int plane, const std::array<double, 2> &x)
  { return PlaneMetal{(plane == 0) ? ((x[0] < 0.0) ? 4 : 5) : -1, 5.0}; };
  const auto h =
      LookupRun(lookup, StoreRunKind::kElectrostatic, owners, spans, metal, stations, {});
  REQUIRE(h.owners.size() == 2);
  for (std::size_t o = 0; o < 2; o++)
  {
    CHECK(LookupReasonCode(h.owners[o].reason) == "SERVED");
    REQUIRE(h.owners[o].candidates.size() == 1);
  }
  const auto name_of = [&](std::size_t o)
  { return library.entries[h.owners[o].candidates[0].entry].build.row.name; };
  CHECK(name_of(0) == expected["built"]["name"].get<std::string>());  // b0002
  CHECK(name_of(1) == expected["noshared"]["name"].get<std::string>());
  CHECK(h.owners[0].candidates[0].group_off == std::vector<std::int64_t>{0, 2});
  CHECK(h.owners[0].candidates[0].group_conductors == std::vector<std::int32_t>{4, 5});
  CHECK(h.owners[1].candidates[0].group_off == std::vector<std::int64_t>{0, 1, 2});
  CHECK(h.owners[1].candidates[0].group_conductors == std::vector<std::int32_t>{4, 5});
  CHECK(h.owners[0].candidates[0].reading_no_box);  // no K-record box read from a store yet
  // THE ROWS THE MAP DID NOT READ (ruling WR-R50): none here (every row on the own sheet's
  // metal, 5 um from an edge); then with one row of each candidate put within delta of an
  // edge (a group of two rows or more: its map unchanged), each candidate's unread_contacts
  // are exactly that row's vertex, the answers unchanged, and the hand-over's bytes carry
  // them whole.
  std::vector<std::array<double, 2>> near;
  std::vector<std::int32_t> expect;
  for (std::size_t o = 0; o < 2; o++)
  {
    const auto &c = h.owners[o].candidates[0];
    CHECK(c.unread_contacts.empty());
    const auto rows = ReadCandidateContacts(store, library.entries[c.entry]).rows;
    for (const auto &row : rows)
    {
      const auto n = std::count_if(rows.begin(), rows.end(), [&](const SheetContactRow &q)
                                   { return q.group == row.group; });
      if (n >= 2 && std::abs(row.x[2] - c.placed.z0) <= 1.0e-6)
      {
        const auto x = PlacedPoint(c.placed, row.x.data());
        near.push_back({x[0], x[1]}), expect.push_back(row.vertex);
        break;
      }
    }
  }
  REQUIRE(near.size() == 2);
  const PlaneMetalFunction edge =
      [&](std::int64_t owner, int plane, const std::array<double, 2> &x)
  {
    auto hit = metal(owner, plane, x);
    for (const auto &p : near)
    {
      hit.edge_distance = (std::abs(x[0] - p[0]) + std::abs(x[1] - p[1]) < 1.0e-9)
                              ? 0.0
                              : hit.edge_distance;
    }
    return hit;
  };
  const auto h2 =
      LookupRun(lookup, StoreRunKind::kElectrostatic, owners, spans, edge, stations, {});
  for (std::size_t o = 0; o < 2; o++)
  {
    REQUIRE(h2.owners[o].candidates.size() == 1);
    const auto &c = h2.owners[o].candidates[0];
    CHECK(c.unread_contacts == std::vector<std::int32_t>{expect[o]});
    CHECK(c.group_conductors == h.owners[o].candidates[0].group_conductors);
    CHECK(UnpackHandOver(PackHandOver(h2)).owners[o].candidates[0].unread_contacts ==
          c.unread_contacts);
  }
  REQUIRE(h.runs.size() == 1);
  CHECK(LookupReasonCode(h.runs[0].answer.reason) == "WALL");
  CHECK_THAT(h.summary, ContainsSubstring("3D owners 2 (served 2, tier 3 0, RAW 0); "
                                          "stations 1 in 1 runs (served 0, RAW 1)"));
  // P7's full read of the candidate (P6-R24): 'noshared' is refused NO-SHARED-GROUP in a
  // Maxwell run (P7 passes on to the next candidate in rank) and read in an electrostatic
  // one, as the tool of record's own read words it.
  StoreReadOptions maxwell;
  maxwell.run = StoreRunKind::kMaxwell;
  const auto &row = entry_of("noshared").build.row;
  const auto full = ReadStoredBuild(store, library.index, row, false, maxwell);
  REQUIRE(full.refusal);
  CHECK(full.refusal->check == "NO-SHARED-GROUP");
  CHECK(!ReadStoredBuild(store, library.index, row, false, StoreReadOptions{}).refusal);
  CHECK(expected["noshared"]["tool_word_maxwell"] == "REFUSED NO-SHARED-GROUP");
  CHECK(!ReadStoredBuild(store, library.index, entry_of("built").build.row, false, maxwell)
             .refusal);
}

namespace
{

// THE SPREAD'S PLANTED STORE (WR-R25 (A)): three 3D entries and a box's section first (in
// no section bucket: the ranks' library is renumbered), then 400 sections in ONE bucket
// (kappa 1e-3 (j % 100): a station within t of four entries or none; ranks a
// permutation; WALL, NOT-BUILT with its cause, STAMP, K short and CLIPPED-BOX planted by
// j, and by kappa classes where all four fail alike), one section of another bucket, and
// 300 stations (kappa 1.5e-3 (s % 70); an
// undecided side, a refused problem and the other bucket among them). `unflagged`: one more
// entry 'late' (kappa 0.5, rank 401, no 'flags') that station 299 alone holds within t, so
// FindStation throws out_of_range there, in the last rank's block (a stop that is not an
// input refusal).
struct SpreadStore
{
  Library library;
  LookupStations stations;
  explicit SpreadStore(bool unflagged = false)
  {
    library.index.matching_radius = 10.0;
    library.entries = {Entry("rep0", false), Entry("rep1", false), Entry("rep2", false),
                       Entry("box", true)};
    library.entries.back().build.entry["box_of"] = json::object({{"parent", "s0000"}});
    for (int j = 0; j < 400; j++)
    {
      char name[16];
      std::snprintf(name, sizeof(name), "s%04d", j);
      auto e = Entry(name, true);
      e.section->kappa = 1e-3 * (j % 100);
      e.build.row.rank = (37 * j) % 400 + 1;
      const int k = j % 100;  // a class of every k % 10 in {3, 6, 9}: all four fail alike
      const bool not_built = j % 17 == 0 || k % 10 == 3;
      e.build.row.state = (j % 23 == 0) ? "WALL" : not_built ? "NOT-BUILT" : "BUILT";
      if (not_built)
      {
        e.build.entry["not_built"] =
            json::object({{"cause", std::string("cause ") + name}});
      }
      if (j % 13 == 0 || k % 10 == 6)
      {
        e.refusal = StoreRefusal{"R7", std::string("planted ") + name};
      }
      e.record.K =
          static_cast<std::uint8_t>(kModeCount - ((j % 11 == 0 || k % 10 == 9) ? 1 : 0));
      if (j % 7 == 0)
      {
        e.build.entry["flags"] = json::array({"CLIPPED-BOX"});
      }
      if (j % 19 == 4)  // refused for its own input: a refused pair in every answer
      {
        e.section->R = -1.0;
      }
      library.entries.push_back(std::move(e));
    }
    if (unflagged)
    {
      auto late = Entry("late", true);
      late.section->kappa = 0.5, late.build.row.rank = 401;
      late.build.entry.erase("flags");
      library.entries.push_back(std::move(late));
    }
    library.entries.push_back(Entry("other", true));
    library.entries.back().section->disc = "[\"another bucket\"]";
    for (int s = 0; s < 300; s++)
    {
      LookupStation st;
      st.station = 1000 + s;
      st.problem = Section((unflagged && s == 299) ? 0.5 : 1.5e-3 * (s % 70));
      st.problem.disc = (s % 37 == 5) ? "[\"another bucket\"]" : st.problem.disc;
      st.problem.R = (s % 31 == 7) ? -1.0 : st.problem.R;  // CheckSectionProblem refuses
      st.substrate_side = (s % 29 == 3) ? 0 : ((s % 2 == 0) ? 1 : -1);
      st.sheet = "sheet " + std::to_string(s % 3);
      st.length_pm = 100 + s;
      stations.problems.push_back(st);
      stations.claim_kind.push_back(0);
      stations.stretch.push_back(s / 4);
      stations.claim.push_back(s / 4);
      stations.s_lo.push_back(s % 4);
      stations.s_hi.push_back(s % 4 + 1);
    }
  }
};

// The hand-over of `stations` with no 3D owner, on the answers given (or its own).
HandOver StationsHandOver(LibraryLookup &lookup, const LookupStations &stations,
                          std::optional<StationAnswers> answers)
{
  OwnerSpans spans;
  spans.span_off = {0}, spans.stretch_off = {0};
  const PlaneMetalFunction metal = [](std::int64_t, int, const std::array<double, 2> &)
  { return PlaneMetal{}; };
  return answers ? LookupRun(lookup, StoreRunKind::kElectrostatic, {}, spans, metal,
                             stations, {}, std::move(*answers))
                 : LookupRun(lookup, StoreRunKind::kElectrostatic, {}, spans, metal,
                             stations, {});
}

SheetContacts NoContacts(const LibraryEntry &)
{
  return {};
}

}  // namespace

TEST_CASE("IdentificationV2 handover: the stations answered over the ranks give the "
          "hand-over of the root's own answers to the byte (WR-R25 (A))",
          "[identificationv2][handover][Serial][Parallel]")
{
  // The tree's store (p6v2/store-v2: each section's own problem a station on either side,
  // its kappa moved by 0, 1e-3 and 1e-2) and the planted store of 400 sections in one
  // bucket. At one rank the root answers alone; at 2 and 8 the blocks are spread.
  namespace fs = std::filesystem;
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const auto store =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6v2" / "store-v2";
  const auto tree = ReadLibrary(store, StoreReadOptions{});
  REQUIRE(!tree.index.refusal);
  LookupStations tree_stations;
  for (const auto &e : tree.entries)
  {
    for (int k = 0; e.section && k < 6; k++)
    {
      LookupStation st;
      st.station = static_cast<std::int64_t>(tree_stations.problems.size());
      st.problem = *e.section;
      st.problem.kappa += std::array<double, 3>{0.0, 1e-3, 1e-2}[k % 3];
      st.substrate_side = (k < 3) ? 1 : -1, st.sheet = "sheet A", st.length_pm = 10;
      tree_stations.problems.push_back(st);
      tree_stations.claim_kind.push_back(0), tree_stations.stretch.push_back(k);
      tree_stations.claim.push_back(k), tree_stations.s_lo.push_back(0.0);
      tree_stations.s_hi.push_back(1.0);
    }
  }
  REQUIRE(tree_stations.problems.size() >= 12);
  const SpreadStore planted;
  const std::array<std::pair<const Library *, const LookupStations *>, 2> fixtures = {
      std::pair{&tree, &tree_stations}, std::pair{&planted.library, &planted.stations}};
  for (const auto &[library, stations] : fixtures)
  {
    LibraryLookup lookup(*library, {}, NoContacts);
    double slowest = -1.0;
    auto spread = SpreadStationAnswers(comm, root ? &lookup : nullptr,
                                       root ? &stations->problems : nullptr, &slowest);
    if (!root)
    {
      CHECK(spread.answers.empty());
      continue;
    }
    const auto local = AnswerStations(lookup, stations->problems);
    CHECK(!spread.stop);
    CHECK(spread.stop_at == -1);
    CHECK(spread.pairs_tested == local.pairs_tested);
    CHECK(slowest >= 0.0);
    // The refused pairs in the root's entry numbers (PlaceAnswer at more than one rank).
    std::size_t refused_pairs = 0;
    REQUIRE(spread.answers.size() == local.answers.size());
    for (std::size_t i = 0; i < local.answers.size(); i++)
    {
      refused_pairs += local.answers[i].refused.size();
      CHECK(spread.answers[i].refused == local.answers[i].refused);
    }
    CHECK((library != &planted.library || refused_pairs > 0));
    CHECK((Mpi::Size(comm) == 1) == (spread.library_bytes == 0));  // the stage line's bytes
    const auto a = StationsHandOver(lookup, *stations, std::move(spread));
    const auto b = StationsHandOver(lookup, *stations, std::nullopt);
    CHECK(PackHandOver(a) == PackHandOver(b));
    CHECK(Joined(HandOverDumpFiles(a)) == Joined(HandOverDumpFiles(b)));
    if (library == &planted.library)
    {
      // The planted store reaches every word a station can read but the 3D ones.
      std::map<std::string_view, int> words;
      for (const auto &run : b.runs)
      {
        words[LookupReasonCode(run.answer.reason)]++;
      }
      for (const auto *word : {"SERVED", "NO-MODEL", "NOT-BUILT", "STAMP", "WALL",
                               "K-SHORT", "SHEET-SIDE", "INPUT-REFUSED"})
      {
        CAPTURE(word);
        CHECK(words[word] > 0);
      }
      CHECK(local.pairs_tested > 100 * 250);  // one bucket: about 400 tested a station
    }
  }
}

TEST_CASE("IdentificationV2 handover: a station's stop on any rank reaches the root with "
          "its text and its place (WR-R25 (A))",
          "[identificationv2][handover][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const SpreadStore planted(true);
  LibraryLookup lookup(planted.library, {}, NoContacts);
  auto spread = SpreadStationAnswers(comm, root ? &lookup : nullptr,
                                     root ? &planted.stations.problems : nullptr);
  if (!root)
  {
    CHECK(!spread.stop);
    return;
  }
  const auto local = AnswerStations(lookup, planted.stations.problems);
  REQUIRE(local.stop);
  CHECK(local.stop_at == 299);
  REQUIRE(spread.stop);
  CHECK(spread.stop_at == local.stop_at);
  CHECK(spread.answers.size() == 299);
  std::string text;
  try
  {
    std::rethrow_exception(local.stop);
  }
  catch (const std::exception &e)
  {
    text = e.what();
  }
  CHECK_THAT(text, ContainsSubstring("flags"));
  CHECK_THROWS_WITH(StationsHandOver(lookup, planted.stations, std::move(spread)), text);
}

TEST_CASE("IdentificationV2 handover: a section's places not read are the answer's; a run "
          "is kept whole where only they change, its pieces named by key in the dump "
          "(rulings WR-R54, WR-R75)",
          "[identificationv2][handover][Serial]")
{
  // Every problem gains a ground interval [-a, -5] on the own sheet (the stored entry's
  // too); station 1's ends 0.1 inside x = -a (a = 30, t R = 0.2: an end the match does not
  // compare): served by the same entry, its place (own sheet, -a) not read. Its run [0, 2]
  // is kept whole with two pieces, [0, 1] (every place read) and [1, 2]; the answer holds
  // their union; the dump names the place by (stretch, the piece's s_lo and s_hi, entry,
  // sheet, side); the packed form carries the pieces.
  PlantedRun planted;
  const auto ground = [](SectionProblem &p)
  {
    p.x0[0].insert(p.x0[0].begin(), -p.a), p.x1[0].insert(p.x1[0].begin(), -5.0);
    p.kind[0].insert(p.kind[0].begin(), kKindOther);
    p.group[0].insert(p.group[0].begin(), 1);
  };
  ground(*planted.library.entries[1].section);
  for (auto &st : planted.stations.problems)
  {
    ground(st.problem);
  }
  planted.stations.problems[1].problem.x0[0][0] = -29.9;
  const auto h = planted.Run();
  REQUIRE(h.runs.size() == 3);
  const std::uint8_t own_left = 1u << ContactPlaceBit(0, -1);
  CHECK((h.runs[1].stretch == 5 && h.runs[1].s_lo == 0.0 && h.runs[1].s_hi == 2.0));
  REQUIRE(h.runs[1].answer.reason == LookupReason::kServed);
  REQUIRE(h.runs[1].answer.candidates.size() == 1);
  CHECK(h.runs[1].answer.candidates[0].entry == 1);
  CHECK(h.runs[1].answer.candidates[0].unread_places == own_left);
  CHECK(h.runs[1].places_s == std::vector<double>{0.0, 1.0});
  CHECK(h.runs[1].places == std::vector<std::uint8_t>{0, own_left});
  CHECK(h.runs[2].answer.reason == LookupReason::kNoModel);
  const auto back = UnpackHandOver(PackHandOver(h));
  CHECK((back.runs[1].places_s == h.runs[1].places_s &&
         back.runs[1].places == h.runs[1].places));
  CHECK(RunPlacePieces(back.runs[1]).second == h.runs[1].places);
  const auto places = npy::ParseNpy(HandOverDumpFiles(h).at("run_unread_places.npy"));
  CHECK(places.shape == std::vector<std::size_t>{1, 6});
  CHECK(npy::Float64Values(places) == std::vector<double>{5.0, 1.0, 2.0, 1.0, 0.0, -1.0});
  // Every place held: one run [0, 2] of one piece, no row.
  PlantedRun plain;
  const auto h0 = plain.Run();
  REQUIRE(h0.runs.size() == 3);
  CHECK(h0.runs[1].answer.candidates[0].unread_places == 0);
  CHECK(h0.runs[1].places_s == std::vector<double>{0.0});
  CHECK(npy::ParseNpy(HandOverDumpFiles(h0).at("run_unread_places.npy")).shape ==
        std::vector<std::size_t>{0, 6});
}
