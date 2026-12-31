// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The serving plan of a Version-4 run (lane idv2-wire, W2; CONTRACT-WIRING.md 3, 4, 7):
// the member placements of the hand-over's candidates, the order of serving of the owners
// and of the station runs, the effective sign of a served section (ruling P7-R70) and the
// plan's ledgers L1, L2, L4. Planted hand-overs only.

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2serving.hpp"
#include "models/identificationv2stations.hpp"
#include "utils/communication.hpp"

namespace palace
{
namespace
{
using namespace identv2;
using json = nlohmann::json;

using Frame2 = std::pair<std::array<double, 2>, std::array<double, 4>>;

// A build whose entry.json holds what ComposePlacedFrame reads: the representative's
// reading frames, the frame's z0 and the substrate side.
StoredBuild PlantedBuild(const std::vector<Frame2> &frames, double z0, int side)
{
  json fr = json::array();
  for (const auto &[O, M] : frames)
  {
    json f = json::object();
    f["O"] = json::array({O[0], O[1]});
    f["M"] = json::array({json::array({M[0], M[1]}), json::array({M[2], M[3]})});
    fr.push_back(f);
  }
  StoredBuild b;
  b.entry = json::object();
  b.entry["problem"] = json::object();
  b.entry["problem"]["frames"] = fr;
  b.entry["frame"] = json::object();
  b.entry["frame"]["z0"] = z0;
  b.entry["substrate_side"] = side;
  return b;
}

LookupOwner3D PlantedOwner(std::int64_t owner, const std::vector<Frame2> &readings,
                           std::int64_t pm)
{
  LookupOwner3D o;
  o.owner = owner, o.z = 0.75, o.substrate_side = -1, o.length_pm = pm;
  for (const auto &[O, M] : readings)
  {
    Reading3D r;
    r.O = O, r.M = M;
    o.problem.readings.push_back(r);
  }
  return o;
}

// The lookup's own composition (lookup.cpp's M6, written out here): the member's reading
// i_m's frame, its z and side.
PlacedFrame LookupPlaced(const LookupOwner3D &o, ReadingPair rp, const StoredBuild &b)
{
  Placement m;
  m.owner = o.owner, m.z = o.z, m.substrate_side = o.substrate_side;
  m.origin = o.problem.readings[static_cast<std::size_t>(rp.i_m)].O;
  m.frame = o.problem.readings[static_cast<std::size_t>(rp.i_m)].M;
  return ComposePlacedFrame(m, {rp.i_r, rp.i_m}, b).value();
}

LookupAnswer Answer(LookupReason reason, std::vector<std::size_t> entries = {})
{
  LookupAnswer a;
  a.reason = reason;
  for (const auto e : entries)
  {
    LookupCandidate c;
    c.entry = e;
    a.candidates.push_back(c);
  }
  return a;
}

StationRun Run(std::uint8_t kind, std::int32_t stretch, double lo, double hi,
               LookupAnswer answer)
{
  StationRun r;
  r.claim_kind = kind, r.stretch = stretch, r.s_lo = lo, r.s_hi = hi;
  r.answer = std::move(answer);
  return r;
}

owners::KeptChain Chain(std::vector<Point3> x, bool closed)
{
  owners::KeptChain c;
  c.closed = closed;
  c.xi.push_back(0.0);
  for (std::size_t i = 1; i < x.size(); i++)
  {
    c.xi.push_back(c.xi.back() + std::hypot(x[i][0] - x[i - 1][0], x[i][1] - x[i - 1][1]));
  }
  c.length = c.xi.back() +
             (closed ? std::hypot(x.back()[0] - x[0][0], x.back()[1] - x[0][1]) : 0.0);
  c.x = std::move(x);
  return c;
}

void AddStation(WiringRoot &w, std::uint8_t kind, std::int32_t stretch, double lo,
                double hi, std::int32_t chain, int effective_side, std::int64_t pm)
{
  auto &L = w.stations.stations;
  L.claim_kind.push_back(kind), L.stretch.push_back(stretch), L.claim.push_back(0);
  L.s_lo.push_back(lo), L.s_hi.push_back(hi);
  LookupStation st;
  st.station = static_cast<std::int64_t>(L.problems.size());
  st.substrate_side = -1, st.length_pm = pm;
  L.problems.push_back(st);
  w.stations.chain.push_back(chain);
  w.stations.effective_side.push_back(static_cast<std::int8_t>(effective_side));
}

// THE PLANTED ROUTE: four handed owners (SERVED by two candidates, NOT-BUILT, NO-MODEL,
// SHEET-SIDE) of six rows (DOMAIN and METAL-SIDE-UNDECIDED not handed; one tier-4 row),
// eight runs of eleven stations on an open chain (0) and a loop (1, metal right).
struct Planted
{
  ServingRoute route;
  std::vector<StoredBuild> builds;
};

Planted PlantedRoute()
{
  Planted p;
  p.builds.push_back(PlantedBuild(
      {{{1.0, 2.0}, {1.0, 0.0, 0.0, 1.0}}, {{-3.0, 0.5}, {0.0, 1.0, 1.0, 0.0}}}, 0.25, 1));
  p.builds.push_back(PlantedBuild({{{0.5, -1.0}, {0.0, -1.0, 1.0, 0.0}}}, -0.5, 1));
  ServingRoute &r = p.route;
  r.builds = {"e0", "e1", "s0", "s1"};
  r.root = std::make_unique<WiringRoot>();
  WiringRoot &w = *r.root;
  w.to_um = 2.0, w.R = 1.9;
  const std::vector<Frame2> readings = {{{10.0, 20.0}, {0.6, 0.8, -0.8, 0.6}},
                                        {{-5.0, 7.0}, {0.0, 1.0, 1.0, 0.0}}};
  for (std::int64_t o = 0; o < 4; o++)
  {
    w.handed.owners.push_back(PlantedOwner(100 + o, readings, 1000 * (o + 1)));
    w.handed.owner_row.push_back(10 + o), r.owner_row.push_back(10 + o);
    w.handed.S_um.emplace_back();
  }
  w.handed.S_um[0] = {{{11.0, 21.0}, {12.0, 22.5}, {13.0, 22.0}},
                      {{9.0, 19.0}, {9.5, 18.0}}};
  w.handed.rows = 6;
  w.handed.not_handed[static_cast<std::size_t>(NotHanded::kDomain)] = 1;
  w.handed.not_handed[static_cast<std::size_t>(NotHanded::kMetalSideUndecided)] = 1;
  w.handed.not_handed[static_cast<std::size_t>(NotHanded::kContent)] = 1;
  r.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  HandOver &h = r.handover.Whole();
  LookupAnswer served = Answer(LookupReason::kServed, {0, 1});
  served.candidates[0].reading = {1, 0}, served.candidates[1].reading = {0, 1};
  for (auto &c : served.candidates)
  {
    c.placed = LookupPlaced(w.handed.owners[0], c.reading, p.builds[c.entry]);
  }
  h.owners = {served, Answer(LookupReason::kNotBuilt), Answer(LookupReason::kNoModel),
              Answer(LookupReason::kSheetSide)};
  h.runs = {Run(0, 3, 0.0, 4.0, Answer(LookupReason::kServed, {2})),
            Run(1, 7, 2.0, 6.0, Answer(LookupReason::kServed, {3})),
            Run(1, 7, 6.0, 8.0, Answer(LookupReason::kNoModel)),
            Run(1, 8, 0.0, 2.0, Answer(LookupReason::kServed, {3})),
            Run(1, 9, 10.0, 12.0, Answer(LookupReason::kServed, {3, 2})),
            Run(0, 4, -2.0, 3.0, Answer(LookupReason::kServed, {2})),
            Run(0, 5, 14.0, 16.0, Answer(LookupReason::kWall)),
            Run(1, 11, 16.0, 18.0, Answer(LookupReason::kServed, {2}))};
  h.owner_runs_off = {0, 1, 3, 4, 4}, h.owner_runs = {4, 1, 2, 3};
  w.chains = {
      Chain({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}}, false),
      Chain({{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}, {0.0, 4.0, 0.0}}, true)};
  for (const auto &[kind, stretch, lo, hi] :
       std::vector<std::tuple<int, int, double, double>>{{0, 3, 0.0, 2.0},
                                                         {0, 3, 2.0, 4.0},
                                                         {1, 7, 2.0, 4.0},
                                                         {1, 7, 4.0, 6.0},
                                                         {1, 7, 6.0, 8.0},
                                                         {1, 8, 0.0, 2.0},
                                                         {1, 9, 10.0, 12.0},
                                                         {0, 5, 14.0, 16.0},
                                                         {1, 11, 16.0, 18.0}})
  {
    AddStation(w, static_cast<std::uint8_t>(kind), stretch, lo, hi, 0, -1, 500);
  }
  AddStation(w, 0, 4, -2.0, 0.0, 1, 1, 700);  // the loop, metal right: n_z = -e_z
  AddStation(w, 0, 4, 0.0, 3.0, 1, 1, 700);
  return p;
}

}  // namespace

TEST_CASE("IdentificationV2 serving PLACEMENTS FROM THE HAND-OVER: each candidate's member "
          "placement composes the lookup's frame bit for bit; the mapped own stretch",
          "[identificationv2][Serial]")
{
  const Planted p = PlantedRoute();
  const auto plan = PlanServing(p.route);
  REQUIRE(plan.placements.size() == 1);
  const ServedPlacement &sp = plan.placements[0];
  CHECK(sp.owner == 0);
  CHECK(sp.taken == -1);  // taken where the entry is held (W3)
  REQUIRE(sp.candidates.size() == 2);
  const LookupOwner3D &owner = p.route.root->handed.owners[0];
  for (std::size_t k = 0; k < 2; k++)
  {
    INFO("candidate " << k);
    const ServedCandidate &c = sp.candidates[k];
    const LookupCandidate &lc = p.route.handover.Whole().owners[0].candidates[k];
    const auto i_m = static_cast<std::size_t>(lc.reading.i_m);
    CHECK(c.placement.owner == 100);
    CHECK(c.placement.build == p.route.builds[lc.entry]);
    REQUIRE(c.placement.candidates.size() == 1);
    CHECK(c.placement.candidates[0].build == c.placement.build);
    CHECK(c.placement.reading ==
          std::array<std::int64_t, 2>{lc.reading.i_r, lc.reading.i_m});
    CHECK(c.placement.origin == owner.problem.readings[i_m].O);
    CHECK(c.placement.frame == owner.problem.readings[i_m].M);
    CHECK(c.placement.z == 0.75);
    CHECK(c.placement.substrate_side == -1);
    CHECK(c.placed.s_z == -1);  // the owner's side is not the entry's
    CHECK(ServedFrameDiffers(c, p.builds[lc.entry]).empty());
    // The mapped stretch: x = (x_u - O_p) M_p^T in plan, at the build's z0; mapped back by
    // H2 it is the owner's S_um.
    const auto &S = p.route.root->handed.S_um[0];
    REQUIRE(c.stretch.size() == S.size());
    for (std::size_t j = 0; j < S.size(); j++)
    {
      REQUIRE(c.stretch[j].size() == 3 * S[j].size());
      for (std::size_t i = 0; i < S[j].size(); i++)
      {
        const double *x = &c.stretch[j][3 * i];
        CHECK(x[2] == c.placed.z0);
        const auto u = PlacedPoint(c.placed, x);
        CHECK(std::abs(u[0] - S[j][i][0]) <= 1e-12 * (1.0 + std::abs(S[j][i][0])));
        CHECK(std::abs(u[1] - S[j][i][1]) <= 1e-12 * (1.0 + std::abs(S[j][i][1])));
        CHECK(u[2] == 0.75);
      }
    }
  }
  // The frame check names what differs: the member's side dropped (M1), the reading pair's
  // two indices exchanged (M2), a frame number one bit off.
  ServedCandidate bad = sp.candidates[0];
  bad.placement.substrate_side = 1;
  CHECK(ServedFrameDiffers(bad, p.builds[0]).rfind("s_z", 0) == 0);
  bad = sp.candidates[0];
  bad.placement.origin = owner.problem.readings[1].O;
  bad.placement.frame = owner.problem.readings[1].M;
  CHECK(!ServedFrameDiffers(bad, p.builds[0]).empty());
  bad = sp.candidates[1];
  bad.placed.frame[3] = std::nextafter(bad.placed.frame[3], 2.0);
  CHECK(ServedFrameDiffers(bad, p.builds[1]).rfind("M_p[3]", 0) == 0);
  bad = sp.candidates[1];
  bad.placement.reading = {1, 1};  // entry 1 holds one reading
  CHECK(ServedFrameDiffers(bad, p.builds[1]).rfind("READING", 0) == 0);
  LookupCandidate wrong = p.route.handover.Whole().owners[0].candidates[0];
  wrong.reading.i_m = 2;
  CHECK_THROWS_AS(MemberPlacement(owner, wrong, "e0"), std::logic_error);
  // The rows its map did not read go with the member placement (ruling WR-R50).
  LookupCandidate unread = p.route.handover.Whole().owners[0].candidates[0];
  unread.unread_contacts = {3, 7, 11};
  CHECK(MemberPlacement(owner, unread, "e0").unread_contacts == std::vector<int>{3, 7, 11});
}

TEST_CASE(
    "IdentificationV2 serving THE ORDER OF SERVING: a stored model, the runs of a "
    "NOT-BUILT owner and of a section home, the runs held for the fallback, every raw "
    "word; the ledgers L1, L2, L4",
    "[identificationv2][Serial]")
{
  const Planted p = PlantedRoute();
  const auto plan = PlanServing(p.route);
  using B = ServedBy;
  CHECK(plan.owner_by ==
        std::vector<B>{B::kStoredModel, B::kSectionNotBuilt, B::kRaw, B::kRaw});
  CHECK(plan.owner_word ==
        std::vector<std::string>{"", "NOT-BUILT", "NO-MODEL", "SHEET-SIDE"});
  // Runs 0 and 5 (section homes, SERVED), 1 (the NOT-BUILT owner's, SERVED), 4 (the stored
  // model's, SERVED: held); never run 3 (SERVED, but its owner is raw NO-MODEL: no section
  // serves an owner whose model was not planned, P7-R73), nor 7 (no handed owner).
  REQUIRE(plan.stretches.size() == 4);
  const std::vector<std::tuple<std::int64_t, std::int64_t, B, std::vector<std::string>>>
      want = {{0, -1, B::kSectionOwner, {"s0"}},
              {1, 1, B::kSectionNotBuilt, {"s1"}},
              {4, 0, B::kStoredModel, {"s1", "s0"}},
              {5, -1, B::kSectionOwner, {"s0"}}};
  for (std::size_t i = 0; i < want.size(); i++)
  {
    INFO("stretch " << i);
    const ServedStretch &st = plan.stretches[i];
    CHECK(st.run == std::get<0>(want[i]));
    CHECK(st.owner == std::get<1>(want[i]));
    CHECK(st.by == std::get<2>(want[i]));
    CHECK(st.builds == std::get<3>(want[i]));
    CHECK(st.stretch.owner == st.run);
    CHECK(st.stretch.build == st.builds.front());
    CHECK(st.stretch.xi0 == 0.0);
    CHECK(st.stretch.substrate_side == -1);
    CHECK(st.stretch.group_points.empty());  // placed where the build is held (W3)
  }
  // The open chain's stretches in um (to_um 2): run 0 s in [0, 4], run 4 s in [10, 12].
  CHECK(plan.stretches[0].stretch.polyline == std::vector<double>{0, 0, 0, 8, 0, 0});
  CHECK(plan.stretches[0].stretch.xi1 == 8.0);
  CHECK(plan.stretches[0].stretch.metal_side == 1);
  CHECK(plan.stretches[2].stretch.polyline == std::vector<double>{20, 0, 0, 20, 4, 0});
  CHECK(plan.stretches[2].stretch.xi1 == 4.0);
  const PlanLedger &g = plan.ledger;
  CHECK(
      (g.rows == 6 && g.handed == 4 && g.content == 1 && g.runs == 8 && g.stations == 11));
  CHECK(g.not_handed ==
        std::map<std::string, std::int64_t>{{"DOMAIN", 1}, {"METAL-SIDE-UNDECIDED", 1}});
  const auto at = [](const auto &a, B b) { return a[static_cast<std::size_t>(b)]; };
  CHECK(at(g.owners, B::kStoredModel) == 1);
  CHECK(at(g.owners, B::kSectionNotBuilt) == 1);
  CHECK(at(g.owners, B::kRaw) == 2);
  CHECK(at(g.owner_pm, B::kStoredModel) == 1000);
  CHECK(at(g.owner_pm, B::kSectionNotBuilt) == 2000);
  CHECK(at(g.owner_pm, B::kRaw) == 7000);
  using Pair = std::array<std::int64_t, 2>;
  CHECK(g.raw_owners ==
        std::map<std::string, Pair>{{"NO-MODEL", {1, 3000}}, {"SHEET-SIDE", {1, 4000}}});
  CHECK(at(g.station_count, B::kSectionOwner) == 4);
  CHECK(at(g.station_pm, B::kSectionOwner) == 2400);
  CHECK(at(g.station_count, B::kSectionNotBuilt) == 2);
  CHECK(at(g.station_count, B::kStoredModel) == 1);
  CHECK(at(g.station_count, B::kRaw) == 4);
  CHECK(g.held_runs == 1);
  CHECK(g.raw_stations == std::map<std::string, Pair>{{"NO-MODEL", {2, 1000}},
                                                      {"NO-OWNER", {1, 500}},
                                                      {"WALL", {1, 500}}});
  const std::string line = ServingPlanLine(g);
  CHECK(
      line.find("owners of tiers 2, 3, 5 6 = handed 4 + not handed 2 (DOMAIN 1, "
                "METAL-SIDE-UNDECIDED 1) (tier 4 CONTENT 1); handed = stored model 1 + "
                "sections NOT-BUILT 1 + raw 2 (NO-MODEL 1, SHEET-SIDE 1); owned length "
                "10000 pm = stored model 1000 + sections NOT-BUILT 2000 + raw 7000; "
                "stations 11 in 8 runs = section owners 4 + NOT-BUILT 2 + on stored-model "
                "owners 1 (held for the run-time fallback: 1 runs) + raw 4 (NO-MODEL 2, "
                "NO-OWNER 1, WALL 1)") != std::string::npos);
}

TEST_CASE("IdentificationV2 serving A NOT-BUILT OWNER WITHOUT A RUN OF ITS OWN is RAW by "
          "its word in the plan's counts and line (ruling WR-R61 (ii))",
          "[identificationv2][Serial]")
{
  // Its stations all NOT-SECTION (not handed), the owner holds no run: no section can serve
  // it. The plan says it raw NOT-BUILT, never 'sections NOT-BUILT'; its cells read the
  // owner's word NOT-BUILT in the coverage as before (CellClassifier::Class).
  Planted p = PlantedRoute();
  p.route.handover.Whole().owner_runs_off = {0, 1, 1, 2, 2},
  p.route.handover.Whole().owner_runs = {4, 3};
  const auto plan = PlanServing(p.route);
  using B = ServedBy;
  CHECK(plan.owner_by == std::vector<B>{B::kStoredModel, B::kRaw, B::kRaw, B::kRaw});
  CHECK(plan.owner_word ==
        std::vector<std::string>{"", "NOT-BUILT", "NO-MODEL", "SHEET-SIDE"});
  const PlanLedger &g = plan.ledger;
  const auto at = [](const auto &a, B b) { return a[static_cast<std::size_t>(b)]; };
  CHECK(at(g.owners, B::kSectionNotBuilt) == 0);
  CHECK(at(g.owners, B::kRaw) == 3);
  CHECK(at(g.owner_pm, B::kSectionNotBuilt) == 0);
  CHECK(at(g.owner_pm, B::kRaw) == 9000);
  using Pair = std::array<std::int64_t, 2>;
  CHECK(g.raw_owners == std::map<std::string, Pair>{{"NO-MODEL", {1, 3000}},
                                                    {"NOT-BUILT", {1, 2000}},
                                                    {"SHEET-SIDE", {1, 4000}}});
  CHECK(ServingPlanLine(g).find(
            "handed = stored model 1 + sections NOT-BUILT 0 + raw 3 (NO-MODEL 1, NOT-BUILT "
            "1, SHEET-SIDE 1); owned length 10000 pm = stored model 1000 + sections "
            "NOT-BUILT 0 + raw 9000") != std::string::npos);
}

TEST_CASE("IdentificationV2 serving A METAL-RIGHT STATION: a served section lands on the "
          "metal side as on the same chain walked metal-left (P7-R70)",
          "[identificationv2][Serial]")
{
  // Run 5 on the loop walked counter-clockwise, metal right (effective side +1 with the
  // sheet side -1: n_z = -e_z), and the same loop walked clockwise, metal left.
  const Planted right = PlantedRoute();
  Planted left = PlantedRoute();
  WiringRoot &w = *left.route.root;
  w.chains[1] =
      Chain({{0.0, 0.0, 0.0}, {0.0, 4.0, 0.0}, {4.0, 4.0, 0.0}, {4.0, 0.0, 0.0}}, true);
  left.route.handover.Whole().runs[5] =
      Run(0, 4, -3.0, 2.0, Answer(LookupReason::kServed, {2}));
  auto &L = w.stations.stations;
  L.s_lo[9] = -3.0, L.s_hi[9] = 0.0, L.s_lo[10] = 0.0, L.s_hi[10] = 2.0;
  w.stations.effective_side[9] = w.stations.effective_side[10] = -1;
  const SectionStretch a = PlanServing(right.route).stretches[3].stretch;
  const SectionStretch b = PlanServing(left.route).stretches[3].stretch;
  CHECK(a.polyline == std::vector<double>{0, 4, 0, 0, 0, 0, 6, 0, 0});
  CHECK(b.polyline == std::vector<double>{6, 0, 0, 0, 0, 0, 0, 4, 0});
  CHECK((a.xi1 == 10.0 && b.xi1 == 10.0));
  CHECK((a.metal_side == -1 && b.metal_side == 1));
  CHECK(a.substrate_side == b.substrate_side);
  // At (0, 2, 0) um: a's tangent -e_y, b's +e_y; the metal lies at x < 0 (outside the loop,
  // to the right of a's sense).
  Station sa, sb;
  sa.point = sb.point = {0.0, 2.0, 0.0};
  sa.tangent = {0.0, -1.0, 0.0}, sb.tangent = {0.0, 1.0, 0.0};
  for (const int s_z : {1, -1})
  {
    const auto fa = FrameOfStation(sa, a.metal_side, s_z);
    const auto fb = FrameOfStation(sb, b.metal_side, s_z);
    CHECK(fa.normal == std::array<double, 3>{-1.0, 0.0, 0.0});
    CHECK(fb.normal == fa.normal);
    CHECK(fb.up == fa.up);
    const double knot[2] = {0.3, -0.2};
    CHECK(PlacedKnot(fa, knot, 1.0) == PlacedKnot(fb, knot, 1.0));
  }
}

TEST_CASE("IdentificationV2 serving A RUN'S PIECES OF PLACES NOT READ: their starts mapped "
          "from the cells' s to the stretch's xi, per piece per build (ruling WR-R75)",
          "[identificationv2][Serial]")
{
  // Run 5 ([-2, 3] mesh units, 10 um on its chain) of one candidate, kept whole with two
  // pieces of places: from s = -2 every place read, from s = 1 the code 6.
  Planted p = PlantedRoute();
  p.route.handover.Whole().runs[5].places_s = {-2.0, 1.0};
  p.route.handover.Whole().runs[5].places = {0, 6};
  const auto plan = PlanServing(p.route);
  CHECK(plan.stretches[3].run == 5);
  CHECK(plan.stretches[3].stretch.places_xi == std::vector<double>{0.0, 6.0});
  CHECK(plan.stretches[3].stretch.unread_places == std::vector<std::uint8_t>{0, 6});
  CHECK(plan.stretches[3].unread_places == std::vector<std::uint8_t>{0, 6});
  // A run made without pieces: one piece of its answer's places.
  const auto plain = PlanServing(PlantedRoute().route);
  CHECK(plain.stretches[3].stretch.places_xi == std::vector<double>{0.0});
  CHECK(plain.stretches[3].stretch.unread_places == std::vector<std::uint8_t>{0});
  // Places that are not pieces x candidates: a defect, never a guess.
  p.route.handover.Whole().runs[5].places = {0, 6, 1};
  CHECK_THROWS_AS(PlanServing(p.route), std::logic_error);
}

TEST_CASE("IdentificationV2 serving A RUN'S END BESIDE A NODE BY ROUNDING IS THE NODE: no "
          "zero-length or residue piece, a plan tangent at every station (the chip run's "
          "FrameOfStation stop)",
          "[identificationv2][Serial]")
{
  // Chain 0 at coordinates of 100 (an ulp of 1.4e-14) with node 1 at kept arclength 10:
  // run 4's end one ulp beside 10 put the node and an end point rounding onto it (a piece
  // of length 0, its tangent 0 / 0 at a station on it).
  for (const bool at_start : {false, true})
  {
    INFO("the end beside the node: " << (at_start ? "s_lo" : "s_hi"));
    Planted p = PlantedRoute();
    WiringRoot &w = *p.route.root;
    w.chains[0] =
        Chain({{100.0, 100.0, 0.0}, {110.0, 100.0, 0.0}, {110.0, 110.0, 0.0}}, false);
    const double lo = at_start ? std::nextafter(10.0, 0.0) : 8.0,
                 hi = at_start ? 12.0 : std::nextafter(10.0, 20.0);
    p.route.handover.Whole().runs[4] =
        Run(1, 9, lo, hi, Answer(LookupReason::kServed, {3, 2}));
    w.stations.stations.s_lo[6] = lo, w.stations.stations.s_hi[6] = hi;
    const SectionStretch s = PlanServing(p.route).stretches[2].stretch;
    CHECK(s.polyline == (at_start ? std::vector<double>{220, 200, 0, 220, 204, 0}
                                  : std::vector<double>{216, 200, 0, 220, 200, 0}));
    CHECK(s.xi1 == 4.0);
    const auto arc = PolylineArclengths(s.polyline);
    const auto breaks = StationBreakpoints(arc, s.xi0, s.xi1, {}, 1.0e-5 * w.R);
    for (const Station &st : MakeStations(s.polyline, arc, breaks, 2))
    {
      CHECK_NOTHROW(FrameOfStation(st, s.metal_side, -1));
    }
  }
}

TEST_CASE("IdentificationV2 serving THE PLAN'S LEDGERS refuse what does not close; the "
          "empty route",
          "[identificationv2][Serial]")
{
  const auto refused = [](const std::function<void(Planted &)> &plant)
  {
    Planted p = PlantedRoute();
    plant(p);
    CHECK_THROWS_AS(PlanServing(p.route), std::logic_error);
  };
  refused([](Planted &p) { p.route.root->handed.rows = 7; });                   // L1
  refused([](Planted &p) { p.route.root->stations.stations.s_lo[0] = -1.0; });  // no run
  refused([](Planted &p) { p.route.root->stations.chain[1] = 1; });             // 2 chains
  refused([](Planted &p) { p.route.root->stations.effective_side[1] = 1; });    // 2 sides
  refused([](Planted &p) { p.route.handover.Whole().owner_runs[0] = 0; });      // kind 0
  refused([](Planted &p) { p.route.root->stations.effective_side.pop_back(); });  // columns
  refused([](Planted &p) { p.route.handover.Whole().owners[0].candidates[1].entry = 9; });
  refused([](Planted &p) { p.route.root.reset(); });
  // THE FIRST RUN (an empty index: nothing handed, nothing served): every count 0.
  ServingRoute empty;
  empty.root = std::make_unique<WiringRoot>();
  empty.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  empty.handover.Whole().owner_runs_off = {0};
  const auto plan = PlanServing(empty);
  CHECK((plan.placements.empty() && plan.stretches.empty() && plan.owner_by.empty()));
  CHECK(ServingPlanLine(plan.ledger)
            .find("owners of tiers 2, 3, 5 0 = handed 0 + not "
                  "handed 0 (tier 4 CONTENT 0)") != std::string::npos);
}

TEST_CASE("IdentificationV2 serving the memory over the ranks (ruling WR-R41 (4))",
          "[identificationv2][Serial][Parallel]")
{
  // ServingMemoryWords at every rank count (collective): its four numbers read back from
  // its words: above zero; the largest rank's no more than the sum; the same numbers on
  // every rank (the root's broadcast). The current is not compared with the high water: the
  // kernel updates a process's maximum RSS after its current RSS (seen at 8 ranks).
  MPI_Comm comm = Mpi::World();
  const std::string words = ServingMemoryWords(comm);
  CAPTURE(words);
  std::array<double, 4> v = {0.0, 0.0, 0.0, 0.0};  // current max, sum; high water max, sum
  REQUIRE(std::sscanf(words.c_str(),
                      "over the ranks: current %lf GB at most, %lf GB in all; high water "
                      "%lf GB at most, %lf GB in all",
                      &v[0], &v[1], &v[2], &v[3]) == 4);
  CHECK(v[0] > 0.0);
  CHECK(v[0] <= v[1]);
  CHECK(v[2] <= v[3]);
  CHECK(v[2] > 0.0);
  auto root = v;
  Mpi::Broadcast(4, root.data(), 0, comm);
  CHECK(root == v);
}

}  // namespace palace
