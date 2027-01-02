// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2elementimage.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/identificationv2servingplacingpass.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/labels.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// THREE 3D OWNERS AT ONE PART: owner 0 sampled at p = 1/2 (its stored model serves SA 6
// over a thin energy of 1 in entry 0 and 3 in entry 1, and gives 0.75 to the MS box of
// entry 2 whose copies hold 0.25 of it), owner 1 sampled at p = 1/4 (CONDUCTORS: its own
// station run 0 serves SA 3 over a thin energy of 2 in entry 0), owner 2 not placed.
struct Planted
{
  std::vector<owners::TargetEntry> entries;
  BatchPlacing placing;
  ServingRoute route;
  ServingPlan plan;
  CellClassTable table;
  owners::CellLedger ledger{owners::ScaleExponent(8.0), owners::ScaleExponent(8.0)};
  std::vector<ServedRecord> records;
  V2Rows rows;
};

Planted ThreeOwners()
{
  Planted t;
  for (const auto type :
       {InterfaceDielectric::SA, InterfaceDielectric::SA, InterfaceDielectric::MS})
  {
    owners::TargetEntry &e = t.entries.emplace_back();
    e.index = static_cast<int>(t.entries.size()) + 10, e.type = static_cast<int>(type);
  }
  t.entries[2].boxed = true;
  FieldPlacing f;
  f.state = {Placed::kSampled, Placed::kSampled, Placed::kNot};
  f.p = {0.5, 0.25, 0.125};
  f.sampled = 2, f.not_placed = 1, f.thin_not_placed = {0.5, 0.0, 0.0};
  f.holds_not_placed = {true, false, false};
  t.placing.on = true, t.placing.owners = 3, t.placing.fields = {f};
  t.placing.near_edge = {{10.0, 2.0, 0.0}};
  t.placing.entry_thin_not_placed = {{0.5, 0.0, 0.0}};
  t.placing.entry_holds_not_placed = {{1, 0, 0}};
  t.placing.entry_near_edge = {{4.0, 1.0, 0.0}};
  for (std::int64_t o = 0; o < 3; o++)
  {
    t.plan.placements.emplace_back().owner = o;
  }
  t.route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  t.route.handover.Whole().owner_runs_off = {0, 0, 1, 1},
  t.route.handover.Whole().owner_runs = {0};
  t.table.parts = 1, t.table.owner_record = {0, 1, -1}, t.table.run_record = {2};
  t.records.resize(3);
  OwnerRecord &a = t.records[0].record, &b = t.records[1].record, &r = t.records[2].record;
  a.owner = 0, a.by = ServedBy::kStoredModel, a.served = {6.0, 0.0, 0.0};
  a.thin = {4.0, 0.0, 0.0};
  b.owner = 1, b.by = ServedBy::kSectionConductors, b.word = kConductorsWord;
  r.owner = 1, r.by = ServedBy::kSectionOwner, r.served = {3.0, 0.0, 0.0};
  r.thin = {2.0, 0.0, 0.0}, t.records[2].run = 0;
  t.ledger.AddTerm(0, 0, 0, 1.0), t.ledger.AddTerm(1, 0, 0, 3.0);
  t.ledger.AddTerm(0, 1, 0, 0.5), t.ledger.AddTerm(0, 2, 0, 2.0);
  t.ledger.AddTerm(5, 0, 0, 0.25);  // the box's copies (slot n + 2)
  t.rows.rows.resize(3);
  t.rows.rows[2].boxed = true, t.rows.rows[2].box_served = {{0, 0.75}};
  return t;
}

}  // namespace

TEST_CASE("IdentificationV2 placing pass: what each record adds to a total and a row by "
          "known answer (RecordGainsOf)",
          "[identificationv2][Serial]")
{
  const Planted t = ThreeOwners();
  const std::vector<std::int32_t> labels = {0, 1, 2};
  const auto g = RecordGainsOf(0, t.ledger, t.entries, t.records, t.rows, labels);
  // Per label kServedTypes + 3 columns: SA, MS, MA, then entries 0, 1 and the box 2.
  const std::vector<double> expected = {2.0, 0.0, 0.0, 0.5, 1.5, 0.5,   // stored model
                                        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,   // CONDUCTORS
                                        1.0, 0.0, 0.0, 1.0, 0.0, 0.0};  // its run
  CHECK(g == expected);
  // A record whose label holds no target region of a Type (its energy copies cancelling in
  // the Type's slots, no area) adds nothing to it, whatever it serves (D6's predicate).
  Planted u = ThreeOwners();
  u.ledger.AddTerm(0, 2, 0, -2.0);
  const auto h = RecordGainsOf(0, u.ledger, u.entries, u.records, u.rows, labels);
  CHECK(std::vector<double>(h.begin(), h.begin() + 6) ==
        std::vector<double>(expected.begin(), expected.begin() + 6));
  CHECK(std::all_of(h.begin() + 6, h.end(), [](double x) { return x == 0.0; }));
  const std::vector<std::int32_t> outside = {3};
  CHECK_THROWS(RecordGainsOf(0, t.ledger, t.entries, t.records, t.rows, outside));
  CHECK_THROWS(RecordGainsOf(1, t.ledger, t.entries, t.records, t.rows, labels));
}

TEST_CASE("IdentificationV2 placing pass: the estimate of a field by known answer, its "
          "block, its sentences, the run's setting (PlacingSummaryOf, PlacingJson)",
          "[identificationv2][Serial]")
{
  Planted t = ThreeOwners();
  const auto s = PlacingSummaryOf(t.placing, 0, t.route, t.plan, t.table, 0, t.ledger,
                                  t.entries, t.records, t.rows);
  REQUIRE(s.acted);
  CHECK((s.owners == 3 && s.kept == 0 && s.sampled == 2 && s.not_placed == 1));
  // D = SUM delta (1 - p) / p over the sampled (factors 1 and 3), s^2 = SUM delta^2 (1 -
  // p) / p^2 (factors 2 and 12): SA (2, 1); entry 0 (0.5, 1); entry 1 (1.5, 0); the box
  // (0.5, 0); MS and MA nothing.
  CHECK((s.type[0].D == 5.0 && s.type[0].s == std::sqrt(20.0)));
  CHECK((s.type[1].D == 0.0 && s.type[1].s == 0.0 && s.type[2].D == 0.0));
  REQUIRE(s.entry.size() == 3);
  CHECK((s.entry[0].D == 3.5 && s.entry[0].s == std::sqrt(12.5)));
  CHECK((s.entry[1].D == 1.5 && s.entry[1].s == std::sqrt(4.5)));
  CHECK((s.entry[2].D == 0.5 && s.entry[2].s == std::sqrt(0.5)));
  CHECK(s.entry_thin_not_placed == std::vector<double>{0.5, 0.0, 0.0});
  CHECK(s.entry_holds_not_placed == std::vector<std::uint8_t>{1, 0, 0});
  CHECK(s.holds_not_placed == std::array<bool, kServedTypes>{true, false, false});
  // THE CASES: SA n = 25 / 20 and entry 0 n = 12.25 / 12.5, both held: below 25, not
  // estimated; entries 1 and 2, held by no owner not placed: none on them (loss exactly 0).
  CHECK(std::abs(PlacingEffectiveSampled(s.type[0]) - 1.25) < 1.0e-12);
  CHECK(PlacingRowCaseOf(s.type[0], true) == PlacingRowCase::kNotEstimated);
  CHECK(PlacingRowCaseOf(s.entry[0], true) == PlacingRowCase::kNotEstimated);
  CHECK(PlacingRowCaseOf(s.entry[2], false) == PlacingRowCase::kNoneOnRow);
  CHECK((s.type[0].near_edge == 10.0 && s.type[1].near_edge == 2.0));
  CHECK((s.entry[0].near_edge == 4.0 && s.entry[1].near_edge == 1.0));
  const nlohmann::json j = PlacingJson(s, t.entries, {10.0, 0.0, 0.0}, t.rows);
  CHECK((j["Owners3D"] == 3 && j["Kept"] == 0 && j["Sampled"] == 2 && j["NotPlaced"] == 1));
  CHECK((j["Types"]["SA"]["Estimate"].is_null() && j["Types"]["SA"]["Spread"].is_null() &&
         j["Types"]["SA"]["NearEdge"] == 10.0));
  CHECK((j["Types"]["SA"]["EstimatedBySample"] == false &&
         j["Types"]["MS"]["ThinNotPlacedShare"].is_null()));
  CHECK((j["Types"]["MS"]["EstimatedBySample"] == false &&
         j["Types"]["MS"]["Estimate"] == 0.0 && j["Types"]["MS"]["Spread"] == 0.0));
  CHECK((j["Entries"].size() == 3 && j["Entries"][2]["Entry"] == 13 &&
         j["Entries"][2]["Boxed"] == true && j["Entries"][2]["Estimate"] == 0.0 &&
         j["Entries"][2]["EstimatedBySample"] == false &&
         j["Entries"][0]["Spread"].is_null()));
  CHECK(!j.contains("BatchPlaced"));  // no number of the batch in a file
  // n = 0.98 prints rounded down: 0.9.
  CHECK(
      PlacingRowInformation(s.entry[0], 0.5, true, 2.0) ==
      "3D models not placed: not estimated by the sample (0.9 effective sampled owners on "
      "this row; an estimate needs 25); thin 2.50e-01 of the row's energy and 1.25e-01 of "
      "its near-edge energy not placed (the loss is its correction; not bounded by it)");
  CHECK(PlacingRowInformation(s.entry[2], 0.0, false, 2.0) ==
        "3D models not placed: none on this row");
  // THE ESTIMATE'S WORDS (n = 100): as shares of the row's energy, or in J where it is 0.
  const PlacingEstimate carried{5.0, 0.5, 10.0};
  CHECK(PlacingRowInformation(carried, 0.5, true, 10.0) ==
        "3D models not placed: estimate +5.00e-01 +- 2.50e-01 of the row's energy");
  CHECK(PlacingRowInformation(carried, 0.5, true, 0.0) ==
        "3D models not placed: estimate +5.00e+00 +- 2.50e+00 J");
  const std::string line = PlacingEstimateLine(s, 0, {10.0, 0.0, 0.0});
  CHECK(line.find(" SA not estimated by the sample (1.") != std::string::npos);
  CHECK(line.find("owners; thin 5.000e-02 not placed, no bound of the loss)") !=
        std::string::npos);
  CHECK(line.find(" MS ") == std::string::npos);  // no corrected total: not printed
  CHECK(line.find("; target rows not estimated by the sample (fewer than 25 effective "
                  "sampled owners on them): 1 of 3\n") != std::string::npos);
  // NOTHING ACTED: no table, or no owner left out at the field.
  t.placing.fields[0].not_placed = 0;
  CHECK(!PlacingSummaryOf(t.placing, 0, t.route, t.plan, t.table, 0, t.ledger, t.entries,
                          t.records, t.rows)
             .acted);
  t.placing.on = false, t.placing.fields[0].not_placed = 1;
  CHECK(!PlacingSummaryOf(t.placing, 0, t.route, t.plan, t.table, 0, t.ledger, t.entries,
                          t.records, t.rows)
             .acted);
  CHECK(PlacingEstimateLine(FieldPlacingSummary{}, 0, {1.0, 1.0, 1.0}).empty());
  // THE RUN'S SETTING from the block: the default (the key absent) places by energy;
  // "All" every model; the default's value pinned where it is defined.
  CHECK(ResponseCorrection::kStoredModelPlacingDefault ==
        ResponseCorrection::StoredModelPlacing::BY_ENERGY);
  ResponseCorrection request;
  CHECK(PlacingSettingsOf(request).mode == StoredModelPlacing::kByEnergy);
  request.stored_model_placing = ResponseCorrection::StoredModelPlacing::ALL;
  CHECK(PlacingSettingsOf(request).mode == StoredModelPlacing::kAll);
  request.stored_model_placing = ResponseCorrection::StoredModelPlacing::BY_ENERGY;
  CHECK(PlacingSettingsOf(request).mode == StoredModelPlacing::kByEnergy);
  CHECK(PlacingSettingsOf(request).constants.count == 4096);
}

TEST_CASE(
    "IdentificationV2 placing pass: the key's pass on a planted route of six 3D "
    "owners and a hand-made key ledger, the constants passed: the decision of each "
    "field as the decision unit's on the same numbers, the booked table and its union",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const std::size_t n = 6;
  const std::vector<double> sa = {40.0, 20.0, 10.0, 5.0, 2.0, 1.0},
                            ms = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
  ServingRoute route;
  route.root = std::make_unique<WiringRoot>();
  HandOver planted;
  planted.owners.resize(n), planted.owner_runs_off.assign(n + 1, 0);
  // The route's hand-over as the broadcast leaves it: the whole on the root, its index on
  // every other rank.
  route.handover =
      BroadcastHandOver(comm, [&planted]() { return planted; }, HandOverPolicy{});
  ServingPlan plan;
  plan.owner_by.assign(n, ServedBy::kStoredModel), plan.owner_word.assign(n, "");
  SurfaceCells cells;
  const std::array<std::int64_t, 6> perm = {3, 0, 5, 1, 4, 2};  // canonical c -> owner
  const auto key = [](std::int64_t h)
  {
    owners::OwnerKey k;
    k.p_min = {10.0 * static_cast<double>(h) + 1.0, 0.0, 0.0}, k.length = 1.0;
    return k;
  };
  for (std::size_t i = 0; i < n; i++)
  {
    route.owner_row.push_back(100 + static_cast<std::int64_t>(i));
    plan.placements.emplace_back().owner = static_cast<std::int64_t>(i);
    cells.geometry.row.push_back(static_cast<std::int32_t>(100 + perm[i]));
    cells.geometry.tier.push_back(0), cells.geometry.g.keys.push_back(key(perm[i]));
  }
  for (const auto type :
       {InterfaceDielectric::SA, InterfaceDielectric::MS, InterfaceDielectric::SA})
  {
    owners::TargetEntry &e = cells.entries.emplace_back();
    e.index = static_cast<int>(cells.entries.size()), e.type = static_cast<int>(type);
  }
  // Field F's key ledger: owner i's SA sa_of(i, F) (field 1 reverses the order, so that
  // its decision differs) and MS ms[i]; a section owner's raw label (-7) 50 of each;
  // OUTSIDE (-1) 1000, never read as near-edge energy. Entry 2 (SA): every owner's area
  // and no energy (a region of thin energy 0 that each owner not placed holds).
  const auto sa_of = [&](std::size_t i, std::size_t F)
  { return (F == 0) ? sa[i] : 2.0 * sa[n - 1 - i]; };
  const int s = owners::ScaleExponent(1.0e4);
  const auto ledger_of = [&](std::size_t F, const CellClassifier &)
  {
    CountSampleAcceptedByImage(mfem::InverseElementTransformation::Outside);  // its samples
    owners::CellLedger L(s, s);
    for (std::size_t i = 0; i < n; i++)
    {
      L.AddTerm(0, static_cast<std::int32_t>(i), 0, sa_of(i, F));
      L.AddTerm(1, static_cast<std::int32_t>(i), 0, ms[i]);
      L.AddTerm(2, static_cast<std::int32_t>(i), -1, 1.0);
    }
    for (std::int32_t e = 0; e < 2; e++)
    {
      L.AddTerm(e, -7, 0, 50.0), L.AddTerm(e, owners::kPartOutside, 0, 1000.0);
    }
    return L;
  };
  const PlacingSettings settings = {StoredModelPlacing::kByEnergy, {0.3, 1024, 0}};
  const bool root = Mpi::Root(comm);
  const std::int64_t image_outside = SamplesOutsideByDesignOnRank();
  const BatchPlacing b = PlaceBatchByEnergy(comm, route, root ? plan : ServingPlan(), cells,
                                            settings, 2, 2, 1.0, ledger_of);
  // The key's samples are not the serving's: the pass puts back the image counts it found.
  CHECK(SamplesOutsideByDesignOnRank() == image_outside);
  CHECK(b.owners == 6);
  REQUIRE(b.on);  // these numbers leave an owner out at a field
  std::vector<owners::OwnerKey> keys;
  for (std::size_t i = 0; i < n; i++)
  {
    keys.push_back(key(static_cast<std::int64_t>(i)));  // placement i's, by its row
  }
  bool any_not_placed = false;
  std::int64_t placed = 0;
  std::vector<std::uint8_t> union_of(n, 0);
  REQUIRE(b.fields.size() == (root ? 2u : 0u));
  for (std::size_t F = 0; root && F < 2; F++)
  {
    CAPTURE(F);
    PlacingTypes types;
    std::vector<PlacingColumn> targets(3);
    for (std::size_t i = 0; i < n; i++)
    {
      const double x = sa_of(i, F);
      types.thin.insert(types.thin.end(), {x, ms[i], 0.0});
      targets[0].thin.push_back(x), targets[1].thin.push_back(ms[i]);
      targets[2].thin.push_back(0.0);
    }
    std::vector<double> near_sa = {50.0}, near_ms = {50.0};
    for (std::size_t i = 0; i < n; i++)
    {
      near_sa.push_back(targets[0].thin[i]), near_ms.push_back(ms[i]);
    }
    types.near_edge = {owners::ExactSum(near_sa), owners::ExactSum(near_ms), 0.0};
    types.ranked = {true, true, false};
    targets[0].near_edge = types.near_edge[0], targets[1].near_edge = types.near_edge[1];
    // Every owner holds both entries' regions (its energies above 0); MA none.
    for (std::size_t i = 0; i < n; i++)
    {
      types.holds.insert(types.holds.end(), {1, 1, 0});
    }
    targets[0].holds.assign(n, 1), targets[1].holds.assign(n, 1);
    targets[2].holds.assign(n, 1);  // by its area alone
    const FieldPlacing want = PlaceByEnergy(keys, types, {}, targets, settings.constants);
    const FieldPlacing &got = b.fields[F];
    CHECK((got.state == want.state && got.p == want.p && got.kept == want.kept &&
           got.sampled == want.sampled && got.target_kept == want.target_kept &&
           got.target_beyond_types == want.target_beyond_types));
    CHECK(got.thin_not_placed == want.thin_not_placed);
    CHECK(got.holds_not_placed == want.holds_not_placed);
    const std::uint8_t held = (want.not_placed > 0) ? 1 : 0;  // the key ledger's regions
    CHECK(b.entry_holds_not_placed.at(F) == std::vector<std::uint8_t>{held, held, held});
    CHECK(b.entry_thin_not_placed.at(F).at(2) == 0.0);
    // Entry 2's row, no sampled owner's term on it (s = 0): not estimated where an owner
    // not placed holds its region, never '0 +- 0'; none on it where none does.
    const bool row_held = b.entry_holds_not_placed.at(F).at(2) != 0;
    CHECK(b.entry_near_edge.at(F).size() == 3);
    CHECK(b.entry_near_edge.at(F).at(0) == targets[0].near_edge);  // the entries' own N_e
    CHECK(b.entry_near_edge.at(F).at(1) == targets[1].near_edge);
    CHECK(PlacingRowCaseOf(PlacingEstimate{}, row_held) ==
          ((held != 0) ? PlacingRowCase::kNotEstimated : PlacingRowCase::kNoneOnRow));
    CHECK((PlacingRowInformation(PlacingEstimate{}, 0.0, row_held, 2.0)
               .starts_with("3D models not placed: not estimated by the sample") ==
           (held != 0)));
    CHECK(b.near_edge.at(F) == types.near_edge);
    for (std::size_t i = 0; i < n; i++)
    {
      const std::uint8_t on = (want.state[i] != Placed::kNot) ? 1 : 0;
      CHECK((b.booked.booked.at(i * 4 + 2 * F) == on &&
             b.booked.booked.at(i * 4 + 2 * F + 1) == on));
      union_of[i] |= on, any_not_placed = any_not_placed || !on;
    }
  }
  for (std::size_t i = 0; root && i < n; i++)
  {
    placed += union_of[i];
  }
  CHECK(b.placed == (root ? placed : 0));
  if (root)  // the two fields book different owners: the table is not the union's
  {
    CHECK(b.fields[0].state != b.fields[1].state);
  }
  CHECK(b.on == ((root ? any_not_placed : b.on)));
  // Each field's summary on every rank: on the root, at a field that left owners out, read
  // from the whole; on every other rank, which holds the index, none (the fields are the
  // root's).
  CellClassTable no_records;
  no_records.parts = 1, no_records.owner_record.assign(n, -1);
  std::size_t acted = 0;
  for (std::size_t F = 0; F < 2; F++)
  {
    CAPTURE(F);
    const FieldPlacingSummary summary =
        PlacingSummaryOf(b, F, route, root ? plan : ServingPlan(), no_records, 0,
                         owners::CellLedger(s, s), cells.entries, {}, V2Rows{});
    CHECK(summary.acted == (root && b.fields.at(F).not_placed > 0));
    CHECK((!summary.acted ||
           (summary.owners == 6 && summary.not_placed == b.fields.at(F).not_placed)));
    acted += summary.acted ? 1 : 0;
  }
  CHECK((root ? acted >= 1 : acted == 0));
  // "All", or fewer 3D owners than the count: no table, no decision.
  for (const PlacingSettings &whole :
       {PlacingSettings{StoredModelPlacing::kAll, {0.3, 1024, 0}},
        PlacingSettings{StoredModelPlacing::kByEnergy, {0.3, 1024, 7}}})
  {
    const BatchPlacing w = PlaceBatchByEnergy(comm, route, root ? plan : ServingPlan(),
                                              cells, whole, 2, 2, 1.0, ledger_of);
    CHECK((!w.on && w.fields.empty() && w.booked.booked.empty() && w.owners == 6));
  }
  // A count below or equal to the owners: the rule acts (the same decisions as count 0).
  for (const std::int64_t count : {5, 6})
  {
    CAPTURE(count);
    const PlacingSettings at_count = {StoredModelPlacing::kByEnergy, {0.3, 1024, count}};
    const BatchPlacing c = PlaceBatchByEnergy(comm, route, root ? plan : ServingPlan(),
                                              cells, at_count, 2, 2, 1.0, ledger_of);
    CHECK(
        (c.on && c.booked.booked == b.booked.booked && c.fields.size() == b.fields.size()));
  }
  // A placement whose OwnerList row the owner geometry does not hold: told on every rank.
  route.owner_row[2] = 999;
  CHECK_THROWS(PlaceBatchByEnergy(comm, route, root ? plan : ServingPlan(), cells, settings,
                                  2, 2, 1.0, ledger_of));
}

TEST_CASE(
    "IdentificationV2 placing pass: an owner booked at one level and not placed at the "
    "next is a CHANGED RECORD of the served set (its cause and word), the two records' "
    "weights its bound; the same booked set reads the same (CompareServedSets)",
    "[identificationv2][Serial]")
{
  using Key = ServedSetRecord::OwnerKey;
  const Key kept = {5, 105, 1, static_cast<int>(ServedBy::kStoredModel), ""};
  const Key raw = {5, 105, 1, static_cast<int>(ServedBy::kRaw), kNotPlacedWord};
  const Key other = {6, 106, 1, static_cast<int>(ServedBy::kStoredModel), ""};
  ServedSetRecord anchor, level;
  anchor.owners = {kept, other}, level.owners = {raw, other};
  std::sort(anchor.owners.begin(), anchor.owners.end());
  std::sort(level.owners.begin(), level.owners.end());
  // The weights |served| + |thin| (J): kept, 3e-18 served + 1e-18 thin; not placed, its
  // whole region's thin 2.2e-18 (raw: nothing served).
  anchor.owner_weight = {{kept, {4.0e-18, 0.0, 0.0}}, {other, {1.0e-18, 0.0, 0.0}}};
  level.owner_weight = {{raw, {2.2e-18, 0.0, 0.0}}, {other, {1.0e-18, 0.0, 0.0}}};
  anchor.q_s = level.q_s = 0.1;
  const ServedSetChange d = CompareServedSets(anchor, level);
  CHECK((!d.same && d.owners_changed));
  CHECK(std::abs(d.bound[0] - 6.2e-18) <= 1.0e-32);
  CHECK((d.bound[1] == 0.0 && d.bound[2] == 0.0));
  CHECK((d.entered_um == 0.0 && d.left_um == 0.0));  // no section run moved
  CHECK(CompareServedSets(level, level).same);
}

TEST_CASE("IdentificationV2 placing pass: a row's three cases by known answer: none on it, "
          "the estimate where 25 effective owners were drawn, else not estimated (thin "
          "energy 0 or not)",
          "[identificationv2][Serial]")
{
  // SA: thin 0.2 J not placed, no sampled owner on it (s = 0): not estimated; MS: nothing
  // not placed: none on it (exact 0); MA: an owner not placed holds its region at thin
  // energy 0 (served all the same), s = 0: not estimated, never '0 +- 0'. Entry 0: thin
  // 0.03 J, s = 0, N_e 0.3; entry 1: D 1, s 0.1 (n = 100: estimated).
  FieldPlacingSummary h;
  h.acted = true, h.owners = 4096, h.kept = 4000, h.sampled = 3, h.not_placed = 93;
  h.near_edge = {10.0, 10.0, 1.0}, h.thin_not_placed = {0.2, 0.0, 0.0};
  h.holds_not_placed = {true, false, true};
  h.type[2].near_edge = 1.0;
  h.entry = {PlacingEstimate{0.0, 0.0, 0.3}, PlacingEstimate{1.0, 0.1, 50.0}};
  h.entry_thin_not_placed = {0.03, 0.01}, h.entry_holds_not_placed = {1, 1};
  CHECK(PlacingRowCaseOf(h.type[0], true) == PlacingRowCase::kNotEstimated);
  CHECK(PlacingRowCaseOf(h.type[1], false) == PlacingRowCase::kNoneOnRow);
  CHECK(PlacingRowCaseOf(h.type[2], true) == PlacingRowCase::kNotEstimated);
  CHECK(PlacingRowCaseOf(h.entry[1], true) == PlacingRowCase::kEstimated);
  CHECK(
      PlacingRowInformation(h.entry[0], 0.03, true, 2.0) ==
      "3D models not placed: not estimated by the sample (0.0 effective sampled owners on "
      "this row; an estimate needs 25); thin 1.50e-02 of the row's energy and 1.00e-01 of "
      "its near-edge energy not placed (the loss is its correction; not bounded by it)");
  CHECK(
      PlacingRowInformation(h.entry[0], 0.03, true, 0.0) ==
      "3D models not placed: not estimated by the sample (0.0 effective sampled owners on "
      "this row; an estimate needs 25); thin 3.00e-02 J and 1.00e-01 of its near-edge "
      "energy not placed (the loss is its correction; not bounded by it)");
  CHECK(
      PlacingRowInformation(h.type[2], 0.0, true, 2.0) ==
      "3D models not placed: not estimated by the sample (0.0 effective sampled owners on "
      "this row; an estimate needs 25); thin 0.00e+00 of the row's energy and 0.00e+00 of "
      "its near-edge energy not placed (the loss is its correction; not bounded by it)");
  // No near-edge energy known: its share is left out.
  CHECK(
      PlacingRowInformation(PlacingEstimate{}, 0.03, true, 2.0) ==
      "3D models not placed: not estimated by the sample (0.0 effective sampled owners on "
      "this row; an estimate needs 25); thin 1.50e-02 of the row's energy not placed (the "
      "loss is its correction; not bounded by it)");
  CHECK(PlacingRowInformation(h.type[1], 0.0, false, 2.0) ==
        "3D models not placed: none on this row");
  CHECK(PlacingRowInformation(h.entry[1], 0.01, true, 2.0) ==
        "3D models not placed: estimate +5.00e-01 +- 2.50e-01 of the row's energy");
  // surface-participation.csv writes its cells unquoted: no sentence may hold a comma.
  for (const double value : {2.0, 0.0})
  {
    for (const PlacingEstimate &x : h.entry)
    {
      for (const bool held : {true, false})
      {
        CHECK(PlacingRowInformation(x, 0.03, held, value).find(',') == std::string::npos);
      }
    }
  }
  const std::string line = PlacingEstimateLine(h, 1, {4.0, 5.0, 2.0});
  CHECK(line.find(" SA not estimated by the sample (0.0 effective sampled owners; thin "
                  "5.000e-02 not placed, no bound of the loss)") != std::string::npos);
  CHECK(line.find(" MS 0 (no owner not placed on it)") != std::string::npos);
  CHECK(line.find(" MA not estimated by the sample (0.0 effective sampled owners; thin "
                  "0.000e+00 not placed, no bound of the loss)") != std::string::npos);
  CHECK(line.find("(fewer than 25 effective sampled owners on them): 1 of 2\n") !=
        std::string::npos);
  std::vector<owners::TargetEntry> entries(2);
  entries[0].index = 7, entries[1].index = 8, entries[1].boxed = true;
  V2Rows rows;
  rows.rows.resize(2);
  rows.rows[0].corrected = 2.0, rows.rows[1].corrected = -4.0;
  const nlohmann::json j = PlacingJson(h, entries, {4.0, 5.0, 2.0}, rows);
  const nlohmann::json &sa = j["Types"]["SA"], &e0 = j["Entries"][0], &e1 = j["Entries"][1];
  CHECK((sa["EstimatedBySample"] == false && sa["Estimate"].is_null() &&
         sa["Spread"].is_null() && sa["ThinNotPlaced"] == 0.2 &&
         sa["ThinNotPlacedShare"] == 0.05));
  CHECK((j["Types"]["MS"]["EstimatedBySample"] == false &&
         j["Types"]["MS"]["Estimate"] == 0.0 && j["Types"]["MS"]["Spread"] == 0.0));
  CHECK((j["Types"]["MA"]["EstimatedBySample"] == false &&
         j["Types"]["MA"]["Estimate"].is_null() &&
         j["Types"]["MA"]["ThinNotPlacedShare"] == 0.0));
  CHECK((e0["Entry"] == 7 && e0["EstimatedBySample"] == false && e0["Estimate"].is_null() &&
         e0["Spread"].is_null() && e0["ThinNotPlacedShare"] == 0.015));
  CHECK((e1["Entry"] == 8 && e1["Boxed"] == true && e1["EstimatedBySample"] == true &&
         e1["Estimate"] == 1.0 && e1["Spread"] == 0.1 &&
         e1["ThinNotPlacedShare"] == 0.0025));
}

TEST_CASE(
    "IdentificationV2 placing pass: the estimate's gate by Cochran's rule: one term at "
    "the floor, equal terms, the boundary, mixed signs, no owner not placed",
    "[identificationv2][Serial]")
{
  // ONE TERM drawn at the floor p = 1/128: n = 1 - p exactly in shape, and the interval
  // D +- 5 s runs from about -4.02 D to 6.02 D whatever the row lost: not estimated.
  const double p = 1.0 / 128.0;
  const auto drawn = [&](const std::vector<double> &d)
  {
    FieldPlacing f;
    f.state.assign(d.size(), Placed::kSampled);
    f.p.assign(d.size(), p);
    return EstimateNotPlaced(f, d, 1).at(0);
  };
  const PlacingEstimate one = drawn({3.0e-12});
  CHECK(std::abs(PlacingEffectiveSampled(one) - (1.0 - p)) < 1.0e-15);
  CHECK(PlacingRowCaseOf(one, true) == PlacingRowCase::kNotEstimated);
  // A PRINTED n THAT IS NOT 0: that one term gives n = 1 - p, printed 0.9 in the row's
  // sentence and on the Types' log line (from D and s in their order: 1 / (1 - p) would
  // print 1.0).
  CHECK(
      PlacingRowInformation(one, 1.0e-12, true, 4.0e-12) ==
      "3D models not placed: not estimated by the sample (0.9 effective sampled owners on "
      "this row; an estimate needs 25); thin 2.50e-01 of the row's energy not placed (the "
      "loss is its correction; not bounded by it)");
  FieldPlacingSummary floor_row;
  floor_row.acted = true, floor_row.near_edge = {1.0, 0.0, 0.0};
  floor_row.thin_not_placed = {1.0e-12, 0.0, 0.0};
  floor_row.holds_not_placed = {true, false, false}, floor_row.type[0] = one;
  CHECK(PlacingEstimateLine(floor_row, 0, {4.0e-12, 0.0, 0.0})
            .find(" SA not estimated by the sample (0.9 effective sampled owners; thin "
                  "2.500e-01 not placed, no bound of the loss)") != std::string::npos);
  // EQUAL TERMS: n = k (1 - p): 25 drawn give 24.8 (not estimated), 26 give 25.8: the gate
  // is Cochran's q p (1 - p) >= 25 (1 - 2p)^2 made a little stricter.
  CHECK(PlacingRowCaseOf(drawn(std::vector<double>(25, 2.0)), true) ==
        PlacingRowCase::kNotEstimated);
  CHECK(PlacingRowCaseOf(drawn(std::vector<double>(26, 2.0)), true) ==
        PlacingRowCase::kEstimated);
  // THE BOUNDARY: n = 25 exactly is estimated, one ulp below is not.
  CHECK(PlacingRowCaseOf(PlacingEstimate{5.0, 1.0}, true) == PlacingRowCase::kEstimated);
  CHECK(PlacingRowCaseOf(PlacingEstimate{-5.0, 1.0}, true) == PlacingRowCase::kEstimated);
  CHECK(PlacingRowCaseOf(PlacingEstimate{std::nextafter(5.0, 0.0), 1.0}, true) ==
        PlacingRowCase::kNotEstimated);
  // n PRINTED ROUNDED DOWN: the row one ulp below the gate reads 24.9, never 25.0.
  CHECK(
      PlacingRowInformation(PlacingEstimate{std::nextafter(5.0, 0.0), 1.0}, 0.5, true, 1.0)
          .find("(24.9 effective sampled owners on this row; an estimate needs 25)") !=
      std::string::npos);
  CHECK(kPlacingCochranCount == 25.0);
  // MIXED SIGNS: D = 0 on many terms: n = 0, not estimated (no interval around 0 +- 5 s).
  std::vector<double> mixed(60, 1.0);
  for (std::size_t i = 0; i < mixed.size(); i += 2)
  {
    mixed[i] = -1.0;
  }
  const PlacingEstimate cancel = drawn(mixed);
  CHECK((cancel.D == 0.0 && cancel.s > 0.0));
  CHECK(PlacingRowCaseOf(cancel, true) == PlacingRowCase::kNotEstimated);
  // NOT A NUMBER: never estimated.
  CHECK(PlacingRowCaseOf(PlacingEstimate{std::nan(""), 1.0}, true) ==
        PlacingRowCase::kNotEstimated);
  CHECK(PlacingRowCaseOf(PlacingEstimate{1.0, std::nan("")}, true) ==
        PlacingRowCase::kNotEstimated);
  // NO OWNER NOT PLACED holds the row: its energy loses exactly 0, whatever D the sampled
  // holders give: none on it (json false, 0, 0).
  const PlacingEstimate held_by_sampled = drawn(std::vector<double>(40, 1.0));
  CHECK(PlacingRowCaseOf(held_by_sampled, false) == PlacingRowCase::kNoneOnRow);
  CHECK(PlacingRowInformation(held_by_sampled, 0.0, false, 3.0) ==
        "3D models not placed: none on this row");
  // n NEVER EXCEEDS the sampled owners with a term (any signs, any p): 400 random rows.
  std::uint64_t z = 0x243F6A8885A308D3ULL;
  const auto next = [&]()
  {
    z = z * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(z >> 11) * 0x1p-53;
  };
  for (int trial = 0; trial < 400; trial++)
  {
    const auto k = static_cast<std::size_t>(1 + 40 * next());
    FieldPlacing f;
    std::vector<double> d(k);
    for (std::size_t i = 0; i < k; i++)
    {
      f.state.push_back(Placed::kSampled);
      f.p.push_back(p + (1.0 - p) * 0.999 * next());
      d[i] = (next() - 0.3) * std::ldexp(1.0, static_cast<int>(20 * next()) - 10);
    }
    const PlacingEstimate x = EstimateNotPlaced(f, d, 1).at(0);
    CHECK(PlacingEffectiveSampled(x) <= static_cast<double>(k) * (1.0 + 1.0e-12));
  }
}

TEST_CASE("IdentificationV2 placing pass: an owner not placed is in ByCause raw and "
          "RawByWord, the coverage share the summary word reads, by known answer "
          "(V2TotalsOf)",
          "[identificationv2][Serial]")
{
  // One SA entry (raw U 10): owner 0's stored model (thin 0.5, served 2) and owner 1 NOT
  // PLACED (raw under its word, thin 0.25): ByCause raw 0.25 = RawByWord's, over the
  // near-edge energy 0.75; the corrected total 10 - 0.5 + 2.
  std::vector<owners::TargetEntry> entries(1);
  entries[0].type = static_cast<int>(InterfaceDielectric::SA);
  std::vector<ServedRecord> records(2);
  OwnerRecord &a = records[0].record, &b = records[1].record;
  a.owner = 0, a.field = {0, 0}, a.by = ServedBy::kStoredModel, a.served = {2.0, 0.0, 0.0};
  b.owner = 1, b.field = {0, 0}, b.by = ServedBy::kRaw, b.word = kNotPlacedWord;
  owners::CellLedger ledger(owners::ScaleExponent(1.0), owners::ScaleExponent(4.0));
  ledger.AddTerm(0, 0, -1, 1.0), ledger.AddTerm(0, 0, 0, 0.5);
  ledger.AddTerm(0, 1, -1, 0.5), ledger.AddTerm(0, 1, 0, 0.25);
  const std::vector<double> raw_entry = {10.0};
  const V2Totals v = V2TotalsOf(0, ledger, entries, CellClassTable{}, ServingPlan{},
                                records, RawByType(entries, raw_entry));
  CHECK(v.corrected[0] == 11.5);
  CHECK(v.near_edge[0] == 0.75);
  CHECK(v.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][0] == 0.25);
  REQUIRE(v.raw_by_word.count(kNotPlacedWord) == 1);
  CHECK(v.raw_by_word.at(kNotPlacedWord)[0] == 0.25);
  CHECK(records[1].record.thin[0] == 0.25);
}

// A FIELD'S LOG LINE, its words and its two counts by known answer, on a planted route of
// six 3D owners and two SA entries (eps 1/8, m 1024, the count 0): entry 0 holds 40, 20,
// 10, 5, 2 and 1 on owners 0 to 5 (and 50 of a section owner), entry 1 (a small row) 0.5
// and 0.25 on owners 3 and 4 and 0.0625 on owner 5. The Types' line keeps owners 0 to 2
// (those left hold 8.8125 <= 16.1); entry 0's line the same three; entry 1's owners 3 and 4
// (owner 5 left: 0.0625 <= 0.1015625). N = 5 owners on the entries' lines, M = 2 of them
// beyond the Types' and the boxes' lines (kept by the entry's line alone), kept 5.
TEST_CASE("IdentificationV2 placing pass: a field's log line, its words and the entries' "
          "lines' two counts by known answer",
          "[identificationv2][Serial]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const std::size_t n = 6;
  ServingRoute route;
  route.root = std::make_unique<WiringRoot>();
  HandOver planted;
  planted.owners.resize(n), planted.owner_runs_off.assign(n + 1, 0);
  route.handover =
      BroadcastHandOver(comm, [&planted]() { return planted; }, HandOverPolicy{});
  ServingPlan plan;
  plan.owner_by.assign(n, ServedBy::kStoredModel), plan.owner_word.assign(n, "");
  SurfaceCells cells;
  for (std::size_t i = 0; i < n; i++)
  {
    route.owner_row.push_back(100 + static_cast<std::int64_t>(i));
    plan.placements.emplace_back().owner = static_cast<std::int64_t>(i);
    cells.geometry.row.push_back(static_cast<std::int32_t>(100 + i));
    owners::OwnerKey k;
    k.p_min = {10.0 * static_cast<double>(i) + 1.0, 0.0, 0.0}, k.length = 1.0;
    cells.geometry.tier.push_back(0), cells.geometry.g.keys.push_back(k);
  }
  for (int e = 0; e < 2; e++)
  {
    owners::TargetEntry &entry = cells.entries.emplace_back();
    entry.index = e + 1, entry.type = static_cast<int>(InterfaceDielectric::SA);
  }
  const std::array<double, 6> big = {40.0, 20.0, 10.0, 5.0, 2.0, 1.0},
                              small = {0.0, 0.0, 0.0, 0.5, 0.25, 0.0625};
  const int s = owners::ScaleExponent(1.0e4);
  const auto ledger_of = [&](std::size_t, const CellClassifier &)
  {
    owners::CellLedger L(s, s);
    for (std::size_t i = 0; i < n; i++)
    {
      L.AddTerm(0, static_cast<std::int32_t>(i), 0, big[i]);
      if (small[i] != 0.0)
      {
        L.AddTerm(1, static_cast<std::int32_t>(i), 0, small[i]);
      }
    }
    L.AddTerm(0, -7, 0, 50.0), L.AddTerm(0, owners::kPartOutside, 0, 1000.0);
    return L;
  };
  const PlacingSettings settings = {StoredModelPlacing::kByEnergy, {0.125, 1024, 0}};
  BatchPlacing b;
  const std::string log = test::CaptureStdout(
      [&]()
      {
        b = PlaceBatchByEnergy(comm, route, plan, cells, settings, 1, 1, 1.0, ledger_of);
      });
  REQUIRE(b.fields.size() == 1);
  CHECK(b.fields[0].kept == 5);
  CHECK(b.fields[0].target_beyond_types == 2);
  CAPTURE(log);
  CHECK(log.find("Identification v2 stored models by the solved field: field 0: 6 3D "
                 "owners: kept 5, sampled ") != std::string::npos);
  CHECK(log.find("; the target entries' own lines keep 5 owners, 2 of them beyond the "
                 "Types' and the boxes' lines\n") != std::string::npos);
  CHECK(log.find(" 3D owners for its 1 fields (an owner not placed at a field reads raw "
                 "there: NOT-PLACED-LOW-ENERGY); \"StoredModelPlacing\": \"All\" places "
                 "every stored model\n") != std::string::npos);
}
