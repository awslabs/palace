// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P6, lane P6a, commit a4 (1) (rulings P6-R101, P6-R102): THE
// WIRING's own parts on planted inputs: the process of a Version-4 index as read, the
// owners handed and their ledger (a T2 span touching a claim at its end does not hold it:
// the split stage's own cover rule), the kept chains, the metal function on a1's sheet and
// the mapped stretch by the inverse placement. Synthetic data only.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2split.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

TEST_CASE("IdentificationV2 wiring THE PROCESS of a Version-4 index as read: the radius's "
          "literal, R by the Version-3 reader's arithmetic (P6-R101 Q1)",
          "[identificationv2][Serial]")
{
  const nlohmann::json index = nlohmann::json::parse(R"({"Version": 4,
      "MatchingRadius": 1.9, "Fabrication": {"MetalThickness": 0.1, "OveretchDepth": 0.05,
      "SidewallAngle": 90.0, "TopRoundingRadius": 0.0, "BottomRoundingRadius": 0.0,
      "SubstratePermittivity": 11.45, "LengthUnit": "um"}})");
  for (const double scale : {1.0, 3.0, 1.0 / 3.0, 2e-2})
  {
    const LibraryProcess p = ProcessOfStoreIndex(index, scale);
    CHECK(p.R_um == 1.9);
    CHECK(p.R == 1.9 / scale);
    REQUIRE(p.profile);
    CHECK(*p.profile == std::array<double, 5>{0.1, 0.05, 90.0, 0.0, 0.0});
    CHECK(p.length_unit == "um");
  }
  nlohmann::json partial = index;
  partial["Fabrication"].erase("SidewallAngle");
  partial["Fabrication"]["LengthUnit"] = 1;
  const LibraryProcess q = ProcessOfStoreIndex(partial, 1.0);
  CHECK((!q.profile && q.length_unit.empty() && q.R_um == 1.9));
  const LibraryProcess none = ProcessOfStoreIndex(nlohmann::json::object(), 1.0);
  CHECK((none.R == 0.0 && none.R_um == 0.0 && !none.profile));
}

TEST_CASE(
    "IdentificationV2 wiring THE STATIONS' PROCESS from a Version-4 index as read: "
    "the tree's built store gives the station fixture's process byte for byte; a field "
    "missing or another length unit is NO-PROCESS; a mesh not in um is MESH-UNIT "
    "(P6-R103 G6, P6-R113 Q-U)",
    "[identificationv2][Serial]")
{
  const fs::path data = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const auto read = [](const fs::path &p)
  {
    std::ifstream in(p, std::ios::binary);
    REQUIRE(in.good());
    return nlohmann::json::parse(in);
  };
  const nlohmann::json index = read(data / "p6" / "store-built" / "process-library.json");
  const nlohmann::json fixture = read(data / "stationsmp" / "expected.json");
  const LibraryProcess p = ProcessOfStoreIndex(index, 1.0);
  const nlohmann::json process = StationProcessOf(p);
  CHECK(process.dump() == fixture.at("process").dump());  // number types and bits kept
  CHECK(StationServingLimit(p, 1.0e-6).empty());
  for (const auto &[field, key] :
       {std::pair{"InterfaceLayers", ""}, std::pair{"InterfaceLayers", "MA"},
        std::pair{"SubstratePermittivity", ""}, std::pair{"TopRoundingRadius", ""}})
  {
    nlohmann::json cut = index;
    auto &fab = cut.at("Fabrication");
    if (std::string(key).empty())
    {
      fab.erase(field);
    }
    else
    {
      fab.at(field).erase(key);
    }
    const LibraryProcess q = ProcessOfStoreIndex(cut, 1.0);
    CHECK(StationProcessOf(q).is_null());
    const std::string line = StationServingLimit(q, 1.0e-6);
    CHECK(line.find("NO STATION IS LOOKED UP (NO-PROCESS)") != std::string::npos);
  }
  nlohmann::json mm = index;
  mm.at("Fabrication").at("LengthUnit") = "mm";
  CHECK(StationProcessOf(ProcessOfStoreIndex(mm, 1.0)).is_null());
  nlohmann::json text = index;
  text.at("Fabrication").at("InterfaceLayers").at("SA").at("Thickness") = "0.002";
  CHECK(StationProcessOf(ProcessOfStoreIndex(text, 1.0)).is_null());
  // The mesh's unit first (the twin's own order), whatever the process.
  for (const double unit_m : {1.0e-3, 1.0e-9, 1.000001e-6})
  {
    CHECK(StationServingLimit(p, unit_m).find("NO STATION IS LOOKED UP (MESH-UNIT)") !=
          std::string::npos);
  }
  CHECK(StationServingLimit(ProcessOfStoreIndex(mm, 1.0), 1.0e-3).find("(MESH-UNIT)") !=
        std::string::npos);
}

namespace
{

// A planted hand-out: one open chain of P2's reading arclength [0, 8] (layer 0 at z = 0),
// claims [0, 4) and [4, 8); owner rows T1, T2 (its stretch [0, 4]: it touches claim 1 at
// its end), T3 (STATION-CHECK), T3 (SHEET-SIDE), T4, T5 (claim 1).
struct Planted
{
  SplitStageInput split_input;
  SplitStageResult split;
  ClaimSet claims;
  PreflightStageResult preflight;
  std::vector<owners::KeptChain> chains;
};

Planted MakePlanted()
{
  Planted p;
  split::SplitChain c;
  c.x = {{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {8.0, 0.0, 0.0}};
  c.q = {0.0, 4.0, 8.0};
  c.layer = 0;
  p.split_input.chains = {c};
  p.split_input.layer_z = {0.0};
  p.split_input.to_um = 1.0;
  p.split_input.params.tau_id = 1e-9;
  p.claims.chain = {0, 0};
  p.claims.t0_k = p.claims.t0_r = {0.0, 4.0};
  p.claims.t1_k = p.claims.t1_r = {4.0, 8.0};
  p.claims.section = {0, 0};
  p.claims.reasons = {1, 2};
  p.claims.first = {0, 1};
  p.claims.flags = {0, 0};
  split::Stretch st;
  st.chain = 0, st.t0 = 0.0, st.t1 = 4.0, st.claims = {0, 1};
  p.split.split.stretches.stretches = {st};
  p.split.split.region = {0};
  p.split.split.t2_region = {0};
  p.split.split.t2 = {split::RegionTemplate{}};
  p.split.owners.t2_row = {1};
  split::OwnerList &o = p.split.owners.list;
  o.tier = {split::kTierSectionHome, split::kTierCornerMember, split::kTierWindow,
            split::kTierWindow,      split::kTierContent,      split::kTierRawTruncCond};
  o.span_off = {0, 1, 2, 3, 4, 5, 6};
  o.span_chain = {0, 0, 0, 0, 0, 0};
  o.span_xi0 = {0.0, 0.0, 4.0, 5.0, 6.0, 7.0};
  o.span_xi1 = {8.0, 4.0, 5.0, 6.0, 7.0, 8.0};
  o.prov_off = {0, 1, 2, 3, 4, 5, 6};
  o.prov = {0, 7, 1, 1, 1, 1};
  o.flags = {0, 0, split::kOwnerStationCheck, 0, 0, 0};
  for (const std::int64_t row : {2, 3, 1})
  {
    split::CutProblem cp;
    cp.family = row == 1 ? split::kFamilyCorner : split::kFamilyWindow;
    cp.owner = row;
    cp.z0 = 0.0;
    p.split.problems.push_back(cp);
  }
  return p;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 wiring THE OWNERS HANDED and their ledger; a T2 span touching a "
    "claim at its end does not hold it (P6-R102 G1-G3)",
    "[identificationv2][Serial]")
{
  Planted p = MakePlanted();
  p.preflight.owner_fate = {kFateNoProblem,
                            static_cast<std::int8_t>(OwnerOutcome::kFormed),
                            static_cast<std::int8_t>(OwnerOutcome::kStationCheck),
                            static_cast<std::int8_t>(OwnerOutcome::kSheetSide),
                            kFateNoProblem,
                            kFateNoProblem};
  PreflightProblem formed;
  formed.owner = 1, formed.layer = 0, formed.side = -1;
  formed.S_um = {{{0.0, 0.0}, {4.0, 0.0}}};
  p.preflight.problems = {formed};
  owners::KeptChain k;
  k.x = {{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {8.0, 0.0, 0.0}};
  k.xi = {0.0, 4.0, 8.0};
  k.length = 8.0;
  k.n_metal = {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};
  p.chains = {k};
  const HandedOwners h =
      HandedOwnersOf(p.split_input, p.split, p.preflight, p.claims, p.chains);
  CHECK(h.owner_row == std::vector<std::int64_t>{1, 3, 5});
  CHECK((h.rows == 4 && h.formed == 1 && h.sheet_side == 1 && h.trunc_cond == 1));
  CHECK(h.not_handed[static_cast<std::size_t>(NotHanded::kStationCheck)] == 1);
  CHECK(h.not_handed[static_cast<std::size_t>(NotHanded::kContent)] == 1);
  // The T2's pieces end at t = 4 on claim 1's start: claim 0 alone is held (P5-R34).
  CHECK(h.spans.stretch == std::vector<std::int32_t>{0, 1, 1});
  CHECK(h.spans.stretch_off == std::vector<std::int64_t>{0, 1, 2, 3});
  CHECK(h.spans.span_off == std::vector<std::int64_t>{0, 1, 2, 3});
  REQUIRE(h.owners.size() == 3);
  CHECK((h.owners[0].length_pm == 4000000 && h.owners[1].length_pm == 1000000));
  CHECK((h.owners[0].substrate_side == -1 && h.owners[0].box));
  CHECK((h.owners[1].substrate_side == 0 && !h.owners[1].box));
  CHECK(h.owners[1].sheet == "layer 0 z 0 um");
  CHECK(h.owners[2].tier == split::kTierRawTruncCond);
  CHECK_NOTHROW(CheckLedger(h, p.split.owners.list.tier));
  // Each RAW fate of a row is counted under its own word, and under no other (review
  // MINOR-4); a fate the map does not name is OTHER; a tier-3 row the split stage formed no
  // cut for is NO-CUT (ruling P6-R118). Row 2 (or 3, its cut removed); row 4 is CONTENT.
  const auto drop_cut = [](Planted q)
  {
    q.split.problems.erase(q.split.problems.begin() + 1);  // row 3's
    q.preflight.owner_fate[3] = kFateNoProblem;
    return q;
  };
  for (const auto &[fate, word] :
       {std::pair{static_cast<std::int8_t>(OwnerOutcome::kStationCheck),
                  NotHanded::kStationCheck},
        std::pair{static_cast<std::int8_t>(OwnerOutcome::kLoopKind), NotHanded::kLoopKind},
        std::pair{static_cast<std::int8_t>(OwnerOutcome::kDegenerateS),
                  NotHanded::kDegenerateS},
        std::pair{static_cast<std::int8_t>(OwnerOutcome::kDomain), NotHanded::kDomain},
        std::pair{kFateNoSubCluster, NotHanded::kNoSubCluster},
        std::pair{kFateOffLayer, NotHanded::kOffLayer},
        std::pair{std::int8_t{42}, NotHanded::kOther},
        std::pair{kFateNoProblem, NotHanded::kNoCut}})
  {
    INFO("word " << NotHandedWord(word));
    Planted q = word == NotHanded::kNoCut ? drop_cut(p) : p;
    q.preflight.owner_fate[word == NotHanded::kNoCut ? 3 : 2] = fate;
    const HandedOwners g =
        HandedOwnersOf(q.split_input, q.split, q.preflight, q.claims, q.chains);
    for (std::size_t c = 0; c < kNotHandedCount; c++)
    {
      const auto expect = (c == static_cast<std::size_t>(word))                  ? 1
                          : (c == static_cast<std::size_t>(NotHanded::kContent)) ? 1
                          : (c == static_cast<std::size_t>(NotHanded::kStationCheck) &&
                             word == NotHanded::kNoCut)
                              ? 1
                              : 0;
      CHECK(g.not_handed[c] == expect);
    }
    CHECK(g.owners.size() == (word == NotHanded::kNoCut ? 2u : 3u));  // rows 1, (3), 5
    CHECK_NOTHROW(CheckLedger(g, q.split.owners.list.tier));
  }
  // The ledger refuses a row order broken or a count that does not close.
  HandedOwners bad = h;
  std::swap(bad.owner_row[0], bad.owner_row[1]);
  CHECK_THROWS_AS(CheckLedger(bad, p.split.owners.list.tier), std::logic_error);
  bad = h;
  bad.not_handed[static_cast<std::size_t>(NotHanded::kDomain)]++;
  CHECK_THROWS_AS(CheckLedger(bad, p.split.owners.list.tier), std::logic_error);
  // A preflight without one fate a row (nothing formed) is not wired.
  p.preflight.owner_fate.pop_back();
  CHECK_THROWS_AS(HandedOwnersOf(p.split_input, p.split, p.preflight, p.claims, p.chains),
                  std::logic_error);
}

TEST_CASE("IdentificationV2 wiring THE KEPT CHAINS, THE METAL FUNCTION on a1's sheet and "
          "THE MAPPED STRETCH by the inverse placement (P6-R102 G4)",
          "[identificationv2][Serial]")
{
  KeptPolyline open, loop;
  open.x = {{0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}};
  open.s = {0.0, 3.0};
  loop.loop = true;
  loop.x = {{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {2.0, 2.0, 0.0}, {0.0, 2.0, 0.0}};
  loop.s = {0.0, 2.0, 4.0, 6.0, 8.0};
  const std::vector<std::vector<Point3>> nm = {
      {{0.0, 1.0, 0.0}},
      {{0.0, 1.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}, {1.0, 0.0, 0.0}}};
  const auto chains = KeptChainsOf({open, loop}, nm);
  REQUIRE(chains.size() == 2);
  CHECK((chains[0].xi == std::vector<double>{0.0, 3.0} && chains[0].length == 3.0));
  CHECK(
      (chains[1].xi == std::vector<double>{0.0, 2.0, 4.0, 6.0} && chains[1].length == 8.0));
  CHECK((chains[1].closed && chains[1].n_metal.size() == 4));
  CHECK_THROWS_AS(KeptChainsOf({open}, nm), std::logic_error);
  // a1's sheet of the square loop (metal inside, conductor 7), the mesh unit 0.5 um.
  split::SplitChain sq;
  sq.loop = true;
  sq.x = loop.x;
  sq.layer = 0;
  sq.n_metal0 = {0.0, 1.0, 0.0};
  sq.seg_subedge = {0, 1, 2, 3};
  const std::vector<PlanSheet> sheets = {SheetOf({sq}, {7, 7, 7, 7}, 0, 0.0)};
  HandedOwners h;
  LookupOwner3D o;
  o.owner = 12;
  h.owners = {o};
  h.layers = {{0, -1}};
  const PlaneMetalFunction metal = SheetMetalFunction(h, sheets, 0.5, 1.0);
  const PlaneMetal in = metal(12, 0, {0.5, 0.25}), out = metal(12, 0, {1.5, 0.25});
  CHECK((in.conductor == 7 && in.edge_distance == 0.25));
  CHECK((out.conductor == -1 && out.edge_distance == 0.5));
  CHECK((metal(12, 1, {0.5, 0.5}).conductor == -1 &&
         std::isinf(metal(12, 1, {0.5, 0.5}).edge_distance)));
  CHECK_THROWS_AS(metal(13, 0, {0.5, 0.5}), std::logic_error);
  // The mapped stretch: x_u = O_p + x M_p turned back exactly (a quarter turn, an offset).
  HandOver ho;
  LookupAnswer a;
  LookupCandidate c;
  c.placed.origin = {10.0, -2.0};
  c.placed.frame = {0.0, 1.0, -1.0, 0.0};
  a.candidates = {c, c};
  ho.owners = {a};
  h.S_um = {{{{10.0, -2.0}, {10.0, 1.0}}, {{13.0, -2.0}}}};
  h.owner_row = {12};
  const auto files = WiringDumpFiles(ho, h);
  CHECK(files.size() == 4);
  const auto xy = npy::Float64Values(npy::ParseNpy(files.at("mapped_stretch_xy.npy")));
  CHECK(xy ==
        std::vector<double>{0.0, 0.0, 3.0, 0.0, 0.0, -3.0, 0.0, 0.0, 3.0, 0.0, 0.0, -3.0});
  const auto cand = npy::ParseNpy(files.at("mapped_stretch_cand_off.npy"));
  const auto poly = npy::ParseNpy(files.at("mapped_stretch_poly_off.npy"));
  CHECK((cand.shape == std::vector<std::size_t>{3} &&
         poly.shape == std::vector<std::size_t>{5}));
  CHECK(npy::ParseNpy(files.at("owner_row.npy")).shape == std::vector<std::size_t>{1});
}

TEST_CASE(
    "IdentificationV2 wiring THE OWNER ROWS handed on, on every rank: the root's, bit "
    "for bit, whatever another rank held (review MINOR-7)",
    "[identificationv2][Serial][Parallel]")
{
  const std::vector<std::int64_t> root_rows = {3, 5, 9, std::int64_t(1) << 40};
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  CHECK(BroadcastOwnerRows(MPI_COMM_WORLD,
                           root ? root_rows : std::vector<std::int64_t>{7}) == root_rows);
  CHECK(BroadcastOwnerRows(MPI_COMM_WORLD, root ? std::vector<std::int64_t>{} : root_rows)
            .empty());
}

TEST_CASE("IdentificationV2 wiring THE SIDE WORDS: an owner row with bit 5 or 6 is not "
          "handed on any tier, counted OFF-PLANE (bit 5, also with 6) or "
          "METAL-SIDE-UNDECIDED, never NO-CUT (P5-R41, R42; ruling P6-R123)",
          "[identificationv2][Serial]")
{
  Planted p = MakePlanted();
  p.preflight.owner_fate = {kFateNoProblem,
                            static_cast<std::int8_t>(OwnerOutcome::kFormed),
                            static_cast<std::int8_t>(OwnerOutcome::kStationCheck),
                            static_cast<std::int8_t>(OwnerOutcome::kSheetSide),
                            kFateNoProblem,
                            kFateNoProblem};
  PreflightProblem formed;
  formed.owner = 1, formed.layer = 0, formed.side = -1;
  formed.S_um = {{{0.0, 0.0}, {4.0, 0.0}}};
  p.preflight.problems = {formed};
  owners::KeptChain k;
  k.x = {{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {8.0, 0.0, 0.0}};
  k.xi = {0.0, 4.0, 8.0};
  k.length = 8.0;
  k.n_metal = {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};
  p.chains = {k};
  const auto off = split::kOwnerOffPlane, und = split::kOwnerMetalSideUndecided;
  const auto both = static_cast<std::uint8_t>(off | und);
  // (row, its flags, its cut removed, the word): row 3 a window the split stage formed no
  // cut for (its fate no problem), row 5 a TRUNC-COND row (tier 5, never a cut), row 1 a
  // corner member with its cut and problem dropped as the split stage hands it (ruling
  // P6-R126), and once with its cut (the bit is read before the cut).
  struct Row
  {
    std::size_t row;
    std::uint8_t flags;
    bool drop_cut;
    NotHanded word;
  };
  for (const Row &r : {Row{3, off, true, NotHanded::kOffPlane},
                       Row{3, und, true, NotHanded::kMetalSideUndecided},
                       Row{3, both, true, NotHanded::kOffPlane},
                       Row{5, und, false, NotHanded::kMetalSideUndecided},
                       Row{1, off, true, NotHanded::kOffPlane},
                       Row{1, und, true, NotHanded::kMetalSideUndecided},
                       Row{1, und, false, NotHanded::kMetalSideUndecided},
                       Row{3, 0, true, NotHanded::kNoCut}})
  {
    INFO("row " << r.row << " flags " << int(r.flags) << " drop " << r.drop_cut);
    Planted q = p;
    if (r.drop_cut)
    {
      const auto own = static_cast<std::int64_t>(r.row);
      std::erase_if(q.split.problems, [own](const auto &cp) { return cp.owner == own; });
      std::erase_if(q.preflight.problems, [own](const auto &f) { return f.owner == own; });
      q.preflight.owner_fate[r.row] = kFateNoProblem;
    }
    q.split.owners.list.flags[r.row] |= r.flags;
    const HandedOwners g =
        HandedOwnersOf(q.split_input, q.split, q.preflight, q.claims, q.chains);
    for (std::size_t c = 0; c < kNotHandedCount; c++)
    {
      const bool base = c == static_cast<std::size_t>(NotHanded::kStationCheck) ||
                        c == static_cast<std::size_t>(NotHanded::kContent);
      CHECK(g.not_handed[c] == (c == static_cast<std::size_t>(r.word) ? 1 : 0) + base);
    }
    CHECK(g.owners.size() == 2u);
    CHECK(std::find(g.owner_row.begin(), g.owner_row.end(),
                    static_cast<std::int64_t>(r.row)) == g.owner_row.end());
    CHECK_NOTHROW(CheckLedger(g, q.split.owners.list.tier));
  }
  // MINOR-2 (P6-R124): a fate the map does not name is OTHER on every tier, a tier-5 row
  // too.
  Planted q = p;
  q.preflight.owner_fate[5] = 42;
  const HandedOwners g =
      HandedOwnersOf(q.split_input, q.split, q.preflight, q.claims, q.chains);
  CHECK(g.not_handed[static_cast<std::size_t>(NotHanded::kOther)] == 1);
  CHECK(g.owner_row == std::vector<std::int64_t>{1, 3});
  CHECK_NOTHROW(CheckLedger(g, q.split.owners.list.tier));
  CHECK(NotHandedWord(NotHanded::kOffPlane) == "OFF-PLANE");
  CHECK(NotHandedWord(NotHanded::kMetalSideUndecided) == "METAL-SIDE-UNDECIDED");
  CHECK_FALSE(SideWordOf(split::kOwnerWholeLoop | split::kOwnerStationCheck).has_value());
}

TEST_CASE("IdentificationV2 wiring THE VERSION-4 INDEX READ BY EVERY RANK: a refusal the "
          "last rank meets, returned or thrown by the reader, stops every rank by name "
          "(ruling P6-R124, review MINOR-3)",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const bool last = Mpi::Rank(comm) + 1 == Mpi::Size(comm);
  const fs::path store =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6" / "store-built";
  ResponseCorrection request;
  request.developer = true;
  request.library = (store / "process-library.json").string();
  CHECK(ReadVersion4LoadCheckOnEveryRank(request, 1.0, comm).library.refusal.empty());
  const auto stop_of = [&](const std::string &library_of_last)
  {
    ResponseCorrection r = request;
    r.library = last ? library_of_last : r.library;
    try
    {
      ReadVersion4LoadCheckOnEveryRank(r, 1.0, comm);
    }
    catch (const std::exception &e)
    {
      return std::string(e.what());
    }
    return std::string();
  };
  // The index's file name refused (a returned refusal); an index that cannot be read (the
  // store reader throws): on the last rank only, every rank stops.
  for (const std::string bad : {(store / "index.json").string(),
                                (store / "absent" / "process-library.json").string()})
  {
    INFO("the last rank's library " << bad);
    const std::string what = stop_of(bad);
    CHECK(what.find("IDENTIFICATION v2 STOP: a rank could not read the Version-4 index") !=
          std::string::npos);
    const bool other = what.find("another rank's read was refused") != std::string::npos;
    CHECK(other == !last);
  }
}

TEST_CASE(
    "IdentificationV2 wiring the store read's files over the ranks equal the root's own "
    "read (ruling WR-R41 (3))",
    "[identificationv2][Serial][Parallel]")
{
  // SpreadEntryFiles at every rank count against ReadEntryFiles name by name on the root
  // (entry.json's bytes, entry.npz's existence), with a name no store holds; every block
  // kept; then ReadLibrary given them against ReadLibrary of the store alone: the same
  // entries (each build's entry.json as read, its refusal, its record's cause, its problem
  // kind), the refusals by name and the K-RAISED count, on two version-1 stores of record
  // and four version-2 ones (two of them refused by their index: a key listed twice, a
  // duplicated fabrication: no entry on either side).
  MPI_Comm comm = Mpi::World();
  const fs::path data = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  StoreReadOptions options;
  options.json_only = true;
  for (const fs::path &store :
       {data / "p6" / "store", data / "p6" / "store-built", data / "p6v2" / "store-v2",
        data / "p6v2" / "mc-none", data / "p6v2" / "mc-twice", data / "p6v2" / "mc-dupfab"})
  {
    CAPTURE(store.string());
    std::vector<std::string> names;
    if (Mpi::Root(comm))
    {
      for (const auto &row : ReadStoreIndex(store, options).rows)
      {
        names.push_back(row.name);
      }
      names.push_back("3d/no-such-build");
    }
    EntryFilesReadings readings;
    const auto files = SpreadEntryFiles(comm, store, names, readings);
    if (!Mpi::Root(comm))
    {
      CHECK(files.empty());
      CHECK(readings.blocks == 0);
      continue;
    }
    CHECK(readings.blocks == Mpi::Size(comm));
    // The readings: the largest block's calls by a file's path, as the store has them
    // (three a name whose entry.json is a file: opened, sized, entry.npz looked for; two
    // else, as for the name no store holds); the slowest rank's seconds a rank's, no fewer
    // than the median's.
    const auto P = static_cast<std::int64_t>(Mpi::Size(comm));
    const auto N = static_cast<std::int64_t>(names.size());
    const auto calls_of = [&](std::int64_t k)
    { return fs::is_regular_file(store / names[k] / "entry.json") ? 3 : 2; };
    std::int64_t most = 0;
    for (std::int64_t r = 0; r < P; r++)
    {
      std::int64_t block = 0;
      for (std::int64_t k = N * r / P; k < N * (r + 1) / P; k++)
      {
        std::int64_t made = 0;
        ReadEntryFiles(store, names[k], &made);
        CHECK(made == calls_of(k));
        block += calls_of(k);
      }
      most = std::max(most, block);
    }
    CHECK(readings.most_operations == most);
    CHECK((readings.slowest_rank >= 0 && readings.slowest_rank < P));
    CHECK(readings.slowest_seconds >= readings.median_seconds);
    CHECK(readings.median_seconds >= 0.0);
    REQUIRE(files.size() == std::set<std::string>(names.begin(), names.end()).size());
    for (const auto &name : names)
    {
      const EntryFiles own = ReadEntryFiles(store, name);
      const EntryFiles &spread = files.at(name);
      CHECK(spread.json == own.json);
      CHECK(spread.npz == own.npz);
      CHECK(spread.npz_unknown == own.npz_unknown);
    }
    CHECK(!files.at("3d/no-such-build").json);
    const Library a = ReadLibrary(store, options), b = ReadLibrary(store, options, files);
    CHECK(a.index.refusal.has_value() == b.index.refusal.has_value());
    CHECK((a.index.refusal.has_value() || !a.entries.empty()));  // refused: no entry
    REQUIRE(a.entries.size() == b.entries.size());
    for (std::size_t i = 0; i < a.entries.size(); i++)
    {
      const auto &x = a.entries[i], &y = b.entries[i];
      CAPTURE(x.build.row.name);
      CHECK(x.build.row.name == y.build.row.name);
      CHECK(x.build.entry.dump() == y.build.entry.dump());
      CHECK(x.refusal.has_value() == y.refusal.has_value());
      if (x.refusal && y.refusal)
      {
        CHECK(x.refusal->check == y.refusal->check);
        CHECK(x.refusal->what == y.refusal->what);
      }
      CHECK(x.record_cause == y.record_cause);
      CHECK(x.problem.has_value() == y.problem.has_value());
      CHECK(x.section.has_value() == y.section.has_value());
    }
    CHECK(a.refused == b.refused);
    CHECK(a.raised == b.raised);
  }
}

TEST_CASE(
    "IdentificationV2 wiring the candidates' contacts over the ranks equal the root's own "
    "read (ruling WR-R41 (3))",
    "[identificationv2][Serial][Parallel]")
{
  // SpreadSheetContacts at every rank count against ReadCandidateContacts on the root, on
  // the four stores of the tree with 3D archives: every unrefused build with entry.json's
  // bytes as ReadEntryFiles reads them (the 3D ones: their rows bit for bit; the sections:
  // read and refused, FIELD-TYPE, with the root's words); a 3D build's bytes under a name
  // no store holds: read and refused as the root's own read; a build given bytes that
  // are not JSON: left to the root (not in the map); a store with no 3D build's bytes: the
  // spread's size alone. Every block kept. Then the lookup's offered 3D entries
  // (Entries3D): ascending, each one's problem read, ranked; and the wiring's offer of them
  // (OfferedContactBuilds): their bytes, never a refused build.
  MPI_Comm comm = Mpi::World();
  const fs::path data = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  StoreReadOptions options;
  options.json_only = true;
  std::size_t rows_compared = 0, offered_total = 0, planted_total = 0;
  for (const fs::path &store : {data / "p6" / "store-built", data / "p6v2" / "store-v2",
                                data / "p7" / "store-product", data / "p7" / "store"})
  {
    CAPTURE(store.string());
    std::optional<Library> library;
    std::vector<std::pair<std::string, std::string>> offered;
    std::string bytes_3d;
    if (Mpi::Root(comm))
    {
      library.emplace(ReadLibrary(store, options));
      for (const auto &entry : library->entries)
      {
        const auto json = ReadEntryFiles(store, entry.build.row.name).json;
        bytes_3d = (json && entry.build.row.family == "3D") ? *json : bytes_3d;
        if (!entry.build.refusal && json)
        {
          offered.emplace_back(entry.build.row.name, *json);
        }
      }
      if (!bytes_3d.empty())  // a store whose index is refused reads no build
      {
        offered.emplace_back("3d/no-such-build", bytes_3d);
        offered.emplace_back(offered.front().first + "-not-json", "{not json");
      }
    }
    int blocks = 0;
    const auto spread = SpreadSheetContacts(comm, store, offered, blocks);
    if (!Mpi::Root(comm))
    {
      CHECK(spread.empty());
      continue;
    }
    CHECK(blocks == Mpi::Size(comm));
    CAPTURE(offered.size());
    if (bytes_3d.empty())
    {
      CHECK(spread.size() == offered.size());
      continue;
    }
    CHECK(!spread.count(offered.front().first + "-not-json"));
    CHECK(spread.size() == offered.size() - 1);
    for (const auto &entry : library->entries)
    {
      CAPTURE(entry.build.row.name);
      const auto at = spread.find(entry.build.row.name);
      if (at == spread.end())
      {
        CHECK(entry.build.refusal.has_value());
        continue;
      }
      const SheetContacts own = ReadCandidateContacts(store, entry);
      const SheetContacts &got = at->second;
      REQUIRE(own.refusal.has_value() == got.refusal.has_value());
      if (own.refusal)
      {
        CHECK(own.refusal->check == got.refusal->check);
        CHECK(own.refusal->what == got.refusal->what);
      }
      CHECK((entry.build.row.family == "3D" ||
             (own.refusal && own.refusal->check == "FIELD-TYPE")));
      REQUIRE(own.rows.size() == got.rows.size());
      for (std::size_t k = 0; k < own.rows.size(); k++, rows_compared++)
      {
        CHECK(own.rows[k].vertex == got.rows[k].vertex);
        CHECK(own.rows[k].group == got.rows[k].group);
        CHECK(std::memcmp(own.rows[k].x.data(), got.rows[k].x.data(),
                          sizeof(own.rows[k].x)) == 0);
      }
    }
    StoredBuild missing;
    missing.row.name = "3d/no-such-build", missing.entry = nlohmann::json::parse(bytes_3d);
    const SheetContacts none = ReadSheetContacts(store, missing);
    REQUIRE(none.refusal);
    REQUIRE(spread.at("3d/no-such-build").refusal);
    CHECK(spread.at("3d/no-such-build").refusal->check == none.refusal->check);
    CHECK(spread.at("3d/no-such-build").refusal->what == none.refusal->what);
    const LibraryLookup lookup(*library, {}, [](const LibraryEntry &) -> SheetContacts
                               { throw std::logic_error("no contact read here"); });
    const auto offered3d = lookup.Entries3D();
    CHECK(std::is_sorted(offered3d.begin(), offered3d.end()));
    CHECK(std::adjacent_find(offered3d.begin(), offered3d.end()) == offered3d.end());
    for (const std::size_t i : offered3d)
    {
      CHECK(library->entries[i].problem.has_value());
      CHECK(library->entries[i].build.row.rank.has_value());
    }
    // The wiring's offer (OfferedContactBuilds): every pair holds its build's entry.json
    // bytes; then on a copy of the library with every offered build refused but the first
    // (JSON-SHA, planted), the offer is the first one's alone: a refused build is never
    // offered.
    std::map<std::string, EntryFiles> files;
    for (const auto &entry : library->entries)
    {
      files.emplace(entry.build.row.name, ReadEntryFiles(store, entry.build.row.name));
    }
    const auto offer = OfferedContactBuilds(*library, lookup, files);
    for (const auto &[name, bytes] : offer)
    {
      CHECK(bytes == *files.at(name).json);
    }
    Library refused = *library;
    std::set<std::string> planted;
    for (std::size_t j = 0; j < offer.size(); j++)
    {
      for (auto &entry : refused.entries)
      {
        if (j > 0 && entry.build.row.name == offer[j].first)
        {
          entry.build.refusal = StoreRefusal{"JSON-SHA", "planted"};
          planted.insert(offer[j].first);
        }
      }
    }
    const LibraryLookup refused_lookup(refused, {},
                                       [](const LibraryEntry &) -> SheetContacts
                                       { throw std::logic_error("no contact read here"); });
    const auto kept = OfferedContactBuilds(refused, refused_lookup, files);
    CHECK(kept.size() == offer.size() - planted.size());
    for (const auto &[name, bytes] : kept)
    {
      CHECK(!planted.count(name));
    }
    offered_total += offer.size(), planted_total += planted.size();
  }
  CHECK((!Mpi::Root(comm) || rows_compared > 0));
  CHECK((!Mpi::Root(comm) || (offered_total >= 2 && planted_total >= 1)));
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 wiring A ROW OF THE CHECKED INDEX REFUSED AT THE READ: an "
    "entry file removed or changed after the index stops the store read by name "
    "(ruling WR-R75, MAJOR-1)",
    "[identificationv2][Serial]")
{
  const fs::path built =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6" / "store-built";
  const Library intact = ReadLibrary(built, StoreReadOptions{});
  REQUIRE(!intact.index.refusal);
  REQUIRE(intact.entries.size() == 3);
  CHECK(intact.refused.empty());
  CHECK(RowsRefusedAtRead(intact).empty());
  // A copy of the tree's built store: the one build of a 3D key loses its entry.json, the
  // section's entry.json gains a byte (its sha256 no longer the index's).
  const fs::path store = temp_dir / "store";
  fs::copy(built, store, fs::copy_options::recursive);
  const fs::path removed =
      store / "3d" / "1599c8964f6933528691b7d290515cb43b3ea97e386b94f0ac563e7fa95e6199" /
      "p6b-test-1" / "7cddf6691501a692" / "NONE" / "b0001" / "entry.json";
  REQUIRE(fs::remove(removed));
  const fs::path changed =
      store / "sections" /
      "8670efba800da5f527035148e25eeb897893108d10bdb7ee1486de00ca57647d" / "p6b-test-1" /
      "7cddf6691501a692" / "NONE" / "b0001" / "entry.json";
  std::ofstream(changed, std::ios::app) << " ";
  const Library read = ReadLibrary(store, StoreReadOptions{});
  REQUIRE(!read.index.refusal);
  REQUIRE(read.entries.size() == 3);
  std::vector<std::string> refused;
  for (const auto &entry : read.entries)
  {
    if (entry.refusal)
    {
      refused.push_back(entry.build.row.name + " " + entry.refusal->check);
    }
  }
  REQUIRE(refused.size() == 2);
  CHECK(std::any_of(refused.begin(), refused.end(), [](const std::string &r)
                    { return r.find(" JSON-SHA") != std::string::npos; }));
  const std::string stop = RowsRefusedAtRead(read);
  INFO(stop);
  CHECK(stop.rfind("2 rows of the checked index are refused at the read (the library is "
                   "not what its index says); the first: " +
                       refused.front(),
                   0) == 0);
}

TEST_CASE(
    "IdentificationV2 wiring THE SECTION-FRAME GUARD: a stored facing sheet placed by "
    "the candidate's s_z is the device's within t; a mirrored s_z, a sheet beyond t or "
    "none at the device stops by name (review A MINOR-6)",
    "[identificationv2][Serial]")
{
  // One section entry with a facing sheet at g = 3 um (R = 1.9 um: t = 0.038 um), one
  // without. The device's facing sheet lies across the vacuum: above the own sheet where
  // the member's substrate is below (side -1), below it where the substrate is above (+1).
  // The heights are exact binary fractions (a planted height carries no rounding).
  Library library;
  library.entries.resize(2);
  library.entries[0].build.row.name = "facing";
  library.entries[0].section.emplace();
  library.entries[0].section->R = 1.9, library.entries[0].section->facing = true;
  library.entries[0].section->g = 3.0;
  library.entries[1].build.row.name = "open";
  library.entries[1].section.emplace();
  library.entries[1].section->R = 1.9;
  REQUIRE(kMatchingToleranceR * 1.9 > 9.0 / 256.0);
  REQUIRE(kMatchingToleranceR * 1.9 < 5.0 / 128.0);
  const double none = std::numeric_limits<double>::quiet_NaN();
  const auto stop = [&](int side, double up, int mirror, std::size_t entry) -> std::string
  {
    HandedStations handed;
    LookupStation station;
    station.station = 7, station.substrate_side = side, station.problem.R = 1.9;
    handed.stations.problems.push_back(station);
    handed.facing_up_um.push_back(up);
    StationAnswers answers;
    answers.answers.resize(1);
    LookupCandidate c;
    c.entry = entry, c.placed.s_z = mirror * SectionStationSz(side);
    answers.answers[0].candidates.push_back(c);
    try
    {
      CheckSectionFrames(library, handed, answers);
    }
    catch (const std::logic_error &e)
    {
      return e.what();
    }
    return "";
  };
  for (const int side : {-1, 1})
  {
    const double across = -side * 3.0, out = -side;  // out: away from the substrate
    CAPTURE(side);
    // Served: the device's sheet at g, inside t on either side; no stored facing sheet.
    CHECK(stop(side, across, 1, 0).empty());
    CHECK(stop(side, across + out * 9.0 / 256.0, 1, 0).empty());
    CHECK(stop(side, across - out * 9.0 / 256.0, 1, 0).empty());
    CHECK(stop(side, none, 1, 1).empty());
    CHECK(stop(side, across, -1, 1).empty());
    // Stopped: the frame mirrored (the facing sheet placed in the substrate); the device's
    // sheet beyond t on either side; no device sheet under a facing stored section.
    CHECK(stop(side, across, -1, 0).rfind("SECTION-FRAME: the stored section facing ", 0) ==
          0);
    CHECK(!stop(side, across + out * 5.0 / 128.0, 1, 0).empty());
    CHECK(!stop(side, across - out * 5.0 / 128.0, 1, 0).empty());
    CHECK(!stop(side, none, 1, 0).empty());
  }
  // The columns: one facing height a handed station, no more answers than stations.
  HandedStations two;
  two.stations.problems.resize(2);
  two.facing_up_um.resize(1);
  CHECK_THROWS_AS(CheckSectionFrames(library, two, StationAnswers{}), std::logic_error);
  two.facing_up_um.resize(2);
  StationAnswers three;
  three.answers.resize(3);
  CHECK_THROWS_AS(CheckSectionFrames(library, two, three), std::logic_error);
  three.answers.resize(2);
  CHECK_NOTHROW(CheckSectionFrames(library, two, three));
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 wiring THE STORE READ'S CHECKED ENTRIES: every read entry's sha256 "
    "and box parent, the files of the hand-over's runs' builds alone; a box build's rows "
    "and files from them",
    "[identificationv2][Serial]")
{
  // The product library read as the wiring reads it (JSON-only): REP with its box build
  // BOX (3D), SEC with its OBLIQUE box build SBOX. A hand-made hand-over: one run whose
  // candidates are SBOX and REP, one whose candidate is REP (a build named by two runs
  // keeps its bytes once). The spread's files: every entry's but SBOX's (a block it left
  // out: read by the root from a copy of the store without REP's entry.json). Every entry
  // is checked by its row's sha256 with the parent its entry.json names; SBOX and REP alone
  // keep files, the bytes on the disk. Then a process's rows of SBOX hold SEC's (R11 runs
  // on them) and its files; BOX asked with files stops by name.
  const fs::path store =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store-product";
  StoreReadOptions options;
  options.json_only = true;
  const Library library = ReadLibrary(store, options);
  std::vector<std::string> builds;
  std::map<std::string, std::string> parent;  // the box builds' parents, by family
  for (const auto &entry : library.entries)
  {
    REQUIRE(!entry.build.refusal);  // the store read's checks (its 3D stand-in problems are
                                    // refused by the lookup's inner form alone)
    builds.push_back(entry.build.row.name);
    const auto &box = entry.build.entry.at("box_of");
    if (box.is_object())
    {
      parent[entry.build.row.family] = box.at("parent").get<std::string>();
    }
  }
  REQUIRE(builds.size() == 4);
  REQUIRE(parent.size() == 2);  // BOX (3D) and SBOX (SECTION)
  const auto at = [&](const std::string &family, bool box)
  {
    for (std::size_t i = 0; i < builds.size(); i++)
    {
      const auto &e = library.entries[i].build;
      if (e.row.family == family && e.entry.at("box_of").is_object() == box)
      {
        return i;
      }
    }
    return builds.size();
  };
  const std::size_t rep = at("3D", false), box = at("3D", true), sbox = at("SECTION", true);
  REQUIRE((rep < 4 && box < 4 && sbox < 4));
  HandOver h;
  h.runs.resize(2);
  h.runs[0].answer.candidates.resize(2);
  h.runs[0].answer.candidates[0].entry = sbox, h.runs[0].answer.candidates[1].entry = rep;
  h.runs[1].answer.candidates.resize(1);
  h.runs[1].answer.candidates[0].entry = rep;
  const fs::path copy = temp_dir / "store";
  fs::copy(store, copy, fs::copy_options::recursive);
  REQUIRE(fs::remove(copy / builds[rep] / "entry.json"));
  std::map<std::string, EntryFiles> files;
  for (const auto &name : builds)
  {
    if (name != builds[sbox])
    {
      files.emplace(name, ReadEntryFiles(store, name));
    }
  }
  const auto checked = WiredCheckedEntries(library, h, builds, copy, files);
  CHECK(files.count(builds[rep]) == 0);  // taken out of the store read's map
  CHECK(files.size() == builds.size() - 2);
  REQUIRE(checked.size() == builds.size());
  for (std::size_t i = 0; i < builds.size(); i++)
  {
    CAPTURE(builds[i]);
    const auto &c = checked.at(builds[i]);
    const auto &row = library.entries[i].build.row;
    CHECK(c.sha256 == row.entry_json_sha256);
    CHECK(c.parent == ((i == box || i == sbox) ? parent.at(row.family) : ""));
    const bool kept = (i == sbox || i == rep);
    REQUIRE(c.files.has_value() == kept);
    CHECK((!kept || (c.files->json == ReadEntryFiles(store, builds[i]).json &&
                     c.files->npz && !c.files->npz_unknown)));
  }
  const auto index = ReadStoreIndex(store, options);
  std::map<std::string, EntryFiles> sent;
  const auto rows = IndexRowsOfNames(index, checked, {builds[sbox]}, MPI_COMM_SELF, &sent);
  std::set<std::string> names;
  for (const auto &r : rows.rows)
  {
    names.insert(r.name);
  }
  CHECK(names == std::set<std::string>{builds[sbox], parent.at("SECTION")});
  REQUIRE(sent.size() == 1);
  CHECK(sent.at(builds[sbox]).json == checked.at(builds[sbox]).files->json);
  std::map<std::string, EntryFiles> none;
  CHECK_THROWS_AS(IndexRowsOfNames(index, checked, {builds[box]}, MPI_COMM_SELF, &none),
                  std::runtime_error);
}
