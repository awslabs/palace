// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P6, lane P6a, commit a1: THE STATION'S PROBLEM (rulings P6-R76
// Q1, P6-R83). The product's twin of the sections builder's fold (StationSmpOf) on the
// shared planted station list test/data/identificationv2/stationsmp/ (written by
// test/identificationv2/stations/record_station_smps.py with main's sections2d stations.py
// and smp.py; the builders' suite reads it too): per station the fold's word, the cell's
// weight and the SMP's bytes, exactly. And, lane-side behind an environment variable, a
// chip's station files against the Python twin's words and digests.

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
// The lookup's headers before the device stage's: the station list's function NarrowWidths
// would hide the section problem's struct of that name (one namespace).
#include "models/identificationv2.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2lookup.hpp"
#include "models/identificationv2problems.hpp"
#include "models/identificationv2wiring.hpp"

#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/identificationv2stationsmp.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

std::string FileBytes(const fs::path &p)
{
  std::ifstream in(p, std::ios::binary);
  REQUIRE(in.good());
  std::ostringstream s;
  s << in.rdbuf();
  return s.str();
}

// One field '<name>.npy' of dir as a vector of T (its item size checked: T a scalar, or an
// array of the field's trailing length).
template <typename T>
std::vector<T> Field(const fs::path &dir, const std::string &name)
{
  const npy::NpyArray a = npy::ParseNpy(FileBytes(dir / (name + ".npy")));
  REQUIRE(!a.fortran_order);
  const std::size_t tail = a.shape.size() > 1 ? a.shape[1] : 1;
  REQUIRE(static_cast<std::size_t>(std::stoi(a.descr.substr(2))) * tail == sizeof(T));
  REQUIRE(a.data.size() % sizeof(T) == 0);
  std::vector<T> out(a.data.size() / sizeof(T));
  if (!out.empty())
  {
    std::memcpy(out.data(), a.data.data(), a.data.size());
  }
  return out;
}

// The station file's fields the twin reads, the claims' flags and the stations' sides.
struct SmpFixtureFiles
{
  StationList stations;
  SubStretches subs;
  std::vector<std::uint8_t> claim_flags;
  std::vector<std::int8_t> sides;
};
SmpFixtureFiles ReadStationFiles(const fs::path &dir)
{
  SmpFixtureFiles f;
  StationList &S = f.stations;
  const auto L = [](const char *name) { return std::string("StationList.") + name; };
  S.claim = Field<std::int32_t>(dir, L("claim"));
  S.s_lo = Field<double>(dir, L("s_lo"));
  S.s_hi = Field<double>(dir, L("s_hi"));
  S.sub_stretch = Field<std::int32_t>(dir, L("sub_stretch"));
  S.kap = Field<double>(dir, L("kap"));
  S.kR = Field<double>(dir, L("kR"));
  S.m_off = Field<std::int64_t>(dir, L("m_off"));
  S.m_sheet = Field<std::uint8_t>(dir, L("m_sheet"));
  S.m_x_lo = Field<double>(dir, L("m_x_lo"));
  S.m_x_hi = Field<double>(dir, L("m_x_hi"));
  S.m_conductor = Field<std::int32_t>(dir, L("m_conductor"));
  S.m_relation = Field<std::uint8_t>(dir, L("m_relation"));
  S.h_facing = Field<double>(dir, L("h_facing"));
  S.w_off = Field<std::int64_t>(dir, L("w_off"));
  S.w_seg = Field<std::array<double, 4>>(dir, L("w_seg"));
  S.w_side = Field<std::int8_t>(dir, L("w_side"));
  S.flags = Field<std::uint8_t>(dir, L("flags"));
  S.u = Field<std::array<double, 3>>(dir, L("u"));
  S.n_m = Field<std::array<double, 3>>(dir, L("n_m"));
  S.n_z = Field<std::array<double, 3>>(dir, L("n_z"));
  f.subs.r_off = Field<std::int64_t>(dir, "SubStretches.r_off");
  f.subs.rate = Field<double>(dir, "SubStretches.rate");
  f.claim_flags = Field<std::uint8_t>(dir, "ClaimSet.flags");
  f.sides = Field<std::int8_t>(dir, "StationRecord.substrate_side");
  return f;
}

StationSmpInputs InputsOf(const SmpFixtureFiles &f, const nlohmann::json &doc)
{
  StationSmpInputs in;
  in.stations = &f.stations;
  in.subs = &f.subs;
  in.claim_flags = f.claim_flags;
  in.length_scale = doc.at("length_scale").get<double>();
  in.unit_m = doc.at("unit_m").get<double>();
  in.R_header = doc.at("R_header").get<double>();
  in.process = doc.at("process");
  return in;
}

}  // namespace

TEST_CASE("IdentificationV2 station SMP: THE SHARED STATION FIXTURE, every station's word, "
          "weight and bytes as the sections builder's fold makes them (P6-R76 Q1, P6-R83)",
          "[identificationv2][Serial]")
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp";
  const nlohmann::json doc = nlohmann::json::parse(FileBytes(dir / "expected.json"));
  REQUIRE(doc.at("schema") == "p6a-station-smp-fixture-1");
  const SmpFixtureFiles f = ReadStationFiles(dir);
  const StationSmpInputs in = InputsOf(f, doc);
  const auto &rows = doc.at("stations");
  REQUIRE(rows.size() == f.stations.claim.size());
  REQUIRE(rows.size() == 91);  // 77 + the 14 thresholds of P6-R89 F2 and F-b (names T-...)
  std::map<std::string, int> words;
  for (std::size_t k = 0; k < rows.size(); k++)
  {
    const auto &e = rows[k];
    INFO(e.at("name").get<std::string>());
    const StationSmp got = StationSmpOf(in, k, f.sides[k]);
    CHECK(got.cause == e.at("cause").get<std::string>());
    CHECK(got.weight_pm == e.at("weight_pm").get<std::int64_t>());
    CHECK(got.bytes == e.at("bytes").get<std::string>());
    CHECK(got.effective_side == e.at("effective_side").get<int>());  // P6-R87
    if (got.cause.empty())
    {
      CHECK(Sha256Hex(got.bytes) == e.at("sha256").get<std::string>());
      CHECK(got.problem.R == got.smp.at("R").get<double>());  // S0's problem of those bytes
    }
    words[got.cause]++;
  }
  CHECK(words.size() == 21);  // the 17 words planted, FRAME-NZ (P6-R87), REFUSED:s_lo and
                              // REFUSED:s_hi (a cell end not finite, m2) and the members
  CHECK(words[""] == 21);     // 8 forms, each walked both ways, and 5 thresholds' members
  CHECK(words["FRAME-NZ"] == 3);
  // REFUSED:s_lo: also a cell end not finite with kap = kR = NaN (the narrow check's F-b:
  // _skip's order, the cell before NOT-SECTION).
  CHECK((words["REFUSED:s_lo"] == 3 && words["REFUSED:s_hi"] == 1));
}

TEST_CASE(
    "IdentificationV2 station SMP: the quantum's rounding, the process's keys and the "
    "inputs' errors (smp.qz, smp.canonical)",
    "[identificationv2][Serial]")
{
  // qz: half to even at an exact tie of the quantum, the stable decimal form, no -0.
  // (values as main's smp.qz gives them: 2.5e-6 / 1e-6 is 2.5000000000000004, no tie)
  CHECK(SmpQz(2.5e-6) == 3e-6);
  CHECK(SmpQz(3.5e-6) == 4e-6);  // 3.5 exactly: to even
  CHECK(SmpQz(5e-7) == 0.0);     // 0.5 exactly: to even
  CHECK(SmpQz(-1e-7) == 0.0);
  CHECK(!std::signbit(SmpQz(-1e-7)));
  CHECK(SmpQz(5.7) == 5.7);
  CHECK(SmpQz(3.0 * 1.9) == 5.7);
  CHECK_THROWS_AS(SmpQz(std::nan("")), std::invalid_argument);
  nlohmann::json p = {
      {"R", 1.9},
      {"profile",
       {{"t", 0.1}, {"oe", 0.05}, {"angle_deg", 90.0}, {"r_top", 0.0}, {"r_bot", 0.0}}},
      {"layers", {{"SA", {0.002, 4.0}}, {"MS", {0.002, 11.45}}, {"MA", {0.002, 10.0}}}},
      {"eps_sub", 11.45}};
  CHECK_NOTHROW(CheckSmpProcess(p));
  for (const char *key : {"R", "eps_sub"})
  {
    nlohmann::json q = p;
    q.erase(key);
    CHECK_THROWS_AS(CheckSmpProcess(q), std::invalid_argument);
  }
  nlohmann::json q = p;
  q["profile"].erase("oe");
  CHECK_THROWS_AS(CheckSmpProcess(q), std::invalid_argument);
  q = p;
  q["a"] = 6.0;  // a key the run's process does not hold
  CHECK_THROWS_AS(CheckSmpProcess(q), std::invalid_argument);
  // Units other than micrometres, and no lists: input errors.
  StationSmpInputs in;
  in.process = p;
  CHECK_THROWS_AS(StationSmpOf(in, 0, -1), std::invalid_argument);
}

TEST_CASE("IdentificationV2 station SMP: a chip's station files against the Python twin, "
          "lane-side (P6-R83 (3))",
          "[identificationv2][Serial]")
{
  // The lane's check of a chip: PALACE_IDV2_P6A_STATIONS holds the device stage's station
  // files (StationList.*.npy, SubStretches.*.npy as the product writes them),
  // ClaimSet.flags, the stations' sides (StationRecord.substrate_side), inputs.json
  // (R_header, length_scale, unit_m, process; its 'words' the fold's words by code) and the
  // Python twin's per station word code (python.cause.npy, uint8) and SMP sha256
  // (python.sha.npy, uint8 x 32); the counts and the first differing stations go to
  // PALACE_IDV2_P6A_STATIONS_OUT.
  const char *dir = std::getenv("PALACE_IDV2_P6A_STATIONS");
  const char *out = std::getenv("PALACE_IDV2_P6A_STATIONS_OUT");
  if (!dir || !out)
  {
    SKIP("Set PALACE_IDV2_P6A_STATIONS (a chip's station files with the Python twin's "
         "answers) and PALACE_IDV2_P6A_STATIONS_OUT (the summary's file) to run it");
  }
  const nlohmann::json doc =
      nlohmann::json::parse(FileBytes(fs::path(dir) / "inputs.json"));
  const SmpFixtureFiles f = ReadStationFiles(dir);
  const StationSmpInputs in = InputsOf(f, doc);
  const auto words = doc.at("words").get<std::vector<std::string>>();
  const auto cause = Field<std::uint8_t>(dir, "python.cause");
  const auto sha = Field<std::array<std::uint8_t, 32>>(dir, "python.sha");
  REQUIRE(cause.size() == f.stations.claim.size());
  REQUIRE(sha.size() == cause.size());
  std::map<std::string, std::int64_t> counts;
  std::int64_t differ = 0;
  nlohmann::json first = nlohmann::json::array();
  for (std::size_t k = 0; k < cause.size(); k++)
  {
    const StationSmp got = StationSmpOf(in, k, f.sides[k]);
    std::string hex;
    for (const auto b : sha[k])
    {
      static const char *digits = "0123456789abcdef";
      hex += digits[b >> 4];
      hex += digits[b & 15];
    }
    const bool same = got.cause == words.at(cause[k]) &&
                      (!got.cause.empty() || Sha256Hex(got.bytes) == hex);
    counts[got.cause.empty() ? "MEMBER" : got.cause]++;
    if (!same)
    {
      differ++;
      if (first.size() < 20)
      {
        first.push_back(
            {{"station", k}, {"cpp", got.cause}, {"python", words.at(cause[k])}});
      }
    }
  }
  std::ofstream(out) << nlohmann::json{{"stations", cause.size()},
                                       {"differing", differ},
                                       {"counts", counts},
                                       {"first", first}}
                            .dump(1)
                     << "\n";
  CHECK(differ == 0);
}

TEST_CASE(
    "IdentificationV2 station SMP: a curvature beyond the reader's domain is counted, a "
    "station's rows beyond their lists are an input error (m3, m4 of the a1 review)",
    "[identificationv2][Serial]")
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp";
  const nlohmann::json doc = nlohmann::json::parse(FileBytes(dir / "expected.json"));
  const auto &rows = doc.at("stations");
  const auto at = [&rows](const char *name)
  {
    for (std::size_t k = 0; k < rows.size(); k++)
    {
      if (rows[k].at("name") == name)
      {
        return k;
      }
    }
    throw std::out_of_range(name);
  };
  const std::size_t plain = at("member-plain"), wall = at("member-wall");
  SmpFixtureFiles f = ReadStationFiles(dir);
  f.stations.kap[plain] = 0x1p101;  // a member's SMP would hold a kappa S0's reader refuses
  CHECK(StationSmpOf(InputsOf(f, doc), plain, f.sides[plain]).cause == "REFUSED:content");
  f = ReadStationFiles(dir);
  f.stations.m_off[plain + 1] = static_cast<std::int64_t>(f.stations.m_sheet.size()) + 1;
  CHECK_THROWS_AS(StationSmpOf(InputsOf(f, doc), plain, f.sides[plain]),
                  std::invalid_argument);
  f = ReadStationFiles(dir);
  f.stations.w_off[wall] = -1;
  CHECK_THROWS_AS(StationSmpOf(InputsOf(f, doc), wall, f.sides[wall]),
                  std::invalid_argument);
  f = ReadStationFiles(dir);
  f.subs.r_off[static_cast<std::size_t>(f.stations.sub_stretch[wall])] = -8;
  CHECK_THROWS_AS(StationSmpOf(InputsOf(f, doc), wall, f.sides[wall]),
                  std::invalid_argument);
  f = ReadStationFiles(dir);
  f.stations.s_hi.resize(wall);
  CHECK_THROWS_AS(StationSmpOf(InputsOf(f, doc), wall, f.sides[wall]),
                  std::invalid_argument);
  f = ReadStationFiles(dir);
  CHECK(StationSmpOf(InputsOf(f, doc), wall, f.sides[wall]).cause.empty());
}

namespace
{

// The fixture as the wiring reads it (a4 (2)): each station on a chain and a layer of its
// own whose whole-sheet side is the fixture's side (the station record's side by layer),
// layer k at z = k / 2 um; claim kind 0, stretch 100 + k; the cells in um (k = 1).
struct WiringFixture
{
  DeviceStageResult device;
  SplitStageInput split;
  SplitStageResult split_result;  // no owner row of a home unless a case plants one
  PreflightStageResult preflight;
  LibraryProcess process;
  StationFacts facts;
};
void FillWiringFixture(WiringFixture &w, const SmpFixtureFiles &f,
                       const nlohmann::json &doc)
{
  const std::size_t n = f.stations.claim.size();
  w.device.stations.stations = f.stations;
  w.device.stations.subs = f.subs;
  w.device.claims.flags = f.claim_flags;
  StationList &S = w.device.stations.stations;
  S.s = Field<double>(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp",
                      "StationList.s");
  S.claim_kind.assign(n, kClaimKindT1);
  S.stretch.resize(n), S.chain.resize(n);
  w.split.chains.resize(n), w.split.layer_z.resize(n), w.preflight.layer_side.resize(n);
  for (std::size_t k = 0; k < n; k++)
  {
    S.stretch[k] = static_cast<std::int32_t>(100 + k), S.chain[k] = static_cast<int>(k);
    w.split.chains[k].layer = static_cast<std::int32_t>(k);
    w.split.layer_z[k] = 0.5 * static_cast<double>(k);
    w.preflight.layer_side[k].side = f.sides[k];
  }
  w.split.to_um = 1.0, w.split.params.R = 1.9;
  w.process = {
      1.9,
      1.9,
      std::array<double, 5>{0.1, 0.05, 90.0, 0.0, 0.0},
      "um",
      std::array<std::array<double, 2>, 3>{{{0.002, 4.0}, {0.002, 11.45}, {0.002, 10.0}}},
      11.45};
  w.facts = {doc.at("R_header").get<double>(), doc.at("length_scale").get<double>(),
             doc.at("unit_m").get<double>()};
}

}  // namespace

TEST_CASE("IdentificationV2 wiring THE STATIONS HANDED on the shared station fixture: the "
          "twin's members in row order with their problems, every other row RAW by its "
          "word, the ledger, NO-PROCESS and MESH-UNIT (P6-R103 G5, G6; P6-R113 Q-U)",
          "[identificationv2][Serial]")
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp";
  const nlohmann::json doc = nlohmann::json::parse(FileBytes(dir / "expected.json"));
  const SmpFixtureFiles f = ReadStationFiles(dir);
  WiringFixture w;
  FillWiringFixture(w, f, doc);
  REQUIRE(StationProcessOf(w.process).dump() == doc.at("process").dump());
  const HandedStations h = StationsHandedOf(w.device, w.split, w.split_result, w.preflight,
                                            w.process, w.facts, {});
  CHECK_NOTHROW(CheckStationLedger(h));
  CHECK(h.limit.empty());
  const auto &rows = doc.at("stations");
  std::map<std::string, std::int64_t> words;
  std::size_t i = 0, open_face = 0;
  for (std::size_t k = 0; k < rows.size(); k++)
  {
    const std::string cause = rows[k].at("cause").get<std::string>();
    if (!cause.empty())
    {
      words[cause]++;
      open_face += (cause == "STATION-CHECK" &&
                    (f.claim_flags.at(f.stations.claim[k]) & kClaimOpenFace))
                       ? 1
                       : 0;
      continue;
    }
    REQUIRE(i < h.stations.problems.size());
    const LookupStation &st = h.stations.problems[i];
    CHECK(st.station == static_cast<std::int64_t>(k));
    const StationSmp twin = StationSmpOf(InputsOf(f, doc), k, f.sides[k]);
    CHECK(BucketKey2D(st.problem) == BucketKey2D(twin.problem));
    CHECK(st.problem.x0 == twin.problem.x0);
    CHECK(st.problem.x1 == twin.problem.x1);
    CHECK(st.length_pm == rows[k].at("weight_pm").get<std::int64_t>());
    CHECK(st.substrate_side == f.sides[k]);
    CHECK(st.sheet == fmt::format("layer {:d} z {:.17g} um", k, 0.5 * k));
    CHECK(st.smp.is_null());
    CHECK(h.stations.s_lo[i] == f.stations.s_lo[k]);
    CHECK(h.stations.stretch[i] == static_cast<std::int32_t>(100 + k));
    i++;
  }
  CHECK(i == h.stations.problems.size());
  CHECK(i == 21);
  CHECK(h.rows == static_cast<std::int64_t>(rows.size()));
  CHECK(h.open_face == static_cast<std::int64_t>(open_face));
  REQUIRE(h.not_handed.size() == words.size());
  for (const auto &[word, count] : words)
  {
    CHECK(h.not_handed.at(word).first == count);
    CHECK(std::isfinite(h.not_handed.at(word).second));
  }
  // Every row NOT HANDED by the run's one limit, counted with its cells' length in R (a
  // cell whose ends are not finite counts 0 R: its word says why).
  double length_R = 0.0;
  for (std::size_t k = 0; k < rows.size(); k++)
  {
    const double cell = f.stations.s_hi[k] - f.stations.s_lo[k];
    length_R += std::isfinite(cell) ? cell / 1.9 : 0.0;
  }
  LibraryProcess no_substrate = w.process;
  no_substrate.substrate_permittivity.reset();
  StationFacts mm = w.facts;
  mm.unit_m = 1.0e-3;
  for (const auto &[process, facts, word] :
       {std::tuple{no_substrate, w.facts, std::string(kNoProcessWord)},
        std::tuple{w.process, mm, std::string(kMeshUnitWord)},
        std::tuple{no_substrate, mm, std::string(kMeshUnitWord)}})
  {
    const HandedStations none = StationsHandedOf(w.device, w.split, w.split_result,
                                                 w.preflight, process, facts, {});
    CHECK_NOTHROW(CheckStationLedger(none));
    CHECK(none.stations.problems.empty());
    REQUIRE(none.not_handed.size() == 1);
    CHECK(none.not_handed.at(word).first == static_cast<std::int64_t>(rows.size()));
    CHECK(std::abs(none.not_handed.at(word).second - length_R) <= 1e-12 * length_R);
    CHECK(none.limit.find("NO STATION IS LOOKED UP (" + word + ")") != std::string::npos);
  }
  // THE LEDGER refuses what does not add up or is out of order.
  HandedStations more = h;
  more.rows++;
  CHECK_THROWS_AS(CheckStationLedger(more), std::logic_error);
  HandedStations swapped = h;
  std::swap(swapped.stations.problems[0], swapped.stations.problems[1]);
  CHECK_THROWS_AS(CheckStationLedger(swapped), std::logic_error);
  HandedStations ragged = h;
  ragged.stations.s_hi.pop_back();
  CHECK_THROWS_AS(CheckStationLedger(ragged), std::logic_error);
}

TEST_CASE("IdentificationV2 wiring A CELL LEFT OUT SPLITS ITS RUN: a WEIGHT-0 cell between "
          "two members of one stretch gives two runs, the members alone abutting one "
          "(P6-R103 G5)",
          "[identificationv2][Serial]")
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp";
  const nlohmann::json doc = nlohmann::json::parse(FileBytes(dir / "expected.json"));
  const SmpFixtureFiles f = ReadStationFiles(dir);
  // Rows 0 and 3 (members) and 10 (WEIGHT-0) on stretch 7: [0.999, 1.001), then the
  // WEIGHT-0 cell of 0.1 pm, then [1.0010001, 1.0030001); the control: row 10 elsewhere and
  // row 3 at [1.001, 1.003).
  const std::size_t a = 0, b = 3, z = 10;
  REQUIRE(doc.at("stations")[z].at("cause") == "WEIGHT-0");
  const auto runs_of_7 = [&](bool gap, double k)
  {
    WiringFixture w;
    FillWiringFixture(w, f, doc);
    w.facts.length_scale = k;  // MINOR-1 (c): the handed cells in mesh units x k
    StationList &S = w.device.stations.stations;
    S.stretch[a] = S.stretch[b] = 7;
    S.stretch[z] = gap ? 7 : 200;
    S.s_lo[z] = 1.001, S.s_hi[z] = 1.0010001;
    S.s_lo[b] = gap ? 1.0010001 : 1.001, S.s_hi[b] = gap ? 1.0030001 : 1.003;
    const HandedStations h = StationsHandedOf(w.device, w.split, w.split_result,
                                              w.preflight, w.process, w.facts, {});
    REQUIRE(h.not_handed.at("WEIGHT-0").first == 3);  // row z is WEIGHT-0 still
    for (std::size_t i = 0; i < h.stations.problems.size(); i++)
    {
      const auto row = static_cast<std::size_t>(h.stations.problems[i].station);
      CHECK(
          (h.stations.s_lo[i] == S.s_lo[row] * k && h.stations.s_hi[i] == S.s_hi[row] * k));
    }
    Library empty;
    LibraryLookup lookup(empty, {}, [](const LibraryEntry &) { return SheetContacts{}; });
    OwnerSpans spans;
    spans.span_off = {0}, spans.stretch_off = {0};
    const PlaneMetalFunction metal = [](std::int64_t, int, const std::array<double, 2> &)
    { return PlaneMetal{}; };
    const HandOver ho =
        LookupRun(lookup, StoreRunKind::kElectrostatic, {}, spans, metal, h.stations, {});
    std::int64_t n = 0;
    for (const auto &run : ho.runs)
    {
      n += (run.claim_kind == kClaimKindT1 && run.stretch == 7) ? 1 : 0;
    }
    return n;
  };
  for (const double k : {1.0, 2.0})
  {
    INFO("length scale " << k);
    CHECK(runs_of_7(true, k) == 2);
    CHECK(runs_of_7(false, k) == 1);
  }
}

TEST_CASE(
    "IdentificationV2 wiring A HOME's OWNER ROW WITH A SIDE WORD: its T1 stations are "
    "not handed, counted by the word in the station ledger; OFF-PLANE before "
    "METAL-SIDE-UNDECIDED (P5-R41, ruling P6-R123)",
    "[identificationv2][Serial]")
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp";
  const nlohmann::json doc = nlohmann::json::parse(FileBytes(dir / "expected.json"));
  const SmpFixtureFiles f = ReadStationFiles(dir);
  WiringFixture w;
  FillWiringFixture(w, f, doc);
  const HandedStations base = StationsHandedOf(w.device, w.split, w.split_result,
                                               w.preflight, w.process, w.facts, {});
  REQUIRE(!base.stations.problems.empty());
  // The first handed station's home (its own stretch 100 + k) gets owner row 0.
  const std::int64_t k = base.stations.problems.front().station;
  const auto home = static_cast<std::size_t>(
      w.device.stations.stations.stretch.at(static_cast<std::size_t>(k)));
  w.split_result.owners.home_row.assign(home + 1, -1);
  w.split_result.owners.home_row[home] = 0;
  const auto both =
      static_cast<std::uint8_t>(split::kOwnerOffPlane | split::kOwnerMetalSideUndecided);
  for (const auto &[flags, word] :
       {std::pair{split::kOwnerMetalSideUndecided, "METAL-SIDE-UNDECIDED"},
        std::pair{split::kOwnerOffPlane, "OFF-PLANE"}, std::pair{both, "OFF-PLANE"}})
  {
    INFO("flags " << int(flags));
    w.split_result.owners.list.flags = {flags};
    const HandedStations h = StationsHandedOf(w.device, w.split, w.split_result,
                                              w.preflight, w.process, w.facts, {});
    CHECK_NOTHROW(CheckStationLedger(h));
    CHECK(h.stations.problems.size() + 1 == base.stations.problems.size());
    CHECK(h.stations.problems.front().station != k);
    CHECK(h.not_handed.at(word).first == 1);
    CHECK(h.not_handed.size() == base.not_handed.size() + 1);
  }
}

TEST_CASE("IdentificationV2 wiring A 3D STRETCH HELD BY A ROW WITH A SIDE WORD: its "
          "stations are not handed, counted by the word in the station ledger (MINORS 150)",
          "[identificationv2][Serial]")
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp";
  const nlohmann::json doc = nlohmann::json::parse(FileBytes(dir / "expected.json"));
  const SmpFixtureFiles f = ReadStationFiles(dir);
  WiringFixture w;
  FillWiringFixture(w, f, doc);
  // The fixture's handed stations are all T1: the first one is made a 3D stretch's station
  // (StationSmpOf does not read the claim kind), its stretch read as a ClaimSet id.
  const HandedStations t1 = StationsHandedOf(w.device, w.split, w.split_result, w.preflight,
                                             w.process, w.facts, {});
  REQUIRE(!t1.stations.problems.empty());
  const auto k0 = static_cast<std::size_t>(t1.stations.problems.front().station);
  w.device.stations.stations.claim_kind.at(k0) = kClaimKind3D;
  const HandedStations base = StationsHandedOf(w.device, w.split, w.split_result,
                                               w.preflight, w.process, w.facts, {});
  const auto &L = base.stations;
  REQUIRE(L.problems.size() == t1.stations.problems.size());
  const auto first3d = std::find(L.claim_kind.begin(), L.claim_kind.end(), kClaimKind3D);
  REQUIRE(first3d != L.claim_kind.end());
  const std::int32_t stretch = L.stretch.at(
      static_cast<std::size_t>(first3d - L.claim_kind.begin()));  // a ClaimSet id
  std::size_t on_stretch = 0, t1_same_id = 0;
  for (std::size_t i = 0; i < L.problems.size(); i++)
  {
    on_stretch += (L.claim_kind[i] == kClaimKind3D && L.stretch[i] == stretch) ? 1 : 0;
    t1_same_id += (L.claim_kind[i] == kClaimKindT1 && L.stretch[i] == stretch) ? 1 : 0;
  }
  const std::map<std::int32_t, NotHanded> side = {
      {stretch, NotHanded::kMetalSideUndecided}};
  const HandedStations h = StationsHandedOf(w.device, w.split, w.split_result, w.preflight,
                                            w.process, w.facts, side);
  CHECK_NOTHROW(CheckStationLedger(h));
  // Every station of that 3D stretch RAW by the word; a T1 home of the same id untouched.
  CHECK(h.stations.problems.size() + on_stretch == L.problems.size());
  CHECK(h.not_handed.at("METAL-SIDE-UNDECIDED").first ==
        static_cast<std::int64_t>(on_stretch));
  std::size_t t1_kept = 0;
  for (std::size_t i = 0; i < h.stations.problems.size(); i++)
  {
    CHECK(!(h.stations.claim_kind[i] == kClaimKind3D && h.stations.stretch[i] == stretch));
    t1_kept +=
        (h.stations.claim_kind[i] == kClaimKindT1 && h.stations.stretch[i] == stretch);
  }
  CHECK(t1_kept == t1_same_id);
}
