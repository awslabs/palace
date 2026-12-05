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
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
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
struct StationFiles
{
  StationList stations;
  SubStretches subs;
  std::vector<std::uint8_t> claim_flags;
  std::vector<std::int8_t> sides;
};
StationFiles ReadStationFiles(const fs::path &dir)
{
  StationFiles f;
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

StationSmpInputs InputsOf(const StationFiles &f, const nlohmann::json &doc)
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
  const StationFiles f = ReadStationFiles(dir);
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
  const StationFiles f = ReadStationFiles(dir);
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
  StationFiles f = ReadStationFiles(dir);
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
