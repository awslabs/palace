// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the wiring's stations: a station's SMP made without its canonical text
// (StationSmpOf with bytes false) and with its process block checked once over a loop,
// against the SMP as it is made in full, on the planted station list
// test/data/identificationv2/stationsmp/ (91 hand-planted stations).

#include <array>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2problems.hpp"
#include "models/identificationv2stationsmp.hpp"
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

// One field '<name>.npy' of dir as a vector of T (its item size checked).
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

// The planted list's fields StationSmpOf reads, the claims' flags and the stations' sides.
struct PlantedStations
{
  StationList stations;
  SubStretches subs;
  std::vector<std::uint8_t> claim_flags;
  std::vector<std::int8_t> sides;
  nlohmann::json doc;
};

PlantedStations ReadPlantedStations()
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "stationsmp";
  PlantedStations f;
  f.doc = nlohmann::json::parse(FileBytes(dir / "expected.json"));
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

StationSmpInputs InputsOf(const PlantedStations &f)
{
  StationSmpInputs in;
  in.stations = &f.stations;
  in.subs = &f.subs;
  in.claim_flags = f.claim_flags;
  in.length_scale = f.doc.at("length_scale").get<double>();
  in.unit_m = f.doc.at("unit_m").get<double>();
  in.R_header = f.doc.at("R_header").get<double>();
  in.process = f.doc.at("process");
  return in;
}

template <typename T>
bool SameBits(const std::vector<T> &a, const std::vector<T> &b)
{
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

bool SameBits(double a, double b)
{
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

// Every member of two section problems, the numbers by their bits.
bool SameProblem(const SectionProblem &a, const SectionProblem &b)
{
  bool same = a.disc == b.disc && SameBits(a.R, b.R) && SameBits(a.a, b.a) &&
              a.facing == b.facing && SameBits(a.g, b.g) && a.own_group == b.own_group &&
              SameBits(a.kappa, b.kappa) && SameBits(a.wall_sheet, b.wall_sheet) &&
              SameBits(a.wall_x, b.wall_x) && SameBits(a.wall_depth, b.wall_depth) &&
              SameBits(a.wall_side, b.wall_side) && SameBits(a.image_x, b.image_x) &&
              SameBits(a.image_h, b.image_h) && SameBits(a.image_parity, b.image_parity);
  for (int s = 0; s < 2; s++)
  {
    same = same && SameBits(a.x0[s], b.x0[s]) && SameBits(a.x1[s], b.x1[s]) &&
           SameBits(a.kind[s], b.kind[s]) && SameBits(a.group[s], b.group[s]);
  }
  return same;
}

}  // namespace

TEST_CASE("IdentificationV2 wiring stations: an SMP made without its text is the full SMP "
          "but its text, station by station",
          "[identificationv2][Serial]")
{
  const PlantedStations f = ReadPlantedStations();
  const StationSmpInputs in = InputsOf(f);
  REQUIRE(f.stations.claim.size() == 91);
  bool checked = false;
  int members = 0;
  for (std::size_t k = 0; k < f.stations.claim.size(); k++)
  {
    INFO("station " << k);
    const StationSmp full = StationSmpOf(in, k, f.sides[k]);
    const StationSmp slim = StationSmpOf(in, k, f.sides[k], false, &checked);
    CHECK(checked);
    CHECK(slim.bytes.empty());
    CHECK(full.bytes.empty() == !full.cause.empty());  // a member's text is made
    CHECK(slim.cause == full.cause);
    CHECK(slim.weight_pm == full.weight_pm);
    CHECK(slim.effective_side == full.effective_side);
    CHECK(slim.smp == full.smp);
    CHECK(SameProblem(slim.problem, full.problem));
    members += full.cause.empty() ? 1 : 0;
  }
  CHECK(members > 0);  // the comparison met members' problems, not only causes
}

TEST_CASE(
    "IdentificationV2 wiring stations: the process block is checked at the first call "
    "and its refusal is the full call's",
    "[identificationv2][Serial]")
{
  const PlantedStations f = ReadPlantedStations();
  StationSmpInputs in = InputsOf(f);
  in.process = nlohmann::json::object();  // refused: not R, profile, layers and eps_sub
  bool checked = false;
  CHECK_THROWS_AS(StationSmpOf(in, 0, f.sides[0]), std::invalid_argument);
  CHECK_THROWS_AS(StationSmpOf(in, 0, f.sides[0], false, &checked), std::invalid_argument);
  CHECK(!checked);  // a refused check marks nothing: the next station checks again
  CHECK_THROWS_AS(StationSmpOf(in, 1, f.sides[1], false, &checked), std::invalid_argument);
  // A flag set by a call that passed: the process (unchanged over a caller's loop) is not
  // checked again.
  in.process = f.doc.at("process");
  CHECK(StationSmpOf(in, 0, f.sides[0], false, &checked).weight_pm ==
        StationSmpOf(in, 0, f.sides[0]).weight_pm);
  CHECK(checked);
}
