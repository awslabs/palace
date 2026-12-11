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
#include <functional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2problems.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2stationsmp.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"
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

namespace
{

// A process of the cases' own numbers, and the planted list's own handed inputs (a chain
// and a layer a station, its record's side; T1 stations of homes 100 + k).
LibraryProcess PlantedProcess()
{
  return {2.0,
          2.0,
          std::array<double, 5>{0.2, 0.1, 90.0, 0.0, 0.0},
          "um",
          std::array<std::array<double, 2>, 3>{{{0.003, 5.0}, {0.003, 9.0}, {0.003, 8.0}}},
          9.5};
}

struct HandedInputs
{
  DeviceStageResult device;
  SplitStageInput split;
  SplitStageResult split_result;
  PreflightStageResult preflight;
  LibraryProcess process = PlantedProcess();
  StationFacts facts;
};

void FillHandedInputs(HandedInputs &w, const PlantedStations &f)
{
  const std::size_t n = f.stations.claim.size();
  w.device.stations.stations = f.stations;
  w.device.stations.subs = f.subs;
  w.device.claims.flags = f.claim_flags;
  StationList &S = w.device.stations.stations;
  S.s = S.s_lo;  // the loop's count: one station a row (StationSmpOf reads no s)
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
  w.split.to_um = 1.0, w.split.params.R = 2.0;
  w.facts = {f.doc.at("R_header").get<double>(), f.doc.at("length_scale").get<double>(),
             f.doc.at("unit_m").get<double>()};
}

bool SameSmp(const StationSmp &a, const StationSmp &b)
{
  return a.cause == b.cause && a.weight_pm == b.weight_pm &&
         a.effective_side == b.effective_side && SameProblem(a.problem, b.problem);
}

// Every member of two hand-overs of stations but their seconds, the numbers by their bits.
bool SameHanded(const HandedStations &a, const HandedStations &b)
{
  const auto &p = a.stations, &q = b.stations;
  bool same = SameBits(p.claim_kind, q.claim_kind) && SameBits(p.stretch, q.stretch) &&
              SameBits(p.claim, q.claim) && SameBits(p.s_lo, q.s_lo) &&
              SameBits(p.s_hi, q.s_hi) && p.problems.size() == q.problems.size() &&
              SameBits(a.chain, b.chain) && SameBits(a.effective_side, b.effective_side) &&
              SameBits(a.facing_up_um, b.facing_up_um) &&
              SameBits(a.length_scale, b.length_scale) && a.not_handed == b.not_handed &&
              a.rows == b.rows && a.open_face == b.open_face && a.limit == b.limit;
  for (std::size_t i = 0; same && i < p.problems.size(); i++)
  {
    const auto &s = p.problems[i], &t = q.problems[i];
    same = s.station == t.station && SameProblem(s.problem, t.problem) &&
           s.substrate_side == t.substrate_side && s.sheet == t.sheet &&
           s.length_pm == t.length_pm && s.smp == t.smp;
  }
  return same;
}

// The stations handed with the spread and without it: the same, or the same stop.
void CheckHandedAlike(const HandedInputs &w, const RootSpread &spread)
{
  const auto handed = [&](const RootSpread *s)
  {
    return StationsHandedOf(w.device, w.split, w.split_result, w.preflight, w.process,
                            w.facts, {}, s);
  };
  std::string stop;
  HandedStations alone;
  try
  {
    alone = handed(nullptr);
  }
  catch (const std::exception &e)
  {
    stop = e.what();
  }
  if (stop.empty())
  {
    CHECK(SameHanded(handed(&spread), alone));
  }
  else
  {
    std::string spread_stop;
    try
    {
      handed(&spread);
    }
    catch (const std::exception &e)
    {
      spread_stop = e.what();
    }
    CHECK(spread_stop == stop);
  }
}

}  // namespace

TEST_CASE("IdentificationV2 wiring stations: the SMPs made over the ranks are "
          "StationSmpOf's, at every round size",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    PlantedStations f = ReadPlantedStations();
    f.stations.s = f.stations.s_lo;
    const LibraryProcess process = PlantedProcess();
    StationSmpInputs in = InputsOf(f);
    in.process = StationProcessOf(process);
    REQUIRE(StationsSliceable(in));
    const std::size_t n = f.stations.s.size();
    const std::function<int(std::size_t)> side_at = [&f](std::size_t k)
    { return static_cast<int>(f.sides[k]); };
    std::vector<StationSmp> one_by_one;
    std::set<std::string> causes;
    for (std::size_t k = 0; k < n; k++)
    {
      one_by_one.push_back(StationSmpOf(in, k, side_at(k), false));
      causes.insert(one_by_one.back().cause);
    }
    CHECK(causes.count("") == 1);  // members among them
    CHECK(causes.size() >= 3);     // and rows refused by several words
    for (const std::size_t round_bytes :
         {std::size_t(1), std::size_t(2000), std::size_t(8000), kSpreadCallBytes})
    {
      INFO("round bytes " << round_bytes);
      std::size_t rounds = 0;
      for (std::size_t k0 = 0, k1 = 0; k0 < n; k0 = k1, rounds++)
      {
        const auto got =
            SpreadStationSmps(in, process, side_at, k0, spread, k1, round_bytes);
        REQUIRE(k1 > k0);
        REQUIRE(got.size() == k1 - k0);
        for (std::size_t k = k0; k < k1; k++)
        {
          CHECK(SameSmp(got[k - k0], one_by_one[k]));
        }
      }
      if (round_bytes == 1)
      {
        CHECK(rounds == n);  // a station a round
      }
      else if (round_bytes == kSpreadCallBytes)
      {
        CHECK(rounds == 1);
      }
      else
      {
        CHECK(rounds > 1);
      }
    }
    // A process the SMP refuses: every kernel fails, the round comes back empty (the loop
    // then raises the stop one by one, at its first station).
    LibraryProcess none = process;
    none.layers.reset();
    in.process = StationProcessOf(none);
    std::size_t k1 = 0;
    CHECK(SpreadStationSmps(in, none, side_at, 0, spread, k1).empty());
    CHECK_THROWS_AS(StationSmpOf(in, 0, side_at(0), false), std::invalid_argument);
    CHECK_THROWS_AS(spread.Run(SpreadKind::kStationSmps, {std::string("short")}),
                    SpreadFailure);
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 wiring stations: the stations handed with the spread are those "
          "handed without it, or the same stop",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const PlantedStations f = ReadPlantedStations();
    HandedInputs w;
    FillHandedInputs(w, f);
    CheckHandedAlike(w, spread);
    // A station's chain beyond the list: the loop's stop at that station.
    w.device.stations.stations.chain[40] = 100000;
    CheckHandedAlike(w, spread);
    w.device.stations.stations.chain[40] = 40;
    // A rate list cut short (the lists cannot be sliced): one by one, as before.
    w.device.stations.subs.rate.resize(w.device.stations.subs.rate.size() / 2);
    CheckHandedAlike(w, spread);
    w.device.stations.subs = f.subs;
    // No process (NO-PROCESS for every row), and a claim beyond the claims' flags.
    w.process.layers.reset();
    CheckHandedAlike(w, spread);
    w.process = PlantedProcess();
    w.device.stations.stations.claim[7] = 1 << 20;
    CheckHandedAlike(w, spread);
  }
  spread.Finish();
}
