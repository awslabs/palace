// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/surfaceparticipationtable.hpp"
#include "models/surfaceresponsecoverage.hpp"
#include "utils/communication.hpp"

namespace palace
{

using namespace identv2;

namespace
{

// One level of a measured adaptive ladder (lane idv2-census, its measurement N1 and the
// earlier Order-4 ladders; typed from the lane's table of the six ladders): the iteration,
// the unknowns, and per Type (SA, MS) the corrected value, its signed error to thick in %,
// its walls' m90_wall (h / R) and the working definition's reading as measured (-1: no
// anchor; 0: MOVING; 1: SETTLED).
struct MeasuredLevel
{
  int iteration;
  double unknowns;
  double sa, sa_error, sa_m90;
  int sa_settled;
  double ms, ms_error, ms_m90;
  int ms_settled;
};
// A ladder and the first iteration where each Type read SETTLED, as measured.
struct MeasuredLadder
{
  const char *name;
  int sa_first_settled, ms_first_settled;
  std::vector<MeasuredLevel> levels;
};

const std::vector<MeasuredLadder> &MeasuredLadders()
{
  // clang-format off
  static const std::vector<MeasuredLadder> ladders = {
    {"window 1, Order 2", 5, 5, {
      {1, 23669, 0.000126512549, -6.470, 28.007, -1, 0.000253204955, -9.777, 28.007, -1},
      {2, 25940, 0.000129449827, -4.298, 15.9649, -1, 0.000264467791, -5.764, 15.9649, -1},
      {3, 35527, 0.000131217808, -2.991, 12.1484, 0, 0.000270392971, -3.653, 12.1484, 0},
      {4, 73100, 0.000133087603, -1.609, 7.98247, 0, 0.000273709812, -2.471, 7.98247, 0},
      {5, 209023, 0.000134389318, -0.646, 3.99123, 1, 0.000277161255, -1.241, 3.99123, 1},
      {6, 708056, 0.000134901782, -0.267, 3.34344, 1, 0.0002784887, -0.768, 3.34344, 1},
      {7, 2525946, 0.000135155766, -0.080, 1.99562, 1, 0.000279102945, -0.549, 1.99562, 1},
      {8, 9174103, 0.000135325231, 0.046, 1.5246, 1, 0.000279538375, -0.394, 1.5246, 1},
    }},
    {"window 1, Order 3", 4, 4, {
      {1, 76109, 0.000131915233, -2.475, 28.007, -1, 0.000268410046, -4.360, 28.007, -1},
      {2, 83763, 0.000132793036, -1.826, 15.9649, -1, 0.000273274698, -2.626, 15.9649, -1},
      {3, 115030, 0.000133536296, -1.277, 12.5122, 0, 0.000275324688, -1.896, 12.5122, 0},
      {4, 235116, 0.000134194963, -0.790, 7.98247, 1, 0.000276705536, -1.404, 7.98247, 1},
      {5, 665753, 0.000134784131, -0.354, 4.21503, 1, 0.000277948087, -0.961, 4.21503, 1},
      {6, 2179327, 0.000135137193, -0.093, 3.99088, 1, 0.000278784452, -0.663, 3.99088, 1},
      {7, 7467854, 0.000135324564, 0.045, 1.99562, 1, 0.000279368036, -0.455, 1.99562, 1},
    }},
    {"window 1, Order 4", 4, 5, {
      {1, 176121, 0.000132948625, -1.711, 28.007, -1, 0.000271460944, -3.272, 28.007, -1},
      {4, 619703, 0.000135083834, -0.133, 7.98247, 1, 0.000277524846, -1.112, 7.98247, 0},
      {5, 1812065, 0.00013524124, -0.016, 4.21503, 1, 0.000278568857, -0.740, 4.21503, 1},
      {6, 6037045, 0.000135354902, 0.068, 3.99123, 1, 0.000279319262, -0.472, 3.99123, 1},
    }},
    {"window 2, Order 2", 6, 6, {
      {1, 37239, 0.000353837126, -6.272, 26.0962, -1, 0.000665012973, -10.481, 26.0962, -1},
      {2, 39461, 0.000359248992, -4.838, 23.3049, -1, 0.00068448296, -7.860, 23.3049, -1},
      {3, 47714, 0.000363727076, -3.652, 12.398, 0, 0.000702844583, -5.389, 13.5731, 0},
      {4, 76144, 0.000368819562, -2.303, 10.5552, 0, 0.000719703818, -3.119, 11.0081, 0},
      {5, 169424, 0.000373529245, -1.055, 6.78656, 0, 0.000729172845, -1.845, 6.78656, 0},
      {6, 481027, 0.000375526639, -0.526, 5.27762, 1, 0.000734945827, -1.067, 5.50406, 1},
      {7, 1551269, 0.000376516463, -0.264, 3.39328, 1, 0.000737407488, -0.736, 3.39328, 1},
    }},
    {"window 2, Order 3", 4, 5, {
      {1, 121448, 0.000366272286, -2.978, 26.0962, -1, 0.00069717814, -6.151, 26.0962, -1},
      {2, 128871, 0.000368433122, -2.405, 23.3049, -1, 0.000710468505, -4.362, 23.3049, -1},
      {3, 157385, 0.000371094211, -1.700, 20.7488, 0, 0.000721727896, -2.847, 20.7488, 0},
      {4, 250371, 0.000373244061, -1.131, 11.6524, 1, 0.000729855449, -1.753, 11.7938, 0},
      {5, 556450, 0.000375464781, -0.543, 8.31085, 1, 0.000734383771, -1.143, 8.31085, 1},
      {6, 1574148, 0.000376386242, -0.299, 6.19645, 1, 0.000737419142, -0.735, 6.19645, 1},
      {7, 5058019, 0.000376870053, -0.170, 3.4258, 1, 0.000738924859, -0.532, 3.4258, 1},
    }},
    {"window 2, Order 4", 5, 5, {
      {1, 283081, 0.000369822341, -2.037, 26.0962, -1, 0.000713733958, -3.923, 26.0962, -1},
      {4, 591379, 0.0003760827, -0.379, 12.4971, 0, 0.000733624436, -1.245, 12.8712, 0},
      {5, 1320071, 0.000376650995, -0.229, 10.3744, 1, 0.000737044629, -0.785, 10.3744, 1},
      {6, 3751403, 0.000377050919, -0.123, 6.19645, 1, 0.000738643965, -0.570, 6.19645, 1},
    }},
  };
  // clang-format on
  return ladders;
}

// A level of one value: both columns the same value (the ladders measured U / E_raw only),
// the same route and served set at every level.
ResolutionLevel LevelOf(int iteration, double unknowns, double p, double m90_wall,
                        const std::string &route = "route",
                        const std::string &served = "set")
{
  return {iteration, unknowns, {p, p}, m90_wall, route, served};
}

}  // namespace

TEST_CASE("IdentificationV2 resolution: THE MEASURED LADDERS: no value beyond 5 % of thick "
          "reads RESOLVED; the first RESOLVED levels as measured",
          "[identificationv2][Serial]")
{
  int values = 0, beyond = 0;
  for (const auto &ladder : MeasuredLadders())
  {
    for (const bool sa : {true, false})
    {
      std::vector<ResolutionLevel> history;
      int first_resolved = -1;
      for (const auto &level : ladder.levels)
      {
        const double p = sa ? level.sa : level.ms;
        const double error = sa ? level.sa_error : level.ms_error;
        const int measured = sa ? level.sa_settled : level.ms_settled;
        const auto now =
            LevelOf(level.iteration, level.unknowns, p, sa ? level.sa_m90 : level.ms_m90);
        const auto reading = ReadResolution(now, history, "Electrostatic", history.empty());
        INFO(ladder.name << (sa ? " SA" : " MS") << " iteration " << level.iteration);
        CHECK(reading.settled == (measured == 1));
        CHECK((reading.anchor >= 0) == (measured >= 0));
        CHECK(reading.resolution == (measured == 1 ? "RESOLVED-INTERIM" : "MARGINAL"));
        CHECK(reading.convergence == (measured == 1     ? "SETTLED-INTERIM"
                                      : measured == 0   ? "MOVING"
                                      : history.empty() ? "MOVING: FIRST-ITERATION"
                                                        : "MOVING: UNKNOWNS-GREW-<20%"));
        values++;
        if (std::abs(error) > 5.0)
        {
          beyond++;
          CHECK(reading.resolution == "MARGINAL");
        }
        if (reading.settled && first_resolved < 0)
        {
          first_resolved = level.iteration;
        }
        history.push_back(now);
      }
      INFO(ladder.name << (sa ? " SA" : " MS"));
      CHECK(first_resolved == (sa ? ladder.sa_first_settled : ladder.ms_first_settled));
    }
  }
  CHECK(values == 74);
  CHECK(beyond == 8);
}

TEST_CASE("IdentificationV2 resolution: THE ANCHOR RULE: the latest level with growth of "
          "at least G; below G none; a zero or a non-finite anchor",
          "[identificationv2][Serial]")
{
  // The latest level with N >= 1.2 N_j anchors (1500: g 0.44 % a doubling), not the
  // earliest (1000: g 10.2).
  const std::vector<ResolutionLevel> two = {LevelOf(1, 1000.0, 1.0, 4.0),
                                            LevelOf(2, 1500.0, 1.10, 3.0)};
  auto reading =
      ReadResolution(LevelOf(3, 2000.0, 1.102, 2.0), two, "Electrostatic", false);
  CHECK(reading.anchor == 1);
  CHECK(reading.settled);
  CHECK(reading.PrintedPerDoubling() < 0.5);
  // Growth of exactly G anchors; 1.19 x has no anchor.
  const std::vector<ResolutionLevel> one = {LevelOf(1, 1000.0, 1.0, 4.0)};
  reading = ReadResolution(LevelOf(2, 1200.0, 1.0, 3.0), one, "Electrostatic", false);
  CHECK(reading.anchor == 0);
  CHECK(reading.convergence == "SETTLED-INTERIM");
  reading = ReadResolution(LevelOf(2, 1190.0, 1.0, 3.0), one, "Electrostatic", false);
  CHECK(reading.anchor == -1);
  CHECK(reading.resolution == "MARGINAL");
  CHECK(reading.convergence == "MOVING: UNKNOWNS-GREW-<20%");
  CHECK(reading.information.empty());
  // A zero anchor, a non-finite anchor, a non-finite value.
  const double nan = std::numeric_limits<double>::quiet_NaN();
  reading = ReadResolution(LevelOf(2, 2000.0, 1.0, 3.0), {LevelOf(1, 1000.0, 0.0, 4.0)},
                           "Electrostatic", false);
  CHECK(reading.convergence == "MOVING: ZERO-ANCHOR-VALUE");
  reading = ReadResolution(LevelOf(2, 2000.0, 1.0, 3.0), {LevelOf(1, 1000.0, nan, 4.0)},
                           "Electrostatic", false);
  CHECK(reading.convergence == "MOVING: NO-VALUE");
  reading = ReadResolution(LevelOf(2, 2000.0, nan, 3.0), one, "Electrostatic", false);
  CHECK(reading.convergence == "MOVING: NO-VALUE");
  CHECK(reading.resolution == "MARGINAL");
}

TEST_CASE(
    "IdentificationV2 resolution: ONE LEVEL reads MARGINAL with the one-mesh sentence; "
    "the tag makes RESOLVED-INTERIM read CHECK by the unchanged summary rule",
    "[identificationv2][Serial]")
{
  const auto reading =
      ReadResolution(LevelOf(1, 1000.0, 1.0, 3.0), {}, "Electrostatic", true);
  CHECK(reading.resolution == "MARGINAL");
  CHECK(reading.convergence == "MOVING: FIRST-ITERATION");
  CHECK(reading.information == kResolutionOneMeshSentence);
  CHECK(std::isnan(reading.PrintedPerDoubling()));
  // A row with no row at the previous level of a run: no sentence.
  const auto unmatched =
      ReadResolution(LevelOf(2, 2000.0, 1.0, 3.0), {}, "Electrostatic", false);
  CHECK(unmatched.convergence == "MOVING: UNMATCHED");
  CHECK(unmatched.information.empty());
  // The summary word of an SA row with coverage OK and no flag (ParticipationSummary is
  // not changed): MARGINAL and RESOLVED-INTERIM read CHECK, NOT-EVALUATED (a boxed row)
  // DO-NOT-USE; an untagged RESOLVED would read OK.
  SurfaceParticipationRow row;
  row.type = "SA";
  row.coverage = std::string(CoverageStatusName(CoverageStatus::OK));
  row.p_corrected = 0.01;
  const auto bars = SettledTestBars();
  for (const auto &[resolution, summary] :
       {std::pair<std::string, const char *>{reading.resolution,
                                             kParticipationSummaryCheck},
        {"RESOLVED-INTERIM", kParticipationSummaryCheck},
        {"NOT-EVALUATED", kParticipationSummaryDoNotUse},
        {"RESOLVED", kParticipationSummaryOk}})
  {
    INFO(resolution);
    row.resolution = resolution;
    CHECK(ParticipationSummary(row, bars) == summary);
  }
  CHECK(bars.interim);
  CHECK(bars.WordSuffix("Electrostatic") == "-INTERIM");
  CHECK(bars.WordSuffix("Eigenmode") == "-INTERIM");
}

TEST_CASE("IdentificationV2 resolution: A SERVED SET OR A ROUTE THAT CHANGES breaks the "
          "anchor (OWNERS-CHANGED); the next level anchors after it",
          "[identificationv2][Serial]")
{
  std::vector<ResolutionLevel> history = {LevelOf(1, 1000.0, 1.0, 4.0),
                                          LevelOf(2, 2000.0, 1.001, 3.0)};
  // Level 3: the same value, another served set: no anchor across it.
  const auto served = LevelOf(3, 4000.0, 1.0015, 2.0, "route", "other set");
  auto reading = ReadResolution(served, history, "Electrostatic", false);
  CHECK_FALSE(reading.settled);
  CHECK(reading.resolution == "MARGINAL");
  CHECK(reading.convergence == "MOVING: OWNERS-CHANGED");
  CHECK(reading.information ==
        "OWNERS-CHANGED: the served owners changed between iterations 2 and 3");
  CHECK(std::isnan(reading.PrintedPerDoubling()));
  // The same with another route (its digest is read first).
  auto route = served;
  route.route_digest = "other route";
  reading = ReadResolution(route, history, "Electrostatic", false);
  CHECK(reading.information ==
        "OWNERS-CHANGED: the identification changed between iterations 2 and 3");
  // Level 4 anchors at level 3 (the same digests): read again.
  history.push_back(served);
  reading = ReadResolution(LevelOf(4, 8000.0, 1.0016, 1.5, "route", "other set"), history,
                           "Electrostatic", false);
  CHECK(reading.anchor == 2);
  CHECK(reading.settled);
  CHECK(reading.resolution == "RESOLVED-INTERIM");
  CHECK(reading.information.empty());
}

TEST_CASE("IdentificationV2 resolution: THE WALLS GUARD (F) and walls not read; BOTH "
          "columns must settle and the larger g is printed",
          "[identificationv2][Serial]")
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<ResolutionLevel> one = {LevelOf(1, 1000.0, 1.0, 4.0)};
  // m90_wall at exactly F m90_j reads; above it the walls were not refined.
  auto reading = ReadResolution(LevelOf(2, 2000.0, 1.0, 3.8), one, "Electrostatic", false);
  CHECK(reading.settled);
  reading = ReadResolution(LevelOf(2, 2000.0, 1.0, 3.81), one, "Electrostatic", false);
  CHECK_FALSE(reading.settled);
  CHECK(reading.convergence == "MOVING: CELL-NOT-REFINED");
  // Walls not read at the level or at its anchor: never settled, named apart.
  for (const double now : {nan, 3.0})
  {
    const std::vector<ResolutionLevel> anchor = {
        LevelOf(1, 1000.0, 1.0, std::isnan(now) ? 4.0 : nan)};
    reading = ReadResolution(LevelOf(2, 2000.0, 1.0, now), anchor, "Electrostatic", false);
    CHECK_FALSE(reading.settled);
    CHECK(reading.resolution == "MARGINAL");
    CHECK(reading.convergence == "MOVING: WALLS-NOT-READ");
  }
  // Both columns: U / E_cons settled, U / E_raw moving (2 % a doubling) -> MOVING; the
  // printed g is the larger; either column alone moving is enough.
  for (const std::size_t moving : {std::size_t{0}, std::size_t{1}})
  {
    auto now = LevelOf(2, 2000.0, 1.0, 3.0);
    now.p[moving] = 1.02;
    reading = ReadResolution(now, one, "Electrostatic", false);
    INFO("moving column " << moving);
    CHECK_FALSE(reading.settled);
    CHECK(reading.convergence == "MOVING");
    CHECK(reading.resolution == "MARGINAL");
    CHECK(std::abs(reading.PrintedPerDoubling() - 2.0) < 1.0e-9);
    CHECK(reading.per_doubling[1 - moving] == 0.0);
  }
  // A column not read names its reason before the other's plain MOVING.
  auto now = LevelOf(2, 2000.0, 1.02, 3.0);
  now.p[1] = nan;
  reading = ReadResolution(now, one, "Electrostatic", false);
  CHECK(reading.convergence == "MOVING: NO-VALUE");
  CHECK(std::isnan(reading.PrintedPerDoubling()));
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 resolution: a later level's call of UseRawTotalColumn keeps "
    "the table's column and its rows; a table with rows and without the column "
    "still stops (ruling CN-R10)",
    "[identificationv2][Serial]")
{
  SurfaceParticipationRow row;
  row.problem = "Electrostatic";
  row.type = "SA";
  row.interface = 1;
  row.p_raw = 0.01;
  const auto path = temp_dir / "levels.csv";
  SurfaceParticipationTable table(path.string(), "Electrostatic", 2,
                                  BuiltInParticipationVerdictBars());
  table.UseRawTotalColumn();  // level 1's construction
  table.AddRow(row);
  table.FinishLevel(1, 1000, true, MPI_COMM_WORLD);
  CHECK_NOTHROW(table.UseRawTotalColumn());  // level 2's construction
  table.AddRow(row);
  table.FinishLevel(2, 2000, true, MPI_COMM_WORLD);
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    std::ifstream in(path);
    std::string header, line;
    std::getline(in, header);
    std::map<int, int> rows;  // by iteration: the row and its Type total a level
    while (std::getline(in, line))
    {
      rows[std::stoi(line.substr(0, line.find(',')))]++;
    }
    CHECK(rows == std::map<int, int>{{1, 2}, {2, 2}});
    const std::string column = "p corrected over the raw total";
    const auto at = header.find(column);
    CHECK(at != std::string::npos);
    CHECK(header.find(column, at + 1) == std::string::npos);
  }
  SurfaceParticipationTable plain((temp_dir / "plain.csv").string(), "Electrostatic", 2,
                                  BuiltInParticipationVerdictBars());
  plain.AddRow(row);
  CHECK_THROWS(plain.UseRawTotalColumn());
}

}  // namespace palace
