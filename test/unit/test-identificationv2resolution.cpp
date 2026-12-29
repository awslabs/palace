// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2wiring.hpp"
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
// the same served set at every level (its digest; no record held).
ResolutionLevel LevelOf(int iteration, double unknowns, double p, double m90_wall,
                        const std::string &served = "set")
{
  return {iteration, unknowns, {p, p}, m90_wall, served};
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

TEST_CASE("IdentificationV2 resolution: THE WORD ON THE VERSION-4 ROUTE: a row whose "
          "resolution was read reads by the bars; a row whose resolution was not read "
          "reads DO-NOT-USE",
          "[identificationv2][Serial]")
{
  SurfaceParticipationRow row;
  row.type = "SA";
  row.coverage = std::string(CoverageStatusName(CoverageStatus::OK));
  row.p_corrected = 0.01;
  row.version4_route = true;
  const auto bars = SettledTestBars();
  for (const auto &[resolution, summary] :
       {std::pair<std::string, const char *>{"MARGINAL", kParticipationSummaryCheck},
        {"RESOLVED-INTERIM", kParticipationSummaryCheck},
        {"NOT-EVALUATED", kParticipationSummaryDoNotUse},
        {"RESOLVED", kParticipationSummaryOk}})
  {
    INFO(resolution);
    row.resolution = resolution;
    row.resolution_read = true;
    CHECK(ParticipationSummary(row, bars) == summary);
    row.resolution_read = false;
    CHECK(ParticipationSummary(row, bars) == kParticipationSummaryDoNotUse);
  }
}

TEST_CASE("IdentificationV2 resolution: A SERVED SET THAT CHANGES breaks the anchor "
          "(OWNERS-CHANGED); the route's digest is no condition; the next level anchors "
          "after it",
          "[identificationv2][Serial]")
{
  std::vector<ResolutionLevel> history = {LevelOf(1, 1000.0, 1.0, 4.0),
                                          LevelOf(2, 2000.0, 1.001, 3.0)};
  // Level 3: the same value, another served set (no record held: the digests): no anchor.
  const auto served = LevelOf(3, 4000.0, 1.0015, 2.0, "other set");
  auto reading = ReadResolution(served, history, "Electrostatic", false);
  CHECK_FALSE(reading.settled);
  CHECK(reading.resolution == "MARGINAL");
  CHECK(reading.convergence == "MOVING: OWNERS-CHANGED");
  CHECK(reading.information ==
        "OWNERS-CHANGED: the served owners changed between iterations 2 and 3; the move "
        "0.05 % plus the served set's term inf % a doubling against T 1 %");
  // The move is kept (ruling CN-R42); no record held: no bound, the term infinite.
  CHECK(std::abs(reading.PrintedPerDoubling() - 100.0 * (1.0015 / 1.001 - 1.0)) < 1e-9);
  CHECK(std::isinf(reading.served_term));
  // The same served set: read (a route digest is not held by the test at all).
  reading =
      ReadResolution(LevelOf(3, 4000.0, 1.0015, 2.0), history, "Electrostatic", false);
  CHECK(reading.settled);
  // Level 4 anchors at level 3 (the same digest): read again.
  history.push_back(served);
  reading = ReadResolution(LevelOf(4, 8000.0, 1.0016, 1.5, "other set"), history,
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

namespace
{

// A row of identification v2's route at one hand-made level (the serving's fields and the
// table's iteration and unknowns, set by hand).
SurfaceParticipationRow V2LevelRow(int interface, const char *type, int iteration,
                                   long long unknowns, double p, double p_raw_total,
                                   double m90, const char *served)
{
  SurfaceParticipationRow row;
  row.problem = "Electrostatic";
  row.point = 1;
  row.interface = interface;
  row.type = type;
  row.iteration = iteration;
  row.unknowns = unknowns;
  row.version4_route = true;
  row.coverage = std::string(CoverageStatusName(CoverageStatus::OK));
  row.p_raw = row.p_corrected = p;
  row.p_corrected_raw_total = p_raw_total;
  row.m90 = m90;
  row.route_digest = "route";  // palace.json's record only: no condition
  row.served_digest = served;
  return row;
}

// A level through the table's own functions: its Type totals, then the join.
std::vector<SurfaceParticipationRow>
TableLevel(std::vector<SurfaceParticipationRow> rows,
           const std::vector<SurfaceParticipationRow> *previous)
{
  rows = AddParticipationTypeTotals(rows);
  JoinParticipationLevel(rows, previous, BuiltInParticipationVerdictBars(), 2);
  return rows;
}

const SurfaceParticipationRow &RowOf(const std::vector<SurfaceParticipationRow> &rows,
                                     const std::string &type, bool type_total)
{
  for (const auto &row : rows)
  {
    if (row.type == type && row.type_total == type_total)
    {
      return row;
    }
  }
  throw std::logic_error("no such row");
}

}  // namespace

TEST_CASE("IdentificationV2 resolution: THROUGH THE TABLE (JoinParticipationLevel): one "
          "mesh, a settled level, a served set that changes, walls not read and a boxed "
          "row, each with its words and summary",
          "[identificationv2][Serial]")
{
  const auto bars = BuiltInParticipationVerdictBars();
  const char *boxed = "a boxed target entry: not evaluated under identification v2";
  auto Rows =
      [&](int it, long long n, double p, double p_raw, double m90, const char *route)
  {
    auto box = V2LevelRow(2, "MS", it, n, std::nan(""), std::nan(""), m90, route);
    box.reason = boxed;
    return std::vector<SurfaceParticipationRow>{
        V2LevelRow(1, "SA", it, n, p, p_raw, m90, route), box};
  };
  // Level 1 (one mesh so far): MARGINAL, the one-mesh sentence, CHECK; the boxed row and
  // its Type NOT-EVALUATED with the not-evaluated sentence, DO-NOT-USE.
  const auto one = TableLevel(Rows(1, 1000, 0.010, 0.009, 2.0, "A"), nullptr);
  for (const bool total : {true, false})
  {
    INFO(total);
    const auto &sa = RowOf(one, "SA", total);
    CHECK(sa.resolution == "MARGINAL");
    CHECK(sa.convergence == "MOVING: FIRST-ITERATION");
    CHECK(ParticipationInformation(sa) == kResolutionOneMeshSentence);
    CHECK(ParticipationSummary(sa, bars) == kParticipationSummaryCheck);
    const auto &ms = RowOf(one, "MS", total);
    CHECK(ms.resolution == "NOT-EVALUATED");
    CHECK_FALSE(ms.resolution_read);
    CHECK(ParticipationInformation(ms).find(kParticipationV2ResolutionNotEvaluated) !=
          std::string::npos);
    CHECK(ParticipationSummary(ms, bars) == kParticipationSummaryDoNotUse);
  }
  // Level 2: twice the unknowns, both columns moved 0.5 % (a doubling), walls 2.0 -> 1.5:
  // SETTLED, RESOLVED-INTERIM, CHECK, no sentence; the history carries level 1's record.
  const auto two = TableLevel(Rows(2, 2000, 0.01005, 0.009045, 1.5, "A"), &one);
  const auto &sa2 = RowOf(two, "SA", true);
  REQUIRE(sa2.history.size() == 1);
  CHECK(sa2.history[0].iteration == 1);
  CHECK(sa2.history[0].served_digest == "A");
  CHECK(sa2.history[0].p_corrected_raw_total == 0.009);
  CHECK(sa2.resolution == "RESOLVED-INTERIM");
  CHECK(sa2.convergence == "SETTLED-INTERIM");
  CHECK(std::abs(sa2.per_doubling - 0.5) < 1e-9);
  CHECK(ParticipationInformation(sa2).empty());
  CHECK(ParticipationSummary(sa2, bars) == kParticipationSummaryCheck);
  CHECK(RowOf(two, "SA", false).resolution == "RESOLVED-INTERIM");
  CHECK(ParticipationSummary(RowOf(two, "MS", true), bars) ==
        kParticipationSummaryDoNotUse);
  // Level 3: another served set (digests; no record held): OWNERS-CHANGED, its reason in
  // the information cell.
  const auto three = TableLevel(Rows(3, 4000, 0.01005, 0.009045, 1.0, "B"), &two);
  const auto &sa3 = RowOf(three, "SA", false);
  CHECK(sa3.resolution == "MARGINAL");
  CHECK(sa3.convergence == "MOVING: OWNERS-CHANGED");
  CHECK(ParticipationInformation(sa3) ==
        "OWNERS-CHANGED: the served owners changed between iterations 2 and 3; the move 0 "
        "% plus the served set's term inf % a doubling against T 1 %");
  // Level 2 with its walls not read: WALLS-NOT-READ, MARGINAL.
  const auto blind = TableLevel(Rows(2, 2000, 0.01005, 0.009045, std::nan(""), "A"), &one);
  CHECK(RowOf(blind, "SA", true).convergence == "MOVING: WALLS-NOT-READ");
  CHECK(RowOf(blind, "SA", true).resolution == "MARGINAL");
}

TEST_CASE("IdentificationV2 resolution: A BOXED TARGET ROW (ruling CN-R23) is read by the "
          "same test on its own values and its own history, beside an unboxed row of its "
          "Type; its walls note; its summary at most CHECK",
          "[identificationv2][Serial]")
{
  const auto bars = BuiltInParticipationVerdictBars();
  // One level: the boxed row of interface 901 and the unboxed row of interface 1, both SA.
  auto Rows = [&](int it, long long n, double box, double whole, double m90)
  {
    auto boxed = V2LevelRow(901, "SA", it, n, box, 0.9 * box, m90, "A");
    boxed.region = true;
    return std::vector<SurfaceParticipationRow>{
        V2LevelRow(1, "SA", it, n, whole, 0.9 * whole, m90, "A"), boxed};
  };
  auto Interface = [](const std::vector<SurfaceParticipationRow> &rows,
                      int interface) -> const SurfaceParticipationRow &
  {
    for (const auto &row : rows)
    {
      if (row.interface == interface && !row.type_total)
      {
        return row;
      }
    }
    throw std::logic_error("no such row");
  };
  const std::string note = kResolutionBoxWallsNote;
  CHECK(note.find(',') == std::string::npos);  // the table writes its cells unquoted
  // One mesh: MARGINAL, the one-mesh sentence and the walls note, CHECK.
  const auto one = TableLevel(Rows(1, 1000, 0.020, 0.010, 2.0), nullptr);
  const auto &box1 = Interface(one, 901);
  CHECK(box1.resolution_read);
  CHECK(box1.resolution == "MARGINAL");
  CHECK(box1.convergence == "MOVING: FIRST-ITERATION");
  CHECK(ParticipationInformation(box1) ==
        std::string(kResolutionOneMeshSentence) + "; " + note);
  CHECK(ParticipationSummary(box1, bars) == kParticipationSummaryCheck);
  CHECK(ParticipationInformation(Interface(one, 1)) == kResolutionOneMeshSentence);
  // Twice the unknowns: the box moved 0.5 % (SETTLED), the unboxed row 5 % (MOVING), each
  // read on its own history.
  const auto two = TableLevel(Rows(2, 2000, 0.0201, 0.0105, 1.5), &one);
  const auto &box2 = Interface(two, 901);
  REQUIRE(box2.history.size() == 1);
  CHECK(box2.history[0].iteration == 1);
  CHECK(box2.history[0].p_corrected_raw_total == 0.9 * 0.020);
  CHECK(box2.convergence == "SETTLED-INTERIM");
  CHECK(box2.resolution == "RESOLVED-INTERIM");
  CHECK(std::abs(box2.per_doubling - 0.5) < 1e-9);
  CHECK(ParticipationInformation(box2) == note);
  CHECK(ParticipationSummary(box2, bars) == kParticipationSummaryCheck);
  const auto &whole2 = Interface(two, 1);
  REQUIRE(whole2.history.size() == 1);
  CHECK(whole2.history[0].p_corrected_raw_total == 0.9 * 0.010);
  CHECK(whole2.convergence == "MOVING");
  CHECK(whole2.resolution == "MARGINAL");
  CHECK(RowOf(two, "SA", true).resolution == "MARGINAL");
  // The box moved 5 % a doubling, the unboxed row 0.5 %: the box MOVING, MARGINAL, CHECK.
  const auto moved = TableLevel(Rows(2, 2000, 0.021, 0.01005, 1.5), &one);
  const auto &box3 = Interface(moved, 901);
  CHECK(box3.convergence == "MOVING");
  CHECK(box3.resolution == "MARGINAL");
  CHECK(ParticipationInformation(box3) == note);
  CHECK(ParticipationSummary(box3, bars) == kParticipationSummaryCheck);
  CHECK(Interface(moved, 1).resolution == "RESOLVED-INTERIM");
}

TEST_CASE(
    "IdentificationV2 resolution: THE DIGESTS: the served set's is free of the "
    "records' order and reads one field; the route's reads the owners' rows (palace.json's "
    "record only); the metadata names the constants and the tag",
    "[identificationv2][Serial]")
{
  auto Record = [](std::int32_t field, std::int64_t owner, ServedBy by, const char *word)
  {
    ServedRecord served;
    served.record.field.field = field;
    served.record.owner = owner;
    served.record.row = owner + 10;
    served.record.by = by;
    served.record.word = word;
    served.run = owner == 3 ? 0 : -1;
    return served;
  };
  ServedSolve a, b;
  a.records = {Record(0, 1, ServedBy::kStoredModel, ""),
               Record(0, 3, ServedBy::kSectionOwner, ""),
               Record(1, 1, ServedBy::kStoredModel, "")};
  b.records = {a.records[2], a.records[1], a.records[0]};
  ServingRoute route;  // run 0 of owner 3's record; no handed owner (tier 0)
  route.root = std::make_unique<WiringRoot>();
  route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  route.root->R = 1.0, route.root->to_um = 1.0;
  route.handover.Whole().runs.emplace_back();
  const auto Digest = [&](const ServedSolve &solve, std::int32_t field)
  { return ServedSetRecordOf(route, solve, field, MPI_COMM_SELF)->digest; };
  CHECK(Digest(a, 0) == Digest(b, 0));
  CHECK(Digest(a, 0).size() == 64);
  CHECK(Digest(a, 0) != Digest(a, 1));
  b.records[2].record.by = ServedBy::kSectionNotBuilt;  // owner 1 at field 0 NOT-BUILT
  CHECK(Digest(a, 0) != Digest(b, 0));
  CHECK(Digest(a, 1) == Digest(b, 1));
  ServingRoute one, two;
  one.handover = RouteHandOver(HandOver());  // empty hand-overs, written explicitly
  two.handover = RouteHandOver(HandOver());
  one.owner_row = {4, 7};
  two.owner_row = {4, 7};
  CHECK(RouteDigest(one) == RouteDigest(two));
  two.owner_row = {4, 8};
  CHECK(RouteDigest(one) != RouteDigest(two));
  const auto json = ResolutionMetadata(RouteDigest(one));
  CHECK(json.at("Tag") == "INTERIM");
  CHECK(json.at("RouteDigest") == RouteDigest(one));
  CHECK(json.at("MaxChangePerDoublingPercent").at("Value") == 1.0);
  CHECK(json.at("MinUnknownsRatio").at("Value") == 1.2);
  CHECK(json.at("MaxWallsRatio").at("Value") == 0.95);
  CHECK(json.at("WallsQuantile").at("Value") == 0.90);
  CHECK(json.at("MinUnknownsRatio").at("Basis") == "rule");
}

namespace
{

// A level's route by hand: R = 2 (the hand-over's units, 1 um a unit), owner 7 handed (tier
// 3), the station runs given.
ServingRoute RouteOf(std::vector<std::array<double, 3>> runs)
{
  ServingRoute route;
  route.root = std::make_unique<WiringRoot>();
  route.root->R = 2.0, route.root->to_um = 1.0;
  route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  route.root->handed.owners.emplace_back();
  route.root->handed.owners.back().owner = 7, route.root->handed.owners.back().tier = 3;
  for (const auto &[stretch, lo, hi] : runs)
  {
    StationRun run;
    run.stretch = static_cast<std::int32_t>(stretch), run.s_lo = lo, run.s_hi = hi;
    route.handover.Whole().runs.push_back(run);
  }
  return route;
}

// The served solve of field 0: every run of the route served by its section home, and owner
// 7 served by `by` with `word`.
ServedSolve SolveOf(const ServingRoute &route, ServedBy by, const char *word)
{
  ServedSolve solve;
  for (std::size_t k = 0; k <= route.handover.Whole().runs.size(); k++)
  {
    ServedRecord served;
    const bool owner = k == route.handover.Whole().runs.size();
    served.record.owner = owner ? 7 : -1, served.record.row = owner ? 17 : -1;
    served.record.by = owner ? by : ServedBy::kSectionOwner;
    served.record.word = owner ? word : "";
    served.run = owner ? -1 : static_cast<std::int64_t>(k);
    solve.records.push_back(served);
  }
  return solve;
}

}  // namespace

TEST_CASE("IdentificationV2 resolution: THE SERVED SET'S HELD RECORD (ruling CN-R19): "
          "another run partition with ends moved by 1e-13 reads the same; an interval "
          "changed by 10 q and a 3D owner's word read CHANGED, with the lengths",
          "[identificationv2][Serial]")
{
  const auto Record = [](const ServingRoute &route, ServedBy by = ServedBy::kStoredModel,
                         const char *word = "")
  { return ServedSetRecordOf(route, SolveOf(route, by, word), 0, MPI_COMM_SELF); };
  // Level 1: stretch 1 served over [0, 10] in two runs, stretch 2 over [5, 8].
  const auto a = Record(RouteOf({{1, 0.0, 4.0}, {1, 4.0, 10.0}, {2, 5.0, 8.0}}));
  CHECK(a->Intervals() == 2);
  REQUIRE(a->owners.size() == 1);
  CHECK(std::get<2>(a->owners[0]) == 3);  // the tier of the handed owner
  CHECK(a->q_s == 2.0 * kServedSetEndToleranceR);
  // The same geometry in three runs, two ends moved by 1e-13: the same served set.
  const auto b = Record(RouteOf(
      {{1, 0.0, 3.0}, {1, 3.0, 10.0 + 1e-13}, {2, 5.0 - 1e-13, 6.0}, {2, 6.0, 8.0}}));
  CHECK(a->digest != b->digest);  // the digest sees 1e-13; the condition does not
  CHECK(CompareServedSets(*a, *b).same);
  // Stretch 2's interval longer by 10 q: CHANGED, entered 10 q, left 0, of 13 + 10 q
  // served.
  const double q10 = 10.0 * a->q_s;
  const auto c =
      CompareServedSets(*a, *Record(RouteOf({{1, 0.0, 10.0}, {2, 5.0, 8.0 + q10}})));
  CHECK_FALSE(c.same);
  CHECK_FALSE(c.owners_changed);
  CHECK(std::abs(c.entered_um - q10) < 1e-12);
  CHECK(c.left_um == 0.0);
  CHECK(std::abs(c.served_um - (13.0 + q10)) < 1e-12);
  // Owner 7 served by its run-time DRIVE instead of its model: CHANGED (the owner records).
  const auto d = CompareServedSets(*a, *Record(RouteOf({{1, 0.0, 10.0}, {2, 5.0, 8.0}}),
                                               ServedBy::kSectionDrive, "DRIVE"));
  CHECK_FALSE(d.same);
  CHECK(d.owners_changed);
  CHECK(d.entered_um == 0.0);
  // Through the test: the same set reads on (SETTLED); a changed one names its lengths.
  const ResolutionLevel one{1, 1000.0, {1.0, 1.0}, 3.0, a->digest, a};
  auto reading = ReadResolution({2, 2000.0, {1.001, 1.001}, 2.0, b->digest, b}, {one},
                                "Electrostatic", false);
  CHECK(reading.settled);
  const auto e = Record(RouteOf({{1, 0.0, 10.0}, {2, 5.0, 8.0 + q10}}));
  reading = ReadResolution({2, 2000.0, {1.001, 1.001}, 2.0, e->digest, e}, {one},
                           "Electrostatic", false);
  CHECK(reading.convergence == "MOVING: OWNERS-CHANGED");
  CHECK(reading.information.find("between iterations 1 and 2 (owner records the same; "
                                 "section length entered 2e-05 um") != std::string::npos);
  CHECK(reading.information.find("left 0 um (0 %) of 13 um served; ") != std::string::npos);
  // The table writes its cells unquoted: no information text of the test holds a comma.
  CHECK(reading.information.find(',') == std::string::npos);
  CHECK(std::string(kResolutionOneMeshSentence).find(',') == std::string::npos);
}

TEST_CASE(
    "IdentificationV2 resolution: THE HELD RECORD IN THE HAND-OVER'S UNITS: a root in "
    "identification units (1 unit = 1e4 um, the stations' length_scale 1e4): q is "
    "1e-6 R in the runs' unit and the lengths read in um",
    "[identificationv2][Serial]")
{
  // RouteOf's level (R = 2 um, the runs in um) held by a root whose unit is 1e4 um: R and
  // to_um in the root's unit, the runs in the station file's (x length_scale).
  const auto Scaled = [](std::vector<std::array<double, 3>> runs)
  {
    auto route = RouteOf(std::move(runs));
    route.root->R = 2.0e-4, route.root->to_um = 1.0e4;
    route.root->stations.length_scale = 1.0e4;
    return ServedSetRecordOf(route, SolveOf(route, ServedBy::kStoredModel, ""), 0,
                             MPI_COMM_SELF);
  };
  const auto a = Scaled({{1, 0.0, 10.0}, {2, 5.0, 8.0}});
  CHECK(std::abs(a->q_s - 2.0 * kServedSetEndToleranceR) <= 1e-12 * a->q_s);
  CHECK(a->to_um == 1.0);
  // An end moved by half of q R (1e-6 um): the same; by 10 q R: CHANGED by 2e-5 um of 13.
  CHECK(CompareServedSets(*a, *Scaled({{1, 0.0, 10.0}, {2, 5.0, 8.0 + 1e-6}})).same);
  const auto c = CompareServedSets(*a, *Scaled({{1, 0.0, 10.0}, {2, 5.0, 8.0 + 2e-5}}));
  CHECK_FALSE(c.same);
  CHECK(std::abs(c.entered_um - 2e-5) < 1e-12);
  CHECK(std::abs(c.served_um - (13.0 + 2e-5)) < 1e-12);
  // A length scale that is not positive and finite is a named stop.
  auto route = RouteOf({{1, 0.0, 10.0}});
  route.root->stations.length_scale = 0.0;
  CHECK_THROWS_AS(ServedSetRecordOf(route, SolveOf(route, ServedBy::kStoredModel, ""), 0,
                                    MPI_COMM_SELF),
                  std::logic_error);
}

TEST_CASE(
    "IdentificationV2 resolution: THE SERVED SET'S BOUND (ruling CN-R42): a served set "
    "that changed adds its changed pieces' own records over the row's |U| a doubling to "
    "the move: a small term settles and is named; a term of T alone CHANGED; a change in "
    "one Type's energy holds the other Types' rows; an owner record's change alike",
    "[identificationv2][Serial]")
{
  // A level by hand: stretch 1 over [0, 10], stretch 2 over [5, hi] (its run's records
  // weigh w by Type), owner 7 by `by` (1e-9); stretch 1's run 1e-3; thin = -served / 2 on
  // SA (the sum form weighs 1.5 |served| there); E_cons = 1 J, N_T = 1 J by Type.
  const auto Level = [](double hi, ServedSetWeight w, ServedBy by = ServedBy::kStoredModel)
  {
    const auto route = RouteOf({{1, 0.0, 10.0}, {2, 5.0, hi}});
    ServedSolve solve = SolveOf(route, by, by == ServedBy::kStoredModel ? "" : "DRIVE");
    for (auto &s : solve.records)
    {
      s.record.served = (s.run == 1)  ? w
                        : (s.run < 0) ? ServedSetWeight{1e-9, 1e-9, 1e-9}
                                      : ServedSetWeight{1e-3, 1e-3, 1e-3};
      s.record.thin = {-0.5 * s.record.served[0], 0.0, 0.0};
    }
    solve.parts.emplace_back();
    solve.parts.back().totals.near_edge = {1.0, 1.0, 1.0};
    solve.parts.back().totals.consistent_total = 1.0;
    return ServedSetRecordOf(route, solve, 0, MPI_COMM_SELF);
  };
  const double q10 = 20.0 * kServedSetEndToleranceR;  // 10 q R (R = 2)
  // The move: 0.1 % a doubling (1.0 -> 1.001 over one doubling); U = 1.001 J.
  const auto Read = [](const auto &a, const auto &b, int type)
  {
    return ReadResolution({2, 2000.0, {1.001, 1.001}, 2.0, b->digest, b, type},
                          {{1, 1000.0, {1.0, 1.0}, 3.0, a->digest, a, type}},
                          "Electrostatic", false);
  };
  // Stretch 2's entered piece (8, 8 + 10 q R) touches the level's run 1 alone: SA's bound
  // 1.5e-8 J, its term 1.5e-6 / 1.001 %: SETTLED, named with both terms.
  const auto a = Level(8.0, {1e-8, 1e-8, 1e-8});
  auto reading = Read(a, Level(8.0 + q10, {1e-8, 1e-8, 1e-8}), 0);
  CHECK(reading.settled);
  CHECK(std::abs(reading.served_term - 1.5e-6 / 1.001) < 1e-15);
  CHECK(reading.information.rfind("SERVED-SET-HELD: the served set changed between "
                                  "iterations 1 and 2",
                                  0) == 0);
  CHECK(reading.information.find("own records 1.5e-08 J); the move 0.1 % plus the served "
                                 "set's term 1.5e-06 % a doubling against T 1 %") !=
        std::string::npos);
  CHECK(reading.information.find(',') == std::string::npos);
  // 1e-2 on the level's run: SA's term 1.5 % alone: CHANGED; the move kept, not NaN.
  const auto b = Level(8.0, {1e-2, 1e-2, 1e-2});
  reading = Read(b, Level(8.0 + q10, {1e-2, 1e-2, 1e-2}), 0);
  CHECK_FALSE(reading.settled);
  CHECK(reading.convergence == "MOVING: OWNERS-CHANGED");
  CHECK(reading.information.rfind("OWNERS-CHANGED: ", 0) == 0);
  CHECK(std::abs(reading.per_doubling[0] - 0.1) < 1e-9);
  // SA's energy only: SA's row CHANGED, MS's and MA's held; a row of no Type never held.
  const auto c = Level(8.0, {1e-2, 1e-9, 0.0});
  const auto d = Level(8.0 + q10, {1e-2, 1e-9, 0.0});
  CHECK(Read(c, d, 0).convergence == "MOVING: OWNERS-CHANGED");
  CHECK(Read(c, d, 1).settled);
  CHECK(Read(c, d, 2).settled);  // MA's bound 0: its term 0, the change still named
  CHECK(Read(c, d, 2).information.rfind("SERVED-SET-HELD: ", 0) == 0);
  CHECK(Read(c, d, -1).convergence == "MOVING: OWNERS-CHANGED");
  CHECK(std::isinf(Read(c, d, -1).served_term));
  // Owner 7 by its DRIVE instead of its model (1e-9 at both levels): held; both records
  // whole in MS's bound (2e-9 J).
  reading = Read(a, Level(8.0, {1e-8, 1e-8, 1e-8}, ServedBy::kSectionDrive), 1);
  CHECK(reading.settled);
  CHECK(reading.information.find("owner records changed") != std::string::npos);
  CHECK(std::abs(reading.served_term - 2e-7 / 1.001) < 1e-15);
}

TEST_CASE(
    "IdentificationV2 resolution: THE HELD RECORDS OLDER THAN THE ANCHOR ARE RELEASED "
    "(ruling CN-R20): after level 5 (its anchor level 4) the records of levels 1 to 3 "
    "are gone from its rows and the rows read as with every record held",
    "[identificationv2][Serial]")
{
  const std::vector<long long> n = {1000, 1100, 1300, 2000, 4000};
  const auto P = [](int k, double p) { return p * (1.0 + 1e-4 * k); };
  std::vector<std::shared_ptr<const ServedSetRecord>> records;
  std::vector<std::vector<SurfaceParticipationRow>> levels;
  for (int k = 1; k <= 5; k++)
  {
    const auto route = RouteOf({{1, 0.0, 10.0}, {2, 5.0, 8.0}});
    records.push_back(ServedSetRecordOf(route, SolveOf(route, ServedBy::kStoredModel, ""),
                                        0, MPI_COMM_SELF));
    auto row = V2LevelRow(1, "SA", k, n[k - 1], P(k, 0.01), P(k, 0.009), 4.5 - 0.5 * k,
                          records.back()->digest.c_str());
    row.served_set = records.back();
    auto next = TableLevel({row}, levels.empty() ? nullptr : &levels.back());
    levels.push_back(std::move(next));
  }
  for (const bool total : {false, true})
  {
    INFO(total);
    const auto &sa5 = RowOf(levels.back(), "SA", total);
    REQUIRE(sa5.history.size() == 4);
    for (int j = 0; j < 3; j++)
    {
      CHECK_FALSE(sa5.history[j].served_set);
      CHECK(sa5.history[j].served_digest == records[j]->digest);  // the digest stays
    }
    CHECK(sa5.history[3].served_set == records[3]);
  }
  std::vector<ResolutionLevel> held;
  for (int k = 1; k <= 4; k++)
  {
    held.push_back({k,
                    double(n[k - 1]),
                    {P(k, 0.01), P(k, 0.009)},
                    4.5 - 0.5 * k,
                    records[k - 1]->digest,
                    records[k - 1]});
  }
  const auto reading = ReadResolution(
      {5, 4000.0, {P(5, 0.01), P(5, 0.009)}, 2.0, records[4]->digest, records[4]}, held,
      "Electrostatic", false);
  CHECK(reading.anchor == 3);
  const auto &sa5 = RowOf(levels.back(), "SA", false);
  CHECK(sa5.convergence == reading.convergence);
  CHECK(sa5.resolution == reading.resolution);
  CHECK(sa5.resolution_information == reading.information);
  CHECK(sa5.per_doubling == reading.PrintedPerDoubling());
}

// THE REVIEW'S CASES RV3, RV4, RV6 AND RV7 (the fresh review of package 1, reviewer gen508:
// lanes/idv2-census/review-battery1/test-review1-census.cpp, sha256
// 6f85defaa7ba59f7259996c5088685d9084dcc2f56b2ac1f9913589e3b8a3d5d), copied with their
// helpers (ruling CN-R39); RV3's repeated owner key now reads a logic error (MINOR 4) and
// RV4's NOT-TARGET run now releases its records (MAJOR 1).
namespace review1
{
ResolutionLevel L(int it, double n, double p0, double p1, double m90)
{
  ResolutionLevel l;
  l.iteration = it, l.unknowns = n, l.p = {p0, p1}, l.m90_wall = m90, l.served_digest = "S";
  return l;
}
// A held record built by hand (the members' own types): owners and section unions; the
// part's N_T (by Type) and E_cons both `e` J.
std::shared_ptr<ServedSetRecord> Rec(double e)
{
  auto r = std::make_shared<ServedSetRecord>();
  r->near_edge = {e, e, e}, r->consistent_total = e;
  r->q_s = 1e-6, r->to_um = 1.0, r->digest = "D";
  return r;
}
struct O
{
  std::int64_t owner;
  ServedBy by;
  const char *word;
  double served, thin;
};
struct S
{
  int stretch;
  double lo, hi, served, thin;
};
// Through ServedSetRecordOf (MergeUnion, the weights): runs by their section home, owners;
// the part's N_T (by Type) and E_cons both `e` J.
std::shared_ptr<const ServedSetRecord> SetOf(const std::vector<S> &runs,
                                             const std::vector<O> &owners, double e)
{
  ServingRoute route;
  route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  route.root = std::make_unique<WiringRoot>();
  route.root->R = 1.0, route.root->to_um = 1.0;
  ServedSolve solve;
  for (const auto &s : runs)
  {
    StationRun run;
    run.stretch = s.stretch, run.s_lo = s.lo, run.s_hi = s.hi;
    route.handover.Whole().runs.push_back(run);
    ServedRecord r;
    r.record.field.field = 0, r.record.by = ServedBy::kSectionOwner;
    r.record.served = {s.served, s.served, s.served},
    r.record.thin = {s.thin, s.thin, s.thin};
    r.run = static_cast<std::int64_t>(route.handover.Whole().runs.size()) - 1;
    solve.records.push_back(r);
  }
  for (const auto &o : owners)
  {
    ServedRecord r;
    r.record.field.field = 0, r.record.owner = o.owner, r.record.row = o.owner;
    r.record.by = o.by, r.record.word = o.word;
    r.record.served = {o.served, o.served, o.served},
    r.record.thin = {o.thin, o.thin, o.thin};
    solve.records.push_back(r);
  }
  solve.parts.emplace_back();
  solve.parts.back().totals.field.field = 0;
  solve.parts.back().totals.near_edge = {e, e, e};
  solve.parts.back().totals.consistent_total = e;
  return ServedSetRecordOf(route, solve, 0, MPI_COMM_SELF);
}
SurfaceParticipationRow Row(int interface, const char *type, int it, long long n, double p,
                            double m90, std::shared_ptr<const ServedSetRecord> s)
{
  SurfaceParticipationRow row;
  row.problem = "Electrostatic", row.point = 1, row.interface = interface, row.type = type;
  row.iteration = it, row.unknowns = n, row.version4_route = true;
  row.coverage = std::string(CoverageStatusName(CoverageStatus::OK));
  row.p_raw = row.p_corrected = row.p_corrected_raw_total = p;
  row.m90 = m90, row.served_set = s, row.served_digest = s->digest;
  return row;
}
// A NOT-TARGET row as ServeElectrostaticRun makes it: every row gets the field's record.
SurfaceParticipationRow NotTargetRow(int it, long long n,
                                     std::shared_ptr<const ServedSetRecord> s)
{
  SurfaceParticipationRow row;
  row.problem = "Electrostatic", row.point = 1, row.interface = 2, row.type = "Default";
  row.iteration = it, row.unknowns = n, row.p_raw = 1e-3;
  SetParticipationNotTarget(row);
  row.served_set = s, row.served_digest = s->digest;
  return row;
}
// Five levels as the table holds them (only the previous level's rows kept).
std::vector<bool> FiveLevels(bool with_not_target)
{
  const std::vector<long long> n = {1000, 1100, 1300, 2000, 4000};
  std::vector<std::weak_ptr<const ServedSetRecord>> weak;
  std::vector<SurfaceParticipationRow> previous;
  for (int k = 1; k <= 5; k++)
  {
    std::shared_ptr<const ServedSetRecord> s = Rec(1.0);
    weak.push_back(s);
    std::vector<SurfaceParticipationRow> rows = {
        Row(1, "SA", k, n[k - 1], 0.01, 4.5 - 0.5 * k, s)};
    if (with_not_target)
    {
      rows.push_back(NotTargetRow(k, n[k - 1], s));
    }
    rows = AddParticipationTypeTotals(rows);
    JoinParticipationLevel(rows, k > 1 ? &previous : nullptr,
                           BuiltInParticipationVerdictBars(), 2);
    previous = std::move(rows);
  }
  std::vector<bool> gone;  // read while the table holds its previous level
  for (const auto &w : weak)
    gone.push_back(w.expired());
  return gone;
}
}  // namespace review1

TEST_CASE("IdentificationV2 resolution: THE REVIEW'S RV3 (package 1): the served set's "
          "comparison: unions, q, a cut, the bound by the touching runs (CN-R42), a "
          "repeated owner key, an owner's word",
          "[identificationv2][Serial]")
{
  using namespace review1;
  const auto a = SetOf({{1, 0.0, 5.0, 1e-3, 1e-3}, {1, 5.0, 10.0, 1e-3, 1e-3}}, {}, 1.0);
  const auto b = SetOf(
      {{1, 0.0, 3.0, 1e-3, 1e-3}, {1, 3.0, 7.0, 1e-3, 1e-3}, {1, 7.0, 10.0, 1e-3, 1e-3}},
      {}, 1.0);
  CHECK(CompareServedSets(*a, *b).same);  // a re-partition of the same served length
  CHECK(CompareServedSets(*a, *SetOf({{1, 0.0, 10.0 + 5e-7, 1e-3, 1e-3}}, {}, 1.0)).same);
  const auto c =
      CompareServedSets(*a, *SetOf({{1, 0.0, 10.0 + 2e-6, 1e-3, 1e-3}}, {}, 1.0));
  CHECK_FALSE(c.same);
  CHECK(std::abs(c.entered_um - 2e-6) < 1e-12);
  const auto cut = SetOf({{1, 0.0, 9.9, 1e-3, 1e-3}}, {}, 1.0);  // 0.1 left
  auto d = CompareServedSets(*a, *cut);
  // The bound: the anchor's run [5, 10] alone touches the piece (9.9, 10) that left
  // (|served| + |thin| = 2e-3 J), not the key whole (CN-R42).
  CHECK(std::abs(d.bound[0] - 2e-3) < 1e-15);
  CHECK(std::abs(d.left_um - 0.1) < 1e-12);
  // The bound reads no N_T or E_cons (the term reads the level's E_cons).
  d = CompareServedSets(*a, *SetOf({{1, 0.0, 9.9, 1e-3, 1e-3}}, {}, 100.0));
  CHECK(std::abs(d.bound[0] - 2e-3) < 1e-15);
  // A duplicate owner key at one level (a second record of owner 7, half of N_T).
  const auto o1 = SetOf({}, {{7, ServedBy::kStoredModel, "", 1e-6, 1e-6}}, 1.0);
  // A second record of owner 7 at one level: a logic error (MINOR 4), never a held change.
  CHECK_THROWS_AS(SetOf({},
                        {{7, ServedBy::kStoredModel, "", 1e-6, 1e-6},
                         {7, ServedBy::kStoredModel, "", 0.5, 0.5}},
                        1.0),
                  std::logic_error);
  // An owner that goes from served to CONDUCTORS: both keys counted.
  const auto o3 =
      SetOf({}, {{7, ServedBy::kSectionConductors, "CONDUCTORS", 0.0, 1e-6}}, 1.0);
  const auto w = CompareServedSets(*o1, *o3);
  CHECK(w.owners_changed);
  CHECK(std::abs(w.bound[0] - 3e-6) < 1e-18);  // both records whole, the sum form
  // Through the test: a small term -> SERVED-SET-HELD and settled; a term of T or more ->
  // OWNERS-CHANGED, the move kept.
  auto lv = [](int it, double n, double p, std::shared_ptr<const ServedSetRecord> s)
  {
    ResolutionLevel l = L(it, n, p, p, 4.0 / it);
    l.served_set = s, l.served_digest = s->digest, l.type = 0;
    return l;
  };
  const auto big =
      SetOf({{1, 0.0, 5.0, 1e-3, 1e-3}, {1, 5.0, 10.0, 1e-3, 1e-3}}, {}, 100.0);
  const auto big_cut = SetOf({{1, 0.0, 9.9, 1e-3, 1e-3}}, {}, 100.0);
  auto rr = ReadResolution(lv(2, 2000, 1.001, big_cut), {lv(1, 1000, 1.0, big)},
                           "Electrostatic", false);
  CHECK(rr.information.rfind("SERVED-SET-HELD: ", 0) == 0);
  CHECK(rr.settled);
  rr = ReadResolution(lv(2, 2000, 0.1001, cut), {lv(1, 1000, 0.1, a)}, "Electrostatic",
                      false);  // the term 100 x 2e-3 / 0.1001: 2.0 % a doubling
  CHECK(rr.convergence == "MOVING: OWNERS-CHANGED");
  CHECK(std::abs(rr.PrintedPerDoubling() - 0.1) < 1e-9);
  CHECK(rr.information.find(',') == std::string::npos);  // cells are unquoted
  CHECK(rr.resolution == "MARGINAL");
}

TEST_CASE(
    "IdentificationV2 resolution: THE REVIEW'S RV4 (package 1; ruling CN-R39, MAJOR 1): "
    "the held records older than the anchor are released, with a NOT-TARGET row in "
    "the field too, read while the table holds its previous level",
    "[identificationv2][Serial]")
{
  using namespace review1;
  for (const bool with_not_target : {false, true})
  {
    INFO((with_not_target ? "with a NOT-TARGET row" : "a target row only"));
    const auto gone = FiveLevels(with_not_target);
    CHECK(gone[0]);
    CHECK(gone[1]);
    CHECK(gone[2]);
    CHECK_FALSE(gone[3]);  // the anchor is kept
  }
}

TEST_CASE("IdentificationV2 resolution: THE REVIEW'S RV6 (package 1): the served set is "
          "compared with the anchor's",
          "[identificationv2][Serial]")
{
  using namespace review1;
  // The run that left weighs 2e-2 J: the term 100 x 2e-2 / log2(1.4) = 4.1 % a doubling.
  const auto A = SetOf({{1, 0.0, 10.0, 1e-2, 1e-2}}, {}, 1.0),
             B = SetOf({{1, 0.0, 9.0, 1e-2, 1e-2}}, {}, 1.0);
  auto lv = [](int it, double n, std::shared_ptr<const ServedSetRecord> s)
  {
    ResolutionLevel l = L(it, n, 1.0, 1.0, 4.0 / it);
    l.served_set = s, l.served_digest = s->digest, l.type = 0;
    return l;
  };
  // 1300 is too close to 1400: level 1 (set A) anchors level 3 (set B), not level 2 (set
  // B).
  const auto r = ReadResolution(lv(3, 1400, B), {lv(1, 1000, A), lv(2, 1300, B)},
                                "Electrostatic", false);
  CHECK(r.anchor == 0);
  CHECK(r.convergence == "MOVING: OWNERS-CHANGED");
}

TEST_CASE("IdentificationV2 resolution: THE REVIEW'S RV7 (package 1): the served set's "
          "bound reads the row's own Type",
          "[identificationv2][Serial]")
{
  using namespace review1;
  auto a = Rec(1.0), b = Rec(1.0);
  const ServedSetRecord::OwnerKey k1{7, 7, 0, 0, ""}, k2{7, 7, 0, 5, "CONDUCTORS"};
  a->owners = {k1}, b->owners = {k2};
  a->owner_weight[k1] = {0.0, 0.0, 0.0},
  b->owner_weight[k2] = {1e-6, 0.5, 0.0};  // MS heavy
  ResolutionLevel j = L(1, 1000, 1.0, 1.0, 4.0), k = L(2, 2000, 1.0, 1.0, 2.0);
  j.served_set = a, k.served_set = b, j.type = k.type = ServedSetTypeOf("MS");
  CHECK(ReadResolution(k, {j}, "Electrostatic", false).convergence ==
        "MOVING: OWNERS-CHANGED");
  j.type = k.type = ServedSetTypeOf("SA");
  CHECK(ReadResolution(k, {j}, "Electrostatic", false)
            .information.rfind("SERVED-SET-HELD", 0) == 0);
}
TEST_CASE(
    "IdentificationV2 resolution: A LEVEL OR AN ANCHOR WITHOUT UNKNOWNS reads NO-VALUE "
    "(the review of package 1, MINOR 5), never SETTLED",
    "[identificationv2][Serial]")
{
  using namespace review1;
  const auto zero_anchor = ReadResolution(L(2, 1000, 1.0, 1.0, 2.0),
                                          {L(1, 0, 1.0, 1.0, 4.0)}, "Electrostatic", false);
  CHECK(zero_anchor.anchor == 0);
  CHECK(zero_anchor.convergence == "MOVING: NO-VALUE");
  CHECK_FALSE(zero_anchor.settled);
  CHECK(std::isnan(zero_anchor.PrintedPerDoubling()));
  const auto both_zero = ReadResolution(L(2, 0, 1.0, 1.0, 2.0), {L(1, 0, 1.0, 1.0, 4.0)},
                                        "Electrostatic", false);
  CHECK(both_zero.convergence == "MOVING: NO-VALUE");
  CHECK(both_zero.resolution == "MARGINAL");
}

TEST_CASE(
    "IdentificationV2 resolution: BOTH COLUMNS' MOVES are printed when they differ (the "
    "review of package 1, MINOR 2); the larger is the row's per_doubling",
    "[identificationv2][Serial]")
{
  SurfaceParticipationRow row;
  row.problem = "Electrostatic", row.point = 1, row.interface = 1, row.type = "SA";
  row.iteration = 2, row.unknowns = 2000, row.version4_route = true;
  row.coverage = std::string(CoverageStatusName(CoverageStatus::OK));
  row.p_corrected = 1.005, row.p_corrected_raw_total = 0.902, row.m90 = 1.0;
  row.served_digest = "S";
  row.history.push_back({1000.0, 1.0, 2.0, 0.9, 1, "route", "S", nullptr});
  ReadRowResolution(row, false);
  CHECK(row.resolution == "RESOLVED-INTERIM");
  CHECK(row.resolution_information ==
        "moves a doubling: 0.5 % over E_cons and 0.222 % over E_raw");
  CHECK(std::abs(row.per_doubling - 0.5) < 1e-9);
}

TEST_CASE(
    "IdentificationV2 resolution: THE SERVED SET'S BOUND BY ITS PIECES (ruling CN-R42 "
    "(iii)): a re-cut between two long runs is bounded by its piece's own record, "
    "not the whole key; a whole owner record entering; records of opposite sign",
    "[identificationv2][Serial]")
{
  using namespace review1;
  // Between two long runs (0.1 J served and thin each), the middle run [4.9, 5.1] (1e-6 J
  // served and thin) leaves at the level.
  const auto A =
      SetOf({{1, 0.0, 4.9, 0.1, 0.1}, {1, 4.9, 5.1, 1e-6, 1e-6}, {1, 5.1, 10.0, 0.1, 0.1}},
            {}, 1.0);
  const auto B = SetOf({{1, 0.0, 4.9, 0.1, 0.1}, {1, 5.1, 10.0, 0.1, 0.1}}, {}, 1.0);
  const auto recut = CompareServedSets(*A, *B);
  CHECK_FALSE(recut.same);
  CHECK(std::abs(recut.left_um - 0.2) < 1e-12);
  CHECK(recut.entered_um == 0.0);
  // The piece (4.9, 5.1) that left overlaps the middle run alone (the long runs end at its
  // ends): 2e-6 J, not the key whole (0.8 J at both levels).
  CHECK(std::abs(recut.bound[0] - 2e-6) < 1e-18);
  const auto lv = [](int it, double n, double p, std::shared_ptr<const ServedSetRecord> s)
  {
    ResolutionLevel l = L(it, n, p, p, 4.0 / it);
    l.served_set = s, l.served_digest = s->digest, l.type = 0;
    return l;
  };
  // The value the same over a doubling, E_cons 1 J: the term 2e-4 %: SETTLED, named.
  const auto r =
      ReadResolution(lv(2, 2000, 1.0, B), {lv(1, 1000, 1.0, A)}, "Electrostatic", false);
  CHECK(r.settled);
  CHECK(std::abs(r.served_term - 2e-4) < 1e-15);
  CHECK(r.information.rfind("SERVED-SET-HELD: ", 0) == 0);
  // A whole owner record entering (served 3e-3, thin -1e-3): |served| + |thin| = 4e-3 J.
  const auto none = SetOf({}, {}, 1.0);
  const auto entering = CompareServedSets(
      *none, *SetOf({}, {{9, ServedBy::kStoredModel, "", 3e-3, -1e-3}}, 1.0));
  CHECK(entering.owners_changed);
  CHECK(std::abs(entering.bound[0] - 4e-3) < 1e-17);
  // Records of opposite sign leave: (+1e-3, -1e-3) and (-5e-4, +5e-4): the max form (1e-3
  // + 5e-4) would not bound their served - thin (2e-3 + 1e-3); the sum form does.
  const auto leaving =
      CompareServedSets(*SetOf({},
                               {{9, ServedBy::kStoredModel, "", 1e-3, -1e-3},
                                {10, ServedBy::kStoredModel, "", -5e-4, 5e-4}},
                               1.0),
                        *none);
  CHECK(std::abs(leaving.bound[0] - 3e-3) < 1e-17);
}

TEST_CASE("IdentificationV2 resolution: THE MOVE PLUS THE TERM (ruling CN-R42 (iii)): a "
          "move of 0.9 % and a term of 0.2 % a doubling do not settle; a move of T alone "
          "reads MOVING with the set held; a zero value with a bound: an infinite term",
          "[identificationv2][Serial]")
{
  using namespace review1;
  const auto lv = [](int it, double n, double p, std::shared_ptr<const ServedSetRecord> s)
  {
    ResolutionLevel l = L(it, n, p, p, 4.0 / it);
    l.served_set = s, l.served_digest = s->digest, l.type = 1;  // MS
    return l;
  };
  // The anchor's run [9, 10] leaves (2.018e-3 J); E_cons 1 J at both levels.
  const auto A = SetOf({{1, 0.0, 9.0, 0.1, 0.1}, {1, 9.0, 10.0, 1.009e-3, 1.009e-3}}, {},
                       1.0),
             B = SetOf({{1, 0.0, 9.0, 0.1, 0.1}}, {}, 1.0);
  // 1.0 -> 1.009 over a doubling: the move 0.9 %; the term 100 x 2.018e-3 / 1.009 = 0.2 %.
  auto r =
      ReadResolution(lv(2, 2000, 1.009, B), {lv(1, 1000, 1.0, A)}, "Electrostatic", false);
  CHECK(std::abs(r.per_doubling[0] - 0.9) < 1e-9);
  CHECK(std::abs(r.served_term - 0.2) < 1e-12);
  CHECK_FALSE(r.settled);
  CHECK(r.convergence == "MOVING: OWNERS-CHANGED");
  CHECK(r.resolution == "MARGINAL");
  CHECK(r.information.rfind("OWNERS-CHANGED: ", 0) == 0);
  CHECK(r.information.find("the move 0.9 % plus the served set's term 0.2 % a doubling "
                           "against T 1 %") != std::string::npos);
  // The same move with the same set: SETTLED.
  CHECK(ReadResolution(lv(2, 2000, 1.009, A), {lv(1, 1000, 1.0, A)}, "Electrostatic", false)
            .settled);
  // A move of 2 % with the term 0.198 %: plain MOVING (the move kept it), the set held.
  r = ReadResolution(lv(2, 2000, 1.02, B), {lv(1, 1000, 1.0, A)}, "Electrostatic", false);
  CHECK(r.convergence == "MOVING");
  CHECK(r.information.rfind("SERVED-SET-HELD: ", 0) == 0);
  // A zero value at the level with a non-zero bound: no division, the term infinite.
  r = ReadResolution(lv(2, 2000, 0.0, B), {lv(1, 1000, 1.0, A)}, "Electrostatic", false);
  CHECK(std::isinf(r.served_term));
  CHECK(r.convergence == "MOVING: OWNERS-CHANGED");
  // A zero value with a zero bound (the changed records weigh nothing): the term 0.
  const auto A0 = SetOf({{1, 0.0, 10.0, 0.0, 0.0}}, {}, 1.0),
             B0 = SetOf({{1, 0.0, 9.0, 0.0, 0.0}}, {}, 1.0);
  r = ReadResolution(lv(2, 2000, 0.0, B0), {lv(1, 1000, 1.0, A0)}, "Electrostatic", false);
  CHECK(r.served_term == 0.0);
  CHECK(r.convergence == "MOVING");  // the move: 100 % a doubling
}

TEST_CASE(
    "IdentificationV2 resolution: THE RE-CHECK'S SUM CASES (ruling CN-R46): the term is "
    "added to the LARGER column's move, and divided per doubling",
    "[identificationv2][Serial]")
{
  using namespace review1;
  const auto lv =
      [](int it, double n, double p0, double p1, std::shared_ptr<const ServedSetRecord> s)
  {
    ResolutionLevel l = L(it, n, p0, p1, 4.0 / it);
    l.served_set = s, l.served_digest = s->digest, l.type = 1;  // MS
    return l;
  };
  // (a) Over one doubling the columns move 0.9 and 0.5 %; the leaving run [9, 10] weighs
  // 2.018e-3 J: the term 100 x 2.018e-3 / 1.009 = 0.2 %; 0.9 + 0.2 is not below T.
  const auto A = SetOf({{1, 0.0, 9.0, 0.1, 0.1}, {1, 9.0, 10.0, 1.009e-3, 1.009e-3}}, {},
                       1.0),
             B = SetOf({{1, 0.0, 9.0, 0.1, 0.1}}, {}, 1.0);
  auto r = ReadResolution(lv(2, 2000, 1.009, 1.005, B), {lv(1, 1000, 1.0, 1.0, A)},
                          "Electrostatic", false);
  CHECK(std::abs(r.per_doubling[0] - 0.9) < 1e-9);
  CHECK(std::abs(r.per_doubling[1] - 0.5) < 1e-9);
  CHECK(std::abs(r.served_term - 0.2) < 1e-12);
  CHECK_FALSE(r.settled);
  CHECK(r.convergence == "MOVING: OWNERS-CHANGED");
  // (b) N 1000 -> 1500 (log2 1.5 = 0.585), p 1.0 -> 1.003 and a leaving run of J / U =
  // 3e-3: the move 0.513 % plus the term 0.513 % a doubling is not below T (the term not
  // divided per doubling, 0.3 %, would settle it).
  const auto C =
      SetOf({{1, 0.0, 9.0, 0.1, 0.1}, {1, 9.0, 10.0, 1.5045e-3, 1.5045e-3}}, {}, 1.0);
  r = ReadResolution(lv(2, 1500, 1.003, 1.003, B), {lv(1, 1000, 1.0, 1.0, C)},
                     "Electrostatic", false);
  CHECK(std::abs(r.per_doubling[0] - 0.3 / std::log2(1.5)) < 1e-9);
  CHECK(std::abs(r.served_term - r.per_doubling[0]) < 1e-9);
  CHECK_FALSE(r.settled);
  CHECK(r.convergence == "MOVING: OWNERS-CHANGED");
}

TEST_CASE(
    "IdentificationV2 resolution: THE RE-CHECK'S RREL (ruling CN-R46): a row not read "
    "at level 2 releases its whole history; read at level 3 against the anchor level 1 "
    "it falls back to the digests: OWNERS-CHANGED, never RESOLVED (today's word)",
    "[identificationv2][Serial]")
{
  // TODAY'S CONSERVATIVE WORD, stated: where the held record would read the set held and
  // settle, the released row reads MOVING: OWNERS-CHANGED. Freeing only the entries before
  // the anchor the unknowns give is a later item of the library code (MINORS-OWED row 208).
  using namespace review1;
  const std::vector<long long> n = {1000, 1300, 1400};
  const auto Word = [&](bool reason_at_2)
  {
    std::vector<SurfaceParticipationRow> previous;
    std::string word;
    for (int k = 1; k <= 3; k++)
    {
      // Level 3's union ends 2e-6 (> q) later; the run weighs 2e-12 J (term ~ 4e-8 %).
      const auto s = SetOf({{1, 0.0, k == 3 ? 10.0 + 2e-6 : 10.0, 1e-12, 1e-12}}, {}, 1.0);
      std::vector<SurfaceParticipationRow> rows = {
          Row(1, "SA", k, n[k - 1], 0.01, 4.5 - 0.5 * k, s)};
      if (reason_at_2 && k == 2)
      {
        rows[0].reason = "a reason not to be evaluated (the re-check's)";
      }
      rows = AddParticipationTypeTotals(rows);
      JoinParticipationLevel(rows, k > 1 ? &previous : nullptr,
                             BuiltInParticipationVerdictBars(), 2);
      for (const auto &r : rows)
      {
        if (r.type_total)
        {
          word = r.convergence + " | " + r.resolution_information.substr(0, 40);
        }
      }
      previous = std::move(rows);
    }
    return word;
  };
  const std::string held = Word(false), released = Word(true);
  INFO(held);
  INFO(released);
  CHECK(held.rfind("SETTLED", 0) == 0);
  CHECK(held.find("SERVED-SET-HELD") != std::string::npos);
  CHECK(released.rfind("MOVING: OWNERS-CHANGED", 0) == 0);
}

namespace pieces
{
// A level of one long run by hand (stretch 1 over [0, hi] um; R = 1 um): its pieces of
// places start every 10 um and serve 1e-3 J each by Type (held as its pieces when
// `pieces`; the last `last`), the record `served` J served and `thin` J thin by Type;
// E_cons and N_T 1 J.
std::shared_ptr<const ServedSetRecord>
LongRun(double hi, bool pieces, double thin = 5e-3, ServedBy by = ServedBy::kSectionOwner,
        std::size_t places = 10, std::array<double, 3> piece = {1e-3, 1e-3, 1e-3},
        double last = 1e-3, double served = 1e-2)
{
  ServingRoute route;
  route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  route.root = std::make_unique<WiringRoot>();
  route.root->R = 1.0, route.root->to_um = 1.0;
  StationRun run;
  run.stretch = 1, run.s_lo = 0.0, run.s_hi = hi;
  for (std::size_t k = 0; k < places; k++)
  {
    run.places_s.push_back(10.0 * double(k));
  }
  route.handover.Whole().runs.push_back(run);
  ServedSolve solve;
  ServedRecord r;
  r.record.field.field = 0, r.record.by = by, r.run = 0;
  r.record.served = {served, served, served}, r.record.thin = {thin, thin, thin};
  solve.records.push_back(r);
  if (pieces)
  {
    solve.places_pieces[0].assign(std::max<std::size_t>(places, 1), piece);
    solve.places_pieces[0].back() = {last, last, last};
  }
  solve.parts.emplace_back();
  solve.parts.back().totals.near_edge = {1.0, 1.0, 1.0};
  solve.parts.back().totals.consistent_total = 1.0;
  return ServedSetRecordOf(route, solve, 0, MPI_COMM_SELF);
}
}  // namespace pieces

TEST_CASE("IdentificationV2 resolution: A LONG RUN OF WHICH ONE PIECE OF PLACES CHANGES: "
          "the served set's term weighs that piece, not the whole run (a row settles that "
          "the run's whole weight kept MARGINAL); a run of one piece, a raw run and a thin "
          "energy without a served share are held whole as before",
          "[identificationv2][Serial]")
{
  using namespace review1;
  using pieces::LongRun;
  const ServedSetRecord::SectionKey key = {1, int(ServedBy::kSectionOwner), ""};
  const auto A = LongRun(100.0, true), B = LongRun(99.99, true);
  REQUIRE(A->section_runs.at(key).size() == 10);
  CHECK(A->section_runs.at(key).back().s == std::array<double, 2>{90.0, 100.0});
  CHECK(A->digest == LongRun(100.0, false)->digest);  // the unions: the same set
  // The pieces' weights (1e-3 + 5e-3 / 10 J each) add to the run's |served| + |thin|.
  double sum = 0.0;
  for (const auto &p : A->section_runs.at(key))
  {
    CHECK(std::abs(p.weight[1] - 1.5e-3) <= 1e-18);
    sum += p.weight[0];
  }
  CHECK(std::abs(sum - 1.5e-2) <= 1e-17);
  // 0.01 um left at the run's end: the anchor's last piece [90, 100] alone, 1.5e-3 J by
  // Type; held whole (no pieces recorded) the whole run's 1.5e-2 J.
  const auto c = CompareServedSets(*A, *B);
  CHECK_FALSE(c.same);
  CHECK(std::abs(c.left_um - 0.01) < 1e-12);
  const auto whole = CompareServedSets(*LongRun(100.0, false), *LongRun(99.99, false));
  for (std::size_t t = 0; t < kServedSetTypes; t++)
  {
    CHECK(std::abs(c.bound[t] - 1.5e-3) <= 1e-18);
    CHECK(std::abs(whole.bound[t] - 1.5e-2) <= 1e-17);
  }
  // The thin part by the served share: a last piece serving 2e-3 J of the record's 1e-2 J
  // holds 5e-3 x 0.2 J of the run's thin.
  const auto unequal = CompareServedSets(
      *LongRun(100.0, true, 5e-3, ServedBy::kSectionOwner, 10, {1e-3, 1e-3, 1e-3}, 2e-3),
      *LongRun(99.99, true, 5e-3, ServedBy::kSectionOwner, 10, {1e-3, 1e-3, 1e-3}, 2e-3));
  CHECK(std::abs(unequal.bound[0] - (2e-3 + 5e-3 * 0.2)) <= 1e-17);
  // THE WORD: a move of 0.5 % a doubling (1.0 -> 1.005); the term 100 x 1.5e-3 / 1.005 %:
  // SETTLED (SERVED-SET-HELD); the whole run's term 1.49 % keeps it MARGINAL.
  const auto lv = [](int it, double n, double p, std::shared_ptr<const ServedSetRecord> s)
  {
    ResolutionLevel l = L(it, n, p, p, 4.0 / it);
    l.served_set = s, l.served_digest = s->digest, l.type = 0;  // SA
    return l;
  };
  auto r =
      ReadResolution(lv(2, 2000, 1.005, B), {lv(1, 1000, 1.0, A)}, "Electrostatic", false);
  CHECK(r.settled);
  CHECK(std::abs(r.served_term - 0.15 / 1.005) < 1e-12);
  CHECK(r.information.rfind("SERVED-SET-HELD: ", 0) == 0);
  r = ReadResolution(lv(2, 2000, 1.005, LongRun(99.99, false)),
                     {lv(1, 1000, 1.0, LongRun(100.0, false))}, "Electrostatic", false);
  CHECK_FALSE(r.settled);
  CHECK(r.convergence == "MOVING: OWNERS-CHANGED");
  // Held whole, the weight as before: one piece of places; a raw run; a thin with no served
  // value to share it (the record serves 0 J).
  const ServedSetWeight w = {1e-2 + 5e-3, 1e-2 + 5e-3, 1e-2 + 5e-3}, t = {5e-3, 5e-3, 5e-3};
  for (const auto &[x, weight] :
       {std::pair{LongRun(100.0, true, 5e-3, ServedBy::kSectionOwner, 1), w},
        std::pair{LongRun(100.0, true, 5e-3, ServedBy::kRaw), w},
        std::pair{LongRun(100.0, true, 5e-3, ServedBy::kSectionOwner, 10,
                          {1e-3, 1e-3, 1e-3}, 1e-3, 0.0),
                  t}})
  {
    const auto &runs = x->section_runs.begin()->second;
    REQUIRE(runs.size() == 1);
    CHECK(runs[0].s == std::array<double, 2>{0.0, 100.0});
    CHECK(runs[0].weight == weight);
  }
}

TEST_CASE("IdentificationV2 resolution: THE CAP OF A RUN'S CHANGED PIECES: their cautious "
          "weights add at most the run's whole weight, so the term is never above the run "
          "held whole and equals it when the whole run changed",
          "[identificationv2][Serial]")
{
  using pieces::LongRun;
  const auto Empty = []
  {
    ServingRoute route;
    route.root = std::make_unique<WiringRoot>();
    route.root->R = 1.0, route.root->to_um = 1.0;
    ServedSolve solve;
    solve.parts.emplace_back().totals.near_edge = {1.0, 1.0, 1.0};
    solve.parts.back().totals.consistent_total = 1.0;
    return ServedSetRecordOf(route, solve, 0, MPI_COMM_SELF);
  };
  // Ten cautious pieces of 2e-3 J each (their sub-intervals overlap: 2e-2 J against the
  // record's 1e-2 J served): each weighs 2e-3 + 5e-3 x 0.2 = 3e-3 J, the run whole 1.5e-2
  // J.
  const auto A =
      LongRun(100.0, true, 5e-3, ServedBy::kSectionOwner, 10, {2e-3, 2e-3, 2e-3}, 2e-3);
  const auto held = LongRun(100.0, false);
  // One piece changed: 3e-3 J; six (the run cut at 40 um): 1.8e-2 J capped at 1.5e-2 J; the
  // whole run gone: 1.5e-2 J, the run held whole's to the bit.
  const std::array<std::shared_ptr<const ServedSetRecord>, 3> B = {
      LongRun(99.99, false), LongRun(40.0, false), Empty()};
  const std::array<double, 3> J = {3e-3, 1e-2 + 5e-3, 1e-2 + 5e-3};
  for (std::size_t i = 0; i < B.size(); i++)
  {
    const auto c = CompareServedSets(*A, *B[i]), whole = CompareServedSets(*held, *B[i]);
    CHECK(std::abs(c.bound[0] - J[i]) <= 1e-17);
    CHECK(c.bound[0] <= whole.bound[0]);
  }
  CHECK(CompareServedSets(*A, *Empty()).bound == CompareServedSets(*held, *Empty()).bound);
}

namespace pieces
{
// A level of split runs by hand on stretch 1 (R = 1 um): run i over [s[0], s[1]] um with
// its pieces of places from `starts`, each summing `piece` J by Type, its record `served`
// J served and `thin` J thin by Type; E_cons and N_T 1 J.
struct SplitRun
{
  std::array<double, 2> s;
  std::vector<double> starts;
  double piece, served, thin;
};
std::shared_ptr<const ServedSetRecord> SplitRuns(const std::vector<SplitRun> &runs)
{
  ServingRoute route;
  route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  route.root = std::make_unique<WiringRoot>();
  route.root->R = 1.0, route.root->to_um = 1.0;
  ServedSolve solve;
  for (std::size_t i = 0; i < runs.size(); i++)
  {
    const SplitRun &x = runs[i];
    StationRun &run = route.handover.Whole().runs.emplace_back();
    run.stretch = 1, run.s_lo = x.s[0], run.s_hi = x.s[1], run.places_s = x.starts;
    ServedRecord &r = solve.records.emplace_back();
    r.record.field.field = 0, r.record.by = ServedBy::kSectionOwner;
    r.run = static_cast<std::int64_t>(i);
    r.record.served = {x.served, x.served, x.served};
    r.record.thin = {x.thin, x.thin, x.thin};
    solve.places_pieces[i].assign(x.starts.size(), {x.piece, x.piece, x.piece});
  }
  solve.parts.emplace_back().totals.near_edge = {1.0, 1.0, 1.0};
  solve.parts.back().totals.consistent_total = 1.0;
  return ServedSetRecordOf(route, solve, 0, MPI_COMM_SELF);
}
}  // namespace pieces

TEST_CASE("IdentificationV2 resolution: TWO SPLIT RUNS OF ONE STRETCH CHANGE AT ONCE: the "
          "changed pieces of each run are capped by that run's own whole weight, not by "
          "another run's",
          "[identificationv2][Serial]")
{
  using pieces::SplitRuns;
  const ServedSetRecord::SectionKey key = {1, int(ServedBy::kSectionOwner), ""};
  // Run 0 over [0, 20] um: two pieces of 1e-3 J of its 2e-3 J served, 1e-3 J thin: each
  // weighs 1e-3 + 1e-3 x 0.5 = 1.5e-3 J, the run whole 3e-3 J. Run 1 over [30, 36] um: two
  // cautious pieces of 2e-4 J of its 2e-4 J served, 1e-4 J thin: each weighs 3e-4 J, the
  // run whole 3e-4 J.
  const auto A = SplitRuns({{{0.0, 20.0}, {0.0, 10.0}, 1e-3, 2e-3, 1e-3},
                            {{30.0, 36.0}, {30.0, 33.0}, 2e-4, 2e-4, 1e-4}});
  // The next level: run 0 cut to [0, 15] um (its piece [10, 20] changed), run 1 to [31, 35]
  // um (both its pieces changed): 7 um left.
  const auto B = SplitRuns({{{0.0, 15.0}, {0.0, 10.0}, 1e-3, 2e-3, 1e-3},
                            {{31.0, 35.0}, {31.0, 33.0}, 2e-4, 2e-4, 1e-4}});
  const auto &held = A->section_runs.at(key);
  REQUIRE(held.size() == 4);
  for (std::size_t k = 0; k < held.size(); k++)
  {
    CHECK(held[k].run == static_cast<std::int64_t>(k / 2));
    CHECK(std::abs(held[k].whole[0] - ((k < 2) ? 3e-3 : 3e-4)) <= 1e-18);
  }
  // Run 0's changed piece 1.5e-3 J under its whole; run 1's two (6e-4 J) capped at its own
  // 3e-4 J: 1.8e-3 J by Type. One cap shared by the two runs would give 3e-4 J (run 1's
  // whole) or 2.1e-3 J (run 0's).
  const auto c = CompareServedSets(*A, *B);
  CHECK_FALSE(c.same);
  CHECK(std::abs(c.left_um - 7.0) < 1e-12);
  CHECK(std::abs(c.entered_um) < 1e-12);
  for (std::size_t t = 0; t < kServedSetTypes; t++)
  {
    CHECK(std::abs(c.bound[t] - 1.8e-3) <= 1e-18);
  }
}

}  // namespace palace
