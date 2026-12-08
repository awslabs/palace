// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2resolution.hpp"
#include "models/surfaceparticipationtable.hpp"
#include "models/surfaceresponsecoverage.hpp"

namespace palace
{
using namespace identv2;

namespace
{

// One field of a hand-made level (a mode or a driven sample): its table point, its
// frequency (GHz), its SA and MS values (both the raw and the corrected participation: the
// mode join's fingerprint and the settled test read the same numbers), its served set's
// digest and its lumped ports' |EPR|.
struct Field
{
  int point = 1;
  double frequency = 5.0, sa = 0.8, ms = 0.2;
  std::string served = "A";
  std::map<int, double> ports = {};
};

// The rows of one hand-made level of `problem`: two target interfaces a field (1 SA, 2 MS),
// of the new route unless `v2` is false (the old route's rows: no settled test).
std::vector<SurfaceParticipationRow> LevelRows(const char *problem, int iteration,
                                               long long unknowns, double m90,
                                               const std::vector<Field> &fields,
                                               bool v2 = true)
{
  std::vector<SurfaceParticipationRow> rows;
  for (const auto &f : fields)
  {
    for (const auto &[interface, type, p] :
         {std::tuple{1, "SA", f.sa}, std::tuple{2, "MS", f.ms}})
    {
      SurfaceParticipationRow row;
      row.problem = problem;
      row.point = f.point;
      row.frequency = f.frequency;
      row.interface = interface;
      row.type = type;
      row.iteration = iteration;
      row.unknowns = unknowns;
      row.version4_route = v2;
      row.coverage = std::string(CoverageStatusName(CoverageStatus::OK));
      row.p_raw = row.p_corrected = p;
      row.p_corrected_raw_total = 0.9 * p;
      row.m90 = m90;
      row.route_digest = "route";  // palace.json's record only: no condition
      row.served_digest = f.served;
      row.mode_ports = f.ports;
      rows.push_back(std::move(row));
    }
  }
  return rows;
}

// A level through the table's own functions (its Type totals, then the join) with the
// joins the table returns.
struct Level
{
  std::vector<SurfaceParticipationRow> rows;
  std::map<int, ParticipationModeJoin> joins;
};
Level Join(std::vector<SurfaceParticipationRow> rows, const Level *previous)
{
  Level level;
  level.rows = AddParticipationTypeTotals(rows);
  level.joins = JoinParticipationLevel(level.rows, previous ? &previous->rows : nullptr,
                                       BuiltInParticipationVerdictBars(), 2);
  return level;
}

// The whole interface row at `point` (its words are its Type total's).
const SurfaceParticipationRow &RowAt(const Level &level, int point, int interface)
{
  for (const auto &row : level.rows)
  {
    if (!row.type_total && row.point == point && row.interface == interface)
    {
      return row;
    }
  }
  throw std::logic_error("no such row in the hand-made level");
}

const std::string kResolved = "RESOLVED-INTERIM", kMarginal = "MARGINAL";

}  // namespace

TEST_CASE(
    "IdentificationV2 resolution of a Maxwell run: ONE MESH: an eigenmode or a driven "
    "row of the new route reads MARGINAL with the one-mesh sentence, summary CHECK "
    "(ruling CN-R32 Q1 (A))",
    "[identificationv2][Serial]")
{
  for (const char *problem : {"Eigenmode", "Driven"})
  {
    INFO(problem);
    const auto one = Join(LevelRows(problem, 1, 1000, 2.0, {Field{}}), nullptr);
    const auto &row = RowAt(one, 1, 1);
    CHECK(row.resolution == kMarginal);
    CHECK(row.resolution_information == kResolutionOneMeshSentence);
    CHECK(row.summary == kParticipationSummaryCheck);
  }
}

TEST_CASE("IdentificationV2 resolution of a Maxwell run: A SERVED SET NOT READ (an empty "
          "digest at the level or at its anchor) reads MOVING: SERVED-SET-NOT-READ, never "
          "the same set (ruling CN-R32)",
          "[identificationv2][Serial]")
{
  for (const char *problem : {"Electrostatic", "Eigenmode", "Driven"})
  {
    for (const auto &[anchor, level, settles] :
         {std::tuple{"A", "A", true}, std::tuple{"A", "", false},
          std::tuple{"", "A", false}, std::tuple{"", "", false}})
    {
      INFO(problem << " anchor '" << anchor << "' level '" << level << "'");
      const auto one = Join(
          LevelRows(problem, 1, 1000, 2.0, {Field{1, 5.0, 0.8, 0.2, anchor}}), nullptr);
      const auto two =
          Join(LevelRows(problem, 2, 2000, 1.5, {Field{1, 5.0, 0.8, 0.2, level}}), &one);
      const auto &row = RowAt(two, 1, 1);
      CHECK(row.resolution == (settles ? kResolved : kMarginal));
      CHECK(row.convergence ==
            (settles ? std::string("SETTLED-INTERIM")
                     : "MOVING: " + std::string(kResolutionServedSetNotRead)));
      CHECK(row.summary == kParticipationSummaryCheck);
      CHECK(row.resolution_information.find(',') == std::string::npos);  // a table cell
    }
  }
}

}  // namespace palace
