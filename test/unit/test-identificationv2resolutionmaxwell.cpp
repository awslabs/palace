// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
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

namespace
{

// A mode's fingerprint by hand (the table's form): its SA and MS raw participations on the
// interfaces 1 and 2 and its lumped ports' |EPR|.
ParticipationModeSignature Signature(int point, double frequency, double sa, double ms,
                                     std::map<int, double> ports = {})
{
  ParticipationModeSignature s;
  s.point = point, s.frequency = frequency;
  s.participation = {{1, sa}, {2, ms}};
  s.ports = std::move(ports);
  return s;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 resolution of a Maxwell run: THE FOLLOW STEP (FollowUnmatchedModes, "
    "ruling CN-R32 Q2 (B)): a crossing of two distinct modes refused by the rule is "
    "followed on the new route only; an ambiguous mode stays refused; the ports tell "
    "two modes of equal participations apart",
    "[identificationv2][Serial]")
{
  std::vector<SurfaceParticipationRow> v2(1), old(1);
  v2[0].version4_route = true;
  // Two distinct modes cross: the nearest previous mode is the other one.
  const std::vector<ParticipationModeSignature> before = {Signature(1, 5.00, 0.8, 0.2),
                                                          Signature(2, 5.10, 0.2, 0.8)},
                                                after = {Signature(1, 5.02, 0.2, 0.8),
                                                         Signature(2, 5.12, 0.8, 0.2)};
  const auto rule = MatchParticipationModes(before, after);
  CHECK(!rule.at(1).joined);
  CHECK(!rule.at(2).joined);
  auto followed = rule;
  FollowUnmatchedModes(followed, before, after, v2);
  for (const auto &[point, nearest] : {std::pair{1, 2}, std::pair{2, 1}})
  {
    INFO("mode " << point);
    CHECK(followed.at(point).joined);
    CHECK(followed.at(point).nearest == nearest);
    CHECK(followed.at(point).failed.empty());
    CHECK(followed.at(point).overlap >= kParticipationModeMinOverlap);
  }
  auto kept = rule;  // the old route's table: its rule alone
  FollowUnmatchedModes(kept, before, after, old);
  for (int point : {1, 2})
  {
    CHECK(!kept.at(point).joined);
    CHECK(kept.at(point).nearest == rule.at(point).nearest);
    CHECK(kept.at(point).failed == rule.at(point).failed);
  }
  // Two same-field modes closer than the ambiguity window: refused by the rule, and the
  // follow step does not take a mode whose fingerprint passes with two previous modes.
  const std::vector<ParticipationModeSignature> near = {Signature(1, 5.000, 0.8, 0.2),
                                                        Signature(2, 5.001, 0.79, 0.21)},
                                                near2 = {Signature(1, 5.0004, 0.8, 0.2),
                                                         Signature(2, 5.0015, 0.79, 0.21)};
  auto ambiguous = MatchParticipationModes(near, near2);
  CHECK(ambiguous.at(1).failed == "not unique");
  FollowUnmatchedModes(ambiguous, near, near2, v2);
  CHECK(!ambiguous.at(1).joined);
  // Equal participations, different ports (E-14): the ports alone tell the crossing apart.
  const std::map<int, double> qubit = {{7, 0.9}}, resonator = {{7, 0.01}};
  const std::vector<ParticipationModeSignature> ported = {Signature(1, 5.00, 0.5, 0.5,
                                                                    qubit),
                                                          Signature(2, 5.10, 0.5, 0.5,
                                                                    resonator)},
                                                ported2 = {
                                                    Signature(1, 5.02, 0.5, 0.5, resonator),
                                                    Signature(2, 5.12, 0.5, 0.5, qubit)};
  auto by_ports = MatchParticipationModes(ported, ported2);
  FollowUnmatchedModes(by_ports, ported, ported2, v2);
  CHECK(by_ports.at(1).joined);
  CHECK(by_ports.at(1).nearest == 2);
  CHECK(by_ports.at(2).nearest == 1);
  // Without the ports the two are one field and the rule itself joins each to the other
  // mode: THE STATED LIMIT (CN-R32), read as a jump unless the two values agree.
  const std::vector<ParticipationModeSignature> bare = {Signature(1, 5.00, 0.5, 0.5),
                                                        Signature(2, 5.10, 0.5, 0.5)},
                                                bare2 = {Signature(1, 5.02, 0.5, 0.5),
                                                         Signature(2, 5.12, 0.5, 0.5)};
  const auto wrong = MatchParticipationModes(bare, bare2);
  CHECK(wrong.at(1).joined);
  CHECK(wrong.at(1).nearest == 1);  // the frequency's nearest, whichever mode it is
}

}  // namespace palace
