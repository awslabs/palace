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
    CHECK(!followed.at(point).failed.empty());  // the rule's reason, kept (printed)
    CHECK(followed.at(point).failed == rule.at(point).failed);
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
  // A mode midway between two same-field previous modes that no mode joined: its
  // fingerprint passes with both, so it stays refused (the rule refuses it at the half
  // gap).
  const std::vector<ParticipationModeSignature> pair = {Signature(1, 5.00, 0.8, 0.2),
                                                        Signature(2, 5.50, 0.8, 0.2)},
                                                mid = {Signature(1, 5.25, 0.8, 0.2)};
  auto between = MatchParticipationModes(pair, mid);
  CHECK(!between.at(1).joined);
  FollowUnmatchedModes(between, pair, mid, v2);
  CHECK(!between.at(1).joined);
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

TEST_CASE("IdentificationV2 resolution of a Maxwell run: THROUGH THE TABLE "
          "(JoinParticipationLevel): eigenmode rows follow their modes, each mode read "
          "against its own served set; a crossing followed on the new route and refused on "
          "the old; a mode that enters reads MOVING: UNMATCHED (ruling CN-R32)",
          "[identificationv2][Serial]")
{
  // Two modes keep their order; mode 2's served set changes, mode 1's does not.
  const auto one =
      Join(LevelRows("Eigenmode", 1, 1000, 2.0,
                     {Field{1, 5.00, 0.8, 0.2, "A1"}, Field{2, 6.00, 0.2, 0.8, "B1"}}),
           nullptr);
  const auto two = Join(LevelRows("Eigenmode", 2, 2000, 1.5,
                                  {Field{1, 5.02, 0.8008, 0.2002, "A1"},
                                   Field{2, 6.03, 0.2002, 0.8008, "B2"}}),
                        &one);
  CHECK((two.joins.at(1).joined && two.joins.at(1).nearest == 1));
  CHECK((two.joins.at(2).joined && two.joins.at(2).nearest == 2));
  REQUIRE(RowAt(two, 1, 1).history.size() == 1);
  CHECK(RowAt(two, 1, 1).history[0].p == 0.8);
  CHECK(RowAt(two, 1, 1).resolution == kResolved);
  CHECK(RowAt(two, 2, 1).convergence == "MOVING: " + std::string(kResolutionOwnersChanged));
  CHECK(RowAt(two, 2, 1).resolution == kMarginal);
  // Two distinct modes cross: the new route's rows follow their modes (each its own value
  // and served set); the old route's are refused by the rule, its joins the rule's alone.
  for (const bool v2 : {true, false})
  {
    INFO((v2 ? "the new route" : "the old route"));
    // A crossing within a small gap (5.000 / 5.004 GHz): each frequency moves by at most
    // 0.1 % a doubling, so the followed rows may settle (CN-R37 reads the frequency).
    const std::vector<Field> before = {Field{1, 5.000, 0.8, 0.2, "A"},
                                       Field{2, 5.004, 0.2, 0.8, "B"}},
                             after = {Field{1, 5.001, 0.2002, 0.8008, "B"},
                                      Field{2, 5.005, 0.8008, 0.2002, "A"}};
    const auto first = Join(LevelRows("Eigenmode", 1, 1000, 2.0, before, v2), nullptr);
    const auto second = Join(LevelRows("Eigenmode", 2, 2000, 1.5, after, v2), &first);
    if (v2)
    {
      CHECK(second.joins.at(1).nearest == 2);
      CHECK(second.joins.at(2).nearest == 1);
      CHECK(RowAt(second, 1, 1).history.at(0).p == 0.2);  // mode B's own SA
      CHECK(RowAt(second, 2, 1).history.at(0).p == 0.8);  // mode A's own SA
      CHECK(RowAt(second, 1, 1).resolution == kResolved);
      CHECK(RowAt(second, 2, 2).resolution == kResolved);
      continue;
    }
    ParticipationModeSignature a, b, c, d;  // the old route's rule on the same fingerprints
    a.point = 1, a.frequency = 5.000, a.participation = {{1, 0.8}, {2, 0.2}};
    b.point = 2, b.frequency = 5.004, b.participation = {{1, 0.2}, {2, 0.8}};
    c.point = 1, c.frequency = 5.001, c.participation = {{1, 0.2002}, {2, 0.8008}};
    d.point = 2, d.frequency = 5.005, d.participation = {{1, 0.8008}, {2, 0.2002}};
    const auto rule = MatchParticipationModes({a, b}, {c, d});
    for (int point : {1, 2})
    {
      CHECK(!second.joins.at(point).joined);
      CHECK(second.joins.at(point).nearest == rule.at(point).nearest);
      CHECK(second.joins.at(point).failed == rule.at(point).failed);
      CHECK(second.joins.at(point).overlap == rule.at(point).overlap);
      CHECK(RowAt(second, point, 1).history.empty());
      CHECK(RowAt(second, point, 1).convergence == "MOVING: UNMATCHED");
    }
  }
  // A mode enters below at level 2 (the points shift by one): the old modes follow by
  // frequency; the new one is refused and reads MOVING: UNMATCHED, MARGINAL.
  const auto entered =
      Join(LevelRows("Eigenmode", 2, 2000, 1.5,
                     {Field{1, 4.50, 0.5, 0.5, "C"}, Field{2, 5.01, 0.8008, 0.2002, "A1"},
                      Field{3, 6.01, 0.2002, 0.8008, "B1"}}),
           &one);
  CHECK(!entered.joins.at(1).joined);
  CHECK(entered.joins.at(2).nearest == 1);
  CHECK(entered.joins.at(3).nearest == 2);
  CHECK(RowAt(entered, 1, 1).convergence == "MOVING: UNMATCHED");
  CHECK(RowAt(entered, 1, 1).resolution == kMarginal);
  CHECK(RowAt(entered, 2, 1).resolution == kResolved);
  CHECK(RowAt(entered, 3, 2).history.at(0).p == 0.8);  // mode B's own MS
}

TEST_CASE(
    "IdentificationV2 resolution of a Maxwell run: THROUGH THE TABLE, driven rows follow "
    "their samples by (point, frequency) exactly; a sample moved by 1e-9 reads MOVING: "
    "UNMATCHED (ruling CN-R32 Q4 (A))",
    "[identificationv2][Serial]")
{
  const auto Samples = [](double second)
  {
    return std::vector<Field>{Field{1, 100.0, 0.8, 0.2, "S1"},
                              Field{2, second, 0.7, 0.3, "S2"}};
  };
  const auto one = Join(LevelRows("Driven", 1, 1000, 2.0, Samples(200.0)), nullptr);
  const auto two = Join(LevelRows("Driven", 2, 2000, 1.5, Samples(200.0)), &one);
  const auto three =
      Join(LevelRows("Driven", 3, 4000, 1.1, Samples(200.0 * (1.0 + 1e-9))), &two);
  for (int point : {1, 2})
  {
    CHECK(RowAt(two, point, 1).resolution == kResolved);
  }
  CHECK(RowAt(three, 1, 1).history.size() == 2);
  CHECK(RowAt(three, 1, 1).resolution == kResolved);
  CHECK(RowAt(three, 2, 1).history.empty());
  CHECK(RowAt(three, 2, 1).convergence == "MOVING: UNMATCHED");
  CHECK(RowAt(three, 2, 1).resolution == kMarginal);
}

// THE REVIEW'S CASES R2-1, R2-10 AND R2-11 (the fresh review of package 2, reviewer gen509:
// lanes/idv2-census/review-battery2/cases/test-review2-modepairing.cpp, sha256
// e2fa63105db50836398c46d643e8a5afabbf7d6014a6db4fe4bc61096bc7ffa8), copied with their
// helpers; R2-1 and R2-11 changed from the review's probes to the ruled reading (CN-R37
// (1)): the join stays, the row reads MOVING: FREQUENCY, never RESOLVED.
namespace review2
{
// A mode: point, frequency, SA and MS (raw = corrected), served digest.
struct Q
{
  int point;
  double f, sa, ms;
  std::string served = "S";
};
using Rows = std::vector<SurfaceParticipationRow>;
Rows Make(int it, long long n, double m90, const std::vector<Q> &qs, bool v2 = true)
{
  Rows rows;
  for (const auto &q : qs)
  {
    for (int i : {1, 2})
    {
      SurfaceParticipationRow r;
      r.problem = "Eigenmode", r.point = q.point, r.frequency = q.f, r.interface = i;
      r.type = (i == 1) ? "SA" : "MS", r.iteration = it, r.unknowns = n;
      r.version4_route = v2,
      r.coverage = std::string(CoverageStatusName(CoverageStatus::OK));
      r.p_raw = r.p_corrected = (i == 1) ? q.sa : q.ms;
      r.p_corrected_raw_total = 0.9 * r.p_raw, r.m90 = m90, r.route_digest = "route";
      r.served_digest = q.served;
      rows.push_back(r);
    }
  }
  return rows;
}
struct Lv
{
  Rows rows;
  std::map<int, ParticipationModeJoin> joins;
};
Lv Next(const Rows &rows, const Lv *prev)
{
  Lv l;
  l.rows = AddParticipationTypeTotals(rows);
  l.joins = JoinParticipationLevel(l.rows, prev ? &prev->rows : nullptr,
                                   BuiltInParticipationVerdictBars(), 2);
  return l;
}
const SurfaceParticipationRow &At(const Lv &l, int point, int i)
{
  for (const auto &r : l.rows)
  {
    if (!r.type_total && r.point == point && r.interface == i)
    {
      return r;
    }
  }
  throw std::logic_error("no such row in the hand-made level");
}
bool Resolved(const SurfaceParticipationRow &r)
{
  return r.resolution.rfind("RESOLVED", 0) == 0;
}
const std::vector<Q> kAB = {{1, 5.0, 0.8, 0.2}, {2, 6.0, 0.2, 0.8}};
const std::string kFrequencyMoving = "MOVING: " + std::string(kResolutionFrequencyMoved);
}  // namespace review2

TEST_CASE(
    "IdentificationV2 resolution of a Maxwell run: THE REVIEW'S R2-1 (ruling CN-R37): a "
    "mode that enters 3 GHz away is followed to one that left and reads MOVING: "
    "FREQUENCY, never RESOLVED; the join printed as followed; the old route refuses it",
    "[identificationv2][Serial]")
{
  using namespace review2;
  for (const bool v2 : {true, false})
  {
    INFO((v2 ? "new route" : "old route"));
    const auto one = Next(Make(1, 1000, 2.0, kAB, v2), nullptr);
    const auto two =
        Next(Make(2, 2000, 1.5, {{1, 5.01, 0.8008, 0.2002}, {2, 9.0, 0.2002, 0.8008}}, v2),
             &one);
    CHECK(two.joins.at(1).joined);
    CHECK(two.joins.at(2).joined ==
          v2);  // followed on the new route (option (b) not taken)
    CHECK(!Resolved(At(two, 2, 1)));
    CHECK(!Resolved(At(two, 2, 2)));
    if (v2)
    {
      CHECK(At(two, 2, 1).convergence == kFrequencyMoving);
      CHECK(At(two, 1, 1).resolution == kResolved);  // A: 5 -> 5.01 GHz, 0.2 % a doubling
      const auto block = ParticipationLogBlock(
          two.rows, 2, 2000, 1000, BuiltInParticipationVerdictBars(), 2, two.joins);
      CHECK(block.find(" mode 2 <- mode 2 of iteration 1: 6 -> 9 GHz") !=
            std::string::npos);
      CHECK(block.find(
                "(followed by fingerprint; the rule: gap not below half the spacing)") !=
            std::string::npos);
    }
  }
}

TEST_CASE("IdentificationV2 resolution of a Maxwell run: THE REVIEW'S R2-10: two new modes "
          "far from one that left both pass with it: both stay refused",
          "[identificationv2][Serial]")
{
  using namespace review2;
  const auto one = Next(Make(1, 1000, 2.0, kAB), nullptr);
  const auto two = Next(
      Make(2, 2000, 1.5,
           {{1, 5.01, 0.8008, 0.2002}, {2, 7.0, 0.2002, 0.8008}, {3, 8.0, 0.22, 0.78}}),
      &one);
  CHECK(two.joins.at(1).joined);
  for (int p : {2, 3})
  {
    INFO("mode " << p);
    CHECK(!two.joins.at(p).joined);
    CHECK(At(two, p, 1).convergence == "MOVING: UNMATCHED");
  }
}

TEST_CASE(
    "IdentificationV2 resolution of a Maxwell run: THE REVIEW'S R2-11 (ruling CN-R37): "
    "one mode a level, joined 6 -> 9 GHz by the rule, reads MOVING: FREQUENCY, never "
    "RESOLVED",
    "[identificationv2][Serial]")
{
  using namespace review2;
  const auto one = Next(Make(1, 1000, 2.0, {{1, 6.0, 0.2, 0.8}}), nullptr);
  const auto two = Next(Make(2, 2000, 1.5, {{1, 9.0, 0.2002, 0.8008}}), &one);
  CHECK(two.joins.at(1).joined);  // the rule's own: one mode a level has no gap test
  CHECK(two.joins.at(1).failed.empty());
  for (int i : {1, 2})
  {
    CHECK(At(two, 1, i).convergence == kFrequencyMoving);
    CHECK(!Resolved(At(two, 1, i)));
    CHECK(At(two, 1, i).resolution_information ==
          "FREQUENCY: the mode's frequency moved 50 % a doubling since iteration 1 (6 -> 9 "
          "GHz)");
  }
}

namespace
{

TEST_CASE(
    "IdentificationV2 resolution of a Maxwell run: THE RE-CHECK'S RF1 (ruling CN-R46): "
    "a frequency drift just under the bar settles; just over reads MOVING: FREQUENCY "
    "(one mode a level, values and served set unchanged)",
    "[identificationv2][Serial]")
{
  for (const auto &[f2, word] :
       {std::pair{5.0495, kResolved}, std::pair{5.0505, kMarginal}})
  {
    const Level l1 = Join(LevelRows("Eigenmode", 1, 1000, 4.0, {Field{1, 5.0}}), nullptr);
    const Level l2 = Join(LevelRows("Eigenmode", 2, 2000, 3.0, {Field{1, f2}}), &l1);
    for (int interface : {1, 2})
    {
      INFO("f2 " << f2 << " interface " << interface);
      const auto &row = RowAt(l2, 1, interface);
      CHECK(row.resolution == word);
      CHECK((row.convergence == "MOVING: FREQUENCY") == (word == kMarginal));
    }
  }
}

TEST_CASE(
    "IdentificationV2 resolution of a Maxwell run: THE RE-CHECK'S RF2 (ruling CN-R46): "
    "a jump BEFORE the anchor is not read; a jump between the anchor and the level "
    "reads MOVING: FREQUENCY",
    "[identificationv2][Serial]")
{
  for (const auto &[n3, f3, word] :
       {std::tuple{4000LL, 9.01, kResolved}, std::tuple{2200LL, 9.01, kMarginal}})
  {
    INFO("N3 " << n3);
    const Level l1 = Join(LevelRows("Eigenmode", 1, 1000, 4.0, {Field{1, 6.0}}), nullptr);
    const Level l2 = Join(LevelRows("Eigenmode", 2, 2000, 3.0, {Field{1, 9.0}}), &l1);
    CHECK(RowAt(l2, 1, 1).convergence == "MOVING: FREQUENCY");  // the jump: 6 -> 9 GHz
    const Level l3 = Join(LevelRows("Eigenmode", 3, n3, 2.0, {Field{1, f3}}), &l2);
    const auto &row = RowAt(l3, 1, 1);
    // The anchor is L2 at 4000 unknowns (9 -> 9.01 GHz), L1 at 2200 (6 -> 9.01 GHz).
    CHECK(row.resolution == word);
    CHECK((row.convergence == "MOVING: FREQUENCY") == (word == kMarginal));
  }
}

}  // namespace

}  // namespace palace
