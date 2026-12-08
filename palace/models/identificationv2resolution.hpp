// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_RESOLUTION_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_RESOLUTION_HPP

#include <array>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "models/surfaceparticipationtable.hpp"

namespace palace::identv2
{

//
// THE SETTLED TEST OF IDENTIFICATION v2 (lane idv2-census; the USER's decision 2580, ruling
// CN-R5; contract addendum 1, B): under adaptive refinement a corrected value reads
// RESOLVED when it is SETTLED, else MARGINAL. SETTLED (the working definition D1w): the
// value moved by less than T % per doubling of the unknowns since the latest earlier level
// with at least G times fewer unknowns (its anchor), the anchor holding the same route and
// the same served owners and the walls' elements refined between the two levels. No
// element-size bar. A run on one fixed mesh (no earlier level) reads MARGINAL with the
// sentence kResolutionOneMeshSentence. The summary rule is unchanged: RESOLVED-INTERIM and
// MARGINAL read CHECK.
//
// THE CONSTANTS, named once, each with its basis; ALL INTERIM until re-measured on the
// product's own route (CN-R5 (4)): SETTLED and RESOLVED read -INTERIM.
//
// T (% per doubling of the unknowns), MEASURED on electrostatic runs only: six adaptive
// ladders of two windows at Orders 2, 3 and 4 on the reference route (74 SA and MS values,
// 8 of them beyond 5 % of thick): no value beyond 5 % reads SETTLED; the first SETTLED
// level of each value lies within 1.4 % of thick; later levels move by at most 0.96 point.
inline constexpr double kSettledMaxChangePerDoublingPercent = 1.0;
// G, a RULE: the old route's minimum growth of the unknowns (it acted on the ladders).
inline constexpr double kSettledMinUnknownsRatio = 1.2;
// F, a RULE: the old route's guard that the cells were refined (it never acted on the
// ladders); here read on m90_wall, the walls' h / R.
inline constexpr double kSettledMaxWallsRatio = 0.95;
// q, a RULE of the statistic: m90_wall of a row is the h / R of the first served piece, in
// ascending h / R, whose cumulative weight reaches q of the row's weight; a piece's weight
// is its served energy of the row's Type at its source.
inline constexpr double kWallsQuantile = 0.90;

// The information sentence of a row on one fixed mesh (the USER's words, ruling WR-R21).
inline constexpr const char *kResolutionOneMeshSentence =
    "resolution not evaluated: one mesh; run adaptive rounds";
// The convergence reasons this test adds to the table's (after "MOVING: "): the anchor
// holds another route or another served set (OWNERS-CHANGED), or a level's walls were not
// read (WALLS-NOT-READ: such a value never settles; ruling CN-R8 Q3).
inline constexpr const char *kResolutionOwnersChanged = "OWNERS-CHANGED";
inline constexpr const char *kResolutionWallsNotRead = "WALLS-NOT-READ";

// One level of a corrected value (a table row's key: point, excitation, interface, Type):
// its iteration and unknowns, the value in both columns (U / E_cons and U / E_raw; both
// are judged, ruling CN-R8 Q2), its walls' m90_wall (NaN: not read), and the digests of the
// level's route and of the row's served set (sha256 hex; two levels name the same owners
// only when both are equal).
struct ResolutionLevel
{
  int iteration = 0;
  double unknowns = 0.0;
  std::array<double, 2> p = {std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::quiet_NaN()};
  double m90_wall = std::numeric_limits<double>::quiet_NaN();
  std::string route_digest, served_digest;
};

// The reading of a level against its earlier levels: the anchor's index in the history (the
// latest earlier level with growth >= G; -1: none), g by column (NaN: not read), SETTLED,
// and the row's words: convergence (SETTLED- INTERIM, MOVING or MOVING: <why>), resolution
// (RESOLVED-INTERIM or MARGINAL) and the information sentence (the one-mesh sentence, or
// which digest changed; else empty).
struct ResolutionReading
{
  int anchor = -1;
  std::array<double, 2> per_doubling = {std::numeric_limits<double>::quiet_NaN(),
                                        std::numeric_limits<double>::quiet_NaN()};
  bool settled = false;
  std::string convergence, resolution, information;
  // The g printed in the table's per_doubling column: the larger of the two (NaN when a
  // column was not read).
  double PrintedPerDoubling() const;
};

// The table's verdict data holding this test's constants (G, F, T; interim; tested on
// electrostatic runs only; no size bar): the one place the constants enter the table's
// indicator (ComputeParticipationIndicator) and its words.
ParticipationVerdictBars SettledTestBars();

// The test at `level` from its own earlier levels `history`, oldest first (the table's
// join chain of the row), for a row of `problem` (the table's problem name).
// `first_level`: the run has no earlier level (an empty history then reads one mesh: the
// sentence; else the row had no row at the previous level: MOVING: UNMATCHED).
ResolutionReading ReadResolution(const ResolutionLevel &level,
                                 const std::vector<ResolutionLevel> &history,
                                 const std::string &problem, bool first_level);

// THE TABLE'S READING OF A ROW (JoinParticipationLevel, at each level): on a row of
// identification v2's route (version4_route) that is no box value and holds no reason not
// to be evaluated (a boxed target entry), the test on the row's level (iteration, unknowns,
// p_corrected, p_corrected_raw_total, m90 = m90_wall, the digests) against its join chain
// (row.history); it writes per_doubling (PrintedPerDoubling), convergence, resolution (a
// target row), resolution_information and resolution_read. Any other row: unchanged.
void ReadRowResolution(SurfaceParticipationRow &row, bool first_level);

struct ServingRoute;
struct ServedSolve;
// THE ROUTE DIGEST of a level (addendum A4): sha256 hex of the packed hand-over
// (PackHandOver) followed by the owners' OwnerList rows (int64, as held); two levels with
// equal digests number the same owners.
std::string RouteDigest(const ServingRoute &route);
// THE SERVED-SET DIGEST of field `field` (addendum B1): sha256 hex over the sorted (owner,
// OwnerList row, station run, cause, word) of every served record of that field. A
// placement's record carries every Type its entry stores: the digest is the field's, the
// same for each of its Types.
std::string ServedSetDigest(const ServedSolve &solve, std::int32_t field);
// palace.json SurfaceResponse.V2Serving.Resolution of a level (addendum B7): the test's
// constants, each with its basis, the tag INTERIM and the level's route digest (the level's
// iteration and unknowns are its own file's: iteration<k>/, Problem.DegreesOfFreedom).
nlohmann::json ResolutionMetadata(const std::string &route_digest);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_RESOLUTION_HPP
