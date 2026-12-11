// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_RESOLUTION_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_RESOLUTION_HPP

#include <array>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>
#include <mpi.h>
#include <nlohmann/json.hpp>
#include "models/surfaceparticipationtable.hpp"

namespace palace::identv2
{

//
// THE SETTLED TEST OF IDENTIFICATION v2 (the USER's decision 2580, ruling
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
// The note in a boxed row's information cell (ruling CN-R23): its m90_wall is its Type's
// over the whole device (RowWallsM90), never the box's own. No comma: the table's cells are
// written unquoted.
inline constexpr const char *kResolutionBoxWallsNote =
    "walls h/R m90: the Type's over the whole device (not the box's own)";
// The convergence reasons this test adds to the table's (after "MOVING: "): the anchor
// holds another served set (OWNERS-CHANGED: ServedSetRecord), a level's walls were not
// read (WALLS-NOT-READ: such a value never settles; ruling CN-R8 Q3), or the served set of
// the level or of its anchor was not read (SERVED-SET-NOT-READ: an empty digest is never
// the same set; ruling CN-R32), or an eigenmode row's own frequency moved by T or more a
// doubling since the anchor (FREQUENCY: ruling CN-R37; read first: the history may be
// another mode's).
inline constexpr const char *kResolutionOwnersChanged = "OWNERS-CHANGED";
inline constexpr const char *kResolutionFrequencyMoved = "FREQUENCY";
inline constexpr const char *kResolutionWallsNotRead = "WALLS-NOT-READ";
inline constexpr const char *kResolutionServedSetNotRead = "SERVED-SET-NOT-READ";

// q, a RULE of the held record (ruling CN-R19): two interval ends of a served set are the
// same when they differ by at most q R: far above the round-off of a refined chain's
// arclength (8.1e-14 measured between two levels of an adaptive ladder) and far below a
// mesh edge.
inline constexpr double kServedSetEndToleranceR = 1e-6;

// THE SERVED SET'S BOUND (ruling CN-R42 Q1 (A); derived, no constant): where two levels'
// served sets differ, the change of a row's value is bounded by the changed pieces' own
// records, J by Type: the owner records entering or leaving whole, and per changed section
// key the held pieces of the runs (of both levels; a run's pieces of places, each with its
// own weight: ServedSetRecord) overlapping a piece of its union that entered or left, the
// pieces longer than q_s; a record or a run's piece weighs |served| + |thin| of the Type
// (the records are signed: the sum bounds a record's served - thin). TWO PROPERTIES OF A
// RUN'S PIECES: (i) a piece's served part is counted cautiously, never below its own
// stations (the whole station sum of every sub-interval it overlaps: PlacesPieceSums);
// (ii) the changed pieces of one run add at most the run's whole weight, so the term is
// never above the run held whole and equals it when the whole run changed. Its term, 100 J
// / |U| / log2(N / N_anchor) (U = p x E_cons, the row's corrected energy at the level), is
// ADDED to the row's move a doubling against the same bar T (the word names the term that
// kept a row).
// WHERE IT IS NOT A BOUND (the narrow re-check; ruling CN-R46): (1) a serving change that
// keeps the owner keys and the unions (a new answer under its key; a re-partition of runs
// inside an unchanged union) shows in the move only; (2) pieces within q R have no record;
// (3) E_cons moves with the changed pieces' cell mismatch, which is not in J (the E_raw
// column has no such move); (4) a run's piece holds its run's thin energy by its served
// share, not from the piece's own cells: a bound of the piece's own thin only where the two
// are in proportion along the run (the cautious served sum makes that share larger). A
// BOXED ROW (ruling CN-R43 (a)): its term is the whole run's bound over the box's own
// value, so a change far from the box can only hold it MARGINAL.
inline constexpr const char *kResolutionServedSetHeld = "SERVED-SET-HELD";
inline constexpr std::size_t kServedSetTypes =
    3;  // SA, MS, MA (the serving's kServedTypes)
using ServedSetWeight = std::array<double, kServedSetTypes>;

// THE SERVED SET'S HELD RECORD of one level and field part (ruling CN-R19): the served
// owner records without a station run by (owner id, OwnerList row, tier, cause, word), and
// per (stretch, cause, word) the union of the served station runs' arclength intervals
// [s_lo, s_hi] (the hand-over's units), ascending and disjoint; the run partition, the run
// indices and the runs' model answers are left out of its digest. Beside it, for the bound
// (ruling CN-R42): each owner record's and each served run's weight by Type, |served| +
// |thin| of its records, the runs as served (by key, unmerged), a run of two pieces of
// places or more held as its pieces (each [start, end] with its own weight:
// ServedSetRecordOf), N_T and E_cons of the part. q_s = q R and to_um (um a unit) in the
// hand-over's units; digest = sha256 hex of the owners and the unions (the rows'
// served_digest).
struct ServedSetRun
{
  std::array<double, 2> s{};  // [s_lo, s_hi], or a piece's [start, end]
  ServedSetWeight weight{};
  // A run held as its pieces: each piece's run index (-1: a run held whole) and the run's
  // whole weight, which its changed pieces together never exceed (CompareServedSets).
  std::int64_t run = -1;
  ServedSetWeight whole{};
};
struct ServedSetRecord
{
  using OwnerKey = std::tuple<std::int64_t, std::int64_t, int, int, std::string>;
  using SectionKey = std::tuple<std::int32_t, int, std::string>;
  std::vector<OwnerKey> owners;  // sorted
  std::map<SectionKey, std::vector<std::array<double, 2>>> sections;
  std::map<OwnerKey, ServedSetWeight> owner_weight;
  std::map<SectionKey, std::vector<ServedSetRun>> section_runs;
  ServedSetWeight near_edge{};    // the field part's N_T by Type
  double consistent_total = 0.0;  // the field part's E_cons
  double q_s = 0.0, to_um = 1.0;
  std::string digest;
  std::size_t Intervals() const;
  std::size_t Bytes() const;
};

// Two levels' served sets (the anchor's, then the level read's): the same when the owner
// records are equal and every union holds as many intervals, each end within q_s; else
// the served section length that entered (in the level's union, not the anchor's) and that
// left, beside the level's whole served section length (um), and the bound (J by Type: the
// changed pieces' own records at both levels, ruling CN-R42).
struct ServedSetChange
{
  bool same = true, owners_changed = false;
  double entered_um = 0.0, left_um = 0.0, served_um = 0.0;
  ServedSetWeight bound{};
};
ServedSetChange CompareServedSets(const ServedSetRecord &anchor,
                                  const ServedSetRecord &level);

// One level of a corrected value (a table row's key: point, excitation, interface, Type):
// its iteration and unknowns, the value in both columns (U / E_cons and U / E_raw; both
// are judged, ruling CN-R8 Q2), its walls' m90_wall (NaN: not read), the digest of the
// row's served set and its held record (ruling CN-R19: two levels hold the same served set
// when CompareServedSets reads their records the same; where a record was released or never
// held, when the digests are equal). The route's digest is palace.json's record only.
struct ResolutionLevel
{
  int iteration = 0;
  double unknowns = 0.0;
  std::array<double, 2> p = {std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::quiet_NaN()};
  double m90_wall = std::numeric_limits<double>::quiet_NaN();
  std::string served_digest;
  std::shared_ptr<const ServedSetRecord> served_set;
  int type = -1;  // the row's Type (0 SA, 1 MS, 2 MA; -1: none: no bound, CN-R42)
  // An eigenmode row's mode frequency (GHz; ruling CN-R37); NaN: not read (any other row).
  double frequency = std::numeric_limits<double>::quiet_NaN();
};

// A Type's index in the held record's weights: 0 SA, 1 MS, 2 MA, -1 any other name.
int ServedSetTypeOf(const std::string &type);

// The reading of a level against its earlier levels: the anchor's index in the history (the
// latest earlier level with growth >= G; -1: none), g by column (NaN: not read), SETTLED,
// and the row's words: convergence (SETTLED- INTERIM, MOVING or MOVING: <why>), resolution
// (RESOLVED-INTERIM or MARGINAL) and the information sentence (the one-mesh sentence, or
// how the served set changed: the section length that entered and left, the bound's term
// beside the move; else empty).
struct ResolutionReading
{
  int anchor = -1;
  std::array<double, 2> per_doubling = {std::numeric_limits<double>::quiet_NaN(),
                                        std::numeric_limits<double>::quiet_NaN()};
  // The served-set bound's term, % a doubling (ruling CN-R42): 0 when the set is the same;
  // infinite for a non-zero bound on a zero value or a row of no Type.
  double served_term = 0.0;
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
// sentence; else the row had no row at the previous level: MOVING: UNMATCHED). With an
// anchor, an eigenmode row's frequency (finite at the level and the anchor) is read first:
// 100 |f / f_j - 1| / log2(N / N_j) not below T reads MOVING: FREQUENCY (CN-R37). Then a
// served set that changed (CompareServedSets) adds its bound's term (ruling CN-R42): the
// term alone not below T reads MOVING: OWNERS-CHANGED; a move not below T, MOVING; the
// move plus the term not below T in a column, MOVING: OWNERS-CHANGED; else the value may
// settle, its information SERVED-SET-HELD with both terms.
ResolutionReading ReadResolution(const ResolutionLevel &level,
                                 const std::vector<ResolutionLevel> &history,
                                 const std::string &problem, bool first_level);

// THE TABLE'S READING OF A ROW (JoinParticipationLevel, at each level): on a row of
// identification v2's route (version4_route) that holds no reason not to be evaluated and
// is a whole row or a boxed target row (ruling CN-R23: its own values and its own join
// chain by the row's key, the whole run's held served-set record: the stricter reading; its
// information carries kResolutionBoxWallsNote), the test on the row's level (iteration,
// unknowns, p_corrected, p_corrected_raw_total, m90 = m90_wall, the digests) against its
// join chain (row.history); it writes per_doubling (PrintedPerDoubling), convergence,
// resolution (a target row), resolution_information and resolution_read. A target row with
// a reason: NOT-EVALUATED. Any other row: unchanged.
void ReadRowResolution(SurfaceParticipationRow &row, bool first_level);

// THE FOLLOW STEP OF AN EIGENMODE JOIN ON THE NEW ROUTE (ruling CN-R32 Q2 (B); addendum 2
// s.2), after MatchParticipationModes, on a table holding a row of the new route
// (version4_route; any other table's joins are left as they are): a current mode the rule
// left unjoined joins the previous mode j that no mode joined when its fingerprint passes
// (the table's own overlap at least kParticipationModeMinOverlap) with j alone among the
// previous modes and j's passes with it alone among the current modes; else it stays
// refused. A join the rule made is never changed; no constant of its own; a followed join
// keeps the rule's reason in `failed` (printed beside it). It follows a crossing of two
// distinct modes. ITS LIMITS (the review of package 2): an entering and a leaving mode
// whose fingerprints pass with each other alone are joined at ANY frequency, and the rule
// joins one mode a level at any frequency; two same-field modes that cross within half a
// gap can be joined wrongly by the rule itself (CN-R32). Such a join reads a jump unless
// the frequency (CN-R37), both values and the served sets all agree.
void FollowUnmatchedModes(std::map<int, ParticipationModeJoin> &joins,
                          const std::vector<ParticipationModeSignature> &previous,
                          const std::vector<ParticipationModeSignature> &current,
                          const std::vector<SurfaceParticipationRow> &rows);

struct ServingRoute;
struct ServedSolve;
// THE ROUTE DIGEST of a level (addendum A4): sha256 hex of the packed hand-over
// (PackHandOver) followed by the owners' OwnerList rows (int64, as held): palace.json's
// record of the level only, no condition of the test (its run ends are doubles a refinement
// rounds: ruling CN-R19).
std::string RouteDigest(const ServingRoute &route);
// THE SERVED SET'S HELD RECORD of field `field` (ServedSetRecord; on the root, from the
// level's hand-over runs and the root's handed owners' tiers), its size (records,
// intervals, held pieces, bytes) printed in the level's stage line. A placement's record
// carries every Type its entry stores: the record is the field's, the same for each of its
// Types. A served run's record with its pieces of places in solve.places_pieces is held as
// those pieces (their cautious served sums; the record's thin by each piece's served sum
// over the record's served value; each with the run's whole weight, its cap); it is held
// whole (as one piece) where it has one piece, is raw, or a Type's thin has no served value
// to share it.
std::shared_ptr<const ServedSetRecord> ServedSetRecordOf(const ServingRoute &route,
                                                         const ServedSolve &solve,
                                                         std::int32_t field, MPI_Comm comm);
// palace.json SurfaceResponse.V2Serving.Resolution of a level (addendum B7): the test's
// constants, each with its basis, the tag INTERIM and the level's route digest (the level's
// iteration and unknowns are its own file's: iteration<k>/, Problem.DegreesOfFreedom).
nlohmann::json ResolutionMetadata(const std::string &route_digest);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_RESOLUTION_HPP
