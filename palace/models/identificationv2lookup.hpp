// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_LOOKUP_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_LOOKUP_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>
#include <nlohmann/json.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2problems.hpp"

namespace palace::identv2
{

//
// Identification v2, package P6, lane P6b, commit b3 (design note version 4b, 6.1, 7.2 to
// 7.8, 7.10, 8.1 to 8.3; rulings P6-R1..R53 and ME-R41): THE LOOKUP. For an owner's problem
// it finds the served builds of the library that serve it by THE SENTENCE M, in stored
// rank, each with its reading, its placement and (3D) its group map, or it names why none
// does. Pure functions of the library and the owners on one process (the root, 7.9): no
// MPI. The distance is S0's (Within3D, Within2D, the finder), called through its interface.
//

// THE REASONS P6 HANDS (8.2; one code each, P9 words them): an owner served (SERVED), or
// why not: no representative of its kind within t (NO-MODEL); the first failing candidate
// within t in rank: stored NOT-BUILT (with its cause), refused by the reader's checks
// (STAMP, with the check), a station's WALL, K-SHORT (its record's K below the member's),
// GROUP-UNMAPPED (a group with no conductor under its unambiguous contacts); and decided
// before any search: SHEET-SIDE (its sheet's substrate side undecided), TRUNC-COND and
// OWN-COUNT (P5's owner list hands it RAW or CONDUCTORS); and INPUT-REFUSED (ruling P6-R55:
// the owner's input refused by its own checks, set by the hand-over's policy, RAW).
enum class LookupReason : std::uint8_t
{
  kServed = 0,
  kNoModel = 1,
  kNotBuilt = 2,
  kStamp = 3,
  kWall = 4,
  kKShort = 5,
  kGroupUnmapped = 6,
  kSheetSide = 7,
  kTruncCond = 8,
  kOwnCount = 9,
  kInputRefused = 10
};
std::string_view LookupReasonCode(LookupReason reason);

// THE LOOKUP'S OWN INPUT ERROR (rulings P6-R55, P6-R64): an owner's or a station's problem
// failing its own checks, or a coordinate outside the exact predicates' input domain. The
// hand-over catches it alone as INPUT-REFUSED; any other error passes on.
class LookupInputError : public std::runtime_error
{
public:
  using std::runtime_error::runtime_error;
};

// A 3D OWNER (a corner member or a window) as the lookup reads it: package P6a's arrays
// (a1), planted in the tests (design note 23.4 (2)). `tier` is its OwnerList tier (P5;
// kTierRawTruncCond: RAW TRUNC-COND, no lookup); `own_count` P5's CutProblem
// refused_own_count (OWN-COUNT, no lookup). The problem's readings hold their frames in the
// device plan (O in um). THE MEMBER'S COUNT K(o) IS kModeCount (ruling ME-R41): problem.k.K
// is not read. `box`: problem.k.corners hold the member's own builder's box (plan, um; the
// product's frame function); without it the reading is the first matched pair
// (READING-NO-BOX). `substrate_side` -1 or +1, 0 where its sheet's side is not decided
// (SHEET-SIDE, every owner on `sheet` RAW); `z` the sheet's z (um); `length_pm` the length
// it owns (the counts); `record` its problem record as the preflight wrote it (7.10's
// equality; null: none); `plan_reading` the plan record's reading per entry name (11.2).
struct LookupOwner3D
{
  std::int64_t owner = -1;
  std::uint8_t tier = 0;
  bool own_count = false;
  Problem3D problem;
  bool box = false;
  int substrate_side = 0;
  std::string sheet;
  double z = 0.0;
  std::int64_t length_pm = 0;
  nlohmann::json record;
  std::map<std::string, ReadingPair> plan_reading;
};

// A STATION (of a section stretch or of a tier-3 owner; design note 3.5, 11.1): its section
// problem, its sheet's substrate side (0: SHEET-SIDE) and name, the length of its cell (pm)
// and its SMP as the station record holds it (7.10's equality; null: none). Its count is
// kModeCount (ME-R41).
struct LookupStation
{
  std::int64_t station = -1;
  SectionProblem problem;
  int substrate_side = 0;
  std::string sheet;
  std::int64_t length_pm = 0;
  nlohmann::json smp;
};

// THE MEMBER'S METAL AT A PLACED CONTACT (7.7): for `owner`, on its plane `plane` (0 its
// own sheet, 1 its facing sheet), at the plan point `xy` (um): the device conductor whose
// metal on that plane holds xy (-1: none) and the distance (um) from xy to the nearest edge
// of that plane's metal. P3b's device-conductor map answers it at the wiring; the tests
// plant it.
struct PlaneMetal
{
  std::int32_t conductor = -1;
  double edge_distance = 0.0;
};
using PlaneMetalFunction = std::function<PlaneMetal(std::int64_t owner, int plane,
                                                    const std::array<double, 2> &xy)>;

// A candidate's SHEET-contact rows: ReadCandidateContacts on the store at the wiring.
using ContactsFunction = std::function<SheetContacts(const LibraryEntry &entry)>;

// One candidate handed (7.4, 7.9): the entry (its index in Library::entries), the reading
// pair taken (M6) and the placement it composes (ComposePlacedFrame: M_p, O_p, z_m, z0 and
// s_z; a station: s_z alone, SectionStationSz of its side, WR-R22), the group map (3D:
// group g's device conductors are group_conductors[group_off[g] .. group_off[g + 1]), the
// set under its unambiguous contacts, 7.7), per declared box the entry built for it (-1:
// none; 7.10), and the findings READING-NO-BOX (no box on either side: the first matched
// pair) and READING-DIFFERS (the plan record holds another pair; the run's is kept). The
// served stretch mapped into the entry's build frame (7.8) is not held here: the wiring
// maps it by the placement handed (owed with P1's chains at a4). unread_contacts (ruling
// WR-R50): the SHEET contact rows the group map did not read (off the device's metal or
// nearer its edge than delta), their stored vertex ids ascending: the serving reads none
// of them (a point read on the metal is a point the map read). unread_places (ruling
// WR-R54; a section's): the stored section's contact places the station's own device
// cross-section does not hold (SectionUnreadPlaces, bits by ContactPlaceBit): the serving
// reads no contact run there; part of the answer (a run's cells share them).
struct LookupCandidate
{
  std::size_t entry = 0;
  ReadingPair reading;
  PlacedFrame placed;
  std::vector<std::int64_t> group_off;
  std::vector<std::int32_t> group_conductors;
  std::vector<std::int64_t> box_entry;
  bool reading_no_box = false, reading_differs = false;
  std::vector<std::int32_t> unread_contacts;
  std::uint8_t unread_places = 0;
};

// THE ANSWER for one owner or station (6.1 M4; 7.4): the candidates within t meeting M1's
// JSON part, the group map and M3, in rank (for a station up to its first WALL), and the
// reason: SERVED when there is one, else the first failure in rank or NO-MODEL (the causes
// in `cause`: NOT-BUILT's cause, STAMP's check). `fallback` and `fallback_cause`: M's
// answer when P7's read refuses every candidate (a station's WALL after them; else the
// first failure in rank, the refused candidates' STAMP among them). `clipped`: the first
// candidate is flagged CLIPPED-BOX (a section: served, flagged). `refused`: the reading
// pairs the distance refuses by name (entry, i_r, i_m; cause kInput: never within;
// `refused_pairs` their count); `refused_serving` those that could change which entry
// serves (ruling P6-R55: the pair's entry matched by no other pair, BUILT and not refused,
// before the first candidate in rank or with none).
struct LookupAnswer
{
  LookupReason reason = LookupReason::kNoModel;
  std::string cause;
  std::vector<LookupCandidate> candidates;
  LookupReason fallback = LookupReason::kNoModel;
  std::string fallback_cause;
  bool clipped = false;
  std::int64_t refused_pairs = 0, refused_serving = 0;
  std::vector<std::array<std::int64_t, 3>> refused;
};

// The run's settings: the FIELD KIND (counted; the archive's refusals by field kind are
// P7's read of the candidates, 7.1, 7.4) and the declared box Regions as the configuration
// declares them (7.10; empty: none).
struct LookupOptions
{
  StoreRunKind run = StoreRunKind::kElectrostatic;
  std::vector<nlohmann::json> boxes;
};

// THE SEARCH (7.3), made once from the library on the root: per 3D bucket (BucketKey3D at
// t) every reading of its representatives with its finder numbers, sorted by the first;
// per section bucket (BucketKey2D) its representatives. An entry built for a box, one
// without a rank and one whose problem is unreadable are in no bucket (never offered by M:
// I4). Find3D and FindStation apply M to one owner; a candidate's contact rows are read
// once by `contacts` and kept (a std::runtime_error of `contacts` is the candidate's
// archive refusal ZIP: the next candidate in rank, P6-R24). Throws LookupInputError naming
// an owner's problem that fails its own checks (CheckProblem3D, CheckSectionProblem).
// FindStation adds to `pairs_tested` (when given) the representatives it tested by
// Within2D. SectionEntries: the entries the section buckets hold, ascending (what a rank
// answering stations needs of the library: WR-R25 (A)). SectionCandidates: the entries
// FindStation tests by Within2D for a station problem, in its bucket's order (WR-R25 (B):
// the index's windows, a superset of those within t and of those refused as input).
class LibraryLookup
{
public:
  LibraryLookup(const Library &library, LookupOptions options, ContactsFunction contacts);
  LookupAnswer Find3D(const LookupOwner3D &owner, const PlaneMetalFunction &metal);
  // FIND3D IN TWO STEPS, for a caller that has the pairs' decisions made elsewhere (the
  // root's spread, identificationv2handover.cpp). Pairs3D: the reading pairs Find3D
  // decides by the exact distance for this owner, in Find3D's own order (none for an
  // owner decided before any search); it throws Find3D's LookupInputError for an owner's
  // problem that fails its check. Decide3D: one pair's decision (pure; `checked`: the
  // entry's problem passed its check when the lookup was made, EntryChecked3D). Find3D
  // with an owner's pairs and decisions[k] = Decide3D of pairs[k]: Find3D's answer.
  // window_rows (given): the rows of the finder's windows the pairs were admitted from,
  // added to it.
  struct Pair3D
  {
    std::size_t entry = 0;
    std::int32_t reading = 0, i_m = 0;
  };
  std::vector<Pair3D> Pairs3D(const LookupOwner3D &owner,
                              std::int64_t *window_rows = nullptr) const;
  static Decision Decide3D(const Problem3D &owner, const Problem3D &entry, bool checked,
                           std::int32_t reading, std::int32_t i_m);
  bool EntryChecked3D(std::size_t entry) const { return problem_checked_.at(entry) != 0; }
  LookupAnswer Find3D(const LookupOwner3D &owner, const PlaneMetalFunction &metal,
                      std::span<const Pair3D> pairs, std::span<const Decision> decisions);
  LookupAnswer FindStation(const LookupStation &station,
                           std::int64_t *pairs_tested = nullptr) const;
  const Library &library() const { return library_; }
  const LookupOptions &options() const { return options_; }
  std::vector<std::size_t> SectionEntries() const;
  // The 3D entries M offers (in buckets3d_), ascending: those whose contacts Find3D can
  // read (ruling WR-R41 (3): the wiring reads them over the ranks).
  std::vector<std::size_t> Entries3D() const;
  std::size_t SectionBuckets() const { return buckets2d_.size(); }
  std::vector<std::size_t> SectionCandidates(const SectionProblem &station) const;

private:
  struct Reading3DRow
  {
    double v0 = 0.0;
    std::size_t entry = 0;
    int reading = 0;
  };
  const Library &library_;
  LookupOptions options_;
  ContactsFunction contacts_;
  std::map<std::string, std::vector<Reading3DRow>> buckets3d_;
  std::map<std::string, std::vector<std::size_t>> buckets2d_;
  // THE INDEX INSIDE A SECTION BUCKET (WR-R25 (B); SectionEnds' two necessary conditions
  // of Within2D at t): per bucket, per (sheet, side, label) every representative's end x
  // with its place in the bucket, sorted; each representative's least |x| of an end at
  // depth on sheet 0 but its served edge (+inf: none) with its place, sorted; the places
  // whose problem fails its own checks (Within2D's input refusal for every station: always
  // tested). FindStation tests the places a station's window finds, in bucket order.
  struct SectionIndex
  {
    std::map<std::array<int, 3>, std::vector<std::pair<double, std::size_t>>> ends;
    std::vector<std::pair<double, std::size_t>> inner;
    std::vector<std::size_t> unchecked;
  };
  std::map<std::string, SectionIndex> index2d_;
  // By entry index: 1 where a section entry's problem passed CheckSectionProblem when the
  // index was made (the check is pure): FindStation, which checks the station itself,
  // then asks Within2DRead (checked) for the pair; elsewhere Within2D, with its own checks.
  std::vector<std::uint8_t> section_checked_;
  // By entry index, for the entries marked above: what Within2D reads of the entry's
  // problem alone, made at the entry's first pair and kept (FindStation tests an entry
  // against many stations and a station against many entries: Within2DRead).
  std::vector<std::optional<SectionReading2D>> section_readings_;
  // The same for a 3D entry's problem and CheckProblem3D (Find3D checks the owner's).
  std::vector<std::uint8_t> problem_checked_;
  std::vector<std::size_t> SectionPlaces(const SectionIndex &index,
                                         const SectionProblem &station) const;
  std::map<std::string, std::vector<std::size_t>> box_entries_;  // by parent name
  std::vector<std::vector<Finder3D>> finders_;
  std::map<std::size_t, SheetContacts> contacts_read_;
  std::int64_t FindBoxEntry(const std::string &parent, const nlohmann::json &problem,
                            const nlohmann::json &declared) const;
  bool MapGroups(LookupCandidate &c, const LookupOwner3D &owner, const LibraryEntry &entry,
                 const PlaneMetalFunction &metal, std::string &check);
};

// THE READING'S RULE (7.5; P6-R27, R30, R63 (2)): of the matched pairs in canonical order,
// `placed[k]` pair k's representative box corners placed in plan (x y per corner, um), the
// index of the first pair in canonical order whose bottleneck distance to `member`'s four
// corners (the smallest over the 24 pairings of the largest corner distance) lies within
// `tie_bound` (um; the placement's certified rounding bound B of the plan lane's
// READING-TIE.md) of the smallest; tie_bound 0: the nearest, an exact tie the earlier.
// Every comparison exact (CompareSquaredDistances; the tie by rationals).
std::size_t NearestPlacedBox(const std::vector<std::array<double, 8>> &placed,
                             const std::array<double, 8> &member, double tie_bound = 0.0);

// THE READING'S TIE BOUND (READING-TIE.md, both twins): B = 2E, E = 2^-47 X + 2^-36 W um;
// X the largest |coordinate| of the placement's device origins, W the largest |x0|, |x1|,
// |y0|, |y1| of both boxes and the pairs' representative offsets (um).
double ReadingTieBound(double X, double W);

// |p - q|^2 against |r - s|^2 (plan points, x y) exactly: -1, 0 or +1 (a binary64 filter,
// then expansion arithmetic). Throws LookupInputError for a coordinate outside S0's input
// domain (zero or of magnitude in [2^-100, 2^100]).
int CompareSquaredDistances(const double *p, const double *q, const double *r,
                            const double *s);

// The exact sign of the turn at b of the plan path a, b, c (points x y): (b - a) x (c - b)
// . e_z, -1, 0 or +1 (positive: a left turn), by the same arithmetic; the same domain (its
// LookupInputError names a kept chain node: the WEDGE test's points).
int ExactTurnSign(const double *a, const double *b, const double *c);

// The exact sign of ((b - a) x m) . e_z for the plan piece a -> b and a plan vector m (the
// piece's n_metal, into the metal): +1 the metal on the piece's left, -1 on its right, 0
// along it; the same arithmetic and domain (m's refusal names a kept piece's n_metal).
int ExactSideSign(const double *a, const double *b, const double *m);

// THE COUNTS (8.3): owners and owned length (pm) per (section or 3D, the 3D kind code or
// -1, reason), and the findings READING-NO-BOX and READING-DIFFERS per candidate handed.
struct LookupCounts
{
  std::map<std::tuple<bool, int, LookupReason>, std::array<std::int64_t, 2>> answers;
  std::int64_t reading_no_box = 0, reading_differs = 0, refused_pairs = 0;
};
void CountAnswer(LookupCounts &counts, bool section, int kind, std::int64_t length_pm,
                 const LookupAnswer &answer);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_LOOKUP_HPP
