// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SECTIONS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SECTIONS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>
#include <mpi.h>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2stations.hpp"

namespace palace::identv2
{

struct MaxwellServingState;
struct MaxwellRunCheck;

inline constexpr std::uint8_t kReadNotAnchored = 1, kReadNoReadableRun = 2,
                              kReadNotFinite = 3;

//
// THE SECTIONS SERVED TO A MAXWELL FIELD (lane idv2-wire-mx, commit MX3; contract 3.3;
// rulings WM-R2 QM4 (A, provisional: the 1D form of the offline rule's R5.2), WM-R4,
// WM-R6): a station run served by its section model under a mode or a driven solution. The
// section pass is the electrostatic one (ApplySectionsAtStations) with the integrand below:
// each piece sends E.(p1 - p0) at its p + 1 parameters, both parts of every field (field 2
// f + part); on the owner each station's wall gets its potentials by the line integral
// along the closed wall, its own group potentials (its own gauge), then the section's load
// and array core unchanged. Not part of Palace's interface.
//

// THE POTENTIALS ALONG ONE STATION'S CLOSED WALL (contract 3.3): `wall` per sub-segment in
// order (`subs`, `lengths` um) its pieces sorted by (t0, t1), holding g = E.(p1 - p0) at
// their PieceParameters (p0 -> p1 the placed sub-segment, mesh units); `group` per knot
// (the stored wall's). The walk starts at the first sub-segment whose first knot is a
// contact (group >= 0) and goes once around: phi = 0 there and then less the integral of
// each piece's interpolant of g (Gauss, exact to the interpolant's degree p), an uncovered
// gap adding nothing; the misclosure M = phi at the end (the loop remainder of the field,
// V); every value then less M s / L (s its arc length from the start, L the wall's). On
// return the pieces hold phi at their parameters, `knot` phi at every contact knot (NaN
// at a free one) and `point` phi at each of `points` (ruling WM-R33: a point of the wall by
// its sub-segment and its parameter t there, by the knots' rule). No contact at a
// sub-segment's first knot: not anchored, nothing changed, `point` NaN.
struct WallPoint
{
  std::size_t sub = 0;
  double t = 0.0;
};
struct SectionWallPotentials
{
  bool anchored = false;
  double misclosure = 0.0;
  std::vector<double> knot, point;
  double uncovered = 0.0;  // the wall's length its pieces leave uncovered (M1 MINOR-6)
};
SectionWallPotentials MaxwellWallPotentials(std::span<const WallSubSegment> subs,
                                            std::span<const double> lengths,
                                            std::span<const int> group,
                                            std::vector<std::vector<PieceValues>> &wall,
                                            std::span<const WallPoint> points = {});

// THE FEET OF A STORED SECTION (ruling WM-R33; WM-R27): per wall group with no readable
// contact run (`runs`: SectionContactRuns; `smp_groups` the entry's rep_conductors), in
// ascending group order, its foot: `point`, the electrostatic route's point of its widest
// interval (ties: own sheet, smallest x0) on the device's metal (SectionGroupFramePoints,
// called for that group alone: the one of its points inside that interval; ruling WM-R72),
// where that interval is wider than 2 t; `starts`, the wall's points on that sheet's plane
// at x = +a, then x = -a, that the wall holds, with `at` their places (WallSubSegments(xy,
// group)'s sub-segment holding it within kSectionFootOnWallUm, its parameter by
// projection); `side` the segments' side n_y (toward the other sheet). A group with no
// point or no start has no foot (it stays NO-READABLE-RUN). Lengths um, the SMP's
// canonical frame.
inline constexpr double kSectionFootOnWallUm = 1.0e-6;
struct SectionFoot
{
  int group = -1;
  std::array<double, 2> point{};
  std::vector<std::array<double, 2>> starts;
  std::vector<WallPoint> at;
  double side = 1.0;
};
std::vector<SectionFoot> SectionFeet(const SectionProblem &p,
                                     std::span<const std::vector<int>> smp_groups,
                                     std::span<const ContactRun> runs,
                                     std::span<const double> xy, std::span<const int> group,
                                     double t_um);

// ONE STATION'S READ AT ONE FIELD (ruling WM-R6: its own group potentials and gauge): per
// part the group potentials V_k (WM-R12 (2): the mean over group k's readable contact runs
// of each run's mean of phi, ReadableGroupPotentials), the smallest and largest of each
// readable run's departure phi - V_k at every knot (`departure`: {min, max}, information;
// `knots` their count) and the departures at its knots on its sheet's plane
// (`on_plane`: WM-R25 Q1 (A): ContactRun::reading, never along the stored film's
// thickness; in run order; EMPTIED once both parts are read: M1 MAJOR-1), each group's
// largest on-plane departure, the misclosure; once
// both parts are read, the reading (the largest complex modulus of the on-plane
// departures), the
// amplitude (the largest complex modulus of V_k - V_0) and `contact` (WM-R12 (3):
// ContactRunDeparture over the wall's largest modulus of phi - V_0, its pieces' values and
// contact knots). `knot`, `wall`: part 0's contact knots' phi and its wall's phi - V_0 (the
// pieces' values in order) until part 1 is read. `contact_scale`: that wall's largest
// modulus of phi - V_0 (V), the contact check's scale (WM-R23 (A): the per-run rows).
// `defect` (WM-R25 Q2): the first of a part read CONDUCTORS, kReadNotAnchored, then
// kReadNoReadableRun (a group with neither a readable contact run nor a foot), else
// kReadNotFinite. THE FEET (WM-R33): `paths` per part each foot's path values
// (SectionFeet's order, each in its starts' order); its group's V_k is their mean; once
// both parts are read, `foot` the largest |(Re, Im)| of a foot's two paths' difference over
// `contact_scale` (0: no foot with two paths, or a scale of 0) and `foot_at` that foot (-1:
// none).
struct MaxwellStationRead
{
  std::array<std::vector<double>, 2> potential, on_plane, spread;
  std::array<std::array<double, 2>, 2> departure = {{{0.0, 0.0}, {0.0, 0.0}}};
  std::array<std::size_t, 2> knots = {0, 0};
  std::array<double, 2> misclosure = {0.0, 0.0};
  bool anchored = true;
  double reading = 0.0, amplitude = 0.0, contact = 0.0, contact_scale = 0.0;
  std::uint8_t defect = 0;
  std::vector<double> knot, wall;
  std::array<std::vector<std::vector<double>>, 2> paths;
  double foot = 0.0;
  std::int32_t foot_at = -1;
  double uncovered = 0.0;  // um: its wall's length left uncovered by pieces (MINOR-6)
};

// THE STATE OF ONE MAXWELL SECTION PASS (one a pass): per application
// (ApplySectionsAtStations's order), station and field its read, filled by the integrand's
// station member; `defect` a station's that cannot be read (its text; the run then stops on
// every rank in FinishMaxwellSections, before its first collective); `t_um` the matching
// tolerance t (the readable contacts' 2 t, ServingSettings::t_um); `runs` and `feet` per
// served build and a piece's places not read (WR-R54, R75; WM-R37) its wall's contact runs
// (SectionContactRuns on its SMP) less those at a place not read, and its feet
// (SectionFeet on those runs, WM-R33), formed where a station of it is first placed or
// read; `places` per application and station its piece's places not read (told by the
// feet member: the station's own, UnreadPlacesAt; WR-R75: a stretch kept whole);
// `masked` per key the readable runs taken out and the groups left with none (in double);
// `pieces` the feet's pieces of the station and field the walk tells (the integrand's foot
// member), read by its station member.
using SectionReadKey = std::pair<std::string, std::uint8_t>;
struct MaxwellSectionState
{
  std::vector<std::vector<std::vector<MaxwellStationRead>>> reads;
  std::string defect;
  double t_um = 0.0;
  std::map<SectionReadKey, std::vector<ContactRun>> runs;
  std::map<SectionReadKey, std::vector<SectionFoot>> feet;
  std::map<std::pair<std::size_t, std::size_t>, std::uint8_t> places;
  std::map<SectionReadKey, std::array<double, 2>> masked;
  std::vector<std::vector<PieceValues>> pieces;
};

// THE INTEGRAND OF A MAXWELL SECTION PASS (ruling WM-R4): `piece` g = E.(p1 - p0) at the
// piece's parameters (a null part: 0); `feet` (WM-R33) a station's feet's segments, per
// foot and start the start -> the point on the side (0, side); `foot` keeps their pieces;
// `station` MaxwellWallPotentials (phi at the feet's starts too), then the station's group
// potentials (V_k, WM-R12 (2); a foot's group: the mean over its paths of phi at the start
// less the integral of the path's pieces' interpolants of g, a gap adding nothing), its
// spreads (each group's largest departure of that part) and its read into `state`;
// CONDUCTORS (the run at that field) where the wall is not anchored, a group has neither a
// readable contact run nor a foot or a value is not finite. The fields are the parts in the
// order 2 f + part (part 0 Re, 1 Im); ApplySectionsAtStations reads part 0 before part 1.
SectionIntegrand MaxwellSectionIntegrand(MaxwellSectionState &state);

// THE SECTIONS' READING (contract 3.2, 3.3; ruling WM-R6; collective, after the pass): per
// field the sections' own A_max = the largest station amplitude over the stations entering
// the sums (not clipped, their sub-interval not left out), an exact max over ranks; THE
// SCALE = max(it, the 3D pass's A_max: `three_d`, null for none). A run whose largest such
// station reading exceeds kMaxwellReadingBar of the scale, whose largest station contact
// departure exceeds kContactRunBar (WM-R12 (3)) or foot difference exceeds it (WM-R33), or
// with one part CONDUCTORS already, is
// CONDUCTORS at that field (both parts; their sums emptied); a scale of 0: NO-READING (the
// contact check still acts). Per part each group's spread = its largest over those
// stations (the run's departure). Per field returned: the sections' A_max, the scale, THE
// COUNT (WM-R6, information) of the 3D reads CONDUCTORS by their own A_max whose reading
// against the scale is within the bar (a count over ranks, formed in double), and THE
// CONTACT RUNS' COUNTS over ranks (formed in double): the section runs and the 3D owners
// (their read in `three_d`) CONDUCTORS by the contact check, those served holding a
// CONTACT-SLIVER, and over both kinds the largest contact departure that passed and the
// smallest refused (none: infinity); the 3D placements' contact rows the lookup's map did
// not read and the placements holding one (WM-R35; WR-R50; the same at every field); the
// section runs' readable contact runs taken out at a place not read, those places and the
// groups left with no readable run (WR-R54; WM-R37; over the field's applications). `rows`
// (null: none): per run decided and field its
// MaxwellRunCheck, appended where the run is decided (rulings WM-R23 (A), WM-R24; an
// application with a word: that word, its numbers NaN). `in_pass` (empty: every
// application at every field): per application, per field 1 where its run is of that
// field's own pass (a CONDUCTORS owner's runs at its CONDUCTORS fields only, as its
// records; MAJOR-2 of the re-check): an application outside it enters neither that
// field's A_max, nor its rows, counts or CONDUCTORS, so a field reads as served alone.
struct MaxwellSectionScale
{
  double sections = 0.0, scale = 0.0, stricter = 0.0;
  double contact_runs = 0.0, sliver_runs = 0.0, contact_3d = 0.0, sliver_3d = 0.0;
  double largest_passing = 0.0, smallest_refused = std::numeric_limits<double>::infinity();
  double unread_rows_3d = 0.0, unread_placements_3d = 0.0;
  double unread_runs_sections = 0.0, unread_places_sections = 0.0;
  double blind_groups_sections = 0.0;
};
std::vector<MaxwellSectionScale> FinishMaxwellSections(
    const MaxwellSectionState &state, std::vector<StretchApplication> &apps,
    const std::vector<SectionStretch> &stretches,
    const std::vector<StretchStations> &stations, const MaxwellServingState *three_d,
    std::size_t fields, MPI_Comm comm, std::vector<MaxwellRunCheck> *rows = nullptr,
    std::span<const std::vector<char>> in_pass = {});

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SECTIONS_HPP
