// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_CONTACT_RUNS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_CONTACT_RUNS_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace palace::identv2
{

struct SectionProblem;

//
// THE CONTACT RUNS OF A STORED MODEL'S WALL (rulings WM-R12, WM-R13): which of a group's
// contacts at the wall are read, the potential a section's group takes from them, and the
// check that the readable runs of one group share one potential. One definition for both
// routes (the electrostatic route calls these functions too) and both kinds of model. Not
// part of Palace's interface.
//

// THE BAR OF A READABLE CONTACT (WM-R12 (1), WM-R13; the 2 t of ruling WR-R5): a contact of
// a stored model at its wall is read only where its length along the wall is more than 2 t
// (t the matching tolerance, um: ServingSettings::t_um): a section's metal interval by its
// width, a 3D wall's piece by its length along the wall's edges. A feature below t is not
// seen by the match (the tolerance's own premise), so it must not steer a reading either.
bool ContactReadable(double length_um, double t_um);

// THE MAXWELL ROUTE'S CONTACT RUNS' BAR (WM-R12 (3), WM-R14; INTERIM; ruling WR-R83): a
// readable run whose reading departs from its group's potential by more than this share of
// the wall's largest |phi - V_ref| makes the owner CONDUCTORS at that field. There the
// remainder is physical, not round-off (a conductor's potential is read, not prescribed): a
// departure delta moves the run's drive by about delta and its energy by about 2 delta, so
// 2 % keeps a served run within about 4 %, under the accuracy gate's 5 %. The electrostatic
// route's bar is kRoundOffBar over the drive (identificationv2field.hpp).
inline constexpr double kContactRunBar = 0.02;

// HALF THE SMP QUANTUM (um; review A MINOR-4, review B (v): one name): an SMP's interval
// ends are rounded to 1 pm, so an end within half a pm of the section's side x = +-a is
// the side itself (the contact places and the section's group points read it so).
inline constexpr double kSmpHalfQuantumUm = 5.0e-7;

// The word of a contact run that is not read (counted, the owner still served).
inline constexpr const char *kContactSliverWord = "CONTACT-SLIVER";

// One group's contact run at a wall: its group, its knots (vertex ids: a section's in the
// closed wall's order, a 3D piece's ascending), its length along the wall (um), whether it
// is read (ContactReadable) and `reading`, the knots it is read at (WM-R14 Q2: a section's
// on its own sheet plane, the device's metal, never over the stored film's thickness; a 3D
// piece's all, its SHEET contacts lying on a sheet plane). A section's run also names its
// place (ruling WR-R54): its sheet (0 own, 1 facing) and side (-1: x = -a, +1: x = +a); a
// 3D piece's: sheet -1, side 0.
struct ContactRun
{
  int group = -1;
  std::vector<int> knots;
  double length = 0.0;
  bool readable = false;
  std::vector<int> reading;
  int sheet = -1, side = 0;
};

// A SECTION WALL'S CONTACT RUNS (WM-R12 (1)): the maximal runs of consecutive knots of one
// group >= 0 along the closed wall (`xy` 2 values a knot, um; `group` per knot), in the
// order of their first knot. Each run lies on one side x = +a or x = -a of the wall (every
// knot within 1e-6 um of it), on the sheet whose plane (own y = 0, facing y = g) is nearer
// its knots' mean y, and is assigned to that sheet's ONE interval of its group that reaches
// the side (x1 = a, or x0 = -a, to half a pm); its length is that interval's width; it is
// read at its knots within 1e-6 um of that sheet's plane (y = 0 or g). A wall
// group's intervals are those of its SMP groups, `smp_groups` per wall group (the entry's
// rep_conductors: a section's SMP group ids per group, the schema's row). std::logic_error
// (CONTACT-RUN, a defect of the stored model) where a run lies on no side, its group has no
// SMP groups, the run has no unique interval or no knot on its sheet's plane.
std::vector<ContactRun> SectionContactRuns(std::span<const double> xy,
                                           std::span<const int> group,
                                           const SectionProblem &p,
                                           std::span<const std::vector<int>> smp_groups,
                                           double t_um);

// A 3D WALL'S CONTACT RUNS (WM-R13): per group (ascending) the connected pieces of its
// SHEET contacts (`sheet` 1 = kWallVertexSheet) along the wall's edges (a triangle's edge
// whose two ends are SHEET contacts of the group joins them; `X` 3 values a vertex, um;
// `cells` 3 vertex ids a triangle), in the order of their lowest vertex; a piece's length =
// the sum of the lengths of its edges (each edge once).
std::vector<ContactRun> WallContactRuns(std::span<const double> X,
                                        std::span<const int> cells,
                                        std::span<const int> group,
                                        std::span<const std::uint8_t> sheet, double t_um);

// THE SECTION GAUGE (WM-R12 (2), WM-R14 Q2): per group (of `groups`) the mean over its
// readable runs of each run's own mean of `phi` over its reading knots; NaN for a group
// with no readable run. A
// 3D wall keeps its pooled mean over its readable pieces' contacts (WM-R13): a section's
// contacts are whole intervals, a 3D wall's are triangulated pieces of unequal knot
// density, for which the pooled mean was reviewed.
std::vector<double> ReadableGroupPotentials(std::span<const ContactRun> runs,
                                            std::span<const double> phi, int groups);

// THE SPREAD CHECK (WM-R12 (3)): over the readable runs, the largest modulus over the parts
// of (the run's mean of phi over its reading knots - its group's V), divided by `scale`
// (the caller's: the drive on the electrostatic route, ruling WR-R83; the wall's largest
// modulus of phi - V_ref over the parts on the Maxwell route); 0 where `scale`
// is not above 0 or no run is readable. `phi` per part (one or two) per knot, `V` per part
// per group.
double ContactRunDeparture(std::span<const ContactRun> runs,
                           std::span<const std::vector<double>> phi,
                           std::span<const std::vector<double>> V, double scale);

// The knots of the runs not read (CONTACT-SLIVER), flagged 1 in a mask of `n`.
std::vector<std::uint8_t> SliverMask(std::span<const ContactRun> runs, std::size_t n);

// THE POINTS READ ON THE METAL (ruling WR-R50: a point read on the metal is a point the
// lookup's group map read): `unread`, the stored vertex ids the map did not read (off the
// device's metal or nearer its edge than delta; ascending). ContactReadMask: SliverMask's
// mask with every unread vertex flagged 1 too (std::out_of_range for an id not below `n`);
// RunsReadAt: the runs with their unread knots taken out of `reading` (a run left with no
// reading knot is not read by ContactRunDeparture).
std::vector<std::uint8_t> ContactReadMask(std::span<const ContactRun> runs, std::size_t n,
                                          std::span<const int> unread);
std::vector<ContactRun> RunsReadAt(std::span<const ContactRun> runs,
                                   std::span<const int> unread);

// A SECTION'S CONTACT PLACES (ruling WR-R54): a section's contact run lies at a place,
// sheet j (0 own, 1 facing) and side -1 (x = -a) or +1 (x = +a), where an interval of
// sheet j reaches that side. IntervalReachesSide: interval i of sheet j reaches `side`
// (its end there at the side to half a pm: an SMP's ends are rounded to 1 pm), the one
// definition SectionContactRuns assigns a stored run by. ContactPlaceBit: the place's bit,
// 2 j for side -1 and 2 j + 1 for side +1. SectionUnreadPlaces: the places of `stored`
// that `device` (a station's own cross-section, matched within t) does not hold: where
// no interval of the device's sheet j reaches that side its metal ends inside the wall
// (nearer the side than t R, where the match compares no end), so a stored contact there
// would be read off the device's metal; such a place is NOT READ.
bool IntervalReachesSide(const SectionProblem &p, int sheet, std::size_t i, int side);
int ContactPlaceBit(int sheet, int side);
std::uint8_t SectionUnreadPlaces(const SectionProblem &device,
                                 const SectionProblem &stored);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_CONTACT_RUNS_HPP
