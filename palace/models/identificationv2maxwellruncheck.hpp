// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_CHECK_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_CHECK_HPP

#include <array>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <vector>
#include <mpi.h>
#include "models/identificationv2servingenergies.hpp"

namespace palace::identv2
{

struct SourceRawEnergies;

//
// THE PER-RUN DIAGNOSTICS OF A MAXWELL RUN'S SECTION PASS (rulings WM-R23 (A), WM-R24):
// one row per applied section run and whole field, the cause that decided it, the numbers
// each bar read and the stored section's groups against the device's conductors at the
// run's stations. Information only: no value of the serving reads it. Not part of
// Palace's interface.
//

// The file of a Maxwell run on the new route (written with Developer, on the root).
inline constexpr const char *kMaxwellRunChecksFile = "surface-response-maxwell-runs.csv";

// One piece of a stored section's wall group: the wall group (the stored model's), its
// sheet (0 own, 1 facing), its conductor's kind (kKindServed .. kKindOther) and its
// interval [x0, x1] in the SMP's canonical frame (um).
struct MaxwellRunPiece
{
  std::int32_t group = 0;
  std::uint8_t sheet = 0, kind = 0;
  double x0 = 0.0, x1 = 0.0;
};

// ONE SECTION RUN AT ONE WHOLE FIELD. Formed by FinishMaxwellSections on the run's rank
// where the run is decided: `field`; `run` the run's own index in HandOver::runs (the
// plan's SectionStretch::owner, carried with the run); `build` the build taken; `cause`
// '-' served, else the first that holds of DEFECT (a station read not finite, a wall not
// anchored or a group with no readable contact run), CONTACT (the largest contact
// departure beyond kContactRunBar, WM-R12 (3)), FOOT (the largest difference of a foot's
// two paths beyond kContactRunBar of the wall's scale, WM-R33), READING (the largest
// reading beyond kMaxwellReadingBar of the field's scale, P7M-R6), or the application's own
// word (the run not read); `defect` a DEFECT's sub-cause (WM-R25 Q2: NOT-ANCHORED,
// NO-READABLE-RUN or NOT-FINITE, the first station's that holds one; '-' else); `reading`
// that largest reading (on the sheet-plane knots, WM-R25 Q1) over the scale (NaN: a scale
// of 0); `contact` the largest contact departure as decided; `wall_scale` (V) the wall's
// largest |phi - V_0| at the station of that departure; `misclosure` (V) the run's largest
// |(Re, Im)| misclosure of a wall's line integrals and `misclosure_rel` it over the scale;
// the run's stretch as the run read it (`polyline`, `xi0`, `xi1`: the pairing's check);
// `foot` the largest difference of a foot's two paths over the wall's scale, its group
// (`foot_group`), point (`foot_point`, um, the SMP's frame) and the two paths' values
// (`foot_paths`: Re, Im of the first, then of the second; V; NaN, -1: no foot with two).
// By MaxwellRunEntries on that rank: the served entry's index list and key (`list`,
// `key`: StoreIndexRow's family and key) and its wall groups' `pieces`. On the root by
// MaxwellRunChecksOnRoot: the run's key in the hand-over (`claim`, `stretch`, `s_lo`,
// `s_hi`, mesh units), `groups` (MaxwellRunGroups's text), `tied` and the run record's
// thin energies by Type at that field (J).
struct MaxwellRunCheck
{
  static constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
  std::int32_t field = 0;
  std::int64_t run = -1;
  std::string build, cause, defect = "-";
  double reading = kNaN, contact = kNaN, wall_scale = kNaN, misclosure = kNaN,
         misclosure_rel = kNaN;
  // Over the station walls' OWN scale (M1 MAJOR-2, information): the largest reading and
  // misclosure; the largest wall length left uncovered by pieces (um; M1 MINOR-6).
  double reading_own = kNaN, misclosure_own = kNaN, uncovered = kNaN;
  std::vector<double> polyline;
  double xi0 = 0.0, xi1 = 0.0;
  double foot = kNaN;
  std::int32_t foot_group = -1;
  std::array<double, 2> foot_point = {kNaN, kNaN};
  std::array<double, 4> foot_paths = {kNaN, kNaN, kNaN, kNaN};
  std::string list = "-", key = "-";
  std::vector<MaxwellRunPiece> pieces;
  std::uint8_t claim = 0;
  std::int32_t stretch = -1;
  double s_lo = kNaN, s_hi = kNaN;
  std::string groups = "-", tied = "-";
  std::array<double, kServedTypes> thin{};
};

// The entry columns of every row whose build `held` holds: its row's family and key and,
// where the run was read (cause '-', DEFECT, CONTACT or READING), the pieces of its wall
// groups (the SMP's intervals of each group's rep_conductors; none where the SMP is
// refused: the run's word says so). A malformed entry (no smp or rep_conductors) throws
// (the caller tells every rank).
void MaxwellRunEntries(std::vector<MaxwellRunCheck> &rows, const HeldEntries &held);

// THE STORED GROUPS AGAINST THE DEVICE'S CONDUCTORS: per piece the member groups (the
// station SMP's groups: one a device conductor at that station) whose interval on the same
// sheet overlaps it by more than 2 t (t_um, the readable contacts' bar, WM-R12 (1)) at any
// of `members` (the run's stations' problems), e.g. 'g0 own OWN [0 5.7] -> m0; g1 facing
// OTHER [-5.7 3.115] -> m1'; `tied`: one stored group's pieces overlap two member groups
// or more at one station. No piece: '-'.
std::string MaxwellRunGroups(std::span<const MaxwellRunPiece> pieces,
                             std::span<const SectionProblem *const> members, double t_um,
                             bool &tied);

// THE ROWS ON THE ROOT (collective): every rank's rows gathered and sorted by (field,
// run); each row's run paired with the plan's stretch of that run (its polyline and span
// bit for bit: else a defect), its key from `h`, its groups against `stations`' problems
// of the run (those of its claim kind and stretch within [s_lo, s_hi]), its thin energies
// from `whole` (the whole-field records of the run at the field). A defect on the root
// stops every rank, named. The rows on the root; empty elsewhere. `h` (its whole), `plan`,
// `stations` and `whole` are read on the root only.
std::vector<MaxwellRunCheck>
MaxwellRunChecksOnRoot(MPI_Comm comm, const std::vector<MaxwellRunCheck> &rows,
                       const RouteHandOver &h, const LookupStations *stations,
                       std::span<const ServedStretch> plan,
                       std::span<const ServedRecord> whole, double t_um);

// The file (TableWithCSVFile): source (raw[field].source), run, claim, stretch, s_lo,
// s_hi, list, key, build, cause, defect, reading, contact, wall_scale_V, misclosure_V,
// misclosure_rel, groups, tied, thin_SA, thin_MS, thin_MA. A row of a field beyond `raw`
// or a text cell holding a comma: std::logic_error.
void WriteMaxwellRunChecks(const std::string &path, std::span<const MaxwellRunCheck> rows,
                           std::span<const SourceRawEnergies> raw);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_RUN_CHECK_HPP
