// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SOLVE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SOLVE_HPP

#include <cstdint>
#include <functional>
#include <span>
#include <vector>
#include <mpi.h>
#include "models/identificationv2maxwellruncheck.hpp"
#include "models/identificationv2maxwellsections.hpp"
#include "models/identificationv2servingdevice.hpp"
#include "models/identificationv2servingsolve.hpp"

namespace mfem
{
class ParGridFunction;
class ParMesh;
}  // namespace mfem

namespace palace::identv2
{

class WalkMesh;
struct MaxwellFeet;

// L5'S BAR ON THE MAXWELL ROUTE (ruling WM-R58 m1): the serving's own integral of a Type's
// density over every label against Palace's U_T^raw, relative; beyond it the serving stops
// on every rank (a density not Palace's: a unit or a part read wrong moves L5 by O(1)).
// The bar: the worst-case round-off of a sum of up to 4.5e6 positive terms in binary64
// (n x 2^-53); measured at most 8.6e-16 on every run of the lane and its reviews. Each
// batch prints the basis at the run's own n (MINOR-9: the target entries' boundary
// elements over the ranks, 2 n 2^-53): a chip whose n passes 4.5e6 is outside it.
inline constexpr double kMaxwellL5Bar = 1.0e-9;
//
// THE SERVING OF A MAXWELL RUN AFTER THE SOLVE (lane idv2-wire-mx, commit MX5a; contract
// 1 M3-M11, 3.1-3.6; rulings WM-R2, WM-R6, WM-R7): the electrostatic serving after the
// solve (ServeSolvedRun, W6a) in the form of a complex Maxwell field: the same plan, cut,
// class table, ledgers, totals, device cells, energy-consistent total and MA numbers, each
// called on WHOLE fields. Not part of Palace's interface.
//

// THE SOLVED MAXWELL FIELDS OF A RUN, one a field (a mode; a driven solution at one
// excitation and frequency): its real and imaginary parts on one Nedelec space IN VOLTS PER
// MESH UNIT (the caller scales Palace's field by SolvedRun::volt once: the walls'
// potentials are then in volts, a stored Q being J per V^2); Palace's time-averaged
// electric energy of the field (its E_elec, the participations' denominator) and, per
// target entry in OwnerCellsTargetsOf's order, Palace's time-averaged interface energy of
// the field, both in PALACE'S UNITS (SolvedRun::joule converts them).
struct MaxwellSolvedField
{
  const mfem::ParGridFunction *re = nullptr, *im = nullptr;
  double raw_total = 0.0;
  std::vector<double> raw_entry;
};

// THE SERVING OF THE FIELDS ON THE ROOT: `solve` one record and one part result a WHOLE
// field (MaxwellFieldRecords' records; parts[F] the whole field F's totals, rows, ledgers'
// identities, boundary wedges and MA numbers); per field on every rank the sections' scale
// (WM-R6: the final scale and the count of 3D owners read CONDUCTORS within the bar of it)
// and the 3D pass's A_max; the feet that are no anchor over the run (WM-R5, counts over
// ranks formed in double). port_in_cell (QM9 (A), information): per field the served
// records whose cell holds a point of `port_points` (PortInCellCounts); port_points their
// number over ranks. run_checks (on the root; WM-R23 (A)): the section runs' rows
// (MaxwellRunChecksOnRoot), one a run and whole field.
// THE PREMISE NUMBERS OF A FIELD (M1 MAJOR-2 step 1, ruling WM-R57; MINORS-OWED 213;
// information, no bar): over its SERVED records (an empty word, not raw), the largest loop
// residual r of a 3D read (over both parts), misclosure of a section run over its station
// walls' own scale, reading over the owner's OWN wall scale (both kinds) and Im share of a
// 3D read.
struct MaxwellPremise
{
  double loop_residual = 0.0, misclosure_own = 0.0, reading_own = 0.0;
  double imaginary_share = 0.0;
  // Ruling WM-R63 (information; no bar acts): per Type the served energy of the served
  // records (J) and of those whose reading over their OWN wall scale passes
  // kMaxwellReadingBar (the question kept open by name, MINORS 224).
  std::array<double, kServedTypes> served{}, served_beyond{};
  // The served records with no premise numbers (NaN in surface-response-owners.csv).
  double unread = 0.0;
};

struct MaxwellServedSolve
{
  ServedSolve solve;
  std::vector<MaxwellSectionScale> scales;
  std::vector<double> amax;
  double feet_off_metal = 0.0, feet_beyond_thickness = 0.0;
  std::vector<double> port_in_cell;
  double port_points = 0.0;
  std::vector<MaxwellRunCheck> run_checks;
  std::vector<MaxwellPremise> premise;  // on the root, one a whole field
};

// THE RUN'S SERVING AFTER THE SOLVE OF A MAXWELL RUN (MX5a): the plan on the root
// (PlanServing); ServeMaxwellEnergies over every field at once (parts 2 F + p: Re, Im;
// the walk `walk` of `mesh`, run.settings.models.walk.tau, the run's `feet`); the whole
// fields' serving (MaxwellFieldServing); P4's cut again (CutSurfaceCells from
// route.cells_input); the class table a whole field at a time on the root (CellClassTableOf
// over that field's records, parts 1, the batch's record indices: FieldClassTable),
// broadcast where that field is classed (its ledger; its device cells and PORT-IN-CELL:
// M2 MAJOR-1); the cell ledgers (ServingCellLedgers, MaxwellFieldDensity of run.density
// times joule: run.density at part 2 F + p is Palace's interface coefficient of the
// entry's Type on that part in the peak form; run.density_part, when set, is called at
// parts 2 F and 2 F + 1 before whole field F's first density); per whole field on the root
// RawByType, V2TotalsOf, CheckServingLedgers, V2RowsOf; the device pieces once
// (DevicePiecesOf), the device cells' energies of every whole field by
// MaxwellDeviceCellEnergies (DeviceCellsAt per whole field, to_joule joule / volt^2), then
// ConsistentTotalOf with E_raw = raw_total times joule; MA's numbers (MaServedOf); per
// whole field PORT-IN-CELL of the rank's `port_points` (mesh units): the point's class
// (OwnerOfPoint's owner, SampleLabelOf, the classifier) naming a served record. Every
// field has both parts on one Nedelec space (else std::invalid_argument). A defect on any
// rank is told on every rank. `held` (null: this call's own): the served builds' records
// the run holds over its batches (ReadServedBuildRecords reads the builds it lacks).
// Collective.
MaxwellServedSolve ServeMaxwellSolvedRun(mfem::ParMesh &mesh, const ServingRoute &route,
                                         std::span<const MaxwellSolvedField> fields,
                                         const SolvedRun &run, WalkMesh &walk,
                                         const MaxwellFeet &feet,
                                         std::span<const Point3> port_points = {},
                                         ServedBuildRecords *held = nullptr);

// THE DEVICE CELLS' ENERGIES OF EVERY WHOLE FIELD (rulings WM-R20, WM-R21; the wiring's
// WR-R34): field F's cells cells_of(F) (a throw on any rank told on every rank); the
// fields in a row whose cells are the same (SameCellGeometry) on the same Nedelec space,
// agreed over the ranks, form a group served by ONE build of the cut-cell rules, never held
// (DeviceCellEnergiesStreamed: an element's rules built, read by each field's sums with
// MaxwellCellIntegrand of its real and imaginary parts on one shapes table, dropped): one
// build for every mode or driven sample of a mesh whose cells stay; each field's records
// bit for bit as on its own cells; the next field's cells are formed before a group's
// energies (cells_of is called in the fields' order); a closing stage line (fields, rules).
// Returns per field its cells' boundary wedges and the number of rule builds. Collective.
struct MaxwellDeviceCellCounts
{
  std::vector<std::int64_t> boundary_wedges;
  std::size_t rule_builds = 0;
};
MaxwellDeviceCellCounts
MaxwellDeviceCellEnergies(MPI_Comm comm, std::span<const MaxwellSolvedField> fields,
                          const std::function<DeviceCells(std::size_t)> &cells_of,
                          const cutcell::Permittivity &epsilon, double to_joule,
                          std::vector<ServedRecord> &records);

// PORT-IN-CELL (QM9 (A); contract 3 table, 5; information, no action): per field F <
// `fields` the number of distinct records k < `records` that served_at(p, F) names for a
// point p < `points` of the rank's (-1: none; a served record whose cell holds the point)
// on any rank, formed in double (distinct over ranks, counted on the root and sent to every
// rank); every field 0
// where no rank has a point. A record outside [0, records) or a throw of served_at on any
// rank is told on every rank (std::runtime_error, the same text). Collective. THE LAW (M2
// MAJOR-1, ruling WM-R58): a field at a time, each rank's distinct served records at its
// points gathered on the root: 8 B x the rank's points on a rank, 8 B x all the points on
// the root, for one field; nothing grows with the records or the fields' number.
std::vector<double>
PortInCellCounts(MPI_Comm comm, std::size_t points, std::size_t fields, std::size_t records,
                 const std::function<std::int64_t(std::size_t, std::size_t)> &served_at);

// L5 BEYOND ITS BAR (ruling WM-R58 m1): the first whole field (in order) and Type whose L5
// is read and not within kMaxwellL5Bar (a NaN is beyond), as a named stop's text; "" where
// none is. Called on Palace's own raw energies only (ServeMaxwellRun).
std::string MaxwellL5Beyond(std::span<const ServedPartResult> parts);

// THE BOXES' COLUMNS (WR-R31's addition, ServeSolvedRun's form; rulings WM-R27, WM-R58
// m2): per boxed target entry b (in entries' order; its slot n + b) a column of
// records.size() appended to solve.boxed_entries / box_thin: each record's thin energy of
// the box's Type inside its box, read from its OWN field's ledger (ledgers[F] for the
// records of field F); std::logic_error for a label of ledgers[F] that is not a record of
// field F; and to box_served (WR-R42): each record's served energy given to the box, from
// solve.parts[F]'s row b (V2RowsOf's box_served), 0 where none.
void MaxwellBoxColumns(std::span<const owners::TargetEntry> entries,
                       std::span<const owners::CellLedger> ledgers,
                       std::span<const ServedRecord> records, ServedSolve &solve);

// THE PREMISE NUMBERS INTO THE RECORDS (M1 MAJOR-2 step 1; on the root): each whole
// record's residual and departure over its owner's OWN wall scale: an owner's record (run
// < 0) from `own` (MaxwellOwnReadingsOnRoot's rows: its loop residual r and reading over
// its wall's scale) BY ITS OWNERLIST ROW (OwnerRecord::row; the rows carry the read
// placement's owner, the OwnerList row: one axis on both sides, MAJOR-1 of the re-check),
// a section run's from its row in `runs` (misclosure_own, reading_own) by run; a record
// with no numbers keeps NaN in both (its word, its cause or the count `unread` says why),
// a record whose read has no own wall scale too (a station-less or zero-scale wall: NaN,
// unread; MINOR-A of the second re-check). Returned per whole field < `fields` its served
// records' largest (MaxwellPremise). std::logic_error: `own` not whole rows, a row's
// OwnerList row or field not an integer in range, or two rows of one OwnerList row and
// field (one placement an owner).
std::vector<MaxwellPremise> MaxwellPremiseOf(std::span<const double> own,
                                             std::span<const MaxwellRunCheck> runs,
                                             std::span<ServedRecord> records,
                                             std::size_t fields);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SOLVE_HPP
