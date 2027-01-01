// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_ELECTROSTATIC_SERVING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_ELECTROSTATIC_SERVING_HPP

#include <array>
#include <map>
#include <ostream>
#include <set>
#include <span>
#include <string>
#include <vector>
#include <fmt/format.h>
#include "linalg/vector.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/surfaceparticipationtable.hpp"
#include "models/surfaceresponsecoverage.hpp"

namespace mfem
{
class Coefficient;
}  // namespace mfem

namespace palace
{
class IoData;
class LaplaceOperator;
class MaterialOperator;
class SurfacePostOperator;
class Table;
}  // namespace palace

namespace palace::identv2
{

// THE RAW ENERGIES OF ONE SOURCE AS PALACE MEASURED THEM (Palace's units;
// W6b): the field energy and, per postprocessing interface, its energy and loss tangent
// (GetCachedElectrostaticEnergies after MeasureAndPrintAll), kept per source for the
// serving after the source loop.
struct SourceRawInterface
{
  double energy = 0.0, loss_tangent = 0.0;
};
struct SourceRawEnergies
{
  int source = 0;
  double domain = 0.0;
  std::map<int, SourceRawInterface> interfaces;
};

// THE NEW ROUTE'S SURFACE DENSITY AT ONE SAMPLE (one definition: ElectrostaticSolvedRun's
// density): Palace's interface coefficient (GetUnfilteredCoefficient of the interface at
// the part's E) at x mapped back into boundary element be of `mesh` (MFEM's Newton from
// the centre; Palace's length units), times the time-average weight of a real field. x may
// lie OUTSIDE the element on its plane: owner cells' signed parts have samples there (P4's
// decomposition, exact for the element's polynomial extended), so the element's own field
// is read at the reference point wherever it falls. std::runtime_error naming `interface`:
// the map does not converge, or x lies off be's plane by more than 1e-10 of its scale
// plus 64 ulps of x.
double InterfaceDensityAt(mfem::Coefficient &coefficient, mfem::ParMesh &mesh,
                          int interface, int be, const Point3 &x);

// The causes' names (ServedBy's order) on the coverage line, in palace.json and the
// per-owner file, of either route (one table: lane idv2-wire-mx, named edit E-22).
inline constexpr std::array<const char *, kServedByCount> kServedByNames = {
    "3D models", "section owners", "NOT-BUILT",      "DRIVE", "SLOTS", "CONDUCTORS",
    "raw",       "UNANCHORED",     "MODEL-MALFORMED"};

// A TABLE WRITTEN ONE ROW AT A TIME (the per-owner and the per-run file of a chip are
// gigabytes of text, which a table held whole and formatted at once holds about three times
// over): `table` holds the columns (declared by insert, no row); a row's cells are given to
// its columns as to a TableWithCSVFile's (`column << value`, one cell a column), then
// EndRow writes the row to `os` by Table::append_row (the tables' one formatter) and
// empties the columns; the constructor writes the header. The bytes on `os` are those
// WriteFullTableTrunc writes for the table holding every row: a cell's text depends on its
// column and its value only. std::logic_error at EndRow: a column without its one cell or
// with two; one cell of the other kind is named by its cause ("a text cell in number
// column <name>", "a number in text column <name>"). A failed stream takes no more rows
// (its writer reports the failure).
class TableRowStream
{
public:
  TableRowStream(Table &table, std::ostream &os);
  void EndRow();

private:
  Table &table_;
  std::ostream &os_;
  fmt::memory_buffer row_;
};

// THE PER-OWNER FILE OF A MAXWELL RUN (lane idv2-wire-mx, named edit E-23; M2 m4):
// WriteServedOwnersTable's file with, where `source_points` is not empty (one a source:
// its frequency in GHz and its excitation), the columns frequency, excitation, residual
// and departure (the record's, information) before cell_device; empty: the file unchanged.
void WriteServedOwnersTable(const std::string &path, const ServedSolve &solve,
                            std::span<const SourceRawEnergies> raw,
                            std::span<const std::array<double, 2>> source_points);

// THE ELECTROSTATIC RUN'S INPUTS ON THE NEW ROUTE (W6b), the same on every rank: the
// target entries (OwnerCellsTargetsOf of the request's target interfaces) and P4's density
// degree; um and nm of one Palace length unit; R by PassRadiusOf on the Version-4 process
// (the seam's own calls) and from it the settings (t = kMatchingToleranceR R_um, the
// walk's tau and delta_out, the cracked attributes; NO MIRROR PLANES: ruling WR-R14 QD);
// the device field's order (Solver.Order); volt and joule of one Palace unit; the store's
// options (the request's developer flag); the permittivity by the material operator; THE
// DENSITY: Palace's interface coefficient of the entry (GetUnfilteredCoefficient, the
// TOTAL component; called, never copied: ruling WR-R2) at E = -Grad V[f] of the part read,
// times the time-average weight of a real field, at the sample's point mapped back into
// its boundary element; E and the coefficients formed once a part (the ledgers read the
// parts in order). A target entry asking for flux recovery, or a sample that does not map
// into its boundary element, is a std::runtime_error of the density (told on every rank
// by the ledgers). `laplace_op`, `mat_op`, `surf` and `V` (true dofs, Palace's units)
// outlive every use of the density. `process`: the library's, as the route keeps it
// (RouteProcess): the pass radius (R, R_um, hence t) is formed from it, no index read.
SolvedRun ElectrostaticSolvedRun(const IoData &iodata, const ResponseCorrection &request,
                                 LaplaceOperator &laplace_op,
                                 const MaterialOperator &mat_op,
                                 const SurfacePostOperator &surf, std::span<const Vector> V,
                                 const LibraryProcess &process);

// THE PROCESS A RUN READS AFTER ITS SOLVE: the one the load read (Version4Process: the
// root's one read of the index, broadcast; a refused read stopped the run by name before
// the solve), kept with the route (ServingRoute::process), never the index read again, so
// an index changed or removed under the run moves none of it (the pass radius R and R_um,
// hence t; a Maxwell run's metal thickness for its feet). std::logic_error: a route without
// it.
const LibraryProcess &RouteProcess(const ServingRoute &route);

// ONE SOURCE'S SOLVED PART: its potential in volts (the caller's, on the H1 space) and
// its raw energies by the target entries: raw_total the field energy, raw_entry[e] the
// energy of entries[e]'s interface. std::logic_error: a target entry Palace measured no
// energy for.
SolvedPart SolvedPartOf(const SourceRawEnergies &raw,
                        std::span<const owners::TargetEntry> entries,
                        const mfem::ParGridFunction &potential);

// THE COVERAGE OF TYPE T AT ONE PART (ruling WR-R12 QC): the near-edge energy N_T is the
// cell's W and its raw part (by_cause[kRaw]) is uncovered and missing at once (no method
// gap, nothing pending): the word by CoverageStatusOfShares on the raw share; N_T = 0:
// NO-ENERGY with a NaN share.
struct V2Coverage
{
  CoverageStatus status = CoverageStatus::NO_ENERGY;
  double raw_share = 0.0;
};
V2Coverage V2CoverageOf(const V2Totals &totals, std::size_t type,
                        const CoverageThresholds &thresholds);
// A BOXED ROW'S COVERAGE (WR-R37): the same status from the box's own raw share
// box_raw / box_near (V2RowsOf's energies); NO-ENERGY with a NaN share where box_near is
// not above 0.
V2Coverage V2BoxCoverageOf(const V2Row &row, const CoverageThresholds &thresholds);

// THE ROWS OF ONE SOURCE ON THE NEW ROUTE (W6b; rulings WR-R2 Q1 (A), WR-R12), one per
// interface Palace measured, in its order: p_raw and q_raw as today's rows; an interface
// outside the target entries NOT-TARGET as today; a target entry: version4_route set
// (the information sentence; its resolution stays NOT-EVALUATED, so its summary reads
// DO-NOT-USE: WR-R12 QB), econs_partial where the part has served pieces without D;
// boxed or not (WR-R31, WR-R37), p_corrected =
// U_e / E_cons and p_corrected_raw_total = U_e / E_raw (V2RowsOf's U_e, the part's totals
// in J), q_corrected from p_corrected, its Type's coverage (V2CoverageOf; a boxed entry its
// box's own, V2BoxCoverageOf) and, on an MA
// entry with thin MA energy served beyond the bar, ma_library_unconverged.
// std::logic_error: the part's rows or MA numbers do not hold one value per entry.
std::vector<SurfaceParticipationRow>
V2ParticipationRows(const SourceRawEnergies &raw, const std::map<int, std::string> &types,
                    const std::set<int> &regions,
                    std::span<const owners::TargetEntry> entries,
                    const ServedPartResult &part, const CoverageThresholds &thresholds);

// THE DESIGNER'S COVERAGE LINE OF TYPE T AT ONE SOURCE (contract 4; rulings WR-R2 Q3,
// WR-R12 QA, WR-R14 QD), in percent of the near-edge energy N_T: served x = 3D models +
// section owners + NOT-BUILT models' runs + the run-time fallbacks DRIVE, SLOTS, CONDUCTORS
// and UNANCHORED (counted apart), raw y by word, and x + y; for MA, of N_MA: the served
// share beyond the library bar, the served share without a record, and the weighted mean
// and largest stored b_conv of what was served. N_T = 0: no near-edge energy.
std::string V2CoverageLine(int source, std::size_t type, const V2Totals &totals,
                           const MaServed &ma);

// THE ELECTROSTATIC RUN'S SERVING ON THE NEW ROUTE AFTER ITS SOURCE LOOP (W6b; contract 1
// S8-S12; ruling WR-R14 (1)), every source at once: the inputs (ElectrostaticSolvedRun),
// one potential a source in volts (V[k] on the H1 space times volt), ServeSolvedRun; on the
// root the lines (per source its totals, its ledgers', its rows' and per Type THE COVERAGE
// LINE; once, the words of the route), the rows (V2ParticipationRows) and palace.json's
// SurfaceResponse.V2Serving. `raw`: one a source in V's order (std::logic_error
// otherwise). Collective; the results on the root (empty elsewhere).
struct ElectrostaticServing
{
  ServedSolve solve;
  std::vector<SurfaceParticipationRow> rows;
  nlohmann::json metadata;
};
ElectrostaticServing ServeElectrostaticRun(
    const IoData &iodata, const ResponseCorrection &request, LaplaceOperator &laplace_op,
    const SurfacePostOperator &surf, const ServingRoute &route, std::span<const Vector> V,
    std::span<const SourceRawEnergies> raw, const std::map<int, std::string> &types,
    const std::set<int> &regions);

// THE PER-OWNER FILE (surface-response-owners.csv; WR-R2 Q1 (A): written as today's patch
// file is, under PatchEnergy), on the root through the table writer: one row a served
// record (owner h, the hand-over's index, and owner c, the canonical index of the
// OwnerCells axis, in two named columns (WR-R47 (2)); OwnerList row, run, cause, word,
// the stored entry that served it by list, key and build (StoredEntryName; '-': not
// served), served and thin energies per Type in J, whether it holds a target region per
// Type (holds_<Type> 1 or 0, ServedRecord::holds: a 0 thin with a 1 is a region at 0 field;
// review B m4), the cell form's energies and word and,
// two columns a boxed target entry, its thin energy of the box's Type inside the box
// (box_<index>, WR-R31) and its served energy given to the box (box_served_<index>,
// WR-R42)) of each source.
void WriteServedOwnersTable(const std::string &path, const ServedSolve &solve,
                            std::span<const SourceRawEnergies> raw);
// The electrostatic run's file (the three-argument WriteServedOwnersTable above),
// collective (review C minor 4): the root writes it where `write`, and a failure of the
// writer is told on every rank by name (StopOnRootText).
void WriteServedOwnersFile(MPI_Comm comm, bool write, const std::string &path,
                           const ServedSolve &solve,
                           std::span<const SourceRawEnergies> raw);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_ELECTROSTATIC_SERVING_HPP
