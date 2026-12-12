// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_ELECTROSTATIC_SERVING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_ELECTROSTATIC_SERVING_HPP

#include <array>
#include <cstdint>
#include <map>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include <fmt/format.h>
#include "linalg/vector.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/surfaceparticipationtable.hpp"
#include "models/surfaceresponsecoverage.hpp"
#include "utils/tablecsv.hpp"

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
}  // namespace palace

namespace palace::identv2
{

// THE RAW ENERGIES OF ONE SOURCE AS PALACE MEASURED THEM (Palace's units; lane idv2-wire,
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
    "3D models", "section owners", "NOT-BUILT", "DRIVE",
    "SLOTS",     "CONDUCTORS",     "raw",       "UNANCHORED"};

// A TABLE'S ROWS WRITTEN WITHOUT HOLDING THE TABLE (the serving's large diagnostic tables:
// the per-owner and the per-run file of a chip are gigabytes of text): the columns are
// declared on a palace::Table as for TableWithCSVFile (`columns`: no row) and THE FILE'S
// BYTES ARE THOSE TableWithCSVFile(path).WriteFullTableTrunc() GIVES for the same cells:
// the header line is the table's own (Table::format_header); each column's width,
// precision and sign are read from its Column (Column::col_width and the options); a
// column's format string is the one Column::format_row builds for every cell, built once;
// a non-finite cell is written by format_row's rules (a bare "nan"; an integer column's
// "inf" / "-inf"; a float column's infinity without its padding). (The cells go straight
// into fmt's own buffer; a column whose sign is '+' or none is formatted by that same
// specification with its width and precision as arguments, parsed at compile time: fmt's
// output for the same resolved specification and value.) A row: every column's
// cell set by its index (IndexOf its name), in any order, then EndRow writes them in the
// columns' order (a cell not set, or set by the other kind than its column's, is a
// std::logic_error). The rows go to the file in blocks of at most kBlockBytes through
// WriteOutputFile (the first block replaces the file, the others are appended); Close
// writes the rest (a table with no row: its header). On one process (the root).
class ServedCsvRows
{
public:
  static constexpr std::size_t kBlockBytes = std::size_t(4) << 20;
  ServedCsvRows(std::string path, Table columns);
  std::size_t IndexOf(std::string_view name) const;  // std::out_of_range: no such column
  void Number(std::size_t column, double value);     // a float or an integer column's cell
  void Text(std::size_t column, std::string_view value);  // a text column's cell
  void EndRow();
  void Close();
  std::size_t Rows() const { return rows_; }

private:
  struct CellFormat
  {
    bool integer = false, text = false;
    int width = 0, precision = 0;
    // A float column's sign as format_row reads it: '+' and none are formatted by the same
    // specification parsed at compile time; any other by the string format_row builds.
    enum class Sign : std::uint8_t
    {
      kPlus,
      kNone,
      kOther
    } sign = Sign::kOther;
    std::string format;  // the number's format string (format_row's), empty for a text
  };
  std::string path_;
  Table columns_;
  std::vector<CellFormat> formats_;
  std::vector<double> numbers_;
  std::vector<std::string> texts_;
  std::vector<char> set_;
  fmt::memory_buffer block_;
  std::size_t rows_ = 0;
  bool started_ = false, closed_ = false;
  void Flush();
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
// outlive every use of the density.
SolvedRun ElectrostaticSolvedRun(const IoData &iodata, const ResponseCorrection &request,
                                 LaplaceOperator &laplace_op,
                                 const MaterialOperator &mat_op,
                                 const SurfacePostOperator &surf,
                                 std::span<const Vector> V);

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
// record (owner, OwnerList row, run, cause, word, served and thin energies per Type in J,
// the cell form's energies and word and, one column a boxed target entry box_<index>, its
// thin energy of the box's Type inside the box (WR-R31)) of each source.
void WriteServedOwnersTable(const std::string &path, const ServedSolve &solve,
                            std::span<const SourceRawEnergies> raw);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_ELECTROSTATIC_SERVING_HPP
