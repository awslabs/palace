// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_SOLVE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_SOLVE_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "models/cutcellrule.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2servingcells.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "models/identificationv2servingtotals.hpp"

namespace mfem
{
class ParGridFunction;
class ParMesh;
}  // namespace mfem

namespace palace::identv2
{

// MA'S BAR ON A SERVED MODEL'S STORED ESTIMATE (ruling WR-R12 QA): a served build's MA is
// within the bar when its convergence record's tail bound b_conv (entry.json convergence.
// types.MA, the estimated remaining discretisation error of the stored MA) is at most 2
// percent and its ratio r at most the record's r_bar. Basis: the sections rehearsal of the
// rebuild, where 476 of 486 sections pass at 2 percent (the other 10 by their ratio). MA is
// reported, not graded: the bar moves no value and no summary word; a record beyond it
// stays served and its MA rows carry the flag MA-LIBRARY-UNCONVERGED.
inline constexpr double kMaLibraryConvergenceBar = 0.02;

// THE SOLVED FIELDS OF A RUN AS THE SERVING READS THEM (lane idv2-wire, W6a), one a field
// part (an electrostatic excitation: part 0 of field f): its potential IN VOLTS (the walk,
// the stations and the device cells read it; a stored Q is J per V^2), Palace's field
// energy and, per target entry in OwnerCellsTargetsOf's order, Palace's interface energy,
// both in PALACE'S UNITS (SolvedRun::joule converts them, here alone).
struct SolvedPart
{
  const mfem::ParGridFunction *potential = nullptr;
  double raw_total = 0.0;
  std::vector<double> raw_entry;
};

// THE RUN'S INPUTS BESIDE THE FIELDS: the target entries (OwnerCellsTargetsOf) and the
// density degree (DensityDegree) of P4's cut, nm and um of one mesh unit; the density of a
// sample in Palace's units (Palace's interface coefficient of the entry's Type at part f:
// its weighted sum over an entry's faces is that entry's raw_entry) and the permittivity
// of an element attribute (the material operator's, Palace's units); volt and joule: the V
// and J of one Palace unit of potential and energy (the cells' integral of a potential in
// volts is then in J times volt^-2 joule); the serving's settings and the store's options.
// density_part: called on every rank before part f's first density (ServingCellLedgers'):
// the caller's collective work of that part (W6b: Palace's E); none: nothing.
struct SolvedRun
{
  std::vector<owners::TargetEntry> entries;
  int density_degree = 0;
  double nm_per_unit = 0.0, um_per_unit = 0.0;
  SurfaceDensity density;
  DensityPart density_part;
  cutcell::Permittivity epsilon;
  double volt = 1.0, joule = 1.0;
  ServingRunSettings settings;
  StoreReadOptions options;
};

// MA'S NUMBERS OF ONE PART (WR-R12 QA; J, over the SERVED records): beyond, the thin MA
// energy theta_MA of the records whose build is beyond kMaLibraryConvergenceBar, and per
// target entry its part (a boxed entry's inside its box, WR-R31); ungraded, that of the
// records whose build has no convergence record; graded, that of those with one, and over
// them the theta_MA-weighted mean and the largest b_conv (0: none).
struct MaServed
{
  double beyond = 0.0, ungraded = 0.0, graded = 0.0, mean_b_conv = 0.0,
         largest_b_conv = 0.0;
  std::vector<double> beyond_entry;
};

// A BUILD'S MA RECORD (entry.json convergence: types.MA's b_conv and r, and r_bar); nullopt
// where the entry has no convergence record (convergence null). std::runtime_error: a
// record without those numbers. Within(): b_conv <= kMaLibraryConvergenceBar and r <=
// r_bar.
struct MaRecord
{
  double b_conv = 0.0, r = 0.0, r_bar = 0.0;
  bool Within() const { return b_conv <= kMaLibraryConvergenceBar && r <= r_bar; }
};
std::optional<MaRecord> MaRecordOf(const nlohmann::json &entry);
// THE BUILD OF A SERVED RECORD: a run's (record.run >= 0) ServedRun::build; a stored-model
// owner's own record its cover's taken candidate's build. std::logic_error: none found.
const std::string &ServedBuildOf(const ServedRecord &record, const ServedEnergies &served);
// THE MA RECORDS OF THE SERVED BUILDS, READ OVER THE RANKS AND KEPT FOR THE RUN: the root's
// distinct served builds (RecordServed; ServedBuildOf) that are not kept yet are dealt over
// the ranks in the order they are met (the i-th to rank i mod P); each rank reads its
// builds' entries, JSON only (ReadStoredBuild; MaRecordOf), and the root keeps every record
// by build name for the run's later calls on the same store (a build's record is the
// library's). Returns the kept records (the root's; empty elsewhere). A build that is not
// in the index or is refused at this read, on any rank, is told on every rank. Its stage
// line. Collective.
const std::map<std::string, std::optional<MaRecord>> &
ServedMaRecords(MPI_Comm comm, const ServingRoute &route, const StoreReadOptions &options,
                const ServedEnergies &served);
// MA'S NUMBERS OF PART f from the root's records after V2TotalsOf (record.thin[MA] is
// theta_MA(k)) and the ledger of that part (theta_e(k) per MA entry e: slot e, a boxed
// entry's slot n + e): `ma` by
// build name (every served record's build present: std::logic_error otherwise).
MaServed MaServedOf(std::size_t f, std::span<const ServedRecord> records,
                    const ServedEnergies &served,
                    const std::map<std::string, std::optional<MaRecord>> &ma,
                    const owners::CellLedger &ledger,
                    std::span<const owners::TargetEntry> entries);

// THE CONTACT CHECK'S COUNTS OF ONE PART (ContactCounts,
// identificationv2servingenergies.hpp): the section runs' share of part f
// (ServedRun::contact, ::sliver), added to `counts`.
void AddSectionContactCounts(std::span<const ServedRun> runs, std::size_t f,
                             ContactCounts &counts);

// THE SERVING OF ONE PART ON THE ROOT: its totals (V2TotalsOf, then ConsistentTotalOf), its
// per-entry rows, the ledgers' identities (against P4's own ledger of the cut), the device
// cells' boundary wedges, MA's numbers and the contact check's counts.
// PROTOTYPE ONLY (form V3): WHAT THE RUN SAYS OF A FIELD'S PLACING (the root's; the
// field's block of palace.json and a log line; absent with the key All). `all_why` not
// empty: every placement placed and booked, why. Else: the 3D owners, those the line kept
// and the sample took, the placements of the field's batch (the union of its fields'
// sets), the key's near-edge energy N_T and the thin energy not placed a Type, and THE
// ESTIMATE D +- s (EstimateNotPlaced; the run prints 5 s) of what the owners not placed
// would have added to the Type's corrected total.
struct FieldPlacingSummary
{
  int mode = kPlacingAll;
  std::string all_why;
  std::int64_t owners = 0, kept = 0, sampled = 0, batch_placed = 0;
  std::array<double, kServedTypes> near_edge{}, thin_not_placed{}, D{}, s{};
};

struct ServedPartResult
{
  V2Totals totals;
  V2Rows rows;
  ServingLedgerCheck check;
  std::int64_t boundary_wedges = 0;
  MaServed ma;
  ContactCounts contacts;
  std::optional<FieldPlacingSummary> placing;  // PROTOTYPE ONLY (V3); none: the key All
};

// PROTOTYPE ONLY (form V3; rulings CP-R18, CP-R19, CP-R21): THE PLACING OF A BATCH BY
// ENERGY, formed BEFORE any stored model is placed. On the root one raw record a plan
// placement and a class table of those records alone (no cover, no run record: every
// sample of a 3D owner's region takes its record's label); per field F the caller's
// ledger of that classifier (`ledger_of`: ServingCellLedgers at one part with field F's
// density; `keys` kept over the fields: one table); on the root PlacingKeySums and
// PlaceByEnergy (the canonical key = the owner's OwnerList row). `booked.booked`: placement
// i at part F * field_parts + p for every field F that keeps or samples its owner.
// EVERYTHING PLACED (all_why, said in the log; no ledger formed): the key All; fewer
// placements than PlacingSmallCount(m); a boxed target entry (the key is formed on the
// unboxed entries: a box must not lose owners that are small against the whole device);
// the last two not looked at by the forced forms. Collective; a throw on the root is told
// on every rank.
struct BatchPlacing
{
  int mode = kPlacingAll;
  std::string all_why;                                      // every rank's
  std::vector<FieldPlacing> fields;                         // the root's, one a field
  std::vector<std::array<double, kServedTypes>> near_edge;  // the root's: the key's N_T
  std::int64_t owners = 0, placed = 0;  // the root's: the placements; the batch's union
  PlacingBooked booked;
  bool On() const { return mode != kPlacingAll && all_why.empty(); }
};
using PlacingLedgerOf = std::function<owners::CellLedger(
    std::size_t F, const CellClassifier &classify, LedgerKeys &keys)>;
BatchPlacing PlaceBatchByEnergy(MPI_Comm comm, const ServingRoute &route,
                                const ServingPlan &plan, const SurfaceCells &cells,
                                int mode, std::size_t fields, std::size_t field_parts,
                                double to_um, const PlacingLedgerOf &ledger_of,
                                const owners::SegmentGrid *grid = nullptr);
// THE SUMMARY OF FIELD F on the root after its totals: `table` its class table (its
// records at part `part` of the table), `gains` RecordGains of its ledger: delta of a
// sampled owner = its own record's gain plus, where a section cause serves it, its station
// runs' records' gains (what the full route booked for its region less its thin energy
// there); EstimateNotPlaced.
FieldPlacingSummary
PlacingSummaryOf(const BatchPlacing &placing, std::size_t F, const ServingRoute &route,
                 const ServingPlan &plan, const CellClassTable &table, std::size_t part,
                 std::span<const ServedRecord> records,
                 std::span<const std::array<double, kServedTypes>> gains);
// The summary's log line and its block of palace.json.
std::string PlacingLine(const FieldPlacingSummary &summary, std::size_t F,
                        const std::array<double, kServedTypes> &corrected);
nlohmann::json PlacingJson(const FieldPlacingSummary &summary);
struct ServedSolve
{
  PlanLedger plan;
  std::vector<ServedRecord> records;
  std::vector<ServedPartResult> parts;
  // WR-R31 (addition): the boxed target entries' indices (entry order) and, per boxed
  // entry, each record's thin energy of the box's Type inside its box at the record's part
  // (J).
  std::vector<int> boxed_entries;
  std::vector<std::vector<double>> box_thin;
};

// THE RUN'S SERVING AFTER THE SOLVE (W6a; contract 1 S8-S11): the plan on the root
// (PlanServing); ServeEnergies over every part at once; P4's cut again (CutSurfaceCells
// from route.cells_input); the class table on the root (CellClassTableOf), broadcast; the
// cell ledgers (ServingCellLedgers, the density times joule); per part on the root
// RawByType, V2TotalsOf, CheckServingLedgers, V2RowsOf; the device pieces once
// (DevicePiecesOf), per part DeviceCellsAt and DeviceCellEnergies (PotentialDensity of the
// part's potential, to_joule joule / volt^2), then ConsistentTotalOf with E_raw = raw_total
// times joule; MA's numbers (MaServedOf). The results on the root (empty elsewhere). A
// defect on any rank is told on every rank (std::runtime_error or the callees' own
// exceptions, the same on every rank). Collective.
ServedSolve ServeSolvedRun(mfem::ParMesh &mesh, const ServingRoute &route,
                           std::span<const SolvedPart> parts, const SolvedRun &run);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_SOLVE_HPP
