// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_SOLVE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_SOLVE_HPP

#include <array>
#include <cstddef>
#include <cstdint>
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
#include "models/identificationv2servingplacingpass.hpp"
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

// THE SOLVED FIELDS OF A RUN AS THE SERVING READS THEM (W6a), one a field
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
  PlacingSettings placing;  // where the stored 3D models are placed (the serving's rule)
  // The bytes the Maxwell serving's key's pass may keep of its fields' terms (each field's
  // node sum, KeptTermsFields): the batch law's slack; infinity (no law read): all of them.
  double kept_terms_bytes = std::numeric_limits<double>::infinity();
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
// THE STORED ENTRY THAT SERVED A RECORD (WR-R47 (2)): the index's list ("Entries3D" or
// "Sections"), its row's key and the build's name; all empty where the record is not
// served (RecordServed).
struct StoredEntryName
{
  std::string list, key, build;
};
// Per record its StoredEntryName: ServedBuildOf, then that build's row of `index` by name
// (on the root). A served build without a row of the index: std::logic_error.
std::vector<StoredEntryName> StoredEntriesOf(std::span<const ServedRecord> records,
                                             const ServedEnergies &served,
                                             const StoreIndex &index);
// THE SERVED BUILDS' RECORDS HELD BY A RUN (the stored entries read once a run, not once a
// batch): on the root, per build name its MA record (MaRecordOf) and its StoredEntryName
// (its index row's list and key); `store` the store they were read from (empty before the
// first read). An object of the run holds it (a Maxwell run's batches; an electrostatic
// serving's one call), never the process: a new run reads again.
struct ServedBuildRecords
{
  fs::path store;
  std::map<std::string, std::optional<MaRecord>> ma;
  std::map<std::string, StoredEntryName> entry;
};
// THE SERVED BUILDS NOT YET HELD (collective): the builds of the served records of `served`
// absent from `held` (the root's list in the order met). A 3D build the route's checked
// entries hold is answered on the root from them (its MA record by MaRecordOf of the
// convergence and the key the store read checked before the solve: no file is read for it,
// so a library changed under the run changes nothing of it; ruling CCP-R87). The others,
// the i-th read JSON-only by rank i mod the ranks (ReadStoredBuild, MaRecordOf; the index
// on the root alone, a rank's rows by IndexRowsOfNames); a build the route keeps the
// checked files of (the section pass served it from them) read from them, opening no
// entry.json, whatever its row says now; the answers kept on the root with each build's
// index list and key. A held store other than route.store, a build not in the index or
// refused at its read, an answer naming no listed build or a listed build left unanswered:
// std::logic_error on every rank. Its stage line.
void ReadServedBuildRecords(MPI_Comm comm, const ServingRoute &route,
                            const StoreReadOptions &options, const ServedEnergies &served,
                            ServedBuildRecords &held);
// Per record its StoredEntryName from `held` (on the root; std::logic_error: a served
// record's build not held): StoredEntriesOf on the index the builds were read with.
std::vector<StoredEntryName> StoredEntriesOf(std::span<const ServedRecord> records,
                                             const ServedEnergies &served,
                                             const ServedBuildRecords &held);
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
// THE SERVED SHARE OF THE RUNS WITH PLACES NOT READ at part f per Type (review B m5;
// ContactCounts::unread_served_share): the served energy of the records of the runs with an
// unread run, place or blind group, over that of every served record at f (0: none served).
std::array<double, kServedTypes>
UnreadRunsServedShare(std::span<const ServedRun> runs,
                      std::span<const ServedRecord> records, std::size_t f);

// THE SERVING OF ONE PART ON THE ROOT: its totals (V2TotalsOf, then ConsistentTotalOf), its
// per-entry rows, the ledgers' identities (against P4's own ledger of the cut), the device
// cells' boundary wedges, MA's numbers and the contact check's counts.
struct ServedPartResult
{
  V2Totals totals;
  V2Rows rows;
  ServingLedgerCheck check;
  std::int64_t boundary_wedges = 0;
  MaServed ma;
  ContactCounts contacts;
  FieldPlacingSummary placing;  // the stored models' placing at the part (acted or not)
};
struct ServedSolve
{
  PlanLedger plan;
  std::vector<ServedRecord> records;
  std::vector<ServedPartResult> parts;
  // Per record of `records`, its walls' h / R (WallsCensus; NaN: not read; on the root).
  std::vector<double> walls;
  // Per record of a section run of two pieces of places or more (keyed by its index), its
  // pieces' served sums by Type (WallsCensus::PlacesPieces; on the root).
  std::map<std::size_t, std::vector<std::array<double, kServedTypes>>> places_pieces;
  // WR-R31 (addition): the boxed target entries' indices (entry order) and, per boxed
  // entry, each record's thin energy of the box's Type inside its box at the record's part
  // (J).
  std::vector<int> boxed_entries;
  std::vector<std::vector<double>> box_thin;
  // WR-R47 (2), WR-R42: per record its canonical owner c (the OwnerCells axis: geometry
  // row[c] = its OwnerList row; -1: no row, a section home's run, keyed by its run) and,
  // per boxed entry, each record's served energy given to the box (J; 0: none).
  std::vector<std::int64_t> owner_c;
  std::vector<std::vector<double>> box_served;
  // WR-R47 (2): per record the stored entry that served it (StoredEntriesOf; on the root).
  std::vector<StoredEntryName> stored_entry;
};

// THE RECORDS' CANONICAL OWNERS (WR-R47 (2)): per record the c with row[c] its OwnerList
// row (row: the owner cells' geometry, one OwnerList row a canonical owner); -1 where it
// has no row (a section home's run, keyed by its run) or a row the geometry does not hold.
// A row held by two c: std::logic_error.
std::vector<std::int64_t> CanonicalOwnersOf(std::span<const std::int32_t> row,
                                            std::span<const ServedRecord> records);

// THE RUN'S SERVING AFTER THE SOLVE (W6a; contract 1 S8-S11): the plan on the root
// (PlanServing); ServeEnergies over every part at once; P4's cut again (CutSurfaceCells
// from route.cells_input); the class table on the root (CellClassTableOf), broadcast; the
// cell ledgers (ServingCellLedgers, the density times joule); per part on the root
// RawByType, V2TotalsOf, CheckServingLedgers, V2RowsOf; the device pieces once
// (DevicePiecesOf), the parts' DeviceCellsAt and their energies a group at a time
// (PotentialDeviceCellEnergies: the parts in a row of one geometry on one space, one
// streamed build of the rules a group, never held, PotentialDensity of each part's
// potential on one table of gradients, to_joule joule / volt^2), then ConsistentTotalOf
// with E_raw = raw_total times joule; MA's numbers (MaServedOf). The results on the root
// (empty elsewhere). A defect on any rank is told on every rank (std::runtime_error or the
// callees' own exceptions, the same on every rank). Collective.
ServedSolve ServeSolvedRun(mfem::ParMesh &mesh, const ServingRoute &route,
                           std::span<const SolvedPart> parts, const SolvedRun &run);

struct PotentialDeviceCellCounts;  // identificationv2servingdevice.hpp

namespace internal
{
// THE ROOT'S PER-PART COUNTS OF ServeSolvedRun (after the device cells' energies; declared
// here for its unit case): on the root, for every part f of `parts`, out.parts[f]'s
// boundary wedges (device's at f) and its contact check's counts (served.contacts[f], none:
// ContactCounts{}; the section runs' share added, AddSectionContactCounts; the served share
// of the runs with places not read, UnreadRunsServedShare); nothing on another rank.
void SetPartsWedgesAndContacts(bool root, std::span<const SolvedPart> parts,
                               const PotentialDeviceCellCounts &device,
                               const ServedEnergies &served, ServedSolve &out);
}  // namespace internal

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_SOLVE_HPP
