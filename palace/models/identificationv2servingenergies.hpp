// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include <mpi.h>
#include "models/identificationv2field.hpp"
#include "models/identificationv2problems.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2walk.hpp"

namespace mfem
{

class ParGridFunction;
class ParMesh;

}  // namespace mfem

namespace palace::identv2
{

//
// THE ENERGIES OF THE SERVING (lane idv2-wire, commit W3; contract 3.1, 5): after the
// solve, all field parts in one batch, each rank serves the stored-model owners of its
// block: the candidate taken, its frame checked, its sub-slots assigned, its wall located,
// walked and projected in chunks, its groups read, its amplitudes and energies formed.
// The run-time words DRIVE and SLOTS (once a mesh) and CONDUCTORS (per field part) send an
// owner to the fallback of its own station runs.
//

// THE WALK'S CHUNK (contract 2: never a chip's placed walls at once): a rank walks its
// block's applied placements in consecutive chunks of at most this many stored triangles
// (a larger placement is a chunk of its own); every rank makes as many walk calls as the
// rank with the most chunks (empty blocks elsewhere).
inline constexpr std::int64_t kServingTriangleBudget = 1000000;

// THE CHUNK'S BYTES (a memory law, not physics; no value depends on a chunk's size): what
// a rank's chunk holds in flight grows with its stored triangles AND with the field parts
// of the batch, so the budget in triangles follows from a budget in BYTES (ChunkRankBytes
// below: the run's scale a rank, with a floor, inside a share of the node's headroom); a
// stored triangle costs `once` bytes whatever the parts and `a_part` bytes a field part:
// - kChunkBytesProjected (a scalar field's walls: the located wall, the visits, the
//   seven-point values): 768 B and 176 B a part;
// - kChunkBytesLines (a Maxwell field's walls): about 14 line pieces a stored triangle
//   (counted: printed for every run as the stage line's counts; 13.86 on the second
//   chip): a piece's 48 B on its cell's rank, its 56 B record sent and got, its 48 B on
//   the owner, the visit: 2,048 B; a part: a piece's value once on its cell's rank and
//   once on its owner while the gather runs (GatherLinePiecesInPlace): 2 x 8 B x 14 =
//   224 B.
// The budget: floor(rank_bytes / (once + a_part x parts)) triangles, never above `most`
// (the settings' triangle budget), at least 1 (a placement larger than it is a chunk of
// its own).
struct ChunkBytes
{
  double once, a_part;
};
inline constexpr ChunkBytes kChunkBytesProjected = {768.0, 176.0};
inline constexpr ChunkBytes kChunkBytesLines = {2048.0, 224.0};
std::int64_t ChunkTriangleBudget(std::int64_t most, std::size_t parts,
                                 const ChunkBytes &bytes, double rank_bytes);

// THE BYTE LAWS' BASE: THE HEADROOM (memory laws, not physics; no value depends on them):
// what a node can still take, never what the run holds (a share of the run's own resident
// memory shrinks with every byte the route saves: three fields a batch became one). A
// node's headroom: its total memory less the sum of its ranks' resident memory, never
// above what the node reports as available (a node shared with other processes) when
// that was read (positive), never below 0; -1 when the total is not a positive number
// (nothing read: unknown).
double HeadroomBytes(double total_bytes, double resident_bytes, double available_bytes);
// THE NODE WITH THE LEAST HEADROOM (collective): each rank reads its node's MemTotal and
// MemAvailable (/proc/meminfo; 0 where one cannot be read) and its own resident memory;
// `bytes` is the least HeadroomBytes over the nodes (-1: unknown on some node); beside
// it: the least total, the most and the least resident (a node's sum) and the least
// available over the nodes, and the most ranks on a node.
struct NodeHeadroom
{
  double bytes = -1.0, total = 0.0, resident_most = 0.0, resident_least = 0.0,
         available = 0.0;
  long ranks = 1;
};
NodeHeadroom GetNodeHeadroom(MPI_Comm comm);
// THE SHARE: what the laws count (a batch's held fields with one chunk of the stored
// models; a rank's chunk; a rank's round of the section pass's values) may take
// kHeadroomShare of the headroom. Derived from the counts: with one field held a batch
// counted 7.01 GiB a node on the second chip while the serving rose by 55 to 73 GiB a
// node: the laws count one byte in 11.4 of what the serving takes.
inline constexpr double kHeadroomShare = 1.0 / 12.0;
// A RANK'S CHUNK AND ROUND IN BYTES: THE RUN'S SCALE A RANK (kChunkResidentShare of what
// the node's ranks hold, over its ranks: a run of few ranks holds much a rank, and every
// round has a cost of its own), AT LEAST kChunkBytesLeast (what a chunk needs whatever
// the run holds: a placement is never cut; the second chip's mean placement is 52.6 MB
// at 6 field parts and 59.6 MB at 8 by kChunkBytesLines), NEVER ABOVE THE SHARE OF THE
// HEADROOM over the node's ranks when the headroom is known (not negative; it wins over
// the floor on a full node), at least 1 byte (a chunk of one triangle, a round of one
// item).
inline constexpr double kChunkResidentShare = 0.05;
inline constexpr double kChunkBytesLeast = 64.0 * 1024.0 * 1024.0;
double ChunkRankBytes(double headroom_bytes, double resident_bytes, long ranks);

// THE MEAN PLACEMENT'S STORED TRIANGLES (for the batch's byte law, MaxwellBatchFields):
// of the root's serving plan `plan` (formed once a run by the caller and kept; nullptr on
// the other ranks, and on the root where it could not be formed): the root reads the
// store's index; each placement's work (PlacementWork: the stored triangles of its first
// built candidate) is read over the ranks; the mean over the placements with any,
// broadcast; 0 when there is none or when the plan or the index is not there (never a stop
// here: the serving tells its own; the same 0 on every rank). Collective.
double MeanPlacementTriangles(const ServingRoute &route, const ServingPlan *plan,
                              const StoreReadOptions &options, MPI_Comm comm);

// The run-time words of the fallback (contract 4, 5; design note 8.4, 19.9, 21), beside
// application.hpp's kSubSlotRefusalReason (SLOTS).
inline constexpr const char *kDriveWord = "DRIVE";
inline constexpr const char *kConductorsWord = "CONDUCTORS";
inline constexpr const char *kNoSharedGroupWord =
    "NO-SHARED-GROUP";  // the reader's (P7-R31)
// The Types' names in their order of record (the stored responses' and kServedTypes's).
inline constexpr std::array<const char *, kServedTypes> kServedTypeNames = {"SA", "MS",
                                                                            "MA"};

// The serving's settings of one mesh: the matching tolerance t (um, the sub-slots' bound:
// kMatchingToleranceR R), um to the mesh's unit, the walk's settings (mesh units), the
// chunk's budget.
struct ServingSettings
{
  double t_um = 0.0;
  double length_scale = 1.0;
  WalkSettings walk;
  std::int64_t triangle_budget = kServingTriangleBudget;
};

// ONE APPLIED PLACEMENT AT ONE FIELD PART: the group potentials (V_ref first; CONDUCTORS:
// `groups.conductors`, no amplitudes and no energies at this part), the amplitudes a =
// (alpha, beta) in the stored row order and the energies over the owned sub-slots per Type
// (OwnedSlotEnergies's order of record); per assigned sub-slot (sp.sub_slots' order) its
// own energies (OwnedSlotEnergies on that sub-slot alone: the per-entry rows' units);
// `cell` the cell form's energy over the assigned sub-slots (OwnedCellEnergy; 0 where the
// build's cell form is not D-READ: the energy-consistent total's stored side, W5). The load
// is not kept.
struct PlacementField
{
  GroupPotentials groups;
  std::vector<double> amplitudes;
  std::vector<TypeEnergy> energies;
  std::vector<std::vector<TypeEnergy>> slot_energies;
  double cell = 0.0;
  // THE CONTACT CHECK (WR-R32): the readable pieces' largest departure (NaN: not read);
  // beyond kContactRunBar the placement is CONDUCTORS at this part.
  double contact = std::numeric_limits<double>::quiet_NaN();
};

// THE CELL FORM'S ENERGY OF A MEMBER (W5; page F8; EC (e1)): SUM over `owned_slots` of
// a^T D_s a (ResponseEnergy, the one form's energy) of a D-READ cell, in that order;
// std::logic_error where the cell is not D-READ or a slot holds no arrays of it.
double OwnedCellEnergy(const StoredCell &cell, std::span<const double> a,
                       std::span<const int> owned_slots);

// ONE PLACEMENT OF A RANK'S BLOCK AFTER THE SERVING: `by` kStoredModel (applied: one record
// a field part), kSectionDrive or kSectionSlots (the run-time fallback, `word` DRIVE or
// SLOTS), kSectionUnanchored (none passes and one was refused NO-SHARED-GROUP: a Maxwell
// run's, its own runs, WR-R4) or kRaw (none passes: `word` NOT-BUILT or STAMP); the
// passed-over candidates' words in rank, each its own refusal's; `drive`: its vertices and
// rule points held by none (or a rule point twice); `cover`: per polyline of the taken
// candidate's mapped stretch, AssignSubSlots' covered intervals (um; empty: none taken);
// `spans` per polyline AssignSubSlots' spans (its order) and `span_unit` each span's
// sub-slot as its index in sp.sub_slots (the per-entry rows' unit); `cell_word` the taken
// build's cell state in words (CellStateWord; empty: none taken).
struct PlacementServing
{
  ServedBy by = ServedBy::kStoredModel;
  std::string word;
  std::vector<std::string> passed_over;
  std::size_t drive = 0;
  std::vector<PlacementField> fields;
  std::vector<std::vector<std::array<double, 2>>> cover, spans;
  std::vector<std::vector<std::int64_t>> span_unit;
  std::string cell_word;
  bool sliver = false;  // a contact piece of its wall not readable (CONTACT-SLIVER, WR-R32)
  // Its taken build's SHEET contacts the lookup's group map did not read (WR-R50): not
  // read.
  std::size_t unread_contacts = 0;
};

// THE TAKING OF ONE OWNER'S MODEL (contract 3.1; ruling P6-R24), not collective: its
// candidates in rank, each by its own member placement, read through ServeCandidates one
// at a time (held: read once, kept); the first that passes is taken (`sp.taken`), its frame
// composed again against the lookup's (ServedFrameDiffers: a defect, std::logic_error), its
// sub-slots assigned on its mapped stretch (AssignSubSlots on each polyline at t_um, the
// slots united in their order: `sp.sub_slots`, `uncovered` summed, `excess` the largest a
// side). Sets `out` by, word and passed_over: SLOTS where no sub-slot is assigned or an
// EXCESS exceeds kSubSlotEndBound t (UNCOVERED alone is OWN-STRETCH, ruling P7-R72).
void TakeStoredModel(ServedPlacement &sp, HeldEntries &held, const fs::path &store,
                     const StoreIndex &index, const StoreReadOptions &options, double t_um,
                     PlacementServing &out);

// A WALKED CHUNK FOR A SECOND CONSUMER (ruling WR-R4 (2): the Maxwell form reads its line
// pieces on the same walk): the chunk's placements (their indices in `block`, their placed
// form with the owned sub-slots), located and walked, the held entries and the block's
// records (WR-R7: writable; member p's is serving[members[p]]). The consumer is called on
// every rank once a chunk (an empty chunk too), after the chunk's own records are set, and
// once more after the last chunk (`last`: no member, the whole block's records): it may be
// collective; what it sets is read when the fallback set is formed.
struct WalkedChunk
{
  const std::vector<std::size_t> &members;
  const std::vector<Placement> &placements;
  const LocatedWalls &located;
  const WalkedWalls &walked;
  const HeldEntries &held;
  std::vector<PlacementServing> &serving;
  bool last = false;
};
using ChunkConsumer = std::function<void(const WalkedChunk &)>;

// THE STORED MODELS OF A RANK'S BLOCK (contract 3.1, 5; design note 19.4, 19.5): each
// placement taken (TakeStoredModel; a defect on any rank stops every rank, named); the
// applied ones walked in chunks (LocatePlacedWalls, WalkPlacedWalls, ProjectPlacedWalls,
// EvaluatePlacedVertices); DRIVE; per field part the groups (ReadGroupPotentials at
// `excitation`, the part's largest potential), the amplitudes (ProjectWallLoad) and the
// energies (OwnedSlotEnergies on the sub-slots). One record a placement of `block`, in its
// order. Scalar fields (none: the walk alone, for `consumer`). Collective.
std::vector<PlacementServing>
ServeStoredModels(mfem::ParMesh &mesh, std::vector<ServedPlacement> &block,
                  HeldEntries &held, const fs::path &store, const StoreIndex &index,
                  const StoreReadOptions &options,
                  std::span<const mfem::ParGridFunction *const> fields,
                  std::span<const double> excitation, const ServingSettings &settings,
                  const ChunkConsumer &consumer = {});

// THE GROUP POINTS OF A SECTION RUN, in the section frame (ruling WR-R5; the contract's
// erratum E1): per wall group k its widest interval of `p` among the SMP groups
// `smp_groups[k]` (the entry's rep_conductors, ruling WR-R30; ties: the own sheet before
// the facing, then the smallest x0), its point at y 0 on the own sheet or y
// g on the facing one: an interval closed at both ends its midpoint, std::nullopt (GROUPS)
// when it is not wider than 2 t (no guaranteed point on the device's metal); a half-open
// interval (x0 = -a or x1 = a to half a pm: its metal runs to the section's edge) 2 t
// inside its one closed end, std::nullopt too when it is not wider than 2 t (ruling
// WR-R53: that point would lie beyond the piece); open at both ends its midpoint. A group
// with no interval: std::nullopt. Lengths um.
std::optional<std::vector<std::array<double, 2>>>
SectionGroupFramePoints(const SectionProblem &p,
                        std::span<const std::vector<int>> smp_groups, double t_um);

// The same placed at each station of a run (FrameOfStation at `metal_side` and
// SectionStationSz(substrate_side), the member's own sheet side alone, WR-R22; PlacedKnot
// in um), from the served section entry's SMP: per group its points, one a station, in
// station order (GroupPoints of ApplySectionsAtStations). Empty: GROUPS (that function's
// own word for it). Throws std::runtime_error where the entry's SMP is refused by
// ReadSmpSectionProblem, std::logic_error SECTION-FRAME where a station's frame would place
// the section's own substrate off the member's substrate side (the guard, WR-R22 (iii)).
std::vector<std::vector<double>> SectionGroupPoints(const StoredBuild &section,
                                                    std::span<const Station> stations,
                                                    int metal_side, int substrate_side,
                                                    double t_um);

// A SERVED RECORD (contract 3): the declarations' per-owner record of one field part and,
// for a section run's record, the run's index in HandOver::runs (-1 else): a section
// home's run (record.owner -1) or a run of a 3D owner's own (its NOT-BUILT model or its
// run-time fallback: record.owner that owner). `units`: per unit of the per-entry rows
// (WR-R9 Q12 (A)) its served energy by Type (the order of record; a Type the unit stores
// none of: 0): a placement's assigned sub-slots (sp.sub_slots' order), a run's
// sub-intervals (in order; a left-out one 0); empty where the part formed none (raw,
// CONDUCTORS, a second consumer's part): then the record is the unit. THE CELL FORM (W5;
// page F8): `cell_word` the served build's cell state in words (CellStateWord: D-READ,
// D-ABSENT, D-REFUSED <cause>; empty: not judged); where D-READ, record.cell_stored is its
// energy at this part (J: a placement's a^T D a over its assigned sub-slots, a run's
// SUM w_j a_j^T D a_j over the p + 1 stations of its served sub-intervals), else
// record.pieces_without_d counts its pieces (a placement's assigned sub-slots; a run: 1).
struct ServedRecord
{
  OwnerRecord record;
  std::int64_t run = -1;
  std::vector<std::array<double, kServedTypes>> units;
  std::string cell_word;
  // Its device cells' energy formed (DeviceCellEnergies: a slot of the record occurs); a
  // D-READ record without it stays out of E_cons (WR-R17 (3)).
  bool cell_device_evaluated = false;
};

// THE RECORDS OF ONE PLACEMENT, one a field part ({f, 0}, f < parts): its cause and word;
// at a part whose groups spread kSectionConductors, CONDUCTORS; served = its energies per
// Type in the order of record (SA, MS, MA; a Type the entry does not store: a defect,
// std::logic_error); departure = its groups' largest spread there (V); the residual is not
// formed here (0). `row`: the owner's OwnerList row.
std::vector<ServedRecord> RecordsOfPlacement(const ServedPlacement &sp,
                                             const PlacementServing &s, std::int64_t row,
                                             std::size_t parts);

// THE CANONICAL GATHER (design note 19.7; WR-R4 (2): any field part's records): every
// rank's records on the root ordered by (the hand-over owner, its own record before its
// runs' by run; then the section homes' runs by run), then field and part; empty
// elsewhere. Collective.
std::vector<ServedRecord> GatherServedRecords(const std::vector<ServedRecord> &records,
                                              MPI_Comm comm);

// A defect raised on some ranks (an exception's text), told on every rank before the next
// collective: every rank throws std::runtime_error with the texts gathered on the root.
void StopOnAnyRank(MPI_Comm comm, const std::string &local_error);

// A STAGE'S PARTS BY RANK (the stage lines' addition): seconds a rank adds under a name
// while a stage runs (ServingPartAdd; ServingPartTimer adds the time it lived), told once
// in the stage's line as '<name> X s on the slowest rank, Y s on the mean rank; ...' in the
// order the root first added them (ServingPartsWords: collective; a rank answers the
// root's names, 0 for one it never added; the list is emptied). A part inside a
// collective call counts the rank's wait for the others with its own work.
void ServingPartAdd(std::string_view name, double seconds);
std::string ServingPartsWords(MPI_Comm comm);
// THE BATCH'S OWN HIGH-WATER SUM (PROTOTYPE, log only; DESIGN-15 (3); a prototype's line,
// never product text as it is): between Reset and Words each rank keeps the largest
// CURRENT resident size (memory_reporting::GetCurrentMemory) it reads at its part points
// (every ServingPartAdd, at most once in 20 ms, and every ServingPartsWords); Words
// (collective; it ends the keeping): the sum over the ranks, the sum on the node with the
// most, the largest rank: what the log's peak-memory table would hold for these stages
// alone had no earlier stage set a higher mark (a floor: a rise and fall between two part
// points is not read). No value reads it. BY STAGE (DESIGN-16): while the keeping is on,
// every ServingPartsWords carries two more counts (bytes): a rank's largest sample since
// the last parts line, and the rise of its own largest size since then (the rises of a
// batch sum to at most the end line's sum); a third count: the ranks that rose by 1 MiB or
// more. SampleNow: the keeper's sample at once (every stage line; before a give-back).
void ServingOwnPeakReset();
void ServingOwnPeakSampleNow();
std::string ServingOwnPeakWords(MPI_Comm comm);
class ServingPartTimer
{
  std::string_view name;
  std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();

public:
  explicit ServingPartTimer(std::string_view name_) : name(name_) {}
  ServingPartTimer(const ServingPartTimer &) = delete;
  ServingPartTimer &operator=(const ServingPartTimer &) = delete;
  ~ServingPartTimer()
  {
    ServingPartAdd(
        name,
        std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
  }
};
// THE BYTES A LIST HOLDS, BY THE HEAP'S OWN COUNT (log only): this rank's heap bytes in use
// (ServingHeapBytes) when the object dies less when it was made, added as the count
// '<name> bytes (count)' of the running stage's parts: what was allocated in between and
// still lives (the allocator's count, its headers included; below zero where more was
// freed than allocated: told as it is). Not inside a loop: a reading walks the heap's bins.
class ServingBytesScope
{
  std::string name;
  double before;

public:
  explicit ServingBytesScope(std::string_view name_);
  ServingBytesScope(const ServingBytesScope &) = delete;
  ServingBytesScope &operator=(const ServingBytesScope &) = delete;
  ~ServingBytesScope();
};
// A STAGE LINE BETWEEN THE STAGES THAT PRINT THEIR OWN (the batch form's places without
// one): PrintServingStage's line of the root's seconds since `lap`, read after the
// collective that tells the ranks' parts (so the slowest rank's end is inside them), with
// the parts the ranks added since the last line ('<what> (its parts: ...)'); `lap` becomes
// now. Collective; log only. A caller sets `lap` to now after a stage that prints its own
// lines.
void PrintServingStageWithParts(MPI_Comm comm, std::string_view what,
                                std::chrono::steady_clock::time_point &lap);
// THE POINT LOCATOR'S LOG-ONLY COUNTERS AS PARTS of the running stage (a caller passes
// DistributedPointLocator::Stats()'s numbers after its Locate calls): the candidate scans,
// the all-to-all calls, the answers (seconds); the exchange rounds, the queries sent and
// received (counts).
void ServingLocatorParts(double scan, double calls, double answers, double rounds,
                         double sent, double received);

// THE PLAN'S PIECES IN BYTES (the driver's blocks to the ranks, W3d): every field of each,
// in order (no padding byte); Unpack throws std::runtime_error on bytes that are not one
// such list.
std::string PackServedPlacements(const std::vector<ServedPlacement> &list);
std::vector<ServedPlacement> UnpackServedPlacements(std::string_view bytes);
std::string PackServedStretches(const std::vector<ServedStretch> &list);
std::vector<ServedStretch> UnpackServedStretches(std::string_view bytes);

// THE SERVING RUN'S SETTINGS (W3d): the stored models' (t, um to the mesh's unit, the
// walk, the chunk), the device field's order (the stations' Gauss order) and R (um): the
// stretches' work (StretchWork), the stations' tau kInFaceToleranceOverR R and clip bar
// kDeltaOutOverR R.
struct ServingRunSettings
{
  ServingSettings models;
  int order = 1;
  double R_um = 0.0;
  // PROTOTYPE ONLY (form V3; identificationv2servingplacing.hpp): where the stored 3D
  // models are placed, the block's "IdentificationV2Placing" (0: every placement).
  int placing = 0;
};

// ONE RUN OF THE SECTION PASS: the run, its owner (-1: a section home's), its cause (a 3D
// owner's fallback run: that owner's run-time cause), the build taken (the first of its
// candidates in rank held as an accepted BUILT section; none: the first, whose own word
// ends the run), its word (StretchFallback's: LISTING, STAMP, SECTION, GROUPS; empty:
// applied) and the clipped stations of its p + 1 set (count; weight, um). raw_intervals:
// its sub-intervals holding a clipped station (ruling WR-R9: raw as a whole by
// STATION-CLIPPED), ascending, each as its ends' shares of the stretch's length (the last
// end 1); raw_length: theirs in um. ends: the ends of all its sub-intervals as shares of
// the stretch's length (the first 0, the last 1; the per-entry rows' units; empty: none
// applied).
struct ServedRun
{
  std::int64_t run = -1, owner = -1;
  ServedBy by = ServedBy::kSectionOwner;
  std::string build, word;
  std::int64_t clipped = 0;
  double clipped_weight = 0.0;
  std::vector<std::array<double, 2>> raw_intervals;
  double raw_length = 0.0;
  std::vector<double> ends;
  // THE CONTACT CHECK (WR-R27): per field part its largest departure (NaN: not read) and
  // whether a contact run of its section is a sliver (StretchApplication's).
  std::vector<double> contact;
  bool sliver = false;
  // The places not read (WR-R54; StretchApplication's): its runs left out of the check,
  // its places, its groups left with no readable run. Counts in double.
  double unread_runs = 0.0, unread_places = 0.0, blind_groups = 0.0;
};
// THE CONTACT CHECK'S COUNTS OF ONE PART (rulings WR-R27, WR-R32; palace.json's keys the
// Maxwell route's): the section runs and the 3D placements refused by it (CONDUCTORS:
// departure > kContactRunBar), those with a sliver (CONTACT-SLIVER) not refused, the
// largest passing and the smallest refused departure (NaN: none). Counts in double.
struct ContactCounts
{
  double sections = 0.0, sections_sliver = 0.0, placements = 0.0, placements_sliver = 0.0;
  // The 3D placements' SHEET contacts not read (the lookup's map did not read them: WR-R50)
  // and the placements holding any: the same at every part.
  double unread_rows = 0.0, unread_placements = 0.0;
  // The section runs' contact runs and places the lookup did not read and their groups
  // left with no place read (the check blind there: WR-R54): the same at every part.
  double unread_section_runs = 0.0, unread_section_places = 0.0, blind_section_groups = 0.0;
  double largest_passing = std::numeric_limits<double>::quiet_NaN(),
         smallest_refused = std::numeric_limits<double>::quiet_NaN();
};
// A RUN'S RAW SUB-INTERVALS from its application `app` at its stations `at` (ruling WR-R9):
// those holding a clipped station, their breakpoints as shares of the length of the
// stretch s (the last end 1), appended to out.raw_intervals, their length (um) to
// out.raw_length. None where no station was applied.
void RawIntervalsOf(const StretchApplication &app, const StretchStations &at,
                    const SectionStretch &s, ServedRun &out);
// A RUN'S SERVED ENERGIES at part f by Type (kServedTypeNames' order): its station sums of
// set 0 (app.sums). An EMPTY sum where every station of set 0 is left out (each of its
// sub-intervals holds a clipped station: the run is raw as a whole by STATION-CLIPPED,
// ruling WR-R9; the station walk's sums are then empty by its rule) reads 0 a Type; a sum
// without a Type otherwise throws (a served section storing no response of that Type in
// its owned slot: `run` names it).
std::array<double, kServedTypes> RunServedSums(const StretchApplication &app,
                                               const StretchStations &at, std::size_t f,
                                               std::int64_t run);
// A RUN'S SUB-INTERVALS' ENDS (W4d): the breakpoints of `at` as shares of the length of the
// stretch s as RawIntervalsOf forms them (the last 1), into out.ends; none where no station
// was applied (RawIntervalsOf's rule).
void SubIntervalEndsOf(const StretchApplication &app, const StretchStations &at,
                       const SectionStretch &s, ServedRun &out);

// THE SERVING OF A RUN (contract 1 S8, 3; W3d), every field part at once ({f, 0}): the
// root's plan placements to their ranks by their first candidate and work (PlacementWork,
// EntryBlocks), the
// index read once a rank, the stored models served (ServeStoredModels; `consumer` its
// second consumer); the fallback set on the root (DRIVE, SLOTS, NO-SHARED-GROUP: every
// part; CONDUCTORS: its parts); THE SECTION PASS: the section homes', the NOT-BUILT owners'
// and the fallback owners' runs to their ranks (StretchWork, EntryBlocks), their stations
// (StationsOnMesh), each run's build and group points (SectionGroupPoints), applied
// (ApplySectionsAtStations): one record a run and part (served: the p + 1 station sums by
// Type; its word or CONDUCTORS: raw, word kept; departure: its largest group spread, V).
// On the root the records in canonical order (a fallback owner's runs at its fallback's
// parts only) and the runs in run order; empty elsewhere. `plan` is read on the root only.
// A defect on any rank stops every rank, named. Collective.
// parts: the field parts (0: fields.size(); a Maxwell run: 2 a field, its scalar fields and
// excitations empty, WR-R7). section_consumer: THE SECTION HOOK (WR-R7), on every rank once
// after the section pass's applications, before their records are formed: the rank's runs
// (their stretches and stations), the held sections and the applications (writable: the
// per-part sums and the word). section_fields, integrand (WR-R10): the section pass's
// fields where section_fields is not empty (its excitations then empty; a Maxwell run's),
// else `fields` and `excitation`; the integrand ApplySectionsAtStations' (empty: today's).
struct SectionPass
{
  const std::vector<SectionStretch> &stretches;
  const std::vector<StretchStations> &stations;
  const HeldEntries &held;
  std::vector<StretchApplication> &applications;
};
using SectionConsumer = std::function<void(const SectionPass &)>;
// covers: per owner served by its stored model (kStoredModel), on the root in owner order
// (W4; ruling P7-R72): its placement with the taken candidate alone (taken 0: the placed
// frame and the mapped stretch, um) and, per polyline of that stretch, PlacementServing's
// cover (the covered intervals: a foot outside them is the owner's OWN-STRETCH), and its
// spans and their units (the per-entry rows', PlacementServing's).
struct ServedCover
{
  ServedPlacement placement;
  std::vector<std::vector<std::array<double, 2>>> cover, spans;
  std::vector<std::vector<std::int64_t>> span_unit;
};
// PROTOTYPE ONLY (form V3; identificationv2servingplacing.hpp): ServeEnergies' last
// argument (null: every placement placed and booked at every part, today's route). With
// it: a plan placement booked at no part is not placed (no build held, no round); its
// records, and a placed owner's records at the parts where it is not booked, are raw under
// kNotPlacedWord (or, `runs`, its own station runs' under kSectionConductors); the 3D
// placements' contact counts read the booked parts alone.
struct PlacingBooked;
struct ServedEnergies
{
  std::vector<ServedRecord> records;
  std::vector<ServedRun> runs;
  std::vector<ServedCover> covers;
  std::vector<ContactCounts> contacts;  // per part: the 3D placements' share (every rank)
};
ServedEnergies
ServeEnergies(mfem::ParMesh &mesh, const ServingRoute &route, const ServingPlan &plan,
              const StoreReadOptions &options,
              std::span<const mfem::ParGridFunction *const> fields,
              std::span<const double> excitation, const ServingRunSettings &settings,
              const ChunkConsumer &consumer = {}, std::size_t parts = 0,
              const SectionConsumer &section_consumer = {},
              std::span<const mfem::ParGridFunction *const> section_fields = {},
              const SectionIntegrand &integrand = {}, PlacingBooked *placing = nullptr);

// THE COVERS IN BYTES (as the plan's pieces): every field in order; Unpack throws
// std::runtime_error on bytes that are not one such list.
std::string PackServedCovers(const std::vector<ServedCover> &list);
std::vector<ServedCover> UnpackServedCovers(std::string_view bytes);

// THE FOOT'S PLACE IN A COVER (W4; ruling P7-R72): the foot x (mesh units; to_um the um of
// one) mapped into the taken candidate's build frame as the plan maps the owner's stretch
// (MappedStretchOf; z the mapped stretch's), then CoveredOnStretch on its polylines and
// covered intervals: true IN (a stored cell of the served model), false OWN-STRETCH.
bool FootInCover(const ServedCover &cover, const Point3 &x, double to_um);
// THE FOOT'S SUB-SLOT IN A COVER (W4d): x mapped as FootInCover maps it, SpanOnStretch on
// the cover's spans: that span's unit (its sub-slot's index in the placement's sub_slots);
// -1 where no span holds it. std::logic_error: a span without its unit.
std::int64_t FootSubSlot(const ServedCover &cover, const Point3 &x, double to_um);

// A STATION RUN'S CAUSE AND WORD (contract 4; one definition: the plan's L2 and the cells'
// totals read it; W4c): a section home's run (claim kind 0) served, or raw by the lookup's
// word; a run of claim kind 1 held by no owner (NO-OWNER) or by two (SHARED-STRETCH); held
// by one owner (`owner`, a hand-over index): by kStoredModel where that owner's model
// serves (its run-time fallback's run), served or raw by the lookup's word where its model
// is NOT-BUILT, else raw by that owner's word. `word` is the lookup's where none other is.
struct RunCause
{
  ServedBy by = ServedBy::kRaw;
  std::int64_t owner = -1;
  std::string word;
};
RunCause RunCauseOf(const StationRun &run, std::span<const std::int64_t> holders,
                    std::span<const ServedBy> owner_by,
                    std::span<const std::string> owner_word);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP
