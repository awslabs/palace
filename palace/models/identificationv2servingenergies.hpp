// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP

#include <array>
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
// THE ENERGIES OF THE SERVING (commit W3; contract 3.1, 5): after the
// solve, all field parts in one batch, each rank serves the stored-model owners of its
// block: the candidate taken, its frame checked, its sub-slots assigned, its wall located,
// walked and projected in chunks, its groups read, its amplitudes and energies formed.
// The run-time words DRIVE and SLOTS (once a mesh) and CONDUCTORS (per field part) send an
// owner to the fallback of its own station runs.
//

// THE WALK'S CHUNK (contract 2: never a chip's placed walls at once): a rank walks its
// block's applied placements in consecutive chunks of at most the byte law's triangle
// budget (ChunkTriangleBudget, never above this many stored triangles; a larger placement
// is a chunk of its own); every rank makes as many walk calls as the rank with the most
// chunks (empty blocks elsewhere).
inline constexpr std::int64_t kServingTriangleBudget = 1000000;

// THE CHUNK'S BYTES (a memory law, not physics; no value depends on a chunk's size): what
// a rank's chunk holds in flight grows with its stored triangles AND with the batch's field
// parts, so the triangle budget follows from a budget in bytes (ChunkRankBytes below); a
// stored triangle costs `once` bytes whatever the parts and `a_part` bytes a field part:
// - kChunkBytesProjected (a scalar field's walls: the located wall, the visits, the
//   seven-point values): 768 B and 176 B a part;
// - kChunkBytesLines (a Maxwell field's walls: about 14 line pieces a stored triangle, a
//   piece's 48 B on its cell's rank, its 56 B record sent and got, its 48 B on the owner,
//   the visit: 2,048 B; a part: a piece's value on its cell's rank and on its owner while
//   the gather runs: 2 x 8 B x 14 = 224 B).
// The budget: floor(rank_bytes / (once + a_part x parts)) triangles, never above `most`,
// at least 1 (a placement larger than it is a chunk of its own: never cut); `most` when
// rank_bytes is not a positive number.
struct ChunkBytes
{
  double once, a_part;
};
inline constexpr ChunkBytes kChunkBytesProjected = {768.0, 176.0};
inline constexpr ChunkBytes kChunkBytesLines = {2048.0, 224.0};
std::int64_t ChunkTriangleBudget(std::int64_t most, std::size_t parts,
                                 const ChunkBytes &bytes, double rank_bytes);

// THE BYTE LAWS' BASE: THE HEADROOM (memory laws, not physics; no value depends on them):
// what a node can still take, never what the run holds (a share of the run's resident
// memory shrinks with every byte the route saves). A node's headroom: its total memory
// less the sum of its ranks' resident memory, never above its available memory when that
// was read (positive: a node shared with other processes), never below 0; -1 when the
// total is not a positive number (nothing read: unknown).
double HeadroomBytes(double total_bytes, double resident_bytes, double available_bytes);
// A cgroup-v2 memory.max text in bytes: its number, 0 for "max" (no limit) or a text that
// is no number.
double CgroupLimitBytes(std::string_view memory_max);
// THE NODE WITH THE LEAST HEADROOM (collective): each rank reads its node's total (the
// physical memory by sysconf, never above the least cgroup-v2 memory.max of this process's
// cgroup and its ancestors where one is set), its available (/proc/meminfo's MemAvailable;
// 0 where not read) and its own resident memory; `bytes` is the least HeadroomBytes over
// the nodes (-1: unknown on some node); beside it the least total and available, the most
// and the least resident (a node's sum) and the most ranks on a node.
struct NodeHeadroom
{
  double bytes = -1.0, total = 0.0, resident_most = 0.0, resident_least = 0.0,
         available = 0.0;
  long ranks = 1;
};
// THE PROCESSES' NODES (one map a serving): rank r's node node[r] (the ranks that share
// its memory, MPI_COMM_TYPE_SHARED, named by its lowest rank) and its place index[r] among
// them in rank order, on every rank.
struct NodeMap
{
  std::vector<int> node, index;
};
// The map of `comm`. Collective (a split, a MIN on it, an Allgather of two ints a rank).
NodeMap NodeMapOf(MPI_Comm comm);
// `own`: this rank's own reading in bytes {total, available, resident} (a test's entry
// point; null: read here). `nodes`: the ranks' nodes (null: read here).
NodeHeadroom GetNodeHeadroom(MPI_Comm comm, const std::array<double, 3> *own = nullptr,
                             const NodeMap *nodes = nullptr);
// One node's memory in bytes as GetNodeHeadroom combines it: the total and available one
// of its ranks read (0: not read), its ranks' resident memory summed and their number.
struct NodeMemory
{
  double total = 0.0, available = 0.0, resident = 0.0;
  long ranks = 1;
};
// THE COMBINATION OF THE NODES' READINGS (GetNodeHeadroom's arithmetic, pure): `bytes` the
// least HeadroomBytes(total, resident, available) over the nodes; the least total,
// available and resident; the most resident and ranks. No node: the default (unknown).
NodeHeadroom NodeHeadroomOf(std::span<const NodeMemory> nodes);
// THE SHARE: what the laws count (a batch's held fields with one round of the stored
// models; a rank's chunk) may take kHeadroomShare of the headroom. Derived from counts:
// with one field held a batch counted 7.01 GiB a node on a chip of 3,840 ranks while the
// serving rose by 55 to 73 GiB a node: the laws count about one byte in 11.4 it takes.
inline constexpr double kHeadroomShare = 1.0 / 12.0;
// A RANK'S CHUNK IN BYTES: the run's scale a rank (kChunkResidentShare of what the node's
// ranks hold, over its ranks: a run of few ranks holds much a rank, and every round has a
// cost of its own), AT LEAST kChunkBytesLeast (what a chunk needs whatever the run holds:
// a mean placement of that chip is 52.6 MB at 6 Maxwell parts and 59.6 MB at 8 by
// kChunkBytesLines), NEVER ABOVE the share of the headroom over the node's ranks when the
// headroom is known (it wins over the floor on a full node), at least 1 byte.
inline constexpr double kChunkResidentShare = 0.05;
inline constexpr double kChunkBytesLeast = 64.0 * 1024.0 * 1024.0;
double ChunkRankBytes(double headroom_bytes, double resident_bytes, long ranks);
// THE KEY'S PASS'S KEPT TERMS UNDER THE BATCH LAW (a memory law; no value depends on it):
// how many of a batch's fields, from its first, keep the terms their key's pass formed: the
// longest run over which the running sum of the fields' own bytes (`field_bytes`, in the
// fields' order, each a node's sum) with kChunkResidentShare of it more (the stored models'
// chunk, read again at their stage with the terms resident, grows by that share of them)
// stays within `slack_bytes`, what the batch law leaves of its share of the headroom. A
// field after them forms its terms again at its ledger (the same bits). More slack keeps as
// many fields or more; infinity keeps every field.
std::size_t KeptTermsFields(double slack_bytes, std::span<const double> field_bytes);

// The run-time words of the fallback (contract 4, 5; design note 8.4, 19.9, 21), beside
// application.hpp's kSubSlotRefusalReason (SLOTS).
inline constexpr const char *kDriveWord = "DRIVE";
inline constexpr const char *kConductorsWord = "CONDUCTORS";
// A taken stored model the product cannot use (WR-R77 m6, WR-R86): its wall's sheet flags
// not one a vertex, or a Type with no stored response in its owned sub-slots: the placement
// refused to the owner's own station runs, never a stop (a builders defect).
inline constexpr const char *kModelMalformedWord = "MODEL-MALFORMED";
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
  int node = -1;  // this rank's node (NodeMapOf's node of this rank: every caller sets it)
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
  // THE CONTACT CHECK (WR-R32, WR-R83): the readable pieces' largest departure over the
  // drive (NaN: not read); beyond kRoundOffBar the placement is CONDUCTORS at this part.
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
// collective; what it sets is read when the fallback set is formed. `triangle_budget`: the
// chunk's stored triangles a rank (ServingSettings' budget as the byte law set it);
// `rounds`: the stage's parts (log only; null: none counted).
struct ChunkRounds;
struct WalkedChunk
{
  const std::vector<std::size_t> &members;
  const std::vector<Placement> &placements;
  const LocatedWalls &located;
  const WalkedWalls &walked;
  const HeldEntries &held;
  std::vector<PlacementServing> &serving;
  bool last = false;
  std::int64_t triangle_budget = kServingTriangleBudget;
  ChunkRounds *rounds = nullptr;
};
using ChunkConsumer = std::function<void(const WalkedChunk &)>;

// THE RUN'S ROUNDS (on the root): placement k of the run, of rank owner[k], with its stored
// triangles w[k], and cell[k] the rank holding the cell of its located centre (where its
// walls' cells are; owner[k] where none is found), each to a round so that a rank's round
// holds at most `budget` triangles (a placement above it alone, never cut) and the sum over
// the rounds of the most triangles any rank's cells receive in the round stays near the
// most they receive in all: the placements by triangles, largest first (then by rank, then
// by k), each to the round where it raises that round's most the least (then where its
// cell's rank holds the least with it, then the first), a new round only where its rank has
// room in none. round[k]; `load` (when set): that sum and the most a rank's cells receive
// in all, in triangles. A round's walk and line integrals end in collectives, so a round
// costs its slowest rank: two placements whose cells one rank holds, in one round, cost
// twice. THE RECEIVING SIDE BY NODE (where `node` is set: node[r] rank r's node, any number
// naming it): a round also holds at most a node's ranks x `budget` triangles of placements
// whose centres' cells are on that node's ranks (a placement above its node's bound alone
// there, never cut, counted in `above_node`): a new round where its rank or its cells' node
// has room in none. A rank's cells' receipts stay balanced, not bounded: one rank's cells
// may still receive many chunks in a round; the node's sum is what is bounded.
std::vector<std::int64_t>
ScheduleRounds(std::span<const int> owner, std::span<const std::int64_t> w,
               std::span<const int> cell, int ranks, std::int64_t budget,
               std::array<double, 2> *load = nullptr, std::span<const int> node = {},
               double *above_node = nullptr);

// THE STORED MODELS OF A RANK'S BLOCK (contract 3.1, 5; design note 19.4, 19.5): each
// placement taken (TakeStoredModel; a defect on any rank stops every rank, named); the
// applied ones walked in the run's rounds (ScheduleRounds, by their centres located;
// LocatePlacedWalls, WalkPlacedWalls, ProjectPlacedWalls, EvaluatePlacedVertices); DRIVE;
// per field part the groups (ReadGroupPotentials at
// `excitation`, the part's largest potential), the amplitudes (ProjectWallLoad) and the
// energies (OwnedSlotEnergies on the sub-slots). One record a placement of `block`, in its
// order. Scalar fields (none: the walk alone, for `consumer`). `rounds` (when set): the
// walk calls every rank made (the run's rounds) and the placements larger than the triangle
// budget (each a round of its own), summed over the ranks; the schedule's load
// (ScheduleRounds); this rank's parts (log only, PrintStoredModelsParts). Collective.
// THE PARTS (no value, count or decision reads them): `seconds` this rank's own by part
// (kStoredModelsPartNames) summed over its rounds, each read before the collective that
// ends the part where one does (a part of kStoredModelsPartWaits holds collectives within
// it, so its seconds include a wait for the slowest rank; the line integrals' are the
// levelled call's own work, its waits out); the stored triangles it owns and its cells
// receive (the visits, else the held points' triangles), the most in a round; its
// placements above the budget (held whole) and their triangles, the largest; the line
// pieces its cells held, gave to helping ranks and helped; its high water before and after
// the stage (bytes); the budget and the walls' law (kChunkBytesLines where the visits are
// recorded); the root's schedule's most triangles a rank's cells and a node's ranks receive
// in a round, its placements above their node's bound, and the schedule without the node
// bound's rounds and receipts (log only: no value reads the comparison).
inline constexpr std::array<const char *, 10> kStoredModelsPartNames = {
    "the walls located (the locator built, the vertices found)",
    "the walk (its mesh tables built, the walker, its exchanges)",
    "the loads",
    "the vertices' values",
    "the records",
    "the line pieces",
    "the line integrals",
    "the pieces gathered",
    "the feet",
    "the reads"};
inline constexpr std::array<bool, kStoredModelsPartNames.size()> kStoredModelsPartWaits = {
    true, true, true, true, false, false, false, true, true, false};
// THE STAGE OUTSIDE ITS ROUNDS, by part in the stage's order (ServeStoredModels times the
// builds read, the centres, the schedules and their gathers and the last call; the serving
// the others); each read before the collective that ends it where one does.
inline constexpr std::array<const char *, 11> kStoredModelsStagePartNames = {
    "the index read and the placements listed",
    "the deal (the work, the blocks, the placements sent)",
    "the index rows and the headroom",
    "the builds read (each placement's candidates)",
    "the centres located",
    "the schedule (the root's)",
    "the schedule without the node bound (the root's, log only)",
    "the schedule's gathers",
    "the last call",
    "the give-back",
    "the records"};
inline constexpr std::array<bool, kStoredModelsStagePartNames.size()>
    kStoredModelsStagePartWaits = {true,  true, true, false, true, false,
                                   false, true, true, true,  false};
// THE WAITS WHERE PARTS END, named (log only): the levelled line integrals' call's wall
// less its own work, and each stop's (StopOnAnyRank after a part: read when it returns).
inline constexpr std::array<const char *, 2> kStoredModelsWaitNames = {
    "the line integrals' waits", "the stops' waits"};
struct ChunkRounds
{
  double rounds = 0.0, above = 0.0;
  std::array<double, 2> load = {0.0, 0.0};
  std::array<double, kStoredModelsPartNames.size()> seconds = {};
  double owned_most = 0.0, received_most = 0.0, above_own = 0.0, above_triangles = 0.0,
         above_largest = 0.0, pieces = 0.0, given = 0.0, helped = 0.0;
  double high_water_before = 0.0, high_water_after = 0.0, budget = 0.0;
  bool lines = false;
  std::array<double, 2> receipts = {0.0, 0.0};
  std::array<double, 3> unbounded = {0.0, 0.0, 0.0};
  double above_node = 0.0;
  // The builds held refused at the serving by each hash check (kHashChecks' order; summed
  // over the ranks: SumHashRefusals): the stage's line says them (LibraryChangedWords).
  HashRefusals refused_by_hash;
  // THE WALK'S PARTS AND THE STAGE'S OTHER PARTS (log only: no value, count or choice reads
  // them): the walk's by kWalkPartNames summed over the rounds, its exchange rounds summed
  // and the most in one walk, the items flooded, the cells they tested; the stage outside
  // the rounds by kStoredModelsStagePartNames; the stage's own seconds (what no part holds:
  // the seconds between the parts' reads); the waits named by kStoredModelsWaitNames.
  std::array<double, kWalkPartNames.size()> walk = {};
  double walk_rounds = 0.0, walk_rounds_most = 0.0, floods = 0.0, cells = 0.0;
  std::array<double, kStoredModelsStagePartNames.size()> stage = {};
  double stage_seconds = 0.0;
  std::array<double, kStoredModelsWaitNames.size()> waits = {};
};
std::vector<PlacementServing>
ServeStoredModels(mfem::ParMesh &mesh, std::vector<ServedPlacement> &block,
                  HeldEntries &held, const fs::path &store, const StoreIndex &index,
                  const StoreReadOptions &options,
                  std::span<const mfem::ParGridFunction *const> fields,
                  std::span<const double> excitation, const ServingSettings &settings,
                  const ChunkConsumer &consumer = {}, ChunkRounds *rounds = nullptr);

// The run's rounds of ServeStoredModels' block: a placement whose record `out[i]` is
// kStoredModel is applied, its candidate block[i].taken; a rank's rounds by block index,
// increasing, as many on every rank (`made`: the rounds, the placements above the triangle
// budget on this rank, the schedule's load). Collective; a taken candidate a record lacks
// stops the run on every rank, named (std::runtime_error, StopOnAnyRank).
std::vector<std::vector<std::size_t>>
RoundsOfBlocks(mfem::ParMesh &mesh, const std::vector<ServedPlacement> &block,
               const std::vector<PlacementServing> &out, const HeldEntries &held,
               const ServingSettings &settings, ChunkRounds &made);

// THE SCHEDULE'S RECEIPTS (pure; log only): over the rounds round[k] of placements of w[k]
// triangles on their centres' cells' ranks cell[k], the most triangles one rank's cells and
// one node's ranks (node[r]: rank r's node, any number naming it) receive in a round.
std::array<double, 2> RoundReceipts(std::span<const std::int64_t> round,
                                    std::span<const std::int64_t> w,
                                    std::span<const int> cell, std::span<const int> node);

// THE STORED MODELS' PARTS LINE (log only; collective; after the stage line): every rank's
// row (StoredModelsRow of ServeStoredModels' `rounds`, its node the ranks that share its
// memory, MPI_COMM_TYPE_SHARED, named by its lowest rank) gathered on the root, there
// StoredModelsPartsWords printed. `parts`: the batch's field parts (a stored triangle's
// bytes by the walls' law). `node`: this rank's node (NodeMapOf's node of this rank).
void PrintStoredModelsParts(MPI_Comm comm, const ChunkRounds &rounds, std::size_t parts,
                            int node);
// One rank's row of the parts line: its node, then the parts of `rounds` in their order
// (seconds, owned_most to helped, the high water before and after; the walk's parts, its
// rounds summed and most, floods and cells; the stage's other parts and its own seconds;
// the waits by kStoredModelsWaitNames).
inline constexpr std::size_t kStoredModelsRow = 44;
std::array<double, kStoredModelsRow> StoredModelsRow(const ChunkRounds &rounds, int node);
// The words of the parts line from every rank's row (rank order): per part the most (its
// rank) and the least; the line pieces; the schedule's receipts (the root's `rounds`); BY
// NODE: the largest rise of the high water (a node's ranks' rises summed), the ranks whose
// mark moved, the mean node's rise; on that node and the most over the nodes the owners'
// and the cells' side (its ranks' most a round summed, at the law's bytes a stored
// triangle) and the placements above the budget held whole, beside the node's chunks.
std::string StoredModelsPartsWords(std::span<const double> rows, const ChunkRounds &rounds,
                                   std::size_t parts);

// THE GROUP POINTS OF A SECTION RUN, in the section frame (rulings WR-R5, WR-R77 (review
// B's major 1); the contract's erratum E1): per wall group k a point at EVERY interval of
// `p` among the SMP groups `smp_groups[k]` (the entry's rep_conductors, ruling WR-R30) that
// holds a guaranteed point on the device's metal, the own sheet's first, each sheet's by
// x0, at y 0 on the own sheet or y g on the facing one (their spread is the group's
// check: CONDUCTORS where they differ): an interval closed at both ends its midpoint, not
// read when it is not wider than 2 t; a half-open interval (x0 = -a or x1 = a to half a
// pm: its metal runs to the section's edge) 2 t inside its one closed end, not read when
// it is not wider than 2 t (ruling WR-R53: that point would lie beyond the piece); open at
// both ends its midpoint. A group with no interval read: std::nullopt (GROUPS). Lengths
// um.
std::optional<std::vector<std::vector<std::array<double, 2>>>>
SectionGroupFramePoints(const SectionProblem &p,
                        std::span<const std::vector<int>> smp_groups, double t_um);

// The same placed at each station of a run (FrameOfStation at `metal_side` and
// SectionStationSz(substrate_side), the member's own sheet side alone, WR-R22; PlacedKnot
// in um), from the served section entry's SMP: per group its points, per station its
// group's frame points in their order, in station order (GroupPoints of
// ApplySectionsAtStations). Empty: GROUPS (that function's
// own word for it). Throws std::runtime_error where the entry's SMP is refused by
// ReadSmpSectionProblem (the frame against the device's facing sheet: CheckSectionFrames,
// at the wiring, WR-R22 (iii)).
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
  // Its device cells' energy formed (DeviceCellEnergiesStreamed: a slot of it occurs); a
  // D-READ record without it stays out of E_cons (WR-R17 (3)).
  bool cell_device_evaluated = false;
  // It holds a target region at Type T (HoldsTargetRegion over the Type's slots: unboxed,
  // else its whole; set by V2TotalsOf on the root; review B m4): the per-owner file's.
  std::array<bool, kServedTypes> holds{};
  // Its pieces (WR-R77 (iv)): a placement's sub-slots; a run's one where a sub-interval of
  // it is kept (RunHoldsPiece; 0: every one left out). Counted, never read off an energy.
  std::int64_t pieces = 0;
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
// collective: the root throws std::runtime_error with the texts gathered on it, every other
// rank with the text of the lowest rank that has one (each rank names a cause; a message
// other than the root's holds one text, whatever the number of ranks with a defect).
void StopOnAnyRank(MPI_Comm comm, const std::string &local_error);

// THE PLAN'S PIECES IN BYTES (the driver's blocks to the ranks, W3d): every field of each,
// in order (no padding byte); Unpack throws std::runtime_error on bytes that are not one
// such list.
std::string PackServedPlacements(const std::vector<ServedPlacement> &list);
std::vector<ServedPlacement> UnpackServedPlacements(std::string_view bytes);
std::string PackServedStretches(const std::vector<ServedStretch> &list);
std::vector<ServedStretch> UnpackServedStretches(std::string_view bytes);

// THE SECTION PASS'S RUNS DEALT TO THEIR RANKS: the root's whole list `all` (empty on
// the other ranks) and each run's rank `rank_of` (the root's) dealt so that a rank holds
// its own runs whole and, for the stations' vertex pass alone, the near form (the polyline
// and the span on an empty run) of every other run whose StretchVertexBox at `tau` meets
// the rank's MeshVertexBox `mine`, in the whole list's order, each with its index there
// and its rank: no rank but the root holds the whole list. Each run is packed once on the
// root, a rank's piece copies its bytes; the root sends in rounds of at most the packed
// list's bytes beyond one piece. THE COUNT: each own run comes with the number of other
// ranks it went to, and its owner counts the ranks whose vertex box meets the run's box
// over every rank's box (no grid): a run the grid leaves out stops the run on every rank
// by name, as does a piece that does not read (the count tests the same boxes again: a
// piece packed wrong is not its object). Collective.
struct DealtStretches
{
  std::vector<ServedStretch> list;
  std::vector<std::int64_t> global;  // each run's index in the whole list (increasing)
  std::vector<int> rank_of;          // each run's rank
  double near = 0.0;                 // this rank's near runs
  double bytes = 0.0;                // this rank's piece's bytes
  int rounds = 0;                    // the root's rounds of the deal
};
DealtStretches DealServedStretches(const std::vector<ServedStretch> &all,
                                   const std::vector<int> &rank_of,
                                   const std::array<double, 6> &mine, double tau,
                                   MPI_Comm comm);
// Its two parts. The root's: part[r] = the indices in `all` of rank r's runs (its own and
// those whose box meets its vertex box boxes[6 r ..], P = part.size()), increasing;
// dealt[i] = the other ranks run i goes to. The owner's count: the text naming the first
// own run of `dealt` whose other ranks whose vertex box meets its box differ in number
// from went[k] (the root's count), empty when none does.
void DealStretchParts(const std::vector<ServedStretch> &all,
                      const std::vector<int> &rank_of, const std::vector<double> &boxes,
                      double tau, std::vector<std::vector<std::int64_t>> &part,
                      std::vector<std::int64_t> &dealt);
std::string DealtRunsNotDealt(const DealtStretches &dealt,
                              std::span<const std::int64_t> went,
                              std::span<const double> boxes, double tau, int rank);

// THE SERVING RUN'S SETTINGS (W3d): the stored models' (t, um to the mesh's unit, the
// walk, the chunk), the device field's order (the stations' Gauss order) and R (um): the
// stretches' work (StretchWork), the stations' tau kInFaceToleranceOverR R and clip bar
// kDeltaOutOverR R.
struct ServingRunSettings
{
  ServingSettings models;
  int order = 1;
  double R_um = 0.0;
  // Called on every rank right after the stored models' give-back, before the section
  // pass (empty: nothing); no collective; a throw stops every rank with its words.
  std::function<void()> models_given_back;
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
  // THE CONTACT CHECK (WR-R27, WR-R83): per field part its largest departure and its
  // largest group spread, each over the drive (NaN: not read), and whether a contact run of
  // its section is a sliver (StretchApplication's).
  std::vector<double> contact, spread;
  bool sliver = false;
  // The places not read (WR-R54; StretchApplication's): its runs left out of the check,
  // its places, its groups left with no readable run. Counts in double.
  double unread_runs = 0.0, unread_places = 0.0, blind_groups = 0.0;
};
// THE CONTACT CHECK'S COUNTS OF ONE PART (rulings WR-R27, WR-R32; palace.json's keys the
// Maxwell route's): the section runs and the 3D placements refused by it (CONDUCTORS:
// departure over the drive > kRoundOffBar, ruling WR-R83), those with a sliver
// (CONTACT-SLIVER) not refused, the largest passing and the smallest refused departure and
// the same of the group spread over the drive (the run's printed margin of both checks;
// NaN: none). Counts in double.
struct ContactCounts
{
  double sections = 0.0, sections_sliver = 0.0, placements = 0.0, placements_sliver = 0.0;
  // The 3D placements' SHEET contacts not read (the lookup's map did not read them: WR-R50)
  // and the placements holding any: the same at every part.
  double unread_rows = 0.0, unread_placements = 0.0;
  // The section runs' contact runs and places the lookup did not read and their groups
  // left with no place read (the check blind there: WR-R54): the same at every part.
  double unread_section_runs = 0.0, unread_section_places = 0.0, blind_section_groups = 0.0;
  // The served share of the runs holding any of them, per Type (UnreadRunsServedShare).
  std::array<double, kServedTypes> unread_served_share{};
  double largest_passing = std::numeric_limits<double>::quiet_NaN(),
         smallest_refused = std::numeric_limits<double>::quiet_NaN();
  double spread_largest_passing = std::numeric_limits<double>::quiet_NaN(),
         spread_smallest_refused = std::numeric_limits<double>::quiet_NaN();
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

// THE DEAL SPREAD BY NODE: the ranks in the order (index in its node, node) where rank r's
// node is node[r] (the ranks that share its memory, named by its lowest rank) and index[r]
// its place among them in rank order; the stored models' block b goes to the b-th rank of
// it, so that the first blocks lie on every node. One node: the identity. Throws
// std::runtime_error unless the two lists are one pair a rank, each pair named once.
std::vector<int> RanksByNodeOrder(std::span<const int> node, std::span<const int> index);
// The deal spread by node applied to the placements' blocks: each `rank_of` entry (a block
// b) becomes the b-th rank of RanksByNodeOrder(nodes.node, nodes.index). No collective;
// throws as RanksByNodeOrder does, or std::out_of_range for a block beyond the ranks.
std::vector<int> DealBlocksByNode(std::span<const int> rank_of, const NodeMap &nodes);

// THE SERVING OF A RUN (contract 1 S8, 3; W3d), every field part at once ({f, 0}): the
// root's plan placements to their ranks by their first candidate and work (PlacementWork,
// EntryBlocks; block b to the b-th rank of RanksByNodeOrder), the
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
struct ServedEnergies
{
  std::vector<ServedRecord> records;
  std::vector<ServedRun> runs;
  std::vector<ServedCover> covers;
  std::vector<ContactCounts> contacts;  // per part: the 3D placements' share (every rank)
  // The section pass's builds held refused by each hash check, summed over the ranks (the
  // pass's line says them), the same on every rank.
  HashRefusals sections_refused_by_hash;
};
// THE BOOKED TABLE of the stored 3D models (identificationv2servingplacing.hpp; null in
// ServeEnergies: every plan placement placed and booked at every part). `booked` on the
// root, one flag a plan placement and part (placement i's part f at i * parts + f). A
// placement booked at no part is not placed (no build held, no round); its records, and a
// placed owner's records at the parts where it is not booked, are raw under kNotPlacedWord;
// a placement's contact counts and fallback runs are read at its booked parts alone.
// `block`: this rank's flags, its block's placements in order (ServeEnergies forms it).
struct PlacingBooked
{
  std::vector<std::uint8_t> booked, block;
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

// THE TWO STAGE LINES OF ServeEnergies (log only), formed from their counts: the stored
// models' (builds held summed over the ranks and distinct, index rows held summed and on
// the root, the bytes given back, the chunks' words, the walk's rounds of `rounds`) and the
// section pass's (sections held summed and distinct, index rows held, the bytes given
// back); each ends with LibraryChangedWords of its hash refusals (none: nothing).
std::string StoredModelsStageLine(double held, std::size_t distinct, double rows,
                                  std::size_t index_rows, double given_bytes,
                                  const std::string &chunk_words,
                                  const ChunkRounds &rounds);
std::string SectionPassStageLine(double held, std::size_t distinct, double rows,
                                 double given_bytes, const HashRefusals &refused);

// THE PLAN'S MEAN PLACEMENT (the Maxwell batch law's read, once a run): the stored
// triangles of the plan's placements with a BUILT candidate (PlacementWork) over their
// count, the same on every rank; 0 where none has one, or where the plan or the index
// cannot be read on the root (the serving tells that itself). Collective; its stage line.
double MeanPlacementTriangles(const ServingRoute &route, const StoreReadOptions &options,
                              MPI_Comm comm);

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
