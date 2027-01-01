// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_FIELD_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_FIELD_HPP

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <vector>
#include <mpi.h>
#include <nlohmann/json.hpp>
#include "models/identificationv2application.hpp"
#include "models/identificationv2cellread.hpp"
#include "utils/filesystem.hpp"

namespace mfem
{

class ParGridFunction;
class ParMesh;

}  // namespace mfem

namespace palace
{

struct LibraryCheckLibrary;

namespace identv2
{

//
// THE MESH SIDE OF THE APPLICATION OF STORED RESPONSES (package P7; design note 12). This
// unit reads the stored library (commit p7-3; ruling P7-R3): the index and, per build, its
// entry.json and entry.npz in the form of the shared schema page of record
// (v1/lanes/idv2-schema/SCHEMA.md, draft 7c2, decision 2509), every check of the page's
// section R the reader owns run in its order, each refusal by the page's name (the key
// digest, F4's sequences, the cross terms and the 256-row bound are the Python tools'
// alone: SCH-R31, R9). records/ is never opened. The mesh side (commit p7-4a; below the
// dump) places and locates the stored walls.
//

// A refusal by a check of the schema page: the check's name (its section R: VERSION,
// FIELD-MISSING, ..., LISTING) and what failed. A refused build goes to the fallback with
// reason STAMP (SPEC S1.57); a refused index is the load check's 'library file' STOP.
struct StoreRefusal
{
  std::string check;
  std::string what;
};
inline constexpr const char *kStoreRefusalReason = "STAMP";

// One listed build, as its index row names it (page I3): family "3D" (Entries3D, with its
// kind) or "SECTION" (Sections); its rank (a key's, both lists), none for an entry built
// for a box (I4).
struct StoreIndexRow
{
  std::string family, key, kind, name, entry_json_sha256, state;
  bool served = false;
  std::optional<std::int64_t> rank;  // FIELD-TYPE beyond 64 bits (review MINOR-5)
};

// THE INDEX <store>/process-library.json (page I3, Version 4), read once a run. `fields`:
// the file as read (an entry's compared stamps equal its fields as JSON values, T1); the
// rows of Entries3D then Sections as listed; per key the refusal of the index's half of
// R11 and I3: SERVED where its served marks break SCH-R16 (a product library: not exactly
// one served build of the key and family), else RANK (a key of two ranks, or a rank of two
// keys, in one list). A refused index
// (`refusal` set) holds nothing else.
struct StoreIndex
{
  std::optional<StoreRefusal> refusal;
  nlohmann::json fields;
  bool test = false;
  double matching_radius = 0.0;  // R, um
  std::vector<StoreIndexRow> rows;
  std::map<std::string, StoreRefusal> key_refusals;  // by key
  // A rank's index (IndexRowsOfNames'): the names it asked that the store read checked and
  // this index no longer lists (the index re-written under the run without their rows):
  // held refused by JSON-SHA, not LISTING (HoldOne, ServeCandidates).
  std::set<std::string> checked_unlisted;
};

// The kind of run that reads the store: NO-SHARED-GROUP refuses an entry for a Maxwell run
// only (ruling P7-R31: a Maxwell field's potential on a wall component needs an anchor
// there); every other check is the same for both (P7-R30: one library serves every kind of
// run).
enum class StoreRunKind : std::uint8_t
{
  kElectrostatic,
  kMaxwell
};

// developer: the run's "Developer": true, without which a TEST library is refused by name
// (TEST-LIBRARY). The archive's sha256 (entry.json's npz_sha256, NPZ-SHA) is checked at
// every read of the archive, from the bytes it parses (page F5 (1)).
// json_only: THE JSON-ONLY READ of a build (ruling P6-R24 (a); the lookup's key data at
// load): the page's R1, R2, R10 and R11 alone, no archive opened (has_arrays false; its
// archive's checks, its sha256 and R3 to R9, run at the build's full read, which may still
// refuse it).
struct StoreReadOptions
{
  bool developer = false;
  bool json_only = false;
  StoreRunKind run = StoreRunKind::kElectrostatic;
};

// Read and check the index: R1 (VERSION 4, FIELD-MISSING, FIELD-EXTRA, FIELD-TYPE on it,
// its Fabrication, LimitForm and every row), then TEST-LIBRARY, before any entry is read.
StoreIndex ReadStoreIndex(const fs::path &store, const StoreReadOptions &options);

// What the load check on main compares (surfaceresponselibrarycheck.hpp; THE CHECK OWNS THE
// TEST, page T1): the index's MatchingRadius and Fabrication, lengths x length_scale (um to
// the mesh's length unit).
LibraryCheckLibrary StoreCheckLibrary(const StoreIndex &index, const fs::path &store,
                                      double length_scale);

// One component of a 3D wall (the vertices joined by its triangles' edges; components in
// the order of their lowest vertex): its vertex count, the groups of its SHEET contacts and
// of all its contacts. Information (ruling P7-R31): an electrostatic run reads every
// component's trace at its nodes and serves a component that is not anchored.
struct WallComponent
{
  std::size_t vertices = 0;
  std::vector<int> sheet_groups, contact_groups;
};

// A 3D wall's components from its triangles (T, 3 a triangle), group and sheet flag alone.
std::vector<WallComponent> FindWallComponents(std::span<const std::int32_t> triangles,
                                              std::span<const std::int32_t> group,
                                              std::span<const std::uint8_t> sheet);

// Rulings P7-R30, R31 and SCH-R29 (= P7M-R14; the anchor rule is order-free) on the
// components: NO-SHEET-CONTACT (a component without a SHEET contact, no SHEET contact of
// group 0, or a group with FAR-FACE contacts only: page G6) for every run; for a run in
// refused_runs, NO-SHARED-GROUP when a component is
// not ANCHORED: it holds no SHEET contact of group 0 nor of a group that has a SHEET
// contact on a component holding one of group 0 (SHEET contacts only on both sides: a
// far-face contact anchors nothing until measured, P7M-R13). std::nullopt: none.
//
// THE SCOPE OF NO-SHARED-GROUP (rulings P7-R31, BR-R15): the kinds of run whose read
// refuses a wall with an unanchored component; any other kind serves it and lists the fact.
// Today the Maxwell kind alone (the accuracy of such a wall served in electrostatics is
// under question: round 6's S7 cut w0012, BR-R15): one constant, so that the ruling changes
// by it alone.
inline constexpr std::array<StoreRunKind, 1> kUnanchoredRefusedRuns = {
    StoreRunKind::kMaxwell};
std::optional<StoreRefusal>
WallComponentRefusal(const std::vector<WallComponent> &components, StoreRunKind run,
                     std::span<const StoreRunKind> refused_runs = kUnanchoredRefusedRuns);

// The components no SHEET contact anchors (SCH-R29), by their index: refused for a Maxwell
// field, served and listed (a fact) for an electrostatic one. `far_face` (the Maxwell
// refusal's, kMaxwellAnchor: P7M-R22): a FAR-FACE contact of a group on a component with a
// group-0 SHEET contact makes that group anchoring too (the run's guard on the contact's
// foot, per placement, is commit MX2b's); the electrostatic fact reads without it.
std::vector<std::size_t> UnanchoredComponents(const std::vector<WallComponent> &components,
                                              bool far_face = false);

// One build as the reader makes it (page B, F): `entry` = its entry.json; with an archive
// (npz_sha256 not null) its arrays as the array core's StoredEntry (a BUILT build with
// every slot's responses, a NOT-BUILT or WALL one with its basis alone: X1, X4), what the
// core's at-load checks make of it (design note 2.4), and the page's arrays the core does
// not hold: per vertex the sheet flag (3D: 0 free, 1 SHEET, 2 FAR-FACE), CHECK2's
// combination (C's row 1) and per response both check energies (QC; both families, F4), and
// per owned sub-slot its distinct segments (seg_s<i>, two ends x y z each). A sub-slot's
// segments enter StoredEntry as one polyline per chain of segments joined end to end at
// equal points (a sub-slot can hold separate pieces); a 3D wall's components (information,
// P7-R31). A refused build holds its refusal and nothing to serve. `cell`: its cell form
// (page F8, R12: a state of D, never a refusal of the build; identificationv2cellread.hpp);
// `junction_gap`: a 3D entry flagged JUNCTION-GAP (page B, SCH-R53), handed on unread.
struct StoredBuild
{
  StoreIndexRow row;
  std::optional<StoreRefusal> refusal;
  nlohmann::json entry;
  bool has_arrays = false;
  StoredEntry stored;
  PreparedEntry prepared;
  std::vector<std::uint8_t> sheet;
  std::vector<double> check2_combination;
  std::vector<std::array<double, 2>> check_energies;
  std::vector<std::vector<double>> segments;
  std::vector<WallComponent> components;
  StoredCell cell;
  bool junction_gap = false;
};

// Read one listed build: every check of the page's section R in its order, R1 (entry.json)
// to R10 (the stamps against the index, the Test flag, the listing) and R11 (BOX, RANK),
// and between R7 and R8 WallComponentRefusal on a 3D wall's components (NO-SHEET-CONTACT
// for every run, NO-SHARED-GROUP for a Maxwell run only); then the core's
// PrepareStoredEntry. A NOT-BUILT build without entry.npz: R9's SLOTS from entry.json.
// `listed_twice`: its name is listed more than once (LISTING). With options.json_only: R1,
// R2, R10 and R11 alone (ruling P6-R24 (a)).
StoredBuild ReadStoredBuild(const fs::path &store, const StoreIndex &index,
                            const StoreIndexRow &row, bool listed_twice,
                            const StoreReadOptions &options);

// THE FILES OF A JSON-ONLY READ (ruling WR-R41 (3)): a listed build's entry.json bytes
// (std::nullopt when it cannot be opened) and whether its entry.npz exists (npz_unknown:
// the file system could not say), read by any process: the store read's cost is the file
// system's latency per file. ReadStoredBuild given them reads neither (a stat left unknown
// it makes itself): the same checks on the same bytes. path_calls (when given) gains one
// for each call by a file's path made, as it is made: entry.json opened; its size asked
// where it opened; entry.npz looked for (three a name whose entry.json opens, two else).
struct EntryFiles
{
  std::optional<std::string> json;
  bool npz = false, npz_unknown = false;
};
EntryFiles ReadEntryFiles(const fs::path &store, const std::string &name,
                          std::int64_t *path_calls = nullptr);
StoredBuild ReadStoredBuild(const fs::path &store, const StoreIndex &index,
                            const StoreIndexRow &row, bool listed_twice,
                            const StoreReadOptions &options, const EntryFiles *files);

// THE STORE READ'S CHECKED ENTRIES (the held route's, on the root alone): by build name,
// the entry_json_sha256 its row pins (its entry.json checked against it at the read, R2),
// the box parent that entry.json names in box_of ("" where box_of is null) and, for the
// builds the section pass may hold, the entry's files as the read had them: what
// IndexRowsOfNames answers from, so that no rank opens an entry.json for it; and what the
// served builds' records read, for every build (3D and section): its row's family and key
// and the part of its entry.json's `convergence` MaRecordOf reads (RecordsConvergence: JSON
// text; ReadServedBuildRecords answers every served build from them on the root, reading
// no index and no file after the solve).
struct CheckedEntry
{
  std::string sha256, parent;
  std::optional<EntryFiles> files;
  std::string family, key;
  std::optional<std::string> convergence;
};
using CheckedEntries = std::map<std::string, CheckedEntry>;

// An unrefused build of the store read as its checked entry (no files).
CheckedEntry CheckedEntryOf(const StoredBuild &build);
// The part of a convergence record (null, or the store read's checked form) the served
// builds' records read (MaRecordOf: r_bar, types.MA's b_conv and r), as JSON text: parsed
// again, the same numbers to the bit and, where one is missing or of another type, the
// same refusal; the rest dropped (a section's record is ~2 KB as JSON, ~0.1 KB so).
std::string RecordsConvergence(const nlohmann::json &convergence);

// Keep in `checked` the files of each build of `names` it holds: taken out of `read` (the
// store read's, SpreadEntryFiles) where it has them, else read now (ReadEntryFiles, by the
// caller: the root). A name `checked` does not hold keeps nothing.
void KeepEntryFiles(CheckedEntries &checked, const fs::path &store,
                    const std::set<std::string> &names,
                    std::map<std::string, EntryFiles> &read);

// A CANDIDATE'S SHEET-CONTACT ROWS (ruling P6-R24 (c); P6 note 7.7, 14.2 (c)): what the
// lookup places a candidate by. Per vertex of sheet flag 1, in vertex order, its index, x y
// z in the build frame (um; the plane it lies on is its z against the frame's z0, read by
// the caller) and its group, from `build`'s archive (its read, JSON-only or full, gives the
// entry) by the page's R3 (ZIP to ORDER), the shapes, R4 (ZERO, FRAME) and R5 (INDEX,
// SHEET, ...). R6 to R9 are the full read's: a candidate it refuses leaves its owner to the
// next candidate in rank (P6-R24). A refused build keeps its refusal; a section or a build
// without an archive: FIELD-TYPE.
struct SheetContactRow
{
  std::int32_t vertex = 0;
  std::array<double, 3> x = {0.0, 0.0, 0.0};
  std::int32_t group = 0;
};
struct SheetContacts
{
  std::optional<StoreRefusal> refusal;
  std::vector<SheetContactRow> rows;
};
SheetContacts ReadSheetContacts(const fs::path &store, const StoredBuild &build);

// Every listed build and every refused key in words, as the reference reader writes them
// (tools/schema2.py read_library, SCH-R30): name -> "READ" or "REFUSED <check>", "key
// <key>"
// -> "REFUSED SERVED", "fact <name>" -> its unanchored components served in an
// electrostatic run; a refused index: one word "index" -> "REFUSED <check>". Each build is
// read and dropped in turn (a developer and test path: nothing is kept).
std::map<std::string, std::string> ReadStoreWords(const fs::path &store,
                                                  const StoreReadOptions &options);

// THE BINARY64 DEVELOPER DUMP PER OWNER (design note 14, T18-a; review MAJOR-3; ruling
// P7-R13: the tight bars read binary64 dumps only): what one owner's application read and
// made at one field. owner: its canonical index (P4); field: the field's index in its batch
// (a terminal, a mode); entry: the build's name; per wall vertex the device field there
// (vertex_values) and the load b; the group potentials (V_ref first); the amplitudes a in
// the stored row order; the energies per interface type over the owned slots.
struct OwnerDumpRecord
{
  std::int64_t owner = -1;
  int field = 0;
  std::string entry;
  std::vector<double> vertex_values, load, group_potentials, amplitudes;
  std::vector<TypeEnergy> energies;
};

// The dump's files by name, every number binary64 and unchanged: owners.json (per record
// its owner, field, entry and energy types, in record order) and, per array A of the
// record, A.npy ('<f8', the records' values one after another) with A_offsets.npy ('<i8',
// records + 1 values: record r's values are A[offsets[r]:offsets[r + 1]]); A =
// vertex_values, load, group_potentials, amplitudes, energies.
std::map<std::string, std::string>
OwnerDumpFiles(const std::vector<OwnerDumpRecord> &records);

// Write the files into dir on this process (not collective), through the checked writer.
void WriteOwnerDump(const fs::path &dir, const std::map<std::string, std::string> &files);

//
// THE MESH SIDE, COMMON TO EVERY PROJECTION FORM (commit p7-4a; design note 19.2-19.5,
// 19.7, 19.8 (6), 19.9): the placements of a DEVELOPER LIST, the owner blocks, the entries
// a rank holds, the placed walls' vertices located in the device mesh and the device
// field's values there by key, the group potentials by position. No projection form (the
// ruled 7-point walk is commit p7-4b's) and no product path calls it yet.
//

// One candidate of an owner, in the rank of page I3's scan (P6's lookup hands them): the
// build's name in the index and THE READING PAIR the run takes (page H2: i_r the
// representative's reading in its problem record, i_m the member's matched one).
struct PlacementCandidate
{
  std::string build;
  std::array<std::int64_t, 2> reading = {0, 0};
};

// One placement of a stored 3D build at an owner (design note 3; schema page H2, I3), from
// a developer list (P6's lookup hands the same later): the owner's canonical index (P4's
// order), its candidates in rank, the member's reading frame (O_m in um, M_m row-major with
// rows e1 and e2: the frame of its reading i_m, in the device frame), its sheet's z (z_m,
// um) and substrate side (-1 or +1: the side of the sheet its substrate lies on, page B),
// and its owned slots. `build`, `reading`: the candidate that serves it (ServeCandidates);
// none: `build` empty and `fallback` the reason. No conductor map (ruling P7-R33): each
// group's potential is read by position at its placed SHEET contacts.
struct Placement
{
  std::int64_t owner = -1;
  std::vector<PlacementCandidate> candidates;
  std::array<double, 2> origin = {0.0, 0.0};
  std::array<double, 4> frame = {1.0, 0.0, 0.0, 1.0};
  double z = 0.0;
  int substrate_side = 1;
  std::vector<int> owned_slots;
  std::string build;
  std::array<std::int64_t, 2> reading = {0, 0};
  std::string fallback;
  std::vector<std::string> passed_over;  // per candidate passed over, in rank: its word
  // The SHEET contacts of `build` the lookup's group map did not read (stored vertex ids,
  // ascending; ruling WR-R50): never read by the serving.
  std::vector<int> unread_contacts;
};

// The developer list {"Placements": [{"Owner", "Candidates": [{"Build", "Reading": [i_r,
// i_m]}], "O", "M", "z", "SubstrateSide", "OwnedSlots"}]}: every field required, typed and
// finite, no other field, owners strictly increasing, at least one candidate, i_r and i_m
// not negative, SubstrateSide -1 or +1, M orthonormal entrywise to 1e-12 (page H4's bar).
// Throws std::runtime_error naming what fails. No candidate is served yet.
std::vector<Placement> ParsePlacementList(const nlohmann::json &list);

// THE OWNER BLOCKS (design note 19.2): owner o of `work` (canonical order) goes to the rank
// r with r W <= P w_o < (r + 1) W, w_o the work before it, W the total and P `ranks`; an
// owner with w_o = W (no work after all the work) to the last rank, P - 1 (W = 0: every
// owner to rank 0). The blocks depend on the work and P alone.
std::vector<int> OwnerBlocks(std::span<const std::int64_t> work, int ranks);

// THE BLOCKS BY ENTRY (ruling WR-R58, M1): the items ordered by `first` (each item's first
// candidate's row in the store index; equal rows in item order), then OwnerBlocks of their
// work in that order. The items of one entry lie on the consecutive ranks their work spans,
// so the builds held summed over the ranks are at most the distinct first candidates +
// ranks - 1, plus the further candidates a rank reads: never (ranks) x (entries). The
// blocks depend on the work, `first` and P alone.
std::vector<int> EntryBlocks(std::span<const std::int64_t> work,
                             std::span<const std::int64_t> first, int ranks);

// Each item's first build name's row in `index` (rows.size() where the name is empty or
// not listed), formed on the root (`names` there: the item's candidate builds in rank) and
// broadcast. Collective.
std::vector<std::int64_t> FirstCandidateRows(const StoreIndex &index,
                                             const std::vector<std::string> &names,
                                             MPI_Comm comm);

// Which checked files IndexRowsOfNames sends with the rows: kHeld, every listed name's (the
// section pass holds each build from them); kServed, those the root keeps, with the rows
// pinning the sha256 the store read checked (the served builds' records: a build served
// from those bytes is described from them, whatever its row says now; a build without
// kept files is read from the disk).
enum class CheckedFilesSent : std::uint8_t
{
  kHeld,
  kServed
};

// M2 (ruling WR-R58): THE INDEX HELD ON THE ROOT ALONE. `index` is the whole index on the
// root (the other ranks pass an empty one); each rank passes the builds it may read. Each
// rank gets the index's refusal, Test, R and fields without the two lists; every row of
// each of its names and of the box parent `checked` holds for each listed one (no rank
// opens an entry.json), in the index's order; the key refusals of those rows' keys. With
// `files` (given on every rank or on none), each listed name's checked files too, in the
// same scatter, into *files. HoldEntries, ServeCandidates and ServeStoredModels read a
// build of those names from it exactly as from the whole index. A listed name whose rows
// pin other bytes than `checked` (the root's) holds (the library changed during the run) is
// sent without files and parent, its rows with an empty sha256 that no bytes hash to: it
// is held refused (JSON-SHA), as a changed entry.json is. A name `checked` holds that the
// index no longer lists (the index re-written under the run) is sent by its name alone
// (StoreIndex::checked_unlisted): held refused (JSON-SHA) too. Collective; a failed read or
// parse is thrown after the collectives (on the rank that met it: the caller tells it on
// every rank; the other ranks get no rows from a failed root), as is (on the root) a listed
// name `checked` does not hold, or without files where `files` asks them with kHeld (a
// defect of the program).
StoreIndex IndexRowsOfNames(const StoreIndex &index, const CheckedEntries &checked,
                            const std::vector<std::string> &names, MPI_Comm comm,
                            std::map<std::string, EntryFiles> *files = nullptr,
                            CheckedFilesSent sent = CheckedFilesSent::kHeld);

// Each placement's work (gap of wording W4 of lane p7-4d): the stored triangle count (the
// rows of T) of its first candidate whose index row is BUILT, read from T's NPY header; 0
// where none is, or its archive gives no T (it goes to the fallback when read). The index
// holds no count (a gap of the page): each distinct such archive is read once, the i-th
// (in the order the root's list first needs it) by rank i mod the ranks, the counts summed
// over the ranks. A property of the list and the store, never of a rank's reads (the root's
// list and index; the same integers on every rank). Collective.
std::vector<std::int64_t> PlacementWork(const fs::path &store, const StoreIndex &index,
                                        const std::vector<Placement> &placements,
                                        MPI_Comm comm);

// THE ENTRIES A RANK HOLDS (design note 19.3, way (a)): every build its block's placements
// use, read once by ReadStoredBuild and kept for the run. HoldEntries makes the held set
// exactly `names` (reads the missing, drops the others): a new block assignment
// re-distributes by it. A name the index does not list is held refused (LISTING; JSON-SHA,
// words 'not listed in the index at the serving's read', where the store read checked it:
// StoreIndex::checked_unlisted). `reads` counts the builds read. With `files`
// (IndexRowsOfNames'), a listed name is read from its files there and opens no entry.json
// (none there: a defect, std::logic_error). A name whose rows pin an empty sha256
// (IndexRowsOfNames' changed build) is held refused (JSON-SHA), never read.
struct HeldEntries
{
  std::map<std::string, StoredBuild> builds;
  std::size_t reads = 0;
};
void HoldEntries(HeldEntries &held, const fs::path &store, const StoreIndex &index,
                 const std::vector<std::string> &names, const StoreReadOptions &options,
                 const std::map<std::string, EntryFiles> *files = nullptr);

// THE STORE'S TWO HASH CHECKS: a build refused by one at the serving is
// not the build of record: JSON-SHA, its entry.json other than the bytes the store read
// checked before the solve (the library changed under the run); NPZ-SHA, its archive other
// than the one its entry.json pins (changed since it was written). A file the check cannot
// read (not on disk, or not readable) is refused by that check too, its refusal's words
// beginning kUnreadableWord (UnreadableRefusal): the bytes of record are not there.
// HashRefusedBuilds: this rank's held builds refused by each, in kHashChecks' order, of
// them the unreadable, and their names; SumHashRefusals sums the holds over the ranks and,
// where one is above 0, joins the names (collective; the same on every rank).
// LibraryChangedWords: a stage line's words for the sums (the holds, the distinct builds,
// the first by name), empty where both holds are 0 (an unchanged library's line is as
// before).
inline constexpr std::array<const char *, 2> kHashChecks = {"JSON-SHA", "NPZ-SHA"};
inline constexpr const char *kUnreadableWord = "UNREADABLE";
bool UnreadableRefusal(const StoreRefusal &refusal);
struct HashRefusals
{
  std::array<double, 2> holds = {0.0, 0.0};       // by check: the builds held refused
  std::array<double, 2> unreadable = {0.0, 0.0};  // of them, those whose file was not read
  std::array<std::set<std::string>, 2> builds;    // the builds refused, by name
};
HashRefusals HashRefusedBuilds(const HeldEntries &held);
void SumHashRefusals(HashRefusals &refused, MPI_Comm comm);
std::string LibraryChangedWords(const HashRefusals &refused);
// The lookup's line's words for the candidates' contacts refused at their archive's read by
// NPZ-SHA (`refused`'s second check: the entries, of them the unreadable, their names; the
// root's), empty where none is (an unchanged library's line is as before).
std::string ContactsChangedWords(const HashRefusals &refused);
// THE LOOKUP'S COUNT OF ONE CANDIDATE'S CONTACTS (WireLookup's contacts function, on the
// root; ContactsChangedWords says it): contacts refused by the archive's hash (NPZ-SHA)
// count one in `refused`'s second check (of it the unreadable) with the build's `name`;
// any other contacts count nothing.
void CountContactsRefusal(HashRefusals &refused, const SheetContacts &contacts,
                          const std::string &name);

// B's form of a frame (O, M): O two floats without -0.0, M two rows of two floats, each
// entry canonical (C3), |M M^T - I| <= 1e-12 entrywise; R1 of problem.frames, and package
// P6's library read of a 3D entry's frame (review 1 of lane P6b, MINOR-3).
bool FrameFormOk(const nlohmann::json &O, const nlohmann::json &M);

// THE PLACEMENT'S MAP of a stored 3D build at a member (page H2; N4): with (O_r, M_r) the
// representative's reading i_r's frame (problem.frames[i_r]; a converted entry, whose
// problem is null: O_r = 0, M_r = I and i_r 0 only) and (O_m, M_m) the member's,
// M_p = M_r^T M_m and O_p = O_m - O_r M_p: x_u = O_p + x M_p in plan (a reflection when
// det M_p < 0); z_u = z_m + s_z (z - z0) with s_z = +1 where the member's sheet's substrate
// side is the entry's (B), else -1; a normal as a vector, n_u = (n_xy M_p, s_z n_z).
struct PlacedFrame
{
  std::array<double, 2> origin{};                      // O_p, um
  std::array<double, 4> frame = {1.0, 0.0, 0.0, 1.0};  // M_p, row-major
  double z_member = 0.0, z0 = 0.0;                     // z_m and the entry frame's z0, um
  int s_z = 1;
};
// std::nullopt where i_r is not a reading of the entry or i_m is negative (READING).
std::optional<PlacedFrame> ComposePlacedFrame(const Placement &placement,
                                              const std::array<std::int64_t, 2> &reading,
                                              const StoredBuild &build);
std::array<double, 3> PlacedPoint(const PlacedFrame &f, const double *x);   // um
std::array<double, 3> PlacedNormal(const PlacedFrame &f, const double *n);  // unit

// A STORED SECTION's s_z at a member station (ruling WR-R22; sections only: a stored 3D
// build keeps the rule above): a section is stored canonical (its own substrate at y < 0,
// its own sheet at y = 0, the facing sheet at y = +g), so the frame's up (s_z e_z) is the
// normal of the member's own sheet pointing away from the member's own substrate, into the
// gap: s_z = -member_substrate_side (-1 or +1, the device's station record), never decided
// by the entry's (its representative's) side. std::invalid_argument for another side.
int SectionStationSz(int member_substrate_side);

// THE PASS-OVER (page I3 and R's footer; ruling P7-R36): each placement of `block` is
// served by its first candidate in rank whose index row is BUILT (a 3D build; in a product
// library the key's SERVED build, SCH-R22), read whole (R1 to R11) and not refused, not
// built for a box (I4: never offered; ruling P7-R45), a 3D wall, whose reading pair
// composes a frame; a candidate passed over adds its word to `passed_over`: LISTING (not
// listed), its row's state (NOT-BUILT, WALL), FAMILY, SERVED, its refusal's check, BOX,
// READING. Every candidate read is held (read once, kept); where `index` is refused (the
// serving's read of it), every candidate is held refused (JSON-SHA, UNREADABLE: HoldOne).
// None serves: `build` empty,
// `fallback` NOT-BUILT where no candidate's row is BUILT and one is NOT-BUILT, else STAMP
// (the page's 'none passes'). Not collective.
void ServeCandidates(std::vector<Placement> &block, HeldEntries &held,
                     const fs::path &store, const StoreIndex &index,
                     const StoreReadOptions &options);

// DELTA_OUT (design note 19.9; a named setting, S0.6): a wall point outside every cell by
// at most this many R is evaluated by the nearest boundary cell's polynomial extended.
inline constexpr double kDeltaOutOverR = 0.01;

// THE PLACED WALLS OF A RANK'S BLOCK, LOCATED (design note 19.4 (1), 19.8 (6), 19.9): per
// placement (in the block's order) its build's wall vertices placed by H2 and scaled by
// `length_scale` (um to the mesh's unit), each located by DistributedPointLocator (no
// gslib fallback) and each one in no cell by THE SECOND PASS:
// the cells whose boxes expanded by `delta_out` (absolute, mesh units) hold it are the
// candidates; the nearest of their boundary faces (the distance to the triangle of the
// face's canonical vertices, ties by those vertices: a property of the mesh) gives the
// cell, whose polynomial is extended there when that distance is at most `delta_out`;
// beyond, the vertex is held by none and its placement goes to the fallback, reason DRIVE
// (`drive`, its count of such vertices). Only a build of state BUILT, read with its arrays
// and not refused, a 3D wall, is placed, by the frame its served reading pair composes
// (`build` and `reading` of ServeCandidates; ComposePlacedFrame, PlacedPoint); any other
// placement has no vertex and is counted to the fallback (`unplaced`; the reason is its
// build's: NOT-BUILT, WALL, the refusal, READING; or its `fallback`). No decision reads a
// rank, an element number or the locator's own tolerances.
// Collective. (LocatePlacedWalls and EvaluatePlacedVertices are
// defined in identificationv2placement.cpp, the one unit of this header that calls the
// locator.)
struct LocatedWalls
{
  std::vector<std::size_t> offsets;  // placement p's vertices: [offsets[p], offsets[p + 1])
  std::vector<double> points;        // x y z a vertex, in the mesh's unit
  std::vector<int> rank, element;    // the holding cell's rank and local element; -1: none
  std::vector<double> reference;     // the reference coordinates there, 3 a vertex
  std::vector<double> outside;     // 0 in a cell, else the nearest boundary face's distance
  std::vector<std::size_t> drive;  // per placement: its vertices held by none
  std::vector<bool> unplaced;      // per placement: its build not placed (the fallback's)
};
LocatedWalls LocatePlacedWalls(mfem::ParMesh &mesh, const std::vector<Placement> &block,
                               const HeldEntries &held, double length_scale,
                               double delta_out);

// THE VERTEX VALUES OF A FIELD BATCH (design note 19.5 on the vertex set; 19.7's keys): per
// field and located vertex the device field there, evaluated by the holding cell's rank
// from its local dofs at the vertex's reference coordinates and returned to the owner rank,
// in the key order (placement, stored vertex id): values[f][v], NaN for a vertex held by
// none. Scalar fields. Collective.
std::vector<std::vector<double>>
EvaluatePlacedVertices(const LocatedWalls &walls,
                       std::span<const mfem::ParGridFunction *const> fields, MPI_Comm comm);

// THE GROUP POTENTIALS BY POSITION (rulings P7-R33, P7-R35; design note 5.1, 5.3): per
// stored group k, V_k = the mean of the device potential at k's placed SHEET contacts
// (sheet flag 1; a FAR-FACE contact lies off the device's sheet and is never read), summed
// in vertex order, and spread_k = the largest difference of two reads there (max - min).
// The entry is CONDUCTORS at this field (served by the fallback, never raw) when a spread
// exceeds kRoundOffBar of the drive D = |excitation_potential| (ruling WR-R83), or a group
// has no SHEET contact or a value that is not finite (held by none); spread_over_drive: the
// largest finite spread over D (0 where every spread is 0; NaN where none is finite), the
// run's printed margin. `masked` (empty, or one flag a vertex): a vertex flagged 1 is not
// read (a CONTACT-SLIVER piece's, SliverMask: rulings WR-R27, WR-R32); another size is a
// contract violation (std::invalid_argument).
//
// THE ROUND-OFF BAR OF THE ELECTROSTATIC ROUTE (rulings WR-R77 (i), WR-R83), one name for
// both checks, the group spread here and a contact run's departure (the electrostatic
// callers of ContactRunDeparture), each over the drive D (the excitation's largest |phi|):
// on the electrostatic route every read point lies on prescribed metal, so a reading
// departs from its conductor's potential only by round-off amplified by the operations (the
// face's sum, the placed point's offset, the means: at most about 4e6 units under the
// models' and meshes' caps), while a true mismatch is a difference of prescribed
// potentials, D itself. The bar is the geometric mean of the two scales, the square root of
// the machine epsilon (2^-52), 2^-26 (about 1.49e-8), and needs no cap of its own while
// that amplification stays below 2^26 (6.7e7): the run prints its margin (both checks'
// largest passing and smallest refused over D, palace.json).
inline const double kRoundOffBar = std::sqrt(std::numeric_limits<double>::epsilon());
struct GroupPotentials
{
  std::vector<double> potential, spread;  // per group, group 0's (V_ref) first
  bool conductors = false;
  double spread_over_drive = std::numeric_limits<double>::quiet_NaN();
};
GroupPotentials ReadGroupPotentials(const StoredBuild &build,
                                    std::span<const double> vertex_values,
                                    double excitation_potential,
                                    std::span<const std::uint8_t> masked = {});

// The owners' dump records of every rank on the root, ordered by (owner, field); empty on
// the other ranks. Collective.
std::vector<OwnerDumpRecord>
GatherOwnerDumpRecords(const std::vector<OwnerDumpRecord> &records, MPI_Comm comm);

}  // namespace identv2

}  // namespace palace

#endif  // PALACE_MODELS_IDENTIFICATION_V2_FIELD_HPP
