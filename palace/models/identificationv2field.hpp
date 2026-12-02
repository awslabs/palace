// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_FIELD_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_FIELD_HPP

#include <array>
#include <cstdint>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
#include "models/identificationv2application.hpp"
#include "utils/filesystem.hpp"

namespace palace
{

struct LibraryCheckLibrary;

namespace identv2
{

//
// THE MESH SIDE OF THE APPLICATION OF STORED RESPONSES (package P7; design note 12). This
// unit reads the stored library (commit p7-3; ruling P7-R3): the index and, per build, its
// entry.json and entry.npz in the form of the shared schema page of record
// (v1/lanes/idv2-schema/SCHEMA.md, draft 6b, decision 2488), every check of the page's
// section R run in its order, each refusal by the page's name. records/ is never opened.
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
// kind) or "SECTION" (Sections, with its rank).
struct StoreIndexRow
{
  std::string family, key, kind, name, entry_json_sha256, state;
  bool served = false;
  int rank = -1;
};

// THE INDEX <store>/process-library.json (page I3, Version 4), read once a run. `fields`:
// the file as read (an entry's compared stamps equal its fields as JSON values, T1); the
// rows of Entries3D then Sections as listed; per key whose served marks break SCH-R16 (a
// product library: not exactly one served build of the key) the refusal SERVED. A refused
// index
// (`refusal` set) holds nothing else.
struct StoreIndex
{
  std::optional<StoreRefusal> refusal;
  nlohmann::json fields;
  bool test = false;
  double matching_radius = 0.0;  // R, um
  std::vector<StoreIndexRow> rows;
  std::map<std::string, StoreRefusal> key_refusals;  // by key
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
// (TEST-LIBRARY, SCH-R16). check_npz_sha256: entry.json's npz_sha256 checked against the
// archive (NPZ-SHA, page F5 (1): the product checks it only under a developer option).
struct StoreReadOptions
{
  bool developer = false;
  bool check_npz_sha256 = false;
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
// components: NO-SHEET-CONTACT (a component without a SHEET contact, or no SHEET contact of
// group 0) for every run; for a run in refused_runs, NO-SHARED-GROUP when a component is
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
// field, served and listed (a fact) for an electrostatic one.
std::vector<std::size_t> UnanchoredComponents(const std::vector<WallComponent> &components);

// One build as the reader makes it (page B, F): `entry` = its entry.json; with an archive
// (npz_sha256 not null) its arrays as the array core's StoredEntry (a BUILT build with
// every slot's responses, a NOT-BUILT or WALL one with its basis alone: X1, X4), what the
// core's at-load checks make of it (design note 2.4), and the page's arrays the core does
// not hold: per vertex the sheet flag (3D: 0 free, 1 SHEET, 2 FAR-FACE), CHECK2's
// combination (C's row 1) and per response both check energies (QC), and per owned sub-slot
// its distinct segments (seg_s<i>, two ends x y z each). A sub-slot's segments enter
// StoredEntry as one polyline per chain of segments joined end to end at equal points (a
// sub-slot can hold separate pieces); a 3D wall's components (information, P7-R31). A
// refused build holds its refusal and nothing to serve.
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
};

// Read one listed build: every check of the page's section R in its order, R1 (entry.json)
// to R10 (the stamps against the index, the Test flag, the listing), and between R7 and R8
// WallComponentRefusal on a 3D wall's components (NO-SHEET-CONTACT for every run,
// NO-SHARED-GROUP for a Maxwell run only); then the core's PrepareStoredEntry.
// `listed_twice`: its name is listed more than once (LISTING).
StoredBuild ReadStoredBuild(const fs::path &store, const StoreIndex &index,
                            const StoreIndexRow &row, bool listed_twice,
                            const StoreReadOptions &options);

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

}  // namespace identv2

}  // namespace palace

#endif  // PALACE_MODELS_IDENTIFICATION_V2_FIELD_HPP
