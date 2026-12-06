// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_PREFLIGHT_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_PREFLIGHT_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2items.hpp"
#include "models/identificationv2keys.hpp"
#include "models/identificationv2problems.hpp"
#include "models/identificationv2split.hpp"
#include "models/identificationv2statement.hpp"

namespace palace
{
class IoData;
}  // namespace palace

namespace palace::identv2
{

struct DeviceStageResult;
struct EdgeStageResult;
struct LibraryProcess;
struct SplitStageInput;
struct SplitStageResult;
struct StatementStageResult;

//
// PACKAGE P6, COMMIT a2: THE PREFLIGHT (design note 11.1; the file form of lane P6p's
// CONTRACT 2, which keys/problem3d.py reads; rulings P6-R76, R82, R93, R94, R96-R99). On
// the root after P5's split stage: every 3D owner's problem formed by a1's
// FormOwnerProblem, its faces inside the cut read for the substrate side, the problems
// written with their K record, and the station record beside P3b's station file. NOTHING
// IS SERVED OR APPLIED (the lookup is commit a4's, the application package P7's). Nothing
// calls it with the switch off.
//

// The pass directory's entries this package adds (the test of a pass's names reads them
// beside the other packages' lists): the station record's directory. The preflight's own
// directory is <Output>/identification-v2-preflight/ (a later pass's own: in its pass).
inline constexpr std::array<std::string_view, 1> kPreflightPassDumpNames = {
    "station-record"};

// THE FACES OF THE METAL SHEETS (ruling P6-R96 Q1): per kept triangle of P1's
// classification (CSR off), the words of its gathered METAL copies: the sign of the z of
// the winding's normal (out of element[0]; by the exact turn test) and the materials of its
// two volumes (-1 none); a crack's two copies joined into one face (JoinCrackCopies,
// P6-R104; counted in joined). A copy with a corner of no welded node (WeldedNodeOf within
// tau_id) or of no kept triangle is counted, never read; one whose normal's z is exactly 0
// or whose corners lie outside the exact test's domain is counted too (no word).
struct SheetFaces
{
  std::vector<std::int64_t> off;
  std::vector<SheetFace> face;
  std::int64_t unwelded = 0, not_kept = 0, vertical = 0, joined = 0;
};
SheetFaces SheetFacesOf(const BoundaryTriangles &gathered, const EdgeClassification &c,
                        double tau_id);

// THE FACES INSIDE AN OWNER'S CUT (m6; ruling P6-R96 Q1): the own layer's metal triangles
// that P3b's kept index finds in S's plan box dilated by r_cut, kept where P5's own W1
// predicate split::PlanTriangleDistance puts them within r_cut of S (r_cut = MODEL_CUT_R R
// in identification units), each with its words in SheetFaces' order.
std::vector<SheetFace> FacesInCut(const split::CutProblem &cp, std::int32_t layer,
                                  const SheetFaces &faces, const EdgeClassification &c,
                                  const split::MetalInBoxFunction &metal, double r_cut);

// A CORNER MEMBER's KIND (ruling P6-R96 Q3; base 13's modelkey.kind_of): its P2 member's
// sub-cluster kinds, one 'F' corner-fillet (2), one other corner-single-vertex (0), more
// than one corner-compound (1); none: -1 (the owner has no row, counted NO-SUB-CLUSTER).
int CornerKindOf(const std::vector<SubCluster> &subs);

// ONE FORMED PROBLEM as the file holds it (P6p CONTRACT 2): the owner (its OwnerList row),
// the family (0 corner, 1 window: problem3d.py's FAMILIES), the weight (THE OWNED LENGTH in
// integer pm, at least 1, by OwnedLengthPm for both families: rulings P6-R96 Q3, P6-R117),
// the own layer and its LOCAL side (P6-R82), z0 / zf in um (NaN: no facing sheet), a1's
// problem with its K record, and the device side in um: S (the cut's stretch, a corner's
// class arms included: d_S), THE OWNED STRETCH (o_*: a window's S; a corner's turn run, its
// spans' polylines, P6-R117) and the kept pieces' A then B.
struct PreflightProblem
{
  std::int64_t owner = -1;
  std::uint8_t family = 0;
  std::int64_t weight_pm = 0;
  std::int32_t layer = -1, facing_layer = -1;
  int side = 0;
  double z0_um = 0.0, zf_um = 0.0;
  Problem3D problem;
  std::vector<std::vector<std::array<double, 2>>> S_um, owned_um;
  std::vector<std::array<double, 4>> ab_um;
};

// A SPAN IS ITS WHOLE LOOP (ruling P4-R43 (2), the owner cells' WholeSpan): its owner row
// is WHOLE_LOOP (ROW_FLAGS; P5 sets the flag when any span of the row is whole) and its
// ends are equal, or it is the row's one span (ROW_SPANS spans). The one reading of the
// flag for the owned length, the owned stretch and the hand-over's wedge nodes.
bool WholeSpanOf(std::uint8_t row_flags, std::int64_t row_spans, double xi0, double xi1);

// THE OWNED LENGTH (rulings P6-R96 Q3, P6-R117; one function for the preflight's weight and
// the hand-over's length): the owner's spans on P1's kept arclength (a whole-loop span, by
// P4-R43 (2)'s reading of a WHOLE_LOOP row, its chain's length chain_length[c]; a span
// across a loop's start L - xi0 + xi1) times the mesh unit in um, in pm; rint, formed in
// double, AT LEAST 1 pm (THE FLOOR, ruling P6-R124 MINOR-4: the one number of the weight
// and the hand-over's length, never 0); std::logic_error beyond an int64.
std::int64_t OwnedLengthPm(const split::OwnerList &list, std::size_t row,
                           std::span<const double> chain_length, double to_um);

// THE OWNED STRETCH of a corner (ruling P6-R117): per span its kept polyline from xi0 to
// xi1 in the walk's direction (the metal on its left), its ends interpolated on their kept
// pieces, across a loop's start through node 0, a whole-loop span (P4-R43 (2)) closed at
// node 0; x, y in um.
std::vector<std::vector<std::array<double, 2>>>
OwnedPolylinesUm(const split::OwnerList &list, std::size_t row,
                 std::span<const KeptPolyline> kept, double to_um);

// THE OWNED ROWS (page 7f A 'owned'; rulings P6-R119 (1), P6-R120, P6-R121): a problem
// states owned rows where its own stretch is not its claim: a corner, one row a segment of
// its owned polylines (owned_um) in their order; a window owns its whole S and states none
// (the builders' slot 0 is then the claim). A row is Group, Conductor, Slot, Role, Radius
// (the index's literal), X0, Y0, Z0, X1, Y1, Z1 (um, device frame, Z = z0_um); only owned
// Signature rows of slot 0 are stated, the cut's other pieces are the builders'.
inline constexpr double kOwnedRowGroup = 1.0, kOwnedRowConductor = 1.0, kOwnedRowSlot = 0.0;
inline constexpr double kOwnedRowRoleBoundary = 0.0, kOwnedRowRoleSignature = 1.0;
std::vector<std::array<double, 11>> OwnedRows(const PreflightProblem &p, double R_um);

// What the stage counts (its line): a1's OwnerCounts (by OwnerOutcome, OPEN-FACE beside);
// the corner problems of no owner (a P3 member without a T2 row) and of no sub-cluster;
// the owners whose cut's z is no layer's (OFF-LAYER: a film off the z planes, rulings
// P5-R41, P6-R118; counted after STATION-CHECK and NO-SUB-CLUSTER, before ProblemOf's
// causes); the faces inside the cuts by their volumes (two read, one skipped); the problems
// formed (corners, windows); the layers that appear with both sides (one layer, two entries
// of preflight.json's sheets, ruling P6-R96 Q2).
struct PreflightCounts
{
  OwnerCounts owners;
  std::int64_t no_owner = 0, no_subcluster = 0, off_layer = 0, faces_two = 0, faces_one = 0,
               cracks_joined = 0;
  std::array<std::int64_t, 2> formed{};
  std::int64_t layers_two_sides = 0;
};

// THE STAGE's INPUT: P5's input and result (its chains, members, corners, layers and the
// cut problems with the owner list), P2's statement (the members' sub-clusters), P3b's
// result (its kept index and layers, its conductors), P1's gathered triangles, the device
// stage's permittivity (P6-R82 (1)), the process as the index states it (the five numbers
// and LengthUnit: P6-R98), R (identification units), R_um (the literal) and tau_id.
struct PreflightStageInput
{
  const SplitStageInput *split = nullptr;
  const SplitStageResult *result = nullptr;
  const StatementStageResult *statement = nullptr;
  const DeviceStageResult *device = nullptr;
  const BoundaryTriangles *gathered = nullptr;
  std::function<std::array<double, 3>(int)> permittivity;
  std::optional<std::array<double, 5>> profile;
  std::string length_unit;
  double R = 0.0, R_um = 0.0, tau_id = 0.0;
};
// THE STAGE's RESULT: the formed problems in owner order; the counts; per layer (P5's
// layer ids) its z in identification units and its WHOLE-SHEET reading (SheetSideOf on
// every face of the layer: the station record's side, a count for the 3D owners); the
// refusal (empty, or NO-PROFILE / PROFILE-UNIT: then nothing is formed, P6-R98 (1), (2));
// for the wiring (a4, P6-R102 G1): per owner list row its fate (kFateNoProblem: no cut
// problem of it; else its OwnerOutcome, kFateNoSubCluster or kFateOffLayer) and per layer
// a1's sheet.
inline constexpr std::int8_t kFateNoProblem = -1, kFateNoSubCluster = 7, kFateOffLayer = 8;
struct PreflightStageResult
{
  std::vector<PreflightProblem> problems;
  PreflightCounts counts;
  std::vector<double> layer_z;
  std::vector<SheetSideRead> layer_side;
  // Per layer whose whole reading is 0 (null in the station record): its stations, RAW,
  // counted with their cells' length in R (ruling P6-R96 Q6).
  std::vector<std::int64_t> null_side_stations;
  std::vector<double> null_side_length_R;
  std::string refusal;
  std::vector<std::int8_t> owner_fate;
  std::vector<PlanSheet> sheets;
  double seconds = 0.0;
};
void RunPreflightStage(const PreflightStageInput &in, PreflightStageResult &out);
// A formed problem's device side in um (P6-R96 Q3): S as handed (x to_um), the kept pieces'
// ends, z0 and zf. The weight and the owned stretch are the owner's (OwnedLengthPm,
// OwnedPolylinesUm: RunPreflightStage sets them, P6-R117).
void PreflightDeviceSide(const split::CutProblem &cp, double R, PreflightProblem &p);
// A FORMED problem's own fields (RunPreflightStage; rulings P6-R96 Q3, P6-R117): owner,
// family (0 corner, 1 window), its layers, its LOCAL substrate side SIDE, the device side
// (PreflightDeviceSide), the weight (OwnedLengthPm of the owner's row CP.owner of LIST) and
// the owned stretch (a corner's OwnedPolylinesUm, a window's S).
void FillFormedProblem(const split::CutProblem &cp, bool is_corner, std::int32_t own,
                       std::int32_t facing, int side, double R,
                       const split::OwnerList &list, std::span<const double> chain_length,
                       std::span<const KeptPolyline> kept, double to_um,
                       PreflightProblem &p);

// THE PREFLIGHT's FILES (note 11.1; P6p CONTRACT 2; problem3d.py's read_preflight):
// preflight.json (preflight_version 1, mesh_sha256, config_sha256, R_um the literal, t_R,
// the rule version, k_source ONE-COUNT, the profile as read, sheets, counts),
// problems3d.npz (pairs.pack3d's arrays of the formed problems in owner order, then
// EXTRA3D's: p_K 160 and p_K_cause 4 UNDECIDED on every row, ruling P6-R74; c_off / c_rows
// the OwnedRows of each problem, P6-R120) and owners.npz (the pass's OwnerList.<field>.npy
// files, the prefix dropped).
// THE SHEETS are the distinct (z um, side) pairs of the formed problems in (z, side) order,
// p_sheet each problem's pair: ONE LAYER APPEARS TWICE when its owners' local sides differ
// (P6-R96 Q2; the form has no field for the layer's index). Both npz files by
// npy::FormatNpzFiles (a limit there throws npy::NpzLimitError).
struct PreflightFacts
{
  std::string mesh_sha256, config_sha256;
  double R_um = 0.0;
  std::array<double, 5> profile = {};
};
std::map<std::string, std::string>
PreflightFiles(const PreflightStageResult &r, const PreflightFacts &facts,
               const std::map<std::string, std::string> &pass_files);

// THE STATION RECORD (P6-R76 Q1 (A); sections2d/stations.py read_record) beside P3b's
// station file: header.json {schema 'p6-station-record-1', stations_header_sha256 (the
// sha256 of the station file's header.json bytes), n_stations (that header's),
// metal_definition 'p3b-conductors', sheets [{z in mesh units as the station file writes
// positions, substrate_side the layer's WHOLE-SHEET reading or null for 0}], arrays (listed
// as the station file lists its own), sha256_of} and per station StationSMP.K 160,
// StationSMP.K_cause 4 UNDECIDED (P6-R74) and StationSMP.K_grow 0.0 (P6-R96 Q6). k: the
// mesh length scale (identification units to mesh units).
std::map<std::string, std::string> StationRecordFiles(const PreflightStageResult &r,
                                                      const std::string &stations_header,
                                                      double k);

// The stage's one line (its counts; the whole-sheet sides with the RAW stations of a null
// layer; the layers with both local sides; where the preflight was written, or why not).
std::string PreflightStageLine(const PreflightStageResult &r, const std::string &written);

// THE STAGE AT THE SEAM (note 11.1; rulings P6-R96 Q5, (i), P6-R98): on the root after P5's
// stage, from its hand-out. write.record: the station record's files (always, when P3b's
// station file exists). THE PASSES: the first pass's preflight files go to write.preflight
// (the preflight directory) and their digest (the sha256 of owners.npz and of
// problems3d.npz) to first_digest; a later pass states by digest that its files equal the
// first pass's (then none is written), else its own go to write.preflight with
// write.in_pass set (its pass directory) and the line says so. A REFUSAL (NO-PROFILE,
// PROFILE-UNIT) or A LIMIT OF THE FORM (npy::NpzLimitError, p_sheet's int8): no preflight
// file; in a PreflightOnly run the returned text is a named stop (the run has no other
// product), in a full run the line names it and the text is empty. Any other exception is
// StageStopText's stop.
struct PreflightSeam
{
  bool preflight_only = false;
  std::string mesh_sha256, config_sha256;
  double k = 1.0;  // the mesh length scale
};
struct PreflightWrite
{
  std::map<std::string, std::string> preflight, record;
  bool in_pass = false;
  PreflightStageResult stage;  // the stage's result, for the wiring (a4)
};
std::string PreflightStageOnRoot(const PreflightSeam &seam, const PreflightStageInput &in,
                                 const std::map<std::string, std::string> &pass_files,
                                 const std::map<std::string, std::string> &station_files,
                                 std::string &first_digest, PreflightWrite &write,
                                 std::string &lines);

// THE SEAM's ONE CALL (identificationv2.cpp): the stage's input and facts formed from the
// pass (the device stage's permittivity, P6-R82 (1); the mesh file's and the
// configuration's sha256, the sha256 of no bytes where none was read; tau_id =
// FilterTolerance(X, R)), the first pass's digest kept per output directory (a process may
// run several outputs).
std::string
PreflightAtSeam(const IoData &iodata, bool preflight_only, const LibraryProcess &process,
                double R_um, const EdgeStageResult &stage,
                const StatementStageResult &statement, const DeviceStageResult &device,
                std::span<const std::array<double, 2>> extent_um,
                const SplitStageInput &split_input, const SplitStageResult &split,
                const std::map<std::string, std::string> &pass_files,
                const std::map<std::string, std::string> &station_files,
                PreflightWrite &write, std::string &lines);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_PREFLIGHT_HPP
