// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_MESH_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_MESH_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <string>
#include <string_view>
#include <vector>
#include <mpi.h>
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellsboxes.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2ownercellssubdivision.hpp"

namespace mfem
{
class ParMesh;
}  // namespace mfem

namespace palace
{
class IoData;
}  // namespace palace

namespace palace::identv2
{
struct EdgeClassification;
struct StationList;
namespace split
{
struct OwnerList;
struct SplitChain;
}  // namespace split
}  // namespace palace::identv2

namespace palace::identv2::owners
{

//
// THE MESH UNIT OF PACKAGE P4 (identification v2; design note version 7, 8.6, 11 commit 5;
// rulings P4-R41, P4-R42; CONTRACT-56 of its lane): the root's owner list and chains from
// package P5's stage, ONE computation of the owner segments on the root and their
// broadcast, each rank's local target boundary elements through the array core, the exact
// ledger reduced over the ranks, the dump. Default compiler flags: every geometric decision
// is the array core's. With the switch off nothing here runs; with it on nothing is served.
//

// THE TARGET ENTRIES (P4-R42 (3)): the Dielectric postprocessing entries the identification
// targets (ruling 1738's ConfiguredTargetInterfaces), in increasing index: the entry's
// index, its type (InterfaceDielectric as an integer), its boundary attributes and, where
// it carries a Region, that Region as a Box (the Region's canonical arrays).
struct TargetEntry
{
  int index = -1, type = 0;
  std::vector<int> attributes;
  bool boxed = false;
  Box box;
};
std::vector<TargetEntry> OwnerCellsTargetsOf(const IoData &iodata,
                                             const std::vector<int> &target_interfaces);

// THE ROOT'S INPUT (design note 7.2 (a), NOTES W3): P5's owner list as OwnerRecord rows,
// its flags bits 3-4 per row (the raw causes, P5-R33; bits 5-6, P5's side words, read as
// bit 3 with kRawSide: P5-R42), and the kept chains: x = P5's kept
// nodes, xi = P5's kept arclength split::KeptArclength, the list's unit (a loop's length
// its last value; not SplitChain.q, P2's reading arclength: P5-R40), n_metal of
// kept piece k = P1's n_metal of its sub-edge (P5's n_metal0 rule); R and delta = P5's
// tau_id.
// P4-R43 (1): an open chain's first or last span end within tau_id of its end node's xi
// takes the chain's own number (counted: chain_end_ulp, the largest gap chain_end_gap);
// whole_loop_multi counts the WHOLE_LOOP rows of several spans (P4-R43 (2)).
struct OwnerCellsRootInput
{
  std::vector<OwnerRecord> owners;
  std::vector<std::uint8_t> raw;
  std::vector<KeptChain> chains;
  double R = 0.0, delta = 0.0;
  std::int64_t chain_end_ulp = 0, whole_loop_multi = 0;
  double chain_end_gap = 0.0;
};
OwnerCellsRootInput OwnerCellsRootInputOf(const EdgeClassification &classification,
                                          const std::vector<split::SplitChain> &chains,
                                          const split::OwnerList &list, double R,
                                          double tau_id);

// THE ONE NARROW INPUT TYPE (P4-R41 (1)): what the stage reads from producers not on main,
// filled by hand in a test and by the later package in a run; EMPTY TODAY, and nothing of
// it is guessed. station_domain: a section station's owned domain D = [a, b] x [z0, z1] per
// StationList row (the stored representative's); box_entry[e][row]: 1 when owner row has a
// box entry built for boxed target entry e (the lookup's answer), 0 when it has none.
struct StationDomain
{
  double a = 0.0, b = 0.0, z0 = 0.0, z1 = 0.0;
};
struct StoredOwnerInputs
{
  std::vector<StationDomain> station_domain;
  std::vector<std::vector<std::uint8_t>> box_entry;
};

// THE PIECE RULES OF DEGREE D (NOTES W10): MFEM's triangle rule of order D and its
// Gauss-Legendre rules of RadialPoints(D), ArcPoints(D) and ParabolaPoints(D) points on
// [0, 1]. D = C6's 2 (p - 1) for an electrostatic run, 2 p otherwise (p the solver's
// order).
PieceRules MfemPieceRules(int D);
int DensityDegree(const IoData &iodata);

// A LOCAL TARGET ELEMENT (design note 8.6): a boundary element whose attribute a target
// entry holds; its corners (vertex order), the target entries holding it (positions in the
// entry list) and its form: FLAT (P4-R42 (1): every node of the mesh's Nodes within delta,
// per coordinate, of the affine, for a quadrilateral bilinear, image of its reference node
// through the corners), CURVED (not so), and for a flat quadrilateral whether it is a
// parallelogram (|v0 - v1 + v2 - v3| <= delta per coordinate; else QUAD-BILINEAR); its
// index among the mesh's boundary elements (the wiring's density reads it, W4b).
struct TargetElement
{
  std::vector<Point3> corners;
  std::vector<std::int32_t> entries;
  bool flat = true, bilinear = false;
  int boundary_element = -1;
};
std::vector<TargetElement> LocalTargetElements(const mfem::ParMesh &mesh,
                                               const std::vector<TargetEntry> &entries,
                                               double delta);

// THE LEDGER'S SLOTS AND LABELS (CONTRACT-56's table of causes): slot e holds target entry
// e's faces whole, slot n + e its box's copies inside (a boxed entry; n entries); a label
// is an owner's canonical index, kPartOutside, kPartUncertified, or one of these. THE
// LEDGER CLOSES per entry: the labels' areas of slot e sum to its kLabelFace area to
// round-off.
inline constexpr std::int32_t kLabelRawStationCheck = -4, kLabelRawOpenFace = -5,
                              kLabelCurved = -6, kLabelFace = -7, kLabelRawPartition = -8,
                              kLabelRawKeyTie = -9, kLabelDegenerate = -10,
                              kLabelRawSide = -17;  // -11..-16: the serving's classes

// A BOXED ENTRY'S CROSSING OWNER (6.4, 6.5; P4-R41 (1)): an owner whose copies lie both
// inside and outside the box, and the cause it is counted by: NO-STATION-DOMAIN (T1, no D),
// BOX-ENTRY-UNREAD (T2-T5, no lookup answer), the raw owner's own cause (no box work), or
// with the stored inputs given: STATIONS-CLASSED (T1: its stations' classes counted),
// BOX-ENTRY (a box entry serves its part) or RAW-UNDECLARED (its part A_o,B is raw).
enum class CrossingCause : std::uint8_t
{
  kNoStationDomain = 0,
  kBoxEntryUnread = 1,
  kRawStationCheck = 2,
  kRawOpenFace = 3,
  kStationsClassed = 4,
  kBoxEntry = 5,
  kRawUndeclared = 6,
  kRawPartition = 7,
  kRawKeyTie = 8,
  kRawSide = 9
};
struct CrossingOwner
{
  std::int32_t entry = -1, owner = -1;
  CrossingCause cause = CrossingCause::kNoStationDomain;
  // With D given (STATIONS-CLASSED): the owner's stations ACROSS, ALONG, OBLIQUE, OFF-AXES.
  std::array<std::int64_t, 4> stations{};
};

// THE STAGE'S COUNTS (global; the line and the manifest): target elements, those counted
// CURVED-TARGET-ELEMENT, DEGENERATE-TARGET-ELEMENT (P4-R46) and QUAD-BILINEAR, the
// subdivision's leaves, cut leaves, split
// roots, area-check splits, uncertified leaves and samples, the exact cuts the area net
// refused (P4-R44) and the leaves the site premise refused (P4-R45) with the uncertified
// leaves of each cause, the raw owners by cause, the crossing owners by cause.
struct OwnerCellsCounts
{
  std::int64_t owners = 0, segments = 0, elements = 0, curved = 0, bilinear = 0,
               degenerate = 0;
  std::int64_t leaves = 0, cut_leaves = 0, split_roots = 0, area_check_splits = 0;
  std::int64_t net_splits = 0, premise_splits = 0, uncertified_net = 0,
               uncertified_premise = 0;
  std::int64_t uncertified_leaves = 0, samples = 0, raw_station_check = 0,
               raw_open_face = 0, raw_side = 0;
  std::array<std::int64_t, 10> crossing{};
};

// THE OWNER GEOMETRY ON EVERY RANK (design note 8.1, 8.4 (1)): the root's ONE computation
// (the load check, the canonical keys and order, the owner segments) broadcast whole, bit
// for bit; per canonical index its owner row, tier and flags bits 3-4. A list's stop
// (OWNER-LIST-PARTITION, CANONICAL-KEY-TIE) is the root's and reaches every rank with it.
// root: the root's input (nullptr on the other ranks). Collective.
// raw: P5's flags bits 3-4 and, P4-R43 (3), bit 5 OWNER-LIST-PARTITION (a span on a chain
// failing the load check alone) and bit 6 CANONICAL-KEY-TIE; their counts on the root.
// P5's side words (flags bits 5-6, OFF-PLANE and METAL-SIDE-UNDECIDED; P5-R41, R42): raw
// as a whole, read as bit 3 with bit 7 beside it (kRawSide): booked RAW-SIDE, a word of
// the ledger of its own (kLabelRawSide; MINORS 147), counted apart on the line and in the
// JSON.
inline constexpr std::uint8_t kRawPartition = 32, kRawKeyTie = 64, kRawSide = 128;
struct BroadcastGeometry
{
  NamedStop stop;
  OwnerGeometry g;
  std::vector<std::int32_t> row;
  std::vector<std::uint8_t> tier, raw;
  std::int64_t partition_chains = 0, partition_owners = 0, key_tie_owners = 0;
  double partition_length_nm = 0.0;
  // The root input's P4-R43 (1), (2) counts (CHAIN-END-ULP, its largest gap in nm; the
  // WHOLE_LOOP rows of several spans), for the line and the dump.
  std::int64_t chain_end_ulp = 0, whole_loop_multi = 0;
  double chain_end_gap_nm = 0.0;
  // Empty: g.segments is the whole list, or none kept (segments_cut_for not null: kept).
  // Else (a process's reach, kept so by the serving's cut: CutSurfaceCells) g.segments
  // holds only some segments, in increasing order, and segment_global their numbers in
  // the whole list (what a piece records as its segment), segment_scale the whole list's
  // DeviceSegmentsScale (the device cut's; 1: not cut).
  std::vector<std::int32_t> segment_global;
  double segment_scale = 1.0;
  // The mesh the kept segments were cut for (CutSurfaceCells' pieces_for; null: not cut):
  // DevicePiecesOf stops by name on kept segments asked for another mesh.
  const mfem::ParMesh *segments_cut_for = nullptr;
};
BroadcastGeometry BroadcastOwnerGeometry(MPI_Comm comm, const OwnerCellsRootInput *root,
                                         double nm_per_unit);

// A SAMPLE'S LABEL OF OWNER c (P4-R42 (2)): a raw owner's cause (OPEN-FACE where bit 4 is
// set, else STATION-CHECK, PARTITION, KEY-TIE), else c (a label below 0 unchanged): the
// cut's one rule, and the wiring's device pieces' (W5b).
std::int32_t SampleLabelOf(const BroadcastGeometry &geometry, std::int32_t owner);

// THE STAGE ON EVERY RANK (design note 8.6; 7.3's OwnedSamples and CellIntegrals' areas):
// per local target element (FLAT ones) the certified subdivision and its samples (the
// whole's in slot e of each entry holding it, a boxed entry's copies inside in slot n + e),
// the raw owners' parts relabelled by their cause, a curved element's corner area under
// kLabelCurved, a degenerate one's under kLabelDegenerate (P4-R46), a boxed entry's copies
// inside by their closed-form area under kLabelFace of slot n + e (the box closure); the
// ledger at ONE area scale (MPI MAX) reduced to the root as integers; the
// crossing owners of each boxed entry on the root with their causes. Kept on each rank: its
// samples by element (sample_off), its elements' face frames and root triangles by element
// (frame_off). A defect any rank raises before a collective is told on every rank first
// (res.stop OWNER-CELLS-DEFECT on every rank); a throw on the root after the last one is
// the root's alone (the seam tells it).
// stations: P3b's StationList on the root, read only where stored.station_domain is given.
struct OwnerCellsResult
{
  NamedStop stop;
  CellLedger ledger{0, 0};
  std::vector<CrossingOwner> crossing;
  OwnerCellsCounts counts;
  std::vector<OwnedSample> samples;
  std::vector<std::int64_t> sample_off, frame_off;
  std::vector<FaceFrame> frames;
  std::vector<std::array<Point2, 3>> roots;
};
OwnerCellsResult RunOwnerCells(MPI_Comm comm, const std::vector<TargetEntry> &entries,
                               const std::vector<TargetElement> &elements,
                               const BroadcastGeometry &geometry, const PieceRules &rules,
                               const StoredOwnerInputs &stored, const StationList *stations,
                               const OwnerCellsRootInput *root);

// THE CELLS THE STAGE'S QUERIES READ ON A PROCESS (RunOwnerCells' restricted candidate
// grid): per flat element, the blocks of its corners' box and reach R + max(rK, delta), rK
// the largest centroid radius of its flat triangles.
CellBlocks StageCellBlocks(const std::vector<TargetElement> &elements,
                           const OwnerGeometry &g);

// A ledger's sums over the ranks (8.4 (2)): every rank's accumulators (one scale) gathered
// to the root as their limbs and summed there as integers; the root's result, empty
// elsewhere. Collective; a failure of the root's merge is told on every rank: every rank
// throws its text.
CellLedger ReduceLedger(MPI_Comm comm, const CellLedger &local);

// THE DENSITY AT THE SAMPLES (7.4; the field's integral is P7's wiring, none at the seam):
// per (slot, label) the exact sum of weight x density(the sample's physical point), channel
// 0 of the root's ledger; one scale (MPI MAX) over the ranks. Collective; a density that
// throws or is not finite on any rank is told on every rank: every rank throws its text.
CellLedger SampleEnergies(MPI_Comm comm, const OwnerCellsResult &result,
                          const std::function<double(const Point3 &)> &density);

// THE DUMP (design note 7.3, 8.6; the files P4 adds to the pass's directory): the owner
// table by canonical index (P5's row, tier, flags bits 3-4, the key: length, p_min,
// direction, metal side), the owner segments, per target entry the areas by owner of its
// faces whole (OwnerCells.area, TIE part OwnerCells.tie) and of its box's copies inside
// (OwnerCells.box; 0 unboxed), per slot the ledger's other labels (OwnerCells.face: face,
// outside, uncertified, raw station-check, raw open-face, curved, raw partition, raw key
// tie, degenerate, the owners' sum; a box row's face its copies' area), the TIE
// pairs, the crossing owners with their causes, and the manifest owner-cells.json (the
// rule's stamp, section 9's constants, the counts, the closure per entry). Lengths and
// areas in mesh units (k = the mesh length scale). No seconds and no bytes: stage.json.
inline constexpr std::array<std::string_view, 28> kOwnerCellsDumpFileNames = {
    "OwnerTable.row.npy",        "OwnerTable.tier.npy",     "OwnerTable.raw.npy",
    "OwnerTable.length.npy",     "OwnerTable.p_min.npy",    "OwnerTable.direction.npy",
    "OwnerTable.metal_side.npy", "OwnerSegments.chain.npy", "OwnerSegments.piece.npy",
    "OwnerSegments.owner.npy",   "OwnerSegments.t0.npy",    "OwnerSegments.t1.npy",
    "OwnerSegments.a.npy",       "OwnerSegments.b.npy",     "OwnerCells.entry.npy",
    "OwnerCells.area.npy",       "OwnerCells.tie.npy",      "OwnerCells.box.npy",
    "OwnerCells.face.npy",       "TiePairs.slot.npy",       "TiePairs.owner.npy",
    "TiePairs.other.npy",        "TiePairs.area.npy",       "Crossing.entry.npy",
    "Crossing.owner.npy",        "Crossing.cause.npy",      "Crossing.stations.npy",
    "owner-cells.json"};
std::map<std::string, std::string>
OwnerCellsDumpFiles(const BroadcastGeometry &geometry,
                    const std::vector<TargetEntry> &entries, const OwnerCellsResult &result,
                    double k, int D);

// The stage's one line (the counts by cause; the largest closure per entry relative to
// |F|).
std::string OwnerCellsLine(const BroadcastGeometry &geometry,
                           const std::vector<TargetEntry> &entries,
                           const OwnerCellsResult &result);

// THE STAGE AT THE SEAM (design note 8.6, 11 commit 5; P4-R41, P4-R42): on every rank after
// P5's stage, when the root has no stop pending (go: the root's word, broadcast first): the
// targets, the geometry's broadcast, the local elements, the cells, the reduction; on the
// root its files merged into files (stage.json's key "owner_cells": seconds and the root's
// high-water marks) and its line into lines. A stop raised on any rank is gathered and told
// on every rank before the next collective: the root's returned text (empty: none).
std::string OwnerCellsStage(MPI_Comm comm, const IoData &iodata,
                            const std::vector<int> &target_interfaces,
                            const mfem::ParMesh &mesh, bool go,
                            const OwnerCellsRootInput &root_input,
                            std::map<std::string, std::string> &files, std::string &lines);

}  // namespace palace::identv2::owners

#endif  // PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_MESH_HPP
