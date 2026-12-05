// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_STATION_LIST_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_STATION_LIST_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2items.hpp"
#include "models/identificationv2kept.hpp"
#include "models/identificationv2p3btypes.hpp"
#include "utils/filesystem.hpp"

namespace palace::identv2
{

//
// THE STATIONS OF D, PART ONE: THE PIECES, THE EVENTS, THE SUB-STRETCHES, THE METAL
// INTERVALS WITH THEIR EXACT RATES AND THE CELLS (P3b design note 11.1, 11.2, 11.5; base 13
// sr1_13.py:52-100, the recorder record_stations.py:93-167, 434-445; rulings P3B-R5, R11,
// R27 (erratum E5), R35 (1)). Lengths in mesh units; s is the kept-polyline arclength.
//

// The station rule's inputs (K17, K20, K5): the box's half-width and half-height a (3 R),
// the cover's tolerance t (0.02 R at the operating point) and tau_id.
struct StationParams
{
  double a = 0.0, t = 0.0, tau_id = 0.0;
};

// THE ONE TOLERANCE FUNCTION (P3B-R35 (1)): the tolerance an interval end of a station's
// content is held to: t (a narrow width's, NarrowTolerance of erratum E11, has t as its
// cap).
double StationTolerance(const StationParams &p);

// THE CELL COUNT (note 11.2): n = max(1, ceil(4 v l / tol)) equal cells of a sub-stretch of
// length l and largest rate magnitude v, so that v l / (2 n) <= tol / 8; the ceiling read
// with the recorder's guard (a ratio within 1e-12 above an integer is that integer). A
// count beyond int32 (or NaN) is a named stop, thrown (P3B-R55 (1)).
std::int32_t StationCells(double v, double l, const StationParams &p);

// THE CELLS' BOUNDS (note 11.2, 11.7): b_k = s_ev0 + (s_ev1 - s_ev0) k / n, b_0 = s_ev0 and
// b_n = s_ev1 exactly; adjacent cells share ONE number; a station at each cell's midpoint.
std::vector<double> CellBounds(double s_ev0, double s_ev1, std::int32_t n);

// A STRAIGHT PIECE OF A STRETCH (note 11.1 (i), 11.5; erratum E5): [s0, s1] in kept segment
// seg (kept node seg to seg + 1); kind0 / kind1 kEventStretchEnd or kEventKeptNode, node0 /
// node1 P1's kept-node index of a kEventKeptNode end (a loop's closing node is 0), else -1.
struct StretchPiece
{
  double s0 = 0.0, s1 = 0.0;
  std::int32_t seg = 0, node0 = -1, node1 = -1;
  std::uint8_t kind0 = kEventStretchEnd, kind1 = kEventStretchEnd;
};

// THE PIECES of the stretch [xi0, xi1] of a chain (a home's span or a claim's interval;
// the recorder's _pieces): cut at every kept node strictly inside; a cut within tau_id of
// the one before it is dropped, the stretch's end winning over a node within tau_id of it.
// On a loop xi0 > xi1 wraps through the canonical start and xi0 == xi1 is the whole loop
// from xi0; every s lies in [0, L]: a piece reaching the start ends at L and the next one
// begins at 0 (no stored number is shared there; the node ids are, E5).
std::vector<StretchPiece> StretchPieces(const KeptPolyline &kept, double xi0, double xi1,
                                        double tau_id);

// A piece's frame (note 11.1, 11.5): A its point at s0, u its kept segment's direction,
// n_m THE ONE NORMAL (P1's n_metal of the segment made orthogonal to u and unit, as
// GammaPieces), n_z = u x n_m, L = s1 - s0.
struct PieceFrame
{
  Point3 A, u, n_m, n_z;
  double L = 0.0;
};
PieceFrame PieceFrameOf(const KeptPolyline &kept, const std::vector<Point3> &n_metal,
                        const StretchPiece &piece);

// An event of a piece (note 11.1): its position e along the piece (0 < e < L) and kind.
struct StationEvent
{
  double e = 0.0;
  std::uint8_t kind = kEventStretchEnd;
};

// (ii) and (iii) on the metal edges of either sheet (sr1_13's _metal_events): every edge
// end with |x| <= a (kEventMetalNode), every crossing of x = -a or x = +a (kEventMetalBox);
// e = (P - A) . u, x = (P - A) . n_m. (iv) on DIEL segments (sr1_13's _diel_events): an end
// in the box |x|, |h| <= a, h = (P - A) . n_z (kEventDielEnd), a crossing of one of the
// box's four faces within the other half-width (kEventDielBox). Appended to out.
void MetalEvents(const PieceFrame &f, std::span<const std::array<Point3, 2>> edge, double a,
                 std::vector<StationEvent> &out);
void DielEvents(const PieceFrame &f, std::span<const std::array<Point3, 2>> seg, double a,
                std::vector<StationEvent> &out);

// A SUB-STRETCH's span (note 11.1; the recorder's _subs): its two events along the piece
// (e0 < e1) and in kept arclength (s = s0 + e inside; s0 and s1 exactly at the piece's
// ends).
struct SubStretchSpan
{
  double e0 = 0.0, e1 = 0.0, s_ev0 = 0.0, s_ev1 = 0.0;
  std::uint8_t kind0 = kEventStretchEnd, kind1 = kEventStretchEnd;
};
// The events and the piece's two ends sorted by (e, kind); an event within tau_id of the
// one before it is one with it (the first stays: the lower kind at an exact tie), the end
// stays.
std::vector<SubStretchSpan> PieceSubStretches(const StretchPiece &piece,
                                              std::vector<StationEvent> events,
                                              double tau_id);

// One sheet's metal near a piece (the caller gathers it through KeptIndex / MetalInBox):
// its metal edges (the chains' kept segments on the sheet: base 13's Layout of the kept
// walks) and its metal triangles, each one's conductor (12.4) and law (kLawPec,
// kLawLsSheet).
struct SheetMetal
{
  std::vector<std::array<Point3, 2>> edge;
  std::vector<std::array<Point3, 3>> tri;
  std::vector<std::int32_t> conductor;
  std::vector<std::uint8_t> law;
};

// A METAL INTERVAL of a station's content (12.9's m_ fields) with its ends' SIGNED rates
// d(end) / ds (12.9's rate, in this order: rate_lo, rate_hi).
struct MetalInterval
{
  std::uint8_t sheet = 0, relation = 0, law = 0;
  std::int32_t conductor = kConductorNone;
  double x_lo = 0.0, x_hi = 0.0, rate_lo = 0.0, rate_hi = 0.0;
};

// THE METAL INTERVALS of one sheet on the normal line at e along the piece, x in [-a, a]
// (the recorder's _intervals): cut at every crossing of a metal edge (two within tau_id are
// one, the larger rate magnitude kept); a cut interval is metal when its midpoint lies in a
// metal triangle seen along n_z (that triangle's conductor and law). The own sheet snaps a
// crossing within tau_id of x = 0 to the own edge. An end's rate is the crossed edge's
// exact (d . n_m) / (d . u); 0 at x = -a, x = +a and the own edge. Relation left 0.
std::vector<MetalInterval> SheetIntervals(const SheetMetal &sheet, const PieceFrame &f,
                                          double e, double a, bool own, double tau_id);

// THE NARROW-FEATURE CLAUSE (erratum E11; ruling P3B-R35; TS-R6 and its reference CLAUSE.md
// b2378879eda51739 (a)): eps, the library's one response bound, and c, the measured largest
// relative change of SA or MS per relative change of a gap's or a strip's width.
inline constexpr double kNarrowEps = 0.01, kNarrowGapC = 1.76, kNarrowStripC = 0.53;

// A NARROW WIDTH AT THE OWNED EDGE (CLAUSE.md (b)) on the own sheet's intervals (sheet 0)
// of one reading: [0] the gap g = -(the largest x_hi in (-a, 0)), either relation, its rate
// -rate_hi; [1] the strip w = x_hi of the interval from x_lo = 0 where x_hi < a, its rate
// +rate_hi; present false where its end is not in the box.
struct NarrowWidth
{
  bool present = false;
  double d = 0.0, rate = 0.0;
};
std::array<NarrowWidth, 2> NarrowWidths(std::span<const MetalInterval> metal, double a);

// A NARROW WIDTH'S TOLERANCE min(StationTolerance(p), kNarrowEps d / c), and its CELLS on a
// sub-stretch of length l read at the midpoint (CLAUSE.md (e)): ceil(4 |rate| l /
// tol(d_min)) with the recorder's guard, d_min = d - |rate| l / 2 its smallest on the
// sub-stretch, at least 1; 0 where d_min <= tau_id (the width closes on it: counted by the
// caller, the term absent: wording W-c6-13; a width zero to the stage's rounding, P3B-R55
// (1), erratum E16); a count beyond int32 a named stop, thrown.
double NarrowTolerance(const StationParams &p, double c, double d);
std::int32_t NarrowCells(const NarrowWidth &w, double c, double l, const StationParams &p);

// THE FACING SHEET'S REACH (ruling P3B-R37 (a), erratum E12; base 13 MODEL_CUT_R
// [params.py:16], Problem.facing [problem.py:302-305]): the 3D model's cut radius over R.
inline constexpr double kModelCutR = 3.0 + 2.68 / 1.9;

// A STRETCH'S TWO SHEETS (note 11.1; P3B-R37 (a), E12; wording W-c6-7): own the layer whose
// extent holds z0 within link (the lower index, KeptTriangleLayers' rule), -1 none; facing
// the nearest OTHER layer by the gap from z0 to its extent's nearer end, 0 < gap <=
// kModelCutR R (equal gaps: the lower plane, the reference's (gap, z) order), z_facing that
// end; -1 and NaN when none.
struct StationSheets
{
  std::int32_t own = -1, facing = -1;
  double z_facing = 0.0;
};
StationSheets StationSheetsOf(std::span<const std::array<double, 2>> extent, double z0,
                              double R, double link);

// ONE SHEET'S METAL NEAR A PIECE (note 11.1, 12.5; P3B-R11): ONE QueryMetalInBox over the
// piece's plan box grown by a on one layer: the kept segments it lists (the edges), its
// triangles with their conductors and the law of their attribute (kLawPec where the map
// holds none). layer -1 (no sheet): empty.
SheetMetal SheetMetalNear(const KeptIndex &index, const std::vector<KeptPolyline> &kept,
                          const std::map<int, BoundaryMaterial> &materials,
                          const PieceFrame &f, double a, std::int32_t layer);

// THE IMAGE ENTRIES OF A STATION (12.9's i_ fields; K5): every mirrored segment of an IMAGE
// (ImageSet's seg_owner >= n_items: a continued line's segments are its line's own, not
// images: wording W-c6-6) of parity -1 or +1 that crosses the station's normal plane
// (through x, normal f.u; an end on the plane counts with the side ahead along u, so an end
// two segments share is one entry) inside the box |x|, |h| <= a, x along f.n_m and h along
// f.n_z, in the order of segs (candidate segment indices, increasing: the driver passes
// those whose box meets the piece's box grown by a). Appended to out.
struct ImageEntry
{
  double x = 0.0, h = 0.0;
  std::int8_t parity = 0;
};
void StationImages(const ImageSet &images, std::int32_t n_items,
                   std::span<const std::size_t> segs, const Point3 &x, const PieceFrame &f,
                   double a, std::vector<ImageEntry> &out);

// A DIEL WALL FACE (ruling P3B-R29, erratum E6): a dielectric interface triangle of the
// device not in a sheet plane (a wall or a floor), its corners, its interface (an integer
// key: the traces of one interface merge), its unit normal, the side of its lower
// permittivity along the normal (+1, -1; 0 UNDECIDED: ruling P3B-R36) and whether it lies
// on the outline.
struct WallFace
{
  std::array<Point3, 3> corner;
  Point3 normal;
  std::int64_t interface = 0;
  std::int8_t low_side = 0;
  bool outline = false;
};
// THE PRODUCT'S ONE COMPARISON OF TWO PERMITTIVITIES (ruling P3B-R36 (B); also the sheet
// side's, P6-R82 (1)): on sorted principal values, +1 when e1 is the lower (every value at
// most e0's: equal values give +1, so a caller sorts equal pairs out first), -1 when e0 is
// the lower, 0 when they cross.
inline int LowerSide(const std::array<double, 3> &e0, const std::array<double, 3> &e1)
{
  bool le01 = true, le10 = true;
  for (int k = 0; k < 3; k++)
  {
    le01 = le01 && e0[k] <= e1[k];
    le10 = le10 && e1[k] <= e0[k];
  }
  return le10 ? 1 : (le01 ? -1 : 0);
}

// A WALL TRACE in a station's normal plane (x along n_m, h along n_z from the station's
// point): its ends (x0, h0, x1, h1), h0 < h1 or, at equal h within tau_id, x0 < x1; and its
// faces.
struct WallTrace
{
  std::array<double, 4> seg;
  std::vector<std::int32_t> face;
};

// THE TRACES AT A STATION (the recorder's _traces, _clip, _merge, _bent): each face of ids
// cut by the plane through A + e u normal to u (a corner on the plane counts on its + side:
// a face crossed at a corner gives its two edge crossings), clipped to abs(x), abs(h) <= a
// (Liang-Barsky; a clipped parameter span within tau_id, or a trace of length within tau_id
// max(1, |end|), is a point: none); then the touching collinear traces of one interface
// merged (grouped by (interface, direction angle, line offset) within tau_id, joined where
// their intervals along the line touch within tau_id), in that order. bent: the pairs of
// merged traces of one interface whose ends touch (a bend: written as its straight pieces).
struct WallTraces
{
  std::vector<WallTrace> trace;
  std::int64_t bent = 0;
};
WallTraces WallTracesAt(std::span<const WallFace> faces, std::span<const std::int32_t> ids,
                        const PieceFrame &f, double e, double a, double tau_id);

// The welded node of a gathered corner p (P1's weld: the nodes sorted by position, each
// class at its smallest copy): the node at p, else the nearest within tol (the lower id on
// a tie), else -1. Also P6's preflight's weld of a sheet's face (ruling P6-R96 Q1).
std::int64_t WeldedNodeOf(const std::vector<Point3> &node, const Point3 &p, double tol);

// THE WALL FACES (rulings P3B-R22 (1), R29, R36; errata E2, E6; the recorder's wall_faces;
// wording W-c6-10, W-c6-11): the gathered triangles (P1's pack: corners in their winding,
// the materials of element[0] and element[1]) that are NON-METAL faces of P1's dielectric
// surface between two materials (untagged, or tagged of kind 0), each corner taken to its
// welded node (exact, else the nearest within tau_id), an untagged copy of a gathered
// boundary triangle dropped (P1's rule), a face of a metal triangle none; then of DIFFERENT
// permittivity (principal values, sorted, from permittivity(material)), ON NO LAYER
// (LayerOfZRange) and within a of a layer's extent in z. One face a welded triple, in their
// order: its corners in the triple's order and their unit normal; interface = the
// unordered pair of its permittivity classes; low_side the lower permittivity's side along
// the normal (the winding's normal points out of element[0], a tagged copy's too: P1's
// pack, ruling P3B-R45; +1 when material 1 is lower), 0 for a crossing pair or copies that
// disagree; outline: ON THE OUTLINE when every corner lies within tau (the note's K4, 1e-3
// R; ruling P3B-R38 (4)) of the faces' plan extent in x or in y (the recorder's rule at
// base 13's OUTLINE_UM = 1 um reads the same faces on both chips: 1,681 | 2,173, none
// between, a named difference of count 0). Counted: equal
// permittivity (no wall, R29 (3)), zero area (no normal), the two causes of side 0 and
// the copies with a corner of no welded node.
struct WallFaceSet
{
  std::vector<WallFace> face;
  std::int64_t equal = 0, zero_area = 0, crossing = 0, copies_differ = 0, unmatched = 0;
};
WallFaceSet BuildWallFaces(const BoundaryTriangles &gathered,
                           const EdgeClassification &classification,
                           std::span<const std::array<double, 2>> extent, double a,
                           double tau_id, double link, double tau,
                           const std::function<std::array<double, 3>(int)> &permittivity);

// A face's side along n_m counts only where |normal . n_m| > kWallSideCos (the
// recorder's wall_read: a face within 0.06 degree of perpendicular to n_m reads 0; basis
// NONE: the recorder's number, into the note's constants table, ruling P3B-R38 (4)).
inline constexpr double kWallSideCos = 1e-3;

// THE WALLS OF A SUB-STRETCH [e0, e1] of a piece (the recorder's wall_read; P3B-R29, R30,
// errata E2, E7): the traces at its midpoint (WallTracesAt) with, per trace, its side
// (every face's low_side x sign(normal . n_m); 0 where a face reads 0 or two disagree), its
// flags (kStationWallInside: a face off the outline, kStationWallOutline: one on it) and
// its four ends' signed rates d / de from the traces at e_mid -/+ l / 4 (each the plane's
// trace nearest by the sum of the ends' |differences|, the first on a tie). curved: the
// three planes' trace counts differ or an end is not the mean of its two matches within
// tau_id max(1, |end|); then every rate 0. bent: WallTracesAt's at the midpoint.
struct WallReading
{
  std::vector<std::array<double, 4>> seg, rate;
  std::vector<std::int8_t> side;
  std::vector<std::uint8_t> flags;
  bool curved = false;
  std::int64_t bent = 0;
};
WallReading ReadWalls(std::span<const WallFace> faces, std::span<const std::int32_t> ids,
                      const PieceFrame &f, double e0, double e1, double a, double tau_id);

// THE BOX-LINE EVENTS of the walls (erratum E6; the recorder's _box_lines): where a face
// meets one of the box's four corner lines (x = -/+a, h = -/+a along the piece), 0 < e <
// L, kEventDielBox; a face seen edge-on in the normal plane (|det| <= 1e-14 max(1, |e1|^2
// |e2|^2)) gives none. Appended to out.
void WallBoxLineEvents(std::span<const WallFace> faces, std::span<const std::int32_t> ids,
                       const PieceFrame &f, double L, double a,
                       std::vector<StationEvent> &out);

// A SUB-STRETCH READ ONCE at its midpoint (the recorder's stretch_subs): its span, its
// metal (the own sheet's intervals, sheet 0, then the facing sheet's, sheet 1; relation
// SAME where the conductor is the own interval's at x = 0, OTHER else), its walls
// (ReadWalls), the largest rate magnitude v (the metal's and the walls') and the cell
// count: max(StationCells, each narrow width's NarrowCells on a section stretch:
// AddNarrowCells), narrow_closing the narrow widths that close on it (no term);
// own_conductor kConductorNone where no own interval starts at x = 0 (counted by the
// caller).
struct SubStretchReading
{
  SubStretchSpan span;
  std::vector<MetalInterval> metal;
  WallReading wall;
  std::int32_t own_conductor = kConductorNone, n_cells = 1, narrow_closing = 0;
  double v = 0.0;
};
// The events: the sheets' metal edges, the DIEL segments diel, the edges of the wall faces
// ids (each once, its ends in lexicographic order) and their box lines (the recorder's
// stretch_subs: sr1_13's DIEL edges, _face_edges, _box_lines).
std::vector<SubStretchReading> ReadPiece(const StretchPiece &piece, const PieceFrame &f,
                                         const SheetMetal &own, const SheetMetal *facing,
                                         std::span<const std::array<Point3, 2>> diel,
                                         std::span<const WallFace> faces,
                                         std::span<const std::int32_t> ids,
                                         const StationParams &p);

// THE NARROW TERM OF A SUB-STRETCH OF A SECTION CLAIM (errata E11, E11b: claim kind 0 only;
// a 3D claim's sub-stretches keep the t-rule; ruling P3B-R39): n_cells = max(n_cells, each
// narrow width's NarrowCells of r.metal), a closing width counted in narrow_closing.
void AddNarrowCells(SubStretchReading &r, const StationParams &p);

// THE LISTS' SOURCES (note 11.7-11.10, 12.9): the chains' kept polylines and metal normals
// (KeptMetalNormals); a piece's metal on a layer (SheetMetalNear at the seam; a test hands
// its own); P3-R1's layer extents with link; the images of K5 with ItemSet's item count
// (none when null); kR, P2's reading at a station's (chain, kept s) where P2 reads SECTION,
// else NaN (P3B-R37 (b), erratum E12; every kR NaN when not given; called at the join); the
// device's wall faces (BuildWallFaces) with the ids of those near a piece (a superset of
// the faces within sqrt(2) a of it: the recorder's query) and P1's DIEL edges near it
// (wording W-c6-12: the seam's structure behind both at commit 7; none when not given).
struct StationSources
{
  const std::vector<KeptPolyline> *kept = nullptr;
  const std::vector<std::vector<Point3>> *n_metal = nullptr;
  std::function<SheetMetal(const PieceFrame &, std::int32_t)> sheet_metal;
  std::span<const std::array<double, 2>> extent;
  double link = 0.0, R = 0.0;
  const ImageSet *images = nullptr;
  std::int32_t n_items = 0;
  std::function<double(std::int32_t, double)> kR;
  std::span<const WallFace> walls;
  std::function<std::vector<std::int32_t>(const PieceFrame &)> walls_near;
  std::function<std::vector<std::array<Point3, 2>>(const PieceFrame &)> diel_near;
};

// THE STATION LISTS (note 11, 12.9): claim_kind 0 every span of every home in id
// order, then claim_kind 1 every NON-section claim in id order (its [t0_k, t1_k] made a
// stretch as BuildSectionHomes makes a span); each stretch's StretchPieces read by
// ReadPiece on its two sheets (StationSheetsOf at z0, the chain's first kept node) with
// the walls and DIEL edges near the piece; one
// SubStretches row a sub-stretch and one StationList row a cell, at the cell's midpoint s:
// x = A + (s - s0) u, the piece's frame, kR and kap = kR / R, the metal and the wall
// segments moved by rate (s - s_mid) from the reading at s_mid (rates: the metal's, then
// the walls'), h_facing = (z_facing - z0) n_z.z, the images, flags the walls' bits 0-1
// (wall = their OR), bit 5 on a WALL-CURVED sub-stretch (E7) and the claim's (ClaimSet's
// bits shifted to bits 2-4), claim the ClaimSet id holding s (t0_k <= s < t1_k, the
// stretch's last claim closed; on a loop s or s - L). Counted: the sub-stretches with no
// own interval at x = 0, the stations no claim of the stretch holds (claim -1) and the
// narrow widths that close on their sub-stretch (erratum E11: no term, W-c6-13).
struct StationLists
{
  StationList stations;
  SubStretches subs;
  std::int64_t no_own_interval = 0, no_claim = 0, narrow_closing = 0;
};
StationLists BuildStationLists(const SectionHomes &homes, const ClaimSet &claims,
                               const StationSources &src, const StationParams &p);

// THE CHECK OF A COMPLETE STATION RECORD (note 11.9; P10AE-R26: refused by name, never
// repaired): the rules of the recorder's check_stations.py on the lists in memory, and what
// the C++ sees beside them: x on the chain's kept polyline at s, flags bits 2-4 the claim's
// ClaimSet.flags exactly, a 3D stretch's stations held by its claim, i_parity -1 / +1 with
// i_x, i_h in the box, kap and kR NaN together. The sizes and the CSR offsets first (a
// broken one stops the rest). Two named differences from the recorder's: kap / kR NaN is
// exempt from 'every value finite' and counted by claim kind with the cells' length
// (erratum E12); a loop's canonical start (a cell ending at L, the next starting at 0, both
// sides kept node 0) is a shared end. One finding a broken rule: its list and field, its
// words, the first row and the count of rows; none = a complete record.
// The check's ONE round-off slack (relative; the code review's MINOR-2, erratum E13): a
// station's half weight against t / 8 and a narrow width's half-cell move against its
// eighth both pass up to 1 + kCheckSlack. Basis NONE (the recorder's narrow-rule number).
inline constexpr double kCheckSlack = 1e-9;
struct StationCheck
{
  std::vector<std::string> findings;
  std::array<std::int64_t, 2> kap_nan{0, 0};       // by claim kind (kClaimKindT1, 3D)
  std::array<double, 2> kap_nan_length{0.0, 0.0};  // their summed s_hi - s_lo
  // The ClaimSet ids of the stations the findings name (a sub-stretch's: its stations'),
  // sorted, once each (P3B-R55 (2)): the stage flags them STATION-CHECK.
  std::vector<std::int32_t> claims;
  // A finding that names no row (a list's sizes, a CSR's offsets, the n_cells sum) or
  // names rows that hold no claim (a station's claim below 0 or not an id, a sub-stretch
  // row with no station in range): the stage flags EVERY claim STATION-CHECK (MINORS-OWED
  // 81).
  bool rowless_finding = false;
};
StationCheck CheckStationLists(const StationLists &lists, const ClaimSet &claims,
                               const std::vector<KeptPolyline> &kept,
                               const StationParams &p, std::int32_t n_conductors);

// THE FILE'S HEADER FACTS (note 11.8): R (mesh units), t_R and a_R; the mesh's sha256 and
// the identification's dump digest; the conductor count of LIST DeviceConductors (12.4);
// length_scale: mesh units per unit of the lists (the classification's; W-78-9), by which
// every length field is written (1 / length_scale for kap); unit_m: one mesh unit in metres
// (the run's units; P3B-R44 (3)).
struct StationFileFacts
{
  double R = 0.0, t_R = 0.0, a_R = 0.0;
  std::string mesh_sha256, identification_digest;
  std::int32_t n_conductors = 0;
  double length_scale = 1.0, unit_m = 1.0e-6;
  std::vector<std::string> check_findings;  // the station check's texts (P3B-R55 (2))
};

// THE STATION FILES (note 11.8; the recorder's write [record_stations.py:545-588]): one
// .npy a field, '<list>.<field>.npy' (the two lists share four field names: W-c0-5), in the
// lists' field order, NumPy's own format, little-endian, C order; and header.json: schema
// 'p3b-stations-1', R, t_R, a_R, delta = t / 8 and delta_R, the units, the mesh's sha256,
// the identification's digest, n_stations, n_sub, n_conductors, check_findings (the station
// check's texts; [] a complete record) and per array its list,
// name, file, dtype, shape and the sha256 of its bytes. As (file name, bytes) for
// WriteStationFiles, which writes each through the checked writer (root only).
std::map<std::string, std::string> StationFiles(const StationLists &lists,
                                                const StationFileFacts &facts);
void WriteStationFiles(const fs::path &dir,
                       const std::map<std::string, std::string> &files);

// THE LISTS THE CHIP GATES READ (note 15.4, 15.5; commit 7's dump): every field of LIST
// ClaimSet, SectionHomes, DeviceConductors and KeptDevice as '<list>.<field>.npy' in the
// station files' form, the lengths times k (mesh units, W-78-9); n_conductors is the
// station header's. As (file name, bytes) for the pass's directory.
std::map<std::string, std::string> DeviceListFiles(const ClaimSet &claims,
                                                   const SectionHomes &homes,
                                                   const DeviceConductors &conductors,
                                                   const KeptDevice &device, double k);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_STATION_LIST_HPP
