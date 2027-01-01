// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_ITEMS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_ITEMS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2conductors.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2p3btypes.hpp"
#include "models/identificationv2statement.hpp"

namespace palace::identv2
{

// THE ONE VECTOR ALGEBRA of P3b's units (items, claims, sections, stations; the code
// review's MINOR-8): a - b, a . b and a x b, each product rounded as written (the units
// compile with -ffp-contract=off, palace/CMakeLists.txt).
inline Point3 Minus(const Point3 &a, const Point3 &b)
{
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline double Dot(const Point3 &a, const Point3 &b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline Point3 Cross(const Point3 &a, const Point3 &b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

//
// THE ITEMS OF K1 (P3b design note 8.1, 12.7; base 13 identv2/items.py:142-196; rulings
// P3B-R7, R32, R33): the runs of every chain's curve from P2's reading, then the EDGE
// ITEMS (LINE, BENT, END, C, F, W, DIEL) and the FACE ITEMS (TRUNC, MFACE, DFACE) of LIST
// ItemSet. An item's id is its rank in
// (kind, the item's own key: LINE / BENT the chain and the run in path order, END its
// welded node, C / F / W / DIEL their smallest welded node, a patch its smallest sorted
// welded triple). AN ID IS A NAME: the welded
// order is positional, so an id moves under a rigid motion of the mesh; no later stage
// breaks a tie by an item id (P3B-R32 (2), W-c2-5).
//

// A chain's kept polyline (P1's ChainSet: the welded positions of its kept nodes in walk
// order, a loop without its first node repeated) and THE KEPT-POLYLINE ARCLENGTH, the
// seam's unit: s[k] the arclength of kept node k from the canonical start, then a loop's
// whole length (s has one value more than x on a loop); length[k] the kept segment k's
// length, s[k + 1] = s[k] + length[k], so that s[k] + 1 x length[k] is s[k + 1] bit for
// bit.
struct KeptPolyline
{
  bool loop = false;
  std::vector<Point3> x;
  std::vector<double> s, length;
};
KeptPolyline KeptPolylineOf(const EdgeClassification &classification,
                            const EdgeChain &chain);

// One run of a chain's curve (base 13's CurveShape.runs [curve.py:613-680]) in path order:
// kind kItemLine (a section stretch) or kItemBent (a member's owned extent: a TURN member
// or a WINDOW), cluster its member's index in the reading's clusters (-1 a LINE, -2 a loop
// read whole as one window: S-LOOP / S-ALL), [a, b] in KEPT-POLYLINE ARCLENGTH (the run's
// reading ends converted once, W-c2-8); a run across a loop's start has a < 0.
struct ChainRun
{
  std::uint8_t kind = kItemLine;
  std::int32_t cluster = -1;
  double a = 0.0, b = 0.0;
};
// The runs from P2's reading of the chain (result.reading: clusters, loop_window, atoms.T)
// and its kept polyline; tol (reading units: tau_id times the statement's scale) makes two
// extents adjacent as base 13's tau_id does (no sliver run between them).
std::vector<ChainRun> ChainRuns(const StatementChainResult &result,
                                const KeptPolyline &kept, double tol);

// THE EDGE ITEMS (note 8.1; base 13 build_items): per chain a LINE or BENT item per run
// (its kept segments clipped to [a, b]), an END per open chain end (a point at its first or
// last kept node); a C, F or W item per component of the sub-edges of that class joined
// through shared nodes, LESS every sub-edge that an exterior face bounds (W-c2-4: the
// exterior makes no metal item); a DIEL item per component of P1's DIEL edges. Beside
// ItemSet: per item its chain and its run or end (-1 for the others), per segment a LINE /
// BENT part's kept arclength ends (NaN for the others: K2's input), and the sub-edges left
// out, counted: those an exterior face bounds and those still UNDECIDED (no item; 0 after
// P2's fold decision).
struct ItemBuild
{
  ItemSet items;
  std::vector<std::int32_t> item_chain, item_index;
  std::vector<double> seg_u0, seg_u1;
  std::int64_t exterior_subedges = 0, undecided_subedges = 0;
  // The TRUNC patches off the box: their normal's sign is the canonical one (E9).
  std::int64_t side_unread = 0;
};
ItemBuild BuildEdgeItems(const EdgeClassification &classification, const ChainSet &chains,
                         std::span<const std::vector<ChainRun>> runs,
                         const DeviceMetal &metal);

// THE FACE ITEMS (note 8.1, 12.7; base 13 build_items' TRUNC patches [items.py:179-187] and
// add_face_items [l.300-330]; rulings P3B-R7, R32 (1), errata E9; W-c2-6, W-c2-7),
// appended after the edge items (their kinds rank after them): TRUNC, the planar patches of
// the OUTER FACES (device.outer_class not NONE: kept triangles joined across a shared
// sub-edge when both have one class and each one's far node lies within tau of the other's
// plane), one item a patch with its class; MFACE, the patches of the CHAIN METAL; DFACE, of
// P1's dielectric-flood surface less its metal (interface triangles and untagged faces),
// each patch an item when one of its triangles lies within r_o of a kept segment of a chain
// and is not coplanar within tau with that segment's sheet (the exact relation, W-c2-6).
// A PATCH'S PLANE: its area centroid and its area-weighted unit normal (each triangle's
// normal turned to agree with the patch's largest triangle's, a tie by the smaller welded
// triple); its SIGN on a box plane (K26: every vertex within 1e-9 max(1, extent) of it) the
// box's outward axis, else the canonical one (the largest-magnitude component positive, a
// tie by the lower axis), a TRUNC patch off the box flagged SIDE_UNREAD and counted. Within
// a kind, ranks by the patch's smallest sorted welded triple. box = (x-, x+, y-, y+, z-,
// z+). tester: the near flags of the MFACE and DFACE members (NearQuery; null, or nothing
// returned: read here as before).
struct NearQuery;
using NearTester =
    std::function<std::optional<std::vector<std::uint8_t>>(const NearQuery &)>;
void AddFaceItems(ItemBuild &build, const EdgeClassification &classification,
                  const ChainSet &chains, const DeviceMetal &metal,
                  const KeptDevice &device, const std::array<double, 6> &box, double tau,
                  double r_o, const NearTester *tester = nullptr);

// THE FACING PLANES OF K1 (a) (note 9.6; base 13 facing_faces [items.py:334-357]): the
// triangles of the MFACE set (the chain metal) and of the DFACE set (as AddFaceItems'),
// each kept when a Gamma piece within a_drive of it (exact) sees its three heights over
// the piece's sheet span at most tau and the least |height| above tau (parallel, not
// coplanar); kind kItemMFace / kItemDFace. Not items: the facing keys of the section
// content read them.
struct FacingTriangles
{
  std::vector<std::array<Point3, 3>> tri;
  std::vector<std::uint8_t> kind;
};
// A GAMMA PIECE (base 13's gamma_pieces [items.py:31-48]): a kept segment of a chain, its
// chain, its segment k from kept node 0 and its start's kept arclength t0 = s[k]; its ends
// p, q, length L, unit direction u (0 on a zero length) and sheet normal nz = u x nm, nm
// the metal normal of the raw piece at the segment's first kept node made orthogonal to u
// (0 when it has no part across u). GammaPieces lists every chain's pieces, the chains in
// ChainSet's order, a chain's from kept node 0: a piece's index is its rank there.
struct GammaPiece
{
  std::int32_t chain = 0, k = 0;
  double t0 = 0.0, L = 0.0;
  Point3 p, q, u, nz;
};
std::vector<GammaPiece> GammaPieces(const EdgeClassification &classification,
                                    const ChainSet &chains);
FacingTriangles FacingFaces(const EdgeClassification &classification,
                            const DeviceMetal &metal, const std::vector<GammaPiece> &pieces,
                            double tau, double a_drive, const NearTester *tester = nullptr);

// THE NEAR TESTS OF THE MEMBER TRIANGLES (AddFaceItems' MFACE and DFACE; FacingFaces): a
// member triangle t is near when a piece of a leaf of the pieces' tree whose box meets t's
// box widened by r (NearBox) holds the test's predicate with t and lies within r of t.
// The tree (S1's rule, as KdTree's and KeptIndex's: a cell of more than 8 pieces splits at
// the median of their midpoints on the widest axis of the midpoints' box, ties by the lower
// axis and then by piece index), each cell the union box of its pieces; cell 0 the root,
// children 0 for a leaf.
struct PieceTree
{
  struct Cell
  {
    Point3 lo, hi;
    std::size_t begin = 0, end = 0, left = 0, right = 0;
  };
  std::vector<Cell> cell;
  std::vector<std::size_t> id;
};
// The predicates: NON-COPLANAR (AddFaceItems, r = r_o: some vertex of t farther than tau
// from the piece's sheet plane) and PARALLEL (FacingFaces, r = a_drive: t's three heights
// over the sheet span at most tau and the least |height| above tau).
enum class NearKind : std::int32_t
{
  kNonCoplanar = 0,
  kParallel = 1
};
bool NonCoplanarSheet(const std::array<Point3, 3> &t, const GammaPiece &g, double tau);
bool ParallelSheet(const std::array<Point3, 3> &t, const GammaPiece &g, double tau);
// t's box widened by r: {min - r, max + r} on each axis.
std::array<Point3, 2> NearBox(const std::array<Point3, 3> &t, double r);
// The leaves of the tree whose box meets the closed box [lo, hi], in the tree's order.
std::vector<std::size_t> LeavesMeeting(const PieceTree &tree, const Point3 &lo,
                                       const Point3 &hi);
// t's test over given leaves (each its box and its pieces [begin, end) of `pieces`, as the
// tree holds them): true when a leaf whose box meets NearBox(t, r) has a piece that holds
// the predicate and lies within r of t. Over the leaves that meet a box holding NearBox(t,
// r) it is the tree's own answer: a leaf the tree reaches is one whose box meets (a cell's
// box holds its children's), and the same tests decide each of its pieces.
struct NearLeaf
{
  Point3 lo, hi;
  std::size_t begin = 0, end = 0;
};
bool NearAmongLeaves(const std::array<Point3, 3> &t, NearKind kind, double tau, double r,
                     std::span<const NearLeaf> leaves, std::span<const GammaPiece> pieces);
// t's test in a tree of pieces (AnyPieceNear with the test's predicate): true when a piece
// of a leaf the tree reaches for t (every cell on its way meeting NearBox(t, r)) holds the
// predicate and lies within r of t. On a part of a tree that keeps every cell meeting a box
// that holds NearBox(t, r), with its box and its children (a child that does not meet that
// box may stand as a leaf without pieces), it is the whole tree's answer: the same cells
// are reached in the same order and the same tests decide each of their pieces.
bool NearInTree(const std::array<Point3, 3> &t, NearKind kind, double tau, double r,
                const PieceTree &tree, const std::vector<GammaPiece> &pieces);
// What a NearTester is given: a list's triangles (node, tri), its members (member >= 0),
// the pieces, their tree, the test; it returns one flag a triangle (1: a near member).
struct NearQuery
{
  const std::vector<Point3> *node = nullptr;
  const std::vector<std::array<std::int64_t, 3>> *tri = nullptr;
  const std::vector<int> *member = nullptr;
  const std::vector<GammaPiece> *pieces = nullptr;
  const PieceTree *tree = nullptr;
  NearKind kind = NearKind::kNonCoplanar;
  double tau = 0.0, r = 0.0;
};

// The exact squared distances of the section test's proximity reads (note 9.4-9.6; base
// 13's spatial.segment_pairs and tri_candidates, exact): segment [p, q] to segment [a, b]
// (the clamped closed form of Ericson 5.1.9) and to the triangle t.
double SegmentSegmentDistance2(const Point3 &p, const Point3 &q, const Point3 &a,
                               const Point3 &b);
double SegmentTriangleDistance2(const Point3 &p, const Point3 &q,
                                const std::array<Point3, 3> &t);

// {s in [0, L] : dist(p + s u, [A, B]) < r} IN CLOSED FORM (base 13's capsule_interval
// [intervals.py:10-55]: the two end spheres and the cylinder within its slab, the line
// parallel to the axis when the squared sine of their angle is at most 1e-30; a point when
// A == B), clipped to [0, L]: {lo, hi}, empty when hi <= lo.
std::array<double, 2> CapsuleInterval(const Point3 &p, const Point3 &u, double L,
                                      const Point3 &A, const Point3 &B, double r);
// {s in [0, L] : dist(p + s u, t) < r} IN CLOSED FORM (note 8.2): the hull of its three
// edges' capsule intervals and the interval of the prism of half-height r over t (the foot
// in t, |h| < r; none on a t degenerate to round-off: its normal zero, or t1 or t2 farther
// than tau_id from the plane its normal gives, W-c3-2), clipped to [0, L]: one interval,
// the distance to a convex set being convex along a line (base 13 brackets it by 80 + 80
// steps [intervals.py:78-111]: equal to round-off).
std::array<double, 2> TriangleInterval(const Point3 &p, const Point3 &u, double L,
                                       const std::array<Point3, 3> &t, double r,
                                       double tau_id);
// THE CONTEXT INTERVALS OF K3 (note 8.2; base 13 segment_part_intervals,
// triangle_part_intervals [intervals.py:114-162]): for every Gamma piece and every item
// part within its item's reach (D for an edge item and a TRUNC patch, r_o for an MFACE /
// DFACE patch: K2, K3; W-c3-1), the interval of the piece's own arclength (0 at p) where
// the part is nearer than the reach, kept when hi > lo; a list per part kind (segment: an
// index of ItemSet.seg_*, triangle: of ItemSet.tri), in (piece, part) order. NOT ITEMS,
// left out and counted where their interval is not empty: a DIEL segment whose ends lie
// within tau of each other across the piece (a RIM, K1 (b): band content), and an MFACE /
// DFACE triangle within tau of the piece's sheet plane (coplanar) or whose heights over it
// span at most tau (parallel, a facing plane; K1 (a)).
struct PartIntervals
{
  std::vector<std::int64_t> piece, part;
  std::vector<double> lo, hi;
};
struct ContextIntervals
{
  PartIntervals segment, triangle;
  std::int64_t rims = 0, face_coplanar = 0, face_parallel = 0;
};
ContextIntervals BuildContextIntervals(const std::vector<GammaPiece> &pieces,
                                       const ItemSet &items, double tau_id, double tau,
                                       double D, double r_o);

// THE PLANE GROUPS OF K5 (note 8.3; base 13 plane_groups [images.py:131-163]): per item
// its group (-1 for an item that is not a TRUNC patch): TRUNC patches of ONE outer class
// with every vertex of each within tau of the other's plane are one plane, the groups the
// connected components of that relation (frame-free); group ids rank by the smallest item
// of each group (labels only).
std::vector<std::int32_t> TruncPlaneGroups(const ItemSet &items, double tau);
// THE RIGHT-ANGLE ENDS OF K18 (note 7.2 (a); base 13 perpendicular_ends [l.110-129], on
// EVERY class): the (TRUNC item, END item) pairs where the END lies within tau of the
// patch's plane and its chain's last kept segment meets the plane at a right angle within
// tau over D (|u x n| D <= tau); keyed by the END itself, not its chain (W-c3-3); sorted.
std::vector<std::array<std::int32_t, 2>>
RightAngleEnds(const ItemBuild &build, const EdgeClassification &classification,
               const ChainSet &chains, double tau, double D);
// THE IMAGES OF K5 (note 7.1, 7.2, 8.3; base 13 add_images [images.py:20-104]; P3B-R12 =
// decision 2494), beside ItemSet: every TRUNC patch's plane mirrors the pieces its
// triangles reach; an item part within D of a mirrored piece (by its closed-form interval)
// makes the IMAGE of its item in that plane, unless it lies on the plane (both ends within
// tau), or it is the piece's own chain collinear with the piece (an end within tau of the
// piece's line, parallel within tau over D), or it is the LINE item holding a right-angle
// END on that patch: then the interval is the LINE's own (a CONTINUED line). An image's id
// is ItemSet's item count plus its index; its parity -1 (ODD) at a CONDUCTOR plane, +1
// (EVEN) at an OPEN one, 0 at an OTHER one (never imaged: kept only to find what would hold
// an image, 7.2 (b)). Its parts and a continued line's are the mirrored segments of the
// item (seg_owner: the image's id, or the line's item id; seg_plane: the TRUNC patch whose
// plane mirrors it); intervals: (piece, part) rows in that order, a part an index of seg_*.
struct ImageSet
{
  std::vector<std::int32_t> of_item, plane_item, group;
  std::vector<std::int8_t> parity;
  std::vector<Point3> seg_a, seg_b;
  std::vector<std::int32_t> seg_owner, seg_plane;
  PartIntervals intervals;
};
ImageSet BuildImages(const std::vector<GammaPiece> &pieces, const ItemBuild &build,
                     const ContextIntervals &intervals, std::span<const std::int32_t> group,
                     std::span<const std::array<std::int32_t, 2>> right_angle_ends,
                     double tau, double D);
// K5'S FILTER OF ONE SUB-INTERVAL'S CONTEXT (note 7.2, 8.3; base 13 image_filter
// [images.py:165-216], 7.2 (b) as commit 0's recorder applies it [record_sections.py:79]):
// ids sorted (the items, then the images). When the TRUNC patches present form ONE plane
// group, that group's patches, the C / F / W items on its plane (every segment end within
// tau of one member's plane, W-c3-4), the right-angle ENDs on a member and the images of
// every other group are left out; at a group of class OTHER its images kept are then
// replaced by its patches present (reason CUT). Otherwise every image is left out.
// trunc_cond: the kept ids hold a TRUNC patch of class OTHER (C19, 7.4). BuildImageFilter
// precomputes, per item its group, per group its class, the (C / F / W item, group) pairs
// on the plane and the (END item, group) pairs at a right angle, each sorted.
struct ImageFilter
{
  std::int32_t n_items = 0;
  std::vector<std::int32_t> group, image_group;
  std::vector<std::uint8_t> group_class;
  std::vector<std::array<std::int32_t, 2>> on_plane, end_right_angle;
};
struct FilteredContext
{
  std::vector<std::int32_t> ids;
  bool trunc_cond = false;
};
ImageFilter BuildImageFilter(const ItemBuild &build, const ImageSet &images,
                             std::span<const std::int32_t> group,
                             std::span<const std::array<std::int32_t, 2>> right_angle_ends,
                             double tau);
FilteredContext FilterImages(const ImageFilter &filter, std::span<const std::int32_t> ids);

// THE CENSUS OF THE OUTER FACES (note 7.3, 7.4): per box plane (x-, x+, y-, y+, z-, z+) and
// off the box, the outer faces (the TRUNC patches' triangles) per class (index kOuterNone
// .. kOuterOther; a patch off the box is the one flagged SIDE_UNREAD, else its plane is the
// box plane of its outward axis), and L: the length of the chain-metal edge (the pieces)
// within D of a face of class OTHER, the union per piece of its intervals with those faces'
// triangles (mesh units).
struct OuterFaceCensus
{
  std::array<std::array<std::int64_t, 4>, 6> box{};
  std::array<std::int64_t, 4> off_box{};
  double other_length = 0.0;
};
OuterFaceCensus CountOuterFaces(const ItemSet &items, const ContextIntervals &intervals);
// THE ONE PRINTED LINE OF 7.3 (at load, under the switch, once a run, rank 0; W-c3-5):
// 'identification v2: outer faces x- <class> ... z+ <class>; off the box <n> outer faces
// (<class>: <n>, ...); edge within D of a face of class OTHER <L> um, of which TRUNC-COND
// <L'> um in <m> claims (served raw)': a plane of one class prints the class, of several
// each with its face count, of none 'none'; lengths in um (um_per_unit: the mesh unit's um)
// with three decimals; L' and m the TRUNC-COND claims' (the sweep's).
std::string OuterFaceLine(const OuterFaceCensus &census, double um_per_unit,
                          double trunc_cond_length, std::int64_t trunc_cond_claims);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_ITEMS_HPP
