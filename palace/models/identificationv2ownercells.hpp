// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2geometry.hpp"

namespace palace::identv2::owners
{

//
// THE ARRAY CORE OF PACKAGE P4 (identification v2: the owner of a point and the integration
// over owner cells; design note version 7, rulings P4-R1..R32). Plain binary64 arrays in
// and out: no mesh, no MPI, no file. Compiled with contraction off (palace/CMakeLists.txt),
// as P1's and P7's array units. Nothing here runs with the switch off.
//

// An owner's tier (LIST OwnerList.tier 1..5, P5's note version 5; P4-R19). An owner's kind
// is its tier (design note 15 (ee)).
enum class Tier : std::uint8_t
{
  kSectionHome = 1,
  kCornerMember = 2,
  kWindow = 3,
  kContent = 4,
  kRawTruncCond = 5
};

// OwnerList.flags bit 2, WHOLE_LOOP (P5's erratum E1; P4-R28 (2); design note 15 (oo)): the
// owner's one span is its whole closed chain; its ends are the canonical start by
// convention and no meaning is taken from their equality.
inline constexpr std::uint8_t kOwnerFlagWholeLoop = 1u << 2;

// A span on one kept chain, its ends in P1's kept-polyline arclength from the chain's
// canonical start (the seam's unit, mesh units); on a loop it may wrap (t0 > t1). whole:
// the span is its whole loop (P4-R43 (2): in a row carrying WHOLE_LOOP, a span with equal
// ends; the flag is the ROW's fact in P5's list, set when any span of the row is a whole
// loop).
struct Span
{
  std::int32_t chain = -1;
  double t0 = 0.0, t1 = 0.0;
  bool whole = false;
};

// One owner as P4 reads it from LIST OwnerList (design note 7.2 (a)).
struct OwnerRecord
{
  Tier tier = Tier::kSectionHome;
  std::vector<Span> spans;
  bool whole_loop = false;
  std::int64_t owner_id = -1;
  std::vector<std::int32_t> prov;
};

// The columns of LIST OwnerList that P4 reads (tier, owner_id, span_off, span_chain,
// span_xi0, span_xi1, prov_off, prov, flags' bit WHOLE_LOOP); the other fields are P6's.
struct OwnerListColumns
{
  std::span<const std::uint8_t> tier, flags;
  std::span<const std::int64_t> owner_id, span_off, prov_off;
  std::span<const std::int32_t> span_chain, prov;
  std::span<const double> span_xi0, span_xi1;
};

// The records of the list, row for row; a malformed list (CSR offsets, a tier outside 1..5)
// throws std::invalid_argument. The partition is CheckOwnerListPartition's.
std::vector<OwnerRecord> ReadOwnerList(const OwnerListColumns &list);

// One kept chain of the described Gamma (P1's kept polyline, design note 7.1): its kept
// nodes in canonical order (a loop without node 0 repeated), each node's kept arclength xi
// as its producer stored it (xi[0] = 0), the chain's length (an open chain: the last node's
// xi; a loop: L_c, with its closing piece) and per kept piece (piece k from node k to node
// k + 1, cyclic on a loop) P1's n_metal, the unit normal into the metal.
struct KeptChain
{
  std::vector<Point3> x;
  std::vector<double> xi;
  double length = 0.0;
  bool closed = false;
  std::vector<Point3> n_metal;
};

// The number of kept pieces of a chain: n - 1 open, n on a loop.
std::size_t PieceCount(const KeptChain &chain);

// A NAMED STOP of the switch-on path found by an array check: ok, or the stop's name and a
// message naming what failed. The mesh unit ends the run with it on every process alike.
struct NamedStop
{
  bool ok = true;
  std::string stop, message;
};
inline constexpr std::string_view kStopOwnerListPartition = "OWNER-LIST-PARTITION";
inline constexpr std::string_view kStopCanonicalKeyTie = "CANONICAL-KEY-TIE";
// C19: the exactly summed span lengths equal |Gamma| to this relative bar (design
// note 3.2), and a whole loop's station weights its L_c (6.7 (0)).
inline constexpr double kLengthSumRelativeBar = 1e-12;

// THE LOAD CHECK (design note 3.2, 7.2; C19, C28; P4-R11, R28): on every kept chain the
// spans, ordered by t0 by exact comparison, cover the chain with no gap and no overlap:
// each span's t1 equals the next span's t0 BIT FOR BIT (on a loop the last t1 the first t0
// across the wrap); an open chain starts at its node 0's xi and ends at its last node's xi
// bit for bit; every span has positive length (modulo the loop); a whole-loop span (P4-R43
// (2)) lies alone on a loop (its length L_c) and a WHOLE_LOOP row holds one; every chain
// index exists and every chain is covered; and the span lengths, summed exactly
// (ExactAccumulator), equal |Gamma| (the chains' lengths summed exactly) to 1e-12 relative.
// Every comparison of arclengths is of bit-copies of one producer's stored number. A
// failure is OWNER-LIST-PARTITION, its message naming the chain, the two spans and the gap
// or overlap in nm (nm_per_unit: the mesh unit in nm).
NamedStop CheckOwnerListPartition(std::span<const OwnerRecord> owners,
                                  std::span<const KeptChain> chains, double nm_per_unit);

// THE EXACT ACCUMULATOR (design note 8.4 (2); C15): every term goes into a fixed-point
// integer on ONE binary scale 2^e (e = ScaleExponent of the pass's largest |term|; across
// ranks one MAX reduction fixes it), as 4 int64 limbs of 32 bits with carry headroom;
// terms' bits below 2^(e - 128) are dropped (the tail: a sum of n terms is within n 2^(e -
// 127) of exact); accumulators of one scale are summed as integers and rounded ONCE (to
// nearest, ties to even). Integer addition is associative: the same bits for any order of
// terms, elements or processes.
class ExactAccumulator
{
public:
  explicit ExactAccumulator(int scale_exponent);
  // Add a finite term with |term| < 2^e (else std::invalid_argument).
  void Add(double term);
  // Add another accumulator of the same scale (else std::invalid_argument).
  void Merge(const ExactAccumulator &other);
  // The sum, rounded once.
  double Value() const;
  int ScaleExponentOf() const { return e; }
  // The limbs, carries propagated (limbs 0-2 in [0, 2^32), limb 3 signed): the reduction's
  // operand; FromLimbs rebuilds an accumulator from a sum of such limbs.
  std::array<std::int64_t, 4> Limbs() const;
  static ExactAccumulator FromLimbs(int scale_exponent,
                                    const std::array<std::int64_t, 4> &limbs);

private:
  void Normalize();
  int e;
  std::array<std::int64_t, 4> limb{};
  std::int64_t adds = 0;
};

// The smallest e with max_abs < 2^e (finite max_abs >= 0; 0 gives the exponent of the
// smallest normal number).
int ScaleExponent(double max_abs);

// The terms summed by one ExactAccumulator at the scale of their largest magnitude, rounded
// once (a non-finite term throws std::invalid_argument).
double ExactSum(std::span<const double> terms);

// The point of a chain at kept arclength t on its kept piece k (design note 3.4): node k
// exactly at t == xi_k, node k + 1 exactly at t == xi_{k+1} (a loop's closing piece ends at
// L_c), else x_k + ((t - xi_k) / (xi_{k+1} - xi_k)) (x_{k+1} - x_k), unfused.
Point3 PointAtArclength(const KeptChain &chain, std::size_t piece, double t);

// The unit direction of kept piece k (x_{k+1} - x_k over its norm), reversed when read
// backward (forward = false). Its callers in identificationv2ownercells.cpp call it or hold
// a copy as the compiler chooses; that file is compiled with -ffp-contract=off, so that
// every copy is this written arithmetic (the unit case "IdentificationV2 owner cells:
// PieceDirection is its written arithmetic, unfused").
Point3 PieceDirection(const KeptChain &chain, std::size_t k, bool forward);

// n or -n, whichever is lexicographically positive (InterfaceRegion's half-open rule, C13):
// the + side of every wall.
Point3 LexPositive(const Point3 &n);

// C24's CONDITION (P4-R27, P4-R36: one predicate for the cut and the point API): the point
// p lies within delta of the LINE through a with unit direction u. Inside that tie band the
// segment takes the point on its slab side (C24; P4-R35's domination at distance 0).
bool WithinDeltaOfLine(const Point3 &p, const Point3 &a, const Point3 &u, double delta);

// THE CANONICAL KEY (design note 3.4 (C); P4-R2; C14): (tier; P_min, the lexicographically
// smallest of the owner's span end points, compared exactly as binary64 coordinates; the
// unit direction from P_min into its span; the metal side there (P1's n_metal of that
// piece); the owner's length (its spans' lengths summed exactly)). Where P_min is the end
// of several spans, the smallest (direction, metal side) of them. Free of numbering, walk,
// partition and conductor number. A whole-loop span's ends are its node 0 and the
// direction along its piece 0. ONE function: every reader takes the key from it.
struct OwnerKey
{
  std::uint8_t tier = 0;
  Point3 p_min{}, direction{}, metal_side{};
  double length = 0.0;
};
OwnerKey CanonicalKey(const OwnerRecord &owner, std::span<const KeptChain> chains);

// The key's order, lexicographic over its fields by exact comparison.
bool KeyLess(const OwnerKey &a, const OwnerKey &b);

// THE CANONICAL ORDER: index[r] = the canonical index of owner row r, row[k] = the owner
// row of canonical index k; a FULL TIE of two keys is the named stop CANONICAL-KEY-TIE.
struct CanonicalOrder
{
  std::vector<std::int32_t> index, row;
  NamedStop stop;
};
CanonicalOrder OrderOwners(std::span<const OwnerKey> keys);

// THE OWNER SEGMENTS (design note 1 (1)): Gamma cut at every owner boundary, one segment a
// (span, kept piece) pair, from a to b (the points of t0 < t1 in the piece's direction),
// labelled by its owner's canonical index; ordered by (chain, t0) with a wrapping span's
// part after the start first. Built once a mesh on the root and broadcast.
struct OwnerSegment
{
  Point3 a{}, b{};
  double t0 = 0.0, t1 = 0.0;
  std::int32_t chain = -1, piece = -1, owner = -1;
};
std::vector<OwnerSegment> BuildOwnerSegments(std::span<const OwnerRecord> owners,
                                             std::span<const KeptChain> chains,
                                             const CanonicalOrder &order);

// A SET OF CELL BLOCKS of the candidate grid below (the domain of a process's restricted
// grid): a block is side x side x side cells of size `cell`, block b holding the cells k
// with floor(k_d / side) = b_d. Add(lo, hi, reach) takes every block met by the cells
// [floor((lo_d - reach) / cell) - 1, floor((hi_d + reach) / cell) + 1]: the cells Near(x,
// r) reads for every x with lo <= x <= hi and every r <= reach (its own arithmetic,
// monotone), and one cell more a side (a point a few ulp off the box moves a cell index by
// at most one). std::invalid_argument for a side below 1 or a box that is not finite.
// THE SET IS HELD AS RUNS: per column (b_0, b_1) of blocks, the maximal intervals of b_2
// it holds. A box of n0 x n1 x n2 blocks adds n0 n1 runs and a query's check searches n0 n1
// columns, where a list of every block would cost n0 n1 n2 (a coarse face's box, widened by
// its own radius along its normal too, is about as deep as it is wide). A run is a set of
// blocks and a join is a union of integers: the set is the one such a list would hold.
class CellBlocks
{
public:
  using Run = std::array<std::int64_t, 4>;  // b_0, b_1, the first b_2 and the last
  CellBlocks(double cell, std::int64_t side);
  void Add(const Point3 &lo, const Point3 &hi, double reach);
  // The block side of a set whose queries are Near(x, radius) on cells of size `cell`: the
  // most cells such a query reads an axis (floor(2 radius / cell) + 2), so that a query of
  // at most `radius` meets at most two blocks an axis. A larger query (the owner cells'
  // stage's Near(c, R + rK) with rK above delta) meets more blocks an axis: a cost, never
  // a value (Near checks every block it meets before it reads).
  static std::int64_t SideFor(double radius, double cell);
  // The runs that hold the set (the set made compact first).
  std::size_t Runs();
  // The most runs the list has held (its length after an Add's runs are pushed, before
  // that Add's compaction): the list's peak, read by the unit cases alone.
  std::size_t PeakRuns() const { return peak; }

private:
  friend class SegmentGrid;
  // The runs added since the last compaction alone are sorted, then merged with the
  // compacted ones (which are not sorted again), and a column's runs that overlap or touch
  // are joined: Add compacts whenever the list passes twice its compacted length.
  void Compact();
  std::array<std::int64_t, 3> BlockOf(const std::array<std::int64_t, 3> &k) const;
  bool Holds(const std::array<std::int64_t, 3> &block) const;  // once compact
  // The first block of column (b0, b1) with b_2 in [first, last] that the set lacks, or
  // none (once compact).
  std::optional<std::int64_t> FirstLacking(std::int64_t b0, std::int64_t b1,
                                           std::int64_t first, std::int64_t last) const;
  double h;
  std::int64_t side;
  std::vector<Run> runs;  // sorted, disjoint and not touching up to `compact`
  std::size_t compact = 0;
  std::size_t peak = 0;  // the most runs the list has held
};

// The candidate grid (design note 4.1): a uniform grid of cell R with the origin 0 over the
// owner segments' bounding boxes, the same on every rank. It only FINDS candidates: every
// decision is an exact distance test, and a minimum over the found set reads no order.
// A RESTRICTED grid (a process's own) holds the whole grid's entries of the cells of a set
// of cell blocks (CellBlocks) and nothing else; its Near returns the whole grid's list, and
// throws std::logic_error naming the point when the cells it would read leave the set
// (never a shorter list).
class SegmentGrid
{
public:
  SegmentGrid();  // a restricted grid of no block: it holds nothing, every query stops
  SegmentGrid(std::span<const OwnerSegment> segments, double cell);
  SegmentGrid(std::span<const OwnerSegment> segments, double cell, CellBlocks blocks);
  // The segments whose bounding box meets the box of the ball (x, radius), increasing.
  std::vector<std::int32_t> Near(const Point3 &x, double radius) const;
  // Whether the cell of point v is one Near(x, radius) reads (its own arithmetic): a point
  // whose cell it does not read lies beyond radius of x in some coordinate (P4-R45).
  bool Reads(const Point3 &x, double radius, const Point3 &v) const;
  // The bytes it holds (its entries' and its blocks' runs' capacities): a log line's count
  // (CutHoldersLine), read by no value.
  std::size_t HeldBytes() const;
  // The segments its entries name, increasing and distinct.
  std::vector<std::int32_t> Segments() const;
  // Each entry's segment renumbered to its position in `kept` (strictly increasing: every
  // order of two entries' segments kept); std::logic_error naming a segment not in `kept`.
  void Renumber(std::span<const std::int32_t> kept);

private:
  void Fill(std::span<const OwnerSegment> segments);
  void Range(const Point3 &x, double radius, std::array<std::int64_t, 3> &lo,
             std::array<std::int64_t, 3> &hi) const;
  double h;
  std::optional<CellBlocks> only;  // a restricted grid's blocks; none: the whole grid
  std::vector<std::array<std::int64_t, 3>> key;
  std::vector<std::int32_t> seg;
};

// THE EXACT ORIENTATION SIGN (design note 3.6 (1); P4-R18 m5, P4-R21): the sign of
// (b - a) x (c - b) = (bx - ax)(cy - ay) - (by - ay)(cx - ax) of three binary64 points,
// evaluated EXACTLY (error-free products and an expansion sum): +1, -1 or 0 (collinear).
int Orient2dSign(double ax, double ay, double bx, double by, double cx, double cy);

// A kept node's TURN SIGN (design note 3.6 (1)): the exact orientation sign of
// (v_prev, v, v_next) on the kept nodes' plan coordinates times the sign of n_z . e_z
// (n_z = u x n_m of the node's incoming piece): +1 convex, -1 concave, 0 straight. The plan
// is the coordinate pair normal to n_z's largest component (x, y on a sheet). A chain end
// of an open chain has none (0).
int TurnSign(const KeptChain &chain, std::size_t node);

// The owners' geometry every point and leaf decision reads: the kept chains, the owner
// segments, the keys by canonical index, R (C1) and delta = tau_id (C3).
struct OwnerGeometry
{
  std::vector<KeptChain> chains;
  std::vector<OwnerSegment> segments;
  std::vector<OwnerKey> keys;
  double R = 0.0, delta = 0.0;
};

// THE FOOT (design note 3.6): the nearest point of Gamma, as (chain, s in kept arclength,
// kind); a kept node's s is its STORED xi, its index on the chain and its exact turn sign.
enum class FootKind : std::uint8_t
{
  kPiece = 0,
  kKeptNode = 1,
  kChainEnd = 2
};
struct Foot
{
  std::int32_t chain = -1, kept_node = -1;
  double s = 0.0;
  FootKind kind = FootKind::kPiece;
  int turn = 0;
  Point3 x{};
};

// THE OWNER OF A GIVEN POINT (design note 3.5 (d), 3.6 (2); the T6 API): owner = the
// canonical index of the owner of the foot, -1 when dist(x, Gamma) >= R (N is open at R).
// Within delta of an owner wall or a node's wedge plane (two pieces of one chain): the
// owner on the + side of the wall's lexicographically positive normal (the piece direction,
// resp. u_in + u_out); within delta of a medial wall of sites of different owners, or at a
// junction of chain ends: the smaller canonical key; (c1) before (c2). The foot: the
// nearest point within that owner's segments; two within delta: the lexicographically
// smaller (C34).
struct PointOwner
{
  std::int32_t owner = -1;
  double distance = 0.0;
  Foot foot;
};
PointOwner OwnerOfPoint(const OwnerGeometry &geometry, const SegmentGrid &grid,
                        const Point3 &x);

// THE FOOT ON A GIVEN OWNER (the wiring's cells, W4): a sample's owner is the cut's and is
// never decided again; its foot by OwnerOfPoint's rule (C34) among the candidates
// OwnerOfPoint keeps (within delta of the nearest, the dominated dropped): the nearest of
// `owner`'s, two within delta the lexicographically smaller. found false: none of its kept.
struct OwnerFoot
{
  bool found = false;
  Foot foot;
};
OwnerFoot FootOnOwner(const OwnerGeometry &geometry, const SegmentGrid &grid,
                      const Point3 &x, std::int32_t owner);

// The columns of P3b's lists that a foot's cell reads (design note 6.7 (0)): of LIST
// StationList chain, s_lo, s_hi (indexed by station id); of LIST SubStretches chain,
// ev_node0, ev_node1 (the chain's kept-node index of a KEPT-NODE event, else -1), station0,
// n_cells (indexed by sub-stretch id).
struct StationCellColumns
{
  std::span<const std::int32_t> chain;
  std::span<const double> s_lo, s_hi;
};
struct SubStretchColumns
{
  std::span<const std::int32_t> chain, ev_node0, ev_node1, n_cells;
  std::span<const std::int64_t> station0;
};
inline constexpr std::int64_t kFootCellWedge = -1, kFootCellNone = -2;

// A WEDGE FOOT (design note 3.6 (3); P4-R23): a chain end, or a kept node that turns
// convexly (its exact turn sign positive). FootCell's first rule; the wiring's too (W4b).
bool WedgeFoot(const Foot &foot);

// mod as the non-negative remainder of a by L > 0, in [0, L) (design note 3.6 (3); not C's
// fmod): a value that rounds to L is the largest double below L.
double NonNegativeRemainder(double a, double L);

// THE FOOT'S CELL (design note 3.6 (3), 6.7 (1); P4-R23; C34), among ONE owner's stations
// and sub-stretches (the rows the caller selected by the owner's integers): WEDGE for a
// convexly turning kept node or a chain end; a straight or concave kept node v: the
// sub-stretch on the foot's chain whose ev_node0 = v gives its station0, else the one whose
// ev_node1 = v its last station, station0 + n_cells - 1 (no arclength is compared); a foot
// inside a piece: the station on the chain with s_lo <= s < s_hi, on a loop
// (s - s_lo) mod L_c < s_hi - s_lo, the stretch's last cell closed at its s_hi. None found:
// kFootCellNone.
std::int64_t FootCell(const Foot &foot, const KeptChain &chain,
                      const StationCellColumns &stations,
                      std::span<const std::int64_t> owner_stations,
                      const SubStretchColumns &subs,
                      std::span<const std::int64_t> owner_subs);

}  // namespace palace::identv2::owners

#endif  // PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_HPP
