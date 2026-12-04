// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_GEOMETRY_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_GEOMETRY_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace palace::identv2
{

//
// The array stages of identification v2 (package P1): plain binary64 arrays in, plain
// arrays out, no mesh. This header includes standard headers only, and its translation
// units are compiled with floating-point contraction off (palace/CMakeLists.txt), so that
// no decision at round-off moves with the compiler and no inline floating-point function
// of another unit is shared with them.
//

using Point3 = std::array<double, 3>;

// The exact filter's tolerance 4096 x DBL_EPSILON x (X + R) in binary64 (SPEC S1.7): X the
// largest absolute coordinate of the whole mesh, R the matching radius, in one unit.
double FilterTolerance(double X, double R);

// d(Q; A, B) to the closed segment [A, B] (SPEC S1.8 step 3): A and B swapped so that A is
// the lexicographically smaller, every dot product summed x, then y, then z, no fused
// multiply-add. Exported so that a unit case checks the arithmetic bit for bit.
double SegmentDistance(const Point3 &Q, const Point3 &A, const Point3 &B);

// THE EXACT FILTER of one whole chain (SPEC S1.8; decision 2431): P holds the n raw nodes
// in walk order as rows x, y, z (3 n values; a loop without its first node repeated), fixed
// one flag per node (nonzero = the chain builder's fixed node) or empty for none. Returns
// the kept indices, increasing.
std::vector<std::size_t> KeptNodes(std::span<const double> P, bool closed, double X,
                                   double R, std::span<const std::uint8_t> fixed = {});

// The kind bits of a triangle sent to the root (design note 1.1): a metal or truncation
// boundary triangle, or an untagged material-interface face (no boundary element). No port
// bit: a chip is identified from its mesh and material surfaces alone (decision 2493,
// P5-R7): a port's boundary element carries no kind bit of its own, as any boundary face
// that is neither metal nor truncation.
inline constexpr std::uint8_t kKindMetal = 1, kKindTruncation = 2, kKindUntagged = 8;

// The triangles of every rank, gathered on the root: per triangle its three corner
// positions (xyz, 9 values, the identification's units), attribute, kind bits and the
// materials of its two adjacent domain elements (material, 2 values, -1 for none).
struct BoundaryTriangles
{
  std::vector<double> xyz;
  std::vector<int> attribute;
  std::vector<std::uint8_t> kind;
  std::vector<int> material;
};

// The edge classes (SPEC S1.2, S1.3); the codes of base 12's CLASS_NAMES up to W, then the
// interface surface's own folds.
enum EdgeClass : std::int8_t
{
  kClassNone = 0,
  kClassInterior = 1,
  kClassS = 2,
  kClassP =
      3,  // base 12's code of a port edge: no longer made (no port bit, decision 2493)
  kClassC = 4,
  kClassUndecided = 5,
  kClassW = 6,
  kClassDiel = 7,
  kClassDielUndecided = 8,
  // Package P2's fold decision (design note 4.3, 7.5): an UNDECIDED edge read as a fold.
  kClassF = 9
};

// What the array core gives the chain builder (design note 1.3-1.5). Every index is a rank
// in an order of positions, so no output depends on the gather order or a mesh numbering.
struct EdgeClassification
{
  // The welded nodes, in the lexicographic order of their positions (bits, x, then y, z).
  std::vector<Point3> node;
  // The sub-edges of the common subdivision of the merged boundary triangles (node ids
  // a < b, increasing), their class, m(e), metal attribute (the smallest metal attribute
  // over the sub-edge's metal incidences, -1 for none; not a conductor: P5-R1) and n_metal.
  std::vector<std::array<std::int64_t, 2>> edge;
  std::vector<std::int8_t> edge_class, edge_m;
  std::vector<int> metal_attribute;
  std::vector<Point3> n_metal;
  // The DIEL and DIEL-UNDECIDED edges of the interface surface's own subdivision, their
  // class and their m(e) on that surface.
  std::vector<std::array<std::int64_t, 2>> diel_edge;
  std::vector<std::int8_t> diel_class, diel_m;
  // The information rows of the perimeter table (design note 6).
  std::int64_t degenerate_dropped = 0, untagged_dropped = 0, merged = 0,
               merged_different_attribute = 0, edge_attribute_differs = 0;
  // THE MERGE'S DROPPED COPIES (ruling P3B-R31): per kept boundary triangle (in the order
  // of triangle), the attributes of the coincident copies of the same kind bits that the
  // merge dropped, increasing, as one CSR (merged_attribute_offsets: one more entry than
  // the kept triangles), so that a face carrying two metal attributes can be refused.
  std::vector<std::int64_t> merged_attribute_offsets;
  std::vector<int> merged_attributes;
  // PACKAGE P2's INPUTS (ruling P2-R1; P2 design note 2.2 (a)-(b), 4.3, 7.7; read by the
  // fold decision, never by P1's dump): the merged boundary triangles (welded node ids
  // increasing, kind bits, attribute) as ClassifyEdges indexes them; per sub-edge of edge,
  // a CSR into them (edge_tri_offsets, edge_tri) and its truncation flag (a non-metal
  // truncation incidence: F_box's input); the dielectric flood's surface (the metal and
  // interface triangles and the untagged faces left, sorted, as the dielectric folds read
  // it) with every sub-edge of its own subdivision and their CSR into it; and the fold
  // decision's flags per edge (edge_facet: an INTERIOR edge that was UNDECIDED; edge_fbox:
  // F_box), empty until it runs.
  std::vector<std::array<std::int64_t, 3>> triangle, surface_triangle;
  std::vector<std::uint8_t> triangle_kind, edge_truncation, edge_facet, edge_fbox;
  std::vector<int> triangle_attribute;
  std::vector<std::int64_t> edge_tri_offsets, edge_tri, surface_edge_tri_offsets,
      surface_edge_tri;
  std::vector<std::array<std::int64_t, 2>> surface_edge;
};

// THE ARRAY CORE of the edge stage (SPEC S1.1-S1.3): weld (C1), drop the untagged faces
// equal to a boundary triangle, merge (C2), the common subdivision, half-planes (C3), the
// classes and the dielectric folds, at tol_G1 = FilterTolerance(X, R).
EdgeClassification ClassifyBoundaryTriangles(const BoundaryTriangles &triangles, double X,
                                             double R);

// The kinds of a chain's end (design note 2.1): END at a contact node (on a C, UNDECIDED or
// W edge), JUNCTION at another break node (not two Gamma edges); none on a loop.
inline constexpr std::int8_t kEndNone = 0, kEndEnd = 1, kEndJunction = 2;

// One chain of Gamma (S and P) edges (SPEC S1.5; design note 2): its raw walk in canonical
// order (the metal on the left by the majority of its raw pieces, else C4; a loop from its
// provisional start, without that node repeated), the sub-edge of each raw piece (piece k
// from node k to node k + 1, cyclic on a loop), the fixed nodes fed to the filter, and the
// kept raw indices, increasing.
struct EdgeChain
{
  bool loop = false;
  std::vector<std::int64_t> node, piece;
  std::vector<std::uint8_t> fixed;
  std::vector<std::size_t> kept;
  // Per raw node with two raw neighbours: its offset from their segment within
  // [tol / 4, 4 tol] (the near-tolerance band of SPEC S1.10 (2)).
  std::vector<std::uint8_t> nearband;
  std::array<std::int8_t, 2> ends{kEndNone, kEndNone};
  // A loop's start rule: 0 = PROVISIONAL, its lexicographically smallest kept node (ruling
  // P1-R5). The start is a labelling convention no reading depends on: the statement reads
  // a loop periodically (W) and the map unrolls its members (WM) (ruling R19I-R42).
  std::int8_t start_rule = 0;
};

// The chains of a classification, listed by their first two nodes, with their counts and
// the metal-side counter of ruling P1-R1 (raw nodes the filter removes between two raw
// pieces whose n_metal differ by more than 60 degrees).
struct ChainSet
{
  std::vector<EdgeChain> chains;
  std::int64_t loops = 0, end_ends = 0, junction_ends = 0, raw_nodes = 0, kept_nodes = 0,
               metal_side_nodes = 0, nearband_nodes = 0, nearband_chains = 0;
};

// THE CHAIN BUILDER (SPEC S1.5, S1.8): the walk, the fixed nodes, THE EXACT FILTER on every
// whole chain at X and R, the direction and the loop start.
ChainSet BuildChains(const EdgeClassification &classification, double X, double R);

// THE PERIMETER TABLE's lengths (design note 6; base 12 classify.py:262-270), summed over
// the sub-edges in their order: per class, Gamma = S + P, every metal edge (a metal
// incidence, neither INTERIOR nor NONE), the unclassified ones (a metal incidence and NONE:
// expected 0), and the dielectric folds; in the classification's units.
struct PerimeterLengths
{
  double s = 0.0, p = 0.0, c = 0.0, w = 0.0, undecided = 0.0, gamma = 0.0, metal = 0.0,
         unclassified = 0.0, diel = 0.0, diel_undecided = 0.0;
};
PerimeterLengths EdgeLengths(const EdgeClassification &classification);

// THE DUMP'S ARRAYS (design note 7). Every index is a rank in an order of positions (the
// chains in ChainSet's order, raw nodes and pieces in their walk, the dumped edges, the
// nodes of node_xyz), so the bytes are the same at every rank count, partition and
// numbering. Per chain: CSR offsets of its raw nodes and of its kept raw indices, the
// loop flag, the two end kinds, a loop's start as a raw index (-1 open) and its rule. Per
// raw node: welded position, fixed, near-tolerance band. Per raw piece (n of a loop's n
// nodes, n - 1 of an open chain's): class, metal attribute, n_metal. The classified edges
// but INTERIOR and NONE (the metal ones S, P, C, W, UNDECIDED in sub-edge order, then DIEL
// and DIEL-UNDECIDED with their surface's m): nodes into node_xyz, class, m, metal
// attribute. Per
// UNDECIDED or DIEL-UNDECIDED edge (its rank in that list): the midpoint and the unit
// direction from its lexicographically smaller end; and (edge, chain, end) for every chain
// end of kind END on an UNDECIDED edge's node (end 0 = the chain's first node).
struct EdgeStageDump
{
  std::vector<std::int64_t> chain_offsets, kept_offsets, kept, loop_start;
  std::vector<std::uint8_t> chain_loop, raw_fixed, raw_nearband;
  std::vector<std::int8_t> chain_ends, start_rule, piece_class, edge_class, edge_m;
  std::vector<std::int32_t> piece_metal_attribute, edge_metal_attribute;
  std::vector<double> raw_xyz, piece_nmetal, node_xyz, undecided_mid, undecided_dir;
  std::vector<std::int64_t> edge_nodes, undecided_edge, undecided_ends;
};
EdgeStageDump DumpArrays(const EdgeClassification &classification, const ChainSet &chains);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_GEOMETRY_HPP
