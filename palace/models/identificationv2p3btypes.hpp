// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_P3B_TYPES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_P3B_TYPES_HPP

#include <array>
#include <cstdint>
#include <vector>

namespace palace::identv2
{

//
// WHAT PACKAGE P3b HANDS (design note sec. 12, rulings P3B-R11, R13, R27; the supervisor's
// errata E1, E2, E5 of version 3): each list once, field by field, struct of arrays in the
// list's order; an id is a position in its list; a ragged field is a CSR (offsets int64[n +
// 1], then the values). ONE UNIT: mesh units for every length, position and arclength.
// ONE NORMAL: n_m, three components, unit, in the sheet, INTO THE METAL. No list holds a
// port, a ground or a configuration word. Readers: ClaimSet, Reason and SectionHomes P5
// only (the seam); DeviceConductors, KeptDevice, ItemSet P5; MetalInBox P5 and P6;
// StationList and SubStretches P6, P4 and the 2D builder's plan (file 'p3b-stations-1').
//

// LIST Reason: THE ONE ENUMERATION of the reasons of a non-section claim, as bit indices of
// ClaimSet.reasons (base 13's order less PORT, decision 2493). CURVED and OBLIQUE are never
// set on the product path; their bits keep base 13's order.
enum ReasonBit : std::uint8_t
{
  kReasonMetal3D = 0,
  kReasonCut = 1,
  kReasonBent = 2,
  kReasonCurved = 3,
  kReasonOblique = 4,
  kReasonTaper = 5,
  kReasonFace = 6,
  kReasonTurnNeighbour = 7
};

// The bits of ClaimSet.flags and SectionHomes.flags (note 9.3, 9.5, 7.4); bits 3-4 of
// ClaimSet.flags (P3B-R55 (2), R56; erratum E17): STATION-CHECK, a finding of the station
// check names the claim (served raw, counted by cause), and its cause OPEN-FACE, a station
// of the claim has an open outer face in its box (the metal ending on a window's cut).
inline constexpr std::uint8_t kClaimSTaper = 1, kClaimTaperNb = 2, kClaimTruncCond = 4,
                              kClaimStationCheck = 8, kClaimOpenFace = 16;

// LIST ClaimSet (note 12.3), to P5 only: one row a claim, sorted by (chain, t0_k).
struct ClaimSet
{
  std::vector<std::int32_t> chain;     // its index in P1's ChainSet
  std::vector<double> t0_k, t1_k;      // kept-polyline arclength; t0_k < t1_k
  std::vector<double> t0_r, t1_r;      // P2's reading arclength, converted once
  std::vector<std::uint8_t> section;   // 1 a section claim, 0 not
  std::vector<std::uint16_t> reasons;  // bits of LIST Reason; 0 for a section
  std::vector<std::int8_t> first;      // the smallest set bit; -1 for a section
  std::vector<std::uint8_t> flags;  // kClaimSTaper .. kClaimTruncCond, kClaimStationCheck,
                                    // kClaimOpenFace
};

// The conductor codes of a welded node beside the ids 0..n-1 (note 5.2, 12.4).
inline constexpr std::int32_t kConductorNone = -1, kConductorTwoPieces = -2;

// LIST DeviceConductors (note 5.2, 12.4), to P5: the connected pieces of ALL faces of the
// metal kinds, the exterior included, joined through shared sub-edges of P1's subdivision;
// ids in the order of their names, PARTITION LABELS ONLY.
struct DeviceConductors
{
  std::vector<std::int32_t> conductor_of_triangle;  // per kept triangle (S2's order)
  std::vector<std::int32_t> conductor_of_subedge;   // per P1 metal sub-edge
  std::vector<std::int32_t> conductor_of_node;      // per welded node; -2 TWO-PIECES
  std::vector<std::int32_t> conductor_of_piece;     // per raw piece of P1's chains
  std::int32_t n_conductors = 0;
  std::vector<std::array<double, 3>> name;  // its smallest welded node's position
  std::vector<std::uint8_t> alone;          // 1 made of exterior faces only
};

// The outer class of a kept triangle (note 6.1, 7.1; decision 2494).
inline constexpr std::uint8_t kOuterNone = 0, kOuterConductor = 1, kOuterOpen = 2,
                              kOuterOther = 3;

// LIST KeptDevice (note 6.1, 12.6), to P5: beside S2's merged triangles (P2's arrays).
struct KeptDevice
{
  std::vector<std::uint8_t> outer_class;  // per kept triangle: kOuterNone .. kOuterOther
  std::vector<std::int32_t> layer;        // P3-R1's layer id; -1 a tilted triangle
};

// The kinds of LIST ItemSet (note 8.1, 12.7; base 13's kinds less the port patch).
enum ItemKind : std::uint8_t
{
  kItemLine = 0,
  kItemBent = 1,
  kItemEnd = 2,
  kItemC = 3,
  kItemF = 4,
  kItemW = 5,
  kItemDiel = 6,
  kItemTrunc = 7,
  kItemMFace = 8,
  kItemDFace = 9
};

// LIST ItemSet (note 8.1, 12.7; erratum E9: the row flags), to P5: the items of K1 (not the
// images of K5). An item's id is a NAME (a rank in an order of positions: it moves under a
// rigid motion of the mesh): no stage breaks a tie by an item id (P3B-R32 (2)).
inline constexpr std::uint8_t kItemSideUnread = 1;  // ItemSet.flags bit 0 (E9)
struct ItemSet
{
  std::vector<std::uint8_t> kind;                   // per item: ItemKind
  std::vector<std::array<double, 3>> seg_a, seg_b;  // the edge items' segments
  std::vector<std::int32_t> seg_item;               // each segment's item
  std::vector<std::array<double, 9>> tri;           // the face items' triangles
  std::vector<std::int32_t> tri_item;               // each triangle's item
  std::vector<std::array<double, 3>> plane_p0;      // a patch's area centroid; NaN
  std::vector<std::array<double, 3>> plane_n;       // its area-weighted unit normal
  std::vector<std::uint8_t> outer_class;            // a TRUNC item's class; 0 else
  std::vector<std::uint8_t> flags;  // bit 0 SIDE_UNREAD: a TRUNC patch off the box
};

// LIST MetalInBox (note 12.5; P3B-R11, P5-R18 = P6-R23): ONE query over ONE index
// (KeptIndex, built once on the root after S2). The query's inputs and its answer.
struct KeptIndex;
struct MetalInBoxQuery
{
  double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;  // the closed plan box
  std::vector<std::int32_t> layers;               // P3-R1's layer ids; -1 tilted
};
struct MetalInBox
{
  std::vector<std::int64_t> triangle;           // chain-metal and exterior triangles met
  std::vector<std::int32_t> conductor;          // each one's conductor
  std::vector<std::int64_t> subedge;            // their metal sub-edges meeting the box
  std::vector<std::int32_t> subedge_conductor;  // and their conductors
  std::vector<std::int32_t> kept_chain;         // the kept segments in the box: chain
  std::vector<std::int32_t> kept_seg;           // and segment k from kept node 0
};

// LIST SectionHomes (note 10.1, 12.8), to P5 only; a home has no anchor.
struct SectionHomes
{
  std::vector<std::int64_t> span_off;              // CSR of each home's spans
  std::vector<std::int32_t> span_chain;            // a span's chain
  std::vector<double> span_xi0, span_xi1;          // kept arclength; a loop may wrap
  std::vector<std::int64_t> claim_off;             // CSR of each home's claims
  std::vector<std::int32_t> claim;                 // ClaimSet ids, (chain, t0_k) order
  std::vector<std::uint8_t> flags;                 // kClaimSTaper, kClaimTaperNb
  std::vector<std::int64_t> entry_off;             // CSR of the content's entries
  std::vector<std::array<std::int32_t, 8>> entry;  // (off_q, h_q, kind, side, relation,
                                                   // span_a_q, span_b_q, parity)
  std::vector<std::int64_t> band_off;              // CSR of the band's invariant entries
  std::vector<std::array<std::int32_t, 3>> band;   // (off_q, h_q, kind)
  std::vector<std::uint8_t> varying;               // 1 when a band entry varies
  std::vector<std::int64_t> facing_off;            // CSR of the facing keys
  std::vector<std::int32_t> facing;                // (code, g) pairs, DFACE first: W-c5-10
};

// The claim kinds of a station's stretch, the bits of StationList.flags and
// SubStretches.wall, and the event kinds of SubStretches (note 11.1, 12.9; erratum E7:
// bit 5 WALL_CURVED).
inline constexpr std::uint8_t kClaimKindT1 = 0, kClaimKind3D = 1;
inline constexpr std::uint8_t kStationWallInside = 1, kStationWallOutline = 2,
                              kStationSTaper = 4, kStationTaperNb = 8,
                              kStationTruncCond = 16, kStationWallCurved = 32;
inline constexpr std::uint8_t kEventStretchEnd = 0, kEventKeptNode = 1, kEventMetalNode = 2,
                              kEventMetalBox = 3, kEventDielEnd = 4, kEventDielBox = 5;

// LIST StationList (note 11, 12.9; errata E1, E2), to P6, P4 and the builder's plan: one
// row a station, sorted by (claim_kind, stretch, then along the stretch); every weight
// s_hi - s_lo > 0; a cell end shared by two cells is ONE stored number.
struct StationList
{
  std::vector<std::uint8_t> claim_kind;   // kClaimKindT1 or kClaimKind3D
  std::vector<std::int32_t> stretch;      // T1: its SectionHomes id; 3D: its ClaimSet id
  std::vector<std::int32_t> claim;        // the ClaimSet id holding the station's cell
  std::vector<std::int32_t> chain;        // P1's ChainSet index
  std::vector<double> s;                  // kept arclength of the cell's midpoint
  std::vector<double> s_lo, s_hi;         // its cell [s_lo, s_hi)
  std::vector<std::int32_t> sub_stretch;  // its SubStretches id
  std::vector<std::array<double, 3>> x;   // its point, on the kept polyline at s
  // The frame (erratum E1): u along P1's canonical direction; n_m THE ONE NORMAL, in the
  // sheet, INTO THE METAL, formed with the chain's metal_left flag (never 'left of u');
  // n_z = u x n_m.
  std::vector<std::array<double, 3>> u, n_m, n_z;
  std::vector<double> kap, kR;  // S1.20's kap_S at s (1 / mesh unit) and kap R
  // CSR of the METAL INTERVALS on the station's normal line within abs(x) <= a, own sheet
  // first: sheet 0 own, 1 facing; ends along n_m from the own edge; relation 1 SAME, 2
  // OTHER; law 0 PEC, 1 Ls sheet.
  std::vector<std::int64_t> m_off;
  std::vector<std::uint8_t> m_sheet;
  std::vector<double> m_x_lo, m_x_hi;
  std::vector<std::int32_t> m_conductor;
  std::vector<std::uint8_t> m_relation, m_law;
  std::vector<double> h_facing;  // the facing sheet's height along n_z; NaN when none
  // CSR of the DIEL wall segments in the box abs(x), abs(h) <= a, each (x0, h0, x1, h1);
  // w_flags bit 0 inside, bit 1 on the outline; w_side (erratum E2; ruling P3B-R20, R22)
  // THE VACUUM SIDE of the segment as a sign along n_m: +1 the vacuum on the +n_m side
  // (toward the metal), -1 on the -n_m side, 0 UNDECIDED (the station is then WALL: raw,
  // counted, printed). Read from the wall face's two volumes: the lower permittivity's.
  std::vector<std::int64_t> w_off;
  std::vector<std::array<double, 4>> w_seg;
  std::vector<std::uint8_t> w_flags;
  std::vector<std::int8_t> w_side;
  // CSR of the image entries on the normal line, each (x, h) and its parity (-1 odd at a
  // CONDUCTOR plane, +1 even at an OPEN one; none of an OTHER plane).
  std::vector<std::int64_t> i_off;
  std::vector<double> i_x, i_h;
  std::vector<std::int8_t> i_parity;
  std::vector<std::uint8_t> flags;  // kStationWallInside .. kStationWallCurved
};

// LIST SubStretches (note 11.1-11.2, 12.9; erratum E5): between two events the content is
// combinatorially constant and every interval end moves linearly. The rule holds on every
// row: v (s_hi - s_lo) / 2 <= t / 8 for each of its cells.
struct SubStretches
{
  std::vector<std::int32_t> chain;  // as StationList: one stretch, one chain
  std::vector<std::uint8_t> claim_kind;
  std::vector<std::int32_t> stretch;
  std::vector<double> s_ev0, s_ev1;              // its bounding events, s_ev0 < s_ev1
  std::vector<std::uint8_t> ev_kind0, ev_kind1;  // kEventStretchEnd .. kEventDielBox
  // Erratum E5 (ruling P3B-R27 = P4-R23): P1's kept-node index of an event of kind
  // kEventKeptNode, else -1: a reader finds the cell that starts at a kept node by this
  // integer, never by comparing arclengths (across a loop's canonical start no stored s is
  // bit-equal to the node's).
  std::vector<std::int32_t> ev_node0, ev_node1;
  std::vector<std::array<double, 3>> n_m;  // THE ONE NORMAL on its straight piece
  // CSR of the SIGNED rates d(end) / ds of its content's interval ends, in the content's
  // order (m_x_lo, m_x_hi of each metal interval, then x0, h0, x1, h1 of each wall
  // segment).
  std::vector<std::int64_t> r_off;
  std::vector<double> rate;
  std::vector<double> v;  // the largest rate magnitude
  // max(1, ceil(4 v l / t)); on a section claim's sub-stretch the larger of that and each
  // narrow width's cells (errata E11, E11b; NarrowCells).
  std::vector<std::int32_t> n_cells;
  std::vector<std::uint8_t> wall;      // kStationWallInside, kStationWallOutline
  std::vector<std::int64_t> station0;  // the StationList id of its first station
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_P3B_TYPES_HPP
