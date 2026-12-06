// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SPLIT_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SPLIT_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <vector>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2p3btypes.hpp"

namespace palace::identv2::split
{

//
// PACKAGE P5 OF IDENTIFICATION v2: THE WINDOW SPLIT AND THE CAPS (design note version 5,
// sha16 7a1f2742fadb546d, with its erratum E1 and rulings P5-R1..R29). Standard library
// only; on the root, under the switch "IdentificationV2" only. P5 computes in P2's READING
// arclength t (a claim's t0 / t1 are ClaimSet's t0_r / t1_r) and hands spans in P1's KEPT
// arclength (the seam, note 7.1). Mesh units throughout; R is the matching radius in them.
//
// P3b's lists that P5 reads are P3b's own types (identificationv2p3btypes.hpp), named in
// this namespace by using-declarations (commit 6; the recorded form of commits 1-5 was
// equal field for field: the lane's NOTES W1). The box query keeps P5's form (Q18).
//

using Point2 = std::array<double, 2>;
using Point3 = std::array<double, 3>;

// THE CONSTANTS (note sec. 10; every value an internal constant under the one switch, in no
// key and no configuration field). K1 R and K7 tau_id = 4096 eps (X + R) come with the
// input (SplitParams); K2 D = R + sqrt 2 R is formed there; the rules K5, K12, K16-K19 and
// C1-C14 are code. K20 is P3's (the layer ids are read); K21 is a test bound only.
inline constexpr double kWindowCapR = 4.0;      // K3 L_cap,win: M on ONE cluster (P5-R5)
inline constexpr double kArclengthCapR = 8.0;   // K4 Lambda_cap = 2 L_cap,win: NONE
inline constexpr double kTieTauOverR = 1.0e-3;  // K6 tau = EPS_G R / S_G: I
inline constexpr double kModelCutR = 3.0 + 2.68 / 1.9;  // K8 MODEL_CUT_R: M on ONE cluster
inline constexpr double kKeyMarginR = 0.1;              // K9 the gather's margin: N
inline constexpr double kContentRadiusR = 3.0;          // K10 r_E: NONE (P5-R13)
inline constexpr double kContentCapR = 60.0;     // K11 E_cap: G + M, a cost cap (P5-R8)
inline constexpr double kTemplateRadiusR = 3.0;  // K13 a_drive: NONE (P5-R13)
inline constexpr double kJunctionGapR = 0.25;    // K14 JGAP: I (S2.4, BC R4)
inline constexpr int kOwnConductorsMax = 2;  // K17 OWN of 1 or 2; 3+ refused: I (BC R33)

// The lengths of one run (mesh units) from R and X, as the reference's Params.make forms
// them [B13 params.py:153-169]: D = R + sqrt(2) R, tau = 1e-3 R, tau_id = P1's
// FilterTolerance(X, R), L_cap,win = 4 R, Lambda_cap = 8 R, d_merge = D.
struct SplitParams
{
  double R = 0.0, X = 0.0, D = 0.0, tau = 0.0, tau_id = 0.0, l_cap = 0.0, lambda_cap = 0.0,
         d_merge = 0.0;
};
SplitParams MakeSplitParams(double R, double X);

// P3b's LISTS AS P3b TYPES THEM (identificationv2p3btypes.hpp; commit 6 replaces the
// recorded form of commits 1-5, equal field for field: the lane's NOTES W1): LIST Reason,
// ClaimSet with its flags (bits 3-4 STATION-CHECK and OPEN-FACE: erratum E17 of P3b's
// note), DeviceConductors, KeptDevice, ItemSet, SectionHomes.
using identv2::ClaimSet, identv2::DeviceConductors, identv2::ItemKind, identv2::ItemSet,
    identv2::KeptDevice, identv2::ReasonBit, identv2::SectionHomes;
using enum identv2::ReasonBit;
using enum identv2::ItemKind;
using identv2::kClaimOpenFace, identv2::kClaimStationCheck, identv2::kClaimSTaper,
    identv2::kClaimTaperNb, identv2::kClaimTruncCond, identv2::kConductorNone,
    identv2::kConductorTwoPieces, identv2::kItemSideUnread, identv2::kOuterConductor,
    identv2::kOuterNone, identv2::kOuterOpen, identv2::kOuterOther;

// LIST MetalInBox (P3b 12.5; P5-R18): THE ONE QUERY of the metal in a closed plan box on
// given layers (-1 the tilted walls). P5 builds no index: every search of P5's is one call
// of the query it is handed (in Palace the stage's SplitMetalInBox over P3b's one index;
// in the array tests a test-only linear scan, note 18 (l)). P5's own form: P3b's answer
// and, asked by a z range, Q18's outer triangles (P5-R33 (C1): the stage forms them).
struct MetalInBoxQuery
{
  double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
  std::vector<std::int32_t> layers;
  // Q18: when set, the query also returns the OUTER triangles
  // (KeptDevice.outer_class not 0) meeting the 3D box [x0, x1] x [y0, y1] x [z_lo, z_hi],
  // on every layer and the tilted walls (NaN: not asked).
  double z_lo = std::numeric_limits<double>::quiet_NaN(),
         z_hi = std::numeric_limits<double>::quiet_NaN();
};
struct MetalInBox
{
  std::vector<std::int64_t> triangle;
  std::vector<std::int32_t> conductor;
  std::vector<std::int64_t> subedge;
  std::vector<std::int32_t> subedge_conductor;
  std::vector<std::int32_t> kept_chain;      // the kept segments in the box, sorted by
  std::vector<std::int32_t> kept_seg;        // (chain, k), k from the chain's kept node 0
  std::vector<std::int64_t> outer_triangle;  // Q18's answer, sorted by triangle id
};
using MetalInBoxFunction = std::function<MetalInBox(const MetalInBoxQuery &)>;

// ONE CHAIN AS P5 READS IT (note 3.1-3.3): P1's kept polyline x (a loop without its first
// node repeated), P2's reading arclength q of each kept node (q[0] = 0; a loop's closing
// length appended, so q.size() = x.size() + 1 on a loop, x.size() on an open chain),
// P3-R1's layer id (-1 tilted) and P2's A10 start of an anchor-free loop (reading arclength
// in [0, q.back()); NaN on an open chain).
// THE PLAN SIDE OF A CHAIN (rulings P5-R41, P5-R42; METAL-SIDE.md 6): in a plane z = const
// decided by its raw pieces, left against right among those that decide (MetalLeft's
// u x n_metal . e_z of each piece; a zero-cross piece does not decide): all left
// kMetalLeft, all right kMetalRight (the cut takes the chain end to start), both sides or
// none UNDECIDED; off the z planes kOffPlane (no 3D problem in v1).
enum class PlanSide : std::uint8_t
{
  kMetalLeft = 0,
  kMetalRight = 1,
  kUndecidedBothSides = 2,
  kUndecidedNoDecider = 3,
  kOffPlane = 4
};
inline bool Undecided(PlanSide s)
{
  return s == PlanSide::kUndecidedBothSides || s == PlanSide::kUndecidedNoDecider;
}
// THE ONE PLACE THE SIDE IS DECIDED: P1's raw pieces of ch (raw piece k from raw node k to
// node k + 1, a loop's last back to node 0; its n_metal c.n_metal[ch.piece[k]]); z_plane:
// P2's plane rule (StatementChainResult.frame.z_plane).
PlanSide PlanSideOf(const EdgeClassification &c, const EdgeChain &ch, bool z_plane);

struct SplitChain
{
  bool loop = false;
  std::vector<Point3> x;
  std::vector<double> q;
  std::int32_t layer = -1;
  double a10 = std::numeric_limits<double>::quiet_NaN();
  // The metal-side unit normal of the chain's first kept segment (P1's n_metal of its
  // sub-edge; base 13's ch.nmetal[0]): X2's sheet normal is (x_1 - x_0) x n_metal0.
  Point3 n_metal0{0.0, 0.0, 0.0};
  // Per kept segment k (from kept node k; a loop's closing segment last) THE METAL SUB-EDGE
  // UNDER IT: P1's EdgeChain.piece of its first raw piece, piece[kept[k]] (an index of
  // EdgeClassification.edge and of DeviceConductors.conductor_of_subedge); -1 none.
  std::vector<std::int64_t> seg_subedge;
  // The chain's plan side (PlanSideOf; ruling P5-R41): kMetalRight when the walk holds the
  // metal on its right; the cut then takes the chain's pieces and S end to start, so that
  // every CutProblem holds the metal on the left. An UNDECIDED or OFF-PLANE chain's owners
  // are raw by their word (OwnerList.flags bits 5-6).
  PlanSide side = PlanSide::kMetalLeft;
};

// THE PROBLEM OF A WINDOW OR A CORNER CUT (note 6.1), one per T3 window and one per corner
// member, handed to P6; positions in the identification's units. lab = 4 x sheet (0 own, 1
// facing) + kind (0 SERVED, 1 OWN, 3 OTHER; no GROUND kind 2 is ever written: P5-R2); cond
// and own are P3b's conductor ids (partition labels); no port field (P5-R7).
inline constexpr std::uint8_t kFamilyWindow = 0, kFamilyCorner = 1;
inline constexpr std::int8_t kLabServed = 0, kLabOwn = 1, kLabOther = 3,
                             kLabFacingSheet = 4;
inline constexpr std::uint8_t kW1None = 0, kW1ByEdge = 1, kW1ByArea = 2;
struct CutProblem
{
  std::uint8_t family = kFamilyWindow;
  std::int64_t owner = -1;   // the owner's row in the OwnerList
  std::int32_t member = -1;  // P3's member id (CORNER only)
  std::vector<std::vector<Point2>>
      S;  // the claim polylines, metal on the left (SplitChain.side)
  double z0 = 0.0, zf = std::numeric_limits<double>::quiet_NaN(), dz_R = 0.0;
  std::vector<Point2> A, B;
  std::vector<std::int8_t> lab;
  std::vector<std::int32_t> cond;
  std::vector<std::int32_t> own;   // sorted, 1 or 2 ids
  bool refused_own_count = false;  // 3+ conductors under the served pieces (CONDUCTORS)
  bool leaves_device = false;      // an outer face within MODEL_CUT_R R of S (C7)
  std::vector<std::int64_t> truncation_triangle;  // those faces, by kept triangle id,
  std::vector<std::uint8_t> truncation_class;     // with their outer class (3.7)
  std::uint8_t w1 = kW1None;
  bool jgap = false, halved = false;
  std::int64_t metal_side_reversed = 0;  // rows of A, B stored end to start by the side
  // OwnerList.flags bits 5-6 the cut found (P5-R42): a kept segment of an OFF-PLANE chain
  // in its plan region, a piece of an UNDECIDED chain gathered; then no problem is formed.
  std::uint8_t side_raw = 0;
  double e_in = 0.0;
  std::int8_t reason = -1;  // C10: the smallest reason bit over the overlapping claims
  double ga = 0.0, gb = 0.0, arm_l = 0.0, arm_r = 0.0;  // CORNER: P3's hull and arms
  std::string cls;  // CORNER: P3's class name (empty: none)
  // The factor from the identification's units to um (note 6.1; P6 writes um): set by the
  // split's stage from the mesh's length unit; NaN until set.
  double to_um = std::numeric_limits<double>::quiet_NaN();
};

// LIST OwnerList (note 7.1 (a); P5-R22; erratum E1 and P5-R28): THE ONE OWNER LIST of the
// chip, handed whole to P4 and P6; struct of arrays in P5's order (12.2); a ragged field a
// CSR; spans in P1's kept arclength from the chain's canonical start (P1's kept node 0).
// Fields off their tiers hold -1, 0 or an empty CSR (note 18 (n)).
inline constexpr std::uint8_t kTierSectionHome = 1, kTierCornerMember = 2, kTierWindow = 3,
                              kTierContent = 4, kTierRawTruncCond = 5;
// OwnerList.flags: bits 0 S_TAPER and 1 TAPER_NB (T1 only, SectionHomes.flags bit for bit);
// bit 2 WHOLE_LOOP on every tier (the owner's span is its whole closed chain; then span_xi0
// = span_xi1 = the canonical start, and no reader takes a meaning from their equality);
// bits 3 STATION_CHECK and 4 OPEN_FACE on every tier (P5-R32 (1), P5-R33 (C2); erratum E2):
// the union of ClaimSet.flags bits 3-4 over the claims the owner holds (T1 the home's, T2
// its stretch's, T3-T5 its provenance): AN OWNER WITH BIT 3 IS RAW AS A WHOLE (never
// served, by stations or by a model); its tier and spans are unchanged. Bits 5 OFF_PLANE
// and 6 METAL_SIDE_UNDECIDED on every tier (P5-R41, R42; METAL-SIDE.md 6): the owner holds
// a span on a chain of that plan side (OFF_PLANE: T2 and T3 only, the cut families) or its
// cut found one; AN OWNER WITH BIT 5 OR 6 IS RAW AS A WHOLE and has no cut problem.
inline constexpr std::uint8_t kOwnerWholeLoop = 4, kOwnerStationCheck = 8,
                              kOwnerOpenFace = 16, kOwnerOffPlane = 32,
                              kOwnerMetalSideUndecided = 64;
static_assert(kOwnerStationCheck == kClaimStationCheck && kOwnerOpenFace == kClaimOpenFace);
// A SPAN IS ITS WHOLE LOOP (ruling P4-R43 (2)): its owner row is WHOLE_LOOP (ROW_FLAGS; the
// flag is set when any span of the row is whole) and its ends are equal, or it is the row's
// one span (ROW_SPANS spans). THE ONE READING of the flag: the owner cells' (P4), the owned
// length and stretch and the hand-over's wedge nodes (P6) call it.
inline bool WholeSpanOf(std::uint8_t row_flags, std::int64_t row_spans, double xi0,
                        double xi1)
{
  return (row_flags & kOwnerWholeLoop) != 0 && (xi0 == xi1 || row_spans == 1);
}
struct OwnerList
{
  std::vector<std::uint8_t> tier;
  std::vector<std::int64_t> owner_id;
  std::vector<std::int64_t> span_off;
  std::vector<std::int32_t> span_chain;
  std::vector<double> span_xi0, span_xi1;
  std::vector<std::int64_t> prov_off;
  std::vector<std::int32_t> prov;
  std::vector<std::int8_t> reason;
  std::vector<std::uint8_t> flags;
  std::vector<std::int64_t> entry_off;
  std::vector<std::array<std::int32_t, 8>> entry;
  std::vector<std::int64_t> band_off;
  std::vector<std::array<std::int32_t, 3>> band;
  std::vector<std::uint8_t> varying;
  std::vector<std::int64_t> facing_off;
  std::vector<std::int32_t> facing;
  std::vector<std::int64_t> region;
  std::vector<double> e_in, l_cap, diameter, arclength;
};

// X1 THE STRETCHES (note 4.1; [B13 split.py:24-55]): a maximal run of adjacent non-section
// claims of a chain that are not flagged TRUNC_COND; a whole such loop is CLOSED; on a loop
// the runs at both ends of the walk join across the start (t0 < 0 then). claims: ClaimSet
// ids in walk order.
struct Stretch
{
  std::int32_t chain = -1;
  double t0 = 0.0, t1 = 0.0;
  bool closed = false;
  std::vector<std::int32_t> claims;
};
// A maximal run of adjacent TRUNC_COND claims of one chain: ONE tier-5 raw owner (note 4.1,
// P5-R23 (4)); on a loop the runs at both ends join across the start; whole_loop when every
// claim of a loop is flagged.
struct TruncRun
{
  std::int32_t chain = -1;
  std::vector<std::int32_t> claims;
  bool whole_loop = false;
};
struct StretchSet
{
  std::vector<Stretch> stretches;    // in (chain, t0) order
  std::vector<TruncRun> trunc_runs;  // in (chain, walk) order
};
StretchSet Stretches(const ClaimSet &claims, const std::vector<SplitChain> &chains);

// X1 THE REGIONS (note 4.1): two stretches of ONE layer are linked when their polylines
// come closer than D - tau_id (C14's band); a region is a connected component, labelled
// densely in the order of its smallest stretch. The candidates come from the one query.
std::vector<std::int64_t> Regions(const std::vector<Stretch> &stretches,
                                  const std::vector<SplitChain> &chains,
                                  const SplitParams &p, const MetalInBoxFunction &metal);

// The position of a chain at reading arclength t (a loop's t taken modulo its length; an
// open chain's clipped to it), linear between kept nodes [B13 split.py:78-86].
Point3 ChainPosition(const SplitChain &chain, double t);

// The positions of a chain between reading arclengths a < b (any reals on a loop), the kept
// nodes strictly inside included, in order [B13 split.py:58-75]; ChainTimes gives their
// reading arclengths.
std::vector<double> ChainTimes(const SplitChain &chain, double a, double b);
std::vector<Point3> ChainPoints(const SplitChain &chain, double a, double b);

// The distance of two closed segments [P0, P1], [Q0, Q1]: the clamped closest-point
// solution of the reference [B13 spatial.py:81-102].
double SegmentSegmentDistance(const Point3 &P0, const Point3 &P1, const Point3 &Q0,
                              const Point3 &Q1);

// An end of a piece: its reading arclength t and, when it is a claim's end, that claim and
// its side (0 t0, 1 t1) and the turns of the loop added (t = the claim's end + turn x the
// reading length); claim -1 for an end P5 makes (an X3 cut, a sliver's midpoint, A10).
struct SplitEnd
{
  double t = 0.0;
  std::int32_t claim = -1;
  std::uint8_t side = 0;
  std::int8_t turn = 0;
  // The reading arclength the end had before a loop's turn was added to it (NaN: never
  // moved): an end moved by a turn is the same boundary as its unmoved copy, bit for bit
  // (the owner list, note 7.1 (b)).
  double base = std::numeric_limits<double>::quiet_NaN();
};
struct SplitPiece
{
  std::int32_t chain = -1;
  SplitEnd lo, hi;
};

// X3 THE CUT OF AN INTERVAL [a, b] (note 4.3; [B13 split.py:119-131]): one piece when
// b - a <= l_cap + tau_id; else j pieces of exactly l_cap from EACH end inward and the
// middle in k equal pieces. Adjacent pieces share their end bit for bit; the first starts
// at a and the last ends at b bit for bit.
std::vector<std::array<double, 2>> CutInterval(double a, double b, double l_cap,
                                               double tau_id);

// A sliver interval (<= tau_id) between anchors is never dropped [B13 split.py:218-253]: it
// joins the neighbour not separated by a claim boundary, else its two anchors become their
// midpoint; the stretch ends are kept. loop_length > 0 on a loop (claim bounds read modulo
// it).
std::vector<SplitEnd> JoinSliverIntervals(std::vector<SplitEnd> anchors,
                                          const std::vector<double> &claim_bounds,
                                          double loop_length, double tau_id);

// X3 THE CAPPED SPLIT OF ONE STRETCH (note 4.3; [B13 split.py:142-215; tiers.py:74-81]):
// anchors = its ends and every claim boundary inside it (a closed stretch of one whole-loop
// claim: P2's A10 start); each interval cut by CutInterval. Pieces in walk order.
std::vector<SplitPiece> SplitStretch(const Stretch &stretch, const SplitChain &chain,
                                     const ClaimSet &claims, const SplitParams &p);

// The diameter of a union of spans (chain, lo, hi): the largest distance of two of their
// points, the kept nodes inside included [B13 split.py:258-266].
double SpansDiameter(const std::vector<SplitPiece> &spans,
                     const std::vector<SplitChain> &chains);

// X4 (a) THE JOINS OF ONE STRETCH (note 4.4 (a); [B13 split.py:282-358]): a piece shorter
// than L_cap,win / 2 - tau_id (K5, C14's band) chooses its shorter along-chain neighbour
// (lengths within tau: no choice); it joins when the target is not short or chose it back,
// and only if the union holds the caps (arclength <= Lambda_cap + tau_id, diameter <=
// L_cap,win + tau_id). THE ONE CONFLICT, short - long - short whose triple breaks a cap
// while each pair holds them, is order-free (C4, P5-R9): the shorter short joins; within
// tau, neither. pieces: the stretch's pieces in walk order; units in the order of their
// first piece; a unit across a closed stretch's start is read in loop order (its pieces
// after the wrap moved by one turn).
std::vector<std::vector<SplitPiece>> JoinShort(const std::vector<SplitPiece> &pieces,
                                               const std::vector<SplitChain> &chains,
                                               const SplitParams &p, bool closed);

// A unit as ONE span (chain, first lo, last hi) when its pieces meet within tau_id, else
// its pieces as they are [B13 tiers.py:84-86, 133-134]; appended to out.
void AppendUnitSpans(const std::vector<SplitPiece> &unit, const SplitParams &p,
                     std::vector<SplitPiece> &out);

// X4 (b) THE MERGE OF THE UNITS OF ONE REGION, ONE ROUND (note 4.4 (b); [B13
// split.py:367-399]): the distance of two units is the distance of their arclength
// midpoints; j is a nearest of i when d(i, j) < d_merge - tau_id (C14) and d(i, j) <=
// best(i) + tau (C5); i and j merge when each is the other's UNIQUE nearest and the pair
// holds the caps (l_cap, lambda_cap). Mutual unique pairs are disjoint: the result is free
// of the iteration order. Groups in the order of their first unit; a merged group's spans
// are (i, j), i < j.
std::vector<std::vector<SplitPiece>> Merge(const std::vector<SplitPiece> &units,
                                           const std::vector<SplitChain> &chains,
                                           const SplitParams &p, double l_cap,
                                           double lambda_cap);

// X2 THE REGION TEMPLATE TEST (note 4.2; [B13 tiers.py:62-73; turn.py:17-52;
// templates.py:13-95; curve.py:626-657]).
//
// P2's members of one chain as X2 reads them (note 3.2: ChainReading.clusters' a, b and
// cls, and loop_window): the owned extents [a, b] in the reading arclength of SplitChain.q
// (a loop's a in [0, L), its b may pass L); turn 1 a TURN member, 0 a WINDOW. A member's
// index is P2's cluster index, which is P3's member id (P3n 12.1).
struct ChainMembers
{
  std::vector<double> a, b;
  std::vector<std::uint8_t> turn;
  bool loop_window = false;
};

// One run of a chain's curve in path order (base 13's CurveShape.runs with its tol =
// tau_id): a LINE between members (member -1) or a member's extent (its index; -2 a loop
// read whole as one window). The members by their start (a stable sort); a member starting
// within tol of the previous run's end starts there, and a last end within tol of the
// chain's end reaches it; on a loop the member passing L comes first, one turn back (a <
// 0), and the runs are sorted by start.
struct ReadingRun
{
  std::int32_t member = -1;
  double a = 0.0, b = 0.0;
};
std::vector<ReadingRun> ReadingRuns(const ChainMembers &members, const SplitChain &chain,
                                    double tol);

// The TURN member a region IS (turn.py:17-41): the region is ONE open stretch, the FIRST
// run of its chain whose two ends equal the stretch's within tau_id (on a loop shifted by
// -L, 0 or L) is a member's, and that member is TURN; else -1.
std::int32_t TurnMemberOf(const std::vector<Stretch> &region,
                          const std::vector<SplitChain> &chains,
                          const std::vector<ChainMembers> &members, const SplitParams &p);

// The distance of a closed segment [P0, P1] and a triangle t (its vertices x0 y0 z0 x1
// ...), exact as base 13's [B13 spatial.py:148-179]: the least of the triangle's edges
// against the segment, an end's height where its foot lies in the triangle, 0 where the
// segment crosses.
double SegmentTriangleDistance(const Point3 &P0, const Point3 &P1,
                               const std::array<double, 9> &t);

// X2's DOMAIN TEST at a_drive = K13 x R (templates.py:40-95, X2_PARTS_BLOCK False; LIST
// ItemSet holds no image, C12): the region's stretches are CLEAR when no edge item but a
// LINE or BENT part (END, C, F, W, DIEL) comes closer than a_drive to their polylines, no
// TRUNC triangle does, and every face triangle that does is a METAL face parallel to the
// sheet within tau (its vertices' heights over the first stretch's chain's sheet differ by
// at most tau). A zero sheet normal is refused by name.
bool DomainClear(const std::vector<Stretch> &region, const std::vector<SplitChain> &chains,
                 const ItemSet &items, const SplitParams &p);

// THE FACING PLANE'S GAP of a region (templates.py:13-38): the least height |h| over the
// sheet of a metal face triangle within a_drive (<=) of its stretches that is parallel to
// the sheet within tau and lies farther than tau from it; NaN when none.
double FacingGap(const std::vector<Stretch> &region, const std::vector<SplitChain> &chains,
                 const ItemSet &items, const SplitParams &p);

// THE TEST (turn.py:27-52): member = TurnMemberOf when DomainClear holds (else -1: the
// region goes to X3), facing_gap = FacingGap of a region that passes (NaN else).
struct RegionTemplate
{
  std::int32_t member = -1;
  double facing_gap = std::numeric_limits<double>::quiet_NaN();
};
RegionTemplate TemplateTest(const std::vector<Stretch> &region,
                            const std::vector<SplitChain> &chains,
                            const std::vector<ChainMembers> &members, const ItemSet &items,
                            const SplitParams &p);

// X6 THE CONTENT (note 4.5; [B13 split.py:402-433; intervals.py:10-56]). E_in of a set of
// spans = per metal sub-edge of P1's classes S, P (read as S), C, F, W the length of the
// union of its intervals inside the 3D capsules of radius r_E = K10 x R about the spans'
// polylines (sorted by start, then end), summed over sub-edges in P1's order; the
// sub-edges from ONE call of the metal query on the spans' plan box dilated by r_E, asking
// every layer whose z (layer_z, by P3-R1's id) lies within r_E of the spans' z and the
// tilted walls (-1). terms: the sub-edges summed (C14's band n_e).
struct WindowContent
{
  double e_in = 0.0;
  std::int64_t terms = 0;
};
WindowContent Content(const std::vector<SplitPiece> &spans,
                      const std::vector<SplitChain> &chains,
                      const EdgeClassification &metal_edges,
                      const std::vector<double> &layer_z, const MetalInBoxFunction &metal,
                      const SplitParams &p);

// {s in [0, L] : dist(p0 + s u, [A, B]) < r} for a unit u (base 13's capsule_interval, its
// parallel case read exactly: |u - (u.v) v|^2 == 0): {lo, hi}, empty when hi <= lo.
std::array<double, 2> CapsuleInterval(const Point3 &p0, const Point3 &u, double L,
                                      const Point3 &A, const Point3 &B, double r);

// A capped group of X4 (b) and X6 (note 4.5; [B13 split.py:436-503]): its spans, the
// L_cap,win it was merged under, E_in, tier 3 (T3_WINDOW) or 4 (T4_CONTENT), its region,
// halved (made at the halved cap), zero_claim (T4 by its zero claim alone), and its
// arclength (span lengths summed in (chain, t0) order) and diameter.
struct CappedGroup
{
  std::vector<SplitPiece> spans;
  double l_cap = 0.0, e_in = 0.0, arclength = 0.0, diameter = 0.0;
  std::uint8_t tier = kTierWindow;
  std::int64_t region = -1;
  bool halved = false, zero_claim = false;
};

// A region's pieces after X3 and X4 (a), each unit one span when it is contiguous.
struct RegionPieces
{
  std::int64_t region = -1;
  std::vector<SplitPiece> pieces;
};

// X4 (b) + X6: each region's units merged once under (L_cap,win, Lambda_cap); a group over
// the cap (E_in > E_cap + n_e tau_id, E_cap = K11 x R: C14) has each span's ZERO CLAIM [m,
// m + tau_id] at its midpoint measured: over the cap, the span is T4 alone; the other spans
// are cut ONCE into max(ceil((len - tau_id) / (L_cap,win / 2)), 1) equal parts (their ends
// shared, the span's own ends kept) and re-merged under the halved caps; a group still
// over is T4. Groups: those within the cap, then the zero-claim T4s, then the halved, in
// the order of their region and merge.
std::vector<CappedGroup> CappedGroups(const std::vector<RegionPieces> &regions,
                                      const std::vector<SplitChain> &chains,
                                      const EdgeClassification &metal_edges,
                                      const std::vector<double> &layer_z,
                                      const MetalInBoxFunction &metal,
                                      const SplitParams &p);

// THE SPLIT OF THE NON-SECTION CLAIMS (note 1.2, X1-X6 in the reference's call order [B13
// tiers.py:54-93]): the stretches and TRUNC_COND runs (X1), the regions, per region in
// label order the template test (X2: a TURN member, tier 2) or each stretch's capped cut
// (X3) and joins (X4 (a)), then the capped groups of all the other regions (X4 (b), X6).
struct SplitOutcome
{
  StretchSet stretches;
  std::vector<std::int64_t> region;  // per stretch
  std::vector<std::int64_t> t2_region;
  std::vector<RegionTemplate> t2;
  std::vector<CappedGroup> groups;
};
SplitOutcome Split(const ClaimSet &claims, const std::vector<SplitChain> &chains,
                   const std::vector<ChainMembers> &members, const ItemSet &items,
                   const EdgeClassification &metal_edges,
                   const std::vector<double> &layer_z, const MetalInBoxFunction &metal,
                   const SplitParams &p);

// identificationv2cut.cpp: X5 AND THE CORNER CUT, THE CAUSES, THE T5 RAW OWNERS AND THE ONE
// OWNER LIST (note 4.1, 4.6, 4.7, 5.3, 6.1, 7.1).
//
// THE SEAM'S CONVERSION (note 7.1 (c)): the kept arclength xi_k of each kept node (|x_{k+1}
// - x_k| summed in kept order; a loop's closing length appended, as SplitChain.q), and
// conv(t) = xi_k + (t - q_k) (xi_{k+1} - xi_k) / (q_{k+1} - q_k), k the largest with q_k <=
// t, a loop's t wrapped first into [0, L) by one addition (t < 0) or one subtraction (t >=
// L) of its reading length; t == q_k gives xi_k exactly. A t outside the chain (an open
// chain's [0, L], a loop's [-L, 2L)) throws std::invalid_argument.
std::vector<double> KeptArclength(const SplitChain &chain);
double KeptOfReading(const SplitChain &chain, const std::vector<double> &xi, double t);

// C10 (note 3.4, 10) on THE CLAIMS THE SPANS HOLD (P5-R34, P5's erratum E3): a claim is
// held when the spans cover more than tau_id of it (per span in span order, per loop turn
// k = -1, 0, 1: max(min(t1_r + kL, hi) - max(t0_r + kL, lo), 0), summed), a claim no
// longer than tau_id when a span holds its midpoint in [lo, hi); touching at a point is
// never holding. Returns the smallest reason bit of the union of their reason sets, -1
// none [B13 tiers.py:101-128]; held (when given) receives them, increasing.
std::int8_t SpansReason(const std::vector<SplitPiece> &spans, const ClaimSet &claims,
                        const std::vector<SplitChain> &chains, double tau_id,
                        std::vector<std::int32_t> *held = nullptr);
// The pieces of the corner member split.t2[i] that SpansReason reads (its region's
// stretches in stretch order, each from its first claim's start to its last claim's end):
// the owner list's T2 row and P6's wiring read one list (ruling P6-R102 G3).
std::vector<SplitPiece> CornerMemberPieces(const SplitOutcome &split, std::size_t i);

// THE ONE OWNER LIST (note 7.1; P5-R14, R22, R23 (1), (4), (8), R27, R28) and the row of
// each owner of the split in it. Rows in (layer, chain, first span's xi0) order (12.2): T1
// copied bit for bit from SectionHomes; T2 its stretch; T3 / T4 a capped group's spans; T5
// a TRUNC_COND run. AN END P3b HANDS IS COPIED, AN END P5 MAKES IS CONVERTED ONCE: a P5 end
// at a claim end takes, by claim id, the home's span end where a home starts or ends at
// that boundary, else ClaimSet's t0_k of the claim after the boundary (on a loop, for the
// claim that wraps the canonical start, the t1_k of the claim before it); only an end
// inside a claim is converted, by KeptOfReading. Spans of one owner meeting on one chain
// are one span; a span holding its whole loop is xi0 = xi1 = 0 with WHOLE_LOOP (E1; on a T1
// row: xi0 == xi1). prov: T1 the home's claims, T2 P3's member id, T3 / T4 the claims its
// spans hold (SpansReason, tau_id), T5 its run's claims; reason: C10 (-1 on T1); flags bits
// 3-4 the union of the held claims' STATION-CHECK / OPEN-FACE bits (P5-R33 (C2); T2: its
// stretches').
struct SplitOwners
{
  OwnerList list;
  std::vector<std::int64_t> home_row;   // per section home
  std::vector<std::int64_t> t2_row;     // per SplitOutcome.t2 entry
  std::vector<std::int64_t> group_row;  // per SplitOutcome.groups entry
  std::vector<std::int64_t> trunc_row;  // per StretchSet.trunc_runs entry
};
SplitOwners MakeOwnerList(const SplitOutcome &split, const ClaimSet &claims,
                          const SectionHomes &homes, const std::vector<SplitChain> &chains,
                          double tau_id);

// THE INPUTS OF A CUT (note 3.6 (b), (c), (g)): P3b's conductors and outer classes, S2's
// triangles read in place (EdgeClassification.triangle and node), the layers' z, the query.
struct CutContext
{
  const std::vector<SplitChain> &chains;
  const EdgeClassification &metal_edges;
  const DeviceConductors &conductors;
  const KeptDevice &kept;
  const std::vector<double> &layer_z;
  const MetalInBoxFunction &metal;
  const SplitParams &p;
};

// X5 THE CUT OF A SET OF SPANS (note 4.6, 5.3, 6.1; [B13 problem.py:302-353]): S = the
// spans' polylines on the own layer (the first span's chain's); the facing layer = the
// nearest other layer within MODEL_CUT_R x R in z (a tie: the lower z). ONE query: S's plan
// box dilated by r_g = (MODEL_CUT_R + K9) R, the own and facing layers, Q18's z range S's z
// +- r_g. The gathered pieces: the kept segments within r_g in plan of S (exact), own sheet
// then facing, each in (chain, k) order; then S's segments, SERVED; cond = the conductor of
// the sub-edge under each (SplitChain.seg_subedge). OWN = the conductors (>= 0) under the
// SERVED pieces (3 or more: refused_own_count); lab = 4 sheet + (OWN if cond in OWN else
// OTHER), never GROUND. JGAP: two own-sheet pieces in the cut (within MODEL_CUT_R R in plan
// of S) of different conductors (>= 0) closer than K14 R. W1: a facing piece in the cut of
// a conductor (>= 0) not in OWN (BY EDGE), else a facing-layer triangle of such a conductor
// within MODEL_CUT_R R in plan of S (BY AREA). LEAVES-DEVICE: an outer triangle of Q18's
// answer within MODEL_CUT_R R of S in 3D, handed with its class. E_in is set by
// CutProblems.
CutProblem CutOf(const std::vector<SplitPiece> &spans, const CutContext &cut);

// W1's AREA TEST (5.3 (iv)): the exact plan distance of a triangle to the polylines S (0
// when a point of S lies in it; z ignored). Also P6's preflight's test of an own-sheet face
// inside an owner's cut (ruling P6-R96 Q1).
double PlanTriangleDistance(const std::array<Point3, 3> &t,
                            const std::vector<std::vector<Point3>> &S);

// P3's member with an arm record as the corner cut reads it (note 3.3, 4.7): its chain and
// member id, the hull [ga, gb] and the class arms beyond each end (ArmRecord's mL, mR) in
// reading arclength, and the map's loop model (S the whole loop: C11).
struct CornerMember
{
  std::int32_t chain = -1, member = -1;
  double ga = 0.0, gb = 0.0, arm_l = 0.0, arm_r = 0.0;
  std::string cls;
  bool loop_model = false;
};

// THE CUT PROBLEMS (note 6.1, 7.2): one per T3 window in row order (its group's spans;
// halved and E_in from X6), then one per corner member in input order (S = [ga - arm_l, gb
// + arm_r], a loop model's the whole loop; owner the T2 row of that member, else -1);
// reason C10 over the problem's spans. No problem for T1, T2, T4 or T5 owners. NO PROBLEM
// FOR AN OWNER RAW BY ITS PLAN SIDE (P5-R41, R42): one with OwnerList.flags bit 5 or 6, or
// whose cut finds one (CutProblem.side_raw: those bits are then set on owners.list.flags);
// a corner member's cut on an UNDECIDED or OFF-PLANE chain is not formed either.
std::vector<CutProblem> CutProblems(SplitOwners &owners, const SplitOutcome &split,
                                    const std::vector<CornerMember> &corners,
                                    const ClaimSet &claims, const CutContext &cut);

}  // namespace palace::identv2::split

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SPLIT_HPP
