// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_KEYS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_KEYS_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <vector>
#include "models/identificationv2problems.hpp"
#include "models/identificationv2split.hpp"

namespace palace::identv2
{

//
// Identification v2, package P6, lane P6a, commit a1 (design note 7.5, 7.6 (a), (f);
// rulings ME-R41 (3), P6-R47 Q1, P6-R54, P6-R74, P6-R76 Q5): THE PRODUCT'S FRAME FUNCTION
// AND THE K RECORD OF A 3D OWNER. FrameF1 is rule F1 of the library builder
// (devcut/frame.py) ported once: the frame a model problem's cut is built in; KRecordOf the
// builder's box in that frame (devcut/cut.py; the plan tool's box record): the box the
// reading (7.5) places. THE K SENTENCE IS WITHDRAWN (ME-R41 (3)): every record holds the
// library's one mode count. Pure functions of their arguments (no MPI, no mfem type); the
// unit is compiled with floating-point contraction off (palace/CMakeLists.txt). Lengths in
// um.
//

// F1's constants as the builder states them (devcut/frame.py, made exact by ruling P6-R78;
// the lane's FRAME-F1X.md): the pseudo-angle's bins (centres b / 8192, edges (2 i + 1) /
// 2^14, an edge in the bin above it), the half-widths in bins of the peak's sum, of the
// share's and first mean's window and of the second mean's window, the share's inverse (an
// axis iff 5 x the window's length >= the length) and the description's snap (R).
inline constexpr std::int64_t kFrameBins = 8192, kFramePeakHalf = 1, kFrameShareHalf = 8,
                              kFrameMeanHalf = 7;
inline constexpr double kFrameShareInv = 5.0, kFrameDescriptionSnapR = 1e-3;
// THE INPUT DOMAIN of the frame and the box (FRAME-F1X 1; frame.py DOMAIN_UM, um): a
// coordinate 0 or of magnitude in [lo, hi], R in it; refused FRAME-DOMAIN outside.
inline constexpr double kFrameDomainLoUm = 1e-100, kFrameDomainHiUm = 1e100;

// The builder's box (devcut/cut.py; constants rows 4a, 37): the plan margin about the claim
// MODEL_CUT_R = 3 R + 2.68 um, the builder's largest wall move w (um, B2r: 19 moves of 0.1
// um) and the snap of the claim's frame coordinates (devcut/localdev.py SNAP_UM, um).
inline constexpr double kCutPadUm = 2.68, kWallMovesUm = 1.9, kFrameSnapUm = 1e-6;

// THE ONE MODE COUNT of every stored model (ruling ME-R41 (3)) and its cause: a record's K
// is 160 and its cause UNDECIDED (P6-R54 (A), P6-R74).
inline constexpr std::uint8_t kOneModeCount = 160;

// THE CAUSE CODE OF THE FILES (the one place of the mapping, ruling P6-R76): the readers of
// the preflight (keys/problem3d.py K_CAUSES) and of the station record
// (sections2d/stations.py K_CAUSES) number NONE 0, JUNCTION-GAP 1, OTHER-PLANE-METAL 2,
// BOTH 3, UNDECIDED 4; S0's KCause has no BOTH (UNDECIDED = 3 there). The owed one-word
// commit (MINORS-OWED row 76) joins the two.
std::uint8_t FileKCause(KCause cause);

// CR-SUM (FRAME-F1X 0): the correctly rounded value (nearest, ties to even) of the EXACT
// sum of the finite terms xs: one bit pattern in any order (Shewchuk's partials with
// CPython's half-even correction, as devcut/frame.py crsum writes it; every sum of the
// frame).
double CrSum(const std::vector<double> &xs);

// THE LAYOUT AXES (frame.layout_axes; FRAME-F1X 1-7 (a)): of the pieces (ab_um: per piece
// x0, y0, x1, y1) each direction folded by an exact quarter turn and binned by its
// pseudo-angle; at every peak of the largest 3-bin weight sum whose window holds a fifth of
// the length, the normalised length-weighted sum of the unit directions, twice: the
// distinct axes (folded unit vectors), none when no peak holds the share. Only correctly
// rounded operations; every sum the correctly rounded exact sum (CR-SUM): the same bits as
// the builder's on any host.
std::vector<std::array<double, 2>> LayoutAxes(std::span<const double> ab_um);

// THE EIGHT CANDIDATE FRAMES (frame.candidate_frames): row-major M (rows e1, e2) of the
// square symmetry about the layout axis (rows (ex, ey), (-ey, ex)), or about the chord
// frame (its det +1 reading) without one: the base turned by k x 90 deg, k = 0..3 (exact),
// each followed by its mirror (e1 negated).
std::array<std::array<double, 4>, 8>
CandidateFrames(const std::optional<std::array<double, 2>> &axis,
                const std::array<double, 4> &chord);

// RULE F1 (frame.choose_frame): of the eight candidates about each layout axis (or the
// chord frame) the one whose canonical description (the pieces in that frame, in R,
// reversed under a reflection, snapped half to even to 1e-3 R, sorted as (label, a_x, a_y,
// b_x, b_y)) is smallest, the first of equals; of several axes the one of the smallest such
// description, then of the smallest pseudo-angle (FRAME-F1X 7 (a): the one named exception
// of the eight plane images; the bins are mirror-exact, PseudoBin). No piece with a
// direction, or none holding the share: the chord frame. std::domain_error FRAME-DOMAIN
// outside the input domain (the pieces, O, the chord's entries; R: kFrameDomainLoUm ..).
struct FrameChoice
{
  std::array<double, 4> M = {};
  int candidate = -1;
  int ties = 0;  // the other candidates of an equal description
  bool layout_axis = false;
  std::array<double, 2> axis = {};  // the folded unit axis taken (when layout_axis)
  int axes = 0;                     // the distinct layout axes (several: equal peaks)
};
FrameChoice FrameF1(std::span<const double> ab_um, std::span<const std::uint8_t> lab,
                    const std::array<double, 2> &O, const std::array<double, 4> &chord,
                    double R_um);

// THE K RECORD (note 7.6 (a); P6-R76 Q5): the claim's box in the frame (O, M) from the ends
// of S's segments (um, device plan) mapped into the frame and snapped to kFrameSnapUm (a
// segment of length 1e-9 um or less skipped), grown on every side by g = 3 R + 2.68 um and
// then w; UNCLIPPED (a cut leaving the device is re-framed by the builder alone); the four
// corners in S0's stated order; K = kOneModeCount, cause UNDECIDED. Throws
// std::invalid_argument when S holds no such segment, std::domain_error FRAME-DOMAIN for an
// input outside the domain (S's nodes, O; R). frame.k_box is its Python twin.
KRecord KRecordOf(const std::vector<std::vector<std::array<double, 2>>> &S_um,
                  const std::array<double, 2> &O, const std::array<double, 4> &M,
                  double R_um);
// THE SHEET A PROBE READS (note 3.4; P2-R31): every kept segment of the chains of one layer
// (identification units; per chain in its kept order, a loop's closing segment last; one of
// length 0 dropped, as the reference's Layout), the conductor of the metal sub-edge under
// it (-1 none) and its chain's metal side (+1: n_metal0 on the left of the first segment,
// else -1); a tree of bounding boxes over the segments for the nearest-edge query (exact: a
// subtree is skipped only when its box lies beyond the tie bound): node 0 the root, a
// leaf's segments order[lo, hi), at most kSheetLeaf of them, an inner node's box its
// children's.
inline constexpr std::int32_t kSheetLeaf = 8;
struct PlanSheetNode
{
  std::array<double, 4> box = {};  // x_min, y_min, x_max, y_max
  std::int32_t lo = 0, hi = 0, left = -1, right = -1;
};
struct PlanSheet
{
  double z = 0.0;
  std::vector<std::array<double, 4>> seg;  // x0, y0, x1, y1
  std::vector<std::int32_t> cond;
  std::vector<std::int8_t> side;
  std::vector<PlanSheetNode> tree;
  std::vector<std::int32_t> order;
};
PlanSheet SheetOf(const std::vector<split::SplitChain> &chains,
                  const std::vector<std::int32_t> &conductor_of_subedge, std::int32_t layer,
                  double z);
// A PROBE ON A SHEET (base 13's Layout.occupancy with P2-R31; ruling P6-R81): d the
// distance to the nearest segment; the segments TIED with it, d <= d_min (1 + 1e-9) + 1e-12
// R; on the metal iff the correctly rounded sum (CR-SUM: its sign is the exact sum's) over
// the tied segments of their signed offsets (cross product over length, times the chain's
// side) is positive (the vertex's pseudo-normal); cond the conductor of the first nearest
// segment in the sheet's order when on the metal, else -1. A sheet without a segment: d =
// +inf.
struct ProbeRead
{
  double d = 0.0;
  bool metal = false;
  std::int32_t cond = -1;
};
ProbeRead ReadProbe(const PlanSheet &sheet, const std::array<double, 2> &x, double R);
// A CUT WITHOUT A PROBLEM, by cause (counted, never a stop): OWN-COUNT (P5's
// refused_own_count), LOOP-KIND (a loop model: no kind holds it, ruling P6-R81 case 0),
// S-DEGENERATE (S holds no segment longer than 1e-9 R, or a corner's chord is 0), DOMAIN
// (a reading coordinate above 2^100 R or not finite: CheckProblem3D's input domain, the
// plan's 'domain'; one below 2^-100 R is written +0.0, ruling P6-R89).
enum class ProblemCause : std::uint8_t
{
  kFormed = 0,
  kOwnCount = 1,
  kLoopKind = 2,
  kDegenerateS = 3,
  kDomain = 4
};
// What a problem needs beside its cut: the kind's code (a window's 3, P6-R76 Q3), a
// corner's loop_model and O (CornerOrigin), the profile, the sheets (own; facing when cp.zf
// is set), R in identification units and R_um, the matching radius in um AS THE PROCESS
// PROFILE STATES IT (ruling P6-R93: the caller's literal, never formed by an arithmetic;
// the um of the K record, the frame and cut_R are its), within 1e-9 of R x cp.to_um.
struct ProblemInputs
{
  std::uint8_t kind = 3;
  bool loop_model = false;
  std::array<double, 2> corner_O = {};
  std::array<double, 5> profile = {};
  const PlanSheet *own = nullptr, *facing = nullptr;
  double R = 0.0, R_um = 0.0;
};
// A corner's O (note 3.3; the reference's member row xy): its chain at (ga + gb) / 2, plan.
std::array<double, 2> CornerOrigin(const split::SplitChain &chain,
                                   const split::CornerMember &member);
// THE 3D PROBLEM OF A CUT (note 3.1-3.4; base 13's problem.Problem): P5's fields as handed
// (lab, cond, own; dz_R, NaN without a facing sheet); pieces of length <= 1e-9 R dropped;
// per piece maxdepth = cut_R - d(piece, S) / R (the plan distance, 0 where they cross),
// cut_R = 3 + 2.68 / R_um. THE READINGS (3.3): a corner's (e1 the unit chord of S, then
// mirrored) about its O; a window's about the length-weighted centroid of S's segments, per
// axis the frames of e1 and e2 with both signs (e2 = e1 turned by +90 deg), the axis the
// in-plane second moment's principal one and, when that moment is isotropic (2 r <= 1e-6 x
// max(|w2|, 1e-300)), every segment's direction not parallel to one before (| |cos| - 1 | >
// 1e-9); frames equal after rounding to 1e-9 dropped. Per reading the pieces and S in the
// frame in R (reversed under a reflection), the 25 probes' occupancy, edge distance (R) and
// conductor per sheet. The K record: KRecordOf about reading 0's O with FrameF1's frame
// (chord: reading 0's M). Every sum of the window's centroid and moment CR-SUM; the axis v
// = (w2 - syy, sxy) or (sxy, w2 - sxx), the longer (the first of equals), normalised; (1,
// 0) when both are 0. O in um.
ProblemCause ProblemOf(const split::CutProblem &cp, const ProblemInputs &in,
                       Problem3D &out);
// A READING's COORDINATE (R) AS WRITTEN (P6-R89 (b)): a non-zero value of magnitude below
// 2^-100 (below the input domain: the round-off of a design's cos / sin) is +0.0, of either
// sign; any other value, 2^-100 itself among them, is itself.
double FlushBelowDomain(double v);
// The pieces of a cut ProblemOf keeps (longer than 1e-9 R; R in identification units), by
// their index in P5's order: the problem's k_lab rows, and the preflight's d_ab rows.
std::vector<std::size_t> KeptPieces(const split::CutProblem &cp, double R);
// THE SUBSTRATE SIDE OF AN OWNER'S SHEET (P6-R25 as changed by P6-R82: a local fact of the
// owner's problem), read on the sheet's faces inside the owner's cut: each by its winding
// normal's z sign (the normal points out of element[0]) and the materials of its volumes
// (m1 < 0: one volume). A face of one volume is skipped and counted; of two, its word is
// the side of the larger permittivity (LowerSide on the sorted principal values; equal or
// crossing values: none). The side: +1 (above) or -1 (below) when every face of two volumes
// says it; 0 (SHEET-SIDE: the owner RAW, counted) when they disagree, one says none, or no
// face has two volumes.
struct SheetFace
{
  std::int8_t nz = 0;  // +1 the normal up, -1 down
  int m0 = -1, m1 = -1;
};
struct SheetSideRead
{
  int side = 0;
  std::int64_t below = 0, above = 0, none = 0, one_volume = 0;  // the faces by their word
};
SheetSideRead SheetSideOf(std::span<const SheetFace> faces,
                          const std::function<std::array<double, 3>(int)> &permittivity);
// THE TWO SIDES OF A CRACK (ruling P6-R104; a mesh cracked along its metal by
// Model.CrackInternalBoundaryElements): the gathered metal copies of ONE kept triangle.
// Exactly two copies, each of one volume (m1 < 0), with opposite normals along z, are the
// crack's two sides and become ONE face of two volumes: nz +1, m0 the volume of the copy
// whose outward normal points up (its volume lies below), m1 the other copy's. Any other
// set of copies is returned as it is (one-volume copies are then skipped by SheetSideOf).
// joined: whether the two were joined.
std::vector<SheetFace> JoinCrackCopies(std::span<const SheetFace> copies, bool &joined);
// A 3D OWNER'S CUT FORMED OR LEFT RAW (note 8.1; P5-R33, P6-R35, P6-R81, P6-R82), counted
// by its first cause: STATION-CHECK (the owner's OwnerList.flags bit 3, ClaimSet's
// kClaimStationCheck by P5-R33: RAW as a whole, no problem, no lookup; of those, OPEN-FACE
// (bit 4) counted beside), then ProblemOf's causes (OWN-COUNT, LOOP-KIND, S-DEGENERATE,
// DOMAIN), then SHEET-SIDE (SheetSideOf on the own sheet's faces inside the cut). Nothing
// here stops a run.
enum class OwnerOutcome : std::uint8_t
{
  kFormed = 0,
  kStationCheck = 1,
  kOwnCount = 2,
  kLoopKind = 3,
  kDegenerateS = 4,
  kDomain = 5,
  kSheetSide = 6
};
struct OwnerCounts
{
  std::array<std::int64_t, 7> outcome = {};  // by OwnerOutcome
  std::int64_t open_face = 0;
};
OwnerOutcome FormOwnerProblem(const split::CutProblem &cp, std::uint8_t owner_flags,
                              const ProblemInputs &in, std::span<const SheetFace> faces,
                              const std::function<std::array<double, 3>(int)> &permittivity,
                              Problem3D &out, SheetSideRead &side, OwnerCounts &counts);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_KEYS_HPP
