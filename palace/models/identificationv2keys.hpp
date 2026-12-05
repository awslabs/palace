// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_KEYS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_KEYS_HPP

#include <array>
#include <cstdint>
#include <optional>
#include <span>
#include <vector>
#include "models/identificationv2problems.hpp"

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
// description, then of the smallest pseudo-angle (FRAME-F1X 7 (a): a named exception of
// the eight plane images; 7 (f): a direction exactly on a bin edge, the other).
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
// std::invalid_argument when S holds no such segment.
KRecord KRecordOf(const std::vector<std::vector<std::array<double, 2>>> &S_um,
                  const std::array<double, 2> &O, const std::array<double, 4> &M,
                  double R_um);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_KEYS_HPP
