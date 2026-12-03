// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_STATEMENT_CONSTANTS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_STATEMENT_CONSTANTS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace palace::identv2
{

//
// THE CONSTANTS OF THE CLASS STATEMENT (package P2, design note 5): one table, one value
// each, as the pinned statement of round 19h holds them (classify_r6_h.P_DEFAULT, then
// classify_r10a_h.P_DEFAULT and its module constants). Lengths in R unless named; angles in
// degrees unless named. No configuration key reads them; a measurement that moves one is an
// edit here and a test update (the constants json of the unit tests is the file's own).
//

// A vertex tail row of P_DEFAULT['tail'] [10ah:97]: the tail beyond the owned end (R), the
// measured angle (deg; for F2 the fillet radius in R), and convex (1), concave (0), none
// (-1).
struct TailRow
{
  std::string_view name;
  double length;
  double angle;
  int convex;
};

// P_DEFAULT of the pinned files: classify_r6_h.py:30-33 (r6h), then
// classify_r10a_h.py:86-97 (10ah); the json key in brackets where the member's name
// differs. FIVE FIELDS ARE CODED AT THEIR DEFAULTS ONLY (ruling P2-R42 (3)): no line of the
// stage reads g_join, joint_on_arc, cell, st_uniform or sec_density; its code is the pinned
// statement's at g_join 0, joint_on_arc false, cell true, st_uniform true and sec_density
// 'cut' (the constants' unit case holds them at those values).
struct StatementDefaults
{
  // r6h:30-33.
  double ell = 2.0;           // ell (= ell_C): the concentration's scale
  double ell_S = 2.0;         // ell_S: the section smoothing's scale
  double ell_L = 0.125;       // ell_L: the fine arc-length scale
  double c_hi = 1.4;          // c_hi (deg): a CORE where C > c_hi
  double c_lo = 0.7;          // c_lo (deg): a RUN where C > c_lo
  double band = 0.25;         // band: the seam band, a fraction of a reach
  double g_merge = 1.5;       // g_merge: two weak sub-clusters' reach
  double L_max = 8.0;         // L_max: S-LMAX beyond it
  double Theta_max = 200.0;   // Theta_max (deg): S-THMAX beyond it
  double mix_max = 0.25;      // mix_max: S-MIX beyond it
  double P_c = 8.0;           // P_c: LOOP_WINDOW at a perimeter at most this
  double D = 2.0;             // D: the member context's reach (not the fold section's)
  double rec_cap = 60.0;      // rec_cap (deg): the MC1 record's cap
  double S_chord = 3.0;       // S_chord
  double tau_id = 1e-4;       // tau_id (= tau_P1): _prep's node drop
  double g_join = 0.0;        // g_join
  int n_sub_max = 3;          // n_sub_max: S-NSUB beyond it
  double L_cap = 12.0;        // L_cap (= L_cap,mem): S-LCAP beyond it
  double Theta_merge = 30.0;  // Theta_merge (deg): a STRONG sub-cluster at |Theta| >= it
  double phi_corner = 40.0;   // phi_corner (deg): a VERTEX where sign x Phi_V >= it
  // 10ah:86-89.
  double ell_V = 0.125;        // ell_V (= h_V): Phi_V's kernel width
  double dev_max = 0.05;       // dev_max: S-DEV beyond it (template_dev, R)
  double sigma_stable = 0.04;  // sigma_stable: the record's stable sagitta
  double rec_lo = 0.5;         // rec_lo: COARSE where a sagitta > rec_lo x sigma_stable
  double coarse_reach = 3.0;   // coarse_reach: x ell, + edge (10ah:1326: 6.25 R)
  double s_dev = 18.5;         // s_dev (% per R): the worst type's
  double g_strong = 8.0;       // g_strong: a STRONG sub-cluster's reach
  double vtx_reach = 1.0;      // vtx_reach
  bool joint_on_arc = false;   // joint_on_arc: a measurement option (only False ported)
  double phi_vertex = 20.0;    // phi_vertex (deg): the node groups' lower angle
  double d_chain = 2.0;        // d_chain: an ISOLATED group's distance
  double node_max = 1.0;       // node_max
  std::array<double, 3> s_dev_type = {6.5, 18.5, 13.5};  // s_dev_type SA, MS, MA (% per R)
  bool closing = true;                   // closing: a measurement option (only True ported)
  std::string_view sec_density = "cut";  // sec_density: a measurement option (only 'cut')
  bool cell = true;                      // cell: a measurement option (only True ported)
  bool st_uniform = true;  // st_uniform: a measurement option (only True ported)
  // 10ah:97, P_DEFAULT['tail'] in the file's order (tail_class reads the V rows in it).
  std::array<TailRow, 4> tail = {
      TailRow{"V90x", 7.0, 90.0, 1}, TailRow{"V45x", 6.0, 45.0, 1},
      TailRow{"V90c", 12.0, 90.0, 0}, TailRow{"F2", 1.0, 2.0, -1}};
};

inline constexpr StatementDefaults kStatementDefaults{};

// The module constants of the pinned files and the guard.
inline constexpr double kRStatementUm = 1.9;  // R (um) [r6h:29; guard_r19h R]
inline constexpr double kPhiTieDeg = 1e-9;    // PHI_TIE_DEG [10ah:99]
inline constexpr double kNodeNoiseUm = 1e-3;  // NODE_NOISE_UM (um) [10ah:102]
inline constexpr double kPhiNoise =
    2 * 1e-3 / (0.125 * 1.9);                   // PHI_NOISE (rad) [10ah:1053]
inline constexpr double kCollapseH = 1.9 / 32;  // collapse's h = R / 32 (um) [10ah:201]
inline constexpr double kReadEdge = 0.25;       // read()'s p.get('edge', 0.25) [10ah:1326]
inline constexpr double kGuardUlps = 4096.0;    // gL = 4096 eps (X + R) [guard_r19h begin]
inline constexpr double kGuardAngleScaleUm = 1.9 / 8.0;  // ELL_A = R / 8 (um) [guard_r19h]
inline constexpr std::size_t kArcTableRows =
    61;  // _LA, _LR: 0 then geomspace(0.01, 12, 60) [10ah:421]
// The profile line of version 1 (P2-R2; design note 8.4): |R_um / 1.9 - 1| <= this
// (base 12 params.py SC_UNIT).
inline constexpr double kProfileUnitTolerance = 1e-12;
// The layer rule's single-linkage reach of plane heights (ruling P3-R1 (b): the page's 0.5
// um, in statement units).
inline constexpr double kLayerLinkUm = 0.5;

// The mask bits of a point's reading: r6's twelve seams [r6h:427-428] and 10a's three
// [10ah:105], in the order of their values.
struct SeamBit
{
  std::string_view name;
  std::uint32_t bit;
};
inline constexpr std::array<SeamBit, 15> kSeamBits = {
    SeamBit{"S-CONC", 1},   SeamBit{"S-EDGE", 2},   SeamBit{"S-MERGE", 4},
    SeamBit{"S-JOIN", 8},   SeamBit{"S-LMAX", 16},  SeamBit{"S-THMAX", 32},
    SeamBit{"S-MIX", 64},   SeamBit{"S-NSUB", 128}, SeamBit{"S-LCAP", 256},
    SeamBit{"S-LOOP", 512}, SeamBit{"S-ALL", 1024}, SeamBit{"S-CORNER", 2048},
    SeamBit{"S-VTX", 4096}, SeamBit{"S-DEV", 8192}, SeamBit{"S-FOLD", 16384}};
enum SeamMask : std::uint32_t
{
  kSeamConc = 1,
  kSeamEdge = 2,
  kSeamMerge = 4,
  kSeamJoin = 8,
  kSeamLMax = 16,
  kSeamThMax = 32,
  kSeamMix = 64,
  kSeamNSub = 128,
  kSeamLCap = 256,
  kSeamLoop = 512,
  kSeamAll = 1024,
  kSeamCorner = 2048,
  kSeamVtx = 4096,
  kSeamDev = 8192,
  kSeamFold = 16384
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_STATEMENT_CONSTANTS_HPP
