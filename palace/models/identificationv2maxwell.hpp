// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2application.hpp"

namespace palace::identv2
{

//
// THE ARRAY CORE OF THE MAXWELL FEED (package P7, commit p7-8a; the Maxwell part's design
// note 2.2, 2.4-2.6, 2.9, 7.1, 16; rulings P7M-R4..R6): a stored P1 wall's edge integrals
// of an eigenmode or driven field (both parts) fitted by the least-squares vertex potential
// in the Whitney edge mass, and the records read from it. Arrays in and out: no mesh, no
// file, no load into the electrostatic core. Compiled with contraction off.
//

// The stored sheet flag of a wall vertex (the schema page's 'sheet', one byte a vertex):
// free, a SHEET contact (within 1e-6 um of a sheet plane, z0 or zf) or a FAR-FACE contact.
inline constexpr std::uint8_t kWallVertexFree = 0;
inline constexpr std::uint8_t kWallVertexSheet = 1;
inline constexpr std::uint8_t kWallVertexFarFace = 2;

// THE WALL FACTOR (C-M3): the Cholesky factor L of the wall stiffness K = D^T M1 D with one
// root a component removed, in a reverse Cuthill-McKee order (ties by vertex id), stored by
// its envelope: row i of L holds the columns first[i] .. i, at values[row_start[i] ..].
// order[i] = the vertex at position i; position[v] = its position, -1 on a root.
struct WallFactor
{
  std::vector<int> order;
  std::vector<int> position;
  std::vector<int> first;
  std::vector<std::size_t> row_start;
  std::vector<double> values;
};

// WHICH CONTACTS ANCHOR A WALL COMPONENT (rulings P7M-R14, R15, R21; SCH-R29; the question
// P7M-R13). A component of group 0 holds a SHEET contact of group 0; the ANCHORING groups
// are those with a SHEET contact on a component of group 0 (kSheet), or with a SHEET or a
// FAR-FACE contact on one (kSheetOrFarFace: the far-face clause, p7-8a's reading made
// order-free); a component is ANCHORED when it holds a SHEET contact of an anchoring group
// (one step, not transitive; no component singled out by its number). THE SETTING OF RECORD
// IS kSheetOrFarFace (ruling P7M-R22, set in commit MX2b with the run's guard on the feet:
// ruling WM-R5 Q2); kSheet stays for the tests.
enum class MaxwellAnchor
{
  kSheet,
  kSheetOrFarFace
};
inline constexpr MaxwellAnchor kMaxwellAnchor = MaxwellAnchor::kSheetOrFarFace;

// What the Maxwell load makes of a 3D entry (design note 2.2 (a), 2.5, 2.10's first row),
// once per entry: its edges (a < b, in lexicographic order: the stored edge order), each
// edge's owner triangle (the lowest stored triangle id holding it, C-M1), per triangle its
// three edges (v0 v1, v1 v2, v2 v0), their signs (+1 where the local sense is a -> b) and
// the local Whitney edge mass (9 values, signs applied), the components (numbered by their
// lowest vertex id) with one root each (its lowest-id SHEET vertex of group 0, else of any
// group), every group's SHEET contacts (vertex ids ascending), per component the group that
// fixes its offset (0 on a component of group 0; else its lowest anchoring group), the
// gauge component (the one holding the wall's lowest-id group-0 SHEET vertex), R2.3's
// normal segments in vertex order (a FAR-FACE vertex of a (component, group) with no SHEET
// contact, and its foot on the nearer sheet plane), the factor and the median form's
// weights (p7-8d). Refused (reason STAMP, rulings P7M-R5, R14, R15, R19): NO-SHEET-CONTACT,
// a component with no SHEET contact; NO-SHARED-GROUP, a component not anchored (an entry
// with no SHEET contact of group 0 anchors none); DUPLICATE-TRIANGLE, NON-MANIFOLD-EDGE
// (an edge held by three triangles or more), ORPHAN-VERTEX (in no triangle). The entry has
// passed the reader's and the electrostatic load's checks: a group with no contact on the
// wall (the reader's NO-CONTACT) is a contract violation (std::invalid_argument).
struct MaxwellWall
{
  bool accepted = false;
  std::string refusal;
  MaxwellAnchor anchor = kMaxwellAnchor;
  std::vector<int> edges;
  std::vector<int> edge_owner;
  std::vector<int> triangle_edges;
  std::vector<double> triangle_signs;
  std::vector<double> whitney;
  std::vector<int> component, root, offset_group;
  int gauge_component = -1;
  std::vector<std::vector<int>> sheet_contacts;
  std::vector<int> segment_vertex;
  std::vector<double> segment_foot;
  WallFactor factor;
  std::vector<double> median_weights;
};

// THE MAXWELL LOAD of a 3D entry: `sheet` = the stored flag per vertex, `sheet_planes` =
// the entry's sheet planes (z0, and zf where it has a facing sheet) for R2.3's feet. The
// wall's sizes, indices and coordinates are checked here as far as this load reads them
// (its rows and responses are the electrostatic load's, PrepareStoredEntry); a wall that
// fails them, a degenerate triangle or a flag that disagrees with the groups is refused
// too. `anchor` = which contacts anchor (kMaxwellAnchor; the other setting for its tests).
// `far_off` (empty, or one flag a vertex; commit MX2b, ruling WM-R5 Q2; WM-R13): a
// contact flagged 1 is read as free by the anchors, the pools and the segments: a FAR-FACE
// vertex is no anchor and has no R2.3 segment (the run found its foot off the device's
// metal, or beyond the metal thickness from its plane), a SHEET vertex (of a CONTACT-SLIVER
// piece) is out of its group's pool and anchors nothing; its group and every other check
// are as without the flag. Another size is a contract violation (std::invalid_argument).
MaxwellWall PrepareMaxwellWall(const StoredEntry &entry,
                               std::span<const std::uint8_t> sheet,
                               std::span<const double> sheet_planes,
                               MaxwellAnchor anchor = kMaxwellAnchor,
                               std::span<const std::uint8_t> far_off = {});

// K x = D^T (M1 (D x)), one value per vertex (every vertex, roots included).
std::vector<double> WallStiffnessProduct(const MaxwellWall &wall,
                                         std::span<const double> x);

// x = K^-1 b by the factor: one forward and one back substitution; 0 on every root.
std::vector<double> SolveWallFactor(const WallFactor &factor, std::span<const double> b);

// One partial of a segment's line integral (design note 2.4): the sum a holder made of the
// intervals it holds, from its lowest parameter t on, both field parts.
struct SegmentPartial
{
  int segment = 0;
  double t_low = 0.0;
  double re = 0.0, im = 0.0;
};

// Each segment's integral, both parts: its partials added in the order of their lowest t
// (ties by value), so the sum does not depend on their arrival (design note 2.4, 8.2).
void AssembleSegmentIntegrals(std::size_t segments,
                              std::span<const SegmentPartial> partials,
                              std::vector<double> &re, std::vector<double> &im);

// What one field (both parts) reads on a prepared wall (design note 2.5, 2.6, 2.9, 7.1).
// phi: per part, every vertex; THE GAUGE: phi = 0 at the wall's lowest-id group-0 SHEET
// vertex (the root of the gauge component); every other component of group 0 offset so
// that its group-0 SHEET mean is the gauge component's (V_ref). V: per part and group, THE
// POOLED MEAN of phi over the group's SHEET contacts on the components of group 0 (with
// kSheetOrFarFace, else of phi - s over R2.3's feet on them); then every other (anchored)
// component is offset by its lowest anchoring group, so that a group's potential comes from
// a second anchored component only when no component of group 0 gives it: the pooled mean
// over its SHEET contacts on those components, else over R2.3's feet anywhere; a group's
// SHEET contacts on every component enter the spread and the reading. spread:
// per group, hypot(ptp Re, ptp Im) of phi over its SHEET contacts over the field's A_max
// (every entry, P7M-R19). r: ||D phi + e||_M1 / ||e||_M1 over the edges with both ends
// free, the parts by their energy weights (W-M10), each part's beside. closure: per part
// ||D1 e|| / || |D1| |e| || over the triangles with three free vertices. gram: e_r^T M1
// e_r, e_r^T M1 e_i, e_i^T M1 e_i on r's edges; imaginary_share = lambda_min / (lambda_min
// + lambda_max) of it (P7M-R4). reading: max over groups and their SHEET contacts of |phi_c
// - V_k|; A_e = max_k |V_k - V_ref|; ratio = reading / A_max (P7M-R6; nothing acts on it
// here). has_reading: A_max > 0; A_max = 0 (all the field's conductors at one potential):
// NO READING, the ratio and the spreads 0 (the caller prints it; no refusal; P7M-R19).
struct MaxwellFieldRead
{
  std::vector<double> phi[2];
  std::vector<double> V[2];
  std::vector<double> spread;
  double r = 0.0, r_part[2] = {0.0, 0.0}, closure[2] = {0.0, 0.0};
  double gram[3] = {0.0, 0.0, 0.0}, imaginary_share = 0.0;
  double reading = 0.0, entry_amplitude = 0.0, ratio = 0.0;
  bool has_reading = false;
};

// THE FIELD READ: e = the edge integrals in the stored edge order and s = R2.3's segment
// integrals (vertex -> foot), both in the sense of the line (E.dl), both parts; A_max = the
// field's largest conductor potential difference (an input: its maximum over ranks is the
// caller's; 0: no reading). phi solves K phi = -D^T M1 e by the factor, one
// part after the other. Throws on a refused wall or a size mismatch.
MaxwellFieldRead ReadMaxwellField(const StoredEntry &entry, const MaxwellWall &wall,
                                  std::span<const double> e_re,
                                  std::span<const double> e_im,
                                  std::span<const double> s_re,
                                  std::span<const double> s_im, double field_amplitude);

//
// THE MEDIAN FORM (commit p7-8d; ruling P7M-R1; design note 2.2 (c), 3.3): the
// electrostatic 7-point rule (Dunavant degree 5, P7-R11) fed by the potential continued
// along the medians. Median k of a triangle runs from vertex k to its a-orbit rule point;
// its segment parameter s (0 at v_k, 1 at a_k) holds two stations, the b-orbit point and
// the centroid, which cut it into three stretches (v_k -> b_k, b_k -> centroid, centroid ->
// a_k). The potential at a rule point = phi(v_k) - the field's integral along the median up
// to it (the centroid the mean of its three medians), so b_i = (M~ phi)_i - SUM over the
// held intervals of I W_i.
//

// The rule: the a- and b-orbit points' barycentric weight at their own vertex, A, B = (9
// -/+ 2 sqrt 15) / 21, and the weights wA, wB = (155 +/- sqrt 15) / 1200, w0 = 9 / 40: the
// closed forms rounded to binary64 (17 digits; ruling P7M-R18 (2)).
inline constexpr double kRuleOrbitA = 0.059715871789769823,
                        kRuleOrbitB = 0.79742698535308731;
inline constexpr double kRuleWeightA = 0.13239415278850619,
                        kRuleWeightB = 0.12593918054482714,
                        kRuleWeightCentroid = 9.0 / 40.0;

// The stations in the segment parameter s: b_k at (1 - B) / (1 - A), the centroid at
// (2 / 3) / (1 - A).
inline constexpr double kMedianStationB = (1.0 - kRuleOrbitB) / (1.0 - kRuleOrbitA);
inline constexpr double kMedianStationCentroid = (2.0 / 3.0) / (1.0 - kRuleOrbitA);

// THE STATION SPLIT: the stretch (0, 1, 2) of a median interval, by its midpoint s.
int MedianStretch(double s);

// THE WEIGHTS AT LOAD (made by PrepareMaxwellWall into MaxwellWall::median_weights): per
// triangle, median k, stretch j and vertex i, W = |T| x the sum of w_q l_i(x_q) over the
// rule points of median k at or beyond stretch j's end (the centroid at w_0 / 3 on each
// median; 27 a triangle, (k, j, i) row-major). M~_ik = W(k, 0, i): every point of median k
// lies beyond v_k.
std::vector<double> MedianWeights(const StoredEntry &entry);

// One held median interval's integral of E.dl along the median (both parts).
struct MedianPartial
{
  int triangle = 0, median = 0, stretch = 0;
  double re = 0.0, im = 0.0;
};

// THE LOADS OF A TRIANGLE (what a cell rank sends, 3 complex loads, design note 3.3 (c)):
// -SUM over its held intervals of I W(k, j, i), the intervals in the order of (median,
// stretch, value): load[i] (Re), load[3 + i] (Im). Throws on another triangle's interval.
std::vector<double> TriangleMedianLoads(const MaxwellWall &wall, int triangle,
                                        std::span<const MedianPartial> partials);

// A triangle's loads as received by the owner (one per cell rank that held a piece of it).
struct TriangleMedianLoad
{
  int triangle = 0;
  double load[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
};

// THE OWNER'S LOAD of the median form, per part and vertex: triangle by triangle in the
// stored order, (M~ phi)_i (phi of the field read, contacts included) and then the
// triangle's received loads (ordered by their values: no arrival order is read). The input
// b of the electrostatic core's ProjectWallLoad, with the field read's V as the group
// potentials.
void MedianLoad(const StoredEntry &entry, const MaxwellWall &wall,
                const MaxwellFieldRead &read, std::span<const TriangleMedianLoad> loads,
                std::vector<double> b[2]);

// The energies per type of a member served by the entry, both parts: a_r^T Q a_r + a_i^T Q
// a_i per owned slot (Q real symmetric: no cross term; design note 2.7), in
// OwnedSlotEnergies' order.
std::vector<TypeEnergy> MaxwellSlotEnergies(const StoredEntry &entry,
                                            std::span<const double> a_re,
                                            std::span<const double> a_im,
                                            std::span<const int> owned_slots);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_HPP
