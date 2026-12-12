// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_PROBLEMS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_PROBLEMS_HPP

#include <array>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

namespace palace::identv2
{

//
// THE ARRAY CORE OF PACKAGE P6 (design note version 4b: 2.2 and row S0 of 18; its errata
// E1, E2): the model problems of the lookup as plain arrays, and THE DISTANCE between two
// of them (5.1-5.3) with every comparison decided exactly: a binary64 evaluation in a
// stated order with its forward error bound, and inside the bound exact expansion
// arithmetic (error-free products by Dekker's split, no fused multiply-add). Pure functions
// of their arguments: no MPI, no mfem type; the translation unit is compiled with
// floating-point contraction off (palace/CMakeLists.txt). The twin in Python is
// examples/surface_response_library/keys/ pairs.py; the shared pair set
// test/data/identificationv2/keys/ keeps the two equal (L1).
//
// Lengths of a 3D problem are in R in its reading frame; a section problem's are in its own
// unit (um), its tolerance t_R x R. THE INPUT DOMAIN of the exact predicates: every
// coordinate-like input finite and either zero or of magnitude in [2^-100, 2^100] (no
// product of the expansions then underflows or overflows); an input outside it is refused
// by name (cause kInput), never decided by a rounding.
//

// A piece's label is 4 x sheet (0 own, 1 facing) + kind (3.1); a probe's occupancy is a
// kind, SUBSTRATE or UNREAD (no such sheet). No ground kind is written by the product
// (P5-R2).
inline constexpr std::uint8_t kKindServed = 0, kKindOwn = 1, kKindGround = 2,
                              kKindOther = 3;
inline constexpr std::int8_t kOccupancySubstrate = -1, kOccupancyUnread = -9;

// The description's 24 probes and the origin (constants row 10): x in {-8, -4, -1.5, 1.5,
// 4, 8} R by y in {-3, -1, 1, 3} R, x major, then (0, 0).
inline constexpr int kProbeCount = 25;
std::array<double, 2> ProbePoint(int k);

// GROUND IS A NAME (3.7; P6-R3): the product reads labels 4 s + 2 as 4 s + 3, a probe's
// GROUND as OTHER and counts (0, n GROUND + n OTHER); the reference's GROUND role exists
// only as this test-only setting (L1's reference pairs, L5, L12).
enum class GroundRole : std::uint8_t
{
  kMerged = 0,
  kReferenceTestOnly = 1
};

// THE K RECORD of a problem (7.6 (a); P6-R28): K (80 | 160) and its cause by the product's
// one sentence, the builder's box's frame as FrameF1 gives it (M row-major: rows e1, e2; O
// in plan, um), the box in that frame (x0, x1, y0, y1, um), its four corners in plan (x, y
// each, um) and w, the builder's largest wall move (um). Made by package P6's a1; held
// here. THE CORNERS' ORDER (the schema tool of record's, check_k_box; ruling P6-R67):
// (x0, y0), (x0, y1), (x1, y0), (x1, y1), x outer, y inner; a corner is O + x e1 + y e2.
// A stored version-2 entry's record is filled from its problem (frame_M, frame_O, K_box,
// K_grow; the frame is that of problem.frames, ruling P6-R68).
enum class KCause : std::uint8_t
{
  kNone = 0,
  kJunctionGap = 1,
  kOtherPlaneMetal = 2,
  kUndecided = 3
};
struct KRecord
{
  std::uint8_t K = 0;
  KCause cause = KCause::kNone;
  std::array<double, 4> frame_M = {};
  std::array<double, 2> frame_O = {};
  std::array<double, 4> box = {};
  std::array<double, 8> corners = {};
  double w_um = 0.0;
};

// THE READING PAIR a placement takes (7.5; P6-R27, R30): the representative's reading i_r
// and the member's i_m, each in 3.3's order of the readings.
struct ReadingPair
{
  std::int32_t i_r = -1, i_m = -1;
};

// One READING of a 3D problem (K3; 3.3, 3.4): the frame (O in plan, M row-major with rows
// e1, e2; the placement's only), the pieces in the reading frame (R; x, y of piece k at 2 k
// and 2 k + 1; reversed under a reflection so that the metal stays on the left), the served
// stretch's polylines in the frame (CSR: polyline j's nodes are s[2 s_off[j] .. 2 s_off[j +
// 1])), and per probe k and sheet j (index 2 k + j; 0 own, 1 facing): the occupancy, the
// distance to that sheet's nearest edge (R; +inf with no sheet) and the conductor of the
// metal there (-1 off metal).
struct Reading3D
{
  std::array<double, 2> O = {};
  std::array<double, 4> M = {};
  std::vector<double> a, b;
  std::vector<std::int64_t> s_off;
  std::vector<double> s;
  std::array<std::int8_t, 2 * kProbeCount> occ = {};
  std::array<double, 2 * kProbeCount> dn = {};
  std::array<std::int32_t, 2 * kProbeCount> oc = {};
};

// THE 3D MODEL PROBLEM of a corner member or a window (3.1-3.4, 4.2): its discrete part
// (the kind's code, the profile's five numbers compared exactly, the facing sheet's
// presence, n_own = the size of own), dz (R; NaN: no facing sheet), the key's reach
// MODEL_CUT_R in R (constants row 4a), per piece its label, its conductor (a name, compared
// only as a partition) and its largest depth MODEL_CUT_R - d(piece, S) / R, the own
// conductors (one or two names), the reference's GROUND conductors (the test-only setting's
// input, 3.7: empty in the product), the readings and the K record.
struct Problem3D
{
  // The kind's code: its index in the schema's seven model kinds, in the library builder's
  // order (devcut/entry.py KIND_OF_V1; keys/pairs.py KINDS): 0 corner-single-vertex, 1
  // corner-compound, 2 corner-fillet, 3 window-plain, 4 window-port, 5
  // window-facing-other, 6 window-junction-gap. Compared only for equality.
  std::uint8_t kind = 0;
  std::array<double, 5> profile = {};
  double dz = std::numeric_limits<double>::quiet_NaN();
  double cut_R = 0.0;
  std::vector<std::uint8_t> lab;
  std::vector<std::int32_t> cond;
  std::vector<double> maxdepth;
  std::vector<std::int32_t> own;
  std::vector<std::int32_t> ground;
  std::vector<Reading3D> readings;
  KRecord k;
};

// The arrays' own checks (sizes, labels below 8, every number finite or the stated NaN and
// +inf, the input domain above, n_own 1 or 2, at least one reading): an empty string when
// they hold, else the first failure named.
std::string CheckProblem3D(const Problem3D &p);

// A decision of the distance and the first clause that failed (0 when within).
struct Decision
{
  bool within = false;
  std::uint8_t cause = 0;
};

// THE 3D DISTANCE K4 (5.1; its reference base 13's problem.within): readings ia of A and ib
// of B agree within t (R) iff the discrete parts are equal, |dz_A - dz_B| <= t, the non-own
// conductor counts at depth >= t agree, the occupancy agrees at every probe decided in both
// (depth >= t and farther than t from that sheet's edges in both), and every point of A's
// pieces of label l at depth >= t has a point of B's pieces of label l within t whose
// direction is less than 90 deg away, and the same from B to A: decided by subdivision (K5:
// a sub-piece whose two ends lie within t of ONE partner is covered; an end at depth >= t
// beyond t of every partner refuses; else halved, down to t / 64, constants row 7; a
// sub-piece whose rounded midpoint equals an end cannot be halved: the pair is refused by
// name, cause kInput, rulings P6-R42 and P6-R45). LAST, THE NARROW-FEATURE CLAUSE ON A 3D
// KEY (E1 closed; CLAUSE-3D version 3, rulings P6-R52, P6-R56): the two layouts compared on
// the cut line through every test point of a served piece, both ways, between edges that
// face each other within the width's angle (acos(176 / 177) a gap, acos(53 / 54) a strip):
// a width below D = 176 t (53 t) agrees within 177 : 176 (54 : 53), or the pair is refused:
// kNarrowContent (a width below D against none), kGapRel, kStripRel, then kApproachRel
// (CLAUSE-3D v3 6, ruling P6-R59: the least squared distance between the served pieces
// and another conductor's own-sheet pieces, one a key, by the same D and 177 : 176), the
// first met in that order; a coordinate or t beyond 2^90 is refused as kInput (the clause's
// domain).
enum class Cause3D : std::uint8_t
{
  kWithin = 0,
  kInput = 1,
  kDiscrete = 2,
  kFacingGap = 3,
  kGroups = 4,
  kOccupancy = 5,
  kPiecesAtoB = 6,
  kPiecesBtoA = 7,
  kNarrowContent = 8,
  kGapRel = 9,
  kStripRel = 10,
  kApproachRel = 11
};
Decision Within3D(const Problem3D &A, int ia, const Problem3D &B, int ib, double t,
                  GroundRole role = GroundRole::kMerged);
// Within3D for two problems that have EACH passed CheckProblem3D (a lookup checks an owner
// once and an entry once): the same decision, the two checks not run again.
Decision Within3DChecked(const Problem3D &A, int ia, const Problem3D &B, int ib, double t,
                         GroundRole role = GroundRole::kMerged);

// Two problems are within t when SOME reading pair is (5.1); the pairs in 3.3's order,
// first i_a then i_b; the cause of the last pair tried when none is.
Decision Within3DAny(const Problem3D &A, const Problem3D &B, double t,
                     GroundRole role = GroundRole::kMerged);

// The non-own conductors whose metal lies at depth >= t (pieces, and the metal at the
// probes of the first reading decided at t), by kind: (n GROUND, n OTHER); merged: (0,
// their sum).
std::array<int, 2> NonOwnConductors(const Problem3D &p, double t, GroundRole role);

// THE FINDER'S NUMBERS of one reading (7.3; K6; constants rows 6, 9, 12): necessary
// conditions only, never the description. V: phi (the probes' distance to the stretch) then
// dz (0 with no facing sheet). Psi: per label (merged by the role) the probes' distance to
// its pieces capped at MODEL_CUT_R - phi - 2 T_MAX (T_MAX = 0.05 R), label major; then the
// finder's grid (x -16 .. 16 R, y -6 .. 6 R, step 2 R, x major: 119 points): its phi, then
// its capped distances.
// Oc: per probe and sheet the occupancy (merged) where decided at T_MAX, else -5.
struct Finder3D
{
  std::vector<double> V, Psi;
  std::vector<std::int8_t> Oc;
};
Finder3D FinderNumbers3D(const Problem3D &p, int i, GroundRole role = GroundRole::kMerged);

// The finder's admission, a NECESSARY condition of Within3D for t <= T_MAX: V and Psi
// within t + 2 q in the max norm (q = 1e-7 R), and no probe decided in both whose occupancy
// differs.
bool FinderAdmits3D(const Finder3D &A, const Finder3D &B, double t);

// THE BUCKET KEY (4.2, 7.3): the discrete part's bytes (the kind, the profile's binary64
// bits, facing present, n_own) and the non-own conductor counts at depth >= t. No rounded
// number.
std::string BucketKey3D(const Problem3D &p, double t,
                        GroundRole role = GroundRole::kMerged);

// A SECTION PROBLEM (the SMP, 3.5; sections2d/smp.py's canonical form, 1-pm rounded, own
// metal on x > 0): disc = the canonical JSON of [profile, layers, eps_sub, a, R]
// (cover_ref.prep's bytes); per sheet j (0 own, 1 facing: facing false = none) the
// intervals x0 < x1 with the kind of their conductor and their group; g the facing sheet's
// gap; own_group the group of the own interval at x0 == 0; kappa the own edge's signed
// curvature (1 / unit; NaN: no section problem, E2 (a)); the dielectric steps (sheet, x_w,
// side -1 | +1, depth); the image rows (x, h, parity -1 odd | +1 even; E2 (c)).
struct SectionProblem
{
  std::string disc;
  double R = 0.0, a = 0.0;
  bool facing = false;
  double g = std::numeric_limits<double>::quiet_NaN();
  std::array<std::vector<double>, 2> x0, x1;
  std::array<std::vector<std::uint8_t>, 2> kind;
  std::array<std::vector<std::int32_t>, 2> group;
  std::int32_t own_group = -1;
  double kappa = 0.0;
  std::vector<std::uint8_t> wall_sheet;
  std::vector<double> wall_x, wall_depth;
  std::vector<std::int8_t> wall_side;
  std::vector<double> image_x, image_h;
  std::vector<std::int8_t> image_parity;
};

// The arrays' own checks (sizes, kinds, ordered disjoint intervals within [-a, a], an own
// interval at x0 == 0 of own_group, finite numbers, the input domain): empty when they
// hold.
std::string CheckSectionProblem(const SectionProblem &p);

// THE NARROW WIDTHS at the owned edge (E1; CLAUSE.md (b) read exactly on the canonical
// problem, E2 (d)): g = -max { x1 of an own-sheet interval : -a < x1 < 0 } (either
// conductor); w = x1 of the own interval with x0 == 0 when x1 < a (an end clipped at the
// box equals a bit for bit: no w). A width with no such end is absent.
struct NarrowWidths
{
  bool has_g = false, has_w = false;
  double g = 0.0, w = 0.0;
};
NarrowWidths ReadNarrowWidths(const SectionProblem &p);

// THE PREDICATE OF CLAUSE.md (d) (E1; TS-R6): for each width, either both problems lack it,
// or both hold it and |d - d'| <= min(t, (eps / c) min(d, d')), eps = 1 / 100 and c = 176 /
// 100 (gap) or 53 / 100 (strip) as exact rationals, i.e. 176 |d - d'| <= min(d, d') (53 for
// a strip) and |d - d'| <= t, t = t_R x R exactly. The first failing in CLAUSE.md (f)'s
// order.
enum class NarrowCause : std::uint8_t
{
  kNone = 0,
  kContent = 1,
  kOtherElement = 2,
  kGapRel = 3,
  kGapT = 4,
  kStripRel = 5,
  kStripT = 6
};
NarrowCause NarrowClause(const NarrowWidths &A, const NarrowWidths &B, bool others_within_t,
                         double t_R, double R);

// THE 2D DISTANCE (5.2; K4 read on a section problem: sections2d cover_ref.within2d with
// role 'k4', GROUND merged unless the test-only setting, and plan.py's curvature and wall
// clauses, E2): equal discrete parts (disc, facing presence, the steps' (sheet, side,
// depth) sorted, the images' parities sorted); |g_A - g_B| <= t; equal group counts at
// depth a - |x| >= t; equal occupancy per sheet at x = -R, 0, +R where no end of either
// lies within t; every end at depth a - |x| >= t has an end of the other of its label and
// side within t, both ways; |kappa_A - kappa_B| a^2 / 2 <= t; every |x_w,A - x_w,B| <= t
// (sorted pairs); every image within t in x and in h of one of the other's of its parity,
// both ways; LAST (E1) the narrow-feature clause. t = t_R x R exactly.
enum class Cause2D : std::uint8_t
{
  kWithin = 0,
  kInput = 1,
  kDiscrete = 2,
  kGap = 3,
  kGroups = 4,
  kOccupancy = 5,
  kOwnEnds = 6,
  kFacingEnds = 7,
  kCurvature = 8,
  kWallOffsets = 9,
  kImages = 10,
  kNarrowContent = 11,
  kGapRel = 12,
  kGapT = 13,
  kStripRel = 14,
  kStripT = 15
};
Decision Within2D(const SectionProblem &A, const SectionProblem &B, double t_R,
                  GroundRole role = GroundRole::kMerged);
// Within2D for two problems that have EACH passed CheckSectionProblem (a lookup checks a
// station once and an entry once): the same decision, the two checks not run again.
Decision Within2DChecked(const SectionProblem &A, const SectionProblem &B, double t_R,
                         GroundRole role = GroundRole::kMerged);

// One end of a sheet's metal inside the box as Within2D reads it: side +1: metal on
// x > end; label a kind, the served kind for the own edge.
struct SectionEnd2D
{
  double x;
  int side, label;
};

// WHAT Within2D READS OF ONE PROBLEM ALONE: each a pure function of the problem, t_R and
// the role, made at its first use and kept. A lookup that tests one station against many
// entries (and an entry against many stations) holds one reading a problem, so that none
// of them is made again at every pair. The problem outlives its reading; one thread.
class SectionReading2D
{
public:
  SectionReading2D(const SectionProblem &p, double t_R,
                   GroundRole role = GroundRole::kMerged)
    : p_(&p), t_R_(t_R), role_(role)
  {
  }
  const SectionProblem &Problem() const { return *p_; }
  double ToleranceR() const { return t_R_; }
  GroundRole Role() const { return role_; }
  // The steps sorted by (sheet, side, depth, x_w); the images' parities sorted.
  const std::vector<std::tuple<int, int, double, double>> &Walls() const;
  const std::vector<int> &Parities() const;
  // The groups whose metal reaches depth, by kind; the ends of each sheet.
  const std::array<int, 2> &Groups() const;
  const std::array<std::vector<SectionEnd2D>, 2> &Ends() const;
  // At x = -R, 0, R (k = 0, 1, 2) on sheet j: whether an end of the sheet lies within t
  // of x; the occupancy of the sheet at x.
  bool NearEnd(int j, int k) const;
  int Occupancy(int j, int k) const;
  const NarrowWidths &Narrow() const;

private:
  const SectionProblem *p_;
  double t_R_;
  GroundRole role_;
  mutable std::optional<std::vector<std::tuple<int, int, double, double>>> walls_;
  mutable std::optional<std::vector<int>> parities_;
  mutable std::optional<std::array<int, 2>> groups_;
  mutable std::optional<std::array<std::vector<SectionEnd2D>, 2>> ends_;
  mutable std::array<std::array<std::optional<bool>, 3>, 2> near_;
  mutable std::array<std::array<std::optional<int>, 3>, 2> occupancy_;
  mutable std::optional<NarrowWidths> narrow_;
};
// Within2D's decision from the two problems' readings (of one t_R and one role: a logic
// error otherwise); checked as Within2DChecked. Within2D and Within2DChecked are this
// routine on two fresh readings.
Decision Within2DRead(const SectionReading2D &A, const SectionReading2D &B, bool checked);

// The 2D discrete part's bytes (4.2): disc, facing present, the steps' (sheet, side, depth)
// sorted, the images' parities sorted. No rounded number.
std::string BucketKey2D(const SectionProblem &p);

// THE ENDS AS Within2D's END CLAUSE READS THEM (WR-R25 (B): the index inside a section
// bucket): per sheet j every interval end in (-a, a), its x, side (+1: metal on x > end)
// and label (the kind under the role; the served edge's own label), whether it lies at
// depth a - |x| >= t R (exact) and whether it is the served edge. TWO NECESSARY CONDITIONS
// of Within2D(A, B, t_R, role): (i) every end of A at depth on sheet 0 (and on sheet 1
// when facing) has an end of B on that sheet of its side and label within t R; (ii) when A
// has no end at depth on sheet 0 but its served edge, every end of B at depth on sheet 0
// but its served edge lies at |x| > a - 2 t R (it meets an end of A within t R, and those
// lie at |x| > a - t R).
struct SectionEnd
{
  double x = 0.0;
  int side = 0, label = 0;
  bool depth = false, served = false;
};
std::array<std::vector<SectionEnd>, 2> SectionEnds(const SectionProblem &p, double t_R,
                                                   GroundRole role = GroundRole::kMerged);

// P6's StationSMP columns of P3b's station file (11.1), one row per station in P3b's order,
// written once by package P6's a2: the SMP's canonical JSON bytes (CSR: smp_off int64[n +
// 1], smp uint8), K uint8 (80 | 160) and K_cause uint8 (a KCause: NONE iff K = 80).
struct StationSMP
{
  std::vector<std::int64_t> smp_off;
  std::vector<std::uint8_t> smp, K, K_cause;
};
std::string CheckStationSMP(const StationSMP &c);

// THE CONTRACTION CANARY (L1): the predicates' binary64 filter value of a direction clause,
// x0 y0 + x1 y1 in that order with each product rounded. A compiler that fuses it into a
// multiply-add changes its last bits on the canary's rows, and the unit case fails.
double FilterDot(double x0, double y0, double x1, double y1);

// THE EXACTNESS KERNELS, for their own unit case (the review's MAJOR-1; ruling P6-R45 (1)):
// Dekker's error-free product as the expansions use it (x = fl(a b), x + y = a b exactly,
// no fused multiply-add), and THE DISTANCE CLAUSE d(p, [a, b]) <= r decided as the
// predicates decide it (the filter, then the expansions).
std::array<double, 2> ErrorFreeProduct(double a, double b);
bool SegmentWithinExactly(const std::array<double, 2> &p, const std::array<double, 2> &a,
                          const std::array<double, 2> &b, double r);

// THE EXPANSION KERNELS, for their own unit case (package S-A): e + f, e - f, e x b (b =
// f[0], 0 if f is empty), e x f and -e as the predicates compute them (terms nonoverlapping
// and increasing in magnitude, zeros eliminated; the inputs taken as such), and whether the
// result's terms passed the inline capacity ExpansionInlineTerms() into the heap.
enum class ExpansionOp : std::uint8_t
{
  kSum,
  kDifference,
  kScale,
  kProduct,
  kNegation
};
struct ExpansionTerms
{
  std::vector<double> terms;
  bool on_heap = false;
};
ExpansionTerms ExpansionKernel(ExpansionOp op, const std::vector<double> &e,
                               const std::vector<double> &f);
std::size_t ExpansionInlineTerms();

// THE EXACT-VALUE FLAG'S KERNELS, for their own unit case (package S-A): (x0 y0 + x1 y1 -
// w) z in plain binary64 with the flag the predicates compute when the filter fails (true
// only if every operation was exact), and the sign the predicates decide for it (the
// filter, then the flag, then the expansions).
struct FlaggedValue
{
  double value = 0.0;
  bool exact = false;
};
FlaggedValue FlaggedDotMinusTimes(double x0, double y0, double x1, double y1, double w,
                                  double z);
int ExactDotMinusTimesSign(double x0, double y0, double x1, double y1, double w, double z);
// The same with the factor first, z (x0 y0 + x1 y1 - w): its last product's second operand
// is the one that may be inexact (MINORS-OWED 74).
FlaggedValue FlaggedTimesDotMinus(double z, double x0, double y0, double x1, double y1,
                                  double w);
int ExactTimesDotMinusSign(double z, double x0, double y0, double x1, double y1, double w);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_PROBLEMS_HPP
