// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_PROVIDER_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_PROVIDER_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2guard.hpp"
#include "models/identificationv2kernels.hpp"
#include "models/identificationv2statement.hpp"

namespace palace::identv2
{

//
// THE VALUE-PROVIDER MAP OF IDENTIFICATION v2 (package P3; its design note, sections 5, 6,
// 12): per chain of P2's statement, which model serves each stretch of the chain (its own
// section, a member's arm, the member's own extent) and, per point, the provider fields.
// Ported one for one from the pinned provider_r16_h.py (sha256 a37b0af06236d983; [PRh]
// below by line), in statement units (P2's coordinates, R = 1.9 um); every discrete
// decision goes through P2's guard at its site of the provider group
// (identificationv2sitesprovider.hpp, generated from [PRh]).
//

// The map's own constants (P13 [PRh:73-77]; R unless named).
inline constexpr double kArmTolDeg = 5.0;   // arm_tol_deg: a vertex class's half width
inline constexpr double kArmBandDeg = 1.0;  // arm_band_deg: 'near' a class edge
inline constexpr double kArmLastR = 16.0;   // arm_last_R: an open tail's length
inline constexpr double kProviderEdgeR =
    0.25;                              // p.get('edge', 0.25) [PRh:694]: no 'edge' in p
inline constexpr double kPbER = 2.25;  // pb_e_R: the band edge at 'decomp' / 'merge'
inline constexpr double kDThetaBarDeg = 2.0;  // DTHETA_BAR_DEG [PRh:89] (= FU_BAND_DEG)
inline constexpr std::array<double, 2> kFuEdgesDeg = {100.0, 200.0};  // FU_EDGES_DEG

// The named internal settings (design note 2.3: the file's p.get(..., True) defaults and
// PROVIDER15_RULES = env2; a change is a reviewed commit, never a configuration key).
inline constexpr bool kRulesEnvelope = true;  // R15.C-5b, the envelope 'keep' [PRh:81]
inline constexpr bool kAppearFree = true;     // r14_appear_free [PRh:617]
inline constexpr bool kVtxDecomp = true;      // r14_vtx_decomp [PRh:535]
inline constexpr bool kDecompBound = true;    // r14_decomp_bound [PRh:455]
inline constexpr bool kContextRemedy = true;  // ctx_remedy, the facing remedy [PRh:75]

// THE CONTEXT TABLE CTX13 [PRh:73-74] (the provider file's constants, R and deg): the gaps
// and reaches of S-CTX-TAIL, the corner rows' bounds (min_deg, fillet_max_R), the own
// corners' distance along the chain, the contact gap g_min and the measured class.
struct CtxRules
{
  std::array<double, 4> gaps_R = {1.5, 3.0, 6.3, 15.8}, reach_R = {10.0, 13.5, 5.0, 0.0};
  double min_deg = 20.0, fillet_max_R = 2.0, own_far_R = 16.0, g_min_R = 0.25;
  double meas_deg = 90.0, meas_tol_deg = 5.0;
};
inline constexpr double kCtxEdgeR =
    0.25;  // t, the context and domain edges' move [PRh:855]
// The margin of the context read's prune beyond the largest distance of a hit (ruling
// P3-R11 (3); CtxPruneRadius).
inline constexpr double kCtxPruneMarginR = 4.0;

// THE OFFSET TABLE P13['offset'] [PRh:86] (R12.A-8 / R12.B-4; the provider file's
// constants, R): the offset rows' gaps, the reach at each (concave, convex: the larger side
// of each row), the foot of the distance test and the largest gap read.
struct OffsetRules
{
  std::array<double, 3> gaps_R = {1.5, 3.0, 6.3}, reach_conc_R = {9.0, 12.0, 16.0},
                        reach_conv_R = {12.0, 8.0, 11.0};
  double foot_R = 2.0, g_max_R = 15.8;
};
// The margin of the offset read's candidate rows beyond the largest centre distance that
// passes (ruling P3-R12 (a); OffsetCandidateRadius; design note 13.1 (ii): 1 R).
inline constexpr double kOffsetPruneMarginR = 1.0;

// THE NEEDLE (R15.M-8 [PRh:915]; design note 3.3: statement-um): a node's chords opposite
// within kNeedleDeg of 180 deg or its neighbours within kNeedleTolUm, both chords longer
// than kNeedleMinUm.
inline constexpr double kNeedleDeg = 0.01, kNeedleTolUm = 1e-3, kNeedleMinUm = 0.01;

// Python's arithmetic forms the map's decisions read (beside guard.hpp's numpy forms):
// np.radians (x x (pi / 180), numpy's npy_deg2rad), Python's max(a, b) and min(a, b) of two
// floats (the first unless the second is strictly larger / smaller; max and min of a list
// fold so from the left) and 'F or 0.0' of an optional factor (none and either zero 0.0).
inline double Radians(double x)
{
  return x * (std::numbers::pi / 180.0);
}
inline double PyMax(double a, double b)
{
  return b > a ? b : a;
}
inline double PyMin(double a, double b)
{
  return b < a ? b : a;
}
// cmp's designed value t with the file's tie offset eps (b = t + eps) [Gh:92].
inline CmpExtra Tied(double t, double eps)
{
  CmpExtra e;
  e.t = t, e.eps = eps;
  return e;
}
inline double OrZero(const std::optional<double> &F)
{
  return (F && *F != 0.0) ? *F : 0.0;
}

// THE STATEMENT'S THREE CALLS (ruling P3-R9): the map reaches P2's read, section_stretches
// and arc_length_of only through these, in P2's declared signatures (Read,
// SectionStretches, ArcLengthOf of identificationv2statement.hpp). The stage hands P2's own
// functions in; until P2's two halves join, the tests hand in the pinned file's recorded
// answers.
struct StatementCalls
{
  std::function<PointReading(const Guard &, const ChainReading &, std::span<const double>)>
      read;
  std::function<std::vector<std::array<double, 2>>(
      const Guard &, std::span<const std::array<double, 2>>, double, bool)>
      section_stretches;
  std::function<double(double)> arc_length_of;
  // read in its two parts (speed-up S-C; P2's ReadBandsOf and Read with the bands): the
  // member loop of a chain makes the bands once; empty: every read through read.
  std::function<ReadBands(const Guard &, const ChainReading &)> read_bands;
  std::function<PointReading(const Guard &, const ChainReading &, const ReadBands &,
                             std::span<const double>)>
      read_with_bands;
};

// _sub11 [PRh:389-391]: a sub-cluster key in the arm functions' form: Th =
// np.radians(theta) (rad), L = the key's L x R (um), F_Th = its F_theta.
struct ArmSub
{
  double a = 0.0, b = 0.0;
  char kind = 'V';
  double Th = 0.0, L = 0.0;
  std::optional<double> F_Th;
};
ArmSub ArmSubOf(const SubCluster &sb);

// arm_class's answer [PRh:152-181]: the class name, its effective arm and tail (um; arm
// none: UNMEASURED, tail none: the class has none), inherited, near a class boundary.
struct ArmClassReading
{
  std::string name;
  std::optional<double> arm, tail;
  bool inherited = false, near = false;
};

// A member's arm record (member_arm [PRh:394-402] over member_arms [PRh:235-278]): its hull
// [ga, gb], the arm beyond each hull end mL, mR and the tail tL, tR (um), the class name
// (none: a member without a vertex or fillet sub-cluster), unmeas, near, open_tail (absent
// from the file's record of a member without a vertex or fillet sub-cluster); envelope: its
// arms are the longest of its variants (R15.C-5b [PRh:694-703]).
struct ArmRecord
{
  double ga = 0.0, gb = 0.0, mL = 0.0, mR = 0.0, tL = 0.0, tR = 0.0;
  std::optional<std::string> cls;
  bool unmeas = false, near = false, envelope = false;
  std::optional<bool> open_tail;
};

// A piece of the chain (a, b) and its provider prov (0 its own section, 1 a member's arm, 2
// the member's owned extent) and member (the map's member index; -1 none); a tail (a, b) of
// class cls beyond the hull end x (side +1 right of it, -1 left) of member.
struct ProviderPiece
{
  double a = 0.0, b = 0.0;
  int prov = 0, member = -1;
};
struct ProviderTail
{
  double a = 0.0, b = 0.0;
  std::string cls;
  double x = 0.0, side = 0.0;
  int member = -1;
};

// An offset interval of offset_intervals [PRh:1008-1044]: own-chain arclength [a, b] from a
// hull end out to the offset reach, its class cls ('OFFSET', 'OFFSET-UNMEASURED'; '' the
// file's None: within 0.25 R of being one, banded only), band (banded whole) and xe (the
// reach's far end).
struct OffsetInterval
{
  double a = 0.0, b = 0.0;
  std::string cls;
  bool band = false;
  double xe = 0.0;
};

// provider_map(res) [PRi:702-844] of one chain: pieces covering the chain once (a loop
// unrolled from 0; sorted by read), the members in the map's order (indices into the
// reading's clusters: by a, on a loop by its routed position in [0, T), round 19i form (c))
// and as the map reads them (unrolled: on a loop each moved by the whole periods that bring
// its start to that position, WM, R19I-R8) with their arm records, the provider bands
// pb with their sources pb_src (in the file's order of generation), the tails, the
// unmeasured arm intervals unm and the loop model's flag; per member its flip risks (a set
// of names: the file reads them by membership and sorted()) and its flag MESH-DEPENDENT
// (mesh_dependent [PRh:208-232]; the file's flags, absent on a map without stretches);
// the chain's offset intervals (classify's res['offset_iv'], formed after every chain's map
// by OffsetIntervals).
struct ProviderMap
{
  std::vector<ProviderPiece> pieces;
  std::vector<std::size_t> members;
  std::vector<Member> unrolled;
  std::vector<ArmRecord> arms;
  std::vector<std::set<std::string>> risks;
  std::vector<std::array<double, 2>> pb;
  std::vector<std::string> pb_src;
  std::vector<ProviderTail> tails;
  std::vector<std::array<double, 2>> unm;
  bool loop_model = false;
  std::vector<std::uint8_t> mesh_dependent;
  std::vector<OffsetInterval> offsets;
};

// read(res, q) [PRh:784-905] at the points q (reading arclength, um): the statement's own
// reading (C10.read, as the file returns it beside its fields) and per point prov (0-3),
// prov_c (the provider member's corner nearest along the chain, um; NaN with none),
// prov_hits (the pieces holding the point), prov_band, tail12 and its class, arm_unm, and
// the context flag ctx12 with its class and ctx12_dom (the facing model provides: prov 3),
// and mesh_dep (a provided point of a MESH-DEPENDENT member).
struct ProviderReading
{
  PointReading statement;
  std::vector<std::int8_t> prov;
  std::vector<double> prov_c;
  std::vector<int> prov_hits;
  std::vector<std::uint8_t> prov_band, tail12, arm_unm, ctx12, ctx12_dom, mesh_dep;
  std::vector<std::string> tail12_cls, ctx12_cls;
};

// radius_arc(Th, L) [PRh:95-97]: a rounded sub-cluster's radius (um) = arc_length_of(L) /
// |Th| (0: a sharp vertex).
double RadiusArc(double th_rad, double L_um, const StatementCalls &calls);
// _f_radius(th, L, F_L, F_th) [PRi:106-113] (19i v2 (F), R19I-R10): the factor (um per um)
// of radius_arc = La(L) / |th|: F_La / |th| + La F_th / th^2 (F_La: FArcLength, the
// table's one-sided slope x F_L); none when L carries no factor. The coded factors of
// prov:273:37 and prov:489:19b (R19I-R28, R36 (1)).
std::optional<double> FRadius(const Guard &guard, double th_rad, double L_um,
                              std::optional<double> F_L, std::optional<double> F_th,
                              const StatementCalls &calls);

// arm_class(sb, p, tab) [PRh:152-181] (sites prov:143-160) and _window_class(sb, p)
// [PRh:184-190] (sites prov:168-171), with metal_left the chain's key.
ArmClassReading ArmClassOf(const Guard &guard, const ArmSub &sb, bool metal_left,
                           const ArmTable &table, const StatementCalls &calls);
bool InWindowClass(const Guard &guard, const ArmSub &sb, bool metal_left,
                   const ArmTable &table);

// member_arms(gr, p, ell, A, B) [PRh:235-278] (R14.B-2's net turn is refused at load) and
// member_arm(cl, p) [PRh:394-402] (ell = the statement's ell x R).
ArmRecord MemberArms(const Guard &guard, std::span<const ArmSub> gr, bool metal_left,
                     double ell, double A, double B, const ArmTable &table,
                     const StatementCalls &calls);
ArmRecord MemberArm(const Guard &guard, const Member &cl, const ChainReading &reading,
                    const ArmTable &table, const StatementCalls &calls);

// _class_edges_near(sb, p) [PRh:193-201] (sites prov:178:11, 179:69, 182:65): the concave
// class edges (deg) within whose band a vertex (or a concave fillet) of the statement
// turns.
std::vector<double> ClassEdgesNear(const Guard &guard, const SubCluster &sb,
                                   bool metal_left, const ArmTable &table);

// _risks(res, cl, p) [PRh:507-555] (sites prov:486-521): a member's flip risks.
std::set<std::string> MemberRisks(const Guard &guard, const ChainReading &reading,
                                  const Member &cl, const ArmTable &table,
                                  const StatementCalls &calls);

// _arm_variants(cl, p, risk) [PRh:405-465] (sites prov:387-424) with _decomp_arms
// [PRh:468-489] and _vjoin_floor [PRh:492-504]: the nominal arms and the arms another mesh
// may give at the left and right ends, sorted and distinct (the file's sets).
struct ArmVariants
{
  ArmRecord nom;
  std::vector<double> L, R;
};
ArmVariants MemberArmVariants(const Guard &guard, const Member &cl,
                              const ChainReading &reading, const ArmTable &table,
                              const StatementCalls &calls,
                              const std::set<std::string> &risk);

// _edge_kind(cl) [PRh:766-770]: the band edge (um) of a member at a 'class' / 'kind' risk.
double EdgeKind(const Member &cl);

// mesh_dependent(cl, p) [PRh:208-232] (sites prov:195:35-208:56b; R15.B-3, R16.B-4): the
// member lies in the table's scope_limit region (its vertex / fillet sub-clusters turn one
// way, a fillet's radius or a chorded reading's equivalent radius within the bound at its
// summed turning): the map's flag MESH-DEPENDENT (design note 8.3; ruling P3-R3 Q7).
bool MeshDependent(const Guard &guard, const Member &cl, const ArmTable &table,
                   const StatementCalls &calls);

// _split(lo, hi, hb, aR, ha, aL) [PRh:558-569] (sites prov:532:45, 535:7): (p1, p2) on one
// section stretch; hb, ha none = an open end.
std::array<double, 2> Split(const Guard &guard, double lo, double hi,
                            std::optional<double> hb, double aR, std::optional<double> ha,
                            double aL);

// provider_map(res) [PRh:636-764] of one chain.
ProviderMap BuildProviderMap(const Guard &guard, const ChainReading &reading,
                             const ArmTable &table, const StatementCalls &calls);

// _merge_gap(g, p) [PRh:572-576] (site prov:544:15): the hull gap g (um) in the S-MERGE
// band of g_strong or g_merge; _free_sources(res, p) [PRh:579-606] (sites prov:556-572):
// the S-CONC and S-VTX sources outside every cluster's owned extent (um);
// _appear_bands(res, lo, hi, p) [PRi:660-680] (site prov:581:7; VERSION 3, AP: the runs an
// exact union of the sources' reaches): where a member may appear in another mesh, with the
// chain's free sources in `held` (made by the chain's first call that reaches them, read by
// the later ones: package S-B).
bool MergeGap(const Guard &guard, double g, const StatementDefaults &p);
struct FreeSources
{
  std::vector<double> conc, vtx;
};
FreeSources FreeSourcesOf(const Guard &guard, const ChainReading &reading);
std::vector<std::array<double, 2>> AppearBands(const Guard &guard,
                                               const ChainReading &reading, double lo,
                                               double hi, const ArmTable &table,
                                               std::optional<FreeSources> &held);

// _pos_tan(res, q) [PRh:127-137] (site prov:117:16): the polyline's position (rows x, y)
// and unit tangent at the arclengths q.
struct PositionTangent
{
  std::vector<double> X, t;
};
PositionTangent PosTan(const Guard &guard, const ChainReading &reading,
                       std::span<const double> q);

// _inside(q, a, b, T, closed, last) [PRh:773-781] (sites prov:747-749): the points of [a,
// b) on the unrolled axis (a loop: one tolerance at both ends; an open chain's last piece
// closed at T).
std::vector<std::uint8_t> Inside(const Guard &guard, std::span<const double> q, double a,
                                 double b, double T, bool closed, bool last);

// Inside by the point windows of q (speed-up S-C, plan step 4; the margin's note
// INDEX-MARGIN): no 1 reaches a point farther than D = g + 1e-6 + rounding from [a, b] (on
// the loop), so Inside reads the points of the window [a - m, b + m] only (m =
// WindowMargin(0, g, T, a, b)) and the others are 0: Inside's every answer. Inside itself
// with a guard sink, a margin that is not finite or b < a. pw holds the points of q.
std::vector<std::uint8_t> InsideOf(const Guard &guard, PointWindows &pw,
                                   std::span<const double> q, double a, double b, double T,
                                   bool closed, bool last);

// THE CORNER ROWS OF ONE LAYER (design note 7.1; P3-R1 (d)): ctx_corners' rows of every
// chain of the layer [PRh:280-304] (or the uncertain corners' [PRh:964-983]), chain by
// chain in the layer's order, as columns: x, y (um), |theta| (deg), convex, a vertex, s on
// its chain (um; the file's NaN on another chain's row is read from chain), the arc radius
// (R; the uncertain rows' 0) and F_theta (column 7; has_F false: no column, _fcc's None).
struct CornerRows
{
  std::vector<double> x, y, th, convex, vertex, s, ra, F;
  std::vector<std::size_t> chain;
  bool has_F = true;
  std::size_t Size() const { return x.size(); }
  void Append(const CornerRows &rows, std::size_t chain_index);
};

// THE GRID OF A LAYER'S ROWS (note 13.2, C7): cells of 8 R keyed by floor(x / 8 R) and
// floor(y / 8 R); a pruning only: every row it returns is compared as the file compares.
class CornerGrid
{
public:
  explicit CornerGrid(const CornerRows &rows);
  CornerGrid(std::vector<double> x, std::vector<double> y);  // any points (the samples)
  // the rows with xlo <= x <= xhi and ylo <= y <= yhi (the box of [PRh:360-361]), ascending
  std::vector<std::size_t> Box(double xlo, double ylo, double xhi, double yhi) const;

private:
  std::vector<double> x_, y_;
  std::map<std::pair<std::int64_t, std::int64_t>, std::vector<std::size_t>> cells_;
};

// A layer's corner rows and uncertain corners with their grids (classify's assembly
// [PRh:947-962], per layer); the candidates a context read compares at each point (rulings
// P3-R10, P3-R11): the product's prune (the read's box rows within CtxPruneRadius of the
// point on each coordinate) or, for the tests, the file's own box rows at every point.
struct LayerCorners
{
  CornerRows ctx, unc;
  CornerGrid ctx_grid{ctx}, unc_grid{unc};
};
LayerCorners LayerCornersOf(std::span<const CornerRows> ctx,
                            std::span<const CornerRows> unc);
enum class CtxPrune
{
  kGrid,
  kBox
};
struct ChainContext
{
  const LayerCorners *layer = nullptr;  // none: no corner row (the file's empty array)
  std::size_t chain = 0;                // the chain's index in its layer
  CtxPrune prune = CtxPrune::kGrid;
  const ArmTable *table = nullptr;  // its facing domain; none: the statement's table
};

// ctx_corners(res) [PRh:280-304] (sites prov:270:15-278:52) of one chain, its s kept.
CornerRows CtxCorners(const Guard &guard, const ChainReading &reading, const CtxRules &cp,
                      const StatementCalls &calls);
// _uncertain_corners(r) [PRh:964-983] (sites prov:931:28-941:12) of one chain and its map,
// own = the chain's own corner rows.
CornerRows UncertainCorners(const Guard &guard, const ChainReading &reading,
                            const ProviderMap &map, const CornerRows &own,
                            const StatementCalls &calls);
// The largest distance (um) from a read point at which a row can hit under any read of
// read() (gaps and reaches moved by up to kCtxEdgeR) and the prune radius beyond it (ruling
// P3-R11 (3)).
double CtxHitBound(const CtxRules &cp);
double CtxPruneRadius(const CtxRules &cp);
// _chord_dev(res, q, want_F=True) [PRh:106-124] (sites prov:103:18, 106:16): per point the
// larger smooth node turning (rad) at its chord's ends, and its factor (none without F_io).
std::pair<std::vector<double>, std::optional<std::vector<double>>>
ChordDev(const Guard &guard, const ChainReading &reading, std::span<const double> q);
// _ctx_read(res, q, code, fac, dg, dth, drot) [PRh:339-386] (sites prov:336:12-351:39,
// _reach's and in_facing_domain's): per point the flag, its class ('CTX', 'UNMEASURED' or
// '') and dom, over the layer's corner rows (unc: its uncertain corners) with the gaps and
// reaches cp, the domain's moves dg (R) and dth (deg) and the tangent turned by drot (rad).
struct CtxFlags
{
  std::vector<std::uint8_t> ctx, dom;
  std::vector<std::string> cls;
};
CtxFlags CtxRead(const Guard &guard, const ChainReading &reading,
                 const ChainContext &context, bool unc, std::span<const double> q,
                 std::span<const std::int8_t> code, const std::vector<FacingEntry> &fac,
                 const CtxRules &cp, double dg = 0.0, double dth = 0.0,
                 std::span<const double> drot = {});
// read()'s context part [PRh:847-884] at the points q (the statement's codes code): the
// main read's flag, class and dom; with the remedy prov 3 where the facing model provides,
// and the band unst where that provision moves (the gaps and reaches +- t, the tangent
// turned by the chord's turning, the uncertain corners, the domain's bounds moved).
struct ContextReading
{
  CtxFlags main;
  std::vector<std::uint8_t> unst;
};
ContextReading ReadContext(const Guard &guard, const ChainReading &reading,
                           const ChainContext &context, std::span<const double> q,
                           std::span<const std::int8_t> code,
                           std::vector<std::int8_t> &prov);

// THE OFFSET RULE (design note 7.4, 13.1 (ii), 13.2; ruling P3-R12). OffsetPassBound: the
// largest distance (um) of a row from a sub-cluster's centre that passes the offset test
// (g <= g_max, d <= sqrt 2 g + foot + 0.25 R); OffsetCandidateRadius: the candidates'
// radius beyond it (+ kOffsetPruneMarginR), from the table given.
double OffsetPassBound(const OffsetRules &op);
double OffsetCandidateRadius(const OffsetRules &op);
// _offset_reach(g_R, convex) [PRh:997-1005] (sites prov:966:7, 968:12): the offset reach
// (um from the own hull end) at the gap g_R (R) and its class.
std::pair<double, std::string> OffsetReach(const Guard &guard, double g_R, bool convex,
                                           const OffsetRules &op = {});
// The offset read's samples of a chain: q = np.arange(0, T, 0.1 R), X = _pos_tan(q)
// [PRh:1021-1022] (sites prov:986:8, 117:16), and their grid (note 13.2: a pruning only).
struct OffsetSamples
{
  std::vector<double> q, x, y;
  CornerGrid grid;
};
OffsetSamples OffsetSamplesOf(const Guard &guard, const ChainReading &reading);
// g of a row at (x, y): np.min(np.hypot(X[:, 0] - x, X[:, 1] - y)) [PRh:1032], over the
// samples the grid returns within B (+ a rounding slack) of the row on each coordinate, B
// the distance of the sample nearest the arclength c (any sample bounds the minimum: the
// result is the file's minimum bit for bit); OffsetGapAll: over every sample (the file's
// form; the tests' reference).
double OffsetGap(const OffsetSamples &s, double x, double y, double c);
double OffsetGapAll(const OffsetSamples &s, double x, double y);
// offset_intervals(res, r) [PRh:1008-1044] (sites prov:978:28-1007:19) of one chain over
// its layer's corner rows of the other chains (the file's rows with s NaN), in the file's
// (cluster, sub-cluster, row) order. The candidate rows of a sub-cluster (ruling P3-R12):
// the context's prune kGrid the product's (the rows within OffsetCandidateRadius of its
// centre on each coordinate), kBox the file's (every other chain's row of the layer).
std::vector<OffsetInterval> OffsetIntervals(const Guard &guard, const ChainReading &reading,
                                            const ChainContext &context,
                                            const OffsetRules &op = {});

// read(res, q) [PRh:784-905] (sites prov:772-802) of one chain and its map.
ProviderReading ReadProvider(const Guard &guard, const ChainReading &reading,
                             const ProviderMap &map, std::span<const double> q,
                             const StatementCalls &calls, const ChainContext &context = {});

// needles(chains) [PRh:918-935] (sites prov:896:15, 898:19, 899:23; R15.M-8) on the
// statement's input (P1's kept nodes after the exact filter, in statement units, before
// P2's statement: design note 8.2): (chain, node) of every node at which a chain turns back
// on itself (A-B-A), in the file's order. NeedleStopText: the named stop's text (ruling
// R19; the file's NeedleChain message, the first 20 named).
std::vector<std::array<std::size_t, 2>> Needles(const Guard &guard,
                                                std::span<const StatementChain> chains);
std::string NeedleStopText(std::span<const std::array<std::size_t, 2>> needles);

// spans(r, k) [PRh:1065-1082] (sites prov:1039:16 a loop, 1039:81 an open chain; R12.A-5
// (i)): the provided span (um) beyond the left and right hull end of the map's member k
// (from ga - a and b - gb, the member's a, b and its record's ga, gb, plus each of its arm
// pieces, right when the piece starts at the hull's b) and those pieces, in the map's piece
// order.
struct MemberSpans
{
  double sL = 0.0, sR = 0.0;
  std::vector<std::array<double, 2>> left, right;
};
MemberSpans Spans(const Guard &guard, const ChainReading &reading, const ProviderMap &map,
                  std::size_t k);

// THE STATUS OF A POINT (S1.43; design note 4.4; P3-R3 Q3; W-p3c-11; round 19i FORM A,
// R19I-R36 (4), R37, R38): shares_r15.py device()'s labels (dc1395a6099f9570) with each
// member's status by member_status [PRi:200-229]: 'PLAIN' (a), 'FLAG-CTX' or 'OWN-TAIL'
// (e), 'WINDOW' (f), the facing model 'FACE' (b), a point of a TURN member's owned piece
// read code 1 'TURN|kind|x|letter' (the last such piece), a provided point of the first arm
// piece holding it 'ARM|kind|x|letter' (the provider's _inside, closed: sites
// prov:747-749), any other 'TURN' or 'OTHER' (d). No label carries a rounded angle. A
// developer field (R5): per point its label (an index of labels, in first use), per label
// its letter (a-f) and word.
struct PointStatus
{
  std::vector<std::string> labels, status;
  std::vector<char> letter;
  std::vector<int> label;
};
PointStatus StatusOf(const Guard &guard, const ChainReading &reading,
                     const ProviderMap &map, std::span<const double> q,
                     const ProviderReading &o, const ArmTable &table,
                     const StatementCalls &calls);

// member_status(cl, ar, p) [PRi:200-229] (FORM A; sites prov:st:1-3): a providing member's
// kind (UNMEASURED, COMPOUND, WINDOW, INHERITED, EXACT or NONE, as the map reads ar.cls), x
// (a COMPOUND / UNMEASURED member's shape: its vertex / fillet sub-clusters' tokens in
// chain order (a tie of positions: a fillet first), '+'-joined, the smaller of the two
// readings; any other member its first such sub-cluster's token; a token: the sub-cluster's
// own arm_class, '~' when inherited, the bare name when unmeasured) and its letter: EXACT b
// iff its class is PROVEN; INHERITED c iff a bracket of its class holds the first
// sub-cluster (a vertex bracket: of the class's side, lo < |theta| < hi by the guard);
// COMPOUND b iff its shape is a passing row (compound_proven); WINDOW f; else d.
struct MemberStatusReading
{
  std::string kind, x;
  char letter;
};
MemberStatusReading MemberStatus(const Guard &guard, const Member &cl, const ArmRecord &ar,
                                 bool metal_left, const ArmTable &table,
                                 const StatementCalls &calls);

// THE MAP'S LAYERS (identificationv2layers.cpp; rulings P3-R1, P3-R13; note 10.1, 10.4), of
// chains in P1's order, each given by its kept nodes as rows x, y, z (statement um): per
// chain planar (P2's PlanarChain, 'p2:plane'), its least and largest z (a planar chain's
// plane: the least, C9), its layer (-1 non-planar; P2's PlaneLayers over the planar chains'
// planes, 'p2:layer', link kLayerLinkUm, numbered by increasing z) and the layers it reads
// (its own; a non-planar chain every layer it meets: P2's LayersMet, 'p2:meets-lo' and
// 'p2:meets-hi', with the same link: P2-R27 (1), P3-R13); per layer its extent (least and
// largest plane) and its chains in their order.
// LayerLine: the named line (P1's load-line form).
struct ProviderLayers
{
  std::vector<std::uint8_t> planar;
  std::vector<double> zlo, zhi;
  std::vector<int> layer;
  std::vector<std::vector<int>> reads;
  std::vector<std::array<double, 2>> extent;
  std::vector<std::vector<std::size_t>> chains;
};
ProviderLayers LayersOf(const Guard &guard, std::span<const std::vector<double>> xyz);
std::string LayerLine(const ProviderLayers &layers);

// One chain as the map reads it: its guard and statement calls (the stage: one of each for
// every chain; the tests: each chain's replay) and its reading.
struct MapChain
{
  const Guard *guard = nullptr;
  const ChainReading *reading = nullptr;
  const StatementCalls *calls = nullptr;
};
// UncertainCorners of every chain (its map and its own corner rows) OVER THE RANKS, by the
// root's spread (identificationv2spread.hpp): a chain's members' part goes out in blocks
// of members with the chain's corner positions, its seam part with its reading; the root
// joins a chain's positions in the serial order and makes its rows. For the stage's
// chains alone: guards without a sink and calls for which IsProviderStageCalls holds,
// since the kernel binds ProviderStageCalls on its rank.
std::vector<CornerRows> UncertainCornersSpread(const RootSpread &spread,
                                               std::span<const MapChain> chains,
                                               std::span<const ProviderMap> maps,
                                               std::span<const CornerRows> own);
std::string UncertainCornersKernel(std::string_view item);
// classify's assembly [PRh:947-962] over the chains of ONE LAYER (P3-R1 (d)): every chain's
// corner rows, every map, the offsets over the layer's corner rows, the uncertain corners;
// the layer's chain i reads with ChainContext{&corners, i, prune, &table}.
struct LayerMaps
{
  LayerCorners corners;
  std::vector<ProviderMap> maps;
};
LayerMaps MapLayer(std::span<const MapChain> chains, const ArmTable &table, CtxPrune prune,
                   const RootSpread *spread = nullptr);
// A NON-PLANAR chain (P3-R1 (c); note 10.4, W5; W-p3c-14): its map read over the corner
// rows and uncertain corners of the layers it meets (met, with met_z each layer's least
// plane), each row's point (x, y, met_z) placed in the chain's own frame by place, given
// the chain's index in P1's order (each chain has its own frame: P2's ChainFrame at the
// stage), then over its own rows; no other chain reads them. It reads with
// ChainContext{&corners, own, prune, &table}.
using FramePlace =
    std::function<std::array<double, 2>(std::size_t chain, double x, double y, double z)>;
struct NonPlanarMap
{
  LayerCorners corners;
  ProviderMap map;
  std::size_t own = 0;
};
NonPlanarMap MapNonPlanar(const MapChain &chain, std::size_t index,
                          std::span<const LayerMaps *const> met,
                          std::span<const double> met_z, const FramePlace &place,
                          const ArmTable &table, CtxPrune prune);
// THE MAP OF EVERY CHAIN PER LAYER (P3-R1 (d)): MapLayer over each layer's chains, then
// MapNonPlanar of each non-planar chain over the layers it reads; per chain (P1's order)
// its map and the context it reads with (pointers into its own vectors: moved, never
// copied).
struct ProviderMaps
{
  ProviderMaps() = default;
  ProviderMaps(ProviderMaps &&) = default;
  ProviderMaps &operator=(ProviderMaps &&) = default;
  ProviderMaps(const ProviderMaps &) = delete;
  ProviderMaps &operator=(const ProviderMaps &) = delete;
  std::vector<LayerMaps> layers;
  std::vector<NonPlanarMap> non_planar;
  std::vector<const ProviderMap *> map;
  std::vector<ChainContext> context;
};
ProviderMaps MapByLayer(std::span<const MapChain> chains, const ProviderLayers &layers,
                        const FramePlace &place, const ArmTable &table, CtxPrune prune,
                        const RootSpread *spread = nullptr);

// P2's FRAME of every chain the statement read, as the map places a point (statement um):
// (x, y, z) . e1 and (x, y, z) . e2 of chains[chain].frame (P2's ChainFrame; summed in
// component order, contraction off, as P2's frame projects a node).
FramePlace FramePlaceOf(std::span<const StatementChainResult> chains);

// The statement calls the provider stage binds (ruling P3-R9): P2's own Read,
// SectionStretches and ArcLengthOf of identificationv2statement.hpp.
StatementCalls ProviderStageCalls();
// Whether every call of calls is ProviderStageCalls' own function (each target compared):
// then a kernel that binds ProviderStageCalls on its rank reads what calls read.
bool IsProviderStageCalls(const StatementCalls &calls);

// THE PROVIDER STAGE ON THE ROOT (design note 12; identificationv2providerstage.cpp; ruling
// P3-R25): of every chain of P2's result st (P1's order), LayersOf on raw (each chain's
// RawRows: the rows P2's plane rule reads), MapByLayer with P2's own Read,
// SectionStretches and ArcLengthOf (P3-R9) and P2's frames (FramePlaceOf) in the grid form,
// then ReadProvider and StatusOf at the chain's dump points (points: P2's, their s); one
// guard of st's X; seconds: the stage's on the root; the root's process high-water mark
// (B) before and after it: the seam's (provider.json's Run).
struct ProviderStageResult
{
  ProviderLayers layers;
  ProviderMaps maps;
  std::vector<ProviderReading> readings;
  std::vector<PointStatus> status;
  double seconds = 0.0;
  long high_water_before = 0, high_water_after = 0;
};
ProviderStageResult RunProviderStage(const StatementStageResult &st,
                                     std::span<const std::vector<double>> raw,
                                     std::span<const StatementDumpPoints> points,
                                     const ArmTable &table,
                                     const RootSpread *spread = nullptr);

// THE FILES OF PACKAGE P3's DUMP (design note 12.4; ruling P2-R29 (1): P1's test reads the
// pass's directory against P1's, P2's and this list), in the pass's directory beside
// theirs. Per chain (P1's order) its layer and least z, and CSR offsets (n + 1) into its
// pieces (a, b; prov; member), arm records (the member's reading cluster; ga, gb, mL, mR,
// tL, tR; cls; unmeas, near, envelope, mesh_dependent; open_tail -1 none, 0, 1), bands
// (a, b; source), tails (a, b, x, side; cls; member) and offsets (a, b, xe; cls; band);
// per point of P2's dump (statement_chain_points' CSR) ReadProvider's fields and the
// status letter and label; provider.json: the arm table's stamp, the guard's X, the layer
// line, the name lists the class columns index (-1 none) and the status labels.
inline constexpr std::array<std::string_view, 37> kProviderDumpFileNames = {
    "provider_chain_layer.npy",
    "provider_chain_zlo.npy",
    "provider_chain_pieces.npy",
    "provider_piece_ab.npy",
    "provider_piece_prov.npy",
    "provider_piece_member.npy",
    "provider_chain_arms.npy",
    "provider_arm_member.npy",
    "provider_arm_g.npy",
    "provider_arm_cls.npy",
    "provider_arm_flags.npy",
    "provider_arm_open_tail.npy",
    "provider_chain_bands.npy",
    "provider_band_ab.npy",
    "provider_band_src.npy",
    "provider_chain_tails.npy",
    "provider_tail.npy",
    "provider_tail_cls.npy",
    "provider_tail_member.npy",
    "provider_chain_offsets.npy",
    "provider_offset.npy",
    "provider_offset_cls.npy",
    "provider_offset_band.npy",
    "provider_prov.npy",
    "provider_prov_c.npy",
    "provider_prov_hits.npy",
    "provider_prov_band.npy",
    "provider_tail12.npy",
    "provider_tail12_cls.npy",
    "provider_arm_unm.npy",
    "provider_ctx12.npy",
    "provider_ctx12_cls.npy",
    "provider_ctx12_dom.npy",
    "provider_mesh_dep.npy",
    "provider_status.npy",
    "provider_status_label.npy",
    "provider.json"};
std::map<std::string, std::string> ProviderDumpFiles(const ProviderStageResult &stage,
                                                     double X, const ArmTable &table);
// The stage's console line (P1's form): chains, layers, points read by prov, the status
// letters' counts, the stage's seconds on the root.
std::string ProviderStageLine(const ProviderStageResult &stage);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_PROVIDER_HPP
