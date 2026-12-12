// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_STATEMENT_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_STATEMENT_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2firstorder.hpp"
#include "models/identificationv2fold.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2guard.hpp"
#include "models/identificationv2kernels.hpp"
#include "models/identificationv2statementconstants.hpp"

namespace palace::identv2
{

class RootSpread;

//
// THE CLASS STATEMENT OF IDENTIFICATION v2 (package P2, design note 3-4): the types that
// cross between its two stages and to the value-provider map (P3), and the functions of the
// pinned file (round 19h's classify_r10a_h.py [10ah] with classify_r6_h.py [r6h]) that more
// than one unit calls. Every field carries the pinned file's name; units are the file's
// (statement um, R = 1.9 um; angles in rad unless named deg). STAGE A ([10ah:600-715],
// worker A) fills ReadingAtoms; STAGE B ([10ah:716-949], worker B) reads them and fills
// ChainReading; Read [10ah:1247] reads a ChainReading at points. A first-order factor F
// (round 19h, R19H.A-2: per um; angles rad per um) stands beside every guarded quantity it
// feeds, named as the file names it; an absent factor is std::nullopt (the file's None),
// never 0.
//

// One chain as the statement reads it [10ah:1355-1360]: P its nodes as rows x, y in
// statement um (a loop without its first node repeated), closed, and metal_left (the metal
// to the LEFT of the node order: the suite's convention; a chip chain in its own 2D frame
// reads True).
struct StatementChain
{
  std::vector<double> P;
  bool closed = false;
  bool metal_left = true;
};

// The statement's input for one classification [10ah:1352-1363]: the chains, per chain the
// context nodes 'others' as rows x, y (the suite: every other chain's nodes; a chip: the
// other chains' kept nodes of the same plane within D R + gL, design note 2.3), and the
// guard's domain X (statement um: the exact filter's X of the whole mesh, scaled).
struct StatementInput
{
  std::vector<StatementChain> chains;
  std::vector<std::vector<double>> others;
  double X = 0.0;
};

// A vertex group of vertex_groups [10ah:296-326] (a component of {sign x Phi_V >=
// phi_corner} of one sign), or an ISOLATED sharp-node group of sharp_nodes [10ah:345-406]
// (soft): its node indices idx (in order along the chain), its extent a, b on the reading
// arclength, its sign (+1 / -1).
struct VertexGroup
{
  std::vector<std::size_t> idx;
  double a = 0.0, b = 0.0, sign = 0.0;
  bool soft = false;
};

// A 20-40-deg node group of sharp_nodes ('low' [10ah:366-369]): its hull lo, hi on the grid
// gV, nodes idx, sign, the peak of sign x Phi_V over it and its total turning |sum phi|,
// with their factors F_pk (FAtMax over the group: PQ7) and F_tot (FRun over its nodes:
// PQ8).
struct SharpGroup
{
  double lo = 0.0, hi = 0.0;
  std::vector<std::size_t> idx;
  double sign = 0.0, peak = 0.0, tot = 0.0;
  std::optional<double> F_pk, F_tot;
};

// A core of a concentration run [10ah:688-692]: its extent a, b on the run's unrolled grid
// positions and its largest C (deg).
struct Core
{
  double a = 0.0, b = 0.0, cmax = 0.0;
};

// A run of {C > c_lo} holding at least one core [10ah:680-715]: its cores in order, full
// (the whole loop), its station indices i0, i1 (inclusive; a loop's run may wrap, i0 > i1),
// the smallest C of each gap between two cores (gaps_c, deg), the factors of each core
// (F_cores: FAtMax of F_C over its stations, PQ12) and gap (F_gaps: FAtMax of -C, 0 for an
// empty gap), and the S-JOIN flags set by the next / the previous run (jn_out / jn_in)
// [10ah:705-714].
struct ConcRun
{
  std::vector<Core> cores;
  bool full = false;
  std::size_t i0 = 0, i1 = 0;
  std::vector<double> gaps_c, F_cores, F_gaps;
  bool jn_in = false, jn_out = false;
};

// The MC1 record of a polyline (record [10ah:952-985]): per chord its sagitta (statement
// um; NaN where none is recorded), b = S_chord x sag / R, and its joint value
// [10ah:986-1052].
struct ChordRecord
{
  std::vector<double> sag, b, joint;
};

// STAGE A's OUTPUT, THE CUT OF THE PIPELINE (design note 3.1, MINOR-4): the locals of
// classify_chain [10ah:600-715] that stage B reads, with every first-order field, and the
// MC1 record, which reads stage-A arrays only [10ah:942-945]. Indices refer to the reading
// polyline's n nodes; st is the concentration's station grid.
struct ReadingAtoms
{
  bool null = false;         // [10ah:605]: no length; read() returns code 0
  std::size_t m_in = 0;      // the input's chord count [10ah:603]
  std::vector<double> P;     // the reading polyline, rows x, y [10ah:613]
  std::vector<double> s, c;  // node arclengths, chord lengths
  double T = 0.0;            // its length
  std::vector<double> phi;   // node turnings (rad)
  bool closed = false;
  std::optional<std::vector<std::size_t>> keep_map;  // prepared chord -> reading chord
  std::vector<double> folds;                         // S-FOLD positions on s [10ah:258]
  // the named limit L-FOLD (R19I-R39 (2)): the chords below h = R / 32 that the collapse
  // reads (10a:144:12's reading), counted after the exact node filter and NTN
  std::size_t short_chords = 0;
  std::vector<double> Fi, Fo, Fn;  // PQ4 (Fk_i, Fk_o) and PQ5 Fn = Fi + Fo [10ah:613-615]
  std::vector<double> st;          // the straight-run station grid [10ah:616-643]
  std::vector<VertexGroup>
      groups;  // vertex groups + ISOLATED sharp groups, by a [10ah:649]
  std::vector<double> gV, PhiV,
      FPhiV;                      // the Phi_V grid, Phi_V (rad), its factor PQ6 [10ah:645]
  std::vector<VertexGroup> iso;   // the ISOLATED sharp groups [10ah:648]
  std::vector<double> chain_pts;  // positions of the CHAIN sharp nodes (S-POLY)
  std::vector<double> vband_pts;  // positions joining the S-VTX band
  std::vector<SharpGroup> chain_g;           // the CHAIN groups
  std::vector<std::array<double, 2>> hulls;  // every 20-40-deg group's (lo, hi)
  std::vector<std::uint8_t> isV, isV_rec;  // vertex nodes; those the record treats as such
  std::vector<double> phiD;          // phi with the vertex nodes 0: kS = HatSum(s, phiD,
                                     // ell_S R, closed, T) [10ah:668]
  std::vector<double> wA;            // arc_spread's half-widths per node [10ah:671]
  std::vector<double> C, F_C;        // the concentration (deg) on st and its factor PQ10
  double F_Cmax = 0.0;               // PQ11: the factor of C's min [10ah:678]
  std::vector<std::uint8_t> hi, lo;  // C > c_hi, C > c_lo on st (guarded) [10ah:679]
  std::vector<ConcRun> runs;         // sorted by their first core's a [10ah:703]
  ChordRecord record_c;              // record(phi, c, closed, p, isV_rec, (Fi, Fo)) [:942]
  ChordRecord record;                // the same given back through keep_map [10ah:943-945]
};

// conc_sum(s, a, w, h, closed, T) [10ah:578-599]: sum_i a_i (K_h * cell_i)(x), a node with
// w_i > 0 (guarded at 10a:491:10) a uniform density of mass a_i on s_i +- w_i, any other a
// point (HatSum bit for bit where no node is spread). Stage A reads k1 = ConcSum(.., ell)
// and k2 = ConcSum(.., 2 ell) for C; stage B rebuilds k2 from the atoms (s, phiD, wA). The
// spread nodes are added to the point nodes' HatSum in turn, as the pinned file adds them
// (10a_i conc_sum: a running sum, not a sum of the one sum rule).
class ConcSum
{
public:
  ConcSum(const Guard &guard, std::span<const double> s, std::span<const double> a,
          std::span<const double> w, double h, bool closed, double T);
  std::vector<double> operator()(std::span<const double> q) const;

private:
  // The spread nodes (box = w > 0, guarded once) and the point nodes' amplitudes.
  struct Spread
  {
    std::vector<std::uint8_t> box;
    std::vector<double> point_a;
  };
  static Spread Boxes(const Guard &guard, std::span<const double> a,
                      std::span<const double> w);
  ConcSum(Spread spread, std::span<const double> s, std::span<const double> a,
          std::span<const double> w, double h, bool closed, double T);
  HatSum base_;
  std::vector<double> xs_, xa_, xw_;
  double st_;
};

// A member's sub-cluster KEY [10ah:880-884] (the form P3 reads, 'subs'): its extent a, b,
// kind 'V' (a vertex) or 'F' (a fillet), theta (deg), L (R), mix, the centre cen of its own
// turning, cmax (deg), jnear (S-JOIN), mnear (S-MERGE band), n_hull (1), and the factors
// F_theta (PQ18, rad per um: the file's F_Th), F_mix (PQ17 / PQ18), F_cmax (PQ14; 0
// absent).
struct SubCluster
{
  double a = 0.0, b = 0.0;
  char kind = 'F';
  double theta = 0.0, L = 0.0, mix = 0.0, cen = 0.0, cmax = 0.0;
  bool jnear = false, mnear = false;
  int n_hull = 1;
  std::optional<double> F_theta, F_mix;
  double F_cmax = 0.0;
  std::optional<double>
      F_L;  // the factor of L (um per um; round 19i's F_L): P3's coded factors
};

// The code of a tail class of S-VTX-TAIL (tail_class [10ah:1119-1141]; P_DEFAULT['tail']):
// none (''), the measured rows V90x V45x V90c F2, or UNMEASURED; the dump's int8 code.
enum class TailCode : std::int8_t
{
  kNone = 0,
  kV90x,
  kV45x,
  kV90c,
  kF2,
  kUnmeasured
};

// THE MEMBER CLASSES [10ah:916-920].
enum class MemberClass : std::uint8_t
{
  kTurn,
  kWindow
};

// A member (a cluster of res['clusters'], TURN or WINDOW) [10ah:916-920]: its owned extent
// a, b and open_end (an open chain's end inside it), cls and why (the first reason, ''
// none: S-LMAX S-THMAX S-MIX S-NSUB S-LCAP S-DEV), its sub-cluster keys, the template atoms
// ts, tt and arm curvatures kap (rad per um), template_dev dev (R), the tail class, b_dev =
// s_dev dev and b_dev_type (SA, MS, MA), theta (deg, the keys' sum), L (R; NaN unless one
// key), ctx (R; the nearest other chain's node within D R, none beyond), n_merged, mnear
// and the seam names near (sorted; S-CONC, S-JOIN, S-DEV appended in the file's order).
struct Member
{
  double a = 0.0, b = 0.0;
  bool open_end = false;
  MemberClass cls = MemberClass::kTurn;
  std::string why;
  std::vector<SubCluster> subs;
  std::vector<double> ts, tt, kap;
  double dev = 0.0;
  TailCode tail = TailCode::kNone;
  double b_dev = 0.0;
  std::array<double, 3> b_dev_type{};
  double theta = 0.0, L = 0.0;
  std::optional<double> ctx;
  int n_merged = 0;
  bool mnear = false;
  std::vector<std::string> near;
  bool ring =
      false;  // W (R19I-R8): the loop's one member read periodically (no end, no origin)
};

// One section stretch of the 'cut' density (SectionDensity [10ah:1176-1233]): (lo, hi) on
// the unrolled axis and the HatSum of its own nodes ys (sorted) with weights w (each kernel
// cut at the stretch ends and renormalised), width ell_S R, open; empty: no own node.
struct SectionPart
{
  double lo = 0.0, hi = 0.0;
  std::vector<double> ys, w;
};

// The section density ks of a reading (res['ks']): the 'cut' parts, or for a loop with no
// member the r9 form [10ah:925-927], one periodic HatSum(s, phi (1 - wsum), ell_S R) whose
// node weights periodic_a holds; own_total = the stretches' own turning; fallback = a2's
// count (0 under 'cut'). Read evaluates it ([10ah:1226-1233]; its sites 10a:1105:23, 1106).
struct SectionDensityReading
{
  bool periodic = false;
  std::vector<double> periodic_a;
  std::vector<SectionPart> parts;
  double own_total = 0.0;
  int fallback = 0;
};

// THE PER-CHAIN INTERFACE (S1.21; design note 4.1; ruling P3-R2): classify()'s res
// [10ah:946-949] for one chain, everything the value-provider map reads included. STAGE A's
// fields sit in atoms under the file's names (res['P'] = atoms.P, res['PhiV'] = atoms.PhiV,
// res['F_io'] = (atoms.Fi, atoms.Fo), res['record'] = atoms.record, ...); STAGE B fills the
// rest: the members (res['clusters']), the section density ks, the cells (wl, wr per node),
// n_closing, loop_window ('' none, S-LOOP or S-ALL), loop_band and cons (deg). p = the
// constants the chain was read with, metal_left its key (res['p']['metal_left']), guard_X
// the guard's domain (res['guard_X']).
struct ChainReading
{
  ReadingAtoms atoms;
  std::vector<Member> clusters;
  SectionDensityReading ks;
  std::array<std::vector<double>, 2> cells;
  int n_closing = 0;
  std::string loop_window;
  bool loop_band = false;
  double cons = 0.0;
  StatementDefaults p = kStatementDefaults;
  bool metal_left = true;
  double guard_X = 0.0;
};

// THE PER-POINT READING (read() [10ah:1247-1350]) at points q of the reading arclength:
// code (0 SECTION, 1 TURN, 2 WINDOW), theta (deg) and L (R) of the sub-cluster holding a
// TURN point (NaN elsewhere), nsub, kR (the section curvature x R; NaN off SECTION points),
// band = mask > 0, mask (the seam bits, kSeamBits), coarse (COARSE-CURVE), poly (S-POLY),
// tail and its class (S-VTX-TAIL).
struct PointReading
{
  std::vector<std::int8_t> code;
  std::vector<double> theta, L;
  std::vector<int> nsub;
  std::vector<double> kR;
  std::vector<std::uint8_t> band;
  std::vector<std::uint32_t> mask;
  std::vector<std::uint8_t> coarse, poly, tail;
  std::vector<TailCode> tail_cls;
};

// suite_read's view of one chain [10ah:1364-1372]: its TURN members only (a, b, ts, tt,
// band = near or mnear, kind = the keys' kinds joined by '+'), sag (the record's), T, cons,
// and the whole reading (res).
struct SuiteMember
{
  double a = 0.0, b = 0.0;
  std::vector<double> ts, tt;
  bool band = false;
  std::string kind;
};
struct SuiteReading
{
  std::vector<SuiteMember> members;
  std::vector<double> sag;
  double T = 0.0, cons = 0.0;
  ChainReading res;
};

//
// THE STATEMENT'S FUNCTIONS THAT MORE THAN ONE UNIT CALLS (one C++ function per Python
// function; the defining unit in brackets; every one takes the classification's Guard).
//

// r6 _prep(P, closed, tau) [r6h:39-62] (identificationv2polyline.cpp): nodes within tau of
// the last kept one dropped (r6:38:11), a loop's last node near its first dropped
// (r6:41:33), then the chords c, arclengths s, length T and turnings phi (Turning of the
// unit chords).
struct PreparedChain
{
  std::vector<double> P, s, c, phi;
  double T = 0.0;
};
PreparedChain PrepareChain(const Guard &guard, std::span<const double> P, bool closed,
                           double tau);

// STAGE A (identificationv2reading.cpp): classify_chain [10ah:600-715] up to the members,
// and the record [10ah:942-945].
ReadingAtoms StageA(const Guard &guard, const StatementChain &chain,
                    const StatementDefaults &p = kStatementDefaults);

// STAGE B (identificationv2windows.cpp): classify_chain [10ah:716-949] from the atoms;
// others the chain's context nodes (rows x, y) for the member context ctx [10ah:801-815].
ChainReading StageB(const Guard &guard, ReadingAtoms atoms, std::span<const double> others,
                    bool metal_left, const StatementDefaults &p = kStatementDefaults);

// classify(chains) [10ah:1352-1363] (identificationv2read.cpp): the Guard set once from X
// (sink: the test-only record; null in the product), StageA then StageB per chain.
// spread (given, with no sink: the root's open spread, identificationv2spread.hpp): the
// chains are read over the ranks (identificationv2readingpack.hpp), each reading the
// root's own to the bit.
std::vector<ChainReading> Classify(const StatementInput &input, GuardSink *sink = nullptr,
                                   const RootSpread *spread = nullptr);

// read(res, q) [10ah:1247-1350] (identificationv2read.cpp).
PointReading Read(const Guard &guard, const ChainReading &reading,
                  std::span<const double> q);

// Read's two chain-level parts, which read no point (speed-up S-C, plan step 3): the
// stations whose concentration is in the S-CONC band and the S-VTX band points. A caller
// that reads one chain many times makes them once (ReadBandsOf) and reads with them: the
// same PointReading as Read's, which makes them at each call (a guard sink records them
// there, in the file's order: the records' reader uses Read).
struct ReadBands
{
  std::vector<double> conc, vtx;
};
ReadBands ReadBandsOf(const Guard &guard, const ChainReading &reading);
PointReading ReadWithBands(const Guard &guard, const ChainReading &reading,
                           const ReadBands &bands, std::span<const double> q);

// suite_read(chains) [10ah:1364-1372] (identificationv2read.cpp).
std::vector<SuiteReading> SuiteRead(const StatementInput &input, GuardSink *sink = nullptr);

// plateau, in_span, owned [10ah:487-507] (identificationv2members.cpp): r6's turning weight
// of a hull [a, b] (1 on the hull +- ell / 2, linear to 0 at +- ell); the nodes on [a, b]
// (sites 10a:405:10, 406:12, 406:30; numpy's '&': both sides read) with their positions on
// a's unrolled axis; the nodes a member OWNS (an open end: a node at the cut is the next
// one's).
struct SpanMask
{
  std::vector<std::uint8_t> mask;
  std::vector<double> pos;
};
std::vector<double> Plateau(std::span<const double> s, double T, bool closed, double a,
                            double b, double ell);
SpanMask InSpan(const Guard &guard, std::span<const double> s, double T, bool closed,
                double a, double b);
SpanMask Owned(const Guard &guard, std::span<const double> s, double T, bool closed,
               double a, double b, bool open_end = false);

// arc_length_of(L) [10ah:426-430] (identificationv2members.cpp): the fine arc length of a
// fillet of read length L (um) by the table _LA / _LR [10ah:421-423] (61 rows, made once).
double ArcLengthOf(double L_um);
// _f_la(th, L, kpk = 0, F_L, F_th) [10a_i:504-517] (19i v2 (F), R19I-R23 (i)): the factor
// (um per um) of fillet_length's La for the provider's coded factors (kpk = 0: the arc's
// own curvature branch is not reached): none when L carries no factor; 0 when L + gL F_L
// <= L0; else the ONE-SIDED slope, the largest |slope| of the table's segments that
// [L - gL F_L, L + gL F_L] meets, times F_L.
std::optional<double> FArcLength(const Guard &guard, double L_um,
                                 std::optional<double> F_L);

// r6 _near(p, L, th, mix, F_th, F_mix) [r6h:306-315] (identificationv2windows.cpp): the
// seams a sub-cluster key lies near: S-LMAX (|L - L_max| within band x L_max, r6:304:7),
// S-THMAX
// (|theta| within 20 deg of Theta_max, r6:306:7, raised by F_th), S-MIX (within 0.1 of
// mix_max, r6:308:7, raised by F_mix), in that order.
std::vector<std::string> Near(const Guard &guard, double L, double theta, double mix,
                              std::optional<double> F_th, std::optional<double> F_mix,
                              const StatementDefaults &p = kStatementDefaults);

// template_dev(P, s, T, closed, a, b, ts, tt) [10ah:108-133] (identificationv2windows.cpp):
// the largest distance (R) between the polyline over [a, b] and the curve of turning atoms
// (ts, tt), after a least-squares rigid fit (site 10a:105:7; the count 10a:109:34).
double TemplateDev(const Guard &guard, std::span<const double> P, std::span<const double> s,
                   double T, bool closed, double a, double b, std::span<const double> ts,
                   std::span<const double> tt);

// cell_frac(s, cw, T, closed, A, B, pt) [10ah:1101-1117] (identificationv2cells.cpp): the
// fraction f of each node's cell [s - wl, s + wr] inside [A, B] (a loop: modulo T) and the
// centre cen of that piece; a node of no cell is a point: pt (its owned() mask) decides.
struct CellFraction
{
  std::vector<double> f, cen;
};
CellFraction CellFrac(const Guard &guard, std::span<const double> s,
                      const std::array<std::vector<double>, 2> &cw, double T, bool closed,
                      double A, double B, std::span<const std::uint8_t> pt);

// section_stretches(ext, T, closed) [10ah:1144-1167] (identificationv2cells.cpp): the
// complement of the members' owned extents ext on the chain, (lo, hi) with lo < hi.
std::vector<std::array<double, 2>>
SectionStretches(const Guard &guard, std::span<const std::array<double, 2>> ext, double T,
                 bool closed);

// tail_class(keys, p) [10ah:1119-1141] (identificationv2read.cpp): a member's S-VTX-TAIL
// class from its sub-cluster keys (metal_left: p['metal_left']).
TailCode TailClass(const Guard &guard, std::span<const SubCluster> keys, bool metal_left,
                   const StatementDefaults &p = kStatementDefaults);

//
// THE STATEMENT STAGE ON A MESH (identificationv2statementstage.cpp; design note 2.2
// (c), 2.3, 4.2, 8): after P1's chains, on the root. Its output is what P3 and P4 read.
//

// THE PROFILE LINE of version 1 (ruling P2-R2; design note 8.4): the statement reads at
// R = 1.9 um only: |R_um / 1.9 - 1| <= kProfileUnitTolerance; otherwise a named stop.
bool ProfileAccepted(double R_um);

// A chain's 2D frame (design note 2.3): z_plane by PlanarChain (ruling P3-R1 (a)); a chain
// in a plane z = const reads (x, y) as they are (z its raw nodes' smallest z); any other
// plane reads in the basis e1, e2 of its normal (the fold page's FP-NORM / FP-NAXIS form,
// FrameOffZPlane; ruling P2-R27 (2)), planar when every node lies within the length guard
// of it.
struct ChainFrame
{
  bool planar = true, z_plane = true;
  double z = 0.0;
  std::array<double, 3> e1{1.0, 0.0, 0.0}, e2{0.0, 1.0, 0.0}, normal{0.0, 0.0, 1.0};
};

// The component of p along a frame's unit vector e, as the statement projects a node into
// its chain's frame and the provider places a point there (FramePlaceOf): summed in
// component order, p[0] e[0] + p[1] e[1] + p[2] e[2] (contraction off).
double FrameAlong(const std::array<double, 3> &p, const std::array<double, 3> &e);

// One chain's reading on the mesh: P1's chain index (ChainSet order), its frame, P1's kept
// raw indices in walk order and per kept node its reading arclength (statement um; the
// position map q <-> kept node, design note 4.2), and the reading.
struct StatementChainResult
{
  std::size_t chain = 0;
  ChainFrame frame;
  std::vector<std::size_t> kept;
  std::vector<double> kept_s;
  ChainReading reading;
};

// WHERE ON THE KEPT POLYLINE A READING COORDINATE LIES (ruling P2-R39: the one place of the
// rule; the dump's points and P3b's run ends read it). kept_s: the kept nodes' arclengths
// (statement um, in the chain's frame), loop: the chain's loop flag, T: its length
// (KeptPolylineLength). Kept segment j runs from kept node j to node j + 1 (a loop's last,
// n - 1, back to node 0); fraction in [0, 1] along it, linear in s. A loop reads s modulo
// T; an open chain's s before its start reads segment 0 at 0, beyond its end the last
// segment at 1. A COORDINATE ON A KEPT NODE TAKES THE SEGMENT THAT STARTS THERE, at
// fraction 0 (of kept nodes at one coordinate, the last one's); the last node of an open
// chain takes the last segment at 1. A segment of zero length reads 0; under two kept
// nodes: segment 0 at 0.
struct KeptPosition
{
  std::size_t segment = 0;
  double fraction = 0.0;
};
KeptPosition KeptPositionAt(std::span<const double> kept_s, bool loop, double T, double s);

// The kept polyline's length (statement um): kept_s's last; a loop adds its closing chord
// from the last kept node of ch to the first (the chain's frame; scale = 1.9 / R).
double KeptPolylineLength(const EdgeClassification &c, const EdgeChain &ch,
                          const ChainFrame &frame, std::span<const double> kept_s,
                          double scale);

// The stage's result: the scale 1.9 / R (kept nodes, nondimensional, x scale = statement
// um; ruling P2-R2), the guard's domain X in statement um (the filter's X x scale), every
// chain's reading in ChainSet order, the chains off the z planes not within the length
// guard of their own plane (read in it anyway; counted in the console line), and the
// stage's seconds and root peak (stage.json, P1's keys).
struct StatementStageResult
{
  double scale = 0.0, X = 0.0;
  std::vector<StatementChainResult> chains;
  std::vector<std::size_t> non_planar;
  double seconds = 0.0, peak_gb = 0.0;
};

// THE STATEMENT'S DUMP (design note 9.1; ruling P2-R5 (b);
// identificationv2statementdump.cpp): per chain (ChainSet order) CSR offsets into the
// points and into the members; per point (the kept nodes and the member ends, in the
// caller's order: StatementDumpPoints) s (reading arclength, statement um), xyz (mesh
// units) and Read's fields; per member a, b, ts and tt (one CSR per member), band (near
// non-empty or mnear), kind (its keys' kinds 'V' / 'F' in order, CSR), cls and reason
// (why's seam code: its index in kSeamBits + 1, 0 none); per UNDECIDED / DIEL-UNDECIDED
// edge of the fold decision its reading. Indices are ranks in orders of positions: the
// bytes are the same at every rank count and partition.
struct StatementDumpPoints
{
  std::vector<double> s, xyz;
  PointReading reading;
};
struct StatementDump
{
  std::vector<std::int64_t> chain_points, chain_members, member_t, member_kinds;
  std::vector<double> s, xyz, theta, L, kR, member_a, member_b, member_ts, member_tt;
  std::vector<std::int8_t> code, tail_cls, member_kind, member_reason;
  std::vector<std::int32_t> nsub;
  std::vector<std::uint8_t> band, coarse, poly, tail, member_band, member_cls;
  std::vector<std::uint32_t> mask;
};
StatementDump StatementDumpArrays(const StatementStageResult &stage,
                                  std::span<const StatementDumpPoints> points);
// Every file of the dump by name with its bytes (.npy files; P1's WriteEdgeStageDump writes
// them): the arrays above and, per edge of folds, edge, diel, answer (FoldAnswer: 0 SMOOTH,
// 1 FOLD), code at M, kept length, the second form's branch_tie, walks and tie_bound, kind
// (FoldKind: 0 SMOOTH, 1 FOLD-TURN, 2 FOLD-WINDOW, 3 FOLD-SHORT) and after (FoldAfter: 0
// INTERIOR, 1 F, 2 F_box, 3 DIEL, 4 dropped), one byte each, the fold page's names
// (FoldReading; ruling P2-R34); and fold_perimeter.json, the text FoldPerimeterFile makes
// (ruling P2-R33). The fold's rows are P1's undecided rows (undecided_edge.npy), in P1's
// order (ruling P2-R37).
std::map<std::string, std::string> StatementDumpFiles(const StatementDump &dump,
                                                      const FoldDecision &folds,
                                                      const std::string &fold_perimeter);

// A chain's raw nodes as rows x, y, z in statement units (x scale): the plane rule's input
// (base 13 planar_z reads the chain's own nodes). ClassifyChains decides each chain's
// plane, layer and met layers on these rows; package P3's stage forms its layers from the
// same rows (ruling P3-R25 (Q2): one rule on one input).
std::vector<double> RawRows(const EdgeClassification &c, const EdgeChain &ch, double scale);

// THE STATEMENT'S INPUT (ruling P3-R25 (Q1): ClassifyChains split, no change of behaviour):
// the stage's result before the reading (scale, X, every chain's frame, kept nodes and
// their arclengths, the chains off the z planes), the statement's input of every chain read
// and their indices in P1's order. ClassifyStatementInput reads the input (Classify) into
// the result; ClassifyChains is StatementInputOf, then ClassifyStatementInput. The seam
// runs package P3's needle check on the input between the two.
struct StatementStageInput
{
  StatementStageResult result;
  StatementInput input;
  std::vector<std::size_t> read;
};
StatementStageInput StatementInputOf(const EdgeClassification &classification,
                                     const ChainSet &chains, double X, double R);
StatementStageResult ClassifyStatementInput(StatementStageInput stage,
                                            const RootSpread *spread = nullptr);

// THE STATEMENT ON P1's CHAINS (ClassifyChains; design note 1.1 (c), 2.3, 8.1): each kept
// chain scaled, put in its frame, its context the other planar chains' kept nodes of its
// layer within D R + gL (a k-d tree per layer, identificationv2kdtree.hpp; the guarded
// compare at 10a:815:86 decides; a chain off the z planes: the kept nodes of the layers it
// meets within D R + gL in 3D, in its frame, and it is no other of any chain), read by
// StageA and StageB; X and R in the classification's units.
StatementStageResult ClassifyChains(const EdgeClassification &classification,
                                    const ChainSet &chains, double X, double R);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_STATEMENT_HPP
