// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SECTIONS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SECTIONS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2claims.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2items.hpp"
#include "models/identificationv2spread.hpp"

namespace palace::identv2
{

// The root's spread (identificationv2spread.hpp): where one is given, the S2 reads of the
// section test are answered over the ranks; else by the caller alone. The same kernel.
class RootSpread;
class SpreadCall;

//
// THE SECTION TEST OF C2, PART ONE: THE S2 READING AND THE TAPER CUT (P3b design note 9.2,
// 9.3; base 13 identv2/s2r14.py, strata6.py:78-112, 171-196; rulings P3B-R7, R9, R16, R34,
// errata E10). S2 is read on the SECTION CANDIDATES only, the claims with no other reason
// (P3B-R34): the caller hands them (the full reason set, commit 5b, reads the others
// first). Lengths in mesh units; arclengths in the kept-polyline arclength of the chain.
//

// The S2 grid and kernel (note 16's K7, K8, K9, K10, K14; base 13 params.py:86-96).
inline constexpr double kS2EllSR = 2.0;        // ell_S / R, the kernel's length
inline constexpr double kS2SampleR = 0.03125;  // the quadrature's step / R (R / 32)
inline constexpr double kS2StationR = 0.125;   // the slope test's station step / R (R / 8)
inline constexpr double kS2DiffR = 0.0625;     // the centred difference's half-step / R
inline constexpr double kS2SecantR = 0.25;     // the centred secant's half-length / R
inline constexpr double kS2BandRel = 0.1;      // the S-TAPER band relative to gamma_max
inline constexpr double kGridTie = 1e-9;       // a grid point within kGridTie max(L, 1) of
                                               // a claim's end is that end
inline constexpr double kFaceGridR = 0.125;    // the face test's grid step / R (K21)

// The section test's inputs: R, the context reach D, tau_id, the slope limit gamma_max and
// the face items' reach r_o (K1, K3, K5, K6, K2); the content's quantum tau and the drive
// reach a_drive (K19, K12: the band, the facing keys).
struct S2Params
{
  double R = 1.0, D = 0.0, tau_id = 0.0, gamma_max = 0.0, r_o = 0.0;
  double tau = 0.0, a_drive = 0.0;
};

// THE OWN LINE OF S2-1 / S2-2 (note 9.2 (1); base 13 OwnLine [s2r14.py:38-65]): a chain's
// kept polyline read at kept arclength q, linear between its nodes (np.interp's form; a
// loop modulo L, an open chain clipped to [0, L]: its end's reading extended); its FRAME at
// q: u the unit centred secant x(q + H) - x(q - H) (H = R / 4; clipped to an open chain's
// ends), n_m the metal normal of the kept segment holding q (the last one starting at or
// before it) made orthogonal to u and unit, n_z = u x n_m.
struct OwnLine
{
  const KeptPolyline *kept = nullptr;
  std::vector<Point3> n_metal;  // per kept segment: P1's n_metal of its piece
  double H = 0.0;
  Point3 At(double q) const;
  std::array<Point3, 3> Frame(double q) const;  // {u, n_m, n_z}
};
OwnLine OwnLineOf(const KeptPolyline &kept, std::vector<Point3> n_metal, double R);

// Per kept segment of a chain, P1's n_metal of its piece (as GammaPieces reads it).
std::vector<Point3> KeptMetalNormals(const EdgeClassification &classification,
                                     const EdgeChain &chain);

// THE CHAIN'S ONE GRID (note 9.2 (3), 14.2 P5; base 13 Reading.grid [curve.py:319-339]):
// the points k step from the chain's canonical start (kept arclength 0) in [a - tie, b +
// tie], tie = kGridTie max(L, 1), sorted; an open chain's beyond its ends too; on a loop
// m L + k step in every period m, k step < L.
std::vector<double> ChainGrid(const KeptPolyline &kept, double a, double b, double step);

// WHAT S2 READS OF AN ITEM, per context id (ItemSet's items, then the images: n_items +
// index): its kind (an image its item's), its chain and run (a LINE / BENT item's: its
// index in runs[chain]; -1 else) and its segments (CSR), each with its kept arclength ends
// u0, u1 (a LINE / BENT part's; NaN else); a CONTINUED line's mirrored parts follow its own
// (u0, u1 NaN: no kept arclength).
struct S2Sources
{
  std::int32_t n_items = 0;
  std::vector<std::uint8_t> kind;
  std::vector<std::int32_t> chain, run;
  std::vector<std::int64_t> ptr = {0};
  std::vector<Point3> a, b;
  std::vector<double> u0, u1;
};
S2Sources BuildS2Sources(const ItemBuild &build, const ImageSet &images);

// The segments S2 reads of one item: ends A, B and the part [lo, hi] along each (length
// from A); a segment may appear once per part.
struct S2Segments
{
  std::vector<Point3> a, b;
  std::vector<double> lo, hi;
};

// K2 IN THE SECTION TEST (note 9.2; base 13 own_window_parts [strata.py:344-394]): the
// segments of context id i for the claim [t0, t1] of chain c; another chain's item or an
// image whole; the claim's own chain's item only outside the window [t0 - a(t0), t1 +
// b(t1)] of LocalExtent (shifted by -L, 0, +L on a loop), each remainder longer than
// tau_id one part, its mirrored parts none (they have no kept arclength).
S2Segments ItemSegmentsForClaim(const S2Sources &src, std::int32_t i, std::int32_t c,
                                double t0, double t1, const KeptPolyline &kept, double D,
                                double tau_id);

// THE NEAREST CROSSING OF S2-1 (note 9.2 (2), 14.2 P2 and P11; P3B-R16): a segment crosses
// q's normal plane when its ends lie on opposite sides of it or one on it (the sign test;
// both on it: its two ends); the crossing is the convex combination of its ends and counts
// inside its part [lo - tau_id, hi + tau_id], farther than tau_id from x(q) and within
// reach + tau_id; d = (V . n_m, V . n_z), V from x(q). The nearest: the smallest
// distance; a tie within tau_id the smaller |d_nm|, then |d_nz| (each within tau_id), then
// the larger d_nz, then d_nm (the canonical frame's signs; W-c5-2). tie: crossings within
// tau_id of the nearest that differ from it by more than tau_id.
struct S2Crossing
{
  bool found = false, tie = false;
  std::array<double, 2> d = {0.0, 0.0};
};
S2Crossing NearestCrossing(const OwnLine &own, double q, const S2Segments &segs,
                           double reach, double tau_id);

// THE S2 READ OF ONE CLAIM'S ITEMS AS A KERNEL OF THE ROOT'S SPREAD (identificationv2spread
// .hpp): the packed job (S2Params, the reach; the claim's grid: its station and its sample
// Samples, each q, X, F as vectors; the item count, then each item's S2Segments a, b, lo,
// hi as vectors) to the packed readings, one an item: ReadStations' own arithmetic on the
// job's numbers, wherever it runs.
std::string S2ReadItemsKernel(std::string_view item);

// THE S2 READS OF A PASS IN BATCHES OVER THE RANKS (the root's spread where given; each
// job read by S2ReadItemsKernel): a batch is sent once its jobs reach `bound` bytes, and
// its results are handed to `take` when the next batch is sent or at Finish, so that the
// root prepares a batch while the ranks read the one before (from 3 processes on: with P
// processes a batch of W seconds of reads then takes max(p, W / (P - 1)) for p + W / P,
// p the root's preparation of the next; at 2 the root's share W / 2 is the larger where p
// is shorter). The last batch, and every batch at 1 or 2 processes, is read by Run, the
// root reading its share, as soon as it is sent. take(first, results): the results of the
// jobs first, first + 1, ... (numbered in the order they were added), batch after batch;
// an empty job is not read (its result is empty). A batch whose call does not complete is
// read again on the root, job by job, so that a failure is raised as that read raises it.
// A pass left by an exception calls Abandon: the batch sent is taken (its failure raised)
// as it was before the next was prepared, the batch in preparation dropped. MEMORY: the
// root holds at most two batches' jobs (one with the ranks, one in preparation: at most
// 2 x (bound + the largest job)), and a caller that takes by job number (RunSectionTest,
// ReadBandContents) a record of about 100 bytes a job of the pass, to the pass's end.
class S2Batches
{
public:
  using Take = std::function<void(std::size_t first, std::vector<std::string> &&results)>;
  S2Batches(const RootSpread *spread, std::size_t bound, Take take);
  ~S2Batches();
  S2Batches(const S2Batches &) = delete;
  S2Batches &operator=(const S2Batches &) = delete;

  void Add(std::string job);
  void Finish();   // the last batch sent and every batch taken (more may be added after)
  void Abandon();  // the batch sent taken; the batch in preparation dropped

private:
  // The batch before taken, then the batch prepared sent: over the ranks while the root
  // goes on (pipelined), or to be read by Run, the root reading its share, when taken.
  void Send(bool pipelined);
  void TakeSent();  // the batch sent, if any: its results to take

  const RootSpread *spread_;
  std::size_t bound_, bytes_ = 0, added_ = 0;
  Take take_;
  std::vector<std::string> pending_;  // the batch in preparation
  // The batch sent: its first job's number, its size, its jobs that read and their places.
  std::size_t sent_first_ = 0, sent_count_ = 0;
  std::vector<std::string> sent_jobs_;
  std::vector<std::size_t> sent_at_;
  std::unique_ptr<SpreadCall> call_;  // the batch sent over the ranks, where it was
  bool in_flight_ = false, by_run_ = false;
};

// THE STATION READING OF S2-3..S2-7 for one (claim [lo, hi], item) (note 9.2 (3)-(5); base
// 13 station_reading [s2r14.py:111-151]): d at the chain's grid every R / 32 over [lo - 2
// h_K, hi + 2 h_K] (h_K = sqrt 2 ell_S); d_S = sum d K / sum K over the samples with a
// crossing, K the centred cubic B-spline of knot step ell_S / sqrt 2, summed in ascending
// arclength (14.2 P3); the STATIONS the claim's ends and the grid points every R / 8
// strictly inside (one within the grid tie of an end is that end); a WHOLE loop (t1 - t0 >=
// L - tau_id, lo its canonical node) its grid points over one period. gamma = |d_S(s + R /
// 16) - d_S(s - R / 16)| / (R / 8); verdict '-' (no crossing at the station or gamma not
// read), 'S' (gamma <= gamma_max) or 'T'; band where |gamma - gamma_max| <= 0.1 gamma_max
// or within h_K of a sample after which the crossing appears or leaves.
struct S2StationReading
{
  std::vector<double> station, gamma;  // gamma NaN where it is not read
  std::vector<char> verdict;
  std::vector<std::uint8_t> band;
  std::vector<std::array<double, 2>> d_s;  // d_S at the stations (NaN: none)
  std::int64_t ties = 0;                   // crossings decided by the tie rule
};
S2StationReading ReadStations(const OwnLine &own, const S2Segments &segs, double lo,
                              double hi, bool whole, double reach, const S2Params &p);

// THE S2 READING OF A CLAIM (note 9.2 (6); base 13 s2_items [s2r14.py:154-206]): every EDGE
// item of its context (LINE, C, F, W, DIEL; an image as its item's kind) read by
// ReadStations at the reach (D: the section test), K2 applied; per item off (the mean d_S
// over its stations with a reading), span (max - min), gamma (the largest; -inf, off and
// span 0 where none reads), ok (no 'T'), band (a banded station with a reading), seen (a
// station with a reading); per station the claim's combined flags: taper (any item 'T'),
// band (any item's banded station with a reading), taper_kinds (bits 1 << kind of the kinds
// reading 'T'). An item with no segment is not read; a claim with none has no stations.
struct S2ItemRecord
{
  std::int32_t item = -1;
  std::uint8_t kind = kItemLine;
  std::array<double, 2> off = {0.0, 0.0}, span = {0.0, 0.0};
  double gamma = 0.0;
  bool ok = true, band = false, seen = false;
};
struct S2ClaimReading
{
  std::vector<double> station;
  std::vector<std::uint8_t> taper, band, taper_kinds;
  std::vector<S2ItemRecord> items;
  std::int64_t ties = 0;
};
S2ClaimReading ReadClaimS2(const OwnLine &own, std::int32_t chain, double t0, double t1,
                           std::span<const std::int32_t> context, const S2Sources &src,
                           double reach, const S2Params &p);

// THE TAPER CUT'S PLAN (note 9.3; base 13 taper_pieces [s2r14.py:209-234] and the plan
// [strata6.py:93-105]) for a section candidate with 'T' stations: every run of consecutive
// 'T' stations extended by h_K a side and clipped to [t0, t1], those within tau_id joined,
// an end within tau_id of the claim's snapped to it; a piece's reason the smallest of its
// 'T' item kinds' (inside [a - tau_id, b + tau_id]: LINE -> TAPER, F / W -> METAL3D, C ->
// CUT, DIEL -> FACE), else TAPER.
struct TaperPiece
{
  double a = 0.0, b = 0.0;
  std::uint8_t reason = kReasonTaper;
};
std::vector<TaperPiece> TaperPlan(const S2ClaimReading &r, double t0, double t1,
                                  const S2Params &p);

// THE CUT (note 9.3, 8.6; base 13 apply_cut [strata6.py:171-196]): the claims of w with a
// plan split at its pieces' ends strictly inside (t0 + tau_id, t1 - tau_id) (SplitClaims);
// a part whose midpoint lies in a piece (within tau_id; the first in the plan's order) is
// that TAPER PIECE with its reason, the others SECTION RESTS. S_TAPER (P3B-R34 (ii),
// erratum E10): a rest or a piece of reason TAPER. K11 (P3B-R9): the rests shorter than 2
// h_K counted with their length.
inline constexpr std::int8_t kCutNone = -1, kCutRest = -2;
struct TaperCut
{
  ClaimSweep claims;
  std::vector<std::int64_t> parent;  // per claim its claim in w
  std::vector<std::int8_t> piece;    // kCutNone, kCutRest or a taper piece's reason bit
  std::vector<std::uint8_t> s_taper;
  std::int64_t cut_claims = 0, taper_pieces = 0, rests = 0, short_rests = 0;
  double short_rest_length = 0.0;
};
TaperCut CutTapers(const ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                   const std::vector<KeptPolyline> &kept,
                   const std::vector<std::vector<TaperPiece>> &plans, const S2Params &p);

// THE FACE TEST'S OWN GRID (note 9.1, K21; base 13 chain_table [offsets.py:79-118]; not
// S2's, MINOR-8): every kept segment of a chain in m = max(ceil(L_k / h), 1) equal parts
// from its start node (h = R / 8), an open chain's last node too; trapezoidal weights (half
// the spacing to each neighbour; a loop's cyclic).
struct FaceGrid
{
  bool loop = false;
  double L = 0.0;
  std::vector<double> s, w;
  std::vector<Point3> x;
};
FaceGrid FaceGridOf(const KeptPolyline &kept, double R);

// THE FACE TEST (note 9.1; base 13 face_test [offsets.py:231-243]): the height of the plane
// (P0, n) over the grid's points of [t0 - r_o, t1 + r_o] (a loop's unwrapped), smoothed by
// the S2 kernel with the weights, its slope d(d_S)/ds (the kernel's derivative) read at t0,
// t1 and the grid points inside [t0 - tau_id, t1 + tau_id]: passes while every one with
// kernel mass is at most gamma_max in magnitude (gamma_max on faces too), or with no point.
bool FaceTestPasses(const FaceGrid &grid, double t0, double t1, const Point3 &P0,
                    const Point3 &n, const S2Params &p);

// THE OTHER REASONS OF A CLAIM (note 9.1; base 13 section_test [strata6.py:58-77], PORT
// gone with decision 2493): BENT where its own run is BENT; in its context an END -> BENT,
// a BENT -> TURN-NEIGHBOUR, a TRUNC -> CUT (an image as its item's kind); an MFACE / DFACE
// whose plane fails the face test on [t0, t1] -> METAL3D / FACE. The bits of LIST Reason.
std::uint16_t OtherReasons(std::uint8_t run_kind, std::span<const std::int32_t> context,
                           const S2Sources &src, const ItemSet &items, const FaceGrid &grid,
                           double t0, double t1, const S2Params &p);

// THE CONTENT'S CODES AND QUANTUM (note 9.6, 12.8; K19): kind 0 LINE, 1 IMG-LINE (a LINE's
// image), 2 C, 3 F, 4 W, 5 DIEL (-1 another kind); a length in tau quanta rounded half to
// even (base 13's int(round(x / tau)), np.round's rule; note 14.2 P6).
inline constexpr std::int32_t kContentLine = 0, kContentImgLine = 1, kContentC = 2,
                              kContentF = 3, kContentW = 4, kContentDiel = 5;
// An entry's relation (12.8): none, the facing line on the claim's own conductor, another.
inline constexpr std::int32_t kRelationNone = 0, kRelationSame = 1, kRelationOther = 2;
std::int32_t ContentKind(std::uint8_t item_kind, bool image);
std::int32_t Quantum(double x, double tau);

// THE BAND CONTENT OF S0 (v) / K7 (note 9.4; base 13 band_content [strata6.py:118-162]):
// per SECTION claim, every item or image of kind LINE, BENT, END, C, F, W or DIEL with a
// segment within a_drive + 2 h_K of the claim's sub-segments (exact), not in its context
// and not its own run's item, read by S2 at reach a_drive on those segments whole; an item
// with a reading is INVARIANT when no station reads 'T' and its kind is an edge kind: (its
// mean offset and height in tau quanta, its kind as base 13's: an image a LINE, W-c5-8),
// else VARYING (counted). It never makes a claim non-section.
struct BandContent
{
  std::vector<std::array<std::int32_t, 3>> invariant;  // (off_q, h_q, kind)
  std::int64_t varying = 0;
};

// THE SECTION TEST'S REASONS AND CUT (note 9.1-9.3; base 13 section_test, apply_cut
// [strata6.py:48-112, 171-196]): every claim of w gets its other reasons; S2 is read on the
// candidates (none); a candidate with 'T' stations is cut by its plan; every part of a cut
// claim is tested again (its other reasons on its own span), a TAPER piece taking its
// reason, a rest read by S2 but not judged by gamma. Per claim of the cut: reasons (THE
// ANSWER), first (its smallest bit; -1 a section), flags (bits of ClaimSet.flags: S_TAPER
// by P3B-R34, a section claim with a banded station or a rest or TAPER piece of a cut;
// TAPER_NB, FlagTaperNeighbours; TRUNC_COND, its context's trunc_cond, note 7.4), a section
// claim's S2 records and band (the section content's input); counted: the S2 readings and
// the crossings' ties. s2_bound: the bytes of S2 jobs at which a batch of the reads is sent
// (S2Batches), the same in its band reads; a smaller one only splits the same reads.
struct SectionTest
{
  TaperCut cut;
  std::vector<std::uint16_t> reasons;
  std::vector<std::int8_t> first;
  std::vector<std::uint8_t> flags;
  std::vector<std::vector<S2ItemRecord>> items;
  std::vector<BandContent> band;  // per claim: a section claim's band (ReadBandContents)
  std::int64_t candidates = 0, ties = 0;
};
SectionTest RunSectionTest(const ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                           const std::vector<KeptPolyline> &kept,
                           const std::vector<std::vector<Point3>> &n_metal,
                           const std::vector<std::vector<ChainRun>> &runs,
                           const S2Sources &src, const ItemSet &items, const S2Params &p,
                           const RootSpread *spread = nullptr,
                           std::size_t s2_bound = kSpreadCallBytes);

// The band of every section claim of st (st.band, per claim of st.cut; empty on the
// others); own: per chain its own line. s2_bound (as RunSectionTest's): the bytes of S2
// jobs at which a batch of the reads is sent (S2Batches).
void ReadBandContents(SectionTest &st, const std::vector<GammaPiece> &pieces,
                      const std::vector<OwnLine> &own, const S2Sources &src,
                      const S2Params &p, const RootSpread *spread = nullptr,
                      std::size_t s2_bound = kSpreadCallBytes);

// TAPER_NB (note 9.5; base 13 taper_neighbours [strata6.py:199-214]; P3B-R16, R17): the
// bit on every SECTION claim within D (the exact distance of the two claims' sub-segments)
// of a claim whose FIRST reason is TAPER.
void FlagTaperNeighbours(SectionTest &st, const std::vector<GammaPiece> &pieces, double D);

// LIST ClaimSet (note 12.3) from the section test, its claims' rows in (chain, t0_k) order,
// flags as st.flags. t0_r, t1_r are P2's map's (4.3): filled at the join (commit 7), empty
// until then.
ClaimSet ClaimSetOf(const SectionTest &st);

// The conductor of each kept segment of a chain: DeviceConductors' of its first raw piece
// (12.4; base 13's ch.conductor, as KeptMetalNormals' n_metal).
std::vector<std::int32_t> KeptConductors(const DeviceConductors &conductors,
                                         const EdgeChain &chain);

// THE SECTION CONTENT (note 9.6, 12.8; base 13 section_contents, _facing_keys
// [strata.py:546-640]) of every SECTION claim of st.cut (empty on the others). entry: per
// S2 record SEEN, or unseen with a segment of its K2 parts within D + 2 h_K of the claim's
// sub-segments (exact: base 13's pairs, W-c5-9), (off_q, h_q, kind, side, relation,
// span_a_q, span_b_q, parity) of 12.8; a LINE (not an image) is read at its FOOT, its kept
// segment nearest the claim's midpoint (exact; within 1e-12 (1 + d) the nearer middle, then
// the lower segment): side the sign of its metal normal's product with the midpoint's kept
// segment's, relation SAME / OTHER by their kept segments' conductors. band: st.band's
// invariant entries; varying 1 when it counts one. THE CANONICAL SIGN: of the heights' two
// signs the smaller (sorted entries, sorted band) in base 13's tuple order (kinds by their
// NAMES, relations none < OTHER < SAME, parity last: W-c5-11), both stored in that order.
// facing: the keys (kind, Quantum(h)) of each facing triangle within a_drive (exact) of a
// sub-segment, h its least |height| over the sub-segment's start along the nz of the
// claim's first sub-interval's piece, tau < h < a_drive; a set, int32 pairs (kItemDFace /
// kItemMFace, g) in base 13's order, DFACE first (W-c5-10). Counted: the LINE entries
// whose relation differs when the midpoint lies ON a kept node and the segment before it
// is read (base 13 reads the one after; note 9.6, P3B-R7 (iii)).
struct SectionContent
{
  std::vector<std::array<std::int32_t, 8>> entry;
  std::vector<std::array<std::int32_t, 3>> band;
  std::uint8_t varying = 0;
  std::vector<std::int32_t> facing;
};
struct SectionContents
{
  std::vector<SectionContent> claim;
  std::int64_t node_relation_differs = 0;
};
SectionContents ReadSectionContents(const SectionTest &st,
                                    const std::vector<GammaPiece> &pieces,
                                    const std::vector<KeptPolyline> &kept,
                                    const std::vector<std::vector<Point3>> &n_metal,
                                    const std::vector<std::vector<std::int32_t>> &conductor,
                                    const S2Sources &src, const ImageSet &images,
                                    const FacingTriangles &facing, const S2Params &p);

// THE T1 HOMES (note 10.1, 12.8; base 13 build_owners' T1 [tiers.py:34-56]; P3B-R4, R9,
// R10, R16), LIST SectionHomes: the claims of st.cut in (chain, t0) order; a SECTION claim
// joins the home of the claim before it when their contents are equal (entry, band,
// varying, facing: base 13's exact equality, P3B-R9) and that claim ends on its chain
// exactly at its t0; else it starts a home; a non-section claim ends the run. One span a
// home (base 13's), in kept arclength: a loop span wrapping the start xi0 = t0 + L > xi1,
// the whole loop (t1 - t0 >= L - tau_id) xi0 == xi1 = t0 mod L; flags S_TAPER, TAPER_NB of
// any of its claims; no anchor.
SectionHomes BuildSectionHomes(const SectionTest &st, const SectionContents &contents,
                               const std::vector<KeptPolyline> &kept, double tau_id);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SECTIONS_HPP
