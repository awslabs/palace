// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_CLAIMS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_CLAIMS_HPP

#include <array>
#include <cstdint>
#include <vector>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2items.hpp"

namespace palace::identv2
{

//
// THE CLAIMS OF K4 (P3b design note 8.4-8.6; base 13 identv2/claims.py): every Gamma piece
// is cut where its context can change; a claim is a maximal run of sub-intervals along a
// chain with one context SET and one run of the chain's curve. First K2, THE OWN LINE
// (note 8.5; base 13 claims.py:124-199): the own chain inside its local curve W(s) is no
// item; an own part outside W(s) counts where it comes strictly within D - tau_id.
//

// THE LOCAL CURVE W(s) = [s - a, s + b] OF K2 (base 13 local_extent [shape.py:29-176]) at
// the kept arclength s of a chain's kept polyline: from the point at s the walk goes each
// way to the first kept node that lies D or more from that point, or 2 D or more away in
// arclength (min(2 D, L / 2) on a loop of length L), or is the open chain's end node; W(s)
// ends where the walk's last segment leaves the ball of radius D about the point (at that
// node when it lies inside), at most the arclength limit away, on an open chain at most at
// its end. Returns {a, b}, each at least 0 (a loop shorter than the window: a + b = L).
std::array<double, 2> LocalExtent(const KeptPolyline &kept, double s, double D);

// Whether segment part of ItemSet is OWN to the piece (K2): a LINE / BENT part (its kept
// arclength ends finite) of the piece's own chain.
bool IsOwnPart(const GammaPiece &piece, const ItemBuild &build, std::int64_t part);

// K2'S PRESENCE (base 13 _own_presence [claims.py:124-166]): whether the own part [A, B]
// (a LINE / BENT segment of the chain, kept arclength u0 at A and u1 at B) counts at the
// chain's point x of kept arclength s: its remainder outside W(s) (and on a loop outside
// W(s) shifted by -L and +L) comes strictly within D - tau_id of x; never on a loop that
// W(s) covers whole (a + b >= L - tau_id).
bool OwnPartPresent(const KeptPolyline &kept, double s, const Point3 &x, const Point3 &A,
                    const Point3 &B, double u0, double u1, double D, double tau_id);

// K2'S CUTS (note 8.5; base 13 _own_chain_cuts [claims.py:169-199]): on every row of K3's
// segment intervals whose part is OWN to its piece (a LINE / BENT part of the piece's own
// chain: build.item_chain of its item is the piece's chain and build.seg_u0 is finite), the
// presence read at n = max(ceil((hi - lo - tau_id) / (D / 16)), 1) + 1 evenly spaced points
// of [lo, hi] and every change between two neighbours bisected to round-off (at most 200
// halvings): a cut (piece, piece-local s) at the last bracket's middle. A finder, symmetric
// in direction: two changes within D / 16 are missed (N3, counted at the gate through
// changing_rows, the own rows whose presence changes at all). kept: per chain of ChainSet.
struct OwnCuts
{
  std::vector<std::int64_t> piece;
  std::vector<double> s;
  std::int64_t own_rows = 0, changing_rows = 0;
};
OwnCuts OwnChainCuts(const std::vector<GammaPiece> &pieces,
                     const std::vector<KeptPolyline> &kept, const ItemBuild &build,
                     const PartIntervals &segment, double D, double tau_id);

// ONE OWN ROW OF K2'S CUTS (OwnChainCuts' row, which calls it): the own part [A, B] with
// its kept arclengths u0, u1, the row's [lo, hi] (clamped to the piece here), the piece and
// its chain's kept polyline; the cuts' piece-local s in the row's order and whether the
// presence changes at all. A pure function of its arguments.
struct OwnRowPart
{
  Point3 a, b;
  double u0 = 0.0, u1 = 0.0;
};
struct OwnRowCuts
{
  std::vector<double> s;
  bool changed = false;
};
OwnRowCuts OwnRowCutsOf(const GammaPiece &pc, const KeptPolyline &kp, const OwnRowPart &own,
                        double row_lo, double row_hi, double D, double tau_id);

// THE SWEEP OF K4 (note 8.4; base 13 sweep, _assemble [claims.py:41-99, 292-358]): every
// Gamma piece cut at its ends, at the ends of K3's segment and triangle rows and of K5's
// image rows, at the ends of its chain's runs and at K2's cuts; a sub-interval's context
// is the sorted ids (ItemSet's items, then the images: n_items + index; a continued line
// its LINE item) of the rows that cover it, an own row only where K2's presence holds at
// its midpoint, then K5's filter (FilterImages; its trunc_cond kept beside); its run the
// one of runs[chain] holding its midpoint. The slivers then resolved (ResolveSlivers). A
// CLAIM is a maximal run of sub-intervals of one chain with one run and one context,
// compared EXACTLY (note 14.2 P1, not base 13's two 64-bit sums); a loop's last claim joins
// its first when both agree (its t0 then < 0). Contexts are kept once per change along the
// pieces (context_ptr / context_ids, CSR; an entry a sliver left is kept, unused).
struct ClaimSweep
{
  // The sub-intervals in piece order: piece-local [s0, s1], run, context, claim.
  std::vector<std::int64_t> sub_piece, sub_context, sub_claim;
  std::vector<double> sub_s0, sub_s1;
  std::vector<std::int32_t> sub_run;
  std::vector<std::int64_t> context_ptr = {0};
  std::vector<std::int32_t> context_ids;
  std::vector<std::uint8_t> context_trunc_cond;
  // The claims in (chain, t0) order: [t0, t1] in kept-polyline arclength.
  std::vector<std::int32_t> chain, run;
  std::vector<std::int64_t> context;
  std::vector<double> t0, t1;
  // Counted: K2's cuts (own rows, rows whose presence changes) and the own rows' covers
  // left out at a sub-interval's midpoint.
  std::int64_t own_rows = 0, own_changing_rows = 0, own_cuts = 0, own_left_out = 0;
  // Counted (ResolveSlivers): the sliver runs, those split, and the splits whose point lies
  // more than tau_id from base 13's (note 14.2 P10).
  std::int64_t sliver_runs = 0, sliver_splits = 0, sliver_splits_moved = 0;
};
// own_cuts: K2's cuts when the caller made them (as OwnChainCuts makes them); null: made
// here.
ClaimSweep SweepClaims(const std::vector<GammaPiece> &pieces,
                       const std::vector<KeptPolyline> &kept,
                       const std::vector<std::vector<ChainRun>> &runs,
                       const ItemBuild &build, const ContextIntervals &intervals,
                       const ImageSet &images, const ImageFilter &filter, double D,
                       double tau_id, const OwnCuts *own_cuts = nullptr);

// THE SLIVERS OF K4 (note 8.6; base 13 _sliver_sources and _assemble's rebuild
// [claims.py:239-289, 306-332]; P3B-R7), on the sweep's sub-intervals before its claims: a
// maximal run of adjacent sub-intervals of one chain, each no longer than tau_id (never
// across a loop's start), takes the context and run of its left neighbour along the chain
// when every sliver of the run has both, else of its right neighbour when every sliver has
// its (on a loop the neighbour across the start is the other end's sub-interval unless that
// is a sliver itself); else, with both neighbours, the run SPLITS AT ITS EXACT HALF-LENGTH
// (the midpoint of its two ends, computed once; the sub-interval holding it cut there): the
// part before takes the left's, the part after the right's; with one neighbour, that one's.
// Counted in w: sliver_runs, sliver_splits and sliver_splits_moved (the split point more
// than tau_id from base 13's: the midpoint of the sub-interval where the run's cumulative
// length first reaches half of it).
void ResolveSlivers(ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                    const std::vector<KeptPolyline> &kept, double tau_id);

// THE CUT OF CLAIMS (base 13 split_claims [claims.py:362-410]; note 8.6): the claims of w
// cut at given kept arclengths, cuts[c] claim c's points, sorted, strictly inside (t0, t1)
// in its own unwrapped arclength (a claim across a loop's start, t0 < 0, reads its
// sub-intervals starting at or beyond t1 - tau_id one length back: the unwrap guard); every
// part keeps its parent's run and context, a sub-interval holding a cut is split there.
// Returns the cut sweep (its table and counts w's); parent: per new claim its claim in w.
ClaimSweep SplitClaims(const ClaimSweep &w, const std::vector<GammaPiece> &pieces,
                       const std::vector<KeptPolyline> &kept,
                       const std::vector<std::vector<double>> &cuts, double tau_id,
                       std::vector<std::int64_t> &parent);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_CLAIMS_HPP
