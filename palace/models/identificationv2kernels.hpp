// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_KERNELS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_KERNELS_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>
#include "models/identificationv2guard.hpp"

namespace palace::identv2
{

//
// THE SHARED KERNELS OF THE CLASS STATEMENT (package P2, design note 11.1 S1): what both
// stages call, one function per Python function: HatSum and the cubic B-spline of r6, its
// integral, the components of a station mask, the gap between two hulls, the distance along
// a chain. The arithmetic kernels are exported so that the bit canary reads them.
//

// THE ONE SUM RULE OF ROUND 19i (R19I-R4; guard_r19i.fsum_np, sum19i): a float sum of the
// statement or of the provider map is the CORRECTLY ROUNDED sum of its items, in any order:
// their exact sum held as non-overlapping partials (Shewchuk's expansion, as Python's
// math.fsum) rounded once, half to even; an exact zero is +0.0. Items not all finite: the
// IEEE answer (NaN, or the infinity of the one sign present); finite items whose partials
// overflow: numpy's pairwise sum (the file's np.sum fallback).
// THE FAST PATH (speed-up S-C): zero items are skipped (the exact sum is the same); when
// every item is finite and no partial can overflow (largest exponent field + the bits of
// the count <= 2044: every value of the grow stays below 1.0001 sum |x| < 2^1023) the
// answer is RN(S), one number whatever the algorithm; any other input is answered by
// FsumPartials. The same bits as FsumPartials on every input.
double Fsum(std::span<const double> items);

// The sum rule by Shewchuk's partials over every item (the routine of round 19i,
// unchanged): Fsum's fallback and the reference its tests compare with.
double FsumPartials(std::span<const double> items);

// Every prefix of the running sum correctly rounded (guard_r19i.cumsum_cr): out[i] =
// Fsum(items[0..i]); a sequence with an item that is not finite: np.cumsum's sequential
// prefixes (so are finite items whose prefix overflows, where the file stops). Under
// Fsum's condition a zero item repeats the prefix before it; else CumsumCrPartials.
std::vector<double> CumsumCr(std::span<const double> items);
std::vector<double> CumsumCrPartials(std::span<const double> items);

// A (rows x inner) times B (inner x cols), both row-major: each entry the Fsum of its
// rounded products A[i][k] B[k][j] (guard_r19i.matmul_cr).
std::vector<double> MatmulCr(std::span<const double> A, std::span<const double> B,
                             std::size_t rows, std::size_t inner, std::size_t cols);

// Fsum(items) over their count (guard_r19i.mean_cr).
double MeanCr(std::span<const double> items);

// A scalar's square as the pinned files write it (x ** 2 of a Python float or of a numpy
// float64 scalar): libm's pow(x, 2), which differs from x * x in the last bit on about
// 0.08 % of doubles; its exponent is read from a volatile, so that the compiler does not
// fold the call into x * x. (An array's ** 2 is numpy's x * x.)
double ScalarSquare(double x);

// The arithmetic kernels the bit canary reads (plain binary64, no fused form): a node's
// cross and dot of its unit chords (r6 _prep [r6h:56-60]), a chord's norm
// (np.linalg.norm(E, axis=1): sqrt(dx dx + dy dy)), the turning atan2(cross, dot).
double Cross(double ax, double ay, double bx, double by);
double Dot(double ax, double ay, double bx, double by);
double ChordNorm(double dx, double dy);
double Turning(double ax, double ay, double bx, double by);

// HatSum's kernel weight at x = |q - s| / st [r6h:88]: 2/3 - x^2 + 0.5 x^3 on [0, 1],
// (2 - x)^3 / 6 on (1, 2], else 0 (x^2 as numpy's square, x^3 as its pow).
double BSplineWeight(double x);

// _bspline_cdf(x, st) [10ah:1170-1174]: the integral from -inf to x of HatSum's kernel.
double BSplineCdf(double x, double st);

// classify_r6_h.HatSum [r6h:64-92]: f(x) = sum_i a_i K_h(x - x_i) / st, K the centred cubic
// B-spline of unit mass with knot step st = h / sqrt 2, evaluated over the nodes in its
// support (a loop unrolled k = ceil(3 h / T) + 1 periods each way, a stable sort); each
// sum by the one sum rule (r6_i:96).
class HatSum
{
public:
  HatSum(std::span<const double> s, std::span<const double> a, double h, bool closed,
         double T);
  std::vector<double> operator()(std::span<const double> q) const;
  double Step() const { return st_; }
  std::span<const double> Nodes() const { return x_; }
  std::span<const double> Weights() const { return a_; }

private:
  std::vector<double> x_, a_;
  double st_;
};

// The nodes of a loop unrolled 2 k + 1 times and stably sorted, as HatSum and _f_hat build
// them: the order (indices into the n nodes, repeated) and the positions s + j T.
struct UnrolledNodes
{
  std::vector<std::size_t> node;
  std::vector<double> x;
};
UnrolledNodes Unroll(std::span<const double> s, double h, bool closed, double T);

// classify_r6_h._components(mask, closed) [r6h:95-115]: runs of true in a station mask,
// (i0, i1) inclusive; on a loop a run may wrap (i0 > i1); full = the whole mask.
struct MaskRun
{
  std::size_t i0, i1;
  bool full;
};
std::vector<MaskRun> Components(std::span<const std::uint8_t> mask, bool closed);

// _comps_on(g, mask, T, closed) [10ah:327-333]: the components with their grid positions
// lo = g[i0] and hi >= lo (a loop component through the start unwrapped; a full one lo +
// T).
struct GridRun
{
  std::size_t i0, i1;
  double lo, hi;
};
std::vector<GridRun> CompsOn(std::span<const double> g, std::span<const std::uint8_t> mask,
                             double T, bool closed);

// _hull_gap(x, y, T, closed) [10ah:336-342]: the gap along the chain between two hulls
// (lo, hi), 0 when they touch or overlap (its three guarded calls 10a:261:9, 262:9,
// 263:36).
double HullGap(const Guard &guard, double x_lo, double x_hi, double y_lo, double y_hi,
               double T, bool closed);

// _dist_to(q, pts, T, closed) [10ah:1237-1244]: the distance along the chain from each q to
// the nearest of pts (inf when there is none).
std::vector<double> DistTo(std::span<const double> q, std::span<const double> pts, double T,
                           bool closed);

// THE POINT WINDOWS of a call's points (speed-up S-C, plan step 4): q sorted once (a
// stable sort, ties in input order). Of(lo, hi, T, closed) gives the positions of the
// points with lo <= q <= hi and, on a loop, those with fl(lo + T) <= q where lo <= 0 and
// those with q <= fl(hi - T) where hi >= T, each once; EVERY position when the points are
// not all finite, or on a loop when T is not positive, a point lies outside [0, T], hi - lo
// >= T, lo <= -T or hi >= 2 T. A caller skips the other points only where it holds the
// proof that its exact test rejects them (the margin's note: WindowMargin).
class PointWindows
{
public:
  explicit PointWindows(std::span<const double> q);
  std::span<const std::size_t> Of(double lo, double hi, double T, bool closed);

private:
  std::vector<std::size_t> order_, out_;
  std::vector<double> sorted_;
  bool finite_;
};

// The window's margin beyond a member's or an interval's ends [a, b]: m = 2 (ee + 1e-6 +
// 4 g) + 64 eps (T + |a| + |b| + ee), at least twice the reach D of any write (ee = ell +
// edge for Read's members, 0 for Inside's intervals; g the length guard gL).
double WindowMargin(double ee, double g, double T, double a, double b);

// THE PLANE RULE (ruling P3-R1 (a); test/identificationv2/statement/plane_rule.py; site
// 'p2:plane', kind L): a chain is PLANAR when the spread of its z (max - min, numpy's NaN
// propagation: a NaN reads non-planar) is within the length guard of zero; xyz holds its
// nodes as rows x, y, z in statement units. The one place P2's stages and P3 take a chain
// as planar; the caller names a non-planar chain.
bool PlanarChain(const Guard &guard, std::span<const double> xyz);

// THE LAYER RULE (ruling P3-R1 (b); plane_rule.py layers; site 'p2:layer', kind L): the
// layers of the PLANAR chains' plane heights z (statement um) by single linkage within link
// (the page's 0.5 um, kLayerLinkUm): each height's layer, numbered from 0 in increasing
// height. A non-planar chain links nothing: the caller leaves it out and reads the layers
// it meets.
std::vector<int> PlaneLayers(const Guard &guard, std::span<const double> z, double link);

// THE LAYERS A NON-PLANAR CHAIN MEETS (ruling P2-R27; P3-R1 (c); plane_rule.py meets; sites
// 'p2:meets-lo', 'p2:meets-hi', kind L): the chain's z range [zlo, zhi] (statement um)
// meets layer k of extent [lo[k], hi[k]] (the smallest and largest plane height of its
// planar chains) when lo[k] - link <= zhi and hi[k] + link >= zlo, each by the rule of a
// decision (within the guard it reads as at the threshold: met); the layers met, in
// increasing order. link: the layer rule's own (kLayerLinkUm).
std::vector<int> LayersMet(const Guard &guard, std::span<const double> lo,
                           std::span<const double> hi, double zlo, double zhi, double link);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_KERNELS_HPP
