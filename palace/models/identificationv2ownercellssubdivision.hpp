// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_SUBDIVISION_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_SUBDIVISION_HPP

#include <array>
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellscut.hpp"

namespace palace::identv2::owners
{

//
// THE CERTIFIED SUBDIVISION OF ONE TARGET ELEMENT (design note version 7, 4.1, 4.2, 4.3b,
// 4.5-4.7; C4, C8, C16, C17, C20, C23, C29, C30): the element's flat triangles, each split
// into leaves until every leaf is OUTSIDE N, inside N with ONE owner, a leaf in a wall
// (TIE), cut exactly (4.3, 4.3b), or at the floor tau_int (UNCERTIFIED, counted in no
// owner). Plain binary64 arrays; no mesh; contraction off (palace/CMakeLists.txt).
//

// C17: a curved target element (order >= 2, or a quadrilateral that is not flat) is a
// named stop of the switch-on path in v1 (P4-R6).
inline constexpr std::string_view kStopCurvedTargetElement = "CURVED-TARGET-ELEMENT";

// P4-R46: a target element whose flat triangles' face frames are not finite (two corners
// at one point; sides so small that a length or the normal underflows; a normal that
// overflows; a quadrilateral whose normal at its smallest vertex is not finite and above
// zero) is degenerate, not curved: raw and counted by this word, never cut.
inline constexpr std::string_view kStopDegenerateTargetElement =
    "DEGENERATE-TARGET-ELEMENT";

// C4: tau_int, the leaf floor, 1e-3 R (PROVISIONAL, P4-R8; basis none: measured at the
// code lane's gate by U and b_int).
inline constexpr double kLeafFloorOverR = 1e-3;

// The flat triangles of a target element (design note 4.1, C16, C23): a triangle as itself;
// a quadrilateral (vertices in their cyclic order) whose vertex opposite the
// lexicographically smallest one lies within delta of the plane of the smallest one and its
// two neighbours: the two triangles at the smallest vertex. Each triangle's vertices in
// lexicographic order, the two triangles in the lexicographic order of their vertices.
// Anything else (order >= 2, a quadrilateral that is not flat, another vertex count): the
// named stop kStopCurvedTargetElement with the element's vertices; a degenerate element
// (above): kStopDegenerateTargetElement. PRECONDITION OF THE
// CALLER (P4-R40): every triangle given here carries ONE polynomial density (below); a flat
// parallelogram's field is one on each half; a flat non-parallelogram quadrilateral's is
// not (its map is bilinear: the field is no polynomial on either half): it is accepted here
// unflagged, and the caller (commit 5's mesh unit) stops it by name or bounds its error
// (NOTES W26).
struct TargetTriangles
{
  NamedStop stop;
  std::vector<std::array<Point3, 3>> triangles;
};
TargetTriangles FlatTriangles(std::span<const Point3> vertices, int order, double delta);

// A part of the element in its triangle's face frame: a cut part (4.3), or a whole leaf
// with one owner, OUTSIDE N (kPartOutside) or UNCERTIFIED (kPartUncertified).
inline constexpr std::int32_t kPartUncertified = -2;
struct ElementPart
{
  std::int32_t triangle = 0;
  CutPart cut;
};

// An uncertified leaf (4.5 (ii), 4.7): its vertices in the face frame, its area, the
// owners within reach of it (U_o: an owner segment at d with d - r_L < R + delta from its
// centroid) and why its own cut was not exact: kFloor (4.5: no exact cut of its sites),
// kAreaNet (P4-R44: its exact cut's parts did not sum to it), kSitePremise (P4-R45: a
// kept node without an incident candidate segment inside the candidates' range).
enum class UncertifiedCause : std::int8_t
{
  kFloor,
  kAreaNet,
  kSitePremise
};
struct UncertifiedLeaf
{
  std::int32_t triangle = 0;
  std::array<Point2, 3> v{};
  double area = 0.0;
  std::vector<std::int32_t> owners;
  UncertifiedCause cause = UncertifiedCause::kFloor;
};

// The element's certified subdivision: its triangles' frames and roots (the triangle in
// its frame, counter-clockwise), the parts, the uncertified leaves and the counts (every
// leaf tested, the leaves cut exactly, the roots split, the leaves split by 4.3b's area
// check, the exact cuts refused by the area net (P4-R44) and the leaves refused by the
// site premise (P4-R45)).
struct ElementCells
{
  NamedStop stop;
  std::vector<FaceFrame> frames;
  std::vector<std::array<Point2, 3>> roots;
  std::vector<ElementPart> parts;
  std::vector<UncertifiedLeaf> uncertified;
  std::int64_t leaves = 0, cut_leaves = 0, split_roots = 0, area_check_splits = 0;
  std::int64_t net_splits = 0, premise_splits = 0;
};

// THE AREA NET (P4-R44 (1)): a region's area in closed form (its chord polygon, w^2 (beta -
// sin beta cos beta) per circular segment of half angle beta, |(Q - P) x b| / 6 per
// parabolic segment) and whether parts' signed areas sum to the leaf's within delta x its
// perimeter (4.3b's bound): SubdivideElement takes an exact cut only where they do.
double RegionArea(const ConvexRegion &r);
bool PartsSumToLeaf(const std::array<Point2, 3> &leaf, std::span<const CutPart> parts,
                    double delta);

// THE CERTIFIED SUBDIVISION (design note 4.2): per flat triangle, its candidate owner
// segments within R + r_K of its centroid (the grid's find), then leaf by leaf, in the
// order of their levels and of the four children at the edge midpoints: OUTSIDE (d1 - r_L
// >= R + delta); ONE OWNER (d1 + r_L < R - delta and d1 + r_L + delta <= d2 - r_L, d2 over
// the ACTIVE sites of another owner); a leaf in an owner wall or wedge plane whose two
// owners are the only active ones, inside N: whole to the + side as TIE (C29); else the
// exact cut of its at most two active sites, or of the pieces of 4.3b's fans, taken only
// where its parts' signed areas sum to the leaf within delta x its perimeter (THE AREA NET,
// P4-R44) and no kept node in the window lacks an incident candidate segment inside the
// find's range (P4-R45; beyond it such a node is not active); else split while its longest
// edge exceeds tau_int = kLeafFloorOverR R; else UNCERTIFIED (with its cause).
ElementCells SubdivideElement(std::span<const Point3> vertices, int order,
                              const OwnerGeometry &g, const SegmentGrid &grid);

// A quadrature point of the element (design note 7.3's OwnedSamples): its triangle, its
// place in the triangle's face frame, its physical weight (signed: NOTES W12), its part's
// owner (kPartOutside, kPartUncertified), TIE flag and the TIE wall's other owner, and its
// box (7.3's box mask: -1 the whole's samples; a box's copies carry its index).
struct OwnedSample
{
  std::int32_t triangle = 0;
  Point2 x{};
  double weight = 0.0;
  std::int32_t owner = kPartOutside;
  bool tie = false;
  std::int32_t tie_other = -1, box = -1;
};
void AppendElementSamples(const ElementCells &cells, const PieceRules &rules,
                          std::vector<OwnedSample> &samples);

// THE DENSITY ON A TARGET TRIANGLE (design note 10.1 (a), C30; NOTES W22): a polynomial of
// degree D in the Bernstein form on the triangle's canonical vertices, the coefficient of
// lambda_0^a0 lambda_1^a1 lambda_2^a2 (a0 + a1 + a2 = D) at BernsteinIndex(D, a1, a2). The
// caller hands ONE polynomial a triangle (the integration is exact for it, C35; a density
// that is not a polynomial on the triangle, as on a flat non-parallelogram quadrilateral's
// halves, is the caller's to stop or bound: FlatTriangles' precondition).
struct BernsteinDensity
{
  int degree = 0;
  std::vector<double> c;
};
std::size_t BernsteinIndex(int degree, int a1, int a2);

// The barycentric coordinates of a point of the face frame on a root triangle.
std::array<double, 3> FaceBarycentric(const std::array<Point2, 3> &root, const Point2 &x);

// The density's value at barycentric coordinates (de Casteljau).
double BernsteinValue(const BernsteinDensity &rho, const std::array<double, 3> &lambda);

// rho_max (C30, 4.5 (iii)): the largest Bernstein coefficient of the density on a leaf
// (its vertices' barycentric coordinates on the root): an upper bound of the density on the
// leaf by the convex hull property (the blossom at the leaf's vertices).
double BernsteinMaximum(const BernsteinDensity &rho,
                        const std::array<std::array<double, 3>, 3> &leaf);

// b_int (4.5 (iii)): the sum over the uncertified leaves of their area times rho_max, the
// density of each of the element's triangles given in the order of cells.roots.
double IntegrationBound(const ElementCells &cells, std::span<const BernsteinDensity> rho);

}  // namespace palace::identv2::owners

#endif  // PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_SUBDIVISION_HPP
