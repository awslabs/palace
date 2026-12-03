// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_CUT_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_CUT_HPP

#include <array>
#include <cstdint>
#include <span>
#include <vector>
#include "models/identificationv2ownercells.hpp"

namespace palace::identv2::owners
{

//
// THE EXACT LEAF CUT OF PACKAGE P4's ARRAY CORE (design note version 7, 4.3 and 4.4, 3.5
// (c1); C6, C7, C10, C21, C27, C29): a leaf (a convex polygon of a flat target face, in the
// face's frame) cut by its active site's walls and by N's boundary into PARTS, each owned
// by one owner or OUTSIDE N, and the piece rules that integrate a polynomial density over a
// part exactly. Plain binary64 arrays; no mesh; contraction off (palace/CMakeLists.txt).
//

using Point2 = std::array<double, 2>;

// The frame of a flat target face (design note 4.1): x = o + p[0] e1 + p[1] e2 + h n, from
// the element's vertices in canonical (lexicographic) order v0, v1, v2: o = v0, e1 along v1
// - v0, n along (v1 - v0) x (v2 - v0), e2 = n x e1.
struct FaceFrame
{
  Point3 o{}, e1{}, e2{}, n{};
};
FaceFrame MakeFaceFrame(const Point3 &v0, const Point3 &v1, const Point3 &v2);
Point2 InFace(const FaceFrame &f, const Point3 &x);
double HeightOverFace(const FaceFrame &f, const Point3 &x);
Point3 FromFace(const FaceFrame &f, const Point2 &p);

// A line of the face, value(p) = m . p + c. The trace of the plane through q with unit
// normal nu is m = (nu . e1, nu . e2), c = nu . (o - q): its value at a point of the face
// is the point's signed distance from the plane.
struct FaceLine
{
  Point2 m{};
  double c = 0.0;
};
FaceLine PlaneTrace(const FaceFrame &f, const Point3 &q, const Point3 &nu);
double LineValue(const FaceLine &line, const Point2 &p);

// A convex counter-clockwise polygon split by a line in ONE pass (C27): each vertex's value
// computed once; a vertex of value 0 goes to both sides; an edge whose ends have values of
// opposite signs crosses at the point computed from its lexicographically smaller end p (to
// q), p + (v_p / (v_p - v_q)) (q - p): the same bits in both sides and in a neighbour that
// shares the edge. plus holds the values >= 0, minus the values <= 0; a side of fewer than
// three vertices is empty.
struct PolygonSplit
{
  std::vector<Point2> plus, minus;
};
PolygonSplit SplitPolygon(std::span<const Point2> polygon, const FaceLine &line);

// A circular segment: the region between the chord and the arc of the circle of centre c
// and radius w whose half angle is beta (0 < beta <= pi / 2) about the unit direction u_mid
// from c to the arc's midpoint (design note 4.4).
struct CircularSegment
{
  Point2 c{}, u_mid{};
  double w = 0.0, beta = 0.0;
};

// A parabolic segment (design note 4.4): the region between the chord P-Q and the arc of a
// parabola through P and Q, the polynomial map x(s, l) = P + s (Q - P) + l s (1 - s) b on
// [0, 1]^2 (b = 2 C - P - Q, C the arc's quadratic Bezier control point).
struct ParabolicSegment
{
  Point2 P{}, Q{}, b{};
};

// A convex region as its chord polygon (counter-clockwise; empty when degenerate) plus its
// curved segments, each added (design note 4.3 (ii), (iii)).
struct ConvexRegion
{
  std::vector<Point2> chord;
  std::vector<CircularSegment> circular;
  std::vector<ParabolicSegment> parabolic;
};

// A convex counter-clockwise polygon cap the OPEN disk of centre c and radius w (design
// note 4.3 (ii), C27): each vertex's sign (|p - c|^2 - w^2 < 0 inside) computed once; an
// edge's crossings by the stable roots of its quadratic, read from its lexicographically
// smaller end; a polygon inside the disk is itself; a disk inside the polygon is the arc of
// 2 pi from c + w e1. Each arc's angle is the angular sweep, seen from c, of the polygon's
// path outside the disk between the arc's ends; an arc above pi is split at its midpoint,
// which joins the chord polygon (NOTES W11).
ConvexRegion CapDisk(std::span<const Point2> polygon, const Point2 &c, double w);

// A convex counter-clockwise polygon cap the convex side of a parabola, {x : |x - focus| <
// |line(x)|} (design note 4.3 (iii); C27): the same walk as CapDisk with g(x) = |x -
// focus|^2
// - line(x)^2 (each vertex's value once; an edge's crossings by the stable roots of its
// quadratic A = (t . d)^2, t the line's direction, read from its lexicographically smaller
// end); each exit E to the next entry Q one parabolic segment, b = -(((Q - E) . t)^2 / (2
// p)) m, p = line(focus), m the line's unit normal. No polygon holds the unbounded side.
ConvexRegion CapParabola(std::span<const Point2> polygon, const Point2 &focus,
                         const FaceLine &line);

// THE PIECE RULES (design note 4.4; C6, C7), handed in by the caller (the mesh unit fills
// them from MFEM's IntRules; no table here): a triangle rule exact to degree D on the
// reference triangle (points (x, y), weights summing to 1 / 2) and Gauss-Legendre rules on
// [0, 1] (weights summing to 1) of RadialPoints(D) points for a radius, ArcPoints(D) for
// an angle and ParabolaPoints(D) = D + 2 along a parabolic segment's chord (4.4: with its
// Jacobian the integrand has degree <= 2 D + 3 there and <= D + 1 across, so D + 2 and
// RadialPoints(D) points are exact).
struct PieceRules
{
  std::vector<std::array<double, 3>> triangle;
  std::vector<std::array<double, 2>> radial, arc, parabola;
};
int RadialPoints(int degree);
int ArcPoints(int degree);
int ParabolaPoints(int degree);

// A quadrature point of a part: its place in the face frame and its physical weight (the
// rule's weight times the Jacobian, times the part's sign).
struct Sample
{
  Point2 x{};
  double weight = 0.0;
};

// The samples of a region times sign (design note 4.4): the chord polygon by a fan from its
// first vertex (the clip's deterministic order), each triangle by the triangle rule; each
// circular segment as its sector in polar coordinates about its centre (ArcPoints in the
// angle, RadialPoints in r from 0 to w: exact in r for the degree-D density) minus the
// triangle of the centre and the arc's ends (NOTES W11); each parabolic segment by its map
// (ParabolaPoints in s, RadialPoints in l, the Jacobian s (1 - s) |(Q - P) x b|).
void AppendRegionSamples(const ConvexRegion &region, double sign, const PieceRules &rules,
                         std::vector<Sample> &samples);

// One part of a cut leaf (design note 4.3, 5.1): a region, added (sign +1) or subtracted
// (sign -1: 'the leaf minus' a convex part, NOTES W12), owned by one owner (its canonical
// index) or OUTSIDE N (kPartOutside). A TIE part (3.5 (c1)) names the other owner of its
// wall.
inline constexpr std::int32_t kPartOutside = -1;
struct CutPart
{
  std::int32_t owner = kPartOutside;
  double sign = 1.0;
  bool tie = false;
  std::int32_t tie_other = -1;
  ConvexRegion region;
};

// One site of a leaf (design note 3.1, 4.3): an open kept piece (p and q its kept nodes, u
// its unit kept direction, segments its owner segments in increasing t), or a kept node (p
// its point, segments its incident owner segments, out each one's unit kept direction out
// of it).
struct LeafSite
{
  bool node = false;
  Point3 p{}, q{}, u{};
  std::vector<std::int32_t> segments;
  std::vector<Point3> out;
};

// The site of kept piece (chain, piece) among the candidate owner segments (the grid's
// find); a missing far segment of the piece moves no wall inside the leaf.
LeafSite PieceSite(const OwnerGeometry &g, std::span<const std::int32_t> candidates,
                   std::int32_t chain, std::int32_t piece);

// The site of the kept node at v (bitwise; every chain's kept node there: a junction of
// chain ends is one node) among the candidate owner segments.
LeafSite NodeSite(const OwnerGeometry &g, std::span<const std::int32_t> candidates,
                  const Point3 &v);

// A POLYGON IN A WALL OF A SITE (design note 3.5 (c1), C29): where every vertex lies within
// delta of one of the site's owner walls or wedge planes (the walls of CutLeafOneSite), the
// part of the whole polygon with the owner on the wall's + side, as TIE naming the other
// owner; else a part with tie false.
CutPart PolygonInSiteWall(const FaceFrame &f, std::span<const Point2> polygon,
                          const LeafSite &site, const OwnerGeometry &g);

// THE EXACT LEAF CUT AT ONE SITE (design note 4.3 (i), (i'), (ii); 3.5 (c1); C10, C21,
// C29): the leaf is split by the site's owner walls (a piece: the planes normal to it at
// its owner boundaries, in increasing t; a node: the planes of the nearest incident line,
// NOTES W13), each wall from one pass; a polygon whose every vertex lies within delta of a
// wall goes WHOLE to the owner on the + side of the wall's lexicographically positive
// normal, as TIE (c1; at a junction the smaller canonical index). Each owned polygon is
// then cut by N's boundary: (i) a piece parallel to the face (its ends' heights within
// delta), at height h: the strip of lateral half width sqrt(R^2 - h^2) about its trace;
// (i') a piece normal to the face (its in-face direction within delta / R): the disk of
// radius R about its piercing point; (ii) a node at height h: the disk of radius sqrt(R^2 -
// h^2) about its projection. The disk's outside is the polygon minus its inside (NOTES
// W12). exact = false (no parts) for a piece neither parallel nor normal to the face: the
// caller splits the leaf (4.2).
struct LeafCut
{
  bool exact = false;
  std::vector<CutPart> parts;
};
LeafCut CutLeafOneSite(const FaceFrame &f, std::span<const Point2> leaf,
                       const LeafSite &site, const OwnerGeometry &g);

// THE EXACT LEAF CUT AT TWO SITES (design note 4.3 (iii), 3.5 (c2); C24, C25, C26): both
// sites' owner walls first (polygons of two owners), then their medial wall and each side
// cut by N's boundary of its own site. A point site (a node; a piece normal to the face at
// its piercing point) or a line site (a piece parallel to the face); exact only for two
// sites at one distance |h| (within delta). The walls: two points, their perpendicular
// bisector; a node and its own piece, the piece's normal line at the node; two lines, the
// polygon clipped by each line first, then in each part sigma_a line_a = sigma_b line_b
// (C25); a point and another line, the parabola (CapParabola), or where the point lies
// within delta of the line (C24) the line's side of its near end's normal to the line and
// beyond it the bisector of the point and that end (its node site from candidates). (c2): a
// leaf with |d_a - d_b| <= delta at every vertex of a planar pair goes whole, polygon by
// polygon, to the smaller owner index as TIE. The sites enter in C26's order (node first,
// else the lexicographically smaller end point), so the parts do not depend on the call's
// order.
LeafCut CutLeafTwoSites(const FaceFrame &f, std::span<const Point2> leaf, const LeafSite &a,
                        const LeafSite &b, const OwnerGeometry &g,
                        std::span<const std::int32_t> candidates);

}  // namespace palace::identv2::owners

#endif  // PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_CUT_HPP
