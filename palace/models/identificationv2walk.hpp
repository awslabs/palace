// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_WALK_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_WALK_HPP

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace palace::identv2
{

//
// THE RULED PROJECTION FORM (package P7, commit p7-4b; design note 19.4, 19.8, 19.9;
// rulings P7-R11, P7-R12): the device field projected onto a placed stored wall by ONE
// 7-POINT RULE PER STORED TRIANGLE, each rule point evaluated in EXACTLY ONE device cell.
// This part is the arithmetic on data (identificationv2walk.cpp, compiled with
// floating-point contraction off): the rule, a placed triangle's frame and decision points,
// the lattice of the exact test, the orientation in 128-bit integers with its symbolic
// perturbation, the held test of a cell.
//

// THE RULE (design note 4.3; P7-R11): the 7-point degree-5 rule on a triangle, from the
// Maxwell core's constants (identificationv2maxwell.hpp, ruling P7M-R18: one definition),
// in the offline reference's order (tools/drive3.py RULE7_L): q = 0 the centroid, q = 1, 2,
// 3 the b-orbit point at vertex 2, 1, 0 (its own barycentric kRuleOrbitB, the others
// (1 - kRuleOrbitB) / 2), q = 4, 5, 6 the a-orbit point at vertex 2, 1, 0 alike. The
// weights sum to 1 (a point's weight in the load is w_q |T|).
inline constexpr int kRulePoints = 7;
struct RulePoint
{
  std::array<double, 3> barycentric;
  double weight;
};
const std::array<RulePoint, kRulePoints> &TriangleRule();

// The in-face tolerance tau of the exactly-once rule, in R (design note 12, 19.8; a named
// setting, S0.6): the decision point is y_q = x_q + 2 tau n_t.
inline constexpr double kInFaceToleranceOverR = 1.0e-5;

using Point3 = std::array<double, 3>;

// A placed stored triangle (design note 19.8): its vertices in the mesh's unit and the sign
// of its frame map's determinant (-1 for a placement with a reflection): the stored unit
// normal through the frame map is orientation x the placed vertices' normal.
struct PlacedTriangle
{
  std::array<Point3, 3> vertex;
  int orientation = 1;
};

// n_t (the stored normal through the frame map), e1 = the first stored edge (vertex 0 ->
// 1) normalised, e2 = n_t x e1, and the area |T|.
struct TriangleFrame
{
  Point3 normal, e1, e2;
  double area = 0.0;
};
TriangleFrame FrameOf(const PlacedTriangle &triangle);

// The rule points x_q = sum_k lambda_qk v_k (k in order) and the decision point of one,
// y = x + (2 tau) n.
std::array<Point3, kRulePoints> RulePointsOf(const PlacedTriangle &triangle);
Point3 DecisionPoint(const Point3 &x, const Point3 &normal, double tau);

// THE LATTICE OF THE EXACT TEST (design note 19.8 (2)): coordinates quantised to 2^-40 of
// the largest extent of the domain's bounding box (one box on every rank), as 64-bit
// integers; a direction of the frame quantised to 2^-30. A point more than one extent
// outside the box (beyond kLatticeReach) is decided outside every cell without a product,
// so that the orientation's terms stay below 2^124.
using Lattice3 = std::array<std::int64_t, 3>;
inline constexpr int kLatticeBits = 40, kFrameBits = 30;
inline constexpr std::int64_t kLatticeReach = std::int64_t(1) << (kLatticeBits + 1);
struct Lattice
{
  Point3 low = {0.0, 0.0, 0.0};
  double unit = 1.0;  // the box's largest extent x 2^-40
  Lattice3 Quantise(const Point3 &x) const;
};
Lattice LatticeOfBox(const Point3 &low, const Point3 &high);
Lattice3 QuantiseDirection(const Point3 &v);

// THE ORIENTATION (design note 19.8 (2), (3)): the sign of orient(F, p) = det[b - a, c - a,
// p - a] = N . (p - a), N = (b - a) x (c - a), in 128-bit integers; where it is 0, the sign
// for the symbolically perturbed point p + e n + e^2 e1 + e^3 e2 (e -> 0+): the first
// non-zero of N . n, N . e1, N . e2 (`frame` = n, e1, e2 quantised; 0 only for N = 0).
int OrientationSign(const Lattice3 &a, const Lattice3 &b, const Lattice3 &c,
                    const Lattice3 &p);
int PerturbedSign(const Lattice3 &a, const Lattice3 &b, const Lattice3 &c,
                  const std::array<Lattice3, 3> &frame);
int DecidedSign(const Lattice3 &a, const Lattice3 &b, const Lattice3 &c, const Lattice3 &p,
                const std::array<Lattice3, 3> &frame);

// A face in canonical order: its three vertices sorted by x, then y, then z.
using LatticeFace = std::array<Lattice3, 3>;
LatticeFace CanonicalFace(LatticeFace face);

// A TETRAHEDRON OF THE EXACT TEST (design note 19.8 (2)): face k (opposite corner k) in
// canonical order, a nonconforming slave face replaced by its MASTER face (the coarse and
// the fine cells read one plane), the side of each face that holds the cell (the sign of
// its off-face corner), the quantised box. Degenerate (a side 0: quantised volume 0): it
// holds nothing.
struct LatticeCell
{
  std::array<LatticeFace, 4> face;
  std::array<int, 4> inside = {0, 0, 0, 0};
  Lattice3 low = {0, 0, 0}, high = {0, 0, 0};
  bool degenerate = false;
};
LatticeCell LatticeCellOf(const std::array<Lattice3, 4> &corner,
                          const std::array<const LatticeFace *, 4> &master);

// THE HELD TEST (design note 19.8 (2), (3)): the faces whose plane the decision point y
// lies beyond, decided by DecidedSign, a bit (1 << k) per face; 0: the cell holds y. A
// degenerate cell or a point beyond kLatticeReach: every bit.
int FacesBeyond(const LatticeCell &cell, const Lattice3 &y,
                const std::array<Lattice3, 3> &frame);

// Whether the triangle meets the box [low - margin, high + margin] (the separating-axis
// test: the box's three axes, the triangle's normal, the nine edge-axis products): the
// walk's test of a neighbour cell (design note 19.4 (2)).
bool TriangleMeetsBox(const std::array<Point3, 3> &triangle, const Point3 &low,
                      const Point3 &high, double margin);

// THE POINT LOAD (design note 19.5): a held rule point's part of its triangle's three
// loads, w_q |T| g phi_k with phi_k = lambda_qk: wg = (w_q |T|) g, then load[k] += wg
// lambda_qk. A triangle's held points are added in rule order.
void AddPointLoad(int q, double area, double value, std::span<double, 3> load);

// THE WALL LOAD (design note 19.5, 19.7): b over the wall's vertices from the loads of its
// triangles (3 a triangle, the stored order; `triangles` the stored vertex triples),
// assembled in triangle order: b[triangles[i]] += loads[i].
std::vector<double> AssembleWallLoad(std::span<const int> triangles,
                                     std::span<const double> loads, std::size_t vertices);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_WALK_HPP
