// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_WALK_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_WALK_HPP

#include <array>
#include <cstdint>
#include <set>
#include <span>
#include <vector>
#include <mpi.h>
#include "models/identificationv2field.hpp"

namespace mfem
{

class IntegrationPoint;
class Mesh;

}  // namespace mfem

namespace palace
{

struct MirrorPlane;

}  // namespace palace

namespace palace::identv2
{

//
// THE RULED PROJECTION FORM (package P7, commit p7-4b; design note 19.4, 19.8, 19.9;
// rulings P7-R11, P7-R12): the device field projected onto a placed stored wall by ONE
// 7-POINT RULE PER STORED TRIANGLE, each rule point evaluated in EXACTLY ONE device cell.
// This part is the arithmetic on data (identificationv2walk.cpp, compiled with
// floating-point contraction off): the rule, a placed triangle's frame and decision points,
// the lattice of the exact test, the orientation in 128-bit integers with its symbolic
// perturbation, the held test of a cell. The walk through the device mesh is in
// identificationv2walkmesh.cpp (declared below).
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

//
// THE WALK THROUGH THE DEVICE MESH (identificationv2walkmesh.cpp, compiled as the
// operator's unit: it calls MFEM's face tables and the surface-response locator; design
// note 19.4 (2), (3), 19.8 (4)-(7), 19.9). Tetrahedral cells; a curved cell is walked and
// tested by its straight-sided hull and evaluated by its own map.
//

// THE WALK'S VERTEX COORDINATES (ruling P7-R47): every corner the walk, its crack test and
// ExtendedReference read; the same bits on every rank that sees the vertex. WalkVertex: a
// local vertex, the mesh's node where it has Nodes (palace::mesh::GetVertexCoordinates;
// never MFEM's vertex array, a rank's average over its local cells). FaceNeighbourCorners:
// per face-neighbour cell (MFEM's face-neighbour numbering) its four corners in its vertex
// order, from the Nodes' exchanged face-neighbour data where the mesh has Nodes
// (ParGridFunction::FaceNbrData at GetFaceNbrElementVDofs), else face_nbr_vertices;
// continuous Nodes only (a periodic mesh is not walked). Collective.
Point3 WalkVertex(const mfem::Mesh &mesh, int v);
std::vector<std::array<Point3, 4>> FaceNeighbourCorners(mfem::ParMesh &mesh);

// THE WALK'S SETTINGS (design note 12, 19.8, 19.9; named settings of identv2, S0.6; lengths
// in the mesh's unit, set by the caller from R): tau = kInFaceToleranceOverR R, delta_out =
// kDeltaOutOverR R; the cracked boundary attributes (iodata's cracked_attributes); the
// device's truncation planes (FitTruncationPlanes; a point beyond a Natural one is mirrored
// by ReflectIntoDomain with `mirror_band` and `mirror_tolerance`, THE IDENTIFICATION'S OWN:
// mirror_band_over_radius R (the identification result's, surfaceresponseoperator.cpp:
// 16183: the request's domain_boundary_band_over_radius, kMirrorBandOverRadius = 3 by
// default; 0 in a Maxwell run or with the mirror off) and
// kSignatureParameterToleranceOverRadius R = 1e-3 R, as the stored-model application sets
// them (surfaceresponseoperator.cpp:32927-32928; design note 19.9); 0: the mirror never
// acts; nullptr: no plane); `record_holders`: the developer record of every rule point's
// cell (WalkedWalls::holders).
struct WalkSettings
{
  double tau = 0.0, delta_out = 0.0;
  std::set<int> crack_attributes;
  const std::vector<MirrorPlane> *planes = nullptr;
  double mirror_band = 0.0, mirror_tolerance = 0.0;
  bool record_holders = false;
  // The Maxwell line pieces (lane idv2-wire-mx, ruling WM-R2 QM3): with record_visits the
  // cells each placed triangle's walk visited on this rank are kept (WalkedWalls::visits).
  bool record_visits = false;
};

// A placed triangle whose walk visited cells of this rank (record_visits; the mirror's
// second walk is not recorded): its owner rank and index there, its placed orientation and
// vertices (as the walk read them) and the visited cells, sorted.
struct WalkVisit
{
  int owner = 0, orientation = 1;
  std::int64_t triangle = 0;
  std::array<Point3, 3> vertex{};
  std::vector<int> elements;
};

// A PLACED TRIANGLE AFTER THE WALK, on its owner rank (design note 19.8 (5), (6), 19.9): a
// bit (1 << q) per rule point: held by exactly one cell; held by more than one (printed:
// its placement goes to the fallback, reason DRIVE); outside every cell within DELTA_OUT of
// the nearest boundary face (that cell's polynomial extended); beyond a Natural truncation
// plane (evaluated at its mirror image). The held weight (HeldWeight) is |T| when every
// point is one of held, extended or mirrored.
struct WalkedTriangle
{
  std::uint8_t held = 0, doubled = 0, extended = 0, mirrored = 0;
  double area = 0.0;
};
double HeldWeight(const WalkedTriangle &triangle);

// A rule point a cell of this rank holds (design note 19.4 (3), 19.8 (4)): its triangle
// (the owner rank and the triangle's index there), q, the cell and the reference
// coordinates of the point it evaluates there (x_q; its mirror image for a mirrored point),
// |T|.
struct HeldPoint
{
  int owner = 0;
  std::int64_t triangle = 0;
  int q = 0, element = -1;
  Point3 reference = {0.0, 0.0, 0.0};
  double area = 0.0;
};

// THE WALKED WALLS OF A RANK'S BLOCK (per mesh; design note 19.4, 19.8, 19.9). The owner's:
// per placement of its block (the block's order) its stored triangles ([offsets[p],
// offsets[p + 1]) in `triangles`, an unplaced placement none), `drive` (its rule points
// held by none and neither extended nor mirrored, plus those held twice: > 0 sends the
// placement to the fallback, reason DRIVE) and, with record_holders, each rule point's cell
// (7 a triangle: the sum of its four quantised corners, a property of the mesh; an extended
// point's the extending cell's; {-1, -1, -1} none). `centroid_starts`: triangles with no
// vertex start (each on a crack or in no cell) started from their centroid's decision
// point. The cell rank's: the points its cells hold, ordered by (owner, triangle, q), and
// with record_visits the triangles that visited its cells, ordered by (owner, triangle).
struct WalkedWalls
{
  std::vector<std::size_t> offsets;
  std::vector<WalkedTriangle> triangles;
  std::vector<std::size_t> drive;
  std::vector<Lattice3> holders;
  std::size_t centroid_starts = 0;
  std::vector<HeldPoint> held_points;
  std::vector<WalkVisit> visits;
  // THE WALK'S PARTS (log only: no value, count or choice reads them): this rank's seconds
  // by kWalkPartNames, its exchange rounds, the items it flooded, the cells they tested;
  // the call's own seconds, read after its parts.
  std::array<double, 5> seconds = {};
  double exchange_rounds = 0.0, floods = 0.0, cells = 0.0, wall = 0.0;
};
inline constexpr std::array<const char *, 5> kWalkPartNames = {
    "its mesh tables and walker made", "its starts located", "its floods",
    "its exchange rounds (their sums and exchanges)",
    "the rest (its records, results and held points)"};
inline constexpr std::array<bool, 5> kWalkPartWaits = {true, true, false, true, true};

// THE WALK (design note 19.4 (2), 19.8, 19.9): every placed triangle of the rank's block
// (its stored triangles, the block's LocatedWalls) started from the cell of each of its
// vertices OFF A CRACK (a vertex within tau of a cracked boundary face, by every rank's
// faces: a property of the mesh), or with none from its centroid's decision point located;
// walked through face neighbours (conforming, shared with another rank, nonconforming
// master -> slaves and slave -> master; never across a crack or the domain's wall) whose
// box expanded by delta_out meets it, a neighbour on another rank receiving it in the next
// exchange round; each visited cell of the rank holding the rule points whose decision
// points it holds (FacesBeyond). A point held by none: the nearest boundary face of the
// visited cells within delta_out gives its cell (19.8 (6)); else beyond a Natural
// truncation plane, its mirror image held by the same rule (19.9); else DRIVE. Collective.
WalkedWalls WalkPlacedWalls(mfem::ParMesh &mesh, const std::vector<Placement> &block,
                            const HeldEntries &held, const LocatedWalls &walls,
                            const WalkSettings &settings);

// THE LOADS OF A FIELD BATCH (design note 19.5, 19.7; the vertex form's b, ruling P7-R23):
// each cell rank evaluates its held points from its local dofs and sends ONE PARTIAL per
// (triangle, rank) to the owner: its 3 loads a field summed in rule order when it holds all
// seven points once, else each held point's q and values (lane note N11); the owner adds a
// triangle's points in rule order (a point's load as the cell rank adds it) and assembles b
// over the wall in triangle order: given the same point values, b is bit-equal at every
// rank count and partition. Per placement of the owner's block and field: b, one value
// per stored vertex (the load of ProjectWallLoad); an unplaced placement's is empty.
// Scalar fields. Collective.
std::vector<std::vector<std::vector<double>>>
ProjectPlacedWalls(const WalkedWalls &walked, const std::vector<Placement> &block,
                   const HeldEntries &held,
                   std::span<const mfem::ParGridFunction *const> fields, MPI_Comm comm);

// The reference coordinates of `point` in `element`, the cell's map extended beyond it
// (defined in identificationv2placement.cpp, the second pass's). A straight tetrahedron's
// corners from the nodes: continuous Nodes only (discontinuous, periodic, Nodes stop).
mfem::IntegrationPoint ExtendedReference(mfem::ParMesh &mesh, int element,
                                         const std::array<double, 3> &point);

// THE IMAGE DECIDES ON A NON-AFFINE CELL (ruling WR-R81; E-21's rule and bar,
// ElementPointLocator::ImageWithinBar): ExtendedReference accepts the reference point
// MFEM's map returns when its image lies within the bar, whatever the flag (a flag Unknown
// so accepted counted); beyond it the point is REFUSED: the refusal's text kept on its
// rank, and the serving stops by name on every rank at its section pass's check
// (ServeEnergies) before a value of it is printed. This rank's points of an unconverged
// inverse map accepted by their image (here and through the locators' option image_decides
// of the new route's callers) since the last NotePointsAcceptedByImage, and its first
// refusal (TakeExtendedReferenceRefusal returns and clears it; empty: none).
std::int64_t &PointsAcceptedByImageOnRank();
std::string TakeExtendedReferenceRefusal();
// Collective: the count summed in double over comm, printed on one stage line and returned;
// each rank's count reset to zero.
double NotePointsAcceptedByImage(MPI_Comm comm);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_WALK_HPP
