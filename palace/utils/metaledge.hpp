// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_METAL_EDGE_HPP
#define PALACE_UTILS_METAL_EDGE_HPP

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>
#include <mfem.hpp>

namespace palace
{

namespace config
{
struct BoundaryData;
}  // namespace config

enum class MetalBoundaryConditionType : char
{
  PEC,
  CONDUCTIVITY,
  IMPEDANCE,
  RATIONAL_IMPEDANCE
};

struct MetalBoundaryCondition
{
  MetalBoundaryConditionType type;

  // Zero-based index into the corresponding BoundaryData vector. PEC-like boundaries
  // (including electrostatic terminals and prescribed potentials) use index zero.
  int index;
};

// Geometric joint noise threshold (USER decision 121 (B), 2026-09-28; replaces the 1 deg
// angular threshold of decision 117(4) and the 30 deg corner class of decision 73). A
// perimeter vertex with two segments, turning by t between two straight PIECES (collinear
// mesh segments merged: refinement cannot change the pieces), is a straight continuation —
// a REGULAR joint of its chain — when the deviation from straight it implies at the
// resolution of the correction is below kJointNoiseSagittaOverRadius x R: the implied
// sagitta (c / 2) tan(t / 4) of a chord of length c = the SHORTER adjacent piece read as
// one chord of a circle turning t per chord (sagitta = rho (1 - cos(t / 2)) with c = 2 rho
// sin(t / 2)). Every other joint is a CORNER unless the identification's arc rule absorbs
// it (>= 3 concyclic joints, each turning less than ArcMaxJointTurnDegrees). Why this
// quantity: (i) it is the very quantity the arc rule records per chord
// (Arcs[].MaxChordSagittaOverR, warning above the same 0.05 R), so a joint below it is a
// chord joint of a curve the correction cannot resolve — one constant for the noise
// threshold and the mesh-coarseness diagnostic; (ii) sub-nm mesh slivers (1-2 nm segments
// on DESIGN-B's flux lines whose roundoff directions turned by > 1 deg and fragmented
// the stacks) are bounded by c / 2 whatever their turn, a U-turn included (tan(pi / 4) =
// 1); (iii) spline steps of 1-6 deg on 1-5 um chords (0.5-2.6 R) imply 2-65 nm =
// 0.001-0.034 R and read as the smooth curves they discretise (the alternative, the
// vertex distance from the line through its neighbours c sin(t), is 4x larger at small t
// and would keep 6 deg spline joints on 1 um chords as 174 deg corners); (iv) a real
// corner between long arms is never noise: 5 um arms turning 20 deg imply 0.23 R. Taking
// the SHORTER piece makes a kink next to a short mesh segment on a long straight edge a
// property of the piece pair, not of the mesh segment (a refinement midpoint is collinear
// and merges). The knife edge is on the implied sagitta at 0.05 R (Conventions
// JointNoiseSagittaOverR; knife-edge census JointNoiseSagittaOverR.0.05). Recorded as
// Identification.Conventions.JointNoiseSagittaOverR; the extraction receives it in mesh
// units (MetalSurfaceExtraction::joint_noise_sagitta = this constant x R).
constexpr double kJointNoiseSagittaOverRadius = 0.05;

// The implied sagitta of a joint turning by turn_radians between two straight pieces whose
// shorter one has length shorter_piece (mesh units): (c / 2) tan(t / 4).
inline double ImpliedJointSagitta(double turn_radians, double shorter_piece)
{
  return 0.5 * shorter_piece * std::tan(0.25 * turn_radians);
}

// The joint noise rule on a fixed relative grid (1e-9 of the threshold), so that a
// roundoff-level perturbation of the vertex coordinates cannot flip a joint between REGULAR
// and CORNER: true when the implied sagitta is below the threshold.
inline bool JointIsNoise(double turn_radians, double shorter_piece, double noise_sagitta)
{
  const double grid = 1.0e-9 * noise_sagitta;
  return std::round(ImpliedJointSagitta(turn_radians, shorter_piece) / grid) <
         std::round(noise_sagitta / grid);
}

enum class MetalEdgeVertexType : char
{
  REGULAR,
  CORNER,
  ENDPOINT,
  JUNCTION
};

// Classification of a geometric metal perimeter edge by the distinct metal faces which
// support it (coincident crack copies and duplicate boundary elements count once):
// PHYSICAL / TRUNCATION edges are one-sided (metal on exactly one side within the face
// plane), a FOLD edge joins two non-coplanar metal faces (the metal turns around it: a
// staple, a box edge), a NONMANIFOLD edge is shared by three or more face directions (a
// wall standing on a sheet). Edges with metal continuing on both sides are not perimeter.
enum class MetalEdgeSegmentType : char
{
  PHYSICAL,
  TRUNCATION,
  FOLD,
  NONMANIFOLD,
  // A one-sided edge bordering a port boundary (LumpedPort / WavePort attribute of the
  // configuration): the port is not metal, the metal edge along it is a cut like a
  // truncation (decision 82(5)).
  PORT
};

struct MetalEdgeVertex
{
  std::array<double, 3> coordinate{};
  std::vector<std::size_t> segments;

  // Topology of the complete metal perimeter and of the physical-edge graph after
  // simulation-boundary truncation segments have been removed. The latter is empty for a
  // vertex which only belongs to truncation segments.
  MetalEdgeVertexType type = MetalEdgeVertexType::REGULAR;
  std::optional<MetalEdgeVertexType> physical_type;
  bool on_truncation_boundary = false;
  bool on_port_boundary = false;
};

struct MetalEdgeSegment
{
  std::array<std::size_t, 2> vertices{};
  int component = -1;
  int physical_component = -1;
  int physical_chain = -1;
  int metal_component = -1;
  MetalEdgeSegmentType type = MetalEdgeSegmentType::PHYSICAL;

  // Metal face attributes and boundary conditions which geometrically support this
  // perimeter segment.
  std::vector<int> metal_attributes;
  std::vector<MetalBoundaryCondition> conditions;

  // Existing dielectric postprocessing indices whose geometric perimeters coincide with
  // this metal edge. Empty or multiple classifications are retained for diagnostics.
  std::vector<int> sa_interfaces;
  std::vector<int> ms_interfaces;
  std::vector<int> ma_interfaces;

  // Nonmetal, non-interface boundary attributes which geometrically support this
  // segment. Such a segment is an artificial termination at a simulation cut surface,
  // rather than a fabricated metal edge.
  std::vector<int> truncation_attributes;
  // Port boundary attributes (LumpedPort / WavePort) whose faces border this segment.
  std::vector<int> port_attributes;

  // Distinct metal faces supporting the segment, their unit normals (sign-canonical), and
  // the domain element attributes adjacent to those faces over every coincident copy. A
  // sheet with the same material on both sides (an airbridge span, metal embedded in one
  // dielectric) has a single side attribute. On a root-level segment merged from leaf
  // sub-segments (root_level_perimeter) face_count is the sum of the children's counts, a
  // diagnostic without a consumer; face_normals is the union of theirs.
  int face_count = 0;
  std::vector<std::array<double, 3>> face_normals;
  std::vector<int> side_attributes;
  // H10: a supporting face was a duplicate boundary element of another metal attribute (the
  // identification excludes the segment as DuplicateBoundary).
  bool duplicate_boundary = false;

  // Every supporting face lies on the bounding box of the mesh (a PEC simulation box).
  bool on_bounding_box = false;
};

struct MetalSurfaceFace
{
  // Ordered polygonal boundary of this surface facet. High-order boundary edges are
  // sampled consistently with the extracted metal perimeter.
  std::vector<std::array<double, 3>> vertices;
  int component = -1;

  // Global (deduplicated) faces only: metal attribute, sign-canonical unit normal, and
  // whether the face lies on the bounding box of the mesh (a PEC simulation box).
  int attribute = -1;
  std::array<double, 3> normal{};
  bool on_bounding_box = false;
};

struct MetalEdgeGeometry
{
  std::vector<MetalEdgeVertex> vertices;
  std::vector<MetalEdgeSegment> segments;
  // The extraction's recorded conversions (MetalSurfaceExtraction::record_fallbacks): one
  // entry per class with the count, the summed length (mesh units; a face's perimeter) and
  // the first site, for the identification's ledger.
  struct Fallback
  {
    std::string cls;
    std::string reason;
    int count = 0;
    double length = 0.0;
    std::array<double, 3> origin{};
  };
  std::vector<Fallback> fallbacks;

  // Rank-local facets (MetalSurfaceExtraction::retain_faces) and the global deduplicated
  // metal faces replicated on every rank (MetalSurfaceExtraction::retain_global_faces).
  std::vector<MetalSurfaceFace> surface_faces;
  std::vector<MetalSurfaceFace> global_faces;

  // Area-weighted principal direction of the metal face normals (sign-canonical): the
  // normal of the plane which carries most of the metal, i.e. the process plane.
  std::array<double, 3> layer_normal{};
  int components = 0;
  int physical_components = 0;
  int physical_chains = 0;

  // Connected components of the metal surface through shared face edges (coincident
  // crack copies are one face): the geometric conductor identity, independent of the
  // boundary attribute numbering.
  int metal_components = 0;

  // Root-level perimeter (decision 899, OI-DESIGN-L-ARC-ADAPT): the refinement-generated
  // perimeter vertices of a nonconforming mesh (NCMesh nodes with parents: the midpoints
  // the refinement created) merged out of the perimeter graph, each with the segment it
  // lies on (MetalSurfaceExtraction::root_level_perimeter). The segments are then the root
  // mesh's perimeter edges and a mesh edge of the leaf mesh is resolved to the segment
  // CONTAINING it (BuildMetalEdgeProcessNormals / BuildMetalEdgeGapDirections). Empty on a
  // conforming mesh and on a nonconforming mesh at depth 0.
  struct RefinementPoint
  {
    std::array<double, 3> coordinate{};
    std::size_t segment = 0;
  };
  std::vector<RefinementPoint> refinement_points;
  // Refinement-generated perimeter vertices kept as vertices (a non-collinear midpoint: a
  // curved edge), counted for the stage line.
  int refinement_vertices_kept = 0;

  bool Empty() const { return segments.empty(); }
};

struct MetalSurfaceExtraction
{
  // Metal components are always classified; this flag is retained for callers.
  bool classify_components = false;

  // Retain rank-local surface facets for exact spatial-neighborhood matching; callers
  // should exchange only clipped facets.
  bool retain_faces = false;

  // Retain the global deduplicated metal faces (replicated on every rank).
  bool retain_global_faces = false;

  // Geometry fallbacks (readiness hardening-2 DESIGN rows H10 / H11c, landed in the
  // identification fix round): with `record_fallbacks` the extraction converts two former
  // aborts into recorded conversions the identification excludes by class — coincident
  // metal boundary elements carrying DIFFERENT metal attributes keep the first face (the
  // canonical order) with both attributes recorded and the segments it supports flagged
  // DuplicateBoundary (H10; no mesh modification); a face degenerating to fewer than three
  // distinct canonical vertices is SKIPPED and recorded DegenerateFace (H11c). Without the
  // flag (the post-processing edge tools) the aborts stand.
  bool record_fallbacks = false;

  // Joint rule for two-segment vertices (CORNER and chain break, or REGULAR). Geometric
  // (USER decision 121 (B)): REGULAR iff JointIsNoise(turn, shorter adjacent straight
  // piece, joint_noise_sagitta), joint_noise_sagitta = kJointNoiseSagittaOverRadius x R in
  // mesh units (the identification passes the library's matching radius, the
  // post-processing edge tools their largest edge distance). Angular (the legacy per-group
  // classifier, comparison only): REGULAR iff turn <= corner_turn_tolerance_degrees.
  // Exactly one of the two must be set.
  double joint_noise_sagitta = 0.0;
  std::optional<double> corner_turn_tolerance_degrees;

  // Identify on the ROOT-LEVEL perimeter of a nonconforming mesh (decision 899): the
  // refinement-generated perimeter vertices are merged out (MetalEdgeGeometry::
  // refinement_points), so the segments, vertices and their numbering are those of the
  // mesh's root level = the initial mesh of the run that refined it. Set by the
  // identification path (a saved adapted mesh then reproduces the producing run's
  // identification) and by the SurfacePostOperator for its RETAINED automatic edge-distance
  // trees (decision 904 A3.2: the producing run's initial-mesh trees, so the uncovered /
  // DomainBoundary / ConductorConsistency portions are credited over whole root segments);
  // only the LocalizeEdgeEnergy trees keep the leaf perimeter. Without
  // refinement-generated vertices the extraction is unchanged.
  bool root_level_perimeter = false;

  // Keep the compact perimeter on the root alone (the surface post set-up, when no
  // LocalizeEdgeEnergy entry reads it on every rank): another rank's result then holds no
  // segments, vertices or chains; its fallbacks and retained facets are as without it.
  bool perimeter_on_root = false;
};

// The extraction options with the geometric joint noise rule at matching radius R (mesh
// units).
inline MetalSurfaceExtraction JointNoiseExtraction(double radius)
{
  MetalSurfaceExtraction surface;
  surface.joint_noise_sagitta = kJointNoiseSagittaOverRadius * radius;
  return surface;
}

// The same at the length scale of the post-processing edge tools: the largest edge distance
// of the automatic-edge interface dielectrics (the correction path requires the largest
// EdgeDistances value to equal the library's matching radius). Fails when no automatic-edge
// interface configures edge distances.
MetalSurfaceExtraction JointNoiseExtractionFor(const config::BoundaryData &boundaries);

// The metal boundary attributes of a configuration and the boundary condition of each:
// PEC, AuxPEC, terminals, prescribed potentials (with their terminal attributes),
// conductivity, impedance and rational impedance. The one definition of "metal" that the
// metal-edge extraction and identification v2 read.
std::map<int, std::vector<MetalBoundaryCondition>>
MetalBoundaryConditionsByAttribute(const config::BoundaryData &boundaries);

// Automatically extract the geometric perimeter of all PEC-like, conductivity, and
// impedance metal surfaces in a 3D mesh. The perimeter is derived from the distinct
// geometric metal faces (coincident crack copies and duplicate boundary elements of one
// attribute count once), so it does not depend on CrackInternalBoundaryElements or on the
// materials adjacent to a sheet. The result is replicated on every rank and classified
// using only existing boundary conditions and dielectric postprocessing surfaces;
// InterfaceDielectricData::edge_attributes is intentionally not used.
MetalEdgeGeometry ExtractMetalEdgeGeometry(const mfem::ParMesh &mesh,
                                           const config::BoundaryData &boundaries,
                                           MetalSurfaceExtraction surface = {});

// A stop raised on some ranks of a collective set-up step (an exception's text), told on
// every rank before the next collective: every rank throws std::runtime_error naming the
// step, with the texts of the ranks that stopped. Collective.
void StopEveryRankIfAny(MPI_Comm comm, const std::string &step,
                        const std::string &local_error);

// THE PERIMETER's POINT WELD (ExtractMetalEdgeGeometry, step (3), on the root): the
// canonical point of a coordinate is the first registered point within `tolerance` of it,
// the 27 neighbouring cells of the tolerance grid searched in (dx, dy, dz) order and each
// cell's points in index order; that point keeps the lexicographically smallest copy. A
// coordinate with no such point is registered in its own cell. The cells are hashed: no
// order of the cells is ever read (Renumber maps each cell's list on its own), so every
// answer is the one an ordered map of the cells gives.
class PerimeterPointWeld
{
public:
  using Point = std::array<double, 3>;
  using Key = std::array<long long int, 3>;
  PerimeterPointWeld(const Point &origin, double tolerance, std::size_t expected_cells);
  // The cell of the tolerance grid that holds a coordinate.
  Key Cell(const Point &point) const;
  // The index in `points` of the canonical point of `point` (appended when new).
  std::size_t Canonical(std::vector<Point> &points, const Point &point);
  // The points renumbered (new_index[old] = new): every cell's list mapped and sorted.
  void Renumber(const std::vector<std::size_t> &new_index);

private:
  struct KeyHash
  {
    std::size_t operator()(const Key &key) const;
  };
  Point origin;
  double tolerance;
  std::unordered_map<Key, std::vector<std::size_t>, KeyHash> cells;
};

// Infer a process normal for selected physical metal-edge segments from their supporting
// metal faces. The material score must increase from the process/substrate side toward
// the air/vacuum side. The optional fallback orients materially ambiguous surfaces (the
// same material on both sides); when given, ambiguous_side reports per segment whether the
// side had to be taken from the fallback or, without one, from the dominant component of
// the face normal (a guess the caller should not rely on).
// H11a / H11b (hardening-2 DESIGN): with `unframed` given, a segment whose process normal
// (here) or gap direction (below) has no direction to infer (a norm below 1e-20) is left
// ZERO and flagged (1) instead of aborting; the identification excludes it UnorientedEdge.
// Without it (the default) the aborts stand.
std::vector<std::array<double, 3>> BuildMetalEdgeProcessNormals(
    const mfem::ParMesh &mesh, const MetalEdgeGeometry &geometry,
    const std::vector<std::size_t> &segment_indices,
    const std::function<double(int)> &material_score,
    const std::optional<std::array<double, 3>> &fallback = std::nullopt,
    std::vector<bool> *ambiguous_side = nullptr,
    std::vector<unsigned char> *unframed = nullptr);

// Infer the in-plane direction from metal toward the adjacent gap for selected physical
// edge segments. The process normals must correspond one-to-one with segment_indices (an
// unframed segment's zero normal yields an unframed gap direction).
std::vector<std::array<double, 3>>
BuildMetalEdgeGapDirections(const mfem::ParMesh &mesh, const MetalEdgeGeometry &geometry,
                            const std::vector<std::size_t> &segment_indices,
                            const std::vector<std::array<double, 3>> &process_normals,
                            std::vector<unsigned char> *unframed = nullptr);

}  // namespace palace

#endif  // PALACE_UTILS_METAL_EDGE_HPP
