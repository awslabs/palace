// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_EDGE_DISTANCE_HPP
#define PALACE_UTILS_EDGE_DISTANCE_HPP

#include <array>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "utils/geodata.hpp"
#include "utils/metaledge.hpp"

namespace palace
{

namespace config
{
struct BoundaryData;
}  // namespace config

enum class InterfaceDielectric : char;

class EdgeDistanceTree
{
public:
  struct NearestResult
  {
    double distance_squared;
    std::size_t segment;
  };

  struct SegmentMetadata
  {
    int component = -1;
    int chain = -1;
    std::array<int, 2> vertex_types{-1, -1};
    std::array<double, 2> vertex_distances{std::numeric_limits<double>::infinity(),
                                           std::numeric_limits<double>::infinity()};
  };

private:
  static constexpr std::size_t leaf_size = 8;

  struct Node
  {
    std::array<double, 3> min;
    std::array<double, 3> max;
    std::size_t begin = 0;
    std::size_t end = 0;
    int left = -1;
    int right = -1;

    // A STUB (trimmed tree) keeps the box of a node no query of its rank can enter.
    bool IsLeaf() const { return left == -1; }
    bool IsStub() const { return left == -2; }
  };

  // A trimmed tree (Trimmed) keeps the kept segments' data compactly in global order:
  // global_ids[k] is the global index (the input position) of kept segment k.
  std::vector<mesh::BoundaryEdgeSegment> segments;
  std::vector<std::array<double, 3>> process_normals;
  std::vector<SegmentMetadata> metadata;
  std::vector<std::size_t> indices;
  std::vector<Node> nodes;
  std::vector<std::size_t> global_ids;
  std::size_t global_size = 0;
  bool has_process_normals = false;
  bool has_metadata = false;
  int trim_rank = -1;
  std::string trim_label;

  EdgeDistanceTree() = default;
  static std::size_t NodeCount(std::size_t count);
  std::size_t Position(std::size_t index) const;

  static double DistanceSquaredToSegment(const mfem::Vector &point,
                                         const mesh::BoundaryEdgeSegment &segment);
  static double DistanceSquaredToBox(const mfem::Vector &point, const Node &node);
  int Build(std::size_t begin, std::size_t end);
  NearestResult Search(int node_index, const mfem::Vector &point, NearestResult best) const;
  // Whether some segment of a node not farther than `bound` from the point is at most
  // `tolerance_squared` from it (a stub within the bound counts as such a node; a stub
  // beyond it is passed over, so WithinSquared calls this on an untrimmed tree alone).
  bool AnyWithinSquared(int node_index, const mfem::Vector &point, double tolerance_squared,
                        double bound) const;

public:
  explicit EdgeDistanceTree(std::vector<mesh::BoundaryEdgeSegment> segments,
                            std::vector<std::array<double, 3>> process_normals = {},
                            std::vector<SegmentMetadata> metadata = {});

  double DistanceSquared(const mfem::Vector &point) const;
  // Exactly DistanceSquared(point) <= tolerance_squared, with no nearest search where no
  // segment can be that near: a node is passed over when its box is farther than
  // tolerance_squared + 2^-40 D^2 (D the diagonal of the box that holds the point and the
  // root box; part_reach_absolute); where a segment within tolerance_squared remains, or
  // the bound does not hold (tolerance_squared above D^2), DistanceSquared answers. On a
  // part (a trimmed tree) no node is passed over: DistanceSquared answers every point, and
  // a stub its search enters stops by name.
  bool WithinSquared(const mfem::Vector &point, double tolerance_squared) const;
  NearestResult Nearest(const mfem::Vector &point) const;

  // THE TRIM (used on the surface post set-up's ranks other than the root): a copy
  // keeping the nodes a query from inside some box can enter, the box
  // alone (a stub) of every other child of a kept node, and the kept leaves' segments by
  // their global index. Its search does every operation of this tree's; a query that would
  // enter a stub stops with an error (a defect of the reach) instead of answering.
  struct QueryBox
  {
    std::array<double, 3> min;
    std::array<double, 3> max;
  };
  // The SQUARE of a distance from the box within which lies every node that the search of a
  // point of the box can enter: the largest, over the leaves that can be such a search's
  // first leaf, of the least squared distance of the leaf's segments from the farthest
  // corner. Kept squared, as the search compares (no square root rounded and squared again
  // drops a node at exactly the reach). On a rank's part (a trimmed tree) a stub the search
  // would enter is a named stop.
  double TrimReachSquared(const QueryBox &box) const;
  // Keep every node whose squared distance from boxes[i] is at most reaches_squared[i] for
  // some i; `rank` and `label` name the tree in the stop's text. From a rank's part (a
  // trimmed tree, its global indices kept) a stub within a reach is a named stop.
  std::shared_ptr<const EdgeDistanceTree>
  Trimmed(const std::vector<QueryBox> &boxes, const std::vector<double> &reaches_squared,
          int rank, std::string label) const;
  // The box of the root node (every segment's ends lie in it).
  QueryBox RootBox() const { return {nodes[0].min, nodes[0].max}; }
  // A RANK'S PART (the root's side of the surface post set-up): the squared distance from
  // `box` within which lies every node that the trim or the reach of any box inside `box`
  // can need: TrimReachSquared(box) + 2^-40 D^2, D the diagonal of the box that holds
  // `box` and the root box. The margin bounds rounding only (a box gap's few ulps; a
  // segment distance's error, below 2^-46 D^2): it can add nodes to the part, never change
  // an answer; a part found short is a named stop (Trimmed, TrimReachSquared).
  static constexpr double part_reach_absolute = 0x1p-40;
  double PartReachSquared(const QueryBox &box) const;
  // A trimmed tree as two flat arrays and back, field for field (a rank's part, sent by
  // the root of the surface post set-up).
  void Pack(std::vector<double> &reals, std::vector<long long int> &ints) const;
  static std::shared_ptr<const EdgeDistanceTree>
  Unpack(const std::vector<double> &reals, const std::vector<long long int> &ints);
  // Distance to ONE segment of the tree (the per-segment test of the sagitta-aware
  // exclusion, ExcludeCoincidentEdgeSegments).
  double DistanceSquaredToSegment(const mfem::Vector &point, std::size_t index) const
  {
    return DistanceSquaredToSegment(point, segments[Position(index)]);
  }
  double DistanceAlongEdgeToNonregularVertex(const mfem::Vector &point,
                                             std::size_t segment) const;
  // The global segment count (a trimmed tree keeps KeptSize() of them); every index of
  // this interface is global.
  std::size_t Size() const { return global_size; }
  std::size_t KeptSize() const { return segments.size(); }
  bool IsTrimmed() const { return trim_rank >= 0; }
  std::size_t HeapBytes() const;
  const mesh::BoundaryEdgeSegment &GetSegment(std::size_t index) const
  {
    return segments[Position(index)];
  }
  bool HasProcessNormals() const { return has_process_normals; }
  const std::array<double, 3> &GetProcessNormal(std::size_t index) const
  {
    MFEM_ASSERT(HasProcessNormals(), "Edge-distance tree has no process normals!");
    return process_normals[Position(index)];
  }
  bool HasMetadata() const { return has_metadata; }
  const SegmentMetadata &GetMetadata(std::size_t index) const
  {
    MFEM_ASSERT(HasMetadata(), "Edge-distance tree has no metal-edge metadata!");
    return metadata[Position(index)];
  }
};

struct EdgeFrame
{
  std::array<double, 3> normal;
  std::array<double, 3> transverse;
  std::array<double, 3> tangent;
};

EdgeFrame BuildEdgeFrame(const mesh::BoundaryEdgeSegment &segment,
                         const std::array<double, 3> &configured_normal, int dimension);

std::array<double, 6> GetPolarizedEdgeEnergyDensity(
    const mfem::Vector &point, const mesh::BoundaryEdgeSegment &segment,
    const EdgeFrame &frame, const mfem::Vector &field, const mfem::Vector &displacement);

// Explicit segment exclusion (EdgeExcludeSegments, decision 282 rule B5): a perimeter
// segment whose two ends and midpoint each lie within `tolerance` + the listed segment's
// chord sagitta (`sagittas`, parallel to `exclude_segments`; empty = every sagitta 0) of
// one listed exclusion segment [x0, y0, z0, x1, y1, z1] is dropped from the edge-distance
// perimeter (the decision-611 rule: a mesh perimeter following the TRUE arc of a listed
// chord lies up to the sagitta off it; decision 657 (a)). An empty list leaves the
// perimeter unchanged; removing the whole perimeter is an error. `record`, when given,
// receives the exclusion's coverage record (the listed length, the perimeter length
// actually removed, and the KEPT perimeter length sharing a vertex with a removed segment:
// the segments straddling the ends of the removed runs, at most one per end of a listed
// piece when the piece is removed in one run; decision 665's end allowance, since a listed
// end falling inside a perimeter segment keeps that segment whole).
struct EdgeExclusionRecord
{
  std::size_t exclude_segments_count = 0;
  double exclude_segments_length = 0.0;
  std::size_t perimeter_count = 0;
  double perimeter_length = 0.0;
  std::size_t excluded_perimeter_count = 0;
  double excluded_perimeter_length = 0.0;
  double straddling_perimeter_length = 0.0;
  std::size_t removed_runs = 0;
  std::size_t listed_chains = 0;
  double tolerance = 0.0;
  double max_sagitta = 0.0;
};

// The end allowance of decision 667 (1) over a classified perimeter (`excluded` parallels
// `segments`): straddling_perimeter_length = the length of the kept perimeter segments that
// contain a listed chain's end point within the tolerance (at most one kept segment per
// listed end, each kept segment credited once), removed_runs = the maximal runs of removed
// perimeter segments chained by shared vertices, listed_chains = the chains of listed
// segments joined end to end within the tolerance. Public so the unit tests read it on
// exclusion patterns the coincidence test cannot produce.
void RecordEdgeExclusionEnds(const std::vector<mesh::BoundaryEdgeSegment> &segments,
                             const std::vector<bool> &excluded,
                             const std::vector<std::array<double, 6>> &exclude_segments,
                             double tolerance, EdgeExclusionRecord &record);

// With root_only the lists are gathered on the root alone and the tree is the root's
// (nullptr on the other ranks, which make the same collective calls). Collective.
std::shared_ptr<const EdgeDistanceTree> BuildEdgeDistanceTree(
    const mfem::ParMesh &mesh, const std::vector<int> &edge_attributes,
    const std::vector<int> &edge_exclude_attributes,
    const std::optional<std::array<double, 3>> &process_normal = std::nullopt,
    const std::vector<std::array<double, 6>> &edge_exclude_segments = {},
    double edge_exclude_segment_tolerance = 0.0,
    const std::vector<double> &edge_exclude_segment_sagittas = {},
    EdgeExclusionRecord *record = nullptr, bool root_only = false);

void ExcludeCoincidentEdgeSegments(
    const std::vector<std::array<double, 6>> &exclude_segments,
    const std::vector<double> &sagittas, double tolerance, int space_dimension,
    std::vector<mesh::BoundaryEdgeSegment> &edge_segments,
    EdgeExclusionRecord *record = nullptr);

void ExcludeCoincidentMetalEdgeSegmentIndices(
    const MetalEdgeGeometry &geometry,
    const std::vector<std::array<double, 6>> &exclude_segments,
    const std::vector<double> &sagittas, double tolerance, int space_dimension,
    std::vector<std::size_t> &segment_indices, EdgeExclusionRecord *record = nullptr);

// The metal edge segments of an interface: the PHYSICAL ones (the edge-distance tree every
// energy table reads: the field near a fold / non-manifold / truncation / port edge is
// attributed to the nearest PHYSICAL edge) or, with `physical_only` false, every segment
// the identification classifies (the exclusion-energy export's CLASSIFIED tree, idfix
// DESIGN section 8; decision 1076).
std::vector<std::size_t>
GetInterfaceMetalEdgeSegmentIndices(const MetalEdgeGeometry &geometry, int interface_index,
                                    InterfaceDielectric interface_type,
                                    bool physical_only = true);

// With root_only the excluded faces' list is gathered on the root alone, which filters the
// indices (another rank's are left as given). Collective.
void ExcludeMetalEdgeSegmentIndices(const mfem::ParMesh &mesh,
                                    const MetalEdgeGeometry &geometry,
                                    const std::vector<int> &exclude_attributes,
                                    std::vector<std::size_t> &segment_indices,
                                    bool root_only = false);

// `physical_only` (the default) refuses a non-physical segment (the energy tables' trees);
// false admits every segment type (the exclusion-energy export's classified tree, decision
// 1076): a non-physical segment's endpoints keep their perimeter distance to the nearest
// non-regular PHYSICAL vertex (infinity when no physical chain reaches them) and an
// unclassified endpoint type (-1).
std::shared_ptr<const EdgeDistanceTree> BuildEdgeDistanceTree(
    const MetalEdgeGeometry &geometry, const std::vector<std::size_t> &segment_indices,
    std::vector<std::array<double, 3>> process_normals = {}, bool physical_only = true);

struct EdgeRefinementContext
{
  std::shared_ptr<const EdgeDistanceTree> distance_tree;
  double radius;
  double target_size;
  double outer_radius;
  double core_indicator_weight;
};

std::vector<EdgeRefinementContext>
BuildEdgeRefinementContexts(const mfem::ParMesh &mesh,
                            const config::BoundaryData &boundaries);

mfem::Array<int>
MarkEdgeRefinementElements(const mfem::ParMesh &mesh,
                           const std::vector<EdgeRefinementContext> &contexts);

int WeightEdgeCoreIndicators(const mfem::ParMesh &mesh,
                             const std::vector<EdgeRefinementContext> &contexts,
                             mfem::Vector &indicators);

}  // namespace palace

#endif  // PALACE_UTILS_EDGE_DISTANCE_HPP
