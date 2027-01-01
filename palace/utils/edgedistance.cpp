// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "edgedistance.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <string>
#include <tuple>
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/diagnostic.hpp"
#include "utils/metaledge.hpp"

namespace palace
{

double EdgeDistanceTree::DistanceSquaredToSegment(const mfem::Vector &point,
                                                  const mesh::BoundaryEdgeSegment &segment)
{
  double direction[3], offset[3];
  double length_squared = 0.0;
  double projection = 0.0;
  for (int d = 0; d < point.Size(); d++)
  {
    direction[d] = segment.p1[d] - segment.p0[d];
    offset[d] = point[d] - segment.p0[d];
    length_squared += direction[d] * direction[d];
    projection += offset[d] * direction[d];
  }
  const double t =
      (length_squared > 0.0) ? std::clamp(projection / length_squared, 0.0, 1.0) : 0.0;
  double distance_squared = 0.0;
  for (int d = 0; d < point.Size(); d++)
  {
    const double delta = offset[d] - t * direction[d];
    distance_squared += delta * delta;
  }
  return distance_squared;
}

double EdgeDistanceTree::DistanceSquaredToBox(const mfem::Vector &point, const Node &node)
{
  double distance_squared = 0.0;
  for (int d = 0; d < point.Size(); d++)
  {
    const double delta = (point[d] < node.min[d])
                             ? node.min[d] - point[d]
                             : ((point[d] > node.max[d]) ? point[d] - node.max[d] : 0.0);
    distance_squared += delta * delta;
  }
  return distance_squared;
}

int EdgeDistanceTree::Build(std::size_t begin, std::size_t end)
{
  Node node;
  node.begin = begin;
  node.end = end;
  node.min.fill(mfem::infinity());
  node.max.fill(-mfem::infinity());
  for (std::size_t i = begin; i < end; i++)
  {
    const auto &segment = segments[indices[i]];
    for (int d = 0; d < 3; d++)
    {
      node.min[d] = std::min({node.min[d], segment.p0[d], segment.p1[d]});
      node.max[d] = std::max({node.max[d], segment.p0[d], segment.p1[d]});
    }
  }

  const int node_index = static_cast<int>(nodes.size());
  nodes.push_back(node);
  if (end - begin <= leaf_size)
  {
    return node_index;
  }

  int axis = 0;
  for (int d = 1; d < 3; d++)
  {
    if (node.max[d] - node.min[d] > node.max[axis] - node.min[axis])
    {
      axis = d;
    }
  }
  const std::size_t mid = begin + (end - begin) / 2;
  std::nth_element(indices.begin() + begin, indices.begin() + mid, indices.begin() + end,
                   [this, axis](std::size_t a, std::size_t b)
                   {
                     const auto &sa = segments[a];
                     const auto &sb = segments[b];
                     return sa.p0[axis] + sa.p1[axis] < sb.p0[axis] + sb.p1[axis];
                   });
  const int left = Build(begin, mid);
  const int right = Build(mid, end);
  nodes[node_index].left = left;
  nodes[node_index].right = right;
  return node_index;
}

EdgeDistanceTree::NearestResult EdgeDistanceTree::Search(int node_index,
                                                         const mfem::Vector &point,
                                                         NearestResult best) const
{
  const Node &node = nodes[node_index];
  if (DistanceSquaredToBox(point, node) > best.distance_squared)
  {
    return best;
  }
  if (node.IsStub())
  {
    MFEM_ABORT("An edge-distance tree query left the nodes this rank kept (rank "
               << trim_rank << ", the tree of " << trim_label << ", " << global_size
               << " segments, kept " << segments.size() << "; the point (" << point[0]
               << ", " << point[1] << ", " << (point.Size() > 2 ? point[2] : 0.0)
               << ")): a defect of the trimming bound of the surface post set-up, not of "
                  "the input: please report it!");
  }
  if (node.IsLeaf())
  {
    for (std::size_t i = node.begin; i < node.end; i++)
    {
      const std::size_t position = indices[i];
      const std::size_t segment = global_ids.empty() ? position : global_ids[position];
      const double distance_squared = DistanceSquaredToSegment(point, segments[position]);
      if (distance_squared < best.distance_squared ||
          (distance_squared == best.distance_squared && segment < best.segment))
      {
        best = {distance_squared, segment};
      }
    }
    return best;
  }

  const double left_distance = DistanceSquaredToBox(point, nodes[node.left]);
  const double right_distance = DistanceSquaredToBox(point, nodes[node.right]);
  if (left_distance < right_distance)
  {
    best = Search(node.left, point, best);
    return Search(node.right, point, best);
  }
  best = Search(node.right, point, best);
  return Search(node.left, point, best);
}

EdgeDistanceTree::EdgeDistanceTree(std::vector<mesh::BoundaryEdgeSegment> segments_,
                                   std::vector<std::array<double, 3>> process_normals_,
                                   std::vector<SegmentMetadata> metadata_)
  : segments(std::move(segments_)), process_normals(std::move(process_normals_)),
    metadata(std::move(metadata_)), indices(segments.size())
{
  MFEM_VERIFY(!segments.empty(), "Cannot build an empty edge-distance tree!");
  MFEM_VERIFY(process_normals.empty() || process_normals.size() == segments.size(),
              "Edge-distance tree process normals must match its segments!");
  MFEM_VERIFY(metadata.empty() || metadata.size() == segments.size(),
              "Edge-distance tree metadata must match its segments!");
  std::iota(indices.begin(), indices.end(), 0);
  global_size = segments.size();
  has_process_normals = !process_normals.empty();
  has_metadata = !metadata.empty();
  nodes.reserve(NodeCount(segments.size()));
  Build(0, segments.size());
}

double EdgeDistanceTree::DistanceSquared(const mfem::Vector &point) const
{
  return Nearest(point).distance_squared;
}

bool EdgeDistanceTree::AnyWithinSquared(int node_index, const mfem::Vector &point,
                                        double tolerance_squared, double bound) const
{
  const Node &node = nodes[node_index];
  if (DistanceSquaredToBox(point, node) > bound)
  {
    return false;
  }
  if (node.IsStub())
  {
    return true;
  }
  if (node.IsLeaf())
  {
    for (std::size_t i = node.begin; i < node.end; i++)
    {
      if (DistanceSquaredToSegment(point, segments[indices[i]]) <= tolerance_squared)
      {
        return true;
      }
    }
    return false;
  }
  return AnyWithinSquared(node.left, point, tolerance_squared, bound) ||
         AnyWithinSquared(node.right, point, tolerance_squared, bound);
}

// THE PASS-OVER IS EXACT. A segment (a, b) of a node's box [m, M], the point p, u = 2^-53,
// E_d the extent on axis d of the box holding p and the root box (sum E_d^2 = D^2), g_d
// the gap of p from [m_d, M_d]. The exact value of the computed delta's expression,
// p_d - (a_d + t (b_d - a_d)) with the computed t in [0, 1], is at least g_d in size (the
// point a + t (b - a) lies in the box); its roundings (each operation rounds at most once)
// move it by at most (4 u + u^2) E_d, so delta_d^2 >= g_d^2 - (8 u + 2 u^2) E_d^2 and the
// computed squared distance is at least sum g_d^2 - (11 u + 2 u^2) D^2, while the box's
// computed distance is at most (1 + u)^5 sum g_d^2: a segment's computed squared distance
// is at least its node's less 16.02 u D^2. A node farther than the computed
// t^2 + 2^-40 D^2 (rounded down by at most 6.02 u of itself) thus holds only segments
// above t^2 when t^2 <= D^2 (2^-40 D^2 = 8192 u D^2 against 17.02 u D^2), D^2 in
// [2^-900, 2^900] (no overflow; an underflow's error is far below the margin). A point with
// no segment at most t^2 outside such nodes has every segment above t^2, so today's
// search, a minimum over segments it visits, is above t^2 too; any other point is
// answered by today's search itself. A part (a trimmed tree) passes over no node: a stub
// beyond the bound would be passed over where its search stops by name, so there today's
// search answers every point. The proof needs a leaf segment's squared distance in the
// pass-over to be the search's to the bit: both call DistanceSquaredToSegment, one function
// (compiled out of line and called from both; an inlined copy with other contractions
// could round otherwise).
bool EdgeDistanceTree::WithinSquared(const mfem::Vector &point,
                                     double tolerance_squared) const
{
  double diagonal_squared = 0.0;
  for (int d = 0; d < point.Size(); d++)
  {
    const double extent =
        std::max(nodes[0].max[d], point[d]) - std::min(nodes[0].min[d], point[d]);
    diagonal_squared += extent * extent;
  }
  if (!IsTrimmed() && tolerance_squared <= diagonal_squared &&
      diagonal_squared >= 0x1p-900 && diagonal_squared <= 0x1p+900 &&
      !AnyWithinSquared(0, point, tolerance_squared,
                        tolerance_squared + part_reach_absolute * diagonal_squared))
  {
    return false;
  }
  return DistanceSquared(point) <= tolerance_squared;
}

EdgeDistanceTree::NearestResult EdgeDistanceTree::Nearest(const mfem::Vector &point) const
{
  return Search(0, point, {mfem::infinity(), global_size});
}

double
EdgeDistanceTree::DistanceAlongEdgeToNonregularVertex(const mfem::Vector &point,
                                                      std::size_t segment_index) const
{
  if (!HasMetadata())
  {
    return mfem::infinity();
  }
  MFEM_ASSERT(segment_index < global_size, "Invalid edge segment index!");
  const std::size_t position = Position(segment_index);
  const auto &segment = segments[position];
  double length_squared = 0.0;
  double projection = 0.0;
  for (int d = 0; d < point.Size(); d++)
  {
    const double direction = segment.p1[d] - segment.p0[d];
    length_squared += direction * direction;
    projection += (point[d] - segment.p0[d]) * direction;
  }
  MFEM_VERIFY(length_squared > 0.0,
              "Automatic 3D edge topology contains a zero-length segment!");
  const double length = std::sqrt(length_squared);
  const double coordinate = std::clamp(projection / length, 0.0, length);
  const auto &distances = metadata[position].vertex_distances;
  return std::min(distances[0] + coordinate, distances[1] + length - coordinate);
}

namespace
{

// The squared distance between two axis-aligned boxes (0 when they meet).
double BoxGapSquared(const std::array<double, 3> &amin, const std::array<double, 3> &amax,
                     const std::array<double, 3> &bmin, const std::array<double, 3> &bmax)
{
  double gap_squared = 0.0;
  for (int d = 0; d < 3; d++)
  {
    const double gap = std::max({0.0, bmin[d] - amax[d], amin[d] - bmax[d]});
    gap_squared += gap * gap;
  }
  return gap_squared;
}

// The stop of a rank's part that lacks a node its own trim or reach needs.
std::string TrimShortfall(int rank, const std::string &label, const char *step)
{
  return "The " + std::string(step) + " of rank " + std::to_string(rank) +
         "'s part of the edge-distance tree of " + label +
         " reached a node the root did not send: a defect of the part's reach in the "
         "surface post set-up, not of the input: please report it!";
}

}  // namespace

std::size_t EdgeDistanceTree::HeapBytes() const
{
  return segments.capacity() * sizeof(mesh::BoundaryEdgeSegment) +
         process_normals.capacity() * sizeof(std::array<double, 3>) +
         metadata.capacity() * sizeof(SegmentMetadata) +
         (indices.capacity() + global_ids.capacity()) * sizeof(std::size_t) +
         nodes.capacity() * sizeof(Node) + trim_label.capacity();
}

std::size_t EdgeDistanceTree::NodeCount(std::size_t count)
{
  // The nodes Build makes for `count` segments (it splits at the middle above leaf_size).
  return (count <= leaf_size) ? 1 : 1 + NodeCount(count / 2) + NodeCount(count - count / 2);
}

std::size_t EdgeDistanceTree::Position(std::size_t index) const
{
  if (!IsTrimmed())
  {
    return index;
  }
  const auto it = std::lower_bound(global_ids.begin(), global_ids.end(), index);
  MFEM_VERIFY(it != global_ids.end() && *it == index,
              "An edge-distance tree read segment "
                  << index << " that this rank did not keep (rank " << trim_rank
                  << ", the tree of " << trim_label
                  << "): a defect of the trimming of the surface post set-up, not of the "
                     "input: please report it!");
  return static_cast<std::size_t>(it - global_ids.begin());
}

double EdgeDistanceTree::TrimReachSquared(const QueryBox &box) const
{
  // On a rank's part (a trimmed tree) the search below enters only the part's nodes when
  // the part holds what the whole tree's search enters: a stub entered is a named stop.
  // A distance to a segment or to a box is convex in the point: its largest value over the
  // box is at one of the box's corners.
  std::array<mfem::Vector, 8> corners;
  for (int k = 0; k < 8; k++)
  {
    corners[k].SetSize(3);
    for (int d = 0; d < 3; d++)
    {
      corners[k](d) = ((k >> d) & 1) ? box.max[d] : box.min[d];
    }
  }
  auto Farthest = [&corners](const auto &distance_squared)
  {
    double farthest = 0.0;
    for (const auto &corner : corners)
    {
      farthest = std::max(farthest, distance_squared(corner));
    }
    return farthest;
  };
  // Every leaf that is the FIRST leaf of the search of some point of the box (the search
  // follows the nearer child while it has found nothing): a child is passed over only when
  // it is farther from every point of the box than its sibling is from the farthest. After
  // that leaf the search enters no node farther than the distance it found there, which
  // over the box is at most the least farthest-corner distance of the leaf's segments.
  double reach_squared = 0.0;
  std::vector<int> stack = {0};
  while (!stack.empty())
  {
    const Node &node = nodes[stack.back()];
    stack.pop_back();
    MFEM_VERIFY(!node.IsStub(), TrimShortfall(trim_rank, trim_label, "reach"));
    if (node.IsLeaf())
    {
      double leaf_squared = mfem::infinity();
      for (std::size_t i = node.begin; i < node.end; i++)
      {
        const auto &segment = segments[indices[i]];
        leaf_squared = std::min(leaf_squared,
                                Farthest([&segment](const mfem::Vector &p)
                                         { return DistanceSquaredToSegment(p, segment); }));
      }
      reach_squared = std::max(reach_squared, leaf_squared);
      continue;
    }
    const Node &left = nodes[node.left];
    const Node &right = nodes[node.right];
    if (BoxGapSquared(box.min, box.max, left.min, left.max) <=
        Farthest([&right](const mfem::Vector &p)
                 { return DistanceSquaredToBox(p, right); }))
    {
      stack.push_back(node.left);
    }
    if (BoxGapSquared(box.min, box.max, right.min, right.max) <=
        Farthest([&left](const mfem::Vector &p) { return DistanceSquaredToBox(p, left); }))
    {
      stack.push_back(node.right);
    }
  }
  return reach_squared;
}

double EdgeDistanceTree::PartReachSquared(const QueryBox &box) const
{
  MFEM_VERIFY(!IsTrimmed(), "A rank's part is cut from the whole edge-distance tree!");
  double diagonal_squared = 0.0;
  for (int d = 0; d < 3; d++)
  {
    const double extent =
        std::max(box.max[d], nodes[0].max[d]) - std::min(box.min[d], nodes[0].min[d]);
    diagonal_squared += extent * extent;
  }
  return TrimReachSquared(box) + part_reach_absolute * diagonal_squared;
}

std::shared_ptr<const EdgeDistanceTree>
EdgeDistanceTree::Trimmed(const std::vector<QueryBox> &boxes,
                          const std::vector<double> &reaches_squared, int rank,
                          std::string label) const
{
  MFEM_VERIFY(boxes.size() == reaches_squared.size() && rank >= 0,
              "An edge-distance tree is trimmed with one reach a box!");
  // Every node within the reach of a box (a child's box lies inside its parent's), in
  // index order. Trimming a rank's part (a trimmed tree): a stub within the reach is a node
  // the part lacks, a named stop (never another answer).
  std::vector<int> kept;
  for (std::size_t i = 0; i < boxes.size(); i++)
  {
    std::vector<int> stack = {0};
    while (!stack.empty())
    {
      const int n = stack.back();
      stack.pop_back();
      const Node &node = nodes[n];
      if (BoxGapSquared(boxes[i].min, boxes[i].max, node.min, node.max) <=
          reaches_squared[i])
      {
        MFEM_VERIFY(!node.IsStub(), TrimShortfall(trim_rank, trim_label, "trim"));
        kept.push_back(n);
        if (!node.IsLeaf())
        {
          stack.insert(stack.end(), {node.left, node.right});
        }
      }
    }
  }
  std::sort(kept.begin(), kept.end());
  kept.erase(std::unique(kept.begin(), kept.end()), kept.end());
  // The kept leaves' segments (their positions in this tree), in global order.
  std::shared_ptr<EdgeDistanceTree> trimmed(new EdgeDistanceTree());
  std::vector<std::size_t> positions;
  for (const int n : kept)
  {
    for (std::size_t i = nodes[n].begin; nodes[n].IsLeaf() && i < nodes[n].end; i++)
    {
      positions.push_back(indices[i]);
    }
  }
  std::sort(positions.begin(), positions.end());
  for (const std::size_t s : positions)
  {
    trimmed->global_ids.push_back(global_ids.empty() ? s : global_ids[s]);
    trimmed->segments.push_back(segments[s]);
    if (HasProcessNormals())
    {
      trimmed->process_normals.push_back(process_normals[s]);
    }
    if (HasMetadata())
    {
      trimmed->metadata.push_back(metadata[s]);
    }
  }
  auto IsKept = [&kept](int n) { return std::binary_search(kept.begin(), kept.end(), n); };
  auto Compact = [&positions](std::size_t s)
  {
    return static_cast<std::size_t>(
        std::lower_bound(positions.begin(), positions.end(), s) - positions.begin());
  };
  // The kept nodes in the same tree order; an unkept child of a kept node becomes a stub.
  auto Copy = [&](const auto &self, int n) -> int
  {
    Node node = nodes[n];
    const int index = static_cast<int>(trimmed->nodes.size());
    if (!IsKept(n) || node.IsLeaf())
    {
      node.begin = trimmed->indices.size();
      for (std::size_t i = nodes[n].begin; IsKept(n) && i < nodes[n].end; i++)
      {
        trimmed->indices.push_back(Compact(indices[i]));
      }
      node.end = trimmed->indices.size();
      if (!IsKept(n))
      {
        node.left = node.right = -2;
      }
      trimmed->nodes.push_back(node);
      return index;
    }
    trimmed->nodes.push_back(node);
    const int left = self(self, node.left);
    const int right = self(self, node.right);
    trimmed->nodes[index].left = left;
    trimmed->nodes[index].right = right;
    return index;
  };
  Copy(Copy, 0);
  for (auto *ids : {&trimmed->global_ids, &trimmed->indices})
  {
    ids->shrink_to_fit();
  }
  trimmed->segments.shrink_to_fit();
  trimmed->process_normals.shrink_to_fit();
  trimmed->metadata.shrink_to_fit();
  trimmed->nodes.shrink_to_fit();
  trimmed->global_size = global_size;
  trimmed->has_process_normals = has_process_normals;
  trimmed->has_metadata = has_metadata;
  trimmed->trim_rank = rank;
  trimmed->trim_label = std::move(label);
  return trimmed;
}

void EdgeDistanceTree::Pack(std::vector<double> &reals,
                            std::vector<long long int> &ints) const
{
  ints = {static_cast<long long int>(nodes.size()),
          static_cast<long long int>(segments.size()),
          static_cast<long long int>(indices.size()),
          static_cast<long long int>(global_ids.size()),
          static_cast<long long int>(global_size),
          has_process_normals,
          has_metadata,
          trim_rank,
          static_cast<long long int>(trim_label.size())};
  reals.clear();
  for (const auto &node : nodes)
  {
    reals.insert(reals.end(), node.min.begin(), node.min.end());
    reals.insert(reals.end(), node.max.begin(), node.max.end());
    ints.insert(ints.end(), {static_cast<long long int>(node.begin),
                             static_cast<long long int>(node.end), node.left, node.right});
  }
  for (std::size_t s = 0; s < segments.size(); s++)
  {
    reals.insert(reals.end(), segments[s].p0.begin(), segments[s].p0.end());
    reals.insert(reals.end(), segments[s].p1.begin(), segments[s].p1.end());
  }
  for (const auto &normal : process_normals)
  {
    reals.insert(reals.end(), normal.begin(), normal.end());
  }
  for (const auto &entry : metadata)
  {
    reals.insert(reals.end(), entry.vertex_distances.begin(), entry.vertex_distances.end());
    ints.insert(ints.end(), {entry.component, entry.chain, entry.vertex_types[0],
                             entry.vertex_types[1]});
  }
  for (const std::size_t i : indices)
  {
    ints.push_back(static_cast<long long int>(i));
  }
  for (const std::size_t id : global_ids)
  {
    ints.push_back(static_cast<long long int>(id));
  }
  ints.insert(ints.end(), trim_label.begin(), trim_label.end());
}

std::shared_ptr<const EdgeDistanceTree>
EdgeDistanceTree::Unpack(const std::vector<double> &reals,
                         const std::vector<long long int> &ints)
{
  MFEM_VERIFY(ints.size() >= 9, "An edge-distance tree's packed form is too short!");
  const auto n_nodes = static_cast<std::size_t>(ints[0]),
             n_seg = static_cast<std::size_t>(ints[1]);
  const auto n_ind = static_cast<std::size_t>(ints[2]),
             n_ids = static_cast<std::size_t>(ints[3]);
  std::shared_ptr<EdgeDistanceTree> tree(new EdgeDistanceTree());
  tree->global_size = static_cast<std::size_t>(ints[4]);
  tree->has_process_normals = ints[5] != 0;
  tree->has_metadata = ints[6] != 0;
  tree->trim_rank = static_cast<int>(ints[7]);
  const auto n_label = static_cast<std::size_t>(ints[8]);
  const std::size_t n_meta = tree->has_metadata ? n_seg : 0;
  const std::size_t n_normals = tree->has_process_normals ? n_seg : 0;
  MFEM_VERIFY(ints.size() == 9 + 4 * n_nodes + 4 * n_meta + n_ind + n_ids + n_label &&
                  reals.size() == 6 * n_nodes + 6 * n_seg + 3 * n_normals + 2 * n_meta,
              "An edge-distance tree's packed form does not match its sizes!");
  tree->nodes.resize(n_nodes);
  tree->segments.resize(n_seg);
  tree->process_normals.resize(n_normals);
  tree->metadata.resize(n_meta);
  tree->indices.resize(n_ind);
  tree->global_ids.resize(n_ids);
  const double *real = reals.data();
  const long long int *integer = ints.data() + 9;
  for (auto &node : tree->nodes)
  {
    std::copy(real, real + 3, node.min.begin());
    std::copy(real + 3, real + 6, node.max.begin());
    real += 6;
    node.begin = static_cast<std::size_t>(integer[0]);
    node.end = static_cast<std::size_t>(integer[1]);
    node.left = static_cast<int>(integer[2]);
    node.right = static_cast<int>(integer[3]);
    integer += 4;
  }
  for (auto &segment : tree->segments)
  {
    std::copy(real, real + 3, segment.p0.begin());
    std::copy(real + 3, real + 6, segment.p1.begin());
    real += 6;
  }
  for (auto &normal : tree->process_normals)
  {
    std::copy(real, real + 3, normal.begin());
    real += 3;
  }
  for (auto &entry : tree->metadata)
  {
    std::copy(real, real + 2, entry.vertex_distances.begin());
    real += 2;
    entry.component = static_cast<int>(integer[0]);
    entry.chain = static_cast<int>(integer[1]);
    entry.vertex_types = {static_cast<int>(integer[2]), static_cast<int>(integer[3])};
    integer += 4;
  }
  for (auto &i : tree->indices)
  {
    i = static_cast<std::size_t>(*integer++);
  }
  for (auto &id : tree->global_ids)
  {
    id = static_cast<std::size_t>(*integer++);
  }
  tree->trim_label.assign(integer, integer + n_label);
  return tree;
}

EdgeFrame BuildEdgeFrame(const mesh::BoundaryEdgeSegment &segment,
                         const std::array<double, 3> &configured_normal, int dimension)
{
  EdgeFrame frame{};
  frame.normal = configured_normal;
  if (dimension == 2)
  {
    frame.normal[2] = 0.0;
    frame.tangent[2] = 1.0;
  }
  else
  {
    double tangent_norm_squared = 0.0;
    for (int d = 0; d < 3; d++)
    {
      frame.tangent[d] = segment.p1[d] - segment.p0[d];
      tangent_norm_squared += frame.tangent[d] * frame.tangent[d];
    }
    MFEM_VERIFY(tangent_norm_squared > 0.0,
                "A 3D polarized edge diagnostic encountered a zero-length segment!");
    const double inverse_tangent_norm = 1.0 / std::sqrt(tangent_norm_squared);
    for (double &value : frame.tangent)
    {
      value *= inverse_tangent_norm;
    }
    double normal_tangent = 0.0;
    for (int d = 0; d < 3; d++)
    {
      normal_tangent += frame.normal[d] * frame.tangent[d];
    }
    for (int d = 0; d < 3; d++)
    {
      frame.normal[d] -= normal_tangent * frame.tangent[d];
    }
  }

  double normal_norm_squared = 0.0;
  for (int d = 0; d < 3; d++)
  {
    normal_norm_squared += frame.normal[d] * frame.normal[d];
  }
  MFEM_VERIFY(normal_norm_squared > 1.0e-12,
              "Interface dielectric \"EdgeFrameNormal\" is parallel to an edge segment!");
  const double inverse_normal_norm = 1.0 / std::sqrt(normal_norm_squared);
  for (double &value : frame.normal)
  {
    value *= inverse_normal_norm;
  }

  frame.transverse = {
      frame.normal[1] * frame.tangent[2] - frame.normal[2] * frame.tangent[1],
      frame.normal[2] * frame.tangent[0] - frame.normal[0] * frame.tangent[2],
      frame.normal[0] * frame.tangent[1] - frame.normal[1] * frame.tangent[0]};
  return frame;
}

std::array<double, 6> GetPolarizedEdgeEnergyDensity(
    const mfem::Vector &point, const mesh::BoundaryEdgeSegment &segment,
    const EdgeFrame &frame, const mfem::Vector &field, const mfem::Vector &displacement)
{
  MFEM_ASSERT(point.Size() == field.Size() && field.Size() == displacement.Size(),
              "Edge energy vectors must have matching dimensions!");
  double side_coordinate = 0.0;
  for (int d = 0; d < point.Size(); d++)
  {
    side_coordinate += (point[d] - segment.p0[d]) * frame.normal[d];
  }
  const std::size_t side_offset = side_coordinate >= 0.0 ? 0 : 3;

  std::array<double, 6> energy{};
  for (std::size_t component = 0; component < 3; component++)
  {
    const auto &axis = component == 0   ? frame.normal
                       : component == 1 ? frame.transverse
                                        : frame.tangent;
    double field_component = 0.0;
    double displacement_component = 0.0;
    for (int d = 0; d < field.Size(); d++)
    {
      field_component += field[d] * axis[d];
      displacement_component += displacement[d] * axis[d];
    }
    energy[side_offset + component] = 0.5 * field_component * displacement_component;
  }
  return energy;
}

namespace
{

// The coincidence test of a perimeter segment with an exclusion polyline: its two ends and
// its midpoint each lie within the tolerance of one listed segment. With `sagittas` (one
// per listed segment, the sagitta-aware rule B5 of decision 657 (a)) the tolerance against
// listed segment i is sqrt(distance_tolerance_squared) + sagittas[i] (a point ON the true
// arc of a listed chord lies up to the chord's sagitta off it; a listed segment of sagitta
// 0 keeps the squared comparison of the plain rule bitwise). The nearest listed segment
// decides first; a point farther than the widest band from it is coincident with none; a
// point inside the widest band but outside its nearest segment's own band is tested against
// the listed segments of larger sagitta one by one (near the joint of a straight piece and
// an arc chord the nearest segment can be the straight piece while the point is on the
// arc).
bool IsCoincidentWithExcludedBoundary(const mesh::BoundaryEdgeSegment &segment,
                                      const EdgeDistanceTree &excluded_tree,
                                      int space_dimension,
                                      double distance_tolerance_squared,
                                      const std::vector<double> &sagittas = {},
                                      double max_sagitta = 0.0)
{
  MFEM_ASSERT(sagittas.empty() || sagittas.size() == excluded_tree.Size(),
              "Exclusion segment sagittas must parallel the exclusion segments!");
  const double tolerance = std::sqrt(distance_tolerance_squared);
  auto BoundSquared = [&](std::size_t index)
  {
    if (sagittas.empty() || sagittas[index] == 0.0)
    {
      return distance_tolerance_squared;
    }
    const double bound = tolerance + sagittas[index];
    return bound * bound;
  };
  const double widest = tolerance + max_sagitta;
  const double widest_squared =
      sagittas.empty() ? distance_tolerance_squared : widest * widest;
  mfem::Vector point(space_dimension);
  for (const double t : {0.0, 0.5, 1.0})
  {
    for (int d = 0; d < space_dimension; d++)
    {
      point[d] = (1.0 - t) * segment.p0[d] + t * segment.p1[d];
    }
    const auto nearest = excluded_tree.Nearest(point);
    if (nearest.distance_squared <= BoundSquared(nearest.segment))
    {
      continue;
    }
    if (nearest.distance_squared > widest_squared)
    {
      return false;
    }
    bool coincident = false;
    for (std::size_t i = 0; i < sagittas.size() && !coincident; i++)
    {
      coincident = sagittas[i] > sagittas[nearest.segment] &&
                   excluded_tree.DistanceSquaredToSegment(point, i) <= BoundSquared(i);
    }
    if (!coincident)
    {
      return false;
    }
  }
  return true;
}

double SegmentLength(const mesh::BoundaryEdgeSegment &segment)
{
  double length_squared = 0.0;
  for (int d = 0; d < 3; d++)
  {
    const double delta = segment.p1[d] - segment.p0[d];
    length_squared += delta * delta;
  }
  return std::sqrt(length_squared);
}

// The exclusion list's record before the test (the listed segments, their total length,
// the tolerance, the largest sagitta); the callers complete it with the perimeter's count /
// length, the removed count / length (the coincidence test) and RecordEdgeExclusionEnds.
EdgeExclusionRecord
BeginEdgeExclusionRecord(const std::vector<mesh::BoundaryEdgeSegment> &exclusion_segments,
                         const std::vector<double> &sagittas, double tolerance)
{
  EdgeExclusionRecord record;
  record.exclude_segments_count = exclusion_segments.size();
  for (const auto &segment : exclusion_segments)
  {
    record.exclude_segments_length += SegmentLength(segment);
  }
  record.tolerance = tolerance;
  record.max_sagitta =
      sagittas.empty() ? 0.0 : *std::max_element(sagittas.begin(), sagittas.end());
  return record;
}

double PointSegmentDistanceSquared(const std::array<double, 3> &point,
                                   const mesh::BoundaryEdgeSegment &segment)
{
  double direction[3], offset[3];
  double length_squared = 0.0;
  double projection = 0.0;
  for (int d = 0; d < 3; d++)
  {
    direction[d] = segment.p1[d] - segment.p0[d];
    offset[d] = point[d] - segment.p0[d];
    length_squared += direction[d] * direction[d];
    projection += offset[d] * direction[d];
  }
  const double t =
      (length_squared > 0.0) ? std::clamp(projection / length_squared, 0.0, 1.0) : 0.0;
  double distance_squared = 0.0;
  for (int d = 0; d < 3; d++)
  {
    const double delta = offset[d] - t * direction[d];
    distance_squared += delta * delta;
  }
  return distance_squared;
}

// The number of connected components of a graph on `count` nodes given its edges.
std::size_t CountComponents(std::size_t count,
                            const std::vector<std::pair<std::size_t, std::size_t>> &edges)
{
  std::vector<std::size_t> parent(count);
  std::iota(parent.begin(), parent.end(), 0);
  auto Find = [&](std::size_t a)
  {
    while (parent[a] != a)
    {
      parent[a] = parent[parent[a]];
      a = parent[a];
    }
    return a;
  };
  std::size_t components = count;
  for (const auto &[a, b] : edges)
  {
    const std::size_t ra = Find(a), rb = Find(b);
    if (ra != rb)
    {
      parent[ra] = rb;
      components--;
    }
  }
  return components;
}

// The listed segments' END points (decision 667 (1)): the endpoints no other listed
// segment's endpoint meets within the tolerance; also the number of listed chains (the
// listed segments joined end to end within the tolerance).
std::vector<std::array<double, 3>>
ListedChainEnds(const std::vector<mesh::BoundaryEdgeSegment> &exclusion_segments,
                double tolerance, std::size_t &listed_chains)
{
  std::vector<std::array<double, 3>> endpoints;
  endpoints.reserve(2 * exclusion_segments.size());
  for (const auto &segment : exclusion_segments)
  {
    endpoints.push_back(segment.p0);
    endpoints.push_back(segment.p1);
  }
  const double tolerance_squared = tolerance * tolerance;
  auto Meets = [&](std::size_t i, std::size_t j)
  {
    double distance_squared = 0.0;
    for (int d = 0; d < 3; d++)
    {
      const double delta = endpoints[i][d] - endpoints[j][d];
      distance_squared += delta * delta;
    }
    return distance_squared <= tolerance_squared;
  };
  std::vector<bool> joined(endpoints.size(), false);
  std::vector<std::pair<std::size_t, std::size_t>> joints;
  for (std::size_t i = 0; i < endpoints.size(); i++)
  {
    for (std::size_t j = i + 1; j < endpoints.size(); j++)
    {
      if (i / 2 != j / 2 && Meets(i, j))
      {
        joined[i] = joined[j] = true;
        joints.emplace_back(i / 2, j / 2);
      }
    }
  }
  listed_chains = CountComponents(exclusion_segments.size(), joints);
  std::vector<std::array<double, 3>> ends;
  for (std::size_t i = 0; i < endpoints.size(); i++)
  {
    if (!joined[i])
    {
      ends.push_back(endpoints[i]);
    }
  }
  return ends;
}

// The maximal runs of removed perimeter segments chained by shared vertices. Vertices are
// compared exactly, as the perimeter's coordinates come from the mesh vertices
// (GetVertexCoordinates) and two segments at one vertex carry identical copies.
std::size_t CountRemovedRuns(const std::vector<mesh::BoundaryEdgeSegment> &segments,
                             const std::vector<bool> &excluded)
{
  std::map<std::array<double, 3>, std::size_t> first_at_vertex;
  std::vector<std::pair<std::size_t, std::size_t>> shared;
  std::size_t removed = 0;
  for (std::size_t i = 0; i < segments.size(); i++)
  {
    if (!excluded[i])
    {
      continue;
    }
    for (const auto &vertex : {segments[i].p0, segments[i].p1})
    {
      auto [it, inserted] = first_at_vertex.emplace(vertex, removed);
      if (!inserted)
      {
        shared.emplace_back(it->second, removed);
      }
    }
    removed++;
  }
  return CountComponents(removed, shared);
}

struct ElementBounds
{
  mfem::Vector center;
  double radius;
  double diameter;
};

ElementBounds GetElementBounds(const mfem::ParMesh &mesh, int element)
{
  const int dim = mesh.SpaceDimension();
  mfem::DenseMatrix points;
  if (mesh.GetNodes())
  {
    auto &mutable_mesh = const_cast<mfem::ParMesh &>(mesh);
    auto &T = *mutable_mesh.GetElementTransformation(element);
    const int order = mesh.GetNodes()->FESpace()->GetMaxElementOrder();
    const auto *refined =
        mfem::GlobGeometryRefiner.Refine(T.GetGeometryType(), std::max(1, order));
    T.Transform(refined->RefPts, points);
  }
  else
  {
    const int *vertices = mesh.GetElement(element)->GetVertices();
    const int count = mesh.GetElement(element)->GetNVertices();
    points.SetSize(dim, count);
    for (int j = 0; j < count; j++)
    {
      const double *coordinate = mesh.GetVertex(vertices[j]);
      for (int d = 0; d < dim; d++)
      {
        points(d, j) = coordinate[d];
      }
    }
  }

  mfem::Vector center(dim);
  center = 0.0;
  for (int j = 0; j < points.Width(); j++)
  {
    for (int d = 0; d < dim; d++)
    {
      center[d] += points(d, j);
    }
  }
  center /= points.Width();

  double radius_squared = 0.0;
  for (int j = 0; j < points.Width(); j++)
  {
    double distance_squared = 0.0;
    for (int d = 0; d < dim; d++)
    {
      const double delta = points(d, j) - center[d];
      distance_squared += delta * delta;
    }
    radius_squared = std::max(radius_squared, distance_squared);
  }
  const double radius = std::sqrt(radius_squared);
  return {std::move(center), radius, 2.0 * radius};
}

}  // namespace

namespace
{

std::vector<mesh::BoundaryEdgeSegment>
ExclusionSegments(const std::vector<std::array<double, 6>> &exclude_segments)
{
  std::vector<mesh::BoundaryEdgeSegment> segments;
  segments.reserve(exclude_segments.size());
  for (const auto &s : exclude_segments)
  {
    segments.push_back({{s[0], s[1], s[2]}, {s[3], s[4], s[5]}});
  }
  return segments;
}

}  // namespace

void RecordEdgeExclusionEnds(const std::vector<mesh::BoundaryEdgeSegment> &segments,
                             const std::vector<bool> &excluded,
                             const std::vector<std::array<double, 6>> &exclude_segments,
                             double tolerance, EdgeExclusionRecord &record)
{
  MFEM_VERIFY(excluded.size() == segments.size(),
              "The exclusion flags must parallel the perimeter segments!");
  const auto exclusion_segments = ExclusionSegments(exclude_segments);
  const auto ends = ListedChainEnds(exclusion_segments, tolerance, record.listed_chains);
  record.removed_runs = CountRemovedRuns(segments, excluded);
  // Decision 667 (1): per listed end, the ONE kept perimeter segment containing it (the
  // nearest within the tolerance; a tie keeps the first in perimeter order); a kept segment
  // containing two ends is credited once.
  const double tolerance_squared = tolerance * tolerance;
  std::set<std::size_t> straddling;
  for (const auto &end : ends)
  {
    std::size_t nearest = segments.size();
    double nearest_squared = 0.0;
    for (std::size_t i = 0; i < segments.size(); i++)
    {
      if (excluded[i])
      {
        continue;
      }
      const double distance_squared = PointSegmentDistanceSquared(end, segments[i]);
      if (distance_squared <= tolerance_squared &&
          (nearest == segments.size() || distance_squared < nearest_squared))
      {
        nearest = i;
        nearest_squared = distance_squared;
      }
    }
    if (nearest < segments.size())
    {
      straddling.insert(nearest);
    }
  }
  record.straddling_perimeter_length = 0.0;
  for (const std::size_t i : straddling)
  {
    record.straddling_perimeter_length += SegmentLength(segments[i]);
  }
}

void ExcludeCoincidentEdgeSegments(
    const std::vector<std::array<double, 6>> &exclude_segments,
    const std::vector<double> &sagittas, double tolerance, int space_dimension,
    std::vector<mesh::BoundaryEdgeSegment> &edge_segments, EdgeExclusionRecord *record)
{
  if (exclude_segments.empty())
  {
    return;
  }
  MFEM_VERIFY(tolerance > 0.0,
              "Interface dielectric \"EdgeExcludeSegments\" need a positive tolerance!");
  MFEM_VERIFY(sagittas.empty() || sagittas.size() == exclude_segments.size(),
              "Interface dielectric \"EdgeExcludeSegmentSagittas\" must list one sagitta "
              "per \"EdgeExcludeSegments\" entry!");
  auto exclusion_segments = ExclusionSegments(exclude_segments);
  EdgeExclusionRecord local_record =
      BeginEdgeExclusionRecord(exclusion_segments, sagittas, tolerance);
  const EdgeDistanceTree excluded_tree(std::move(exclusion_segments));
  const double tolerance_squared = tolerance * tolerance;
  std::vector<bool> excluded(edge_segments.size(), false);
  for (std::size_t i = 0; i < edge_segments.size(); i++)
  {
    const auto &segment = edge_segments[i];
    local_record.perimeter_count++;
    local_record.perimeter_length += SegmentLength(segment);
    excluded[i] = IsCoincidentWithExcludedBoundary(segment, excluded_tree, space_dimension,
                                                   tolerance_squared, sagittas,
                                                   local_record.max_sagitta);
    if (excluded[i])
    {
      local_record.excluded_perimeter_count++;
      local_record.excluded_perimeter_length += SegmentLength(segment);
    }
  }
  RecordEdgeExclusionEnds(edge_segments, excluded, exclude_segments, tolerance,
                          local_record);
  // The retained perimeter keeps its order (the within-radius tree is a function of it).
  std::size_t kept = 0;
  for (std::size_t i = 0; i < edge_segments.size(); i++)
  {
    if (!excluded[i])
    {
      edge_segments[kept++] = edge_segments[i];
    }
  }
  edge_segments.resize(kept);
  MFEM_VERIFY(!edge_segments.empty(),
              "Interface dielectric \"EdgeExcludeSegments\" removed the entire perimeter!");
  if (record)
  {
    *record = local_record;
  }
}

void ExcludeCoincidentMetalEdgeSegmentIndices(
    const MetalEdgeGeometry &geometry,
    const std::vector<std::array<double, 6>> &exclude_segments,
    const std::vector<double> &sagittas, double tolerance, int space_dimension,
    std::vector<std::size_t> &segment_indices, EdgeExclusionRecord *record)
{
  if (exclude_segments.empty())
  {
    return;
  }
  MFEM_VERIFY(tolerance > 0.0,
              "Interface dielectric \"EdgeExcludeSegments\" need a positive tolerance!");
  MFEM_VERIFY(sagittas.empty() || sagittas.size() == exclude_segments.size(),
              "Interface dielectric \"EdgeExcludeSegmentSagittas\" must list one sagitta "
              "per \"EdgeExcludeSegments\" entry!");
  auto exclusion_segments = ExclusionSegments(exclude_segments);
  EdgeExclusionRecord local_record =
      BeginEdgeExclusionRecord(exclusion_segments, sagittas, tolerance);
  const EdgeDistanceTree excluded_tree(std::move(exclusion_segments));
  const double tolerance_squared = tolerance * tolerance;
  auto SegmentOf = [&](std::size_t index)
  {
    MFEM_VERIFY(index < geometry.segments.size(),
                "Invalid automatically extracted metal edge segment index!");
    const auto &source = geometry.segments[index];
    return mesh::BoundaryEdgeSegment{geometry.vertices[source.vertices[0]].coordinate,
                                     geometry.vertices[source.vertices[1]].coordinate};
  };
  std::vector<mesh::BoundaryEdgeSegment> segments;
  segments.reserve(segment_indices.size());
  std::vector<bool> excluded(segment_indices.size(), false);
  for (std::size_t i = 0; i < segment_indices.size(); i++)
  {
    segments.push_back(SegmentOf(segment_indices[i]));
    const auto &segment = segments.back();
    local_record.perimeter_count++;
    local_record.perimeter_length += SegmentLength(segment);
    excluded[i] = IsCoincidentWithExcludedBoundary(segment, excluded_tree, space_dimension,
                                                   tolerance_squared, sagittas,
                                                   local_record.max_sagitta);
    if (excluded[i])
    {
      local_record.excluded_perimeter_count++;
      local_record.excluded_perimeter_length += SegmentLength(segment);
    }
  }
  RecordEdgeExclusionEnds(segments, excluded, exclude_segments, tolerance, local_record);
  std::size_t kept = 0;
  for (std::size_t i = 0; i < segment_indices.size(); i++)
  {
    if (!excluded[i])
    {
      segment_indices[kept++] = segment_indices[i];
    }
  }
  segment_indices.resize(kept);
  MFEM_VERIFY(!segment_indices.empty(),
              "Interface dielectric \"EdgeExcludeSegments\" removed the entire "
              "automatically extracted perimeter!");
  if (record)
  {
    *record = local_record;
  }
}

namespace
{

// BuildEdgeDistanceTree's tree of the perimeter `edge_segments` once every list is formed
// (with exclusion attributes: `excluded_segments` and the mesh's box `bbmin`, `bbmax`); no
// collective.
std::shared_ptr<const EdgeDistanceTree> EdgeDistanceTreeOfSegments(
    const mfem::ParMesh &mesh, std::vector<mesh::BoundaryEdgeSegment> edge_segments,
    bool exclude_attributes, std::vector<mesh::BoundaryEdgeSegment> excluded_segments,
    const mfem::Vector &bbmin, const mfem::Vector &bbmax,
    const std::optional<std::array<double, 3>> &process_normal,
    const std::vector<std::array<double, 6>> &edge_exclude_segments,
    double edge_exclude_segment_tolerance,
    const std::vector<double> &edge_exclude_segment_sagittas, EdgeExclusionRecord *record)
{
  MFEM_VERIFY(!edge_segments.empty(),
              "No perimeter was found for interface dielectric edge attributes!");
  if (exclude_attributes)
  {
    MFEM_VERIFY(!excluded_segments.empty(),
                "No boundary geometry was found for interface dielectric edge exclusion "
                "attributes!");
    const EdgeDistanceTree excluded_tree(std::move(excluded_segments));
    double extent = 0.0;
    for (int d = 0; d < mesh.SpaceDimension(); d++)
    {
      extent = std::max(extent, bbmax[d] - bbmin[d]);
    }
    MFEM_VERIFY(extent > 0.0,
                "Degenerate mesh geometry for interface dielectric edge exclusion!");
    const double tolerance_squared = 1.0e-20 * extent * extent;
    edge_segments.erase(std::remove_if(edge_segments.begin(), edge_segments.end(),
                                       [&](const auto &segment)
                                       {
                                         return IsCoincidentWithExcludedBoundary(
                                             segment, excluded_tree, mesh.SpaceDimension(),
                                             tolerance_squared);
                                       }),
                        edge_segments.end());
    MFEM_VERIFY(!edge_segments.empty(),
                "Interface dielectric edge exclusion removed the entire perimeter!");
  }
  ExcludeCoincidentEdgeSegments(edge_exclude_segments, edge_exclude_segment_sagittas,
                                edge_exclude_segment_tolerance, mesh.SpaceDimension(),
                                edge_segments, record);
  if (process_normal && mesh.SpaceDimension() == 3)
  {
    const double normal_squared = std::inner_product(
        process_normal->begin(), process_normal->end(), process_normal->begin(), 0.0);
    MFEM_VERIFY(normal_squared > 0.0,
                "Interface dielectric \"EdgeFrameNormal\" must be nonzero!");
    edge_segments.erase(std::remove_if(edge_segments.begin(), edge_segments.end(),
                                       [&](const auto &segment)
                                       {
                                         std::array<double, 3> tangent{};
                                         double tangent_squared = 0.0;
                                         double normal_tangent = 0.0;
                                         for (int d = 0; d < 3; d++)
                                         {
                                           tangent[d] = segment.p1[d] - segment.p0[d];
                                           tangent_squared += tangent[d] * tangent[d];
                                           normal_tangent +=
                                               (*process_normal)[d] * tangent[d];
                                         }
                                         return normal_squared * tangent_squared -
                                                    normal_tangent * normal_tangent <=
                                                1.0e-12 * normal_squared * tangent_squared;
                                       }),
                        edge_segments.end());
    MFEM_VERIFY(!edge_segments.empty(),
                "Interface dielectric edge extraction retained no segments transverse "
                "to \"EdgeFrameNormal\"!");
  }
  return std::make_shared<EdgeDistanceTree>(std::move(edge_segments));
}

}  // namespace

std::shared_ptr<const EdgeDistanceTree>
BuildEdgeDistanceTree(const mfem::ParMesh &mesh, const std::vector<int> &edge_attributes,
                      const std::vector<int> &edge_exclude_attributes,
                      const std::optional<std::array<double, 3>> &process_normal,
                      const std::vector<std::array<double, 6>> &edge_exclude_segments,
                      double edge_exclude_segment_tolerance,
                      const std::vector<double> &edge_exclude_segment_sagittas,
                      EdgeExclusionRecord *record, bool root_only)
{
  // Every collective first (root_only: the lists are the root's alone; another rank makes
  // the same calls on empty lists and gets nullptr), then the holder's steps: a stop of the
  // root's steps is told on every rank.
  auto edge_marker = mesh::BdrAttrToMarker(mesh, edge_attributes, true);
  auto edge_segments = mesh::GetBoundaryEdgeSegments(mesh, edge_marker, root_only);
  std::vector<mesh::BoundaryEdgeSegment> excluded_segments;
  mfem::Vector bbmin, bbmax;
  if (!edge_exclude_attributes.empty())
  {
    auto exclude_marker = mesh::BdrAttrToMarker(mesh, edge_exclude_attributes, true);
    excluded_segments =
        mesh::GetBoundaryElementEdgeSegments(mesh, exclude_marker, false, root_only);
    mesh::GetAxisAlignedBoundingBox(mesh, bbmin, bbmax);  // collective
  }
  auto Tree = [&]()
  {
    return EdgeDistanceTreeOfSegments(
        mesh, std::move(edge_segments), !edge_exclude_attributes.empty(),
        std::move(excluded_segments), bbmin, bbmax, process_normal, edge_exclude_segments,
        edge_exclude_segment_tolerance, edge_exclude_segment_sagittas, record);
  };
  if (!root_only)
  {
    return Tree();  // every rank holds the lists: a stop is raised on every rank
  }
  std::shared_ptr<const EdgeDistanceTree> tree;
  std::string stop;
  try
  {
    tree = Mpi::Root(mesh.GetComm()) ? Tree() : nullptr;
  }
  catch (const std::exception &error)
  {
    stop = error.what();
  }
  StopEveryRankIfAny(mesh.GetComm(), "the edge-distance tree of edge attributes", stop);
  return tree;
}

std::vector<std::size_t>
GetInterfaceMetalEdgeSegmentIndices(const MetalEdgeGeometry &geometry, int interface_index,
                                    InterfaceDielectric interface_type, bool physical_only)
{
  MFEM_VERIFY(interface_type != InterfaceDielectric::DEFAULT,
              "Automatic metal edge selection requires an explicit MA, MS, or SA "
              "interface type!");
  std::vector<std::size_t> indices;
  for (std::size_t i = 0; i < geometry.segments.size(); i++)
  {
    const auto &segment = geometry.segments[i];
    if (physical_only && segment.type != MetalEdgeSegmentType::PHYSICAL)
    {
      continue;
    }
    const auto &interfaces =
        interface_type == InterfaceDielectric::SA   ? segment.sa_interfaces
        : interface_type == InterfaceDielectric::MS ? segment.ms_interfaces
                                                    : segment.ma_interfaces;
    if (std::find(interfaces.begin(), interfaces.end(), interface_index) !=
        interfaces.end())
    {
      indices.push_back(i);
    }
  }
  MFEM_VERIFY(!indices.empty(),
              "No physical metal perimeter was found for automatically extracted "
              "interface "
                  << interface_index << "!");
  return indices;
}

namespace
{

// ExcludeMetalEdgeSegmentIndices' step once every list is formed; no collective.
void ExcludeIndicesOnExcludedBoundary(
    const mfem::ParMesh &mesh, const MetalEdgeGeometry &geometry,
    std::vector<mesh::BoundaryEdgeSegment> excluded_segments, const mfem::Vector &bbmin,
    const mfem::Vector &bbmax, std::vector<std::size_t> &segment_indices)
{
  MFEM_VERIFY(!excluded_segments.empty(),
              "No boundary geometry was found for interface dielectric edge exclusion "
              "attributes!");
  const EdgeDistanceTree excluded_tree(std::move(excluded_segments));
  double extent = 0.0;
  for (int d = 0; d < mesh.SpaceDimension(); d++)
  {
    extent = std::max(extent, bbmax[d] - bbmin[d]);
  }
  MFEM_VERIFY(extent > 0.0,
              "Degenerate mesh geometry for interface dielectric edge exclusion!");
  const double tolerance_squared = 1.0e-20 * extent * extent;
  segment_indices.erase(
      std::remove_if(segment_indices.begin(), segment_indices.end(),
                     [&](std::size_t index)
                     {
                       MFEM_VERIFY(index < geometry.segments.size(),
                                   "Invalid automatically extracted metal edge segment "
                                   "index!");
                       const auto &source = geometry.segments[index];
                       const mesh::BoundaryEdgeSegment segment{
                           geometry.vertices[source.vertices[0]].coordinate,
                           geometry.vertices[source.vertices[1]].coordinate};
                       return IsCoincidentWithExcludedBoundary(segment, excluded_tree,
                                                               mesh.SpaceDimension(),
                                                               tolerance_squared);
                     }),
      segment_indices.end());
  MFEM_VERIFY(!segment_indices.empty(),
              "Interface dielectric edge exclusion removed the entire automatically "
              "extracted perimeter!");
}

}  // namespace

void ExcludeMetalEdgeSegmentIndices(const mfem::ParMesh &mesh,
                                    const MetalEdgeGeometry &geometry,
                                    const std::vector<int> &exclude_attributes,
                                    std::vector<std::size_t> &segment_indices,
                                    bool root_only)
{
  if (exclude_attributes.empty())
  {
    return;
  }
  // Every collective first (root_only: the lists are the root's alone), then the holder's
  // step: a stop of the root's step is told on every rank.
  auto exclude_marker = mesh::BdrAttrToMarker(mesh, exclude_attributes, true);
  auto excluded_segments =
      mesh::GetBoundaryElementEdgeSegments(mesh, exclude_marker, false, root_only);
  mfem::Vector bbmin, bbmax;
  mesh::GetAxisAlignedBoundingBox(mesh, bbmin, bbmax);  // collective
  std::string stop;
  try
  {
    if (!root_only || Mpi::Root(mesh.GetComm()))
    {
      ExcludeIndicesOnExcludedBoundary(mesh, geometry, std::move(excluded_segments), bbmin,
                                       bbmax, segment_indices);
    }
  }
  catch (const std::exception &error)
  {
    if (!root_only)
    {
      throw;  // every rank holds the lists: a stop is raised on every rank
    }
    stop = error.what();
  }
  if (root_only)
  {
    StopEveryRankIfAny(mesh.GetComm(), "the edge exclusion attributes", stop);
  }
}

std::shared_ptr<const EdgeDistanceTree> BuildEdgeDistanceTree(
    const MetalEdgeGeometry &geometry, const std::vector<std::size_t> &segment_indices,
    std::vector<std::array<double, 3>> process_normals, bool physical_only)
{
  using VertexDistance = std::pair<double, std::size_t>;
  std::vector<double> vertex_distances(geometry.vertices.size(), mfem::infinity());
  std::priority_queue<VertexDistance, std::vector<VertexDistance>,
                      std::greater<VertexDistance>>
      queue;
  for (std::size_t vertex = 0; vertex < geometry.vertices.size(); vertex++)
  {
    const auto type = geometry.vertices[vertex].physical_type;
    if (type && *type != MetalEdgeVertexType::REGULAR)
    {
      vertex_distances[vertex] = 0.0;
      queue.emplace(0.0, vertex);
    }
  }
  while (!queue.empty())
  {
    const auto [distance, vertex] = queue.top();
    queue.pop();
    if (distance != vertex_distances[vertex])
    {
      continue;
    }
    for (const std::size_t segment_index : geometry.vertices[vertex].segments)
    {
      const auto &segment = geometry.segments[segment_index];
      if (segment.type != MetalEdgeSegmentType::PHYSICAL)
      {
        continue;
      }
      const std::size_t other =
          segment.vertices[0] == vertex ? segment.vertices[1] : segment.vertices[0];
      double length_squared = 0.0;
      for (int d = 0; d < 3; d++)
      {
        const double delta = geometry.vertices[other].coordinate[d] -
                             geometry.vertices[vertex].coordinate[d];
        length_squared += delta * delta;
      }
      MFEM_VERIFY(length_squared > 0.0,
                  "Automatic 3D edge topology contains a zero-length segment!");
      const double candidate = distance + std::sqrt(length_squared);
      if (candidate < vertex_distances[other])
      {
        vertex_distances[other] = candidate;
        queue.emplace(candidate, other);
      }
    }
  }

  std::vector<mesh::BoundaryEdgeSegment> segments;
  std::vector<EdgeDistanceTree::SegmentMetadata> metadata;
  segments.reserve(segment_indices.size());
  metadata.reserve(segment_indices.size());
  for (const std::size_t index : segment_indices)
  {
    MFEM_VERIFY(index < geometry.segments.size(),
                "Invalid automatically extracted metal edge segment index!");
    const auto &segment = geometry.segments[index];
    MFEM_VERIFY(!physical_only || segment.type == MetalEdgeSegmentType::PHYSICAL,
                "Automatic edge-distance trees cannot contain truncation segments!");
    segments.push_back({geometry.vertices[segment.vertices[0]].coordinate,
                        geometry.vertices[segment.vertices[1]].coordinate});
    EdgeDistanceTree::SegmentMetadata data;
    data.component = segment.physical_component;
    data.chain = segment.physical_chain;
    for (int endpoint = 0; endpoint < 2; endpoint++)
    {
      const auto type = geometry.vertices[segment.vertices[endpoint]].physical_type;
      MFEM_VERIFY(type || segment.type != MetalEdgeSegmentType::PHYSICAL,
                  "Physical metal edge segment has an unclassified endpoint!");
      data.vertex_types[endpoint] = type ? static_cast<int>(*type) : -1;
      data.vertex_distances[endpoint] = vertex_distances[segment.vertices[endpoint]];
    }
    metadata.push_back(data);
  }
  MFEM_VERIFY(!segments.empty(),
              "Cannot build an empty automatic metal edge-distance tree!");
  return std::make_shared<EdgeDistanceTree>(std::move(segments), std::move(process_normals),
                                            std::move(metadata));
}

std::vector<EdgeRefinementContext>
BuildEdgeRefinementContexts(const mfem::ParMesh &mesh,
                            const config::BoundaryData &boundaries)
{
  using TreeKey =
      std::tuple<bool, std::vector<int>, std::vector<int>, std::vector<std::size_t>,
                 std::vector<std::array<double, 6>>, std::vector<double>>;
  using ContextKey = std::tuple<TreeKey, double, int, double, double>;
  std::map<TreeKey, std::shared_ptr<const EdgeDistanceTree>> trees;
  std::map<ContextKey, EdgeRefinementContext> contexts;
  MetalEdgeGeometry metal_edges;
  bool have_metal_edges = false;
  for (const auto &[index, dielectric] : boundaries.postpro.dielectric)
  {
    if (!dielectric.edge_refinement)
    {
      continue;
    }
    const auto &refinement = *dielectric.edge_refinement;
    std::vector<std::size_t> segment_indices;
    if (dielectric.automatic_edges)
    {
      if (!have_metal_edges)
      {
        // The joint noise rule at the largest edge distance of the automatic-edge
        // interfaces.
        metal_edges =
            ExtractMetalEdgeGeometry(mesh, boundaries, JointNoiseExtractionFor(boundaries));
        have_metal_edges = true;
      }
      segment_indices =
          GetInterfaceMetalEdgeSegmentIndices(metal_edges, index, dielectric.type);
      ExcludeMetalEdgeSegmentIndices(mesh, metal_edges, dielectric.edge_exclude_attributes,
                                     segment_indices);
      ExcludeCoincidentMetalEdgeSegmentIndices(metal_edges,
                                               dielectric.edge_exclude_segments,
                                               dielectric.edge_exclude_segment_sagittas,
                                               dielectric.edge_exclude_segment_tolerance,
                                               mesh.SpaceDimension(), segment_indices);
    }
    const TreeKey tree_key{
        dielectric.automatic_edges,         dielectric.edge_attributes,
        dielectric.edge_exclude_attributes, segment_indices,
        dielectric.edge_exclude_segments,   dielectric.edge_exclude_segment_sagittas};
    auto tree = trees.find(tree_key);
    if (tree == trees.end())
    {
      auto distance_tree =
          dielectric.automatic_edges
              ? BuildEdgeDistanceTree(metal_edges, segment_indices)
              : BuildEdgeDistanceTree(mesh, dielectric.edge_attributes,
                                      dielectric.edge_exclude_attributes, std::nullopt,
                                      dielectric.edge_exclude_segments,
                                      dielectric.edge_exclude_segment_tolerance,
                                      dielectric.edge_exclude_segment_sagittas);
      tree = trees.try_emplace(tree_key, std::move(distance_tree)).first;
    }
    const ContextKey context_key{
        tree_key, refinement.radius, refinement.elements_per_radius,
        refinement.outer_radius_factor, refinement.core_indicator_weight};
    contexts.try_emplace(
        context_key,
        EdgeRefinementContext{tree->second, refinement.radius,
                              refinement.radius / refinement.elements_per_radius,
                              refinement.outer_radius_factor * refinement.radius,
                              refinement.core_indicator_weight});
  }

  std::vector<EdgeRefinementContext> result;
  result.reserve(contexts.size());
  for (auto &[key, context] : contexts)
  {
    (void)key;
    result.push_back(std::move(context));
  }
  return result;
}

mfem::Array<int>
MarkEdgeRefinementElements(const mfem::ParMesh &mesh,
                           const std::vector<EdgeRefinementContext> &contexts)
{
  mfem::Array<int> marked;
  marked.Reserve(mesh.GetNE());
  for (int element = 0; element < mesh.GetNE(); element++)
  {
    const auto bounds = GetElementBounds(mesh, element);
    for (const auto &context : contexts)
    {
      const double distance =
          std::sqrt(context.distance_tree->DistanceSquared(bounds.center));
      if (distance <= context.outer_radius + bounds.radius &&
          bounds.diameter > context.target_size * (1.0 + 1.0e-12))
      {
        marked.Append(element);
        break;
      }
    }
  }
  return marked;
}

int WeightEdgeCoreIndicators(const mfem::ParMesh &mesh,
                             const std::vector<EdgeRefinementContext> &contexts,
                             mfem::Vector &indicators)
{
  MFEM_VERIFY(indicators.Size() == mesh.GetNE(),
              "Edge-core indicator weighting requires one value per mesh element!");
  int weighted = 0;
  auto *values = indicators.HostReadWrite();
  for (int element = 0; element < mesh.GetNE(); element++)
  {
    const auto bounds = GetElementBounds(mesh, element);
    double weight = 1.0;
    for (const auto &context : contexts)
    {
      const double distance =
          std::sqrt(context.distance_tree->DistanceSquared(bounds.center));
      if (distance + bounds.radius < context.radius)
      {
        weight = std::min(weight, context.core_indicator_weight);
      }
    }
    if (weight < 1.0)
    {
      values[element] *= weight;
      weighted++;
    }
  }
  return weighted;
}

}  // namespace palace
