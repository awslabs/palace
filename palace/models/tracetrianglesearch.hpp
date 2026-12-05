// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_TRACE_TRIANGLE_SEARCH_HPP
#define PALACE_MODELS_TRACE_TRIANGLE_SEARCH_HPP

#include <array>
#include <cstddef>
#include <vector>

namespace palace
{

// One triangle of a prescribed potential surface trace: its three vertices and the
// potential at each.
struct TraceTriangle
{
  std::array<std::array<double, 3>, 3> points;
  std::array<double, 3> values;
};

// One triangle evaluated at a query point: the squared distance from the point to the
// computed closest point of the triangle, and the potential interpolated there.
struct TraceTriangleEvaluation
{
  double distance_sq;
  double value;
};

// The triangle a search chose for a query point: the lowest index among the triangles with
// the smallest computed distance; index -1 (distance_sq +inf) when no triangle gave a
// finite distance.
struct TraceTriangleChoice
{
  int index;
  double distance_sq;
  double value;
};

// THE evaluation routine of the trace search: Ericson's closest point on a triangle ("Real-
// Time Collision Detection", section 5.1.5), the closest point then clamped into the
// triangle's vertex box (the identity in exact arithmetic; it bounds the round-off, see
// tracetrianglesearch.cpp). Compiled once, out of line and with floating-point contraction
// off, so every caller gets the same bits. A triangle whose barycentric coordinates are not
// finite gives distance_sq +inf (it is never chosen).
TraceTriangleEvaluation EvaluateTraceTriangle(const TraceTriangle &triangle,
                                              const std::array<double, 3> &point);

// The reference search: every triangle evaluated in index order.
TraceTriangleChoice
NearestTraceTriangleBruteForce(const std::vector<TraceTriangle> &triangles,
                               const std::array<double, 3> &point);

// A uniform grid over the triangles' axis-aligned boxes, built once. A query evaluates only
// the triangles whose box can hold a point at the smallest distance, and returns the same
// choice as NearestTraceTriangleBruteForce, bit for bit. One query at a time (it keeps a
// visit stamp per triangle).
class TraceTriangleGrid
{
public:
  explicit TraceTriangleGrid(std::vector<TraceTriangle> triangles);

  TraceTriangleChoice Nearest(const std::array<double, 3> &point);

  const std::vector<TraceTriangle> &Triangles() const { return triangles; }
  std::array<int, 3> CellCounts() const { return counts; }
  std::size_t CellEntryCount() const { return cell_triangles.size(); }
  std::size_t MemoryBytes() const;
  // Triangles evaluated by the last query (the brute force evaluates all of them).
  std::size_t LastEvaluationCount() const { return last_evaluations; }

private:
  std::vector<TraceTriangle> triangles;
  std::vector<std::array<double, 6>> boxes;  // lower x, y, z, then upper x, y, z
  std::array<int, 3> counts = {1, 1, 1};
  // The lower edge of each cell along each axis (edges[d][0] is never read): cell j of axis
  // d holds the coordinates x with edges[d][j] <= x < edges[d][j + 1], the first cell all x
  // below edges[d][1] and the last cell all x from its lower edge up.
  std::array<std::vector<double>, 3> edges;
  std::array<double, 3> origin = {0.0, 0.0, 0.0};
  double inverse_cell_size = 0.0;
  std::vector<std::size_t> cell_offsets;  // CSR: cell c holds cell_triangles[o_c, o_c+1)
  std::vector<int> cell_triangles;        // increasing triangle index within a cell
  std::vector<unsigned int> stamps;
  unsigned int query = 0;
  std::size_t last_evaluations = 0;

  std::size_t CellIndex(int i0, int i1, int i2) const;
  int Cell(int d, double x) const;
  void Build(double cell_size);
};

}  // namespace palace

#endif  // PALACE_MODELS_TRACE_TRIANGLE_SEARCH_HPP
