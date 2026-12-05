// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// This file is compiled with -ffp-contract=off (palace/CMakeLists.txt): every operation of
// the evaluation routine and of the search's bounds is rounded once, as the bound below
// assumes, and the grid and the brute force share one compiled copy of the routine.

#include "tracetrianglesearch.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace palace
{

namespace
{

double Dot(const std::array<double, 3> &a, const std::array<double, 3> &b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

std::array<double, 3> Subtract(const std::array<double, 3> &a,
                               const std::array<double, 3> &b)
{
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

// The choice: the smaller computed distance; among equal distances the lower index. A NaN
// or +inf distance never wins.
bool IsBetter(double distance_sq, int index, const TraceTriangleChoice &best)
{
  return distance_sq < best.distance_sq ||
         (distance_sq == best.distance_sq && index < best.index);
}

// WHY NO TRIANGLE THAT CAN REACH THE MINIMUM IS SKIPPED (u = 2^-53, the unit round-off).
// For a triangle, let D be the exact squared distance from the query point p to the closest
// point c computed by EvaluateTraceTriangle, and B the exact squared distance from p to the
// triangle's vertex box. The routine clamps c into that box, so B <= D (box distance <=
// true distance). Its distance is ((dx^2 + dy^2) + dz^2), each difference, product and sum
// rounded once: d >= (1 - u)^5 D. A lower bound L that the search computes, for B (the box
// test) or for the squared distance to every cell not yet visited (the stop of the ring
// walk), takes at most five roundings, each up by at most a factor (1 + u), from exact
// differences of stored coordinates: L <= (1 + u)^5 B. The search skips when
// fl(L k) > best with k = 1 - 2^-48 = 1 - 32 u, and fl(L k) <= L k (1 + u). Then
//   d >= (1 - u)^5 B >= (1 - u)^5 L / (1 + u)^5 > best (1 - u)^5 / ((1 + u)^6 k),
// and (1 - u)^5 / ((1 + u)^6 k) > (1 - 11 u) / (1 - 32 u) > 1: a skipped triangle's
// computed distance is STRICTLY larger than the best found so far (which only decreases),
// so it can neither win nor tie (true distance <= best + margin for every triangle that
// can). THE MARGIN is 2^-48 = 3.6e-15 relative on the squared distance; the two sides'
// roundings take at most 11 u = 1.2e-15. L >= 2^-900 is also required: below 2^-1022 a
// product rounds by an absolute 2^-1075 at most, less than 2^-170 of L, far inside the
// slack.
bool CannotReach(double lower_sq, double best_sq)
{
  constexpr double k = 1.0 - 0x1p-48;
  constexpr double normal_floor = 0x1p-900;
  return lower_sq >= normal_floor && lower_sq * k > best_sq;
}

// The squared distance from the point to a box (lower x, y, z, upper x, y, z), rounded up
// as the bound above counts: one difference, one product a component, two sums.
double BoxDistanceSq(const std::array<double, 6> &box, const std::array<double, 3> &point)
{
  std::array<double, 3> gap = {0.0, 0.0, 0.0};
  for (int d = 0; d < 3; d++)
  {
    if (point[d] < box[d])
    {
      gap[d] = box[d] - point[d];
    }
    else if (point[d] > box[3 + d])
    {
      gap[d] = point[d] - box[3 + d];
    }
  }
  return Dot(gap, gap);
}

std::array<double, 6> VertexBox(const TraceTriangle &triangle)
{
  std::array<double, 6> box;
  for (int d = 0; d < 3; d++)
  {
    const auto &p = triangle.points;
    box[d] = std::min(std::min(p[0][d], p[1][d]), p[2][d]);
    box[3 + d] = std::max(std::max(p[0][d], p[1][d]), p[2][d]);
  }
  return box;
}

}  // namespace

[[gnu::noinline]] TraceTriangleEvaluation
EvaluateTraceTriangle(const TraceTriangle &triangle, const std::array<double, 3> &point)
{
  // Closest-point regions and barycentric coordinates from
  // "Real-Time Collision Detection", Christer Ericson, section 5.1.5.
  const auto &points = triangle.points;
  const auto ab = Subtract(points[1], points[0]);
  const auto ac = Subtract(points[2], points[0]);
  const auto ap = Subtract(point, points[0]);
  const double d1 = Dot(ab, ap);
  const double d2 = Dot(ac, ap);
  double u, v, w;
  if (d1 <= 0.0 && d2 <= 0.0)
  {
    u = 1.0;
    v = w = 0.0;
  }
  else
  {
    const auto bp = Subtract(point, points[1]);
    const double d3 = Dot(ab, bp);
    const double d4 = Dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3)
    {
      v = 1.0;
      u = w = 0.0;
    }
    else
    {
      const double vc = d1 * d4 - d3 * d2;
      if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)
      {
        v = d1 / (d1 - d3);
        u = 1.0 - v;
        w = 0.0;
      }
      else
      {
        const auto cp = Subtract(point, points[2]);
        const double d5 = Dot(ab, cp);
        const double d6 = Dot(ac, cp);
        if (d6 >= 0.0 && d5 <= d6)
        {
          w = 1.0;
          u = v = 0.0;
        }
        else
        {
          const double vb = d5 * d2 - d1 * d6;
          if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)
          {
            w = d2 / (d2 - d6);
            u = 1.0 - w;
            v = 0.0;
          }
          else
          {
            const double va = d3 * d6 - d5 * d4;
            if (va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0)
            {
              w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
              u = 0.0;
              v = 1.0 - w;
            }
            else
            {
              const double denominator = 1.0 / (va + vb + vc);
              v = vb * denominator;
              w = vc * denominator;
              u = 1.0 - v - w;
            }
          }
        }
      }
    }
  }
  if (!std::isfinite(u) || !std::isfinite(v) || !std::isfinite(w))
  {
    return {std::numeric_limits<double>::infinity(), 0.0};
  }

  // The closest point, clamped into the vertex box: the identity in exact arithmetic (the
  // point lies on the triangle); in floating point it keeps the point inside the box that
  // the search's bound (above) measures.
  const auto box = VertexBox(triangle);
  std::array<double, 3> closest;
  for (int d = 0; d < 3; d++)
  {
    closest[d] = u * points[0][d] + v * points[1][d] + w * points[2][d];
    closest[d] = std::min(std::max(closest[d], box[d]), box[3 + d]);
  }
  const auto delta = Subtract(point, closest);
  const double value =
      u * triangle.values[0] + v * triangle.values[1] + w * triangle.values[2];
  return {Dot(delta, delta), value};
}

TraceTriangleChoice
NearestTraceTriangleBruteForce(const std::vector<TraceTriangle> &triangles,
                               const std::array<double, 3> &point)
{
  TraceTriangleChoice best{-1, std::numeric_limits<double>::infinity(), 0.0};
  for (std::size_t t = 0; t < triangles.size(); t++)
  {
    const auto evaluation = EvaluateTraceTriangle(triangles[t], point);
    if (IsBetter(evaluation.distance_sq, static_cast<int>(t), best))
    {
      best = {static_cast<int>(t), evaluation.distance_sq, evaluation.value};
    }
  }
  return best;
}

TraceTriangleGrid::TraceTriangleGrid(std::vector<TraceTriangle> triangles_)
  : triangles(std::move(triangles_))
{
  boxes.reserve(triangles.size());
  double size_sum = 0.0;
  for (const auto &triangle : triangles)
  {
    const auto &box = boxes.emplace_back(VertexBox(triangle));
    size_sum += std::max({box[3] - box[0], box[4] - box[1], box[5] - box[2]});
  }
  stamps.assign(triangles.size(), 0);
  cell_offsets.assign(2, 0);
  if (!triangles.empty())
  {
    // The first cell size tried: the mean triangle extent (a few triangles a cell).
    Build(size_sum / static_cast<double>(triangles.size()));
  }
}

std::size_t TraceTriangleGrid::CellIndex(int i0, int i1, int i2) const
{
  return (static_cast<std::size_t>(i0) * counts[1] + i1) * counts[2] + i2;
}

int TraceTriangleGrid::Cell(int d, double x) const
{
  const int n = counts[d];
  const double guess = std::floor((x - origin[d]) * inverse_cell_size);
  int j = guess > 0.0 ? (guess < n - 1 ? static_cast<int>(guess) : n - 1) : 0;
  // The guess may be one off by rounding: the stored edges decide, so that the cell of a
  // coordinate is exact and does not decrease with it.
  while (j > 0 && x < edges[d][j])
  {
    j--;
  }
  while (j < n - 1 && x >= edges[d][j + 1])
  {
    j++;
  }
  return j;
}

void TraceTriangleGrid::Build(double cell_size)
{
  const double n = static_cast<double>(triangles.size());
  std::array<double, 3> upper;
  for (int d = 0; d < 3; d++)
  {
    origin[d] = std::numeric_limits<double>::infinity();
    upper[d] = -std::numeric_limits<double>::infinity();
    for (const auto &box : boxes)
    {
      origin[d] = std::min(origin[d], box[d]);
      upper[d] = std::max(upper[d], box[3 + d]);
    }
  }
  double h = (cell_size > 0.0 && std::isfinite(cell_size)) ? cell_size : 1.0;
  std::vector<std::array<int, 6>> ranges(triangles.size());
  while (true)
  {
    // At most 2 n + 8 cells and 16 n + 64 entries: coarser cells until both hold (a single
    // cell always does).
    double cells = 1.0;
    for (int d = 0; d < 3; d++)
    {
      cells *= std::max(1.0, std::ceil((upper[d] - origin[d]) / h));
    }
    if (cells > 2.0 * n + 8.0)
    {
      h *= 1.25;
      continue;
    }
    inverse_cell_size = 1.0 / h;
    for (int d = 0; d < 3; d++)
    {
      counts[d] = static_cast<int>(std::max(1.0, std::ceil((upper[d] - origin[d]) / h)));
      edges[d].resize(counts[d]);
      for (int j = 0; j < counts[d]; j++)
      {
        edges[d][j] = origin[d] + j * h;
      }
    }
    // A box meets exactly the cells from the cell of its lower corner to the cell of its
    // upper corner, axis by axis (the cells partition each axis, in order).
    std::size_t entries = 0;
    for (std::size_t t = 0; t < triangles.size(); t++)
    {
      for (int d = 0; d < 3; d++)
      {
        ranges[t][d] = Cell(d, boxes[t][d]);
        ranges[t][3 + d] = Cell(d, boxes[t][3 + d]);
      }
      entries += static_cast<std::size_t>(ranges[t][3] - ranges[t][0] + 1) *
                 static_cast<std::size_t>(ranges[t][4] - ranges[t][1] + 1) *
                 static_cast<std::size_t>(ranges[t][5] - ranges[t][2] + 1);
    }
    if (static_cast<double>(entries) > 16.0 * n + 64.0)
    {
      h *= 2.0;
      continue;
    }
    const std::size_t total = CellIndex(counts[0] - 1, counts[1] - 1, counts[2] - 1) + 1;
    cell_offsets.assign(total + 1, 0);
    for (const auto &range : ranges)
    {
      for (int i0 = range[0]; i0 <= range[3]; i0++)
      {
        for (int i1 = range[1]; i1 <= range[4]; i1++)
        {
          for (int i2 = range[2]; i2 <= range[5]; i2++)
          {
            cell_offsets[CellIndex(i0, i1, i2) + 1]++;
          }
        }
      }
    }
    for (std::size_t c = 0; c < total; c++)
    {
      cell_offsets[c + 1] += cell_offsets[c];
    }
    cell_triangles.assign(entries, 0);
    std::vector<std::size_t> next(cell_offsets.begin(), cell_offsets.end() - 1);
    for (std::size_t t = 0; t < triangles.size(); t++)
    {
      const auto &range = ranges[t];
      for (int i0 = range[0]; i0 <= range[3]; i0++)
      {
        for (int i1 = range[1]; i1 <= range[4]; i1++)
        {
          for (int i2 = range[2]; i2 <= range[5]; i2++)
          {
            cell_triangles[next[CellIndex(i0, i1, i2)]++] = static_cast<int>(t);
          }
        }
      }
    }
    return;
  }
}

TraceTriangleChoice TraceTriangleGrid::Nearest(const std::array<double, 3> &point)
{
  TraceTriangleChoice best{-1, std::numeric_limits<double>::infinity(), 0.0};
  last_evaluations = 0;
  if (triangles.empty())
  {
    return best;
  }
  if (++query == 0)
  {
    std::fill(stamps.begin(), stamps.end(), 0u);
    query = 1;
  }
  auto Visit = [&](int i0, int i1, int i2)
  {
    const std::size_t c = CellIndex(i0, i1, i2);
    for (std::size_t e = cell_offsets[c]; e < cell_offsets[c + 1]; e++)
    {
      const int t = cell_triangles[e];
      if (stamps[t] == query)
      {
        continue;
      }
      stamps[t] = query;
      if (CannotReach(BoxDistanceSq(boxes[t], point), best.distance_sq))
      {
        continue;
      }
      last_evaluations++;
      const auto evaluation = EvaluateTraceTriangle(triangles[t], point);
      if (IsBetter(evaluation.distance_sq, t, best))
      {
        best = {t, evaluation.distance_sq, evaluation.value};
      }
    }
  };
  const std::array<int, 3> k = {Cell(0, point[0]), Cell(1, point[1]), Cell(2, point[2])};
  for (int r = 0;; r++)
  {
    // The shell of cells at index distance r from the point's cell (maximum norm).
    std::array<int, 3> lo, hi;
    for (int d = 0; d < 3; d++)
    {
      lo[d] = std::max(0, k[d] - r);
      hi[d] = std::min(counts[d] - 1, k[d] + r);
    }
    for (int i0 = lo[0]; i0 <= hi[0]; i0++)
    {
      for (int i1 = lo[1]; i1 <= hi[1]; i1++)
      {
        if (i0 == k[0] - r || i0 == k[0] + r || i1 == k[1] - r || i1 == k[1] + r)
        {
          for (int i2 = lo[2]; i2 <= hi[2]; i2++)
          {
            Visit(i0, i1, i2);
          }
          continue;
        }
        if (k[2] - r >= 0)
        {
          Visit(i0, i1, k[2] - r);
        }
        if (k[2] + r < counts[2])
        {
          Visit(i0, i1, k[2] + r);
        }
      }
    }
    // A triangle not yet visited is held only by cells outside the block [k - r, k + r]:
    // its box lies beyond one of the block's open faces (a face at the grid's end has
    // nothing beyond it). The gap to the nearest open face bounds its distance from below
    // (the bound above, three roundings).
    double gap = std::numeric_limits<double>::infinity();
    bool open = false;
    for (int d = 0; d < 3; d++)
    {
      if (k[d] - r > 0)
      {
        open = true;
        gap = std::min(gap, point[d] - edges[d][k[d] - r]);
      }
      if (k[d] + r < counts[d] - 1)
      {
        open = true;
        gap = std::min(gap, edges[d][k[d] + r + 1] - point[d]);
      }
    }
    if (!open || CannotReach(gap * gap, best.distance_sq))
    {
      return best;
    }
  }
}

std::size_t TraceTriangleGrid::MemoryBytes() const
{
  std::size_t bytes =
      triangles.capacity() * sizeof(TraceTriangle) + boxes.capacity() * sizeof(boxes[0]) +
      cell_offsets.capacity() * sizeof(std::size_t) +
      cell_triangles.capacity() * sizeof(int) + stamps.capacity() * sizeof(unsigned int);
  for (const auto &axis : edges)
  {
    bytes += axis.capacity() * sizeof(double);
  }
  return bytes;
}

}  // namespace palace
