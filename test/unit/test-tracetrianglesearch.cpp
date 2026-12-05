// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The prescribed potential trace search (models/tracetrianglesearch.hpp): the grid's choice
// against the brute force's through the one evaluation routine, every chosen triangle and
// every value equal bit for bit; the routine's arithmetic against an operation-by-operation
// reference (every product and sum rounded on its own: no contraction).

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/tracetrianglesearch.hpp"

using namespace palace;

namespace
{

using Point = std::array<double, 3>;

bool SameBits(double a, double b)
{
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

// A patch of n x n squares of side h in the plane of axes (a, b) through the origin, each
// square split into two triangles. Every triangle has its own vertex potentials, so the
// potential jumps across edges: a vertex is tied between up to 6 triangles, an edge point
// between 2, and the tied triangles give different values.
void AddPatch(std::vector<TraceTriangle> &triangles, int n, double h, const Point &origin,
              int a, int b)
{
  auto Corner = [&](int i, int j)
  {
    Point p = origin;
    p[a] += i * h;
    p[b] += j * h;
    return p;
  };
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < n; j++)
    {
      for (const auto &corners :
           {std::array<std::array<int, 2>, 3>{{{0, 0}, {1, 0}, {1, 1}}},
            std::array<std::array<int, 2>, 3>{{{0, 0}, {1, 1}, {0, 1}}}})
      {
        TraceTriangle triangle;
        for (int k = 0; k < 3; k++)
        {
          triangle.points[k] = Corner(i + corners[k][0], j + corners[k][1]);
          triangle.values[k] = 1.0e-3 * static_cast<double>(triangles.size()) + 0.1 * k;
        }
        triangles.push_back(triangle);
      }
    }
  }
}

TraceTriangle MakeTriangle(const Point &p0, const Point &p1, const Point &p2, double value)
{
  return {{p0, p1, p2}, {value, value + 0.5, value + 0.25}};
}

// The synthetic trace: two perpendicular patches meeting along an edge (a box corner), a
// third patch far away (the cells between the two groups are empty), then sliver and
// degenerate triangles on top of the first patch (last indices, so ties with them test the
// lowest-index rule).
std::vector<TraceTriangle> SyntheticTrace()
{
  std::vector<TraceTriangle> triangles;
  AddPatch(triangles, 6, 0.25, {0.0, 0.0, 0.0}, 0, 1);
  AddPatch(triangles, 6, 0.25, {0.0, 0.0, 0.0}, 0, 2);
  AddPatch(triangles, 3, 0.5, {10.0, 10.0, 10.0}, 1, 2);
  triangles.push_back(
      MakeTriangle({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.5, 1.0e-9, 0.0}, 7.0));
  triangles.push_back(
      MakeTriangle({0.25, 0.25, 0.0}, {1.25, 1.25, 1.0e-13}, {0.75, 0.75, 2.0e-13}, 8.0));
  triangles.push_back(MakeTriangle({0.0, 0.5, 0.0}, {0.5, 0.5, 0.0}, {1.0, 0.5, 0.0}, 9.0));
  triangles.push_back(
      MakeTriangle({0.75, 0.75, 0.0}, {0.75, 0.75, 0.0}, {0.75, 0.75, 0.0}, 10.0));
  triangles.push_back(
      MakeTriangle({0.5, 0.25, 0.0}, {0.5, 0.25, 0.0}, {1.0, 0.25, 0.0}, 11.0));
  return triangles;
}

}  // namespace

namespace
{

// The query points: every vertex; edge midpoints and third points; centroids and random
// interior points; points off the surface along the normal (near and far) and off a
// vertex; random points in and around the trace's box (the empty cells among them); far
// points.
std::vector<Point> Queries(const std::vector<TraceTriangle> &triangles, int random_count,
                           std::mt19937_64 &rng)
{
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<Point> queries;
  Point lower = {INFINITY, INFINITY, INFINITY}, upper = {-INFINITY, -INFINITY, -INFINITY};
  for (const auto &triangle : triangles)
  {
    const auto &p = triangle.points;
    Point centroid, interior, normal;
    const double s = unit(rng), t = unit(rng) * (1.0 - s);
    for (int k = 0; k < 3; k++)
    {
      queries.push_back(p[k]);
      for (double fraction : {0.5, 1.0 / 3.0})
      {
        Point q;
        for (int d = 0; d < 3; d++)
        {
          q[d] = p[k][d] + fraction * (p[(k + 1) % 3][d] - p[k][d]);
        }
        queries.push_back(q);
      }
      centroid[k] = (p[0][k] + p[1][k] + p[2][k]) / 3.0;
      interior[k] = p[0][k] + s * (p[1][k] - p[0][k]) + t * (p[2][k] - p[0][k]);
      const int k1 = (k + 1) % 3, k2 = (k + 2) % 3;
      normal[k] = (p[1][k1] - p[0][k1]) * (p[2][k2] - p[0][k2]) -
                  (p[1][k2] - p[0][k2]) * (p[2][k1] - p[0][k1]);
      for (const auto &vertex : p)
      {
        lower[k] = std::min(lower[k], vertex[k]);
        upper[k] = std::max(upper[k], vertex[k]);
      }
    }
    queries.push_back(centroid);
    queries.push_back(interior);
    const double norm =
        std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);
    for (double offset : {1.0e-8, -1.0e-8, 0.3, -0.3})
    {
      Point q;
      for (int d = 0; d < 3; d++)
      {
        q[d] =
            centroid[d] + offset * (norm > 0.0 ? normal[d] / norm : (d == 2 ? 1.0 : 0.0));
      }
      queries.push_back(q);
    }
    queries.push_back({p[0][0], p[0][1], p[0][2] + 0.7});
    queries.push_back({p[1][0] - 0.7, p[1][1], p[1][2]});
  }
  for (int i = 0; i < random_count; i++)
  {
    Point q;
    for (int d = 0; d < 3; d++)
    {
      q[d] = lower[d] - 1.0 + unit(rng) * (upper[d] - lower[d] + 2.0);
    }
    queries.push_back(q);
  }
  queries.push_back({1.0e3, 0.0, 0.0});
  queries.push_back({-1.0e3, -1.0e3, -1.0e3});
  queries.push_back({0.0, 1.0e6, 0.0});
  return queries;
}

struct Comparison
{
  std::size_t queries = 0, equal = 0, evaluations = 0;
  std::size_t ties = 0, ties_valued = 0, lowest_tied = 0;  // with census only
};

// Every query through the grid and through the brute force; with census, every triangle at
// the minimum counted (a tie: two or more; valued: they give different potentials).
Comparison Compare(TraceTriangleGrid &grid, const std::vector<Point> &queries, bool census)
{
  Comparison c;
  const auto &triangles = grid.Triangles();
  for (const auto &q : queries)
  {
    const auto from_grid = grid.Nearest(q);
    c.evaluations += grid.LastEvaluationCount();
    const auto reference = NearestTraceTriangleBruteForce(triangles, q);
    c.queries++;
    c.equal += from_grid.index == reference.index &&
               SameBits(from_grid.distance_sq, reference.distance_sq) &&
               SameBits(from_grid.value, reference.value);
    if (!census)
    {
      continue;
    }
    int tied = 0, lowest = -1;
    bool valued = false;
    for (std::size_t t = 0; t < triangles.size(); t++)
    {
      const auto evaluation = EvaluateTraceTriangle(triangles[t], q);
      if (evaluation.distance_sq == reference.distance_sq)
      {
        lowest = tied++ == 0 ? static_cast<int>(t) : lowest;
        valued = valued || !SameBits(evaluation.value, reference.value);
      }
    }
    c.lowest_tied += lowest == reference.index;
    c.ties += tied >= 2;
    c.ties_valued += tied >= 2 && valued;
  }
  return c;
}

}  // namespace

TEST_CASE("TraceTriangleGrid chooses the brute force's triangle on planted ties",
          "[TraceTriangleSearch][Serial]")
{
  std::mt19937_64 rng(20261204);
  const auto triangles = SyntheticTrace();
  TraceTriangleGrid grid(triangles);
  const auto counts = grid.CellCounts();
  const std::size_t cells = static_cast<std::size_t>(counts[0]) * counts[1] * counts[2];
  // More cells than entries: some cells are empty (the gap between the two groups).
  CHECK(cells > grid.CellEntryCount());
  const auto queries = Queries(triangles, 4000, rng);
  const auto c = Compare(grid, queries, true);
  INFO("queries " << c.queries << ", ties " << c.ties << " (valued " << c.ties_valued
                  << "), evaluations " << c.evaluations << ", cells " << cells);
  CHECK(c.equal == c.queries);
  CHECK(c.lowest_tied == c.queries);
  CHECK(c.ties > 1000);
  CHECK(c.ties_valued > 1000);
  // The grid evaluates a small part of the trace (the brute force: all of it a query).
  CHECK(c.evaluations < c.queries * triangles.size() / 8);
}

TEST_CASE("TraceTriangleGrid far from the origin", "[TraceTriangleSearch][Serial]")
{
  // Triangles far from the origin relative to their size: the closest point's coordinates
  // carry round-off of the size of the offset's ulp, and the vertex-box clamp keeps the
  // point inside the box that the search's bound measures, so that the grid finds the brute
  // force's (lowest-index tied) triangle. The synthetic trace at dyadic scales and offsets
  // (exact ties), and a fan of 40 triangles with duplicates of other values, rotated, at
  // scales down to the offset's ulp.
  using Rotation = std::array<Point, 3>;
  auto Map = [](std::vector<TraceTriangle> triangles, double scale, const Point &offset,
                const Rotation &rotation)
  {
    for (auto &triangle : triangles)
    {
      for (auto &p : triangle.points)
      {
        const Point x = p;
        for (int i = 0; i < 3; i++)
        {
          p[i] = offset[i] + scale * (rotation[i][0] * x[0] + rotation[i][1] * x[1] +
                                      rotation[i][2] * x[2]);
        }
      }
    }
    return triangles;
  };
  const Rotation identity = {{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
  // The rotation by 0.3 about z, then by 1.1 about x.
  const double c1 = std::cos(0.3), s1 = std::sin(0.3), c2 = std::cos(1.1),
               s2 = std::sin(1.1);
  const Rotation rotation = {
      {{c1, -s1, 0.0}, {c2 * s1, c2 * c1, -s2}, {s2 * s1, s2 * c1, c2}}};
  std::vector<TraceTriangle> fan;
  const int n = 40;
  for (int i = 0; i < n; i++)
  {
    const double a0 = 2.0 * M_PI * i / n, a1 = 2.0 * M_PI * (i + 1) / n;
    fan.push_back(MakeTriangle(
        {0.0, 0.0, 0.0}, {std::cos(a0), std::sin(a0), 0.2 * std::sin(3.0 * a0)},
        {std::cos(a1), std::sin(a1), 0.2 * std::sin(3.0 * a1)}, static_cast<double>(i)));
    if (i % 3 == 0)
    {
      auto duplicate = fan.back();
      duplicate.values = {-1.0 * i, 0.5, -0.25};
      fan.push_back(duplicate);
    }
  }
  std::vector<std::vector<TraceTriangle>> traces;
  for (const double scale : {std::ldexp(1.0, -20), std::ldexp(1.0, -8), 1.0})
  {
    traces.push_back(Map(SyntheticTrace(), scale,
                         {0.0, -63.0 * std::ldexp(1.0, 30), 29.0 * std::ldexp(1.0, 16)},
                         identity));
    traces.push_back(
        Map(SyntheticTrace(), scale, {1.0e7, -6.7645734912e10, 1.9e6}, identity));
  }
  for (const double scale : {1.0e-7, 1.0e-6, 1.0e-4, 1.0e-2, 1.0})
  {
    traces.push_back(Map(fan, scale, {3.335e5, -0.0194, -3.4737e8}, rotation));
  }
  std::mt19937_64 rng(20261205);
  std::size_t queries = 0, equal = 0, lowest_tied = 0, ties = 0;
  for (const auto &trace : traces)
  {
    TraceTriangleGrid grid(trace);
    const auto c = Compare(grid, Queries(trace, 1000, rng), true);
    queries += c.queries;
    equal += c.equal;
    lowest_tied += c.lowest_tied;
    ties += c.ties;
  }
  INFO("traces " << traces.size() << ", queries " << queries << ", ties " << ties);
  CHECK(ties > 0);
  CHECK(equal == queries);
  CHECK(lowest_tied == queries);
}

TEST_CASE("TraceTriangleGrid of one triangle", "[TraceTriangleSearch][Serial]")
{
  std::mt19937_64 rng(7);
  for (const auto &triangle :
       {MakeTriangle({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 1.0),
        MakeTriangle({-3.0, 2.0, 5.0}, {4.0, 2.5, -1.0}, {0.5, -6.0, 2.0}, -2.0),
        MakeTriangle({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.5, 1.0e-12, 0.0}, 3.0)})
  {
    TraceTriangleGrid grid({triangle});
    const auto c = Compare(grid, Queries({triangle}, 500, rng), false);
    CHECK(c.equal == c.queries);
    const auto choice = grid.Nearest({0.25, 0.25, 0.25});
    CHECK(choice.index == 0);
  }
}

TEST_CASE("TraceTriangleGrid of an empty trace chooses nothing",
          "[TraceTriangleSearch][Serial]")
{
  TraceTriangleGrid grid({});
  const auto choice = grid.Nearest({0.0, 0.0, 0.0});
  CHECK(choice.index == -1);
  CHECK(std::isinf(choice.distance_sq));
}

namespace
{

// Every operation rounded on its own: a volatile store cannot be fused with a neighbour.
double Rounded(double x)
{
  volatile double y = x;
  return y;
}
double Mul(double a, double b)
{
  return Rounded(a * b);
}
double Add(double a, double b)
{
  return Rounded(a + b);
}
double Sub(double a, double b)
{
  return Rounded(a - b);
}
double DotRounded(const Point &a, const Point &b)
{
  return Add(Add(Mul(a[0], b[0]), Mul(a[1], b[1])), Mul(a[2], b[2]));
}
Point SubRounded(const Point &a, const Point &b)
{
  return {Sub(a[0], b[0]), Sub(a[1], b[1]), Sub(a[2], b[2])};
}

// EvaluateTraceTriangle's arithmetic, operation by operation.
TraceTriangleEvaluation ReferenceEvaluation(const TraceTriangle &triangle,
                                            const Point &point)
{
  const auto &p = triangle.points;
  const auto ab = SubRounded(p[1], p[0]), ac = SubRounded(p[2], p[0]);
  const auto ap = SubRounded(point, p[0]), bp = SubRounded(point, p[1]);
  const auto cp = SubRounded(point, p[2]);
  const double d1 = DotRounded(ab, ap), d2 = DotRounded(ac, ap);
  const double d3 = DotRounded(ab, bp), d4 = DotRounded(ac, bp);
  const double d5 = DotRounded(ab, cp), d6 = DotRounded(ac, cp);
  const double vc = Sub(Mul(d1, d4), Mul(d3, d2));
  const double vb = Sub(Mul(d5, d2), Mul(d1, d6));
  const double va = Sub(Mul(d3, d6), Mul(d5, d4));
  double u = 0.0, v = 0.0, w = 0.0;
  if (d1 <= 0.0 && d2 <= 0.0)
  {
    u = 1.0;
  }
  else if (d3 >= 0.0 && d4 <= d3)
  {
    v = 1.0;
  }
  else if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)
  {
    v = Rounded(d1 / Sub(d1, d3));
    u = Sub(1.0, v);
  }
  else if (d6 >= 0.0 && d5 <= d6)
  {
    w = 1.0;
  }
  else if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)
  {
    w = Rounded(d2 / Sub(d2, d6));
    u = Sub(1.0, w);
  }
  else if (va <= 0.0 && Sub(d4, d3) >= 0.0 && Sub(d5, d6) >= 0.0)
  {
    w = Rounded(Sub(d4, d3) / Add(Sub(d4, d3), Sub(d5, d6)));
    v = Sub(1.0, w);
  }
  else
  {
    const double denominator = Rounded(1.0 / Add(Add(va, vb), vc));
    v = Mul(vb, denominator);
    w = Mul(vc, denominator);
    u = Sub(Sub(1.0, v), w);
  }
  if (!std::isfinite(u) || !std::isfinite(v) || !std::isfinite(w))
  {
    return {INFINITY, 0.0};
  }
  Point closest;
  for (int d = 0; d < 3; d++)
  {
    const double lower = std::min(std::min(p[0][d], p[1][d]), p[2][d]);
    const double upper = std::max(std::max(p[0][d], p[1][d]), p[2][d]);
    closest[d] = Add(Add(Mul(u, p[0][d]), Mul(v, p[1][d])), Mul(w, p[2][d]));
    closest[d] = std::min(std::max(closest[d], lower), upper);
  }
  const auto delta = SubRounded(point, closest);
  const auto &values = triangle.values;
  const double value = Add(Add(Mul(u, values[0]), Mul(v, values[1])), Mul(w, values[2]));
  return {DotRounded(delta, delta), value};
}

}  // namespace

TEST_CASE("EvaluateTraceTriangle rounds every operation", "[TraceTriangleSearch][Serial]")
{
  // Random triangles of several scales and shapes (slivers among them), random points all
  // around them (every closest-point region): the routine against its arithmetic written
  // operation by operation. A fused multiply-add anywhere in the routine changes the last
  // bits of a large share of these.
  std::mt19937_64 rng(42);
  std::uniform_real_distribution<double> unit(-1.0, 1.0);
  std::size_t count = 0, equal = 0;
  for (int i = 0; i < 2000; i++)
  {
    const double scale = std::pow(10.0, std::floor(6.0 * unit(rng)));
    TraceTriangle triangle;
    for (int k = 0; k < 3; k++)
    {
      for (int d = 0; d < 3; d++)
      {
        triangle.points[k][d] = 3.0 * scale + scale * unit(rng);
      }
      triangle.values[k] = unit(rng);
    }
    if (i % 4 == 0)
    {
      for (int d = 0; d < 3; d++)
      {
        triangle.points[2][d] = 0.5 * (triangle.points[0][d] + triangle.points[1][d]) +
                                1.0e-9 * scale * unit(rng);
      }
    }
    for (int j = 0; j < 10; j++)
    {
      Point q;
      for (int d = 0; d < 3; d++)
      {
        q[d] = 3.0 * scale + 2.0 * scale * unit(rng);
      }
      const auto routine = EvaluateTraceTriangle(triangle, q);
      const auto reference = ReferenceEvaluation(triangle, q);
      count++;
      equal += SameBits(routine.distance_sq, reference.distance_sq) &&
               SameBits(routine.value, reference.value);
    }
  }
  CHECK(equal == count);
}

namespace
{

// A trace file's triangles in the coefficient's order (by triangle index), its rows
// x, y, z, V, triangle; comment, header and empty lines skipped.
std::vector<TraceTriangle> ReadTraceTriangles(const std::string &path)
{
  std::ifstream input(path);
  std::map<long long, std::vector<std::array<double, 4>>> rows;
  std::string line;
  while (std::getline(input, line))
  {
    std::replace(line.begin(), line.end(), ',', ' ');
    std::istringstream row(line);
    double x, y, z, value, index;
    if (row >> x >> y >> z >> value >> index)
    {
      rows[std::llround(index)].push_back({x, y, z, value});
    }
  }
  std::vector<TraceTriangle> triangles;
  for (const auto &[index, samples] : rows)
  {
    REQUIRE(samples.size() == 3);
    TraceTriangle triangle;
    for (int k = 0; k < 3; k++)
    {
      triangle.points[k] = {samples[k][0], samples[k][1], samples[k][2]};
      triangle.values[k] = samples[k][3];
    }
    triangles.push_back(triangle);
  }
  return triangles;
}

}  // namespace

TEST_CASE("TraceTriangleGrid on the trace files of PALACE_TRACE_SEARCH_FILES",
          "[TraceTriangleSearch][Serial]")
{
  // Real traces are data, not part of the tree: the case runs on the files named by the
  // environment (colon-separated paths of x, y, z, V, triangle CSV files) and is skipped
  // without it. Every vertex, edge and interior point of every triangle, points off the
  // surface and random points: the grid against the brute force, with the tie census.
  const char *files = std::getenv("PALACE_TRACE_SEARCH_FILES");
  if (!files || !*files)
  {
    SKIP("PALACE_TRACE_SEARCH_FILES is not set");
  }
  std::istringstream list(files);
  std::string path;
  while (std::getline(list, path, ':'))
  {
    const auto triangles = ReadTraceTriangles(path);
    REQUIRE(!triangles.empty());
    const auto start = std::chrono::steady_clock::now();
    TraceTriangleGrid grid(triangles);
    const double build_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::mt19937_64 rng(1);
    const auto c = Compare(grid, Queries(triangles, 2000, rng), true);
    const auto counts = grid.CellCounts();
    std::cout << "TraceTriangleGrid " << path << ": triangles " << triangles.size()
              << ", cells " << counts[0] << " x " << counts[1] << " x " << counts[2]
              << ", entries " << grid.CellEntryCount() << ", memory " << grid.MemoryBytes()
              << " B, build " << build_seconds << " s; queries " << c.queries
              << ", equal to the brute force " << c.equal << ", tied " << c.ties
              << " (valued " << c.ties_valued << "), evaluations a query "
              << static_cast<double>(c.evaluations) / static_cast<double>(c.queries)
              << std::endl;
    CHECK(c.equal == c.queries);
    CHECK(c.lowest_tied == c.queries);
  }
}
