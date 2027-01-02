// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The metal perimeter's point weld (PerimeterPointWeld, ExtractMetalEdgeGeometry step (3)):
// with its cells hashed it gives every answer of the weld over an ordered map of the cells
// (kept here as the reference), in the same order: the index of every registration, the
// points with their representatives, and the answers after the renumbering.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <numeric>
#include <random>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "utils/metaledge.hpp"

namespace palace
{

namespace
{

using Point = PerimeterPointWeld::Point;
using Key = PerimeterPointWeld::Key;

// The weld over std::map, as the extraction made it before its cells were hashed. It also
// counts the registrations that had more than one registered point within tolerance among
// the 27 cells (those whose answer rests on the order of the search).
struct OrderedMapWeld
{
  Point origin;
  double tolerance;
  std::map<Key, std::vector<std::size_t>> cells;
  std::size_t ambiguous = 0;

  Key Cell(const Point &point) const
  {
    Key key;
    for (int d = 0; d < 3; d++)
    {
      key[d] = std::llround((point[d] - origin[d]) / tolerance);
    }
    return key;
  }
  std::size_t Canonical(std::vector<Point> &points, const Point &point)
  {
    const Key key = Cell(point);
    std::size_t found = points.size(), within = 0;
    for (long long int dx = -1; dx <= 1; dx++)
    {
      for (long long int dy = -1; dy <= 1; dy++)
      {
        for (long long int dz = -1; dz <= 1; dz++)
        {
          const auto cell = cells.find({key[0] + dx, key[1] + dy, key[2] + dz});
          if (cell == cells.end())
          {
            continue;
          }
          for (const std::size_t candidate : cell->second)
          {
            double distance_squared = 0.0;
            for (int d = 0; d < 3; d++)
            {
              const double delta = points[candidate][d] - point[d];
              distance_squared += delta * delta;
            }
            if (distance_squared <= tolerance * tolerance)
            {
              within++;
              if (found == points.size())
              {
                found = candidate;
              }
            }
          }
        }
      }
    }
    ambiguous += (within > 1);
    if (found < points.size())
    {
      if (point < points[found])
      {
        points[found] = point;
      }
      return found;
    }
    points.push_back(point);
    cells[key].push_back(points.size() - 1);
    return points.size() - 1;
  }
  void Renumber(const std::vector<std::size_t> &new_index)
  {
    for (auto &[cell, members] : cells)
    {
      (void)cell;
      for (auto &member : members)
      {
        member = new_index[member];
      }
      std::sort(members.begin(), members.end());
    }
  }
};

// Both welds over one stream; then both renumbered by the extraction's order (cell, then
// coordinates) and fed a second stream. Every index and every point equal.
std::size_t WeldBothAndCompare(const Point &origin, double tolerance,
                               const std::vector<Point> &stream,
                               const std::vector<Point> &second_stream)
{
  PerimeterPointWeld weld(origin, tolerance, stream.size() / 4);
  OrderedMapWeld reference{origin, tolerance, {}, 0};
  std::vector<Point> points, reference_points;
  std::size_t mismatches = 0;
  for (const auto &point : stream)
  {
    mismatches +=
        (weld.Canonical(points, point) != reference.Canonical(reference_points, point));
  }
  REQUIRE(mismatches == 0);
  REQUIRE(points == reference_points);
  std::vector<std::size_t> order(points.size()), new_index(points.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(),
            [&](std::size_t a, std::size_t b)
            {
              return std::make_pair(weld.Cell(points[a]), points[a]) <
                     std::make_pair(weld.Cell(points[b]), points[b]);
            });
  std::vector<Point> sorted(points.size());
  for (std::size_t i = 0; i < order.size(); i++)
  {
    new_index[order[i]] = i;
    sorted[i] = points[order[i]];
  }
  points = sorted;
  reference_points = sorted;
  weld.Renumber(new_index);
  reference.Renumber(new_index);
  for (const auto &point : second_stream)
  {
    mismatches +=
        (weld.Canonical(points, point) != reference.Canonical(reference_points, point));
  }
  REQUIRE(mismatches == 0);
  REQUIRE(points == reference_points);
  return reference.ambiguous;
}

}  // namespace

TEST_CASE("PerimeterPointWeldAnswersAsTheOrderedMapWeld", "[metaledge][Serial]")
{
  // tolerance 2^-30 and origin 0: (k + 1/2) tolerance is exact, so llround meets its ties.
  const double tolerance = 0x1p-30;
  std::mt19937_64 rng(20270101);
  std::uniform_real_distribution<double> cloud(-6.0 * tolerance, 6.0 * tolerance);
  std::vector<Point> stream, second;
  for (int i = 0; i < 200000; i++)  // a dense cloud: several points within tolerance
  {
    stream.push_back({cloud(rng), cloud(rng), cloud(rng)});
  }
  for (long long int k = -8; k <= 8; k++)  // points on the cells' boundaries (ties)
  {
    const double x = (static_cast<double>(k) + 0.5) * tolerance;
    stream.push_back({x, 0.0, -x});
    stream.push_back({x, x, x});
  }
  for (int i = 0; i < 5000; i++)  // exact duplicates
  {
    stream.push_back(stream[static_cast<std::size_t>(i) * 37]);
  }
  for (int i = 0; i < 100000; i++)
  {
    second.push_back({cloud(rng), cloud(rng), cloud(rng)});
    second.push_back(stream[static_cast<std::size_t>(i) * 2]);
  }
  const std::size_t ambiguous =
      WeldBothAndCompare({0.0, 0.0, 0.0}, tolerance, stream, second);
  // The order of the search is exercised: many answers had several candidates.
  CHECK(ambiguous > 10000);
}

TEST_CASE("PerimeterPointWeldHoldsAtChipScale", "[metaledge][Serial]")
{
  // A jittered plate of 700 x 700 points triangulated, every face registered twice (two
  // crack copies displaced below a quarter tolerance an axis): 5,863,212 registrations of
  // 1,954,404 faces, as the chip's 4.16 M gathered faces are welded.
  const int n = 700;
  const double h = 0.02 / n, tolerance = 1.0e-10 * 0.02;
  const Point origin{-1.0e-3, -2.0e-3, -1.0e-4};
  std::mt19937_64 rng(7);
  std::uniform_real_distribution<double> jitter(-0.2 * h, 0.2 * h),
      copy(-0.25 * tolerance, 0.25 * tolerance);
  std::vector<Point> grid(static_cast<std::size_t>(n) * n), stream, second;
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < n; j++)
    {
      grid[i * n + j] = {i * h + jitter(rng), j * h + jitter(rng), 1.0e-4};
    }
  }
  for (int i = 0; i + 1 < n; i++)
  {
    for (int j = 0; j + 1 < n; j++)
    {
      for (int c = 0; c < 2; c++)
      {
        for (int v : {i * n + j, (i + 1) * n + j, i * n + j + 1, (i + 1) * n + j,
                      (i + 1) * n + j + 1, i * n + j + 1})
        {
          Point p = grid[v];
          for (auto &x : p)
          {
            x += copy(rng);
          }
          stream.push_back(p);
        }
      }
    }
  }
  REQUIRE(stream.size() == 5863212);
  for (std::size_t i = 0; i < stream.size(); i += 29)
  {
    second.push_back(stream[i]);
  }
  WeldBothAndCompare(origin, tolerance, stream, second);
}

}  // namespace palace
