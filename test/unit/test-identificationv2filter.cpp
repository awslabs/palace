// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P1: the exact filter (SPEC S1.8; decisions 2431, 2436, 2437),
// against the record nodefilter_r19e.kept (sha256 eb1679ad) on the same binary64 arrays.

#include <algorithm>
#include <bit>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2geometry.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
namespace fs = std::filesystem;

namespace
{

// A suite polyline (rows x, y) as the filter's rows x, y, z with z = +0.0 (exact: every sum
// gains +0.0 and the lexicographic order an equal last component).
std::vector<double> Pad3(const std::vector<double> &xy)
{
  std::vector<double> P;
  for (std::size_t i = 0; i + 1 < xy.size(); i += 2)
  {
    P.insert(P.end(), {xy[i], xy[i + 1], 0.0});
  }
  return P;
}

std::vector<std::size_t> Kept2D(const std::vector<double> &xy, bool closed, double X = 0.0,
                                double R = 1.0, const std::vector<std::uint8_t> &fixed = {})
{
  return identv2::KeptNodes(Pad3(xy), closed, X, R, fixed);
}

std::vector<std::int64_t> Int64Values(const npy::NpyArray &array)
{
  REQUIRE(array.descr == "<i8");
  std::vector<std::int64_t> values(array.data.size() / sizeof(std::int64_t));
  std::memcpy(values.data(), array.data.data(), values.size() * sizeof(std::int64_t));
  return values;
}

fs::path DataDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
}

}  // namespace

TEST_CASE("IdentificationV2 filter distance is the page's arithmetic bit for bit",
          "[identificationv2][Serial]")
{
  // 1,000 rows (Q, A, B) at chip coordinates on which the page's distance and a fused form
  // differ in their bits; d computed in plain CPython floats (never fused) and equal to
  // nodefilter_r19e.seg_dist_rows. A build that contracts the filter's unit fails here.
  const auto arrays = npy::ReadNpz(DataDir() / "filter-canary.npz");
  const auto Q = npy::Float64Values(arrays.at("Q")), A = npy::Float64Values(arrays.at("A")),
             B = npy::Float64Values(arrays.at("B")), d = npy::Float64Values(arrays.at("d"));
  REQUIRE(d.size() == 1000);
  REQUIRE((Q.size() == 3000 && A.size() == 3000 && B.size() == 3000));
  std::size_t equal = 0;
  for (std::size_t k = 0; k < d.size(); k++)
  {
    const identv2::Point3 q{Q[3 * k], Q[3 * k + 1], Q[3 * k + 2]},
        a{A[3 * k], A[3 * k + 1], A[3 * k + 2]}, b{B[3 * k], B[3 * k + 1], B[3 * k + 2]};
    const double dk = identv2::SegmentDistance(q, a, b),
                 dr = identv2::SegmentDistance(q, b, a);
    equal += (std::bit_cast<std::uint64_t>(dk) == std::bit_cast<std::uint64_t>(d[k]) &&
              std::bit_cast<std::uint64_t>(dr) == std::bit_cast<std::uint64_t>(d[k]));
  }
  CHECK(equal == d.size());
  CHECK(identv2::FilterTolerance(10000.0, 1.9) == 4096.0 * DBL_EPSILON * 10001.9);
}

TEST_CASE("IdentificationV2 filter keeps the record's sets on the page's hand cases",
          "[identificationv2][Serial]")
{
  using V = std::vector<std::size_t>;
  // The page's square (corners and side midpoints): a loop given without its first node
  // repeated keeps its 4 corners from any start; with the repeat, 5 from a corner start.
  const std::vector<double> sq = {0, 0, 1, 0, 2, 0, 2, 1, 2, 2, 1, 2, 0, 2, 0, 1};
  std::vector<double> side(sq.begin() + 2, sq.end()), repeat = sq;
  side.insert(side.end(), {0, 0});
  repeat.insert(repeat.end(), {0, 0});
  CHECK(Kept2D(sq, true) == V{0, 2, 4, 6});
  CHECK(Kept2D(side, true) == V{1, 3, 5, 7});
  CHECK(Kept2D(repeat, true) == V{0, 2, 4, 6, 8});
  // L's tie: coincident nodes; L is the first of them in walk order.
  const std::vector<double> tie = {0, 0, 0, 0, 1, 0, 2, 0, 2, 0, 1, 0};
  std::vector<double> tie1(tie.begin() + 2, tie.end());
  tie1.insert(tie1.end(), {0, 0});
  CHECK(Kept2D(tie, true) == V{0, 3, 4});
  CHECK(Kept2D(tie1, true) == V{0, 2, 3});
  // The anchors are a UNION with phase 1's kept node (here node 4, the only one phase 1
  // keeps): without it the guard reads the gap as straight and keeps 0, 2, 3 only.
  CHECK(Kept2D({0, 0, 0, 0, 5, 0, 5, 0, 2, 0, 4, 0, 4, 0, 1, 0}, true) ==
        V{0, 2, 3, 4, 5, 6});
  // The guard's exact tie keeps both farthest nodes; tol = 1 exactly (X + R = 2^40), and a
  // node at exactly tol from its neighbours' segment is removed (a strict '>').
  CHECK(Kept2D({-1.5, 1.35, -0.5, 0.15, 0.5, 0.15, 1.5, 1.35}, false, 0x1p40, 0.0) ==
        V{0, 1, 2, 3});
  CHECK(Kept2D({0, 0, 1, 1, 2, 0}, false, 0x1p40, 0.0) == V{0, 2});
  // Short chains are returned whole; a loop thinner than tol is returned whole.
  CHECK(Kept2D({0, 0, 1, 0}, false) == V{0, 1});
  CHECK(Kept2D({0, 0, 1, 0, 2, 0}, false) == V{0, 2});
  CHECK(Kept2D({0, 0, 1, 0, 0, 1}, true) == V{0, 1, 2});
  CHECK(Kept2D({0, 0, 1, 0, 2, 0, 1, 0}, true) == V{0, 1, 2, 3});
}

TEST_CASE("IdentificationV2 filter keeps the chain builder's fixed nodes",
          "[identificationv2][Serial]")
{
  using V = std::vector<std::size_t>;
  // Collinear S | P | S (class changes at nodes 2 and 4) and an A | B conductor change at a
  // side midpoint of a loop: fixed nodes are kept; without the flags they are removed.
  const std::vector<double> line = {0, 0, 1, 0, 2, 0, 3, 0, 4, 0, 5, 0, 6, 0};
  CHECK(Kept2D(line, false, 0.0, 1.0, {0, 0, 1, 0, 1, 0, 0}) == V{0, 2, 4, 6});
  CHECK(Kept2D(line, false) == V{0, 6});
  const std::vector<double> sq = {0, 0, 1, 0, 2, 0, 2, 1, 2, 2, 1, 2, 0, 2, 0, 1};
  CHECK(Kept2D(sq, true, 0.0, 1.0, {0, 1, 0, 0, 0, 0, 0, 0}) == V{0, 1, 2, 4, 6});
  CHECK(Kept2D(sq, true) == V{0, 2, 4, 6});
  CHECK_THROWS(Kept2D(sq, true, 0.0, 1.0, {0, 1}));
}

TEST_CASE("IdentificationV2 filter keeps the same positions from every start and sense",
          "[identificationv2][Serial]")
{
  // A loop at chip coordinates: a rectangle's sides of 12 nodes each, its side nodes moved
  // off the side by -3 to 5 tol (some removed, some kept by phase 1 or the guard).
  const double x0 = 5000.123, y0 = -3000.456, z0 = 12.5, X = 5000.123 + 3.7, R = 1.9;
  const double tol = identv2::FilterTolerance(X, R);
  const double offsets[] = {0.0, -3.0, 0.3,  0.9, 2.0, -0.6,
                            5.0, 1.1,  -1.5, 0.2, 4.0, -0.95};
  const double corners[5][2] = {{0, 0}, {3.7, 0}, {3.7, 2.9}, {0, 2.9}, {0, 0}};
  std::vector<identv2::Point3> loop;
  for (int s = 0; s < 4; s++)
  {
    const double dx = corners[s + 1][0] - corners[s][0],
                 dy = corners[s + 1][1] - corners[s][1];
    const double len = std::hypot(dx, dy);
    for (int k = 0; k < 12; k++)
    {
      const double f = k / 12.0, o = offsets[k] * tol;
      loop.push_back({x0 + corners[s][0] + f * dx - o * dy / len,
                      y0 + corners[s][1] + f * dy + o * dx / len, z0});
    }
  }
  const std::size_t n = loop.size();
  auto kept_positions = [&](const std::vector<identv2::Point3> &walk, bool closed)
  {
    std::vector<double> P;
    for (const auto &p : walk)
    {
      P.insert(P.end(), p.begin(), p.end());
    }
    std::vector<identv2::Point3> kept;
    for (auto i : identv2::KeptNodes(P, closed, X, R))
    {
      kept.push_back(walk[i]);
    }
    std::sort(kept.begin(), kept.end());
    return kept;
  };
  const auto reference = kept_positions(loop, true);
  CHECK(reference.size() > 4);
  CHECK(reference.size() < n);
  std::size_t walks = 0, equal = 0;
  for (std::size_t start = 0; start < n; start++)
  {
    for (int sense : {1, -1})
    {
      std::vector<identv2::Point3> walk;
      for (std::size_t k = 0; k < n; k++)
      {
        walk.push_back(loop[(sense > 0) ? (start + k) % n : (start + n - k) % n]);
      }
      walks++;
      equal += (kept_positions(walk, true) == reference);
    }
  }
  CHECK(walks == 2 * n);
  CHECK(equal == walks);
  // The same polyline cut open at two nodes, walked both ways: the same kept positions.
  for (std::size_t cut : {std::size_t(0), std::size_t(7)})
  {
    std::vector<identv2::Point3> open, reversed;
    for (std::size_t k = 0; k <= n; k++)
    {
      open.push_back(loop[(cut + k) % n]);
    }
    reversed.assign(open.rbegin(), open.rend());
    CHECK(kept_positions(open, false) == kept_positions(reversed, false));
  }
}

TEST_CASE("IdentificationV2 filter keeps the record's sets on the battery's arc chordings",
          "[identificationv2][Serial]")
{
  // T3's unit-stream part: the 50 chordings of arcc_r8.npz (open, (nodes, 2)) against the
  // record nodefilter_r19e.kept(P, False, whole_mesh_x(P), 1.9), by array.
  const auto arcs = npy::ReadNpz(DataDir() / "arcc_r8.npz");
  const auto record = npy::ReadNpz(DataDir() / "arcc_r8-kept-x19e.npz");
  std::size_t chordings = 0, equal = 0;
  for (const auto &[name, array] : record)
  {
    if (!name.ends_with("__kept"))
    {
      continue;
    }
    const std::string chording = name.substr(0, name.size() - 6);
    const auto xy = npy::Float64Values(arcs.at(chording + "__P"));
    double X = 0.0;
    for (double c : xy)
    {
      X = std::max(X, std::abs(c));
    }
    CHECK(X == npy::Float64Values(record.at(chording + "__X")).at(0));
    const auto kept = Kept2D(xy, false, X, 1.9);
    const auto expected = Int64Values(array);
    chordings++;
    equal += std::equal(kept.begin(), kept.end(), expected.begin(), expected.end(),
                        [](std::size_t a, std::int64_t b) { return std::int64_t(a) == b; });
  }
  CHECK(chordings == 50);
  CHECK(equal == chordings);
}

TEST_CASE("IdentificationV2 filter battery against the record on stored arrays",
          "[identificationv2][Serial]")
{
  // The battery of T1 / T3 (test/identificationv2/battery/): every .npz in the directory
  // PALACE_IDV2_FILTER_BATTERY holds per case <c>__P ('<f8', (n, 2) or (n, 3)), <c>__meta
  // ('<f8': closed, X, R), <c>__kept (the record, '<i8') and optionally <c>__fixed ('|u1').
  const char *dir = std::getenv("PALACE_IDV2_FILTER_BATTERY");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_FILTER_BATTERY to a directory of battery arrays to run it");
  }
  std::size_t cases = 0, differ = 0;
  for (const auto &entry : fs::directory_iterator(dir))
  {
    if (entry.path().extension() != ".npz")
    {
      continue;
    }
    const auto arrays = npy::ReadNpz(entry.path());
    for (const auto &[name, array] : arrays)
    {
      if (!name.ends_with("__kept"))
      {
        continue;
      }
      const std::string c = name.substr(0, name.size() - 6);
      const auto &Parray = arrays.at(c + "__P");
      const auto values = npy::Float64Values(Parray);
      const auto meta = npy::Float64Values(arrays.at(c + "__meta"));
      REQUIRE((Parray.shape.size() == 2 && meta.size() == 3));
      const std::vector<double> P = (Parray.shape[1] == 2) ? Pad3(values) : values;
      std::vector<std::uint8_t> fixed;
      if (auto it = arrays.find(c + "__fixed"); it != arrays.end())
      {
        REQUIRE(it->second.descr == "|u1");
        fixed.assign(it->second.data.begin(), it->second.data.end());
      }
      const auto kept = identv2::KeptNodes(P, meta[0] != 0.0, meta[1], meta[2], fixed);
      const auto expected = Int64Values(array);
      cases++;
      const bool same =
          std::equal(kept.begin(), kept.end(), expected.begin(), expected.end(),
                     [](std::size_t a, std::int64_t b) { return std::int64_t(a) == b; });
      differ += !same;
      if (!same && differ <= 10)
      {
        WARN("differs: " << entry.path().filename().string() << " " << c);
      }
    }
  }
  WARN("IdentificationV2 filter battery: " << cases << " cases, " << differ << " differ");
  CHECK(cases > 0);
  CHECK(differ == 0);
}
