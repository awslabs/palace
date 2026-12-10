// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2problems.hpp"

using namespace palace::identv2;

namespace
{

// A section wall |x|, |y| <= 3 walked counterclockwise from (-3, -3) through `knots` (x, y)
// with their groups: the bottom side, the right side's own run (group 0, y 0 .. 0.1) and a
// facing run (group 1, y 1.4 .. 1.5), the top side, the left side's facing run (group 1)
// and own run (group 0, y 0.1 .. 0).
void Wall(std::vector<double> &xy, std::vector<int> &group)
{
  const std::vector<std::array<double, 3>> knots = {
      {-3, -3, -1}, {3, -3, -1}, {3, 0, 0},    {3, 0.1, 0},  {3, 1.4, 1},  {3, 1.5, 1},
      {3, 3, -1},   {-3, 3, -1}, {-3, 1.5, 1}, {-3, 1.4, 1}, {-3, 0.1, 0}, {-3, 0, 0}};
  for (const auto &k : knots)
  {
    xy.insert(xy.end(), {k[0], k[1]});
    group.push_back(static_cast<int>(k[2]));
  }
}

SectionProblem Problem(double own_left_x1)
{
  SectionProblem p;
  p.a = 3.0, p.facing = true, p.g = 1.5;
  p.x0[0] = {-3.0, 0.0}, p.x1[0] = {own_left_x1, 3.0}, p.group[0] = {0, 0};
  p.x0[1] = {-3.0}, p.x1[1] = {3.0}, p.group[1] = {1};
  p.kind[0] = {0, 0}, p.kind[1] = {0};
  return p;
}

// The SMP's group ids of each wall group (rep_conductors): the same numbers, or swapped.
const std::vector<std::vector<int>> kSame = {{0}, {1}}, kSwapped = {{1}, {0}};

}  // namespace

TEST_CASE("IdentificationV2 contact runs: CR-1 the readable bar and a section's runs",
          "[identificationv2][Serial]")
{
  // The one bar (WM-R12 (1), WM-R13): more than 2 t, not equal.
  CHECK(ContactReadable(0.077, 0.038));
  CHECK(!ContactReadable(0.076, 0.038));
  CHECK(!ContactReadable(0.0, 0.0));
  std::vector<double> xy;
  std::vector<int> group;
  Wall(xy, group);
  // The left own interval a sliver [-3, -2.97]: the run on its side not read.
  const auto runs = SectionContactRuns(xy, group, Problem(-2.97), kSame, 0.038);
  REQUIRE(runs.size() == 4u);
  CHECK(runs[0].group == 0);
  CHECK(runs[0].knots == std::vector<int>{2, 3});
  CHECK(runs[0].length == 3.0);
  CHECK(runs[0].readable);
  CHECK(runs[1].group == 1);
  CHECK(runs[1].knots == std::vector<int>{4, 5});
  CHECK(runs[1].length == 6.0);
  CHECK(runs[2].knots == std::vector<int>{8, 9});
  CHECK(runs[2].readable);
  CHECK(runs[3].group == 0);
  CHECK(runs[3].knots == std::vector<int>{10, 11});
  CHECK(std::abs(runs[3].length - 0.03) < 1.0e-12);
  CHECK(!runs[3].readable);
  // Each read at its knot on its own sheet's plane (WM-R14 Q2): y = 0 or g = 1.5.
  CHECK(runs[0].reading == std::vector<int>{2});
  CHECK(runs[1].reading == std::vector<int>{5});
  CHECK(runs[2].reading == std::vector<int>{8});
  CHECK(runs[3].reading == std::vector<int>{11});
  // A run with no knot on its sheet's plane (the own film's lifted off y = 0): a defect.
  auto lifted = xy;
  lifted[2 * 2 + 1] = 0.01;
  CHECK_THROWS_AS(SectionContactRuns(lifted, group, Problem(-2.97), kSame, 0.038),
                  std::logic_error);
  // The same at t 0: every run read.
  for (const auto &r : SectionContactRuns(xy, group, Problem(-2.97), kSame, 0.0))
  {
    CHECK(r.readable);
  }
  // A run whose side has no interval of its group (the left own interval removed): a
  // defect.
  auto p = Problem(-2.97);
  p.x0[0] = {0.0}, p.x1[0] = {3.0}, p.group[0] = {0}, p.kind[0] = {0};
  CHECK_THROWS_AS(SectionContactRuns(xy, group, p, kSame, 0.038), std::logic_error);
  // A contact knot off the sides x = +-a: a defect.
  auto off = xy;
  off[2 * 3] = 2.9;
  CHECK_THROWS_AS(SectionContactRuns(off, group, Problem(-2.97), kSame, 0.038),
                  std::logic_error);
  // The SMP's groups numbered the other way (its group 1 the wall's group 0): read through
  // rep_conductors the same runs; read as the same numbers, a defect.
  auto q = Problem(-2.97);
  q.group[0] = {1, 1}, q.group[1] = {0};
  const auto swapped = SectionContactRuns(xy, group, q, kSwapped, 0.038);
  REQUIRE(swapped.size() == 4u);
  CHECK(swapped[0].length == 3.0);
  CHECK(swapped[1].length == 6.0);
  CHECK(!swapped[3].readable);
  CHECK_THROWS_AS(SectionContactRuns(xy, group, q, kSame, 0.038), std::logic_error);
  CHECK_THROWS_AS(
      SectionContactRuns(xy, group, q, std::vector<std::vector<int>>{{1}}, 0.038),
      std::logic_error);
  // No contact at all: no run.
  CHECK(
      SectionContactRuns(xy, std::vector<int>(group.size(), -1), Problem(-2.97), kSame, 0.0)
          .empty());
}

TEST_CASE("IdentificationV2 contact runs: CR-2 a 3D wall's pieces",
          "[identificationv2][Serial]")
{
  // A strip of four triangles over the vertices 0..5 (two rows: 0 1 2 at y 0, 3 4 5 at y
  // 1): vertices 0, 1 SHEET contacts of group 0 (one piece along the edge 0-1: 1 um; the
  // edge shared by no second triangle, 1-3 and 3-0 to group 1's vertex), 5 a SHEET contact
  // of group 0 whose neighbours 2 and 4 are free (a piece alone: length 0), 3 a SHEET
  // contact of group 1 alone.
  const std::vector<double> X = {0, 0, 0, 1, 0, 0, 2, 0, 0, 0, 1, 0, 1, 1, 0, 2, 1, 0};
  const std::vector<int> cells = {0, 1, 3, 1, 4, 3, 1, 2, 4, 2, 5, 4};
  const std::vector<int> group = {0, 0, -1, 1, -1, 0};
  const std::vector<std::uint8_t> sheet = {kWallVertexSheet, kWallVertexSheet,
                                           kWallVertexFree,  kWallVertexSheet,
                                           kWallVertexFree,  kWallVertexSheet};
  const auto runs = WallContactRuns(X, cells, group, sheet, 0.4);
  REQUIRE(runs.size() == 3u);
  CHECK(runs[0].group == 0);
  CHECK(runs[0].knots == std::vector<int>{0, 1});
  CHECK(runs[0].length == 1.0);
  CHECK(runs[0].readable);
  CHECK(runs[1].group == 0);
  CHECK(runs[1].knots == std::vector<int>{5});
  CHECK(runs[1].length == 0.0);
  CHECK(!runs[1].readable);
  CHECK(runs[2].group == 1);
  CHECK(runs[2].knots == std::vector<int>{3});
  CHECK(!runs[2].readable);
  CHECK(runs[0].reading == runs[0].knots);  // a 3D piece is read at all its SHEET contacts
  // At 2 t = 1 um the piece of 1 um is no longer read (more than 2 t, not equal).
  CHECK(!WallContactRuns(X, cells, group, sheet, 0.5)[0].readable);
  // A FAR-FACE vertex is no SHEET contact: vertex 5 flagged so leaves no piece.
  auto far = sheet;
  far[5] = kWallVertexFarFace;
  CHECK(WallContactRuns(X, cells, group, far, 0.4).size() == 2u);
  const auto mask = SliverMask(runs, group.size());
  CHECK(mask == std::vector<std::uint8_t>{0, 0, 0, 1, 0, 1});
  CHECK_THROWS_AS(WallContactRuns(X, std::vector<int>{0, 1, 9}, group, sheet, 0.4),
                  std::invalid_argument);
}

TEST_CASE("IdentificationV2 contact runs: CR-3 the section gauge and the spread check",
          "[identificationv2][Serial]")
{
  // Group 0: a run of two knots (phi 1, 3) and one of four (phi 10 each); its potential is
  // the MEAN OF THE RUNS' MEANS, (2 + 10) / 2 = 6 (the pooled mean would read 7.33); group
  // 1 a sliver alone: NaN; group 2 no run: NaN.
  std::vector<ContactRun> runs = {{0, {0, 1}, 1.0, true, {0, 1}},
                                  {0, {2, 3, 4, 5}, 1.0, true, {2, 3, 4, 5}},
                                  {1, {6}, 0.0, false, {6}}};
  const std::vector<double> phi = {1, 3, 10, 10, 10, 10, 50};
  const auto V = ReadableGroupPotentials(runs, phi, 3);
  REQUIRE(V.size() == 3u);
  CHECK(V[0] == 6.0);
  CHECK(std::isnan(V[1]));
  CHECK(std::isnan(V[2]));
  // Read at its reading knots alone (WM-R14 Q2): run 0 at knot 0 (phi 1): (1 + 10) / 2.
  auto at_sheet = runs;
  at_sheet[0].reading = {0};
  CHECK(ReadableGroupPotentials(at_sheet, phi, 3)[0] == 5.5);
  // The check over two parts: run means (2, 10) and (0, 0) against V_0 = (6, 0): each run
  // departs by 4; over the scale 16: 0.25. The sliver's 50 is not read.
  const std::vector<std::vector<double>> parts = {phi, std::vector<double>(7, 0.0)};
  const std::vector<std::vector<double>> Vp = {{6.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
  CHECK(ContactRunDeparture(runs, parts, Vp, 16.0) == 0.25);
  // The imaginary part departs too: run 1's mean (0, 3) against (6, 0): hypot(4, 3) = 5.
  auto im = parts;
  im[1][2] = im[1][3] = im[1][4] = im[1][5] = 3.0;
  CHECK(ContactRunDeparture(runs, im, Vp, 10.0) == 0.5);
  CHECK(ContactRunDeparture(runs, parts, Vp, 0.0) == 0.0);
  runs[0].readable = runs[1].readable = false;
  CHECK(ContactRunDeparture(runs, parts, Vp, 16.0) == 0.0);
  CHECK(kContactRunBar == 0.02);
}

TEST_CASE("IdentificationV2 contact runs: CR-4 the places a station's own cross-section "
          "does not hold (ruling WR-R54)",
          "[identificationv2][Serial]")
{
  // The stored section: own [-3, -1] and [0, 3], facing [-3, 3]: places own -a, own +a,
  // facing -a and facing +a. An end reaches its side to half a pm (the SMP's 1-pm ends).
  const SectionProblem stored = Problem(-1.0);
  CHECK(IntervalReachesSide(stored, 0, 0, -1));
  CHECK(!IntervalReachesSide(stored, 0, 0, 1));
  CHECK(IntervalReachesSide(stored, 0, 1, 1));
  CHECK((IntervalReachesSide(stored, 1, 0, -1) && IntervalReachesSide(stored, 1, 0, 1)));
  SectionProblem near = stored;
  near.x1[1][0] = 3.0 - 0.4e-6;
  CHECK(IntervalReachesSide(near, 1, 0, 1));
  near.x1[1][0] = 3.0 - 0.6e-6;
  CHECK(!IntervalReachesSide(near, 1, 0, 1));
  CHECK(ContactPlaceBit(0, -1) == 0);
  CHECK(ContactPlaceBit(0, 1) == 1);
  CHECK(ContactPlaceBit(1, -1) == 2);
  CHECK(ContactPlaceBit(1, 1) == 3);
  // A device holding every place: none not read. Its facing metal ending 0.03 inside x = -a
  // (nearer the side than t R: the match compares no such end; the census's flips): that
  // place alone not read; its own right metal ending inside +a too: that place as well.
  CHECK(SectionUnreadPlaces(stored, stored) == 0);
  SectionProblem device = stored;
  device.x0[1][0] = -3.0 + 0.03;
  CHECK(SectionUnreadPlaces(device, stored) == (1u << ContactPlaceBit(1, -1)));
  device.x1[0][1] = 3.0 - 0.03;
  CHECK(SectionUnreadPlaces(device, stored) ==
        ((1u << ContactPlaceBit(1, -1)) | (1u << ContactPlaceBit(0, 1))));
  // A device without a facing sheet holds neither facing place; a place the stored section
  // does not hold is never named (the device's facing metal reads nothing of a bare one).
  SectionProblem bare = stored;
  bare.facing = false;
  CHECK(SectionUnreadPlaces(bare, stored) ==
        ((1u << ContactPlaceBit(1, -1)) | (1u << ContactPlaceBit(1, 1))));
  CHECK(SectionUnreadPlaces(stored, bare) == 0);
  // SectionContactRuns assigns a stored run by the same predicate: every run of the wall
  // lies at a place the stored section holds.
  std::vector<double> xy;
  std::vector<int> group;
  Wall(xy, group);
  const std::vector<std::vector<int>> ids = {{0}, {1}};
  for (const auto &run : SectionContactRuns(xy, group, stored, ids, 0.01))
  {
    CHECK(!run.reading.empty());
  }
}
