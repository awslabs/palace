// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2items.hpp"
#include "models/identificationv2kept.hpp"
#include "models/identificationv2mesh.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

// A hand chain on the welded nodes first .. first + n - 1 (all kept), open or a loop.
EdgeChain HandChain(std::int64_t first, std::size_t n, bool loop)
{
  EdgeChain chain;
  chain.loop = loop;
  for (std::size_t k = 0; k < n; k++)
  {
    chain.node.push_back(first + static_cast<std::int64_t>(k));
    chain.kept.push_back(k);
  }
  return chain;
}

// Whether a equals w within 1e-15 per component (the round-off of the hand cases' sums).
bool CloseTo(const std::array<double, 3> &a, const std::array<double, 3> &w)
{
  return std::abs(a[0] - w[0]) <= 1e-15 && std::abs(a[1] - w[1]) <= 1e-15 &&
         std::abs(a[2] - w[2]) <= 1e-15;
}

// THE HAND CHAIN of the run cases: (0, 0, 0), (3, 0, 0), (3, 4, 0), (0, 4, 0), kept
// segments 3, 4, 3 (and 4 closing a loop): s = 0, 3, 7, 10 (, 14).
EdgeClassification RectangleNodes()
{
  EdgeClassification c;
  c.node = {{0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}, {3.0, 4.0, 0.0}, {0.0, 4.0, 0.0}};
  return c;
}

// A hand reading of the rectangle chain in statement units k x the kept arclength (the
// statement's scale; P2's map: kept_s per kept node, T the reading's length), with its
// members' extents [a, b] given in KEPT units and scaled here, and its loop window.
StatementChainResult HandReading(double k, bool loop,
                                 const std::vector<std::array<double, 2>> &members,
                                 const std::string &loop_window = "")
{
  StatementChainResult r;
  r.kept = {0, 1, 2, 3};
  r.kept_s = {0.0, 3.0 * k, 7.0 * k, 10.0 * k};
  r.reading.atoms.T = (loop ? 14.0 : 10.0) * k;
  r.reading.atoms.closed = loop;
  for (const auto &m : members)
  {
    Member &member = r.reading.clusters.emplace_back();
    member.a = m[0] * k;
    member.b = m[1] * k;
  }
  r.reading.loop_window = loop_window;
  return r;
}

// The expected run: kind, cluster and its kept ends.
struct Run
{
  std::uint8_t kind;
  std::int32_t cluster;
  double a, b;
};

// The runs against the expected ones: kinds and clusters exactly, the kept ends within
// 1e-12 (the scale's round-off); an end expected at the chain's end (10 open, 14 a loop's
// whole length) exactly.
void CheckRuns(const std::vector<ChainRun> &runs, const std::vector<Run> &expected)
{
  REQUIRE(runs.size() == expected.size());
  for (std::size_t i = 0; i < runs.size(); i++)
  {
    INFO("run " << i);
    CHECK(runs[i].kind == expected[i].kind);
    CHECK(runs[i].cluster == expected[i].cluster);
    CHECK(std::abs(runs[i].a - expected[i].a) <= 1e-12);
    CHECK(std::abs(runs[i].b - expected[i].b) <= 1e-12);
    for (const double end : {10.0, 14.0})
    {
      if (expected[i].b == end)
      {
        CHECK(runs[i].b == end);
      }
    }
  }
}

// The components of the edges by a breadth-first walk over shared nodes (apart from the
// product's union-find): each component's edges in their order, the components in the
// order of their smallest nodes.
std::vector<std::vector<std::array<std::int64_t, 2>>>
WalkComponents(const std::vector<std::array<std::int64_t, 2>> &edges)
{
  std::map<std::int64_t, std::vector<std::size_t>> at;
  for (std::size_t i = 0; i < edges.size(); i++)
  {
    at[edges[i][0]].push_back(i);
    at[edges[i][1]].push_back(i);
  }
  std::vector<int> comp(edges.size(), -1);
  std::vector<std::pair<std::int64_t, int>> smallest;
  for (std::size_t i = 0; i < edges.size(); i++)
  {
    if (comp[i] >= 0)
    {
      continue;
    }
    const int id = static_cast<int>(smallest.size());
    std::int64_t low = std::min(edges[i][0], edges[i][1]);
    std::vector<std::size_t> queue = {i};
    comp[i] = id;
    for (std::size_t q = 0; q < queue.size(); q++)
    {
      for (const std::int64_t v : edges[queue[q]])
      {
        low = std::min(low, v);
        for (const std::size_t j : at[v])
        {
          if (comp[j] < 0)
          {
            comp[j] = id;
            queue.push_back(j);
          }
        }
      }
    }
    smallest.emplace_back(low, id);
  }
  std::sort(smallest.begin(), smallest.end());
  std::vector<std::vector<std::array<std::int64_t, 2>>> out;
  for (const auto &[low, id] : smallest)
  {
    auto &edges_of = out.emplace_back();
    for (std::size_t i = 0; i < edges.size(); i++)
    {
      if (comp[i] == id)
      {
        edges_of.push_back(edges[i]);
      }
    }
  }
  return out;
}

// The items of one kind against the components of the edges: one item per component, in
// the order of their smallest nodes, each with the component's edges as its segments in
// their order; returns the item id after them.
std::size_t CheckComponents(const ItemBuild &b, std::size_t id, std::uint8_t kind,
                            const std::vector<std::array<std::int64_t, 2>> &edges,
                            const std::vector<Point3> &node)
{
  for (const auto &component : WalkComponents(edges))
  {
    INFO("kind " << int(kind) << ", item " << id);
    REQUIRE(id < b.items.kind.size());
    CHECK(b.items.kind[id] == kind);
    std::vector<std::size_t> seg;
    for (std::size_t i = 0; i < b.items.seg_item.size(); i++)
    {
      if (b.items.seg_item[i] == static_cast<std::int32_t>(id))
      {
        seg.push_back(i);
      }
    }
    REQUIRE(seg.size() == component.size());
    for (std::size_t i = 0; i < seg.size(); i++)
    {
      CHECK(b.items.seg_a[seg[i]] == node[component[i][0]]);
      CHECK(b.items.seg_b[seg[i]] == node[component[i][1]]);
    }
    id++;
  }
  return id;
}
}  // namespace

TEST_CASE("IdentificationV2 items: the kept polyline and the reading's map to it",
          "[identificationv2][Serial]")
{
  const EdgeClassification c = RectangleNodes();
  const KeptPolyline open = KeptPolylineOf(c, HandChain(0, 4, false));
  const KeptPolyline loop = KeptPolylineOf(c, HandChain(0, 4, true));
  CHECK(open.s == std::vector<double>{0.0, 3.0, 7.0, 10.0});
  CHECK(loop.s == std::vector<double>{0.0, 3.0, 7.0, 10.0, 14.0});
  CHECK(loop.length == std::vector<double>{3.0, 4.0, 3.0, 4.0});
  // P2's KeptPositionAt (P2-R39's rule; P3b's stand-in dropped at commit 7, MINOR-4) at the
  // scale 0.95: a
  // coordinate on a kept node takes the segment starting there at fraction 0; s modulo T on
  // a loop; an open chain's ends (its last node: the last segment at 1).
  const double k = 0.95;
  const StatementChainResult ro = HandReading(k, false, {}), rl = HandReading(k, true, {});
  const auto at = [](const KeptPolyline &kp, const auto &f)
  { return kp.s[f.segment] + f.fraction * kp.length[f.segment]; };
  CHECK(KeptPositionAt(ro.kept_s, false, 10.0 * k, 0.0).segment == 0);
  CHECK(KeptPositionAt(ro.kept_s, false, 10.0 * k, 0.0).fraction == 0.0);
  CHECK(KeptPositionAt(ro.kept_s, false, 10.0 * k, 3.0 * k).segment == 1);
  CHECK(KeptPositionAt(ro.kept_s, false, 10.0 * k, 3.0 * k).fraction == 0.0);
  CHECK(KeptPositionAt(ro.kept_s, false, 10.0 * k, 10.0 * k).segment == 2);
  CHECK(KeptPositionAt(ro.kept_s, false, 10.0 * k, 10.0 * k).fraction == 1.0);
  CHECK(at(open, KeptPositionAt(ro.kept_s, false, 10.0 * k, 7.0 * k)) == 7.0);
  CHECK(std::abs(at(open, KeptPositionAt(ro.kept_s, false, 10.0 * k, 5.0 * k)) - 5.0) <=
        1e-12);
  CHECK(KeptPositionAt(ro.kept_s, false, 10.0 * k, 5.0 * k).segment == 1);
  CHECK(at(open, KeptPositionAt(ro.kept_s, false, 10.0 * k, 11.0 * k)) == 10.0);
  CHECK(at(open, KeptPositionAt(ro.kept_s, false, 10.0 * k, -1.0)) == 0.0);
  // The loop's last segment runs from the last kept node to T; T itself is node 0.
  CHECK(KeptPositionAt(rl.kept_s, true, 14.0 * k, 12.0 * k).segment == 3);
  CHECK(std::abs(at(loop, KeptPositionAt(rl.kept_s, true, 14.0 * k, 12.0 * k)) - 12.0) <=
        1e-12);
  CHECK(std::abs(at(loop, KeptPositionAt(rl.kept_s, true, 14.0 * k, -2.0 * k)) - 12.0) <=
        1e-12);
  CHECK(KeptPositionAt(rl.kept_s, true, 14.0 * k, 14.0 * k).segment == 0);
  CHECK(KeptPositionAt(rl.kept_s, true, 14.0 * k, 14.0 * k).fraction == 0.0);
  CHECK(KeptPositionAt(rl.kept_s, true, 14.0 * k, 10.0 * k).segment == 3);
  CHECK(KeptPositionAt(rl.kept_s, true, 14.0 * k, 10.0 * k).fraction == 0.0);
}

TEST_CASE("IdentificationV2 items: the runs of a chain from its reading (CurveShape)",
          "[identificationv2][Serial]")
{
  const EdgeClassification c = RectangleNodes();
  const KeptPolyline open = KeptPolylineOf(c, HandChain(0, 4, false));
  const KeptPolyline loop = KeptPolylineOf(c, HandChain(0, 4, true));
  const double k = 0.95, tol = 1e-9 * k;
  constexpr auto L = kItemLine, B = kItemBent;
  // An open chain with a WINDOW member listed before a TURN member: sorted by their start.
  CheckRuns(ChainRuns(HandReading(k, false, {{6.0, 8.0}, {2.0, 4.0}}), open, tol),
            {{L, -1, 0.0, 2.0},
             {B, 1, 2.0, 4.0},
             {L, -1, 4.0, 6.0},
             {B, 0, 6.0, 8.0},
             {L, -1, 8.0, 10.0}});
  // Extents within tol of each other and of the end: no sliver run; the last reaches the
  // end.
  CheckRuns(ChainRuns(HandReading(k, false,
                                  {{2.0, 4.0}, {4.0 + 4e-10, 6.0}, {6.0, 10.0 - 4e-10}}),
                      open, tol),
            {{L, -1, 0.0, 2.0}, {B, 0, 2.0, 4.0}, {B, 1, 4.0, 6.0}, {B, 2, 6.0, 10.0}});
  // No member: one LINE over the chain, open or a loop.
  CheckRuns(ChainRuns(HandReading(k, false, {}), open, tol), {{L, -1, 0.0, 10.0}});
  CheckRuns(ChainRuns(HandReading(k, true, {}), loop, tol), {{L, -1, 0.0, 14.0}});
  // A loop with a member across its start (its extent passes T): that member first, shifted
  // by -T, a < 0 in kept arclength; then path order.
  CheckRuns(ChainRuns(HandReading(k, true, {{12.0, 16.0}, {5.0, 6.0}}), loop, tol),
            {{B, 0, -2.0, 2.0}, {L, -1, 2.0, 5.0}, {B, 1, 5.0, 6.0}, {L, -1, 6.0, 12.0}});
  // A member ending exactly at T: no shift; the LINE after it passes T and is shifted to
  // the loop's start.
  CheckRuns(ChainRuns(HandReading(k, true, {{3.0, 14.0}}), loop, tol),
            {{L, -1, 0.0, 3.0}, {B, 0, 3.0, 14.0}});
  // A loop read whole as one window (S-LOOP): one BENT over the loop, cluster -2.
  CheckRuns(ChainRuns(HandReading(k, true, {{5.0, 6.0}}, "S-LOOP"), loop, tol),
            {{B, -2, 0.0, 14.0}});
}

TEST_CASE("IdentificationV2 items: the edge items of a hand classification",
          "[identificationv2][Serial]")
{
  // Nodes 0-17 carry the classified edges (z = 0), 20-23 an open chain (the rectangle at
  // z = 10), 24-27 a loop (the rectangle at z = 20).
  EdgeClassification c;
  c.node.resize(28, Point3{0.0, 0.0, 0.0});
  for (std::size_t v = 0; v < 18; v++)
  {
    c.node[v] = {static_cast<double>(v % 3), static_cast<double>(v / 3), 0.0};
  }
  const EdgeClassification rect = RectangleNodes();
  for (std::size_t v = 0; v < 4; v++)
  {
    c.node[20 + v] = {rect.node[v][0], rect.node[v][1], 10.0};
    c.node[24 + v] = {rect.node[v][0], rect.node[v][1], 20.0};
  }
  // Two C components listed out of order, a W, an F, a C edge an exterior face bounds and
  // an UNDECIDED edge; two DIEL edges of one component and a DIEL-UNDECIDED one.
  c.edge = {{5, 6}, {1, 2}, {0, 1}, {3, 4}, {7, 8}, {9, 10}, {11, 12}};
  c.edge_class = {kClassC, kClassC, kClassC, kClassW, kClassF, kClassC, kClassUndecided};
  c.edge_tri_offsets = {0, 0, 0, 0, 0, 0, 1, 1};
  c.edge_tri = {0};
  c.diel_edge = {{14, 15}, {13, 14}, {16, 17}};
  c.diel_class = {kClassDiel, kClassDiel, kClassDielUndecided};
  ChainSet chains;
  chains.chains = {HandChain(20, 4, false), HandChain(24, 4, true)};
  DeviceMetal metal;
  metal.exterior = {1};
  const std::vector<std::vector<ChainRun>> runs = {
      {{kItemLine, -1, 0.0, 2.0}, {kItemBent, 0, 2.0, 4.0}, {kItemLine, -1, 4.0, 10.0}},
      {{kItemBent, 0, -2.0, 2.0}, {kItemLine, -1, 2.0, 12.0}}};
  const ItemBuild b = BuildEdgeItems(c, chains, runs, metal);
  const ItemSet &it = b.items;
  // Ranks in (kind, key): LINE x 3, BENT x 2 (chain, run), END x 2 (node), C (smallest
  // node 0, then 5), F, W, DIEL.
  CHECK(it.kind == std::vector<std::uint8_t>{kItemLine, kItemLine, kItemLine, kItemBent,
                                             kItemBent, kItemEnd, kItemEnd, kItemC, kItemC,
                                             kItemF, kItemW, kItemDiel});
  CHECK(b.item_chain == std::vector<std::int32_t>{0, 0, 1, 0, 1, 0, 0, -1, -1, -1, -1, -1});
  CHECK(b.item_index == std::vector<std::int32_t>{0, 2, 1, 1, 0, 0, 1, -1, -1, -1, -1, -1});
  CHECK(b.exterior_subedges == 1);
  CHECK(b.undecided_subedges == 2);
  CHECK(it.plane_p0.size() == it.kind.size());
  CHECK(it.outer_class == std::vector<std::uint8_t>(it.kind.size(), kOuterNone));
  CHECK(std::isnan(it.plane_n[0][0]));
  // Every segment (item, A, B; a run's part with its kept arclength ends): the clipped kept
  // segments, a loop's run across its start in two parts ([12, 14], then [0, 2]).
  const double n = std::numeric_limits<double>::quiet_NaN();
  struct Seg
  {
    std::int32_t item;
    Point3 A, B;
    double u0, u1;
  };
  const std::vector<Seg> expected = {
      {0, {0, 0, 10}, {2, 0, 10}, 0, 2},   {1, {3, 1, 10}, {3, 4, 10}, 4, 7},
      {1, {3, 4, 10}, {0, 4, 10}, 7, 10},  {2, {2, 0, 20}, {3, 0, 20}, 2, 3},
      {2, {3, 0, 20}, {3, 4, 20}, 3, 7},   {2, {3, 4, 20}, {0, 4, 20}, 7, 10},
      {2, {0, 4, 20}, {0, 2, 20}, 10, 12}, {3, {2, 0, 10}, {3, 0, 10}, 2, 3},
      {3, {3, 0, 10}, {3, 1, 10}, 3, 4},   {4, {0, 2, 20}, {0, 0, 20}, 12, 14},
      {4, {0, 0, 20}, {2, 0, 20}, 0, 2},   {5, {0, 0, 10}, {0, 0, 10}, n, n},
      {6, {0, 4, 10}, {0, 4, 10}, n, n},   {7, c.node[1], c.node[2], n, n},
      {7, c.node[0], c.node[1], n, n},     {8, c.node[5], c.node[6], n, n},
      {9, c.node[7], c.node[8], n, n},     {10, c.node[3], c.node[4], n, n},
      {11, c.node[14], c.node[15], n, n},  {11, c.node[13], c.node[14], n, n}};
  REQUIRE(it.seg_item.size() == expected.size());
  REQUIRE(b.seg_u0.size() == expected.size());
  for (std::size_t i = 0; i < expected.size(); i++)
  {
    INFO("segment " << i);
    CHECK(it.seg_item[i] == expected[i].item);
    CHECK(it.seg_a[i] == expected[i].A);
    CHECK(it.seg_b[i] == expected[i].B);
    CHECK((std::isnan(expected[i].u0) ? std::isnan(b.seg_u0[i])
                                      : b.seg_u0[i] == expected[i].u0));
    CHECK((std::isnan(expected[i].u1) ? std::isnan(b.seg_u1[i])
                                      : b.seg_u1[i] == expected[i].u1));
  }
}

// THE TRUNC ITEMS (note 8.1, 12.7; P3B-R32 (1), erratum E9) of a hand classification in
// the box [0, 4]^3: an OPEN square of two triangles on x = 0 (one patch), an OTHER triangle
// beside it on that plane (its own patch), an OPEN triangle folded onto y = 0 (its own
// patch), an OPEN tilted pair on x + y = 4 off the box, and a two-sided triangle (none).
TEST_CASE("IdentificationV2 items: the TRUNC items of a hand classification",
          "[identificationv2][Serial]")
{
  EdgeClassification c;
  c.node = {{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 1.0, 1.0}, {0.0, 0.0, 1.0},
            {0.0, 2.0, 0.0}, {1.0, 0.0, 0.5}, {3.0, 1.0, 1.0}, {2.0, 2.0, 1.0},
            {2.0, 2.0, 2.0}, {3.0, 1.0, 2.0}, {1.0, 1.0, 1.0}, {2.0, 1.0, 1.0},
            {1.0, 2.0, 1.0}};
  c.triangle = {{0, 1, 2}, {0, 2, 3}, {1, 2, 4},   {0, 3, 5},
                {6, 7, 8}, {6, 8, 9}, {10, 11, 12}};
  c.triangle_kind = {kKindTruncation,
                     kKindTruncation,
                     kKindTruncation,
                     kKindTruncation,
                     kKindTruncation,
                     kKindTruncation,
                     0};
  c.edge = {{0, 2}, {0, 3}, {1, 2}, {6, 8}};
  c.edge_tri_offsets = {0, 2, 4, 6, 8};
  c.edge_tri = {0, 1, 1, 3, 0, 2, 4, 5};
  KeptDevice device;
  device.outer_class = {kOuterOpen, kOuterOpen, kOuterOther, kOuterOpen,
                        kOuterOpen, kOuterOpen, kOuterNone};
  DeviceMetal metal;
  metal.metal_kind.assign(7, 0);
  metal.exterior.assign(7, 0);
  ItemBuild b;
  AddFaceItems(b, c, ChainSet{}, metal, device, {0.0, 4.0, 0.0, 4.0, 0.0, 4.0}, 1e-6, 1.0);
  // Ranks by the patch's smallest sorted triple: the square, the fold, the OTHER triangle,
  // the tilted pair; each item's triangles in index order.
  const ItemSet &it = b.items;
  REQUIRE(it.kind == std::vector<std::uint8_t>(4, kItemTrunc));
  CHECK(it.outer_class ==
        std::vector<std::uint8_t>{kOuterOpen, kOuterOpen, kOuterOther, kOuterOpen});
  CHECK(it.tri_item == std::vector<std::int32_t>{0, 0, 1, 2, 3, 3});
  REQUIRE(it.tri.size() == 6);
  CHECK(it.tri[2] == std::array<double, 9>{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.5});
  CHECK(it.tri[3] == std::array<double, 9>{0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 2.0, 0.0});
  // On a box plane the outward axis and no flag; off the box the canonical sign (a tie of
  // |x| and |y|: x positive) and SIDE_UNREAD, counted.
  CHECK(it.flags == std::vector<std::uint8_t>{0, 0, 0, kItemSideUnread});
  CHECK(b.side_unread == 1);
  const double h = 1.0 / std::sqrt(2.0);
  CHECK(CloseTo(it.plane_n[0], {-1.0, 0.0, 0.0}));
  CHECK(CloseTo(it.plane_n[1], {0.0, -1.0, 0.0}));
  CHECK(CloseTo(it.plane_n[2], {-1.0, 0.0, 0.0}));
  CHECK(CloseTo(it.plane_n[3], {h, h, 0.0}));
  // The area centroids.
  CHECK(CloseTo(it.plane_p0[0], {0.0, 0.5, 0.5}));
  CHECK(CloseTo(it.plane_p0[1], {1.0 / 3.0, 0.0, 0.5}));
  CHECK(CloseTo(it.plane_p0[3], {2.5, 1.5, 1.5}));
}

// THE MFACE AND DFACE ITEMS (note 8.1; W-c2-6, W-c2-7) beside a hand chain (0, 0, 0) -
// (2, 0, 0), its metal on y > 0 (sheet z = 0), r_o = 1: chain metal = a film triangle on
// the sheet (coplanar: no item), a wall on y = -0.5 within r_o and its coplanar strip
// beyond r_o (one MFACE item), a wall on y = -2 (beyond r_o: none); P1's surface = the film
// and the near wall (P1's metal: left out), an interface triangle on z = -0.5 and an
// untagged face on x = 2.5 (a DFACE each).
TEST_CASE("IdentificationV2 items: the MFACE and DFACE items beside a hand chain",
          "[identificationv2][Serial]")
{
  EdgeClassification c;
  c.node = {{0.0, 0.0, 0.0},   {1.0, 0.0, 0.0},  {2.0, 0.0, 0.0},  {0.0, -0.5, 0.0},
            {2.0, -0.5, 0.0},  {2.0, -0.5, 1.0}, {0.0, -0.5, 1.0}, {2.0, -0.5, 3.0},
            {0.0, -0.5, 3.0},  {0.0, -2.0, 0.0}, {2.0, -2.0, 0.0}, {2.0, -2.0, 1.0},
            {1.0, 1.0, 0.0},   {0.0, 0.0, -0.5}, {2.0, 0.0, -0.5}, {1.0, 1.0, -0.5},
            {2.5, -0.5, -0.5}, {2.5, 0.5, -0.5}, {2.5, 0.0, 0.5}};
  c.triangle = {{0, 2, 12}, {3, 4, 5}, {3, 5, 6}, {5, 6, 7}, {6, 7, 8}, {9, 10, 11}};
  c.triangle_kind.assign(6, kKindMetal);
  c.edge = {{0, 1}, {1, 2}, {3, 5}, {5, 6}, {6, 7}};
  c.edge_tri_offsets = {0, 0, 0, 2, 4, 6};
  c.edge_tri = {1, 2, 2, 3, 3, 4};
  c.n_metal = {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}, {}, {}, {}};
  c.surface_triangle = {{0, 2, 12}, {3, 4, 5}, {3, 5, 6}, {13, 14, 15}, {16, 17, 18}};
  c.surface_edge = {{3, 5}};
  c.surface_edge_tri_offsets = {0, 2};
  c.surface_edge_tri = {1, 2};
  ChainSet chains;
  chains.chains = {HandChain(0, 3, false)};
  chains.chains[0].piece = {0, 1};
  DeviceMetal metal;
  metal.metal_kind.assign(6, 1);
  metal.exterior.assign(6, 0);
  KeptDevice device;
  device.outer_class.assign(6, kOuterNone);
  ItemBuild b;
  AddFaceItems(b, c, chains, metal, device, {-5.0, 5.0, -5.0, 5.0, -5.0, 5.0}, 1e-6, 1.0);
  const ItemSet &it = b.items;
  REQUIRE(it.kind == std::vector<std::uint8_t>{kItemMFace, kItemDFace, kItemDFace});
  CHECK(it.tri_item == std::vector<std::int32_t>{0, 0, 0, 0, 1, 2});
  REQUIRE(it.tri.size() == 6);
  CHECK(it.tri[3] == std::array<double, 9>{0.0, -0.5, 1.0, 2.0, -0.5, 3.0, 0.0, -0.5, 3.0});
  CHECK(it.tri[4] == std::array<double, 9>{0.0, 0.0, -0.5, 2.0, 0.0, -0.5, 1.0, 1.0, -0.5});
  CHECK(it.flags == std::vector<std::uint8_t>(3, 0));
  CHECK(it.outer_class == std::vector<std::uint8_t>(3, kOuterNone));
  CHECK(b.side_unread == 0);
  CHECK(CloseTo(it.plane_n[0], {0.0, 1.0, 0.0}));
  CHECK(CloseTo(it.plane_p0[0], {1.0, -0.5, 1.5}));
  CHECK(CloseTo(it.plane_n[1], {0.0, 0.0, 1.0}));
  CHECK(CloseTo(it.plane_p0[1], {1.0, 1.0 / 3.0, -0.5}));
  CHECK(CloseTo(it.plane_n[2], {1.0, 0.0, 0.0}));
  CHECK(CloseTo(it.plane_p0[2], {2.5, 0.0, -0.5 / 3.0}));
}

TEST_CASE("IdentificationV2 items: the facing planes beside a hand chain",
          "[identificationv2][Serial]")
{
  // The chain (0, 0, 0) -> (2, 0, 0), metal +y (its sheet normal +z); metal triangles at
  // z = 0.5 (parallel; again as an exterior face), sloped, coplanar, at z = 2 (beyond
  // a_drive); surface triangles: the parallel metal one and one at z = -0.5 (a DFACE).
  EdgeClassification c;
  c.node = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {2.0, 0.0, 0.0},  {0.0, 0.0, 0.5},
            {2.0, 0.0, 0.5}, {1.0, 1.0, 0.5}, {0.0, 0.0, -0.5}, {2.0, 0.0, 0.4},
            {0.0, 1.0, 0.0}, {2.0, 1.0, 0.0}, {1.0, 2.0, 0.0},  {0.0, 0.0, 2.0},
            {2.0, 0.0, 2.0}, {1.0, 1.0, 2.0}, {2.0, 0.0, -0.5}, {1.0, -1.0, -0.5}};
  c.triangle = {{3, 4, 5}, {3, 4, 5}, {6, 7, 5}, {8, 9, 10}, {11, 12, 13}};
  c.triangle_kind.assign(5, kKindMetal);
  c.surface_triangle = {{3, 4, 5}, {6, 14, 15}};
  c.n_metal = {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};
  ChainSet chains;
  chains.chains = {HandChain(0, 3, false)};
  chains.chains[0].piece = {0, 1};
  DeviceMetal metal;
  metal.metal_kind.assign(5, 1);
  metal.exterior = {0, 1, 0, 0, 0};
  const FacingTriangles f = FacingFaces(c, metal, GammaPieces(c, chains), 1e-6, 1.0);
  REQUIRE(f.kind == std::vector<std::uint8_t>{kItemMFace, kItemDFace});
  CHECK(f.tri[0] == std::array<Point3, 3>{c.node[3], c.node[4], c.node[5]});
  CHECK(f.tri[1] == std::array<Point3, 3>{c.node[6], c.node[14], c.node[15]});
  CHECK(FacingFaces(c, metal, GammaPieces(c, chains), 1e-6, 0.4).tri.empty());
}

namespace
{

// THE SHARED METAL FIXTURE (P3b design note 5.5; test/data/identificationv2/metal/).
fs::path FixtureDir(const std::string &name)
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

json ReadJson(const fs::path &path)
{
  std::ifstream in(path);
  return json::parse(in);
}

// The face items from item first on: a TRUNC item whose triangles all lie on one box plane
// takes that plane's outward axis, unflagged; one off the box is flagged SIDE_UNREAD and
// counted (P3B-R32 (1)); adds the items per kind to met; returns the flagged ones.
std::int64_t FixtureTruncPlanes(const ItemBuild &f, std::size_t first,
                                const std::array<double, 6> &box,
                                std::array<std::int64_t, 10> &met)
{
  std::int64_t unread = 0;
  for (std::size_t i = first; i < f.items.kind.size(); i++)
  {
    met[f.items.kind[i]]++;
    int plane = -1;
    for (int p = 0; p < 6 && f.items.kind[i] == kItemTrunc; p++)
    {
      bool on = true;
      for (std::size_t j = 0; j < f.items.tri.size(); j++)
      {
        for (int k = 0; k < 3 && f.items.tri_item[j] == static_cast<std::int32_t>(i); k++)
        {
          on = on && f.items.tri[j][3 * k + p / 2] == box[p];
        }
      }
      plane = on ? p : plane;
    }
    if (f.items.kind[i] == kItemTrunc && plane >= 0)
    {
      std::array<double, 3> outward{0.0, 0.0, 0.0};
      outward[plane / 2] = (plane % 2) ? 1.0 : -1.0;
      CHECK(f.items.plane_n[i] == outward);
      CHECK(f.items.flags[i] == 0);
    }
    else if (f.items.kind[i] == kItemTrunc)
    {
      CHECK(f.items.flags[i] == kItemSideUnread);
      unread++;
    }
    else
    {
      CHECK(f.items.flags[i] == 0);
    }
  }
  CHECK(f.side_unread == unread);
  return unread;
}

// One accepted case of the fixture on the product's path (P1's edge stage on one process at
// R = 0.1, the device's metal) with one LINE run over each chain: the edge items against
// the kept polylines and the walk's components, then the face items (tau = 1e-3 R, r_o =
// sqrt 2 R) against the outer faces; adds the items met per kind to met and returns the
// TRUNC items off the box.
// What a fixture case's items hand to K3 and K5: the pieces, the items with their faces and
// the right-angle ends, at the scale R (0.1 unless a test asks for another).
struct FixtureBuilt
{
  std::vector<GammaPiece> pieces;
  ItemBuild build;
  std::vector<std::array<std::int32_t, 2>> ends;
};

std::int64_t FixtureItems(const std::string &name, std::array<std::int64_t, 10> &met,
                          FixtureBuilt *out = nullptr, double R = 0.1)
{
  INFO("case " << name);
  const json expected = ReadJson(FixtureDir(name) / "expected.json");
  const json config = ReadJson(FixtureDir(name) / "config.json");
  IoData iodata(Units(1.0, 1.0));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    iodata.domains.materials.emplace_back().attributes =
        material["Attributes"].get<std::vector<int>>();
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  mfem::Mesh serial((FixtureDir(name) / "mesh.msh2").string());
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  const EdgeStageResult stage = RunEdgeStage(iodata, mesh, 0.1);
  const auto &n = expected["block"];
  const std::array<double, 6> box = {0.0, n[0].get<double>(), 0.0, n[1].get<double>(),
                                     0.0, n[2].get<double>()};
  const EdgeClassification &ec = stage.classification;
  const ChainSet &chains = stage.chains;
  const DeviceMetal metal =
      BuildDeviceMetal(ec, chains, ReadBoundaryMaterials(iodata), box);
  std::vector<std::vector<ChainRun>> runs;
  for (const EdgeChain &chain : chains.chains)
  {
    runs.push_back({{kItemLine, -1, 0.0, KeptPolylineOf(ec, chain).s.back()}});
  }
  const ItemBuild b = BuildEdgeItems(ec, chains, runs, metal);
  // LINE: item c holds chain c's kept segments whole, with their kept arclengths.
  std::size_t id = 0, seg = 0;
  for (const EdgeChain &chain : chains.chains)
  {
    const KeptPolyline kp = KeptPolylineOf(ec, chain);
    REQUIRE(b.items.kind.at(id) == kItemLine);
    CHECK(b.item_chain[id] == static_cast<std::int32_t>(id));
    for (std::size_t k = 0; k < kp.length.size(); k++, seg++)
    {
      REQUIRE(seg < b.items.seg_item.size());
      CHECK(b.items.seg_item[seg] == static_cast<std::int32_t>(id));
      CHECK(b.items.seg_a[seg] == kp.x[k]);
      CHECK(b.items.seg_b[seg] == kp.x[(k + 1) % kp.x.size()]);
      CHECK(b.seg_u0[seg] == kp.s[k]);
      CHECK(b.seg_u1[seg] == kp.s[k + 1]);
    }
    id++;
  }
  met[kItemLine] += static_cast<std::int64_t>(id);
  // END: each open chain's two ends, by (welded node, chain, end), a point each.
  std::vector<std::array<std::int64_t, 3>> ends;
  for (std::size_t c = 0; c < chains.chains.size(); c++)
  {
    const EdgeChain &chain = chains.chains[c];
    if (!chain.loop)
    {
      ends.push_back({chain.node[chain.kept.front()], static_cast<std::int64_t>(c), 0});
      ends.push_back({chain.node[chain.kept.back()], static_cast<std::int64_t>(c), 1});
    }
  }
  std::sort(ends.begin(), ends.end());
  for (const auto &[v, c, end] : ends)
  {
    REQUIRE(b.items.kind.at(id) == kItemEnd);
    CHECK(b.item_chain[id] == c);
    CHECK(b.item_index[id] == end);
    CHECK(b.items.seg_item.at(seg) == static_cast<std::int32_t>(id));
    CHECK(b.items.seg_a[seg] == ec.node[v]);
    CHECK(b.items.seg_b[seg] == ec.node[v]);
    id++, seg++;
  }
  met[kItemEnd] += static_cast<std::int64_t>(ends.size());
  // C, F, W: the class's sub-edges that no exterior face bounds; DIEL: P1's DIEL edges.
  std::int64_t exterior = 0;
  for (const auto &[cls, kind] : std::vector<std::pair<std::int8_t, std::uint8_t>>{
           {kClassC, kItemC}, {kClassF, kItemF}, {kClassW, kItemW}})
  {
    std::vector<std::array<std::int64_t, 2>> edges;
    for (std::size_t e = 0; e < ec.edge.size(); e++)
    {
      bool bounded = false;
      for (auto i = ec.edge_tri_offsets[e]; i < ec.edge_tri_offsets[e + 1]; i++)
      {
        bounded = bounded || metal.exterior[ec.edge_tri[i]];
      }
      if (ec.edge_class[e] == cls && bounded)
      {
        exterior++;
      }
      else if (ec.edge_class[e] == cls)
      {
        edges.push_back(ec.edge[e]);
      }
    }
    const std::size_t next = CheckComponents(b, id, kind, edges, ec.node);
    met[kind] += static_cast<std::int64_t>(next - id);
    id = next;
  }
  std::vector<std::array<std::int64_t, 2>> diel;
  std::int64_t undecided = 0;
  for (std::size_t e = 0; e < ec.diel_edge.size(); e++)
  {
    if (ec.diel_class[e] == kClassDiel)
    {
      diel.push_back(ec.diel_edge[e]);
    }
    undecided += (ec.diel_class[e] == kClassDielUndecided);
  }
  for (const std::int8_t cls : ec.edge_class)
  {
    undecided += (cls == kClassUndecided);
  }
  const std::size_t next = CheckComponents(b, id, kItemDiel, diel, ec.node);
  met[kItemDiel] += static_cast<std::int64_t>(next - id);
  CHECK(next == b.items.kind.size());
  CHECK(b.exterior_subedges == exterior);
  CHECK(b.undecided_subedges == undecided);
  // THE FACE ITEMS (P3B-R32 (1)): every outer face in exactly one TRUNC item, of its class.
  const KeptDevice device =
      BuildKeptDevice(ec, metal, ReadOuterClasses(iodata),
                      std::vector<std::int32_t>(ec.triangle.size(), -1));
  ItemBuild f = b;
  AddFaceItems(f, ec, chains, metal, device, box, 1e-3 * R, std::sqrt(2.0) * R);
  std::map<std::array<double, 9>, std::vector<std::int32_t>> trunc;
  for (std::size_t i = 0; i < f.items.tri.size(); i++)
  {
    if (f.items.kind.at(f.items.tri_item[i]) == kItemTrunc)
    {
      trunc[f.items.tri[i]].push_back(f.items.tri_item[i]);
    }
  }
  std::size_t outer = 0;
  for (std::size_t t = 0; t < ec.triangle.size(); t++)
  {
    const auto &v = ec.triangle[t];
    const auto found = trunc.find({ec.node[v[0]][0], ec.node[v[0]][1], ec.node[v[0]][2],
                                   ec.node[v[1]][0], ec.node[v[1]][1], ec.node[v[1]][2],
                                   ec.node[v[2]][0], ec.node[v[2]][1], ec.node[v[2]][2]});
    outer += (device.outer_class[t] != kOuterNone);
    CHECK((found != trunc.end()) == (device.outer_class[t] != kOuterNone));
    if (found != trunc.end())
    {
      REQUIRE(found->second.size() == 1);
      CHECK(f.items.outer_class[found->second[0]] == device.outer_class[t]);
    }
  }
  CHECK(trunc.size() == outer);
  if (out != nullptr)
  {
    *out = {GammaPieces(ec, chains), f,
            RightAngleEnds(f, ec, chains, 1e-3 * R, (1.0 + std::sqrt(2.0)) * R)};
  }
  return FixtureTruncPlanes(f, b.items.kind.size(), box, met);
}

}  // namespace

TEST_CASE("IdentificationV2 items: the edge and face items on the shared metal fixture",
          "[identificationv2][Serial]")
{
  // Every case that the device's metal accepts (a refused one stops before the items);
  // M16's chamfer is the one outer face off the box (one TRUNC patch flagged SIDE_UNREAD).
  std::array<std::int64_t, 10> met{};
  int cases = 0;
  for (const char *name :
       {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
        "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
        "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    CHECK(FixtureItems(name, met) == (std::string(name) == "M16" ? 1 : 0));
    cases++;
  }
  CHECK(cases >= 13);
  INFO("items met per kind: LINE "
       << met[kItemLine] << ", END " << met[kItemEnd] << ", C " << met[kItemC] << ", F "
       << met[kItemF] << ", W " << met[kItemW] << ", DIEL " << met[kItemDiel] << ", TRUNC "
       << met[kItemTrunc] << ", MFACE " << met[kItemMFace] << ", DFACE "
       << met[kItemDFace]);
  CHECK(met[kItemLine] > 0);
  CHECK(met[kItemEnd] + met[kItemC] + met[kItemW] + met[kItemDiel] > 0);
  CHECK(met[kItemTrunc] > 0);
}

namespace
{

// THE ORACLE OF K3'S CLOSED FORMS (independent of the product's algebra): the distance from
// x to the segment [a, b] and to the triangle t (to its plane where the foot's barycentric
// coordinates are all >= 0, else to its nearest edge).
double OracleSegment(const Point3 &x, const Point3 &a, const Point3 &b)
{
  const Point3 d = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
  const double dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
  double f = 0.0;
  if (dd > 0.0)
  {
    f = ((x[0] - a[0]) * d[0] + (x[1] - a[1]) * d[1] + (x[2] - a[2]) * d[2]) / dd;
    f = std::min(1.0, std::max(0.0, f));
  }
  const Point3 y = {a[0] + f * d[0] - x[0], a[1] + f * d[1] - x[1], a[2] + f * d[2] - x[2]};
  return std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
}

double OracleTriangle(const Point3 &x, const std::array<Point3, 3> &t)
{
  const auto dot = [](const Point3 &p, const Point3 &q)
  { return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]; };
  const Point3 e1 = {t[1][0] - t[0][0], t[1][1] - t[0][1], t[1][2] - t[0][2]};
  const Point3 e2 = {t[2][0] - t[0][0], t[2][1] - t[0][1], t[2][2] - t[0][2]};
  const Point3 w = {x[0] - t[0][0], x[1] - t[0][1], x[2] - t[0][2]};
  const double d11 = dot(e1, e1), d12 = dot(e1, e2), d22 = dot(e2, e2);
  const double det = d11 * d22 - d12 * d12;
  double edge = std::min({OracleSegment(x, t[0], t[1]), OracleSegment(x, t[1], t[2]),
                          OracleSegment(x, t[2], t[0])});
  if (det > 1e-14 * d11 * d22)
  {
    const double v = (d22 * dot(w, e1) - d12 * dot(w, e2)) / det;
    const double ww = (d11 * dot(w, e2) - d12 * dot(w, e1)) / det;
    const Point3 y = {w[0] - v * e1[0] - ww * e2[0], w[1] - v * e1[1] - ww * e2[1],
                      w[2] - v * e1[2] - ww * e2[2]};
    edge = (v >= 0.0 && ww >= 0.0 && v + ww <= 1.0) ? std::min(edge, std::sqrt(dot(y, y)))
                                                    : edge;
  }
  return edge;
}

// {s in [0, L] : dist(s) < r} for a convex dist (base 13's bracket [intervals.py:78-111]: a
// golden-section minimum, then a bisection on each side, 100 steps each): {lo, hi, the
// least distance found}; {inf, -inf, ...} when no s is nearer than r.
template <typename Dist>
std::array<double, 3> OracleInterval(const Dist &dist, double L, double r)
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  const double g = (std::sqrt(5.0) - 1.0) / 2.0;
  double a = 0.0, b = L, x1 = b - g * (b - a), x2 = a + g * (b - a);
  double f1 = dist(x1), f2 = dist(x2);
  for (int i = 0; i < 100; i++)
  {
    if (f1 < f2)
    {
      b = x2, x2 = x1, f2 = f1, x1 = b - g * (b - a), f1 = dist(x1);
    }
    else
    {
      a = x1, x1 = x2, f1 = f2, x2 = a + g * (b - a), f2 = dist(x2);
    }
  }
  const double m = 0.5 * (a + b), dmin = std::min({dist(m), dist(0.0), dist(L)});
  const double sm = (dist(0.0) < r) ? 0.0 : ((dist(L) < r) ? L : m);
  if (!(dist(sm) < r))
  {
    return {inf, -inf, dmin};
  }
  std::array<double, 3> out = {sm, sm, dmin};
  for (int side = 0; side < 2; side++)
  {
    double in = sm, outp = side ? L : 0.0;
    for (int i = 0; i < 100 && dist(outp) >= r; i++)
    {
      const double mid = 0.5 * (in + outp);
      (dist(mid) < r ? in : outp) = mid;
    }
    out[side] = (dist(outp) < r) ? outp : in;
  }
  return out;
}

// The point p + s u.
Point3 OnLine(const Point3 &p, const Point3 &u, double s)
{
  return {p[0] + s * u[0], p[1] + s * u[1], p[2] + s * u[2]};
}

// Whether a closed-form interval c equals the oracle's o (both empty, or both ends within
// 1e-9); a case within 1e-5 r of a tangency (the least distance near r) is not compared
// and counted in tangent.
bool SameInterval(const std::array<double, 2> &c, const std::array<double, 3> &o, double r,
                  std::int64_t &tangent)
{
  if (std::abs(o[2] - r) <= 1e-5 * r)
  {
    tangent++;
    return true;
  }
  if (!(o[1] > o[0]) || !(c[1] > c[0]))
  {
    return !(o[1] > o[0]) && !(c[1] > c[0]);
  }
  return std::abs(c[0] - o[0]) <= 1e-9 && std::abs(c[1] - o[1]) <= 1e-9;
}

}  // namespace

TEST_CASE("IdentificationV2 items: the closed-form intervals against a bisection oracle",
          "[identificationv2][Serial]")
{
  // Seeded lines, segments (a point one draw in eight), triangles (a degenerate one draw in
  // eight) and radii; every pair against the oracle.
  // tau_id = 4096 eps (max |x| + R) with |x| < 3 here.
  constexpr double kTauId = 4096.0 * std::numeric_limits<double>::epsilon() * 4.0;
  std::mt19937_64 rng(20261203);
  std::uniform_real_distribution<double> unit(-1.0, 1.0), len(0.5, 3.0), rad(0.2, 1.5);
  const auto point = [&](double scale) -> Point3
  { return {scale * unit(rng), scale * unit(rng), scale * unit(rng)}; };
  std::int64_t tangent = 0, met_seg = 0, met_tri = 0, n = 4000;
  for (std::int64_t i = 0; i < n; i++)
  {
    const Point3 p = point(1.0), w = point(1.0);
    const double nw = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    const Point3 u = {w[0] / nw, w[1] / nw, w[2] / nw};
    const double L = len(rng), r = rad(rng);
    const Point3 A = point(1.5), B = (i % 8 == 0) ? A : point(1.5);
    Point3 C = point(1.5);
    C = (i % 8 == 1) ? Point3{2.0 * B[0] - A[0], 2.0 * B[1] - A[1], 2.0 * B[2] - A[2]} : C;
    const std::array<Point3, 3> t = {A, B, C};
    const auto cs = CapsuleInterval(p, u, L, A, B, r);
    const auto os = OracleInterval([&](double s)
                                   { return OracleSegment(OnLine(p, u, s), A, B); }, L, r);
    const auto ct = TriangleInterval(p, u, L, t, r, kTauId);
    const auto ot =
        OracleInterval([&](double s) { return OracleTriangle(OnLine(p, u, s), t); }, L, r);
    INFO("draw " << i << ": capsule " << cs[0] << ", " << cs[1] << " oracle " << os[0]
                 << ", " << os[1] << ", least " << os[2] << "; triangle " << ct[0] << ", "
                 << ct[1] << " oracle " << ot[0] << ", " << ot[1] << ", least " << ot[2]
                 << "; r " << r);
    CHECK(SameInterval(cs, os, r, tangent));
    CHECK(SameInterval(ct, ot, r, tangent));
    met_seg += (cs[1] > cs[0]);
    met_tri += (ct[1] > ct[0]);
  }
  INFO("non-empty: segments " << met_seg << ", triangles " << met_tri << "; tangent "
                              << tangent);
  CHECK(met_seg > n / 4);
  CHECK(met_tri > n / 4);
  CHECK(tangent < n / 100);
}

TEST_CASE("IdentificationV2 items: the closed-form intervals of hand cases",
          "[identificationv2][Serial]")
{
  // The piece from the origin along x, length 10; each answer by hand.
  const Point3 p = {0.0, 0.0, 0.0}, u = {1.0, 0.0, 0.0};
  const auto near = [](const std::array<double, 2> &c, double lo, double hi)
  { return std::abs(c[0] - lo) <= 1e-13 && std::abs(c[1] - hi) <= 1e-13; };
  const double s3 = std::sqrt(3.0);
  // A parallel segment at distance 1, r = 2: the cylinder and its two end spheres.
  CHECK(near(CapsuleInterval(p, u, 10.0, {2.0, 1.0, 0.0}, {5.0, 1.0, 0.0}, 2.0), 2.0 - s3,
             5.0 + s3));
  // A point at distance 1.5 from x = 3, r = 2.5; clipped at 0 when the sphere passes it.
  CHECK(near(CapsuleInterval(p, u, 10.0, {3.0, 0.0, 1.5}, {3.0, 0.0, 1.5}, 2.5), 1.0, 5.0));
  CHECK(near(CapsuleInterval(p, u, 10.0, {1.0, 0.0, 1.5}, {1.0, 0.0, 1.5}, 2.5), 0.0, 3.0));
  // A segment 5 away: empty.
  const auto far = CapsuleInterval(p, u, 10.0, {2.0, 5.0, 0.0}, {4.0, 5.0, 0.0}, 2.0);
  CHECK(!(far[1] > far[0]));
  // A triangle 1 above the line, r = 2: its x = 4 edge before, the prism over [4, 5.5],
  // its hypotenuse from (6, -1) to (4, 3) after: [4 - sqrt 3, (22 + sqrt 60) / 4].
  CHECK(near(TriangleInterval(p, u, 10.0,
                              {{{4.0, -1.0, 1.0}, {6.0, -1.0, 1.0}, {4.0, 3.0, 1.0}}}, 2.0,
                              1e-12),
             4.0 - s3, (22.0 + std::sqrt(60.0)) / 4.0));
  // A triangle in the line's plane, r = 0.5: [2 - 0.5, 2.5 + sqrt 5 / 4].
  CHECK(near(TriangleInterval(p, u, 10.0,
                              {{{2.0, -1.0, 0.0}, {3.0, 1.0, 0.0}, {2.0, 1.0, 0.0}}}, 0.5,
                              1e-12),
             1.5, 2.5 + std::sqrt(5.0) / 4.0));
  // A degenerate triangle (collinear vertices) = the capsule of its two extreme vertices.
  CHECK(near(TriangleInterval(p, u, 10.0,
                              {{{1.0, 1.0, 0.0}, {2.0, 1.0, 0.0}, {3.0, 1.0, 0.0}}}, 2.0,
                              1e-12),
             0.0, 3.0 + s3));
}

TEST_CASE("IdentificationV2 items: the context intervals of hand items (reaches, rims, "
          "facing planes)",
          "[identificationv2][Serial]")
{
  // R = 1: r_o = sqrt 2, D = 1 + sqrt 2. Piece 0 from the origin along x (length 4, sheet
  // z = 0), piece 1 the same 100 along x.
  const double r_o = std::sqrt(2.0), D = 1.0 + r_o, tau = 1e-3;
  std::vector<GammaPiece> pieces(2);
  for (int i = 0; i < 2; i++)
  {
    pieces[i] = {0,
                 i,
                 4.0 * i,
                 4.0,
                 {100.0 * i, 0.0, 0.0},
                 {100.0 * i + 4.0, 0.0, 0.0},
                 {1.0, 0.0, 0.0},
                 {0.0, 0.0, 1.0}};
  }
  ItemSet items;
  items.kind = {kItemLine,  kItemDiel,  kItemDiel,  kItemC,    kItemTrunc,
                kItemMFace, kItemMFace, kItemDFace, kItemMFace};
  // Segments: a LINE 2.2 away (and its second segment 1 from piece 1), a DIEL rim 0.5 away,
  // a vertical DIEL segment 0.5 away, a C segment 5 away.
  items.seg_a = {{1.5, 2.2, 0.0},
                 {1.0, 0.5, 0.0},
                 {1.0, 0.5, 0.0},
                 {0.0, 5.0, 0.0},
                 {101.0, 1.0, 0.0}};
  items.seg_b = {{2.0, 2.2, 0.0},
                 {3.0, 0.5, 0.0},
                 {1.0, 0.5, 1.0},
                 {4.0, 5.0, 0.0},
                 {102.0, 1.0, 0.0}};
  items.seg_item = {0, 1, 2, 3, 0};
  // Triangles: a TRUNC on x = 5, an MFACE wall at y = -1, an MFACE on the sheet, a DFACE
  // parallel at z = 0.5, an MFACE wall at y = -2 (within D, beyond r_o).
  items.tri = {{5.0, -1.0, -1.0, 5.0, 1.0, -1.0, 5.0, 0.0, 1.0},
               {1.0, -1.0, -0.5, 3.0, -1.0, -0.5, 2.0, -1.0, 0.5},
               {1.0, 0.5, 0.0, 2.0, 0.5, 0.0, 1.5, 1.0, 0.0},
               {1.0, -0.5, 0.5, 3.0, -0.5, 0.5, 2.0, 0.5, 0.5},
               {1.0, -2.0, -0.5, 3.0, -2.0, -0.5, 2.0, -2.0, 0.5}};
  items.tri_item = {4, 5, 6, 7, 8};
  const ContextIntervals iv = BuildContextIntervals(pieces, items, 1e-12, tau, D, r_o);
  const auto rows = [](const PartIntervals &v)
  {
    std::vector<std::array<double, 4>> out;
    for (std::size_t j = 0; j < v.piece.size(); j++)
    {
      out.push_back({static_cast<double>(v.piece[j]), static_cast<double>(v.part[j]),
                     v.lo[j], v.hi[j]});
    }
    return out;
  };
  const auto same = [](const std::vector<std::array<double, 4>> &got,
                       const std::vector<std::array<double, 4>> &want)
  {
    bool ok = got.size() == want.size();
    for (std::size_t j = 0; ok && j < got.size(); j++)
    {
      ok = got[j][0] == want[j][0] && got[j][1] == want[j][1] &&
           std::abs(got[j][2] - want[j][2]) <= 1e-13 &&
           std::abs(got[j][3] - want[j][3]) <= 1e-13;
    }
    return ok;
  };
  // (piece, segment): the LINE, the vertical DIEL (the rim left out), the LINE's second
  // segment on piece 1 (whole); the C segment beyond D none.
  CHECK(same(rows(iv.segment), {{0, 0, 1.5 - std::sqrt(D * D - 2.2 * 2.2),
                                 2.0 + std::sqrt(D * D - 2.2 * 2.2)},
                                {0, 2, 0.0, 1.0 + std::sqrt(D * D - 0.25)},
                                {1, 4, 0.0, 4.0}}));
  // (piece, triangle): the TRUNC at reach D, the y = -1 wall at reach r_o; the sheet's own
  // triangle (coplanar) and the z = 0.5 one (parallel) left out; the y = -2 wall none.
  CHECK(same(rows(iv.triangle),
             {{0, 0, 5.0 - D, 4.0}, {0, 1, 1.0 - std::sqrt(0.75), 3.0 + std::sqrt(0.75)}}));
  CHECK(iv.rims == 1);
  CHECK(iv.face_coplanar == 1);
  CHECK(iv.face_parallel == 1);
}

namespace
{

// K3 on one fixture case against every (piece, part) pair by the oracle, the rim and the
// facing-plane tests written here from base 13's words [intervals.py:121-148]: the rows
// differing (0 expected), the rows met in met (segments, triangles) and the pairs at a
// tangency (not compared) in tangent.
std::int64_t FixtureIntervals(const std::vector<GammaPiece> &pieces, const ItemSet &items,
                              double R, std::array<std::int64_t, 2> &met,
                              std::int64_t &tangent)
{
  const double r_o = std::sqrt(2.0) * R, D = R + r_o, tau = 1e-3 * R;
  double extent = 0.0;
  for (const auto &v : items.tri)
  {
    for (double x : v)
    {
      extent = std::max(extent, std::abs(x));
    }
  }
  const double tau_id = 4096.0 * std::numeric_limits<double>::epsilon() * (extent + R);
  const ContextIntervals iv = BuildContextIntervals(pieces, items, tau_id, tau, D, r_o);
  std::map<std::array<std::int64_t, 3>, std::array<double, 2>> got;
  for (std::size_t j = 0; j < iv.segment.piece.size(); j++)
  {
    got[{0, iv.segment.piece[j], iv.segment.part[j]}] = {iv.segment.lo[j],
                                                         iv.segment.hi[j]};
  }
  for (std::size_t j = 0; j < iv.triangle.piece.size(); j++)
  {
    got[{1, iv.triangle.piece[j], iv.triangle.part[j]}] = {iv.triangle.lo[j],
                                                           iv.triangle.hi[j]};
  }
  met[0] += static_cast<std::int64_t>(iv.segment.piece.size());
  met[1] += static_cast<std::int64_t>(iv.triangle.piece.size());
  std::int64_t differ = 0, rims = 0, coplanar = 0, parallel = 0;
  // One pair: the oracle's interval at reach r unless left out; a difference counted.
  const auto pair = [&](int kind, std::size_t i, std::size_t q,
                        const std::array<double, 3> &o, double r, bool left_out)
  {
    const auto it =
        got.find({kind, static_cast<std::int64_t>(i), static_cast<std::int64_t>(q)});
    const std::array<double, 2> c =
        (it == got.end()) ? std::array<double, 2>{1.0, 0.0} : it->second;
    const std::array<double, 3> want = left_out ? std::array<double, 3>{1.0, 0.0, o[2]} : o;
    differ += !SameInterval(c, want, r, tangent);
  };
  for (std::size_t i = 0; i < pieces.size(); i++)
  {
    const GammaPiece &g = pieces[i];
    const auto perp = [&](const Point3 &x)
    {
      const double a =
          (x[0] - g.p[0]) * g.u[0] + (x[1] - g.p[1]) * g.u[1] + (x[2] - g.p[2]) * g.u[2];
      return Point3{x[0] - g.p[0] - a * g.u[0], x[1] - g.p[1] - a * g.u[1],
                    x[2] - g.p[2] - a * g.u[2]};
    };
    for (std::size_t q = 0; q < items.seg_item.size(); q++)
    {
      const Point3 &A = items.seg_a[q], &B = items.seg_b[q], wa = perp(A), wb = perp(B);
      const auto o = OracleInterval(
          [&](double s) { return OracleSegment(OnLine(g.p, g.u, s), A, B); }, g.L, D);
      const bool rim = items.kind[items.seg_item[q]] == kItemDiel &&
                       std::hypot(wa[0] - wb[0], wa[1] - wb[1], wa[2] - wb[2]) <= tau;
      rims += rim && o[1] > o[0];
      pair(0, i, q, o, D, rim);
    }
    for (std::size_t q = 0; q < items.tri_item.size(); q++)
    {
      const auto &v = items.tri[q];
      const std::array<Point3, 3> t = {Point3{v[0], v[1], v[2]}, Point3{v[3], v[4], v[5]},
                                       Point3{v[6], v[7], v[8]}};
      const std::uint8_t kind = items.kind[items.tri_item[q]];
      const bool face = kind == kItemMFace || kind == kItemDFace;
      const double r = face ? r_o : D;
      const auto o = OracleInterval(
          [&](double s) { return OracleTriangle(OnLine(g.p, g.u, s), t); }, g.L, r);
      std::array<double, 3> h;
      for (int k = 0; k < 3; k++)
      {
        h[k] = (t[k][0] - g.p[0]) * g.nz[0] + (t[k][1] - g.p[1]) * g.nz[1] +
               (t[k][2] - g.p[2]) * g.nz[2];
      }
      const bool cop =
          face && std::max({std::abs(h[0]), std::abs(h[1]), std::abs(h[2])}) <= tau;
      const bool par = face && !cop &&
                       std::max({h[0], h[1], h[2]}) - std::min({h[0], h[1], h[2]}) <= tau;
      coplanar += cop && o[1] > o[0];
      parallel += par && o[1] > o[0];
      pair(1, i, q, o, r, cop || par);
    }
  }
  CHECK(rims == iv.rims);
  CHECK(coplanar == iv.face_coplanar);
  CHECK(parallel == iv.face_parallel);
  return differ;
}

}  // namespace

TEST_CASE("IdentificationV2 items: the context intervals on the shared metal fixture",
          "[identificationv2][Serial]")
{
  // Every accepted case: K3's rows against every (piece, part) pair by the oracle.
  std::array<std::int64_t, 10> items_met{};
  std::array<std::int64_t, 2> met{};
  std::int64_t tangent = 0;
  int cases = 0;
  for (const char *name :
       {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
        "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
        "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    // At R = 0.1 and at 0.5 (the walls and the faces then within reach of the films).
    for (const double R : {0.1, 0.5})
    {
      FixtureBuilt built;
      FixtureItems(name, items_met, &built, R);
      INFO("case " << name << " at R = " << R);
      CHECK(FixtureIntervals(built.pieces, built.build.items, R, met, tangent) == 0);
    }
    cases++;
  }
  INFO("rows met: segments " << met[0] << ", triangles " << met[1] << "; tangent "
                             << tangent);
  CHECK(cases >= 13);
  CHECK(met[0] > 0);
  CHECK(met[1] > 0);
}

namespace
{

// THE IMAGE SCENE (R = 1): chain 0 from (0, 0, 0) to (3, 0, 0), its last END on the wall x
// = 3 at a right angle; chain 1 from (0, 1, 0) to (2, 1, 0), along the wall's normal, short
// of it; a C segment on the wall. Items: 0 LINE (chain 0), 1 LINE (chain 1), 2-5 the ENDs
// (chain 0's first, last; chain 1's), 6 the C, TRUNC 7 OPEN on x = 3, 8 OPEN on x = 3 far
// above (one plane with 7), 9 OTHER on x = 3 far aside, 10 CONDUCTOR on y = -1.
struct ImageScene
{
  EdgeClassification classification;
  ChainSet chains;
  ItemBuild build;
  std::vector<GammaPiece> pieces;
};

ImageScene MakeImageScene()
{
  ImageScene s;
  s.classification.node = {
      {0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {2.0, 1.0, 0.0}};
  s.chains.chains = {HandChain(0, 2, false), HandChain(2, 2, false)};
  ItemSet &it = s.build.items;
  it.kind = {kItemLine, kItemLine,  kItemEnd,   kItemEnd,   kItemEnd,  kItemEnd,
             kItemC,    kItemTrunc, kItemTrunc, kItemTrunc, kItemTrunc};
  s.build.item_chain = {0, 1, 0, 0, 1, 1, -1, -1, -1, -1, -1};
  s.build.item_index = {0, 0, 0, 1, 0, 1, -1, -1, -1, -1, -1};
  const std::vector<Point3> &x = s.classification.node;
  it.seg_a = {x[0], x[2], x[0], x[1], x[2], x[3], {3.0, -0.5, -0.5}};
  it.seg_b = {x[1], x[3], x[0], x[1], x[2], x[3], {3.0, -0.5, 0.5}};
  it.seg_item = {0, 1, 2, 3, 4, 5, 6};
  it.tri = {{3.0, -5.0, -5.0, 3.0, 5.0, -5.0, 3.0, 0.0, 5.0},
            {3.0, -5.0, 6.0, 3.0, 5.0, 6.0, 3.0, 0.0, 8.0},
            {3.0, 6.0, -1.0, 3.0, 8.0, -1.0, 3.0, 7.0, 1.0},
            {-5.0, -1.0, -5.0, 5.0, -1.0, -5.0, 0.0, -1.0, 5.0}};
  it.tri_item = {7, 8, 9, 10};
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  it.plane_p0.assign(7, {nan, nan, nan});
  it.plane_n.assign(7, {nan, nan, nan});
  for (const auto &v : it.tri)
  {
    it.plane_p0.push_back({(v[0] + v[3] + v[6]) / 3.0, (v[1] + v[4] + v[7]) / 3.0,
                           (v[2] + v[5] + v[8]) / 3.0});
  }
  it.plane_n.insert(it.plane_n.end(),
                    {{1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, -1.0, 0.0}});
  it.outer_class = {
      0, 0, 0, 0, 0, 0, 0, kOuterOpen, kOuterOpen, kOuterOther, kOuterConductor};
  it.flags.assign(11, 0);
  s.pieces = {{0, 0, 0.0, 3.0, x[0], x[1], {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}},
              {1, 0, 0.0, 2.0, x[2], x[3], {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}}};
  return s;
}

}  // namespace

TEST_CASE("IdentificationV2 items: the plane groups, the right-angle ends and the images "
          "of a hand scene",
          "[identificationv2][Serial]")
{
  const ImageScene s = MakeImageScene();
  const double D = 1.0 + std::sqrt(2.0), tau = 1e-3, w1 = std::sqrt(D * D - 1.0),
               w4 = std::sqrt(D * D - 4.0);
  // One plane per class: 7 and 8 OPEN on x = 3 one group, the OTHER patch on it another.
  const std::vector<std::int32_t> group = TruncPlaneGroups(s.build.items, tau);
  CHECK(group == std::vector<std::int32_t>{-1, -1, -1, -1, -1, -1, -1, 0, 0, 1, 2});
  // K18 on every class: chain 0's last END on the three patches of x = 3.
  const auto ends = RightAngleEnds(s.build, s.classification, s.chains, tau, D);
  CHECK(ends == std::vector<std::array<std::int32_t, 2>>{{7, 3}, {8, 3}, {9, 3}});
  const ContextIntervals iv =
      BuildContextIntervals(s.pieces, s.build.items, 1e-12, tau, D, std::sqrt(2.0));
  const ImageSet im = BuildImages(s.pieces, s.build, iv, group, ends, tau, D);
  // At x = 3 (OPEN, even) from piece 0: chain 1's LINE and its last END (its own chain's
  // collinear mirror and the C on the wall make none); from piece 1: chain 0's LINE
  // CONTINUED (its own id). At y = -1 (CONDUCTOR, odd) from piece 0: chain 0's LINE, its
  // two ENDs and the C; piece 1 reaches nothing there.
  CHECK(im.of_item == std::vector<std::int32_t>{1, 5, 0, 2, 3, 6});
  CHECK(im.plane_item == std::vector<std::int32_t>{7, 7, 10, 10, 10, 10});
  CHECK(im.group == std::vector<std::int32_t>{0, 0, 2, 2, 2, 2});
  CHECK(im.parity == std::vector<std::int8_t>{1, 1, -1, -1, -1, -1});
  CHECK(im.seg_owner == std::vector<std::int32_t>{11, 12, 0, 13, 14, 15, 16});
  CHECK(im.seg_a == std::vector<Point3>{{6.0, 1.0, 0.0},
                                        {4.0, 1.0, 0.0},
                                        {6.0, 0.0, 0.0},
                                        {0.0, -2.0, 0.0},
                                        {0.0, -2.0, 0.0},
                                        {3.0, -2.0, 0.0},
                                        {3.0, -1.5, -0.5}});
  CHECK(im.seg_b == std::vector<Point3>{{4.0, 1.0, 0.0},
                                        {4.0, 1.0, 0.0},
                                        {3.0, 0.0, 0.0},
                                        {3.0, -2.0, 0.0},
                                        {0.0, -2.0, 0.0},
                                        {3.0, -2.0, 0.0},
                                        {3.0, -1.5, 0.5}});
  const std::vector<std::array<double, 4>> want = {
      {0, 0, 4.0 - w1, 3.0}, {0, 1, 4.0 - w1, 3.0},
      {0, 3, 0.0, 3.0},      {0, 4, 0.0, w4},
      {0, 5, 3.0 - w4, 3.0}, {0, 6, 3.0 - std::sqrt(D * D - 2.25), 3.0},
      {1, 2, 3.0 - w1, 2.0}};
  REQUIRE(im.intervals.piece.size() == want.size());
  for (std::size_t j = 0; j < want.size(); j++)
  {
    INFO("row " << j);
    CHECK(im.intervals.piece[j] == want[j][0]);
    CHECK(im.intervals.part[j] == want[j][1]);
    CHECK(std::abs(im.intervals.lo[j] - want[j][2]) <= 1e-13);
    CHECK(std::abs(im.intervals.hi[j] - want[j][3]) <= 1e-13);
  }
  // THE FILTER: one OPEN group keeps its images and leaves out its patch, the C on its
  // plane and the right-angle END; several groups: no image, TRUNC-COND by the OTHER patch;
  // the OTHER group alone with no image: its patch and END out, no flag (7.2 (a)); with an
  // image of it (planted): the image replaced by its patch, TRUNC-COND (7.2 (b)); no group:
  // no image; a CONDUCTOR group: another group's image out.
  const ImageFilter f = BuildImageFilter(s.build, im, group, ends, tau);
  CHECK(f.on_plane == std::vector<std::array<std::int32_t, 2>>{{6, 0}, {6, 1}});
  CHECK(f.end_right_angle == std::vector<std::array<std::int32_t, 2>>{{3, 0}, {3, 1}});
  ImageFilter planted = f;
  planted.image_group[1] = 1;
  const auto filtered = [](const ImageFilter &x, const std::vector<std::int32_t> &ids)
  {
    const FilteredContext c = FilterImages(x, ids);
    std::vector<std::int32_t> out = c.ids;
    out.push_back(c.trunc_cond ? 1 : 0);
    return out;
  };
  CHECK(filtered(f, {0, 1, 3, 6, 7, 11, 12}) == std::vector<std::int32_t>{0, 1, 11, 12, 0});
  CHECK(filtered(f, {0, 1, 3, 6, 7, 9, 11}) ==
        std::vector<std::int32_t>{0, 1, 3, 6, 7, 9, 1});
  CHECK(filtered(f, {0, 3, 6, 9}) == std::vector<std::int32_t>{0, 0});
  CHECK(filtered(planted, {0, 3, 6, 9, 12}) == std::vector<std::int32_t>{0, 9, 1});
  CHECK(filtered(f, {0, 1, 11}) == std::vector<std::int32_t>{0, 1, 0});
  CHECK(filtered(f, {0, 10, 11, 13}) == std::vector<std::int32_t>{0, 13, 0});
}

TEST_CASE("IdentificationV2 items: the images on the shared metal fixture",
          "[identificationv2][Serial]")
{
  // Every accepted case at R = 1 (a film one cell from a wall then sees its own mirror, 2
  // away, within D = 2.41; at R = 0.1 the fixture holds no image, at 0.5 continued lines
  // only): each image's parity is its plane's class; each row's interval is the oracle's
  // between the piece and the mirrored part (a mirror keeps distances); no image of a part
  // that lies on its plane; one image per (plane, item).
  const double R = 1.0, D = (1.0 + std::sqrt(2.0)) * R, tau = 1e-3 * R;
  std::array<std::int64_t, 10> items_met{};
  std::int64_t rows = 0, odd = 0, even = 0, none = 0, ends = 0, tangent = 0, differ = 0;
  for (const char *name :
       {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
        "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
        "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    FixtureBuilt b;
    FixtureItems(name, items_met, &b, R);
    INFO("case " << name);
    const ItemSet &it = b.build.items;
    const auto group = TruncPlaneGroups(it, tau);
    const auto iv = BuildContextIntervals(b.pieces, it, 1e-12, tau, D, std::sqrt(2.0) * R);
    const ImageSet im = BuildImages(b.pieces, b.build, iv, group, b.ends, tau, D);
    ends += static_cast<std::int64_t>(b.ends.size());
    std::set<std::array<std::int32_t, 2>> pairs;
    for (std::size_t j = 0; j < im.of_item.size(); j++)
    {
      const std::uint8_t c = it.outer_class[im.plane_item[j]];
      CHECK(im.parity[j] == ((c == kOuterConductor) ? -1 : ((c == kOuterOpen) ? 1 : 0)));
      CHECK(im.group[j] == group[im.plane_item[j]]);
      CHECK(pairs.insert({im.plane_item[j], im.of_item[j]}).second);
      odd += (im.parity[j] < 0);
      even += (im.parity[j] > 0);
      none += (im.parity[j] == 0);
    }
    for (std::size_t j = 0; j < im.intervals.piece.size(); j++)
    {
      const GammaPiece &g = b.pieces[im.intervals.piece[j]];
      const auto q = static_cast<std::size_t>(im.intervals.part[j]);
      const Point3 &A = im.seg_a[q], &B = im.seg_b[q];
      const Point3 &P0 = it.plane_p0[im.seg_plane[q]], &n = it.plane_n[im.seg_plane[q]];
      const auto o = OracleInterval(
          [&](double x) { return OracleSegment(OnLine(g.p, g.u, x), A, B); }, g.L, D);
      differ += !SameInterval({im.intervals.lo[j], im.intervals.hi[j]}, o, D, tangent);
      const auto h = [&](const Point3 &x)
      {
        return std::abs((x[0] - P0[0]) * n[0] + (x[1] - P0[1]) * n[1] +
                        (x[2] - P0[2]) * n[2]);
      };
      CHECK(!(h(A) <= tau && h(B) <= tau));
      rows++;
    }
  }
  INFO("images: odd " << odd << ", even " << even << ", none " << none << "; rows " << rows
                      << "; right-angle ends " << ends << "; tangent " << tangent);
  CHECK(differ == 0);
  CHECK(odd > 0);
  CHECK(even > 0);
}

TEST_CASE("IdentificationV2 items: the census of the outer faces and the printed line",
          "[identificationv2][Serial]")
{
  // TRUNC patches: 0 OPEN on x- (2 faces), 1 OTHER on x- (1), 2 CONDUCTOR on z+ (3), 3 OPEN
  // off the box (1), 4 OTHER off the box (2).
  ItemSet it;
  it.kind.assign(5, kItemTrunc);
  it.outer_class = {kOuterOpen, kOuterOther, kOuterConductor, kOuterOpen, kOuterOther};
  it.flags = {0, 0, 0, kItemSideUnread, kItemSideUnread};
  it.plane_n = {{-1.0, 0.0, 0.0},
                {-1.0, 0.0, 0.0},
                {0.0, 0.0, 1.0},
                {0.6, 0.8, 0.0},
                {0.0, 0.6, 0.8}};
  it.tri_item = {0, 0, 1, 2, 2, 2, 3, 4, 4};
  it.tri.assign(it.tri_item.size(), {});
  // Intervals: piece 0 meets OTHER faces over [0, 1] and [0.5, 1.5] (and an OPEN one over
  // [0, 3]), piece 1 over [2, 2.5]: L = 1.5 + 0.5.
  ContextIntervals iv;
  iv.triangle.piece = {0, 0, 0, 1};
  iv.triangle.part = {0, 2, 7, 8};
  iv.triangle.lo = {0.0, 0.0, 0.5, 2.0};
  iv.triangle.hi = {3.0, 1.0, 1.5, 2.5};
  const OuterFaceCensus census = CountOuterFaces(it, iv);
  CHECK(census.box[0] == std::array<std::int64_t, 4>{0, 0, 2, 1});
  CHECK(census.box[5] == std::array<std::int64_t, 4>{0, 3, 0, 0});
  CHECK(census.off_box == std::array<std::int64_t, 4>{0, 0, 1, 2});
  CHECK(census.other_length == 2.0);
  CHECK(OuterFaceLine(census, 1.0, 0.25, 2) ==
        "identification v2: outer faces x- OPEN 2, OTHER 1 x+ none y- none y+ none z- none "
        "z+ CONDUCTOR; off the box 3 outer faces (OPEN: 1, OTHER: 2); edge within D of a "
        "face of class OTHER 2.000 um, of which TRUNC-COND 0.250 um in 2 claims (served "
        "raw)");
  // The chips' files of record: CONDUCTOR on all six planes, nothing off the box, L = 0.
  OuterFaceCensus chip;
  for (auto &n : chip.box)
  {
    n = {0, 10, 0, 0};
  }
  CHECK(
      OuterFaceLine(chip, 1.0, 0.0, 0) ==
      "identification v2: outer faces x- CONDUCTOR x+ CONDUCTOR y- CONDUCTOR y+ CONDUCTOR "
      "z- CONDUCTOR z+ CONDUCTOR; off the box 0 outer faces; edge within D of a face of "
      "class OTHER 0.000 um, of which TRUNC-COND 0.000 um in 0 claims (served raw)");
}

TEST_CASE(
    "IdentificationV2 items: the census of the outer faces on the shared metal fixture",
    "[identificationv2][Serial]")
{
  // Every accepted case: every outer face counted once (the TRUNC patches' triangles), off
  // the box only M16's chamfer; L within the chain-metal length.
  const double R = 0.1, D = (1.0 + std::sqrt(2.0)) * R, tau = 1e-3 * R;
  std::array<std::int64_t, 10> items_met{};
  for (const char *name :
       {"M1",   "M2",  "M3",   "M4",  "M5a",  "M5b",  "M6a",  "M6b",      "M7a",
        "M7b",  "M8",  "M9",   "M10", "M11",  "M12",  "M12s", "M12s-box", "M12t",
        "M12f", "M13", "M13p", "M14", "M15a", "M15b", "M16"})
  {
    if (!ReadJson(FixtureDir(name) / "expected.json")["refusal"].is_null())
    {
      continue;
    }
    FixtureBuilt b;
    FixtureItems(name, items_met, &b);
    const ItemSet &it = b.build.items;
    const auto iv = BuildContextIntervals(b.pieces, it, 1e-12, tau, D, std::sqrt(2.0) * R);
    const OuterFaceCensus census = CountOuterFaces(it, iv);
    std::int64_t faces = 0, counted = 0, off = 0;
    double length = 0.0;
    for (std::size_t q = 0; q < it.tri_item.size(); q++)
    {
      faces += (it.kind[it.tri_item[q]] == kItemTrunc);
    }
    for (int c = 0; c < 4; c++)
    {
      off += census.off_box[c];
      counted += census.off_box[c];
      for (const auto &n : census.box)
      {
        counted += n[c];
      }
    }
    for (const GammaPiece &g : b.pieces)
    {
      length += g.L;
    }
    INFO("case " << name << ": " << OuterFaceLine(census, 1.0, 0.0, 0));
    CHECK(counted == faces);
    CHECK((off > 0) == (std::string(name) == "M16"));
    CHECK(census.other_length <= length);
  }
}
