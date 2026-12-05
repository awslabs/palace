// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, the statement stage on a mesh: the profile line of version
// 1 (ruling P2-R2; design note 8.4).

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <numbers>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2statement.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"

using namespace palace;

TEST_CASE("IdentificationV2 statement reads at the library radius 1.9 um only",
          "[identificationv2][Serial]")
{
  CHECK(identv2::ProfileAccepted(1.9));
  CHECK(identv2::ProfileAccepted(1.9 * (1 + 0.5e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(1.9 * (1 + 2e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(1.9 * (1 - 2e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(2.0));
}

namespace
{

identv2::StatementDumpPoints DumpPoints(std::vector<double> s, std::int8_t code)
{
  identv2::StatementDumpPoints p;
  const std::size_t n = s.size();
  p.xyz.assign(3 * n, 0.5);
  p.reading.code.assign(n, code);
  p.reading.theta.assign(n, 90.0);
  p.reading.L.assign(n, 1.0);
  p.reading.nsub.assign(n, 1);
  p.reading.kR.assign(n, 0.0);
  p.reading.band.assign(n, 0);
  p.reading.mask.assign(n, identv2::kSeamConc);
  p.reading.coarse.assign(n, 0);
  p.reading.poly.assign(n, 0);
  p.reading.tail.assign(n, 0);
  p.reading.tail_cls.assign(n, identv2::TailCode::kV45x);
  p.s = std::move(s);
  return p;
}

}  // namespace

TEST_CASE("IdentificationV2 statement dump lays out points and members per chain",
          "[identificationv2][Serial]")
{
  // Two chains: the first with 3 points and one WINDOW member of two keys (V then F), the
  // second with 2 points and none.
  identv2::StatementStageResult stage;
  stage.chains.resize(2);
  identv2::Member m;
  m.a = 1.0;
  m.b = 2.0;
  m.ts = {1.0, 1.5};
  m.tt = {0.25, 0.5};
  m.cls = identv2::MemberClass::kWindow;
  m.why = "S-DEV";
  m.subs.resize(2);
  m.subs[0].kind = 'V';
  stage.chains[0].reading.clusters = {m};
  const std::vector<identv2::StatementDumpPoints> points = {DumpPoints({0.0, 1.0, 2.0}, 2),
                                                            DumpPoints({0.0, 3.0}, 0)};
  const auto dump = identv2::StatementDumpArrays(stage, points);
  using I = std::vector<std::int64_t>;
  CHECK(dump.chain_points == I{0, 3, 5});
  CHECK(dump.chain_members == I{0, 1, 1});
  CHECK(dump.member_t == I{0, 2});
  CHECK(dump.member_kinds == I{0, 2});
  CHECK(dump.member_kind == std::vector<std::int8_t>{'V', 'F'});
  CHECK(dump.member_reason == std::vector<std::int8_t>{14});  // S-DEV, kSeamBits[13]
  CHECK(dump.member_cls == std::vector<std::uint8_t>{1});
  CHECK(dump.member_band == std::vector<std::uint8_t>{0});
  CHECK(dump.s == std::vector<double>{0.0, 1.0, 2.0, 0.0, 3.0});
  CHECK(dump.xyz.size() == 15);
  CHECK(dump.code == std::vector<std::int8_t>{2, 2, 2, 0, 0});
  CHECK(dump.tail_cls ==
        std::vector<std::int8_t>(5, std::int8_t(identv2::TailCode::kV45x)));
  // A chain whose reading misses a point is refused (MFEM_VERIFY).
  auto bad = points;
  bad[1].reading.code.pop_back();
  CHECK_THROWS(identv2::StatementDumpArrays(stage, bad));
}

namespace
{

// A hand-made edge stage: each chain its raw nodes (rows x, y, z, every one kept) and per
// piece the metal's unit normal to the LEFT of the walk in its plane (u x n . z > 0), or to
// the right where side holds -1.
struct HandChains
{
  identv2::EdgeClassification classification;
  identv2::ChainSet chains;
  void Add(const std::vector<identv2::Point3> &nodes, bool loop = false,
           const std::vector<double> &side = {})
  {
    identv2::EdgeChain ch;
    ch.loop = loop;
    for (std::size_t i = 0; i < nodes.size(); i++)
    {
      ch.node.push_back(std::int64_t(classification.node.size()));
      classification.node.push_back(nodes[i]);
      ch.kept.push_back(i);
    }
    for (std::size_t k = 0; k + (loop ? 0 : 1) < nodes.size(); k++)
    {
      const auto &a = nodes[k], &b = nodes[(k + 1) % nodes.size()];
      const double ux = b[0] - a[0], uy = b[1] - a[1], l = std::hypot(ux, uy);
      ch.piece.push_back(std::int64_t(classification.n_metal.size()));
      const double t = (k < side.size()) ? side[k] : 1.0;  // -1: the metal on the right
      classification.n_metal.push_back({-t * uy / l, t * ux / l, 0.0});
    }
    chains.chains.push_back(std::move(ch));
  }
  // A chain given with P1's metal normals of its pieces (rows), for chains off the z
  // planes.
  void AddWithNormals(const std::vector<identv2::Point3> &nodes,
                      const std::vector<identv2::Point3> &n_metal, bool loop = false)
  {
    identv2::EdgeChain ch;
    ch.loop = loop;
    for (std::size_t i = 0; i < nodes.size(); i++)
    {
      ch.node.push_back(std::int64_t(classification.node.size()));
      classification.node.push_back(nodes[i]);
      ch.kept.push_back(i);
    }
    for (const auto &m : n_metal)
    {
      ch.piece.push_back(std::int64_t(classification.n_metal.size()));
      classification.n_metal.push_back(m);
    }
    chains.chains.push_back(std::move(ch));
  }
};

// The same chains turned by deg about the x axis (nodes and metal normals alike).
HandChains TurnedAboutX(HandChains h, double deg)
{
  const double a = deg * std::numbers::pi / 180.0, c = std::cos(a), s = std::sin(a);
  for (auto *rows : {&h.classification.node, &h.classification.n_metal})
  {
    for (auto &p : *rows)
    {
      p = {p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]};
    }
  }
  return h;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 statement stage reads P1's kept chains at 1.9 / R in their planes",
    "[identificationv2][Serial]")
{
  // Design note 2.2 (c), 2.3: nondimensional kept nodes x (1.9 / R), read as x, y in their
  // plane z = const; two planes 4 um apart are two layers (no context between them, though
  // the corners are within D R in plan); the readings are classify()'s of the scaled chains
  // (ClassifyChains = StageA + StageB).
  const double R = 1.9e-6, X = 2e-4;
  HandChains hand;
  hand.Add({{-1e-4, 0.0, 1e-6}, {0.0, 0.0, 1e-6}, {0.0, 1e-4, 1e-6}});
  // In plan B's corner lies 2.8 um from A's (within D R), but 4 um above it: no context.
  hand.Add({{-9.8e-5, -2e-6, 5e-6}, {2e-6, -2e-6, 5e-6}, {2e-6, 9.8e-5, 5e-6}});
  const auto stage = identv2::ClassifyChains(hand.classification, hand.chains, X, R);
  const double scale = 1.9 / R;
  CHECK(stage.scale == scale);
  CHECK(stage.X == X * scale);
  CHECK(stage.non_planar.empty());
  REQUIRE(stage.chains.size() == 2);
  identv2::StatementInput input;
  input.X = X * scale;
  for (std::size_t k = 0; k < 2; k++)
  {
    const auto &res = stage.chains[k];
    CHECK((res.chain == k && res.frame.planar && res.frame.z_plane));
    CHECK(res.frame.z == hand.classification.node[3 * k][2] * scale);
    CHECK(res.kept == std::vector<std::size_t>{0, 1, 2});
    REQUIRE(res.kept_s.size() == 3);
    CHECK((res.kept_s[0] == 0.0 && std::abs(res.kept_s[1] - 100.0) < 1e-9 &&
           std::abs(res.kept_s[2] - 200.0) < 1e-9));
    identv2::StatementChain chain;
    for (std::size_t i = 0; i < 3; i++)
    {
      const auto &p = hand.classification.node[3 * k + i];
      chain.P.insert(chain.P.end(), {p[0] * scale, p[1] * scale});
    }
    input.chains.push_back(chain);
  }
  input.others.resize(2);  // another layer each: no context
  const auto readings = identv2::Classify(input);
  for (std::size_t k = 0; k < 2; k++)
  {
    const auto &got = stage.chains[k].reading;
    CHECK(
        (got.atoms.T == readings[k].atoms.T && got.metal_left && got.guard_X == X * scale));
    REQUIRE(got.clusters.size() == readings[k].clusters.size());
    CHECK(!got.clusters.empty());
    for (std::size_t m = 0; m < got.clusters.size(); m++)
    {
      CHECK((got.clusters[m].a == readings[k].clusters[m].a &&
             got.clusters[m].b == readings[k].clusters[m].b &&
             got.clusters[m].cls == readings[k].clusters[m].cls &&
             got.clusters[m].ctx == readings[k].clusters[m].ctx));
    }
  }
}

TEST_CASE(
    "IdentificationV2 statement context keeps a node at D R + gL / 2 and prunes D R + 2 gL",
    "[identificationv2][Serial]")
{
  // Design note 2.3 (ruling P2-R8): the prefilter reaches D R + gL, so the guarded compare
  // at 10a:815:86 decides: a node of another chain of the layer at D R + gL / 2 of the
  // corner is kept and read at D (within the guard of ctx <= D R); one at D R + 2 gL is
  // not.
  const double R = 1.9, X = 200.0;  // statement units (scale 1)
  const double reach = identv2::kStatementDefaults.D * R, gL = identv2::Guard(X).gL();
  for (const double d : {reach + gL / 2, reach + 2 * gL})
  {
    HandChains hand;
    hand.Add({{-100.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 100.0, 0.0}});
    hand.Add({{0.0, -d, 0.0}, {50.0, -d - 50.0, 0.0}});
    const auto stage = identv2::ClassifyChains(hand.classification, hand.chains, X, R);
    REQUIRE(stage.scale == 1.0);
    const auto &corner = stage.chains[0].reading.clusters;
    REQUIRE(corner.size() == 1);
    CHECK((corner[0].a < 100.0 && corner[0].b > 100.0));
    if (d < reach + gL)
    {
      REQUIRE(corner[0].ctx.has_value());
      CHECK(std::abs(*corner[0].ctx - identv2::kStatementDefaults.D) < 1e-9);
    }
    else
    {
      CHECK(!corner[0].ctx.has_value());
    }
  }
}

TEST_CASE("IdentificationV2 statement stage reads a chain off the z planes in its frame",
          "[identificationv2][Serial]")
{
  // Ruling P2-R27 (2): a chain whose z spreads beyond the length guard is read in its own
  // plane's frame (the fold page's FrameOffZPlane: n = u x n_metal, lexicographically
  // positive); its metal side by P1's count in that frame (here the metal on the right);
  // one whose nodes leave that plane is read in it anyway and listed in non_planar.
  HandChains hand;
  hand.Add({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}});
  hand.Add({{0.0, 20.0, 0.0}, {10.0, 20.0, 1.0}, {20.0, 20.0, 2.0}});
  // Its nodes off its own plane too (z 0, 0, 1, 5): read in that plane anyway, and listed.
  hand.Add({{0.0, 40.0, 0.0}, {10.0, 40.0, 0.0}, {10.0, 50.0, 1.0}, {0.0, 50.0, 5.0}});
  const auto stage = identv2::ClassifyChains(hand.classification, hand.chains, 100.0, 1.9);
  CHECK(stage.non_planar == std::vector<std::size_t>{2});
  CHECK((!stage.chains[2].frame.planar && !stage.chains[2].frame.z_plane));
  CHECK((!stage.chains[2].reading.atoms.P.empty() && stage.chains[2].reading.metal_left));
  CHECK((stage.chains[1].frame.planar && !stage.chains[1].frame.z_plane));
  const double N = std::sqrt(101.0);
  CHECK(std::abs(stage.chains[1].frame.normal[0] - 1.0 / N) < 1e-15);
  CHECK(std::abs(stage.chains[1].frame.normal[2] + 10.0 / N) < 1e-15);
  CHECK(stage.chains[1].frame.e1 == std::array<double, 3>{0.0, 1.0, 0.0});
  CHECK(!stage.chains[1].reading.atoms.P.empty());
  CHECK(!stage.chains[1].reading.metal_left);
  CHECK((stage.chains[0].frame.planar && stage.chains[0].frame.z_plane));
  CHECK(!stage.chains[0].reading.atoms.P.empty());
  // metal_left by P1's count of the raw pieces: a tie reads left, a majority right reads
  // right (design note 2.2 (d)).
  CHECK(stage.chains[0].reading.metal_left);
  HandChains sides;
  sides.Add({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}}, false, {1.0, -1.0});
  sides.Add({{0.0, 20.0, 0.0}, {10.0, 20.0, 0.0}, {10.0, 30.0, 0.0}}, false, {-1.0, -1.0});
  const auto read = identv2::ClassifyChains(sides.classification, sides.chains, 100.0, 1.9);
  CHECK((read.chains[0].reading.metal_left && !read.chains[1].reading.metal_left));
  // Ruling P2-R31 (2): the chains read with the metal on their right are counted (printed
  // and recorded in stage.json), never reversed; off the z planes by the count in the
  // frame.
  CHECK(identv2::StatementChainsMetalOnRight(stage) == 1);
  CHECK(identv2::StatementChainsMetalOnRight(read) == 1);
}

TEST_CASE("IdentificationV2 statement stage reads a turned layout as the flat one",
          "[identificationv2][Serial]")
{
  // Ruling P2-R27 (2) (base 13 curve.py plane_coords: a rigid motion of the layout reads
  // the same chain): a corner and a four-sided pad loop (no right angle: no class line),
  // flat and turned about x by -30 and -90 degrees off the z planes, read in their frames:
  // the same metal side, members and classes, keys within 1e-9; the frame is the turned
  // plane's (e1 = x, e2 = the turned y).
  const double R = 1.9e-6, X = 2e-4;
  HandChains flat;
  flat.Add({{-1e-4, 0.0, 0.0}, {0.0, 0.0, 0.0}, {-1e-5, 1e-4, 0.0}});
  flat.Add({{5e-5, -1.5e-4, 0.0},
            {1.5e-4, -1.4e-4, 0.0},
            {1.4e-4, -5e-5, 0.0},
            {6e-5, -6e-5, 0.0}},
           true);
  const auto a = identv2::ClassifyChains(flat.classification, flat.chains, X, R);
  const identv2::Guard guard(a.X);
  for (const double deg : {-30.0, -90.0})
  {
    CAPTURE(deg);
    const double t = deg * std::numbers::pi / 180.0;
    const auto turned = TurnedAboutX(flat, deg);
    const auto b = identv2::ClassifyChains(turned.classification, turned.chains, X, R);
    CHECK(b.non_planar.empty());
    for (std::size_t k = 0; k < 2; k++)
    {
      CAPTURE(k);
      const auto &fa = a.chains[k], &fb = b.chains[k];
      CHECK((fb.frame.planar && !fb.frame.z_plane));
      CHECK(std::abs(fb.frame.e1[0] - 1.0) < 1e-15);
      CHECK((std::abs(fb.frame.e2[1] - std::cos(t)) < 1e-15 &&
             std::abs(fb.frame.e2[2] - std::sin(t)) < 1e-15));
      CHECK(fb.reading.metal_left == fa.reading.metal_left);
      REQUIRE(fb.reading.clusters.size() == fa.reading.clusters.size());
      for (std::size_t m = 0; m < fa.reading.clusters.size(); m++)
      {
        const auto &ma = fa.reading.clusters[m], &mb = fb.reading.clusters[m];
        CHECK(mb.cls == ma.cls);
        CHECK((std::abs(mb.a - ma.a) < 1e-9 && std::abs(mb.b - ma.b) < 1e-9));
        CHECK(std::abs(mb.theta - ma.theta) < 1e-9);
      }
      REQUIRE(fb.kept_s.size() == fa.kept_s.size());
      for (std::size_t i = 0; i < fa.kept_s.size(); i++)
      {
        CHECK(std::abs(fb.kept_s[i] - fa.kept_s[i]) < 1e-9);
      }
      const auto pa = identv2::Read(guard, fa.reading, fa.kept_s);
      const auto pb = identv2::Read(guard, fb.reading, fa.kept_s);
      CHECK(pb.code == pa.code);
      CHECK(pb.nsub == pa.nsub);
    }
  }
  CHECK(!a.chains[0].reading.clusters.empty());
  CHECK(!a.chains[1].reading.clusters.empty());
}

TEST_CASE(
    "IdentificationV2 statement stage reads the layers a chain off the z planes meets",
    "[identificationv2][Serial]")
{
  // Ruling P2-R27 (1)-(2) (base 13 curve.py context_nodes): a chain off the z planes (a
  // wall in the plane y = -2 um, its top 0.4 um below a sheet's layer z = 0) reads as
  // context the kept nodes of the layers it meets within D R + gL in 3D, in its own frame;
  // it is no other of any chain. 0.6 um lower its top leaves the layer's link (0.5 um): no
  // context.
  const double R = 1.9e-6, X = 2e-4, h = std::hypot(10.0, 99.0);
  for (const double dz : {0.0, -6e-7})
  {
    CAPTURE(dz);
    HandChains hand;
    hand.Add({{-1e-4, 0.0, 0.0}, {0.0, 0.0, 0.0}, {-1e-5, 1e-4, 0.0}});
    hand.AddWithNormals({{1e-6, -2e-6, -1e-4 + dz},
                         {1e-6, -2e-6, -4e-7 + dz},
                         {1e-4, -2e-6, -1.04e-5 + dz}},
                        {{1.0, 0.0, 0.0}, {-10.0 / h, 0.0, -99.0 / h}});
    const auto both = identv2::ClassifyChains(hand.classification, hand.chains, X, R);
    const auto &sheet = both.chains[0], &wall = both.chains[1];
    CHECK((sheet.frame.z_plane && wall.frame.planar && !wall.frame.z_plane));
    CHECK(wall.frame.e2 == std::array<double, 3>{0.0, 0.0, -1.0});
    CHECK((wall.reading.metal_left && sheet.reading.metal_left));
    REQUIRE(wall.reading.clusters.size() == 1);
    REQUIRE(sheet.reading.clusters.size() == 1);
    CHECK(!sheet.reading.clusters[0].ctx.has_value());  // the wall is no other of the sheet
    const auto &ctx = wall.reading.clusters[0].ctx;
    CHECK(ctx.has_value() == (dz == 0.0));
    CHECK(std::abs(ctx.value_or(0.0) - (dz == 0.0 ? std::hypot(1.0, 0.4) / 1.9 : 0.0)) <
          1e-9);
  }
}

TEST_CASE("IdentificationV2 seam stops by name off the profile radius 1.9 um",
          "[identificationv2][Serial]")
{
  // Ruling P2-R2 (design note 8.4), PERMANENT in version 1: the seam's named stop on every
  // process alike, at the profile line.
  using Catch::Matchers::ContainsSubstring;
  CHECK_NOTHROW(identv2::StopOnProfile(1.9));
  CHECK_NOTHROW(identv2::StopOnProfile(1.9 * (1 + 0.5e-12)));
  CHECK_THROWS_WITH(identv2::StopOnProfile(1.9 * (1 + 2e-12)),
                    ContainsSubstring("IDENTIFICATION v2 STOP (ruling P2-R2)"));
  CHECK_THROWS_WITH(identv2::StopOnProfile(2.0),
                    ContainsSubstring("this run's matching radius is 2 um"));
}

TEST_CASE("IdentificationV2 statement dump writes its named files at kept nodes and ends",
          "[identificationv2][Serial]")
{
  // Ruling P2-R5 (b), P2-R29 (1): per chain its kept nodes (their own positions, x the mesh
  // length scale), then each member's ends on the kept polyline, read by Read; the files
  // are exactly kStatementDumpFileNames; the fold's arrays hold the decision's edges.
  HandChains hand;
  hand.Add({{-100.0, 0.0, 0.5}, {0.0, 0.0, 0.5}, {0.0, 100.0, 0.5}});
  const auto stage = identv2::ClassifyChains(hand.classification, hand.chains, 200.0, 1.9);
  const auto points =
      identv2::StatementDumpPointsOf(stage, hand.classification, hand.chains, 2.0);
  REQUIRE(points.size() == 1);
  const auto &p = points[0];
  const auto &members = stage.chains[0].reading.clusters;
  REQUIRE(members.size() == 1);
  REQUIRE(p.s.size() == 5);
  CHECK((p.s[3] == members[0].a && p.s[4] == members[0].b));
  CHECK(p.xyz == std::vector<double>{-200.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 200.0, 1.0,
                                     p.xyz[9], 0.0, 1.0, 0.0, p.xyz[13], 1.0});
  CHECK(std::abs(p.xyz[9] + 2.0 * (100.0 - members[0].a)) < 1e-9);   // on the first arm
  CHECK(std::abs(p.xyz[13] - 2.0 * (members[0].b - 100.0)) < 1e-9);  // on the second
  CHECK(p.reading.code.size() == 5);
  identv2::FoldDecision folds;
  folds.edges.resize(1);
  folds.edges[0].edge = 7;
  folds.edges[0].walks = 2;
  folds.edges[0].kind = identv2::FoldKind::kFoldWindow;
  folds.edges[0].after = identv2::FoldAfter::kDropped;
  const auto files = identv2::StatementDumpFiles(
      identv2::StatementDumpArrays(stage, points), folds, "{}\n");
  CHECK(files.size() == identv2::kStatementDumpFileNames.size());
  for (const auto name : identv2::kStatementDumpFileNames)
  {
    CAPTURE(name);
    CHECK(files.count(std::string(name)) == 1);
  }
  const auto xyz = npy::ParseNpy(files.at("statement_xyz.npy"));
  CHECK((xyz.descr == "<f8" && xyz.shape == std::vector<std::size_t>{5, 3}));
  CHECK(npy::Float64Values(xyz) == p.xyz);
  const auto kind = npy::ParseNpy(files.at("statement_member_kind.npy"));
  CHECK((kind.descr == "|S1" && kind.shape.size() == 1));
  const auto edge = npy::ParseNpy(files.at("fold_edge.npy"));
  CHECK((edge.descr == "<i8" && edge.shape == std::vector<std::size_t>{1}));
  const auto walks = npy::ParseNpy(files.at("fold_walks.npy"));
  CHECK((walks.descr == "<i4" && walks.data == std::string("\x02\0\0\0", 4)));
  // The fold page's kind and after, one byte an edge (ruling P2-R34), and the perimeter
  // file's text as given (ruling P2-R33).
  const auto fold_kind = npy::ParseNpy(files.at("fold_kind.npy"));
  CHECK((fold_kind.descr == "|i1" && fold_kind.data == std::string("\x02", 1)));
  const auto fold_after = npy::ParseNpy(files.at("fold_after.npy"));
  CHECK((fold_after.descr == "|i1" && fold_after.data == std::string("\x04", 1)));
  CHECK(files.at("fold_perimeter.json") == "{}\n");
}

namespace
{

// A fold fixture set of worker A's (test/data/identificationv2/fold, export_t7b.py
// --fixture): the array core's input, and its X and R.
identv2::BoundaryTriangles FoldFixtureTriangles(const std::string &name, double &X,
                                                double &R)
{
  const auto a =
      npy::ReadNpz(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "fold" / ("foldpin-fixture-" + name + ".npz"));
  const auto col = [&](const char *k) { return npy::Float64Values(a.at(k)); };
  identv2::BoundaryTriangles t;
  t.xyz = col("bt__xyz");
  for (const double v : col("bt__attr"))
  {
    t.attribute.push_back(static_cast<int>(v));
  }
  for (const double v : col("bt__kind"))
  {
    t.kind.push_back(static_cast<std::uint8_t>(v));
  }
  for (const double v : col("bt__material"))
  {
    t.material.push_back(static_cast<int>(v));
  }
  X = col("meta").at(0);
  R = col("meta").at(1);
  return t;
}

// The same set through P1's array core: the classification and chains of P1's stage.
identv2::EdgeStageResult FoldFixtureStage(const std::string &name)
{
  identv2::EdgeStageResult stage;
  const auto t = FoldFixtureTriangles(name, stage.X, stage.R);
  stage.classification = identv2::ClassifyBoundaryTriangles(t, stage.X, stage.R);
  stage.chains = identv2::BuildChains(stage.classification, stage.X, stage.R);
  return stage;
}

// The triangles renumbered: in the order of their indices' residues mod stride (stride 1:
// reversed), each one's corners turned cyclically by its new index mod 3 (the same faces).
identv2::BoundaryTriangles Renumbered(const identv2::BoundaryTriangles &t,
                                      std::size_t stride)
{
  const std::size_t n = t.attribute.size();
  std::vector<std::size_t> order;
  for (std::size_t r = 0; r < stride; r++)
  {
    for (std::size_t i = r; i < n; i += stride)
    {
      order.push_back(i);
    }
  }
  if (stride == 1)
  {
    std::reverse(order.begin(), order.end());
  }
  identv2::BoundaryTriangles out;
  for (std::size_t j = 0; j < n; j++)
  {
    const std::size_t i = order[j];
    for (std::size_t c = 0; c < 3; c++)
    {
      const auto from = t.xyz.begin() + std::ptrdiff_t(9 * i + 3 * ((c + j) % 3));
      out.xyz.insert(out.xyz.end(), from, from + 3);
    }
    out.attribute.push_back(t.attribute[i]);
    out.kind.push_back(t.kind[i]);
    out.material.insert(out.material.end(), {t.material[2 * i], t.material[2 * i + 1]});
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 fold perimeter file is P1's perimeter table after the fold",
          "[identificationv2][Serial]")
{
  // Ruling P2-R33 on worker A's five fold fixtures: fold_perimeter.json has P1's fields,
  // units and order, with the fold's rows F and F_box; the rows no fold moves are P1's,
  // UNDECIDED and DIEL-UNDECIDED read 0, the facets leave the metal edges and the folds of
  // the interface join DIEL; Gamma = S + P is the length of the chains after the fold.
  const auto keys = [](const nlohmann::json &j)
  {
    std::vector<std::string> k;
    for (const auto &item : j.items())
    {
      k.push_back(item.key());
    }
    return k;
  };
  const auto length =
      [](const identv2::EdgeClassification &c, std::int64_t a, std::int64_t b)
  {
    return std::hypot(c.node[b][0] - c.node[a][0], c.node[b][1] - c.node[a][1],
                      c.node[b][2] - c.node[a][2]);
  };
  const auto near = [](double x, double y)
  { return std::abs(x - y) <= 1e-12 * std::abs(y); };
  double gamma = 0.0, folds_in_all = 0.0;
  for (const std::string name : {"nc-hang-q", "nc-red1", "tree4", "tree5", "bump4"})
  {
    CAPTURE(name);
    identv2::EdgeStageResult stage = FoldFixtureStage(name);
    const auto p1 = nlohmann::json::parse(
        identv2::EdgeStageDumpFiles(stage, 1.0, 1, 0.0).at("perimeter.json"));
    auto &c = stage.classification;
    const auto folds = identv2::DecideFolds(c, stage.X, stage.R);
    const auto chains = identv2::RebuildChainsAfterFolds(c, stage.X, stage.R);
    const auto t = nlohmann::json::parse(
        identv2::FoldPerimeterFile(folds, c, chains, stage.X, stage.R, 1.0));
    auto form = p1;
    form["Lengths"]["F"] = form["Lengths"]["F_box"] = 0.0;
    CHECK(keys(t) == keys(form));
    for (const char *k : {"Chains", "Lengths", "Nondimensional", "Triangles"})
    {
      CAPTURE(k);
      CHECK(keys(t[k]) == keys(form[k]));
    }
    for (const char *k :
         {"LengthUnit", "MeshLengthRelativeScale", "Nondimensional", "Triangles"})
    {
      CHECK(t[k] == p1[k]);
    }
    const auto &L = t["Lengths"], &L1 = p1["Lengths"];
    for (const char *k : {"S", "P", "C", "W", "Gamma", "Unclassified"})
    {
      CAPTURE(k);
      CHECK(L[k] == L1[k]);
    }
    CHECK((L["UNDECIDED"] == 0.0 && L["DIEL-UNDECIDED"] == 0.0));
    double facet = 0.0, dropped = 0.0, chain_length = 0.0;
    for (const auto &e : folds.edges)
    {
      const double l = length(c, e.ends[0], e.ends[1]);
      facet += (e.after == identv2::FoldAfter::kInterior) ? l : 0.0;
      dropped += (e.after == identv2::FoldAfter::kDropped) ? l : 0.0;
    }
    CHECK(near(double(L["F"]) + facet, double(L1["UNDECIDED"])));
    CHECK(near(double(L["MetalEdges"]) + facet, double(L1["MetalEdges"])));
    CHECK(near(double(L["DIEL"]) + dropped,
               double(L1["DIEL"]) + double(L1["DIEL-UNDECIDED"])));
    for (const auto &ch : chains.chains)
    {
      for (const auto e : ch.piece)
      {
        chain_length += length(c, c.edge[e][0], c.edge[e][1]);
      }
    }
    CHECK(near(chain_length, double(L["Gamma"])));
    gamma += double(L["Gamma"]);
    folds_in_all += double(L["F"]) + facet;
  }
  CHECK(gamma > 0.0);
  CHECK(folds_in_all > 0.0);
}

TEST_CASE_METHOD(
    test::PerRankTempDir,
    "IdentificationV2 seam writes P1's files as P1's stage alone and folds after",
    "[identificationv2][Serial]")
{
  // Ruling P2-R33 (i): with the switch on the seam makes P1's files from P1's stage BEFORE
  // the fold reclassifies it in place: every P1 file of the pass but stage.json is
  // byte-equal to P1's stage alone. A unit cube's bottom and front faces PEC: their common
  // edge is UNDECIDED in P1's files and read a fold (F, here F_box) in P2's.
  auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  IoData iodata(Units(1.0, 1.0));
  iodata.domains.materials.resize(1);
  iodata.domains.materials[0].attributes = {1};
  iodata.boundaries.pec.attributes = {1, 2};
  iodata.problem.output = temp_dir.string();
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  const double R = 1.9e-6;
  identv2::RouteIdentification(request, iodata, mesh, {R});
  const auto alone =
      identv2::EdgeStageDumpFiles(identv2::RunEdgeStage(iodata, mesh, R),
                                  iodata.units.GetMeshLengthRelativeScale(), 1, 0.0);
  std::vector<std::filesystem::path> passes;
  for (const auto &e :
       std::filesystem::directory_iterator(temp_dir / "diagnostics" / "identification-v2"))
  {
    passes.push_back(e.path());
  }
  REQUIRE(passes.size() == 1);
  const auto bytes = [&](const std::string &name)
  {
    std::ifstream in(passes[0] / name, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
  };
  std::size_t equal = 0;
  for (const auto &[name, text] : alone)
  {
    CAPTURE(name);
    if (name != "stage.json")
    {
      CHECK(bytes(name) == text);
      equal++;
    }
  }
  CHECK(equal == alone.size() - 1);
  const auto after = npy::ParseNpy(bytes("fold_after.npy"));
  const std::string folded{char(identv2::FoldAfter::kF), char(identv2::FoldAfter::kFBox)};
  CHECK(after.data.find_first_of(folded) != std::string::npos);
  // Ruling P2-R37: the fold's rows are P1's undecided rows in P1's order: row r's ends (the
  // decision on P1's stage alone) are P1's undecided row r's through undecided_edge.npy,
  // edge_nodes.npy and node_xyz.npy (nondimensional), and fold_edge.npy is its edge.
  auto stage = identv2::RunEdgeStage(iodata, mesh, R);
  const auto d = identv2::DecideFolds(stage.classification, stage.X, stage.R);
  const auto ints = [&](const std::string &name)
  {
    const auto a = npy::ParseNpy(bytes(name));
    std::vector<std::int64_t> v(a.data.size() / 8);
    std::memcpy(v.data(), a.data.data(), a.data.size());
    return v;
  };
  const auto row = ints("undecided_edge.npy"), nodes = ints("edge_nodes.npy"),
             fold_edge = ints("fold_edge.npy");
  const auto xyz = npy::Float64Values(npy::ParseNpy(bytes("node_xyz.npy")));
  REQUIRE((row.size() == d.edges.size() && fold_edge.size() == d.edges.size()));
  for (std::size_t r = 0; r < d.edges.size(); r++)
  {
    CAPTURE(r);
    CHECK(fold_edge[r] == d.edges[r].edge);
    for (std::size_t j = 0; j < 2; j++)
    {
      const auto &p = stage.classification.node[d.edges[r].ends[j]];
      const auto n = std::size_t(nodes[2 * row[r] + j]);
      CHECK((xyz[3 * n] == p[0] && xyz[3 * n + 1] == p[1] && xyz[3 * n + 2] == p[2]));
    }
  }
  const auto run = nlohmann::json::parse(bytes("stage.json"));
  CHECK(run.at("FoldEdgesF").get<std::int64_t>() >= 1);
  CHECK(run.at("FoldPerimeterSha256") == Sha256Hex(bytes("fold_perimeter.json")));
}

namespace
{

// A 12 x 3 um PEC sheet (attribute 10) over 2 < x < 14, 7 < y < 10 on the plane z = 2 of a
// 16 x 16 x 4 um box of tetrahedra (material 1 below the plane, 2 above; the box's sides
// keep attributes 1 to 6), CREASED along x = 8: the plane's nodes at x > 8 rise by
// (x - 8) / 1024 (a turn of 0.056 deg; every coordinate exact). P1 hands the crease's three
// sub-edges on the sheet UNDECIDED and ends the sheet's loop at their two ends on its
// border; the fold reads them SMOOTH on the metal's own surface (6 um of sheet each side,
// beyond the section's reach R + sqrt 2 R), so the chains rebuilt after it are one loop of
// perimeter 30 um.
mfem::Mesh CreasedSheetMesh()
{
  auto box =
      mfem::Mesh::MakeCartesian3D(16, 16, 2, mfem::Element::TETRAHEDRON, 16.0, 16.0, 4.0);
  mfem::Array<int> v;
  std::vector<std::array<int, 3>> sheet;
  for (int f = 0; f < box.GetNumFaces(); f++)
  {
    box.GetFaceVertices(f, v);
    std::array<double, 3> c{};
    for (int i = 0; i < v.Size(); i++)
    {
      for (int d = 0; d < 3; d++)
      {
        c[d] += box.GetVertex(v[i])[d] / v.Size();
      }
    }
    if (std::abs(c[2] - 2.0) < 1e-12 && c[0] > 2.0 && c[0] < 14.0 && c[1] > 7.0 &&
        c[1] < 10.0)
    {
      sheet.push_back({v[0], v[1], v[2]});
    }
  }
  mfem::Mesh mesh(3, box.GetNV(), box.GetNE(), box.GetNBE() + int(sheet.size()));
  for (int i = 0; i < box.GetNV(); i++)
  {
    const double *x = box.GetVertex(i);
    const double rise = (x[2] == 2.0 && x[0] > 8.0) ? (x[0] - 8.0) / 1024.0 : 0.0;
    mesh.AddVertex(x[0], x[1], x[2] + rise);
  }
  for (int e = 0; e < box.GetNE(); e++)
  {
    box.GetElementVertices(e, v);
    double z = 0.0;
    for (int i = 0; i < v.Size(); i++)
    {
      z += box.GetVertex(v[i])[2];
    }
    mfem::Element *element = box.GetElement(e)->Duplicate(&mesh);
    element->SetAttribute((z < 2.0 * v.Size()) ? 1 : 2);
    mesh.AddElement(element);
  }
  for (int i = 0; i < box.GetNBE(); i++)
  {
    mesh.AddBdrElement(box.GetBdrElement(i)->Duplicate(&mesh));
  }
  for (const auto &corners : sheet)
  {
    mesh.AddBdrElement(new mfem::Triangle(corners.data(), 10));
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, true);
  return mesh;
}

}  // namespace

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 statement reads the chains joined after the fold",
                 "[identificationv2][Serial]")
{
  // The review's MAJOR-1 (ruling P2-R42 (1)): the statement reads the chains the fold
  // leaves. (i) Worker A's fixture nc-hang-q (P1's chains end at its UNDECIDED edges, most
  // of them read SMOOTH): DecideFolds, RebuildChainsAfterFolds and ClassifyChains in the
  // seam's order read fewer chains than P1's, one of them through a node where two of P1's
  // chains end and longer than each. (ii) The seam itself (the review's mutation S2
  // replaces its rebuild) on CreasedSheetMesh: P1's stage has two open chains (15 um each);
  // the pass's statement reads one, the loop, with a member beyond either of P1's chains'
  // ends.
  identv2::EdgeStageResult p1 = FoldFixtureStage("nc-hang-q"),
                           stage = FoldFixtureStage("nc-hang-q");
  const auto folds = identv2::DecideFolds(stage.classification, stage.X, stage.R);
  const auto joined =
      identv2::RebuildChainsAfterFolds(stage.classification, stage.X, stage.R);
  const auto read = identv2::ClassifyChains(stage.classification, joined, stage.X, stage.R);
  const auto read1 = identv2::ClassifyChains(p1.classification, p1.chains, p1.X, p1.R);
  // Per node where an open chain of P1's ends, the longest of P1's readings ending there.
  std::map<std::int64_t, double> end_T;
  for (std::size_t k = 0; k < p1.chains.chains.size(); k++)
  {
    const auto &ch = p1.chains.chains[k];
    for (const auto i : {ch.node.front(), ch.node.back()})
    {
      if (!ch.loop)
      {
        end_T[i] = std::max(end_T[i], read1.chains[k].reading.atoms.T);
      }
    }
  }
  std::size_t through = 0;
  for (std::size_t k = 0; k < joined.chains.size(); k++)
  {
    const auto &n = joined.chains[k].node;
    for (std::size_t j = 1; j + 1 < n.size(); j++)
    {
      const auto it = end_T.find(n[j]);
      through += (it != end_T.end() && read.chains[k].reading.atoms.T > it->second) ? 1 : 0;
    }
  }
  CAPTURE(folds.edges.size(), joined.chains.size(), p1.chains.chains.size(), through);
  REQUIRE(read.chains.size() == joined.chains.size());
  CHECK(joined.chains.size() < p1.chains.chains.size());
  CHECK(through > 0);
  auto serial = CreasedSheetMesh();
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  IoData iodata(Units(1.0e-6, 1.0e-6));
  iodata.domains.materials.resize(2);
  iodata.domains.materials[0].attributes = {1};
  iodata.domains.materials[1].attributes = {2};
  iodata.boundaries.pec.attributes = {10};
  iodata.problem.output = temp_dir.string();
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  identv2::RouteIdentification(request, iodata, mesh, {1.9});
  CHECK(identv2::RunEdgeStage(iodata, mesh, 1.9).chains.chains.size() == 2);
  std::vector<std::filesystem::path> passes;
  for (const auto &e :
       std::filesystem::directory_iterator(temp_dir / "diagnostics" / "identification-v2"))
  {
    passes.push_back(e.path());
  }
  REQUIRE(passes.size() == 1);
  const auto text_of = [&](const std::string &name)
  {
    std::ifstream in(passes[0] / name, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), {});
  };
  // The crease's three sub-edges read SMOOTH; one chain read (the offsets [0, n] of its
  // points and of its members); off its plane by the crease, so its members but no points
  // are dumped (ruling P2-R27 (2)); a member past 16 um, beyond the end of either of P1's
  // chains (15 um).
  const auto run = nlohmann::json::parse(text_of("stage.json"));
  CAPTURE(run.value("FoldEdgesUndecided", -1), run.value("FoldEdgesSmooth", -1));
  CHECK((run.value("FoldEdgesUndecided", 0) == 3 && run.value("FoldEdgesSmooth", 0) == 3));
  const auto offsets = [&](const std::string &name)
  { return npy::ParseNpy(text_of(name)).data.size() / sizeof(std::int64_t); };
  CHECK((offsets("statement_chain_points.npy") == 2 &&
         offsets("statement_chain_members.npy") == 2));
  const auto b = npy::Float64Values(npy::ParseNpy(text_of("statement_member_b.npy")));
  REQUIRE(!b.empty());
  CHECK(*std::max_element(b.begin(), b.end()) > 16.0);
}

TEST_CASE("IdentificationV2 fold reads a renumbered mesh as the mesh",
          "[identificationv2][Serial]")
{
  // Ruling P2-R30 (1): worker A's five fold fixtures with their boundary elements
  // renumbered (the triangles in another order, each one's corners turned cyclically: the
  // same faces) through P1's array core and the fold: the same edges, and every per-edge
  // reading equal (answer, kind, after, code at M, kept length, the ties and the bound). It
  // pins that the fold's input does not depend on the numbering; worker A's MF6 (the other
  // order of M's halves never walked) is NOT reachable so (ruling P2-R38): P1's array core
  // welds the nodes by position and sorts the merged triangles, so which half comes first
  // is a function of the positions alone.
  for (const std::string name : {"nc-hang-q", "nc-red1", "tree4", "tree5", "bump4"})
  {
    CAPTURE(name);
    double X = 0.0, R = 0.0;
    const identv2::BoundaryTriangles t = FoldFixtureTriangles(name, X, R);
    auto c = identv2::ClassifyBoundaryTriangles(t, X, R);
    const auto d = identv2::DecideFolds(c, X, R);
    for (const std::size_t stride : {1, 7})
    {
      CAPTURE(stride);
      auto c2 = identv2::ClassifyBoundaryTriangles(Renumbered(t, stride), X, R);
      CHECK(c2.node == c.node);
      CHECK(c2.edge == c.edge);
      const auto d2 = identv2::DecideFolds(c2, X, R);
      REQUIRE(d2.edges.size() == d.edges.size());
      std::size_t differ = 0;
      for (std::size_t i = 0; i < d.edges.size(); i++)
      {
        const auto &a = d.edges[i], &b = d2.edges[i];
        differ += (a.edge != b.edge || a.diel != b.diel || a.answer != b.answer ||
                   a.kind != b.kind || a.after != b.after || a.code_at_M != b.code_at_M ||
                   a.kept_length != b.kept_length || a.branch_tie != b.branch_tie ||
                   a.walks != b.walks || a.tie_bound != b.tie_bound)
                      ? 1
                      : 0;
      }
      CHECK(differ == 0);
    }
  }
}

TEST_CASE("IdentificationV2 fold reads a mirrored mesh as the mesh mirrored",
          "[identificationv2][Serial]")
{
  // Ruling P2-R38 (2): worker A's five fold fixtures mirrored x -> -x (each triangle's last
  // two corners swapped, so that its orientation and its material sides are kept) through
  // P1's array core and the fold: as many readings, and each reading equal to the one of
  // the mirrored edge (answer, kind, after, code at M, the ties, the walks and the bound;
  // the kept length within 1e-12 relative): a physical invariance. MEASURED (ruling
  // P2-R38): worker A's MF6 (the other order of M's halves never walked) passes this case
  // too, as it passes every golden edge: no section of these fixtures has two orders that
  // give other sections; MF6's catcher is a hand-made branching section.
  const auto key = [](const identv2::Point3 &a, const identv2::Point3 &b)
  { return std::min(std::array{a, b}, std::array{b, a}); };
  const auto mirror = [](identv2::Point3 p) { return identv2::Point3{-p[0], p[1], p[2]}; };
  for (const std::string name : {"nc-hang-q", "nc-red1", "tree4", "tree5", "bump4"})
  {
    CAPTURE(name);
    double X = 0.0, R = 0.0;
    const identv2::BoundaryTriangles t = FoldFixtureTriangles(name, X, R);
    identv2::BoundaryTriangles m = t;
    for (std::size_t i = 0; 9 * i < m.xyz.size(); i++)
    {
      for (std::size_t c = 0; c < 3; c++)
      {
        m.xyz[9 * i + 3 * c] = -t.xyz[9 * i + 3 * ((c == 0) ? 0 : 3 - c)];
        m.xyz[9 * i + 3 * c + 1] = t.xyz[9 * i + 3 * ((c == 0) ? 0 : 3 - c) + 1];
        m.xyz[9 * i + 3 * c + 2] = t.xyz[9 * i + 3 * ((c == 0) ? 0 : 3 - c) + 2];
      }
    }
    auto c = identv2::ClassifyBoundaryTriangles(t, X, R);
    auto cm = identv2::ClassifyBoundaryTriangles(m, X, R);
    const auto d = identv2::DecideFolds(c, X, R);
    const auto dm = identv2::DecideFolds(cm, X, R);
    REQUIRE(dm.edges.size() == d.edges.size());
    std::map<std::array<identv2::Point3, 2>, std::size_t> at;
    for (std::size_t i = 0; i < dm.edges.size(); i++)
    {
      at[key(cm.node[dm.edges[i].ends[0]], cm.node[dm.edges[i].ends[1]])] = i;
    }
    std::size_t differ = 0, unmatched = 0;
    for (const auto &a : d.edges)
    {
      const auto it = at.find(key(mirror(c.node[a.ends[0]]), mirror(c.node[a.ends[1]])));
      if (it == at.end())
      {
        unmatched++;
        continue;
      }
      const auto &b = dm.edges[it->second];
      const bool same =
          a.diel == b.diel && a.answer == b.answer && a.kind == b.kind &&
          a.after == b.after && a.code_at_M == b.code_at_M &&
          a.branch_tie == b.branch_tie && a.walks == b.walks &&
          a.tie_bound == b.tie_bound &&
          std::abs(a.kept_length - b.kept_length) <= 1e-12 * std::abs(a.kept_length);
      differ += same ? 0 : 1;
      if (!same)
      {
        UNSCOPED_INFO("edge " << a.edge << ": answer " << int(a.answer) << " / "
                              << int(b.answer) << ", kind " << int(a.kind) << " / "
                              << int(b.kind) << ", walks " << a.walks << " / " << b.walks);
      }
    }
    CHECK(unmatched == 0);
    CHECK(differ == 0);
  }
}

namespace
{

// One of the cube's 48 motions (k = 8 p + s: the axis permutation p of the six in
// lexicographic order, the signs' bits s): each node's coordinate q is sign q times its
// coordinate perm[q]; an odd motion swaps each triangle's last two corners, so that its
// orientation is kept. Exact in floating point.
identv2::Point3 CubeMotion(int k, const identv2::Point3 &x)
{
  static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2},
                                 {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
  const int *p = perm[k / 8];
  return {((k & 1) ? -1.0 : 1.0) * x[p[0]], ((k & 2) ? -1.0 : 1.0) * x[p[1]],
          ((k & 4) ? -1.0 : 1.0) * x[p[2]]};
}
identv2::BoundaryTriangles CubeMoved(const identv2::BoundaryTriangles &t, int k)
{
  const bool odd = (((k / 8) == 1 || (k / 8) == 2 || (k / 8) == 5) !=
                    (std::popcount(unsigned(k & 7)) % 2 == 1));
  identv2::BoundaryTriangles m = t;
  for (std::size_t i = 0; 9 * i < t.xyz.size(); i++)
  {
    for (std::size_t c = 0; c < 3; c++)
    {
      const std::size_t from = 9 * i + 3 * ((odd && c > 0) ? 3 - c : c);
      const auto y = CubeMotion(k, {t.xyz[from], t.xyz[from + 1], t.xyz[from + 2]});
      std::copy(y.begin(), y.end(), m.xyz.begin() + 9 * i + 3 * c);
    }
  }
  return m;
}

// A fixture set's golden edges (export_capbox.py: the pinned file's gated fields) that
// no reading of d matches by the unordered pair of its ends within 1e-6 um, or that one
// reads with another answer, kind, class after, tie, walk count or bound.
std::size_t GoldenDiffer(const std::string &name, const identv2::EdgeClassification &c,
                         const identv2::FoldDecision &d)
{
  static const char *kinds[] = {"SMOOTH", "FOLD-TURN", "FOLD-WINDOW", "FOLD-SHORT"};
  static const char *afters[] = {"INTERIOR", "F", "F_box", "DIEL", "dropped"};
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "fold" / ("foldpin-fixture-" + name + ".json"));
  const auto g = nlohmann::json::parse(in);
  std::size_t bad = 0;
  for (const auto &e : g.at("edges"))
  {
    const auto at = [&](int k, int q)
    { return std::strtod(e.at("ends_hex")[k][q].get<std::string>().c_str(), nullptr); };
    const auto near = [&](const identv2::Point3 &x, int k)
    {
      return std::max({std::abs(x[0] - at(k, 0)), std::abs(x[1] - at(k, 1)),
                       std::abs(x[2] - at(k, 2))}) <= 1e-6;
    };
    const auto r = std::find_if(d.edges.begin(), d.edges.end(),
                                [&](const auto &a)
                                {
                                  const auto &p = c.node[a.ends[0]], &q = c.node[a.ends[1]];
                                  return !a.diel && ((near(p, 0) && near(q, 1)) ||
                                                     (near(p, 1) && near(q, 0)));
                                });
    bad +=
        (r == d.edges.end() || e.at("before") != "UNDECIDED" ||
         e.at("answer") != (r->answer == identv2::FoldAnswer::kFold ? "FOLD" : "SMOOTH") ||
         e.at("kind") != kinds[int(r->kind)] || e.at("after") != afters[int(r->after)] ||
         e.at("branch_tie") != r->branch_tie || e.at("walks") != r->walks ||
         e.at("tie_bound") != r->tie_bound);
  }
  return bad;
}

}  // namespace

TEST_CASE("IdentificationV2 fold reads the closed box under the cube's motions as the box",
          "[identificationv2][Serial]")
{
  // Ruling P2-R38 (4): the fold-pin lane's closed boxes cap2 / cap4 (export_capbox.py; a
  // box on a bent sheet, ended by a cap in a fold edge's cut plane), whose sections at M
  // meet branching points in one order of M's halves and not in the other. Read as the
  // pinned file reads them (FOLD-PIN K3's gated fields) and, under each of the cube's 48
  // motions, every reading equal to the one of the moved edge. P1's array core orders the
  // triangles by position, so a motion reorders the cut's segments: under worker A's MF6
  // (the other order of M's halves never walked) the pinned reference with P1's order moves
  // a kind on 36 of the 48 motions of each box (measured, lane idv2-p2b).
  const auto key = [](const identv2::Point3 &a, const identv2::Point3 &b)
  { return std::min(std::array{a, b}, std::array{b, a}); };
  for (const std::string name : {"cap2", "cap4"})
  {
    CAPTURE(name);
    double X = 0.0, R = 0.0;
    const identv2::BoundaryTriangles t = FoldFixtureTriangles(name, X, R);
    auto c = identv2::ClassifyBoundaryTriangles(t, X, R);
    const auto d = identv2::DecideFolds(c, X, R);
    CHECK(std::count_if(d.edges.begin(), d.edges.end(),
                        [](const auto &a) { return !a.diel; }) == 11);
    CHECK(GoldenDiffer(name, c, d) == 0);
    for (int k = 0; k < 48; k++)
    {
      CAPTURE(k);
      auto cm = identv2::ClassifyBoundaryTriangles(CubeMoved(t, k), X, R);
      const auto dm = identv2::DecideFolds(cm, X, R);
      REQUIRE(dm.edges.size() == d.edges.size());
      std::map<std::array<identv2::Point3, 2>, std::size_t> at;
      for (std::size_t i = 0; i < dm.edges.size(); i++)
      {
        at[key(cm.node[dm.edges[i].ends[0]], cm.node[dm.edges[i].ends[1]])] = i;
      }
      std::size_t differ = 0;
      for (const auto &a : d.edges)
      {
        const auto it = at.find(
            key(CubeMotion(k, c.node[a.ends[0]]), CubeMotion(k, c.node[a.ends[1]])));
        const bool same = it != at.end() && [&](const auto &b)
        {
          return a.diel == b.diel && a.answer == b.answer && a.kind == b.kind &&
                 a.after == b.after && a.branch_tie == b.branch_tie && a.walks == b.walks &&
                 a.tie_bound == b.tie_bound;
        }(dm.edges[it->second]);
        differ += same ? 0 : 1;
      }
      CHECK(differ == 0);
    }
  }
}

TEST_CASE("IdentificationV2 statement kept position of a reading coordinate",
          "[identificationv2][Serial]")
{
  // Ruling P2-R39: KeptPositionAt, the one place of 'where on the kept polyline is a
  // reading coordinate' (the dump's points; P3b's run ends). Kept nodes at 0, 1, 3, 6.
  using P = std::pair<std::size_t, double>;
  const std::vector<double> ks = {0.0, 1.0, 3.0, 6.0};
  const auto at = [&](bool loop, double T, double s)
  {
    const auto k = identv2::KeptPositionAt(ks, loop, T, s);
    return P{k.segment, k.fraction};
  };
  // An open chain: inside a segment, ON a kept node (the segment that starts there, at 0),
  // its last node (the last segment at 1), before its start and beyond its end.
  CHECK(at(false, 6.0, 2.0) == P{1, 0.5});
  CHECK(at(false, 6.0, 1.0) == P{1, 0.0});
  CHECK(at(false, 6.0, 6.0) == P{2, 1.0});
  CHECK(at(false, 6.0, -1.0) == P{0, 0.0});
  CHECK(at(false, 6.0, 7.0) == P{2, 1.0});
  // A loop of length 8 (its closing chord 2): across its start, at T, ON a kept node.
  CHECK(at(true, 8.0, 7.0) == P{3, 0.5});
  CHECK(at(true, 8.0, -1.0) == P{3, 0.5});
  CHECK(at(true, 8.0, 8.0) == P{0, 0.0});
  CHECK(at(true, 8.0, 9.0) == P{1, 0.0});
  CHECK(at(true, 8.0, 3.0) == P{2, 0.0});
  // Kept nodes at one coordinate: the last one's segment; under two nodes: segment 0 at 0.
  CHECK(identv2::KeptPositionAt(std::vector<double>{0.0, 1.0, 1.0, 2.0}, false, 2.0, 1.0)
            .segment == 2);
  CHECK(identv2::KeptPositionAt(std::vector<double>{4.0}, true, 4.0, 1.0).segment == 0);
}
