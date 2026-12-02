// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, the statement stage on a mesh: the profile line of version
// 1 (ruling P2-R2; design note 8.4).

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2.hpp"
#include "models/identificationv2statement.hpp"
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
};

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

TEST_CASE("IdentificationV2 statement stage lists chains off the z planes (temporary stop)",
          "[identificationv2][Serial]")
{
  // Ruling P2-R27 (2), TEMPORARY (the integration round wires the fold page's frame of a
  // plane and removes it): a chain whose z spreads beyond the length guard is listed in
  // non_planar and not read; the seam stops on it. The chains in a plane are read.
  HandChains hand;
  hand.Add({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {10.0, 10.0, 0.0}});
  hand.Add({{0.0, 20.0, 0.0}, {10.0, 20.0, 1.0}, {20.0, 20.0, 2.0}});
  const auto stage = identv2::ClassifyChains(hand.classification, hand.chains, 100.0, 1.9);
  CHECK(stage.non_planar == std::vector<std::size_t>{1});
  CHECK((!stage.chains[1].frame.planar && !stage.chains[1].frame.z_plane));
  CHECK(stage.chains[1].reading.atoms.P.empty());
  CHECK(stage.chains[0].frame.planar);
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
  // and recorded in stage.json), never reversed; a chain off the z planes is not read.
  CHECK(identv2::StatementChainsMetalOnRight(stage) == 0);
  CHECK(identv2::StatementChainsMetalOnRight(read) == 1);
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

TEST_CASE("IdentificationV2 seam stops by name on chains off the z planes (temporary stop)",
          "[identificationv2][Serial]")
{
  // Ruling P2-R27 (2), TEMPORARY: THE INTEGRATION ROUND REMOVES THIS STOP when it wires the
  // fold page's frame of a plane (a design with an air bridge or a bump's rim must not stop
  // a run on our main).
  using Catch::Matchers::ContainsSubstring;
  CHECK_NOTHROW(identv2::StopOnChainsOffZPlanes(0));
  CHECK_THROWS_WITH(
      identv2::StopOnChainsOffZPlanes(3),
      ContainsSubstring("IDENTIFICATION v2 STOP (ruling P2-R27, temporary): 3 "
                        "chains do not lie in a plane z = const"));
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
  const auto files =
      identv2::StatementDumpFiles(identv2::StatementDumpArrays(stage, points), folds);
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
}
