// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <map>
#include <span>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2.hpp"
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2fold.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2statement.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;

//
// IDENTIFICATION v2, PACKAGE P3, COMMIT 6 (design note 10.1, 10.4, 15.3; rulings P3-R1,
// P3-R13): THE MAP'S LAYERS. The cases of the P3 reference
// test/identificationv2/provider/chip_reference_layers.py ('cases': its answers and the
// guard's calls, values and flips per site, at X = 10,000 um and shifted by 1e3 um), the
// named line, and the map read per layer: a corner of another layer coincident in plan is
// not read; a non-planar chain reads the layers it meets and is read by none.
//

namespace
{

// Every group's sites' calls, values and flips of a guard (P2's p2:plane, p2:layer,
// p2:meets-lo and p2:meets-hi: the one layer rule, P2-R27 (1)), as the reference's _rec
// counts them.
class Sites : public identv2::GuardSink
{
public:
  void OnCall(const identv2::GuardCall &call) override
  {
    auto &e = n[std::string(call.site.Info().call)];
    e[0] += 1, e[1] += static_cast<long>(call.d.size()), e[2] += call.flips;
  }
  void OnHalfTurn(const identv2::HalfTurnCall &) override {}
  std::map<std::string, std::array<long, 3>> n;
};

// Chains given by the z of their nodes (x along the chain, y 0), shifted by shift.
std::vector<std::vector<double>> Chains(const std::vector<std::vector<double>> &zs,
                                        double shift)
{
  std::vector<std::vector<double>> xyz;
  for (const auto &z : zs)
  {
    auto &c = xyz.emplace_back();
    for (std::size_t i = 0; i < z.size(); i++)
    {
      c.insert(c.end(), {10.0 * static_cast<double>(i), 0.0, z[i] + shift});
    }
  }
  return xyz;
}

// An open chain of the polyline P (x, y pairs) with s its nodes' arclengths; a V vertex
// sub-cluster of turning theta at each of at (its member's extent the vertex).
identv2::ChainReading Polyline(std::vector<double> P, std::vector<double> s,
                               std::vector<double> at = {}, double theta = 90.0)
{
  identv2::ChainReading rd;
  rd.atoms.T = s.back(), rd.atoms.P = std::move(P), rd.atoms.s = std::move(s);
  rd.guard_X = 100.0;
  for (double x : at)
  {
    identv2::SubCluster sb;
    sb.a = sb.b = sb.cen = x, sb.kind = 'V', sb.theta = theta;
    identv2::Member m;
    m.a = m.b = x, m.subs = {sb};
    rd.clusters.push_back(m);
  }
  return rd;
}

// The statement's three calls as a plain section reads them: every point code 0 with no
// seam bit; the section stretches between the members' extents; arc_length_of the identity.
identv2::StatementCalls SectionCalls()
{
  identv2::StatementCalls c;
  c.arc_length_of = [](double L) { return L; };
  c.read =
      [](const identv2::Guard &, const identv2::ChainReading &, std::span<const double> q)
  {
    identv2::PointReading o;
    const std::size_t n = q.size();
    o.code.assign(n, 0), o.theta.assign(n, 0.0), o.L.assign(n, 0.0), o.nsub.assign(n, 0);
    o.kR.assign(n, 0.0), o.band.assign(n, 0), o.mask.assign(n, 0), o.coarse.assign(n, 0);
    o.poly.assign(n, 0), o.tail.assign(n, 0),
        o.tail_cls.assign(n, identv2::TailCode::kNone);
    return o;
  };
  c.section_stretches =
      [](const identv2::Guard &, std::span<const std::array<double, 2>> ext, double T, bool)
  {
    std::vector<std::array<double, 2>> st;
    double lo = 0.0;
    for (const auto &[a, b] : ext)
    {
      st.push_back({lo, a}), lo = b;
    }
    st.push_back({lo, T});
    return st;
  };
  return c;
}

}  // namespace

TEST_CASE("IdentificationV2 provider layers are chip_reference_layers.py's",
          "[identificationv2][Serial]")
{
  // The note's 10.4 cases (one-unit z noise planar; a 1-nm rise not; planes 0.4 um apart
  // one layer, 0.6 um two, 4.74 / 4.76 um one; a bump chain over 0-4.8 um links nothing and
  // meets both layers) and P3-R13 (3)'s (a non-planar chain meeting none; one whose zhi
  // lies gL / 2 below a layer's lower bound 4.8 - 0.5 um: undecided, read inclusive: met, a
  // flip at p2:meets-lo; a layer of two planes, 0 and 0.3 um, met by a chain from 0.75 um:
  // within the link above its upper plane); every answer and count again after a rigid
  // shift of 1e3 um (the noise case's spread of two ulps at 4.8 um is lost at 1004.8 um:
  // its flip only at 0).
  using Counts = std::map<std::string, std::array<long, 3>>;
  const identv2::Guard g0(10000.0);
  const double up = std::nextafter(4.8, 10.0), dn = std::nextafter(4.8, 0.0), gL = g0.gL();
  const Counts two = {{"p2:plane", {2, 2, 0}}, {"p2:layer", {1, 1, 0}}};
  auto three = [](long lo_n, long lo_f, long hi_n)
  {
    return Counts{{"p2:plane", {3, 3, 0}},
                  {"p2:layer", {1, 1, 0}},
                  {"p2:meets-lo", {lo_n, lo_n, lo_f}},
                  {"p2:meets-hi", {hi_n, hi_n, 0}}};
  };
  const Counts wide = {{"p2:plane", {4, 4, 0}},
                       {"p2:layer", {2, 2, 0}},
                       {"p2:meets-lo", {2, 2, 0}},
                       {"p2:meets-hi", {1, 1, 0}}};
  struct Case
  {
    std::vector<std::vector<double>> z;
    std::vector<int> layer;
    std::vector<std::vector<int>> reads;
    std::vector<std::array<double, 2>> ext;
    Counts at0, at1000;
  };
  const std::vector<std::vector<int>> two_reads = {{0}, {1}};
  const std::vector<Case> cases = {
      {{{4.8, up, dn, 4.8}},
       {0},
       {{0}},
       {{dn, dn}},
       {{"p2:plane", {1, 1, 1}}},
       {{"p2:plane", {1, 1, 0}}}},
      {{{4.8, 4.8005, 4.801}},
       {-1},
       {{}},
       {},
       {{"p2:plane", {1, 1, 0}}},
       {{"p2:plane", {1, 1, 0}}}},
      {{{0.0, 0.0}, {0.4, 0.4}}, {0, 0}, {{0}, {0}}, {{0.0, 0.4}}, two, two},
      {{{0.0, 0.0}, {0.6, 0.6}}, {0, 1}, two_reads, {{0.0, 0.0}, {0.6, 0.6}}, two, two},
      {{{4.74, 4.74}, {4.76, 4.76}}, {0, 0}, {{0}, {0}}, {{4.74, 4.76}}, two, two},
      {{{0.0, 0.0}, {4.8, 4.8}, {0.0, 2.4, 4.8, 2.4, 0.0}},
       {0, 1, -1},
       {{0}, {1}, {0, 1}},
       {{0.0, 0.0}, {4.8, 4.8}},
       three(2, 0, 2),
       three(2, 0, 2)},
      {{{0.0, 0.0}, {4.8, 4.8}, {1.5, 2.0}},
       {0, 1, -1},
       {{0}, {1}, {}},
       {{0.0, 0.0}, {4.8, 4.8}},
       three(2, 0, 1),
       three(2, 0, 1)},
      {{{0.0, 0.0}, {4.8, 4.8}, {2.0, 4.3 - gL / 2}},
       {0, 1, -1},
       {{0}, {1}, {1}},
       {{0.0, 0.0}, {4.8, 4.8}},
       three(2, 1, 2),
       three(2, 1, 2)},
      {{{0.0, 0.0}, {0.3, 0.3}, {4.8, 4.8}, {0.75, 1.0, 2.0}},
       {0, 0, 1, -1},
       {{0}, {0}, {1}, {0}},
       {{0.0, 0.3}, {4.8, 4.8}},
       wide,
       wide}};
  for (std::size_t k = 0; k < cases.size(); k++)
  {
    for (const double shift : {0.0, 1000.0})
    {
      INFO("case " << k << " shift " << shift);
      const auto &c = cases[k];
      Sites sink;
      const identv2::Guard guard(10000.0, &sink);
      const auto L = identv2::LayersOf(guard, Chains(c.z, shift));
      CHECK(L.layer == c.layer);
      CHECK(L.reads == c.reads);
      REQUIRE(L.extent.size() == c.ext.size());
      for (std::size_t j = 0; j < c.ext.size(); j++)
      {
        CHECK(L.extent[j] == std::array{c.ext[j][0] + shift, c.ext[j][1] + shift});
      }
      for (std::size_t i = 0; i < c.z.size(); i++)
      {
        CHECK(L.planar[i] == (c.layer[i] >= 0 ? 1 : 0));
      }
      CHECK(sink.n == (shift == 0.0 ? c.at0 : c.at1000));
    }
  }
}

TEST_CASE("IdentificationV2 provider map is read per layer", "[identificationv2][Serial]")
{
  // Chain A along x (0..40 um) on the lower sheet; chain B on the upper sheet 4.8 um above,
  // coincident in plan, with a 90-deg vertex at (20, -3.8) um: 2 R across from A (ruling
  // P3-R1 (d): read per layer, A reads no corner of B; both on one sheet, B's corner is A's
  // context). Chain C over a bump from 0 to 4.8 um, with a vertex of its own: it links
  // nothing, reads the met layers' rows placed by its frame (here the plan's x, y) at each
  // layer's plane, then its own (its index after the met layers' chains); read by none.
  const auto A = Polyline({0, 0, 40, 0}, {0, 40});
  const auto B = Polyline({0, -3.8, 20, -3.8, 20, -23.8}, {0, 20, 40}, {20.0});
  const auto C = Polyline({0, 60, 20, 60, 20, 80}, {0, 20, 40}, {20.0});
  const auto calls = SectionCalls();
  const identv2::Guard guard(100.0);
  const std::vector<identv2::MapChain> chains = {
      {&guard, &A, &calls}, {&guard, &B, &calls}, {&guard, &C, &calls}};
  std::vector<double> q;
  for (int i = 0; i <= 40; i++)
  {
    q.push_back(i);
  }
  std::vector<std::array<double, 4>> placed;  // the chain's index, then the point
  const identv2::FramePlace place = [&](std::size_t chain, double x, double y, double z)
  {
    placed.push_back({double(chain), x, y, z});
    return std::array{x, y};
  };
  const auto &table = identv2::StatementArmTable();
  for (const double zB : {4.8, 0.0})
  {
    INFO("B at z " << zB);
    const auto xyz = Chains({{0.0, 0.0}, {zB, zB, zB}, {0.0, 4.8}}, 0.0);
    const auto L = identv2::LayersOf(guard, xyz);
    placed.clear();
    const auto pm = identv2::MapByLayer(chains, L, place, table, identv2::CtxPrune::kGrid);
    const auto oA = identv2::ReadProvider(guard, A, *pm.map[0], q, calls, pm.context[0]);
    const long hits = std::count(oA.ctx12.begin(), oA.ctx12.end(), 1);
    CHECK(pm.context[0].layer->ctx.Size() == (zB == 0.0 ? 1u : 0u));
    CHECK((zB == 0.0 ? hits > 0 : hits == 0));
    CHECK(L.reads[2] == (zB == 0.0 ? std::vector<int>{0} : std::vector<int>{0, 1}));
    CHECK(pm.non_planar.size() == 1);
    CHECK(pm.context[2].layer->ctx.Size() == 2);  // B's corner placed, then C's own
    CHECK(pm.context[2].layer->ctx.chain == std::vector<std::size_t>{1, 2});
    CHECK(pm.context[2].chain == 2u);  // after the met layers' chains (1 + 1, or 2)
    REQUIRE(placed.size() == 1);  // B's ctx row, at its layer's plane (no uncertain row)
    CHECK(placed[0] == std::array{2.0, 20.0, -3.8, zB});  // in C's frame (chain 2)
    const auto oC = identv2::ReadProvider(guard, C, *pm.map[2], q, calls, pm.context[2]);
    CHECK(std::count(oC.ctx12.begin(), oC.ctx12.end(), 1) == 0);  // 63.8 um away
    CHECK(identv2::LayerLine(L) ==
          "identification v2: layers: " +
              std::string(zB == 0.0 ? "1 (z 0 .. 0)" : "2 (z 0 .. 4.8)") +
              ", planar chains 2, non-planar chains 1 (they read the layers they meet and "
              "link "
              "none)");
  }
}

TEST_CASE("IdentificationV2 provider layers' named line on a chip's form",
          "[identificationv2][Serial]")
{
  // A flip chip's form (note 10.2, 10.4), synthetic counts: 300 chains on the lower sheet,
  // 100 on the upper 4.8 um above, none non-planar.
  std::vector<std::vector<double>> zs(300, {0.0, 0.0});
  zs.insert(zs.end(), 100, {4.8, 4.8});
  const identv2::Guard guard(10000.0);
  const auto L = identv2::LayersOf(guard, Chains(zs, 0.0));
  CHECK(L.chains[0].size() == 300);
  CHECK(L.chains[1].size() == 100);
  CHECK(identv2::LayerLine(L) ==
        "identification v2: layers: 2 (z 0 .. 4.8), planar chains 400, "
        "non-planar chains 0 (they read the layers they meet and link "
        "none)");
}

namespace
{

// One of worker A's fold fixtures (test/data/identificationv2/fold/foldpin-fixture-*.npz)
// through P1's array core, the fold decision and the chains rebuilt after it, then P2's
// statement: the seam's order on the root (identificationv2.cpp).
struct FixtureStatement
{
  identv2::EdgeClassification classification;
  identv2::ChainSet chains;
  identv2::StatementStageResult statement;
};
FixtureStatement FixtureThroughStatement(const std::string &name)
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
  const double X = col("meta").at(0), R = col("meta").at(1);
  FixtureStatement f;
  f.classification = identv2::ClassifyBoundaryTriangles(t, X, R);
  identv2::DecideFolds(f.classification, X, R);
  f.chains = identv2::RebuildChainsAfterFolds(f.classification, X, R);
  f.statement = identv2::ClassifyChains(f.classification, f.chains, X, R);
  return f;
}

}  // namespace

TEST_CASE("IdentificationV2 provider stage maps P2's chains in P2's layers",
          "[identificationv2][Serial]")
{
  // Ruling P3-R25 (Q2): the stage forms its layers from the rows P2's plane rule reads, so
  // a chain is planar where P2 read it in a plane z = const, at P2's z, and the planar
  // chains' layers are P2's PlaneLayers over those planes. Ruling P3-R24 (C): the map is
  // made with P2's own Read (its reading at P2's dump points is P2's dump's), each chain
  // placed in P2's frame; the dump holds exactly kProviderDumpFileNames.
  const auto &table = identv2::StatementArmTable();
  std::size_t chains = 0, off_plane = 0, points = 0, max_layers = 0;
  for (const std::string name :
       {"bump4", "cap2", "cap4", "nc-hang-q", "nc-red1", "stag1e-10", "tree4", "tree5"})
  {
    CAPTURE(name);
    const auto f = FixtureThroughStatement(name);
    const auto &st = f.statement;
    std::vector<std::vector<double>> raw;
    for (const auto &ch : f.chains.chains)
    {
      raw.push_back(identv2::RawRows(f.classification, ch, st.scale));
    }
    const auto pts = identv2::StatementDumpPointsOf(st, f.classification, f.chains, 1.0);
    const auto r = identv2::RunProviderStage(st, raw, pts, table);
    REQUIRE(r.readings.size() == st.chains.size());
    std::vector<double> planes;
    std::vector<std::size_t> planar;
    std::size_t n = 0;  // this fixture's dump points
    for (std::size_t k = 0; k < st.chains.size(); k++)
    {
      const auto &frame = st.chains[k].frame;
      CHECK(bool(r.layers.planar[k]) == frame.z_plane);
      CHECK(r.layers.zlo[k] == frame.z);
      if (frame.z_plane)
      {
        planes.push_back(frame.z), planar.push_back(k);
      }
      REQUIRE(r.readings[k].prov.size() == pts[k].s.size());
      CHECK(r.readings[k].statement.code == pts[k].reading.code);
      CHECK(r.readings[k].statement.mask == pts[k].reading.mask);
      n += pts[k].s.size(), off_plane += frame.z_plane ? 0 : 1;
    }
    const auto layer =
        identv2::PlaneLayers(identv2::Guard(st.X), planes, identv2::kLayerLinkUm);
    for (std::size_t i = 0; i < planar.size(); i++)
    {
      CHECK(r.layers.layer[planar[i]] == layer[i]);
    }
    chains += st.chains.size(), points += n,
        max_layers = std::max(max_layers, r.layers.extent.size());
    const auto files = identv2::ProviderDumpFiles(r, st.X, table);
    CHECK(files.size() == identv2::kProviderDumpFileNames.size());
    const auto prov = npy::ParseNpy(files.at("provider_prov.npy"));
    CHECK(prov.shape == std::vector<std::size_t>{n});
  }
  // Measured: 213 chains, 208 off the z planes (walls and bumps), 644 points; each fixture
  // one sheet at most (two sheets: the layers cases above; both chips at commit 8).
  INFO("chains " << chains << ", off the z planes " << off_plane << ", points " << points
                 << ", layers at most " << max_layers);
  CHECK((chains > off_plane && off_plane > 0 && points > 0 && max_layers == 1));
}

TEST_CASE("IdentificationV2 provider stage binds P2's own three statement calls",
          "[identificationv2][Serial]")
{
  // The review of P3's join round, MINOR-3: no stage sample reaches a sub-cluster where a
  // stale arc_length_of would differ, so the binding itself is checked (ruling P3-R9): the
  // stage's three calls hold P2's Read, SectionStretches and ArcLengthOf.
  const auto calls = identv2::ProviderStageCalls();
  const auto *read = calls.read.target<decltype(&identv2::Read)>();
  const auto *stretches =
      calls.section_stretches.target<decltype(&identv2::SectionStretches)>();
  const auto *arc = calls.arc_length_of.target<decltype(&identv2::ArcLengthOf)>();
  REQUIRE(read != nullptr);
  REQUIRE(stretches != nullptr);
  REQUIRE(arc != nullptr);
  CHECK(*read == &identv2::Read);
  CHECK(*stretches == &identv2::SectionStretches);
  CHECK(*arc == &identv2::ArcLengthOf);
}

TEST_CASE("IdentificationV2 fold page's form stop is a named stop of the seam",
          "[identificationv2][Serial]")
{
  // P2's ERRATA E12, ruling P3-R24 (C): the fold page's FormStop throws the named type the
  // seam catches (FoldFormStop), here at I2 (the interface surface's sub-edges out of
  // order) and at I1 (a DIEL-UNDECIDED edge not among them); the seam's StopOnRootText
  // stops every process with the root's text, and with none (empty) goes on.
  using Catch::Matchers::ContainsSubstring;
  identv2::EdgeClassification c;
  c.node = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {2.0, 0.0, 0.0}};
  c.diel_edge = {{0, 1}};
  c.diel_class = {identv2::kClassDielUndecided};
  c.diel_m = {0};
  c.surface_edge = {{1, 2}, {0, 1}};
  const auto stop_of = [&c]()
  {
    try
    {
      identv2::DecideFolds(c, 100.0, 1.0);
    }
    catch (const identv2::FoldFormStop &err)
    {
      return std::string(err.what());
    }
    return std::string();
  };
  const std::string what = stop_of();
  CHECK_THAT(what, ContainsSubstring("the form stops at I2"));
  c.surface_edge = {{0, 2}, {1, 2}};
  c.surface_edge_tri_offsets = {0, 0, 0};
  CHECK_THAT(stop_of(), ContainsSubstring("the form stops at I1"));
  CHECK_NOTHROW(identv2::StopOnRootText(MPI_COMM_WORLD, ""));
  CHECK_THROWS_WITH(identv2::StopOnRootText(MPI_COMM_WORLD, what),
                    ContainsSubstring("the form stops at I2"));
}

TEST_CASE("IdentificationV2 seam's root-only stop text stops every process",
          "[identificationv2][Serial][Parallel]")
{
  // The review of P3's join round, MINOR-2: when only the root holds the stop's text, every
  // process throws with the root's text; a text held off the root alone stops no process.
  using Catch::Matchers::ContainsSubstring;
  MPI_Comm comm = MPI_COMM_WORLD;
  const bool root = Mpi::Root(comm);
  const std::string text = "identification v2: the root's named stop";
  CHECK_THROWS_WITH(identv2::StopOnRootText(comm, root ? text : std::string()),
                    ContainsSubstring(text));
  CHECK_NOTHROW(identv2::StopOnRootText(comm, root ? std::string() : text));
}

TEST_CASE("IdentificationV2 provider map places a point in each chain's own frame",
          "[identificationv2][Serial]")
{
  // Commit 6's gap (REPORT 195): each non-planar chain has its own frame; the stage's
  // FramePlace is P2's ChainFrame of the chain it is given (x . e1, x . e2).
  std::vector<identv2::StatementChainResult> chains(2);
  chains[1].frame.z_plane = false;
  chains[1].frame.e1 = {0.0, 0.0, -1.0};
  chains[1].frame.e2 = {0.5, 0.25, 0.0};
  const auto place = identv2::FramePlaceOf(chains);
  CHECK(place(0, 3.0, 4.0, 5.0) == std::array{3.0, 4.0});
  CHECK(place(1, 3.0, 4.0, 5.0) == std::array{-5.0, 2.5});
  // MINORS-OWED 30: a TILTED plane (its unit vectors' components all inexact): the place is
  // P2's own projection FrameAlong bit for bit, as the statement projects a node, and the
  // in-order sum the stage wrote before (x e[0] + y e[1] + z e[2], unfused: the products
  // held in volatiles, as this test file is not compiled with contraction off).
  const double c = std::cos(0.3), s = std::sin(0.3), t = std::cos(1.1), w = std::sin(1.1);
  chains[1].frame.e1 = {c * t, c * w, -s};
  chains[1].frame.e2 = {-w, t, 0.0};
  const auto tilted = identv2::FramePlaceOf(chains);
  for (const auto &p : {std::array{3.0, 4.0, 5.0}, std::array{-1234.567, 0.1, 4.8},
                        std::array{1e-9, -7e3, 2.4}})
  {
    const auto uv = tilted(1, p[0], p[1], p[2]);
    const auto &e1 = chains[1].frame.e1, &e2 = chains[1].frame.e2;
    CHECK(std::bit_cast<std::uint64_t>(uv[0]) ==
          std::bit_cast<std::uint64_t>(identv2::FrameAlong(p, e1)));
    CHECK(std::bit_cast<std::uint64_t>(uv[1]) ==
          std::bit_cast<std::uint64_t>(identv2::FrameAlong(p, e2)));
    volatile double m0 = p[0] * e1[0], m1 = p[1] * e1[1], m2 = p[2] * e1[2];
    const double in_order = (m0 + m1) + m2;
    CHECK(std::bit_cast<std::uint64_t>(uv[0]) == std::bit_cast<std::uint64_t>(in_order));
  }
}
