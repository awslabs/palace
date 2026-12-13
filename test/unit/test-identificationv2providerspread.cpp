// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the provider stage over the root's spread
// (identificationv2context.cpp, kind kUncertainCorners): every chain's uncertain corners in
// blocks of members and its seam read on the ranks, against the stage without a spread:
// every layer's uncertain rows and every chain's provider reading by their bytes. The fold
// page's fixture layouts through the edge stage, the fold decision and the class statement.
// Run at 1, 2 and 8 ranks: every rank opens the spread; the root alone runs the stage with
// it.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <span>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2.hpp"
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2fold.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2statement.hpp"
#include "models/identificationv2statementconstants.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

struct FixtureStatement
{
  EdgeClassification classification;
  ChainSet chains;
  StatementStageResult statement;
};

FixtureStatement FixtureThroughStatement(const std::string &name)
{
  const auto a =
      npy::ReadNpz(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "fold" / ("foldpin-fixture-" + name + ".npz"));
  const auto col = [&](const char *k) { return npy::Float64Values(a.at(k)); };
  BoundaryTriangles t;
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
  f.classification = ClassifyBoundaryTriangles(t, X, R);
  DecideFolds(f.classification, X, R);
  f.chains = RebuildChainsAfterFolds(f.classification, X, R);
  f.statement = ClassifyChains(f.classification, f.chains, X, R);
  return f;
}

bool SameBits(const std::vector<double> &a, const std::vector<double> &b)
{
  return a.size() == b.size() &&
         std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
}

}  // namespace

TEST_CASE("IdentificationV2 provider spread: the uncertain corners over the ranks are the "
          "stage's without it, by their bytes",
          "[identificationv2][Serial][Parallel]")
{
  const auto &table = StatementArmTable();
  const bool root = Mpi::Root(Mpi::World());
  std::size_t chains = 0;
  long rows = 0;
  for (const std::string name :
       {"bump4", "cap2", "cap4", "nc-hang-q", "nc-red1", "stag1e-10", "tree4", "tree5"})
  {
    CAPTURE(name);
    const auto f = FixtureThroughStatement(name);
    const auto &st = f.statement;
    std::vector<std::vector<double>> raw;
    for (const auto &ch : f.chains.chains)
    {
      raw.push_back(RawRows(f.classification, ch, st.scale));
    }
    const auto pts = StatementDumpPointsOf(st, f.classification, f.chains, 1.0);
    const auto one = RunProviderStage(st, raw, pts, table);
    RootSpread spread(Mpi::World());
    ProviderStageResult over;
    if (root)
    {
      over = RunProviderStage(st, raw, pts, table, &spread);
    }
    spread.Finish();
    if (!root)
    {
      continue;
    }
    REQUIRE(over.maps.layers.size() == one.maps.layers.size());
    for (std::size_t k = 0; k < one.maps.layers.size(); k++)
    {
      const auto &u = one.maps.layers[k].corners.unc, &v = over.maps.layers[k].corners.unc;
      CHECK((SameBits(u.x, v.x) && SameBits(u.y, v.y) && SameBits(u.th, v.th) &&
             SameBits(u.convex, v.convex) && SameBits(u.vertex, v.vertex) &&
             SameBits(u.s, v.s) && SameBits(u.ra, v.ra) && u.chain == v.chain));
      rows += static_cast<long>(u.Size());
    }
    REQUIRE(over.readings.size() == one.readings.size());
    for (std::size_t k = 0; k < one.readings.size(); k++)
    {
      CHECK(over.readings[k].prov == one.readings[k].prov);
      CHECK(SameBits(over.readings[k].prov_c, one.readings[k].prov_c));
      CHECK(over.readings[k].prov_hits == one.readings[k].prov_hits);
    }
    chains += one.readings.size();
  }
  CAPTURE(rows);
  CHECK((!root || chains > 0));
}

TEST_CASE("IdentificationV2 provider spread: hand-made chains' uncertain corners over the "
          "ranks are the layer's without it, by their bytes",
          "[identificationv2][Serial][Parallel]")
{
  // A sawtooth and a fine polygon (open and closed; rows x, y in R), each chain's context
  // the other's nodes: members with risks and seams, so both parts of the uncertain
  // corners are read.
  StatementInput in;
  std::vector<double> saw, gon;
  for (int k = 0; k <= 16; k++)
  {
    saw.push_back(k * 1.5), saw.push_back(-12.0 + ((k % 2) ? 1.0 : 0.0));
  }
  for (int k = 0; k < 24; k++)
  {
    gon.push_back(30.0 + 6.0 * std::cos(k * 3.14159265358979323846 / 12.0));
    gon.push_back(6.0 * std::sin(k * 3.14159265358979323846 / 12.0));
  }
  in.chains.push_back({saw, false, true});
  in.chains.push_back({gon, true, false});
  in.others = {gon, saw};
  const std::vector<ChainReading> readings = Classify(in);
  const Guard guard(readings.at(0).guard_X);
  const StatementCalls calls = ProviderStageCalls();
  std::vector<MapChain> chains;
  for (const ChainReading &r : readings)
  {
    chains.push_back({&guard, &r, &calls});
  }
  const auto &table = StatementArmTable();
  const LayerMaps one = MapLayer(chains, table, CtxPrune::kGrid);
  const bool root = Mpi::Root(Mpi::World());
  RootSpread spread(Mpi::World());
  LayerMaps over;
  if (root)
  {
    over = MapLayer(chains, table, CtxPrune::kGrid, &spread);
  }
  spread.Finish();
  if (root)
  {
    const auto &u = one.corners.unc, &v = over.corners.unc;
    CHECK(u.Size() > 0);
    CHECK((SameBits(u.x, v.x) && SameBits(u.y, v.y) && SameBits(u.th, v.th) &&
           SameBits(u.convex, v.convex) && SameBits(u.vertex, v.vertex) &&
           SameBits(u.s, v.s) && SameBits(u.ra, v.ra) && u.chain == v.chain));
  }
}

namespace
{

// The nodes of a closed polygon P (its corners as rows x, y) about every 1 um, as a mesh's.
std::vector<double> Noded(const std::vector<double> &P)
{
  std::vector<double> out;
  for (std::size_t k = 0; k < P.size(); k += 2)
  {
    const double x0 = P[k], y0 = P[k + 1];
    const double x1 = P[(k + 2) % P.size()], y1 = P[(k + 3) % P.size()];
    const int n = std::max(1, static_cast<int>(std::lround(std::hypot(x1 - x0, y1 - y0))));
    for (int j = 0; j < n; j++)
    {
      out.push_back(x0 + (x1 - x0) * j / n), out.push_back(y0 + (y1 - y0) * j / n);
    }
  }
  return out;
}

// Hand-made closed chains in statement um, counter-clockwise (the metal inside), one input
// each, noded about every 1 um: an L, a pad with a trace, and bars with a bump or a dent
// of slope 4, 12, 30 and 60 degrees on one side (up to 30 degrees, both parts of the
// uncertain corners give positions).
std::vector<std::vector<double>> CornerShapes()
{
  std::vector<std::vector<double>> shapes = {
      {0, 0, 24, 0, 24, 8, 8, 8, 8, 24, 0, 24},
      {0, 0, 20, 0, 20, 7.5, 50, 7.5, 50, 12.5, 20, 12.5, 20, 20, 0, 20}};
  for (const double deg : {4.0, 12.0, 30.0, 60.0})
  {
    for (const double sign : {1.0, -1.0})
    {
      const double h = sign * 5.0 * std::tan(deg * 3.14159265358979323846 / 180.0);
      shapes.push_back({0, 0, 80, 0, 80, 12, 45, 12, 40, 12 + h, 35, 12, 0, 12});
    }
  }
  for (auto &P : shapes)
  {
    P = Noded(P);
  }
  return shapes;
}

// The provider stage's calls but a read without the seam mask: no seam part's position.
StatementCalls NoSeamCalls()
{
  StatementCalls calls = ProviderStageCalls();
  calls.read =
      [](const Guard &guard, const ChainReading &reading, std::span<const double> q)
  {
    PointReading o = Read(guard, reading, q);
    o.mask.assign(o.mask.size(), 0);
    return o;
  };
  return calls;
}

// The provider stage's calls but a read with the concave seam's bit on every point: a
// seam part's position wherever the read is a section's.
StatementCalls SeamEverywhereCalls()
{
  StatementCalls calls = ProviderStageCalls();
  calls.read =
      [](const Guard &guard, const ChainReading &reading, std::span<const double> q)
  {
    PointReading o = Read(guard, reading, q);
    for (auto &m : o.mask)
    {
      m |= kSeamConc;
    }
    return o;
  };
  return calls;
}

bool SameRows(const CornerRows &u, const CornerRows &v)
{
  return SameBits(u.x, v.x) && SameBits(u.y, v.y) && SameBits(u.th, v.th) &&
         SameBits(u.convex, v.convex) && SameBits(u.vertex, v.vertex) &&
         SameBits(u.s, v.s) && SameBits(u.ra, v.ra) && u.chain == v.chain;
}

// One shape's chain read by Classify, its guard of the reading's X.
struct ShapeChain
{
  std::vector<ChainReading> readings;
  Guard guard;
  explicit ShapeChain(const std::vector<double> &P)
    : readings(Classify(StatementInput{{{P, true, true}}, {{}}, 0.0})),
      guard(readings.at(0).guard_X)
  {
  }
};

}  // namespace

TEST_CASE("IdentificationV2 provider spread: hand-made chains whose members' part and seam "
          "part both give positions are the layer's without the spread, by their bytes",
          "[identificationv2][Serial][Parallel]")
{
  // Each chain's two parts read alone first (the members' part with a read without the
  // seam mask; the seam part with the map's risks emptied): on some chain both give
  // positions, so the order in which a chain's parts come back from the ranks is read.
  const auto &table = StatementArmTable();
  const StatementCalls calls = ProviderStageCalls(), no_seam = NoSeamCalls();
  const bool root = Mpi::Root(Mpi::World());
  int both = 0;
  const auto shapes = CornerShapes();
  for (std::size_t k = 0; k < shapes.size(); k++)
  {
    const std::vector<double> &P = shapes[k];
    const ShapeChain s(P);
    const std::vector<MapChain> chains = {{&s.guard, &s.readings.at(0), &calls}};
    const LayerMaps one = MapLayer(chains, table, CtxPrune::kGrid);
    const CornerRows own = CtxCorners(s.guard, s.readings[0], {}, calls);
    ProviderMap bare = one.maps.at(0);
    for (auto &r : bare.risks)
    {
      r.clear();
    }
    const auto members =
        UncertainCorners(s.guard, s.readings[0], one.maps[0], own, no_seam);
    const auto seam = UncertainCorners(s.guard, s.readings[0], bare, own, calls);
    CAPTURE(k, members.Size(), seam.Size(), one.corners.unc.Size());
    CHECK(members.Size() + seam.Size() == one.corners.unc.Size());
    both += (members.Size() > 0 && seam.Size() > 0) ? 1 : 0;
    RootSpread spread(Mpi::World());
    LayerMaps over;
    if (root)
    {
      over = MapLayer(chains, table, CtxPrune::kGrid, &spread);
    }
    spread.Finish();
    CHECK((!root || SameRows(one.corners.unc, over.corners.unc)));
  }
  CHECK(both > 0);
}

TEST_CASE("IdentificationV2 provider spread: chains whose calls are not the provider "
          "stage's own are read one by one, with their own calls",
          "[identificationv2][Serial][Parallel]")
{
  // The kernel binds ProviderStageCalls on its rank, so a chain read with other calls does
  // not go over the ranks: here a read with a seam's bit on every point, whose rows differ
  // from the provider stage's, with the spread as without it.
  CHECK(IsProviderStageCalls(ProviderStageCalls()));
  CHECK(!IsProviderStageCalls(StatementCalls{}));
  for (int k = 0; k < 5; k++)
  {
    CAPTURE(k);
    StatementCalls c = ProviderStageCalls();
    if (k == 0)
    {
      c.read = SeamEverywhereCalls().read;
    }
    else if (k == 1)
    {
      c.section_stretches = [](const Guard &g, std::span<const std::array<double, 2>> ext,
                               double T, bool closed)
      { return SectionStretches(g, ext, T, closed); };
    }
    else if (k == 2)
    {
      c.arc_length_of = [](double L_um) { return ArcLengthOf(L_um); };
    }
    else if (k == 3)
    {
      c.read_bands = [](const Guard &g, const ChainReading &r)
      { return ReadBandsOf(g, r); };
    }
    else
    {
      c.read_with_bands = nullptr;
    }
    CHECK(!IsProviderStageCalls(c));
  }
  const auto &table = StatementArmTable();
  const StatementCalls calls = ProviderStageCalls(), seamed = SeamEverywhereCalls();
  const bool root = Mpi::Root(Mpi::World());
  int differ = 0;
  for (const std::vector<double> &P : CornerShapes())
  {
    const ShapeChain s(P);
    const std::vector<MapChain> chains = {{&s.guard, &s.readings.at(0), &seamed}};
    const std::vector<MapChain> stage = {{&s.guard, &s.readings.at(0), &calls}};
    const LayerMaps one = MapLayer(chains, table, CtxPrune::kGrid);
    differ += SameRows(one.corners.unc, MapLayer(stage, table, CtxPrune::kGrid).corners.unc)
                  ? 0
                  : 1;
    RootSpread spread(Mpi::World());
    LayerMaps over;
    if (root)
    {
      over = MapLayer(chains, table, CtxPrune::kGrid, &spread);
    }
    spread.Finish();
    CAPTURE(P.size(), one.corners.unc.Size(), over.corners.unc.Size());
    CHECK((!root || SameRows(one.corners.unc, over.corners.unc)));
  }
  CHECK(differ > 0);
}
