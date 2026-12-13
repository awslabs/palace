// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the provider stage over the root's spread
// (identificationv2context.cpp, kind kUncertainCorners): every chain's uncertain corners in
// blocks of members and its seam read on the ranks, against the stage without a spread:
// every layer's uncertain rows and every chain's provider reading by their bytes. The fold
// page's fixture layouts through the edge stage, the fold decision and the class statement.
// Run at 1, 2 and 8 ranks: every rank opens the spread; the root alone runs the stage with
// it.

#include <cmath>
#include <cstring>
#include <filesystem>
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
