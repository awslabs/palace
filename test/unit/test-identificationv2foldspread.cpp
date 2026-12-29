// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the fold decision over the root's spread (identificationv2fold.cpp,
// kind kFoldSections): each undecided edge's flood made on the root, the rest of its
// reading on a rank from the packed flood and the guard's state after it, against the
// one-by-one loop: every member of every reading to the bit and the classes after. The
// fold page's fixture layouts (hand-made, with hanging nodes, trees and bumps). Run at 1,
// 2 and 8 ranks: every rank opens the spread; the root alone decides.

#include <cstdint>
#include <cstring>
#include <filesystem>
#include <map>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2fold.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2spread.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

using Arrays = std::map<std::string, npy::NpyArray>;

std::vector<double> Col(const Arrays &a, const std::string &k)
{
  return npy::Float64Values(a.at(k));
}

// A fixture's boundary triangles (its bt__ arrays) and its X, R (its meta).
BoundaryTriangles FixtureTriangles(const std::string &name, double &X, double &R)
{
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "fold";
  const Arrays a = npy::ReadNpz(dir / ("foldpin-fixture-" + name + ".npz"));
  BoundaryTriangles t;
  t.xyz = Col(a, "bt__xyz");
  for (const double v : Col(a, "bt__attr"))
  {
    t.attribute.push_back(static_cast<int>(v));
  }
  for (const double v : Col(a, "bt__kind"))
  {
    t.kind.push_back(static_cast<std::uint8_t>(v));
  }
  for (const double v : Col(a, "bt__material"))
  {
    t.material.push_back(static_cast<int>(v));
  }
  X = Col(a, "meta").at(0), R = Col(a, "meta").at(1);
  return t;
}

bool SameBits(double a, double b)
{
  return std::memcmp(&a, &b, sizeof(double)) == 0;
}

bool SameReading(const FoldReading &a, const FoldReading &b)
{
  bool margins = a.margins.size() == b.margins.size();
  for (std::size_t i = 0; margins && i < a.margins.size(); i++)
  {
    margins = a.margins[i].site == b.margins[i].site &&
              SameBits(a.margins[i].inside_max, b.margins[i].inside_max) &&
              SameBits(a.margins[i].outside_min, b.margins[i].outside_min) &&
              a.margins[i].inside == b.margins[i].inside;
  }
  return margins && a.edge == b.edge && a.diel == b.diel && a.ends == b.ends &&
         a.answer == b.answer && a.kind == b.kind && a.after == b.after &&
         a.code_at_M == b.code_at_M && a.orient == b.orient && a.nseg == b.nseg &&
         a.nV == b.nV && a.nkept == b.nkept && a.branch == b.branch &&
         SameBits(a.turn_deg, b.turn_deg) && SameBits(a.kept_length, b.kept_length) &&
         a.branch_tie == b.branch_tie && a.walks == b.walks && a.tie_bound == b.tie_bound;
}

}  // namespace

TEST_CASE("IdentificationV2 fold spread: the readings over the ranks are the one-by-one "
          "loop's to the bit",
          "[identificationv2][Serial][Parallel]")
{
  const bool root = Mpi::Root(Mpi::World());
  std::size_t readings = 0;
  for (const std::string name :
       {"nc-hang-q", "nc-red1", "tree4", "tree5", "bump4", "stag1e-10"})
  {
    CAPTURE(name);
    double X = 0.0, R = 0.0;
    const BoundaryTriangles t = FixtureTriangles(name, X, R);
    EdgeClassification c0 = ClassifyBoundaryTriangles(t, X, R), c1 = c0;
    const FoldDecision one = DecideFolds(c0, X, R);
    RootSpread spread(Mpi::World());
    FoldDecision over;
    if (root)
    {
      over = DecideFolds(c1, X, R, &spread);
    }
    spread.Finish();
    if (root)
    {
      REQUIRE(over.edges.size() == one.edges.size());
      std::size_t equal = 0;
      for (std::size_t i = 0; i < one.edges.size(); i++)
      {
        equal += SameReading(one.edges[i], over.edges[i]);
      }
      CHECK(equal == one.edges.size());
      CHECK(c1.edge_class == c0.edge_class);
      CHECK(c1.diel_class == c0.diel_class);
      readings += one.edges.size();
    }
  }
  CHECK((!root || readings > 0));
}
