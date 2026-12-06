// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2geometry.hpp"
#include "utils/npyarray.hpp"

// Identification v2, package P1: THE CHAIN BUILDER (design note 2) on the array core's
// output: chains, ends, junctions, loops, fixed nodes, the direction (C4), the provisional
// loop start, the filter on whole chains and the metal-side counter (ruling P1-R1).

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

constexpr double kR = 1.9;

// A triangle of the given kind, no domain materials.
void Add(BoundaryTriangles &t, const std::array<Point3, 3> &corners, int attribute,
         std::uint8_t kind)
{
  for (const auto &x : corners)
  {
    t.xyz.insert(t.xyz.end(), x.begin(), x.end());
  }
  t.attribute.push_back(attribute);
  t.kind.push_back(kind);
  t.material.insert(t.material.end(), {-1, -1});
}

// The welded positions of a chain's raw nodes, in its walk order.
std::vector<Point3> Walk(const EdgeClassification &c, const EdgeChain &ch)
{
  std::vector<Point3> x;
  for (const auto v : ch.node)
  {
    x.push_back(c.node[v]);
  }
  return x;
}

// The unit square [0, 1]^2 at z = 0 as two metal triangles of attribute 1.
void Square(BoundaryTriangles &t)
{
  Add(t, {{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}}, 1, kKindMetal);
  Add(t, {{{0, 0, 0}, {1, 1, 0}, {0, 1, 0}}}, 1, kKindMetal);
}

fs::path DataDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
}

// One mesh of a T7 input file (tag "ref" or "nc"), as the edge stage's T7 case reads it.
BoundaryTriangles FromArrays(const std::map<std::string, npy::NpyArray> &a,
                             const std::string &tag, double &X, double &R)
{
  BoundaryTriangles t;
  t.xyz = npy::Float64Values(a.at(tag + "__xyz"));
  for (const double v : npy::Float64Values(a.at(tag + "__attr")))
  {
    t.attribute.push_back(static_cast<int>(v));
  }
  for (const double v : npy::Float64Values(a.at(tag + "__kind")))
  {
    t.kind.push_back(static_cast<std::uint8_t>(v));
  }
  for (const double v : npy::Float64Values(a.at(tag + "__material")))
  {
    t.material.push_back(static_cast<int>(v));
  }
  const auto meta = npy::Float64Values(a.at(tag + "__meta"));
  X = meta.at(0);
  R = meta.at(1);
  return t;
}

// A chain set as P1's oracle file writes it (tools/make_t7_chains.py of lane idv2-p1): per
// chain its raw and kept positions, each sorted; the chains in the order of their sorted
// raw positions; the loop flag; the two end kinds sorted (a loop 0, 0).
std::map<std::string, std::vector<double>> OracleRows(const EdgeClassification &c,
                                                      const ChainSet &set)
{
  struct Row
  {
    std::vector<Point3> raw, kept;
    bool loop;
    std::array<int, 2> ends;
  };
  std::vector<Row> rows;
  for (const auto &ch : set.chains)
  {
    Row r{Walk(c, ch), {}, ch.loop, {ch.ends[0], ch.ends[1]}};
    for (const auto k : ch.kept)
    {
      r.kept.push_back(c.node[ch.node[k]]);
    }
    std::sort(r.raw.begin(), r.raw.end());
    std::sort(r.kept.begin(), r.kept.end());
    std::sort(r.ends.begin(), r.ends.end());
    rows.push_back(std::move(r));
  }
  std::sort(rows.begin(), rows.end(),
            [](const Row &a, const Row &b) { return a.raw < b.raw; });
  std::map<std::string, std::vector<double>> out = {
      {"raw_offsets", {0.0}}, {"raw_xyz", {}}, {"kept_offsets", {0.0}},
      {"kept_xyz", {}},       {"loop", {}},    {"ends", {}}};
  for (const Row &r : rows)
  {
    for (const auto &[points, key] : {std::pair{&r.raw, "raw"}, std::pair{&r.kept, "kept"}})
    {
      for (const auto &x : *points)
      {
        out[std::string(key) + "_xyz"].insert(out[std::string(key) + "_xyz"].end(),
                                              x.begin(), x.end());
      }
      auto &offsets = out[std::string(key) + "_offsets"];
      offsets.push_back(offsets.back() + double(points->size()));
    }
    out["loop"].push_back(r.loop ? 1.0 : 0.0);
    out["ends"].insert(out["ends"].end(), {double(r.ends[0]), double(r.ends[1])});
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 chains: a sheet's loop, its start, direction and fixed nodes",
          "[identificationv2][Serial]")
{
  // The square: one loop, the metal on its left (counter-clockwise), from its smallest
  // kept node (the provisional start, flagged 0), every corner kept.
  BoundaryTriangles t;
  Square(t);
  const auto c = ClassifyBoundaryTriangles(t, 1.0, kR);
  const auto set = BuildChains(c, 1.0, kR);
  REQUIRE(set.chains.size() == 1);
  const auto &ch = set.chains[0];
  CHECK(ch.loop);
  CHECK(ch.start_rule == 0);
  CHECK(Walk(c, ch) == std::vector<Point3>{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}});
  CHECK(ch.kept == std::vector<std::size_t>{0, 1, 2, 3});
  CHECK(ch.fixed == std::vector<std::uint8_t>(4, 0));
  CHECK(ch.ends == std::array<std::int8_t, 2>{kEndNone, kEndNone});
  CHECK((set.loops == 1 && set.raw_nodes == 4 && set.kept_nodes == 4));
  CHECK(set.metal_side_nodes == 0);

  // A 2 x 1 sheet whose lower right triangle carries metal attribute 2: the pieces on its
  // lower and right sides change attribute (no edge class changes since the port bit left,
  // decision 2493), so the lower side's collinear middle node is FIXED and kept, the upper
  // side's middle node is removed; the change nodes are fixed, nothing else.
  BoundaryTriangles s;
  Add(s, {{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}}, 1, kKindMetal);
  Add(s, {{{0, 0, 0}, {1, 1, 0}, {0, 1, 0}}}, 1, kKindMetal);
  Add(s, {{{1, 0, 0}, {2, 0, 0}, {2, 1, 0}}}, 2, kKindMetal);
  Add(s, {{{1, 0, 0}, {2, 1, 0}, {1, 1, 0}}}, 1, kKindMetal);
  const auto cs = ClassifyBoundaryTriangles(s, 2.0, kR);
  const auto sp = BuildChains(cs, 2.0, kR);
  REQUIRE(sp.chains.size() == 1);
  const auto &lp = sp.chains[0];
  CHECK(Walk(cs, lp) ==
        std::vector<Point3>{
            {0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {2, 1, 0}, {1, 1, 0}, {0, 1, 0}});
  CHECK(lp.fixed == std::vector<std::uint8_t>{0, 1, 0, 1, 0, 0});
  CHECK(lp.kept == std::vector<std::size_t>{0, 1, 2, 3, 5});
  CHECK((cs.metal_attribute[lp.piece[1]] == 2 && cs.edge_class[lp.piece[1]] == kClassS));

  // The square whose lower right triangle carries attribute 2: the change nodes are the
  // loop's start and node 2, so the closing pair of pieces (the last and the first) fixes
  // node 0.
  BoundaryTriangles q;
  Add(q, {{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}}, 2, kKindMetal);
  Add(q, {{{0, 0, 0}, {1, 1, 0}, {0, 1, 0}}}, 1, kKindMetal);
  const auto cq = ClassifyBoundaryTriangles(q, 1.0, kR);
  const auto sq = BuildChains(cq, 1.0, kR);
  REQUIRE(sq.chains.size() == 1);
  CHECK(sq.chains[0].fixed == std::vector<std::uint8_t>{1, 0, 1, 0});

  // MINOR-3 of the code review: the start is the smallest KEPT node, not the smallest raw
  // node: the square's left side carries a node at x = -tol / 4, the loop's smallest raw
  // node, within the tolerance of its chord, so the filter removes it.
  const double tol = FilterTolerance(1.0, kR);
  BoundaryTriangles m;
  Add(m, {{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}}, 1, kKindMetal);
  Add(m, {{{0, 0, 0}, {1, 1, 0}, {-0.25 * tol, 0.5, 0}}}, 1, kKindMetal);
  Add(m, {{{-0.25 * tol, 0.5, 0}, {1, 1, 0}, {0, 1, 0}}}, 1, kKindMetal);
  const auto cm = ClassifyBoundaryTriangles(m, 1.0, kR);
  const auto sm = BuildChains(cm, 1.0, kR);
  REQUIRE(sm.chains.size() == 1);
  const auto &lm = sm.chains[0];
  CHECK(cm.node[0] == Point3{-0.25 * tol, 0.5, 0});
  CHECK((lm.node.size() == 5 && lm.kept.size() == 4 && lm.start_rule == 0));
  CHECK((lm.kept[0] == 0 && Walk(cm, lm)[0] == Point3{0, 0, 0}));
}

TEST_CASE("IdentificationV2 chains: ends at contacts and at junctions",
          "[identificationv2][Serial]")
{
  // The square against a truncation face on its side x = 1: that side is C, its two nodes
  // are contacts, the other three sides one OPEN chain, END at both ends, the metal on the
  // left (so it runs from (1, 1, 0)).
  BoundaryTriangles t;
  Square(t);
  Add(t, {{{1, 0, 0}, {1, 1, 0}, {1, 0.5, 1}}}, 3, kKindTruncation);
  const auto c = ClassifyBoundaryTriangles(t, 1.0, kR);
  const auto set = BuildChains(c, 1.0, kR);
  REQUIRE(set.chains.size() == 1);
  CHECK_FALSE(set.chains[0].loop);
  CHECK(Walk(c, set.chains[0]) ==
        std::vector<Point3>{{1, 1, 0}, {0, 1, 0}, {0, 0, 0}, {1, 0, 0}});
  CHECK(set.chains[0].ends == std::array<std::int8_t, 2>{kEndEnd, kEndEnd});
  CHECK(set.chains[0].kept == std::vector<std::size_t>{0, 1, 2, 3});
  CHECK((set.end_ends == 2 && set.junction_ends == 0 && set.loops == 0));

  // The square folded up along x = 1 by a second square in the plane x = 1: the fold is
  // m = 2, not opposite, so UNDECIDED (ruling R16): its nodes are contacts and both
  // sheets' other sides END there. The vertical one is off one plane: C4, from its smaller
  // end.
  BoundaryTriangles f;
  Square(f);
  Add(f, {{{1, 0, 0}, {1, 1, 0}, {1, 1, 1}}}, 1, kKindMetal);
  Add(f, {{{1, 0, 0}, {1, 1, 1}, {1, 0, 1}}}, 1, kKindMetal);
  const auto cf = ClassifyBoundaryTriangles(f, 1.0, kR);
  const auto fold = BuildChains(cf, 1.0, kR);
  REQUIRE(fold.chains.size() == 2);
  CHECK(Walk(cf, fold.chains[0]) ==
        std::vector<Point3>{{1, 0, 0}, {1, 0, 1}, {1, 1, 1}, {1, 1, 0}});
  CHECK(Walk(cf, fold.chains[1]) ==
        std::vector<Point3>{{1, 1, 0}, {0, 1, 0}, {0, 0, 0}, {1, 0, 0}});
  CHECK((fold.end_ends == 4 && fold.loops == 0));

  // Two squares touching at the corner (1, 1, 0): a node of four Gamma edges and no
  // contact, so a JUNCTION; each square is an open chain from it back to it, listed by its
  // second node.
  BoundaryTriangles b;
  Square(b);
  Add(b, {{{1, 1, 0}, {2, 1, 0}, {2, 2, 0}}}, 1, kKindMetal);
  Add(b, {{{1, 1, 0}, {2, 2, 0}, {1, 2, 0}}}, 1, kKindMetal);
  const auto cb = ClassifyBoundaryTriangles(b, 2.0, kR);
  const auto bow = BuildChains(cb, 2.0, kR);
  REQUIRE(bow.chains.size() == 2);
  CHECK(Walk(cb, bow.chains[0]) ==
        std::vector<Point3>{{1, 1, 0}, {0, 1, 0}, {0, 0, 0}, {1, 0, 0}, {1, 1, 0}});
  CHECK(Walk(cb, bow.chains[1]) ==
        std::vector<Point3>{{1, 1, 0}, {2, 1, 0}, {2, 2, 0}, {1, 2, 0}, {1, 1, 0}});
  for (const auto &ch : bow.chains)
  {
    CHECK_FALSE(ch.loop);
    CHECK(ch.ends == std::array<std::int8_t, 2>{kEndJunction, kEndJunction});
    CHECK(ch.kept == std::vector<std::size_t>{0, 1, 2, 3, 4});
  }
}

TEST_CASE("IdentificationV2 chains: a loop off one plane takes C4's sense",
          "[identificationv2][Serial]")
{
  // A triangular sheet in the plane x = 0 (so z varies: the majority does not decide) with
  // a collinear node a on its side from s to ka. The start is s, the smallest kept node; C4
  // runs the loop towards kb, its smaller kept neighbour, although the walk's first raw
  // neighbour of s on the other side, a, is smaller than kb. The same under every order of
  // the triangles and of their corners.
  const Point3 s = {0, 0, 0}, a = {0, 0.5, 0.25}, ka = {0, 2, 1}, kb = {0, 1, 2};
  for (int order = 0; order < 4; order++)
  {
    CAPTURE(order);
    BoundaryTriangles t;
    const std::array<std::array<Point3, 3>, 2> tri = {{{s, a, kb}, {a, ka, kb}}};
    for (int k = 0; k < 2; k++)
    {
      auto x = tri[(order & 1) ? 1 - k : k];
      if (order & 2)
      {
        std::swap(x[0], x[2]);
      }
      Add(t, x, 1, kKindMetal);
    }
    const auto c = ClassifyBoundaryTriangles(t, 2.0, kR);
    const auto set = BuildChains(c, 2.0, kR);
    REQUIRE(set.chains.size() == 1);
    CHECK(Walk(c, set.chains[0]) == std::vector<Point3>{s, kb, ka, a});
    CHECK(set.chains[0].kept == std::vector<std::size_t>{0, 1, 2});
  }
}

TEST_CASE("IdentificationV2 chains: the direction takes its plane from P2's plane rule",
          "[identificationv2][Serial]")
{
  // Round 19i item 25 (P2-R31): a chain P2's plane rule reads as planar (PlanarChain on the
  // rows P2 reads, at its guard) is walked with the metal on its left, also where its z
  // values differ by round-off (the exact z test left it to C4, which walks this square
  // clockwise: the metal on the right); a node far off the plane leaves it to C4.
  for (const double dz : {0.0, 1e-15, -3e-16})
  {
    CAPTURE(dz);
    BoundaryTriangles s;
    Add(s, {{{0, 0, 0}, {1, 0, 0}, {1, 1, dz}}}, 1, kKindMetal);
    Add(s, {{{0, 0, 0}, {1, 1, dz}, {0, 1, 0}}}, 1, kKindMetal);
    const auto c = ClassifyBoundaryTriangles(s, 1.0, kR);
    const auto set = BuildChains(c, 1.0, kR);
    REQUIRE(set.chains.size() == 1);
    CHECK(Walk(c, set.chains[0]) ==
          std::vector<Point3>{{0, 0, 0}, {1, 0, 0}, {1, 1, dz}, {0, 1, 0}});
  }
}

TEST_CASE("IdentificationV2 chains: the metal-side counter of ruling P1-R1",
          "[identificationv2][Serial]")
{
  // Fed arrays (a welded mesh cannot make this: design note 2.3): a straight open chain of
  // three S edges whose metal sides are n0, n1, n2; the two middle nodes are removed by the
  // filter, and one is counted where n . n < 1/2 between its two raw pieces.
  auto Count = [](const Point3 &n0, const Point3 &n1, const Point3 &n2)
  {
    EdgeClassification c;
    c.node = {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}};
    c.edge = {{0, 1}, {1, 2}, {2, 3}};
    c.edge_class = {kClassS, kClassS, kClassS};
    c.edge_m = {1, 1, 1};
    c.metal_attribute = {1, 1, 1};
    c.n_metal = {n0, n1, n2};
    const auto set = BuildChains(c, 3.0, kR);
    REQUIRE(set.chains.size() == 1);
    CHECK(set.chains[0].kept == std::vector<std::size_t>{0, 3});
    return set.metal_side_nodes;
  };
  CHECK(Count({0, 1, 0}, {0, 1, 0}, {0, 1, 0}) == 0);
  CHECK(Count({0, 1, 0}, {0, 1, 0}, {0, -1, 0}) == 1);
  CHECK(Count({0, 1, 0}, {0, 0, 1}, {0, -1, 0}) == 2);
  CHECK(Count({0, 1, 0}, {0, 0.8, 0.6}, {0, 0.6, 0.8}) == 0);
}

TEST_CASE("IdentificationV2 chains: the near-tolerance band of the load line",
          "[identificationv2][Serial]")
{
  // SPEC S1.10 (2): a raw node whose offset from its raw neighbours' segment lies in
  // [tol / 4, 4 tol] is counted, whether the filter keeps it (2 tol) or removes it
  // (tol / 2); 8 tol and tol / 10 are outside the band.
  const double tol = FilterTolerance(2.0, kR);
  auto Band = [](double offset)
  {
    EdgeClassification c;
    c.node = {{0, 0, 0}, {1, offset, 0}, {2, 0, 0}};
    c.edge = {{0, 1}, {1, 2}};
    c.edge_class = {kClassS, kClassS};
    c.edge_m = {1, 1};
    c.metal_attribute = {1, 1};
    c.n_metal = {{0, 1, 0}, {0, 1, 0}};
    const auto set = BuildChains(c, 2.0, kR);
    REQUIRE(set.chains.size() == 1);
    CHECK(set.nearband_chains == set.nearband_nodes);
    return std::make_pair(set.nearband_nodes, set.chains[0].kept.size());
  };
  CHECK(Band(2.0 * tol) == std::make_pair(std::int64_t(1), std::size_t(3)));
  CHECK(Band(0.5 * tol) == std::make_pair(std::int64_t(1), std::size_t(2)));
  CHECK(Band(8.0 * tol) == std::make_pair(std::int64_t(0), std::size_t(3)));
  CHECK(Band(0.1 * tol) == std::make_pair(std::int64_t(0), std::size_t(2)));
}

TEST_CASE(
    "IdentificationV2 chains: base 12's nonconforming layouts equal P1's oracle chains",
    "[identificationv2][Serial]")
{
  // T7 (MAJOR-1): the 7 layouts of base 12's test_nonconforming, each conforming and
  // nonconforming, through the array core and the chain builder, against P1's oracle on
  // the same arrays (classify without smooth_folds; build_chains with
  // nodefilter_r19e.kept): every chain's raw and kept positions, loop flag and end kinds.
  int files = 0;
  for (const auto &entry : fs::directory_iterator(DataDir() / "t7c"))
  {
    if (entry.path().extension() != ".npz")
    {
      continue;
    }
    files++;
    const std::string name = entry.path().stem().string().substr(4);
    CAPTURE(name);
    const auto oracle = npy::ReadNpz(entry.path());
    const auto input = npy::ReadNpz(DataDir() / "t7" / ("t7-nc-" + name + ".npz"));
    for (const std::string tag : {"ref", "nc"})
    {
      CAPTURE(tag);
      double X = 0.0, R = 0.0;
      const auto c = ClassifyBoundaryTriangles(FromArrays(input, tag, X, R), X, R);
      for (const auto &[key, values] : OracleRows(c, BuildChains(c, X, R)))
      {
        CAPTURE(key);
        CHECK(values == npy::Float64Values(oracle.at(tag + "__" + key)));
      }
    }
  }
  CHECK(files == 7);
}

TEST_CASE("IdentificationV2 chains: the same chains under any order of the triangles",
          "[identificationv2][Serial]")
{
  // The random-1 layout (4 chains) with its triangles in the reverse order, their corners
  // rotated and their two sides swapped: the same chains, raw piece for raw piece.
  const auto a = npy::ReadNpz(DataDir() / "t7" / "t7-nc-random-1.npz");
  double X = 0.0, R = 0.0;
  const auto t = FromArrays(a, "nc", X, R);
  BoundaryTriangles u;
  for (std::size_t i = t.attribute.size(); i-- > 0;)
  {
    for (const std::size_t k : {1, 2, 0})
    {
      u.xyz.insert(u.xyz.end(), t.xyz.begin() + 9 * i + 3 * k,
                   t.xyz.begin() + 9 * i + 3 * k + 3);
    }
    u.attribute.push_back(t.attribute[i]);
    u.kind.push_back(t.kind[i]);
    u.material.insert(u.material.end(), {t.material[2 * i + 1], t.material[2 * i]});
  }
  const auto c1 = ClassifyBoundaryTriangles(t, X, R),
             c2 = ClassifyBoundaryTriangles(u, X, R);
  const auto s1 = BuildChains(c1, X, R), s2 = BuildChains(c2, X, R);
  REQUIRE(s1.chains.size() == 4);
  REQUIRE(s2.chains.size() == 4);
  for (std::size_t i = 0; i < 4; i++)
  {
    CAPTURE(i);
    CHECK(s1.chains[i].node == s2.chains[i].node);
    CHECK(s1.chains[i].piece == s2.chains[i].piece);
    CHECK(s1.chains[i].kept == s2.chains[i].kept);
    CHECK(s1.chains[i].fixed == s2.chains[i].fixed);
    CHECK(s1.chains[i].ends == s2.chains[i].ends);
    CHECK(s1.chains[i].loop == s2.chains[i].loop);
  }
}

TEST_CASE("IdentificationV2 chains: the dump's arrays of a loop and of a fold",
          "[identificationv2][Serial]")
{
  // The square: one loop of 4 raw nodes and 4 pieces, stored from its start (raw node 0).
  BoundaryTriangles t;
  Square(t);
  const auto c = ClassifyBoundaryTriangles(t, 1.0, kR);
  const auto d = DumpArrays(c, BuildChains(c, 1.0, kR));
  CHECK((d.chain_offsets == std::vector<std::int64_t>{0, 4} &&
         d.chain_loop == std::vector<std::uint8_t>{1}));
  CHECK((d.loop_start == std::vector<std::int64_t>{0} &&
         d.start_rule == std::vector<std::int8_t>{0}));
  CHECK((d.piece_class == std::vector<std::int8_t>(4, kClassS) &&
         d.piece_nmetal.size() == 12));
  CHECK((d.kept == std::vector<std::int64_t>{0, 1, 2, 3} &&
         d.kept_offsets == std::vector<std::int64_t>{0, 4}));
  CHECK((d.edge_class.size() == 4 && d.node_xyz.size() == 12 && d.undecided_edge.empty()));
  CHECK((d.raw_xyz == std::vector<double>{0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0}));

  // The 2 x 1 sheet whose lower right triangle carries metal attribute 2: per raw node the
  // fixed flags (the attribute change nodes), per raw piece the class and metal attribute,
  // the kept set.
  BoundaryTriangles s;
  Add(s, {{{0, 0, 0}, {1, 0, 0}, {1, 1, 0}}}, 1, kKindMetal);
  Add(s, {{{0, 0, 0}, {1, 1, 0}, {0, 1, 0}}}, 1, kKindMetal);
  Add(s, {{{1, 0, 0}, {2, 0, 0}, {2, 1, 0}}}, 2, kKindMetal);
  Add(s, {{{1, 0, 0}, {2, 1, 0}, {1, 1, 0}}}, 1, kKindMetal);
  const auto cs = ClassifyBoundaryTriangles(s, 2.0, kR);
  const auto ds = DumpArrays(cs, BuildChains(cs, 2.0, kR));
  CHECK(ds.raw_fixed == std::vector<std::uint8_t>{0, 1, 0, 1, 0, 0});
  CHECK(ds.piece_class == std::vector<std::int8_t>(6, kClassS));
  CHECK(ds.piece_metal_attribute == std::vector<std::int32_t>{1, 2, 2, 1, 1, 1});
  CHECK((ds.kept == std::vector<std::int64_t>{0, 1, 2, 3, 5} &&
         ds.kept_offsets == std::vector<std::int64_t>{0, 5}));

  // The fold of the ends case: two open chains of 4 raw nodes (3 pieces each) END at both
  // nodes of the one UNDECIDED edge (1, 0, 0)-(1, 1, 0); its record: the rank among the 7
  // dumped edges (6 S, 1 UNDECIDED; the two diagonals INTERIOR are not dumped), m = 2, the
  // midpoint, the direction from the smaller end and the four (edge, chain, end) triples.
  BoundaryTriangles f;
  Square(f);
  Add(f, {{{1, 0, 0}, {1, 1, 0}, {1, 1, 1}}}, 1, kKindMetal);
  Add(f, {{{1, 0, 0}, {1, 1, 1}, {1, 0, 1}}}, 1, kKindMetal);
  const auto cf = ClassifyBoundaryTriangles(f, 1.0, kR);
  const auto df = DumpArrays(cf, BuildChains(cf, 1.0, kR));
  CHECK((df.chain_offsets == std::vector<std::int64_t>{0, 4, 8} &&
         df.piece_class.size() == 6));
  CHECK((df.loop_start == std::vector<std::int64_t>{-1, -1} &&
         df.chain_ends == std::vector<std::int8_t>(4, kEndEnd)));
  REQUIRE((df.edge_class.size() == 7 && df.node_xyz.size() == 18 &&
           df.undecided_edge.size() == 1));
  const auto u = df.undecided_edge[0];
  CHECK((df.edge_class[u] == kClassUndecided && df.edge_m[u] == 2 &&
         df.edge_metal_attribute[u] == 1));
  const auto a = df.edge_nodes[2 * u], b = df.edge_nodes[2 * u + 1];
  CHECK(
      (std::vector<double>(df.node_xyz.begin() + 3 * a, df.node_xyz.begin() + 3 * a + 3) ==
       std::vector<double>{1, 0, 0}));
  CHECK(
      (std::vector<double>(df.node_xyz.begin() + 3 * b, df.node_xyz.begin() + 3 * b + 3) ==
       std::vector<double>{1, 1, 0}));
  CHECK((df.undecided_mid == std::vector<double>{1, 0.5, 0} &&
         df.undecided_dir == std::vector<double>{0, 1, 0}));
  CHECK(df.undecided_ends == std::vector<std::int64_t>{0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1});

  // Two interface faces (materials 1 | 2) on one edge, not opposite: a DIEL-UNDECIDED row
  // (no metal, no metal attribute, no chain end).
  BoundaryTriangles g;
  g.xyz = {5, 0, 0, 6, 0, 0, 5.5, 1, 0, 5, 0, 0, 6, 0, 0, 5.5, 0, 1};
  g.attribute = {20, 20};
  g.kind = {0, 0};
  g.material = {1, 2, 1, 2};
  const auto cg = ClassifyBoundaryTriangles(g, 6.0, kR);
  const auto dg = DumpArrays(cg, BuildChains(cg, 6.0, kR));
  REQUIRE(dg.undecided_edge.size() == 1);
  const auto v = dg.undecided_edge[0];
  CHECK((dg.edge_class[v] == kClassDielUndecided && dg.edge_m[v] == 2 &&
         dg.edge_metal_attribute[v] == -1));
  CHECK((dg.undecided_mid == std::vector<double>{5.5, 0, 0} && dg.undecided_ends.empty()));
}
