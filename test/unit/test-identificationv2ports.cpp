// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P1: T7, base 12's test files of the edge and chain stage at
// P1 level (ruling P1-R14): each file's layouts and variants as arrays with P1's oracle
// (tools/make_t7_ports.py of lane idv2-p1: base 12's classify without smooth_folds,
// build_chains with nodefilter_r19e.kept), through the array core and the chain builder:
// classes, sub-edges, chains, ends and kept positions, and each file's invariances. The
// variants that only reorder the triangles, and the class-set edits, are made here.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2guard.hpp"
#include "models/identificationv2statement.hpp"
#include "models/identificationv2statementconstants.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

using Arrays = std::map<std::string, npy::NpyArray>;

Arrays ReadPort(const std::string &name)
{
  return npy::ReadNpz(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "t7p" /
                      ("t7p-" + name + ".npz"));
}

std::string Key(int v, const std::string &name)
{
  return "v" + std::to_string(v) + "__" + name;
}

// An array of the file, or none when the file has no such key (an empty oracle array).
std::vector<double> Values(const Arrays &a, const std::string &key)
{
  const auto it = a.find(key);
  return (it == a.end()) ? std::vector<double>{} : npy::Float64Values(it->second);
}

// A variant's INFO (make_t7_ports.py's t7p_common.py): its base, check and tolerance, the
// inverse map to the base's frame, how its input is made, X and R, the class counts.
struct Info
{
  int base = -1, check = 0, tri_of = -1;
  double tol = 0.0, X = 0.0, R = 0.0;
  std::array<double, 9> A{};
  std::array<double, 3> b{};
  bool recipe = false;
  std::array<double, 5> rec{};
  std::vector<double> count;
};
constexpr int kCheckBase = 0, kCheckMapped = 1, kCheckSuperset = 2, kCheckBits = 3;

Info ReadInfo(const Arrays &a, int v)
{
  const auto x = npy::Float64Values(a.at(Key(v, "info")));
  Info i;
  i.base = static_cast<int>(x.at(0));
  i.check = static_cast<int>(x[1]);
  i.tol = x[2];
  std::copy(x.begin() + 3, x.begin() + 12, i.A.begin());
  std::copy(x.begin() + 12, x.begin() + 15, i.b.begin());
  i.recipe = x[15] != 0.0;
  i.tri_of = static_cast<int>(x[16]);
  std::copy(x.begin() + 17, x.begin() + 22, i.rec.begin());
  i.X = x[22];
  i.R = x[23];
  i.count.assign(x.begin() + 24, x.begin() + 33);
  return i;
}

// A stored input: the node table and the rows (three node indices, attribute, kind) of the
// variant itself or of variant tri_of; no domain materials.
BoundaryTriangles StoredInput(const Arrays &a, int v, int tri_of)
{
  const auto node = npy::Float64Values(a.at(Key(v, "node")));
  const auto tri = npy::Float64Values(a.at(Key(tri_of < 0 ? v : tri_of, "tri")));
  BoundaryTriangles t;
  for (std::size_t k = 0; k + 4 < tri.size(); k += 5)
  {
    for (std::size_t c = 0; c < 3; c++)
    {
      const auto n = 3 * static_cast<std::size_t>(tri[k + c]);
      t.xyz.insert(t.xyz.end(), node.begin() + n, node.begin() + n + 3);
    }
    t.attribute.push_back(static_cast<int>(tri[k + 3]));
    t.kind.push_back(static_cast<std::uint8_t>(tri[k + 4]));
    t.material.insert(t.material.end(), {-1, -1});
  }
  return t;
}

// One uniform resplit as base 12's refine_uniform: every triangle in four at its edge
// midpoints (p + q) / 2, the children with the parent's attribute and kind.
BoundaryTriangles Resplit(const BoundaryTriangles &t)
{
  BoundaryTriangles r;
  for (std::size_t k = 0; k < t.attribute.size(); k++)
  {
    std::array<Point3, 6> p;  // the corners a, b, c, then m01, m12, m20
    for (std::size_t c = 0; c < 3; c++)
    {
      std::copy_n(t.xyz.begin() + 9 * k + 3 * c, 3, p[c].begin());
    }
    for (std::size_t c = 0; c < 3; c++)
    {
      for (std::size_t d = 0; d < 3; d++)
      {
        p[3 + c][d] = (p[c][d] + p[(c + 1) % 3][d]) / 2;
      }
    }
    for (const auto &[i, j, l] : {std::array<int, 3>{0, 3, 5}, std::array<int, 3>{3, 1, 4},
                                  std::array<int, 3>{5, 4, 2}, std::array<int, 3>{3, 4, 5}})
    {
      for (const int n : {i, j, l})
      {
        r.xyz.insert(r.xyz.end(), p[n].begin(), p[n].end());
      }
      r.attribute.push_back(t.attribute[k]);
      r.kind.push_back(t.kind[k]);
      r.material.insert(r.material.end(), {t.material[2 * k], t.material[2 * k + 1]});
    }
  }
  return r;
}

// A recipe variant made from its base's triangles by the operations of base 12's moved()
// and refine_uniform(), each correctly rounded (so the bits are numpy's): 1 scale, 2
// translate, 3 translate then round to d significant digits, 4 k uniform resplits.
BoundaryTriangles RecipeInput(const BoundaryTriangles &base, const std::array<double, 5> &r)
{
  BoundaryTriangles t = base;
  const int code = static_cast<int>(r[0]);
  for (std::size_t i = 0; i < t.xyz.size() && code >= 1 && code <= 3; i++)
  {
    double &x = t.xyz[i];
    x = (code == 1) ? x * r[1] : x + r[1 + i % 3];
    if (code == 3)
    {
      char text[64];
      std::snprintf(text, sizeof(text), "%.*e", static_cast<int>(r[4]) - 1, x);
      x = std::strtod(text, nullptr);
    }
    x += 0.0;  // -0.0 -> +0.0, as the exporter
  }
  for (int k = 0; code == 4 && k < static_cast<int>(r[1]); k++)
  {
    t = Resplit(t);
  }
  return t;
}

// The same triangles in another order (a seeded Fisher-Yates shuffle) and, with flip, each
// with its corners reversed: a renumbering of the mesh as the array core receives it.
BoundaryTriangles Reordered(const BoundaryTriangles &t, std::uint64_t seed, bool flip)
{
  const std::size_t n = t.attribute.size();
  std::vector<std::size_t> order(n);
  for (std::size_t i = 0; i < n; i++)
  {
    order[i] = i;
  }
  for (std::size_t i = n; i > 1; i--)
  {
    seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
    std::swap(order[i - 1], order[(seed >> 33) % i]);
  }
  BoundaryTriangles r;
  for (const auto k : order)
  {
    for (const std::size_t c :
         flip ? std::array<std::size_t, 3>{0, 2, 1} : std::array<std::size_t, 3>{0, 1, 2})
    {
      r.xyz.insert(r.xyz.end(), t.xyz.begin() + 9 * k + 3 * c,
                   t.xyz.begin() + 9 * k + 3 * c + 3);
    }
    r.attribute.push_back(t.attribute[k]);
    r.kind.push_back(t.kind[k]);
    r.material.insert(r.material.end(), {t.material[2 * k], t.material[2 * k + 1]});
  }
  return r;
}

// The triangles of every node-table variant, in the file's order, and each variant's input
// (a recipe from its base's); the array core's and chain builder's output on it.
struct Variant
{
  Info info;
  BoundaryTriangles input;
  EdgeClassification c;
  ChainSet s;
};

std::vector<Variant> RunAll(const Arrays &a)
{
  const int n = static_cast<int>(npy::Float64Values(a.at("count")).at(0));
  std::vector<Variant> out(n);
  for (int v = 0; v < n; v++)
  {
    Variant &x = out[v];
    x.info = ReadInfo(a, v);
    x.input = x.info.recipe ? RecipeInput(out.at(x.info.base).input, x.info.rec)
                            : StoredInput(a, v, x.info.tri_of);
    x.c = ClassifyBoundaryTriangles(x.input, x.info.X, x.info.R);
    x.s = BuildChains(x.c, x.info.X, x.info.R);
  }
  return out;
}

// A chain as the oracle writes it: raw and kept positions, each sorted; loop; ends sorted.
struct ChainRow
{
  std::vector<Point3> raw, kept;
  bool loop = false;
  std::array<int, 2> ends{0, 0};
  int metal_attribute = -1;
};

// The chains in the oracle's order (by their sorted raw positions).
std::vector<ChainRow> Rows(const EdgeClassification &c, const ChainSet &s)
{
  std::vector<ChainRow> rows;
  for (const auto &ch : s.chains)
  {
    ChainRow r{
        {}, {}, ch.loop, {ch.ends[0], ch.ends[1]}, c.metal_attribute[ch.piece.at(0)]};
    for (const auto v : ch.node)
    {
      r.raw.push_back(c.node[v]);
    }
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
            [](const ChainRow &x, const ChainRow &y) { return x.raw < y.raw; });
  return rows;
}

std::vector<double> Flat(const std::vector<ChainRow> &rows, bool kept)
{
  std::vector<double> out;
  for (const auto &r : rows)
  {
    for (const auto &x : kept ? r.kept : r.raw)
    {
      out.insert(out.end(), x.begin(), x.end());
    }
  }
  return out;
}

// The edge rows (6 end positions, class, metal attribute) of the metal sub-edges, the
// n_metal of those with one metal half-plane, and the dielectric edges' end positions.
std::vector<double> EdgeRows(const EdgeClassification &c, const std::vector<double> &oracle,
                             std::size_t &nmetal_bad)
{
  std::vector<double> rows;
  for (std::size_t i = 0; i < c.edge.size(); i++)
  {
    if (c.edge_class[i] < kClassS)
    {
      continue;
    }
    const std::size_t k = rows.size() / 8;
    for (const auto v : c.edge[i])
    {
      rows.insert(rows.end(), c.node[v].begin(), c.node[v].end());
    }
    rows.insert(rows.end(), {double(c.edge_class[i]), double(c.metal_attribute[i])});
    for (std::size_t d = 0; d < 3 && c.edge_m[i] == 1 && 11 * k + 10 < oracle.size(); d++)
    {
      nmetal_bad += !(std::abs(c.n_metal[i][d] - oracle[11 * k + 8 + d]) <= 1e-12);
    }
  }
  return rows;
}

// The product against P1's oracle on one variant: the class counts over every sub-edge;
// the metal sub-edges' positions (bits), classes, metal attributes and n_metal (1e-12); the
// dielectric edges; every chain's raw (or, light, its count and the node table) and kept
// positions (bits), loop flag and ends. Returns the number of differences.
std::size_t OracleDifferences(const Arrays &a, int v, const Variant &x)
{
  std::size_t bad = 0;
  std::vector<double> count(9, 0.0);
  for (const auto k : x.c.edge_class)
  {
    count.at(static_cast<std::size_t>(k)) += 1.0;
  }
  bad += (count != x.info.count);
  const auto edge = Values(a, Key(v, "edge"));
  const bool light = (a.find(Key(v, "edge")) == a.end());
  if (!light)
  {
    std::size_t nmetal_bad = 0;
    const auto rows = EdgeRows(x.c, edge, nmetal_bad);
    std::vector<double> oracle;
    for (std::size_t k = 0; k + 10 < edge.size(); k += 11)
    {
      oracle.insert(oracle.end(), edge.begin() + k, edge.begin() + k + 8);
    }
    bad += (rows != oracle) + nmetal_bad;
    std::vector<double> diel;
    for (const auto &e : x.c.diel_edge)
    {
      for (const auto n : e)
      {
        diel.insert(diel.end(), x.c.node[n].begin(), x.c.node[n].end());
      }
    }
    bad += (diel != Values(a, Key(v, "diel")));
  }
  const auto rows = Rows(x.c, x.s);
  std::vector<double> chains;
  for (const auto &r : rows)
  {
    chains.insert(chains.end(), {double(r.raw.size()), double(r.kept.size()),
                                 r.loop ? 1.0 : 0.0, double(r.ends[0]), double(r.ends[1])});
  }
  bad += (chains != Values(a, Key(v, "chains")));
  bad += (Flat(rows, true) != Values(a, Key(v, "kept")));
  if (!light)
  {
    bad += (Flat(rows, false) != Values(a, Key(v, "raw")));
  }
  else
  {
    // A loop sheet: its raw nodes are the node table's, every one.
    std::vector<Point3> nodes;
    const auto node = npy::Float64Values(a.at(Key(v, "node")));
    for (std::size_t k = 0; k + 2 < node.size(); k += 3)
    {
      nodes.push_back({node[k], node[k + 1], node[k + 2]});
    }
    std::sort(nodes.begin(), nodes.end());
    bad += (rows.size() != 1) || (rows.at(0).raw != nodes);
  }
  return bad;
}

Point3 Map(const Info &i, const Point3 &p)
{
  Point3 q;
  for (std::size_t r = 0; r < 3; r++)
  {
    q[r] = i.A[3 * r] * p[0] + i.A[3 * r + 1] * p[1] + i.A[3 * r + 2] * p[2] + i.b[r];
  }
  return q;
}

bool Near(const Point3 &p, const Point3 &q, double tol)
{
  return std::hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) <= tol;
}

// Every point of `in` has a point of `of` within tol.
bool Within(const std::vector<Point3> &in, const std::vector<Point3> &of, double tol)
{
  return std::all_of(in.begin(), in.end(),
                     [&](const Point3 &p)
                     {
                       return std::any_of(of.begin(), of.end(),
                                          [&](const Point3 &q) { return Near(p, q, tol); });
                     });
}

// The chains of variant x matched one to one with those of its base, by its check: MAPPED
// the kept positions mapped back within tol (the same counts); SUPERSET the same raw counts
// and every base kept node among the mapped kept nodes (rounding or noise keeps more); BITS
// the same kept positions, bit for bit. Loop flags and ends always equal. Returns the base
// chains without a match.
std::size_t Unmatched(const Variant &base, const Variant &x)
{
  auto mapped = Rows(x.c, x.s);
  for (auto &r : mapped)
  {
    for (auto &p : r.kept)
    {
      p = (x.info.check == kCheckBits) ? p : Map(x.info, p);
    }
  }
  std::vector<bool> used(mapped.size(), false);
  std::size_t unmatched = 0;
  for (const auto &r : Rows(base.c, base.s))
  {
    bool found = false;
    for (std::size_t j = 0; j < mapped.size() && !found; j++)
    {
      const auto &m = mapped[j];
      bool same = !used[j] && m.loop == r.loop && m.ends == r.ends;
      if (x.info.check == kCheckSuperset)
      {
        same = same && m.raw.size() == r.raw.size() && Within(r.kept, m.kept, x.info.tol);
      }
      else if (x.info.check == kCheckBits)
      {
        same = same && m.kept == r.kept;
      }
      else
      {
        same = same && m.kept.size() == r.kept.size() && Within(r.kept, m.kept, x.info.tol);
      }
      used[j] = found = same;
    }
    unmatched += !found;
  }
  return unmatched + (mapped.size() != Rows(base.c, base.s).size());
}

// Two outputs equal in every array of the dump and every counter of the classification.
bool SameOutput(const Variant &x, const EdgeClassification &c, const ChainSet &s)
{
  const auto a = DumpArrays(x.c, x.s), b = DumpArrays(c, s);
  return a.chain_offsets == b.chain_offsets && a.kept_offsets == b.kept_offsets &&
         a.kept == b.kept && a.loop_start == b.loop_start && a.chain_loop == b.chain_loop &&
         a.raw_fixed == b.raw_fixed && a.raw_nearband == b.raw_nearband &&
         a.chain_ends == b.chain_ends && a.start_rule == b.start_rule &&
         a.piece_class == b.piece_class && a.edge_class == b.edge_class &&
         a.edge_m == b.edge_m && a.piece_metal_attribute == b.piece_metal_attribute &&
         a.edge_metal_attribute == b.edge_metal_attribute && a.raw_xyz == b.raw_xyz &&
         a.piece_nmetal == b.piece_nmetal && a.node_xyz == b.node_xyz &&
         a.undecided_mid == b.undecided_mid && a.undecided_dir == b.undecided_dir &&
         a.edge_nodes == b.edge_nodes && a.undecided_edge == b.undecided_edge &&
         a.undecided_ends == b.undecided_ends && x.c.node == c.node && x.c.edge == c.edge &&
         x.c.merged == c.merged && x.c.degenerate_dropped == c.degenerate_dropped;
}

// The same triangles reordered: SameOutput as the variant's own.
bool SameUnderOrder(const Variant &x, const BoundaryTriangles &t)
{
  const auto c = ClassifyBoundaryTriangles(t, x.info.X, x.info.R);
  return SameOutput(x, c, BuildChains(c, x.info.X, x.info.R));
}

// The triangles fed tile by tile (tiles of the given size and origin, by the first corner;
// the tiles in decreasing order, each tile's triangles reversed): a partition's gather.
BoundaryTriangles ByTiles(const BoundaryTriangles &t, double size, double ox, double oy)
{
  std::vector<std::pair<std::array<double, 2>, std::size_t>> key;
  for (std::size_t k = 0; k < t.attribute.size(); k++)
  {
    key.push_back({{std::floor((t.xyz[9 * k] - ox) / size),
                    std::floor((t.xyz[9 * k + 1] - oy) / size)},
                   k});
  }
  std::sort(key.rbegin(), key.rend());
  BoundaryTriangles r;
  for (const auto &[tile, k] : key)
  {
    r.xyz.insert(r.xyz.end(), t.xyz.begin() + 9 * k, t.xyz.begin() + 9 * k + 9);
    r.attribute.push_back(t.attribute[k]);
    r.kind.push_back(t.kind[k]);
    r.material.insert(r.material.end(), {t.material[2 * k], t.material[2 * k + 1]});
  }
  return r;
}

}  // namespace

TEST_CASE("IdentificationV2 T7 ports: test_invariance's motions, units, offsets, resplits, "
          "noise and renumberings",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_invariance.py at P1 level: its layout under 4 rigid motions (2
  // mirrored), units x1000 and x1e-3, a 1e4-um offset, a 5,123-um offset at 12 digits, 1
  // and 2 uniform and 1 random (nonconforming) resplits, node noise at tau / 10, each equal
  // to P1's oracle and to the layout's own chains (mapped back; kept bit for bit under the
  // resplits; kept a superset under rounding and noise); orders 2-3 have order 1's
  // corners; the layout reversed and renumbered, the reviewer's strip under 8 and the
  // raised strip under 6 renumberings (half with reversed triangles) give the same bytes.
  const auto a = ReadPort("invariance");
  const auto run = RunAll(a);
  REQUIRE(run.size() == 15);
  for (std::size_t v = 0; v < run.size(); v++)
  {
    CAPTURE(v);
    CHECK(OracleDifferences(a, static_cast<int>(v), run[v]) == 0);
    if (run[v].info.check != kCheckBase)
    {
      CHECK(Unmatched(run.at(run[v].info.base), run[v]) == 0);
    }
  }
  CHECK(run[0].s.chains.size() == 8);
  CHECK(npy::Float64Values(a.at("orders_corners_equal")).at(0) == 1.0);
  CHECK(SameUnderOrder(run[0], Reordered(run[0].input, 1, true)));
  for (const auto &[key, renumberings] : {std::pair{"strip", 8}, std::pair{"raised", 6}})
  {
    const auto &x = run.at(static_cast<std::size_t>(npy::Float64Values(a.at(key)).at(0)));
    for (int k = 0; k < renumberings; k++)
    {
      CAPTURE(key, k);
      CHECK(SameUnderOrder(x, Reordered(x.input, 20261124 + k, k % 2 == 1)));
    }
  }
}

TEST_CASE("IdentificationV2 T7 ports: test_class_sets read as chain sets",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_class_sets.py at P1 level (its window classes are P5's): its
  // layout's chain sets compared BY CONTENT (kept positions, loop, ends), not by count.
  // Bars: the set against itself is equal; with one metal attribute removed, its chains are
  // unmatched on one side only; with that attribute moved 10 tau off its plane, the counts
  // are equal and its chains unmatched on each side.
  const auto a = ReadPort("invariance");
  auto run = RunAll(a);
  const Variant &x = run[0];
  const double tau = npy::Float64Values(a.at("tau")).at(0);
  CHECK(tau > 1e3 * FilterTolerance(x.info.X, x.info.R));
  const auto rows = Rows(x.c, x.s);
  int attribute = -1;  // the largest metal attribute whose chains are all loops (an island)
  for (const auto &r : rows)
  {
    const bool island =
        std::all_of(rows.begin(), rows.end(), [&](const ChainRow &q)
                    { return q.metal_attribute != r.metal_attribute || q.loop; });
    attribute = island ? std::max(attribute, r.metal_attribute) : attribute;
  }
  const auto own = std::count_if(rows.begin(), rows.end(), [&](const ChainRow &r)
                                 { return r.metal_attribute == attribute; });
  REQUIRE(own >= 1);
  Variant self = x;
  self.info.check = kCheckBits;
  CHECK(Unmatched(x, self) == 0);
  BoundaryTriangles removed, moved = x.input;
  for (std::size_t k = 0; k < x.input.attribute.size(); k++)
  {
    const bool on = x.input.attribute[k] == attribute && (x.input.kind[k] & kKindMetal);
    for (std::size_t c = 0; c < 3 && on; c++)
    {
      moved.xyz[9 * k + 3 * c + 2] += 10 * tau;
    }
    if (!on)
    {
      removed.xyz.insert(removed.xyz.end(), x.input.xyz.begin() + 9 * k,
                         x.input.xyz.begin() + 9 * k + 9);
      removed.attribute.push_back(x.input.attribute[k]);
      removed.kind.push_back(x.input.kind[k]);
      removed.material.insert(removed.material.end(), {-1, -1});
    }
  }
  for (auto *t : {&removed, &moved})
  {
    Variant y = self;
    y.c = ClassifyBoundaryTriangles(*t, x.info.X, x.info.R);
    y.s = BuildChains(y.c, x.info.X, x.info.R);
    CHECK(Unmatched(x, y) == static_cast<std::size_t>(own) + (t == &removed ? 1 : 0));
    CHECK(Unmatched(y, self) ==
          (t == &removed ? 0 : static_cast<std::size_t>(own)) + (t == &removed ? 1 : 0));
    CHECK((y.s.chains.size() == x.s.chains.size()) == (t == &moved));
  }
}

TEST_CASE("IdentificationV2 T7 ports: test_tiling read as partitions",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_tiling.py at P1 level, its tilings READ AS PARTITIONS (the product
  // does not tile: the root receives the triangles rank by rank): its toy chip and its
  // staircase, each equal to P1's oracle, fed tile by tile at the reference's tile sizes
  // and origins give the same bytes; every Gamma sub-edge lies in exactly one chain (owned
  // once).
  const auto a = ReadPort("tiling");
  const auto run = RunAll(a);
  REQUIRE(run.size() == 2);
  for (std::size_t v = 0; v < run.size(); v++)
  {
    CAPTURE(v);
    CHECK(OracleDifferences(a, static_cast<int>(v), run[v]) == 0);
    std::vector<int> owners(run[v].c.edge.size(), 0);
    for (const auto &ch : run[v].s.chains)
    {
      for (const auto e : ch.piece)
      {
        owners.at(static_cast<std::size_t>(e))++;
      }
    }
    std::size_t bad = 0;
    for (std::size_t e = 0; e < owners.size(); e++)
    {
      const bool gamma =
          run[v].c.edge_class[e] == kClassS || run[v].c.edge_class[e] == kClassP;
      bad += (owners[e] != (gamma ? 1 : 0));
    }
    CHECK(bad == 0);
  }
  const auto tilings = npy::Float64Values(a.at("tilings"));
  REQUIRE(tilings.size() == 16);
  for (std::size_t k = 0; k < tilings.size(); k += 4)
  {
    CAPTURE(k / 4);
    const auto &x = run.at(static_cast<std::size_t>(tilings[k]));
    CHECK(SameUnderOrder(x,
                         ByTiles(x.input, tilings[k + 1], tilings[k + 2], tilings[k + 3])));
  }
}

TEST_CASE("IdentificationV2 T7 ports: test_origin_free's shapes under renumberings",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_origin_free.py at P1 level: its nine shapes (a rotated frame, a
  // tapered strip, rings, circles, a stadium, hexagon and L in slots, a narrow ring, a
  // rounded frame), each equal to P1's oracle, under 8 renumberings (half with reversed
  // triangles) give the same bytes: chains, kept nodes, directions and provisional starts.
  const auto a = ReadPort("origin-free");
  const auto run = RunAll(a);
  REQUIRE(run.size() == 9);
  for (std::size_t v = 0; v < run.size(); v++)
  {
    CAPTURE(v);
    CHECK(OracleDifferences(a, static_cast<int>(v), run[v]) == 0);
    for (int k = 0; k < 8; k++)
    {
      CAPTURE(k);
      CHECK(SameUnderOrder(run[v], Reordered(run[v].input, 20261125 + k, k % 2 == 1)));
    }
  }
}

TEST_CASE("IdentificationV2 T7 ports: test_loop_wrap's island is one loop in any order",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_loop_wrap.py at P1 level (its claims are later packages'): its
  // island strip (top edge rising 4.8 nm) in a ground slot at a 3-um gap equals P1's
  // oracle; each conductor's boundary is one whole loop; fed by 100-um tiles and renumbered
  // (the reference puts the island's smallest node id mid-edge) it gives the same bytes.
  const auto a = ReadPort("loop-wrap");
  const auto run = RunAll(a);
  REQUIRE(run.size() == 1);
  const Variant &x = run[0];
  CHECK(OracleDifferences(a, 0, x) == 0);
  const auto rows = Rows(x.c, x.s);
  REQUIRE(rows.size() == 2);
  CHECK(
      (rows[0].loop && rows[1].loop && rows[0].metal_attribute != rows[1].metal_attribute));
  CHECK(SameUnderOrder(x, ByTiles(x.input, 100.0, 0.0, 0.0)));
  CHECK(SameUnderOrder(x, Reordered(x.input, 3013, true)));
}

namespace
{

// Every variant equal to P1's oracle and, but a base, matched to its base's chains; the
// bases also under `renumberings` renumberings (half with reversed triangles).
void MotionsAndRenumberings(const std::string &name, std::size_t variants, int renumberings)
{
  const auto a = ReadPort(name);
  const auto run = RunAll(a);
  REQUIRE(run.size() == variants);
  for (std::size_t v = 0; v < run.size(); v++)
  {
    CAPTURE(name, v);
    CHECK(OracleDifferences(a, static_cast<int>(v), run[v]) == 0);
    if (run[v].info.check != kCheckBase)
    {
      CHECK(Unmatched(run.at(run[v].info.base), run[v]) == 0);
    }
    for (int k = 0; k < renumberings && run[v].info.check == kCheckBase; k++)
    {
      CHECK(SameUnderOrder(run[v], Reordered(run[v].input, 20261129 + k, k % 2 == 1)));
    }
  }
}

}  // namespace

TEST_CASE("IdentificationV2 T7 ports: test_battery_rv11's loops under motions",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_battery_rv11.py at P1 level: the base 11 review's 31 loops
  // (circles, stars, polygons with 1-nm nodes, lattices, tied turnings), each as a metal
  // sheet of its own nodes, under 4 of its 8 motions (identity; 17.3 deg and 61.3 deg at
  // chip offsets; mirror + 41.7 deg): equal to P1's oracle, the kept nodes mapped back the
  // same. Its one-start assertion is withdrawn (R19I-R42): 'a loop reads alike from every
  // start' below.
  MotionsAndRenumberings("battery-rv11", 124, 2);
}

TEST_CASE("IdentificationV2 T7 ports: test_anchors' rounded frame mesh under motions",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_anchors.py at P1 level: its rounded-frame mesh under rot17, rot233
  // and mirror_rot17: equal to P1's oracle, the kept nodes mapped back the same. Its A10
  // readings of a start are withdrawn (R19I-R42): no reading depends on the start.
  MotionsAndRenumberings("anchors", 4, 2);
}

TEST_CASE("IdentificationV2 T7 ports: test_anchors_total's loops under rolls, senses and a "
          "mirror",
          "[identificationv2][Serial]")
{
  // base 12's tests/test_anchors_total.py at P1 level: its loops at nq 128 (the curve
  // suite's circle_r5, hole_r5, rings_10_11, strip ends, circle_r10) as sheets: equal to
  // P1's oracle; under 8 renumberings (start rolls; half with reversed triangles: both
  // senses) the same bytes; under mirror_rot17 the kept nodes mapped back the same. Its
  // one-node assertions of a start are withdrawn (R19I-R42).
  MotionsAndRenumberings("anchors-total", 16, 8);
}

TEST_CASE("IdentificationV2 T7 ports: a loop reads alike from every start",
          "[identificationv2][Serial]")
{
  // Ruling R19I-R42 (P1's item (2), closed by start-freedom): the case that waited for the
  // loop start of reference round 13 is retired, that rule withdrawn as not needed. On the
  // battery's loops (circles, stars and lattices among them, and asymmetric ones), in the
  // base and each of its motions, the statement read from every kept node as the start
  // reads alike: every field at the stations equal as a periodic sequence, the stations
  // shifted by the start's arclength modulo the loop's length (round 19i's W; the map's WM
  // is the provider's case 'a loop's map reads alike from every start'). The discrete
  // fields are equal; theta, L and kR within the statement's key tau, 1e-7 of their unit
  // (another start moves the arclengths by round-off).
  constexpr double tau = 1e-7;
  const auto read = [](const StatementInput &in, std::size_t k,
                       const std::vector<double> &P, std::span<const double> q)
  {
    const StatementInput one{{{P, true, in.chains[k].metal_left}},
                             {k < in.others.size() ? in.others[k] : std::vector<double>{}},
                             in.X};
    const auto r = Classify(one);
    return Read(Guard(r.front().guard_X), r.front(), q);
  };
  double worst = 0.0;  // the largest difference of theta, L or kR at a station
  const auto equal = [&worst](double a, double b)
  {
    if (std::isnan(a) || std::isnan(b))
    {
      return std::isnan(a) && std::isnan(b);
    }
    worst = std::max(worst, std::abs(a - b));
    return std::abs(a - b) <= tau;
  };
  const auto run = RunAll(ReadPort("battery-rv11"));
  REQUIRE(run.size() == 124);
  std::size_t loops = 0, starts = 0;
  for (std::size_t v = 0; v < run.size(); v++)
  {
    const auto st = StatementInputOf(run[v].c, run[v].s, run[v].info.X, run[v].info.R);
    for (std::size_t k = 0; k < st.input.chains.size(); k++)
    {
      const auto &P = st.input.chains[k].P;
      const std::size_t n = P.size() / 2;
      if (!st.input.chains[k].closed)
      {
        continue;
      }
      std::vector<double> s(n + 1, 0.0);  // the kept nodes' arclengths; s[n] the length T
      for (std::size_t i = 0; i < n; i++)
      {
        const std::size_t j = (i + 1) % n;
        s[i + 1] = s[i] + std::hypot(P[2 * j] - P[2 * i], P[2 * j + 1] - P[2 * i + 1]);
      }
      std::vector<double> q;  // the stations 0.037 R + 0.1 R i below T
      for (std::size_t i = 0; 0.037 * kRStatementUm + i * (0.1 * kRStatementUm) < s[n]; i++)
      {
        q.push_back(0.037 * kRStatementUm + i * (0.1 * kRStatementUm));
      }
      const auto o0 = read(st.input, k, P, q);
      loops++;
      for (std::size_t j = 1; j < n; j++)
      {
        std::vector<double> Q(P.begin() + 2 * j, P.end()), qj;
        Q.insert(Q.end(), P.begin(), P.begin() + 2 * j);
        for (const double y : q)
        {
          qj.push_back(y >= s[j] ? y - s[j] : y - s[j] + s[n]);
        }
        const auto o = read(st.input, k, Q, qj);
        std::size_t differ = 0;
        for (std::size_t i = 0; i < q.size(); i++)
        {
          const bool same = o.code[i] == o0.code[i] && o.nsub[i] == o0.nsub[i] &&
                            o.band[i] == o0.band[i] && o.mask[i] == o0.mask[i] &&
                            o.coarse[i] == o0.coarse[i] && o.poly[i] == o0.poly[i] &&
                            o.tail[i] == o0.tail[i] && o.tail_cls[i] == o0.tail_cls[i] &&
                            equal(o.theta[i], o0.theta[i]) && equal(o.L[i], o0.L[i]) &&
                            equal(o.kR[i], o0.kR[i]);
          differ += same ? 0 : 1;
        }
        INFO("variant " << v << ", chain " << k << ", start " << j << " of " << n);
        CHECK(differ == 0);
        starts++;
      }
    }
  }
  CHECK(loops == 124);
  CHECK(starts == 3448);
  CHECK(worst <= tau);
}
