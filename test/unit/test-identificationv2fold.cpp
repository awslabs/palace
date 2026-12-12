// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, THE FOLD DECISION (worker A; design note 7, 11.2 A4-A5;
// its pinned form FOLD-PIN.md version 2.1 and foldpin.py, form PIN21): the cut of one
// triangle, the plane frame of a chain off the z planes against foldpin.plane_basis_pin,
// THE IN-TREE FIXTURE through the array core (test/data/identificationv2/fold/, made by
// test/identificationv2/fold/export_t7b.py --fixture) against the goldens' gated fields, a
// hanging node off its side by round-off, and THE GATE on the fold-pin lane's goldens (v2
// and v2nc) when PALACE_IDV2_FOLD_GATE names a directory of export_t7b.py's set files.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2fold.hpp"
#include "models/identificationv2foldframe.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2spread.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"
#include "utils/outputfile.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

using Arrays = std::map<std::string, npy::NpyArray>;

std::vector<double> Col(const Arrays &a, const std::string &k)
{
  return npy::Float64Values(a.at(k));
}

template <std::size_t N>
std::vector<std::array<std::int64_t, N>> Rows(const std::vector<double> &v)
{
  std::vector<std::array<std::int64_t, N>> out(v.size() / N);
  for (std::size_t i = 0; i < v.size(); i++)
  {
    out[i / N][i % N] = static_cast<std::int64_t>(v[i]);
  }
  return out;
}

// The array core's input of a set file (export_t7b.py's bt__ arrays).
BoundaryTriangles TrianglesOf(const Arrays &a)
{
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
  return t;
}

// The CSR of a recorded call's incidences (k__lo, k__hi, k__t, in their order) into its
// sorted sub-edges E.
void CallCsr(const Arrays &a, const std::string &k,
             const std::vector<std::array<std::int64_t, 2>> &E,
             std::vector<std::int64_t> &off, std::vector<std::int64_t> &val)
{
  const auto lo = Col(a, k + "__lo"), hi = Col(a, k + "__hi"), t = Col(a, k + "__t");
  std::vector<std::vector<std::int64_t>> rows(E.size());
  for (std::size_t i = 0; i < lo.size(); i++)
  {
    const std::array<std::int64_t, 2> e{static_cast<std::int64_t>(lo[i]),
                                        static_cast<std::int64_t>(hi[i])};
    const auto it = std::lower_bound(E.begin(), E.end(), e);
    REQUIRE((it != E.end() && *it == e));
    rows[it - E.begin()].push_back(static_cast<std::int64_t>(t[i]));
  }
  off.assign(1, 0);
  val.clear();
  for (const auto &r : rows)
  {
    val.insert(val.end(), r.begin(), r.end());
    off.push_back(static_cast<std::int64_t>(val.size()));
  }
}

// THE DIRECT PATH: the classification the fold reads, from the reference's recorded calls
// (export_t7b.py: the welded nodes X; 'u' the UNDECIDED call, its triangles' metal and
// truncation flags; 'd' the DIEL-UNDECIDED call on the interface surface, its candidates on
// a metal or exterior edge left out as P1 leaves them out). Node ids = the reference's.
EdgeClassification FromCalls(const Arrays &a)
{
  EdgeClassification c;
  const auto X = Col(a, "X");
  for (std::size_t i = 0; i + 2 < X.size(); i += 3)
  {
    c.node.push_back({X[i], X[i + 1], X[i + 2]});
  }
  if (a.count("u__E"))
  {
    c.edge = Rows<2>(Col(a, "u__E"));
    c.edge_class.assign(c.edge.size(), kClassS);
    c.edge_m.assign(c.edge.size(), 1);
    for (const double e : Col(a, "u__cand"))
    {
      c.edge_class[static_cast<std::size_t>(e)] = kClassUndecided;
    }
    c.triangle = Rows<3>(Col(a, "u__T"));
    const auto metal = Col(a, "u__metal"), trunc = Col(a, "u__trunc");
    for (std::size_t t = 0; t < c.triangle.size(); t++)
    {
      c.triangle_kind.push_back((metal[t] != 0.0 ? kKindMetal : 0) |
                                (trunc[t] != 0.0 ? kKindTruncation : 0));
    }
    CallCsr(a, "u", c.edge, c.edge_tri_offsets, c.edge_tri);
  }
  if (a.count("d__E"))
  {
    c.surface_edge = Rows<2>(Col(a, "d__E"));
    c.surface_triangle = Rows<3>(Col(a, "d__T"));
    CallCsr(a, "d", c.surface_edge, c.surface_edge_tri_offsets, c.surface_edge_tri);
    const auto cand = Col(a, "d__cand"), excl = Col(a, "d__excl");
    for (std::size_t i = 0; i < cand.size(); i++)
    {
      if (excl[i] == 0.0)
      {
        c.diel_edge.push_back(c.surface_edge[static_cast<std::size_t>(cand[i])]);
        c.diel_class.push_back(kClassDielUndecided);
        c.diel_m.push_back(2);
      }
    }
  }
  return c;
}

// A golden edge's gated fields (FOLD-PIN K3): its two ends (lexicographic, bit for bit from
// ends_hex), before, answer, kind, after, branch_tie, walks, tie_bound.
struct GoldenEdge
{
  std::array<Point3, 2> ends;
  std::string before, answer, kind, after;
  bool branch_tie = false, tie_bound = false;
  int walks = 1;
};

std::vector<GoldenEdge> GoldenEdges(const nlohmann::json &g)
{
  std::vector<GoldenEdge> out;
  for (const auto &e : g.at("edges"))
  {
    GoldenEdge r;
    for (std::size_t k = 0; k < 2; k++)
    {
      for (std::size_t c = 0; c < 3; c++)
      {
        r.ends[k][c] =
            std::strtod(e.at("ends_hex")[k][c].get<std::string>().c_str(), nullptr);
      }
    }
    r.before = e.at("before");
    r.answer = e.at("answer");
    r.kind = e.at("kind");
    r.after = e.at("after");
    r.branch_tie = e.at("branch_tie");
    r.tie_bound = e.at("tie_bound");
    r.walks = e.at("walks");
    out.push_back(r);
  }
  return out;
}

// A C++ reading in the goldens' words.
GoldenEdge AsGolden(const EdgeClassification &c, const FoldReading &r)
{
  static const char *kinds[] = {"SMOOTH", "FOLD-TURN", "FOLD-WINDOW", "FOLD-SHORT"};
  static const char *afters[] = {"INTERIOR", "F", "F_box", "DIEL", "dropped"};
  GoldenEdge g;
  g.ends = {c.node[r.ends[0]], c.node[r.ends[1]]};
  g.before = r.diel ? "DIEL-UNDECIDED" : "UNDECIDED";
  g.answer = (r.answer == FoldAnswer::kSmooth) ? "SMOOTH" : "FOLD";
  g.kind = kinds[static_cast<int>(r.kind)];
  g.after = afters[static_cast<int>(r.after)];
  g.branch_tie = r.branch_tie;
  g.walks = r.walks;
  g.tie_bound = r.tie_bound;
  return g;
}

bool SameEnds(const std::array<Point3, 2> &p, const std::array<Point3, 2> &q, double tol)
{
  const auto near = [&](const Point3 &a, const Point3 &b)
  {
    return std::abs(a[0] - b[0]) <= tol && std::abs(a[1] - b[1]) <= tol &&
           std::abs(a[2] - b[2]) <= tol;
  };
  return (near(p[0], q[0]) && near(p[1], q[1])) || (near(p[0], q[1]) && near(p[1], q[0]));
}

// THE GATE of one set (FOLD-PIN K3): each C++ edge matched to its golden edge by the
// unordered pair of its ends (bit for bit on the direct path, tol = 0; within tol after the
// array core), before, answer, kind, after, branch_tie, walks, tie_bound equal; it passes
// when every golden edge and every C++ edge is matched once and none differs.
struct GateCount
{
  std::size_t gold = 0, cpp = 0, matched = 0, differ = 0;
  std::vector<std::string> first;
  bool Pass() const { return matched == gold && matched == cpp && differ == 0; }
};
std::string Words(const GoldenEdge &g)
{
  return g.before + " " + g.answer + " " + g.kind + " " + g.after + " tie " +
         std::to_string(g.branch_tie) + " walks " + std::to_string(g.walks) + " bound " +
         std::to_string(g.tie_bound);
}
std::array<double, 6> Flat(const Point3 &a, const Point3 &b)
{
  return {a[0], a[1], a[2], b[0], b[1], b[2]};
}
GateCount Gate(const EdgeClassification &c, const FoldDecision &d,
               const std::vector<GoldenEdge> &gold, double tol)
{
  GateCount n{gold.size(), d.edges.size()};
  std::map<std::array<double, 6>, std::size_t> exact;
  for (std::size_t i = 0; tol == 0.0 && i < gold.size(); i++)
  {
    exact[Flat(gold[i].ends[0], gold[i].ends[1])] = i;
  }
  std::vector<char> hit(gold.size(), 0);
  for (const FoldReading &r : d.edges)
  {
    const GoldenEdge m = AsGolden(c, r);
    std::size_t i = gold.size();
    for (std::size_t k = 0; tol > 0.0 && k < gold.size() && i == gold.size(); k++)
    {
      i = (!hit[k] && SameEnds(m.ends, gold[k].ends, tol)) ? k : i;
    }
    for (const auto &key : {Flat(m.ends[0], m.ends[1]), Flat(m.ends[1], m.ends[0])})
    {
      const auto it = exact.find(key);
      i = (tol == 0.0 && i == gold.size() && it != exact.end()) ? it->second : i;
    }
    const bool same = i < gold.size() && !hit[i] && Words(m) == Words(gold[i]);
    n.matched += (i < gold.size() && !hit[i]) ? 1 : 0;
    n.differ += same ? 0 : 1;
    if (!same && n.first.size() < 5)
    {
      n.first.push_back("C++ " + Words(m) +
                        (i < gold.size() ? " golden " + Words(gold[i]) : " unmatched"));
    }
    if (i < gold.size())
    {
      hit[i] = 1;
    }
  }
  return n;
}

fs::path FixtureDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "fold";
}

}  // namespace

TEST_CASE("IdentificationV2 fold section cuts a triangle by a plane",
          "[identificationv2][Serial]")
{
  const std::array<Point3, 3> P = {Point3{0.0, 0.0, -1.0}, Point3{2.0, 0.0, 1.0},
                                   Point3{0.0, 2.0, 3.0}};
  // The plane z = 0: sides 0-1 and 2-0 cross it, 1-2 does not.
  const auto two = CutTriangle(P, {-1.0, 1.0, 3.0}, {-1, 1, 1});
  REQUIRE(two.size() == 2);
  CHECK(two[0] == Point3{1.0, 0.0, 0.0});
  CHECK(two[1] == Point3{0.0, 2.0 - 2.0 * (3.0 / 4.0), 0.0});
  // A node on the plane is taken; the side to it is not cut twice.
  const auto on = CutTriangle(P, {-1.0, 0.0, 3.0}, {-1, 0, 1});
  REQUIRE(on.size() == 2);
  CHECK(on[0] == P[1]);
  // All on one side: no cut.
  CHECK(CutTriangle(P, {1.0, 2.0, 3.0}, {1, 1, 1}).empty());
}

TEST_CASE("IdentificationV2 fold plane frame of a chain off the z planes is the pinned one",
          "[identificationv2][Serial]")
{
  // Two chains that are not fold sections, read by foldpin.plane_basis_pin (X = 10, R
  // = 1.9; its values below as hex): a tilted plane (FP-NORM flips the normal) and a
  // vertical one (FP-NAXIS at a tie: |n_y| = |n_z| = 0, the first axis is taken).
  const std::vector<double> tilted = {0, 0, 1, 1, 0, 1.3, 1, 1, 1.5, 0, 1, 1.2},
                            nm_t = {-0x1.bae1f91bf450fp-5, 0x1.f6db3d8268114p-1,
                                    0x1.7111a4eca0ee1p-3,  -0x1.eb30079dfdcfdp-1,
                                    0x1.c567697e255d6p-5,  -0x1.1b60a1eed75a7p-2};
  const PlaneFrame t = ChainPlaneFrame(tilted, nm_t, 10.0, 1.9);
  CHECK_FALSE(t.z_plane);
  CHECK(t.planar);
  CHECK(t.sign == -1);
  CHECK(t.e1 == Point3{-0x1.bae1f91bf450ep-5, 0x1.f6db3d8268114p-1, 0x1.7111a4eca0ee1p-3});
  CHECK(t.e2 == Point3{0x1.ea6834f48c4b8p-1, 0.0, 0x1.263e862c542d5p-2});
  const std::vector<double> vertical = {2, 0, 0, 2, 1, 0, 2, 1, 1, 2, 0, 1},
                            nm_v = {0, 0, 1, 0, -1, 0, 0, 0, -1, -0.0, 1, 0};
  const PlaneFrame v = ChainPlaneFrame(vertical, nm_v, 10.0, 1.9);
  CHECK(v.sign == 1);
  CHECK(v.e1 == Point3{0.0, 1.0, 0.0});
  CHECK(v.e2 == Point3{0.0, 0.0, 1.0});
  REQUIRE(v.margins.size() == 2);
  CHECK((v.margins[0].site == "FP-NAXIS" && v.margins[0].inside == 1));
  // A chain in a z plane reads no frame.
  const std::vector<double> flat = {0, 0, 1, 1, 0, 1, 1, 1, 1}, nm_f = {0, 1, 0};
  CHECK(ChainPlaneFrame(flat, nm_f, 10.0, 1.9).z_plane);
}

namespace
{

// A fixture set (export_t7b.py --fixture): the array core's input and the golden edges.
struct FixtureSet
{
  Arrays a;
  std::vector<GoldenEdge> gold;
  double X = 0.0, R = 0.0;
};
FixtureSet ReadFixture(const std::string &name)
{
  FixtureSet f;
  f.a = npy::ReadNpz(FixtureDir() / ("foldpin-fixture-" + name + ".npz"));
  std::ifstream in(FixtureDir() / ("foldpin-fixture-" + name + ".json"));
  f.gold = GoldenEdges(nlohmann::json::parse(in));
  const auto meta = Col(f.a, "meta");
  f.X = meta.at(0);
  f.R = meta.at(1);
  return f;
}

// The triangles whose sides P1 split (more than three sub-edges) and the nodes inside them.
std::pair<std::size_t, std::set<std::int64_t>> Hanging(const EdgeClassification &c)
{
  std::vector<std::set<std::int64_t>> nodes(c.triangle.size());
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    for (auto k = c.edge_tri_offsets[e]; k < c.edge_tri_offsets[e + 1]; k++)
    {
      nodes[c.edge_tri[k]].insert(c.edge[e].begin(), c.edge[e].end());
    }
  }
  std::pair<std::size_t, std::set<std::int64_t>> out{0, {}};
  for (std::size_t t = 0; t < c.triangle.size(); t++)
  {
    for (const std::int64_t i : nodes[t])
    {
      const auto &v = c.triangle[t];
      if (i != v[0] && i != v[1] && i != v[2])
      {
        out.second.insert(i);
      }
    }
    out.first += (nodes[t].size() > 3) ? 1 : 0;
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 fold reads the in-tree fixture as the goldens",
          "[identificationv2][Serial]")
{
  // Through the array core (P1's path: ClassifyBoundaryTriangles, then DecideFolds), every
  // golden edge of each fixture set: two non-conforming sets, three whose three fields are
  // not trivial (FOLD-PIN K3: the kind and the three fields array-equal) and stag1e-10,
  // whose FP-SIDE decisions 1.23 and 1.65 guards off the cut plane read on it under an
  // angle guard gA doubled (ruling P2-R42 (2): the review's F4).
  for (const std::string name :
       {"nc-hang-q", "nc-red1", "tree4", "tree5", "bump4", "stag1e-10"})
  {
    CAPTURE(name);
    const FixtureSet f = ReadFixture(name);
    EdgeClassification c = ClassifyBoundaryTriangles(TrianglesOf(f.a), f.X, f.R);
    const FoldDecision d = DecideFolds(c, f.X, f.R);
    const GateCount n = Gate(c, d, f.gold, 1e-6);
    CAPTURE(n.gold, n.cpp, n.matched, n.differ, n.first);
    CHECK(n.Pass());
  }
}

TEST_CASE("IdentificationV2 fold readings made over the ranks are the one-by-one loop's",
          "[identificationv2][Serial][Parallel]")
{
  // DecideFolds with the root's spread (each edge's flood on the root, the rest of its
  // reading on a rank from the packed flood and the guard's state: kind kFoldSections)
  // against DecideFolds without one: every member of every reading, the margins among
  // them, and the classes after. Collective: every rank opens the session; the root reads.
  const auto same = [](const FoldReading &a, const FoldReading &b)
  {
    bool margins = a.margins.size() == b.margins.size();
    for (std::size_t i = 0; margins && i < a.margins.size(); i++)
    {
      margins = a.margins[i].site == b.margins[i].site &&
                a.margins[i].inside_max == b.margins[i].inside_max &&
                a.margins[i].outside_min == b.margins[i].outside_min &&
                a.margins[i].inside == b.margins[i].inside;
    }
    return margins && a.edge == b.edge && a.diel == b.diel && a.ends == b.ends &&
           a.answer == b.answer && a.kind == b.kind && a.after == b.after &&
           a.code_at_M == b.code_at_M && a.orient == b.orient && a.nseg == b.nseg &&
           a.nV == b.nV && a.nkept == b.nkept && a.branch == b.branch &&
           std::memcmp(&a.turn_deg, &b.turn_deg, sizeof(double)) == 0 &&
           std::memcmp(&a.kept_length, &b.kept_length, sizeof(double)) == 0 &&
           a.branch_tie == b.branch_tie && a.walks == b.walks && a.tie_bound == b.tie_bound;
  };
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  std::size_t readings = 0;
  for (const std::string name :
       {"nc-hang-q", "nc-red1", "tree4", "tree5", "bump4", "stag1e-10"})
  {
    CAPTURE(name);
    const FixtureSet f = ReadFixture(name);
    EdgeClassification c0 = ClassifyBoundaryTriangles(TrianglesOf(f.a), f.X, f.R);
    EdgeClassification c1 = c0;
    const FoldDecision one = DecideFolds(c0, f.X, f.R);
    RootSpread spread(MPI_COMM_WORLD);
    FoldDecision over;
    if (root)
    {
      over = DecideFolds(c1, f.X, f.R, &spread);
    }
    spread.Finish();
    if (root)
    {
      REQUIRE(over.edges.size() == one.edges.size());
      std::size_t equal = 0;
      for (std::size_t i = 0; i < one.edges.size(); i++)
      {
        equal += same(one.edges[i], over.edges[i]);
      }
      CHECK(equal == one.edges.size());
      CHECK(c1.edge_class == c0.edge_class);
      CHECK(c1.diel_class == c0.diel_class);
      readings += one.edges.size();
    }
  }
  CHECK((!root || readings > 0));
}

TEST_CASE("IdentificationV2 fold reads a hanging node off its side by round-off as on it",
          "[identificationv2][Serial]")
{
  // nc-hang-q's hanging node (a node P1 puts strictly inside a triangle's side) moved off
  // the side by 1e-15 um in z, far below tol = 4096 eps (X + R): P1 still splits the side
  // (the same number of split triangles, the same nodes inside them) and every golden edge
  // reads as the goldens (FOLD-PIN K6; fold-pin ruling P2-R25's item owed to the port).
  const FixtureSet f = ReadFixture("nc-hang-q");
  BoundaryTriangles t = TrianglesOf(f.a);
  const EdgeClassification c0 = ClassifyBoundaryTriangles(t, f.X, f.R);
  const auto [split0, inside0] = Hanging(c0);
  REQUIRE(split0 > 0);
  std::size_t moved = 0;
  for (const std::int64_t h : inside0)
  {
    for (std::size_t i = 0; i + 2 < t.xyz.size(); i += 3)
    {
      const bool at = t.xyz[i] == c0.node[h][0] && t.xyz[i + 1] == c0.node[h][1] &&
                      t.xyz[i + 2] == c0.node[h][2];
      moved += at ? 1 : 0;
      t.xyz[i + 2] += at ? 1e-15 : 0.0;
    }
  }
  REQUIRE(moved > 0);
  EdgeClassification c1 = ClassifyBoundaryTriangles(t, f.X, f.R);
  const auto [split1, inside1] = Hanging(c1);
  CHECK(split1 == split0);
  CHECK(inside1.size() == inside0.size());
  const GateCount n = Gate(c1, DecideFolds(c1, f.X, f.R), f.gold, 1e-6);
  CAPTURE(moved, n.gold, n.cpp, n.matched, n.differ, n.first);
  CHECK(n.Pass());
}

TEST_CASE("IdentificationV2 fold rebuilds the chains where an undecided edge reads smooth",
          "[identificationv2][Serial]")
{
  // Design note 7.6 (R16): after the decision P1's BuildChains on the reclassified edges; a
  // chain touching no node of an edge read SMOOTH is one of P1's chains before it, node for
  // node; no chain ENDS at a node of such an edge (a facet edge is no contact any more).
  const FixtureSet f = ReadFixture("nc-hang-q");
  EdgeClassification c = ClassifyBoundaryTriangles(TrianglesOf(f.a), f.X, f.R);
  const ChainSet before = BuildChains(c, f.X, f.R);
  const FoldDecision d = DecideFolds(c, f.X, f.R);
  const ChainSet after = RebuildChainsAfterFolds(c, f.X, f.R);
  std::set<std::int64_t> facet;
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    if (c.edge_facet[e])
    {
      facet.insert(c.edge[e].begin(), c.edge[e].end());
    }
  }
  REQUIRE(!facet.empty());
  const auto apart = [&](const EdgeChain &ch)
  {
    return std::none_of(ch.node.begin(), ch.node.end(),
                        [&](auto i) { return facet.count(i); });
  };
  std::set<std::vector<std::int64_t>> b, a;
  std::size_t joined = 0;
  for (const EdgeChain &ch : before.chains)
  {
    if (apart(ch))
    {
      b.insert(ch.node);
    }
  }
  for (const EdgeChain &ch : after.chains)
  {
    if (apart(ch))
    {
      a.insert(ch.node);
    }
    joined += apart(ch) ? 0 : 1;
    const bool end0 = ch.ends[0] == kEndEnd && facet.count(ch.node.front()),
               end1 = ch.ends[1] == kEndEnd && facet.count(ch.node.back());
    CHECK_FALSE((!ch.loop && (end0 || end1)));
  }
  CAPTURE(before.chains.size(), after.chains.size(), joined, d.edges.size());
  CHECK(a == b);
  CHECK(joined > 0);
}

namespace
{

// The C++ readings of a set for compare_fold.py: per edge its reference node ids (the
// direct path's), its gated fields in the goldens' words and its diagnostics (code, orient,
// sizes, FP-BRANCH, the turn, the kept length, the margins [largest inside, smallest
// outside, count]).
nlohmann::json Readings(const EdgeClassification &c, const FoldDecision &d)
{
  nlohmann::json out = nlohmann::json::array();
  for (const FoldReading &r : d.edges)
  {
    const GoldenEdge g = AsGolden(c, r);
    nlohmann::json e = {{"ends", r.ends},
                        {"before", g.before},
                        {"answer", g.answer},
                        {"kind", g.kind},
                        {"after", g.after},
                        {"code", r.code_at_M},
                        {"orient", r.orient},
                        {"nseg", r.nseg},
                        {"nV", r.nV},
                        {"nkept", r.nkept},
                        {"branch", r.branch},
                        {"walks", r.walks},
                        {"branch_tie", r.branch_tie},
                        {"tie_bound", r.tie_bound},
                        {"kept_length", r.kept_length}};
    e["turn_deg"] = std::isnan(r.turn_deg) ? nlohmann::json() : nlohmann::json(r.turn_deg);
    for (const FoldMargin &m : r.margins)
    {
      e["margins"][m.site] = {m.inside_max,
                              std::isinf(m.outside_min) ? -1.0 : m.outside_min, m.inside};
    }
    out.push_back(e);
  }
  return out;
}

// P1's sub-edges and their metal incidences by position (P2-R25's owed check): per sub-edge
// its two ends (lexicographic) and, per metal triangle holding it, its corners (sorted);
// one row each, sorted, so that two classifications of one mesh compare whatever their node
// ids.
std::vector<std::vector<double>> SubEdgeRows(const EdgeClassification &c)
{
  std::vector<std::vector<double>> rows;
  for (std::size_t e = 0; e < c.edge.size(); e++)
  {
    std::array<Point3, 2> ends{c.node[c.edge[e][0]], c.node[c.edge[e][1]]};
    std::sort(ends.begin(), ends.end());
    std::vector<double> row(ends[0].begin(), ends[0].end());
    row.insert(row.end(), ends[1].begin(), ends[1].end());
    rows.push_back(row);
    for (auto k = c.edge_tri_offsets[e]; k < c.edge_tri_offsets[e + 1]; k++)
    {
      const auto &t = c.triangle[c.edge_tri[k]];
      std::array<Point3, 3> P{c.node[t[0]], c.node[t[1]], c.node[t[2]]};
      std::sort(P.begin(), P.end());
      std::vector<double> inc = row;
      for (const Point3 &p : P)
      {
        inc.insert(inc.end(), p.begin(), p.end());
      }
      inc.push_back((c.triangle_kind[c.edge_tri[k]] & kKindMetal) ? 1.0 : 0.0);
      rows.push_back(inc);
    }
  }
  std::sort(rows.begin(), rows.end());
  return rows;
}

}  // namespace

TEST_CASE("IdentificationV2 fold reads the fold-pin goldens", "[identificationv2][Serial]")
{
  // THE GATE OF THE FOLD COMMITS (fold-pin ruling FP-R20; P2-R25): PALACE_IDV2_FOLD_GATE a
  // directory of export_t7b.py's set files <set>.npz, PALACE_IDV2_FOLD_GOLDENS the fold-pin
  // lane's goldens/ (v2/, v2nc/). Per set: the direct path (the reference's recorded calls)
  // gated bit for bit by ends; where the set has the array core's input, P1's sub-edges and
  // incidences equal the reference's (P1NC) and P1's path gated within 1e-6 um. A set with
  // no golden (goldens/v2nc-fp-g7's offsets) is read, not gated. PALACE_IDV2_FOLD_OUT: per
  // set <set>.json (and <set>-p1.json) of the C++ readings for compare_fold.py.
  const char *dir = std::getenv("PALACE_IDV2_FOLD_GATE"),
             *gold = std::getenv("PALACE_IDV2_FOLD_GOLDENS"),
             *out = std::getenv("PALACE_IDV2_FOLD_OUT");
  if (!dir || !gold)
  {
    SKIP("PALACE_IDV2_FOLD_GATE and PALACE_IDV2_FOLD_GOLDENS are not set");
  }
  std::vector<fs::path> files;
  for (const auto &entry : fs::directory_iterator(dir))
  {
    files.push_back(entry.path());
  }
  std::sort(files.begin(), files.end());
  std::size_t sets = 0, passed = 0, edges = 0, p1sets = 0, p1passed = 0, p1nc = 0;
  for (const fs::path &file : files)
  {
    if (file.extension() != ".npz")
    {
      continue;
    }
    const std::string name = file.stem().string();
    CAPTURE(name);
    const Arrays a = npy::ReadNpz(file);
    const auto meta = Col(a, "meta");
    const fs::path g2 = fs::path(gold) / "v2" / ("golden2-foldpin-" + name + ".json"),
                   gnc = fs::path(gold) / "v2nc" / ("golden2-foldpin-" + name + ".json");
    const fs::path gp = fs::exists(g2) ? g2 : gnc;
    std::vector<GoldenEdge> golden;
    if (fs::exists(gp))
    {
      std::ifstream in(gp);
      golden = GoldenEdges(nlohmann::json::parse(in));
    }
    EdgeClassification c = FromCalls(a);
    const FoldDecision d = DecideFolds(c, meta[0], meta[1]);
    if (out)
    {
      WriteOutputFile(fs::path(out) / (name + ".json"),
                      [&](std::ostream &s) { s << Readings(c, d).dump() << "\n"; });
    }
    if (!fs::exists(gp))
    {
      WARN(name << ": read, not gated (" << d.edges.size() << " edges)");
      continue;
    }
    const GateCount n = Gate(c, d, golden, 0.0);
    sets++;
    passed += n.Pass() ? 1 : 0;
    edges += n.matched;
    CAPTURE(n.gold, n.cpp, n.matched, n.differ, n.first);
    CHECK(n.Pass());
    if (!a.count("bt__xyz"))
    {
      continue;
    }
    EdgeClassification c1 = ClassifyBoundaryTriangles(TrianglesOf(a), meta[0], meta[1]);
    const bool same_subs =
        a.count("u__E")
            ? SubEdgeRows(c1) == SubEdgeRows(c)
            : std::count(c1.edge_class.begin(), c1.edge_class.end(), kClassUndecided) == 0;
    p1nc += same_subs ? 1 : 0;
    CHECK(same_subs);
    const FoldDecision d1 = DecideFolds(c1, meta[0], meta[1]);
    const GateCount n1 = Gate(c1, d1, golden, 1e-6);
    p1sets++;
    p1passed += n1.Pass() ? 1 : 0;
    CAPTURE(n1.gold, n1.cpp, n1.matched, n1.differ, n1.first);
    CHECK(n1.Pass());
    if (out)
    {
      WriteOutputFile(fs::path(out) / (name + "-p1.json"),
                      [&](std::ostream &s) { s << Readings(c1, d1).dump() << "\n"; });
    }
  }
  WARN("fold gate: " << passed << " of " << sets << " sets pass on the direct path ("
                     << edges << " edges matched); P1's path " << p1passed << " of "
                     << p1sets
                     << "; P1's sub-edges and incidences equal the reference's on " << p1nc
                     << " of " << p1sets);
}
