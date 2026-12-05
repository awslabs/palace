// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P1: the array core of the edge stage
// (ClassifyBoundaryTriangles), on hand-built triangles and on base 12's nonconforming
// layouts against P1's oracle.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <map>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2geometry.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
namespace fs = std::filesystem;

namespace
{

using identv2::BoundaryTriangles;
using identv2::EdgeClassification;
using identv2::Point3;

void Add(BoundaryTriangles &t, const std::array<double, 9> &xyz, int attribute,
         std::uint8_t kind, int material_0 = -1, int material_1 = -1)
{
  t.xyz.insert(t.xyz.end(), xyz.begin(), xyz.end());
  t.attribute.push_back(attribute);
  t.kind.push_back(kind);
  t.material.insert(t.material.end(), {material_0, material_1});
}

// The index of the sub-edge between the welded nodes at a and b (exact positions), or -1.
long EdgeIndex(const EdgeClassification &e, const Point3 &a, const Point3 &b)
{
  const auto ia = std::find(e.node.begin(), e.node.end(), a) - e.node.begin();
  const auto ib = std::find(e.node.begin(), e.node.end(), b) - e.node.begin();
  const std::array<std::int64_t, 2> key = {std::min(ia, ib), std::max(ia, ib)};
  const auto it = std::find(e.edge.begin(), e.edge.end(), key);
  return it == e.edge.end() ? -1 : static_cast<long>(it - e.edge.begin());
}

// The class of that sub-edge, or -1 when there is none.
int ClassOf(const EdgeClassification &e, const Point3 &a, const Point3 &b)
{
  const long i = EdgeIndex(e, a, b);
  return i < 0 ? -1 : e.edge_class[i];
}

double ClassLength(const EdgeClassification &e, int cls)
{
  double length = 0.0;
  for (std::size_t i = 0; i < e.edge.size(); i++)
  {
    const Point3 &a = e.node[e.edge[i][0]], &b = e.node[e.edge[i][1]];
    length +=
        (e.edge_class[i] == cls) ? std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]) : 0.0;
  }
  return length;
}

}  // namespace

TEST_CASE("IdentificationV2 edges: every metal class on hand-built triangles",
          "[identificationv2][Serial]")
{
  // A metal sheet [0, 2]^2 (attribute 3) whose sides meet: a truncation face (C), a port
  // face (no kind bit: S, decision 2493), a vertical metal face (two metal half-planes, not
  // opposite: UNDECIDED), a coplanar and a vertical metal face (three half-planes: W); the
  // diagonal is INTERIOR.
  BoundaryTriangles t;
  Add(t, {0, 0, 0, 2, 0, 0, 2, 2, 0}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 2, 2, 0, 0, 2, 0}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 2, 0, 0, 1, 0, -1}, 10, identv2::kKindTruncation);
  Add(t, {2, 0, 0, 2, 2, 0, 2, 1, -1}, 11, 0);
  Add(t, {0, 2, 0, 2, 2, 0, 1, 2, 1}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 0, 2, 0, -1, 1, 0}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 0, 2, 0, 0, 1, 1}, 3, identv2::kKindMetal);
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 2.0, 1.9);
  CHECK(ClassOf(e, {0, 0, 0}, {2, 0, 0}) == identv2::kClassC);
  CHECK(ClassOf(e, {2, 0, 0}, {2, 2, 0}) == identv2::kClassS);
  CHECK(ClassOf(e, {0, 2, 0}, {2, 2, 0}) == identv2::kClassUndecided);
  CHECK(ClassOf(e, {0, 0, 0}, {0, 2, 0}) == identv2::kClassW);
  CHECK(ClassOf(e, {0, 0, 0}, {2, 2, 0}) == identv2::kClassInterior);
  CHECK(ClassOf(e, {0, 2, 0}, {1, 2, 1}) == identv2::kClassS);
  CHECK(ClassOf(e, {0, 0, 0}, {1, 0, -1}) == identv2::kClassNone);
  const long w = EdgeIndex(e, {0, 0, 0}, {0, 2, 0});
  REQUIRE(w >= 0);
  CHECK(e.edge_m[w] == 3);
  CHECK(e.metal_attribute[w] == 3);
  const long s = EdgeIndex(e, {0, 0, 0}, {2, 0, 0});
  REQUIRE(s >= 0);
  CHECK(e.n_metal[s] == Point3{0.0, 1.0, 0.0});

  // An exterior PEC face (metal and truncation) beside a coplanar non-metal truncation
  // face: their shared edge is C, the PEC face's free edge S (the truncation of the metal
  // itself does not count: SPEC S1.2).
  BoundaryTriangles x;
  Add(x, {0, 0, 0, 1, 0, 0, 0, 1, 0}, 1, identv2::kKindMetal | identv2::kKindTruncation);
  Add(x, {1, 0, 0, 0, 1, 0, 1, 1, 0}, 2, identv2::kKindTruncation);
  const EdgeClassification ex = identv2::ClassifyBoundaryTriangles(x, 1.0, 1.9);
  CHECK(ClassOf(ex, {1, 0, 0}, {0, 1, 0}) == identv2::kClassC);
  CHECK(ClassOf(ex, {0, 0, 0}, {1, 0, 0}) == identv2::kClassS);
  CHECK(ClassOf(ex, {1, 0, 0}, {1, 1, 0}) == identv2::kClassNone);
}

TEST_CASE("IdentificationV2 edges: dielectric folds and untagged faces",
          "[identificationv2][Serial]")
{
  using identv2::kKindUntagged;
  BoundaryTriangles t;
  Add(t, {0, 0, 5, 1, 0, 5, 0.5, 1, 5}, 20, 0, 1, 2);  // three interface half-planes: DIEL
  Add(t, {0, 0, 5, 1, 0, 5, 0.5, -1, 5}, 21, 0, 3, 1);
  Add(t, {0, 0, 5, 1, 0, 5, 0.5, 0, 6}, 22, 0, 2, 3);
  Add(t, {1, 0, 5, 0.5, 1, 5, 0, 0, 5}, 0, kKindUntagged, 1,
      2);                                              // = a boundary face: dropped
  Add(t, {5, 0, 0, 6, 0, 0, 5.5, 1, 0}, 20, 0, 1, 2);  // two, not opposite: DIEL-UNDECIDED
  Add(t, {5, 0, 0, 6, 0, 0, 5.5, 0, 1}, 20, 0, 1, 2);
  Add(t, {5, 0, 0, 6, 0, 0, 5.5, -1, 0}, 23, 0, 1, 1);    // one material: no interface
  Add(t, {10, 0, 0, 11, 0, 0, 10.5, 1, 0}, 20, 0, 1, 2);  // a fold made by an untagged face
  Add(t, {10, 0, 0, 11, 0, 0, 10.5, 0, 1}, 0, kKindUntagged, 1, 2);
  Add(t, {20, 0, 0, 21, 0, 0, 20.5, 1, 0}, 3,
      identv2::kKindMetal);  // a metal edge: removed
  Add(t, {20, 0, 0, 21, 0, 0, 20.5, 0, 1}, 20, 0, 1, 2);
  Add(t, {30, 0, 0, 31, 0, 0, 30.5, 1, 0}, 10,
      identv2::kKindTruncation);  // exterior: removed
  Add(t, {30, 0, 0, 31, 0, 0, 30.5, 0, 1}, 20, 0, 1, 2);
  Add(t, {30, 0, 0, 31, 0, 0, 30.5, -1, 0}, 20, 0, 1, 2);
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 31.0, 1.9);
  const auto diel = [&](const Point3 &a, const Point3 &b)
  {
    const auto ia = std::find(e.node.begin(), e.node.end(), a) - e.node.begin();
    const auto ib = std::find(e.node.begin(), e.node.end(), b) - e.node.begin();
    const std::array<std::int64_t, 2> key = {std::min(ia, ib), std::max(ia, ib)};
    const auto it = std::find(e.diel_edge.begin(), e.diel_edge.end(), key);
    return it == e.diel_edge.end() ? -1 : int(e.diel_class[it - e.diel_edge.begin()]);
  };
  CHECK(diel({0, 0, 5}, {1, 0, 5}) == identv2::kClassDiel);
  CHECK(diel({5, 0, 0}, {6, 0, 0}) == identv2::kClassDielUndecided);
  CHECK(diel({10, 0, 0}, {11, 0, 0}) == identv2::kClassDielUndecided);
  CHECK(diel({20, 0, 0}, {21, 0, 0}) == -1);
  CHECK(diel({30, 0, 0}, {31, 0, 0}) == -1);
  CHECK(ClassOf(e, {20, 0, 0}, {21, 0, 0}) == identv2::kClassS);
  CHECK(e.untagged_dropped == 1);
  // The surface's m(e) beside each class (the dump's edge_m): 2 at DIEL-UNDECIDED, at
  // least 3 at DIEL.
  REQUIRE(e.diel_m.size() == e.diel_class.size());
  for (std::size_t i = 0; i < e.diel_m.size(); i++)
  {
    CHECK(((e.diel_class[i] == identv2::kClassDiel) ? (e.diel_m[i] >= 3)
                                                    : (e.diel_m[i] == 2)));
  }
  CHECK(e.diel_edge.size() == 3);
}

TEST_CASE("IdentificationV2 edges: the weld is the transitive closure at the smallest copy",
          "[identificationv2][Serial]")
{
  // Three copies of the corner (1, 0, 0), each within tol_G1 of the next and the two ends
  // 1.4 tol_G1 apart, are ONE welded node (the reference's connected components, W1),
  // placed at the lexicographically smallest copy under either order of the triangles (C1).
  const double tol = identv2::FilterTolerance(2.0, 1.9);
  for (const bool reversed : {false, true})
  {
    BoundaryTriangles t;
    std::vector<std::array<double, 9>> tri = {{0, 0, 0, 1, 0, 0, 0, 1, 0},
                                              {1 + 0.7 * tol, 0, 0, 2, 0, 0, 2, 1, 0},
                                              {1 + 1.4 * tol, 0, 0, 1, -1, 0, 2, -1, 0}};
    if (reversed)
    {
      std::reverse(tri.begin(), tri.end());
    }
    for (const auto &xyz : tri)
    {
      Add(t, xyz, 3, identv2::kKindMetal);
    }
    const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 2.0, 1.9);
    CHECK(e.node.size() == 7);
    CHECK(std::find(e.node.begin(), e.node.end(), Point3{1, 0, 0}) != e.node.end());
  }
  // The control: two copies 1.5 tol_G1 apart stay two nodes.
  BoundaryTriangles t;
  Add(t, {0, 0, 0, 1, 0, 0, 0, 1, 0}, 3, identv2::kKindMetal);
  Add(t, {1 + 1.5 * tol, 0, 0, 2, 0, 0, 2, 1, 0}, 3, identv2::kKindMetal);
  CHECK(identv2::ClassifyBoundaryTriangles(t, 2.0, 1.9).node.size() == 6);
  // MINOR-2 of the code review: a rotated 40 x 10 um sheet at a chip offset and its twin
  // 0.3 tol_G1 away along x, copies on both sides of the weld grid's walls (cell 2 tol_G1):
  // welded, the sheet keeps its 41 x 11 nodes and ONE loop.
  const double X = 1.0e4, tol_x = identv2::FilterTolerance(X, 1.9);
  const double c = std::cos(0.3711), s = std::sin(0.3711);
  BoundaryTriangles twins;
  std::size_t straddle = 0;
  for (int n = 0; n < 800; n++)
  {
    const int copy = n / 400, i = (n % 400) / 10, j = n % 10;
    std::array<double, 12>
        q{};  // the cell's corners (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)
    for (int k = 0; k < 4; k++)
    {
      const double u = i + (k == 1 || k == 2), v = j + (k >= 2);
      const double x0 = 5250.37 + c * u - s * v, x1 = x0 + 0.3 * tol_x;
      q[3 * k] = copy ? x1 : x0;
      q[3 * k + 1] = -3450.21 + s * u + c * v;
      straddle += std::floor(x0 / (2 * tol_x)) != std::floor(x1 / (2 * tol_x));
    }
    Add(twins, {q[0], q[1], q[2], q[3], q[4], q[5], q[6], q[7], q[8]}, 5,
        identv2::kKindMetal);
    Add(twins, {q[0], q[1], q[2], q[6], q[7], q[8], q[9], q[10], q[11]}, 5,
        identv2::kKindMetal);
  }
  const EdgeClassification w = identv2::ClassifyBoundaryTriangles(twins, X, 1.9);
  CHECK(straddle > 0);
  CHECK(w.node.size() == 41 * 11);
  const auto chains = identv2::BuildChains(w, X, 1.9);
  CHECK((chains.chains.size() == 1 && chains.loops == 1 && chains.kept_nodes == 4));
}

TEST_CASE("IdentificationV2 edges: the metal attribute is the smallest attribute (C2)",
          "[identificationv2][Serial]")
{
  for (const bool reversed : {false, true})
  {
    // Two coincident metal triangles of attributes 7 and 5 merge once, keeping 5.
    BoundaryTriangles t;
    Add(t, {0, 0, 0, 1, 0, 0, 0, 1, 0}, reversed ? 5 : 7, identv2::kKindMetal);
    Add(t, {1, 0, 0, 0, 1, 0, 0, 0, 0}, reversed ? 7 : 5, identv2::kKindMetal);
    // Two non-coincident metal triangles on the same side of one edge (MINOR-2): one
    // half-plane, metal attribute 3 = the smaller one, whichever incidence comes first.
    Add(t, {5, 0, 0, 6, 0, 0, 5.5, 1, 0}, reversed ? 3 : 4, identv2::kKindMetal);
    Add(t, {6, 0, 0, 5, 0, 0, 5.5, 0.5, 0}, reversed ? 4 : 3, identv2::kKindMetal);
    const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 6.0, 1.9);
    CHECK(e.merged == 1);
    CHECK(e.merged_different_attribute == 1);
    const long a = EdgeIndex(e, {0, 0, 0}, {1, 0, 0}),
               b = EdgeIndex(e, {5, 0, 0}, {6, 0, 0});
    REQUIRE((a >= 0 && b >= 0));
    CHECK(e.metal_attribute[a] == 5);
    CHECK((e.metal_attribute[b] == 3 && e.edge_m[b] == 1 &&
           e.edge_class[b] == identv2::kClassS));
    CHECK(e.edge_attribute_differs == 1);
  }
}

TEST_CASE("IdentificationV2 edges: the merge keeps its dropped copies' attributes",
          "[identificationv2][Serial]")
{
  // Ruling P3B-R31 (P1's owed small commit, item 6): one face carrying a PEC (attribute 5)
  // and an Ls sheet (attribute 7), both metal, merges once and keeps 5; the dropped copy's
  // attribute 7 stays with the kept triangle, in either gather order. A truncation copy of
  // the same face is another kind (kept apart); a lone triangle drops nothing.
  for (const bool reversed : {false, true})
  {
    BoundaryTriangles t;
    Add(t, {0, 0, 0, 1, 0, 0, 0, 1, 0}, reversed ? 5 : 7, identv2::kKindMetal);
    Add(t, {1, 0, 0, 0, 1, 0, 0, 0, 0}, reversed ? 7 : 5, identv2::kKindMetal);
    Add(t, {0, 0, 0, 0, 1, 0, 1, 0, 0}, 9, identv2::kKindTruncation);
    Add(t, {1, 0, 0, 1, 1, 0, 0, 1, 0}, 3, identv2::kKindMetal);
    const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 2.0, 1.9);
    REQUIRE(e.triangle.size() == 3);
    REQUIRE(e.merged_attribute_offsets.size() == 4);
    CHECK(e.merged == 1);
    for (std::size_t k = 0; k < e.triangle.size(); k++)
    {
      CAPTURE(reversed, k);
      const auto lo = e.merged_attribute_offsets[k], hi = e.merged_attribute_offsets[k + 1];
      const bool pec =
          e.triangle_attribute[k] == 5 && e.triangle_kind[k] == identv2::kKindMetal;
      CHECK(hi - lo == (pec ? 1 : 0));
      CHECK((!pec || e.merged_attributes[lo] == 7));
    }
    CHECK(e.merged_attributes == std::vector<int>{7});
  }
}

TEST_CASE("IdentificationV2 edges: a face turning by less than alpha_F is flat",
          "[identificationv2][Serial]")
{
  // Round 19i's flat test (R19I-R19; P1's owed small commit, item 20): two metal faces on
  // the edge (0, 0, 0)-(2, 0, 0), one in z = 0, the other turning out of it by about z rad:
  // below alpha_F = 2e-4 rad (1e-4, 1.9e-4 either way) INTERIOR, far beyond the length
  // tolerance; above it (2.1e-4 either way, 3e-4) two metal half-planes not opposite:
  // UNDECIDED (alpha_F pinned to 5 %, MINORS-OWED 108). The same half-plane test is
  // unchanged.
  for (const double z : {1e-4, -1e-4, 1.9e-4, -1.9e-4, 2.1e-4, -2.1e-4, 3e-4})
  {
    CAPTURE(z);
    BoundaryTriangles t;
    Add(t, {0, 0, 0, 2, 0, 0, 1, -1, 0}, 3, identv2::kKindMetal);
    Add(t, {0, 0, 0, 2, 0, 0, 1, 1, z}, 3, identv2::kKindMetal);
    const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 2.0, 1.9);
    CHECK(ClassOf(e, {0, 0, 0}, {2, 0, 0}) ==
          (std::abs(z) < 2e-4 ? identv2::kClassInterior : identv2::kClassUndecided));
  }
}

TEST_CASE("IdentificationV2 edges: a hanging node splits the coarse edge",
          "[identificationv2][Serial]")
{
  // A coarse metal triangle below y = 0 and two fine ones above it meeting at the hanging
  // node (1, 0, 0): the common subdivision gives two INTERIOR sub-edges and no edge (0,
  // 0)-(2, 0).
  BoundaryTriangles t;
  Add(t, {0, 0, 0, 2, 0, 0, 1, -1, 0}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 1, 0, 0, 0.5, 1, 0}, 3, identv2::kKindMetal);
  Add(t, {1, 0, 0, 2, 0, 0, 1.5, 1, 0}, 3, identv2::kKindMetal);
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 2.0, 1.9);
  CHECK(ClassOf(e, {0, 0, 0}, {1, 0, 0}) == identv2::kClassInterior);
  CHECK(ClassOf(e, {1, 0, 0}, {2, 0, 0}) == identv2::kClassInterior);
  CHECK(ClassOf(e, {0, 0, 0}, {2, 0, 0}) == -1);
  CHECK(std::abs(ClassLength(e, identv2::kClassS) -
                 (2 * std::sqrt(2.0) + 4 * std::sqrt(1.25))) < 1e-12);
}

namespace
{

fs::path T7Dir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "t7";
}

// One mesh of a T7 file (tag "ref" or "nc"): its triangles, X and R.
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

// The rows of edges as the oracle writes them: the two end positions, 6 values an edge.
std::vector<double> Rows(const EdgeClassification &e,
                         const std::vector<std::array<std::int64_t, 2>> &edges)
{
  std::vector<double> rows;
  for (const auto &[a, b] : edges)
  {
    rows.insert(rows.end(), e.node[a].begin(), e.node[a].end());
    rows.insert(rows.end(), e.node[b].begin(), e.node[b].end());
  }
  return rows;
}

}  // namespace

TEST_CASE("IdentificationV2 edges: base 12's nonconforming layouts equal P1's oracle",
          "[identificationv2][Serial]")
{
  // T7 (MAJOR-1): base 12's test_nonconforming layouts, each conforming and with hanging
  // nodes (tools/make_t7_arrays.py of lane idv2-p1), fed as arrays; the oracle = classify
  // without smooth_folds on the same arrays. Every sub-edge's end positions (bits), class
  // and metal attribute equal, n_metal to 1e-12, the dielectric edges equal; then the
  // test's own claim: the class lengths of the two meshes equal, and its expected lengths.
  int files = 0;
  for (const auto &entry : fs::directory_iterator(T7Dir()))
  {
    if (entry.path().extension() != ".npz")
    {
      continue;
    }
    files++;
    const auto a = npy::ReadNpz(entry.path());
    std::map<int, double> length[2];
    for (int k = 0; k < 2; k++)
    {
      const std::string tag = k ? "nc" : "ref";
      INFO(entry.path().filename().string() << " " << tag);
      double X = 0.0, R = 0.0;
      const auto e = identv2::ClassifyBoundaryTriangles(FromArrays(a, tag, X, R), X, R);
      const auto cls = npy::Float64Values(a.at(tag + "__edge_class"));
      const auto attribute =
          npy::Float64Values(a.at(tag + "__edge_conductor"));  // stored name
      const auto n_metal = npy::Float64Values(a.at(tag + "__edge_nmetal"));
      REQUIRE(Rows(e, e.edge) == npy::Float64Values(a.at(tag + "__edge_xyz")));
      CHECK(Rows(e, e.diel_edge) == npy::Float64Values(a.at(tag + "__diel_xyz")));
      std::size_t bad = 0;
      for (std::size_t i = 0; i < e.edge.size(); i++)
      {
        bad += (e.edge_class[i] != cls[i]) || (e.metal_attribute[i] != attribute[i]);
        for (int c = 0; c < 3 && e.edge_m[i] == 1; c++)
        {
          bad += !(std::abs(e.n_metal[i][c] - n_metal[3 * i + c]) <= 1e-12);
        }
        const Point3 &p = e.node[e.edge[i][0]], &q = e.node[e.edge[i][1]];
        length[k][e.edge_class[i]] += std::hypot(q[0] - p[0], q[1] - p[1], q[2] - p[2]);
      }
      CHECK(bad == 0);
    }
    for (int c = identv2::kClassS; c <= identv2::kClassW; c++)
    {
      INFO(entry.path().filename().string() << " class " << c);
      CHECK(std::abs(length[0][c] - length[1][c]) <= 1e-9 * std::max(1.0, length[0][c]));
    }
    const auto expect = npy::Float64Values(a.at("nc__expect"));
    for (std::size_t i = 0; i + 1 < expect.size(); i += 2)
    {
      INFO(entry.path().filename().string() << " expected class " << expect[i]);
      CHECK(std::abs(length[1][static_cast<int>(expect[i])] - expect[i + 1]) <= 1e-9);
    }
  }
  CHECK(files == 7);
}

TEST_CASE("IdentificationV2 edges: the output is free of the order and of the origin",
          "[identificationv2][Serial]")
{
  // test_invariance at P1 level (C1-C3): the triangles in reverse order, the corners of
  // each rotated and its side materials swapped, give the same output bit for bit; the
  // layout moved by (64, -32, 16) gives the same edges and classes, n_metal to round-off
  // (the layout's coordinates are off the binary lattice, so the moved differences round).
  const auto a = npy::ReadNpz(T7Dir() / "t7-nc-random-1.npz");
  double X = 0.0, R = 0.0;
  const BoundaryTriangles t = FromArrays(a, "nc", X, R);
  const std::size_t n = t.attribute.size();
  const Point3 offset = {64.0, -32.0, 16.0};
  BoundaryTriangles p, m;
  double X_moved = 0.0;
  for (std::size_t j = 0; j < n; j++)
  {
    const std::size_t i = n - 1 - j;
    std::array<double, 9> rotated, moved;
    for (std::size_t c = 0; c < 9; c++)
    {
      rotated[c] = t.xyz[9 * i + (c + 3 * (i % 3)) % 9];
      moved[c] = t.xyz[9 * j + c] + offset[c % 3];
      X_moved = std::max(X_moved, std::abs(moved[c]));
    }
    Add(p, rotated, t.attribute[i], t.kind[i], t.material[2 * i + 1], t.material[2 * i]);
    Add(m, moved, t.attribute[j], t.kind[j], t.material[2 * j], t.material[2 * j + 1]);
  }
  const auto e = identv2::ClassifyBoundaryTriangles(t, X, R);
  const auto ep = identv2::ClassifyBoundaryTriangles(p, X, R);
  CHECK((ep.node == e.node && ep.edge == e.edge && ep.edge_class == e.edge_class));
  CHECK((ep.edge_m == e.edge_m && ep.metal_attribute == e.metal_attribute &&
         ep.n_metal == e.n_metal));
  CHECK((ep.diel_edge == e.diel_edge && ep.diel_class == e.diel_class));
  const auto em = identv2::ClassifyBoundaryTriangles(m, X_moved, R);
  CHECK(em.edge == e.edge);
  CHECK(em.edge_class == e.edge_class);
  double n_metal_moved = 0.0;
  std::size_t n_metal_far = 0;
  for (std::size_t i = 0; i < e.n_metal.size() && em.n_metal.size() == e.n_metal.size();
       i++)
  {
    for (int c = 0; c < 3; c++)
    {
      const double moved = std::abs(em.n_metal[i][c] - e.n_metal[i][c]);
      n_metal_moved = std::max(n_metal_moved, moved);
      n_metal_far += !(moved <= 1e-12);
    }
  }
  INFO("n_metal moves by at most " << n_metal_moved);
  CHECK(n_metal_far == 0);
  REQUIRE(em.node.size() == e.node.size());
  std::size_t moved_wrong = 0;
  for (std::size_t i = 0; i < e.node.size(); i++)
  {
    moved_wrong +=
        em.node[i] != Point3{e.node[i][0] + 64.0, e.node[i][1] - 32.0, e.node[i][2] + 16.0};
  }
  CHECK(moved_wrong == 0);
}
