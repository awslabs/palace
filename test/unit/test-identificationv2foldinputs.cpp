// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2: THE FOLD DECISION'S INPUTS IN P1's EDGE STAGE (ruling
// P2-R1; design note 2.2 (a)-(b), 4.3; test plan G12): the merged boundary triangles with
// their sub-edge CSR, the dielectric flood's surface, kClassF as a contact; P1's dump reads
// none of them.

#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2fold.hpp"
#include "models/identificationv2geometry.hpp"

using namespace palace;

namespace
{

using identv2::BoundaryTriangles;
using identv2::EdgeClassification;

void Add(BoundaryTriangles &t, const std::array<double, 9> &xyz, int attribute,
         std::uint8_t kind, int material_0 = -1, int material_1 = -1)
{
  t.xyz.insert(t.xyz.end(), xyz.begin(), xyz.end());
  t.attribute.push_back(attribute);
  t.kind.push_back(kind);
  t.material.insert(t.material.end(), {material_0, material_1});
}

// P1's metal sheet of every class (test-identificationv2edges.cpp): C, P, UNDECIDED, W,
// INTERIOR, S, NONE.
BoundaryTriangles Sheet()
{
  BoundaryTriangles t;
  Add(t, {0, 0, 0, 2, 0, 0, 2, 2, 0}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 2, 2, 0, 0, 2, 0}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 2, 0, 0, 1, 0, -1}, 10, identv2::kKindTruncation);
  Add(t, {2, 0, 0, 2, 2, 0, 2, 1, -1}, 11, 0);  // a port face: no kind bit (decision 2493)
  Add(t, {0, 2, 0, 2, 2, 0, 1, 2, 1}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 0, 2, 0, -1, 1, 0}, 3, identv2::kKindMetal);
  Add(t, {0, 0, 0, 0, 2, 0, 0, 1, 1}, 3, identv2::kKindMetal);
  return t;
}

bool Holds(const std::array<std::int64_t, 3> &t, const std::array<std::int64_t, 2> &e)
{
  return std::count(t.begin(), t.end(), e[0]) == 1 &&
         std::count(t.begin(), t.end(), e[1]) == 1;
}

// The sub-edges of a class and, per sub-edge, its incident triangles' kinds.
std::vector<std::vector<std::uint8_t>> IncidentKinds(const EdgeClassification &e, int cls)
{
  std::vector<std::vector<std::uint8_t>> kinds;
  for (std::size_t i = 0; i < e.edge.size(); i++)
  {
    if (e.edge_class[i] == cls)
    {
      auto &k = kinds.emplace_back();
      for (auto j = e.edge_tri_offsets[i]; j < e.edge_tri_offsets[i + 1]; j++)
      {
        k.push_back(e.triangle_kind[e.edge_tri[j]]);
      }
    }
  }
  return kinds;
}

// Every array of P1's dump equal (design note 7 of P1: EdgeStageDump).
bool SameDump(const identv2::EdgeStageDump &a, const identv2::EdgeStageDump &b)
{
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
         a.undecided_ends == b.undecided_ends;
}

}  // namespace

TEST_CASE("IdentificationV2 fold inputs: the merged triangles with each sub-edge's CSR",
          "[identificationv2][Serial]")
{
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(Sheet(), 2.0, 1.9);
  REQUIRE(e.triangle.size() == 7);
  REQUIRE((e.triangle_kind.size() == 7 && e.triangle_attribute.size() == 7));
  REQUIRE(e.edge_tri_offsets.size() == e.edge.size() + 1);
  REQUIRE(e.edge_truncation.size() == e.edge.size());
  // Every incidence holds the sub-edge, and every triangle side is a sub-edge listing it.
  std::size_t listed = 0;
  for (std::size_t i = 0; i < e.edge.size(); i++)
  {
    for (auto j = e.edge_tri_offsets[i]; j < e.edge_tri_offsets[i + 1]; j++)
    {
      CHECK(Holds(e.triangle[e.edge_tri[j]], e.edge[i]));
      listed++;
    }
  }
  CHECK(listed == 3 * e.triangle.size());
  // The UNDECIDED edge has its two metal faces, W its three, C a non-metal truncation.
  const auto metal = std::vector<std::uint8_t>{identv2::kKindMetal, identv2::kKindMetal};
  CHECK(IncidentKinds(e, identv2::kClassUndecided) ==
        std::vector<std::vector<std::uint8_t>>{metal});
  REQUIRE(IncidentKinds(e, identv2::kClassW).size() == 1);
  CHECK(IncidentKinds(e, identv2::kClassW)[0].size() == 3);
  for (std::size_t i = 0; i < e.edge.size(); i++)
  {
    bool truncation = false;
    for (auto j = e.edge_tri_offsets[i]; j < e.edge_tri_offsets[i + 1]; j++)
    {
      const auto kind = e.triangle_kind[e.edge_tri[j]];
      truncation |= (kind & identv2::kKindTruncation) && !(kind & identv2::kKindMetal);
    }
    CHECK(bool(e.edge_truncation[i]) == truncation);
    if (e.edge_class[i] == identv2::kClassC || e.edge_class[i] == identv2::kClassUndecided)
    {
      CHECK(truncation == (e.edge_class[i] == identv2::kClassC));
    }
  }
  CHECK((e.edge_facet.empty() && e.edge_fbox.empty()));
}

TEST_CASE("IdentificationV2 fold inputs: the dielectric flood's surface and its sub-edges",
          "[identificationv2][Serial]")
{
  // P1's dielectric case (test-identificationv2edges.cpp): 9 interface faces, 1 metal, 1
  // untagged fold face kept (one untagged copy of a boundary face dropped), the exterior
  // truncation face not on the surface.
  using identv2::kKindUntagged;
  BoundaryTriangles t;
  Add(t, {0, 0, 5, 1, 0, 5, 0.5, 1, 5}, 20, 0, 1, 2);
  Add(t, {0, 0, 5, 1, 0, 5, 0.5, -1, 5}, 21, 0, 3, 1);
  Add(t, {0, 0, 5, 1, 0, 5, 0.5, 0, 6}, 22, 0, 2, 3);
  Add(t, {1, 0, 5, 0.5, 1, 5, 0, 0, 5}, 0, kKindUntagged, 1, 2);
  Add(t, {5, 0, 0, 6, 0, 0, 5.5, 1, 0}, 20, 0, 1, 2);
  Add(t, {5, 0, 0, 6, 0, 0, 5.5, 0, 1}, 20, 0, 1, 2);
  Add(t, {5, 0, 0, 6, 0, 0, 5.5, -1, 0}, 23, 0, 1, 1);
  Add(t, {10, 0, 0, 11, 0, 0, 10.5, 1, 0}, 20, 0, 1, 2);
  Add(t, {10, 0, 0, 11, 0, 0, 10.5, 0, 1}, 0, kKindUntagged, 1, 2);
  Add(t, {20, 0, 0, 21, 0, 0, 20.5, 1, 0}, 3, identv2::kKindMetal);
  Add(t, {20, 0, 0, 21, 0, 0, 20.5, 0, 1}, 20, 0, 1, 2);
  Add(t, {30, 0, 0, 31, 0, 0, 30.5, 1, 0}, 10, identv2::kKindTruncation);
  Add(t, {30, 0, 0, 31, 0, 0, 30.5, 0, 1}, 20, 0, 1, 2);
  Add(t, {30, 0, 0, 31, 0, 0, 30.5, -1, 0}, 20, 0, 1, 2);
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(t, 31.0, 1.9);
  CHECK(e.surface_triangle.size() == 11);
  CHECK(std::is_sorted(e.surface_triangle.begin(), e.surface_triangle.end()));
  REQUIRE(e.surface_edge_tri_offsets.size() == e.surface_edge.size() + 1);
  std::size_t listed = 0;
  for (std::size_t i = 0; i < e.surface_edge.size(); i++)
  {
    for (auto j = e.surface_edge_tri_offsets[i]; j < e.surface_edge_tri_offsets[i + 1]; j++)
    {
      CHECK(Holds(e.surface_triangle[e.surface_edge_tri[j]], e.surface_edge[i]));
      listed++;
    }
  }
  CHECK(listed == 3 * e.surface_triangle.size());
  // Each dielectric edge is a sub-edge of the surface; DIEL-UNDECIDED holds its two faces.
  for (std::size_t i = 0; i < e.diel_edge.size(); i++)
  {
    const auto it = std::find(e.surface_edge.begin(), e.surface_edge.end(), e.diel_edge[i]);
    REQUIRE(it != e.surface_edge.end());
    const auto k = it - e.surface_edge.begin();
    const auto n = e.surface_edge_tri_offsets[k + 1] - e.surface_edge_tri_offsets[k];
    CHECK(((e.diel_class[i] == identv2::kClassDielUndecided) ? (n == 2) : (n >= 3)));
  }
}

TEST_CASE("IdentificationV2 fold inputs: P1's dump reads none of them; F is a contact",
          "[identificationv2][Serial]")
{
  const EdgeClassification e = identv2::ClassifyBoundaryTriangles(Sheet(), 2.0, 1.9);
  const identv2::ChainSet chains = identv2::BuildChains(e, 2.0, 1.9);
  const auto dump = identv2::DumpArrays(e, chains);
  REQUIRE(chains.chains.size() > 0);
  REQUIRE(chains.end_ends > 0);
  // P1's dump and chains with P2's inputs cleared: the same arrays.
  EdgeClassification cleared = e;
  cleared.triangle.clear();
  cleared.surface_triangle.clear();
  cleared.triangle_kind.clear();
  cleared.edge_truncation.clear();
  cleared.triangle_attribute.clear();
  cleared.edge_tri_offsets.clear();
  cleared.edge_tri.clear();
  cleared.surface_edge_tri_offsets.clear();
  cleared.surface_edge_tri.clear();
  cleared.surface_edge.clear();
  CHECK(SameDump(dump,
                 identv2::DumpArrays(cleared, identv2::BuildChains(cleared, 2.0, 1.9))));
  // Every UNDECIDED edge read as a fold (kClassF): the chains end there as before.
  EdgeClassification folded = e;
  std::replace(folded.edge_class.begin(), folded.edge_class.end(),
               std::int8_t(identv2::kClassUndecided), std::int8_t(identv2::kClassF));
  const identv2::ChainSet fchains = identv2::BuildChains(folded, 2.0, 1.9);
  const auto fdump = identv2::DumpArrays(folded, fchains);
  CHECK(fchains.end_ends == chains.end_ends);
  CHECK((fdump.chain_offsets == dump.chain_offsets && fdump.kept == dump.kept &&
         fdump.chain_ends == dump.chain_ends && fdump.raw_xyz == dump.raw_xyz &&
         fdump.piece_class == dump.piece_class && fdump.kept_offsets == dump.kept_offsets));
}

TEST_CASE("IdentificationV2 fold inputs: the reading's second form starts with no tie",
          "[identificationv2][Serial]")
{
  // Fold-pin rulings FP-R6, FP-R7: an edge read without a tie at a branching point walks
  // one section and carries no tie flag; the bound's flag is down until more than 4 tied
  // branching points on one section or 16 sections in all.
  const identv2::FoldReading r;
  CHECK((!r.branch_tie && r.walks == 1 && !r.tie_bound));
  identv2::FoldDecision d;
  d.edges.resize(2);
  d.edges[1].branch_tie = true;
  d.edges[1].walks = 3;
  CHECK((!d.edges[0].branch_tie && d.edges[0].walks == 1 && d.edges[1].walks == 3));
}
