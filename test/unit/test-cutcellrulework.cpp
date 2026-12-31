// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The cut-cell rules' work, cut without changing a bit: the several-slot routine's one pass
// a ball and its sub-elements' lists of segments, the sampled points' reading of those
// lists, the segments' candidate grid read by one walk, the held rules taken, one Jacobian
// on an affine simplex and the kept vector shapes. Each case compares the product's routine
// with an independent one of the same file (the single-slot routine, a fresh build, MFEM's
// own evaluation) point for point and weight for weight.

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/cutcellrule.hpp"
#include "utils/communication.hpp"

namespace palace
{

using cutcell::CellIndicator;
using cutcell::Segment;

namespace
{

// The unit square or cube in 2 or 3 cells a side, simplices; nodes 2: curved by a smooth
// bulge of the second-order nodes.
mfem::Mesh CoarseMesh(int dim, int nodes)
{
  mfem::Mesh mesh =
      (dim == 2)
          ? mfem::Mesh::MakeCartesian2D(3, 3, mfem::Element::TRIANGLE, true, 1.0, 1.0)
          : mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  if (nodes == 2)
  {
    mesh.SetCurvature(2, false, dim, mfem::Ordering::byNODES);
    mfem::GridFunction &x = *mesh.GetNodes();
    const int n = x.Size() / dim;
    for (int i = 0; i < n; i++)
    {
      // byNODES ordering: coordinate d of node i at i + d n.
      const double u = x(i), v = x(i + n);
      x(i) += 0.03 * std::sin(M_PI * u) * std::sin(M_PI * v);
      x(i + n) += 0.02 * std::sin(2.0 * M_PI * u) * std::sin(M_PI * v);
    }
  }
  return mesh;
}

// A dense edge and a sparse one: two parallel polylines of 400 short segments through the
// domain's middle (the first's slots 0-3 in blocks of 25: exact ties at the blocks' joints;
// the second's 4 and 5 alternating) and one of 16 segments near the far side (slots 2 and
// 4 alternating); 2D in the plane z = 0.
std::vector<Segment> DenseEdge(int dim)
{
  std::vector<Segment> segments;
  for (int line = 0; line < 3; line++)
  {
    const int n = (line < 2) ? 400 : 16;
    const double h = 0.8 / n;
    for (int k = 0; k < n; k++)
    {
      Segment s;
      s.slot = (line == 0) ? (k / 25) % 4 : (line == 1) ? 4 + (k % 2) : 2 + 2 * (k % 2);
      s.first = {0.1 + k * h, (line == 2) ? 0.85 : 0.47 + 0.06 * line,
                 (dim == 3) ? 0.5 : 0.0};
      s.direction = {h, (line == 1) ? 0.0005 : 0.0, 0.0};
      segments.push_back(s);
    }
  }
  return segments;
}

// The number of points or weights that differ between two rules (bit for bit), or the
// rules' point counts when those differ.
std::size_t RuleDifference(const mfem::IntegrationRule &a, const mfem::IntegrationRule &b)
{
  if (a.GetNPoints() != b.GetNPoints() || a.GetOrder() != b.GetOrder())
  {
    return 1 + static_cast<std::size_t>(std::abs(a.GetNPoints() - b.GetNPoints()));
  }
  std::size_t different = 0;
  for (int p = 0; p < a.GetNPoints(); p++)
  {
    const auto &u = a.IntPoint(p), &v = b.IntPoint(p);
    const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
    different += (bits(u.x) == bits(v.x) && bits(u.y) == bits(v.y) &&
                  bits(u.z) == bits(v.z) && bits(u.weight) == bits(v.weight))
                     ? 0
                     : 1;
  }
  return different;
}

}  // namespace

// BuildSlotRules against BuildElementRules slot by slot where the sub-elements' lists cut
// the element's near segments (coarse elements along a dense edge: hundreds of near
// segments, a radius well below the element) and the sampled points read lists both
// shorter and longer than CellIndicator::kTreeFrom: the same return and the same points and
// weights bit for bit at both levels, on plain and curved simplices in 2D and 3D, for
// slots met at joints (exact ties), a slot met nowhere, and the work counted.
TEST_CASE(
    "CutCellRule work the slots at once along a dense edge equal the slots one at a time",
    "[CutCell][Serial]")
{
  const double R = 0.05, tol = 1e-12;
  const std::vector<int> slots = {0, 1, 2, 3, 4, 5, 9};
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      mfem::Mesh mesh = CoarseMesh(dim, nodes);
      const auto segments = DenseEdge(dim);
      const CellIndicator cell(segments, R, tol, slots[0], dim);
      mfem::IsoparametricTransformation T;
      std::vector<cutcell::ElementRules> together;
      cutcell::PartitionWork work;
      std::size_t points = 0, met = 0, different = 0;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
        mesh.GetElementTransformation(e, &T);
        const int order = cutcell::FieldRuleOrder(2, T);
        const auto built = cutcell::BuildSlotRules(T, cell, slots, order, together, work);
        REQUIRE(built.size() == slots.size());
        for (std::size_t i = 0; i < slots.size(); i++)
        {
          mesh.GetElementTransformation(e, &T);
          cutcell::ElementRules alone;
          const bool one = cutcell::BuildElementRules(
              T, CellIndicator(segments, R, tol, slots[i], dim), order, alone);
          different += (built[i] != one) ? 1 : 0;
          met += one ? 1 : 0;
          for (int l = 0; l < 2; l++)
          {
            different += RuleDifference(together[i].level[l], alone.level[l]);
            points += static_cast<std::size_t>(alone.level[l].GetNPoints());
          }
        }
      }
      INFO("dim " << dim << " nodes " << nodes << " points " << points);
      CHECK(different == 0);
      CHECK(met >= 6);
      CHECK(points > 0);
      CHECK(work.balls > 0);
      CHECK(work.points > 0);
    }
  }
}

// The sampled points' long lists: a denser edge (1,600 pieces a line) puts far more than
// CellIndicator::kTreeFrom segments within reach of every sampled sub-element, so those
// points are read by the indicator's own search, and the sparse line's sub-elements keep
// short lists that are scanned: BuildSlotRules against BuildElementRules slot by slot, bit
// for bit, on plain and curved tetrahedra.
TEST_CASE("CutCellRule work the sampled points' long lists by the tree equal the slots one "
          "at a time",
          "[CutCell][Serial]")
{
  const double R = 0.05, tol = 1e-12;
  const std::vector<int> slots = {0, 1, 2, 3, 4, 5};
  for (const int nodes : {0, 2})
  {
    mfem::Mesh mesh = CoarseMesh(3, nodes);
    std::vector<Segment> segments;
    for (const Segment &s : DenseEdge(3))
    {
      if (s.first[1] > 0.8)
      {
        segments.push_back(s);  // the sparse line as it is
        continue;
      }
      for (int k = 0; k < 4; k++)  // each dense piece in four
      {
        Segment quarter = s;
        for (int d = 0; d < 3; d++)
        {
          quarter.first[d] = s.first[d] + 0.25 * k * s.direction[d];
          quarter.direction[d] = 0.25 * s.direction[d];
        }
        segments.push_back(quarter);
      }
    }
    const CellIndicator cell(segments, R, tol, slots[0], 3);
    mfem::IsoparametricTransformation T;
    std::vector<cutcell::ElementRules> together;
    cutcell::PartitionWork work;
    std::size_t points = 0, different = 0;
    for (int e = 0; e < mesh.GetNE(); e++)
    {
      mesh.GetElementTransformation(e, &T);
      const int order = cutcell::FieldRuleOrder(2, T);
      const auto built = cutcell::BuildSlotRules(T, cell, slots, order, together, work);
      for (std::size_t i = 0; i < slots.size(); i++)
      {
        mesh.GetElementTransformation(e, &T);
        cutcell::ElementRules alone;
        const bool one = cutcell::BuildElementRules(
            T, CellIndicator(segments, R, tol, slots[i], 3), order, alone);
        different += (built[i] != one) ? 1 : 0;
        for (int l = 0; l < 2; l++)
        {
          different += RuleDifference(together[i].level[l], alone.level[l]);
          points += static_cast<std::size_t>(alone.level[l].GetNPoints());
        }
      }
    }
    INFO("nodes " << nodes << " points " << points << " sampled " << work.points);
    CHECK(different == 0);
    CHECK(points > 0);
    CHECK(work.points > 0);
  }
}

// Scattered pieces of many slots (a fixed pseudo-random draw): a slot's nearest piece often
// lies just beyond a sub-element's reach, where a list one radius too short would drop it
// from a child's ball that still needs it; BuildSlotRules against BuildElementRules slot by
// slot, bit for bit, on plain and curved simplices in 2D and 3D.
TEST_CASE("CutCellRule work scattered pieces of many slots equal the slots one at a time",
          "[CutCell][Serial]")
{
  const double R = 0.07, tol = 1e-12;
  const std::vector<int> slots = {0, 1, 2, 3, 4, 5};
  for (const int dim : {2, 3})
  {
    std::vector<Segment> segments;
    std::uint32_t seed = 12345u;
    const auto draw = [&seed]()
    {
      seed = seed * 1664525u + 1013904223u;
      return static_cast<double>(seed >> 8) / static_cast<double>(1u << 24);
    };
    for (int k = 0; k < 300; k++)
    {
      Segment s;
      s.slot = k % 6;
      for (int d = 0; d < 3; d++)
      {
        s.first[d] = (d < dim) ? 0.05 + 0.9 * draw() : 0.0;
        s.direction[d] = (d < dim) ? 0.1 * (draw() - 0.5) : 0.0;
      }
      segments.push_back(s);
    }
    for (const int nodes : {0, 2})
    {
      mfem::Mesh mesh = CoarseMesh(dim, nodes);
      const CellIndicator cell(segments, R, tol, slots[0], dim);
      mfem::IsoparametricTransformation T;
      std::vector<cutcell::ElementRules> together;
      cutcell::PartitionWork work;
      std::size_t points = 0, different = 0;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
        mesh.GetElementTransformation(e, &T);
        const int order = cutcell::FieldRuleOrder(2, T);
        const auto built = cutcell::BuildSlotRules(T, cell, slots, order, together, work);
        for (std::size_t i = 0; i < slots.size(); i++)
        {
          mesh.GetElementTransformation(e, &T);
          cutcell::ElementRules alone;
          const bool one = cutcell::BuildElementRules(
              T, CellIndicator(segments, R, tol, slots[i], dim), order, alone);
          different += (built[i] != one) ? 1 : 0;
          for (int l = 0; l < 2; l++)
          {
            different += RuleDifference(together[i].level[l], alone.level[l]);
            points += static_cast<std::size_t>(alone.level[l].GetNPoints());
          }
        }
      }
      INFO("dim " << dim << " nodes " << nodes << " points " << points);
      CHECK(different == 0);
      CHECK(points > 0);
    }
  }
}

// The partition's rules (the segments' candidate grid read by one walk of its sorted
// registrations) against BuildElementRules slot by slot with every segment: on each
// process's elements of a plain and a curved mesh in 2D and 3D, every element with a slot
// that meets it is there with that slot's rules bit for bit, and no other. The segments
// cross the grid's cells in every coordinate, at negative coordinates too, and leave empty
// cells between them (a walk one cell short or a jump too far loses a segment's cell).
TEST_CASE(
    "CutCellRule work the partition's rules by the grid's walk equal the slots one at "
    "a time",
    "[CutCell][Serial][Parallel]")
{
  const double R = 0.06, tol = 1e-12;
  const std::vector<int> slots = {0, 2, 4, 5, 7};
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      mfem::Mesh serial = CoarseMesh(dim, nodes);
      serial.UniformRefinement();
      mfem::ParMesh mesh(Mpi::World(), serial);
      mfem::H1_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      std::vector<Segment> segments = DenseEdge(dim);
      // A diagonal from outside the domain (negative coordinates) across it, a short piece
      // far from the others, and a point site.
      segments.push_back(
          {7, {-0.3, -0.2, (dim == 3) ? -0.25 : 0.0}, {1.1, 0.9, (dim == 3) ? 1.0 : 0.0}});
      segments.push_back({0, {0.9, 0.1, (dim == 3) ? 0.9 : 0.0}, {0.02, 0.01, 0.0}});
      segments.push_back({2, {0.2, 0.2, (dim == 3) ? 0.15 : 0.0}, {0.0, 0.0, 0.0}});
      // Point sites scattered over the domain (a fixed pseudo-random draw): each is
      // registered in one cell of the grid alone, so a cell the walk skips loses one.
      std::uint32_t seed = 271828u;
      const auto draw = [&seed]()
      {
        seed = seed * 1664525u + 1013904223u;
        return static_cast<double>(seed >> 8) / static_cast<double>(1u << 24);
      };
      for (int k = 0; k < 150; k++)
      {
        const double x = draw(), y = draw(), z = (dim == 3) ? draw() : 0.0;
        segments.push_back({slots[k % slots.size()], {x, y, z}, {0.0, 0.0, 0.0}});
      }
      const auto rules = cutcell::BuildPartitionCellRules(fespace, segments, R, tol, slots);
      mfem::IsoparametricTransformation T;
      std::size_t stored = 0, different = 0, met = 0;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
        const cutcell::PartitionCellRules::Element *at = nullptr;
        for (const auto &element : rules.elements)
        {
          at = (element.element == e) ? &element : at;
        }
        std::size_t k = 0;
        for (std::size_t i = 0; i < slots.size(); i++)
        {
          mesh.GetElementTransformation(e, &T);
          const int order = cutcell::FieldRuleOrder(fespace.GetFE(e)->GetOrder(), T);
          cutcell::ElementRules alone;
          if (!cutcell::BuildElementRules(T, CellIndicator(segments, R, tol, slots[i], dim),
                                          order, alone))
          {
            continue;
          }
          met++;
          if (at == nullptr || k >= at->slots.size() || at->slots[k].first != i)
          {
            different++;
            continue;
          }
          for (int l = 0; l < 2; l++)
          {
            different += RuleDifference(at->slots[k].second.level[l], alone.level[l]);
          }
          k++;
        }
        stored += (at != nullptr) ? at->slots.size() : 0;
        different += (at != nullptr && k != at->slots.size()) ? 1 : 0;
      }
      INFO("dim " << dim << " nodes " << nodes << " met " << met);
      CHECK(different == 0);
      CHECK(stored == met);
      std::int64_t all = static_cast<std::int64_t>(met);
      Mpi::GlobalSum(1, &all, Mpi::World());
      CHECK(all > 0);
    }
  }
}

// A rebuild from held rules against a fresh build: some elements keep their held rules
// (taken, not copied) and those near a moved piece are built again; every element, slot
// index, point, weight, rule order and weights array is the fresh build's bit for bit, and
// the held rules are left empty.
TEST_CASE("CutCellRule work a rebuild taking the held rules equals a fresh build",
          "[CutCell][Serial][Parallel]")
{
  const double R = 0.06, tol = 1e-12;
  const std::vector<int> slots = {0, 2, 4, 5};
  for (const int dim : {2, 3})
  {
    mfem::Mesh serial = CoarseMesh(dim, 0);
    serial.UniformRefinement();
    mfem::ParMesh mesh(Mpi::World(), serial);
    mfem::ND_FECollection fec(1, dim);
    mfem::ParFiniteElementSpace fespace(&mesh, &fec);
    const std::vector<Segment> held_segments = DenseEdge(dim);
    std::vector<Segment> segments = held_segments;
    segments.back().first[0] -= 0.05;  // the sparse line's last piece moved
    auto held = cutcell::BuildPartitionCellRules(fespace, held_segments, R, tol, slots);
    const auto fresh = cutcell::BuildPartitionCellRules(fespace, segments, R, tol, slots);
    const auto out = cutcell::RebuildPartitionCellRules(
        fespace, segments, R, tol, slots, std::move(held), held_segments, slots);
    CHECK(held.elements.empty());
    REQUIRE(out.elements.size() == fresh.elements.size());
    std::size_t different = 0;
    for (std::size_t n = 0; n < out.elements.size(); n++)
    {
      const auto &a = out.elements[n], &b = fresh.elements[n];
      different += (a.element == b.element && a.order == b.order && a.near == b.near &&
                    a.slots.size() == b.slots.size())
                       ? 0
                       : 1;
      for (std::size_t k = 0; k < std::min(a.slots.size(), b.slots.size()); k++)
      {
        different += (a.slots[k].first == b.slots[k].first) ? 0 : 1;
        for (int l = 0; l < 2; l++)
        {
          const auto &u = a.slots[k].second.level[l], &v = b.slots[k].second.level[l];
          different += RuleDifference(u, v);
          const mfem::Array<double> &w = u.GetWeights(), &x = v.GetWeights();
          for (int p = 0; p < w.Size() && w.Size() == x.Size(); p++)
          {
            different +=
                (std::bit_cast<std::uint64_t>(w[p]) == std::bit_cast<std::uint64_t>(x[p]))
                    ? 0
                    : 1;
          }
        }
      }
    }
    INFO("dim " << dim << " kept " << out.work.kept << " of " << out.elements.size());
    CHECK(different == 0);
    std::int64_t counts[2] = {
        out.work.kept, static_cast<std::int64_t>(out.elements.size()) - out.work.kept};
    Mpi::GlobalSum(2, counts, Mpi::World());
    CHECK(counts[0] > 0);  // held rules taken
    CHECK(counts[1] > 0);  // and rules built again
  }
}

// A table of vector shapes (the Maxwell cells' integrand's kept reference shapes) against
// MFEM's CalcVShape: the bits of the evaluation for every point of two Nedelec orders,
// kept below the byte law and evaluated past it (counted), the same on a second reading.
TEST_CASE("CutCellRule work the kept vector shapes are MFEM's evaluations to the bit",
          "[CutCell][Serial]")
{
  const mfem::ND_TetrahedronElement nd1(1), nd2(2);
  const mfem::IntegrationRule &ir = mfem::IntRules.Get(mfem::Geometry::TETRAHEDRON, 8);
  // Room for 40 points of the second order's shapes and their entries.
  auto shapes = cutcell::ReferenceValueTable::VectorShapes(40 * (20 * 3 * 8 + 400));
  std::size_t different = 0, read = 0;
  for (int pass = 0; pass < 2; pass++)
  {
    for (const mfem::FiniteElement *fe : {static_cast<const mfem::FiniteElement *>(&nd2),
                                          static_cast<const mfem::FiniteElement *>(&nd1)})
    {
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
        mfem::DenseMatrix fresh(fe->GetDof(), fe->GetDim());
        fe->CalcVShape(ir.IntPoint(i), fresh);
        const mfem::DenseMatrix &kept = shapes.VectorShape(*fe, ir.IntPoint(i));
        read++;
        different +=
            (kept.Height() == fresh.Height() && kept.Width() == fresh.Width()) ? 0 : 1;
        for (int k = 0; k < fresh.Height() * fresh.Width() && different == 0; k++)
        {
          different += (std::bit_cast<std::uint64_t>(kept.Data()[k]) ==
                        std::bit_cast<std::uint64_t>(fresh.Data()[k]))
                           ? 0
                           : 1;
        }
      }
    }
  }
  INFO("points " << ir.GetNPoints() << " kept " << shapes.Kept() << " past "
                 << shapes.PastCap());
  CHECK(different == 0);
  CHECK(shapes.Kept() > 0);
  CHECK(shapes.Kept() < static_cast<std::size_t>(2 * ir.GetNPoints()));
  CHECK(shapes.Kept() + shapes.PastCap() > 0);
  CHECK(shapes.PastCap() > 0);
  CHECK(read == 4 * static_cast<std::size_t>(ir.GetNPoints()));
  // A table of vector shapes holds no basis gradients: a request for them is refused.
  CHECK_THROWS_AS(shapes.Get(nd1, ir.IntPoint(0)), mfem::ErrorException);
}

// One Jacobian at every point: true on first-order simplices without nodes and with
// first-order H1 and L2 nodes, false on second-order (curved) ones; where true, the
// Jacobian, its inverse and the weight at every point of a rule hold the first point's
// numbers (equal, and bit for bit where not zero).
TEST_CASE("CutCellRule work one Jacobian at every point of an affine simplex",
          "[CutCell][Serial]")
{
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 1, -1, 2})  // -1: first-order L2 (discontinuous) nodes
    {
      mfem::Mesh mesh = CoarseMesh(dim, (nodes == 2) ? 2 : 0);
      if (nodes == 1 || nodes == -1)
      {
        mesh.SetCurvature(1, nodes == -1, dim, mfem::Ordering::byNODES);
      }
      const mfem::IntegrationRule &ir = mfem::IntRules.Get(mesh.GetElementGeometry(0), 8);
      mfem::IsoparametricTransformation T;
      std::size_t affine = 0, different = 0;
      const auto same = [](double a, double b)
      {
        return a == b && (a == 0.0 || std::bit_cast<std::uint64_t>(a) ==
                                          std::bit_cast<std::uint64_t>(b));
      };
      for (int e = 0; e < mesh.GetNE(); e++)
      {
        mesh.GetElementTransformation(e, &T);
        if (!cutcell::HasPointIndependentJacobian(T))
        {
          continue;
        }
        affine++;
        T.SetIntPoint(&ir.IntPoint(0));
        const mfem::DenseMatrix J = T.Jacobian(), inverse = T.InverseJacobian();
        const double weight = T.Weight();
        for (int i = 1; i < ir.GetNPoints(); i++)
        {
          T.SetIntPoint(&ir.IntPoint(i));
          different += same(T.Weight(), weight) ? 0 : 1;
          for (int k = 0; k < dim * dim; k++)
          {
            different += same(T.Jacobian().Data()[k], J.Data()[k]) ? 0 : 1;
            different += same(T.InverseJacobian().Data()[k], inverse.Data()[k]) ? 0 : 1;
          }
        }
      }
      INFO("dim " << dim << " nodes " << nodes);
      CHECK(affine == ((nodes == 2) ? 0 : static_cast<std::size_t>(mesh.GetNE())));
      CHECK(different == 0);
    }
  }
}

// The stored rules' lists hold no spare room: an element owns many slots of a dense edge
// and builds rules for few of them; its list is reserved to its built rules (a fresh build)
// or to its held ones (a rebuild), never to the slots it owns.
TEST_CASE("CutCellRule work an element's list of rules holds exactly its rules",
          "[CutCell][Serial][Parallel]")
{
  const double R = 0.06, tol = 1e-12;
  std::vector<int> slots(6);
  std::iota(slots.begin(), slots.end(), 0);
  mfem::Mesh serial = CoarseMesh(3, 0);
  serial.UniformRefinement();
  mfem::ParMesh mesh(Mpi::World(), serial);
  mfem::ND_FECollection fec(1, 3);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  const auto segments = DenseEdge(3);
  auto held = cutcell::BuildPartitionCellRules(fespace, segments, R, tol, slots);
  std::size_t spare = 0, owning_more = 0;
  for (const auto &element : held.elements)
  {
    spare += element.slots.capacity() - element.slots.size();
  }
  const auto out = cutcell::RebuildPartitionCellRules(fespace, segments, R, tol, slots,
                                                      std::move(held), segments, slots);
  for (const auto &element : out.elements)
  {
    spare += element.slots.capacity() - element.slots.size();
    owning_more += (element.slots.size() < slots.size()) ? 1 : 0;
  }
  CHECK(spare == 0);
  std::int64_t counts[2] = {static_cast<std::int64_t>(owning_more), out.work.kept};
  Mpi::GlobalSum(2, counts, Mpi::World());
  CHECK(counts[0] > 0);  // elements with fewer rules than slots wanted
  CHECK(counts[1] > 0);  // and held rules taken
}

// A list cut to a process's reach: of DenseEdge's segments and two far ones (beyond every
// element; they set the whole list's scale), those meeting RulesReachOf at the list's scale
// in every coordinate, in their order, built at the whole list's SegmentsScale, give the
// whole list's rules on every process: every element, rule order, slot, point and weight,
// and the near segments by value. An empty box (no element) meets nothing.
TEST_CASE("CutCellRule work a list cut to the reach of a process's rules builds the whole "
          "list's rules to the bit",
          "[CutCell][Serial][Parallel]")
{
  const double R = 0.06, tol = 1e-12;
  const std::vector<int> slots = {0, 2, 4, 5};
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  for (const int dim : {2, 3})
  {
    mfem::Mesh serial = CoarseMesh(dim, 0);
    serial.UniformRefinement();
    mfem::ParMesh mesh(Mpi::World(), serial);
    mfem::ND_FECollection fec(1, dim);
    mfem::ParFiniteElementSpace fespace(&mesh, &fec);
    std::vector<Segment> whole = DenseEdge(dim);
    whole.insert(whole.begin(), Segment{4, {-30.0, 0.25, 0.0}, {0.0, 0.5, 0.0}});
    whole.push_back(Segment{2, {40.0, 0.5, 0.0}, {0.5, 0.0, 0.0}});
    double scale = 1.0;
    for (const Segment &s : whole)
    {
      for (int d = 0; d < dim; d++)
      {
        scale =
            std::max({scale, std::abs(s.first[d]), std::abs(s.first[d] + s.direction[d])});
      }
    }
    const cutcell::RulesReach reach = cutcell::RulesReachOf(mesh, R, tol, scale);
    std::vector<Segment> cut;
    for (const Segment &s : whole)
    {
      bool meets = true;
      for (int d = 0; d < dim; d++)
      {
        meets = meets && reach.Meets(d, s.first[d], s.first[d] + s.direction[d]);
      }
      if (meets)
      {
        cut.push_back(s);
      }
    }
    CHECK(cut.size() + 2 <= whole.size());
    const auto a = cutcell::BuildPartitionCellRules(fespace, whole, R, tol, slots);
    const auto b = cutcell::BuildPartitionCellRules(fespace, cut, R, tol, slots, false,
                                                    cutcell::SegmentsScale(whole));
    // Each process's verdict over every process before the collective below: a fault on
    // one fails every process here instead of leaving the others waiting.
    bool same_count = a.elements.size() == b.elements.size();
    Mpi::GlobalAnd(1, &same_count, Mpi::World());
    REQUIRE(same_count);
    double built = static_cast<double>(a.elements.size());
    Mpi::GlobalSum(1, &built, Mpi::World());
    CHECK(built > 0.0);  // some process's elements own a slot (a process may own none)
    std::size_t different = 0;
    for (std::size_t n = 0; n < a.elements.size(); n++)
    {
      const auto &x = a.elements[n], &y = b.elements[n];
      different += (x.element == y.element && x.order == y.order &&
                    x.near.size() == y.near.size() && x.slots.size() == y.slots.size())
                       ? 0
                       : 1;
      for (std::size_t j = 0; j < std::min(x.near.size(), y.near.size()); j++)
      {
        const Segment &s = whole[x.near[j]], &t = cut[y.near[j]];
        for (int d = 0; d < 3; d++)
        {
          different += (s.slot == t.slot && bits(s.first[d]) == bits(t.first[d]) &&
                        bits(s.direction[d]) == bits(t.direction[d]))
                           ? 0
                           : 1;
        }
      }
      for (std::size_t k = 0; k < std::min(x.slots.size(), y.slots.size()); k++)
      {
        different += (x.slots[k].first == y.slots[k].first) ? 0 : 1;
        for (int l = 0; l < 2; l++)
        {
          different +=
              RuleDifference(x.slots[k].second.level[l], y.slots[k].second.level[l]);
        }
      }
    }
    CHECK(different == 0);
  }
  cutcell::RulesReach none;
  none.dim = 3, none.reach = 1e300;
  none.lo.fill(std::numeric_limits<double>::infinity()), none.hi.fill(-none.lo[0]);
  CHECK((!none.Meets(0, -1e308, 1e308) && !none.Meets(2, 0.0, 0.0)));
}

namespace
{

// The potential's cells' integrand before its kept form (GridFunction::GetGradient at every
// point, then eps grad . grad): the body the kept form is compared with, bit for bit.
cutcell::CellIntegrand GetGradientDensity(const mfem::ParGridFunction &phi)
{
  const int dim = phi.ParFESpace()->GetParMesh()->SpaceDimension();
  return [&phi, grad = mfem::Vector(dim), flux = mfem::Vector(dim)](
             mfem::ElementTransformation &T, const mfem::DenseMatrix &eps) mutable
  {
    phi.GetGradient(T, grad);
    eps.Mult(grad, flux);
    return grad * flux;
  };
}

// An anisotropic permittivity by attribute (symmetric, positive definite).
void WorkPermittivity(int attribute, mfem::DenseMatrix &eps)
{
  const int n = eps.Height();
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < n; j++)
    {
      eps(i, j) = (i == j) ? 1.5 + 0.25 * i + 0.5 * (attribute % 2) : 0.125 * (i + j + 1);
    }
  }
}

// A smooth potential of degree above every order of the cases (no zero gradient on a
// whole element), source k of four.
void ProjectWorkPotential(mfem::ParGridFunction &phi, int k)
{
  const int dim = phi.ParFESpace()->GetParMesh()->SpaceDimension();
  mfem::FunctionCoefficient f(
      [dim, k](const mfem::Vector &x)
      {
        const double z = (dim == 3) ? x(2) : 0.3;
        return std::sin(1.7 * x(0) + 0.4 * k) * (1.0 + x(1) * x(1)) + z * z * z * x(0) +
               0.25 * k * x(1);
      });
  phi.ProjectCoefficient(f);
}

bool SameDouble(double a, double b)
{
  return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// The bit case's meshes, CoarseMesh refined once: 0 no nodes; 2 curved of order 2; 1 and 3
// the order-1 nodes Palace's meshes carry, of H1 (EnsureNodes) and of L2 (SetCurvature(1,
// true)); 4 a nonconforming round on every other element, then H1 order-1 nodes (an
// adaptive round's mesh).
mfem::Mesh WorkMesh(int dim, int nodes)
{
  mfem::Mesh mesh = CoarseMesh(dim, (nodes == 2) ? 2 : 0);
  mesh.UniformRefinement();
  if (nodes == 4)
  {
    mesh.EnsureNCMesh(true);
    mfem::Array<int> marked;
    for (int e = 0; e < mesh.GetNE(); e += 2)
    {
      marked.Append(e);
    }
    mesh.GeneralRefinement(marked, 1);
  }
  if (nodes == 1 || nodes == 4)
  {
    mesh.EnsureNodes();
  }
  if (nodes == 3)
  {
    mesh.SetCurvature(1, true);
  }
  return mesh;
}

}  // namespace

// A table of gradients (the potential's cells' integrand's kept reference gradients)
// against MFEM's CalcDShape: the bits of the evaluation for every point of two H1 orders on
// the tetrahedron and one on the triangle, kept below the byte law and evaluated past it
// (counted), the same on a second reading; the other kinds of table refuse it, and it
// refuses theirs.
TEST_CASE("CutCellRule work the kept gradients are MFEM's evaluations to the bit",
          "[CutCell][Serial]")
{
  const mfem::H1_TetrahedronElement h2(2), h3(3);
  const mfem::H1_TriangleElement t2(2);
  const mfem::IntegrationRule &ir = mfem::IntRules.Get(mfem::Geometry::TETRAHEDRON, 8);
  const mfem::IntegrationRule &it = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, 8);
  // Room for 40 points of the third order's gradients and their entries.
  auto gradients = cutcell::ReferenceValueTable::Gradients(40 * (20 * 3 * 8 + 400));
  std::size_t different = 0, read = 0;
  for (int pass = 0; pass < 2; pass++)
  {
    for (const mfem::FiniteElement *fe : {static_cast<const mfem::FiniteElement *>(&h3),
                                          static_cast<const mfem::FiniteElement *>(&t2),
                                          static_cast<const mfem::FiniteElement *>(&h2)})
    {
      const mfem::IntegrationRule &rule = (fe == &t2) ? it : ir;
      for (int i = 0; i < rule.GetNPoints(); i++)
      {
        mfem::DenseMatrix fresh(fe->GetDof(), fe->GetDim());
        fe->CalcDShape(rule.IntPoint(i), fresh);
        const mfem::DenseMatrix &kept = gradients.Gradient(*fe, rule.IntPoint(i));
        read++;
        different +=
            (kept.Height() == fresh.Height() && kept.Width() == fresh.Width()) ? 0 : 1;
        for (int k = 0; k < fresh.Height() * fresh.Width() && different == 0; k++)
        {
          different += SameDouble(kept.Data()[k], fresh.Data()[k]) ? 0 : 1;
        }
      }
    }
  }
  const auto points = static_cast<std::size_t>(2 * ir.GetNPoints() + it.GetNPoints());
  INFO("points " << points << " kept " << gradients.Kept() << " past "
                 << gradients.PastCap());
  CHECK(different == 0);
  CHECK(read == 2 * points);
  CHECK(gradients.Kept() > 0);
  CHECK(gradients.Kept() < points);
  CHECK(gradients.PastCap() > 0);
  CHECK(gradients.Kept() + gradients.PastCap() / 2 == points);
  CHECK_THROWS_AS(gradients.Get(h2, ir.IntPoint(0)), mfem::ErrorException);
  CHECK_THROWS_AS(gradients.VectorShape(h2, ir.IntPoint(0)), mfem::ErrorException);
  cutcell::ReferenceValueTable values(false);
  auto shapes = cutcell::ReferenceValueTable::VectorShapes(1 << 20);
  CHECK_THROWS_AS(values.Gradient(h2, ir.IntPoint(0)), mfem::ErrorException);
  CHECK_THROWS_AS(shapes.Gradient(h2, ir.IntPoint(0)), mfem::ErrorException);
}

// The byte law of a table of gradients and of one of vector shapes AT ITS BOUND, on the
// entries of one element: an entry's bytes (the smallest table that keeps one point) are
// at least its doubles and within 512 B more (the key, the two values' headers, the map's
// link and hash and a bucket: about 140 B on a 64-bit build); a table of exactly k entries
// keeps k distinct points and evaluates the next past the cap (on every reading), a table
// a byte smaller keeps k - 1; the process's count of the points past the cap of its tables
// of gradients.
TEST_CASE("CutCellRule work a table's byte law holds at its bound", "[CutCell][Serial]")
{
  using Table = cutcell::ReferenceValueTable;
  const mfem::H1_TetrahedronElement h2(2);
  const mfem::ND_TetrahedronElement nd2(2);
  const mfem::IntegrationRule &ir = mfem::IntRules.Get(mfem::Geometry::TETRAHEDRON, 8);
  constexpr std::size_t k = 5;
  REQUIRE(static_cast<std::size_t>(ir.GetNPoints()) > k);
  for (const bool vector : {false, true})
  {
    INFO((vector ? "vector shapes" : "gradients"));
    const mfem::FiniteElement &fe =
        vector ? static_cast<const mfem::FiniteElement &>(nd2) : h2;
    const auto make = [vector](std::size_t bytes)
    { return vector ? Table::VectorShapes(bytes) : Table::Gradients(bytes); };
    const auto ask = [&](Table &table, std::size_t i)
    {
      const auto &ip = ir.IntPoint(static_cast<int>(i));
      const mfem::DenseMatrix &m =
          vector ? table.VectorShape(fe, ip) : table.Gradient(fe, ip);
      CHECK(m.Height() == fe.GetDof());
    };
    std::size_t none = 0, one = std::size_t{1} << 20;  // tables keeping no point, one
    while (one - none > 1)
    {
      const std::size_t bytes = none + (one - none) / 2;
      auto table = make(bytes);
      ask(table, 0);
      (table.Kept() == 1 ? one : none) = bytes;
    }
    const std::size_t entry = one;
    const std::size_t doubles =
        sizeof(double) * static_cast<std::size_t>(fe.GetDof() * fe.GetDim());
    INFO("entry " << entry << " B, doubles " << doubles << " B");
    CHECK(entry > doubles);
    CHECK(entry <= doubles + 512);
    auto exact = make(k * entry);
    for (int pass = 0; pass < 2; pass++)
    {
      for (std::size_t i = 0; i <= k; i++)
      {
        ask(exact, i);
      }
    }
    CHECK(exact.Kept() == k);
    CHECK(exact.PastCap() == 2);
    auto smaller = make(k * entry - 1);
    for (std::size_t i = 0; i <= k; i++)
    {
      ask(smaller, i);
    }
    CHECK(smaller.Kept() == k - 1);
    CHECK(smaller.PastCap() == 2);
  }
  // The process's count of the points tables of gradients evaluated past their cap (the
  // electrostatic energies' stage line): every such point, and none of a table of shapes.
  const std::size_t before = Table::GradientsPastCapOfProcess();
  auto none = Table::Gradients(0);
  auto shapes = Table::VectorShapes(0);
  for (int i = 0; i < 3; i++)
  {
    none.Gradient(h2, ir.IntPoint(i));
    shapes.VectorShape(nd2, ir.IntPoint(i));
  }
  none.Gradient(h2, ir.IntPoint(0));
  CHECK(none.PastCap() == 4);
  CHECK(shapes.PastCap() == 3);
  CHECK(Table::GradientsPastCapOfProcess() - before == 4);
}

// The potential's kept integrand (PotentialDensity) against GetGradient's (the old body)
// BIT FOR BIT: at every point of a rule of order 2p + 1 on every element visited in order
// and again out of order (e, e', e), on boundary elements and on face-neighbour elements
// (GetGradient's own; each followed by an own element), on simplices in 2D and 3D with no
// nodes, H1 and L2 order-1 nodes, curved nodes of order 2 and after a nonconforming round,
// at orders 1 to 4, and on hexahedra (the old call); a table of 2 KiB shared by three
// potentials of two orders on one mesh (points past the cap) whose integrands meet every
// point in turn; the energies of PartitionCellEnergies at both levels of every slot; a
// null table refused. At every rank count (face neighbours on more than one).
TEST_CASE("CutCellRule work the potential's kept integrand is GetGradient's to the bit",
          "[CutCell][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  std::size_t different = 0, evaluated = 0, face_neighbours = 0;
  // Each pair (kept, old) at every point in turn, the pairs in their order: integrands of
  // several potentials meet each element one after the other.
  using Pairs = std::vector<std::pair<cutcell::CellIntegrand *, cutcell::CellIntegrand *>>;
  const auto compare =
      [&](mfem::ParMesh &mesh, const Pairs &pairs, int order, bool boundary)
  {
    const int dim = mesh.SpaceDimension(), ne = mesh.GetNE();
    mfem::DenseMatrix eps(dim);
    mfem::IsoparametricTransformation T;
    const auto each_pair = [&](mfem::ElementTransformation &E)
    {
      for (const auto &[kept, old] : pairs)
      {
        different += SameDouble((*kept)(E, eps), (*old)(E, eps)) ? 0 : 1;
        evaluated++;
      }
    };
    for (int k = 0; k < 2 * ne; k++)
    {
      const int e = (k < ne) ? k : (7 * k + 3) % ne;  // in order, then out of order
      mesh.GetElementTransformation(e, &T);
      WorkPermittivity(mesh.GetAttribute(e), eps);
      const auto &ir = mfem::IntRules.Get(mesh.GetElementGeometry(e), 2 * order + 1);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
        T.SetIntPoint(&ir.IntPoint(i));
        each_pair(T);
      }
    }
    for (int be = 0; boundary && be < std::min(mesh.GetNBE(), 8); be++)
    {
      mfem::ElementTransformation &B = *mesh.GetBdrElementTransformation(be);
      const auto &ir = mfem::IntRules.Get(mesh.GetBdrElementGeometry(be), 2 * order + 1);
      WorkPermittivity(1, eps);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
        B.SetIntPoint(&ir.IntPoint(i));
        each_pair(B);
      }
    }
    // Face-neighbour elements (their data exchanged; GetGradient's own), each followed by
    // an own element's point: a transformation not kept leaves the kept state as it was.
    const int nfn = boundary ? std::min(mesh.GetNFaceNeighborElements(), 16) : 0;
    for (int fn = 0; fn < nfn; fn++, face_neighbours++)
    {
      mfem::ElementTransformation &F = *mesh.GetFaceNbrElementTransformation(fn);
      const auto &ir = mfem::IntRules.Get(F.GetGeometryType(), 2 * order + 1);
      WorkPermittivity(2, eps);
      for (int i = 0; i < ir.GetNPoints(); i++)
      {
        F.SetIntPoint(&ir.IntPoint(i));
        each_pair(F);
      }
      if (ne > 0)
      {
        mesh.GetElementTransformation(fn % ne, &T);
        T.SetIntPoint(&ir.IntPoint(0));
        each_pair(T);
      }
    }
  };
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 1, 2, 3, 4})
    {
      auto serial = WorkMesh(dim, nodes);
      mfem::ParMesh mesh(comm, serial);
      mesh.ExchangeFaceNbrData();
      for (const int p : {1, 2, 3, 4})
      {
        INFO("dim " << dim << " nodes " << nodes << " order " << p);
        mfem::H1_FECollection fec(p, dim);
        mfem::ParFiniteElementSpace fespace(&mesh, &fec);
        mfem::ParGridFunction phi(&fespace);
        ProjectWorkPotential(phi, p);
        phi.ExchangeFaceNbrData();
        auto kept = cutcell::PotentialDensity(phi), old = GetGradientDensity(phi);
        compare(mesh, {{&kept, &old}}, p, true);
        CHECK(different == 0);
        const std::vector<int> slots = {5, 0, 3};
        const auto a = cutcell::PartitionCellEnergies(
            fespace, cutcell::PotentialDensity(phi), WorkPermittivity, DenseEdge(dim), 0.06,
            1e-12, slots);
        const auto b = cutcell::PartitionCellEnergies(fespace, GetGradientDensity(phi),
                                                      WorkPermittivity, DenseEdge(dim),
                                                      0.06, 1e-12, slots);
        REQUIRE(a.size() == slots.size());
        for (std::size_t k = 0; k < slots.size(); k++)
        {
          CHECK((SameDouble(a[k][0], b[k][0]) && SameDouble(a[k][1], b[k][1])));
          CHECK(a[k][1] > 0.0);
        }
      }
      // Three potentials on one shared table of 2 KiB (points past its cap), two of order 2
      // on one space and one of order 1, their integrands at every point in turn (each
      // takes its own potential's values at an element, whatever integrand met the element
      // before), then two of them again in the other order.
      mfem::H1_FECollection fec1(1, dim), fec2(2, dim);
      mfem::ParFiniteElementSpace space1(&mesh, &fec1), space2(&mesh, &fec2);
      mfem::ParGridFunction phi1(&space1), phi2(&space2), phi3(&space2);
      ProjectWorkPotential(phi1, 1);
      ProjectWorkPotential(phi2, 2);
      ProjectWorkPotential(phi3, 3);
      const auto table = std::make_shared<cutcell::ReferenceValueTable>(
          cutcell::ReferenceValueTable::Gradients(2048));
      auto kept1 = cutcell::PotentialDensity(phi1, table), old1 = GetGradientDensity(phi1);
      auto kept2 = cutcell::PotentialDensity(phi2, table), old2 = GetGradientDensity(phi2);
      auto kept3 = cutcell::PotentialDensity(phi3, table), old3 = GetGradientDensity(phi3);
      compare(mesh, {{&kept1, &old1}, {&kept2, &old2}, {&kept3, &old3}}, 2, false);
      compare(mesh, {{&kept3, &old3}, {&kept1, &old1}}, 2, false);
      CHECK(different == 0);
      CHECK(table->Kept() > 0);
      CHECK((mesh.GetNE() == 0 || table->PastCap() > 0));
      CHECK_THROWS_AS(cutcell::PotentialDensity(phi1, nullptr), std::invalid_argument);
    }
  }
  // Hexahedra: no kept form (GetGradient's own call), the same bits.
  auto hexes =
      mfem::Mesh::MakeCartesian3D(3, 3, 2, mfem::Element::HEXAHEDRON, 1.0, 1.0, 0.5);
  mfem::ParMesh hex_mesh(comm, hexes);
  hex_mesh.ExchangeFaceNbrData();
  mfem::H1_FECollection hex_fec(2, 3);
  mfem::ParFiniteElementSpace hex_space(&hex_mesh, &hex_fec);
  mfem::ParGridFunction hex_phi(&hex_space);
  ProjectWorkPotential(hex_phi, 3);
  hex_phi.ExchangeFaceNbrData();
  auto hex_kept = cutcell::PotentialDensity(hex_phi), hex_old = GetGradientDensity(hex_phi);
  compare(hex_mesh, {{&hex_kept, &hex_old}}, 2, true);
  CHECK(different == 0);
  CHECK(evaluated > 0);
  auto neighbours = static_cast<std::int64_t>(face_neighbours);
  Mpi::GlobalSum(1, &neighbours, comm);
  CHECK((Mpi::Size(comm) == 1 || neighbours > 0));
}

// THE ELECTROSTATIC CELLS STAGE OF A CHIP IN SMALL: four potentials (four sources) on the
// rules of one cut of many cells, built once (BuildPartitionCellRules) and applied to each
// source (ApplyPartitionCellRules) with the kept integrand, with GetGradient's and with
// another source's kept integrand before its own at every point: the energies bit for bit;
// each source's table keeps exactly the distinct points its integrand is asked at (none
// past kCellIntegrandTableBytes), far fewer than the points asked: the table's use is held
// here, not the element's values taken once or its inverse taken once (seen in the seconds
// alone); the seconds of both forms are reported (INFO, read with -s), not asserted.
TEST_CASE("CutCellRule work four potentials on a cut of many cells by the kept integrand",
          "[CutCell][Serial]")
{
  MPI_Comm comm = Mpi::World();
  auto serial =
      mfem::Mesh::MakeCartesian3D(8, 8, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.5);
  mfem::ParMesh mesh(comm, serial);
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  std::vector<Segment> segments;  // six slots: lines across the plane z = 0.26
  for (int line = 0; line < 6; line++)
  {
    for (int k = 0; k < 20; k++)
    {
      segments.push_back({line,
                          {0.05 + 0.045 * k, 0.08 + 0.15 * line, 0.26},
                          {0.045, 0.01 * (line % 3), 0.0}});
    }
  }
  const std::vector<int> slots = {0, 1, 2, 3, 4, 5};
  const auto rules =
      cutcell::BuildPartitionCellRules(fespace, segments, 0.05, 1e-12, slots);
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  double seconds[2] = {0.0, 0.0};
  std::size_t different = 0;
  for (int source = 0; source < 4; source++)
  {
    mfem::ParGridFunction phi(&fespace);
    ProjectWorkPotential(phi, source);
    const auto t0 = std::chrono::steady_clock::now();
    const auto old = cutcell::ApplyPartitionCellRules(
        rules, fespace, GetGradientDensity(phi), WorkPermittivity);
    const auto t1 = std::chrono::steady_clock::now();
    const auto kept = cutcell::ApplyPartitionCellRules(
        rules, fespace, cutcell::PotentialDensity(phi), WorkPermittivity);
    const auto t2 = std::chrono::steady_clock::now();
    seconds[0] += std::chrono::duration<double>(t1 - t0).count();
    seconds[1] += std::chrono::duration<double>(t2 - t1).count();
    REQUIRE(kept.size() == slots.size());
    // Another source's kept integrand before this source's at every point (two sources'
    // integrands meet each element in turn): this source's energies to the bit.
    mfem::ParGridFunction other(&fespace);
    ProjectWorkPotential(other, (source + 1) % 4);
    const cutcell::CellIntegrand q_other = cutcell::PotentialDensity(other),
                                 q_this = cutcell::PotentialDensity(phi);
    const auto in_turn = cutcell::ApplyPartitionCellRules(
        rules, fespace,
        [&](mfem::ElementTransformation &T, const mfem::DenseMatrix &eps)
        {
          q_other(T, eps);
          return q_this(T, eps);
        },
        WorkPermittivity);
    REQUIRE(in_turn.size() == slots.size());
    for (std::size_t k = 0; k < slots.size(); k++)
    {
      different +=
          (SameDouble(kept[k][0], old[k][0]) && SameDouble(kept[k][1], old[k][1]) &&
           kept[k][1] > 0.0 && SameDouble(in_turn[k][0], old[k][0]) &&
           SameDouble(in_turn[k][1], old[k][1]))
              ? 0
              : 1;
    }
    // The table's law: one entry a distinct point asked, none past the law.
    const auto table = std::make_shared<cutcell::ReferenceValueTable>(
        cutcell::ReferenceValueTable::Gradients(cutcell::kCellIntegrandTableBytes));
    std::set<std::array<std::uint64_t, 3>> distinct;
    std::size_t asked = 0;
    const cutcell::CellIntegrand q = cutcell::PotentialDensity(phi, table);
    const auto counted = cutcell::ApplyPartitionCellRules(
        rules, fespace,
        [&](mfem::ElementTransformation &T, const mfem::DenseMatrix &eps)
        {
          const auto &ip = T.GetIntPoint();
          distinct.insert({bits(ip.x), bits(ip.y), bits(ip.z)});
          asked++;
          return q(T, eps);
        },
        WorkPermittivity);
    INFO("source " << source << " asked " << asked << " distinct " << distinct.size()
                   << " kept " << table->Kept() << " past " << table->PastCap());
    CHECK(counted.size() == slots.size());
    CHECK(table->Kept() == distinct.size());
    CHECK(table->PastCap() == 0);
    // At least nine in ten points asked are read from the table (this cut: 3,868 distinct
    // points of 300,328 asked a source): the recurrence the kept gradients rest on.
    CHECK(10 * distinct.size() < asked);
  }
  INFO("elements with rules " << rules.elements.size() << "; seconds of four sources: "
                              << "GetGradient's " << seconds[0] << ", kept " << seconds[1]);
  CHECK(different == 0);
}

TEST_CASE("CutCellRule work four potentials streamed on one table count each its own "
          "table's points past the bound, the rules held a block at a time",
          "[CutCell][Serial]")
{
  // The cut of the case above and four sources streamed together on ONE table of gradients
  // (StreamPartitionCellEnergies with that table named): every source's energies BIT FOR
  // BIT the held rules applied with a table of its own, and its count of points past the
  // bound (past_cap) its own table's: at the product's bound (none past) and at 256 KiB
  // (some past); in blocks of 1 and 7 elements and by the product's law. The law in bytes:
  // by the product's law a block holds less than kCellRulesBlockBytes beyond the element
  // that closes it, where the held rules (what the sources' serving held across them) are
  // more than twice that bound.
  MPI_Comm comm = Mpi::World();
  auto serial =
      mfem::Mesh::MakeCartesian3D(8, 8, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.5);
  mfem::ParMesh mesh(comm, serial);
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  std::vector<Segment> segments;
  for (int line = 0; line < 6; line++)
  {
    for (int k = 0; k < 20; k++)
    {
      segments.push_back({line,
                          {0.05 + 0.045 * k, 0.08 + 0.15 * line, 0.26},
                          {0.045, 0.01 * (line % 3), 0.0}});
    }
  }
  const std::vector<int> slots = {0, 1, 2, 3, 4, 5};
  const auto rules =
      cutcell::BuildPartitionCellRules(fespace, segments, 0.05, 1e-12, slots);
  std::size_t held_bytes = 0;  // the blocks' law's bytes of every element's rules
  for (const auto &element : rules.elements)
  {
    held_bytes +=
        sizeof(element) + element.near.capacity() * sizeof(std::uint32_t) +
        element.slots.capacity() * sizeof(std::pair<std::size_t, cutcell::ElementRules>);
    for (const auto &slot : element.slots)
    {
      held_bytes += (slot.second.level[0].Capacity() + slot.second.level[1].Capacity()) *
                    sizeof(mfem::IntegrationPoint);
    }
  }
  CHECK(held_bytes > 2 * cutcell::kCellRulesBlockBytes);
  std::vector<std::unique_ptr<mfem::ParGridFunction>> phi;
  for (int source = 0; source < 4; source++)
  {
    phi.push_back(std::make_unique<mfem::ParGridFunction>(&fespace));
    ProjectWorkPotential(*phi.back(), source);
  }
  const auto none = std::numeric_limits<std::size_t>::max();
  for (const std::size_t bound :
       {cutcell::kCellIntegrandTableBytes, std::size_t{256} << 10})
  {
    std::vector<std::vector<std::array<double, 2>>> held;
    std::vector<std::size_t> own_past;
    for (const auto &p : phi)
    {
      const auto own = std::make_shared<cutcell::ReferenceValueTable>(
          cutcell::ReferenceValueTable::Gradients(bound));
      held.push_back(cutcell::ApplyPartitionCellRules(
          rules, fespace, cutcell::PotentialDensity(*p, own), WorkPermittivity));
      own_past.push_back(own->PastCap());
    }
    CHECK(((own_past[0] == 0) == (bound == cutcell::kCellIntegrandTableBytes)));
    for (const std::size_t count : {std::size_t{1}, std::size_t{7}, none})
    {
      INFO("bound " << bound << " block elements " << count);
      const auto shared = std::make_shared<cutcell::ReferenceValueTable>(
          cutcell::ReferenceValueTable::Gradients(bound));
      std::vector<cutcell::CellIntegrand> q;
      for (const auto &p : phi)
      {
        q.push_back(cutcell::PotentialDensity(*p, shared));
      }
      const auto streamed = (count == none)
                                ? cutcell::StreamPartitionCellEnergies(
                                      fespace, q, WorkPermittivity, segments, 0.05, 1e-12,
                                      slots, false, {}, shared.get())
                                : cutcell::internal::StreamPartitionCellEnergiesInBlocks(
                                      fespace, q, WorkPermittivity, segments, 0.05, 1e-12,
                                      slots, false, {}, none, count, shared.get());
      REQUIRE(streamed.past_cap.size() == q.size());
      std::size_t different = 0;
      for (std::size_t i = 0; i < q.size(); i++)
      {
        INFO("source " << i);
        CHECK(streamed.past_cap[i] == own_past[i]);
        const auto mine = streamed.Energies(i, comm);
        REQUIRE(mine.size() == slots.size());
        for (std::size_t k = 0; k < slots.size(); k++)
        {
          different += (SameDouble(mine[k][0], held[i][k][0]) &&
                        SameDouble(mine[k][1], held[i][k][1]) && mine[k][1] > 0.0)
                           ? 0
                           : 1;
        }
      }
      CHECK(different == 0);
      CHECK(shared->PastCap() ==
            std::accumulate(own_past.begin(), own_past.end(), std::size_t{0}));
      CHECK((count != none ||
             (streamed.blocks > 2 && streamed.block_bytes < cutcell::kCellRulesBlockBytes +
                                                                streamed.element_bytes)));
    }
  }
}

}  // namespace palace
