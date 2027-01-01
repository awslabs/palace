// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The Maxwell cells' integrand (MaxwellCellIntegrand) against the integrand of
// GridFunction:: GetVectorValue's own evaluation of each part: the element's dofs once an
// element, the kept reference shapes and an affine simplex's one inverse Jacobian give the
// same value at every point (equal, bit for bit where not zero), and the same cell energies
// through the cut-cell rules bit for bit.

#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "cutcellruletesting.hpp"
#include "models/cutcellrule.hpp"
#include "models/identificationv2maxwelltotals.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// The unit square or cube, simplices, uniformly refined once; nodes 2: curved by a smooth
// bulge of the second-order nodes; nodes 1: first-order H1 nodes.
mfem::Mesh IntegrandMesh(int dim, int nodes)
{
  mfem::Mesh mesh =
      (dim == 2)
          ? mfem::Mesh::MakeCartesian2D(3, 3, mfem::Element::TRIANGLE, true, 1.0, 1.0)
          : mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  mesh.UniformRefinement();
  if (nodes > 0)
  {
    mesh.SetCurvature(nodes, false, dim, mfem::Ordering::byNODES);
  }
  if (nodes == 2)
  {
    mfem::GridFunction &x = *mesh.GetNodes();
    const int n = x.Size() / dim;
    for (int i = 0; i < n; i++)
    {
      const double u = x(i), v = x(i + n);
      x(i) += 0.03 * std::sin(M_PI * u) * std::sin(M_PI * v);
      x(i + n) += 0.02 * std::sin(2.0 * M_PI * u) * std::sin(M_PI * v);
    }
  }
  return mesh;
}

// An anisotropic permittivity by attribute.
void Epsilon(int attribute, mfem::DenseMatrix &eps)
{
  const int dim = eps.Height();
  for (int i = 0; i < dim; i++)
  {
    for (int j = 0; j < dim; j++)
    {
      eps(i, j) = (i == j) ? 2.0 + 0.5 * i + 0.1 * attribute : 0.3 / (1 + i + j);
    }
  }
}

// Equal, and bit for bit where not zero (a zero's sign may differ).
bool Same(double a, double b)
{
  return a == b &&
         (a == 0.0 || std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b));
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell cell integrand equals GetVectorValue's at every point",
          "[identificationv2][Serial][Parallel]")
{
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 1, 2})
    {
      for (const int p : {1, 2})
      {
        mfem::Mesh serial = IntegrandMesh(dim, nodes);
        mfem::ParMesh mesh(Mpi::World(), serial);
        mfem::ND_FECollection fec(p, dim);
        mfem::ParFiniteElementSpace fespace(&mesh, &fec);
        mfem::ParGridFunction E_re(&fespace), E_im(&fespace);
        E_re.Randomize(1 + Mpi::Rank(Mpi::World()));
        E_im.Randomize(101 + Mpi::Rank(Mpi::World()));
        const auto q = identv2::MaxwellCellIntegrand(E_re, E_im);
        mfem::Vector e, d(dim);
        const auto reference =
            [&](mfem::ElementTransformation &T, const mfem::DenseMatrix &eps)
        {
          E_re.GetVectorValue(T, T.GetIntPoint(), e);
          eps.Mult(e, d);
          const double re = e * d;
          E_im.GetVectorValue(T, T.GetIntPoint(), e);
          eps.Mult(e, d);
          return identv2::MaxwellWhole(re, e * d);
        };
        const mfem::IntegrationRule &ir =
            mfem::IntRules.Get(mesh.GetElementGeometry(0), 2 * p + 2);
        mfem::DenseMatrix eps(dim);
        std::size_t points = 0, different = 0;
        for (int el = 0; el < mesh.GetNE(); el++)
        {
          mfem::IsoparametricTransformation T;
          mesh.GetElementTransformation(el, &T);
          Epsilon(mesh.GetAttribute(el), eps);
          // Each point twice (a second reading of the element's kept state).
          for (int pass = 0; pass < 2; pass++)
          {
            for (int i = 0; i < ir.GetNPoints(); i++)
            {
              T.SetIntPoint(&ir.IntPoint(i));
              const double a = q(T, eps);
              T.SetIntPoint(&ir.IntPoint(i));
              different += Same(a, reference(T, eps)) ? 0 : 1;
              points++;
            }
          }
        }
        INFO("dim " << dim << " nodes " << nodes << " order " << p << " points " << points);
        CHECK(different == 0);
      }
    }
  }
}

// The cell energies of a field through the cut-cell rules with MaxwellCellIntegrand and
// with GetVectorValue's integrand: the same totals bit for bit, on plain, first-order-noded
// and curved simplices (each element read by several slots and both levels in a row).
TEST_CASE("IdentificationV2 Maxwell cell energies equal GetVectorValue's through the rules",
          "[identificationv2][Serial][Parallel]")
{
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 1, 2})
    {
      mfem::Mesh serial = IntegrandMesh(dim, nodes);
      mfem::ParMesh mesh(Mpi::World(), serial);
      mfem::ND_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction E_re(&fespace), E_im(&fespace);
      E_re.Randomize(7 + Mpi::Rank(Mpi::World()));
      E_im.Randomize(77 + Mpi::Rank(Mpi::World()));
      // Slots 0-3 along a polyline through the middle (ties at its joints), 4 beside it.
      std::vector<cutcell::Segment> segments;
      for (int k = 0; k < 24; k++)
      {
        segments.push_back(
            {(k < 20) ? k / 5 : 4,
             {0.1 + 0.04 * (k % 20), (k < 20) ? 0.5 : 0.56, (dim == 3) ? 0.45 : 0.0},
             {0.04, 0.001, 0.0}});
      }
      const std::vector<int> slots = {0, 1, 2, 3, 4};
      const auto rules =
          cutcell::testing::BuildPartitionCellRules(fespace, segments, 0.07, 1e-12, slots);
      mfem::Vector e, d(dim);
      const cutcell::CellIntegrand reference =
          [&](mfem::ElementTransformation &T, const mfem::DenseMatrix &eps)
      {
        E_re.GetVectorValue(T, T.GetIntPoint(), e);
        eps.Mult(e, d);
        const double re = e * d;
        E_im.GetVectorValue(T, T.GetIntPoint(), e);
        eps.Mult(e, d);
        return identv2::MaxwellWhole(re, e * d);
      };
      const auto a = cutcell::testing::ApplyPartitionCellRules(
          rules, fespace, identv2::MaxwellCellIntegrand(E_re, E_im), Epsilon);
      const auto b =
          cutcell::testing::ApplyPartitionCellRules(rules, fespace, reference, Epsilon);
      REQUIRE(a.size() == b.size());
      std::size_t different = 0, nonzero = 0;
      for (std::size_t k = 0; k < a.size(); k++)
      {
        for (int l = 0; l < 2; l++)
        {
          different += (std::bit_cast<std::uint64_t>(a[k][l]) ==
                        std::bit_cast<std::uint64_t>(b[k][l]))
                           ? 0
                           : 1;
          nonzero += (a[k][l] != 0.0) ? 1 : 0;
        }
      }
      INFO("dim " << dim << " nodes " << nodes);
      CHECK(different == 0);
      CHECK(nonzero > 0);
    }
  }
}

TEST_CASE(
    "IdentificationV2 Maxwell cell integrands of two fields on one shapes table equal "
    "each one's own",
    "[identificationv2][Serial][Parallel]")
{
  // Two fields' integrands on ONE table of reference shapes (MaxwellCellShapes), called in
  // turn at every point of every element (as a group's sums call them), against each
  // field's integrand on a table of its own: bit for bit; a null table refused.
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      mfem::Mesh serial = IntegrandMesh(dim, nodes);
      mfem::ParMesh mesh(Mpi::World(), serial);
      mfem::ND_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction a_re(&fespace), a_im(&fespace), b_re(&fespace), b_im(&fespace);
      a_re.Randomize(1 + Mpi::Rank(Mpi::World()));
      a_im.Randomize(11 + Mpi::Rank(Mpi::World()));
      b_re.Randomize(21 + Mpi::Rank(Mpi::World()));
      b_im.Randomize(31 + Mpi::Rank(Mpi::World()));
      const auto table = identv2::MaxwellCellShapes();
      const auto qa = identv2::MaxwellCellIntegrand(a_re, a_im, table);
      const auto qb = identv2::MaxwellCellIntegrand(b_re, b_im, table);
      const auto ra = identv2::MaxwellCellIntegrand(a_re, a_im);
      const auto rb = identv2::MaxwellCellIntegrand(b_re, b_im);
      const mfem::IntegrationRule &ir = mfem::IntRules.Get(mesh.GetElementGeometry(0), 6);
      mfem::DenseMatrix eps(dim);
      std::size_t points = 0, different = 0;
      for (int el = 0; el < mesh.GetNE(); el++)
      {
        mfem::IsoparametricTransformation T;
        mesh.GetElementTransformation(el, &T);
        Epsilon(mesh.GetAttribute(el), eps);
        for (int i = 0; i < ir.GetNPoints(); i++)
        {
          T.SetIntPoint(&ir.IntPoint(i));
          const double x = qa(T, eps), y = qb(T, eps);
          different += (Same(x, ra(T, eps)) && Same(y, rb(T, eps))) ? 0 : 1;
          points++;
        }
      }
      INFO("dim " << dim << " nodes " << nodes << " points " << points);
      CHECK(different == 0);
      CHECK_THROWS_AS(identv2::MaxwellCellIntegrand(a_re, a_im, nullptr),
                      std::invalid_argument);
    }
  }
}

// A group's cell energies through the rules streamed in blocks of elements: two fields'
// integrands on ONE shapes table (each keeping its element's dofs by the element's number)
// in blocks of 1 element (the element form), 3 and all of a process's elements, against
// each field's own integrand on the held rules applied: every slot's two levels bit for
// bit, on plain, first-order-noded and curved simplices.
TEST_CASE(
    "IdentificationV2 Maxwell cell energies of two fields in blocks of elements equal "
    "the held rules applied",
    "[identificationv2][Serial][Parallel]")
{
  const auto none = std::numeric_limits<std::size_t>::max();
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 1, 2})
    {
      mfem::Mesh serial = IntegrandMesh(dim, nodes);
      mfem::ParMesh mesh(Mpi::World(), serial);
      mfem::ND_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction a_re(&fespace), a_im(&fespace), b_re(&fespace), b_im(&fespace);
      a_re.Randomize(3 + Mpi::Rank(Mpi::World()));
      a_im.Randomize(13 + Mpi::Rank(Mpi::World()));
      b_re.Randomize(23 + Mpi::Rank(Mpi::World()));
      b_im.Randomize(33 + Mpi::Rank(Mpi::World()));
      // Slots 0-3 along a polyline through the middle (ties at its joints), 4 beside it.
      std::vector<cutcell::Segment> segments;
      for (int k = 0; k < 24; k++)
      {
        segments.push_back(
            {(k < 20) ? k / 5 : 4,
             {0.1 + 0.04 * (k % 20), (k < 20) ? 0.5 : 0.56, (dim == 3) ? 0.45 : 0.0},
             {0.04, 0.001, 0.0}});
      }
      const std::vector<int> slots = {0, 1, 2, 3, 4};
      const auto rules =
          cutcell::testing::BuildPartitionCellRules(fespace, segments, 0.07, 1e-12, slots);
      const auto ra = cutcell::testing::ApplyPartitionCellRules(
          rules, fespace, identv2::MaxwellCellIntegrand(a_re, a_im), Epsilon);
      const auto rb = cutcell::testing::ApplyPartitionCellRules(
          rules, fespace, identv2::MaxwellCellIntegrand(b_re, b_im), Epsilon);
      const auto n = static_cast<std::size_t>(rules.work.elements);
      for (const std::size_t count : {std::size_t(1), std::size_t(3), n + 1})
      {
        const auto table = identv2::MaxwellCellShapes();
        const std::vector<cutcell::CellIntegrand> q = {
            identv2::MaxwellCellIntegrand(a_re, a_im, table),
            identv2::MaxwellCellIntegrand(b_re, b_im, table)};
        const auto streamed = cutcell::internal::StreamPartitionCellEnergiesInBlocks(
            fespace, q, Epsilon, segments, 0.07, 1e-12, slots, false, {}, none, count);
        const auto a = streamed.Energies(0, Mpi::World());
        const auto b = streamed.Energies(1, Mpi::World());
        REQUIRE(a.size() == ra.size());
        REQUIRE(b.size() == rb.size());
        std::size_t different = 0, nonzero = 0;
        for (std::size_t k = 0; k < a.size(); k++)
        {
          for (int l = 0; l < 2; l++)
          {
            different += (std::bit_cast<std::uint64_t>(a[k][l]) ==
                              std::bit_cast<std::uint64_t>(ra[k][l]) &&
                          std::bit_cast<std::uint64_t>(b[k][l]) ==
                              std::bit_cast<std::uint64_t>(rb[k][l]))
                             ? 0
                             : 1;
            nonzero += (a[k][l] != 0.0) ? 1 : 0;
          }
        }
        INFO("dim " << dim << " nodes " << nodes << " block " << count);
        CHECK(different == 0);
        CHECK(nonzero > 0);
        CHECK(streamed.blocks == (n + count - 1) / count);
      }
    }
  }
}

}  // namespace palace
