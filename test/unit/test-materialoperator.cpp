// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <complex>
#include <initializer_list>
#include <limits>
#include <list>
#include <numbers>
#include <tuple>
#include <utility>
#include <vector>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "fem/bilinearform.hpp"
#include "fem/integrator.hpp"
#include "fem/libceed/ceed.hpp"
#include "fem/libceed/operator.hpp"
#include "fixtures.hpp"
#include "linalg/errorestimator.hpp"
#include "linalg/hypre.hpp"
#include "linalg/nleps.hpp"
#include "linalg/operator.hpp"
#include "linalg/rap.hpp"
#include "linalg/vector.hpp"
#include "models/domainpostoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/postoperator.hpp"
#include "models/spaceoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/constants.hpp"
#include "utils/geodata.hpp"
#include "utils/permittivitymodel.hpp"
#include "utils/units.hpp"

namespace palace
{
using namespace Catch;
using namespace std::complex_literals;

namespace
{

// Two unit cubes of tetrahedra on each process, along x. Attribute 2 is confined to rank
// 0's first cube, separated from the rank interface by attribute 1 (the rest of the mesh):
// with more than one process, the others have no local support of a material on
// attribute 2.
std::vector<std::unique_ptr<Mesh>> MakePartitionedSupportMesh(MPI_Comm comm)
{
  const int size = Mpi::Size(comm);
  auto serial_mesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
      2 * size, 1, 1, mfem::Element::TETRAHEDRON, 2.0 * size, 1.0, 1.0));
  std::vector<int> partitioning(serial_mesh->GetNE());
  for (int i = 0; i < serial_mesh->GetNE(); i++)
  {
    const auto *element = serial_mesh->GetElement(i);
    const auto *vertices = element->GetVertices();
    double center_x = 0.0;
    for (int j = 0; j < element->GetNVertices(); j++)
    {
      center_x += serial_mesh->GetVertex(vertices[j])[0];
    }
    center_x /= element->GetNVertices();
    serial_mesh->SetAttribute(i, center_x < 1.0 ? 2 : 1);
    partitioning[i] = static_cast<int>(center_x / 2.0);
  }
  serial_mesh->SetAttributes();
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh, partitioning.data());
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
  return mesh;
}

// Number of elements of the libCEED sub-operators of a partially assembled operator on this
// process.
CeedInt NumCeedOperatorElements(const Operator &op)
{
  const auto *ceed_op = dynamic_cast<const ceed::Operator *>(&op);
  REQUIRE(ceed_op);
  CeedInt num_elem = 0;
  for (std::size_t i = 0; i < ceed_op->Size(); i++)
  {
    Ceed ceed;
    CeedInt num_sub_ops;
    CeedOperator *sub_ops;
    PalaceCeedCallBackend(CeedOperatorGetCeed((*ceed_op)[i], &ceed));
    PalaceCeedCall(ceed, CeedOperatorCompositeGetNumSub((*ceed_op)[i], &num_sub_ops));
    PalaceCeedCall(ceed, CeedOperatorCompositeGetSubList((*ceed_op)[i], &sub_ops));
    for (CeedInt j = 0; j < num_sub_ops; j++)
    {
      CeedInt n;
      PalaceCeedCall(ceed, CeedOperatorGetNumElements(sub_ops[j], &n));
      num_elem += n;
    }
  }
  return num_elem;
}

}  // namespace

TEST_CASE("MaterialOperator IsIsotropic", "[materialoperator][Serial]")
{
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));

  config::PeriodicBoundaryData periodic;

  SECTION("Trivial isotropic material")
  {
    config::MaterialData material;
    material.attributes = {1};
    // Default values should be isotropic (all eigenvalues = 1).

    MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC, palace_mesh);
    REQUIRE(mat_op.IsIsotropic(1) == true);
  }

  SECTION("Non-trivial isotropic material")
  {
    config::MaterialData material;
    material.attributes = {1};
    material.mu_r.s[0] = 2.0;
    material.mu_r.s[1] = 2.0;
    material.mu_r.s[2] = 2.0;

    MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC, palace_mesh);
    REQUIRE(mat_op.IsIsotropic(1) == true);
  }

  SECTION("Anisotropic materials")
  {
    config::MaterialData material;
    material.attributes = {1};

    SECTION("Anisotropic permeability")
    {
      material.mu_r.s[0] = 2.0;
      MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC,
                              palace_mesh);
      REQUIRE(mat_op.IsIsotropic(1) == false);
    }

    SECTION("Anisotropic permittivity")
    {
      material.epsilon_r.s[1] = 2.0;
      MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC,
                              palace_mesh);
      REQUIRE(mat_op.IsIsotropic(1) == false);
    }

    SECTION("Anisotropic loss tangent")
    {
      material.tandelta.s[2] = 0.02;
      MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC,
                              palace_mesh);
      REQUIRE(mat_op.IsIsotropic(1) == false);
    }

    SECTION("Anisotropic conductivity")
    {
      material.sigma.s[0] = 1e6;
      material.sigma.s[2] = 2e6;
      MaterialOperator mat_op({material}, periodic, ProblemType::ELECTROSTATIC,
                              palace_mesh);
      REQUIRE(mat_op.IsIsotropic(1) == false);
    }
  }
}

TEST_CASE("MaterialPropertyCoefficient exact-zero predicate", "[materialoperator][Serial]")
{
  mfem::Array<int> attr_mat(2);
  attr_mat = 0;

  SECTION("Empty storage is mathematically zero")
  {
    MaterialPropertyCoefficient coeff(2);
    CHECK(coeff.empty());
    CHECK(coeff.IsExactlyZero());
  }

  SECTION("Allocated scalar and tensor zeros are exactly zero")
  {
    mfem::DenseTensor scalar(1, 1, 1);
    scalar = 0.0;
    MaterialPropertyCoefficient scalar_coeff(attr_mat, scalar);
    CHECK_FALSE(scalar_coeff.empty());
    CHECK(scalar_coeff.IsExactlyZero());

    mfem::DenseTensor tensor(2, 2, 1);
    tensor = 0.0;
    MaterialPropertyCoefficient tensor_coeff(attr_mat, tensor);
    CHECK_FALSE(tensor_coeff.empty());
    CHECK(tensor_coeff.IsExactlyZero());
  }

  SECTION("Zero-scaled coefficient additions retain exact-zero storage")
  {
    mfem::DenseTensor tensor(2, 2, 1);
    tensor = 0.0;
    tensor(0, 0, 0) = 3.0;
    tensor(1, 1, 0) = -2.0;

    MaterialPropertyCoefficient from_coefficient(2);
    from_coefficient.AddCoefficient(attr_mat, tensor, 0.0);
    CHECK_FALSE(from_coefficient.empty());
    CHECK(from_coefficient.IsExactlyZero());

    MaterialPropertyCoefficient from_property(2);
    from_property.AddMaterialProperty(1, 7.0, 0.0);
    CHECK_FALSE(from_property.empty());
    CHECK(from_property.IsExactlyZero());
  }

  SECTION("Mixed and tiny nonzero values are not exactly zero")
  {
    mfem::DenseTensor mixed(2, 2, 1);
    mixed = 0.0;
    mixed(0, 1, 0) = -4.0;
    MaterialPropertyCoefficient mixed_coeff(attr_mat, mixed);
    CHECK_FALSE(mixed_coeff.IsExactlyZero());

    mfem::DenseTensor tiny(1, 1, 1);
    tiny = std::numeric_limits<double>::min();
    MaterialPropertyCoefficient tiny_coeff(attr_mat, tiny);
    CHECK_FALSE(tiny_coeff.IsExactlyZero());
  }
}

TEST_CASE("MaterialPropertyCoefficient restriction to attributes without a material",
          "[materialoperator][Serial]")
{
  // Attributes 1 and 3 have materials 0 and 1, attribute 2 has none (as the PML attributes
  // with the bulk attribute map of MaterialOperator). The restriction keeps the materials
  // of the listed attributes with a material, and no material for the others.
  mfem::Array<int> attr_mat({0, -1, 1});
  mfem::DenseTensor mat_coeff(1, 1, 2);
  mat_coeff(0, 0, 0) = 2.0;
  mat_coeff(0, 0, 1) = 5.0;
  MaterialPropertyCoefficient coeff(attr_mat, mat_coeff);
  coeff.RestrictCoefficient(mfem::Array<int>({2, 3}));
  const auto &attr_mat_r = coeff.GetAttributeToMaterial();
  const auto &mat_coeff_r = coeff.GetMaterialProperties();
  REQUIRE(mat_coeff_r.SizeK() == 1);
  CHECK(attr_mat_r[0] == -1);
  CHECK(attr_mat_r[1] == -1);
  CHECK(attr_mat_r[2] == 0);
  CHECK(mat_coeff_r(0, 0, 0) == 5.0);

  // Only attributes without a material.
  MaterialPropertyCoefficient coeff_none(attr_mat, mat_coeff);
  coeff_none.RestrictCoefficient(mfem::Array<int>({2}));
  CHECK(coeff_none.empty());
  CHECK(coeff_none.GetAttributeToMaterial()[1] == -1);
}

TEST_CASE("MaterialPropertyCoefficient adds a term only to the listed attributes",
          "[materialoperator][Serial]")
{
  using Catch::Matchers::WithinAbs;
  using Catch::Matchers::WithinRel;
  // Attributes with equal properties share one material entry. A later term added to some
  // of the attributes of a shared entry must not reach the others, and a term stamped once
  // per attribute (as the boundary operators do per port element or attribute) must be
  // counted once on each.
  auto Value = [](const MaterialPropertyCoefficient &coeff, int attr)
  {
    const int k = coeff.GetAttributeToMaterial()[attr - 1];
    REQUIRE(k >= 0);
    return coeff.GetMaterialProperties()(0, 0, k);
  };
  auto Attributes = [](std::initializer_list<int> attrs)
  {
    mfem::Array<int> attr_list;
    for (auto attr : attrs)
    {
      attr_list.Append(attr);
    }
    return attr_list;
  };

  SECTION("Per-attribute stamping of a second term")
  {
    MaterialPropertyCoefficient fb(3);
    for (int attr = 1; attr <= 3; attr++)
    {
      fb.AddMaterialProperty(attr, 2.0);
    }
    CHECK(fb.GetMaterialProperties().SizeK() == 1);  // Equal values share one entry
    for (int attr = 1; attr <= 3; attr++)
    {
      fb.AddMaterialProperty(attr, 0.25);
    }
    for (int attr = 1; attr <= 3; attr++)
    {
      CHECK_THAT(Value(fb, attr), WithinRel(2.25, 1.0e-14));
    }
  }

  SECTION("Second term on a subset of a shared entry")
  {
    MaterialPropertyCoefficient fb(3);
    fb.AddMaterialProperty(Attributes({1, 2}), 2.0);
    fb.AddMaterialProperty(3, 2.0);
    CHECK(fb.GetMaterialProperties().SizeK() == 1);
    fb.AddMaterialProperty(3, 0.25);
    CHECK_THAT(Value(fb, 1), WithinRel(2.0, 1.0e-14));
    CHECK_THAT(Value(fb, 2), WithinRel(2.0, 1.0e-14));
    CHECK_THAT(Value(fb, 3), WithinRel(2.25, 1.0e-14));
  }

  SECTION("Sole user of an entry is updated in place")
  {
    MaterialPropertyCoefficient fb(2);
    fb.AddMaterialProperty(Attributes({1, 2}), 1.0);
    fb.AddMaterialProperty(Attributes({1, 2}), 2.0);
    CHECK(fb.GetMaterialProperties().SizeK() == 1);
    CHECK_THAT(Value(fb, 1), WithinRel(3.0, 1.0e-14));
    CHECK_THAT(Value(fb, 2), WithinRel(3.0, 1.0e-14));
  }

  SECTION("Mixed assigned and unassigned attributes are rejected")
  {
    MaterialPropertyCoefficient fb(3);
    fb.AddMaterialProperty(Attributes({1, 2}), 1.0);
    CHECK_THROWS(fb.AddMaterialProperty(Attributes({3, 1}), 0.5));
  }

  SECTION("Tensor properties through AddCoefficient")
  {
    // All attributes share one entry; a second coefficient with a different map adds to
    // attribute 1 alone and to attributes 2 and 3.
    mfem::Array<int> attr_mat_a(3), attr_mat_b(3);
    attr_mat_a = 0;
    attr_mat_b[0] = 0;
    attr_mat_b[1] = 1;
    attr_mat_b[2] = 1;
    mfem::DenseTensor tensor_a(2, 2, 1), tensor_b(2, 2, 2);
    tensor_a = 0.0;
    tensor_b = 0.0;
    tensor_a(0, 0, 0) = tensor_a(1, 1, 0) = 1.0;
    tensor_b(0, 1, 0) = tensor_b(1, 0, 0) = 0.5;
    tensor_b(0, 0, 1) = 2.0;
    MaterialPropertyCoefficient f(3);
    f.AddCoefficient(attr_mat_a, tensor_a);
    f.AddCoefficient(attr_mat_b, tensor_b);
    const auto &attr_mat = f.GetAttributeToMaterial();
    const auto &mat = f.GetMaterialProperties();
    CHECK(attr_mat[0] != attr_mat[1]);
    CHECK(attr_mat[1] == attr_mat[2]);
    CHECK_THAT(mat(0, 0, attr_mat[0]), WithinRel(1.0, 1.0e-14));
    CHECK_THAT(mat(0, 1, attr_mat[0]), WithinRel(0.5, 1.0e-14));
    CHECK_THAT(mat(0, 0, attr_mat[1]), WithinRel(3.0, 1.0e-14));
    CHECK_THAT(mat(0, 1, attr_mat[1]), WithinAbs(0.0, 0.0));
    CHECK_THAT(mat(1, 1, attr_mat[1]), WithinRel(1.0, 1.0e-14));
  }
}

TEST_CASE("MaterialPropertyCoefficient compares a scalar as the scalar times the identity",
          "[materialoperator][Serial]")
{
  // A scalar s on the attributes {1, 2} stands for s I. A tensor T on the attributes {3, 4}
  // shares its entry, in either order, only if T equals s I to a relative 1e-9 (then the
  // value added last is kept for all four). Otherwise the attributes {1, 2} keep s I and
  // {3, 4} keep T.
  constexpr double s = 2.0;
  const mfem::Array<int> scalar_attrs({1, 2}), tensor_attrs({3, 4});
  auto Tensor = [](double t00, double t01, double t11)
  {
    mfem::DenseMatrix T(2);
    T(0, 0) = t00;
    T(0, 1) = T(1, 0) = t01;
    T(1, 1) = t11;
    return T;
  };
  // Coefficient of the attribute attr, as a 2 x 2 matrix.
  auto Get = [&](const MaterialPropertyCoefficient &fb, int attr)
  {
    const int k = fb.GetAttributeToMaterial()[attr - 1];
    REQUIRE(k >= 0);
    const auto &mat = fb.GetMaterialProperties();
    if (mat.SizeI() == 1 && mat.SizeJ() == 1)
    {
      return Tensor(mat(0, 0, k), 0.0, mat(0, 0, k));
    }
    REQUIRE((mat.SizeI() == 2 && mat.SizeJ() == 2));
    mfem::DenseMatrix A(2);
    for (int j = 0; j < 2; j++)
    {
      for (int i = 0; i < 2; i++)
      {
        A(i, j) = mat(i, j, k);
      }
    }
    return A;
  };
  auto CheckEqual = [](const mfem::DenseMatrix &A, const mfem::DenseMatrix &B)
  {
    CHECK(A(0, 0) == B(0, 0));
    CHECK(A(0, 1) == B(0, 1));
    CHECK(A(1, 0) == B(1, 0));
    CHECK(A(1, 1) == B(1, 1));
  };
  auto Check = [&](const mfem::DenseMatrix &T, bool shared)
  {
    const auto sI = Tensor(s, 0.0, s);
    for (bool scalar_first : {true, false})
    {
      CAPTURE(scalar_first);
      MaterialPropertyCoefficient fb(4);
      if (scalar_first)
      {
        fb.AddMaterialProperty(scalar_attrs, s);
        fb.AddMaterialProperty(tensor_attrs, T);
      }
      else
      {
        fb.AddMaterialProperty(tensor_attrs, T);
        fb.AddMaterialProperty(scalar_attrs, s);
      }
      const auto &attr_mat = fb.GetAttributeToMaterial();
      CHECK((attr_mat[0] == attr_mat[2]) == shared);
      const auto &last = scalar_first ? T : sI;
      for (int attr : {1, 2})
      {
        CAPTURE(attr);
        CheckEqual(Get(fb, attr), shared ? last : sI);
      }
      for (int attr : {3, 4})
      {
        CAPTURE(attr);
        CheckEqual(Get(fb, attr), shared ? last : T);
      }
    }
  };

  SECTION("Anisotropic tensor whose first entry equals the scalar")
  {
    Check(Tensor(s * (1.0 + 1.0e-10), 0.0, 5.0), false);
  }

  SECTION("Tensor with the scalar on the diagonal and off-diagonal entries")
  {
    Check(Tensor(s, 1.0, s), false);
  }

  SECTION("Tensor equal to the scalar times the identity")
  {
    Check(Tensor(s * (1.0 + 1.0e-10), 0.0, s * (1.0 - 1.0e-10)), true);
  }
}

TEST_CASE("MaterialPropertyCoefficient projects a scalar as the scalar times the identity",
          "[materialoperator][Serial]")
{
  // The normal projection nᵀ M n of a stored scalar s, which stands for s I, is s |n|², as
  // for the tensor s I.
  constexpr double s = 2.0;
  mfem::Vector normal(3);
  normal(0) = 0.6;
  normal(1) = 0.0;
  normal(2) = 0.8;
  mfem::Array<int> attr_mat(1);
  attr_mat = 0;
  mfem::DenseTensor scalar(1, 1, 1), tensor(3, 3, 1);
  scalar = s;
  tensor = 0.0;
  for (int i = 0; i < 3; i++)
  {
    tensor(i, i, 0) = s;
  }
  MaterialPropertyCoefficient scalar_coeff(attr_mat, scalar),
      tensor_coeff(attr_mat, tensor);
  scalar_coeff.NormalProjectedCoefficient(normal);
  tensor_coeff.NormalProjectedCoefficient(normal);
  const auto &scalar_mat = scalar_coeff.GetMaterialProperties();
  const auto &tensor_mat = tensor_coeff.GetMaterialProperties();
  REQUIRE((scalar_mat.SizeI() == 1 && scalar_mat.SizeJ() == 1 && scalar_mat.SizeK() == 1));
  REQUIRE((tensor_mat.SizeI() == 1 && tensor_mat.SizeJ() == 1 && tensor_mat.SizeK() == 1));
  CHECK_THAT(tensor_mat(0, 0, 0), Matchers::WithinRel(s, 1.0e-14));
  CHECK_THAT(scalar_mat(0, 0, 0), Matchers::WithinRel(s, 1.0e-14));
}

TEST_CASE("MaterialOperator requires materials for retained mesh domains",
          "[materialoperator][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const int size = Mpi::Size(comm);

  // Give every rank two contiguous x-directed coarse cells. Attribute 2 is confined to
  // the first cell on rank 0, with an attribute-1 cell separating it from the partition
  // interface. Thus no other rank sees attribute 2, even through a shared-face neighbor.
  auto serial_mesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
      2 * size, 1, 1, mfem::Element::TETRAHEDRON, 2.0 * size, 1.0, 1.0));
  std::vector<int> partitioning(serial_mesh->GetNE());
  for (int i = 0; i < serial_mesh->GetNE(); i++)
  {
    const auto *element = serial_mesh->GetElement(i);
    const auto *vertices = element->GetVertices();
    double center_x = 0.0;
    for (int j = 0; j < element->GetNVertices(); j++)
    {
      center_x += serial_mesh->GetVertex(vertices[j])[0];
    }
    center_x /= element->GetNVertices();
    serial_mesh->SetAttribute(i, center_x < 1.0 ? 2 : 1);
    partitioning[i] = static_cast<int>(center_x / 2.0);
  }
  serial_mesh->SetAttributes();
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh, partitioning.data());
  Mesh palace_mesh(std::move(par_mesh));

  const auto &local_attributes = palace_mesh.GetCeedAttributes();
  const bool has_attr2 = local_attributes.contains(2);
  CHECK(has_attr2 == (Mpi::Rank(comm) == 0));
  CHECK(palace_mesh.GetNE() > 0);

  config::MaterialData material1;
  material1.attributes = {1};
  config::MaterialData material2;
  material2.attributes = {2};
  config::PeriodicBoundaryData periodic;

  SECTION("All retained attributes have materials")
  {
    CHECK_NOTHROW(MaterialOperator({material1, material2}, periodic,
                                   ProblemType::ELECTROSTATIC, palace_mesh));
  }

  SECTION("Missing material is rejected collectively")
  {
    CHECK_THROWS_WITH(
        MaterialOperator({material1}, periodic, ProblemType::ELECTROSTATIC, palace_mesh),
        Catch::Matchers::ContainsSubstring(
            "Mesh domain attribute 2 has no corresponding entry in "
            "config[\"Domains\"][\"Materials\"]!"));
  }

  SECTION("Pole support uses global material indices")
  {
    material2.permittivity_terms.push_back(
        config::PermittivityPoleData{{-2.0, 5.0}, {1.2, -0.4}});
    MaterialOperator mat_op({material1, material2}, periodic, ProblemType::DRIVEN,
                            palace_mesh);
    CHECK(mat_op.HasFrequencyDependentPermittivity());
    REQUIRE(mat_op.NumFrequencyDependentPermittivityMaterials() == 2);
    CHECK(mat_op.HasFrequencyDependentPermittivityA2(1));
    CHECK(mat_op.HasFrequencyDependentPermittivitySupport(1));
    CHECK(mat_op.GetFrequencyDependentPermittivityAttributes(1) == std::vector<int>{2});
    const std::complex<double> s{0.4, 1.1};
    const std::complex<double> pole{-2.0, 5.0}, residue{1.2, -0.4};
    const auto expected =
        residue * s * s / (s - pole) + std::conj(residue) * s * s / (s - std::conj(pole));
    CHECK(std::abs(mat_op.EvaluateFrequencyDependentPermittivityA2(1, s) - expected) <
          1.0e-14 * std::max(1.0, std::abs(expected)));
  }
}

TEST_CASE("MaterialOperator scalar permittivity pole identities",
          "[materialoperator][Serial]")
{
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));
  config::PeriodicBoundaryData periodic;

  constexpr double eps_inf = 2.5, plasma_frequency = 1.0, collision_frequency = 0.1;
  const config::MaterialData material(
      {{"Attributes", {1}},
       {"Permittivity",
        {{"HighFrequencyLimit", eps_inf},
         {"Terms",
          {{{"Type", "Drude"},
            {"PlasmaFrequency", plasma_frequency},
            {"CollisionFrequency", collision_frequency}}}}}}});
  const double wp = 2.0 * std::numbers::pi * 1.0e9 * plasma_frequency;
  const double gamma = 2.0 * std::numbers::pi * 1.0e9 * collision_frequency;
  const double wp2 = wp * wp;

  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);
  const std::complex<double> s{1.25, 4.0};
  const std::complex<double> lhs = eps_inf * s * s + mat_op.GetConductivity(1)(0, 0) * s +
                                   mat_op.EvaluateFrequencyDependentPermittivityA2(0, s);
  const std::complex<double> rhs = eps_inf * s * s + wp2 * s / (s + gamma);
  CHECK(lhs.real() == Approx(rhs.real()));
  CHECK(lhs.imag() == Approx(rhs.imag()));
  CHECK(mat_op.GetConductivity(1)(0, 0) == Approx(wp2 / gamma));
  CHECK(mat_op.HasConductivity());
  CHECK(mat_op.HasFrequencyDependentPermittivityA2());
  CHECK_THROWS_WITH(mat_op.EvaluateFrequencyDependentPermittivityA2(0, {-gamma, 0.0}),
                    Catch::Matchers::ContainsSubstring("singular at s = pole"));

  // This distant-pole value is O(1). The forbidden long-division K/C/A2 split forms
  // O(1e16) terms whose cancellation cannot reproduce this result in binary64.
  config::MaterialData distant;
  distant.attributes = {1};
  distant.permittivity_terms.push_back(
      config::PermittivityPoleData{{-1.0e8, 0.0}, {1.0e8, 0.0}});
  MaterialOperator distant_op({distant}, periodic, ProblemType::DRIVEN, palace_mesh);
  const std::complex<double> distant_expected = -1.0e8 / std::complex<double>(1.0e8, 1.0);
  CHECK(std::abs(distant_op.EvaluateFrequencyDependentPermittivityA2(0, {0.0, 1.0}) -
                 distant_expected) < 2.0e-16);

  auto anisotropic = material;
  anisotropic.epsilon_r.s = {eps_inf, 2.0 * eps_inf, eps_inf};
  CHECK_THROWS(MaterialOperator({anisotropic}, periodic, ProblemType::DRIVEN, palace_mesh));
  auto lossy = material;
  lossy.tandelta = config::SymmetricMatrixData<3>(0.1);
  CHECK_THROWS(MaterialOperator({lossy}, periodic, ProblemType::DRIVEN, palace_mesh));
  auto conducting = material;
  conducting.sigma = config::SymmetricMatrixData<3>(1.0);
  MaterialOperator conducting_op({conducting}, periodic, ProblemType::DRIVEN, palace_mesh);
  CHECK(conducting_op.GetConductivity(1)(0, 0) == Approx(1.0 + wp2 / gamma));
}

TEST_CASE("MaterialOperator named permittivity model evaluation",
          "[materialoperator][Serial]")
{
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));
  config::PeriodicBoundaryData periodic;

  constexpr double delta_debye = 0.3, tau_ns = 0.04;
  constexpr double delta_lorentz_under = 0.8, f0_under = 6.0, fg_under = 0.2;
  constexpr double delta_lorentz_over = 0.2, f0_over = 1.0, fg_over = 3.0;
  constexpr std::complex<double> pole{-2.0e12, 5.0e12};
  constexpr std::complex<double> residue{1.2e12, -0.4e12};
  constexpr double strength = 0.0575258, f_lower = 9.07157e-5, f_upper = 159.154956;
  const config::MaterialData material({{"Attributes", {1}},
                                       {"Permittivity",
                                        {{"HighFrequencyLimit", 2.08},
                                         {"Terms",
                                          {{{"Type", "Debye"},
                                            {"DeltaPermittivity", delta_debye},
                                            {"RelaxationTime", tau_ns}},
                                           {{"Type", "Lorentz"},
                                            {"DeltaPermittivity", delta_lorentz_under},
                                            {"ResonanceFrequency", f0_under},
                                            {"DampingFrequency", fg_under}},
                                           {{"Type", "Lorentz"},
                                            {"DeltaPermittivity", delta_lorentz_over},
                                            {"ResonanceFrequency", f0_over},
                                            {"DampingFrequency", fg_over}},
                                           {{"Type", "PoleResidue"},
                                            {"Pole", {-2.0e12, 5.0e12}},
                                            {"Residue", {1.2e12, -0.4e12}}},
                                           {{"Type", "DjordjevicSarkar"},
                                            {"Strength", strength},
                                            {"LowerFrequency", f_lower},
                                            {"UpperFrequency", f_upper}}}}}}});
  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);
  CHECK(mat_op.HasFrequencyDependentPermittivity());
  CHECK(mat_op.HasFrequencyDependentPermittivityA2());

  constexpr double scale = 2.0 * std::numbers::pi * 1.0e9;
  const std::complex<double> s{0.7e9, 2.3e10};
  const auto Lorentz = [s, scale](double delta, double f0, double fg)
  {
    const double w0 = scale * f0, gamma = scale * fg;
    return delta * w0 * w0 / (s * s + gamma * s + w0 * w0);
  };
  const std::complex<double> expected_epsilon =
      delta_debye / (1.0 + s * tau_ns * 1.0e-9) +
      Lorentz(delta_lorentz_under, f0_under, fg_under) +
      Lorentz(delta_lorentz_over, f0_over, fg_over) + residue / (s - pole) +
      std::conj(residue) / (s - std::conj(pole)) +
      strength * std::log((s + scale * f_upper) / (s + scale * f_lower));
  const auto value = mat_op.EvaluateFrequencyDependentPermittivityA2(0, s);
  CHECK(std::abs(value - s * s * expected_epsilon) <
        2.0e-14 * std::max(1.0, std::abs(value)));
}

TEST_CASE("MaterialOperator pole terms at a common pole", "[materialoperator][Serial]")
{
  // Terms of one material with a common pole are one pole term with the sum of their
  // residues: a Debye term split in two at the same relaxation time, and a Lorentz term
  // split in two at the same resonance and damping, have the pole terms of the whole term.
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));
  config::PeriodicBoundaryData periodic;
  auto PoleTerms = [&](const nlohmann::json &terms)
  {
    const config::MaterialData material(
        {{"Attributes", {1}},
         {"Permittivity", {{"HighFrequencyLimit", 2.0}, {"Terms", terms}}}});
    MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);
    return mat_op.GetPermittivityPoleTerms(0);
  };
  auto Debye = [](double delta_eps)
  {
    return nlohmann::json{
        {"Type", "Debye"}, {"DeltaPermittivity", delta_eps}, {"RelaxationTime", 0.01}};
  };
  auto Lorentz = [](double delta_eps)
  {
    return nlohmann::json{{"Type", "Lorentz"},
                          {"DeltaPermittivity", delta_eps},
                          {"ResonanceFrequency", 14.0},
                          {"DampingFrequency", 0.5}};
  };
  for (const auto &[whole, split, n] :
       std::vector<std::tuple<nlohmann::json, nlohmann::json, std::size_t>>{
           {nlohmann::json::array({Debye(0.3)}),
            nlohmann::json::array({Debye(0.1), Debye(0.2)}), 1},
           {nlohmann::json::array({Lorentz(0.1)}),
            nlohmann::json::array({Lorentz(0.04), Lorentz(0.06)}), 2}})
  {
    CAPTURE(split);
    const auto expected = PoleTerms(whole), found = PoleTerms(split);
    REQUIRE(expected.size() == n);
    REQUIRE(found.size() == n);
    for (std::size_t k = 0; k < n; k++)
    {
      CHECK(found[k].pole == expected[k].pole);
      CHECK(std::abs(found[k].residue - expected[k].residue) <=
            1.0e-15 * std::abs(expected[k].residue));
    }
  }
}

TEST_CASE("Djordjevic-Sarkar real-axis and analytic evaluation",
          "[materialoperator][Serial]")
{
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));
  config::PeriodicBoundaryData periodic;

  constexpr double strength = 0.0575258, f_lower = 9.07157e-5, f_upper = 159.154956;
  const config::MaterialData material({{"Attributes", {1}},
                                       {"Permittivity",
                                        {{"HighFrequencyLimit", 1.0},
                                         {"Terms",
                                          {{{"Type", "DjordjevicSarkar"},
                                            {"Strength", strength},
                                            {"LowerFrequency", f_lower},
                                            {"UpperFrequency", f_upper}}}}}}});
  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);

  constexpr double f = 2.5;
  const double omega = 2.0 * std::numbers::pi * 1.0e9 * f;
  const std::complex<double> s{0.0, omega};
  const auto epsilon_term = mat_op.EvaluateFrequencyDependentPermittivityA2(0, s) / (s * s);
  const double expected_real =
      0.5 * strength * std::log((f_upper * f_upper + f * f) / (f_lower * f_lower + f * f));
  const double expected_sigma = 2.0 * std::numbers::pi * electromagnetics::epsilon0_ *
                                strength * f * 1.0e9 *
                                (std::atan(f / f_lower) - std::atan(f / f_upper));
  CHECK(epsilon_term.real() == Approx(expected_real).epsilon(2.0e-14));
  CHECK(-omega * electromagnetics::epsilon0_ * epsilon_term.imag() ==
        Approx(expected_sigma).epsilon(2.0e-14));
  CHECK(0.5 * strength == Approx(0.0287629));
  CHECK(2.0 * std::numbers::pi * electromagnetics::epsilon0_ * strength ==
        Approx(3.20031e-12).epsilon(2.0e-6));

  const std::complex<double> s_off_axis{4.0e8, 1.7e10};
  const std::complex<double> expected_off_axis =
      strength * std::log((s_off_axis + 2.0 * std::numbers::pi * 1.0e9 * f_upper) /
                          (s_off_axis + 2.0 * std::numbers::pi * 1.0e9 * f_lower));
  const auto evaluated_off_axis =
      mat_op.EvaluateFrequencyDependentPermittivityA2(0, s_off_axis) /
      (s_off_axis * s_off_axis);
  CHECK(std::abs(evaluated_off_axis - expected_off_axis) <
        1.0e-14 * std::max(1.0, std::abs(expected_off_axis)));
}

TEST_CASE("SpaceOperator direct dispersive A2 action", "[materialoperator][Serial]")
{
  auto MakeMesh = []
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
    auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
    return mesh;
  };

  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  config::BoundaryData boundaries;
  Units units(1.0, 1.0);

  config::MaterialData dispersive_material;
  dispersive_material.attributes = {1};
  dispersive_material.epsilon_r = config::SymmetricMatrixData<3>(1.0);

  config::MaterialData reference_material;
  reference_material.attributes = {1};
  reference_material.epsilon_r = config::SymmetricMatrixData<3>(1.0);
  config::DomainData reference_domains;
  reference_domains.materials = {reference_material};

  for (int threshold : {1, 2})
  {
    BilinearForm::pa_order_threshold = threshold;  // Partial, then full assembly.
    for (bool distant_pole : {false, true})
    {
      if (distant_pole)
      {
        // This contribution is O(1) near s = i, while the obsolete long-division terms
        // are O(1e16). Exercise the complete operator action, not only scalar evaluation.
        dispersive_material.permittivity_terms = {
            config::PermittivityPoleData{{-1.0e8, 0.0}, {1.0e8, 0.0}}};
      }
      else
      {
        // The complete nonzero-pole contribution cancels at s = i but not at s = 2i.
        // This guards structural nonlinear detection against target-frequency sampling.
        dispersive_material.permittivity_terms = {
            config::PermittivityPoleData{{-1.0, 0.0}, {4.0, 0.0}},
            config::PermittivityPoleData{{-2.0, 0.0}, {-20.0, 0.0}},
            config::PermittivityPoleData{{-3.0, 0.0}, {20.0, 0.0}}};
      }
      config::DomainData dispersive_domains;
      dispersive_domains.materials = {dispersive_material};

      for (auto [pc_mat_real, pc_mat_shifted] :
           {std::pair{false, false}, std::pair{true, false}, std::pair{false, true},
            std::pair{true, true}})
      {
        solver.linear.pc_mat_real = pc_mat_real;
        solver.linear.pc_mat_shifted = pc_mat_shifted;
        auto dispersive_mesh = MakeMesh();
        auto reference_mesh = MakeMesh();
        SpaceOperator dispersive(solver, dispersive_domains, boundaries,
                                 ProblemType::DRIVEN, units, dispersive_mesh);
        SpaceOperator reference(solver, reference_domains, boundaries, ProblemType::DRIVEN,
                                units, reference_mesh);

        auto K = dispersive.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ZERO);
        auto C = dispersive.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
        auto M = dispersive.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
        const std::complex<double> omega{1.3, -0.4};
        const std::complex<double> s = std::complex<double>(0.0, 1.0) * omega;
        auto A2 = dispersive.GetExtraSystemMatrix(omega, Operator::DIAG_ZERO);
        auto K0 = reference.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ZERO);
        auto B = reference.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
        REQUIRE(K);
        CHECK_FALSE(C);
        REQUIRE(M);
        REQUIRE(A2);
        REQUIRE(K0);
        REQUIRE(B);

        ComplexVector x(K->Width()), y(K->Height()), expected(K->Height()),
            tmp(K->Height());
        x.UseDevice(true);
        y.UseDevice(true);
        expected.UseDevice(true);
        tmp.UseDevice(true);
        linalg::SetRandom(Mpi::World(), x);

        auto CheckAction = [&](const ComplexOperator &op, std::complex<double> coeff,
                               const ComplexOperator *base = nullptr)
        {
          op.Mult(x, y);
          B->Mult(x, expected);
          expected *= coeff;
          if (base)
          {
            base->Mult(x, tmp);
            expected += tmp;
          }
          y.Add(-1.0, expected);
          CHECK(linalg::Norml2(Mpi::World(), y) <
                1.0e-11 * std::max(1.0, linalg::Norml2(Mpi::World(), expected)));
        };

        const auto &mat = dispersive.GetMaterialOp();
        CHECK(mat.HasFrequencyDependentPermittivityA2());
        if (!distant_pole)
        {
          CHECK(std::abs(mat.EvaluateFrequencyDependentPermittivityA2(0, {0.0, 1.0})) <
                1.0e-14);
          CHECK(std::abs(mat.EvaluateFrequencyDependentPermittivityA2(0, {0.0, 2.0})) >
                1.0e-3);
          auto A2_cancelled =
              dispersive.GetExtraSystemMatrix<ComplexOperator>(1.0, Operator::DIAG_ZERO);
          REQUIRE(A2_cancelled);
          REQUIRE(A2_cancelled->Real());
          REQUIRE(A2_cancelled->Imag());
          A2_cancelled->Mult(x, y);
          CHECK(linalg::Norml2(Mpi::World(), y) < 1.0e-12);
          // The eigenmode solver selects its nonlinear path from this operator alone, so
          // the complex-ω overload must also return it where the contribution cancels.
          auto A2_cancelled_complex = dispersive.GetExtraSystemMatrix(
              std::complex<double>{1.0, 0.0}, Operator::DIAG_ZERO);
          REQUIRE(A2_cancelled_complex);
          A2_cancelled_complex->Mult(x, y);
          CHECK(linalg::Norml2(Mpi::World(), y) < 1.0e-12);
        }
        CheckAction(*K, 0.0, K0.get());  // No pole-derived stiffness contribution.
        CheckAction(*M, 1.0);            // epsilon_inf remains in ordinary M.
        std::complex<double> g = 0.0;
        for (const auto &term :
             permittivity::PoleTerms(dispersive_material.permittivity_terms))
        {
          g += term.residue * s * s / (s - term.pole);
        }
        CHECK(std::abs(mat.EvaluateFrequencyDependentPermittivityA2(0, s) - g) <
              1.0e-14 * std::max(1.0, std::abs(g)));
        CheckAction(*A2, g);

        auto system = dispersive.GetSystemMatrix(std::complex<double>{1.0}, s, s * s,
                                                 K.get(), C.get(), M.get(), A2.get());
        K0->Mult(x, expected);
        B->Mult(x, tmp);
        tmp *= s * s + g;
        expected += tmp;
        system->Mult(x, y);
        y.Add(-1.0, expected);
        CHECK(linalg::Norml2(Mpi::World(), y) <
              1.0e-11 * std::max(1.0, linalg::Norml2(Mpi::World(), expected)));

        auto pc = dispersive.GetPreconditionerMatrix<ComplexOperator>(
            std::complex<double>{1.0}, s, s * s, omega);
        const auto *mg =
            dynamic_cast<const BaseMultigridOperator<ComplexOperator> *>(pc.get());
        REQUIRE(mg);
        {
          // The shifted preconditioner takes |Re| of the mass-like terms, ε∞ and the
          // dispersive s²χ alike (both have Re < 0 here), and keeps the loss-like Im parts.
          const std::complex<double> s2 = s * s;
          const double mass_re = pc_mat_shifted ? std::abs(s2.real()) : s2.real();
          const double disp_re = pc_mat_shifted ? std::abs(g.real()) : g.real();
          K0->Mult(x, expected);
          B->Mult(x, tmp);
          if (pc_mat_real)
          {
            tmp *= mass_re + disp_re + g.imag();
          }
          else
          {
            tmp *= std::complex<double>(mass_re + disp_re, s2.imag() + g.imag());
          }
          expected += tmp;
        }
        mg->GetFinestOperator().Mult(x, y);
        y.Add(-1.0, expected);
        CHECK(linalg::Norml2(Mpi::World(), y) <
              1.0e-11 * std::max(1.0, linalg::Norml2(Mpi::World(), expected)));
      }
    }
  }
}

TEST_CASE("SpaceOperator named Drude matches canonical pole-residue action",
          "[materialoperator][Serial]")
{
  auto MakeMesh = []
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
    auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
    return mesh;
  };

  constexpr double fp = 1.0, fg = 0.1;
  const config::MaterialData named_material(
      {{"Attributes", {1}},
       {"Permittivity",
        {{"HighFrequencyLimit", 2.08},
         {"Terms",
          {{{"Type", "Drude"}, {"PlasmaFrequency", fp}, {"CollisionFrequency", fg}}}}}}});
  constexpr double wp = 2.0 * std::numbers::pi * 1.0e9 * fp;
  constexpr double gamma = 2.0 * std::numbers::pi * 1.0e9 * fg;
  config::MaterialData canonical_material;
  canonical_material.attributes = {1};
  canonical_material.epsilon_r = config::SymmetricMatrixData<3>(2.08);
  canonical_material.permittivity_terms = {
      config::PermittivityPoleData{{0.0, 0.0}, {wp * wp / gamma, 0.0}},
      config::PermittivityPoleData{{-gamma, 0.0}, {-wp * wp / gamma, 0.0}}};

  config::DomainData named_domains, canonical_domains;
  named_domains.materials = {named_material};
  canonical_domains.materials = {canonical_material};
  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  config::BoundaryData boundaries;
  Units units(1.0, 1.0);
  BilinearForm::pa_order_threshold = 1;
  auto named_mesh = MakeMesh();
  auto canonical_mesh = MakeMesh();
  SpaceOperator named(solver, named_domains, boundaries, ProblemType::DRIVEN, units,
                      named_mesh);
  SpaceOperator canonical(solver, canonical_domains, boundaries, ProblemType::DRIVEN, units,
                          canonical_mesh);

  auto C_named = named.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto C_canonical = canonical.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  const double omega = 2.0 * std::numbers::pi * 1.0e9 * 2.5;
  auto A2_named = named.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
  auto A2_canonical =
      canonical.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
  REQUIRE(C_named);
  REQUIRE(C_canonical);
  REQUIRE(A2_named);
  REQUIRE(A2_canonical);

  ComplexVector x(C_named->Width()), named_y(C_named->Height()),
      canonical_y(C_named->Height());
  x.UseDevice(true);
  named_y.UseDevice(true);
  canonical_y.UseDevice(true);
  linalg::SetRandom(Mpi::World(), x);
  auto CheckSameAction =
      [&](const ComplexOperator &named_op, const ComplexOperator &canonical_op)
  {
    named_op.Mult(x, named_y);
    canonical_op.Mult(x, canonical_y);
    named_y.Add(-1.0, canonical_y);
    CHECK(linalg::Norml2(Mpi::World(), named_y) <
          1.0e-12 * std::max(1.0, linalg::Norml2(Mpi::World(), canonical_y)));
  };
  CheckSameAction(*C_named, *C_canonical);
  CheckSameAction(*A2_named, *A2_canonical);
}

TEST_CASE("SpaceOperator zero permittivity poles are ordinary conductivity",
          "[materialoperator][Serial]")
{
  auto MakeMesh = []
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
    auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
    return mesh;
  };

  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);

  config::MaterialData pole_material;
  pole_material.attributes = {1};
  pole_material.epsilon_r = config::SymmetricMatrixData<3>(2.0);
  pole_material.sigma = config::SymmetricMatrixData<3>(1.0);
  pole_material.permittivity_terms.push_back(
      config::PermittivityPoleData{{0.0, 0.0}, {3.0, 0.0}});
  config::DomainData pole_domains;
  pole_domains.materials = {pole_material};

  auto conductivity_material = pole_material;
  conductivity_material.permittivity_terms.clear();
  conductivity_material.sigma = config::SymmetricMatrixData<3>(4.0);
  config::DomainData conductivity_domains;
  conductivity_domains.materials = {conductivity_material};

  config::BoundaryData boundaries;
  Units units(1.0, 1.0);
  BilinearForm::pa_order_threshold = 1;
  auto pole_mesh = MakeMesh();
  auto conductivity_mesh = MakeMesh();
  SpaceOperator pole(solver, pole_domains, boundaries, ProblemType::DRIVEN, units,
                     pole_mesh);
  SpaceOperator conductivity(solver, conductivity_domains, boundaries, ProblemType::DRIVEN,
                             units, conductivity_mesh);

  const auto &mat = pole.GetMaterialOp();
  CHECK(mat.HasFrequencyDependentPermittivity());
  CHECK_FALSE(mat.HasFrequencyDependentPermittivityA2(0));
  CHECK_FALSE(mat.HasFrequencyDependentPermittivityA2());
  CHECK(mat.HasConductivity());
  CHECK(mat.GetConductivity(1)(0, 0) == Approx(4.0));
  CHECK_FALSE(pole.GetExtraSystemMatrix<ComplexOperator>(1.0, Operator::DIAG_ZERO));

  auto C = pole.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto C_ref = conductivity.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  REQUIRE(C);
  REQUIRE(C_ref);
  ComplexVector x(C->Width()), y(C->Height()), expected(C->Height());
  x.UseDevice(true);
  y.UseDevice(true);
  expected.UseDevice(true);
  linalg::SetRandom(Mpi::World(), x);
  C->Mult(x, y);
  C_ref->Mult(x, expected);
  y.Add(-1.0, expected);
  CHECK(linalg::Norml2(Mpi::World(), y) <
        1.0e-12 * std::max(1.0, linalg::Norml2(Mpi::World(), expected)));
}

TEST_CASE("SpaceOperator does not evaluate dispersive materials without mesh support",
          "[materialoperator][Serial]")
{
  // Attribute 2 is not on the mesh. Its undamped pole at s = i must not be evaluated when
  // assembling the system or preconditioner at that frequency.
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));

  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);

  config::MaterialData material, absent_material;
  material.attributes = {1};
  absent_material.attributes = {2};
  absent_material.permittivity_terms.push_back(
      config::PermittivityPoleData{{0.0, 1.0}, {0.0, -0.5}});
  config::DomainData domains;
  domains.materials = {material, absent_material};
  config::BoundaryData boundaries;
  Units units(1.0, 1.0);
  SpaceOperator space_op(solver, domains, boundaries, ProblemType::DRIVEN, units, mesh);
  REQUIRE_FALSE(space_op.GetMaterialOp().HasFrequencyDependentPermittivitySupport(1));
  // The configured model on no element leaves the constant-material route (for example,
  // the divergence-free projection of the eigenmode solver) unchanged.
  CHECK_FALSE(space_op.GetMaterialOp().HasFrequencyDependentPermittivity());
  CHECK_FALSE(space_op.GetMaterialOp().HasFrequencyDependentPermittivityModel(1));

  const double omega = 1.0;  // s = iω at the pole
  CHECK_NOTHROW(space_op.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO));
  CHECK_NOTHROW(space_op.GetPreconditionerMatrix<ComplexOperator>(
      std::complex<double>(1.0, 0.0), std::complex<double>(0.0, omega),
      std::complex<double>(-omega * omega, 0.0), std::complex<double>(omega, 0.0)));
  CHECK_NOTHROW(
      space_op.GetPreconditionerMatrix<Operator>(1.0, omega, -omega * omega, omega));
}

TEST_CASE("SpaceOperator dispersive mass action across partitioned material support",
          "[materialoperator][Parallel]")
{
  const MPI_Comm comm = Mpi::World();
  auto MakeMesh = [comm] { return MakePartitionedSupportMesh(comm); };

  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  solver.linear.pc_mat_real = false;
  solver.linear.pc_mat_shifted = 0;
  test::IntegrationSettingsGuard settings_guard(solver);
  BilinearForm::pa_order_threshold = 1;  // Exercise the partially assembled cache path.

  config::MaterialData material1;
  material1.attributes = {1};
  material1.epsilon_r = config::SymmetricMatrixData<3>(1.0);
  config::MaterialData material2;
  material2.attributes = {2};
  material2.epsilon_r = config::SymmetricMatrixData<3>(1.0);
  material2.permittivity_terms.push_back(
      config::PermittivityPoleData{{-2.0, 0.0}, {3.0, 0.0}});
  config::DomainData dispersive_domains;
  dispersive_domains.materials = {material1, material2};

  auto reference_material2 = material2;
  reference_material2.permittivity_terms.clear();
  config::DomainData reference_domains;
  reference_domains.materials = {material1, reference_material2};
  auto doubled_material2 = reference_material2;
  doubled_material2.epsilon_r = config::SymmetricMatrixData<3>(2.0);
  config::DomainData doubled_domains;
  doubled_domains.materials = {material1, doubled_material2};

  config::BoundaryData boundaries;
  Units units(1.0, 1.0);
  auto dispersive_mesh = MakeMesh();
  auto reference_mesh = MakeMesh();
  auto doubled_mesh = MakeMesh();
  SpaceOperator dispersive(solver, dispersive_domains, boundaries, ProblemType::DRIVEN,
                           units, dispersive_mesh);
  SpaceOperator reference(solver, reference_domains, boundaries, ProblemType::DRIVEN, units,
                          reference_mesh);
  SpaceOperator doubled(solver, doubled_domains, boundaries, ProblemType::DRIVEN, units,
                        doubled_mesh);
  CHECK((dispersive.GetMaterialOp().GetCeedAttributes(std::vector<int>{2}).Size() > 0) ==
        (Mpi::Rank(comm) == 0));
  CHECK(dispersive.GetMaterialOp().HasFrequencyDependentPermittivitySupport(1));
  // Also on the processes without the material: the route is the same on every process.
  CHECK(dispersive.GetMaterialOp().HasFrequencyDependentPermittivity());
  CHECK_FALSE(reference.GetMaterialOp().HasFrequencyDependentPermittivity());

  auto K = dispersive.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto C = dispersive.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto M = dispersive.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  const std::complex<double> omega{1.3, -0.4};
  auto A2 = dispersive.GetExtraSystemMatrix(omega, Operator::DIAG_ZERO);
  auto K_ref = reference.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto M_ref = reference.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  auto M_doubled = doubled.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  REQUIRE(K);
  CHECK_FALSE(C);
  REQUIRE(M);
  REQUIRE(A2);
  REQUIRE(K_ref);
  REQUIRE(M_ref);
  REQUIRE(M_doubled);

  ComplexVector x(K->Width()), y(K->Height()), expected(K->Height()), tmp(K->Height()),
      B2x(K->Height());
  x.UseDevice(true);
  y.UseDevice(true);
  expected.UseDevice(true);
  tmp.UseDevice(true);
  B2x.UseDevice(true);
  linalg::SetRandom(comm, x);

  auto ApplyB2 = [&]
  {
    M_doubled->Mult(x, B2x);
    M_ref->Mult(x, tmp);
    B2x.Add(-1.0, tmp);
  };
  auto CheckAction = [&](const ComplexOperator &op, std::complex<double> coeff,
                         const ComplexOperator *base = nullptr)
  {
    ApplyB2();
    expected = B2x;
    expected *= coeff;
    if (base)
    {
      base->Mult(x, tmp);
      expected += tmp;
    }
    op.Mult(x, y);
    y.Add(-1.0, expected);
    CHECK(linalg::Norml2(comm, y) <
          1.0e-11 * std::max(1.0, linalg::Norml2(comm, expected)));
  };

  const auto &mat = dispersive.GetMaterialOp();
  const std::complex<double> s = std::complex<double>(0.0, 1.0) * omega;
  CheckAction(*K, 0.0, K_ref.get());
  M_ref->Mult(x, expected);
  M->Mult(x, y);
  y.Add(-1.0, expected);
  CHECK(linalg::Norml2(comm, y) < 1.0e-11 * std::max(1.0, linalg::Norml2(comm, expected)));
  CheckAction(*A2, mat.EvaluateFrequencyDependentPermittivityA2(1, s));

  auto system = dispersive.GetSystemMatrix(std::complex<double>{1.0}, s, s * s, K.get(),
                                           C.get(), M.get(), A2.get());
  auto pc = dispersive.GetPreconditionerMatrix<ComplexOperator>(std::complex<double>{1.0},
                                                                s, s * s, omega);
  const auto *mg = dynamic_cast<const BaseMultigridOperator<ComplexOperator> *>(pc.get());
  REQUIRE(mg);
  system->Mult(x, expected);
  mg->GetFinestOperator().Mult(x, y);
  y.Add(-1.0, expected);
  CHECK(linalg::Norml2(comm, y) < 1.0e-11 * std::max(1.0, linalg::Norml2(comm, expected)));
}

TEST_CASE("SpaceOperator dispersive material forms on part of the mesh",
          "[materialoperator][Serial][Parallel]")
{
  // A dispersive material with no loss tangent or conductivity, on part of the mesh: its
  // support on the first process, none on the others.
  const MPI_Comm comm = Mpi::World();
  auto mesh = MakePartitionedSupportMesh(comm);
  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  BilinearForm::pa_order_threshold = 1;
  config::MaterialData vacuum, dispersive;
  vacuum.attributes = {1};
  dispersive.attributes = {2};
  dispersive.permittivity_terms.push_back(config::DebyeData{1.5, 0.5});
  config::DomainData domains;
  domains.materials = {vacuum, dispersive};
  config::BoundaryData boundaries;
  Units units(1.0, 1.0);
  SpaceOperator space_op(solver, domains, boundaries, ProblemType::DRIVEN, units, mesh);
  const auto &mat_op = space_op.GetMaterialOp();
  REQUIRE(mat_op.HasFrequencyDependentPermittivitySupport(1));
  REQUIRE_FALSE(mat_op.HasLossTangent());
  REQUIRE_FALSE(mat_op.HasConductivity());
  const auto material_attr = mat_op.GetCeedAttributes(std::vector<int>{2});
  REQUIRE((material_attr.Size() > 0) == (Mpi::Rank(comm) == 0));

  // The shared lossy element set is the local support of the material.
  CHECK(mesh.back()->GetCeedActiveAttributes(false) ==
        std::vector<int>(material_attr.begin(), material_attr.end()));

  // The partially assembled unit mass B_m of the material is assembled on its elements
  // only, with the action of the mass assembled on all elements.
  int num_material_elem = 0;
  for (int i = 0; i < mesh.back()->GetNE(); i++)
  {
    num_material_elem += (mesh.back()->Get().GetAttribute(i) == 2);
  }
  auto B = space_op.GetFrequencyDependentPermittivityMassMatrix(1, Operator::DIAG_ZERO);
  REQUIRE(B);
  const auto *B_m = dynamic_cast<const ComplexParOperator &>(*B).LocalOperator().Imag();
  REQUIRE(B_m);
  CHECK(NumCeedOperatorElements(*B_m) == num_material_elem);
  MaterialPropertyCoefficient f(mat_op.MaxCeedAttribute());
  BilinearForm a(space_op.GetNDSpace());
  if (material_attr.Size() > 0)
  {
    f.AddMaterialProperty(material_attr, 1.0);
    a.AddDomainIntegrator<VectorFEMassIntegrator>(f);
  }
  auto B_all = a.PartialAssemble();
  Vector x(B_m->Width()), y(B_m->Height()), y_all(B_m->Height());
  x.UseDevice(true);
  y.UseDevice(true);
  y_all.UseDevice(true);
  x.Randomize(1);
  B_m->Mult(x, y);
  B_all->Mult(x, y_all);
  y.Add(-1.0, y_all);
  CHECK(linalg::Norml2(comm, y) <= 1.0e-14 * linalg::Norml2(comm, y_all));

  // Fully assembled (the order is below PartialAssemblyOrder), B_m stores no explicit zeros
  // of the elements outside the material: no entry in the rows of their degrees of freedom.
  // The action is the same. The mesh and its spaces are built the same, so the vectors are
  // as above.
  BilinearForm::pa_order_threshold = 2;
  auto mesh_full = MakePartitionedSupportMesh(comm);
  SpaceOperator space_op_full(solver, domains, boundaries, ProblemType::DRIVEN, units,
                              mesh_full);
  auto B_full =
      space_op_full.GetFrequencyDependentPermittivityMassMatrix(1, Operator::DIAG_ZERO);
  REQUIRE(B_full);
  const auto *B_m_full = dynamic_cast<const hypre::HypreCSRMatrix *>(
      dynamic_cast<const ComplexParOperator &>(*B_full).LocalOperator().Imag());
  REQUIRE(B_m_full);
  REQUIRE(B_m_full->Height() == B_m->Height());
  std::vector<bool> material_dof(B_m_full->Height(), false);
  mfem::Array<int> dofs;
  mfem::DofTransformation dof_trans;
  for (int i = 0; i < mesh_full.back()->GetNE(); i++)
  {
    if (mesh_full.back()->Get().GetAttribute(i) == 2)
    {
      space_op_full.GetNDSpace().Get().GetElementVDofs(i, dofs, dof_trans);
      for (auto dof : dofs)
      {
        material_dof[(dof >= 0) ? dof : -1 - dof] = true;
      }
    }
  }
  int outside_entries = 0;
  for (int i = 0; i < B_m_full->Height(); i++)
  {
    outside_entries += material_dof[i] ? 0 : B_m_full->GetI()[i + 1] - B_m_full->GetI()[i];
  }
  CHECK(outside_entries == 0);
  CHECK((B_m_full->NNZ() > 0) == (num_material_elem > 0));
  B_m_full->Mult(x, y);
  y.Add(-1.0, y_all);
  CHECK(linalg::Norml2(comm, y) <= 1.0e-12 * linalg::Norml2(comm, y_all));
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "Domain postprocessing shares the dispersive unit masses",
                 "[materialoperator][postoperator][Serial][Parallel]")
{
  // The domain energy postprocessing of a SpaceOperator borrows the unit mass B_m of a
  // dispersive material on part of the mesh, for the entire domain and for each energy
  // domain which contains the material, rather than assembling it again. Without B_m, the
  // form is assembled on the material elements only.
  const MPI_Comm comm = Mpi::World();
  auto mesh = MakePartitionedSupportMesh(comm);
  config::ProblemData problem;
  problem.type = ProblemType::EIGENMODE;
  problem.output = temp_dir.string();
  problem.output_formats.paraview = false;
  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  BilinearForm::pa_order_threshold = 1;
  config::MaterialData vacuum, dispersive;
  vacuum.attributes = {1};
  dispersive.attributes = {2};
  dispersive.permittivity_terms.push_back(config::DebyeData{1.5, 0.5});
  config::DomainData domains;
  domains.materials = {vacuum, dispersive};
  domains.postpro.energy[1].attributes = {2};
  domains.postpro.energy[2].attributes = {1, 2};
  config::BoundaryData boundaries;
  Units units(1.0, 1.0);
  SpaceOperator space_op(solver, domains, boundaries, ProblemType::EIGENMODE, units, mesh);
  PostOperator<ProblemType::EIGENMODE> post_op(problem, solver, domains, boundaries, units,
                                               space_op);
  auto B = space_op.GetFrequencyDependentPermittivityMassMatrix(1, Operator::DIAG_ZERO);
  REQUIRE(B);
  const auto *B_m = dynamic_cast<const ComplexParOperator &>(*B).LocalOperator().Imag();
  REQUIRE(B_m);
  const auto &dom_post_op = post_op.GetDomainPostOp();
  REQUIRE(dom_post_op.M_elec_fd.size() == 1);
  CHECK(dom_post_op.M_elec_fd[0].first == 1);
  CHECK(&*dom_post_op.M_elec_fd[0].second == B_m);
  for (int idx : {1, 2})
  {
    const auto &forms = dom_post_op.M_elec_fd_i.at(idx);
    REQUIRE(forms.size() == 1);
    CHECK(&*forms[0].second == B_m);
  }

  int num_material_elem = 0;
  for (int i = 0; i < mesh.back()->GetNE(); i++)
  {
    num_material_elem += (mesh.back()->Get().GetAttribute(i) == 2);
  }
  DomainPostOperator own_post_op(domains.postpro, space_op.GetMaterialOp(),
                                 space_op.GetNDSpace(), space_op.GetCurlSpace());
  REQUIRE(own_post_op.M_elec_fd.size() == 1);
  CHECK(&*own_post_op.M_elec_fd[0].second != B_m);
  CHECK(NumCeedOperatorElements(*own_post_op.M_elec_fd[0].second) == num_material_elem);
}

TEST_CASE("Flux recovery of a dispersive material on part of the mesh",
          "[materialoperator][errorestimator][Serial][Parallel]")
{
  // The recovered flux term of a dispersive material on part of the mesh (a weighted flux
  // of GradFluxErrorEstimator) depends on the field in the material only, also on a process
  // which has none of the material. The term is the difference of the recoveries with its
  // weight 1 and 0, and it is the same for two fields which differ outside the material.
  const MPI_Comm comm = Mpi::World();
  auto mesh = MakePartitionedSupportMesh(comm);
  config::SolverData solver;
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  BilinearForm::pa_order_threshold = 1;
  config::MaterialData vacuum, dispersive;
  vacuum.attributes = {1};
  dispersive.attributes = {2};
  dispersive.permittivity_terms.push_back(config::DebyeData{1.5, 0.5});
  config::DomainData domains;
  domains.materials = {vacuum, dispersive};
  config::BoundaryData boundaries;
  Units units(1.0, 1.0);
  SpaceOperator space_op(solver, domains, boundaries, ProblemType::DRIVEN, units, mesh);
  const auto &mat_op = space_op.GetMaterialOp();
  const auto &nd_fespace = space_op.GetNDSpace();
  const auto material_attr = mat_op.GetCeedAttributes(std::vector<int>{2});
  std::vector<MaterialPropertyCoefficient> coeff_k;
  auto &f = coeff_k.emplace_back(mat_op.MaxCeedAttribute());
  if (material_attr.Size() > 0)
  {
    f.AddMaterialProperty(material_attr, 1.0);
  }
  FluxProjector<ComplexVector> projector(
      MaterialPropertyCoefficient(mat_op.GetAttributeToMaterial(),
                                  mat_op.GetPermittivityReal()),
      space_op.GetRTSpaces(), nd_fespace, 1.0e-12, 1000, 0, false, coeff_k);

  std::vector<bool> material_dof(nd_fespace.GetVSize(), false);
  mfem::Array<int> dofs;
  mfem::DofTransformation dof_trans;
  for (int i = 0; i < mesh.back()->GetNE(); i++)
  {
    if (mesh.back()->Get().GetAttribute(i) == 2)
    {
      nd_fespace.Get().GetElementVDofs(i, dofs, dof_trans);
      for (auto dof : dofs)
      {
        material_dof[(dof >= 0) ? dof : -1 - dof] = true;
      }
    }
  }
  ComplexVector x(nd_fespace.GetTrueVSize()), x_out(nd_fespace.GetTrueVSize());
  linalg::SetRandom(comm, x);
  x_out = x;
  int num_outside = 0;
  for (int i = 0; i < nd_fespace.GetVSize(); i++)
  {
    const int tdof = nd_fespace.Get().GetLocalTDofNumber(i);
    if (!material_dof[i] && tdof >= 0)
    {
      x_out.Real()(tdof) = -2.0 * x.Real()(tdof) + 0.5;
      x_out.Imag()(tdof) = 3.0 * x.Imag()(tdof) - 0.25;
      num_outside++;
    }
  }
  Mpi::GlobalSum(1, &num_outside, comm);
  REQUIRE(num_outside > 0);
  auto Term = [&](const ComplexVector &v)
  {
    ComplexVector y(space_op.GetRTSpace().GetTrueVSize()),
        y0(space_op.GetRTSpace().GetTrueVSize());
    projector.Mult(v, y, {1.0});
    projector.Mult(v, y0, {0.0});
    y -= y0;
    return y;
  };
  const auto y = Term(x);
  auto y_out = Term(x_out);
  const double norm = linalg::Norml2(comm, y);
  REQUIRE(norm > 0.0);
  y_out -= y;
  CHECK(linalg::Norml2(comm, y_out) <= 1.0e-9 * norm);
}

TEST_CASE("MaterialOperator anisotropic wave-number bound", "[materialoperator][Serial]")
{
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));

  config::MaterialData material;
  material.attributes = {1};
  material.mu_r.s = {4.0, 1.0, 1.0};
  material.epsilon_r.s = {1.0, 4.0, 1.0};

  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);

  // Same-axis products max(mu_i * epsilon_i) are only 4, but a wave polarized with E
  // along y and H along x samples mu_x * epsilon_y = 16.
  CHECK(mat_op.GetMaxMuEpsilon() == Approx(16.0));
}

TEST_CASE("MaterialOperator wave-number bound is global", "[materialoperator][Parallel]")
{
  // The boundary-mode shift target, and with it the mode ranking, derives from this bound,
  // so every rank must see the same value. A rank-local bound made wave-port results
  // depend on the partition (awslabs/palace#565).
  MPI_Comm comm = Mpi::World();
  REQUIRE(Mpi::Size(comm) >= 2);

  // A row of four elements with the dielectric at one end. Rank 1 owns the two elements at
  // the other end, whose shared-face neighbor is vacuum, so the dielectric is not among its
  // local or ghost attributes. Any further ranks own no elements.
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(4, 1, 1, mfem::Element::HEXAHEDRON, 4.0, 1.0, 1.0));
  for (int i = 0; i < serial_mesh->GetNE(); i++)
  {
    serial_mesh->SetAttribute(i, (i == 0) ? 2 : 1);
  }
  serial_mesh->SetAttributes();
  int partitioning[4] = {0, 0, 1, 1};
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh, partitioning);
  Mesh palace_mesh(std::move(par_mesh));

  config::MaterialData vacuum, dielectric;
  vacuum.attributes = {1};
  dielectric.attributes = {2};
  dielectric.epsilon_r.s = {9.0, 9.0, 9.0};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({vacuum, dielectric}, periodic, ProblemType::DRIVEN, palace_mesh);
  // Reduce so that rank 0, the only rank that prints, also reports a mismatch elsewhere.
  double bound_min = mat_op.GetMaxMuEpsilon(), bound_max = bound_min;
  Mpi::GlobalMin(1, &bound_min, comm);
  Mpi::GlobalMax(1, &bound_max, comm);
  CHECK(bound_min == Approx(9.0));
  CHECK(bound_max == Approx(9.0));
}

TEST_CASE("MaterialOperator static limit of dispersive materials",
          "[materialoperator][Serial]")
{
  // Electrostatics uses ε(0) = ε∞ + χ(0): Δε for a Debye term, Δε for a Lorentz pair, and
  // Strength log(ω_hi/ω_lo) for Djordjevic-Sarkar. A pole at zero (Drude) has no finite
  // static permittivity and is rejected. Magnetostatics ignores the permittivity.
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));
  config::PeriodicBoundaryData periodic;

  const double eps_inf = 2.0, tau = 0.5, w0 = 3.0, gamma = 0.2;
  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {eps_inf, eps_inf, eps_inf};
  material.permittivity_terms.push_back(
      config::PermittivityPoleData{-1.0 / tau, 1.5 / tau});  // Debye, Δε = 1.5
  {
    // Lorentz with Δε = 0.7, as r/(s - p) + conj with p the upper root of s² + γs + ω₀²
    const std::complex<double> p(-0.5 * gamma, std::sqrt(w0 * w0 - 0.25 * gamma * gamma));
    material.permittivity_terms.push_back(
        config::PermittivityPoleData{p, 0.7 * w0 * w0 / (p - std::conj(p))});
  }
  material.permittivity_terms.push_back(config::DjordjevicSarkarData{0.1, 1.0e-3, 1.0e3});
  const double eps0 = eps_inf + 1.5 + 0.7 + 0.1 * std::log(1.0e6);
  CHECK(material.StaticPermittivity() == Approx(eps0));

  MaterialOperator electrostatic({material}, periodic, ProblemType::ELECTROSTATIC,
                                 palace_mesh);
  CHECK_FALSE(electrostatic.HasFrequencyDependentPermittivity());
  CHECK(electrostatic.GetPermittivityReal()(0, 0, 0) == Approx(eps0));
  MaterialOperator magnetostatic({material}, periodic, ProblemType::MAGNETOSTATIC,
                                 palace_mesh);
  CHECK_FALSE(magnetostatic.HasFrequencyDependentPermittivity());

  config::MaterialData drude;
  drude.attributes = {1};
  drude.permittivity_terms = {config::PermittivityPoleData{0.0, 1.0},
                              config::PermittivityPoleData{-0.1, -1.0}};
  CHECK_THROWS_WITH(
      MaterialOperator({drude}, periodic, ProblemType::ELECTROSTATIC, palace_mesh),
      Catch::Matchers::ContainsSubstring("finite static material permittivity"));
}

TEST_CASE("MaterialOperator dispersive wave-number bound", "[materialoperator][Serial]")
{
  // A Debye term χ(s) = Δε/(1 + sτ) raises Re ε above ε∞ to ε∞ + Δε/(1 + ω²τ²), which
  // bounds the wave number of a port mode in the material at ω.
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON));
  auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
  Mesh palace_mesh(std::move(par_mesh));

  const double eps_inf = 2.0, delta = 3.0, tau = 0.5;
  config::MaterialData material;
  material.attributes = {1};
  material.mu_r.s = {2.0, 2.0, 2.0};
  material.epsilon_r.s = {eps_inf, eps_inf, eps_inf};
  material.permittivity_terms.push_back(
      config::PermittivityPoleData{-1.0 / tau, delta / tau});
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);

  CHECK(mat_op.GetMaxMuEpsilon() == Approx(2.0 * eps_inf));
  for (double omega : {0.1, 1.0, 10.0})
  {
    CAPTURE(omega);
    CHECK(mat_op.GetFrequencyDependentMaxMuEpsilon(omega) ==
          Approx(2.0 * (eps_inf + delta / (1.0 + omega * omega * tau * tau))));
  }
}

TEST_CASE("Absorbing boundaries next to dispersive materials",
          "[materialoperator][Serial][Parallel]")
{
  // Two elements along x: a Lorentz medium at x < 1 and vacuum at x > 1, with absorbing
  // faces at x = 0 (attribute 5 in 3D, 4 in 2D, next to the medium) and x = 2 (attribute 3
  // in 3D, 2 in 2D). At each frequency the medium is the constant ε(ω), whose absorbing
  // boundary condition uses √(ε(ω)/μ) and c(ω), so the two give the same system
  // K + iωC − ω²M + A2(ω), in 3D and in 2D: without damping, or with Im ε(ω) as a loss
  // tangent or as a conductivity. The first-order term next to the constant material is in
  // the damping matrix, but with the conductivity.
  const int dim = GENERATE(3, 2);
  enum class Loss
  {
    NONE,
    LOSS_TANGENT,
    CONDUCTIVITY
  };
  const auto loss = GENERATE(Loss::NONE, Loss::LOSS_TANGENT, Loss::CONDUCTIVITY);
  CAPTURE(dim, static_cast<int>(loss));
  auto MakeMesh = [dim]
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        (dim == 3)
            ? mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON, 2.0, 1.0, 1.0)
            : mfem::Mesh::MakeCartesian2D(2, 1, mfem::Element::QUADRILATERAL, false, 2.0,
                                          1.0));
    for (int i = 0; i < serial_mesh->GetNE(); i++)
    {
      mfem::Vector center;
      serial_mesh->GetElementCenter(i, center);
      serial_mesh->SetAttribute(i, center(0) < 1.0 ? 1 : 2);
    }
    serial_mesh->SetAttributes();
    auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
    return mesh;
  };
  config::SolverData solver;
  solver.order = 2;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  Units units(1.0, 1.0);

  const double eps_inf = 2.0, w0 = 3.0, delta = 0.7, omega = 1.3;
  const double gamma = (loss == Loss::NONE) ? 0.0 : 1.5;
  config::MaterialData dispersive, vacuum;
  dispersive.attributes = {1};
  dispersive.epsilon_r.s = {eps_inf, eps_inf, eps_inf};
  dispersive.permittivity_terms.push_back(
      config::LorentzData{delta, w0, gamma});  // Δε ω₀²/(s² + γ s + ω₀²)
  vacuum.attributes = {2};
  config::MaterialData constant = dispersive;
  constant.permittivity_terms.clear();
  const std::complex<double> eps =
      eps_inf +
      delta * w0 * w0 / std::complex<double>(w0 * w0 - omega * omega, gamma * omega);
  constant.epsilon_r.s.fill(eps.real());
  if (loss == Loss::LOSS_TANGENT)
  {
    constant.tandelta.s.fill(-eps.imag() / eps.real());
  }
  else if (loss == Loss::CONDUCTIVITY)
  {
    constant.sigma.s.fill(-omega * eps.imag());
  }

  // The second-order boundary curl-curl integrator does not support 2D meshes.
  for (int order : (dim == 3) ? std::vector<int>{1, 2} : std::vector<int>{1})
  {
    CAPTURE(order);
    config::BoundaryData boundaries;
    boundaries.farfield.attributes =
        (dim == 3) ? std::vector<int>{3, 5} : std::vector<int>{2, 4};
    boundaries.farfield.order = order;
    auto Apply =
        [&](const config::MaterialData &material, const ComplexVector &x, ComplexVector &y)
    {
      config::DomainData domains;
      domains.materials = {material, vacuum};
      auto mesh = MakeMesh();
      SpaceOperator space_op(solver, domains, boundaries, ProblemType::DRIVEN, units, mesh);
      const bool dispersive_op = material.HasFrequencyDependentPermittivity();
      const auto &farfield_op = space_op.GetSurfaceTerms().GetFarfieldOp();
      CHECK(farfield_op.NumDispersiveMaterials() ==
            (dispersive_op || loss != Loss::NONE ? 1 : 0));
      CHECK(farfield_op.NumDispersiveDampingTerms() ==
            (dispersive_op || loss == Loss::CONDUCTIVITY ? 1 : 0));
      if (dispersive_op)
      {
        CHECK(std::abs(space_op.GetMaterialOp().EvaluateFrequencyDependentPermittivity(
                           0, {0.0, omega}) -
                       eps) <= 1.0e-12 * std::abs(eps));
      }
      auto K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ZERO);
      auto C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
      auto M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
      auto A2 = space_op.GetExtraSystemMatrix<ComplexOperator>(omega, Operator::DIAG_ZERO);
      ComplexVector t(x.Size());
      t.UseDevice(true);
      y = 0.0;
      for (auto [op, a] : {std::pair{K.get(), std::complex<double>(1.0, 0.0)},
                           std::pair{C.get(), std::complex<double>(0.0, omega)},
                           std::pair{M.get(), std::complex<double>(-omega * omega, 0.0)},
                           std::pair{A2.get(), std::complex<double>(1.0, 0.0)}})
      {
        if (op)
        {
          op->Mult(x, t);
          y.Add(a, t);
        }
      }
    };
    std::unique_ptr<ComplexVector> x;
    {
      config::DomainData domains;
      domains.materials = {constant, vacuum};
      auto mesh = MakeMesh();
      SpaceOperator space_op(solver, domains, boundaries, ProblemType::DRIVEN, units, mesh);
      x = std::make_unique<ComplexVector>(space_op.GetNDSpace().GetTrueVSize());
      x->UseDevice(true);
      linalg::SetRandom(Mpi::World(), *x);
    }
    ComplexVector y_dispersive(x->Size()), y_constant(x->Size());
    y_dispersive.UseDevice(true);
    y_constant.UseDevice(true);
    Apply(dispersive, *x, y_dispersive);
    Apply(constant, *x, y_constant);
    const double norm = linalg::Norml2(Mpi::World(), y_constant);
    y_dispersive -= y_constant;
    CHECK(linalg::Norml2(Mpi::World(), y_dispersive) <= 1.0e-12 * norm);
  }
}

TEST_CASE("Second-order absorbing boundary pole terms",
          "[materialoperator][Serial][Parallel]")
{
  // The pole terms g(λ)·M which the NLEPS HYBRID seed freezes must be the whole
  // second-order absorbing boundary term of A2(λ), next to a damped Lorentz medium (face
  // x = 0) and next to vacuum (face x = 2): A2 with the second-order condition, less A2
  // with the first-order one, at complex ω. Dropping the terms next to the medium, or
  // using the law -0.5/λ of a constant material there, fails.
  auto MakeMesh = []
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON, 2.0, 1.0, 1.0));
    for (int i = 0; i < serial_mesh->GetNE(); i++)
    {
      mfem::Vector center;
      serial_mesh->GetElementCenter(i, center);
      serial_mesh->SetAttribute(i, center(0) < 1.0 ? 1 : 2);
    }
    serial_mesh->SetAttributes();
    auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
    return mesh;
  };
  config::SolverData solver;
  solver.order = 2;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  Units units(1.0, 1.0);
  config::MaterialData dispersive, vacuum;
  dispersive.attributes = {1};
  dispersive.epsilon_r.s = {2.0, 2.0, 2.0};
  dispersive.permittivity_terms.push_back(config::LorentzData{0.7, 3.0, 0.4});
  vacuum.attributes = {2};
  config::DomainData domains;
  domains.materials = {dispersive, vacuum};

  const std::complex<double> omega(1.3, 0.2),
      lambda = std::complex<double>(0.0, 1.0) * omega;
  std::list<std::vector<std::unique_ptr<Mesh>>> meshes;
  auto Operators = [&](int order)
  {
    config::BoundaryData boundaries;
    boundaries.farfield.attributes = {3, 5};
    boundaries.farfield.order = order;
    // The operator references the mesh, which must outlive it.
    auto &mesh = meshes.emplace_back(MakeMesh());
    return std::make_unique<SpaceOperator>(solver, domains, boundaries,
                                           ProblemType::EIGENMODE, units, mesh);
  };
  auto first = Operators(1), second = Operators(2);
  CHECK(first->GetFarfieldPoleTerms(Operator::DIAG_ZERO).empty());
  auto terms = second->GetFarfieldPoleTerms(Operator::DIAG_ZERO);
  REQUIRE(terms.size() == 2);

  ComplexVector x(second->GetNDSpace().GetTrueVSize()), y(x.Size()), z(x.Size()),
      t(x.Size());
  for (auto *v : {&x, &y, &z, &t})
  {
    v->UseDevice(true);
  }
  linalg::SetRandom(Mpi::World(), x);
  second->GetExtraSystemMatrix(omega, Operator::DIAG_ZERO)->Mult(x, y);
  first->GetExtraSystemMatrix(omega, Operator::DIAG_ZERO)->AddMult(x, y, -1.0);
  z = 0.0;
  for (const auto &[M, g] : terms)
  {
    M->Mult(x, t);
    z.Add(g(lambda), t);
  }
  const double norm = linalg::Norml2(Mpi::World(), y);
  REQUIRE(norm > 0.0);
  z -= y;
  CHECK(linalg::Norml2(Mpi::World(), z) <= 1.0e-12 * norm);

  // The HYBRID seed pencil with the terms frozen at the target, as the eigenmode solver
  // builds it: away from the interpolation nodes, it is the interpolant of A2 with the
  // first-order condition plus the pole terms at the target, at any λ.
  const double target = 1.0, target_max = 2.0;
  auto Seed = [&](SpaceOperator &space_op, bool freeze)
  {
    auto interp = std::make_unique<NewtonInterpolationOperator>(
        [&space_op](std::complex<double> l)
        {
          return space_op.GetExtraSystemMatrix(l / std::complex<double>(0.0, 1.0),
                                               Operator::DIAG_ZERO);
        },
        static_cast<int>(x.Size()));
    interp->Interpolate(std::complex<double>(0.0, target),
                        std::complex<double>(0.0, target_max));
    for (auto &[M, g] : freeze ? space_op.GetFarfieldPoleTerms(Operator::DIAG_ZERO)
                               : std::vector<SpaceOperator::FarfieldPoleTerm>{})
    {
      interp->AddFrozenPole(std::move(M), g, std::complex<double>(0.0, target));
    }
    return interp;
  };
  auto ApplySeed = [&](const NewtonInterpolationOperator &interp, std::complex<double> l,
                       ComplexVector &out)
  {
    out = 0.0;
    std::complex<double> lk = 1.0;
    for (int order = 0; order < 3; order++, lk *= l)
    {
      interp.AddMult(order, x, out, lk);
    }
  };
  const auto seed1 = Seed(*first, false), seed2 = Seed(*second, true);
  for (const std::complex<double> l :
       {std::complex<double>(0.05, 1.37), std::complex<double>(-0.1, 2.6)})
  {
    CAPTURE(l);
    ApplySeed(*seed2, l, y);
    ApplySeed(*seed1, l, z);
    for (const auto &[M, g] : terms)
    {
      M->Mult(x, t);
      z.Add(g(std::complex<double>(0.0, target)), t);
    }
    const double seed_norm = linalg::Norml2(Mpi::World(), y);
    REQUIRE(seed_norm > 0.0);
    z -= y;
    CHECK(linalg::Norml2(Mpi::World(), z) <= 1.0e-10 * seed_norm);
  }
}

TEST_CASE("Frequency-dependent terms of A2 next to absorbing boundaries",
          "[materialoperator][Serial][Parallel]")
{
  // A damped Lorentz medium (x < 1) next to vacuum, with second-order absorbing boundaries
  // on both ends. The volume term g_m(λ), the first-order boundary term ω r(ω) next to the
  // medium, and the second-order terms are all of A2 here: A2(λ) less these terms must
  // vanish (the scalar laws and the imaginary-slot matrices agree with A2).
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON, 2.0, 1.0, 1.0));
  for (int i = 0; i < serial_mesh->GetNE(); i++)
  {
    mfem::Vector center;
    serial_mesh->GetElementCenter(i, center);
    serial_mesh->SetAttribute(i, center(0) < 1.0 ? 1 : 2);
  }
  serial_mesh->SetAttributes();
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(
      std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh)));
  config::SolverData solver;
  solver.order = 2;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  Units units(1.0, 1.0);
  config::MaterialData dispersive, vacuum;
  dispersive.attributes = {1};
  dispersive.epsilon_r.s = {2.0, 2.0, 2.0};
  dispersive.permittivity_terms.push_back(config::LorentzData{0.7, 3.0, 0.4});
  vacuum.attributes = {2};
  config::DomainData domains;
  domains.materials = {dispersive, vacuum};
  config::BoundaryData boundaries;
  boundaries.farfield.attributes = {3, 5};
  boundaries.farfield.order = 2;
  SpaceOperator space_op(solver, domains, boundaries, ProblemType::EIGENMODE, units, mesh);
  const auto &mat_op = space_op.GetMaterialOp();
  const auto &surface_terms = space_op.GetSurfaceTerms();
  const auto &farfield_op = surface_terms.GetFarfieldOp();
  // Material 0 is the Lorentz medium; the vacuum has no frequency-dependent term (and a
  // null mass matrix).
  REQUIRE(mat_op.NumFrequencyDependentPermittivityMaterials() == 2);
  REQUIRE(!space_op.GetFrequencyDependentPermittivityMassMatrix(1, Operator::DIAG_ZERO));
  REQUIRE(farfield_op.NumDispersiveMaterials() == 1);
  auto f_vol = [&mat_op](std::complex<double> l)
  { return mat_op.EvaluateFrequencyDependentPermittivityA2(0, l) / 1i; };
  auto f_damp = [&farfield_op](std::complex<double> l)
  { return (l / 1i) * farfield_op.GetDispersiveScale(0, l / 1i); };

  const int size = space_op.GetNDSpace().GetTrueVSize();
  ComplexVector x(size), r(size), t(size);
  for (auto *v : {&x, &r, &t})
  {
    v->UseDevice(true);
  }
  linalg::SetRandom(Mpi::World(), x);
  const auto B =
      space_op.GetFrequencyDependentPermittivityMassMatrix(0, Operator::DIAG_ZERO);
  // The first-order term next to the medium is the only frequency-dependent boundary mass
  // term of SurfaceTerms here, with the scale iω r(ω) = i f_damp.
  REQUIRE(surface_terms.GetNumExtraSystemBdrMassTerms() == 1);
  const auto D = space_op.GetExtraSystemBdrMassTermMatrix<ComplexOperator>(
      0, Operator::DIAG_ZERO, /*imag_slot=*/true);
  const auto poles = space_op.GetFarfieldPoleTerms(Operator::DIAG_ZERO);
  REQUIRE(B);
  REQUIRE(D);
  REQUIRE(poles.size() == 2);
  for (const std::complex<double> l :
       {std::complex<double>(-0.2, 1.37), std::complex<double>(0.1, 2.6)})
  {
    CAPTURE(l);
    // A2(λ) less its terms.
    space_op.GetExtraSystemMatrix(l / 1i, Operator::DIAG_ZERO)->Mult(x, r);
    const double a2_norm = linalg::Norml2(Mpi::World(), r);
    REQUIRE(a2_norm > 0.0);
    B->Mult(x, t);
    r.Add(-f_vol(l), t);
    D->Mult(x, t);
    r.Add(-f_damp(l), t);
    CHECK(std::abs(surface_terms.GetExtraSystemBdrMassTermScale(0, l / 1i) -
                   1i * f_damp(l)) <= 1.0e-14 * std::abs(f_damp(l)));
    for (const auto &[M, g] : poles)
    {
      M->Mult(x, t);
      r.Add(-g(l), t);
    }
    CHECK(linalg::Norml2(Mpi::World(), r) <= 1.0e-12 * a2_norm);
  }
}

TEST_CASE("Real preconditioner of absorbing boundaries below the plasma frequency",
          "[materialoperator][Serial][Parallel]")
{
  // Below its plasma frequency, a Drude medium has Re ε < 0 and r ≈ -i|r|. With the
  // current ABC2 sign, 0.5/(iωr) is a positive curl-curl shift. The real preconditioner
  // uses its magnitude and the positive vacuum coefficient 0.5/ω. Both factored owner
  // getters below store the negative boundary form, so negate their actions here.
  auto MakeMesh = []
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON, 2.0, 1.0, 1.0));
    for (int i = 0; i < serial_mesh->GetNE(); i++)
    {
      mfem::Vector center;
      serial_mesh->GetElementCenter(i, center);
      serial_mesh->SetAttribute(i, center(0) < 1.0 ? 1 : 2);
    }
    serial_mesh->SetAttributes();
    auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
    return mesh;
  };
  config::SolverData solver;
  solver.order = 2;
  solver.linear.mg_max_levels = 1;
  test::IntegrationSettingsGuard settings_guard(solver);
  Units units(1.0, 1.0);
  config::MaterialData drude, vacuum;
  drude.attributes = {1};
  drude.epsilon_r.s = {2.0, 2.0, 2.0};
  drude.permittivity_terms.push_back(config::DrudeData{3.0, 0.01});
  vacuum.attributes = {2};
  config::DomainData domains;
  domains.materials = {drude, vacuum};
  const double omega = 1.3;
  std::list<std::vector<std::unique_ptr<Mesh>>> meshes;
  auto Operators = [&](int order)
  {
    config::BoundaryData boundaries;
    boundaries.farfield.attributes = {3, 5};
    boundaries.farfield.order = order;
    // The operator references the mesh, which must outlive it.
    auto &mesh = meshes.emplace_back(MakeMesh());
    return std::make_unique<SpaceOperator>(solver, domains, boundaries, ProblemType::DRIVEN,
                                           units, mesh);
  };
  auto first = Operators(1), second = Operators(2);
  const std::complex<double>
      r = second->GetSurfaceTerms().GetFarfieldOp().GetDispersiveScale(0, omega),
      z2 = std::complex<double>(0.0, -0.5) / (omega * r);
  CAPTURE(r, z2);
  REQUIRE(z2.real() > 0.1 * std::abs(z2));

  auto PC = [&](SpaceOperator &space_op)
  { return space_op.GetPreconditionerMatrix<Operator>(1.0, omega, -omega * omega, omega); };
  const auto pc1 = PC(*first), pc2 = PC(*second);
  auto M_k = second->GetFarfieldDispersiveCurlCurlMatrix(0, Operator::DIAG_ZERO);
  auto M_ff = second->GetFarfieldBoundaryCurlCurlMatrix<Operator>(Operator::DIAG_ZERO);
  REQUIRE(M_k);
  REQUIRE(M_ff);

  Vector x(second->GetNDSpace().GetTrueVSize()), y(x.Size()), z(x.Size());
  ComplexVector xc(x.Size()), t(x.Size());
  for (auto *v : {&x, &y, &z})
  {
    v->UseDevice(true);
  }
  xc.UseDevice(true);
  t.UseDevice(true);
  linalg::SetRandom(Mpi::World(), x);
  pc2->Mult(x, y);
  pc1->AddMult(x, y, -1.0);
  M_ff->Mult(x, z);
  z *= -0.5 / omega;
  xc = 0.0;
  xc.Real() = x;
  M_k->Mult(xc, t);  // i M_k x, with M_k the negative boundary form
  z.Add(-std::abs(z2), t.Imag());
  const double norm = linalg::Norml2(Mpi::World(), y);
  REQUIRE(norm > 0.0);
  CHECK(linalg::Dot(Mpi::World(), x, y) > 0.0);
  z -= y;
  CHECK(linalg::Norml2(Mpi::World(), z) <= 1.0e-12 * norm);
}

TEST_CASE("AMS preconditioner of absorbing boundaries below the plasma frequency",
          "[materialoperator][Serial][Parallel]")
{
  // The mesh and materials of the real preconditioner test above, with AMS, which as the
  // coarse-level solver is applied to the sum Br + Bi of the complex preconditioner. On the
  // coarse level, the second-order absorbing boundary terms are flipped to be positive:
  // 0.5/ω times the curl-curl form next to the vacuum, and next to the Drude medium, below
  // its plasma frequency, the magnitude |0.5/(ω r)| of the term 0.5/(iω r), which is real
  // and positive there (flipped, it would make Br + Bi indefinite). With two levels (p = 1
  // and 2), the fine level is applied as the complex-valued operator and has the terms of
  // the system matrix, neither flipped nor replaced by a magnitude.
  const int levels = GENERATE(1, 2);
  CAPTURE(levels);
  auto MakeMesh = []
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON, 2.0, 1.0, 1.0));
    for (int i = 0; i < serial_mesh->GetNE(); i++)
    {
      mfem::Vector center;
      serial_mesh->GetElementCenter(i, center);
      serial_mesh->SetAttribute(i, center(0) < 1.0 ? 1 : 2);
    }
    serial_mesh->SetAttributes();
    auto par_mesh = std::make_unique<mfem::ParMesh>(Mpi::World(), *serial_mesh);
    std::vector<std::unique_ptr<Mesh>> mesh;
    mesh.push_back(std::make_unique<Mesh>(std::move(par_mesh)));
    return mesh;
  };
  config::SolverData solver;
  solver.order = 2;
  solver.linear.type = LinearSolver::AMS;
  solver.linear.mg_max_levels = levels;
  test::IntegrationSettingsGuard settings_guard(solver);
  Units units(1.0, 1.0);
  config::MaterialData drude, vacuum;
  drude.attributes = {1};
  drude.epsilon_r.s = {2.0, 2.0, 2.0};
  drude.permittivity_terms.push_back(config::DrudeData{3.0, 0.01});
  vacuum.attributes = {2};
  config::DomainData domains;
  domains.materials = {drude, vacuum};
  const double omega = 1.3;
  std::list<std::vector<std::unique_ptr<Mesh>>> meshes;
  auto Operators = [&](int order)
  {
    config::BoundaryData boundaries;
    boundaries.farfield.attributes = {3, 5};
    boundaries.farfield.order = order;
    auto &mesh = meshes.emplace_back(MakeMesh());
    return std::make_unique<SpaceOperator>(solver, domains, boundaries, ProblemType::DRIVEN,
                                           units, mesh);
  };
  auto first = Operators(1), second = Operators(2);
  // The boundary forms of the coarse level (p = 1) of two levels.
  solver.order = 1;
  solver.linear.mg_max_levels = 1;
  auto coarse = Operators(2);
  const std::complex<double>
      r = second->GetSurfaceTerms().GetFarfieldOp().GetDispersiveScale(0, omega),
      z2 = std::complex<double>(0.0, -0.5) / (omega * r);
  CAPTURE(r, z2);
  REQUIRE(z2.real() > 0.1 * std::abs(z2));

  const std::complex<double> i(0.0, 1.0);
  auto PC = [&](SpaceOperator &space_op)
  {
    return space_op.GetPreconditionerMatrix<ComplexOperator>(
        std::complex<double>(1.0, 0.0), i * omega,
        std::complex<double>(-omega * omega, 0.0), omega);
  };
  const auto pc1 = PC(*first), pc2 = PC(*second);
  const auto *mg1 = dynamic_cast<const ComplexMultigridOperator *>(pc1.get()),
             *mg2 = dynamic_cast<const ComplexMultigridOperator *>(pc2.get());
  REQUIRE(mg1);
  REQUIRE(mg2);
  REQUIRE(mg2->GetNumLevels() == static_cast<std::size_t>(levels));

  // y = (Br + Bi) x of the second-order boundary terms on a level, the difference of the
  // two orders, against the boundary forms of the space operator of the order of the level.
  auto Check = [&](std::size_t l, SpaceOperator &space_op, bool coarse_level)
  {
    CAPTURE(l);
    auto M_k = space_op.GetFarfieldDispersiveCurlCurlMatrix(0, Operator::DIAG_ZERO);
    auto M_ff = space_op.GetFarfieldBoundaryCurlCurlMatrix<Operator>(Operator::DIAG_ZERO);
    REQUIRE(M_k);
    REQUIRE(M_ff);
    const int n = space_op.GetNDSpace().GetTrueVSize();
    REQUIRE(mg2->GetOperatorAtLevel(l).Height() == n);
    Vector x(n), y(n), z(n);
    ComplexVector xc(n), yc(n), t(n);
    for (auto *v : {&x, &y, &z})
    {
      v->UseDevice(true);
    }
    for (auto *v : {&xc, &yc, &t})
    {
      v->UseDevice(true);
    }
    linalg::SetRandom(Mpi::World(), x);
    xc = 0.0;
    xc.Real() = x;
    mg2->GetOperatorAtLevel(l).Mult(xc, yc);
    mg1->GetOperatorAtLevel(l).AddMult(xc, yc, -1.0);
    y = yc.Real();
    y += yc.Imag();
    // M_ff and M_k are the negative boundary forms, M_k applied as i M_k x.
    M_ff->Mult(x, z);
    M_k->Mult(xc, t);
    z *= (coarse_level ? -0.5 : 0.5) / omega;
    z.Add(coarse_level ? -std::abs(z2) : -(z2.real() + z2.imag()), t.Imag());
    const double norm = linalg::Norml2(Mpi::World(), y);
    REQUIRE(norm > 0.0);
    if (coarse_level)
    {
      CHECK(linalg::Dot(Mpi::World(), x, y) > 0.0);
    }
    z -= y;
    CHECK(linalg::Norml2(Mpi::World(), z) <= 1.0e-12 * norm);
  };
  Check(0, (levels == 1) ? *second : *coarse, true);
  if (levels == 2)
  {
    Check(1, *second, false);
  }
}

TEST_CASE("MaterialOperator utility functions", "[materialoperator][Serial]")
{
  SECTION("IsOrthonormal")
  {
    config::SymmetricMatrixData<3> data(1.0);

    SECTION("Orthonormal vectors")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 2.0, 3.0};
      REQUIRE(internal::mat::IsOrthonormal(data));
    }

    SECTION("Non-normalized vectors")
    {
      data.v[0] = {2.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 1.0, 1.0};
      REQUIRE(!internal::mat::IsOrthonormal(data));
    }

    SECTION("Non-orthogonal vectors")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.5, 0.866, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 1.0, 1.0};
      REQUIRE(!internal::mat::IsOrthonormal(data));
    }
  }

  SECTION("IsValid")
  {
    config::SymmetricMatrixData<3> data(1.0);

    SECTION("Valid orthonormal matrix with positive eigenvalues")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 1.0, 1.0};
      REQUIRE(internal::mat::IsValid(data));
    }

    SECTION("Valid orthonormal matrix with different positive eigenvalues")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {2.0, 3.0, 4.0};
      REQUIRE(internal::mat::IsValid(data));
    }

    SECTION("Invalid - zero eigenvalue")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 0.0, 1.0};
      REQUIRE(!internal::mat::IsValid(data));
    }
  }

  SECTION("IsIdentity")
  {
    config::SymmetricMatrixData<3> data(1.0);

    SECTION("Identity matrix")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 1.0, 1.0};
      REQUIRE(internal::mat::IsIdentity(data));
    }

    SECTION("Non-identity - different eigenvalues")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {2.0, 1.0, 1.0};
      REQUIRE(!internal::mat::IsIdentity(data));
    }

    SECTION("Identity but rotated basis")
    {
      data.v[0] = {0.0, 1.0, 0.0};
      data.v[1] = {1.0, 0.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 1.0, 1.0};
      REQUIRE(internal::mat::IsIdentity(data));
    }
  }

  SECTION("IsIsotropic")
  {
    config::SymmetricMatrixData<3> data(1.0);

    SECTION("Isotropic material - all eigenvalues equal")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {2.5, 2.5, 2.5};
      REQUIRE(internal::mat::IsIsotropic(data));
    }

    SECTION("Anisotropic material - different eigenvalues")
    {
      data.v[0] = {1.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {1.0, 2.0, 1.0};
      REQUIRE(!internal::mat::IsIsotropic(data));
    }

    SECTION("Invalid - non-orthonormal but equal eigenvalues")
    {
      data.v[0] = {2.0, 0.0, 0.0};
      data.v[1] = {0.0, 1.0, 0.0};
      data.v[2] = {0.0, 0.0, 1.0};
      data.s = {2.0, 2.0, 2.0};
      REQUIRE(!internal::mat::IsIsotropic(data));
    }
  }
}

TEST_CASE("MaterialOperator ignores ghost-only submesh attributes",
          "[materialoperator][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm);
  REQUIRE(Mpi::Size(comm) >= 2);

  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(2, 1, 1, mfem::Element::HEXAHEDRON, 2.0, 1.0, 1.0));
  for (int i = 0; i < serial_mesh->GetNE(); i++)
  {
    serial_mesh->SetAttribute(i, 7);
  }
  serial_mesh->SetAttributes();
  serial_mesh->EnsureNCMesh(true);

  int partitioning[2] = {0, 1};
  auto parent = std::make_unique<mfem::ParMesh>(comm, *serial_mesh, partitioning);
  mfem::Array<mfem::Refinement> refinements;
  if (rank == 0)
  {
    refinements.Append(mfem::Refinement(0));
  }
  parent->GeneralRefinement(refinements, -1);

  mfem::Array<int> surface_attributes;
  surface_attributes.Append(1);
  auto submesh = std::make_unique<mfem::ParSubMesh>(
      mfem::ParSubMesh::CreateFromBoundary(*parent, surface_attributes));
  Mesh palace_mesh(std::move(submesh));
  mesh::RemapSubMeshAttributes(static_cast<mfem::ParSubMesh &>(palace_mesh.Get()));
  palace_mesh.RebuildCeedAttributes();

  const bool owns_elements = rank < 2;
  CHECK((palace_mesh.GetNE() > 0) == owns_elements);
  for (int i = 0; i < palace_mesh.GetNE(); i++)
  {
    CHECK(palace_mesh.Get().GetAttribute(i) == 7);
  }
  const auto &local_attributes = palace_mesh.GetCeedAttributes();
  if (owns_elements)
  {
    CHECK(local_attributes.contains(1));
    CHECK(local_attributes.contains(7));
    // The remap must refresh the cached distinct-attribute array.
    CHECK(palace_mesh.Get().attributes.Max() == 7);
  }
  else
  {
    CHECK(local_attributes.empty());
  }

  config::MaterialData material;
  material.attributes = {7};
  config::PeriodicBoundaryData periodic;
  CHECK_NOTHROW(MaterialOperator({material}, periodic, ProblemType::DRIVEN, palace_mesh));
}

}  // namespace palace
