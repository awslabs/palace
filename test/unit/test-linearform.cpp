// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/linearform.hpp"
#include "fem/mesh.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

namespace palace
{

namespace
{

void AssembleReference(mfem::LinearForm &form)
{
  form.UseFastAssembly(false);
  form.UseDevice(false);
  form.Assemble();
  form.UseDevice(true);
}

class TimeLoad : public mfem::Coefficient
{
public:
  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector x;
    T.Transform(ip, x);
    return 1.0 + GetTime() * x[0];
  }
};

}  // namespace

TEST_CASE("libCEED linear forms agree with element assembly",
          "[LinearForm][Serial][Parallel][GPU]")
{
  const auto file = GENERATE("star-quad.mesh", "star-tri.mesh", "fichera-hex.mesh",
                             "fichera-tet.mesh", "fichera-mixed-p2.mesh");
  const int order = GENERATE(1, 2, 3);
  const bool vector = GENERATE(false, true);
  const bool boundary = GENERATE(false, true);
  const bool restricted = GENERATE(false, true);
  INFO(file << ", p=" << order << ", vector=" << vector << ", boundary=" << boundary
            << ", restricted=" << restricted);
  test::IntegrationSettingsGuard settings;
  fem::DefaultIntegrationOrder::p_trial = order;
  fem::DefaultIntegrationOrder::q_order_jac = true;
  fem::DefaultIntegrationOrder::q_order_extra_pk = 0;
  fem::DefaultIntegrationOrder::q_order_extra_qk = 0;
  mfem::Mesh serial(TestMeshPath(file), 1, 1);
  for (int i = 0; i < serial.GetNE(); ++i)
  {
    serial.SetAttribute(i, 1 + i % 3);
  }
  // On the mixed mesh the selected attributes exclude a whole boundary geometry.
  const bool mixed_boundary = serial.GetNumGeometries(serial.Dimension() - 1) > 1;
  for (int i = 0; i < serial.GetNBE(); ++i)
  {
    const int attr =
        mixed_boundary
            ? (serial.GetBdrElementGeometry(i) == mfem::Geometry::TRIANGLE ? 2 : 1)
            : 1 + i % 3;
    serial.SetBdrAttribute(i, attr);
  }
  serial.SetAttributes();
  serial.EnsureNodes();
  const int dim = serial.Dimension();
  Mesh mesh(Mpi::World(), serial);
  std::unique_ptr<mfem::FiniteElementCollection> fec;
  if (vector)
  {
    fec = std::make_unique<mfem::ND_FECollection>(order, dim);
  }
  else
  {
    fec = std::make_unique<mfem::H1_FECollection>(order, dim);
  }
  FiniteElementSpace space(mesh, fec.get());
  mfem::FunctionCoefficient scalar([](const mfem::Vector &x)
                                   { return 1.0 + x[0] * x[0] - 0.3 * x[1]; });
  mfem::VectorFunctionCoefficient field(dim,
                                        [](const mfem::Vector &x, mfem::Vector &v)
                                        {
                                          for (int d = 0; d < v.Size(); d++)
                                          {
                                            v[d] = 0.7 + (d + 1) * x[d] * x[d];
                                          }
                                        });
  const auto &attrs = boundary ? mesh.Get().bdr_attributes : mesh.Get().attributes;
  mfem::Array<int> marker(attrs.Size() ? attrs.Max() : 0);
  for (int a = 0; a < marker.Size(); a++)
  {
    marker[a] = (a % 2 == 0);
  }
  LinearForm form(space);
  mfem::LinearForm reference(&space.Get());
  std::vector<int> selected;
  for (int a : attrs)
  {
    if (marker[a - 1])
    {
      selected.push_back(a);
    }
  }
  auto add = [&](auto &coefficient, auto *ref_integ)
  {
    if (boundary && restricted)
    {
      form.AddBoundaryIntegratorOnAttributes(coefficient, selected);
      reference.AddBoundaryIntegrator(ref_integ, marker);
    }
    else if (boundary)
    {
      form.AddBoundaryIntegrator(coefficient);
      reference.AddBoundaryIntegrator(ref_integ);
    }
    else if (restricted)
    {
      form.AddDomainIntegratorOnAttributes(coefficient, selected);
      reference.AddDomainIntegrator(ref_integ, marker);
    }
    else
    {
      form.AddDomainIntegrator(coefficient);
      reference.AddDomainIntegrator(ref_integ);
    }
  };
  if (vector && boundary)
  {
    add(field, new VectorFEBoundaryLFIntegrator(field));
  }
  else if (vector)
  {
    add(field, new VectorFEDomainLFIntegrator(field));
  }
  else if (boundary)
  {
    add(scalar, new BoundaryLFIntegrator(scalar));
  }
  else
  {
    add(scalar, new DomainLFIntegrator(scalar));
  }
  AssembleReference(reference);
  Vector actual, expected(reference), error;
  form.Assemble(actual);
  error = actual;
  error -= expected;
  REQUIRE(linalg::Norml2(Mpi::World(), error) <=
          2.0e-12 * std::max(1.0, linalg::Norml2(Mpi::World(), expected)));

  // Compare the global true-DOF vectors too, including shared-DOF accumulation.
  Vector actual_t(space.GetTrueVSize()), expected_t(space.GetTrueVSize());
  space.GetProlongationMatrix()->MultTranspose(actual, actual_t);
  space.GetProlongationMatrix()->MultTranspose(expected, expected_t);
  actual_t -= expected_t;
  REQUIRE(linalg::Norml2(Mpi::World(), actual_t) <=
          2.0e-12 * std::max(1.0, linalg::Norml2(Mpi::World(), expected_t)));

  // Assemble must overwrite a pre-existing vector, rather than double the load.
  form.Assemble(actual);
  actual -= expected;
  REQUIRE(linalg::Norml2(Mpi::World(), actual) <=
          2.0e-12 * std::max(1.0, linalg::Norml2(Mpi::World(), expected)));
}

TEST_CASE("libCEED linear forms refresh coefficients and combine loads on an NC mesh",
          "[LinearForm][Serial][Parallel][GPU]")
{
  const bool vector = GENERATE(false, true);
  test::IntegrationSettingsGuard settings;
  fem::DefaultIntegrationOrder::p_trial = 3;
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
  serial.EnsureNCMesh();
  mfem::Array<int> refine(1);
  refine[0] = 0;
  serial.GeneralRefinement(refine);
  serial.EnsureNodes();
  Mesh mesh(Mpi::World(), serial);
  mfem::H1_FECollection h1_fec(3, 3);
  mfem::ND_FECollection nd_fec(3, 3);
  auto *fec = vector ? static_cast<mfem::FiniteElementCollection *>(&nd_fec)
                     : static_cast<mfem::FiniteElementCollection *>(&h1_fec);
  FiniteElementSpace space(mesh, fec);
  TimeLoad source;
  mfem::ConstantCoefficient surface(0.37);
  mfem::VectorFunctionCoefficient field(3,
                                        [&](const mfem::Vector &x, mfem::Vector &v)
                                        {
                                          for (int d = 0; d < 3; d++)
                                          {
                                            v[d] = 0.5 + source.GetTime() * x[d];
                                          }
                                        });
  mfem::Vector direction(3);
  direction = 0.37;
  mfem::VectorConstantCoefficient surface_field(direction);
  LinearForm form(space);
  mfem::LinearForm reference(&space.Get());
  if (vector)
  {
    form.AddDomainIntegrator(surface_field);
    reference.AddDomainIntegrator(new VectorFEDomainLFIntegrator(surface_field));
    form.AddDomainIntegrator(field);
    form.AddBoundaryIntegrator(surface_field);
    reference.AddDomainIntegrator(new VectorFEDomainLFIntegrator(field));
    reference.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(surface_field));
  }
  else
  {
    form.AddDomainIntegrator(surface);
    reference.AddDomainIntegrator(new DomainLFIntegrator(surface));
    form.AddDomainIntegrator(source);
    form.AddBoundaryIntegrator(surface);
    reference.AddDomainIntegrator(new DomainLFIntegrator(source));
    reference.AddBoundaryIntegrator(new BoundaryLFIntegrator(surface));
  }
  for (double time : {0.0, 2.0})
  {
    source.SetTime(time);
    AssembleReference(reference);
    Vector actual;
    form.Assemble(actual);
    Vector actual_t(space.GetTrueVSize()), expected_t(space.GetTrueVSize());
    space.GetProlongationMatrix()->MultTranspose(actual, actual_t);
    space.GetProlongationMatrix()->MultTranspose(reference, expected_t);
    actual_t -= expected_t;
    REQUIRE(linalg::Norml2(Mpi::World(), actual_t) <=
            2.0e-12 * linalg::Norml2(Mpi::World(), expected_t));
  }

  std::vector<int> attributes;
  LinearForm empty(space);
  if (vector)
  {
    empty.AddBoundaryIntegratorOnAttributes(surface_field, attributes);
  }
  else
  {
    empty.AddBoundaryIntegratorOnAttributes(surface, attributes);
  }
  attributes.push_back(1);
  Vector actual(space.GetVSize());
  actual = 12.0;
  empty.Assemble(actual);
  REQUIRE(linalg::Norml2(Mpi::World(), actual) == 0.0);
}

TEST_CASE("libCEED linear forms allow ranks without elements",
          "[LinearForm][Serial][Parallel][GPU]")
{
  const bool boundary = GENERATE(false, true);
  test::IntegrationSettingsGuard settings;
  fem::DefaultIntegrationOrder::p_trial = 2;
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
  serial.EnsureNodes();
  std::vector<int> partition(serial.GetNE(), 0);
  Mesh mesh(Mpi::World(), serial, partition.data());
  mfem::ND_FECollection fec(2, 3);
  FiniteElementSpace space(mesh, &fec);
  mfem::Vector direction(3);
  direction = 1.0;
  mfem::VectorConstantCoefficient source(direction);
  LinearForm form(space);
  mfem::LinearForm reference(&space.Get());
  if (boundary)
  {
    form.AddBoundaryIntegrator(source);
    reference.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(source));
  }
  else
  {
    form.AddDomainIntegrator(source);
    reference.AddDomainIntegrator(new VectorFEDomainLFIntegrator(source));
  }
  AssembleReference(reference);
  Vector actual;
  form.Assemble(actual);
  Vector actual_t(space.GetTrueVSize()), expected_t(space.GetTrueVSize());
  space.GetProlongationMatrix()->MultTranspose(actual, actual_t);
  space.GetProlongationMatrix()->MultTranspose(reference, expected_t);
  actual_t -= expected_t;
  REQUIRE(linalg::Norml2(Mpi::World(), expected_t) > 0.0);
  REQUIRE(linalg::Norml2(Mpi::World(), actual_t) <=
          2.0e-12 * linalg::Norml2(Mpi::World(), expected_t));
  if (Mpi::Rank(Mpi::World()) > 0)
  {
    REQUIRE(actual.Size() == 0);
  }
}

TEST_CASE("Embedded meshes assemble restricted and unrestricted mixed loads with MFEM",
          "[LinearForm][Serial][Parallel][GPU]")
{
  const bool vector = GENERATE(false, true);
  const bool restricted = GENERATE(false, true);
  CAPTURE(vector, restricted);
  config::SolverData solver;
  solver.order = 2;
  test::IntegrationSettingsGuard settings(solver);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL, false);
  serial.SetAttribute(0, 2);
  serial.SetAttributes();
  serial.SetCurvature(1, false, 3, mfem::Ordering::byNODES);
  Mesh mesh(Mpi::World(), serial);
  mfem::ND_FECollection nd(2, 2);
  mfem::H1_FECollection h1(2, 2);
  mfem::FiniteElementCollection *fec = &h1;
  if (vector)
  {
    fec = &nd;
  }
  FiniteElementSpace space(mesh, fec);
  mfem::Vector tangent(3);
  tangent = 1.0;
  mfem::VectorConstantCoefficient field(tangent);
  mfem::ConstantCoefficient scalar(0.37);
  LinearForm form(space);
  mfem::LinearForm reference(&space.Get());
  mfem::Array<int> domain(mesh.Get().attributes.Max());
  mfem::Array<int> boundary(mesh.Get().bdr_attributes.Max());
  domain = 0;
  boundary = 0;
  domain[0] = boundary[0] = 1;
  auto add = [&](auto &q, auto *domain_integ, auto *boundary_integ)
  {
    form.AddBoundaryIntegratorOnAttributes(q, {});
    if (restricted)
    {
      form.AddDomainIntegratorOnAttributes(q, {1});
      form.AddBoundaryIntegratorOnAttributes(q, {1});
      reference.AddDomainIntegrator(domain_integ, domain);
      reference.AddBoundaryIntegrator(boundary_integ, boundary);
    }
    else
    {
      form.AddDomainIntegrator(q);
      form.AddBoundaryIntegrator(q);
      reference.AddDomainIntegrator(domain_integ);
      reference.AddBoundaryIntegrator(boundary_integ);
    }
  };
  if (vector)
  {
    add(field, new VectorFEDomainLFIntegrator(field),
        new VectorFEBoundaryLFIntegrator(field));
  }
  else
  {
    add(scalar, new DomainLFIntegrator(scalar), new BoundaryLFIntegrator(scalar));
  }
  AssembleReference(reference);
  Vector expected(space.GetTrueVSize());
  space.GetProlongationMatrix()->MultTranspose(reference, expected);
  const double norm = linalg::Norml2(Mpi::World(), expected);
  REQUIRE(norm > 0.0);

  Vector local, error(space.GetTrueVSize());
  form.Assemble(local);
  space.GetProlongationMatrix()->MultTranspose(local, error);
  error -= expected;
  CHECK(linalg::Norml2(Mpi::World(), error) <= 2.0e-12 * norm);
}

TEST_CASE("Benchmark libCEED linear form assembly",
          "[!benchmark][Benchmark][LinearFormBenchmark][Serial][Parallel][GPU]")
{
  const int order = GENERATE(1, 3, 5);
  const bool boundary = GENERATE(false, true);
  CAPTURE(order, boundary);
  test::IntegrationSettingsGuard settings;
  fem::DefaultIntegrationOrder::p_trial = order;
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(8, 8, 8, mfem::Element::HEXAHEDRON);
  serial.EnsureNodes();
  Mesh mesh(Mpi::World(), serial);
  mfem::ND_FECollection fec(order, 3);
  FiniteElementSpace space(mesh, &fec);
  mfem::VectorFunctionCoefficient source(3,
                                         [](const mfem::Vector &x, mfem::Vector &v)
                                         {
                                           for (int d = 0; d < 3; d++)
                                           {
                                             v[d] = 1.0 + x[d] * x[d];
                                           }
                                         });
  LinearForm form(space);
  mfem::LinearForm reference(&space.Get());
  if (boundary)
  {
    form.AddBoundaryIntegrator(source);
    reference.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(source));
  }
  else
  {
    form.AddDomainIntegrator(source);
    reference.AddDomainIntegrator(new VectorFEDomainLFIntegrator(source));
  }
  reference.UseFastAssembly(false);
  Vector rhs;
  form.Assemble(rhs);
  reference.UseDevice(false);
  reference.Assemble();
  reference.UseDevice(true);
  Vector error(rhs);
  error -= reference;
  REQUIRE(linalg::Norml2(Mpi::World(), error) <=
          2.0e-12 * linalg::Norml2(Mpi::World(), reference));
  const std::string label =
      std::string(boundary ? "boundary, p=" : "domain, p=") + std::to_string(order);
  // Include coefficient tabulation, transfers and synchronization in both timings.
  // A global norm makes completion explicit also for asynchronous device backends.
  BENCHMARK("MFEM host linear form: " + label)
  {
    mfem::LinearForm baseline(&space.Get());
    if (boundary)
    {
      baseline.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(source));
    }
    else
    {
      baseline.AddDomainIntegrator(new VectorFEDomainLFIntegrator(source));
    }
    AssembleReference(baseline);
    return linalg::Norml2(Mpi::World(), baseline);
  };
  BENCHMARK("libCEED fresh linear form: " + label)
  {
    LinearForm fresh(space);
    if (boundary)
    {
      fresh.AddBoundaryIntegrator(source);
    }
    else
    {
      fresh.AddDomainIntegrator(source);
    }
    Vector result;
    fresh.Assemble(result);
    return linalg::Norml2(Mpi::World(), result);
  };
}

}  // namespace palace
