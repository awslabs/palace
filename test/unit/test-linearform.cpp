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
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/linearform.hpp"
#include "fem/mesh.hpp"
#include "models/spaceoperator.hpp"
#include "models/surfacecurrentoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/units.hpp"

namespace palace
{

namespace
{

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
  auto *ref_integ =
      vector ? static_cast<mfem::LinearFormIntegrator *>(
                   new VectorFEBoundaryLFIntegrator(field))
             : static_cast<mfem::LinearFormIntegrator *>(new BoundaryLFIntegrator(scalar));
  if (boundary)
  {
    if (vector)
    {
      form.AddBoundaryIntegrator(field, restricted ? &marker : nullptr);
    }
    else
    {
      form.AddBoundaryIntegrator(scalar, restricted ? &marker : nullptr);
    }
    if (restricted)
    {
      reference.AddBoundaryIntegrator(ref_integ, marker);
    }
    else
    {
      reference.AddBoundaryIntegrator(ref_integ);
    }
  }
  else
  {
    if (vector)
    {
      form.AddDomainIntegrator(field, restricted ? &marker : nullptr);
    }
    else
    {
      form.AddDomainIntegrator(scalar, restricted ? &marker : nullptr);
    }
    if (restricted)
    {
      reference.AddDomainIntegrator(ref_integ, marker);
    }
    else
    {
      reference.AddDomainIntegrator(ref_integ);
    }
  }
  reference.UseFastAssembly(false);
  reference.UseDevice(false);
  reference.Assemble();
  reference.UseDevice(true);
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
    form.AddDomainIntegrator(field);
    form.AddBoundaryIntegrator(surface_field);
    reference.AddDomainIntegrator(new VectorFEDomainLFIntegrator(field));
    reference.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(surface_field));
  }
  else
  {
    form.AddDomainIntegrator(source);
    form.AddBoundaryIntegrator(surface);
    reference.AddDomainIntegrator(new DomainLFIntegrator(source));
    reference.AddBoundaryIntegrator(new BoundaryLFIntegrator(surface));
  }
  reference.UseFastAssembly(false);
  reference.UseDevice(false);
  for (double time : {0.0, 2.0})
  {
    source.SetTime(time);
    reference.Assemble();
    Vector actual;
    form.Assemble(actual);
    Vector actual_t(space.GetTrueVSize()), expected_t(space.GetTrueVSize());
    space.GetProlongationMatrix()->MultTranspose(actual, actual_t);
    space.GetProlongationMatrix()->MultTranspose(reference, expected_t);
    actual_t -= expected_t;
    REQUIRE(linalg::Norml2(Mpi::World(), actual_t) <=
            2.0e-12 * linalg::Norml2(Mpi::World(), expected_t));
  }

  // An explicitly empty marker differs from an unrestricted integrator.
  mfem::Array<int> marker(mesh.Get().bdr_attributes.Max());
  marker = 0;
  LinearForm empty(space);
  if (vector)
  {
    empty.AddBoundaryIntegrator(surface_field, &marker);
  }
  else
  {
    empty.AddBoundaryIntegrator(surface, &marker);
  }
  marker = 1;  // The form owns its copy of the marker.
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
  reference.UseFastAssembly(false);
  reference.UseDevice(false);
  reference.Assemble();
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

TEST_CASE("Embedded boundary excitations retain the MFEM assembly path",
          "[LinearForm][Serial][Parallel][GPU]")
{
  config::SolverData solver;
  solver.order = 2;
  test::IntegrationSettingsGuard settings(solver);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL, false);
  serial.SetCurvature(1, false, 3, mfem::Ordering::byNODES);
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(Mpi::World(), serial));
  config::MaterialData material;
  material.attributes = {1};
  config::DomainData domains;
  domains.attributes = {1};
  domains.materials = {material};
  config::BoundaryData boundaries;
  auto &source = boundaries.current[1].elements.emplace_back();
  source.attributes = {1};
  source.direction = {1.0, 0.0, 0.0};
  Units units(1.0, 1.0);
  SpaceOperator op(solver, domains, boundaries, ProblemType::DRIVEN, units, meshes);
  auto &space = op.GetNDSpace();
  REQUIRE(space.Dimension() == 2);
  REQUIRE(space.SpaceDimension() == 3);

  SumVectorCoefficient coefficient(3);
  op.GetSurfaceCurrentOp().AddExcitationBdrCoefficients(coefficient);
  mfem::LinearForm reference(&space.Get());
  reference.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(coefficient));
  reference.UseFastAssembly(false);
  reference.UseDevice(false);
  reference.Assemble();
  reference.UseDevice(true);
  Vector expected(space.GetTrueVSize());
  space.GetProlongationMatrix()->MultTranspose(reference, expected);
  const double norm = linalg::Norml2(Mpi::World(), expected);
  REQUIRE(norm > 0.0);

  ComplexVector actual;
  REQUIRE(op.GetExcitationVector1(1, actual));
  Vector error(actual.Real());
  error -= expected;
  CHECK(linalg::Norml2(Mpi::World(), error) <= 2.0e-12 * norm);
  CHECK(linalg::Norml2(Mpi::World(), actual.Imag()) == 0.0);
}

TEST_CASE("Benchmark libCEED linear form assembly",
          "[!benchmark][LinearFormBenchmark][Serial][Parallel][GPU]")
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
    reference.UseDevice(false);
    reference.Assemble();
    reference.UseDevice(true);
    return linalg::Norml2(Mpi::World(), reference);
  };
  BENCHMARK("libCEED linear form: " + label)
  {
    form.Assemble(rhs);
    return linalg::Norml2(Mpi::World(), rhs);
  };
}

}  // namespace palace
