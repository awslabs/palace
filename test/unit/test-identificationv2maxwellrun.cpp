// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2maxwellrun.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/labels.hpp"
#include "utils/units.hpp"

using namespace palace;
using namespace palace::identv2;
using Catch::Matchers::WithinRel;

// THE MAXWELL RUN'S INPUTS (MX5b): on the unit cube's top face (PEC, an MA entry), two
// fields of a Nedelec field E (Palace's units): F0 = (E, 2 E), F1 = (3 E, -E), each part
// given in volts. The density at part 2 F + p is Palace's interface coefficient of that
// part in Palace's units (the volt-scaled part's value over volt^2): F0's parts read 1 and
// 4 times E's, F1's 9 and 1 times; a field's two parts are held at once, a third part
// replaces the first; the run's settings and feet are the store's.
TEST_CASE("IdentificationV2 Maxwell run THE INPUTS: the density of each part in Palace's "
          "units, both parts of a field held at once, the settings and feet of the store",
          "[identificationv2][Serial][Parallel]")
{
  auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::TETRAHEDRON);
  int top = -1;
  mfem::Vector center(3);
  for (int be = 0; be < serial.GetNBE() && top < 0; be++)
  {
    auto *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), center);
    top = (std::abs(center(2) - 1.0) < 1e-12) ? serial.GetBdrAttribute(be) : -1;
  }
  REQUIRE(top > 0);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::ParMesh &pmesh = mesh.Get();
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.solver.order = 2;
  iodata.boundaries.pec.attributes = {top};
  config::InterfaceDielectricData data;
  data.attributes = {top};
  data.type = InterfaceDielectric::MA;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  config::BoundaryPostData post;  // Palace's operator's entry: no edge distances
  post.dielectric.emplace(1, data);
  data.edge_distances = {1.9};  // the identification's target (ConfiguredTargetInterfaces)
  iodata.boundaries.postpro.dielectric.emplace(1, data);
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = (std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                     "p6" / "store-built" / "process-library.json")
                        .string();
  request.developer = true;
  request.target_interfaces = {1};
  config::PeriodicBoundaryData periodic;
  config::MaterialData material;
  material.attributes = {1};
  MaterialOperator materials({material}, periodic, ProblemType::EIGENMODE, mesh);
  SurfacePostOperator surf(post, ProblemType::EIGENMODE, materials, h1_space, nd_space);
  const double volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  REQUIRE(std::abs(volt - 1.0) > 1.0e-3);  // the division by volt^2 is read
  GridFunction E(nd_space, false);
  mfem::VectorFunctionCoefficient linear(3,
                                         [](const mfem::Vector &x, mfem::Vector &e)
                                         {
                                           e.SetSize(3);
                                           e(0) = 0.5 * x(1);
                                           e(1) = 0.25 - x(0);
                                           e(2) = 1.0 + x(0);
                                         });
  E.Real().ProjectCoefficient(linear);
  E.Real().ExchangeFaceNbrData();
  std::vector<std::unique_ptr<mfem::ParGridFunction>> parts;
  for (const double c : {1.0, 2.0, 3.0, -1.0})
  {
    auto &part =
        *parts.emplace_back(std::make_unique<mfem::ParGridFunction>(&nd_space.Get()));
    part = E.Real();
    part *= c * volt;
  }
  const std::vector<MaxwellSolvedField> fields = {{parts[0].get(), parts[1].get()},
                                                  {parts[2].get(), parts[3].get()}};
  const MaxwellRunInputs inputs =
      MaxwellRunInputsOf(iodata, request, materials, surf, pmesh, fields);
  const SolvedRun &run = inputs.run;
  CHECK(run.options.run == StoreRunKind::kMaxwell);
  CHECK(run.volt == volt);
  REQUIRE(run.entries.size() == 1);
  CHECK(run.entries[0].index == 1);
  const LibraryProcess process =
      Version4Process(request, iodata.units.GetMeshLengthRelativeScale());
  REQUIRE(process.profile);
  const PassRadius radius = PassRadiusOf(iodata, process);
  CHECK(run.settings.models.t_um == kMatchingToleranceR * radius.R_um);
  CHECK(run.settings.models.walk.delta_out == kDeltaOutOverR * radius.R);
  CHECK(inputs.feet.metal_attributes == std::vector<int>{top});
  CHECK(inputs.feet.metal_thickness == (*process.profile)[0]);
  CHECK(inputs.feet.delta_out == run.settings.models.walk.delta_out);
  CHECK(inputs.feet.length_scale == run.settings.models.length_scale);
  // Palace's coefficient on E itself, at the top face's element centres.
  auto reference = surf.eps_surfs.at(1).GetUnfilteredCoefficient(E, nullptr, materials);
  std::vector<std::pair<int, Point3>> samples;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    if (pmesh.GetBdrAttribute(be) == top)
    {
      auto *T = pmesh.GetBdrElementTransformation(be);
      T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), center);
      samples.push_back({be, {center(0), center(1), center(2)}});
    }
  }
  CHECK_THROWS_AS(
      run.density(0, 0, samples.empty() ? 0 : samples[0].first, {0.5, 0.5, 1.0}),
      std::logic_error);  // before its part was formed
  run.density_part(0);
  run.density_part(1);
  for (const auto &[be, x] : samples)
  {
    const double e = InterfaceDensityAt(*reference, pmesh, 1, be, x);
    CHECK(e > 0.0);
    CHECK_THAT(run.density(0, 0, be, x), WithinRel(e, 1.0e-13));
    CHECK_THAT(run.density(0, 1, be, x), WithinRel(4.0 * e, 1.0e-13));
  }
  run.density_part(2);
  run.density_part(3);
  for (const auto &[be, x] : samples)
  {
    const double e = InterfaceDensityAt(*reference, pmesh, 1, be, x);
    CHECK_THAT(run.density(0, 2, be, x), WithinRel(9.0 * e, 1.0e-13));
    CHECK_THAT(run.density(0, 3, be, x), WithinRel(e, 1.0e-13));
    CHECK_THROWS_AS(run.density(0, 0, be, x), std::logic_error);  // part 2 holds its slot
  }
  CHECK_THROWS_AS(run.density_part(4), std::runtime_error);
}
