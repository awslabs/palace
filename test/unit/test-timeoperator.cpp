// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/gridfunction.hpp"
#include "fem/mesh.hpp"
#include "models/lumpedportoperator.hpp"
#include "models/spaceoperator.hpp"
#include "models/timeoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/filesystem.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

using namespace palace;
using namespace nlohmann;
using namespace Catch::Matchers;

namespace
{

auto LoadScaleParMesh(IoData &iodata, MPI_Comm world_comm)
{
  std::vector<std::unique_ptr<Mesh>> mesh_;
  std::vector<std::unique_ptr<mfem::ParMesh>> mfem_mesh;
  auto smesh = mesh::Load(iodata, world_comm);
  iodata.NondimensionalizeInputs(smesh);
  mfem_mesh.push_back(mesh::Partition(iodata, std::move(smesh), world_comm));
  mesh::RefineMesh(iodata, mfem_mesh);
  for (auto &m : mfem_mesh)
  {
    mesh_.push_back(std::make_unique<Mesh>(std::move(m)));
  }
  return mesh_;
}

}  // namespace

TEST_CASE("TimeOperator inductor flux linkage", "[timeoperator][Serial][Parallel][GPU]")
{
  // With GeneralizedAlpha (rho_inf = 1) the flux linkage state of an inductive lumped port
  // is exactly the trapezoid sum of the port voltage over the time steps. The other
  // integrators (SDIRK through ImplicitSolve, SUNDIALS through SUNImplicitSolve) differ
  // from the trapezoid sum by the discretization error, which must drop at second order in
  // dt.
  std::vector<TimeSteppingScheme> schemes = {TimeSteppingScheme::GEN_ALPHA,
                                             TimeSteppingScheme::RUNGE_KUTTA};
#if defined(MFEM_USE_SUNDIALS)
  // ARKODE and CVODE abort on MFEM's debug device. CVODE goes through the same Mult and
  // SUNImplicitSolve rows as ARKODE, in a fraction of the time.
  if (!mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
  {
    schemes.push_back(TimeSteppingScheme::CVODE);
  }
#endif
  const auto scheme = GENERATE_COPY(from_range(schemes));
  CAPTURE(scheme);

  MPI_Comm comm = Mpi::World();
  IoData iodata{Units(1.0e-6, 7.0)};
  iodata.model.mesh =
      fs::path(PALACE_TEST_DATA_DIR) / "lumpedport_mesh/cube_mesh_3_2_1_hex.msh";
  iodata.model.L0 = 1.0e-6;
  iodata.model.Lc = 7.0;
  iodata.model.crack_bdr_elements = false;
  iodata.solver.order = 1;
  iodata.problem.type = ProblemType::TRANSIENT;
  iodata.solver.transient.type = scheme;
  json domains_json = {
      {"Materials",
       json::array({json::object({{"Attributes", json::array({1, 2, 3, 4, 5, 6})},
                                  {"Permeability", 1.0},
                                  {"Permittivity", 1.0},
                                  {"LossTan", 0.0}})})}};
  iodata.domains = config::DomainData(domains_json);
  json boundaries_json = {
      {"LumpedPort", json::array({json::object({{"Index", 1},
                                                {"R", 50.0},
                                                {"Excitation", uint(1)},
                                                {"Attributes", json::array({1})},
                                                {"Direction", "+Y"}}),
                                  json::object({{"Index", 2},
                                                {"L", 1.0e-9},
                                                {"C", 1.0e-12},
                                                {"Attributes", json::array({9, 11})},
                                                {"Direction", "+Y"}})})}};
  iodata.boundaries = config::BoundaryData(boundaries_json);
  iodata.CheckConfiguration();

  auto mesh = LoadScaleParMesh(iodata, comm);
  SpaceOperator space_op(iodata, mesh);
  GridFunction E(space_op.GetNDSpace(), false);
  const auto &port = space_op.GetLumpedPortOp().GetPort(2);

  // Maximum difference between the flux state and the trapezoid sum of the port voltage
  // over t ∈ [0, 2], relative to the largest flux.
  auto FluxError = [&](double dt)
  {
    TimeOperator time_op(iodata, space_op, [](double t) { return std::cos(2.0 * t); });
    time_op.Init();
    auto voltage = [&]()
    {
      E.Real().SetFromTrueDofs(time_op.GetE());
      return port.GetVoltage(E).real();
    };
    auto flux = time_op.GetFluxLinkage();
    REQUIRE(flux.size() == 1);
    REQUIRE(flux.count(2) == 1);
    CHECK(flux.at(2) == 0.0);

    double t = 0.0, V_prev = voltage(), phi_ref = 0.0, phi_max = 0.0, err = 0.0;
    const int n_steps = static_cast<int>(std::round(2.0 / dt));
    for (int n = 0; n < n_steps; n++)
    {
      double h = dt;
      time_op.Step(t, h);
      const double V = voltage();
      phi_ref += 0.5 * dt * (V_prev + V);
      V_prev = V;
      phi_max = std::max(phi_max, std::abs(phi_ref));
      err = std::max(err, std::abs(time_op.GetFluxLinkage().at(2) - phi_ref));
    }
    REQUIRE(phi_max > 0.0);
    return err / phi_max;
  };

  const double err_coarse = FluxError(0.05), err_fine = FluxError(0.025);
  CAPTURE(err_coarse, err_fine);
  if (scheme == TimeSteppingScheme::GEN_ALPHA)
  {
    CHECK(err_coarse < 1.0e-12);
    CHECK(err_fine < 1.0e-12);
  }
  else
  {
    // Measured: 5.7e-3 and 1.4e-3 or less, a ratio of 4.
    CHECK(err_fine < 3.0e-3);
    CHECK(err_coarse > 3.0 * err_fine);
  }
}
