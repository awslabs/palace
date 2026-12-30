// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Test the near-to-far field transformations implemented in
// SurfacePostOperator.
//
// This test validates the far-field computation by setting up a known dipole
// field and comparing the computed far-field against analytical expectations.
//
// More specifically, we set up a time-harmonic Hertzian dipole aligned on the z
// axis, with fields:
//
// E_r = (p₀/(4πε₀r³)) * 2cos(θ) * (1 - ikr) * e^(ikr)
// E_θ = (p₀/(4πε₀r³)) * sin(θ) * (1 - ikr - k²r²) * e^(ikr)
// E_φ = 0
//
// H_r = 0
// H_θ = 0
// H_φ = iω/(4πε₀r²) * (1 - ikr) * e^(ikr)
//
// where k = 2π/λ = ω/c and p₀ is the dipole moment.

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <mfem/fem/coefficient.hpp>
#include <mfem/linalg/vector.hpp>
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/constants.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/units.hpp"

namespace palace
{
using namespace Catch;
using namespace electromagnetics;
using namespace Catch::Matchers;

namespace
{

// Compute the Cartesian components electric field of a time-harmonic dipole
// aligned on the z axis. The returned field is non-dimensionalized according to
// the provided units.
//
// We want the non-dimensional E field to mock a Palace-computed field.
std::array<std::complex<double>, 3> ComputeDipoleENonDim(const mfem::Vector &x_nondim,
                                                         const Units &units, double p0,
                                                         double freq_Hz)
{
  double r_nondim = x_nondim.Norml2();
  if (r_nondim < 1e-12)
    return {0.0, 0.0, 0.0};

  // Convert to spherical coordinates.
  double theta = std::acos(x_nondim(2) / r_nondim);
  double phi = std::atan2(x_nondim(1), x_nondim(0));
  double r = units.Dimensionalize<Units::ValueType::LENGTH>(r_nondim);

  double k = 2.0 * std::numbers::pi * freq_Hz / c0_;  // Wave number k = ω/c = 2πf/c.
  double kr = k * r;

  double factor = p0 / (4.0 * std::numbers::pi * epsilon0_ * r * r * r);
  std::complex<double> jkr(0, kr);
  std::complex<double> exp_jkr = std::exp(jkr);

  std::complex<double> Er = factor * 2.0 * std::cos(theta) * (1.0 - jkr) * exp_jkr;
  std::complex<double> Etheta = factor * std::sin(theta) * (1.0 - jkr - kr * kr) * exp_jkr;

  Er = units.Nondimensionalize<Units::ValueType::FIELD_E>(Er);
  Etheta = units.Nondimensionalize<Units::ValueType::FIELD_E>(Etheta);

  return {{Er * std::sin(theta) * std::cos(phi) + Etheta * std::cos(theta) * std::cos(phi),
           Er * std::sin(theta) * std::sin(phi) + Etheta * std::cos(theta) * std::sin(phi),
           Er * std::cos(theta) - Etheta * std::sin(theta)}};
}

std::array<std::complex<double>, 3> ComputeDipoleBNonDim(const mfem::Vector &x_nondim,
                                                         const Units &units, double p0,
                                                         double freq_Hz)
{
  double r_nondim = x_nondim.Norml2();
  if (r_nondim < 1e-12)
    return {0.0, 0.0, 0.0};

  // Convert to spherical coordinates.
  double theta = std::acos(x_nondim(2) / r_nondim);
  double phi = std::atan2(x_nondim(1), x_nondim(0));

  double r = units.Dimensionalize<Units::ValueType::LENGTH>(r_nondim);

  double omega_rad_per_sec = 2 * std::numbers::pi * freq_Hz;
  double k = omega_rad_per_sec / c0_;
  double kr = k * r;

  // The magnetic field has only φ component for z-directed dipole.
  std::complex<double> factor(0, omega_rad_per_sec * mu0_ * p0 /
                                     (4.0 * std::numbers::pi * r * r));
  std::complex<double> jkr(0, kr);
  std::complex<double> exp_jkr = std::exp(jkr);
  std::complex<double> Bphi = factor * std::sin(theta) * (1.0 - jkr) * exp_jkr;

  Bphi = units.Nondimensionalize<Units::ValueType::FIELD_B>(Bphi);

  return {{-Bphi * std::sin(phi), Bphi * std::cos(phi), 0.0}};
}

// Take the analytic limit for kr >> 1 of the equations for E above and return
// rE / exp(ijk). Note, this is dimensional.
std::array<std::complex<double>, 3> ComputeAnalyticalFarFieldrE(double theta, double phi,
                                                                double p0, double freq_Hz)
{
  double k = 2.0 * std::numbers::pi * freq_Hz / c0_;  // Wave number k = ω/c = 2πf/c
  double factor = k * k * p0 / (4.0 * std::numbers::pi * epsilon0_);

  // The only component that survives is the transverse (as expected for a wave).
  std::complex<double> E_theta(factor * std::sin(theta), 0);

  // Return in Cartesian coordinates.
  return {{E_theta * std::cos(theta) * std::cos(phi),
           E_theta * std::cos(theta) * std::sin(phi), -E_theta * std::sin(theta)}};
}

// Generate uniformly distributed test points on unit sphere.
std::vector<std::pair<double, double>> GenerateSphericalTestPoints()
{
  // Test constants.
  constexpr int num_theta = 32;
  constexpr int num_phi = 32;

  std::vector<std::pair<double, double>> thetaphis;
  thetaphis.reserve(num_theta * num_phi);

  for (int i = 0; i < num_theta; ++i)
  {
    double theta = acos(1.0 - 2.0 * i / (num_theta - 1.0));
    for (int j = 0; j < num_phi; ++j)
    {
      double phi = 2.0 * std::numbers::pi * j / num_phi;
      thetaphis.emplace_back(theta, phi);
    }
  }
  return thetaphis;
}

// Compare the implementation in SurfacePostOperator with the analytic
// expectation in ComputeAnalyticalFarFieldrE. Note, the agreement has to be up
// to a phase, so we compare the magnitudes along each direction. With a Floquet wave
// vector k_F = kF_over_k k (nondimensional), the fields are given as their periodic
// envelopes E exp(i k_F . x), as in a Floquet periodic simulation, and the far field is
// still the one of the physical fields.
void runFarFieldTest(double freq_Hz, std::unique_ptr<mfem::Mesh> serial_mesh,
                     const std::vector<int> &attributes,
                     const std::array<double, 3> &kF_over_k = {0.0, 0.0, 0.0})
{
  // Test constants.
  constexpr double atol = 1e-4;
  // The envelope is interpolated less accurately than the dipole fields, so the tolerance
  // is larger.
  const bool floquet = (kF_over_k[0] != 0.0 || kF_over_k[1] != 0.0 || kF_over_k[2] != 0.0);
  const double rtol = floquet ? 2e-4 : 1e-5;

  constexpr double p0 = 1e-9;  // Dipole moment [C⋅m]

  Units units(0.496, 1.453);  // Pick some arbitrary non-trivial units for testing

  // Initialize quadrature order for tests using granular constructors.
  constexpr int order = 3;  // Matches ND_FECollection order below
  fem::DefaultIntegrationOrder::p_trial = order;

  config::MaterialData material;
  material.attributes = {1};

  double omega_rad_per_time =
      2 * std::numbers::pi *
      units.Nondimensionalize<Units::ValueType::FREQUENCY>(freq_Hz / 1e9);

  // In nondimensional units, the speed of light in vacuum is 1 and k = omega.
  config::PeriodicBoundaryData periodic;
  std::array<double, 3> k_F;
  for (int d = 0; d < 3; d++)
  {
    k_F[d] = periodic.wave_vector[d] = kF_over_k[d] * omega_rad_per_time;
  }
  auto Envelope = [k_F](const mfem::Vector &x)
  {
    return std::exp(
        std::complex<double>(0.0, k_F[0] * x(0) + k_F[1] * x(1) + k_F[2] * x(2)));
  };

  config::BoundaryPostData postpro;
  postpro.farfield.attributes = attributes;
  postpro.farfield.thetaphis.emplace_back();

  auto comm = Mpi::World();

  // Read parallel mesh.
  const int dim = serial_mesh->Dimension();
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  mesh::Nondimensionalize(units, *par_mesh);
  Mesh palace_mesh(std::move(par_mesh));

  // Set up complex fields on Nédélec element space.
  mfem::ND_FECollection nd_fec(3, dim);  // Third order elements
  FiniteElementSpace nd_fespace(palace_mesh, &nd_fec);

  // We need lambdas to set up the fields because of the mfem ProjectCoefficient
  // interface.
  auto E_real = [=](const mfem::Vector &x, mfem::Vector &E)
  {
    auto E_complex = ComputeDipoleENonDim(x, units, p0, freq_Hz);
    const auto phase = Envelope(x);
    E(0) = std::real(E_complex[0] * phase);
    E(1) = std::real(E_complex[1] * phase);
    E(2) = std::real(E_complex[2] * phase);
  };

  auto E_imag = [=](const mfem::Vector &x, mfem::Vector &E)
  {
    auto E_complex = ComputeDipoleENonDim(x, units, p0, freq_Hz);
    const auto phase = Envelope(x);
    E(0) = std::imag(E_complex[0] * phase);
    E(1) = std::imag(E_complex[1] * phase);
    E(2) = std::imag(E_complex[2] * phase);
  };

  auto B_real = [=](const mfem::Vector &x, mfem::Vector &B)
  {
    auto B_complex = ComputeDipoleBNonDim(x, units, p0, freq_Hz);
    const auto phase = Envelope(x);
    B(0) = std::real(B_complex[0] * phase);
    B(1) = std::real(B_complex[1] * phase);
    B(2) = std::real(B_complex[2] * phase);
  };

  auto B_imag = [=](const mfem::Vector &x, mfem::Vector &B)
  {
    auto B_complex = ComputeDipoleBNonDim(x, units, p0, freq_Hz);
    const auto phase = Envelope(x);
    B(0) = std::imag(B_complex[0] * phase);
    B(1) = std::imag(B_complex[1] * phase);
    B(2) = std::imag(B_complex[2] * phase);
  };

  bool complex = true;
  GridFunction E_field(nd_fespace, complex);
  mfem::VectorFunctionCoefficient Ereal(dim, E_real);
  mfem::VectorFunctionCoefficient Eimag(dim, E_imag);
  E_field.Real().ProjectCoefficient(Ereal);
  E_field.Imag().ProjectCoefficient(Eimag);

  GridFunction B_field(nd_fespace, complex);
  mfem::VectorFunctionCoefficient Breal(dim, B_real);
  mfem::VectorFunctionCoefficient Bimag(dim, B_imag);
  B_field.Real().ProjectCoefficient(Breal);
  B_field.Imag().ProjectCoefficient(Bimag);

  // Setup Palace operators for far-field computation.
  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);
  SurfacePostOperator surf_post_op(postpro, ProblemType::DRIVEN, mat_op, nd_fespace,
                                   nd_fespace);

  constexpr double omega_im = 0.0;
  auto CheckFarField = [&](const std::vector<std::pair<double, double>> &thetaphis)
  {
    auto rE_computed = surf_post_op.GetFarFieldrE(thetaphis, E_field, B_field,
                                                  {omega_rad_per_time, omega_im});
    REQUIRE(rE_computed.size() == thetaphis.size());
    for (std::size_t i = 0; i < thetaphis.size(); i++)
    {
      const auto &E_phys = units.Dimensionalize<Units::ValueType::VOLTAGE>(rE_computed[i]);
      const auto &[theta, phi] = thetaphis[i];
      auto rE_far = ComputeAnalyticalFarFieldrE(theta, phi, p0, freq_Hz);

      for (std::size_t j = 0; j < dim; j++)
      {
        // The agreement has to be up to a phase, so we compare the absolute values.
        CHECK_THAT(std::abs(E_phys[j]),
                   WithinRel(std::abs(rE_far[j]), rtol) || WithinAbs(0.0, atol));
      }
    }
  };

  CheckFarField(GenerateSphericalTestPoints());
  if (floquet)
  {
    // Without the Floquet phase, the integral of the envelopes is not the far field of the
    // dipole. The directions where the far field is below 1e-3 of its maximum (near the
    // axis of the dipole) are left out, where the relative error is not meaningful.
    MaterialOperator mat_op_0({material}, config::PeriodicBoundaryData{},
                              ProblemType::DRIVEN, palace_mesh);
    SurfacePostOperator surf_post_op_0(postpro, ProblemType::DRIVEN, mat_op_0, nd_fespace,
                                       nd_fespace);
    const auto thetaphis = GenerateSphericalTestPoints();
    auto rE_0 = surf_post_op_0.GetFarFieldrE(thetaphis, E_field, B_field,
                                             {omega_rad_per_time, omega_im});
    std::vector<double> num(thetaphis.size(), 0.0), den(thetaphis.size(), 0.0);
    double den_max = 0.0;
    for (std::size_t i = 0; i < thetaphis.size(); i++)
    {
      const auto &[theta, phi] = thetaphis[i];
      const auto rE_far = ComputeAnalyticalFarFieldrE(theta, phi, p0, freq_Hz);
      const auto E_phys = units.Dimensionalize<Units::ValueType::VOLTAGE>(rE_0[i]);
      for (int j = 0; j < 3; j++)
      {
        num[i] += std::pow(std::abs(E_phys[j]) - std::abs(rE_far[j]), 2);
        den[i] += std::norm(rE_far[j]);
      }
      den_max = std::max(den_max, den[i]);
    }
    double max_rel = 0.0;
    for (std::size_t i = 0; i < thetaphis.size(); i++)
    {
      if (den[i] > 1.0e-6 * den_max)
      {
        max_rel = std::max(max_rel, std::sqrt(num[i] / den[i]));
      }
    }
    CHECK(max_rel > 0.1);
  }
  // Observation directions are part of the assembled libCEED functional. A second call
  // with a different-sized set must rebuild the cached functional rather than silently
  // returning values for the first call's directions.
  CheckFarField({{0.27, 0.41}, {1.03, 2.17}, {2.35, 5.02}});
}

TEST_CASE("Dipole field implementation", "[strattonchu][Serial]")
{
  // Test constants.
  constexpr double atol = 1e-4;
  constexpr double rtol = 1e-7;

  // Check that the ComputeAnalyticalFarFieldrE is the limit ComputeDipoleENonDim
  // by evaluating some points with large radii. The agreement has to be up to a
  // phase, so we check the absolute value.
  double p0 = 1e-9;
  double freq_Hz = 50e6;

  Units units(1.0, 1.0);
  double k = 2.0 * std::numbers::pi * freq_Hz / c0_;

  // Test at kr = 1000 (far-field regime) for various angles.
  double r = 1000.0 / k;
  std::vector<std::pair<double, double>> test_angles = {
      {std::numbers::pi / 6, 0.0},
      {std::numbers::pi / 3, std::numbers::pi / 4},
      {std::numbers::pi / 2, std::numbers::pi / 2},
      {2 * std::numbers::pi / 3, 3 * std::numbers::pi / 4}};

  for (const auto &[theta, phi] : test_angles)
  {
    mfem::Vector x(3);
    x(0) = r * std::sin(theta) * std::cos(phi);
    x(1) = r * std::sin(theta) * std::sin(phi);
    x(2) = r * std::cos(theta);

    // Compare near-field and far-field with physical units.
    auto E_near = units.Dimensionalize<Units::ValueType::FIELD_E>(
        ComputeDipoleENonDim(x, units, p0, freq_Hz));
    auto rE_far = ComputeAnalyticalFarFieldrE(theta, phi, p0, freq_Hz);

    for (int i = 0; i < 3; i++)
    {
      std::complex<double> rE_near = r * E_near[i];
      CHECK_THAT(std::abs(rE_far[i]),
                 WithinRel(std::abs(rE_near), atol) || WithinAbs(0.0, rtol));
    }
  }
}

TEST_CASE("PostOperator", "[strattonchu][Serial]")
{
  // This test checks the Stratton-Chu code using a non-trivial mesh:
  // 1. The outer boundary has multiple attributes.
  // 2. The mesh is offset with respect to the source.
  // 2. The outer boundary is not a sphere.

  double freq_Hz = GENERATE(35e6, 50e6);
  std::vector<int> attributes = {1, 2, 3, 4, 5, 6};

  // Make mesh for a cube [0, 1] x [0, 1] x [0, 1].
  int resolution = 20;
  std::unique_ptr<mfem::Mesh> serial_mesh =
      std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
          resolution, resolution, resolution, mfem::Element::TETRAHEDRON));

  // Offset the cube a little bit.
  serial_mesh->Transform(
      [](const mfem::Vector &x, mfem::Vector &p)
      {
        p = x;
        p(0) -= 0.25;
        p(1) -= 0.25;
        p(2) -= 0.25;
      });

  runFarFieldTest(freq_Hz, std::move(serial_mesh), attributes);
}

TEST_CASE("PostOperator with a Floquet wave vector", "[strattonchu][Serial]")
{
  // The fields are the periodic envelopes of the dipole fields, with an oblique Floquet
  // wave vector: the far field must be the one of the dipole.
  double freq_Hz = 50e6;
  std::vector<int> attributes = {1, 2, 3, 4, 5, 6};
  int resolution = 12;
  std::unique_ptr<mfem::Mesh> serial_mesh =
      std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
          resolution, resolution, resolution, mfem::Element::TETRAHEDRON));
  serial_mesh->Transform(
      [](const mfem::Vector &x, mfem::Vector &p)
      {
        p = x;
        p(0) -= 0.25;
        p(1) -= 0.25;
        p(2) -= 0.25;
      });
  runFarFieldTest(freq_Hz, std::move(serial_mesh), attributes, {0.4, -0.3, 0.0});
}

TEST_CASE("FarField surfaces must not lie on periodic boundaries", "[strattonchu][Serial]")
{
  // A far-field surface on a donor or receiver boundary of a periodic pair is rejected
  // from the configuration; any other surface is accepted, also one which touches the
  // periodic boundaries or spans the cell.
  using json = nlohmann::json;
  auto Check = [](const std::vector<int> &farfield_attributes)
  {
    IoData iodata{Units(1.0, 1.0)};
    iodata.boundaries = config::BoundaryData(json{
        {"Periodic",
         {{"BoundaryPairs", json::array({{{"DonorAttributes", json::array({1})},
                                          {"ReceiverAttributes", json::array({6})}}})}}},
        {"Postprocessing",
         {{"FarField",
           {{"Attributes", farfield_attributes},
            {"ThetaPhis", json::array({{0.0, 0.0}})}}}}}});
    iodata.CheckConfiguration();
  };
  CHECK_NOTHROW(Check({2}));
  CHECK_NOTHROW(Check({3, 7}));
  CHECK_THROWS_WITH(Check({1}), ContainsSubstring("FarField attribute 1"));
  CHECK_THROWS_WITH(Check({2, 6}), ContainsSubstring("FarField attribute 6"));
}

TEST_CASE("FarField interior surfaces need a side for every face",
          "[strattonchu][Serial][Parallel]")
{
  // Interior boundary elements on the planes z = 1/4 (attribute 7), z = 1/2 (attribute 8)
  // and z = 3/4 (attribute 9) of the unit cube. A single plane lies on the center of its
  // own bounding box, so the side its faces are traced from is undefined; two planes have
  // their center between them.
  config::MaterialData material;
  material.attributes = {1};
  config::PeriodicBoundaryData periodic;
  MPI_Comm comm = Mpi::World();
  mfem::Mesh smesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON);
  for (int f = 0; f < smesh.GetNumFaces(); f++)
  {
    int e1, e2;
    smesh.GetFaceElements(f, &e1, &e2);
    if (e1 < 0 || e2 < 0)
    {
      continue;
    }
    mfem::Vector c1(3), c2(3);
    smesh.GetElementCenter(e1, c1);
    smesh.GetElementCenter(e2, c2);
    const double z = 0.5 * (c1(2) + c2(2));
    if (std::abs(c1(2) - c2(2)) > 0.1)
    {
      auto *face_elem = smesh.GetFace(f)->Duplicate(&smesh);
      face_elem->SetAttribute(7 + static_cast<int>(std::round(4.0 * z)) - 1);
      smesh.AddBdrElement(face_elem);
    }
  }
  smesh.FinalizeTopology();
  smesh.Finalize();
  smesh.SetAttributes();
  smesh.EnsureNodes();
  Mesh palace_mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  mfem::ND_FECollection nd_fec(1, 3);
  FiniteElementSpace nd_fespace(palace_mesh, &nd_fec);
  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);
  auto Make = [&](const std::vector<int> &attributes)
  {
    config::BoundaryPostData postpro;
    postpro.farfield.attributes = attributes;
    postpro.farfield.thetaphis.emplace_back();
    SurfacePostOperator(postpro, ProblemType::DRIVEN, mat_op, nd_fespace, nd_fespace);
  };
  CHECK_THROWS_WITH(Make({8}), ContainsSubstring("lies on a plane through the center"));
  CHECK_THROWS_WITH(Make({7}), ContainsSubstring("lies on a plane through the center"));
  CHECK_NOTHROW(Make({7, 9}));
}

TEST_CASE("FarField constructor fails with anisotropic materials", "[strattonchu][Serial]")
{
  config::MaterialData material;
  material.attributes = {1};
  material.mu_r.s[0] = 2;  // Make it anisotropic.

  config::PeriodicBoundaryData periodic;

  config::BoundaryPostData postpro;
  postpro.farfield.attributes = {1};
  postpro.farfield.thetaphis.emplace_back();

  MPI_Comm comm = Mpi::World();
  std::unique_ptr<mfem::Mesh> serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON));
  const int dim = serial_mesh->Dimension();
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);

  Mesh palace_mesh(std::move(par_mesh));

  mfem::ND_FECollection nd_fec(1, dim);
  FiniteElementSpace nd_fespace(palace_mesh, &nd_fec);
  MaterialOperator mat_op({material}, periodic, ProblemType::DRIVEN, palace_mesh);

  CHECK_THROWS(
      SurfacePostOperator(postpro, ProblemType::DRIVEN, mat_op, nd_fespace, nd_fespace));
}

TEST_CASE("FarField rejects an attribute missing from the mesh",
          "[strattonchu][Serial][Parallel]")
{
  // The boundary attributes of the box are 1, 2, 3, 4, 5, and 8: 6 is below the largest one
  // and 9 above it.
  auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON);
  for (int i = 0; i < serial.GetNBE(); i++)
  {
    if (serial.GetBdrAttribute(i) == 6)
    {
      serial.SetBdrAttribute(i, 8);
    }
  }
  serial.SetAttributes();
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));

  config::MaterialData material;
  material.attributes = {1};
  MaterialOperator mat_op({material}, config::PeriodicBoundaryData{}, ProblemType::DRIVEN,
                          mesh);
  mfem::ND_FECollection nd_fec(1, 3);
  FiniteElementSpace nd_fespace(mesh, &nd_fec);

  auto Make = [&](int last)
  {
    config::BoundaryPostData postpro;
    postpro.farfield.attributes = {1, 2, 3, 4, 5, last};
    postpro.farfield.thetaphis.emplace_back();
    SurfacePostOperator(postpro, ProblemType::DRIVEN, mat_op, nd_fespace, nd_fespace);
  };
  CHECK_NOTHROW(Make(8));
  CHECK_THROWS_WITH(Make(6), ContainsSubstring("Unknown FarField boundary attribute 6!"));
  CHECK_THROWS_WITH(Make(9), ContainsSubstring("Unknown FarField boundary attribute 9!"));
}

}  // namespace
}  // namespace palace
