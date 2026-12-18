// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <sstream>
#include <tuple>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "models/waveportoperator.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/labels.hpp"
#include "utils/units.hpp"

namespace palace
{
using namespace Catch::Matchers;

std::complex<double> RefWavePortPower(const MaterialOperator &mat_op,
                                      const mfem::Array<int> &attr_list, GridFunction &E,
                                      GridFunction &B)
{
  auto &nd_fespace = *E.ParFESpace();
  const auto &mesh = *nd_fespace.GetParMesh();
  BdrSurfaceCurrentVectorCoefficient nxHr_func(B.Real(), mat_op);
  BdrSurfaceCurrentVectorCoefficient nxHi_func(B.Imag(), mat_op);
  int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> attr_marker = mesh::AttrToMarker(bdr_attr_max, attr_list);
  std::complex<double> dot;
  {
    mfem::LinearForm pr(&nd_fespace);
    pr.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(nxHr_func), attr_marker);
    pr.UseFastAssembly(false);
    pr.UseDevice(false);
    pr.Assemble();
    pr.UseDevice(true);
    dot = -(pr * E.Real()) - std::complex<double>(0.0, 1.0) * (pr * E.Imag());
  }
  {
    mfem::LinearForm pi(&nd_fespace);
    pi.AddBoundaryIntegrator(new VectorFEBoundaryLFIntegrator(nxHi_func), attr_marker);
    pi.UseFastAssembly(false);
    pi.UseDevice(false);
    pi.Assemble();
    pi.UseDevice(true);
    dot += -(pi * E.Imag()) + std::complex<double>(0.0, 1.0) * (pi * E.Real());
  }
  Mpi::GlobalSum(1, &dot, nd_fespace.GetComm());
  return dot;
}

// Expose private WavePortOperator::Initialize so tests can drive a single port without
// needing the full simulation harness (and without const_cast around GetPort()).
struct ExposedWavePortOperator : public WavePortOperator
{
  using WavePortOperator::Initialize;
  using WavePortOperator::WavePortOperator;
};

// Validate WavePortData::GetCharacteristicImpedance against the analytical TE10
// rectangular-waveguide power-voltage impedance.
//
//   Z_PV(TE10) = 2 · (b/a) · Z_TE,    Z_TE = η₀ / √(1 − (fc/f)²),    fc = c / (2a)
//
// This is the standard convention for power-voltage impedance with the voltage
// path taken across the narrow dimension at the broadside center (where E is
// maximum). The factor of 2 over (b/a)·Z_TE comes from the integration of
// sin²(πy/a) over the broadside, contributing a/2 to the power integral.
//
// Reference: Pozar, "Microwave Engineering" (4th ed.), Sec. 3.3 / Table 3.1
// (equivalent voltage / current / impedance for waveguide modes).
TEST_CASE("WavePort TE10 Z_PV", "[waveportimpedance][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();

  // WR-90 rectangular waveguide, broadside a, narrow side b, length L. Vacuum-
  // filled. Frequency 10 GHz, well above the TE10 cutoff fc = c/(2a) ≈ 6.56 GHz.
  // Match the SolveRectangularModes pattern: mesh coords in meters, Units(1,1)
  // so the nondimensionalization is identity.
  const double a_m = 22.86e-3;  // broadside (along y)
  const double b_m = 10.16e-3;  // narrow side (along z)
  const double L_m = 10.0e-3;   // waveguide propagation length (along x)
  const double f_GHz = 10.0;

  // Build a 3D rectangular box. MakeCartesian3D face-attribute convention:
  //   1 = bottom (z=0), 2 = front (y=0), 3 = right (x=L),
  //   4 = back (y=ly),  5 = left (x=0),  6 = top (z=lz).
  // We place the wave port on face 5 (x=0); PEC on the other five faces.
  // Use a moderately fine mesh so the line integral converges within ~1%.
  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(8, 8, 4, mfem::Element::TETRAHEDRON, L_m, a_m, b_m));

  // Refine only part of the port-adjacent layer. This creates hanging edges on the port
  // surface and makes the impedance check exercise both NC boundary remapping and direct
  // VoltagePath evaluation on the extracted port field.
  mfem::Array<int> refinements;
  mfem::Vector center(3);
  for (int element = 0; element < serial_mesh->GetNE(); element++)
  {
    auto *transformation = serial_mesh->GetElementTransformation(element);
    const auto &ip = mfem::Geometries.GetCenter(transformation->GetGeometryType());
    transformation->Transform(ip, center);
    if (center[0] < L_m / 8.0 && center[1] < a_m / 2.0 && center[2] < b_m / 2.0)
    {
      refinements.Append(element);
    }
  }
  REQUIRE(refinements.Size() > 0);
  serial_mesh->EnsureNCMesh(true);
  serial_mesh->GeneralRefinement(refinements);
  REQUIRE(serial_mesh->Nonconforming());

  Units units(1.0, 1.0);
  IoData iodata(units);
  iodata.model.L0 = 1.0;  // Mesh coordinates are in raw meters.
  iodata.model.Lc = 1.0;

  // Vacuum domain.
  auto &material = iodata.domains.materials.emplace_back();
  material.attributes = {1};
  material.epsilon_r.s = {1.0, 1.0, 1.0};
  material.mu_r.s = {1.0, 1.0, 1.0};

  // PEC walls (everything except the port face 5).
  iodata.boundaries.pec.attributes = {1, 2, 3, 4, 6};

  // Wave port at face 5 (x=0). Voltage path across the narrow dimension at the
  // broadside center: from (0, a/2, 0) to (0, a/2, b). At this y-location the
  // TE10 E-field amplitude E_y = E_0·sin(π/2) = E_0 (its peak), so the line
  // integral V = E_0·b directly. Coordinates in meters (matching mesh units).
  auto &wave = iodata.boundaries.waveport.try_emplace(1).first->second;
  wave.attributes = {5};
  wave.mode_idx = 1;
  wave.excitation = 0;
  wave.active = true;
  wave.voltage_path = {{0.0, a_m / 2.0, 0.0}, {0.0, a_m / 2.0, b_m}};
  wave.eig_tol = 1.0e-8;
  wave.ksp_tol = 1.0e-8;
  wave.ksp_max_its = 100;
  // Mirror the formula used by IoData::CheckConfiguration for eigenmode.max_size.
  wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);

  iodata.solver.order = 2;
  iodata.solver.linear.tol = 1.0e-8;
  iodata.solver.linear.max_it = 200;
  iodata.problem.type = ProblemType::DRIVEN;

  // Nondimensionalize and build mesh / FE spaces.
  iodata.NondimensionalizeInputs(serial_mesh);
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  iodata.CheckConfiguration();
  Mesh palace_mesh(std::move(par_mesh));

  auto nd_fec =
      std::make_unique<mfem::ND_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  auto h1_fec =
      std::make_unique<mfem::H1_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  FiniteElementSpace nd_fespace_palace(palace_mesh, nd_fec.get());
  FiniteElementSpace h1_fespace_palace(palace_mesh, h1_fec.get());
  MaterialOperator mat_op(iodata, palace_mesh);

  // Construct the WavePortOperator (which builds the WavePortData internally).
  ExposedWavePortOperator wave_port_op(iodata, mat_op, nd_fespace_palace.Get(),
                                       h1_fespace_palace.Get());
  wave_port_op.SetSuppressOutput(true);

  // Initialize the modes at the test frequency. Internal units: ω·tc.
  const double omega_nondim =
      2.0 * std::numbers::pi *
      iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
  wave_port_op.Initialize(omega_nondim);

  std::complex<double> Z_PV_nondim = wave_port_op.GetPort(1).GetCharacteristicImpedance();
  // Dimensionalize: Z_PV in physical Ω = Z_PV_nondim · Z₀ (Z₀ = 376.73 Ω is the
  // internal-to-physical impedance scale factor).
  const double Z_PV_ohm = Z_PV_nondim.real() * electromagnetics::Z0_;

  // Analytical TE10 Z_PV:
  const double c0 = electromagnetics::c0_;
  const double f_Hz = f_GHz * 1.0e9;
  const double fc_Hz = c0 / (2.0 * a_m);
  const double Z_TE = electromagnetics::Z0_ / std::sqrt(1.0 - std::pow(fc_Hz / f_Hz, 2));
  const double Z_PV_analytical = 2.0 * (b_m / a_m) * Z_TE;

  CAPTURE(Z_PV_ohm, Z_PV_analytical);

  CHECK_THAT(Z_PV_ohm, WithinRel(Z_PV_analytical, 1.0e-3));

  // The port voltage line integral is linear in the field, so it scales with the sqrt(2)
  // driven amplitude. Check it with an exactly representable uniform field, since an
  // interpolated modal coefficient need not reproduce the stored NC submesh mode.
  const auto &port = wave_port_op.GetPort(1);
  GridFunction field(nd_fespace_palace, true);
  mfem::Vector value(3);
  value = 0.0;
  value(2) = 1.0;
  mfem::VectorConstantCoefficient coeff(value);
  field.Real().ProjectCoefficient(coeff);
  field.Imag().ProjectCoefficient(coeff);
  const std::complex<double> voltage(b_m, b_m);  // Integral of (1+i) along the z path.
  CHECK_THAT(std::abs(port.GetVoltage(field) - voltage), WithinAbs(0.0, 1.0e-10 * b_m));
  field.Real() *= std::numbers::sqrt2;
  field.Imag() *= std::numbers::sqrt2;
  CHECK_THAT(std::abs(port.GetVoltage(field) - std::numbers::sqrt2 * voltage),
             WithinAbs(0.0, 1.0e-10 * b_m));
  CHECK_THAT(Z_PV_nondim.real(),
             WithinRel(std::norm(port.GetExcitationVoltage()), 1.0e-12));
}

// Validate WavePortData::GetModePolaritySign returns the expected sign for the TE10
// mode in a rectangular waveguide. We use distinct PEC attributes for the y=0 and
// y=a broadside walls. The convention is (high, low) = (signal terminal, ground
// terminal) — E should point from high to low. TE10 has E = E_0·sin(πy/a)·ŷ which
// is +y-aligned, so naming y=0 as "signal" (high) and y=a as "ground" (low) gives a
// (high → low) direction of +y, matching the field, sign = +1. Swapping the two
// attribute roles flips the expected sign to -1.
TEST_CASE("WavePort port power", "[waveportimpedance][Serial][GPU]")
{
  MPI_Comm comm = Mpi::World();

  const double a_m = 22.86e-3, b_m = 10.16e-3, L_m = 10.0e-3;

  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(6, 6, 4, mfem::Element::TETRAHEDRON, L_m, a_m, b_m));

  Units units(1.0, 1.0);
  IoData iodata(units);
  iodata.model.L0 = 1.0;
  iodata.model.Lc = 1.0;

  auto &material = iodata.domains.materials.emplace_back();
  material.attributes = {1};
  material.epsilon_r.s = {2.5, 1.7, 1.3};
  material.mu_r.s = {1.1, 1.2, 1.4};

  iodata.boundaries.pec.attributes = {1, 2, 3, 4, 6};

  auto &wave = iodata.boundaries.waveport.try_emplace(1).first->second;
  wave.attributes = {5};
  wave.mode_idx = 1;
  wave.excitation = 0;
  wave.active = true;
  wave.eig_tol = 1.0e-8;
  wave.ksp_tol = 1.0e-8;
  wave.ksp_max_its = 100;
  wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);

  iodata.solver.order = 2;
  iodata.solver.linear.tol = 1.0e-8;
  iodata.solver.linear.max_it = 200;
  iodata.problem.type = ProblemType::DRIVEN;

  iodata.NondimensionalizeInputs(serial_mesh);
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  iodata.CheckConfiguration();
  Mesh palace_mesh(std::move(par_mesh));

  auto nd_fec =
      std::make_unique<mfem::ND_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  auto rt_fec = std::make_unique<mfem::RT_FECollection>(iodata.solver.order - 1,
                                                        palace_mesh.Dimension());
  auto h1_fec =
      std::make_unique<mfem::H1_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  FiniteElementSpace nd_fespace_palace(palace_mesh, nd_fec.get());
  FiniteElementSpace rt_fespace_palace(palace_mesh, rt_fec.get());
  FiniteElementSpace h1_fespace_palace(palace_mesh, h1_fec.get());
  MaterialOperator mat_op(iodata, palace_mesh);

  WavePortOperator wave_port_op(iodata, mat_op, nd_fespace_palace.Get(),
                                h1_fespace_palace.Get());
  wave_port_op.SetSuppressOutput(true);

  GridFunction E(nd_fespace_palace, true), B(rt_fespace_palace, true);
  mfem::VectorFunctionCoefficient fer(3,
                                      [](const mfem::Vector &x, mfem::Vector &v)
                                      {
                                        v(0) = std::sin(2.0 * x(1)) + x(2);
                                        v(1) = std::cos(x(0) + x(2));
                                        v(2) = x(0) * x(1) + 0.25;
                                      });
  mfem::VectorFunctionCoefficient fei(3,
                                      [](const mfem::Vector &x, mfem::Vector &v)
                                      {
                                        v(0) = x(1) * x(2) - 0.1;
                                        v(1) = std::sin(1.5 * x(0)) - x(2);
                                        v(2) = std::cos(x(1)) + x(0) * x(0);
                                      });
  mfem::VectorFunctionCoefficient fbr(3,
                                      [](const mfem::Vector &x, mfem::Vector &v)
                                      {
                                        v(0) = x(1) - 0.3 * x(2);
                                        v(1) = std::sin(x(2)) + 0.5;
                                        v(2) = std::cos(x(0)) - x(1) * x(2);
                                      });
  mfem::VectorFunctionCoefficient fbi(3,
                                      [](const mfem::Vector &x, mfem::Vector &v)
                                      {
                                        v(0) = 0.2 + x(0) * x(2);
                                        v(1) = x(0) - std::cos(x(1));
                                        v(2) = std::sin(x(0) + x(1));
                                      });
  E.Real().ProjectCoefficient(fer);
  E.Imag().ProjectCoefficient(fei);
  B.Real().ProjectCoefficient(fbr);
  B.Imag().ProjectCoefficient(fbi);

  // GetPower returns the time-averaged complex power 1/2 ∫ (E x H⋆) ⋅ n dS of the complex
  // peak phasors; RefWavePortPower evaluates the raw overlap ∫ (E x H⋆) ⋅ n dS.
  auto ref = 0.5 * RefWavePortPower(mat_op, wave_port_op.GetPort(1).GetAttrList(), E, B);
  auto val = wave_port_op.GetPort(1).GetPower(E, B);
  CAPTURE(ref, val);
  CHECK_THAT(val.real(), WithinRel(ref.real(), 1.0e-10));
  CHECK_THAT(val.imag(), WithinRel(ref.imag(), 1.0e-10));
}

TEST_CASE("WavePort TE10 mode polarity sign", "[waveportimpedance][Serial]")
{
  MPI_Comm comm = Mpi::World();

  const double a_m = 22.86e-3, b_m = 10.16e-3, L_m = 10.0e-3;
  const double f_GHz = 10.0;

  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(8, 8, 4, mfem::Element::TETRAHEDRON, L_m, a_m, b_m));

  Units units(1.0, 1.0);
  IoData iodata(units);
  iodata.model.L0 = 1.0;
  iodata.model.Lc = 1.0;

  auto &material = iodata.domains.materials.emplace_back();
  material.attributes = {1};
  material.epsilon_r.s = {1.0, 1.0, 1.0};
  material.mu_r.s = {1.0, 1.0, 1.0};

  // PEC walls (everything except port at face 5). Same as the Z_PV test; we don't
  // need separate physical attributes here because GetModePolaritySign matches
  // against the parent boundary attribute, which is already distinct for each face
  // of MakeCartesian3D.
  iodata.boundaries.pec.attributes = {1, 2, 3, 4, 6};

  auto &wave = iodata.boundaries.waveport.try_emplace(1).first->second;
  wave.attributes = {5};
  wave.mode_idx = 1;
  wave.excitation = 0;
  wave.active = true;
  wave.eig_tol = 1.0e-8;
  wave.ksp_tol = 1.0e-8;
  wave.ksp_max_its = 100;
  // Mirror the formula used by IoData::CheckConfiguration for eigenmode.max_size.
  wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);

  iodata.solver.order = 2;
  iodata.solver.linear.tol = 1.0e-8;
  iodata.solver.linear.max_it = 200;
  iodata.problem.type = ProblemType::DRIVEN;

  iodata.NondimensionalizeInputs(serial_mesh);
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  iodata.CheckConfiguration();
  Mesh palace_mesh(std::move(par_mesh));

  auto nd_fec =
      std::make_unique<mfem::ND_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  auto h1_fec =
      std::make_unique<mfem::H1_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  FiniteElementSpace nd_fespace_palace(palace_mesh, nd_fec.get());
  FiniteElementSpace h1_fespace_palace(palace_mesh, h1_fec.get());
  MaterialOperator mat_op(iodata, palace_mesh);

  ExposedWavePortOperator wave_port_op(iodata, mat_op, nd_fespace_palace.Get(),
                                       h1_fespace_palace.Get());
  wave_port_op.SetSuppressOutput(true);

  const double omega_nondim =
      2.0 * std::numbers::pi *
      iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
  wave_port_op.Initialize(omega_nondim);

  // MakeCartesian3D face attributes: 2 = y=0 (broadside), 4 = y=a (broadside). TE10
  // has E = E_0·sin(πy/a)·ŷ pointing in +y. With (high, low) = (y=0, y=a) the
  // expected (high → low) direction is +y, matching the field → sign = +1. Swapping
  // gives (high → low) = -y, opposite the field → sign = -1.
  const auto &port = wave_port_op.GetPort(1);
  CHECK(port.GetModePolaritySign(/*high_attr=*/2, /*low_attr=*/4) == +1);
  CHECK(port.GetModePolaritySign(/*high_attr=*/4, /*low_attr=*/2) == -1);
}

TEST_CASE("WavePort anisotropic mode ordering", "[waveportimpedance][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();

  // WR-28 guide propagating along z. The dominant TE10 mode has E along y and H along x.
  const double a_m = 7.112e-3;
  const double b_m = 3.556e-3;
  const double L_m = 8.0e-3;
  const double f_GHz = 20.0;

  auto solve_kn =
      [&](const std::array<double, 3> &mu_r, const std::array<double, 3> &epsilon_r)
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(8, 4, 2, mfem::Element::TETRAHEDRON, a_m, b_m, L_m));

    Units units(1.0, 1.0);
    IoData iodata(units);
    iodata.model.L0 = 1.0;
    iodata.model.Lc = 1.0;

    auto &material = iodata.domains.materials.emplace_back();
    material.attributes = {1};
    material.mu_r.s = mu_r;
    material.epsilon_r.s = epsilon_r;

    // MakeCartesian3D face 1 is z=0; use it as the port and make all other faces PEC.
    iodata.boundaries.pec.attributes = {2, 3, 4, 5, 6};
    auto &wave = iodata.boundaries.waveport.try_emplace(1).first->second;
    wave.attributes = {1};
    wave.mode_idx = 1;
    wave.active = true;
    wave.eig_tol = 1.0e-9;
    wave.ksp_tol = 1.0e-9;
    wave.ksp_max_its = 200;
    wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);

    iodata.solver.order = 1;
    iodata.solver.linear.tol = 1.0e-9;
    iodata.solver.linear.max_it = 200;
    iodata.problem.type = ProblemType::DRIVEN;

    iodata.NondimensionalizeInputs(serial_mesh);
    auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
    iodata.CheckConfiguration();
    Mesh palace_mesh(std::move(par_mesh));

    auto nd_fec = std::make_unique<mfem::ND_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    auto h1_fec = std::make_unique<mfem::H1_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    FiniteElementSpace nd_fespace(palace_mesh, nd_fec.get());
    FiniteElementSpace h1_fespace(palace_mesh, h1_fec.get());
    MaterialOperator mat_op(iodata, palace_mesh);

    ExposedWavePortOperator wave_port_op(iodata, mat_op, nd_fespace.Get(),
                                         h1_fespace.Get());
    wave_port_op.SetSuppressOutput(true);
    const double omega = 2.0 * std::numbers::pi *
                         iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
    wave_port_op.Initialize(omega);

    const double kn_scale =
        1.0 / iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    return wave_port_op.GetPort(1).kn0 * kn_scale;
  };

  const double k0 = 2.0 * std::numbers::pi * f_GHz * 1.0e9 / electromagnetics::c0_;
  const double kc = std::numbers::pi / a_m;
  auto te10_kn =
      [&](const std::array<double, 3> &mu_r, const std::array<double, 3> &epsilon_r)
  { return std::sqrt(mu_r[0] * epsilon_r[1] * k0 * k0 - (mu_r[0] / mu_r[2]) * kc * kc); };

  const std::array<double, 3> mu_r = {1.0, 1.0, 1.0};
  const std::array<double, 3> epsilon_r = {2.0, 4.0, 3.0};
  const auto kn = solve_kn(mu_r, epsilon_r);
  const double kn_ref = te10_kn(mu_r, epsilon_r);
  CAPTURE(kn, kn_ref);
  CHECK_THAT(kn.real(), WithinRel(kn_ref, 0.02));
  CHECK_THAT(kn.imag(), WithinAbs(0.0, 0.01 * kn_ref));
}

// The wave port cross-section problem lives on a boundary ParSubMesh, whose shared
// entities are collected from those of the parent ParMesh. For a parent constructed from
// the parts of an mfem::MeshPartitioner, as in mesh::DistributeMesh, the communication
// groups of the parent are not numbered in the same order on all processes, and MFEM's
// ParSubMesh used to pair different shared entities on different processes. The port
// finite element spaces were then inconsistent and gave spurious modes for some
// partitionings. Check that deliberately fragmented partitionings give the same TE10
// modes as the default one. This needs at least 3 processes (with 2, the parent has a
// single communication group), so the test runs at the regression rank count; without the
// fix, at least one of the partitionings fails on 4, 5, 6 and 8 processes.
TEST_CASE("WavePort modes with a fragmented mesh partitioning",
          "[waveportimpedance][Parallel][Regression]")
{
  MPI_Comm comm = Mpi::World();

  // Rectangular waveguide along y, broadside a along x and narrow side b along z, with
  // wave ports on the faces y=0 (attribute 2) and y=L (attribute 4), PEC elsewhere.
  const double a_m = 22.86e-3, b_m = 10.16e-3, L_m = 10.0e-3;
  const double f_GHz = 10.0;

  // Partition in blocks of consecutive elements cycling over the processes, or with the
  // default partitioning for block = 0.
  auto solve = [&](int block)
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON, a_m, L_m, b_m));

    Units units(1.0, 1.0);
    IoData iodata(units);
    iodata.model.L0 = 1.0;
    iodata.model.Lc = 1.0;
    auto &material = iodata.domains.materials.emplace_back();
    material.attributes = {1};
    material.epsilon_r.s = {1.0, 1.0, 1.0};
    material.mu_r.s = {1.0, 1.0, 1.0};
    iodata.boundaries.pec.attributes = {1, 3, 5, 6};
    for (const auto &[index, attr, y] : {std::tuple{1, 2, 0.0}, std::tuple{2, 4, L_m}})
    {
      auto &wave = iodata.boundaries.waveport.try_emplace(index).first->second;
      wave.attributes = {attr};
      wave.mode_idx = 1;
      wave.excitation = 0;
      wave.active = true;
      // Across the narrow side at the broadside center: Z_PV = 2 (b/a) Z_TE.
      wave.voltage_path = {{a_m / 2.0, y, 0.0}, {a_m / 2.0, y, b_m}};
      wave.eig_tol = 1.0e-10;
      wave.ksp_tol = 1.0e-10;
      wave.ksp_max_its = 200;
      wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);
    }
    iodata.solver.order = 2;
    iodata.solver.linear.tol = 1.0e-10;
    iodata.solver.linear.max_it = 200;
    iodata.problem.type = ProblemType::DRIVEN;
    iodata.NondimensionalizeInputs(serial_mesh);
    iodata.CheckConfiguration();

    std::unique_ptr<mfem::ParMesh> par_mesh;
    if (block > 0)
    {
      // Distribute the mesh as mesh::DistributeMesh does.
      const int size = Mpi::Size(comm);
      mfem::Array<int> partitioning(serial_mesh->GetNE());
      for (int e = 0; e < serial_mesh->GetNE(); e++)
      {
        partitioning[e] = (e / block) % size;
      }
      mfem::MeshPartitioner partitioner(*serial_mesh, size, partitioning.GetData());
      mfem::MeshPart part;
      partitioner.ExtractPart(Mpi::Rank(comm), part);
      std::stringstream fo;
      fo.precision(16);
      part.Print(fo);
      par_mesh = std::make_unique<mfem::ParMesh>(comm, fo, true, false, false);
    }
    else
    {
      par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
    }
    Mesh palace_mesh(std::move(par_mesh));
    auto nd_fec = std::make_unique<mfem::ND_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    auto h1_fec = std::make_unique<mfem::H1_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    FiniteElementSpace nd_fespace(palace_mesh, nd_fec.get());
    FiniteElementSpace h1_fespace(palace_mesh, h1_fec.get());
    MaterialOperator mat_op(iodata, palace_mesh);
    ExposedWavePortOperator wave_port_op(iodata, mat_op, nd_fespace.Get(),
                                         h1_fespace.Get());
    wave_port_op.SetSuppressOutput(true);
    const double omega = 2.0 * std::numbers::pi *
                         iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
    wave_port_op.Initialize(omega);
    const double kn_scale =
        1.0 / iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    std::array<std::pair<double, double>, 2> modes;
    for (int index : {1, 2})
    {
      const auto &port = wave_port_op.GetPort(index);
      modes[index - 1] = {port.kn0.real() * kn_scale,
                          port.GetCharacteristicImpedance().real() * electromagnetics::Z0_};
    }
    return modes;
  };

  // The default partitioning gives the TE10 mode.
  const auto ref = solve(0);
  const double k0 = 2.0 * std::numbers::pi * f_GHz * 1.0e9 / electromagnetics::c0_;
  const double kc = std::numbers::pi / a_m;
  const double Z_TE = electromagnetics::Z0_ * k0 / std::sqrt(k0 * k0 - kc * kc);
  for (int i = 0; i < 2; i++)
  {
    const auto [kn_ref, Z_ref] = ref[i];
    CAPTURE(i, kn_ref, Z_ref);
    CHECK_THAT(kn_ref, WithinRel(std::sqrt(k0 * k0 - kc * kc), 0.01));
    CHECK_THAT(Z_ref, WithinRel(2.0 * (b_m / a_m) * Z_TE, 0.01));
  }

  // Fragmented partitionings give the same discrete mode.
  for (int block : {5, 7, 11, 13})
  {
    const auto modes = solve(block);
    for (int i = 0; i < 2; i++)
    {
      const auto [kn_ref, Z_ref] = ref[i];
      const auto [kn, Z] = modes[i];
      CAPTURE(block, i, kn_ref, kn, Z_ref, Z);
      CHECK_THAT(kn, WithinRel(kn_ref, 1.0e-8));
      CHECK_THAT(Z, WithinRel(Z_ref, 1.0e-6));
    }
  }
}

// A process can have elements on a wave port but own none of its unknowns: MFEM gives a
// dof shared between processes to the lowest rank, so when all the edges and vertices of
// its port elements are shared with lower ranks, it has local port dofs but no true ones.
// PARPACK requires unknowns on every process of its communicator, so the mode solve must
// leave such a process out, while it still takes part in the collective calls and gets the
// mode on its elements. The hexahedron on the centre face of port 1 is on process 1, all
// the elements of the layers next to port 1 are on process 0 (and those of the layers
// beyond are on the other processes, if any): all the port edges and vertices of process 1
// are shared with process 0. The modes, solved by ARPACK, must be those of the default
// partitioning.
TEST_CASE("WavePort ARPACK modes with a process which owns no port unknowns",
          "[waveportimpedance][Parallel]")
{
#if !defined(PALACE_WITH_ARPACK)
  SKIP("Requires the ARPACK eigensolver");
#else
  MPI_Comm comm = Mpi::World();
  if (Mpi::Size(comm) < 2)
  {
    SKIP("Requires at least 2 processes");
  }

  // Rectangular guide along z of 3 x 3 x 4 hexahedra, broadside a along x and narrow side
  // b along y, with wave ports on the faces z = 0 (attribute 1) and z = L (attribute 6),
  // PEC elsewhere. Only TE10 propagates at 8 GHz.
  const double a_m = 0.03, b_m = 0.015, L_m = 0.04;
  const int nx = 3, ny = 3, nz = 4;
  const double f_GHz = 8.0;

  struct Result
  {
    std::array<std::pair<double, double>, 2> modes;  // kn, impedance of each port
    double w_full, w_scalar;                         // |g| ‖s‖² of the modal correction
  };
  auto solve = [&](bool no_port_unknowns)
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian3D(
        nx, ny, nz, mfem::Element::HEXAHEDRON, a_m, b_m, L_m, false));

    Units units(1.0, 1.0);
    IoData iodata(units);
    iodata.model.L0 = 1.0;
    iodata.model.Lc = 1.0;
    auto &material = iodata.domains.materials.emplace_back();
    material.attributes = {1};
    material.epsilon_r.s = {1.0, 1.0, 1.0};
    material.mu_r.s = {1.0, 1.0, 1.0};
    iodata.boundaries.pec.attributes = {2, 3, 4, 5};
    for (const auto &[index, attr, z] : {std::tuple{1, 1, 0.0}, std::tuple{2, 6, L_m}})
    {
      auto &wave = iodata.boundaries.waveport.try_emplace(index).first->second;
      wave.attributes = {attr};
      wave.mode_idx = 1;
      wave.excitation = 0;
      wave.active = true;
      wave.eigen_solver = EigenSolverBackend::ARPACK;
      // Across the narrow side at the broadside center: Z_PV = 2 (b/a) Z_TE.
      wave.voltage_path = {{a_m / 2.0, 0.0, z}, {a_m / 2.0, b_m, z}};
      wave.eig_tol = 1.0e-10;
      wave.ksp_tol = 1.0e-10;
      wave.ksp_max_its = 200;
      wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);
    }
    iodata.solver.order = 1;
    iodata.solver.linear.tol = 1.0e-10;
    iodata.solver.linear.max_it = 200;
    iodata.problem.type = ProblemType::DRIVEN;
    iodata.NondimensionalizeInputs(serial_mesh);
    iodata.CheckConfiguration();

    std::unique_ptr<mfem::ParMesh> par_mesh;
    if (no_port_unknowns)
    {
      // Distribute the mesh as mesh::DistributeMesh does, from a partitioning by element.
      const int size = Mpi::Size(comm);
      mfem::Array<int> partitioning(serial_mesh->GetNE());
      mfem::Vector center(3);
      int num_centre = 0;
      for (int e = 0; e < serial_mesh->GetNE(); e++)
      {
        auto *transformation = serial_mesh->GetElementTransformation(e);
        transformation->Transform(
            mfem::Geometries.GetCenter(transformation->GetGeometryType()), center);
        const int layer = static_cast<int>(center[2] / (L_m / nz));
        const bool centre_x = std::abs(center[0] - 0.5 * a_m) < a_m / (2 * nx);
        const bool centre_y = std::abs(center[1] - 0.5 * b_m) < b_m / (2 * ny);
        const bool centre = (layer == 0 && centre_x && centre_y);
        num_centre += centre;
        const int other = e % (size - 1);  // Ranks 0, 2, 3, ... of the far layers
        partitioning[e] = centre ? 1 : ((layer < 2 || other == 0) ? 0 : other + 1);
      }
      REQUIRE(num_centre == 1);
      mfem::MeshPartitioner partitioner(*serial_mesh, size, partitioning.GetData());
      mfem::MeshPart part;
      partitioner.ExtractPart(Mpi::Rank(comm), part);
      std::stringstream fo;
      fo.precision(16);
      part.Print(fo);
      par_mesh = std::make_unique<mfem::ParMesh>(comm, fo, true, false, false);
      if (Mpi::Rank(comm) == 1)
      {
        CHECK(par_mesh->GetNE() == 1);
      }
    }
    else
    {
      par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
    }
    Mesh palace_mesh(std::move(par_mesh));
    auto nd_fec = std::make_unique<mfem::ND_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    auto h1_fec = std::make_unique<mfem::H1_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    FiniteElementSpace nd_fespace(palace_mesh, nd_fec.get());
    FiniteElementSpace h1_fespace(palace_mesh, h1_fec.get());
    MaterialOperator mat_op(iodata, palace_mesh);
    ExposedWavePortOperator wave_port_op(iodata, mat_op, nd_fespace.Get(),
                                         h1_fespace.Get());
    wave_port_op.SetSuppressOutput(true);
    const double omega = 2.0 * std::numbers::pi *
                         iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
    wave_port_op.Initialize(omega);
    const double kn_scale =
        1.0 / iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    Result result;
    for (int index : {1, 2})
    {
      const auto &port = wave_port_op.GetPort(index);
      result.modes[index - 1] = {port.kn0.real() * kn_scale,
                                 port.GetCharacteristicImpedance().real() *
                                     electromagnetics::Z0_};
    }

    // The modal correction W = Σ g s sᵀ of port 1 does not depend on the scale and phase of
    // its mode, nor on the partitioning, and neither does the norm of its terms.
    mfem::Array<int> no_dbc_tdofs;
    const auto sample = wave_port_op.SampleModalCorrectionVectors(
        1, std::complex<double>(omega, 0.0), nd_fespace, no_dbc_tdofs);
    REQUIRE(sample.active);
    const double s_full = linalg::Norml2(comm, *sample.s_full);
    const double s_scalar = linalg::Norml2(comm, *sample.s_scalar);
    result.w_full = std::abs(sample.g_full) * s_full * s_full;
    result.w_scalar = std::abs(sample.g_scalar) * s_scalar * s_scalar;
    return result;
  };

  // The default partitioning gives the TE10 mode.
  const auto ref = solve(false);
  const double k0 = 2.0 * std::numbers::pi * f_GHz * 1.0e9 / electromagnetics::c0_;
  const double kc = std::numbers::pi / a_m;
  for (int i = 0; i < 2; i++)
  {
    CAPTURE(i, ref.modes[i].first);
    CHECK_THAT(ref.modes[i].first, WithinRel(std::sqrt(k0 * k0 - kc * kc), 0.1));
  }
  CHECK(ref.w_full > 0.0);
  CHECK(ref.w_scalar > 0.0);

  // The partitioning where a process owns none of the unknowns of port 1 gives the same.
  const auto result = solve(true);
  for (int i = 0; i < 2; i++)
  {
    const auto [kn_ref, Z_ref] = ref.modes[i];
    const auto [kn, Z] = result.modes[i];
    CAPTURE(i, kn_ref, kn, Z_ref, Z);
    CHECK_THAT(kn, WithinRel(kn_ref, 1.0e-8));
    CHECK_THAT(Z, WithinRel(Z_ref, 1.0e-6));
  }
  CAPTURE(ref.w_full, result.w_full, ref.w_scalar, result.w_scalar);
  CHECK_THAT(result.w_full, WithinRel(ref.w_full, 1.0e-6));
  CHECK_THAT(result.w_scalar, WithinRel(ref.w_scalar, 1.0e-6));
#endif
}

// Validate the COMPLEX-frequency wave-port cross-section solve
// (WavePortData::SolveKnComplex) against the closed-form TE10 propagation constant,
// evaluated at a genuinely complex frequency ω. For a lossless homogeneous guide k_n(ω) =
// √(εμ ω² − k_c²), k_c = π/a, is an EXACT analytic function of ω. The whole
// complex-wave-port path (used by the eigenmode nonlinear solve at ω = -i·λ) rests on
// SolveKnComplex reproducing this analytic continuation off the real axis — i.e. k_n(ω) for
// complex ω must equal √(εμ ω² − k_c²) to discretization error, NOT the real-ω value k_n(Re
// ω). This pins that down directly, independent of any cavity / eigenmode / Q
// considerations.
TEST_CASE("WavePortData TE10 at complex ω", "[waveportimpedance][Serial]")
{
  MPI_Comm comm = Mpi::World();

  // Same WR-90 vacuum guide as the Z_PV test. TE10 cutoff fc = c/(2a) ≈ 6.56 GHz.
  const double a_m = 22.86e-3;  // broadside (along y) — sets k_c = π/a
  const double b_m = 10.16e-3;  // narrow side (along z)
  const double L_m = 10.0e-3;   // propagation length (along x)

  auto serial_mesh = std::make_unique<mfem::Mesh>(
      mfem::Mesh::MakeCartesian3D(8, 8, 4, mfem::Element::TETRAHEDRON, L_m, a_m, b_m));

  Units units(1.0, 1.0);
  IoData iodata(units);
  iodata.model.L0 = 1.0;  // Mesh coordinates are in raw meters → k_n_nondim is in rad/m.
  iodata.model.Lc = 1.0;

  auto &material = iodata.domains.materials.emplace_back();
  material.attributes = {1};
  material.epsilon_r.s = {1.0, 1.0, 1.0};
  material.mu_r.s = {1.0, 1.0, 1.0};

  iodata.boundaries.pec.attributes = {1, 2, 3, 4, 6};

  auto &wave = iodata.boundaries.waveport.try_emplace(1).first->second;
  wave.attributes = {5};
  wave.mode_idx = 1;
  wave.excitation = 0;
  wave.active = true;
  wave.eig_tol = 1.0e-10;
  wave.ksp_tol = 1.0e-10;
  wave.ksp_max_its = 200;
  // Mirror the formula used by IoData::CheckConfiguration for eigenmode.max_size.
  wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);

  iodata.solver.order = 2;
  iodata.solver.linear.tol = 1.0e-10;
  iodata.solver.linear.max_it = 200;
  iodata.problem.type = ProblemType::DRIVEN;

  iodata.NondimensionalizeInputs(serial_mesh);
  auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
  iodata.CheckConfiguration();
  Mesh palace_mesh(std::move(par_mesh));

  auto nd_fec =
      std::make_unique<mfem::ND_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  auto h1_fec =
      std::make_unique<mfem::H1_FECollection>(iodata.solver.order, palace_mesh.Dimension());
  FiniteElementSpace nd_fespace_palace(palace_mesh, nd_fec.get());
  FiniteElementSpace h1_fespace_palace(palace_mesh, h1_fec.get());
  MaterialOperator mat_op(iodata, palace_mesh);

  WavePortOperator wave_port_op(iodata, mat_op, nd_fespace_palace.Get(),
                                h1_fespace_palace.Get());
  wave_port_op.SetSuppressOutput(true);
  auto &port = const_cast<WavePortData &>(wave_port_op.GetPort(1));

  // Closed-form TE10 propagation constant k_n(ω) = √(εμ ω² − k_c²). In this Units(1,1)
  // / Lc = 1 m setup the internal angular frequency is ω·tc with tc = Lc/c0, and k_n comes
  // back in rad/m. Build the analytic reference directly in physical (rad/m) units and
  // compare against the dimensionalized SolveKnComplex result k_n_phys = k_n_nondim ·
  // (1/Lc).
  const double c0 = electromagnetics::c0_;
  const double kc = std::numbers::pi / a_m;  // TE10 transverse cutoff wavenumber [rad/m]
  auto kn_closed_form = [&](std::complex<double> omega_rad_s) -> std::complex<double>
  {
    // k_n = √((ω/c)² − k_c²); principal branch gives Re(k_n) ≥ 0 (forward sheet).
    const std::complex<double> k0 = omega_rad_s / c0;
    return std::sqrt(k0 * k0 - kc * kc);
  };

  // Helper: nondimensional ω for a physical frequency f [GHz].
  auto omega_nd = [&](double f_GHz)
  {
    return 2.0 * std::numbers::pi *
           iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
  };
  // k_n scale factor (nondim → rad/m): kc_len = 1/Lc(meters).
  const double kn_scale = 1.0 / iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0);

  SECTION("real ω above cutoff")
  {
    const double f_GHz = 10.0;
    std::complex<double> kn_nd =
        port.SolveKnComplex(std::complex<double>(omega_nd(f_GHz), 0.0));
    const std::complex<double> kn_phys = kn_nd * kn_scale;
    const std::complex<double> kn_ref =
        kn_closed_form(2.0 * std::numbers::pi * f_GHz * 1.0e9);  // ≈ 158.24 rad/m, ~0 imag
    CAPTURE(kn_phys, kn_ref);
    CHECK_THAT(kn_phys.real(), WithinRel(kn_ref.real(), 1.0e-4));
    CHECK_THAT(kn_phys.imag(), WithinAbs(0.0, 1.0e-4 * kn_ref.real()));
  }

  SECTION("complex ω")
  {
    // Probe a genuinely complex frequency: f = 10 GHz with a 5% imaginary part (a Q≈10
    // quasinormal-mode-like point, ω = ω_r(1 + i/20)). The exact solve MUST track the
    // analytic continuation here — this is precisely where a real-ω evaluation (k_n at
    // Re ω) would differ by O(Im ω / Re ω) ~ 1/(2Q).
    const double f_r_GHz = 10.0;
    const std::complex<double> scale_c(1.0, 0.05);
    std::complex<double> kn_nd = port.SolveKnComplex(omega_nd(f_r_GHz) * scale_c);
    const std::complex<double> kn_phys = kn_nd * kn_scale;
    const std::complex<double> omega_rad_s =
        2.0 * std::numbers::pi * f_r_GHz * 1.0e9 * scale_c;
    const std::complex<double> kn_ref = kn_closed_form(omega_rad_s);
    CAPTURE(kn_phys, kn_ref);
    // Both real and imaginary parts must match the closed-form analytic continuation.
    CHECK_THAT(kn_phys.real(), WithinRel(kn_ref.real(), 1.0e-4));
    CHECK_THAT(kn_phys.imag(), WithinRel(kn_ref.imag(), 1.0e-4));
    // And the imaginary part must be genuinely nonzero (this is the whole point — the
    // complex-ω solve sees the off-axis dispersion that real-ω evaluation cannot).
    CHECK(std::abs(kn_ref.imag()) > 1.0);
  }

  SECTION("complex ω near cutoff")
  {
    // f_r just above cutoff (≈6.56 GHz) with loss: this is the branch-sensitive regime.
    // The principal-branch √ must give Re(k_n) ≥ 0 (forward / decaying sheet), matching the
    // closed form — guards against the wrong-Riemann-sheet hazard.
    const double f_r_GHz = 7.0;
    const std::complex<double> scale_c(1.0, 0.08);
    std::complex<double> kn_nd = port.SolveKnComplex(omega_nd(f_r_GHz) * scale_c);
    const std::complex<double> kn_phys = kn_nd * kn_scale;
    const std::complex<double> kn_ref =
        kn_closed_form(2.0 * std::numbers::pi * f_r_GHz * 1.0e9 * scale_c);
    CAPTURE(kn_phys, kn_ref);
    CHECK(kn_phys.real() >= 0.0);  // forward / decaying sheet
    CHECK_THAT(kn_phys.real(), WithinRel(kn_ref.real(), 1.0e-4));
    CHECK_THAT(kn_phys.imag(), WithinRel(kn_ref.imag(), 1.0e-4));
  }
}

// Validate the wave-port cross-section solve for a guide with a lossy (finite domain
// conductivity σ) fill against the closed-form dispersion with complex permittivity,
//
//   k_n(ω) = √(ω²μ(ε − iσ/ω) − k_c²) = √(ω²με − iωμσ − k_c²),
//
// which holds for BOTH the TE and TM modes of a homogeneous rectangular guide. The
// conduction current enters the 2D mode solver's two blocks with opposite signs (+iωσ in
// the transverse Att block, −iωσ in the normal Ann block, following the ∓ω²ε_c sign
// convention). A TE mode has no normal field component (e_n = 0), so it exercises only
// Att; a TM mode has e_n ≠ 0 and requires the Ann σ terms to be assembled consistently
// with Att — with σ missing from Ann (the historical gap), the degenerate TE11/TM11 pair
// splits into one correct root and one root missing its conduction loss, while TE10 stays
// correct. Checking BOTH members of the pair against the same closed form therefore pins
// the Ann σ assembly and the Att/Ann consistency regardless of how the degenerate pair is
// ordered. The complex-ω section additionally covers the Im(ω)·σ cross terms on the
// opposite slots (Re(±iωσ) = ∓wi·σ).
TEST_CASE("WavePortData lossy fill at real and complex ω", "[waveportimpedance][Serial]")
{
  MPI_Comm comm = Mpi::World();

  // WR-90 guide, uniformly filled with a weakly conducting dielectric. At 20 GHz,
  // σ/(ωε₀) ≈ 0.09, so the conduction term is a ~9% effect — far above discretization
  // error but small enough that the mode structure is unchanged. Cutoffs: TE10 6.56,
  // TE20 13.11, TE01 14.75, TE11/TM11 16.15 GHz (degenerate pair, modes 4 and 5).
  const double a_m = 22.86e-3;
  const double b_m = 10.16e-3;
  const double L_m = 10.0e-3;
  const double sigma_Sm = 0.1;
  const double f_GHz = 20.0;

  // The TM11 transverse wavenumber k_c = π√(1/a² + 1/b²) ≈ 338 rad/m is 2.5x the TE10
  // one; refine the port face beyond the TE10 tests' 8x8x4 for comparable accuracy.
  auto build_kn = [&](int mode_idx, std::complex<double> omega_scale)
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(4, 14, 8, mfem::Element::TETRAHEDRON, L_m, a_m, b_m));

    Units units(1.0, 1.0);
    IoData iodata(units);
    iodata.model.L0 = 1.0;
    iodata.model.Lc = 1.0;

    auto &material = iodata.domains.materials.emplace_back();
    material.attributes = {1};
    material.epsilon_r.s = {1.0, 1.0, 1.0};
    material.mu_r.s = {1.0, 1.0, 1.0};
    material.sigma.s = {sigma_Sm, sigma_Sm, sigma_Sm};

    iodata.boundaries.pec.attributes = {1, 2, 3, 4, 6};

    auto &wave = iodata.boundaries.waveport.try_emplace(1).first->second;
    wave.attributes = {5};
    wave.mode_idx = mode_idx;
    wave.excitation = 0;
    wave.active = true;
    wave.eig_tol = 1.0e-10;
    wave.ksp_tol = 1.0e-10;
    wave.ksp_max_its = 200;
    // Mirror the formula used by IoData::CheckConfiguration for eigenmode.max_size.
    wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);

    iodata.solver.order = 2;
    iodata.solver.linear.tol = 1.0e-10;
    iodata.solver.linear.max_it = 200;
    iodata.problem.type = ProblemType::DRIVEN;

    iodata.NondimensionalizeInputs(serial_mesh);
    auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
    iodata.CheckConfiguration();
    Mesh palace_mesh(std::move(par_mesh));

    auto nd_fec = std::make_unique<mfem::ND_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    auto h1_fec = std::make_unique<mfem::H1_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    FiniteElementSpace nd_fespace_palace(palace_mesh, nd_fec.get());
    FiniteElementSpace h1_fespace_palace(palace_mesh, h1_fec.get());
    MaterialOperator mat_op(iodata, palace_mesh);

    WavePortOperator wave_port_op(iodata, mat_op, nd_fespace_palace.Get(),
                                  h1_fespace_palace.Get());
    wave_port_op.SetSuppressOutput(true);
    auto &port = const_cast<WavePortData &>(wave_port_op.GetPort(1));

    const double omega_nd =
        2.0 * std::numbers::pi *
        iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
    const std::complex<double> kn_nd = port.SolveKnComplex(omega_nd * omega_scale);
    const double kn_scale =
        1.0 / iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0);
    return kn_nd * kn_scale;  // physical rad/m
  };

  const double c0 = electromagnetics::c0_;
  const double mu0 = 4.0e-7 * std::numbers::pi;
  auto kn_closed_form = [&](double kc, std::complex<double> omega_rad_s)
  {
    const std::complex<double> k0 = omega_rad_s / c0;
    return std::sqrt(
        k0 * k0 - std::complex<double>(0.0, 1.0) * omega_rad_s * mu0 * sigma_Sm - kc * kc);
  };
  const double kc_te10 = std::numbers::pi / a_m;
  const double kc_tm11 =
      std::numbers::pi * std::sqrt(1.0 / (a_m * a_m) + 1.0 / (b_m * b_m));
  const std::complex<double> omega_r(2.0 * std::numbers::pi * f_GHz * 1.0e9, 0.0);

  SECTION("TE10 (transverse only: validates Att +iωσ)")
  {
    const std::complex<double> kn = build_kn(1, {1.0, 0.0});
    const std::complex<double> kn_ref = kn_closed_form(kc_te10, omega_r);
    CAPTURE(kn, kn_ref);
    CHECK_THAT(kn.real(), WithinRel(kn_ref.real(), 1.0e-3));
    CHECK_THAT(kn.imag(), WithinRel(kn_ref.imag(), 1.0e-3));
    // The conduction loss must actually be there (Im(k_n) ≈ -19.9 rad/m at 20 GHz).
    CHECK(std::abs(kn.imag()) > 10.0);
  }

  SECTION("TE11/TM11 pair (normal component: validates Ann -iωσ and Att/Ann consistency)")
  {
    // Both members of the degenerate pair must satisfy the same closed form
    // (kn ≈ 249.4 - 31.7i rad/m); a σ term missing from Ann breaks exactly one of them.
    const std::complex<double> kn_ref = kn_closed_form(kc_tm11, omega_r);
    for (int mode_idx : {4, 5})
    {
      const std::complex<double> kn = build_kn(mode_idx, {1.0, 0.0});
      CAPTURE(mode_idx, kn, kn_ref);
      CHECK_THAT(kn.real(), WithinRel(kn_ref.real(), 5.0e-3));
      CHECK_THAT(kn.imag(), WithinRel(kn_ref.imag(), 5.0e-3));
    }
  }

  SECTION("TE11/TM11 pair at complex ω (validates the Im(ω)·σ cross terms)")
  {
    // ω = ω_r(1 + i/20): the σ cross terms Re(±iωσ) = ∓wi·σ land on the real slots of
    // Att/Ann and only contribute off the real-ω axis.
    const std::complex<double> scale_c(1.0, 0.05);
    const std::complex<double> kn_ref = kn_closed_form(kc_tm11, omega_r * scale_c);
    for (int mode_idx : {4, 5})
    {
      const std::complex<double> kn = build_kn(mode_idx, scale_c);
      CAPTURE(mode_idx, kn, kn_ref);
      CHECK_THAT(kn.real(), WithinRel(kn_ref.real(), 5.0e-3));
      CHECK_THAT(kn.imag(), WithinRel(kn_ref.imag(), 5.0e-3));
    }
  }
}

// A mu tensor with off-diagonal terms coupling the propagation axis to the transverse
// plane makes the fundamental mode acquire a longitudinal E_n != 0. The full n×H
// reconstruction applies the dense mu^-1 tensor and keeps the i∇ₜEₙ term, so its modal
// reaction R = sᵀe differs from the scalar-admittance reaction (∇ₜEₙ dropped); with
// isotropic mu the TE10 mode has E_n = 0 and the two agree. Pins the tensor mu^-1 path.
TEST_CASE("WavePort rotated-mu reconstruction", "[waveportimpedance][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();

  const double a_m = 22.86e-3, b_m = 10.16e-3, L_m = 10.0e-3;
  const double f_GHz = 20.0;

  auto reactions = [&](const std::array<double, 3> &mu_s,
                       const std::array<std::array<double, 3>, 3> &mu_v)
      -> std::pair<std::complex<double>, std::complex<double>>
  {
    auto serial_mesh = std::make_unique<mfem::Mesh>(
        mfem::Mesh::MakeCartesian3D(4, 14, 8, mfem::Element::TETRAHEDRON, L_m, a_m, b_m));

    Units units(1.0, 1.0);
    IoData iodata(units);
    iodata.model.L0 = 1.0;
    iodata.model.Lc = 1.0;

    auto &material = iodata.domains.materials.emplace_back();
    material.attributes = {1};
    material.epsilon_r.s = {1.0, 1.0, 1.0};
    material.mu_r.s = mu_s;
    material.mu_r.v = mu_v;

    iodata.boundaries.pec.attributes = {1, 2, 3, 4, 6};
    auto &wave = iodata.boundaries.waveport.try_emplace(1).first->second;
    wave.attributes = {5};
    wave.mode_idx = 1;
    wave.excitation = 0;
    wave.active = true;
    wave.eig_tol = 1.0e-9;
    wave.ksp_tol = 1.0e-9;
    wave.ksp_max_its = 200;
    wave.max_size = std::max(2 * wave.mode_idx, wave.mode_idx + 15);

    iodata.solver.order = 2;
    iodata.solver.linear.tol = 1.0e-9;
    iodata.solver.linear.max_it = 200;
    iodata.problem.type = ProblemType::DRIVEN;

    iodata.NondimensionalizeInputs(serial_mesh);
    auto par_mesh = std::make_unique<mfem::ParMesh>(comm, *serial_mesh);
    iodata.CheckConfiguration();
    Mesh palace_mesh(std::move(par_mesh));

    auto nd_fec = std::make_unique<mfem::ND_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    auto h1_fec = std::make_unique<mfem::H1_FECollection>(iodata.solver.order,
                                                          palace_mesh.Dimension());
    FiniteElementSpace nd_fespace(palace_mesh, nd_fec.get());
    FiniteElementSpace h1_fespace(palace_mesh, h1_fec.get());
    MaterialOperator mat_op(iodata, palace_mesh);

    ExposedWavePortOperator wave_port_op(iodata, mat_op, nd_fespace.Get(),
                                         h1_fespace.Get());
    wave_port_op.SetSuppressOutput(true);
    const double omega = 2.0 * std::numbers::pi *
                         iodata.units.Nondimensionalize<Units::ValueType::FREQUENCY>(f_GHz);
    wave_port_op.Initialize(omega);
    const auto &port = wave_port_op.GetPort(1);
    return {port.modal_reaction, port.modal_reaction_scalar};
  };

  // Identity principal axes (diagonal mu in the global frame).
  const std::array<std::array<double, 3>, 3> axes_id = {
      {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
  // Generic full-precision orthonormal frame (Euler ZYX 37deg, 24deg, 51deg): all
  // off-diagonals of the resulting mu tensor are nonzero, coupling the propagation axis to
  // the transverse plane.
  const std::array<std::array<double, 3>, 3> axes_rot = {
      {{0.7295898425157861, 0.5497853807416304, -0.4067366430758002},
       {-0.1262907808070951, 0.6928275726704907, 0.7099581630143076},
       {0.6721229801018, -0.4666111761095059, 0.5749127846454443}}};

  // Isotropic baseline: TE10 has E_n = 0, so the gradient term is absent and the full modal
  // reaction agrees with the scalar one to machine precision.
  const auto [R_iso, R_iso_scalar] = reactions({1.0, 1.0, 1.0}, axes_id);
  CAPTURE(R_iso, R_iso_scalar);
  CHECK(std::abs(R_iso) > 1.0e-8);
  CHECK_THAT(std::abs(R_iso - R_iso_scalar), WithinAbs(0.0, 1.0e-9 * std::abs(R_iso)));

  // Rotated mu: the induced E_n != 0 makes the reconstruction's i∇ₜEₙ term contribute, so
  // the full and scalar reactions differ well above the isotropic floor; both stay finite
  // and nonzero.
  const auto [R_rot, R_rot_scalar] = reactions({1.0, 3.0, 6.0}, axes_rot);
  CAPTURE(R_rot, R_rot_scalar);
  CHECK(std::isfinite(R_rot.real()));
  CHECK(std::isfinite(R_rot.imag()));
  CHECK(std::abs(R_rot) > 1.0e-8);
  CHECK(std::abs(R_rot_scalar) > 1.0e-8);
  CHECK(std::abs(R_rot - R_rot_scalar) > 1.0e-4 * std::abs(R_rot));
}

}  // namespace palace
