// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <memory>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/gridfunction.hpp"
#include "fem/mesh.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

namespace palace
{
using json = nlohmann::json;
using namespace Catch::Matchers;

namespace
{

// The unit cube as the cell of a lattice with the periods 1 along x and y, as a periodic
// mesh. The faces of the plane z = 0 in the strip 0.25 < y < 0.75, which goes through the
// cell along x, have the attribute 7 in the first quarter of x, 9 in the last, and 8
// between these. The other faces of this plane keep the attribute 1. The half y < 0.5 can
// be refined, with hanging vertices on the periodic boundaries. The oblique cell is sheared
// along x, so that its second period is (0.5, 1).
std::vector<std::unique_ptr<Mesh>> MakeCell(bool refined = false, bool oblique = false)
{
  auto serial_mesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON);
  for (int be = 0; be < serial_mesh.GetNBE(); be++)
  {
    if (serial_mesh.GetBdrAttribute(be) != 1)
    {
      continue;
    }
    mfem::Vector c(3);
    auto &T = *serial_mesh.GetBdrElementTransformation(be);
    T.Transform(mfem::Geometries.GetCenter(T.GetGeometryType()), c);
    if (std::abs(c(1) - 0.5) < 0.25)
    {
      serial_mesh.SetBdrAttribute(be, c(0) < 0.25 ? 7 : (c(0) < 0.75 ? 8 : 9));
    }
  }
  serial_mesh.SetAttributes();
  if (oblique)
  {
    serial_mesh.Transform(
        [](const mfem::Vector &x, mfem::Vector &p)
        {
          p = x;
          p(0) += 0.5 * x(1);
        });
  }
  const std::vector<mfem::Vector> translations = {
      mfem::Vector({1.0, 0.0, 0.0}), mfem::Vector({oblique ? 0.5 : 0.0, 1.0, 0.0})};
  auto periodic_mesh = mfem::Mesh::MakePeriodic(
      serial_mesh, serial_mesh.CreatePeriodicVertexMapping(translations));
  if (refined)
  {
    periodic_mesh.EnsureNCMesh();
    mfem::Array<int> elements;
    for (int e = 0; e < periodic_mesh.GetNE(); e++)
    {
      mfem::Vector c;
      periodic_mesh.GetElementCenter(e, c);
      if (c(1) < 0.5)
      {
        elements.Append(e);
      }
    }
    periodic_mesh.GeneralRefinement(elements, 1, 1);
  }
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(
      std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), periodic_mesh)));
  return mesh;
}

IoData MakeConfig(const std::array<double, 3> &k, double fref)
{
  json setup;
  setup["Problem"] = {{"Type", "Driven"}, {"Output", "test_output"}};
  setup["Model"] = {{"Mesh", "test.msh"}};
  setup["Domains"]["Materials"] = json::array({{{"Attributes", {1}}}});
  setup["Boundaries"] = json::object();
  setup["Solver"] = {{"Order", 3},
                     {"Driven", {{"Samples", {{{"Type", "Point"}, {"Freq", {1.0}}}}}}}};
  IoData iodata(setup, false);
  // Direct operator fixtures use normalized parameters.
  iodata.boundaries.periodic.wave_vector = k;
  iodata.boundaries.periodic.floquet_reference_freq = fref;
  return iodata;
}

// The field along y with the phase exp(i sign k·x). If it is joined across the sides of the
// cell along x, the half x > 0.5 has the phase of its copy in the cell before.
GridFunction MakeField(SpaceOperator &space_op, const mfem::Vector &k, int sign,
                       bool joined = false)
{
  GridFunction F(space_op.GetNDSpace(), true);
  for (const bool imag : {false, true})
  {
    mfem::VectorFunctionCoefficient f(
        3,
        [&](const mfem::Vector &x, mfem::Vector &v)
        {
          const double phase = sign * (k * x - (joined && x(0) > 0.5 ? k(0) : 0.0));
          v = 0.0;
          v(1) = imag ? std::sin(phase) : std::cos(phase);
        });
    (imag ? F.Imag() : F.Real()).ProjectCoefficient(f);
  }
  return F;
}

// The integral of the excitation times the field, without conjugation.
std::complex<double> Pairing(SpaceOperator &space_op, const ComplexVector &RHS,
                             GridFunction &F)
{
  ComplexVector f(space_op.GetNDSpace().GetTrueVSize());
  F.Real().ParallelProject(f.Real());
  F.Imag().ParallelProject(f.Imag());
  const auto comm = space_op.GetComm();
  return {linalg::Dot(comm, RHS.Real(), f.Real()) - linalg::Dot(comm, RHS.Imag(), f.Imag()),
          linalg::Dot(comm, RHS.Real(), f.Imag()) +
              linalg::Dot(comm, RHS.Imag(), f.Real())};
}

}  // namespace

TEST_CASE("Boundaries which go on in the neighboring cells",
          "[floquetphase][Serial][Parallel][GPU]")
{
  const int order = GENERATE(1, 3);
  const bool refined = GENERATE(false, true);
  const bool oblique = GENERATE(false, true);
  CAPTURE(order, refined, oblique);
  auto mesh = MakeCell(refined, oblique);
  auto &pmesh = mesh.back()->Get();
  mfem::H1_FECollection fec(order, 3);
  mfem::ParFiniteElementSpace fespace(&pmesh, &fec);
  const PeriodicContinuation continuation(fespace);
  auto Unfold = [&](std::initializer_list<int> attributes)
  { return continuation.Unfold(mfem::Array<int>(attributes)); };
  // Whether the faces of a boundary beyond a plane, and only these, have a translation.
  auto CheckShifts = [&](std::initializer_list<int> attributes, int dir, double plane,
                         const mfem::Vector &shift)
  {
    const auto shifts = Unfold(attributes).shifts;
    const auto marker =
        mesh::AttrToMarker(9, mfem::Array<int>(attributes), /*skip_invalid*/ true);
    for (int be = 0; be < pmesh.GetNBE(); be++)
    {
      mfem::Vector c(3), s({0.0, 0.0, 0.0});
      auto &T = *pmesh.GetBdrElementTransformation(be);
      T.Transform(mfem::Geometries.GetCenter(T.GetGeometryType()), c);
      if (const auto it = shifts.find(be); it != shifts.end())
      {
        s = it->second;
      }
      const double x = (dir == 0 && oblique) ? c(0) - 0.5 * c(1) : c(dir);
      if (marker[pmesh.GetBdrAttribute(be) - 1] && x > plane)
      {
        s -= shift;
      }
      CHECK_THAT(s.Norml2(), WithinAbs(0.0, 1.0e-12));
    }
  };

  // Inside of the cell, and on one side of it.
  for (const auto &attributes : {std::initializer_list<int>{8}, {7}, {9}, {7, 8}, {8, 9}})
  {
    CHECK(Unfold(attributes).continued.empty());
    CHECK(Unfold(attributes).shifts.empty());
  }
  // Through the cell along x, and in the whole plane.
  auto boundary = Unfold({7, 8, 9});
  REQUIRE(boundary.continued.size() == 1);
  CHECK_THAT(std::abs(boundary.continued[0](0)), WithinAbs(1.0, 1.0e-12));
  CHECK(boundary.shifts.empty());
  boundary = Unfold({1, 7, 8, 9});
  REQUIRE(boundary.continued.size() == 2);
  CHECK_THAT(boundary.continued[0](2), WithinAbs(0.0, 1.0e-12));
  CHECK_THAT(boundary.continued[1](2), WithinAbs(0.0, 1.0e-12));
  CHECK(boundary.shifts.empty());
  // Two parts which only meet across the side of the cell: the second one is moved by a
  // period along x.
  CHECK(Unfold({7, 9}).continued.empty());
  CheckShifts({7, 9}, 0, 0.5, mfem::Vector({-1.0, 0.0, 0.0}));
  // The rest of the plane goes through the cell along x, and is cut along y. The period
  // along y counts without its component along x.
  boundary = Unfold({1});
  REQUIRE(boundary.continued.size() == 1);
  CHECK_THAT(std::abs(boundary.continued[0](0)), WithinAbs(1.0, 1.0e-12));
  CheckShifts({1}, 1, 0.5, mfem::Vector({0.0, -1.0, 0.0}));
}

TEST_CASE(
    "Wave ports take the part of the Floquet wave vector in which they do not continue",
    "[floquetphase][Serial][Parallel]")
{
  const bool strip = GENERATE(false, true);
  CAPTURE(strip);
  auto iodata = MakeConfig({0.4, 0.3, 0.2}, 0.0);
  std::vector<int> attributes = {8}, pec = {1, 7, 9};
  if (strip)
  {
    attributes = {7, 8, 9};
    pec = {1};
  }
  iodata.boundaries.waveport.emplace(
      1, config::WavePortData(json{{"Index", 1}, {"Attributes", attributes}}));
  iodata.boundaries.pec.attributes = pec;
  auto mesh = MakeCell();
  SpaceOperator space_op(iodata.solver, iodata.domains, iodata.boundaries,
                         iodata.problem.type, iodata.units, mesh);
  auto k = space_op.GetWavePortOp().GetPort(1).floquet_phase.GetWave(1.0).k;
  REQUIRE(k.Size() == 3);
  k -= mfem::Vector({strip ? 0.0 : 0.4, 0.3, 0.2});
  CHECK_THAT(k.Norml2(), WithinAbs(0.0, 1.0e-12));
}

// Ports and current sources are defined for the physical field E = F exp(-i k·x), where the
// solution F is its envelope. The work of a source on the field of the opposite wave vector
// and the voltage of a uniform field are then independent of k. A strip which goes on in
// the neighboring cells along x takes only the part of k across it, and one which is cut
// by the sides of the cell has the phase of its joined parts.
TEST_CASE("Ports and current sources have the Floquet phase",
          "[floquetphase][Serial][Parallel][GPU]")
{
  constexpr double omega = 1.4, tol = 1.0e-4;
  const bool scaled = GENERATE(false, true);
  const auto attributes =
      GENERATE(std::vector<int>{8}, std::vector<int>{7, 8, 9}, std::vector<int>{7, 9});
  const bool strip = (attributes.size() == 3), cut = (attributes.size() == 2);
  CAPTURE(scaled, attributes);
  const std::array<double, 3> k0 = {0.9, -0.6, 0.3};
  mfem::Vector k({strip ? 0.0 : k0[0], k0[1], k0[2]});
  if (scaled)
  {
    k *= omega / 1.2;
  }
  auto iodata = MakeConfig(k0, scaled ? 1.2 : 0.0);
  auto mesh = MakeCell();
  auto Excitation = [&](SpaceOperator &space_op)
  {
    // As the drivers do: RHS = iω RHS1 + RHS2(ω).
    ComplexVector RHS1, RHS2, RHS;
    const bool nnz1 = space_op.GetExcitationVector1(1, RHS1);
    CHECK(nnz1 == !scaled);
    CHECK(space_op.GetExcitationVector2(1, omega, RHS2) == scaled);
    RHS2.Add(std::complex<double>(0.0, omega), RHS1);
    REQUIRE(space_op.GetExcitationVector(1, omega, RHS));
    RHS.Add(-1.0, RHS2);
    CHECK(linalg::Norml2(space_op.GetComm(), RHS) <=
          1.0e-12 * linalg::Norml2(space_op.GetComm(), RHS2));
    RHS2 *= std::complex<double>(0.0, -1.0 / omega);
    return RHS2;
  };

  SECTION("Surface current")
  {
    iodata.boundaries.current.emplace(
        1, config::SurfaceCurrentData(
               json{{"Index", 1}, {"Attributes", attributes}, {"Direction", "+Y"}}));
    SpaceOperator space_op(iodata.solver, iodata.domains, iodata.boundaries,
                           iodata.problem.type, iodata.units, mesh);
    // -∫ J·E dS for a unit current over the length 1/2.
    auto F = MakeField(space_op, k, -1, cut);
    const auto work = Pairing(space_op, Excitation(space_op), F);
    CHECK_THAT(std::abs(work + 0.5), WithinAbs(0.0, tol));
  }

  SECTION("Lumped port")
  {
    iodata.boundaries.lumpedport.emplace(
        1, config::LumpedPortData(json{{"Index", 1},
                                       {"Attributes", attributes},
                                       {"Direction", "+Y"},
                                       {"R", 1.0},
                                       {"Excitation", 1}}));
    SpaceOperator space_op(iodata.solver, iodata.domains, iodata.boundaries,
                           iodata.problem.type, iodata.units, mesh);
    const auto &port = space_op.GetLumpedPortOp().GetPort(1);
    // The envelope of a uniform field has the voltage of the length 1/2, also in a batch.
    auto F = MakeField(space_op, k, 1, cut);
    CHECK_THAT(std::abs(port.GetVoltage(F, omega) - 0.5), WithinAbs(0.0, tol));
    CHECK_THAT(std::abs(space_op.GetLumpedPortOp().GetVoltages(F, omega).at(1) - 0.5),
               WithinAbs(0.0, tol));
    // The source on the opposite field is real, and the same as without a wave vector.
    auto F_opposite = MakeField(space_op, k, -1, cut);
    const auto work = Pairing(space_op, Excitation(space_op), F_opposite);
    auto iodata0 = MakeConfig({0.0, 0.0, 0.0}, 0.0);
    iodata0.boundaries.lumpedport = iodata.boundaries.lumpedport;
    SpaceOperator space_op0(iodata0.solver, iodata0.domains, iodata0.boundaries,
                            iodata0.problem.type, iodata0.units, mesh);
    ComplexVector RHS0;
    REQUIRE(space_op0.GetExcitationVector1(1, RHS0));
    auto F0 = MakeField(space_op0, mfem::Vector({0.0, 0.0, 0.0}), 1);
    const auto work0 = Pairing(space_op0, RHS0, F0);
    CHECK(std::abs(work0) > 0.1);
    CHECK_THAT(std::abs(work - work0), WithinAbs(0.0, tol * std::abs(work0)));
  }
}

// The same for a wave port: with the phase, the work of its source on the field of the
// opposite wave vector and the S-parameter of the envelope of a uniform field are those
// without a wave vector.
TEST_CASE("Wave ports have the Floquet phase", "[floquetphase][Serial][Parallel]")
{
  constexpr double omega = 8.0;
  const auto attributes =
      GENERATE(std::vector<int>{8}, std::vector<int>{7, 8, 9}, std::vector<int>{7, 9});
  const bool strip = (attributes.size() == 3), cut = (attributes.size() == 2);
  CAPTURE(attributes);
  auto mesh = MakeCell();
  auto Measure = [&](const std::array<double, 3> &k0)
  {
    auto iodata = MakeConfig(k0, 0.0);
    // The two lowest modes of a square port are degenerate in an isotropic material, and
    // mode 1 is then an arbitrary combination of these. Here it is the one along y.
    iodata.domains.materials[0].epsilon_r.s = {1.0, 2.0, 1.0};
    iodata.boundaries.waveport.emplace(
        1, config::WavePortData(
               json{{"Index", 1}, {"Attributes", attributes}, {"Excitation", 1}}));
    for (int attr : {1, 7, 8, 9})
    {
      if (std::ranges::find(attributes, attr) == attributes.end())
      {
        iodata.boundaries.pec.attributes.push_back(attr);
      }
    }
    SpaceOperator space_op(iodata.solver, iodata.domains, iodata.boundaries,
                           iodata.problem.type, iodata.units, mesh);
    ComplexVector RHS;
    REQUIRE(space_op.GetExcitationVector(1, omega, RHS));
    const mfem::Vector k({strip ? 0.0 : k0[0], k0[1], k0[2]});
    auto F = MakeField(space_op, k, 1, cut), F_opposite = MakeField(space_op, k, -1, cut);
    return std::array{Pairing(space_op, RHS, F_opposite),
                      space_op.GetWavePortOp().GetPort(1).GetSParameter(F)};
  };
  const auto values = Measure({0.9, -0.6, 0.3}), values0 = Measure({0.0, 0.0, 0.0});
  for (int i : {0, 1})
  {
    CAPTURE(i);
    CHECK(std::abs(values0[i]) > 0.1);
    CHECK_THAT(std::abs(values[i] - values0[i]),
               WithinAbs(0.0, 1.0e-3 * std::abs(values0[i])));
  }
}

TEST_CASE("Current dipoles have the Floquet phase", "[floquetphase][Serial][Parallel][GPU]")
{
  const std::array<double, 3> k0 = {0.9, -0.6, 0.3};
  auto iodata = MakeConfig(k0, 0.0);
  auto &dipole = iodata.domains.current_dipole[1];
  dipole.direction = {0.0, 1.0, 0.0};
  dipole.moment = 1.0;
  dipole.center = {0.3, 0.6, 0.55};
  auto mesh = MakeCell();
  SpaceOperator space_op(iodata.solver, iodata.domains, iodata.boundaries,
                         iodata.problem.type, iodata.units, mesh);
  ComplexVector RHS;
  REQUIRE(space_op.GetExcitationVector1(1, RHS));
  auto F = MakeField(space_op, mfem::Vector({k0[0], k0[1], k0[2]}), -1);
  const auto work = Pairing(space_op, RHS, F);

  // The same as without a wave vector.
  auto iodata0 = MakeConfig({0.0, 0.0, 0.0}, 0.0);
  iodata0.domains.current_dipole = iodata.domains.current_dipole;
  SpaceOperator space_op0(iodata0.solver, iodata0.domains, iodata0.boundaries,
                          iodata0.problem.type, iodata0.units, mesh);
  REQUIRE(space_op0.GetExcitationVector1(1, RHS));
  auto F0 = MakeField(space_op0, mfem::Vector({0.0, 0.0, 0.0}), 1);
  const auto work0 = Pairing(space_op0, RHS, F0);
  CHECK(std::abs(work0) > 0.0);
  CHECK_THAT(std::abs(work - work0), WithinAbs(0.0, 1.0e-3 * std::abs(work0)));
}

}  // namespace palace
