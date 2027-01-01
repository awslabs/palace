// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <memory>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "linalg/divfree.hpp"
#include "linalg/vector.hpp"
#include "models/spaceoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/units.hpp"

namespace palace
{

TEST_CASE("Divergence-free projection with a complex permittivity",
          "[divfree][Serial][Parallel]")
{
  // A box with two layers of different loss tangents, a capacitive wall (x = 1), and PEC
  // elsewhere. The eigenvectors satisfy Gᵀ M x = 0 with the mass matrix M of the eigenvalue
  // problem, whose permittivity is complex, ε (1 - i tan δ), and which has the capacitance
  // of the wall. The projection makes a vector divergence-free with respect to it, for the
  // potentials which are not zero on a boundary condition (those of the capacitive wall
  // included), and only changes it by a gradient.
  MPI_Comm comm = Mpi::World();
  auto serial_mesh = mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::HEXAHEDRON);
  for (int e = 0; e < serial_mesh.GetNE(); e++)
  {
    mfem::Vector center;
    serial_mesh.GetElementCenter(e, center);
    serial_mesh.SetAttribute(e, (center(2) < 0.5) ? 1 : 2);
  }
  serial_mesh.SetAttributes();
  while (serial_mesh.GetNE() < Mpi::Size(comm))
  {
    serial_mesh.UniformRefinement();
  }
  std::vector<std::unique_ptr<Mesh>> mesh;
  mesh.push_back(std::make_unique<Mesh>(comm, serial_mesh));

  config::SolverData solver;
  solver.order = 2;
  test::IntegrationSettingsGuard settings_guard(solver);
  config::MaterialData lower, upper;
  lower.attributes = {1};
  lower.epsilon_r = 2.0;
  lower.tandelta = 0.01;
  upper.attributes = {2};
  upper.epsilon_r = 4.0;
  upper.tandelta = 0.002;
  config::DomainData domains;
  domains.attributes = {1, 2};
  domains.materials = {lower, upper};
  config::BoundaryData boundaries;
  boundaries.attributes = {1, 2, 3, 4, 5, 6};
  boundaries.pec.attributes = {1, 2, 4, 5, 6};
  auto &wall = boundaries.impedance.emplace_back();
  wall.attributes = {3};
  wall.Cs = 1.0;  // Nondimensional, as the other properties
  Units units(1.0, 1.0);
  SpaceOperator space_op(solver, domains, boundaries, ProblemType::EIGENMODE, units, mesh);
  auto M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
  REQUIRE(M);
  REQUIRE(M->Imag());
  DivFreeSolver<ComplexVector> divfree(
      space_op.GetMaterialOp(), space_op.GetMassBdrCoefficient(), space_op.GetNDSpace(),
      space_op.GetH1Spaces(), space_op.GetAuxBdrTDofLists(), *M, 1.0e-14, 1000, 0);

  const int size = space_op.GetNDSpace().GetTrueVSize();
  ComplexVector x(size), y(size), My(size);
  x.UseDevice(true);
  y.UseDevice(true);
  My.UseDevice(true);
  linalg::SetRandom(comm, x);
  linalg::SetSubVector(x, space_op.GetNDDbcTDofLists().back(), 0.0);
  y = x;
  divfree.Mult(y);

  // The divergence Gᵀ M y vanishes away from the boundaries where the potential is zero.
  const auto &Grad = space_op.GetGradMatrix();
  auto Divergence = [&](const ComplexVector &v)
  {
    M->Mult(v, My);
    ComplexVector div(Grad.Width());
    div.UseDevice(true);
    Grad.MultTranspose(My.Real(), div.Real());
    Grad.MultTranspose(My.Imag(), div.Imag());
    linalg::SetSubVector(div, space_op.GetAuxBdrTDofLists().back(), 0.0);
    return linalg::Norml2(comm, div);
  };
  const double div_x = Divergence(x);
  CHECK(div_x > 0.0);
  CHECK(Divergence(y) <= 1.0e-10 * div_x);

  // The correction is a gradient, so the curl is unchanged.
  const auto &Curl = space_op.GetCurlMatrix();
  ComplexVector d(size), curl(Curl.Height()), curl_x(Curl.Height());
  d.UseDevice(true);
  curl.UseDevice(true);
  curl_x.UseDevice(true);
  d = y;
  d -= x;
  Curl.Mult(d.Real(), curl.Real());
  Curl.Mult(d.Imag(), curl.Imag());
  Curl.Mult(x.Real(), curl_x.Real());
  Curl.Mult(x.Imag(), curl_x.Imag());
  CHECK(linalg::Norml2(comm, d) > 0.0);
  CHECK(linalg::Norml2(comm, curl) <= 1.0e-12 * linalg::Norml2(comm, curl_x));

  // A divergence-free vector is unchanged.
  d = y;
  divfree.Mult(d);
  d -= y;
  CHECK(linalg::Norml2(comm, d) <= 1.0e-10 * linalg::Norml2(comm, y));
}

}  // namespace palace
