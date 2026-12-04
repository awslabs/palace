// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <complex>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include "fem/fieldtransfer.hpp"
#include "linalg/eps.hpp"
#include "linalg/slepc.hpp"
#include "linalg/vector.hpp"
#include "utils/communication.hpp"

#if defined(PALACE_WITH_SLEPC)
#include <slepc.h>
#endif

using namespace palace;

TEST_CASE("Eigenmode linear solver relaxation", "[eigenmode][Serial]")
{
  // The tolerance grows as the error estimates of the wanted eigenpairs decrease, between
  // the linear solver tolerance and 1e-4.
  const double eig_tol = 1.0e-11, lin_tol = 1.0e-12, c = 1.0e-3;
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0) == lin_tol);
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-3) == Catch::Approx(1.0e-11));
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-8) == Catch::Approx(1.0e-6));
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-12) == 1.0e-4);

  // No relaxation without wanted unconverged eigenpairs or with c = 0, and never below the
  // linear solver tolerance.
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 0.0) == lin_tol);
  CHECK(GetRelaxedLinearSolverTol(0.0, eig_tol, lin_tol, 1.0e-8) == lin_tol);
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, 1.0e-3, 1.0e-12) == 1.0e-3);

  // Less relaxation for wanted eigenvalues far in the interior of the transformed spectrum,
  // whose error estimates amplify the error of the linear solves by the ratio, and for
  // eigenvalues close to others (relative separation gap): c <= 0.01 gap / ratio.
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-8, 10.0) ==
        Catch::Approx(1.0e-6));
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-8, 100.0) ==
        Catch::Approx(1.0e-7));
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-8, 1.0, 1.0e-2) ==
        Catch::Approx(1.0e-7));
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-8, 20.0, 1.0e-3) ==
        Catch::Approx(5.0e-10));
  CHECK(GetRelaxedLinearSolverTol(c, eig_tol, lin_tol, 1.0e-8, 1.0e4, 1.0e-4) == lin_tol);
}

#if defined(PALACE_WITH_SLEPC)

TEST_CASE("Eigenmode quality factor region", "[eigenmode][Serial]")
{
  // Region for eigenvalues λ = iω above the target λ = i s, with Q = |ω| / (2 Im{ω}).
  const double s = 0.5, q_min = 0.54;
  RG rg;
  PalacePetscCall(RGCreate(PETSC_COMM_SELF, &rg));
  slepc::ConfigureQualityFactorRegion(rg, s, q_min);
  auto Inside = [&rg](std::complex<double> omega)
  {
    PetscScalar lambda = std::complex<double>(0.0, 1.0) * omega;
    PetscInt inside;
    PalacePetscCall(RGCheckInside(rg, 1, &lambda, nullptr, &inside));
    return inside > 0;
  };
  auto Damped = [](double re, double q)
  { return std::complex<double>(re, re / std::sqrt(4.0 * q * q - 1.0)); };

  // Damped modes above the target.
  CHECK(Inside({1.0, 0.0}));
  CHECK(Inside(Damped(1.0, 1.0e6)));
  CHECK(Inside(Damped(1.0, 0.6)));
  CHECK(Inside(Damped(1.0, 0.55)));
  CHECK(Inside(Damped(100.0, 0.55)));
  CHECK(!Inside(Damped(1.0, 0.53)));
  CHECK(!Inside(Damped(1.0, 0.501)));
  CHECK(!Inside(Damped(100.0, 0.53)));

  // Modes below the target.
  CHECK(!Inside({0.4, 0.0}));
  CHECK(!Inside(Damped(0.4, 10.0)));

  // Growing modes are kept for |Q| >= 10 only.
  CHECK(Inside(std::conj(Damped(1.0, 1.0e6))));
  CHECK(Inside(std::conj(Damped(1.0, 10.5))));
  CHECK(!Inside(std::conj(Damped(1.0, 9.5))));
  CHECK(!Inside(std::conj(Damped(1.0, 1.0))));
  PalacePetscCall(RGDestroy(&rg));
}

#endif

TEST_CASE("Vector field transfer through refinement and rebalancing",
          "[eigenmode][Serial][Parallel]")
{
  // H(curl) fields of a space of order p, linear in the coordinates, are kept exactly
  // through nonconforming refinement and rebalancing of their mesh. MFEM's transfer of
  // H(curl) grid functions through ParMesh::Rebalance does not support this.
  const auto type = GENERATE(mfem::Element::TETRAHEDRON, mfem::Element::HEXAHEDRON);
  const int order = GENERATE(1, 2);
  MPI_Comm comm = Mpi::World();
  auto smesh = mfem::Mesh::MakeCartesian3D(3, 3, 3, type, 1.0, 1.0, 1.0);
  smesh.EnsureNCMesh(true);
  mfem::ParMesh pmesh(comm, smesh);
  mfem::ND_FECollection nd_fec(order, pmesh.Dimension());

  // Two fields: a constant one, exact for every order, and a linear one for order 2.
  auto Field = [order](const mfem::Vector &x, int k, mfem::Vector &E)
  {
    E.SetSize(3);
    E(0) = 1.0 + ((order > 1) ? 2.0 * x(1) - x(2) : 0.0);
    E(1) = -0.5 + ((order > 1) ? 3.0 * x(0) + x(2) : 0.0);
    E(2) = 2.0 + ((order > 1) ? x(0) - 4.0 * x(1) : 0.0);
    if (k == 1)
    {
      E *= -0.25;
      E(0) += 1.0;
    }
  };
  auto TrueDofs = [&](mfem::ParFiniteElementSpace &fespace, int k)
  {
    mfem::VectorFunctionCoefficient coeff(
        3, [&Field, k](const mfem::Vector &x, mfem::Vector &E) { Field(x, k, E); });
    mfem::ParGridFunction gf(&fespace);
    gf.ProjectCoefficient(coeff);
    Vector tv(fespace.GetTrueVSize());
    gf.GetTrueDofs(tv);
    return tv;
  };

  VectorFieldTransfer transfer(pmesh, order);
  {
    mfem::ParFiniteElementSpace nd_fespace(&pmesh, &nd_fec);
    for (int k = 0; k < 2; k++)
    {
      transfer.AddField(nd_fespace, TrueDofs(nd_fespace, k));
    }
  }
  CHECK(transfer.Size() == 2u);
  CHECK(transfer.IsCurrent(pmesh));

  // Refine the elements in a corner, twice, then rebalance.
  for (int it = 0; it < 2; it++)
  {
    mfem::Array<int> marked;
    for (int e = 0; e < pmesh.GetNE(); e++)
    {
      mfem::Vector c;
      pmesh.GetElementCenter(e, c);
      if (c(0) < 0.5 && c(1) < 0.5)
      {
        marked.Append(e);
      }
    }
    pmesh.GeneralRefinement(marked, 1, 0);
    CHECK(!transfer.IsCurrent(pmesh));
    transfer.Update();
    CHECK(transfer.IsCurrent(pmesh));
  }
  pmesh.Rebalance();
  transfer.Update();
  CHECK(transfer.IsCurrent(pmesh));

  mfem::ParFiniteElementSpace nd_fespace(&pmesh, &nd_fec);
  for (int k = 0; k < 2; k++)
  {
    const auto ref = TrueDofs(nd_fespace, k);
    Vector tv;
    transfer.GetField(k, nd_fespace, tv);
    REQUIRE(tv.Size() == ref.Size());
    tv -= ref;
    const double err = linalg::Norml2(comm, tv), norm = linalg::Norml2(comm, ref);
    CHECK(err <= 1.0e-12 * norm);
  }
}
