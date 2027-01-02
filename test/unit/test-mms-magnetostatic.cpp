// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Method of Manufactured Solutions (MMS) verification of the magnetostatic operator, Test 2
// of Garcia-Doñoro et al., "Verification Process of Finite-Element Method Code for
// Electromagnetics: Using the Method of Manufactured Solutions," IEEE Antennas Propag. Mag.
// 58(2), 2016. The magnetostatic CurlCurlOperator assembles the curl-curl bilinear form
// with no mass term. The paper's eq. 19 is the μ = 1 case; here the relative permeability
// is anisotropic, and the checks run on both hexahedral and tetrahedral meshes:
//   ∫ μ⁻¹ (∇×A)·(∇×φ) dΩ = ∫ μ⁻¹ (∇×A_mms)·(∇×φ) dΩ,   n×A = n×A_mms = 0 on ∂Ω,
// so the test checks the derivatives of the Nédélec basis functions in isolation.
//
// The operator is singular: adding the gradient of any H1 function vanishing on ∂Ω to A
// leaves B = ∇×A unchanged. The discrete potential A_h is therefore determined only up to
// a discrete gradient, which the iterative solver picks (it changes with the partition and
// the preconditioner), so ‖A_h − A_mms‖ measures the solver rather than the
// discretization and is not computed. The single error measure is the absolute flux
// density error ‖B_h − B_mms‖ (an absolute version of the paper's relative curl error
// e_c).
//
// The manufactured fields are those of the driven MMS tests (test-mms-driven.hpp), read as
// A_mms with B_mms = ∇×A_mms; this file owns the Palace solve and the error measure.

#include "test-mms-magnetostatic.hpp"
#include "test-mms-common.hpp"

#include <memory>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include "linalg/ksp.hpp"
#include "linalg/vector.hpp"
#include "models/curlcurloperator.hpp"
#include "utils/iodata.hpp"

using namespace palace;

namespace palace::testing::mms::magnetostatic
{
namespace
{

// Solve the curl-curl system with the production stiffness matrix, ND/H1 space hierarchies,
// and KspSolver (CG + singular AMS, the magnetostatic defaults), assembling only the
// manufactured right-hand side here. It uses the weak-curl form of the paper's eq. 19,
//   RHS = P^T [ ∫ μ⁻¹(∇×A_mms)·(∇×φ) dΩ ],
// rather than the strong form ∫ J·φ with J = ∇×μ⁻¹∇×A_mms. The weak-curl vector is Cᵀ(...)
// for the discrete curl C, and C G = 0 for the discrete gradient G (the de Rham exact
// sequence), so Gᵀ RHS = 0 exactly: the right-hand side is consistent with the singular
// operator regardless of quadrature error. The strong form's quadrature error leaves a
// small component in the gradient null space, which the singular solve cannot remove. The
// weak-curl form also needs no second derivatives of A_mms. The Dirichlet data is zero, so
// EliminateRHS only zeroes the essential dofs.
Vector SolveManufactured(const IoData &iodata, CurlCurlOperator &curlcurl_op,
                         mfem::VectorCoefficient &h_exact, const mfem::IntegrationRule &ir)
{
  auto K = curlcurl_op.GetStiffnessMatrix();
  KspSolver ksp(iodata, curlcurl_op.GetNDSpaces(), &curlcurl_op.GetH1Spaces());
  ksp.SetOperators(*K, *K);

  auto &nd = curlcurl_op.GetNDSpace();
  mfem::ParLinearForm b(&nd.Get());
  auto *integrator = new mfem::VectorFEDomainLFCurlIntegrator(h_exact);
  integrator->SetIntRule(&ir);
  b.AddDomainIntegrator(integrator);
  b.Assemble();

  Vector X(nd.GetTrueVSize()), RHS(nd.GetTrueVSize());
  X.UseDevice(true);
  RHS.UseDevice(true);
  X = 0.0;
  RHS = 0.0;
  nd.GetProlongationMatrix()->MultTranspose(b, RHS);

  SolveEliminated(ksp, *K, X, RHS);
  return X;
}

MmsError SolveMmsError(const MmsCase &mms, int n, int order, mfem::Element::Type type,
                       double linear_tol)
{
  // MAGNETOSTATIC selects the curl-curl defaults in CheckConfiguration (CG and
  // singular-operator AMS, since the eliminated operator is only positive semi-definite).
  // Every face is PEC, so n×A = 0 is imposed on all of ∂Ω.
  auto serial_mesh = MakeUnitCubeMesh(n, type);
  auto iodata = MakeIoData(ProblemType::MAGNETOSTATIC, order, linear_tol);
  iodata.domains.materials[0].mu_r.s = mms.mu_r;
  SetPecBoundaries(iodata, *serial_mesh);
  // The same explicit rule as the source integral of the driven problems (see
  // SolveMmsError in test-mms-driven.cpp), in place of MFEM's default of order 2p: for the
  // polynomial case, H_mms·(∇×φ) has degree p + 2 per variable on hexahedra, which the
  // default integrates exactly but with no slack at the exactness order p = 2.
  const mfem::IntegrationRule &ir =
      mfem::IntRules.Get(serial_mesh->GetElementGeometry(0), 2 * order + 4);
  auto mesh = FinalizeAndDistribute(iodata, serial_mesh);

  CurlCurlOperator curlcurl_op(iodata, mesh);
  // The right-hand side data H_mms = μ⁻¹ B_mms. Dividing component-wise is μ⁻¹ only
  // because the material uses the default (identity) material axes, so the tensor
  // diag(mu_r) is diagonal in the global frame. A rotated-tensor case (non-default
  // material_axes) would instead need the full inverse R diag(1/mu_r) Rᵀ here.
  mfem::VectorFunctionCoefficient h_exact(
      /*vdim=*/3,
      [&mms](const mfem::Vector &x, mfem::Vector &f)
      {
        mms.curl(x, f);
        for (int d = 0; d < 3; d++)
        {
          f(d) /= mms.mu_r[d];
        }
      });
  const Vector A = SolveManufactured(iodata, curlcurl_op, h_exact, ir);

  // B = ∇×A_h, mapped exactly from the ND space into the RT space by the discrete curl.
  const auto &Curl = curlcurl_op.GetCurlMatrix();
  Vector B(Curl.Height());
  B.UseDevice(true);
  B = 0.0;
  Curl.Mult(A, B);
  mfem::ParGridFunction B_gf(&curlcurl_op.GetCurlSpace().Get());
  B_gf.SetFromTrueDofs(B);
  mfem::VectorFunctionCoefficient b_exact(/*vdim=*/3, mms.curl);
  return {curlcurl_op.GlobalTrueVSize(), {B_gf.ComputeL2Error(b_exact)}};
}

SolveOne Solver(const MmsCase &mms)
{
  return [&mms](int n, int order, mfem::Element::Type type, double linear_tol)
  { return SolveMmsError(mms, n, order, type, linear_tol); };
}

}  // namespace

void CheckExactness(const MmsCase &polynomial)
{
  // The weak-curl Galerkin problem makes B_h = ∇×A_h the μ⁻¹-weighted L2 projection of
  // B_mms onto ∇×ND_p (with n×A_h = 0). B_h is therefore exact, up to the iterative solver
  // tolerance, whenever B_mms lies in ∇×ND_p, even if A_mms itself does not lie in ND_p:
  // the gradient part of A is invisible to B. On a contractible domain the discrete de Rham
  // sequence makes ∇×ND_p the divergence-free fields of RT_{p-1} with B·n = 0 on ∂Ω, which
  // B_mms satisfies, so only the polynomial degree matters. For the bubble field
  // A = (a(y)a(z), a(z)a(x), a(x)a(y)), a(t) = t(1 − t):
  //  - hexahedra: B_x ∈ Q_{2,1,1} (similarly for y, z) ⊂ RT_1, so order 2 is exact;
  //  - tetrahedra: B has total degree 3, and RT_{p-1} contains the full P_{p-1}, so order 4
  //    is exact (order 3 gives an error of about 4e-3 on this mesh), one order lower than
  //    the driven problems need to reproduce the field itself.
  // A coarse n = 2 tetrahedral mesh keeps order 4 cheap.
  mms::CheckExactness(
      Solver(polynomial), "affine-polynomial",
      {{kHexahedron, /*order=*/2, /*n=*/4}, {kTetrahedron, /*order=*/4, /*n=*/2}});
}

void CheckConvergence(const MmsCase &smooth)
{
  // For order-p Nédélec elements the curl lies in the order-(p - 1) Raviart-Thomas space,
  // so the L2 flux density error converges as O(h^p) (see, e.g., Monk, "Finite Element
  // Methods for Maxwell's Equations," 2003). This holds for both element shapes: MFEM's
  // ND_p space contains the full degree-(p - 1) polynomials on tetrahedra (first-kind
  // Nédélec) and Q_{p-1,p,p} × ... on hexahedra, and in both cases ∇×ND_p = RT_{p-1}
  // ∩ ker(div), which approximates the smooth B_mms to O(h^p).
  mms::CheckConvergence(Solver(smooth), "cartesian-smooth", "trig",
                        {kHexahedron, kTetrahedron}, [](int)
                        { return std::vector<int>{4, 8, 16}; }, /*rate_offsets=*/{0});
}

void CheckAgreement(const MmsCase &candidate, const MmsCase &reference)
{
  REQUIRE(candidate.mu_r == reference.mu_r);
  constexpr int n = 4, order = 2;
  const auto solve = [](const MmsCase &mms)
  {
    return [&mms](double linear_tol)
    { return SolveMmsError(mms, n, order, mfem::Element::HEXAHEDRON, linear_tol); };
  };
  mms::CheckAgreement(solve(candidate), solve(reference));
}

}  // namespace palace::testing::mms::magnetostatic

using namespace palace::testing::mms;

// The fields with n×A = 0 on every face, from the analytic backend of the driven tests.
// The gradient that the driven smooth field adds to the trigonometric one has zero curl,
// so it does not enter this problem.
TEST_CASE("Magnetostatic MMS analytic is exact for a polynomial in the FE space",
          "[magnetostatic][mms][analytic][Serial][Parallel]")
{
  magnetostatic::CheckExactness(driven::analytic::PolynomialCase());
}

TEST_CASE("Magnetostatic MMS analytic converges at the optimal rate",
          "[magnetostatic][mms][analytic][Serial][Parallel][Long]")
{
  magnetostatic::CheckConvergence(driven::analytic::TrigCase());
}
