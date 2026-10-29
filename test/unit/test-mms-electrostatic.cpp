// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Shared Method of Manufactured Solutions (MMS) verification for the electrostatic
// operator. Backend-specific tests supply V_mms, E_mms, rho_mms, and optional Neumann flux
// callbacks through MmsCase; this file owns the common Palace solve and error checks.

#include "test-mms-electrostatic.hpp"
#include "test-mms-common.hpp"

#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include "linalg/ksp.hpp"
#include "linalg/vector.hpp"
#include "models/laplaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

using namespace palace;

namespace palace::testing::mms::electrostatic
{
namespace
{

MmsError ComputeMmsErrors(LaplaceOperator &laplace_op, const Vector &V,
                          mfem::Coefficient &v_exact, mfem::VectorCoefficient &e_exact)
{
  mfem::ParGridFunction V_gf(&laplace_op.GetH1Space().Get());
  V_gf.SetFromTrueDofs(V);

  Vector E(laplace_op.GetGradMatrix().Height());
  E = 0.0;
  laplace_op.GetGradMatrix().AddMult(V, E, -1.0);
  mfem::ParGridFunction E_gf(&laplace_op.GetNDSpace().Get());
  E_gf.SetFromTrueDofs(E);

  // {‖V_h − V_mms‖, ‖E_h − E_mms‖} with E = −∇V.
  return {laplace_op.GlobalTrueVSize(),
          {V_gf.ComputeL2Error(v_exact), E_gf.ComputeL2Error(e_exact)}};
}

// Solve -div(epsilon grad V) = rho with the production stiffness matrix, H1 space
// hierarchy, and KspSolver, assembling only the manufactured data here. The production
// driver has no volumetric source (its RHS comes from unit terminal voltages), so the
// right-hand side mirrors LaplaceOperator::GetExcitationVector with the manufactured
// quantities in place of the terminal excitation:
//   RHS = P^T [ int rho phi dV + int_{Gamma_N} g phi dS ],
//   X   = Dirichlet lift of V_exact on the PEC attributes (or 0 when homogeneous),
// followed by EliminateRHS, which folds -K_ib X_b into RHS and pins the essential dofs.
Vector SolveManufactured(const IoData &iodata, LaplaceOperator &laplace_op,
                         mfem::Coefficient &rho, mfem::Coefficient *dirichlet = nullptr,
                         mfem::Coefficient *neumann = nullptr,
                         const std::vector<int> &neumann_attributes = {})
{
  auto K = laplace_op.GetStiffnessMatrix();
  KspSolver ksp(iodata, laplace_op.GetH1Spaces());
  ksp.SetOperators(*K, *K);

  auto &h1 = laplace_op.GetH1Space();
  const mfem::ParMesh &mesh = laplace_op.GetMesh();
  const int bdr_attr_max = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;

  // Volumetric load. mfem::DomainLFIntegrator is the volume integrator; the similarly
  // named palace::DomainLFIntegrator integrates over boundaries. The Neumann marker must
  // outlive Assemble(), which holds a reference to it.
  mfem::ParLinearForm b(&h1.Get());
  b.AddDomainIntegrator(new mfem::DomainLFIntegrator(rho));
  mfem::Array<int> neumann_marker;
  if (neumann)
  {
    neumann_marker = mesh::AttrToMarker(bdr_attr_max, neumann_attributes);
    b.AddBoundaryIntegrator(new mfem::BoundaryLFIntegrator(*neumann), neumann_marker);
  }
  b.Assemble();

  Vector X(h1.GetTrueVSize()), RHS(h1.GetTrueVSize());
  X.UseDevice(true);
  RHS.UseDevice(true);
  X = 0.0;
  RHS = 0.0;
  h1.GetProlongationMatrix()->MultTranspose(b, RHS);

  // Non-homogeneous Dirichlet data on every PEC attribute (the essential set when there
  // are no terminals). Values are only correct on master dofs until ParallelProject.
  if (dirichlet)
  {
    const auto dbc_marker =
        mesh::AttrToMarker(bdr_attr_max, iodata.boundaries.pec.attributes);
    mfem::ParGridFunction x(&h1.Get());
    x = 0.0;
    x.ProjectBdrCoefficient(*dirichlet, dbc_marker);
    x.ParallelProject(X);
  }

  SolveEliminated(ksp, *K, X, RHS);
  return X;
}

// The x = 1 face of the unit cube (see MakeCartesian3D), with outward normal +x̂: the
// Neumann face of CheckNeumannBoundary.
constexpr int kNeumannFaceAttribute = 3;

// Every boundary is PEC with the manufactured potential as Dirichlet data, except that
// with neumann_face the x = 1 face is left out of the Dirichlet set and n·ε∇V_mms is
// prescribed there.
MmsError SolveMmsError(const MmsCase &mms, std::unique_ptr<mfem::Mesh> serial_mesh,
                       int order, double linear_tol = 1.0e-9, bool neumann_face = false)
{
  auto iodata = MakeIoData(ProblemType::ELECTROSTATIC, order, linear_tol);
  iodata.domains.materials[0].epsilon_r.s = mms.epsilon_r;
  SetPecBoundaries(iodata, *serial_mesh, neumann_face ? kNeumannFaceAttribute : 0);
  auto mesh = FinalizeAndDistribute(iodata, serial_mesh);

  LaplaceOperator laplace_op(iodata, mesh);
  mfem::FunctionCoefficient v_exact(mms.potential);
  mfem::VectorFunctionCoefficient e_exact(/*vdim=*/3, mms.electric_field);
  mfem::FunctionCoefficient rho_coef(mms.charge_density);
  std::unique_ptr<mfem::FunctionCoefficient> neumann_coef;
  if (neumann_face)
  {
    REQUIRE(mms.neumann_flux);
    neumann_coef = std::make_unique<mfem::FunctionCoefficient>(mms.neumann_flux);
  }
  const Vector V = SolveManufactured(iodata, laplace_op, rho_coef, &v_exact,
                                     neumann_coef.get(), {kNeumannFaceAttribute});
  return ComputeMmsErrors(laplace_op, V, v_exact, e_exact);
}

std::unique_ptr<mfem::Mesh> LoadCurvedCylinderMesh(int refinement)
{
  const std::string mesh_path = std::string(PALACE_TEST_DATA_DIR) +
                                "/regression/input/cylinder/mesh/cylinder_tet.msh";
  std::ifstream mesh_file(mesh_path);
  REQUIRE(mesh_file.good());
  constexpr bool generate_edges = false, refine = true, fix_orientation = true;
  auto serial_mesh =
      std::make_unique<mfem::Mesh>(mesh_file, generate_edges, refine, fix_orientation);
  REQUIRE(serial_mesh->GetNodes());
  REQUIRE(serial_mesh->GetNodes()->FESpace()->GetMaxElementOrder() == 2);
  for (int l = 0; l < refinement; l++)
  {
    serial_mesh->UniformRefinement();
  }
  return serial_mesh;
}

const std::vector<int> kCurvedRefinements = {0, 1, 2};
constexpr double kCurvedRateTol = 0.35;

// The potential converges at order p + 1 and the electric field at order p.
const RateOffsets kRateOffsets = {1, 0};

}  // namespace

void CheckPolynomialExactness(const MmsCase &polynomial)
{
  // A degree-2 potential lies exactly in the order-2 H1 space on affine meshes, so only
  // iterative-solver error remains. Exercise both tensor-product and simplex elements.
  CheckExactness(
      [&](int n, int order, mfem::Element::Type type, double linear_tol)
      { return SolveMmsError(polynomial, MakeUnitCubeMesh(n, type), order, linear_tol); },
      "affine-polynomial",
      {{kHexahedron, /*order=*/2, /*n=*/4}, {kTetrahedron, /*order=*/2, /*n=*/4}});
}

void CheckNeumannBoundary(const MmsCase &polynomial)
{
  // Leave the x = 1 face out of the Dirichlet set and prescribe n·epsilon grad(V) there.
  // The polynomial is FE-exact, so an incorrectly signed or omitted flux produces a large
  // error instead of the near-machine-precision result required below.
  const auto error =
      SolveMmsError(polynomial, MakeUnitCubeMesh(4, mfem::Element::HEXAHEDRON),
                    /*order=*/2, /*linear_tol=*/1.0e-13, /*neumann_face=*/true);
  for (const double e : error.error)
  {
    CAPTURE(e);
    CHECK(e < kExactnessTol);
  }
}

void CheckOptimalConvergence(const MmsCase &nonhomogeneous)
{
  // The non-homogeneous solution exercises the Dirichlet lift in addition to the interior
  // operator. Check every consecutive refinement pair for the expected p+1 potential rate
  // and p electric-field rate.
  CheckConvergence(
      [&](int n, int order, mfem::Element::Type type, double linear_tol)
      {
        return SolveMmsError(nonhomogeneous, MakeUnitCubeMesh(n, type), order, linear_tol);
      },
      "cartesian-smooth", "non-homogeneous", {kHexahedron},
      [](int) { return std::vector<int>{4, 8, 16}; }, kRateOffsets);
}

void CheckCurvedConvergence(const MmsCase &curved)
{
  // Quadratic isoparametric tetrahedra make the physical-space basis non-polynomial even
  // for the polynomial manufactured potential. Refining the curved map should recover the
  // optimal rates, matching the curved-geometry experiment in the reference paper.
  constexpr int order = 2;
  std::vector<double> h;
  std::vector<MmsError> error;
  for (const int refinement : kCurvedRefinements)
  {
    h.push_back(std::pow(0.5, refinement));
    error.push_back(SolveMmsError(curved, LoadCurvedCylinderMesh(refinement), order));
    ReportMmsData("curved-polynomial", "polynomial", "curved-tetrahedron", order,
                  "refinement", refinement, h.back(), error.back());
  }
  CheckRates(h, error, order, kRateOffsets, kCurvedRateTol);
}

void CheckCurvedBackendAgreement(const MmsCase &candidate, const MmsCase &reference)
{
  // On the curved map the callbacks are also evaluated in the Dirichlet projection, and the
  // errors stay well above round-off.
  constexpr int order = 2, refinement = 1;
  const auto solve = [&](const MmsCase &mms)
  {
    return [&mms](double linear_tol)
    { return SolveMmsError(mms, LoadCurvedCylinderMesh(refinement), order, linear_tol); };
  };
  REQUIRE(candidate.epsilon_r == reference.epsilon_r);
  CheckAgreement(solve(candidate), solve(reference));
}

}  // namespace palace::testing::mms::electrostatic
