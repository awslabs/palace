// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Method of Manufactured Solutions (MMS) verification of the driven (frequency-domain)
// operator, following Garcia-Doñoro et al., "Verification Process of Finite-Element Method
// Code for Electromagnetics: Using the Method of Manufactured Solutions," IEEE Antennas
// Propag. Mag. 58(2), 2016. The paper verifies the formulation one term at a time; this
// file covers four of its steps on a common setup, named here (and in the Problem
// enumerators of test-mms-driven.hpp) by what they solve:
//   - the mass projection (the paper's Test 1, eqs. 15–17): the mass term alone;
//   - the PEC problem (Test 3, eqs. 20–22): curl-curl + mass, PEC on every face;
//   - the Neumann-face problem (Test 4, eqs. 23–24): the PEC problem with one natural face;
//   - the impedance problem (Test 5, eqs. 25–26): the PEC problem with one impedance face.
// The curl-curl term alone (Test 2) is the magnetostatic test (test-mms-magnetostatic.cpp).
// Throughout, the material is lossless with anisotropic μ_r and ε_r, and the angular
// frequency ω is real.
//
// PEC problem. As in the paper, the manufactured field E_mms defines a volume source
// through the strong form of the PDE,
//   J = ∇×(μ⁻¹∇×E_mms) − ω²εE_mms,
// and the code solves
//   ∫ μ⁻¹(∇×E)·(∇×φ) dΩ − ω² ∫ εE·φ dΩ = ∫ J·φ dΩ,   n×E = n×E_mms = 0 on ∂Ω.
// Integrating the curl term by parts recovers the left side for E = E_mms, with a boundary
// term ∮ (n×μ⁻¹∇×E_mms)·φ dS that vanishes because n×φ = 0 on the PEC boundary. The
// right-hand side therefore checks that Palace's discrete operator solves the PDE itself,
// not only that it matches another evaluation of the same bilinear form (the weak-curl
// right-hand side of the magnetostatic test, which is required there because the
// operator is singular). Unlike the magnetostatic case, the operator is nonsingular when
// ω² is not a cavity eigenvalue, so E is unique and both the field error ‖E_h − E_mms‖
// and the curl error ‖∇×E_h − ∇×E_mms‖ (absolute versions of the paper's e_f and e_c) are
// asserted.
//
// Mass projection. Every differential operator is off, which checks the mass term, the
// volume source, and the PEC elimination in isolation. It is the ε-weighted L2 projection
// of E_mms onto ND_p,
//   ∫ εE·φ dΩ = ∫ εE_mms·φ dΩ,   n×E = n×E_mms = 0 on ∂Ω,
// with Palace's driven mass matrix M (the paper's version is the ε = 1 case). There are no
// derivatives, so strong and weak forms coincide, and μ and ω play no part. Only the field
// error is asserted: the L2 projection is the best ε-weighted approximation of E_mms, so
// ‖E_h − E_mms‖ = O(h^p), but nothing controls its curl, which is only reported.
//
// Neumann-face problem. The PEC problem's equation with the x = 1 face natural (PMC)
// instead of PEC. Integrating by parts no longer drops the boundary term there, so the
// right-hand side gains the surface integral −∮_ΓN (n×μ⁻¹∇×E_mms)·φ dS, the inhomogeneous
// Neumann data that the homogeneous natural condition in Palace's weak form must balance.
// Its fields vanish tangentially only on the five PEC faces, so the trace of E_h on Γ_N is
// a genuine unknown. Both errors are asserted, as for the PEC problem.
//
// Impedance problem. The x = 1 face is instead a Palace impedance boundary, the Robin
// condition n×(μ⁻¹∇×E) + γ n×(n×E) = U with γ = 1/L_s + iω/R_s − ω²C_s. Palace adds the
// left-hand term γ ∮ (n×E)·(n×φ) dS itself, branch by branch to K, C, and M, so the
// right-hand side supplies only −∮ U_mms·φ dS, U_mms = n×H_mms + γ n×(n×E_mms). It is the
// first problem with a damping matrix, and γ makes the right-hand side complex, so the
// imaginary part of E_h must converge to zero while its real part converges to E_mms. It
// reuses the Neumann-face fields, whose nonzero tangential trace on x = 1 lets the γ term
// act on E_mms. Exactness is checked per branch (R_s alone, with L_s, with C_s, and all
// three), so a wrong coefficient in one branch fails that branch's section; every pairing
// keeps R_s > 0, which dissipates energy and keeps the operator nonsingular at any real ω.
//
// Backend-specific tests supply E_mms, ∇×E_mms, and ∇×(μ⁻¹∇×E_mms) through MmsCase; this
// file owns the Palace solve and the error measures, and test-mms-common.hpp the checks.

#include "test-mms-driven.hpp"
#include "test-mms-common.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/spaceoperator.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/units.hpp"

using namespace palace;
using namespace std::complex_literals;

namespace palace::testing::mms::driven
{
namespace
{

// The non-PEC face of the Neumann-face and impedance problems. MakeCartesian3D numbers the
// unit-cube faces z = 0: 1, y = 0: 2, x = 1: 3, y = 1: 4, x = 0: 5, z = 1: 6, for
// hexahedra and tetrahedra alike, so attribute 3 is x = 1, with outward normal n = +x̂.
constexpr int kNaturalFaceAttribute = 3;

// Nondimensional surface resistance, inductance, and capacitance (per square) of the
// impedance face; zero means the branch is absent, as in Palace's ImpedanceData. Palace's
// SurfaceImpedanceOperator puts each branch on the tangential boundary mass
// ∮ (n×E)·(n×φ) dS of a different matrix: 1/L_s in K, 1/R_s in the damping matrix C (with
// iω), and C_s in M (with −ω²). The Robin coefficient of n×(μ⁻¹∇×E) + γ n×(n×E) = U is
// therefore γ = 1/L_s + iω/R_s − ω²C_s (for R_s alone, the documented γ = iω/Z_s).
struct SurfaceImpedance
{
  double Rs = 0.0, Ls = 0.0, Cs = 0.0;

  std::complex<double> Gamma(double omega) const
  {
    const double re = (Ls != 0.0 ? 1.0 / Ls : 0.0) - omega * omega * Cs;
    const double im = (Rs != 0.0 ? omega / Rs : 0.0);
    return {re, im};
  }
};

// Optional surface term of the right-hand side: a coefficient integrated against φ over
// the marked boundary faces with the given quadrature rule (see SolveMmsError), with an
// optional imaginary part.
struct BoundarySource
{
  mfem::VectorCoefficient &data;
  mfem::Array<int> &marker;
  const mfem::IntegrationRule &ir;
  mfem::VectorCoefficient *data_imag = nullptr;
};

// How to solve the curl-curl problems (the mass projection ignores both members).
struct SolveOptions
{
  SurfaceImpedance impedance = {};
  // Use the shifted AMS preconditioner instead of the default linear solver.
  bool shifted_ams = false;
};

// Solve the frequency-domain system as DrivenSolver does for each frequency, with only the
// manufactured right-hand side assembled here:
//   A = K + iω C − ω² M,   P = the production preconditioner matrix for the same ω.
// As there, A is applied through the finest level of P when SpaceOperator offers that
// (GetSystemOperator: multigrid with an unshifted, complex preconditioner matrix, the case
// of the default sparse direct coarse solve at order ≥ 2), and is otherwise assembled from
// K with DIAG_ONE and C, M with DIAG_ZERO. Either way the PEC rows of A are the identity.
// The Dirichlet data is zero, so zeroing the PEC entries of the right-hand side (as
// SpaceOperator::GetExcitationVector does) imposes n×E = 0. The material is lossless and
// there are no ports, so the extra matrix A2(ω) is absent, and on the assembled path C is
// present exactly when the impedance face has a resistive branch (both asserted below, so
// the solved system cannot silently drift from DrivenSolver's). The right-hand side is
//   RHS = R_ndᵀ [ ∫ J·φ dΩ + ∮_Γ g·φ dS ],   R_nd = the ND prolongation (local to true
// dofs), where the surface term with data g is present only for the Neumann-face and
// impedance problems, and g has an imaginary part only for the impedance problem. The
// integrals use the caller's quadrature rules, see SolveMmsError. On a boundary face,
// MFEM's VectorFEDomainLFIntegrator evaluates the physical (tangential) trace of the
// Nédélec basis, so g·φ only sees the tangential part of g.
ComplexVector SolveManufactured(const IoData &iodata, SpaceOperator &space_op, double omega,
                                mfem::VectorCoefficient &source,
                                const mfem::IntegrationRule &ir,
                                const BoundarySource *boundary = nullptr,
                                bool expect_damping = false)
{
  REQUIRE(!space_op.GetExtraSystemOperator(omega, Operator::DIAG_ZERO));
  // A refers to P (and to K, C, M on the assembled path), so they must outlive it.
  auto P = space_op.GetPreconditionerMatrix<ComplexOperator>(1.0 + 0.0i, 1i * omega,
                                                             -omega * omega + 0.0i, omega);
  std::unique_ptr<ComplexOperator> K, C, M;
  auto A = space_op.GetSystemOperator(omega, *P);
  if (!A)
  {
    K = space_op.GetStiffnessMatrix<ComplexOperator>(Operator::DIAG_ONE);
    C = space_op.GetDampingMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    M = space_op.GetMassMatrix<ComplexOperator>(Operator::DIAG_ZERO);
    REQUIRE(static_cast<bool>(C) == expect_damping);
    A = space_op.GetSystemMatrix(1.0 + 0.0i, 1i * omega, -omega * omega + 0.0i, K.get(),
                                 C.get(), M.get());
  }
  ComplexKspSolver ksp(iodata, space_op.GetNDSpaces(), &space_op.GetH1Spaces());
  ksp.SetOperators(*A, *P);

  auto &nd = space_op.GetNDSpace();
  mfem::ParLinearForm b(&nd.Get());
  b.AddDomainIntegrator(new mfem::VectorFEDomainLFIntegrator(source, &ir));
  if (boundary)
  {
    b.AddBoundaryIntegrator(
        new mfem::VectorFEDomainLFIntegrator(boundary->data, &boundary->ir),
        boundary->marker);
  }
  b.Assemble();

  ComplexVector E(nd.GetTrueVSize()), RHS(nd.GetTrueVSize());
  E.UseDevice(true);
  RHS.UseDevice(true);
  E = 0.0;
  RHS = 0.0;
  nd.GetProlongationMatrix()->MultTranspose(b, RHS.Real());
  if (boundary && boundary->data_imag)
  {
    // Only the impedance problem has an imaginary part, and only on the boundary.
    mfem::ParLinearForm b_imag(&nd.Get());
    b_imag.AddBoundaryIntegrator(
        new mfem::VectorFEDomainLFIntegrator(*boundary->data_imag, &boundary->ir),
        boundary->marker);
    b_imag.Assemble();
    nd.GetProlongationMatrix()->MultTranspose(b_imag, RHS.Imag());
  }
  linalg::SetSubVector(RHS, space_op.GetNDDbcTDofLists().back(), 0.0);

  ksp.Mult(RHS, E);
  // KspSolver::Mult only warns at max_it; see SolveEliminated in test-mms-common.hpp.
  REQUIRE(ksp.GetConverged());
  return E;
}

// Solve the mass projection with SpaceOperator's mass matrix,
//   M = ∫ εE·φ dΩ,   assembled with DIAG_ONE so the PEC rows are the identity,
// and the right-hand side
//   RHS = R_ndᵀ [ ∫ εE_mms·φ dΩ ],   with the PEC entries zeroed (the data is homogeneous).
// This is the real instantiation GetMassMatrix<Operator>. For a lossless material it
// equals the driven M: both share the real-part assembly, and the complex instantiation
// only adds an imaginary part for lossy materials. Its complex form is exercised by the
// PEC problem, inside K − ω²M.
//
// M is SPD, and on a quasi-uniform mesh its Jacobi-scaled condition number is bounded
// independently of h, so CG with a Jacobi preconditioner (configured by the caller) needs
// a mesh-independent number of iterations. That number still grows with p, steeply for the
// tetrahedral Nédélec basis. The solution is returned as a complex vector with zero
// imaginary part, so the error computation is shared with the curl-curl problems.
ComplexVector SolveMassProjection(const IoData &iodata, SpaceOperator &space_op,
                                  mfem::VectorCoefficient &source,
                                  const mfem::IntegrationRule &ir)
{
  auto M = space_op.GetMassMatrix<Operator>(Operator::DIAG_ONE);
  REQUIRE(M);
  KspSolver ksp(iodata, space_op.GetNDSpaces(), &space_op.GetH1Spaces());
  ksp.SetOperators(*M, *M);

  auto &nd = space_op.GetNDSpace();
  mfem::ParLinearForm b(&nd.Get());
  b.AddDomainIntegrator(new mfem::VectorFEDomainLFIntegrator(source, &ir));
  b.Assemble();

  Vector X(nd.GetTrueVSize()), RHS(nd.GetTrueVSize());
  X.UseDevice(true);
  RHS.UseDevice(true);
  X = 0.0;
  RHS = 0.0;
  nd.GetProlongationMatrix()->MultTranspose(b, RHS);
  SolveEliminated(ksp, *M, X, RHS);

  ComplexVector E(nd.GetTrueVSize());
  E.UseDevice(true);
  E = 0.0;
  E.Real() = X;
  return E;
}

// L2 error of a complex ND (or RT) true-dof vector against a real exact field: the real
// part is compared with the exact field and the imaginary part with zero.
double ComplexL2Error(FiniteElementSpace &fespace, const ComplexVector &x,
                      mfem::VectorCoefficient &exact)
{
  mfem::ParGridFunction x_re(&fespace.Get()), x_im(&fespace.Get());
  x_re.SetFromTrueDofs(x.Real());
  x_im.SetFromTrueDofs(x.Imag());
  mfem::Vector zero(3);
  zero = 0.0;
  mfem::VectorConstantCoefficient zero_coef(zero);
  return std::hypot(x_re.ComputeL2Error(exact), x_im.ComputeL2Error(zero_coef));
}

MmsError ComputeMmsErrors(SpaceOperator &space_op, const ComplexVector &E,
                          mfem::VectorCoefficient &e_exact,
                          mfem::VectorCoefficient &curl_exact)
{
  // ∇×E_h, mapped exactly from the ND space into the RT space by the discrete curl. (The
  // driven solver scales this by −1/(iω) to get B; the curl itself is compared here.)
  const auto &Curl = space_op.GetCurlMatrix();
  ComplexVector curl_E(Curl.Height());
  curl_E.UseDevice(true);
  curl_E = 0.0;
  Curl.Mult(E.Real(), curl_E.Real());
  Curl.Mult(E.Imag(), curl_E.Imag());

  // {‖E_h − E_mms‖, ‖∇×E_h − ∇×E_mms‖}, each including the (ideally zero) imaginary part.
  return {space_op.GlobalTrueVSize(),
          {ComplexL2Error(space_op.GetNDSpace(), E, e_exact),
           ComplexL2Error(space_op.GetRTSpace(), curl_E, curl_exact)}};
}

MmsError SolveMmsError(const MmsCase &mms, Problem problem, int n, int order,
                       mfem::Element::Type type, double linear_tol,
                       const SolveOptions &options = {})
{
  // Every face is PEC, so n×E = 0 is imposed on all of ∂Ω, except for the Neumann-face
  // and impedance problems, where the x = 1 face is listed as PMC or as an impedance
  // boundary instead. PMC adds no term to Palace's operator (it is the natural condition,
  // the same as leaving the face unassigned), but listing it mirrors a real configuration.
  // The impedance values are given in dimensional units, so that they pass through
  // Palace's nondimensionalization of ImpedanceData (R_s, L_s, C_s divided by the
  // impedance, inductance, and capacitance scales) as in a real configuration. The round
  // trip uses the same scale factors in both directions, so it cancels by construction: it
  // checks that the test's units match Palace's (the characteristic length below), not
  // that Palace's scale factors themselves are right.
  auto serial_mesh = MakeUnitCubeMesh(n, type);
  auto iodata = MakeIoData(ProblemType::DRIVEN, order, linear_tol);
  iodata.domains.materials[0].mu_r.s = mms.mu_r;
  iodata.domains.materials[0].epsilon_r.s = mms.epsilon_r;
  const bool neumann = (problem == Problem::CURL_CURL_MASS_NEUMANN);
  const bool robin = (problem == Problem::CURL_CURL_MASS_IMPEDANCE);
  const auto &impedance = options.impedance;
  SetPecBoundaries(iodata, *serial_mesh, (neumann || robin) ? kNaturalFaceAttribute : 0);
  if (neumann)
  {
    iodata.boundaries.pmc.attributes = {kNaturalFaceAttribute};
  }
  if (robin)
  {
    // Every pairing keeps the resistive branch, so γ has a dissipative imaginary part and
    // the operator is nonsingular at any real ω.
    REQUIRE(impedance.Rs > 0.0);
    // Dimensionalize with the units NondimensionalizeInputs will build, Units(L0, Lc L0)
    // with model.L0 = 1e-6 m by default, not with the Units(1, 1) passed to IoData:
    // the inductance and capacitance scales μ₀L_c and ε₀L_c depend on the characteristic
    // length (the impedance scale Z₀ does not), so the wrong units leave R_s correct but
    // scale L_s and C_s by 10⁶.
    const Units palace_units(iodata.model.L0, iodata.model.Lc * iodata.model.L0);
    auto &imp = iodata.boundaries.impedance.emplace_back();
    imp.Rs = palace_units.Dimensionalize<Units::ValueType::IMPEDANCE>(impedance.Rs);
    imp.Ls = palace_units.Dimensionalize<Units::ValueType::INDUCTANCE>(impedance.Ls);
    imp.Cs = palace_units.Dimensionalize<Units::ValueType::CAPACITANCE>(impedance.Cs);
    imp.attributes = {kNaturalFaceAttribute};
  }
  // The curl-curl problems use the default linear solver of a driven simulation, as
  // DrivenSolver does: multigrid with a sparse direct coarse solve when Palace is built
  // with one, and otherwise GMRES with the shifted AMS preconditioner. The two reach the
  // solver through different paths of SolveManufactured, so shifted_ams selects the second
  // on any build; its impedance solve converges more slowly than the others, hence the
  // larger max_it (the restart length stays at 100: CheckConfiguration would otherwise set
  // max_size = max_it). The mass projection uses CG with Jacobi on a single level, needing
  // neither the auxiliary-space correction (there is no curl-curl null space to handle)
  // nor multigrid (the condition number of M does not grow with refinement); the default
  // max_it of 100 is too few for it on high-order tetrahedra (see SolveMassProjection),
  // and each CG iteration on M is cheap.
  const bool mass_only = (problem == Problem::MASS_PROJECTION);
  if (mass_only)
  {
    iodata.solver.linear.type = LinearSolver::JACOBI;
    iodata.solver.linear.krylov_solver = KrylovSolver::CG;
    iodata.solver.linear.mg_max_levels = 1;
    iodata.solver.linear.max_it = 2000;
  }
  else if (options.shifted_ams)
  {
    iodata.solver.linear.type = LinearSolver::AMS;
    if (robin)
    {
      iodata.solver.linear.max_it = 200;
      iodata.solver.linear.max_size = 100;
    }
  }
  // Quadrature for the source integral ∫ J·φ dΩ. Polynomial exactness requires this
  // integral to be exact, or Galerkin orthogonality no longer pins E_h = E_mms. For the
  // polynomial fields of all four problems, J has degree ≤ 2 per variable (total degree
  // ≤ 4), and φ ∈ ND_p has degree ≤ p per variable on hexahedra and ≤ p in total on
  // tetrahedra, so J·φ needs degree p + 2 per variable (Gauss tensor rule) or p + 4 in
  // total (simplex rule). At the exactness orders, MFEM's default 2p is exact with no
  // slack on order-2 hexahedra (4 per variable) and with one degree to spare on order-5
  // tetrahedra (9 of 10); 2p + 4 covers both element types at every order with margin and
  // also tightens the trigonometric source. (Geometry from the serial mesh, which every
  // rank holds in full, so ranks that own no elements still get a valid rule.)
  const mfem::IntegrationRule &source_ir =
      mfem::IntRules.Get(serial_mesh->GetElementGeometry(0), 2 * order + 4);
  // The same order for the surface integral ∮ U_mms·φ dS of the Neumann-face and impedance
  // problems on the faces (squares or triangles), U_mms = n×H_mms + γ n×(n×E_mms). For
  // their polynomial, on x = 1, n×H_mms has degree ≤ 2 per variable (total degree ≤ 3) and
  // the tangential trace (E_y, E_z) = (a(z), a(y)) of E_mms has degree 2; the tangential
  // trace of φ has degree ≤ p. So the n×H term needs p + 2 per variable or p + 3 in total,
  // and the γ term p + 2 either way, all well within 2p + 4.
  const mfem::IntegrationRule &boundary_ir =
      mfem::IntRules.Get(serial_mesh->GetBdrElementGeometry(0), 2 * order + 4);

  auto mesh = FinalizeAndDistribute(iodata, serial_mesh);

  // The manufactured source enters only through the right-hand side, so there is no port
  // or surface current excitation. SpaceOperator(iodata, mesh) rejects a driven problem
  // without one; the component constructor builds the same operator without that check
  // (as in test-libceed.cpp).
  SpaceOperator space_op(iodata.solver, iodata.domains, iodata.boundaries,
                         iodata.problem.type, iodata.units, mesh);
  mfem::VectorFunctionCoefficient e_exact(/*vdim=*/3, mms.field);
  mfem::VectorFunctionCoefficient curl_exact(/*vdim=*/3, mms.curl);
  // The volume source: J = ∇×(μ⁻¹∇×E_mms) − ω²εE_mms for all three curl-curl problems
  // (the Neumann-face and impedance problems add only the surface term below), and only
  // the mass part εE_mms (with coefficient 1 instead of −ω²) for the mass projection. The
  // backend supplies the curl-curl term for this case's μ_r, which carries the second
  // derivatives. Scaling the mass term component-wise equals εE only because the default
  // (identity) material axes make diag(ε_r) diagonal in the global frame (and likewise
  // for μ in the backends); a rotated tensor would need R diag(ε_r) Rᵀ here.
  const double mass_coef = mass_only ? 1.0 : -mms.omega * mms.omega;
  mfem::VectorFunctionCoefficient source(
      /*vdim=*/3,
      [&mms, mass_only, mass_coef](const mfem::Vector &x, mfem::Vector &f)
      {
        if (mass_only)
        {
          f = 0.0;
        }
        else
        {
          mms.curl_curl(x, mms.mu_r, f);
        }
        mfem::Vector e(3);
        mms.field(x, e);
        for (int d = 0; d < 3; d++)
        {
          f(d) += mass_coef * mms.epsilon_r[d] * e(d);
        }
      });
  // Surface data of the Neumann-face and impedance problems. Integrating the curl term by
  // parts with
  //   ∫ (∇×H)·φ dΩ = ∫ H·(∇×φ) dΩ + ∮ (n×H)·φ dS
  // (from ∇·(H×φ) = φ·(∇×H) − H·(∇×φ)) leaves ∮_Γ (n×H)·φ dS on the left, with
  // H = μ⁻¹∇×E; the PEC faces drop out because n×φ = 0 there. On the x = 1 face the
  // boundary condition is n×H + γ n×(n×E) = U, with γ = 0 for the Neumann face. Because
  // (n×(n×E))·φ = −(n×E)·(n×φ), substituting it moves γ ∮ (n×E)·(n×φ) dS to the left, which
  // is the production impedance term, and leaves −∮ U_mms·φ dS on the right with the data
  //   U_mms = n×H_mms + γ n×(n×E_mms),   H_mms = μ⁻¹∇×E_mms.
  // This is the paper's eq. 23 with Ψ_N = n×(∇×V_mms) (eq. 24) for the Neumann face, and
  // eq. 25 with Ψ_C = n×(∇×V_mms) + γ n×n×V_mms (eq. 26) for the impedance face. The
  // outward normal of the x = 1 face is +x̂, so n×H = (0, −H_z, H_y) and
  // n×(n×E) = n(n·E) − E = (0, −E_y, −E_z), and
  //   −U_mms = (0, H_z, −H_y) + γ (0, E_y, E_z).
  // Writing the normal out here, rather than taking it from the boundary element, keeps the
  // sign independent of how the mesh orients its boundary elements. H = μ⁻¹∇×E is diagonal
  // for the same identity-axes reason as the source. γ is complex for the impedance face,
  // so the data has an imaginary part, Im γ (0, E_y, E_z).
  const std::complex<double> gamma = robin ? impedance.Gamma(mms.omega) : 0.0;
  mfem::VectorFunctionCoefficient surface_data(
      /*vdim=*/3,
      [&mms, gamma](const mfem::Vector &x, mfem::Vector &g)
      {
        mfem::Vector curl(3);
        mms.curl(x, curl);
        g(0) = 0.0;
        g(1) = curl(2) / mms.mu_r[2];
        g(2) = -curl(1) / mms.mu_r[1];
        if (gamma.real() != 0.0)  // Zero for the Neumann face: skip evaluating E there.
        {
          mfem::Vector e(3);
          mms.field(x, e);
          g(1) += gamma.real() * e(1);
          g(2) += gamma.real() * e(2);
        }
      });
  mfem::VectorFunctionCoefficient surface_data_imag(
      /*vdim=*/3,
      [&mms, gamma](const mfem::Vector &x, mfem::Vector &g)
      {
        mfem::Vector e(3);
        mms.field(x, e);
        g(0) = 0.0;
        g(1) = gamma.imag() * e(1);
        g(2) = gamma.imag() * e(2);
      });
  // The marker selects the x = 1 face; it is only built (and its attribute checked) for
  // the Neumann-face and impedance problems, so the others accept any boundary numbering.
  mfem::Array<int> surface_marker;
  if (neumann || robin)
  {
    REQUIRE(serial_mesh->bdr_attributes.Find(kNaturalFaceAttribute) >= 0);
    surface_marker = mesh::AttrToMarker(serial_mesh->bdr_attributes.Max(),
                                        std::vector<int>{kNaturalFaceAttribute});
  }
  const BoundarySource surface_source{surface_data, surface_marker, boundary_ir,
                                      robin ? &surface_data_imag : nullptr};

  const ComplexVector E =
      mass_only ? SolveMassProjection(iodata, space_op, source, source_ir)
                : SolveManufactured(iodata, space_op, mms.omega, source, source_ir,
                                    (neumann || robin) ? &surface_source : nullptr,
                                    /*expect_damping=*/robin);
  return ComputeMmsErrors(space_op, E, e_exact, curl_exact);
}

SolveOne Solver(const MmsCase &mms, Problem problem, const SolveOptions &options = {})
{
  return [&mms, problem, options](int n, int order, mfem::Element::Type type,
                                  double linear_tol)
  { return SolveMmsError(mms, problem, n, order, type, linear_tol, options); };
}

// Order 3 on the 16³ mesh would be by far the most expensive solve of a sweep, so order 3
// stops at 8³. It also starts at 4³ like the other orders: a 2³ mesh (8 hexahedra, 48
// tetrahedra) is too coarse to resolve sin πx, so the 2 → 4 rate is pre-asymptotic, and
// the discrete eigenvalues near ω² are least accurate there (see kOmega). Order 3
// therefore has a single rate pair. The mass projection has no resonance and is cheaper,
// so neither reason applies to it; it shares these grids so that its report rows line up
// with the curl-curl problems'.
std::vector<int> Resolutions(int order)
{
  return (order < 3) ? std::vector<int>{4, 8, 16} : std::vector<int>{4, 8};
}

// Branch values of the impedance face: distinct, O(1), and nondimensional, so that
// dropping a branch or swapping two changes γ = 1/L_s + iω/R_s − ω²C_s visibly. At ω = 1
// the combined γ = 2/3 − 1/4 + i/2: the reactive branches do not nearly cancel
// (Re γ = 5/12), so the combined convergence sweep is sensitive to them too, not only to
// R_s. Re γ is not pushed higher because a stiffer real Robin term keeps the order-1
// hexahedral field error pre-asymptotic on the {4, 8, 16} grids: at Re γ = 7/4 its rate
// was 1.51, 1.47, 1.23, 1.07 for n = 4 → 64, outside the ±0.3 window until n ≈ 32, while
// at 5/12 it is 1.26 and 1.09, the same margin as the Neumann-face sweep.
constexpr double kRs = 2.0, kLs = 1.5, kCs = 0.25;
constexpr SurfaceImpedance kCombinedImpedance{kRs, kLs, kCs};

// Report dataset names: the problem, then the kind of check.
std::string DatasetPrefix(Problem problem)
{
  switch (problem)
  {
    case Problem::MASS_PROJECTION:
      return "mass-";
    case Problem::CURL_CURL_MASS:
      return "";
    case Problem::CURL_CURL_MASS_NEUMANN:
      return "neumann-";
    case Problem::CURL_CURL_MASS_IMPEDANCE:
      return "impedance-rlc-";
  }
  return "";
}

SolveOptions DefaultOptions(Problem problem)
{
  return (problem == Problem::CURL_CURL_MASS_IMPEDANCE) ? SolveOptions{kCombinedImpedance}
                                                        : SolveOptions{};
}

// The lowest exact orders of the polynomial fields (see CheckExactness).
const std::vector<ExactnessMesh> kExactnessMeshes = {{kHexahedron, /*order=*/2, /*n=*/4},
                                                     {kTetrahedron, /*order=*/5, /*n=*/2}};

}  // namespace

void CheckExactness(const MmsCase &polynomial, Problem problem)
{
  // All four operators are nonsingular, so when E_mms lies in the Nédélec space,
  // E_h = E_mms up to the iterative solver tolerance (Galerkin orthogonality with a unique
  // solution; for the mass projection, a projection reproduces anything already in the
  // space), and both the field and curl errors vanish. Unlike the magnetostatic check,
  // E_mms itself must be in ND_p, not only its curl in ∇×ND_p. Both polynomial fields (the
  // bubble field and its Neumann-face variant) have each component of degree ≤ 2 per
  // variable, in the matching Q_{1,2,2} × Q_{2,1,2} × Q_{2,2,1} ⊆ ND_2 pattern, and total
  // degree 4: order 2 suffices on hexahedra, while on tetrahedra ND_p contains the full
  // P_{p-1}, so order 5 is needed. A coarse n = 2 tetrahedral mesh keeps order 5 cheap.
  const auto &meshes = kExactnessMeshes;
  if (problem != Problem::CURL_CURL_MASS_IMPEDANCE)
  {
    mms::CheckExactness(Solver(polynomial, problem),
                        DatasetPrefix(problem) + "affine-polynomial", meshes);
    return;
  }

  // Impedance face. Following the paper's one-term-at-a-time approach, each branch is
  // checked on its own as well as combined, so a wrong coefficient in one branch (in K, C,
  // or M) shows up as a failure of that branch's section. Every pairing keeps R_s: L_s or
  // C_s alone would give a real γ and bring back the question of a cavity resonance near
  // ω². The branches are part of the report dataset name, so the rows of each pairing stay
  // apart. The combined face at a second frequency is CheckImpedanceExactnessAtOmega08.
  struct Branches
  {
    const char *name, *dataset;
    SurfaceImpedance impedance;
  };
  const std::array<Branches, 4> pairings = {
      Branches{"R", "impedance-r-affine-polynomial", {kRs, 0.0, 0.0}},
      Branches{"RL", "impedance-rl-affine-polynomial", {kRs, kLs, 0.0}},
      Branches{"RC", "impedance-rc-affine-polynomial", {kRs, 0.0, kCs}},
      Branches{"RLC", "impedance-rlc-affine-polynomial", kCombinedImpedance}};
  for (const auto &[name, dataset, impedance] : pairings)
  {
    DYNAMIC_SECTION("impedance " << name)
    {
      mms::CheckExactness(Solver(polynomial, problem, {impedance}), dataset, meshes);
    }
  }
}

void CheckImpedanceExactnessAtOmega08(const MmsCase &polynomial)
{
  // The combined face at a second frequency. Palace's K, C, and M do not depend on ω; the
  // solve weights them by 1, iω, and −ω². At ω = 1 these powers coincide in magnitude, so
  // a branch assembled into the wrong matrix with a compensating sign (for example C_s in
  // K with a minus sign: −C_s against −ω²C_s) would still pass. At ω = 0.8 it does not.
  // R_s > 0 keeps the operator nonsingular at this ω as well.
  //
  // Its hexahedral solve is also the one that pins the shifted AMS preconditioner, so that
  // builds with a sparse direct solver cover that path of SolveManufactured too (see
  // SolveMmsError).
  //
  // This is the impedance check of the default unit tests (the branch-by-branch check
  // above is slower): it involves all three branches and the damping matrix, and both
  // solver paths.
  MmsCase shifted = polynomial;
  shifted.omega = 0.8;
  mms::CheckExactness(
      [&shifted](int n, int order, mfem::Element::Type type, double linear_tol)
      {
        const bool shifted_ams = (type == mfem::Element::HEXAHEDRON);
        return SolveMmsError(shifted, Problem::CURL_CURL_MASS_IMPEDANCE, n, order, type,
                             linear_tol, {kCombinedImpedance, shifted_ams});
      },
      "impedance-rlc-omega0.8-affine-polynomial", kExactnessMeshes);
}

void CheckConvergence(const MmsCase &smooth, Problem problem)
{
  // For order-p (first-kind) Nédélec elements, both the L2 field error and the L2 curl
  // error of the curl-curl solution converge as O(h^p) for a smooth solution (Monk,
  // "Finite Element Methods for Maxwell's Equations," 2003). The paper's eq. 29,
  // e ∝ N^(−2/3) for second-order tetrahedra with N unknowns, is the p = 2 case of this,
  // since N ∝ h^(−3) in 3D. The L2 projection's field error is bounded by the best
  // approximation error, also O(h^p) (ND_p contains the complete polynomials of degree
  // p − 1), but nothing controls its curl, which is reported only.
  const RateOffsets rate_offsets = (problem == Problem::MASS_PROJECTION)
                                       ? RateOffsets{0, std::nullopt}
                                       : RateOffsets{0, 0};
  mms::CheckConvergence(Solver(smooth, problem, DefaultOptions(problem)),
                        DatasetPrefix(problem) + "cartesian-smooth", "trig",
                        {kHexahedron, kTetrahedron}, Resolutions, rate_offsets);
}

void CheckAgreement(const MmsCase &candidate, const MmsCase &reference, Problem problem)
{
  // The backends' callbacks include the strong-form curl-curl term and, for the
  // Neumann-face and impedance problems, the curl in the surface data.
  REQUIRE(candidate.mu_r == reference.mu_r);
  REQUIRE(candidate.epsilon_r == reference.epsilon_r);
  REQUIRE(candidate.omega == reference.omega);
  constexpr int n = 4, order = 2;
  const auto solve = [problem](const MmsCase &mms)
  {
    return [&mms, problem](double linear_tol)
    {
      return SolveMmsError(mms, problem, n, order, mfem::Element::HEXAHEDRON, linear_tol,
                           DefaultOptions(problem));
    };
  };
  mms::CheckAgreement(solve(candidate), solve(reference));
}

}  // namespace palace::testing::mms::driven
