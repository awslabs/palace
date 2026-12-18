// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cmath>
#include <complex>
#include <memory>
#include <random>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/bilinearform.hpp"
#include "fem/errorindicator.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "linalg/entityjacobi.hpp"
#include "linalg/errorestimator.hpp"
#include "linalg/iterative.hpp"
#include "linalg/jacobi.hpp"
#include "linalg/rap.hpp"
#include "linalg/vector.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/dorfler.hpp"

namespace palace
{

using namespace Catch::Matchers;

namespace
{

auto LoadMesh(MPI_Comm comm, const std::string &input)
{
  mfem::Mesh smesh(input, 1, 1);
  smesh.EnsureNodes();
  for (int i = 0; i < smesh.GetNE(); i++)
  {
    smesh.SetAttribute(i, 1);
  }
  smesh.SetAttributes();
  if (Mpi::Size(comm) > smesh.GetNE())
  {
    SKIP("Mesh has fewer elements than processes");
  }
  return Mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
}

void FillRandom(Vector &v, unsigned seed)
{
  std::mt19937 gen(seed);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  auto *h = v.HostWrite();
  for (int i = 0; i < v.Size(); i++)
  {
    h[i] = dist(gen);
  }
}

// Diagonal tensor coefficient, a^p on attribute 1 and b^p on attribute 2.
struct PiecewiseDiagonal
{
  mfem::MatrixConstantCoefficient c1, c2;
  mfem::PWMatrixCoefficient pw;

  static mfem::DenseMatrix Diag(const double (&a)[3], double p)
  {
    mfem::DenseMatrix m(3);
    m = 0.0;
    for (int i = 0; i < 3; i++)
    {
      m(i, i) = std::pow(a[i], p);
    }
    return m;
  }

  PiecewiseDiagonal(const double (&a)[3], double b, double p)
    : c1(Diag(a, p)), c2(Diag({b, b, b}, p)),
      pw(3, mfem::Array<int>({1, 2}), mfem::Array<mfem::MatrixCoefficient *>({&c1, &c2}))
  {
  }
};

}  // namespace

// The error estimators integrate the flux error with one libCEED sub-operator per element
// geometry type, all reading the same field vectors. libCEED re-gathers a passive input
// only when its vector's state changes, and for complex fields the vectors are re-pointed
// from the real to the imaginary part between the two integration passes, so every
// sub-operator must see those updates: on a mixed mesh, a second estimate and the imaginary
// pass must not reuse the data of the first estimate for the geometry types other than the
// first.
TEST_CASE("Flux error estimators on mixed-geometry meshes",
          "[errorestimator][Serial][Parallel][GPU]")
{
  const auto comm = MPI_COMM_WORLD;
  auto mesh =
      LoadMesh(comm, std::string(PALACE_TEST_DATA_DIR "/mesh/fichera-mixed-p2.mesh"));
  const int dim = mesh.Dimension();
  REQUIRE(dim == 3);
  constexpr int order = 2;
  fem::DefaultIntegrationOrder::p_trial = order;

  config::MaterialData material;
  material.attributes = {1};
  material.epsilon_r.s = {2.0, 3.0, 4.0};
  material.mu_r.s = {1.0, 1.5, 2.0};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::EIGENMODE, mesh);

  mfem::ND_FECollection nd_fec(order, dim);
  mfem::RT_FECollection rt_fec(order - 1, dim);
  FiniteElementSpaceHierarchy nd_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &nd_fec));
  FiniteElementSpaceHierarchy rt_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &rt_fec));
  auto &nd_fespace = nd_fespaces.GetFinestFESpace();
  auto &rt_fespace = rt_fespaces.GetFinestFESpace();

  // Tight flux projection so that the complex (paired) and real solves agree well beyond
  // the tolerance used below.
  constexpr double tol = 1.0e-14;
  constexpr int max_it = 1000, print = 0;
  constexpr bool use_mg = false;

  auto Compare = [&](const Vector &actual, const Vector &expected, const char *what)
  {
    REQUIRE(actual.Size() == mesh.GetNE());
    REQUIRE(expected.Size() == actual.Size());
    const auto *ha = actual.HostRead();
    const auto *he = expected.HostRead();
    int num_bad = 0;
    double max_rel = 0.0;
    for (int i = 0; i < actual.Size(); i++)
    {
      const double rel = std::abs(ha[i] - he[i]) / std::max(std::abs(he[i]), 1.0e-300);
      max_rel = std::max(max_rel, rel);
      num_bad += (rel > 1.0e-8);
    }
    INFO(what << ": max relative difference " << max_rel);
    CHECK(num_bad == 0);
  };

  // MakeEstimator() constructs a fresh estimator of the requested type; a fresh estimator's
  // first estimate is always correct and serves as the reference.
  auto Run = [&](auto MakeEstimator, const FiniteElementSpace &fespace)
  {
    ComplexVector X(fespace.GetTrueVSize());
    X.UseDevice(true);
    FillRandom(X.Real(), 7);
    FillRandom(X.Imag(), 11);

    ErrorIndicator ref_re, ref_im;
    MakeEstimator(Vector()).AddErrorIndicator(X.Real(), 1.0, ref_re);
    MakeEstimator(Vector()).AddErrorIndicator(X.Imag(), 1.0, ref_im);
    {
      // The two parts give different estimates, so that reading the wrong part is detected.
      const auto *hre = ref_re.Local().HostRead();
      const auto *him = ref_im.Local().HostRead();
      int distinct = 0;
      for (int i = 0; i < ref_re.Local().Size(); i++)
      {
        distinct += (std::abs(hre[i] - him[i]) > 1.0e-6 * std::max(hre[i], him[i]));
      }
      Mpi::GlobalSum(1, &distinct, comm);
      REQUIRE(distinct > 0);
    }

    SECTION("Repeated real estimates")
    {
      auto estimator = MakeEstimator(Vector());
      ErrorIndicator first, second;
      estimator.AddErrorIndicator(X.Real(), 1.0, first);
      estimator.AddErrorIndicator(X.Imag(), 1.0, second);
      Compare(first.Local(), ref_re.Local(), "first real estimate");
      Compare(second.Local(), ref_im.Local(), "second real estimate");
    }

    SECTION("Complex estimate")
    {
      auto estimator = MakeEstimator(ComplexVector());
      ErrorIndicator ind_c;
      // Complex electric fields require their frequency; this constant material does not
      // depend on it, so any fixture frequency gives the same estimate.
      constexpr double omega = 1.0;
      if constexpr (requires { estimator.AddErrorIndicator(X, 1.0, omega, ind_c); })
      {
        estimator.AddErrorIndicator(X, 1.0, omega, ind_c);
      }
      else
      {
        estimator.AddErrorIndicator(X, 1.0, ind_c);  // Magnetic flux: no frequency
      }
      Vector expected(ref_re.Local().Size());
      {
        const auto *hre = ref_re.Local().HostRead();
        const auto *him = ref_im.Local().HostRead();
        auto *he = expected.HostWrite();
        for (int i = 0; i < expected.Size(); i++)
        {
          // At the same physical energy denominator, a peak phasor's squared
          // error has half the weight of each instantaneous real-field result.
          he[i] = std::sqrt(0.5 * (hre[i] * hre[i] + him[i] * him[i]));
        }
      }
      Compare(ind_c.Local(), expected, "complex estimate");
    }
  };

  SECTION("Curl flux estimator")
  {
    Run(
        [&](auto vec_type)
        {
          return CurlFluxErrorEstimator<decltype(vec_type)>(mat_op, rt_fespace, nd_fespaces,
                                                            tol, max_it, print, use_mg);
        },
        rt_fespace);
  }

  SECTION("Gradient flux estimator")
  {
    Run(
        [&](auto vec_type)
        {
          return GradFluxErrorEstimator<decltype(vec_type)>(mat_op, nd_fespace, rt_fespaces,
                                                            tol, max_it, print, use_mg);
        },
        nd_fespace);
  }
}

// With the entity blocks, the flux projection stops on the residual norm of Jacobi
// preconditioning, so that on flat elements its error at a given tolerance is about that of
// Jacobi preconditioning, at most twice here (stopping on the residual norm of the blocks,
// it is two orders of magnitude larger).
TEST_CASE("Flux projection accuracy on flat elements", "[errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  auto smesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON);
  smesh.Transform(
      [](const mfem::Vector &x, mfem::Vector &y)
      {
        y = x;
        y(2) *= 1.0e-3;
      });
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  constexpr int order = 3, max_it = 100000;
  constexpr double tol = 1.0e-6;
  fem::DefaultIntegrationOrder::p_trial = order;
  mfem::ND_FECollection nd_fec(order, 3);
  mfem::RT_FECollection rt_fec(order - 1, 3);
  MaterialPropertyCoefficient coeff(mesh.MaxCeedAttribute());
  coeff.AddMaterialProperty(mesh.GetCeedAttributes(1), 2.0);

  auto Check = [&](const mfem::FiniteElementCollection &smooth_fec,
                   const mfem::FiniteElementCollection &rhs_fec)
  {
    FiniteElementSpaceHierarchy smooth_fespaces(
        std::make_unique<FiniteElementSpace>(mesh, &smooth_fec));
    const auto &smooth_fespace = smooth_fespaces.GetFinestFESpace();
    FiniteElementSpace rhs_fespace(mesh, &rhs_fec);
    if (!EntityBlockJacobiSolver<Operator>::Supported(smooth_fespace))
    {
      SKIP("The flux projection does not use entity blocks with this backend");
    }
    BilinearForm m(smooth_fespace), flux(rhs_fespace, smooth_fespace);
    m.AddDomainIntegrator<VectorFEMassIntegrator>();
    flux.AddDomainIntegrator<VectorFEMassIntegrator>(coeff);
    ParOperator M(m.PartialAssemble(), smooth_fespace);
    ParOperator Flux(flux.PartialAssemble(), rhs_fespace, smooth_fespace, false);
    const int n = smooth_fespace.GetTrueVSize();
    Vector x(rhs_fespace.GetTrueVSize()), b(n), y(n), y_jacobi(n), y_ref(n), Mv(n);
    FillRandom(x, Mpi::Rank(comm) + 3);
    Flux.Mult(x, b);
    auto MNorm = [&](const Vector &v)
    {
      M.Mult(v, Mv);
      return std::sqrt(linalg::Dot(comm, Mv, v));
    };

    FluxProjector<Vector> proj(coeff, smooth_fespaces, rhs_fespace, tol, max_it, 0, false);
    const int its = proj.NumTotalMultIterations();
    proj.Mult(x, y);
    const int its_ebj = proj.NumTotalMultIterations() - its;
    FluxProjector<Vector> ref(coeff, smooth_fespaces, rhs_fespace, 1.0e-12, max_it, 0,
                              false);
    ref.Mult(x, y_ref);
    JacobiSmoother<Operator> jacobi(comm);
    jacobi.SetOperator(M);
    CgSolver<Operator> pcg(comm, 0);
    pcg.SetOperator(M);
    pcg.SetPreconditioner(jacobi);
    pcg.SetRelTol(tol);
    pcg.SetMaxIter(max_it);
    y_jacobi = 0.0;
    pcg.Mult(b, y_jacobi);
    REQUIRE(pcg.GetConverged());

    const double norm_ref = MNorm(y_ref);
    y -= y_ref;
    y_jacobi -= y_ref;
    const double err = MNorm(y) / norm_ref, err_jacobi = MNorm(y_jacobi) / norm_ref;
    INFO("relative M-norm errors " << err << " (Jacobi " << err_jacobi << "), iterations "
                                   << its_ebj << " (Jacobi " << pcg.GetNumIterations()
                                   << ")");
    CHECK(err <= 2.0 * err_jacobi);
    CHECK(2 * its_ebj <= pcg.GetNumIterations());
  };
  Check(rt_fec, nd_fec);
  Check(nd_fec, rt_fec);
}

// In 2D, B = ∇ × E is a scalar in an L2 space with INTEGRAL map type (B = 1 / det(J) ̂B).
// Its smooth H1 reconstruction is exact for a uniform B, so the estimate vanishes,
// including on a graded mesh where det(J) varies between elements.
TEST_CASE("2D curl flux error estimator", "[errorestimator][Serial][Parallel][GPU]")
{
  const auto comm = MPI_COMM_WORLD;
  const auto elem_type = GENERATE(mfem::Element::TRIANGLE, mfem::Element::QUADRILATERAL);
  auto smesh = mfem::Mesh::MakeCartesian2D(4, 4, elem_type);
  for (int i = 0; i < smesh.GetNV(); i++)
  {
    double *v = smesh.GetVertex(i);
    v[0] = v[0] * v[0];
    v[1] = 0.5 * v[1] * (1.0 + v[1]);
  }
  if (Mpi::Size(comm) > smesh.GetNE())
  {
    SKIP("Mesh has fewer elements than processes");
  }
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  constexpr int order = 2;
  fem::DefaultIntegrationOrder::p_trial = order;

  config::MaterialData material;
  material.attributes = {1};
  material.mu_r.s = {2.0, 2.0, 2.0};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::EIGENMODE, mesh);

  mfem::ND_FECollection nd_fec(order, 2);
  mfem::H1_FECollection h1_fec(order, 2);
  mfem::L2_FECollection l2_fec(order - 1, 2, mfem::BasisType::GaussLegendre,
                               mfem::FiniteElement::INTEGRAL);
  FiniteElementSpace nd_fespace(mesh, &nd_fec), l2_fespace(mesh, &l2_fec);
  FiniteElementSpaceHierarchy h1_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &h1_fec));

  // B = ∇ × E = 1 for E = (-y, x) / 2.
  mfem::ParGridFunction E(&nd_fespace.Get());
  mfem::VectorFunctionCoefficient E_coeff(2,
                                          [](const mfem::Vector &x, mfem::Vector &v)
                                          {
                                            v(0) = -0.5 * x(1);
                                            v(1) = 0.5 * x(0);
                                          });
  E.ProjectCoefficient(E_coeff);
  Vector e(nd_fespace.GetTrueVSize()), b(l2_fespace.GetTrueVSize());
  e.UseDevice(true);
  b.UseDevice(true);
  E.GetTrueDofs(e);
  l2_fespace.GetDiscreteInterpolator(nd_fespace).Mult(e, b);

  CurlFluxErrorEstimator<Vector> estimator(mat_op, l2_fespace, h1_fespaces, 1.0e-14, 1000,
                                           0, false);
  ErrorIndicator indicator;
  estimator.AddErrorIndicator(b, 1.0, indicator);
  CHECK(indicator.Max(comm) < 1.0e-10);

  // The error QFunction requires the INTEGRAL map type.
  mfem::L2_FECollection l2_value_fec(order - 1, 2);
  FiniteElementSpace l2_value_fespace(mesh, &l2_value_fec);
  CHECK_THROWS(CurlFluxErrorEstimator<Vector>(mat_op, l2_value_fespace, h1_fespaces,
                                              1.0e-14, 1000, 0, false));
}

// The flux error estimators use the background material of the PML regions (the stretched
// PML tensors replace it only in the system matrices): the error indicators match those of
// the same mesh and fields without PML, rather than vanishing in the PML and spuriously
// growing at the PML interface.
TEST_CASE("Flux error estimators use the background material in PML regions",
          "[errorestimator][pml][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  auto smesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::HEXAHEDRON);
  for (int i = 0; i < smesh.GetNE(); i++)
  {
    mfem::Vector c;
    smesh.GetElementCenter(i, c);
    smesh.SetAttribute(i, (c(2) > 0.75) ? 2 : 1);  // +z PML layer of thickness 0.25
  }
  smesh.SetAttributes();
  smesh.EnsureNodes();
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  constexpr int order = 2;
  fem::DefaultIntegrationOrder::p_trial = order;

  std::vector<config::MaterialData> materials(2);
  for (int k = 0; k < 2; k++)
  {
    materials[k].attributes = {k + 1};
    materials[k].epsilon_r.s = {2.0, 3.0, 4.0};
    materials[k].mu_r.s = {1.0, 1.5, 2.0};
  }
  config::PMLData pml;
  pml.attributes = {2};
  pml.reference_frequency = 2.0;
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op_pml(materials, periodic, ProblemType::DRIVEN, mesh, {pml});
  MaterialOperator mat_op_ref(materials, periodic, ProblemType::DRIVEN, mesh);
  REQUIRE(mat_op_pml.HasPML());
  REQUIRE(!mat_op_ref.HasPML());

  mfem::ND_FECollection nd_fec(order, mesh.Dimension());
  mfem::RT_FECollection rt_fec(order - 1, mesh.Dimension());
  FiniteElementSpaceHierarchy nd_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &nd_fec));
  FiniteElementSpaceHierarchy rt_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &rt_fec));
  auto &nd_fespace = nd_fespaces.GetFinestFESpace();
  auto &rt_fespace = rt_fespaces.GetFinestFESpace();
  constexpr double tol = 1.0e-14;
  constexpr int max_it = 1000, print = 0;
  constexpr bool use_mg = false;

  auto Check = [&](auto MakeEstimator, const FiniteElementSpace &fespace)
  {
    Vector X(fespace.GetTrueVSize());
    X.UseDevice(true);
    FillRandom(X, 13);
    ErrorIndicator ind_pml, ind_ref;
    MakeEstimator(mat_op_pml).AddErrorIndicator(X, 1.0, ind_pml);
    MakeEstimator(mat_op_ref).AddErrorIndicator(X, 1.0, ind_ref);
    const auto *hp = ind_pml.Local().HostRead();
    const auto *hr = ind_ref.Local().HostRead();
    REQUIRE(ind_pml.Local().Size() == mesh.GetNE());
    for (int i = 0; i < mesh.GetNE(); i++)
    {
      INFO("element " << i << " (attribute " << mesh.Get().GetAttribute(i) << ")");
      CHECK(hr[i] > 0.0);
      CHECK_THAT(hp[i], WithinRel(hr[i], 1.0e-8));
    }
  };

  SECTION("Curl flux estimator")
  {
    Check(
        [&](const MaterialOperator &mat_op)
        {
          return CurlFluxErrorEstimator<Vector>(mat_op, rt_fespace, nd_fespaces, tol,
                                                max_it, print, use_mg);
        },
        rt_fespace);
  }

  SECTION("Gradient flux estimator")
  {
    Check(
        [&](const MaterialOperator &mat_op)
        {
          return GradFluxErrorEstimator<Vector>(mat_op, nd_fespace, rt_fespaces, tol,
                                                max_it, print, use_mg);
        },
        nd_fespace);
  }
}

// The flux error is measured in the energy norm, ‖ε^{-1/2} (D − ε E)‖ for the gradient flux
// and ‖μ^{1/2} (H − μ⁻¹ B)‖ for the curl flux, so the recovered flux must be the projection
// which minimizes it: (ψ, ε⁻¹ D) = (ψ, E) and (ψ, μ H) = (ψ, B) for every ψ in the smooth
// space. Across a material interface this differs from the unweighted projection
// (ψ, D) = (ψ, ε E), which is checked as well so that the test can tell the two apart.
TEST_CASE("Flux recovery minimizes the energy-norm error across material interfaces",
          "[errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  mfem::Mesh smesh =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  smesh.EnsureNodes();
  for (int i = 0; i < smesh.GetNE(); i++)
  {
    mfem::Vector c;
    smesh.GetElementCenter(i, c);
    smesh.SetAttribute(i, (c(0) < 0.5) ? 1 : 2);
  }
  smesh.SetAttributes();
  REQUIRE(Mpi::Size(comm) <= smesh.GetNE());
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  constexpr int order = 2;
  fem::DefaultIntegrationOrder::p_trial = order;

  // Material 1 is anisotropic so that the inverse of a full tensor coefficient is
  // exercised.
  const double eps1[3] = {2.0, 3.0, 4.0}, mu1[3] = {1.0, 1.5, 2.0};
  constexpr double eps2 = 10.0, mu2 = 0.5;
  std::vector<config::MaterialData> materials(2);
  materials[0].attributes = {1};
  materials[0].epsilon_r.s = {eps1[0], eps1[1], eps1[2]};
  materials[0].mu_r.s = {mu1[0], mu1[1], mu1[2]};
  materials[1].attributes = {2};
  materials[1].epsilon_r.s.fill(eps2);
  materials[1].mu_r.s.fill(mu2);
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op(materials, periodic, ProblemType::EIGENMODE, mesh);

  mfem::ND_FECollection nd_fec(order, 3);
  mfem::RT_FECollection rt_fec(order - 1, 3);
  FiniteElementSpaceHierarchy nd_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &nd_fec));
  FiniteElementSpaceHierarchy rt_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &rt_fec));
  auto &nd_fespace = nd_fespaces.GetFinestFESpace();
  auto &rt_fespace = rt_fespaces.GetFinestFESpace();
  constexpr double tol = 1.0e-14;
  constexpr int max_it = 1000, print = 0;
  constexpr bool use_mg = false;

  // Relative residuals of the weighted and unweighted projection equations, assembled
  // directly with MFEM, for the flux G recovered in smooth_fespace from F in rhs_fespace.
  auto Residuals = [&](const FiniteElementSpace &smooth_fespace,
                       const FiniteElementSpace &rhs_fespace, const Vector &F,
                       const Vector &G, mfem::MatrixCoefficient &coeff,
                       mfem::MatrixCoefficient &inv_coeff)
  {
    auto Mass = [&](mfem::MatrixCoefficient *Q)
    {
      mfem::ParBilinearForm m(
          const_cast<mfem::ParFiniteElementSpace *>(&smooth_fespace.Get()));
      m.AddDomainIntegrator(Q ? new mfem::VectorFEMassIntegrator(*Q)
                              : new mfem::VectorFEMassIntegrator());
      m.Assemble();
      m.Finalize();
      return std::unique_ptr<mfem::HypreParMatrix>(m.ParallelAssemble());
    };
    auto Mixed = [&](mfem::MatrixCoefficient *Q)
    {
      mfem::ParMixedBilinearForm b(
          const_cast<mfem::ParFiniteElementSpace *>(&rhs_fespace.Get()),
          const_cast<mfem::ParFiniteElementSpace *>(&smooth_fespace.Get()));
      b.AddDomainIntegrator(Q ? new mfem::VectorFEMassIntegrator(*Q)
                              : new mfem::VectorFEMassIntegrator());
      b.Assemble();
      b.Finalize();
      return std::unique_ptr<mfem::HypreParMatrix>(b.ParallelAssemble());
    };
    auto Residual = [&](mfem::HypreParMatrix &M, mfem::HypreParMatrix &B)
    {
      mfem::Vector r(G.Size()), b(G.Size());
      B.Mult(F, b);
      M.Mult(G, r);
      r -= b;
      return std::sqrt(mfem::InnerProduct(comm, r, r) / mfem::InnerProduct(comm, b, b));
    };
    return std::pair{Residual(*Mass(&inv_coeff), *Mixed(nullptr)),
                     Residual(*Mass(nullptr), *Mixed(&coeff))};
  };

  SECTION("Gradient flux")
  {
    PiecewiseDiagonal eps(eps1, eps2, 1.0), inv_eps(eps1, eps2, -1.0);
    FluxProjector<Vector> projector(
        MaterialPropertyCoefficient(mat_op.GetAttributeToMaterial(),
                                    mat_op.GetPermittivityReal()),
        rt_fespaces, nd_fespace, tol, max_it, print, use_mg);
    Vector E(nd_fespace.GetTrueVSize()), D(rt_fespace.GetTrueVSize());
    FillRandom(E, 7);
    projector.Mult(E, D);
    const auto [weighted, unweighted] =
        Residuals(rt_fespace, nd_fespace, E, D, eps.pw, inv_eps.pw);
    CHECK(weighted < 1.0e-10);
    CHECK(unweighted > 1.0e-3);
  }

  SECTION("Curl flux")
  {
    PiecewiseDiagonal mu(mu1, mu2, 1.0), inv_mu(mu1, mu2, -1.0);
    FluxProjector<Vector> projector(
        MaterialPropertyCoefficient(mat_op.GetAttributeToMaterial(),
                                    mat_op.GetCurlCurlInvPermeability()),
        nd_fespaces, rt_fespace, tol, max_it, print, use_mg);
    Vector B(rt_fespace.GetTrueVSize()), H(nd_fespace.GetTrueVSize());
    FillRandom(B, 11);
    projector.Mult(B, H);
    // The projector's coefficient is μ⁻¹, so its inverse weighting is μ.
    const auto [weighted, unweighted] =
        Residuals(nd_fespace, rt_fespace, B, H, inv_mu.pw, mu.pw);
    CHECK(weighted < 1.0e-10);
    CHECK(unweighted > 1.0e-3);
  }
}

TEST_CASE("Dorfler marking with processes without error",
          "[errorestimator][Serial][Parallel]")
{
  // All the error is on the first process. The second has only zero estimates, as for
  // masked PML elements, and the others none: they must not lower the threshold, and the
  // marking is that of the first process alone, the largest estimate.
  MPI_Comm comm = Mpi::World();
  const int rank = Mpi::Rank(comm);
  Vector e((rank == 0) ? 3 : (rank == 1) ? 2 : 0);
  e = 0.0;
  if (rank == 0)
  {
    e(0) = 1.0;
    e(1) = 3.0;
    e(2) = 2.0;
  }
  const auto [threshold, marked_fraction] = utils::ComputeDorflerThreshold(comm, e, 0.5);
  CHECK(threshold == 3.0);
  CHECK_THAT(marked_fraction, WithinRel(9.0 / 14.0, 1.0e-14));
}

// The elements of a process are split among its OpenMP threads, so with fewer elements than
// threads, the libCEED operators of some threads are empty (as when a mesh has fewer
// elements than processes, one element on each). With a single element, the recovered
// flux B = ∇ × E = 1 is exact and the error vanishes.
TEST_CASE("Flux error estimator on threads without elements",
          "[errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  auto smesh = mfem::Mesh::MakeCartesian2D(1, 1, mfem::Element::QUADRILATERAL);
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  constexpr int order = 2;
  fem::DefaultIntegrationOrder::p_trial = order;

  config::MaterialData material;
  material.attributes = {1};
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op({material}, periodic, ProblemType::EIGENMODE, mesh);

  mfem::ND_FECollection nd_fec(order, 2);
  mfem::H1_FECollection h1_fec(order, 2);
  mfem::L2_FECollection l2_fec(order - 1, 2, mfem::BasisType::GaussLegendre,
                               mfem::FiniteElement::INTEGRAL);
  FiniteElementSpace nd_fespace(mesh, &nd_fec), l2_fespace(mesh, &l2_fec);
  FiniteElementSpaceHierarchy h1_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &h1_fec));

  mfem::ParGridFunction E(&nd_fespace.Get());
  mfem::VectorFunctionCoefficient E_coeff(2,
                                          [](const mfem::Vector &x, mfem::Vector &v)
                                          {
                                            v(0) = -0.5 * x(1);
                                            v(1) = 0.5 * x(0);
                                          });
  E.ProjectCoefficient(E_coeff);
  Vector e(nd_fespace.GetTrueVSize()), b(l2_fespace.GetTrueVSize());
  E.GetTrueDofs(e);
  l2_fespace.GetDiscreteInterpolator(nd_fespace).Mult(e, b);

  CurlFluxErrorEstimator<Vector> estimator(mat_op, l2_fespace, h1_fespaces, 1.0e-14, 1000,
                                           0, false);
  ErrorIndicator indicator;
  estimator.AddErrorIndicator(b, 1.0, indicator);
  CHECK(indicator.Local().Size() == mesh.GetNE());
  CHECK(indicator.Max(comm) < 1.0e-10);
}

// Consecutive flux projections into the same output vector start from the previous
// solution, scaled to the closest multiple of it: a flux proportional to the previous one
// (with a complex factor) needs no iterations, an unrelated one about as many as from zero
// (with Jacobi preconditioning, up to 1% more), and the result has the same accuracy.
TEST_CASE("Flux projection initial guess", "[errorestimator][Serial][Parallel]")
{
  const auto comm = MPI_COMM_WORLD;
  auto smesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON);
  smesh.Transform(
      [](const mfem::Vector &x, mfem::Vector &y)
      {
        y = x;
        y(2) *= 0.1 + x(0);
      });
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  constexpr int order = 2;
  fem::DefaultIntegrationOrder::p_trial = order;
  mfem::ND_FECollection nd_fec(order, 3);
  mfem::RT_FECollection rt_fec(order - 1, 3);
  FiniteElementSpace nd_fespace(mesh, &nd_fec);
  FiniteElementSpaceHierarchy rt_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &rt_fec));
  const auto &rt_fespace = rt_fespaces.GetFinestFESpace();
  MaterialPropertyCoefficient coeff(mesh.MaxCeedAttribute());
  coeff.AddMaterialProperty(mesh.GetCeedAttributes(1), 2.0);
  BilinearForm m(rt_fespace);
  m.AddDomainIntegrator<VectorFEMassIntegrator>();
  ParOperator M(m.PartialAssemble(), rt_fespace);
  constexpr int max_it = 10000, print = 0;

  auto Check = [&](auto vec_type, std::complex<double> s)
  {
    using VecType = decltype(vec_type);
    const int n = nd_fespace.GetTrueVSize(), nr = rt_fespace.GetTrueVSize();
    auto Random = [n](unsigned seed)
    {
      VecType x(n);
      if constexpr (std::is_same_v<VecType, ComplexVector>)
      {
        FillRandom(x.Real(), seed);
        FillRandom(x.Imag(), seed + 1);
      }
      else
      {
        FillRandom(x, seed);
      }
      return x;
    };
    auto MNorm = [&](const VecType &v)
    {
      Vector Mv(nr);
      if constexpr (std::is_same_v<VecType, ComplexVector>)
      {
        M.Mult(v.Real(), Mv);
        double vMv = linalg::Dot(comm, Mv, v.Real());
        M.Mult(v.Imag(), Mv);
        return std::sqrt(vMv + linalg::Dot(comm, Mv, v.Imag()));
      }
      else
      {
        M.Mult(v, Mv);
        return std::sqrt(linalg::Dot(comm, Mv, v));
      }
    };
    auto Solve = [](const FluxProjector<VecType> &proj, const VecType &x, VecType &y)
    {
      const int its = proj.NumTotalMultIterations();
      proj.Mult(x, y);
      return proj.NumTotalMultIterations() - its;
    };
    const VecType x1 = Random(Mpi::Rank(comm) + 1), x3 = Random(Mpi::Rank(comm) + 7);
    VecType x2(x1);
    if constexpr (std::is_same_v<VecType, ComplexVector>)
    {
      x2 *= s;
    }
    else
    {
      x2 *= s.real();
    }
    FluxProjector<VecType> proj(coeff, rt_fespaces, nd_fespace, 1.0e-10, max_it, print,
                                false);
    VecType y(nr), y_zero(nr), y_ref(nr);
    const int its1 = Solve(proj, x1, y);
    const int its2 = Solve(proj, x2, y);
    const int its3 = Solve(proj, x3, y);
    FluxProjector<VecType> zero(coeff, rt_fespaces, nd_fespace, 1.0e-10, max_it, print,
                                false);
    const int its3_zero = Solve(zero, x3, y_zero);
    FluxProjector<VecType> ref(coeff, rt_fespaces, nd_fespace, 1.0e-14, max_it, print,
                               false);
    Solve(ref, x3, y_ref);
    INFO("iterations " << its1 << ", proportional " << its2 << ", unrelated " << its3
                       << " (from zero " << its3_zero << ")");
    REQUIRE(its1 >= 20);
    CHECK(4 * its2 <= its1);
    CHECK(its3 <= its3_zero + its3_zero / 100 + 2);
    y -= y_ref;
    y_zero -= y_ref;
    const double norm_ref = MNorm(y_ref), err = MNorm(y) / norm_ref,
                 err_zero = MNorm(y_zero) / norm_ref;
    INFO("relative M-norm errors " << err << " (from zero " << err_zero << ")");
    CHECK(err <= 1.0e-8);
    CHECK(err_zero <= 1.0e-8);
  };
  Check(Vector(), 1.7);
  Check(ComplexVector(), {0.3, -1.2});
}

TEST_CASE("Flux projection initial guess from several solutions",
          "[errorestimator][Serial][Parallel]")
{
  // With the last num_prev solutions kept, a flux in the span of the fluxes of the last
  // num_prev projections is recovered from its initial guess in a few iterations, also
  // after the oldest solutions are dropped, and to the same accuracy.
  const auto comm = MPI_COMM_WORLD;
  auto smesh = mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON);
  smesh.Transform(
      [](const mfem::Vector &x, mfem::Vector &y)
      {
        y = x;
        y(2) *= 0.1 + x(0);
      });
  Mesh mesh(std::make_unique<mfem::ParMesh>(comm, smesh));
  constexpr int order = 2;
  fem::DefaultIntegrationOrder::p_trial = order;
  mfem::ND_FECollection nd_fec(order, 3);
  mfem::RT_FECollection rt_fec(order - 1, 3);
  FiniteElementSpace nd_fespace(mesh, &nd_fec);
  FiniteElementSpaceHierarchy rt_fespaces(
      std::make_unique<FiniteElementSpace>(mesh, &rt_fec));
  const auto &rt_fespace = rt_fespaces.GetFinestFESpace();
  MaterialPropertyCoefficient coeff(mesh.MaxCeedAttribute());
  coeff.AddMaterialProperty(mesh.GetCeedAttributes(1), 2.0);
  BilinearForm m(rt_fespace);
  m.AddDomainIntegrator<VectorFEMassIntegrator>();
  ParOperator M(m.PartialAssemble(), rt_fespace);
  constexpr int max_it = 10000, print = 0;
  const int n = nd_fespace.GetTrueVSize(), nr = rt_fespace.GetTrueVSize();
  auto Random = [n](unsigned seed)
  {
    ComplexVector x(n);
    FillRandom(x.Real(), seed);
    FillRandom(x.Imag(), seed + 1);
    return x;
  };
  auto MNorm = [&](const ComplexVector &v)
  {
    Vector Mv(nr);
    M.Mult(v.Real(), Mv);
    double vMv = linalg::Dot(comm, Mv, v.Real());
    M.Mult(v.Imag(), Mv);
    return std::sqrt(vMv + linalg::Dot(comm, Mv, v.Imag()));
  };
  auto Solve =
      [](const FluxProjector<ComplexVector> &proj, const ComplexVector &x, ComplexVector &y)
  {
    const int its = proj.NumTotalMultIterations();
    proj.Mult(x, y);
    return proj.NumTotalMultIterations() - its;
  };
  const int rank = Mpi::Rank(comm);
  const ComplexVector x1 = Random(rank + 1), x2 = Random(rank + 11), x3 = Random(rank + 21);
  ComplexVector x23(x2), x3s(x3);
  x23 *= std::complex<double>(0.4, 0.9);
  x3s *= std::complex<double>(-1.3, 0.2);
  x23 += x3s;  // In the span of the fluxes of the last two projections, but not of x3 alone
  FluxProjector<ComplexVector> proj(coeff, rt_fespaces, nd_fespace, 1.0e-10, max_it, print,
                                    false, 2);
  FluxProjector<ComplexVector> proj1(coeff, rt_fespaces, nd_fespace, 1.0e-10, max_it, print,
                                     false, 1);
  ComplexVector y(nr), y1(nr), y_ref(nr);
  const int its1 = Solve(proj, x1, y);
  Solve(proj, x2, y);
  Solve(proj, x3, y);  // x1 is dropped
  const int its23 = Solve(proj, x23, y);
  for (const auto *x : {&x1, &x2, &x3})
  {
    Solve(proj1, *x, y1);
  }
  const int its23_1 = Solve(proj1, x23, y1);
  FluxProjector<ComplexVector> ref(coeff, rt_fespaces, nd_fespace, 1.0e-14, max_it, print,
                                   false);
  Solve(ref, x23, y_ref);
  INFO("iterations " << its1 << ", in the span of the last two " << its23 << " (with one "
                     << its23_1 << ")");
  REQUIRE(its1 >= 20);
  CHECK(4 * its23 <= its1);
  CHECK(its23 < its23_1);
  y -= y_ref;
  y1 -= y_ref;
  const double norm_ref = MNorm(y_ref);
  INFO("relative M-norm errors " << MNorm(y) / norm_ref << " (with one "
                                 << MNorm(y1) / norm_ref << ")");
  CHECK(MNorm(y) <= 1.0e-8 * norm_ref);
  CHECK(MNorm(y1) <= 1.0e-8 * norm_ref);
}

TEST_CASE("ErrorIndicator weighted samples", "[errorestimator][Serial]")
{
  // An indicator of weight w counts as w samples of the running root mean square, and the
  // weight 1 gives the unweighted mean.
  Vector a(3), b(3);
  a(0) = 1.0;
  a(1) = 2.0;
  a(2) = 0.5;
  b(0) = 3.0;
  b(1) = 0.0;
  b(2) = 1.5;
  ErrorIndicator weighted, repeated, unweighted;
  weighted.AddIndicator(a);
  weighted.AddIndicator(b, 3.0);
  repeated.AddIndicator(a);
  for (int k = 0; k < 3; k++)
  {
    repeated.AddIndicator(b);
  }
  unweighted.AddIndicator(a);
  unweighted.AddIndicator(b);
  const auto *w = weighted.Local().HostRead(), *r = repeated.Local().HostRead(),
             *u = unweighted.Local().HostRead();
  for (int i = 0; i < 3; i++)
  {
    CHECK_THAT(w[i], WithinRel(r[i], 1.0e-14));
    CHECK(u[i] == std::sqrt(0.5 * (a(i) * a(i) + b(i) * b(i))));
  }
}

}  // namespace palace
