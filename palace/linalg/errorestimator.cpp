// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "errorestimator.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>
#include <Eigen/Dense>
#include <nlohmann/json.hpp>
#include "fem/bilinearform.hpp"
#include "fem/integrator.hpp"
#include "fem/libceed/ceed.hpp"
#include "fem/libceed/coefficient.hpp"
#include "fem/libceed/integrator.hpp"
#include "linalg/amg.hpp"
#include "linalg/densematrix.hpp"
#include "linalg/entityjacobi.hpp"
#include "linalg/gmg.hpp"
#include "linalg/iterative.hpp"
#include "linalg/jacobi.hpp"
#include "linalg/rap.hpp"
#include "models/materialoperator.hpp"
#include "utils/communication.hpp"
#include "utils/diagnostic.hpp"
#include "utils/omp.hpp"
#include "utils/perfprobes.hpp"
#include "utils/perfstats.hpp"
#include "utils/timer.hpp"

PalacePragmaDiagnosticPush
PalacePragmaDiagnosticDisableUnused

#include "fem/qfunctions/22/hcurlhdiv_error_22_qf.h"
#include "fem/qfunctions/hcurlhdiv_error_qf.h"
#include "fem/qfunctions/l2h1_error_qf.h"

PalacePragmaDiagnosticPop

namespace palace
{

namespace
{

template <OperatorType OperType>
auto BuildLevelParOperator(std::unique_ptr<Operator> &&a,
                           const FiniteElementSpace &trial_fespace,
                           const FiniteElementSpace &test_fespace);

template <>
auto BuildLevelParOperator<Operator>(std::unique_ptr<Operator> &&a,
                                     const FiniteElementSpace &trial_fespace,
                                     const FiniteElementSpace &test_fespace)
{
  return std::make_unique<ParOperator>(std::move(a), trial_fespace, test_fespace, false);
}

template <>
auto BuildLevelParOperator<ComplexOperator>(std::unique_ptr<Operator> &&a,
                                            const FiniteElementSpace &trial_fespace,
                                            const FiniteElementSpace &test_fespace)
{
  return std::make_unique<ComplexParOperator>(std::move(a), nullptr, trial_fespace,
                                              test_fespace, false);
}

template <OperatorType OperType>
auto BuildLevelParOperator(std::unique_ptr<Operator> &&a, const FiniteElementSpace &fespace)
{
  return BuildLevelParOperator<OperType>(std::move(a), fespace, fespace);
}

template <OperatorType OperType>
auto ConfigureLinearSolver(const FiniteElementSpaceHierarchy &fespaces, double tol,
                           int max_it, int print, bool use_mg, const Operator *m_loc)
{
  // The system matrix for the projection is real and SPD. For high-order H(div) and H(curl)
  // spaces, the basis functions of each mesh entity are close to linearly dependent on
  // anisotropic elements, so without multigrid, the partially assembled mass matrix is
  // preconditioned with its entity blocks where supported.
  perf::ScopedRole role("Estimator");
  std::unique_ptr<Solver<OperType>> pc;
  const Vector *dinv = nullptr;
  const auto &fespace = fespaces.GetFinestFESpace();
  const auto *m_ceed = dynamic_cast<const ceed::Operator *>(m_loc);
  if (!use_mg && m_ceed && EntityBlockJacobiSolver<OperType>::Supported(fespace))
  {
    perf::SetInfo("LinearSolver/Estimator/Preconditioner", "EntityBlockJacobi");
    auto ebj = std::make_unique<EntityBlockJacobiSolver<OperType>>(*m_ceed, fespace);
    dinv = &ebj->GetInverseDiagonal();
    pc = std::move(ebj);
  }
  else if (!use_mg)
  {
    perf::SetInfo("LinearSolver/Estimator/Preconditioner", "Jacobi");
    // The CG iterates do not depend on a scaling of the preconditioner, so no damping (and
    // no eigenvalue estimate for it) is needed.
    pc = std::make_unique<JacobiSmoother<OperType>>(fespaces.GetFinestFESpace().GetComm(),
                                                    1.0);
  }
  else
  {
    auto amg = std::make_unique<BoomerAmgSolver>(1, 1, 1, 0);
    amg->SetStrengthThresh(0.8);  // More coarsening to save memory
    perf::SetInfo("LinearSolver/Estimator/Preconditioner",
                  (fespaces.GetNumLevels() > 1) ? "GMG-AMG" : "AMG");
    if (fespaces.GetNumLevels() > 1)
    {
      const int mg_smooth_order = 2;  // Smooth order independent of FE space order
      pc = std::make_unique<GeometricMultigridSolver<OperType>>(
          fespaces.GetFinestFESpace().GetComm(),
          std::make_unique<MfemWrapperSolver<OperType>>(std::move(amg)),
          fespaces.GetProlongationOperators(), nullptr, 1, 1, mg_smooth_order, 1.0, 0.0,
          true);
    }
    else
    {
      pc = std::make_unique<MfemWrapperSolver<OperType>>(std::move(amg));
    }
  }
  auto pcg =
      std::make_unique<CgSolver<OperType>>(fespaces.GetFinestFESpace().GetComm(), print);
  pcg->SetInitialGuess(false);
  // With the residual norm of the entity blocks, the recovered flux at a given tolerance is
  // up to two orders of magnitude less accurate than with Jacobi on very flat elements, so
  // the stopping test keeps the residual norm of Jacobi preconditioning.
  pcg->SetJacobiStoppingNorm(dinv);
  pcg->SetRelTol(tol);
  pcg->SetAbsTol(std::numeric_limits<double>::epsilon());
  pcg->SetMaxIter(max_it);
  return std::make_unique<BaseKspSolver<OperType>>(std::move(pcg), std::move(pc),
                                                   "Estimator");
}

// Construct a single-level view of the finest space of the hierarchy, which is broken
// (discontinuous) across the interior boundaries formed by the given boundary attributes.
// Returns nullptr when the mesh has no such interior boundaries. Without the coarser
// levels, the projection on a broken space uses single-level preconditioning also when
// multigrid is requested, rather than assembling the high-order mass matrix for AMG.
std::unique_ptr<FiniteElementSpaceHierarchy>
BuildBrokenRecoverySpace(FiniteElementSpaceHierarchy &fespaces,
                         const std::vector<int> &crack_attr_list)
{
  if (crack_attr_list.empty())
  {
    return nullptr;
  }
  auto &fespace = fespaces.GetFinestFESpace();
  auto &mesh = fespace.GetMesh();
  const auto &sides = mesh.GetCrackSides(crack_attr_list);
  int broken = sides.Any();
  Mpi::GlobalMax(1, &broken, fespace.GetComm());
  if (!broken)
  {
    return nullptr;
  }
  return std::make_unique<FiniteElementSpaceHierarchy>(
      std::make_unique<FiniteElementSpace>(fespace, sides));
}

}  // namespace

template <typename VecType>
FluxProjector<VecType>::FluxProjector(const MaterialPropertyCoefficient &coeff,
                                      const FiniteElementSpaceHierarchy &smooth_fespaces,
                                      const FiniteElementSpace &rhs_fespace, double tol,
                                      int max_it, int print, bool use_mg, int num_prev)
  : comm(smooth_fespaces.GetFinestFESpace().GetComm()), max_prev(std::max(num_prev, 0))
{
  BlockTimer bt(Timer::CONSTRUCT_ESTIMATOR);
  perf::ScopedMemoryProbe probe("Estimator/Construction");
  perf::ScopedRole role("Estimator");
  const auto &smooth_fespace = smooth_fespaces.GetFinestFESpace();
  // Detect scalar FE spaces (H1, L2) vs vector FE spaces (ND, RT) based on map type.
  const int dim = smooth_fespace.Dimension();
  const auto map_type = smooth_fespace.GetFEColl().GetMapType(dim);
  const bool scalar_flux =
      (map_type == mfem::FiniteElement::VALUE || map_type == mfem::FiniteElement::INTEGRAL);
  const Operator *m_loc = nullptr;
  {
    constexpr bool skip_zeros = false;
    BilinearForm m(smooth_fespace);
    if (scalar_flux)
    {
      m.AddDomainIntegrator<MassIntegrator>();
    }
    else
    {
      m.AddDomainIntegrator<VectorFEMassIntegrator>();
    }
    if (!use_mg)
    {
      auto m_op = m.Assemble(skip_zeros);
      m_loc = m_op.get();
      M = BuildLevelParOperator<OperType>(std::move(m_op), smooth_fespace);
    }
    else
    {
      auto m_vec = m.Assemble(smooth_fespaces, skip_zeros);
      auto M_mg =
          std::make_unique<BaseMultigridOperator<OperType>>(smooth_fespaces.GetNumLevels());
      for (std::size_t l = 0; l < smooth_fespaces.GetNumLevels(); l++)
      {
        const auto &fespace_l = smooth_fespaces.GetFESpaceAtLevel(l);
        M_mg->AddOperator(BuildLevelParOperator<OperType>(std::move(m_vec[l]), fespace_l));
      }
      M = std::move(M_mg);
    }
  }
  {
    // Flux operator is always partially assembled.
    BilinearForm flux(rhs_fespace, smooth_fespace);
    if (scalar_flux)
    {
      flux.AddDomainIntegrator<MassIntegrator>(coeff);
    }
    else
    {
      flux.AddDomainIntegrator<VectorFEMassIntegrator>(coeff);
    }
    Flux = BuildLevelParOperator<OperType>(flux.PartialAssemble(), rhs_fespace,
                                           smooth_fespace);
  }
  ksp = ConfigureLinearSolver<OperType>(smooth_fespaces, tol, max_it, print, use_mg, m_loc);
  ksp->SetOperators(*M, *M);
  rhs.SetSize(smooth_fespace.GetTrueVSize());
  rhs.UseDevice(true);
}

template <typename VecType>
void FluxProjector<VecType>::Mult(const VecType &x, VecType &y) const
{
  BlockTimer bt(Timer::SOLVE_ESTIMATOR);
  MFEM_ASSERT(x.Size() == Flux->Width() && y.Size() == rhs.Size(),
              "Invalid vector dimensions for FluxProjector::Mult!");
  // Start from the closest combination y₀ = Y c of the last solutions Y to the solution in
  // the M-norm, (Yᴴ M Y) c = Yᴴ M y = Yᴴ b, with the pseudo-inverse of the Gram matrix
  // (consecutive solutions can be nearly linearly dependent): the initial error is never
  // larger than with a zero initial guess, and CG keeps its stopping criterion relative to
  // the norm of b.
  Flux->Mult(x, rhs);
  const int k = std::min(num_solves, max_prev);
  bool guess = false;
  if (k > 0)
  {
    std::vector<double> h(2 * k);
    for (int i = 0; i < k; i++)
    {
      const std::complex<double> d = linalg::LocalDot(rhs, Y[i]);  // Y_iᴴ b
      h[2 * i] = d.real();
      h[2 * i + 1] = d.imag();
    }
    Mpi::GlobalSum(2 * k, h.data(), comm);
    Eigen::MatrixXcd Gk(k, k);
    Eigen::VectorXcd hk(k);
    for (int j = 0; j < k; j++)
    {
      for (int i = 0; i < k; i++)
      {
        Gk(i, j) = G[i + j * max_prev];
      }
      hk(j) = {h[2 * j], h[2 * j + 1]};
    }
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> eig(Gk);
    const auto &lambda = eig.eigenvalues();
    const double lambda_max = lambda.maxCoeff();
    if (eig.info() == Eigen::Success && lambda_max > 0.0 && std::isfinite(lambda_max))
    {
      Eigen::VectorXcd t = eig.eigenvectors().adjoint() * hk;
      for (int i = 0; i < k; i++)
      {
        t(i) = (lambda(i) > 1.0e-12 * lambda_max) ? t(i) / lambda(i) : 0.0;
      }
      const Eigen::VectorXcd c = eig.eigenvectors() * t;
      guess = c.allFinite();
      if (guess)
      {
        y = 0.0;
        for (int i = 0; i < k; i++)
        {
          if constexpr (std::is_same_v<VecType, ComplexVector>)
          {
            y.Add(c(i), Y[i]);
          }
          else
          {
            y.Add(c(i).real(), Y[i]);
          }
        }
      }
    }
  }
  ksp->SetInitialGuess(guess);
  ksp->Mult(rhs, y);
  if (max_prev == 0)
  {
    return;
  }

  // Store the solution in place of the oldest one when the buffer is full, and update the
  // Gram matrix with one product by M (rhs is free as workspace). A non-finite solution is
  // not stored.
  if (Y.empty())
  {
    Y.resize(max_prev);
    G.assign(std::size_t(max_prev) * max_prev, 0.0);
  }
  const int s = num_solves % max_prev, n = std::min(num_solves + 1, max_prev);
  M->Mult(y, rhs);
  std::vector<double> g(2 * n);
  for (int i = 0; i < n; i++)
  {
    const std::complex<double> d = linalg::LocalDot(rhs, (i == s) ? y : Y[i]);
    g[2 * i] = d.real();
    g[2 * i + 1] = d.imag();
  }
  Mpi::GlobalSum(2 * n, g.data(), comm);
  if (!std::all_of(g.begin(), g.end(), [](double v) { return std::isfinite(v); }))
  {
    return;
  }
  if (Y[s].Size() != y.Size())
  {
    Y[s].SetSize(y.Size());
    Y[s].UseDevice(true);
  }
  Y[s] = y;
  for (int i = 0; i < n; i++)
  {
    // G(i, s) = Y_iᴴ M y and G(s, i) its conjugate, with G(s, s) = yᴴ M y real.
    const std::complex<double> gis(g[2 * i], (i == s) ? 0.0 : g[2 * i + 1]);
    G[i + s * max_prev] = gis;
    G[s + i * max_prev] = std::conj(gis);
  }
  num_solves++;
}

namespace
{

template <typename VecType>
Vector ComputeErrorEstimates(const VecType &F, VecType &F_gf, VecType &G, VecType &G_gf,
                             const FiniteElementSpace &fespace,
                             const FiniteElementSpace &smooth_fespace,
                             const FluxProjector<VecType> &projector,
                             const ceed::Operator &integ_op)
{
  // Compute the projection of the discontinuous flux onto the smooth finite element space
  // (recovery) and populate the corresponding grid functions.
  BlockTimer bt(Timer::ESTIMATION);
  perf::ScopedMemoryProbe probe("Estimator/Estimation");
  projector.Mult(F, G);
  if constexpr (std::is_same_v<VecType, ComplexVector>)
  {
    fespace.GetProlongationMatrix()->Mult(F.Real(), F_gf.Real());
    fespace.GetProlongationMatrix()->Mult(F.Imag(), F_gf.Imag());
    smooth_fespace.GetProlongationMatrix()->Mult(G.Real(), G_gf.Real());
    smooth_fespace.GetProlongationMatrix()->Mult(G.Imag(), G_gf.Imag());
  }
  else
  {
    fespace.GetProlongationMatrix()->Mult(F, F_gf);
    smooth_fespace.GetProlongationMatrix()->Mult(G, G_gf);
  }

  // Use libCEED operators to perform the error estimate integration over each element.
  const auto &mesh = fespace.GetMesh();
  Vector estimates(mesh.GetNE());
  estimates.UseDevice(true);
  estimates = 0.0;
  if (mesh.GetNE() == 0)  // Possible for a submesh, with an empty libCEED operator
  {
    return estimates;
  }
  // The libCEED operators add to the estimates in the memory space of the libCEED backend
  // (the host for the CPU backends, also when MFEM runs on a device).
  estimates.ReadWrite(ceed::GetUsableMemType(ceed::internal::GetCeedObjects()[0]) ==
                      CEED_MEM_DEVICE);
  PalacePragmaOmp(parallel if (ceed::internal::NumCeeds() > 1))
  {
    Ceed ceed = ceed::internal::GetCeedObjects()[utils::GetThreadNum()];
    CeedInt nsub_ops;
    CeedOperator *sub_ops;
    PalaceCeedCall(
        ceed, CeedOperatorCompositeGetNumSub(integ_op[utils::GetThreadNum()], &nsub_ops));
    PalaceCeedCall(
        ceed, CeedOperatorCompositeGetSubList(integ_op[utils::GetThreadNum()], &sub_ops));

    // A thread without elements (more threads than elements) has an empty operator.
    if (nsub_ops > 0)
    {
      // We need to update the state of the underlying libCEED vectors to indicate that the
      // data has changed. Each thread has its own pair of vectors, referencing the same
      // underlying data, and every sub-operator of the thread's composite (one per element
      // geometry type) shares that pair, so re-pointing the vectors of the first
      // sub-operator updates all of them.
      CeedVector F_gf_vec, G_gf_vec;
      CeedOperatorField field;
      PalaceCeedCall(ceed, CeedOperatorGetFieldByName(sub_ops[0], "u_1", &field));
      PalaceCeedCall(ceed, CeedOperatorFieldGetVector(field, &F_gf_vec));
      PalaceCeedCall(ceed, CeedOperatorGetFieldByName(sub_ops[0], "u_2", &field));
      PalaceCeedCall(ceed, CeedOperatorFieldGetVector(field, &G_gf_vec));
      if constexpr (std::is_same_v<VecType, ComplexVector>)
      {
        ceed::InitCeedVector(F_gf.Real(), ceed, &F_gf_vec, false);
        ceed::InitCeedVector(G_gf.Real(), ceed, &G_gf_vec, false);
      }
      else
      {
        ceed::InitCeedVector(F_gf, ceed, &F_gf_vec, false);
        ceed::InitCeedVector(G_gf, ceed, &G_gf_vec, false);
      }

      // Each thread writes to non-overlapping entries of the estimates vector.
      CeedVector estimates_vec;
      ceed::InitCeedVector(estimates, ceed, &estimates_vec);

      // Do the integration (both input vectors are passive). For the complex case, add sum
      // of squares of real and imaginary parts to the estimates before square root.
      PalaceCeedCall(ceed,
                     CeedOperatorApplyAdd(integ_op[utils::GetThreadNum()], CEED_VECTOR_NONE,
                                          estimates_vec, CEED_REQUEST_IMMEDIATE));
      if constexpr (std::is_same_v<VecType, ComplexVector>)
      {
        ceed::InitCeedVector(F_gf.Imag(), ceed, &F_gf_vec, false);
        ceed::InitCeedVector(G_gf.Imag(), ceed, &G_gf_vec, false);
        PalaceCeedCall(ceed, CeedOperatorApplyAdd(integ_op[utils::GetThreadNum()],
                                                  CEED_VECTOR_NONE, estimates_vec,
                                                  CEED_REQUEST_IMMEDIATE));
      }

      // Cleanup (the field vectors are reference counted, the operator keeps its own
      // references).
      PalaceCeedCall(ceed, CeedVectorDestroy(&estimates_vec));
      PalaceCeedCall(ceed, CeedVectorDestroy(&F_gf_vec));
      PalaceCeedCall(ceed, CeedVectorDestroy(&G_gf_vec));
    }
  }

  return estimates;
}

}  // namespace

template <typename VecType>
GradFluxErrorEstimator<VecType>::GradFluxErrorEstimator(
    const MaterialOperator &mat_op, FiniteElementSpace &nd_fespace,
    FiniteElementSpaceHierarchy &rt_fespaces, double tol, int max_it, int print,
    bool use_mg, const std::vector<int> &crack_attr_list, int num_prev)
  : broken_rt_fespaces(BuildBrokenRecoverySpace(rt_fespaces, crack_attr_list)),
    nd_fespace(nd_fespace),
    rt_fespace(broken_rt_fespaces ? broken_rt_fespaces->GetFinestFESpace()
                                  : rt_fespaces.GetFinestFESpace()),
    projector(MaterialPropertyCoefficient(mat_op.GetAttributeToMaterial(),
                                          mat_op.GetPermittivityReal()),
              broken_rt_fespaces ? *broken_rt_fespaces : rt_fespaces, nd_fespace, tol,
              max_it, print, use_mg && !broken_rt_fespaces, num_prev),
    integ_op(nd_fespace.GetMesh().GetNE(), nd_fespace.GetVSize()),
    E_gf(nd_fespace.GetVSize()), D(rt_fespace.GetTrueVSize()), D_gf(rt_fespace.GetVSize())
{
  E_gf.UseDevice(true);
  D.UseDevice(true);
  D_gf.UseDevice(true);

  // Construct the libCEED operator used for integrating the element-wise error. The
  // discontinuous flux is ε E = ε ∇V.
  const auto &mesh = nd_fespace.GetMesh();
  PalacePragmaOmp(parallel if (ceed::internal::NumCeeds() > 1))
  {
    Ceed ceed = ceed::internal::GetCeedObjects()[utils::GetThreadNum()];

    // Create libCEED vector wrappers for use with libCEED operators. One pair of vectors
    // per Ceed context is shared by the sub-operators of every element geometry type, so
    // that ComputeErrorEstimates can re-point the passive inputs once through any
    // sub-operator (in particular between the real and imaginary parts of complex fields).
    CeedVector E_gf_vec, D_gf_vec;
    if constexpr (std::is_same_v<VecType, ComplexVector>)
    {
      ceed::InitCeedVector(E_gf.Real(), ceed, &E_gf_vec);
      ceed::InitCeedVector(D_gf.Real(), ceed, &D_gf_vec);
    }
    else
    {
      ceed::InitCeedVector(E_gf, ceed, &E_gf_vec);
      ceed::InitCeedVector(D_gf, ceed, &D_gf_vec);
    }
    for (const auto &[geom, data] : mesh.GetCeedGeomFactorData(ceed))
    {
      // Only integrate over domain elements (not on the boundary).
      if (mfem::Geometry::Dimension[geom] < mesh.Dimension())
      {
        continue;
      }

      // Construct mesh element restriction for elements of this element geometry type.
      CeedElemRestriction mesh_elem_restr;
      PalaceCeedCall(ceed, CeedElemRestrictionCreate(
                               ceed, static_cast<CeedInt>(data.indices.size()), 1, 1,
                               mesh.GetNE(), mesh.GetNE(), CEED_MEM_HOST, CEED_USE_POINTER,
                               data.indices.data(), &mesh_elem_restr));

      // Element restriction and basis objects for inputs.
      CeedElemRestriction nd_restr = nd_fespace.GetCeedElemRestriction(ceed, geom, data);
      CeedElemRestriction rt_restr = rt_fespace.GetCeedElemRestriction(ceed, geom, data);
      CeedBasis nd_basis = nd_fespace.GetCeedBasis(ceed, geom);
      CeedBasis rt_basis = rt_fespace.GetCeedBasis(ceed, geom);

      // Construct coefficient for discontinuous flux, then smooth flux.
      auto mat_sqrtepsilon = linalg::MatrixSqrt(mat_op.GetPermittivityReal());
      auto mat_invsqrtepsilon = linalg::MatrixPow(mat_op.GetPermittivityReal(), -0.5);
      MaterialPropertyCoefficient sqrtepsilon_func(mat_op.GetAttributeToMaterial(),
                                                   mat_sqrtepsilon);
      MaterialPropertyCoefficient invsqrtepsilon_func(mat_op.GetAttributeToMaterial(),
                                                      mat_invsqrtepsilon);
      auto ctx =
          ceed::PopulateCoefficientContext(mesh.SpaceDimension(), &sqrtepsilon_func,
                                           mesh.SpaceDimension(), &invsqrtepsilon_func);

      // Assemble the libCEED operator. Inputs: E (for discontinuous flux), then smooth
      // flux.
      ceed::CeedQFunctionInfo info;
      info.assemble_q_data = false;
      switch (10 * mesh.SpaceDimension() + mesh.Dimension())
      {
        case 22:
          info.apply_qf = f_apply_hcurlhdiv_error_22;
          info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_hcurlhdiv_error_22_loc);
          break;
        case 33:
          info.apply_qf = f_apply_hcurlhdiv_error_33;
          info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_hcurlhdiv_error_33_loc);
          break;
        default:
          MFEM_ABORT("Invalid value of (dim, space_dim) = ("
                     << mesh.Dimension() << ", " << mesh.SpaceDimension()
                     << ") for GradFluxErrorEstimator!");
      }
      info.trial_ops = info.test_ops = ceed::EvalMode::Interp;

      CeedOperator sub_op;
      ceed::AssembleCeedElementErrorIntegrator(
          info, (void *)ctx.data(), ctx.size() * sizeof(CeedIntScalar), ceed, E_gf_vec,
          D_gf_vec, nd_restr, rt_restr, nd_basis, rt_basis, mesh_elem_restr, data.geom_data,
          data.geom_data_restr, &sub_op);
      integ_op.AddSubOperator(sub_op);  // Sub-operator owned by ceed::Operator

      // Element restriction is owned by the operator.
      PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&mesh_elem_restr));
    }

    // Passive input vectors are owned (shared) by the sub-operators.
    PalaceCeedCall(ceed, CeedVectorDestroy(&E_gf_vec));
    PalaceCeedCall(ceed, CeedVectorDestroy(&D_gf_vec));
  }

  // Finalize the operator (call CeedOperatorCheckReady).
  integ_op.Finalize();
}

template <typename VecType>
void GradFluxErrorEstimator<VecType>::AddErrorIndicator(const VecType &E, double Et,
                                                        ErrorIndicator &indicator) const
{
  auto estimates =
      ComputeErrorEstimates(E, E_gf, D, D_gf, nd_fespace, rt_fespace, projector, integ_op);
  linalg::Sqrt(estimates, (Et > 0.0) ? 0.5 / Et : 1.0);  // Correct factor of 1/2 in energy
  indicator.AddIndicator(estimates);
}

template <typename VecType>
CurlFluxErrorEstimator<VecType>::CurlFluxErrorEstimator(
    const MaterialOperator &mat_op, FiniteElementSpace &rt_fespace,
    FiniteElementSpaceHierarchy &nd_fespaces, double tol, int max_it, int print,
    bool use_mg, const std::vector<int> &crack_attr_list, int num_prev)
  : broken_nd_fespaces(BuildBrokenRecoverySpace(nd_fespaces, crack_attr_list)),
    rt_fespace(rt_fespace),
    nd_fespace(broken_nd_fespaces ? broken_nd_fespaces->GetFinestFESpace()
                                  : nd_fespaces.GetFinestFESpace()),
    projector(MaterialPropertyCoefficient(mat_op.GetAttributeToMaterial(),
                                          mat_op.GetCurlCurlInvPermeability()),
              broken_nd_fespaces ? *broken_nd_fespaces : nd_fespaces, rt_fespace, tol,
              max_it, print, use_mg && !broken_nd_fespaces, num_prev),
    integ_op(nd_fespace.GetMesh().GetNE(), rt_fespace.GetVSize()),
    B_gf(rt_fespace.GetVSize()), H(nd_fespace.GetTrueVSize()), H_gf(nd_fespace.GetVSize())
{
  B_gf.UseDevice(true);
  H.UseDevice(true);
  H_gf.UseDevice(true);

  // Construct the libCEED operator used for integrating the element-wise error. The
  // discontinuous flux is μ⁻¹ B ≃ μ⁻¹ ∇ × E.
  const auto &mesh = rt_fespace.GetMesh();
  MFEM_VERIFY(mesh.Dimension() == 3 ||
                  rt_fespace.GetFEColl().GetMapType(mesh.Dimension()) ==
                      mfem::FiniteElement::INTEGRAL,
              "CurlFluxErrorEstimator in 2D requires an L2 space with INTEGRAL map type!");
  PalacePragmaOmp(parallel if (ceed::internal::NumCeeds() > 1))
  {
    Ceed ceed = ceed::internal::GetCeedObjects()[utils::GetThreadNum()];

    // Create libCEED vector wrappers for use with libCEED operators. One pair of vectors
    // per Ceed context is shared by the sub-operators of every element geometry type, so
    // that ComputeErrorEstimates can re-point the passive inputs once through any
    // sub-operator (in particular between the real and imaginary parts of complex fields).
    CeedVector B_gf_vec, H_gf_vec;
    if constexpr (std::is_same_v<VecType, ComplexVector>)
    {
      ceed::InitCeedVector(B_gf.Real(), ceed, &B_gf_vec);
      ceed::InitCeedVector(H_gf.Real(), ceed, &H_gf_vec);
    }
    else
    {
      ceed::InitCeedVector(B_gf, ceed, &B_gf_vec);
      ceed::InitCeedVector(H_gf, ceed, &H_gf_vec);
    }
    for (const auto &[geom, data] : mesh.GetCeedGeomFactorData(ceed))
    {
      // Only integrate over domain elements (not on the boundary).
      if (mfem::Geometry::Dimension[geom] < mesh.Dimension())
      {
        continue;
      }

      // Construct mesh element restriction for elements of this element geometry type.
      CeedElemRestriction mesh_elem_restr;
      PalaceCeedCall(ceed, CeedElemRestrictionCreate(
                               ceed, static_cast<CeedInt>(data.indices.size()), 1, 1,
                               mesh.GetNE(), mesh.GetNE(), CEED_MEM_HOST, CEED_USE_POINTER,
                               data.indices.data(), &mesh_elem_restr));

      // Element restriction and basis objects for inputs.
      CeedElemRestriction rt_restr = rt_fespace.GetCeedElemRestriction(ceed, geom, data);
      CeedElemRestriction nd_restr = nd_fespace.GetCeedElemRestriction(ceed, geom, data);
      CeedBasis rt_basis = rt_fespace.GetCeedBasis(ceed, geom);
      CeedBasis nd_basis = nd_fespace.GetCeedBasis(ceed, geom);

      // Construct coefficient for discontinuous flux, then smooth flux.
      // In 2D, the curl is scalar so we use scalar (1x1) √μ⁻¹ and √μ coefficients.
      const bool scalar_curl = (mesh.Dimension() == 2);
      const auto &muinv_tensor =
          scalar_curl ? mat_op.GetCurlCurlInvPermeability() : mat_op.GetInvPermeability();
      auto mat_invsqrtmu = linalg::MatrixSqrt(muinv_tensor);
      auto mat_sqrtmu = linalg::MatrixPow(muinv_tensor, -0.5);
      MaterialPropertyCoefficient invsqrtmu_func(mat_op.GetAttributeToMaterial(),
                                                 mat_invsqrtmu);
      MaterialPropertyCoefficient sqrtmu_func(mat_op.GetAttributeToMaterial(), mat_sqrtmu);
      const int coeff_dim = scalar_curl ? 1 : mesh.SpaceDimension();
      auto ctx = ceed::PopulateCoefficientContext(coeff_dim, &invsqrtmu_func, coeff_dim,
                                                  &sqrtmu_func);

      // Assemble the libCEED operator. Inputs: B (for discontinuous flux), then smooth
      // flux.
      ceed::CeedQFunctionInfo info;
      info.assemble_q_data = false;
      switch (10 * mesh.SpaceDimension() + mesh.Dimension())
      {
        case 22:
          // 2D scalar curl: L2 (B) × H1 (smooth H) error
          info.apply_qf = f_apply_l2h1_error;
          info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_l2h1_error_loc);
          break;
        case 33:
          info.apply_qf = f_apply_hdivhcurl_error_33;
          info.apply_qf_path = PalaceQFunctionRelativePath(f_apply_hdivhcurl_error_33_loc);
          break;
        default:
          MFEM_ABORT("Invalid value of (dim, space_dim) = ("
                     << mesh.Dimension() << ", " << mesh.SpaceDimension()
                     << ") for CurlFluxErrorEstimator!");
      }
      info.trial_ops = info.test_ops = ceed::EvalMode::Interp;
      if (scalar_curl)
      {
        info.trial_ops |= ceed::EvalMode::Weight;
      }

      CeedOperator sub_op;
      ceed::AssembleCeedElementErrorIntegrator(
          info, (void *)ctx.data(), ctx.size() * sizeof(CeedIntScalar), ceed, B_gf_vec,
          H_gf_vec, rt_restr, nd_restr, rt_basis, nd_basis, mesh_elem_restr, data.geom_data,
          data.geom_data_restr, &sub_op);
      integ_op.AddSubOperator(sub_op);  // Sub-operator owned by ceed::Operator

      // Element restriction is owned by the operator.
      PalaceCeedCall(ceed, CeedElemRestrictionDestroy(&mesh_elem_restr));
    }

    // Passive input vectors are owned (shared) by the sub-operators.
    PalaceCeedCall(ceed, CeedVectorDestroy(&B_gf_vec));
    PalaceCeedCall(ceed, CeedVectorDestroy(&H_gf_vec));
  }

  // Finalize the operator (call CeedOperatorCheckReady).
  integ_op.Finalize();
}

template <typename VecType>
void CurlFluxErrorEstimator<VecType>::AddErrorIndicator(const VecType &B, double Et,
                                                        ErrorIndicator &indicator) const
{
  auto estimates =
      ComputeErrorEstimates(B, B_gf, H, H_gf, rt_fespace, nd_fespace, projector, integ_op);
  linalg::Sqrt(estimates, (Et > 0.0) ? 0.5 / Et : 1.0);  // Correct factor of 1/2 in energy
  indicator.AddIndicator(estimates);
}

template <typename VecType>
TimeDependentFluxErrorEstimator<VecType>::TimeDependentFluxErrorEstimator(
    const MaterialOperator &mat_op, FiniteElementSpaceHierarchy &nd_fespaces,
    FiniteElementSpaceHierarchy &rt_fespaces, double tol, int max_it, int print,
    bool use_mg, const std::vector<int> &crack_attr_list, int num_prev)
  : grad_estimator(mat_op, nd_fespaces.GetFinestFESpace(), rt_fespaces, tol, max_it, print,
                   use_mg, crack_attr_list, num_prev),
    curl_estimator(mat_op, rt_fespaces.GetFinestFESpace(), nd_fespaces, tol, max_it, print,
                   use_mg, crack_attr_list, num_prev)
{
}

template <typename VecType>
void TimeDependentFluxErrorEstimator<VecType>::AddErrorIndicator(
    const VecType &E, const VecType &B, double Et, ErrorIndicator &indicator) const
{
  auto grad_estimates =
      ComputeErrorEstimates(E, grad_estimator.E_gf, grad_estimator.D, grad_estimator.D_gf,
                            grad_estimator.nd_fespace, grad_estimator.rt_fespace,
                            grad_estimator.projector, grad_estimator.integ_op);
  auto curl_estimates =
      ComputeErrorEstimates(B, curl_estimator.B_gf, curl_estimator.H, curl_estimator.H_gf,
                            curl_estimator.rt_fespace, curl_estimator.nd_fespace,
                            curl_estimator.projector, curl_estimator.integ_op);
  grad_estimates += curl_estimates;
  linalg::Sqrt(grad_estimates,
               (Et > 0.0) ? 0.5 / Et : 1.0);  // Correct factor of 1/2 in energy
  indicator.AddIndicator(grad_estimates);
}

template <typename VecType>
BoundaryModeFluxErrorEstimator<VecType>::BoundaryModeFluxErrorEstimator(
    const MaterialOperator &mat_op, FiniteElementSpaceHierarchy &nd_fespaces,
    FiniteElementSpaceHierarchy &rt_fespaces, FiniteElementSpace &curl_fespace,
    FiniteElementSpaceHierarchy &h1_fespaces, double tol, int max_it, int print,
    bool use_mg, const std::vector<int> &crack_attr_list, int num_prev)
  : grad_estimator(mat_op, nd_fespaces.GetFinestFESpace(), rt_fespaces, tol, max_it, print,
                   use_mg, crack_attr_list, num_prev),
    curl_estimator(mat_op, curl_fespace, h1_fespaces, tol, max_it, print, use_mg,
                   crack_attr_list, num_prev)
{
}

template <typename VecType>
void BoundaryModeFluxErrorEstimator<VecType>::AddErrorIndicator(
    const VecType &E, const VecType &B, double Et, ErrorIndicator &indicator) const
{
  auto grad_estimates =
      ComputeErrorEstimates(E, grad_estimator.E_gf, grad_estimator.D, grad_estimator.D_gf,
                            grad_estimator.nd_fespace, grad_estimator.rt_fespace,
                            grad_estimator.projector, grad_estimator.integ_op);
  auto curl_estimates =
      ComputeErrorEstimates(B, curl_estimator.B_gf, curl_estimator.H, curl_estimator.H_gf,
                            curl_estimator.rt_fespace, curl_estimator.nd_fespace,
                            curl_estimator.projector, curl_estimator.integ_op);
  grad_estimates += curl_estimates;
  linalg::Sqrt(grad_estimates, (Et > 0.0) ? 0.5 / Et : 1.0);
  indicator.AddIndicator(grad_estimates);
}

template class FluxProjector<Vector>;
template class FluxProjector<ComplexVector>;
template class GradFluxErrorEstimator<Vector>;
template class GradFluxErrorEstimator<ComplexVector>;
template class CurlFluxErrorEstimator<Vector>;
template class CurlFluxErrorEstimator<ComplexVector>;
template class TimeDependentFluxErrorEstimator<Vector>;
template class TimeDependentFluxErrorEstimator<ComplexVector>;
template class BoundaryModeFluxErrorEstimator<Vector>;
template class BoundaryModeFluxErrorEstimator<ComplexVector>;

}  // namespace palace
