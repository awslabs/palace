// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "divfree.hpp"

#include <algorithm>
#include <limits>
#include <mfem.hpp>
#include "fem/bilinearform.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "linalg/amg.hpp"
#include "linalg/gmg.hpp"
#include "linalg/iterative.hpp"
#include "linalg/rap.hpp"
#include "models/materialoperator.hpp"
#include "utils/perfstats.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

template <OperatorType OperType>
auto BuildLevelParOperator(std::unique_ptr<Operator> &&a,
                           const FiniteElementSpace &fespace);

template <>
auto BuildLevelParOperator<Operator>(std::unique_ptr<Operator> &&a,
                                     const FiniteElementSpace &fespace)
{
  return std::make_unique<ParOperator>(std::move(a), fespace);
}

template <>
auto BuildLevelParOperator<ComplexOperator>(std::unique_ptr<Operator> &&a,
                                            const FiniteElementSpace &fespace)
{
  return std::make_unique<ComplexParOperator>(std::move(a), nullptr, fespace);
}

// Gᵀ (Mr + i Mi) G on the potentials: its real part Ar, with identity rows and columns for
// the essential true dofs, and the imaginary part Mi of the mass matrix, applied as
// Gᵀ Mi G to the potentials without their essential true dofs.
class ComplexPotentialOperator : public ComplexOperator
{
private:
  const Operator &Ar, &Grad, &Mi;
  const mfem::Array<int> *dbc_tdof_list;
  mutable Vector x_free, u, Mu, z;

  // y += a Gᵀ Mi G x, on the dofs which are not essential.
  void AddImagMult(const Vector &x, Vector &y, double a) const
  {
    x_free = x;
    if (dbc_tdof_list)
    {
      linalg::SetSubVector(x_free, *dbc_tdof_list, 0.0);
    }
    Grad.Mult(x_free, u);
    Mi.Mult(u, Mu);
    Grad.MultTranspose(Mu, z);
    if (dbc_tdof_list)
    {
      linalg::SetSubVector(z, *dbc_tdof_list, 0.0);
    }
    y.Add(a, z);
  }

public:
  ComplexPotentialOperator(const Operator &Ar, const Operator &Grad, const Operator &Mi,
                           const mfem::Array<int> *dbc_tdof_list)
    : ComplexOperator(Ar.Height(), Ar.Width()), Ar(Ar), Grad(Grad), Mi(Mi),
      dbc_tdof_list(dbc_tdof_list), x_free(Ar.Width()), u(Grad.Height()), Mu(Grad.Height()),
      z(Ar.Height())
  {
    x_free.UseDevice(true);
    u.UseDevice(true);
    Mu.UseDevice(true);
    z.UseDevice(true);
  }

  void Mult(const ComplexVector &x, ComplexVector &y) const override
  {
    Ar.Mult(x.Real(), y.Real());
    Ar.Mult(x.Imag(), y.Imag());
    AddImagMult(x.Imag(), y.Real(), -1.0);
    AddImagMult(x.Real(), y.Imag(), 1.0);
  }
};

}  // namespace

template <typename VecType>
DivFreeSolver<VecType>::DivFreeSolver(
    const MaterialOperator &mat_op, const MaterialPropertyCoefficient &fb,
    FiniteElementSpace &nd_fespace, FiniteElementSpaceHierarchy &h1_fespaces,
    const std::vector<mfem::Array<int>> &h1_bdr_tdof_lists, const OperType &mass,
    double tol, int max_it, int print)
  : Mass(&mass)
{
  BlockTimer bt(Timer::DIV_FREE);
  perf::ScopedRole role("DivFree");
  perf_projections =
      perf::RegisterCounter(perf::LinearSolverPath("DivFree", "Projections"));

  // If no boundaries on the mesh have been marked, add a single degree of freedom
  // constraint so the system for the projection is not singular. This amounts to enforcing
  // a scalar potential of 0 at a point in space if it is otherwise completely
  // unconstrained.
  const auto *ptr_h1_bdr_tdof_lists = &h1_bdr_tdof_lists;
  {
    MFEM_VERIFY(
        !h1_bdr_tdof_lists.empty(),
        "Unexpected empty list of boundary true dofs for finite element space hierarchy!");
    HYPRE_BigInt coarse_bdr_tdofs = h1_bdr_tdof_lists[0].Size();
    MPI_Comm comm = h1_fespaces.GetFESpaceAtLevel(0).GetComm();
    Mpi::GlobalSum(1, &coarse_bdr_tdofs, comm);
    if (coarse_bdr_tdofs == 0)
    {
      int root = (h1_fespaces.GetFESpaceAtLevel(0).GetTrueVSize() == 0) ? Mpi::Size(comm)
                                                                        : Mpi::Rank(comm);
      Mpi::GlobalMin(1, &root, comm);
      MFEM_VERIFY(root < Mpi::Size(comm),
                  "No root process found for single true dof constraint!");
      if (root == Mpi::Rank(comm))
      {
        aux_tdof_lists.reserve(h1_fespaces.GetNumLevels());
        for (std::size_t l = 0; l < h1_fespaces.GetNumLevels(); l++)
        {
          auto &tdof_list = aux_tdof_lists.emplace_back(1);
          tdof_list[0] = 0;
        }
        ptr_h1_bdr_tdof_lists = &aux_tdof_lists;
      }
    }
  }

  // Create the operator on the potentials for the real part of the mass matrix, also for
  // the multigrid preconditioner: the permittivity, and the boundary capacitances, whose
  // terms on the gradients are those of the surface gradients. The divergence is that of
  // the mass matrix of the problem.
  MaterialPropertyCoefficient epsilon_func(mat_op.GetAttributeToMaterial(),
                                           mat_op.GetPermittivityReal());
  {
    constexpr bool skip_zeros = false;
    BilinearForm m(h1_fespaces.GetFinestFESpace());
    m.AddDomainIntegrator<DiffusionIntegrator>(epsilon_func);
    if (!fb.empty())
    {
      m.AddBoundaryIntegrator<DiffusionIntegrator>(fb);
    }
    // m.AssembleQuadratureData();
    auto m_vec = m.Assemble(h1_fespaces, skip_zeros);
    auto M_mg =
        std::make_unique<BaseMultigridOperator<OperType>>(h1_fespaces.GetNumLevels());
    for (std::size_t l = 0; l < h1_fespaces.GetNumLevels(); l++)
    {
      const auto &h1_fespace_l = h1_fespaces.GetFESpaceAtLevel(l);
      auto M_l = BuildLevelParOperator<OperType>(std::move(m_vec[l]), h1_fespace_l);
      M_l->SetEssentialTrueDofs((*ptr_h1_bdr_tdof_lists)[l],
                                Operator::DiagonalPolicy::DIAG_ONE);
      if (l == h1_fespaces.GetNumLevels() - 1)
      {
        bdr_tdof_list_M = M_l->GetEssentialTrueDofs();
      }
      M_mg->AddOperator(std::move(M_l));
    }
    M = std::move(M_mg);
  }
  Grad = &nd_fespace.GetDiscreteInterpolator(h1_fespaces.GetFinestFESpace());

  // With a loss tangent, the eigenvectors of an eigenvalue problem satisfy Gᵀ M x = 0 with
  // the complex permittivity of its mass matrix: the other terms of the problem vanish on
  // the gradients of the potentials, which are zero on the boundaries where these terms
  // are (see SpaceOperator::GetAuxBdrTDofLists). The projection is not used with the
  // terms of a conductivity, a London depth, a PML, a Floquet wave vector or a
  // frequency-dependent permittivity. The projection with respect to the real part would
  // remove an irrotational part of the eigenvectors where the loss tangent varies. The
  // imaginary part Gᵀ Mi G is applied with the mass matrix, rather than assembled.
  if constexpr (std::is_same_v<VecType, ComplexVector>)
  {
    if (Mass->Imag())
    {
      const auto &M_mg = static_cast<const BaseMultigridOperator<OperType> &>(*M);
      A = std::make_unique<ComplexPotentialOperator>(*M_mg.GetFinestOperator().Real(),
                                                     *Grad, *Mass->Imag(), bdr_tdof_list_M);
    }
  }

  // The system matrix for the projection is real and SPD, or complex symmetric with a
  // positive definite real part, which preconditions it. As the coarse solver of
  // multigrid, the AMG solve is a small problem whose V-cycle is latency bound in parallel:
  // a second level of aggressive coarsening shortens the hierarchy.
  auto amg = std::make_unique<MfemWrapperSolver<OperType>>(
      std::make_unique<BoomerAmgSolver>(1, 1, (h1_fespaces.GetNumLevels() > 1) ? 2 : 1, 0));
  amg->SetDropSmallEntries(false);
  std::unique_ptr<Solver<OperType>> pc;
  if (h1_fespaces.GetNumLevels() > 1)
  {
    const int mg_smooth_order =
        std::max(h1_fespaces.GetFinestFESpace().GetMaxElementOrder(), 2);
    pc = std::make_unique<GeometricMultigridSolver<OperType>>(
        h1_fespaces.GetFinestFESpace().GetComm(), std::move(amg),
        h1_fespaces.GetProlongationOperators(), nullptr, 1, 1, mg_smooth_order, 1.0, 0.0,
        true);
  }
  else
  {
    pc = std::move(amg);
  }

  std::unique_ptr<IterativeSolver<OperType>> solver;
  MPI_Comm comm = h1_fespaces.GetFinestFESpace().GetComm();
  if (A)
  {
    // The Krylov basis stays allocated with the solver: a restart bounds it.
    auto gmres = std::make_unique<GmresSolver<OperType>>(comm, print);
    gmres->SetOrthogonalization(Orthogonalization::DEFAULT);
    gmres->SetRestartDim(50);
    solver = std::move(gmres);
  }
  else
  {
    solver = std::make_unique<CgSolver<OperType>>(comm, print);
  }
  solver->SetInitialGuess(false);
  solver->SetRelTol(tol);
  solver->SetAbsTol(std::numeric_limits<double>::epsilon());
  solver->SetMaxIter(max_it);

  ksp = std::make_unique<BaseKspSolver<OperType>>(std::move(solver), std::move(pc),
                                                  "DivFree");
  ksp->SetOperators(A ? *A : *M, *M);

  psi.SetSize(h1_fespaces.GetFinestFESpace().GetTrueVSize());
  rhs.SetSize(h1_fespaces.GetFinestFESpace().GetTrueVSize());
  My.SetSize(Mass->Height());
  psi.UseDevice(true);
  rhs.UseDevice(true);
  My.UseDevice(true);
}

template <typename VecType>
void DivFreeSolver<VecType>::Mult(VecType &y) const
{
  BlockTimer bt(Timer::DIV_FREE);
  perf::Add(perf_projections, 1);

  // Compute the divergence Gᵀ M y.
  Mass->Mult(y, My);
  if constexpr (std::is_same_v<VecType, ComplexVector>)
  {
    Grad->MultTranspose(My.Real(), rhs.Real());
    Grad->MultTranspose(My.Imag(), rhs.Imag());
  }
  else
  {
    Grad->MultTranspose(My, rhs);
  }

  // Apply essential BC and solve the linear system.
  if (bdr_tdof_list_M)
  {
    linalg::SetSubVector(rhs, *bdr_tdof_list_M, 0.0);
  }
  ksp->Mult(rhs, psi);

  // Compute the irrotational portion of y and subtract.
  if constexpr (std::is_same_v<VecType, ComplexVector>)
  {
    Grad->AddMult(psi.Real(), y.Real(), -1.0);
    Grad->AddMult(psi.Imag(), y.Imag(), -1.0);
  }
  else
  {
    Grad->AddMult(psi, y, -1.0);
  }
}

template <typename VecType>
void DivFreeSolver<VecType>::Mult(VecType &y, double tol) const
{
  const double tol0 = ksp->GetRelTol();
  ksp->SetRelTol(tol);
  Mult(y);
  ksp->SetRelTol(tol0);
}

template <typename VecType>
double DivFreeSolver<VecType>::GetTol() const
{
  return ksp->GetRelTol();
}

template class DivFreeSolver<Vector>;
template class DivFreeSolver<ComplexVector>;

}  // namespace palace
