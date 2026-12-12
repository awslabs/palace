// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "ksp.hpp"

#include <algorithm>
#include <cmath>
#include <vector>
#include <mfem.hpp>
#include "fem/fespace.hpp"
#include "linalg/amg.hpp"
#include "linalg/ams.hpp"
#include "linalg/complexcoarse.hpp"
#include "linalg/cudss.hpp"
#include "linalg/gmg.hpp"
#include "linalg/jacobi.hpp"
#include "linalg/mumps.hpp"
#include "linalg/mumpscomplex.hpp"
#include "linalg/strumpack.hpp"
#include "linalg/strumpackcomplex.hpp"
#include "linalg/superlu.hpp"
#include "linalg/superlucomplex.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

template <OperatorType OperType>
std::unique_ptr<IterativeSolver<OperType>>
ConfigureKrylovSolver(const config::LinearSolverData &linear, int verbose, MPI_Comm comm)
{
  // Create the solver.
  std::unique_ptr<IterativeSolver<OperType>> ksp;
  const auto type = linear.krylov_solver;
  const int print = verbose;
  switch (type)
  {
    case KrylovSolver::CG:
      ksp = std::make_unique<CgSolver<OperType>>(comm, print);
      break;
    case KrylovSolver::GMRES:
      {
        auto gmres = std::make_unique<GmresSolver<OperType>>(comm, print);
        gmres->SetRestartDim(linear.max_size);
        ksp = std::move(gmres);
      }
      break;
    case KrylovSolver::FGMRES:
      {
        auto fgmres = std::make_unique<FgmresSolver<OperType>>(comm, print);
        fgmres->SetRestartDim(linear.max_size);
        ksp = std::move(fgmres);
      }
      break;
    case KrylovSolver::MINRES:
    case KrylovSolver::BICGSTAB:
    case KrylovSolver::DEFAULT:
      MFEM_ABORT("Unexpected solver type for Krylov solver configuration!");
      break;
  }
  ksp->SetInitialGuess(linear.initial_guess);
  ksp->SetRelTol(linear.tol);
  ksp->SetAbsTol(linear.abs_tol);
  ksp->SetMaxIter(linear.max_it);

  // Configure preconditioning side (only for GMRES).
  if (linear.pc_side != PreconditionerSide::DEFAULT && type != KrylovSolver::GMRES)
  {
    Mpi::Warning(comm,
                 "Preconditioner side will be ignored for non-GMRES iterative solvers!\n");
  }
  else
  {
    if (type == KrylovSolver::GMRES || type == KrylovSolver::FGMRES)
    {
      auto *gmres = static_cast<GmresSolver<OperType> *>(ksp.get());
      switch (linear.pc_side)
      {
        case PreconditionerSide::LEFT:
          gmres->SetPreconditionerSide(PreconditionerSide::LEFT);
          break;
        case PreconditionerSide::RIGHT:
          gmres->SetPreconditionerSide(PreconditionerSide::RIGHT);
          break;
        case PreconditionerSide::DEFAULT:
          // Do nothing. Set in ctors.
          break;
      }
    }
  }

  // Configure orthogonalization method for GMRES/FMGRES.
  if (type == KrylovSolver::GMRES || type == KrylovSolver::FGMRES)
  {
    // Because FGMRES inherits from GMRES, this is OK.
    auto *gmres = static_cast<GmresSolver<OperType> *>(ksp.get());
    gmres->SetOrthogonalization(linear.gs_orthog);
  }

  // Configure timing for the primary linear solver.
  ksp->EnableTimer();

  return ksp;
}

template <typename OperType, typename T, typename... U>
auto MakeWrapperSolver(const config::LinearSolverData &linear, U &&...args)
{
  // Sparse direct solver types copy the input matrix, so there is no need to save the
  // parallel assembled operator.
  constexpr bool save_assembled = !(false ||
#if defined(MFEM_USE_SUPERLU)
                                    std::is_same_v<T, SuperLUSolver> ||
#endif
#if defined(MFEM_USE_STRUMPACK)
                                    std::is_same_v<T, StrumpackSolver> ||
                                    std::is_same_v<T, StrumpackMixedPrecisionSolver> ||
#endif
#if defined(MFEM_USE_MUMPS)
                                    std::is_same_v<T, MumpsSolver> ||
#endif
#if defined(MFEM_USE_CUDSS)
                                    std::is_same_v<T, CuDSSSolver> ||
#endif
                                    false);
  return std::make_unique<MfemWrapperSolver<OperType>>(
      std::make_unique<T>(std::forward<U>(args)...), save_assembled,
      linear.complex_coarse_solve, linear.drop_small_entries, linear.reorder_reuse);
}

// Whether the sparse direct solvers which support it factor the complex-valued matrix of a
// complex-valued coarse solve in complex arithmetic, instead of the equivalent real-valued
// system of twice the size (see MfemWrapperSolver). With PCMatReal, the matrix is
// real-valued. A matrix whose imaginary part is zero is then factored in real arithmetic
// (see ComplexCoarseSolver).
[[maybe_unused]] bool UseComplexArithmetic(const config::LinearSolverData &linear)
{
  return linear.complex_coarse_solve && !linear.pc_mat_real;
}

// Sparse direct solver for the PML subdomain correction of the geometric multigrid
// preconditioner: the solver specified by the "Type" option if it is a sparse direct
// solver, otherwise the default sparse direct solver. The PML subdomain matrix is always
// complex-valued, and is symmetric (but indefinite) unless the system matrix is not.
// SuperLU_DIST, STRUMPACK, and MUMPS factor it in complex arithmetic (cuDSS as the
// equivalent real-valued system of twice the size). The factorization is exact (never
// compressed, in mixed precision, or with small entries dropped), and the accuracy of
// SuperLU_DIST factorizations is checked (its static pivoting can be unstable for this
// indefinite matrix, in which case tiny pivot replacement and iterative refinement are
// used): approximate solves can lead the (left-preconditioned) Krylov solver to converge to
// an inaccurate solution.
std::unique_ptr<Solver<ComplexOperator>>
ConfigurePMLSubdomainSolver(const config::LinearSolverData &linear,
                            MatrixSymmetry pc_mat_sym, int verbose, MPI_Comm comm)
{
  auto type =
      (linear.type == LinearSolver::STRUMPACK_MP) ? LinearSolver::STRUMPACK : linear.type;
  if (type != LinearSolver::SUPERLU && type != LinearSolver::STRUMPACK &&
      type != LinearSolver::MUMPS && type != LinearSolver::CUDSS)
  {
    // Same preference as for frequency domain problems (IoData::CheckConfiguration).
#if defined(MFEM_USE_STRUMPACK)
    type = LinearSolver::STRUMPACK;
#elif defined(MFEM_USE_SUPERLU)
    type = LinearSolver::SUPERLU;
#elif defined(MFEM_USE_MUMPS)
    type = LinearSolver::MUMPS;
#else
    MFEM_ABORT("PML subdomain correction requires building with STRUMPACK, SuperLU_DIST, "
               "or MUMPS!");
#endif
  }
  [[maybe_unused]] const auto sym =
      (pc_mat_sym == MatrixSymmetry::UNSYMMETRIC) ? pc_mat_sym : MatrixSymmetry::SYMMETRIC;
  [[maybe_unused]] constexpr bool drop_small_entries = false;
  [[maybe_unused]] const int print = verbose - 1;
  std::unique_ptr<Solver<ComplexOperator>> pc;
  switch (type)
  {
    case LinearSolver::SUPERLU:
#if defined(MFEM_USE_SUPERLU)
      // On a 2D process grid, for the accuracy check of the factorization.
      pc = std::make_unique<SuperLUComplexSolver>(comm, linear.sym_factorization, false,
                                                  drop_small_entries, linear.reorder_reuse,
                                                  print, true);
#endif
      break;
    case LinearSolver::STRUMPACK:
#if defined(MFEM_USE_STRUMPACK)
      // Also maps the elimination tree by factor size, which does not change the accuracy.
      pc = std::make_unique<StrumpackComplexSolver>(
          comm, linear.sym_factorization, SparseCompression::NONE, linear.strumpack_lr_tol,
          drop_small_entries, linear.reorder_reuse, print);
#endif
      break;
    case LinearSolver::MUMPS:
#if defined(MFEM_USE_MUMPS)
      pc = std::make_unique<MumpsComplexSolver>(comm, sym, linear.sym_factorization, 0.0,
                                                drop_small_entries, linear.reorder_reuse,
                                                print);
#endif
      break;
    case LinearSolver::CUDSS:
#if defined(MFEM_USE_CUDSS)
      {
        auto linear_pml = linear;
        linear_pml.complex_coarse_solve = true;
        linear_pml.drop_small_entries = drop_small_entries;
        pc = MakeWrapperSolver<ComplexOperator, CuDSSSolver>(
            linear_pml, comm, sym, linear.sym_factorization, linear.reorder_reuse, print);
      }
#endif
      break;
    default:
      break;
  }
  MFEM_VERIFY(pc, "Unable to construct the sparse direct solver for the PML subdomain "
                  "correction!");
  return pc;
}

// The default compression type of STRUMPACK is BLR for the factorization of the whole
// preconditioner matrix, and none for a coarse solve: in the multigrid solves where it was
// measured, the compression saved no time and added iterations.
bool UseDefaultStrumpackBLR(const config::LinearSolverData &linear,
                            const FiniteElementSpaceHierarchy &fespaces)
{
  return linear.type == LinearSolver::STRUMPACK &&
         linear.strumpack_compression_type == SparseCompression::DEFAULT &&
         fespaces.GetNumLevels() == 1;
}

template <OperatorType OperType>
std::unique_ptr<Solver<OperType>>
ConfigurePreconditionerSolver(const config::LinearSolverData &linear,
                              MatrixSymmetry pc_mat_sym, int verbose, MPI_Comm comm,
                              FiniteElementSpaceHierarchy &fespaces,
                              FiniteElementSpaceHierarchy *aux_fespaces)
{
  // Create the real-valued solver first.
  std::unique_ptr<Solver<OperType>> pc;
  const auto type = linear.type;
  const int print = verbose - 1;
  const bool coarse_solver = fespaces.GetNumLevels() > 1;
  [[maybe_unused]] const auto strumpack_compression =
      UseDefaultStrumpackBLR(linear, fespaces) ? SparseCompression::BLR
                                               : linear.strumpack_compression_type;
  switch (type)
  {
    case LinearSolver::AMS:
      {
        // Can either be the coarse solve for geometric multigrid or the solver at the
        // finest space (in which case fespaces.GetNumLevels() == 1).
        MFEM_VERIFY(aux_fespaces, "AMS solver relies on both primary space "
                                  "and auxiliary spaces for construction!");
        int smooth_it = linear.mg_smooth_it;
        if (coarse_solver && linear.ams_singular_op)
        {
          // The coarse solve of a singular operator takes more smoothing sweeps, chosen
          // from the sizes of the multigrid levels.
          std::vector<HYPRE_BigInt> level_sizes(fespaces.GetNumLevels());
          for (std::size_t l = 0; l < level_sizes.size(); l++)
          {
            level_sizes[l] = fespaces.GetFESpaceAtLevel(l).GlobalTrueVSize();
          }
          smooth_it = GetAmsSingularCoarseSmoothIts(level_sizes, linear.mg_smooth_it);
        }
        pc = MakeWrapperSolver<OperType, HypreAmsSolver>(
            linear, fespaces.GetFESpaceAtLevel(0), aux_fespaces->GetFESpaceAtLevel(0),
            coarse_solver ? linear.ams_max_it : linear.mg_cycle_it, smooth_it,
            linear.ams_vector_interp, linear.ams_singular_op, linear.amg_agg_coarsen,
            linear.ams_agglomeration_target, print);
      }
      break;
    case LinearSolver::BOOMER_AMG:
      pc = MakeWrapperSolver<OperType, BoomerAmgSolver>(
          linear, coarse_solver ? 1 : linear.mg_cycle_it, linear.mg_smooth_it,
          linear.amg_agg_coarsen, print);
      break;
    case LinearSolver::SUPERLU:
#if defined(MFEM_USE_SUPERLU)
      if constexpr (std::is_same_v<OperType, ComplexOperator>)
      {
        if (UseComplexArithmetic(linear))
        {
          pc = std::make_unique<ComplexCoarseSolver>(
              comm,
              [linear, comm, print]()
              {
                return MakeWrapperSolver<OperType, SuperLUSolver>(
                    linear, comm, linear.sym_factorization, linear.superlu_3d,
                    linear.reorder_reuse, print);
              },
              [linear, comm, print]()
              {
                return std::make_unique<SuperLUComplexSolver>(
                    comm, linear.sym_factorization, linear.superlu_3d,
                    linear.drop_small_entries, linear.reorder_reuse, print);
              },
              verbose > 0);
          break;
        }
      }
      pc = MakeWrapperSolver<OperType, SuperLUSolver>(
          linear, comm, linear.sym_factorization, linear.superlu_3d, linear.reorder_reuse,
          print);
#endif
      break;
    case LinearSolver::STRUMPACK:
#if defined(MFEM_USE_STRUMPACK)
      if constexpr (std::is_same_v<OperType, ComplexOperator>)
      {
        if (UseComplexArithmetic(linear))
        {
          pc = std::make_unique<ComplexCoarseSolver>(
              comm,
              [linear, comm, strumpack_compression, print]()
              {
                return MakeWrapperSolver<OperType, StrumpackSolver>(
                    linear, comm, linear.sym_factorization, strumpack_compression,
                    linear.strumpack_lr_tol, linear.reorder_reuse, print, true,
                    linear.strumpack_selective_inversion);
              },
              [linear, comm, strumpack_compression, print]()
              {
                return std::make_unique<StrumpackComplexSolver>(
                    comm, linear.sym_factorization, strumpack_compression,
                    linear.strumpack_lr_tol, linear.drop_small_entries,
                    linear.reorder_reuse, print, linear.strumpack_selective_inversion);
              },
              verbose > 0);
          break;
        }
      }
      pc = MakeWrapperSolver<OperType, StrumpackSolver>(
          linear, comm, linear.sym_factorization, strumpack_compression,
          linear.strumpack_lr_tol, linear.reorder_reuse, print, true,
          linear.strumpack_selective_inversion);
#endif
      break;
    case LinearSolver::STRUMPACK_MP:
#if defined(MFEM_USE_STRUMPACK)
      pc = MakeWrapperSolver<OperType, StrumpackMixedPrecisionSolver>(
          linear, comm, linear.sym_factorization, linear.strumpack_compression_type,
          linear.strumpack_lr_tol, linear.reorder_reuse, print);
#endif
      break;
    case LinearSolver::MUMPS:
#if defined(MFEM_USE_MUMPS)
      if constexpr (std::is_same_v<OperType, ComplexOperator>)
      {
        // As for MumpsSolver below, the BLR compression type enables the block low-rank
        // factorization of MUMPS, with the tolerance of the compression options.
        if (UseComplexArithmetic(linear))
        {
          const double blr_tol =
              (linear.strumpack_compression_type == SparseCompression::BLR)
                  ? linear.strumpack_lr_tol
                  : 0.0;
          pc = std::make_unique<ComplexCoarseSolver>(
              comm,
              [linear, comm, pc_mat_sym, blr_tol, print]()
              {
                return MakeWrapperSolver<OperType, MumpsSolver>(
                    linear, comm, pc_mat_sym, linear.sym_factorization, blr_tol,
                    linear.reorder_reuse, print);
              },
              [linear, comm, pc_mat_sym, blr_tol, print]()
              {
                return std::make_unique<MumpsComplexSolver>(
                    comm, pc_mat_sym, linear.sym_factorization, blr_tol,
                    linear.drop_small_entries, linear.reorder_reuse, print);
              },
              verbose > 0);
          break;
        }
      }
      pc = MakeWrapperSolver<OperType, MumpsSolver>(
          linear, comm, pc_mat_sym, linear.sym_factorization,
          (linear.strumpack_compression_type == SparseCompression::BLR)
              ? linear.strumpack_lr_tol
              : 0.0,
          linear.reorder_reuse, print);
#endif
      break;
    case LinearSolver::JACOBI:
      pc = std::make_unique<JacobiSmoother<OperType>>(comm);
      break;
    case LinearSolver::CUDSS:
#if defined(MFEM_USE_CUDSS)
      pc = MakeWrapperSolver<OperType, CuDSSSolver>(
          linear, comm, pc_mat_sym, linear.sym_factorization, linear.reorder_reuse, print);
#endif
      break;
    case LinearSolver::DEFAULT:
      MFEM_ABORT("Unexpected solver type for preconditioner configuration!");
      break;
  }

  // With ComplexCoarseSolve, say how the complex-valued matrix is factored: the real-valued
  // system of twice the size takes more memory and time. ComplexCoarseSolver says it when
  // it is given the matrix.
  if constexpr (std::is_same_v<OperType, ComplexOperator>)
  {
    if (linear.complex_coarse_solve && !linear.pc_mat_real && verbose > 0 &&
        !dynamic_cast<ComplexCoarseSolver *>(pc.get()))
    {
      Mpi::Print(comm, " Coarse solve with the complex-valued matrix {}\n",
                 dynamic_cast<MfemWrapperSolver<OperType> *>(pc.get())
                     ? "as a real-valued system of twice the size"
                     : "in complex arithmetic");
    }
  }

  // Construct the actual solver, which has the right value type.
  if (fespaces.GetNumLevels() > 1)
  {
    // This will construct the multigrid hierarchy using pc as the coarse solver
    // (ownership of pc is transferred to the GeometricMultigridSolver). When a special
    // auxiliary space smoother for pre-/post-smoothing is not desired, the auxiliary
    // space is a nullptr here.
    const auto one_sided_orders = GetOneSidedSmoothOrders(fespaces, linear.mg_smooth_order);
    auto gmg = [&]()
    {
      if (linear.mg_smooth_aux)
      {
        MFEM_VERIFY(aux_fespaces, "Multigrid with auxiliary space smoothers requires both "
                                  "primary space and auxiliary spaces for construction!");
        const auto G = fespaces.GetDiscreteInterpolators(*aux_fespaces);
        return std::make_unique<GeometricMultigridSolver<OperType>>(
            comm, std::move(pc), fespaces.GetProlongationOperators(), &G,
            linear.mg_cycle_it, linear.mg_smooth_it, linear.mg_smooth_order,
            linear.mg_smooth_sf_max, linear.mg_smooth_sf_min, linear.mg_smooth_cheby_4th,
            linear.mg_cycle == MultigridCycle::ONE_SIDED, one_sided_orders);
      }
      else
      {
        return std::make_unique<GeometricMultigridSolver<OperType>>(
            comm, std::move(pc), fespaces.GetProlongationOperators(), nullptr,
            linear.mg_cycle_it, linear.mg_smooth_it, linear.mg_smooth_order,
            linear.mg_smooth_sf_max, linear.mg_smooth_sf_min, linear.mg_smooth_cheby_4th,
            linear.mg_cycle == MultigridCycle::ONE_SIDED, one_sided_orders);
      }
    }();
    gmg->EnableTimer();  // Enable timing for primary geometric multigrid solver
    if constexpr (std::is_same_v<OperType, ComplexOperator>)
    {
      if (linear.pml_subdomain_solver == PMLSubdomainSolver::DIRECT)
      {
        gmg->SetSubdomainSolver(
            ConfigurePMLSubdomainSolver(linear, pc_mat_sym, verbose, comm));
      }
    }
    return gmg;
  }
  else
  {
    return pc;
  }
}

}  // namespace

bool UseRealCoarseApproximation(const config::LinearSolverData &linear)
{
  // ConfigurePreconditionerSolver builds Jacobi, which applies the complex-valued diagonal,
  // a ComplexCoarseSolver, or an MfemWrapperSolver, which is given the complex-valued
  // matrix with ComplexCoarseSolve and Br + Bi otherwise (see MakeWrapperSolver).
  return !linear.complex_coarse_solve && linear.type != LinearSolver::JACOBI;
}

MatrixSymmetry GetPreconditionerMatrixSymmetry(const IoData &iodata)
{
  // The Floquet terms are not symmetric, also for a shifted preconditioner matrix.
  const auto &linear = iodata.solver.linear;
  if (iodata.boundaries.periodic.wave_vector != std::array<double, 3>{0.0, 0.0, 0.0})
  {
    return MatrixSymmetry::UNSYMMETRIC;
  }
  if (linear.pc_mat_shifted || iodata.problem.type == ProblemType::TRANSIENT ||
      iodata.problem.type == ProblemType::ELECTROSTATIC ||
      iodata.problem.type == ProblemType::MAGNETOSTATIC)
  {
    return MatrixSymmetry::SPD;
  }
  return MatrixSymmetry::SYMMETRIC;
}

template <OperatorType OperType>
BaseKspSolver<OperType>::BaseKspSolver(const config::LinearSolverData &linear,
                                       MatrixSymmetry pc_mat_sym, int verbose,
                                       FiniteElementSpaceHierarchy &fespaces,
                                       FiniteElementSpaceHierarchy *aux_fespaces)
  : BaseKspSolver(ConfigureKrylovSolver<OperType>(linear, verbose,
                                                  fespaces.GetFinestFESpace().GetComm()),
                  ConfigurePreconditionerSolver<OperType>(
                      linear, pc_mat_sym, verbose, fespaces.GetFinestFESpace().GetComm(),
                      fespaces, aux_fespaces))
{
  use_timer = true;
  if (linear.mg_cycle == MultigridCycle::AUTO)
  {
    if (auto *gmg = dynamic_cast<GeometricMultigridSolver<OperType> *>(pc.get()))
    {
      SetAutoMultigridCycle({gmg}, verbose);
    }
  }
  if (UseDefaultStrumpackBLR(linear, fespaces))
  {
    auto exact = linear;
    exact.strumpack_compression_type = SparseCompression::NONE;
    exact_pc = [exact, pc_mat_sym, verbose, &fespaces, aux_fespaces]()
    {
      return ConfigurePreconditionerSolver<OperType>(exact, pc_mat_sym, verbose,
                                                     fespaces.GetFinestFESpace().GetComm(),
                                                     fespaces, aux_fespaces);
    };
  }
}

template <OperatorType OperType>
BaseKspSolver<OperType>::BaseKspSolver(const IoData &iodata,
                                       FiniteElementSpaceHierarchy &fespaces,
                                       FiniteElementSpaceHierarchy *aux_fespaces)
  : BaseKspSolver(iodata.solver.linear, GetPreconditionerMatrixSymmetry(iodata),
                  iodata.problem.verbose, fespaces, aux_fespaces)
{
}

template <OperatorType OperType>
BaseKspSolver<OperType>::BaseKspSolver(std::unique_ptr<IterativeSolver<OperType>> &&ksp,
                                       std::unique_ptr<Solver<OperType>> &&pc)
  : ksp(std::move(ksp)), pc(std::move(pc)), ksp_mult(0), ksp_mult_it(0),
    ksp_mult_unconverged(0), converged(false), correction_exceeded(false), use_timer(false),
    auto_cycle_print(0), auto_cycle_its(0)
{
  if (this->pc)
  {
    this->ksp->SetPreconditioner(*this->pc);
  }
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::SetOperators(const OperType &op, const OperType &pc_op)
{
  BlockTimer bt(Timer::KSP_SETUP, use_timer);
  ksp->SetOperator(op);
  if (pc)
  {
    const auto *mg_op = dynamic_cast<const BaseMultigridOperator<OperType> *>(&pc_op);
    const auto *mg_pc = dynamic_cast<const GeometricMultigridSolver<OperType> *>(pc.get());
    pc_operator = (mg_op && !mg_pc) ? &mg_op->GetFinestOperator() : &pc_op;
    pc->SetOperator(*pc_operator);
  }
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::SetAutoMultigridCycle(
    std::vector<GeometricMultigridSolver<OperType> *> &&gmg, int print)
{
  auto_cycle_gmg.clear();
  for (auto *gmg_l : gmg)
  {
    if (gmg_l->GetNumLevels() > 1)
    {
      auto_cycle_gmg.push_back(gmg_l);
    }
  }
  auto_cycle_print = print;
  auto_cycle_its = 0;
  MFEM_VERIFY(auto_cycle_gmg.empty() || dynamic_cast<GmresSolver<OperType> *>(ksp.get()),
              "The choice of multigrid V-cycles requires the GMRES or FGMRES solver!");
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::SetMaxRelativeCorrection(double tol)
{
  if (auto *gmres = dynamic_cast<GmresSolver<OperType> *>(ksp.get()))
  {
    gmres->SetMaxRelativeCorrection(tol);
  }
}

template <OperatorType OperType>
bool BaseKspSolver<OperType>::GetCorrectionExceeded() const
{
  return correction_exceeded;
}

template <OperatorType OperType>
bool BaseKspSolver<OperType>::KrylovCorrectionExceeded() const
{
  const auto *gmres = dynamic_cast<const GmresSolver<OperType> *>(ksp.get());
  return gmres && gmres->GetCorrectionExceeded();
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::Mult(const VecType &x, VecType &y) const
{
  BlockTimer bt(Timer::KSP, use_timer);
  double final_res, initial_res;
  auto Solve = [&]()
  {
    ksp->Mult(x, y);
    converged = ksp->GetConverged();
    final_res = ksp->GetFinalRes();
    initial_res = ksp->GetInitialRes();
    ksp_mult_it += ksp->GetNumIterations();
    correction_exceeded = KrylovCorrectionExceeded();
  };
  if (!auto_cycle_gmg.empty())
  {
    converged = MultAutoCycle(x, y, final_res, initial_res);
  }
  else
  {
    Solve();
    if (!converged && !GetCorrectionExceeded() && exact_pc)
    {
      // The error of the BLR compression can be too large for the Krylov solver to
      // converge (for example near the resonances of a low-loss model): release the
      // compressed factorization, factor the matrix without compression, for this solve and
      // the following ones, and solve again.
      Mpi::Warning(ksp->GetComm(),
                   "Linear solver did not converge with the BLR compression of the "
                   "STRUMPACK factorization, norm(Ax-b)/norm(b) = {:.3e}: factoring "
                   "without compression!\n",
                   final_res / initial_res);
      pc.reset();
      pc = exact_pc();
      exact_pc = nullptr;
      pc->SetOperator(*pc_operator);
      ksp->SetPreconditioner(*pc);
      Solve();
    }
  }
  if (!converged && !GetCorrectionExceeded())
  {
    Mpi::Warning(
        ksp->GetComm(),
        "Linear solver did not converge, norm(Ax-b)/norm(b) = {:.3e} (norm(b) = {:.3e})!\n",
        final_res / initial_res, initial_res);
    ksp_mult_unconverged++;
  }
  ksp_mult++;
}

template <OperatorType OperType>
bool BaseKspSolver<OperType>::MultAutoCycle(const VecType &x, VecType &y, double &final_res,
                                            double &initial_res) const
{
  // The first solve uses symmetric V-cycles, and the second one-sided ones, limited to the
  // smoothing work of the first. The one-sided V-cycles are kept if the second solve
  // converges within the limit, and otherwise the solve is finished with symmetric
  // V-cycles, which are kept. With the smoothing order of each level (see
  // GetOneSidedSmoothOrders), a one-sided iteration does less smoothing work at orders 3
  // and above. The first system of an eigenvalue solve usually needs at least as many
  // iterations as the second, so one-sided V-cycles which are slower than symmetric ones by
  // less than the ratio of the two are still kept. Only a second solve of the same system
  // avoids that: the late convergence rates of two solves can differ by more between their
  // right-hand sides than between the V-cycles.
  auto SetOneSided = [this](bool one_sided)
  {
    for (auto *gmg : auto_cycle_gmg)
    {
      gmg->SetOneSided(one_sided);
    }
  };
  auto Solve = [&](VecType &u)
  {
    ksp->Mult(x, u);
    converged = ksp->GetConverged();
    final_res = ksp->GetFinalRes();
    initial_res = ksp->GetInitialRes();
    ksp_mult_it += ksp->GetNumIterations();
    correction_exceeded = KrylovCorrectionExceeded();
    return ksp->GetNumIterations();
  };
  if (auto_cycle_its == 0)
  {
    // Nothing to compare after a solve without iterations, or one stopped by the
    // correction limit, which the caller repeats: the next solve is the first.
    SetOneSided(false);
    const int its = Solve(y);
    if (its > 0 && !correction_exceeded)
    {
      auto_cycle_its = its;
    }
    return converged;
  }

  // The one-sided iterations with the smoothing work of the symmetric iterations of the
  // first solve.
  double work_symmetric = 0.0, work_one_sided = 0.0;
  for (auto *gmg : auto_cycle_gmg)
  {
    work_symmetric += gmg->GetSmoothingWork(false);
    work_one_sided += gmg->GetSmoothingWork(true);
  }
  const double work_ratio = (work_symmetric > 0.0 && work_one_sided > 0.0)
                                ? work_symmetric / work_one_sided
                                : 1.0;
  const int max_it = ksp->GetMaxIter();
  const int limit = std::min(
      max_it, static_cast<int>(std::floor(auto_cycle_its * work_ratio * (1.0 + 1.0e-12))));

  // A second solve which reaches the limit is finished from its one-sided iterate, or else,
  // with an initial guess or a correction limit, which refer to the initial guess, repeated
  // from the initial guess.
  auto &gmres = dynamic_cast<GmresSolver<OperType> &>(*ksp);
  const bool repeat = ksp->GetInitialGuess() || gmres.GetMaxRelativeCorrection() > 0.0;
  VecType y0;
  if (repeat)
  {
    y0.SetSize(y.Size());
    y0.UseDevice(true);
    y0 = y;
  }
  ksp->SetMaxIter(limit);
  gmres.SetPrintUnconverged(false);  // The line of the choice reports a stop at the limit
  SetOneSided(true);
  const int its = Solve(y);
  gmres.SetPrintUnconverged(true);
  ksp->SetMaxIter(max_it);
  if ((converged && its == 0) || correction_exceeded)
  {
    return converged;  // The next solve is the second
  }
  const bool one_sided = converged;
  if (auto_cycle_print > 0)
  {
    Mpi::Print(ksp->GetComm(),
               " Multigrid V-cycles: {} (the second solve {} within {:d} one-sided "
               "iterations, the smoothing work of the {:d} symmetric iterations of the "
               "first)\n",
               one_sided ? "one-sided" : "symmetric",
               one_sided ? "converged" : "did not converge", limit, auto_cycle_its);
  }
  if (!one_sided)
  {
    // With an initial guess, the stopping test of GMRES and FGMRES refers to the residual
    // of a zero initial guess, ‖B b - B A y‖ ≤ tol ‖B b‖ (‖b - A y‖ ≤ tol ‖b‖ with right
    // preconditioning), so a solve finished from the one-sided iterate has the stopping
    // test of a symmetric solve.
    SetOneSided(false);
    if (repeat)
    {
      y = y0;
      Solve(y);
    }
    else
    {
      ksp->SetInitialGuess(true);
      Solve(y);
      ksp->SetInitialGuess(false);
    }
  }
  auto_cycle_gmg.clear();
  return converged;
}

template class BaseKspSolver<Operator>;
template class BaseKspSolver<ComplexOperator>;

}  // namespace palace
