// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "ksp.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

#include <mfem.hpp>
#include "fem/fespace.hpp"
#include "linalg/amg.hpp"
#include "linalg/ams.hpp"
#include "linalg/cudss.hpp"
#include "linalg/gmg.hpp"
#include "linalg/jacobi.hpp"
#include "linalg/mumps.hpp"
#include "linalg/strumpack.hpp"
#include "linalg/superlu.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/perfstats.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

// Forwards to a preconditioner, recording an inclusive tally.
template <OperatorType OperType>
class TalliedSolver : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;
  const Solver<OperType> &pc;
  const int id;

public:
  TalliedSolver(const Solver<OperType> &pc, int id) : pc(pc), id(id) {}
  void SetOperator(const OperType &) override {}
  void Mult(const VecType &x, VecType &y) const override
  {
    perf::ScopedTally t(id);
    pc.Mult(x, y);
  }
};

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
    gmres->SetStagnation(linear.stagnation_it, linear.stagnation_tol);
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
  auto pc = std::make_unique<MfemWrapperSolver<OperType>>(
      std::make_unique<T>(std::forward<U>(args)...), save_assembled,
      linear.complex_coarse_solve, linear.drop_small_entries, linear.reorder_reuse);
  return pc;
}

// A vector of entries ±1 for the true dofs of a finite element space which is the same
// function on the mesh for every partition of it: the signs of the degrees of freedom of
// a pseudo-random field, a hash of the position on a grid of 2⁻²⁶ (mesh coordinates are
// nondimensionalized), far below the mesh size and above the round-off of the coordinates.
// The signs follow the orientations of the degrees of freedom, as an operator does.
Vector MeshNoise(FiniteElementSpace &fespace)
{
  auto Mix = [](std::uint64_t h)
  {
    // SplitMix64.
    h += 0x9e3779b97f4a7c15ull;
    h = (h ^ (h >> 30)) * 0xbf58476d1ce4e5b9ull;
    h = (h ^ (h >> 27)) * 0x94d049bb133111ebull;
    return h ^ (h >> 31);
  };
  const bool vector = (fespace.GetFEColl().GetRangeType(fespace.Dimension()) ==
                       mfem::FiniteElement::VECTOR);
  mfem::VectorFunctionCoefficient noise(
      vector ? fespace.SpaceDimension() : fespace.GetVDim(),
      [&Mix](const mfem::Vector &x, mfem::Vector &f)
      {
        std::uint64_t h = 0;
        for (int d = 0; d < x.Size(); d++)
        {
          h = Mix(h ^ static_cast<std::uint64_t>(std::llround(std::ldexp(x(d), 26))));
        }
        for (int d = 0; d < f.Size(); d++)
        {
          h = Mix(h);
          f(d) = std::ldexp(static_cast<double>(h >> 11), -52) - 1.0;
        }
      });
  mfem::ParGridFunction gf(&fespace.Get());
  gf.ProjectCoefficient(noise);
  Vector w(fespace.Get().GetTrueVSize());
  gf.GetTrueDofs(w);
  auto *W = w.HostReadWrite();
  for (int i = 0; i < w.Size(); i++)
  {
    W[i] = (W[i] < 0.0) ? -1.0 : 1.0;
  }
  w.UseDevice(true);
  return w;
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
  switch (type)
  {
    case LinearSolver::AMS:
      // Can either be the coarse solve for geometric multigrid or the solver at the finest
      // space (in which case fespaces.GetNumLevels() == 1).
      MFEM_VERIFY(aux_fespaces, "AMS solver relies on both primary space "
                                "and auxiliary spaces for construction!");
      pc = MakeWrapperSolver<OperType, HypreAmsSolver>(
          linear, fespaces.GetFESpaceAtLevel(0), aux_fespaces->GetFESpaceAtLevel(0),
          coarse_solver ? linear.ams_max_it : linear.mg_cycle_it,
          coarse_solver ? linear.ams_smooth_it : linear.mg_smooth_it,
          linear.ams_vector_interp, linear.ams_singular_op, linear.amg_agg_coarsen, print);
      break;
    case LinearSolver::BOOMER_AMG:
      pc = MakeWrapperSolver<OperType, BoomerAmgSolver>(
          linear, coarse_solver ? 1 : linear.mg_cycle_it, linear.mg_smooth_it,
          linear.amg_agg_coarsen, print);
      break;
    case LinearSolver::SUPERLU:
#if defined(MFEM_USE_SUPERLU)
      pc = MakeWrapperSolver<OperType, SuperLUSolver>(
          linear, comm, linear.sym_factorization, linear.superlu_3d, linear.reorder_reuse,
          print);
#endif
      break;
    case LinearSolver::STRUMPACK:
#if defined(MFEM_USE_STRUMPACK)
      {
        auto strumpack = MakeWrapperSolver<OperType, StrumpackSolver>(
            linear, comm, linear.sym_factorization, linear.strumpack_compression_type,
            linear.strumpack_lr_tol, linear.strumpack_butterfly_l,
            linear.strumpack_lossy_precision, linear.reorder_reuse,
            linear.strumpack_selective_inversion > 0, print);
        if constexpr (std::is_same_v<OperType, ComplexOperator>)
        {
          // Without compression, the exact complex-valued matrix is factorized in complex
          // arithmetic instead of the equivalent real-valued block form.
          if (linear.strumpack_compression_type == SparseCompression::NONE)
          {
            strumpack->SetComplexSolver(std::make_unique<StrumpackComplexSolver>(
                comm, linear.sym_factorization, linear.reorder_reuse,
                linear.strumpack_selective_inversion > 0, print));
            if (linear.complex_coarse_auto)
            {
              strumpack->SetComplexMatrixMeasured(MeshNoise(fespaces.GetFESpaceAtLevel(0)));
            }
          }
        }
        pc = std::move(strumpack);
      }
#endif
      break;
    case LinearSolver::STRUMPACK_MP:
#if defined(MFEM_USE_STRUMPACK)
      pc = MakeWrapperSolver<OperType, StrumpackMixedPrecisionSolver>(
          linear, comm, linear.sym_factorization, linear.strumpack_compression_type,
          linear.strumpack_lr_tol, linear.strumpack_butterfly_l,
          linear.strumpack_lossy_precision, linear.reorder_reuse,
          linear.strumpack_selective_inversion > 0, print);
#endif
      break;
    case LinearSolver::MUMPS:
#if defined(MFEM_USE_MUMPS)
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

  // Construct the actual solver, which has the right value type.
  if (fespaces.GetNumLevels() > 1)
  {
    // This will construct the multigrid hierarchy using pc as the coarse solver
    // (ownership of pc is transferred to the GeometricMultigridSolver). When a special
    // auxiliary space smoother for pre-/post-smoothing is not desired, the auxiliary
    // space is a nullptr here.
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
            linear.mg_aux_residual);
      }
      else
      {
        return std::make_unique<GeometricMultigridSolver<OperType>>(
            comm, std::move(pc), fespaces.GetProlongationOperators(), nullptr,
            linear.mg_cycle_it, linear.mg_smooth_it, linear.mg_smooth_order,
            linear.mg_smooth_sf_max, linear.mg_smooth_sf_min, linear.mg_smooth_cheby_4th,
            linear.mg_aux_residual);
      }
    }();
    gmg->EnableTimer();  // Enable timing for primary geometric multigrid solver
    if (linear.mg_smooth_order_max > linear.mg_smooth_order)
    {
      std::vector<Vector> start;
      for (std::size_t l = 1; l < fespaces.GetNumLevels(); l++)
      {
        start.push_back(MeshNoise(fespaces.GetFESpaceAtLevel(l)));
      }
      gmg->SetSmootherMaxOrder(linear.mg_smooth_order_max, std::move(start));
    }

    // By default, sliver patch solves for complex-valued operators only: for real-valued
    // ones, with their symmetric V-cycles, the patch correction does not speed up CG.
    const double sliver_angle =
        (linear.mg_sliver_angle < 0.0)
            ? (std::is_same_v<OperType, ComplexOperator> ? 2.0 : 0.0)
            : linear.mg_sliver_angle;
    if (sliver_angle > 0.0)
    {
      gmg->SetSliverPatches(sliver_angle, linear.mg_sliver_layers);
    }
    return gmg;
  }
  else
  {
    // Single-level preconditioner: report its setup (on first application) separately.
    if (auto *wrapper = dynamic_cast<MfemWrapperSolver<OperType> *>(pc.get()))
    {
      wrapper->EnableTimer(true);
    }
    return pc;
  }
}

// Exclusive timer row containing the untimed solves of a given role.
Timer::Index RoleParent(std::string_view role)
{
  if (role == "DivFree")
  {
    return Timer::DIV_FREE;
  }
  if (role == "Estimator")
  {
    return Timer::SOLVE_ESTIMATOR;
  }
  if (role == "Mass")
  {
    return Timer::TS;
  }
  return Timer::TOTAL;
}

}  // namespace

MatrixSymmetry GetPreconditionerMatrixSymmetry(const IoData &iodata)
{
  // Mirrors the prior derivation that used to be stored on LinearSolverData::pc_mat_sym.
  const auto &linear = iodata.solver.linear;
  if (linear.pc_mat_shifted || iodata.problem.type == ProblemType::TRANSIENT ||
      iodata.problem.type == ProblemType::ELECTROSTATIC ||
      iodata.problem.type == ProblemType::MAGNETOSTATIC)
  {
    return MatrixSymmetry::SPD;
  }
  if (iodata.boundaries.periodic.wave_vector == std::array<double, 3>{0.0, 0.0, 0.0})
  {
    return MatrixSymmetry::SYMMETRIC;
  }
  return MatrixSymmetry::UNSYMMETRIC;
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

  // An inconsistent discretization can make a multigrid preconditioner unstable, and GMRES
  // with left preconditioning then reports convergence to an invalid solution: check the
  // true residual. Not with a sparse direct preconditioner, whose solves of nearly singular
  // (shift-and-invert) systems leave large true residuals.
  auto *gmres = dynamic_cast<GmresSolver<OperType> *>(ksp.get());
  if (gmres &&
      (dynamic_cast<const GeometricMultigridSolver<OperType> *>(pc.get()) ||
       linear.type == LinearSolver::AMS || linear.type == LinearSolver::BOOMER_AMG))
  {
    gmres->SetTrueResidualCheck(0.5);
  }
}

template <OperatorType OperType>
BaseKspSolver<OperType>::BaseKspSolver(const IoData &iodata,
                                       FiniteElementSpaceHierarchy &fespaces,
                                       FiniteElementSpaceHierarchy *aux_fespaces)
  : BaseKspSolver(iodata.solver.linear, GetPreconditionerMatrixSymmetry(iodata),
                  iodata.problem.verbose, fespaces, aux_fespaces)
{
  // The auxiliary space check of the single-precision smoother residuals is for driven and
  // transient solves: the shift-and-invert solves of eigenmode simulations converge with
  // the lagged residuals where it fails (see DistRelaxationSmoother).
  if (iodata.problem.type == ProblemType::EIGENMODE)
  {
    if (auto *gmg = dynamic_cast<GeometricMultigridSolver<OperType> *>(pc.get()))
    {
      gmg->SetAuxiliaryGradientCheck(false);
    }
  }
}

template <OperatorType OperType>
BaseKspSolver<OperType>::BaseKspSolver(std::unique_ptr<IterativeSolver<OperType>> &&ksp,
                                       std::unique_ptr<Solver<OperType>> &&pc,
                                       std::string_view role)
  : ksp(std::move(ksp)), pc(std::move(pc)), ksp_mult(0), ksp_mult_it(0), use_timer(false),
    role(role.empty() ? perf::CurrentRole() : role),
    perf_solve_tally(
        perf::RegisterTally(fmt::format("{}/LinearSolve", this->role), Timer::KSP)),
    perf_setup_tally(perf::RegisterTally(fmt::format("{}/LinearSolverSetup", this->role),
                                         Timer::KSP_SETUP)),
    perf_basis(perf::RegisterCounter("Memory/KrylovBasis/" + this->role + "/Megabytes",
                                     perf::Reduce::STATS, perf::Accumulate::MAX)),
    perf_stats(this->role)
{
  if (this->pc)
  {
    // Nested solvers run without exclusive timers: tally their preconditioner and coarse
    // solve instead (not on GPUs, where these points do not synchronize).
    if (this->role != "Main" && !mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
    {
      const auto parent = perf::RoleParent(this->role);
      if (auto *gmg = dynamic_cast<GeometricMultigridSolver<OperType> *>(this->pc.get()))
      {
        gmg->SetCoarseTally(perf::RegisterTally(this->role + "/MG/Coarse", parent));
      }
      pc_tally = std::make_unique<TalliedSolver<OperType>>(
          *this->pc, perf::RegisterTally(this->role + "/Preconditioner", parent));
      this->ksp->SetPreconditioner(*pc_tally);
    }
    else
    {
      this->ksp->SetPreconditioner(*this->pc);
    }
  }
  const bool main = (this->role == "Main");
  const auto parent = main ? Timer::KSP : RoleParent(this->role);
  this->ksp->SetPerfTallies(this->role + "/Krylov", parent);
  if (this->pc)
  {
    this->pc->SetPerfTallies(this->role, main ? Timer::KSP_PRECONDITIONER : parent);
  }
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::SetInitialGuessCheck(double tol)
{
  if (auto *gmres = dynamic_cast<GmresSolver<OperType> *>(ksp.get()))
  {
    gmres->SetInitialGuessCheck(tol);
  }
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::SetOperators(const OperType &op, const OperType &pc_op,
                                           bool reuse_coarse)
{
  BlockTimer bt(Timer::KSP_SETUP, use_timer);
  perf::ScopedTally st(perf_setup_tally);
  ksp->SetOperator(op);
  if (pc)
  {
    const auto *mg_op = dynamic_cast<const BaseMultigridOperator<OperType> *>(&pc_op);
    auto *mg_pc = dynamic_cast<GeometricMultigridSolver<OperType> *>(pc.get());
    if (mg_op && !mg_pc)
    {
      pc->SetOperator(mg_op->GetFinestOperator());
    }
    else if (mg_pc)
    {
      mg_pc->SetOperator(pc_op, reuse_coarse);
    }
    else
    {
      pc->SetOperator(pc_op);
    }
  }
}

template <OperatorType OperType>
bool BaseKspSolver<OperType>::HasMultigridPreconditioner() const
{
  return dynamic_cast<const GeometricMultigridSolver<OperType> *>(pc.get()) != nullptr;
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::Mult(const VecType &x, VecType &y,
                                   bool warn_unconverged) const
{
  BlockTimer bt(Timer::KSP, use_timer);
  {
    perf::ScopedTally st(perf_solve_tally);
    ksp->Mult(x, y);
  }
  const double rel_tol = ksp->GetRelTol();
  if (ksp->GetFalseConverged() && fallback_rel_tol > 0.0 && fallback_rel_tol < rel_tol)
  {
    Mpi::Warning(ksp->GetComm(),
                 "Repeating the linear solve with the relative tolerance {:.1e}!\n",
                 fallback_rel_tol);
    ksp_mult_it += ksp->GetNumIterations();
    ksp->SetRelTol(fallback_rel_tol);
    {
      perf::ScopedTally st(perf_solve_tally);
      ksp->Mult(x, y);
    }
    ksp->SetRelTol(rel_tol);
  }
  MFEM_VERIFY(
      allow_false_convergence || !ksp->GetFalseConverged(),
      "Linear solver false convergence: the preconditioned residual converged but the "
      "true residual did not, so the solution is invalid (unstable preconditioner)!");
  if (!ksp->GetConverged() && warn_unconverged)
  {
    Mpi::Warning(
        ksp->GetComm(),
        "Linear solver did not converge, norm(Ax-b)/norm(b) = {:.3e} (norm(b) = {:.3e})!\n",
        ksp->GetFinalRes() / ksp->GetInitialRes(), ksp->GetInitialRes());
  }
  ksp_mult++;
  ksp_mult_it += ksp->GetNumIterations();
  ksp_mult_max_it += (!ksp->GetConverged() && ksp->GetNumIterations() >= ksp->GetMaxIter());
  if (const auto bytes = ksp->GetBasisBytes())
  {
    perf::SetMax(perf_basis, static_cast<double>(bytes) / (1024.0 * 1024.0));
  }
  perf_stats.Record(ksp->GetNumIterations(), ksp->GetConverged(), ksp->GetNumRestarts(),
                    ksp->GetInitialRes(), ksp->GetFinalRes());
}

template <OperatorType OperType>
void BaseKspSolver<OperType>::MultPreconditioner(const VecType &x, VecType &y) const
{
  BlockTimer bt0(Timer::KSP, use_timer);
  BlockTimer bt1(Timer::KSP_PRECONDITIONER, use_timer);
  pc->Mult(x, y);
  ksp_mult_it++;
}

template class BaseKspSolver<Operator>;
template class BaseKspSolver<ComplexOperator>;

void CoarseReuse::Solve(ComplexKspSolver &ksp, const ComplexOperator &A,
                        const ComplexOperator &P, double omega, const ComplexVector &b,
                        ComplexVector &x, bool initial_guess)
{
  // Only a multigrid preconditioner has a coarse level to keep: other preconditioners are
  // set up at every frequency, and their solves are not limited.
  const bool reuse = (tol > 0.0 && valid && ksp.HasMultigridPreconditioner() &&
                      std::abs(omega - omega_ref) <= tol * std::abs(omega_ref));
  ksp.SetOperators(A, P, reuse);
  const int it0 = ksp.NumTotalMultIterations();
  if (!reuse)
  {
    ksp.Mult(b, x);
    omega_ref = omega;
    its_ref = std::max(its_ref, ksp.NumTotalMultIterations() - it0);
    valid = true;
    return;
  }
  const int max_it = ksp.GetMaxIter();
  const int max_it_reuse =
      std::min(max_it, std::max(its_ref + 10, static_cast<int>((1.0 + growth) * its_ref)));
  ksp.SetMaxIter(max_it_reuse);
  ksp.Mult(b, x, false);
  ksp.SetMaxIter(max_it);
  if (!ksp.GetConverged())
  {
    Mpi::Print(" Reused coarse factorization did not converge in {:d} iterations, "
               "factoring at this frequency\n",
               max_it_reuse);
    ksp.SetOperators(A, P, false);
    ksp.SetInitialGuess(true);
    ksp.Mult(b, x);
    ksp.SetInitialGuess(initial_guess);
    omega_ref = omega;
  }
}

}  // namespace palace
