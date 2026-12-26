// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "regionsolver.hpp"

#include <algorithm>
#include <complex>
#include <type_traits>
#include <utility>
#include "linalg/lowertriangle.hpp"
#include "linalg/mumpsschur.hpp"
#include "linalg/rap.hpp"
#include "linalg/schurfactory.hpp"
#include "linalg/subsetschur.hpp"
#include "models/environmentoperator.hpp"
#include "models/spaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

// The rows of a region's system for each process of its factorization, but on at least
// kRegionProcesses processes (one node's online): a small region's factorization slows down
// on more processes.
constexpr long long kRegionRows = 100000;
constexpr int kRegionProcesses = 192;

// The wall time, once the processes of comm have reached it.
double Wall(MPI_Comm comm)
{
  MPI_Barrier(comm);
  return MPI_Wtime();
}

// EXPERIMENT, not for commit: the BLR tolerance of the region's MUMPS (negative: default).
double exp_region_blr = -1.0;

}  // namespace

template <typename T, typename TD>
RegionSolver<T, TD>::RegionSolver(
    const BlockCyclicGrid &grid, LinearSolver type, SymbolicFactorization ordering,
    HYPRE_BigInt n_glob, int n_loc, typename SchurFactorization<T>::Coo &&A,
    const std::vector<HYPRE_BigInt> &gamma, std::vector<int> rows,
    const std::function<void(std::vector<TD> &)> &add_interface, bool refactor)
  : grid(grid), symmetric_schur(type == LinearSolver::MUMPS)
{
  MFEM_VERIFY(static_cast<int>(gamma.size()) == grid.Size(),
              "The interface of a region solver is not that of its grid!");
  const bool has_gamma = (grid.Size() > 0);
  MPI_Comm comm = grid.GetComm();
  const int np = Mpi::Size(comm);
  processes = static_cast<int>(std::clamp<long long>(
      (static_cast<long long>(n_glob) + kRegionRows - 1) / kRegionRows,
      std::min(np, kRegionProcesses), np));
  // A real system with a real interface term is positive definite (static), and with a
  // complex one indefinite (driven).
  const double t0 = Wall(comm);
  if (processes < np)
  {
    auto subset = std::make_unique<SubsetSchurFactorization<T>>(
        type, ordering, comm, processes, n_glob, n_loc, std::move(A), gamma,
        std::move(rows), std::is_same_v<TD, double>, has_gamma ? &grid : nullptr);
    processes = subset->Processes();
    factorization = std::move(subset);
  }
  else
  {
    factorization = MakeSchurFactorization<T>(
        type, ordering, comm, n_glob, n_loc, std::move(A), gamma, std::move(rows),
        std::is_same_v<TD, double>, refactor, has_gamma ? &grid : nullptr, false, {},
        (exp_region_blr >= 0.0) ? exp_region_blr : kBlrTol);  // EXPERIMENT, not for commit
    Mpi::Print(comm, " EXP region MUMPS BLR tolerance {:.1e}\n",
               (exp_region_blr >= 0.0) ? exp_region_blr : kBlrTol);  // EXPERIMENT
  }
  const double t1 = Wall(comm);
  if (has_gamma)
  {
    FactorInterface(add_interface);
  }
  system_seconds = t1 - t0;
  interface_seconds = Wall(comm) - t1;
}

template <typename T, typename TD>
void RegionSolver<T, TD>::Refactor(
    const std::function<void(std::vector<TD> &)> &add_interface)
{
  MPI_Comm comm = grid.GetComm();
  const double t0 = Wall(comm);
  factorization->Refactor();
  const double t1 = Wall(comm);
  if (grid.Size() > 0)
  {
    FactorInterface(add_interface);
  }
  system_seconds = t1 - t0;
  interface_seconds = Wall(comm) - t1;
}

template <typename T, typename TD>
void RegionSolver<T, TD>::FactorInterface(
    const std::function<void(std::vector<TD> &)> &add_interface)
{
  std::vector<TD> *C = &dense;
  if constexpr (std::is_same_v<T, TD>)
  {
#if defined(MFEM_USE_MUMPS)
    if (auto *mumps = dynamic_cast<MumpsSchurSolverT<T> *>(factorization.get()))
    {
      C = &mumps->SchurBlocks();
    }
    else
#endif
    {
      dense = factorization->ReleaseSchurBlocks(grid);
    }
  }
  else
  {
    // A real S_R, in the arithmetic of S_E.
    const auto S = factorization->ReleaseSchurBlocks(grid);
    dense.assign(S.begin(), S.end());
  }
  add_interface(*C);
  // EXPERIMENT, not for commit: the time of the elimination of S_R + S_E, exact and in
  // block low-rank form, on a grid of blocks of 256.
  if constexpr (!std::is_same_v<TD, double>)
  {
    if (exp_region_blr < 0.0)
    {
      const int n = grid.Size();
      MPI_Comm comm = grid.GetComm();
      const auto share = ShareFromGrid(grid, *C, n);
      const long long e0 = TriangleShare(n, comm)[0];
      for (double tol : {0.0, 1.0e-4, 1.0e-6, 1.0e-8})
      {
        BlockCyclicGrid g(comm, n, 0, 256);
        std::vector<TD> F(g.LocalSize(), TD(0.0));
        RedistributeTriangle<TD>(
            comm, n, [&](long long e, long long m, TD *y)
            { std::copy_n(share.data() + (e - e0), m, y); }, {}, [&](int a, int b)
            { return g.Owner(a, b); }, [&](int a, int b) { return g.LocalIndex(a, b); }, F);
        MPI_Barrier(comm);
        const double t0 = MPI_Wtime();
        BlrStats st;
        const double flops = (tol > 0.0)
                                 ? EliminateFrontBlr<TD>(g, F, n, 0, 0, tol, nullptr, &st)
                                 : EliminateFront<TD>(g, F, n, 0);
        MPI_Barrier(comm);
        const double t = MPI_Wtime() - t0;
        long long v[4] = {st.compressed, st.dense, st.dropped, st.rank_sum};
        double w[3] = {st.stored_entries, st.dense_entries, flops};
        Mpi::GlobalSum(4, v, comm);
        Mpi::GlobalSum(3, w, comm);
        Mpi::Print(
            comm,
            " EXP elimination of S_R + S_E at tol {:.0e}: {:.1f} s, {:.3e} flops (root "
            "{:.3e}); tiles compressed {:d}, dense {:d}, dropped {:d}, mean rank {:.1f}, "
            "stored {:.3f} of dense\n",
            tol, t, w[2], flops, v[0], v[1], v[2],
            v[0] ? static_cast<double>(v[3]) / v[0] : 0.0,
            (w[1] > 0.0) ? w[0] / w[1] : 1.0);
      }
    }
  }
  if (!std::is_same_v<TD, double> && symmetric_schur)
  {
    if (!ldlt)
    {
      ldlt = std::make_unique<DenseLdltFactorization<TD>>(grid);
    }
    ldlt->Factor(*C);
    return;
  }
  if (!factors)
  {
    factors = std::make_unique<BlockCyclicFactorization<TD>>(grid);
  }
  factors->Factor(*C);
}

template <typename T, typename TD>
void RegionSolver<T, TD>::Mult(const std::vector<const VecType *> &X,
                               const std::vector<VecType *> &Y) const
{
  if (X.empty())
  {
    return;
  }
  if constexpr (std::is_same_v<T, TD>)
  {
    if (!InterfaceFactored())
    {
      factorization->SolveInternal(X, Y);
      return;
    }
    std::vector<T> u;
    factorization->Reduce(X, u);
    SolveInterface(u, static_cast<int>(X.size()));
    factorization->Expand(u, Y);
  }
  else
  {
    // The vectors' real and imaginary parts apart on the real system, and the complex
    // condensations on rank 0 (|Γ| x nb, column-major), solved, then apart again.
    const int nb = static_cast<int>(X.size());
    std::vector<const mfem::Vector *> Xr;
    std::vector<mfem::Vector *> Yr;
    for (int k = 0; k < nb; k++)
    {
      Xr.push_back(&X[k]->Real());
      Xr.push_back(&X[k]->Imag());
      Yr.push_back(&Y[k]->Real());
      Yr.push_back(&Y[k]->Imag());
    }
    if (!InterfaceFactored())
    {
      factorization->SolveInternal(Xr, Yr);
      return;
    }
    std::vector<T> ur;
    factorization->Reduce(Xr, ur);
    const std::size_t n = static_cast<std::size_t>(grid.Size());
    std::vector<TD> u(ur.size() / 2);
    for (std::size_t k = 0; k < u.size() / std::max<std::size_t>(n, 1); k++)
    {
      for (std::size_t i = 0; i < n; i++)
      {
        u[k * n + i] = TD(ur[2 * k * n + i], ur[(2 * k + 1) * n + i]);
      }
    }
    SolveInterface(u, nb);
    for (std::size_t k = 0; k < u.size() / std::max<std::size_t>(n, 1); k++)
    {
      for (std::size_t i = 0; i < n; i++)
      {
        ur[2 * k * n + i] = u[k * n + i].real();
        ur[(2 * k + 1) * n + i] = u[k * n + i].imag();
      }
    }
    factorization->Expand(ur, Yr);
  }
}

template class RegionSolver<double>;
template class RegionSolver<std::complex<double>>;
template class RegionSolver<double, std::complex<double>>;

DrivenRegionSolver::DrivenRegionSolver(const IoData &iodata, SpaceOperator &space_op,
                                       EnvironmentOperator &env)
  : space_op(space_op), env(env),
    type(SchurSolverFor(iodata.solver.substructuring->direct_solver, SchurKind::REGION,
                        env.Grid().Size(), Mpi::Size(space_op.GetComm()))),
    ordering(iodata.solver.linear.sym_factorization)
{
  // EXPERIMENT, not for commit: the region's MUMPS BLR tolerance from the configuration.
  if (iodata.solver.linear.strumpack_compression_type == SparseCompression::BLR)
  {
    exp_region_blr = iodata.solver.linear.strumpack_lr_tol;
  }
}

DrivenRegionSolver::~DrivenRegionSolver() = default;

void DrivenRegionSolver::SetOperator(const ComplexOperator &op)
{
  height = op.Height();
  width = op.Width();
  const auto *P = dynamic_cast<const RegionPreconditionerMatrix *>(&op);
  MFEM_VERIFY(P, "The region solver factors the preconditioner matrix of the region (see "
                 "SpaceOperator::GetPreconditionerMatrix)!");
  auto assembled = [](const Operator *part) -> const mfem::HypreParMatrix *
  { return part ? &dynamic_cast<const ParOperator &>(*part).ParallelAssemble() : nullptr; };
  const auto *Ar = assembled(P->Real()), *Ai = assembled(P->Imag());
  // S_E(ω) on the grid, at the frequency of the matrix, and the time it takes.
  double form_seconds = 0.0;
  auto add =
      [this, &form_seconds, omega = P->Frequency()](std::vector<std::complex<double>> &C)
  {
    const auto t0 = Timer::Now();
    env.AddSchurBlocks(omega, C);
    form_seconds = Timer::Duration(Timer::Now() - t0).count();
  };
  // The time of a factorization's stages.
  auto report = [this, &form_seconds](const auto &solver)
  {
    Mpi::Print(space_op.GetComm(),
               " Region factorization in {:.1f} s: the system {:.1f} s, S_R + S_E {:.1f} s "
               "(S_E formed in {:.1f} s)\n",
               solver.SystemSeconds() + solver.InterfaceSeconds(), solver.SystemSeconds(),
               solver.InterfaceSeconds(), form_seconds);
  };
  if (region_real)
  {
    // The new values in the same pattern, while the imaginary part stays zero; once it is
    // not (as of a wave port above its cutoff), the system is factored anew in complex
    // arithmetic, below.
    auto &val = region_real->Values();
    std::fill(val.begin(), val.end(), 0.0);
    if (Ar)
    {
      side->AddPart(*Ar, 1.0, val);
    }
    double imag = 0.0;
    if (Ai)
    {
      std::vector<double> vi(val.size(), 0.0);
      side->AddPart(*Ai, 1.0, vi);
      for (double v : vi)
      {
        imag = std::max(imag, std::abs(v));
      }
    }
    Mpi::GlobalMax(1, &imag, space_op.GetComm());
    if (imag == 0.0)
    {
      region_real->Refactor(add);
      report(*region_real);
      return;
    }
    region_real.reset();
  }
  if (region)
  {
    // The new values in the same pattern.
    auto &val = region->Values();
    std::fill(val.begin(), val.end(), 0.0);
    if (Ar)
    {
      side->AddPart(*Ar, std::complex<double>(1.0, 0.0), val);
    }
    if (Ai)
    {
      side->AddPart(*Ai, std::complex<double>(0.0, 1.0), val);
    }
    region->Refactor(add);
    report(*region);
    return;
  }

  // The system: the true DOFs which are not eliminated (Dirichlet or pinned), with Γ in
  // interface order as the Schur variables.
  const auto &fes = space_op.GetNDSpace().Get();
  MPI_Comm comm = fes.GetComm();
  const int nt = fes.GetTrueVSize();
  const auto &dbc = space_op.GetEliminatedTrueDofs();
  eliminated.assign(dbc.HostRead(), dbc.HostRead() + dbc.Size());
  std::vector<char> keep(nt, 1);
  for (int i : eliminated)
  {
    keep[i] = 0;
  }
  side =
      std::make_unique<SideSystem>(std::vector<const mfem::HypreParMatrix *>{Ar, Ai}, keep);
  // A system with no imaginary part (a lossless region with reactive ports) is factored in
  // real arithmetic, a quarter of the flops and half the memory, and S_R + S_E in complex.
  double imag = 0.0;
  for (double v : side->parts[1])
  {
    imag = std::max(imag, std::abs(v));
  }
  Mpi::GlobalMax(1, &imag, comm);
  const int n_loc = static_cast<int>(side->rows.size());
  const auto gamma = side->Indices(env.Interface().tdofs);
  if (imag == 0.0)
  {
    auto val = side->Values(std::vector<double>{1.0, 0.0});
    region_real = std::make_unique<RegionSolver<double, std::complex<double>>>(
        env.Grid(), type, ordering, side->n_glob, n_loc,
        SchurFactorization<double>::Coo{std::move(side->irn), std::move(side->jcn),
                                        std::move(val)},
        gamma, side->rows, add, true);
  }
  else
  {
    auto val = side->Values(std::vector<std::complex<double>>{
        std::complex<double>(1.0, 0.0), std::complex<double>(0.0, 1.0)});
    region = std::make_unique<RegionSolver<std::complex<double>>>(
        env.Grid(), type, ordering, side->n_glob, n_loc,
        SchurFactorization<std::complex<double>>::Coo{std::move(side->irn),
                                                      std::move(side->jcn), std::move(val)},
        gamma, side->rows, add, true);
  }
  const int processes = region_real ? region_real->Processes() : region->Processes();
  Mpi::Print(comm,
             " Region solver: {} on {:d} of {:d} processes, in {} arithmetic, dense {} on "
             "a {:d} x "
             "{:d} process grid\n",
             SchurFactorizationName(type), processes, Mpi::Size(comm),
             region_real ? "real" : "complex",
             (type == LinearSolver::MUMPS) ? "LDL^T" : "LU", env.Grid().NumProcessRows(),
             env.Grid().NumProcessCols());
  if (region_real)
  {
    report(*region_real);
  }
  else
  {
    report(*region);
  }
}

void DrivenRegionSolver::Mult(const ComplexVector &x, ComplexVector &y) const
{
  if (region_real)
  {
    region_real->Mult({&x}, {&y});
  }
  else
  {
    region->Mult({&x}, {&y});
  }
  // The eliminated DOFs have identity rows.
  const double *xr = x.Real().HostRead(), *xi = x.Imag().HostRead();
  double *yr = y.Real().HostReadWrite(), *yi = y.Imag().HostReadWrite();
  for (int i : eliminated)
  {
    yr[i] = xr[i];
    yi[i] = xi[i];
  }
}

namespace
{

// The iteration limit of the FGMRES of a substructured region (see MakeDrivenKspSolver).
constexpr int kRegionMaxIts = 500;

}  // namespace

std::unique_ptr<ComplexKspSolver> MakeDrivenKspSolver(const IoData &iodata,
                                                      SpaceOperator &space_op)
{
  if (auto *env = space_op.GetEnvironment())
  {
    // FGMRES, whose solution combines the preconditioned vectors of its residual: near a
    // resonance of the region, where the region solver is nearly singular, GMRES applies it
    // to a combination of its basis, which loses digits. It then takes a few iterations
    // with MUMPS's Schur complement, about ten with STRUMPACK's and tens with
    // SuperLU_DIST's, so it has an iteration limit of its own, kRegionMaxIts or "MaxIts" if
    // larger (its restart is "MaxSize").
    config::LinearSolverData linear = iodata.solver.linear;
    linear.krylov_solver = KrylovSolver::FGMRES;
    linear.pc_side = PreconditionerSide::DEFAULT;
    linear.max_it = std::max(linear.max_it, kRegionMaxIts);
    return std::make_unique<ComplexKspSolver>(
        linear, iodata.problem.verbose, space_op.GetComm(),
        std::make_unique<DrivenRegionSolver>(iodata, space_op, *env));
  }
  return std::make_unique<ComplexKspSolver>(iodata, space_op.GetNDSpaces(),
                                            &space_op.GetH1Spaces());
}

}  // namespace palace
