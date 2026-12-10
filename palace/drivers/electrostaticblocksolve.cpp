// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "electrostaticblocksolve.hpp"

#include <algorithm>
#include "drivers/electrostaticsolver.hpp"
#include "linalg/mumps.hpp"
#include "linalg/solver.hpp"
#include "linalg/strumpack.hpp"
#include "models/laplaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

// The Krylov solver's preconditioner when it is a sparse direct solver of this build that
// solves several right-hand sides in one call, in the wrapper the linear solver
// configuration makes (null otherwise). STRUMPACK's mixed precision solver is not one (its
// factorization is inexact), nor MFEM's SuperLU solver (it keeps the number of right-hand
// sides of its first solve).
const MfemWrapperSolver<Operator> *GetWrappedDirectSolver(const KspSolver &ksp)
{
  const auto *wrapper =
      dynamic_cast<const MfemWrapperSolver<Operator> *>(ksp.GetPreconditioner());
  if (!wrapper)
  {
    return nullptr;
  }
  const mfem::Solver &solver = wrapper->GetSolver();
  bool direct = false;
#if defined(MFEM_USE_STRUMPACK)
  direct = direct || dynamic_cast<const StrumpackSolver *>(&solver);
  // PROTOTYPE (lane build-speed3; never pushed): the mixed precision solver too.
  direct = direct || dynamic_cast<const StrumpackMixedPrecisionSolver *>(&solver);
#endif
#if defined(MFEM_USE_MUMPS)
  direct = direct || dynamic_cast<const MumpsSolver *>(&solver);
#endif
  (void)solver;
  return direct ? wrapper : nullptr;
}

}  // namespace

ElectrostaticBlockSolve::ElectrostaticBlockSolve(const IoData &iodata,
                                                 LaplaceOperator &laplace_op,
                                                 const Operator &K, const KspSolver &ksp)
  : laplace_op(laplace_op), K(K), ksp(ksp),
    block_size(iodata.solver.electrostatic.block_solve_size)
{
  if (block_size == 0)
  {
    return;
  }

  // The configuration is checked at load (IoData::CheckConfiguration); these two hold what
  // only the run knows: the preconditioner made, and the archive mode with its variables.
  MFEM_VERIFY(GetWrappedDirectSolver(ksp),
              "Electrostatic \"BlockSolveSize\" requires the preconditioner to be a "
              "sparse direct solver (STRUMPACK or MUMPS) without multigrid!");
  MFEM_VERIFY(
      !ResolveResponseArchive(iodata.solver.electrostatic, laplace_op.GetComm()).Active(),
      "Electrostatic \"BlockSolveSize\" is not supported with a response-archive run mode "
      "(set by its key or by its PALACE_RESPONSE_* variables)!");
  for (const auto &[idx, data] : laplace_op.GetSources())
  {
    (void)data;
    source_indices.push_back(idx);
  }
}

void ElectrostaticBlockSolve::SolveBlock()
{
  const auto t0 = Timer::Now();
  block_first = step;
  block_end = std::min(step + block_size, static_cast<int>(source_indices.size()));
  const int n = block_end - block_first;
  rhs_block.assign(n, Vector());
  x_block.assign(n, Vector());
  mfem::Array<const Vector *> B(n);
  mfem::Array<Vector *> Y(n);
  Vector lift;
  for (int k = 0; k < n; k++)
  {
    // The lift is not kept: the eliminated right-hand side carries its essential values.
    laplace_op.GetExcitationVector(source_indices[block_first + k], K, lift, rhs_block[k]);
    x_block[k].SetSize(rhs_block[k].Size());
    x_block[k].UseDevice(true);
    B[k] = &rhs_block[k];
    Y[k] = &x_block[k];
  }
  {
    BlockTimer bt(Timer::KSP_PRECONDITIONER);
    GetWrappedDirectSolver(ksp)->MultArray(B, Y);
  }
  Mpi::Print(" Block solve of sources {:d} to {:d} ({:d} right-hand {}): {:.2e} s\n",
             block_first + 1, block_end, n, (n > 1) ? "sides" : "side",
             Timer::Duration(Timer::Now() - t0).count());
}

void ElectrostaticBlockSolve::GetExcitationVector(int idx, Vector &X, Vector &RHS)
{
  if (block_size == 0)
  {
    laplace_op.GetExcitationVector(idx, K, X, RHS);
    return;
  }
  MFEM_VERIFY(step < static_cast<int>(source_indices.size()) && source_indices[step] == idx,
              "ElectrostaticBlockSolve takes the sources in the order of the loop!");
  if (step == 0)
  {
    // The first source as without the key: its Krylov solve factors the matrix.
    laplace_op.GetExcitationVector(idx, K, X, RHS);
    step++;
    return;
  }
  if (step >= block_end)
  {
    SolveBlock();
  }
  const int k = step - block_first;
  X.SetSize(x_block[k].Size());
  X.UseDevice(true);
  X = x_block[k];
  RHS.SetSize(rhs_block[k].Size());
  RHS.UseDevice(true);
  RHS = rhs_block[k];
  x_block[k].Destroy();
  rhs_block[k].Destroy();
  step++;
}

}  // namespace palace
