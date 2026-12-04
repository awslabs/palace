// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "amg.hpp"

#include <algorithm>

#include <_hypre_parcsr_mv.h>

namespace palace
{

BoomerAmgSolver::BoomerAmgSolver(int cycle_it, int smooth_it, int agg_levels, int print)
  : mfem::HypreBoomerAMG(), cycle_it(cycle_it)
{
  HYPRE_BoomerAMGSetPrintLevel(*this, (print > 1) ? print - 1 : 0);
  HYPRE_BoomerAMGSetMaxIter(*this, cycle_it);
  HYPRE_BoomerAMGSetTol(*this, 0.0);

  // Set additional BoomerAMG options.
  double theta = 0.5;  // AMG strength parameter = 0.25 is 2D optimal (0.5-0.8 for 3D)
  int relax_type = 8;  // 8 = l1-symm. GS, 13 = l1-GS, 18 = l1-Jacobi, 16 = Chebyshev
  if (mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
  {
    // Modify options for GPU-supported features.
    agg_levels = 0;
    relax_type = 18;
  }

  HYPRE_BoomerAMGSetAggNumLevels(*this, agg_levels);
  HYPRE_BoomerAMGSetStrongThreshold(*this, theta);
  HYPRE_BoomerAMGSetRelaxType(*this, relax_type);
  HYPRE_BoomerAMGSetNumSweeps(*this, smooth_it);

  // int coarse_relax_type = 8;  // l1-symm. GS (inexact coarse solve)
  // HYPRE_BoomerAMGSetCycleRelaxType(*this, coarse_relax_type, 3);
}

void BoomerAmgSolver::Mult(const mfem::HypreParVector &b, mfem::HypreParVector &x) const
{
  if (!iterative_mode)
  {
    x.HypreWrite();
    hypre_ParVectorSetZeros(x);
  }
  mfem::HypreBoomerAMG::Mult(b, x);
}

void BoomerAmgSolver::SetOperator(const mfem::Operator &op)
{
  // When the solver already has an operator, mfem::HypreBoomerAMG::SetOperator recreates
  // the hypre solver with its coarsening and relaxation options, but with one V-cycle.
  mfem::HypreBoomerAMG::SetOperator(op);
  HYPRE_BoomerAMGSetMaxIter(*this, cycle_it);
  B_mv.reset();
  X_mv.reset();
}

bool BoomerAmgSolver::MultiComponentSupported()
{
#if defined(HYPRE_BOOMERAMG_MULTICOMPONENT) && !defined(HYPRE_USING_PERSISTENT_COMM)
  return hypre_NumThreads() == 1 && !mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
#else
  return false;
#endif
}

void BoomerAmgSolver::ArrayMult(const mfem::Array<const mfem::Vector *> &X,
                                mfem::Array<mfem::Vector *> &Y) const
{
  MFEM_VERIFY(X.Size() == Y.Size(),
              "Mismatch in the number of vectors in BoomerAmgSolver::ArrayMult!");
  const int nv = X.Size();
  if (nv < 2 || iterative_mode || !MultiComponentSupported())
  {
    mfem::HypreBoomerAMG::ArrayMult(X, Y);
    return;
  }
  MFEM_VERIFY(A, "HypreParMatrix A is missing for BoomerAmgSolver::ArrayMult!");
  const int n = A->Height();
  for (int k = 0; k < nv; k++)
  {
    MFEM_ASSERT(X[k] && X[k]->Size() == n && Y[k] && Y[k]->Size() == n,
                "Vector size mismatch in BoomerAmgSolver::ArrayMult!");
  }
  if (!setup_called)
  {
    Setup(*X[0], *Y[0]);
  }

  // The multicomponent vectors are reset with the operator.
  hypre_ParCSRMatrix *hA = *A;
  if (!B_mv || hypre_ParVectorNumVectors(B_mv.get()) != nv)
  {
    for (auto *v : {&B_mv, &X_mv})
    {
      v->reset(hypre_ParMultiVectorCreate(hypre_ParCSRMatrixComm(hA),
                                          hypre_ParCSRMatrixGlobalNumRows(hA),
                                          hypre_ParCSRMatrixRowStarts(hA), nv));
      hypre_ParVectorInitialize(v->get());
    }
  }
  HYPRE_Real *b = hypre_VectorData(hypre_ParVectorLocalVector(B_mv.get()));
  for (int k = 0; k < nv; k++)
  {
    const auto *XK = X[k]->HostRead();
    std::copy(XK, XK + n, b + k * n);
  }
  hypre_ParVectorSetZeros(X_mv.get());

  // Same error handling as mfem::HypreSolver::Mult.
  const HYPRE_Int err = HYPRE_BoomerAMGSolve(*this, *A, (HYPRE_ParVector)B_mv.get(),
                                             (HYPRE_ParVector)X_mv.get());
  if (error_mode == WARN_HYPRE_ERRORS)
  {
    if (err)
    {
      MFEM_WARNING("Error during solve! Error code: " << err);
    }
  }
  else if (error_mode == ABORT_HYPRE_ERRORS)
  {
    MFEM_VERIFY(!err, "Error during solve! Error code: " << err);
  }
  hypre_error_flag = 0;

  const HYPRE_Real *x = hypre_VectorData(hypre_ParVectorLocalVector(X_mv.get()));
  for (int k = 0; k < nv; k++)
  {
    auto *YK = Y[k]->HostWrite();
    std::copy(x + k * n, x + (k + 1) * n, YK);
  }
}

AgglomeratedAmgSolver::AgglomeratedAmgSolver(std::unique_ptr<BoomerAmgSolver> &&amg,
                                             int target_rows, bool group_on_node)
  : mfem::Solver(), target_rows(target_rows), group_on_node(group_on_node),
    amg(std::move(amg))
{
}

AgglomeratedAmgSolver::~AgglomeratedAmgSolver()
{
  amg.reset();
  A_sub.reset();
  FreeComms();
}

void AgglomeratedAmgSolver::FreeComms()
{
  for (MPI_Comm *comm : {&sub_comm, &group_comm})
  {
    if (*comm != MPI_COMM_NULL)
    {
      MPI_Comm_free(comm);
    }
  }
}

void AgglomeratedAmgSolver::SetOperator(const mfem::Operator &op)
{
  const auto *hA = dynamic_cast<const mfem::HypreParMatrix *>(&op);
  MFEM_VERIFY(hA, "AgglomeratedAmgSolver requires a HypreParMatrix operator!");
  MPI_Comm comm = hA->GetComm();
  int rank, size;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &size);
  height = width = hA->Height();
  A_sub.reset();
  B.clear();
  X.clear();
  FreeComms();

  // Consecutive processes per group for the target number of rows. The processes of a
  // single node exchange messages through shared memory, where the plain solver is
  // faster, and BoomerAMG on a device keeps its own distribution.
  MPI_Comm node_comm;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node_comm);
  int node_size;
  MPI_Comm_size(node_comm, &node_size);
  MPI_Comm_free(&node_comm);
  const double rows_per_proc = static_cast<double>(hA->GetGlobalNumRows()) / size;
  int group_size = 1;
  if ((node_size < size || group_on_node) &&
      !mfem::Device::Allows(mfem::Backend::DEVICE_MASK))
  {
    // A power of two: the group owners of a larger mesh (smaller groups) include those of
    // the meshes before it, which have already exchanged messages.
    while (group_size < size && group_size * rows_per_proc < target_rows)
    {
      group_size *= 2;
    }
  }
  owner = (rank % group_size == 0);
  if (group_size == 1)
  {
    amg->SetOperator(op);
    return;
  }
  MPI_Comm_split(comm, rank / group_size, rank, &group_comm);
  MPI_Comm_split(comm, owner ? 0 : MPI_UNDEFINED, rank, &sub_comm);

  // Local rows with global column indices (groups are consecutive processes, so the
  // gathered rows of a group are a contiguous range of the global numbering).
  hypre_ParCSRMatrix *A = *hA;
  hypre_CSRMatrix *diag = hypre_ParCSRMatrixDiag(A), *offd = hypre_ParCSRMatrixOffd(A);
  hA->HostRead();
  const HYPRE_Int *di = hypre_CSRMatrixI(diag), *dj = hypre_CSRMatrixJ(diag);
  const HYPRE_Real *da = hypre_CSRMatrixData(diag);
  const HYPRE_Int *oi = hypre_CSRMatrixI(offd), *oj = hypre_CSRMatrixJ(offd);
  const HYPRE_Real *oa = hypre_CSRMatrixData(offd);
  const HYPRE_BigInt *cmap = hypre_ParCSRMatrixColMapOffd(A);
  const HYPRE_BigInt first_row = hypre_ParCSRMatrixFirstRowIndex(A);
  const HYPRE_BigInt first_col = hypre_ParCSRMatrixFirstColDiag(A);
  const int n = hypre_CSRMatrixNumRows(diag);
  std::vector<int> rowlen(n);
  int nnz = 0;
  for (int i = 0; i < n; i++)
  {
    rowlen[i] = (di[i + 1] - di[i]) + (oi ? (oi[i + 1] - oi[i]) : 0);
    nnz += rowlen[i];
  }
  std::vector<HYPRE_BigInt> cols(nnz);
  std::vector<double> vals(nnz);
  for (int i = 0, k = 0; i < n; i++)
  {
    for (int p = di[i]; p < di[i + 1]; p++, k++)
    {
      cols[k] = first_col + dj[p];
      vals[k] = da[p];
    }
    for (int p = (oi ? oi[i] : 0); p < (oi ? oi[i + 1] : 0); p++, k++)
    {
      cols[k] = cmap[oj[p]];
      vals[k] = oa[p];
    }
  }

  int gsize;
  MPI_Comm_size(group_comm, &gsize);
  int sizes[2] = {n, nnz};
  std::vector<int> all(owner ? 2 * gsize : 0);
  MPI_Gather(sizes, 2, MPI_INT, all.data(), 2, MPI_INT, 0, group_comm);
  std::vector<int> nnz_counts, nnz_displs;
  int nnz_group = 0;
  n_group = 0;
  if (owner)
  {
    counts.resize(gsize);
    displs.resize(gsize);
    nnz_counts.resize(gsize);
    nnz_displs.resize(gsize);
    for (int m = 0; m < gsize; m++)
    {
      counts[m] = all[2 * m];
      displs[m] = n_group;
      n_group += counts[m];
      nnz_counts[m] = all[2 * m + 1];
      nnz_displs[m] = nnz_group;
      nnz_group += nnz_counts[m];
    }
  }
  std::vector<int> g_ptr(owner ? n_group + 1 : 0);
  std::vector<HYPRE_BigInt> g_cols(owner ? nnz_group : 0);
  std::vector<double> g_vals(owner ? nnz_group : 0);
  MPI_Gatherv(rowlen.data(), n, MPI_INT, owner ? g_ptr.data() + 1 : nullptr, counts.data(),
              displs.data(), MPI_INT, 0, group_comm);
  MPI_Gatherv(cols.data(), nnz, HYPRE_MPI_BIG_INT, g_cols.data(), nnz_counts.data(),
              nnz_displs.data(), HYPRE_MPI_BIG_INT, 0, group_comm);
  MPI_Gatherv(vals.data(), nnz, MPI_DOUBLE, g_vals.data(), nnz_counts.data(),
              nnz_displs.data(), MPI_DOUBLE, 0, group_comm);
  if (owner)
  {
    g_ptr[0] = 0;
    for (int i = 0; i < n_group; i++)
    {
      g_ptr[i + 1] += g_ptr[i];
    }
    HYPRE_BigInt part[2] = {first_row, first_row + n_group};
    A_sub = std::make_unique<mfem::HypreParMatrix>(
        sub_comm, n_group, hypre_ParCSRMatrixGlobalNumRows(A),
        hypre_ParCSRMatrixGlobalNumCols(A), g_ptr.data(), g_cols.data(), g_vals.data(),
        part, part);
    amg->SetOperator(*A_sub);
  }
}

void AgglomeratedAmgSolver::Mult(const mfem::Vector &b, mfem::Vector &x) const
{
  mfem::Array<const mfem::Vector *> X_(1);
  mfem::Array<mfem::Vector *> Y_(1);
  X_[0] = &b;
  Y_[0] = &x;
  ArrayMult(X_, Y_);
}

void AgglomeratedAmgSolver::ArrayMult(const mfem::Array<const mfem::Vector *> &X_,
                                      mfem::Array<mfem::Vector *> &Y_) const
{
  if (group_comm == MPI_COMM_NULL)
  {
    amg->ArrayMult(X_, Y_);
    return;
  }

  // Gather the vectors of the group on its owner, apply BoomerAMG there, and scatter the
  // results.
  const int nv = X_.Size(), n = height;
  lbuf.resize(std::size_t(nv) * n);
  for (int k = 0; k < nv; k++)
  {
    const double *xk = X_[k]->HostRead();
    std::copy(xk, xk + n, lbuf.data() + std::size_t(k) * n);
  }
  if (owner)
  {
    const int gsize = static_cast<int>(counts.size());
    vcounts.resize(gsize);
    vdispls.resize(gsize);
    for (int m = 0; m < gsize; m++)
    {
      vcounts[m] = nv * counts[m];
      vdispls[m] = nv * displs[m];
    }
    gbuf.resize(std::size_t(nv) * n_group);
  }
  MPI_Gatherv(lbuf.data(), nv * n, MPI_DOUBLE, gbuf.data(), vcounts.data(), vdispls.data(),
              MPI_DOUBLE, 0, group_comm);
  if (owner)
  {
    if (static_cast<int>(B.size()) != nv)
    {
      B.assign(nv, mfem::Vector(n_group));
      X.assign(nv, mfem::Vector(n_group));
    }
    const int gsize = static_cast<int>(counts.size());
    for (int m = 0; m < gsize; m++)
    {
      for (int k = 0; k < nv; k++)
      {
        const double *src = gbuf.data() + vdispls[m] + std::size_t(k) * counts[m];
        std::copy(src, src + counts[m], B[k].HostWrite() + displs[m]);
      }
    }
    mfem::Array<const mfem::Vector *> Bp(nv);
    mfem::Array<mfem::Vector *> Xp(nv);
    for (int k = 0; k < nv; k++)
    {
      Bp[k] = &B[k];
      Xp[k] = &X[k];
    }
    amg->ArrayMult(Bp, Xp);
    for (int m = 0; m < gsize; m++)
    {
      for (int k = 0; k < nv; k++)
      {
        const double *src = X[k].HostRead() + displs[m];
        std::copy(src, src + counts[m],
                  gbuf.data() + vdispls[m] + std::size_t(k) * counts[m]);
      }
    }
  }
  MPI_Scatterv(gbuf.data(), vcounts.data(), vdispls.data(), MPI_DOUBLE, lbuf.data(), nv * n,
               MPI_DOUBLE, 0, group_comm);
  for (int k = 0; k < nv; k++)
  {
    double *yk = Y_[k]->HostWrite();
    std::copy(lbuf.data() + std::size_t(k) * n, lbuf.data() + std::size_t(k + 1) * n, yk);
  }
}

}  // namespace palace
