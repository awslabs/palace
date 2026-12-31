// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "freedof.hpp"

#include <algorithm>
#include <utility>
#include <vector>
#include "linalg/rap.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// Whether two lists of essential true dofs (nullptr for no true dofs) are the same.
bool SameTrueDofs(const mfem::Array<int> *a, const mfem::Array<int> *b)
{
  if (!a || !b)
  {
    return !a && !b;
  }
  return a->Size() == b->Size() &&
         std::equal(a->HostRead(), a->HostRead() + a->Size(), b->HostRead());
}

// The rows and columns of the local true dofs free_tdofs (in ascending order, with global
// indices from starts[0] and glob_size of them on all processes) of a square matrix whose
// other true dofs are eliminated: the other entries of their rows and columns are zero,
// and their diagonal entry is diag. All entries between free unknowns are kept, in their
// order, also those which are zero. Collective.
std::unique_ptr<mfem::HypreParMatrix> ExtractRowsCols(const mfem::HypreParMatrix &hA,
                                                      const mfem::Array<int> &free_tdofs,
                                                      const HYPRE_BigInt *starts,
                                                      HYPRE_BigInt glob_size, double diag)
{
  // The matrix is read on the host, and the new one is built there (the constructor
  // moves it to the memory location of hypre).
  hA.HostRead();
  auto *A = (hypre_ParCSRMatrix *)const_cast<mfem::HypreParMatrix &>(hA);
  const hypre_CSRMatrix *A_diag = hypre_ParCSRMatrixDiag(A);
  const hypre_CSRMatrix *A_offd = hypre_ParCSRMatrixOffd(A);
  const HYPRE_Int *A_diag_i = hypre_CSRMatrixI(A_diag),
                  *A_diag_j = hypre_CSRMatrixJ(A_diag);
  const HYPRE_Int *A_offd_i = hypre_CSRMatrixI(A_offd),
                  *A_offd_j = hypre_CSRMatrixJ(A_offd);
  const HYPRE_Complex *A_diag_a = hypre_CSRMatrixData(A_diag);
  const HYPRE_Complex *A_offd_a = hypre_CSRMatrixData(A_offd);
  const HYPRE_Int n = hypre_CSRMatrixNumRows(A_diag);
  const HYPRE_Int n_offd = hypre_CSRMatrixNumCols(A_offd);
  const HYPRE_Int n_free = free_tdofs.Size();
  const int *free = free_tdofs.HostRead();

  // New local index of the local columns, or -1 for an eliminated one.
  std::vector<HYPRE_Int> diag_col(n, -1);
  for (HYPRE_Int k = 0; k < n_free; k++)
  {
    diag_col[free[k]] = k;
  }

  // New global index of the off-process columns, from the processes which own them, and
  // column map of those which are kept: it stays in ascending order, since the free
  // unknowns keep their order.
  if (!hypre_ParCSRMatrixCommPkg(A))
  {
    hypre_MatvecCommPkgCreate(A);
  }
  hypre_ParCSRCommPkg *comm_pkg = hypre_ParCSRMatrixCommPkg(A);
  const HYPRE_Int n_send =
      hypre_ParCSRCommPkgSendMapStart(comm_pkg, hypre_ParCSRCommPkgNumSends(comm_pkg));
  std::vector<HYPRE_BigInt> send(n_send), offd_glob_col(n_offd);
  for (HYPRE_Int j = 0; j < n_send; j++)
  {
    const HYPRE_Int k = diag_col[hypre_ParCSRCommPkgSendMapElmt(comm_pkg, j)];
    send[j] = (k < 0) ? -1 : starts[0] + k;
  }
  hypre_ParCSRCommHandleDestroy(
      hypre_ParCSRCommHandleCreate(21, comm_pkg, send.data(), offd_glob_col.data()));
  const auto n_offd_free = static_cast<HYPRE_Int>(
      n_offd - std::count(offd_glob_col.begin(), offd_glob_col.end(), -1));
  HYPRE_BigInt *col_map = hypre_TAlloc(HYPRE_BigInt, n_offd_free, HYPRE_MEMORY_HOST);
  std::vector<HYPRE_Int> offd_col(n_offd, -1);
  for (HYPRE_Int j = 0, k = 0; j < n_offd; j++)
  {
    if (offd_glob_col[j] >= 0)
    {
      col_map[k] = offd_glob_col[j];
      offd_col[j] = k++;
    }
  }

  // The entries which are left out must be those of eliminated unknowns: zeros, and the
  // diagonal entry of the elimination. Otherwise the essential true dofs do not describe
  // the matrix, and the system of the free unknowns is not the one to solve.
  bool eliminated = true;
  for (HYPRE_Int i = 0; i < n; i++)
  {
    if (diag_col[i] >= 0)
    {
      continue;
    }
    HYPRE_Complex d = 0.0;
    for (HYPRE_Int p = A_diag_i[i]; p < A_diag_i[i + 1]; p++)
    {
      if (A_diag_j[p] == i)
      {
        d += A_diag_a[p];
      }
      else
      {
        eliminated = eliminated && (A_diag_a[p] == 0.0);
      }
    }
    eliminated = eliminated && (d == diag);
    for (HYPRE_Int p = A_offd_i[i]; p < A_offd_i[i + 1]; p++)
    {
      eliminated = eliminated && (A_offd_a[p] == 0.0);
    }
  }

  // Count the entries of the rows of the free unknowns, then copy them.
  HYPRE_Int *B_diag_i = hypre_CTAlloc(HYPRE_Int, n_free + 1, HYPRE_MEMORY_HOST);
  HYPRE_Int *B_offd_i = hypre_CTAlloc(HYPRE_Int, n_free + 1, HYPRE_MEMORY_HOST);
  for (HYPRE_Int k = 0; k < n_free; k++)
  {
    const HYPRE_Int i = free[k];
    HYPRE_Int nnz_diag = 0, nnz_offd = 0;
    for (HYPRE_Int p = A_diag_i[i]; p < A_diag_i[i + 1]; p++)
    {
      nnz_diag += (diag_col[A_diag_j[p]] >= 0);
    }
    for (HYPRE_Int p = A_offd_i[i]; p < A_offd_i[i + 1]; p++)
    {
      nnz_offd += (offd_col[A_offd_j[p]] >= 0);
    }
    B_diag_i[k + 1] = B_diag_i[k] + nnz_diag;
    B_offd_i[k + 1] = B_offd_i[k] + nnz_offd;
  }
  HYPRE_Int *B_diag_j = hypre_TAlloc(HYPRE_Int, B_diag_i[n_free], HYPRE_MEMORY_HOST);
  HYPRE_Int *B_offd_j = hypre_TAlloc(HYPRE_Int, B_offd_i[n_free], HYPRE_MEMORY_HOST);
  HYPRE_Complex *B_diag_a =
      hypre_TAlloc(HYPRE_Complex, B_diag_i[n_free], HYPRE_MEMORY_HOST);
  HYPRE_Complex *B_offd_a =
      hypre_TAlloc(HYPRE_Complex, B_offd_i[n_free], HYPRE_MEMORY_HOST);
  for (HYPRE_Int k = 0; k < n_free; k++)
  {
    const HYPRE_Int i = free[k];
    HYPRE_Int q = B_diag_i[k];
    for (HYPRE_Int p = A_diag_i[i]; p < A_diag_i[i + 1]; p++)
    {
      const HYPRE_Int col = diag_col[A_diag_j[p]];
      if (col >= 0)
      {
        B_diag_j[q] = col;
        B_diag_a[q++] = A_diag_a[p];
      }
      else
      {
        eliminated = eliminated && (A_diag_a[p] == 0.0);
      }
    }
    q = B_offd_i[k];
    for (HYPRE_Int p = A_offd_i[i]; p < A_offd_i[i + 1]; p++)
    {
      const HYPRE_Int col = offd_col[A_offd_j[p]];
      if (col >= 0)
      {
        B_offd_j[q] = col;
        B_offd_a[q++] = A_offd_a[p];
      }
      else
      {
        eliminated = eliminated && (A_offd_a[p] == 0.0);
      }
    }
  }
  MFEM_VERIFY(eliminated, "The essential true dofs of an operator are not eliminated from "
                          "its assembled matrix, for the sparse direct solver!");
  hA.HypreRead();

  // The arrays are now owned by the matrix.
  HYPRE_BigInt row_starts[2] = {starts[0], starts[1]};
  return std::make_unique<mfem::HypreParMatrix>(
      hA.GetComm(), glob_size, glob_size, row_starts, row_starts, B_diag_i, B_diag_j,
      B_diag_a, B_offd_i, B_offd_j, B_offd_a, n_offd_free, col_map, true);
}

void GetSubVector(const Vector &x, const mfem::Array<int> &tdofs, Vector &x_sub)
{
  x.GetSubVector(tdofs, x_sub);
}

void GetSubVector(const ComplexVector &x, const mfem::Array<int> &tdofs,
                  ComplexVector &x_sub)
{
  x.Real().GetSubVector(tdofs, x_sub.Real());
  x.Imag().GetSubVector(tdofs, x_sub.Imag());
}

void SetSubVector(Vector &x, const mfem::Array<int> &tdofs, const Vector &x_sub)
{
  x.SetSubVector(tdofs, x_sub);
}

void SetSubVector(ComplexVector &x, const mfem::Array<int> &tdofs,
                  const ComplexVector &x_sub)
{
  x.Real().SetSubVector(tdofs, x_sub.Real());
  x.Imag().SetSubVector(tdofs, x_sub.Imag());
}

}  // namespace

template <OperatorType OperType>
FreeDofSolver<OperType>::FreeDofSolver(MPI_Comm comm,
                                       std::unique_ptr<Solver<OperType>> &&pc, int print)
  : Solver<OperType>(pc->GetInitialGuess()), comm(comm), pc(std::move(pc)), print(print)
{
}

template <OperatorType OperType>
void FreeDofSolver<OperType>::SetInitialGuess(bool guess)
{
  Solver<OperType>::SetInitialGuess(guess);
  pc->SetInitialGuess(guess);
}

template <OperatorType OperType>
void FreeDofSolver<OperType>::SetFreeTrueDofs(const ParOperator *PtAPr,
                                              const ParOperator *PtAPi, bool has_imag)
{
  // A process without essential true dofs does not know the diagonal policy, so the
  // processes agree on the operator.
  const mfem::Array<int> *ess_tdofs = nullptr;
  bool supported = PtAPr && (PtAPi || !has_imag);
  if (supported)
  {
    ess_tdofs = PtAPr->GetEssentialTrueDofs();
    supported = !ess_tdofs || PtAPr->GetDiagonalPolicy() == Operator::DIAG_ONE;
  }
  if (supported && PtAPi)
  {
    const auto *ess_tdofs_i = PtAPi->GetEssentialTrueDofs();
    supported = SameTrueDofs(ess_tdofs, ess_tdofs_i) &&
                (!ess_tdofs_i || PtAPi->GetDiagonalPolicy() == Operator::DIAG_ZERO);
  }
  const int n = supported ? PtAPr->Height() : 0;
  std::vector<char> essential(n, 0);
  if (supported && ess_tdofs)
  {
    const int *ess = ess_tdofs->HostRead();
    for (int k = 0; k < ess_tdofs->Size(); k++)
    {
      essential[ess[k]] = 1;
    }
  }
  const auto n_free = static_cast<int>(std::count(essential.begin(), essential.end(), 0));
  HYPRE_BigInt sizes[3] = {supported ? 0 : 1, n - n_free, n_free};
  Mpi::GlobalSum(3, sizes, comm);
  free_system = (sizes[0] == 0 && sizes[1] > 0 && sizes[2] > 0);
  if (!free_system)
  {
    if (print > 0 && print_glob_size != 0)
    {
      Mpi::Print(comm, " Sparse direct solver for all unknowns of its operator\n");
      print_glob_size = 0;
    }
    free_tdofs.DeleteAll();
    return;
  }
  free_tdofs.SetSize(n_free);
  for (int i = 0, k = 0; i < n; i++)
  {
    if (!essential[i])
    {
      free_tdofs[k++] = i;
    }
  }
  HYPRE_BigInt n_free_big = n_free;
  MPI_Scan(&n_free_big, &free_starts[1], 1, HYPRE_MPI_BIG_INT, MPI_SUM, comm);
  free_starts[0] = free_starts[1] - n_free;
  free_glob_size = sizes[2];
  for (auto *v : {&x_free, &y_free})
  {
    v->SetSize(n_free);
    v->UseDevice(true);
  }
}

template <OperatorType OperType>
std::unique_ptr<mfem::HypreParMatrix>
FreeDofSolver<OperType>::ExtractFreeMatrix(const ParOperator &PtAP, bool real)
{
  // The solver copies the matrix it is given, so the assembled matrix of the operator is
  // not needed any more (as for the sparse direct solvers in MfemWrapperSolver).
  const auto hA = PtAP.StealParallelAssemble();
  auto hA_free =
      ExtractRowsCols(*hA, free_tdofs, free_starts, free_glob_size, real ? 1.0 : 0.0);
  if (real && print > 0 && print_glob_size != free_glob_size)
  {
    const auto glob_size = hA->GetGlobalNumRows();
    Mpi::Print(comm,
               " Sparse direct solver for the {:d} free unknowns of {:d} ({:.1f}% "
               "eliminated), {:d} matrix entries of {:d}\n",
               free_glob_size, glob_size,
               100.0 * static_cast<double>(glob_size - free_glob_size) /
                   static_cast<double>(glob_size),
               hA_free->NNZ(), hA->NNZ());
    print_glob_size = free_glob_size;
  }
  return hA_free;
}

template <>
void FreeDofSolver<Operator>::SetOperator(const Operator &op)
{
  const auto *PtAP = dynamic_cast<const ParOperator *>(&op);
  SetFreeTrueDofs(PtAP, nullptr, false);
  if (free_system)
  {
    const auto A = ExtractFreeMatrix(*PtAP, true);
    pc->SetOperator(*A);
  }
  else
  {
    pc->SetOperator(op);
  }
  this->height = op.Height();
  this->width = op.Width();
}

template <>
void FreeDofSolver<ComplexOperator>::SetOperator(const ComplexOperator &op)
{
  const auto *PtAPr = dynamic_cast<const ParOperator *>(op.Real());
  const auto *PtAPi = dynamic_cast<const ParOperator *>(op.Imag());
  SetFreeTrueDofs(PtAPr, PtAPi, op.Imag() != nullptr);
  if (free_system)
  {
    const auto Ar = ExtractFreeMatrix(*PtAPr, true);
    const auto Ai = PtAPi ? ExtractFreeMatrix(*PtAPi, false) : nullptr;
    pc->SetOperator(ComplexWrapperOperator(Ar.get(), Ai.get()));
  }
  else
  {
    pc->SetOperator(op);
  }
  this->height = op.Height();
  this->width = op.Width();
}

template <OperatorType OperType>
void FreeDofSolver<OperType>::Mult(const VecType &x, VecType &y) const
{
  if (!free_system)
  {
    pc->Mult(x, y);
    return;
  }
  GetSubVector(x, free_tdofs, x_free);
  pc->Mult(x_free, y_free);
  y = x;
  SetSubVector(y, free_tdofs, y_free);
}

template class FreeDofSolver<Operator>;
template class FreeDofSolver<ComplexOperator>;

}  // namespace palace
