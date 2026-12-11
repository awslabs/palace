// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_DENSE_LDLT_HPP
#define PALACE_LINALG_DENSE_LDLT_HPP

#include <functional>
#include <vector>
#include "linalg/blockcyclic.hpp"

namespace palace
{

// The time a process takes in the stages of the elimination of a front (see
// EliminateFront): the factorizations of the separator's blocks, with the solves of the
// rows below them; the exchanges of the blocks' factors along the process rows and of
// their products along the process columns; and the updates with them of each panel's
// columns after each block and of the rest of the front after each panel.
struct FrontSeconds
{
  double blocks = 0.0, exchanges = 0.0, panels = 0.0, rest = 0.0;
};

// What the elimination of all the rows of a matrix keeps for the solves with its factors
// (see EliminateFront), by row, on every process of the grid: D's diagonal and subdiagonal,
// and the row that each row was interchanged with.
template <typename T>
struct LdltFactors
{
  std::vector<T> d, e;
  std::vector<int> partner;
};

// The dense elimination of the first nv rows and columns of a symmetric front [V, B] on a
// grid (F, the local part of this process, of which the lower triangle is referenced):
// F_VV = P L D L^T P^T, D block diagonal of 1 x 1 and 2 x 2 blocks, by blocks of the grid's
// block size, each pivoting within itself (LAPACK's ?sytrf_rk, by rook pivoting), so that
// its interchanges and its solves stay on its process column, and by panels of
// kPanelBlocks blocks. Each block's process column solves the rows below the block with
// its factors, which leaves L21 = A21 P L^-T D^-1 there, and sends L21 and D along each
// process row, once, so that every process holds the panel's L21 on its rows. The panel's
// columns after the block are updated by their process column, with L21 D on their rows
// from the process row that holds them. Then, with L21 D on the rows of its columns,
// gathered along its process column, each process updates its part of the lower triangle
// of the rest of the front by its own products, as SUMMA does, each panel sent once. That
// leaves F_BB - F_BV F_VV^-1 F_VB, the Schur complement on B, in the lower triangle of the
// trailing block. Returns the flops of the elimination, with the time of its stages on
// this process if asked for. With kept, each block's interchanges are also applied to its
// rows of the columns before it, so that the lower triangle of F_VV holds L, for solves
// with the rest of the factors in kept. Collective on the grid's communicator.
// Instrumentation (a throwaway build): called after each panel's factorization, on the
// processes of the grid, with the panel's L21 on this process's rows from the panel's first
// row (A, ma rows from the local row r0, column-major), its D, and the process column.
template <typename T>
using PanelHook = std::function<void(int c0, int c1, const T *A, int r0, int ma, const T *d,
                                     const T *e, MPI_Comm column, int mycol)>;

template <typename T>
double EliminateFront(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                      FrontSeconds *seconds = nullptr, LdltFactors<T> *kept = nullptr,
                      const PanelHook<T> *hook = nullptr);

// The multiply-adds of the elimination of a front of a separator of nv rows and a boundary
// of nb (see EliminateFront): for each panel of the separator, the factorization of each of
// its blocks, the solve of the rows below with it and the update of the panel's columns
// after it on and below their diagonal; then the update of the lower triangle of the rest
// of the front.
long double FrontMadds(int nv, int nb, int mb);

//
// The LDL^T factorization of a dense symmetric matrix (real, or complex symmetric) on a
// BlockCyclicGrid, in place, by EliminateFront: pivoting within the blocks of the grid's
// block size, so that it takes half the flops of LU with partial pivoting and none of its
// interchanges across the grid; and solves with it, by ScaLAPACK's triangular solves (or
// LAPACK's, on a grid of one process). Collective on the communicator of the grid.
//
template <typename T>
class DenseLdltFactorization
{
public:
  explicit DenseLdltFactorization(const BlockCyclicGrid &grid);
  DenseLdltFactorization(const DenseLdltFactorization &) = delete;
  DenseLdltFactorization &operator=(const DenseLdltFactorization &) = delete;

  // Factor A (the local part of this process, of which the lower triangle is referenced),
  // which then holds the factors: it must outlive the solves.
  void Factor(std::vector<T> &A);

  // Solve for nb right-hand sides on rank 0 (n x nb, column-major), in place.
  void Solve(std::vector<T> &b, int nb) const;

private:
  const BlockCyclicGrid &grid;
  BlacsContext blacs;
  std::vector<T> *factors = nullptr;
  LdltFactors<T> kept;
};

}  // namespace palace

#endif  // PALACE_LINALG_DENSE_LDLT_HPP
