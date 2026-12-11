// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_DENSE_LDLT_HPP
#define PALACE_LINALG_DENSE_LDLT_HPP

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

// The dense elimination of the first nv rows and columns of a symmetric front [V, B] on a
// grid (F, the local part of this process, of which the lower triangle is referenced):
// F_VV = P L D L^T P^T, D block diagonal of 1 x 1 and 2 x 2 blocks, by blocks of the grid's
// block size, each pivoting within itself (LAPACK's ?sytrf_rk, by rook pivoting), so that
// its interchanges and its solves stay on its process column, and by panels of kPanelBlocks
// blocks. Each block's process column solves the rows below the block with its factors,
// which leaves L21 = A21 P L^-T D^-1 there, and sends L21 and D along each process row,
// once, so that every process holds the panel's L21 on its rows. The panel's columns after
// the block are updated by their process column, with L21 D on their rows from the process
// row that holds them. Then, with L21 D on the rows of its columns, gathered along its
// process column (broadcast by its diagonal process, on a square grid), each process
// updates its part of the lower triangle of the rest of the front by its own products, as
// SUMMA does, each panel sent once. That leaves F_BB - F_BV F_VV^-1 F_VB, the Schur
// complement on B, in the lower triangle of the trailing block. Returns the flops of the
// elimination, with the time of its stages on this process if asked for. Collective on the
// grid's communicator.
template <typename T>
double EliminateFront(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                      FrontSeconds *seconds = nullptr);

// The multiply-adds of the elimination of a front of a separator of nv rows and a boundary
// of nb (see EliminateFront): for each panel of the separator, the factorization of each of
// its blocks, the solve of the rows below with it and the update of the panel's columns
// after it on and below their diagonal; then the update of the lower triangle of the rest
// of the front.
long double FrontMadds(int nv, int nb, int mb);

}  // namespace palace

#endif  // PALACE_LINALG_DENSE_LDLT_HPP
