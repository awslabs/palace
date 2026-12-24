// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_DENSE_LDLT_HPP
#define PALACE_LINALG_DENSE_LDLT_HPP

#include <array>
#include <cstdint>
#include <vector>
#include "linalg/blockcyclic.hpp"

namespace palace
{

// The time a process takes in the stages of a front's elimination (see EliminateFront): the
// blocks' factorizations with the solves below them, the exchanges of their factors along
// the process rows and of their products along the process columns, and the updates of each
// panel and of the rest of the front.
struct FrontSeconds
{
  double blocks = 0.0, exchanges = 0.0, panels = 0.0, rest = 0.0;
};

// What the elimination of all the rows of a matrix keeps for its solves (see
// EliminateFront), by row on every process of the grid: D's diagonal and subdiagonal, and
// the row each row was interchanged with.
template <typename T>
struct LdltFactors
{
  std::vector<T> d, e;
  std::vector<int> partner;
};

// The dense elimination of the first nv rows and columns of a symmetric front [V, B] on a
// grid (F, the local part, its lower triangle referenced): F_VV = P L D L^T P^T, D of 1 x 1
// and 2 x 2 blocks, by blocks of the grid's block size that each pivot within themselves
// (LAPACK's ?sytrf_rk, rook pivoting), so that the interchanges stay on a process column,
// in panels of kPanelBlocks blocks. Each block's process column solves the rows below it
// and sends L21 and D along the process rows; the panel's columns are updated by their
// process columns, and the rest of the lower triangle by each process's own products, as in
// SUMMA. That leaves the Schur complement F_BB - F_BV F_VV^-1 F_VB in the trailing block.
// Returns the flops, with the stages' times if asked for. With kept, each block's
// interchanges also apply to the columns before it, so that F_VV holds L for the solves.
// Collective on the grid's communicator.
template <typename T>
double EliminateFront(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                      FrontSeconds *seconds = nullptr, LdltFactors<T> *kept = nullptr);

// Solves with the factors an elimination kept (EliminateFront with kept, F holding at least
// the first nv columns), for right-hand sides B of [V, B]: nv + nb rows by nrhs on the
// grid's first process column, by its leading dimension (a buffer of one entry elsewhere).
// FrontForward leaves z = L^-1 P^T B_V in the first nv rows and the condensation B_B - L21
// z in the last nb; FrontBackward, from z and the solution x_B in the last nb rows, leaves
// the solution P L^-T (D^-1 z - L21^T x_B) on V. Collective on the grid's communicator.
template <typename T>
void FrontForward(const BlockCyclicGrid &grid, const std::vector<T> &F, int nv, int nb,
                  const LdltFactors<T> &kept, std::vector<T> &B, int nrhs);
template <typename T>
void FrontBackward(const BlockCyclicGrid &grid, const std::vector<T> &F, int nv, int nb,
                   const LdltFactors<T> &kept, std::vector<T> &B, int nrhs);

// The multiply-adds of the elimination of a front of nv separator and nb boundary rows (see
// EliminateFront).
long double FrontMadds(int nv, int nb, int mb);

// A process's tiles of a front's L21 in block low-rank form (see EliminateFrontBlr):
// compressed, kept dense and dropped (within the threshold of zero), the compressed ones'
// ranks added up, and the entries stored against those of the dense tiles.
struct BlrStats
{
  long long compressed = 0, dense = 0, dropped = 0, rank_sum = 0;
  double stored_entries = 0.0, dense_entries = 0.0;
  // The compressed and dense tiles, and the compressed ones' ranks, by the third of V of
  // their panel.
  std::array<long long, 3> compressed_by = {}, dense_by = {}, rank_by = {};
};

// EliminateFront with each panel's L21 compressed in block low-rank form, the grid's blocks
// the tiles and each block of V a panel. One process of each process row compresses each of
// the row's tiles (CompressTile) within tol of the panel's largest entry, but for the tiles
// of the last nborder rows, which border the system and stay dense; the rest of the front
// is updated a pair of tiles at a time by U_I (S_I D S_J^T) U_J^T. That leaves the Schur
// complement within about tol of the exact one. Returns the flops, with the stages' times
// and the tiles' statistics if asked for. Collective on the grid's communicator.
template <typename T>
double EliminateFrontBlr(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                         int nborder, double tol, FrontSeconds *seconds = nullptr,
                         BlrStats *stats = nullptr);

// A tile A (m x n, column-major, leading dimension lda) compressed to U S, U of r
// orthonormal columns and S r x n, within thr in the spectral norm: a randomized range
// finder (seeded, the same at every run) until the residual is within thr / 2, then the
// singular values of the projection above thr / 2. Returns r (0 for a tile within thr of
// zero), or -1 where r would exceed half of m or n, the tile then kept dense.
template <typename T>
int CompressTile(const T *A, int lda, int m, int n, double thr, std::uint64_t seed,
                 std::vector<T> &U, std::vector<T> &S);

//
// The LDL^T factorization of a dense symmetric matrix (real, or complex symmetric) on a
// BlockCyclicGrid, in place, by EliminateFront: pivoting within blocks, it takes half the
// flops of LU and no interchanges across the grid. Solves by ScaLAPACK's triangular solves
// (LAPACK's on one process). Collective on the grid's communicator.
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
