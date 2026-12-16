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
template <typename T>
double EliminateFront(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                      FrontSeconds *seconds = nullptr, LdltFactors<T> *kept = nullptr);

// The solves of a front's systems with the factors that its elimination kept
// (EliminateFront with kept, F holding at least the first nv columns), for right-hand sides
// B of [V, B]: nv + nb rows by nrhs, on the grid's first process column (its local rows by
// the grid's leading dimension, the nrhs columns one block column), a buffer of at least
// one entry elsewhere. The forward elimination leaves z = L^-1 P^T B_V in their first nv
// rows and B_B - L21 z, their condensation onto B, in their last nb; the back substitution,
// from that z and the solution x_B on B in their last nb rows, leaves the solution on V, P
// L^-T (D^-1 z - L21^T x_B), in their first nv. Collective on the grid's communicator.
template <typename T>
void FrontForward(const BlockCyclicGrid &grid, const std::vector<T> &F, int nv, int nb,
                  const LdltFactors<T> &kept, std::vector<T> &B, int nrhs);
template <typename T>
void FrontBackward(const BlockCyclicGrid &grid, const std::vector<T> &F, int nv, int nb,
                   const LdltFactors<T> &kept, std::vector<T> &B, int nrhs);

// The multiply-adds of the elimination of a front of a separator of nv rows and a boundary
// of nb (see EliminateFront): for each panel of the separator, the factorization of each of
// its blocks, the solve of the rows below with it and the update of the panel's columns
// after it on and below their diagonal; then the update of the lower triangle of the rest
// of the front.
long double FrontMadds(int nv, int nb, int mb);

// The tiles of a front's L21 in block low-rank form (see EliminateFrontBlr), on a process:
// those compressed, kept dense and dropped (within the threshold of zero), the sum of the
// compressed ones' ranks, and the entries stored against those of the dense tiles.
struct BlrStats
{
  long long compressed = 0, dense = 0, dropped = 0, rank_sum = 0;
  double stored_entries = 0.0, dense_entries = 0.0;
  // The compressed and dense tiles, and the compressed ones' ranks, by the third of V of
  // their panel.
  std::array<long long, 3> compressed_by = {}, dense_by = {}, rank_by = {};
};

// The elimination of a front as EliminateFront, with its panels' L21 compressed (block
// low-rank, BLR): the grid's blocks are the tiles and each block of V a panel. A panel's
// block is factored by its process and the rows below it solved by its process column, as
// in EliminateFront (pivoting within the block); its L21 sent dense along each process row;
// each of the row's tiles compressed by one process of the row (CompressTile), within tol
// of the panel's largest entry of L21 outside the last nborder rows of the front (which
// border the system: their tiles stay dense); the compressed tiles shared along the rows
// and gathered along the columns; and the lower triangle of the rest of the front, dense,
// updated a pair of tiles at a time by U_I (S_I D S_J^T) U_J^T. That leaves the Schur
// complement on B, within about tol of the exact one, in the lower triangle of the trailing
// block. Returns the flops, with the time of the stages (the compression as the panels')
// and the tiles' statistics on this process if asked for. Collective on the grid's
// communicator.
template <typename T>
double EliminateFrontBlr(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                         int nborder, double tol, FrontSeconds *seconds = nullptr,
                         BlrStats *stats = nullptr);

// A tile A (m x n, column-major, leading dimension lda) compressed to U S, U m x r with
// orthonormal columns and S r x n, within thr of it in the spectral norm: a randomized
// range finder of blocks of columns (its draws by seed, the same at every run), until the
// residual's Frobenius norm is at most thr / 2, then the singular values above thr / 2 of
// the projection kept. Returns r (0 for a tile within thr of zero), or -1 where r would
// exceed half of m or of n: the tile is then kept dense (U and S empty).
template <typename T>
int CompressTile(const T *A, int lda, int m, int n, double thr, std::uint64_t seed,
                 std::vector<T> &U, std::vector<T> &S);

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
