// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_BLOCK_CYCLIC_HPP
#define PALACE_LINALG_BLOCK_CYCLIC_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>
#include <mpi.h>

namespace palace
{

//
// The 2D block cyclic distribution of a dense n x n matrix (ScaLAPACK's): blocks of
// mb x mb dealt cyclically over a grid of nprow x npcol processes, the first ranks of a
// communicator, rank p at (p / npcol, p % npcol), which is the layout of MUMPS's
// distributed Schur complement. The local part of a process is column-major, with leading
// dimension LeadingDim().
//
class BlockCyclicGrid
{
public:
  // A grid for an n x n matrix of nproc processes (at most those of comm), as square as
  // their number allows. By default the grid is of all processes, unless the matrix is so
  // small that some would hold less than kMinLocal x kMinLocal entries, which only adds
  // latency. Without ScaLAPACK, the grid is the first process alone.
  BlockCyclicGrid(MPI_Comm comm, int n, int nproc = 0, int mb = 64);

  static constexpr int kMinLocal = 512;

  // The process rows and columns of the grid of an n x n matrix on a communicator of nranks
  // processes, as the constructor chooses them.
  static std::array<int, 2> Shape(int nranks, int n, int nproc = 0);

  MPI_Comm GetComm() const { return comm; }
  int Size() const { return n; }
  int BlockSize() const { return mb; }
  int NumProcessRows() const { return nprow; }
  int NumProcessCols() const { return npcol; }

  // This process: whether it is in the grid, its place there, and its local part.
  bool InGrid() const { return myrow >= 0; }
  int MyRow() const { return myrow; }
  int MyCol() const { return mycol; }
  int LocalRows() const { return mloc; }
  int LocalCols() const { return nloc; }
  int LeadingDim() const { return std::max(1, mloc); }
  std::size_t LocalSize() const
  {
    return InGrid() ? static_cast<std::size_t>(LeadingDim()) * std::max(1, nloc) : 0;
  }

  // The global row and column of a local row and column of this process.
  int GlobalRow(int l) const { return GlobalIndex(l, mb, myrow, nprow); }
  int GlobalCol(int l) const { return GlobalIndex(l, mb, mycol, npcol); }

  // In one dimension of n indices in blocks of b over np processes: the number held by
  // process p (ScaLAPACK's NUMROC), and the global index of its local index l.
  static int LocalCount(int n, int b, int p, int np);
  static int GlobalIndex(int l, int b, int p, int np)
  {
    return ((l / b) * np + p) * b + l % b;
  }

  // The rank of the process at (pr, pc).
  int Rank(int pr, int pc) const { return pr * npcol + pc; }

  // The rank of the process holding entry (g, h), and the index of the entry in its local
  // part (on that process).
  int Owner(int g, int h) const { return Rank((g / mb) % nprow, (h / mb) % npcol); }
  std::size_t LocalIndex(int g, int h) const
  {
    return static_cast<std::size_t>((g / (mb * nprow)) * mb + g % mb) +
           static_cast<std::size_t>(LeadingDim()) * ((h / (mb * npcol)) * mb + h % mb);
  }

  // The local parts of an n x n matrix on rank 0 (column-major, or row-major), which it
  // sends to each process of the grid in turn. Collective.
  template <typename T>
  std::vector<T> ScatterFromRoot(const std::vector<T> &full, bool row_major = false) const;

  // The n x n matrix on rank 0 (column-major; empty on the other processes) from the local
  // parts of the processes of the grid, which it receives in turn. Collective.
  template <typename T>
  std::vector<T> GatherToRoot(const std::vector<T> &local) const;

  // The columns [col0, col0 + ncols) of the n x n matrix on rank 0 (n x ncols,
  // column-major; empty on the other processes) from the local parts of the processes of
  // the grid, which it receives in turn. Collective.
  template <typename T>
  std::vector<T> GatherColumnsToRoot(const std::vector<T> &local, int col0,
                                     int ncols) const;

  // Right-hand sides on rank 0 (n x nb, column-major) to the grid's first process column,
  // its local rows by the leading dimension (a buffer of one entry elsewhere), and back to
  // rank 0. Collective.
  template <typename T>
  std::vector<T> ScatterToFirstColumn(const std::vector<T> &b, int nb) const;
  template <typename T>
  void GatherFromFirstColumn(const std::vector<T> &B, int nb, std::vector<T> &b) const;

  // Adds the columns [col0, col0 + ncols) of an n x n matrix, given by rows, each process's
  // nrows of them from row row0 (nrows x ncols, row-major), to the local part of this
  // process (local), exchanging at most chunk entries per process at a time. Collective.
  void AddFromRows(const std::vector<double> &rows, int row0, int nrows, int col0,
                   int ncols, std::vector<double> &local, int chunk = 1 << 24) const;

private:
  MPI_Comm comm;
  int n, mb, nprow = 1, npcol = 1, myrow = -1, mycol = -1, mloc = 0, nloc = 0;
};

// An entry of a dense matrix on a BlockCyclicGrid (row a, column b), as sent to the process
// that holds it.
template <typename T>
struct GridEntry
{
  int a, b;
  T v;
};

// The trailing block from row and column offset of a symmetric matrix on a grid (F, the
// local part of this process, of which the lower triangle is referenced), to the processes
// of a grid of its size: the local part there, both triangles. from is null on a process
// outside its communicator, whose processes are the first of comm, or a part of them.
// Collective on comm.
template <typename T>
std::vector<T> ReleaseTrailing(MPI_Comm comm, const BlockCyclicGrid *from,
                               const std::vector<T> &F, int offset,
                               const BlockCyclicGrid &to);

// The BLACS context of the process grid of a BlockCyclicGrid while in scope (with
// ScaLAPACK; without it, the grid is one process and there is none). Collective.
class BlacsContext
{
public:
  explicit BlacsContext(const BlockCyclicGrid &grid);
  ~BlacsContext();
  BlacsContext(const BlacsContext &) = delete;
  BlacsContext &operator=(const BlacsContext &) = delete;

  int Context() const { return ctxt; }

private:
  const BlockCyclicGrid &grid;
  int system = -1, ctxt = -1;
};

//
// The factorization of a dense matrix distributed on a BlockCyclicGrid, in place, and
// solves with it: Cholesky's for a real matrix, which must be symmetric positive definite
// (its lower triangle is referenced), and LU with partial pivoting for a complex one;
// ScaLAPACK's, or LAPACK's on a grid of one process. Collective on the communicator of the
// grid.
//
template <typename T>
class BlockCyclicFactorization
{
public:
  explicit BlockCyclicFactorization(const BlockCyclicGrid &grid);
  BlockCyclicFactorization(const BlockCyclicFactorization &) = delete;
  BlockCyclicFactorization &operator=(const BlockCyclicFactorization &) = delete;

  // Factor A (the local part of this process), which then holds the factors: it must
  // outlive the solves.
  void Factor(std::vector<T> &A);

  // Solve for nb right-hand sides on rank 0 (n x nb, column-major), in place.
  void Solve(std::vector<T> &b, int nb) const;

private:
  const BlockCyclicGrid &grid;
  BlacsContext blacs;
  std::array<int, 9> desc{};  // ScaLAPACK descriptor of the factors
  std::vector<int> ipiv;      // the pivots of an LU factorization
  const std::vector<T> *factors = nullptr;
};

// Of a dense real symmetric matrix on a BlockCyclicGrid (the local part A of this process,
// whose lower triangle is referenced and overwritten): whether it is positive definite, by
// a Cholesky factorization, and its least eigenvalue, by ScaLAPACK (or by LAPACK without
// it, the grid being one process). Collective on the communicator of the grid.
bool PositiveDefinite(const BlockCyclicGrid &grid, std::vector<double> &A);
double LeastEigenvalue(const BlockCyclicGrid &grid, std::vector<double> &A);

}  // namespace palace

#endif  // PALACE_LINALG_BLOCK_CYCLIC_HPP
