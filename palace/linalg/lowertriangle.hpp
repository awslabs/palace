// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_LOWER_TRIANGLE_HPP
#define PALACE_LINALG_LOWER_TRIANGLE_HPP

#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <optional>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "utils/communication.hpp"

namespace palace
{

class BlockCyclicGrid;

// Lower-triangle COO pattern (1-based global indices, one entry per position, columns
// ascending in each row) of the local rows of the union of the given symmetric matrices
// (same row distribution; null ones skipped). The entries of each matrix in pattern order
// are returned in vals (empty for a null one), and the first pattern entry of each local
// row in row_ptr (n_loc + 1).
void LowerTrianglePattern(const std::vector<const mfem::HypreParMatrix *> &A,
                          std::vector<int> &irn, std::vector<int> &jcn,
                          std::vector<std::vector<double>> &vals,
                          std::vector<int> &row_ptr);

// The values on their owners of the local true DOFs of 1-based global columns: v[q] =
// value[cols[q] - 1 - tstart] of the rank owning column cols[q]. Collective.
std::vector<HYPRE_BigInt> OwnerValues(MPI_Comm comm, HYPRE_BigInt tstart,
                                      const std::vector<HYPRE_BigInt> &value,
                                      const std::vector<int> &cols);

// val += a X on a pattern from LowerTrianglePattern, for a matrix X with entries inside the
// pattern (or zero).
void AddToPattern(const mfem::HypreParMatrix &X, double a, const std::vector<int> &row_ptr,
                  const std::vector<int> &jcn, std::vector<double> &val);
void AddToPattern(const mfem::HypreParMatrix &X, std::complex<double> a,
                  const std::vector<int> &row_ptr, const std::vector<int> &jcn,
                  std::vector<std::complex<double>> &val);

// The rows and columns of a symmetric operator of local true DOFs it keeps (the others
// pinned), numbered by rank (the system): the lower-triangle pattern of the union of its
// parts (same row distribution; null ones skipped) on the kept DOFs, as COO entries in
// system indices (1-based), with the entries of each part on it, so that the system's
// values are a combination of its parts. Collective.
class SideSystem
{
public:
  SideSystem(const std::vector<const mfem::HypreParMatrix *> &parts,
             const std::vector<char> &keep);

  // The system indices (0-based) of global true DOFs (replicated, in their order; -1 for
  // one not kept), each rank mapping those it owns. Collective.
  std::vector<HYPRE_BigInt> Indices(const std::vector<HYPRE_BigInt> &tdofs) const;

  // The system index (0-based) of a local true DOF (-1 if not kept).
  HYPRE_BigInt Index(int i) const { return index[i]; }

  // Σ_p coef[p] parts[p] on the pattern (null parts skipped).
  template <typename T>
  std::vector<T> Values(const std::vector<T> &coef) const;

  // val += a X on the entries of the system, for a matrix X of the rows of the parts with
  // entries inside the pattern of their union (or zero): a part with new values.
  void AddPart(const mfem::HypreParMatrix &X, double a, std::vector<double> &val) const;
  void AddPart(const mfem::HypreParMatrix &X, std::complex<double> a,
               std::vector<std::complex<double>> &val) const;

  // The local true DOF of each local row of the system, and the global size of the system.
  std::vector<int> rows;
  HYPRE_BigInt n_glob = 0;
  // The pattern, its entries in system indices, and the entries of each part on it.
  std::vector<int> irn, jcn;
  std::vector<std::vector<double>> parts;

private:
  MPI_Comm comm;
  HYPRE_BigInt tstart = 0;
  std::vector<HYPRE_BigInt> index;  // the system index of each local true DOF (-1: pinned)
  // The pattern of the union of the parts on the local true DOFs (see LowerTrianglePattern)
  // and the place in it of each entry of the system.
  std::vector<int> row_ptr, tdof_jcn, kept;

  template <typename T>
  void AddPartT(const mfem::HypreParMatrix &X, T a, std::vector<T> &val) const;
};

// The lower triangle of a symmetric n x n matrix by columns, as the records of a
// substructuring model hold it (column b holds the rows a >= b): its number of entries, and
// the first entry of column b.
constexpr long long TriangleSize(long long n)
{
  return n * (n + 1) / 2;
}
constexpr long long TriangleColumnStart(long long n, long long b)
{
  return b * n - b * (b - 1) / 2;
}

// The row a and column b of entry e of the triangle of an n x n matrix.
std::array<long long, 2> TriangleEntry(long long n, long long e);

// The share [e0, e1) of this process of the entries of the triangle of an n x n matrix, an
// equal one of the processes of comm, and the sizes of the shares of all of them.
std::array<long long, 2> TriangleShare(long long n, MPI_Comm comm);
std::vector<long long> TriangleShareSizes(long long n, MPI_Comm comm);

// The most entries of a triangle that a process handles at a time when it moves them.
inline constexpr long long kTriangleChunk = 1LL << 18;

// Entries (g, h, v) to the processes holding them, owner(g, h), which add v at index(g,
// h) of y: this process gives its entries in rounds, produce(round, add) calling add(g,
// h, v) for those of a round, as many rounds as the process with the most. Collective.
template <typename T, typename Produce>
void SendEntries(MPI_Comm comm, long long rounds, Produce &&produce,
                 const std::function<int(int, int)> &owner,
                 const std::function<std::size_t(int, int)> &index, std::vector<T> &y)
{
  const int nranks = Mpi::Size(comm);
  Mpi::GlobalMax(1, &rounds, comm);
  const auto type = mpi::DataType<T>();
  std::vector<T> svals, rvals;
  std::vector<std::vector<int>> idx(nranks);
  std::vector<std::vector<T>> vals(nranks);
  std::vector<int> sidx, ridx, scnt(nranks), rcnt(nranks), sdsp(nranks), rdsp(nranks);
  auto add = [&](int g, int h, T v)
  {
    const int q = owner(g, h);
    idx[q].push_back(g);
    idx[q].push_back(h);
    vals[q].push_back(v);
  };
  for (long long round = 0; round < rounds; round++)
  {
    for (int q = 0; q < nranks; q++)
    {
      idx[q].clear();
      vals[q].clear();
    }
    produce(round, add);
    for (int q = 0; q < nranks; q++)
    {
      scnt[q] = static_cast<int>(vals[q].size());
    }
    MPI_Alltoall(scnt.data(), 1, MPI_INT, rcnt.data(), 1, MPI_INT, comm);
    sdsp[0] = rdsp[0] = 0;
    for (int q = 1; q < nranks; q++)
    {
      sdsp[q] = sdsp[q - 1] + scnt[q - 1];
      rdsp[q] = rdsp[q - 1] + rcnt[q - 1];
    }
    svals.clear();
    sidx.clear();
    for (int q = 0; q < nranks; q++)
    {
      svals.insert(svals.end(), vals[q].begin(), vals[q].end());
      sidx.insert(sidx.end(), idx[q].begin(), idx[q].end());
    }
    const int nrecv = rdsp[nranks - 1] + rcnt[nranks - 1];
    rvals.resize(nrecv);
    ridx.resize(2 * static_cast<std::size_t>(nrecv));
    MPI_Alltoallv(svals.data(), scnt.data(), sdsp.data(), type, rvals.data(), rcnt.data(),
                  rdsp.data(), type, comm);
    for (int q = 0; q < nranks; q++)
    {
      scnt[q] *= 2;
      sdsp[q] *= 2;
      rcnt[q] *= 2;
      rdsp[q] *= 2;
    }
    MPI_Alltoallv(sidx.data(), scnt.data(), sdsp.data(), MPI_INT, ridx.data(), rcnt.data(),
                  rdsp.data(), MPI_INT, comm);
    for (int k = 0; k < nrecv; k++)
    {
      y[index(ridx[2 * k], ridx[2 * k + 1])] += rvals[k];
    }
  }
}

// The triangle of an n x n matrix, each process of comm holding its share of it
// (TriangleShare), added onto a target layout through a map of its DOFs: read(e, m, x)
// fills x with the m entries from e of the share of this process, at most kTriangleChunk at
// a time, and each entry S_ab adds c_ga c_hb S_ab to the entries (g, h) and, for a > b,
// (h, g) of the target, for the (g, c_ga) of to[a] and the (h, c_hb) of to[b] (with to
// empty, g = a and h = b with coefficients 1). The process owner(g, h) holds the target
// entry (g, h), at index(g, h) of its local part y. Collective.
template <typename T>
void RedistributeTriangle(MPI_Comm comm, long long n,
                          const std::function<void(long long, long long, T *)> &read,
                          const std::vector<std::vector<std::pair<int, double>>> &to,
                          const std::function<int(int, int)> &owner,
                          const std::function<std::size_t(int, int)> &index,
                          std::vector<T> &y);

// To rank 0: the values x of every process (size[q] of process q) in rank order, which
// write(x, n) takes n at a time at x on rank 0, in chunks of at most chunk values, so that
// it holds one chunk of another process's at a time. It receives them all even if writing
// fails, and the other processes only send theirs. Collective.
template <typename T>
void ToRoot(MPI_Comm comm, const std::vector<T> &x, const std::vector<long long> &size,
            std::size_t chunk, const std::function<void(const T *, std::size_t)> &write);

// The share of this process (TriangleShare) of the lower triangle of a symmetric matrix on
// a grid, or of its leading n x n block (n >= 0), from the local parts of the processes in
// it (the entries above the diagonal ignored). Collective.
template <typename T>
std::vector<T> ShareFromGrid(const BlockCyclicGrid &grid, const std::vector<T> &local,
                             long long n = -1);

// ‖S‖₂ of a symmetric n x n matrix, real or complex, given by the share of each process of
// its lower triangle (TriangleShare), from below by power iteration, which stops when a
// step changes it by less than 10^-3 of it. Collective.
double TriangleNorm(MPI_Comm comm, long long n, const std::vector<double> &share);
double TriangleNorm(MPI_Comm comm, long long n,
                    const std::vector<std::complex<double>> &share);

// The imaginary part of a complex symmetric n x n matrix S, given by the share of each
// process of its lower triangle (TriangleShare), when it is of low rank: Im S = U
// diag(lambda) U^T, its eigenvalues above tol norm kept (norm = ‖S‖₂, TriangleNorm) and a
// probe of the rest within 10 tol norm, from a randomized range of Im S (Halko, Martinsson
// and Tropp, 2011). lambda on every process, U (n x r, column-major, orthonormal columns)
// on rank 0. Absent when its rank to that tolerance exceeds max_rank. Collective.
struct LowRankPart
{
  std::vector<double> lambda, U;
  int Rank() const { return static_cast<int>(lambda.size()); }
};
std::optional<LowRankPart>
LowRankImaginaryPart(MPI_Comm comm, long long n,
                     const std::vector<std::complex<double>> &share, double norm,
                     double tol, int max_rank);

}  // namespace palace

#endif  // PALACE_LINALG_LOWER_TRIANGLE_HPP
