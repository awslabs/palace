// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "hierarchicalschur.hpp"

#if defined(MFEM_USE_MUMPS)

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <fmt/format.h>
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"

extern "C"
{
  void zsytrf_rk_(const char *, const int *, std::complex<double> *, const int *,
                  std::complex<double> *, int *, std::complex<double> *, const int *,
                  int *);
  void dsytrf_rk_(const char *, const int *, double *, const int *, double *, int *,
                  double *, const int *, int *);
  void ztrsm_(const char *, const char *, const char *, const char *, const int *,
              const int *, const std::complex<double> *, const std::complex<double> *,
              const int *, std::complex<double> *, const int *);
  void dtrsm_(const char *, const char *, const char *, const char *, const int *,
              const int *, const double *, const double *, const int *, double *,
              const int *);
#if defined(PALACE_WITH_SCALAPACK)
  void descinit_(int *, const int *, const int *, const int *, const int *, const int *,
                 const int *, const int *, const int *, int *);
  void pzgemm_(const char *, const char *, const int *, const int *, const int *,
               const std::complex<double> *, const std::complex<double> *, const int *,
               const int *, const int *, const std::complex<double> *, const int *,
               const int *, const int *, const std::complex<double> *,
               std::complex<double> *, const int *, const int *, const int *);
  void pdgemm_(const char *, const char *, const int *, const int *, const int *,
               const double *, const double *, const int *, const int *, const int *,
               const double *, const int *, const int *, const int *, const double *,
               double *, const int *, const int *, const int *);
#else
  void zgemm_(const char *, const char *, const int *, const int *, const int *,
              const std::complex<double> *, const std::complex<double> *, const int *,
              const std::complex<double> *, const int *, const std::complex<double> *,
              std::complex<double> *, const int *);
  void dgemm_(const char *, const char *, const int *, const int *, const int *,
              const double *, const double *, const int *, const double *, const int *,
              const double *, double *, const int *);
#endif
}

namespace palace
{

namespace
{

// Of plain records E grouped by destination process (out[q] for process q, released as
// they are sent): those this process receives, in the order of the processes, and how many
// from each. The counts are of records, of an MPI type of their size, so that more than 2
// GB pass between two processes or to one. Collective.
template <typename E>
std::vector<E> Exchange(MPI_Comm comm, std::vector<std::vector<E>> out,
                        std::vector<int> *count = nullptr)
{
  static_assert(std::is_trivially_copyable_v<E>);
  const int nranks = Mpi::Size(comm);
  constexpr auto int_max = static_cast<std::size_t>(std::numeric_limits<int>::max());
  auto check = [comm](bool fits)
  {
    int big = !fits;
    MPI_Allreduce(MPI_IN_PLACE, &big, 1, MPI_INT, MPI_MAX, comm);
    MFEM_VERIFY(!big, "HierarchicalSchurSolver: more than 2^31 entries to exchange on a "
                      "process!");
  };
  std::size_t ns = 0, nr = 0;
  for (const auto &o : out)
  {
    ns += o.size();
  }
  check(ns <= int_max);
  std::vector<int> scnt(nranks), rcnt(nranks), sdsp(nranks, 0), rdsp(nranks, 0);
  for (int q = 0; q < nranks; q++)
  {
    scnt[q] = static_cast<int>(out[q].size());
  }
  MPI_Alltoall(scnt.data(), 1, MPI_INT, rcnt.data(), 1, MPI_INT, comm);
  for (int q = 0; q < nranks; q++)
  {
    nr += static_cast<std::size_t>(rcnt[q]);
  }
  check(nr <= int_max);
  for (int q = 1; q < nranks; q++)
  {
    sdsp[q] = sdsp[q - 1] + scnt[q - 1];
    rdsp[q] = rdsp[q - 1] + rcnt[q - 1];
  }
  // The records to send, the buckets released as they are copied, then those to receive.
  std::vector<E> sbuf;
  sbuf.reserve(ns);
  for (auto &o : out)
  {
    sbuf.insert(sbuf.end(), o.begin(), o.end());
    std::vector<E>().swap(o);
  }
  std::vector<E> in(nr);
  MPI_Datatype type;
  MPI_Type_contiguous(static_cast<int>(sizeof(E)), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  MPI_Alltoallv(sbuf.data(), scnt.data(), sdsp.data(), type, in.data(), rcnt.data(),
                rdsp.data(), type, comm);
  MPI_Type_free(&type);
  if (count)
  {
    *count = std::move(rcnt);
  }
  return in;
}

// The failure of a LAPACK or ScaLAPACK call on any process: an illegal argument (info < 0)
// before a singular pivot block (info > 0). Collective.
int Failure(int info, MPI_Comm comm)
{
  int codes[2] = {-std::min(info, 0), std::max(info, 0)};
  Mpi::GlobalMax(2, codes, comm);
  return (codes[0] > 0) ? -codes[0] : codes[1];
}

// An entry of a dense matrix on a grid, sent to the process that holds it.
template <typename T>
struct GridEntry
{
  int a, b;
  T v;
};

// The wall time, once the processes of comm have reached it.
double Wall(MPI_Comm comm)
{
  MPI_Barrier(comm);
  return MPI_Wtime();
}

// The blocks of the grid's block size to a panel of the elimination of a front (see
// EliminateFront): of 1,024 columns by default, whose updates of the rest of the front were
// faster than those of 256 or 512 on the QPU's fronts.
constexpr int kPanelBlocks = 16;

// The width of the column blocks of the update of the lower triangle of the rest of a front
// of n rows (a multiple of the block size, about a sixteenth of the rest; see
// EliminateFront).
int UpdateWidth(int n, int mb)
{
  return std::max(mb, (n / 16 + mb - 1) / mb * mb);
}

// The multiply-adds of the elimination of a front of a separator of nv rows and a boundary
// of nb (see EliminateFront): for each panel of the separator, the factorization of each of
// its blocks, the solve of the rows below with it and the update of the panel's columns
// after it; then the update of the lower triangle of the rest of the front, by column
// blocks.
long double FrontMadds(int nv, int nb, int mb)
{
  const int n = nv + nb, pw = kPanelBlocks * mb;
  long double madds = 0.0L;
  for (int c0 = 0; c0 < nv; c0 += pw)
  {
    const int c1 = std::min(c0 + pw, nv);
    for (int k0 = c0; k0 < c1; k0 += mb)
    {
      const long double kb = std::min(mb, c1 - k0), rows = n - k0 - kb;
      madds += kb * kb * kb / 6.0L + rows * kb * kb / 2.0L + rows * (c1 - k0 - kb) * kb;
    }
    const int w = UpdateWidth(n - c1, mb);
    for (int j0 = c1; j0 < n; j0 += w)
    {
      madds += static_cast<long double>(n - j0) * std::min(w, n - j0) * (c1 - c0);
    }
  }
  return madds;
}

// Shares of n processes in proportion to the (positive) weights, at least one each: the
// largest remainders rounded up, then the shares most above their part reduced, to add up
// to n.
std::vector<int> Proportional(const std::vector<long double> &w, int n)
{
  const int k = static_cast<int>(w.size());
  MFEM_VERIFY(k <= n, "HierarchicalSchurSolver: more fronts at a depth than processes!");
  long double total = 0.0L;
  for (const auto x : w)
  {
    total += x;
  }
  std::vector<long double> part(k);
  std::vector<int> share(k);
  int used = 0;
  for (int i = 0; i < k; i++)
  {
    part[i] = n * w[i] / total;
    share[i] = std::max(1, static_cast<int>(part[i]));
    used += share[i];
  }
  for (; used < n; used++)
  {
    int best = 0;
    for (int i = 1; i < k; i++)
    {
      best = (part[i] - share[i] > part[best] - share[best]) ? i : best;
    }
    share[best]++;
  }
  for (; used > n; used--)
  {
    int best = -1;
    for (int i = 0; i < k; i++)
    {
      if (share[i] > 1 && (best < 0 || share[i] - part[i] > share[best] - part[best]))
      {
        best = i;
      }
    }
    share[best]--;
  }
  return share;
}

// x <- x D^-1 for the columns of an m x k block x (leading dimension ldx), with D symmetric
// block diagonal, of 1 x 1 blocks and 2 x 2 ones: its diagonal that of a k x k block d (of
// leading dimension ld), and its subdiagonal e (e[j] nonzero for a 2 x 2 block at j and
// j + 1, as LAPACK's ?sytrf_rk gives it).
template <typename T>
void SolveDiagonal(const T *d, int ld, const T *e, int k, T *x, int ldx, int m)
{
  for (int j = 0; j < k; j++)
  {
    const T d11 = d[static_cast<std::size_t>(j) * ld + j];
    T *x1 = x + static_cast<std::size_t>(j) * ldx;
    if (e[j] != T(0.0))
    {
      const T d21 = e[j], d22 = d[static_cast<std::size_t>(j + 1) * ld + j + 1];
      const T det = d11 * d22 - d21 * d21;
      T *x2 = x1 + ldx;
      for (int q = 0; q < m; q++)
      {
        const T y1 = (d22 * x1[q] - d21 * x2[q]) / det;
        x2[q] = (d11 * x2[q] - d21 * x1[q]) / det;
        x1[q] = y1;
      }
      j++;
    }
    else
    {
      for (int q = 0; q < m; q++)
      {
        x1[q] /= d11;
      }
    }
  }
}

// Shares of n processes in proportion to the (positive) weights, each at least its floor
// (the floors adding up to n at most): those which Proportional gives below their floors
// set at them, and the others shared again, until none is.
std::vector<int> ProportionalWithFloors(const std::vector<long double> &w,
                                        const std::vector<int> &floors, int n)
{
  const std::size_t k = w.size();
  std::vector<int> share(k, 0);
  std::vector<char> fixed(k, 0);
  while (true)
  {
    int left = n;
    std::vector<std::size_t> free;
    std::vector<long double> wf;
    for (std::size_t i = 0; i < k; i++)
    {
      if (fixed[i])
      {
        left -= floors[i];
      }
      else
      {
        free.push_back(i);
        wf.push_back(w[i]);
      }
    }
    if (free.empty())
    {
      return share;
    }
    const auto s = Proportional(wf, left);
    bool below = false;
    for (std::size_t j = 0; j < free.size(); j++)
    {
      if (s[j] < floors[free[j]])
      {
        fixed[free[j]] = 1;
        share[free[j]] = floors[free[j]];
        below = true;
      }
    }
    if (!below)
    {
      for (std::size_t j = 0; j < free.size(); j++)
      {
        share[free[j]] = s[j];
      }
      return share;
    }
  }
}

// The dense elimination of the first nv rows and columns of a symmetric front [V, B] on a
// grid (F, the local part of this process, of which the lower triangle is referenced):
// F_VV = P L D L^T P^T, D block diagonal of 1 x 1 and 2 x 2 blocks, by blocks of the grid's
// block size, each pivoting within itself (LAPACK's ?sytrf_rk, by rook pivoting), so that
// its interchanges and its solves stay on its process column. Each block's solve leaves
// W = A21 P L^-T and L21 = W D^-1 for the rows below, which update the panel's columns
// after it; each panel of kPanelBlocks blocks then updates the lower triangle of the rest
// of the front at once. That leaves F_BB - F_BV F_VV^-1 F_VB, the Schur complement on B, in
// the lower triangle of the trailing block. Returns the flops of the elimination.
// Collective on the grid's communicator.
template <typename T>
double EliminateFront(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb)
{
  constexpr bool real = std::is_same_v<T, double>;
  const int n = nv + nb, mb = grid.BlockSize(), pw = kPanelBlocks * mb,
            ld = grid.LeadingDim();
  const int nprow = grid.NumProcessRows(), npcol = grid.NumProcessCols(),
            myrow = grid.MyRow(), mycol = grid.MyCol();
  const T one(1.0), minus(-1.0);
  int info = 0;
  // The processes of each process column, by their process rows, which receive the factors
  // of its blocks.
  MPI_Comm column;
  MPI_Comm_split(grid.GetComm(), grid.InGrid() ? mycol : MPI_UNDEFINED, myrow, &column);
#if defined(PALACE_WITH_SCALAPACK)
  BlacsContext blacs(grid);
  const int izero = 0, ctxt = blacs.Context();
  std::array<int, 9> desc{}, wdesc{};
  if (grid.InGrid())
  {
    descinit_(desc.data(), &n, &n, &mb, &mb, &izero, &izero, &ctxt, &ld, &info);
  }
#endif
  if (nv > 0 && grid.InGrid() && info == 0)
  {
    // The panel's W (the front's rows, the panel's columns, laid out as those of the
    // front); a block's factors (L and D, D's subdiagonal) and its interchanges, with its
    // status.
    std::vector<T> W, factors(static_cast<std::size_t>(mb) * mb + mb),
        work(static_cast<std::size_t>(mb) * 64);
    std::vector<int> pivots(mb + 1);
    const int lwork = static_cast<int>(work.size());
    // C (rows and columns from ic, jc of the front) -= A W^T: A an m x k block of the front
    // from (ia, ja) and W's k columns from jw, of its n columns from iw.
    auto update = [&](int m, int nc, int k, int ia, int ja, int iw, int jw, int ic, int jc)
    {
#if defined(PALACE_WITH_SCALAPACK)
      const int ia1 = ia + 1, ja1 = ja + 1, iw1 = iw + 1, jw1 = jw + 1, ic1 = ic + 1,
                jc1 = jc + 1;
      if constexpr (real)
      {
        pdgemm_("N", "T", &m, &nc, &k, &minus, F.data(), &ia1, &ja1, desc.data(), W.data(),
                &iw1, &jw1, wdesc.data(), &one, F.data(), &ic1, &jc1, desc.data());
      }
      else
      {
        pzgemm_("N", "T", &m, &nc, &k, &minus, F.data(), &ia1, &ja1, desc.data(), W.data(),
                &iw1, &jw1, wdesc.data(), &one, F.data(), &ic1, &jc1, desc.data());
      }
#else
      const T *a = F.data() + ia + static_cast<std::size_t>(ld) * ja,
              *w = W.data() + iw + static_cast<std::size_t>(ld) * jw;
      T *c = F.data() + ic + static_cast<std::size_t>(ld) * jc;
      if constexpr (real)
      {
        dgemm_("N", "T", &m, &nc, &k, &minus, a, &ld, w, &ld, &one, c, &ld);
      }
      else
      {
        zgemm_("N", "T", &m, &nc, &k, &minus, a, &ld, w, &ld, &one, c, &ld);
      }
#endif
    };
    for (int c0 = 0; c0 < nv; c0 += pw)
    {
      const int c1 = std::min(c0 + pw, nv), pcol0 = (c0 / mb) % npcol, width = c1 - c0;
      const int wcols =
          BlockCyclicGrid::LocalCount(width, mb, (mycol - pcol0 + npcol) % npcol, npcol);
      W.assign(static_cast<std::size_t>(ld) * std::max(wcols, 1), T(0.0));
#if defined(PALACE_WITH_SCALAPACK)
      descinit_(wdesc.data(), &n, &width, &mb, &mb, &izero, &pcol0, &ctxt, &ld, &info);
#endif
      for (int k0 = c0; k0 < c1; k0 += mb)
      {
        const int kb = std::min(mb, c1 - k0), k1 = k0 + kb, prow = (k0 / mb) % nprow;
        if (mycol == (k0 / mb) % npcol)
        {
          // The block's factors, from its process to those of its column.
          T *e = factors.data() + static_cast<std::size_t>(kb) * kb;
          if (myrow == prow)
          {
            T *a11 = F.data() + grid.LocalIndex(k0, k0);
            int status = 0;
            if constexpr (real)
            {
              dsytrf_rk_("L", &kb, a11, &ld, e, pivots.data(), work.data(), &lwork,
                         &status);
            }
            else
            {
              zsytrf_rk_("L", &kb, a11, &ld, e, pivots.data(), work.data(), &lwork,
                         &status);
            }
            pivots[kb] = status;
            for (int j = 0; j < kb; j++)
            {
              std::copy_n(a11 + static_cast<std::size_t>(j) * ld, kb,
                          factors.data() + static_cast<std::size_t>(j) * kb);
            }
          }
          MPI_Bcast(factors.data(), static_cast<int>(sizeof(T)) * (kb * kb + kb), MPI_BYTE,
                    prow, column);
          MPI_Bcast(pivots.data(), kb + 1, MPI_INT, prow, column);
          info = (info == 0) ? pivots[kb] : info;
          // This process's rows below the block: its interchanges, W = A21 P L^-T into the
          // panel's W, and L21 = W D^-1 in place.
          const int r1 = BlockCyclicGrid::LocalCount(k1, mb, myrow, nprow),
                    rows = grid.LocalRows() - r1;
          if (rows > 0)
          {
            T *a21 =
                F.data() + r1 + static_cast<std::size_t>(ld) * ((k0 / mb) / npcol) * mb;
            for (int j = 0; j < kb; j++)
            {
              const int q = std::abs(pivots[j]) - 1;
              if (q != j)
              {
                std::swap_ranges(a21 + static_cast<std::size_t>(j) * ld,
                                 a21 + static_cast<std::size_t>(j) * ld + rows,
                                 a21 + static_cast<std::size_t>(q) * ld);
              }
            }
            if constexpr (real)
            {
              dtrsm_("R", "L", "T", "U", &rows, &kb, &one, factors.data(), &kb, a21, &ld);
            }
            else
            {
              ztrsm_("R", "L", "T", "U", &rows, &kb, &one, factors.data(), &kb, a21, &ld);
            }
            T *w = W.data() + r1 +
                   static_cast<std::size_t>(ld) * (((k0 - c0) / mb) / npcol) * mb;
            for (int j = 0; j < kb; j++)
            {
              std::copy_n(a21 + static_cast<std::size_t>(j) * ld, rows,
                          w + static_cast<std::size_t>(j) * ld);
            }
            SolveDiagonal(factors.data(), kb, e, kb, a21, ld, rows);
          }
        }
        // The panel's columns after the block, for its next blocks.
        if (k1 < c1)
        {
          update(n - k1, c1 - k1, kb, k1, k0, k1, k0 - c0, k1, k1);
        }
      }
      // The lower triangle of the rest of the front, by column blocks from the diagonal
      // down.
      const int w = UpdateWidth(n - c1, mb);
      for (int j0 = c1; j0 < n; j0 += w)
      {
        update(n - j0, std::min(w, n - j0), width, j0, c0, j0, 0, j0, j0);
      }
    }
  }
  if (column != MPI_COMM_NULL)
  {
    MPI_Comm_free(&column);
  }
  info = Failure(info, grid.GetComm());
  MFEM_VERIFY(info == 0,
              "HierarchicalSchurSolver: the elimination of a separator failed (info = "
                  << info << ")!");
  return (real ? 2.0 : 8.0) * static_cast<double>(FrontMadds(nv, nb, mb));
}

// The node of a Schur variable (see HierarchicalSchurSolverT::RowInfo), and that of an
// entry among Schur variables, which goes to the root's front.
constexpr int kSchurNode = -2, kRootKept = -3;

// The leaves, and the fronts, are rebalanced when the slowest take a second at least and
// would take a twentieth less (see HierarchicalSchurSolverT::BalancedLeafProcesses and
// BalancedFrontProcesses).
constexpr double kBalanceSeconds = 1.0, kBalanceGain = 0.95;

// An entry sent to the process that holds it, with the node it is assigned to.
struct Routed
{
  HYPRE_BigInt i, j;
  int node;
};

// The union of the rows given by the processes of comm, ascending (replicated).
std::vector<HYPRE_BigInt> Union(MPI_Comm comm, std::vector<HYPRE_BigInt> mine)
{
  std::sort(mine.begin(), mine.end());
  mine.erase(std::unique(mine.begin(), mine.end()), mine.end());
  const int nranks = Mpi::Size(comm);
  int n = static_cast<int>(mine.size());
  std::vector<int> cnt(nranks), dsp(nranks, 0);
  MPI_Allgather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
  for (int q = 1; q < nranks; q++)
  {
    dsp[q] = dsp[q - 1] + cnt[q - 1];
  }
  std::vector<HYPRE_BigInt> all(dsp.back() + cnt.back());
  MPI_Allgatherv(mine.data(), n, HYPRE_MPI_BIG_INT, all.data(), cnt.data(), dsp.data(),
                 HYPRE_MPI_BIG_INT, comm);
  std::sort(all.begin(), all.end());
  all.erase(std::unique(all.begin(), all.end()), all.end());
  return all;
}

// The position of g in sorted rows, or -1.
int Find(const std::vector<HYPRE_BigInt> &rows, HYPRE_BigInt g)
{
  auto it = std::lower_bound(rows.begin(), rows.end(), g);
  return (it != rows.end() && *it == g) ? static_cast<int>(it - rows.begin()) : -1;
}

}  // namespace

template <typename T>
HierarchicalSchurSolverT<T>::HierarchicalSchurSolverT(
    MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc, Coo &&A,
    const std::vector<HYPRE_BigInt> &schur_vars, const NestedDissectionOrder &tree,
    int block)
  : comm(comm), mb(block), nk(static_cast<int>(schur_vars.size())), irn(std::move(A.irn)),
    jcn(std::move(A.jcn)), val(std::move(A.val))
{
  const double t_setup = Wall(comm);
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  MFEM_VERIFY(static_cast<int>(tree.node.size()) == n_loc &&
                  static_cast<int>(tree.leaf.size()) == nranks,
              "HierarchicalSchurSolver: the tree is not of these rows and processes!");
  MFEM_VERIFY(irn.size() == val.size() && jcn.size() == val.size(),
              "HierarchicalSchurSolver: wrong entries!");
  MFEM_VERIFY(nk > 0, "HierarchicalSchurSolver: no Schur variables!");

  // The rows of each process, in rank order.
  row_start.assign(nranks + 1, 0);
  {
    std::vector<int> cnt(nranks);
    MPI_Allgather(&n_loc, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
    for (int q = 0; q < nranks; q++)
    {
      row_start[q + 1] = row_start[q] + cnt[q];
    }
  }
  MFEM_VERIFY(row_start[nranks] == n_glob,
              "HierarchicalSchurSolver: the rows do not add up to the matrix!");
  row0 = row_start[rank];

  // The tree: the leaves, the path of this process from its leaf to the root (the node at
  // each depth), and the deepest leaf. A tree of one node is one leaf, whose Schur
  // complement goes to a front of the Schur variables alone.
  const int nn = static_cast<int>(tree.parent.size());
  std::vector<char> is_leaf(nn, 1);
  for (int v = 1; v < nn; v++)
  {
    is_leaf[tree.parent[v]] = 0;
  }
  num_leaves = static_cast<int>(std::count(is_leaf.begin(), is_leaf.end(), 1));
  const int my_leaf = tree.leaf[rank];
  leaf_depth = tree.depth[my_leaf];
  std::vector<int> path(leaf_depth + 1);
  for (int v = my_leaf; v >= 0; v = tree.parent[v])
  {
    path[tree.depth[v]] = v;
  }
  int max_depth = leaf_depth;
  MPI_Allreduce(MPI_IN_PLACE, &max_depth, 1, MPI_INT, MPI_MAX, comm);
  const int top = (nn > 1) ? 0 : -1;  // the depth of the root's front
  levels = max_depth - top;

  // The leaves, in the order of their first processes, each on the processes of its rows.
  leaf_of.assign(nn, -1);
  for (int q = 0; q < nranks; q++)
  {
    const int v = tree.leaf[q];
    if (leaf_of[v] < 0)
    {
      leaf_of[v] = static_cast<int>(leaf_node.size());
      leaf_node.push_back(v);
      leaf_parent.push_back(tree.parent[v]);
      leaf_depths.push_back(tree.depth[v]);
      leaf_ranks.emplace_back();
    }
    leaf_ranks[leaf_of[v]].push_back(q);
  }
  MFEM_VERIFY(static_cast<int>(leaf_node.size()) == num_leaves,
              "HierarchicalSchurSolver: a leaf without processes!");
  for (const auto &ranks : leaf_ranks)
  {
    leaf_np.push_back(static_cast<int>(ranks.size()));
  }
  home_leaf = work_leaf = leaf_of[my_leaf];
  home_first = leaf_ranks[home_leaf][0];

  // The node of each local row, and the numbering of each leaf's interior by the processes
  // of its rows, in order.
  std::vector<std::pair<HYPRE_BigInt, int>> spos(nk);
  for (int k = 0; k < nk; k++)
  {
    spos[k] = {schur_vars[k], k};
  }
  std::sort(spos.begin(), spos.end());
  auto schur_pos = [&spos](HYPRE_BigInt g)
  {
    auto it = std::lower_bound(spos.begin(), spos.end(), std::make_pair(g, -1));
    return (it != spos.end() && it->first == g) ? it->second : -1;
  };
  row_node.resize(n_loc);
  vpos.assign(n_loc, -1);
  tree_pos = tree.leaf_pos;
  long long nv = 0;
  for (int i = 0; i < n_loc; i++)
  {
    const int v = tree.node[i];
    row_node[i] = (schur_pos(row0 + i) >= 0) ? kSchurNode : std::max(v, 0);
    MFEM_VERIFY(row_node[i] < 0 || (tree.depth[row_node[i]] <= leaf_depth &&
                                    path[tree.depth[row_node[i]]] == row_node[i]),
                "HierarchicalSchurSolver: a row of a node above another leaf!");
    if (row_node[i] == my_leaf)
    {
      vpos[i] = nv++;
    }
  }
  {
    std::vector<long long> cnt(nranks);
    MPI_Allgather(&nv, 1, MPI_LONG_LONG, cnt.data(), 1, MPI_LONG_LONG, comm);
    leaf_rows.assign(leaf_node.size(), 0);
    long long v0 = 0;
    for (int q = 0; q < nranks; q++)
    {
      const int k = leaf_of[tree.leaf[q]];
      v0 = (q == rank) ? leaf_rows[k] : v0;
      leaf_rows[k] += cnt[q];
    }
    for (auto &p : vpos)
    {
      p += (p >= 0) ? v0 : 0;
    }
  }

  // The nodes with a front above the leaf, from the deepest to the root, on their
  // communicators (every process splits at each depth above the deepest leaf).
  for (int d = max_depth - 1; d >= top; d--)
  {
    const bool mine = d < leaf_depth;
    MPI_Comm c = MPI_COMM_NULL;
    if (d >= 0)
    {
      MPI_Comm_split(comm, mine ? path[d] : MPI_UNDEFINED, rank, &c);
    }
    else
    {
      MPI_Comm_dup(comm, &c);
    }
    if (mine)
    {
      Node &node = nodes.emplace_back();
      node.id = (d >= 0) ? path[d] : -1;
      node.depth = d;
      node.comm = c;
      node.ranks.resize(Mpi::Size(c));
      MPI_Allgather(&rank, 1, MPI_INT, node.ranks.data(), 1, MPI_INT, c);
    }
  }
  auto node_at = [&](int d) -> Node *
  { return (d < leaf_depth) ? &nodes[leaf_depth - 1 - d] : nullptr; };

  // The node and leaf position of the rows of other processes in the entries.
  const std::size_t nnz = val.size();
  {
    std::vector<std::vector<HYPRE_BigInt>> req(nranks);
    for (std::size_t e = 0; e < nnz; e++)
    {
      for (HYPRE_BigInt g : {HYPRE_BigInt(irn[e] - 1), HYPRE_BigInt(jcn[e] - 1)})
      {
        const int q = Owner(g);
        if (q != rank)
        {
          req[q].push_back(g);
        }
      }
    }
    for (auto &r : req)
    {
      std::sort(r.begin(), r.end());
      r.erase(std::unique(r.begin(), r.end()), r.end());
    }
    std::vector<int> cnt;
    const auto asked = Exchange(comm, req, &cnt);
    std::vector<std::vector<RowInfo>> reply(nranks);
    std::size_t k = 0;
    for (int q = 0; q < nranks; q++)
    {
      for (int m = 0; m < cnt[q]; m++, k++)
      {
        const auto i = static_cast<std::size_t>(asked[k] - row0);
        reply[q].push_back({row_node[i], vpos[i]});
      }
    }
    const auto info = Exchange(comm, std::move(reply));
    k = 0;
    for (int q = 0; q < nranks; q++)
    {
      for (HYPRE_BigInt g : req[q])
      {
        remote[g] = info[k++];
      }
    }
  }

  // An entry of a row of a leaf's interior goes to the processes of the leaf (see
  // RouteLeaves). Each other entry goes to the node that eliminates the first of its rows,
  // the deeper (one is an ancestor of the other), held by the process of that row; an entry
  // among Schur variables goes to the root's front, held where it is.
  std::vector<Routed> held;
  std::vector<std::vector<Routed>> out(nranks);
  std::vector<std::vector<std::size_t>> out_e(nranks);
  for (std::size_t e = 0; e < nnz; e++)
  {
    const HYPRE_BigInt gi = irn[e] - 1, gj = jcn[e] - 1;
    const RowInfo a = Row(gi), b = Row(gj);
    if (a.pos >= 0 || b.pos >= 0)
    {
      continue;
    }
    int node = kRootKept;
    HYPRE_BigInt gv = gi;
    if (a.node >= 0 && (b.node < 0 || tree.depth[a.node] >= tree.depth[b.node]))
    {
      node = a.node;
    }
    else if (b.node >= 0)
    {
      node = b.node;
      gv = gj;
    }
    const int q = (node == kRootKept) ? rank : Owner(gv);
    if (q == rank)
    {
      held.push_back({gi, gj, node});
      to_held.push_back(e);
    }
    else
    {
      out[q].push_back({gi, gj, node});
      out_e[q].push_back(e);
    }
  }
  send_cnt.resize(nranks);
  for (int q = 0; q < nranks; q++)
  {
    send_cnt[q] = static_cast<int>(out_e[q].size());
    to_send.insert(to_send.end(), out_e[q].begin(), out_e[q].end());
  }
  const auto got = Exchange(comm, std::move(out), &recv_cnt);
  held.insert(held.end(), got.begin(), got.end());
  {
    // The first values of the held entries: this process's own, then those it received.
    std::vector<std::vector<T>> out_v(nranks);
    for (int q = 0; q < nranks; q++)
    {
      for (std::size_t e : out_e[q])
      {
        out_v[q].push_back(val[e]);
      }
    }
    held_val.resize(to_held.size());
    for (std::size_t k = 0; k < to_held.size(); k++)
    {
      held_val[k] = val[to_held[k]];
    }
    const auto got_v = Exchange(comm, std::move(out_v));
    held_val.insert(held_val.end(), got_v.begin(), got_v.end());
  }

  // The held entries of the nodes with a front.
  for (std::size_t k = 0; k < held.size(); k++)
  {
    const int node = held[k].node;
    Node *nd = (node == kRootKept) ? &nodes.back() : nullptr;
    for (std::size_t m = 0; !nd && m < nodes.size(); m++)
    {
      nd = (nodes[m].id == node) ? &nodes[m] : nullptr;
    }
    MFEM_VERIFY(nd, "HierarchicalSchurSolver: an entry of a node off this process's path!");
    nd->held.push_back(k);
  }

  // The leaves' entries to the processes of their rows, and each leaf's boundary there.
  RouteLeaves();
  boundary = work_boundary;

  // The fronts' separators and boundaries, from the deepest node to the root: a node's
  // boundary holds its child's on this path and the rows of its entries, but its own; the
  // root's is the Schur variables, in their order.
  for (int d = max_depth - 1; d >= top; d--)
  {
    Node *nd = node_at(d);
    if (!nd)
    {
      continue;
    }
    {
      std::vector<HYPRE_BigInt> mine;
      for (int i = 0; d >= 0 && i < n_loc; i++)
      {
        if (row_node[i] == nd->id)
        {
          mine.push_back(row0 + i);
        }
      }
      nd->V = Union(nd->comm, std::move(mine));
    }
    // The child on this path: the leaf, or the node below.
    const bool child_leaf = (d + 1 == leaf_depth);
    Node *child = child_leaf ? nullptr : node_at(d + 1);
    if (d == top)
    {
      nd->B = schur_vars;
    }
    else
    {
      std::vector<HYPRE_BigInt> mine;
      const bool first = child_leaf ? rank == home_first : Mpi::Rank(child->comm) == 0;
      if (first)
      {
        const auto &cb = child_leaf ? boundary : child->B;
        mine.insert(mine.end(), cb.begin(), cb.end());
      }
      for (std::size_t k : nd->held)
      {
        mine.push_back(held[k].i);
        mine.push_back(held[k].j);
      }
      auto all = Union(nd->comm, std::move(mine));
      for (HYPRE_BigInt g : all)
      {
        if (Find(nd->V, g) < 0)
        {
          nd->B.push_back(g);
        }
      }
    }
    const int nvd = static_cast<int>(nd->V.size());
    auto front_row = [&](HYPRE_BigInt g)
    {
      const int p = Find(nd->V, g);
      if (p >= 0)
      {
        return p;
      }
      const int b = (d == top) ? schur_pos(g) : Find(nd->B, g);
      MFEM_VERIFY(b >= 0, "HierarchicalSchurSolver: a row not in its node's front!");
      return nvd + b;
    };
    for (std::size_t k : nd->held)
    {
      nd->ij.push_back({front_row(held[k].i), front_row(held[k].j)});
    }
    auto &up = child_leaf ? boundary_up : child->up;
    const auto &cb = child_leaf ? boundary : child->B;
    up.resize(cb.size());
    for (std::size_t k = 0; k < cb.size(); k++)
    {
      up[k] = front_row(cb[k]);
    }
  }
  ns = static_cast<int>(nodes.back().V.size());
  work_up = boundary_up;

  // Where each front lies: every node's sizes, from the first process of its subtree, and
  // the first process of each subtree. The nodes at each depth then share all the processes
  // in proportion to the flops of their fronts, or to their memory where that is the larger
  // share, in contiguous ranges in the order of their subtrees: each level waits for its
  // slowest front, and the leaves below are done by then.
  layout.assign(nn + 1, Layout{});
  std::vector<char> is_front(nn + 1, 0);
  {
    std::vector<int> mine;
    for (const auto &node : nodes)
    {
      if (Mpi::Rank(node.comm) == 0)
      {
        mine.insert(mine.end(), {node.id, node.depth, static_cast<int>(node.V.size()),
                                 static_cast<int>(node.B.size())});
      }
    }
    const int n = static_cast<int>(mine.size());
    std::vector<int> cnt(nranks), dsp(nranks, 0);
    MPI_Allgather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
    for (int q = 1; q < nranks; q++)
    {
      dsp[q] = dsp[q - 1] + cnt[q - 1];
    }
    std::vector<int> all(dsp.back() + cnt.back());
    MPI_Allgatherv(mine.data(), n, MPI_INT, all.data(), cnt.data(), dsp.data(), MPI_INT,
                   comm);
    for (std::size_t k = 0; k < all.size(); k += 4)
    {
      auto &L = layout[all[k] + 1];
      is_front[all[k] + 1] = 1;
      L.depth = all[k + 1];
      L.nv = all[k + 2];
      L.nb = all[k + 3];
      L.parent = (all[k] >= 0) ? tree.parent[all[k]] : -1;
    }
  }
  std::vector<int> first(nn + 1, nranks);
  first[0] = 0;
  for (int q = 0; q < nranks; q++)
  {
    for (int v = tree.leaf[q]; v >= 0; v = tree.parent[v])
    {
      first[v + 1] = std::min(first[v + 1], q);
    }
  }
  std::vector<std::vector<int>> shares;
  for (int d = max_depth - 1; d >= top; d--)
  {
    auto &at = level_nodes.emplace_back();
    for (int v = -1; v < nn; v++)
    {
      if (is_front[v + 1] && layout[v + 1].depth == d)
      {
        at.push_back(v);
      }
    }
    std::sort(at.begin(), at.end(),
              [&first](int a, int b) { return first[a + 1] < first[b + 1]; });
    // Each front's share: the larger of its shares of the level's flops and of its dense
    // memory, so that a front of a small separator and a wide boundary, of few flops, still
    // spreads its memory over its share of the processes.
    std::vector<long double> flops, entries, work;
    long double total_flops = 0.0L, total_entries = 0.0L;
    for (int v : at)
    {
      const auto &L = layout[v + 1];
      flops.push_back(std::max(FrontMadds(L.nv, L.nb, mb), 1.0L));
      entries.push_back(static_cast<long double>(L.nv + L.nb) * (L.nv + L.nb));
      total_flops += flops.back();
      total_entries += entries.back();
    }
    for (std::size_t i = 0; i < at.size(); i++)
    {
      work.push_back(
          std::max(flops[i] / total_flops, entries[i] / std::max(total_entries, 1.0L)));
    }
    shares.push_back(Proportional(work, nranks));
  }
  PlaceFronts(shares);

  // The leaf's partial factorization, at the first values.
  const long peak0 = memory_reporting::GetPeakMemory();
  const double t_leaf = Wall(comm);
  MakeLeaf();
  const long peak1 = memory_reporting::GetPeakMemory();
  leaf_own_seconds = MPI_Wtime() - t_leaf;
  leaf_seconds = Wall(comm) - t_leaf;
  Factor(true);

  // The growth of the peak memory of the processes in the leaves' analyses and first
  // factorizations, and in the first eliminations of the fronts, with the largest front.
  const long peak2 = memory_reporting::GetPeakMemory();
  double grow[4] = {static_cast<double>(peak1 - peak0), static_cast<double>(peak2 - peak1),
                    static_cast<double>(peak2), 0.0},
         grow_max[4] = {}, grow_sum[4] = {};
  for (const auto &fr : fronts)
  {
    grow[3] = std::max(grow[3], static_cast<double>(fr.nv + fr.nb));
  }
  MPI_Reduce(grow, grow_max, 4, MPI_DOUBLE, MPI_MAX, 0, comm);
  MPI_Reduce(grow, grow_sum, 4, MPI_DOUBLE, MPI_SUM, 0, comm);
  using memory_reporting::FormatBytes;
  const int np = Mpi::Size(comm);
  Mpi::Print(
      comm,
      " Hierarchical condensation: {:d} {}, fronts in {:d} level{} of up to {:d} rows, set "
      "up in {:.1f} s; peak memory per rank: leaves +{} max, +{} avg; fronts +{} max, +{} "
      "avg (to {} max, {} avg)\n",
      num_leaves, (num_leaves > 1) ? "leaves" : "leaf", levels, (levels > 1) ? "s" : "",
      static_cast<long long>(grow_max[3]), t_leaf - t_setup, FormatBytes(grow_max[0]),
      FormatBytes(grow_sum[0] / np), FormatBytes(grow_max[1]),
      FormatBytes(grow_sum[1] / np), FormatBytes(grow_max[2]),
      FormatBytes(grow_sum[2] / np));

  // The processes of the leaves from the next factorization on, for the time and memory of
  // their first.
  const int nl = static_cast<int>(leaf_node.size());
  std::vector<double> seconds(nl, 0.0), memory(nl, 0.0);
  seconds[work_leaf] = leaf_own_seconds;
  memory[work_leaf] = static_cast<double>(peak1 - peak0);
  MPI_Allreduce(MPI_IN_PLACE, seconds.data(), nl, MPI_DOUBLE, MPI_MAX, comm);
  MPI_Allreduce(MPI_IN_PLACE, memory.data(), nl, MPI_DOUBLE, MPI_SUM, comm);
  const auto balanced = BalancedLeafProcesses(seconds, leaf_np, memory, nranks);
  if (!balanced.empty())
  {
    double slowest = 0.0, expected = 0.0;
    for (int k = 0; k < nl; k++)
    {
      slowest = std::max(slowest, seconds[k]);
      expected = std::max(expected, seconds[k] * leaf_np[k] / balanced[k]);
    }
    const auto [lo, hi] = std::minmax_element(leaf_np.begin(), leaf_np.end());
    const auto [lo_new, hi_new] = std::minmax_element(balanced.begin(), balanced.end());
    Mpi::Print(comm,
               " Hierarchical condensation: the leaves rebalanced by their first "
               "factorization, on {:d} to {:d} processes each (from {:d} to {:d}), for the "
               "slowest in about {:.1f} s (from {:.1f} s)\n",
               *lo_new, *hi_new, *lo, *hi, expected, slowest);
    RebalanceLeaves(balanced);
  }

  // The processes of the fronts from the next factorization on, for the times of their
  // first eliminations.
  // A front may take a quarter of the highest peak of the ranks on each of its processes:
  // the fronts follow the leaves, whose factors are released by then.
  double peak = static_cast<double>(peak2);
  MPI_Allreduce(MPI_IN_PLACE, &peak, 1, MPI_DOUBLE, MPI_MAX, comm);
  const auto placed = FrontProcesses();
  std::vector<std::vector<double>> bytes(level_nodes.size());
  double slowest = 0.0, expected = 0.0;
  for (std::size_t l = 0; l < level_nodes.size(); l++)
  {
    for (int v : level_nodes[l])
    {
      const auto &L = layout[v + 1];
      bytes[l].push_back(static_cast<double>(sizeof(T)) * (L.nv + L.nb) * (L.nv + L.nb));
    }
  }
  const auto replaced =
      BalancedFrontProcesses(front_seconds, placed, bytes, 0.25 * peak, nranks);
  if (!replaced.empty())
  {
    for (std::size_t l = 0; l < level_nodes.size(); l++)
    {
      double now = 0.0, then = 0.0;
      for (std::size_t i = 0; i < level_nodes[l].size(); i++)
      {
        now = std::max(now, front_seconds[l][i]);
        then = std::max(then, front_seconds[l][i] * placed[l][i] / replaced[l][i]);
      }
      slowest += now;
      expected += then;
    }
    Mpi::Print(comm,
               " Hierarchical condensation: the fronts placed by their first elimination, "
               "for the slowest of each level in about {:.1f} s in all (from {:.1f} s)\n",
               expected, slowest);
    RebalanceFronts(replaced);
  }
}

template <typename T>
HierarchicalSchurSolverT<T>::~HierarchicalSchurSolverT()
{
  leaf.reset();
  leaf_grid.reset();
  if (leaf_comm != MPI_COMM_NULL)
  {
    MPI_Comm_free(&leaf_comm);
  }
  for (auto &node : nodes)
  {
    if (node.comm != MPI_COMM_NULL)
    {
      MPI_Comm_free(&node.comm);
    }
  }
  for (auto &fr : fronts)
  {
    fr.grid.reset();
    if (fr.comm != MPI_COMM_NULL)
    {
      MPI_Comm_free(&fr.comm);
    }
  }
}

template <typename T>
void HierarchicalSchurSolverT<T>::Factor(bool first)
{
  const int nranks = Mpi::Size(comm);
  double t = Wall(comm), t_leaf = first ? leaf_seconds : 0.0, t_exchange = 0.0,
         t_own = first ? leaf_own_seconds : 0.0;
  const double t_start = t;
  if (!first)
  {
    // The new values to the processes that hold them, along the paths of the first
    // factorization.
    std::vector<std::vector<T>> out(nranks);
    std::size_t k = 0;
    for (int q = 0; q < nranks; q++)
    {
      for (int m = 0; m < send_cnt[q]; m++, k++)
      {
        out[q].push_back(val[to_send[k]]);
      }
    }
    for (std::size_t m = 0; m < to_held.size(); m++)
    {
      held_val[m] = val[to_held[m]];
    }
    const auto got_v = Exchange(comm, std::move(out));
    std::copy(got_v.begin(), got_v.end(),
              held_val.begin() + static_cast<std::ptrdiff_t>(to_held.size()));
    const double t_values = Wall(comm);
    t_exchange += t_values - t;
    if (!pending.empty())
    {
      // The leaves on their new processes: their entries sent there, and each one's
      // boundary's rows in its parent's front from the first process of its rows; then
      // factored anew.
      leaf.reset();
      leaf_grid.reset();
      MPI_Comm_free(&leaf_comm);
      leaf_np = std::move(pending);
      pending.clear();
      for (std::size_t m = 0, r0 = 0; m < leaf_np.size(); r0 += leaf_np[m++])
      {
        leaf_ranks[m].resize(leaf_np[m]);
        std::iota(leaf_ranks[m].begin(), leaf_ranks[m].end(), static_cast<int>(r0));
      }
      RouteLeaves();
      std::vector<std::vector<int>> ups(nranks);
      if (Mpi::Rank(comm) == home_first)
      {
        for (int q : leaf_ranks[home_leaf])
        {
          ups[q] = boundary_up;
        }
      }
      work_up = Exchange(comm, std::move(ups));
      MFEM_VERIFY(work_up.size() == work_boundary.size(),
                  "HierarchicalSchurSolver: a leaf without the rows of its boundary!");
      MakeLeaf();
    }
    else
    {
      const auto lv = LeafValues();
      if (leaf)
      {
        std::copy(lv.begin(), lv.end(), leaf->Values().begin());
        leaf->Refactor();
      }
    }
    t_own = MPI_Wtime() - t_values;
    t = Wall(comm);
    t_leaf = t - t_values;
  }

  // The fronts, from the deepest to the root. At each depth, every process sends the
  // entries it holds of its node there, its leaf's Schur complement to its parent's front,
  // and the front it took part in at the depth below to its parent's, each to the lower
  // triangle of its front (the elimination references no other; see EliminateFront); then
  // each front is added up and eliminated.
  if (!pending_fronts.empty())
  {
    PlaceFronts(pending_fronts);
    pending_fronts.clear();
  }
  std::vector<double> level_seconds, level_flops, level_fastest;
  std::vector<std::vector<double>> seconds(level_nodes.size());
  for (std::size_t l = 0; l < fronts.size(); l++)
  {
    Front &fr = fronts[l];
    std::vector<std::vector<GridEntry<T>>> out(nranks);
    auto send = [&](const Layout &L, int a, int b, const T &v)
    {
      const int i = std::max(a, b), j = std::min(a, b);
      out[L.Owner(i, j, mb)].push_back({i, j, v});
    };
    if (fr.depth < leaf_depth)
    {
      const Node &nd = nodes[leaf_depth - 1 - fr.depth];
      const Layout &L = layout[nd.id + 1];
      for (std::size_t m = 0; m < nd.held.size(); m++)
      {
        send(L, nd.ij[m][0], nd.ij[m][1], held_val[nd.held[m]]);
      }
    }
    if (fr.depth == leaf_depths[work_leaf] - 1 && leaf && leaf_grid->InGrid())
    {
      // MUMPS's Schur complement is complete: of each pair of its entries, the one whose
      // row is the lower in the parent's front.
      const Layout &L = layout[leaf_parent[work_leaf] + 1];
      const auto &S = leaf->SchurBlocks();
      const int ld = leaf_grid->LeadingDim();
      for (int c = 0; c < leaf_grid->LocalCols(); c++)
      {
        const int b = work_up[leaf_grid->GlobalCol(c)];
        for (int r = 0; r < leaf_grid->LocalRows(); r++)
        {
          const int a = work_up[leaf_grid->GlobalRow(r)];
          if (a >= b)
          {
            send(L, a, b,
                 S[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld]);
          }
        }
      }
    }
    if (l > 0)
    {
      // The front below: its lower triangle (see EliminateFront), then released.
      Front &ch = fronts[l - 1];
      if (ch.grid->InGrid())
      {
        const Layout &L = layout[layout[ch.id + 1].parent + 1];
        const int ld = ch.grid->LeadingDim();
        for (int c = 0; c < ch.grid->LocalCols(); c++)
        {
          const int gc = ch.grid->GlobalCol(c) - ch.nv;
          for (int r = 0; gc >= 0 && r < ch.grid->LocalRows(); r++)
          {
            const int gr = ch.grid->GlobalRow(r) - ch.nv;
            if (gr >= gc)
            {
              send(
                  L, ch.up[gr], ch.up[gc],
                  ch.front[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld]);
            }
          }
        }
      }
      std::vector<T>().swap(ch.front);
    }
    {
      const auto in = Exchange(comm, std::move(out));
      if (fr.grid->InGrid())
      {
        fr.front.assign(fr.grid->LocalSize(), T(0.0));
        for (const auto &e : in)
        {
          fr.front[fr.grid->LocalIndex(e.a, e.b)] += e.v;
        }
      }
    }
    const double t_assembled = Wall(comm);
    t_exchange += t_assembled - t;
    double flops = EliminateFront(*fr.grid, fr.front, fr.nv, fr.nb);
    flops = (Mpi::Rank(fr.comm) == 0) ? flops : 0.0;  // once per front
    const double own =
        fr.grid->InGrid() ? MPI_Wtime() - t_assembled : std::numeric_limits<double>::max();
    t = Wall(comm);
    level_seconds.push_back(t - t_assembled);
    level_flops.push_back(flops);
    level_fastest.push_back(own);
    const auto &at = level_nodes[l];
    seconds[l].assign(at.size(), 0.0);
    seconds[l][std::find(at.begin(), at.end(), fr.id) - at.begin()] =
        fr.grid->InGrid() ? own : 0.0;
  }

  // Each front's time: that of the slowest of its processes.
  for (auto &level : seconds)
  {
    MPI_Allreduce(MPI_IN_PLACE, level.data(), static_cast<int>(level.size()), MPI_DOUBLE,
                  MPI_MAX, comm);
  }
  front_seconds = std::move(seconds);

  // The time of the stages (each that of its slowest leaf or node, with the fastest's), and
  // the fronts' by level, from the deepest.
  MPI_Allreduce(MPI_IN_PLACE, level_flops.data(), static_cast<int>(level_flops.size()),
                MPI_DOUBLE, MPI_SUM, comm);
  MPI_Allreduce(MPI_IN_PLACE, level_fastest.data(), static_cast<int>(level_fastest.size()),
                MPI_DOUBLE, MPI_MIN, comm);
  MPI_Allreduce(MPI_IN_PLACE, &t_own, 1, MPI_DOUBLE, MPI_MIN, comm);
  double t_fronts = 0.0, flops = 0.0;
  std::string by_level;
  for (std::size_t l = 0; l < level_seconds.size(); l++)
  {
    t_fronts += level_seconds[l];
    flops += level_flops[l];
    by_level += fmt::format("{}{:.1f} ({:.1f})", (l > 0) ? ", " : "", level_seconds[l],
                            level_fastest[l]);
  }
  Mpi::Print(comm,
             " Hierarchical condensation in {:.1f} s: leaves {:.1f} s (the fastest {:.1f} "
             "s), fronts {:.1f} s (by level from the deepest, with the fastest node: {} s; "
             "{:.2e} flops at {:.0f} Gflop/s), exchanges {:.1f} s\n",
             t - t_start + (first ? t_leaf : 0.0), t_leaf, t_own, t_fronts, by_level, flops,
             flops / std::max(t_fronts, 1.0e-9) / 1.0e9, t_exchange);
}

template <typename T>
void HierarchicalSchurSolverT<T>::Refactor()
{
  Factor(false);
}

template <typename T>
void HierarchicalSchurSolverT<T>::RebalanceLeaves(const std::vector<int> &processes)
{
  MFEM_VERIFY(
      processes.size() == leaf_np.size() &&
          std::all_of(processes.begin(), processes.end(), [](int np) { return np > 0; }) &&
          std::accumulate(processes.begin(), processes.end(), 0) == Mpi::Size(comm),
      "HierarchicalSchurSolver: not a share of the processes for each leaf!");
  pending = (processes != leaf_np) ? processes : std::vector<int>{};
}

template <typename T>
std::vector<int> HierarchicalSchurSolverT<T>::BalancedLeafProcesses(
    const std::vector<double> &seconds, const std::vector<int> &processes,
    const std::vector<double> &memory, int nranks)
{
  const std::size_t n = seconds.size();
  MFEM_VERIFY(processes.size() == n && memory.size() == n,
              "HierarchicalSchurSolver: not a time, processes and memory of each leaf!");
  long double total_work = 0.0L, total_memory = 0.0L;
  double slowest = 0.0;
  for (std::size_t k = 0; k < n; k++)
  {
    total_work += static_cast<long double>(seconds[k]) * processes[k];
    total_memory += memory[k];
    slowest = std::max(slowest, seconds[k]);
  }
  if (n < 2 || slowest < kBalanceSeconds)
  {
    return {};
  }
  std::vector<long double> w(n);
  for (std::size_t k = 0; k < n; k++)
  {
    w[k] = std::max(static_cast<long double>(seconds[k]) * processes[k] / total_work,
                    (total_memory > 0.0L) ? memory[k] / total_memory : 0.0L);
  }
  auto share = Proportional(w, nranks);
  double expected = 0.0;
  for (std::size_t k = 0; k < n; k++)
  {
    expected = std::max(expected, seconds[k] * processes[k] / share[k]);
  }
  if (share == processes || expected > kBalanceGain * slowest)
  {
    return {};
  }
  return share;
}

template <typename T>
std::vector<std::vector<int>> HierarchicalSchurSolverT<T>::FrontProcesses() const
{
  std::vector<std::vector<int>> processes(level_nodes.size());
  for (std::size_t l = 0; l < level_nodes.size(); l++)
  {
    for (int v : level_nodes[l])
    {
      processes[l].push_back(layout[v + 1].np);
    }
  }
  return processes;
}

template <typename T>
void HierarchicalSchurSolverT<T>::RebalanceFronts(
    const std::vector<std::vector<int>> &processes)
{
  bool valid = processes.size() == level_nodes.size();
  for (std::size_t l = 0; valid && l < processes.size(); l++)
  {
    valid = processes[l].size() == level_nodes[l].size() &&
            std::all_of(processes[l].begin(), processes[l].end(),
                        [](int np) { return np > 0; }) &&
            std::accumulate(processes[l].begin(), processes[l].end(), 0) == Mpi::Size(comm);
  }
  MFEM_VERIFY(valid,
              "HierarchicalSchurSolver: not a share of the processes for each front!");
  pending_fronts =
      (processes != FrontProcesses()) ? processes : std::vector<std::vector<int>>{};
}

template <typename T>
std::vector<std::vector<int>> HierarchicalSchurSolverT<T>::BalancedFrontProcesses(
    const std::vector<std::vector<double>> &seconds,
    const std::vector<std::vector<int>> &processes,
    const std::vector<std::vector<double>> &bytes, double budget, int nranks)
{
  MFEM_VERIFY(processes.size() == seconds.size() && bytes.size() == seconds.size(),
              "HierarchicalSchurSolver: not a time, processes and memory of each front!");
  double cap = budget;
  for (std::size_t l = 0; l < seconds.size(); l++)
  {
    MFEM_VERIFY(processes[l].size() == seconds[l].size() &&
                    bytes[l].size() == seconds[l].size(),
                "HierarchicalSchurSolver: not a time, processes and memory of each front!");
    for (std::size_t i = 0; i < seconds[l].size(); i++)
    {
      cap = std::max(cap, bytes[l][i] / processes[l][i]);
    }
  }
  std::vector<std::vector<int>> shares;
  double slowest = 0.0, expected = 0.0;
  for (std::size_t l = 0; l < seconds.size(); l++)
  {
    const std::size_t n = seconds[l].size();
    long double total_work = 0.0L;
    double now = 0.0;
    for (std::size_t i = 0; i < n; i++)
    {
      total_work += static_cast<long double>(seconds[l][i]) * processes[l][i];
      now = std::max(now, seconds[l][i]);
    }
    auto &share = shares.emplace_back(processes[l]);
    if (n > 1 && total_work > 0.0L)
    {
      std::vector<long double> w(n);
      std::vector<int> floors(n);
      for (std::size_t i = 0; i < n; i++)
      {
        w[i] = std::max(static_cast<long double>(seconds[l][i]) * processes[l][i],
                        total_work * 1.0e-6L);
        floors[i] = std::max(1, static_cast<int>(std::ceil(bytes[l][i] / cap)));
      }
      share = ProportionalWithFloors(w, floors, nranks);
    }
    double then = 0.0;
    for (std::size_t i = 0; i < n; i++)
    {
      then = std::max(then, seconds[l][i] * processes[l][i] / share[i]);
    }
    slowest += now;
    expected += then;
  }
  if (slowest < kBalanceSeconds || shares == processes || expected > kBalanceGain * slowest)
  {
    return {};
  }
  return shares;
}

template <typename T>
void HierarchicalSchurSolverT<T>::PlaceFronts(
    const std::vector<std::vector<int>> &processes)
{
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  for (auto &fr : fronts)
  {
    fr.grid.reset();
    if (fr.comm != MPI_COMM_NULL)
    {
      MPI_Comm_free(&fr.comm);
    }
  }
  fronts.clear();
  for (std::size_t l = 0; l < level_nodes.size(); l++)
  {
    const auto &at = level_nodes[l];
    for (std::size_t i = 0, r0 = 0; i < at.size(); r0 += processes[l][i++])
    {
      auto &L = layout[at[i] + 1];
      L.r0 = static_cast<int>(r0);
      L.np = processes[l][i];
      const auto shape = BlockCyclicGrid::Shape(L.np, L.nv + L.nb);
      L.nprow = shape[0];
      L.npcol = shape[1];
    }

    // The front of this process at this depth, on its own communicator.
    int id = -2;
    for (int v : at)
    {
      const auto &L = layout[v + 1];
      id = (rank >= L.r0 && rank < L.r0 + L.np) ? v : id;
    }
    MFEM_VERIFY(id >= -1, "HierarchicalSchurSolver: a process off the fronts of a depth!");
    const auto &L = layout[id + 1];
    Front &fr = fronts.emplace_back();
    fr.id = id;
    fr.depth = L.depth;
    fr.nv = L.nv;
    fr.nb = L.nb;
    MPI_Comm_split(comm, id + 1, rank, &fr.comm);
    fr.grid = std::make_unique<BlockCyclicGrid>(fr.comm, L.nv + L.nb, 0, mb);
    MFEM_VERIFY(fr.grid->NumProcessRows() == L.nprow &&
                    fr.grid->NumProcessCols() == L.npcol,
                "HierarchicalSchurSolver: a front's grid is not of its layout!");
  }

  // The rows in its parent's front of each front's boundary, from the first process of the
  // node's subtree, which has them, to the processes of its front.
  for (std::size_t l = 0; l + 1 < fronts.size(); l++)
  {
    Front &fr = fronts[l];
    std::vector<std::vector<int>> out(nranks);
    const Node *nd = (fr.depth < leaf_depth) ? &nodes[leaf_depth - 1 - fr.depth] : nullptr;
    if (nd && Mpi::Rank(nd->comm) == 0)
    {
      const auto &L = layout[nd->id + 1];
      for (int q = L.r0; q < L.r0 + L.np; q++)
      {
        out[q] = nd->up;
      }
    }
    fr.up = Exchange(comm, std::move(out));
    MFEM_VERIFY(static_cast<int>(fr.up.size()) == fr.nb,
                "HierarchicalSchurSolver: a front without the rows of its boundary!");
  }
}

template <typename T>
int HierarchicalSchurSolverT<T>::Owner(HYPRE_BigInt g) const
{
  return static_cast<int>(std::upper_bound(row_start.begin(), row_start.end(), g) -
                          row_start.begin()) -
         1;
}

template <typename T>
typename HierarchicalSchurSolverT<T>::RowInfo
HierarchicalSchurSolverT<T>::Row(HYPRE_BigInt g) const
{
  if (g >= row0 && g < row0 + static_cast<HYPRE_BigInt>(row_node.size()))
  {
    const auto i = static_cast<std::size_t>(g - row0);
    return {row_node[i], vpos[i]};
  }
  return remote.at(g);
}

template <typename T>
void HierarchicalSchurSolverT<T>::RouteLeaves()
{
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  for (std::size_t k = 0; k < leaf_ranks.size(); k++)
  {
    if (std::binary_search(leaf_ranks[k].begin(), leaf_ranks[k].end(), rank))
    {
      work_leaf = static_cast<int>(k);
    }
  }
  MPI_Comm_split(comm, work_leaf, rank, &leaf_comm);

  // Each entry of a row of a leaf's interior goes to the process of the leaf that gives
  // MUMPS the rows about that row's position (see MakeLeaf), with its rows by their
  // positions in the interior, or -1 - g for a row g of the boundary.
  std::vector<std::vector<std::array<long long, 2>>> out(nranks);
  std::vector<std::vector<std::size_t>> out_e(nranks);
  for (std::size_t e = 0; e < val.size(); e++)
  {
    const HYPRE_BigInt gi = irn[e] - 1, gj = jcn[e] - 1;
    const RowInfo a = Row(gi), b = Row(gj);
    if (a.pos < 0 && b.pos < 0)
    {
      continue;
    }
    const RowInfo &r = (a.pos >= 0) ? a : b;
    MFEM_VERIFY((a.pos < 0 || a.node == r.node) && (b.pos < 0 || b.node == r.node),
                "HierarchicalSchurSolver: an entry of two leaves!");
    const int k = leaf_of[r.node];
    const int q =
        leaf_ranks[k][static_cast<std::size_t>(r.pos * leaf_np[k] / leaf_rows[k])];
    out[q].push_back({(a.pos >= 0) ? a.pos : -1 - static_cast<long long>(gi),
                      (b.pos >= 0) ? b.pos : -1 - static_cast<long long>(gj)});
    out_e[q].push_back(e);
  }
  leaf_send.clear();
  leaf_send_cnt.assign(nranks, 0);
  for (int q = 0; q < nranks; q++)
  {
    leaf_send_cnt[q] = static_cast<int>(out_e[q].size());
    leaf_send.insert(leaf_send.end(), out_e[q].begin(), out_e[q].end());
  }
  leaf_keys = Exchange(comm, std::move(out));

  // The leaf's boundary: the rows of its entries that are not of its interior.
  std::vector<HYPRE_BigInt> mine;
  for (const auto &key : leaf_keys)
  {
    for (const long long x : key)
    {
      if (x < 0)
      {
        mine.push_back(static_cast<HYPRE_BigInt>(-1 - x));
      }
    }
  }
  work_boundary = Union(leaf_comm, std::move(mine));
}

template <typename T>
std::vector<T> HierarchicalSchurSolverT<T>::LeafValues() const
{
  const int nranks = Mpi::Size(comm);
  std::vector<std::vector<T>> out(nranks);
  std::size_t k = 0;
  for (int q = 0; q < nranks; q++)
  {
    for (int m = 0; m < leaf_send_cnt[q]; m++, k++)
    {
      out[q].push_back(val[leaf_send[k]]);
    }
  }
  return Exchange(comm, std::move(out));
}

template <typename T>
void HierarchicalSchurSolverT<T>::MakeLeaf()
{
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  const long long n = leaf_rows[work_leaf];
  const int nb = static_cast<int>(work_boundary.size());

  // The leaf's pivot order, on its first process, from the processes of its rows: its
  // interior in the tree's order of the leaf (see NestedDissection), which MUMPS's analysis
  // need not compute again, with the rows the tree does not order (the extra unknowns of a
  // tree of one leaf) after them, then its boundary, the Schur variables, last.
  std::vector<std::vector<std::array<long long, 2>>> out(nranks);
  for (std::size_t i = 0; i < vpos.size(); i++)
  {
    if (vpos[i] >= 0)
    {
      out[leaf_ranks[home_leaf][0]].push_back({vpos[i], tree_pos[i]});
    }
  }
  const auto order = Exchange(comm, std::move(out));
  auto values = LeafValues();
  if (nb == 0 || n == 0)
  {
    std::vector<std::array<long long, 2>>().swap(leaf_keys);
    return;
  }
  std::vector<MUMPS_INT> perm;
  if (rank == leaf_ranks[work_leaf][0])
  {
    long long next = 0;
    for (const auto &o : order)
    {
      next += (o[1] >= 0);
    }
    perm.assign(static_cast<std::size_t>(n) + nb, 0);
    for (const auto &o : order)
    {
      const long long pos = (o[1] >= 0) ? o[1] : next++;
      MFEM_VERIFY(pos < n,
                  "HierarchicalSchurSolver: a row of a leaf off the tree's order!");
      perm[o[0]] = static_cast<MUMPS_INT>(pos + 1);
    }
    for (int k = 0; k < nb; k++)
    {
      perm[n + k] = static_cast<MUMPS_INT>(n + k + 1);
    }
  }

  // Its entries in its numbering, its interior then its boundary (lower triangle,
  // 1-based); its rows shared by its processes in order, the boundary on the last.
  Coo coo;
  coo.irn.reserve(leaf_keys.size());
  coo.jcn.reserve(leaf_keys.size());
  auto index = [&](long long key)
  {
    if (key >= 0)
    {
      return key;
    }
    const int b = Find(work_boundary, static_cast<HYPRE_BigInt>(-1 - key));
    MFEM_VERIFY(b >= 0, "HierarchicalSchurSolver: a row not in the leaf!");
    return n + b;
  };
  for (const auto &key : leaf_keys)
  {
    const long long a = index(key[0]), b = index(key[1]);
    coo.irn.push_back(static_cast<int>(std::max(a, b) + 1));
    coo.jcn.push_back(static_cast<int>(std::min(a, b) + 1));
  }
  std::vector<std::array<long long, 2>>().swap(leaf_keys);
  coo.val = std::move(values);
  const auto &ranks = leaf_ranks[work_leaf];
  const int i = static_cast<int>(std::lower_bound(ranks.begin(), ranks.end(), rank) -
                                 ranks.begin()),
            np = leaf_np[work_leaf];
  auto start = [n, np](int j) { return (static_cast<long long>(j) * n + np - 1) / np; };
  const int nl = static_cast<int>(start(i + 1) - start(i)) + ((i + 1 == np) ? nb : 0);
  std::vector<HYPRE_BigInt> leaf_schur(nb);
  for (int k = 0; k < nb; k++)
  {
    leaf_schur[k] = n + k;
  }
  leaf_grid = std::make_unique<BlockCyclicGrid>(leaf_comm, nb, 0, mb);
  leaf = std::make_unique<MumpsSchurSolverT<T>>(
      leaf_comm, n + nb, nl, std::move(coo), leaf_schur, 0.0, true, false,
      std::vector<int>{}, SymbolicFactorization::DEFAULT, mb, leaf_grid->NumProcessRows(),
      leaf_grid->NumProcessCols(), true, std::move(perm), false);
}

template <typename T>
std::vector<T> HierarchicalSchurSolverT<T>::ReleaseSchurBlocks(const BlockCyclicGrid &grid)
{
  MFEM_VERIFY(grid.Size() == nk, "HierarchicalSchurSolver: the grid is not of its size!");
  // The trailing block of the root's front, to the processes of the grid that hold it: its
  // lower triangle (see EliminateFront), with the upper one by symmetry.
  const Front &root = fronts.back();
  const int nranks = Mpi::Size(comm);
  std::vector<std::vector<GridEntry<T>>> out(nranks);
  if (root.grid->InGrid())
  {
    const int ld = root.grid->LeadingDim();
    for (int c = 0; c < root.grid->LocalCols(); c++)
    {
      const int b = root.grid->GlobalCol(c) - ns;
      for (int r = 0; b >= 0 && r < root.grid->LocalRows(); r++)
      {
        const int a = root.grid->GlobalRow(r) - ns;
        if (a >= b)
        {
          const T &v =
              root.front[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld];
          out[grid.Owner(a, b)].push_back({a, b, v});
          if (a != b)
          {
            out[grid.Owner(b, a)].push_back({b, a, v});
          }
        }
      }
    }
  }
  const auto in = Exchange(comm, std::move(out));
  std::vector<T> local(grid.LocalSize(), T(0.0));
  for (const auto &e : in)
  {
    local[grid.LocalIndex(e.a, e.b)] = e.v;
  }
  return local;
}

template <typename T>
std::vector<T> HierarchicalSchurSolverT<T>::ReleaseSchur()
{
  const BlockCyclicGrid grid(comm, nk, 1, mb);
  return grid.GatherToRoot(ReleaseSchurBlocks(grid));
}

template <typename T>
void HierarchicalSchurSolverT<T>::SolveInternal(const std::vector<const VecType *> &,
                                                const std::vector<VecType *> &)
{
  MFEM_ABORT("HierarchicalSchurSolver: the factors are discarded, no solves!");
}

template <typename T>
void HierarchicalSchurSolverT<T>::Condense(const std::vector<const VecType *> &,
                                           std::vector<T> &)
{
  MFEM_ABORT("HierarchicalSchurSolver: the factors are discarded, no solves!");
}

template <typename T>
void HierarchicalSchurSolverT<T>::Reduce(const std::vector<const VecType *> &,
                                         std::vector<T> &)
{
  MFEM_ABORT("HierarchicalSchurSolver: the factors are discarded, no solves!");
}

template <typename T>
void HierarchicalSchurSolverT<T>::Expand(const std::vector<T> &,
                                         const std::vector<VecType *> &)
{
  MFEM_ABORT("HierarchicalSchurSolver: the factors are discarded, no solves!");
}

template class HierarchicalSchurSolverT<double>;
template class HierarchicalSchurSolverT<std::complex<double>>;

}  // namespace palace

#endif
