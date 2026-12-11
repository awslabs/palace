// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "denseldlt.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <cstdlib>
#include <numeric>
#include <type_traits>
#include <mfem.hpp>
#include "utils/communication.hpp"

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
  void zgemm_(const char *, const char *, const int *, const int *, const int *,
              const std::complex<double> *, const std::complex<double> *, const int *,
              const std::complex<double> *, const int *, const std::complex<double> *,
              std::complex<double> *, const int *);
  void dgemm_(const char *, const char *, const int *, const int *, const int *,
              const double *, const double *, const int *, const double *, const int *,
              const double *, double *, const int *);
#if defined(PALACE_WITH_SCALAPACK)
  void descinit_(int *, const int *, const int *, const int *, const int *, const int *,
                 const int *, const int *, const int *, int *);
  void pdtrsm_(const char *, const char *, const char *, const char *, const int *,
               const int *, const double *, const double *, const int *, const int *,
               const int *, double *, const int *, const int *, const int *);
  void pztrsm_(const char *, const char *, const char *, const char *, const int *,
               const int *, const std::complex<double> *, const std::complex<double> *,
               const int *, const int *, const int *, std::complex<double> *, const int *,
               const int *, const int *);
#endif
}

namespace palace
{

namespace
{

// The failure of a LAPACK or ScaLAPACK call on any process: an illegal argument (info < 0)
// before a singular pivot block (info > 0). Collective.
int Failure(int info, MPI_Comm comm)
{
  int codes[2] = {-std::min(info, 0), std::max(info, 0)};
  Mpi::GlobalMax(2, codes, comm);
  return (codes[0] > 0) ? -codes[0] : codes[1];
}

// The blocks of the grid's block size to a panel of the elimination of a front (see
// EliminateFront), of 1,024 columns by default.
constexpr int kPanelBlocks = 16;

// The columns of a process's part of the rest of a front that each product of its update
// by a panel updates together, from the first row on or below their first column's
// diagonal (see EliminateFront).
constexpr int kRestColumns = 256;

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

// C -= A B^T (tb = "T", B n x k) or C -= A B (tb = "N", B k x n), C m x n and A m x k, all
// column-major.
template <typename T>
void Gemm(const char *tb, int m, int n, int k, const T *a, int lda, const T *b, int ldb,
          T *c, int ldc)
{
  const T one(1.0), minus(-1.0);
  if constexpr (std::is_same_v<T, double>)
  {
    dgemm_("N", tb, &m, &n, &k, &minus, a, &lda, b, &ldb, &one, c, &ldc);
  }
  else
  {
    zgemm_("N", tb, &m, &n, &k, &minus, a, &lda, b, &ldb, &one, c, &ldc);
  }
}

// x <- x D for the m rows of an m x k block x, its entry (q, j) at x[q * row + j * col],
// with D symmetric block diagonal as in SolveDiagonal, of diagonal d and subdiagonal e.
template <typename T>
void MultiplyDiagonal(const T *d, const T *e, int k, T *x, std::size_t row, std::size_t col,
                      std::size_t m)
{
  for (int j = 0; j < k; j++)
  {
    T *x1 = x + j * col;
    if (e[j] != T(0.0))
    {
      T *x2 = x1 + col;
      for (std::size_t q = 0; q < m; q++)
      {
        const T y1 = x1[q * row] * d[j] + x2[q * row] * e[j];
        x2[q * row] = x1[q * row] * e[j] + x2[q * row] * d[j + 1];
        x1[q * row] = y1;
      }
      j++;
    }
    else
    {
      for (std::size_t q = 0; q < m; q++)
      {
        x1[q * row] *= d[j];
      }
    }
  }
}

}  // namespace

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
      madds += kb * kb * kb / 6.0L + rows * kb * kb / 2.0L;
      for (int j0 = k0 + mb; j0 < c1; j0 += mb)
      {
        madds += static_cast<long double>(n - j0) * std::min(mb, c1 - j0) * kb;
      }
    }
    const long double rest = n - c1;
    madds += rest * (rest + 1.0L) / 2.0L * (c1 - c0);
  }
  return madds;
}

template <typename T>
double EliminateFront(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                      FrontSeconds *seconds, LdltFactors<T> *kept)
{
  constexpr bool real = std::is_same_v<T, double>;
  const int n = nv + nb, mb = grid.BlockSize(), pw = kPanelBlocks * mb,
            ld = grid.LeadingDim();
  const int nprow = grid.NumProcessRows(), npcol = grid.NumProcessCols(),
            myrow = grid.MyRow(), mycol = grid.MyCol();
  const T one(1.0);
  int info = 0;
  // The processes of this process's column, by their process rows, and of its row, by
  // their process columns.
  MPI_Comm column, row;
  MPI_Comm_split(grid.GetComm(), grid.InGrid() ? mycol : MPI_UNDEFINED, myrow, &column);
  MPI_Comm_split(grid.GetComm(), grid.InGrid() ? myrow : MPI_UNDEFINED, mycol, &row);
  // The processes of this process column on its node, by their process rows, and the first
  // of each node's, by theirs: the gathers of the panels along the column pass through them
  // where each node holds consecutive process rows of it (as the grid's processes in rank
  // order do), so that each part enters each node once (see start_gather).
  MPI_Comm node = MPI_COMM_NULL, leaders = MPI_COMM_NULL;
  std::vector<int> node_rows, leader_first, leader_rows;
  bool through_nodes = false;
  if (grid.InGrid())
  {
    MPI_Comm_split_type(column, MPI_COMM_TYPE_SHARED, myrow, MPI_INFO_NULL, &node);
    const bool leader = (Mpi::Rank(node) == 0);
    MPI_Comm_split(column, leader ? 0 : MPI_UNDEFINED, myrow, &leaders);
    node_rows.resize(Mpi::Size(node));
    MPI_Allgather(&myrow, 1, MPI_INT, node_rows.data(), 1, MPI_INT, node);
    int consecutive = 1;
    for (std::size_t k = 1; k < node_rows.size(); k++)
    {
      consecutive = consecutive && (node_rows[k] == node_rows[k - 1] + 1);
    }
    MPI_Allreduce(MPI_IN_PLACE, &consecutive, 1, MPI_INT, MPI_MIN, column);
    through_nodes = consecutive;
    if (leader)
    {
      const int mine[2] = {node_rows.front(), static_cast<int>(node_rows.size())};
      std::vector<int> all(2 * Mpi::Size(leaders));
      MPI_Allgather(mine, 2, MPI_INT, all.data(), 2, MPI_INT, leaders);
      for (std::size_t k = 0; k < all.size(); k += 2)
      {
        leader_first.push_back(all[k]);
        leader_rows.push_back(all[k + 1]);
      }
    }
  }
  FrontSeconds stages;
  if (kept)
  {
    kept->d.assign(n, T(0.0));
    kept->e.assign(n, T(0.0));
    kept->partner.resize(n);
    std::iota(kept->partner.begin(), kept->partner.end(), 0);
  }
  if (nv > 0 && grid.InGrid())
  {
    MPI_Datatype type;
    MPI_Type_contiguous(static_cast<int>(sizeof(T)), MPI_BYTE, &type);
    MPI_Type_commit(&type);
    const int mloc = grid.LocalRows(), nloc = grid.LocalCols();
    // This process's rows and columns before a global row or column.
    auto rows_before = [&](int g)
    { return BlockCyclicGrid::LocalCount(g, mb, myrow, nprow); };
    auto cols_before = [&](int g)
    { return BlockCyclicGrid::LocalCount(g, mb, mycol, npcol); };
    // A block's factors (L and D, D's subdiagonal after them) and its interchanges, with
    // its status; a block's D and L21 along a process row; and L21 D on the rows of a block
    // of the panel's columns.
    std::vector<T> factors(static_cast<std::size_t>(mb) * mb + mb),
        work(static_cast<std::size_t>(mb) * 64), message, panel;
    std::vector<int> pivots(mb + 1), next(nprow);
    const int lwork = static_cast<int>(work.size());
    double t = MPI_Wtime();
    auto stage = [&t](double &s)
    {
      const double now = MPI_Wtime();
      s += now - t;
      t = now;
    };
    // A panel [c0, c1): its L21 on this process's rows from the panel's first row (A, of ma
    // rows from the local row r0), and D's diagonal and subdiagonal; then L21 D on the rows
    // of this process column's columns after the panel, from the processes of the column,
    // as gathered from them (with their counts and displacements, by their process rows)
    // and by the columns (B, a row of the panel's columns for each).
    struct Panel
    {
      int c0 = 0, c1 = 0, width = 0, r0 = 0, ma = 0;
      std::vector<T> A, d, e, mine, gathered, B;
      std::vector<int> counts, displs, node_counts, node_displs, leader_counts,
          leader_displs;
      // The gather's stages through the nodes: to the node's first process, among those,
      // and from it to the node's processes (or one MPI_Iallgatherv along the column).
      MPI_Request request = MPI_REQUEST_NULL, to_leader = MPI_REQUEST_NULL,
                  from_leader = MPI_REQUEST_NULL;
      int stage = 0;
    };

    // The panel from c0: each of its blocks factored, with its D and L21 along the process
    // rows, and the panel's columns after it updated.
    auto factor = [&](Panel &P, int c0)
    {
      P.c0 = c0;
      P.c1 = std::min(c0 + pw, nv);
      P.width = P.c1 - c0;
      P.r0 = rows_before(c0);
      P.ma = mloc - P.r0;
      const int c1 = P.c1, r0 = P.r0, ma = P.ma;
      auto &A = P.A, &d = P.d, &e = P.e;
      A.assign(static_cast<std::size_t>(ma) * P.width, T(0.0));
      d.assign(P.width, T(0.0));
      e.assign(P.width, T(0.0));
      for (int k0 = c0; k0 < c1; k0 += mb)
      {
        const int kb = std::min(mb, c1 - k0), k1 = k0 + kb, prow = (k0 / mb) % nprow,
                  pcol = (k0 / mb) % npcol, rk = rows_before(k1), rows = mloc - rk;
        T *dk = d.data() + (k0 - c0), *ek = e.data() + (k0 - c0),
          *ak = A.data() + (rk - r0) + static_cast<std::size_t>(ma) * (k0 - c0);
        // The message along the process rows: D's diagonal and subdiagonal, the block's
        // interchanges if kept, and L21.
        const int head = (kept ? 3 : 2) * kb;
        message.resize(static_cast<std::size_t>(head) +
                       static_cast<std::size_t>(rows) * kb);
        if (mycol == pcol)
        {
          // The block's factors, from its process to those of its column.
          T *fe = factors.data() + static_cast<std::size_t>(kb) * kb;
          if (myrow == prow)
          {
            T *a11 = F.data() + grid.LocalIndex(k0, k0);
            int status = 0;
            if constexpr (real)
            {
              dsytrf_rk_("L", &kb, a11, &ld, fe, pivots.data(), work.data(), &lwork,
                         &status);
            }
            else
            {
              zsytrf_rk_("L", &kb, a11, &ld, fe, pivots.data(), work.data(), &lwork,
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
          // This process's rows below the block: its interchanges, A21 P L^-T, then
          // L21 = A21 P L^-T D^-1 in place, and with D for its process row.
          if (rows > 0)
          {
            T *a21 = F.data() + rk + static_cast<std::size_t>(ld) * cols_before(k0);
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
            SolveDiagonal(factors.data(), kb, fe, kb, a21, ld, rows);
            for (int j = 0; j < kb; j++)
            {
              std::copy_n(a21 + static_cast<std::size_t>(j) * ld, rows,
                          message.data() + head + static_cast<std::size_t>(rows) * j);
            }
          }
          for (int j = 0; j < kb; j++)
          {
            message[j] = factors[static_cast<std::size_t>(j) * kb + j];
            message[kb + j] = fe[j];
            if (kept)
            {
              message[2 * kb + j] = T(static_cast<double>(pivots[j]));
            }
          }
        }
        stage(stages.blocks);
        // The block's D and L21 along this process row, into the panel's.
        MPI_Bcast(message.data(), static_cast<int>(message.size()), type, pcol, row);
        std::copy_n(message.data(), kb, dk);
        std::copy_n(message.data() + kb, kb, ek);
        for (int j = 0; j < kb; j++)
        {
          std::copy_n(message.data() + head + static_cast<std::size_t>(rows) * j, rows,
                      ak + static_cast<std::size_t>(ma) * j);
        }
        if (kept)
        {
          // The factors, and the block's interchanges on its rows of the columns before it.
          const int rb = rows_before(k0), cb0 = cols_before(k0);
          for (int j = 0; j < kb; j++)
          {
            const int s = std::abs(static_cast<int>(std::real(message[2 * kb + j]))) - 1;
            kept->d[k0 + j] = message[j];
            kept->e[k0 + j] = message[kb + j];
            kept->partner[k0 + j] = k0 + s;
            if (myrow == prow && s != j)
            {
              for (int l = 0; l < cb0; l++)
              {
                std::swap(F[rb + j + static_cast<std::size_t>(ld) * l],
                          F[rb + s + static_cast<std::size_t>(ld) * l]);
              }
            }
          }
        }
        stage(stages.exchanges);
        // Each block of the panel's columns after the block, on and below its diagonal, by
        // its process column, with L21 D on its rows from the process row that holds them.
        for (int j0 = k1; j0 < c1; j0 += mb)
        {
          const int kj = std::min(mb, c1 - j0), pr = (j0 / mb) % nprow,
                    rj = rows_before(j0);
          if (mycol != (j0 / mb) % npcol)
          {
            continue;
          }
          panel.resize(static_cast<std::size_t>(kj) * kb);
          if (myrow == pr)
          {
            for (int j = 0; j < kb; j++)
            {
              std::copy_n(ak + (rj - rk) + static_cast<std::size_t>(ma) * j, kj,
                          panel.data() + static_cast<std::size_t>(kj) * j);
            }
            MultiplyDiagonal(dk, ek, kb, panel.data(), 1, kj, kj);
          }
          stage(stages.panels);
          MPI_Bcast(panel.data(), kj * kb, type, pr, column);
          stage(stages.exchanges);
          if (mloc > rj)
          {
            Gemm("T", mloc - rj, kj, kb, ak + (rj - rk), ma, panel.data(), kj,
                 F.data() + rj + static_cast<std::size_t>(ld) * cols_before(j0), ld);
          }
          stage(stages.panels);
        }
      }
    };

    // The start of the gather of L21 D on the rows of this process column's columns after
    // the panel, each block of them from the process row that holds it.
    auto start_gather = [&](Panel &P)
    {
      P.mine.clear();
      P.counts.assign(nprow, 0);
      P.displs.assign(nprow, 0);
      for (int g = P.c1; g < n;)
      {
        const int g1 = std::min((g / mb + 1) * mb, n), pr = (g / mb) % nprow;
        if ((g / mb) % npcol == mycol)
        {
          P.counts[pr] += (g1 - g) * P.width;
          if (pr == myrow)
          {
            const int l = rows_before(g) - P.r0;
            for (int q = l; q < l + g1 - g; q++)
            {
              for (int j = 0; j < P.width; j++)
              {
                P.mine.push_back(
                    P.A[static_cast<std::size_t>(q) + static_cast<std::size_t>(P.ma) * j]);
              }
            }
          }
        }
        g = g1;
      }
      MultiplyDiagonal(P.d.data(), P.e.data(), P.width, P.mine.data(), P.width, 1,
                       P.mine.size() / P.width);
      for (int r = 1; r < nprow; r++)
      {
        P.displs[r] = P.displs[r - 1] + P.counts[r - 1];
      }
      const int total = P.displs.back() + P.counts.back();
      P.gathered.resize(total);
      stage(stages.rest);
      if (!through_nodes)
      {
        MPI_Iallgatherv(P.mine.data(), P.counts[myrow], type, P.gathered.data(),
                        P.counts.data(), P.displs.data(), type, column, &P.request);
        P.stage = 3;
      }
      else
      {
        // The node's parts to its first process, in place in the gathered rows of the node.
        const int nn = static_cast<int>(node_rows.size()), first = P.displs[node_rows[0]];
        P.node_counts.resize(nn);
        P.node_displs.resize(nn);
        for (int k = 0; k < nn; k++)
        {
          P.node_counts[k] = P.counts[node_rows[k]];
          P.node_displs[k] = P.displs[node_rows[k]] - first;
        }
        const bool leader = (leaders != MPI_COMM_NULL);
        MPI_Igatherv(P.mine.data(), P.counts[myrow], type,
                     leader ? P.gathered.data() + first : nullptr, P.node_counts.data(),
                     P.node_displs.data(), type, 0, node, &P.to_leader);
        if (leader)
        {
          const int nl = static_cast<int>(leader_first.size());
          P.leader_counts.assign(nl, 0);
          P.leader_displs.resize(nl);
          for (int j = 0; j < nl; j++)
          {
            for (int r = leader_first[j]; r < leader_first[j] + leader_rows[j]; r++)
            {
              P.leader_counts[j] += P.counts[r];
            }
            P.leader_displs[j] = P.displs[leader_first[j]];
          }
          P.stage = 0;
        }
        else
        {
          MPI_Ibcast(P.gathered.data(), total, type, 0, node, &P.from_leader);
          P.stage = 2;
        }
      }
      stage(stages.exchanges);
    };

    // The gather's progress: its next stage started where the one before has ended, and
    // whether it has ended (wait: until it has).
    auto progress = [&](Panel &P, bool wait)
    {
      auto done = [wait](MPI_Request *r)
      {
        int flag = 1;
        if (wait)
        {
          MPI_Wait(r, MPI_STATUS_IGNORE);
        }
        else
        {
          MPI_Test(r, &flag, MPI_STATUS_IGNORE);
        }
        return flag != 0;
      };
      const int total = P.displs.back() + P.counts.back();
      while (P.stage < 4)
      {
        if (P.stage == 0 && done(&P.to_leader))
        {
          // Among the nodes' first processes, in place.
          MPI_Iallgatherv(MPI_IN_PLACE, 0, type, P.gathered.data(), P.leader_counts.data(),
                          P.leader_displs.data(), type, leaders, &P.request);
          P.stage = 1;
        }
        else if (P.stage == 1 && done(&P.request))
        {
          MPI_Ibcast(P.gathered.data(), total, type, 0, node, &P.from_leader);
          P.stage = 2;
        }
        else if (P.stage == 2 && done(&P.to_leader) && done(&P.from_leader))
        {
          P.stage = 4;
        }
        else if (P.stage == 3 && done(&P.request))
        {
          P.stage = 4;
        }
        else
        {
          break;
        }
      }
      return P.stage == 4;
    };

    // Its end, with L21 D by this process's columns after the panel.
    auto finish_gather = [&](Panel &P)
    {
      progress(P, true);
      stage(stages.exchanges);
      const int cb = cols_before(P.c1);
      P.B.resize(static_cast<std::size_t>(nloc - cb) * P.width);
      next = P.displs;
      for (int l = cb; l < nloc; l++)
      {
        const int pr = (grid.GlobalCol(l) / mb) % nprow;
        std::copy_n(P.gathered.data() + next[pr], P.width,
                    P.B.data() + static_cast<std::size_t>(l - cb) * P.width);
        next[pr] += P.width;
      }
      stage(stages.rest);
    };

    // The update by the panel of this process's columns [lb, le) after it, on and below
    // their diagonal, by groups of columns, testing a request between them for its
    // progress.
    auto update = [&](const Panel &P, int lb, int le, Panel *gathering)
    {
      const int cb = cols_before(P.c1);
      for (int l0 = lb; l0 < le; l0 += kRestColumns)
      {
        const int l1 = std::min(l0 + kRestColumns, le),
                  rl = rows_before(grid.GlobalCol(l0));
        if (mloc > rl)
        {
          Gemm("N", mloc - rl, l1 - l0, P.width, P.A.data() + (rl - P.r0), P.ma,
               P.B.data() + static_cast<std::size_t>(l0 - cb) * P.width, P.width,
               F.data() + rl + static_cast<std::size_t>(ld) * l0, ld);
        }
        if (gathering)
        {
          progress(*gathering, false);
        }
      }
      stage(stages.rest);
    };

    // Each panel updates the next one's columns first, which is then factored and its
    // gather started, so that the gather proceeds while the panel updates the rest of the
    // front (the lookahead): each entry is updated by the panels in their order, as without
    // it.
    Panel cur, nxt;
    factor(cur, 0);
    start_gather(cur);
    finish_gather(cur);
    while (cur.c1 < nv)
    {
      const int c2 = std::min(cur.c1 + pw, nv);
      update(cur, cols_before(cur.c1), cols_before(c2), nullptr);
      factor(nxt, cur.c1);
      start_gather(nxt);
      update(cur, cols_before(c2), nloc, &nxt);
      finish_gather(nxt);
      std::swap(cur, nxt);
    }
    update(cur, cols_before(cur.c1), nloc, nullptr);
    MPI_Type_free(&type);
  }
  for (MPI_Comm *c : {&column, &row, &node, &leaders})
  {
    if (*c != MPI_COMM_NULL)
    {
      MPI_Comm_free(c);
    }
  }
  if (seconds)
  {
    *seconds = stages;
  }
  info = Failure(info, grid.GetComm());
  MFEM_VERIFY(info == 0, (kept ? "Dense LDL^T factorization failed (info = "
                               : "HierarchicalSchurSolver: the elimination of a separator "
                                 "failed (info = ")
                             << info << ")!");
  return (real ? 2.0 : 8.0) * static_cast<double>(FrontMadds(nv, nb, mb));
}

template double EliminateFront(const BlockCyclicGrid &, std::vector<double> &, int, int,
                               FrontSeconds *, LdltFactors<double> *);
template double EliminateFront(const BlockCyclicGrid &, std::vector<std::complex<double>> &,
                               int, int, FrontSeconds *,
                               LdltFactors<std::complex<double>> *);

template <typename T>
DenseLdltFactorization<T>::DenseLdltFactorization(const BlockCyclicGrid &grid)
  : grid(grid), blacs(grid)
{
}

template <typename T>
void DenseLdltFactorization<T>::Factor(std::vector<T> &A)
{
  MFEM_VERIFY(A.size() == grid.LocalSize(), "Wrong size of a block cyclic matrix!");
  factors = &A;
  EliminateFront(grid, A, grid.Size(), 0, nullptr, &kept);
}

template <typename T>
void DenseLdltFactorization<T>::Solve(std::vector<T> &b, int nb) const
{
  constexpr bool real = std::is_same_v<T, double>;
  const int n = grid.Size();
  if (n == 0 || nb == 0)
  {
    return;
  }
  MPI_Comm comm = grid.GetComm();
  const bool root = Mpi::Root(comm);
  // The right-hand sides go to the first column of the grid, which holds the rows of B
  // (one block column), and the solutions back to rank 0.
  const auto type = mpi::DataType<T>();
  const std::size_t size = static_cast<std::size_t>(n) * nb;
  std::vector<T> all(size);
  if (root)
  {
    std::copy(b.begin(), b.begin() + static_cast<std::ptrdiff_t>(size), all.begin());
  }
  MPI_Bcast(all.data(), static_cast<int>(size), type, 0, comm);
  const bool first_col = grid.InGrid() && grid.MyCol() == 0;
  const int mloc = grid.LocalRows(), lld = grid.LeadingDim();
  std::vector<T> B(first_col ? static_cast<std::size_t>(lld) * nb : 1);
  if (first_col)
  {
    for (int k = 0; k < nb; k++)
    {
      for (int il = 0; il < mloc; il++)
      {
        B[il + static_cast<std::size_t>(lld) * k] =
            all[grid.GlobalRow(il) + static_cast<std::size_t>(n) * k];
      }
    }
  }
  // The interchanges, within a block, and D's blocks, of rows of a block: on its process
  // row. P^T B in their order, and P X in reverse.
  auto interchange = [&](int il)
  {
    const int g = grid.GlobalRow(il), s = kept.partner[g];
    if (s != g)
    {
      for (int k = 0; k < nb; k++)
      {
        std::swap(B[il + static_cast<std::size_t>(lld) * k],
                  B[il + (s - g) + static_cast<std::size_t>(lld) * k]);
      }
    }
  };
  auto unit_lower = [&](const char *trans)
  {
    const T one(1.0);
#if defined(PALACE_WITH_SCALAPACK)
    if (grid.InGrid())
    {
      const int mb = grid.BlockSize(), izero = 0, ione = 1, ctxt = blacs.Context();
      int info = 0;
      std::array<int, 9> desc{}, descb{};
      descinit_(desc.data(), &n, &n, &mb, &mb, &izero, &izero, &ctxt, &lld, &info);
      descinit_(descb.data(), &n, &nb, &mb, &nb, &izero, &izero, &ctxt, &lld, &info);
      if constexpr (real)
      {
        pdtrsm_("L", "L", trans, "U", &n, &nb, &one, factors->data(), &ione, &ione,
                desc.data(), B.data(), &ione, &ione, descb.data());
      }
      else
      {
        pztrsm_("L", "L", trans, "U", &n, &nb, &one, factors->data(), &ione, &ione,
                desc.data(), B.data(), &ione, &ione, descb.data());
      }
    }
#else
    if constexpr (real)
    {
      dtrsm_("L", "L", trans, "U", &n, &nb, &one, factors->data(), &n, B.data(), &n);
    }
    else
    {
      ztrsm_("L", "L", trans, "U", &n, &nb, &one, factors->data(), &n, B.data(), &n);
    }
#endif
  };
  if (first_col)
  {
    for (int il = 0; il < mloc; il++)
    {
      interchange(il);
    }
  }
  unit_lower("N");
  if (first_col)
  {
    for (int il = 0; il < mloc; il++)
    {
      const int g = grid.GlobalRow(il);
      for (int k = 0; k < nb; k++)
      {
        T *x = B.data() + il + static_cast<std::size_t>(lld) * k;
        if (kept.e[g] != T(0.0))
        {
          const T a = kept.d[g], c = kept.e[g], d = kept.d[g + 1], det = a * d - c * c,
                  x0 = x[0];
          x[0] = (d * x0 - c * x[1]) / det;
          x[1] = (a * x[1] - c * x0) / det;
        }
        else
        {
          x[0] /= kept.d[g];
        }
      }
      il += (kept.e[g] != T(0.0)) ? 1 : 0;
    }
  }
  unit_lower("T");
  if (first_col)
  {
    for (int il = mloc - 1; il >= 0; il--)
    {
      interchange(il);
    }
  }
  std::fill(all.begin(), all.end(), T(0.0));
  if (first_col)
  {
    for (int k = 0; k < nb; k++)
    {
      for (int il = 0; il < mloc; il++)
      {
        all[grid.GlobalRow(il) + static_cast<std::size_t>(n) * k] =
            B[il + static_cast<std::size_t>(lld) * k];
      }
    }
  }
  MPI_Reduce(root ? MPI_IN_PLACE : all.data(), all.data(), static_cast<int>(size), type,
             MPI_SUM, 0, comm);
  if (root)
  {
    std::copy(all.begin(), all.end(), b.begin());
  }
}

template class DenseLdltFactorization<double>;
template class DenseLdltFactorization<std::complex<double>>;

}  // namespace palace
