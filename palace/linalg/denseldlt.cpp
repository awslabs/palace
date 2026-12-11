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
    // its status; the panel's L21 on this process's rows from the panel's first row (A, of
    // ma rows from the local row r0) and D's diagonal and subdiagonal; a block's D and L21
    // along a process row, and L21 D on the rows of a block of the panel's columns; and L21
    // D on the rows of this process column's columns after the panel (B, a row of the
    // panel's columns for each), from the processes of the column.
    std::vector<T> factors(static_cast<std::size_t>(mb) * mb + mb),
        work(static_cast<std::size_t>(mb) * 64), A, d(pw), e(pw), message, panel, mine,
        gathered, B;
    std::vector<int> pivots(mb + 1), counts(nprow), displs(nprow), next(nprow);
    const int lwork = static_cast<int>(work.size());
    double t = MPI_Wtime();
    auto stage = [&t](double &s)
    {
      const double now = MPI_Wtime();
      s += now - t;
      t = now;
    };
    for (int c0 = 0; c0 < nv; c0 += pw)
    {
      const int c1 = std::min(c0 + pw, nv), width = c1 - c0, r0 = rows_before(c0),
                ma = mloc - r0;
      A.assign(static_cast<std::size_t>(ma) * width, T(0.0));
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

      // The rest of the front: L21 D on the rows of this process column's columns there,
      // each block of them from the process row that holds it, then the lower triangle of
      // this process's part, by groups of its columns.
      const int cb = cols_before(c1), nc = nloc - cb;
      mine.clear();
      std::fill(counts.begin(), counts.end(), 0);
      for (int g = c1; g < n;)
      {
        const int g1 = std::min((g / mb + 1) * mb, n), pr = (g / mb) % nprow;
        if ((g / mb) % npcol == mycol)
        {
          counts[pr] += (g1 - g) * width;
          if (pr == myrow)
          {
            const int l = rows_before(g) - r0;
            for (int q = l; q < l + g1 - g; q++)
            {
              for (int j = 0; j < width; j++)
              {
                mine.push_back(
                    A[static_cast<std::size_t>(q) + static_cast<std::size_t>(ma) * j]);
              }
            }
          }
        }
        g = g1;
      }
      MultiplyDiagonal(d.data(), e.data(), width, mine.data(), width, 1,
                       mine.size() / width);
      // From the one process row that holds it all (on a square grid, the diagonal's), by
      // a broadcast, as an all-gather of one part passes it along its ring a step at a
      // time; else gathered.
      int parts = 0, root = 0;
      for (int r = 0; r < nprow; r++)
      {
        displs[r] = (r > 0) ? displs[r - 1] + counts[r - 1] : 0;
        parts += (counts[r] > 0);
        root = (counts[r] > 0) ? r : root;
      }
      gathered.resize(static_cast<std::size_t>(displs.back()) + counts.back());
      stage(stages.rest);
      if (parts == 1)
      {
        if (myrow == root)
        {
          std::copy(mine.begin(), mine.end(), gathered.begin());
        }
        MPI_Bcast(gathered.data(), counts[root], type, root, column);
      }
      else
      {
        MPI_Allgatherv(mine.data(), counts[myrow], type, gathered.data(), counts.data(),
                       displs.data(), type, column);
      }
      stage(stages.exchanges);
      B.resize(static_cast<std::size_t>(nc) * width);
      next = displs;
      for (int l = cb; l < nloc; l++)
      {
        const int pr = (grid.GlobalCol(l) / mb) % nprow;
        std::copy_n(gathered.data() + next[pr], width,
                    B.data() + static_cast<std::size_t>(l - cb) * width);
        next[pr] += width;
      }
      for (int l0 = cb; l0 < nloc; l0 += kRestColumns)
      {
        const int l1 = std::min(l0 + kRestColumns, nloc),
                  rl = rows_before(grid.GlobalCol(l0));
        if (mloc > rl)
        {
          Gemm("N", mloc - rl, l1 - l0, width, A.data() + (rl - r0), ma,
               B.data() + static_cast<std::size_t>(l0 - cb) * width, width,
               F.data() + rl + static_cast<std::size_t>(ld) * l0, ld);
        }
      }
      stage(stages.rest);
    }
    MPI_Type_free(&type);
  }
  for (MPI_Comm *c : {&column, &row})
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
