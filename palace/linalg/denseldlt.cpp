// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "denseldlt.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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
  void dgeqrf_(const int *, const int *, double *, const int *, double *, double *,
               const int *, int *);
  void zgeqrf_(const int *, const int *, std::complex<double> *, const int *,
               std::complex<double> *, std::complex<double> *, const int *, int *);
  void dorgqr_(const int *, const int *, const int *, double *, const int *, const double *,
               double *, const int *, int *);
  void zungqr_(const int *, const int *, const int *, std::complex<double> *, const int *,
               const std::complex<double> *, std::complex<double> *, const int *, int *);
  void dgesvd_(const char *, const char *, const int *, const int *, double *, const int *,
               double *, double *, const int *, double *, const int *, double *,
               const int *, int *);
  void zgesvd_(const char *, const char *, const int *, const int *, std::complex<double> *,
               const int *, double *, std::complex<double> *, const int *,
               std::complex<double> *, const int *, std::complex<double> *, const int *,
               double *, int *);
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

// C = alpha op(A) op(B) + beta C, column-major, op by ta and tb ("N", "T" or "C").
template <typename T>
void Gemm(const char *ta, const char *tb, int m, int n, int k, T alpha, const T *a, int lda,
          const T *b, int ldb, T beta, T *c, int ldc)
{
  if (m == 0 || n == 0)
  {
    return;
  }
  if constexpr (std::is_same_v<T, double>)
  {
    dgemm_(ta, tb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
  }
  else
  {
    zgemm_(ta, tb, &m, &n, &k, &alpha, a, &lda, b, &ldb, &beta, c, &ldc);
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

namespace
{

// The columns of each block of the range finder of CompressTile.
constexpr int kRangeBlock = 32;

// The next of a sequence of standard normal draws (xorshift64*, Box-Muller), by state.
double Normal(std::uint64_t &state)
{
  auto uniform = [&state]()
  {
    state ^= state >> 12;
    state ^= state << 25;
    state ^= state >> 27;
    return (static_cast<double>((state * 2685821657736338717ULL) >> 11) + 0.5) * 0x1.0p-53;
  };
  const double u = uniform(), v = uniform();
  return std::sqrt(-2.0 * std::log(u)) * std::cos(2.0 * M_PI * v);
}

}  // namespace

template <typename T>
int CompressTile(const T *A, int lda, int m, int n, double thr, std::uint64_t seed,
                 std::vector<T> &U, std::vector<T> &S)
{
  constexpr bool real = std::is_same_v<T, double>;
  U.clear();
  S.clear();
  const int limit = std::min(m, n) / 2;
  double norm2 = 0.0;
  for (int j = 0; j < n; j++)
  {
    for (int i = 0; i < m; i++)
    {
      norm2 += std::norm(A[i + static_cast<std::size_t>(lda) * j]);
    }
  }
  if (std::sqrt(norm2) <= thr)
  {
    return 0;
  }
  // The range, block by block from the residual R = A - Q B (randQB_b), so that each block
  // is drawn and projected at the residual's own scale, accurate to rounding however small
  // it is: Q (m x k) orthonormal and B = Q^H A (k x n, by blocks of rows), until R is at
  // most thr / 2 in the Frobenius norm (above the spectral norm), or a block's rows of B
  // are in the spectral norm (the largest singular value of the residual that its draws
  // find): a tile with many singular values below the threshold would not reach the first.
  const T one(1.0), zero(0.0), minus(-1.0);
  const char *adj = real ? "T" : "C";
  std::vector<T> R(static_cast<std::size_t>(m) * n), Q, Y, P, tau, work;
  std::vector<std::vector<T>> Bs;
  for (int j = 0; j < n; j++)
  {
    std::copy_n(A + static_cast<std::size_t>(lda) * j, m,
                R.data() + static_cast<std::size_t>(m) * j);
  }
  std::uint64_t state = seed * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL;
  state = (state == 0) ? 1 : state;
  int k = 0;
  double res = std::sqrt(norm2);
  while (res > 0.5 * thr)
  {
    const int add = std::min(kRangeBlock, limit + 1 - k);
    if (add <= 0)
    {
      return -1;
    }
    std::vector<T> omega(static_cast<std::size_t>(n) * add);
    for (auto &w : omega)
    {
      if constexpr (real)
      {
        w = Normal(state);
      }
      else
      {
        w = T(Normal(state), Normal(state));
      }
    }
    Y.assign(static_cast<std::size_t>(m) * add, zero);
    Gemm("N", "N", m, add, n, one, R.data(), m, omega.data(), n, zero, Y.data(), m);
    // Against the range so far once more, for its rounding.
    if (k > 0)
    {
      P.assign(static_cast<std::size_t>(k) * add, zero);
      Gemm(adj, "N", k, add, m, one, Q.data(), m, Y.data(), m, zero, P.data(), k);
      Gemm("N", "N", m, add, k, minus, Q.data(), m, P.data(), k, one, Y.data(), m);
    }
    // Its orthonormal basis.
    int info = 0, lwork = -1;
    tau.assign(add, zero);
    T query(0.0);
    if constexpr (real)
    {
      dgeqrf_(&m, &add, Y.data(), &m, tau.data(), &query, &lwork, &info);
    }
    else
    {
      zgeqrf_(&m, &add, Y.data(), &m, tau.data(), &query, &lwork, &info);
    }
    lwork = std::max(1, static_cast<int>(std::real(query)));
    work.assign(lwork, zero);
    if constexpr (real)
    {
      dgeqrf_(&m, &add, Y.data(), &m, tau.data(), work.data(), &lwork, &info);
      dorgqr_(&m, &add, &add, Y.data(), &m, tau.data(), work.data(), &lwork, &info);
    }
    else
    {
      zgeqrf_(&m, &add, Y.data(), &m, tau.data(), work.data(), &lwork, &info);
      zungqr_(&m, &add, &add, Y.data(), &m, tau.data(), work.data(), &lwork, &info);
    }
    // Its rows of B, Y^H R, and the residual without them.
    std::vector<T> Bk(static_cast<std::size_t>(add) * n, zero);
    Gemm(adj, "N", add, n, m, one, Y.data(), m, R.data(), m, zero, Bk.data(), add);
    Gemm("N", "N", m, n, add, minus, Y.data(), m, Bk.data(), add, one, R.data(), m);
    // The largest singular value of the block's rows of B.
    double top = 0.0;
    {
      std::vector<T> C(Bk);
      const int kmin = std::min(add, n), ione = 1;
      std::vector<double> sv(kmin), rw(real ? 0 : 5 * kmin);
      int sinfo = 0, slwork = -1;
      T squery(0.0), dummy(0.0);
      if constexpr (real)
      {
        dgesvd_("N", "N", &add, &n, C.data(), &add, sv.data(), &dummy, &ione, &dummy, &ione,
                &squery, &slwork, &sinfo);
      }
      else
      {
        zgesvd_("N", "N", &add, &n, C.data(), &add, sv.data(), &dummy, &ione, &dummy, &ione,
                &squery, &slwork, rw.data(), &sinfo);
      }
      slwork = std::max(1, static_cast<int>(std::real(squery)));
      std::vector<T> swork(slwork);
      if constexpr (real)
      {
        dgesvd_("N", "N", &add, &n, C.data(), &add, sv.data(), &dummy, &ione, &dummy, &ione,
                swork.data(), &slwork, &sinfo);
      }
      else
      {
        zgesvd_("N", "N", &add, &n, C.data(), &add, sv.data(), &dummy, &ione, &dummy, &ione,
                swork.data(), &slwork, rw.data(), &sinfo);
      }
      top = sv.empty() ? 0.0 : sv[0];
    }
    Q.insert(Q.end(), Y.begin(), Y.end());
    Bs.push_back(std::move(Bk));
    k += add;
    double res2 = 0.0;
    for (const T &v : R)
    {
      res2 += std::norm(v);
    }
    res = std::sqrt(res2);
    if (top <= 0.5 * thr)
    {
      break;
    }
    if (res > 0.5 * thr && k > limit)
    {
      return -1;
    }
  }
  // B (k x n) from its blocks of rows.
  std::vector<T> B(static_cast<std::size_t>(k) * n);
  for (int j = 0, k0 = 0; j < static_cast<int>(Bs.size()); j++)
  {
    const int kb = static_cast<int>(Bs[j].size()) / n;
    for (int c = 0; c < n; c++)
    {
      std::copy_n(Bs[j].data() + static_cast<std::size_t>(kb) * c, kb,
                  B.data() + k0 + static_cast<std::size_t>(k) * c);
    }
    k0 += kb;
  }
  // B = W Sigma V^H: the rank of its singular values above thr / 2.
  const int kk = std::min(k, n);
  std::vector<double> sigma(kk), rwork(real ? 0 : 5 * kk);
  std::vector<T> W(static_cast<std::size_t>(k) * kk), Vh(static_cast<std::size_t>(kk) * n);
  int info = 0, lwork = -1;
  T query(0.0);
  if constexpr (real)
  {
    dgesvd_("S", "S", &k, &n, B.data(), &k, sigma.data(), W.data(), &k, Vh.data(), &kk,
            &query, &lwork, &info);
  }
  else
  {
    zgesvd_("S", "S", &k, &n, B.data(), &k, sigma.data(), W.data(), &k, Vh.data(), &kk,
            &query, &lwork, rwork.data(), &info);
  }
  lwork = std::max(1, static_cast<int>(std::real(query)));
  work.assign(lwork, zero);
  if constexpr (real)
  {
    dgesvd_("S", "S", &k, &n, B.data(), &k, sigma.data(), W.data(), &k, Vh.data(), &kk,
            work.data(), &lwork, &info);
  }
  else
  {
    zgesvd_("S", "S", &k, &n, B.data(), &k, sigma.data(), W.data(), &k, Vh.data(), &kk,
            work.data(), &lwork, rwork.data(), &info);
  }
  MFEM_VERIFY(info == 0, "CompressTile: the SVD of a tile's projection failed (info = "
                             << info << ")!");
  int r = 0;
  while (r < kk && sigma[r] > 0.5 * thr)
  {
    r++;
  }
  if (r > limit)
  {
    return -1;
  }
  U.assign(static_cast<std::size_t>(m) * r, zero);
  Gemm("N", "N", m, r, k, one, Q.data(), m, W.data(), k, zero, U.data(), m);
  S.resize(static_cast<std::size_t>(r) * n);
  for (int j = 0; j < n; j++)
  {
    for (int q = 0; q < r; q++)
    {
      S[q + static_cast<std::size_t>(r) * j] =
          sigma[q] * Vh[q + static_cast<std::size_t>(kk) * j];
    }
  }
  return r;
}

template int CompressTile(const double *, int, int, int, double, std::uint64_t,
                          std::vector<double> &, std::vector<double> &);
template int CompressTile(const std::complex<double> *, int, int, int, double,
                          std::uint64_t, std::vector<std::complex<double>> &,
                          std::vector<std::complex<double>> &);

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
double EliminateFrontBlr(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb,
                         int nborder, double tol, FrontSeconds *seconds, BlrStats *stats)
{
  constexpr bool real = std::is_same_v<T, double>;
  constexpr double madd = real ? 2.0 : 8.0;
  const int n = nv + nb, b = grid.BlockSize(), ld = grid.LeadingDim();
  const int nprow = grid.NumProcessRows(), npcol = grid.NumProcessCols(),
            myrow = grid.MyRow(), mycol = grid.MyCol();
  const int nblocks = (n + b - 1) / b, nvb = (nv + b - 1) / b, border0 = n - nborder;
  const T one(1.0), zero(0.0), minus(-1.0);
  int info = 0;
  double flops = 0.0;
  MPI_Comm column, row;
  MPI_Comm_split(grid.GetComm(), grid.InGrid() ? mycol : MPI_UNDEFINED, myrow, &column);
  MPI_Comm_split(grid.GetComm(), grid.InGrid() ? myrow : MPI_UNDEFINED, mycol, &row);
  FrontSeconds stages;
  BlrStats st;
  if (nv > 0 && grid.InGrid())
  {
    MPI_Datatype type;
    MPI_Type_contiguous(static_cast<int>(sizeof(T)), MPI_BYTE, &type);
    MPI_Type_commit(&type);
    const int mloc = grid.LocalRows();
    auto rows_before = [&](int g)
    { return BlockCyclicGrid::LocalCount(g, b, myrow, nprow); };
    auto cols_before = [&](int g)
    { return BlockCyclicGrid::LocalCount(g, b, mycol, npcol); };
    // The rows of block g below the panel's last row k1: the first and their number.
    auto part = [&](int g, int k1, int &row0)
    {
      row0 = std::max(g * b, k1);
      return std::max(0, std::min((g + 1) * b, n) - row0);
    };
    // The payload of a tile: U then S (or S alone, dense).
    auto size_of = [](int rows, int rank, int kb) -> std::size_t
    {
      return (rank < 0) ? static_cast<std::size_t>(rows) * kb
                        : static_cast<std::size_t>(rank) * (rows + kb);
    };
    // A tile of L21 compressed, or dense (rank -1: S its rows, U none) or dropped (rank 0),
    // its factors at an offset in a buffer.
    struct Tile
    {
      int g = 0, row0 = 0, rows = 0, rank = 0;
      std::size_t u = 0, s = 0;
    };
    // A panel on its way, by steps each after a collective: D, the scale and its rows of
    // L21 along the process rows (0), the row's tiles compressed and their ranks (1) and
    // factors (2) along the row, the column's tiles' ranks (3) and factors with S D (4)
    // along the column; then ready for its update (5).
    struct Panel
    {
      int k = 0, k0 = 0, kb = 0, k1 = 0, rk = 0, rows = 0, step = 0;
      std::vector<T> message, d, e, mine, row_t, give, col_t;
      std::vector<int> ranks, row_ranks, rcnt, rdsp, rtcnt, rtdsp, col_ranks, all_col_ranks,
          ccnt, cdsp, ctcnt, ctdsp;
      std::vector<Tile> tiles, cols;
      std::vector<std::vector<int>> gs;
      MPI_Request req = MPI_REQUEST_NULL;
    };
    std::array<Panel, 2> panels;
    std::vector<T> factors(static_cast<std::size_t>(b) * b + b),
        work(static_cast<std::size_t>(b) * 64), U, S, Ss, M, N;
    std::vector<int> pivots(b + 1);
    const int lwork = static_cast<int>(work.size());
    double t = MPI_Wtime();
    auto stage = [&t](double &s)
    {
      const double now = MPI_Wtime();
      s += now - t;
      t = now;
    };
    // 1. A panel's block factored by its process, its factors along its process column,
    // whose processes solve their rows below it, L21 = A21 P L^-T D^-1, and find the scale,
    // the panel's largest entry of L21 outside the rows that border the system; then D, the
    // scale and L21 along each process row, without waiting.
    auto begin = [&](Panel &p, int k)
    {
      p.k = k;
      p.k0 = k * b;
      p.kb = std::min(b, nv - p.k0);
      p.k1 = p.k0 + p.kb;
      p.rk = rows_before(p.k1);
      p.rows = mloc - p.rk;
      p.step = 0;
      const int kb = p.kb, rows = p.rows, prow = k % nprow, pcol = k % npcol;
      p.message.resize(2 * static_cast<std::size_t>(kb) + 1 +
                       static_cast<std::size_t>(rows) * kb);
      if (mycol == pcol)
      {
        T *fe = factors.data() + static_cast<std::size_t>(kb) * kb;
        if (myrow == prow)
        {
          T *a11 = F.data() + grid.LocalIndex(p.k0, p.k0);
          int status = 0;
          if constexpr (real)
          {
            dsytrf_rk_("L", &kb, a11, &ld, fe, pivots.data(), work.data(), &lwork, &status);
          }
          else
          {
            zsytrf_rk_("L", &kb, a11, &ld, fe, pivots.data(), work.data(), &lwork, &status);
          }
          pivots[kb] = status;
          for (int j = 0; j < kb; j++)
          {
            std::copy_n(a11 + static_cast<std::size_t>(j) * ld, kb,
                        factors.data() + static_cast<std::size_t>(j) * kb);
          }
          flops += madd * kb * kb * kb / 6.0;
        }
        MPI_Bcast(factors.data(), static_cast<int>(sizeof(T)) * (kb * kb + kb), MPI_BYTE,
                  prow, column);
        MPI_Bcast(pivots.data(), kb + 1, MPI_INT, prow, column);
        info = (info == 0) ? pivots[kb] : info;
        double scale = 0.0;
        if (rows > 0)
        {
          T *a21 = F.data() + p.rk + static_cast<std::size_t>(ld) * cols_before(p.k0);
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
          flops += madd * rows * kb * kb / 2.0;
          for (int j = 0; j < kb; j++)
          {
            std::copy_n(a21 + static_cast<std::size_t>(j) * ld, rows,
                        p.message.data() + 2 * kb + 1 + static_cast<std::size_t>(rows) * j);
          }
          for (int l = 0; l < rows; l++)
          {
            if (grid.GlobalRow(p.rk + l) >= border0)
            {
              continue;
            }
            for (int j = 0; j < kb; j++)
            {
              scale = std::max(scale, static_cast<double>(std::abs(
                                          a21[l + static_cast<std::size_t>(ld) * j])));
            }
          }
        }
        MPI_Allreduce(MPI_IN_PLACE, &scale, 1, MPI_DOUBLE, MPI_MAX, column);
        for (int j = 0; j < kb; j++)
        {
          p.message[j] = factors[static_cast<std::size_t>(j) * kb + j];
          p.message[kb + j] = fe[j];
        }
        p.message[2 * kb] = T(scale);
        stage(stages.blocks);
      }
      MPI_Ibcast(p.message.data(), static_cast<int>(p.message.size()), type, pcol, row,
                 &p.req);
    };
    // 2-4. A panel's steps, each once its collective is done (or waited for, block).
    auto advance = [&](Panel &p, bool block)
    {
      while (p.step < 5)
      {
        if (block)
        {
          MPI_Wait(&p.req, MPI_STATUS_IGNORE);
        }
        else
        {
          int done = 0;
          MPI_Test(&p.req, &done, MPI_STATUS_IGNORE);
          if (!done)
          {
            return;
          }
        }
        stage(block ? stages.exchanges : stages.rest);
        const int k = p.k, kb = p.kb, rows = p.rows, nt = static_cast<int>(p.tiles.size());
        if (p.step == 0)
        {
          // The row's tiles below the panel (its blocks' rows there), the t-th compressed
          // by its process column t % npcol; a tile with a row that borders the system kept
          // dense. Their ranks then along the row.
          p.d.assign(p.message.begin(), p.message.begin() + kb);
          p.e.assign(p.message.begin() + kb, p.message.begin() + 2 * kb);
          const double thr = tol * std::real(p.message[2 * kb]);
          const T *L21 = p.message.data() + 2 * kb + 1;
          p.tiles.clear();
          for (int g = k + ((myrow - k % nprow) + nprow) % nprow; g < nblocks; g += nprow)
          {
            int row0 = 0;
            const int nr = part(g, p.k1, row0);
            if (nr > 0)
            {
              p.tiles.push_back({g, row0, nr, 0, 0, 0});
            }
          }
          const int ntiles = static_cast<int>(p.tiles.size()),
                    third = std::min(2, 3 * p.k0 / nv);
          p.mine.clear();
          p.ranks.clear();
          for (int ti = mycol; ti < ntiles; ti += npcol)
          {
            const Tile &tl = p.tiles[ti];
            const T *a = L21 + (rows_before(tl.row0) - p.rk);
            int r = -1;
            if (tl.row0 + tl.rows <= border0)
            {
              r = CompressTile(a, rows, tl.rows, kb, thr,
                               static_cast<std::uint64_t>(k) * nblocks + tl.g, U, S);
            }
            p.ranks.push_back(r);
            if (r > 0)
            {
              p.mine.insert(p.mine.end(), U.begin(), U.end());
              p.mine.insert(p.mine.end(), S.begin(), S.end());
              st.compressed++;
              st.rank_sum += r;
              st.compressed_by[third]++;
              st.rank_by[third] += r;
            }
            else if (r < 0)
            {
              for (int j = 0; j < kb; j++)
              {
                p.mine.insert(p.mine.end(), a + static_cast<std::size_t>(rows) * j,
                              a + static_cast<std::size_t>(rows) * j + tl.rows);
              }
              st.dense++;
              st.dense_by[third]++;
            }
            else
            {
              st.dropped++;
            }
            st.dense_entries += static_cast<double>(tl.rows) * kb;
            st.stored_entries += static_cast<double>(size_of(tl.rows, r, kb));
          }
          p.rcnt.assign(npcol, 0);
          p.rdsp.assign(npcol, 0);
          for (int c = 0; c < npcol; c++)
          {
            p.rcnt[c] = (ntiles > c) ? (ntiles - c + npcol - 1) / npcol : 0;
            p.rdsp[c] = (c > 0) ? p.rdsp[c - 1] + p.rcnt[c - 1] : 0;
          }
          p.row_ranks.resize(ntiles);
          stage(stages.panels);
          MPI_Iallgatherv(p.ranks.data(), p.rcnt[mycol], MPI_INT, p.row_ranks.data(),
                          p.rcnt.data(), p.rdsp.data(), MPI_INT, row, &p.req);
        }
        else if (p.step == 1)
        {
          // The row's tiles' factors, gathered by the processes that compressed them in
          // turn.
          p.rtcnt.assign(npcol, 0);
          p.rtdsp.assign(npcol, 0);
          for (int c = 0; c < npcol; c++)
          {
            std::size_t sz = 0;
            for (int ti = c, q = 0; ti < nt; ti += npcol, q++)
            {
              sz += size_of(p.tiles[ti].rows, p.row_ranks[p.rdsp[c] + q], kb);
            }
            p.rtcnt[c] = static_cast<int>(sz);
            p.rtdsp[c] = (c > 0) ? p.rtdsp[c - 1] + p.rtcnt[c - 1] : 0;
          }
          p.row_t.resize(static_cast<std::size_t>(p.rtdsp.back()) + p.rtcnt.back());
          MPI_Iallgatherv(p.mine.data(), p.rtcnt[mycol], type, p.row_t.data(),
                          p.rtcnt.data(), p.rtdsp.data(), type, row, &p.req);
        }
        else if (p.step == 2)
        {
          // The row's tiles in their order; then each process row gives those of its tiles
          // in this process column, with S D (the dense ones, their rows times D), along
          // the column: their ranks first.
          for (int c = 0; c < npcol; c++)
          {
            std::size_t off = p.rtdsp[c];
            for (int ti = c, q = 0; ti < nt; ti += npcol, q++)
            {
              Tile &tl = p.tiles[ti];
              tl.rank = p.row_ranks[p.rdsp[c] + q];
              tl.u = off;
              tl.s =
                  off + ((tl.rank > 0) ? static_cast<std::size_t>(tl.rows) * tl.rank : 0);
              off += size_of(tl.rows, tl.rank, kb);
            }
          }
          p.col_ranks.clear();
          p.give.clear();
          for (const Tile &tl : p.tiles)
          {
            if (tl.g % npcol != mycol)
            {
              continue;
            }
            p.col_ranks.push_back(tl.rank);
            if (tl.rank > 0)
            {
              p.give.insert(p.give.end(), p.row_t.begin() + tl.u, p.row_t.begin() + tl.s);
            }
            const std::size_t s0 = p.give.size();
            const int rr = (tl.rank < 0) ? tl.rows : tl.rank;
            if (tl.rank != 0)
            {
              p.give.insert(p.give.end(), p.row_t.begin() + tl.s,
                            p.row_t.begin() + tl.s + static_cast<std::size_t>(rr) * kb);
              MultiplyDiagonal(p.d.data(), p.e.data(), kb, p.give.data() + s0, 1, rr, rr);
            }
          }
          // The tiles of each process row in this column, in their order.
          p.gs.assign(nprow, {});
          for (int g = k; g < nblocks; g++)
          {
            int row0 = 0;
            if (g % npcol == mycol && part(g, p.k1, row0) > 0)
            {
              p.gs[g % nprow].push_back(g);
            }
          }
          p.ccnt.assign(nprow, 0);
          p.cdsp.assign(nprow, 0);
          for (int r = 0; r < nprow; r++)
          {
            p.ccnt[r] = static_cast<int>(p.gs[r].size());
            p.cdsp[r] = (r > 0) ? p.cdsp[r - 1] + p.ccnt[r - 1] : 0;
          }
          p.all_col_ranks.resize(static_cast<std::size_t>(p.cdsp.back()) + p.ccnt.back());
          MPI_Iallgatherv(p.col_ranks.data(), p.ccnt[myrow], MPI_INT,
                          p.all_col_ranks.data(), p.ccnt.data(), p.cdsp.data(), MPI_INT,
                          column, &p.req);
        }
        else if (p.step == 3)
        {
          // The column's tiles' factors.
          p.ctcnt.assign(nprow, 0);
          p.ctdsp.assign(nprow, 0);
          for (int r = 0; r < nprow; r++)
          {
            std::size_t sz = 0;
            for (int q = 0; q < p.ccnt[r]; q++)
            {
              int row0 = 0;
              sz +=
                  size_of(part(p.gs[r][q], p.k1, row0), p.all_col_ranks[p.cdsp[r] + q], kb);
            }
            p.ctcnt[r] = static_cast<int>(sz);
            p.ctdsp[r] = (r > 0) ? p.ctdsp[r - 1] + p.ctcnt[r - 1] : 0;
          }
          p.col_t.resize(static_cast<std::size_t>(p.ctdsp.back()) + p.ctcnt.back());
          MPI_Iallgatherv(p.give.data(), p.ctcnt[myrow], type, p.col_t.data(),
                          p.ctcnt.data(), p.ctdsp.data(), type, column, &p.req);
        }
        else
        {
          // The column's tiles in their order.
          p.cols.clear();
          for (int r = 0; r < nprow; r++)
          {
            std::size_t off = p.ctdsp[r];
            for (int q = 0; q < p.ccnt[r]; q++)
            {
              Tile tl{p.gs[r][q], 0, 0, p.all_col_ranks[p.cdsp[r] + q], off, off};
              tl.rows = part(tl.g, p.k1, tl.row0);
              tl.s =
                  off + ((tl.rank > 0) ? static_cast<std::size_t>(tl.rows) * tl.rank : 0);
              off += size_of(tl.rows, tl.rank, kb);
              p.cols.push_back(tl);
            }
          }
          std::sort(p.cols.begin(), p.cols.end(),
                    [](const Tile &x, const Tile &y) { return x.g < y.g; });
        }
        p.step++;
        if (p.step > 1)
        {
          stage(stages.exchanges);
        }
      }
    };
    // 5. The rest's lower triangle by a panel, by the column tiles J of this process (that
    // of block only alone, or all but that of block skip), with the next panel advanced
    // between them. The row tiles I at or below J are the last of its rows below the panel,
    // so that with their S stacked, M = S_I (S_J D)^T for all of them is one product,
    // N_I = U_I M_I (M_I itself, I dense), and C(I, J) -= N U_J^T (N, J dense) one product.
    int stacked = -1;
    std::vector<int> soff, loff;
    bool dropped = false;
    auto update = [&](Panel &p, int only, int skip, Panel *next)
    {
      const int kb = p.kb, rows = p.rows, nt = static_cast<int>(p.tiles.size());
      if (stacked != p.k)
      {
        // The row tiles' S stacked (a dense tile's rows), and where each tile's rows begin
        // in it and among the rows below the panel.
        soff.assign(nt + 1, 0);
        loff.assign(nt + 1, 0);
        dropped = false;
        for (int i = 0; i < nt; i++)
        {
          const Tile &ti = p.tiles[i];
          MFEM_ASSERT(rows_before(ti.row0) - p.rk == loff[i],
                      "The row tiles of a process are not its consecutive rows!");
          soff[i + 1] = soff[i] + ((ti.rank < 0) ? ti.rows : ti.rank);
          loff[i + 1] = loff[i] + ti.rows;
          dropped = dropped || (ti.rank == 0);
        }
        MFEM_ASSERT(loff[nt] == rows, "The row tiles of a process are not all its rows!");
        const int ns = soff[nt];
        Ss.resize(static_cast<std::size_t>(ns) * kb);
        for (int i = 0; i < nt; i++)
        {
          const int ri = soff[i + 1] - soff[i];
          for (int j = 0; j < kb && ri > 0; j++)
          {
            std::copy_n(p.row_t.data() + p.tiles[i].s + static_cast<std::size_t>(ri) * j,
                        ri, Ss.data() + soff[i] + static_cast<std::size_t>(ns) * j);
          }
        }
        stacked = p.k;
      }
      const int ns = soff[nt];
      int i0 = 0;
      for (const Tile &tj : p.cols)
      {
        if (tj.rank == 0 || (only >= 0 && tj.g != only) || tj.g == skip)
        {
          continue;
        }
        while (i0 < nt && p.tiles[i0].g < tj.g)
        {
          i0++;
        }
        if (i0 == nt)
        {
          break;
        }
        const int rs = ns - soff[i0], ls = rows - loff[i0];
        if (rs == 0)
        {
          continue;
        }
        const T *uj = p.col_t.data() + tj.u, *sj = p.col_t.data() + tj.s;
        const int cj = cols_before(tj.row0), nj = tj.rows,
                  rj = (tj.rank < 0) ? tj.rows : tj.rank;
        // M = S_I (S_J D)^T, rs x rj.
        M.resize(static_cast<std::size_t>(rs) * rj);
        Gemm("N", "T", rs, rj, kb, one, Ss.data() + soff[i0], ns, sj, rj, zero, M.data(),
             rs);
        flops += madd * rs * rj * kb;
        // N_I = U_I M_I (M_I, I dense; none, I dropped), ls x rj.
        if (dropped)
        {
          N.assign(static_cast<std::size_t>(ls) * rj, zero);
        }
        else
        {
          N.resize(static_cast<std::size_t>(ls) * rj);
        }
        for (int i = i0; i < nt; i++)
        {
          const Tile &ti = p.tiles[i];
          const int ri = soff[i + 1] - soff[i], ni = ti.rows;
          T *Ni = N.data() + (loff[i] - loff[i0]);
          const T *Mi = M.data() + (soff[i] - soff[i0]);
          if (ti.rank > 0)
          {
            Gemm("N", "N", ni, rj, ri, one, p.row_t.data() + ti.u, ni, Mi, rs, zero, Ni,
                 ls);
            flops += madd * ni * rj * ri;
          }
          else if (ti.rank < 0)
          {
            for (int c = 0; c < rj; c++)
            {
              std::copy_n(Mi + static_cast<std::size_t>(rs) * c, ni,
                          Ni + static_cast<std::size_t>(ls) * c);
            }
          }
        }
        // C -= N U_J^T (N, J dense).
        T *C = F.data() + p.rk + loff[i0] + static_cast<std::size_t>(ld) * cj;
        if (tj.rank > 0)
        {
          Gemm("N", "T", ls, nj, rj, minus, N.data(), ls, uj, nj, one, C, ld);
          flops += madd * ls * nj * rj;
        }
        else
        {
          for (int c = 0; c < nj; c++)
          {
            for (int q = 0; q < ls; q++)
            {
              C[q + static_cast<std::size_t>(ld) * c] -=
                  N[q + static_cast<std::size_t>(ls) * c];
            }
          }
        }
        if (next)
        {
          advance(*next, false);
        }
      }
      stage(stages.rest);
    };
    // The panels in turn, each while the one before it updates the rest: the next panel's
    // block column first, by the processes that hold it, which then factor and solve it.
    begin(panels[0], 0);
    advance(panels[0], true);
    for (int k = 0; k < nvb; k++)
    {
      Panel &p = panels[k % 2], &q = panels[(k + 1) % 2];
      if (k + 1 < nvb)
      {
        if (mycol == (k + 1) % npcol)
        {
          update(p, k + 1, -1, nullptr);
        }
        begin(q, k + 1);
        update(p, -1, k + 1, &q);
        advance(q, true);
      }
      else
      {
        update(p, -1, -1, nullptr);
      }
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
  if (stats)
  {
    *stats = st;
  }
  info = Failure(info, grid.GetComm());
  MFEM_VERIFY(info == 0,
              "HierarchicalSchurSolver: the elimination of a separator failed (info = "
                  << info << ")!");
  return flops;
}

template double EliminateFrontBlr(const BlockCyclicGrid &, std::vector<double> &, int, int,
                                  int, double, FrontSeconds *, BlrStats *);
template double EliminateFrontBlr(const BlockCyclicGrid &,
                                  std::vector<std::complex<double>> &, int, int, int,
                                  double, FrontSeconds *, BlrStats *);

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
