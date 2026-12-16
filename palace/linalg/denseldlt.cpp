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
  void pdgemm_(const char *, const char *, const int *, const int *, const int *,
               const double *, const double *, const int *, const int *, const int *,
               const double *, const int *, const int *, const int *, const double *,
               double *, const int *, const int *, const int *);
  void pzgemm_(const char *, const char *, const int *, const int *, const int *,
               const std::complex<double> *, const std::complex<double> *, const int *,
               const int *, const int *, const std::complex<double> *, const int *,
               const int *, const int *, const std::complex<double> *,
               std::complex<double> *, const int *, const int *, const int *);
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
  const int nblocks = (n + b - 1) / b, border0 = n - nborder;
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
    // A tile of L21 compressed, or dense (rank -1: S its rows, U none) or dropped (rank 0),
    // its factors at an offset in a buffer.
    struct Tile
    {
      int g = 0, row0 = 0, rows = 0, rank = 0;
      std::size_t u = 0, s = 0;
    };
    // The rows of block g below the panel's last row k1: the first and their number.
    auto part = [&](int g, int k1, int &row0)
    {
      row0 = std::max(g * b, k1);
      return std::max(0, std::min((g + 1) * b, n) - row0);
    };
    std::vector<T> factors(static_cast<std::size_t>(b) * b + b),
        work(static_cast<std::size_t>(b) * 64), message, d, e, U, S, mine_t, row_t, col_t,
        M, N;
    std::vector<int> pivots(b + 1), ranks, cnt, dsp, tcnt, tdsp;
    const int lwork = static_cast<int>(work.size());
    double t = MPI_Wtime();
    auto stage = [&t](double &s)
    {
      const double now = MPI_Wtime();
      s += now - t;
      t = now;
    };
    // The payload of a tile: U then S (or S alone, dense).
    auto size_of = [](int rows, int rank, int kb) -> std::size_t
    {
      return (rank < 0) ? static_cast<std::size_t>(rows) * kb
                        : static_cast<std::size_t>(rank) * (rows + kb);
    };
    for (int k = 0; k * b < nv; k++)
    {
      const int k0 = k * b, kb = std::min(b, nv - k0), k1 = k0 + kb, prow = k % nprow,
                pcol = k % npcol, rk = rows_before(k1), rows = mloc - rk;
      message.resize(2 * static_cast<std::size_t>(kb) +
                     static_cast<std::size_t>(rows) * kb);
      // 1. The block's factors, from its process along its process column, whose processes
      // solve their rows below it: L21 = A21 P L^-T D^-1, with D.
      if (mycol == pcol)
      {
        T *fe = factors.data() + static_cast<std::size_t>(kb) * kb;
        if (myrow == prow)
        {
          T *a11 = F.data() + grid.LocalIndex(k0, k0);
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
          flops += madd * rows * kb * kb / 2.0;
          for (int j = 0; j < kb; j++)
          {
            std::copy_n(a21 + static_cast<std::size_t>(j) * ld, rows,
                        message.data() + 2 * kb + static_cast<std::size_t>(rows) * j);
          }
        }
        for (int j = 0; j < kb; j++)
        {
          message[j] = factors[static_cast<std::size_t>(j) * kb + j];
          message[kb + j] = fe[j];
        }
      }
      stage(stages.blocks);
      // 2. D and the row's L21 (rows x kb, column-major) along each process row.
      MPI_Bcast(message.data(), static_cast<int>(message.size()), type, pcol, row);
      d.assign(message.begin(), message.begin() + kb);
      e.assign(message.begin() + kb, message.begin() + 2 * kb);
      const T *L21 = message.data() + 2 * kb;
      stage(stages.exchanges);
      // 3. The scale: the panel's largest entry of L21 outside the rows that border the
      // system, over the processes of a column (each holds its process row's rows).
      double scale = 0.0;
      for (int l = 0; l < rows; l++)
      {
        if (grid.GlobalRow(rk + l) >= border0)
        {
          continue;
        }
        for (int j = 0; j < kb; j++)
        {
          scale = std::max(scale, static_cast<double>(std::abs(
                                      L21[l + static_cast<std::size_t>(rows) * j])));
        }
      }
      MPI_Allreduce(MPI_IN_PLACE, &scale, 1, MPI_DOUBLE, MPI_MAX, column);
      const double thr = tol * scale;
      // 4. The row's tiles below the panel (its blocks' rows there), the t-th compressed by
      // its process column t % npcol; a tile with a row that borders the system kept dense.
      std::vector<Tile> tiles;
      for (int g = k + ((myrow - k % nprow) + nprow) % nprow; g < nblocks; g += nprow)
      {
        int row0 = 0;
        const int nr = part(g, k1, row0);
        if (nr > 0)
        {
          tiles.push_back({g, row0, nr, 0, 0, 0});
        }
      }
      const int nt = static_cast<int>(tiles.size());
      mine_t.clear();
      ranks.clear();
      for (int ti = mycol; ti < nt; ti += npcol)
      {
        const Tile &tl = tiles[ti];
        const T *a = L21 + (rows_before(tl.row0) - rk);
        int r = -1;
        if (tl.row0 + tl.rows <= border0)
        {
          r = CompressTile(a, rows, tl.rows, kb, thr,
                           static_cast<std::uint64_t>(k) * nblocks + tl.g, U, S);
        }
        ranks.push_back(r);
        const int third = std::min(2, 3 * k0 / nv);
        if (r > 0)
        {
          mine_t.insert(mine_t.end(), U.begin(), U.end());
          mine_t.insert(mine_t.end(), S.begin(), S.end());
          st.compressed++;
          st.rank_sum += r;
          st.compressed_by[third]++;
          st.rank_by[third] += r;
        }
        else if (r < 0)
        {
          st.dense_by[third]++;
          for (int j = 0; j < kb; j++)
          {
            mine_t.insert(mine_t.end(), a + static_cast<std::size_t>(rows) * j,
                          a + static_cast<std::size_t>(rows) * j + tl.rows);
          }
          st.dense++;
        }
        else
        {
          st.dropped++;
        }
        st.dense_entries += static_cast<double>(tl.rows) * kb;
        st.stored_entries += static_cast<double>(size_of(tl.rows, r, kb));
      }
      stage(stages.panels);
      // 5. The row's compressed tiles to all its processes: their ranks, then their
      // factors.
      {
        cnt.assign(npcol, 0);
        dsp.assign(npcol, 0);
        for (int c = 0; c < npcol; c++)
        {
          cnt[c] = (nt > c) ? (nt - c + npcol - 1) / npcol : 0;
          dsp[c] = (c > 0) ? dsp[c - 1] + cnt[c - 1] : 0;
        }
        std::vector<int> all_ranks(nt);
        MPI_Allgatherv(ranks.data(), cnt[mycol], MPI_INT, all_ranks.data(), cnt.data(),
                       dsp.data(), MPI_INT, row);
        // The tiles in their order; their factors gathered by the processes that compressed
        // them, in turn.
        tcnt.assign(npcol, 0);
        tdsp.assign(npcol, 0);
        for (int c = 0; c < npcol; c++)
        {
          std::size_t sz = 0;
          for (int ti = c, q = 0; ti < nt; ti += npcol, q++)
          {
            sz += size_of(tiles[ti].rows, all_ranks[dsp[c] + q], kb);
          }
          tcnt[c] = static_cast<int>(sz);
          tdsp[c] = (c > 0) ? tdsp[c - 1] + tcnt[c - 1] : 0;
        }
        row_t.resize(static_cast<std::size_t>(tdsp.back()) + tcnt.back());
        MPI_Allgatherv(mine_t.data(), tcnt[mycol], type, row_t.data(), tcnt.data(),
                       tdsp.data(), type, row);
        for (int c = 0; c < npcol; c++)
        {
          std::size_t off = tdsp[c];
          for (int ti = c, q = 0; ti < nt; ti += npcol, q++)
          {
            Tile &tl = tiles[ti];
            tl.rank = all_ranks[dsp[c] + q];
            tl.u = off;
            tl.s = off + ((tl.rank > 0) ? static_cast<std::size_t>(tl.rows) * tl.rank : 0);
            off += size_of(tl.rows, tl.rank, kb);
          }
        }
      }
      // 6. The column's tiles: each process row gives those of its tiles in this process
      // column, with S D (the dense ones, their rows times D), along the column.
      std::vector<Tile> cols;
      {
        std::vector<int> my_ranks;
        std::vector<T> give;
        for (const Tile &tl : tiles)
        {
          if (tl.g % npcol != mycol)
          {
            continue;
          }
          my_ranks.push_back(tl.rank);
          if (tl.rank > 0)
          {
            give.insert(give.end(), row_t.begin() + tl.u, row_t.begin() + tl.s);
          }
          const std::size_t s0 = give.size();
          const int rr = (tl.rank < 0) ? tl.rows : tl.rank;
          if (tl.rank != 0)
          {
            give.insert(give.end(), row_t.begin() + tl.s,
                        row_t.begin() + tl.s + static_cast<std::size_t>(rr) * kb);
            MultiplyDiagonal(d.data(), e.data(), kb, give.data() + s0, 1, rr, rr);
          }
        }
        // The tiles of each process row in this column, in their order.
        std::vector<std::vector<int>> gs(nprow);
        for (int g = k; g < nblocks; g++)
        {
          int row0 = 0;
          if (g % npcol == mycol && part(g, k1, row0) > 0)
          {
            gs[g % nprow].push_back(g);
          }
        }
        cnt.assign(nprow, 0);
        dsp.assign(nprow, 0);
        for (int r = 0; r < nprow; r++)
        {
          cnt[r] = static_cast<int>(gs[r].size());
          dsp[r] = (r > 0) ? dsp[r - 1] + cnt[r - 1] : 0;
        }
        std::vector<int> all_ranks(static_cast<std::size_t>(dsp.back()) + cnt.back());
        MPI_Allgatherv(my_ranks.data(), cnt[myrow], MPI_INT, all_ranks.data(), cnt.data(),
                       dsp.data(), MPI_INT, column);
        tcnt.assign(nprow, 0);
        tdsp.assign(nprow, 0);
        for (int r = 0; r < nprow; r++)
        {
          std::size_t sz = 0;
          for (int q = 0; q < cnt[r]; q++)
          {
            int row0 = 0;
            sz += size_of(part(gs[r][q], k1, row0), all_ranks[dsp[r] + q], kb);
          }
          tcnt[r] = static_cast<int>(sz);
          tdsp[r] = (r > 0) ? tdsp[r - 1] + tcnt[r - 1] : 0;
        }
        col_t.resize(static_cast<std::size_t>(tdsp.back()) + tcnt.back());
        MPI_Allgatherv(give.data(), tcnt[myrow], type, col_t.data(), tcnt.data(),
                       tdsp.data(), type, column);
        for (int r = 0; r < nprow; r++)
        {
          std::size_t off = tdsp[r];
          for (int q = 0; q < cnt[r]; q++)
          {
            Tile tl{gs[r][q], 0, 0, all_ranks[dsp[r] + q], off, off};
            tl.rows = part(tl.g, k1, tl.row0);
            tl.s = off + ((tl.rank > 0) ? static_cast<std::size_t>(tl.rows) * tl.rank : 0);
            off += size_of(tl.rows, tl.rank, kb);
            cols.push_back(tl);
          }
        }
        std::sort(cols.begin(), cols.end(),
                  [](const Tile &x, const Tile &y) { return x.g < y.g; });
      }
      stage(stages.exchanges);
      // 7. The rest's lower triangle, by pairs of a row tile I and a column tile J of this
      // process, gI >= gJ: C_IJ -= U_I (S_I (S_J D)^T) U_J^T, a dense factor the identity.
      for (const Tile &tj : cols)
      {
        if (tj.rank == 0)
        {
          continue;
        }
        const T *uj = col_t.data() + tj.u, *sj = col_t.data() + tj.s;
        const int cj = cols_before(tj.row0), nj = tj.rows,
                  rj = (tj.rank < 0) ? tj.rows : tj.rank;
        for (const Tile &ti : tiles)
        {
          if (ti.g < tj.g || ti.rank == 0)
          {
            continue;
          }
          const T *ui = row_t.data() + ti.u, *si = row_t.data() + ti.s;
          const int ri = (ti.rank < 0) ? ti.rows : ti.rank, ni = ti.rows;
          T *C = F.data() + rows_before(ti.row0) + static_cast<std::size_t>(ld) * cj;
          // M = S_I (S_J D)^T, ri x rj.
          M.resize(static_cast<std::size_t>(ri) * rj);
          Gemm("N", "T", ri, rj, kb, one, si, ri, sj, rj, zero, M.data(), ri);
          flops += madd * ri * rj * kb;
          // N = U_I M (or M, I dense), ni x rj.
          const T *Nn = M.data();
          if (ti.rank > 0)
          {
            N.resize(static_cast<std::size_t>(ni) * rj);
            Gemm("N", "N", ni, rj, ri, one, ui, ni, M.data(), ri, zero, N.data(), ni);
            flops += madd * ni * rj * ri;
            Nn = N.data();
          }
          // C -= N U_J^T (or N, J dense).
          if (tj.rank > 0)
          {
            Gemm("N", "T", ni, nj, rj, minus, Nn, ni, uj, nj, one, C, ld);
            flops += madd * ni * nj * rj;
          }
          else
          {
            for (int c = 0; c < nj; c++)
            {
              for (int q = 0; q < ni; q++)
              {
                C[q + static_cast<std::size_t>(ld) * c] -=
                    Nn[q + static_cast<std::size_t>(ni) * c];
              }
            }
          }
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

namespace
{

// The interchanges of the rows of V of right-hand sides on a grid's first process column
// (see FrontForward), within the blocks, so on each block's process row: P^T B in their
// order, P X in reverse.
template <typename T>
void InterchangeRows(const BlockCyclicGrid &grid, const LdltFactors<T> &kept, int nv,
                     std::vector<T> &B, int nrhs, bool reverse)
{
  const int mloc = grid.LocalRows(), lld = grid.LeadingDim();
  auto swap_row = [&](int il)
  {
    const int g = grid.GlobalRow(il), s = (g < nv) ? kept.partner[g] : g;
    if (s != g)
    {
      for (int k = 0; k < nrhs; k++)
      {
        std::swap(B[il + static_cast<std::size_t>(lld) * k],
                  B[il + (s - g) + static_cast<std::size_t>(lld) * k]);
      }
    }
  };
  for (int m = 0; m < mloc; m++)
  {
    swap_row(reverse ? mloc - 1 - m : m);
  }
}

// D^-1 on the rows of V of right-hand sides on a grid's first process column: its 1 x 1 and
// 2 x 2 blocks, each within a block of the grid, so on its process row.
template <typename T>
void SolveD(const BlockCyclicGrid &grid, const LdltFactors<T> &kept, int nv,
            std::vector<T> &B, int nrhs)
{
  const int mloc = grid.LocalRows(), lld = grid.LeadingDim();
  for (int il = 0; il < mloc; il++)
  {
    const int g = grid.GlobalRow(il);
    if (g >= nv)
    {
      break;
    }
    for (int k = 0; k < nrhs; k++)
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

// op(L11)^-1 B_V and B_out -= op(L21) B_in with a front's factors, the rows of [V, B]: by
// PBLAS on the grid, or by BLAS on its process alone.
template <typename T>
class FrontSolves
{
public:
  FrontSolves(const BlockCyclicGrid &grid, const std::vector<T> &F, int nv, int nb,
              int nrhs)
    : grid(grid), F(F), nv(nv), nb(nb), nrhs(nrhs)
#if defined(PALACE_WITH_SCALAPACK)
      ,
      blacs(grid)
#endif
  {
#if defined(PALACE_WITH_SCALAPACK)
    if (grid.InGrid())
    {
      const int n = nv + nb, mb = grid.BlockSize(), izero = 0, ctxt = blacs.Context(),
                lld = grid.LeadingDim();
      int info = 0;
      descinit_(da.data(), &n, &nv, &mb, &mb, &izero, &izero, &ctxt, &lld, &info);
      descinit_(db.data(), &n, &nrhs, &mb, &nrhs, &izero, &izero, &ctxt, &lld, &info);
    }
#endif
  }

  // B_V = op(L11)^-1 B_V, op the identity ("N") or the transpose ("T").
  void UnitLower(const char *trans, std::vector<T> &B) const
  {
    constexpr bool real = std::is_same_v<T, double>;
    const T one(1.0);
    if (!grid.InGrid())
    {
      return;
    }
#if defined(PALACE_WITH_SCALAPACK)
    const int ione = 1;
    if constexpr (real)
    {
      pdtrsm_("L", "L", trans, "U", &nv, &nrhs, &one, F.data(), &ione, &ione, da.data(),
              B.data(), &ione, &ione, db.data());
    }
    else
    {
      pztrsm_("L", "L", trans, "U", &nv, &nrhs, &one, F.data(), &ione, &ione, da.data(),
              B.data(), &ione, &ione, db.data());
    }
#else
    const int n = nv + nb;
    if constexpr (real)
    {
      dtrsm_("L", "L", trans, "U", &nv, &nrhs, &one, F.data(), &n, B.data(), &n);
    }
    else
    {
      ztrsm_("L", "L", trans, "U", &nv, &nrhs, &one, F.data(), &n, B.data(), &n);
    }
#endif
  }

  // Forward: B_B -= L21 B_V; backward: B_V -= L21^T B_B.
  void Couple(bool forward, std::vector<T> &B) const
  {
    constexpr bool real = std::is_same_v<T, double>;
    const T one(1.0), mone(-1.0);
    if (!grid.InGrid() || nb == 0)
    {
      return;
    }
    const char *trans = forward ? "N" : "T";
    const int m = forward ? nb : nv, k = forward ? nv : nb;
#if defined(PALACE_WITH_SCALAPACK)
    const int ione = 1, iv = nv + 1, in_row = forward ? ione : iv,
              out_row = forward ? iv : ione;
    if constexpr (real)
    {
      pdgemm_(trans, "N", &m, &nrhs, &k, &mone, F.data(), &iv, &ione, da.data(), B.data(),
              &in_row, &ione, db.data(), &one, B.data(), &out_row, &ione, db.data());
    }
    else
    {
      pzgemm_(trans, "N", &m, &nrhs, &k, &mone, F.data(), &iv, &ione, da.data(), B.data(),
              &in_row, &ione, db.data(), &one, B.data(), &out_row, &ione, db.data());
    }
#else
    const int n = nv + nb;
    const T *l21 = F.data() + nv;
    T *in = B.data() + (forward ? 0 : nv), *out = B.data() + (forward ? nv : 0);
    if constexpr (real)
    {
      dgemm_(trans, "N", &m, &nrhs, &k, &mone, l21, &n, in, &n, &one, out, &n);
    }
    else
    {
      zgemm_(trans, "N", &m, &nrhs, &k, &mone, l21, &n, in, &n, &one, out, &n);
    }
#endif
  }

private:
  const BlockCyclicGrid &grid;
  const std::vector<T> &F;
  const int nv, nb, nrhs;
#if defined(PALACE_WITH_SCALAPACK)
  BlacsContext blacs;
  std::array<int, 9> da{}, db{};
#endif
};

}  // namespace

template <typename T>
void FrontForward(const BlockCyclicGrid &grid, const std::vector<T> &F, int nv, int nb,
                  const LdltFactors<T> &kept, std::vector<T> &B, int nrhs)
{
  if (nv == 0 || nrhs == 0)
  {
    return;
  }
  const bool first_col = grid.InGrid() && grid.MyCol() == 0;
  FrontSolves<T> solves(grid, F, nv, nb, nrhs);
  if (first_col)
  {
    InterchangeRows(grid, kept, nv, B, nrhs, false);
  }
  solves.UnitLower("N", B);
  solves.Couple(true, B);
}

template <typename T>
void FrontBackward(const BlockCyclicGrid &grid, const std::vector<T> &F, int nv, int nb,
                   const LdltFactors<T> &kept, std::vector<T> &B, int nrhs)
{
  if (nv == 0 || nrhs == 0)
  {
    return;
  }
  const bool first_col = grid.InGrid() && grid.MyCol() == 0;
  FrontSolves<T> solves(grid, F, nv, nb, nrhs);
  if (first_col)
  {
    SolveD(grid, kept, nv, B, nrhs);
  }
  solves.Couple(false, B);
  solves.UnitLower("T", B);
  if (first_col)
  {
    InterchangeRows(grid, kept, nv, B, nrhs, true);
  }
}

template void FrontForward(const BlockCyclicGrid &, const std::vector<double> &, int, int,
                           const LdltFactors<double> &, std::vector<double> &, int);
template void FrontForward(const BlockCyclicGrid &,
                           const std::vector<std::complex<double>> &, int, int,
                           const LdltFactors<std::complex<double>> &,
                           std::vector<std::complex<double>> &, int);
template void FrontBackward(const BlockCyclicGrid &, const std::vector<double> &, int, int,
                            const LdltFactors<double> &, std::vector<double> &, int);
template void FrontBackward(const BlockCyclicGrid &,
                            const std::vector<std::complex<double>> &, int, int,
                            const LdltFactors<std::complex<double>> &,
                            std::vector<std::complex<double>> &, int);

template class DenseLdltFactorization<double>;
template class DenseLdltFactorization<std::complex<double>>;

}  // namespace palace
