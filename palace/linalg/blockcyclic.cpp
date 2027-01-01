// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "blockcyclic.hpp"

#include <cmath>
#include <complex>
#include <type_traits>
#include <mfem.hpp>
#include "utils/communication.hpp"

extern "C"
{
  void dpotrf_(const char *, const int *, double *, const int *, int *);
  void dpotrs_(const char *, const int *, const int *, const double *, const int *,
               double *, const int *, int *);
  void zgetrf_(const int *, const int *, std::complex<double> *, const int *, int *, int *);
  void zgetrs_(const char *, const int *, const int *, const std::complex<double> *,
               const int *, const int *, std::complex<double> *, const int *, int *);
  void dsyevr_(const char *, const char *, const char *, const int *, double *, const int *,
               const double *, const double *, const int *, const int *, const double *,
               int *, double *, double *, const int *, int *, double *, const int *, int *,
               const int *, int *);
#if defined(PALACE_WITH_SCALAPACK)
  int Csys2blacs_handle(MPI_Comm);
  void Cfree_blacs_system_handle(int);
  void Cblacs_gridinit(int *, const char *, int, int);
  void Cblacs_gridexit(int);
  void descinit_(int *, const int *, const int *, const int *, const int *, const int *,
                 const int *, const int *, const int *, int *);
  void pdpotrf_(const char *, const int *, double *, const int *, const int *, const int *,
                int *);
  void pdpotrs_(const char *, const int *, const int *, const double *, const int *,
                const int *, const int *, double *, const int *, const int *, const int *,
                int *);
  void pzgetrf_(const int *, const int *, std::complex<double> *, const int *, const int *,
                const int *, int *, int *);
  void pzgetrs_(const char *, const int *, const int *, const std::complex<double> *,
                const int *, const int *, const int *, const int *, std::complex<double> *,
                const int *, const int *, const int *, int *);
  void pdsyevx_(const char *, const char *, const char *, const int *, double *,
                const int *, const int *, const int *, const double *, const double *,
                const int *, const int *, const double *, int *, int *, double *,
                const double *, double *, const int *, const int *, const int *, double *,
                const int *, int *, const int *, int *, int *, double *, int *);
#endif
}

namespace palace
{

namespace
{

// The failure of a LAPACK or ScaLAPACK call on any process: an illegal argument (info < 0)
// before a singular, or not positive definite, matrix (info > 0). Collective.
int Failure(int info, MPI_Comm comm)
{
  int codes[2] = {-std::min(info, 0), std::max(info, 0)};
  Mpi::GlobalMax(2, codes, comm);
  return codes[0] ? -codes[0] : codes[1];
}

}  // namespace

int BlockCyclicGrid::LocalCount(int n, int b, int p, int np)
{
  const int blocks = n / b, extra = blocks % np;
  return (blocks / np) * b + ((p < extra) ? b : (p == extra) ? n % b : 0);
}

std::array<int, 2> BlockCyclicGrid::Shape(int nranks, int n, int nproc)
{
#if defined(PALACE_WITH_SCALAPACK)
  if (nproc <= 0)
  {
    const double side = static_cast<double>(n) / kMinLocal;
    nproc = static_cast<int>(std::min<double>(nranks, std::max(1.0, side * side)));
  }
  nproc = std::clamp(nproc, 1, nranks);
#else
  MFEM_CONTRACT_VAR(nranks);
  MFEM_CONTRACT_VAR(n);
  nproc = 1;
#endif
  const int rows = static_cast<int>(std::sqrt(static_cast<double>(nproc)));
  return {rows, nproc / rows};
}

BlockCyclicGrid::BlockCyclicGrid(MPI_Comm comm, int n, int nproc, int mb)
  : comm(comm), n(n), mb(mb)
{
  const int rank = Mpi::Rank(comm);
  const auto shape = Shape(Mpi::Size(comm), n, nproc);
  nprow = shape[0];
  npcol = shape[1];
  if (rank < nprow * npcol)
  {
    myrow = rank / npcol;
    mycol = rank % npcol;
    mloc = LocalCount(n, mb, myrow, nprow);
    nloc = LocalCount(n, mb, mycol, npcol);
  }
}

template <typename T>
std::vector<T> BlockCyclicGrid::ScatterFromRoot(const std::vector<T> &full,
                                                bool row_major) const
{
  // Each local part as columns of its leading dimension, so that the counts are columns.
  const auto type = mpi::DataType<T>();
  auto send = [&](const std::vector<T> &part, int lld, int ncol, int to)
  {
    MPI_Datatype column;
    MPI_Type_contiguous(lld, type, &column);
    MPI_Type_commit(&column);
    MPI_Send(part.data(), std::max(1, ncol), column, to, 0, comm);
    MPI_Type_free(&column);
  };
  std::vector<T> local(LocalSize(), T(0.0));
  if (Mpi::Root(comm))
  {
    MFEM_VERIFY(full.size() == static_cast<std::size_t>(n) * n,
                "Wrong size of a matrix to distribute!");
    std::vector<T> block;
    for (int q = nprow * npcol - 1; q >= 0; q--)
    {
      const int pr = q / npcol, pc = q % npcol, mq = LocalCount(n, mb, pr, nprow),
                nq = LocalCount(n, mb, pc, npcol), lld = std::max(1, mq);
      auto &part = (q == 0) ? local : block;
      part.assign(static_cast<std::size_t>(lld) * std::max(1, nq), T(0.0));
      for (int jl = 0; jl < nq; jl++)
      {
        const auto j = static_cast<std::size_t>(GlobalIndex(jl, mb, pc, npcol));
        for (int il = 0; il < mq; il++)
        {
          const auto i = static_cast<std::size_t>(GlobalIndex(il, mb, pr, nprow));
          part[il + static_cast<std::size_t>(lld) * jl] =
              row_major ? full[i * n + j] : full[i + j * n];
        }
      }
      if (q > 0)
      {
        send(block, lld, nq, q);
      }
    }
  }
  else if (InGrid())
  {
    MPI_Datatype column;
    MPI_Type_contiguous(LeadingDim(), type, &column);
    MPI_Type_commit(&column);
    MPI_Recv(local.data(), std::max(1, nloc), column, 0, 0, comm, MPI_STATUS_IGNORE);
    MPI_Type_free(&column);
  }
  return local;
}

template <typename T>
std::vector<T> BlockCyclicGrid::GatherToRoot(const std::vector<T> &local) const
{
  // Each local part as columns of its leading dimension, so that the counts are columns.
  const auto type = mpi::DataType<T>();
  std::vector<T> full;
  if (n == 0)
  {
    return full;
  }
  MFEM_VERIFY(local.size() == LocalSize(), "Wrong size of a block cyclic matrix!");
  if (Mpi::Root(comm))
  {
    full.assign(static_cast<std::size_t>(n) * n, T(0.0));
    std::vector<T> block;
    for (int q = 0; q < nprow * npcol; q++)
    {
      const int pr = q / npcol, pc = q % npcol, mq = LocalCount(n, mb, pr, nprow),
                nq = LocalCount(n, mb, pc, npcol), lld = std::max(1, mq);
      const std::vector<T> *part = &local;
      if (q > 0)
      {
        block.resize(static_cast<std::size_t>(lld) * std::max(1, nq));
        MPI_Datatype column;
        MPI_Type_contiguous(lld, type, &column);
        MPI_Type_commit(&column);
        MPI_Recv(block.data(), std::max(1, nq), column, q, 0, comm, MPI_STATUS_IGNORE);
        MPI_Type_free(&column);
        part = &block;
      }
      for (int jl = 0; jl < nq; jl++)
      {
        const auto j = static_cast<std::size_t>(GlobalIndex(jl, mb, pc, npcol));
        for (int il = 0; il < mq; il++)
        {
          const auto i = static_cast<std::size_t>(GlobalIndex(il, mb, pr, nprow));
          full[i + j * n] = (*part)[il + static_cast<std::size_t>(lld) * jl];
        }
      }
    }
  }
  else if (InGrid())
  {
    MPI_Datatype column;
    MPI_Type_contiguous(LeadingDim(), type, &column);
    MPI_Type_commit(&column);
    MPI_Send(local.data(), std::max(1, nloc), column, 0, 0, comm);
    MPI_Type_free(&column);
  }
  return full;
}

template <typename T>
std::vector<T> BlockCyclicGrid::GatherColumnsToRoot(const std::vector<T> &local, int col0,
                                                    int ncols) const
{
  MFEM_VERIFY(col0 >= 0 && ncols >= 0 && col0 + ncols <= n,
              "Columns out of the range of a block cyclic matrix!");
  std::vector<T> cols;
  if (ncols == 0)
  {
    return cols;
  }
  MFEM_VERIFY(local.size() == LocalSize(), "Wrong size of a block cyclic matrix!");
  // The local columns [first, last) of process column pc among those gathered: the global
  // column of a local one grows with it. Each part is sent as columns of its leading
  // dimension, so that the counts are columns.
  auto range = [&](int pc)
  {
    const int nq = LocalCount(n, mb, pc, npcol);
    int first = 0;
    while (first < nq && GlobalIndex(first, mb, pc, npcol) < col0)
    {
      first++;
    }
    int last = first;
    while (last < nq && GlobalIndex(last, mb, pc, npcol) < col0 + ncols)
    {
      last++;
    }
    return std::array<int, 2>{first, last};
  };
  const auto type = mpi::DataType<T>();
  if (Mpi::Root(comm))
  {
    cols.assign(static_cast<std::size_t>(n) * ncols, T(0.0));
    std::vector<T> block;
    for (int q = 0; q < nprow * npcol; q++)
    {
      const int pr = q / npcol, pc = q % npcol, mq = LocalCount(n, mb, pr, nprow),
                lld = std::max(1, mq);
      const auto [first, last] = range(pc);
      if (last == first)
      {
        continue;
      }
      const T *part = local.data() + static_cast<std::size_t>(lld) * first;
      if (q > 0)
      {
        block.resize(static_cast<std::size_t>(lld) * (last - first));
        MPI_Datatype column;
        MPI_Type_contiguous(lld, type, &column);
        MPI_Type_commit(&column);
        MPI_Recv(block.data(), last - first, column, q, 0, comm, MPI_STATUS_IGNORE);
        MPI_Type_free(&column);
        part = block.data();
      }
      for (int jl = first; jl < last; jl++)
      {
        const auto j = static_cast<std::size_t>(GlobalIndex(jl, mb, pc, npcol) - col0);
        for (int il = 0; il < mq; il++)
        {
          const auto i = static_cast<std::size_t>(GlobalIndex(il, mb, pr, nprow));
          cols[i + j * n] = part[il + static_cast<std::size_t>(lld) * (jl - first)];
        }
      }
    }
  }
  else if (InGrid())
  {
    const auto [first, last] = range(mycol);
    if (last > first)
    {
      MPI_Datatype column;
      MPI_Type_contiguous(LeadingDim(), type, &column);
      MPI_Type_commit(&column);
      MPI_Send(local.data() + static_cast<std::size_t>(LeadingDim()) * first, last - first,
               column, 0, 0, comm);
      MPI_Type_free(&column);
    }
  }
  return cols;
}

void BlockCyclicGrid::AddFromRows(const std::vector<double> &rows, int row0, int nrows,
                                  int col0, int ncols, std::vector<double> &local,
                                  int chunk) const
{
  // Each process sends the entries of its rows to the processes of the grid which hold
  // them, in chunks of columns. The sender and the receiver of the entries of a pair of
  // processes traverse them by rows, then columns, so that only their values are sent.
  const int nranks = Mpi::Size(comm);
  std::vector<int> off(nranks), cnt(nranks);
  MPI_Allgather(&row0, 1, MPI_INT, off.data(), 1, MPI_INT, comm);
  MPI_Allgather(&nrows, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
  // The local rows of the grid in the rows of each process, [l0, l1).
  std::vector<int> l0(nranks, 0), l1(nranks, 0);
  for (int s = 0, l = 0; s < nranks && InGrid(); s++)
  {
    while (l < mloc && GlobalRow(l) < off[s])
    {
      l++;
    }
    l0[s] = l;
    while (l < mloc && GlobalRow(l) < off[s] + cnt[s])
    {
      l++;
    }
    l1[s] = l;
  }
  const int most =
      std::max({1, *std::ranges::max_element(cnt), LocalCount(n, mb, 0, nprow)});
  const int cols = std::max(1, chunk / most);
  const std::size_t lld = LeadingDim();
  std::vector<int> scnt(nranks), sdsp(nranks), rcnt(nranks), rdsp(nranks), pos;
  std::vector<double> send, recv;
  for (int c0 = col0; c0 < col0 + ncols; c0 += cols)
  {
    const int c1 = std::min(col0 + ncols, c0 + cols);
    std::ranges::fill(scnt, 0);
    for (int r = 0; r < nrows; r++)
    {
      for (int c = c0; c < c1; c++)
      {
        scnt[Owner(row0 + r, c)]++;
      }
    }
    // The local columns of the grid in [c0, c1), [m0, m1).
    int m0 = 0;
    while (InGrid() && m0 < nloc && GlobalCol(m0) < c0)
    {
      m0++;
    }
    int m1 = m0;
    while (InGrid() && m1 < nloc && GlobalCol(m1) < c1)
    {
      m1++;
    }
    for (int s = 0; s < nranks; s++)
    {
      rcnt[s] = (l1[s] - l0[s]) * (m1 - m0);
      sdsp[s] = (s == 0) ? 0 : sdsp[s - 1] + scnt[s - 1];
      rdsp[s] = (s == 0) ? 0 : rdsp[s - 1] + rcnt[s - 1];
    }
    send.resize(static_cast<std::size_t>(sdsp.back()) + scnt.back());
    recv.resize(static_cast<std::size_t>(rdsp.back()) + rcnt.back());
    pos = sdsp;
    for (int r = 0; r < nrows; r++)
    {
      const double *row = rows.data() + static_cast<std::size_t>(r) * ncols;
      for (int c = c0; c < c1; c++)
      {
        send[pos[Owner(row0 + r, c)]++] = row[c - col0];
      }
    }
    MPI_Alltoallv(send.data(), scnt.data(), sdsp.data(), MPI_DOUBLE, recv.data(),
                  rcnt.data(), rdsp.data(), MPI_DOUBLE, comm);
    for (int s = 0; s < nranks; s++)
    {
      const double *v = recv.data() + rdsp[s];
      for (int l = l0[s]; l < l1[s]; l++)
      {
        for (int m = m0; m < m1; m++)
        {
          local[l + lld * m] += *v++;
        }
      }
    }
  }
}

template <typename T>
std::vector<T> ReleaseTrailing(MPI_Comm comm, const BlockCyclicGrid *from,
                               const std::vector<T> &F, int offset,
                               const BlockCyclicGrid &to)
{
  std::vector<std::vector<GridEntry<T>>> out(Mpi::Size(comm));
  if (from && from->InGrid())
  {
    const int ld = from->LeadingDim();
    for (int c = 0; c < from->LocalCols(); c++)
    {
      const int b = from->GlobalCol(c) - offset;
      for (int r = 0; b >= 0 && r < from->LocalRows(); r++)
      {
        const int a = from->GlobalRow(r) - offset;
        if (a >= b)
        {
          const T &v = F[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld];
          out[to.Owner(a, b)].push_back({a, b, v});
          if (a != b)
          {
            out[to.Owner(b, a)].push_back({b, a, v});
          }
        }
      }
    }
  }
  const auto in = mpi::Exchange(comm, std::move(out));
  std::vector<T> local(to.LocalSize(), T(0.0));
  for (const auto &e : in)
  {
    local[to.LocalIndex(e.a, e.b)] = e.v;
  }
  return local;
}

template std::vector<double> ReleaseTrailing(MPI_Comm, const BlockCyclicGrid *,
                                             const std::vector<double> &, int,
                                             const BlockCyclicGrid &);
template std::vector<std::complex<double>>
ReleaseTrailing(MPI_Comm, const BlockCyclicGrid *,
                const std::vector<std::complex<double>> &, int, const BlockCyclicGrid &);

BlacsContext::BlacsContext(const BlockCyclicGrid &grid) : grid(grid)
{
#if defined(PALACE_WITH_SCALAPACK)
  system = Csys2blacs_handle(grid.GetComm());
  ctxt = system;
  Cblacs_gridinit(&ctxt, "Row", grid.NumProcessRows(), grid.NumProcessCols());
#endif
}

BlacsContext::~BlacsContext()
{
#if defined(PALACE_WITH_SCALAPACK)
  if (grid.InGrid())
  {
    Cblacs_gridexit(ctxt);
  }
  Cfree_blacs_system_handle(system);
#endif
}

template <typename T>
BlockCyclicFactorization<T>::BlockCyclicFactorization(const BlockCyclicGrid &grid)
  : grid(grid), blacs(grid)
{
}

template <typename T>
void BlockCyclicFactorization<T>::Factor(std::vector<T> &A)
{
  constexpr bool real = std::is_same_v<T, double>;
  const int n = grid.Size();
  MFEM_VERIFY(A.size() == grid.LocalSize(), "Wrong size of a block cyclic matrix!");
  factors = &A;
  int info = 0;
  if (grid.InGrid() && n > 0)
  {
#if defined(PALACE_WITH_SCALAPACK)
    const int mb = grid.BlockSize(), lld = grid.LeadingDim(), izero = 0, ione = 1,
              ctxt = blacs.Context();
    descinit_(desc.data(), &n, &n, &mb, &mb, &izero, &izero, &ctxt, &lld, &info);
    if (info == 0)
    {
      if constexpr (real)
      {
        pdpotrf_("L", &n, A.data(), &ione, &ione, desc.data(), &info);
      }
      else
      {
        ipiv.assign(grid.LocalRows() + mb, 0);
        pzgetrf_(&n, &n, A.data(), &ione, &ione, desc.data(), ipiv.data(), &info);
      }
    }
#else
    if constexpr (real)
    {
      dpotrf_("L", &n, A.data(), &n, &info);
    }
    else
    {
      ipiv.assign(n, 0);
      zgetrf_(&n, &n, A.data(), &n, ipiv.data(), &info);
    }
#endif
  }
  info = Failure(info, grid.GetComm());
  MFEM_VERIFY(info == 0, "Dense " << (real ? "Cholesky" : "LU")
                                  << " factorization failed (info = " << info << ")!");
}

template <typename T>
void BlockCyclicFactorization<T>::Solve(std::vector<T> &b, int nb) const
{
  constexpr bool real = std::is_same_v<T, double>;
  const int n = grid.Size();
  if (n == 0 || nb == 0)
  {
    return;
  }
  MPI_Comm comm = grid.GetComm();
#if defined(PALACE_WITH_SCALAPACK)
  // The right-hand sides go to the first column of the grid, which holds the rows of B
  // (one block column), and the solutions back to rank 0.
  const int lld = grid.LeadingDim();
  std::vector<T> B = grid.ScatterToFirstColumn(b, nb);
  int info = 0;
  if (grid.InGrid())
  {
    const int mb = grid.BlockSize(), izero = 0, ione = 1, ctxt = blacs.Context();
    std::array<int, 9> descb{};
    descinit_(descb.data(), &n, &nb, &mb, &nb, &izero, &izero, &ctxt, &lld, &info);
    if (info == 0)
    {
      if constexpr (real)
      {
        pdpotrs_("L", &n, &nb, factors->data(), &ione, &ione, desc.data(), B.data(), &ione,
                 &ione, descb.data(), &info);
      }
      else
      {
        pzgetrs_("N", &n, &nb, factors->data(), &ione, &ione, desc.data(), ipiv.data(),
                 B.data(), &ione, &ione, descb.data(), &info);
      }
    }
  }
  info = Failure(info, comm);
  MFEM_VERIFY(info == 0, "Dense solve failed (info = " << info << ")!");
  grid.GatherFromFirstColumn(B, nb, b);
#else
  if (Mpi::Root(comm))
  {
    int info = 0;
    if constexpr (real)
    {
      dpotrs_("L", &n, &nb, factors->data(), &n, b.data(), &n, &info);
    }
    else
    {
      zgetrs_("N", &n, &nb, factors->data(), &n, ipiv.data(), b.data(), &n, &info);
    }
    MFEM_VERIFY(info == 0, "Dense solve failed (info = " << info << ")!");
  }
#endif
}

bool PositiveDefinite(const BlockCyclicGrid &grid, std::vector<double> &A)
{
  const int n = grid.Size();
  MFEM_VERIFY(A.size() == grid.LocalSize(), "Wrong size of a block cyclic matrix!");
  int info = 0;
#if defined(PALACE_WITH_SCALAPACK)
  const BlacsContext blacs(grid);
  if (grid.InGrid() && n > 0)
  {
    const int mb = grid.BlockSize(), lld = grid.LeadingDim(), izero = 0, ione = 1,
              ctxt = blacs.Context();
    std::array<int, 9> desc{};
    descinit_(desc.data(), &n, &n, &mb, &mb, &izero, &izero, &ctxt, &lld, &info);
    if (info == 0)
    {
      pdpotrf_("L", &n, A.data(), &ione, &ione, desc.data(), &info);
    }
  }
#else
  if (grid.InGrid() && n > 0)
  {
    dpotrf_("L", &n, A.data(), &n, &info);
  }
#endif
  // info > 0: a leading minor is not positive definite.
  info = Failure(info, grid.GetComm());
  MFEM_VERIFY(info >= 0, "Dense Cholesky factorization failed (info = " << info << ")!");
  return info == 0;
}

double LeastEigenvalue(const BlockCyclicGrid &grid, std::vector<double> &A)
{
  const int n = grid.Size();
  MFEM_VERIFY(A.size() == grid.LocalSize(), "Wrong size of a block cyclic matrix!");
  const int one = 1;
  const double zero = 0.0;
  int found = 1, info = 0, lwork = -1, liwork = -1;
  double z = 0.0;
  // W needs n entries even for one eigenvalue (the bisection stores the whole bracket).
  std::vector<double> w(std::max(n, 1), 0.0), work(3);
  std::vector<int> iwork(1);
#if defined(PALACE_WITH_SCALAPACK)
  const BlacsContext blacs(grid);
  if (grid.InGrid() && n > 0)
  {
    // The least eigenvalue only, without eigenvectors (Z is not referenced). The workspace
    // query also writes WORK(1:3), the tolerance and bounds that rank 0 broadcasts.
    const int mb = grid.BlockSize(), lld = grid.LeadingDim(), izero = 0,
              ctxt = blacs.Context(),
              nprocs = grid.NumProcessRows() * grid.NumProcessCols();
    std::array<int, 9> desc{};
    descinit_(desc.data(), &n, &n, &mb, &mb, &izero, &izero, &ctxt, &lld, &info);
    const double orfac = 1.0e-3;
    int nz = 0;
    std::vector<int> ifail(n), iclustr(2 * nprocs);
    std::vector<double> gap(nprocs);
    for (int pass = 0; pass < 2 && info == 0; pass++)
    {
      pdsyevx_("N", "I", "L", &n, A.data(), &one, &one, desc.data(), &zero, &zero, &one,
               &one, &zero, &found, &nz, w.data(), &orfac, &z, &one, &one, desc.data(),
               work.data(), &lwork, iwork.data(), &liwork, ifail.data(), iclustr.data(),
               gap.data(), &info);
      if (pass == 0)
      {
        lwork = static_cast<int>(work[0]);
        liwork = iwork[0];
        work.resize(lwork);
        iwork.resize(liwork);
      }
    }
  }
#else
  if (grid.InGrid() && n > 0)
  {
    std::vector<int> isuppz(2);
    for (int pass = 0; pass < 2 && info == 0; pass++)
    {
      dsyevr_("N", "I", "L", &n, A.data(), &n, &zero, &zero, &one, &one, &zero, &found,
              w.data(), &z, &one, isuppz.data(), work.data(), &lwork, iwork.data(), &liwork,
              &info);
      if (pass == 0)
      {
        lwork = static_cast<int>(work[0]);
        liwork = iwork[0];
        work.resize(lwork);
        iwork.resize(liwork);
      }
    }
  }
#endif
  int failed = (info != 0 || (n > 0 && grid.InGrid() && found != 1));
  Mpi::GlobalMax(1, &failed, grid.GetComm());
  MFEM_VERIFY(!failed,
              "Dense symmetric eigenvalue computation failed (info = " << info << ")!");
  // The grid includes rank 0, which holds the eigenvalue.
  Mpi::Broadcast(1, w.data(), 0, grid.GetComm());
  return (n > 0) ? w[0] : 0.0;
}

template <typename T>
std::vector<T> BlockCyclicGrid::ScatterToFirstColumn(const std::vector<T> &b, int nb) const
{
  const std::size_t size = static_cast<std::size_t>(n) * nb;
  std::vector<T> all(size);
  if (Mpi::Root(comm))
  {
    std::copy(b.begin(), b.begin() + static_cast<std::ptrdiff_t>(size), all.begin());
  }
  MPI_Bcast(all.data(), static_cast<int>(size), mpi::DataType<T>(), 0, comm);
  const bool first_col = InGrid() && mycol == 0;
  const std::size_t lld = LeadingDim();
  std::vector<T> B(first_col ? lld * nb : 1);
  if (first_col)
  {
    for (int k = 0; k < nb; k++)
    {
      for (int il = 0; il < mloc; il++)
      {
        B[il + lld * k] = all[GlobalRow(il) + static_cast<std::size_t>(n) * k];
      }
    }
  }
  return B;
}

template <typename T>
void BlockCyclicGrid::GatherFromFirstColumn(const std::vector<T> &B, int nb,
                                            std::vector<T> &b) const
{
  const std::size_t size = static_cast<std::size_t>(n) * nb;
  std::vector<T> all(size, T(0.0));
  if (InGrid() && mycol == 0)
  {
    const std::size_t lld = LeadingDim();
    for (int k = 0; k < nb; k++)
    {
      for (int il = 0; il < mloc; il++)
      {
        all[GlobalRow(il) + static_cast<std::size_t>(n) * k] = B[il + lld * k];
      }
    }
  }
  const bool root = Mpi::Root(comm);
  MPI_Reduce(root ? MPI_IN_PLACE : all.data(), all.data(), static_cast<int>(size),
             mpi::DataType<T>(), MPI_SUM, 0, comm);
  if (root)
  {
    std::copy(all.begin(), all.end(), b.begin());
  }
}

template std::vector<double> BlockCyclicGrid::ScatterFromRoot(const std::vector<double> &,
                                                              bool) const;
template std::vector<std::complex<double>>
BlockCyclicGrid::ScatterFromRoot(const std::vector<std::complex<double>> &, bool) const;
template std::vector<double>
BlockCyclicGrid::GatherToRoot(const std::vector<double> &) const;
template std::vector<std::complex<double>>
BlockCyclicGrid::GatherToRoot(const std::vector<std::complex<double>> &) const;
template std::vector<double>
BlockCyclicGrid::GatherColumnsToRoot(const std::vector<double> &, int, int) const;
template std::vector<std::complex<double>>
BlockCyclicGrid::GatherColumnsToRoot(const std::vector<std::complex<double>> &, int,
                                     int) const;
template std::vector<double>
BlockCyclicGrid::ScatterToFirstColumn(const std::vector<double> &, int) const;
template std::vector<std::complex<double>>
BlockCyclicGrid::ScatterToFirstColumn(const std::vector<std::complex<double>> &, int) const;
template void BlockCyclicGrid::GatherFromFirstColumn(const std::vector<double> &, int,
                                                     std::vector<double> &) const;
template void
BlockCyclicGrid::GatherFromFirstColumn(const std::vector<std::complex<double>> &, int,
                                       std::vector<std::complex<double>> &) const;

template class BlockCyclicFactorization<double>;
template class BlockCyclicFactorization<std::complex<double>>;

}  // namespace palace
