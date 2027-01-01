// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "lowertriangle.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <random>
#include <utility>
#include "linalg/blockcyclic.hpp"
#include "utils/communication.hpp"

extern "C"
{
  void dgemm_(const char *, const char *, const int *, const int *, const int *,
              const double *, const double *, const int *, const double *, const int *,
              const double *, double *, const int *);
  void dgeqrf_(const int *, const int *, double *, const int *, double *, double *,
               const int *, int *);
  void dorgqr_(const int *, const int *, const int *, double *, const int *, const double *,
               double *, const int *, int *);
  void dsyev_(const char *, const char *, const int *, double *, const int *, double *,
              double *, const int *, int *);
}

namespace palace
{

namespace
{

// f(i, j, a) for the entries of local row i of A with global column j <= global row.
template <typename F>
void ForEachLowerEntry(const mfem::HypreParMatrix &A, int i, F &&f)
{
  auto *parcsr = (hypre_ParCSRMatrix *)const_cast<mfem::HypreParMatrix &>(A);
  const hypre_CSRMatrix *diag = hypre_ParCSRMatrixDiag(parcsr);
  const hypre_CSRMatrix *offd = hypre_ParCSRMatrixOffd(parcsr);
  const HYPRE_BigInt *cmap = hypre_ParCSRMatrixColMapOffd(parcsr);
  const HYPRE_BigInt row = hypre_ParCSRMatrixFirstRowIndex(parcsr) + i;
  const HYPRE_BigInt col0 = hypre_ParCSRMatrixFirstColDiag(parcsr);
  for (HYPRE_Int k = diag->i[i]; k < diag->i[i + 1]; k++)
  {
    const HYPRE_BigInt j = col0 + diag->j[k];
    if (j <= row)
    {
      f(row, j, diag->data[k]);
    }
  }
  for (HYPRE_Int k = offd->i ? offd->i[i] : 0; offd->i && k < offd->i[i + 1]; k++)
  {
    const HYPRE_BigInt j = cmap[offd->j[k]];
    if (j <= row)
    {
      f(row, j, offd->data[k]);
    }
  }
}

}  // namespace

std::vector<HYPRE_BigInt> OwnerValues(MPI_Comm comm, HYPRE_BigInt tstart,
                                      const std::vector<HYPRE_BigInt> &value,
                                      const std::vector<int> &cols)
{
  const int nranks = Mpi::Size(comm);
  const HYPRE_BigInt tend = tstart + static_cast<HYPRE_BigInt>(value.size());
  std::vector<HYPRE_BigInt> starts(nranks);
  MPI_Allgather(&tstart, 1, HYPRE_MPI_BIG_INT, starts.data(), 1, HYPRE_MPI_BIG_INT, comm);
  auto owner = [&](HYPRE_BigInt j)
  {
    return static_cast<int>(std::upper_bound(starts.begin(), starts.end(), j) -
                            starts.begin()) -
           1;
  };
  std::vector<std::vector<HYPRE_BigInt>> req(nranks);
  for (int c : cols)
  {
    const HYPRE_BigInt j = c - 1;
    if (j < tstart || j >= tend)
    {
      req[owner(j)].push_back(j);
    }
  }
  std::vector<int> scnt(nranks), sdisp(nranks, 0), rcnt(nranks), rdisp(nranks, 0);
  std::vector<HYPRE_BigInt> sbuf;
  for (int r = 0; r < nranks; r++)
  {
    std::sort(req[r].begin(), req[r].end());
    req[r].erase(std::unique(req[r].begin(), req[r].end()), req[r].end());
    scnt[r] = static_cast<int>(req[r].size());
    sdisp[r] = static_cast<int>(sbuf.size());
    sbuf.insert(sbuf.end(), req[r].begin(), req[r].end());
  }
  MPI_Alltoall(scnt.data(), 1, MPI_INT, rcnt.data(), 1, MPI_INT, comm);
  for (int r = 1; r < nranks; r++)
  {
    rdisp[r] = rdisp[r - 1] + rcnt[r - 1];
  }
  std::vector<HYPRE_BigInt> rbuf(rdisp[nranks - 1] + rcnt[nranks - 1]);
  MPI_Alltoallv(sbuf.data(), scnt.data(), sdisp.data(), HYPRE_MPI_BIG_INT, rbuf.data(),
                rcnt.data(), rdisp.data(), HYPRE_MPI_BIG_INT, comm);
  for (auto &j : rbuf)
  {
    j = value[j - tstart];
  }
  std::vector<HYPRE_BigInt> ans(sbuf.size());
  MPI_Alltoallv(rbuf.data(), rcnt.data(), rdisp.data(), HYPRE_MPI_BIG_INT, ans.data(),
                scnt.data(), sdisp.data(), HYPRE_MPI_BIG_INT, comm);
  std::vector<HYPRE_BigInt> v(cols.size());
  for (std::size_t q = 0; q < cols.size(); q++)
  {
    const HYPRE_BigInt j = cols[q] - 1;
    if (j >= tstart && j < tend)
    {
      v[q] = value[j - tstart];
    }
    else
    {
      const int r = owner(j);
      v[q] = ans[sdisp[r] +
                 (std::lower_bound(req[r].begin(), req[r].end(), j) - req[r].begin())];
    }
  }
  return v;
}

void LowerTrianglePattern(const std::vector<const mfem::HypreParMatrix *> &A,
                          std::vector<int> &irn, std::vector<int> &jcn,
                          std::vector<std::vector<double>> &vals, std::vector<int> &row_ptr)
{
  const mfem::HypreParMatrix *A0 = nullptr;
  for (const auto *X : A)
  {
    if (X)
    {
      MFEM_VERIFY(!A0 || (X->Height() == A0->Height() &&
                          X->GetRowStarts()[0] == A0->GetRowStarts()[0]),
                  "Matrices of a pattern must have the same row distribution!");
      A0 = A0 ? A0 : X;
      X->HostRead();
    }
  }
  MFEM_VERIFY(A0, "LowerTrianglePattern needs a matrix!");
  MFEM_VERIFY(A0->GetGlobalNumRows() <= std::numeric_limits<int>::max(),
              "LowerTrianglePattern needs fewer than 2^31 unknowns (32-bit indices)!");
  const int n = A0->Height();
  const HYPRE_BigInt row0 = A0->GetRowStarts()[0];
  // Two passes over the rows (count, then fill) to allocate the pattern exactly.
  std::vector<std::pair<HYPRE_BigInt, int>> row;  // (column, matrix)
  std::vector<double> rv;
  auto gather = [&](int i)
  {
    row.clear();
    rv.clear();
    for (std::size_t p = 0; p < A.size(); p++)
    {
      if (A[p])
      {
        ForEachLowerEntry(*A[p], i,
                          [&](HYPRE_BigInt, HYPRE_BigInt j, double a)
                          {
                            row.emplace_back(j, static_cast<int>(p));
                            rv.push_back(a);
                          });
      }
    }
  };
  std::vector<int> perm;
  auto sorted = [&]()
  {
    perm.resize(row.size());
    for (std::size_t q = 0; q < perm.size(); q++)
    {
      perm[q] = static_cast<int>(q);
    }
    std::sort(perm.begin(), perm.end(),
              [&](int a, int b) { return row[a].first < row[b].first; });
  };
  row_ptr.assign(n + 1, 0);
  for (int i = 0; i < n; i++)
  {
    gather(i);
    sorted();
    int m = 0;
    for (std::size_t q = 0; q < perm.size(); q++)
    {
      m += (q == 0 || row[perm[q]].first != row[perm[q - 1]].first);
    }
    row_ptr[i + 1] = row_ptr[i] + m;
  }
  const std::size_t nnz = row_ptr[n];
  irn.assign(nnz, 0);
  jcn.assign(nnz, 0);
  vals.assign(A.size(), {});
  for (std::size_t p = 0; p < A.size(); p++)
  {
    if (A[p])
    {
      vals[p].assign(nnz, 0.0);
    }
  }
  for (int i = 0; i < n; i++)
  {
    gather(i);
    sorted();
    int pos = row_ptr[i] - 1;
    for (std::size_t q = 0; q < perm.size(); q++)
    {
      const auto [j, p] = row[perm[q]];
      if (q == 0 || j != row[perm[q - 1]].first)
      {
        pos++;
        irn[pos] = static_cast<int>(row0 + i + 1);
        jcn[pos] = static_cast<int>(j + 1);
      }
      vals[p][pos] += rv[perm[q]];
    }
  }
  for (const auto *X : A)
  {
    if (X)
    {
      X->HypreRead();
    }
  }
}

namespace
{

template <typename T>
void AddToPatternT(const mfem::HypreParMatrix &X, T a, const std::vector<int> &row_ptr,
                   const std::vector<int> &jcn, std::vector<T> &val)
{
  X.HostRead();
  for (int i = 0; i < X.Height(); i++)
  {
    const auto first = jcn.begin() + row_ptr[i], last = jcn.begin() + row_ptr[i + 1];
    ForEachLowerEntry(X, i,
                      [&](HYPRE_BigInt, HYPRE_BigInt j, double x)
                      {
                        const auto it =
                            std::lower_bound(first, last, static_cast<int>(j + 1));
                        if (it != last && *it == j + 1)
                        {
                          val[it - jcn.begin()] += a * x;
                        }
                        else
                        {
                          MFEM_VERIFY(x == 0.0, "Entry outside of the sparsity pattern!");
                        }
                      });
  }
  X.HypreRead();
}

}  // namespace

void AddToPattern(const mfem::HypreParMatrix &X, double a, const std::vector<int> &row_ptr,
                  const std::vector<int> &jcn, std::vector<double> &val)
{
  AddToPatternT(X, a, row_ptr, jcn, val);
}

void AddToPattern(const mfem::HypreParMatrix &X, std::complex<double> a,
                  const std::vector<int> &row_ptr, const std::vector<int> &jcn,
                  std::vector<std::complex<double>> &val)
{
  AddToPatternT(X, a, row_ptr, jcn, val);
}

SideSystem::SideSystem(const std::vector<const mfem::HypreParMatrix *> &parts_in,
                       const std::vector<char> &keep)
{
  const mfem::HypreParMatrix *A0 = nullptr;
  for (const auto *X : parts_in)
  {
    A0 = A0 ? A0 : X;
  }
  MFEM_VERIFY(A0, "SideSystem needs a matrix!");
  comm = A0->GetComm();
  const int nt = A0->Height();
  MFEM_VERIFY(keep.size() == static_cast<std::size_t>(nt),
              "SideSystem needs one flag per local true DOF!");
  tstart = A0->GetRowStarts()[0];
  index.assign(nt, -1);
  for (int i = 0; i < nt; i++)
  {
    if (keep[i])
    {
      rows.push_back(i);
    }
  }
  HYPRE_BigInt nloc = static_cast<HYPRE_BigInt>(rows.size()), off = 0;
  MPI_Exscan(&nloc, &off, 1, HYPRE_MPI_BIG_INT, MPI_SUM, comm);
  off = Mpi::Root(comm) ? 0 : off;
  MPI_Allreduce(&nloc, &n_glob, 1, HYPRE_MPI_BIG_INT, MPI_SUM, comm);
  for (std::size_t q = 0; q < rows.size(); q++)
  {
    index[rows[q]] = off + static_cast<HYPRE_BigInt>(q);
  }

  // The pattern without the entries of pinned rows and columns.
  std::vector<int> t_irn, t_jcn, t_ptr;
  std::vector<std::vector<double>> vals;
  LowerTrianglePattern(parts_in, t_irn, t_jcn, vals, t_ptr);
  const auto col_index = OwnerValues(comm, tstart, index, t_jcn);
  parts.assign(parts_in.size(), {});
  for (int i = 0; i < nt; i++)
  {
    for (int q = t_ptr[i]; index[i] >= 0 && q < t_ptr[i + 1]; q++)
    {
      if (col_index[q] >= 0)
      {
        kept.push_back(q);
        irn.push_back(static_cast<int>(index[i] + 1));
        jcn.push_back(static_cast<int>(col_index[q] + 1));
        for (std::size_t p = 0; p < parts.size(); p++)
        {
          if (!vals[p].empty())
          {
            parts[p].push_back(vals[p][q]);
          }
        }
      }
    }
  }
  row_ptr = std::move(t_ptr);
  tdof_jcn = std::move(t_jcn);
}

std::vector<HYPRE_BigInt> SideSystem::Indices(const std::vector<HYPRE_BigInt> &tdofs) const
{
  const HYPRE_BigInt tend = tstart + static_cast<HYPRE_BigInt>(index.size());
  std::vector<HYPRE_BigInt> out(tdofs.size(), -1);
  for (std::size_t q = 0; q < tdofs.size(); q++)
  {
    if (tdofs[q] >= tstart && tdofs[q] < tend)
    {
      out[q] = index[tdofs[q] - tstart];
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, out.data(), static_cast<int>(out.size()), HYPRE_MPI_BIG_INT,
                MPI_MAX, comm);
  return out;
}

template <typename T>
std::vector<T> SideSystem::Values(const std::vector<T> &coef) const
{
  MFEM_VERIFY(coef.size() == parts.size(), "SideSystem: one coefficient per part!");
  std::vector<T> v(irn.size(), T(0.0));
  for (std::size_t p = 0; p < parts.size(); p++)
  {
    for (std::size_t q = 0; q < parts[p].size(); q++)
    {
      v[q] += coef[p] * parts[p][q];
    }
  }
  return v;
}

template <typename T>
void SideSystem::AddPartT(const mfem::HypreParMatrix &X, T a, std::vector<T> &val) const
{
  std::vector<T> full(tdof_jcn.size(), T(0.0));
  AddToPatternT(X, a, row_ptr, tdof_jcn, full);
  for (std::size_t k = 0; k < kept.size(); k++)
  {
    val[k] += full[kept[k]];
  }
}

void SideSystem::AddPart(const mfem::HypreParMatrix &X, double a,
                         std::vector<double> &val) const
{
  AddPartT(X, a, val);
}

void SideSystem::AddPart(const mfem::HypreParMatrix &X, std::complex<double> a,
                         std::vector<std::complex<double>> &val) const
{
  AddPartT(X, a, val);
}

template std::vector<double> SideSystem::Values(const std::vector<double> &) const;
template std::vector<std::complex<double>>
SideSystem::Values(const std::vector<std::complex<double>> &) const;

std::array<long long, 2> TriangleEntry(long long n, long long e)
{
  long long lo = 0, hi = std::max(n, 1LL);
  while (hi - lo > 1)
  {
    const long long mid = (lo + hi) / 2;
    (TriangleColumnStart(n, mid) <= e ? lo : hi) = mid;
  }
  return {lo + (e - TriangleColumnStart(n, lo)), lo};
}

std::array<long long, 2> TriangleShare(long long n, MPI_Comm comm)
{
  const long long total = TriangleSize(n), p = Mpi::Size(comm), r = Mpi::Rank(comm);
  return {total * r / p, total * (r + 1) / p};
}

std::vector<long long> TriangleShareSizes(long long n, MPI_Comm comm)
{
  const long long total = TriangleSize(n), p = Mpi::Size(comm);
  std::vector<long long> size(p);
  for (long long r = 0; r < p; r++)
  {
    size[r] = total * (r + 1) / p - total * r / p;
  }
  return size;
}

template <typename T>
void ToRoot(MPI_Comm comm, const std::vector<T> &x, const std::vector<long long> &size,
            std::size_t chunk, const std::function<void(const T *, std::size_t)> &write)
{
  const auto type = mpi::DataType<T>();
  const std::size_t per = std::max<std::size_t>(1, chunk);
  if (!Mpi::Root(comm))
  {
    for (std::size_t i = 0; i < x.size(); i += per)
    {
      MPI_Send(x.data() + i, static_cast<int>(std::min(per, x.size() - i)), type, 0, 0,
               comm);
    }
    return;
  }
  // The chunks of another process as it sends them, until it has sent its part.
  std::vector<T> buf;
  for (std::size_t q = 0; q < size.size(); q++)
  {
    for (std::size_t i = 0; i < static_cast<std::size_t>(size[q]);)
    {
      const std::size_t n = std::min(per, static_cast<std::size_t>(size[q]) - i);
      const T *y = x.data() + i;
      if (q > 0)
      {
        buf.resize(n);
        MPI_Recv(buf.data(), static_cast<int>(n), type, static_cast<int>(q), 0, comm,
                 MPI_STATUS_IGNORE);
        y = buf.data();
      }
      write(y, n);
      i += n;
    }
  }
}

template void ToRoot<double>(MPI_Comm, const std::vector<double> &,
                             const std::vector<long long> &, std::size_t,
                             const std::function<void(const double *, std::size_t)> &);
template void ToRoot<std::complex<double>>(
    MPI_Comm, const std::vector<std::complex<double>> &, const std::vector<long long> &,
    std::size_t, const std::function<void(const std::complex<double> *, std::size_t)> &);

template <typename T>
void RedistributeTriangle(MPI_Comm comm, long long n,
                          const std::function<void(long long, long long, T *)> &read,
                          const std::vector<std::vector<std::pair<int, double>>> &to,
                          const std::function<int(int, int)> &owner,
                          const std::function<std::size_t(int, int)> &index,
                          std::vector<T> &y)
{
  const auto range = TriangleShare(n, comm);
  const long long e0 = range[0], e1 = range[1];
  const auto first = TriangleEntry(n, e0);
  long long a = first[0], b = first[1];
  std::vector<T> buf;
  SendEntries<T>(
      comm, (e1 - e0 + kTriangleChunk - 1) / kTriangleChunk,
      [&](long long round, auto &add)
      {
        const long long e = e0 + round * kTriangleChunk;
        buf.resize(
            static_cast<std::size_t>(std::max(0LL, std::min(e1, e + kTriangleChunk) - e)));
        if (!buf.empty())
        {
          read(e, static_cast<long long>(buf.size()), buf.data());
        }
        for (const T v : buf)
        {
          if (to.empty())
          {
            add(static_cast<int>(a), static_cast<int>(b), v);
            if (a != b)
            {
              add(static_cast<int>(b), static_cast<int>(a), v);
            }
          }
          else
          {
            for (const auto &[g, cg] : to[a])
            {
              for (const auto &[h, ch] : to[b])
              {
                add(g, h, (cg * ch) * v);
                if (a != b)
                {
                  add(h, g, (cg * ch) * v);
                }
              }
            }
          }
          if (++a == n)
          {
            a = ++b;
          }
        }
      },
      owner, index, y);
}

template void RedistributeTriangle<double>(
    MPI_Comm, long long, const std::function<void(long long, long long, double *)> &,
    const std::vector<std::vector<std::pair<int, double>>> &,
    const std::function<int(int, int)> &, const std::function<std::size_t(int, int)> &,
    std::vector<double> &);
template void RedistributeTriangle<std::complex<double>>(
    MPI_Comm, long long,
    const std::function<void(long long, long long, std::complex<double> *)> &,
    const std::vector<std::vector<std::pair<int, double>>> &,
    const std::function<int(int, int)> &, const std::function<std::size_t(int, int)> &,
    std::vector<std::complex<double>> &);

template <typename T>
std::vector<T> ShareFromGrid(const BlockCyclicGrid &grid, const std::vector<T> &local,
                             long long lead)
{
  MPI_Comm comm = grid.GetComm();
  const long long n = (lead >= 0) ? lead : grid.Size();
  MFEM_VERIFY(n <= grid.Size(), "A leading block larger than the matrix on its grid!");
  const int rank = Mpi::Rank(comm);
  // The first entry of the share of each process, to find the owner of an entry.
  const auto size = TriangleShareSizes(n, comm);
  std::vector<long long> start(size.size() + 1, 0);
  std::partial_sum(size.begin(), size.end(), start.begin() + 1);
  std::vector<T> y(static_cast<std::size_t>(start[rank + 1] - start[rank]), T(0.0));
  auto entry = [n](int g, int h) { return TriangleColumnStart(n, h) + (g - h); };
  // The local entries of the block on or below the diagonal, in rounds of local columns.
  const int mloc = grid.LocalRows(), nloc = grid.LocalCols();
  const std::size_t lld = grid.LeadingDim();
  const long long cols = std::max(1LL, kTriangleChunk / std::max(1, mloc));
  SendEntries<T>(
      comm, (nloc + cols - 1) / cols,
      [&](long long round, auto &add)
      {
        for (long long jl = round * cols;
             jl < std::min<long long>(nloc, (round + 1) * cols); jl++)
        {
          const int h = grid.GlobalCol(static_cast<int>(jl));
          for (int il = 0; il < mloc && h < n; il++)
          {
            const int g = grid.GlobalRow(il);
            if (g >= h && g < n)
            {
              add(g, h, local[il + lld * static_cast<std::size_t>(jl)]);
            }
          }
        }
      },
      [&](int g, int h)
      {
        return static_cast<int>(std::upper_bound(start.begin(), start.end(), entry(g, h)) -
                                start.begin() - 1);
      },
      [&](int g, int h) { return static_cast<std::size_t>(entry(g, h) - start[rank]); }, y);
  return y;
}

template std::vector<double> ShareFromGrid(const BlockCyclicGrid &,
                                           const std::vector<double> &, long long);
template std::vector<std::complex<double>>
ShareFromGrid(const BlockCyclicGrid &, const std::vector<std::complex<double>> &,
              long long);

namespace
{

// The most values of a reduction over the processes at a time.
constexpr std::size_t kPiece = std::size_t(1) << 26;

// Y += A X by the share of this process of the lower triangle of the symmetric n x n
// matrix A, whose entries are entry(s) of those s of the share, for X and Y (n x m by
// rows).
template <typename T, typename S, typename Entry>
void ShareAddMult(MPI_Comm comm, long long n, const std::vector<S> &share, const T *X, T *Y,
                  int m, Entry entry)
{
  if (share.empty())
  {
    return;
  }
  auto [a, b] = TriangleEntry(n, TriangleShare(n, comm)[0]);
  for (const auto &s : share)
  {
    const T v = entry(s);
    T *ya = Y + a * m;
    const T *xb = X + b * m;
    for (int k = 0; k < m; k++)
    {
      ya[k] += v * xb[k];
    }
    if (a != b)
    {
      T *yb = Y + b * m;
      const T *xa = X + a * m;
      for (int k = 0; k < m; k++)
      {
        yb[k] += v * xa[k];
      }
    }
    if (++a == n)
    {
      a = ++b;
    }
  }
}

// Y = A X summed over the processes of comm, for X (n x m by rows) on every process.
template <typename T, typename S, typename Entry>
std::vector<T> SharedProduct(MPI_Comm comm, long long n, const std::vector<S> &share,
                             const std::vector<T> &X, int m, Entry entry)
{
  std::vector<T> Y(X.size(), T(0.0));
  ShareAddMult(comm, n, share, X.data(), Y.data(), m, entry);
  for (std::size_t q = 0; q < Y.size(); q += kPiece)
  {
    Mpi::GlobalSum(static_cast<int>(std::min(kPiece, Y.size() - q)), Y.data() + q, comm);
  }
  return Y;
}

// The most columns of a product with the imaginary part that a process holds at a time.
constexpr int kColumns = 64;

// Y = Im A X on rank 0 (n x m, column-major; empty elsewhere), the columns of X given
// kColumns at a time on every process by columns(c0, w, Xc) (n x w by rows). Collective.
std::vector<double>
RootImaginaryProduct(MPI_Comm comm, long long n,
                     const std::vector<std::complex<double>> &share, int m,
                     const std::function<void(int, int, std::vector<double> &)> &columns)
{
  const bool root = Mpi::Root(comm);
  std::vector<double> Y(root ? static_cast<std::size_t>(n) * m : 0), Xc, Yc;
  for (int c0 = 0; c0 < m; c0 += kColumns)
  {
    const int w = std::min(kColumns, m - c0);
    columns(c0, w, Xc);
    Yc.assign(static_cast<std::size_t>(n) * w, 0.0);
    ShareAddMult(comm, n, share, Xc.data(), Yc.data(), w,
                 [](std::complex<double> s) { return s.imag(); });
    for (std::size_t q = 0; q < Yc.size(); q += kPiece)
    {
      const int len = static_cast<int>(std::min(kPiece, Yc.size() - q));
      MPI_Reduce(root ? MPI_IN_PLACE : Yc.data() + q, Yc.data() + q, len,
                 mpi::DataType<double>(), MPI_SUM, 0, comm);
    }
    if (root)
    {
      for (long long i = 0; i < n; i++)
      {
        for (int k = 0; k < w; k++)
        {
          Y[i + (c0 + k) * n] = Yc[i * w + k];
        }
      }
    }
  }
  return Y;
}

// n x m standard normal entries, the same on every process for a seed.
std::vector<double> Gaussian(long long n, int m, std::uint64_t seed)
{
  std::mt19937_64 gen(seed);
  std::normal_distribution<double> normal;
  std::vector<double> X(static_cast<std::size_t>(n) * m);
  for (auto &x : X)
  {
    x = normal(gen);
  }
  return X;
}

// ‖S‖₂ from below by power iteration on S^H S = conj(S) S, to a change of 10^-3 a step.
template <typename S>
double SharedNorm(MPI_Comm comm, long long n, const std::vector<S> &share)
{
  using C = std::complex<double>;
  const auto g = Gaussian(n, 2, 1);
  std::vector<C> x(n);
  for (long long i = 0; i < n; i++)
  {
    x[i] = {g[2 * i], g[2 * i + 1]};
  }
  double sigma = 0.0;
  for (int it = 0; it < 100; it++)
  {
    double nx = 0.0;
    for (const C v : x)
    {
      nx += std::norm(v);
    }
    int zero = !(nx > 0.0);
    Mpi::Broadcast(1, &zero, 0, comm);
    if (zero)
    {
      return 0.0;
    }
    nx = std::sqrt(nx);
    for (C &v : x)
    {
      v /= nx;
    }
    const auto y = SharedProduct<C>(comm, n, share, x, 1, [](S s) { return C(s); });
    x = SharedProduct<C>(comm, n, share, y, 1, [](S s) { return C(std::conj(s)); });
    double nz = 0.0;
    for (const C v : x)
    {
      nz += std::norm(v);
    }
    // Rank 0 decides, so that every process stops at once.
    const double next = std::sqrt(std::sqrt(nz));
    int done = std::abs(next - sigma) <= 1.0e-3 * next;
    sigma = next;
    Mpi::Broadcast(1, &done, 0, comm);
    Mpi::Broadcast(1, &sigma, 0, comm);
    if (done)
    {
      break;
    }
  }
  return sigma;
}

// The n x m matrix (column-major, n >= m) of orthonormal columns spanning those of X.
void Orthonormalize(std::vector<double> &X, int n, int m)
{
  std::vector<double> tau(m), work(1);
  int lwork = -1, info = 0;
  dgeqrf_(&n, &m, X.data(), &n, tau.data(), work.data(), &lwork, &info);
  lwork = std::max(static_cast<int>(work[0]), 1);
  work.resize(lwork);
  dgeqrf_(&n, &m, X.data(), &n, tau.data(), work.data(), &lwork, &info);
  MFEM_VERIFY(info == 0, "LAPACK dgeqrf failed: info = " << info << "!");
  lwork = -1;
  dorgqr_(&n, &m, &m, X.data(), &n, tau.data(), work.data(), &lwork, &info);
  lwork = std::max(static_cast<int>(work[0]), 1);
  work.resize(lwork);
  dorgqr_(&n, &m, &m, X.data(), &n, tau.data(), work.data(), &lwork, &info);
  MFEM_VERIFY(info == 0, "LAPACK dorgqr failed: info = " << info << "!");
}

}  // namespace

double TriangleNorm(MPI_Comm comm, long long n, const std::vector<double> &share)
{
  return SharedNorm(comm, n, share);
}

double TriangleNorm(MPI_Comm comm, long long n,
                    const std::vector<std::complex<double>> &share)
{
  return SharedNorm(comm, n, share);
}

std::optional<LowRankPart>
LowRankImaginaryPart(MPI_Comm comm, long long n,
                     const std::vector<std::complex<double>> &share, double norm,
                     double tol, int max_rank)
{
  // The range Q of Im S from its products with m Gaussian vectors, m doubled until at most
  // m - kMargin eigenvalues of B = Q^T Im S Q exceed tol ‖S‖₂ and a probe of the rest
  // agrees. Rank 0 holds Q and decides; more such eigenvalues than max_rank refuse at once,
  // as they bound those of Im S from below (Cauchy's interlacing).
  constexpr int kMargin = 8, kProbes = 4;
  enum Verdict
  {
    MORE,
    REFUSE,
    PROBE,
    ACCEPT
  };
  const bool root = Mpi::Root(comm);
  const double cut = tol * norm;
  const int nn = static_cast<int>(n);
  const int cap = static_cast<int>(std::min<long long>(n, max_rank + kMargin));
  LowRankPart part;
  if (!(norm > 0.0))
  {
    return part;
  }
  for (int m = std::min(cap, kColumns);; m = std::min(cap, 2 * m))
  {
    auto Q =
        RootImaginaryProduct(comm, n, share, m, [&](int c0, int w, std::vector<double> &Xc)
                             { Xc = Gaussian(n, w, 1000 + m + c0); });
    if (root)
    {
      Orthonormalize(Q, nn, m);
    }
    const auto Z = RootImaginaryProduct(
        comm, n, share, m,
        [&](int c0, int w, std::vector<double> &Xc)
        {
          Xc.resize(static_cast<std::size_t>(n) * w);
          if (root)
          {
            for (long long i = 0; i < n; i++)
            {
              for (int k = 0; k < w; k++)
              {
                Xc[i * w + k] = Q[i + (c0 + k) * n];
              }
            }
          }
          Mpi::BroadcastLarge(static_cast<std::int64_t>(Xc.size()), Xc.data(), 0, comm);
        });
    // On rank 0: the eigenvalues of B above the cut, largest first, and U = Q V on them.
    int verdict = MORE;
    if (root)
    {
      std::vector<double> B(static_cast<std::size_t>(m) * m), w(m), work(1);
      const double one = 1.0, zero = 0.0;
      dgemm_("T", "N", &m, &m, &nn, &one, Q.data(), &nn, Z.data(), &nn, &zero, B.data(),
             &m);
      for (int j = 0; j < m; j++)
      {
        for (int i = j + 1; i < m; i++)
        {
          B[i + j * m] = 0.5 * (B[i + j * m] + B[j + i * m]);
        }
      }
      int lwork = -1, info = 0;
      dsyev_("V", "L", &m, B.data(), &m, w.data(), work.data(), &lwork, &info);
      lwork = std::max(static_cast<int>(work[0]), 1);
      work.resize(lwork);
      dsyev_("V", "L", &m, B.data(), &m, w.data(), work.data(), &lwork, &info);
      MFEM_VERIFY(info == 0, "LAPACK dsyev failed: info = " << info << "!");
      std::vector<int> keep;
      for (int k = 0; k < m; k++)
      {
        if (std::abs(w[k]) > cut)
        {
          keep.push_back(k);
        }
      }
      std::ranges::sort(keep,
                        [&w](int p, int q) { return std::abs(w[p]) > std::abs(w[q]); });
      const int r = static_cast<int>(keep.size());
      verdict = (r > max_rank)                  ? REFUSE
                : (r <= m - kMargin || m == nn) ? PROBE
                : (m == cap)                    ? REFUSE
                                                : MORE;
      if (verdict == PROBE)
      {
        std::vector<double> V(static_cast<std::size_t>(m) * r);
        part.lambda.resize(r);
        for (int c = 0; c < r; c++)
        {
          part.lambda[c] = w[keep[c]];
          std::copy_n(B.data() + static_cast<std::size_t>(keep[c]) * m, m,
                      V.data() + static_cast<std::size_t>(c) * m);
        }
        part.U.assign(static_cast<std::size_t>(n) * r, 0.0);
        if (r > 0)
        {
          dgemm_("N", "N", &nn, &r, &m, &one, Q.data(), &nn, V.data(), &m, &zero,
                 part.U.data(), &nn);
        }
      }
    }
    Mpi::Broadcast(1, &verdict, 0, comm);
    if (verdict == REFUSE)
    {
      return std::nullopt;
    }
    if (verdict == PROBE)
    {
      // A probe: ‖Im S G - U Λ U^T G‖_F <= 10 tol ‖S‖₂ ‖G‖_F, on rank 0.
      const auto R = RootImaginaryProduct(comm, n, share, kProbes,
                                          [&](int c0, int w, std::vector<double> &Xc)
                                          { Xc = Gaussian(n, w, 7 + c0); });
      if (root)
      {
        const auto G = Gaussian(n, kProbes, 7);
        double rr = 0.0, gg = 0.0;
        for (int k = 0; k < kProbes; k++)
        {
          std::vector<double> res(R.begin() + static_cast<std::size_t>(k) * n,
                                  R.begin() + static_cast<std::size_t>(k + 1) * n);
          for (int c = 0; c < part.Rank(); c++)
          {
            const double *u = part.U.data() + static_cast<std::size_t>(c) * n;
            double ug = 0.0;
            for (long long i = 0; i < n; i++)
            {
              ug += u[i] * G[i * kProbes + k];
            }
            ug *= part.lambda[c];
            for (long long i = 0; i < n; i++)
            {
              res[i] -= ug * u[i];
            }
          }
          for (long long i = 0; i < n; i++)
          {
            rr += res[i] * res[i];
            gg += G[i * kProbes + k] * G[i * kProbes + k];
          }
        }
        verdict = (std::sqrt(rr) <= 10.0 * cut * std::sqrt(gg) || m == nn) ? ACCEPT
                  : (m == cap)                                             ? REFUSE
                                                                           : MORE;
      }
      Mpi::Broadcast(1, &verdict, 0, comm);
      if (verdict == ACCEPT)
      {
        int r = part.Rank();
        Mpi::Broadcast(1, &r, 0, comm);
        part.lambda.resize(r);
        Mpi::Broadcast(r, part.lambda.data(), 0, comm);
        return part;
      }
      if (verdict == REFUSE)
      {
        return std::nullopt;
      }
      part = {};
    }
  }
}

}  // namespace palace
