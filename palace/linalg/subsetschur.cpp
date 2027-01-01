// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "subsetschur.hpp"

#include <algorithm>
#include <complex>
#include <numeric>
#include <utility>
#include "linalg/schurfactory.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// The interval of ascending starts (from 0) that holds g.
int Interval(const std::vector<long long> &start, long long g)
{
  return static_cast<int>(std::upper_bound(start.begin(), start.end(), g) - start.begin()) -
         1;
}

// Pointers to the vectors of a batch.
template <typename V, typename P = V>
std::vector<P *> Pointers(std::vector<V> &x)
{
  std::vector<P *> p;
  for (auto &v : x)
  {
    p.push_back(&v);
  }
  return p;
}

}  // namespace

template <typename T>
SubsetSchurFactorization<T>::SubsetSchurFactorization(
    MPI_Comm comm, int processes, HYPRE_BigInt n_glob, int n_loc, Coo &&coo,
    const std::vector<HYPRE_BigInt> &schur_vars, std::vector<int> rows,
    const SchurOptions &options)
  : comm(comm), n_loc(n_loc), rows(std::move(rows)), val(std::move(coo.val))
{
  const int np = Mpi::Size(comm), rank = Mpi::Rank(comm);
  MFEM_VERIFY(processes >= 1 && processes <= np,
              "SubsetSchurFactorization: not a subset of the processes!");
  MFEM_VERIFY(!options.nested_dissection && !options.hierarchical,
              "SubsetSchurFactorization: no nested dissection on a subset!");
  stride = (np + processes - 1) / processes;
  const int np_sub = Processes();
  MPI_Comm_split(comm, (rank % stride == 0) ? 0 : MPI_UNDEFINED, rank, &sub);
  parent = !this->rows.empty();
  Mpi::GlobalOr(1, &parent, comm);
  MFEM_VERIFY(!parent || static_cast<int>(this->rows.size()) == n_loc,
              "SubsetSchurFactorization: wrong number of parent rows!");

  // The rows of each process, in rank order, and the subset's blocks of them.
  std::vector<long long> n_rows(np);
  const long long n = n_loc;
  Mpi::Allgather(1, &n, n_rows.data(), comm);
  first.assign(np + 1, 0);
  std::partial_sum(n_rows.begin(), n_rows.end(), first.begin() + 1);
  MFEM_VERIFY(first[np] == static_cast<long long>(n_glob),
              "SubsetSchurFactorization: the rows are not those of the system!");
  for (int q = 0; q <= np_sub; q++)
  {
    block.push_back(static_cast<long long>(n_glob) * q / np_sub);
  }

  // The entries to the processes of the subset of their rows, in the order of the input
  // within each.
  struct Entry
  {
    int i, j;
    T v;
  };
  std::vector<std::vector<Entry>> out(np);
  dest.resize(val.size());
  for (std::size_t e = 0; e < val.size(); e++)
  {
    dest[e] = stride * Interval(block, coo.irn[e] - 1);
    out[dest[e]].push_back({coo.irn[e], coo.jcn[e], val[e]});
  }
  coo = {};
  const auto in = mpi::Exchange(comm, std::move(out));
  if (sub == MPI_COMM_NULL)
  {
    return;
  }
  const int q = rank / stride;
  n_sub = static_cast<int>(block[q + 1] - block[q]);
  Coo mine;
  for (const auto &[i, j, v] : in)
  {
    mine.irn.push_back(i);
    mine.jcn.push_back(j);
    mine.val.push_back(v);
  }
  // Its rows in their order in its vectors (which some solvers need given).
  std::vector<int> own(n_sub);
  std::iota(own.begin(), own.end(), 0);
  SchurOptions sub_options = options;
  sub_options.refactor = true;
  sub_options.keep = true;
  if (options.grid)
  {
    sub_grid = std::make_unique<BlockCyclicGrid>(sub, options.grid->Size(), 0,
                                                 options.grid->BlockSize());
    sub_options.grid = sub_grid.get();
  }
  inner = MakeSchurFactorization<T>(sub, n_glob, n_sub, std::move(mine), schur_vars,
                                    std::move(own), sub_options);
}

template <typename T>
SubsetSchurFactorization<T>::~SubsetSchurFactorization()
{
  inner.reset();
  sub_grid.reset();
  if (sub != MPI_COMM_NULL)
  {
    MPI_Comm_free(&sub);
  }
}

template <typename T>
int SubsetSchurFactorization<T>::Processes() const
{
  return (Mpi::Size(comm) + stride - 1) / stride;
}

template <typename T>
void SubsetSchurFactorization<T>::Refactor()
{
  std::vector<std::vector<T>> out(Mpi::Size(comm));
  for (std::size_t e = 0; e < val.size(); e++)
  {
    out[dest[e]].push_back(val[e]);
  }
  const auto in = mpi::Exchange(comm, std::move(out));
  if (inner)
  {
    std::copy(in.begin(), in.end(), inner->Values().begin());
    inner->Refactor();
  }
}

template <typename T>
std::vector<T> SubsetSchurFactorization<T>::ReleaseSchur()
{
  return inner ? inner->ReleaseSchur() : std::vector<T>{};
}

template <typename T>
std::vector<T>
SubsetSchurFactorization<T>::ReleaseSchurBlocks(const BlockCyclicGrid &target)
{
  // From the subset's grid, the first processes of the subset, as ranks of comm.
  std::unique_ptr<BlockCyclicGrid> fallback;
  if (inner && !sub_grid)
  {
    fallback = std::make_unique<BlockCyclicGrid>(sub, target.Size(), 0, target.BlockSize());
  }
  const auto *from = sub_grid ? sub_grid.get() : fallback.get();
  MFEM_VERIFY(!from || from->Size() == target.Size(),
              "SubsetSchurFactorization: the grid is not of the Schur complement's size!");
  return ReleaseTrailing(
      comm, from, inner ? inner->ReleaseSchurBlocks(*from) : std::vector<T>{}, 0, target);
}

template <typename T>
std::vector<typename SubsetSchurFactorization<T>::VecType>
SubsetSchurFactorization<T>::ToSubset(const std::vector<const VecType *> &X) const
{
  // The subset's rows come in rank order, so in theirs, each with the batch's entries.
  const std::size_t nb = X.size();
  std::vector<std::vector<T>> x(nb), out(Mpi::Size(comm));
  for (std::size_t k = 0; k < nb; k++)
  {
    HostGet(*X[k], x[k]);
  }
  const long long row0 = first[Mpi::Rank(comm)];
  for (int i = 0; i < n_loc; i++)
  {
    const int r = parent ? rows[i] : i;
    auto &o = out[stride * Interval(block, row0 + i)];
    for (std::size_t k = 0; k < nb; k++)
    {
      o.push_back((r >= 0) ? x[k][r] : T(0.0));
    }
  }
  const auto in = mpi::Exchange(comm, std::move(out));
  std::vector<VecType> Xs(nb);
  std::vector<T> xs(n_sub);
  for (std::size_t k = 0; k < nb; k++)
  {
    for (int j = 0; j < n_sub; j++)
    {
      xs[j] = in[j * nb + k];
    }
    Xs[k].SetSize(n_sub);
    HostSet(Xs[k], xs);
  }
  return Xs;
}

template <typename T>
void SubsetSchurFactorization<T>::FromSubset(const std::vector<VecType> &Xs,
                                             const std::vector<VecType *> &X) const
{
  const std::size_t nb = X.size();
  std::vector<std::vector<T>> xs(nb), out(Mpi::Size(comm));
  for (std::size_t k = 0; inner && k < nb; k++)
  {
    HostGet(Xs[k], xs[k]);
  }
  for (int j = 0; inner && j < n_sub; j++)
  {
    auto &o = out[Interval(first, block[Mpi::Rank(sub)] + j)];
    for (std::size_t k = 0; k < nb; k++)
    {
      o.push_back(xs[k][j]);
    }
  }
  const auto in = mpi::Exchange(comm, std::move(out));
  for (std::size_t k = 0; k < nb; k++)
  {
    if (!parent)
    {
      X[k]->SetSize(n_loc);
    }
    std::vector<T> x(X[k]->Size(), T(0.0));
    for (int i = 0; i < n_loc; i++)
    {
      const int r = parent ? rows[i] : i;
      if (r >= 0)
      {
        x[r] = in[i * nb + k];
      }
    }
    HostSet(*X[k], x);
  }
}

template <typename T>
void SubsetSchurFactorization<T>::SolveInternal(const std::vector<const VecType *> &X,
                                                const std::vector<VecType *> &Y)
{
  auto Xs = ToSubset(X);
  std::vector<VecType> Ys(X.size(), VecType(n_sub));
  if (inner)
  {
    inner->SolveInternal(Pointers<VecType, const VecType>(Xs), Pointers(Ys));
  }
  FromSubset(Ys, Y);
}

template <typename T>
void SubsetSchurFactorization<T>::Condense(const std::vector<const VecType *> &X,
                                           std::vector<T> &g)
{
  auto Xs = ToSubset(X);
  if (inner)
  {
    inner->Condense(Pointers<VecType, const VecType>(Xs), g);
  }
}

template <typename T>
void SubsetSchurFactorization<T>::Reduce(const std::vector<const VecType *> &B,
                                         std::vector<T> &red)
{
  auto Bs = ToSubset(B);
  if (inner)
  {
    inner->Reduce(Pointers<VecType, const VecType>(Bs), red);
  }
}

template <typename T>
void SubsetSchurFactorization<T>::Expand(const std::vector<T> &u,
                                         const std::vector<VecType *> &X)
{
  std::vector<VecType> Xs(X.size(), VecType(n_sub));
  if (inner)
  {
    inner->Expand(u, Pointers(Xs));
  }
  FromSubset(Xs, X);
}

template class SubsetSchurFactorization<double>;
template class SubsetSchurFactorization<std::complex<double>>;

}  // namespace palace
