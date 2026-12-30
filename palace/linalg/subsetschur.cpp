// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "subsetschur.hpp"

#include <algorithm>
#include <complex>
#include <numeric>
#include <type_traits>
#include <utility>
#include "linalg/schurfactory.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// The displacements of counts.
std::vector<int> Displacements(const std::vector<int> &counts)
{
  std::vector<int> d(counts.size(), 0);
  for (std::size_t k = 1; k < counts.size(); k++)
  {
    d[k] = d[k - 1] + counts[k - 1];
  }
  return d;
}

// The counts and displacements of a batch of nb entries for each one.
std::vector<int> Times(const std::vector<int> &counts, int nb)
{
  std::vector<int> c(counts);
  for (int &x : c)
  {
    x *= nb;
  }
  return c;
}

// A vector's entries on the host, read or written in the arithmetic of T.
template <typename T, typename V>
struct HostEntries
{
  const double *re, *im;
  explicit HostEntries(const V &x)
  {
    if constexpr (std::is_same_v<T, double>)
    {
      re = x.HostRead();
      im = nullptr;
    }
    else
    {
      re = x.Real().HostRead();
      im = x.Imag().HostRead();
    }
  }
  T operator[](int i) const
  {
    if constexpr (std::is_same_v<T, double>)
    {
      return re[i];
    }
    else
    {
      return T(re[i], im[i]);
    }
  }
};

template <typename T, typename V>
struct HostEntriesWrite
{
  double *re, *im;
  explicit HostEntriesWrite(V &x)
  {
    if constexpr (std::is_same_v<T, double>)
    {
      re = x.HostReadWrite();
      im = nullptr;
    }
    else
    {
      re = x.Real().HostReadWrite();
      im = x.Imag().HostReadWrite();
    }
  }
  void Set(int i, const T &v)
  {
    if constexpr (std::is_same_v<T, double>)
    {
      re[i] = v;
    }
    else
    {
      re[i] = v.real();
      im[i] = v.imag();
    }
  }
};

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
  const BlockCyclicGrid *grid = options.grid;
  const int s = (np + processes - 1) / processes;
  np_sub = (np + s - 1) / s;
  MPI_Comm_split(comm, (rank % s == 0) ? 0 : MPI_UNDEFINED, rank, &sub);
  int mine = !this->rows.empty(), any = 0;
  MPI_Allreduce(&mine, &any, 1, MPI_INT, MPI_MAX, comm);
  parent = (any != 0);
  MFEM_VERIFY(!parent || static_cast<int>(this->rows.size()) == n_loc,
              "SubsetSchurFactorization: wrong number of parent rows!");

  // The rows of each process, in rank order, and the subset's blocks of them: each
  // process sends the subset's processes the parts of its rows in their blocks.
  std::vector<int> n_rows(np);
  MPI_Allgather(&n_loc, 1, MPI_INT, n_rows.data(), 1, MPI_INT, comm);
  std::vector<long long> first(np + 1, 0), block(np_sub + 1);
  for (int r = 0; r < np; r++)
  {
    first[r + 1] = first[r] + n_rows[r];
  }
  MFEM_VERIFY(first[np] == static_cast<long long>(n_glob),
              "SubsetSchurFactorization: the rows are not those of the system!");
  for (int q = 0; q <= np_sub; q++)
  {
    block[q] = static_cast<long long>(n_glob) * q / np_sub;
  }
  auto overlap = [&](int r, int q)
  {
    return static_cast<int>(
        std::max(0LL, std::min(first[r + 1], block[q + 1]) - std::max(first[r], block[q])));
  };
  row_scnt.assign(np, 0);
  row_rcnt.assign(np, 0);
  for (int q = 0; q < np_sub; q++)
  {
    row_scnt[q * s] = overlap(rank, q);
  }
  if (sub != MPI_COMM_NULL)
  {
    const int q = rank / s;
    for (int r = 0; r < np; r++)
    {
      row_rcnt[r] = overlap(r, q);
    }
    n_sub = static_cast<int>(block[q + 1] - block[q]);
  }
  row_sdsp = Displacements(row_scnt);
  row_rdsp = Displacements(row_rcnt);

  // The entries to the processes of the subset of their rows, in the order of the input
  // within each.
  const std::size_t ne = coo.irn.size();
  std::vector<int> dest(ne);
  val_scnt.assign(np, 0);
  for (std::size_t e = 0; e < ne; e++)
  {
    const long long g = coo.irn[e] - 1;
    dest[e] =
        (static_cast<int>(std::upper_bound(block.begin(), block.end(), g) - block.begin()) -
         1) *
        s;
    val_scnt[dest[e]]++;
  }
  val_sdsp = Displacements(val_scnt);
  order.resize(ne);
  {
    auto pos = val_sdsp;
    for (std::size_t e = 0; e < ne; e++)
    {
      order[pos[dest[e]]++] = static_cast<int>(e);
    }
  }
  val_rcnt.assign(np, 0);
  MPI_Alltoall(val_scnt.data(), 1, MPI_INT, val_rcnt.data(), 1, MPI_INT, comm);
  val_rdsp = Displacements(val_rcnt);
  const int nr = val_rdsp.back() + val_rcnt.back();
  std::vector<int> si(ne), sj(ne);
  std::vector<T> sv(ne);
  for (std::size_t k = 0; k < ne; k++)
  {
    si[k] = coo.irn[order[k]];
    sj[k] = coo.jcn[order[k]];
    sv[k] = val[order[k]];
  }
  std::vector<int>().swap(coo.irn);
  std::vector<int>().swap(coo.jcn);
  Coo in;
  in.irn.resize(nr);
  in.jcn.resize(nr);
  in.val.resize(nr);
  MPI_Alltoallv(si.data(), val_scnt.data(), val_sdsp.data(), MPI_INT, in.irn.data(),
                val_rcnt.data(), val_rdsp.data(), MPI_INT, comm);
  MPI_Alltoallv(sj.data(), val_scnt.data(), val_sdsp.data(), MPI_INT, in.jcn.data(),
                val_rcnt.data(), val_rdsp.data(), MPI_INT, comm);
  MPI_Alltoallv(sv.data(), val_scnt.data(), val_sdsp.data(), mpi::DataType<T>(),
                in.val.data(), val_rcnt.data(), val_rdsp.data(), mpi::DataType<T>(), comm);
  if (sub != MPI_COMM_NULL)
  {
    if (grid)
    {
      sub_grid = std::make_unique<BlockCyclicGrid>(sub, grid->Size(), 0, grid->BlockSize());
    }
    // Its rows in their order in its vectors (which some solvers need given).
    std::vector<int> own(n_sub);
    std::iota(own.begin(), own.end(), 0);
    SchurOptions sub_options = options;
    sub_options.refactor = true;
    sub_options.keep = true;
    sub_options.grid = sub_grid.get();
    inner = MakeSchurFactorization<T>(sub, n_glob, n_sub, std::move(in), schur_vars,
                                      std::move(own), sub_options);
  }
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
void SubsetSchurFactorization<T>::Refactor()
{
  std::vector<T> sv(order.size());
  for (std::size_t k = 0; k < order.size(); k++)
  {
    sv[k] = val[order[k]];
  }
  std::vector<T> none;
  T *rv = inner ? inner->Values().data() : none.data();
  MPI_Alltoallv(sv.data(), val_scnt.data(), val_sdsp.data(), mpi::DataType<T>(), rv,
                val_rcnt.data(), val_rdsp.data(), mpi::DataType<T>(), comm);
  if (inner)
  {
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
  // The subset's grid's entries to the processes of the target grid that hold them.
  const int np = Mpi::Size(comm);
  std::vector<int> scnt(np, 0), rcnt(np, 0);
  std::vector<GridEntry<T>> send;
  if (inner)
  {
    const BlockCyclicGrid fallback(sub, target.Size(), 0, target.BlockSize());
    const BlockCyclicGrid &from = sub_grid ? *sub_grid : fallback;
    MFEM_VERIFY(
        from.Size() == target.Size(),
        "SubsetSchurFactorization: the grid is not of the Schur complement's size!");
    const auto local = inner->ReleaseSchurBlocks(from);
    std::vector<std::vector<GridEntry<T>>> out(np);
    if (from.InGrid())
    {
      const int ld = from.LeadingDim();
      for (int c = 0; c < from.LocalCols(); c++)
      {
        const int b = from.GlobalCol(c);
        for (int r = 0; r < from.LocalRows(); r++)
        {
          const int a = from.GlobalRow(r);
          out[target.Owner(a, b)].push_back(
              {a, b,
               local[static_cast<std::size_t>(r) + static_cast<std::size_t>(ld) * c]});
        }
      }
    }
    for (int q = 0; q < np; q++)
    {
      scnt[q] = static_cast<int>(out[q].size());
      send.insert(send.end(), out[q].begin(), out[q].end());
      std::vector<GridEntry<T>>().swap(out[q]);
    }
  }
  MPI_Alltoall(scnt.data(), 1, MPI_INT, rcnt.data(), 1, MPI_INT, comm);
  const auto sdsp = Displacements(scnt), rdsp = Displacements(rcnt);
  std::vector<GridEntry<T>> recv(rdsp.back() + rcnt.back());
  MPI_Datatype type;
  MPI_Type_contiguous(static_cast<int>(sizeof(GridEntry<T>)), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  MPI_Alltoallv(send.data(), scnt.data(), sdsp.data(), type, recv.data(), rcnt.data(),
                rdsp.data(), type, comm);
  MPI_Type_free(&type);
  std::vector<GridEntry<T>>().swap(send);
  std::vector<T> part(target.LocalSize(), T(0.0));
  for (const auto &e : recv)
  {
    part[target.LocalIndex(e.a, e.b)] = e.v;
  }
  return part;
}

template <typename T>
std::vector<typename SubsetSchurFactorization<T>::VecType>
SubsetSchurFactorization<T>::ToSubset(const std::vector<const VecType *> &X) const
{
  // This process's rows in order, each with the batch's entries.
  const int nb = static_cast<int>(X.size());
  std::vector<T> send(static_cast<std::size_t>(n_loc) * nb),
      recv(static_cast<std::size_t>(n_sub) * nb);
  for (int k = 0; k < nb; k++)
  {
    const HostEntries<T, VecType> x(*X[k]);
    for (int i = 0; i < n_loc; i++)
    {
      const int r = parent ? rows[i] : i;
      send[static_cast<std::size_t>(i) * nb + k] = (r >= 0) ? x[r] : T(0.0);
    }
  }
  MPI_Alltoallv(send.data(), Times(row_scnt, nb).data(), Times(row_sdsp, nb).data(),
                mpi::DataType<T>(), recv.data(), Times(row_rcnt, nb).data(),
                Times(row_rdsp, nb).data(), mpi::DataType<T>(), comm);
  std::vector<VecType> Xs(nb);
  for (int k = 0; k < nb; k++)
  {
    Xs[k].SetSize(n_sub);
    Xs[k] = 0.0;
    HostEntriesWrite<T, VecType> x(Xs[k]);
    for (int j = 0; j < n_sub; j++)
    {
      x.Set(j, recv[static_cast<std::size_t>(j) * nb + k]);
    }
  }
  return Xs;
}

template <typename T>
void SubsetSchurFactorization<T>::FromSubset(const std::vector<VecType> &Xs,
                                             const std::vector<VecType *> &X) const
{
  const int nb = static_cast<int>(X.size());
  std::vector<T> send(static_cast<std::size_t>(n_sub) * nb),
      recv(static_cast<std::size_t>(n_loc) * nb);
  for (int k = 0; inner && k < nb; k++)
  {
    const HostEntries<T, VecType> x(Xs[k]);
    for (int j = 0; j < n_sub; j++)
    {
      send[static_cast<std::size_t>(j) * nb + k] = x[j];
    }
  }
  MPI_Alltoallv(send.data(), Times(row_rcnt, nb).data(), Times(row_rdsp, nb).data(),
                mpi::DataType<T>(), recv.data(), Times(row_scnt, nb).data(),
                Times(row_sdsp, nb).data(), mpi::DataType<T>(), comm);
  for (int k = 0; k < nb; k++)
  {
    VecType &x = *X[k];
    if (!parent)
    {
      x.SetSize(n_loc);
    }
    x = 0.0;
    HostEntriesWrite<T, VecType> w(x);
    for (int i = 0; i < n_loc; i++)
    {
      const int r = parent ? rows[i] : i;
      if (r >= 0)
      {
        w.Set(r, recv[static_cast<std::size_t>(i) * nb + k]);
      }
    }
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
    std::vector<const VecType *> xs;
    std::vector<VecType *> ys;
    for (std::size_t k = 0; k < X.size(); k++)
    {
      xs.push_back(&Xs[k]);
      ys.push_back(&Ys[k]);
    }
    inner->SolveInternal(xs, ys);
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
    std::vector<const VecType *> xs;
    for (auto &x : Xs)
    {
      xs.push_back(&x);
    }
    inner->Condense(xs, g);
  }
}

template <typename T>
void SubsetSchurFactorization<T>::Reduce(const std::vector<const VecType *> &B,
                                         std::vector<T> &red)
{
  auto Bs = ToSubset(B);
  if (inner)
  {
    std::vector<const VecType *> bs;
    for (auto &b : Bs)
    {
      bs.push_back(&b);
    }
    inner->Reduce(bs, red);
  }
}

template <typename T>
void SubsetSchurFactorization<T>::Expand(const std::vector<T> &u,
                                         const std::vector<VecType *> &X)
{
  std::vector<VecType> Xs(X.size(), VecType(n_sub));
  if (inner)
  {
    std::vector<VecType *> xs;
    for (auto &x : Xs)
    {
      xs.push_back(&x);
    }
    inner->Expand(u, xs);
  }
  FromSubset(Xs, X);
}

template class SubsetSchurFactorization<double>;
template class SubsetSchurFactorization<std::complex<double>>;

}  // namespace palace
