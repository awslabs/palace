// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "hierarchicalschur.hpp"

#if defined(MFEM_USE_MUMPS)

#include <algorithm>
#include <cstring>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include "utils/communication.hpp"

extern "C"
{
  void zgetrf_(const int *, const int *, std::complex<double> *, const int *, int *, int *);
  void dgetrf_(const int *, const int *, double *, const int *, int *, int *);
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
  void pzgetrf_(const int *, const int *, std::complex<double> *, const int *, const int *,
                const int *, int *, int *);
  void pdgetrf_(const int *, const int *, double *, const int *, const int *, const int *,
                int *, int *);
  void pztrsm_(const char *, const char *, const char *, const char *, const int *,
               const int *, const std::complex<double> *, const std::complex<double> *,
               const int *, const int *, const int *, std::complex<double> *, const int *,
               const int *, const int *);
  void pdtrsm_(const char *, const char *, const char *, const char *, const int *,
               const int *, const double *, const double *, const int *, const int *,
               const int *, double *, const int *, const int *, const int *);
  void pzgemm_(const char *, const char *, const int *, const int *, const int *,
               const std::complex<double> *, const std::complex<double> *, const int *,
               const int *, const int *, const std::complex<double> *, const int *,
               const int *, const int *, const std::complex<double> *,
               std::complex<double> *, const int *, const int *, const int *);
  void pdgemm_(const char *, const char *, const int *, const int *, const int *,
               const double *, const double *, const int *, const int *, const int *,
               const double *, const int *, const int *, const int *, const double *,
               double *, const int *, const int *, const int *);
#endif
}

namespace palace
{

namespace
{

// Of plain records E grouped by destination process (out[q] for process q): those this
// process receives, in the order of the processes, and how many from each. Collective.
template <typename E>
std::vector<E> Exchange(MPI_Comm comm, const std::vector<std::vector<E>> &out,
                        std::vector<int> *count = nullptr)
{
  static_assert(std::is_trivially_copyable_v<E>);
  const int nranks = Mpi::Size(comm);
  std::vector<int> scnt(nranks), rcnt(nranks), sdsp(nranks, 0), rdsp(nranks, 0);
  for (int q = 0; q < nranks; q++)
  {
    scnt[q] = static_cast<int>(out[q].size() * sizeof(E));
  }
  MPI_Alltoall(scnt.data(), 1, MPI_INT, rcnt.data(), 1, MPI_INT, comm);
  for (int q = 1; q < nranks; q++)
  {
    sdsp[q] = sdsp[q - 1] + scnt[q - 1];
    rdsp[q] = rdsp[q - 1] + rcnt[q - 1];
  }
  std::vector<char> sbuf(sdsp.back() + scnt.back()), rbuf(rdsp.back() + rcnt.back());
  for (int q = 0; q < nranks; q++)
  {
    if (!out[q].empty())
    {
      std::memcpy(sbuf.data() + sdsp[q], out[q].data(), scnt[q]);
    }
  }
  MPI_Alltoallv(sbuf.data(), scnt.data(), sdsp.data(), MPI_BYTE, rbuf.data(), rcnt.data(),
                rdsp.data(), MPI_BYTE, comm);
  std::vector<E> in(rbuf.size() / sizeof(E));
  if (!in.empty())
  {
    std::memcpy(in.data(), rbuf.data(), rbuf.size());
  }
  if (count)
  {
    count->resize(nranks);
    for (int q = 0; q < nranks; q++)
    {
      (*count)[q] = rcnt[q] / static_cast<int>(sizeof(E));
    }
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

// The class of a row: the leaf whose interior holds it (>= 0), the separator, or a Schur
// variable; and its position in the leaf's numbering (interior rows).
constexpr int kSeparator = -1, kSchur = -2;

struct RowInfo
{
  int cls;
  long long pos;
};

}  // namespace

template <typename T>
HierarchicalSchurSolverT<T>::HierarchicalSchurSolverT(
    MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc, Coo &&A,
    const std::vector<HYPRE_BigInt> &schur_vars, const NestedDissectionOrder &tree,
    int block)
  : comm(comm), mb(block), nk(static_cast<int>(schur_vars.size())), val(std::move(A.val))
{
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  MFEM_VERIFY(static_cast<int>(tree.node.size()) == n_loc &&
                  static_cast<int>(tree.leaf.size()) == nranks,
              "HierarchicalSchurSolver: the tree is not of these rows and processes!");
  MFEM_VERIFY(A.irn.size() == val.size() && A.jcn.size() == val.size(),
              "HierarchicalSchurSolver: wrong entries!");
  MFEM_VERIFY(nk > 0, "HierarchicalSchurSolver: no Schur variables!");

  // The rows of each process, in rank order.
  std::vector<HYPRE_BigInt> row_start(nranks + 1, 0);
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
  const HYPRE_BigInt row0 = row_start[rank];
  auto owner = [&row_start](HYPRE_BigInt g)
  {
    return static_cast<int>(std::upper_bound(row_start.begin(), row_start.end(), g) -
                            row_start.begin()) -
           1;
  };

  // The leaf of each node of the tree: the subtree of the root that holds it (-1 for the
  // root). The nodes are numbered in pre-order, a parent before its children. A tree of
  // one node is one leaf, with no separator.
  const int nn = static_cast<int>(tree.parent.size());
  std::vector<int> top(nn, -1);
  num_leaves = 0;
  for (int v = 1; v < nn; v++)
  {
    top[v] = (tree.parent[v] == 0) ? num_leaves++ : top[tree.parent[v]];
  }
  num_leaves = std::max(num_leaves, 1);
  const int my_leaf = (nn > 1) ? top[tree.leaf[rank]] : 0;
  MFEM_VERIFY(my_leaf >= 0, "HierarchicalSchurSolver: a process outside the leaves!");

  // The class of each local row.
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
  std::vector<int> row_class(n_loc);
  std::vector<long long> vpos(n_loc, -1);
  long long nv = 0;
  for (int i = 0; i < n_loc; i++)
  {
    const int v = tree.node[i];
    row_class[i] = (schur_pos(row0 + i) >= 0) ? kSchur
                   : (nn == 1)                ? 0
                   : (v <= 0)                 ? kSeparator
                                              : top[v];
    MFEM_VERIFY(row_class[i] < 0 || row_class[i] == my_leaf,
                "HierarchicalSchurSolver: a row of another leaf on this process!");
    if (row_class[i] >= 0)
    {
      vpos[i] = nv++;
    }
  }

  // The leaves' communicators, and the numbering of each leaf's interior by its
  // processes in order.
  MPI_Comm_split(comm, my_leaf, rank, &leaf_comm);
  long long v0 = 0;
  MPI_Exscan(&nv, &v0, 1, MPI_LONG_LONG, MPI_SUM, leaf_comm);
  if (Mpi::Rank(leaf_comm) == 0)
  {
    v0 = 0;
  }
  for (auto &p : vpos)
  {
    p += (p >= 0) ? v0 : 0;
  }
  MPI_Allreduce(&nv, &n_interior, 1, MPI_LONG_LONG, MPI_SUM, leaf_comm);

  // The separator, ascending (replicated).
  std::vector<HYPRE_BigInt> sep;
  {
    std::vector<HYPRE_BigInt> mine;
    for (int i = 0; i < n_loc; i++)
    {
      if (row_class[i] == kSeparator)
      {
        mine.push_back(row0 + i);
      }
    }
    int n = static_cast<int>(mine.size());
    std::vector<int> cnt(nranks), dsp(nranks, 0);
    MPI_Allgather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, comm);
    for (int q = 1; q < nranks; q++)
    {
      dsp[q] = dsp[q - 1] + cnt[q - 1];
    }
    sep.resize(dsp.back() + cnt.back());
    MPI_Allgatherv(mine.data(), n, HYPRE_MPI_BIG_INT, sep.data(), cnt.data(), dsp.data(),
                   HYPRE_MPI_BIG_INT, comm);
  }
  ns = static_cast<int>(sep.size());
  auto root_index = [&](HYPRE_BigInt g)
  {
    const int k = schur_pos(g);
    if (k >= 0)
    {
      return ns + k;
    }
    auto it = std::lower_bound(sep.begin(), sep.end(), g);
    MFEM_VERIFY(it != sep.end() && *it == g,
                "HierarchicalSchurSolver: a row of the root's front is not in it!");
    return static_cast<int>(it - sep.begin());
  };

  // The class and leaf position of the rows of other processes in the entries.
  const std::size_t nnz = val.size();
  std::unordered_map<HYPRE_BigInt, RowInfo> remote;
  {
    std::vector<std::vector<HYPRE_BigInt>> req(nranks);
    for (std::size_t e = 0; e < nnz; e++)
    {
      for (HYPRE_BigInt g : {HYPRE_BigInt(A.irn[e] - 1), HYPRE_BigInt(A.jcn[e] - 1)})
      {
        const int q = owner(g);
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
        reply[q].push_back({row_class[i], vpos[i]});
      }
    }
    const auto info = Exchange(comm, reply);
    k = 0;
    for (int q = 0; q < nranks; q++)
    {
      for (HYPRE_BigInt g : req[q])
      {
        remote[g] = info[k++];
      }
    }
  }
  auto row_info = [&](HYPRE_BigInt g) -> RowInfo
  {
    if (g >= row0 && g < row0 + n_loc)
    {
      const auto i = static_cast<std::size_t>(g - row0);
      return {row_class[i], vpos[i]};
    }
    return remote.at(g);
  };

  // Each entry goes to the leaf whose interior holds one of its rows, held by the process
  // of that row, or to the root's front.
  struct Pair
  {
    HYPRE_BigInt i, j;
  };
  std::vector<Pair> held;  // the entries of the leaf that stay here, at to_local
  std::vector<std::vector<Pair>> out(nranks);
  std::vector<std::vector<std::size_t>> out_e(nranks);
  for (std::size_t e = 0; e < nnz; e++)
  {
    const HYPRE_BigInt gi = A.irn[e] - 1, gj = A.jcn[e] - 1;
    const RowInfo a = row_info(gi), b = row_info(gj);
    if (a.cls >= 0 || b.cls >= 0)
    {
      MFEM_VERIFY(a.cls < 0 || b.cls < 0 || a.cls == b.cls,
                  "HierarchicalSchurSolver: an entry couples two leaves!");
      const HYPRE_BigInt gv = (a.cls >= 0) ? gi : gj;
      const int q = owner(gv);
      if (q == rank)
      {
        held.push_back({gi, gj});
        to_local.push_back(e);
      }
      else
      {
        out[q].push_back({gi, gj});
        out_e[q].push_back(e);
      }
    }
    else
    {
      to_root.push_back(e);
      root_ij.push_back({root_index(gi), root_index(gj)});
    }
  }
  send_cnt.resize(nranks);
  for (int q = 0; q < nranks; q++)
  {
    send_cnt[q] = static_cast<int>(out_e[q].size());
    to_send.insert(to_send.end(), out_e[q].begin(), out_e[q].end());
  }
  const auto got = Exchange(comm, out, &recv_cnt);
  std::vector<std::vector<T>> out_v(nranks);
  for (int q = 0; q < nranks; q++)
  {
    for (std::size_t e : out_e[q])
    {
      out_v[q].push_back(val[e]);
    }
  }
  const auto got_v = Exchange(comm, out_v);

  // The leaf's boundary: the rows of the separator and of the Schur variables in its
  // entries, over its processes.
  auto local_row = [&](HYPRE_BigInt g) { return g >= row0 && g < row0 + n_loc; };
  {
    std::vector<HYPRE_BigInt> mine;
    for (const auto &p : held)
    {
      for (HYPRE_BigInt g : {p.i, p.j})
      {
        if (row_info(g).cls < 0)
        {
          mine.push_back(g);
        }
      }
    }
    for (const auto &p : got)
    {
      // A received entry has one row in this process's part of the interior, and the
      // other on the boundary.
      const bool i_here =
          local_row(p.i) && row_class[static_cast<std::size_t>(p.i - row0)] >= 0;
      mine.push_back(i_here ? p.j : p.i);
    }
    std::sort(mine.begin(), mine.end());
    mine.erase(std::unique(mine.begin(), mine.end()), mine.end());
    int n = static_cast<int>(mine.size());
    const int lranks = Mpi::Size(leaf_comm);
    std::vector<int> cnt(lranks), dsp(lranks, 0);
    MPI_Allgather(&n, 1, MPI_INT, cnt.data(), 1, MPI_INT, leaf_comm);
    for (int q = 1; q < lranks; q++)
    {
      dsp[q] = dsp[q - 1] + cnt[q - 1];
    }
    boundary.resize(dsp.back() + cnt.back());
    MPI_Allgatherv(mine.data(), n, HYPRE_MPI_BIG_INT, boundary.data(), cnt.data(),
                   dsp.data(), HYPRE_MPI_BIG_INT, leaf_comm);
    std::sort(boundary.begin(), boundary.end());
    boundary.erase(std::unique(boundary.begin(), boundary.end()), boundary.end());
  }
  boundary_root.resize(boundary.size());
  for (std::size_t k = 0; k < boundary.size(); k++)
  {
    boundary_root[k] = root_index(boundary[k]);
  }

  // The leaf's system: its interior, numbered by its processes in order, then its
  // boundary, with the entries in that numbering (lower triangle, 1-based).
  const int nb = static_cast<int>(boundary.size());
  if (nb > 0 && n_interior > 0)
  {
    // A boundary row, or one of the interior, which this process holds or asked about.
    auto leaf_index = [&](HYPRE_BigInt g) -> long long
    {
      auto it = std::lower_bound(boundary.begin(), boundary.end(), g);
      if (it != boundary.end() && *it == g)
      {
        return n_interior + (it - boundary.begin());
      }
      const RowInfo r = row_info(g);
      MFEM_VERIFY(r.cls >= 0, "HierarchicalSchurSolver: a row not in the leaf's system!");
      return r.pos;
    };
    Coo coo;
    auto add = [&](HYPRE_BigInt gi, HYPRE_BigInt gj, const T &v)
    {
      const long long a = leaf_index(gi), b = leaf_index(gj);
      coo.irn.push_back(static_cast<int>(std::max(a, b) + 1));
      coo.jcn.push_back(static_cast<int>(std::min(a, b) + 1));
      coo.val.push_back(v);
    };
    for (std::size_t k = 0; k < held.size(); k++)
    {
      local_pos.push_back(coo.val.size());
      add(held[k].i, held[k].j, val[to_local[k]]);
    }
    for (std::size_t k = 0; k < got.size(); k++)
    {
      recv_pos.push_back(coo.val.size());
      add(got[k].i, got[k].j, got_v[k]);
    }
    std::vector<HYPRE_BigInt> leaf_schur(nb);
    for (int k = 0; k < nb; k++)
    {
      leaf_schur[k] = n_interior + k;
    }
    // The boundary rows on the last process of the leaf, the interior on their own.
    const bool last = Mpi::Rank(leaf_comm) == Mpi::Size(leaf_comm) - 1;
    const int nl = static_cast<int>(nv) + (last ? nb : 0);
    leaf_grid = std::make_unique<BlockCyclicGrid>(leaf_comm, nb, 0, mb);
    leaf = std::make_unique<MumpsSchurSolverT<T>>(
        leaf_comm, n_interior + nb, nl, std::move(coo), leaf_schur, 0.0, true, false,
        std::vector<int>{}, SymbolicFactorization::DEFAULT, mb, leaf_grid->NumProcessRows(),
        leaf_grid->NumProcessCols(), true);
  }
  root_grid = std::make_unique<BlockCyclicGrid>(comm, ns + nk, 0, mb);
  Factor(true);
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
}

template <typename T>
void HierarchicalSchurSolverT<T>::Factor(bool first)
{
  const int nranks = Mpi::Size(comm);
  if (!first)
  {
    // The new values to the leaves, along the paths of the first factorization.
    std::vector<std::vector<T>> out(nranks);
    std::size_t k = 0;
    for (int q = 0; q < nranks; q++)
    {
      for (int m = 0; m < send_cnt[q]; m++, k++)
      {
        out[q].push_back(val[to_send[k]]);
      }
    }
    const auto got_v = Exchange(comm, out);
    if (leaf)
    {
      auto &lv = leaf->Values();
      for (std::size_t m = 0; m < to_local.size(); m++)
      {
        lv[local_pos[m]] = val[to_local[m]];
      }
      for (std::size_t m = 0; m < got_v.size(); m++)
      {
        lv[recv_pos[m]] = got_v[m];
      }
      leaf->Refactor();
    }
  }

  // The root's front: its own entries (both triangles), and the leaves' Schur complements.
  std::vector<std::vector<GridEntry<T>>> out(nranks);
  for (std::size_t k = 0; k < to_root.size(); k++)
  {
    const auto [a, b] = root_ij[k];
    const T v = val[to_root[k]];
    out[root_grid->Owner(a, b)].push_back({a, b, v});
    if (a != b)
    {
      out[root_grid->Owner(b, a)].push_back({b, a, v});
    }
  }
  if (leaf && leaf_grid->InGrid())
  {
    const auto &S = leaf->SchurBlocks();
    const int ld = leaf_grid->LeadingDim();
    for (int c = 0; c < leaf_grid->LocalCols(); c++)
    {
      const int b = boundary_root[leaf_grid->GlobalCol(c)];
      for (int r = 0; r < leaf_grid->LocalRows(); r++)
      {
        const int a = boundary_root[leaf_grid->GlobalRow(r)];
        out[root_grid->Owner(a, b)].push_back(
            {a, b, S[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld]});
      }
    }
  }
  const auto in = Exchange(comm, out);
  front.assign(root_grid->LocalSize(), T(0.0));
  for (const auto &e : in)
  {
    front[root_grid->LocalIndex(e.a, e.b)] += e.v;
  }
  EliminateSeparator();
}

template <typename T>
void HierarchicalSchurSolverT<T>::EliminateSeparator()
{
  // F = [F_ss F_sk; F_ks F_kk]: the LU of the separator's rows [F_ss F_sk] = P L [U_ss
  // U_sk] (pivoting within them), then F_kk - F_ks U_ss^-1 U_sk, the Schur complement.
  constexpr bool real = std::is_same_v<T, double>;
  const int f = ns + nk;
  const T one(1.0), minus(-1.0);
  int info = 0;
#if defined(PALACE_WITH_SCALAPACK)
  BlacsContext blacs(*root_grid);
  if (ns > 0 && root_grid->InGrid())
  {
    const int lld = root_grid->LeadingDim(), izero = 0, ione = 1, ik = ns + 1,
              ctxt = blacs.Context();
    std::array<int, 9> desc{};
    descinit_(desc.data(), &f, &f, &mb, &mb, &izero, &izero, &ctxt, &lld, &info);
    std::vector<int> ipiv(root_grid->LocalRows() + mb, 0);
    if (info == 0)
    {
      if constexpr (real)
      {
        pdgetrf_(&ns, &f, front.data(), &ione, &ione, desc.data(), ipiv.data(), &info);
      }
      else
      {
        pzgetrf_(&ns, &f, front.data(), &ione, &ione, desc.data(), ipiv.data(), &info);
      }
    }
    if (info == 0 && nk > 0)
    {
      if constexpr (real)
      {
        pdtrsm_("R", "U", "N", "N", &nk, &ns, &one, front.data(), &ione, &ione, desc.data(),
                front.data(), &ik, &ione, desc.data());
        pdgemm_("N", "N", &nk, &nk, &ns, &minus, front.data(), &ik, &ione, desc.data(),
                front.data(), &ione, &ik, desc.data(), &one, front.data(), &ik, &ik,
                desc.data());
      }
      else
      {
        pztrsm_("R", "U", "N", "N", &nk, &ns, &one, front.data(), &ione, &ione, desc.data(),
                front.data(), &ik, &ione, desc.data());
        pzgemm_("N", "N", &nk, &nk, &ns, &minus, front.data(), &ik, &ione, desc.data(),
                front.data(), &ione, &ik, desc.data(), &one, front.data(), &ik, &ik,
                desc.data());
      }
    }
  }
#else
  if (ns > 0 && root_grid->InGrid())
  {
    std::vector<int> ipiv(ns, 0);
    if constexpr (real)
    {
      dgetrf_(&ns, &f, front.data(), &f, ipiv.data(), &info);
    }
    else
    {
      zgetrf_(&ns, &f, front.data(), &f, ipiv.data(), &info);
    }
    if (info == 0 && nk > 0)
    {
      T *Fks = front.data() + ns, *Fsk = front.data() + static_cast<std::size_t>(ns) * f,
        *Fkk = Fsk + ns;
      if constexpr (real)
      {
        dtrsm_("R", "U", "N", "N", &nk, &ns, &one, front.data(), &f, Fks, &f);
        dgemm_("N", "N", &nk, &nk, &ns, &minus, Fks, &f, Fsk, &f, &one, Fkk, &f);
      }
      else
      {
        ztrsm_("R", "U", "N", "N", &nk, &ns, &one, front.data(), &f, Fks, &f);
        zgemm_("N", "N", &nk, &nk, &ns, &minus, Fks, &f, Fsk, &f, &one, Fkk, &f);
      }
    }
  }
#endif
  info = Failure(info, comm);
  MFEM_VERIFY(info == 0, "HierarchicalSchurSolver: the elimination of the separator failed "
                         "(info = "
                             << info << ")!");
}

template <typename T>
void HierarchicalSchurSolverT<T>::Refactor()
{
  Factor(false);
}

template <typename T>
std::vector<T> HierarchicalSchurSolverT<T>::ReleaseSchurBlocks(const BlockCyclicGrid &grid)
{
  MFEM_VERIFY(grid.Size() == nk, "HierarchicalSchurSolver: the grid is not of its size!");
  // The trailing block of the root's front, to the processes of the grid that hold it.
  const int nranks = Mpi::Size(comm);
  std::vector<std::vector<GridEntry<T>>> out(nranks);
  if (root_grid->InGrid())
  {
    const int ld = root_grid->LeadingDim();
    for (int c = 0; c < root_grid->LocalCols(); c++)
    {
      const int b = root_grid->GlobalCol(c) - ns;
      for (int r = 0; b >= 0 && r < root_grid->LocalRows(); r++)
      {
        const int a = root_grid->GlobalRow(r) - ns;
        if (a >= 0)
        {
          out[grid.Owner(a, b)].push_back(
              {a, b,
               front[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld]});
        }
      }
    }
  }
  const auto in = Exchange(comm, out);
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
