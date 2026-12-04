// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "hierarchicalschur.hpp"

#if defined(MFEM_USE_MUMPS)

#include <algorithm>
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

// The width of the column blocks of the update of a boundary of nb rows (a multiple of the
// block size, about a sixteenth of the boundary; see EliminateFront).
int UpdateWidth(int nb, int mb)
{
  return std::max(mb, (nb / 16 + mb - 1) / mb * mb);
}

// The multiply-adds of the elimination of a front of a separator of nv rows and a boundary
// of nb (see EliminateFront): the LU of the separator's rows, the solve with the
// boundary's, and the update of the boundary's lower triangle by column blocks.
long double FrontMadds(int nv, int nb, int mb)
{
  const int w = UpdateWidth(nb, mb);
  long double madds = static_cast<long double>(nv) * nv * nv / 3.0L +
                      static_cast<long double>(nv) * nv * nb;
  for (int j0 = 0; j0 < nb; j0 += w)
  {
    madds += static_cast<long double>(nb - j0) * std::min(w, nb - j0) * nv;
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

// The dense elimination of the first nv rows and columns of a front [V, B] on a grid (F,
// the local part of this process): [F_VV F_VB] = P L [U_VV U_VB], pivoting within V, then
// F_BB - F_BV U_VV^-1 U_VB, the Schur complement on B, in the lower triangle of the
// trailing block (the upper one is left as it was). Returns the flops of the elimination.
// Collective on the grid's communicator.
template <typename T>
double EliminateFront(const BlockCyclicGrid &grid, std::vector<T> &F, int nv, int nb)
{
  constexpr bool real = std::is_same_v<T, double>;
  const int f = nv + nb, mb = grid.BlockSize();
  const T one(1.0), minus(-1.0);
  int info = 0;
  // The update of the boundary is symmetric: only its lower triangle is computed, by column
  // blocks of width w, each from its diagonal down. The blocks on the diagonal are computed
  // whole.
  const int w = UpdateWidth(nb, mb);
#if defined(PALACE_WITH_SCALAPACK)
  BlacsContext blacs(grid);
  if (nv > 0 && grid.InGrid())
  {
    const int lld = grid.LeadingDim(), izero = 0, ione = 1, ik = nv + 1,
              ctxt = blacs.Context();
    std::array<int, 9> desc{};
    descinit_(desc.data(), &f, &f, &mb, &mb, &izero, &izero, &ctxt, &lld, &info);
    std::vector<int> ipiv(grid.LocalRows() + mb, 0);
    if (info == 0)
    {
      if constexpr (real)
      {
        pdgetrf_(&nv, &f, F.data(), &ione, &ione, desc.data(), ipiv.data(), &info);
      }
      else
      {
        pzgetrf_(&nv, &f, F.data(), &ione, &ione, desc.data(), ipiv.data(), &info);
      }
    }
    if (info == 0 && nb > 0)
    {
      if constexpr (real)
      {
        pdtrsm_("R", "U", "N", "N", &nb, &nv, &one, F.data(), &ione, &ione, desc.data(),
                F.data(), &ik, &ione, desc.data());
      }
      else
      {
        pztrsm_("R", "U", "N", "N", &nb, &nv, &one, F.data(), &ione, &ione, desc.data(),
                F.data(), &ik, &ione, desc.data());
      }
      for (int j0 = 0; j0 < nb; j0 += w)
      {
        const int m = nb - j0, n = std::min(w, nb - j0), ij = ik + j0;
        if constexpr (real)
        {
          pdgemm_("N", "N", &m, &n, &nv, &minus, F.data(), &ij, &ione, desc.data(),
                  F.data(), &ione, &ij, desc.data(), &one, F.data(), &ij, &ij, desc.data());
        }
        else
        {
          pzgemm_("N", "N", &m, &n, &nv, &minus, F.data(), &ij, &ione, desc.data(),
                  F.data(), &ione, &ij, desc.data(), &one, F.data(), &ij, &ij, desc.data());
        }
      }
    }
  }
#else
  if (nv > 0 && grid.InGrid())
  {
    std::vector<int> ipiv(nv, 0);
    if constexpr (real)
    {
      dgetrf_(&nv, &f, F.data(), &f, ipiv.data(), &info);
    }
    else
    {
      zgetrf_(&nv, &f, F.data(), &f, ipiv.data(), &info);
    }
    if (info == 0 && nb > 0)
    {
      T *Fbv = F.data() + nv;
      if constexpr (real)
      {
        dtrsm_("R", "U", "N", "N", &nb, &nv, &one, F.data(), &f, Fbv, &f);
      }
      else
      {
        ztrsm_("R", "U", "N", "N", &nb, &nv, &one, F.data(), &f, Fbv, &f);
      }
      for (int j0 = 0; j0 < nb; j0 += w)
      {
        const int m = nb - j0, n = std::min(w, nb - j0);
        T *L = Fbv + j0, *U = F.data() + static_cast<std::size_t>(nv + j0) * f,
          *C = U + nv + j0;
        if constexpr (real)
        {
          dgemm_("N", "N", &m, &n, &nv, &minus, L, &f, U, &f, &one, C, &f);
        }
        else
        {
          zgemm_("N", "N", &m, &n, &nv, &minus, L, &f, U, &f, &one, C, &f);
        }
      }
    }
  }
#endif
  info = Failure(info, grid.GetComm());
  MFEM_VERIFY(info == 0,
              "HierarchicalSchurSolver: the elimination of a separator failed (info = "
                  << info << ")!");
  return (real ? 2.0 : 8.0) * static_cast<double>(FrontMadds(nv, nb, mb));
}

// The node of a Schur variable (see HierarchicalSchurSolverT::RowInfo), and that of an
// entry among Schur variables, which goes to the root's front.
constexpr int kSchurNode = -2, kRootKept = -3;

// The leaves are rebalanced when the slowest takes a second at least and would take a tenth
// less (see HierarchicalSchurSolverT::BalancedLeafProcesses).
constexpr double kBalanceSeconds = 1.0, kBalanceGain = 0.9;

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
  for (int d = max_depth - 1; d >= top; d--)
  {
    std::vector<int> at;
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
    const auto share = Proportional(work, nranks);
    for (std::size_t i = 0, r0 = 0; i < at.size(); r0 += share[i++])
    {
      auto &L = layout[at[i] + 1];
      L.r0 = static_cast<int>(r0);
      L.np = share[i];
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
    fr.depth = d;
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
  for (auto &fr : fronts)
  {
    if (fr.depth == top)
    {
      continue;
    }
    std::vector<std::vector<int>> out(nranks);
    const Node *nd = node_at(fr.depth);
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
  // entries it holds of its node there (both triangles), its leaf's Schur complement to its
  // parent's front, and the front it took part in at the depth below to its parent's (its
  // lower triangle, with the upper one by symmetry); then each front is added up and
  // eliminated.
  std::vector<double> level_seconds, level_flops, level_fastest;
  for (std::size_t l = 0; l < fronts.size(); l++)
  {
    Front &fr = fronts[l];
    std::vector<std::vector<GridEntry<T>>> out(nranks);
    auto send = [&](const Layout &L, int a, int b, const T &v)
    { out[L.Owner(a, b, mb)].push_back({a, b, v}); };
    if (fr.depth < leaf_depth)
    {
      const Node &nd = nodes[leaf_depth - 1 - fr.depth];
      const Layout &L = layout[nd.id + 1];
      for (std::size_t m = 0; m < nd.held.size(); m++)
      {
        const auto [a, b] = nd.ij[m];
        const T v = held_val[nd.held[m]];
        send(L, a, b, v);
        if (a != b)
        {
          send(L, b, a, v);
        }
      }
    }
    if (fr.depth == leaf_depths[work_leaf] - 1 && leaf && leaf_grid->InGrid())
    {
      const Layout &L = layout[leaf_parent[work_leaf] + 1];
      const auto &S = leaf->SchurBlocks();
      const int ld = leaf_grid->LeadingDim();
      for (int c = 0; c < leaf_grid->LocalCols(); c++)
      {
        const int b = work_up[leaf_grid->GlobalCol(c)];
        for (int r = 0; r < leaf_grid->LocalRows(); r++)
        {
          send(L, work_up[leaf_grid->GlobalRow(r)], b,
               S[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld]);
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
              const T &v =
                  ch.front[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld];
              send(L, ch.up[gr], ch.up[gc], v);
              if (gr != gc)
              {
                send(L, ch.up[gc], ch.up[gr], v);
              }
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
  }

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
