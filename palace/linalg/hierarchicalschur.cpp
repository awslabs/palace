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
#include "linalg/denseldlt.hpp"
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"

namespace palace
{

namespace
{

// Exchanges plain records E grouped by destination process (out[q], released as they are
// sent): returns those this process receives, in process order, with their counts. The
// counts are of records, of an MPI type of their size, so that more than 2 GB can pass.
// Collective.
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

// As Exchange, in two stages so that two nodes exchange one message per process rather than
// one per pair of processes: within each node, to the process of the destination's rank on
// it (node); then from there to the destination (peers, the processes of the same rank on
// every node). rank_at holds each node's process at each rank. The records arrive by the
// node of their sender, then by its rank there. Collective.
template <typename E>
std::vector<E> NodeExchange(MPI_Comm node, MPI_Comm peers, int nodes, int per_node,
                            const std::vector<int> &rank_at,
                            std::vector<std::vector<E>> out)
{
  static_assert(std::is_trivially_copyable_v<E>);
  constexpr auto int_max = static_cast<std::size_t>(std::numeric_limits<int>::max());
  MPI_Datatype type;
  MPI_Type_contiguous(static_cast<int>(sizeof(E)), MPI_BYTE, &type);
  MPI_Type_commit(&type);
  auto displacements = [](const std::vector<int> &c)
  {
    std::vector<int> d(c.size(), 0);
    for (std::size_t k = 1; k < c.size(); k++)
    {
      d[k] = d[k - 1] + c[k - 1];
    }
    return d;
  };
  // Within the node: to the process of each rank r on it, the records for the process of
  // that rank on each node k in turn, with their counts.
  std::vector<int> sub(static_cast<std::size_t>(per_node) * nodes), scnt(per_node, 0);
  std::size_t ns = 0;
  for (int r = 0; r < per_node; r++)
  {
    for (int k = 0; k < nodes; k++)
    {
      const auto c = out[rank_at[static_cast<std::size_t>(k) * per_node + r]].size();
      sub[static_cast<std::size_t>(r) * nodes + k] = static_cast<int>(c);
      ns += c;
    }
  }
  MFEM_VERIFY(ns <= int_max, "HierarchicalSchurSolver: more than 2^31 entries to exchange "
                             "on a process!");
  std::vector<E> sbuf;
  sbuf.reserve(ns);
  for (int r = 0; r < per_node; r++)
  {
    for (int k = 0; k < nodes; k++)
    {
      auto &o = out[rank_at[static_cast<std::size_t>(k) * per_node + r]];
      scnt[r] += static_cast<int>(o.size());
      sbuf.insert(sbuf.end(), o.begin(), o.end());
      std::vector<E>().swap(o);
    }
  }
  std::vector<int> rsub(sub.size()), rcnt(per_node, 0);
  MPI_Alltoall(sub.data(), nodes, MPI_INT, rsub.data(), nodes, MPI_INT, node);
  std::size_t nm = 0;
  for (int s = 0; s < per_node; s++)
  {
    for (int k = 0; k < nodes; k++)
    {
      rcnt[s] += rsub[static_cast<std::size_t>(s) * nodes + k];
    }
    nm += static_cast<std::size_t>(rcnt[s]);
  }
  MFEM_VERIFY(nm <= int_max, "HierarchicalSchurSolver: more than 2^31 entries to exchange "
                             "on a process!");
  std::vector<E> mid(nm);
  MPI_Alltoallv(sbuf.data(), scnt.data(), displacements(scnt).data(), type, mid.data(),
                rcnt.data(), displacements(rcnt).data(), type, node);
  std::vector<E>().swap(sbuf);
  // Between the nodes: to the process of this rank on each node k, the records of all
  // this node's processes for it, by their ranks.
  const auto rdsp = displacements(rcnt);
  std::vector<int> pcnt(nodes, 0);
  std::vector<E> pbuf;
  pbuf.reserve(nm);
  for (int k = 0; k < nodes; k++)
  {
    for (int s = 0; s < per_node; s++)
    {
      std::size_t off = static_cast<std::size_t>(rdsp[s]);
      for (int j = 0; j < k; j++)
      {
        off += static_cast<std::size_t>(rsub[static_cast<std::size_t>(s) * nodes + j]);
      }
      const int c = rsub[static_cast<std::size_t>(s) * nodes + k];
      pbuf.insert(pbuf.end(), mid.begin() + static_cast<std::ptrdiff_t>(off),
                  mid.begin() + static_cast<std::ptrdiff_t>(off + c));
      pcnt[k] += c;
    }
  }
  std::vector<E>().swap(mid);
  std::vector<int> qcnt(nodes);
  MPI_Alltoall(pcnt.data(), 1, MPI_INT, qcnt.data(), 1, MPI_INT, peers);
  std::size_t nr = 0;
  for (int k = 0; k < nodes; k++)
  {
    nr += static_cast<std::size_t>(qcnt[k]);
  }
  MFEM_VERIFY(nr <= int_max, "HierarchicalSchurSolver: more than 2^31 entries to exchange "
                             "on a process!");
  std::vector<E> in(nr);
  MPI_Alltoallv(pbuf.data(), pcnt.data(), displacements(pcnt).data(), type, in.data(),
                qcnt.data(), displacements(qcnt).data(), type, peers);
  MPI_Type_free(&type);
  return in;
}

// The wall time, once the processes of comm have reached it.
double Wall(MPI_Comm comm)
{
  MPI_Barrier(comm);
  return MPI_Wtime();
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

// The node of a Schur variable (see HierarchicalSchurSolverT::RowInfo), and that of an
// entry among Schur variables, which goes to the root's front.
constexpr int kSchurNode = -2, kRootKept = -3;

// The leaves are rebalanced when the slowest takes a second at least and would take a tenth
// less (see HierarchicalSchurSolverT::BalancedLeafProcesses).
constexpr double kBalanceSeconds = 1.0, kBalanceGain = 0.9;

// The leaves are factored by MUMPS's BLR within this share of the compression tolerance,
// which keeps their errors below the fronts' at little cost.
constexpr double kLeafCompression = 0.01;

// The slot of a leaf in the entries of the solves (see HierarchicalSchurSolverT::Dest).
constexpr int kLeafSlot = -1;

// An entry of the right-hand sides or solutions of a solve: its front's level (or
// kLeafSlot), its local row there, its column in the batch, and its value.
template <typename T>
struct SolveEntry
{
  int slot, row, k;
  T v;
};

// The entries of a vector of the solves on the host, and back.
void HostGet(const mfem::Vector &x, std::vector<double> &out)
{
  const double *p = x.HostRead();
  out.assign(p, p + x.Size());
}

void HostGet(const ComplexVector &x, std::vector<std::complex<double>> &out)
{
  const double *r = x.Real().HostRead(), *i = x.Imag().HostRead();
  out.resize(x.Size());
  for (int j = 0; j < x.Size(); j++)
  {
    out[j] = {r[j], i[j]};
  }
}

void HostSet(mfem::Vector &x, const std::vector<double> &in)
{
  double *p = x.HostWrite();
  std::copy(in.begin(), in.end(), p);
}

void HostSet(ComplexVector &x, const std::vector<std::complex<double>> &in)
{
  double *r = x.Real().HostWrite(), *i = x.Imag().HostWrite();
  for (std::size_t j = 0; j < in.size(); j++)
  {
    r[j] = in[j].real();
    i[j] = in[j].imag();
  }
}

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

// The trailing block from row and column offset of a matrix on a grid (F, the local part of
// this process, of which the lower triangle is referenced), to the processes of a grid of
// its size: its lower triangle, with the upper one by symmetry. Collective on comm.
template <typename T>
std::vector<T> ReleaseTrailing(MPI_Comm comm, const BlockCyclicGrid &from,
                               const std::vector<T> &F, int offset,
                               const BlockCyclicGrid &to)
{
  std::vector<std::vector<GridEntry<T>>> out(Mpi::Size(comm));
  if (from.InGrid())
  {
    const int ld = from.LeadingDim();
    for (int c = 0; c < from.LocalCols(); c++)
    {
      const int b = from.GlobalCol(c) - offset;
      for (int r = 0; b >= 0 && r < from.LocalRows(); r++)
      {
        const int a = from.GlobalRow(r) - offset;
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
  const auto in = Exchange(comm, std::move(out));
  std::vector<T> local(to.LocalSize(), T(0.0));
  for (const auto &e : in)
  {
    local[to.LocalIndex(e.a, e.b)] = e.v;
  }
  return local;
}

}  // namespace

template <typename T>
HierarchicalSchurSolverT<T>::HierarchicalSchurSolverT(
    MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc, Coo &&A,
    const std::vector<HYPRE_BigInt> &schur_vars, const NestedDissectionOrder &tree,
    int block, double compression_tol, int border, bool keep_factors,
    std::vector<int> vector_rows)
  : comm(comm), mb(block), nk(static_cast<int>(schur_vars.size())),
    compression_tol(compression_tol), border0(n_glob - border), keep(keep_factors),
    vec_rows(std::move(vector_rows)), irn(std::move(A.irn)), jcn(std::move(A.jcn)),
    val(std::move(A.val))
{
  const double t_setup = Wall(comm);
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  MFEM_VERIFY(static_cast<int>(tree.node.size()) == n_loc &&
                  static_cast<int>(tree.leaf.size()) == nranks,
              "HierarchicalSchurSolver: the tree is not of these rows and processes!");
  MFEM_VERIFY(irn.size() == val.size() && jcn.size() == val.size(),
              "HierarchicalSchurSolver: wrong entries!");
  MFEM_VERIFY(nk > 0, "HierarchicalSchurSolver: no Schur variables!");
  if (vec_rows.empty())
  {
    vec_rows.resize(n_loc);
    std::iota(vec_rows.begin(), vec_rows.end(), 0);
  }
  MFEM_VERIFY(static_cast<int>(vec_rows.size()) == n_loc,
              "HierarchicalSchurSolver: not a vector index for each row!");

  // The processes by node, if every node holds as many.
  {
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &topology.node);
    const int local = Mpi::Rank(topology.node), size = Mpi::Size(topology.node);
    int sizes[2] = {-size, size};
    MPI_Allreduce(MPI_IN_PLACE, sizes, 2, MPI_INT, MPI_MAX, comm);
    MPI_Comm leaders;
    MPI_Comm_split(comm, (local == 0) ? 0 : MPI_UNDEFINED, rank, &leaders);
    int index = 0;
    if (leaders != MPI_COMM_NULL)
    {
      index = Mpi::Rank(leaders);
      topology.nodes = Mpi::Size(leaders);
      MPI_Comm_free(&leaders);
    }
    MPI_Bcast(&index, 1, MPI_INT, 0, topology.node);
    MPI_Bcast(&topology.nodes, 1, MPI_INT, 0, topology.node);
    topology.per_node = size;
    topology.valid = (-sizes[0] == sizes[1]);
    MPI_Comm_split(comm, local, index, &topology.peers);
    if (topology.valid)
    {
      // The rank of the process of each node at each rank on it.
      std::vector<int> mine = {index * size + local, rank}, all(2 * nranks);
      MPI_Allgather(mine.data(), 2, MPI_INT, all.data(), 2, MPI_INT, comm);
      topology.rank_at.assign(nranks, 0);
      for (int q = 0; q < nranks; q++)
      {
        topology.rank_at[all[2 * q]] = all[2 * q + 1];
      }
    }
  }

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
  schur_sorted = spos;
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

  // Where each front lies: every node's sizes and the first process of each subtree. The
  // nodes at each depth share the processes in proportion to the flops of their fronts, or
  // to their memory where that share is larger, in contiguous ranges in subtree order: a
  // level waits for its slowest front.
  layout.assign(nn + 1, Layout{});
  std::vector<char> is_front(nn + 1, 0);
  {
    std::vector<int> mine;
    for (const auto &node : nodes)
    {
      if (Mpi::Rank(node.comm) == 0)
      {
        const auto nborder = std::count_if(node.B.begin(), node.B.end(),
                                           [this](HYPRE_BigInt g) { return g >= border0; });
        mine.insert(mine.end(),
                    {node.id, node.depth, static_cast<int>(node.V.size()),
                     static_cast<int>(node.B.size()), static_cast<int>(nborder)});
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
    for (std::size_t k = 0; k < all.size(); k += 5)
    {
      auto &L = layout[all[k] + 1];
      is_front[all[k] + 1] = 1;
      L.depth = all[k + 1];
      L.nv = all[k + 2];
      L.nb = all[k + 3];
      L.nborder = all[k + 4];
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
    // Each front's share: the larger of its shares of the level's flops and dense memory,
    // so that a front of few flops but a wide boundary still spreads its memory.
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
    std::vector<std::vector<int>> ups(nranks);
    const Node *nd = node_at(fr.depth);
    if (nd && Mpi::Rank(nd->comm) == 0)
    {
      const auto &L = layout[nd->id + 1];
      for (int q = L.r0; q < L.r0 + L.np; q++)
      {
        ups[q] = nd->up;
      }
    }
    fr.up = Exchange(comm, std::move(ups));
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
  std::vector<double> seconds(nl, 0.0), memory(nl, 0.0), used(nl, 0.0);
  seconds[work_leaf] = leaf_own_seconds;
  memory[work_leaf] = static_cast<double>(peak1 - peak0);
  used[work_leaf] = leaf ? leaf->MemoryUsed() : 0.0;
  MPI_Allreduce(MPI_IN_PLACE, seconds.data(), nl, MPI_DOUBLE, MPI_MAX, comm);
  MPI_Allreduce(MPI_IN_PLACE, memory.data(), nl, MPI_DOUBLE, MPI_SUM, comm);
  MPI_Allreduce(MPI_IN_PLACE, used.data(), nl, MPI_DOUBLE, MPI_MAX, comm);
  // Not where a node would then pass its share of the memory (see RebalancedLeafProcesses).
  const auto [balanced, node_share] =
      RebalancedLeafProcesses(seconds, leaf_np, memory, used, peak1 - peak0,
                              memory_reporting::kNodeMemoryFraction, nranks, comm);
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
               "slowest in about {:.1f} s (from {:.1f} s){}\n",
               *lo_new, *hi_new, *lo, *hi, expected, slowest,
               (node_share > 0.0) ? fmt::format(", the fullest node then at about {:.0f}% "
                                                "of its memory",
                                                100.0 * node_share)
                                  : std::string());
    RebalanceLeaves(balanced);
  }
  else if (node_share > 0.0)
  {
    Mpi::Print(comm,
               " Hierarchical condensation: the leaves not rebalanced, which would take a "
               "node to about {:.0f}% of its memory, past {:.0f}%\n",
               100.0 * node_share, 100.0 * memory_reporting::kNodeMemoryFraction);
  }
}

template <typename T>
HierarchicalSchurSolverT<T>::~HierarchicalSchurSolverT()
{
  for (MPI_Comm *c : {&topology.node, &topology.peers})
  {
    if (*c != MPI_COMM_NULL)
    {
      MPI_Comm_free(c);
    }
  }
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
  released = false;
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
      for (std::size_t l = 0; l < fronts.size() && l < plans.size(); l++)
      {
        for (int d : leaf_depths)
        {
          plans[l].valid = plans[l].valid && fronts[l].depth != d - 1;
        }
      }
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

  // The fronts, from the deepest to the root. At each depth, every process sends its held
  // entries of its node there, its leaf's Schur complement and its front of the depth below
  // to the lower triangle of their parents' fronts (see EliminateFront), each of which is
  // then assembled and eliminated.
  std::vector<double> level_seconds, level_flops, level_fastest;
  std::vector<std::array<double, 11>> level_slowest;
  // The tiles of each level's fronts in BLR: compressed, dense, dropped, the sum of the
  // ranks, the entries stored and dense, and the compressed and dense tiles and the ranks
  // by the third of V of their panel.
  std::vector<std::array<double, 15>> level_blr;
  // Each level's exchange: whether by records, its volume (bytes sent), and the time of its
  // packing, of the exchange itself and of its assembly.
  std::vector<std::array<double, 5>> level_exchange;
  if (plans.size() != fronts.size())
  {
    plans.assign(fronts.size(), LevelPlan{});
  }
  for (std::size_t l = 0; l < fronts.size(); l++)
  {
    Front &fr = fronts[l];
    LevelPlan &plan = plans[l];
    const bool records = !plan.valid;
    std::vector<std::vector<GridEntry<T>>> out(records ? nranks : 0);
    std::vector<std::vector<T>> values(records ? 0 : nranks);
    // Through the nodes where they hold as many processes each (the same order every time).
    auto exchange = [&](auto &&buckets)
    {
      return topology.valid
                 ? NodeExchange(topology.node, topology.peers, topology.nodes,
                                topology.per_node, topology.rank_at, std::move(buckets))
                 : Exchange(comm, std::move(buckets));
    };
    auto send = [&](const Layout &L, int a, int b, const T &v)
    {
      const int i = std::max(a, b), j = std::min(a, b), q = L.Owner(i, j, mb);
      if (records)
      {
        out[q].push_back({i, j, v});
      }
      else
      {
        values[q].push_back(v);
      }
    };
    if (fr.depth < leaf_depth)
    {
      const Node &nd = nodes[leaf_depth - 1 - fr.depth];
      const Layout &L = layout[nd.id + 1];
      for (std::size_t m = 0; m < nd.held.size(); m++)
      {
        send(L, nd.ij[m][0], nd.ij[m][1], held_val[nd.held[m]]);
      }
    }
    if (fr.depth == leaf_depths[work_leaf] - 1 && leaf && leaf_grid->InGrid())
    {
      // MUMPS's Schur complement is complete: of each pair of its entries, the one whose
      // row is the lower in the parent's front.
      const Layout &L = layout[leaf_parent[work_leaf] + 1];
      const auto &S = leaf->SchurBlocks();
      const int ld = leaf_grid->LeadingDim();
      for (int c = 0; c < leaf_grid->LocalCols(); c++)
      {
        const int b = work_up[leaf_grid->GlobalCol(c)];
        for (int r = 0; r < leaf_grid->LocalRows(); r++)
        {
          const int a = work_up[leaf_grid->GlobalRow(r)];
          if (a >= b)
          {
            send(L, a, b,
                 S[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld]);
          }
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
              send(
                  L, ch.up[gr], ch.up[gc],
                  ch.front[static_cast<std::size_t>(r) + static_cast<std::size_t>(c) * ld]);
            }
          }
        }
      }
      if (keep && ch.grid->InGrid())
      {
        // Its eliminated columns kept, the first of its local columns.
        ch.front.resize(static_cast<std::size_t>(ch.grid->LeadingDim()) *
                        BlockCyclicGrid::LocalCount(ch.nv, mb, ch.grid->MyCol(),
                                                    ch.grid->NumProcessCols()));
        ch.front.shrink_to_fit();
      }
      else
      {
        std::vector<T>().swap(ch.front);
      }
    }
    {
      std::array<double, 5> ex = {records ? 1.0 : 0.0, 0.0, MPI_Wtime() - t, 0.0, 0.0};
      double t0 = MPI_Wtime();
      if (fr.grid->InGrid())
      {
        fr.front.assign(fr.grid->LocalSize(), T(0.0));
      }
      if (records)
      {
        // The entries with their rows, and where they go, for the plan.
        plan.send.assign(nranks, 0);
        for (int q = 0; q < nranks; q++)
        {
          plan.send[q] = static_cast<int>(out[q].size());
          ex[1] += static_cast<double>(sizeof(GridEntry<T>)) * plan.send[q];
        }
        const auto in = exchange(std::move(out));
        ex[3] = MPI_Wtime() - t0;
        t0 = MPI_Wtime();
        plan.runs.clear();
        for (const auto &e : in)
        {
          const auto k = static_cast<long long>(fr.grid->LocalIndex(e.a, e.b));
          fr.front[k] += e.v;
          if (!plan.runs.empty() && plan.runs.back().first + plan.runs.back().second == k)
          {
            plan.runs.back().second++;
          }
          else
          {
            plan.runs.emplace_back(k, 1);
          }
        }
        plan.valid = true;
      }
      else
      {
        // The values alone, in the order of the plan.
        for (int q = 0; q < nranks; q++)
        {
          MFEM_VERIFY(
              static_cast<int>(values[q].size()) == plan.send[q],
              "HierarchicalSchurSolver: the entries of a level are not those of its "
              "plan!");
          ex[1] += static_cast<double>(sizeof(T)) * plan.send[q];
        }
        const auto rbuf = exchange(std::move(values));
        ex[3] = MPI_Wtime() - t0;
        t0 = MPI_Wtime();
        std::size_t e = 0;
        for (const auto &[k, len] : plan.runs)
        {
          for (int i = 0; i < len; i++)
          {
            fr.front[static_cast<std::size_t>(k) + i] += rbuf[e++];
          }
        }
      }
      ex[4] = MPI_Wtime() - t0;
      level_exchange.push_back(ex);
    }
    const double t_assembled = Wall(comm);
    t_exchange += t_assembled - t;
    FrontSeconds stages;
    BlrStats blr;
    double flops = 0.0;
    if (compression_tol > 0.0 && !keep)
    {
      // Each process's flops, the front's their sum.
      flops = EliminateFrontBlr(*fr.grid, fr.front, fr.nv, fr.nb, layout[fr.id + 1].nborder,
                                compression_tol, &stages, &blr);
      MPI_Allreduce(MPI_IN_PLACE, &flops, 1, MPI_DOUBLE, MPI_SUM, fr.comm);
    }
    else
    {
      flops = EliminateFront(*fr.grid, fr.front, fr.nv, fr.nb, &stages,
                             keep ? &fr.kept : nullptr);
    }
    level_blr.push_back(
        {static_cast<double>(blr.compressed), static_cast<double>(blr.dense),
         static_cast<double>(blr.dropped), static_cast<double>(blr.rank_sum),
         blr.stored_entries, blr.dense_entries, static_cast<double>(blr.compressed_by[0]),
         static_cast<double>(blr.compressed_by[1]),
         static_cast<double>(blr.compressed_by[2]), static_cast<double>(blr.dense_by[0]),
         static_cast<double>(blr.dense_by[1]), static_cast<double>(blr.dense_by[2]),
         static_cast<double>(blr.rank_by[0]), static_cast<double>(blr.rank_by[1]),
         static_cast<double>(blr.rank_by[2])});
    const double own =
        fr.grid->InGrid() ? MPI_Wtime() - t_assembled : std::numeric_limits<double>::max();
    // The front's sizes, processes, time and stages (each of its slowest process), for
    // the slowest front of the depth.
    std::array<double, 11> slowest = {static_cast<double>(fr.nv),
                                      static_cast<double>(fr.nb),
                                      static_cast<double>(Mpi::Size(fr.comm)),
                                      static_cast<double>(fr.grid->NumProcessRows()),
                                      static_cast<double>(fr.grid->NumProcessCols()),
                                      flops,
                                      fr.grid->InGrid() ? own : 0.0,
                                      stages.blocks,
                                      stages.exchanges,
                                      stages.panels,
                                      stages.rest};
    MPI_Allreduce(MPI_IN_PLACE, slowest.data() + 6, 5, MPI_DOUBLE, MPI_MAX, fr.comm);
    level_slowest.push_back(slowest);
    flops = (Mpi::Rank(fr.comm) == 0) ? flops : 0.0;  // once per front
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
  const double leaf_own = t_own;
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

  // The slowest front of each level: its sizes, processes and grid, and the time of the
  // stages of its elimination (see EliminateFront).
  for (std::size_t l = 0; l < level_slowest.size(); l++)
  {
    auto &f = level_slowest[l];
    struct
    {
      double seconds;
      int rank;
    } mine = {f[6], Mpi::Rank(comm)};
    MPI_Allreduce(MPI_IN_PLACE, &mine, 1, MPI_DOUBLE_INT, MPI_MAXLOC, comm);
    MPI_Bcast(f.data(), static_cast<int>(f.size()), MPI_DOUBLE, mine.rank, comm);
    std::string blr;
    if (compression_tol > 0.0 && !keep)
    {
      // The level's tiles, of all its fronts (in BLR unless the factors are kept).
      auto &z = level_blr[l];
      MPI_Allreduce(MPI_IN_PLACE, z.data(), static_cast<int>(z.size()), MPI_DOUBLE, MPI_SUM,
                    comm);
      const double tiles = std::max(z[0] + z[1] + z[2], 1.0);
      std::string thirds;
      for (int q = 0; q < 3; q++)
      {
        thirds += fmt::format("{}{:.1f} ({:.1f}%)", (q > 0) ? " / " : "",
                              z[12 + q] / std::max(z[6 + q], 1.0),
                              100.0 * z[9 + q] / std::max(z[6 + q] + z[9 + q], 1.0));
      }
      blr = fmt::format("; in BLR, {:.0f} tiles: {:.1f}% compressed (mean rank {:.1f}), "
                        "{:.1f}% dense, {:.1f}% dropped, storing {:.1f}%; by the thirds of "
                        "V, the mean rank (dense) {}",
                        tiles, 100.0 * z[0] / tiles, z[3] / std::max(z[0], 1.0),
                        100.0 * z[1] / tiles, 100.0 * z[2] / tiles,
                        100.0 * z[4] / std::max(z[5], 1.0), thirds);
    }
    Mpi::Print(
        comm,
        "  Fronts, level {:d}: the slowest of {:d} + {:d} rows on {:d} processes ({:d} "
        "x {:d}) in {:.1f} s ({:.0f} Gflop/s): blocks {:.1f} s, exchanges {:.1f} s, "
        "panels {:.1f} s, the rest {:.1f} s{}\n",
        l + 1, static_cast<long long>(f[0]), static_cast<long long>(f[1]),
        static_cast<int>(f[2]), static_cast<int>(f[3]), static_cast<int>(f[4]), f[6],
        f[5] / std::max(f[6], 1.0e-9) / 1.0e9, f[7], f[8], f[9], f[10], blr);
  }

  // Each level's exchange: its volume, and the time of its stages, each of the slowest
  // process.
  for (std::size_t l = 0; l < level_exchange.size(); l++)
  {
    auto &ex = level_exchange[l];
    MPI_Allreduce(MPI_IN_PLACE, &ex[1], 1, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(MPI_IN_PLACE, &ex[2], 3, MPI_DOUBLE, MPI_MAX, comm);
    Mpi::Print(comm,
               "  Exchange, level {:d}: {:.1f} GB of {} in {:.1f} s: packing {:.1f} s, the "
               "exchange {:.1f} s, assembly {:.1f} s\n",
               l + 1, ex[1] / 1.0e9, (ex[0] > 0.0) ? "records" : "values",
               ex[2] + ex[3] + ex[4], ex[2], ex[3], ex[4]);
  }

  // Each leaf: its rows, its boundary, its processes, and the flops and the time (of its
  // slowest process) of its factorization.
  const int nl = static_cast<int>(leaf_np.size());
  std::vector<double> stats(5 * static_cast<std::size_t>(nl), 0.0);
  if (leaf)
  {
    double *s = stats.data() + 5 * static_cast<std::size_t>(work_leaf);
    s[0] = static_cast<double>(leaf_rows[work_leaf]);
    s[1] = static_cast<double>(work_boundary.size());
    s[2] = leaf_np[work_leaf];
    s[3] = leaf->Flops();
    s[4] = leaf_own;
  }
  MPI_Allreduce(MPI_IN_PLACE, stats.data(), 5 * nl, MPI_DOUBLE, MPI_MAX, comm);
  for (int k = 0; k < nl; k++)
  {
    const double *s = stats.data() + 5 * static_cast<std::size_t>(k);
    Mpi::Print(comm,
               "  Leaf {:d}: {:d} rows, {:d} on its boundary, on {:d} process{}: {:.2e} "
               "flops in {:.1f} s ({:.0f} Gflop/s)\n",
               k, static_cast<long long>(s[0]), static_cast<long long>(s[1]),
               static_cast<int>(s[2]), (s[2] > 1.0) ? "es" : "", s[3], s[4],
               s[3] / std::max(s[4], 1.0e-9) / 1.0e9);
  }
}

template <typename T>
void HierarchicalSchurSolverT<T>::Refactor()
{
  MFEM_VERIFY(!reduced, "HierarchicalSchurSolver: a Reduce is pending its Expand!");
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
double HierarchicalSchurSolverT<T>::RebalancedShare(const std::vector<int> &processes,
                                                    const std::vector<double> &memory,
                                                    int rank)
{
  std::size_t m = 0;
  for (int r0 = 0; m + 1 < processes.size() && rank >= r0 + processes[m];
       r0 += processes[m++])
  {
  }
  return memory[m] / std::max(processes[m], 1);
}

template <typename T>
double HierarchicalSchurSolverT<T>::RebalancedNodeShare(const std::vector<int> &processes,
                                                        const std::vector<double> &memory,
                                                        long own, MPI_Comm comm)
{
  const long extra =
      static_cast<long>(RebalancedShare(processes, memory, Mpi::Rank(comm))) - own;
  const auto use = memory_reporting::ComputeNodeMemoryStats(
      "", memory_reporting::GetPeakMemory() + extra, comm);
  long limit = memory_reporting::GetNodeMemoryLimit();
  Mpi::GlobalMin(1, &limit, comm);
  return (limit > 0) ? static_cast<double>(use.max) / static_cast<double>(limit) : 0.0;
}

template <typename T>
std::pair<std::vector<int>, double> HierarchicalSchurSolverT<T>::RebalancedLeafProcesses(
    const std::vector<double> &seconds, const std::vector<int> &processes,
    const std::vector<double> &memory, const std::vector<double> &used, long own,
    double fraction, int nranks, MPI_Comm comm)
{
  auto balanced = BalancedLeafProcesses(seconds, processes, memory, nranks);
  if (balanced.empty())
  {
    return {balanced, 0.0};
  }
  // A leaf's memory: its processes' growth of peak memory, which an earlier peak can hide,
  // or MUMPS's count of its factorization's, the larger.
  std::vector<double> leaf_memory(memory.size());
  for (std::size_t k = 0; k < memory.size(); k++)
  {
    leaf_memory[k] = std::max(memory[k], used[k]);
  }
  const double share = RebalancedNodeShare(balanced, leaf_memory, own, comm);
  if (share > fraction)
  {
    balanced.clear();
  }
  return {balanced, share};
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

  // The leaf's pivot order on its first process: its interior in the tree's order (see
  // NestedDissection), which MUMPS's analysis need not compute again, then the rows the
  // tree does not order (the extra unknowns of a tree of one leaf), then its boundary, the
  // Schur variables last.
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
  plans_valid = false;
  leaf_nl = 0;
  if (nb == 0 || n == 0)
  {
    MFEM_VERIFY(!keep || n == 0,
                "HierarchicalSchurSolver: a leaf without a boundary keeps no factors for "
                "the solves of its interior!");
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
      leaf_comm, n + nb, nl, std::move(coo), leaf_schur, kLeafCompression * compression_tol,
      true, false, std::vector<int>{}, SymbolicFactorization::DEFAULT, mb,
      leaf_grid->NumProcessRows(), leaf_grid->NumProcessCols(), !keep, std::move(perm),
      false);
  leaf_nl = nl;
  leaf_start = start(i);
}

template <typename T>
std::vector<T> HierarchicalSchurSolverT<T>::ReleaseSchurBlocks(const BlockCyclicGrid &grid)
{
  MFEM_VERIFY(grid.Size() == nk, "HierarchicalSchurSolver: the grid is not of its size!");
  MFEM_VERIFY(!released, "HierarchicalSchurSolver: with the factors kept, the Schur "
                         "complement of a factorization is released once!");
  // The trailing block of the root's front, to the processes of the grid that hold it: its
  // lower triangle (see EliminateFront), with the upper one by symmetry.
  Front &root = fronts.back();
  auto S = ReleaseTrailing(comm, *root.grid, root.front, ns, grid);
  released = keep;
  if (keep && root.grid->InGrid())
  {
    root.front.resize(static_cast<std::size_t>(root.grid->LeadingDim()) *
                      BlockCyclicGrid::LocalCount(ns, mb, root.grid->MyCol(),
                                                  root.grid->NumProcessCols()));
    root.front.shrink_to_fit();
  }
  return S;
}

template <typename T>
std::vector<T> HierarchicalSchurSolverT<T>::ReleaseSchur()
{
  const BlockCyclicGrid grid(comm, nk, 1, mb);
  return grid.GatherToRoot(ReleaseSchurBlocks(grid));
}

template <typename T>
void HierarchicalSchurSolverT<T>::MakeSolvePlans()
{
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  const int n_loc = static_cast<int>(row_node.size());
  auto first_col_row = [this](const Layout &L, int r)
  { return (r / (mb * L.nprow)) * mb + r % mb; };

  // The rows of each front's separator, from the first process of its node's subtree.
  for (auto &fr : fronts)
  {
    std::vector<std::vector<HYPRE_BigInt>> out(nranks);
    for (const auto &nd : nodes)
    {
      if (nd.depth == fr.depth && Mpi::Rank(nd.comm) == 0)
      {
        const auto &L = layout[nd.id + 1];
        for (int q = L.r0; q < L.r0 + L.np; q++)
        {
          out[q] = nd.V;
        }
      }
    }
    fr.V = Exchange(comm, std::move(out));
    MFEM_VERIFY(static_cast<int>(fr.V.size()) == fr.nv,
                "HierarchicalSchurSolver: a front without the rows of its separator!");
  }

  // Where each local row's right-hand side goes: a leaf's interior row to the process of
  // the leaf that holds it (see MakeLeaf), a separator's row and a Schur variable to the
  // first process column of the front of their node, and of the root.
  dest.assign(n_loc, {0, 0, 0});
  const int root_level = static_cast<int>(fronts.size()) - 1;
  const auto &root = layout[fronts.back().id + 1];
  for (int i = 0; i < n_loc; i++)
  {
    const HYPRE_BigInt g = row0 + i;
    if (vpos[i] >= 0)
    {
      const long long n = leaf_rows[home_leaf], p = vpos[i];
      const int np = leaf_np[home_leaf];
      const int j = static_cast<int>(p * np / n);
      const long long first = (static_cast<long long>(j) * n + np - 1) / np;
      dest[i] = {leaf_ranks[home_leaf][j], kLeafSlot, static_cast<int>(p - first)};
    }
    else if (row_node[i] == kSchurNode)
    {
      const auto it =
          std::lower_bound(schur_sorted.begin(), schur_sorted.end(), std::make_pair(g, -1));
      const int r = ns + it->second;
      dest[i] = {root.Owner(r, 0, mb), root_level, first_col_row(root, r)};
    }
    else
    {
      const Node *nd = nullptr;
      for (const auto &node : nodes)
      {
        nd = (node.id == row_node[i]) ? &node : nd;
      }
      MFEM_VERIFY(nd, "HierarchicalSchurSolver: a row of a node off this process's path!");
      const auto &L = layout[nd->id + 1];
      const int r = Find(nd->V, g);
      dest[i] = {L.Owner(r, 0, mb), Level(nd->depth), first_col_row(L, r)};
    }
  }

  // The process and local row of each interior row of the leaf this process factors.
  {
    std::vector<std::vector<std::array<int, 3>>> out(nranks);
    for (int i = 0; i < n_loc; i++)
    {
      if (vpos[i] >= 0)
      {
        out[dest[i].rank].push_back({dest[i].row, rank, i});
      }
    }
    leaf_home.assign(leaf_nl, {-1, -1});
    for (const auto &h : Exchange(comm, std::move(out)))
    {
      leaf_home[h[0]] = {h[1], h[2]};
    }
  }

  // The back substitution's sends, from each front to the boundaries of its children and
  // leaves: each row of those boundaries asks for its row in the parent's front, from the
  // child's first process column or the leaf's first process.
  for (auto &fr : fronts)
  {
    fr.down.clear();
  }
  std::vector<std::vector<std::array<int, 4>>> ask(nranks);
  for (std::size_t l = 0; l + 1 < fronts.size(); l++)
  {
    const Front &fr = fronts[l];
    if (!fr.grid->InGrid() || fr.grid->MyCol() != 0)
    {
      continue;
    }
    const auto &P = layout[layout[fr.id + 1].parent + 1];
    for (int il = 0; il < fr.grid->LocalRows(); il++)
    {
      const int gr = fr.grid->GlobalRow(il);
      if (gr >= fr.nv)
      {
        const int pr = fr.up[gr - fr.nv];
        ask[P.Owner(pr, 0, mb)].push_back(
            {static_cast<int>(l) + 1, first_col_row(P, pr), static_cast<int>(l), il});
      }
    }
  }
  if (leaf && Mpi::Rank(leaf_comm) == 0)
  {
    const auto &P = layout[leaf_parent[work_leaf] + 1];
    const int lp = Level(leaf_depths[work_leaf] - 1);
    for (std::size_t b = 0; b < work_up.size(); b++)
    {
      const int pr = work_up[b];
      ask[P.Owner(pr, 0, mb)].push_back(
          {lp, first_col_row(P, pr), kLeafSlot, static_cast<int>(b)});
    }
  }
  std::vector<int> cnt;
  const auto asked = Exchange(comm, std::move(ask), &cnt);
  std::size_t k = 0;
  for (int q = 0; q < nranks; q++)
  {
    for (int m = 0; m < cnt[q]; m++, k++)
    {
      const auto &a = asked[k];
      fronts[a[0]].down.push_back({a[1], q, a[2], a[3]});
    }
  }
  plans_valid = true;
}

template <typename T>
std::vector<T> HierarchicalSchurSolverT<T>::Forward(const std::vector<const VecType *> &X,
                                                    bool expand)
{
  MFEM_VERIFY(keep, "HierarchicalSchurSolver: the factors are discarded, no solves!");
  MFEM_VERIFY(!reduced, "HierarchicalSchurSolver: a Reduce is pending its Expand!");
  if (!plans_valid)
  {
    MakeSolvePlans();
  }
  using Entry = SolveEntry<T>;
  const int nranks = Mpi::Size(comm), K = static_cast<int>(X.size());
  const int n_loc = static_cast<int>(row_node.size());
  auto first_col_row = [this](const Layout &L, int r)
  { return (r / (mb * L.nprow)) * mb + r % mb; };

  // Each front's right-hand sides on its grid's first process column, and its leaf's.
  for (auto &fr : fronts)
  {
    const bool first_col = fr.grid->InGrid() && fr.grid->MyCol() == 0;
    fr.rhs.assign(first_col ? static_cast<std::size_t>(fr.grid->LeadingDim()) * K : 1,
                  T(0.0));
  }
  std::vector<std::vector<T>> lb(leaf ? K : 0, std::vector<T>(leaf_nl, T(0.0)));
  auto add = [&](const std::vector<Entry> &in)
  {
    for (const auto &e : in)
    {
      if (e.slot == kLeafSlot)
      {
        lb[e.k][e.row] += e.v;
      }
      else
      {
        auto &fr = fronts[e.slot];
        fr.rhs[e.row + static_cast<std::size_t>(fr.grid->LeadingDim()) * e.k] += e.v;
      }
    }
  };
  {
    std::vector<std::vector<Entry>> out(nranks);
    std::vector<T> x;
    for (int k = 0; k < K; k++)
    {
      HostGet(*X[k], x);
      for (int i = 0; i < n_loc; i++)
      {
        const T v = (vec_rows[i] >= 0) ? x[vec_rows[i]] : T(0.0);
        if (v != T(0.0))
        {
          out[dest[i].rank].push_back({dest[i].slot, dest[i].row, k, v});
        }
      }
    }
    add(Exchange(comm, std::move(out)));
  }

  // The leaves' condensations onto their boundaries, to their parents' fronts.
  {
    std::vector<std::vector<Entry>> out(nranks);
    if (leaf)
    {
      std::vector<VecType> lx(K);
      std::vector<const VecType *> P(K);
      for (int k = 0; k < K; k++)
      {
        lx[k].SetSize(leaf_nl);
        HostSet(lx[k], lb[k]);
        P[k] = &lx[k];
      }
      std::vector<T> red;
      if (expand)
      {
        leaf->Reduce(P, red);
      }
      else
      {
        leaf->Condense(P, red);
      }
      if (Mpi::Rank(leaf_comm) == 0)
      {
        const auto &L = layout[leaf_parent[work_leaf] + 1];
        const int lp = Level(leaf_depths[work_leaf] - 1),
                  nb = static_cast<int>(work_up.size());
        for (int k = 0; k < K; k++)
        {
          for (int b = 0; b < nb; b++)
          {
            const T v = red[b + static_cast<std::size_t>(nb) * k];
            if (v != T(0.0))
            {
              const int pr = work_up[b];
              out[L.Owner(pr, 0, mb)].push_back({lp, first_col_row(L, pr), k, v});
            }
          }
        }
      }
    }
    add(Exchange(comm, std::move(out)));
  }

  // The fronts from the deepest to the root, each condensation of a boundary to the parent.
  for (std::size_t l = 0; l < fronts.size(); l++)
  {
    Front &fr = fronts[l];
    FrontForward(*fr.grid, fr.front, fr.nv, fr.nb, fr.kept, fr.rhs, K);
    if (l + 1 == fronts.size())
    {
      break;
    }
    std::vector<std::vector<Entry>> out(nranks);
    if (fr.grid->InGrid() && fr.grid->MyCol() == 0)
    {
      const auto &P = layout[layout[fr.id + 1].parent + 1];
      const int lld = fr.grid->LeadingDim();
      for (int il = 0; il < fr.grid->LocalRows(); il++)
      {
        const int gr = fr.grid->GlobalRow(il);
        if (gr < fr.nv)
        {
          continue;
        }
        const int pr = fr.up[gr - fr.nv];
        for (int k = 0; k < K; k++)
        {
          const T v = fr.rhs[il + static_cast<std::size_t>(lld) * k];
          if (v != T(0.0))
          {
            out[P.Owner(pr, 0, mb)].push_back(
                {static_cast<int>(l) + 1, first_col_row(P, pr), k, v});
          }
        }
      }
    }
    add(Exchange(comm, std::move(out)));
  }

  // The root's boundary, the Schur variables: the condensation, on rank 0.
  std::vector<std::vector<Entry>> out(nranks);
  const Front &rf = fronts.back();
  if (rf.grid->InGrid() && rf.grid->MyCol() == 0)
  {
    const int lld = rf.grid->LeadingDim();
    for (int il = 0; il < rf.grid->LocalRows(); il++)
    {
      const int gr = rf.grid->GlobalRow(il);
      for (int k = 0; gr >= rf.nv && k < K; k++)
      {
        out[0].push_back(
            {0, gr - rf.nv, k, rf.rhs[il + static_cast<std::size_t>(lld) * k]});
      }
    }
  }
  std::vector<T> g;
  const auto in = Exchange(comm, std::move(out));
  if (Mpi::Root(comm))
  {
    g.assign(static_cast<std::size_t>(nk) * K, T(0.0));
    for (const auto &e : in)
    {
      g[e.row + static_cast<std::size_t>(nk) * e.k] = e.v;
    }
  }
  return g;
}

template <typename T>
void HierarchicalSchurSolverT<T>::Backward(const std::vector<T> *u,
                                           const std::vector<VecType *> &Y)
{
  using Entry = SolveEntry<T>;
  const int nranks = Mpi::Size(comm), K = static_cast<int>(Y.size());
  auto first_col_row = [this](const Layout &L, int r)
  { return (r / (mb * L.nprow)) * mb + r % mb; };

  // The Schur part of the solution, from rank 0, on the root's boundary.
  Front &rf = fronts.back();
  {
    const bool first_col = rf.grid->InGrid() && rf.grid->MyCol() == 0;
    const int lld = rf.grid->LeadingDim();
    for (int il = 0; first_col && il < rf.grid->LocalRows(); il++)
    {
      for (int k = 0; rf.grid->GlobalRow(il) >= rf.nv && k < K; k++)
      {
        rf.rhs[il + static_cast<std::size_t>(lld) * k] = T(0.0);
      }
    }
    std::vector<std::vector<Entry>> out(nranks);
    if (u && Mpi::Root(comm))
    {
      const auto &L = layout[rf.id + 1];
      for (int k = 0; k < K; k++)
      {
        for (int q = 0; q < nk; q++)
        {
          const T v = (*u)[q + static_cast<std::size_t>(nk) * k];
          if (v != T(0.0))
          {
            const int r = rf.nv + q;
            out[L.Owner(r, 0, mb)].push_back({0, first_col_row(L, r), k, v});
          }
        }
      }
    }
    for (const auto &e : Exchange(comm, std::move(out)))
    {
      rf.rhs[e.row + static_cast<std::size_t>(lld) * e.k] = e.v;
    }
  }

  // The fronts from the root to the deepest, each solution on the boundaries of its
  // children and leaves.
  const int nb = static_cast<int>(work_up.size());
  std::vector<T> lu(
      (leaf && Mpi::Rank(leaf_comm) == 0) ? static_cast<std::size_t>(nb) * K : 0, T(0.0));
  for (int l = static_cast<int>(fronts.size()) - 1; l >= 0; l--)
  {
    Front &fr = fronts[l];
    FrontBackward(*fr.grid, fr.front, fr.nv, fr.nb, fr.kept, fr.rhs, K);
    std::vector<std::vector<Entry>> out(nranks);
    const int lld = fr.grid->LeadingDim();
    for (const auto &d : fr.down)
    {
      for (int k = 0; k < K; k++)
      {
        out[d[1]].push_back(
            {d[2], d[3], k, fr.rhs[d[0] + static_cast<std::size_t>(lld) * k]});
      }
    }
    for (const auto &e : Exchange(comm, std::move(out)))
    {
      if (e.slot == kLeafSlot)
      {
        lu[e.row + static_cast<std::size_t>(nb) * e.k] = e.v;
      }
      else
      {
        auto &ch = fronts[e.slot];
        ch.rhs[e.row + static_cast<std::size_t>(ch.grid->LeadingDim()) * e.k] = e.v;
      }
    }
  }

  // The leaves' interiors expanded from their boundaries, and the separators' rows, to the
  // processes of the rows.
  std::vector<std::vector<Entry>> out(nranks);
  if (leaf)
  {
    std::vector<VecType> ly(K);
    std::vector<VecType *> P(K);
    for (int k = 0; k < K; k++)
    {
      ly[k].SetSize(leaf_nl);
      P[k] = &ly[k];
    }
    leaf->Expand(lu, P);
    std::vector<T> y;
    for (int k = 0; k < K; k++)
    {
      HostGet(ly[k], y);
      for (int j = 0; j < leaf_nl; j++)
      {
        if (leaf_home[j][0] >= 0)
        {
          out[leaf_home[j][0]].push_back({0, leaf_home[j][1], k, y[j]});
        }
      }
    }
  }
  for (const auto &fr : fronts)
  {
    if (!fr.grid->InGrid() || fr.grid->MyCol() != 0)
    {
      continue;
    }
    const int lld = fr.grid->LeadingDim();
    for (int il = 0; il < fr.grid->LocalRows(); il++)
    {
      const int gr = fr.grid->GlobalRow(il);
      if (gr >= fr.nv)
      {
        break;
      }
      const HYPRE_BigInt g = fr.V[gr];
      const int q = Owner(g);
      for (int k = 0; k < K; k++)
      {
        out[q].push_back({0, static_cast<int>(g - row_start[q]), k,
                          fr.rhs[il + static_cast<std::size_t>(lld) * k]});
      }
    }
  }
  const auto in = Exchange(comm, std::move(out));

  // The solution: 0 off the rows of A, and u_S on the Schur variables.
  std::vector<T> us;
  if (u)
  {
    us.resize(static_cast<std::size_t>(nk) * K);
    if (Mpi::Root(comm))
    {
      std::copy_n(u->begin(), us.size(), us.begin());
    }
    Mpi::Broadcast(static_cast<int>(us.size()), us.data(), 0, comm);
  }
  const int n_loc = static_cast<int>(row_node.size());
  std::vector<std::vector<T>> y(K);
  for (int k = 0; k < K; k++)
  {
    y[k].assign(Y[k]->Size(), T(0.0));
  }
  for (const auto &e : in)
  {
    if (vec_rows[e.row] >= 0)
    {
      y[e.k][vec_rows[e.row]] = e.v;
    }
  }
  for (int i = 0; u && i < n_loc; i++)
  {
    if (row_node[i] == kSchurNode && vec_rows[i] >= 0)
    {
      const auto it = std::lower_bound(schur_sorted.begin(), schur_sorted.end(),
                                       std::make_pair(row0 + i, -1));
      for (int k = 0; k < K; k++)
      {
        y[k][vec_rows[i]] = us[it->second + static_cast<std::size_t>(nk) * k];
      }
    }
  }
  for (int k = 0; k < K; k++)
  {
    HostSet(*Y[k], y[k]);
  }
}

template <typename T>
void HierarchicalSchurSolverT<T>::SolveInternal(const std::vector<const VecType *> &X,
                                                const std::vector<VecType *> &Y)
{
  MFEM_VERIFY(X.size() == Y.size(),
              "HierarchicalSchurSolver: not a solution for each right-hand side!");
  Forward(X, true);
  Backward(nullptr, Y);
}

template <typename T>
void HierarchicalSchurSolverT<T>::Condense(const std::vector<const VecType *> &X,
                                           std::vector<T> &g)
{
  g = Forward(X, false);
}

template <typename T>
void HierarchicalSchurSolverT<T>::Reduce(const std::vector<const VecType *> &B,
                                         std::vector<T> &red)
{
  red = Forward(B, true);
  reduced = static_cast<int>(B.size());
}

template <typename T>
void HierarchicalSchurSolverT<T>::Expand(const std::vector<T> &u,
                                         const std::vector<VecType *> &X)
{
  MFEM_VERIFY(reduced && static_cast<int>(X.size()) == reduced,
              "HierarchicalSchurSolver: Expand must follow Reduce of the same batch!");
  reduced = 0;
  Backward(&u, X);
}

template class HierarchicalSchurSolverT<double>;
template class HierarchicalSchurSolverT<std::complex<double>>;

template <typename T>
std::vector<T> EliminateLeading(const BlockCyclicGrid &grid, std::vector<T> &&F, int nv,
                                const BlockCyclicGrid &target)
{
  MFEM_VERIFY(F.size() == grid.LocalSize() && target.Size() == grid.Size() - nv,
              "EliminateLeading: wrong sizes of the matrix or of its grids!");
  EliminateFront(grid, F, nv, grid.Size() - nv);
  return ReleaseTrailing(grid.GetComm(), grid, F, nv, target);
}

template std::vector<double> EliminateLeading(const BlockCyclicGrid &,
                                              std::vector<double> &&, int,
                                              const BlockCyclicGrid &);

template <typename T>
std::vector<T> EliminateLeadingBlr(const BlockCyclicGrid &grid, std::vector<T> &&F, int nv,
                                   int nborder, double tol, const BlockCyclicGrid &target,
                                   BlrStats *stats)
{
  MFEM_VERIFY(F.size() == grid.LocalSize() && target.Size() == grid.Size() - nv,
              "EliminateLeadingBlr: wrong sizes of the matrix or of its grids!");
  EliminateFrontBlr(grid, F, nv, grid.Size() - nv, nborder, tol, nullptr, stats);
  return ReleaseTrailing(grid.GetComm(), grid, F, nv, target);
}

template std::vector<double> EliminateLeadingBlr(const BlockCyclicGrid &,
                                                 std::vector<double> &&, int, int, double,
                                                 const BlockCyclicGrid &, BlrStats *);
template std::vector<std::complex<double>>
EliminateLeadingBlr(const BlockCyclicGrid &, std::vector<std::complex<double>> &&, int, int,
                    double, const BlockCyclicGrid &, BlrStats *);
template std::vector<std::complex<double>>
EliminateLeading(const BlockCyclicGrid &, std::vector<std::complex<double>> &&, int,
                 const BlockCyclicGrid &);

std::vector<std::complex<double>>
EliminateLeadingComplex(const BlockCyclicGrid &grid, std::vector<double> &&real,
                        const std::vector<GridEntry<std::complex<double>>> &entries, int nv,
                        const BlockCyclicGrid &target,
                        std::vector<std::complex<double>> *front,
                        LdltFactors<std::complex<double>> *kept)
{
  MFEM_VERIFY(real.size() == grid.LocalSize() && target.Size() == grid.Size() - nv,
              "EliminateLeadingComplex: wrong sizes of the matrix or of its grids!");
  MFEM_VERIFY(!kept == !front,
              "EliminateLeadingComplex: the factors kept need both front and kept!");
  MPI_Comm comm = grid.GetComm();
  std::vector<std::complex<double>> F(real.begin(), real.end());
  std::vector<double>().swap(real);
  std::vector<std::vector<GridEntry<std::complex<double>>>> out(Mpi::Size(comm));
  for (const auto &e : entries)
  {
    out[grid.Owner(e.a, e.b)].push_back(e);
  }
  for (const auto &e : Exchange(comm, std::move(out)))
  {
    F[grid.LocalIndex(e.a, e.b)] += e.v;
  }
  if (!kept)
  {
    return EliminateLeading(grid, std::move(F), nv, target);
  }
  EliminateFront(grid, F, nv, grid.Size() - nv, nullptr, kept);
  auto trailing = ReleaseTrailing(comm, grid, F, nv, target);
  F.resize(grid.InGrid()
               ? static_cast<std::size_t>(grid.LeadingDim()) *
                     BlockCyclicGrid::LocalCount(nv, grid.BlockSize(), grid.MyCol(),
                                                 grid.NumProcessCols())
               : 0);
  F.shrink_to_fit();
  *front = std::move(F);
  return trailing;
}

}  // namespace palace

#endif
