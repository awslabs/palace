// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "nesteddissection.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <utility>
#include <metis.h>
#include "utils/communication.hpp"

namespace palace
{

namespace
{

// The binary tree of the processes, in preorder (the root first, a left subtree before the
// right one), and the leaf of each process.
struct RankTree
{
  std::vector<int> parent, depth, leaf;
};

// Bisect the processes ranks (vertices of the graph of all of them, xadj/adjncy with edge
// weights adjwgt, and vertex weights vwgt, their rows) recursively into leaves of one
// process or of at most leaf_rows rows, appending the nodes of the subtree under parent.
void Bisect(const std::vector<int> &ranks, int parent, long long leaf_rows,
            const std::vector<idx_t> &xadj, const std::vector<idx_t> &adjncy,
            const std::vector<idx_t> &adjwgt, const std::vector<idx_t> &vwgt,
            RankTree &tree)
{
  const int node = static_cast<int>(tree.parent.size());
  tree.parent.push_back(parent);
  tree.depth.push_back((parent < 0) ? 0 : tree.depth[parent] + 1);
  long long rows = 0;
  for (int r : ranks)
  {
    rows += vwgt[r];
  }
  if (ranks.size() == 1 || rows <= leaf_rows)
  {
    for (int r : ranks)
    {
      tree.leaf[r] = node;
    }
    return;
  }
  // The graph induced on the processes of the node, bisected by METIS (which may leave a
  // half empty for a graph of few or no edges: the processes are then halved in order).
  idx_t n = static_cast<idx_t>(ranks.size());  // (METIS takes non-const sizes)
  std::vector<idx_t> local(tree.leaf.size(), -1), part(n, 0);
  for (idx_t i = 0; i < n; i++)
  {
    local[ranks[i]] = i;
  }
  std::vector<idx_t> sx(1, 0), sa, sw, sv(n);
  for (idx_t i = 0; i < n; i++)
  {
    const int r = ranks[i];
    sv[i] = vwgt[r];
    for (idx_t e = xadj[r]; e < xadj[r + 1]; e++)
    {
      if (local[adjncy[e]] >= 0)
      {
        sa.push_back(local[adjncy[e]]);
        sw.push_back(adjwgt[e]);
      }
    }
    sx.push_back(static_cast<idx_t>(sa.size()));
  }
  bool split = false;
  if (n > 2 && !sa.empty())
  {
    idx_t ncon = 1, nparts = 2, objval = 0, options[METIS_NOPTIONS];
    METIS_SetDefaultOptions(options);
    split = METIS_PartGraphRecursive(&n, &ncon, sx.data(), sa.data(), sv.data(), nullptr,
                                     sw.data(), &nparts, nullptr, nullptr, options, &objval,
                                     part.data()) == METIS_OK;
  }
  std::vector<int> half[2];
  for (idx_t i = 0; split && i < n; i++)
  {
    half[part[i]].push_back(ranks[i]);
  }
  if (!split || half[0].empty() || half[1].empty())
  {
    half[0].assign(ranks.begin(), ranks.begin() + n / 2);
    half[1].assign(ranks.begin() + n / 2, ranks.end());
  }
  Bisect(half[0], node, leaf_rows, xadj, adjncy, adjwgt, vwgt, tree);
  Bisect(half[1], node, leaf_rows, xadj, adjncy, adjwgt, vwgt, tree);
}

// The lowest common ancestor of two nodes of a tree.
int Ancestor(const RankTree &tree, int a, int b)
{
  while (a != b)
  {
    if (tree.depth[a] >= tree.depth[b])
    {
      a = tree.parent[a];
    }
    else
    {
      b = tree.parent[b];
    }
  }
  return a;
}

}  // namespace

NestedDissectionOrder
NestedDissection(MPI_Comm comm, int n_loc, const std::vector<int> &irn,
                 const std::vector<int> &jcn, const std::vector<int> &rows,
                 const mfem::HypreParMatrix &P, const std::vector<HYPRE_BigInt> &last,
                 long long leaf_rows)
{
  const int rank = Mpi::Rank(comm), nranks = Mpi::Size(comm);
  MFEM_VERIFY(static_cast<int>(rows.size()) == n_loc,
              "NestedDissection: a true DOF (or none) for each local row!");
  // The global rows of the processes, in rank order.
  std::vector<long long> start(nranks + 1, 0);
  {
    const long long n = n_loc;
    std::vector<long long> cnt(nranks);
    MPI_Allgather(&n, 1, MPI_LONG_LONG, cnt.data(), 1, MPI_LONG_LONG, comm);
    std::partial_sum(cnt.begin(), cnt.end(), start.begin() + 1);
  }
  const long long n_glob = start[nranks], r0 = start[rank];
  MFEM_VERIFY(n_glob <= std::numeric_limits<int>::max(),
              "NestedDissection: an ordering of fewer than 2^31 unknowns (32-bit)!");
  auto owner = [&start](long long g)
  {
    return static_cast<int>(std::upper_bound(start.begin(), start.end(), g) -
                            start.begin()) -
           1;
  };
  std::vector<long long> last_sorted(last.begin(), last.end());
  std::sort(last_sorted.begin(), last_sorted.end());
  auto is_last = [&last_sorted](long long g)
  { return std::binary_search(last_sorted.begin(), last_sorted.end(), g); };
  // The rows of no true DOF of all the processes (few), which with the last rows the graphs
  // leave out: the entries of their rows come from any process (from those of the DOFs they
  // couple to), and those of the other rows from the rows' processes.
  std::vector<long long> aside;
  {
    std::vector<long long> mine;
    for (int i = 0; i < n_loc; i++)
    {
      if (rows[i] < 0 && !is_last(r0 + i))
      {
        mine.push_back(r0 + i);
      }
    }
    int m = static_cast<int>(mine.size());
    std::vector<int> mcnt(nranks), mdsp(nranks, 0);
    MPI_Allgather(&m, 1, MPI_INT, mcnt.data(), 1, MPI_INT, comm);
    std::partial_sum(mcnt.begin(), mcnt.end() - 1, mdsp.begin() + 1);
    aside.resize(static_cast<std::size_t>(mdsp.back()) + mcnt.back());
    MPI_Allgatherv(mine.data(), m, MPI_LONG_LONG, aside.data(), mcnt.data(), mdsp.data(),
                   MPI_LONG_LONG, comm);
    aside.insert(aside.end(), last_sorted.begin(), last_sorted.end());
    std::sort(aside.begin(), aside.end());
  }
  auto is_aside = [&aside](long long g)
  { return std::binary_search(aside.begin(), aside.end(), g); };
  {
    double foreign = 0.0;
    for (std::size_t q = 0; q < irn.size(); q++)
    {
      const long long i = irn[q] - 1, j = jcn[q] - 1;
      foreign += !is_aside(i) && !is_aside(j) && (i < r0 || i >= r0 + n_loc);
    }
    Mpi::GlobalSum(1, &foreign, comm);
    MFEM_VERIFY(foreign == 0.0, "NestedDissection: the entries of a row of a true DOF are "
                                "to come from the process of the row!");
  }

  // The graph of the processes: the couplings of the local rows with those of the other
  // processes, the last rows aside, and the rows of each process (its vertex weight).
  std::map<int, long long> coupling;
  long long nrows = 0;
  for (int i = 0; i < n_loc; i++)
  {
    nrows += !is_last(r0 + i);
  }
  for (std::size_t q = 0; q < irn.size(); q++)
  {
    const long long i = irn[q] - 1, j = jcn[q] - 1;
    if (!is_aside(i) && !is_aside(j))
    {
      const int s = owner(j);
      if (s != rank)
      {
        coupling[s]++;
      }
    }
  }
  std::vector<long long> mine;
  mine.push_back(nrows);
  for (const auto &[s, w] : coupling)
  {
    mine.push_back(s);
    mine.push_back(w);
  }
  const int nmine = static_cast<int>(mine.size());
  std::vector<int> cnt(nranks), dsp(nranks, 0);
  MPI_Gather(&nmine, 1, MPI_INT, cnt.data(), 1, MPI_INT, 0, comm);
  std::vector<long long> all;
  if (rank == 0)
  {
    std::partial_sum(cnt.begin(), cnt.end() - 1, dsp.begin() + 1);
    all.resize(static_cast<std::size_t>(dsp.back()) + cnt.back());
  }
  MPI_Gatherv(mine.data(), nmine, MPI_LONG_LONG, all.data(), cnt.data(), dsp.data(),
              MPI_LONG_LONG, 0, comm);

  // The tree, by recursive bisection of the graph of the processes on rank 0 (with the
  // couplings of both directions), broadcast.
  RankTree tree;
  tree.leaf.assign(nranks, -1);
  if (rank == 0)
  {
    std::vector<std::map<int, long long>> adj(nranks);
    std::vector<idx_t> vwgt(nranks);
    for (int r = 0; r < nranks; r++)
    {
      const long long *x = all.data() + dsp[r];
      vwgt[r] = static_cast<idx_t>(x[0] + 1);
      for (int e = 1; e + 1 < cnt[r]; e += 2)
      {
        adj[r][static_cast<int>(x[e])] += x[e + 1];
        adj[static_cast<int>(x[e])][r] += x[e + 1];
      }
    }
    std::vector<idx_t> xadj(1, 0), adjncy, adjwgt;
    for (int r = 0; r < nranks; r++)
    {
      for (const auto &[s, w] : adj[r])
      {
        adjncy.push_back(s);
        adjwgt.push_back(static_cast<idx_t>(
            std::min<long long>(w, std::numeric_limits<idx_t>::max() / nranks)));
      }
      xadj.push_back(static_cast<idx_t>(adjncy.size()));
    }
    std::vector<int> ranks(nranks);
    std::iota(ranks.begin(), ranks.end(), 0);
    Bisect(ranks, -1, leaf_rows, xadj, adjncy, adjwgt, vwgt, tree);
  }
  int nn = static_cast<int>(tree.parent.size());
  MPI_Bcast(&nn, 1, MPI_INT, 0, comm);
  tree.parent.resize(nn);
  tree.depth.resize(nn);
  MPI_Bcast(tree.parent.data(), nn, MPI_INT, 0, comm);
  MPI_Bcast(tree.depth.data(), nn, MPI_INT, 0, comm);
  MPI_Bcast(tree.leaf.data(), nranks, MPI_INT, 0, comm);

  // The processes a true DOF belongs to are those with a local DOF of it, the nonzeros of
  // its row of the transposed prolongation: its node is their leaves' lowest common
  // ancestor.
  std::vector<long long> ldof_start(nranks + 1, 0);
  {
    hypre_ParCSRMatrix *hp = P;
    const long long first = hypre_ParCSRMatrixFirstRowIndex(hp), n = P.Height();
    MPI_Allgather(&first, 1, MPI_LONG_LONG, ldof_start.data(), 1, MPI_LONG_LONG, comm);
    MPI_Allreduce(&n, &ldof_start[nranks], 1, MPI_LONG_LONG, MPI_SUM, comm);
  }
  std::unique_ptr<mfem::HypreParMatrix> Pt(P.Transpose());
  Pt->HostRead();
  hypre_ParCSRMatrix *pt = *Pt;
  const hypre_CSRMatrix *diag = hypre_ParCSRMatrixDiag(pt),
                        *offd = hypre_ParCSRMatrixOffd(pt);
  const HYPRE_Int *di = hypre_CSRMatrixI(diag), *oi = hypre_CSRMatrixI(offd),
                  *oj = hypre_CSRMatrixJ(offd);
  const HYPRE_BigInt *cmap = hypre_ParCSRMatrixColMapOffd(pt);
  auto tdof_node = [&](int t)
  {
    int node = (di[t + 1] > di[t]) ? tree.leaf[rank] : -1;
    for (HYPRE_Int k = oi[t]; k < oi[t + 1]; k++)
    {
      const long long l = cmap[oj[k]];
      const int s =
          static_cast<int>(std::upper_bound(ldof_start.begin(), ldof_start.end(), l) -
                           ldof_start.begin()) -
          1;
      node = (node < 0) ? tree.leaf[s] : Ancestor(tree, node, tree.leaf[s]);
    }
    return (node < 0) ? tree.leaf[rank] : node;
  };
  NestedDissectionOrder order;
  order.parent = tree.parent;
  order.depth = tree.depth;
  order.leaf = tree.leaf;
  order.node.assign(n_loc, -1);
  for (int i = 0; i < n_loc; i++)
  {
    if (rows[i] >= 0 && !is_last(r0 + i))
    {
      order.node[i] = tdof_node(rows[i]);
    }
  }
  Pt.reset();

  // The rows of a leaf, of the processes of its group, ordered jointly by METIS's nested
  // dissection of their graph on the group's first process (their couplings are with the
  // leaf and the separators above it): each process gives it its leaf rows (ascending, and
  // the processes in rank order, so that all of them are sorted) and their entries off the
  // diagonal, and takes back the rows' positions in the leaf.
  const int leaf = tree.leaf[rank];
  std::vector<int> leaf_index(n_loc, -1), my_rows, pairs;
  for (int i = 0; i < n_loc; i++)
  {
    if (order.node[i] == leaf)
    {
      leaf_index[i] = static_cast<int>(my_rows.size());
      my_rows.push_back(static_cast<int>(r0 + i));
    }
  }
  for (std::size_t q = 0; q < irn.size(); q++)
  {
    const long long i = irn[q] - 1, j = jcn[q] - 1;
    if (i != j && i >= r0 && i < r0 + n_loc && leaf_index[i - r0] >= 0)
    {
      pairs.push_back(static_cast<int>(i));
      pairs.push_back(static_cast<int>(j));
    }
  }
  MPI_Comm group;
  MPI_Comm_split(comm, leaf, rank, &group);
  const int gsize = Mpi::Size(group);
  const bool groot = Mpi::Root(group);
  // The processes' vectors on the group's first process, in rank order, with their counts
  // and offsets there: each received at its offset, since those of a leaf's entries can
  // pass 2^31 (from about 25 M rows at third order), out of MPI_Gatherv's int
  // displacements.
  auto gather = [&](const std::vector<int> &x, std::vector<long long> &xcnt,
                    std::vector<long long> &xdsp)
  {
    const long long m = static_cast<long long>(x.size());
    MFEM_VERIFY(m <= std::numeric_limits<int>::max(),
                "NestedDissection: fewer than 2^31 entries of a leaf on a process!");
    xcnt.assign(gsize, 0);
    xdsp.assign(gsize, 0);
    MPI_Gather(&m, 1, MPI_LONG_LONG, xcnt.data(), 1, MPI_LONG_LONG, 0, group);
    std::vector<int> y;
    if (groot)
    {
      std::partial_sum(xcnt.begin(), xcnt.end() - 1, xdsp.begin() + 1);
      y.resize(static_cast<std::size_t>(std::max(xdsp.back() + xcnt.back(), 1LL)));
      std::copy(x.begin(), x.end(), y.begin());
      std::vector<MPI_Request> req(gsize - 1);
      for (int p = 1; p < gsize; p++)
      {
        MPI_Irecv(y.data() + xdsp[p], static_cast<int>(xcnt[p]), MPI_INT, p, 0, group,
                  &req[p - 1]);
      }
      MPI_Waitall(gsize - 1, req.data(), MPI_STATUSES_IGNORE);
    }
    else
    {
      MPI_Send(x.data(), static_cast<int>(m), MPI_INT, 0, 0, group);
    }
    return y;
  };
  std::vector<long long> row_cnt, row_dsp, pair_cnt, pair_dsp;
  const auto rows_all = gather(my_rows, row_cnt, row_dsp);
  auto pairs_all = gather(pairs, pair_cnt, pair_dsp);
  pairs = {};
  std::vector<int> leaf_pos(std::max<std::size_t>(my_rows.size(), 1), 0), pos_all;
  if (groot)
  {
    const idx_t nl_all = static_cast<idx_t>(row_dsp.back() + row_cnt.back());
    const auto npairs = static_cast<std::size_t>(pair_dsp.back() + pair_cnt.back());
    // The leaf indices of the entries' rows and columns (-1 for a column off the leaf).
    const auto rows_end = rows_all.begin() + nl_all;
    for (std::size_t q = 0; q < npairs; q++)
    {
      const auto it = std::lower_bound(rows_all.begin(), rows_end, pairs_all[q]);
      pairs_all[q] = (it != rows_end && *it == pairs_all[q])
                         ? static_cast<int>(it - rows_all.begin())
                         : -1;
    }
    std::vector<idx_t> iperm(std::max<idx_t>(nl_all, 1), 0);
    if (nl_all > 1)
    {
      std::vector<idx_t> deg(nl_all + 1, 0);
      long long nadj = 0;
      for (std::size_t q = 0; q + 1 < npairs; q += 2)
      {
        if (pairs_all[q] >= 0 && pairs_all[q + 1] >= 0)
        {
          deg[pairs_all[q] + 1]++;
          deg[pairs_all[q + 1] + 1]++;
          nadj += 2;
        }
      }
      MFEM_VERIFY(
          nadj <= std::numeric_limits<idx_t>::max(),
          "NestedDissection: the graph of a leaf has more entries than METIS's "
          "indices hold (build with 64-bit integers, or set a smaller \"LeafSize\")!");
      std::partial_sum(deg.begin(), deg.end(), deg.begin());
      std::vector<idx_t> adjncy(std::max<idx_t>(deg[nl_all], 1)),
          fill(deg.begin(), deg.end() - 1), perm(nl_all);
      for (std::size_t q = 0; q + 1 < npairs; q += 2)
      {
        const int a = pairs_all[q], b = pairs_all[q + 1];
        if (a >= 0 && b >= 0)
        {
          adjncy[fill[a]++] = b;
          adjncy[fill[b]++] = a;
        }
      }
      pairs_all = {};  // (not held with METIS's copies of the graph)
      idx_t nl = nl_all, options[METIS_NOPTIONS];
      METIS_SetDefaultOptions(options);
      MFEM_VERIFY(METIS_NodeND(&nl, deg.data(), adjncy.data(), nullptr, options,
                               perm.data(), iperm.data()) == METIS_OK,
                  "NestedDissection: METIS's nested dissection of a leaf failed!");
    }
    pos_all.assign(iperm.begin(), iperm.end());
  }
  // (The rows of a leaf, as all of them, number fewer than 2^31.)
  const std::vector<int> row_cnt32(row_cnt.begin(), row_cnt.end()),
      row_dsp32(row_dsp.begin(), row_dsp.end());
  MPI_Scatterv(pos_all.data(), row_cnt32.data(), row_dsp32.data(), MPI_INT, leaf_pos.data(),
               static_cast<int>(my_rows.size()), MPI_INT, 0, group);
  MPI_Comm_free(&group);
  order.leaf_pos.assign(n_loc, -1);
  for (int i = 0; i < n_loc; i++)
  {
    if (leaf_index[i] >= 0)
    {
      order.leaf_pos[i] = leaf_pos[leaf_index[i]];
    }
  }

  // The positions: the nodes in postorder (the extra unknowns after them, as a last node),
  // the rows of a node in rank order (the leaf's in METIS's order), the last rows at the
  // end.
  std::vector<long long> size(nn + 1, 0), before(nn + 1, 0), node_start(nn + 1, 0);
  for (int i = 0; i < n_loc; i++)
  {
    if (!is_last(r0 + i))
    {
      size[(order.node[i] >= 0) ? order.node[i] : nn]++;
    }
  }
  MPI_Exscan(size.data(), before.data(), nn + 1, MPI_LONG_LONG, MPI_SUM, comm);
  if (rank == 0)
  {
    std::fill(before.begin(), before.end(), 0);
  }
  MPI_Allreduce(MPI_IN_PLACE, size.data(), nn + 1, MPI_LONG_LONG, MPI_SUM, comm);
  order.size.assign(size.begin(), size.end() - 1);
  {
    // The postorder of the tree: a node follows its subtrees (in preorder, the children of
    // a node follow it, its left subtree first).
    std::vector<std::vector<int>> children(nn);
    for (int k = 1; k < nn; k++)
    {
      children[tree.parent[k]].push_back(k);
    }
    long long pos = 0;
    std::vector<std::pair<int, std::size_t>> stack = {{0, 0}};
    while (!stack.empty())
    {
      auto &[k, c] = stack.back();
      if (c < children[k].size())
      {
        stack.emplace_back(children[k][c++], 0);
        continue;
      }
      node_start[k] = pos;
      pos += size[k];
      stack.pop_back();
    }
    node_start[nn] = pos;
  }
  std::vector<long long> next(before);
  std::vector<int> pos(std::max(n_loc, 1), 0);
  for (int i = 0; i < n_loc; i++)
  {
    if (is_last(r0 + i))
    {
      continue;
    }
    const int k = (order.node[i] >= 0) ? order.node[i] : nn;
    pos[i] = static_cast<int>(node_start[k] +
                              ((k == leaf) ? leaf_pos[leaf_index[i]] : next[k]++)) +
             1;
  }

  // To rank 0, in the order of the global rows, with the last rows in their order.
  std::vector<int> rcnt(nranks), rdsp(nranks, 0);
  for (int r = 0; r < nranks; r++)
  {
    rcnt[r] = static_cast<int>(start[r + 1] - start[r]);
    rdsp[r] = static_cast<int>(start[r]);
  }
  if (rank == 0)
  {
    order.perm.resize(n_glob);
  }
  MPI_Gatherv(pos.data(), n_loc, MPI_INT, order.perm.data(), rcnt.data(), rdsp.data(),
              MPI_INT, 0, comm);
  if (rank == 0)
  {
    for (std::size_t k = 0; k < last.size(); k++)
    {
      order.perm[last[k]] =
          static_cast<int>(n_glob - static_cast<long long>(last.size()) + k) + 1;
    }
  }
  return order;
}

}  // namespace palace
