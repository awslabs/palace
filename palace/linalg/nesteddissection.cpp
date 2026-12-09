// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "nesteddissection.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <type_traits>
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

// The separators that METIS computes at each bisection of a leaf's graph, of which it keeps
// the best: its graph of groups of rows is about the square of the unknowns per mesh entity
// smaller than that of the rows, so that a few cost little. With one, METIS's default, the
// leaves of the D1 chip at third order took 0-6% more flops than with METIS's ordering of
// their rows.
constexpr idx_t kLeafSeparators = 3;

}  // namespace

NestedDissectionOrder
NestedDissection(MPI_Comm comm, int n_loc, const std::vector<int> &irn,
                 const std::vector<int> &jcn, const std::vector<int> &rows,
                 const mfem::HypreParMatrix &P, const std::vector<HYPRE_BigInt> &last,
                 long long leaf_rows, const std::vector<long long> &groups)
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
  // leaf and the separators above it). Its vertices are the groups of rows given (those of
  // a mesh entity's unknowns, of identical couplings: see TrueDofEntities), weighted by
  // their sizes, or the rows: each process gives it its leaf rows (ascending, and the
  // processes in rank order, so that all of them are sorted) with their groups, and the
  // distinct pairs of groups of their entries off the diagonal (a column's group from its
  // process), and takes back the rows' positions in the leaf, those of a group consecutive.
  const int leaf = tree.leaf[rank];
  // (Over the processes: one of no rows, which has no groups, takes part in the exchange.)
  int any_groups = !groups.empty();
  MPI_Allreduce(MPI_IN_PLACE, &any_groups, 1, MPI_INT, MPI_MAX, comm);
  const bool grouped = (any_groups != 0);
  MFEM_VERIFY(!grouped || static_cast<int>(groups.size()) == n_loc,
              "NestedDissection: a group for each local row, or none!");
  auto group_of = [&](int i) { return grouped ? groups[i] : r0 + i; };
  std::vector<int> leaf_index(n_loc, -1), my_rows;
  std::vector<long long> my_groups;
  for (int i = 0; i < n_loc; i++)
  {
    if (order.node[i] == leaf)
    {
      leaf_index[i] = static_cast<int>(my_rows.size());
      my_rows.push_back(static_cast<int>(r0 + i));
      my_groups.push_back(group_of(i));
    }
  }
  auto leaf_entry = [&](std::size_t q)
  {
    const long long i = irn[q] - 1;
    return irn[q] != jcn[q] && i >= r0 && i < r0 + n_loc && leaf_index[i - r0] >= 0;
  };
  // The groups of the entries' columns off this process, from their processes.
  std::vector<long long> far, far_group;
  if (grouped)
  {
    for (std::size_t q = 0; q < irn.size(); q++)
    {
      const long long j = jcn[q] - 1;
      if (leaf_entry(q) && (j < r0 || j >= r0 + n_loc))
      {
        far.push_back(j);
      }
    }
    std::ranges::sort(far);
    far.erase(std::unique(far.begin(), far.end()), far.end());
    std::vector<int> ask_cnt(nranks, 0), ask_dsp(nranks, 0), tell_cnt(nranks),
        tell_dsp(nranks, 0);
    for (long long j : far)
    {
      ask_cnt[owner(j)]++;
    }
    MPI_Alltoall(ask_cnt.data(), 1, MPI_INT, tell_cnt.data(), 1, MPI_INT, comm);
    std::partial_sum(ask_cnt.begin(), ask_cnt.end() - 1, ask_dsp.begin() + 1);
    std::partial_sum(tell_cnt.begin(), tell_cnt.end() - 1, tell_dsp.begin() + 1);
    std::vector<long long> asked(static_cast<std::size_t>(tell_dsp.back()) +
                                 tell_cnt.back());
    MPI_Alltoallv(far.data(), ask_cnt.data(), ask_dsp.data(), MPI_LONG_LONG, asked.data(),
                  tell_cnt.data(), tell_dsp.data(), MPI_LONG_LONG, comm);
    for (auto &j : asked)
    {
      j = group_of(static_cast<int>(j - r0));
    }
    far_group.resize(far.size());
    MPI_Alltoallv(asked.data(), tell_cnt.data(), tell_dsp.data(), MPI_LONG_LONG,
                  far_group.data(), ask_cnt.data(), ask_dsp.data(), MPI_LONG_LONG, comm);
  }
  auto col_group = [&](long long j)
  {
    if (j >= r0 && j < r0 + n_loc)
    {
      return group_of(static_cast<int>(j - r0));
    }
    if (!grouped)
    {
      return j;
    }
    return far_group[std::ranges::lower_bound(far, j) - far.begin()];
  };
  std::vector<long long> pairs;
  {
    std::vector<std::pair<long long, long long>> p;
    for (std::size_t q = 0; q < irn.size(); q++)
    {
      if (leaf_entry(q))
      {
        const long long a = group_of(static_cast<int>(irn[q] - 1 - r0)),
                        b = col_group(jcn[q] - 1);
        if (a != b)
        {
          p.emplace_back(std::min(a, b), std::max(a, b));
        }
      }
    }
    std::ranges::sort(p);
    p.erase(std::unique(p.begin(), p.end()), p.end());
    pairs.reserve(2 * p.size());
    for (const auto &[a, b] : p)
    {
      pairs.push_back(a);
      pairs.push_back(b);
    }
  }
  std::vector<long long>().swap(far);
  std::vector<long long>().swap(far_group);
  MPI_Comm group;
  MPI_Comm_split(comm, leaf, rank, &group);
  const int gsize = Mpi::Size(group);
  const bool groot = Mpi::Root(group);
  // The processes' vectors on the group's first process, in rank order, with their counts
  // and offsets there: each received at its offset, since those of a leaf's entries can
  // pass 2^31 (from about 25 M rows at third order), out of MPI_Gatherv's int
  // displacements.
  auto gather = [&]<typename T>(const std::vector<T> &x, std::vector<long long> &xcnt,
                                std::vector<long long> &xdsp)
  {
    const auto type = std::is_same_v<T, int> ? MPI_INT : MPI_LONG_LONG;
    const long long m = static_cast<long long>(x.size());
    MFEM_VERIFY(m <= std::numeric_limits<int>::max(),
                "NestedDissection: fewer than 2^31 entries of a leaf on a process!");
    xcnt.assign(gsize, 0);
    xdsp.assign(gsize, 0);
    MPI_Gather(&m, 1, MPI_LONG_LONG, xcnt.data(), 1, MPI_LONG_LONG, 0, group);
    std::vector<T> y;
    if (groot)
    {
      std::partial_sum(xcnt.begin(), xcnt.end() - 1, xdsp.begin() + 1);
      y.resize(static_cast<std::size_t>(std::max(xdsp.back() + xcnt.back(), 1LL)));
      std::copy(x.begin(), x.end(), y.begin());
      std::vector<MPI_Request> req(gsize - 1);
      for (int p = 1; p < gsize; p++)
      {
        MPI_Irecv(y.data() + xdsp[p], static_cast<int>(xcnt[p]), type, p, 0, group,
                  &req[p - 1]);
      }
      MPI_Waitall(gsize - 1, req.data(), MPI_STATUSES_IGNORE);
    }
    else
    {
      MPI_Send(x.data(), static_cast<int>(m), type, 0, 0, group);
    }
    return y;
  };
  std::vector<long long> row_cnt, row_dsp, pair_cnt, pair_dsp;
  gather(my_rows, row_cnt, row_dsp);  // (the counts and offsets of the rows)
  const auto groups_all = gather(my_groups, row_cnt, row_dsp);
  auto pairs_all = gather(pairs, pair_cnt, pair_dsp);
  pairs = {};
  std::vector<int> leaf_pos(std::max<std::size_t>(my_rows.size(), 1), 0), pos_all;
  if (groot)
  {
    const long long nl_all = row_dsp.back() + row_cnt.back();
    // The leaf's groups, sorted, with their sizes, and the group of each row.
    std::vector<long long> keys(groups_all.begin(), groups_all.begin() + nl_all);
    std::ranges::sort(keys);
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    const idx_t ng = static_cast<idx_t>(keys.size());
    auto index = [&keys](long long k) -> idx_t
    {
      const auto it = std::ranges::lower_bound(keys, k);
      return (it != keys.end() && *it == k) ? static_cast<idx_t>(it - keys.begin()) : -1;
    };
    std::vector<idx_t> size(std::max<idx_t>(ng, 1), 0), row_group(nl_all);
    for (long long r = 0; r < nl_all; r++)
    {
      row_group[r] = index(groups_all[r]);
      size[row_group[r]]++;
    }
    // The pairs of the leaf's groups, distinct (each process's are; the groups of an entry
    // may come from both its processes), as both entries of the graph.
    std::vector<std::pair<idx_t, idx_t>> edges;
    for (std::size_t q = 0; q + 1 < pairs_all.size(); q += 2)
    {
      const idx_t a = index(pairs_all[q]), b = index(pairs_all[q + 1]);
      if (a >= 0 && b >= 0)
      {
        edges.emplace_back(std::min(a, b), std::max(a, b));
      }
    }
    pairs_all = {};
    std::ranges::sort(edges);
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    MFEM_VERIFY(
        2 * static_cast<long long>(edges.size()) <= std::numeric_limits<idx_t>::max(),
        "NestedDissection: the graph of a leaf has more entries than METIS's indices hold "
        "(build with 64-bit integers, or set a smaller \"LeafSize\")!");
    std::vector<idx_t> perm(std::max<idx_t>(ng, 1)), iperm(std::max<idx_t>(ng, 1), 0);
    std::iota(perm.begin(), perm.end(), 0);
    if (ng > 1)
    {
      std::vector<idx_t> xadj(ng + 1, 0);
      for (const auto &[a, b] : edges)
      {
        xadj[a + 1]++;
        xadj[b + 1]++;
      }
      std::partial_sum(xadj.begin(), xadj.end(), xadj.begin());
      std::vector<idx_t> adjncy(std::max<idx_t>(xadj[ng], 1)),
          fill(xadj.begin(), xadj.end() - 1);
      for (const auto &[a, b] : edges)
      {
        adjncy[fill[a]++] = b;
        adjncy[fill[b]++] = a;
      }
      std::vector<std::pair<idx_t, idx_t>>().swap(edges);  // (not held with METIS's copies)
      idx_t n = ng, options[METIS_NOPTIONS];
      METIS_SetDefaultOptions(options);
      options[METIS_OPTION_NSEPS] = kLeafSeparators;
      MFEM_VERIFY(METIS_NodeND(&n, xadj.data(), adjncy.data(), size.data(), options,
                               perm.data(), iperm.data()) == METIS_OK,
                  "NestedDissection: METIS's nested dissection of a leaf failed!");
    }
    // The positions: the groups in METIS's order, a group's rows consecutive in their
    // order.
    std::vector<long long> first(std::max<idx_t>(ng, 1), 0);
    for (idx_t p = 0, at = 0; p < ng; p++)
    {
      first[perm[p]] = at;
      at += size[perm[p]];
    }
    pos_all.resize(nl_all);
    for (long long r = 0; r < nl_all; r++)
    {
      pos_all[r] = static_cast<int>(first[row_group[r]]++);
    }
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

std::vector<long long> TrueDofEntities(const mfem::ParFiniteElementSpace &fes)
{
  const int nt = fes.GetTrueVSize();
  const long long rank = Mpi::Rank(fes.GetComm());
  std::vector<long long> key(nt, -1);
  mfem::Array<int> dofs;
  auto mark = [&](long long type, int e)
  {
    for (int d : dofs)
    {
      const int t = fes.GetLocalTDofNumber((d >= 0) ? d : -1 - d);
      if (t >= 0)
      {
        key[t] = ((4 * rank + type) << 36) + e;
      }
    }
  };
  const auto &mesh = *fes.GetParMesh();
  for (int e = 0; e < mesh.GetNEdges(); e++)
  {
    fes.GetEdgeInteriorDofs(e, dofs);
    mark(0, e);
  }
  for (int f = 0; mesh.Dimension() == 3 && f < mesh.GetNFaces(); f++)
  {
    fes.GetFaceInteriorDofs(f, dofs);
    mark(1, f);
  }
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    fes.GetElementInteriorDofs(e, dofs);
    mark(2, e);
  }
  for (int t = 0; t < nt; t++)
  {
    key[t] = (key[t] >= 0) ? key[t] : ((4 * rank + 3) << 36) + t;
  }
  return key;
}

}  // namespace palace
