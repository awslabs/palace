// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "partition.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <map>
#include <numeric>
#include <utility>
#include <vector>
#include <mpi.h>
#include <ptscotch.h>
#include <fmt/format.h>
#include "utils/communication.hpp"

namespace palace::mesh
{

namespace
{

// The neighbors of each local element through its faces: local elements, then the face
// neighbors on other processes, numbered after them.
mfem::Table GetElementGraph(mfem::ParMesh &mesh)
{
  const int ne = mesh.GetNE();
  mfem::Array<mfem::Connection> edges;
  mesh.ExchangeFaceNbrData();
  for (int f = 0; f < mesh.GetNumFacesWithGhost(); f++)
  {
    const auto info = mesh.GetFaceInformation(f);
    const int e1 = info.element[0].index, e2 = info.element[1].index;
    if (info.IsLocal() && e1 != e2)  // A periodic face can connect an element to itself
    {
      edges.Append({e1, e2});
      edges.Append({e2, e1});
    }
    else if (info.IsShared())
    {
      edges.Append({e1, ne + e2});
    }
  }
  edges.Sort();
  edges.Unique();
  return {ne, edges};
}

// Partition with PT-Scotch a graph, distributed over the processes of comm in blocks of
// consecutive vertices, into parts with the given weights. Returns false if PT-Scotch fails
// on this process. When it fails only on some, for lack of memory, the run can abort.
bool PartitionGraph(MPI_Comm comm, std::vector<SCOTCH_Num> &xadj,
                    std::vector<SCOTCH_Num> &adj, const std::vector<SCOTCH_Num> &weights,
                    double tol, std::vector<SCOTCH_Num> &part)
{
  long long nnz = adj.size();
  Mpi::GlobalSum(1, &nnz, comm);
  if (!std::in_range<SCOTCH_Num>(nnz))
  {
    return false;
  }
  adj.reserve(1);  // PT-Scotch does not take null pointers
  part.reserve(1);
  const SCOTCH_Num nv = part.size(), nadj = adj.size();
  SCOTCH_Dgraph graph, bound;
  SCOTCH_dgraphInit(&graph, comm);
  bool ok = SCOTCH_dgraphBuild(&graph, 0, nv, nv, xadj.data(), nullptr, nullptr, nullptr,
                               nadj, nadj, adj.data(), nullptr, nullptr) == 0;

  // The partition does not depend on earlier ones or on the timing of messages. A build of
  // Scotch with threads would use, and pin, all cores by default.
  SCOTCH_Context context;
  SCOTCH_contextInit(&context);
  ok = ok && SCOTCH_contextRandomClone(&context) == 0;
  SCOTCH_contextRandomSeed(&context, 1);
  SCOTCH_contextOptionSetNum(&context, SCOTCH_OPTIONNUMDETERMINISTIC, 1);
  ok = ok && SCOTCH_contextThreadSpawn(&context, 1, nullptr) == 0;
  SCOTCH_dgraphInit(&bound, comm);
  ok = ok && SCOTCH_contextBindDgraph(&context, &graph, &bound) == 0;

  // Recursive bisection as in PT-Scotch's default strategy (SCOTCH_stratDgraphMapBuild in
  // library_dgraph_map.c, with the syntax of its user's guide), which leaves about a tenth
  // more faces between nodes. The differences from it:
  // - Coarsening goes on to 1000 vertices (vert), from 10000 per process on by several
  //   groups of processes (dvert), and the best of their bisections is kept.
  // - The refinement (f) allows a quarter of the imbalance: that of the successive
  //   bisections adds up, and the last ones need some, too. It divides this by the weights.
  // - A graph is refined whole (org), which gathers it on every process, only if it is
  //   small. This happens where the band around the separator is of no use, for example in
  //   a mesh of several pieces.
  const auto bal = fmt::format("bal={:.6f}", tol);
  const SCOTCH_Num nparts = weights.size();
  const auto total_weight = std::reduce(weights.begin(), weights.end());
  const auto refine = fmt::format("f{{bal={:.6f}}}", 0.25 * tol * total_weight / nparts);
  const auto gather = "q{strat=" + refine + "}";
  const auto once = "m{vert=80,low=h{pass=10}" + refine + ",asc=b{bnd=(d|)" + refine +
                    ",org=" + refine + "}}";
  const auto twice = "(" + once + "|" + once + ")";
  const auto strategy =
      "r{" + bal + ",sep=m{vert=1000,dvert=10000,asc=b{bnd=(d{pass=40}|)" + gather + "x{" +
      bal + "},org=/(edge<4000000)?" + gather + ";x{" + bal + "}},low=q{strat=" + twice +
      "},seq=q{strat=" + twice + "}},seq=r{" + bal + ",sep=" + twice + "}}";
  SCOTCH_Strat strat;
  SCOTCH_stratInit(&strat);
  ok = ok && SCOTCH_stratDgraphMap(&strat, strategy.c_str()) == 0;

  // SCOTCH_archCmpltw also scatters the numbers of the parts, which otherwise are neighbors
  // when they are consecutive.
  SCOTCH_Arch arch;
  SCOTCH_archInit(&arch);
  ok = ok && (std::ranges::max(weights) == 1
                  ? SCOTCH_archCmplt(&arch, nparts)
                  : SCOTCH_archCmpltw(&arch, nparts, weights.data())) == 0;
  Mpi::GlobalAnd(1, &ok, comm);
  ok = ok && SCOTCH_dgraphMap(&bound, &arch, &strat, part.data()) == 0;
  SCOTCH_archExit(&arch);
  SCOTCH_stratExit(&strat);
  SCOTCH_dgraphExit(&bound);
  SCOTCH_dgraphExit(&graph);
  SCOTCH_contextExit(&context);
  return ok;
}

// A group of elements to partition.
struct Group
{
  std::vector<SCOTCH_Num> weights;  // Of each part
  std::vector<int> workers;         // The processes which find the partition
};

// Partition each group of elements by itself, without its faces to other groups. part[e] is
// the group of a local element on input, and its part in the group on output. Returns false
// on every process if a partition fails.
bool PartitionGroups(mfem::ParMesh &mesh, const mfem::Table &graph,
                     const std::vector<Group> &groups, double tol, std::vector<int> &part)
{
  MPI_Comm comm = mesh.GetComm();
  const int P = Mpi::Size(comm), G = static_cast<int>(groups.size()), ne = mesh.GetNE();
  // Number the elements group by group, each group in the order of the processes, and give
  // the workers of a group blocks of consecutive elements.
  std::vector<long long> count(G, 0), first(G + 1, 0), number(ne);
  for (int g : part)
  {
    count[g]++;
  }
  auto [next, total] = Mpi::ExscanCounts(comm, count);
  std::partial_sum(total.begin(), total.end(), first.begin() + 1);
  std::vector<std::vector<int>> elements(P);  // To send to each process
  for (int e = 0; e < ne; e++)
  {
    const int g = part[e];
    const auto &workers = groups[g].workers;
    elements[workers[next[g] * workers.size() / total[g]]].push_back(e);
    number[e] = first[g] + next[g]++;
  }

  // Append the numbers of the face neighbors on other processes, from a piecewise constant
  // field, which is exact up to 2^53.
  mfem::L2_FECollection fec(0, mesh.Dimension());
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ParGridFunction x(&fespace);
  std::copy(number.begin(), number.end(), x.HostWrite());
  x.ExchangeFaceNbrData();
  const double *y = x.FaceNbrData().HostRead();
  number.insert(number.end(), y, y + x.FaceNbrData().Size());

  // Send the graph of each group to its workers.
  std::vector<std::vector<SCOTCH_Num>> degree(P), neighbors(P), found(P);
  for (int p = 0; p < P; p++)
  {
    for (int e : elements[p])
    {
      const auto begin = neighbors[p].size();
      for (int j = 0; j < graph.RowSize(e); j++)
      {
        const auto nbr = number[graph.GetRow(e)[j]];
        if (nbr >= first[part[e]] && nbr < first[part[e] + 1])
        {
          neighbors[p].push_back(static_cast<SCOTCH_Num>(nbr - first[part[e]]));
        }
      }
      std::sort(neighbors[p].begin() + begin, neighbors[p].end());
      degree[p].push_back(static_cast<SCOTCH_Num>(neighbors[p].size() - begin));
    }
  }
  std::vector<int> rows, displs;
  auto xadj = Mpi::ExchangeRecords(comm, degree, rows);
  auto adj = Mpi::ExchangeRecords(comm, neighbors, displs);
  std::vector<SCOTCH_Num> parts(xadj.size());
  xadj.insert(xadj.begin(), 0);
  std::partial_sum(xadj.begin(), xadj.end(), xadj.begin());

  int mine = MPI_UNDEFINED;
  for (int g = 0; g < G; g++)
  {
    mine = std::ranges::count(groups[g].workers, Mpi::Rank(comm)) ? g : mine;
  }
  MPI_Comm worker_comm;
  MPI_Comm_split(comm, mine, Mpi::Rank(comm), &worker_comm);
  bool ok = true;
  if (mine != MPI_UNDEFINED)
  {
    // For small graphs allow 3 elements, for fewer faces.
    const auto &weights = groups[mine].weights;
    const auto total_weight = std::reduce(weights.begin(), weights.end());
    const double t = std::max(tol, 3.0 * total_weight / total[mine]);
    ok = total[mine] >= total_weight &&
         PartitionGraph(worker_comm, xadj, adj, weights, std::min(t, 1.0), parts);
    MPI_Comm_free(&worker_comm);
  }
  Mpi::GlobalAnd(1, &ok, comm);
  for (int p = 0; p < P; p++)
  {
    found[p].assign(parts.begin() + rows[p], parts.begin() + rows[p + 1]);
  }
  const auto back = Mpi::ExchangeRecords(comm, found, displs);
  auto it = back.begin();
  for (const auto &sent : elements)
  {
    for (int e : sent)
    {
      part[e] = static_cast<int>(*it++);
    }
  }
  return ok;
}

// Up to n of the processes, evenly spaced.
std::vector<int> Select(const std::vector<int> &ranks, std::size_t n)
{
  n = std::min(n, ranks.size());
  std::vector<int> selected(n);
  for (std::size_t i = 0; i < n; i++)
  {
    selected[i] = ranks[i * ranks.size() / n];
  }
  return selected;
}

}  // namespace

bool PartitionOnNodes(mfem::ParMesh &mesh, MPI_Comm node_comm,
                      mfem::Array<int> &partitioning)
{
  MPI_Comm comm = mesh.GetComm();
  int first = Mpi::Rank(comm);
  Mpi::Broadcast(1, &first, 0, node_comm);
  std::vector<int> firsts(Mpi::Size(comm));
  Mpi::Allgather(1, &first, firsts.data(), comm);
  std::map<int, std::vector<int>> nodes;  // The processes of each node, by the first one
  for (int r = 0; r < Mpi::Size(comm); r++)
  {
    nodes[firsts[r]].push_back(r);
  }

  // More processes are not faster for usual meshes: 8 on each node, and at most 256, find
  // the partition into the nodes, and half of its processes the partition of a node.
  Group all;
  std::vector<Group> groups;
  std::vector<std::vector<int>> ranks;
  for (const auto &[r, node_ranks] : nodes)
  {
    const auto workers = Select(node_ranks, 8);
    all.workers.insert(all.workers.end(), workers.begin(), workers.end());
    all.weights.push_back(node_ranks.size());
    groups.push_back({std::vector<SCOTCH_Num>(node_ranks.size(), 1),
                      Select(node_ranks, (node_ranks.size() + 1) / 2)});
    ranks.push_back(node_ranks);
  }
  std::ranges::sort(all.workers);  // As in the communicator of the workers
  all.workers = Select(all.workers, 256);

  // PT-Scotch rounds the average number of elements per weight, so reduce the weights.
  const auto unit = std::reduce(all.weights.begin(), all.weights.end(), SCOTCH_Num(0),
                                [](auto a, auto b) { return std::gcd(a, b); });
  for (auto &weight : all.weights)
  {
    weight /= unit;
  }

  const auto graph = GetElementGraph(mesh);
  std::vector<int> node(mesh.GetNE(), 0);
  if (groups.size() > 1 && !PartitionGroups(mesh, graph, {all}, 0.005, node))
  {
    return false;
  }
  auto part = node;
  if (!PartitionGroups(mesh, graph, groups, 0.01, part))
  {
    return false;
  }
  partitioning.SetSize(mesh.GetNE());
  std::vector<int> count(Mpi::Size(comm), 0);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    partitioning[e] = ranks[node[e]][part[e]];
    count[partitioning[e]]++;
  }
  Mpi::GlobalSum(Mpi::Size(comm), count.data(), comm);
  return std::ranges::min(count) > 0;
}

}  // namespace palace::mesh
