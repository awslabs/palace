// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_HIERARCHICAL_SCHUR_HPP
#define PALACE_LINALG_HIERARCHICAL_SCHUR_HPP

#include <mfem.hpp>

#if defined(MFEM_USE_MUMPS)

#include <array>
#include <complex>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>
#include "linalg/blockcyclic.hpp"
#include "linalg/denseldlt.hpp"
#include "linalg/mumpsschur.hpp"
#include "linalg/nesteddissection.hpp"
#include "linalg/schursolver.hpp"

namespace palace
{

//
// The partial factorization of a symmetric matrix A for its Schur complement onto given
// Schur variables, by nested dissection over groups of processes, so that no process
// analyzes the whole matrix, as MUMPS's Schur complement option does on its host, or holds
// arrays of its size. The tree of a nested dissection of the rows over the processes (see
// NestedDissection) gives the leaves, whose interior rows only their processes hold, and
// the separators of its internal nodes; the extra unknowns that border the system join the
// root's separator. Each leaf is condensed by MUMPS on its processes onto its boundary (the
// rows of the separators above it and of the Schur variables that its entries couple to),
// with its factors discarded: at first on the processes of its rows, then, where the
// leaves' first factorizations took uneven times, on processes in proportion to them (see
// BalancedLeafProcesses), each leaf's entries sent there. Each internal node, from the
// deepest to the root, adds up its entries and its children's Schur complements into its
// front (its separator and its boundary) on a grid of its processes, where the separator is
// eliminated densely, by a symmetric LDL^T factorization (pivoting within blocks of the
// grid's), with PBLAS's products; that leaves its Schur complement on its boundary, on the
// lower triangle, which alone the elimination references. The root's boundary is the Schur
// variables, so that its front leaves the Schur complement. With the factors discarded, it
// does no solves. With them kept, the leaves keep MUMPS's factors and each front its
// eliminated columns, with their interchanges and D, dense (whatever the compression), for
// the solves of SchurFactorization through the tree: the forward elimination of the
// right-hand sides from the leaves to the root, whose boundary leaves their condensation,
// and the back substitution from the root to the leaves (see Forward and Backward). Each
// factorization prints the time of the leaves, of each level of fronts and of the exchanges
// between them.
//
template <typename T>
class HierarchicalSchurSolverT : public SchurFactorization<T>
{
public:
  using typename SchurFactorization<T>::VecType;
  using Coo = typename SchurFactorization<T>::Coo;

  // From the lower-triangle entries of A on this process (1-based global indices; the rows
  // are distributed in rank order, n_loc on this process), schur_vars, the global (0-based)
  // rows of the Schur variables in their order in S (replicated), and the nested dissection
  // of the rows, whose leaves group the processes and give the order of the leaves' rows.
  // block: the block size of the grids of the dense Schur complements and fronts.
  // With compression_tol, the leaves are factored by MUMPS's BLR within a hundredth of it,
  // and the fronts eliminated in block low-rank form within it (see EliminateFrontBlr), the
  // last border rows bordering the system, their tiles dense. With keep, the factors are
  // kept for solves, of vectors whose local index of each local row is vector_rows (by
  // default the row's own; -1 for a row outside the vectors, as an extra unknown).
  // Collective; the first factorization prints its memory.
  HierarchicalSchurSolverT(MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc, Coo &&A,
                           const std::vector<HYPRE_BigInt> &schur_vars,
                           const NestedDissectionOrder &tree, int block = 64,
                           double compression_tol = 0.0, int border = 0, bool keep = false,
                           std::vector<int> vector_rows = {});

  ~HierarchicalSchurSolverT() override;

  HierarchicalSchurSolverT(const HierarchicalSchurSolverT &) = delete;
  HierarchicalSchurSolverT &operator=(const HierarchicalSchurSolverT &) = delete;

  // The entries of the next Refactor, in the order of the input.
  std::vector<T> &Values() override { return val; }

  // With the pattern, the tree and the leaves' analyses of the first factorization.
  void Refactor() override;

  std::vector<T> ReleaseSchur() override;

  // Onto any grid of the Schur complement's size on the communicator.
  std::vector<T> ReleaseSchurBlocks(const BlockCyclicGrid &grid) override;

  // The solves with the factors kept (see Forward and Backward); with them discarded, these
  // abort.
  void SolveInternal(const std::vector<const VecType *> &X,
                     const std::vector<VecType *> &Y) override;
  void Condense(const std::vector<const VecType *> &X, std::vector<T> &g) override;
  void Reduce(const std::vector<const VecType *> &B, std::vector<T> &red) override;
  void Expand(const std::vector<T> &u, const std::vector<VecType *> &X) override;

  // The rows of the root's separator, the number of leaves, the internal nodes above the
  // leaf of this process, and the processes of the leaf it factors.
  int SeparatorRows() const { return ns; }
  int NumLeaves() const { return num_leaves; }
  int NumAncestors() const { return static_cast<int>(nodes.size()); }
  int LeafProcesses() const { return leaf_np[work_leaf]; }

  // The processes of each leaf from the next factorization on, the leaves in the order of
  // their first processes in the tree, each on a contiguous range of the processes in that
  // order (the same on every process; at least one each, all of them in all).
  void RebalanceLeaves(const std::vector<int> &processes);

  // The processes of each leaf for the time its first factorization took on its processes
  // (seconds) and the growth of their peak memory there (bytes, added up): in proportion to
  // its share of the work (its time by its processes) or of the memory, the larger, as the
  // fronts are placed. Empty unless the slowest leaf, of a second at least, would take a
  // tenth less, at its work over its new processes.
  static std::vector<int> BalancedLeafProcesses(const std::vector<double> &seconds,
                                                const std::vector<int> &processes,
                                                const std::vector<double> &memory,
                                                int nranks);

private:
  // A row's node in the tree (that of its separator or its leaf; the root's for an extra
  // unknown that borders the system), or kSchurNode for a Schur variable; and its position
  // in its leaf's interior (or -1).
  struct RowInfo
  {
    int node;
    long long pos;
  };

  // A node of the tree with a dense front, above the leaf of this process (or the root's
  // front alone, when the tree is one leaf): the processes of its subtree (global ranks,
  // ascending), its separator V and its boundary B (global rows; V ascending, B ascending
  // but the root's, the Schur variables in their order), the entries assigned to it that
  // this process holds (positions in the held values, and their rows in its front), and the
  // rows in its parent's front of B.
  struct Node
  {
    int id = 0, depth = 0;
    MPI_Comm comm = MPI_COMM_NULL;
    std::vector<int> ranks;
    std::vector<HYPRE_BigInt> V, B;
    std::vector<std::size_t> held;
    std::vector<std::array<int, 2>> ij;
    std::vector<int> up;
  };

  // Where the front of a node lies: its separator's and boundary's sizes, its parent (-1
  // for the root), and its processes, the global ranks [r0, r0 + np), on a grid of nprow x
  // npcol of them (see BlockCyclicGrid). The nodes at a depth share all the processes in
  // proportion to the flops of their fronts, so that each level, which waits for its
  // slowest front, is balanced, or to their memory, where that is the larger share.
  struct Layout
  {
    int depth = 0, nv = 0, nb = 0, nborder = 0, parent = -1, r0 = 0, np = 0, nprow = 1,
        npcol = 1;
    int Owner(int a, int b, int mb) const
    {
      return r0 + ((a / mb) % nprow) * npcol + (b / mb) % npcol;
    }
  };

  // A front that this process takes part in, one at each depth: its node, its sizes, its
  // grid (on its processes) and local part, and the rows in its parent's front of its
  // boundary.
  struct Front
  {
    int id = 0, depth = 0, nv = 0, nb = 0;
    MPI_Comm comm = MPI_COMM_NULL;
    std::unique_ptr<BlockCyclicGrid> grid;
    std::vector<T> front;
    std::vector<int> up;
    // With the factors kept: those of the separator's elimination; the separator's rows
    // (global); the right-hand sides of a solve, on the grid's first process column; and to
    // whom its rows' solution goes in the back substitution, the boundaries of its children
    // and its leaves: (its local row, the process, its front's level or kLeafSlot for its
    // leaf, and the row there).
    LdltFactors<T> kept;
    std::vector<HYPRE_BigInt> V;
    std::vector<T> rhs;
    std::vector<std::array<int, 4>> down;
  };

  // Factor the leaf (anew unless first, on its new processes if it is rebalanced), then add
  // up and eliminate the fronts from the deepest node to the root, and print the time of
  // the stages.
  void Factor(bool first);

  // The process of a row, and what this process knows of a row: its own, or one of another
  // process in its entries.
  int Owner(HYPRE_BigInt g) const;
  RowInfo Row(HYPRE_BigInt g) const;

  // The leaves' entries to the processes of their leaves (leaf_ranks): the leaf this
  // process factors, on its communicator, the rows of the entries it gives MUMPS there, and
  // the leaf's boundary. Collective.
  void RouteLeaves();

  // The values of the leaf entries that this process gives MUMPS, in their order.
  // Collective.
  std::vector<T> LeafValues() const;

  // The partial factorization of the leaf that this process factors, at the current values,
  // with the tree's order of its interior from the processes of its rows. Collective.
  void MakeLeaf();

  MPI_Comm comm, leaf_comm = MPI_COMM_NULL;
  int mb, nk, ns = 0, num_leaves = 1, levels = 0, leaf_depth = 0;
  // The tolerance of the fronts' compression (0: dense) and the first row that borders the
  // system.
  double compression_tol = 0.0;
  HYPRE_BigInt border0 = 0;

  // The rows: the first of each process (in rank order) and this process's, the node of
  // each of these, its position in its leaf's interior (-1 if none) and in the tree's order
  // of its leaf; and what this process knows of the rows of other processes in its entries.
  std::vector<HYPRE_BigInt> row_start;
  HYPRE_BigInt row0 = 0;
  std::vector<int> row_node, tree_pos;
  std::vector<long long> vpos;
  std::unordered_map<HYPRE_BigInt, RowInfo> remote;

  // The leaves, in the order of their first processes: each one's node, its parent (-1 for
  // a tree of one leaf), its depth and its interior rows, and its processes (ascending;
  // those of its rows at first, then contiguous ranges in the order of the leaves) and
  // their number (pending: that of the next factorization, if it changes); and the index of
  // the leaf of each node (-1 for an internal node). The leaf of this process's rows
  // (home_leaf), of which the first process of these rows has the boundary's rows in the
  // parent's front, and the leaf it factors (work_leaf).
  std::vector<int> leaf_node, leaf_parent, leaf_depths, leaf_np, pending, leaf_of;
  std::vector<std::vector<int>> leaf_ranks;
  std::vector<long long> leaf_rows;
  int home_leaf = 0, work_leaf = 0, home_first = 0;

  // With the factors kept: the index in the vectors of each local row; the Schur variables
  // in the order of their rows, with their positions; where the right-hand side of each
  // local row goes in a solve (the process, its front's level or kLeafSlot for its leaf,
  // and the local row there); the leaf this process factors, its local rows, the first
  // position in its interior of those of this process, and the process and local row that
  // own each of its interior rows; whether these plans hold (until the leaves move); and
  // the batch of a pending Reduce.
  bool keep = false;
  std::vector<int> vec_rows;
  std::vector<std::pair<HYPRE_BigInt, int>> schur_sorted;
  struct Dest
  {
    int rank, slot, row;
  };
  std::vector<Dest> dest;
  int leaf_nl = 0;
  long long leaf_start = 0;
  std::vector<std::array<int, 2>> leaf_home;
  bool plans_valid = false;
  int reduced = 0;

  // The plans of the solves (see dest, leaf_home and Front::down). Collective.
  void MakeSolvePlans();

  // The forward elimination of a batch of right-hand sides through the tree: from the
  // leaves, condensed by MUMPS (to be expanded, or not), up the fronts, each eliminating
  // its separator and sending its boundary's condensation to its parent's. Returns the
  // root's, onto the Schur variables, on rank 0 (n_schur x |X|), and keeps each front's
  // right-hand sides for the back substitution. Collective.
  std::vector<T> Forward(const std::vector<const VecType *> &X, bool expand);

  // The back substitution of the batch of the last Forward, from the Schur part of its
  // solution (u on rank 0, n_schur x |Y|, or 0 if null) down the fronts to the leaves'
  // expansions: the solution in Y, u_S on the Schur variables, 0 off the rows of A.
  // Collective.
  void Backward(const std::vector<T> *u, const std::vector<VecType *> &Y);

  // The level in fronts of a depth of the tree.
  int Level(int depth) const
  {
    return static_cast<int>(fronts.size()) - 1 - (depth - fronts.back().depth);
  }

  // The time of the leaves' analyses and first factorizations, on all the processes, and of
  // this process's leaf.
  double leaf_seconds = 0.0, leaf_own_seconds = 0.0;

  // The entries in the order of the input (rows and columns, 1-based, and values), and
  // where each goes. Those of the nodes with a front: the entries that this process holds
  // itself (to_held), those it sends to the process that holds them (to_send, send_cnt per
  // process), whose values it receives (recv_cnt per process), held in that order after its
  // own (the held values). Those of the leaves, to the processes that give them to MUMPS
  // (leaf_send, by process, leaf_send_cnt per process).
  std::vector<int> irn, jcn;
  std::vector<T> val, held_val;
  std::vector<std::size_t> to_held, to_send, leaf_send;
  std::vector<int> send_cnt, recv_cnt, leaf_send_cnt;

  // The leaf of this process's rows: its boundary (global rows, ascending) and their rows
  // in its parent's front. The leaf that this process factors: the rows of the entries it
  // gives MUMPS (positions in the interior, or -1 - g for a row g of the boundary; until it
  // is factored), its boundary and their rows in its parent's front, the grid of its Schur
  // complement and its partial factorization (none if it has no boundary or interior).
  std::vector<HYPRE_BigInt> boundary, work_boundary;
  std::vector<int> boundary_up, work_up;
  std::vector<std::array<long long, 2>> leaf_keys;
  std::unique_ptr<BlockCyclicGrid> leaf_grid;
  std::unique_ptr<MumpsSchurSolverT<T>> leaf;

  // The nodes with a front above the leaf, from the deepest to the root; the layout of the
  // front of every node of the tree, by its index plus one (the root's front alone, of a
  // tree of one leaf, first); and the fronts this process takes part in, from the deepest
  // to the root, whose last front's trailing block is the Schur complement.
  std::vector<Node> nodes;
  std::vector<Layout> layout;
  std::vector<Front> fronts;

  // The entries that each level of fronts receives, by the same loops at every
  // factorization: once planned (by records with their rows), the entries sent to each
  // process and received from each, and where those received go in this process's front,
  // in their order (runs of consecutive local indices: the first, and its length), so that
  // the next factorizations send their values alone. A level that the leaves send to is
  // planned again when the leaves move to other processes.
  struct LevelPlan
  {
    bool valid = false;
    std::vector<int> send;
    std::vector<std::pair<long long, int>> runs;
  };
  std::vector<LevelPlan> plans;

  // The processes by node, for the exchanges between levels, which pass through the
  // processes of each node of the rank on it of their destinations (see NodeExchange): the
  // processes of this process's node (by rank), those of every node of this process's rank
  // there (by node), and the rank of the process of each node at each rank on it, by node;
  // unused (valid false) where the nodes hold different numbers of processes.
  struct NodeTopology
  {
    bool valid = false;
    MPI_Comm node = MPI_COMM_NULL, peers = MPI_COMM_NULL;
    int nodes = 1, per_node = 1;
    std::vector<int> rank_at;
  };
  NodeTopology topology;
};

using HierarchicalSchurSolver = HierarchicalSchurSolverT<double>;
using ComplexHierarchicalSchurSolver = HierarchicalSchurSolverT<std::complex<double>>;

// The Schur complement onto B of a symmetric matrix [V, B] of nv + nb rows on a grid (the
// local part of this process, which it takes, of which the lower triangle is referenced),
// eliminating V densely as a front of HierarchicalSchurSolver: the local part of this
// process on a grid of B, with both triangles. Collective on the grids' communicator.
template <typename T>
std::vector<T> EliminateLeading(const BlockCyclicGrid &grid, std::vector<T> &&F, int nv,
                                const BlockCyclicGrid &target);

// The same in block low-rank form (EliminateFrontBlr, the grid's blocks the tiles), within
// about tol, the last nborder rows bordering the system; with the tiles' statistics on this
// process if asked for.
template <typename T>
std::vector<T> EliminateLeadingBlr(const BlockCyclicGrid &grid, std::vector<T> &&F, int nv,
                                   int nborder, double tol, const BlockCyclicGrid &target,
                                   BlrStats *stats = nullptr);

// The same, of a complex symmetric matrix [V, B]: a real matrix (the local part of this
// process, which it takes) plus entries (in its lower triangle, from any process, added).
// With kept, the elimination's factors are kept for the solves of FrontForward and
// FrontBackward: the first nv of the local columns in front, the rest in kept.
std::vector<std::complex<double>>
EliminateLeadingComplex(const BlockCyclicGrid &grid, std::vector<double> &&real,
                        const std::vector<GridEntry<std::complex<double>>> &entries, int nv,
                        const BlockCyclicGrid &target,
                        std::vector<std::complex<double>> *front = nullptr,
                        LdltFactors<std::complex<double>> *kept = nullptr);

}  // namespace palace

#endif

#endif  // PALACE_LINALG_HIERARCHICAL_SCHUR_HPP
