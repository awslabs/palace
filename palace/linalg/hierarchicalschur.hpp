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
// The partial factorization of a symmetric matrix for its Schur complement onto given
// variables over the tree of a nested dissection of its rows over the processes (see
// NestedDissection), so that no process analyzes or holds arrays of the whole matrix, as
// MUMPS's single partial factorization does. MUMPS condenses each leaf onto its boundary on
// the leaf's processes, which are rebalanced by the times of the first factorization. Each
// internal node, from the deepest to the root, assembles its entries and its children's
// Schur complements into a dense front on a grid of its processes and eliminates its
// separator by a blocked LDL^T (see EliminateFront); the root's front leaves the Schur
// complement. The unknowns that border the system join the root's separator. Only with the
// factors kept are there solves, through the tree (see Forward and Backward).
//
template <typename T>
class HierarchicalSchurSolverT : public SchurFactorization<T>
{
public:
  using typename SchurFactorization<T>::VecType;
  using Coo = typename SchurFactorization<T>::Coo;

  // From the lower-triangle entries of A on this process (1-based global indices, the rows
  // in rank order, n_loc here), the global rows of the Schur variables (0-based, in their
  // order in S, replicated) and the nested dissection of the rows; block is the block size
  // of the dense grids. With compression_tol, the leaves are factored by MUMPS's BLR within
  // a hundredth of it, and the fronts in block low-rank form within it, the tiles of the
  // last border rows dense, unless the factors are kept. With keep, the factors are kept
  // for solves of vectors indexed by vector_rows (by default the local rows; -1 for a row
  // outside them), the fronts dense. Collective.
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

  // Reuses the pattern, the tree and the leaves' analyses of the first factorization.
  void Refactor() override;

  std::vector<T> ReleaseSchur() override;

  // Onto any grid of the Schur complement's size on the communicator.
  std::vector<T> ReleaseSchurBlocks(const BlockCyclicGrid &grid) override;

  // Solves through the kept factors (see Forward and Backward); these abort if the factors
  // are discarded.
  void SolveInternal(const std::vector<const VecType *> &X,
                     const std::vector<VecType *> &Y) override;
  void Condense(const std::vector<const VecType *> &X, std::vector<T> &g) override;
  void Reduce(const std::vector<const VecType *> &B, std::vector<T> &red) override;
  void Expand(const std::vector<T> &u, const std::vector<VecType *> &X) override;

  // The rows of the root's separator, the number of leaves, the internal nodes above this
  // process's leaf, and the processes of the leaf it factors.
  int SeparatorRows() const { return ns; }
  int NumLeaves() const { return num_leaves; }
  int NumAncestors() const { return static_cast<int>(nodes.size()); }
  int LeafProcesses() const { return leaf_np[work_leaf]; }

  // Sets the processes of each leaf from the next factorization on (replicated; at least
  // one each, all in all), as contiguous ranges in the order of the leaves' first
  // processes.
  void RebalanceLeaves(const std::vector<int> &processes);

  // The processes of each leaf in proportion to its share of the work (the seconds of its
  // first factorization times its processes) or of the growth of the peak memory (bytes),
  // whichever is larger. Empty unless the slowest leaf, of a second at least, would take a
  // tenth less.
  static std::vector<int> BalancedLeafProcesses(const std::vector<double> &seconds,
                                                const std::vector<int> &processes,
                                                const std::vector<double> &memory,
                                                int nranks);

  // The memory of the new leaf of the process of rank, the leaves on the given processes
  // (see RebalanceLeaves): its leaf's memory (bytes) over the leaf's processes.
  static double RebalancedShare(const std::vector<int> &processes,
                                const std::vector<double> &memory, int rank);

  // The share of its memory that the fullest node would hold, the leaves on the given
  // processes: each process at its peak, less the growth of its own leaf's (own, bytes),
  // plus its new leaf's share (see RebalancedShare); 0 where the nodes' memory is not
  // known. Collective.
  static double RebalancedNodeShare(const std::vector<int> &processes,
                                    const std::vector<double> &memory, long own,
                                    MPI_Comm comm);

  // The processes of each leaf from the next factorization on (see BalancedLeafProcesses),
  // empty where the fullest node would then pass fraction of its memory, each leaf's memory
  // the larger of its processes' growth of peak memory (memory) and MUMPS's count (used);
  // with the fullest node's share (0 without a rebalance). Collective.
  static std::pair<std::vector<int>, double> RebalancedLeafProcesses(
      const std::vector<double> &seconds, const std::vector<int> &processes,
      const std::vector<double> &memory, const std::vector<double> &used, long own,
      double fraction, int nranks, MPI_Comm comm);

private:
  // A row's node (its separator's or leaf's; the root's for a bordering unknown; kSchurNode
  // for a Schur variable) and its position in its leaf's interior (-1 if none).
  struct RowInfo
  {
    int node;
    long long pos;
  };

  // A node with a front above this process's leaf (or the root's front alone, for a tree of
  // one leaf): the processes of its subtree, its separator V and boundary B (global rows,
  // ascending, but for the root's B, the Schur variables in their order), the positions of
  // the entries this process holds for it and their rows in its front, and the rows of B in
  // its parent's front.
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

  // Where a node's front lies: its sizes, its parent (-1 at the root) and its processes
  // [r0, r0 + np) on an nprow x npcol grid. The nodes at a depth share the processes in
  // proportion to the flops of their fronts, or to their memory where that share is larger.
  struct Layout
  {
    int depth = 0, nv = 0, nb = 0, nborder = 0, parent = -1, r0 = 0, np = 0, nprow = 1,
        npcol = 1;
    int Owner(int a, int b, int mb) const
    {
      return r0 + ((a / mb) % nprow) * npcol + (b / mb) % npcol;
    }
  };

  // A front this process takes part in, one at each depth: its node, sizes, grid and local
  // part, and the rows of its boundary in its parent's front.
  struct Front
  {
    int id = 0, depth = 0, nv = 0, nb = 0;
    MPI_Comm comm = MPI_COMM_NULL;
    std::unique_ptr<BlockCyclicGrid> grid;
    std::vector<T> front;
    std::vector<int> up;
    // With the factors kept: those of the separator's elimination, its global rows, the
    // right-hand sides of a solve (on the grid's first process column), and where the
    // solution's rows go in the back substitution: {local row, process, level or kLeafSlot,
    // row there}.
    LdltFactors<T> kept;
    std::vector<HYPRE_BigInt> V;
    std::vector<T> rhs;
    std::vector<std::array<int, 4>> down;
  };

  // Factors the leaf (anew unless first, on its new processes if rebalanced), then the
  // fronts from the deepest to the root, and prints the stages' times.
  void Factor(bool first);

  // The process of a row, and what this process knows of a row: its own, or one in its
  // entries.
  int Owner(HYPRE_BigInt g) const;
  RowInfo Row(HYPRE_BigInt g) const;

  // Sends the leaves' entries to the processes of their leaves (leaf_ranks) and sets up the
  // leaf this process factors. Collective.
  void RouteLeaves();

  // The values of the leaf entries this process gives MUMPS, in order. Collective.
  std::vector<T> LeafValues() const;

  // Makes the partial factorization of the leaf this process factors, in the tree's order
  // of its interior. Collective.
  void MakeLeaf();

  MPI_Comm comm, leaf_comm = MPI_COMM_NULL;
  int mb, nk, ns = 0, num_leaves = 1, levels = 0, leaf_depth = 0;
  // The fronts' compression tolerance (0: dense) and the first bordering row.
  double compression_tol = 0.0;
  HYPRE_BigInt border0 = 0;

  // The first row of each process and of this one; each local row's node, position in its
  // leaf's interior (-1 if none) and in the tree's order of its leaf; and what this process
  // knows of other processes' rows.
  std::vector<HYPRE_BigInt> row_start;
  HYPRE_BigInt row0 = 0;
  std::vector<int> row_node, tree_pos;
  std::vector<long long> vpos;
  std::unordered_map<HYPRE_BigInt, RowInfo> remote;

  // The leaves, in the order of their first processes: node, parent (-1 for a tree of one
  // leaf), depth, interior rows, and processes (those of their rows at first, then
  // contiguous ranges; pending, the count of the next factorization), and each node's leaf
  // (-1 if internal). home_leaf holds this process's rows, work_leaf is the one it factors.
  std::vector<int> leaf_node, leaf_parent, leaf_depths, leaf_np, pending, leaf_of;
  std::vector<std::vector<int>> leaf_ranks;
  std::vector<long long> leaf_rows;
  int home_leaf = 0, work_leaf = 0, home_first = 0;

  // With the factors kept: each local row's index in the vectors, the Schur variables
  // sorted by row with their positions, where each local row's right-hand side goes, the
  // factored leaf's local rows, the first position of this process's rows in its interior
  // and the owner of each interior row, whether these plans hold (until the leaves move),
  // the batch of a pending Reduce, and whether the Schur complement of the factorization is
  // released.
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
  bool plans_valid = false, released = false;
  int reduced = 0;

  // The plans of the solves (see dest, leaf_home and Front::down). Collective.
  void MakeSolvePlans();

  // The forward elimination of a batch through the tree, from the leaves (condensed by
  // MUMPS) up the fronts. Returns the condensation onto the Schur variables on rank 0
  // (n_schur x |X|), and keeps the fronts' right-hand sides for Backward. Collective.
  std::vector<T> Forward(const std::vector<const VecType *> &X, bool expand);

  // The back substitution of the last Forward's batch, from u, its solution on the Schur
  // variables (on rank 0, n_schur x |Y|; 0 if null), down to the leaves: Y holds the
  // solution, 0 off the rows of A. Collective.
  void Backward(const std::vector<T> *u, const std::vector<VecType *> &Y);

  // The level in fronts of a depth of the tree.
  int Level(int depth) const
  {
    return static_cast<int>(fronts.size()) - 1 - (depth - fronts.back().depth);
  }

  // The time of the leaves' analyses and first factorizations, and of this process's leaf.
  double leaf_seconds = 0.0, leaf_own_seconds = 0.0;

  // The entries in input order (1-based rows and columns, values) and their routing: to the
  // fronts, held here (to_held) or sent to their holder (to_send, send_cnt), whose values
  // this process receives (recv_cnt) and holds after its own (held_val); to the leaves, by
  // process (leaf_send, leaf_send_cnt).
  std::vector<int> irn, jcn;
  std::vector<T> val, held_val;
  std::vector<std::size_t> to_held, to_send, leaf_send;
  std::vector<int> send_cnt, recv_cnt, leaf_send_cnt;

  // The leaf of this process's rows: its boundary (ascending) and their rows in the
  // parent's front. The leaf this process factors: the rows of its MUMPS entries (interior
  // positions, or -1 - g for a boundary row g), its boundary and their rows in the parent's
  // front, and its Schur complement's grid and factorization (none without boundary or
  // interior).
  std::vector<HYPRE_BigInt> boundary, work_boundary;
  std::vector<int> boundary_up, work_up;
  std::vector<std::array<long long, 2>> leaf_keys;
  std::unique_ptr<BlockCyclicGrid> leaf_grid;
  std::unique_ptr<MumpsSchurSolverT<T>> leaf;

  // The nodes with a front above the leaf, from the deepest; every node's layout, by index
  // plus one (the root's front alone first, for a tree of one leaf); and the fronts this
  // process takes part in, from the deepest, the last one's trailing block the Schur
  // complement.
  std::vector<Node> nodes;
  std::vector<Layout> layout;
  std::vector<Front> fronts;

  // The entries each level of fronts receives, planned at the first factorization: the
  // counts sent to and received from each process, and the places of those received in this
  // process's front as runs of local indices, so that later factorizations send values
  // only. Planned again for a level the leaves send to, when they move.
  struct LevelPlan
  {
    bool valid = false;
    std::vector<int> send;
    std::vector<std::pair<long long, int>> runs;
  };
  std::vector<LevelPlan> plans;

  // The processes by node, for the exchanges between levels (see NodeExchange): those of
  // this process's node, its peers at the same rank on every node, and each node's process
  // at each rank; unused (valid false) where the nodes hold different numbers of processes.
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

// The Schur complement onto B of a symmetric [V, B] of nv + nb rows (F, the local part,
// taken, its lower triangle referenced), V eliminated as a front: the local part on the
// target grid of B, both triangles. Collective on the grids' communicator.
template <typename T>
std::vector<T> EliminateLeading(const BlockCyclicGrid &grid, std::vector<T> &&F, int nv,
                                const BlockCyclicGrid &target);

// The same in block low-rank form within about tol (see EliminateFrontBlr), the tiles of
// the last nborder rows dense, with the tiles' statistics if asked for.
template <typename T>
std::vector<T> EliminateLeadingBlr(const BlockCyclicGrid &grid, std::vector<T> &&F, int nv,
                                   int nborder, double tol, const BlockCyclicGrid &target,
                                   BlrStats *stats = nullptr);

// The same for a complex symmetric [V, B]: a real matrix (taken) plus entries (in its lower
// triangle, from any process). With kept, the factors are kept for FrontForward and
// FrontBackward: the first nv local columns in front, the rest in kept.
std::vector<std::complex<double>>
EliminateLeadingComplex(const BlockCyclicGrid &grid, std::vector<double> &&real,
                        const std::vector<GridEntry<std::complex<double>>> &entries, int nv,
                        const BlockCyclicGrid &target,
                        std::vector<std::complex<double>> *front = nullptr,
                        LdltFactors<std::complex<double>> *kept = nullptr);

}  // namespace palace

#endif

#endif  // PALACE_LINALG_HIERARCHICAL_SCHUR_HPP
