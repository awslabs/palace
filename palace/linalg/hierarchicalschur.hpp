// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_HIERARCHICAL_SCHUR_HPP
#define PALACE_LINALG_HIERARCHICAL_SCHUR_HPP

#include <mfem.hpp>

#if defined(MFEM_USE_MUMPS)

#include <array>
#include <complex>
#include <memory>
#include <vector>
#include "linalg/blockcyclic.hpp"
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
// with its factors discarded. Each internal node, from the deepest to the root, adds up its
// entries and its children's Schur complements into its front (its separator and its
// boundary) on a grid of its processes, where ScaLAPACK eliminates the separator densely
// (by LU, pivoting within it), which leaves its Schur complement on its boundary (computed
// on its lower triangle, as it is symmetric). The root's boundary is the Schur variables,
// so that its front leaves the Schur complement. With the factors discarded, it does no
// solves. Each factorization prints the time of the leaves, of each level of fronts and of
// the exchanges between them.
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
  // of the rows, whose leaves group the processes. ordering: the fill-reducing ordering of
  // the leaves (see MumpsSchurSolverT). block: the block size of the grids of the dense
  // Schur complements and fronts. Collective; the first factorization prints its memory.
  HierarchicalSchurSolverT(MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc, Coo &&A,
                           const std::vector<HYPRE_BigInt> &schur_vars,
                           const NestedDissectionOrder &tree,
                           SymbolicFactorization ordering = SymbolicFactorization::DEFAULT,
                           int block = 64);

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

  // The factors are discarded: these abort.
  void SolveInternal(const std::vector<const VecType *> &X,
                     const std::vector<VecType *> &Y) override;
  void Condense(const std::vector<const VecType *> &X, std::vector<T> &g) override;
  void Reduce(const std::vector<const VecType *> &B, std::vector<T> &red) override;
  void Expand(const std::vector<T> &u, const std::vector<VecType *> &X) override;

  // The rows of the root's separator, the number of leaves, the internal nodes above the
  // leaf of this process, and the interior and boundary rows of its leaf.
  int SeparatorRows() const { return ns; }
  int NumLeaves() const { return num_leaves; }
  int NumAncestors() const { return static_cast<int>(nodes.size()); }
  long long LeafInteriorRows() const { return n_interior; }
  int LeafBoundaryRows() const { return static_cast<int>(boundary.size()); }

private:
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
  // slowest front, is balanced.
  struct Layout
  {
    int depth = 0, nv = 0, nb = 0, parent = -1, r0 = 0, np = 0, nprow = 1, npcol = 1;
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
  };

  // Factor the leaf (anew unless first), then add up and eliminate the fronts from the
  // deepest node to the root, and print the time of the stages.
  void Factor(bool first);

  MPI_Comm comm, leaf_comm = MPI_COMM_NULL;
  int mb, nk, ns = 0, num_leaves = 1, levels = 0, leaf_depth = 0;
  long long n_interior = 0;

  // The time of the leaves' analyses and first factorizations, on all the processes, and of
  // this process's leaf.
  double leaf_seconds = 0.0, leaf_own_seconds = 0.0;

  // The values in the order of the input, and where each goes: the entries that this
  // process holds itself (to_held), those it sends to the process that holds them
  // (to_send, send_cnt per process), whose values it receives (recv_cnt per process), held
  // in that order after its own (the held values).
  std::vector<T> val, held_val;
  std::vector<std::size_t> to_held, to_send;
  std::vector<int> send_cnt, recv_cnt;

  // The leaf: the positions in its entries of the held values assigned to it, its boundary
  // (global rows, ascending) and their rows in its parent's front, the grid of its Schur
  // complement and its partial factorization (none if it has no boundary).
  std::vector<std::size_t> leaf_held, leaf_pos;
  std::vector<HYPRE_BigInt> boundary;
  std::vector<int> boundary_up;
  std::unique_ptr<BlockCyclicGrid> leaf_grid;
  std::unique_ptr<MumpsSchurSolverT<T>> leaf;

  // The nodes with a front above the leaf, from the deepest to the root; the layout of the
  // front of every node of the tree, by its index plus one (the root's front alone, of a
  // tree of one leaf, first); and the fronts this process takes part in, from the deepest
  // to the root, whose last front's trailing block is the Schur complement.
  std::vector<Node> nodes;
  std::vector<Layout> layout;
  std::vector<Front> fronts;
};

using HierarchicalSchurSolver = HierarchicalSchurSolverT<double>;
using ComplexHierarchicalSchurSolver = HierarchicalSchurSolverT<std::complex<double>>;

}  // namespace palace

#endif

#endif  // PALACE_LINALG_HIERARCHICAL_SCHUR_HPP
