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
// analyzes the whole matrix, as MUMPS's Schur complement option does on its host. The tree
// of a nested dissection of the rows over the processes (see NestedDissection) is cut below
// its root: each subtree of the root is a leaf, whose interior rows only its processes
// hold, and the root's rows, with the extra unknowns that border the system, are the
// separator. Each leaf is condensed by MUMPS on its processes onto its boundary (the rows
// of the separator and of the Schur variables that its entries couple to), with its factors
// discarded. The root's front, of the separator and the Schur variables, adds up the
// entries among them and the leaves' Schur complements on a grid of all the processes,
// where ScaLAPACK eliminates the separator densely (by LU, pivoting within it), which
// leaves the Schur complement. With the factors discarded, it does no solves.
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
  // of the rows, whose subtrees of the root are the leaves. block: the block size of the
  // grids of the leaves' Schur complements and of the root's front. Collective.
  HierarchicalSchurSolverT(MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc, Coo &&A,
                           const std::vector<HYPRE_BigInt> &schur_vars,
                           const NestedDissectionOrder &tree, int block = 64);

  ~HierarchicalSchurSolverT() override;

  HierarchicalSchurSolverT(const HierarchicalSchurSolverT &) = delete;
  HierarchicalSchurSolverT &operator=(const HierarchicalSchurSolverT &) = delete;

  // The entries of the next Refactor, in the order of the input.
  std::vector<T> &Values() override { return val; }

  // With the pattern, the leaves and the analyses of the first factorization.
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

  // The rows of the separator, the number of leaves, and the interior and boundary rows of
  // the leaf of this process.
  int SeparatorRows() const { return ns; }
  int NumLeaves() const { return num_leaves; }
  long long LeafInteriorRows() const { return n_interior; }
  int LeafBoundaryRows() const { return static_cast<int>(boundary.size()); }

private:
  // Factor the leaves with the values (anew unless first), add up the root's front, and
  // eliminate the separator from it.
  void Factor(bool first);

  // The dense elimination of the separator from the root's front, in place.
  void EliminateSeparator();

  MPI_Comm comm, leaf_comm = MPI_COMM_NULL;
  int mb, nk, ns = 0, num_leaves = 1;
  long long n_interior = 0;

  // The values in the order of the input, and where each goes: the entries of the leaf of
  // this process that it holds (to_local, at local_pos of the leaf's entries), those it
  // sends to the process of another leaf row (to_send, send_cnt per process), whose
  // values it receives (recv_cnt per process, at recv_pos of the leaf's entries), and the
  // entries of the root's front (to_root, at root_ij).
  std::vector<T> val;
  std::vector<std::size_t> to_local, local_pos, to_send, recv_pos, to_root;
  std::vector<int> send_cnt, recv_cnt;
  std::vector<std::array<int, 2>> root_ij;

  // The leaf: its boundary (global rows, ascending) and their rows in the root's front, the
  // grid of its Schur complement and its partial factorization (none if it has no
  // boundary).
  std::vector<HYPRE_BigInt> boundary;
  std::vector<int> boundary_root;
  std::unique_ptr<BlockCyclicGrid> leaf_grid;
  std::unique_ptr<MumpsSchurSolverT<T>> leaf;

  // The root's front (the separator, then the Schur variables) on its grid, whose trailing
  // block is the Schur complement after the elimination.
  std::unique_ptr<BlockCyclicGrid> root_grid;
  std::vector<T> front;
};

using HierarchicalSchurSolver = HierarchicalSchurSolverT<double>;
using ComplexHierarchicalSchurSolver = HierarchicalSchurSolverT<std::complex<double>>;

}  // namespace palace

#endif

#endif  // PALACE_LINALG_HIERARCHICAL_SCHUR_HPP
