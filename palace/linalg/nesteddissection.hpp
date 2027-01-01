// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_NESTED_DISSECTION_HPP
#define PALACE_LINALG_NESTED_DISSECTION_HPP

#include <vector>
#include <mfem.hpp>

namespace palace
{

// The most rows of a leaf of several processes in the nested dissection of a
// substructuring's environment for MUMPS's ordering (see NestedDissection): METIS orders
// such a leaf jointly, and its separators make smaller fronts than those between processes.
inline constexpr long long kNestedDissectionLeafRows = 5000000;

//
// A fill-reducing ordering of a symmetric system distributed by rows over the processes of
// comm, computed in parallel by nested dissection of the partition of its unknowns, so that
// no process holds the graph of the whole system (as MUMPS's analysis with a Schur
// complement does). METIS on rank 0 bisects the processes recursively by their couplings
// into a binary tree whose leaves are processes or groups of them; each unknown goes to the
// lowest common ancestor of the processes that hold it, which makes the separators, and
// each leaf's unknowns are ordered jointly by METIS on its first process. A node's unknowns
// follow its subtrees'; the unknowns with no true DOF (which border the system) follow the
// tree's, and the last ones given (the Schur variables) follow all.
//
struct NestedDissectionOrder
{
  // The position of each global row in the pivot order (1-based) on rank 0, as MUMPS's
  // PERM_IN (empty on the other processes).
  std::vector<int> perm;
  // The tree: each node's parent (-1 at the root), depth and number of rows, the node of
  // each local row (-1 for an unknown with no true DOF or a last one), and the leaf of each
  // process (replicated).
  std::vector<int> parent, depth, node, leaf;
  std::vector<long long> size;
  // The position of each local row of a leaf in METIS's order of the leaf's rows (0-based;
  // -1 for the other rows).
  std::vector<int> leaf_pos;
};

// From the lower-triangle COO entries of the n_loc local rows (1-based global indices), the
// local true DOF of each local row (-1 for an extra unknown), the prolongation P of the
// true DOFs (whose pattern gives the processes of each true DOF), the global rows to order
// last (0-based, in order, replicated), and leaf_rows, the most rows of a leaf of several
// processes (0: leaves of one process). With groups, a key for each local row: the rows of
// a key (a mesh entity's unknowns, of identical couplings; see TrueDofEntities) are one
// vertex of their leaf's graph, weighted by their number, and stay consecutive. Collective.
NestedDissectionOrder
NestedDissection(MPI_Comm comm, int n_loc, const std::vector<int> &irn,
                 const std::vector<int> &jcn, const std::vector<int> &rows,
                 const mfem::HypreParMatrix &P, const std::vector<HYPRE_BigInt> &last,
                 long long leaf_rows = 0, const std::vector<long long> &groups = {});

// The mesh entity (edge, face or element) whose interior holds each local true DOF of a
// space, as a key unique over the processes (a process holds all or none of an entity's
// true DOFs), or a key of its own for a true DOF of no entity.
std::vector<long long> TrueDofEntities(const mfem::ParFiniteElementSpace &fes);

}  // namespace palace

#endif  // PALACE_LINALG_NESTED_DISSECTION_HPP
