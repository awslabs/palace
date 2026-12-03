// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_NESTED_DISSECTION_HPP
#define PALACE_LINALG_NESTED_DISSECTION_HPP

#include <vector>
#include <mfem.hpp>

namespace palace
{

//
// A fill-reducing ordering of a symmetric system distributed by rows over the processes of
// comm (the global rows in rank order), computed in parallel by nested dissection of the
// partition of its unknowns over the processes, so that no process holds the graph of the
// whole system (as MUMPS's sequential analysis with a Schur complement does). The processes
// are bisected recursively by their couplings (METIS on rank 0, on the graph of the
// processes) into a binary tree, each unknown goes to the lowest common ancestor in it of
// the processes whose elements hold it, which makes the separators of the tree's nodes, and
// each process orders the unknowns that it alone holds, its leaf, by METIS's nested
// dissection. The unknowns of a node follow those of its subtrees; the unknowns with no
// true DOF (extra unknowns bordering the system) follow those of the tree, and the last
// ones given (the Schur variables of a partial factorization) follow all.
//
struct NestedDissectionOrder
{
  // The position of each global row in the pivot order (1-based) on rank 0, as MUMPS's
  // PERM_IN (empty on the other processes).
  std::vector<int> perm;
  // The tree: the parent of each node (-1 at the root), its depth and its number of rows,
  // and the node of each local row (-1 for an unknown with no true DOF or a last one).
  std::vector<int> parent, depth, node;
  std::vector<long long> size;
};

// From the lower-triangle COO entries of the n_loc local rows (1-based global indices), the
// local true DOF of each local row (-1 for an extra unknown), the prolongation P of the
// true DOFs (whose pattern tells the processes each true DOF belongs to), and last, the
// global (0-based) rows to order last, in their order (replicated). Collective.
NestedDissectionOrder
NestedDissection(MPI_Comm comm, int n_loc, const std::vector<int> &irn,
                 const std::vector<int> &jcn, const std::vector<int> &rows,
                 const mfem::HypreParMatrix &P, const std::vector<HYPRE_BigInt> &last);

}  // namespace palace

#endif  // PALACE_LINALG_NESTED_DISSECTION_HPP
