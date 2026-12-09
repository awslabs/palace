// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_NESTED_DISSECTION_HPP
#define PALACE_LINALG_NESTED_DISSECTION_HPP

#include <vector>
#include <mfem.hpp>

namespace palace
{

// The most rows of a leaf of the nested dissection of the environment of a driven
// substructuring (see NestedDissection): the leaves of more processes are ordered jointly
// by METIS, whose separators make smaller fronts than those between processes. On the
// 17-transmon QPU at order 2 (30 M rows on 96 processes), this limit made leaves of 12
// processes (3.75 M rows), whose fronts MUMPS estimates at 1.16 times those of METIS's
// ordering of the whole matrix, against 1.27 times with leaves of 6 processes and 1.76
// times with leaves of one.
inline constexpr long long kNestedDissectionLeafRows = 5000000;

//
// A fill-reducing ordering of a symmetric system distributed by rows over the processes of
// comm (the global rows in rank order), computed in parallel by nested dissection of the
// partition of its unknowns over the processes, so that no process holds the graph of the
// whole system (as MUMPS's sequential analysis with a Schur complement does). The processes
// are bisected recursively by their couplings (METIS on rank 0, on the graph of the
// processes) into a binary tree whose leaves are processes or groups of them, each unknown
// goes to the lowest common ancestor in it of the processes whose elements hold it, which
// makes the separators of the tree's nodes, and the unknowns of each leaf, which only its
// processes hold, are ordered jointly by METIS's nested dissection on its first process.
// The unknowns of a node follow those of its subtrees; the unknowns with no true DOF (extra
// unknowns bordering the system) follow those of the tree, and the last ones given (the
// Schur variables of a partial factorization) follow all.
//
struct NestedDissectionOrder
{
  // The position of each global row in the pivot order (1-based) on rank 0, as MUMPS's
  // PERM_IN (empty on the other processes).
  std::vector<int> perm;
  // The tree: the parent of each node (-1 at the root), its depth and its number of rows,
  // the node of each local row (-1 for an unknown with no true DOF or a last one), and the
  // leaf of each process (replicated).
  std::vector<int> parent, depth, node, leaf;
  std::vector<long long> size;
  // The position of each local row of a leaf in METIS's order of the leaf's rows (0-based;
  // -1 for the other rows).
  std::vector<int> leaf_pos;
};

// From the lower-triangle COO entries of the n_loc local rows (1-based global indices), the
// local true DOF of each local row (-1 for an extra unknown), the prolongation P of the
// true DOFs (whose pattern tells the processes each true DOF belongs to), last, the global
// (0-based) rows to order last, in their order (replicated), and leaf_rows: a leaf of
// several processes holds at most leaf_rows rows (0: leaves of one process). With groups, a
// key for each local row, the rows of a key are one vertex of their leaf's graph, weighted
// by their number, and ordered consecutively: those of a mesh entity's unknowns, whose
// couplings are the same (see TrueDofEntities), so that the graph shrinks with the order.
// Collective.
NestedDissectionOrder
NestedDissection(MPI_Comm comm, int n_loc, const std::vector<int> &irn,
                 const std::vector<int> &jcn, const std::vector<int> &rows,
                 const mfem::HypreParMatrix &P, const std::vector<HYPRE_BigInt> &last,
                 long long leaf_rows = 0, const std::vector<long long> &groups = {});

// The mesh entity (edge, face or element) among whose interior unknowns each local true DOF
// of a space is, as a key unique over the processes (a process holds every true DOF of an
// entity whose true DOFs it holds any of), and for one of none, a key of its own.
std::vector<long long> TrueDofEntities(const mfem::ParFiniteElementSpace &fes);

}  // namespace palace

#endif  // PALACE_LINALG_NESTED_DISSECTION_HPP
