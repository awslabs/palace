// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_SCHUR_FACTORY_HPP
#define PALACE_LINALG_SCHUR_FACTORY_HPP

#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "linalg/nesteddissection.hpp"
#include "linalg/schursolver.hpp"
#include "utils/labels.hpp"

namespace palace
{

class BlockCyclicGrid;

// The block low-rank (BLR) tolerance of MUMPS's factorizations of a region, at round-off:
// faster than full rank at no loss of accuracy. An environment is factored at full rank:
// BLR would save little of its factors, and its clustering takes memory on every process
// in proportion to the whole matrix.
inline constexpr double kBlrTol = 1.0e-14;

// The factorizations for a Schur complement: the condensation of an environment onto its
// interface, and the Schur complement of a region, which RegionSolver adds S_E to.
enum class SchurKind
{
  ENVIRONMENT,
  REGION
};

// The largest Schur complement of a region, and the fewest processes, for which STRUMPACK
// gives it by default (see SchurSolverFor).
inline constexpr HYPRE_BigInt kRegionStrumpackSchur = 10000;
inline constexpr int kRegionStrumpackProcs = 32;

// The sparse direct solver of a factorization for a Schur complement: the one requested if
// Palace is built with it (STRUMPACK, MUMPS or SuperLU_DIST), else the first it is built
// with of MUMPS, STRUMPACK and SuperLU_DIST. The Schur complement of a region of at most
// kRegionStrumpackSchur variables on num_procs >= kRegionStrumpackProcs processes takes
// STRUMPACK first, with its Schur complement interface: STRUMPACK gathers it on one
// process, and MUMPS distributes it but with a workspace of a few tenths of a GB on each
// process, which from about 30 processes outweighs it. On fewer, MUMPS is faster and
// smaller.
LinearSolver SchurSolverFor(LinearSolver requested, SchurKind kind,
                            HYPRE_BigInt n_schur = 0, int num_procs = 0);

// The name of a sparse direct solver, and of its factorization for a Schur complement:
// partial (MUMPS's, or STRUMPACK's with its Schur complement interface), or with one solve
// per Schur variable.
const char *DirectSolverName(LinearSolver type);
std::string SchurFactorizationName(LinearSolver type);

// The options of a factorization for its Schur complement (see MakeSchurFactorization).
struct SchurOptions
{
  // The sparse direct solver (see SchurSolverFor) and the ordering of its analysis.
  LinearSolver type = LinearSolver::DEFAULT;
  SymbolicFactorization ordering = SymbolicFactorization::DEFAULT;

  // spd: positive definite, factored without numerical pivoting (see MumpsSchurSolverT);
  // refactor: factored again with new values.
  bool spd = false, refactor = false;

  // The factors kept for the solves (SolveInternal, Condense, Reduce and Expand). Without,
  // only the Schur complement is used: MUMPS and the hierarchical condensation discard the
  // factors during the factorization (the other solvers keep theirs).
  bool keep = true;

  // The compression's tolerance (0: full rank): MUMPS's block low-rank tolerance (kBlrTol
  // for a region), or the hierarchical condensation's (see HierarchicalSchurSolverT).
  double compression_tol = 0.0;

  // The grid on which MUMPS distributes the Schur complement (see ReleaseSchurBlocks).
  const BlockCyclicGrid *grid = nullptr;

  // With MUMPS, the rows ordered by a parallel nested dissection of their partition over
  // the processes (see NestedDissection), or with hierarchical condensed over its tree (see
  // HierarchicalSchurSolverT): rows of the true DOFs of space, in leaves of at most
  // leaf_rows rows (0: for the hierarchical condensation, about 3 million elements of the
  // attributes on at most about 128 processes, see Dissect; otherwise
  // kNestedDissectionLeafRows).
  bool nested_dissection = false, hierarchical = false;
  const mfem::ParFiniteElementSpace *space = nullptr;
  std::vector<int> attributes;
  long long leaf_rows = 0;

  // The nested dissection, made by the first factorization that is given it, and used again
  // by the next ones, of the same rows, pattern and options (none: each makes its own).
  std::shared_ptr<NestedDissectionOrder> order;

  // The true DOF of space of each local row (-1 for none), if not the row's in the vectors
  // of the solves, as for a space broken from space: the versions of a DOF take its place
  // in the nested dissection.
  std::vector<int> space_rows;

  // The last rows, which border the system: Schur variables in the root's separator of the
  // hierarchical condensation, last among them with compression (their tiles kept dense).
  int border = 0;
};

// The name of the factorization of the options (that of their solver, or the hierarchical
// condensation's).
std::string SchurFactorizationName(const SchurOptions &options);

// The factorization for its Schur complement of a symmetric matrix (real, or complex
// symmetric) from its lower-triangle COO entries (n_loc local rows of n_glob, in rank
// order), the global rows of the Schur variables, and rows, the local index of each local
// row in the vectors of the solves (-1 for a row of none; with a nested dissection, the
// local true DOF of the space), as the constructors of MumpsSchurSolverT and
// DirectSchurSolverT take them, by the options. Collective.
template <typename T>
std::unique_ptr<SchurFactorization<T>>
MakeSchurFactorization(MPI_Comm comm, HYPRE_BigInt n_glob, int n_loc,
                       typename SchurFactorization<T>::Coo &&coo,
                       const std::vector<HYPRE_BigInt> &schur_vars, std::vector<int> rows,
                       const SchurOptions &options);

}  // namespace palace

#endif  // PALACE_LINALG_SCHUR_FACTORY_HPP
