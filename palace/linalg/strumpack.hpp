// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_STRUMPACK_HPP
#define PALACE_LINALG_STRUMPACK_HPP

#include <mfem.hpp>

#if defined(MFEM_USE_STRUMPACK)

#include <cstdlib>
#include "linalg/operator.hpp"
#include "utils/iodata.hpp"

namespace palace
{

// Set the compression options of STRUMPACK, for the real-valued solvers and for the solver
// in complex arithmetic (StrumpackComplexSolver).
template <typename ScalarType>
void ConfigureStrumpackCompression(strumpack::SPOptions<ScalarType> &opts,
                                   SparseCompression compression, double lr_tol,
                                   int butterfly_l, int lossy_prec);

// LAB (pts-lab3), not for a pull request: a "STRUMPACKButterflyLevels" of 1000 or more
// carries lab switches in its thousands; the rest is the number of butterfly levels, which
// this returns. The thousands are a sum of the values below. Each sets environment
// variables of the STRUMPACK lab patch (strumpack_lab_switches.diff) on every process of
// the solver, before its first ordering; they stay set for the run. One log line per solver
// object names the switches which act. Below 1000 nothing is set and nothing is printed.
// The ordering switches 4 to 1024 are for "ColumnOrdering": "PTScotch" (64 and 1024 also
// reach the tree-parallel METIS ordering); none changes the other orderings.
//      1  statistics lines "#PTS1 ND" (wall time of the steps of an ordering) and
//         "#PTS1 TREE" (hash of the permutation, leaves, separators per level), and
//         "#PTS1 KEEP" with 64
//      2  statistics lines "#LAB4", "#LAB4T", "#LAB4P" (as in the pts-lab2 build)
//      4  the permutation is gathered on one process and stored once per node, instead of
//         on every process
//      8  the rows of the distributed separators are numbered in the mixed order of the
//         tree-parallel METIS ordering
//     16  hybrid: PT-Scotch computes the top of the separator tree only, on the smallest
//         power of two of processes which leaves at most 700,000 rows per subgraph (or on
//         the number of processes which 256, 512 or 768 select); the processes of each
//         group then split their subgraph with the recursion of the tree-parallel METIS
//         ordering
//     32  with 16: at most 40,000 rows per subgraph instead of 700,000 (PT-Scotch on more
//         processes, a recursion of fewer levels below it)
//     64  the subtrees of the distributed separator tree are exchanged so that more rows
//         stay on their side of the processes
//    128  imbalance tolerance of the PT-Scotch separators 10% instead of 20%
//    256  PT-Scotch on at most 512 processes instead of at most 256
//    512  PT-Scotch on at most 1024 processes
//    768  (256 + 512) PT-Scotch on all processes
//   1024  balanced separators with every leaf on one process: imbalance tolerance of the
//         PT-Scotch separators 5% (also with 128) and of the METIS separators of the
//         hybrid 5%, and every leaf of the distributed tree stays on one process when the
//         tree has one leaf per process
// (pts-lab4) The setup changes of strumpack_setup_changes.diff, which act with every
// ordering of the distributed solver and are read by STRUMPACK once per process:
//   2048  with the permutation stored once per node (with "PTScotch": together with 4), the
//         orderings of the subgraphs of the processes go to the first process of every
//         node in chunks
//   4096  a process is sent only its own fronts of a leaf of the distributed tree
//   8192  the sends of the process mapping are not waited for
//  16384  BLACS contexts of a distributed front on demand
//  32768  statistics lines "#SETUP MAP", "#SETUP LEAF" (also printed with 2048 to 16384)
// Example: 14001 is 2 + 4 + 8 with one butterfly level.
int ConfigureStrumpackLabSwitches(int butterfly_l);

// LAB (pts-lab4), not for a pull request: the same for a second key. A
// "STRUMPACKLossyPrecision" of 1000 or more carries lab switches in its thousands; the rest
// is the precision, which this returns (16016 is the value 16 with the default precision).
// The thousands are a sum of the values below; a value which is not in the list is an
// error. The environment variables are set on every process of the solver before its first
// ordering and stay set for the run, so they reach every STRUMPACK solver object of the
// run; STRUMPACK reads them once per process (the mapping limit and the three switches of
// the proportional mapping: at every symbolic factorization). One log line per solver
// object names the switches which act.
//      1  STRUMPACK_MTB_ISOLATED=1: the tree-parallel METIS ordering ("Default") takes the
//         rows without off-diagonal entries out of the graph and deals them evenly to the
//         leaves of the distributed tree (strumpack_metis_tree_isolated_lab.diff)
//      2  STRUMPACK_ISO_FRONTS=8: the rows without off-diagonal entries get fronts of their
//         own of at most 8 rows, spread below the leaves of the separator tree, for
//         "METIS", for the leaves of "PTScotch" and, together with 1, for the leaves of
//         "Default" (strumpack_isolated_rows_lab.diff)
//      4  STRUMPACK_ISO_FRONTS=1: the same with one front per row, which adds no entry to
//         the factors (2 and 4 exclude each other)
//      8  STRUMPACK_SOLVE_PROF=1: lines "#SOLVE ..." with a profile of the distributed
//         solves (strumpack_solve_profile.diff)
//     16  the selective inversion of the coarse solvers is flipped: on for a driven
//     problem,
//         off for the others (see GetStrumpackLabSelectiveInversion); no variable
//     32  STRUMPACK_MAPPING_SEQ_LIMIT=1: the proportional mapping limits the work of the
//         subtree of one process to the smallest possible value
//         (strumpack_mapping_rule.diff)
//     64  STRUMPACK_MAPPING_SEQ_LIMIT=1.15: the same limit relaxed by 15% (32 and 64
//         exclude each other)
//    128  (pts-lab5) the sparse direct solvers which ConfigurePreconditionerSolver builds
//         (SuperLU_DIST, STRUMPACK, MUMPS; real and complex arithmetic) are not given the
//         eliminated essential unknowns of their operator (see FreeDofSolver); no variable
//    256  STRUMPACK_SOLVE_GEMV=1: matrix-vector instead of matrix-matrix products for the
//         update products of the distributed fronts with inverted factors, in solves with
//         one right-hand side column: the complex arithmetic solver (the real-valued
//         coarse solver of a complex system solves with two columns, where this does not
//         act) (strumpack_solve_fixes.diff)
//    512  STRUMPACK_SOLVE_KEEP=1: the work arrays of the part of a solve which one process
//         does alone are kept from one solve to the next (strumpack_solve_fixes.diff)
// (pts-lab5) The remedies for a matrix with many small connected components, and the
// solve kernels:
//   1024  STRUMPACK_FOREST=1: the small connected components of the matrix (at most 1/1024
//         of the rows of the largest one) get separator trees of their own, hung below the
//         leaves of the separator tree of the other rows and spread evenly, for "METIS" and
//         for the leaves of "PTScotch"; no entry is added to the factors
//         (strumpack_forest_lab.diff)
//   2048  STRUMPACK_PM_FRONT_COST=1000: with the mapping by factor size every front counts
//         1000 factor entries more in the work of its subtree, so that a subtree of very
//         many small fronts gets more processes (strumpack_solve_balance_lab.diff)
//   4096  STRUMPACK_PM_FRONT_COST=4000: the same with 4000 entries (2048 and 4096 exclude
//         each other)
//   8192  STRUMPACK_PM_MINMAX=1: the processes of a front are split between its two
//         subtrees so that the larger work per process is smallest, instead of rounding
//         the proportional share (strumpack_solve_balance_lab.diff)
//  16384  STRUMPACK_PM_DP=16: a front with at most 16 processes takes the split which
//         minimizes the largest work of a process below it
//         (strumpack_solve_balance_lab.diff)
//  32768  STRUMPACK_SOLVE_KERNELS=1: the solve step of a sequential dense front with 2 to 4
//         right-hand side columns (the real-valued coarse solver of a complex system solves
//         with two) uses plain loops over the factor instead of the level 3 BLAS routines
//         (strumpack_solve_kernels_lab.diff)
// The profile (8) covers the solves of an elimination tree which have
// as many right-hand side columns as its first solve
// (strumpack_solve_profile_columns.diff). The statistics lines "#LAB4I", "#LAB6", "#LAB4Z",
// "#LAB4C" and "#LAB4F" of the new patches come with the value 2 of
// "STRUMPACKButterflyLevels". Example: 1160016 is 8 + 128 + 1024 with the default
// precision.
int ConfigureStrumpackLabSwitchesSecondKey(int lossy_prec);

// LAB (pts-lab4), not for a pull request: the selective inversion setting of a coarse
// solver, which is the setting Palace derives from the problem type unless the thousands of
// "STRUMPACKLossyPrecision" have the value 16, which flips it (with one log line). Only for
// the coarse solvers of ConfigurePreconditionerSolver: the mode eigenvalue solver, the
// solver of the PML regions and the mixed precision solver never invert.
bool GetStrumpackLabSelectiveInversion(bool selective_inversion, int lossy_prec);

// Prepare the PT-Scotch column ordering of STRUMPACK, which calls PT-Scotch without a
// Scotch context: a Scotch built with threads would then start, and pin, one thread per
// core in every process, and the orderings could change from run to run. Scotch reads both
// settings from the environment when an ordering starts. Unless the user has set them, ask
// for one thread per process and for deterministic orderings.
inline void ConfigureStrumpackPTScotch()
{
  setenv("SCOTCH_PTHREAD_NUMBER", "1", 0);
  setenv("SCOTCH_DETERMINISTIC", "1", 0);
}

// LAB (pts-lab2), not for a pull request: three column orderings of the STRUMPACK coarse
// solvers (the real-valued StrumpackSolver and StrumpackComplexSolver) can be compared from
// the configuration. "ColumnOrdering" omitted or "Default": the tree-parallel METIS nested
// dissection (ReorderingStrategy::METIS_TREE of strumpack_metis_tree.diff), where one
// process computes the top separators and the processes then order different parts of the
// graph at the same time. "METIS": METIS on one process (the default of main). "PTScotch":
// the PT-Scotch ordering as changed by the PT-Scotch separator ordering patch
// (strumpack_ptscotch_ordering.diff), where PT-Scotch computes the distributed separators
// and METIS orders the leaves. The mixed precision solver keeps the ordering of main for
// every value.
constexpr strumpack::ReorderingStrategy GetStrumpackCoarseDefaultReordering()
{
  return strumpack::ReorderingStrategy::METIS_TREE;
}

// LAB (pts-lab2): the ordering to pass to a StrumpackSolver or StrumpackComplexSolver which
// must keep the ordering of main for "Default", METIS on one process (the solvers of the
// mode eigenvalue problems and of the PML regions).
inline SymbolicFactorization GetStrumpackMainReordering(SymbolicFactorization reorder)
{
  return (reorder == SymbolicFactorization::DEFAULT) ? SymbolicFactorization::METIS
                                                     : reorder;
}

// Enable the STRUMPACK option which stores the fill-reducing permutation of the distributed
// solver and its inverse (two integers per matrix row) once per node, in an MPI shared
// memory window, instead of on every process. Palace enables it in all its STRUMPACK
// solvers, in real and in complex arithmetic. STRUMPACK does this after a sequential
// ordering (not ParMETIS or PT-Scotch) without compression, and falls back to a copy per
// process, with a warning, if the window cannot be allocated (with Open MPI,
// OMPI_MCA_osc=^sm,ucx makes every process keep its copy). The option is a patch in the
// STRUMPACK builds of Palace (superbuild and Spack package), and STRUMPACK defines no macro
// for it: this does nothing with a STRUMPACK which lacks it.
template <typename ScalarType>
inline void EnableStrumpackSharedPermutation(strumpack::SPOptions<ScalarType> &opts)
{
  if constexpr (requires { opts.enable_shared_permutation(); })
  {
    opts.enable_shared_permutation();
  }
}

// Make STRUMPACK map the subtrees of its elimination tree to the processes in proportion to
// the size of their factors instead of the operations of their factorization (its default).
// A triangular solve costs the factor size, not the factorization operations: the default
// can leave one process a subtree with many times the average factor size, and every solve
// then waits for that process. Palace sets this in its coarse solvers (StrumpackSolver and
// StrumpackComplexSolver), where a factorization serves many solves.
template <typename ScalarType>
inline void SetStrumpackFactorSizeMapping(strumpack::SPOptions<ScalarType> &opts)
{
  opts.set_proportional_mapping(strumpack::ProportionalMapping::FACTOR_MEMORY);
}

// Enable the STRUMPACK option which replaces the triangular factors of the fronts
// distributed over several processes by their inverses after each factorization (selective
// inversion). The solves with these fronts then use matrix products, which need a constant
// number of messages, instead of distributed triangular solves: each solve gets faster on
// many processes, and each factorization slower. STRUMPACK inverts a triangular factor T of
// a front only if its condition number || |T⁻¹| |T| ||_∞ is at most a limit, as a solve
// with the inverted factor can lose backward accuracy up to about that factor, and keeps
// the triangular solve with a factor above the limit. The two factors of a front are
// decided separately. Palace sets the limit to 1e8 instead of the STRUMPACK default of 1e3:
// on the eigenmode problems this was measured on, 1e8 inverts both factors of every front
// where 1e3 rejects a factor of the largest ones, where most of the solve time is spent,
// and on a nearly singular low-frequency driven problem the results were accurate to 2e-7
// with limits of 1e8 and 1e10 and wrong with 1e12. The fronts compressed as BLR, HSS or
// HODLR matrices are other classes and are not changed. A front stored with ZFP is a dense
// distributed front, which STRUMPACK compresses after its factorization: STRUMPACK does not
// invert such a front, with lossless or lossy compression, and keeps its triangular solves.
// STRUMPACK ignores the option when built with SLATE. As for the shared permutation, this
// does nothing with a STRUMPACK which lacks the option.
// Only the coarse solvers ask for it (see ConfigurePreconditionerSolver): the mode
// eigenvalue solver showed no gain where it was measured, the direct solve of the PML
// regions was not measured, and the single precision inverses of the mixed precision
// solver would not be accurate enough with this limit.
template <typename ScalarType>
inline void EnableStrumpackSelectiveInversion(strumpack::SPOptions<ScalarType> &opts)
{
  constexpr double max_cond = 1.0e8;
  if constexpr (requires {
                  opts.enable_selective_inversion();
                  opts.set_selective_inversion_max_cond(max_cond);
                })
  {
    opts.enable_selective_inversion();
    opts.set_selective_inversion_max_cond(max_cond);
  }
}

//
// A wrapper for the STRUMPACK direct solver package.
//
template <typename StrumpackSolverType>
class StrumpackSolverBase : public StrumpackSolverType
{
private:
  MPI_Comm comm;

public:
  StrumpackSolverBase(MPI_Comm comm, SymbolicFactorization reorder,
                      SparseCompression compression, double lr_tol, int butterfly_l,
                      int lossy_prec, bool reorder_reuse, int print,
                      bool factor_size_mapping = true, bool selective_inversion = false);

  StrumpackSolverBase(const IoData &iodata, MPI_Comm comm, int print)
    : StrumpackSolverBase(comm, iodata.solver.linear.sym_factorization,
                          iodata.solver.linear.strumpack_compression_type,
                          iodata.solver.linear.strumpack_lr_tol,
                          iodata.solver.linear.strumpack_butterfly_l,
                          iodata.solver.linear.strumpack_lossy_precision,
                          iodata.solver.linear.reorder_reuse, print)
  {
  }

  void SetOperator(const Operator &op) override;

  void SetReorderReuse(bool reorder_reuse);
};

using StrumpackSolver = StrumpackSolverBase<mfem::STRUMPACKSolver>;

using StrumpackMixedPrecisionSolver =
    StrumpackSolverBase<mfem::STRUMPACKMixedPrecisionSolver>;

}  // namespace palace

#endif

#endif  // PALACE_LINALG_STRUMPACK_HPP
