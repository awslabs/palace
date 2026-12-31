// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_STRUMPACK_HPP
#define PALACE_LINALG_STRUMPACK_HPP

#include <string>
#include <mfem.hpp>

#if defined(MFEM_USE_STRUMPACK)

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

// Set the strategy of the PT-Scotch ordering, the default ordering of the coarse solvers:
// nested dissection with multilevel separators, in the distributed graph and in the graph
// of every process, for smaller factors on unstructured meshes than with the strategy of
// STRUMPACK. As for the shared permutation, this does nothing with a STRUMPACK which lacks
// the option.
template <typename ScalarType>
inline void SetStrumpackPTScotchStrategy(strumpack::SPOptions<ScalarType> &opts)
{
  if constexpr (requires { opts.set_ptscotch_strategy(""); })
  {
    // Separators of a graph on one process.
    const std::string sep = "m{vert=120,low=h{pass=10},"
                            "asc=b{width=3,bnd=f{bal=0.2},org=h{pass=10}f{bal=0.2}}}";
    opts.set_ptscotch_strategy(
        "n{ole=s,ose=s,osq=n{ole=s,ose=s,sep=" + sep +
        "},sep=m{asc=b{width=3,strat=q{strat=f{bal=0.2}}},low=q{strat=" + sep +
        "},vert=10000,dvert=10000,dlevl=0}}");
  }
}

// Make STRUMPACK map the subtrees of its elimination tree to the processes in proportion to
// the size of their factors instead of the operations of their factorization (its default).
// A triangular solve costs the factor size, not the factorization operations: the default
// can leave one process a subtree with many times the average factor size, and every solve
// then waits for that process. Palace sets this in its coarse solvers (StrumpackSolver and
// StrumpackComplexSolver), where a factorization serves many solves.
// In that mapping each front also counts as 1000 factor entries. The time of a front in a
// solve does not go to zero with its size, so a subtree of very many small fronts takes
// more time than its factor size accounts for and is otherwise left to one process.
// Thousands of small connected components of the matrix graph make such a subtree, for
// example the interiors of small closed surfaces with an essential boundary condition when
// the eliminated unknowns are not in the matrix. On a matrix with 1,810 components of about
// 38 rows, a front of this subtree took the solve time of about 330 factor entries; with a
// cost of 1000 the subtree is spread over several processes, none of which is the last to
// finish. The cost is a STRUMPACK option from a patch in the STRUMPACK builds of Palace: as
// for the shared permutation, this part does nothing with a STRUMPACK which lacks it.
template <typename ScalarType>
inline void SetStrumpackFactorSizeMapping(strumpack::SPOptions<ScalarType> &opts)
{
  opts.set_proportional_mapping(strumpack::ProportionalMapping::FACTOR_MEMORY);
  constexpr double front_cost = 1000.0;
  if constexpr (requires { opts.set_proportional_mapping_front_cost(front_cost); })
  {
    opts.set_proportional_mapping_front_cost(front_cost);
  }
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
