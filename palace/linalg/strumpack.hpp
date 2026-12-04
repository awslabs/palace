// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_STRUMPACK_HPP
#define PALACE_LINALG_STRUMPACK_HPP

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
// many processes, and each factorization slower. STRUMPACK inverts the factors T of a front
// only if their condition number || |T⁻¹| |T| ||_∞ is at most a limit, as a solve with the
// inverted factors can lose backward accuracy up to about that factor, and keeps the
// triangular solves in the other fronts. Palace sets the limit to 1e8 instead of the
// STRUMPACK default of 1e3: on the eigenmode problems this was measured on, 1e8 inverts
// every front where 1e3 keeps the triangular solves in the largest ones, where most of the
// solve time is spent, and on a nearly singular low-frequency driven problem the results
// were accurate to 2e-7 with limits of 1e8 and 1e10 and wrong with 1e12. The fronts
// compressed as BLR, HSS or HODLR matrices are other classes and are not changed. A front
// stored with ZFP is a dense distributed front, which STRUMPACK compresses after the
// inversion: with lossy ZFP compression the option is not enabled, and the triangular
// solves are kept. STRUMPACK ignores the option when built with SLATE. As for the shared
// permutation, this does nothing with a STRUMPACK which lacks the option.
// Only the coarse solvers ask for it (see ConfigurePreconditionerSolver): the mode
// eigenvalue solver showed no gain where it was measured, the direct solve of the PML
// regions was not measured, and the single precision inverses of the mixed precision
// solver would not be accurate enough with this limit.
template <typename ScalarType>
inline void EnableStrumpackSelectiveInversion(strumpack::SPOptions<ScalarType> &opts)
{
  // Not with lossy ZFP compression: the fronts would store their compressed inverses, whose
  // error grows with the condition number of the front.
  if (opts.compression() == strumpack::CompressionType::LOSSY ||
      opts.compression() == strumpack::CompressionType::ZFP_BLR_HODLR)
  {
    return;
  }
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

// Whether this build's STRUMPACK factors the dense fronts of a symmetric positive definite
// matrix by Cholesky on the CPU (SPOptions::enable_symmetric and
// enable_positive_definite): the fronts store the factor L once and solve with L and L^H,
// and a front whose pivot block is not positive definite is factored by LU. This is a
// patch in the STRUMPACK builds of Palace (superbuild and Spack package) which adds
// SparseSolverBase::Cholesky_fronts; a GPU or SLATE build of STRUMPACK keeps its LU fronts
// on the CPU.
template <typename SolverType = strumpack::SparseSolverBase<double, int>>
constexpr bool StrumpackHasCholeskyFronts()
{
#if defined(STRUMPACK_USE_CUDA) || defined(STRUMPACK_USE_HIP) || \
    defined(STRUMPACK_USE_SYCL) || defined(STRUMPACK_USE_SLATE_SCALAPACK)
  return false;
#else
  return requires(const SolverType &solver, std::size_t &n) {
    solver.Cholesky_fronts(n, n);
  };
#endif
}

//
// A wrapper for the STRUMPACK direct solver package.
//
template <typename StrumpackSolverType>
class StrumpackSolverBase : public StrumpackSolverType
{
private:
  MPI_Comm comm;

  // Whether the column ordering is the default one, chosen from the matrix size.
  bool default_reorder;

  // Cholesky factorization of the dense fronts (see StrumpackHasCholeskyFronts), whether
  // the fronts of a new factorization are yet to be counted after the next solve, and the
  // print level, at which the count is also said when no front fell back to LU.
  bool cholesky;
  mutable bool count_cholesky_fronts = false;
  int print;

  void CountCholeskyFronts() const;

public:
  StrumpackSolverBase(MPI_Comm comm, SymbolicFactorization reorder,
                      SparseCompression compression, double lr_tol, int butterfly_l,
                      int lossy_prec, bool reorder_reuse, int print,
                      bool factor_size_mapping = true, bool selective_inversion = false,
                      bool cholesky = false);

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

  void Mult(const Vector &x, Vector &y) const override;

  void ArrayMult(const mfem::Array<const Vector *> &X,
                 mfem::Array<Vector *> &Y) const override;

  // The fronts of the last factorization made to factor by Cholesky (n) and those of them
  // factored by LU, as they were not positive definite (n_lu); both 0 without the Cholesky
  // fronts. Collective.
  void GetCholeskyFronts(std::size_t &n, std::size_t &n_lu) const;

  void SetReorderReuse(bool reorder_reuse);
};

using StrumpackSolver = StrumpackSolverBase<mfem::STRUMPACKSolver>;

using StrumpackMixedPrecisionSolver =
    StrumpackSolverBase<mfem::STRUMPACKMixedPrecisionSolver>;

}  // namespace palace

#endif

#endif  // PALACE_LINALG_STRUMPACK_HPP
