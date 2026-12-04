// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_STRUMPACK_HPP
#define PALACE_LINALG_STRUMPACK_HPP

#include <mfem.hpp>

#if defined(MFEM_USE_STRUMPACK)

#include <memory>
#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"
#include "utils/iodata.hpp"

namespace palace
{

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

public:
  StrumpackSolverBase(MPI_Comm comm, SymbolicFactorization reorder,
                      SparseCompression compression, double lr_tol, int butterfly_l,
                      int lossy_prec, bool reorder_reuse, bool selective_inversion,
                      int print);

  StrumpackSolverBase(const IoData &iodata, MPI_Comm comm, int print)
    : StrumpackSolverBase(comm, iodata.solver.linear.sym_factorization,
                          iodata.solver.linear.strumpack_compression_type,
                          iodata.solver.linear.strumpack_lr_tol,
                          iodata.solver.linear.strumpack_butterfly_l,
                          iodata.solver.linear.strumpack_lossy_precision,
                          iodata.solver.linear.reorder_reuse,
                          iodata.solver.linear.strumpack_selective_inversion > 0, print)
  {
  }

  void SetOperator(const Operator &op) override;

  void SetReorderReuse(bool reorder_reuse);

  // The STRUMPACK solver object (see StrumpackComplexSolver::SetOperator).
  auto *GetSolver() { return this->solver_; }
};

using StrumpackSolver = StrumpackSolverBase<mfem::STRUMPACKSolver>;

using StrumpackMixedPrecisionSolver =
    StrumpackSolverBase<mfem::STRUMPACKMixedPrecisionSolver>;

//
// Sparse direct solver for the complex-valued matrix Ar + i Ai with STRUMPACK's distributed
// solver in complex arithmetic: half the unknowns of the equivalent real-valued 2 x 2 block
// form and one complex-valued right-hand side per solve.
//
class StrumpackComplexSolver : public ComplexMatrixSolver
{
private:
  struct Impl;
  std::unique_ptr<Impl> impl;
  MPI_Comm comm;
  bool default_reorder, reorder_reuse;

public:
  StrumpackComplexSolver(MPI_Comm comm, SymbolicFactorization reorder, bool reorder_reuse,
                         bool selective_inversion, int print);
  ~StrumpackComplexSolver() override;

  void SetOperator(const mfem::HypreParMatrix *Ar, const mfem::HypreParMatrix *Ai,
                   mfem::Solver *real_solver = nullptr) override;

  void Mult(const ComplexVector &x, ComplexVector &y) const override;
};

}  // namespace palace

#endif

#endif  // PALACE_LINALG_STRUMPACK_HPP
