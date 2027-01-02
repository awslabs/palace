// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_SOLVER_HPP
#define PALACE_LINALG_SOLVER_HPP

#include <limits>
#include <type_traits>
#include <mfem.hpp>
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace palace
{

// Tolerance of Solver.Linear.DropSmallEntries: the entries of a matrix row which are
// smaller in magnitude than this tolerance times the 2-norm of the row are dropped, except
// on the diagonal (the rule of mfem::HypreParMatrix::DropSmallEntries). Used by
// MfemWrapperSolver, and by the sparse direct solvers in complex arithmetic (see
// ComplexLocalCSR).
inline constexpr double drop_small_entries_tol =
    std::numeric_limits<double>::epsilon() * std::numeric_limits<double>::epsilon();

//
// The base Solver<OperType> class is a templated version of mfem::Solver for operation with
// real- or complex-valued operators.
//

// Abstract base class for real-valued or complex-valued solvers.
template <OperatorType OperType>
class Solver : public OperType
{
protected:
  using VecType =
      std::conditional_t<std::is_same_v<OperType, ComplexOperator>, ComplexVector, Vector>;

  // Whether or not to use the second argument of Mult() as an initial guess.
  bool initial_guess;

public:
  Solver(bool initial_guess = false) : OperType(), initial_guess(initial_guess) {}
  virtual ~Solver() = default;

  // Configure whether or not to use an initial guess when applying the solver.
  virtual void SetInitialGuess(bool guess) { initial_guess = guess; }
  bool GetInitialGuess() const { return initial_guess; }

  // Set the operator associated with the solver, or update it if called repeatedly.
  virtual void SetOperator(const OperType &op) = 0;

  // Apply the solver for the transpose problem.
  void MultTranspose(const VecType &x, VecType &y) const override
  {
    MFEM_ABORT("MultTranspose() is not implemented for base class Solver<OperType>!");
  }

  // Apply the solver with a preallocated temporary storage vector.
  virtual void Mult2(const VecType &x, VecType &y, VecType &r) const
  {
    MFEM_ABORT("Mult2() with temporary storage vector is not implemented for base class "
               "Solver<OperType>!");
  }

  // Apply the solver for the transpose problem with a preallocated temporary storage
  //  vector.
  virtual void MultTranspose2(const VecType &x, VecType &y, VecType &r) const
  {
    MFEM_ABORT("MultTranspose2() with temporary storage vector is not implemented for base "
               "class Solver<OperType>!");
  }
};

// This solver wraps a real-valued mfem::Solver for application to complex-valued problems
// as a preconditioner inside of a Solver<OperType> or for assembling the matrix-free
// preconditioner operator as an mfem::HypreParMatrix.
template <OperatorType OperType>
class MfemWrapperSolver : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

private:
  // The actual mfem::Solver.
  std::unique_ptr<mfem::Solver> pc;

  // System matrix A in parallel assembled form.
  std::unique_ptr<mfem::HypreParMatrix> A;

  // Whether or not to save the parallel assembled matrix after calling
  // mfem::Solver::SetOperator (some solvers copy their input).
  bool save_assembled;

  // Whether to use the exact complex-valued system matrix or the real-valued
  // approximation A = Ar + Ai.
  bool complex_matrix = true;

  // Whether the solver is applied to the real-valued block form of a complex-valued system
  // matrix, of twice the size of the vectors: assembled by SetOperator, or by the caller.
  bool block_form = false;

  // Whether the real part of the next operator given to SetOperator is the block form,
  // assembled by the caller.
  bool caller_block_form = false;

  // Whether to drop small entries (< ε) in the sparse system matrix.
  bool drop_small_entries = true;

  // Whether to reuse the column reordering of previous factorizations.
  bool reorder_reuse = true;

  // Number of small entries dropped by the most recent DropSmallEntries() call.
  int num_dropped_entries = 0;

  // Drop small entries.
  void DropSmallEntries();

public:
  MfemWrapperSolver(std::unique_ptr<mfem::Solver> &&pc, bool save_assembled = true,
                    bool complex_matrix = true, bool drop_small_entries = true,
                    bool reorder_reuse = true)
    : Solver<OperType>(pc->iterative_mode), pc(std::move(pc)),
      save_assembled(save_assembled), complex_matrix(complex_matrix),
      drop_small_entries(drop_small_entries), reorder_reuse(reorder_reuse)
  {
  }

  // Access the underlying solver.
  const mfem::Solver &GetSolver() const { return *pc; }

  // Configure whether or not to save the assembled operator.
  void SetSaveAssembled(bool save) { save_assembled = save; }

  // Configure whether or not to drop small entries in the system matrix.
  void SetDropSmallEntries(bool drop) { drop_small_entries = drop; }

  // Configure whether or not to use the exact complex-valued system matrix
  // or the real-valued approximation.
  void SetComplexMatrix(bool use_complex) { complex_matrix = use_complex; }

  // Configure whether the operator given to SetOperator is the real-valued block form
  // [Ar, Ai; Ai, -Ar] of a complex-valued matrix, assembled by the caller as its real part.
  void SetCallerBlockForm(bool block) { caller_block_form = block; }

  void SetInitialGuess(bool guess) override
  {
    Solver<OperType>::SetInitialGuess(guess);
    pc->iterative_mode = guess;
  }

  void SetOperator(const OperType &op) override;

  void Mult(const VecType &x, VecType &y) const override;

  // Apply the wrapped solver to several right-hand sides in one call (mfem::Solver's
  // ArrayMult: a sparse direct solver solves them together). Real-valued form only.
  void MultArray(const mfem::Array<const Vector *> &X, mfem::Array<Vector *> &Y) const;
};

}  // namespace palace

#endif  // PALACE_LINALG_SOLVER_HPP
