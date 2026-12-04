// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_SOLVER_HPP
#define PALACE_LINALG_SOLVER_HPP

#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "utils/perfprobes.hpp"
#include "utils/perfstats.hpp"
#include "utils/timer.hpp"

namespace palace
{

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

  // Whether the storage vector r of Mult2() and MultTranspose2() holds the residual
  // x - A y of the initial guess y on input and whether it is to hold the residual of the
  // result on output, and a pending correction of the initial guess (not owned, see
  // SetResidual()).
  bool residual_in = false, residual_out = false;
  const VecType *residual_pending = nullptr;

public:
  Solver(bool initial_guess = false) : OperType(), initial_guess(initial_guess) {}
  virtual ~Solver() = default;

  // Configure whether or not to use an initial guess when applying the solver.
  virtual void SetInitialGuess(bool guess) { initial_guess = guess; }

  // Whether Mult2() and MultTranspose2() take the residual of the initial guess and return
  // the residual of their result through the storage vector when asked to (see
  // SetResidual()). The returned residual is updated through the operator applications of
  // the solver, so it carries their rounding errors.
  virtual bool UpdatesResidual() const { return false; }

  // Configure the residual input (which implies an initial guess) and output of the next
  // calls to Mult2() and MultTranspose2(), for solvers which update their residual. A
  // pending correction z with a residual input r = x - A y is added to the initial guess
  // y by the solver, which accounts for it in the residual with its first application of
  // the operator.
  void SetResidual(bool in, bool out, const VecType *pending = nullptr)
  {
    residual_in = in;
    residual_out = out;
    residual_pending = in ? pending : nullptr;
  }

  // Set the operator associated with the solver, or update it if called repeatedly.
  virtual void SetOperator(const OperType &op) = 0;

  // Register inclusive performance tallies named under prefix, measured within the given
  // exclusive timer row. No-op by default.
  virtual void SetPerfTallies(const std::string &prefix, Timer::Index parent) {}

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

// Interface of a sparse direct solver for the complex-valued matrix Ar + i Ai (either part
// can be missing), factorized in complex arithmetic.
class ComplexMatrixSolver
{
public:
  virtual ~ComplexMatrixSolver() = default;
  // The solver of the real-valued matrix with the same sparsity pattern, if given, has
  // been set up before and is deleted after the call: its column ordering can be taken over.
  virtual void SetOperator(const mfem::HypreParMatrix *Ar, const mfem::HypreParMatrix *Ai,
                           mfem::Solver *real_solver = nullptr) = 0;
  virtual void Mult(const ComplexVector &x, ComplexVector &y) const = 0;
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

  // Solver for the complex-valued matrix in complex arithmetic, if any, used instead of
  // the wrapped solver for the equivalent real-valued 2 x 2 block matrix. Once it is in
  // use, the wrapped solver is deleted.
  std::unique_ptr<ComplexMatrixSolver> complex_pc;

  // Vector for the measurement of the real-valued solve, if the choice between the
  // real-valued approximation and the complex-valued matrix is measured, and whether the
  // next measurement is printed (see SetComplexMatrixMeasured()).
  Vector real_solve_probe;
  bool real_solve_error_print = true;

  // Whether to drop small entries (< ε) in the sparse system matrix.
  bool drop_small_entries = true;

  // Whether to reuse the column reordering of previous factorizations.
  bool reorder_reuse = true;

  // Number of small entries dropped by the most recent DropSmallEntries() call.
  int num_dropped_entries = 0;

  // Drop small entries.
  void DropSmallEntries();

  // Performance reporting: the first application after SetOperator (where lazy solvers
  // factorize or set up) is timed as Timer::KSP_COARSE_SETUP, later ones as apply_timer.
  // Solvers which factorize in SetOperator (MUMPS) time that as Timer::KSP_COARSE_SETUP.
  bool time_setup = false, eager_setup = false;
  Timer::Index apply_timer = Timer::NUM_TIMINGS;
  mutable bool setup_pending = false;
  int num_setups = 0;
  int perf_setups = -1, perf_refact, perf_applies, perf_rows, perf_rows_rank;

  // Call the wrapped solver's SetOperator, and count the setup.
  void SetInnerOperator(const mfem::HypreParMatrix &op);
  void CountSetup(int height);

  // Set up the solver for the complex-valued matrix Ar + i Ai: the wrapped solver for the
  // real-valued approximation Ar + Ai or for the 2 x 2 block form, or the complex-valued
  // solver. Returns the matrix of the wrapped solver, if it is kept.
  const mfem::HypreParMatrix *SetComplexMatrix(const mfem::HypreParMatrix *Ar,
                                               const mfem::HypreParMatrix *Ai);

  // Apply the wrapped solver (for complex-valued vectors, to the real and imaginary parts
  // or to the block form).
  void MultInner(const VecType &x, VecType &y) const;

  // Measure the error of the real-valued solve of the complex-valued operator (see
  // SetComplexMatrixMeasured()).
  std::vector<double> MeasureRealSolveError(const OperType &op, MPI_Comm comm);
  // Performance probes: memory of the factorization (SetOperator and the first Mult) for
  // direct solvers, hierarchy summary for hypre solvers, and the optional residual check of
  // the first solve after each setup (matrix not owned).
  std::string role;
  bool direct;
  mutable bool first_mult = false;
  mutable perf::MemoryProbe probe;
  const mfem::HypreParMatrix *A_check = nullptr;
  void BeginSetup();
  void EndSetup(const mfem::HypreParMatrix *Ac);
  void FinishSetup(const std::vector<std::pair<const Vector *, const Vector *>> &bx) const;

public:
  MfemWrapperSolver(std::unique_ptr<mfem::Solver> &&pc, bool save_assembled = true,
                    bool complex_matrix = true, bool drop_small_entries = true,
                    bool reorder_reuse = true)
    : Solver<OperType>(pc->iterative_mode), pc(std::move(pc)),
      save_assembled(save_assembled), complex_matrix(complex_matrix),
      drop_small_entries(drop_small_entries), reorder_reuse(reorder_reuse),
      role(perf::CurrentRole()),
      direct(!dynamic_cast<const mfem::HypreSolver *>(this->pc.get()))
  {
    InitEagerSetup();
  }

  // Enable timing (and coarse solver counters, keyed by the current solver role), see
  // above. Applications after the first are timed as apply_timer (NUM_TIMINGS: not timed).
  void EnableTimer(bool setup, Timer::Index apply = Timer::NUM_TIMINGS);
  void InitEagerSetup();

  // Configure whether or not to save the assembled operator.
  void SetSaveAssembled(bool save) { save_assembled = save; }

  // Configure whether or not to drop small entries in the system matrix.
  void SetDropSmallEntries(bool drop) { drop_small_entries = drop; }

  // Configure whether or not to use the exact complex-valued system matrix
  // or the real-valued approximation.
  void SetComplexMatrix(bool use_complex) { complex_matrix = use_complex; }

  // Use a solver in complex arithmetic for the exact complex-valued system matrix.
  void SetComplexSolver(std::unique_ptr<ComplexMatrixSolver> &&solver)
  {
    complex_pc = std::move(solver);
  }

  // Choose between the real-valued approximation B = (Ar + Ai)⁻¹ and the exact
  // complex-valued matrix at setup, with a solver in complex arithmetic (see
  // SetComplexSolver()). The real-valued solve is exact where Ai vanishes; elsewhere its
  // error I - B A = (1 - i) B Ai can exceed 1 (where Ai dominates, or Ar + Ai is nearly
  // singular), and the solve then amplifies components which the coarse correction is meant
  // to remove. The measure is the error ‖(I - B A)ᵏ w‖ / ‖w‖ of k = 1, 2, 3 successive
  // real-valued solves for the given vector w (the first sees how much of a vector is
  // solved wrongly, the next ones whether that part grows): if it exceeds 1, the
  // real-valued solve is not a contraction where it matters and the complex-valued matrix
  // is factorized instead. Otherwise the cost is three solves. The choice only goes one
  // way: once made, the complex-valued matrix is used for all later operators of this
  // solver and of the later solvers of the run with the same role (the meshes of an
  // adaptive refinement), without factorizing the real-valued one. The vector should be the
  // same function on the mesh for every partition, so that the choice, made from global
  // norms, does not depend on the number of processes.
  void SetComplexMatrixMeasured(Vector &&w) { real_solve_probe = std::move(w); }

  void SetInitialGuess(bool guess) override
  {
    Solver<OperType>::SetInitialGuess(guess);
    if (pc)
    {
      pc->iterative_mode = guess;
    }
  }

  void SetOperator(const OperType &op) override;

  void Mult(const VecType &x, VecType &y) const override;
};

}  // namespace palace

#endif  // PALACE_LINALG_SOLVER_HPP
