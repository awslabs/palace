// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_FREE_DOF_HPP
#define PALACE_LINALG_FREE_DOF_HPP

#include <memory>
#include <mfem.hpp>
#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"

namespace palace
{

class ParOperator;

//
// Applies a sparse direct solver to the system of the free unknowns of an operator with
// eliminated essential true dofs. The assembled matrix of such an operator keeps the
// eliminated unknowns, with a unit diagonal and with the other entries of their rows and
// columns stored as zeros (see ParOperator::ParallelAssemble), so a sparse direct solver
// orders, factors, and solves them with the rest. They are decoupled from the free
// unknowns: the solution of A y = x is y = x at an eliminated unknown, and solves the
// system of the rows and columns of the free unknowns elsewhere, which is the only matrix
// given to the solver. Every process keeps its free unknowns (a process can have none).
//
// The essential true dofs are removed when the real part of the operator is a ParOperator
// which eliminates them with a unit diagonal, and the imaginary part, if any, a ParOperator
// which eliminates the same true dofs with a zero diagonal (as the parts of a
// ComplexParOperator). Any other operator is given to the solver as it is.
//
// The solver must accept operators with HypreParMatrix parts and copy them, as
// MfemWrapperSolver for the sparse direct solvers, the sparse direct solvers in complex
// arithmetic, and ComplexCoarseSolver do. The sparsity pattern of the matrix it is given
// depends only on the sparsity pattern of the assembled operator and on its essential true
// dofs, not on its values, so the solver can reuse its reordering as before.
//
template <OperatorType OperType>
class FreeDofSolver : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

private:
  MPI_Comm comm;

  // The sparse direct solver.
  std::unique_ptr<Solver<OperType>> pc;

  // Whether the solver is given the system of the free unknowns of the last operator (on
  // all processes), their local true dofs in ascending order, and the first and one past
  // the last global index and the global number of the free unknowns.
  bool free_system = false;
  mfem::Array<int> free_tdofs;
  HYPRE_BigInt free_starts[2] = {0, 0}, free_glob_size = 0;

  // Right-hand side and solution of the free unknowns.
  mutable VecType x_free, y_free;

  // Print level, and the global number of free unknowns which was last printed (zero for
  // an operator given to the solver as it is).
  int print;
  HYPRE_BigInt print_glob_size = -1;

  // Find the free unknowns of an operator with the given ParOperator real and imaginary
  // parts (nullptr if the part is not a ParOperator). Collective.
  void SetFreeTrueDofs(const ParOperator *PtAPr, const ParOperator *PtAPi, bool has_imag);

  // The rows and columns of the free unknowns of the assembled matrix of the real or
  // imaginary part of the operator, which is released.
  std::unique_ptr<mfem::HypreParMatrix> ExtractFreeMatrix(const ParOperator &PtAP,
                                                          bool real);

public:
  FreeDofSolver(MPI_Comm comm, std::unique_ptr<Solver<OperType>> &&pc, int print = 0);

  // Access the underlying solver.
  Solver<OperType> *GetSolver() { return pc.get(); }

  // Global number of unknowns of the system given to the solver for the last operator, or
  // -1 if the solver was given the operator as it is.
  HYPRE_BigInt GetFreeGlobalSize() const { return free_system ? free_glob_size : -1; }

  void SetInitialGuess(bool guess) override;

  void SetOperator(const OperType &op) override;

  void Mult(const VecType &x, VecType &y) const override;
};

}  // namespace palace

#endif  // PALACE_LINALG_FREE_DOF_HPP
