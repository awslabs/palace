// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_DRIVERS_ELECTROSTATIC_BLOCK_SOLVE_HPP
#define PALACE_DRIVERS_ELECTROSTATIC_BLOCK_SOLVE_HPP

#include <vector>
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"

namespace palace
{

class IoData;
class LaplaceOperator;

//
// The block solve of the sources of an electrostatic simulation
// (Solver.Electrostatic.BlockSolveSize = n > 0). The first source is formed and solved as
// without the key (its solve factors the matrix). At the source that opens a block, the
// right-hand sides of the next n sources (the last block shorter) are formed and the sparse
// direct solver, the Krylov solver's preconditioner, is applied to all of them in one call.
// Each source, at its turn in the loop, receives its right-hand side and its block solution
// as the initial guess of its own Krylov solve, which tests the guess and iterates on when
// it is above the tolerance. With n = 0, GetExcitationVector is
// LaplaceOperator::GetExcitationVector and nothing else.
//
class ElectrostaticBlockSolve
{
private:
  LaplaceOperator &laplace_op;
  const Operator &K;
  const KspSolver &ksp;
  const int block_size;

  // The source indices in the order of the loop, the loop's next step, and the steps
  // [block_first, block_end) whose right-hand sides and solutions are held.
  std::vector<int> source_indices;
  int step = 0, block_first = 0, block_end = 0;
  std::vector<Vector> rhs_block, x_block;

  // Form the right-hand sides of the block opened at the current step and solve them.
  void SolveBlock();

public:
  ElectrostaticBlockSolve(const IoData &iodata, LaplaceOperator &laplace_op,
                          const Operator &K, const KspSolver &ksp);

  // The loop's excitation of source idx (called once a source, in the loop's order): the
  // lift X and the right-hand side RHS, as LaplaceOperator::GetExcitationVector. For a
  // block-solved source, X is its block solution instead of the lift.
  void GetExcitationVector(int idx, Vector &X, Vector &RHS);
};

}  // namespace palace

#endif  // PALACE_DRIVERS_ELECTROSTATIC_BLOCK_SOLVE_HPP
