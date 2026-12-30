// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_DRIVERS_DRIVEN_SOLVER_HPP
#define PALACE_DRIVERS_DRIVEN_SOLVER_HPP

#include <array>
#include <memory>
#include <vector>
#include "drivers/basesolver.hpp"
#include "utils/configfile.hpp"

namespace palace
{

class ErrorIndicator;
template <typename VecType>
class FloquetCorrSolver;
class ComplexVector;
class Mesh;
class SpaceOperator;

//
// Driver class for driven terminal simulations.
//
class DrivenSolver : public BaseSolver
{
private:
  ErrorIndicator SweepUniform(SpaceOperator &space_op) const;

  ErrorIndicator SweepAdaptive(SpaceOperator &space_op) const;

  // Add the failures of the solves of a row of the CSV files.
  void AddRowFailures(const SpaceOperator &space_op,
                      const FloquetCorrSolver<ComplexVector> *floquet_corr,
                      int excitation_idx, double omega,
                      const std::array<double, 2> &linear_failure = {}) const;

  std::pair<ErrorIndicator, long long int>
  Solve(const std::vector<std::unique_ptr<Mesh>> &mesh) const override;

  // With a plane wave, a nonconforming refinement of part of the layer of elements around
  // its total-field region degrades the source: the whole layer is refined instead.
  bool AddMarkedElements(Mesh &mesh, mfem::Array<int> &marked_elements) const override;

public:
  using BaseSolver::BaseSolver;
};

}  // namespace palace

#endif  // PALACE_DRIVERS_DRIVEN_SOLVER_HPP
