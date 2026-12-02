// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_JACOBI_SMOOTHER_HPP
#define PALACE_LINALG_JACOBI_SMOOTHER_HPP

#include "linalg/operator.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"
#include "utils/precision.hpp"

namespace palace
{

//
// Simple Jacobi smoother using the diagonal vector from OperType::AssembleDiagonal(),
// which allows for (approximate) diagonal construction for matrix-free operators.
//
template <OperatorType OperType>
class JacobiSmoother : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

private:
  // MPI communicator associated with the solver operator and vectors.
  MPI_Comm comm;

  // Inverse diagonal scaling of the operator (real-valued for now).
  VecType dinv;

  // Damping factor and scaling factor for maximum eigenvalue.
  real_t omega, sf_max;

  // Whether, on all processes, the scaling is real-valued and callers may apply it in their
  // own host loops.
  bool host_real;

public:
  JacobiSmoother(MPI_Comm comm, real_t omega = 1.0, real_t sf_max = 1.0)
    : Solver<OperType>(), comm(comm), omega(omega), sf_max(sf_max), host_real(false)
  {
  }

  void SetOperator(const OperType &op) override;

  void Mult(const VecType &x, VecType &y) const override;

  void MultTranspose(const VecType &x, VecType &y) const override { Mult(x, y); }

  // Return the scaling ω D⁻¹ applied by Mult, if it is real-valued and callers may apply it
  // in their own single-threaded host loops (the same on all processes), or nullptr.
  const Vector *GetHostRealScaling() const;
};

}  // namespace palace

#endif  // PALACE_LINALG_JACOBI_SMOOTHER_HPP
