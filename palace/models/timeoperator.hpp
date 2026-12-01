// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_TIME_OPERATOR_HPP
#define PALACE_MODELS_TIME_OPERATOR_HPP

#include <functional>
#include <memory>
#include <mfem.hpp>
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "utils/precision.hpp"

namespace palace
{

class IoData;
class SpaceOperator;

namespace config
{

struct SolverData;

}  // namespace config

//
// A class handling temporal discretization of the governing equations.
//
class TimeOperator
{
private:
  // Solution vector storage.
  Vector E, B, sol;

  // Time integrator for the first order ODE system.
  std::unique_ptr<mfem::ODESolver> ode;

  // Time-dependent operator for the Edot-E ODE system.
  std::unique_ptr<mfem::TimeDependentOperator> op;

  // Adaptive time-stepping parameters.
  real_t rel_tol, abs_tol;
  int order;
  bool use_mfem_integrator = false;

public:
  TimeOperator(const config::SolverData &solver, int verbose, SpaceOperator &space_op,
               std::function<real_t(real_t)> dJ_coef);
  TimeOperator(const IoData &iodata, SpaceOperator &space_op,
               std::function<real_t(real_t)> dJ_coef);

  // Access solution vectors for E- and B-fields.
  const Vector &GetE() const { return E; }
  const Vector &GetB() const { return B; }

  // Return the linear solver associated with the implicit or explicit time integrator.
  const KspSolver &GetLinearSolver() const;

  // Initialize time integrators and set 0 initial conditions.
  void Init();

  // Perform time step from t -> t + dt.
  void Step(real_t &t, real_t &dt);

  // Print ODE integrator statistics.
  void PrintStats();
};

}  // namespace palace

#endif  // PALACE_MODELS_TIME_OPERATOR_HPP
