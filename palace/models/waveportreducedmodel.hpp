// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_WAVE_PORT_REDUCED_MODEL_HPP
#define PALACE_MODELS_WAVE_PORT_REDUCED_MODEL_HPP

#include <complex>
#include <memory>
#include <optional>
#include <vector>
#include <Eigen/Dense>
#include <mfem.hpp>
#include "linalg/eps.hpp"
#include "linalg/operator.hpp"
#include "linalg/vector.hpp"
#include "models/modeoperatorassembly.hpp"
#include "utils/aaa.hpp"
#include "utils/precision.hpp"

namespace palace
{

// Per-wave-port projection model for the boundary-mode generalized eigenproblem. Exact
// solve orchestration and parent-communicator coordination remain in ModeEigenSolver.
class WavePortReducedModel
{
public:
  struct Stats
  {
    std::size_t exact_solves = 0;
    std::size_t reduced_solves = 0;
    std::size_t fallbacks = 0;
    std::size_t offline_basis_rank = 0;
    std::size_t online_basis_cap = 0;
    real_t worst_residual = 0.0;
    // Largest basis of a reduced model in use, or zero for no limit, and whether the
    // reduced model is not used because its offline basis is larger.
    std::size_t basis_limit = 0;
    bool over_basis_limit = false;
  };

  WavePortReducedModel(int num_modes, real_t eig_tol, int nd_size, int h1_size,
                       MPI_Comm solver_comm, bool wave_port,
                       const mode_assembly::ModeOperatorModel &mode_op_model,
                       const ComplexOperator &opB);

  void ConfigureTraining(std::size_t max_basis_size);

  // Enable the reduced model, unless its basis of basis_size vectors (the same on all
  // processes) is larger than a nonzero basis_limit, which then also caps its online
  // enrichment.
  void Enable(bool enable, std::size_t basis_size, std::size_t basis_limit,
              real_t adaptive_tol, const ComplexOperator *truth_operator,
              std::complex<real_t> truth_omega, real_t truth_sigma);
  void ResetSolution() { has_solution = false; }

  bool IsEnabled() const { return enabled; }
  bool IsReady() const
  {
    return enabled && affine_model_ready && solver_comm != MPI_COMM_NULL &&
           basis.size() >= static_cast<std::size_t>(num_modes);
  }
  bool TrySolve(real_t omega, real_t sigma);

  void ObserveExactEigenvectors(int num_converged, const EigenvalueSolver &eigen,
                                const std::vector<int> &mode_perm);
  void RecordExactSolve() { stats.exact_solves++; }
  void RecordReducedSolve();
  void RecordFallback() { stats.fallbacks++; }

  const Stats &GetStats() const { return stats; }
  std::size_t GetBasisSize() const { return basis.size(); }
  real_t GetTolerance() const { return tolerance; }
  bool HasBasis() const { return !basis.empty(); }
  bool HasSolution() const { return has_solution; }
  std::complex<real_t> GetEigenvalue(int i) const { return eigenvalues.at(i); }
  void GetEigenvector(int i, ComplexVector &x) const { x = eigenvectors.at(i); }
  real_t GetBackwardError(int i) const { return errors.at(i); }

private:
  struct ProjectedComponent
  {
    const mode_assembly::OperatorComponent *source;
    std::vector<ComplexVector> actions;
    utils::CMatrix projection;
  };

  int num_modes;
  real_t eig_tol;
  int nd_size, h1_size;
  MPI_Comm solver_comm;
  bool wave_port;
  const mode_assembly::ModeOperatorModel &mode_op_model;
  const ComplexOperator &opB;

  bool enabled = false;
  bool has_solution = false;
  bool affine_model_ready = false;
  bool basis_cap_warned = false;
  bool gram_direct_self_checked = false;
  bool gram_residual_trusted = true;
  std::size_t basis_cap = 0;
  real_t tolerance = 0.0;
  Stats stats;

  std::vector<ComplexVector> basis;
  std::vector<std::complex<real_t>> eigenvalues;
  std::vector<ComplexVector> eigenvectors;
  std::vector<real_t> errors;
  std::vector<ProjectedComponent> components;
  std::vector<ComplexVector> B_actions;
  utils::CMatrix B_projection;
  utils::CMatrix action_gram;
  real_t action_gram_max = 0.0;

  void BuildAffineModel(const ComplexOperator *truth_operator,
                        std::complex<real_t> truth_omega, real_t truth_sigma);
  void UpdateProjection(std::size_t old_basis_size);
  void BuildActionGram();
  const ComplexVector &Action(std::size_t col) const;
  real_t ValidateAffineModel(const ComplexOperator &truth_operator, real_t omega,
                             real_t sigma) const;
  std::optional<real_t>
  EvaluateGramResidual(const utils::CVector &y, std::complex<real_t> lambda,
                       const std::vector<std::complex<real_t>> &coefficients);
  real_t
  EvaluateDirectResidual(const utils::CVector &y, std::complex<real_t> lambda,
                         const std::vector<std::complex<real_t>> &coefficients) const;
  bool SolveFromGram(real_t sigma, const utils::CMatrix &Ar,
                     const std::vector<std::complex<real_t>> &coefficients);
  bool AddBasisVector(const ComplexVector &x);
};

}  // namespace palace

#endif  // PALACE_MODELS_WAVE_PORT_REDUCED_MODEL_HPP
