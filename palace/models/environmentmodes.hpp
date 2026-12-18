// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_ENVIRONMENT_MODES_HPP
#define PALACE_MODELS_ENVIRONMENT_MODES_HPP

#include <complex>
#include <functional>
#include <vector>
#include "linalg/vector.hpp"

namespace palace
{

class SpaceOperator;
struct SubstructureInterface;

//
// The modes of the environment of a driven substructuring held on its interface Γ: the
// eigenpairs (λ, φ), λ = iω, of the quadratic pencil K + λC + λ²M of the problem with
// every true DOF but those of the environment's interior essential, whose eigenvalues are
// the poles of the environment's condensation S_E(ω) onto Γ and of the condensations of
// its sources. With the couplings u(ω) = A_ΓE(ω) φ of a mode to Γ and its normalization
// n = φᵀ (2λM + C) φ (the pencil being complex symmetric), its term of S_E(ω) is
// -u(ω) u(ω)ᵀ / ((iω - λ) n).
//
// The modes are found above a frequency ω by SLEPc's quadratic eigensolver, with
// shift-and-invert at iω by the environment's factorization there: the solves of FGMRES
// with its solve on the interior as its inverse, the essential DOFs passed through,
// converge to a hundredth of the eigensolver's tolerance in one iteration (a few with
// compressed factors). The eigenvectors of a repeated eigenvalue (within kClusterTol, as by
// a symmetry), any basis of its eigenspace, are made orthogonal in the bilinear form
// φᵀ (2λM + C) ψ, so that the terms of the modes add up to that of the eigenvalue, which
// their sum is then.
//
class EnvironmentModes
{
public:
  // The relative distance within which eigenvalues are one, repeated.
  static constexpr double kClusterTol = 1.0e-8;

  struct Options
  {
    // The number of modes and the eigensolver's subspace and iterations (-1: SLEPc's
    // defaults), its tolerance, the least quality factor of the modes (none at 0.5 or
    // less), whether the quadratic problem is solved by its linearization, and the
    // verbosity of the eigensolver.
    int num_modes = 1, max_size = -1, max_it = -1, verbose = 0;
    // The bottom of the region searched (0: the shift's frequency, see
    // EigenvalueSolver::SetMinQualityFactor).
    double tol = 1.0e-6, min_q = 0.0, bottom = 0.0;
    bool linear = true;
    // The quality factor below which the modes of a quadratic problem converge to the
    // tolerance times loose_ratio, being set aside (none at 0, see
    // EigenvalueSolver::SetLooseQualityFactor).
    double loose_q = 0.0, loose_ratio = 1.0;
  };

  struct Mode
  {
    // The eigenvalue λ = iω (nondimensional), and the normalization n = φᵀ (2λM + C) φ.
    std::complex<double> lambda, norm;
    // The couplings of φ to the DOFs of Γ of this process, in interface order (see
    // SubstructureInterface): u(ω) = A_ΓE(ω) φ = uK + iω uC - ω² uM.
    std::vector<std::complex<double>> uK, uC, uM;
    // The pairings φᵀ v (not conjugated) with the vectors given to Solve, on every
    // process.
    std::vector<std::complex<double>> pairings;
  };

  // The solves of the shift-and-invert of the last call and their FGMRES iterations, each
  // of which applies the factors once, and the times of the eigensolve and of the
  // factors' solves.
  struct Statistics
  {
    long solves = 0, iterations = 0;
    double seconds = 0.0, factor_seconds = 0.0;
  };

  // Vector k on the true DOFs, computed when taken.
  using VectorFunction = std::function<void(int, ComplexVector &)>;

  // The solution y on the true DOFs of the environment's system on its interior, Γ held
  // at 0, for the right-hand side x on its interior (its entries elsewhere ignored; y's
  // there are any). Collective.
  using InteriorSolve = std::function<void(const ComplexVector &, ComplexVector &)>;

  // Whether the problem is quadratic on the environment's interior: no frequency-dependent
  // terms A2(ω) of wave ports or second-order absorbing boundaries there, which A2(ω)
  // applied to a vector on it shows. Collective.
  static bool Quadratic(SpaceOperator &space_op, const SubstructureInterface &iface,
                        double omega);

  // The modes above omega (by the eigensolver's region from iω upward), with solve that of
  // the environment's system at omega, and their pairings with num_vectors vectors on the
  // true DOFs, one at a time. Collective.
  static std::vector<Mode> Solve(SpaceOperator &space_op,
                                 const SubstructureInterface &iface,
                                 const InteriorSolve &solve, double omega,
                                 const Options &opts, const VectorFunction &vector = {},
                                 int num_vectors = 0, Statistics *stats = nullptr);
};

}  // namespace palace

#endif  // PALACE_MODELS_ENVIRONMENT_MODES_HPP
