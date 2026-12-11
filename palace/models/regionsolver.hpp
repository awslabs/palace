// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_REGION_SOLVER_HPP
#define PALACE_MODELS_REGION_SOLVER_HPP

#include <complex>
#include <functional>
#include <memory>
#include <vector>
#include <mfem.hpp>
#include "linalg/blockcyclic.hpp"
#include "linalg/denseldlt.hpp"
#include "linalg/ksp.hpp"
#include "linalg/operator.hpp"
#include "linalg/schursolver.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"
#include "utils/labels.hpp"

namespace palace
{

class EnvironmentOperator;
class IoData;
class SideSystem;
class SpaceOperator;

//
// The direct solver of a substructured region with the environment's S_E on Γ. The region's
// system is factored for its Schur complement S_R onto Γ, on the grid of Γ (by MUMPS) or on
// rank 0 and then scattered to it, and S_R + S_E by a dense factorization on the grid in
// the arithmetic TD of S_E: that of the system, or complex for a real one (a lossless
// region against a lossy environment), which is then factored as indefinite, and whose
// solves take their vectors' real and imaginary parts apart. A real S_R + S_E, which must
// be symmetric positive definite, is factored by Cholesky's factorization; a complex one by
// LDL^T (DenseLdltFactorization) when S_R is MUMPS's, symmetric as S_E is, else by LU
// (BlockCyclicFactorization): the S_R of an LU factorization is symmetric only to rounding,
// and near a resonance of the region not at all. A solve condenses onto Γ, solves there and
// expands, which is exact but for rounding. A system of too few rows for all the processes
// is factored on a subset of them (see SubsetSchurFactorization), its Schur complement then
// moved to the grid.
//
template <typename T, typename TD = T>
class RegionSolver
{
public:
  using VecType = typename SchurFactorization<TD>::VecType;

  // The system from the lower-triangle COO entries of its n_loc local rows (of n_glob, in
  // rank order) and the local index of each in the vectors of the solves (rows), as
  // MakeSchurFactorization takes them, with gamma, its (0-based) rows of Γ in the order of
  // the grid (replicated), factored by the sparse direct solver type. add_interface adds
  // the local part of S_E on the grid to that of a matrix. With refactor, the entries are
  // kept for Refactor. Collective.
  RegionSolver(const BlockCyclicGrid &grid, LinearSolver type,
               SymbolicFactorization ordering, HYPRE_BigInt n_glob, int n_loc,
               typename SchurFactorization<T>::Coo &&A,
               const std::vector<HYPRE_BigInt> &gamma, std::vector<int> rows,
               const std::function<void(std::vector<TD> &)> &add_interface,
               bool refactor = false);

  // The entries of the next Refactor, in the order of the input (with refactor).
  std::vector<T> &Values() { return factorization->Values(); }

  // Factor the entries in Values(), and S_R + S_E with add_interface. Collective.
  void Refactor(const std::function<void(std::vector<TD> &)> &add_interface);

  // Solves for a batch, with 0 on the entries of the vectors outside the rows of the
  // system. Y may alias X. Collective.
  void Mult(const std::vector<const VecType *> &X, const std::vector<VecType *> &Y) const;

  // The processes of the system's factorization, and the time of the last factorization
  // of the system and of S_R + S_E.
  int Processes() const { return processes; }
  double SystemSeconds() const { return system_seconds; }
  double InterfaceSeconds() const { return interface_seconds; }

private:
  const BlockCyclicGrid &grid;
  int processes;
  double system_seconds = 0.0, interface_seconds = 0.0;
  std::unique_ptr<SchurFactorization<T>> factorization;
  // S_R + S_E on the grid, factored: in MUMPS's Schur buffer, or in dense.
  std::vector<TD> dense;
  std::unique_ptr<BlockCyclicFactorization<TD>> factors;
  std::unique_ptr<DenseLdltFactorization<TD>> ldlt;
  bool symmetric_schur = false;  // S_R is MUMPS's, symmetric

  // Solve with the factors of S_R + S_E, if any, in place (see BlockCyclicFactorization).
  bool InterfaceFactored() const { return factors || ldlt; }
  void SolveInterface(std::vector<TD> &u, int nb) const
  {
    ldlt ? ldlt->Solve(u, nb) : factors->Solve(u, nb);
  }

  // Factor S_R + S_E, from the last factorization of the system and add_interface.
  void FactorInterface(const std::function<void(std::vector<TD> &)> &add_interface);
};

//
// The direct solver of the region of a driven substructuring with the environment's S_E on
// Γ (see the SpaceOperator of an environment): a RegionSolver of the preconditioner matrix
// of the region, which leaves S_E out, on its free DOFs (the Dirichlet and pinned ones are
// identity rows), with S_E(ω) on the grid of the environment (EnvironmentOperator::Grid),
// refactored at each frequency: that of the matrix it is given
// (RegionPreconditionerMatrix). It is exact but for rounding, except near a resonance of
// the region with Γ held fixed, where the region's interior, factored alone, is nearly
// singular: it is used within FGMRES with the system operator (see MakeDrivenKspSolver),
// which corrects that in a few iterations.
//
class DrivenRegionSolver : public Solver<ComplexOperator>
{
public:
  DrivenRegionSolver(const IoData &iodata, SpaceOperator &space_op,
                     EnvironmentOperator &env);
  ~DrivenRegionSolver() override;

  void SetOperator(const ComplexOperator &op) override;

  void Mult(const ComplexVector &x, ComplexVector &y) const override;

  // Whether the region's system is factored in real arithmetic, once set.
  bool RealArithmetic() const { return region_real != nullptr; }

private:
  SpaceOperator &space_op;
  EnvironmentOperator &env;
  const LinearSolver type;
  const SymbolicFactorization ordering;

  // The system: the true DOFs which are not eliminated (Dirichlet or pinned), whose solves
  // keep the identity rows of the eliminated ones, and its solver, in complex arithmetic
  // or, if the system is real, in real arithmetic with S_R + S_E in complex.
  std::unique_ptr<SideSystem> side;
  std::vector<int> eliminated;
  std::unique_ptr<RegionSolver<std::complex<double>>> region;
  std::unique_ptr<RegionSolver<double, std::complex<double>>> region_real;
};

// The linear solver of a driven sweep: that of the configuration or, for a substructured
// region, FGMRES with the DrivenRegionSolver (and the tolerances of the configuration).
std::unique_ptr<ComplexKspSolver> MakeDrivenKspSolver(const IoData &iodata,
                                                      SpaceOperator &space_op);

}  // namespace palace

#endif  // PALACE_MODELS_REGION_SOLVER_HPP
