// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_GEOMETRIC_MULTIGRID_HPP
#define PALACE_LINALG_GEOMETRIC_MULTIGRID_HPP

#include <memory>
#include <string>
#include <vector>
#include "linalg/operator.hpp"
#include "linalg/sliverpatch.hpp"
#include "linalg/solver.hpp"
#include "linalg/vector.hpp"
#include "utils/iodata.hpp"

namespace mfem
{

template <typename T>
class Array;
class ParMesh;

}  // namespace mfem

namespace palace
{

class FiniteElementSpace;

//
// Geometric multigrid preconditioner using a given coarse solver for the provided
// hierarchy of finite element spaces. Optionally can be configured to use auxiliary space
// smoothing at each level.
//
template <OperatorType OperType>
class GeometricMultigridSolver : public Solver<OperType>
{
  using VecType = typename Solver<OperType>::VecType;

private:
  // Number of V-cycles per preconditioner application.
  const int pc_it;

  // Prolongation operators (not owned).
  std::vector<const Operator *> P;

  // System matrices at each multigrid level (not owned).
  std::vector<const OperType *> A;
  std::vector<const mfem::Array<int> *> dbc_tdof_lists;

  // Smoothers for each level. Coarse-level solver is B[0].
  mutable std::vector<std::unique_ptr<Solver<OperType>>> B;

  // Temporary vectors for preconditioner application. The type of these is dictated by the
  // MFEM Operator interface for multiple RHS.
  mutable std::vector<VecType> X, Y, R;

  // Enable timer contribution for Timer::KSP_COARSE_SOLVE, unless the coarse solver times
  // itself (setup vs. apply).
  bool use_timer, coarse_timer;

  // Whether the coarse solver has been set up for an operator.
  bool coarse_ready = false;

  // Exact solves on the patches of sliver tetrahedra at each level above the coarsest (see
  // SliverPatchSolver and SetSliverPatches), or nullptr, with the minimum dihedral angle
  // (degrees, 0 to disable) which defines slivers, the extent of their patches, the largest
  // patch size, and the sliver elements of the mesh they were found on.
  std::vector<std::unique_ptr<SliverPatchSolver<OperType>>> patches;
  std::vector<const FiniteElementSpace *> patch_spaces;
  // Levels whose patches were checked to cover at most max_patch_fraction of the true dofs
  // (when they have more than max_patch_dofs_small true dofs), or are disabled.
  std::vector<bool> patches_checked;
  static constexpr double max_patch_fraction = 0.01;
  static constexpr long long max_patch_dofs_small = 10000;

  // With automatic patch layers (negative sliver_layers), a level keeps no patch solves
  // when the dense work of its vertex-star patches, max over the processes of Σₚ nₚ² /
  // (true dofs of the process × order of the Chebyshev smoother), exceeds
  // max_patch_work_ratio; the layers (-1 for none) and work ratio of each level.
  static constexpr double max_patch_work_ratio = 12.0;
  std::vector<int> patch_layers;
  std::vector<double> patch_work;
  double sliver_angle = 0.0;
  int sliver_layers = 1, sliver_max_size = 2000;
  const mfem::ParMesh *sliver_mesh = nullptr;
  std::vector<int> slivers;
  long long sliver_count = 0;

  // Performance tally ids per level: pre-/post-smoothing, residual, restriction,
  // prolongation, sliver patch solves (index 0 holds the coarse solve).
  struct LevelTallies
  {
    int pre = -1, post = -1, res = -1, restr = -1, prol = -1, patch = -1;
  };
  std::vector<LevelTallies> perf;

  // Set up the sliver patch solvers for the level operators.
  void SetSliverPatchOperators();

  // The Chebyshev smoothers may raise their order at setup, from the spectrum of their own
  // level operator (see ChebyshevSmoother). The raised orders are kept only if they make a
  // short GMRES probe with the whole cycle converge faster than the base orders: the
  // coarse-grid correction can be inaccurate (for example the real-valued coarse solve of a
  // complex operator), and then the higher orders can slow down the outer Krylov solver.
  // The probe runs GMRES from a fixed random start vector with the raised orders, for at
  // most probe_max_its iterations or until the residual decreased by probe_tol, then for
  // the same number of iterations with the base orders. The ratio of the logarithms of
  // the two residuals estimates the ratio of the iteration counts of the two, and the base
  // orders are used if it predicts more than probe_max_ratio times as many iterations with
  // the raised orders: the margin keeps the raised orders when the short probe cannot tell
  // the two apart.
  // The decision is reused for the later operators of the hierarchy (for example those of
  // the nonlinear eigenvalue iterations) whose levels raise the same orders.
  static constexpr int probe_max_its = 20;
  static constexpr double probe_tol = 1.0e-3, probe_max_ratio = 1.25;
  std::vector<int> probe_orders;
  bool probe_keep = true, print_probe = true;
  void CheckSmootherOrders();
  double ProbeResidual(int &its, double tol) const;

  // Solver role for the performance report.
  std::string role;

  // Inclusive tally of the coarse solve for nested solvers (-1 for none).
  int coarse_tally;

  // Internal function to perform a single V-cycle iteration.
  void VCycle(int l, bool initial_guess) const;

public:
  GeometricMultigridSolver(
      MPI_Comm comm, std::unique_ptr<Solver<OperType>> &&coarse_solver,
      const std::vector<const Operator *> &P, const std::vector<const Operator *> *G,
      int cycle_it, int smooth_it, int cheby_order, double cheby_sf_max,
      double cheby_sf_min, bool cheby_4th_kind, int cheby_max_order = 0,
      int cheby_order_aux = -1,
      MultigridAuxiliaryResidual aux_residual = MultigridAuxiliaryResidual::EXACT);
  GeometricMultigridSolver(const IoData &iodata, MPI_Comm comm,
                           std::unique_ptr<Solver<OperType>> &&coarse_solver,
                           const std::vector<const Operator *> &P,
                           const std::vector<const Operator *> *G = nullptr)
    : GeometricMultigridSolver(
          comm, std::move(coarse_solver), P, G, iodata.solver.linear.mg_cycle_it,
          iodata.solver.linear.mg_smooth_it, iodata.solver.linear.mg_smooth_order,
          iodata.solver.linear.mg_smooth_sf_max, iodata.solver.linear.mg_smooth_sf_min,
          iodata.solver.linear.mg_smooth_cheby_4th,
          iodata.solver.linear.mg_smooth_order_max,
          iodata.solver.linear.mg_smooth_order_aux, iodata.solver.linear.mg_aux_residual)
  {
  }

  void SetOperator(const OperType &op) override { SetOperator(op, false); }

  // Set the operators of all levels. With reuse_coarse, the coarse solver keeps the
  // operator (and factorization) of a previous call, if any, as an approximate coarse
  // solve for the new coarse operator.
  void SetOperator(const OperType &op, bool reuse_coarse);

  void Mult(const VecType &x, VecType &y) const override;

  void SetPerfTallies(const std::string &prefix, Timer::Index parent) override;

  void EnableTimer();

  void SetCoarseTally(int id) { coarse_tally = id; }

  // Change the residuals between the primary and auxiliary space smoothers of the
  // distributive relaxation smoothers (see DistRelaxationSmoother).
  void SetAuxiliaryResidual(MultigridAuxiliaryResidual residual);

  // Check the residual updates of the distributive relaxation smoothers on the auxiliary
  // space too (the default) or only globally (see DistRelaxationSmoother).
  void SetAuxiliaryGradientCheck(bool check);

  // Add exact solves on the patches of the tetrahedra with a minimum dihedral angle below
  // min_angle (degrees; 0 disables them) to every level above the coarsest (see
  // SliverPatchSolver): after the pre-smoothing, the correction δ = Σₚ Rₚᵀ Aₚₚ⁻¹ Rₚ r of
  // the level residual r is added to the iterate. For complex operators, the residual is
  // then updated to r - A δ before its restriction (the patch solves precede the
  // coarse-grid correction); for real operators, which may be preconditioned for CG, the
  // same residual is restricted, so that the V-cycle stays symmetric. The patches hold the
  // entities incident to the vertices of each sliver (layers 1) or its own entities
  // (layers 0); with negative layers, the vertex stars unless they are expensive compared
  // with the smoothing of the level (see max_patch_work_ratio). Call before SetOperator.
  void SetSliverPatches(double min_angle, int layers = -1, int max_size = 2000);
};

}  // namespace palace

#endif  // PALACE_LINALG_GEOMETRIC_MULTIGRID_HPP
