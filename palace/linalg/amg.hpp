// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_AMG_HPP
#define PALACE_LINALG_AMG_HPP

#include <memory>
#include <vector>
#include <mfem.hpp>
#include "utils/iodata.hpp"

namespace palace
{

//
// A wrapper for Hypre's BoomerAMG solver.
//
class BoomerAmgSolver : public mfem::HypreBoomerAMG
{
private:
  struct ParVectorDeleter
  {
    void operator()(hypre_ParVector *v) const { hypre_ParVectorDestroy(v); }
  };

  // Number of V-cycles per application.
  const int cycle_it;

  // Multicomponent right-hand side and solution for ArrayMult.
  mutable std::unique_ptr<hypre_ParVector, ParVectorDeleter> B_mv, X_mv;

public:
  // Use agg_levels levels of aggressive coarsening (0 to disable).
  BoomerAmgSolver(int cycle_it = 1, int smooth_it = 1, int agg_levels = 1, int print = 0);
  BoomerAmgSolver(const IoData &iodata, bool coarse_solver, int print)
    : BoomerAmgSolver(coarse_solver ? 1 : iodata.solver.linear.mg_cycle_it,
                      iodata.solver.linear.mg_smooth_it,
                      iodata.solver.linear.amg_agg_coarsen, print)
  {
  }

  // Unless the initial guess is used, zero it and mark it as zero, which lets the first
  // relaxation skip the exchange of its off-processor values (same result).
  void Mult(const mfem::HypreParVector &b, mfem::HypreParVector &x) const override;
  using mfem::HypreBoomerAMG::Mult;

  void SetOperator(const mfem::Operator &op) override;

  // Apply the V-cycle to several right-hand sides at once (for example the real and
  // imaginary parts of a complex vector), with one message per neighbor for all of them,
  // when MultiComponentSupported(). Each component sees the same operations as in Mult.
  // Otherwise, apply it to each right-hand side separately.
  void ArrayMult(const mfem::Array<const mfem::Vector *> &X,
                 mfem::Array<mfem::Vector *> &Y) const override;

  // Whether hypre applies BoomerAMG to multicomponent vectors with the relaxation and
  // coarse solve used here: with the hypre patch for them, on the host and with one
  // thread.
  static bool MultiComponentSupported();
};

//
// BoomerAMG on a subset of the processes, for matrices with few rows per process: the rows
// of groups of consecutive processes are gathered onto the first process of each group,
// and these processes run BoomerAMG on their own communicator. With few rows per process
// the V-cycle is latency bound, and the coarse levels of each new hierarchy (after every
// mesh adaptation) connect processes which have not exchanged messages before, which is
// costly at high process counts; fewer processes need fewer messages and meet fewer new
// peers. The size of the groups, a power of two, gives each of them at least target_rows
// rows (one process per group, the plain solver, if the processes already have as many, or
// if they are all on one node). The global numbering is unchanged, so the gathered matrix
// is the same operator.
//
class AgglomeratedAmgSolver : public mfem::Solver
{
private:
  // Target number of rows per group, whether the processes of a single node are grouped
  // as well (for tests), and the BoomerAMG solver (set up on the group owners only).
  const int target_rows;
  const bool group_on_node;
  std::unique_ptr<BoomerAmgSolver> amg;

  MPI_Comm group_comm = MPI_COMM_NULL, sub_comm = MPI_COMM_NULL;
  bool owner = true;

  // Owner: rows of the group members and their offsets in the gathered numbering.
  std::vector<int> counts, displs;
  int n_group = 0;
  std::unique_ptr<mfem::HypreParMatrix> A_sub;

  // Workspace for the gathered (owner) and local vectors.
  mutable std::vector<double> gbuf, lbuf;
  mutable std::vector<int> vcounts, vdispls;
  mutable std::vector<mfem::Vector> B, X;

  void FreeComms();

public:
  AgglomeratedAmgSolver(std::unique_ptr<BoomerAmgSolver> &&amg, int target_rows = 2048,
                        bool group_on_node = false);
  ~AgglomeratedAmgSolver() override;

  void SetOperator(const mfem::Operator &op) override;

  void Mult(const mfem::Vector &b, mfem::Vector &x) const override;

  void ArrayMult(const mfem::Array<const mfem::Vector *> &X,
                 mfem::Array<mfem::Vector *> &Y) const override;
};

}  // namespace palace

#endif  // PALACE_LINALG_AMG_HPP
