// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_SUBSET_SCHUR_HPP
#define PALACE_LINALG_SUBSET_SCHUR_HPP

#include <memory>
#include <vector>
#include <mpi.h>
#include "linalg/blockcyclic.hpp"
#include "linalg/schursolver.hpp"
#include "utils/labels.hpp"

namespace palace
{

//
// A partial factorization for a Schur complement on a subset of a communicator's processes,
// every s-th from the first (s their number over the subset's, rounded up), for a system
// too small for all of them, whose factorization by MUMPS takes memory and time on each.
// The entries and the solves' vectors go to the subset and back, and the Schur complement
// from the subset's grid to the given grid of the communicator.
//
template <typename T>
class SubsetSchurFactorization : public SchurFactorization<T>
{
public:
  using VecType = typename SchurFactorization<T>::VecType;
  using Coo = typename SchurFactorization<T>::Coo;

  // As MakeSchurFactorization (with refactor, keeping the factors), on the subset's
  // processes (at least one), with the grid of comm onto which ReleaseSchurBlocks hands the
  // Schur complement, whose block size the subset's grid takes. Collective.
  SubsetSchurFactorization(LinearSolver type, SymbolicFactorization ordering, MPI_Comm comm,
                           int processes, HYPRE_BigInt n_glob, int n_loc, Coo &&coo,
                           const std::vector<HYPRE_BigInt> &schur_vars,
                           std::vector<int> rows, bool spd, const BlockCyclicGrid *grid);

  ~SubsetSchurFactorization() override;

  SubsetSchurFactorization(const SubsetSchurFactorization &) = delete;
  SubsetSchurFactorization &operator=(const SubsetSchurFactorization &) = delete;

  std::vector<T> &Values() override { return val; }

  // The dense Schur complement on rank 0, which is the subset's first process.
  std::vector<T> ReleaseSchur() override;

  // Onto any grid of the Schur complement's size on comm.
  std::vector<T> ReleaseSchurBlocks(const BlockCyclicGrid &target) override;

  void Refactor() override;
  void SolveInternal(const std::vector<const VecType *> &X,
                     const std::vector<VecType *> &Y) override;
  void Condense(const std::vector<const VecType *> &X, std::vector<T> &g) override;
  void Reduce(const std::vector<const VecType *> &B, std::vector<T> &red) override;
  void Expand(const std::vector<T> &u, const std::vector<VecType *> &X) override;

  // The processes of the subset.
  int Processes() const { return np_sub; }

private:
  MPI_Comm comm, sub = MPI_COMM_NULL;
  int np_sub = 1, n_loc = 0, n_sub = 0;
  // The rows of this process in the vectors of the solves (or empty, in their order),
  // whether any process gives them (the vectors are then the parent ones, also on a process
  // of no rows), and its rows sent to each process and received from each, with their
  // displacements.
  std::vector<int> rows, row_scnt, row_sdsp, row_rcnt, row_rdsp;
  bool parent = false;
  // The entries' values in input order, their order as sent (by process in the subset), and
  // the counts sent to and received from each process, with their displacements.
  std::vector<T> val;
  std::vector<int> order, val_scnt, val_sdsp, val_rcnt, val_rdsp;
  // The subset's grid of the Schur complement, and the factorization there.
  std::unique_ptr<BlockCyclicGrid> sub_grid;
  std::unique_ptr<SchurFactorization<T>> inner;

  // The vectors' entries in the rows of the system, to the subset in its blocks of rows;
  // and back, with 0 on the entries outside the rows. Collective.
  std::vector<VecType> ToSubset(const std::vector<const VecType *> &X) const;
  void FromSubset(const std::vector<VecType> &Xs, const std::vector<VecType *> &X) const;
};

}  // namespace palace

#endif  // PALACE_LINALG_SUBSET_SCHUR_HPP
