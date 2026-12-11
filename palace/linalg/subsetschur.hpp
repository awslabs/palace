// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_LINALG_SUBSET_SCHUR_HPP
#define PALACE_LINALG_SUBSET_SCHUR_HPP

#include <memory>
#include <vector>
#include <mpi.h>
#include "linalg/blockcyclic.hpp"
#include "linalg/schurfactory.hpp"
#include "linalg/schursolver.hpp"
#include "utils/labels.hpp"

namespace palace
{

//
// A partial factorization for a Schur complement on a subset of the processes of a
// communicator: every s-th of them from the first, s the ratio of their number to the
// subset's, rounded up. The entries and the vectors of the solves go to the subset, which
// holds the rows in rank order in blocks of its own, and back; the Schur complement goes
// from a grid of the subset to the given grid of the communicator. It is for a system too
// small for all the processes, whose factorization by MUMPS takes memory and time on each
// of them.
//
template <typename T>
class SubsetSchurFactorization : public SchurFactorization<T>
{
public:
  using VecType = typename SchurFactorization<T>::VecType;
  using Coo = typename SchurFactorization<T>::Coo;

  // As MakeSchurFactorization (with refactor, and without discarding the factors), with
  // the processes of the subset (at least one, at most those of comm), and the grid of comm
  // onto which ReleaseSchurBlocks hands the Schur complement over, of whose block size the
  // subset's grid is, if any. Collective.
  SubsetSchurFactorization(LinearSolver type, SymbolicFactorization ordering, MPI_Comm comm,
                           int processes, HYPRE_BigInt n_glob, int n_loc, Coo &&coo,
                           const std::vector<HYPRE_BigInt> &schur_vars,
                           std::vector<int> rows, bool spd, const BlockCyclicGrid *grid,
                           double blr_tol = kBlrTol);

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
  // The rows of this process in the vectors of the solves (or empty, in their order), and
  // its rows sent to each process and received from each, with their displacements.
  std::vector<int> rows, row_scnt, row_sdsp, row_rcnt, row_rdsp;
  // The values of the entries in the order of the input, the order in which they are sent
  // (by their processes in the subset), and the entries sent to each process and received
  // from each, with their displacements.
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
