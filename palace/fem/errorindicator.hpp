// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_FEM_ERROR_INDICATORS_HPP
#define PALACE_FEM_ERROR_INDICATORS_HPP

#include <array>
#include <vector>
#include "linalg/vector.hpp"
#include "utils/communication.hpp"

namespace palace
{

//
// Storage for error estimation results from a simulation which involves one or more solves,
// required in the AMR loop.
//
class ErrorIndicator
{
protected:
  // Elemental localized error indicators. Used for marking elements for
  // refinement and coarsening.
  Vector local;

  // Number of samples (the sum of their weights).
  double n;

public:
  ErrorIndicator(Vector &&local) : local(std::move(local)), n(1.0)
  {
    this->local.UseDevice(true);
  }
  ErrorIndicator() : n(0.0) { local.UseDevice(true); }

  // Add an indicator to the running total, counted as weight samples.
  void AddIndicator(const Vector &indicator, double weight = 1.0);

  // Return the local error indicator.
  const auto &Local() const { return local; }

  // Return the number of samples, the same on all processes (zero if none was added).
  int NumSamples() const { return n; }

  // Return the global error indicator.
  auto Norml2(MPI_Comm comm) const { return linalg::Norml2(comm, local); }

  // Return the largest local error indicator.
  auto Max(MPI_Comm comm) const
  {
    auto max = local.Max();
    Mpi::GlobalMax(1, &max, comm);
    return max;
  }

  // Return the smallest local error indicator.
  auto Min(MPI_Comm comm) const
  {
    auto min = local.Min();
    Mpi::GlobalMin(1, &min, comm);
    return min;
  }

  // Return the mean local error indicator.
  auto Mean(MPI_Comm comm) const { return linalg::Mean(comm, local); }

  struct SummaryStatistics
  {
    double norm;
    double min;
    double max;
    double mean;
  };

  SummaryStatistics GetSummaryStatistics(MPI_Comm comm) const
  {
    return {Norml2(comm), Min(comm), Max(comm), Mean(comm)};
  }
};

}  // namespace palace

#endif  // PALACE_FEM_ERROR_INDICATORS_HPP
