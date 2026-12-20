// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_MEMORY_REPORTING_HPP
#define PALACE_UTILS_MEMORY_REPORTING_HPP

#include <string>
#include <mfem.hpp>

namespace palace::memory_reporting
{

// Per-process memory usage in bytes.
long GetCurrentMemory();
long GetPeakMemory();

// Aggregated memory statistics, in bytes.
struct MemoryStats
{
  std::string label;
  long min;
  long max;
  long sum;
  double avg;
};

// Per-rank memory statistics (aggregated across all MPI ranks).
MemoryStats GetCurrentMemoryStats(MPI_Comm comm);
MemoryStats GetPeakMemoryStats(MPI_Comm comm);

// Per-node memory statistics (processes sharing physical memory), in bytes.
// Uses MPI_Comm_split_type to identify shared memory groups, sums memory per node,
// and reports statistics across nodes. Assumes shared memory is negligible.
MemoryStats GetCurrentNodeMemoryStats(MPI_Comm comm);
MemoryStats GetPeakNodeMemoryStats(MPI_Comm comm);

// Compute per-node statistics for an arbitrary per-rank value (bytes). Sums across
// processes sharing a node and reports min/max/avg across nodes.
MemoryStats ComputeNodeMemoryStats(std::string label, long local_value, MPI_Comm comm);

// The memory the processes of the node of this process can use, in bytes: its physical
// memory, or less under the limit of a control group of this process (Linux).
long GetNodeMemoryLimit();

// Whether on every node, the sum over its processes of their peak memory and extra bytes
// more each is within fraction of the least memory limit of the nodes (GetNodeMemoryLimit),
// which is true when it is not known. Collective.
bool NodeMemoryAllows(long extra, double fraction, MPI_Comm comm);

// The share of each node's memory that a step planned from the memory of an earlier one
// takes at most (the environment's next sample, its leaves rebalanced; see
// NodeMemoryAllows).
inline constexpr double kNodeMemoryFraction = 0.9;

// Format a byte count as a human-readable string (e.g., "1.5G", "228.0M").
std::string FormatBytes(double bytes);

// Print memory usage summary.
void PrintMemoryUsage(MPI_Comm comm, const MemoryStats &stats);

}  // namespace palace::memory_reporting

#endif  // PALACE_UTILS_MEMORY_REPORTING_HPP
