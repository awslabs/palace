// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "memoryreporting.hpp"

#include <unistd.h>
#include <sys/resource.h>

#if defined(__APPLE__)
#include <mach/mach.h>
#elif defined(__linux__)
#include <filesystem>
#include <fstream>
#include <string>
#endif

#include "utils/communication.hpp"

namespace palace::memory_reporting
{

// To query current memory on Linux, we look at what the kernel
// reports for the process.
//
// See: man 5 proc_pid_status
// (https://man7.org/linux/man-pages/man5/proc_pid_status.5.html)
//
// We look at MaxRSS (Resident Set Size). This is not the most accurate
// way to measure memory for two reasons:
// 1. It contains memory shared with other processes,
// 2. It doesn't fully account for kernel-internal optimizations.
// For an application like Palace, MaxRSS is often accurate at percent level or
// below.
//
// For MacOS, this is very hard, but this thread suggests using phys_footprint:
// https://developer.apple.com/forums/thread/105088
//
// See: man footprint
long GetCurrentMemory()
{
#if defined(__APPLE__)
  task_vm_info_data_t vm_info;
  mach_msg_type_number_t count = TASK_VM_INFO_COUNT;
  if (task_info(mach_task_self(), TASK_VM_INFO, reinterpret_cast<task_info_t>(&vm_info),
                &count) == KERN_SUCCESS)
  {
    return static_cast<long>(vm_info.phys_footprint);
  }
  return 0;
#elif defined(__linux__)
  std::ifstream status("/proc/self/status");
  std::string line;
  while (std::getline(status, line))
  {
    if (line.starts_with("VmRSS:"))
    {
      // Value is in kilobytes.
      return std::stol(line.substr(6)) * 1024;
    }
  }
  return 0;
#else
  return 0;
#endif
}

// For peak memory we rely on rusage, which is relatively portable.
// See: man 2 getrusage
// (https://man7.org/linux/man-pages/man2/getrusage.2.html for Linux)
//
// Note that Linux reports the result in kilobytes, MacOS in bytes.
long GetPeakMemory()
{
  struct rusage usage;
  if (getrusage(RUSAGE_SELF, &usage) == 0)
  {
#if defined(__APPLE__)
    // macOS reports ru_maxrss in bytes.
    return usage.ru_maxrss;
#else
    // Linux reports ru_maxrss in kilobytes.
    return usage.ru_maxrss * 1024;
#endif
  }
  return 0;
}

#if defined(__linux__)
namespace
{

// The least memory limit of the control groups of this process and of their ancestors, in
// bytes (0: none): memory.max of cgroup v2, which is "max" without a limit, and
// memory.limit_in_bytes of the memory controller of cgroup v1, a huge number without one.
long ControlGroupMemoryLimit()
{
  long limit = 0;
  std::ifstream groups("/proc/self/cgroup");
  std::string line;
  while (std::getline(groups, line))
  {
    // hierarchy-ID:controllers:path, with no controllers for cgroup v2.
    const auto a = line.find(':');
    const auto b = (a == std::string::npos) ? a : line.find(':', a + 1);
    if (b == std::string::npos)
    {
      continue;
    }
    const std::string controllers = "," + line.substr(a + 1, b - a - 1) + ",";
    const bool v2 = (controllers == ",,");
    if (!v2 && controllers.find(",memory,") == std::string::npos)
    {
      continue;
    }
    const std::filesystem::path root = v2 ? "/sys/fs/cgroup" : "/sys/fs/cgroup/memory";
    const char *file = v2 ? "memory.max" : "memory.limit_in_bytes";
    for (auto dir = std::filesystem::path(line.substr(b + 1)).relative_path();;
         dir = dir.parent_path())
    {
      std::ifstream f(root / dir / file);
      long v = 0;
      if (f >> v && v > 0 && (limit == 0 || v < limit))
      {
        limit = v;
      }
      if (dir.empty())
      {
        break;
      }
    }
  }
  return limit;
}

}  // namespace
#endif

long GetNodeMemoryLimit()
{
  const long pages = sysconf(_SC_PHYS_PAGES), page = sysconf(_SC_PAGESIZE);
  long limit = (pages > 0 && page > 0) ? pages * page : 0;
#if defined(__linux__)
  const long group = ControlGroupMemoryLimit();
  if (group > 0 && (limit == 0 || group < limit))
  {
    limit = group;
  }
#endif
  return limit;
}

double NodeMemoryShare(long bytes, MPI_Comm comm)
{
  const auto use = ComputeNodeMemoryStats("", bytes, comm);
  long limit = GetNodeMemoryLimit();
  Mpi::GlobalMin(1, &limit, comm);
  return (limit > 0) ? static_cast<double>(use.max) / static_cast<double>(limit) : 0.0;
}

bool NodeMemoryAllows(long extra, double fraction, MPI_Comm comm)
{
  return NodeMemoryShare(GetPeakMemory() + extra, comm) <= fraction;
}

std::string FormatBytes(double bytes)
{
  constexpr double kilobyte = 1024.0;
  constexpr double megabyte = kilobyte * 1024.0;
  constexpr double gigabyte = megabyte * 1024.0;
  constexpr double terabyte = gigabyte * 1024.0;
  if (bytes >= terabyte)
  {
    return fmt::format("{:.1f}T", bytes / terabyte);
  }
  if (bytes >= gigabyte)
  {
    return fmt::format("{:.1f}G", bytes / gigabyte);
  }
  if (bytes >= megabyte)
  {
    return fmt::format("{:.1f}M", bytes / megabyte);
  }
  return fmt::format("{:.1f}K", bytes / kilobyte);
}

namespace
{

MemoryStats ComputeStats(std::string label, long local_value, MPI_Comm comm)
{
  long val_min = local_value, val_max = local_value, val_sum = local_value;
  Mpi::GlobalMin(1, &val_min, comm);
  Mpi::GlobalMax(1, &val_max, comm);
  Mpi::GlobalSum(1, &val_sum, comm);
  return {label, val_min, val_max, val_sum, static_cast<double>(val_sum) / Mpi::Size(comm)};
}

}  // namespace

MemoryStats ComputeNodeMemoryStats(std::string label, long local_value, MPI_Comm comm)
{
  // Split communicator into shared memory groups (processes on same node).
  MPI_Comm node_comm;
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node_comm);

  // Get rank within the node.
  int node_rank = Mpi::Rank(node_comm);

  // Sum memory usage across all processes on this node.
  // Assumes shared memory is negligible.
  long node_total_memory = local_value;
  MPI_Reduce(&local_value, &node_total_memory, 1, MPI_LONG, MPI_SUM, 0, node_comm);

  // Create a communicator of node leaders (rank 0 on each node).
  MPI_Comm leaders_comm;
  int color = (node_rank == 0) ? 0 : MPI_UNDEFINED;
  MPI_Comm_split(comm, color, 0, &leaders_comm);

  // Compute statistics across node leaders.
  MemoryStats stats;
  stats.label = label;
  if (node_rank == 0 && leaders_comm != MPI_COMM_NULL)
  {
    stats.min = node_total_memory;
    stats.max = node_total_memory;
    stats.sum = node_total_memory;
    Mpi::GlobalMin(1, &stats.min, leaders_comm);
    Mpi::GlobalMax(1, &stats.max, leaders_comm);
    Mpi::GlobalSum(1, &stats.sum, leaders_comm);
    stats.avg = static_cast<double>(stats.sum) / Mpi::Size(leaders_comm);
  }

  // Broadcast results from node leaders to all ranks.
  Mpi::Broadcast(1, &stats.min, 0, node_comm);
  Mpi::Broadcast(1, &stats.max, 0, node_comm);
  Mpi::Broadcast(1, &stats.sum, 0, node_comm);
  Mpi::Broadcast(1, &stats.avg, 0, node_comm);

  // Clean up communicators.
  if (leaders_comm != MPI_COMM_NULL)
  {
    MPI_Comm_free(&leaders_comm);
  }
  MPI_Comm_free(&node_comm);

  return stats;
}

MemoryStats GetCurrentMemoryStats(MPI_Comm comm)
{
  return ComputeStats("current per-rank", GetCurrentMemory(), comm);
}

MemoryStats GetPeakMemoryStats(MPI_Comm comm)
{
  return ComputeStats("peak per-rank", GetPeakMemory(), comm);
}

MemoryStats GetCurrentNodeMemoryStats(MPI_Comm comm)
{
  return ComputeNodeMemoryStats("current per-node", GetCurrentMemory(), comm);
}

MemoryStats GetPeakNodeMemoryStats(MPI_Comm comm)
{
  return ComputeNodeMemoryStats("peak per-node", GetPeakMemory(), comm);
}

void PrintMemoryUsage(MPI_Comm comm, const MemoryStats &stats)
{
  // For per-node stats, we sum all processes on each node, assuming shared
  // memory is negligible.
  Mpi::Print(comm, "Estimated {} memory usage is: Min. {}, Max. {}, Avg. {}, Total {}\n",
             stats.label, FormatBytes(stats.min), FormatBytes(stats.max),
             FormatBytes(stats.avg), FormatBytes(stats.sum));
}

}  // namespace palace::memory_reporting
