// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_TIMER_HPP
#define PALACE_UTILS_TIMER_HPP

#include <array>
#include <chrono>
#include <optional>
#include <stack>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"

namespace palace
{

//
// Timer classes for profiling time and peak memory growth.
//

class Timer
{
public:
  using Clock = std::chrono::steady_clock;
  using Duration = std::chrono::duration<double>;
  using TimePoint = typename Clock::time_point;

  enum Index
  {
    INIT = 0,
    MPI_STARTUP,                  // MPI initialization, including waiting for all processes
    MESH_PREPROCESS,              // Preprocessing mesh
    PARTITION,                    // Partitioning new and adapted meshes
    REDISTRIBUTION,               // Moving mesh elements to their new processes
    CONSTRUCT,                    // Space and operator construction
    CONSTRUCT_SURFACE_POST,       // Surface postprocessing setup
    CONSTRUCT_RESPONSE,           // Surface response setup
    CONSTRUCT_RESPONSE_GEOMETRY,  // Surface response geometry and library matching
    CONSTRUCT_RESPONSE_POINTS,    // Surface response point interpolation stencils
    CONSTRUCT_IMPEDANCE_RULE,     // Impedance-metal rule candidate setup (Record)
    WAVE_PORT,                    // Wave port solver
    WAVE_PORT_SOLVE,              // Reduced/exact port eigenproblem
    WAVE_PORT_FIELD,              // Port eigenvector reconstruction and distribution
    WAVE_PORT_POSTPRO,            // Port mode normalization and projection forms
    KSP,                          // Linear solver
    KSP_SETUP,                    // Linear solver setup
    KSP_PRECONDITIONER,           // Linear solver preconditioner
    KSP_COARSE_SOLVE,             // Linear solver coarse-level solve
    KSP_SUBDOMAIN_SOLVE,          // Linear solver subdomain solve (PML regions)
    KSP_INITIAL_GUESS,            // Linear solver initial guess from previous solutions
    RESPONSE_APPLY,               // Surface response operator application
    TS,                           // Time integrator
    EPS,                          // Eigenvalue problem solver
    DIV_FREE,                     // Divergence-free projection
    CONSTRUCT_PROM,               // Adaptive frequency sweep offline
    SOLVE_PROM,                   // Adaptive frequency sweep online
    ESTIMATION,                   // Error estimation
    CONSTRUCT_ESTIMATOR,          // Construction of estimator
    SOLVE_ESTIMATOR,              // Evaluation of estimator
    ADAPTATION,                   // Adaptation
    REBALANCE,                    // Rebalancing
    POSTPRO,                      // Solution postprocessing
    POSTPRO_FARFIELD,             // Computing far-fields
    POSTPRO_PARAVIEW,             // Paraview calculations and I/O
    POSTPRO_GRIDFUNCTION,         // MFEM gridfunction calculations and I/O
    POSTPRO_RESPONSE,             // Surface response postprocessing
    POSTPRO_RESPONSE_COUPON,      // Surface response coupon evaluation
    POSTPRO_RESPONSE_ENERGY,      // Surface response corrected-field energies
    POSTPRO_IMPEDANCE_RULE,       // Impedance-metal rule candidate measurements (Record)
    POSTPRO_REDUCTION,            // Archived response reduction (streaming Gram)
    POSTPRO_REDUCTION_READ,       // Archived field reads
    POSTPRO_REDUCTION_EVAL,       // Interface sample evaluation of the archived fields
    POSTPRO_REDUCTION_GRAM,       // Interface Gram assembly
    POSTPRO_REDUCTION_DOMAIN,     // Domain energy Gram (mass matvec + dots)
    IO,                           // Disk I/O
    TOTAL,
    NUM_TIMINGS
  };

  // clang-format off
  static constexpr auto descriptions = std::to_array<std::string_view>({
      "Initialization",
      "  MPI Startup",
      "  Mesh Preprocessing",
      "Mesh Partition",
      "Mesh Redistribution",
      "Operator Construction",
      "  Surface Post Setup",
      "  Response Setup",
      "    Geometry Matching",
      "    Point Stencils",
      "  Impedance Candidate Setup",
      "  Wave Ports",
      "    Eigenproblem",
      "    Field reconstruction",
      "    Mode postprocessing",
      "Linear Solve",
      "  Setup",
      "  Preconditioner",
      "  Coarse Solve",
      "  Subdomain Solve",
      "  Initial Guess",
      "  Response Application",
      "Time Stepping",
      "Eigenvalue Solve",
      "Div.-Free Projection",
      "PROM Construction",
      "PROM Solve",
      "Estimation",
      "  Construction",
      "  Solve",
      "Adaptation",
      "  Rebalancing",
      "Postprocessing",
      "  Far Fields",
      "  Paraview",
      "  Grid function",
      "  Surface Response",
      "    Coupon Evaluation",
      "    Corrected Energies",
      "  Impedance Candidate",
      "  Archive Reduction",
      "    Archive Read",
      "    Sample Evaluation",
      "    Gram Assembly",
      "    Domain Gram",
      "Disk IO",
      "Total"});
  // clang-format on
  static_assert(descriptions.size() == NUM_TIMINGS);

private:
  TimePoint start_time;
  TimePoint last_lap_time;
  std::vector<Duration> data;
  std::vector<int> counts;
  long start_memory;
  long last_memory;
  std::vector<long> mem_data;

public:
  Timer()
    : start_time(Now()), last_lap_time(start_time), data(NUM_TIMINGS), counts(NUM_TIMINGS),
      start_memory(memory_reporting::GetPeakMemory()), last_memory(start_memory),
      mem_data(NUM_TIMINGS, 0)
  {
  }

  // Get the current time.
  static TimePoint Now() { return Clock::now(); }

  // Provide stopwatch lap split functionality.
  Duration Lap()
  {
    auto temp_time = last_lap_time;
    last_lap_time = Now();
    return last_lap_time - temp_time;
  }

  // Return the time elapsed since timer creation.
  Duration TimeFromStart() const { return Now() - start_time; }

  // Lap and record a timing step.
  Duration MarkTime(Index idx, bool count_it = true)
  {
    return MarkTime(idx, Lap(), count_it);
  }

  // Record a timing step by adding a duration, without lapping; optionally, count it.
  Duration MarkTime(Index idx, Duration time, bool count_it = true)
  {
    if (idx == Timer::TOTAL)
    {
      data[idx] = time;
    }
    else
    {
      data[idx] += time;
    }
    counts[idx] += count_it;
    return data[idx];
  }

  // Provide map-like read-only access to the timing data.
  auto Data(Index idx) const { return data[idx].count(); }

  // Return number of times timer.MarkTime(idx) or TimerBlock b(idx) was called.
  auto Counts(Index idx) const { return counts[idx]; }

  // Snapshot peak RSS and return delta from last snapshot.
  long MemoryLap()
  {
    long current = memory_reporting::GetPeakMemory();
    long delta = current - last_memory;
    last_memory = current;
    return delta;
  }

  // Return peak RSS growth since timer creation.
  long MemoryFromStart() const { return memory_reporting::GetPeakMemory() - start_memory; }

  // Lap and record a memory delta for the given phase.
  long MarkMemory(Index idx) { return MarkMemory(idx, MemoryLap()); }

  // Record a given memory delta for the given phase (without lapping).
  long MarkMemory(Index idx, long delta)
  {
    if (idx == Timer::TOTAL)
    {
      mem_data[idx] = delta;
    }
    else
    {
      mem_data[idx] += delta;
    }
    return mem_data[idx];
  }

  // Provide read-only access to the memory data (bytes) for a given phase.
  auto MemoryData(Index idx) const { return mem_data[idx]; }
};

class BlockTimer
{
  using Index = Timer::Index;

private:
  inline static Timer timer;
  inline static std::stack<Index> stack;
  // Set by a RedirectingBlockTimer: every BlockTimer opened while it lives books into this
  // category instead of its own.
  inline static std::optional<Index> redirect;
  bool count;
  friend class RedirectingBlockTimer;

  // Stored reduction results (populated by Finalize).
  struct ReducedData
  {
    std::vector<double> min, max, sum, avg;
    void resize(int n)
    {
      min.resize(n);
      max.resize(n);
      sum.resize(n);
      avg.resize(n);
    }
    bool empty() const { return min.empty(); }
  };

  inline static ReducedData reduced_time;
  inline static ReducedData reduced_rank_mem;
  inline static ReducedData reduced_node_mem;
  inline static int num_nodes = 0;

  // Print a summary table with three columns. The row_fn callback produces the three
  // column values for a given timer index.
  template <typename RowFn>
  static void PrintTable(MPI_Comm comm, const std::string &title, const std::string &col1,
                         const std::string &col2, const std::string &col3, RowFn &&row_fn)
  {
    constexpr int w = 12;  // Data column width
    constexpr int h = 26;  // Left-hand side width
    // clang-format off
    Mpi::Print(comm, "\n{:<{}s}{:>{}s}{:>{}s}{:>{}s}\n",
               title, h, col1, w, col2, w, col3, w);
    // clang-format on
    Mpi::Print(comm, "{}\n", std::string(h + 3 * w, '='));
    for (int i = Timer::INIT; i < Timer::NUM_TIMINGS; i++)
    {
      if (timer.Counts(static_cast<Timer::Index>(i)) > 0)
      {
        if (i == Timer::TOTAL)
        {
          Mpi::Print(comm, "{}\n", std::string(h + 3 * w, '-'));
        }
        auto [v1, v2, v3] = row_fn(i);
        // clang-format off
        Mpi::Print(comm, "{:<{}s}{:>{}s}{:>{}s}{:>{}s}\n",
                   timer.descriptions[i], h, v1, w, v2, w, v3, w);
        // clang-format on
      }
    }
  }

public:
  BlockTimer(const BlockTimer &) = delete;
  BlockTimer &operator=(const BlockTimer &) = delete;

  BlockTimer(Index i, bool count = true) : count(count)
  {
    // Start timing when entering the block, interrupting whatever we were timing before.
    if (count)
    {
      if (stack.empty())
      {
        timer.Lap();
        timer.MemoryLap();
      }
      else
      {
        timer.MarkTime(stack.top(), false);
        timer.MarkMemory(stack.top(), timer.MemoryLap());
      }
      stack.push(redirect ? *redirect : i);
    }
  }

  ~BlockTimer()
  {
    // When a BlockTimer is no longer in scope, record the time and memory growth.
    if (count && !stack.empty())
    {
      timer.MarkTime(stack.top());
      timer.MarkMemory(stack.top());
      stack.pop();
    }
  }

  // Read-only access the static Timer object.
  static const Timer &GlobalTimer() { return timer; }

  // Access all stored reduction results (populated by Finalize).
  struct Reductions
  {
    const ReducedData &time;
    const ReducedData &rank_mem;
    const ReducedData &node_mem;
    int num_nodes;
  };
  static Reductions GetReductions()
  {
    MFEM_VERIFY(IsFinalized(),
                "BlockTimer::Finalize() must be called before accessing results!");
    return {reduced_time, reduced_rank_mem, reduced_node_mem, num_nodes};
  }

  // Finalize timers and perform MPI reductions. Must be called before Print().
  static void Finalize(MPI_Comm comm)
  {
    // Drain any open timers.
    while (!stack.empty())
    {
      timer.MarkTime(stack.top());
      timer.MarkMemory(stack.top());
      stack.pop();
    }
    timer.MarkTime(Timer::TOTAL, timer.TimeFromStart());
    timer.MarkMemory(Timer::TOTAL, timer.MemoryFromStart());

    const int n = Timer::NUM_TIMINGS;
    const int np = Mpi::Size(comm);

    // Reduce timing data across ranks.
    reduced_time.resize(n);
    for (int i = Timer::INIT; i < n; i++)
    {
      reduced_time.min[i] = reduced_time.max[i] = reduced_time.avg[i] =
          timer.Data(static_cast<Timer::Index>(i));
    }
    Mpi::GlobalMin(n, reduced_time.min.data(), comm);
    Mpi::GlobalMax(n, reduced_time.max.data(), comm);
    Mpi::GlobalSum(n, reduced_time.avg.data(), comm);
    for (int i = Timer::INIT; i < n; i++)
    {
      reduced_time.avg[i] /= np;
    }

    // Reduce per-rank memory data across ranks.
    reduced_rank_mem.resize(n);
    for (int i = Timer::INIT; i < n; i++)
    {
      reduced_rank_mem.min[i] = reduced_rank_mem.max[i] = reduced_rank_mem.sum[i] =
          static_cast<double>(timer.MemoryData(static_cast<Timer::Index>(i)));
    }
    Mpi::GlobalMin(n, reduced_rank_mem.min.data(), comm);
    Mpi::GlobalMax(n, reduced_rank_mem.max.data(), comm);
    Mpi::GlobalSum(n, reduced_rank_mem.sum.data(), comm);

    // Reduce per-node memory data across nodes.
    reduced_node_mem.resize(n);
    for (int i = Timer::INIT; i < n; i++)
    {
      auto stats = memory_reporting::ComputeNodeMemoryStats(
          "", timer.MemoryData(static_cast<Timer::Index>(i)), comm);
      reduced_node_mem.min[i] = static_cast<double>(stats.min);
      reduced_node_mem.max[i] = static_cast<double>(stats.max);
      reduced_node_mem.sum[i] = static_cast<double>(stats.sum);
    }

    // Count nodes.
    MPI_Comm node_comm;
    MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node_comm);
    int node_rank = Mpi::Rank(node_comm);
    MPI_Comm_free(&node_comm);
    int is_leader = (node_rank == 0) ? 1 : 0;
    num_nodes = 0;
    MPI_Allreduce(&is_leader, &num_nodes, 1, MPI_INT, MPI_SUM, comm);
  }

  // Whether Finalize has been called.
  static bool IsFinalized() { return !reduced_time.empty(); }

  // Clear all process-wide BlockTimer state. Used by palace::Run to
  // prevent timing/memory statistics from bleeding between successive
  // solves when Palace is embedded (e.g. in the regression test
  // harness). Production main() calls Run once, so this is a no-op
  // for the CLI executable.
  static void Reset()
  {
    timer = Timer();
    while (!stack.empty())
    {
      stack.pop();
    }
    redirect.reset();
    reduced_time = ReducedData();
    reduced_rank_mem = ReducedData();
    reduced_node_mem = ReducedData();
    num_nodes = 0;
  }

  // Print timing and memory tables from stored reduction results.
  static void Print(MPI_Comm comm)
  {
    MFEM_VERIFY(IsFinalized(), "BlockTimer::Finalize() must be called before Print()!");
    // Timing table.
    constexpr int p = 3;
    PrintTable(comm, "Elapsed Time Report (s)", "Min.", "Max.", "Avg.",
               [&](int i) -> std::tuple<std::string, std::string, std::string>
               {
                 return {fmt::format("{:.{}f}", reduced_time.min[i], p),
                         fmt::format("{:.{}f}", reduced_time.max[i], p),
                         fmt::format("{:.{}f}", reduced_time.avg[i], p)};
               });

    // Memory table: per-node max, total across nodes, and cumulative total HWM.
    const auto &nm = reduced_node_mem;
    double hwm = 0.0;
    PrintTable(comm, "Peak Memory", "Per-Node", "Total", "Total HWM",
               [&](int i) -> std::tuple<std::string, std::string, std::string>
               {
                 if (i != Timer::TOTAL)
                 {
                   hwm += nm.sum[i];
                 }
                 return {memory_reporting::FormatBytes(nm.max[i]),
                         memory_reporting::FormatBytes(nm.sum[i]),
                         (i == Timer::TOTAL) ? memory_reporting::FormatBytes(nm.sum[i])
                                             : memory_reporting::FormatBytes(hwm)};
               });
  }
};

// A BlockTimer of category `i` under which every BlockTimer opened (nested phases of the
// code it times) books into `i` as well, so that none of that time or memory growth enters
// the nested phases' own categories: the impedance-metal rule's candidate operator runs the
// record's code (response setup, geometry matching, point stencils, surface response) and
// books it into its own categories, the record's counts and durations unchanged.
class RedirectingBlockTimer
{
private:
  BlockTimer block;
  std::optional<Timer::Index> previous;

public:
  explicit RedirectingBlockTimer(Timer::Index i) : block(i), previous(BlockTimer::redirect)
  {
    BlockTimer::redirect = i;
  }
  ~RedirectingBlockTimer() { BlockTimer::redirect = previous; }
  RedirectingBlockTimer(const RedirectingBlockTimer &) = delete;
  RedirectingBlockTimer &operator=(const RedirectingBlockTimer &) = delete;
};

}  // namespace palace

#endif  // PALACE_UTILS_TIMER_HPP
