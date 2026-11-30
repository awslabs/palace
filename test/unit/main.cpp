// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <iostream>
#include <string>
#include <mfem.hpp>
#include <catch2/catch_session.hpp>
#include "fem/libceed/ceed.hpp"
#include "linalg/hypre.hpp"
#include "linalg/slepc.hpp"
#include "regression_helpers.hpp"
#include "utils/communication.hpp"
#include "utils/device.hpp"
#include "utils/omp.hpp"

#if defined(MFEM_USE_STRUMPACK)
#include <StrumpackConfig.hpp>
#endif

// Tests of error handling expect MFEM_VERIFY and MFEM_ABORT to throw. Without exceptions,
// MFEM calls MPI_Abort instead, which ends the whole test run at the first such check.
#if !defined(MFEM_USE_EXCEPTIONS)
#error "Palace unit tests require MFEM built with MFEM_USE_EXCEPTIONS"
#error "Configure with -DPALACE_MFEM_USE_EXCEPTIONS=ON, or use mfem+exceptions in Spack"
#endif

using namespace palace;

// Global test options configurable from command line.
int benchmark_ref_levels = 0;
int benchmark_order = 4;
bool benchmark_assemble_q_data = false;
bool benchmark_no_fa = false;
bool benchmark_no_mfem_pa = false;

int main(int argc, char *argv[])
{
  // Initialize MPI. Regression cases run palace::Run in-process, so request the
  // same MPI thread level as the standalone driver -- STRUMPACK with PtScotch /
  // SLATE-ScaLAPACK calls MPI from OpenMP threads and segfaults below
  // MPI_THREAD_MULTIPLE.
#if defined(MFEM_USE_STRUMPACK) && \
    (defined(STRUMPACK_USE_PTSCOTCH) || defined(STRUMPACK_USE_SLATE_SCALAPACK))
  Mpi::default_thread_required = MPI_THREAD_MULTIPLE;
#endif
  Mpi::Init(argc, argv);
  // Every return from main is a normal shutdown; an exit() before it (a library's die(),
  // or the AbnormalExitAbortsAllRanks case) skips this guard and Mpi's destructor aborts
  // all ranks instead of blocking in MPI_Finalize.
  struct NormalShutdownGuard
  {
    ~NormalShutdownGuard() { Mpi::MarkNormalShutdown(); }
  } shutdown_guard;

  // See https://github.com/catchorg/Catch2/blob/devel/docs/own-main.md.
  Catch::Session session;

  // Extra command line arguments, mostly used for the test-libceed test suite.
  std::string device_str("cpu");          // MFEM device
  std::string ceed_backend("/cpu/self");  // libCEED backend

  // Regression-suite overrides. The input fixtures and reference CSVs are
  // normal test data rooted at PALACE_TEST_DATA_DIR; only the staging root
  // and solver choices are configurable at run time. Empty run dir = a new
  // temporary directory for this run.
  std::string regression_run_dir;               // --regression-run-dir
  std::string palace_linear_solver{"Default"};  // --palace-linear-solver
  std::string palace_eigensolver{"Default"};    // --palace-eigensolver

  // Build a new parser on top of Catch2's.
  using namespace Catch::Clara;
  auto cli = session.cli() |
             Opt(device_str, "device")["--device"]("MFEM device (default: \"cpu\")") |
             Opt(ceed_backend,
                 "backend")["--backend"]("libCEED backend (default: \"/cpu/self\")") |
             Opt(regression_run_dir, "path")["--regression-run-dir"](
                 "Staging root under which each [Regression] case gets its own "
                 "subdirectory (inputs symlinked from the regression test data, "
                 "outputs written and kept there). Default: a new directory "
                 "std::filesystem::temp_directory_path() / "
                 "\"palace-regression-XXXXXX\", removed if all tests pass") |
             Opt(palace_linear_solver, "type")["--palace-linear-solver"](
                 "Override Solver.Linear.Type for [Regression] cases (e.g. "
                 "SuperLU, STRUMPACK)") |
             Opt(palace_eigensolver, "type")["--palace-eigensolver"](
                 "Override Solver.Eigenmode.Type for [Regression] cases (e.g. "
                 "SLEPc, ARPACK)") |
             Opt(benchmark_ref_levels, "levels")["--benchmark-ref-levels"](
                 "Levels of uniform mesh refinement for benchmarks (default: 0)") |
             Opt(benchmark_order, "order")["--benchmark-order"](
                 "Element order for benchmarks (default: 4)") |
             Opt(benchmark_assemble_q_data)["--benchmark-assemble-q-data"](
                 "Assemble quadrature data for benchmark operators") |
             Opt(benchmark_no_fa)["--benchmark-skip-full-assembly"](
                 "Skip full assembly tests in benchmarks") |
             Opt(benchmark_no_mfem_pa)["--benchmark-skip-mfem-partial-assembly"](
                 "Skip MFEM partial assembly tests in benchmarks");

  // Now pass the new composite back to Catch2 so it uses that.
  session.cli(cli);

  // Let Catch2 (using Clara) parse the command line.
  int result = session.applyCommandLine(argc, argv);
  if (result != 0)
  {
    return result;
  }

  int num_threads = palace::utils::ConfigureOmp();

  if (num_threads > 0)
    device_str += ",omp";

  // Initialize the device and assign GPUs to MPI ranks.
  const int device_id =
      palace::utils::GetDeviceId(Mpi::World(), palace::utils::GetDeviceCount());
  palace::utils::ConfigureMemory(device_str, device_id);
  mfem::Device device(device_str.c_str(), device_id);
  device.SetGPUAwareMPI(palace::utils::QueryGPUAwareMPI());

  // Initialize HYPRE with correct memory location based on device.
  // TODO: Create a palace::Device class that takes care of all of this.
  hypre::Initialize();

  // Initialize SLEPc/PETSc (needed for eigenvalue solver tests).
#if defined(PALACE_WITH_SLEPC)
  slepc::Initialize();
  if (PETSC_COMM_WORLD != Mpi::World())
  {
    Mpi::Print(Mpi::World(), "Error: Problem during MPI initialization!\n\n");
    return 1;
  }
#endif

  // The Palace test suite defines three key tags:

  // - [Serial], for tests that are meaningful when run on a single process
  // - [Parallel], for tests that are meaningful when run on multiple processes
  // - [GPU], for tests that are meaningful when run on GPUs
  //
  // The tags are additive, meaning that a test can be tagged with all of them
  // (this also means that these tags cannot be used to filter out tests, only
  // to filter in).
  //
  // Here, we automatically add the relevant tags depending on the device/number
  // of MPI processes we detect.

  auto cfg = session.configData();

  // Whether the user passed an explicit selector (name, wildcard, or tag
  // spec). Catch2 intersects multiple specs, so the rank/device tags appended
  // below refine the user's selection rather than widen it. A bare invocation
  // additionally excludes the slow [Regression] and [Long] cases (which have
  // their own entry points); an explicit selector can still reach them.
  const bool user_selected_tests = !cfg.testsOrTags.empty();

  // Restrict to the device/rank-appropriate cases. These intersect with any
  // user selector (e.g. "[vector]" on one rank runs [vector] AND [Serial],
  // dropping [Parallel]-only cases).
  if (device.Allows(mfem::Backend::CUDA_MASK | mfem::Backend::HIP_MASK))
  {
    cfg.testsOrTags.emplace_back("[GPU]");
    if (ceed_backend == "/cpu/self")
    {
      // TODO: We pick magma because this is what Palace main does. We might
      // want to double check if this is the best default backend to choose.
      // Note that magma is a non-deterministic backend.
      ceed_backend =
          device.Allows(mfem::Backend::CUDA_MASK) ? "/gpu/cuda/magma" : "/gpu/hip/magma";
    }
  }
  if (Mpi::Size(Mpi::World()) > 1)
  {
    cfg.testsOrTags.emplace_back("[Parallel]");
  }
  else
  {
    cfg.testsOrTags.emplace_back("[Serial]");
  }
  if (!user_selected_tests)
  {
    cfg.testsOrTags.emplace_back("~[Regression]");
    cfg.testsOrTags.emplace_back("~[Long]");
  }

  // Catch2 >= 3.9.0 runs the tests in random order by default, with a seed drawn by each
  // process: use the root's, so that all processes run the same tests in the same order.
  Mpi::Broadcast(1, &cfg.rngSeed, 0, Mpi::World());

  // Only the root process writes the --out file: catch_discover_tests (Catch2 >= 3.15.2)
  // lists the tests through it, and concurrent writes from all ranks corrupt it.
  if (!Mpi::Root(Mpi::World()))
  {
    cfg.defaultOutputFilename.clear();
  }
  session.useConfigData(cfg);

  // Forward regression-harness overrides into the helpers. Solver
  // strings default to "Default"; the run dir uses a new temporary
  // directory when empty.
  palace::test::SetRegressionRunDirOverride(regression_run_dir);
  palace::test::SetSolverOverride(palace_linear_solver);
  palace::test::SetEigenSolverOverride(palace_eigensolver);

  // Only print from the root process.
  // TODO: Print errors from other processes as well.
  if (Mpi::Rank(Mpi::World()) != 0)
  {
    std::cout.rdbuf(NULL);
  }

  // Run the tests.
  ceed::Initialize(ceed_backend.c_str(), PALACE_LIBCEED_JIT_SOURCE_DIR);

  // Only print device info if not listing tests (for JSON output
  // compatibility), needed for test discovery.
  if (!cfg.listTests)
  {
    std::ostringstream resource(std::stringstream::out);
#ifdef PALACE_WITH_COVERAGE
    resource << "Built with code coverage for " << PALACE_WITH_COVERAGE << "\n";
#endif
    device.Print(resource);
    resource << "libCEED backend: " << ceed::Print();
    Mpi::Print("{}\n", resource.str());
  }

  result = session.run();
  ceed::Finalize();

  // Finalize SLEPc/PETSc.
#if defined(PALACE_WITH_SLEPC)
  slepc::Finalize();
#endif

  return result;
}
