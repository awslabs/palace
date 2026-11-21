// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "regression_helpers.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <mpi.h>
#include <fmt/format.h>
#include <nlohmann/json.hpp>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/reporters/catch_reporter_event_listener.hpp>
#include <catch2/reporters/catch_reporter_registrars.hpp>

#include "driver.hpp"
#include "fixtures.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/tablecsv.hpp"
#include "utils/timer.hpp"

namespace palace::test
{

namespace
{

// In-TU override storage. Set once at test startup from the Catch2 CLI
// flag callbacks (see test/unit/main.cpp), read per-case.
std::string g_regression_run_dir_override;
std::string g_solver_override;
std::string g_eigensolver_override;

// Run root of this run without an override, created by the first case. Being unique,
// concurrent runs of a case (ctest -j over several builds, several users) never wipe each
// other's stages.
std::filesystem::path g_regression_temp_run_dir;

// Stages of the current test case under the temporary run root, and whether the run root
// holds the stage of a failing case.
std::vector<std::filesystem::path> g_case_stages;
bool g_kept_stage = false;

// Removes the stages of a passing case when it ends, so that a kept run root holds only
// the stages of failing cases, and the temporary run root at the end of the run unless it
// holds one. A fixed run root is always kept.
class RegressionStageCleanup : public Catch::EventListenerBase
{
public:
  using Catch::EventListenerBase::EventListenerBase;

  void testCaseEnded(const Catch::TestCaseStats &stats) override
  {
    const bool passed = stats.totals.assertions.failed == 0;
    if (passed && Mpi::Root(Mpi::World()))
    {
      for (const auto &stage : g_case_stages)
      {
        std::error_code ec;
        std::filesystem::remove_all(stage, ec);
      }
    }
    g_kept_stage = g_kept_stage || (!passed && !g_case_stages.empty());
    g_case_stages.clear();
  }

  void testRunEnded(const Catch::TestRunStats &) override
  {
    if (!g_regression_temp_run_dir.empty() && !g_kept_stage && Mpi::Root(Mpi::World()))
    {
      std::error_code ec;
      std::filesystem::remove_all(g_regression_temp_run_dir, ec);
    }
  }
};

CATCH_REGISTER_LISTENER(RegressionStageCleanup)

// Recursively collect CSV and non-CSV metadata filenames relative to
// `root`. Folders named in `skip_dirs` are recorded at their top level
// but not descended into (they hold volumetric field output we don't
// diff). Returns two sorted sets so per-case file lists are stable.
struct FileListing
{
  std::set<std::string> dirs;
  std::set<std::string> csv_files;
  std::set<std::string> meta_files;
};

FileListing ListRegressionFiles(const std::filesystem::path &root,
                                const std::set<std::string> &skip_dirs)
{
  FileListing out;
  if (!std::filesystem::is_directory(root))
  {
    return out;
  }
  for (auto it = std::filesystem::recursive_directory_iterator(root);
       it != std::filesystem::recursive_directory_iterator(); ++it)
  {
    if (it->is_directory())
    {
      out.dirs.insert(it->path().lexically_relative(root).generic_string());
      if (skip_dirs.contains(it->path().filename().string()))
      {
        it.disable_recursion_pending();
      }
      continue;
    }
    if (!it->is_regular_file())
    {
      continue;
    }
    // Lexically, so that a reference file which is a link to another one keeps its name.
    const auto rel = it->path().lexically_relative(root).generic_string();
    if (it->path().extension() == ".csv")
    {
      out.csv_files.insert(rel);
    }
    else
    {
      out.meta_files.insert(rel);
    }
  }
  return out;
}

// Substring match on the human-readable `header_text` (not Table's
// opaque "col_N" key). Empty patterns are ignored.
bool HeaderExcluded(const std::string &header, const std::vector<std::string> &excl)
{
  for (const auto &e : excl)
  {
    if (!e.empty() && header.find(e) != std::string::npos)
    {
      return true;
    }
  }
  return false;
}

std::string FormatSet(const std::set<std::string> &values)
{
  if (values.empty())
  {
    return "  <none>";
  }
  std::stringstream ss;
  for (const auto &value : values)
  {
    ss << "  " << value << '\n';
  }
  return ss.str();
}

void CheckSetEqual(const char *label, const std::set<std::string> &actual,
                   const std::set<std::string> &expected)
{
  INFO(label << "\nactual:\n" << FormatSet(actual) << "expected:\n" << FormatSet(expected));
  CHECK(actual == expected);
}

std::set<std::string> ExpectedDirectories(int max_its, const RegressionOptions &opts)
{
  std::set<std::string> expected;
  if (opts.gridfunction_fields)
  {
    expected.insert("gridfunction");
  }
  for (int i = 1; i <= max_its; ++i)
  {
    const std::string iteration = "iteration" + std::to_string(i);
    expected.insert(iteration);
    if (opts.gridfunction_fields)
    {
      expected.insert(iteration + "/gridfunction");
    }
    if (opts.paraview_fields)
    {
      expected.insert(iteration + "/paraview");
    }
  }
  if (opts.paraview_fields)
  {
    expected.insert("paraview");
  }
  return expected;
}

std::set<std::string> ExpectedMetadataFiles(int max_its)
{
  std::set<std::string> expected{"palace.json"};
  for (int i = 1; i <= max_its; ++i)
  {
    expected.insert("iteration" + std::to_string(i) + "/palace.json");
  }
  return expected;
}

nlohmann::json LoadConfigJson(const std::filesystem::path &config_path)
{
  std::stringstream buffer = PreprocessFile(config_path.string().c_str());
  return nlohmann::json::parse(buffer);
}

int GetMaxRefinementIterations(const nlohmann::json &config)
{
  const auto model_it = config.find("Model");
  if (model_it == config.end() || !model_it->is_object())
  {
    return 0;
  }
  const auto refinement_it = model_it->find("Refinement");
  if (refinement_it == model_it->end() || !refinement_it->is_object())
  {
    return 0;
  }
  const auto max_its_it = refinement_it->find("MaxIts");
  if (max_its_it == refinement_it->end())
  {
    return 0;
  }
  return max_its_it->get<int>();
}

std::optional<std::size_t> GetRequestedEigenmodeRows(const nlohmann::json &config)
{
  const auto solver_it = config.find("Solver");
  if (solver_it == config.end() || !solver_it->is_object())
  {
    return std::nullopt;
  }
  const auto eigen_it = solver_it->find("Eigenmode");
  if (eigen_it == solver_it->end() || !eigen_it->is_object())
  {
    return std::nullopt;
  }
  const auto n_it = eigen_it->find("N");
  if (n_it == eigen_it->end())
  {
    return std::nullopt;
  }
  return n_it->get<std::size_t>();
}

// Load `path` via palace::TableWithCSVFile (load_existing_file=true),
// which reads the whole file and parses it through Table's string
// constructor.
Table LoadTable(const std::filesystem::path &path)
{
  TableWithCSVFile wrapped(path.string(), /*load_existing_file=*/true);
  return std::move(wrapped.table);
}

// Shape and header validation: column count, optional row count, then
// header names. Run for every CSV before either the default comparator
// or a custom callback so malformed output can't slip past.
bool ValidateCSVTables(Table &actual, Table &reference, const RegressionOptions &opts)
{
  CHECK(actual.n_cols() == reference.n_cols());
  if (!opts.skip_rowcount)
  {
    CHECK(actual.n_rows() == reference.n_rows());
  }
  else
  {
    // Eigen/adaptive cases may have a different row count, but empty output
    // against a non-empty reference is still a failure.
    CHECK((actual.n_rows() > 0) == (reference.n_rows() > 0));
    if (opts.min_rows)
    {
      // Capped by the reference's own row count so the floor only binds on files that
      // actually have that many rows (e.g. rom-eigenvalues.csv, not error-indicators.csv).
      const std::size_t floor_rows = std::min(*opts.min_rows, reference.n_rows());
      INFO("minimum row count " << floor_rows);
      CHECK(actual.n_rows() >= floor_rows);
    }
  }

  const bool comparable_columns = actual.n_cols() == reference.n_cols();
  const std::size_t n_cols = std::min(actual.n_cols(), reference.n_cols());
  for (std::size_t c = 0; c < n_cols; ++c)
  {
    const Column &a_col = actual[c];
    const Column &r_col = reference[c];
    if (HeaderExcluded(r_col.header_text, opts.excluded_columns))
    {
      continue;
    }

    INFO("column " << c << ": actual='" << a_col.header_text << "' reference='"
                   << r_col.header_text << "'");
    CHECK(a_col.header_text == r_col.header_text);
  }
  return comparable_columns;
}

bool SkipNumericComparison(const RegressionOptions &opts)
{
  return std::isinf(opts.rtol) && std::isinf(opts.atol);
}

}  // namespace

namespace
{

// Column-wise diff using Catch2's WithinRel + WithinAbs matchers.
//   |a - b| <= max(atol, rtol * max(|a|, |b|))
// is the "either condition" form: WithinRel(ref, rtol) || WithinAbs(ref, atol), with the
// absolute tolerance atol(column, row) of each entry.
template <typename AbsTol>
void CompareCSVColumns(Table &actual, Table &reference, const RegressionOptions &opts,
                       AbsTol &&atol)
{
  if (!ValidateCSVTables(actual, reference, opts) || SkipNumericComparison(opts))
  {
    return;
  }

  const std::size_t n_cols = std::min(actual.n_cols(), reference.n_cols());
  std::size_t n_rows = std::min(actual.n_rows(), reference.n_rows());
  if (opts.max_rows)
  {
    n_rows = std::min(n_rows, *opts.max_rows);
  }
  for (std::size_t c = 0; c < n_cols; ++c)
  {
    const Column &a_col = actual[c];
    const Column &r_col = reference[c];
    if (HeaderExcluded(r_col.header_text, opts.excluded_columns))
    {
      continue;
    }

    const bool by_magnitude = HeaderExcluded(r_col.header_text, opts.abs_columns);
    for (std::size_t r = 0; r < n_rows; ++r)
    {
      double av = a_col.data[r];
      double rv = r_col.data[r];
      if (by_magnitude)
      {
        // Gauge-dependent signed column: compare magnitude only.
        av = std::abs(av);
        rv = std::abs(rv);
      }
      // NaN-vs-NaN (undefined reciprocity entries, e.g. Short-port off-diagonals) is a
      // match; Catch's matchers would otherwise reject any NaN operand.
      if (std::isnan(av) && std::isnan(rv))
      {
        continue;
      }
      INFO("row " << r + 1 << " column '" << r_col.header_text << "'");
      CHECK_THAT(av, Catch::Matchers::WithinRel(rv, opts.rtol) ||
                         Catch::Matchers::WithinAbs(rv, atol(c, r)));
    }
  }
}

// error-indicators.csv: the norm, minimum, maximum, and mean of the element indicators,
// one row per estimate. The flux projection of the error estimator stops once its error is
// below EstimatorErrorTol = τ times the estimate, ‖G - G*‖ ≤ τ ‖G - D‖ (to the accuracy of
// its stopping test; see CgSolver::SetLeastSquaresTol). By the triangle inequality on each
// element, the element indicators η_K then differ from those of the converged projection
// by ‖η - η*‖_ℓ² ≤ ‖G - G*‖ ≤ τ ‖η‖_ℓ², also for the sums of squares of several
// estimators and estimates which an ErrorIndicator combines. So each element indicator,
// and with it the minimum, the maximum, and the mean, is within τ Norm of its converged
// value, and an actual and a reference value differ by at most τ (Norm_a + Norm_r): an
// absolute tolerance, which a relative one cannot replace for the small minimum. A
// reference computed with the residual test alone is at least as accurate (it takes at
// least as many conjugate gradient iterations, whose error decreases monotonically). The
// norm itself changes by at most τ² / 2 relative, and keeps the case tolerance, as do all
// columns for τ = 0 (the residual test alone).
void CompareErrorIndicatorFiles(Table &actual, Table &reference,
                                const RegressionOptions &opts, double error_tol)
{
  std::optional<std::size_t> norm_col;
  for (std::size_t c = 0; c < std::min(actual.n_cols(), reference.n_cols()); ++c)
  {
    if (reference[c].header_text.find("Norm") != std::string::npos &&
        actual[c].header_text.find("Norm") != std::string::npos)
    {
      norm_col = c;
    }
  }
  CompareCSVColumns(actual, reference, opts,
                    [&](std::size_t c, std::size_t r)
                    {
                      if (error_tol <= 0.0 || !norm_col || c == *norm_col)
                      {
                        return opts.atol;
                      }
                      return std::max(opts.atol,
                                      error_tol * (std::abs(actual[*norm_col].data[r]) +
                                                   std::abs(reference[*norm_col].data[r])));
                    });
}

}  // namespace

// Declared in the header so custom checks can run it before their own assertions.
void CompareCSVFiles(Table &actual, Table &reference, const RegressionOptions &opts)
{
  CompareCSVColumns(actual, reference, opts,
                    [&opts](std::size_t, std::size_t) { return opts.atol; });
}

namespace
{

// RAII: per-case staging directory. Symlinks the example inputs into
// `stage_root / <example>/ <label>` and chdirs in so palace::Run writes
// postpro/ and log/ there. The label suffix keeps sibling cases that
// share an example directory (e.g. cylinder/cavity_pec and
// cylinder/cavity_impedance) on disjoint paths under ctest -j.
class ScopedExampleStage
{
public:
  ScopedExampleStage(const std::filesystem::path &example_dir,
                     const std::filesystem::path &stage_root, std::string_view label,
                     MPI_Comm comm)
    : prev_(std::filesystem::current_path()),
      stage_(label.empty() ? stage_root / example_dir.filename()
                           : stage_root / example_dir.filename() / std::string{label})
  {
    int ok = 1;
    if (Mpi::Root(comm))
    {
      std::error_code ec;
      std::filesystem::remove_all(stage_, ec);
      std::filesystem::create_directories(stage_, ec);
      ok = ec ? 0 : 1;
      for (const auto &entry : std::filesystem::directory_iterator(example_dir, ec))
      {
        const auto name = entry.path().filename().string();
        // postpro/ and log/ are Palace outputs; don't stage stale copies.
        if (name == "postpro" || name == "log")
        {
          continue;
        }
        std::filesystem::create_symlink(entry.path(), stage_ / name, ec);
        if (ec)
        {
          ok = 0;
          break;
        }
      }
    }
    // Broadcast the staging result so all ranks fail together instead of
    // blocking at the barrier if root errored.
    Mpi::Broadcast(1, &ok, 0, comm);
    REQUIRE(ok);
    Mpi::Barrier(comm);
    std::filesystem::current_path(stage_);
  }
  ~ScopedExampleStage()
  {
    std::error_code ec;
    std::filesystem::current_path(prev_, ec);  // never throw from dtor
    // The stage is left on disk for post-mortem inspection: see
    // RegressionStageCleanup.
  }
  const std::filesystem::path &path() const { return stage_; }
  ScopedExampleStage(const ScopedExampleStage &) = delete;
  ScopedExampleStage &operator=(const ScopedExampleStage &) = delete;

private:
  std::filesystem::path prev_;
  std::filesystem::path stage_;
};

std::string ResolveSolverOverride(SolverOverridePolicy policy,
                                  const std::string &global_override)
{
  return (policy == SolverOverridePolicy::ForceDefault) ? "Default" : global_override;
}

// Inject any override knobs and return a fully constructed IoData.
IoData LoadCaseIoData(nlohmann::json config, const RegressionOptions &opts)
{
  auto &solver = config["Solver"];  // creates if missing

  if (const std::string linear_solver =
          ResolveSolverOverride(opts.linear_solver_policy, g_solver_override);
      !linear_solver.empty())
  {
    if (!solver.contains("Linear"))
    {
      solver["Linear"] = nlohmann::json::object();
    }
    solver["Linear"]["Type"] = linear_solver;
  }

  if (const std::string eigen_solver =
          ResolveSolverOverride(opts.eigen_solver_policy, g_eigensolver_override);
      !eigen_solver.empty() && solver.contains("Eigenmode"))
  {
    solver["Eigenmode"]["Type"] = eigen_solver;
  }
  return IoData(std::move(config), /*print=*/false);
}

}  // namespace

void SetRegressionRunDirOverride(std::string value)
{
  g_regression_run_dir_override = std::move(value);
}
void SetSolverOverride(std::string value)
{
  g_solver_override = std::move(value);
}
void SetEigenSolverOverride(std::string value)
{
  g_eigensolver_override = std::move(value);
}

std::filesystem::path GetRegressionRunDir()
{
  // Absolute, since each case changes into its stage.
  if (!g_regression_run_dir_override.empty())
  {
    return std::filesystem::absolute(g_regression_run_dir_override);
  }
  if (g_regression_temp_run_dir.empty())
  {
    g_regression_temp_run_dir =
        std::filesystem::absolute(MakeSharedTempDir("palace-regression-"));
    Mpi::Print("Staging the regression cases in {}\n", g_regression_temp_run_dir.string());
  }
  return g_regression_temp_run_dir;
}

namespace
{

std::filesystem::path RegressionDataRoot()
{
  return std::filesystem::path(PALACE_TEST_DATA_DIR) / "regression";
}

// Fail the case (on every rank) if a required input is missing.
void RequireArtifact(const std::filesystem::path &path, std::string_view what)
{
  INFO("Missing regression "
       << what << ": " << path
       << "\nRegression fixtures are installed under PALACE_TEST_DATA_DIR/regression.");
  REQUIRE(std::filesystem::exists(path));
}

}  // namespace

void RunRegressionCase(std::string_view case_dir, std::string_view config_json,
                       std::string_view postpro_subdir, const RegressionOptions &opts)
{
  MPI_Comm comm = Mpi::World();
  const auto data_root = RegressionDataRoot();
  const auto run_root = GetRegressionRunDir();

  const std::filesystem::path input_path = data_root / "input" / case_dir;
  const std::filesystem::path config_path = input_path / config_json;
  const std::filesystem::path ref_postpro =
      data_root / "ref" / std::filesystem::path(case_dir) / postpro_subdir;

  INFO("Regression case: " << case_dir << " / " << postpro_subdir
                           << "\ninput:   " << input_path << "\nconfig:  " << config_path
                           << "\nrun root: " << run_root << "\nref:     " << ref_postpro);

  // Fail clearly if the user has not vended the config, mesh, or reference data.
  RequireArtifact(config_path, "config file");
  RequireArtifact(ref_postpro, "reference data directory");
  nlohmann::json config = LoadConfigJson(config_path);
  if (auto model = config.find("Model"); model != config.end())
  {
    if (auto mesh = model->find("Mesh"); mesh != model->end() && mesh->is_string())
    {
      std::filesystem::path mesh_path = mesh->get<std::string>();
      if (mesh_path.is_relative())
      {
        mesh_path = input_path / mesh_path;
      }
      RequireArtifact(mesh_path, "mesh file");
    }
  }

  ScopedExampleStage stage(input_path, run_root, postpro_subdir, comm);
  if (g_regression_run_dir_override.empty())
  {
    g_case_stages.push_back(stage.path());
  }
  const std::filesystem::path postpro_path = stage.path() / "postpro" / postpro_subdir;

  const int max_refinement_iterations = GetMaxRefinementIterations(config);
  RegressionOptions effective_opts = opts;
  if (!effective_opts.max_rows)
  {
    effective_opts.max_rows = GetRequestedEigenmodeRows(config);
  }

  IoData iodata = LoadCaseIoData(std::move(config), effective_opts);
  // The tolerance of the error estimator's flux projection, relative to the estimate, sets
  // that of the element indicators (see CompareErrorIndicatorFiles).
  const double error_indicator_tol = iodata.solver.linear.estimator_error_tol;
  MakeOutputFolder(iodata, comm);
  const int omp_threads = palace::utils::ConfigureOmp();
  // Wipe BlockTimer state so timings/peak-memory don't accumulate across cases.
  BlockTimer::Reset();
  palace::Run(iodata, comm, omp_threads, /*git_tag=*/nullptr);

  // palace::Run ends with a collective metadata write, so rank 0 can read
  // without a barrier. Use CHECK (non-throwing) so a mismatch on rank 0
  // doesn't strand the other ranks.
  if (Mpi::Root(comm))
  {
    const std::set<std::string> skip_dirs{"paraview", "gridfunction"};
    FileListing got = ListRegressionFiles(postpro_path, skip_dirs);
    const FileListing want = ListRegressionFiles(ref_postpro, skip_dirs);

    // Drop intentionally-unstored outputs (large files no check consumes) from the live
    // listing so their absence in the reference tree is not flagged as a missing file,
    // after checking that those which must be written are.
    for (const auto &rel : effective_opts.required_unstored_files)
    {
      INFO("unstored CSV which must be written: " << rel);
      CHECK(got.csv_files.contains(rel));
    }
    for (auto it = got.csv_files.begin(); it != got.csv_files.end();)
    {
      const bool unstored =
          std::ranges::any_of(effective_opts.unstored_files, [&it](const std::string &pat)
                              { return it->find(pat) != std::string::npos; });
      it = unstored ? got.csv_files.erase(it) : std::next(it);
    }

    CheckSetEqual("regression output directories", got.dirs,
                  ExpectedDirectories(max_refinement_iterations, effective_opts));
    CheckSetEqual("regression CSV files", got.csv_files, want.csv_files);
    CheckSetEqual("regression metadata files", got.meta_files,
                  ExpectedMetadataFiles(max_refinement_iterations));

    for (const auto &rel : want.csv_files)
    {
      const auto actual = postpro_path / rel;
      const auto reference = ref_postpro / rel;
      INFO("CSV: " << rel << "\nactual:    " << actual << "\nreference: " << reference);
      if (!std::filesystem::is_regular_file(actual) ||
          !std::filesystem::is_regular_file(reference))
      {
        CHECK(std::filesystem::is_regular_file(actual));
        CHECK(std::filesystem::is_regular_file(reference));
        continue;
      }

      // Presence in both trees is already established above; skip excluded files
      // before any shape/header/value comparison.
      const bool excluded =
          std::ranges::any_of(effective_opts.excluded_files, [&rel](const std::string &pat)
                              { return rel.find(pat) != std::string::npos; });
      if (excluded)
      {
        continue;
      }

      Table a = LoadTable(actual);
      Table r = LoadTable(reference);

      auto custom_it = effective_opts.custom_checks.find(rel);
      if (custom_it != effective_opts.custom_checks.end())
      {
        // A custom check owns its numeric tolerance policy. Run it even when the generic
        // table comparison is disabled with infinite tolerances (adaptive smoke tests can
        // still require a targeted physical observable such as complex S-parameters).
        if (ValidateCSVTables(a, r, effective_opts))
        {
          custom_it->second(a, r, actual);
        }
        continue;
      }

      if (std::filesystem::path(rel).filename() == "error-indicators.csv")
      {
        CompareErrorIndicatorFiles(a, r, effective_opts, error_indicator_tol);
      }
      else
      {
        CompareCSVFiles(a, r, effective_opts);
      }
    }
  }
}

}  // namespace palace::test
