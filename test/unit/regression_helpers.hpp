// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_UNIT_REGRESSION_HELPERS_HPP
#define PALACE_TEST_UNIT_REGRESSION_HELPERS_HPP

#include <filesystem>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace palace
{
class Table;
}  // namespace palace

namespace palace::test
{

// Callback signature for per-file custom checks. Tables are passed by
// non-const reference because palace::Table's indexing operators are
// non-const; the data itself is never mutated through them. The third argument
// is the absolute path of the live output CSV, so checks that need sibling
// files (e.g. the synthesized pencil matrices) can load them from its parent.
using CustomCheck =
    std::function<void(Table &actual, Table &reference, const std::filesystem::path &)>;

// How a regression case consumes the global CLI solver override.
enum class SolverOverridePolicy
{
  // Use the global value (`--palace-linear-solver` / `--palace-eigensolver`).
  // Empty global means "no override; honour the case JSON".
  UseGlobalOverride,
  // Ignore the global and inject "Default" for this case.
  ForceDefault,
  // Ignore the global and honour the case JSON.
  KeepCase
};

// Options controlling a single regression case.
struct RegressionOptions
{
  double rtol = 1e-6;
  double atol = 1e-18;
  // Partial-match substrings on header_text; columns whose header
  // contains any of these are dropped from both tables before diffing.
  std::vector<std::string> excluded_columns;
  // Partial-match substrings on header_text; columns whose header contains
  // any of these are compared by magnitude only (|a| vs |b|). Used for
  // gauge-dependent signed quantities whose sign is not reproducible
  // (e.g. near-zero κ_ext for high-Q eigenmodes).
  std::vector<std::string> abs_columns;
  // Partial-match substrings on the CSV path relative to postpro/; matching files
  // must exist in both the live output and the reference tree but are otherwise
  // skipped entirely (no shape, header, or value comparison). Used for outputs whose
  // representation is legitimately run-dependent, e.g. the raw synthesized circuit
  // matrices (rom-Linv/Rinv/C), whose dimensions follow the adaptive sample count and
  // whose entries depend on the orthogonalized basis.
  std::vector<std::string> excluded_files;
  // Path substrings for large solver outputs no check consumes (e.g. the multi-MB iris
  // rom-Linv/Rinv/C pencil matrices): not stored in the reference tree, so they are dropped
  // from the file-presence check, not just the comparison.
  std::vector<std::string> unstored_files;
  // Paths relative to postpro/ of unstored outputs which must still be written: the
  // file-presence check without a reference, as excluded_files keeps it for stored ones.
  std::vector<std::string> required_unstored_files;
  // Allow row-count mismatch (eigen / adaptive cases).
  bool skip_rowcount = false;
  // Compare at most this many leading rows. If unset for an Eigenmode case,
  // RunRegressionCase derives it from Solver.Eigenmode.N so extra converged
  // modes beyond the requested count are ignored.
  std::optional<std::size_t> max_rows;
  // With skip_rowcount, still require at least this many rows in the live output.
  // Guards against a partial loss of trailing rows (e.g. dropped eigenvalue estimates)
  // passing silently because only min(actual, reference) leading rows are compared.
  std::optional<std::size_t> min_rows;
  // Expected volumetric-output directories.
  bool paraview_fields = true;
  bool gridfunction_fields = false;
  SolverOverridePolicy linear_solver_policy = SolverOverridePolicy::UseGlobalOverride;
  SolverOverridePolicy eigen_solver_policy = SolverOverridePolicy::UseGlobalOverride;
  // Custom per-file checks keyed by relative path under postpro/ (e.g.
  // "farfield-rE.csv", "iteration1/port-S.csv").
  std::unordered_map<std::string, CustomCheck> custom_checks;
  // A configuration of the same case run first in the same staging directory, without
  // comparison (e.g. an offline run writing the model an online run reads).
  std::string setup_config;
  // Called on every process with the staging directory after the setup run, and after the
  // run (e.g. to interrupt the setup run's outputs for a restart, and check the run's).
  std::function<void(const std::filesystem::path &)> after_setup, after_run;
  // The name of the staging directory, postpro_subdir by default: two cases compared with
  // the same reference outputs need their own, as ctest runs them at once.
  std::string stage;
};

// Column-wise diff of one CSV at the case tolerances. Exposed so a custom check can keep
// the default reference comparison and add a reference-free assertion on top of it.
void CompareCSVFiles(Table &actual, Table &reference, const RegressionOptions &opts);

// End-to-end case runner. Calls palace::Run on every rank; rank 0
// diffs the live postpro/<subdir>/ tree against the reference tree.
void RunRegressionCase(std::string_view case_dir, std::string_view config_json,
                       std::string_view postpro_subdir, const RegressionOptions &opts = {});

// Regression input fixtures and reference CSVs live under
// PALACE_TEST_DATA_DIR/regression, which stays read-only: each case stages its inputs and
// outputs under the run root. The run-dir override sets a fixed run root, where each case
// wipes its stage when it starts. Without it (empty), each run of the tests gets a new run
// root std::filesystem::temp_directory_path() / "palace-regression-XXXXXX", whose path is
// printed: the first call of GetRegressionRunDir creates it, so it must be called on all
// ranks of MPI_COMM_WORLD. The stage of a passing case is removed when the case ends, and
// the run root at the end of the run unless it holds the stage of a failing case.
void SetRegressionRunDirOverride(std::string value);
std::filesystem::path GetRegressionRunDir();

// Solver overrides. Empty = no override; the config JSON value is used.
void SetSolverOverride(std::string value);
void SetEigenSolverOverride(std::string value);

}  // namespace palace::test

#endif  // PALACE_TEST_UNIT_REGRESSION_HELPERS_HPP
