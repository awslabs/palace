// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_DRIVERS_BASE_SOLVER_HPP
#define PALACE_DRIVERS_BASE_SOLVER_HPP

#include <array>
#include <complex>
#include <memory>
#include <utility>
#include <vector>
#include <fmt/os.h>
#include <nlohmann/json.hpp>
#include "fem/errorindicator.hpp"
#include "utils/filesystem.hpp"
#include "utils/geodata.hpp"
#include "utils/memoryreporting.hpp"

namespace mfem
{
class Mesh;
}  // namespace mfem

namespace palace
{

class FiniteElementSpaceHierarchy;
class IoData;
class Mesh;
class Timer;
class SpaceOperator;
class PortExcitations;

namespace mesh
{
class NodalFields;
}  // namespace mesh

//
// Base driver class for all simulation types.
//
class BaseSolver
{
protected:
  // Reference to configuration file data (not owned).
  const IoData &iodata;

  // Parameters for writing postprocessing outputs.
  fs::path post_dir;
  bool root;

  // Collected only on root, and published with the outputs of the accepted AMR iteration.
  mutable std::vector<nlohmann::json> convergence_failures;
  nlohmann::json restart_failures;
  void RestoreFailures(const PortExcitations &excitations) const;
  void ReportWavePortFailures(SpaceOperator &space_op, int mode = 0,
                              std::complex<double> eigenfrequency = {}) const;
  static nlohmann::json LinearFailure(const char *check, nlohmann::json output,
                                      const std::array<double, 4> &norms);
  template <typename SolverType>
  void RecordLinearFailure(const SolverType &solver, nlohmann::json output,
                           const char *check = "LinearSolve") const
  {
    if (root && !solver.GetConverged() && !solver.GetCorrectionExceeded() &&
        (solver.GetRelTol() > 0.0 || solver.GetAbsTol() > 0.0))
    {
      convergence_failures.push_back(
          LinearFailure(check, std::move(output), solver.GetLastFailure()));
    }
  }

  // Persist a terminal failure before the solver aborts.
  void SaveAbortedSolve(const nlohmann::json &failure) const;

  // The velocities of the design parameters of the sensitivities, on the mesh nodes.
  std::unique_ptr<mesh::NodalFields> design_velocities;

  // Performs a solve using the mesh sequence, then reports error indicators and the number
  // of global true dofs.
  virtual std::pair<ErrorIndicator, long long int>
  Solve(const std::vector<std::unique_ptr<Mesh>> &mesh) const = 0;

  // Set false by Solve when a linear solve fails to converge, or when the London kinetic
  // penalty energy spikes (a stiff λ→0 penalty the solver cannot resolve on a refined
  // mesh). Lets SolveEstimateMarkRefine halt adaptation gracefully, keeping the last
  // converged iteration, instead of aborting or reporting a collapsed inductance.
  mutable bool solve_converged_ = true;

  // Previous adaptation iteration's total London kinetic energy S(A_t − a_h), for detecting
  // an anomalous spike; negative until the first London solve sets it.
  mutable double prev_london_kinetic_ = -1.0;

  // Called after each modification (refinement, rebalancing) of the finest mesh during
  // adaptation, for example to transfer solution data to the modified mesh.
  virtual void UpdateAfterMeshChange(Mesh &mesh) const {}

  // Called with the local elements marked for a nonconforming refinement of the finest
  // mesh, before it, to mark more of them, and after it with none, to mark those which
  // must follow the elements the level limit refined. Returns whether it marked any.
  virtual bool AddMarkedElements(Mesh &mesh, mfem::Array<int> &marked_elements) const
  {
    return false;
  }

  // Whether the adaptive mesh refinement goes on after the solve of adaptation iteration it
  // (0 for the initial solve), with ntdof unknowns and the error estimate err.
  bool ContinueAdaptation(int it, long long int ntdof, double err) const;

public:
  BaseSolver(const IoData &iodata, bool root, int size = 0, int num_thread = 0,
             const char *git_tag = nullptr);
  virtual ~BaseSolver();

  // The design velocities, which the mesh pipeline reads and carries with the mesh, or null
  // without them.
  mesh::NodalFields *GetDesignVelocities() const { return design_velocities.get(); }

  // Applying driver specific transformations to config data or mesh, including
  // nondimensionalization.
  virtual void Preprocess(IoData &iodata, std::unique_ptr<mfem::Mesh> &smesh,
                          MPI_Comm comm) const;

  // Performs adaptive mesh refinement using the solve-estimate-mark-refine paradigm.
  // Dispatches to the Solve method for the driver specific calculations.
  void SolveEstimateMarkRefine(std::vector<std::unique_ptr<Mesh>> &mesh) const;

  // These methods write different simulation metadata to a JSON file in post_dir.
  void SaveMetadata(const FiniteElementSpaceHierarchy &fespaces) const;
  // Writes the given (1-based) AMR iteration index to post_dir's palace.json as
  // "Problem"/"Iteration", and first to archive_dir's copy if given. The index matches the
  // "iterationXX" archive subdirectory (the initial solve is iteration 1). It is written
  // once the iteration's output is in its final location, archived or not.
  void SaveAdaptationIteration(int iteration, const fs::path &archive_dir = {}) const;
  template <typename SolverType>
  void SaveMetadata(const SolverType &ksp) const;
  void SaveMetadata(const Timer &timer) const;
  void SaveMetadata(const memory_reporting::MemoryStats &peak_memory) const;
  void SaveMetadata(const PortExcitations &excitation_helper) const;
  void SaveMetadata(const mesh::MeshEntityCounts &counts) const;
};

// Archive the current postprocessing output for an AMR iteration. Creates a subfolder
// "iterationXX" inside output_dir and moves all files and directories into it, leaving
// relative symlinks behind so that the output directory always has accessible results.
// The palace.json metadata file is copied (not moved) since it is read and updated by
// subsequent iterations. The resolved configuration and the file keep of output_dir, if
// given, describe the whole run and stay in place. Returns the path of the "iterationXX"
// subfolder.
fs::path SaveIteration(MPI_Comm comm, const fs::path &output_dir, int step, int width,
                       const fs::path &keep = {});

}  // namespace palace

#endif  // PALACE_DRIVERS_BASE_SOLVER_HPP
