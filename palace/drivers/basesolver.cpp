// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "basesolver.hpp"

#include <array>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "drivers/transientsolver.hpp"
#include "fem/errorindicator.hpp"
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "linalg/ksp.hpp"
#include "models/domainpostoperator.hpp"
#include "models/portexcitations.hpp"
#include "models/postoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/dorfler.hpp"
#include "utils/filesystem.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/outputdir.hpp"
#include "utils/perfprobes.hpp"
#include "utils/perfstats.hpp"
#include "utils/timer.hpp"

namespace palace
{

using json = nlohmann::json;

void SaveIteration(MPI_Comm comm, const fs::path &output_dir, int step, int width)
{
  BlockTimer bt(Timer::IO);
  {
    perf::ScopedTally t(perf::RegisterTally("Wait/IO/SaveIteration", Timer::IO));
    Mpi::Barrier(comm);  // Wait for all processes to write postprocessing files
  }
  auto step_output = output_dir / fmt::format("iteration{:0{}d}", step, width);
  auto rel_step = step_output.filename();
  auto operation =
      fmt::format("archiving adaptive iteration output in \"{}\"", step_output.string());
  ApplyOnEachNodeFilesystem(
      comm, fmt::format("Creating adaptive iteration output \"{}\"", step_output.string()),
      [&]() { fs::create_directories(step_output); });
  ApplyOnceOnEachNodeFilesystem(
      comm, step_output / ".palace-archive-claim", operation,
      [&]()
      {
        // Snapshot the directory before changing it. Mutating a directory while iterating
        // it has filesystem-dependent behavior, especially when directory entries are
        // cached by a network filesystem.
        std::vector<fs::path> entries;
        for (const auto &entry : fs::directory_iterator(output_dir))
        {
          entries.push_back(entry.path());
        }

        for (const auto &path : entries)
        {
          const auto &fname = path.filename().string();
          if (fname.starts_with("iteration"))
          {
            continue;
          }

          // A path can disappear after the snapshot, and existing archive symlinks have
          // already been moved. Neither case leaves anything to archive.
          std::error_code ec;
          auto status = fs::symlink_status(path, ec);
          if (ec == std::errc::no_such_file_or_directory)
          {
            continue;
          }
          if (ec)
          {
            throw fs::filesystem_error("Could not inspect adaptive iteration output", path,
                                       ec);
          }
          if (!fs::exists(status) || fs::is_symlink(status))
          {
            continue;
          }

          auto dest = step_output / path.filename();
          if (fname == "palace.json")
          {
            // Metadata is written only by the global root. Copy it only there to avoid
            // concurrent copies when the output directory is shared.
            if (Mpi::Root(comm))
            {
              fs::copy(path, dest, fs::copy_options::overwrite_existing);
            }
          }
          else if (fname.ends_with("_resolved.json"))
          {
            // The resolved configuration is a global record of the run, not per-iteration
            // output. Leave it in the top-level output folder rather than moving it into an
            // iteration subfolder and symlinking back.
            continue;
          }
          else
          {
            // Move to the iteration subfolder and leave a relative symlink behind
            // so that the output directory always has accessible results. Remove
            // any existing destination first (e.g. from a previous run).
            fs::remove_all(dest);
            fs::rename(path, dest);
            fs::create_symlink(rel_step / path.filename(), path);
          }
        }
      });
}

namespace
{

json LoadMetadata(const fs::path &post_dir)
{
  std::string path = post_dir / "palace.json";
  std::ifstream fi(path);
  if (!fi.is_open())
  {
    MFEM_ABORT("Unable to open metadata file \"" << path << "\"!");
  }
  return json::parse(fi);
}

void WriteMetadata(const fs::path &post_dir, const json &meta)
{
  // Write to a temporary file and atomically rename it into place so a concurrent reader
  // (e.g. an external monitor polling palace.json mid-run) never observes a partial file.
  std::string path = post_dir / "palace.json";
  std::string tmp_path = post_dir / "palace.json.tmp";
  {
    std::ofstream fo(tmp_path);
    if (!fo.is_open())
    {
      MFEM_ABORT("Unable to open metadata file \"" << tmp_path << "\"!");
    }
    fo << meta.dump(2) << '\n';
  }
  fs::rename(tmp_path, path);
}

// Map an MFEM geometry type to its lowercase JSON key used in the SavedAdaptedMesh block.
const char *GeometryKey(mfem::Geometry::Type geom)
{
  switch (geom)
  {
    case mfem::Geometry::TRIANGLE:
      return "triangle";
    case mfem::Geometry::SQUARE:
      return "quadrilateral";
    case mfem::Geometry::TETRAHEDRON:
      return "tetrahedron";
    case mfem::Geometry::CUBE:
      return "hexahedron";
    case mfem::Geometry::PRISM:
      return "prism";
    case mfem::Geometry::PYRAMID:
      return "pyramid";
    default:
      return "unknown";
  }
}

// Transient simulations do not support adaptive mesh refinement.
bool UseAMR(const IoData &iodata)
{
  return iodata.model.refinement.max_it > 0 &&
         iodata.problem.type != ProblemType::TRANSIENT;
}

// Returns an array of indices corresponding to marked elements.
mfem::Array<int> MarkedElements(const Vector &e, double threshold)
{
  mfem::Array<int> ind;
  ind.Reserve(e.Size());
  for (int i = 0; i < e.Size(); i++)
  {
    if (e[i] >= threshold)
    {
      ind.Append(i);
    }
  }
  return ind;
}

}  // namespace

BaseSolver::BaseSolver(const IoData &iodata, bool root, int size, int num_thread,
                       const char *git_tag)
  : iodata(iodata), post_dir(iodata.problem.output), root(root)
{
  // Initialize simulation metadata for this simulation.
  if (root)
  {
    json meta;
    if (git_tag)
    {
      meta["GitTag"] = std::string(git_tag);
    }
    if (size > 0)
    {
      meta["Problem"]["MPISize"] = size;
    }
    if (num_thread > 0)
    {
      meta["Problem"]["OpenMPThreads"] = num_thread;
    }
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::Preprocess(IoData &iodata, std::unique_ptr<mfem::Mesh> &smesh,
                            MPI_Comm comm) const
{
  if (!(iodata.model.Lc > 0.0))
  {
    iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
  }
  iodata.NondimensionalizeInputs(smesh);
}

bool BaseSolver::ComputeErrorEstimation() const
{
  return iodata.solver.linear.always_error_estimation ||
         (UseAMR(iodata) && !final_amr_solve_);
}

void BaseSolver::SolveEstimateMarkRefine(std::vector<std::unique_ptr<Mesh>> &mesh) const
{
  const auto &refinement = iodata.model.refinement;
  if (refinement.max_it > 0 && iodata.problem.type == ProblemType::TRANSIENT)
  {
    Mpi::Warning("AMR is not currently supported for transient simulations!\n");
  }
  const bool use_amr = UseAMR(iodata);
  if (use_amr && mesh.size() > 1)
  {
    Mpi::Print("\nFlattening mesh sequence:\n AMR will start from the final mesh in "
               "the sequence of a priori refinements\n");
    mesh.erase(mesh.begin(), mesh.end() - 1);
  }
  MPI_Comm comm = mesh.back()->GetComm();

  // Perform initial solve and estimation.
  auto [indicators, ntdof] = Solve(mesh);
  MFEM_VERIFY(solve_converged_,
              "Initial solve did not converge; no converged result to fall back on!");
  double err = indicators.Norml2(comm);
  bool err_computed = ComputeErrorEstimation();

  // Indicator norm and global unknowns of the last solve which computed the error
  // indicator, reported when the final solve does not compute it.
  double err_last = err;
  auto ntdof_last = ntdof;

  // Record the initial solve as iteration 1 (matching the "iteration01" archive
  // subdirectory written for adaptive runs).
  SaveAdaptationIteration(1);

  // Collection of all tests that might exhaust resources.
  auto ExhaustedResources = [&refinement](auto it, auto ntdof)
  {
    bool ret = false;
    // Run out of iterations.
    ret |= (it >= refinement.max_it);
    // Run out of DOFs if a limit was set.
    ret |= (refinement.max_size > 0 && ntdof > refinement.max_size);
    return ret;
  };

  // True topological entity counts of the final adapted mesh.
  mesh::MeshEntityCounts mesh_counts;

  // Main AMR loop.
  int it = 0;
  while (use_amr && !ExhaustedResources(it, ntdof) && err >= refinement.tol)
  {
    // Print timing summary and write this iteration's performance record; everything
    // from here on is charged to the next iteration.
    Mpi::Print(comm, "\nCumulative timing statistics:\n");
    ReportPerformance(comm);
    BlockTimer::StartIteration();

    BlockTimer bt(Timer::ADAPTATION);
    Mpi::Print("\nAdaptive mesh refinement (AMR) iteration {:d}:\n"
               " Indicator norm = {:.3e}, global unknowns = {:d}\n"
               " Max. iterations = {:d}, tol. = {:.3e}{}\n",
               ++it, err, ntdof, refinement.max_it, refinement.tol,
               (refinement.max_size > 0
                    ? ", max. size = " + std::to_string(refinement.max_size)
                    : ""));

    // Optionally save off the previous solution.
    if (refinement.save_adapt_iterations)
    {
      SaveIteration(comm, post_dir, it,
                    1 + static_cast<int>(std::log10(refinement.max_it)));
    }

    // Mark.
    const auto marked_elements = [&comm, &refinement](const auto &indicators)
    {
      const auto [threshold, marked_error] = utils::ComputeDorflerThreshold(
          comm, indicators.Local(), refinement.update_fraction);
      const auto marked_elements = MarkedElements(indicators.Local(), threshold);
      const auto [glob_marked_elements, glob_elements] =
          linalg::GlobalSize2(comm, marked_elements, indicators.Local());
      Mpi::Print(
          " Marked {:d}/{:d} elements for refinement ({:.2f}% of the error, θ = {:.2f})\n",
          glob_marked_elements, glob_elements, 100 * marked_error,
          refinement.update_fraction);
      perf::Set("Problem/AMR/MarkedElements", glob_marked_elements);
      return marked_elements;
    }(indicators);

    // Refine.
    {
      mfem::ParMesh &fine_mesh = *mesh.back();
      const auto initial_elem_count = fine_mesh.GetGlobalNE();
      {
        perf::ScopedTally t(perf::RegisterTally("Adapt/Refine", Timer::ADAPTATION));
        fine_mesh.GeneralRefinement(marked_elements, -1, refinement.max_nc_levels);
      }
      {
        perf::ScopedTally t(perf::RegisterTally("Adapt/UpdateSolution", Timer::ADAPTATION));
        UpdateAfterMeshChange(*mesh.back());
      }
      const auto final_elem_count = fine_mesh.GetGlobalNE();
      Mpi::Print(" {} mesh refinement added {:d} elements (initial = {:d}, final = {:d})\n",
                 fine_mesh.Nonconforming() ? "Nonconforming" : "Conforming",
                 final_elem_count - initial_elem_count, initial_elem_count,
                 final_elem_count);
    }

    // Optionally rebalance and write the adapted mesh to file.
    {
      const auto ratio_pre = mesh::RebalanceMesh(iodata, *mesh.back(), &mesh_counts);
      perf::Set("Problem/AMR/ImbalanceRatio", ratio_pre);
      if (ratio_pre > refinement.maximum_imbalance)
      {
        int min_elem, max_elem;
        min_elem = max_elem = mesh.back()->GetNE();
        Mpi::GlobalMin(1, &min_elem, comm);
        Mpi::GlobalMax(1, &max_elem, comm);
        const auto ratio_post = double(max_elem) / min_elem;
        perf::Set("Problem/AMR/RebalancedImbalanceRatio", ratio_post);
        Mpi::Print(" Rebalanced mesh: Ratio {:.3f} exceeded max. allowed value {:.3f} "
                   "(new ratio = {:.3f})\n",
                   ratio_pre, refinement.maximum_imbalance, ratio_post);
      }
      {
        perf::ScopedTally t(perf::RegisterTally("Adapt/UpdateMesh", Timer::ADAPTATION));
        mesh.back()->Update();
      }
      perf::ScopedTally t(perf::RegisterTally("Adapt/UpdateSolution", Timer::ADAPTATION));
      UpdateAfterMeshChange(*mesh.back());
    }

    // Record the adapted mesh's topology now, paired with the mesh file RebalanceMesh
    // wrote, so it matches even if the following solve does not converge (SavedAdaptedMesh
    // contract).
    if (refinement.save_adapt_mesh)
    {
      perf::ScopedTally t(perf::RegisterTally("Adapt/EntityCounts", Timer::ADAPTATION));
      mesh::CompleteMeshEntityCounts(*mesh.back(), mesh_counts);
      if (mesh_counts.valid)
      {
        SaveMetadata(mesh_counts);
      }
    }

    // Print statistics (element counts, size h, and shape regularity kappa) for the
    // newly-refined mesh so the evolution of mesh quality under AMR is visible.
    {
      perf::ScopedTally t(perf::RegisterTally("Adapt/MeshInfo", Timer::ADAPTATION));
      mesh::PrintMeshInfo(*mesh.back(), iodata, /*full=*/false);
    }

    // Release the memory freed by the previous solve and the mesh adaptation before the
    // next solve.
    memory_reporting::TrimHeap();

    // Solve + estimate.
    Mpi::Print("\nProceeding with solve/estimate iteration {}...\n", it + 1);
    const auto prev_ntdof = ntdof;
    final_amr_solve_ = (it >= refinement.max_it);
    std::tie(indicators, ntdof) = Solve(mesh);
    if (!solve_converged_)
    {
      // Keep the previous converged iteration for the summary/CSVs (restore its DOF count);
      // the refined mesh file and its topology (recorded above) describe the failed solve.
      Mpi::Warning(
          comm,
          "Solve did not converge after refinement iteration {:d}; halting AMR and "
          "keeping the last converged iteration!\n",
          it);
      ntdof = prev_ntdof;
      break;
    }
    err = indicators.Norml2(comm);
    err_computed = ComputeErrorEstimation();
    if (err_computed)
    {
      err_last = err;
      ntdof_last = ntdof;
    }

    // Record that this AMR iteration has completed; the Solve above has already written all
    // of its postprocessing output. The 1-based index (it + 1, since the initial solve is
    // iteration 1) matches the "iterationXX" archive subdirectory and signals completion
    // via palace.json without parsing the log.
    SaveAdaptationIteration(it + 1);
  }

  // Adaptation stopped after a solve with tolerances meant for intermediate iterations:
  // solve again on the final mesh with the final ones.
  if (use_amr && solve_converged_ && SolvedWithIntermediateTolerances())
  {
    Mpi::Print("\nRepeating the solve on the final mesh with the tolerances of the final "
               "adaptation iteration...\n");
    final_amr_solve_ = true;
    std::tie(indicators, ntdof) = Solve(mesh);
    MFEM_VERIFY(solve_converged_, "Solve on the final mesh did not converge!");
    if (ComputeErrorEstimation())
    {
      err = indicators.Norml2(comm);
    }
  }

  // Complete the background write of the last adapted mesh, if any.
  mesh::FinishMeshOutput();

  if (use_amr)
  {
    // The error indicator of the solve after the last allowed refinement is computed only
    // on request: report the last computed one instead.
    const std::string err_str =
        err_computed ? fmt::format("{:.3e}", err)
                     : std::string("not computed (see AlwaysComputeErrorEstimation)");
    const std::string err_last_str =
        err_computed ? std::string()
                     : fmt::format(" Indicator norm before the last refinement = {:.3e}, "
                                   "global unknowns = {:d}\n",
                                   err_last, ntdof_last);
    Mpi::Print("\nCompleted {:d} iteration{} of adaptive mesh refinement (AMR):\n"
               " Indicator norm = {}, global unknowns = {:d}\n{}"
               " Max. iterations = {:d}, tol. = {:.3e}{}\n",
               it, (it == 1 ? "" : "s"), err_str, ntdof, err_last_str, refinement.max_it,
               refinement.tol,
               (refinement.max_size > 0
                    ? ", max. size = " + std::to_string(refinement.max_size)
                    : ""));
  }
}

void BaseSolver::SaveMetadata(const FiniteElementSpaceHierarchy &fespaces) const
{
  const auto &fespace = fespaces.GetFinestFESpace();
  HYPRE_BigInt ne = fespace.GetParMesh().GetNE();
  Mpi::GlobalSum(1, &ne, fespace.GetComm());
  std::vector<HYPRE_BigInt> ndofs(fespaces.GetNumLevels());
  for (std::size_t l = 0; l < fespaces.GetNumLevels(); l++)
  {
    ndofs[l] = fespaces.GetFESpaceAtLevel(l).GlobalTrueVSize();
  }
  if (perf::Verification())
  {
    std::vector<long> tdofs(fespaces.GetNumLevels());
    for (std::size_t l = 0; l < fespaces.GetNumLevels(); l++)
    {
      tdofs[l] = fespaces.GetFESpaceAtLevel(l).GetTrueVSize();
    }
    perf::RecordPartitionHash(fespace.GetParMesh(), tdofs);
  }
  if (root)
  {
    json meta = LoadMetadata(post_dir);
    meta["Problem"]["MeshElements"] = ne;
    meta["Problem"]["DegreesOfFreedom"] = ndofs.back();
    meta["Problem"]["MultigridDegreesOfFreedom"] = ndofs;
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::SaveAdaptationIteration(int iteration) const
{
  if (root)
  {
    json meta = LoadMetadata(post_dir);
    meta["Problem"]["Iteration"] = iteration;
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::SaveMetadata(const mesh::MeshEntityCounts &counts) const
{
  // Unlike the other SaveMetadata overloads (called on every rank, some running MPI
  // collectives before writing), this one is invoked on the root rank only, since
  // MeshEntityCounts::valid is set only on root. It must contain no MPI-collective calls.
  if (root)
  {
    json meta = LoadMetadata(post_dir);
    json &saved = meta["SavedAdaptedMesh"];
    saved["Dimension"] = counts.dim;
    saved["TrueVertices"] = counts.true_vertices;
    saved["TrueEdges"] = counts.true_edges;
    // Per-geometry counts emit only the geometries that are present; a missing key means
    // zero by contract. TrueFaces is omitted entirely in 2D (the map is empty there).
    if (!counts.true_faces.empty())
    {
      json faces = json::object();
      for (const auto &[geom, count] : counts.true_faces)
      {
        faces[GeometryKey(geom)] = count;
      }
      saved["TrueFaces"] = faces;
    }
    json cells = json::object();
    for (const auto &[geom, count] : counts.cells)
    {
      cells[GeometryKey(geom)] = count;
    }
    saved["Cells"] = cells;
    saved["DomainAttributes"] = counts.domain_attributes;
    saved["BoundaryAttributes"] = counts.boundary_attributes;
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::ReportPerformance(MPI_Comm comm) const
{
  BlockTimer::Finalize(comm);
  const auto &res = perf::GetResults();
  auto ToMemoryStats = [](const char *label, const perf::Stats &s)
  {
    return memory_reporting::MemoryStats{label, static_cast<long>(s.min),
                                         static_cast<long>(s.max), static_cast<long>(s.sum),
                                         s.avg};
  };
  Mpi::Print(comm, "\n");
  memory_reporting::PrintMemoryUsage(comm,
                                     ToMemoryStats("peak per-rank", res.cum_peak_mem));
  memory_reporting::PrintMemoryUsage(comm,
                                     ToMemoryStats("peak per-node", res.cum_peak_node_mem));
  BlockTimer::Print(comm);
  if (root)
  {
    json meta = LoadMetadata(post_dir);
    perf::WriteJson(meta);
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::SaveMetadata(const PortExcitations &excitation_helper) const
{
  if (root)
  {
    nlohmann::json meta = LoadMetadata(post_dir);
    meta["Excitations"] = excitation_helper;
    WriteMetadata(post_dir, meta);
  }
}

}  // namespace palace
