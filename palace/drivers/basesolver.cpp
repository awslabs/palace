// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "basesolver.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <numbers>
#include <utility>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "drivers/transientsolver.hpp"
#include "fem/errorindicator.hpp"
#include "fem/fespace.hpp"
#include "fem/mesh.hpp"
#include "linalg/ksp.hpp"
#include "models/domainpostoperator.hpp"
#include "models/materialoperator.hpp"
#include "models/portexcitations.hpp"
#include "models/postoperator.hpp"
#include "models/spaceoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/dorfler.hpp"
#include "utils/filesystem.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/nodalfields.hpp"
#include "utils/outputdir.hpp"
#include "utils/tablecsv.hpp"
#include "utils/timer.hpp"

namespace palace
{

using json = nlohmann::json;

static double CsvValue(double x)
{
  return std::isfinite(x)
             ? std::stod(fmt::format("{:.{}e}", x, ColumnOptions{}.float_precision))
             : x;
}

static json ReportValue(const json &value)
{
  return value.is_number_float() ? json(CsvValue(value.get<double>())) : value;
}

static json GroupFailures(const std::vector<json> &convergence_failures)
{
  json groups = json::array();
  // Keep columns in solve order. Each check has the same fields for every row.
  for (const auto &failure : convergence_failures)
  {
    const auto &check = failure.at("Check");
    auto it = std::find_if(groups.begin(), groups.end(),
                           [&](const auto &g) { return g.at("Check") == check; });
    if (it == groups.end())
    {
      groups.push_back({{"Check", check}, {"Output", json::object()}});
      it = std::prev(groups.end());
    }
    for (const auto &[key, value] : failure.at("Output").items())
    {
      (*it)["Output"][key].push_back(ReportValue(value));
    }
    for (const auto &[key, value] : failure.items())
    {
      if (key != "Check" && key != "Output")
      {
        (*it)[key].push_back(ReportValue(value));
      }
    }
  }
  for (auto &group : groups)
  {
    if (group.contains("Tolerance"))
    {
      auto &tols = group["Tolerance"];
      if (std::all_of(tols.begin(), tols.end(),
                      [&](const auto &v) { return v == tols.front(); }))
      {
        tols = json(tols.front());
      }
    }
  }
  return groups;
}

fs::path SaveIteration(MPI_Comm comm, const fs::path &output_dir, int step, int width,
                       const fs::path &keep)
{
  BlockTimer bt(Timer::IO);
  Mpi::Barrier(comm);  // Wait for all processes to write postprocessing files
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
          else if (fname.ends_with("_resolved.json") || path.filename() == keep.filename())
          {
            // The resolved configuration and the exported mesh are global records of the
            // run, not per-iteration output. Leave them in the top-level output folder
            // rather than moving them into an iteration subfolder and symlinking back.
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
  return step_output;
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
  // Replaced through a temporary file, so a concurrent reader (e.g. an external monitor
  // polling palace.json mid-run) never observes a partial file.
  WriteOutputFile(post_dir / "palace.json",
                  [&](std::ostream &fo) { fo << meta.dump(2) << '\n'; });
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

// Adaptive mesh refinement keeps the PML of the initial mesh: the element sizes of the PML
// blocks, from which their automatic conductivities are computed, are those of the initial
// mesh in every iteration, also where the refinement splits PML elements (as conforming
// refinement does to keep the mesh conforming, even with "AllowRefinement": false).
void KeepPMLElementSize(const IoData &iodata, Mesh &mesh)
{
  if (iodata.domains.pml.empty() || (iodata.problem.type != ProblemType::DRIVEN &&
                                     iodata.problem.type != ProblemType::EIGENMODE))
  {
    return;
  }
  const MaterialOperator mat_op(iodata, mesh);
  for (const auto &layer : mat_op.GetPMLLayers())
  {
    mesh.SetPMLElementSize(layer.GetAttributes(), layer.GetStretch().element_size);
  }
}

int MaskPMLRefinementIndicators(const IoData &iodata, const mfem::ParMesh &mesh, Vector &e)
{
  MFEM_VERIFY(e.Size() == mesh.GetNE(),
              "Error indicator size does not match the number of local mesh elements!");
  const int attr_max = mesh.attributes.Size() ? mesh.attributes.Max() : 0;
  if (attr_max == 0)
  {
    return 0;
  }

  mfem::Array<int> marker(attr_max);
  marker = 0;
  for (const auto &pml : iodata.domains.pml)
  {
    if (pml.allow_refinement)
    {
      continue;
    }
    for (auto attr : pml.attributes)
    {
      if (attr > 0 && attr <= attr_max)
      {
        marker[attr - 1] = 1;
      }
    }
  }

  int masked = 0;
  auto *E = e.HostReadWrite();
  for (int i = 0; i < mesh.GetNE(); i++)
  {
    const int attr = mesh.GetAttribute(i);
    if (attr > 0 && attr <= marker.Size() && marker[attr - 1])
    {
      E[i] = 0.0;
      masked++;
    }
  }
  return masked;
}

}  // namespace

BaseSolver::BaseSolver(const IoData &iodata, bool root, int size, int num_thread,
                       const char *git_tag)
  : iodata(iodata), post_dir(iodata.problem.output), root(root)
{
  if (!iodata.sensitivity.velocities.empty())
  {
    design_velocities = std::make_unique<mesh::NodalFields>();
  }

  // Initialize simulation metadata for this simulation.
  if (root)
  {
    json meta;
    if (iodata.problem.type == ProblemType::DRIVEN && iodata.solver.driven.restart > 1 &&
        fs::exists(post_dir / "palace.json"))
    {
      restart_failures = LoadMetadata(post_dir).value("ConvergenceFailures", json::array());
    }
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

BaseSolver::~BaseSolver() = default;

void BaseSolver::Preprocess(IoData &iodata, std::unique_ptr<mfem::Mesh> &smesh,
                            MPI_Comm comm) const
{
  if (!(iodata.model.Lc > 0.0))
  {
    iodata.model.Lc = mesh::ComputeReferenceLength(smesh, comm);
    if (!iodata.sensitivity.empty() && smesh && smesh->Dimension() == 2 &&
        (iodata.problem.type == ProblemType::ELECTROSTATIC ||
         iodata.problem.type == ProblemType::MAGNETOSTATIC))
    {
      Mpi::Warning(
          comm,
          "In 2D, the capacitances and inductances depend on config[\"Model\"][\"Lc\"], "
          "by default the largest extent of the mesh, which their sensitivities "
          "hold fixed: set it for them to be those of simulations on morphed "
          "meshes!\n");
    }
  }
  iodata.NondimensionalizeInputs(smesh);
}

bool BaseSolver::ContinueAdaptation(int it, long long int ntdof, double err) const
{
  // Stop when out of iterations, out of unknowns if a limit was set, or below the
  // tolerance.
  const auto &refinement = iodata.model.refinement;
  return it < refinement.max_it &&
         !(refinement.max_size > 0 && ntdof > refinement.max_size) && err >= refinement.tol;
}

void BaseSolver::SolveEstimateMarkRefine(std::vector<std::unique_ptr<Mesh>> &mesh) const
{
  const auto &refinement = iodata.model.refinement;
  const bool use_amr = [&]()
  {
    if (refinement.max_it > 0 && iodata.problem.type == ProblemType::TRANSIENT)
    {
      Mpi::Warning("AMR is not currently supported for transient simulations!\n");
      return false;
    }
    return (refinement.max_it > 0);
  }();
  if (use_amr && mesh.size() > 1)
  {
    Mpi::Print("\nFlattening mesh sequence:\n AMR will start from the final mesh in "
               "the sequence of a priori refinements\n");
    mesh.erase(mesh.begin(), mesh.end() - 1);
  }
  MPI_Comm comm = mesh.back()->GetComm();
  if (use_amr)
  {
    KeepPMLElementSize(iodata, *mesh.back());
  }

  auto publish_failures = [&]()
  {
    if (root && (solve_converged_ || !convergence_failures.empty()))
    {
      json meta = LoadMetadata(post_dir);
      meta["ConvergenceFailures"] = GroupFailures(convergence_failures);
      WriteMetadata(post_dir, meta);
      convergence_failures.clear();
    }
  };

  // Perform initial solve and estimation.
  auto [indicators, ntdof] = Solve(mesh);
  publish_failures();
  MFEM_VERIFY(solve_converged_,
              "Initial solve did not converge; no converged result to fall back on!");
  auto BuildRefinementIndicators = [&](const ErrorIndicator &current_indicators)
  {
    // A solve which estimates no error, such as a boundary mode solve whose requested modes
    // are not propagating, returns an empty indicator: there is nothing to mask, and its
    // zero norm ends the adaptation.
    Vector refinement_indicators(current_indicators.Local());
    int masked =
        (current_indicators.NumSamples() > 0)
            ? MaskPMLRefinementIndicators(iodata, *mesh.back(), refinement_indicators)
            : 0;
    Mpi::GlobalSum(1, &masked, comm);
    return std::pair{std::move(refinement_indicators), masked};
  };
  auto [refinement_indicators, masked_pml_elements] = BuildRefinementIndicators(indicators);
  double err = linalg::Norml2(comm, refinement_indicators);

  // True topological entity counts of the final adapted mesh.
  mesh::MeshEntityCounts mesh_counts;

  // Main AMR loop.
  int it = 0;
  while (use_amr && ContinueAdaptation(it, ntdof, err))
  {
    // Print timing summary.
    Mpi::Print(comm, "\nCumulative timing statistics:\n");
    BlockTimer::Finalize(comm);
    BlockTimer::Print(comm);
    auto peak_mem = memory_reporting::GetPeakMemoryStats(comm);
    auto peak_node_mem = memory_reporting::GetPeakNodeMemoryStats(comm);
    memory_reporting::PrintMemoryUsage(comm, peak_mem);
    memory_reporting::PrintMemoryUsage(comm, peak_node_mem);
    SaveMetadata(BlockTimer::GlobalTimer());
    SaveMetadata(peak_mem);
    SaveMetadata(peak_node_mem);

    BlockTimer bt(Timer::ADAPTATION);
    Mpi::Print("\nAdaptive mesh refinement (AMR) iteration {:d}:\n"
               " Indicator norm = {:.3e}, global unknowns = {:d}\n"
               " Max. iterations = {:d}, tol. = {:.3e}{}\n",
               ++it, err, ntdof, refinement.max_it, refinement.tol,
               (refinement.max_size > 0
                    ? ", max. size = " + std::to_string(refinement.max_size)
                    : ""));

    // Optionally save off the previous solution, then record it as completed. The index is
    // written only once the "iterationXX" archive is complete, so a reader of palace.json
    // never sees an iteration whose output is still being moved.
    if (refinement.save_adapt_iterations)
    {
      const auto exported_mesh = iodata.model.export_prerefined_mesh
                                     ? mesh::PreprocessedMeshPath(iodata)
                                     : fs::path();
      SaveAdaptationIteration(
          it, SaveIteration(comm, post_dir, it,
                            1 + static_cast<int>(std::log10(refinement.max_it)),
                            exported_mesh));
    }
    else
    {
      SaveAdaptationIteration(it);
    }

    // Mark.
    if (masked_pml_elements > 0)
    {
      Mpi::Print(" {:d} PML element{} not marked for refinement\n", masked_pml_elements,
                 masked_pml_elements == 1 ? "" : "s");
    }
    auto marked_elements = [&comm, &refinement](const Vector &indicators)
    {
      const auto [threshold, marked_error] =
          utils::ComputeDorflerThreshold(comm, indicators, refinement.update_fraction);
      const auto marked_elements = MarkedElements(indicators, threshold);
      const auto [glob_marked_elements, glob_elements] =
          linalg::GlobalSize2(comm, marked_elements, indicators);
      Mpi::Print(
          " Marked {:d}/{:d} elements for refinement ({:.2f}% of the error, θ = {:.2f})\n",
          glob_marked_elements, glob_elements, 100 * marked_error,
          refinement.update_fraction);
      return marked_elements;
    }(refinement_indicators);

    // Refine.
    {
      mfem::ParMesh &fine_mesh = *mesh.back();
      if (fine_mesh.Nonconforming())
      {
        AddMarkedElements(*mesh.back(), marked_elements);
      }
      const auto initial_elem_count = fine_mesh.GetGlobalNE();
      fine_mesh.GeneralRefinement(marked_elements, -1, refinement.max_nc_levels);
      if (design_velocities)
      {
        design_velocities->Update();
      }
      UpdateAfterMeshChange(*mesh.back());
      for (mfem::Array<int> extra;
           fine_mesh.Nonconforming() && AddMarkedElements(*mesh.back(), extra);
           extra.SetSize(0))
      {
        fine_mesh.GeneralRefinement(extra, -1, refinement.max_nc_levels);
        if (design_velocities)
        {
          design_velocities->Update();
        }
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
      const auto ratio_pre =
          mesh::RebalanceMesh(iodata, *mesh.back(), &mesh_counts, design_velocities.get());
      if (ratio_pre > refinement.maximum_imbalance)
      {
        const auto ratio_post = mesh::GetImbalanceRatio(*mesh.back());
        Mpi::Print(" Rebalanced mesh: Ratio {:.3f} exceeded max. allowed value {:.3f} "
                   "(new ratio = {:.3f})\n",
                   ratio_pre, refinement.maximum_imbalance, ratio_post);
      }
      mesh.back()->Update();
      UpdateAfterMeshChange(*mesh.back());
    }

    // Record the adapted mesh's topology now, paired with the mesh file RebalanceMesh
    // wrote, so it matches even if the following solve does not converge (SavedAdaptedMesh
    // contract).
    if (refinement.save_adapt_mesh)
    {
      mesh::CompleteMeshEntityCounts(*mesh.back(), mesh_counts);
      if (mesh_counts.valid)
      {
        SaveMetadata(mesh_counts);
      }
    }

    // Report the newly refined mesh. At normal verbosity the quality statistics
    // show how the mesh evolves across adaptive refinement iterations.
    mesh::PrintMeshInfo(*mesh.back(), iodata, /*full=*/false);

    // Solve + estimate.
    Mpi::Print("\nProceeding with solve/estimate iteration {}...\n", it + 1);
    const auto prev_ntdof = ntdof;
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
      convergence_failures.clear();
      ntdof = prev_ntdof;
      break;
    }
    publish_failures();
    std::tie(refinement_indicators, masked_pml_elements) =
        BuildRefinementIndicators(indicators);
    err = linalg::Norml2(comm, refinement_indicators);
  }

  // "SaveAdaptMesh" saves the mesh of the final solve. When no adaptation iteration saved
  // it (no AMR, or the initial solve already met the tolerance or the maximum size), save
  // it now, as an adapted mesh is: it differs from the input mesh when Palace refined it,
  // for example with refinement boxes.
  if (refinement.save_adapt_mesh && it == 0)
  {
    mesh::RebalanceMesh(iodata, *mesh.back(), &mesh_counts, design_velocities.get());
    mesh::CompleteMeshEntityCounts(*mesh.back(), mesh_counts);
    if (mesh_counts.valid)
    {
      SaveMetadata(mesh_counts);
    }
  }

  // The last converged solve is never archived: its output stays in post_dir. A failed
  // solve after refinement leaves iteration it as the last converged one, already recorded
  // above.
  if (solve_converged_)
  {
    SaveAdaptationIteration(it + 1);
  }

  Mpi::Print("\nCompleted {:d} iteration{} of adaptive mesh refinement (AMR):\n"
             " Indicator norm = {:.3e}, global unknowns = {:d}\n"
             " Max. iterations = {:d}, tol. = {:.3e}{}\n",
             it, (it == 1 ? "" : "s"), err, ntdof, refinement.max_it, refinement.tol,
             (refinement.max_size > 0
                  ? ", max. size = " + std::to_string(refinement.max_size)
                  : ""));
}

json BaseSolver::LinearFailure(const char *check, json output,
                               const std::array<double, 4> &norms)
{
  const auto &[res, ref, rel, abs] = norms;
  // Use the solver's effective stopping threshold, including its absolute floor.
  const double scale = ref > 0.0 ? ref : 1.0;
  return {{"Check", check},
          {"Output", std::move(output)},
          {"Error", res / scale},
          {"Tolerance", ref > 0.0 ? std::max(rel, abs / ref) : abs}};
}

// Restart counts rows in excitation-major order, including the frequency at which
// computation resumes. Keep diagnostics only for the preceding CSV rows.
void BaseSolver::RestoreFailures(const PortExcitations &excitations) const
{
  if (restart_failures.empty())
  {
    return;
  }
  const auto &driven = iodata.solver.driven;
  const double unit = iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(1.0) /
                      (2 * std::numbers::pi);
  std::map<int, std::size_t> retained;
  std::size_t remaining = driven.restart - 1;
  for (const auto &[idx, spec] : excitations)
  {
    retained[idx] = std::min(remaining, driven.sample_f.size());
    remaining -= retained[idx];
  }
  for (const auto &group : restart_failures)
  {
    const auto &output = group.at("Output");
    if (!output.contains("FrequencyGHz"))
    {
      continue;
    }
    const auto &freq = output.at("FrequencyGHz");
    for (std::size_t i = 0; i < freq.size(); ++i)
    {
      // A wave port result is shared by all excitations.
      const auto n =
          output.contains("Excitation")
              ? retained[output.at("Excitation")[i].get<int>()]
              : std::min<std::size_t>(driven.restart - 1, driven.sample_f.size());
      if (std::none_of(driven.sample_f.begin(), driven.sample_f.begin() + n,
                       [&](double w) { return CsvValue(w * unit) == freq[i]; }))
      {
        continue;
      }
      json row;
      for (const auto &[key, values] : output.items())
      {
        row["Output"][key] = values.at(i);
      }
      for (const auto &[key, values] : group.items())
      {
        if (key != "Output")
        {
          row[key] = values.is_array() ? values.at(i) : values;
        }
      }
      convergence_failures.push_back(std::move(row));
    }
  }
}

void BaseSolver::ReportWavePortFailures(SpaceOperator &space_op, int mode,
                                        std::complex<double> eigenfrequency) const
{
  space_op.GetWavePortOp().SetFailureReporter(
      [this, mode, eigenfrequency](int port, std::complex<double> omega,
                                   const WavePortData::SolveFailure &f)
      {
        if (!root || (mode && omega != eigenfrequency))
        {
          return;
        }
        json output = {{"WavePort", port}};
        if (mode)
        {
          output["Mode"] = mode;
        }
        else
        {
          output["FrequencyGHz"] = CsvValue(
              iodata.units.Dimensionalize<Units::ValueType::FREQUENCY>(omega.real()) /
              (2 * std::numbers::pi));
        }
        if (f.converged_modes < f.requested_mode)
        {
          output["Requested"] = f.requested_mode;
          output["Converged"] = f.converged_modes;
          json failure = {{"Check", "WavePortEigenmodeCount"},
                          {"Output", output},
                          {"Reason", "Requested wave port mode did not converge"}};
          if (f.fatal)
          {
            SaveAbortedSolve(failure);
            return;
          }
          convergence_failures.push_back(std::move(failure));
        }
        else if (f.failed_linear_solves &&
                 std::none_of(convergence_failures.begin(), convergence_failures.end(),
                              [&](const auto &row)
                              {
                                return row.at("Check") == "WavePortLinearSolve" &&
                                       row.at("Output") == output;
                              }))
        {
          convergence_failures.push_back(
              LinearFailure("WavePortLinearSolve", output, f.last_linear_failure));
        }
      });
}

void BaseSolver::SaveAbortedSolve(const json &failure) const
{
  if (root)
  {
    auto meta = LoadMetadata(post_dir);
    meta["AbortedSolve"] = GroupFailures({failure}).front();
    WriteMetadata(post_dir, meta);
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
  if (root)
  {
    json meta = LoadMetadata(post_dir);
    meta["Problem"]["MeshElements"] = ne;
    meta["Problem"]["DegreesOfFreedom"] = ndofs.back();
    meta["Problem"]["MultigridDegreesOfFreedom"] = ndofs;
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::SaveAdaptationIteration(int iteration, const fs::path &archive_dir) const
{
  if (root)
  {
    json meta = LoadMetadata(post_dir);
    meta["Problem"]["Iteration"] = iteration;
    if (!archive_dir.empty())
    {
      // Update the archived copy before post_dir, which is the one readers poll.
      WriteMetadata(archive_dir, meta);
    }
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

template <typename SolverType>
void BaseSolver::SaveMetadata(const SolverType &ksp) const
{
  if (root)
  {
    json meta = LoadMetadata(post_dir);
    meta["LinearSolver"]["TotalSolves"] = ksp.NumTotalMult();
    meta["LinearSolver"]["TotalIts"] = ksp.NumTotalMultIterations();
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::SaveMetadata(const Timer &timer) const
{
  if (root)
  {
    constexpr double to_mb = 1.0 / (1024.0 * 1024.0);
    auto red = BlockTimer::GetReductions();

    json meta = LoadMetadata(post_dir);
    for (int i = Timer::INIT; i < Timer::NUM_TIMINGS; i++)
    {
      std::string key(Timer::descriptions[i]);
      std::erase_if(key, isspace);
      meta["ElapsedTime"]["Durations"][key] = timer.Data(static_cast<Timer::Index>(i));
      meta["ElapsedTime"]["Counts"][key] = timer.Counts(static_cast<Timer::Index>(i));
      meta["PeakMemoryGrowthMegabytes"]["Min"][key] = red.rank_mem.min[i] * to_mb;
      meta["PeakMemoryGrowthMegabytes"]["Max"][key] = red.rank_mem.max[i] * to_mb;
      meta["PeakMemoryGrowthMegabytes"]["Sum"][key] = red.rank_mem.sum[i] * to_mb;
      meta["PeakNodeMemoryGrowthMegabytes"]["Min"][key] = red.node_mem.min[i] * to_mb;
      meta["PeakNodeMemoryGrowthMegabytes"]["Max"][key] = red.node_mem.max[i] * to_mb;
      meta["PeakNodeMemoryGrowthMegabytes"]["Sum"][key] = red.node_mem.sum[i] * to_mb;
    }
    WriteMetadata(post_dir, meta);
  }
}

void BaseSolver::SaveMetadata(const memory_reporting::MemoryStats &peak_memory) const
{
  if (root)
  {
    constexpr double to_mb = 1.0 / (1024.0 * 1024.0);
    json meta = LoadMetadata(post_dir);

    // Determine key name based on whether this is per-node or per-rank stats
    std::string key = (peak_memory.label.find("per-node") != std::string::npos)
                          ? "PeakNodeMemoryMegabytes"
                          : "PeakMemoryMegabytes";

    meta[key]["Min"] = peak_memory.min * to_mb;
    meta[key]["Max"] = peak_memory.max * to_mb;
    meta[key]["Average"] = peak_memory.avg * to_mb;
    meta[key]["Total"] = peak_memory.sum * to_mb;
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

template void BaseSolver::SaveMetadata<KspSolver>(const KspSolver &) const;
template void BaseSolver::SaveMetadata<ComplexKspSolver>(const ComplexKspSolver &) const;

}  // namespace palace
