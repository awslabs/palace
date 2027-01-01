// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "driver.hpp"

#include <fstream>
#include <memory>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <nlohmann/json.hpp>
#include "drivers/basesolver.hpp"
#include "drivers/boundarymodesolver.hpp"
#include "drivers/drivensolver.hpp"
#include "drivers/eigensolver.hpp"
#include "drivers/electrostaticsolver.hpp"
#include "drivers/magnetostaticsolver.hpp"
#include "drivers/transientsolver.hpp"
#include "fem/mesh.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/outputfile.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

std::unique_ptr<BaseSolver> MakeSolver(const IoData &iodata, bool root, int size,
                                       int omp_threads, const char *git_tag)
{
  switch (iodata.problem.type)
  {
    case ProblemType::DRIVEN:
      return std::make_unique<DrivenSolver>(iodata, root, size, omp_threads, git_tag);
    case ProblemType::EIGENMODE:
      return std::make_unique<EigenSolver>(iodata, root, size, omp_threads, git_tag);
    case ProblemType::ELECTROSTATIC:
      return std::make_unique<ElectrostaticSolver>(iodata, root, size, omp_threads,
                                                   git_tag);
    case ProblemType::MAGNETOSTATIC:
      return std::make_unique<MagnetostaticSolver>(iodata, root, size, omp_threads,
                                                   git_tag);
    case ProblemType::TRANSIENT:
      return std::make_unique<TransientSolver>(iodata, root, size, omp_threads, git_tag);
    case ProblemType::BOUNDARYMODE:
      return std::make_unique<BoundaryModeSolver>(iodata, root, size, omp_threads, git_tag);
  }
  return nullptr;
}

// Axisymmetric (r, z) interpretation (config::ModelData::axisymmetric): the mesh must be
// two-dimensional and lie in the half-plane x >= 0 (a tolerance of the mesh's own length
// scale absorbs roundoff of nodes generated on the axis).
void VerifyAxisymmetricMesh(mfem::ParMesh &mesh)
{
  MFEM_VERIFY(mesh.Dimension() == 2 && mesh.SpaceDimension() == 2,
              "Model.Axisymmetric requires a two-dimensional (r, z) mesh, not (dim, "
              "space_dim) = ("
                  << mesh.Dimension() << ", " << mesh.SpaceDimension() << ")!");
  mfem::Vector bbmin, bbmax;
  mesh.GetBoundingBox(bbmin, bbmax, 2);
  double extent = std::max(bbmax[0] - bbmin[0], bbmax[1] - bbmin[1]);
  double xmin = mfem::infinity();
  const auto *nodes = mesh.GetNodes();
  if (nodes)
  {
    const auto *fespace = nodes->FESpace();
    for (int i = 0; i < fespace->GetNDofs(); i++)
    {
      xmin = std::min(xmin, (*nodes)(fespace->DofToVDof(i, 0)));
    }
  }
  else
  {
    for (int i = 0; i < mesh.GetNV(); i++)
    {
      xmin = std::min(xmin, mesh.GetVertex(i)[0]);
    }
  }
  Mpi::GlobalMin(1, &xmin, mesh.GetComm());
  Mpi::GlobalMax(1, &extent, mesh.GetComm());
  MFEM_VERIFY(
      xmin >= -1.0e-12 * extent,
      "Model.Axisymmetric requires every mesh node to satisfy x = r >= 0 (found x = "
          << xmin << ")!");
}

std::vector<std::unique_ptr<Mesh>> LoadMesh(IoData &iodata, MPI_Comm comm,
                                            const BaseSolver &solver)
{
  std::vector<std::unique_ptr<Mesh>> mesh;
  BlockTimer bt(Timer::INIT);
  auto *velocities = solver.GetDesignVelocities();
  auto smesh = mesh::Load(iodata, comm, true, velocities);
  solver.Preprocess(iodata, smesh, comm);
  std::vector<std::unique_ptr<mfem::ParMesh>> mfem_mesh;
  mfem_mesh.push_back(mesh::Partition(iodata, std::move(smesh), comm,
                                      /*try_single_rank_direct=*/true, velocities));
  mesh::RefineMesh(iodata, mfem_mesh, velocities);
  const std::string curved_mesh_line =
      SurfaceResponseCurvedMeshLine(iodata, *mfem_mesh.back());
  if (!curved_mesh_line.empty())
  {
    Mpi::Print(comm, "\n{}", curved_mesh_line);
  }
  Mpi::Print(comm, "\n");
  memory_reporting::PrintMemoryUsage(comm, memory_reporting::GetCurrentMemoryStats(comm));
  memory_reporting::PrintMemoryUsage(comm,
                                     memory_reporting::GetCurrentNodeMemoryStats(comm));
  for (auto &m : mfem_mesh)
  {
    if (iodata.model.axisymmetric)
    {
      VerifyAxisymmetricMesh(*m);
    }
    mesh.push_back(std::make_unique<Mesh>(std::move(m)));
    mesh.back()->SetAxisymmetric(iodata.model.axisymmetric);
  }
  if (iodata.model.axisymmetric)
  {
    Mpi::Print(comm, "\nAxisymmetric (r, z) model: x = r >= 0, every integral carries the "
                     "revolution measure 2 pi r\n");
  }
  return mesh;
}

}  // namespace

void Run(IoData &iodata, MPI_Comm comm, int omp_threads, const char *git_tag)
{
  const bool world_root = Mpi::Root(comm);
  const int world_size = Mpi::Size(comm);

  // The configuration against its response library, before the mesh (a stop here costs
  // seconds, not the mesh load).
  CheckResponseLibraryAtLoad(iodata, comm, false);
  auto solver = MakeSolver(iodata, world_root, world_size, omp_threads, git_tag);
  MFEM_VERIFY(solver, "Unknown problem type in palace::Run!");

  auto mesh = LoadMesh(iodata, comm, *solver);
  solver->SolveEstimateMarkRefine(mesh);

  auto peak_mem = memory_reporting::GetPeakMemoryStats(comm);
  auto peak_node_mem = memory_reporting::GetPeakNodeMemoryStats(comm);
  Mpi::Print(comm, "\n");
  memory_reporting::PrintMemoryUsage(comm, peak_mem);
  memory_reporting::PrintMemoryUsage(comm, peak_node_mem);
  BlockTimer::Finalize(comm);
  BlockTimer::Print(comm);
  solver->SaveMetadata(BlockTimer::GlobalTimer());
  solver->SaveMetadata(peak_mem);
  solver->SaveMetadata(peak_node_mem);
  solver->SaveLibraryMismatchMetadata();
  Mpi::Print(comm, "\n");
}

std::string SurfaceResponsePreflightKey(const IoData &iodata)
{
  const bool electrostatic = iodata.problem.type == ProblemType::ELECTROSTATIC;
  const auto &request = electrostatic ? iodata.solver.electrostatic.response_correction
                                      : iodata.solver.surface_response_correction;
  if (!request || !request->preflight_only)
  {
    return {};
  }
  return electrostatic ? "Solver.Electrostatic.ResponseCorrection.PreflightOnly"
                       : "Solver.SurfaceResponseCorrection.PreflightOnly";
}

std::string SurfaceResponseCurvedMeshLine(const IoData &iodata, const mfem::ParMesh &mesh)
{
  const auto &request = iodata.problem.type == ProblemType::ELECTROSTATIC
                            ? iodata.solver.electrostatic.response_correction
                            : iodata.solver.surface_response_correction;
  const int max_it = iodata.model.refinement.max_it;
  // A BoundaryMode problem keeps no identification across rounds (its driver passes no
  // response_geometry): the correction identifies every round's mesh again, so no line.
  if (iodata.problem.type == ProblemType::BOUNDARYMODE || !request ||
      !request->IsAutomatic() || max_it <= 0)
  {
    return {};
  }
  // The test of a curved mesh the correction uses (first_order_mesh in its construction).
  int order = mesh.GetNodes() ? mesh.GetNodes()->FESpace()->GetMaxElementOrder() : 0;
  Mpi::GlobalMax(1, &order, mesh.GetComm());
  if (order < 2)
  {
    return {};
  }
  return fmt::format(
      "Curved mesh with adaptive rounds: the mesh geometry is of order {:d} "
      "(Model.RemoveCurvature is not set), the surface-response correction identifies the "
      "metal edges from the mesh, and Model.Refinement.MaxIts = {:d}.\n"
      "Each adaptive round puts its new nodes on the curved metal edges, away from the "
      "straight edges the correction identified on the first mesh, so the corrected "
      "participations can change between rounds for this reason alone.\n"
      "To keep one metal edge in every round, set \"Model\": {{\"RemoveCurvature\": "
      "true}}, or refine the starting mesh instead of using adaptive rounds.\n",
      order, max_it);
}

int RunSurfaceResponsePreflight(IoData &iodata, MPI_Comm comm, int omp_threads,
                                const char *git_tag)
{
  CheckResponseLibraryAtLoad(iodata, comm, true);
  auto solver = MakeSolver(iodata, Mpi::Root(comm), Mpi::Size(comm), omp_threads, git_tag);
  MFEM_VERIFY(solver, "Unknown problem type in surface-response preflight!");
  auto mesh = LoadMesh(iodata, comm, *solver);
  MFEM_VERIFY(!mesh.empty(), "Surface-response preflight produced no mesh!");
  const auto outcome = WriteSurfaceResponseRequirements(
      iodata, *mesh.back(),
      (fs::path(iodata.problem.output) / "surface-response-requirements.json").string());
  return FinishSurfaceResponsePreflight(iodata, *solver, mesh, outcome);
}

int FinishSurfaceResponsePreflight(IoData &iodata, const BaseSolver &solver,
                                   std::vector<std::unique_ptr<Mesh>> &mesh,
                                   const SurfaceResponsePreflightOutcome &outcome)
{
  MPI_Comm comm = mesh.back()->GetComm();
  // The tolerated library mismatches (final after the requirements' substrate check).
  solver.SaveLibraryMismatchMetadata();
  auto &request = iodata.problem.type == ProblemType::ELECTROSTATIC
                      ? iodata.solver.electrostatic.response_correction
                      : iodata.solver.surface_response_correction;
  MFEM_VERIFY(request, "Surface-response preflight requires a response correction!");
  // CUT-PLAN step 4b (lane v1step4b; the supervisor's ruling R1): a solve-form run stops
  // before its census here; the census is not built and the exit status is the manifest's.
  std::string refusal = SurfaceResponsePreflightCensusRefusal(outcome, *request);
  const auto policy = request->geometry_failure_policy;
  // The supervisor's ruling (B): where the census would be built, a model the operator's
  // matrix step refuses (predicted by that step's own test on the matrices it reads).
  if (refusal.empty() && (outcome.fail_closed_summary.empty() || !policy))
  {
    refusal = SurfaceResponsePreflightModelRefusal(outcome, iodata, comm);
  }
  if (!outcome.fail_closed_summary.empty())
  {
    // The supervisor's rulings (b) and R2 (2026-11-25): today's FailClosed line first;
    // with GeometryFailurePolicy absent (the preflight fails closed by default while a
    // solve-form run records raw, its own default, and reaches its census) the census is
    // then built as that run builds it; an explicit FailClosed (a solve form aborts too)
    // builds none.
    std::string written;
    for (const auto &file : outcome.written)
    {
      written += (written.empty() ? "" : " and ") + file;
    }
    Mpi::Print(
        comm,
        "\nSurface-response preflight ended: GeometryFailurePolicy FailClosed with {}; "
        "written: {} (written in full); exit status {:d}\n",
        outcome.fail_closed_summary, written,
        kSurfaceResponsePreflightFailClosedExitStatus);
    if (policy)
    {
      solver.ReportResolutionCensusNotEvaluated(
          comm, "Resolution census: not evaluated (GeometryFailurePolicy \"FailClosed\" "
                "is set); \"GeometryFailurePolicy\": \"RecordRaw\" gives it");
    }
    else if (!refusal.empty())
    {
      solver.ReportResolutionCensusNotEvaluated(comm, refusal);
    }
    else
    {
      const auto census =
          solver.PreflightResolutionCensus(mesh, false, outcome.response_geometry);
      if (census.evaluated)
      {
        Mpi::Print(
            comm,
            "The resolution census above was built as a solve-form run builds it "
            "(GeometryFailurePolicy RecordRaw, the default of a solve: raw recorded for "
            "the failed geometry, {:d} feature(s))\n",
            census.fallback_features);
      }
    }
    return kSurfaceResponsePreflightFailClosedExitStatus;
  }
  if (!refusal.empty())
  {
    solver.ReportResolutionCensusNotEvaluated(comm, refusal);
  }
  else
  {
    // CUT-PLAN step 4b (lane v1step4b): the resolution census of the first mesh, as a
    // corrected run computes it before its first solve (no system matrix is assembled and
    // nothing is solved; a wave port's boundary-mode matrices are built with the space
    // operator). An explicit FailClosed (ruling R1, G3): the census operator is built under
    // RecordRaw, which takes the same branches, and a fallback it records ends the census.
    const bool fail_closed =
        policy && *policy == config::ElectrostaticSolverData::ResponseCorrectionData::
                                 GeometryFailurePolicy::FAIL_CLOSED;
    if (fail_closed)
    {
      request->geometry_failure_policy = config::ElectrostaticSolverData::
          ResponseCorrectionData::GeometryFailurePolicy::RECORD_RAW;
    }
    solver.PreflightResolutionCensus(mesh, fail_closed, outcome.response_geometry);
    request->geometry_failure_policy = policy;
  }

  // Preserve the same structured timing and memory metadata as an ordinary solve so
  // geometry-only preflight benchmarks do not need to scrape formatted terminal output.
  const auto peak_mem = memory_reporting::GetPeakMemoryStats(comm);
  const auto peak_node_mem = memory_reporting::GetPeakNodeMemoryStats(comm);
  Mpi::Print(comm, "\n");
  memory_reporting::PrintMemoryUsage(comm, peak_mem);
  memory_reporting::PrintMemoryUsage(comm, peak_node_mem);
  BlockTimer::Finalize(comm);
  BlockTimer::Print(comm);
  solver.SaveMetadata(BlockTimer::GlobalTimer());
  solver.SaveMetadata(peak_mem);
  solver.SaveMetadata(peak_node_mem);
  Mpi::Print(comm, "\n");
  return 0;
}

void RunMeshStatistics(IoData &iodata, MPI_Comm comm, int omp_threads, const char *git_tag)
{
  auto solver = MakeSolver(iodata, Mpi::Root(comm), Mpi::Size(comm), omp_threads, git_tag);
  MFEM_VERIFY(solver, "Unknown problem type in mesh statistics!");
  auto mesh = LoadMesh(iodata, comm, *solver);
  MFEM_VERIFY(!mesh.empty(), "Mesh statistics preprocessing produced no mesh!");
  mfem::H1_FECollection collection(iodata.solver.order, mesh.back()->Dimension());
  mfem::ParFiniteElementSpace space(&mesh.back()->Get(), &collection);
  const auto dofs = space.GlobalTrueVSize();
  const auto elements = mesh.back()->Get().GetGlobalNE();
  if (Mpi::Root(comm))
  {
    const nlohmann::json data = {
        {"Version", 1},
        {"Scope", "Configured mesh after normal preprocessing and initial refinement"},
        {"Mesh", iodata.model.mesh},
        {"Order", iodata.solver.order},
        {"Ranks", Mpi::Size(comm)},
        {"GlobalElements", elements},
        {"H1TrueDOFs", dofs},
        // null when unset (the default crack set of GetMeshCrackAttributes applies).
        {"CrackInternalBoundaryElements",
         iodata.model.crack_bdr_elements ? nlohmann::json(*iodata.model.crack_bdr_elements)
                                         : nlohmann::json(nullptr)},
        {"RefineCrackElements", iodata.model.refine_crack_elements}};
    const auto path = fs::path(iodata.problem.output) / "mesh-statistics.json";
    WriteOutputFile(path, [&](std::ostream &output) { output << data.dump(2) << '\n'; });
    Mpi::Print(comm, "Post-preprocessing H1 DOFs: {}, elements: {}\n", dofs, elements);
  }
}

}  // namespace palace
