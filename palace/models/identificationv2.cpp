// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2.hpp"

#include <array>
#include <chrono>
#include <cstdint>
#include <fmt/format.h>
#include <nlohmann/json.hpp>
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2statement.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/outputdir.hpp"

namespace palace::identv2
{

namespace
{

// The passes of the seam in this process, each dumped as its own iteration<k> (ruling
// P0-R5: an adaptive run passes once, so a run dumps iteration1).
int seam_passes = 0;

// The edge stage's lines (root only): what was gathered and what it cost, the tolerance,
// and the sub-edges by class with the information rows of the array core.
void PrintEdgeStage(MPI_Comm comm, const EdgeStageResult &stage, double seconds)
{
  const EdgeClassification &c = stage.classification;
  std::array<std::int64_t, 9> by_class{};
  for (const auto k : c.edge_class)
  {
    by_class[k]++;
  }
  for (const auto k : c.diel_class)
  {
    by_class[k]++;
  }
  Mpi::Print(comm,
             "IDENTIFICATION v2: edge stage: {:d} triangles ({:d} B) gathered on the root "
             "from {:d} ranks; root memory {:d} B before; process high-water mark {:d} B "
             "before, {:d} B after; {:.2f} s\n",
             stage.triangles, stage.gathered_bytes, Mpi::Size(comm),
             stage.root_memory_before, stage.root_high_water_before,
             stage.root_high_water_after, seconds);
  Mpi::Print(comm,
             "IDENTIFICATION v2: X = {:.17g}, R = {:.17g}, tol = {:.17g} (nondimensional); "
             "{:d} welded nodes, {:d} sub-edges\n",
             stage.X, stage.R, FilterTolerance(stage.X, stage.R), c.node.size(),
             c.edge.size());
  Mpi::Print(comm,
             "IDENTIFICATION v2: sub-edges by class: S {:d}, P {:d}, C {:d}, W {:d}, "
             "UNDECIDED {:d}, INTERIOR {:d}, NONE {:d}; dielectric DIEL {:d}, "
             "DIEL-UNDECIDED {:d}\n",
             by_class[kClassS], by_class[kClassP], by_class[kClassC], by_class[kClassW],
             by_class[kClassUndecided], by_class[kClassInterior], by_class[kClassNone],
             by_class[kClassDiel], by_class[kClassDielUndecided]);
  Mpi::Print(comm,
             "IDENTIFICATION v2: triangles dropped: {:d} degenerate, {:d} untagged faces "
             "equal to a boundary triangle; {:d} merged ({:d} of different attributes); "
             "{:d} edges whose metal faces differ in attribute; quadrilateral faces left "
             "out: {:d} metal, port or truncation, {:d} other\n",
             c.degenerate_dropped, c.untagged_dropped, c.merged,
             c.merged_different_attribute, c.edge_attribute_differs,
             stage.quadrilateral_boundary, stage.quadrilateral_other);
  const ChainSet &ch = stage.chains;
  Mpi::Print(comm,
             "IDENTIFICATION v2: chains: {:d} ({:d} loops, {:d} open; ends {:d} END, {:d} "
             "JUNCTION); raw nodes {:d}, kept by the exact filter {:d}; metal-side nodes "
             "{:d}; loop starts provisional (the smallest kept node)\n",
             ch.chains.size(), ch.loops, std::int64_t(ch.chains.size()) - ch.loops,
             ch.end_ends, ch.junction_ends, ch.raw_nodes, ch.kept_nodes,
             ch.metal_side_nodes);
}

// THE PERIMETER TABLE (design note 6; lengths in mesh units: the classification's x the
// relative scale) and the two load-time lines (SPEC S1.10; design note 5.1, 5.2).
void PrintPerimeterTable(MPI_Comm comm, const EdgeStageResult &stage, double length_scale)
{
  const PerimeterLengths p = EdgeLengths(stage.classification);
  const double k = length_scale;
  Mpi::Print(
      comm,
      "IDENTIFICATION v2: perimeter table (mesh units): S {:.9g}, P {:.9g}, C {:.9g}, W "
      "{:.9g}, UNDECIDED {:.9g}; Gamma = S + P {:.9g}; metal edges {:.9g}; "
      "unclassified {:.9g}; DIEL {:.9g}, DIEL-UNDECIDED {:.9g}\n",
      k * p.s, k * p.p, k * p.c, k * p.w, k * p.undecided, k * p.gamma, k * p.metal,
      k * p.unclassified, k * p.diel, k * p.diel_undecided);
  Mpi::Print(comm, "{}",
             CoordinateQuantumLine(stage.file_digits, stage.file_max_abs,
                                   FilterTolerance(stage.X, stage.R) * length_scale));
  Mpi::Print(comm,
             "IDENTIFICATION v2: {:d} raw edge nodes within [tol/4, 4 tol] of their raw "
             "neighbours' segment, on {:d} chains\n",
             stage.chains.nearband_nodes, stage.chains.nearband_chains);
}

// The statement stage's cost on the root (stage.json, P1's keys' form; design note 8.2):
// the root's resident memory and the process high-water mark before it, the mark after the
// dump's reading, and the seconds of the dump's reading (the classification's are the
// result's).
struct StatementStageCost
{
  long memory_before = 0, high_water_before = 0, high_water_after = 0;
  double dump_seconds = 0.0;
};

// The statement stage's console block (root only): the chains read, their members by class,
// the points dumped, the scale and the guard's domain; the root's memory and the seconds.
void PrintStatementStage(MPI_Comm comm, const StatementStageResult &st,
                         const StatementDump &dump, const StatementStageCost &cost)
{
  std::int64_t read = 0, turn = 0;
  for (const auto &c : st.chains)
  {
    read += c.frame.planar ? 1 : 0;
  }
  const std::int64_t metal_right = StatementChainsMetalOnRight(st);
  for (const auto cls : dump.member_cls)
  {
    turn += (cls == std::uint8_t(MemberClass::kTurn)) ? 1 : 0;
  }
  const auto members = std::int64_t(dump.member_cls.size());
  Mpi::Print(
      comm,
      "IDENTIFICATION v2: class statement (package P2) on the root: {:d} chains read "
      "in their planes z = const ({:d} with the metal on the right); {:d} members "
      "({:d} TURN, {:d} WINDOW); {:d} points dumped (the kept nodes and the members' "
      "ends); scale 1.9 / R = {:.17g}, X = {:.17g} statement um; the fold decision "
      "is not wired yet\n",
      read, metal_right, members, turn, members - turn, std::int64_t(dump.s.size()),
      st.scale, st.X);
  Mpi::Print(comm,
             "IDENTIFICATION v2: class statement: root memory {:d} B before; process "
             "high-water mark {:d} B before, {:d} B after; {:.2f} s, the dump's reading "
             "{:.2f} s\n",
             cost.memory_before, cost.high_water_before, cost.high_water_after, st.seconds,
             cost.dump_seconds);
}

// P2's keys in the pass's stage.json (P1's file of what depends on the rank count, the
// partition and the host): the statement's seconds, its dump's reading's, the root's
// memory; and the chains read with the metal on their right (ruling P2-R31 (2)).
void AddStatementStageKeys(std::string &stage_json, const StatementStageResult &st,
                           const StatementStageCost &cost)
{
  auto run = nlohmann::json::parse(stage_json);
  run["StatementChainsMetalOnRight"] = StatementChainsMetalOnRight(st);
  run["StatementSeconds"] = st.seconds;
  run["StatementDumpSeconds"] = cost.dump_seconds;
  run["StatementRootMemoryBefore"] = cost.memory_before;
  run["StatementRootProcessHighWaterMarkBefore"] = cost.high_water_before;
  run["StatementRootProcessHighWaterMarkAfter"] = cost.high_water_after;
  stage_json = run.dump(2) + "\n";
}

}  // namespace

std::int64_t StatementChainsMetalOnRight(const StatementStageResult &stage)
{
  std::int64_t n = 0;
  for (const auto &c : stage.chains)
  {
    n += (c.frame.planar && !c.reading.metal_left) ? 1 : 0;
  }
  return n;
}

bool SwitchOn(const config::ElectrostaticSolverData::ResponseCorrectionData &request)
{
  return request.identification_v2;
}

void RouteIdentification(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request,
    const IoData &iodata, const mfem::ParMesh &mesh, double matching_radius)
{
  if (!SwitchOn(request))
  {
    return;
  }
  MPI_Comm comm = mesh.GetComm();
  Mpi::Print(comm, "{}", kSwitchOnLine);
  const double R = (matching_radius > 0.0)
                       ? matching_radius
                       : iodata.units.Nondimensionalize<Units::ValueType::LENGTH>(
                             kMatchingRadiusWithoutLibraryMeters);
  const auto started = std::chrono::steady_clock::now();
  const EdgeStageResult stage = RunEdgeStage(iodata, mesh, R);
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
  const double length_scale = iodata.units.GetMeshLengthRelativeScale();
  PrintEdgeStage(comm, stage, seconds);
  PrintPerimeterTable(comm, stage, length_scale);
  // PACKAGE P2 (design note 8): the class statement on P1's kept chains, on the root alone
  // (ruling P2-R4: measured first), after the profile line; the fold decision is the
  // integration round's.
  StopOnProfile(iodata.units.Dimensionalize<Units::ValueType::LENGTH>(R) * 1e6);
  StatementStageResult statement;
  StatementDump statement_dump;
  StatementStageCost cost;
  std::int64_t off_plane = 0;
  if (Mpi::Root(comm))
  {
    cost.memory_before = memory_reporting::GetCurrentMemory();
    cost.high_water_before = memory_reporting::GetPeakMemory();
    const auto read_at = std::chrono::steady_clock::now();
    statement = ClassifyChains(stage.classification, stage.chains, stage.X, stage.R);
    const auto dump_at = std::chrono::steady_clock::now();
    statement.seconds = std::chrono::duration<double>(dump_at - read_at).count();
    off_plane = std::int64_t(statement.non_planar.size());
    if (off_plane == 0)
    {
      statement_dump = StatementDumpArrays(
          statement, StatementDumpPointsOf(statement, stage.classification, stage.chains,
                                           length_scale));
    }
    cost.dump_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - dump_at).count();
    cost.high_water_after = memory_reporting::GetPeakMemory();
    statement.peak_gb = double(cost.high_water_after) / 1e9;
  }
  Mpi::Broadcast(1, &off_plane, 0, comm);
  StopOnChainsOffZPlanes(off_plane);
  PrintStatementStage(comm, statement, statement_dump, cost);
  // The dump for the bridge (design note 7): one directory per pass of the seam.
  const fs::path dir = fs::path(iodata.problem.output) / "diagnostics" /
                       "identification-v2" / fmt::format("iteration{:d}", ++seam_passes);
  EnsureDirectory(dir, comm);
  if (Mpi::Root(comm))
  {
    // P1's files and P2's (kStatementDumpFileNames) in the one directory; P2's keys in
    // stage.json.
    auto files = EdgeStageDumpFiles(stage, length_scale, Mpi::Size(comm), seconds);
    files.merge(StatementDumpFiles(statement_dump, FoldDecision{}));
    AddStatementStageKeys(files.at("stage.json"), statement, cost);
    WriteEdgeStageDump(dir, files);
  }
}

void StopOnProfile(double R_um)
{
  MFEM_VERIFY(ProfileAccepted(R_um),
              "IDENTIFICATION v2 STOP (ruling P2-R2): the class statement reads at the "
              "library radius 1.9 um only; this run's matching radius is "
                  << fmt::format("{:.17g}", R_um)
                  << " um (|R / 1.9 - 1| above 1e-12): the statement's windows at another "
                     "radius are a rule question (design note 2.2 (c)).");
}

void StopOnChainsOffZPlanes(std::int64_t chains)
{
  MFEM_VERIFY(chains == 0,
              "IDENTIFICATION v2 STOP (ruling P2-R27, temporary): "
                  << chains
                  << " chains do not lie in a plane z = const (the spread of their z is "
                     "beyond the length guard); version 1 reads no chain off the z planes "
                     "until the fold page's frame of a plane is wired.");
}

}  // namespace palace::identv2
