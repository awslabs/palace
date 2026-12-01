// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2.hpp"

#include <array>
#include <chrono>
#include <cstdint>
#include "models/identificationv2mesh.hpp"
#include "utils/iodata.hpp"

namespace palace::identv2
{

namespace
{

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
             "from {:d} ranks; root memory {:d} B before, peak {:d} B after; {:.2f} s\n",
             stage.triangles, stage.gathered_bytes, Mpi::Size(comm),
             stage.root_memory_before, stage.root_peak_memory, seconds);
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

}  // namespace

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
  PrintEdgeStage(
      comm, stage,
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count());
}

}  // namespace palace::identv2
