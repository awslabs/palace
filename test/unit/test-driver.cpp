// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <string>
#include <utility>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "driver.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"

namespace palace
{
using json = nlohmann::json;

namespace
{

// The repository's order-2 test mesh (fichera-mixed-p2.mesh: 14 mixed elements, H1_3D_P2
// nodes) or its linear twin (fichera-hex.mesh), electrostatic or eigenmode, with the
// surface-response block of the problem type and two adaptive rounds.
json CurvedLineConfig(const std::string &type, const std::string &mesh)
{
  json config = {{"Problem", {{"Type", type}, {"Verbose", 0}, {"Output", "unused"}}},
                 {"Model",
                  {{"Mesh", std::string(PALACE_TEST_DATA_DIR "/mesh/") + mesh},
                   {"Refinement", {{"MaxIts", 2}}}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}}};
  const json correction = {{"Library", "unused.json"}};
  if (type == "Electrostatic")
  {
    config["Boundaries"] = {{"Ground", {{"Attributes", {1}}}}};
    config["Solver"] = {{"Electrostatic", {{"ResponseCorrection", correction}}}};
  }
  else
  {
    config["Boundaries"] = {{"PEC", {{"Attributes", {1}}}}};
    config["Solver"] = {{"Eigenmode", {{"Target", 1.0}}},
                        {"SurfaceResponseCorrection", correction}};
  }
  return config;
}

// The configuration's line on its mesh as the load path reads it (mesh::ReadMesh = Load and
// Partition), with the mesh's curvature order (0: no nodes, as Model.RemoveCurvature leaves
// it), the maximum over the processes.
std::pair<std::string, int> CurvedLine(const json &config)
{
  IoData iodata(config, false);
  auto mesh = mesh::ReadMesh(iodata, Mpi::World());
  int order = mesh->GetNodes() ? mesh->GetNodes()->FESpace()->GetMaxElementOrder() : 0;
  Mpi::GlobalMax(1, &order, mesh->GetComm());
  return {SurfaceResponseCurvedMeshLine(iodata, *mesh), order};
}

}  // namespace

// Spec S1.76 (decision 2426 (b)): the three conditions hold: the line, on every process.
TEST_CASE(
    "SurfaceResponseCurvedMeshLine: a curved mesh, the correction and adaptive rounds "
    "print the line",
    "[driver][Serial][Parallel]")
{
  for (const std::string type : {"Electrostatic", "Eigenmode"})
  {
    CAPTURE(type);
    const auto [line, order] = CurvedLine(CurvedLineConfig(type, "fichera-mixed-p2.mesh"));
    CHECK(order == 2);
    CHECK(line ==
          "Curved mesh with adaptive rounds: the mesh geometry is of order 2 "
          "(Model.RemoveCurvature is not set), the surface-response correction identifies "
          "the metal edges from the mesh, and Model.Refinement.MaxIts = 2.\n"
          "Each adaptive round puts its new nodes on the curved metal edges, away from the "
          "straight edges the correction identified on the first mesh, so the corrected "
          "participations can change between rounds for this reason alone.\n"
          "To keep one metal edge in every round, set \"Model\": {\"RemoveCurvature\": "
          "true}, or refine the starting mesh instead of using adaptive rounds.\n");
  }
}

// Not curved: Model.RemoveCurvature on the order-2 mesh (its nodes removed at load), or a
// linear mesh (order-1 nodes): no line.
TEST_CASE("SurfaceResponseCurvedMeshLine: a mesh that is not curved prints no line",
          "[driver][Serial][Parallel]")
{
  for (const std::string type : {"Electrostatic", "Eigenmode"})
  {
    CAPTURE(type);
    auto config = CurvedLineConfig(type, "fichera-mixed-p2.mesh");
    config["Model"]["RemoveCurvature"] = true;
    const auto [removed, removed_order] = CurvedLine(config);
    CHECK(removed_order == 0);
    CHECK(removed.empty());
    const auto [linear, linear_order] =
        CurvedLine(CurvedLineConfig(type, "fichera-hex.mesh"));
    CHECK(linear_order == 1);
    CHECK(linear.empty());
  }
}

// No surface-response key: no line (the curved mesh and the rounds alone print nothing);
// nor an electrostatic block in the explicit form (small-code1-review MINOR-2).
TEST_CASE("SurfaceResponseCurvedMeshLine: no surface-response correction prints no line",
          "[driver][Serial][Parallel]")
{
  for (const std::string type : {"Electrostatic", "Eigenmode"})
  {
    CAPTURE(type);
    auto config = CurvedLineConfig(type, "fichera-mixed-p2.mesh");
    config["Solver"].erase(type == "Electrostatic" ? "Electrostatic"
                                                   : "SurfaceResponseCorrection");
    const auto [line, order] = CurvedLine(config);
    CHECK(order == 2);
    CHECK(line.empty());
  }
  // The explicit form (hand-placed Models and Patches, no Library; a developer option) is
  // not automatic: the correction identifies nothing from the mesh, so no line.
  auto config = CurvedLineConfig("Electrostatic", "fichera-mixed-p2.mesh");
  config["Solver"]["Electrostatic"]["ResponseCorrection"] = {
      {"Developer", true},
      {"Models",
       {{{"FabricatedMatrix", "unused-fabricated.csv"},
         {"ThinMatrix", "unused-thin.csv"},
         {"BasisPoints", "unused-points.csv"}}}},
      {"Patches",
       {{{"Origin", {0.0, 0.0, 0.0}},
         {"AxisU", {1.0, 0.0, 0.0}},
         {"AxisV", {0.0, 1.0, 0.0}}}}}};
  const auto [line, order] = CurvedLine(config);
  CHECK(order == 2);
  CHECK(line.empty());
}

// No adaptive rounds: Model.Refinement.MaxIts 0, or no Refinement block: no line.
TEST_CASE("SurfaceResponseCurvedMeshLine: no adaptive rounds print no line",
          "[driver][Serial][Parallel]")
{
  for (const std::string type : {"Electrostatic", "Eigenmode"})
  {
    CAPTURE(type);
    auto config = CurvedLineConfig(type, "fichera-mixed-p2.mesh");
    config["Model"]["Refinement"]["MaxIts"] = 0;
    CHECK(CurvedLine(config).first.empty());
    config["Model"].erase("Refinement");
    CHECK(CurvedLine(config).first.empty());
  }
}

// A BoundaryMode problem (the 2D correction, a developer option) keeps no identification
// across rounds, its correction identifies every round's mesh again: no line, though the
// mesh is curved and the correction and the rounds are configured.
TEST_CASE("SurfaceResponseCurvedMeshLine: a boundary-mode problem prints no line",
          "[driver][Serial][Parallel]")
{
  const json config = {
      {"Problem", {{"Type", "BoundaryMode"}, {"Verbose", 0}, {"Output", "unused"}}},
      {"Model",
       {{"Mesh", std::string(PALACE_TEST_DATA_DIR "/mesh/star-mixed-p2.mesh")},
        {"Refinement", {{"MaxIts", 2}}}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries", {{"PEC", {{"Attributes", {1}}}}}},
      {"Solver",
       {{"BoundaryMode", {{"Freq", 5.0}}},
        {"SurfaceResponseCorrection", {{"Library", "unused.json"}, {"Developer", true}}}}}};
  const auto [line, order] = CurvedLine(config);
  CHECK(order == 2);
  CHECK(line.empty());
}

}  // namespace palace
