// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "linalg/vector.hpp"
#include "models/laplaceoperator.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

namespace palace
{

namespace
{

namespace fs = std::filesystem;
using json = nlohmann::json;
using Catch::Matchers::ContainsSubstring;

// The unit cube of tetrahedra (2 x 2 x 2 cells); the source is a prescribed potential on
// the face z = 0 (MFEM's boundary attribute 1) given by its triangles, the face z = 1
// (attribute 6) is grounded.
mfem::Mesh MakeSerialTraceFileMesh()
{
  return mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
}

// The mesh and the surface form of the trace V = 1 + x + 2 y (rows x,y,z,V,triangle),
// written once by the root into the shared temporary directory.
void WriteTraceFileFixture(const fs::path &dir)
{
  if (Mpi::Root(Mpi::World()))
  {
    const auto mesh = MakeSerialTraceFileMesh();
    {
      std::ofstream output(dir / "trace-file.mesh");
      mesh.Print(output);
    }
    std::ofstream trace(dir / "trace.csv");
    trace << std::setprecision(17) << "x,y,z,V,triangle\n";
    for (int be = 0, triangle = 0; be < mesh.GetNBE(); be++)
    {
      if (mesh.GetBdrAttribute(be) != 1)
      {
        continue;
      }
      mfem::Array<int> vertices;
      mesh.GetBdrElementVertices(be, vertices);
      triangle++;
      for (const int v : vertices)
      {
        const double *x = mesh.GetVertex(v);
        trace << x[0] << "," << x[1] << "," << x[2] << "," << 1.0 + x[0] + 2.0 * x[1] << ","
              << triangle << "\n";
      }
    }
  }
  Mpi::Barrier(Mpi::World());
}

json TraceFileConfig(const fs::path &dir, const fs::path &data_file)
{
  return {
      {"Problem",
       {{"Type", "Electrostatic"}, {"Verbose", 0}, {"Output", (dir / "unused").string()}}},
      {"Model", {{"Mesh", (dir / "trace-file.mesh").string()}}},
      {"Domains",
       {{"Materials", json::array({{{"Attributes", {1}}, {"Permittivity", 1.0}}})}}},
      {"Boundaries",
       {{"Ground", {{"Attributes", {6}}}},
        {"PrescribedPotential",
         json::array(
             {{{"Index", 1}, {"Attributes", {1}}, {"DataFile", data_file.string()}}})}}},
      {"Solver", {{"Order", 2}}}};
}

// The lift X and the right-hand side RHS of the one source of the configuration.
std::pair<Vector, Vector> SourceExcitation(const json &config)
{
  const IoData iodata(config, false);
  mfem::Mesh serial = MakeSerialTraceFileMesh();
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(
      std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(Mpi::World(), serial)));
  LaplaceOperator laplace_op(iodata, meshes);
  auto K = laplace_op.GetStiffnessMatrix();
  Vector X, RHS;
  laplace_op.GetExcitationVector(1, *K, X, RHS);
  return {std::move(X), std::move(RHS)};
}

}  // namespace

// A source's trace file is read by the root process alone and its bytes broadcast
// (LaplaceOperator::GetExcitationVector): the excitation is the same, bit for bit, when the
// other processes are given a path that does not exist.
TEST_CASE_METHOD(test::SharedTempDir,
                 "LaplaceOperator::GetExcitationVector reads a prescribed potential trace "
                 "file on the root process alone",
                 "[laplaceoperator][Serial][Parallel]")
{
  WriteTraceFileFixture(temp_dir);
  const auto [X_ref, RHS_ref] =
      SourceExcitation(TraceFileConfig(temp_dir, temp_dir / "trace.csv"));
  const auto path = Mpi::Root(Mpi::World()) ? temp_dir / "trace.csv"
                                            : temp_dir / "absent-on-this-process.csv";
  const auto [X, RHS] = SourceExcitation(TraceFileConfig(temp_dir, path));
  REQUIRE(X.Size() == X_ref.Size());
  REQUIRE(RHS.Size() == RHS_ref.Size());
  bool same = std::equal(X.HostRead(), X.HostRead() + X.Size(), X_ref.HostRead()) &&
              std::equal(RHS.HostRead(), RHS.HostRead() + RHS.Size(), RHS_ref.HostRead());
  Mpi::GlobalAnd(1, &same, Mpi::World());
  CHECK(same);
  // The lift carries the trace: not a vector of zeros.
  double lift_norm = linalg::Norml2(Mpi::World(), X_ref);
  CHECK(lift_norm > 0.0);
}

// A trace file that cannot be used stops EVERY process, none left waiting in a collective,
// with the message of the case: the root cannot open it; a directory reads as no bytes, as
// the line-by-line read of the file did; a malformed row after the data.
TEST_CASE_METHOD(test::SharedTempDir,
                 "LaplaceOperator::GetExcitationVector tells an unusable prescribed "
                 "potential trace file on every process",
                 "[laplaceoperator][Serial][Parallel]")
{
  WriteTraceFileFixture(temp_dir);
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(temp_dir / "trace.csv");
    std::ofstream output(temp_dir / "malformed.csv");
    output << input.rdbuf() << "0.5,0.5,0,not-a-number,1\n";
  }
  Mpi::Barrier(Mpi::World());
  CHECK_THROWS_WITH(SourceExcitation(TraceFileConfig(temp_dir, temp_dir / "absent.csv")),
                    ContainsSubstring("Unable to open prescribed potential trace file"));
  CHECK_THROWS_WITH(SourceExcitation(TraceFileConfig(temp_dir, temp_dir)),
                    ContainsSubstring("contains no data"));
  CHECK_THROWS_WITH(SourceExcitation(TraceFileConfig(temp_dir, temp_dir / "malformed.csv")),
                    ContainsSubstring("Could not parse prescribed potential trace file"));
}

}  // namespace palace
