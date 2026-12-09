// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <regex>
#include <sstream>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "drivers/electrostaticblocksolve.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "linalg/ksp.hpp"
#include "linalg/vector.hpp"
#include "models/laplaceoperator.hpp"
#include "surfaceresponse-fixtures.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

namespace palace
{

namespace
{

namespace fs = std::filesystem;
using json = nlohmann::json;

constexpr int island_attr = 7, open_attr = 8, n_sources = 5;

// The unit cube of tetrahedra (4 x 4 x 4 cells): the interior faces of the plane x = 0.5
// with y, z in [0.25, 0.75] form a grounded metal island (island_attr), the other faces of
// that plane an open interface (open_attr); x < 0.5 is a dielectric (attribute 1), x > 0.5
// vacuum (attribute 2). The sources are prescribed potentials on the face z = 0 (MFEM's
// boundary attribute 1), as the basis excitations of a library leg.
mfem::Mesh MakeSerialBlockSolveMesh()
{
  mfem::Mesh mesh =
      mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  for (int face = 0; face < mesh.GetNumFaces(); face++)
  {
    int e1, e2;
    mesh.GetFaceElements(face, &e1, &e2);
    if (e1 < 0 || e2 < 0)
    {
      continue;
    }
    mfem::Array<int> vertices;
    mesh.GetFaceVertices(face, vertices);
    bool on_plane = true, inside = true;
    for (const int v : vertices)
    {
      const double *x = mesh.GetVertex(v);
      on_plane = on_plane && std::abs(x[0] - 0.5) < 1.0e-12;
      inside = inside && x[1] > 0.25 - 1.0e-12 && x[1] < 0.75 + 1.0e-12 &&
               x[2] > 0.25 - 1.0e-12 && x[2] < 0.75 + 1.0e-12;
    }
    if (on_plane)
    {
      mesh.AddBdrElement(mesh.GetFace(face)->Duplicate(&mesh));
      mesh.SetBdrAttribute(mesh.GetNBE() - 1, inside ? island_attr : open_attr);
    }
  }
  mfem::Vector center(3);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, center);
    mesh.SetAttribute(e, (center(0) < 0.5) ? 1 : 2);
  }
  mesh.FinalizeTopology();
  mesh.Finalize();
  mesh.SetAttributes();
  return mesh;
}

// The trace of source k on z = 0: five independent functions of x and y.
double Trace(int k, const double *x)
{
  const double values[n_sources] = {1.0, x[0], x[1], x[0] * x[1],
                                    1.0 - x[0] + 0.5 * x[1] * x[1]};
  return values[k];
}

// The mesh and the traces written once (root) into the shared temporary directory: the
// DataFile form of a PrescribedPotential lists the vertices of each source triangle.
void WriteBlockSolveFixture(const fs::path &dir)
{
  if (Mpi::Root(Mpi::World()))
  {
    const auto mesh = MakeSerialBlockSolveMesh();
    {
      std::ofstream output(dir / "block-solve.mesh");
      mesh.Print(output);
    }
    for (int k = 0; k < n_sources; k++)
    {
      std::ofstream trace(dir / ("block-solve-trace-" + std::to_string(k + 1) + ".csv"));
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
          trace << x[0] << "," << x[1] << "," << x[2] << "," << Trace(k, x) << ","
                << triangle << "\n";
        }
      }
    }
  }
  Mpi::Barrier(Mpi::World());
}

// A library leg's configuration on the fixture: the five sources, the response matrices of
// the island's interface, the sparse direct solver given with FGMRES on one multigrid
// level, and the block size when given.
json BlockSolveConfig(const fs::path &dir, const std::string &stem, const std::string &type,
                      std::optional<int> block_size)
{
  json sources = json::array();
  for (int k = 0; k < n_sources; k++)
  {
    const auto trace = dir / ("block-solve-trace-" + std::to_string(k + 1) + ".csv");
    sources.push_back(
        {{"Index", k + 1}, {"Attributes", {1}}, {"DataFile", trace.string()}});
  }
  const json dielectric = {{"Index", 1},
                           {"Attributes", {island_attr}},
                           {"Type", "MA"},
                           {"Thickness", 2.0e-3},
                           {"Permittivity", 10.0},
                           {"AutomaticEdges", true},
                           {"EdgeDistances", {0.1, 0.2}},
                           {"LocalizeEdgeEnergy", true}};
  json config = {
      {"Problem",
       {{"Type", "Electrostatic"}, {"Verbose", 0}, {"Output", (dir / stem).string()}}},
      {"Model", {{"Mesh", (dir / "block-solve.mesh").string()}}},
      {"Domains",
       {{"Materials", json::array({{{"Attributes", {1}}, {"Permittivity", 4.0}},
                                   {{"Attributes", {2}}, {"Permittivity", 1.0}}})}}},
      {"Boundaries",
       {{"Ground", {{"Attributes", {island_attr}}}},
        {"PrescribedPotential", sources},
        {"Postprocessing", {{"Dielectric", json::array({dielectric})}}}}},
      {"Solver",
       {{"Order", 2},
        {"Electrostatic", {{"ResponseMatrix", true}, {"AggregateResponseMatrix", true}}},
        {"Linear",
         {{"Type", type},
          {"KSPType", "FGMRES"},
          {"Tol", 1.0e-10},
          {"MaxIts", 100},
          {"MGMaxLevels", 1}}}}}};
  if (block_size)
  {
    config["Solver"]["Electrostatic"]["BlockSolveSize"] = *block_size;
  }
  return config;
}

// The sparse direct solvers of this build that take the block solve, by their names.
std::vector<std::string> DirectSolverTypes()
{
  std::vector<std::string> types;
#if defined(MFEM_USE_STRUMPACK)
  types.push_back("STRUMPACK");
#endif
#if defined(MFEM_USE_MUMPS)
  types.push_back("MUMPS");
#endif
  return types;
}

// A whole electrostatic run of the leg; returns its output directory.
fs::path RunLeg(const fs::path &dir, const std::string &stem, const std::string &type,
                std::optional<int> block_size)
{
  test::RunElectrostatic(BlockSolveConfig(dir, stem, type, block_size));
  // The root writes the outputs: every process reads them after it.
  Mpi::Barrier(Mpi::World());
  return dir / stem;
}

// The files a run wrote, by their paths relative to its output directory.
std::vector<fs::path> OutputFiles(const fs::path &output)
{
  std::vector<fs::path> files;
  for (const auto &entry : fs::recursive_directory_iterator(output))
  {
    if (entry.is_regular_file())
    {
      files.push_back(fs::relative(entry.path(), output));
    }
  }
  std::sort(files.begin(), files.end());
  return files;
}

// A run's palace.json without its time and memory keys.
json Metadata(const fs::path &output)
{
  auto meta = json::parse(test::ReadFile(output / "palace.json"));
  for (const auto *key :
       {"ElapsedTime", "PeakMemoryGrowthMegabytes", "PeakNodeMemoryGrowthMegabytes"})
  {
    meta.erase(key);
  }
  return meta;
}

// The largest difference between the numeric cells of two CSV files of the same layout,
// over the largest magnitude in the first; a text cell must be equal in both (else +inf).
double RelativeTableDifference(const fs::path &a, const fs::path &b)
{
  std::ifstream fa(a), fb(b);
  std::string la, lb;
  double diff = 0.0, scale = 0.0;
  while (std::getline(fa, la))
  {
    if (!std::getline(fb, lb))
    {
      return std::numeric_limits<double>::infinity();
    }
    std::istringstream ca(la), cb(lb);
    std::string xa, xb;
    while (std::getline(ca, xa, ','))
    {
      if (!std::getline(cb, xb, ','))
      {
        return std::numeric_limits<double>::infinity();
      }
      char *ea = nullptr, *eb = nullptr;
      const double va = std::strtod(xa.c_str(), &ea), vb = std::strtod(xb.c_str(), &eb);
      if (xa.empty() || *ea != '\0' || xb.empty() || *eb != '\0')
      {
        if (xa != xb)
        {
          return std::numeric_limits<double>::infinity();
        }
        continue;
      }
      diff = std::max(diff, std::abs(va - vb));
      scale = std::max(scale, std::abs(va));
    }
  }
  return std::getline(fb, lb) ? std::numeric_limits<double>::infinity()
                              : (scale > 0.0 ? diff / scale : diff);
}

}  // namespace

TEST_CASE_METHOD(test::SharedTempDir,
                 "ElectrostaticBlockSolve block solutions equal the solves one by one",
                 "[electrostaticblocksolve][Serial][Parallel]")
{
  WriteBlockSolveFixture(temp_dir);
  for (const auto &type : DirectSolverTypes())
  {
    CAPTURE(type);
    const auto reference = RunLeg(temp_dir, type + "-absent", type, std::nullopt);
    const auto files = OutputFiles(reference);
    const auto meta = Metadata(reference);
    REQUIRE(meta["LinearSolver"]["TotalSolves"] == n_sources);
    for (const int n : {1, 2, 3, n_sources - 1, n_sources, n_sources + 5})
    {
      CAPTURE(n);
      const auto blocks = RunLeg(temp_dir, type + "-" + std::to_string(n), type, n);
      REQUIRE(OutputFiles(blocks) == files);
      for (const auto &file : files)
      {
        if (file.extension() == ".csv")
        {
          CAPTURE(file);
          CHECK(RelativeTableDifference(reference / file, blocks / file) <= 1.0e-12);
        }
      }

      // Every source keeps its own solve; only the first iterates (its guess is the lift).
      const auto block_meta = Metadata(blocks);
      CHECK(block_meta["LinearSolver"]["TotalSolves"] == n_sources);
      CHECK(block_meta["LinearSolver"]["TotalIts"] == 1);
    }
  }
}

TEST_CASE_METHOD(
    test::SharedTempDir,
    "ElectrostaticBlockSolve the key absent and the key 0 write the same bytes",
    "[electrostaticblocksolve][Serial][Parallel]")
{
  WriteBlockSolveFixture(temp_dir);
  const auto types = DirectSolverTypes();
  if (types.empty() || types.front() != "STRUMPACK")
  {
    // MUMPS's parallel solves are reproducible at round-off only, not to the bit.
    SKIP("the byte identity needs STRUMPACK in this build");
  }
  const auto absent = RunLeg(temp_dir, "absent", types.front(), std::nullopt);
  const auto zero = RunLeg(temp_dir, "zero", types.front(), 0);
  const auto files = OutputFiles(absent);
  REQUIRE(OutputFiles(zero) == files);
  for (const auto &file : files)
  {
    CAPTURE(file);
    if (file == "palace.json")
    {
      CHECK(Metadata(absent) == Metadata(zero));
    }
    else
    {
      CHECK(test::ReadFile(absent / file) == test::ReadFile(zero / file));
    }
  }
}

TEST_CASE_METHOD(test::SharedTempDir,
                 "ElectrostaticBlockSolve a block solution above the tolerance iterates on",
                 "[electrostaticblocksolve][Serial][Parallel]")
{
  // The driver's loop by hand, with blocks of two: every other block solution is perturbed
  // before its source's Krylov solve, which must then iterate to the solution one by one.
  WriteBlockSolveFixture(temp_dir);
  MPI_Comm comm = Mpi::World();
  for (const auto &type : DirectSolverTypes())
  {
    CAPTURE(type);
    const IoData iodata(BlockSolveConfig(temp_dir, "unused", type, 2), false);
    mfem::Mesh serial = MakeSerialBlockSolveMesh();
    std::vector<std::unique_ptr<Mesh>> meshes;
    meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(comm, serial)));
    LaplaceOperator laplace_op(iodata, meshes);
    auto K = laplace_op.GetStiffnessMatrix();
    KspSolver ksp(iodata, laplace_op.GetH1Spaces());
    ksp.SetOperators(*K, *K);
    ElectrostaticBlockSolve block_solve(iodata, laplace_op, *K, ksp);
    Vector X, RHS, X_ref, RHS_ref;
    int step = 0;
    for (const auto &[idx, data] : laplace_op.GetSources())
    {
      (void)data;
      CAPTURE(step);
      block_solve.GetExcitationVector(idx, X, RHS);
      laplace_op.GetExcitationVector(idx, *K, X_ref, RHS_ref);
      REQUIRE(RHS.Size() == RHS_ref.Size());
      bool same_rhs =
          std::equal(RHS.HostRead(), RHS.HostRead() + RHS.Size(), RHS_ref.HostRead());
      Mpi::GlobalAnd(1, &same_rhs, comm);
      CHECK(same_rhs);
      const bool perturbed = (step == 1 || step == 3);
      if (perturbed)
      {
        for (int i = 0; i < X.Size(); i++)
        {
          X(i) += 1.0e-3 * (1 + i % 7);
        }
      }
      const auto its_before = ksp.NumTotalMultIterations();
      ksp.Mult(RHS, X);
      const auto its = ksp.NumTotalMultIterations() - its_before;
      CHECK(ksp.GetConverged());
      if (step == 0 || perturbed)
      {
        CHECK(its >= 1);
      }
      else
      {
        CHECK(its == 0);
      }
      ksp.Mult(RHS_ref, X_ref);
      Vector diff(X);
      diff -= X_ref;
      CHECK(linalg::Norml2(comm, diff) <= 1.0e-8 * linalg::Norml2(comm, X_ref));
      step++;
    }
    CHECK(step == n_sources);
  }
}

#if defined(MFEM_USE_STRUMPACK)
TEST_CASE_METHOD(test::SharedTempDir,
                 "ElectrostaticBlockSolve with STRUMPACK's Cholesky fronts equals LU",
                 "[electrostaticblocksolve][strumpackcholesky][Serial][Parallel]")
{
  // The leg with the dense fronts factored by Cholesky (Solver.Linear.STRUMPACKCholesky)
  // against the same leg factored by LU, one source at a time and in blocks: the same
  // files, the tables within round-off, the same solves and iterations; the log of the
  // Cholesky leg says once, after the factorization, that every front was factored by
  // Cholesky (none by LU instead).
  WriteBlockSolveFixture(temp_dir);
  const std::regex cholesky_line(
      " STRUMPACK: the ([0-9]+) fronts were factored by Cholesky");
  for (const auto block_size :
       {std::optional<int>(), std::optional<int>(2), std::optional<int>(n_sources)})
  {
    const auto stem = block_size ? std::to_string(*block_size) : std::string("absent");
    CAPTURE(stem);
    const auto lu = RunLeg(temp_dir, "lu-" + stem, "STRUMPACK", block_size);
    auto config = BlockSolveConfig(temp_dir, "cholesky-" + stem, "STRUMPACK", block_size);
    config["Solver"]["Linear"]["STRUMPACKCholesky"] = true;
    config["Problem"]["Verbose"] = 2;
    const auto output = test::CaptureStdout([&] { test::RunElectrostatic(config); });
    Mpi::Barrier(Mpi::World());
    CHECK(output.find("not positive definite") == std::string::npos);
    if (Mpi::Root(Mpi::World()))
    {
      std::smatch match;
      REQUIRE(std::regex_search(output, match, cholesky_line));
      CHECK(std::stoi(match[1].str()) > 0);
      const auto rest = match.suffix().str();
      CHECK_FALSE(std::regex_search(rest, cholesky_line));
    }
    const auto cholesky = temp_dir / ("cholesky-" + stem);
    const auto files = OutputFiles(lu);
    REQUIRE(OutputFiles(cholesky) == files);
    for (const auto &file : files)
    {
      if (file.extension() == ".csv")
      {
        CAPTURE(file);
        CHECK(RelativeTableDifference(lu / file, cholesky / file) <= 1.0e-12);
      }
    }
    const auto meta = Metadata(lu), cholesky_meta = Metadata(cholesky);
    CHECK(cholesky_meta["LinearSolver"]["TotalSolves"] ==
          meta["LinearSolver"]["TotalSolves"]);
    CHECK(cholesky_meta["LinearSolver"]["TotalIts"] == meta["LinearSolver"]["TotalIts"]);
  }
}
#endif

}  // namespace palace
