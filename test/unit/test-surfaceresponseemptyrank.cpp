// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "surfaceresponse-fixtures.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "driver.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/timer.hpp"

using namespace palace;
using json = nlohmann::json;
namespace fs = std::filesystem;

namespace
{

// The cells of a CSV table, row by row.
std::vector<std::vector<std::string>> ReadCsvCells(const fs::path &path)
{
  std::vector<std::vector<std::string>> rows;
  std::ifstream input(path);
  for (std::string line; std::getline(input, line);)
  {
    std::vector<std::string> row;
    std::stringstream cells(line);
    for (std::string cell; std::getline(cells, cell, ',');)
    {
      cell.erase(0, cell.find_first_not_of(' '));
      cell.erase(cell.find_last_not_of(' ') + 1);
      row.push_back(cell);
    }
    rows.push_back(std::move(row));
  }
  return rows;
}

bool ParseNumber(const std::string &cell, double &value)
{
  std::size_t used = 0;
  try
  {
    value = std::stod(cell, &used);
  }
  catch (const std::exception &)
  {
    return false;
  }
  return used == cell.size();
}

// Every CSV table of the output directory one against the same table of the directory
// other: the same files, rows and words, and every number within rtol of the largest
// magnitude of its column (a share, a fraction of one, also within 1e-12: closure shares
// are round-off by construction). The columns named in skipped are not compared.
void CheckSameTables(const fs::path &one, const fs::path &other, double rtol,
                     const std::vector<std::string> &skipped = {})
{
  std::vector<fs::path> tables;
  for (const auto &entry : fs::recursive_directory_iterator(one))
  {
    if (entry.is_regular_file() && entry.path().extension() == ".csv")
    {
      tables.push_back(fs::relative(entry.path(), one));
    }
  }
  std::sort(tables.begin(), tables.end());
  REQUIRE(!tables.empty());
  std::size_t other_tables = 0;
  for (const auto &entry : fs::recursive_directory_iterator(other))
  {
    other_tables += (entry.is_regular_file() && entry.path().extension() == ".csv");
  }
  CHECK(other_tables == tables.size());
  for (const auto &table : tables)
  {
    INFO("table " << table.string());
    const auto a = ReadCsvCells(one / table), b = ReadCsvCells(other / table);
    REQUIRE(a.size() == b.size());
    std::map<std::size_t, double> column_scale;
    for (const auto &rows : {a, b})
    {
      for (const auto &row : rows)
      {
        for (std::size_t j = 0; j < row.size(); j++)
        {
          double value;
          if (ParseNumber(row[j], value))
          {
            column_scale[j] = std::max(column_scale[j], std::abs(value));
          }
        }
      }
    }
    for (std::size_t i = 0; i < a.size(); i++)
    {
      INFO("row " << i);
      REQUIRE(a[i].size() == b[i].size());
      for (std::size_t j = 0; j < a[i].size(); j++)
      {
        INFO("column " << (j < a[0].size() ? a[0][j] : std::to_string(j)) << ": " << a[i][j]
                       << " vs " << b[i][j]);
        if (std::find(skipped.begin(), skipped.end(), a[0][j]) != skipped.end())
        {
          continue;
        }
        double x, y;
        if (ParseNumber(a[i][j], x) && ParseNumber(b[i][j], y) &&
            !(std::isnan(x) && std::isnan(y)))
        {
          const bool share = a[0][j].find("share") != std::string::npos;
          CHECK_THAT(x, Catch::Matchers::WithinAbs(
                            y, std::max(rtol * column_scale[j], share ? 1.0e-12 : 0.0)));
        }
        else
        {
          CHECK(a[i][j] == b[i][j]);
        }
      }
    }
  }
}

}  // namespace

// Palace runs with processes that hold no element since #1276 (Palace main): a corrected
// run (electrostatic, driven, and the electrostatic PreflightOnly census; PostprocessOnly)
// whose partitioning puts every element on the root, so that every other process is empty,
// writes the tables of the same case on one process, to the solver's tolerance (decision
// 2433: our product on a process without elements; before the fix of SY9 the point locator
// of the surface-response operator stopped on the empty process).
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "A corrected run with processes without elements writes the tables of one "
                 "process",
                 "[surfaceresponseoperator][emptyrank][3d][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  const std::string problem = GENERATE("Electrostatic", "Driven", "ElectrostaticPreflight");
  INFO("problem " << problem);
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const std::string stem = "empty-rank-" + problem;
  const fs::path mesh_path = temp.temp_dir / (stem + ".mesh");
  const fs::path partitioning_path = temp.temp_dir / (stem + ".partitioning");
  if (root)
  {
    mfem::Mesh serial = MakeSerialIslandMesh();
    std::ofstream mesh_output(mesh_path);
    serial.Print(mesh_output);
    // The format of GetMeshPartitioning: every element on process 0.
    std::ofstream partitioning(partitioning_path);
    partitioning << "number_of_elements " << serial.GetNE() << "\nnumber_of_processors "
                 << Mpi::Size(comm) << "\n";
    for (int e = 0; e < serial.GetNE(); e++)
    {
      partitioning << "0\n";
    }
  }
  Mpi::Barrier(comm);
  const bool preflight = problem == "ElectrostaticPreflight";
  const bool electrostatic = problem == "Electrostatic" || preflight;
  json config = electrostatic ? ConvexIslandConfig(test::CrackPolicy::Default)
                              : ConvexMaxwellIslandConfig(test::CrackPolicy::Default);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;  // Mesh units are metres, as the library's R
  config["Model"]["Lc"] = 1.0;
  const json::json_pointer correction_key(electrostatic
                                              ? "/Solver/Electrostatic/ResponseCorrection"
                                              : "/Solver/SurfaceResponseCorrection");
  config[correction_key]["CorrectionMode"] = "PostprocessOnly";
  config[correction_key]["PreflightOnly"] = preflight;
  if (problem == "Driven")
  {
    // A lumped port on the face z = 0 driving E along y, normal to the island sheet (the
    // plane y = 0.5), so that the interface energies are well above round-off.
    config["Problem"]["Type"] = "Driven";
    config["Solver"].erase("Eigenmode");
    config["Boundaries"]["Ground"]["Attributes"] = {2, 3, 4, 5, 6, 9};
    config["Boundaries"]["LumpedPort"] = {{{"Index", 1},
                                           {"Attributes", {1}},
                                           {"R", 50.0},
                                           {"Direction", "+Y"},
                                           {"Excitation", 1}}};
    config["Solver"]["Driven"] = {{"Samples", {{{"Type", "Point"}, {"Freq", {0.04}}}}}};
  }
  auto Run = [&](MPI_Comm run_comm, const std::string &name, bool partitioned)
  {
    json run = config;
    const fs::path output = temp.temp_dir / (stem + "-" + name);
    run["Problem"]["Output"] = output.string();
    if (partitioned)
    {
      run["Model"]["Partitioning"] = partitioning_path.string();
    }
    IoData iodata(run, false);
    MakeOutputFolder(iodata, run_comm);
    BlockTimer::Reset();
    if (preflight)
    {
      // The census of the PreflightOnly form, with its exit code.
      CHECK(RunSurfaceResponsePreflight(iodata, run_comm, utils::ConfigureOmp()) == 0);
    }
    else
    {
      palace::Run(iodata, run_comm, utils::ConfigureOmp());
    }
    return output;
  };
  const fs::path with_empty_processes = Run(comm, "empty", true);
  Mpi::Barrier(comm);
  if (!root)
  {
    return;
  }
  const fs::path one_process = Run(MPI_COMM_SELF, "one", false);
  // The loop-fit diagnostics of the driven case's NOT-ACHIEVABLE patch row (its loop
  // residual and loop fraction, also in the words of its flags) differ between one process
  // and two in the same way without an empty process (two processes partitioned by METIS:
  // loop residual 0.214 vs 0.221, loop fraction 0.914 vs 0.968, on our main and here
  // alike): a property of the fit on this case, not of the empty processes.
  const std::vector<std::string> loop_fit =
      (problem == "Driven")
          ? std::vector<std::string>{"flags", "response-weighted loop residual",
                                     "loop-response fraction above limit"}
          : std::vector<std::string>{};
  CheckSameTables(one_process, with_empty_processes, 1.0e-6, loop_fit);
#endif
}
