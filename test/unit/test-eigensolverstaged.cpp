// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// An eigenmode run that serves identification v2 stages its converged modes in host memory
// and releases its eigensolver and operators before the serving, with and without written
// fields: the served modes are the solver's bytes either way, so every output but the
// written fields is the same file byte for byte, and the modes' table and domain energies
// are those of a run without the route, which reads its modes from the eigensolver itself.

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <regex>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "driver.hpp"
#include "fixtures.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/timer.hpp"

namespace palace
{

namespace
{

// Every file of a run's output but its written fields and its record of times
// (palace.json), by its path with the identification's dump directory "iteration<n>" as
// "iteration" (a second run in one process numbers its dumps on).
std::map<std::string, std::filesystem::path>
OutputFiles(const std::filesystem::path &output)
{
  std::map<std::string, std::filesystem::path> files;
  const std::regex iteration("/iteration[0-9]+/");
  for (const auto &entry : std::filesystem::recursive_directory_iterator(output))
  {
    const auto relative = std::filesystem::relative(entry.path(), output);
    if (entry.is_regular_file() && *relative.begin() != "paraview" &&
        relative != "palace.json")
    {
      files[std::regex_replace(relative.string(), iteration, "/iteration/")] = entry.path();
    }
  }
  return files;
}

// A file's bytes; a JSON file's without the run's times and memory (the keys naming them,
// at any depth) and without the two records of the configuration itself, which differ by
// the written fields' key: its "Save" (config_resolved.json) and its hash (the
// preflight's "config_sha256").
std::string Bytes(const std::filesystem::path &path)
{
  std::ifstream in(path, std::ios::binary);
  std::string bytes{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
  if (path.extension() != ".json")
  {
    return bytes;
  }
  const auto strip = [](const auto &self, nlohmann::json &x) -> void
  {
    if (x.is_object())
    {
      for (auto it = x.begin(); it != x.end();)
      {
        std::string key = it.key();
        std::transform(key.begin(), key.end(), key.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        const bool dropped = key.find("second") != std::string::npos ||
                             key.find("time") != std::string::npos ||
                             key.find("memory") != std::string::npos ||
                             key.find("high_water") != std::string::npos ||
                             key.find("highwatermark") != std::string::npos ||
                             key == "save" || key == "config_sha256";
        if (dropped)
        {
          it = x.erase(it);
          continue;
        }
        self(self, *it);
        ++it;
      }
    }
    else if (x.is_array())
    {
      for (auto &y : x)
      {
        self(self, y);
      }
    }
  };
  nlohmann::json parsed = nlohmann::json::parse(bytes);
  strip(strip, parsed);
  return parsed.dump();
}

}  // namespace

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "Eigenmode identification v2 serving the same with and without written "
                 "fields (the modes staged)",
                 "[eigensolver][identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const auto data = std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  // The metal fixture M17 in micrometres (its mesh unit is 3.8 um), its built store.
  const auto mesh_path = temp_dir / "m17-um.mesh";
  if (Mpi::Root(comm))
  {
    mfem::Mesh mesh((data / "metal" / "M17" / "mesh.msh2").string());
    mesh.Transform([](const mfem::Vector &x, mfem::Vector &y) { (y = x) *= 3.8; });
    std::ofstream out(mesh_path);
    mesh.Print(out);
  }
  Mpi::Barrier(comm);
  nlohmann::json dielectric = nlohmann::json::array();
  const auto layer = [&](int index, const char *type, double eps)
  {
    dielectric.push_back({{"Index", index},
                          {"Attributes", {10, 11}},
                          {"Type", type},
                          {"Thickness", 0.002},
                          {"Permittivity", eps},
                          {"EdgeDistances", {1.9}},
                          {"AutomaticEdges", true}});
  };
  layer(1, "MA", 10.0);
  layer(2, "MS", 11.45);
  nlohmann::json config = {
      {"Problem", {{"Type", "Eigenmode"}, {"Verbose", 2}}},
      {"Model", {{"Mesh", mesh_path.string()}, {"L0", 1.0e-6}}},
      {"Domains",
       {{"Materials",
         {{{"Attributes", {1}}, {"Permittivity", 11.45}},
          {{"Attributes", {2}}, {"Permittivity", 1.0}}}}}},
      {"Boundaries",
       {{"PEC", {{"Attributes", {10, 11}}}},
        {"Postprocessing", {{"Dielectric", dielectric}}}}},
      {"Solver",
       {{"Order", 2},
        {"Eigenmode", {{"Target", 500.0}, {"N", 2}}},
        {"Linear", {{"Type", "Default"}, {"Tol", 1.0e-10}, {"MaxIts", 500}}},
        {"SurfaceResponseCorrection",
         {{"Library", (data / "p6" / "store-built" / "process-library.json").string()},
          {"IdentificationV2", true},
          {"Developer", true},
          {"PatchEnergy", true}}}}}};
  const auto Run = [&](const std::string &stem, int save, bool route = true)
  {
    nlohmann::json run = config;
    const auto output = temp_dir / stem;
    run["Problem"]["Output"] = output.string();
    run["Solver"]["Eigenmode"]["Save"] = save;
    if (!route)
    {
      run["Solver"].erase("SurfaceResponseCorrection");
    }
    IoData iodata(run, false);
    MakeOutputFolder(iodata, comm);
    BlockTimer::Reset();
    palace::Run(iodata, comm, utils::ConfigureOmp(), /*git_tag=*/nullptr);
    Mpi::Barrier(comm);
    return output;
  };
  const auto without = Run("without-fields", 0);
  const auto with = Run("with-fields", 2);
  // Without the route and without written fields the modes are not staged.
  const auto unstaged = Run("without-route", 0, false);
  if (!Mpi::Root(comm))
  {
    return;
  }
  for (const char *name : {"eig.csv", "domain-E.csv"})
  {
    REQUIRE(std::filesystem::is_regular_file(unstaged / name));
    CHECK(Bytes(without / name) == Bytes(unstaged / name));
    CHECK(Bytes(with / name) == Bytes(unstaged / name));
  }
  const auto files = OutputFiles(without), with_files = OutputFiles(with);
  std::string one_sided, differing;
  std::size_t served = 0;
  for (const auto &[name, path] : with_files)
  {
    one_sided += (files.count(name) == 0) ? " with:" + name : "";
  }
  for (const auto &[name, path] : files)
  {
    const auto other = with_files.find(name);
    if (other == with_files.end())
    {
      one_sided += " without:" + name;
      continue;
    }
    differing += (Bytes(path) == Bytes(other->second)) ? "" : " " + name;
    served += (name.find("identification-v2") != std::string::npos) ? 1 : 0;
  }
  CHECK(one_sided == "");
  CHECK(differing == "");
  CHECK(std::filesystem::is_directory(with / "paraview"));
  CHECK(served > 0);
}

}  // namespace palace
