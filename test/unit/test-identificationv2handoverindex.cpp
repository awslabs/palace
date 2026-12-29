// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <string>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

namespace palace
{
using namespace identv2;

namespace
{

std::filesystem::path MetalFixture(const std::string &name)
{
  return std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

std::string BytesOf(const std::filesystem::path &path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// The route of one PreflightOnly seam pass on the shared metal fixture `name` (its
// coordinates in units of 3.8 um at L0 = 1 um), with the Version-4 store of the hand-over's
// cases; the mesh and its IoData are kept beside it.
struct SeamRoute
{
  IoData iodata{Units(1.0, 1.0)};
  std::unique_ptr<mfem::ParMesh> mesh;
  std::shared_ptr<const ServingRoute> route;
};
SeamRoute PreflightRoute(const std::string &name, const std::filesystem::path &out)
{
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  request.preflight_only = true;
  SeamRoute held;
  std::ifstream in(MetalFixture(name) / "config.json");
  const nlohmann::json config = nlohmann::json::parse(in);
  held.iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    auto &m = held.iodata.domains.materials.emplace_back();
    m.attributes = material["Attributes"].get<std::vector<int>>();
    m.epsilon_r.s.fill(material["Permittivity"].get<double>());
  }
  held.iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  held.iodata.units = Units(1.0e-6, 3.8e-6);
  held.iodata.model.mesh = (MetalFixture(name) / "mesh.msh2").string();
  held.iodata.problem.output = out.string();
  mfem::Mesh serial(held.iodata.model.mesh);
  held.mesh = std::make_unique<mfem::ParMesh>(MPI_COMM_WORLD, serial);
  const Version4Run v4{std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                           "p6" / "store-built",
                       StoreRunKind::kElectrostatic};
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  held.route =
      RouteIdentification(request, held.iodata, *held.mesh, {0.5, 1.9, profile, "um"}, &v4);
  return held;
}

// The one pass directory of the seam under an output.
std::filesystem::path PassOf(const std::filesystem::path &out)
{
  std::vector<std::filesystem::path> passes;
  for (const auto &e :
       std::filesystem::directory_iterator(out / "diagnostics" / "identification-v2"))
  {
    passes.push_back(e.path());
  }
  REQUIRE(passes.size() == 1);
  return passes.front();
}

}  // namespace

TEST_CASE("IdentificationV2 route hand-over: the index's packed form is the owners' count, "
          "a claim kind a run and the owner-to-run index, each copied in order",
          "[identificationv2][Serial]")
{
  HandOver h;
  h.owners.resize(3);
  for (const int kind : {0, 1, 1, 0})
  {
    h.runs.emplace_back().claim_kind = static_cast<std::uint8_t>(kind);
  }
  h.owner_runs_off = {0, 1, 1, 3}, h.owner_runs = {2, 0, 3};
  std::string want;
  const auto put = [&want](const auto v)
  { want.append(reinterpret_cast<const char *>(&v), sizeof(v)); };
  put(std::uint64_t{3});
  put(std::uint64_t{4});
  for (const int kind : {0, 1, 1, 0})
  {
    put(static_cast<std::uint8_t>(kind));
  }
  put(std::uint64_t{4});
  for (const std::int64_t k : {0, 1, 1, 3})
  {
    put(k);
  }
  put(std::uint64_t{3});
  for (const std::int64_t r : {2, 0, 3})
  {
    put(r);
  }
  const RouteHandOver held(h);
  CHECK(PackHandOverIndex(held) == want);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 route hand-over: the hand-over's dump holds the root's "
    "whole hand-over's files, made and written on the root at every process count",
    "[identificationv2][Serial][Parallel]")
{
  const auto seam = PreflightRoute("M1", temp_dir / "dump");
  REQUIRE(seam.route != nullptr);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  REQUIRE(seam.route->root != nullptr);
  const HandOver &whole = seam.route->handover.Whole();
  auto files = HandOverDumpFiles(whole);
  files.merge(WiringDumpFiles(whole, seam.route->root->handed));
  const auto dir = PassOf(temp_dir / "dump") / "handover";
  std::size_t written = 0;
  for ([[maybe_unused]] const auto &e : std::filesystem::directory_iterator(dir))
  {
    written++;
  }
  CHECK(written == files.size());
  for (const auto &[name, bytes] : files)
  {
    INFO(name);
    CHECK(BytesOf(dir / name) == bytes);
  }
}

}  // namespace palace
