// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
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

// A hand-made hand-over: three owners, four runs of claim kinds 0, 1, 1, 0, owner 1 without
// runs, owner 2 with runs 0 and 3; one owner's answer refused.
HandOver HandMadeHandOver()
{
  HandOver h;
  h.owners.resize(3);
  h.owners[1].reason = LookupReason::kInputRefused;
  for (const int kind : {0, 1, 1, 0})
  {
    StationRun &run = h.runs.emplace_back();
    run.claim_kind = static_cast<std::uint8_t>(kind), run.stretch = kind + 2;
    run.s_lo = 0.25 * kind, run.s_hi = 0.25 * kind + 1.0;
  }
  h.owner_runs_off = {0, 1, 1, 3}, h.owner_runs = {2, 0, 3};
  h.summary = "a hand-made hand-over";
  return h;
}

// Whether every rank's text is the root's.
bool RootTextEverywhere(MPI_Comm comm, const std::string &mine)
{
  std::string root = mine;
  auto n = static_cast<std::int64_t>(root.size());
  MPI_Bcast(&n, 1, MPI_INT64_T, 0, comm);
  root.resize(static_cast<std::size_t>(n));
  MPI_Bcast(root.data(), static_cast<int>(n), MPI_CHAR, 0, comm);
  int same = (root == mine) ? 1 : 0;
  MPI_Allreduce(MPI_IN_PLACE, &same, 1, MPI_INT, MPI_MIN, comm);
  return same == 1;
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

TEST_CASE(
    "IdentificationV2 route hand-over: the index form answers the whole form's counts, "
    "claim kinds and owner-to-run index; a short or a long pack is refused",
    "[identificationv2][Serial]")
{
  const RouteHandOver whole(HandMadeHandOver());
  const std::string bytes = PackHandOverIndex(whole);
  const RouteHandOver index = UnpackHandOverIndex(bytes);
  CHECK(whole.HoldsWhole());
  CHECK_FALSE(index.HoldsWhole());
  CHECK(index.OwnerCount() == 3);
  REQUIRE(index.RunCount() == whole.RunCount());
  for (std::size_t r = 0; r < whole.RunCount(); r++)
  {
    CHECK(index.RunClaimKind(r) == whole.RunClaimKind(r));
  }
  CHECK(std::ranges::equal(index.OwnerRunsOff(), whole.OwnerRunsOff()));
  CHECK(std::ranges::equal(index.OwnerRuns(), whole.OwnerRuns()));
  CHECK(PackHandOverIndex(index) == bytes);
  using Catch::Matchers::ContainsSubstring;
  CHECK_THROWS_WITH(
      UnpackHandOverIndex(std::string_view(bytes).substr(0, bytes.size() - 1)),
      ContainsSubstring("truncated"));
  CHECK_THROWS_WITH(UnpackHandOverIndex(bytes + "x"),
                    ContainsSubstring("bytes after the hand-over's index"));
  const RouteHandOver empty{HandOver()};  // the whole form of an empty hand-over
  CHECK(empty.HoldsWhole());
  CHECK((empty.OwnerCount() == 0 && empty.RunCount() == 0 && empty.Whole().runs.empty()));
}

TEST_CASE(
    "IdentificationV2 route hand-over: the broadcast leaves the whole on the root and "
    "the root's index on every other rank; its stops are told on every rank",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const RouteHandOver held = BroadcastHandOver(comm, HandMadeHandOver, HandOverPolicy{});
  CHECK(held.HoldsWhole() == root);
  CHECK(PackHandOverIndex(held) == PackHandOverIndex(RouteHandOver(HandMadeHandOver())));
  CHECK(RootTextEverywhere(comm, PackHandOverIndex(held)));
  if (root)
  {
    CHECK(PackHandOver(held.Whole()) == PackHandOver(HandMadeHandOver()));
  }
  const auto text = [comm](const std::function<HandOver()> &work, const HandOverPolicy &p)
  {
    try
    {
      BroadcastHandOver(comm, work, p);
    }
    catch (const std::runtime_error &e)
    {
      return std::string(e.what());
    }
    return std::string();
  };
  HandOverPolicy closed;
  closed.geometry = ResponseCorrection::GeometryFailurePolicy::FAIL_CLOSED;
  const std::string geometry = text(
      []()
      {
        HandOver h = HandMadeHandOver();
        h.records.emplace_back();
        return h;
      },
      closed);
  const std::string thrown =
      text([]() -> HandOver { throw std::logic_error("a planted failure"); }, {});
  CHECK(!geometry.empty());
  CHECK_THAT(thrown, Catch::Matchers::ContainsSubstring("a planted failure"));
  CHECK(RootTextEverywhere(comm, geometry + "\n" + thrown));
}

TEST_CASE("IdentificationV2 route hand-over: an index of a wrong shape is refused where it "
          "is read, and the broadcast tells it on every rank",
          "[identificationv2][Serial][Parallel]")
{
  // Each a defect of the root's whole that its pack keeps: well framed, wrong in shape.
  const std::vector<std::function<void(HandOver &)>> defects = {
      [](HandOver &h) { h.owner_runs_off = {0, 1, 3}; },        // an offset short
      [](HandOver &h) { h.owner_runs_off = {0, 1, 1, 3, 3}; },  // an offset more
      [](HandOver &h) { h.owner_runs_off = {1, 1, 1, 3}; },     // not from 0
      [](HandOver &h) { h.owner_runs_off = {0, 2, 1, 3}; },     // decreasing
      [](HandOver &h) { h.owner_runs_off = {0, 1, 1, 2}; },     // short of the owner runs
      [](HandOver &h) { h.owner_runs = {2, 0, 4}; },            // a run beyond the runs
      [](HandOver &h) { h.owner_runs = {2, -1, 3}; }};          // a run below 0
  MPI_Comm comm = Mpi::World();
  using Catch::Matchers::ContainsSubstring;
  for (std::size_t d = 0; d < defects.size(); d++)
  {
    CAPTURE(d);
    HandOver bad = HandMadeHandOver();
    defects[d](bad);
    CHECK_THROWS_WITH(
        UnpackHandOverIndex(PackHandOverIndex(RouteHandOver(bad))),
        ContainsSubstring("is not an owner-to-run index of 3 owners and 4 runs"));
    std::string text;
    try
    {
      BroadcastHandOver(comm, [&bad]() { return bad; }, HandOverPolicy{});
    }
    catch (const std::runtime_error &e)
    {
      text = e.what();
    }
    // One process holds the whole alone: no index is read. Else every rank stops, the root
    // naming another rank, every other rank its own index's shape.
    CHECK(text.empty() == (Mpi::Size(comm) == 1));
    if (!Mpi::Root(comm))
    {
      CHECK_THAT(text, ContainsSubstring("is not an owner-to-run index"));
    }
  }
}

// A read of the whole on a rank that holds the index ends the job with its line, the reader
// named, never an empty answer. Run only by its ctest entries
// failfast-HandOverWholeOffRootAbortsAllRanks-np2 and -np4
// (PALACE_TEST_HANDOVER_WHOLE_OFF_ROOT=1, passing on the line within their timeouts); in a
// sweep it is skipped.
TEST_CASE("IdentificationV2 route hand-over: a read of the whole off the root ends the job",
          "[identificationv2][Parallel]")
{
  const char *enabled = std::getenv("PALACE_TEST_HANDOVER_WHOLE_OFF_ROOT");
  if (!enabled || std::string_view(enabled) != "1" || Mpi::Size(Mpi::World()) < 2)
  {
    SKIP("Set PALACE_TEST_HANDOVER_WHOLE_OFF_ROOT=1 on 2 or more ranks (the job must "
         "abort)");
  }
  const RouteHandOver held = BroadcastHandOver(Mpi::World(), HandMadeHandOver, {});
  if (!Mpi::Root(Mpi::World()))
  {
    CHECK(held.Whole().runs.size() == 4);  // the defect: it ends every rank
  }
  Mpi::Barrier(Mpi::World());
  FAIL("A read of the whole off the root did not end the job!");
}

// A read of an unset route hand-over (made by default or moved from) ends the job with its
// line, the reader named, never an empty answer. Run only by its ctest entries
// failfast-HandOverUnsetReadAbortsAllRanks-default-np1, -moved-np1 and -moved-np2
// (PALACE_TEST_HANDOVER_UNSET_READ=default or moved, passing on the line within their
// timeouts); in a sweep it is skipped.
TEST_CASE("IdentificationV2 route hand-over: a read of an unset hand-over ends the job",
          "[identificationv2][Serial][Parallel]")
{
  const char *form = std::getenv("PALACE_TEST_HANDOVER_UNSET_READ");
  const std::string_view which = form ? form : "";
  if (which != "default" && which != "moved")
  {
    SKIP("Set PALACE_TEST_HANDOVER_UNSET_READ=default or moved (the job must abort)");
  }
  RouteHandOver held = BroadcastHandOver(Mpi::World(), HandMadeHandOver, {});
  if (which == "default")
  {
    const RouteHandOver unset;
    CHECK(unset.OwnerCount() == 0);  // the defect: it ends every rank
  }
  else
  {
    const RouteHandOver taken = std::move(held);
    CHECK(taken.RunCount() == 4);
    CHECK(held.RunCount() == 4);  // the defect: it ends every rank
  }
  Mpi::Barrier(Mpi::World());
  FAIL("A read of an unset hand-over did not end the job!");
}

}  // namespace palace
