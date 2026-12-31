// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE FIXTURE FIX3D-A: a synthetic device (a pad in a pocket of the ground plane, two
// ground fingers, a round hole, a port face; no chip data) whose store holds the builders'
// own entries at a TEST RECIPE (test/identificationv2/fix3d: the generator, its recipe and
// README): the pocket's corner K1 and the finger roots' window W2 BUILT, the finger ends'
// window W1 stored NOT-BUILT, the island's corner K2 not built (its key absent), the
// straight section built and the hole's curved one not. The cases: the product's plan of
// the device against the store; the store read with every check on every rank and a planted
// byte of each pinned file refused by name; the fixture's bytes against MANIFEST.tsv; the
// store refused at load for the public single-transmon library's layers (the test store's
// process is synthetic).

#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "models/surfaceresponselibrarycheck.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"
#include "utils/units.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;
using json = nlohmann::json;

namespace
{

fs::path FixtureDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "fix3d";
}

fs::path StoreDir()
{
  return FixtureDir() / "store";
}

std::string BytesIn(const fs::path &path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

json FixtureConfig()
{
  return json::parse(BytesIn(FixtureDir() / "config-es.json"));
}

// The device's IoData as the seam reads it (the preflight cases' form): its materials and
// boundaries from config-es.json, lengths in um (L0 = 1 um, Lc = 1 um: the mesh as stored).
IoData FixtureIoData(const fs::path &out)
{
  const json config = FixtureConfig();
  IoData iodata(Units(1.0e-6, 1.0e-6));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    auto &m = iodata.domains.materials.emplace_back();
    m.attributes = material["Attributes"].get<std::vector<int>>();
    m.epsilon_r.s.fill(material["Permittivity"].get<double>());
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.model.refinement.max_it = 0;
  iodata.model.mesh = (FixtureDir() / config["Model"]["Mesh"].get<std::string>()).string();
  iodata.problem.output = out.string();
  return iodata;
}

// The key of a 3D build's name 3d/<key>/<recipe>/<profile>/<form>/b<NNNN>.
std::string KeyOfBuild(const std::string &name)
{
  const auto a = name.find('/') + 1;
  return name.substr(a, name.find('/', a) - a);
}

// The four plan keys of the device (keys.plan3d on the product's preflight; the
// generator's plan3d/build-list.tsv): K1 the pocket's corners, K2 the island's corners, W1
// the finger ends, W2 the finger roots.
const std::string kK1 = "8fac5f4207e6484c4b9f3f92bf4bea37e9c5f9f7b2bc3ca04d5ec2ba12c37903";
const std::string kK2 = "7ff3572843f2c67c60bc440afa5c420bbfa28ee8781c0331a5a3e49a5af84637";
const std::string kW1 = "9746436e0fcbce60a54dd67fb903fdfce337ac02c5b2fe2088cf5a91ae5ca09f";
const std::string kW2 = "77ed3406e662c660a299b319fb322ed64eb17203ecf14f2025a2fcf4e98b643b";

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d THE PLAN: the product plans the device's 14 3D "
                 "owners on its four keys (members 4, 4, 2, 4) and 11 section owners; "
                 "against the fixture's store K1 and W2 serve 8 owners by stored models, "
                 "W1's 2 are raw by NOT-BUILT, K2's 4 and the hole's stretch raw by "
                 "NO-MODEL; the straight section serves the other 10 stretches",
                 "[identificationv2][Serial][Parallel]")
{
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  request.preflight_only = true;
  request.developer = true;
  const auto out = temp_dir / "plan";
  IoData iodata = FixtureIoData(out);
  mfem::Mesh serial(iodata.model.mesh);
  // THE MESH'S OWN CENSUS (a short of the island to the ground moves a triangle's attribute
  // and joins the two conductors): its boundary triangles by attribute (3 the outer faces,
  // 5 the ground, 8 the substrate's top, 9 the island, 20 the port face).
  std::map<int, int> triangles;
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    triangles[serial.GetBdrAttribute(be)]++;
  }
  CHECK(triangles ==
        std::map<int, int>{{3, 1334}, {5, 1226}, {8, 1065}, {9, 282}, {20, 30}});
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const Version4Run v4{StoreDir(), StoreRunKind::kElectrostatic};
  const auto route = RouteIdentification(request, iodata, mesh,
                                         ProcessOfStoreIndex(index.fields, 1.0), &v4);
  REQUIRE(route != nullptr);
  CHECK(route->handover.OwnerCount() == 14);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  // The device's conductors as the product reads them: the ground and the island, apart.
  REQUIRE(route->root != nullptr);
  auto conductors = route->root->conductor_attributes;
  std::sort(conductors.begin(), conductors.end());
  CHECK(conductors == std::vector<std::vector<int>>{{5}, {9}});
  // The owner list's tiers (the preflight's owners.npz): 11 section homes (tier 1), 8
  // corners (tier 2) and 6 windows (tier 3).
  const auto owners = npy::ReadNpz(out / "identification-v2-preflight" / "owners.npz");
  const auto &tier = owners.at("tier");
  std::map<int, int> by_tier;
  for (const auto t : tier.data)
  {
    by_tier[static_cast<unsigned char>(t)]++;
  }
  CHECK(by_tier == std::map<int, int>{{1, 11}, {2, 8}, {3, 6}});
  // The 14 3D owners by the key of the build they match (none: the key is absent).
  const auto plan = PlanServing(*route);
  const auto &answers = route->handover.Whole().owners;
  REQUIRE(answers.size() == 14);
  REQUIRE(plan.owner_by.size() == 14);
  std::map<std::string, int> members;
  std::map<std::string, std::multiset<ServedBy>> served;
  const auto many = [](int n, ServedBy by)
  {
    std::multiset<ServedBy> s;
    for (int k = 0; k < n; k++)
    {
      s.insert(by);
    }
    return s;
  };
  for (std::size_t i = 0; i < answers.size(); i++)
  {
    const std::string key =
        answers[i].candidates.empty()
            ? "none: " + plan.owner_word[i]
            : KeyOfBuild(route->builds.at(answers[i].candidates[0].entry));
    members[key]++;
    served[key].insert(plan.owner_by[i]);
  }
  // K1 and W2 by their builds; W1 by its NOT-BUILT build (no 3D owner of this device has a
  // station run of its own, so a NOT-BUILT one is RAW by that word); K2, whose key the
  // store lacks, RAW by the lookup's NO-MODEL.
  INFO("members " << json(members).dump());
  CHECK(members == std::map<std::string, int>{
                       {kK1, 4}, {kW2, 4}, {"none: NOT-BUILT", 2}, {"none: NO-MODEL", 4}});
  CHECK(served[kK1] == many(4, ServedBy::kStoredModel));
  CHECK(served[kW2] == many(4, ServedBy::kStoredModel));
  CHECK(served["none: NOT-BUILT"] == many(2, ServedBy::kRaw));
  CHECK(served["none: NO-MODEL"] == many(4, ServedBy::kRaw));
  for (std::size_t i = 0; i < answers.size(); i++)
  {
    CHECK((plan.owner_word[i] != "NOT-BUILT" || answers[i].cause == "LEG"));  // W1's cause
  }
  CHECK(plan.ledger.rows == 14);
  CHECK(plan.ledger.raw_owners.at("NO-MODEL")[0] == 4);
  CHECK(plan.ledger.raw_owners.at("NOT-BUILT")[0] == 2);
  // The 11 section owners' stretches: 10 runs served by the straight section (its one
  // build), the hole's one stretch RAW by its word (its curved key absent from the store).
  std::map<std::string, std::int64_t> raw;
  for (const auto &[word, n] : plan.ledger.raw_stations)
  {
    raw[word] = n[0];
  }
  const auto section =
      std::find_if(index.rows.begin(), index.rows.end(),
                   [](const StoreIndexRow &r) { return r.family == "SECTION"; });
  REQUIRE(section != index.rows.end());
  CHECK(plan.ledger.runs == 11);
  REQUIRE(plan.stretches.size() == 10);
  for (const auto &st : plan.stretches)
  {
    CHECK(st.owner == -1);
    CHECK(st.by == ServedBy::kSectionOwner);
    CHECK(st.builds == std::vector<std::string>{section->name});
  }
  CHECK(raw == std::map<std::string, std::int64_t>{{"NO-MODEL", 27}});
  CHECK(plan.ledger.station_count[static_cast<std::size_t>(ServedBy::kSectionOwner)] + 27 ==
        plan.ledger.stations);
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d THE STORE READ: every build read with every check "
                 "on every rank (the index's ModeCount 160 and LimitForm NONE, NPZ-SHA "
                 "on); a planted byte of each pinned file refused by name",
                 "[identificationv2][Serial][Parallel]")
{
  StoreReadOptions options;
  options.developer = true;
  options.check_npz_sha256 = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  CHECK(index.fields.at("ModeCount") == kModeCount);
  CHECK(index.fields.at("LimitForm").at("form") == "NONE");
  CHECK(!index.test);
  CHECK(index.key_refusals.empty());
  CHECK(Version4IndexRows(index, (StoreDir() / "process-library.json").string()).empty());
  std::map<std::string, std::string> state;
  std::string reading;
  for (const auto &row : index.rows)
  {
    const auto build = ReadStoredBuild(StoreDir(), index, row, false, options);
    CAPTURE(row.name,
            build.refusal ? build.refusal->check + ": " + build.refusal->what : "");
    CHECK(!build.refusal);
    CHECK((row.state != "BUILT" || build.has_arrays));
    state[row.family + " " + row.key] = row.state + (row.served ? " served" : "");
    reading += row.name + " " + row.state + " " + std::to_string(build.stored.X.size()) +
               " " + std::to_string(build.stored.responses.size()) + "\n";
  }
  CHECK(state == std::map<std::string, std::string>{
                     {"3D " + kK1, "BUILT served"},
                     {"3D " + kW2, "BUILT served"},
                     {"3D " + kW1, "NOT-BUILT served"},
                     {"SECTION " + index.rows.back().key, "BUILT served"}});
  // Every rank read the same: the root's reading broadcast and compared.
  std::string root = Mpi::Root(MPI_COMM_WORLD) ? reading : std::string();
  int n = static_cast<int>(root.size());
  Mpi::Broadcast(1, &n, 0, MPI_COMM_WORLD);
  root.resize(static_cast<std::size_t>(n));
  Mpi::Broadcast(n, root.data(), 0, MPI_COMM_WORLD);
  CHECK(reading == root);
  // One planted byte in each pinned file of K1's build (entry.json, pinned by the index's
  // row; entry.npz, pinned by entry.json's npz_sha256): its read refuses it by name.
  const auto k1 = std::find_if(index.rows.begin(), index.rows.end(),
                               [](const StoreIndexRow &r) { return r.key == kK1; });
  REQUIRE(k1 != index.rows.end());
  for (const auto &[file, check] : std::vector<std::pair<std::string, std::string>>{
           {"entry.json", "JSON-SHA"}, {"entry.npz", "NPZ-SHA"}})
  {
    const auto planted = temp_dir / ("planted-" + file);
    fs::copy(StoreDir(), planted, fs::copy_options::recursive);
    const auto path = planted / k1->name / file;
    std::string bytes = BytesIn(path);
    auto at = bytes.size() / 2;
    if (file == "entry.json")
    {
      at = bytes.find_first_of("123456789",
                               at);  // a digit for another: the JSON still reads
    }
    bytes[at] = static_cast<char>(bytes[at] == '1' ? '2' : (bytes[at] ^ 0x01));
    std::ofstream(path, std::ios::binary) << bytes;
    const auto again = ReadStoreIndex(planted, options);
    REQUIRE(!again.refusal);
    const auto build = ReadStoredBuild(planted, again, *k1, false, options);
    CAPTURE(file);
    REQUIRE(build.refusal);
    CHECK(build.refusal->check == check);
  }
}

TEST_CASE("IdentificationV2 fix3d THE FIXTURE's BYTES: every file of the fixture as "
          "MANIFEST.tsv pins it (bytes and sha256), and no file it does not list",
          "[identificationv2][Serial]")
{
  std::ifstream manifest(FixtureDir() / "MANIFEST.tsv");
  REQUIRE(manifest.good());
  std::set<std::string> listed;
  std::string line;
  while (std::getline(manifest, line))
  {
    if (line.empty() || line[0] == '#')
    {
      continue;
    }
    std::istringstream row(line);
    std::string file, sha256;
    std::uintmax_t bytes = 0;
    row >> file >> bytes >> sha256;
    CAPTURE(file);
    const auto path = FixtureDir() / file;
    REQUIRE(fs::is_regular_file(path));
    CHECK(fs::file_size(path) == bytes);
    CHECK(Sha256Hex(BytesIn(path)) == sha256);
    listed.insert(file);
  }
  std::set<std::string>
      present;  // the kept tables of the driver cases (expected-*/) apart:
  for (const auto &e : fs::recursive_directory_iterator(FixtureDir()))  // read cell by cell
  {
    const auto rel = fs::relative(e.path(), FixtureDir()).generic_string();
    if (e.is_regular_file() && rel != "MANIFEST.tsv" && rel.rfind("expected-", 0) != 0)
    {
      present.insert(rel);
    }
  }
  CHECK(present == listed);
  CHECK(listed.size() == 11);
}

TEST_CASE("IdentificationV2 fix3d THE TEST STORE's OWN PROCESS: the load check accepts the "
          "fixture's configuration and refuses, by name, the public single-transmon "
          "library's layers against the store (2 nm; SA 4.0, MS 11.45, MA 10.0)",
          "[identificationv2][Serial]")
{
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  const auto library = StoreCheckLibrary(index, StoreDir(), 1.0);  // the device's L0: um
  REQUIRE(library.refusal.empty());
  const auto judge = [&library](const json &c)
  {
    IoData iodata(c, false);
    const auto &request = *iodata.solver.electrostatic.response_correction;
    const auto targets = LibraryCheckTargets(iodata, request);
    return JudgeLibraryRows(FindLibraryLoadRows(iodata, request, targets, library),
                            targets);
  };
  json config = FixtureConfig();
  config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      (StoreDir() / "process-library.json").string();
  config["Model"]["Mesh"] = (FixtureDir() / "fix3d-a.msh2").string();
  CHECK(judge(config).Empty());
  const std::map<std::string, double> transmon = {{"SA", 4.0}, {"MS", 11.45}, {"MA", 10.0}};
  for (auto &d : config["Boundaries"]["Postprocessing"]["Dielectric"])
  {
    d["Thickness"] = 0.002;
    d["Permittivity"] = transmon.at(d["Type"].get<std::string>());
  }
  const auto report = judge(config);
  CHECK(report.stop);
  CHECK(report.beyond_rule);
  std::set<std::string> named;
  for (const auto &row : report.rows)
  {
    CHECK(row.kind == LibraryCheckRow::Kind::EFFECT);
    named.insert(row.quantity);
  }
  CHECK(named == std::set<std::string>{"SA layer thickness", "SA layer permittivity",
                                       "MS layer thickness", "MS layer permittivity",
                                       "MA layer thickness", "MA layer permittivity"});
}
