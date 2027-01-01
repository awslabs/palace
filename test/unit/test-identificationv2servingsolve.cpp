// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "identificationv2checkedentriestesting.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

fs::path StoreDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
}

// The test library's three 3D builds (test-identificationv2placement.cpp's).
const std::vector<std::string> kBuilds = {
    "3d/95b013290e4146c7b96c48e0a67f52d83a42963ccac2a7774c2cbb165a20ba7c/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001",
    "3d/c08d856368274104b509184ff86c126d2df56012d6aa14a65dc12913bb8cb979/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001",
    "3d/130982106ee64d7606e4775b74b0d5be89dd7f6b6d4f62a9f417557fa38611e5/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001"};

// One stored-model owner's own record a build of `builds` (owner o served by builds[o]),
// two owners on the first build, and a raw record (not served).
ServedEnergies ServedBy3d(const std::vector<std::string> &builds)
{
  ServedEnergies served;
  for (std::size_t o = 0; o <= builds.size(); o++)
  {
    ServedRecord &k = served.records.emplace_back();
    k.record.owner = static_cast<std::int64_t>(o), k.record.by = ServedBy::kStoredModel;
    ServedCover &cover = served.covers.emplace_back();
    cover.placement.owner = k.record.owner, cover.placement.taken = 0;
    cover.placement.candidates.emplace_back().placement.build =
        builds[(o < builds.size()) ? o : 0];
  }
  ServedRecord &raw = served.records.emplace_back();
  raw.record.owner = 99, raw.record.by = ServedBy::kRaw, raw.record.word = "NO-MODEL";
  return served;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 serving THE SERVED BUILDS' RECORDS READ OVER THE RANKS: the "
    "root's own reads to the bit, a build held is not read again, another store stops",
    "[identificationv2][Serial][Parallel]")
{
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  StoreReadOptions options;
  options.developer = true;
  ServingRoute route;
  route.store = StoreDir();
  route.checked = StoreReadCheckedEntries(StoreDir(), options);
  // The reference: the root alone, each build's entry read JSON-only, and the index's
  // names.
  StoreReadOptions json = options;
  json.json_only = true;
  const StoreIndex index = ReadStoreIndex(StoreDir(), json);
  REQUIRE(!index.refusal);
  const ServedEnergies all = ServedBy3d(kBuilds);
  ServedBuildRecords held;
  ReadServedBuildRecords(MPI_COMM_WORLD, route, options,
                         ServedBy3d({kBuilds[0], kBuilds[1]}), held);
  CHECK(held.store == StoreDir());
  CHECK(held.ma.size() == (root ? 2u : 0u));
  ReadServedBuildRecords(MPI_COMM_WORLD, route, options, all, held);  // only the third new
  REQUIRE(held.ma.size() == (root ? 3u : 0u));
  for (std::size_t b = 0; root && b < kBuilds.size(); b++)
  {
    const auto row =
        std::find_if(index.rows.begin(), index.rows.end(),
                     [&](const StoreIndexRow &r) { return r.name == kBuilds[b]; });
    REQUIRE(row != index.rows.end());
    const auto m = MaRecordOf(ReadStoredBuild(StoreDir(), index, *row, false, json).entry);
    const auto &h = held.ma.at(kBuilds[b]);
    REQUIRE(h.has_value() == m.has_value());
    CHECK((!m || (h->b_conv == m->b_conv && h->r == m->r && h->r_bar == m->r_bar)));
  }
  const auto from_held =
      root ? StoredEntriesOf(all.records, all, held) : std::vector<StoredEntryName>();
  const auto from_index =
      root ? StoredEntriesOf(all.records, all, index) : std::vector<StoredEntryName>();
  REQUIRE(from_held.size() == from_index.size());
  for (std::size_t k = 0; k < from_held.size(); k++)
  {
    CHECK((from_held[k].list == from_index[k].list &&
           from_held[k].key == from_index[k].key &&
           from_held[k].build == from_index[k].build));
  }
  // Another store met by the holder: a stop on every rank (never the first store's
  // records).
  ServingRoute other;
  other.store = StoreDir() / "another";
  CHECK_THROWS_AS(ReadServedBuildRecords(MPI_COMM_WORLD, other, options, all, held),
                  std::runtime_error);
  // A served build the index does not list: a stop on every rank, whichever rank reads it.
  ServedBuildRecords fresh;
  CHECK_THROWS_AS(ReadServedBuildRecords(MPI_COMM_WORLD, route, options,
                                         ServedBy3d({kBuilds[0], "3d/none"}), fresh),
                  std::runtime_error);
}

TEST_CASE(
    "IdentificationV2 serving THE SERVED BUILDS' RECORDS OF SECTION RUNS: each build's "
    "own MA record (two distinct ones) and its list and key, at every rank count",
    "[identificationv2][Serial][Parallel]")
{
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  const fs::path store =
      fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7s" / "store";
  const std::string tail = "/p10a-2.0.0/7cddf6691501a692/THEORY/b0001";
  const std::vector<std::string> builds = {
      "sections/880997bce37f0b046d83db3605295196331476043dc1ef13becfae064e2db2f6" + tail,
      "sections/c7a6bdad56241e368c44a1a320f1f187f3e8f2126fc32f12335f34d894839ed6" + tail};
  // Three section runs' records: runs 3 and 7 on the second build, run 5 on the first.
  ServedEnergies served;
  for (const auto &[run, b] :
       std::vector<std::pair<std::int64_t, std::size_t>>{{3, 1}, {5, 0}, {7, 1}})
  {
    ServedRecord &k = served.records.emplace_back();
    k.run = run, k.record.by = ServedBy::kSectionOwner;
    ServedRun &r = served.runs.emplace_back();
    r.run = run, r.build = builds[b];
  }
  ServingRoute route;
  route.store = store;
  const StoreReadOptions options;
  route.checked = StoreReadCheckedEntries(store, options);
  ServedBuildRecords held;
  ReadServedBuildRecords(MPI_COMM_WORLD, route, options, served, held);
  StoreReadOptions json = options;
  json.json_only = true;
  const StoreIndex index = ReadStoreIndex(store, json);
  REQUIRE(!index.refusal);
  for (std::size_t b = 0; root && b < builds.size(); b++)
  {
    const auto row =
        std::find_if(index.rows.begin(), index.rows.end(),
                     [&](const StoreIndexRow &r) { return r.name == builds[b]; });
    REQUIRE(row != index.rows.end());
    const auto m = MaRecordOf(ReadStoredBuild(store, index, *row, false, json).entry);
    REQUIRE(m.has_value());
    REQUIRE(held.ma.at(builds[b]).has_value());
    const MaRecord &h = *held.ma.at(builds[b]);
    CHECK((h.b_conv == m->b_conv && h.r == m->r && h.r_bar == m->r_bar));
  }
  if (root)  // the two records differ: a record filed under the other build is seen
  {
    CHECK(held.ma.at(builds[0])->b_conv != held.ma.at(builds[1])->b_conv);
    const auto a = StoredEntriesOf(served.records, served, held);
    const auto b = StoredEntriesOf(served.records, served, index);
    REQUIRE(a.size() == 3);
    for (std::size_t k = 0; k < a.size(); k++)
    {
      CHECK((a[k].list == "Sections" && a[k].list == b[k].list && a[k].key == b[k].key &&
             a[k].build == b[k].build));
    }
  }
}

// THE RECORDS FROM THE CHECKED BYTES: after the store read the library changes on the disk
// (the first section build's entry.json other bytes, the second's index row another
// sha256); the records read then are the unchanged run's (a build the route keeps the
// checked files of is described from them); read from the disk instead (no files kept),
// the changed entry is refused at its second read: a stop on every rank.
TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 serving THE SERVED BUILDS' RECORDS FROM THE CHECKED BYTES: a library "
    "changed on the disk after the store read gives the unchanged run's records",
    "[identificationv2][Serial][Parallel]")
{
  const std::string tail = "/p10a-2.0.0/7cddf6691501a692/THEORY/b0001";
  const std::vector<std::string> builds = {
      "sections/880997bce37f0b046d83db3605295196331476043dc1ef13becfae064e2db2f6" + tail,
      "sections/c7a6bdad56241e368c44a1a320f1f187f3e8f2126fc32f12335f34d894839ed6" + tail};
  ServedEnergies served;  // runs 3 and 7 on the second build, run 5 on the first
  for (const auto &[run, b] :
       std::vector<std::pair<std::int64_t, std::size_t>>{{3, 1}, {5, 0}, {7, 1}})
  {
    ServedRecord &k = served.records.emplace_back();
    k.run = run, k.record.by = ServedBy::kSectionOwner;
    ServedRun &r = served.runs.emplace_back();
    r.run = run, r.build = builds[b];
  }
  const StoreReadOptions options;
  ServingRoute route;
  route.store = temp_dir / "store";
  fs::copy(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7s" / "store",
           route.store, fs::copy_options::recursive);
  route.checked = StoreReadCheckedEntries(route.store, options);  // the store read
  ServedBuildRecords unchanged, changed;
  ReadServedBuildRecords(MPI_COMM_WORLD, route, options, served, unchanged);
  std::ofstream(route.store / builds[0] / "entry.json", std::ios::app) << "\n";
  const fs::path index_file = route.store / "process-library.json";
  auto index = nlohmann::json::parse(std::ifstream(index_file));
  for (auto &row : index.at("Sections"))
  {
    if (row.at("name") == builds[1])
    {
      row["entry_json_sha256"] = std::string(64, '0');
    }
  }
  std::ofstream(index_file, std::ios::trunc) << index.dump(1);
  ReadServedBuildRecords(MPI_COMM_WORLD, route, options, served, changed);
  REQUIRE(changed.ma.size() == unchanged.ma.size());
  CHECK(unchanged.ma.size() == (Mpi::Root(MPI_COMM_WORLD) ? 2u : 0u));
  for (const auto &[name, m] : unchanged.ma)
  {
    CAPTURE(name);
    const auto &c = changed.ma.at(name);
    REQUIRE((m.has_value() && c.has_value()));
    CHECK((c->b_conv == m->b_conv && c->r == m->r && c->r_bar == m->r_bar));
    const auto &e = changed.entry.at(name), &u = unchanged.entry.at(name);
    CHECK((e.list == u.list && e.key == u.key && e.build == u.build));
  }
  for (auto &[name, c] : route.checked)
  {
    c.files.reset();
  }
  ServedBuildRecords disk;
  std::string stop;
  try
  {
    ReadServedBuildRecords(MPI_COMM_WORLD, route, options, served, disk);
  }
  catch (const std::runtime_error &e)
  {
    stop = e.what();
  }
  CHECK(stop.find("refused at its second read") != std::string::npos);
}

// A STOP NAMED ON EVERY RANK (StopOnAnyRank): the second build's entry cannot be read (a
// copy of the store, its entry.json no JSON); build i is read by rank i mod P, so from 2
// ranks on rank 1 alone meets it. Every rank stops with the build's name, the ranks that
// read nothing among them.
TEST_CASE_METHOD(
    palace::test::SharedTempDir,
    "IdentificationV2 serving A STOP NAMED ON EVERY RANK: an entry that cannot "
    "be read by the rank it is dealt to stops every rank with its build's name",
    "[identificationv2][Serial][Parallel]")
{
  const fs::path store = temp_dir / "store";
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    fs::copy(StoreDir(), store, fs::copy_options::recursive);
    std::ofstream(store / kBuilds[1] / "entry.json", std::ios::trunc) << "{ no entry";
  }
  Mpi::Barrier(MPI_COMM_WORLD);
  StoreReadOptions options;
  options.developer = true;
  ServingRoute route;
  route.store = store;
  // The store read before the solve read the entry whole (it changed after it). With the
  // records it kept of a 3D build (its key and convergence), the changed entry is never
  // read again: no stop, every build answered on the root. A route whose checked entries
  // keep neither files nor records reads them from the disk: the stop below.
  route.checked = StoreReadCheckedEntries(StoreDir(), options);
  {
    ServedBuildRecords kept;
    std::string none;
    try
    {
      ReadServedBuildRecords(MPI_COMM_WORLD, route, options, ServedBy3d(kBuilds), kept);
    }
    catch (const std::runtime_error &e)
    {
      none = e.what();
    }
    CHECK(none.empty());
    CHECK(kept.ma.size() == (Mpi::Root(MPI_COMM_WORLD) ? kBuilds.size() : 0u));
  }
  for (auto &[name, c] : route.checked)
  {
    c.files.reset();
    c.convergence.reset();
  }
  ServedBuildRecords held;
  std::string stop;
  try
  {
    ReadServedBuildRecords(MPI_COMM_WORLD, route, options, ServedBy3d(kBuilds), held);
  }
  catch (const std::runtime_error &e)
  {
    stop = e.what();
  }
  CAPTURE(Mpi::Rank(MPI_COMM_WORLD), stop);
  CHECK(stop.find("a served build's entry is refused at its second read: " + kBuilds[1]) !=
        std::string::npos);
  CHECK(stop.find(kBuilds[0]) == std::string::npos);  // the builds read are not named
  CHECK(stop.find("second read") == stop.rfind("second read"));  // one text, every rank
  // A defect raised on every rank: the root holds every rank's text as gathered, every
  // other rank the lowest rank's alone (a message bounded by one text at any rank count).
  const int rank = Mpi::Rank(MPI_COMM_WORLD), P = Mpi::Size(MPI_COMM_WORLD);
  std::string each;
  try
  {
    StopOnAnyRank(MPI_COMM_WORLD, "the defect of rank " + std::to_string(rank) + ";");
  }
  catch (const std::runtime_error &e)
  {
    each = e.what();
  }
  CAPTURE(rank, each);
  CHECK(std::count(each.begin(), each.end(), ';') == (rank == 0 ? P : 1));
  CHECK(each.find("the defect of rank 0;") != std::string::npos);
}

// A 3D BUILD'S MA RECORD FROM THE STORE READ'S CHECKED ENTRY: the convergence record the
// store read kept of a 3D build is the one its records answer (every number to the bit),
// with its row's list and key; a build whose kept record is null has none. The test store's
// 3D entries hold no record: one is set in the kept entry, the disk's untouched.
TEST_CASE(
    "IdentificationV2 serving THE MA RECORD OF A 3D BUILD FROM ITS CHECKED ENTRY: the "
    "numbers the store read kept, with the build's list and key of record",
    "[identificationv2][Serial][Parallel]")
{
  StoreReadOptions options;
  options.developer = true;
  ServingRoute route;
  route.store = StoreDir();
  route.checked = StoreReadCheckedEntries(StoreDir(), options);
  const double b_conv = 0.015625, r = 0.1 / 3.0, r_bar = 0.7;
  auto &kept = route.checked.at(kBuilds[1]);
  REQUIRE(kept.convergence);
  CHECK(kept.convergence->is_null());  // the store's own: no record
  *kept.convergence = nlohmann::json{{"eps_conv", 0.02},
                                     {"r_bar", r_bar},
                                     {"types", {{"MA", {{"b_conv", b_conv}, {"r", r}}}}}};
  ServedBuildRecords held;
  ReadServedBuildRecords(MPI_COMM_WORLD, route, options, ServedBy3d(kBuilds), held);
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    REQUIRE(held.ma.size() == kBuilds.size());
    const auto &m = held.ma.at(kBuilds[1]);
    REQUIRE(m);
    CHECK((m->b_conv == b_conv && m->r == r && m->r_bar == r_bar));
    CHECK(!held.ma.at(kBuilds[0]));
    CHECK(held.entry.at(kBuilds[1]).list == "Entries3D");
    CHECK(held.entry.at(kBuilds[1]).key == kept.key);
    CHECK(!kept.key.empty());
  }
  else
  {
    CHECK(held.ma.empty());
  }
}
