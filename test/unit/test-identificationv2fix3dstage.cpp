// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE STORED MODELS' STAGE ON THE FIXTURE FIX3D-A: the device's route against the fixture's
// store (K1's four placements and W2's four served by stored models, W1's two raw
// NOT-BUILT, K2's four raw NO-MODEL, ten straight section runs) and its serving under
// potentials constant on each conductor. The cases: the rounds with a real placement at
// triangle budgets the stage's own argument sets; the key's pass by energy; the dealt
// section runs; the per-part block on parts of distinct contact readings and records; the
// NOT-BUILT window read raw and counted; a build whose entry changes while the stage holds
// it (no stop; served and described from the bytes the store read checked) and before the
// stage (refused by JSON-SHA), and one byte of its archive that keeps the archive's
// structure (refused at the full read by NPZ-SHA): each counted by the check's name; files
// of record gone or half written (an archive, a section's archive, an entry.json, the
// index) and a section's archive changed; a structural refusal held, counted by neither
// check; an archive changed before the lookup; the stage lines' words by known answer.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "identificationv2fix3dtesting.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "models/identificationv2servingplacingpass.hpp"
#include "models/laplaceoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
using namespace palace::test::fix3d;
namespace fs = std::filesystem;

namespace
{

// The four plan keys' two stored builds (the generator's plan3d/build-list.tsv): K1 the
// pocket's corners (the served corner class), W2 the finger roots.
const std::string kK1 = "8fac5f4207e6484c4b9f3f92bf4bea37e9c5f9f7b2bc3ca04d5ec2ba12c37903";
const std::string kW2 = "77ed3406e662c660a299b319fb322ed64eb17203ecf14f2025a2fcf4e98b643b";

// The stored triangles of the build of key `key` (the rounds' work of one placement).
std::int64_t StoredTriangles(const std::string &key)
{
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  const auto row = std::find_if(index.rows.begin(), index.rows.end(),
                                [&key](const StoreIndexRow &r) { return r.key == key; });
  REQUIRE(row != index.rows.end());
  const auto build = ReadStoredBuild(StoreDir(), index, *row, false, options);
  REQUIRE(!build.refusal);
  return static_cast<std::int64_t>(build.stored.cells.size() / 3);
}

// ONE SERVING OF THE STAGE (ServeEnergies, every field part at once) at the triangle
// budget `budget` (the stage's own argument, ServingSettings::triangle_budget): the root's
// records and runs, the rounds the stage walked (its chunk consumer's calls before the
// last, the same on every rank) and the rounds it told (ChunkRounds at the last call), the
// placements this rank walked and the section runs dealt to it (the section hook).
struct StageServed
{
  std::vector<ServedRecord> records;
  std::vector<ServedRun> runs;
  int rounds = 0;
  double told = 0.0;
  std::int64_t walked = 0, dealt = 0;
};
StageServed ServeStage(Seam &seam, const Potentials &potentials, std::int64_t budget)
{
  SolvedRun run = RunOf(seam);
  run.settings.models.triangle_budget = budget;
  const bool root = Mpi::Root(seam.mesh->GetComm());
  const ServingPlan plan = root ? PlanServing(*seam.route) : ServingPlan();
  const std::vector<double> excitation(potentials.pointers.size(), 1.0);
  StageServed out;
  auto served = ServeEnergies(
      *seam.mesh, *seam.route, plan, run.options, potentials.pointers, excitation,
      run.settings,
      [&out](const WalkedChunk &chunk)
      {
        if (!chunk.last)
        {
          out.rounds++, out.walked += static_cast<std::int64_t>(chunk.members.size());
        }
        else if (chunk.rounds != nullptr)
        {
          out.told = chunk.rounds->rounds;
        }
      },
      0, [&out](const SectionPass &pass)
      { out.dealt += static_cast<std::int64_t>(pass.stretches.size()); });
  out.records = std::move(served.records);
  out.runs = std::move(served.runs);
  return out;
}

// The rounds of ScheduleRounds on one rank (every placement and cell there) at `budget`.
int OneRankRounds(const std::vector<std::int64_t> &w, std::int64_t budget)
{
  const std::vector<int> zero(w.size(), 0);
  const auto round = ScheduleRounds(zero, w, zero, 1, budget, nullptr, std::vector<int>{0});
  return static_cast<int>(*std::max_element(round.begin(), round.end()) + 1);
}

// K1's row of the fixture's index (its build's name: its directory in the store).
StoreIndexRow K1Row()
{
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  const auto k1 = std::find_if(index.rows.begin(), index.rows.end(),
                               [](const StoreIndexRow &r) { return r.key == kK1; });
  REQUIRE(k1 != index.rows.end());
  return *k1;
}

// The fixture's one section build's row.
StoreIndexRow SectionRow()
{
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(std::count_if(index.rows.begin(), index.rows.end(),
                        [](const StoreIndexRow &r) { return r.family == "SECTION"; }) == 1);
  return *std::find_if(index.rows.begin(), index.rows.end(),
                       [](const StoreIndexRow &r) { return r.family == "SECTION"; });
}

// THE FILES OF RECORD GONE UNDER THE RUN (the index as it was): K1's or the section's
// archive removed.
void RemoveK1Archive(const fs::path &store)
{
  REQUIRE(fs::remove(store / K1Row().name / "entry.npz"));
}
void RemoveSectionArchive(const fs::path &store)
{
  REQUIRE(fs::remove(store / SectionRow().name / "entry.npz"));
}

// K1'S ENTRY.JSON HALF WRITTEN under the run (its first half; the index as it was).
void TruncateK1Entry(const fs::path &store)
{
  const auto path = store / K1Row().name / "entry.json";
  const std::string bytes = BytesIn(path);
  std::ofstream(path, std::ios::binary | std::ios::trunc)
      << bytes.substr(0, bytes.size() / 2);
}

// `old` replaced by `now` once in the file at `path` (a pin: a sha256 in hex).
void Repin(const fs::path &path, const std::string &old, const std::string &now)
{
  std::string bytes = BytesIn(path);
  const auto at = bytes.find(old);
  REQUIRE(at != std::string::npos);
  bytes.replace(at, old.size(), now);
  std::ofstream(path, std::ios::binary) << bytes;
}

// THE INDEX RE-WRITTEN WITHOUT K1'S ROW (still parseable, between the store read and the
// serving's read): the library changed under the run as a re-made index without that build
// would change it.
void DropK1Row(const fs::path &store)
{
  const auto path = store / "process-library.json";
  auto index = nlohmann::json::parse(BytesIn(path));
  auto &rows = index.at("Entries3D");
  const std::size_t n = rows.size();
  rows.erase(std::remove_if(rows.begin(), rows.end(), [](const nlohmann::json &r)
                            { return r.at("name") == K1Row().name; }),
             rows.end());
  REQUIRE(rows.size() + 1 == n);
  std::ofstream(path, std::ios::binary | std::ios::trunc) << index.dump(1);
}

// K1'S ENTRY RE-MADE (one digit of entry.json for another: it still reads), its index pin
// with it (the library changed as a re-make of the build would change it).
void RemakeEntry(const fs::path &store)
{
  const auto path = store / K1Row().name / "entry.json";
  std::string bytes = BytesIn(path);
  const std::string old_sha = Sha256Hex(bytes);
  const auto at = bytes.find_first_of("123456789", bytes.size() / 2);
  bytes[at] = (bytes[at] == '1') ? '2' : '1';
  std::ofstream(path, std::ios::binary) << bytes;
  Repin(store / "process-library.json", old_sha, Sha256Hex(bytes));
}

// ONE BYTE OF K1'S ARCHIVE THAT KEEPS ITS STRUCTURE: the lowest byte of one basis value of
// V away from 0 (an ulp: far under the modes' orthonormality bar 1e-10), the archive packed
// again with the member's CRC-32 (FormatNpzFiles); every structural check passes it. With
// `repin`, entry.json's npz_sha256 and the index's pin of entry.json follow (a build of
// record whose archive holds that byte).
void ChangeBasisByte(const fs::path &store, bool repin)
{
  const fs::path dir = store / K1Row().name;
  const std::string old_npz = BytesIn(dir / "entry.npz");
  auto files = npy::ReadNpzFiles(dir / "entry.npz");
  std::string &v = files.at("V");
  const std::size_t data =
      10 + (static_cast<std::uint8_t>(v[8]) | (static_cast<std::uint8_t>(v[9]) << 8));
  std::size_t at = data + 8 * ((v.size() - data) / 16);  // the middle value, then on
  double value = 0.0;
  for (; at + 8 <= v.size(); at += 8)
  {
    std::memcpy(&value, v.data() + at, 8);
    if (std::abs(value) > 1.0e-3)
    {
      break;
    }
  }
  REQUIRE(at + 8 <= v.size());
  v[at] = static_cast<char>(static_cast<std::uint8_t>(v[at]) ^ 1u);
  const std::string npz = npy::FormatNpzFiles(files);
  std::ofstream(dir / "entry.npz", std::ios::binary) << npz;
  if (repin)
  {
    const std::string old_json = BytesIn(dir / "entry.json");
    Repin(dir / "entry.json", Sha256Hex(old_npz), Sha256Hex(npz));
    Repin(store / "process-library.json", Sha256Hex(old_json),
          Sha256Hex(BytesIn(dir / "entry.json")));
  }
}

// ONE BYTE IN THE MIDDLE OF K1'S ARCHIVE, the archive not packed again: its member's CRC-32
// refuses it too, but the archive's sha256 is read first (NPZ-SHA before any structural
// check).
void ChangeArchiveByte(const fs::path &store)
{
  const fs::path npz = store / K1Row().name / "entry.npz";
  std::string bytes = BytesIn(npz);
  bytes[bytes.size() / 2] =
      static_cast<char>(static_cast<std::uint8_t>(bytes[bytes.size() / 2]) ^ 1u);
  std::ofstream(npz, std::ios::binary) << bytes;
}

// ONE BYTE IN THE MIDDLE OF THE SECTION'S ARCHIVE (not packed again): NPZ-SHA at its read.
void ChangeSectionArchiveByte(const fs::path &store)
{
  const fs::path npz = store / SectionRow().name / "entry.npz";
  std::string bytes = BytesIn(npz);
  bytes[bytes.size() / 2] =
      static_cast<char>(static_cast<std::uint8_t>(bytes[bytes.size() / 2]) ^ 1u);
  std::ofstream(npz, std::ios::binary) << bytes;
}

// K1'S ARCHIVE DAMAGED AND PINNED AS OF RECORD (one byte in its middle, its member's CRC-32
// not made again; entry.json's npz_sha256 and the index's pin of entry.json follow): the
// hash passes it, a structural check (CRC) refuses it at the serving's full read.
void DamageArchivePinned(const fs::path &store)
{
  const fs::path dir = store / K1Row().name;
  const std::string old_npz = BytesIn(dir / "entry.npz"),
                    old_json = BytesIn(dir / "entry.json");
  ChangeArchiveByte(store);
  Repin(dir / "entry.json", Sha256Hex(old_npz), Sha256Hex(BytesIn(dir / "entry.npz")));
  Repin(store / "process-library.json", Sha256Hex(old_json),
        Sha256Hex(BytesIn(dir / "entry.json")));
}

// THE STAGE AND THE SERVED BUILDS' RECORDS ON A SCRATCH COPY OF THE STORE (`dir`/store),
// the library changed by `change` (none: an unchanged run) at `when`: kBeforeLoad, before
// the seam's store read; kBeforeStage, after it and before the stage; kWhileHeld, at the
// stage's last chunk call (every build it serves from held). What they told: the root's
// records in bits, the last call's count of builds refused by each hash check, this rank's
// holds of K1 and its refusal's check, its placements' words where a hash check refused a
// candidate, the records' stop ("": none) and the records held.
enum class ChangeAt
{
  kBeforeLoad,
  kBeforeStage,
  kWhileHeld
};
struct ChangedRun
{
  std::string records;
  std::size_t stamp_records = 0;    // the root's records raw by STAMP
  std::size_t changed_records = 0;  // the root's records raw by a hash check's name
  std::size_t section_served = 0;   // the root's records served by a section's runs
  HashRefusals refused{{-1.0, -1.0}, {-1.0, -1.0}};
  HashRefusals sections;         // the section pass's count (every rank)
  std::size_t checked_rows = 0;  // this rank's checked entries of the store read
  double k1_held = 0.0;          // this rank's stage held K1 (1) or not (0)
  std::string k1_check;          // its refusal's check ("": read)
  std::string k1_what;           // its refusal's words
  std::vector<std::string> hash_words;
  std::string stop;
  ServedBuildRecords held;
};
ChangedRun ServeChanged(const fs::path &dir,
                        const std::function<void(const fs::path &)> &change, ChangeAt when)
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto store = dir / "store";
  fs::create_directories(dir);
  fs::copy(StoreDir(), store, fs::copy_options::recursive);
  const auto at = [&](ChangeAt w)
  {
    if (change && w == when)
    {
      change(store);
    }
  };
  at(ChangeAt::kBeforeLoad);
  Seam seam = SeamOf(comm, dir / "world", store);
  at(ChangeAt::kBeforeStage);
  SolvedRun run = RunOf(seam);
  Potentials potentials(*seam.mesh, {0.0});
  const bool root = Mpi::Root(comm);
  const ServingPlan plan = root ? PlanServing(*seam.route) : ServingPlan();
  const std::string k1 = K1Row().name;
  ChangedRun out;
  const auto served = ServeEnergies(
      *seam.mesh, *seam.route, plan, run.options, potentials.pointers,
      std::vector<double>{1.0}, run.settings,
      [&](const WalkedChunk &chunk)
      {
        if (!chunk.last)
        {
          return;
        }
        at(ChangeAt::kWhileHeld);
        out.refused = chunk.rounds ? chunk.rounds->refused_by_hash : out.refused;
        const auto b = chunk.held.builds.find(k1);
        out.k1_held = (b != chunk.held.builds.end()) ? 1.0 : 0.0;
        out.k1_check =
            (out.k1_held > 0.0 && b->second.refusal) ? b->second.refusal->check : "";
        out.k1_what =
            (out.k1_held > 0.0 && b->second.refusal) ? b->second.refusal->what : "";
        for (const PlacementServing &s : chunk.serving)
        {
          const auto &w = s.passed_over;
          if (std::any_of(w.begin(), w.end(), [](const std::string &x)
                          { return x == kHashChecks[0] || x == kHashChecks[1]; }))
          {
            out.hash_words.push_back(std::string(s.by == ServedBy::kRaw ? "raw " : "") +
                                     s.word);
          }
        }
      });
  try
  {
    ReadServedBuildRecords(comm, *seam.route, run.options, served, out.held);
  }
  catch (const std::runtime_error &e)
  {
    out.stop = e.what();
  }
  out.records = root ? RecordBits(served.records) : "";
  out.sections = served.sections_refused_by_hash;
  out.checked_rows = seam.route->checked.size();
  for (const ServedRecord &r : served.records)
  {
    out.stamp_records +=
        (r.record.by == ServedBy::kRaw && r.record.word == "STAMP") ? 1 : 0;
    out.changed_records +=
        (r.record.by == ServedBy::kRaw &&
         (r.record.word == kHashChecks[0] || r.record.word == kHashChecks[1]))
            ? 1
            : 0;
    out.section_served +=
        (r.record.by != ServedBy::kRaw && r.record.by != ServedBy::kStoredModel) ? 1 : 0;
  }
  return out;
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d stage THE ROUNDS WITH A REAL PLACEMENT: K1's and "
                 "W2's eight placements walked in one round, in all eight and in each "
                 "count between that the one-rank schedule can take, at budgets the "
                 "stage's own argument sets; every served record equal to the bit across "
                 "the budgets and to the one-rank serving",
                 "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const int P = Mpi::Size(comm);
  const bool root = Mpi::Root(comm);
  const std::int64_t a = StoredTriangles(kK1), b = StoredTriangles(kW2);
  const std::vector<std::int64_t> w = {a, a, a, a, b, b, b, b};
  // THE BUDGETS: the first that gives each count of rounds the one-rank schedule
  // (ScheduleRounds) takes, over every budget up to the whole work, then the stage's
  // default. Two classes of four equal placements: one rank never takes 5 or 7 rounds.
  std::map<int, std::int64_t> first;
  for (std::int64_t B = 1; B <= 4 * (a + b); B++)
  {
    first.try_emplace(OneRankRounds(w, B), B);
  }
  std::vector<std::int64_t> budgets;
  for (const auto &[R, B] : first)
  {
    budgets.push_back(B);
  }
  budgets.push_back(kServingTriangleBudget);
  CHECK((first.count(1) == 1 && first.count(2) == 1 && first.count(8) == 1));
  CHECK(first.count(7) == 0);
  Seam seam = SeamOf(comm, temp_dir / "world");
  Potentials potentials(*seam.mesh, {0.0});
  std::map<std::int64_t, StageServed> got;
  for (const auto B : budgets)
  {
    got.emplace(B, ServeStage(seam, potentials, B));
  }
  // THE REFERENCE: the stage on one rank (each rank its own serial mesh and route).
  std::string reference = RecordBits(got.at(kServingTriangleBudget).records);
  if (P > 1)
  {
    Seam self = SeamOf(MPI_COMM_SELF, temp_dir / "self");
    Potentials own(*self.mesh, {0.0});
    reference = RecordBits(ServeStage(self, own, kServingTriangleBudget).records);
  }
  for (const auto B : budgets)
  {
    const auto &s = got.at(B);
    std::int64_t walked = s.walked;
    Mpi::GlobalSum(1, &walked, comm);
    Mpi::Print(comm,
               "fix3d stage rounds: {:d} ranks, budget {:d} triangles (K1 {:d}, W2 {:d} a "
               "placement): {:d} rounds walked, {:.0f} told, {:d} placements walked\n",
               P, B, a, b, s.rounds, s.told, walked);
    CAPTURE(P, B, s.rounds);
    CHECK(s.told == static_cast<double>(s.rounds));
    CHECK(walked == 8);
    if (B == kServingTriangleBudget)
    {
      CHECK(s.rounds == 1);
    }
    else if (P == 1)
    {
      CHECK(s.rounds == OneRankRounds(w, B));
    }
    if (B == 1)  // every placement above its node's bound: a round each at any rank count
    {
      CHECK(s.rounds == 8);
    }
    if (root)
    {
      CHECK(RecordBits(s.records) == reference);
      const auto stored =
          std::count_if(s.records.begin(), s.records.end(), [](const ServedRecord &r)
                        { return r.run < 0 && r.record.by == ServedBy::kStoredModel; });
      CHECK(stored == 8);  // the placements made: K1's four and W2's four
    }
  }
}

namespace
{

// THE RUNS IN BITS (ServedRun: its integers and words, every number by its bits).
std::string RunBits(std::span<const ServedRun> runs)
{
  std::ostringstream s;
  const auto bits = [&s](double v) { s << ' ' << std::bit_cast<std::uint64_t>(v); };
  for (const auto &r : runs)
  {
    s << r.run << ' ' << r.owner << ' ' << int(r.by) << " [" << r.build << "] [" << r.word
      << "] " << r.clipped;
    bits(r.clipped_weight), bits(r.raw_length);
    for (const auto &i : r.raw_intervals)
    {
      bits(i[0]), bits(i[1]);
    }
    for (const auto *list : {&r.ends, &r.contact, &r.spread})
    {
      s << " |";
      for (const double v : *list)
      {
        bits(v);
      }
    }
    s << '\n';
  }
  return s.str();
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d stage THE DEALT SECTION RUNS: the ten straight "
                 "runs dealt to the ranks and served at two field parts (the second's "
                 "conductors not equipotential at x > 0); every run and its records equal "
                 "to the bit to the one-rank serving",
                 "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const int P = Mpi::Size(comm);
  Seam seam = SeamOf(comm, temp_dir / "world");
  Potentials potentials(*seam.mesh, {0.0, 0.01});
  const auto s = ServeStage(seam, potentials, kServingTriangleBudget);
  std::vector<long long> dealt(static_cast<std::size_t>(P), 0);
  long long mine = s.dealt;
  MPI_Gather(&mine, 1, MPI_LONG_LONG, dealt.data(), 1, MPI_LONG_LONG, 0, comm);
  std::string reference_runs, reference_records;
  if (P > 1)
  {
    Seam self = SeamOf(MPI_COMM_SELF, temp_dir / "self");
    Potentials own(*self.mesh, {0.0, 0.01});
    const auto one = ServeStage(self, own, kServingTriangleBudget);
    CHECK(one.dealt == 10);
    reference_runs = RunBits(one.runs), reference_records = RecordBits(one.records);
  }
  if (!Mpi::Root(comm))
  {
    return;
  }
  std::string per;
  long long all = 0, holding = 0;
  for (const auto n : dealt)
  {
    per += " " + std::to_string(n), all += n, holding += (n > 0) ? 1 : 0;
  }
  Mpi::Print(comm,
             "fix3d stage dealt runs: {:d} ranks, the section pass's stretches a rank "
             "holds:{} ({:d} ranks hold some)\n",
             P, per, holding);
  // One rank holds the ten runs; over more ranks the stretches the ranks hold sum to more
  // than ten (18, 30 and 44 at 2, 4 and 8 ranks: a stretch on more than one rank) and two
  // ranks or more hold some; the runs' records stay one rank's to the bit (below).
  CHECK((P > 1 || all == 10));
  CHECK((P == 1 || (all >= 10 && holding >= 2)));
  REQUIRE(s.runs.size() == 10);
  std::set<std::int64_t> runs;
  std::map<std::string, int> words;
  for (const auto &r : s.runs)
  {
    runs.insert(r.run);
    CHECK(r.by == ServedBy::kSectionOwner);
    CHECK(r.contact.size() == 2);
  }
  CHECK(runs.size() == 10);
  std::int64_t records = 0;
  for (const auto &r : s.records)
  {
    if (r.run >= 0)
    {
      records++, words[std::to_string(r.record.field.field) + " " + r.record.word]++;
    }
  }
  INFO("run records by part and word " << nlohmann::json(words).dump());
  CHECK(records == 20);  // a run's record at each of the two parts
  // THE BLIND SPOT AT 2 RANKS: a station piece from another rank counted twice leaves every
  // run and record here bit-equal to the one-rank serving at 2 ranks (measured with that
  // fault planted); it is seen at 4 and 8 ranks and
  // by the driver cases at 2. The product gives no reader of a run's station pieces apart.
  if (P > 1)
  {
    CHECK(RunBits(s.runs) == reference_runs);
    CHECK(RecordBits(s.records) == reference_records);
  }
}

namespace
{

// THE RUN'S SERVING AFTER THE SOLVE (ServeSolvedRun) of one field part a tilt
// (IslandPotential), Palace's energies 10 + f and 2 + e (Palace's units), at `placing`
// and, where given, the density `density` (else RunOf's 1).
ServedSolve ServeRun(Seam &seam, const std::vector<double> &tilts,
                     const PlacingSettings &placing = {},
                     const SurfaceDensity &density = {})
{
  SolvedRun run = RunOf(seam);
  run.placing = placing;
  if (density)
  {
    run.density = density;
  }
  Potentials potentials(*seam.mesh, tilts);
  std::vector<SolvedPart> parts;
  for (std::size_t f = 0; f < tilts.size(); f++)
  {
    std::vector<double> raw(run.entries.size());
    for (std::size_t e = 0; e < raw.size(); e++)
    {
      raw[e] = 2.0 + static_cast<double>(e);
    }
    parts.push_back({potentials.pointers[f], 10.0 + static_cast<double>(f), raw});
  }
  return ServeSolvedRun(*seam.mesh, *seam.route, parts, run);
}

// A PART'S PER-PART BLOCK IN WORDS AND BITS (SetPartsWedgesAndContacts' outputs): its
// boundary wedges and its contact check's counts, every number by its bits.
std::string PartBlock(const ServedPartResult &part)
{
  std::ostringstream s;
  const auto bits = [&s](double v) { s << ' ' << std::bit_cast<std::uint64_t>(v); };
  const auto &c = part.contacts;
  s << "wedges " << part.boundary_wedges << " contacts";
  for (const double v :
       {c.sections, c.sections_sliver, c.placements, c.placements_sliver, c.unread_rows,
        c.unread_placements, c.unread_section_runs, c.unread_section_places,
        c.blind_section_groups, c.largest_passing, c.smallest_refused,
        c.spread_largest_passing, c.spread_smallest_refused})
  {
    bits(v);
  }
  for (const double v : c.unread_served_share)
  {
    bits(v);
  }
  return s.str();
}

// The density 1, but 1e-9 over (20, 60) x (12, 50) um: the region of the served corner
// class's placement at the pocket's corner (30, 20) holds almost none of any Type's energy
// there; every other placement's region lies outside it.
double CornerLow(std::int32_t, std::size_t, int, const Point3 &x)
{
  return (x[0] > 20.0 && x[0] < 60.0 && x[1] > 12.0 && x[1] < 50.0) ? 1.0e-9 : 1.0;
}

// CornerLow, and 1e-18 over (20, 60) x (-50, -12) um, the region of the same class's
// placement at the pocket's corner (30, -20): the line leaves out two owners, the second's
// key about 1e-9 of the first's, so that at m = 4 the first is drawn with p = 2 / m of its
// key's share (1/2 to 1e-9; its hash 0.31 of 2^64: SAMPLED) and the second at the floor
// 1 / (4 m) (not placed unless its hash is below 1/16 of 2^64).
double CornersLow(std::int32_t e, std::size_t f, int be, const Point3 &x)
{
  const bool low = x[0] > 20.0 && x[0] < 60.0 && x[1] > -50.0 && x[1] < -12.0;
  return low ? 1.0e-18 : CornerLow(e, f, be, x);
}

}  // namespace

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage THE KEY'S PASS BY ENERGY: with the product's "
    "constants every owner of this device is kept (fewer 3D owners than the "
    "count) and the serving is All's to the bit; with constants under which "
    "the line acts and a density under which the pocket's corner at (30, 20) "
    "holds almost none of its Types' energy, that placement is not placed "
    "(raw, counted, its estimate printed) and K1's and W2's other seven "
    "records are All's to the bit; with the pocket's corner at (30, -20) lower "
    "still, that corner is not placed and the first is sampled: the estimate is "
    "formed and equals its hand sum with its sign",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  Seam seam = SeamOf(comm, temp_dir / "world");
  std::size_t calls = 0, low_calls = 0;  // the density as the stage reads it
  const SurfaceDensity low = [&](std::int32_t e, std::size_t f, int be, const Point3 &x)
  {
    const double d = CornerLow(e, f, be, x);
    calls++, low_calls += (d < 1.0) ? 1 : 0;
    return d;
  };
  const auto all = ServeRun(seam, {0.0}, PlacingSettings{}, low);
  PlacingSettings product;  // the run's rule with the product's constants
  product.mode = StoredModelPlacing::kByEnergy;
  const auto kept = ServeRun(seam, {0.0}, product, low);
  PlacingSettings acting = product;      // the line acts at any count (1); the one owner
  acting.constants = {1.0e-4, 1024, 1};  // it leaves out is sampled with p = 1 / 1024
  const auto acted = ServeRun(seam, {0.0}, acting, low);
  PlacingSettings sampling = product;   // two owners left out, drawn with p 1/2 and 1/16
  sampling.constants = {1.0e-4, 4, 1};  // (CornersLow)
  const auto two_low = ServeRun(seam, {0.0}, sampling, CornersLow);
  Mpi::Print(comm,
             "fix3d stage key's pass: the density read {:d} times, {:d} of them low\n",
             calls, low_calls);
  if (!Mpi::Root(comm))
  {
    return;
  }
  REQUIRE(kept.parts.size() == 1);
  REQUIRE(acted.parts.size() == 1);
  CHECK(!kept.parts[0].placing.acted);  // every owner kept: the rule's count not reached
  CHECK(RecordBits(kept.records) == RecordBits(all.records));
  const auto &placing = acted.parts[0].placing;
  const std::string line = PlacingEstimateLine(placing, 0, acted.parts[0].totals.corrected);
  Mpi::Print(comm,
             "fix3d stage key's pass: {:d} 3D owners, {:d} kept, {:d} sampled, {:d} not "
             "placed; the estimate: {}\n",
             placing.owners, placing.kept, placing.sampled, placing.not_placed, line);
  CHECK(placing.acted);
  CHECK(placing.not_placed == 1);
  CHECK(placing.sampled == 0);
  CHECK(!line.empty());
  REQUIRE(acted.records.size() == all.records.size());
  int same = 0, not_placed = 0;
  std::size_t corner = all.records.size();  // the record of the corner at (30, 20)
  for (std::size_t k = 0; k < all.records.size(); k++)
  {
    const auto &A = all.records[k], &B = acted.records[k];
    if (A.run >= 0 || A.record.by != ServedBy::kStoredModel)
    {
      continue;  // K1's and W2's placements alone
    }
    const std::span<const ServedRecord> one(&A, 1), two(&B, 1);
    if (RecordBits(one) == RecordBits(two))
    {
      same++;
    }
    else
    {
      not_placed++, corner = k;
      CHECK(B.record.by == ServedBy::kRaw);
      CHECK(B.record.word == kNotPlacedWord);
      CHECK(B.record.served == std::array<double, kServedTypes>{});  // raw: none served,
      CHECK(B.record.thin == A.record.thin);  // its region's thin energy kept
    }
  }
  CHECK(same == 7);
  CHECK(not_placed == 1);
  const auto &by_word = acted.parts[0].totals.raw_by_word;
  CHECK(by_word.count(kNotPlacedWord) == 1);  // counted in the coverage line
  CHECK(all.parts[0].totals.raw_by_word.count(kNotPlacedWord) == 0);
  // ONE SAMPLED OWNER: the corner at (30, 20) drawn with p = 1/2, placed as All's; the
  // estimate of a Type it holds is (1 - p) / p (served - thin) of its record
  // (EstimateNotPlaced; RecordGainsOf), here its gain itself, and s its gain times sqrt 2;
  // 0 at a Type it does not hold.
  REQUIRE(corner < all.records.size());
  REQUIRE(two_low.parts.size() == 1);
  REQUIRE(two_low.records.size() == all.records.size());
  const auto &drawn = two_low.parts[0].placing;
  CHECK(drawn.acted);
  CHECK(drawn.sampled == 1);
  CHECK(drawn.not_placed == 1);
  const ServedRecord &S = two_low.records[corner];
  CHECK(RecordBits(std::span<const ServedRecord>(&S, 1)) ==
        RecordBits(std::span<const ServedRecord>(&all.records[corner], 1)));
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    const double gain = S.holds[T] ? S.record.served[T] - S.record.thin[T] : 0.0;
    const PlacingEstimate &x = drawn.type[T];
    Mpi::Print(comm,
               "fix3d stage key's pass, one owner sampled: Type {:d}: D {:+.6e} s {:.6e}, "
               "the hand sum {:+.6e}\n",
               T, x.D, x.s, gain);
    CHECK(x.D == Catch::Approx(gain).epsilon(1.0e-6));
    CHECK((x.D > 0.0) == (gain > 0.0));
    CHECK(x.s == Catch::Approx(std::sqrt(2.0) * std::abs(gain)).epsilon(1.0e-6));
  }
  CHECK(std::any_of(drawn.type.begin(), drawn.type.end(),
                    [](const PlacingEstimate &x) { return x.D != 0.0; }));
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d stage THE ELECTROSTATIC PER-PART BLOCK: two field "
                 "parts (the island's potential; the same with the conductors at x > 0 not "
                 "equipotential) give distinct contact counts and records, and each part's "
                 "block equals a serving of that part alone; a part's block holds no other "
                 "part's placements' margin",
                 "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  Seam seam = SeamOf(comm, temp_dir / "world");
  const auto two = ServeRun(seam, {0.0, 0.01});
  const auto first = ServeRun(seam, {0.0});
  const auto second = ServeRun(seam, {0.01});
  // The placements' own counts have no reader apart (the part's block pools them with the
  // section runs', whose margin is the larger here): with a tilt 1e-9 at the first part its
  // placements' passing spread (about 1e-10) is above every margin of the untilted second
  // part (round-off), so another part's placements' margin read into it is seen.
  const auto faint = ServeRun(seam, {1.0e-9, 0.0});
  if (!Mpi::Root(comm))
  {
    return;
  }
  REQUIRE(two.parts.size() == 2);
  for (std::size_t f = 0; f < 2; f++)
  {
    const auto &c = two.parts[f].contacts;
    Mpi::Print(comm,
               "fix3d stage part {:d}: {:d} boundary wedges; contacts refused: {:.0f} of "
               "the placements, {:.0f} of the section runs; largest passing {:.3e} V, "
               "smallest refused {:.3e} V\n",
               f, two.parts[f].boundary_wedges, c.placements, c.sections, c.largest_passing,
               c.smallest_refused);
  }
  CHECK(PartBlock(two.parts[0]) == PartBlock(first.parts[0]));
  CHECK(PartBlock(two.parts[1]) == PartBlock(second.parts[0]));
  CHECK(PartBlock(two.parts[0]) != PartBlock(two.parts[1]));
  REQUIRE(faint.parts.size() == 2);
  Mpi::Print(comm,
             "fix3d stage faint tilt: the largest passing spread {:.3e} (tilted part), "
             "{:.3e} (the other), {:.3e} (that part alone)\n",
             faint.parts[0].contacts.spread_largest_passing,
             faint.parts[1].contacts.spread_largest_passing,
             first.parts[0].contacts.spread_largest_passing);
  CHECK(faint.parts[0].contacts.spread_largest_passing <= kRoundOffBar);
  CHECK(faint.parts[0].contacts.spread_largest_passing >
        1.0e3 * first.parts[0].contacts.spread_largest_passing);
  CHECK(PartBlock(faint.parts[1]) == PartBlock(first.parts[0]));
  // No departure refused at either part: every wall of K1 and W2 and every section run's
  // wall meets each conductor in one piece (the departure is a piece's mean against its
  // conductor's pooled mean); the groups' spread refuses the tilted part's walls.
  for (std::size_t f = 0; f < 2; f++)
  {
    CHECK(two.parts[f].contacts.placements == 0.0);
    CHECK(two.parts[f].contacts.sections == 0.0);
  }
  CHECK(std::isnan(two.parts[0].contacts.spread_smallest_refused));
  CHECK(two.parts[1].contacts.spread_smallest_refused > kRoundOffBar);
  std::map<int, std::map<std::string, int>> words;  // the records by part and word
  std::map<int, int> conductor_placements;          // the placements' CONDUCTORS by part
  for (const auto &r : two.records)
  {
    words[r.record.field.field][r.record.word]++;
    conductor_placements[r.record.field.field] +=
        (r.run < 0 && r.record.word == "CONDUCTORS") ? 1 : 0;
  }
  Mpi::Print(comm, "fix3d stage records by part and word: {}\n",
             nlohmann::json(words).dump());
  CHECK(words[0].count("CONDUCTORS") == 0);
  CHECK(words[1]["CONDUCTORS"] == 8);
  CHECK(conductor_placements[1] == 4);  // of the eight: four placements, four section runs
  CHECK(words[0] != words[1]);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage THE NOT-BUILT WINDOW: W1's model "
    "stored NOT-BUILT is read, its two owners raw by NOT-BUILT (no station run "
    "of their own), counted in the plan and in the coverage line; never a stop",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  Seam seam = SeamOf(comm, temp_dir / "world");
  ServedSolve served;
  REQUIRE_NOTHROW(served = ServeRun(seam, {0.0}));
  if (!Mpi::Root(comm))
  {
    return;
  }
  CHECK(served.plan.raw_owners.at("NOT-BUILT")[0] == 2);
  // A raw 3D owner holds no record: its region's thin energy stays in the raw total and is
  // counted under its word. The 3D owners' records are K1's and W2's eight placements
  // alone.
  std::map<std::string, int> owners;  // the 3D owners' records by their by and word
  for (const auto &r : served.records)
  {
    if (r.run < 0)
    {
      owners[std::to_string(int(r.record.by)) + " " + r.record.word]++;
    }
  }
  Mpi::Print(comm, "fix3d stage the 3D owners' records by (by, word): {}\n",
             nlohmann::json(owners).dump());
  CHECK(owners == std::map<std::string, int>{{"0 ", 8}});
  const auto &by_word = served.parts[0].totals.raw_by_word;
  REQUIRE(by_word.count("NOT-BUILT") == 1);
  REQUIRE(by_word.count("NO-MODEL") == 1);
  Mpi::Print(
      comm,
      "fix3d stage raw by word: NOT-BUILT SA {:.6e}, MS {:.6e}, MA {:.6e}; NO-MODEL SA "
      "{:.6e} (Palace's units)\n",
      by_word.at("NOT-BUILT")[0], by_word.at("NOT-BUILT")[1], by_word.at("NOT-BUILT")[2],
      by_word.at("NO-MODEL")[0]);
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    CHECK(by_word.at("NOT-BUILT")[T] > 0.0);
  }
}

namespace
{

// The served builds' records held on the root in bits (per build: its MA record's numbers
// by their binary64 bits, or none; its stored list, key and build).
std::string HeldBits(const ServedBuildRecords &held)
{
  std::string bits;
  for (const auto &[name, m] : held.ma)
  {
    bits += name + (m ? fmt::format(" {:016x} {:016x} {:016x}",
                                    std::bit_cast<std::uint64_t>(m->b_conv),
                                    std::bit_cast<std::uint64_t>(m->r),
                                    std::bit_cast<std::uint64_t>(m->r_bar))
                      : std::string(" none"));
    const auto e = held.entry.find(name);
    bits += (e != held.entry.end())
                ? " " + e->second.list + " " + e->second.key + " " + e->second.build + "\n"
                : " no entry\n";
  }
  return bits;
}

// THE REFUSAL TOLD ALIKE ON EVERY RANK: K1 held on at least one rank, the count of the
// check `k` (kHashChecks) the ranks' holds of K1 and the other check's 0, the same on every
// rank; K1 refused by that check wherever held; K1's four placements, and only they, raw by
// that check's own name (the tables' word of a library changed under the run), the root's
// records so four (one field part), none by STAMP; no stop.
void CheckRefusedBy(const ChangedRun &c, std::size_t k, bool unreadable = false)
{
  MPI_Comm comm = MPI_COMM_WORLD;
  double held = c.k1_held, words = static_cast<double>(c.hash_words.size());
  Mpi::GlobalSum(1, &held, comm);
  Mpi::GlobalSum(1, &words, comm);
  std::array<double, 2> lo = c.refused.holds, hi = c.refused.holds;
  Mpi::GlobalMin(2, lo.data(), comm);
  Mpi::GlobalMax(2, hi.data(), comm);
  CHECK(c.stop.empty());
  CHECK(held >= 1.0);
  CHECK(c.refused.holds[k] == held);
  CHECK(c.refused.holds[1 - k] == 0.0);
  CHECK((lo == c.refused.holds && hi == c.refused.holds));
  CHECK(c.refused.unreadable[k] == (unreadable ? held : 0.0));
  CHECK(c.refused.unreadable[1 - k] == 0.0);
  CHECK(c.k1_check == ((c.k1_held > 0.0) ? std::string(kHashChecks[k]) : std::string()));
  CHECK(words == 4.0);
  for (const auto &w : c.hash_words)
  {
    CHECK(w == "raw " + std::string(kHashChecks[k]));
  }
  CHECK(c.changed_records == (Mpi::Root(comm) ? 4u : 0u));
  CHECK(c.stamp_records == 0u);
  const std::string said = LibraryChangedWords(c.refused);
  const std::set<std::string> k1 = {K1Row().name};
  CHECK(c.refused.builds[k] == k1);  // one build, named alike on every rank
  CHECK(c.refused.builds[1 - k].empty());
  CHECK_THAT(said,
             Catch::Matchers::ContainsSubstring("; THE LIBRARY CHANGED: builds refused") &&
                 Catch::Matchers::ContainsSubstring(
                     fmt::format("{} {:.0f} holds of 1 build", kHashChecks[k], held)) &&
                 Catch::Matchers::ContainsSubstring(", the first " + K1Row().name + " (") &&
                 Catch::Matchers::ContainsSubstring(
                     fmt::format("{} 0 holds of 0 builds (", kHashChecks[1 - k])));
  CHECK((said.find(kUnreadableWord) != std::string::npos) == unreadable);
}

}  // namespace

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage A BUILD WHOSE ENTRY CHANGES UNDER THE RUN: "
    "K1's entry.json re-made (one digit, its index pin with it) while the "
    "stored models' stage holds the build: no stop after the solve, the served "
    "records and the served builds' records the unchanged run's (served from the "
    "bytes the store read checked, described from them)",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto pristine = ServeChanged(temp_dir / "pristine", {}, ChangeAt::kWhileHeld);
  REQUIRE(pristine.stop.empty());
  CHECK((pristine.refused.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK((pristine.stamp_records == 0 && pristine.changed_records == 0));
  const auto held = ServeChanged(temp_dir / "held", RemakeEntry, ChangeAt::kWhileHeld);
  Mpi::Print(comm, "fix3d stage the build re-made while held: {}\n",
             held.stop.empty() ? std::string("no stop") : held.stop);
  CHECK(held.stop.empty());
  CHECK((held.refused.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK(held.k1_check.empty());
  CHECK(held.hash_words.empty());
  CHECK(held.records == pristine.records);
  CHECK(HeldBits(held.held) == HeldBits(pristine.held));
  const StoreIndexRow k1 = K1Row();  // K1 answered on the root, its list and key of record
  const auto e = held.held.entry.find(k1.name);
  CHECK((Mpi::Root(comm) ? (e != held.held.entry.end() && e->second.list == "Entries3D" &&
                            e->second.key == k1.key && e->second.build == k1.name)
                         : held.held.entry.empty()));
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage A BUILD WHOSE ENTRY CHANGES BEFORE THE STAGE: "
    "K1's entry.json re-made (its index pin with it) after the store read and "
    "before the stored models' stage: the build refused at the serving by "
    "JSON-SHA wherever held, counted by that name alike on every rank, its four "
    "placements raw by the tables' word, no stop",
    "[identificationv2][Serial][Parallel]")
{
  const auto before =
      ServeChanged(temp_dir / "before", RemakeEntry, ChangeAt::kBeforeStage);
  CheckRefusedBy(before, 0);
  const auto pristine = ServeChanged(temp_dir / "pristine", {}, ChangeAt::kBeforeStage);
  CHECK((pristine.stamp_records == 0 && pristine.changed_records == 0));
  CHECK((Mpi::Root(MPI_COMM_WORLD) ? before.records != pristine.records : true));
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage ONE BYTE OF A STORED ARCHIVE THAT KEEPS ITS "
    "STRUCTURE: the lowest byte of one basis value of K1's V, the archive packed "
    "again: every structural check reads it (pinned as the build of record, K1 "
    "is served); changed under the run, the build is refused at the serving's "
    "full read by NPZ-SHA wherever held, counted by that name alike on every "
    "rank, its four placements raw by the tables' word, no stop",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto kept = ServeChanged(
      temp_dir / "kept", [](const fs::path &s) { ChangeBasisByte(s, true); },
      ChangeAt::kBeforeLoad);
  double held = kept.k1_held;
  Mpi::GlobalSum(1, &held, comm);
  CHECK(kept.stop.empty());
  CHECK(held >= 1.0);
  CHECK((kept.refused.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK(kept.k1_check.empty());  // read whole: every structural check passes the byte
  CHECK(kept.hash_words.empty());
  CHECK((kept.stamp_records == 0 && kept.changed_records == 0));
  const auto changed = ServeChanged(
      temp_dir / "changed", [](const fs::path &s) { ChangeBasisByte(s, false); },
      ChangeAt::kBeforeStage);
  CheckRefusedBy(changed, 1);
  const auto caught =
      ServeChanged(temp_dir / "caught", ChangeArchiveByte, ChangeAt::kBeforeStage);
  CheckRefusedBy(caught, 1);  // the hash before the CRC that would also refuse it
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage AN ARCHIVE OF RECORD REMOVED UNDER THE RUN: K1's "
    "entry.npz removed after the store read and before the stored models' stage: "
    "refused at the serving by NPZ-SHA wherever held, counted by that name as "
    "UNREADABLE alike on every rank, its four placements raw by the tables' word; the "
    "section's entry.npz removed before the section pass: the pass counts it by NPZ-SHA "
    "as UNREADABLE alike on every rank, no piece served by it; no stop",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto removed =
      ServeChanged(temp_dir / "k1", RemoveK1Archive, ChangeAt::kBeforeStage);
  CheckRefusedBy(removed, 1, true);
  const auto pristine = ServeChanged(temp_dir / "pristine", {}, ChangeAt::kBeforeStage);
  REQUIRE(pristine.stop.empty());
  CHECK((pristine.sections.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK((Mpi::Root(comm) ? pristine.section_served > 0 : pristine.section_served == 0));
  const auto section =
      ServeChanged(temp_dir / "section", RemoveSectionArchive, ChangeAt::kBeforeStage);
  std::array<double, 2> lo = section.sections.holds, hi = section.sections.holds;
  Mpi::GlobalMin(2, lo.data(), comm);
  Mpi::GlobalMax(2, hi.data(), comm);
  CHECK(section.stop.empty());
  CHECK(section.sections.holds[0] == 0.0);
  CHECK(section.sections.holds[1] >= 1.0);
  CHECK(section.sections.unreadable[1] == section.sections.holds[1]);
  CHECK(section.sections.builds[1] == std::set<std::string>{SectionRow().name});
  CHECK((lo == section.sections.holds && hi == section.sections.holds));
  CHECK((section.refused.holds == std::array<double, 2>{0.0, 0.0}));  // the 3D builds
  CHECK(section.section_served == 0);
  CHECK((Mpi::Root(comm) ? section.changed_records > 0 : section.changed_records == 0));
  CHECK(section.stamp_records == 0);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage AN ENTRY.JSON HALF WRITTEN, AND THE INDEX GONE, UNDER "
    "THE "
    "RUN: K1's entry.json cut to its first half after the store read and before the stage "
    "(the index as it was): refused by JSON-SHA right after the serving's read, before any "
    "parse, counted alike on every rank, its four placements raw by the tables' word; the "
    "index removed before the stage: every build the serving holds refused by JSON-SHA as "
    "UNREADABLE (3D and section), counted alike on every rank; no stop",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto half =
      ServeChanged(temp_dir / "half", TruncateK1Entry, ChangeAt::kBeforeStage);
  CheckRefusedBy(half, 0);
  const auto gone = ServeChanged(
      temp_dir / "gone", [](const fs::path &s)
      { REQUIRE(fs::remove(s / "process-library.json")); }, ChangeAt::kBeforeStage);
  CHECK(gone.stop.empty());
  for (const HashRefusals *r : {&gone.refused, &gone.sections})
  {
    std::array<double, 2> lo = r->holds, hi = r->holds;
    Mpi::GlobalMin(2, lo.data(), comm);
    Mpi::GlobalMax(2, hi.data(), comm);
    CHECK((lo == r->holds && hi == r->holds));
    CHECK(r->holds[0] >= 1.0);
    CHECK(r->unreadable[0] == r->holds[0]);
    CHECK(r->holds[1] == 0.0);
  }
  CHECK(gone.refused.builds[0].contains(K1Row().name));
  CHECK(gone.sections.builds[0] == std::set<std::string>{SectionRow().name});
  CHECK(gone.section_served == 0);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage THE INDEX REMOVED UNDER THE RUN after the serving's "
    "read (while the stored models' stage holds its builds): no stop after the solve, the "
    "served records and the served builds' records (3D and section) the unchanged run's, "
    "no index read for them",
    "[identificationv2][Serial][Parallel]")
{
  const auto pristine = ServeChanged(temp_dir / "pristine", {}, ChangeAt::kWhileHeld);
  REQUIRE(pristine.stop.empty());
  const auto gone = ServeChanged(
      temp_dir / "gone", [](const fs::path &s)
      { REQUIRE(fs::remove(s / "process-library.json")); }, ChangeAt::kWhileHeld);
  CHECK(gone.stop.empty());
  CHECK((gone.refused.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK((gone.sections.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK(gone.records == pristine.records);
  CHECK(HeldBits(gone.held) == HeldBits(pristine.held));
  // The rows they are answered from live on the root alone.
  CHECK((Mpi::Root(MPI_COMM_WORLD) ? gone.checked_rows > 0 : gone.checked_rows == 0));
  const StoreIndexRow section = SectionRow();  // its list and key of record
  const auto e = gone.held.entry.find(section.name);
  CHECK((Mpi::Root(MPI_COMM_WORLD)
             ? (e != gone.held.entry.end() && e->second.list == "Sections" &&
                e->second.key == section.key && e->second.build == section.name)
             : gone.held.entry.empty()));
}

TEST_CASE("IdentificationV2 fix3d stage THE TWO STAGE LINES BY KNOWN ANSWER: the stored "
          "models' and the section pass's words from their counts, as before where no "
          "build is refused by a hash check, with the hash refusals' sentence where one is",
          "[identificationv2][Serial]")
{
  ChunkRounds rounds;
  rounds.rounds = 4.0, rounds.load = {10.0, 20.0}, rounds.above = 1.0;
  const std::string stored =
      "the stored models (each placement by its candidates' builds, over the ranks; builds "
      "held 3 summed over the ranks, 2 distinct; index rows held 5 summed over the ranks, "
      "of "
      "7 on the root; 1.500 GB given back after them, summed over the ranks; W; 4 rounds "
      "of "
      "the walk (by where the placements' cells are: the rounds' most triangles a rank's "
      "cells receive, summed, 10, the most in all 20), 1 placements above a chunk, each a "
      "round of its own)";
  CHECK(StoredModelsStageLine(3.0, 2, 5.0, 7, 1.5e9, "W", rounds) == stored);
  const std::string section = "the section pass (the runs over the ranks; sections held 2 "
                              "summed over the ranks, 1 distinct; index rows held 2 summed "
                              "over the ranks; 0.250 GB given back after them, summed over "
                              "the ranks)";
  CHECK(SectionPassStageLine(2.0, 1, 2.0, 0.25e9, HashRefusals{}) == section);
  const std::string head = "; THE LIBRARY CHANGED: builds refused at the "
                           "serving by the store's hash checks, summed over the ranks, ";
  const std::string tail = ": nothing of them served, their pieces served by the next "
                           "candidate or raw";
  rounds.refused_by_hash.holds = {0.0, 3.0}, rounds.refused_by_hash.unreadable = {0.0, 3.0};
  rounds.refused_by_hash.builds[1] = {"3d/x"};
  CHECK(StoredModelsStageLine(3.0, 2, 5.0, 7, 1.5e9, "W", rounds) ==
        stored + head +
            "JSON-SHA 0 holds of 0 builds (an entry.json other than the one the store read "
            "checked before the solve), NPZ-SHA 3 holds of 1 build, 3 of the holds "
            "UNREADABLE (the file not on disk or not readable), the first 3d/x (an archive "
            "other than the one its entry.json pins: changed since it was written)" +
            tail);
  HashRefusals refused;
  refused.holds = {4.0, 0.0}, refused.builds[0] = {"sections/b", "sections/a"};
  CHECK(SectionPassStageLine(2.0, 1, 2.0, 0.25e9, refused) ==
        section + head +
            "JSON-SHA 4 holds of 2 builds, the first sections/a (an entry.json other than "
            "the one the store read checked before the solve), NPZ-SHA 0 holds of 0 builds "
            "(an archive other than the one its entry.json pins: changed since it was "
            "written)" +
            tail);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage A SECTION'S ARCHIVE CHANGED BEFORE THE "
    "SECTION PASS: one byte of it, refused at the pass's full read by NPZ-SHA, "
    "counted by that name alike on every rank, no piece served by it, the 3D "
    "builds' counts 0, no stop",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto c =
      ServeChanged(temp_dir / "byte", ChangeSectionArchiveByte, ChangeAt::kBeforeStage);
  std::array<double, 2> lo = c.sections.holds, hi = c.sections.holds;
  Mpi::GlobalMin(2, lo.data(), comm);
  Mpi::GlobalMax(2, hi.data(), comm);
  CHECK(c.stop.empty());
  CHECK(c.sections.holds[0] == 0.0);
  CHECK(c.sections.holds[1] >= 1.0);
  CHECK(c.sections.unreadable[1] == 0.0);
  CHECK(c.sections.builds[1] == std::set<std::string>{SectionRow().name});
  CHECK((lo == c.sections.holds && hi == c.sections.holds));
  CHECK((c.refused.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK(c.section_served == 0);
  CHECK((Mpi::Root(comm) ? c.changed_records > 0 : c.changed_records == 0));
  CHECK(c.stamp_records == 0);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage A STRUCTURAL REFUSAL AT THE SERVING IS NO HASH "
    "REFUSAL: K1's archive damaged and pinned as of record, held by the "
    "serving's hold, refused by its CRC and counted 0 under both hash checks; "
    "W2's archive changed (unpinned) beside it: NPZ-SHA 1, W2 named",
    "[identificationv2][Serial][Parallel]")
{
  const auto store = temp_dir / "store";
  fs::copy(StoreDir(), store, fs::copy_options::recursive);
  StoreReadOptions options;
  options.developer = true;
  const auto rows = ReadStoreIndex(StoreDir(), options).rows;
  const auto w2 = std::find_if(
      rows.begin(), rows.end(), [](const StoreIndexRow &r)
      { return r.family == "3D" && r.state == "BUILT" && r.name != K1Row().name; });
  REQUIRE(w2 != rows.end());
  HeldEntries alone, both;
  DamageArchivePinned(store);
  const StoreIndex index = ReadStoreIndex(store, options);
  REQUIRE(!index.refusal);
  HoldEntries(alone, store, index, {K1Row().name}, options);
  const auto &k1 = alone.builds.at(K1Row().name);
  REQUIRE(k1.refusal);
  CHECK(k1.refusal->check == "CRC");
  const HashRefusals none = HashRefusedBuilds(alone);
  CHECK((none.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK((none.builds[0].empty() && none.builds[1].empty()));
  CHECK(LibraryChangedWords(none).empty());
  const fs::path npz = store / w2->name / "entry.npz";
  std::string bytes = BytesIn(npz);
  bytes[bytes.size() / 2] ^= 1;
  std::ofstream(npz, std::ios::binary | std::ios::trunc) << bytes;
  HoldEntries(both, store, index, {K1Row().name, w2->name}, options);
  const HashRefusals one = HashRefusedBuilds(both);
  CHECK((one.holds == std::array<double, 2>{0.0, 1.0}));
  CHECK(one.builds[1] == std::set<std::string>{w2->name});
  CHECK(both.builds.at(K1Row().name).refusal->check == "CRC");
}

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d stage AN ARCHIVE CHANGED BEFORE THE LOOKUP: one "
                 "byte of K1's archive that keeps its structure, before the load: the "
                 "lookup's contacts read refuses it by NPZ-SHA (its line's words by known "
                 "answer), K1 is no candidate: held nowhere at the serving, nothing of it "
                 "served, no stop",
                 "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto c = ServeChanged(
      temp_dir / "lookup", [](const fs::path &s) { ChangeBasisByte(s, false); },
      ChangeAt::kBeforeLoad);
  const auto pristine = ServeChanged(temp_dir / "pristine", {}, ChangeAt::kBeforeLoad);
  double held = c.k1_held;
  Mpi::GlobalSum(1, &held, comm);
  CHECK(c.stop.empty());
  CHECK(held == 0.0);
  CHECK((c.refused.holds == std::array<double, 2>{0.0, 0.0}));
  CHECK((Mpi::Root(comm) ? c.records != pristine.records : true));
  // The lookup's count by its function (WireLookup's contacts function calls it): K1's
  // contacts read from the changed store are refused by NPZ-SHA and counted with its name;
  // unrefused contacts count nothing.
  StoreReadOptions options;
  options.developer = true;
  const fs::path store = temp_dir / "lookup" / "store";
  const Library library = ReadLibrary(store, options);
  const auto k1 =
      std::find_if(library.entries.begin(), library.entries.end(),
                   [](const LibraryEntry &e) { return e.build.row.name == K1Row().name; });
  REQUIRE(k1 != library.entries.end());
  HashRefusals counted;
  CountContactsRefusal(counted, ReadSheetContacts(store, k1->build), k1->build.row.name);
  CountContactsRefusal(counted, SheetContacts{}, "3d/unrefused");
  CHECK(ContactsChangedWords(counted) ==
        "; THE LIBRARY CHANGED: the contacts' read refused 1 3D entry by NPZ-SHA (an "
        "archive other than the one its entry.json pins: changed since it was written), "
        "the first " +
            K1Row().name + ": their owners passed on to the next candidate in rank");
  HashRefusals refused;
  CHECK(ContactsChangedWords(refused).empty());
  refused.holds[1] = 2.0, refused.unreadable[1] = 1.0, refused.builds[1] = {"3d/b", "3d/a"};
  CHECK(ContactsChangedWords(refused) ==
        "; THE LIBRARY CHANGED: the contacts' read refused 2 3D entries by NPZ-SHA (an "
        "archive other than the one its entry.json pins: changed since it was written), 1 "
        "of them UNREADABLE (the file not on disk or not readable), the first 3d/a: their "
        "owners passed on to the next candidate in rank");
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage THE PASS RADIUS AFTER THE SOLVE FROM THE ROUTE'S "
    "PROCESS: the index removed after the load, R and R_um (hence t) formed from "
    "the process the route keeps equal the load's by their bits; the index read "
    "again would give the radius of no library",
    "[identificationv2][Serial][Parallel]")
{
  const auto store = temp_dir / "store";
  fs::create_directories(temp_dir);
  fs::copy(StoreDir(), store, fs::copy_options::recursive);
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(store, options);
  REQUIRE(!index.refusal);
  const LibraryProcess load =
      ProcessOfStoreIndex(index.fields, 1.0);  // SeamOf's, the load's
  Seam seam = SeamOf(MPI_COMM_WORLD, temp_dir / "world", store);
  REQUIRE(fs::remove(store / "process-library.json"));  // between the load and the serving
  const PassRadius kept = PassRadiusOf(seam.iodata, RouteProcess(*seam.route));
  const PassRadius at_load = PassRadiusOf(seam.iodata, load);
  Mpi::Print(MPI_COMM_WORLD,
             "fix3d stage the run's radius after the solve: R {:.17g}, {:.17g} um\n",
             kept.R, kept.R_um);
  CHECK(std::bit_cast<std::uint64_t>(kept.R) == std::bit_cast<std::uint64_t>(at_load.R));
  CHECK(std::bit_cast<std::uint64_t>(kept.R_um) ==
        std::bit_cast<std::uint64_t>(at_load.R_um));
  CHECK(at_load.R_um > 0.0);
  const LibraryProcess &process = RouteProcess(*seam.route);
  REQUIRE((process.profile && load.profile));
  CHECK(
      std::bit_cast<std::uint64_t>((*process.profile)[0]) ==
      std::bit_cast<std::uint64_t>((*load.profile)[0]));  // the metal thickness (the feet)
  // The fault the kept process removes: the index read again is refused, its process empty
  // (no profile: a Maxwell run's stop; the radius of no library, which on this fixture is
  // the library's own 1.9 um).
  REQUIRE(ReadStoreIndex(store, options).refusal);
  CHECK(!LibraryProcess{}.profile);
  ServingRoute none;
  CHECK_THROWS_AS(RouteProcess(none), std::logic_error);
}

namespace
{

// A process by its bits: R, R_um, the unit, then each stated number with its presence.
std::string ProcessBits(const LibraryProcess &p)
{
  const auto bits = [](double v)
  { return fmt::format(" {:x}", std::bit_cast<std::uint64_t>(v)); };
  std::string s = bits(p.R) + bits(p.R_um) + " " + p.length_unit;
  s += p.profile ? " profile" : " no-profile";
  for (const double v : p.profile.value_or(std::array<double, 5>{}))
  {
    s += bits(v);
  }
  s += p.layers ? " layers" : " no-layers";
  for (const auto &layer : p.layers.value_or(std::array<std::array<double, 2>, 3>{}))
  {
    s += bits(layer[0]) + bits(layer[1]);
  }
  return s + (p.substrate_permittivity ? bits(*p.substrate_permittivity) : " no-substrate");
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d stage THE LOAD'S PROCESS READ ONCE ON THE ROOT: "
                 "the other processes open no index (theirs removed), the process the "
                 "root's read broadcasts equals the index's by its bits on every process; "
                 "the root's index half-written or removed: every process stops by name "
                 "before the solve, with the index's path",
                 "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const bool root = Mpi::Root(comm);
  const auto store = temp_dir / "store";
  fs::create_directories(temp_dir);
  fs::copy(StoreDir(), store, fs::copy_options::recursive);
  const auto path = store / "process-library.json";
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  REQUIRE(!index.refusal);
  const LibraryProcess of_index = ProcessOfStoreIndex(index.fields, 1.0);
  const nlohmann::json sent = {{"MatchingRadius", index.fields["MatchingRadius"]},
                               {"Fabrication", index.fields["Fabrication"]}};
  Mpi::Print(comm, "fix3d stage the load's process: {:d} bytes of text broadcast\n",
             sent.dump().size());
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = path.string();
  request.developer = true;
  if (!root)
  {
    REQUIRE(fs::remove(path));  // read by the root alone
  }
  const LibraryProcess read = Version4Process(request, 1.0, comm);
  CHECK(ProcessBits(read) == ProcessBits(of_index));
  CHECK((read.R_um > 0.0 && read.profile && read.layers && read.substrate_permittivity));
  const auto stops = [&]()
  {
    CHECK_THROWS_WITH(
        Version4Process(request, 1.0, comm),
        Catch::Matchers::ContainsSubstring("IDENTIFICATION v2 STOP at the load: the "
                                           "Version-4 index " +
                                           path.string()) &&
            Catch::Matchers::ContainsSubstring("could not be read or parsed for the "
                                               "library's process (") &&
            Catch::Matchers::ContainsSubstring("ends the run before the solve"));
  };
  const std::string bytes = BytesIn(StoreDir() / "process-library.json");
  if (root)
  {
    std::ofstream(path, std::ios::binary | std::ios::trunc)
        << bytes.substr(0, bytes.size() / 2);
  }
  stops();  // half-written on the root
  if (root)
  {
    REQUIRE(fs::remove(path));
  }
  stops();  // removed on the root
}

// THE ELECTROSTATIC RUN'S PROCESS AFTER THE SOLVE IS THE LOAD'S (no index read for it):
// the fixture's seam on a copy of its store, the copy's index removed after the load, the
// run served through ServeElectrostaticRun (Palace's Laplace and surface operators on the
// device, the island's potential for its one source): no stop; the run's R_um, t and the
// walk's tau (ElectrostaticSolvedRun on the route's process) the load's by their bits. A
// serving that read the index again would stop by name (the index cannot be read).
TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d stage THE ELECTROSTATIC RUN'S PROCESS AFTER THE "
                 "SOLVE IS THE LOAD'S: the index removed after the load, the serving stops "
                 "nothing; R_um, t and tau the load's by their bits",
                 "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const auto store = temp_dir / "store";
  fs::create_directories(temp_dir);
  fs::copy(StoreDir(), store, fs::copy_options::recursive);
  StoreReadOptions options;
  options.developer = true;
  const LibraryProcess load =
      ProcessOfStoreIndex(ReadStoreIndex(store, options).fields, 1.0);
  Seam seam = SeamOf(comm, temp_dir / "world", store);  // the load, with that process
  REQUIRE(fs::remove(store / "process-library.json"));  // between the load and the serving
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(std::make_unique<mfem::ParMesh>(*seam.mesh)));
  fem::DefaultIntegrationOrder::p_trial = seam.iodata.solver.order;  // the driver's set-up
  LaplaceOperator laplace(seam.iodata, meshes);
  std::map<int, std::string> types;  // the entries' Types, as the driver's table names them
  for (const auto &[index, d] : seam.iodata.boundaries.postpro.dielectric)
  {
    types[index] = (d.type == InterfaceDielectric::SA)   ? "SA"
                   : (d.type == InterfaceDielectric::MS) ? "MS"
                                                         : "MA";
  }
  SurfacePostOperator surf(seam.iodata, laplace.GetMaterialOp(), laplace.GetH1Space().Get(),
                           laplace.GetNDSpace().Get());
  mfem::ParGridFunction phi(&laplace.GetH1Space().Get());
  mfem::FunctionCoefficient island([](const mfem::Vector &x)
                                   { return IslandPotential(x); });
  phi.ProjectCoefficient(island);
  std::vector<Vector> V(1);
  V[0].SetSize(laplace.GetH1Space().Get().GetTrueVSize());
  phi.GetTrueDofs(V[0]);
  std::vector<SourceRawEnergies> raw(1);
  raw[0].source = 1, raw[0].domain = 1.0;
  for (const auto &[index, type] : types)
  {
    raw[0].interfaces[index] = {1.0e-3, 0.0};
  }
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  request.developer = true;
  request.target_interfaces = {1, 2, 3};
  request.library = (store / "process-library.json").string();
  std::string stop;
  try
  {
    ServeElectrostaticRun(seam.iodata, request, laplace, surf, *seam.route, V, raw, types,
                          {});
  }
  catch (const std::exception &e)
  {
    stop = e.what();
  }
  CHECK(stop == std::string());  // its words, if any
  const auto run_of = [&](const LibraryProcess &process)
  {
    return ElectrostaticSolvedRun(seam.iodata, request, laplace, laplace.GetMaterialOp(),
                                  surf, V, process);
  };
  const SolvedRun kept = run_of(RouteProcess(*seam.route)), at_load = run_of(load);
  const auto bits = [](double v) { return std::bit_cast<std::uint64_t>(v); };
  CHECK(bits(kept.settings.R_um) == bits(at_load.settings.R_um));
  CHECK(bits(kept.settings.models.t_um) == bits(at_load.settings.models.t_um));
  CHECK(bits(kept.settings.models.walk.tau) == bits(at_load.settings.models.walk.tau));
  CHECK(at_load.settings.R_um == 1.9);
  // The block names no "StoredModelPlacing": the run places by energy (the default).
  CHECK(kept.placing.mode == StoredModelPlacing::kByEnergy);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 fix3d stage THE INDEX RE-WRITTEN WITHOUT A SERVED BUILD'S "
    "ROW: K1, which the store read checked and the serving's index no longer "
    "lists, is held refused by JSON-SHA with its words, counted and said; its "
    "owners raw by JSON-SHA; no stop",
    "[identificationv2][Serial][Parallel]")
{
  const auto c = ServeChanged(temp_dir / "unlisted", DropK1Row, ChangeAt::kBeforeStage);
  CheckRefusedBy(c, 0);
  CHECK(c.k1_what == ((c.k1_held > 0.0)
                          ? K1Row().name + ": not listed in the index at the serving's read"
                          : std::string()));
}
