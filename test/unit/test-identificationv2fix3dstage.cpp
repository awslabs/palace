// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE STORED MODELS' STAGE ON THE FIXTURE FIX3D-A: the device's route against the fixture's
// store (K1's four placements and W2's four served by stored models, W1's two raw
// NOT-BUILT, K2's four raw NO-MODEL, ten straight section runs) and its serving under
// potentials constant on each conductor. The cases: the rounds with a real placement at
// triangle budgets the stage's own argument sets; the key's pass by energy; the dealt
// section runs; the per-part block on parts of distinct contact readings and records; the
// NOT-BUILT window read raw and counted; a build whose entry changes under the run (main's
// stop after the solve pinned, its cure owed).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fixtures.hpp"
#include "identificationv2fix3dtesting.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "models/identificationv2servingplacingpass.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"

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

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 fix3d stage A BUILD WHOSE ENTRY CHANGES UNDER THE RUN: "
                 "K1's entry.json re-made (one digit, its index pin with it) while the "
                 "stored models' stage holds the build; the served builds' records' second "
                 "read after the solve stops the run by the build's name",
                 "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  StoreReadOptions options;
  options.developer = true;
  const auto index = ReadStoreIndex(StoreDir(), options);
  const auto k1 = std::find_if(index.rows.begin(), index.rows.end(),
                               [](const StoreIndexRow &r) { return r.key == kK1; });
  REQUIRE(k1 != index.rows.end());
  // THE RE-MAKE: one digit of the entry for another (it still reads), its pin in the index.
  const auto remake = [&k1](const fs::path &store)
  {
    const auto path = store / k1->name / "entry.json";
    std::string bytes = BytesIn(path);
    const std::string old_sha = Sha256Hex(bytes);
    const auto at = bytes.find_first_of("123456789", bytes.size() / 2);
    bytes[at] = (bytes[at] == '1') ? '2' : '1';
    std::ofstream(path, std::ios::binary) << bytes;
    std::string rows = BytesIn(store / "process-library.json");
    rows.replace(rows.find(old_sha), old_sha.size(), Sha256Hex(bytes));
    std::ofstream(store / "process-library.json", std::ios::binary) << rows;
  };
  const auto store = temp_dir / "store";
  fs::copy(StoreDir(), store, fs::copy_options::recursive);
  Seam seam = SeamOf(comm, temp_dir / "world", store);
  SolvedRun run = RunOf(seam);
  Potentials potentials(*seam.mesh, {0.0});
  const bool root = Mpi::Root(comm);
  const ServingPlan plan = root ? PlanServing(*seam.route) : ServingPlan();
  int planted = 0;  // the re-make made at the stage's last call: its builds held
  const auto served =
      ServeEnergies(*seam.mesh, *seam.route, plan, run.options, potentials.pointers,
                    std::vector<double>{1.0}, run.settings,
                    [&](const WalkedChunk &chunk)
                    {
                      if (chunk.last)
                      {
                        remake(store), planted++;
                      }
                    });
  CHECK(planted == 1);
  std::string stop;
  try
  {
    ServedBuildRecords held;
    ReadServedBuildRecords(comm, *seam.route, run.options, served, held);
  }
  catch (const std::runtime_error &e)
  {
    stop = e.what();
  }
  Mpi::Print(comm, "fix3d stage the build re-made under the run: {}\n",
             stop.empty() ? std::string("no stop") : stop);
  // THE ONE EXPECTATION THE CURE OF THIS STOP CHANGES (owed to the serving's records read):
  // today the run stops here, after the solve, by the build's name; cured, no stop: the
  // build refused at that read, its MA reading absent, the count on the stage line.
  CHECK_THAT(stop,
             Catch::Matchers::ContainsSubstring("the consistent total and MA's numbers") &&
                 Catch::Matchers::ContainsSubstring(k1->name));
}
