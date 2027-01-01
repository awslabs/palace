// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the 3D owners' reading pairs decided over the ranks of the root's
// spread (identificationv2handover.hpp: SpreadDecisions3D, LookupRun with a spread): a 3D
// problem packed and read back to the bit, every decision Decide3D's at every block and
// call size, and the hand-over the same bytes as without the spread; the owners' finders
// read over the ranks a batch at a time (ReadFinders3D), each FinderNumbers3D's to the bit,
// and a chip's count of owners in batches under the law in bytes ([Long]). Hand-made
// problems only. Run at 1, 2 and 8 ranks: every rank opens the spread; the root alone
// calls.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2handover.hpp"
#include "models/identificationv2split.hpp"
#include "models/identificationv2spread.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;
using json = nlohmann::json;

namespace
{

constexpr double kInf = std::numeric_limits<double>::infinity();

// A straight own edge along y = shift (R), `readings` readings (the second with its frame
// turned), as the lookup's own cases make them.
Problem3D Edge(double shift, int readings = 1)
{
  Problem3D p;
  p.profile = {0.2, 0.1, 90.0, 0.0, 0.0};
  p.cut_R = 4.0;
  p.lab = {0}, p.cond = {0}, p.maxdepth = {4.0}, p.own = {0};
  for (int j = 0; j < readings; j++)
  {
    Reading3D r;
    r.M = (j == 0) ? std::array<double, 4>{1.0, 0.0, 0.0, 1.0}
                   : std::array<double, 4>{-1.0, 0.0, 0.0, -1.0};
    r.a = {-6.0, shift}, r.b = {6.0, shift};
    r.s_off = {0, 2}, r.s = {-6.0, shift, 6.0, shift};
    for (int k = 0; k < kProbeCount; k++)
    {
      const auto x = ProbePoint(k);
      r.occ[2 * k] = (x[1] > shift) ? kKindOwn : kOccupancySubstrate;
      r.dn[2 * k] = std::abs(x[1] - shift), r.oc[2 * k] = (x[1] > shift) ? 0 : -1;
      r.occ[2 * k + 1] = kOccupancyUnread, r.dn[2 * k + 1] = kInf, r.oc[2 * k + 1] = -1;
    }
    p.readings.push_back(r);
  }
  return p;
}

LibraryEntry Entry(const std::string &name, const Problem3D &problem)
{
  LibraryEntry e;
  e.build.row = {"3D", "key-" + name, "", name, "", "BUILT", true, 1};
  e.build.entry = json::object(
      {{"problem",
        json::object({{"frames", json::array({json::object(
                                     {{"O", json::array({0.0, 0.0})},
                                      {"M", json::array({json::array({1.0, 0.0}),
                                                         json::array({0.0, 1.0})})}})})}})},
       {"smp", json::object()},
       {"frame", json::object({{"z0", 0.0}})},
       {"substrate_side", 1},
       {"groups", json::array({json::object()})},
       {"flags", json::array()},
       {"box_of", nullptr},
       {"not_built", nullptr}});
  e.record.K = static_cast<std::uint8_t>(kModeCount);
  e.problem = problem;
  return e;
}

// Twelve 3D entries: edges at 0.01 j R (one or two readings), one of another profile, one
// whose problem fails its checks (its pairs refused as input).
Library Planted()
{
  Library library;
  library.index.matching_radius = 10.0;
  for (int j = 0; j < 10; j++)
  {
    library.entries.push_back(Entry("e" + std::to_string(j), Edge(0.01 * j, 1 + j % 2)));
  }
  Problem3D other = Edge(0.0), failing = Edge(0.0);
  other.profile[0] = 0.3;
  failing.own.clear();
  library.entries.push_back(Entry("other", other));
  library.entries.push_back(Entry("failing", failing));
  return library;
}

// Owners at shifts about the entries (within t of some, beyond all, a turned second
// reading), with a TRUNC-COND, an OWN-COUNT and an undecided-side owner, and one whose
// problem fails its checks: Find3D's every way.
std::vector<LookupOwner3D> Owners(std::size_t n)
{
  std::vector<LookupOwner3D> owners;
  for (std::size_t o = 0; o < n; o++)
  {
    LookupOwner3D owner;
    owner.owner = static_cast<std::int64_t>(o);
    owner.tier = (o % 11 == 4) ? split::kTierRawTruncCond : split::kTierCornerMember;
    owner.own_count = (o % 13 == 6);
    owner.problem =
        Edge(0.004 * static_cast<double>(o % 29), 1 + static_cast<int>(o % 3 == 1));
    owner.substrate_side = (o % 17 == 9) ? 0 : 1;
    owner.length_pm = 1000 * static_cast<std::int64_t>(o + 1);
    owner.record = json::object({{"owner", o}});
    owners.push_back(owner);
  }
  if (n > 7)
  {
    owners[7].problem.own.clear();
  }
  return owners;
}

// The bytes of every member of a problem, in its order, by memcpy (NaN payloads kept).
template <class T>
void Bits(std::string &out, const T &v)
{
  out.append(reinterpret_cast<const char *>(&v), sizeof(T));
}
template <class T>
void Bits(std::string &out, const std::vector<T> &v)
{
  Bits(out, v.size());
  out.append(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
}
std::string Bits(const Problem3D &p)
{
  std::string out;
  Bits(out, p.kind), Bits(out, p.profile), Bits(out, p.dz), Bits(out, p.cut_R);
  Bits(out, p.lab), Bits(out, p.cond), Bits(out, p.maxdepth), Bits(out, p.own);
  Bits(out, p.ground), Bits(out, p.readings.size());
  for (const auto &r : p.readings)
  {
    Bits(out, r.O), Bits(out, r.M), Bits(out, r.a), Bits(out, r.b), Bits(out, r.s_off);
    Bits(out, r.s), Bits(out, r.occ), Bits(out, r.dn), Bits(out, r.oc);
  }
  Bits(out, p.k.K), Bits(out, p.k.cause), Bits(out, p.k.frame_M), Bits(out, p.k.frame_O);
  Bits(out, p.k.box), Bits(out, p.k.corners), Bits(out, p.k.w_um);
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 find3d spread: a 3D problem packed and read back is the same "
          "problem to the bit",
          "[identificationv2][Serial]")
{
  // Every member set apart from its neighbours of the same type (a swap would show), dz a
  // NaN with a payload, then a finite dz.
  Problem3D p = Edge(0.25, 2);
  p.kind = 5, p.profile = {0.1, 0.2, 0.3, 0.4, 0.5}, p.cut_R = 4.5;
  std::uint64_t payload = 0x7ff8000000001234ULL;
  std::memcpy(&p.dz, &payload, sizeof(double));
  p.lab = {1, 2}, p.cond = {3, 4}, p.maxdepth = {0.6, 0.7}, p.own = {5}, p.ground = {6, 7};
  p.readings[1].O = {8.0, 9.0}, p.readings[1].a.push_back(10.0);
  p.readings[1].s_off = {0, 1, 2}, p.readings[1].oc[3] = 11, p.readings[1].occ[2] = 12;
  p.k.K = 13, p.k.cause = KCause::kUndecided, p.k.frame_M = {14, 15, 16, 17};
  p.k.frame_O = {18, 19}, p.k.box = {20, 21, 22, 23}, p.k.w_um = 24.0;
  p.k.corners = {25, 26, 27, 28, 29, 30, 31, 32};
  for (const double dz : {p.dz, -0.125})
  {
    p.dz = dz;
    SpreadWriter w;
    PackProblem3D(w, p);
    SpreadReader in{w.out};
    const Problem3D back = UnpackProblem3D(in);
    CHECK(in.at == w.out.size());
    CHECK(Bits(back) == Bits(p));
    // Every shorter form is refused (a truncated block), never read as a problem.
    for (std::size_t n = 0; n < w.out.size(); n++)
    {
      SpreadReader cut{std::string_view(w.out).substr(0, n)};
      CHECK_THROWS_AS(UnpackProblem3D(cut), std::runtime_error);
    }
  }
}

TEST_CASE("IdentificationV2 find3d spread: every pair's decision is Decide3D's, at every "
          "block and call size",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const Library library = Planted();
    LibraryLookup lookup(library, {}, [](const LibraryEntry &) { return SheetContacts{}; });
    const std::vector<LookupOwner3D> owners = Owners(40);
    // Pairs by hand: owners without pairs first, inside and last; an entry met by many
    // owners and twice by one; readings out of range (refused as input).
    std::mt19937_64 rng(11);
    std::vector<std::vector<LibraryLookup::Pair3D>> pairs(owners.size());
    for (std::size_t o = 1; o + 1 < owners.size(); o++)
    {
      const std::size_t n = (o % 5 == 0) ? 0 : 1 + rng() % 9;
      for (std::size_t k = 0; k < n; k++)
      {
        const std::size_t e = rng() % library.entries.size();
        pairs[o].push_back({e, static_cast<std::int32_t>(rng() % 3),
                            static_cast<std::int32_t>(rng() % 3)});
      }
    }
    pairs[3].push_back(pairs[3].front());
    const std::size_t calls[] = {1, 200, 3000, 40000, kSpreadCallBytes};
    for (const std::size_t call_bytes : calls)
    {
      INFO("call bytes " << call_bytes);
      const auto got = SpreadDecisions3D(lookup, owners, pairs, spread, call_bytes);
      REQUIRE(got.size() == owners.size());
      std::size_t within = 0, refused = 0;
      for (std::size_t o = 0; o < owners.size(); o++)
      {
        REQUIRE(got[o].size() == pairs[o].size());
        for (std::size_t k = 0; k < pairs[o].size(); k++)
        {
          const auto &q = pairs[o][k];
          const Decision d = LibraryLookup::Decide3D(
              owners[o].problem, *library.entries[q.entry].problem, q.reading, q.i_m);
          CHECK(got[o][k].within == d.within);
          CHECK(got[o][k].cause == d.cause);
          within += d.within,
              refused += (d.cause == static_cast<std::uint8_t>(Cause3D::kInput));
        }
      }
      CHECK(within > 0);   // the scene holds pairs within t
      CHECK(refused > 0);  // and pairs refused as input
    }
    // No owner, and owners without a pair: no call, every list empty.
    CHECK(SpreadDecisions3D(lookup, {}, {}, spread).empty());
    const auto none =
        SpreadDecisions3D(lookup, owners, decltype(pairs)(owners.size()), spread);
    REQUIRE(none.size() == owners.size());
    for (const auto &d : none)
    {
      CHECK(d.empty());
    }
    CHECK_THROWS_AS(SpreadDecisions3D(lookup, owners, {}, spread), std::logic_error);
    // A block of pairs cut short, or with bytes past its owners, fails as a kernel fails.
    SpreadWriter w;
    w.Put<std::uint64_t>(1);
    PackProblem3D(w, Edge(0.0));
    w.Put<std::uint64_t>(1);
    PackProblem3D(w, Edge(0.0));
    w.Put<std::uint64_t>(1), w.Put<std::uint32_t>(0), w.Put<std::int32_t>(0);
    w.Put<std::int32_t>(0);
    CHECK(Within3DPairsKernel(w.out) == std::string("\x01\x00", 2));
    CHECK_THROWS_AS(
        Within3DPairsKernel(std::string_view(w.out).substr(0, w.out.size() - 1)),
        std::runtime_error);
    CHECK_THROWS_AS(Within3DPairsKernel(w.out + "x"), std::runtime_error);
    CHECK_THROWS_AS(spread.Run(SpreadKind::kWithin3DPairs, {w.out + "x"}), SpreadFailure);
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 find3d spread: the hand-over with the spread is the hand-over "
          "without it, by the bytes",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const Library library = Planted();
    const auto contacts = [](const LibraryEntry &)
    { return SheetContacts{std::nullopt, {{0, {0.0, 1.0, 0.0}, 0}}}; };
    const auto metal = [](std::int64_t, int, const std::array<double, 2> &)
    { return PlaneMetal{2, 5.0}; };
    for (const std::size_t n : {0, 1, 8, 40})
    {
      INFO("owners " << n);
      const std::vector<LookupOwner3D> owners = Owners(n);
      OwnerSpans spans;  // no chain spans: no WEDGE node
      spans.span_off.assign(n + 1, 0), spans.stretch_off.assign(n + 1, 0);
      const LookupStations stations;
      const std::vector<owners::KeptChain> chains;
      LibraryLookup alone(library, {}, contacts), spread_out(library, {}, contacts);
      const HandOver a = LookupRun(alone, StoreRunKind::kElectrostatic, owners, spans,
                                   metal, stations, chains);
      FindersRead3D read;
      const HandOver b = LookupRun(
          spread_out, StoreRunKind::kElectrostatic, owners, spans, metal, stations, chains,
          AnswerStations(spread_out, stations.problems), nullptr, &spread, &read);
      CHECK(PackHandOver(b) == PackHandOver(a));
      // Every searched owner's finders read on other ranks where there are any, none at
      // one.
      std::size_t searched = 0, readings = 0;
      for (const auto &owner : owners)
      {
        if (!owner.problem.own.empty() && alone.Searches3D(owner))
        {
          searched++, readings += owner.problem.readings.size();
        }
      }
      CHECK(read.owners == (spread.Size() > 1 ? searched : 0));
      CHECK(read.readings == (spread.Size() > 1 ? readings : 0));
      CHECK((n < 8 || searched > 0));
      std::set<std::string_view> reasons;
      for (const auto &answer : b.owners)
      {
        reasons.insert(LookupReasonCode(answer.reason));
      }
      if (n == 40)  // Find3D's every way, the owner refused by its own checks among them
      {
        for (const std::string_view code : {"SERVED", "NO-MODEL", "STAMP", "TRUNC-COND",
                                            "OWN-COUNT", "SHEET-SIDE", "INPUT-REFUSED"})
        {
          CHECK(reasons.count(code) == 1);
        }
      }
    }
  }
  spread.Finish();
}

namespace
{

std::string Bits(const Finder3D &f)
{
  std::string out;
  Bits(out, f.V), Bits(out, f.Psi), Bits(out, f.Oc);
  return out;
}

bool SamePairs(const std::vector<LibraryLookup::Pair3D> &a,
               const std::vector<LibraryLookup::Pair3D> &b)
{
  return std::equal(
      a.begin(), a.end(), b.begin(), b.end(), [](const auto &x, const auto &y)
      { return x.entry == y.entry && x.reading == y.reading && x.i_m == y.i_m; });
}

// A batch of the owners' finders as the root's own calls count it.
struct Batch
{
  std::size_t lo = 0, hi = 0, owners = 0, readings = 0, item_bytes = 0, reply_bytes = 0;
  std::size_t built = 0;    // the owners the fixture makes searched (Built)
  std::size_t later = 0;    // the pairs of an owner's reading other than its first
  std::size_t unequal = 0;  // the finders, pair lists and pair sets not the root's own
};

// The owners with a second reading of their own: its edge 0.002 R off the first's, its
// frame turned, so that each reading has its own finder; every third owner faces a sheet (a
// finite dz, a finder's number of its own).
std::vector<LookupOwner3D> Distinct(std::vector<LookupOwner3D> owners)
{
  for (auto &owner : owners)
  {
    auto &readings = owner.problem.readings;
    if (readings.size() == 2)
    {
      readings[1] = Edge(readings[0].a[1] + 0.002).readings[0];
      readings[1].M = {-1.0, 0.0, 0.0, -1.0};
    }
    if (owner.owner % 3 == 0)
    {
      owner.problem.dz = 0.5 + 0.004 * static_cast<double>(owner.owner % 5);
    }
  }
  return owners;
}

// Planted's entries and five that face a sheet at 0.5 R (edges at 0.01 j R, one or two
// readings): the facing owners' bucket.
Library Facing()
{
  Library library = Planted();
  for (int j = 0; j < 5; j++)
  {
    Problem3D p = Edge(0.01 * j, 1 + j % 2);
    p.dz = 0.5;
    library.entries.push_back(Entry("f" + std::to_string(j), p));
  }
  return library;
}

// The owners the fixture makes searched: not decided before any search, their problem
// whole, and a bucket (a facing owner's only in Facing).
bool Built(const LookupOwner3D &owner, bool facing)
{
  return owner.tier != split::kTierRawTruncCond && !owner.own_count &&
         std::abs(owner.substrate_side) == 1 && !owner.problem.own.empty() &&
         (facing || std::isnan(owner.problem.dz));
}

// The pairs Pairs3D must give a searched owner, as a set, from their definition: every
// reading of every 3D entry of the owner's bucket that the finder admits against every
// reading of the owner (the window only adds candidates), by FinderNumbers3D on both sides.
std::set<std::array<std::size_t, 3>> ExpectedPairs(const LibraryLookup &lookup,
                                                   const LookupOwner3D &owner)
{
  std::set<std::array<std::size_t, 3>> out;
  const auto &p = owner.problem;
  const std::string key = BucketKey3D(p, kMatchingToleranceR);
  std::vector<Finder3D> own;
  for (std::size_t im = 0; im < p.readings.size(); im++)
  {
    own.push_back(FinderNumbers3D(p, static_cast<int>(im)));
  }
  for (const std::size_t e : lookup.Entries3D())
  {
    const Problem3D &q = *lookup.library().entries[e].problem;
    for (std::size_t j = 0;
         BucketKey3D(q, kMatchingToleranceR) == key && j < q.readings.size(); j++)
    {
      const Finder3D entry = FinderNumbers3D(q, static_cast<int>(j));
      for (std::size_t im = 0; im < p.readings.size(); im++)
      {
        if (FinderAdmits3D(entry, own[im], kMatchingToleranceR))
        {
          out.insert({e, j, im});
        }
      }
    }
  }
  return out;
}

// Every batch of ReadFinders3D from the first owner to the last, each against the root's
// own calls: a searched owner's finders FinderNumbers3D's by the bits (a finder's 26, 1,271
// and 50 numbers: kFinderReplyBytes in a reply with their three counts) and its pairs
// Pairs3D's; Searches3D's exception kept for its owner; the batch's counts and bytes; its
// searched owners the ones the fixture builds (Built).
std::vector<Batch> CheckBatches(const LibraryLookup &lookup,
                                const std::vector<LookupOwner3D> &owners,
                                const RootSpread &spread, bool facing)
{
  std::vector<Batch> batches;
  for (std::size_t lo = 0; lo < owners.size();)
  {
    const Finders3D f = ReadFinders3D(lookup, owners, lo, spread);
    REQUIRE(f.read);
    REQUIRE((f.lo == lo && f.hi > lo && f.hi <= owners.size()));
    REQUIRE((f.of.size() == f.hi - lo && f.stop.size() == f.hi - lo));
    Batch b{lo, f.hi};
    for (std::size_t o = lo; o < f.hi; o++)
    {
      const std::size_t k = o - lo;
      b.built += Built(owners[o], facing);
      bool searched = false;
      try
      {
        searched = lookup.Searches3D(owners[o]);
      }
      catch (const LookupInputError &)
      {
        CHECK((f.stop[k] && f.of[k].empty()));
        continue;
      }
      CHECK(!f.stop[k]);
      const auto &p = owners[o].problem;
      REQUIRE(f.of[k].size() == (searched ? p.readings.size() : 0));
      for (std::size_t im = 0; im < f.of[k].size(); im++)
      {
        const Finder3D own = FinderNumbers3D(p, static_cast<int>(im));
        b.unequal += (Bits(f.of[k][im]) != Bits(own));
        CHECK((own.V.size() == 26 && own.Psi.size() == 1271 && own.Oc.size() == 50));
        b.reply_bytes += kFinderReplyBytes;
      }
      if (searched)
      {
        const auto pairs = lookup.Pairs3D(owners[o], f.of[k]);
        b.unequal += !SamePairs(pairs, lookup.Pairs3D(owners[o]));
        std::set<std::array<std::size_t, 3>> got;
        for (const auto &q : pairs)
        {
          got.insert({q.entry, static_cast<std::size_t>(q.reading),
                      static_cast<std::size_t>(q.i_m)});
          b.later += (q.i_m > 0);
        }
        b.unequal +=
            (got.size() != pairs.size() || got != ExpectedPairs(lookup, owners[o]));
        b.owners++, b.readings += p.readings.size(), b.reply_bytes += sizeof(std::uint64_t);
        SpreadWriter w;
        PackProblem3D(w, p);
        b.item_bytes += w.out.size();
      }
    }
    CHECK(b.unequal == 0);
    CHECK((f.owners == b.owners && f.readings == b.readings));
    CHECK(f.owners == b.built);
    CHECK((f.item_bytes == b.item_bytes && f.reply_bytes == b.reply_bytes));
    batches.push_back(b);
    lo = f.hi;
  }
  return batches;
}

}  // namespace

TEST_CASE("IdentificationV2 find3d spread: the owners' finders read over the ranks are "
          "FinderNumbers3D's to the bit, a batch at a time",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const Library library = Planted();
    LibraryLookup lookup(library, {}, [](const LibraryEntry &) { return SheetContacts{}; });
    // 40 owners without Facing's entries: the facing owners have no bucket, none is sent.
    CHECK(CheckBatches(lookup, Distinct(Owners(40)), spread, false).size() == 1);
    // With them: 40 owners: one batch holding every way of Searches3D; 10,000 owners:
    // batches cut where their finders' bytes reach kSpreadCallBytes (6,422 readings), each
    // from the last one's end. An owner's two readings have their own finders (Distinct).
    CHECK(kSpreadCallBytes / kFinderReplyBytes + 1 == 6422);
    const Library facing = Facing();
    LibraryLookup facing_lookup(facing, {},
                                [](const LibraryEntry &) { return SheetContacts{}; });
    for (const std::size_t n : {40, 10000})
    {
      INFO("owners " << n);
      const auto batches = CheckBatches(facing_lookup, Distinct(Owners(n)), spread, true);
      CHECK(batches.size() >= (n == 40 ? 1 : 2));
      std::size_t later = 0;
      for (const Batch &b : batches)
      {
        later += b.later;
      }
      CHECK(later > 0);  // the scene's pairs hold an owner's second reading
      CHECK((n > 40 || batches.size() == 1));
      for (const Batch &b : batches)
      {
        // an owner holds at most 2 readings
        CHECK(b.readings * kFinderReplyBytes < kSpreadCallBytes + 2 * kFinderReplyBytes);
        CHECK((b.hi == n || b.readings * kFinderReplyBytes >= kSpreadCallBytes));
      }
    }
    // The kernel: one owner's problem to its finders; a problem cut short, with bytes past
    // its members or failing its check is refused, and a call holding it fails.
    const Problem3D p = Edge(0.004, 2);
    SpreadWriter w;
    PackProblem3D(w, p);
    const std::string reply = Finders3DKernel(w.out);
    SpreadReader in{reply};
    REQUIRE(in.Get<std::uint64_t>() == 2);
    for (int im = 0; im < 2; im++)
    {
      Finder3D f;
      f.V = in.Vector<double>(), f.Psi = in.Vector<double>();
      f.Oc = in.Vector<std::int8_t>();
      CHECK((Bits(f) == Bits(FinderNumbers3D(p, im))));
    }
    CHECK(in.at == in.in.size());
    CHECK(reply.size() == sizeof(std::uint64_t) + 2 * kFinderReplyBytes);
    Problem3D failing = p;
    failing.own.clear();
    SpreadWriter bad;
    PackProblem3D(bad, failing);
    CHECK_THROWS_AS(Finders3DKernel(std::string_view(w.out).substr(0, w.out.size() - 1)),
                    std::runtime_error);
    CHECK_THROWS_AS(Finders3DKernel(w.out + "x"), std::runtime_error);
    CHECK_THROWS_AS(Finders3DKernel(bad.out), std::runtime_error);
    CHECK_THROWS_AS(spread.Run(SpreadKind::kFinders3D, {w.out, bad.out}), SpreadFailure);
    // A batch whose call cannot be made (another call's replies owed): not read, its extent
    // kept, so that its owners are searched on the root once each: Pairs3D's pairs and
    // stops (PairsOf), for every owner of its extent.
    const std::vector<std::string> other = {w.out};
    SpreadCall open(spread, SpreadKind::kFinders3D, other);
    const std::vector<LookupOwner3D> owners = Owners(40);
    Finders3D f = ReadFinders3D(lookup, owners, 0, spread);
    CHECK((!f.read && f.hi == 40 && f.of.empty() && f.stop.empty()));
    CHECK(open.Results() == std::vector<std::string>{reply});
    std::size_t paired = 0;
    for (std::size_t o = f.lo; o < f.hi; o++)
    {
      INFO("owner " << o);
      std::vector<LibraryLookup::Pair3D> pairs;
      try
      {
        pairs = lookup.Pairs3D(owners[o]);
      }
      catch (const LookupInputError &)
      {
        CHECK_THROWS_AS(PairsOf(lookup, owners[o], o, f), LookupInputError);
        continue;
      }
      CHECK(SamePairs(PairsOf(lookup, owners[o], o, f), pairs));
      paired += !pairs.empty();
    }
    CHECK(paired > 0);  // owners with pairs among them
  }
  spread.Finish();
}

TEST_CASE(
    "IdentificationV2 find3d spread: a chip's 41,052 owners' finders in batches under "
    "the law in bytes",
    "[identificationv2][Serial][Parallel][Long]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    const Library library = Facing();
    LibraryLookup lookup(library, {}, [](const LibraryEntry &) { return SheetContacts{}; });
    std::vector<LookupOwner3D> owners = Distinct(Owners(41052));
    // A run of owners whose stretch holds 50,000 nodes (0.8 MB a reading): a batch cut by
    // its problems' bytes (kSpreadCallBytes) before its finders'.
    std::size_t largest = 0;
    for (std::size_t o = 20000; o < 20096; o++)
    {
      for (Reading3D &r : owners[o].problem.readings)
      {
        const double y = r.s[1];
        r.s.clear(), r.s_off = {0, 50000};
        for (int i = 0; i < 50000; i++)
        {
          r.s.push_back(-6.0 + 12.0 * i / 49999.0), r.s.push_back(y);
        }
      }
      SpreadWriter w;
      PackProblem3D(w, owners[o].problem);
      largest = std::max(largest, w.out.size());
    }
    const auto batches = CheckBatches(lookup, owners, spread, true);
    std::size_t read = 0, by_bytes = 0, held = 0;
    for (const Batch &b : batches)
    {
      read += b.owners;
      CHECK(b.readings * kFinderReplyBytes < kSpreadCallBytes + 2 * kFinderReplyBytes);
      CHECK(b.item_bytes < kSpreadCallBytes + largest);
      CHECK(b.reply_bytes <=
            b.owners * sizeof(std::uint64_t) + b.readings * kFinderReplyBytes);
      by_bytes +=
          (b.hi < owners.size() && b.readings * kFinderReplyBytes < kSpreadCallBytes);
      held = std::max(held, b.item_bytes + 2 * b.reply_bytes);
    }
    INFO("batches " << batches.size() << ", owners read " << read << ", held " << held);
    CHECK(by_bytes >= 1);
    CHECK(read > 30000);
    // The root at once: a batch's problems, its replies and its finders.
    CHECK(held < kSpreadCallBytes + largest +
                     2 * (kSpreadCallBytes / kFinderReplyBytes + 2) *
                         (kFinderReplyBytes + sizeof(std::uint64_t)));
  }
  spread.Finish();
}
