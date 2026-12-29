// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2handover.hpp"
#include "models/identificationv2maxwelltotals.hpp"
#include "models/identificationv2placespieces.hpp"
#include "models/identificationv2resolution.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"

namespace palace
{

using namespace identv2;

namespace
{

// The section pass's inputs by hand: per run its stretch (owner = the run's index, xi in um
// over [0, 100]), its stations and its application at two parts.
struct PassKit
{
  std::vector<SectionStretch> stretches;
  std::vector<StretchStations> stations;
  std::vector<StretchApplication> applications;
  HeldEntries held;
  SectionPass Pass() { return {stretches, stations, held, applications}; }
};

// Run `run` with pieces of places from `places` and one set-0 station of weight w at each
// xi of `xi` (energy e_j by Type SA, MS, MA = (1, 2, 3) e_j (f + 1) at part f < `parts`,
// e_j = `e` or j + 1 where `e` is 0), each with a set-1 station beside it that no piece sum
// may read.
void AddRun(PassKit &kit, std::int64_t run, std::vector<double> places,
            const std::vector<double> &xi, double w, double e = 0.0, std::size_t parts = 2)
{
  SectionStretch &s = kit.stretches.emplace_back();
  s.owner = run, s.xi1 = 100.0, s.places_xi = std::move(places);
  s.unread_places.assign(s.places_xi.size(), 0);
  StretchStations &at = kit.stations.emplace_back();
  StretchApplication &app = kit.applications.emplace_back();
  app.stretch = kit.stretches.size() - 1;
  // Station j alone in sub-interval j: from 0, between neighbours' midpoints, to 100 um.
  at.breakpoints = {0.0};
  for (std::size_t j = 0; j + 1 < xi.size(); j++)
  {
    at.breakpoints.push_back(0.5 * (xi[j] + xi[j + 1]));
  }
  at.breakpoints.push_back(100.0);
  for (std::size_t j = 0; j < xi.size(); j++)
  {
    for (const int set : {0, 1})
    {
      Station &st = at.stations.emplace_back();
      st.set = set, st.interval = j, st.xi = xi[j], st.weight = w;
      StationRecord &r = app.stations.emplace_back();
      const double ej = (set == 1) ? 1e6 : (e > 0.0) ? e : double(j + 1);
      for (std::size_t p = 1; p <= parts; p++)
      {
        const double f = static_cast<double>(p);
        r.fields.emplace_back().energies = {
            {"SA", ej * f}, {"MS", 2.0 * ej * f}, {"MA", 3.0 * ej * f}};
      }
    }
  }
  app.sums.resize(parts);
  for (auto &part : app.sums)
  {
    part[0] = {{"SA", 0.0}, {"MS", 0.0}, {"MA", 0.0}};  // applied: the sums formed
  }
}

}  // namespace

TEST_CASE(
    "IdentificationV2 places pieces: a run's station sums by piece of places, counted "
    "cautiously (a piece takes every sub-interval it overlaps whole; a straddling one "
    "in both; a piece without a station its sub-interval's; set 1 never); none where "
    "the run has one piece, is not applied, has no sums at the part or holds a "
    "clipped station",
    "[identificationv2][Serial]")
{
  PassKit kit;
  AddRun(kit, 0, {0.0, 4.0, 7.0}, {1.0, 3.0, 4.0, 6.0, 8.0}, 0.5);
  const auto &app = kit.applications[0];
  const auto sums = PlacesPieceSums(app, kit.stations[0], kit.stretches[0], 1);
  // Part 1 (x 2): the sub-intervals [0, 2], [2, 3.5], [3.5, 5], [5, 7], [7, 100] sum 1, 2,
  // 3, 4, 5 J (SA): [0, 4) overlaps the first three, [4, 7) the third and fourth (the
  // straddling one in both), [7, 100] the last: 6, 7, 5 J, adding to more than the run's 15
  // J.
  REQUIRE(sums.size() == 3);
  CHECK(sums[0] == std::array<double, kServedTypes>{6.0, 12.0, 18.0});
  CHECK(sums[1] == std::array<double, kServedTypes>{7.0, 14.0, 21.0});
  CHECK(sums[2] == std::array<double, kServedTypes>{5.0, 10.0, 15.0});
  CHECK(PlacesPieceSums(app, kit.stations[0], kit.stretches[0], 2).empty());  // no part 2
  // A piece holding no station, [4.2, 4.5) inside the sub-interval [3.5, 5]: never below
  // its stations, it takes that sub-interval's whole 3 J (SA).
  auto narrow = kit;
  narrow.stretches[0].places_xi = {0.0, 4.2, 4.5, 7.0};
  const auto n = PlacesPieceSums(app, narrow.stations[0], narrow.stretches[0], 1);
  REQUIRE(n.size() == 4);
  CHECK(n[1] == std::array<double, kServedTypes>{3.0, 6.0, 9.0});
  CHECK(n[2] == std::array<double, kServedTypes>{7.0, 14.0, 21.0});  // [4.5, 7): 3 + 4
  auto one = kit;
  one.stretches[0].places_xi = {0.0};
  CHECK(PlacesPieceSums(app, one.stations[0], one.stretches[0], 0).empty());
  auto clipped = kit;
  clipped.applications[0].stations[3].clipped = true;
  CHECK(PlacesPieceSums(clipped.applications[0], kit.stations[0], kit.stretches[0], 0)
            .empty());
  auto fallback = kit;
  fallback.applications[0].fallback = "SECTION";
  CHECK(PlacesPieceSums(fallback.applications[0], kit.stations[0], kit.stretches[0], 0)
            .empty());
  auto conductors = kit;
  conductors.applications[0].sums[1][0].clear();  // CONDUCTORS at part 1
  CHECK(PlacesPieceSums(conductors.applications[0], kit.stations[0], kit.stretches[0], 1)
            .empty());
  CHECK(PlacesPieceSums(conductors.applications[0], kit.stations[0], kit.stretches[0], 0)
            .size() == 3);
}

namespace
{

// The held record of one long run on the root (R = 1 um; record 0 = run 0 over [0, hi] um
// with ten pieces of places from every 10 um, served 1e-2, 2e-2, 3e-2 J (SA, MS, MA) and
// thin 5e-3 J by Type; E_cons and N_T 1 J) with the pieces' sums `sums` (none: held whole),
// at field `field`.
std::shared_ptr<const ServedSetRecord>
HeldLongRun(double hi,
            const std::map<std::size_t, std::vector<std::array<double, 3>>> &sums,
            std::int32_t field = 0)
{
  ServingRoute route;
  route.root = std::make_unique<WiringRoot>();
  route.root->R = 1.0, route.root->to_um = 1.0;
  route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  StationRun &run = route.handover.Whole().runs.emplace_back();
  run.stretch = 1, run.s_lo = 0.0, run.s_hi = hi;
  for (int k = 0; k < 10; k++)
  {
    run.places_s.push_back(10.0 * k);
  }
  ServedSolve solve;
  ServedRecord &r = solve.records.emplace_back();
  r.record.field.field = field, r.record.by = ServedBy::kSectionOwner, r.run = 0;
  r.record.served = {1e-2, 2e-2, 3e-2}, r.record.thin = {5e-3, 5e-3, 5e-3};
  solve.places_pieces = sums;
  solve.parts.emplace_back().totals.near_edge = {1.0, 1.0, 1.0};
  solve.parts.back().totals.field.field = field;
  solve.parts.back().totals.consistent_total = 1.0;
  return ServedSetRecordOf(route, solve, field, MPI_COMM_SELF);
}

}  // namespace

TEST_CASE(
    "IdentificationV2 places pieces: the census gathers each rank's runs to the root "
    "once (an electrostatic part, a Maxwell field's two parts by MaxwellWhole; a rank "
    "holding no run sends nothing); a run recorded twice stops every rank",
    "[identificationv2][Serial][Parallel]")
{
  const MPI_Comm comm = MPI_COMM_WORLD;
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  // Runs 0, 1, 2 of three pieces (rank r % size holds run r; run 2 at four parts: a Maxwell
  // run's two fields); run 3 of one piece.
  PassKit kit;
  std::size_t doubles = 0;
  for (std::int64_t run = 0; run < 4; run++)
  {
    if (run % size == rank)
    {
      const std::size_t parts = (run == 2) ? 4 : 2;
      AddRun(kit, run, (run == 3) ? std::vector<double>{0.0} : std::vector<double>{0, 4, 7},
             {1.0, 3.0, 4.0, 6.0, 8.0}, 0.5, 0.0, parts);
      doubles += (run < 3) ? parts * (3 + 9) : 0;
    }
  }
  PlacesPieceCensus census(comm);
  census.Record(kit.Pass());
  CHECK(census.Size() == doubles);
  // The root's records: run 0 at field 0, run 1 at field 1, run 2 a Maxwell field 0, run 3,
  // a placement (run -1), run 2 a Maxwell field 1 (parts 2, 3: values unlike field 0's).
  std::vector<ServedRecord> records(Mpi::Root(comm) ? 6 : 0);
  const std::array<std::pair<std::int64_t, FieldPart>, 6> at = {
      {{0, {0, 0}},
       {1, {1, 0}},
       {2, {0, kFieldPartWhole}},
       {3, {0, 0}},
       {-1, {0, 0}},
       {2, {1, kFieldPartWhole}}}};
  for (std::size_t i = 0; i < records.size(); i++)
  {
    records[i].run = at[i].first, records[i].record.field = at[i].second;
  }
  const auto sums = census.SumsOf(records);
  if (Mpi::Root(comm))
  {
    REQUIRE(sums.size() == 4);
    CHECK(sums.at(0)[1] == std::array<double, 3>{3.5, 7.0, 10.5});   // part 0
    CHECK(sums.at(1)[1] == std::array<double, 3>{7.0, 14.0, 21.0});  // part 1
    CHECK(sums.at(2)[2][0] == MaxwellWhole(2.5, 5.0));
    // Field 1 from parts 2 and 3 (x 3, x 4): piece [7, 100] SA 7.5 and 10, [0, 4] MA 27 and
    // 36 (parts 1 and 2 would read 5 and 7.5, 18 and 27).
    CHECK(sums.at(5)[2][0] == MaxwellWhole(7.5, 10.0));
    CHECK(sums.at(5)[0][2] == MaxwellWhole(27.0, 36.0));
  }
  else
  {
    CHECK(sums.empty());
  }
  if (rank == 0)
  {
    census.Record(kit.Pass());  // run 0 recorded a second time
  }
  CHECK_THROWS_AS(census.SumsOf(records), std::runtime_error);
}

TEST_CASE("IdentificationV2 places pieces: TWO ADAPTIVE LEVELS of a long run of which one "
          "piece of places changes its serving: through the census's hook and gather (the "
          "run on the last rank, the root and the others holding none) the served set's "
          "bound is that piece's weight, not the run's",
          "[identificationv2][Serial][Parallel]")
{
  const MPI_Comm comm = MPI_COMM_WORLD;
  const bool mine = Mpi::Rank(comm) == Mpi::Size(comm) - 1;
  // Level 1: two set-0 stations a piece (w 5 um, 1e-4 J/um by Type x (1, 2, 3)); level 2,
  // refined: four a piece (w 2.5 um) and the run cut to [0, 99.99] um. Each piece serves
  // 1e-3 J SA at both levels; the record's 1e-2 J served, 5e-3 J thin. The run's four parts
  // also hold a Maxwell field 1 (parts 2, 3: 3e-3 and 4e-3 J SA a piece).
  std::vector<double> places;
  for (int k = 0; k < 10; k++)
  {
    places.push_back(10.0 * k);
  }
  std::array<std::shared_ptr<const ServedSetRecord>, 2> held, whole, field1;
  for (const int level : {1, 2})
  {
    const int n = 2 * level;
    std::vector<double> xi;
    for (int k = 0; k < 10 * n; k++)
    {
      xi.push_back((k + 0.5) * 10.0 / n);
    }
    PassKit kit;
    if (mine)
    {
      AddRun(kit, 0, places, xi, 10.0 / n, 1e-4, 4);
    }
    PlacesPieceCensus census(comm);
    census.Record(kit.Pass());
    std::vector<ServedRecord> records(Mpi::Root(comm) ? 2 : 0);
    for (std::size_t i = 0; i < records.size(); i++)
    {
      records[i].run = 0;
      records[i].record.field = (i == 0) ? FieldPart{0, 0} : FieldPart{1, kFieldPartWhole};
    }
    std::map<std::size_t, std::vector<std::array<double, 3>>> sums = census.SumsOf(records);
    if (Mpi::Root(comm))
    {
      REQUIRE(sums.size() == 2);
      REQUIRE(sums.at(0).size() == 10);
      CHECK(std::abs(sums.at(0)[9][0] - 1e-3) <= 1e-18);
      const double hi = (level == 1) ? 100.0 : 99.99;
      held[level - 1] = HeldLongRun(hi, {{0, sums.at(0)}});
      whole[level - 1] = HeldLongRun(hi, {});
      field1[level - 1] = HeldLongRun(hi, {{0, sums.at(1)}}, 1);
    }
  }
  if (Mpi::Root(comm))
  {
    // The anchor's last piece [90, 100] overlaps the 0.01 um that left: 1e-3 + 5e-4 J (SA).
    const auto c = CompareServedSets(*held[0], *held[1]);
    CHECK(std::abs(c.left_um - 0.01) < 1e-12);
    CHECK(std::abs(c.bound[0] - 1.5e-3) <= 1e-17);
    CHECK(std::abs(c.bound[2] - 3.5e-3) <= 1e-17);  // MA: 3e-3 + 5e-3 x 3e-3 / 3e-2
    CHECK(std::abs(CompareServedSets(*whole[0], *whole[1]).bound[0] - 1.5e-2) <= 1e-17);
    CHECK(held[0]->digest == whole[0]->digest);
    // Field 1's last piece from parts 2 and 3 (parts 1 and 2 would weigh 2e-3 and 3e-3 J):
    // its served sum s and s x 5e-3 / 1e-2 of the thin.
    const double s = MaxwellWhole(3e-3, 4e-3);
    CHECK(std::abs(CompareServedSets(*field1[0], *field1[1]).bound[0] - 1.5 * s) <= 1e-17);
  }
}

}  // namespace palace
