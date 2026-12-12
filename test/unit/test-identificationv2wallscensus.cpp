// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wallscensus.hpp"
#include "utils/communication.hpp"
#include "utils/labels.hpp"

namespace palace
{

using namespace identv2;

namespace
{

// A served record of field `field`: its OwnerList row, its run (-1: a placement's) and its
// served energies by Type (SA, MS, MA); its hand-over owner index is another number (a
// placement's record is read by its row, a run's by its run).
ServedRecord Record(std::int64_t row, std::int64_t run,
                    std::array<double, kServedTypes> served, std::int32_t field = 0)
{
  ServedRecord r;
  r.record.owner = row + 1000, r.record.row = row, r.run = run;
  r.record.field.field = field, r.record.served = served;
  return r;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 walls census: m90_wall BY HAND (the weighted quantile of "
    "tools/walls_census.py; walls not read; no weight; the field alone; a row's Type)",
    "[identificationv2][Serial]")
{
  // h / R 3, 1, 2, 4 at field 0, and one record of field 1 that field 0 must not count.
  const std::vector<ServedRecord> records = {
      Record(0, -1, {1.0, 8.0, 1.0}), Record(1, -1, {1.0, 1.0, 1.0}),
      Record(2, 7, {1.0, 0.0, 0.0}), Record(3, 8, {7.0, 0.5, -1.0}),
      Record(4, -1, {100.0, 100.0, 100.0}, 1)};
  std::vector<double> h = {3.0, 1.0, 2.0, 4.0, 0.5};
  auto m90 = WallsM90(records, h, 0);
  // SA: ascending 1 (1), 2 (1), 3 (1), 4 (7): 0.9 of 10 = 9, first reached at 4.
  CHECK(m90[0] == 4.0);
  // MS: 1 (1), 3 (8), 4 (0.5) (a weight 0 left out): 0.9 of 9.5 = 8.55, first at 3.
  CHECK(m90[1] == 3.0);
  // MA: 1 (1), 3 (1) (a negative weight counts 0): 0.9 of 2 = 1.8, first at 3.
  CHECK(m90[2] == 3.0);
  m90 = WallsM90(records, h, 1);
  CHECK((m90[0] == 0.5 && m90[1] == 0.5 && m90[2] == 0.5));
  // No record of the field: NaN for every Type.
  m90 = WallsM90(records, h, 2);
  CHECK((std::isnan(m90[0]) && std::isnan(m90[1]) && std::isnan(m90[2])));
  // A record of weight 0 at MS and MA whose walls were not read: SA alone is not read.
  h[2] = std::numeric_limits<double>::quiet_NaN();
  m90 = WallsM90(records, h, 0);
  CHECK((std::isnan(m90[0]) && m90[1] == 3.0 && m90[2] == 3.0));
  // A record with weight at every Type not read: no Type is read.
  h[1] = std::numeric_limits<double>::quiet_NaN();
  m90 = WallsM90(records, h, 0);
  CHECK((std::isnan(m90[0]) && std::isnan(m90[1]) && std::isnan(m90[2])));
  CHECK_THROWS_AS(WallsM90(records, std::vector<double>(4, 1.0), 0), std::invalid_argument);
  // A row's m90_wall: the Type of its interface's target entry.
  std::vector<owners::TargetEntry> entries(2);
  entries[0].index = 3, entries[0].type = static_cast<int>(InterfaceDielectric::MS);
  entries[1].index = 5, entries[1].type = static_cast<int>(InterfaceDielectric::SA);
  const std::array<double, kServedTypes> rows_m90 = {0.1, 0.2, 0.3};
  CHECK(RowWallsM90(5, entries, rows_m90) == 0.1);
  CHECK(RowWallsM90(3, entries, rows_m90) == 0.2);
  CHECK(std::isnan(RowWallsM90(4, entries, rows_m90)));
}

TEST_CASE("IdentificationV2 walls census: THE HOOKS AND THE READINGS on a graded box (a "
          "placement's and a run's lower median, by owner and by run; a piece read twice)",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  // Four boxes along x, 1, 1, 2 and 4 long (1 x 1 across), 6 tetrahedra each, every one
  // with its box's diagonal as its longest edge: h = sqrt(3), sqrt(3), sqrt(6), sqrt(18).
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(4, 1, 1, mfem::Element::TETRAHEDRON, 4.0, 1.0, 1.0);
  const std::array<double, 5> X = {0.0, 1.0, 2.0, 4.0, 8.0};
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    x[0] = X.at(static_cast<std::size_t>(std::lround(x[0])));
  }
  mfem::ParMesh mesh(comm, serial);
  // 3D: one chunk on rank 0 (an empty one elsewhere), then the last call (no piece).
  LocatedWalls located;
  std::vector<Placement> placements;
  located.offsets = {0};
  if (rank == 0)
  {
    located.offsets = {0, 3, 5, 5};
    located.points = {0.5, 0.5, 0.5, 5.0,  0.5, 0.5, 6.0, 0.3, 0.6,  // row 10
                      2.5, 0.5, 0.5, 20.0, 0.5, 0.5};                // row 11: 1 of 2
    placements.resize(3);
    placements[0].owner = 10, placements[1].owner = 11, placements[2].owner = 12;
  }
  const std::vector<std::size_t> members(placements.size());
  const WalkedWalls walked;
  const HeldEntries held;
  std::vector<PlacementServing> serving(placements.size());
  // Sections on the last rank: run 4 applied at two stations (x = 1.5 and 3), run 5 not.
  std::vector<SectionStretch> stretches(2);
  stretches[0].owner = 4, stretches[1].owner = 5;
  stretches[0].build = stretches[1].build = "s";
  std::vector<StretchStations> stations(2);
  HeldEntries sections;
  sections.builds["s"].stored.X = {0.0, 0.0, 0.1, 0.2, -0.1, 0.1};
  std::vector<StretchApplication> apps;
  if (rank == size - 1)
  {
    for (const double x : {1.5, 3.0})
    {
      Station &s = stations[0].stations.emplace_back();
      s.point = {x, 0.5, 0.5}, s.tangent = {1.0, 0.0, 0.0};
    }
    apps.resize(2);
    apps[0].stretch = 0, apps[1].stretch = 1, apps[1].fallback = "GROUPS";
  }
  // R = 2 um, 1 mesh unit a um: h / R = h / 2.
  WallsCensus census(mesh, 2.0, 1.0);
  census.Placements()(WalkedChunk{members, placements, located, walked, held, serving});
  census.Placements()(
      WalkedChunk{members, placements, located, walked, held, serving, true});
  census.Sections()(SectionPass{stretches, stations, sections, apps});
  CHECK(census.Keys().size() == std::size_t(rank == 0) * 3 + std::size_t(rank == size - 1));
  std::vector<ServedRecord> records;
  if (rank == 0)
  {
    records = {Record(10, -1, {1.0, 0.0, 0.0}), Record(11, -1, {2.0, 0.0, 0.0}),
               Record(12, -1, {0.0, 0.0, 0.0}), Record(-1, 4, {8.0, 0.0, 0.0}),
               Record(11, 5, {0.0, 0.0, 0.0}),  Record(99, -1, {0.0, 0.0, 0.0})};
  }
  const auto h = census.Readings(records);
  REQUIRE(h.size() == records.size());
  if (rank == 0)
  {
    // Row 10: sqrt(3), sqrt(18), sqrt(18): the lower median sqrt(18). Row 11: its one
    // point in a leaf. Row 12: no point. Run 4: 3 x sqrt(3), 3 x sqrt(6): sqrt(3) (the
    // lower median). Run 5 not applied; row 99 no piece.
    CHECK(h[0] == Catch::Approx(std::sqrt(18.0) / 2.0).epsilon(1e-14));
    CHECK(h[1] == Catch::Approx(std::sqrt(6.0) / 2.0).epsilon(1e-14));
    CHECK(h[3] == Catch::Approx(std::sqrt(3.0) / 2.0).epsilon(1e-14));
    CHECK((std::isnan(h[2]) && std::isnan(h[4]) && std::isnan(h[5])));
    // SA: sqrt(3)/2 (8), sqrt(6)/2 (2), sqrt(18)/2 (1): 0.9 of 11 = 9.9 at sqrt(6)/2.
    const auto m90 = WallsM90(records, h, 0);
    CHECK(m90[0] == h[1]);
    CHECK((std::isnan(m90[1]) && std::isnan(m90[2])));
  }
  // The hooks composed with another consumer of the same pass (ruling CN-R32, E-13): the
  // census's pieces and readings unchanged, the other consumer called once a chunk and once
  // a pass; an empty `next` is the census alone.
  WallsCensus composed(mesh, 2.0, 1.0), alone(mesh, 2.0, 1.0);
  int chunks = 0, passes = 0;
  const auto chunk_hook = composed.Placements([&](const WalkedChunk &) { chunks++; });
  chunk_hook(WalkedChunk{members, placements, located, walked, held, serving});
  chunk_hook(WalkedChunk{members, placements, located, walked, held, serving, true});
  composed.Sections([&](const SectionPass &)
                    { passes++; })(SectionPass{stretches, stations, sections, apps});
  alone.Placements(ChunkConsumer{})(
      WalkedChunk{members, placements, located, walked, held, serving});
  alone.Sections(SectionConsumer{})(SectionPass{stretches, stations, sections, apps});
  CHECK(chunks == 2);
  CHECK(passes == 1);
  CHECK(composed.Keys() == census.Keys());
  CHECK(alone.Keys() == census.Keys());
  const auto hc = composed.Readings(records);
  REQUIRE(hc.size() == h.size());
  for (std::size_t k = 0; k < h.size(); k++)
  {
    CHECK((hc[k] == h[k] || (std::isnan(hc[k]) && std::isnan(h[k]))));
  }
  // A piece read twice (a defect) stops every rank.
  WallsCensus twice(mesh, 2.0, 1.0);
  twice.Placements()(WalkedChunk{members, placements, located, walked, held, serving});
  twice.Placements()(WalkedChunk{members, placements, located, walked, held, serving});
  CHECK_THROWS_AS(twice.Readings(records), std::runtime_error);
}

TEST_CASE("IdentificationV2 walls census: THE SETTLED TEST'S RECORDS ON ONE FIELD'S ROWS "
          "(SetRowResolutionRecords; ruling CN-R32, E-12, E-14): the route's digest, the "
          "field's record and its digest, each row's m90_wall by its Type, the ports",
          "[identificationv2][Serial]")
{
  std::vector<owners::TargetEntry> entries(2);
  entries[0].index = 3, entries[0].type = static_cast<int>(InterfaceDielectric::MS);
  entries[1].index = 5, entries[1].type = static_cast<int>(InterfaceDielectric::SA);
  std::vector<SurfaceParticipationRow> rows(3);
  rows[0].interface = 3, rows[1].interface = 5, rows[2].interface = 9;  // 9: no entry
  auto record = std::make_shared<ServedSetRecord>();
  record->digest = "field-digest";
  const std::array<double, kServedTypes> m90 = {1.5, 2.5, 3.5};  // SA, MS, MA
  const std::map<int, double> ports = {{7, 0.9}};
  SetRowResolutionRecords(rows, "route-digest", record, m90, entries, ports);
  CHECK(rows[0].m90 == 2.5);
  CHECK(rows[1].m90 == 1.5);
  CHECK(std::isnan(rows[2].m90));
  for (const auto &row : rows)
  {
    CHECK(row.route_digest == "route-digest");
    CHECK(row.served_digest == "field-digest");
    CHECK(row.served_set == record);
    CHECK(row.mode_ports == ports);
  }
  // No record formed: an empty digest (read MOVING: SERVED-SET-NOT-READ) and no ports.
  SetRowResolutionRecords(rows, "route-digest", nullptr, m90, entries, {});
  CHECK(rows[0].served_digest.empty());
  CHECK(rows[0].served_set == nullptr);
  CHECK(rows[0].mode_ports.empty());
}

TEST_CASE("IdentificationV2 walls census: THE PIECES OF PLACES through the section hook: "
          "recorded after `next` (a part whose sums `next` clears is not recorded) and "
          "returned by record on the root",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(4, 1, 1, mfem::Element::TETRAHEDRON, 4.0, 1.0, 1.0);
  mfem::ParMesh mesh(comm, serial);
  // Run 0 on the last rank: pieces of places from 0, 4 and 7 um; one set-0 station in each
  // (xi 1, 5, 8; weight 1; SA 1, MS 2, MA 3 J at both parts), each alone in its
  // sub-interval [0, 3], [3, 6.5], [6.5, 10]: the pieces take 1 + 1, 1 + 1 and 1 J (SA).
  std::vector<SectionStretch> stretches(1);
  stretches[0].owner = 0, stretches[0].build = "s", stretches[0].xi1 = 10.0;
  stretches[0].places_xi = {0.0, 4.0, 7.0}, stretches[0].unread_places = {0, 0, 0};
  std::vector<StretchStations> stations(1);
  HeldEntries sections;
  sections.builds["s"].stored.X = {0.0, 0.0, 0.1, 0.2, -0.1, 0.1};
  std::vector<StretchApplication> apps;
  if (rank == size - 1)
  {
    StretchApplication &app = apps.emplace_back();
    stations[0].breakpoints = {0.0, 3.0, 6.5, 10.0};
    for (const double xi : {1.0, 5.0, 8.0})
    {
      Station &s = stations[0].stations.emplace_back();
      s.interval = stations[0].stations.size() - 1;
      s.xi = xi, s.weight = 1.0, s.point = {xi / 3.0, 0.5, 0.5},
      s.tangent = {1.0, 0.0, 0.0};
      StationRecord &r = app.stations.emplace_back();
      r.fields.resize(2);
      for (auto &f : r.fields)
      {
        f.energies = {{"SA", 1.0}, {"MS", 2.0}, {"MA", 3.0}};
      }
    }
    app.sums.resize(2);
    for (auto &part : app.sums)
    {
      part[0] = {{"SA", 3.0}, {"MS", 6.0}, {"MA", 9.0}};
    }
  }
  WallsCensus census(mesh, 2.0, 1.0);
  int passes = 0;
  census.Sections(
      [&](const SectionPass &pass)
      {
        passes++;
        for (auto &app : pass.applications)
        {
          app.sums.at(1)[0].clear();  // part 1 CONDUCTORS by the pass's own finish
        }
      })(SectionPass{stretches, stations, sections, apps});
  CHECK(passes == 1);
  std::vector<ServedRecord> records;
  if (rank == 0)
  {
    records = {Record(-1, 0, {3.0, 6.0, 9.0}), Record(-1, 0, {0.0, 0.0, 0.0})};
    records[1].record.field.field = 1;
  }
  const auto pieces = census.PlacesPieces(records);
  if (rank == 0)
  {
    REQUIRE(pieces.size() == 1);
    REQUIRE(pieces.at(0).size() == 3);
    CHECK(pieces.at(0)[0] == std::array<double, 3>{2.0, 4.0, 6.0});
    CHECK(pieces.at(0)[1] == std::array<double, 3>{2.0, 4.0, 6.0});
    CHECK(pieces.at(0)[2] == std::array<double, 3>{1.0, 2.0, 3.0});
  }
  CHECK((rank == 0 || pieces.empty()));
}

}  // namespace palace
