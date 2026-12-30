// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wallscensus.hpp"
#include "models/surfaceresponselocator.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "models/surfaceresponseresolution.hpp"
#include "utils/communication.hpp"
#include "utils/geodata.hpp"
#include "utils/iodata.hpp"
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

TEST_CASE(
    "IdentificationV2 walls census: THE KNOTS READ FROM THEIR WALKED LEAVES (a point "
    "in a piece's safe part reads the locator's own value, its leaf's edge, to the bit; "
    "a leaf's corners, edges' and faces' middles are not taken)",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  // The graded box: leaves of longest edge sqrt(3), sqrt(3), sqrt(6) and sqrt(18) along x.
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(4, 1, 1, mfem::Element::TETRAHEDRON, 4.0, 1.0, 1.0);
  const std::array<double, 5> X = {0.0, 1.0, 2.0, 4.0, 8.0};
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    x[0] = X.at(static_cast<std::size_t>(std::lround(x[0])));
  }
  mfem::ParMesh mesh(comm, serial);
  const double unit = WalkedKnotUnit(mesh);
  CHECK(unit == ElementPointLocator::kLinearSimplexReferenceTolerance * std::sqrt(18.0));
  // From each leaf's centroid g toward each corner, edge's middle and face's middle q (the
  // line to 2 q - g leaves the leaf at q, t = 1/2): the safe part's two ends and middle
  // (taken: the leaf's edge), and q itself (on the leaf's boundary: not taken).
  std::vector<std::vector<std::array<double, 3>>> points;
  std::vector<double> edge;  // the leaf's longest edge a point
  std::vector<bool> taken;
  for (int c = 0; c < mesh.GetNE(); c++)
  {
    const int *v = mesh.GetElement(c)->GetVertices();
    std::array<std::array<double, 3>, 4> x{};
    std::array<double, 3> g = {0.0, 0.0, 0.0};
    for (int i = 0; i < 4; i++)
    {
      for (int d = 0; d < 3; d++)
      {
        x[i][d] = mesh.GetVertex(v[i])[d];
        g[d] += 0.25 * x[i][d];
      }
    }
    std::vector<std::array<double, 3>> targets(x.begin(), x.end());
    for (int i = 0; i < 4; i++)
    {
      for (int j = i + 1; j < 4; j++)
      {
        targets.push_back({0.5 * (x[i][0] + x[j][0]), 0.5 * (x[i][1] + x[j][1]),
                           0.5 * (x[i][2] + x[j][2])});
      }
      std::array<double, 3> f = {0.0, 0.0, 0.0};
      for (int j = 0; j < 4; j++)
      {
        for (int d = 0; d < 3 && j != i; d++)
        {
          f[d] += x[j][d] / 3.0;
        }
      }
      targets.push_back(f);
    }
    const double L = ResolutionElementLongestEdge(mesh, c);
    for (const auto &q : targets)
    {
      const std::array<double, 3> p1 = {2.0 * q[0] - g[0], 2.0 * q[1] - g[1],
                                        2.0 * q[2] - g[2]};
      const auto piece = WalkedKnotPiece(mesh, c, g, p1, unit);
      CHECK(piece[0] == L);
      REQUIRE(piece[1] <= piece[2]);  // the centroid lies deep inside
      CHECK(piece[2] < 0.5);          // the leaf's boundary at q is outside it
      for (const double t : {piece[1], 0.5 * (piece[1] + piece[2]), piece[2], 0.5})
      {
        points.push_back({{g[0] + t * (p1[0] - g[0]), g[1] + t * (p1[1] - g[1]),
                           g[2] + t * (p1[2] - g[2])}});
        edge.push_back(L);
        taken.push_back(t != 0.5);
      }
    }
  }
  const auto located = LocateResolutionPatchKnots(mesh, 3, points);
  REQUIRE(located.size() == points.size());
  std::array<double, 3> counts = {0.0, 0.0, 0.0};  // taken, taken and not equal, larger
  for (std::size_t k = 0; k < points.size(); k++)
  {
    const bool equal = located[k].located == 1 && located[k].h == edge[k];
    counts[0] += taken[k] ? 1.0 : 0.0;
    counts[1] += (taken[k] && !equal) ? 1.0 : 0.0;
    counts[2] +=
        (!taken[k] && located[k].located == 1 && located[k].h > edge[k]) ? 1.0 : 0.0;
  }
  Mpi::GlobalSum(3, counts.data(), comm);
  CHECK(counts[0] == 24.0 * 14.0 * 3.0);
  CHECK(counts[1] == 0.0);
  CHECK(counts[2] > 0.0);  // a boundary point a larger leaf also holds: the rule acts there
}

TEST_CASE("IdentificationV2 walls census: ONE STATION'S KNOTS FROM THEIR WALKED PIECES by "
          "hand (the piece whose safe part holds the knot; a knot off its item's line; no "
          "safe part; no unit)",
          "[identificationv2][Serial]")
{
  // A closed wall of five knots in the section's frame: 0 (0, 0), 1 (0.5, 0), 2 (1, 0), 3
  // (1, 1), 4 (0, 1); sub-segment 0 runs 0 -> 2 through knot 1 (t 1/2), sub-segment 1 runs
  // 2 -> 3, sub-segment 2 runs 3 -> 0 through knot 4 given the parameter 0.4: off its line.
  const std::vector<double> xy = {0.0, 0.0, 0.5, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0};
  std::vector<WallSubSegment> subs(3);
  subs[0].first = 0, subs[0].segments = 2, subs[0].t = {0.0, 0.5};
  subs[1].first = 2, subs[1].segments = 1, subs[1].t = {0.0};
  subs[2].first = 3, subs[2].segments = 2, subs[2].t = {0.0, 0.4};
  StationFrame frame;
  frame.origin = {10.0, 20.0, 30.0}, frame.normal = {1.0, 0.0, 0.0},
  frame.up = {0.0, 0.0, 1.0};
  // A piece: t0, t1, (no values), then its leaf's edge and safe part [ta, tb].
  const std::vector<std::vector<std::vector<double>>> pieces = {
      {{0.0, 0.3, 2.0, -0.1, 0.2}, {0.3, 1.0, 3.0, 0.4, 0.9}},
      {{0.0, 1.0, 5.0, 0.1, 0.9}},
      {{0.0, 1.0, 7.0, -1.0, 2.0}}};
  const auto of = [&](std::size_t u) -> const std::vector<std::vector<double>> &
  { return pieces.at(u); };
  const auto edges = WalkedKnotEdges(xy, subs, frame, 1.0, 1.0e-9, of);
  REQUIRE(edges.size() == 5);
  CHECK(edges[0] == 2.0);       // t 0 in the first piece's safe part
  CHECK(edges[1] == 3.0);       // t 1/2 in the second's
  CHECK(std::isnan(edges[2]));  // t 0 in no safe part
  CHECK(edges[3] == 7.0);       // t 0 on its item's line
  CHECK(std::isnan(edges[4]));  // 0.72 off its item's line at t 0.4
  // No unit (a mesh not of straight tetrahedra): no knot is read.
  const auto none =
      WalkedKnotEdges(xy, subs, frame, 1.0, std::numeric_limits<double>::quiet_NaN(), of);
  CHECK(std::all_of(none.begin(), none.end(), [](double h) { return std::isnan(h); }));
}

TEST_CASE("IdentificationV2 walls census: A RUN'S KNOTS READ FROM THEIR WALKED LEAVES "
          "beside its located ones (the reading of every knot located, to the bit; the "
          "stations' values freed by the hook; a station's values of another size unread)",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(4, 1, 1, mfem::Element::TETRAHEDRON, 4.0, 1.0, 1.0);
  const std::array<double, 5> X = {0.0, 1.0, 2.0, 4.0, 8.0};
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    x[0] = X.at(static_cast<std::size_t>(std::lround(x[0])));
  }
  mfem::ParMesh mesh(comm, serial);
  // Run 4's three knots at x = 1.5 (leaves of edge sqrt(3)) and x = 3 (sqrt(6)) on the last
  // rank: every knot located reads 3 x sqrt(3), 3 x sqrt(6): the lower median sqrt(3).
  std::vector<SectionStretch> stretches(1);
  stretches[0].owner = 4, stretches[0].build = "s";
  std::vector<StretchStations> stations(1);
  HeldEntries sections;
  sections.builds["s"].stored.X = {0.0, 0.0, 0.1, 0.2, -0.1, 0.1};
  if (rank == size - 1)
  {
    for (const double x : {1.5, 3.0})
    {
      Station &s = stations[0].stations.emplace_back();
      s.point = {x, 0.5, 0.5}, s.tangent = {1.0, 0.0, 0.0};
    }
  }
  const double a = std::sqrt(3.0), b = std::sqrt(6.0),
               nan = std::numeric_limits<double>::quiet_NaN();
  const auto reading = [&](const std::vector<std::vector<double>> &knot_edges)
  {
    std::vector<StretchApplication> apps;
    if (rank == size - 1)
    {
      apps.resize(1);
      apps[0].stretch = 0, apps[0].knot_edges = knot_edges;
    }
    WallsCensus census(mesh, 2.0, 1.0);
    census.Sections()(SectionPass{stretches, stations, sections, apps});
    CHECK((apps.empty() || apps[0].knot_edges.empty()));  // read once, freed
    const std::vector<ServedRecord> records = {Record(-1, 4, {1.0, 0.0, 0.0})};
    return census.Readings(rank == 0 ? records : std::vector<ServedRecord>{});
  };
  const auto all = reading({});
  for (const auto &knot_edges : std::vector<std::vector<std::vector<double>>>{
           {{a, nan, nan}, {b, b, nan}}, {{a, a, a}, {b, b, b}}, {{a, a}, {b, b, b}}})
  {
    const auto h = reading(knot_edges);
    REQUIRE(h.size() == all.size());
    for (std::size_t k = 0; k < h.size(); k++)
    {
      CHECK(h[k] == all[k]);
      CHECK(h[k] == Catch::Approx(a / 2.0).epsilon(1e-14));
    }
  }
}

namespace
{

// A knot of a walked piece: its point, its item's line p0 + t (p1 - p0), its leaf (a local
// element index).
struct WalkedKnot
{
  std::array<double, 3> x, p0, p1;
  double t;
  int cell;
};

// `count` knots inside each local leaf by its node corners (its element transformation's
// images of the reference corners), each on a short line through it at t = 1/2.
std::vector<WalkedKnot> KnotsInLeaves(mfem::ParMesh &mesh, int count, unsigned seed)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  const mfem::IntegrationRule &corners =
      *mfem::Geometries.GetVertices(mfem::Geometry::TETRAHEDRON);
  const std::array<double, 3> step = {1.0e-3, 2.0e-4, 3.0e-4};
  std::vector<WalkedKnot> knots;
  for (int cell = 0; cell < mesh.GetNE(); cell++)
  {
    mfem::ElementTransformation &T = *mesh.GetElementTransformation(cell);
    std::array<std::array<double, 3>, 4> x{};
    for (int k = 0; k < 4; k++)
    {
      mfem::Vector p(3);
      T.Transform(corners.IntPoint(k), p);
      x[k] = {p(0), p(1), p(2)};
    }
    for (int s = 0; s < count; s++)
    {
      std::array<double, 4> l{};
      double sum = 0.0;
      for (auto &w : l)
      {
        w = uniform(rng);
        sum += w;
      }
      std::array<double, 3> q = {0.0, 0.0, 0.0};
      for (int k = 0; k < 4; k++)
      {
        for (int d = 0; d < 3; d++)
        {
          q[d] += x[k][d] * l[k] / sum;
        }
      }
      knots.push_back({q,
                       {q[0] - step[0], q[1] - step[1], q[2] - step[2]},
                       {q[0] + step[0], q[1] + step[1], q[2] + step[2]},
                       0.5,
                       cell});
    }
  }
  return knots;
}

// Over every rank: the knots that their piece's safe part takes from the walk (within the
// departure of their line); of those the ones whose value is not the census's own locate
// (LocateResolutionPatchKnots: the largest edge of every leaf holding the point); and the
// knots that a larger leaf holds (the locate's value above their own leaf's edge).
std::array<double, 3> TakenAndDiffering(mfem::ParMesh &mesh,
                                        const std::vector<WalkedKnot> &knots)
{
  const double unit = WalkedKnotUnit(mesh);
  std::vector<std::vector<std::array<double, 3>>> points;
  std::vector<double> edge;
  std::vector<bool> taken;
  for (const auto &q : knots)
  {
    const auto piece = WalkedKnotPiece(mesh, q.cell, q.p0, q.p1, unit);
    double off = 0.0;
    for (int d = 0; d < 3; d++)
    {
      const double e = q.x[d] - (q.p0[d] + q.t * (q.p1[d] - q.p0[d]));
      off += e * e;
    }
    taken.push_back(piece[1] <= q.t && q.t <= piece[2] &&
                    std::sqrt(off) <= kWalkedKnotDepartureUnits * unit);
    edge.push_back(piece[0]);
    points.push_back({q.x});
  }
  const auto located = LocateResolutionPatchKnots(mesh, 3, points);
  std::array<double, 3> counts = {0.0, 0.0, 0.0};
  for (std::size_t k = 0; k < knots.size(); k++)
  {
    const bool equal = located.at(k).located == 1 && located[k].h == edge[k];
    counts[0] += taken[k] ? 1.0 : 0.0;
    counts[1] += (taken[k] && !equal) ? 1.0 : 0.0;
    counts[2] += (located[k].located == 1 && located[k].h > edge[k]) ? 1.0 : 0.0;
  }
  Mpi::GlobalSum(3, counts.data(), mesh.GetComm());
  return counts;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 walls census: A PERIODIC MESH READS NO KNOT FROM THE WALK (its "
    "node space is discontinuous: its leaves across the seam have GetVertex corners off "
    "their nodes; every knot is located as without the walk; the same box without the "
    "seam reads them)",
    "[identificationv2][Serial][Parallel]")
{
  // A box periodic in x, its interior vertices moved in x (leaves of different sizes).
  const int n = 4;
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  for (int i = 0; i < serial.GetNV(); i++)
  {
    double *v = serial.GetVertex(i);
    v[0] += (v[0] > 1.0e-9 && v[0] < 1.0 - 1.0e-9) ? 0.15 / n * std::sin(7.3 * i) : 0.0;
  }
  mfem::Vector shift(3);
  shift = 0.0;
  shift(0) = 1.0;
  mfem::Mesh periodic =
      mfem::Mesh::MakePeriodic(serial, serial.CreatePeriodicVertexMapping({shift}));
  mfem::ParMesh mesh(MPI_COMM_WORLD, periodic);
  CHECK(std::isnan(WalkedKnotUnit(mesh)));
  const auto counts = TakenAndDiffering(mesh, KnotsInLeaves(mesh, 40, 7));
  CHECK(counts[0] == 0.0);
  CHECK(counts[1] == 0.0);
  mfem::ParMesh plain(MPI_COMM_WORLD, serial);
  CHECK(std::isfinite(WalkedKnotUnit(plain)));
  const auto read = TakenAndDiffering(plain, KnotsInLeaves(plain, 40, 7));
  CHECK(read[0] > 0.0);
  CHECK(read[1] == 0.0);
}

TEST_CASE(
    "IdentificationV2 walls census: A FAR LEAF'S REACH INSIDE ITS BOX (a small leaf's "
    "knots that a far larger leaf's point test also holds are not taken; the band is in "
    "the mesh's largest edge, not the knot's own leaf's)",
    "[identificationv2][Serial][Parallel]")
{
  // c: a flat cap at the origin about +x (its edges from the origin at 85 degrees from x,
  // its longest edge about 1.73), on the first rank; c': a leaf about 600 times larger at
  // the origin, on the last rank, whose point test reaches about 1.9 units (e L_max) along
  // +x into c, inside its own box. The other ranks hold neither.
  const int rank = Mpi::Rank(MPI_COMM_WORLD), size = Mpi::Size(MPI_COMM_WORLD);
  MPI_Comm pair = MPI_COMM_NULL;
  MPI_Comm_split(MPI_COMM_WORLD, (rank == 0 || rank == size - 1) ? 0 : MPI_UNDEFINED, rank,
                 &pair);
  if (pair == MPI_COMM_NULL)
  {
    return;
  }
  const double F = 1000.0, a = 85.0 * M_PI / 180.0, tau = 2.0 * M_PI / 3.0;
  mfem::Mesh serial(3, 7, 2);
  serial.AddVertex(0.0, 0.0, 0.0);
  for (int k = 0; k < 3; k++)
  {
    serial.AddVertex(std::cos(a), std::sin(a) * std::cos(k * tau),
                     std::sin(a) * std::sin(k * tau));
  }
  serial.AddVertex(0.01 * F, 0.0, -0.2 * F);
  serial.AddVertex(-F, -0.01 * F, 0.1 * F);
  serial.AddVertex(-F, 0.01 * F, 0.1 * F);
  serial.AddTet(0, 1, 2, 3);
  serial.AddTet(0, 4, 5, 6);
  serial.FinalizeTetMesh(1, 0, true);
  std::vector<int> part = {0, Mpi::Size(pair) - 1};
  mfem::ParMesh mesh(pair, serial, part.data());
  const double U = WalkedKnotUnit(mesh);
  REQUIRE(std::isfinite(U));
  // Knots on the x axis at 1.7 to 12 units from the origin: on a line along the axis, and
  // on a line 0.9 units deeper (the departure).
  std::vector<WalkedKnot> knots;
  const std::array<double, 3> g = {0.75 * std::cos(a), 0.0, 0.0};
  for (const double r : {0.9 * 1.99e-6, 0.99 * 1.99e-6, 3.0 * U, 4.0 * U, 5.0 * U, 6.2 * U,
                         7.0 * U, 9.0 * U, 12.0 * U})
  {
    if (Mpi::Rank(pair) == 0)
    {
      knots.push_back({{r, 0.0, 0.0}, g, {2.0 * r - g[0], 0.0, 0.0}, 0.5, 0});
      knots.push_back({{r, 0.0, 0.0},
                       {r + 0.9 * U, -5.0 * U, 0.0},
                       {r + 0.9 * U, 5.0 * U, 0.0},
                       0.5,
                       0});
    }
  }
  const auto counts = TakenAndDiffering(mesh, knots);
  CHECK(counts[0] >= 4.0);  // the knots 9 and 12 units deep
  CHECK(counts[1] == 0.0);
  CHECK(counts[2] >= 4.0);  // the rule acts: c' holds the knots of its reach
  MPI_Comm_free(&pair);
}

TEST_CASE(
    "IdentificationV2 walls census: A MESH WITH CONTINUOUS NODES A ROUNDING OFF ITS "
    "VERTICES READS ITS KNOTS FROM THE WALK (order-1 nodes as a loaded mesh gets them, "
    "each moved by one unit in the last place: knots read, none differs)",
    "[identificationv2][Serial][Parallel]")
{
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  for (int i = 0; i < serial.GetNV(); i++)
  {
    double *v = serial.GetVertex(i);
    v[1] += (v[1] > 1.0e-9 && v[1] < 1.0 - 1.0e-9) ? 0.03 * std::sin(5.1 * i) : 0.0;
  }
  serial.EnsureNodes();
  mfem::GridFunction &nodes = *serial.GetNodes();
  for (int i = 0; i < nodes.Size(); i++)
  {
    nodes(i) = std::nextafter(nodes(i), 2.0);
  }
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  CHECK(std::isfinite(WalkedKnotUnit(mesh)));
  const auto counts = TakenAndDiffering(mesh, KnotsInLeaves(mesh, 40, 3));
  CHECK(counts[0] > 0.0);
  CHECK(counts[1] == 0.0);
}

TEST_CASE("IdentificationV2 walls census: A MESH WITH A DISCONTINUOUS NODE SPACE READS NO "
          "KNOT FROM THE WALK (not periodic: a caution that costs time only)",
          "[identificationv2][Serial][Parallel]")
{
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  serial.SetCurvature(1, true);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  CHECK(std::isnan(WalkedKnotUnit(mesh)));
  const auto counts = TakenAndDiffering(mesh, KnotsInLeaves(mesh, 40, 5));
  CHECK(counts[0] == 0.0);
  CHECK(counts[1] == 0.0);
}

TEST_CASE("IdentificationV2 walls census: A CURVED MESH READS NO KNOT FROM THE WALK (its "
          "nodes of order 2: the locator's test there is not the barycentric one)",
          "[identificationv2][Serial][Parallel]")
{
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  serial.SetCurvature(2);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  CHECK(std::isnan(WalkedKnotUnit(mesh)));
  const auto counts = TakenAndDiffering(mesh, KnotsInLeaves(mesh, 40, 5));
  CHECK(counts[0] == 0.0);
  CHECK(counts[1] == 0.0);
}

namespace
{

// A 4 x 4 x 4 tetrahedral box, its interior vertices moved (leaves of different sizes).
mfem::Mesh MovedBox()
{
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(4, 4, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  for (int i = 0; i < serial.GetNV(); i++)
  {
    double *v = serial.GetVertex(i);
    const bool inside =
        v[0] > 1.0e-9 && v[0] < 1.0 - 1.0e-9 && v[1] > 1.0e-9 && v[1] < 1.0 - 1.0e-9;
    v[0] += inside ? 0.05 * std::sin(3.7 * i) : 0.0;
    v[1] += inside ? 0.04 * std::cos(2.3 * i) : 0.0;
  }
  return serial;
}

// The moved box periodic in x and in y: its vertices identified across the two seams, its
// nodes discontinuous (order 1), the boundary elements of the seams' faces (now interior)
// removed.
mfem::Mesh PeriodicBoxXY()
{
  mfem::Mesh serial = MovedBox();
  mfem::Vector sx(3), sy(3);
  sx = 0.0;
  sy = 0.0;
  sx(0) = 1.0;
  sy(1) = 1.0;
  mfem::Mesh periodic =
      mfem::Mesh::MakePeriodic(serial, serial.CreatePeriodicVertexMapping({sx, sy}));
  periodic.RemoveInternalBoundaries();
  return periodic;
}

// The mesh written by the root to `path` (MFEM format with its nodes if any, 17 digits).
void WriteMeshOnRoot(const mfem::Mesh &serial, const std::string &path)
{
  if (Mpi::Root(Mpi::World()))
  {
    std::ofstream file(path);
    file.precision(17);
    serial.Print(file);
  }
  Mpi::Barrier(Mpi::World());
}

// The mesh file read and partitioned by the configuration's load path (mesh::ReadMesh),
// with Model.RemoveCurvature `remove_curvature`.
std::unique_ptr<mfem::ParMesh> ReadMeshFile(const std::string &path, bool remove_curvature)
{
  const nlohmann::json config = {
      {"Problem", {{"Type", "Eigenmode"}, {"Verbose", 0}, {"Output", "unused"}}},
      {"Model", {{"Mesh", path}, {"RemoveCurvature", remove_curvature}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries", {{"PEC", {{"Attributes", {1}}}}}},
      {"Solver", {{"Eigenmode", {{"Target", 1.0}}}}}};
  IoData iodata(config, false);
  return mesh::ReadMesh(iodata, Mpi::World());
}

// Over every rank: the largest longest edge of the leaves (by their node corners, or their
// vertices without nodes) and the sum of their volumes.
std::array<double, 2> LongestEdgeAndVolume(mfem::ParMesh &mesh)
{
  std::array<double, 2> value = {0.0, 0.0};
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    value[0] = std::max(value[0], ResolutionElementLongestEdge(mesh, e));
    value[1] += mesh.GetElementVolume(e);
  }
  Mpi::GlobalMax(1, &value[0], mesh.GetComm());
  Mpi::GlobalSum(1, &value[1], mesh.GetComm());
  return value;
}

}  // namespace

TEST_CASE_METHOD(
    test::SharedTempDir,
    "IdentificationV2 walls census: A PERIODIC MESH FILE READ WITH RemoveCurvature KEEPS "
    "ITS SEAM (its discontinuous nodes kept straight: every leaf's node corners are its "
    "geometry; the walk reads no knot, the census locates every knot; without the nodes "
    "the seam's leaves span the box and the walk's knots get another edge)",
    "[identificationv2][Serial][Parallel]")
{
  for (const int order : {1, 2})
  {
    CAPTURE(order);
    mfem::Mesh periodic = PeriodicBoxXY();
    periodic.SetCurvature(order, true);
    const std::string path =
        (temp_dir / ("periodic-p" + std::to_string(order) + ".mesh")).string();
    WriteMeshOnRoot(periodic, path);
    auto straight = ReadMeshFile(path, true);
    auto as_read = ReadMeshFile(path, false);
    const mfem::GridFunction *nodes = straight->GetNodes();
    REQUIRE(nodes != nullptr);
    CHECK(nodes->FESpace()->IsDGSpace());
    CHECK(nodes->FESpace()->GetMaxElementOrder() == 1);
    const auto kept = LongestEdgeAndVolume(*straight);
    const auto read = LongestEdgeAndVolume(*as_read);
    CHECK(kept[0] == Catch::Approx(read[0]).epsilon(1.0e-12));
    CHECK(kept[1] == Catch::Approx(read[1]).epsilon(1.0e-12));
    CHECK(std::isnan(WalkedKnotUnit(*straight)));
    const auto counts = TakenAndDiffering(*straight, KnotsInLeaves(*straight, 40, 13));
    CHECK(counts[0] == 0.0);
    CHECK(counts[1] == 0.0);
  }
  mfem::Mesh seam_kept = PeriodicBoxXY();
  mfem::ParMesh seamed(MPI_COMM_WORLD, seam_kept);
  mfem::Mesh lost = PeriodicBoxXY();
  lost.SetCurvature(-1);
  mfem::ParMesh mesh(MPI_COMM_WORLD, lost);
  const double seamed_edge = LongestEdgeAndVolume(seamed)[0];
  const double lost_edge = LongestEdgeAndVolume(mesh)[0];
  CHECK(lost_edge > seamed_edge);
  CHECK(std::isfinite(WalkedKnotUnit(mesh)));
  const auto counts = TakenAndDiffering(mesh, KnotsInLeaves(mesh, 40, 13));
  CHECK(counts[1] > 0.0);
}

TEST_CASE_METHOD(
    test::SharedTempDir,
    "IdentificationV2 walls census: A MESH FILE WITHOUT A DISCONTINUOUS NODE SPACE READ "
    "WITH RemoveCurvature LOSES ITS NODES (curved continuous nodes or none: no nodes; the "
    "vertices those of the mesh written without nodes, to the rounding of the vertices the "
    "reader takes from curved nodes; the walk reads)",
    "[identificationv2][Serial][Parallel]")
{
  mfem::Mesh plain = MovedBox();
  mfem::Mesh curved = MovedBox();
  curved.SetCurvature(2);
  const std::string plain_path = (temp_dir / "box.mesh").string();
  const std::string curved_path = (temp_dir / "box-p2.mesh").string();
  WriteMeshOnRoot(plain, plain_path);
  WriteMeshOnRoot(curved, curved_path);
  auto reference = ReadMeshFile(plain_path, true);
  auto removed = ReadMeshFile(curved_path, true);
  CHECK(reference->GetNodes() == nullptr);
  CHECK(removed->GetNodes() == nullptr);
  REQUIRE(removed->GetNV() == reference->GetNV());
  const auto edge_volume = LongestEdgeAndVolume(*reference);
  double off = 0.0;
  for (int v = 0; v < reference->GetNV(); v++)
  {
    for (int d = 0; d < 3; d++)
    {
      off = std::max(off, std::abs(removed->GetVertex(v)[d] - reference->GetVertex(v)[d]));
    }
  }
  Mpi::GlobalMax(1, &off, reference->GetComm());
  CHECK(off <= 1.0e-12 * edge_volume[0]);
  CHECK(LongestEdgeAndVolume(*removed)[1] ==
        Catch::Approx(edge_volume[1]).epsilon(1.0e-12));
  CHECK(std::isfinite(WalkedKnotUnit(*removed)));
  const auto counts = TakenAndDiffering(*removed, KnotsInLeaves(*removed, 40, 13));
  CHECK(counts[0] > 0.0);
  CHECK(counts[1] == 0.0);
}

}  // namespace palace
