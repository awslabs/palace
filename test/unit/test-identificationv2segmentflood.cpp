// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2application.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2segmentflood.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;

//
// THE GENERAL SEGMENT FLOOD PINNED AGAINST THE STATION WALK (lane idv2-wire-mx, commit
// MX2b; ruling WM-R5 Q1). The station walk's flood is file-static: its pieces are seen only
// through what they make, each station's load b (every piece's t0, t1 and its values at
// PieceParameters, sorted, then AddSubSegmentLoad) and its uncovered length
// (UncoveredFraction). Both are rebuilt here from FloodSegments' pieces of the same
// sub-segments with the same seeds and compared BIT FOR BIT, on a conforming box and on a
// nonconforming refinement of it, at every rank count of the stream (1, 2, 8). The station
// fixtures are copies of test-identificationv2stations.cpp's (the box, the square section).
// This file is compiled as the station walk's unit is (no -ffp-contract=off: test/unit's
// exact list leaves it out), so that the rebuilt values' arithmetic is the station walk's.
//
namespace
{

// The device box [x0, x0 + n h] x [y0, y0 + n_y h] x [z0, z0 + n_z h] (um) in cubes of six
// tetrahedra (test-identificationv2stations.cpp's Box, without its renumbering).
struct FloodBoxSpec
{
  std::array<int, 3> n = {10, 8, 8};
  double h = 2.0;
  std::array<double, 3> low = {0.0, -8.0, -8.0};
};
mfem::Mesh FloodBox(const FloodBoxSpec &b)
{
  auto box = mfem::Mesh::MakeCartesian3D(b.n[0], b.n[1], b.n[2], mfem::Element::TETRAHEDRON,
                                         b.n[0] * b.h, b.n[1] * b.h, b.n[2] * b.h);
  for (int i = 0; i < box.GetNV(); i++)
  {
    double *x = box.GetVertex(i);
    for (int d = 0; d < 3; d++)
    {
      x[d] += b.low[d];
    }
  }
  return box;
}

// The same box with the cells whose centre lies at x < 9 um refined once, nonconforming.
mfem::Mesh FloodBoxRefined(const FloodBoxSpec &b)
{
  auto box = FloodBox(b);
  box.EnsureNCMesh(true);
  mfem::Array<mfem::Refinement> refs;
  mfem::Vector c(3);
  for (int e = 0; e < box.GetNE(); e++)
  {
    box.GetElementCenter(e, c);
    if (c(0) < 9.0)
    {
      refs.Append(mfem::Refinement(e));
    }
  }
  box.GeneralRefinement(refs, 1);
  return box;
}

// A square section wall of half-width a (test-identificationv2stations.cpp's SquareWall).
struct FloodSectionWall
{
  std::vector<double> xy, s;
  std::vector<int> group;
};
std::array<double, 2> FloodPerimeterPoint(double a, double s)
{
  s = std::fmod(s, 8.0 * a);
  if (s < 2.0 * a)
  {
    return {-a + s, -a};
  }
  if (s < 4.0 * a)
  {
    return {a, -a + (s - 2.0 * a)};
  }
  if (s < 6.0 * a)
  {
    return {a - (s - 4.0 * a), a};
  }
  return {-a, a - (s - 6.0 * a)};
}
FloodSectionWall FloodSquareWall(double a, int per_side,
                                 const std::vector<std::array<double, 3>> &contacts)
{
  std::set<double> s;
  for (int k = 0; k < 4 * per_side; k++)
  {
    s.insert(2.0 * a * k / per_side);
  }
  for (const auto &c : contacts)
  {
    s.insert(c[0]);
    s.insert(c[1]);
  }
  FloodSectionWall w;
  for (const double x : s)
  {
    const auto p = FloodPerimeterPoint(a, x);
    w.xy.insert(w.xy.end(), p.begin(), p.end());
    w.s.push_back(x);
    int g = -1;
    for (const auto &c : contacts)
    {
      g = (x >= c[0] && x <= c[1]) ? static_cast<int>(c[2]) : g;
    }
    w.group.push_back(g);
  }
  return w;
}

// A synthetic section build (test-identificationv2stations.cpp's SectionBuild with K = 0:
// the lift row alone; the walk reads the wall, not the rows).
StoredBuild FloodSectionBuild(const std::string &name, double a, int per_side)
{
  const double film = 0.1;
  const auto w = FloodSquareWall(a, per_side,
                                 {{3 * a, 3 * a + film, 1.0}, {7 * a - film, 7 * a, 0.0}});
  StoredBuild b;
  b.row.name = name;
  b.row.family = "SECTION";
  b.row.state = "BUILT";
  b.has_arrays = true;
  b.entry = {{"substrate_side", 1}};
  auto &s = b.stored;
  s.wall_dimension = 1;
  s.X = w.xy;
  s.group = w.group;
  s.groups = 2;
  const std::size_t n = w.group.size();
  for (std::size_t k = 0; k < n; k++)
  {
    s.cells.insert(s.cells.end(), {static_cast<int>(k), static_cast<int>((k + 1) % n)});
  }
  for (std::size_t k = 0; k < n; k++)
  {
    s.rows.push_back((w.group[k] == 1)   ? 1.0
                     : (w.group[k] == 0) ? 0.0
                                         : (w.xy[2 * k] + a) / (2 * a));
  }
  s.row_kind = {StoredRowKind::kLift};
  s.row_group = {1};
  s.responses.push_back({0, "SA", {1.0e-18}, std::nullopt});
  b.prepared = PrepareStoredEntry(s);
  return b;
}

SectionStretch FloodStretch(std::int64_t owner, const std::string &build,
                            std::vector<double> polyline, double xi0, double xi1, int metal,
                            int substrate, std::vector<std::vector<double>> groups)
{
  SectionStretch s;
  s.owner = owner;
  s.build = build;
  s.polyline = std::move(polyline);
  s.xi0 = xi0;
  s.xi1 = xi1;
  s.metal_side = metal;
  s.substrate_side = substrate;
  s.group_points = std::move(groups);
  return s;
}

// One run of the station walk (test-identificationv2stations.cpp's RunStations; R = 1 um,
// the mesh in um): the blocks, the stations, the field g in H1 of `order` on closed
// uniform nodes, the application.
struct FloodStationRun
{
  std::vector<int> blocks;
  std::vector<StretchStations> stations;
  std::vector<StretchApplication> apps;
};
FloodStationRun FloodRunStations(mfem::ParMesh &mesh,
                                 const std::vector<SectionStretch> &stretches,
                                 const HeldEntries &held, const mfem::ParGridFunction &u,
                                 int order)
{
  FloodStationRun run;
  const double R = 1.0, tau = kInFaceToleranceOverR * R;
  run.blocks = OwnerBlocks(StretchWork(stretches, R), Mpi::Size(mesh.GetComm()));
  run.stations = StationsOnMesh(mesh, stretches, run.blocks, order, 1.0, tau);
  const std::array<const mfem::ParGridFunction *, 1> fields = {&u};
  const std::array<double, 1> excitation = {1.0};
  run.apps = ApplySectionsAtStations(mesh, stretches, run.blocks, run.stations, held,
                                     fields, excitation, {tau, kDeltaOutOverR * R, 1.0});
  return run;
}

// THE REBUILD: per application of this rank (a) and station (j) the load b and the
// uncovered length (um) from FloodSegments' pieces of the station walk's own sub-segments
// (FrameOfStation, PlacedKnot, the placed inward normal as m, SubSegmentSeeds located),
// each piece's values at PieceParameters on its cell's rank, sorted on the owner by (t0,
// t1, values) and assembled by AddSubSegmentLoad, as ApplySectionsAtStations does.
struct FloodStation
{
  std::vector<double> load;
  double uncovered = 0.0;
};
std::vector<std::vector<FloodStation>>
RebuiltStations(mfem::ParMesh &mesh, const std::vector<SectionStretch> &stretches,
                const FloodStationRun &run, const HeldEntries &held,
                const mfem::ParGridFunction &u, double &pieces)
{
  MPI_Comm comm = mesh.GetComm();
  const int size = Mpi::Size(comm);
  const int order = u.ParFESpace()->GetMaxElementOrder();
  const double R = 1.0, tau = kInFaceToleranceOverR * R, delta_out = kDeltaOutOverR * R;
  std::vector<std::vector<WallSubSegment>> subs(run.apps.size());
  std::vector<std::size_t> base(run.apps.size() + 1, 0);
  std::vector<double> length, points;
  std::vector<std::size_t> seed_of;
  std::vector<FloodSegment> segments;
  for (std::size_t a = 0; a < run.apps.size(); a++)
  {
    base[a + 1] = base[a];
    const auto &app = run.apps[a];
    if (!app.fallback.empty())
    {
      continue;
    }
    const auto &s = stretches[app.stretch];
    const auto &b = held.builds.at(s.build);
    const int s_z = SectionStationSz(s.substrate_side);  // the walk's one definition (D8)
    const auto &xy = b.stored.X;
    const std::size_t n = xy.size() / 2;
    subs[a] = WallSubSegments(xy, b.stored.group);
    for (const auto &station : run.stations[app.stretch].stations)
    {
      const auto frame = FrameOfStation(station, s.metal_side, s_z);
      for (const auto &sub : subs[a])
      {
        const std::size_t last = (sub.first + sub.segments) % n;
        Point3 inward;
        for (int c = 0; c < 3; c++)
        {
          inward[c] = sub.inward[0] * frame.normal[c] + sub.inward[1] * frame.up[c];
        }
        const auto p0 = PlacedKnot(frame, &xy[2 * sub.first], 1.0),
                   p1 = PlacedKnot(frame, &xy[2 * last], 1.0);
        for (const auto &x : SubSegmentSeeds(p0, p1, inward, tau))
        {
          points.insert(points.end(), x.begin(), x.end());
          seed_of.push_back(segments.size());
        }
        length.push_back(std::hypot(xy[2 * last] - xy[2 * sub.first],
                                    xy[2 * last + 1] - xy[2 * sub.first + 1]));
        segments.push_back({p0, p1, inward});
        base[a + 1]++;
      }
    }
  }
  WalkMesh walk(mesh);
  const auto seeds = LocateFloodSeeds(mesh, points, seed_of);
  const auto flooded = FloodSegments(walk, segments, seeds, delta_out);
  std::vector<std::vector<double>> to(size);
  for (const auto &item : flooded)
  {
    for (const auto &[cell, piece] : item.pieces)
    {
      auto &r = to[item.owner];
      r.insert(r.end(), {double(item.id), piece.t0, piece.t1});
      for (const double t : PieceParameters(piece.t0, piece.t1, order))
      {
        const auto ip = ExtendedReference(mesh, cell,
                                          {item.p0[0] + t * (item.p1[0] - item.p0[0]),
                                           item.p0[1] + t * (item.p1[1] - item.p0[1]),
                                           item.p0[2] + t * (item.p1[2] - item.p0[2])});
        r.push_back(u.GetValue(cell, ip));
      }
      pieces += 1.0;
    }
  }
  const auto from = Exchange(std::move(to), comm);
  const std::size_t record = 3 + static_cast<std::size_t>(order) + 1;
  std::vector<std::vector<std::vector<double>>> held_pieces(segments.size());
  for (const auto &r : from)
  {
    for (std::size_t k = 0; k + record <= r.size(); k += record)
    {
      held_pieces.at(static_cast<std::size_t>(r[k]))
          .emplace_back(r.begin() + k + 1, r.begin() + k + record);
    }
  }
  std::vector<std::vector<FloodStation>> out(run.apps.size());
  for (std::size_t a = 0; a < run.apps.size(); a++)
  {
    if (subs[a].empty())
    {
      continue;
    }
    const auto &b = held.builds.at(stretches[run.apps[a].stretch].build);
    const std::size_t n = b.stored.X.size() / 2, per = subs[a].size();
    out[a].resize((base[a + 1] - base[a]) / per);
    for (std::size_t j = 0; j < out[a].size(); j++)
    {
      out[a][j].load.assign(n, 0.0);
      for (std::size_t q = 0; q < per; q++)
      {
        const std::size_t id = base[a] + j * per + q;
        auto &p = held_pieces[id];
        std::sort(p.begin(), p.end());
        std::vector<PieceValues> pv;
        for (const auto &x : p)
        {
          pv.push_back({x[0], x[1], std::vector<double>(x.begin() + 2, x.end())});
        }
        AddSubSegmentLoad(subs[a][q], n, length[id], pv, order, out[a][j].load);
        out[a][j].uncovered += UncoveredFraction(pv) * length[id];
      }
    }
  }
  return out;
}

// A field of the point in um written into H1 of `order` on closed uniform nodes.
double FloodQuartic(const mfem::Vector &x)
{
  return 0.25 + 0.125 * x(0) - 0.0625 * x(1) * x(2) + 0.03125 * x(0) * x(0) * x(1) * x(2);
}

}  // namespace

TEST_CASE("IdentificationV2 segment flood: the station walk's pieces rebuilt bit for bit "
          "(WM-R5 Q1)",
          "[identificationv2][Serial][Parallel]")
{
  // The box [0, 20] x [-8, 8]^2 um in cubes of 2 um, as made and with its cells at x < 9
  // refined once (nonconforming); a quartic potential in H1 of order 3; the four stretches
  // of the station test's T-QUAD (along x on the mesh's edge line, off every node line with
  // the metal on the right and a mirrored substrate, along y, and a wall of half-width 2 um
  // whose four sides lie IN the box's face planes: the exactly-once rule of a segment in a
  // face). Every station's load b and uncovered length from FloodSegments' pieces equal the
  // station walk's bit for bit, at this rank count. Would fail (not planted): the frame's
  // third direction (m x d) dropped in the general flood: the in-face wall's pieces move.
  HeldEntries held;
  held.builds.emplace("sec", FloodSectionBuild("sec", 3.0, 6));
  held.builds.emplace("in-face", FloodSectionBuild("in-face", 2.0, 4));
  REQUIRE(held.builds.at("sec").prepared.accepted);
  REQUIRE(held.builds.at("in-face").prepared.accepted);
  const std::vector<SectionStretch> stretches = {
      FloodStretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1,
                   {{10, -5, 0}, {10, 5, 0}}),
      FloodStretch(3, "sec", {2, 1, 1, 18, 1, 1}, 0.5, 15.5, -1, -1,
                   {{9, 4, 1}, {9, -2, 1}}),
      FloodStretch(5, "sec", {4, -5, 2, 4, 5, 2}, 0.0, 10.0, 1, 1, {{7, 0, 2}, {1, 0, 2}}),
      FloodStretch(6, "in-face", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1,
                   {{10, -5, 0}, {10, 5, 0}})};
  const FloodBoxSpec spec;
  const int order = 3;
  for (const bool refined : {false, true})
  {
    CAPTURE(refined);
    auto serial = refined ? FloodBoxRefined(spec) : FloodBox(spec);
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
    mfem::H1_FECollection fec(order, 3, mfem::BasisType::ClosedUniform);
    mfem::ParFiniteElementSpace fes(&mesh, &fec);
    mfem::ParGridFunction u(&fes);
    mfem::FunctionCoefficient potential(FloodQuartic);
    u.ProjectCoefficient(potential);
    const auto run = FloodRunStations(mesh, stretches, held, u, order);
    double counts[4] = {0.0, 0.0, 0.0, 0.0};  // stations, pieces, differing, fallbacks
    const auto rebuilt = RebuiltStations(mesh, stretches, run, held, u, counts[1]);
    for (std::size_t a = 0; a < run.apps.size(); a++)
    {
      counts[3] += run.apps[a].fallback.empty() ? 0.0 : 1.0;
      for (std::size_t j = 0; j < run.apps[a].stations.size(); j++)
      {
        const auto &rec = run.apps[a].stations[j];
        // Q3 (ruling WR-R58): a served station's load is emptied once its K-vector is
        // formed from it: the rebuilt load's K-vector (ProjectWallLoad at the application's
        // group potentials, as the walk) is compared bit for bit with the walk's in its
        // place.
        const auto &b = held.builds.at(stretches[run.apps[a].stretch].build);
        const auto want = j < rebuilt[a].size()
                              ? ProjectWallLoad(b.stored, b.prepared, rebuilt[a][j].load,
                                                run.apps[a].groups.at(0).potential)
                              : std::vector<double>{};
        const auto &got = rec.fields.at(0).amplitudes;
        const bool same = j < rebuilt[a].size() && rec.fields.at(0).load.empty() &&
                          got == want && rec.uncovered == rebuilt[a][j].uncovered;
        // On a difference, the first four are printed with their largest one.
        if (j < rebuilt[a].size() && counts[2] < 4.0 && !same)
        {
          double d = 0.0, big = 0.0;
          for (std::size_t k = 0; k < got.size() && k < want.size(); k++)
          {
            d = std::max(d, std::abs(got[k] - want[k]));
            big = std::max(big, std::abs(got[k]));
          }
          std::printf(
              "DIAG a %zu stretch %zu j %zu: uncovered %.17g / %.17g, K-vector %zu / %zu, "
              "max diff %.3e of %.3e\n",
              a, run.apps[a].stretch, j, rec.uncovered, rebuilt[a][j].uncovered, got.size(),
              want.size(), d, big);
        }
        counts[0] += 1.0;
        counts[2] += same ? 0.0 : 1.0;
      }
    }
    Mpi::GlobalSum(4, counts, MPI_COMM_WORLD);
    CHECK(counts[0] > 0.0);
    CHECK(counts[1] > counts[0]);
    CHECK(counts[2] == 0.0);
    CHECK(counts[3] == 0.0);
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      std::printf(
          "IDV2 SEGMENT FLOOD PIN (%s, %d ranks): %.0f stations, %.0f pieces rebuilt "
          "from the general flood: %.0f differ from the station walk\n",
          refined ? "nonconforming" : "conforming", Mpi::Size(MPI_COMM_WORLD), counts[0],
          counts[1], counts[2]);
    }
  }
}
