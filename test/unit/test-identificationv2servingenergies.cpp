// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "identificationv2checkedentriestesting.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// The mesh side's test store (round 6's O4 window w0003 with one group and S7 window w0017
// with three, converted in the device frame: their reading pair is (0, 0)).
fs::path EnergiesStore()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
}
const std::string kOneGroup =
    "3d/95b013290e4146c7b96c48e0a67f52d83a42963ccac2a7774c2cbb165a20ba7c/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";
const std::string kThreeGroups =
    "3d/130982106ee64d7606e4775b74b0d5be89dd7f6b6d4f62a9f417557fa38611e5/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";

StoreReadOptions Options()
{
  StoreReadOptions options;
  options.developer = true;
  return options;
}

// The device box [-30, 30]^3 um, n^3 cubes in tetrahedra.
mfem::Mesh DeviceBox(int n)
{
  auto mesh =
      mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::TETRAHEDRON, 60.0, 60.0, 60.0);
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    double *x = mesh.GetVertex(v);
    for (int d = 0; d < 3; d++)
    {
      x[d] -= 30.0;
    }
  }
  return mesh;
}

// Two potentials of degree 4 about V_ref = 0.37 V: part 0 is 0.37 V on the sheet planes of
// the placements (z = 0 and z = 1.5 um: every group's SHEET contacts read one potential, as
// on prescribed metal, so the round-off bar of ruling WR-R83 passes them) and varies off
// them; part 1 varies by about 1.7 V a um in plane (CONDUCTORS on every entry, the
// three-group entry's small contact sets too).
double Potential(const mfem::Vector &x, double c)
{
  const double u = x(0) / 30.0, v = x(1) / 30.0, w = x(2) / 30.0;
  if (c < 1.0)
  {
    return 0.37 + c * 400.0 * w * (w - 0.05) * (u * u - 0.5 * v + 0.3);
  }
  return 0.37 +
         c * (u * u * v - 0.5 * v * w * w + 0.25 * u * u * u * u + 0.3 * w - 0.2 * u);
}
constexpr std::array<double, 2> kScales = {0.002, 50.0};

// A served owner of a converted build placed at frame M with its stored plan centre at d
// and its sheet at z (page H2): one candidate, the lookup's frame composed, its stretch the
// stored sub-slots' polylines (each one polyline) unless `stretch` is given.
ServedPlacement Served(std::int64_t owner, const std::string &build, HeldEntries &held,
                       std::array<double, 4> M, std::array<double, 2> d, double z = 0.0)
{
  std::vector<std::string> names = {build};  // HoldEntries holds exactly its names
  for (const auto &[name, kept] : held.builds)
  {
    if (name != build)
    {
      names.push_back(name);
    }
  }
  HoldEntries(held, EnergiesStore(), ReadStoreIndex(EnergiesStore(), Options()), names,
              Options());
  const StoredBuild &b = held.builds.at(build);
  const auto &X = b.stored.X;
  std::array<double, 2> lo = {X[0], X[1]}, hi = lo;
  for (std::size_t v = 0; v < X.size() / 3; v++)
  {
    for (int k = 0; k < 2; k++)
    {
      lo[k] = std::min(lo[k], X[3 * v + k]), hi[k] = std::max(hi[k], X[3 * v + k]);
    }
  }
  const std::array<double, 2> c = {0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])};
  ServedCandidate sc;
  Placement &p = sc.placement;
  p.owner = owner, p.build = build, p.reading = {0, 0}, p.frame = M, p.z = z;
  p.origin = {d[0] - (c[0] * M[0] + c[1] * M[2]), d[1] - (c[0] * M[1] + c[1] * M[3])};
  p.candidates.push_back({build, p.reading});
  sc.placed = ComposePlacedFrame(p, p.reading, b).value();
  for (const auto &s : b.stored.sub_slots)
  {
    sc.stretch.push_back(s.polyline);
  }
  ServedPlacement sp;
  sp.owner = owner;
  sp.candidates.push_back(std::move(sc));
  return sp;
}

// THE KNOWN ANSWER of one applied placement at the potential g (T17-e by the run): the load
// by MFEM's degree-10 rule on each placed stored triangle (exact for g phi of degree 5),
// the groups read from g at the placed vertices, a and the energies by the array core.
PlacementField KnownAnswer(const StoredBuild &b, const ServedPlacement &sp,
                           const std::function<double(const mfem::Vector &)> &g,
                           double excitation)
{
  const ServedCandidate &c = sp.candidates.at(static_cast<std::size_t>(sp.taken));
  const auto &X = b.stored.X;
  const auto &T = b.stored.cells;
  const auto place = [&](std::size_t v)
  {
    const auto p = PlacedPoint(c.placed, X.data() + 3 * v);
    mfem::Vector x(3);
    x(0) = p[0], x(1) = p[1], x(2) = p[2];
    return x;
  };
  std::vector<double> load(X.size() / 3, 0.0), at(X.size() / 3, 0.0);
  for (std::size_t v = 0; v < at.size(); v++)
  {
    at[v] = g(place(v));
  }
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, 10);
  for (std::size_t t = 0; t < T.size() / 3; t++)
  {
    std::array<mfem::Vector, 3> v;
    for (int k = 0; k < 3; k++)
    {
      v[k] = place(static_cast<std::size_t>(T[3 * t + k]));
    }
    const double e1[3] = {v[1](0) - v[0](0), v[1](1) - v[0](1), v[1](2) - v[0](2)},
                 e2[3] = {v[2](0) - v[0](0), v[2](1) - v[0](1), v[2](2) - v[0](2)};
    const double area =
        0.5 * std::hypot(e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2],
                         e1[0] * e2[1] - e1[1] * e2[0]);
    for (int i = 0; i < rule.GetNPoints(); i++)
    {
      const auto &ip = rule.IntPoint(i);
      const double l[3] = {1.0 - ip.x - ip.y, ip.x, ip.y};
      mfem::Vector x(3);
      for (int d = 0; d < 3; d++)
      {
        x(d) = l[0] * v[0](d) + l[1] * v[1](d) + l[2] * v[2](d);
      }
      const double wg = 2.0 * ip.weight * area * g(x);
      for (int k = 0; k < 3; k++)
      {
        load[static_cast<std::size_t>(T[3 * t + k])] += wg * l[k];
      }
    }
  }
  PlacementField pf;
  pf.groups = ReadGroupPotentials(b, at, excitation);
  if (!pf.groups.conductors)
  {
    pf.amplitudes = ProjectWallLoad(b.stored, b.prepared, load, pf.groups.potential);
    pf.energies = OwnedSlotEnergies(b.stored, pf.amplitudes, sp.sub_slots);
  }
  return pf;
}

// The two parts' fields in H1 of order 4 on `mesh` (each potential written exactly), on
// Gauss-Lobatto nodes or on closed uniform ones (on the box's integer vertices every node
// then has the same coordinates, so the same value, from each cell that holds it).
struct DeviceFields
{
  mfem::H1_FECollection fec;
  mfem::ParFiniteElementSpace fes;
  std::vector<std::unique_ptr<mfem::ParGridFunction>> parts;
  std::vector<const mfem::ParGridFunction *> pointers;
  explicit DeviceFields(mfem::ParMesh &mesh, int basis = mfem::BasisType::GaussLobatto,
                        double um_per_unit = 1.0)
    : fec(4, 3, basis), fes(&mesh, &fec)
  {
    for (const double c : kScales)
    {
      mfem::FunctionCoefficient coefficient(
          [c, um_per_unit](const mfem::Vector &x)
          {
            mfem::Vector um(x);
            um *= um_per_unit;
            return Potential(um, c);
          });
      parts.push_back(std::make_unique<mfem::ParGridFunction>(&fes));
      parts.back()->ProjectCoefficient(coefficient);
      pointers.push_back(parts.back().get());
    }
  }
};

ServingSettings Settings()
{
  ServingSettings s;
  s.t_um = kMatchingToleranceR * 1.9;
  s.walk.tau = kInFaceToleranceOverR * 1.9;
  s.walk.delta_out = kDeltaOutOverR * 1.9;
  return s;
}

// `s` with this process's node of `comm` (NodeMapOf's; collective): the stored models'
// serving reads it (ServingSettings::node).
ServingSettings OnItsNode(ServingSettings s, MPI_Comm comm)
{
  s.node = NodeMapOf(comm).node.at(static_cast<std::size_t>(Mpi::Rank(comm)));
  return s;
}

// The largest difference of two parts' amplitudes and energies, relative to the largest
// amplitude and energy of `y` (infinite where their CONDUCTORS or sizes differ).
double Worst(const PlacementField &x, const PlacementField &y)
{
  if (x.groups.conductors != y.groups.conductors ||
      x.amplitudes.size() != y.amplitudes.size() || x.energies.size() != y.energies.size())
  {
    return INFINITY;
  }
  double worst = 0.0, a_scale = 0.0, e_scale = 0.0;
  for (std::size_t i = 0; i < y.amplitudes.size(); i++)
  {
    a_scale = std::max(a_scale, std::abs(y.amplitudes[i]));
  }
  for (std::size_t i = 0; i < y.energies.size(); i++)
  {
    e_scale = std::max(e_scale, std::abs(y.energies[i].energy));
    if (x.energies[i].type != y.energies[i].type)
    {
      return INFINITY;
    }
  }
  for (std::size_t i = 0; i < y.amplitudes.size(); i++)
  {
    worst = std::max(worst, std::abs(x.amplitudes[i] - y.amplitudes[i]) / a_scale);
  }
  for (std::size_t i = 0; i < y.energies.size(); i++)
  {
    worst =
        std::max(worst, std::abs(x.energies[i].energy - y.energies[i].energy) / e_scale);
  }
  return worst;
}

// A placement's record flattened (owner, cause, drive, per part: CONDUCTORS, then the
// amplitudes and energies with their counts), to gather the ranks' blocks on the root.
void Flatten(std::int64_t owner, const PlacementServing &s, std::vector<double> &out)
{
  out.insert(out.end(),
             {static_cast<double>(owner), static_cast<double>(s.by),
              static_cast<double>(s.drive), static_cast<double>(s.fields.size())});
  for (const auto &f : s.fields)
  {
    out.push_back(f.groups.conductors ? 1.0 : 0.0);
    out.push_back(static_cast<double>(f.amplitudes.size()));
    out.insert(out.end(), f.amplitudes.begin(), f.amplitudes.end());
    out.push_back(static_cast<double>(f.energies.size()));
    for (const auto &e : f.energies)
    {
      out.push_back(e.energy);
    }
  }
}

// The flattened records on the root by owner (each owner's record a vector).
std::map<std::int64_t, std::vector<double>> ByOwner(const std::vector<double> &all)
{
  std::map<std::int64_t, std::vector<double>> out;
  for (std::size_t at = 0; at < all.size();)
  {
    const std::size_t from = at;
    const auto parts = static_cast<std::size_t>(all[at + 3]);
    at += 4;
    for (std::size_t f = 0; f < parts; f++)
    {
      at += 1;
      at += 1 + static_cast<std::size_t>(all[at]);
      at += 1 + static_cast<std::size_t>(all[at]);
    }
    out[static_cast<std::int64_t>(all[from])].assign(all.begin() + from, all.begin() + at);
  }
  return out;
}

// One owner's flattened record read back: its cause, drive and parts (types unnamed).
PlacementServing Unflatten(const std::vector<double> &r)
{
  PlacementServing s;
  s.by = static_cast<ServedBy>(static_cast<int>(r.at(1)));
  s.drive = static_cast<std::size_t>(r.at(2));
  std::size_t at = 4;
  for (std::size_t f = 0; f < static_cast<std::size_t>(r.at(3)); f++)
  {
    PlacementField &pf = s.fields.emplace_back();
    pf.groups.conductors = r.at(at++) != 0.0;
    const auto na = static_cast<std::size_t>(r.at(at++));
    pf.amplitudes.assign(r.begin() + at, r.begin() + at + na);
    at += na;
    const auto ne = static_cast<std::size_t>(r.at(at++));
    for (std::size_t e = 0; e < ne; e++)
    {
      pf.energies.push_back({"", r.at(at++)});
    }
  }
  return s;
}

// The largest Worst of two owners' records over their parts (infinite where the cause,
// drive or part count differ).
double WorstRecord(const std::vector<double> &x, const std::vector<double> &y)
{
  const auto a = Unflatten(x), b = Unflatten(y);
  if (a.by != b.by || a.drive != b.drive || a.fields.size() != b.fields.size())
  {
    return INFINITY;
  }
  double worst = 0.0;
  for (std::size_t f = 0; f < a.fields.size(); f++)
  {
    worst = std::max(worst, a.fields[f].amplitudes.empty()
                                ? (b.fields[f].amplitudes.empty() ? 0.0 : INFINITY)
                                : Worst(a.fields[f], b.fields[f]));
  }
  return worst;
}

const std::array<double, 4> kI = {1.0, 0.0, 0.0, 1.0}, kTurn = {0.0, 1.0, -1.0, 0.0},
                            kMirror = {1.0, 0.0, 0.0, -1.0};

}  // namespace

TEST_CASE("IdentificationV2 serving ENERGIES BY KNOWN ANSWER: a block's stored models "
          "through the run's path; DRIVE, SLOTS, STAMP; CONDUCTORS at one part of two",
          "[identificationv2][Serial]")
{
  HeldEntries held;
  std::vector<ServedPlacement> block = {
      Served(0, kOneGroup, held, kI, {0.0, 0.0}),
      Served(1, kThreeGroups, held, kTurn, {5.0, -3.0}),
      Served(2, kOneGroup, held, kMirror, {-4.0, 6.0}, 1.5),
      Served(3, kThreeGroups, held, kI, {500.0, 0.0}),
      Served(4, kOneGroup, held, kI, {0.0, 0.0}),
      Served(5, kOneGroup, held, kI, {0.0, 0.0})};
  // Owner 3 lies outside the device (DRIVE); owner 4's stretch starts 3 t after its first
  // sub-slot's start (an EXCESS of 3 t: SLOTS); owner 5's one candidate is not listed
  // (LISTING: none passes, STAMP).
  const double t = Settings().t_um;
  auto &line = block[4].candidates[0].stretch.front();
  const double d[3] = {line[3] - line[0], line[4] - line[1], line[5] - line[2]};
  const double L = std::hypot(d[0], d[1], d[2]);
  REQUIRE(L > 4.0 * t);
  for (int k = 0; k < 3; k++)
  {
    line[k] += 3.0 * t * d[k] / L;
  }
  block[5].candidates[0].placement.candidates[0].build = "3d/not-listed";
  auto serial = DeviceBox(6);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  DeviceFields fields(mesh);
  const std::vector<double> excitation = {1.0, 1.0};
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const auto out =
      ServeStoredModels(mesh, block, held, EnergiesStore(), index, Options(),
                        fields.pointers, excitation, OnItsNode(Settings(), mesh.GetComm()));
  REQUIRE(out.size() == block.size());
  for (std::size_t p = 0; p < 3; p++)
  {
    CAPTURE(p);
    CHECK(out[p].by == ServedBy::kStoredModel);
    CHECK(out[p].word.empty());
    CHECK(out[p].drive == 0);
    CHECK(block[p].taken == 0);
    CHECK(!block[p].sub_slots.empty());
    CHECK(block[p].uncovered <= 1.0e-12);
    REQUIRE(out[p].fields.size() == 2);
    const auto &b = held.builds.at(block[p].candidates[0].placement.build);
    const auto known = KnownAnswer(
        b, block[p], [](const mfem::Vector &x) { return Potential(x, kScales[0]); }, 1.0);
    REQUIRE(!known.groups.conductors);
    CHECK(std::abs(out[p].fields[0].groups.potential[0] - 0.37) < 0.01);  // V_ref
    CHECK(!out[p].fields[0].energies.empty());
    const double worst = Worst(out[p].fields[0], known);
    INFO("the largest relative difference to the known answer: " << worst);
    CHECK(worst <= 1.0e-10);
    CHECK(out[p].fields[1].groups.conductors);
    CHECK(out[p].fields[1].amplitudes.empty());
    CHECK(out[p].fields[1].energies.empty());
  }
  CHECK(out[1].fields[0].groups.potential.size() == 3);  // the lifts' groups read
  CHECK(out[3].by == ServedBy::kSectionDrive);
  CHECK(out[3].word == kDriveWord);
  CHECK(out[3].drive > 0);
  CHECK(out[3].fields.empty());
  CHECK(out[4].by == ServedBy::kSectionSlots);
  CHECK(out[4].word == kSubSlotRefusalReason);
  CHECK(std::abs(block[4].excess[0] - 3.0 * t) <= 1.0e-9);
  CHECK(out[4].fields.empty());
  CHECK(out[5].by == ServedBy::kRaw);
  CHECK(out[5].word == "STAMP");
  CHECK(out[5].passed_over == std::vector<std::string>{"LISTING"});
  CHECK(block[5].taken == -1);
  // A frame composed again that differs from the lookup's by one ulp: a named stop.
  std::vector<ServedPlacement> bad = {Served(0, kOneGroup, held, kI, {0.0, 0.0})};
  auto &origin = bad[0].candidates[0].placed.origin[0];
  origin = std::nextafter(origin, INFINITY);
  CHECK_THROWS_AS(ServeStoredModels(mesh, bad, held, EnergiesStore(), index, Options(),
                                    fields.pointers, excitation,
                                    OnItsNode(Settings(), mesh.GetComm())),
                  std::runtime_error);
}

TEST_CASE("IdentificationV2 serving THE MESH'S UNIT: a mesh in another length unit serves "
          "the same amplitudes and energies",
          "[identificationv2][Serial]")
{
  // A run's mesh is in Palace's nondimensional unit (one unit = L_c um), the stored walls
  // in um: the walk's loads are integrals over the placed triangles in the mesh's unit, the
  // stored gauge and basis in um^2. The same device in um and in units of 7.5 um (its
  // potentials the same functions of the point in um; the walk's tolerances in the mesh's
  // unit) serves the same values.
  const double unit = 7.5;
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const std::vector<double> excitation = {1.0, 1.0};
  std::vector<std::vector<PlacementServing>> out;
  for (const double s : {1.0, unit})
  {
    HeldEntries held;
    std::vector<ServedPlacement> block = {
        Served(0, kOneGroup, held, kI, {0.0, 0.0}),
        Served(1, kThreeGroups, held, kTurn, {5.0, -3.0}),
        Served(2, kOneGroup, held, kMirror, {-4.0, 6.0}, 1.5)};
    auto serial = DeviceBox(6);
    for (int v = 0; v < serial.GetNV(); v++)
    {
      double *x = serial.GetVertex(v);
      for (int d = 0; d < 3; d++)
      {
        x[d] /= s;
      }
    }
    mfem::ParMesh mesh(MPI_COMM_SELF, serial);
    DeviceFields fields(mesh, mfem::BasisType::GaussLobatto, s);
    ServingSettings settings = OnItsNode(Settings(), mesh.GetComm());
    settings.length_scale = 1.0 / s;
    settings.walk.tau /= s;
    settings.walk.delta_out /= s;
    out.push_back(ServeStoredModels(mesh, block, held, EnergiesStore(), index, Options(),
                                    fields.pointers, excitation, settings));
  }
  REQUIRE(out[0].size() == out[1].size());
  for (std::size_t p = 0; p < out[0].size(); p++)
  {
    CAPTURE(p);
    REQUIRE(out[0][p].by == ServedBy::kStoredModel);
    REQUIRE(out[1][p].by == ServedBy::kStoredModel);
    REQUIRE(out[1][p].fields.size() == 2);
    CHECK(!out[0][p].fields[0].energies.empty());
    CHECK(Worst(out[1][p].fields[0], out[0][p].fields[0]) <= 1.0e-9);
  }
}

TEST_CASE("IdentificationV2 serving CHUNKS AND RANKS: a block's values at every rank "
          "count, with and without Nodes, in chunks of one placement or of all",
          "[identificationv2][Serial][Parallel]")
{
  HeldEntries all;
  const std::vector<ServedPlacement> placements = {
      Served(0, kOneGroup, all, kI, {0.0, 0.0}),
      Served(1, kThreeGroups, all, kTurn, {5.0, -3.0}),
      Served(2, kOneGroup, all, kMirror, {-4.0, 6.0}, 1.5),
      Served(3, kThreeGroups, all, kI, {500.0, 0.0}),
      Served(4, kThreeGroups, all, kMirror, {-6.0, -2.0})};
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const std::vector<double> excitation = {1.0, 1.0};
  const auto serve = [&](mfem::ParMesh &mesh, std::vector<ServedPlacement> block,
                         std::int64_t budget, int basis = mfem::BasisType::GaussLobatto,
                         ChunkRounds *rounds = nullptr)
  {
    DeviceFields fields(mesh, basis);
    HeldEntries held;
    auto settings = OnItsNode(Settings(), mesh.GetComm());
    settings.triangle_budget = budget;
    std::size_t calls = 0, members = 0, last = 0;  // the second consumer's view
    const auto out = ServeStoredModels(
        mesh, block, held, EnergiesStore(), index, Options(), fields.pointers, excitation,
        settings,
        [&](const WalkedChunk &chunk)
        {
          calls++, members += chunk.members.size();
          CHECK(chunk.placements.size() == chunk.members.size());
          CHECK(chunk.serving.size() == block.size());  // WR-R7: the block's records
          for (const std::size_t i : chunk.members)     // set before the consumer is called
          {
            CHECK((chunk.serving[i].drive > 0 || !chunk.serving[i].fields.empty()));
          }
          if (chunk.last)  // once, after the last chunk: no member; the records writable
          {
            last++;
            CHECK(chunk.members.empty());
            (!chunk.serving.empty()) ? chunk.serving[0].passed_over.push_back("HOOK")
                                     : void();
          }
          if (!chunk.members.empty())
          {
            CHECK(chunk.located.offsets.size() == chunk.members.size() + 1);
            CHECK(chunk.walked.offsets.size() == chunk.members.size() + 1);
          }
          CHECK((budget > 1 || chunk.members.size() <= 1));
        },
        rounds);
    std::size_t applied = 0;
    for (const auto &o : out)
    {
      applied +=
          (o.by == ServedBy::kStoredModel || o.by == ServedBy::kSectionDrive) ? 1 : 0;
    }
    CHECK(members == applied);  // every applied placement in one chunk, DRIVE's too
    if (rounds != nullptr)  // the rounds told: the walk calls; the placements above budget
    {
      double walked = static_cast<double>(members);
      Mpi::GlobalSum(1, &walked, mesh.GetComm());
      CHECK(rounds->rounds == static_cast<double>(calls - 1));  // and the last call
      CHECK(rounds->above == ((budget == 1) ? walked : 0.0));
    }
    CHECK(calls >= ((members > 0) ? 1u : 0u));
    CHECK(last == 1);
    CHECK((out.empty() || out[0].passed_over.back() == "HOOK"));
    std::vector<double> flat;
    for (std::size_t p = 0; p < block.size(); p++)
    {
      Flatten(block[p].owner, out[p], flat);
    }
    return Mpi::GatherLarge(flat, 0, mesh.GetComm());
  };
  auto whole_serial = DeviceBox(6);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = ByOwner(serve(whole, placements, kServingTriangleBudget));
  const auto uniform = ByOwner(
      serve(whole, placements, kServingTriangleBudget, mfem::BasisType::ClosedUniform));
  REQUIRE(reference.size() == placements.size());
  const int np = Mpi::Size(MPI_COMM_WORLD), rank = Mpi::Rank(MPI_COMM_WORLD);
  std::vector<std::int64_t> work;
  for (const auto &p : placements)
  {
    work.push_back(static_cast<std::int64_t>(
        all.builds.at(p.candidates[0].placement.build).stored.cells.size() / 3));
  }
  const auto rank_of = OwnerBlocks(work, np);
  std::vector<ServedPlacement> block;
  for (std::size_t i = 0; i < placements.size(); i++)
  {
    if (rank_of[i] == rank)
    {
      block.push_back(placements[i]);
    }
  }
  for (const bool nodes : {false, true})
  {
    CAPTURE(np, nodes);
    auto serial = DeviceBox(6);
    if (nodes)
    {
      serial.EnsureNodes();  // as Palace's LoadMesh, before partitioning
    }
    mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
    const auto one_chunk = serve(mesh, block, kServingTriangleBudget);
    const auto chunked = serve(mesh, block, 1);  // each placement a chunk of its own
    // The rounds told: budget 1, every walked placement above it, a round each (the rank
    // with the most); the settings' budget, none above, one round.
    ChunkRounds one, all_once;
    serve(mesh, block, 1, mfem::BasisType::GaussLobatto, &one);
    serve(mesh, block, kServingTriangleBudget, mfem::BasisType::GaussLobatto, &all_once);
    CHECK((one.rounds >= 1.0 && one.above >= 1.0));
    CHECK((all_once.rounds == 1.0 && all_once.above == 0.0));
    // WR-R6 (a): a field of the same bits at every node gives the same bits at every rank
    // count (the serving's sums are partition-free given the point values).
    const auto bits =
        serve(mesh, block, kServingTriangleBudget, mfem::BasisType::ClosedUniform);
    if (rank == 0)
    {
      CHECK(ByOwner(bits) == uniform);
    }
    if (rank != 0)
    {
      continue;
    }
    CHECK(chunked == one_chunk);  // bit for bit
    const auto got = ByOwner(one_chunk);
    REQUIRE(got.size() == reference.size());
    for (const auto &[owner, record] : reference)
    {
      CAPTURE(owner);
      REQUIRE(got.contains(owner));
      const double worst = WorstRecord(got.at(owner), record);
      INFO("the largest relative difference to one rank's: " << worst);
      CHECK(worst <= 1.0e-11);
    }
  }
}

TEST_CASE("IdentificationV2 serving THE PASS-OVER: each candidate by its own word; none "
          "anchored (NO-SHARED-GROUP): its own runs, never raw",
          "[identificationv2][Serial]")
{
  HeldEntries held;
  auto two = Served(0, kOneGroup, held, kI, {0.0, 0.0});
  two.candidates.push_back(
      Served(0, kThreeGroups, held, kTurn, {5.0, -3.0}).candidates.front());
  auto one = Served(1, kOneGroup, held, kI, {0.0, 0.0});
  // The one-group entry held as a Maxwell run's read refuses it (the reader's word).
  held.builds.at(kOneGroup).refusal = StoreRefusal{kNoSharedGroupWord, "planted"};
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  auto options = Options();
  options.run = StoreRunKind::kMaxwell;
  PlacementServing out;
  TakeStoredModel(two, held, EnergiesStore(), index, options, Settings().t_um, out);
  CHECK(two.taken == 1);
  CHECK(out.by == ServedBy::kStoredModel);
  CHECK(out.passed_over == std::vector<std::string>{kNoSharedGroupWord});
  CHECK(!two.sub_slots.empty());
  TakeStoredModel(one, held, EnergiesStore(), index, options, Settings().t_um, out);
  CHECK(one.taken == -1);
  CHECK(out.by == ServedBy::kSectionUnanchored);
  CHECK(out.word == kNoSharedGroupWord);
  CHECK(out.passed_over == std::vector<std::string>{kNoSharedGroupWord});
}

TEST_CASE(
    "IdentificationV2 serving THE STRETCH AS CHAINS: two pieces of one chain meeting "
    "end to end take the stored sub-slot; pieces apart read SLOTS; one piece unchanged",
    "[identificationv2][Serial]")
{
  // Ruling WR-R61: the cut hands a window's stretch one polyline a split piece; the stored
  // sub-slot (one segment of 5.97 um) is one chain over both pieces.
  HeldEntries held;
  const auto served = Served(0, kOneGroup, held, kI, {0.0, 0.0});
  const auto whole = served.candidates.front().stretch;
  REQUIRE(whole.size() == 1);
  REQUIRE(whole[0].size() == 6);
  const std::vector<double> &w = whole[0];
  const std::vector<double> m = {0.5 * (w[0] + w[3]), 0.5 * (w[1] + w[4]),
                                 0.5 * (w[2] + w[5])};
  const std::vector<double> a = {w[0], w[1], w[2], m[0], m[1], m[2]},
                            b = {m[0], m[1], m[2], w[3], w[4], w[5]};
  std::vector<double> apart = b;  // its start 0.1 % of the half on: the pieces do not meet
  for (int k = 0; k < 3; k++)
  {
    apart[k] = m[k] + 1.0e-3 * (w[3 + k] - m[k]);
  }
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const auto take = [&](const std::vector<std::vector<double>> &stretch)
  {
    auto sp = served;
    sp.candidates.front().stretch = stretch;
    PlacementServing out;
    TakeStoredModel(sp, held, EnergiesStore(), index, Options(), Settings().t_um, out);
    return std::pair{out.by, sp.sub_slots};
  };
  // Each piece apart: the sub-slot runs half its length past the piece's end (SLOTS).
  CHECK(take({a, b}).first == ServedBy::kSectionSlots);
  const auto joined = JoinedStretch({a, b});
  REQUIRE(joined.size() == 1);
  CHECK(joined[0] ==
        std::vector<double>{w[0], w[1], w[2], m[0], m[1], m[2], w[3], w[4], w[5]});
  CHECK(take(joined).first == ServedBy::kStoredModel);
  CHECK(take(joined).second == std::vector<int>{0});
  CHECK(JoinedStretch({b, a}).size() == 1);  // in either order of the pieces
  CHECK(JoinedStretch({a, apart}).size() == 2);
  auto one_ulp = b;  // WR-R77 (iii): exact equality; one ulp off is apart
  one_ulp[0] = std::nextafter(m[0], std::numeric_limits<double>::infinity());
  CHECK(JoinedStretch({a, one_ulp}).size() == 2);
  CHECK(take(JoinedStretch({a, apart})).first == ServedBy::kSectionSlots);
  CHECK(JoinedStretch(whole) == whole);  // one piece: the same bytes
  CHECK(take(JoinedStretch(whole)).first == ServedBy::kStoredModel);
}

namespace
{

// A planted section problem of half-width a = 10 um: per sheet its intervals (x0, x1,
// group), the facing sheet at g = 8 um when `facing`.
SectionProblem Planted(const std::vector<std::array<double, 3>> &own,
                       const std::vector<std::array<double, 3>> &facing)
{
  SectionProblem p;
  p.a = 10.0, p.g = 8.0, p.facing = !facing.empty();
  for (int j = 0; j < 2; j++)
  {
    for (const auto &[x0, x1, g] : (j == 0) ? own : facing)
    {
      p.x0[j].push_back(x0), p.x1[j].push_back(x1);
      p.group[j].push_back(static_cast<std::int32_t>(g)), p.kind[j].push_back(0);
    }
  }
  return p;
}

}  // namespace

TEST_CASE("IdentificationV2 serving SECTION GROUP POINTS at every interval read, 2 t "
          "inside the device's metal (WR-R5, WR-R77)",
          "[identificationv2][Serial]")
{
  const double t = Settings().t_um, a = 10.0;
  using Points = std::vector<std::vector<std::array<double, 2>>>;  // per group its points
  using Ids = std::vector<std::vector<int>>;  // per wall group its SMP group ids
  // 2.1 t closed: its midpoint; a half-open interval 2 t inside its closed end.
  auto got = SectionGroupFramePoints(Planted({{-a, -0.5, 1}, {0.0, 2.1 * t, 0}}, {}),
                                     Ids{{0}, {1}}, t);
  REQUIRE(got.has_value());
  CHECK(*got == Points{{{0.5 * (0.0 + 2.1 * t), 0.0}}, {{-0.5 - 2.0 * t, 0.0}}});
  got =
      SectionGroupFramePoints(Planted({{0.0, 2.0, 0}, {4.0, a, 1}}, {}), Ids{{0}, {1}}, t);
  REQUIRE(got.has_value());
  CHECK((*got)[1] == std::vector<std::array<double, 2>>{{4.0 + 2.0 * t, 0.0}});
  // 1.9 t closed: no guaranteed point (GROUPS).
  CHECK(
      !SectionGroupFramePoints(Planted({{0.0, 1.9 * t, 0}}, {}), Ids{{0}}, t).has_value());
  // A HALF-OPEN interval not wider than 2 t (WR-R53): no point either (2 t inside its
  // closed end lies beyond the piece and the wall's side): GROUPS, at +a and at -a; 2.1 t
  // half-open: its point 2 t inside its closed end.
  CHECK(!SectionGroupFramePoints(Planted({{0.0, 2.0, 0}, {a - 1.9 * t, a, 1}}, {}),
                                 Ids{{0}, {1}}, t)
             .has_value());
  CHECK(!SectionGroupFramePoints(Planted({{-a, -a + 1.9 * t, 1}, {0.0, 2.0, 0}}, {}),
                                 Ids{{0}, {1}}, t)
             .has_value());
  got = SectionGroupFramePoints(Planted({{-a, -a + 2.1 * t, 1}, {0.0, 2.0, 0}}, {}),
                                Ids{{0}, {1}}, t);
  REQUIRE(got.has_value());
  CHECK(*got == Points{{{1.0, 0.0}}, {{(-a + 2.1 * t) - 2.0 * t, 0.0}}});
  // EVERY INTERVAL READ (WR-R77, review B's major 1): each sheet's in x0 order, the own
  // sheet's first; the facing sheet's points at y = g.
  got = SectionGroupFramePoints(Planted({{-a, -6.0, 1}, {0.0, 3.0, 0}, {4.0, 9.0, 1}},
                                        {{-9.0, -4.0, 1}, {-2.0, 6.0, 2}}),
                                Ids{{0}, {1}, {2}}, t);
  REQUIRE(got.has_value());
  CHECK(*got == Points{{{1.5, 0.0}},
                       {{-6.0 - 2.0 * t, 0.0}, {6.5, 0.0}, {-6.5, 8.0}},
                       {{2.0, 8.0}}});
  // THE WALL'S GROUPS BY rep_conductors (WR-R30): numbered otherwise than the SMP's, each
  // wall group is read on its own SMP groups' intervals; a wall group of two SMP groups on
  // the intervals of both.
  const SectionProblem two = Planted({{0.0, 3.0, 0}, {4.0, 9.0, 1}}, {});
  CHECK(SectionGroupFramePoints(two, Ids{{1}, {0}}, t) ==
        Points{{{6.5, 0.0}}, {{1.5, 0.0}}});
  CHECK(SectionGroupFramePoints(two, Ids{{0, 1}}, t) == Points{{{1.5, 0.0}, {6.5, 0.0}}});
  CHECK(!SectionGroupFramePoints(two, Ids{{0}, {}}, t).has_value());
  // Open at both ends: its midpoint; a group with no interval: GROUPS.
  got = SectionGroupFramePoints(Planted({{-a, a, 0}}, {}), Ids{{0}}, t);
  REQUIRE(got.has_value());
  CHECK(*got == Points{{{0.0, 0.0}}});
  CHECK(!SectionGroupFramePoints(Planted({{-a, a, 0}}, {}), Ids{{0}, {1}}, t).has_value());
  // Placed at the stations of a run from a stored section's SMP: each station's frame.
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const auto row =
      std::find_if(index.rows.begin(), index.rows.end(), [](const StoreIndexRow &r)
                   { return r.family == "SECTION" && r.state == "BUILT"; });
  REQUIRE(row != index.rows.end());
  HeldEntries held;
  HoldEntries(held, EnergiesStore(), index, {row->name}, Options());
  // THE FOUR PAIRS of WR-R22 (the entry's side x the member's sheet side), a facing
  // interval of SMP group 0 planted so that its wall group's point (wall group kf by the
  // entry's rep_conductors, WR-R30: 1 in this product-made section, [[1], [0]]) is the
  // facing sheet's (y = g). The physics, written here and not by the product's rule: the
  // canonical own substrate (y < 0) lies on the member's substrate side of its sheet, so
  // the facing sheet's point lies in the gap (z - 0.5 of the other sign), whatever side the
  // entry was built on.
  StoredBuild b = held.builds.at(row->name);
  b.entry["smp"]["facing"]["intervals"] =
      nlohmann::json::parse(R"([[-3.0, 3.0, "OTHER", 0]])");
  SectionProblem p;
  REQUIRE(!ReadSmpSectionProblem(b.entry.at("smp"), p).has_value());
  const Ids rep = b.entry.at("rep_conductors").get<Ids>();
  const auto kf = static_cast<std::size_t>(
      std::find(rep.begin(), rep.end(), std::vector<int>{0}) - rep.begin());
  CHECK(kf == 1);
  const auto frame_points = SectionGroupFramePoints(p, rep, t);
  REQUIRE(frame_points.has_value());
  const auto &fk = (*frame_points)[kf];  // its facing point among its points
  const auto qf = static_cast<std::size_t>(
      std::find_if(fk.begin(), fk.end(), [&](const auto &q) { return q[1] == p.g; }) -
      fk.begin());
  REQUIRE(qf < fk.size());
  REQUIRE(p.g > 0.0);
  std::vector<Station> stations(2);
  stations[0].point = {1.0, 2.0, 0.5}, stations[0].tangent = {1.0, 0.0, 0.0};
  stations[1].point = {3.0, 2.5, 0.5}, stations[1].tangent = {0.6, 0.8, 0.0};
  CHECK(SectionStationSz(1) == -1);
  CHECK(SectionStationSz(-1) == 1);
  CHECK_THROWS_AS(SectionStationSz(0), std::invalid_argument);
  for (const int entry_side : {-1, 1})
  {
    b.entry["substrate_side"] = entry_side;
    for (const int sheet_side : {-1, 1})
    {
      CAPTURE(entry_side, sheet_side);
      const auto points = SectionGroupPoints(b, stations, -1, sheet_side, t);
      REQUIRE(points.size() == frame_points->size());
      for (std::size_t k = 0; k < points.size(); k++)
      {
        const std::size_t Q = (*frame_points)[k].size();  // per station, in their order
        REQUIRE(points[k].size() == 3 * Q * stations.size());
        for (std::size_t j = 0; j < stations.size(); j++)
        {
          const auto frame = FrameOfStation(stations[j], -1, -sheet_side);
          for (std::size_t q = 0; q < Q; q++)
          {
            const auto x = PlacedKnot(frame, (*frame_points)[k][q].data(), 1.0);
            const auto at = points[k].begin() + 3 * (j * Q + q);
            CHECK(std::vector<double>(at, at + 3) ==
                  std::vector<double>(x.begin(), x.end()));
            CHECK(x[2] == 0.5 - sheet_side * (*frame_points)[k][q][1]);
          }
        }
      }
      CHECK((points[kf][3 * qf + 2] - 0.5) * sheet_side <
            0.0);  // the facing point: the gap
    }
  }
  // A rep_conductors of another size than the response's groups, or unreadable: refused
  // (std::runtime_error: the section pass's GROUPS, raw and counted).
  b.entry["rep_conductors"] = Ids(static_cast<std::size_t>(b.stored.groups) + 1, {0});
  CHECK_THROWS_AS(SectionGroupPoints(b, stations, -1, 1, t), std::runtime_error);
  b.entry["rep_conductors"] = "none";
  CHECK_THROWS_AS(SectionGroupPoints(b, stations, -1, 1, t), std::runtime_error);
}

TEST_CASE("IdentificationV2 serving SECTION GROUP POINTS read a group at each of its "
          "intervals: a device partition the match cannot tell is read (WR-R77)",
          "[identificationv2][Serial]")
{
  // Review B's case: own sheet only, L1 [-10, -7], L2 [-5, -3], L3 [-2, -1] (OTHER), own
  // [0, 10]. Stored: L1 and L3 one conductor (group 1), L2 another (2); the device: L1 and
  // L2 one (6), L3 another (7). The match accepts (the same counts, ends and occupancy);
  // the group points read group 1 at L1 AND at L3: conductors 6 and 7 (their spread is the
  // walk's CONDUCTORS), where the widest interval alone read 6.
  const auto cut = [](std::int32_t own, const std::array<std::int32_t, 3> &g)
  {
    SectionProblem p;
    p.disc = "case", p.R = 1.0, p.a = 10.0, p.facing = false, p.own_group = own;
    const double x0[4] = {-10.0, -5.0, -2.0, 0.0}, x1[4] = {-7.0, -3.0, -1.0, 10.0};
    for (std::size_t i = 0; i < 4; i++)
    {
      p.x0[0].push_back(x0[i]), p.x1[0].push_back(x1[i]);
      p.kind[0].push_back(i == 3 ? kKindOwn : kKindOther);
      p.group[0].push_back(i == 3 ? own : g[i]);
    }
    return p;
  };
  const auto stored = cut(0, {1, 2, 1}), device = cut(5, {6, 6, 7});
  CHECK(Within2D(device, stored, 0.02, GroundRole::kMerged).within);
  const double t = 0.02;
  const auto points =
      SectionGroupFramePoints(stored, std::vector<std::vector<int>>{{0}, {1}, {2}}, t);
  REQUIRE(points.has_value());
  std::vector<std::vector<std::int32_t>> seen;
  for (const auto &group : *points)
  {
    auto &under = seen.emplace_back();
    for (const auto &x : group)  // the device conductor under each point
    {
      for (std::size_t i = 0; i < device.x0[0].size(); i++)
      {
        if (device.x0[0][i] < x[0] && x[0] < device.x1[0][i])
        {
          under.push_back(device.group[0][i]);
        }
      }
    }
  }
  CHECK(seen == std::vector<std::vector<std::int32_t>>{{5}, {6, 7}, {6}});
}

TEST_CASE("IdentificationV2 serving RECORDS AND THE CANONICAL GATHER: one a field part, "
          "by owner then run on the root whatever the ranks",
          "[identificationv2][Serial][Parallel]")
{
  const int np = Mpi::Size(MPI_COMM_WORLD), rank = Mpi::Rank(MPI_COMM_WORLD);
  ServedPlacement sp;
  sp.owner = 10 - rank;  // the ranks' blocks in reverse canonical order
  PlacementServing s;
  PlacementField served, spread;
  served.groups.spread = {1.0e-4, 3.0e-4};
  served.energies = {{"MA", 3.0 + rank}, {"SA", 1.0 + rank}, {"MS", 2.0 + rank}};
  served.slot_energies = {{{"SA", 0.25 + rank}, {"MA", 1.0}}, {{"MS", 2.0 + rank}}};
  spread.groups.spread = {0.5};
  spread.groups.conductors = true;
  s.fields = {served, spread};
  auto records = RecordsOfPlacement(sp, s, 100 + rank, 2);
  REQUIRE(records.size() == 2);
  CHECK(records[0].record.by == ServedBy::kStoredModel);
  CHECK(records[0].record.served ==
        std::array<double, 3>{1.0 + rank, 2.0 + rank, 3.0 + rank});
  CHECK(records[0].record.departure == 3.0e-4);
  using Units = std::vector<std::array<double, 3>>;  // W4d: by Type, a Type not stored 0
  CHECK(records[0].units == Units{{0.25 + rank, 0.0, 1.0}, {0.0, 2.0 + rank, 0.0}});
  CHECK(records[1].units.empty());
  CHECK(records[1].record.by == ServedBy::kSectionConductors);
  CHECK(records[1].record.word == kConductorsWord);
  CHECK(records[1].record.served == std::array<double, 3>{0.0, 0.0, 0.0});
  ServedRecord home;  // a section home's run
  home.run = rank, home.record.by = ServedBy::kSectionOwner;
  home.record.served = {0.1 * rank, 0.2, std::nextafter(0.3, 1.0)};
  home.units = {{0.5, 0.0, std::nextafter(0.1, 1.0)}};
  records.insert(records.begin(), home);
  const auto all = GatherServedRecords(records, MPI_COMM_WORLD);
  if (rank == 0)
  {
    REQUIRE(all.size() == static_cast<std::size_t>(3 * np));
    for (int r = 0; r < np; r++)
    {
      const int from = np - 1 - r;  // owner 10 - from, gathered first
      for (int f = 0; f < 2; f++)
      {
        const auto &o = all[static_cast<std::size_t>(2 * r + f)].record;
        CHECK(o.owner == 10 - from);
        CHECK(o.row == 100 + from);
        CHECK(o.field.field == f);
        CHECK(o.served[0] == ((f == 0) ? 1.0 + from : 0.0));
        CHECK(
            all[static_cast<std::size_t>(2 * r + f)].units ==
            ((f == 0) ? Units{{0.25 + from, 0.0, 1.0}, {0.0, 2.0 + from, 0.0}} : Units{}));
      }
      const auto &h = all[static_cast<std::size_t>(2 * np + r)];
      CHECK(h.run == r);
      CHECK(h.record.owner == -1);
      CHECK(h.record.served ==
            std::array<double, 3>{0.1 * r, 0.2, std::nextafter(0.3, 1.0)});
      CHECK(h.units == Units{{0.5, 0.0, std::nextafter(0.1, 1.0)}});
    }
  }
  // A served model without one of the Types: a defect, never a silent 0.
  s.fields[0].energies.pop_back();
  CHECK_THROWS_AS(RecordsOfPlacement(sp, s, 0, 2), std::logic_error);
}

namespace
{

// Every field of two placements, equal.
bool SamePlacement(const Placement &a, const Placement &b)
{
  bool same = a.owner == b.owner && a.candidates.size() == b.candidates.size() &&
              a.origin == b.origin && a.frame == b.frame && a.z == b.z &&
              a.substrate_side == b.substrate_side && a.owned_slots == b.owned_slots &&
              a.build == b.build && a.reading == b.reading && a.fallback == b.fallback &&
              a.passed_over == b.passed_over && a.unread_contacts == b.unread_contacts;
  for (std::size_t c = 0; same && c < a.candidates.size(); c++)
  {
    same = a.candidates[c].build == b.candidates[c].build &&
           a.candidates[c].reading == b.candidates[c].reading;
  }
  return same;
}

bool SameServed(const ServedPlacement &a, const ServedPlacement &b)
{
  bool same = a.owner == b.owner && a.candidates.size() == b.candidates.size() &&
              a.taken == b.taken && a.sub_slots == b.sub_slots &&
              a.uncovered == b.uncovered && a.excess == b.excess;
  for (std::size_t c = 0; same && c < a.candidates.size(); c++)
  {
    const auto &x = a.candidates[c], &y = b.candidates[c];
    same = SamePlacement(x.placement, y.placement) && x.placed.origin == y.placed.origin &&
           x.placed.frame == y.placed.frame && x.placed.z_member == y.placed.z_member &&
           x.placed.z0 == y.placed.z0 && x.placed.s_z == y.placed.s_z &&
           x.stretch == y.stretch;
  }
  return same;
}

bool SameStretch(const ServedStretch &a, const ServedStretch &b)
{
  const auto &x = a.stretch, &y = b.stretch;
  return a.owner == b.owner && a.run == b.run && a.by == b.by && a.builds == b.builds &&
         x.owner == y.owner && x.build == y.build && x.polyline == y.polyline &&
         x.xi0 == y.xi0 && x.xi1 == y.xi1 && x.metal_side == y.metal_side &&
         x.substrate_side == y.substrate_side && x.group_points == y.group_points &&
         x.fallback == y.fallback && a.unread_places == b.unread_places &&
         x.places_xi == y.places_xi && x.unread_places == y.unread_places;  // WR-R54, R75
}

// A run of the driver's cases: its stretch 20 um along x at height y on the sheet z = 0.
ServedStretch RunAlong(std::int64_t run, std::int64_t owner, ServedBy by,
                       const std::string &build, double y, int substrate_side)
{
  ServedStretch s;
  s.owner = owner, s.run = run, s.by = by, s.builds = {build};
  s.stretch.owner = owner, s.stretch.polyline = {-10.0, y, 0.0, 10.0, y, 0.0};
  s.stretch.xi0 = 0.0, s.stretch.xi1 = 20.0, s.stretch.substrate_side = substrate_side;
  return s;
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE PLAN'S PIECES IN BYTES: every field kept; bytes "
          "that are not one list refused",
          "[identificationv2][Serial]")
{
  HeldEntries all;
  auto a = Served(3, kThreeGroups, all, kTurn, {5.0, -3.0});
  const auto b = Served(7, kOneGroup, all, kMirror, {-4.0, 6.0}, 1.5);
  auto &p = a.candidates[0].placement;  // every field a value of its own
  p.substrate_side = -1, p.owned_slots = {0, 2}, p.fallback = "W";
  p.passed_over = {"STAMP", "NOT-BUILT"}, p.candidates.push_back({"x/y", {2, 5}});
  p.unread_contacts = {1, 4, 9};  // WR-R50
  a.candidates.push_back(b.candidates[0]);
  a.candidates[1].placed.s_z = -1, a.candidates[1].placed.z0 = 0.125;
  a.taken = 1, a.sub_slots = {1, 0}, a.uncovered = 0.25, a.excess = {0.5, 0.75};
  const std::vector<ServedPlacement> list = {a, b, ServedPlacement()};
  const std::string bytes = PackServedPlacements(list);
  const auto back = UnpackServedPlacements(bytes);
  REQUIRE(back.size() == list.size());
  for (std::size_t i = 0; i < list.size(); i++)
  {
    CHECK(SameServed(back[i], list[i]));
  }
  CHECK(UnpackServedPlacements(PackServedPlacements({})).empty());
  for (const std::size_t cut :
       {std::size_t(0), std::size_t(5), bytes.size() / 2, bytes.size() - 1})
  {
    CHECK_THROWS_AS(UnpackServedPlacements(std::string_view(bytes).substr(0, cut)),
                    std::runtime_error);
  }
  CHECK_THROWS_AS(UnpackServedPlacements(bytes + "x"), std::runtime_error);
  auto s = RunAlong(4, 2, ServedBy::kSectionDrive, "b", -5.0, -1);
  s.builds.push_back("c"), s.stretch.build = "b", s.stretch.metal_side = -1;
  s.stretch.group_points = {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0, 7.0, 8.0, 9.0}};
  s.stretch.fallback = "GROUPS";
  // WR-R54, R75: per piece per build (two pieces x two builds); the taken build's by piece.
  s.unread_places = {1, 12, 4, 8};
  s.stretch.places_xi = {0.0, 7.5}, s.stretch.unread_places = {12, 8};
  const std::vector<ServedStretch> runs = {
      s, RunAlong(0, -1, ServedBy::kSectionOwner, "a", 0.0, 1)};
  const std::string run_bytes = PackServedStretches(runs);
  const auto runs_back = UnpackServedStretches(run_bytes);
  REQUIRE(runs_back.size() == runs.size());
  CHECK((SameStretch(runs_back[0], runs[0]) && SameStretch(runs_back[1], runs[1])));
  CHECK_THROWS_AS(UnpackServedStretches(std::string_view(run_bytes).substr(0, 20)),
                  std::runtime_error);
  CHECK_THROWS_AS(UnpackServedStretches(run_bytes + "x"), std::runtime_error);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 serving THE DRIVER: the blocks to the ranks, the fallback and "
    "the section pass, one canonical list at every rank count",
    "[identificationv2][Serial][Parallel]")
{
  HeldEntries all;
  ServingPlan plan;
  plan.placements = {Served(0, kOneGroup, all, kI, {0.0, 0.0}),
                     Served(1, kThreeGroups, all, kTurn, {5.0, -3.0}),
                     Served(2, kOneGroup, all, kMirror, {-4.0, 6.0}, 1.5),
                     Served(3, kThreeGroups, all, kI, {500.0, 0.0})};  // DRIVE
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const auto row = std::find_if(index.rows.begin(), index.rows.end(), [](const auto &r)
                                { return r.family == "SECTION" && r.state == "BUILT"; });
  REQUIRE(row != index.rows.end());
  const std::string section = row->name;
  HoldEntries(all, EnergiesStore(), index, {section}, Options());
  const int side = all.builds.at(section).entry.at("substrate_side").get<int>();
  // A section home's run; owner 3's and owner 0's held runs (DRIVE; CONDUCTORS at part 1
  // only); a NOT-BUILT owner's run.
  plan.stretches = {RunAlong(0, -1, ServedBy::kSectionOwner, section, 0.0, side),
                    RunAlong(1, 3, ServedBy::kStoredModel, section, 5.0, side),
                    RunAlong(2, 0, ServedBy::kStoredModel, section, -5.0, side),
                    RunAlong(4, 9, ServedBy::kSectionNotBuilt, section, 10.0, side)};
  // WR-R54: the section home's run offers a 3D build first (no section: not taken); its
  // stretch at the walk carries the TAKEN build's places not read (3, then 5 on its second
  // piece: WR-R75), not the first's.
  plan.stretches[0].builds.insert(plan.stretches[0].builds.begin(), kOneGroup);
  plan.stretches[0].unread_places = {12, 3, 12, 5};
  plan.stretches[0].stretch.places_xi = {0.0, 10.0};
  plan.stretches[0].stretch.unread_places = {12, 12};
  ServingRoute route;
  // The store as the section pass meets it: its section builds' entry.json gone (the pass
  // holds them from the store read's checked files and opens none).
  route.store = temp_dir / "store";
  fs::copy(EnergiesStore(), route.store, fs::copy_options::recursive);
  for (const auto &r : index.rows)
  {
    REQUIRE((r.family != "SECTION" || fs::remove(route.store / r.name / "entry.json")));
  }
  route.checked = StoreReadCheckedEntries(EnergiesStore(), Options());
  for (std::int64_t o = 0; o < 10; o++)
  {
    route.owner_row.push_back(100 + o);
  }
  const std::vector<double> excitation = {1.0, 1.0};
  const ServingRunSettings settings = {Settings(), 4, 1.9};
  const auto run = [&](mfem::ParMesh &mesh, PlacingBooked *placing = nullptr)
  {
    DeviceFields fields(mesh);
    // The part count given (WR-R7: the same as the fields'), the section hook once a rank.
    std::size_t pass_calls = 0;
    auto served = ServeEnergies(
        mesh, route, Mpi::Root(mesh.GetComm()) ? plan : ServingPlan(), Options(),
        fields.pointers, excitation, settings, {}, excitation.size(),
        [&](const SectionPass &pass)
        {
          pass_calls++;
          CHECK(pass.stations.size() == pass.stretches.size());
          CHECK(pass.applications.size() <= pass.stretches.size());
          for (const auto &st : pass.stretches)  // set where the run's rank took its build
          {
            if (st.build == section && st.polyline == plan.stretches[0].stretch.polyline)
            {
              CHECK(st.unread_places == std::vector<std::uint8_t>{3, 5});
            }
          }
        },
        {}, {}, placing);
    CHECK(pass_calls == 1);
    return served;
  };
  auto whole_serial = DeviceBox(6), serial = DeviceBox(6);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial), mesh(MPI_COMM_WORLD, serial);
  const auto reference = run(whole);
  const auto got = run(mesh);
  // WR-R10: the section pass reads section_fields where they are given (the excitations
  // then empty): today's call, without an integrand, refuses that.
  {
    DeviceFields own(whole);
    CHECK_THROWS(ServeEnergies(whole, route, plan, Options(), own.pointers, excitation,
                               settings, {}, excitation.size(), {}, own.pointers));
  }
  // The placements' records bit for bit those of the block served directly (the bytes).
  DeviceFields fields(whole);
  HeldEntries held;
  auto block = plan.placements;
  const auto direct = ServeStoredModels(whole, block, held, EnergiesStore(), index,
                                        Options(), fields.pointers, excitation,
                                        OnItsNode(settings.models, whole.GetComm()));
  std::vector<ServedRecord> expected;
  for (std::size_t i = 0; i < block.size(); i++)
  {
    const auto r = RecordsOfPlacement(block[i], direct[i], 100 + block[i].owner, 2);
    expected.insert(expected.end(), r.begin(), r.end());
  }
  using Key = std::tuple<std::int64_t, std::int64_t, std::int32_t, ServedBy, std::string>;
  const std::vector<Key> keys = {{0, -1, 0, ServedBy::kStoredModel, ""},
                                 {0, -1, 1, ServedBy::kSectionConductors, kConductorsWord},
                                 {0, 2, 1, ServedBy::kRaw, kConductorsWord},
                                 {1, -1, 0, ServedBy::kStoredModel, ""},
                                 {1, -1, 1, ServedBy::kSectionConductors, kConductorsWord},
                                 {2, -1, 0, ServedBy::kStoredModel, ""},
                                 {2, -1, 1, ServedBy::kSectionConductors, kConductorsWord},
                                 {3, -1, 0, ServedBy::kSectionDrive, kDriveWord},
                                 {3, -1, 1, ServedBy::kSectionDrive, kDriveWord},
                                 {3, 1, 0, ServedBy::kSectionDrive, ""},
                                 {3, 1, 1, ServedBy::kRaw, kConductorsWord},
                                 {9, 4, 0, ServedBy::kSectionNotBuilt, ""},
                                 {9, 4, 1, ServedBy::kRaw, kConductorsWord},
                                 {-1, 0, 0, ServedBy::kSectionOwner, ""},
                                 {-1, 0, 1, ServedBy::kRaw, kConductorsWord}};
  const auto key = [](const ServedRecord &s)
  { return Key{s.record.owner, s.run, s.record.field.field, s.record.by, s.record.word}; };
  std::vector<Key> reference_keys;
  for (const auto &s : reference.records)
  {
    reference_keys.push_back(key(s));
  }
  CHECK(reference_keys == keys);
  for (const auto &s : reference.records)
  {
    CAPTURE(s.record.owner, s.run, s.record.field.field);
    CHECK((s.record.row == ((s.record.owner >= 0) ? 100 + s.record.owner : -1)));
    const auto e = std::find_if(expected.begin(), expected.end(), [&](const auto &x)
                                { return s.run < 0 && key(x) == key(s); });
    if (e != expected.end())
    {
      CHECK((e->record.served == s.record.served &&
             e->record.departure == s.record.departure));
    }
    CHECK((s.run < 0 || s.record.by == ServedBy::kRaw || s.record.served[0] > 0.0));
    // W4d: a served record's units sum to its served energy (to round-off); a stored
    // model's and an applied run's served records have units.
    if (s.record.word.empty() && s.record.by != ServedBy::kRaw &&
        (s.run >= 0 || s.record.by == ServedBy::kStoredModel))
    {
      REQUIRE(!s.units.empty());
      for (std::size_t t = 0; t < 3; t++)
      {
        double sum = 0.0, scale = 0.0;
        for (const auto &u : s.units)
        {
          sum += u[t], scale += std::abs(u[t]);
        }
        CHECK(std::abs(sum - s.record.served[t]) <= 1.0e-12 * scale);
      }
    }
  }
  std::size_t matched = 0;
  for (const auto &x : expected)
  {
    matched += std::count_if(reference.records.begin(), reference.records.end(),
                             [&](const auto &s) { return s.run < 0 && key(s) == key(x); });
  }
  CHECK(matched == expected.size());
  // The runs in run order: each its cause, the section taken, applied.
  REQUIRE(reference.runs.size() == 4);
  const std::vector<std::pair<std::int64_t, ServedBy>> runs = {
      {0, ServedBy::kSectionOwner},
      {1, ServedBy::kSectionDrive},
      {2, ServedBy::kSectionConductors},
      {4, ServedBy::kSectionNotBuilt}};
  for (std::size_t i = 0; i < runs.size(); i++)
  {
    CAPTURE(i);
    CHECK(reference.runs[i].run == runs[i].first);
    CHECK(reference.runs[i].by == runs[i].second);
    CHECK((reference.runs[i].build == section && reference.runs[i].word.empty()));
    const auto &ends = reference.runs[i].ends;  // W4d: its sub-intervals' ends, shares
    REQUIRE(ends.size() >= 2);
    CHECK((std::abs(ends.front()) <= 1.0e-12 && ends.back() == 1.0 &&
           std::is_sorted(ends.begin(), ends.end())));
  }
  // THE COVERS (W4): one a stored-model owner (the three served, CONDUCTORS' among them),
  // in owner order, its taken candidate alone with one covered list a polyline; the bytes
  // kept.
  REQUIRE(reference.covers.size() == 3);
  for (std::size_t i = 0; i < reference.covers.size(); i++)
  {
    const auto &c = reference.covers[i];
    CAPTURE(i, c.placement.owner);
    CHECK((i == 0 || reference.covers[i - 1].placement.owner < c.placement.owner));
    REQUIRE((c.placement.candidates.size() == 1 && c.placement.taken == 0));
    CHECK(c.cover.size() == c.placement.candidates[0].stretch.size());
    CHECK(!c.cover.at(0).empty());
    CHECK((c.spans.size() == c.cover.size() && c.span_unit.size() == c.spans.size() &&
           c.span_unit.at(0).size() == c.spans.at(0).size() && !c.spans.at(0).empty()));
  }
  const auto again = UnpackServedCovers(PackServedCovers(reference.covers));
  REQUIRE(again.size() == reference.covers.size());
  CHECK(PackServedCovers(again) == PackServedCovers(reference.covers));
  CHECK_THROWS_AS(UnpackServedCovers(PackServedCovers(reference.covers) + "x"),
                  std::runtime_error);
  // THE BOOKED TABLE (the stored models' placing by the solved field): placement 0 booked
  // at part 0 alone, 1 at no part (not placed), 2 at both, 3 (DRIVE) at part 1 alone. A
  // record at a booked part is the full serving's bit for bit; at a part not booked, and
  // every one of a placement not placed, raw under NOT-PLACED-LOW-ENERGY with no energy; a
  // fallback's runs at its booked parts alone; a part's contact counts over its booked
  // placements.
  {
    PlacingBooked booked;
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      booked.booked = {1, 0, 0, 0, 1, 1, 0, 1};
    }
    const auto placed = run(mesh, &booked);
    double flags = static_cast<double>(booked.block.size());  // the 3 placed, 2 parts each
    Mpi::GlobalSum(1, &flags, MPI_COMM_WORLD);
    CHECK(flags == 6.0);
    REQUIRE((placed.contacts.size() == 2 && got.contacts.size() == 2));
    for (std::size_t f = 0; f < 2; f++)
    {
      CHECK(placed.contacts[f].placements <= got.contacts[f].placements);
      CHECK(placed.contacts[f].unread_placements <= got.contacts[f].unread_placements);
    }
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      const std::vector<Key> placed_keys = {
          {0, -1, 0, ServedBy::kStoredModel, ""},
          {0, -1, 1, ServedBy::kRaw, kNotPlacedWord},
          {1, -1, 0, ServedBy::kRaw, kNotPlacedWord},
          {1, -1, 1, ServedBy::kRaw, kNotPlacedWord},
          {2, -1, 0, ServedBy::kStoredModel, ""},
          {2, -1, 1, ServedBy::kSectionConductors, kConductorsWord},
          {3, -1, 0, ServedBy::kRaw, kNotPlacedWord},
          {3, -1, 1, ServedBy::kSectionDrive, kDriveWord},
          {3, 1, 1, ServedBy::kRaw, kConductorsWord},
          {9, 4, 0, ServedBy::kSectionNotBuilt, ""},
          {9, 4, 1, ServedBy::kRaw, kConductorsWord},
          {-1, 0, 0, ServedBy::kSectionOwner, ""},
          {-1, 0, 1, ServedBy::kRaw, kConductorsWord}};
      std::vector<Key> placed_got;
      for (const auto &s : placed.records)
      {
        placed_got.push_back(key(s));
        CAPTURE(s.record.owner, s.run, s.record.field.field);
        CHECK((s.record.row == ((s.record.owner >= 0) ? 100 + s.record.owner : -1)));
        if (s.record.word == kNotPlacedWord)
        {
          CHECK((s.record.served == decltype(s.record.served){} && s.units.empty()));
          continue;
        }
        const auto full = std::find_if(got.records.begin(), got.records.end(),
                                       [&](const auto &x) { return key(x) == key(s); });
        REQUIRE(full != got.records.end());
        CHECK((full->record.served == s.record.served &&
               full->record.departure == s.record.departure && full->units == s.units));
      }
      CHECK(placed_got == placed_keys);
    }
    // A table that is not one flag a placement and part: told on every rank.
    PlacingBooked short_table;
    short_table.booked.assign(Mpi::Root(MPI_COMM_WORLD) ? 7 : 0, 1);
    CHECK_THROWS(run(mesh, &short_table));
  }
  // At every rank count the same list; its numbers to 1e-11 of one rank's (WR-R6 (a)).
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK((got.records.empty() && got.runs.empty() && got.covers.empty()));
    return;
  }
  const auto close = [](double x, double y)
  { return std::abs(x - y) <= 1.0e-11 * std::max({std::abs(x), std::abs(y), 1.0e-300}); };
  REQUIRE(got.records.size() == reference.records.size());
  for (std::size_t i = 0; i < got.records.size(); i++)
  {
    const auto &x = got.records[i].record, &y = reference.records[i].record;
    CAPTURE(i, x.owner, got.records[i].run);
    CHECK(key(got.records[i]) == key(reference.records[i]));
    CHECK((close(x.served[0], y.served[0]) && close(x.served[1], y.served[1]) &&
           close(x.served[2], y.served[2]) && close(x.departure, y.departure)));
  }
  REQUIRE(got.runs.size() == reference.runs.size());
  for (std::size_t i = 0; i < got.runs.size(); i++)
  {
    const auto &x = got.runs[i], &y = reference.runs[i];
    CHECK((x.run == y.run && x.owner == y.owner && x.by == y.by && x.build == y.build &&
           x.word == y.word && x.clipped == y.clipped &&
           close(x.clipped_weight, y.clipped_weight)));
  }
  CHECK(PackServedCovers(got.covers) == PackServedCovers(reference.covers));
}

TEST_CASE("IdentificationV2 serving CONDUCTORS AT ITS BAR: a spread 1e-6 either side of "
          "the round-off bar reads the same word at every rank count (WR-R6 (2), WR-R83)",
          "[identificationv2][Serial][Parallel]")
{
  HeldEntries all;
  const std::vector<ServedPlacement> placements = {
      Served(0, kOneGroup, all, kI, {0.0, 0.0}),
      Served(1, kThreeGroups, all, kTurn, {5.0, -3.0})};
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const std::vector<double> excitation = {1.0, 1.0};
  // Two potentials 0.37 V + s (x + y / 2) / (30 um), each written exactly.
  const auto serve =
      [&](mfem::ParMesh &mesh, std::vector<ServedPlacement> block, std::array<double, 2> s)
  {
    mfem::H1_FECollection fec(4, 3);
    mfem::ParFiniteElementSpace fes(&mesh, &fec);
    std::vector<std::unique_ptr<mfem::ParGridFunction>> parts;
    std::vector<const mfem::ParGridFunction *> pointers;
    for (const double c : s)
    {
      mfem::FunctionCoefficient f([c](const mfem::Vector &x)
                                  { return 0.37 + c * (x(0) + 0.5 * x(1)) / 30.0; });
      parts.push_back(std::make_unique<mfem::ParGridFunction>(&fes));
      parts.back()->ProjectCoefficient(f);
      pointers.push_back(parts.back().get());
    }
    HeldEntries held;
    return ServeStoredModels(mesh, block, held, EnergiesStore(), index, Options(), pointers,
                             excitation, OnItsNode(Settings(), mesh.GetComm()));
  };
  const auto largest = [](const PlacementField &f)
  { return *std::max_element(f.groups.spread.begin(), f.groups.spread.end()); };
  auto whole_serial = DeviceBox(6), serial = DeviceBox(6);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial), mesh(MPI_COMM_WORLD, serial);
  const double bar = kRoundOffBar * excitation[0];  // over the drive (WR-R83)
  const int np = Mpi::Size(MPI_COMM_WORLD), rank = Mpi::Rank(MPI_COMM_WORLD);
  for (std::size_t p = 0; p < placements.size(); p++)
  {
    CAPTURE(p, np);
    const auto unit = serve(whole, {placements[p]}, {1.0, 1.0});  // the spread at slope 1
    REQUIRE(unit[0].by == ServedBy::kStoredModel);
    const double D = largest(unit[0].fields[0]);
    REQUIRE(D > 0.0);
    const std::array<double, 2> s = {bar / D * (1.0 - 1.0e-6), bar / D * (1.0 + 1.0e-6)};
    const auto one = serve(whole, {placements[p]}, s);
    std::vector<ServedPlacement> block;
    if (static_cast<int>(p) % np == rank)
    {
      block.push_back(placements[p]);
    }
    const auto many = serve(mesh, block, s);
    for (const auto *out : {&one, &many})
    {
      if (out->empty())
      {
        continue;
      }
      const auto &f = (*out)[0].fields;
      INFO("the spreads over the bar: " << largest(f[0]) / bar << ", "
                                        << largest(f[1]) / bar);
      CHECK((largest(f[0]) < bar && largest(f[1]) > bar));
      CHECK((!f[0].groups.conductors && f[1].groups.conductors));
    }
  }
}

TEST_CASE(
    "IdentificationV2 serving THE MAP'S ROWS ONLY: the contacts a placement's map did "
    "not read are not read (ruling WR-R50)",
    "[identificationv2][Serial]")
{
  // The three-group model in a linear field (each group's spread > 0): its group 0's SHEET
  // contacts but the first put in the placement's unread_contacts: group 0 then reads its
  // first contact alone (spread 0), the other groups bit for bit as before, the placement
  // counts the rows not read; with every group-0 contact unread the group reads none (NaN):
  // CONDUCTORS at every part.
  HeldEntries all;
  const ServedPlacement base = Served(1, kThreeGroups, all, kTurn, {5.0, -3.0});
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const StoredBuild &build = all.builds.at(kThreeGroups);
  std::vector<int> group0;
  for (std::size_t v = 0; v < build.stored.group.size(); v++)
  {
    (build.sheet.at(v) == 1 && build.stored.group[v] == 0) ? group0.push_back(int(v))
                                                           : void();
  }
  REQUIRE(group0.size() >= 2);
  auto whole_serial = DeviceBox(6);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  mfem::H1_FECollection fec(4, 3);
  mfem::ParFiniteElementSpace fes(&whole, &fec);
  mfem::FunctionCoefficient f([](const mfem::Vector &x)
                              { return 0.37 + (x(0) + 0.5 * x(1)) / 30.0; });
  mfem::ParGridFunction phi(&fes);
  phi.ProjectCoefficient(f);
  const std::vector<const mfem::ParGridFunction *> fields = {&phi};
  const auto serve = [&](std::vector<int> unread)
  {
    std::vector<ServedPlacement> block = {base};
    block[0].candidates.at(0).placement.unread_contacts = std::move(unread);
    HeldEntries held;
    return ServeStoredModels(whole, block, held, EnergiesStore(), index, Options(), fields,
                             std::vector<double>{1.0},
                             OnItsNode(Settings(), whole.GetComm()));
  };
  const auto plain = serve({});
  const auto masked = serve(std::vector<int>(group0.begin() + 1, group0.end()));
  REQUIRE(plain[0].by == ServedBy::kStoredModel);
  REQUIRE(masked[0].by == ServedBy::kStoredModel);
  const auto &g0 = plain[0].fields[0].groups, &g1 = masked[0].fields[0].groups;
  CHECK(g0.spread[0] > 0.0);
  CHECK(g1.spread[0] == 0.0);
  for (std::size_t k = 1; k < g0.spread.size(); k++)
  {
    CHECK(g1.spread[k] == g0.spread[k]);
    CHECK(g1.potential[k] == g0.potential[k]);
  }
  CHECK(plain[0].unread_contacts == 0);
  CHECK(masked[0].unread_contacts == group0.size() - 1);
  const auto none = serve(group0);
  CHECK(none[0].fields[0].groups.conductors);
  CHECK(std::isnan(none[0].fields[0].groups.potential[0]));
}

TEST_CASE("IdentificationV2 serving THE FOOT IN A COVER: mapped by the taken candidate's "
          "frame, IN inside the covered intervals, OWN-STRETCH outside (P7-R72)",
          "[identificationv2][Serial]")
{
  // A mirroring frame M_p = [[0, 1], [1, 0]], O_p = (2, 3) um, z0 = 0.5 um; one mesh unit
  // 2 um. The owner's stretch S_um (5, 3)-(5, 13) maps to (0, 3)-(10, 3) (x = M_p (u -
  // O_p)), covered [2, 6]: a foot (mesh units) at y = 3, 6 and 2.5 lies at arclength 3, 9
  // and 2 there.
  ServedCover cover;
  ServedCandidate &c = cover.placement.candidates.emplace_back();
  c.placed.origin = {2.0, 3.0};
  c.placed.frame = {0.0, 1.0, 1.0, 0.0};
  c.placed.z0 = 0.5;
  const auto mapped = MappedStretchOf(c.placed, {{{5.0, 3.0}, {5.0, 13.0}}});
  REQUIRE((mapped.size() == 1 && mapped[0].size() == 2));
  CHECK((mapped[0][0] == std::array<double, 2>{0.0, 3.0} &&
         mapped[0][1] == std::array<double, 2>{10.0, 3.0}));
  c.stretch = {{0.0, 3.0, 0.5, 10.0, 3.0, 0.5}};
  cover.placement.taken = 0;
  cover.cover = {{{2.0, 6.0}}};
  const double to_um = 2.0;
  CHECK(FootInCover(cover, {2.5, 3.0, 0.1}, to_um));
  CHECK_FALSE(FootInCover(cover, {2.5, 6.0, 0.1}, to_um));
  CHECK(FootInCover(cover, {2.5, 2.5, 0.1}, to_um));        // the closed end
  CHECK_FALSE(FootInCover(cover, {2.5, 1.0, 0.1}, to_um));  // arclength 0
  // W4d: THE FOOT'S SUB-SLOT: two spans [2, 4], [4, 6] of the sub-slots 1 and 0 of the
  // placement: arclength 3 (y = 3) in the first, the shared end 4 (y = 3.5) the first's, 5
  // (y = 4) the second's, 9 (y = 6) none; a span without its unit is refused.
  cover.spans = {{{2.0, 4.0}, {4.0, 6.0}}};
  cover.span_unit = {{1, 0}};
  CHECK(FootSubSlot(cover, {2.5, 3.0, 0.1}, to_um) == 1);
  CHECK(FootSubSlot(cover, {2.5, 3.5, 0.1}, to_um) == 1);
  CHECK(FootSubSlot(cover, {2.5, 4.0, 0.1}, to_um) == 0);
  CHECK(FootSubSlot(cover, {2.5, 6.0, 0.1}, to_um) == -1);
  cover.span_unit = {{1}};
  CHECK_THROWS_AS(FootSubSlot(cover, {2.5, 4.0, 0.1}, to_um), std::logic_error);
  // The spans in bytes with the cover.
  cover.span_unit = {{1, 0}};
  const auto back = UnpackServedCovers(PackServedCovers({cover}));
  REQUIRE(back.size() == 1);
  CHECK((back[0].spans == cover.spans && back[0].span_unit == cover.span_unit &&
         back[0].cover == cover.cover));
  // Nothing covered: every foot is OWN-STRETCH.
  cover.cover = {{}};
  CHECK_FALSE(FootInCover(cover, {2.5, 3.0, 0.1}, to_um));
}

TEST_CASE("IdentificationV2 serving THE CELL FORM'S STORED SIDE: a^T D a over the assigned "
          "sub-slots of a D-READ build; its word and pieces through the records",
          "[identificationv2][Serial]")
{
  // W5 (page F8; EC (e1); decision 2572): a build's cell form planted as its own SA
  // responses' Q (D_s = Q_SA,s), so that its energy over the assigned sub-slots is the
  // served SA energy (one form, the amplitudes Q uses: within 1e-14 of it); a build of the
  // store as it is keeps its word and energy 0; the records carry the word, cell_stored and
  // the pieces without D (the assigned sub-slots); CONDUCTORS at part 1: raw, nothing;
  // OwnedCellEnergy refuses a cell not read and a slot it lacks.
  HeldEntries held;
  std::vector<ServedPlacement> block = {Served(0, kOneGroup, held, kI, {0.0, 0.0}),
                                        Served(1, kThreeGroups, held, kTurn, {5.0, -3.0})};
  StoredBuild &planted = held.builds.at(kThreeGroups);
  const std::string as_stored = CellStateWord(held.builds.at(kOneGroup).cell);
  REQUIRE(as_stored != kCellReadWord);
  planted.cell = StoredCell{};
  planted.cell.state = CellState::kRead;
  for (const auto &r : planted.stored.responses)
  {
    if (r.type == "SA")
    {
      planted.cell.sub_slots.resize(
          std::max(planted.cell.sub_slots.size(), static_cast<std::size_t>(r.slot) + 1));
      planted.cell.sub_slots[static_cast<std::size_t>(r.slot)].D = r.Q;
    }
  }
  auto serial = DeviceBox(6);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  DeviceFields fields(mesh);
  const std::vector<double> excitation = {1.0, 1.0};
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const auto out =
      ServeStoredModels(mesh, block, held, EnergiesStore(), index, Options(),
                        fields.pointers, excitation, OnItsNode(Settings(), mesh.GetComm()));
  REQUIRE(out.size() == 2);
  for (std::size_t p = 0; p < 2; p++)
  {
    CAPTURE(p);
    REQUIRE(out[p].by == ServedBy::kStoredModel);
    REQUIRE(out[p].fields.size() == 2);
    const auto &pf = out[p].fields[0];
    const auto sa = std::find_if(pf.energies.begin(), pf.energies.end(),
                                 [](const TypeEnergy &e) { return e.type == "SA"; });
    REQUIRE(sa != pf.energies.end());
    const auto records = RecordsOfPlacement(block[p], out[p], 10 + p, 2);
    REQUIRE(records.size() == 2);
    CHECK(records[1].record.word == kConductorsWord);  // part 1: raw, nothing of D
    CHECK(records[1].record.cell_stored == 0.0);
    CHECK(records[1].record.pieces_without_d == 0);
    const auto &r = records[0];
    if (p == 0)  // the store's build as it is
    {
      CHECK(out[p].cell_word == as_stored);
      CHECK(pf.cell == 0.0);
      CHECK(r.cell_word == as_stored);
      CHECK(r.record.cell_stored == 0.0);
      CHECK(r.record.pieces_without_d ==
            static_cast<std::int64_t>(block[p].sub_slots.size()));
      continue;
    }
    CHECK(out[p].cell_word == kCellReadWord);
    INFO("cell " << pf.cell << " SA " << sa->energy);
    CHECK(sa->energy > 0.0);
    CHECK(std::abs(pf.cell - sa->energy) <= 1e-14 * sa->energy);
    CHECK(r.cell_word == kCellReadWord);
    CHECK(r.record.cell_stored == pf.cell);
    CHECK(r.record.pieces_without_d == 0);
    const auto gathered = GatherServedRecords(records, MPI_COMM_SELF);
    REQUIRE(gathered.size() == 2);
    CHECK(gathered[0].cell_word == kCellReadWord);
    CHECK(gathered[0].record.cell_stored == pf.cell);
  }
  const std::vector<int> beyond = {static_cast<int>(planted.cell.sub_slots.size())};
  CHECK_THROWS_AS(OwnedCellEnergy(planted.cell, out[1].fields[0].amplitudes, beyond),
                  std::logic_error);
  CHECK_THROWS_AS(OwnedCellEnergy(held.builds.at(kOneGroup).cell,
                                  out[0].fields[0].amplitudes, std::vector<int>{0}),
                  std::logic_error);
}

TEST_CASE(
    "IdentificationV2 serving MODEL-MALFORMED: a taken model whose wall's sheet flags "
    "are not one a vertex, or that stores no response of a Type, refuses its "
    "placement to the owner's own runs, never a stop (WR-R86)",
    "[identificationv2][Serial]")
{
  HeldEntries held;
  auto one = Served(0, kOneGroup, held, kI, {0.0, 0.0});
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  PlacementServing out;
  TakeStoredModel(one, held, EnergiesStore(), index, Options(), Settings().t_um, out);
  REQUIRE(out.by == ServedBy::kStoredModel);  // as built: sound
  StoredBuild &build = held.builds.at(kOneGroup);
  const auto sheet = build.sheet;
  REQUIRE(!sheet.empty());
  build.sheet.pop_back();  // what WallContactRuns would refuse by a throw
  TakeStoredModel(one, held, EnergiesStore(), index, Options(), Settings().t_um, out);
  CHECK(one.taken == 0);
  CHECK(out.by == ServedBy::kSectionMalformed);
  CHECK(out.word == kModelMalformedWord);
  build.sheet = sheet;
  TakeStoredModel(one, held, EnergiesStore(), index, Options(), Settings().t_um, out);
  CHECK(out.by == ServedBy::kStoredModel);
  // A Type of record with no stored response (RecordsOfPlacement's throw before).
  const auto responses = build.stored.responses;
  std::erase_if(build.stored.responses,
                [](const StoredResponse &r) { return r.type == kServedTypeNames[2]; });
  REQUIRE(build.stored.responses.size() < responses.size());
  TakeStoredModel(one, held, EnergiesStore(), index, Options(), Settings().t_um, out);
  CHECK(out.by == ServedBy::kSectionMalformed);
  CHECK(out.word == kModelMalformedWord);
  const auto records = RecordsOfPlacement(one, out, 7, 2);
  REQUIRE(records.size() == 2);
  for (const auto &r : records)
  {
    CHECK(r.record.by == ServedBy::kSectionMalformed);
    CHECK(r.record.word == kModelMalformedWord);
    CHECK(r.pieces == 0);  // no stored model's numbers
  }
  build.stored.responses = responses;
}

TEST_CASE("IdentificationV2 serving MODEL-MALFORMED IN A BLOCK: a held model the product "
          "cannot use is served by the block to the owner's own runs at every part, like "
          "DRIVE, SLOTS and NO-SHARED-GROUP and unlike CONDUCTORS (WR-R86; re-check m2)",
          "[identificationv2][Serial]")
{
  // The fallback set's rule, ServeEnergies' one cause-specific line, value by value.
  const std::array<bool, kServedByCount> own_runs = {false, false, false, true, true,
                                                     false, false, true,  true};
  for (std::size_t b = 0; b < kServedByCount; b++)
  {
    CAPTURE(b);
    CHECK(OwnRunsAtEveryPart(static_cast<ServedBy>(b)) == own_runs[b]);
  }
  CHECK(OwnRunsAtEveryPart(ServedBy::kSectionMalformed));
  // The load refuses both malformed forms (MEMBER-MISSING; the sheet's shape), so a held
  // build is broken here, as the product would hold it, and the block served.
  HeldEntries held;
  std::vector<ServedPlacement> block = {Served(0, kOneGroup, held, kI, {0.0, 0.0}),
                                        Served(1, kThreeGroups, held, kTurn, {5.0, -3.0})};
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  held.builds.at(kOneGroup).sheet.pop_back();
  auto serial = DeviceBox(6);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  DeviceFields fields(mesh);
  const std::vector<double> excitation = {1.0, 1.0};
  const auto served =
      ServeStoredModels(mesh, block, held, EnergiesStore(), index, Options(),
                        fields.pointers, excitation, OnItsNode(Settings(), mesh.GetComm()));
  REQUIRE(served.size() == 2);
  CHECK(served[0].by == ServedBy::kSectionMalformed);
  CHECK(served[0].word == kModelMalformedWord);
  CHECK(served[0].fields.empty());                // nothing of the stored model read
  CHECK(served[1].by == ServedBy::kStoredModel);  // its neighbour served as before
  const auto records = RecordsOfPlacement(block[0], served[0], 100, excitation.size());
  REQUIRE(records.size() == excitation.size());
  for (const auto &r : records)
  {
    CHECK(r.record.by == ServedBy::kSectionMalformed);
    CHECK(r.record.word == kModelMalformedWord);
    CHECK(r.pieces == 0);
  }
}

TEST_CASE("IdentificationV2 serving THE CHUNK'S BYTE LAW: the triangle budget counting the "
          "field parts, the headroom, a cgroup limit's text and a rank's chunk by known "
          "answer",
          "[identificationv2][Serial][Parallel]")
{
  const double mib64 = 64.0 * 1024.0 * 1024.0;
  CHECK(kChunkBytesLeast == mib64);
  // The budget: floor(bytes / (once + a_part x parts)); at least 1; never above `most`.
  CHECK(ChunkTriangleBudget(1000000, 6, kChunkBytesLines, mib64) == 19784);  // 3,392 B
  CHECK(ChunkTriangleBudget(1000000, 24, kChunkBytesLines, mib64) == 9039);  // 7,424 B
  CHECK(ChunkTriangleBudget(1000000, 3, kChunkBytesProjected, mib64) == 51781);
  CHECK(ChunkTriangleBudget(1000000, 6, kChunkBytesLines, 100.0) == 1);
  CHECK(ChunkTriangleBudget(1000, 6, kChunkBytesLines, mib64) == 1000);
  CHECK(ChunkTriangleBudget(1000, 6, kChunkBytesLines, 0.0) == 1000);  // nothing measured
  // The headroom: the total less the resident, never above the available, never below 0.
  CHECK(HeadroomBytes(100.0, 30.0, 0.0) == 70.0);
  CHECK(HeadroomBytes(100.0, 30.0, 50.0) == 50.0);
  CHECK(HeadroomBytes(100.0, 130.0, 0.0) == 0.0);
  CHECK(HeadroomBytes(0.0, 30.0, 50.0) == -1.0);  // not read: unknown
  CHECK(CgroupLimitBytes("max\n") == 0.0);
  CHECK(CgroupLimitBytes(" 8589934592\n") == 8589934592.0);
  CHECK((CgroupLimitBytes("") == 0.0 && CgroupLimitBytes("12k") == 0.0));
  // A rank's chunk: the floor on a chip node (5 % of 150 GB over 192 ranks is 39 MB), the
  // run's scale on one rank holding 5.3 GB, the headroom's share on a full node; unknown
  // headroom: no bound. A run that holds less never gets less than the floor.
  CHECK(ChunkRankBytes(1.45e12, 1.5e11, 192) == mib64);
  CHECK(ChunkRankBytes(1.45e12, 7.5e10, 192) == mib64);
  CHECK(ChunkRankBytes(4.0e11, 5.3e9, 1) == 0.05 * 5.3e9);
  CHECK(ChunkRankBytes(1.2e9, 1.5e11, 192) == (1.0 / 12.0) * 1.2e9 / 192.0);
  CHECK(ChunkRankBytes(-1.0, 5.3e10, 1) == 0.05 * 5.3e10);
  CHECK(ChunkRankBytes(-1.0, 0.0, 0) == mib64);
  // The node's headroom: collective, the same on every rank; bounded by the total.
  const NodeHeadroom node = GetNodeHeadroom(MPI_COMM_WORLD);
  double v[2] = {node.bytes, static_cast<double>(node.ranks)}, w[2] = {v[0], v[1]};
  Mpi::GlobalMin(2, v, MPI_COMM_WORLD);
  Mpi::GlobalMax(2, w, MPI_COMM_WORLD);
  CHECK((v[0] == w[0] && v[1] == w[1] && node.ranks >= 1));
  CHECK((node.bytes < 0.0 || node.bytes <= node.total));
}

// THE NODES' READINGS COMBINED (NodeHeadroomOf, pure; GetNodeHeadroom over the ranks): a
// headroom read wrong passes every output (the law's numbers are memory caps), so the
// combination is held to known answers and the ranks' reduction to the hand one.
TEST_CASE("IdentificationV2 serving THE NODES' HEADROOM: NodeHeadroomOf by known answer, "
          "GetNodeHeadroom over the ranks equal to the hand reduction of their readings",
          "[identificationv2][Serial][Parallel]")
{
  const auto same = [](const NodeHeadroom &a, const std::array<double, 6> &b)
  {
    return a.bytes == b[0] && a.total == b[1] && a.available == b[2] &&
           a.resident_least == b[3] && a.resident_most == b[4] &&
           static_cast<double>(a.ranks) == b[5];
  };
  const NodeMemory a = {100.0, 50.0, 30.0, 4}, b = {200.0, 120.0, 20.0, 8};
  // One node: min(100 - 30, 50); two nodes of different readings, in either order.
  CHECK(same(NodeHeadroomOf({&a, 1}), {50.0, 100.0, 50.0, 30.0, 30.0, 4.0}));
  const std::vector<NodeMemory> ab = {a, b}, ba = {b, a};
  CHECK(same(NodeHeadroomOf(ab), {50.0, 100.0, 50.0, 20.0, 30.0, 8.0}));
  CHECK(same(NodeHeadroomOf(ba), {50.0, 100.0, 50.0, 20.0, 30.0, 8.0}));
  // The available memory not read: the total less the resident (70 and 180: the least).
  const std::vector<NodeMemory> no_available = {{100.0, 0.0, 30.0, 4},
                                                {200.0, 0.0, 20.0, 8}};
  CHECK(same(NodeHeadroomOf(no_available), {70.0, 100.0, 0.0, 20.0, 30.0, 8.0}));
  // A total of 0 (nothing read) on one node: the refusal value -1 (unknown); no node: the
  // default.
  const std::vector<NodeMemory> unread = {a, {0.0, 50.0, 30.0, 2}};
  CHECK(same(NodeHeadroomOf(unread), {-1.0, 0.0, 50.0, 30.0, 30.0, 4.0}));
  CHECK(same(NodeHeadroomOf({}), {-1.0, 0.0, 0.0, 0.0, 0.0, 1.0}));
  // Over the ranks: each rank's own reading (planted: they differ by rank, every other rank
  // reads no available memory) against the hand reduction over the nodes of this run.
  MPI_Comm comm = MPI_COMM_WORLD, node;
  const int rank = Mpi::Rank(comm), P = Mpi::Size(comm);
  MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
  int first = rank;  // a node's name: its lowest rank
  Mpi::GlobalMin(1, &first, node);
  MPI_Comm_free(&node);
  const std::array<double, 3> own = {1000.0 + 10.0 * rank,
                                     (rank % 2) ? 0.0 : 900.0 - 50.0 * rank, 5.0 + rank};
  const std::array<double, 4> mine = {static_cast<double>(first), own[0], own[1], own[2]};
  std::vector<double> all(4 * static_cast<std::size_t>(P));
  MPI_Allgather(mine.data(), 4, MPI_DOUBLE, all.data(), 4, MPI_DOUBLE, comm);
  constexpr double inf = std::numeric_limits<double>::infinity();
  std::array<double, 6> hand = {inf, inf, inf, inf, -inf, -inf};
  for (int i = 0; i < P; i++)
  {
    double resident = 0.0, ranks = 0.0;  // rank i's node: its ranks' sum and number
    for (int j = 0; j < P; j++)
    {
      resident += (all[4 * j] == all[4 * i]) ? all[4 * j + 3] : 0.0;
      ranks += (all[4 * j] == all[4 * i]) ? 1.0 : 0.0;
    }
    hand[0] = std::min(hand[0], HeadroomBytes(all[4 * i + 1], resident, all[4 * i + 2]));
    hand[1] = std::min(hand[1], all[4 * i + 1]);
    hand[2] = std::min(hand[2], all[4 * i + 2]);
    hand[3] = std::min(hand[3], resident);
    hand[4] = std::max(hand[4], resident);
    hand[5] = std::max(hand[5], ranks);
  }
  CAPTURE(rank, P, hand[0], hand[3], hand[5]);
  CHECK(same(GetNodeHeadroom(comm, &own), hand));
  CHECK(static_cast<double>(GetNodeHeadroom(comm).ranks) == hand[5]);  // its own reading
}

TEST_CASE(
    "IdentificationV2 serving THE RUN'S ROUNDS BY WHERE THE CELLS ARE: a rank's round "
    "within the budget, the rounds' most near the most in all",
    "[identificationv2][Serial]")
{
  using I = std::vector<int>;
  using W = std::vector<std::int64_t>;
  std::array<double, 2> load = {0.0, 0.0};
  // Two ranks, two placements each of 10 triangles (one a round by the budget), one whose
  // cells rank 0 holds and one rank 1's: the consecutive cut would put both rank-0-cell
  // placements in round 0 (20 there, 40 summed); the schedule pairs them apart (20 = the
  // most in all).
  CHECK(ScheduleRounds(I{0, 0, 1, 1}, W{10, 10, 10, 10}, I{0, 1, 0, 1}, 2, 10, &load) ==
        W{0, 1, 1, 0});
  CHECK((load[0] == 20.0 && load[1] == 20.0));
  // Every placement's cells on one rank: nothing to gain (the sum is the most in all); a
  // new round opens only where the rank has room in none.
  CHECK(ScheduleRounds(I{0, 1, 2, 3}, W{10, 10, 10, 10}, I{0, 0, 0, 0}, 4, 100, &load) ==
        W{0, 0, 0, 0});
  CHECK((load[0] == 40.0 && load[1] == 40.0));
  // A placement above the budget is a round of its own on its rank, never cut; the largest
  // first.
  CHECK(ScheduleRounds(I{0, 0}, W{5, 50}, I{1, 0}, 2, 10) == W{1, 0});
  CHECK(ScheduleRounds(I{}, W{}, I{}, 3, 10, &load).empty());
  CHECK((load[0] == 0.0 && load[1] == 0.0));
  CHECK_THROWS_AS(ScheduleRounds(I{0}, W{1}, I{2}, 2, 10), std::logic_error);
  CHECK_THROWS_AS(ScheduleRounds(I{0, 1}, W{1}, I{0, 0}, 2, 10), std::logic_error);
  // A sweep: one round a placement, a rank's round within the budget or one placement
  // alone, the rounds' most summed never below the most in all, the same answer twice.
  std::uint64_t x = 2024;
  const auto next = [&](std::uint64_t m)
  {
    x = x * 6364136223846793005ULL + 1442695040888963407ULL;
    return (x >> 33) % m;
  };
  for (int trial = 0; trial < 30; trial++)
  {
    const int ranks = 1 + trial % 6;
    const std::int64_t budget = 30 + 7 * (trial % 4);
    I owner, cell;
    W w;
    for (int k = 0; k < 5 + 9 * trial; k++)
    {
      owner.push_back(static_cast<int>(next(ranks)));
      cell.push_back(static_cast<int>(next(ranks)));
      w.push_back(1 + static_cast<std::int64_t>(next((trial % 5 == 0) ? 60 : 25)));
    }
    const auto round = ScheduleRounds(owner, w, cell, ranks, budget, &load);
    REQUIRE(round.size() == w.size());
    CHECK(ScheduleRounds(owner, w, cell, ranks, budget) == round);
    std::map<std::pair<std::int64_t, int>, std::pair<std::int64_t, int>>
        in;  // (round, rank)
    for (std::size_t k = 0; k < w.size(); k++)
    {
      REQUIRE((round[k] >= 0 && round[k] < static_cast<std::int64_t>(w.size())));
      auto &held = in[{round[k], owner[k]}];
      held.first += w[k], held.second++;
    }
    for (const auto &[key, held] : in)
    {
      CHECK((held.first <= budget || held.second == 1));
    }
    CHECK(load[0] >= load[1]);
  }
}

TEST_CASE(
    "IdentificationV2 serving THE RUN'S ROUNDS: a stored model's record that takes no "
    "candidate stops the run on every rank, named",
    "[identificationv2][Serial][Parallel]")
{
  // The last rank's one placement is served by a stored model (its record's word) and
  // takes candidate -1 (none): every rank stops, the placement and its rank named.
  auto serial = DeviceBox(2);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const int P = Mpi::Size(MPI_COMM_WORLD), rank = Mpi::Rank(MPI_COMM_WORLD);
  std::vector<ServedPlacement> block((rank == P - 1) ? 1 : 0);
  std::vector<PlacementServing> out(block.size());
  for (auto &o : out)
  {
    o.by = ServedBy::kStoredModel;
  }
  const HeldEntries held;
  ChunkRounds made;
  const std::string name = "placement 0 of rank " + std::to_string(P - 1) +
                           " is served by a stored model and takes candidate -1 of 0";
  std::string text;
  CHECK_THROWS_AS(
      [&]()
      {
        try
        {
          RoundsOfBlocks(mesh, block, out, held, OnItsNode(Settings(), mesh.GetComm()),
                         made);
        }
        catch (const std::runtime_error &e)
        {
          text = e.what();
          throw;
        }
      }(),
      std::runtime_error);
  CHECK(text.rfind("IDENTIFICATION v2 STOP in the serving: ", 0) == 0);
  CHECK(text.find(name) != std::string::npos);  // on every rank
}

// THE KEY'S PASS'S KEPT TERMS UNDER THE BATCH LAW (KeptTermsFields, pure): a count read
// wrong passes every output (terms kept or formed again at the ledger are the same bits),
// so the count is held to known answers: the running sum of the fields' own bytes with the
// stored models' chunk's growth by kChunkResidentShare of them (x 1.05) within the slack.
TEST_CASE("IdentificationV2 serving THE KEPT TERMS' SLACK: the fields that keep their "
          "terms by known answer, the boundaries, and more slack never fewer fields",
          "[identificationv2][Serial]")
{
  const double T = 1024.0 * 1024.0;  // a field's terms: 1 MiB on the node with the most
  const double grown = 1.0 + kChunkResidentShare;  // 1.05: T a field takes 1.05 T
  const std::vector<double> four(4, T);
  // The slack exactly three fields' terms x 1.05: three of four keep theirs; a byte less,
  // or three fields' terms alone (the chunk's growth not counted): two.
  CHECK(KeptTermsFields(grown * (3.0 * T), four) == 3);
  CHECK(KeptTermsFields(grown * (3.0 * T) - 1.0, four) == 2);
  CHECK(KeptTermsFields(3.0 * T, four) == 2);
  CHECK(KeptTermsFields(grown * (4.0 * T), four) == 4);
  // One field: kept within the slack, else not; no field: none.
  CHECK(KeptTermsFields(grown * T, std::vector<double>{T}) == 1);
  CHECK(KeptTermsFields(grown * T - 1.0, std::vector<double>{T}) == 0);
  CHECK(KeptTermsFields(T, std::vector<double>{T}) == 0);
  CHECK(KeptTermsFields(T, std::vector<double>{}) == 0);
  // Fields of no terms' bytes: kept at a slack of 0, none below it.
  CHECK(KeptTermsFields(0.0, std::vector<double>(3, 0.0)) == 3);
  CHECK(KeptTermsFields(-1.0, std::vector<double>(3, 0.0)) == 0);
  // No law read (infinity): every field; a slack that is not a number: none.
  CHECK(KeptTermsFields(std::numeric_limits<double>::infinity(), four) == 4);
  CHECK(KeptTermsFields(std::numeric_limits<double>::quiet_NaN(), four) == 0);
  // Fields of unequal bytes: the run from the first; a smaller field after it is not kept.
  const std::vector<double> mixed = {T, 3.0 * T, T};
  CHECK(KeptTermsFields(2.5 * T, mixed) == 1);
  CHECK(KeptTermsFields(grown * (4.0 * T), mixed) == 2);
  CHECK(KeptTermsFields(4.0 * T, mixed) == 1);
  // More slack: as many fields or more.
  std::size_t last = 0;
  for (const double s : {-T, 0.0, 0.5 * T, T, 2.0 * T, 4.5 * T, 5.0 * T, 1.0e30})
  {
    const std::size_t kept = KeptTermsFields(s, mixed);
    CHECK(kept >= last);
    last = kept;
  }
  CHECK(last == 3);
}

namespace
{

// The section pass alone through ServeEnergies: the store's section build on two section
// home's runs (no placement); the route's store read as the serving reads it.
struct SectionHomeRoute
{
  ServingRoute route;
  ServingPlan plan;
  std::string section;
};

SectionHomeRoute SectionHomeRuns()
{
  SectionHomeRoute s;
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const auto row = std::find_if(index.rows.begin(), index.rows.end(), [](const auto &r)
                                { return r.family == "SECTION" && r.state == "BUILT"; });
  REQUIRE(row != index.rows.end());
  s.section = row->name;
  HeldEntries held;
  HoldEntries(held, EnergiesStore(), index, {s.section}, Options());
  const int side = held.builds.at(s.section).entry.at("substrate_side").get<int>();
  s.plan.stretches = {RunAlong(0, -1, ServedBy::kSectionOwner, s.section, 0.0, side),
                      RunAlong(1, -1, ServedBy::kSectionOwner, s.section, 5.0, side)};
  s.route.store = EnergiesStore();
  s.route.checked = StoreReadCheckedEntries(EnergiesStore(), Options());
  return s;
}

}  // namespace

TEST_CASE("IdentificationV2 serving A READ CELL FORM WITHOUT ITS SUB-SLOT AT THE RECORDS: "
          "a run's cell energy refused stops every rank by name",
          "[identificationv2][Serial][Parallel]")
{
  // The store's section holds no cell form: the walk forms no cell energy and drops the
  // amplitudes. The section hook, after the walk and before the records, gives the pass's
  // held section (the serving's own object) a read cell form with no sub-slot: a run's cell
  // energy, over stations the walk formed none for, is then refused by OwnedCellEnergy, and
  // the serving stops on every rank by its name with that refusal's text.
  const auto s = SectionHomeRuns();
  const std::vector<double> excitation = {1.0, 1.0};
  const ServingRunSettings settings = {Settings(), 4, 1.9};
  auto serial = DeviceBox(6);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  DeviceFields fields(mesh);
  std::array<double, 2> planted = {};  // the ranks that planted it; read before
  std::string told;
  try
  {
    ServeEnergies(mesh, s.route, Mpi::Root(mesh.GetComm()) ? s.plan : ServingPlan(),
                  Options(), fields.pointers, excitation, settings, {}, excitation.size(),
                  [&](const SectionPass &pass)
                  {
                    auto &held = const_cast<HeldEntries &>(pass.held);
                    const auto b = held.builds.find(s.section);
                    if (b != held.builds.end())
                    {
                      planted[1] += (b->second.cell.state == CellState::kRead) ? 1.0 : 0.0;
                      b->second.cell = StoredCell{};
                      b->second.cell.state = CellState::kRead;
                      planted[0] += 1.0;
                    }
                  });
  }
  catch (const std::runtime_error &e)
  {
    told = e.what();
  }
  Mpi::GlobalSum(2, planted.data(), mesh.GetComm());
  CAPTURE(told);
  CHECK(planted[0] > 0.0);
  CHECK(planted[1] == 0.0);
  CHECK(told.rfind("IDENTIFICATION v2 STOP in the serving: ", 0) == 0);
  CHECK(told.find("the cell form holds no sub-slot 0") != std::string::npos);
}

TEST_CASE(
    "IdentificationV2 serving THE SECTION PASS CONSUMES THE AMPLITUDES: no station the "
    "walk formed keeps them; a read cell form's p + 1 stations carry its energy",
    "[identificationv2][Serial][Parallel]")
{
  // The serving's own walk settings: at the section hook every station and field whose
  // energies the walk formed keeps no amplitudes, and has a cell energy exactly where its
  // build's cell form is read and it is a p + 1 station (set 0). The store's section holds
  // no cell form, so here none has one; the walk's forming of it is the stations' cases'.
  const auto s = SectionHomeRuns();
  const std::vector<double> excitation = {1.0, 1.0};
  const ServingRunSettings settings = {Settings(), 4, 1.9};
  auto serial = DeviceBox(6);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  DeviceFields fields(mesh);
  std::array<double, 4> n = {};  // formed; with amplitudes; with a cell energy; read set 0
  ServeEnergies(mesh, s.route, Mpi::Root(mesh.GetComm()) ? s.plan : ServingPlan(),
                Options(), fields.pointers, excitation, settings, {}, excitation.size(),
                [&](const SectionPass &pass)
                {
                  for (const auto &app : pass.applications)
                  {
                    const auto &at = pass.stations.at(app.stretch).stations;
                    const auto b =
                        pass.held.builds.find(pass.stretches.at(app.stretch).build);
                    const bool read = b != pass.held.builds.end() &&
                                      b->second.cell.state == CellState::kRead;
                    for (std::size_t j = 0; j < app.stations.size(); j++)
                    {
                      for (const auto &x : app.stations[j].fields)
                      {
                        if (!x.energies.empty())
                        {
                          n[0] += 1.0, n[1] += x.amplitudes.empty() ? 0.0 : 1.0;
                          n[2] += x.cell.has_value() ? 1.0 : 0.0;
                          n[3] += (read && at.at(j).set == 0) ? 1.0 : 0.0;
                        }
                      }
                    }
                  }
                });
  Mpi::GlobalSum(4, n.data(), mesh.GetComm());
  CAPTURE(n[0], n[1], n[2], n[3]);
  CHECK(n[0] > 0.0);
  CHECK(n[1] == 0.0);
  CHECK(n[2] == n[3]);
}

TEST_CASE(
    "IdentificationV2 serving A STOP ONE PROCESS RAISES IN THE SECTION PASS'S WALK is "
    "told on every process by name, before and after the values' exchange",
    "[identificationv2][Serial][Parallel]")
{
  // The section pass in the Maxwell form (its fields given apart, an integrand): a piece's
  // values are the field's own, a station's group potentials 0. A first pass reads the
  // highest process that evaluates a piece, reads a station and forms a station's feet
  // (no extra segment); then a stop is planted there, in a piece's values (before the
  // values' exchange, the walk's last collective step), in a station's reading (after it)
  // and in the owner's items (a station's feet, before the walk's first collective step):
  // every process stops by the serving's name with that process's words, and the section
  // hook, called on the first pass, is called on no process. (A process left waiting for
  // the others never ends: the case runs under the test's time limit.)
  const auto s = SectionHomeRuns();
  const ServingRunSettings settings = {Settings(), 4, 1.9};
  auto serial = DeviceBox(6);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  MPI_Comm comm = mesh.GetComm();
  DeviceFields fields(mesh);
  const int rank = Mpi::Rank(comm);
  std::array<int, 3> at = {-1, -1, -1};  // evaluated a piece; read a station; its feet
  int planted = 0, where = -1;  // 1: a piece's values, 2: a station's reading, 3: its feet
  int hooked = 0;               // the section hook was called on this process
  SectionIntegrand integrand;
  integrand.piece = [&](const mfem::ParGridFunction *field, int cell,
                        std::span<const mfem::IntegrationPoint> ip,
                        const std::array<double, 3> &, const std::array<double, 3> &,
                        std::span<double> values)
  {
    at[0] = rank;
    if (planted == 1 && rank == where)
    {
      throw std::runtime_error("a piece's values refused here");
    }
    for (std::size_t q = 0; q < ip.size(); q++)
    {
      values[q] = field->GetValue(cell, ip[q]);
    }
  };
  integrand.station = [&](std::size_t, std::size_t, std::size_t, const StoredBuild &build,
                          std::span<const WallSubSegment>, std::span<const double>,
                          std::vector<std::vector<PieceValues>> &, GroupPotentials &groups)
  {
    at[1] = rank;
    if (planted == 2 && rank == where)
    {
      throw std::runtime_error("a station's reading refused here");
    }
    groups.potential.assign(static_cast<std::size_t>(build.stored.groups), 0.0);
    groups.spread.assign(static_cast<std::size_t>(build.stored.groups), 0.0);
  };
  integrand.feet = [&](std::size_t, std::size_t, const StoredBuild &, std::uint8_t)
  {  // the owner's items: no extra segment
    at[2] = rank;
    if (planted == 3 && rank == where)
    {
      throw std::runtime_error("a station's feet refused here");
    }
    return std::vector<std::array<double, 6>>{};
  };
  const auto serve = [&]()
  {
    std::string told;
    hooked = 0;
    try
    {
      ServeEnergies(
          mesh, s.route, Mpi::Root(comm) ? s.plan : ServingPlan(), Options(), {}, {},
          settings, {}, fields.pointers.size(), [&](const SectionPass &) { hooked = 1; },
          fields.pointers, integrand);
    }
    catch (const std::runtime_error &e)
    {
      told = e.what();
    }
    return told;
  };
  REQUIRE(serve().empty());
  Mpi::GlobalMax(1, &hooked, comm);
  CHECK(hooked == 1);
  Mpi::GlobalMax(3, at.data(), comm);
  const std::array<int, 3> highest = at;  // `at` is written again by the planted passes
  REQUIRE((highest[0] >= 0 && highest[1] >= 0 && highest[2] >= 0));
  const std::array<std::string, 3> words = {"a piece's values refused here",
                                            "a station's reading refused here",
                                            "a station's feet refused here"};
  for (planted = 1; planted <= 3; planted++)
  {
    where = highest[planted - 1];
    CAPTURE(planted, where);
    CHECK(serve() == "IDENTIFICATION v2 STOP in the serving: the sections at their "
                     "stations: " +
                         words[planted - 1] + "\n");
    Mpi::GlobalMax(1, &hooked, comm);
    CHECK(hooked == 0);  // stopped before the section hook, on every process
  }
}

TEST_CASE(
    "IdentificationV2 serving A THROW INSIDE ONE OF THE WALK'S COLLECTIVE STEPS leaves "
    "the serving as it comes, never as the walk's carried stop",
    "[identificationv2][Serial][Parallel]")
{
  // The device box in hexahedra: the walk's mesh tables (a collective step) refuse a cell
  // that is not a tetrahedron on each process, after their box reductions. That exception
  // is no stop the walk carried: it leaves the serving with its own words, not the
  // serving's stop (which would send one process to tell it while another waited inside
  // the step).
  const auto s = SectionHomeRuns();
  const std::vector<double> excitation = {1.0, 1.0};
  const ServingRunSettings settings = {Settings(), 4, 1.9};
  auto serial =
      mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::HEXAHEDRON, 60.0, 60.0, 60.0);
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    x[0] -= 30.0, x[1] -= 30.0, x[2] -= 30.0;
  }
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  DeviceFields fields(mesh);
  std::string told;
  bool stop = false;
  try
  {
    ServeEnergies(mesh, s.route, Mpi::Root(mesh.GetComm()) ? s.plan : ServingPlan(),
                  Options(), fields.pointers, excitation, settings, {}, excitation.size());
  }
  catch (const SectionWalkStop &e)
  {
    told = e.what(), stop = true;
  }
  catch (const std::exception &e)
  {
    told = e.what();
  }
  CAPTURE(told);
  CHECK(!stop);
  CHECK(told.find("The ruled projection form walks tetrahedral cells only!") !=
        std::string::npos);
  CHECK(told.find("IDENTIFICATION v2 STOP") == std::string::npos);
}

TEST_CASE(
    "IdentificationV2 serving THE DEAL SPREAD BY NODE: the ranks in the order (place in "
    "its node, node) by known answer; one node is the identity; a map that does not "
    "name each rank once stops",
    "[identificationv2][Serial]")
{
  using V = std::vector<int>;
  CHECK(RanksByNodeOrder(V{0, 0, 0, 0}, V{0, 1, 2, 3}) == V{0, 1, 2, 3});  // one node
  // Two nodes of two ranks each, in blocks (0, 1 | 2, 3): block b on node b mod 2; the
  // same nodes taken in turn (0, 2 | 1, 3): the identity again.
  CHECK(RanksByNodeOrder(V{0, 0, 2, 2}, V{0, 1, 0, 1}) == V{0, 2, 1, 3});
  CHECK(RanksByNodeOrder(V{0, 1, 0, 1}, V{0, 0, 1, 1}) == V{0, 1, 2, 3});
  // Four nodes of two at eight ranks; two nodes of four; nodes of three and two.
  CHECK(RanksByNodeOrder(V{0, 0, 2, 2, 4, 4, 6, 6}, V{0, 1, 0, 1, 0, 1, 0, 1}) ==
        V{0, 2, 4, 6, 1, 3, 5, 7});
  CHECK(RanksByNodeOrder(V{0, 0, 0, 0, 4, 4, 4, 4}, V{0, 1, 2, 3, 0, 1, 2, 3}) ==
        V{0, 4, 1, 5, 2, 6, 3, 7});
  CHECK(RanksByNodeOrder(V{0, 0, 0, 3, 3}, V{0, 1, 2, 0, 1}) == V{0, 3, 1, 4, 2});
  // A place named twice on one node; the lists of unequal length: no deal.
  CHECK_THROWS_AS(RanksByNodeOrder(V{0, 0, 2, 2}, V{0, 1, 0, 0}), std::runtime_error);
  CHECK_THROWS_AS(RanksByNodeOrder(V{0, 0, 2}, V{0, 1}), std::runtime_error);
}

TEST_CASE(
    "IdentificationV2 serving THE STORED MODELS' PARTS: the walk's parts and the stage's "
    "other parts on every rank, inside the parts that hold them, and their words",
    "[identificationv2][Serial][Parallel]")
{
  // Log only. A block served at every rank count (placement p on rank p mod np): on every
  // rank each part is at least 0; the walk's parts sum to at most the walk's part (they lie
  // inside it); its counts are those of a walk (a rank's floods test at least one cell
  // each); the stored models' own parts and its named waits (the stops', read after each
  // stop; no line integral here) sum to at most the call's seconds (they lie inside it).
  // Then two ranks' rows by known answer: each new part's most, its rank and least, the
  // named waits, and what no part holds.
  HeldEntries all;
  const std::vector<ServedPlacement> placements = {
      Served(0, kOneGroup, all, kI, {0.0, 0.0}),
      Served(1, kThreeGroups, all, kTurn, {5.0, -3.0}),
      Served(2, kOneGroup, all, kMirror, {-4.0, 6.0}, 1.5)};
  const auto index = ReadStoreIndex(EnergiesStore(), Options());
  const std::vector<double> excitation = {1.0, 1.0};
  auto serial = DeviceBox(6);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const int np = Mpi::Size(mesh.GetComm()), rank = Mpi::Rank(mesh.GetComm());
  std::vector<ServedPlacement> block;
  for (std::size_t p = 0; p < placements.size(); p++)
  {
    if (static_cast<int>(p) % np == rank)
    {
      block.push_back(placements[p]);
    }
  }
  DeviceFields fields(mesh);
  HeldEntries held;
  ChunkRounds r;
  const auto begun = std::chrono::steady_clock::now();
  const auto out = ServeStoredModels(mesh, block, held, EnergiesStore(), index, Options(),
                                     fields.pointers, excitation,
                                     OnItsNode(Settings(), mesh.GetComm()), {}, &r);
  const double call =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - begun).count();
  double walk = 0.0, own = 0.0;
  for (const double s : r.walk)
  {
    CHECK(s >= 0.0);
    walk += s;
  }
  for (const double s : r.seconds)
  {
    CHECK(s >= 0.0);
    own += s;
  }
  for (const double s : r.waits)  // the named waits lie between the parts, inside the call
  {
    CHECK(s >= 0.0);
    own += s;
  }
  CHECK(r.waits[0] == 0.0);
  CHECK(r.waits[1] > 0.0);
  for (std::size_t k = 3; k <= 8; k++)  // ServeStoredModels' own parts of the stage
  {
    CHECK(r.stage[k] >= 0.0);
    own += r.stage[k];
  }
  CHECK(walk <= r.seconds[1]);
  CHECK(own <= call);
  CHECK(r.cells >= r.floods);
  CHECK((r.floods == 0.0 || r.walk[2] > 0.0));       // the floods' own seconds, apart
  CHECK((r.walk_rounds == 0.0 || r.walk[3] > 0.0));  // from the exchange rounds'
  CHECK(r.walk_rounds_most <= r.walk_rounds);
  std::array<double, 2> counts = {r.walk_rounds, r.floods};
  Mpi::GlobalSum(2, counts.data(), mesh.GetComm());
  CHECK(counts[0] > 0.0);
  CHECK(counts[1] > 0.0);
  // The walk's parts against the call's seconds on the case's own clock: the block's
  // applied placements walked again in one call on every process; its parts sum to at most
  // them.
  std::vector<Placement> chunk;
  for (std::size_t i = 0; i < block.size(); i++)
  {
    if (out.at(i).by == ServedBy::kStoredModel && block[i].taken >= 0)
    {
      chunk.push_back(
          block[i].candidates.at(static_cast<std::size_t>(block[i].taken)).placement);
      chunk.back().owned_slots = block[i].sub_slots;
    }
  }
  const auto located = LocatePlacedWalls(mesh, chunk, held, Settings().length_scale,
                                         Settings().walk.delta_out);
  const auto called = std::chrono::steady_clock::now();
  const auto walked = WalkPlacedWalls(mesh, chunk, held, located, Settings().walk);
  const double walk_call =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - called).count();
  double parts = 0.0;
  for (const double s : walked.seconds)
  {
    CHECK(s >= 0.0);
    parts += s;
  }
  CHECK(parts <= walk_call);
  // Two ranks' rows: rank 1 the slower walk's tables and the longer builds read.
  std::array<ChunkRounds, 2> two;
  two[0].seconds = {1.0, 2.0}, two[1].seconds = {1.0, 3.0};
  two[0].walk = {0.5, 0.25, 0.75, 0.25, 0.25}, two[1].walk = {1.5, 0.25, 0.5, 0.5, 0.25};
  two[0].walk_rounds = 6.0, two[0].walk_rounds_most = 4.0, two[0].floods = 10.0;
  two[0].cells = 30.0, two[1].walk_rounds = 8.0, two[1].walk_rounds_most = 5.0;
  two[1].floods = 20.0, two[1].cells = 90.0;
  two[0].stage[3] = 0.5, two[1].stage[3] = 2.5, two[0].stage[10] = 1.0;
  two[0].stage_seconds = 5.75, two[1].stage_seconds = 8.25;  // 0.5 and 0.5 under no part
  two[0].waits = {0.25, 0.5}, two[1].waits = {1.0, 0.25};
  std::vector<double> rows;
  for (int k = 0; k < 2; k++)
  {
    const auto row = StoredModelsRow(two[k], 0);
    rows.insert(rows.end(), row.begin(), row.end());
  }
  const std::string words = StoredModelsPartsWords(rows, two[0], 2);
  CAPTURE(words);
  for (
      const char *says :
      {"; THE WALK'S PARTS (summed over the rounds): its mesh tables and walker made "
       "(waits "
       "in) 1.50 s at most (rank 1), 0.50 s at least; its starts located (waits in) 0.25 s "
       "at most (rank 0), 0.25 s at least; its floods 0.75 s at most (rank 0), 0.50 s at "
       "least;",
       "; its exchange rounds summed 8 at most (rank 1), 6 at least; its exchange rounds "
       "in "
       "one walk 5 at most (rank 1), 4 at least; its items flooded 20 at most (rank 1), 10 "
       "at least; the cells they tested 90 at most (rank 1), 30 at least",
       "; THE STAGE OUTSIDE ITS ROUNDS: the index read and the placements listed (waits "
       "in) 0.00 s at most (rank 0), 0.00 s at least;",
       "the builds read (each placement's candidates) 2.50 s at most (rank 1), 0.50 s at "
       "least;",
       "the records 1.00 s at most (rank 0), 0.00 s at least; THE WAITS WHERE PARTS END: "
       "the line integrals' waits 1.00 s at most (rank 1), 0.25 s at least; the stops' "
       "waits 0.50 s at most (rank 0), 0.25 s at least; under no part (the seconds "
       "between the parts' reads) 0.50 s at most (rank 0), 0.50 s at least;"})
  {
    CHECK(words.find(says) != std::string::npos);
  }
}

TEST_CASE("IdentificationV2 serving THE DEAL UNDER A FORGED NODE MAP: block b on the b-th "
          "process of the map's order; the serving's own map deals each block once",
          "[identificationv2][Serial][Parallel]")
{
  // DealBlocksByNode, the serving's deal, by known answer under forged maps: one node (the
  // identity); two nodes of two in blocks; four nodes of two; a node of three and one of
  // two; blocks dealt again (each its process); a block beyond the processes and a map
  // that names a process twice stop. Then the map the serving reads (NodeMapOf): the
  // blocks 0 .. P - 1 land on P distinct processes, the same on every process.
  using V = std::vector<int>;
  const auto map = [](V node, V index)
  { return NodeMap{std::move(node), std::move(index)}; };
  CHECK(DealBlocksByNode(V{0, 1, 2, 3}, map({0, 0, 0, 0}, {0, 1, 2, 3})) == V{0, 1, 2, 3});
  CHECK(DealBlocksByNode(V{0, 1, 2, 3}, map({0, 0, 2, 2}, {0, 1, 0, 1})) == V{0, 2, 1, 3});
  CHECK(DealBlocksByNode(V{3, 3, 1, 0, 2, 1}, map({0, 0, 2, 2}, {0, 1, 0, 1})) ==
        V{3, 3, 2, 0, 1, 2});
  CHECK(DealBlocksByNode(V{0, 1, 2, 3, 4, 5, 6, 7},
                         map({0, 0, 2, 2, 4, 4, 6, 6}, {0, 1, 0, 1, 0, 1, 0, 1})) ==
        V{0, 2, 4, 6, 1, 3, 5, 7});
  CHECK(DealBlocksByNode(V{4, 2, 0}, map({0, 0, 0, 3, 3}, {0, 1, 2, 0, 1})) == V{2, 1, 0});
  CHECK(DealBlocksByNode(V{}, map({0, 0}, {0, 1})).empty());
  CHECK_THROWS_AS(DealBlocksByNode(V{0, 4}, map({0, 0, 2, 2}, {0, 1, 0, 1})),
                  std::out_of_range);
  CHECK_THROWS_AS(DealBlocksByNode(V{0}, map({0, 0, 2, 2}, {0, 1, 0, 0})),
                  std::runtime_error);
  MPI_Comm comm = MPI_COMM_WORLD;
  const int P = Mpi::Size(comm);
  V blocks(static_cast<std::size_t>(P));
  for (int b = 0; b < P; b++)
  {
    blocks[static_cast<std::size_t>(b)] = b;
  }
  const auto dealt = DealBlocksByNode(blocks, NodeMapOf(comm));
  CHECK(std::set<int>(dealt.begin(), dealt.end()) ==
        std::set<int>(blocks.begin(), blocks.end()));
  V most = dealt, least = dealt;
  Mpi::GlobalMax(P, most.data(), comm);
  Mpi::GlobalMin(P, least.data(), comm);
  CHECK(most == least);
}

}  // namespace palace::identv2
