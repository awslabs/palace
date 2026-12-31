// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "identificationv2checkedentriestesting.hpp"
#include "identificationv2servedbitstesting.hpp"
#include "models/identificationv2application.hpp"
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2maxwellfeet.hpp"
#include "models/identificationv2maxwellruncheck.hpp"
#include "models/identificationv2maxwellserving.hpp"
#include "models/identificationv2maxwelltotals.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// The mesh side's test store (two converted 3D builds: one group, three groups).
fs::path MaxwellStore()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
}
const std::string kOneGroupBuild =
    "3d/95b013290e4146c7b96c48e0a67f52d83a42963ccac2a7774c2cbb165a20ba7c/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";
const std::string kThreeGroupBuild =
    "3d/130982106ee64d7606e4775b74b0d5be89dd7f6b6d4f62a9f417557fa38611e5/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";

StoreReadOptions MaxwellOptions()
{
  StoreReadOptions options;
  options.developer = true;
  return options;
}

// The device box [-30, 30]^3 um, n^3 cubes in tetrahedra.
mfem::Mesh MaxwellBox(int n)
{
  auto mesh =
      mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::TETRAHEDRON, 60.0, 60.0, 60.0);
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    for (int d = 0; d < 3; d++)
    {
      mesh.GetVertex(v)[d] -= 30.0;
    }
  }
  return mesh;
}

// A potential of degree 4 about V_ref = 0.37 V and its field E = -grad V.
constexpr double kScale = 0.002;
double BoxPotential(const mfem::Vector &x)
{
  const double u = x(0) / 30.0, v = x(1) / 30.0, w = x(2) / 30.0;
  return 0.37 +
         kScale * (u * u * v - 0.5 * v * w * w + 0.25 * u * u * u * u + 0.3 * w - 0.2 * u);
}
void BoxField(const mfem::Vector &x, mfem::Vector &E)
{
  const double u = x(0) / 30.0, v = x(1) / 30.0, w = x(2) / 30.0, s = kScale / 30.0;
  E(0) = -s * (2.0 * u * v + u * u * u - 0.2);
  E(1) = -s * (u * u - 0.5 * w * w);
  E(2) = -s * (0.3 - v * w);
}

// A served owner of a converted build placed at frame M with its stored plan centre at d
// (one candidate, the lookup's frame composed, its stretch the stored sub-slots').
ServedPlacement MaxwellServed(std::int64_t owner, const std::string &build,
                              HeldEntries &held, std::array<double, 4> M,
                              std::array<double, 2> d)
{
  std::vector<std::string> names = {build};
  for (const auto &[name, kept] : held.builds)
  {
    if (name != build)
    {
      names.push_back(name);
    }
  }
  HoldEntries(held, MaxwellStore(), ReadStoreIndex(MaxwellStore(), MaxwellOptions()), names,
              MaxwellOptions());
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
  p.owner = owner, p.build = build, p.reading = {0, 0}, p.frame = M, p.z = 0.0;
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

// The walk of a Maxwell read: its rule points as the serving's, the visits recorded.
ServingSettings MaxwellSettings()
{
  ServingSettings s;
  s.t_um = kMatchingToleranceR * 1.9;
  s.walk.tau = kInFaceToleranceOverR * 1.9;
  s.walk.delta_out = kDeltaOutOverR * 1.9;
  s.walk.record_visits = true;
  return s;
}

// The largest |x_i - y_i| over the largest |y_i| (infinite where the sizes differ).
double Relative(const std::vector<double> &x, const std::vector<double> &y)
{
  if (x.size() != y.size() || y.empty())
  {
    return INFINITY;
  }
  double d = 0.0, m = 0.0;
  for (std::size_t i = 0; i < y.size(); i++)
  {
    d = std::max(d, std::abs(x[i] - y[i])), m = std::max(m, std::abs(y[i]));
  }
  return d / m;
}
std::vector<double> Energies(const std::vector<TypeEnergy> &energies, double scale = 1.0)
{
  std::vector<double> out;
  for (const auto &e : energies)
  {
    out.push_back(scale * e.energy);
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 Maxwell serving A POTENTIAL READ AS A MAXWELL FIELD (MX2)",
          "[identificationv2][Serial][Parallel]")
{
  // MXT-3 (the known answer, contract 3.1): E = -grad V of a degree-4 potential about
  // V_ref = 0.37 V read through the serving's own walk (ServeStoredModels' second consumer)
  // as E (Im 0) and as (1 + 2i) E, against the electrostatic route on V in the same call.
  // With the electrostatic contact potentials (the read's phi and V moved by the constant
  // c = V_es,0 - V_mx,0: a + c a(M~ 1, 1), the route being linear) the amplitudes and
  // energies to 1e-12 and 3e-11; with the read's own to 1e-5 and 2e-5 (the stored model's
  // response to a uniform potential). A real field's Im is 0; Im = 2 Re to 1e-14 (energies
  // 4 x); the parts' energies sum to MaxwellSlotEnergies; A_max of (1 + 2i) E is sqrt(5)
  // E's, the same on every rank; the ratio is the reading over it (this V varies over each
  // group's contacts: no 2 % bar is read here).
  MPI_Comm comm = MPI_COMM_WORLD;
  const bool root = Mpi::Root(comm);
  HeldEntries held;
  std::vector<ServedPlacement> block;
  if (root)
  {
    block = {MaxwellServed(0, kOneGroupBuild, held, {1.0, 0.0, 0.0, 1.0}, {0.0, 0.0}),
             MaxwellServed(1, kThreeGroupBuild, held, {0.0, 1.0, -1.0, 0.0}, {5.0, -3.0})};
  }
  // The one-group build's cell form planted as its own SA responses' Q (D_s = Q_SA,s; the
  // wiring's W5 case's form): a part's cell energy over the assigned sub-slots is then its
  // served SA energy (the end-to-end case found a Maxwell read that formed no cell energy
  // and no sub-slot energies: the consistent total's stored side and the rows' units).
  if (root)
  {
    StoredBuild &planted = held.builds.at(kOneGroupBuild);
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
  }
  auto serial = MaxwellBox(6);
  mfem::ParMesh mesh(comm, serial);
  mfem::H1_FECollection h1(4, 3);
  mfem::ParFiniteElementSpace scalar(&mesh, &h1);
  mfem::ParGridFunction V(&scalar);
  mfem::FunctionCoefficient potential(BoxPotential);
  V.ProjectCoefficient(potential);
  mfem::ND_FECollection nd(4, 3);
  mfem::ParFiniteElementSpace vector(&mesh, &nd);
  mfem::ParGridFunction E(&vector), E2(&vector);
  mfem::VectorFunctionCoefficient field(3, BoxField);
  E.ProjectCoefficient(field);
  E2 = E;
  E2 *= 2.0;
  const MaxwellFieldParts parts[2] = {{&E, nullptr}, {&E, &E2}};
  WalkMesh walk(mesh);
  MaxwellHeldWalls walls;
  std::vector<MaxwellPlacementRead> reads(block.size());
  const auto settings = MaxwellSettings();
  const MaxwellFeet feet;  // these walls hold no R2.3 segment
  const ChunkConsumer consumer = [&](const WalkedChunk &chunk)
  {
    if (chunk.last)
    {
      return;  // every rank at once: nothing is read after the last chunk here
    }
    auto r =
        ReadMaxwellChunk(walk, chunk.placements, chunk.located, chunk.walked, chunk.held,
                         walls, parts, settings.walk.tau, feet, settings.t_um);
    for (std::size_t p = 0; p < r.size(); p++)
    {
      reads[chunk.members[p]] = std::move(r[p]);
    }
  };
  const std::vector<const mfem::ParGridFunction *> scalars = {&V};
  // The electrostatic route is given a drive of 1e6 V ONLY so that its round-off bar
  // (kRoundOffBar = sqrt(eps) times the drive, WR-R83) admits this test field, whose
  // contact potentials vary by design (its scale 0.002 V); the drive enters that route only
  // through its bars (asserted below: the same served numbers at 2e6 V), and at 1.0 V it
  // reads this field CONDUCTORS while the Maxwell read serves it: the two routes' bars
  // differ by ruling (the electrostatic one round-off, the Maxwell one a physical
  // remainder; WM-R73).
  const std::vector<double> excitation = {1.0e6};
  const auto index = ReadStoreIndex(MaxwellStore(), MaxwellOptions());
  const auto at_drive = [&](double drive)  // on copies: the call takes its block and held
  {
    auto block_copy = block;
    auto held_copy = held;
    return ServeStoredModels(mesh, block_copy, held_copy, MaxwellStore(), index,
                             MaxwellOptions(), scalars, std::vector<double>{drive},
                             settings, consumer);
  };
  const auto out2 = at_drive(2.0e6), out1 = at_drive(1.0);
  const auto out =
      ServeStoredModels(mesh, block, held, MaxwellStore(), index, MaxwellOptions(), scalars,
                        excitation, settings, consumer);
  const auto amax = FinishMaxwellReads(reads, 2, comm);
  REQUIRE(amax.size() == 2);
  CHECK(std::abs(amax[1] - std::sqrt(5.0) * amax[0]) <= 1.0e-14 * amax[1]);
  double lo = amax[0], hi = amax[0];
  Mpi::GlobalMin(1, &lo, comm);
  Mpi::GlobalMax(1, &hi, comm);
  CHECK(lo == hi);  // the same A_max on every rank (the reads are all on the root)
  if (!root)
  {
    CHECK(out.empty());
    return;
  }
  REQUIRE(out.size() == 2);
  for (std::size_t p = 0; p < 2; p++)
  {
    CAPTURE(p);
    REQUIRE(out[p].by == ServedBy::kStoredModel);
    const auto &r = reads[p];
    if (p == 1 && !r.refusal.empty())
    {
      CHECK(r.refusal.find("NO-SHARED-GROUP") != std::string::npos);
      continue;
    }
    REQUIRE(r.refusal.empty());
    REQUIRE(r.untiled == 0);
    REQUIRE(r.fields.size() == 2);
    const PlacementField &es = out[p].fields.at(0);
    REQUIRE_FALSE(es.groups.conductors);
    CHECK(out2.at(p).fields.at(0).amplitudes == es.amplitudes);  // bit for bit
    CHECK(Energies(out2.at(p).fields.at(0).energies) == Energies(es.energies));
    CHECK(out1.at(p).fields.at(0).groups.conductors);  // at 1.0 V: round-off, CONDUCTORS
    const std::string &name = block[p].candidates[0].placement.build;
    const StoredBuild &build = held.builds.at(name);
    const MaxwellHeldWall &hw = walls.at(name);
    const auto &slots = block[p].sub_slots;
    const MaxwellFieldRead &read = r.fields[0].read;
    CHECK((read.has_reading && read.ratio == read.reading / amax[0]));
    const double c = es.groups.potential.at(0) - read.V[0].at(0);
    MaxwellFieldRead ones;
    ones.phi[0].assign(build.stored.X.size() / 3, 1.0);
    ones.phi[1].assign(build.stored.X.size() / 3, 0.0);
    ones.V[0].assign(build.stored.groups, 1.0);
    ones.V[1].assign(build.stored.groups, 0.0);
    std::vector<double> b1[2];
    MedianLoad(build.stored, hw.wall, ones, {}, b1);
    const auto a1 = ProjectWallLoad(build.stored, build.prepared, b1[0], ones.V[0]);
    const auto &a = r.fields[0].part[0].amplitudes;
    std::vector<double> same = a, twice = a;
    for (std::size_t i = 0; i < a.size(); i++)
    {
      same[i] += c * a1.at(i), twice[i] *= 2.0;
    }
    CHECK(Relative(same, es.amplitudes) <= 1.0e-12);
    CHECK(Relative(Energies(OwnedSlotEnergies(build.stored, same, slots)),
                   Energies(es.energies)) <= 3.0e-11);
    CHECK(Relative(a, es.amplitudes) <= 1.0e-5);
    CHECK(Relative(Energies(r.fields[0].part[0].energies), Energies(es.energies)) <=
          2.0e-5);
    const auto &im = r.fields[0].part[1].amplitudes;
    CHECK(std::all_of(im.begin(), im.end(), [](double x) { return x == 0.0; }));
    CHECK(r.fields[1].part[0].amplitudes == a);
    CHECK(Relative(r.fields[1].part[1].amplitudes, twice) <= 1.0e-14);
    CHECK(Relative(Energies(r.fields[1].part[1].energies),
                   Energies(r.fields[0].part[0].energies, 4.0)) <= 1.0e-14);
    const auto both = MaxwellSlotEnergies(build.stored, r.fields[1].part[0].amplitudes,
                                          r.fields[1].part[1].amplitudes, slots);
    auto sum = Energies(r.fields[1].part[0].energies);
    const auto second = Energies(r.fields[1].part[1].energies);
    for (std::size_t i = 0; i < sum.size() && i < second.size(); i++)
    {
      sum[i] += second[i];
    }
    CHECK(Relative(sum, Energies(both)) <= 1.0e-15);
    // Every part's energies a sub-slot (W4d) and its cell form's energy (W5).
    for (const auto &field : r.fields)
    {
      for (const PlacementField &pf : field.part)
      {
        REQUIRE(pf.slot_energies.size() == slots.size());
        for (std::size_t k = 0; k < slots.size(); k++)
        {
          CHECK(Energies(pf.slot_energies[k]) ==
                Energies(OwnedSlotEnergies(build.stored, pf.amplitudes,
                                           std::vector<int>{slots[k]})));
        }
        const auto sa = std::find_if(pf.energies.begin(), pf.energies.end(),
                                     [](const TypeEnergy &x) { return x.type == "SA"; });
        REQUIRE(sa != pf.energies.end());
        CHECK(std::abs(pf.cell - (p == 0 ? sa->energy : 0.0)) <=
              1.0e-14 * std::abs(sa->energy));
      }
    }
    CHECK((p != 0 || r.fields[0].part[0].cell > 0.0));
  }
}

TEST_CASE("IdentificationV2 Maxwell serving THE READING AT ITS BAR after the last chunk, "
          "field by field (MX2)",
          "[identificationv2][Serial][Parallel]")
{
  // The consumer's last call on planted reads (A_e = 1 at both fields: A_max = 1 on every
  // rank): a reading 1e-11 either side of 2 % makes that field CONDUCTORS (both parts, no
  // amplitudes, no energies) and leaves the other field served as read; a record the chunk
  // served otherwise (its rule points' DRIVE) is not touched.
  auto serial = MaxwellBox(2);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  WalkMesh walk(mesh);
  const MaxwellFieldParts none[2] = {};
  MaxwellServingState state{walk, none, 1.0e-5};
  const double below = kMaxwellReadingBar - 1.0e-11, above = kMaxwellReadingBar + 1.0e-11;
  const double readings[3][2] = {{below, above}, {above, below}, {below, below}};
  state.reads.resize(3);
  for (int i = 0; i < 3; i++)
  {
    for (int f = 0; f < 2; f++)
    {
      auto &mf = state.reads[i].fields.emplace_back();
      mf.read.entry_amplitude = 1.0, mf.read.reading = readings[i][f];
      mf.read.spread = {0.7};      // the core's per-part range: not the record's (MINOR-2)
      mf.group_departure = {0.5};  // the phase-free form: the record's
      for (int p = 0; p < 2; p++)
      {
        mf.part[p].amplitudes = {1.0 + p, 2.0 * f};
        mf.part[p].energies = {{"SA", 3.0 + i}};
      }
    }
  }
  std::vector<std::size_t> members;
  std::vector<Placement> placements;
  LocatedWalls located;
  WalkedWalls walked;
  HeldEntries held;
  std::vector<PlacementServing> serving(3);
  serving[2].by = ServedBy::kSectionDrive, serving[2].word = kDriveWord;
  MaxwellChunkConsumer(state)({members, placements, located, walked, held, serving, true});
  REQUIRE(state.amax.size() == 2);
  CHECK((state.amax[0] == 1.0 && state.amax[1] == 1.0));
  for (int i = 0; i < 2; i++)
  {
    CAPTURE(i);
    REQUIRE(serving[i].fields.size() == 4);
    CHECK(serving[i].by == ServedBy::kStoredModel);
    for (int f = 0; f < 2; f++)
    {
      for (int p = 0; p < 2; p++)
      {
        const auto &pf = serving[i].fields[2 * f + p];
        CAPTURE(f, p);
        CHECK(pf.groups.conductors == (readings[i][f] > kMaxwellReadingBar));
        CHECK(pf.groups.spread == std::vector<double>{0.5});
        CHECK(pf.amplitudes.size() == (pf.groups.conductors ? 0 : 2));
        if (!pf.groups.conductors)
        {
          CHECK(pf.amplitudes == std::vector<double>{1.0 + p, 2.0 * f});
          CHECK(pf.energies.at(0).energy == 3.0 + i);
        }
      }
    }
  }
  CHECK(serving[2].by == ServedBy::kSectionDrive);
  CHECK(serving[2].fields.empty());
}

TEST_CASE("IdentificationV2 Maxwell serving A MAXWELL RUN THROUGH THE SERVING'S DRIVER "
          "(MX4b)",
          "[identificationv2][Serial][Parallel]")
{
  // ServeMaxwellEnergies (WR-R10): one run's 3D pass and section pass on E = -grad V read
  // as two Maxwell fields, E (Im 0) and (1 + 2i) E: every owner's and run's record at the
  // four parts; field 1's real part = field 0's (bit for bit), its imaginary part 4 x
  // (1e-12), field 0's imaginary part 0, the same cause and word at both fields (the
  // reading's ratio is field-free); the placements walked with their visits recorded (no
  // DRIVE: set by the function); the section home's run read through the parts and the
  // integrand (else the section pass refuses the call; the sections' known answers are
  // MXS-1 to MXS-3 and MXS-9); the scale per field >= the 3D pass's A_max > 0; field 1's
  // scale, sections' A_max and A_max sqrt(5) x field 0's. This V does not hold a conductor
  // at one potential: the reading leaves no 3D owner served (a word on each; the section
  // home's run is served, its own group read at its foot, WM-R33; the energies of a served
  // owner against the electrostatic route: MXT-3 above, and the full runs of MX5).
  MPI_Comm comm = MPI_COMM_WORLD;
  const bool root = Mpi::Root(comm);
  HeldEntries all;
  ServingPlan plan;
  plan.placements = {
      MaxwellServed(0, kOneGroupBuild, all, {1.0, 0.0, 0.0, 1.0}, {0.0, 0.0}),
      MaxwellServed(1, kThreeGroupBuild, all, {0.0, 1.0, -1.0, 0.0}, {5.0, -3.0})};
  const auto index = ReadStoreIndex(MaxwellStore(), MaxwellOptions());
  const auto row = std::find_if(index.rows.begin(), index.rows.end(), [](const auto &r)
                                { return r.family == "SECTION" && r.state == "BUILT"; });
  REQUIRE(row != index.rows.end());
  const std::string section = row->name;
  HoldEntries(all, MaxwellStore(), index, {section}, MaxwellOptions());
  ServedStretch home;  // a section home's run, 20 um along x at y = 12 um on z = 0
  home.owner = -1, home.run = 0, home.by = ServedBy::kSectionOwner, home.builds = {section};
  home.stretch.owner = -1, home.stretch.polyline = {-10.0, 12.0, 0.0, 10.0, 12.0, 0.0};
  home.stretch.xi0 = 0.0, home.stretch.xi1 = 20.0;
  home.stretch.substrate_side =
      all.builds.at(section).entry.at("substrate_side").get<int>();
  plan.stretches = {home};
  ServingRoute route;
  route.store = MaxwellStore();
  route.checked = StoreReadCheckedEntries(MaxwellStore(), MaxwellOptions());
  route.owner_row = {100, 101};
  ServingRunSettings settings = {MaxwellSettings(), 4, 1.9};
  settings.models.walk.record_visits = false;  // set by ServeMaxwellEnergies itself
  auto serial = MaxwellBox(6);
  mfem::ParMesh mesh(comm, serial);
  mfem::ND_FECollection nd(4, 3);
  mfem::ParFiniteElementSpace vector(&mesh, &nd);
  mfem::ParGridFunction E(&vector), E2(&vector);
  mfem::VectorFunctionCoefficient field(3, BoxField);
  E.ProjectCoefficient(field);
  E2 = E;
  E2 *= 2.0;
  const MaxwellFieldParts parts[2] = {{&E, nullptr}, {&E, &E2}};
  WalkMesh walk(mesh);
  const MaxwellFeet feet;  // these walls hold no R2.3 segment
  MaxwellServingState state = {walk, parts, MaxwellSettings().walk.tau, &feet, {}, {}, {}};
  const ServingPlan mine = root ? plan : ServingPlan();
  const auto mx =
      ServeMaxwellEnergies(mesh, route, mine, MaxwellOptions(), settings, state);
  REQUIRE((mx.scales.size() == 2 && state.amax.size() == 2));
  for (std::size_t F = 0; F < 2; F++)
  {
    CHECK(mx.scales[F].scale >= state.amax[F]);
  }
  for (const auto &[a, b] : {std::array<double, 2>{mx.scales[0].scale, mx.scales[1].scale},
                             {mx.scales[0].sections, mx.scales[1].sections},
                             {state.amax[0], state.amax[1]}})
  {
    CHECK(std::abs(b - std::sqrt(5.0) * a) <= 1e-12 * b);
  }
  CHECK((mx.scales[0].scale > 0.0 && state.amax[0] > 0.0));  // the 3D reads read the field
  if (!root)
  {
    CHECK(mx.served.records.empty());
    return;
  }
  const auto find = [](const std::vector<ServedRecord> &list, std::int64_t owner,
                       std::int64_t run, std::int32_t f) -> const ServedRecord *
  {
    const auto it = std::find_if(
        list.begin(), list.end(), [&](const ServedRecord &s)
        { return s.record.owner == owner && s.run == run && s.record.field.field == f; });
    return (it != list.end()) ? &*it : nullptr;
  };
  const auto relative = [](const std::array<double, kServedTypes> &x,
                           const std::array<double, kServedTypes> &y, double m)
  {
    double d = 0.0, n = 0.0;
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      d = std::max(d, std::abs(x[T] - m * y[T])), n = std::max(n, std::abs(m * y[T]));
    }
    return (n > 0.0) ? d / n : d;
  };
  CHECK(mx.served.records.size() == 12);  // owners 0 and 1, the home's run: 4 parts each
  for (const auto &[owner, run] : {std::array<std::int64_t, 2>{0, -1}, {1, -1}, {-1, 0}})
  {
    INFO("owner " << owner << " run " << run);
    const ServedRecord *a0 = find(mx.served.records, owner, run, 0),
                       *a1 = find(mx.served.records, owner, run, 1),
                       *b0 = find(mx.served.records, owner, run, 2),
                       *b1 = find(mx.served.records, owner, run, 3);
    REQUIRE((a0 && a1 && b0 && b1));
    INFO("cause " << static_cast<int>(a0->record.by) << " word " << a0->record.word);
    CHECK(b0->record.served == a0->record.served);
    CHECK(relative(a1->record.served, a0->record.served, 0.0) == 0.0);
    CHECK(relative(b1->record.served, a0->record.served, 4.0) <= 1e-12);
    CHECK((a0->record.by == b0->record.by && a0->record.word == b0->record.word));
    CHECK((a1->record.word == a0->record.word && b1->record.word == b0->record.word));
    CHECK(a0->record.by != ServedBy::kSectionDrive);
    // The 3D owners refused by a word; the section home's run served (WM-R33): its own
    // group's interval [0, 5] stops short of the wall and is read at its foot.
    const bool home = owner < 0;
    CHECK((home ? (RecordServed(a0->record) && a0->record.word.empty())
                : (!RecordServed(a0->record) && !a0->record.word.empty())));
  }
}

TEST_CASE("IdentificationV2 Maxwell serving MXT-12 THE TIE RULE of the per-run rows "
          "(MaxwellRunGroups)",
          "[identificationv2][Serial]")
{
  // Ruling WM-R23 (A): per piece the member groups overlapping it on its sheet by more than
  // 2 t (t = 0.02: 0.04) at any station; tied where one stored group's pieces overlap two
  // member groups at ONE station. Would fail: an overlap of 0.01 counted, the facing sheet
  // read as the own one, a tie formed across two stations.
  const std::vector<MaxwellRunPiece> pieces = {{0, 0, kKindGround, -3.0, -1.5},
                                               {1, 0, kKindOwn, 0.0, 3.0},
                                               {1, 1, kKindOwn, 1.0, 3.0}};
  SectionProblem a, split, sliver, facing;
  a.x0 = {std::vector<double>{-3.0, 0.0}, std::vector<double>{}};
  a.x1 = {std::vector<double>{-1.5, 3.0}, std::vector<double>{}};
  a.group = {std::vector<std::int32_t>{0, 1}, std::vector<std::int32_t>{}};
  split = a, sliver = a, facing = a;
  split.x0[0] = {-3.0, 0.0, 1.5}, split.x1[0] = {-1.5, 1.5, 3.0},
  split.group[0] = {0, 1, 2};
  sliver.x0[0] = {-3.0, 0.0, 2.99}, sliver.x1[0] = {-1.5, 2.99, 3.5};
  sliver.group[0] = {0, 1, 2};
  facing.x0[1] = {1.0}, facing.x1[1] = {3.0}, facing.group[1] = {4};
  bool tied = true;
  const SectionProblem *one[1] = {&a};
  CHECK(
      MaxwellRunGroups(pieces, one, 0.02, tied) ==
      "g0 own GROUND [-3 -1.5] -> m0; g1 own OWN [0 3] -> m1; g1 facing OWN [1 3] -> none");
  CHECK_FALSE(tied);
  const SectionProblem *two[1] = {&split};
  CHECK(MaxwellRunGroups(pieces, two, 0.02, tied) ==
        "g0 own GROUND [-3 -1.5] -> m0; g1 own OWN [0 3] -> m1+m2; g1 facing OWN [1 3] -> "
        "none");
  CHECK(tied);
  const SectionProblem *thin[1] = {&sliver};
  CHECK(MaxwellRunGroups(pieces, thin, 0.02, tied).find("[0 3] -> m1;") !=
        std::string::npos);
  CHECK_FALSE(tied);
  SectionProblem facing_only = facing;  // a station whose own sheet holds nothing
  facing_only.x0[0].clear(), facing_only.x1[0].clear(), facing_only.group[0].clear();
  const SectionProblem *across[2] = {&a, &facing_only};  // m1 at one, m4 at the other
  CHECK(MaxwellRunGroups(pieces, across, 0.02, tied) ==
        "g0 own GROUND [-3 -1.5] -> m0; g1 own OWN [0 3] -> m1; g1 facing OWN [1 3] -> m4");
  CHECK_FALSE(tied);
  const SectionProblem *both[1] = {&facing};  // m1 on the own sheet, m4 on the facing one
  MaxwellRunGroups(pieces, both, 0.02, tied);
  CHECK(tied);
  CHECK(MaxwellRunGroups({}, one, 0.02, tied) == "-");
  CHECK_FALSE(tied);
}

namespace
{

// MX4b's section home run served over `comm`: as run 0 of a one-run hand-over (claim kind
// 0, stretch 7), its SectionStretch's owner the run's index as PlanServing sets it.
struct RunCheckServing
{
  std::vector<MaxwellRunCheck> local;
  ServedEnergies whole;
  ServingPlan plan;
  RouteHandOver handover;
  LookupStations stations;
  StoreIndexRow row;
};
RunCheckServing ServeRunChecks(MPI_Comm comm)
{
  RunCheckServing out;
  const auto index = ReadStoreIndex(MaxwellStore(), MaxwellOptions());
  const auto row = std::find_if(index.rows.begin(), index.rows.end(), [](const auto &r)
                                { return r.family == "SECTION" && r.state == "BUILT"; });
  REQUIRE(row != index.rows.end());
  out.row = *row;
  HeldEntries all;
  HoldEntries(all, MaxwellStore(), index, {row->name}, MaxwellOptions());
  ServedStretch home;
  home.owner = -1, home.run = 0, home.by = ServedBy::kSectionOwner,
  home.builds = {row->name};
  home.stretch.owner = 0, home.stretch.polyline = {-10.0, 12.0, 0.0, 10.0, 12.0, 0.0};
  home.stretch.xi0 = 0.0, home.stretch.xi1 = 20.0;
  home.stretch.substrate_side =
      all.builds.at(row->name).entry.at("substrate_side").get<int>();
  out.plan.stretches = {home};
  ServingRoute route;
  route.store = MaxwellStore();
  route.checked = StoreReadCheckedEntries(MaxwellStore(), MaxwellOptions());
  StationRun key;
  key.claim_kind = 0, key.stretch = 7, key.s_lo = 0.0, key.s_hi = 20.0;
  route.handover = RouteHandOver(HandOver());  // an empty hand-over, written explicitly
  route.handover.Whole().runs = {key}, route.handover.Whole().owner_runs_off = {0};
  out.handover = Mpi::Root(comm) ? route.handover
                                 : UnpackHandOverIndex(PackHandOverIndex(route.handover));
  ServingRunSettings settings = {MaxwellSettings(), 4, 1.9};
  auto serial = MaxwellBox(6);
  mfem::ParMesh mesh(comm, serial);
  mfem::ND_FECollection nd(4, 3);
  mfem::ParFiniteElementSpace vector(&mesh, &nd);
  mfem::ParGridFunction E(&vector), E2(&vector);
  mfem::VectorFunctionCoefficient field(3, BoxField);
  E.ProjectCoefficient(field);
  E2 = E;
  E2 *= 2.0;
  const MaxwellFieldParts parts[2] = {{&E, nullptr}, {&E, &E2}};
  WalkMesh walk(mesh);
  const MaxwellFeet feet;
  MaxwellServingState state = {walk, parts, MaxwellSettings().walk.tau, &feet, {}, {}, {}};
  const ServingPlan mine = Mpi::Root(comm) ? out.plan : ServingPlan();
  auto mx = ServeMaxwellEnergies(mesh, route, mine, MaxwellOptions(), settings, state);
  out.local = std::move(mx.run_checks);
  out.whole = MaxwellFieldServing(comm, mx.served, 2);
  // A station of the run (the stored SMP itself) and one of another stretch whose own
  // intervals are split in halves between two groups each (were it read: tied).
  SectionProblem smp;
  REQUIRE_FALSE(ReadSmpSectionProblem(all.builds.at(row->name).entry.at("smp"), smp));
  SectionProblem split = smp;
  split.x0[0].clear(), split.x1[0].clear(), split.group[0].clear();
  for (std::size_t i = 0; i < smp.x0[0].size(); i++)
  {
    const double mid = 0.5 * (smp.x0[0][i] + smp.x1[0][i]);
    split.x0[0].insert(split.x0[0].end(), {smp.x0[0][i], mid});
    split.x1[0].insert(split.x1[0].end(), {mid, smp.x1[0][i]});
    const auto g = static_cast<std::int32_t>(100 + 2 * i);
    split.group[0].insert(split.group[0].end(), {g, g + 1});
  }
  out.stations.claim_kind = {0, 0}, out.stations.stretch = {7, 8};
  out.stations.s_lo = {5.0, 5.0}, out.stations.s_hi = {6.0, 6.0};
  out.stations.problems.resize(2);
  out.stations.problems[0].problem = smp, out.stations.problems[1].problem = split;
  return out;
}

std::string FileBytes(const fs::path &p)
{
  std::ifstream in(p, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

}  // namespace

TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 Maxwell serving MXT-12 THE PER-RUN TABLE over the ranks "
                 "and over one rank, by key (MXT-12 (c))",
                 "[identificationv2][Serial][Parallel]")
{
  // Rulings WM-R23 (A), WM-R24: ServeRunChecks over the run's ranks and over MPI_COMM_SELF
  // on every rank, MaxwellRunChecksOnRoot, WriteMaxwellRunChecks: THE FILE IS BYTE-EQUAL
  // (each row formed on the rank that decides its run, gathered, sorted); one row a field,
  // the run's key from the hand-over, its entry by the index row's key and family, the same
  // cause at both fields, served (WM-R33: its own group's interval stops short of the wall
  // and is read at its foot), the thin energies its whole-field
  // record's (the numbers of a read run over the ranks: MXS-6); the
  // member = the stored SMP itself: every piece on one member group, no tie (the split
  // station of another stretch not read). A plan without the run: a defect, on every rank.
  std::vector<SourceRawEnergies> sources(2);
  sources[0].source = 0, sources[1].source = 1;
  const auto table = [&](MPI_Comm comm, const fs::path &csv)
  {
    const auto x = ServeRunChecks(comm);
    const bool root = Mpi::Root(comm);
    auto rows =
        MaxwellRunChecksOnRoot(comm, x.local, x.handover, root ? &x.stations : nullptr,
                               x.plan.stretches, x.whole.records, MaxwellSettings().t_um);
    if (root)
    {
      WriteMaxwellRunChecks(csv.string(), rows, sources);
    }
    return std::make_pair(std::move(rows), x);
  };
  const auto [rows, world] = table(MPI_COMM_WORLD, temp_dir / "world.csv");
  table(MPI_COMM_SELF, temp_dir / "self.csv");
  const std::vector<ServedStretch> none;
  CHECK_THROWS_AS(MaxwellRunChecksOnRoot(MPI_COMM_WORLD, world.local, world.handover,
                                         &world.stations, none, world.whole.records, 0.02),
                  std::runtime_error);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK(rows.empty());
    return;
  }
  CHECK(FileBytes(temp_dir / "world.csv") == FileBytes(temp_dir / "self.csv"));
  REQUIRE(rows.size() == 2u);
  for (std::int32_t f = 0; f < 2; f++)
  {
    const auto &x = rows[static_cast<std::size_t>(f)];
    CAPTURE(f, x.cause, x.groups);
    CHECK((x.field == f && x.run == 0 && x.claim == 0 && x.stretch == 7));
    CHECK((x.s_lo == 0.0 && x.s_hi == 20.0));
    CHECK((x.list == "SECTION" && x.key == world.row.key && x.build == world.row.name));
    CHECK((x.cause == "-" && x.cause == rows[0].cause));  // served at its foot (WM-R33)
    CHECK(((std::isnan(x.reading) && std::isnan(rows[0].reading)) ||
           std::abs(x.reading - rows[0].reading) <= 1.0e-12 * rows[0].reading));
    CHECK(x.groups.find("none") == std::string::npos);
    CHECK(x.tied == "no");
    const auto rec = std::find_if(world.whole.records.begin(), world.whole.records.end(),
                                  [&](const ServedRecord &r)
                                  { return r.run == 0 && r.record.field.field == f; });
    REQUIRE(rec != world.whole.records.end());
    CHECK(x.thin == rec->record.thin);
  }
}

TEST_CASE("IdentificationV2 Maxwell serving MXT-13 THE MAP'S ROWS ONLY: the contacts a "
          "placement's map did not read are not read (ruling WM-R35; WR-R50)",
          "[identificationv2][Serial]")
{
  // MX2's one-group placement and field E = -grad V (V varies over the group's contacts),
  // read through the serving's walk twice: as it is, and with every group-0 SHEET contact
  // but the two of lowest id put in the placement's unread_contacts (the lookup's map did
  // not read them). Masked: at both fields and parts the gauge's root (the lowest-id one,
  // phi 0) and V_0 = the mean of phi over the two kept contacts (to 1e-15 of its size), the
  // group's spread that of the two alone; plain: the pooled mean over them all differs.
  MPI_Comm comm = MPI_COMM_WORLD;
  HeldEntries all;
  const ServedPlacement base =
      MaxwellServed(0, kOneGroupBuild, all, {1.0, 0.0, 0.0, 1.0}, {0.0, 0.0});
  const StoredBuild &build = all.builds.at(kOneGroupBuild);
  std::vector<int> group0;
  for (std::size_t v = 0; v < build.stored.group.size(); v++)
  {
    (build.sheet.at(v) == 1 && build.stored.group[v] == 0) ? group0.push_back(int(v))
                                                           : void();
  }
  REQUIRE(group0.size() >= 4);
  auto serial = MaxwellBox(6);
  mfem::ParMesh mesh(comm, serial);
  mfem::H1_FECollection h1(4, 3);
  mfem::ParFiniteElementSpace scalar(&mesh, &h1);
  mfem::ParGridFunction V(&scalar);
  mfem::FunctionCoefficient potential(BoxPotential);
  V.ProjectCoefficient(potential);
  mfem::ND_FECollection nd(4, 3);
  mfem::ParFiniteElementSpace vector(&mesh, &nd);
  mfem::ParGridFunction E(&vector), E2(&vector);
  mfem::VectorFunctionCoefficient field(3, BoxField);
  E.ProjectCoefficient(field);
  E2 = E;
  E2 *= 2.0;
  const MaxwellFieldParts parts[2] = {{&E, nullptr}, {&E, &E2}};
  const auto settings = MaxwellSettings();
  const MaxwellFeet feet;  // this wall holds no R2.3 segment
  const std::vector<const mfem::ParGridFunction *> scalars = {&V};
  const auto index = ReadStoreIndex(MaxwellStore(), MaxwellOptions());
  const auto read = [&](std::vector<int> unread)
  {
    std::vector<ServedPlacement> block;
    if (Mpi::Root(comm))
    {
      block = {base};
      block[0].candidates.at(0).placement.unread_contacts = std::move(unread);
    }
    WalkMesh walk(mesh);
    MaxwellHeldWalls walls;
    std::vector<MaxwellPlacementRead> reads(block.size());
    const ChunkConsumer consumer = [&](const WalkedChunk &chunk)
    {
      if (chunk.last)
      {
        return;
      }
      auto r =
          ReadMaxwellChunk(walk, chunk.placements, chunk.located, chunk.walked, chunk.held,
                           walls, parts, settings.walk.tau, feet, settings.t_um);
      for (std::size_t p = 0; p < r.size(); p++)
      {
        reads[chunk.members[p]] = std::move(r[p]);
      }
    };
    HeldEntries held;
    ServeStoredModels(mesh, block, held, MaxwellStore(), index, MaxwellOptions(), scalars,
                      std::vector<double>{1.0}, settings, consumer);
    return reads;
  };
  const auto plain = read({});
  const auto masked = read(std::vector<int>(group0.begin() + 2, group0.end()));
  if (!Mpi::Root(comm))
  {
    return;
  }
  REQUIRE((plain.size() == 1 && masked.size() == 1));
  REQUIRE((plain[0].refusal.empty() && masked[0].refusal.empty()));
  REQUIRE((plain[0].fields.size() == 2 && masked[0].fields.size() == 2));
  const auto v0 = static_cast<std::size_t>(group0[0]),
             v1 = static_cast<std::size_t>(group0[1]);
  for (std::size_t f = 0; f < 2; f++)
  {
    for (int p = 0; p < 2; p++)
    {
      CAPTURE(f, p);
      const auto &m = masked[0].fields[f].read, &a = plain[0].fields[f].read;
      // The per-vertex potentials are emptied once the load is formed (M1 MAJOR-1): the
      // masked gauge is read from V (below) and the groups' departures.
      CHECK((m.phi[p].empty() && a.phi[p].empty()));
      CHECK(((f == 0 && p == 1) || std::abs(a.V[p].at(0) - m.V[p].at(0)) > 1.0e-9));
    }
    const auto &m = masked[0].fields[f].read, &a = plain[0].fields[f].read;
    CHECK(m.spread.at(0) < a.spread.at(0));
    CHECK(masked[0].fields[f].group_departure.at(0) <
          plain[0].fields[f].group_departure.at(0));
  }
  (void)v0, (void)v1;
}

namespace
{
// The fresh review's fields (review-m1/cases/rv-serving.cpp): a gradient weak near x0 plus
// a rotation of strength beta about (x1, 0), or a plane wave E0 x e^{-i k z}; times the
// unit phase e^{i theta}.
struct PhaseField
{
  double grad = 0.0, beta = 0.0, k = 0.0, theta = 0.0;
};
void PhaseEval(const PhaseField &f, const mfem::Vector &x, mfem::Vector &re,
               mfem::Vector &im)
{
  constexpr double x0 = -12.0, x1 = 12.0, eps = 0.02, s = 0.002, l2 = 64.0;
  const double e = std::exp(-(x(0) - x0) * (x(0) - x0) / l2);
  const double w = eps + (1.0 - eps) * e, dw = -(1.0 - eps) * 2.0 * (x(0) - x0) / l2 * e;
  const double g = (0.3 * x(2) - 0.2 * x(0) + 0.1 * x(1)) / 30.0, E0 = s / 30.0;
  const double gr[3] = {-s * (dw * g + w * (-0.2 / 30.0)), -s * w * (0.1 / 30.0),
                        -s * w * (0.3 / 30.0)};
  const double rot[3] = {-x(1), x(0) - x1, 0.0};
  for (int i = 0; i < 3; i++)
  {
    const double a = f.grad * gr[i] + f.beta * rot[i] +
                     ((i == 0 && f.k > 0.0) ? E0 * std::cos(f.k * x(2)) : 0.0);
    const double b = (i == 0 && f.k > 0.0) ? -E0 * std::sin(f.k * x(2)) : 0.0;
    re(i) = std::cos(f.theta) * a - std::sin(f.theta) * b;
    im(i) = std::sin(f.theta) * a + std::cos(f.theta) * b;
  }
}
}  // namespace

// A UNIT PHASE CHANGES NO NUMBER OF A READ (M1 MINOR-2, MAJOR-2; M2 m11): three placements
// (the reviewer's) read a gradient with a loop and a plane wave, each also times e^{0.7 i}
// (and the first times e^{2.4 i}): the served energies, the loop residual r, the reading
// over the wall's own scale, the Im share and the record's groups' spread (the same on both
// parts) are equal to round-off.
TEST_CASE("IdentificationV2 Maxwell serving A UNIT PHASE: energies, r, the own-scale "
          "reading, the Im share and the spread unchanged",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const double k = 1.0e-2 / 1.9;
  const std::vector<PhaseField> list = {
      {1, 1e-7, 0, 0}, {1, 1e-7, 0, 0.7}, {1, 1e-7, 0, 2.4}, {0, 0, k, 0}, {0, 0, k, 0.7}};
  HeldEntries held;
  std::vector<ServedPlacement> block;
  if (Mpi::Root(comm))
  {
    block = {MaxwellServed(0, kThreeGroupBuild, held, {1.0, 0.0, 0.0, 1.0}, {-12.0, 0.0}),
             MaxwellServed(1, kThreeGroupBuild, held, {1.0, 0.0, 0.0, 1.0}, {12.0, 0.0}),
             MaxwellServed(2, kOneGroupBuild, held, {1.0, 0.0, 0.0, 1.0}, {12.0, 9.0})};
  }
  auto serial = MaxwellBox(6);
  mfem::ParMesh mesh(comm, serial);
  mfem::ND_FECollection nd(2, 3);
  mfem::ParFiniteElementSpace vector(&mesh, &nd);
  std::vector<std::unique_ptr<mfem::ParGridFunction>> gf;
  std::vector<MaxwellFieldParts> parts;
  for (const auto &f : list)
  {
    for (int p = 0; p < 2; p++)
    {
      mfem::VectorFunctionCoefficient c(3,
                                        [f, p](const mfem::Vector &x, mfem::Vector &v)
                                        {
                                          mfem::Vector re(3), im(3);
                                          PhaseEval(f, x, re, im);
                                          v = (p == 0) ? re : im;
                                        });
      gf.push_back(std::make_unique<mfem::ParGridFunction>(&vector));
      gf.back()->ProjectCoefficient(c);
    }
    parts.push_back({gf[gf.size() - 2].get(), gf.back().get()});
  }
  mfem::H1_FECollection h1(1, 3);
  mfem::ParFiniteElementSpace scalar(&mesh, &h1);
  mfem::ParGridFunction V(&scalar);
  V = 0.0;
  WalkMesh walk(mesh);
  MaxwellHeldWalls walls;
  std::vector<MaxwellPlacementRead> reads(block.size());
  const auto settings = MaxwellSettings();
  const MaxwellFeet feet;
  const ChunkConsumer consumer = [&](const WalkedChunk &chunk)
  {
    if (chunk.last)
    {
      return;
    }
    auto r =
        ReadMaxwellChunk(walk, chunk.placements, chunk.located, chunk.walked, chunk.held,
                         walls, parts, settings.walk.tau, feet, settings.t_um);
    for (std::size_t p = 0; p < r.size(); p++)
    {
      reads[chunk.members[p]] = std::move(r[p]);
    }
  };
  const std::vector<const mfem::ParGridFunction *> scalars = {&V};
  const std::vector<double> excitation = {1.0};
  const auto index = ReadStoreIndex(MaxwellStore(), MaxwellOptions());
  ServeStoredModels(mesh, block, held, MaxwellStore(), index, MaxwellOptions(), scalars,
                    excitation, settings, consumer);
  FinishMaxwellReads(reads, list.size(), comm);
  double wrong = 0.0, compared = 0.0;
  const auto near = [](double a, double b)
  { return std::abs(a - b) <= 1.0e-10 * std::max(std::abs(a), std::abs(b)) + 1.0e-300; };
  for (const auto &r : reads)
  {
    if (r.fields.size() != list.size())
    {
      continue;  // a placement not read here (its owner's rank holds it)
    }
    for (const auto &[a, b] : std::vector<std::pair<int, int>>{{0, 1}, {0, 2}, {3, 4}})
    {
      const auto &x = r.fields[a], &y = r.fields[b];
      const auto own = [](const MaxwellPlacementField &z)
      { return z.own_scale > 0.0 ? z.read.reading / z.own_scale : 0.0; };
      bool same = near(x.read.r, y.read.r) && near(own(x), own(y)) &&
                  x.read.phi[0].empty() && x.read.phi[1].empty() &&  // M1 MAJOR-1
                  std::abs(x.read.imaginary_share - y.read.imaginary_share) <= 1.0e-10 &&
                  x.part[0].groups.spread == x.part[1].groups.spread &&
                  x.part[0].energies.size() == y.part[0].energies.size() &&
                  x.group_departure.size() == y.group_departure.size();
      for (std::size_t g = 0; same && g < x.group_departure.size(); g++)
      {
        same = near(x.group_departure[g], y.group_departure[g]) &&
               near(x.part[0].groups.spread[g], y.part[0].groups.spread[g]);
      }
      for (std::size_t i = 0; same && i < x.part[0].energies.size(); i++)
      {
        same = near(x.part[0].energies[i].energy + x.part[1].energies[i].energy,
                    y.part[0].energies[i].energy + y.part[1].energies[i].energy);
      }
      wrong += same ? 0.0 : 1.0;
      compared += 1.0;
    }
  }
  Mpi::GlobalSum(1, &wrong, comm);
  Mpi::GlobalSum(1, &compared, comm);
  CHECK(compared > 0.0);
  CHECK(wrong == 0.0);
}

TEST_CASE("IdentificationV2 Maxwell serving THE 3D OWNERS' RUNS ON EVERY RANK "
          "(MaxwellRowsOfRuns) and EACH APPLICATION'S PASS A FIELD (PassOfFields)",
          "[identificationv2][Serial][Parallel]")
{
  // MINOR-C and MINOR-D of the second re-check: the plan is the root's alone; every rank
  // receives the 3D-served stretches' (run, OwnerList row) pairs only (runs 5 and 7; the
  // section owner's run 6 has none); an owner beyond owner_row stops every rank. Then each
  // application's pass a field: a 3D owner's run at its CONDUCTORS fields where it has one
  // (row 41 at field 1), else at every field (row 40), a section run and an application of
  // no stretch at every field. Would fail: the pairs formed on every rank's empty plan, a
  // section run sent with row -1 and read, the mask inverted or read by owner, not by run.
  MPI_Comm comm = MPI_COMM_WORLD;
  ServingPlan plan;
  ServingRoute route;
  route.owner_row = {40, 41};
  if (Mpi::Root(comm))
  {
    plan.stretches.resize(3);
    plan.stretches[0].run = 5, plan.stretches[0].owner = 1;
    plan.stretches[0].by = ServedBy::kStoredModel;
    plan.stretches[1].run = 6, plan.stretches[1].by = ServedBy::kSectionOwner;
    plan.stretches[2].run = 7, plan.stretches[2].owner = 0;
    plan.stretches[2].by = ServedBy::kStoredModel;
  }
  const auto rows = MaxwellRowsOfRuns(plan, route, comm);
  CHECK(rows == std::map<std::int64_t, std::int64_t>{{5, 41}, {7, 40}});
  ServingPlan beyond = plan;
  if (Mpi::Root(comm))
  {
    beyond.stretches[2].owner = 2;  // owner_row holds two owners
  }
  CHECK_THROWS(MaxwellRowsOfRuns(beyond, route, comm));
  auto serial = MaxwellBox(2);
  mfem::ParMesh mesh(comm, serial);
  WalkMesh walk(mesh);
  MaxwellServingState state = {walk, {}, 0.0, nullptr, {}, {}, {}};
  state.conductors_at = {{41, 1}};
  std::vector<SectionStretch> stretches(3);
  stretches[0].owner = 5, stretches[1].owner = 6, stretches[2].owner = 7;  // their runs
  std::vector<StretchStations> stations;
  HeldEntries held;
  std::vector<StretchApplication> applications(4);
  applications[0].stretch = 0, applications[1].stretch = 1;
  applications[2].stretch = 2, applications[3].stretch = 9;
  const SectionPass pass{stretches, stations, held, applications};
  const auto in = PassOfFields(rows, pass, state, 3);
  REQUIRE(in.size() == 4u);
  CHECK(in[0] == std::vector<char>{0, 1, 0});
  for (std::size_t a = 1; a < 4; a++)
  {
    CHECK(in[a] == std::vector<char>{1, 1, 1});
  }
}

TEST_CASE("IdentificationV2 Maxwell serving A_MAX OVER A FIELD'S BOOKED READS (the stored "
          "models placed by the solved field): a read not booked at a field gives no A_max "
          "there; every read without a table; a table not one a read and part refused",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const bool root = Mpi::Root(comm);
  std::vector<MaxwellPlacementRead> reads(root ? 2 : 0);
  for (std::size_t i = 0; i < reads.size(); i++)
  {
    reads[i].fields.resize(2);
    for (std::size_t f = 0; f < 2; f++)
    {
      reads[i].fields[f].read.entry_amplitude =
          (i == 0) ? 8.0 : 2.0 + static_cast<double>(f);
      reads[i].fields[f].read.reading = 1.0;
    }
  }
  // Read 0 (the largest amplitude) booked at field 1 alone (parts 2 and 3 of its four).
  const std::vector<std::uint8_t> booked =
      root ? std::vector<std::uint8_t>{0, 0, 1, 1, 1, 1, 1, 1}
           : std::vector<std::uint8_t>{};
  auto copy = reads;
  CHECK(FinishMaxwellReads(copy, 2, comm, booked) == std::vector<double>{2.0, 8.0});
  auto every = reads;
  CHECK(FinishMaxwellReads(every, 2, comm) == std::vector<double>{8.0, 8.0});
  if (root)  // a read's ratio over its field's A_max
  {
    CHECK((copy[1].fields[0].read.ratio == 0.5 && every[1].fields[0].read.ratio == 0.125));
  }
  const std::vector<std::uint8_t> short_table =
      root ? std::vector<std::uint8_t>(7, 1) : std::vector<std::uint8_t>{};
  auto again = reads;
  CHECK_THROWS(FinishMaxwellReads(again, 2, comm, short_table));
}

TEST_CASE(
    "IdentificationV2 Maxwell serving THE SECTION PASS IN GROUPS: every run its own "
    "group gives the one call's records, runs, scales, run checks and walls census to "
    "the bit",
    "[identificationv2][Serial][Parallel]")
{
  // MX4b's run with the section home's stretch cut in three runs (one build), served with
  // the groups' bound of the real law and with a bound of 1 B (each run its own group):
  // the integrand's state is keyed by the application's place in the rank's whole list, and
  // the census, the finish (one scale over the pass) and the pieces of places run once
  // after the last group. Would fail: a group's indices not shifted, the finish a group.
  MPI_Comm comm = MPI_COMM_WORLD;
  const bool root = Mpi::Root(comm);
  HeldEntries all;
  ServingPlan plan;
  plan.placements = {
      MaxwellServed(0, kOneGroupBuild, all, {1.0, 0.0, 0.0, 1.0}, {0.0, 0.0}),
      MaxwellServed(1, kThreeGroupBuild, all, {0.0, 1.0, -1.0, 0.0}, {5.0, -3.0})};
  const auto index = ReadStoreIndex(MaxwellStore(), MaxwellOptions());
  const auto row = std::find_if(index.rows.begin(), index.rows.end(), [](const auto &r)
                                { return r.family == "SECTION" && r.state == "BUILT"; });
  REQUIRE(row != index.rows.end());
  const std::string section = row->name;
  HoldEntries(all, MaxwellStore(), index, {section}, MaxwellOptions());
  const int side = all.builds.at(section).entry.at("substrate_side").get<int>();
  for (const auto &[x0, x1] :
       {std::array<double, 2>{-10.0, -3.0}, {-3.0, 4.0}, {4.0, 10.0}})
  {
    ServedStretch home;  // a third of MX4b's home run, at y = 12 um on z = 0
    home.owner = -1, home.run = static_cast<std::int64_t>(plan.stretches.size());
    home.by = ServedBy::kSectionOwner, home.builds = {section};
    // The stretch's owner field: the run's index (PlanServing's unit of a section, the
    // walls census's key of the run's pieces: one a run).
    home.stretch.owner = home.run, home.stretch.polyline = {x0, 12.0, 0.0, x1, 12.0, 0.0};
    home.stretch.xi0 = 0.0, home.stretch.xi1 = x1 - x0, home.stretch.substrate_side = side;
    plan.stretches.push_back(home);
  }
  ServingRoute route;
  route.store = MaxwellStore();
  route.checked = StoreReadCheckedEntries(MaxwellStore(), MaxwellOptions());
  route.owner_row = {100, 101};
  auto serial = MaxwellBox(6);
  mfem::ParMesh mesh(comm, serial);
  mfem::ND_FECollection nd(4, 3);
  mfem::ParFiniteElementSpace vector(&mesh, &nd);
  mfem::ParGridFunction E(&vector), E2(&vector);
  mfem::VectorFunctionCoefficient field(3, BoxField);
  E.ProjectCoefficient(field);
  E2 = E;
  E2 *= 2.0;
  const MaxwellFieldParts parts[2] = {{&E, nullptr}, {&E, &E2}};
  WalkMesh walk(mesh);
  const MaxwellFeet feet;
  const ServingPlan mine = root ? plan : ServingPlan();
  const auto serve = [&](double group_bytes)
  {
    ServingRunSettings settings = {MaxwellSettings(), 4, 1.9};
    settings.section_group_bytes = group_bytes;
    MaxwellServingState state = {walk, parts, MaxwellSettings().walk.tau, &feet, {},
                                 {},   {}};
    const auto mx =
        ServeMaxwellEnergies(mesh, route, mine, MaxwellOptions(), settings, state);
    ServedBits bits;
    bits.Put(mx.served).Put(mx.scales).Put(state.amax).Put(mx.run_checks.size());
    for (const auto &c : mx.run_checks)
    {
      bits.Put(c.field).Put(c.run).Put(c.build).Put(c.cause).Put(c.defect).Put(c.reading);
      bits.Put(c.contact).Put(c.wall_scale).Put(c.misclosure).Put(c.misclosure_rel);
      bits.Put(c.reading_own).Put(c.misclosure_own).Put(c.uncovered).Put(c.polyline);
      bits.Put(c.foot).Put(c.foot_group).Put(c.foot_point).Put(c.foot_paths).Put(c.list);
      bits.Put(c.key).Put(c.pieces.size()).Put(c.claim).Put(c.stretch).Put(c.s_lo);
      bits.Put(c.s_hi);
    }
    bits.Put(mx.walls->Keys()).Put(mx.walls->Readings(mx.served.records));
    bits.Put(mx.walls->PlacesPieces(mx.served.records));
    return bits.out;
  };
  const auto one = serve(std::numeric_limits<double>::infinity()), many = serve(1.0);
  CHECK(one.size() > 0);
  CHECK((one == many));
}

}  // namespace palace::identv2
