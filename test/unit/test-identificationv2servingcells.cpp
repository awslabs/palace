// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2servingcells.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;
using namespace palace::identv2::owners;

namespace
{

// THE HAND ROUTE OF THE CELLS (lane idv2-wire, W4b): one open straight kept chain along x
// (nodes x = 0, 2, ..., 12; the metal at +y), R = 0.5, six owners of P5's list on its six
// pieces: row 0 a section home on [0, 2]; rows 1, 2, 3, 4 of tier 2 on [2, 4], [4, 6],
// [6, 8], [8, 10]; row 5 CONTENT on [10, 12]. Handed: rows 1, 2, 3 (owners h 0, 1, 2);
// row 4 not handed. h 0 is served by its stored model (an identity frame, its stretch
// (2, 0)-(4, 0) um, covered [0, 1] of it: x in [2, 3]) at part 0 and by its run r1 (its
// CONDUCTORS fallback) at part 1; h 1 is NOT-BUILT, its runs r2 [4, 5) served and r3
// [5, 6] raw (no record); h 2 raw by the plan's word; the home's run r0 [0, 2] served.
// One mesh unit is 1 um.
OwnerCellsRootInput CellsRoot()
{
  OwnerCellsRootInput in;
  KeptChain c;
  for (int k = 0; k <= 6; k++)
  {
    c.x.push_back({2.0 * k, 0.0, 0.0});
    c.xi.push_back(2.0 * k);
  }
  c.length = 12.0;
  c.n_metal.assign(6, {0.0, 1.0, 0.0});
  in.chains.push_back(c);
  using owners::Tier;
  const Tier tiers[6] = {Tier::kSectionHome,  Tier::kCornerMember, Tier::kCornerMember,
                         Tier::kCornerMember, Tier::kCornerMember, Tier::kContent};
  for (int k = 0; k < 6; k++)
  {
    owners::OwnerRecord o;
    o.tier = tiers[k];
    o.spans = {{0, 2.0 * k, 2.0 * k + 2.0}};
    o.owner_id = k;
    o.prov = {k};
    in.owners.push_back(o);
  }
  in.raw.assign(6, 0);
  in.R = 0.5;
  in.delta = 1e-9;
  return in;
}

// Entry 0 unboxed; entry 1 boxed by x in [1.5, 3) (the home's [1.5, 2) and h 0's [2, 3)).
std::vector<TargetEntry> CellsEntries()
{
  std::vector<TargetEntry> e(2);
  e[0].index = 1;
  e[1].index = 2;
  e[1].boxed = e[1].box.axis_box = true;
  e[1].box.lo = {1.5, -10.0, -10.0};
  e[1].box.hi = {3.0, 10.0, 10.0};
  return e;
}

// The face z = 0 over [-1, 13] x [-1, 1] as 56 triangles of unit squares, in both entries;
// element i's boundary element 1000 + i (the density reads it).
std::vector<TargetElement> CellsElements()
{
  std::vector<TargetElement> out;
  for (int i = -1; i < 13; i++)
  {
    for (int j = -1; j < 1; j++)
    {
      const Point3 a{double(i), double(j), 0.0}, b{i + 1.0, double(j), 0.0},
          c{i + 1.0, j + 1.0, 0.0}, d{double(i), j + 1.0, 0.0};
      out.push_back({{a, b, c}, {0, 1}, true, false});
      out.push_back({{a, c, d}, {0, 1}, true, false});
    }
  }
  for (std::size_t i = 0; i < out.size(); i++)
  {
    out[i].boundary_element = 1000 + static_cast<int>(i);
  }
  return out;
}

// The hand-over of the route: three owners, four runs (r0 the home's, claim kind 0; r1 h
// 0's; r2, r3 h 1's), one handed station a run.
HandOver CellsHandOver()
{
  HandOver h;
  h.owners.resize(3);
  const std::array<std::array<double, 2>, 4> s = {
      {{0.0, 2.0}, {2.0, 4.0}, {4.0, 5.0}, {5.0, 6.0}}};
  const std::array<std::int32_t, 4> stretch = {0, 1, 2, 2};
  for (std::size_t r = 0; r < 4; r++)
  {
    StationRun run;
    run.claim_kind = (r == 0) ? 0 : 1;
    run.stretch = stretch[r];
    run.s_lo = s[r][0], run.s_hi = s[r][1];
    h.runs.push_back(run);
  }
  h.owner_runs_off = {0, 1, 3, 3};
  h.owner_runs = {1, 2, 3};
  return h;
}

HandedStations CellsStations(const HandOver &h)
{
  HandedStations hs;
  for (const StationRun &run : h.runs)
  {
    hs.stations.claim_kind.push_back(run.claim_kind);
    hs.stations.stretch.push_back(run.stretch);
    hs.stations.s_lo.push_back(run.s_lo);
    hs.stations.s_hi.push_back(run.s_hi);
    hs.chain.push_back(0);
  }
  return hs;
}

ServingPlan CellsPlan()
{
  ServingPlan plan;
  plan.owner_by = {ServedBy::kStoredModel, ServedBy::kSectionNotBuilt, ServedBy::kRaw};
  plan.owner_word = {"", "", "NO-MODEL"};
  return plan;
}

// The root's records (canonical order) at two parts, and h 0's cover.
ServedEnergies CellsServed()
{
  ServedEnergies served;
  const auto add = [&](std::int64_t owner, std::int64_t run, std::int32_t f, ServedBy by)
  {
    ServedRecord &s = served.records.emplace_back();
    s.record.owner = owner, s.run = run, s.record.field = {f, 0}, s.record.by = by;
  };
  add(0, -1, 0, ServedBy::kStoredModel);        // k0
  add(0, -1, 1, ServedBy::kSectionConductors);  // k1
  add(0, 1, 1, ServedBy::kSectionConductors);   // k2
  add(1, -1, 0, ServedBy::kSectionNotBuilt);    // k3
  add(1, -1, 1, ServedBy::kSectionNotBuilt);    // k4
  add(1, 2, 0, ServedBy::kSectionNotBuilt);     // k5
  add(1, 2, 1, ServedBy::kSectionNotBuilt);     // k6
  add(-1, 0, 0, ServedBy::kSectionOwner);       // k7
  add(-1, 0, 1, ServedBy::kSectionOwner);       // k8
  ServedCover &cover = served.covers.emplace_back();
  cover.placement.owner = 0;
  ServedCandidate &c = cover.placement.candidates.emplace_back();
  c.placed.origin = {0.0, 0.0};
  c.placed.frame = {1.0, 0.0, 0.0, 1.0};
  c.placed.z0 = 0.0;
  c.stretch = {{2.0, 0.0, 0.0, 4.0, 0.0, 0.0}};
  cover.placement.taken = 0;
  cover.cover = {{{0.0, 1.0}}};
  return served;
}

// THE EXPECTED CLASS of a sample of P5 row `row` at the point x, at part f (the route's
// sentence above, read from x alone).
std::int32_t ExpectedClass(std::int32_t row, const Point3 &x, std::size_t f)
{
  switch (row)
  {
    case 0:
      return (x[0] < 0.0) ? kPartWedge : (f == 0 ? 7 : 8);
    case 1:
      return (f == 1) ? 2 : (x[0] <= 3.0 ? 0 : kClassOwnStretch);
    case 2:
      return (x[0] < 5.0) ? (f == 0 ? 5 : 6) : kClassRunWord - 3;
    case 3:
      return kClassOwnerWord - 2;
    case 4:
      return kClassNotHanded;
    default:
      return kClassContent;
  }
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE CELLS' CLASS TABLE: the records, the covers, the "
          "runs' chains and closed ends, and its defects",
          "[identificationv2][Serial]")
{
  // W4b: per owner and part its own record (h 0: k0 by its stored model, k1 CONDUCTORS;
  // h 1: k3, k4 NOT-BUILT; h 2: none, the plan's RAW), per run and part its record (r0: k7,
  // k8; r1: part 1 only, k2; r2: k5, k6; r3: none); the runs' chain 0; the last run of each
  // stretch closed (r0, r1, r3). Refused: a record twice, a record outside the parts, a
  // stored-model owner without its record or its cover at a part.
  const HandOver h = CellsHandOver();
  const HandedStations hs = CellsStations(h);
  const ServingPlan plan = CellsPlan();
  const CellClassTable t = CellClassTableOf(h, hs, plan, CellsServed(), 2);
  CHECK(t.parts == 2);
  CHECK(t.owner_record == std::vector<std::int64_t>{0, 1, 3, 4, -1, -1});
  CHECK(t.owner_record_by == std::vector<std::uint8_t>{0, 5, 2, 2, 6, 6});
  CHECK(t.owner_by == std::vector<std::uint8_t>{0, 2, 6});
  CHECK(t.owner_cover == std::vector<std::int64_t>{0, -1, -1});
  CHECK(t.run_record == std::vector<std::int64_t>{7, 8, -1, 2, 5, 6, -1, -1});
  CHECK(t.run_chain == std::vector<std::int32_t>{0, 0, 0, 0});
  CHECK(t.run_closed == std::vector<std::uint8_t>{1, 1, 0, 1});
  REQUIRE(t.covers.size() == 1);
  auto twice = CellsServed();
  twice.records.push_back(twice.records[0]);
  CHECK_THROWS_AS(CellClassTableOf(h, hs, plan, twice, 2), std::logic_error);
  CHECK_THROWS_AS(CellClassTableOf(h, hs, plan, CellsServed(), 1), std::logic_error);
  auto no_cover = CellsServed();
  no_cover.covers.clear();
  CHECK_THROWS_AS(CellClassTableOf(h, hs, plan, no_cover, 2), std::logic_error);
  auto no_record = CellsServed();
  no_record.records.erase(no_record.records.begin());
  CHECK_THROWS_AS(CellClassTableOf(h, hs, plan, no_record, 2), std::logic_error);
}

TEST_CASE("IdentificationV2 serving THE SAMPLES' CLASSES AND ENERGIES: the hand route at "
          "every rank count",
          "[identificationv2][Serial][Parallel]")
{
  // W4b on the hand route: the cut of the 56 triangles dealt to the ranks (triangle i to
  // rank i mod P) against all of them on one rank; the class table broadcast from the root.
  // Every sample's class at both parts is the route's sentence read from its point; the
  // ledgers' areas and energies (density (1 + f)(1 + x + 2 y^2), exact at degree 2) are the
  // same bits at every rank count, a boxed entry's faces whole and an unboxed entry's
  // copies are not keyed, the areas by class are their closed forms and close to the face.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  const auto in = CellsRoot();
  const auto entries = CellsEntries();
  const auto all = CellsElements();
  std::vector<TargetElement> mine;
  for (std::size_t i = 0; i < all.size(); i++)
  {
    (static_cast<int>(i) % Mpi::Size(world) == Mpi::Rank(world)) ? mine.push_back(all[i])
                                                                 : void();
  }
  const auto rules = MfemPieceRules(2);
  const auto cells_of = [&](MPI_Comm comm, const std::vector<TargetElement> &elements,
                            const OwnerCellsRootInput *root_input)
  {
    SurfaceCells cells;
    cells.geometry = BroadcastOwnerGeometry(comm, root_input, 1.0);
    cells.entries = entries;
    for (const auto &t : elements)
    {
      cells.boundary_elements.push_back(t.boundary_element);
    }
    cells.result = RunOwnerCells(comm, entries, elements, cells.geometry, rules, {},
                                 nullptr, root_input);
    return cells;
  };
  const SurfaceCells c_world = cells_of(world, mine, root ? &in : nullptr);
  const SurfaceCells c_self = cells_of(MPI_COMM_SELF, all, &in);
  const HandOver h = CellsHandOver();
  const CellClassTable t_self =
      CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2);
  CellClassTable t_world = root ? t_self : CellClassTable{};
  BroadcastCellClassTable(world, t_world);
  CHECK((t_world.owner_record == t_self.owner_record &&
         t_world.owner_record_by == t_self.owner_record_by &&
         t_world.run_record == t_self.run_record && t_world.run_chain == t_self.run_chain &&
         t_world.run_closed == t_self.run_closed && t_world.covers.size() == 1));
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier k_world(c_world.geometry, t_world, h, owner_row, 1.0);
  const CellClassifier k_self(c_self.geometry, t_self, h, owner_row, 1.0);
  // Every sample's class (the whole's of entry 0) against the route's sentence.
  const auto &r = c_self.result;
  std::int64_t checked = 0, wrong = 0;
  for (std::size_t k = 0; k + 1 < r.sample_off.size(); k++)
  {
    for (auto i = static_cast<std::size_t>(r.sample_off[k]);
         i < static_cast<std::size_t>(r.sample_off[k + 1]); i++)
    {
      const OwnedSample &q = r.samples[i];
      if (q.box != 0 || q.owner < 0)
      {
        continue;
      }
      const Point3 x =
          FromFace(r.frames[static_cast<std::size_t>(r.frame_off[k] + q.triangle)], q.x);
      const SampleKey key = k_self.Key(q.owner, x);
      const std::int32_t row = c_self.geometry.row[static_cast<std::size_t>(q.owner)];
      for (std::size_t f = 0; f < 2; f++)
      {
        checked++;
        wrong += (k_self.Class(key, f) == ExpectedClass(row, x, f)) ? 0 : 1;
      }
    }
  }
  CHECK(checked > 200);
  CHECK(wrong == 0);
  const SurfaceDensity density = [](std::int32_t, std::size_t f, int be, const Point3 &x)
  {
    if (be < 1000)
    {
      throw std::logic_error("not the element's boundary element");
    }
    return (1.0 + double(f)) * (1.0 + x[0] + 2.0 * x[1] * x[1]);
  };
  const auto l_world = ServingCellLedgers(world, c_world, k_world, 2, density);
  const auto l_self = ServingCellLedgers(MPI_COMM_SELF, c_self, k_self, 2, density);
  if (!root)
  {
    return;
  }
  REQUIRE((l_world.size() == 2 && l_self.size() == 2));
  for (std::size_t f = 0; f < 2; f++)
  {
    for (std::int32_t slot = 0; slot < 4; slot++)
    {
      CAPTURE(f, slot);
      REQUIRE(l_world[f].Labels(slot) == l_self[f].Labels(slot));
      for (const std::int32_t label : l_self[f].Labels(slot))
      {
        CAPTURE(label);
        CHECK(l_world[f].Area(slot, label) == l_self[f].Area(slot, label));
        CHECK(l_world[f].Energy(slot, label, 0) == l_self[f].Energy(slot, label, 0));
      }
    }
    CHECK((l_self[f].Labels(1).empty() && l_self[f].Labels(2).empty()));
  }
  const auto near = [](double a, double b) { return std::abs(a - b) <= 1e-12 * 30.0; };
  const double wedge = std::numbers::pi * 0.25 / 2.0;  // a half disc of radius R
  const auto &a0 = l_self[0];
  CHECK(near(a0.Area(0, 0), 1.0));  // IN: [2, 3] x [-R, R]
  CHECK(near(a0.Area(0, kClassOwnStretch), 1.0));
  CHECK(near(a0.Area(0, kPartWedge), wedge));
  CHECK(near(a0.Area(0, 7), 2.0));
  CHECK(near(a0.Area(0, 5), 1.0));
  CHECK(near(a0.Area(0, kClassRunWord - 3), 1.0));
  CHECK(near(a0.Area(0, kClassOwnerWord - 2), 2.0));
  CHECK(near(a0.Area(0, kClassNotHanded), 2.0));
  CHECK(near(a0.Area(0, kClassContent), 2.0 + wedge));
  const auto &a1 = l_self[1];
  CHECK(near(a1.Area(0, 2), 2.0));  // h 0's run at its CONDUCTORS part
  CHECK(near(a1.Area(0, 8), 2.0));
  CHECK(near(a1.Area(0, 6), 1.0));
  CHECK((a1.Area(0, 0) == 0.0 && a1.Area(0, kClassOwnStretch) == 0.0));
  CHECK(near(a0.Area(3, 7), 0.5));  // the box's copies: the home's [1.5, 2)
  CHECK(near(a0.Area(3, 0), 1.0));  // h 0's [2, 3): IN
  for (std::size_t f = 0; f < 2; f++)
  {
    std::vector<double> area, energy, box;
    for (const std::int32_t label : l_self[f].Labels(0))
    {
      area.push_back(l_self[f].Area(0, label));
      energy.push_back(l_self[f].Energy(0, label, 0));
    }
    for (const std::int32_t label : l_self[f].Labels(3))
    {
      box.push_back(l_self[f].Area(3, label));
    }
    CHECK(near(ExactSum(area), 28.0));
    CHECK(near(ExactSum(box), 3.0));
    CHECK(std::abs(ExactSum(energy) - (1.0 + f) * 644.0 / 3.0) <= 1e-12 * 644.0);
  }
  CHECK(std::abs(a0.Energy(0, 0, 0) - 11.0 / 3.0) <= 1e-12 * 11.0);  // IN's closed form
}

TEST_CASE("IdentificationV2 serving THE CELLS CUT AGAIN on a mesh: its boundary elements, "
          "its classes, and a defect on one rank told on every rank",
          "[identificationv2][Serial][Parallel]")
{
  // CutSurfaceCells on a hexahedral mesh of [-1, 13] x [-1, 1] x [0, 1] (14 x 2 x 1 unit
  // cubes), its bottom face z = 0 the target of both entries, partitioned over the
  // ranks: every element's boundary element carries the bottom's attribute; P4's ledger
  // holds the face 28 in slot 0; the classes' areas at part 0 are the hand route's (IN 1,
  // OWN-STRETCH 1). A density that throws at part 1 on the last rank alone: every rank
  // throws.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(14, 2, 1, mfem::Element::HEXAHEDRON, 14.0, 2.0, 1.0);
  for (int v = 0; v < serial.GetNV(); v++)
  {
    serial.GetVertex(v)[0] -= 1.0, serial.GetVertex(v)[1] -= 1.0;
  }
  int bottom = -1;
  mfem::Array<int> vertices;
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    serial.GetBdrElementVertices(be, vertices);
    bool z0 = true;
    for (const int v : vertices)
    {
      z0 = z0 && serial.GetVertex(v)[2] == 0.0;
    }
    bottom = z0 ? serial.GetBdrAttribute(be) : bottom;
  }
  REQUIRE(bottom > 0);
  mfem::ParMesh mesh(world, serial);
  auto entries = CellsEntries();
  entries[0].attributes = entries[1].attributes = {bottom};
  const auto in = CellsRoot();
  const SurfaceCells cells =
      CutSurfaceCells(world, mesh, entries, 2, 1.0, root ? &in : nullptr);
  REQUIRE(cells.boundary_elements.size() + 1 == cells.result.sample_off.size());
  for (const int be : cells.boundary_elements)
  {
    CHECK(mesh.GetBdrAttribute(be) == bottom);
  }
  const HandOver h = CellsHandOver();
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier classify(cells.geometry, t, h, owner_row, 1.0);
  const int last = Mpi::Size(world) - 1, rank = Mpi::Rank(world);
  const SurfaceDensity flat = [](std::int32_t, std::size_t, int, const Point3 &)
  { return 1.0; };
  const auto ledgers = ServingCellLedgers(world, cells, classify, 2, flat);
  if (root)
  {
    CHECK(std::abs(cells.result.ledger.Area(0, kLabelFace) - 28.0) <= 1e-12 * 28.0);
    CHECK(std::abs(ledgers[0].Area(0, 0) - 1.0) <= 1e-12);
    CHECK(std::abs(ledgers[0].Area(0, kClassOwnStretch) - 1.0) <= 1e-12);
    CHECK(std::abs(ledgers[1].Energy(0, 2, 0) - 2.0) <= 1e-12);
  }
  const SurfaceDensity bad = [&](std::int32_t, std::size_t f, int, const Point3 &)
  {
    if (f == 1 && rank == last)
    {
      throw std::runtime_error("a planted density defect");
    }
    return 1.0;
  };
  CHECK_THROWS_AS(ServingCellLedgers(world, cells, classify, 2, bad), std::runtime_error);
}
