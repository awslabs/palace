// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2servingcells.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "utils/communication.hpp"
#include "utils/labels.hpp"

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
// 0's; r2, r3 h 1's; r3 not served by the lookup: NO-MODEL), one handed station a run.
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
    run.answer.reason = (r == 3) ? LookupReason::kNoModel : LookupReason::kServed;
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
  ServedEnergies served = CellsServed();  // W4d: the units' spans and ends broadcast too
  served.covers[0].spans = {{{0.0, 0.5}, {0.5, 1.0}}};
  served.covers[0].span_unit = {{0, 1}};
  ServedRun &r0 = served.runs.emplace_back();
  r0.run = 0, r0.owner = -1, r0.by = ServedBy::kSectionOwner, r0.ends = {0.0, 0.5, 1.0};
  const CellClassTable t_self =
      CellClassTableOf(h, CellsStations(h), CellsPlan(), served, 2);
  CellClassTable t_world = root ? t_self : CellClassTable{};
  BroadcastCellClassTable(world, t_world);
  CHECK((t_world.run_end_off == t_self.run_end_off && t_world.run_end == t_self.run_end &&
         t_self.run_end.size() == 3 &&
         t_world.covers.at(0).spans == served.covers[0].spans &&
         t_world.covers[0].span_unit == served.covers[0].span_unit));
  CHECK((t_world.owner_record == t_self.owner_record &&
         t_world.owner_record_by == t_self.owner_record_by &&
         t_world.run_record == t_self.run_record && t_world.run_chain == t_self.run_chain &&
         t_world.run_closed == t_self.run_closed && t_world.covers.size() == 1));
  CHECK((t_world.run_word == t_self.run_word && t_world.run_served == t_self.run_served &&
         t_world.run_raw_off == t_self.run_raw_off && t_world.run_raw == t_self.run_raw &&
         t_self.run_word.size() == 4));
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

TEST_CASE("IdentificationV2 serving A RUN'S CAUSE: one definition for the plan and the "
          "totals",
          "[identificationv2][Serial]")
{
  // W4c (finding (a)): the rule PlanServing applied inline, now RunCauseOf: no holder
  // NO-OWNER, two SHARED-STRETCH (raw), a stored-model holder kStoredModel, a NOT-BUILT
  // holder served or raw by the lookup's word, a raw holder raw by its word; a section
  // home's run served or raw; a holder that is not the plan's refused.
  StationRun run;
  run.claim_kind = 1;
  run.answer.reason = LookupReason::kServed;
  const std::vector<ServedBy> by = {ServedBy::kStoredModel, ServedBy::kSectionNotBuilt,
                                    ServedBy::kRaw};
  const std::vector<std::string> word = {"", "", "OFF-PLANE"};
  const auto cause = [&](std::vector<std::int64_t> holders)
  { return RunCauseOf(run, holders, by, word); };
  const std::string served(LookupReasonCode(LookupReason::kServed));
  CHECK((cause({}).by == ServedBy::kRaw && cause({}).word == "NO-OWNER"));
  CHECK((cause({0, 1}).by == ServedBy::kRaw && cause({0, 1}).word == "SHARED-STRETCH"));
  CHECK((cause({0}).by == ServedBy::kStoredModel && cause({0}).owner == 0));
  CHECK((cause({1}).by == ServedBy::kSectionNotBuilt && cause({1}).word == served));
  CHECK((cause({2}).by == ServedBy::kRaw && cause({2}).word == "OFF-PLANE"));
  CHECK(cause({2}).owner == 2);
  CHECK_THROWS_AS(cause({3}), std::logic_error);
  run.answer.reason = LookupReason::kStamp;
  const std::string stamp(LookupReasonCode(LookupReason::kStamp));
  CHECK((cause({1}).by == ServedBy::kRaw && cause({1}).word == stamp));
  run.claim_kind = 0;
  CHECK((cause({}).by == ServedBy::kRaw && cause({}).word == stamp));
  run.answer.reason = LookupReason::kServed;
  CHECK((cause({}).by == ServedBy::kSectionOwner && cause({}).owner == -1));
}

TEST_CASE(
    "IdentificationV2 serving THE TOTALS: the replacement form, the coverage by cause "
    "and word, STATION-CLIPPED, the ledgers' identities",
    "[identificationv2][Serial]")
{
  // W4c on the hand route, its entries SA (entry 0 unboxed, entry 1 boxed), the density
  // (1 + f)(1 + x + 2 y^2). The home's run r0 [0, 2] holds one raw sub-interval [1, 2]
  // (its stretch's shares 0.5, 1; ruling WR-R9; its end at an element edge, so that its
  // cells' areas are exact). Served values planted (SA): 2 h 0's model at part
  // 0, 5 its run r1 at part 1, 3 r2, 4 r0; U_T^raw the face's whole energy (1 + f) 644 / 3
  // (no curved element). In closed form: theta of a strip [a, b] x [-R, R] is
  // (b - a)(1 + (a + b) / 2) + (b - a) / 6; of the left end's half disc (WEDGE)
  // 9 pi / 64 - 1 / 12, of the right end's (CONTENT) 105 pi / 64 + 1 / 12.
  const auto in = CellsRoot();
  auto entries = CellsEntries();
  entries[0].type = entries[1].type = static_cast<int>(InterfaceDielectric::SA);
  const auto all = CellsElements();
  SurfaceCells cells;
  cells.geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  cells.entries = entries;
  for (const auto &t : all)
  {
    cells.boundary_elements.push_back(t.boundary_element);
  }
  cells.result = RunOwnerCells(MPI_COMM_SELF, entries, all, cells.geometry,
                               MfemPieceRules(2), {}, nullptr, &in);
  const HandOver h = CellsHandOver();
  ServedEnergies served = CellsServed();
  ServedRun &clip = served.runs.emplace_back();
  clip.run = 0, clip.owner = -1, clip.by = ServedBy::kSectionOwner;
  clip.raw_intervals = {{0.5, 1.0}};
  const std::array<double, 9> planted = {2.0, 0.0, 5.0, 0.0, 0.0, 3.0, 3.0, 4.0, 4.0};
  for (std::size_t k = 0; k < planted.size(); k++)
  {
    served.records[k].record.served = {planted[k], 0.0, 0.0};
  }
  const ServingPlan plan = CellsPlan();
  const CellClassTable t = CellClassTableOf(h, CellsStations(h), plan, served, 2);
  const std::string s(LookupReasonCode(LookupReason::kServed)),
      no_model(LookupReasonCode(LookupReason::kNoModel));
  CHECK(t.run_word == std::vector<std::string>{s, s, s, no_model});
  CHECK(t.run_served == std::vector<std::uint8_t>{1, 1, 0, 1, 1, 1, 0, 0});
  CHECK(t.run_raw_off == std::vector<std::int64_t>{0, 1, 1, 1, 1});
  CHECK(t.run_raw == std::vector<double>{1.0, 2.0});
  served.runs.push_back(clip);
  CHECK_THROWS_AS(CellClassTableOf(h, CellsStations(h), plan, served, 2), std::logic_error);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier classify(cells.geometry, t, h, owner_row, 1.0);
  const SurfaceDensity density = [](std::int32_t, std::size_t f, int, const Point3 &x)
  { return (1.0 + double(f)) * (1.0 + x[0] + 2.0 * x[1] * x[1]); };
  const auto ledgers = ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density);
  const auto strip = [](double a, double b)
  { return (b - a) * (1.0 + 0.5 * (a + b)) + (b - a) / 6.0; };
  const double pi = std::numbers::pi, wedge = 9.0 * pi / 64.0 - 1.0 / 12.0,
               end = 105.0 * pi / 64.0 + 1.0 / 12.0;
  const auto near = [](double a, double b) { return std::abs(a - b) <= 1e-12 * 500.0; };
  const double in0 = strip(2, 3), r0 = strip(0, 1), r2 = strip(4, 5);
  const auto kb = [](ServedBy b) { return static_cast<std::size_t>(b); };
  const std::array<double, 3> raw0 = {644.0 / 3.0, 0.0, 0.0},
                              raw1 = {1288.0 / 3.0, 0.0, 0.0};
  for (std::size_t f = 0; f < 2; f++)
  {
    CAPTURE(f);
    std::vector<ServedRecord> records = served.records;
    const double m = 1.0 + double(f);
    const V2Totals v =
        V2TotalsOf(f, ledgers[f], entries, t, plan, records, f ? raw1 : raw0);
    const double first = f ? strip(2, 4) : in0;  // h 0: its model at 0, its run r1 at 1
    // W4d: ONE unboxed entry of the Type: its row IS the total, bit for bit, no flag; the
    // boxed entry NOT-EVALUATED with its raw only.
    const std::vector<double> raw_entry = {(f ? raw1 : raw0)[0], 7.0};
    CHECK(RawByType(entries, raw_entry) == (f ? raw1 : raw0));
    const V2Rows rows = V2RowsOf(f, ledgers[f], entries, records, v, raw_entry);
    CHECK((rows.rows.at(0).corrected == v.corrected[0] && rows.rows[0].split_units == 0));
    CHECK((rows.rows.at(1).word == "NOT-EVALUATED" && rows.rows[1].raw == 7.0));
    CHECK(V2RowsLine(rows, f).find("SA one entry (the total)") != std::string::npos);
    CHECK(near(v.corrected[0],
               m * (644.0 / 3.0 - first - r0 - r2) + (f ? 5.0 : 2.0) + 4.0 + 3.0));
    CHECK(near(v.by_cause[kb(f ? ServedBy::kSectionConductors : ServedBy::kStoredModel)][0],
               m * first));
    CHECK(near(v.by_cause[kb(ServedBy::kSectionOwner)][0], m * r0));
    CHECK(near(v.by_cause[kb(ServedBy::kSectionNotBuilt)][0], m * r2));
    CHECK(near(v.raw_by_word.at("STATION-CLIPPED")[0], m * strip(1, 2)));
    CHECK(near(v.raw_by_word.at(no_model)[0], m * (strip(5, 6) + strip(6, 8))));
    CHECK(near(v.raw_by_word.at("NOT-HANDED")[0], m * strip(8, 10)));
    CHECK(near(v.raw_by_word.at("CONTENT")[0], m * (strip(10, 12) + end)));
    CHECK(near(v.raw_by_word.at("WEDGE")[0], m * wedge));
    CHECK(v.raw_by_word.count("OWN-STRETCH") == (f ? 0u : 1u));
    if (f == 0)
    {
      CHECK(near(v.raw_by_word.at("OWN-STRETCH")[0], strip(3, 4)));
    }
    // The coverage closes: N_T = served + raw, the raw by its words.
    std::vector<double> causes, words;
    for (std::size_t b = 0; b < kServedByCount; b++)
    {
      causes.push_back(v.by_cause[b][0]);
    }
    for (const auto &[w, e] : v.raw_by_word)
    {
      words.push_back(e[0]);
    }
    CHECK(near(v.near_edge[0], ExactSum(causes)));
    CHECK(near(v.by_cause[kb(ServedBy::kRaw)][0], ExactSum(words)));
    CHECK((v.corrected[1] == 0.0 && v.near_edge[2] == 0.0 && v.raw[1] == 0.0));
    CHECK(near(records[f ? 2 : 0].record.thin[0], m * first));
    CHECK(near(records[f ? 6 : 5].record.thin[0], m * r2));
    // NOTHING SERVED: every record raw by a word: U_T = U_T^raw bit for bit.
    std::vector<ServedRecord> none = served.records;
    for (auto &x : none)
    {
      x.record.word = "STAMP";
    }
    const V2Totals w = V2TotalsOf(f, ledgers[f], entries, t, plan, none, f ? raw1 : raw0);
    CHECK(w.corrected[0] == (f ? raw1 : raw0)[0]);
    CHECK(w.by_cause[kb(ServedBy::kSectionOwner)][0] == 0.0);
    CHECK(near(w.raw_by_word.at("STAMP")[0], m * (first + r0 + r2)));
    CHECK(near(w.near_edge[0], v.near_edge[0]));
  }
  // THE LEDGERS' IDENTITIES: L3 per entry within its bar, L5 at the planted U_T^raw; a
  // class's area lost is refused; a curved element's area in P4's ledger: L5 not read.
  const ServingLedgerCheck c =
      CheckServingLedgers(ledgers[0], cells.result.ledger, entries, raw0);
  REQUIRE(c.l3_residual.size() == 2);
  CHECK((c.l3_residual[0] <= c.l3_bar[0] && c.l3_residual[1] <= c.l3_bar[1]));
  CHECK(c.entries == std::array<std::int64_t, 3>{1, 0, 0});
  CHECK(c.l5_read == std::array<bool, 3>{true, false, false});
  CHECK(c.l5_residual[0] <= 1e-12);
  const std::string line = ServingLedgerLine(c, 0);
  CHECK((line.find("L5 SA ") != std::string::npos &&
         line.find("MS no entry") != std::string::npos));
  const double piece =
      0.5 * std::abs(cells.result.samples.at(0).weight);  // below the scales
  auto lost = ledgers[0];
  lost.AddTerm(0, kClassOwnStretch, -1, piece);
  CHECK_THROWS_AS(CheckServingLedgers(lost, cells.result.ledger, entries, raw0),
                  std::logic_error);
  auto curved = cells.result.ledger;
  curved.AddTerm(0, kLabelCurved, -1, piece);
  CHECK_FALSE(CheckServingLedgers(ledgers[0], curved, entries, raw0).l5_read[0]);
  // The words and the Types.
  std::vector<ServedRecord> records = served.records;
  CHECK(CellClassWord(kClassOwnerWord - 2, t, plan, records) == "NO-MODEL");
  CHECK(CellClassWord(kClassRunWord - 3, t, plan, records) == no_model);
  CHECK(CellClassWord(kLabelRawOpenFace, t, plan, records) == "RAW-OPEN-FACE");
  CHECK(CellClassWord(0, t, plan, records).empty());
  CHECK_THROWS_AS(CellClassWord(kPartOutside, t, plan, records), std::logic_error);
  CHECK_THROWS_AS(CellClassWord(kLabelFace, t, plan, records), std::logic_error);
  CHECK_THROWS_AS(CellClassWord(kClassOwnerWord - 3, t, plan, records), std::logic_error);
  CHECK(ServedTypeOf(static_cast<int>(InterfaceDielectric::SA)) == 0);
  CHECK(ServedTypeOf(static_cast<int>(InterfaceDielectric::MS)) == 1);
  CHECK(ServedTypeOf(static_cast<int>(InterfaceDielectric::MA)) == 2);
  CHECK_THROWS_AS(ServedTypeOf(static_cast<int>(InterfaceDielectric::DEFAULT)),
                  std::logic_error);
}

TEST_CASE("IdentificationV2 serving THE PER-ENTRY ROWS: two unboxed entries of one Type, "
          "the units' shares, the split flag, the rows' line",
          "[identificationv2][Serial]")
{
  // W4d (ruling WR-R9 Q12 (A) sharpened) on the hand route with BOTH entries unboxed SA;
  // the density (1 + f)(1 + x) in entry 0 and (1 + f) for x < 2 (0 beyond) in entry 1: a
  // strip [a, b] x [-R, R] holds (1 + f)(b - a)(1 + (a + b) / 2) in entry 0 and (1 + f)
  // (b - a) in entry 1 (b <= 2). The units: h 0's model two sub-slots (its cover's spans
  // [0, 0.5], [0.5, 1]), the home's run r0 two sub-intervals [0, 1], [1, 2] (ends 0, 0.5,
  // 1). Served (SA): part 0 k0 2 (units 1.5, 0.5), k5 (r2) 3 (none), k7 (r0) 4.25
  // (units 2.5, 1.5 and 0.25 in a third unit without samples); part 1 k2 (r1) 5, k6 (r2) 3,
  // k8 (r0) 4, none with units. Raw U_e: 100, 50 at part 0; 200, 100 at part 1.
  const auto in = CellsRoot();
  auto entries = CellsEntries();
  entries[0].type = entries[1].type = static_cast<int>(InterfaceDielectric::SA);
  entries[1].boxed = entries[1].box.axis_box = false;
  const auto all = CellsElements();
  SurfaceCells cells;
  cells.geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  cells.entries = entries;
  for (const auto &t : all)
  {
    cells.boundary_elements.push_back(t.boundary_element);
  }
  cells.result = RunOwnerCells(MPI_COMM_SELF, entries, all, cells.geometry,
                               MfemPieceRules(2), {}, nullptr, &in);
  const HandOver h = CellsHandOver();
  ServedEnergies served = CellsServed();
  served.covers[0].spans = {{{0.0, 0.5}, {0.5, 1.0}}};
  served.covers[0].span_unit = {{0, 1}};
  ServedRun &r0 = served.runs.emplace_back();
  r0.run = 0, r0.owner = -1, r0.by = ServedBy::kSectionOwner, r0.ends = {0.0, 0.5, 1.0};
  const std::array<double, 9> planted = {2.0, 0.0, 5.0, 0.0, 0.0, 3.0, 3.0, 4.25, 4.0};
  for (std::size_t k = 0; k < planted.size(); k++)
  {
    served.records[k].record.served = {planted[k], 0.0, 0.0};
  }
  served.records[0].units = {{1.5, 0.0, 0.0}, {0.5, 0.0, 0.0}};
  served.records[7].units = {{2.5, 0.0, 0.0}, {1.5, 0.0, 0.0}, {0.25, 0.0, 0.0}};
  const ServingPlan plan = CellsPlan();
  const CellClassTable t = CellClassTableOf(h, CellsStations(h), plan, served, 2);
  CHECK(t.run_end_off == std::vector<std::int64_t>{0, 3, 3, 3, 3});
  CHECK(t.run_end == std::vector<double>{0.0, 1.0, 2.0});
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier classify(cells.geometry, t, h, owner_row, 1.0);
  const SurfaceDensity density = [](std::int32_t e, std::size_t f, int, const Point3 &x)
  { return (1.0 + double(f)) * (e == 0 ? 1.0 + x[0] : (x[0] < 2.0 ? 1.0 : 0.0)); };
  const auto ledgers = ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density);
  const auto near = [](double a, double b) { return std::abs(a - b) <= 1e-12 * 500.0; };
  // THE UNIT CHANNELS: r0's sub-intervals exact (their ends at element edges); h 0's two
  // sub-slots partition its record (classed per sample: the end 2.5 inside an element).
  CHECK((near(ledgers[0].Energy(0, 7, 1), 1.5) && near(ledgers[0].Energy(0, 7, 2), 2.5)));
  CHECK((near(ledgers[0].Energy(1, 7, 1), 1.0) && near(ledgers[0].Energy(1, 7, 2), 1.0)));
  CHECK((ledgers[0].Energy(0, 7, 3) == 0.0 && near(ledgers[1].Energy(0, 8, 1), 3.0)));
  CHECK((ledgers[0].Energy(0, 0, 1) > 0.0 && ledgers[0].Energy(0, 0, 2) > 0.0));
  CHECK(near(ledgers[0].Energy(0, 0, 1) + ledgers[0].Energy(0, 0, 2), 3.5));
  CHECK(ledgers[0].Energy(1, 0, 1) == 0.0);
  const std::array<std::vector<double>, 2> raw_entry = {std::vector<double>{100.0, 50.0},
                                                        std::vector<double>{200.0, 100.0}};
  for (std::size_t f = 0; f < 2; f++)
  {
    CAPTURE(f);
    std::vector<ServedRecord> records = served.records;
    const auto raw = RawByType(entries, raw_entry[f]);
    CHECK(raw == std::array<double, 3>{f ? 300.0 : 150.0, 0.0, 0.0});
    const V2Totals v = V2TotalsOf(f, ledgers[f], entries, t, plan, records, raw);
    CHECK(near(v.corrected[0], f ? 273.0 : 144.25));
    const V2Rows rows = V2RowsOf(f, ledgers[f], entries, records, v, raw_entry[f]);
    REQUIRE(rows.rows.size() == 2);
    const V2Row &a = rows.rows[0], &b = rows.rows[1];
    CHECK((a.word.empty() && b.word.empty() && a.raw == raw_entry[f][0]));
    CHECK(rows.entries == std::array<std::int64_t, 3>{2, 0, 0});
    CHECK(rows.residual[0] <= rows.bar[0]);
    // Part 0: k0's and k5's shares all entry 0's (no thin energy of entry 1 there: not
    // split); k7's two units by their own shares and its rest 0.25 (the unit without
    // samples) by k7's, 4 : 2: three split units each. Part 1: k8 without units by its
    // shares 8 : 4 (split), k2 and k6 entry 0's.
    const double e0 = f ? 8.0 / 3.0 : 1.5 + 1.5 * 2.5 / 3.5 + 0.25 * 4.0 / 6.0,
                 e1 = f ? 4.0 / 3.0 : 1.0 + 1.5 / 3.5 + 0.25 * 2.0 / 6.0;
    CHECK(near(a.corrected, f ? 200.0 - 35.0 + 8.0 + e0 : 100.0 - 13.0 + 5.0 + e0));
    CHECK(near(b.corrected, f ? 100.0 - 4.0 + e1 : 50.0 - 2.0 + e1));
    CHECK((a.split_units == (f ? 1 : 3) && b.split_units == (f ? 1 : 3)));
    CHECK((near(a.split_energy, e0) && near(b.split_energy, e1)));
    CHECK(near(a.corrected + b.corrected, v.corrected[0]));
    const std::string line = V2RowsLine(rows, f);
    CHECK((line.find("SA 2 entries") != std::string::npos &&
           line.find("MS no entry") != std::string::npos &&
           line.find("rows with split units 2") != std::string::npos &&
           line.find("NOT-EVALUATED 0") != std::string::npos));
    // The rows' line refuses a total they do not sum to and a raw that is not the totals'.
    V2Totals off = v;
    off.corrected[0] += 1.0;
    CHECK_THROWS_AS(V2RowsOf(f, ledgers[f], entries, records, off, raw_entry[f]),
                    std::logic_error);
    std::vector<double> other = raw_entry[f];
    other[1] += 1.0;
    CHECK_THROWS_AS(V2RowsOf(f, ledgers[f], entries, records, v, other), std::logic_error);
  }
}

TEST_CASE("IdentificationV2 serving A RUN'S RAW SUB-INTERVALS: the clipped stations' "
          "sub-intervals on the run's span",
          "[identificationv2][Serial]")
{
  // WR-R9: a stretch of 8 um (breakpoints 0, 2, 5, 8), two stations a sub-interval; a
  // station of sub-interval 1 and one of 2 clipped: the raw sub-intervals as shares of the
  // stretch, [0.25, 0.625] and [0.625, 1] (the last end 1 exactly), their length 6 um. None
  // where no station was applied.
  StretchStations at;
  at.breakpoints = {0.0, 2.0, 5.0, 8.0};
  StretchApplication app;
  for (std::size_t i = 0; i < 3; i++)
  {
    for (int j = 0; j < 2; j++)
    {
      Station st;
      st.interval = i, st.gauss = j;
      at.stations.push_back(st);
      app.stations.emplace_back().clipped = (i == 1 && j == 1) || (i == 2 && j == 0);
    }
  }
  SectionStretch s;
  s.xi0 = 0.0, s.xi1 = 8.0;
  ServedRun out;
  RawIntervalsOf(app, at, s, out);
  REQUIRE(out.raw_intervals.size() == 2);
  CHECK(out.raw_intervals[0] == std::array<double, 2>{0.25, 0.625});
  CHECK(out.raw_intervals[1] == std::array<double, 2>{0.625, 1.0});
  CHECK(out.raw_length == 6.0);
  app.stations[3].clipped = app.stations[4].clipped = false;
  ServedRun none;
  RawIntervalsOf(app, at, s, none);
  CHECK((none.raw_intervals.empty() && none.raw_length == 0.0));
  app.stations.pop_back();
  app.stations[3].clipped = true;
  RawIntervalsOf(app, at, s, none);
  CHECK(none.raw_intervals.empty());
}

namespace
{

// A record at part f for the energy-consistent total's case: served (an empty word, by a
// stored model) or raw, its cell word, device energies (every piece; those with D), stored
// energy and pieces without D.
ServedRecord CellRecord(std::int32_t f, bool served, const std::string &cell_word,
                        double device, double device_d, double stored, std::int64_t pieces)
{
  ServedRecord s;
  s.record.field = {f, 0};
  s.record.by = served ? ServedBy::kStoredModel : ServedBy::kRaw;
  s.record.word = served ? "" : "NOT-BUILT";
  s.cell_word = cell_word;
  s.record.cell_device = device, s.record.cell_device_d = device_d;
  s.record.cell_stored = stored, s.record.pieces_without_d = pieces;
  return s;
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE ENERGY-CONSISTENT TOTAL: the served pieces with D "
          "replaced, the others kept and counted by cause, the covered share",
          "[identificationv2][Serial]")
{
  // ConsistentTotalOf (W5; contract 3.5; decision 2572): E_cons = E_raw - SUM over the
  // served D-READ records at part f of [E_dev - a^T D a], one exact sum; a served record
  // without D adds nothing and is counted under its cell word (empty: D-NOT-JUDGED); a raw
  // record and a record of another part add nothing; the covered share by the device
  // cells' energy; nothing served or no D: E_cons = E_raw bit for bit, the share 0; the
  // defects that would print a wrong number refused.
  const double E_raw = 10.0;
  const std::vector<ServedRecord> records = {
      CellRecord(0, true, kCellReadWord, 0.75, 0.75, 0.6, 0),
      CellRecord(0, true, "D-ABSENT", 0.25, 0.0, 0.0, 2),
      CellRecord(0, true, "D-REFUSED PSD", 0.125, 0.0, 0.0, 1),
      CellRecord(0, true, "", 0.0625, 0.0, 0.0, 1),
      CellRecord(0, false, "", 0.0, 0.0, 0.0, 0),
      CellRecord(1, true, kCellReadWord, 9.0, 9.0, 1.0, 0)};
  V2Totals t;
  ConsistentTotalOf(0, records, E_raw, t);
  CHECK(t.raw_total == E_raw);
  CHECK(t.consistent_total == (E_raw - 0.75) + 0.6);
  CHECK(t.covered_share == 0.75 / 1.1875);
  const std::map<std::string, std::int64_t> counts = {
      {"D-ABSENT", 2}, {"D-REFUSED PSD", 1}, {"D-NOT-JUDGED", 1}};
  CHECK(t.pieces_without_d == counts);
  V2Totals one;
  ConsistentTotalOf(1, records, 20.0, one);
  CHECK(one.consistent_total == 12.0);
  CHECK(one.covered_share == 1.0);
  CHECK(one.pieces_without_d.empty());
  const double odd = 0.1 + 0.2;  // not a sum of the records' numbers
  for (const auto &list :
       {std::vector<ServedRecord>{}, std::vector<ServedRecord>{records[1], records[4]}})
  {
    V2Totals none;
    ConsistentTotalOf(0, list, odd, none);
    CHECK(none.consistent_total == odd);  // bit for bit
    CHECK(none.covered_share == 0.0);
  }
  const std::vector<std::vector<ServedRecord>> defects = {
      {CellRecord(0, true, "D-ABSENT", 0.25, 0.0, 0.5, 2)},
      {CellRecord(0, true, "D-ABSENT", 0.25, 0.25, 0.0, 2)},
      {CellRecord(0, true, kCellReadWord, 0.75, 0.75, 0.6, 1)},
      {CellRecord(0, true, kCellReadWord, 0.75, 0.5, 0.6, 0)}};
  for (const auto &d : defects)
  {
    V2Totals x;
    CHECK_THROWS_AS(ConsistentTotalOf(0, d, E_raw, x), std::logic_error);
  }
}
