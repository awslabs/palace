// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "cutcellruletesting.hpp"
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2elementimage.hpp"
#include "models/identificationv2maxwellsolve.hpp"
#include "models/identificationv2servingcells.hpp"
#include "models/identificationv2servingdevice.hpp"
#include "models/identificationv2servingsolve.hpp"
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
  const RouteHandOver held(h);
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
  CHECK((t_world.run_served == t_self.run_served &&
         t_world.run_raw_off == t_self.run_raw_off && t_world.run_raw == t_self.run_raw &&
         t_self.run_word.size() == 4));
  // The runs' words stay on the root (their one reader runs there).
  CHECK((root ? t_world.run_word == t_self.run_word : t_world.run_word.empty()));
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  // The hand-over as the broadcast leaves it: the whole on the root, the index elsewhere.
  const RouteHandOver held_world =
      root ? RouteHandOver(h) : UnpackHandOverIndex(PackHandOverIndex(RouteHandOver(h)));
  const SegmentGrid k_world_grid(c_world.geometry.g.segments, c_world.geometry.g.R);
  const CellClassifier k_world(c_world.geometry, k_world_grid, t_world, held_world,
                               owner_row, 1.0);
  const SegmentGrid k_self_grid(c_self.geometry.g.segments, c_self.geometry.g.R);
  const CellClassifier k_self(c_self.geometry, k_self_grid, t_self, held, owner_row, 1.0);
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
  // THE HAND-OVER IN THE STATION FILE'S UNIT (the wiring writes the handed stations and so
  // the runs x the stations' length_scale, the mesh file's unit): the table reads the runs
  // in P4's kept arclength, so every sample's class is the same (k = 4: exact in binary).
  HandOver h4 = h;
  for (StationRun &run : h4.runs)
  {
    run.s_lo *= 4.0, run.s_hi *= 4.0;
  }
  HandedStations hs4 = CellsStations(h4);
  hs4.length_scale = 4.0;
  const CellClassTable t4 = CellClassTableOf(h4, hs4, CellsPlan(), served, 2);
  CHECK((t4.run_s == t_self.run_s && t4.run_raw == t_self.run_raw &&
         t4.run_end == t_self.run_end && t_world.run_s == t_self.run_s));
  const SegmentGrid k4_grid(c_self.geometry.g.segments, c_self.geometry.g.R);
  const RouteHandOver held4(h4);
  const CellClassifier k4(c_self.geometry, k4_grid, t4, held4, owner_row, 1.0);
  std::int64_t differ = 0;
  for (std::size_t k = 0; k + 1 < r.sample_off.size(); k++)
  {
    for (auto i = static_cast<std::size_t>(r.sample_off[k]);
         i < static_cast<std::size_t>(r.sample_off[k + 1]); i++)
    {
      const OwnedSample &q = r.samples[i];
      const Point3 x =
          FromFace(r.frames[static_cast<std::size_t>(r.frame_off[k] + q.triangle)], q.x);
      for (std::size_t f = 0; f < 2; f++)
      {
        differ +=
            (k4.Class(k4.Key(q.owner, x), f) == k_self.Class(k_self.Key(q.owner, x), f))
                ? 0
                : 1;
      }
    }
  }
  CHECK(differ == 0);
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
    for (std::int32_t slot = 0; slot < 10; slot++)  // 4: the whole, 9: box 1's share
    {
      CAPTURE(f, slot);
      REQUIRE(l_world[f].Labels(slot) == l_self[f].Labels(slot));
      for (const std::int32_t label : l_self[f].Labels(slot))
      {
        CAPTURE(label);
        CHECK(l_world[f].Area(slot, label) == l_self[f].Area(slot, label));
        CHECK(l_world[f].Energy(slot, label, 0) == l_self[f].Energy(slot, label, 0));
        for (std::int32_t u = 1; u <= 3; u++)  // the units, a box's too (WR-R31)
        {
          CHECK(l_world[f].Energy(slot, label, u) == l_self[f].Energy(slot, label, u));
        }
      }
    }
    CHECK((l_self[f].Labels(1).empty() && l_self[f].Labels(2).empty()));
  }
  // h 0's two sub-slots wholly in entry 1's box: its units there are slot 0's, bit for bit.
  CHECK((l_self[0].Energy(3, 0, 1) > 0.0 && l_self[0].Energy(3, 0, 2) > 0.0));
  CHECK((l_self[0].Energy(3, 0, 1) == l_self[0].Energy(0, 0, 1) &&
         l_self[0].Energy(3, 0, 2) == l_self[0].Energy(0, 0, 2)));
  // The Type's whole (slot 4, WR-R37) is entry 0's faces whole, bit for bit.
  CHECK((l_self[0].Labels(4) == l_self[0].Labels(0) &&
         l_self[0].Energy(4, 7, 0) == l_self[0].Energy(0, 7, 0) &&
         l_self[1].Area(4, 8) == l_self[1].Area(0, 8)));
  // Box 1's share (slot 9, WR-R38): h 0's samples all in the box: its whole's, bit for bit.
  CHECK((l_self[0].Energy(9, 0, 0) == l_self[0].Energy(4, 0, 0) &&
         l_self[0].Energy(9, 0, 0) > 0.0 && l_self[0].Area(9, 7) < l_self[0].Area(4, 7)));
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
      CutSurfaceCells(world, mesh, entries, 2, 1.0, root ? &in : nullptr, nullptr);
  REQUIRE(cells.boundary_elements.size() + 1 == cells.result.sample_off.size());
  for (const int be : cells.boundary_elements)
  {
    CHECK(mesh.GetBdrAttribute(be) == bottom);
  }
  const HandOver h = CellsHandOver();
  // The hand-over as the broadcast leaves it: the whole on the root, the index elsewhere.
  const RouteHandOver held =
      root ? RouteHandOver(h) : UnpackHandOverIndex(PackHandOverIndex(RouteHandOver(h)));
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const SegmentGrid classify_grid(cells.geometry.g.segments, cells.geometry.g.R);
  const CellClassifier classify(cells.geometry, classify_grid, t, held, owner_row, 1.0);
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

TEST_CASE("IdentificationV2 serving THE BATCH'S CANDIDATE GRID: a process's own blocks key "
          "every sample, piece, site and port point as the whole grid does",
          "[identificationv2][Serial][Parallel]")
{
  // The cut of THE CELLS CUT AGAIN (its box in tetrahedra: the rules' reach needs
  // simplices) with the pieces' mesh (null on the root: its grid is the whole) and one port
  // point: every key a rank forms on the cut's grid equals the key on a whole grid, field
  // for field; its device pieces and sites are the whole grid's; a key at a point no
  // element of a non-root rank reaches stops by name.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(14, 2, 1, mfem::Element::TETRAHEDRON, 14.0, 2.0, 1.0);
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
  const std::vector<Point3> ports = {{6.0, 0.25, 0.0}};
  const SurfaceCells cells = CutSurfaceCells(
      world, mesh, entries, 2, 1.0, root ? &in : nullptr, root ? nullptr : &mesh, ports);
  const OwnerGeometry &g = cells.geometry.g;
  const SegmentGrid whole(g.segments, g.R);
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier mine(cells.geometry, cells.grid, t, held, owner_row, 1.0);
  const CellClassifier all(cells.geometry, whole, t, held, owner_row, 1.0);
  const auto same = [](const SampleKey &a, const SampleKey &b)
  {
    return std::tie(a.fixed, a.owner, a.run, a.slot_unit, a.run_unit, a.in_cover, a.wedge,
                    a.clipped) == std::tie(b.fixed, b.owner, b.run, b.slot_unit, b.run_unit,
                                           b.in_cover, b.wedge, b.clipped);
  };
  const OwnerCellsResult &res = cells.result;
  std::int32_t label = kPartOutside;
  for (std::size_t k = 0; k + 1 < res.sample_off.size(); k++)
  {
    const auto f0 = static_cast<std::size_t>(res.frame_off[k]);
    for (auto i = res.sample_off[k]; i < res.sample_off[k + 1]; i++)
    {
      const OwnedSample &q = res.samples[static_cast<std::size_t>(i)];
      const Point3 x = FromFace(res.frames[f0 + static_cast<std::size_t>(q.triangle)], q.x);
      CHECK(same(mine.Key(q.owner, x), all.Key(q.owner, x)));
      // A label whose key reads the grid (a content owner's key reads none).
      const bool reads =
          q.owner >= 0 && static_cast<owners::Tier>(
                              cells.geometry.tier[static_cast<std::size_t>(q.owner)]) !=
                              owners::Tier::kContent;
      label = reads ? q.owner : label;
    }
  }
  const PointOwner po = OwnerOfPoint(g, cells.grid, ports[0]);
  CHECK(po.owner == OwnerOfPoint(g, whole, ports[0]).owner);
  const std::int32_t port_label = SampleLabelOf(cells.geometry, po.owner);
  CHECK(same(mine.Key(port_label, ports[0]), all.Key(port_label, ports[0])));
  const mfem::ParMesh *cut_for = root ? nullptr : &mesh;
  const DevicePieces a =
      DevicePiecesOf(cells.geometry, t, held, owner_row, mine, 1.0, cut_for);
  const DevicePieces b =
      DevicePiecesOf(cells.geometry, t, held, owner_row, all, 1.0, cut_for);
  REQUIRE(a.pieces.size() == b.pieces.size());
  REQUIRE(a.sites.size() == b.sites.size());
  for (std::size_t i = 0; i < a.pieces.size(); i++)
  {
    CHECK((a.pieces[i].segment == b.pieces[i].segment &&
           a.pieces[i].first == b.pieces[i].first && a.pieces[i].last == b.pieces[i].last &&
           same(a.pieces[i].key, b.pieces[i].key)));
  }
  for (std::size_t i = 0; i < a.sites.size(); i++)
  {
    CHECK((a.sites[i].x == b.sites[i].x && a.sites[i].in == b.sites[i].in &&
           a.sites[i].out == b.sites[i].out && same(a.sites[i].key, b.sites[i].key)));
  }
  if (!root)
  {
    CHECK_THROWS_AS(cells.grid.Near(Point3{1.0e3, 0.0, 0.0}, 1.0), std::logic_error);
  }
  if (!root && label >= 0)
  {
    CHECK_THROWS_AS(mine.Key(label, Point3{1.0e3, 0.0, 0.0}), std::logic_error);
  }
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
  const RouteHandOver held(h);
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
  const SegmentGrid classify_grid(cells.geometry.g.segments, cells.geometry.g.R);
  const CellClassifier classify(cells.geometry, classify_grid, t, held, owner_row, 1.0);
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
    // boxed entry by its box (WR-R31: THE BOXED ROWS' case), its raw 7.
    const std::vector<double> raw_entry = {(f ? raw1 : raw0)[0], 7.0};
    CHECK(RawByType(entries, raw_entry) == (f ? raw1 : raw0));
    const V2Rows rows = V2RowsOf(f, ledgers[f], entries, records, v, raw_entry);
    CHECK((rows.rows.at(0).corrected == v.corrected[0] && rows.rows[0].split_units == 0));
    CHECK((rows.rows.at(1).word.empty() && rows.rows[1].boxed && rows.rows[1].raw == 7.0 &&
           rows.rows[1].box_residual <= rows.rows[1].box_bar));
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
  const RouteHandOver held(h);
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
  const SegmentGrid classify_grid(cells.geometry.g.segments, cells.geometry.g.R);
  const CellClassifier classify(cells.geometry, classify_grid, t, held, owner_row, 1.0);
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

TEST_CASE(
    "IdentificationV2 serving THE BOXED ROWS: whole pieces in a box, a unit across its "
    "edge, a box with nothing served, boxes that tile the Type, every target boxed",
    "[identificationv2][Serial]")
{
  // WR-R31, WR-R37 on the hand route, every entry SA, the density (1 + f)(1 + x) in every
  // slot, served as THE PER-ENTRY ROWS' case: entry 0 unboxed (the face whole); boxes by x:
  // entry 1 [1.5, 3) (the home's run r0 [0, 2] there on [1.5, 2), h 0's IN [2, 3] wholly),
  // entry 2 [8, 10) (no served record), entries 3 [-10, 1.5) and 4 [3, 20) (with entry 1
  // they tile the face). Part 0 in box 1: k0 whole (-3.5 + 1.5 + 0.5); k7 -1.375, its unit
  // [0, 1] nothing, its unit [1, 2] 1.5 x 1.375 / 2.5 (split at x = 1.5), its rest 0.25 x
  // 1.375 / 4 (split). Then the same boxes without entry 0 (every target boxed).
  const auto in = CellsRoot();
  std::vector<TargetEntry> entries(5, CellsEntries()[1]);
  const std::array<std::array<double, 2>, 5> span = {
      {{0.0, 0.0}, {1.5, 3.0}, {8.0, 10.0}, {-10.0, 1.5}, {3.0, 20.0}}};
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    entries[e].index = static_cast<int>(e) + 1;
    entries[e].type = static_cast<int>(InterfaceDielectric::SA);
    entries[e].box.lo[0] = span[e][0], entries[e].box.hi[0] = span[e][1];
  }
  entries[0].boxed = entries[0].box.axis_box = false;
  const std::vector<TargetEntry> boxed(entries.begin() + 1, entries.end());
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
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  const ServingPlan plan = CellsPlan();
  const CellClassTable t = CellClassTableOf(h, CellsStations(h), plan, served, 2);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const SurfaceDensity density = [](std::int32_t, std::size_t f, int, const Point3 &x)
  { return (1.0 + double(f)) * (1.0 + x[0]); };
  const auto ledgers_of = [&](const std::vector<TargetEntry> &targets)
  {
    auto all = CellsElements();
    SurfaceCells cells;
    cells.geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
    cells.entries = targets;
    for (auto &el : all)
    {
      el.entries.clear();
      for (std::size_t e = 0; e < targets.size(); e++)
      {
        el.entries.push_back(static_cast<std::int32_t>(e));
      }
      cells.boundary_elements.push_back(el.boundary_element);
    }
    cells.result = RunOwnerCells(MPI_COMM_SELF, targets, all, cells.geometry,
                                 MfemPieceRules(2), {}, nullptr, &in);
    const SegmentGrid classify_grid(cells.geometry.g.segments, cells.geometry.g.R);
    const CellClassifier classify(cells.geometry, classify_grid, t, held, owner_row, 1.0);
    return ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density);
  };
  const auto ledgers = ledgers_of(entries), all_boxed = ledgers_of(boxed);
  const auto near = [](double a, double b)
  { return std::abs(a - b) <= 1e-10 * (1.0 + std::abs(b)); };
  // THE TYPE'S WHOLE: entry 0's faces whole, bit for bit; every target boxed, entry 1's.
  const int sa = static_cast<int>(InterfaceDielectric::SA);
  const std::int32_t W = TypeWholeSlot(5, sa), Wb = TypeWholeSlot(4, sa);
  CHECK((W == 13 && ledgers[0].Labels(W) == ledgers[0].Labels(0)));
  CHECK(ledgers[0].Energy(W, 7, 2) == ledgers[0].Energy(0, 7, 2));
  CHECK(near(all_boxed[0].Energy(Wb, 7, 0), ledgers[0].Energy(0, 7, 0)));
  // Box 1's units (slot n + 1 = 6): r0's [0, 1] none, its [1, 2] on [1.5, 2); h 0's whole.
  CHECK((ledgers[0].Energy(6, 7, 1) == 0.0 && near(ledgers[0].Energy(6, 7, 2), 1.375)));
  CHECK((ledgers[0].Energy(6, 0, 1) == ledgers[0].Energy(0, 0, 1) &&
         ledgers[0].Energy(6, 0, 2) == ledgers[0].Energy(0, 0, 2)));
  for (std::size_t f = 0; f < 2; f++)
  {
    CAPTURE(f);
    std::vector<ServedRecord> records = served.records;
    const double m = 1.0 + double(f);
    const std::vector<double> raw_entry = {100 * m, 50 * m, 7 * m, 20 * m, 30 * m};
    const V2Totals v =
        V2TotalsOf(f, ledgers[f], entries, t, plan, records, RawByType(entries, raw_entry));
    const V2Rows rows = V2RowsOf(f, ledgers[f], entries, records, v, raw_entry);
    REQUIRE(rows.rows.size() == 5);
    const V2Row &a = rows.rows[0], &b = rows.rows[1], &c = rows.rows[2];
    CHECK((a.corrected == v.corrected[0] && !a.boxed));  // one unboxed entry: the total
    for (std::size_t e = 1; e < 5; e++)
    {
      CAPTURE(e);
      const V2Row &r = rows.rows[e];
      CHECK((r.boxed && r.word.empty() && r.box_residual <= r.box_bar && r.box_bar > 0.0));
    }
    // NOTHING SERVED IN [8, 10): its raw bit for bit, nothing split, all its energy raw.
    CHECK((c.corrected == raw_entry[2] && c.split_units == 0 && c.box_raw == c.box_near));
    // THE TILING BOXES add to the Type's total.
    CHECK(near(b.corrected + rows.rows[3].corrected + rows.rows[4].corrected,
               v.corrected[0]));
    // THE TWO QUADRATURES (review C m3): none in the box nothing is served in; in box 1
    // k7's estimate against its copies' exact cut; over the tiling boxes the gaps cancel
    // (either quadrature gives the boxes all of a record's served energy).
    CHECK((c.box_quadrature_gap == 0.0 && b.box_quadrature_gap != 0.0));
    CHECK(near(b.box_quadrature_gap + rows.rows[3].box_quadrature_gap +
                   rows.rows[4].box_quadrature_gap,
               0.0));
    if (f == 0)
    {
      // WR-R38: k0's whole (its samples all in the box: s = 1 bit for bit), k7's unit [0,
      // 1] nothing, its unit [1, 2] and its rest CROSSING, their shares from the whole's
      // own samples in the box (slot 15 over slot 13), in (0, 1): a quadrature estimate of
      // the exact 1.375 / 2.5 and 1.375 / 4; the bracket is k7's 1.5 + 0.25 J all in or
      // out.
      const std::int32_t S = BoxShareSlot(5, 1);
      CHECK((S == 15 && ledgers[0].Energy(S, 0, 1) == ledgers[0].Energy(W, 0, 1) &&
             ledgers[0].Energy(S, 0, 2) == ledgers[0].Energy(W, 0, 2) &&
             ledgers[0].Energy(S, 7, 1) == 0.0));
      const double s2 = ledgers[0].Energy(S, 7, 2) / ledgers[0].Energy(W, 7, 2),
                   sr = ledgers[0].Energy(S, 7, 0) / ledgers[0].Energy(W, 7, 0);
      CHECK((s2 > 0.0 && s2 < 1.0 && sr > 0.0 && sr < 1.0));
      CHECK(near(b.corrected, 50.0 - 3.5 - 1.375 + 2.0 + 1.5 * s2 + 0.25 * sr));
      CHECK((b.split_units == 2 && b.crossing_served == 1.75));
      CHECK(near(b.split_energy, 1.5 * s2 + 0.25 * sr));
      // WR-R42: each served record's energy given to the box (k0 whole, k7 by its shares,
      // the others none): the row by hand is raw - SUM theta_b(k) + SUM box_served_k.
      double given = 0.0, k0 = -1.0, k7 = -1.0;
      for (const auto &[label, energy] : b.box_served)
      {
        given += energy;
        k0 = (label == 0) ? energy : k0;
        k7 = (label == 7) ? energy : k7;
      }
      CHECK((near(k0, 2.0) && near(k7, 1.5 * s2 + 0.25 * sr)));
      CHECK(near(b.corrected, 50.0 - 3.5 - 1.375 + given));
      CHECK(
          (b.corrected >= 50.0 - 3.5 - 1.375 + 2.0 && b.corrected <= 50.0 - 2.875 + 1.75));
    }
    // EVERY TARGET BOXED (the twins' form): each box evaluated, the same rows, and the
    // tiling boxes' corrections the unboxed correction.
    std::vector<ServedRecord> records_b = served.records;
    const std::vector<double> raw_b(raw_entry.begin() + 1, raw_entry.end());
    const V2Totals vb =
        V2TotalsOf(f, all_boxed[f], boxed, t, plan, records_b, RawByType(boxed, raw_b));
    // ITS RECORDS' THIN from the Type's whole (review C m2): the unboxed run's, none lost.
    std::size_t thin_records = 0;
    for (std::size_t k = 0; k < records_b.size(); k++)
    {
      CHECK(near(records_b[k].record.thin[0], records[k].record.thin[0]));
      thin_records += (records_b[k].record.thin[0] != 0.0) ? 1 : 0;
    }
    CHECK(thin_records >= 2);
    const V2Rows rb = V2RowsOf(f, all_boxed[f], boxed, records_b, vb, raw_b);
    REQUIRE(rb.rows.size() == 4);
    for (std::size_t j = 0; j < 4; j++)
    {
      CHECK((rb.rows[j].word.empty() &&
             near(rb.rows[j].corrected, rows.rows[j + 1].corrected)));
      CHECK(near(rb.rows[j].box_whole, v.corrected[0] - raw_entry[0]));  // the whole's
    }
    CHECK(near((rb.rows[0].corrected - raw_b[0]) + (rb.rows[2].corrected - raw_b[2]) +
                   (rb.rows[3].corrected - raw_b[3]),
               v.corrected[0] - raw_entry[0]));
    const std::string line = V2RowsLine(rb, f);
    CHECK((line.find("boxed rows 4") != std::string::npos &&
           line.find("NOT-EVALUATED 0") != std::string::npos));
    // THE BOX'S LINE refuses a served energy that is not a number.
    records_b[f ? 8 : 7].record.served[0] = std::numeric_limits<double>::infinity();
    CHECK_THROWS_AS(V2RowsOf(f, all_boxed[f], boxed, records_b, vb, raw_b),
                    std::logic_error);
  }
  // TWO TYPES ON ONE BOXED FACE (review C m6, its M6): an SA and an MS entry, each boxed
  // over the whole face: each box's share holds its own Type's whole alone, bit for bit.
  std::vector<TargetEntry> two(2, entries[4]);
  two[0].box.lo[0] = two[1].box.lo[0] = -10.0, two[0].box.hi[0] = two[1].box.hi[0] = 20.0;
  two[1].type = static_cast<int>(InterfaceDielectric::MS);
  const auto both = ledgers_of(two);
  for (std::size_t b = 0; b < 2; b++)
  {
    const std::int32_t whole = TypeWholeSlot(2, two[b].type), share = BoxShareSlot(2, b);
    REQUIRE(!both[0].Labels(whole).empty());
    CHECK(both[0].Labels(share) == both[0].Labels(whole));
    for (const std::int32_t l : both[0].Labels(whole))
    {
      CHECK(both[0].Area(share, l) == both[0].Area(whole, l));
    }
  }
  // THE SHARE'S GUARD (WR-R38) on a ledger by hand: one boxed SA entry (copies slot 1, its
  // Type's whole slot 5, its share slot 6), one served record without units (1 J): its
  // share 0.25 gives 3 - 0.5 + 0.25; a share above its whole (2 of 1: P4's signed samples)
  // is booked clipped to the box and counted, never a stop (review C MAJOR-1): 3 - 0.5 + 1.
  std::vector<TargetEntry> one(1, entries[1]);
  std::vector<ServedRecord> rec(1);
  rec[0].record.field.field = 0, rec[0].record.by = ServedBy::kStoredModel;
  rec[0].record.served = {1.0, 0.0, 0.0};
  for (const double in_box : {0.25, 2.0})
  {
    CellLedger hand(ScaleExponent(4.0), ScaleExponent(4.0));
    for (const auto &[slot, value] :
         std::array<std::pair<std::int32_t, double>, 3>{{{1, 0.5}, {5, 1.0}, {6, in_box}}})
    {
      hand.AddTerm(slot, 0, -1, value), hand.AddTerm(slot, 0, 0, value);
    }
    const std::vector<double> raw_one = {3.0};
    if (in_box < 1.0)
    {
      const V2Rows r = V2RowsOf(0, hand, one, rec, V2Totals{}, raw_one);
      CHECK((r.rows.at(0).corrected == 2.75 && r.rows[0].split_units == 1 &&
             r.rows[0].crossing_served == 1.0));
    }
    else
    {
      V2Rows r;
      REQUIRE_NOTHROW(r = V2RowsOf(0, hand, one, rec, V2Totals{}, raw_one));
      CHECK((r.rows.at(0).corrected == 3.5 && r.rows[0].split_units == 0 &&
             r.rows[0].crossing_served == 0.0));
      CHECK((r.rows[0].clipped_shares == 1 && r.rows[0].clipped_served == 1.0));
    }
  }
}

TEST_CASE("IdentificationV2 serving A STORED MODEL'S UNITS IN A BOX: one sub-slot wholly "
          "inside, one across the box's wall (ruling WR-R47 (2))",
          "[identificationv2][Serial]")
{
  // THE BOXED ROWS' hand route at part 0 with one box [1.5, 2.75) of SA (entry 1; entry 0
  // unboxed): h 0's stored model k0 serves its IN [2, 3] by two sub-slots (spans [0, 0.5]
  // and [0.5, 1] of its stretch from x = 2: unit 1 on x in [2, 2.5] wholly inside, unit 2
  // on [2.5, 3] across the wall at 2.75); the section home's run k7 as in that case. The
  // density 1 + x on a strip of width 1: k0's thin in the box 0.75 x 3.375 = 2.53125.
  const auto in = CellsRoot();
  std::vector<TargetEntry> entries(2, CellsEntries()[1]);
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    entries[e].index = static_cast<int>(e) + 1;
    entries[e].type = static_cast<int>(InterfaceDielectric::SA);
  }
  entries[1].box.lo[0] = 1.5, entries[1].box.hi[0] = 2.75;
  entries[0].boxed = entries[0].box.axis_box = false;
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
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  const ServingPlan plan = CellsPlan();
  const CellClassTable t = CellClassTableOf(h, CellsStations(h), plan, served, 2);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const SurfaceDensity density = [](std::int32_t, std::size_t f, int, const Point3 &x)
  { return (1.0 + double(f)) * (1.0 + x[0]); };
  auto all = CellsElements();
  SurfaceCells cells;
  cells.geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  cells.entries = entries;
  for (auto &el : all)
  {
    el.entries = {0, 1};
    cells.boundary_elements.push_back(el.boundary_element);
  }
  cells.result = RunOwnerCells(MPI_COMM_SELF, entries, all, cells.geometry,
                               MfemPieceRules(2), {}, nullptr, &in);
  const SegmentGrid classify_grid(cells.geometry.g.segments, cells.geometry.g.R);
  const CellClassifier classify(cells.geometry, classify_grid, t, held, owner_row, 1.0);
  const auto ledgers = ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density);
  const auto near = [](double a, double b)
  { return std::abs(a - b) <= 1e-10 * (1.0 + std::abs(b)); };
  const int sa = static_cast<int>(InterfaceDielectric::SA);
  const std::int32_t W = TypeWholeSlot(2, sa), S = BoxShareSlot(2, 1), B = 2 + 1;
  // k0's unit 1 wholly inside (its share 1 bit for bit), its unit 2 across the wall.
  CHECK(ledgers[0].Energy(S, 0, 1) == ledgers[0].Energy(W, 0, 1));
  const double s02 = ledgers[0].Energy(S, 0, 2) / ledgers[0].Energy(W, 0, 2),
               s2 = ledgers[0].Energy(S, 7, 2) / ledgers[0].Energy(W, 7, 2),
               sr = ledgers[0].Energy(S, 7, 0) / ledgers[0].Energy(W, 7, 0);
  CHECK((s02 > 0.0 && s02 < 1.0 && s2 > 0.0 && s2 < 1.0 && sr > 0.0 && sr < 1.0));
  CHECK((near(ledgers[0].Energy(B, 0, 0), 2.53125) &&
         near(ledgers[0].Energy(B, 7, 0), 1.375)));
  std::vector<ServedRecord> records = served.records;
  const std::vector<double> raw_entry = {100.0, 50.0};
  const V2Totals v =
      V2TotalsOf(0, ledgers[0], entries, t, plan, records, RawByType(entries, raw_entry));
  const V2Rows rows = V2RowsOf(0, ledgers[0], entries, records, v, raw_entry);
  REQUIRE(rows.rows.size() == 2);
  const V2Row &b = rows.rows[1];
  CHECK((b.boxed && b.word.empty() && b.split_units == 3 && b.crossing_served == 2.25));
  double k0 = -1.0, k7 = -1.0;
  for (const auto &[label, energy] : b.box_served)
  {
    k0 = (label == 0) ? energy : k0;
    k7 = (label == 7) ? energy : k7;
  }
  CHECK((near(k0, 1.5 + 0.5 * s02) && near(k7, 1.5 * s2 + 0.25 * sr)));
  CHECK(near(b.corrected, 50.0 - 2.53125 - 1.375 + k0 + k7));  // the row by hand
  CHECK((b.clipped_shares == 0 && b.clipped_served == 0.0));
  // Review C MAJOR-1: P4's samples are signed; a share outside [0, 1] (here k0's unit 2
  // planted with more of its energy in the box than in the whole) is booked clipped to the
  // box and counted with its served energy 0.5, never a stop; the box's line still closes.
  auto signed_ledger = ledgers[0];
  signed_ledger.AddTerm(S, 0, 2, 2.0 * ledgers[0].Energy(W, 0, 2));
  REQUIRE(signed_ledger.Energy(S, 0, 2) > signed_ledger.Energy(W, 0, 2));
  V2Rows clipped;
  REQUIRE_NOTHROW(clipped = V2RowsOf(0, signed_ledger, entries, records, v, raw_entry));
  const V2Row &c = clipped.rows.at(1);
  CHECK((c.clipped_shares == 1 && c.clipped_served == 0.5));
  CHECK(c.box_residual <= c.box_bar);
  for (const auto &[label, energy] : c.box_served)
  {
    CHECK((label != 0 || near(energy, 1.5 + 0.5)));  // unit 2 all to the box
  }
  CHECK(V2RowsLine(clipped, 0).find("shares clipped to [0, 1] 1 carrying 5.000e-01 J") !=
        std::string::npos);
  // MINORS 144: the serving never reads an owner's canonical key end apart: the end flipped
  // (direction and metal side negated together, as a last-bit move of p_min flips them)
  // leaves every class and energy of the serving's ledgers bit for bit (P4's cells kept).
  for (auto &key : cells.geometry.g.keys)
  {
    for (int d = 0; d < 3; d++)
    {
      key.direction[d] = -key.direction[d], key.metal_side[d] = -key.metal_side[d];
    }
  }
  const SegmentGrid flipped_grid(cells.geometry.g.segments, cells.geometry.g.R);
  const CellClassifier flipped(cells.geometry, flipped_grid, t, held, owner_row, 1.0);
  const auto ledgers_f = ServingCellLedgers(MPI_COMM_SELF, cells, flipped, 2, density);
  for (std::size_t f = 0; f < 2; f++)
  {
    for (std::int32_t slot = 0; slot <= S; slot++)
    {
      REQUIRE(ledgers_f[f].Labels(slot) == ledgers[f].Labels(slot));
      for (const std::int32_t label : ledgers[f].Labels(slot))
      {
        for (std::int32_t ch = 0; ch < 3; ch++)
        {
          CHECK(ledgers_f[f].Energy(slot, label, ch) == ledgers[f].Energy(slot, label, ch));
        }
      }
    }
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

TEST_CASE("IdentificationV2 serving THE RUN SUMS: a run whose every sub-interval holds a "
          "clipped station serves 0 a Type; a missing Type otherwise stops",
          "[identificationv2][Serial]")
{
  // Ruling WR-R9: a sub-interval holding a clipped station is raw as a whole, and the
  // station walk leaves the run's sums EMPTY when every sub-interval is so (its rule). Such
  // a run is raw as a whole by STATION-CLIPPED: its served energies are 0 a Type, not a
  // stop naming a Type its section stores. Three sub-intervals of 8 um, two stations of set
  // 0 and one of set 1 a sub-interval.
  StretchStations at;
  at.breakpoints = {0.0, 2.0, 5.0, 8.0};
  StretchApplication app;
  for (std::size_t i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      Station st;
      st.interval = i, st.set = (j < 2) ? 0 : 1, st.gauss = j % 2, st.weight = 1.0;
      at.stations.push_back(st);
      app.stations.emplace_back().clipped = (j == 2 - static_cast<int>(i % 3));
    }
  }
  app.sums.resize(1);
  const auto stop_text = [&](std::int64_t run)
  {
    try
    {
      RunServedSums(app, at, 0, run);
    }
    catch (const std::logic_error &e)
    {
      return std::string(e.what());
    }
    return std::string("no stop");
  };
  // (1) Every sub-interval holds a clipped station (of set 0 or of set 1): 0 a Type.
  CHECK(RunServedSums(app, at, 0, 7) == std::array<double, kServedTypes>{0.0, 0.0, 0.0});
  // (2) The sums as the walk forms them: read by Type in the order of record.
  app.sums[0][0] = {{"MA", 3.0}, {"SA", 1.0}, {"MS", 2.0}};
  CHECK(RunServedSums(app, at, 0, 7) == std::array<double, kServedTypes>{1.0, 2.0, 3.0});
  // (3) A sum without a Type: the stop names the run and the Type.
  app.sums[0][0].pop_back();
  CHECK(stop_text(7) ==
        "run 7: its served section stores no MS response in its owned slot");
  // (4) Empty sums while a station of set 0 is kept (sub-interval 1 holds no clipped
  // station): not the all-clipped case, so the stop stands.
  app.sums[0][0].clear();
  app.stations[4].clipped = false;
  CHECK(stop_text(9) ==
        "run 9: its served section stores no SA response in its owned slot");
  // (5) A sub-interval whose only clipped station is of set 1 is left out as well.
  app.stations[5].clipped = true;
  CHECK(RunServedSums(app, at, 0, 9) == std::array<double, kServedTypes>{0.0, 0.0, 0.0});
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
  s.cell_device_evaluated = true;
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
  // WR-R17 (3): a D-READ record whose device cells were not evaluated adds nothing (its
  // stored 0.5 and its zero E_dev stay out) and is counted by its pieces under
  // D-NOT-EVALUATED (WR-R77 (iv)).
  std::vector<ServedRecord> unformed = records;
  unformed.push_back(CellRecord(0, true, kCellReadWord, 0.0, 0.0, 0.5, 0));
  unformed.back().cell_device_evaluated = false, unformed.back().pieces = 1;
  V2Totals u;
  ConsistentTotalOf(0, unformed, E_raw, u);
  CHECK(u.consistent_total == t.consistent_total);
  CHECK(u.covered_share == t.covered_share);
  CHECK(u.pieces_without_d.size() == 4);
  CHECK(u.pieces_without_d.at("D-NOT-EVALUATED") == 1);
  // A D-READ record with neither a device cell nor a stored cell energy (every station of
  // its run left out: raw as a whole by its run's word) holds no piece: nothing counted.
  unformed.push_back(CellRecord(0, true, kCellReadWord, 0.0, 0.0, 0.0, 0));
  unformed.back().cell_device_evaluated = false;
  V2Totals v;
  ConsistentTotalOf(0, unformed, E_raw, v);
  CHECK(v.consistent_total == t.consistent_total);
  CHECK(v.pieces_without_d == u.pieces_without_d);
  // WR-R77 (iv): a piece whose amplitudes are 0 exactly (a stored cell energy of 0) is
  // counted by its pieces all the same: here a placement's two sub-slots.
  unformed.push_back(CellRecord(0, true, kCellReadWord, 0.0, 0.0, 0.0, 0));
  unformed.back().cell_device_evaluated = false, unformed.back().pieces = 2;
  V2Totals zero;
  ConsistentTotalOf(0, unformed, E_raw, zero);
  CHECK(zero.consistent_total == t.consistent_total);
  CHECK(zero.pieces_without_d.at("D-NOT-EVALUATED") == 3);
}

namespace
{

// THE HAND ROUTE OF THE DEVICE CELLS (W5b): W4b's route, `bent`: the chain turned at node 2
// (x = (4, 0)) towards +y (the turned arm's metal at -x), a convex node between rows 1, 2.
OwnerCellsRootInput DeviceRouteRoot(bool bent)
{
  OwnerCellsRootInput in = CellsRoot();
  for (int k = 3; bent && k <= 6; k++)
  {
    in.chains[0].x[k] = {4.0, 2.0 * (k - 2), 0.0};
  }
  for (int k = 2; bent && k < 6; k++)
  {
    in.chains[0].n_metal[k] = {-1.0, 0.0, 0.0};
  }
  return in;
}

// W4b's records and cover, h 1's run r2 ([4, 5)) with its raw sub-interval [0.5, 1] of its
// span (x in [4.5, 5]: STATION-CLIPPED where r2's record is served).
ServedEnergies DeviceRouteServed()
{
  ServedEnergies served = CellsServed();
  ServedRun &r2 = served.runs.emplace_back();
  r2.run = 2, r2.owner = 1, r2.by = ServedBy::kSectionNotBuilt;
  r2.raw_intervals = {{0.5, 1.0}};
  return served;
}

using DeviceSegment = std::tuple<int, Point3, Point3>;
std::vector<DeviceSegment> SegmentsOf(const DeviceCells &cells)
{
  std::vector<DeviceSegment> out;
  for (const cutcell::Segment &s : cells.segments)
  {
    out.emplace_back(s.slot, s.first, s.direction);
  }
  return out;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 serving THE DEVICE CELLS: the hand route's pieces cut where the "
    "class changes, their slots and the wedge sites",
    "[identificationv2][Serial]")
{
  // W5b on the hand route (one mesh unit 1 um; n = 9 records: a served record k's pieces
  // slot 10 + k, its sites k; raw pieces 19, raw sites 9). Part 0: [0, 2] k7, [2, 3] k0 (h
  // 0's cover: its end cuts the segment; [3, 4] OWN-STRETCH), [4, 4.5) k5 (r2; [4.5, 5] its
  // raw sub-interval and r3's [5, 6] one raw segment), the rest raw; part 1: [0, 2] k8,
  // [2, 4] k2 (one segment), [4, 4.5) k6. The chain end at 0 (the home's WEDGE) a raw site;
  // the one at 12 (CONTENT beside raw) none. Bent at x = 4: that convex node raw beside a
  // served piece, owned on its two sides by two owners: a raw site and one boundary wedge.
  // A raw owner's pieces are raw; a part outside the table and a class naming a record
  // outside the flags are refused.
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  const ServedEnergies served = DeviceRouteServed();
  const CellClassTable table =
      CellClassTableOf(h, CellsStations(h), CellsPlan(), served, 2);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  std::vector<std::uint8_t> flags;
  for (const ServedRecord &r : served.records)
  {
    flags.push_back(RecordServed(r.record) ? 1 : 0);
  }
  const Point3 o{0.0, 0.0, 0.0};
  const auto x = [](double a) { return Point3{a, 0.0, 0.0}; };
  const std::array<std::vector<DeviceSegment>, 2> straight = {{{{17, o, x(2)},
                                                                {10, x(2), x(1)},
                                                                {19, x(3), x(1)},
                                                                {15, x(4), x(0.5)},
                                                                {19, x(4.5), x(1.5)},
                                                                {19, x(6), x(2)},
                                                                {19, x(8), x(2)},
                                                                {19, x(10), x(2)},
                                                                {9, o, o}},
                                                               {{18, o, x(2)},
                                                                {12, x(2), x(2)},
                                                                {16, x(4), x(0.5)},
                                                                {19, x(4.5), x(1.5)},
                                                                {19, x(6), x(2)},
                                                                {19, x(8), x(2)},
                                                                {19, x(10), x(2)},
                                                                {9, o, o}}}};
  const std::array<std::vector<int>, 2> slots = {{{10, 15, 17}, {12, 16, 18}}};
  const std::array<std::vector<std::int64_t>, 2> records = {{{0, 5, 7}, {2, 6, 8}}};
  for (const bool bent : {false, true})
  {
    const auto in = DeviceRouteRoot(bent);
    const auto geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
    const SegmentGrid classify_grid(geometry.g.segments, geometry.g.R);
    const CellClassifier classify(geometry, classify_grid, table, held, owner_row, 1.0);
    const DevicePieces pieces =
        DevicePiecesOf(geometry, table, held, owner_row, classify, 1.0);
    CHECK(pieces.sites.size() == (bent ? 3u : 2u));
    CHECK((pieces.radius == 0.5 && pieces.tie_tolerance == 1e-9));
    for (std::size_t f = 0; f < 2; f++)
    {
      INFO("bent " << bent << " part " << f);
      const DeviceCells cells = DeviceCellsAt(pieces, classify, table, flags, f);
      CHECK(cells.slots == slots[f]);
      CHECK(cells.record == records[f]);
      CHECK((cells.radius == 0.5 && cells.tie_tolerance == 1e-9));
      if (!bent)
      {
        CHECK(SegmentsOf(cells) == straight[f]);
        CHECK(cells.boundary_wedges == 0);
        continue;
      }
      const auto got = SegmentsOf(cells);
      REQUIRE(got.size() == straight[f].size() + 1);
      CHECK(got.back() == DeviceSegment{9, x(4), o});
      CHECK(got[got.size() - 2] == DeviceSegment{9, o, o});
      CHECK(cells.boundary_wedges == 1);
    }
    if (bent)
    {
      continue;
    }
    // Row 2's owner relabelled PARTITION (P4's raw cause): its pieces raw, k5 gone.
    auto raw_geometry = geometry;
    for (std::size_t c = 0; c < raw_geometry.row.size(); c++)
    {
      raw_geometry.raw[c] = (raw_geometry.row[c] == 2) ? kRawPartition : 0;
    }
    const SegmentGrid raw_classify_grid(raw_geometry.g.segments, raw_geometry.g.R);
    const CellClassifier raw_classify(raw_geometry, raw_classify_grid, table, held,
                                      owner_row, 1.0);
    const DevicePieces raw_pieces =
        DevicePiecesOf(raw_geometry, table, held, owner_row, raw_classify, 1.0);
    const DeviceCells raw_cells = DeviceCellsAt(raw_pieces, raw_classify, table, flags, 0);
    CHECK(raw_cells.slots == std::vector<int>{10, 17});
    CHECK(std::get<0>(SegmentsOf(raw_cells)[3]) == 19);
    CHECK_THROWS_AS(DeviceCellsAt(pieces, classify, table, flags, 2),
                    std::invalid_argument);
    const std::vector<std::uint8_t> short_flags(3, 1);
    CHECK_THROWS_AS(DeviceCellsAt(pieces, classify, table, short_flags, 0),
                    std::logic_error);
  }
}

namespace
{

// One part's device cells' energies by the serving's streamed form (one integrand, its
// cells' slot records): the records, the stops and the stage lines a run's part takes.
void OnePartStreamed(const mfem::ParFiniteElementSpace &fespace,
                     const cutcell::CellIntegrand &q, const cutcell::Permittivity &epsilon,
                     const DeviceCells &cells, double to_joule, std::size_t f,
                     std::vector<ServedRecord> &records)
{
  DeviceCellEnergiesStreamed(
      fespace, std::span<const cutcell::CellIntegrand>(&q, 1), epsilon, cells,
      std::span<const std::vector<std::int64_t>>(&cells.record, 1), to_joule, f, records);
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE DEVICE CELLS' ENERGIES: the hand route's cells by "
          "closed form, the whole mesh as the field's energy, at every rank count",
          "[identificationv2][Serial][Parallel]")
{
  // W5b on tetrahedra of [-1, 6] x [-0.75, 0.75]^2 (edge 0.25 = R / 2): phi = y (order 3),
  // eps = 2, to_joule 3: a served record's cell energy is 3 pi R^2 L (L its pieces'
  // length: k7 2, k0 1, k5 0.5 at part 0; k8 2, k2 2, k6 0.5 at part 1) within 1e-3 at
  // level 3 (ERRATA E1's bar); its numbers are the rule's own (PartitionCellEnergies of the
  // same cells: level 3 times 3, the bar |level 3 - level 2| times 3) bit for bit;
  // cell_device_d only where D-READ (k0, k2); the same at every rank count (1e-12);
  // ConsistentTotalOf takes them. Every piece in one served slot with R = 100: the cell is
  // the mesh, its energy 1/2 phi^T K phi of the solver's form (order 2, phi = x^2 + y z)
  // times 3 (1e-11).
  const MPI_Comm world = Mpi::World();
  const bool root = Mpi::Root(world);
  const HandOver h = CellsHandOver();
  // The hand-over as the broadcast leaves it: the whole on the root, the index elsewhere.
  const RouteHandOver held =
      root ? RouteHandOver(h) : UnpackHandOverIndex(PackHandOverIndex(RouteHandOver(h)));
  const ServedEnergies served = DeviceRouteServed();
  CellClassTable table = root
                             ? CellClassTableOf(h, CellsStations(h), CellsPlan(), served, 2)
                             : CellClassTable{};
  BroadcastCellClassTable(world, table);
  const auto in = DeviceRouteRoot(false);
  const auto geometry = BroadcastOwnerGeometry(world, root ? &in : nullptr, 1.0);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const SegmentGrid classify_grid(geometry.g.segments, geometry.g.R);
  const CellClassifier classify(geometry, classify_grid, table, held, owner_row, 1.0);
  const DevicePieces pieces =
      DevicePiecesOf(geometry, table, held, owner_row, classify, 1.0);
  std::vector<ServedRecord> all = served.records;
  all[0].cell_word = all[2].cell_word = kCellReadWord, all[5].cell_word = "D-ABSENT";
  const std::vector<ServedRecord> mine = root ? all : std::vector<ServedRecord>{};
  const auto flags = RecordsServedOf(world, mine);
  CHECK(flags.size() == all.size());
  auto serial =
      mfem::Mesh::MakeCartesian3D(28, 6, 6, mfem::Element::TETRAHEDRON, 7.0, 1.5, 1.5);
  serial.Transform([](const mfem::Vector &p, mfem::Vector &q)
                   { q = p, q(0) -= 1.0, q(1) -= 0.75, q(2) -= 0.75; });
  const cutcell::Permittivity eps2 = [](int, mfem::DenseMatrix &e)
  {
    e = 0.0;
    for (int i = 0; i < e.Height(); i++)
    {
      e(i, i) = 2.0;
    }
  };
  // The cells' energies of part f on comm (phi = y in order 3: the rule's order 4, as the
  // cut-cell rule's closed forms) and the rule's own numbers.
  const auto device = [&](MPI_Comm comm, std::vector<ServedRecord> recs,
                          const DeviceCells &c, std::size_t f,
                          std::vector<std::array<double, 2>> &rule)
  {
    mfem::ParMesh mesh(comm, serial);
    mfem::H1_FECollection fec(3, 3);
    mfem::ParFiniteElementSpace fespace(&mesh, &fec);
    mfem::ParGridFunction phi(&fespace);
    mfem::FunctionCoefficient y([](const mfem::Vector &p) { return p(1); });
    phi.ProjectCoefficient(y);
    const auto q = cutcell::testing::PotentialDensity(phi);
    rule = cutcell::testing::PartitionCellEnergies(fespace, q, eps2, c.segments, c.radius,
                                                   c.tie_tolerance, c.slots);
    OnePartStreamed(fespace, q, eps2, c, 3.0, f, recs);
    return recs;
  };
  const double pi = std::numbers::pi, R = 0.5;
  const std::array<std::map<std::int64_t, double>, 2> length = {
      {{{7, 2.0}, {0, 1.0}, {5, 0.5}}, {{8, 2.0}, {2, 2.0}, {6, 0.5}}}};
  for (std::size_t f = 0; f < 2; f++)
  {
    const DeviceCells cells = DeviceCellsAt(pieces, classify, table, flags, f);
    std::vector<std::array<double, 2>> rule, rule_self;
    const auto w = device(world, mine, cells, f, rule);
    const auto s = device(MPI_COMM_SELF, all, cells, f, rule_self);
    if (!root)
    {
      CHECK(w.empty());
      continue;
    }
    REQUIRE((w.size() == all.size() && rule.size() == cells.slots.size()));
    for (const auto &[k, L] : length[f])
    {
      INFO("part " << f << " record " << k);
      const identv2::OwnerRecord &o = w[static_cast<std::size_t>(k)].record;
      double l2 = 0.0, l3 = 0.0;
      for (std::size_t i = 0; i < cells.slots.size(); i++)
      {
        if (cells.record[i] == k)
        {
          l2 += rule[i][0], l3 += rule[i][1];
        }
      }
      const double exact = 3.0 * pi * R * R * L;
      fmt::print("W5b device cell part {} record {}: {:.12e} J (closed form {:.12e}), bar "
                 "{:.3e}\n",
                 f, k, o.cell_device, exact, o.cell_bar);
      CHECK(std::abs(o.cell_device / exact - 1.0) <= 1e-3);
      CHECK((o.cell_device == 3.0 * l3 && o.cell_bar == 3.0 * std::abs(l3 - l2)));
      CHECK(std::abs(o.cell_device / s[static_cast<std::size_t>(k)].record.cell_device -
                     1.0) <= 1e-12);
      CHECK(o.cell_device_d == ((k == 0 || k == 2) ? o.cell_device : 0.0));
      CHECK(w[static_cast<std::size_t>(k)].cell_device_evaluated);
    }
    CHECK((w[3].record.cell_device == 0.0 && w[4].record.cell_device == 0.0));
    CHECK((!w[3].cell_device_evaluated && !w[4].cell_device_evaluated));
    if (f == 0)
    {
      std::vector<ServedRecord> d = w;
      const double d0 = d[0].record.cell_device;
      d[0].record.cell_stored = 0.25 * d0;
      V2Totals totals;
      ConsistentTotalOf(0, d, 1.0, totals);
      CHECK(std::abs(totals.consistent_total - (1.0 - 0.75 * d0)) <= 1e-15);
      const double every = d0 + d[5].record.cell_device + d[7].record.cell_device;
      CHECK(std::abs(totals.covered_share / (d0 / every) - 1.0) <= 1e-15);
    }
  }
  // The whole mesh in one served slot of k7 (R = 100): 3 x 1/2 phi^T K phi.
  DeviceCells whole = DeviceCellsAt(pieces, classify, table, flags, 0);
  for (cutcell::Segment &seg : whole.segments)
  {
    seg.slot = 17;
  }
  whole.slots = {17}, whole.record = {7}, whole.radius = 100.0;
  mfem::ParMesh mesh(world, serial);
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ParGridFunction phi(&fespace), Kphi(&fespace);
  mfem::FunctionCoefficient g([](const mfem::Vector &p)
                              { return p(0) * p(0) + p(1) * p(2); });
  phi.ProjectCoefficient(g);
  mfem::ConstantCoefficient two(2.0);
  mfem::ParBilinearForm a(&fespace);
  a.AddDomainIntegrator(new mfem::DiffusionIntegrator(two));
  a.Assemble();
  a.Finalize();
  a.Mult(phi, Kphi);
  double energy = phi * Kphi;  // this rank's elements' sum
  Mpi::GlobalSum(1, &energy, world);
  std::vector<ServedRecord> recs = mine;
  OnePartStreamed(fespace, cutcell::testing::PotentialDensity(phi), eps2, whole, 3.0, 0,
                  recs);
  if (root)
  {
    const double E = 1.5 * energy;
    fmt::print("W5b the whole mesh as one cell: {:.15e} J, 1/2 phi^T K phi {:.15e} J\n",
               recs[7].record.cell_device, E);
    CHECK(std::abs(recs[7].record.cell_device / E - 1.0) <= 1e-11);
  }
  CHECK_THROWS_AS(OnePartStreamed(fespace, cutcell::testing::PotentialDensity(phi), eps2,
                                  whole, 0.0, 0, recs),
                  std::invalid_argument);
  CHECK_THROWS_AS(OnePartStreamed(fespace, cutcell::testing::PotentialDensity(phi), eps2,
                                  whole, 3.0, 1, recs),
                  std::runtime_error);
  // THE PARTS ON ONE GEOMETRY (rulings WR-R33 (2), WR-R34): part 0's cells and their copy
  // with every slot moved up by 100 (an order-kept relabelling) are one geometry; slots
  // negated (the order reversed) or an end point moved by one ulp are not. The rules of
  // part 0's cells formed once and applied to part 0 (phi) and to part 1 (psi, its own
  // records on part 0's cells) set every record BIT FOR BIT as one call a part; a part's
  // records not one a slot refused on every rank.
  const DeviceCells c0 = DeviceCellsAt(pieces, classify, table, flags, 0);
  DeviceCells up = c0, negated = c0, moved = c0, c1 = c0;
  std::set<int> values;
  for (std::size_t k = 0; k < c0.segments.size(); k++)
  {
    values.insert(c0.segments[k].slot);
    up.segments[k].slot += 100, negated.segments[k].slot *= -1;
  }
  for (std::size_t i = 0; i < c0.slots.size(); i++)
  {
    up.slots[i] += 100, negated.slots[i] *= -1;
  }
  moved.segments[0].first[1] = std::nextafter(moved.segments[0].first[1], 10.0);
  REQUIRE(values.size() > 1);
  REQUIRE(!c0.slots.empty());
  CHECK(SameCellGeometry(c0, up));
  CHECK(SameCellGeometry(c0, c0));
  CHECK(!SameCellGeometry(c0, negated));
  CHECK(!SameCellGeometry(c0, moved));
  // A WANTED LIST THAT DIFFERS (review C m6, its M8): the same segments, the first wanted
  // slot another segment's value: not one geometry.
  DeviceCells wanted = c0;
  for (const int v : values)
  {
    wanted.slots[0] = (v != c0.slots[0]) ? v : wanted.slots[0];
  }
  REQUIRE(wanted.slots[0] != c0.slots[0]);
  CHECK(!SameCellGeometry(c0, wanted));
  std::vector<std::int64_t> part1;
  for (std::size_t k = 0; k < all.size(); k++)
  {
    if (all[k].record.field.field == 1)
    {
      part1.push_back(static_cast<std::int64_t>(k));
    }
  }
  REQUIRE(!part1.empty());
  c1.record.clear();
  for (std::size_t i = 0; i < c0.slots.size(); i++)
  {
    c1.record.push_back(part1[i % part1.size()]);
  }
  mfem::ParGridFunction psi(&fespace);
  mfem::FunctionCoefficient tilt([](const mfem::Vector &p) { return p(1) - p(0) * p(2); });
  psi.ProjectCoefficient(tilt);
  const auto q0 = cutcell::testing::PotentialDensity(phi),
             q1 = cutcell::testing::PotentialDensity(psi);
  std::vector<ServedRecord> apart = mine, together = mine;
  identv2::testing::DeviceCellEnergies(fespace, q0, eps2, c0, 3.0, 0, apart);
  identv2::testing::DeviceCellEnergies(fespace, q1, eps2, c1, 3.0, 1, apart);
  const auto rules = identv2::testing::DeviceCellRules(fespace, c0, 0);
  identv2::testing::DeviceCellEnergies(rules, fespace, q0, eps2, c0.record, 3.0, 0,
                                       together);
  identv2::testing::DeviceCellEnergies(rules, fespace, q1, eps2, c1.record, 3.0, 1,
                                       together);
  // The rules of the relabelled copy serve part 0 as its own (the i-th slot to the i-th).
  std::vector<ServedRecord> relabelled = mine;
  identv2::testing::DeviceCellEnergies(identv2::testing::DeviceCellRules(fespace, up, 0),
                                       fespace, q0, eps2, c0.record, 3.0, 0, relabelled);
  for (const std::int64_t k : c0.record)
  {
    const auto j = static_cast<std::size_t>(k);
    CHECK((!root || relabelled[j].record.cell_device == apart[j].record.cell_device));
    CHECK((!root || relabelled[j].record.cell_bar == apart[j].record.cell_bar));
  }
  REQUIRE(apart.size() == together.size());
  std::size_t evaluated = 0;
  for (std::size_t k = 0; k < apart.size(); k++)
  {
    INFO("record " << k);
    CHECK(apart[k].record.cell_device == together[k].record.cell_device);
    CHECK(apart[k].record.cell_bar == together[k].record.cell_bar);
    CHECK(apart[k].record.cell_device_d == together[k].record.cell_device_d);
    CHECK(apart[k].cell_device_evaluated == together[k].cell_device_evaluated);
    evaluated += apart[k].cell_device_evaluated ? 1 : 0;
  }
  std::set<std::int64_t> touched(c0.record.begin(), c0.record.end());
  touched.insert(c1.record.begin(), c1.record.end());
  CHECK(evaluated == (root ? touched.size() : 0));
  // THE RULES NEVER HELD: one streamed build for both parts of the geometry sets the same
  // records bit for bit; a records list short of the integrands refused.
  std::vector<ServedRecord> streamed = mine;
  const std::vector<cutcell::CellIntegrand> q01 = {q0, q1};
  const std::vector<std::vector<std::int64_t>> r01 = {c0.record, c1.record};
  DeviceCellEnergiesStreamed(fespace, q01, eps2, c0, r01, 3.0, 0, streamed);
  REQUIRE(streamed.size() == apart.size());
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  for (std::size_t k = 0; k < apart.size(); k++)
  {
    INFO("record " << k);
    CHECK(bits(streamed[k].record.cell_device) == bits(apart[k].record.cell_device));
    CHECK(bits(streamed[k].record.cell_bar) == bits(apart[k].record.cell_bar));
    CHECK(bits(streamed[k].record.cell_device_d) == bits(apart[k].record.cell_device_d));
    CHECK(streamed[k].cell_device_evaluated == apart[k].cell_device_evaluated);
  }
  CHECK_THROWS_AS(DeviceCellEnergiesStreamed(fespace, q01, eps2, c0,
                                             std::span(r01).first(1), 3.0, 0, streamed),
                  std::invalid_argument);
  const std::vector<std::vector<std::int64_t>> none = {{}};
  CHECK_THROWS_AS(DeviceCellEnergiesStreamed(fespace, std::span(q01).first(1), eps2, c0,
                                             none, 3.0, 0, recs),
                  std::runtime_error);
}

TEST_CASE("IdentificationV2 serving MA'S NUMBERS: the bar at 2 percent and r_bar, the "
          "ungraded, the theta-weighted mean and the largest b_conv, per entry (ruling "
          "WR-R12 QA)",
          "[identificationv2][Serial]")
{
  // THE RECORD as entry.json stores it; null: none; a field missing: refused.
  const auto entry = [](double b_conv, double r)
  {
    return nlohmann::json{{"convergence",
                           {{"eps_conv", 0.01},
                            {"r_bar", 0.8},
                            {"types", {{"MA", {{"b_conv", b_conv}, {"r", r}}}}}}}};
  };
  CHECK(!MaRecordOf(nlohmann::json{{"convergence", nullptr}}).has_value());
  const auto read = MaRecordOf(entry(0.02, 0.8));
  REQUIRE(read.has_value());
  CHECK((read->b_conv == 0.02 && read->r == 0.8 && read->r_bar == 0.8 && read->Within()));
  CHECK(!MaRecordOf(entry(0.0201, 0.5))->Within());
  CHECK(!MaRecordOf(entry(0.01, 0.8000001))->Within());
  nlohmann::json no_r = entry(0.01, 0.5);
  no_r["convergence"]["types"]["MA"].erase("r");
  CHECK_THROWS_AS(MaRecordOf(no_r), std::runtime_error);
  // Four served records at part 0 (a stored model's own, three runs), one raw, one at
  // part 1.
  const auto record =
      [](std::int64_t owner, std::int64_t run, ServedBy by, std::int32_t f, double theta)
  {
    ServedRecord k;
    k.record.owner = owner, k.run = run, k.record.by = by, k.record.field = {f, 0};
    k.record.thin[2] = theta;
    k.record.word = (by == ServedBy::kRaw) ? "NO-MODEL" : "";
    return k;
  };
  const std::vector<ServedRecord> records = {
      record(0, -1, ServedBy::kStoredModel, 0, 2.0),
      record(-1, 3, ServedBy::kSectionOwner, 0, 1.0),
      record(-1, 5, ServedBy::kSectionOwner, 0, 4.0), record(1, -1, ServedBy::kRaw, 0, 8.0),
      record(-1, 3, ServedBy::kSectionOwner, 1, 16.0)};
  ServedEnergies served;
  ServedCover &cover = served.covers.emplace_back();
  cover.placement.owner = 0, cover.placement.taken = 0;
  cover.placement.candidates.emplace_back().placement.build = "3d/a";
  served.runs.resize(2);
  served.runs[0].run = 3, served.runs[0].build = "sections/b";
  served.runs[1].run = 5, served.runs[1].build = "sections/c";
  CHECK(ServedBuildOf(records[0], served) == "3d/a");
  CHECK(ServedBuildOf(records[2], served) == "sections/c");
  CHECK_THROWS_AS(ServedBuildOf(record(-1, 4, ServedBy::kSectionOwner, 0, 1.0), served),
                  std::logic_error);
  std::map<std::string, std::optional<MaRecord>> ma = {
      {"3d/a", std::nullopt},
      {"sections/b", read},
      {"sections/c", MaRecordOf(entry(0.0201, 0.5))}};
  // The ledger: theta_e(k) of record 2 in the MA entry 0 (3 of its 4) and the SA entry 1.
  std::vector<TargetEntry> entries(2);
  entries[0].type = static_cast<int>(InterfaceDielectric::MA);
  entries[1].type = static_cast<int>(InterfaceDielectric::SA);
  CellLedger ledger(ScaleExponent(1.0), ScaleExponent(4.0));
  ledger.AddTerm(0, 2, 0, 3.0), ledger.AddTerm(1, 2, 0, 1.0);
  const MaServed m = MaServedOf(0, records, served, ma, ledger, entries);
  CHECK((m.beyond == 4.0 && m.ungraded == 2.0 && m.graded == 5.0));
  CHECK(m.mean_b_conv == (1.0 * 0.02 + 4.0 * 0.0201) / 5.0);
  CHECK(m.largest_b_conv == 0.0201);
  CHECK((m.beyond_entry == std::vector<double>{3.0, 0.0}));
  // A boxed MA entry's part is read from its box's slot n + e (WR-R31): 0.5 of record 2.
  std::vector<TargetEntry> boxed = entries;
  boxed.push_back(entries[0]);
  boxed[2].boxed = true;
  CellLedger with_box(ScaleExponent(1.0), ScaleExponent(4.0));
  with_box.AddTerm(0, 2, 0, 3.0), with_box.AddTerm(1, 2, 0, 1.0);
  with_box.AddTerm(5, 2, 0, 0.5), with_box.AddTerm(2, 2, 0, 2.0);  // slot 2 not the box's
  CHECK((MaServedOf(0, records, served, ma, with_box, boxed).beyond_entry ==
         std::vector<double>{3.0, 0.0, 0.5}));
  // r beyond r_bar alone puts a record beyond the bar; a build without its reading:
  // refused.
  ma["sections/b"]->r = 0.8000001;
  CHECK(MaServedOf(0, records, served, ma, ledger, entries).beyond == 5.0);
  ma.erase("3d/a");
  CHECK_THROWS_AS(MaServedOf(0, records, served, ma, ledger, entries), std::logic_error);
}

TEST_CASE(
    "IdentificationV2 serving THE STORED ENTRY OF A RECORD: its build's list, key and "
    "name from the index; a record not served none (ruling WR-R47 (2))",
    "[identificationv2][Serial]")
{
  // A stored model's own record, a section run's, a raw record and a record with a word
  // (not served); every key unlike its build's name, so that a name read as a key is seen.
  const auto record =
      [](std::int64_t owner, std::int64_t run, ServedBy by, const std::string &word)
  {
    ServedRecord k;
    k.record.owner = owner, k.run = run, k.record.by = by, k.record.word = word;
    return k;
  };
  const std::vector<ServedRecord> records = {
      record(0, -1, ServedBy::kStoredModel, ""), record(-1, 3, ServedBy::kSectionOwner, ""),
      record(1, -1, ServedBy::kRaw, "NO-MODEL"),
      record(0, -1, ServedBy::kStoredModel, "CONDUCTORS")};
  ServedEnergies served;
  ServedCover &cover = served.covers.emplace_back();
  cover.placement.owner = 0, cover.placement.taken = 0;
  cover.placement.candidates.emplace_back().placement.build = "3d/a";
  served.runs.emplace_back().run = 3;
  served.runs[0].build = "sections/b";
  StoreIndex index;
  index.rows.push_back({"SECTION", "key-b", "", "sections/b", "", "BUILT", true, 7});
  index.rows.push_back({"3D", "key-a", "corner", "3d/a", "", "BUILT", true, 2});
  const std::vector<StoredEntryName> e = StoredEntriesOf(records, served, index);
  REQUIRE(e.size() == records.size());
  CHECK((e[0].list == "Entries3D" && e[0].key == "key-a" && e[0].build == "3d/a"));
  CHECK((e[1].list == "Sections" && e[1].key == "key-b" && e[1].build == "sections/b"));
  const auto none = [](const StoredEntryName &n)
  { return n.list.empty() && n.key.empty() && n.build.empty(); };
  CHECK((none(e[2]) && none(e[3])));
  index.rows.pop_back();  // a served build the index does not list: refused
  CHECK_THROWS_AS(StoredEntriesOf(records, served, index), std::logic_error);
}

TEST_CASE("IdentificationV2 serving A SERVED RECORD WITHOUT A TARGET REGION: cancelling "
          "signed copies enter neither U_T nor the rows; a net area alone does",
          "[identificationv2][Serial]")
{
  // D6 (ruling WR-R17 (2)): one predicate for V2TotalsOf and V2RowsOf. Two unboxed SA
  // entries (raw U_e 10, 20); four served records at part 0: k0 (thin 0.5 in entry 0,
  // served 2), k1 (P4's signed copies of one region: +/- area and energy in both entries,
  // net 0 and 0; served 7), k2 (thin 1.5 in entry 1, served 3), k3 (net area 0.5 in entry
  // 0, its energy copies cancelling; served 4: a region with no thin energy, by its area).
  std::vector<TargetEntry> entries(2);
  entries[0].type = entries[1].type = static_cast<int>(InterfaceDielectric::SA);
  std::vector<ServedRecord> records(4);
  const std::array<double, 4> served = {2.0, 7.0, 3.0, 4.0};
  for (std::size_t k = 0; k < records.size(); k++)
  {
    auto &o = records[k].record;
    o.owner = static_cast<std::int64_t>(k), o.field = {0, 0};
    o.by = (k == 0) ? ServedBy::kStoredModel : ServedBy::kSectionOwner;
    o.served = {served[k], 0.0, 0.0};
  }
  CellLedger ledger(ScaleExponent(1.0), ScaleExponent(4.0));
  ledger.AddTerm(0, 0, -1, 1.0), ledger.AddTerm(0, 0, 0, 0.5);
  for (const std::int32_t e : {0, 1})
  {
    for (const double sign : {1.0, -1.0})
    {
      ledger.AddTerm(e, 1, -1, sign * 0.25), ledger.AddTerm(e, 1, 0, sign * 0.125);
    }
  }
  ledger.AddTerm(1, 2, -1, 1.0), ledger.AddTerm(1, 2, 0, 1.5);
  ledger.AddTerm(0, 3, -1, 0.5), ledger.AddTerm(0, 3, 0, 0.375);
  ledger.AddTerm(0, 3, 0, -0.375);
  REQUIRE(ledger.Labels(0) == std::vector<std::int32_t>{0, 1, 3});
  REQUIRE(ledger.Labels(1) == std::vector<std::int32_t>{1, 2});
  const std::vector<double> raw_entry = {10.0, 20.0};
  const auto raw = RawByType(entries, raw_entry);
  const V2Totals v =
      V2TotalsOf(0, ledger, entries, CellClassTable{}, ServingPlan{}, records, raw);
  // U_T: 30 - 0.5 + 2 - 1.5 + 3 + 4 (k1's 7 not in it); its thin 0; N_T 2.
  CHECK(v.corrected[0] == 37.0);
  CHECK(v.near_edge[0] == 2.0);
  CHECK(records[1].record.thin[0] == 0.0);
  // Its holds (review B m4): k1 none; k3 one at 0 thin energy (by its area); k0, k2 one.
  CHECK((records[0].holds[0] && !records[1].holds[0] && records[2].holds[0] &&
         records[3].holds[0] && records[3].record.thin[0] == 0.0));
  CHECK(v.by_cause[static_cast<std::size_t>(ServedBy::kSectionOwner)][0] == 1.5);
  // The rows: k0 and k3 all entry 0's (k3 by its area), k2 entry 1's; k1 none (before D6
  // the rows stopped on it while U_T gained its 7).
  V2Rows rows;
  REQUIRE_NOTHROW(rows = V2RowsOf(0, ledger, entries, records, v, raw_entry));
  REQUIRE(rows.rows.size() == 2);
  CHECK(rows.rows[0].corrected == 10.0 - 0.5 + 2.0 + 4.0);
  CHECK(rows.rows[1].corrected == 20.0 - 1.5 + 3.0);
  CHECK(rows.residual[0] <= rows.bar[0]);
}

TEST_CASE(
    "IdentificationV2 serving THE CONTACT COUNTS: the section runs refused beyond the "
    "bar, the slivers not refused, the largest passing and the smallest refused "
    "(WR-R27, WR-R32), both checks' margins over the drive (WR-R83)",
    "[identificationv2][Serial]")
{
  const double nan = std::numeric_limits<double>::quiet_NaN(),
               inf = std::numeric_limits<double>::infinity();
  const double B = kRoundOffBar, over = kRoundOffBar * (1.0 + 1.0e-6),
               bound = 4.0e6 * std::numeric_limits<double>::epsilon();
  // Per run (part 0, part 1) its largest departure; a sliver flag; its largest spread.
  const std::vector<std::tuple<double, double, bool, double, double>> planted = {
      {1.0e-3 * B, nan, false, 0.0, nan},  // passing at 0; not read at 1
      {B, 0.3, true, B, over},             // the bar itself passes (beyond it refuses)
      {over, bound, true, bound, 0.0},     // refused at 0 (its sliver not counted there)
      {inf, nan, false, inf, nan}};        // runs not formed: refused, no finite value
  std::vector<ServedRun> runs;
  for (const auto &[d0, d1, sliver, g0, g1] : planted)
  {
    ServedRun &r = runs.emplace_back();
    r.contact = {d0, d1}, r.sliver = sliver, r.spread = {g0, g1};
  }
  runs.emplace_back();  // a run of no section part (no departure at all)
  ContactCounts c0, c1;
  c0.placements = 2.0;  // the 3D share is kept as given
  AddSectionContactCounts(runs, 0, c0);
  AddSectionContactCounts(runs, 1, c1);
  static_assert(std::is_same_v<decltype(c0.sections), double>);
  CHECK((c0.sections == 2.0 && c0.sections_sliver == 1.0 && c0.placements == 2.0));
  CHECK((c0.largest_passing == B && c0.smallest_refused == over));
  CHECK((c1.sections == 1.0 && c1.sections_sliver == 1.0));
  CHECK((c1.largest_passing == bound && c1.smallest_refused == 0.3));
  CHECK((c0.spread_largest_passing == B && c0.spread_smallest_refused == inf));
  CHECK((c1.spread_largest_passing == 0.0 && c1.spread_smallest_refused == over));
  ContactCounts none;
  AddSectionContactCounts(std::vector<ServedRun>(2), 0, none);
  CHECK((none.sections == 0.0 && std::isnan(none.largest_passing) &&
         std::isnan(none.smallest_refused) && std::isnan(none.spread_largest_passing) &&
         std::isnan(none.spread_smallest_refused)));
  // THE PLACES NOT READ (WR-R54): each run's counts summed alike at every part, in double.
  runs[1].unread_runs = 1.0, runs[1].unread_places = 2.0, runs[1].blind_groups = 1.0;
  runs[3].unread_runs = 1.0, runs[3].unread_places = 1.0;
  for (const std::size_t f : {0, 1})
  {
    ContactCounts c;
    AddSectionContactCounts(runs, f, c);
    static_assert(std::is_same_v<decltype(c.unread_section_runs), double>);
    static_assert(std::is_same_v<decltype(c.blind_section_groups), double>);
    CHECK((c.unread_section_runs == 2.0 && c.unread_section_places == 3.0 &&
           c.blind_section_groups == 1.0));
  }
  CHECK((c0.unread_section_runs == 0.0 && none.blind_section_groups == 0.0));
  // THEIR SERVED SHARE per Type (review B m5): runs 1 and 3 hold places not read; a raw
  // record, another part's and a run-less (3D) one are weighed as the rule says.
  std::vector<ServedRecord> records(5);
  const std::array<std::tuple<std::int64_t, int, ServedBy, std::array<double, 3>>, 5> rec =
      {{{1, 0, ServedBy::kSectionOwner, {2.0, 0.0, 1.0}},
        {0, 0, ServedBy::kSectionOwner, {6.0, 0.0, 3.0}},
        {3, 1, ServedBy::kSectionOwner, {5.0, 0.0, 0.0}},
        {-1, 0, ServedBy::kStoredModel, {2.0, 4.0, 0.0}},
        {3, 0, ServedBy::kRaw, {100.0, 100.0, 100.0}}}};
  for (std::size_t k = 0; k < records.size(); k++)
  {
    runs[k].run = static_cast<std::int64_t>(k);
    std::tie(records[k].run, records[k].record.field.field, records[k].record.by,
             records[k].record.served) = rec[k];
  }
  CHECK(UnreadRunsServedShare(runs, records, 0) == std::array<double, 3>{0.2, 0.0, 0.25});
  CHECK(UnreadRunsServedShare(runs, records, 1) == std::array<double, 3>{1.0, 0.0, 0.0});
}

namespace
{

// Two builds' rules bit for bit: the same elements in order, each with its rule order, its
// slots' indices, both levels' points and weights, and its near segments by value (their
// indices are each list's own).
bool SameRules(const cutcell::testing::HeldPartitionCellRules &a,
               const std::vector<cutcell::Segment> &sa,
               const cutcell::testing::HeldPartitionCellRules &b,
               const std::vector<cutcell::Segment> &sb)
{
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  bool same = a.elements.size() == b.elements.size() && a.slots == b.slots;
  for (std::size_t i = 0; same && i < a.elements.size(); i++)
  {
    const auto &x = a.elements[i], &y = b.elements[i];
    same = x.element == y.element && x.order == y.order &&
           x.slots.size() == y.slots.size() && x.near.size() == y.near.size();
    for (std::size_t j = 0; same && j < x.near.size(); j++)
    {
      const cutcell::Segment &s = sa[x.near[j]], &t = sb[y.near[j]];
      same = s.slot == t.slot;
      for (int d = 0; d < 3; d++)
      {
        same = same && bits(s.first[d]) == bits(t.first[d]) &&
               bits(s.direction[d]) == bits(t.direction[d]);
      }
    }
    for (std::size_t j = 0; same && j < x.slots.size(); j++)
    {
      same = x.slots[j].first == y.slots[j].first;
      for (int l = 0; same && l < 2; l++)
      {
        const mfem::IntegrationRule &p = x.slots[j].second.level[l],
                                    &q = y.slots[j].second.level[l];
        same = p.GetNPoints() == q.GetNPoints();
        for (int k = 0; same && k < p.GetNPoints(); k++)
        {
          const mfem::IntegrationPoint &u = p.IntPoint(k), &v = q.IntPoint(k);
          same = bits(u.x) == bits(v.x) && bits(u.y) == bits(v.y) &&
                 bits(u.z) == bits(v.z) && bits(u.weight) == bits(v.weight);
        }
      }
    }
  }
  return same;
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE DEVICE CELLS A RANK'S RULES CAN REACH: the cut "
          "lists are the whole lists' reached pieces and sites, the rules and energies on "
          "them the whole lists' bit for bit, at every rank count",
          "[identificationv2][Serial][Parallel]")
{
  // The hand route (straight, bent, straight with its chain noded every 0.25: fine
  // claim-plane segments, and bent with a gap: an owner's span short of the convex kept
  // node) on tetrahedra of [-1, 6] x [-0.75, 0.75]^2 (edge 0.25 = R / 2) in
  // slabs of x over the ranks: the last rank holds x > 4.5 (beyond the reach of the served
  // pieces of x < 3: its own slots are fewer than the root's), from 3 ranks on also the
  // first slab (its box spans the mesh); the chain runs to x = 12 (bent: up to y = 8), so
  // every rank's cut drops some. A cut piece or site is the whole list's (by value, in
  // order; a site with the whole site's key and adjacent pieces, the gap's too); a part's
  // cut cells with the whole cells' slots, records and scale build the whole cells' rules
  // on every rank (every element, slot, point and weight; the near segments by value) and
  // set every record's cell energies bit for bit; the root's whole cells shared give the
  // same.
  const MPI_Comm world = Mpi::World();
  const bool root = Mpi::Root(world);
  const int size = Mpi::Size(world);
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  const ServedEnergies served = DeviceRouteServed();
  CellClassTable table = root
                             ? CellClassTableOf(h, CellsStations(h), CellsPlan(), served, 2)
                             : CellClassTable{};
  BroadcastCellClassTable(world, table);
  std::vector<ServedRecord> all = served.records;
  all[0].cell_word = all[2].cell_word = kCellReadWord, all[5].cell_word = "D-ABSENT";
  const auto flags = RecordsServedOf(world, root ? all : std::vector<ServedRecord>{});
  auto serial =
      mfem::Mesh::MakeCartesian3D(28, 6, 6, mfem::Element::TETRAHEDRON, 7.0, 1.5, 1.5);
  serial.Transform([](const mfem::Vector &p, mfem::Vector &q)
                   { q = p, q(0) -= 1.0, q(1) -= 0.75, q(2) -= 0.75; });
  std::vector<int> part(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector c(3);
    serial.GetElementCenter(e, c);
    const int slab = std::clamp(static_cast<int>(std::floor((c(0) + 1.0) / 0.25)), 0, 27);
    part[e] = (size == 1)                               ? 0
              : (slab >= 22 || (slab == 0 && size > 2)) ? size - 1
                                                        : slab * (size - 1) / 22;
  }
  mfem::ParMesh mesh(world, serial, part.data());
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ParGridFunction phi(&fespace);
  mfem::FunctionCoefficient xy([](const mfem::Vector &p) { return p(0) * p(0) + p(1); });
  phi.ProjectCoefficient(xy);
  const auto q = cutcell::testing::PotentialDensity(phi);
  const cutcell::Permittivity eps2 = [](int, mfem::DenseMatrix &e)
  {
    e = 0.0;
    for (int i = 0; i < e.Height(); i++)
    {
      e(i, i) = 2.0;
    }
  };
  for (const int form : {0, 1, 2, 3})
  {
    auto in = DeviceRouteRoot(form == 1 || form == 3);
    if (form == 3)
    {
      // A gap: owner 1's span (h 0's) ends at x = 3.5, short of the convex kept node at
      // x = 4, so the site's `in` segment does not reach its point (2 ranks: the last
      // rank's reach holds the node, not the segment).
      in.owners[1].spans[0].t1 = 3.5;
    }
    if (form == 2)
    {
      KeptChain &c = in.chains[0];
      c.x.clear(), c.xi.clear();
      for (int k = 0; k <= 48; k++)
      {
        c.x.push_back({0.25 * k, 0.0, 0.0});
        c.xi.push_back(0.25 * k);
      }
      c.n_metal.assign(48, {0.0, 1.0, 0.0});
    }
    const auto geometry = BroadcastOwnerGeometry(world, root ? &in : nullptr, 1.0);
    const std::vector<std::int64_t> owner_row = {1, 2, 3};
    const SegmentGrid classify_grid(geometry.g.segments, geometry.g.R);
    const CellClassifier classify(geometry, classify_grid, table, held, owner_row, 1.0);
    const DevicePieces whole =
        DevicePiecesOf(geometry, table, held, owner_row, classify, 1.0);
    const DevicePieces cut =
        DevicePiecesOf(geometry, table, held, owner_row, classify, 1.0, &mesh);
    CHECK((whole.cut_for == nullptr && cut.cut_for == &mesh));
    CHECK(cut.pieces.size() < whole.pieces.size());
    const auto same_point = [&](const Point3 &x, const Point3 &y)
    {
      return bits(x[0]) == bits(y[0]) && bits(x[1]) == bits(y[1]) &&
             bits(x[2]) == bits(y[2]);
    };
    std::size_t at = 0;  // the cut pieces: a subsequence of the whole pieces
    for (const DevicePiece &p : whole.pieces)
    {
      const DevicePiece *c = (at < cut.pieces.size()) ? &cut.pieces[at] : nullptr;
      if (c != nullptr && c->segment == p.segment)
      {
        CHECK((same_point(c->first, p.first) && same_point(c->last, p.last) &&
               c->owner == p.owner));
        at++;
      }
    }
    CHECK(at == cut.pieces.size());
    // The cut sites: a subsequence of the whole sites, each with the whole site's key and
    // adjacent pieces (by value; -1 where the whole site has none).
    const auto same_piece =
        [&](const DevicePieces &l, std::int64_t i, const DevicePieces &m, std::int64_t j)
    {
      if (i < 0 || j < 0)
      {
        return i < 0 && j < 0;
      }
      const DevicePiece &a = l.pieces[static_cast<std::size_t>(i)],
                        &b = m.pieces[static_cast<std::size_t>(j)];
      return a.segment == b.segment && a.owner == b.owner && same_point(a.first, b.first) &&
             same_point(a.last, b.last);
    };
    const auto key_of = [](const SampleKey &k)
    {
      return std::tie(k.fixed, k.owner, k.run, k.slot_unit, k.run_unit, k.in_cover, k.wedge,
                      k.clipped);
    };
    double scale = 1.0;  // the segments' ends and the nodes, as the cut's own reach
    for (const OwnerSegment &s : geometry.g.segments)
    {
      for (int d = 0; d < 3; d++)
      {
        scale = std::max({scale, std::abs(s.a[d]), std::abs(s.b[d])});
      }
    }
    for (const KeptChain &chain : geometry.g.chains)
    {
      for (const Point3 &x : chain.x)
      {
        scale = std::max({scale, std::abs(x[0]), std::abs(x[1]), std::abs(x[2])});
      }
    }
    const cutcell::RulesReach reach =
        cutcell::RulesReachOf(mesh, geometry.g.R, geometry.g.delta, scale);
    double beyond = 0.0;  // kept sites whose `in` segment is beyond the reach
    std::size_t site_at = 0;
    for (const DeviceSite &s : whole.sites)
    {
      const DeviceSite *c = (site_at < cut.sites.size()) ? &cut.sites[site_at] : nullptr;
      if (c != nullptr && same_point(c->x, s.x))
      {
        CHECK((key_of(c->key) == key_of(s.key) && same_piece(cut, c->in, whole, s.in) &&
               same_piece(cut, c->out, whole, s.out)));
        if (c->in >= 0)
        {
          const auto piece = static_cast<std::size_t>(c->in);
          const OwnerSegment &g =
              geometry.g.segments[static_cast<std::size_t>(cut.pieces[piece].segment)];
          bool meets = true;
          for (int d = 0; d < 3; d++)
          {
            meets = meets && reach.Meets(d, g.a[d], g.b[d]);
          }
          beyond += meets ? 0.0 : 1.0;
        }
        site_at++;
      }
    }
    CHECK(site_at == cut.sites.size());
    Mpi::GlobalSum(1, &beyond, world);
    CHECK((form != 3 || size != 2 || beyond > 0.0));  // the gap is met at 2 ranks
    for (std::size_t f = 0; f < 2; f++)
    {
      const DeviceCells w = DeviceCellsAt(whole, classify, table, flags, f);
      DeviceCells c = DeviceCellsAt(cut, classify, table, flags, f);
      CHECK(c.segments.size() < w.segments.size());
      c.slots = w.slots, c.record = w.record, c.scale = cutcell::SegmentsScale(w.segments);
      DeviceCells shared = root ? w : DeviceCellsAt(cut, classify, table, flags, f);
      ShareDeviceCellSlots(world, shared);
      CHECK((shared.slots == w.slots && shared.record == w.record));
      CHECK((bits(shared.scale[0]) == bits(c.scale[0]) &&
             bits(shared.scale[1]) == bits(c.scale[1]) &&
             bits(shared.scale[2]) == bits(c.scale[2])));
      const auto rules_w = identv2::testing::DeviceCellRules(fespace, w, f);
      const auto rules_c = identv2::testing::DeviceCellRules(fespace, c, f);
      const auto rules_s = identv2::testing::DeviceCellRules(fespace, shared, f);
      double built = static_cast<double>(rules_w.elements.size());
      Mpi::GlobalSum(1, &built, world);
      // Some rank's elements own a served slot (a rank may own none; the gap form's records
      // serve none: its cut sites are what it checks).
      CHECK((form == 3 || built > 0.0));
      CHECK(SameRules(rules_w, w.segments, rules_c, c.segments));
      CHECK(SameRules(rules_w, w.segments, rules_s, shared.segments));
      std::vector<ServedRecord> e_w = root ? all : std::vector<ServedRecord>{}, e_s = e_w;
      identv2::testing::DeviceCellEnergies(rules_w, fespace, q, eps2, w.record, 3.0, f,
                                           e_w);
      identv2::testing::DeviceCellEnergies(rules_s, fespace, q, eps2, shared.record, 3.0, f,
                                           e_s);
      for (std::size_t k = 0; k < e_w.size(); k++)
      {
        const auto &a = e_w[k].record, &b = e_s[k].record;
        CHECK((bits(a.cell_device) == bits(b.cell_device) &&
               bits(a.cell_bar) == bits(b.cell_bar) &&
               bits(a.cell_device_d) == bits(b.cell_device_d) &&
               e_w[k].cell_device_evaluated == e_s[k].cell_device_evaluated));
      }
      if (form > 0 || f > 0)
      {
        continue;
      }
      // A stop on one rank told on every rank: cells cut for another mesh (the root's whole
      // where shared), a rank's slot not among the root's, the build refused on the root
      // (the serving's streamed form of the part).
      mfem::ParMesh other(world, serial);
      mfem::ParFiniteElementSpace elsewhere(&other, &fec);
      std::vector<ServedRecord> e_x = root ? all : std::vector<ServedRecord>{};
      CHECK_THROWS_AS(OnePartStreamed(elsewhere, q, eps2, c, 3.0, 0, e_x),
                      std::runtime_error);
      DeviceCells refused = c;
      refused.radius = root ? -1.0 : refused.radius;
      CHECK_THROWS_AS(OnePartStreamed(fespace, q, eps2, refused, 3.0, 0, e_x),
                      std::runtime_error);
      if (size > 1)
      {
        CHECK_THROWS_AS(OnePartStreamed(elsewhere, q, eps2, shared, 3.0, 0, e_x),
                        std::runtime_error);
        DeviceCells lost = root ? w : DeviceCellsAt(cut, classify, table, flags, 0);
        if (!root)
        {
          lost.slots.push_back(1 << 30);  // above every slot of the root's
        }
        CHECK_THROWS_AS(ShareDeviceCellSlots(world, lost), std::runtime_error);
      }
    }
  }
}

TEST_CASE("IdentificationV2 serving THE ROOT'S CELLS DECIDE A REBUILD: two fields whose "
          "whole cells differ only beyond the last rank's reach are rebuilt on every rank, "
          "their energies the whole cells' bit for bit",
          "[identificationv2][Serial][Parallel]")
{
  // Tetrahedra of [-1, 6] x [-0.75, 0.75]^2 in slabs of x in order over the ranks (the last
  // rank holds x > 2.5 at 2 ranks, x > 5.125 at 8). Field F's whole cells: the slots 2F and
  // 2F + 1 on two segments in x > 5.2 (the last rank's at every rank count), and slot 2F on
  // the line y = 0.25, z = 0 from x = -0.5 to 1, as one segment at field 0 and two at field
  // 1 (the same points: other cells, beyond the last rank's reach). The root forms the
  // whole cells, every other rank the whole cells' segments that meet its rules' reach: the
  // last rank's two fields are the same cells, the root's are not. The root decides: every
  // rank builds twice, and every record's energies are the whole cells' on every rank.
  const MPI_Comm world = Mpi::World();
  const bool root = Mpi::Root(world);
  const int size = Mpi::Size(world), rank = Mpi::Rank(world);
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  auto serial =
      mfem::Mesh::MakeCartesian3D(28, 6, 6, mfem::Element::TETRAHEDRON, 7.0, 1.5, 1.5);
  serial.Transform([](const mfem::Vector &p, mfem::Vector &q)
                   { q = p, q(0) -= 1.0, q(1) -= 0.75, q(2) -= 0.75; });
  std::vector<int> part(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector c(3);
    serial.GetElementCenter(e, c);
    part[e] =
        std::clamp(static_cast<int>(std::floor((c(0) + 1.0) / 7.0 * size)), 0, size - 1);
  }
  mfem::ParMesh mesh(world, serial, part.data());
  mfem::ND_FECollection fec(1, 3);
  mfem::ParFiniteElementSpace nd(&mesh, &fec);
  std::vector<std::unique_ptr<mfem::ParGridFunction>> E;
  std::vector<MaxwellSolvedField> fields;
  for (int F = 0; F < 2; F++)
  {
    for (const double p : {0.5, -0.25})
    {
      auto &g = E.emplace_back(std::make_unique<mfem::ParGridFunction>(&nd));
      mfem::VectorFunctionCoefficient c(3,
                                        [F, p](const mfem::Vector &x, mfem::Vector &v)
                                        {
                                          v.SetSize(3);
                                          v(0) = (1.0 + F) * x(1) * x(2) - p;
                                          v(1) = x(0) * x(0) + 0.5 * F * p;
                                          v(2) = (p - 0.25 * F) * x(1);
                                        });
      g->ProjectCoefficient(c);
    }
    fields.push_back({E[2 * F].get(), E[2 * F + 1].get(), 1.0, {}});
  }
  const cutcell::Permittivity eps = [](int, mfem::DenseMatrix &e)
  {
    e.SetSize(3);
    e = 0.0;
    e(0, 0) = 2.0, e(1, 1) = 3.0, e(2, 2) = 5.0;
  };
  std::vector<DeviceCells> whole(2);
  for (int F = 0; F < 2; F++)
  {
    DeviceCells &w = whole[F];
    w.segments = {{2 * F, {5.25, 0.25, 0.125}, {0.5, 0.0, 0.0}},
                  {2 * F + 1, {5.5, -0.375, -0.25}, {0.0, 0.0, 0.5}},
                  {2 * F, {-0.5, 0.25, 0.0}, {1.5, 0.0, 0.0}}};
    w.slots = {2 * F, 2 * F + 1}, w.record = {2 * F, 2 * F + 1};
    w.radius = 0.3, w.tie_tolerance = 1e-12;
  }
  whole[1].segments[2].direction[0] = 0.75;
  whole[1].segments.push_back({2, {0.25, 0.25, 0.0}, {0.75, 0.0, 0.0}});
  const auto cells_on_rank = [&](std::size_t F)
  {
    DeviceCells c = whole.at(F);
    double scale = 1.0;
    for (const cutcell::Segment &s : c.segments)
    {
      for (int d = 0; d < 3; d++)
      {
        scale =
            std::max({scale, std::abs(s.first[d]), std::abs(s.first[d] + s.direction[d])});
      }
    }
    const auto reach = cutcell::RulesReachOf(mesh, c.radius, c.tie_tolerance, scale);
    const auto beyond = [&](const cutcell::Segment &s)
    {
      bool meets = true;
      for (int d = 0; d < 3; d++)
      {
        meets = meets && reach.Meets(d, s.first[d], s.first[d] + s.direction[d]);
      }
      return !meets;
    };
    if (!root)
    {
      std::erase_if(c.segments, beyond);
      c.slots.clear(), c.record.clear(), c.cut_for = &mesh;
      for (const int slot : whole.at(F).slots)
      {
        if (std::any_of(c.segments.begin(), c.segments.end(),
                        [slot](const cutcell::Segment &s) { return s.slot == slot; }))
        {
          c.slots.push_back(slot), c.record.push_back(slot);
        }
      }
    }
    return c;
  };
  // The split the root decides: the last rank's own two fields are the same cells.
  std::array<DeviceCells, 2> own = {cells_on_rank(0), cells_on_rank(1)};
  ShareDeviceCellSlots(world, own[0]);
  ShareDeviceCellSlots(world, own[1]);
  const bool own_same = SameCellGeometry(own[0], own[1]);
  CHECK((rank != 0 || !own_same));
  CHECK((size == 1 || rank != size - 1 || own_same));
  std::vector<ServedRecord> mine;
  for (int k = 0; root && k < 4; k++)
  {
    ServedRecord &r = mine.emplace_back();
    r.record.field.field = k / 2;
    r.cell_word = (k == 1) ? "D-ABSENT" : kCellReadWord;
  }
  std::vector<ServedRecord> of_whole = mine, of_cut = mine;
  const auto whole_of = [&whole](std::size_t F) { return whole.at(F); };
  const MaxwellDeviceCellCounts n_whole =
      MaxwellDeviceCellEnergies(world, fields, whole_of, eps, 3.0, of_whole);
  const MaxwellDeviceCellCounts n_cut =
      MaxwellDeviceCellEnergies(world, fields, cells_on_rank, eps, 3.0, of_cut);
  long long builds[4] = {static_cast<long long>(n_whole.rule_builds),
                         static_cast<long long>(n_cut.rule_builds),
                         -static_cast<long long>(n_whole.rule_builds),
                         -static_cast<long long>(n_cut.rule_builds)};
  Mpi::GlobalMin(4, builds, world);
  CHECK((builds[0] == 2 && builds[1] == 2 && builds[2] == -2 && builds[3] == -2));
  for (std::size_t k = 0; k < mine.size(); k++)
  {
    INFO("record " << k);
    const auto &a = of_whole[k].record, &b = of_cut[k].record;
    CHECK((of_whole[k].cell_device_evaluated && of_cut[k].cell_device_evaluated));
    CHECK(a.cell_device > 0.0);
    CHECK((bits(b.cell_device) == bits(a.cell_device) &&
           bits(b.cell_bar) == bits(a.cell_bar) &&
           bits(b.cell_device_d) == bits(a.cell_device_d)));
  }
}

TEST_CASE(
    "IdentificationV2 serving THE RUN HOLDING A FOOT BY CELLS: a list's cells give the "
    "walk's run for every foot",
    "[identificationv2][Serial]")
{
  // 1,200 lists on open and closed chains (one or two runs; tiling runs; shuffled runs;
  // runs of many cells; empty and reversed spans; spans across a closed chain's start; a
  // bound not finite or beyond four lengths): First(s) == Walk(s) at random feet, at every
  // bound and its neighbours one ulp away and one length away, and at 0, L, +-4 L, the
  // infinities and NaN. A fixed sequence (no library generator: the same lists on every
  // platform).
  std::uint64_t state = 20261229;
  const auto U = [&state]()
  {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  const double inf = std::numeric_limits<double>::infinity();
  long asked = 0, differ = 0, celled = 0, held = 0;
  for (int trial = 0; trial < 1200; trial++)
  {
    const bool closed_chain = (trial % 2) == 0;
    const double L = (trial % 7 == 0) ? 1.0 : 10.0 + 1e4 * U();
    const int kind = trial % 12;
    const std::size_t n = (kind == 0)   ? 1
                          : (kind == 1) ? 2
                                        : 48 + static_cast<std::size_t>(1500 * U() * U());
    std::vector<double> lo(n), hi(n);
    std::vector<std::uint8_t> cl(n);
    double at = (kind == 9) ? -0.3 * L : 0.0;
    const double step = L / static_cast<double>(n);
    for (std::size_t p = 0; p < n; p++)
    {
      if (kind == 2)
      {
        lo[p] = at, hi[p] = at + step, at = hi[p];
      }
      else if (kind == 3 || kind == 9)
      {
        lo[p] = at, hi[p] = at + step * (0.2 + 1.6 * U()), at = hi[p];
      }
      else if (kind == 4)
      {
        lo[p] = L * U(), hi[p] = lo[p] + 5.0 * step * U();
      }
      else if (kind == 5)
      {
        lo[p] = L * U(), hi[p] = lo[p] + ((p % 3 == 0) ? 0.0 : (p % 3 == 1) ? -step : step);
      }
      else if (kind == 6)
      {
        lo[p] = L * U();
        hi[p] = lo[p] + ((p % 97 == 0) ? L : (p % 31 == 0) ? 0.7 * L : step);
      }
      else if (kind == 7)
      {
        lo[p] = L * (0.9 + 0.1 * U()), hi[p] = lo[p] + 0.3 * L * U();
      }
      else if (kind == 8)
      {
        lo[p] = L * U();
        hi[p] = (p == n / 2) ? ((trial % 24 < 12) ? inf : 9.0 * L) : lo[p] + step;
      }
      else
      {
        lo[p] = at + step * U(), hi[p] = lo[p] + 0.3 * step * U(), at += step;
      }
      cl[p] = (U() < 0.5) ? 1 : 0;
    }
    if (kind == 3 || kind == 10)
    {
      for (std::size_t p = n; p > 1; p--)
      {
        const auto q = static_cast<std::size_t>(U() * static_cast<double>(p));
        std::swap(lo[p - 1], lo[q]), std::swap(hi[p - 1], hi[q]),
            std::swap(cl[p - 1], cl[q]);
      }
    }
    const RunCells cells(lo, hi, cl, closed_chain, L);
    celled += cells.Walked() ? 0 : 1;
    std::vector<double> feet;
    for (int k = 0; k < 200; k++)
    {
      feet.push_back(L * (-0.2 + 1.4 * U()));
    }
    for (std::size_t p = 0; p < n; p += std::max<std::size_t>(1, n / 30))
    {
      for (const double b : {lo[p], hi[p]})
      {
        for (const double x :
             {b, std::nextafter(b, -inf), std::nextafter(b, inf), b + L, b - L,
              std::nextafter(b + L, inf), std::nextafter(b - L, -inf)})
        {
          feet.push_back(x);
        }
      }
    }
    for (const double x : {0.0, L, -L, 2 * L, 3.99 * L, 4.01 * L, -4.01 * L,
                           std::nextafter(L, 0.0), std::nextafter(0.0, -1.0), inf, -inf,
                           std::numeric_limits<double>::quiet_NaN(), 1e300, -1e300})
    {
      feet.push_back(x);
    }
    for (const double s : feet)
    {
      const auto a = cells.Walk(s), b = cells.First(s);
      asked++, held += (a >= 0) ? 1 : 0, differ += (a != b) ? 1 : 0;
    }
  }
  CAPTURE(asked, held, celled);
  CHECK(differ == 0);
  CHECK((asked > 500000 && held > 200000 && celled > 600));  // the cells were asked
  CHECK_THROWS_AS(RunCells({0.0}, {1.0, 2.0}, {0}, false, 1.0), std::logic_error);
}

TEST_CASE("IdentificationV2 serving THE RUN HOLDING A FOOT BY CELLS: on a closed chain the "
          "cell beyond each end of a run holds the feet the fold carries across that end",
          "[identificationv2][Serial]")
{
  // Runs whose bounds lie whole lengths off the chain (lo = q w + j L, |j| <= 3, w the
  // cells' width) and feet at each bound, one ulp off it and a length off it: the fold of
  // s - lo, rounded at the scale of j L, holds a foot whose own folded place lies in the
  // cell before the run's first cell. The cells reach it by the cell beyond each end alone
  // (a cell is at least 2^-24 of the length): First(s) == Walk(s) for every foot, such feet
  // are met, and none lies further than one cell off its run's cells.
  long asked = 0, differ = 0, beyond = 0, farther = 0;
  for (const double L : {1.0, 3.0, 7.25, 1234.5, 1e5 / 3.0})
  {
    for (const std::size_t n : {std::size_t{48}, std::size_t{97}, std::size_t{256}})
    {
      const double w = L / static_cast<double>(n);  // n placed runs: n cells
      const auto cell = [&](double x)
      {
        const double c = std::floor(x / w);
        return (c >= static_cast<double>(n)) ? n - 1
                                             : static_cast<std::size_t>(std::max(c, 0.0));
      };
      for (int j = -3; j <= 2; j++)  // every bound within four lengths
      {
        std::vector<double> lo(n), hi(n);
        std::vector<std::uint8_t> cl(n);
        for (std::size_t p = 0; p < n; p++)
        {
          const std::size_t q = (p * 37 + static_cast<std::size_t>(j + 3)) % n;
          lo[p] = static_cast<double>(q) * w + static_cast<double>(j) * L;
          hi[p] = lo[p] + w * (0.5 + static_cast<double>(p % 3));
          cl[p] = (p % 2 == 0) ? 1 : 0;
        }
        const RunCells cells(lo, hi, cl, true, L);
        REQUIRE_FALSE(cells.Walked());
        for (std::size_t p = 0; p < n; p++)
        {
          const double f = NonNegativeRemainder(lo[p], L),
                       g = NonNegativeRemainder(hi[p], L);
          for (const double s :
               {f, std::nextafter(f, -L), std::nextafter(f, 2 * L), f + L, g,
                std::nextafter(g, -L), std::nextafter(g, 2 * L), g - L, lo[p], hi[p],
                std::nextafter(lo[p], -4 * L), std::nextafter(hi[p], 4 * L)})
          {
            const auto a = cells.Walk(s);
            asked++, differ += (a != cells.First(s)) ? 1 : 0;
            if (a < 0)
            {
              continue;
            }
            const auto r = static_cast<std::size_t>(a);
            const double start = NonNegativeRemainder(lo[r], L);
            const std::size_t first = cell(start), at = cell(NonNegativeRemainder(s, L));
            const auto last =
                static_cast<std::size_t>(std::floor((start + (hi[r] - lo[r])) / w));
            const std::size_t from_first = (at + n - first) % n, own = last - first;
            if (from_first > own)  // outside the cells the run's span touches
            {
              beyond++;
              farther += (from_first != n - 1 && from_first != own + 1) ? 1 : 0;
            }
          }
        }
      }
    }
  }
  CAPTURE(asked, beyond);
  CHECK(differ == 0);
  CHECK(beyond > 0);    // the feet the cell beyond an end alone holds
  CHECK(farther == 0);  // the fold's rounding is below one cell
}

TEST_CASE(
    "IdentificationV2 serving THE RUN HOLDING A FOOT BY CELLS: a classifier's long lists "
    "key the walk's run",
    "[identificationv2][Serial]")
{
  // The hand route's chain (straight along x: a foot's s is its x) with the home's [0, 2]
  // cut into 70 tiles with gaps and 12 extra runs of their own stretches mixed in by run
  // number; h 0's [2, 4] cut into 64 tiles listed shuffled with 12 extra runs among them,
  // and its list led by 6 runs of another chain over the whole [2, 4]; h 1 keeps 3 runs (a
  // walked list). At every midpoint between two bounds the key's run is the first of the
  // list, in its order, on the foot's chain holding the foot: the oracle reads the
  // hand-over.
  const auto in = CellsRoot();
  const auto geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  const SegmentGrid grid(geometry.g.segments, geometry.g.R);
  std::uint64_t state = 20261230;
  const auto U = [&state]()
  {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state >> 11) / 9007199254740992.0;
  };
  HandOver h;
  h.owners.resize(3);
  HandedStations hs;
  const auto add =
      [&](std::uint8_t kind, std::int32_t stretch, double a, double b, int chain)
  {
    StationRun &run = h.runs.emplace_back();
    run.claim_kind = kind, run.stretch = stretch, run.s_lo = a, run.s_hi = b;
    run.answer.reason = LookupReason::kServed;
    hs.stations.claim_kind.push_back(kind), hs.stations.stretch.push_back(stretch);
    hs.stations.s_lo.push_back(a), hs.stations.s_hi.push_back(b), hs.chain.push_back(chain);
    return static_cast<std::int64_t>(h.runs.size() - 1);
  };
  std::vector<double> bounds;
  std::vector<std::int64_t> h0;
  for (int p = 0, extra = 0; p < 70; p++)  // the home: tiles of stretches of ten, gaps
  {
    const double a = 2.0 * p / 70.0, b = a + (2.0 / 70.0) * (0.6 + 0.4 * U());
    add(0, 100 + p / 10, a, b, 0), bounds.push_back(a), bounds.push_back(b);
    if (p % 6 == 3 && extra++ < 12)
    {
      const double c = 2.0 * U(), d = c + 0.1 * U();
      add(0, 200 + p, c, d, 0), bounds.push_back(c), bounds.push_back(d);
    }
  }
  for (int i = 0; i < 6; i++)
  {
    h0.push_back(add(1, 400 + i, 2.0, 4.0, 1));  // another chain: never this foot's run
  }
  std::vector<std::int64_t> tiles;
  for (int p = 0; p < 64; p++)
  {
    const double a = 2.0 + 2.0 * p / 64.0, b = a + (2.0 / 64.0) * (0.6 + 0.4 * U());
    tiles.push_back(add(1, 300 + p / 8, a, b, 0)), bounds.push_back(a), bounds.push_back(b);
  }
  for (int i = 0; i < 12; i++)
  {
    const double c = 2.0 + 2.0 * U(), d = c + 0.1 * U();
    tiles.push_back(add(1, 500 + i, c, d, 0)), bounds.push_back(c), bounds.push_back(d);
  }
  for (std::size_t p = tiles.size(); p > 1; p--)
  {
    std::swap(tiles[p - 1], tiles[static_cast<std::size_t>(U() * static_cast<double>(p))]);
  }
  h0.insert(h0.end(), tiles.begin(), tiles.end());
  std::vector<std::int64_t> h1;
  for (int p = 0; p < 3; p++)
  {
    const double a = 4.0 + 0.6 * p, b = a + 0.5;
    h1.push_back(add(1, 600, a, b, 0)), bounds.push_back(a), bounds.push_back(b);
  }
  h.owner_runs = h0;
  h.owner_runs.insert(h.owner_runs.end(), h1.begin(), h1.end());
  h.owner_runs_off = {0, static_cast<std::int64_t>(h0.size()),
                      static_cast<std::int64_t>(h0.size() + h1.size()),
                      static_cast<std::int64_t>(h0.size() + h1.size())};
  ServingPlan plan;
  plan.owner_by.assign(3, ServedBy::kSectionNotBuilt), plan.owner_word.assign(3, "");
  const CellClassTable t = CellClassTableOf(h, hs, plan, ServedEnergies{}, 1);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const RouteHandOver handed(h);
  const CellClassifier classify(geometry, grid, t, handed, owner_row, 1.0);
  const auto oracle = [&](std::span<const std::int64_t> list, double s)
  {
    for (const std::int64_t r : list)
    {
      const StationRun &run = h.runs[static_cast<std::size_t>(r)];
      if (t.run_chain[static_cast<std::size_t>(r)] == 0 && run.s_lo <= s && s < run.s_hi)
      {
        return r;
      }
    }
    return std::int64_t{-1};
  };
  std::vector<std::int64_t> home;
  for (std::size_t r = 0; r < h.runs.size(); r++)
  {
    (h.runs[r].claim_kind == 0) ? home.push_back(static_cast<std::int64_t>(r)) : void();
  }
  std::sort(bounds.begin(), bounds.end());
  long checked = 0, wrong = 0, held = 0;
  for (std::size_t i = 0; i + 1 < bounds.size(); i++)
  {
    const double x = 0.5 * (bounds[i] + bounds[i + 1]);
    if (!(bounds[i + 1] - bounds[i] > 1e-6) || x < 0.01 || x > 5.99 ||
        std::abs(x - 2.0) < 1e-3 || std::abs(x - 4.0) < 1e-3)
    {
      continue;
    }
    const Point3 p = {x, 0.1, 0.0};
    const PointOwner po = OwnerOfPoint(geometry.g, grid, p);
    const SampleKey key = classify.Key(SampleLabelOf(geometry, po.owner), p);
    const std::int64_t want = oracle((x < 2.0)   ? std::span<const std::int64_t>(home)
                                     : (x < 4.0) ? std::span<const std::int64_t>(h0)
                                                 : std::span<const std::int64_t>(h1),
                                     x);
    checked++, held += (want >= 0) ? 1 : 0, wrong += (key.run != want) ? 1 : 0;
  }
  CAPTURE(checked, held);
  CHECK(wrong == 0);
  CHECK((checked > 250 && held > 120 && home.size() >= kRunCellsLeast &&
         h0.size() >= kRunCellsLeast && h1.size() < kRunCellsLeast));
}

namespace
{

// A field's class table in the copy form (the Maxwell serving's before its batch kept one
// table): CellClassTableOf over a list of that field's records alone, each its part 0, its
// record indices mapped back to the whole list's.
CellClassTable CopiedFieldTable(const HandOver &h, const HandedStations &hs,
                                const ServingPlan &plan, const ServedEnergies &whole,
                                std::int32_t F)
{
  ServedEnergies one;
  one.runs = whole.runs, one.covers = whole.covers;
  std::vector<std::int64_t> index;
  for (std::size_t k = 0; k < whole.records.size(); k++)
  {
    if (whole.records[k].record.field.field == F)
    {
      one.records.push_back(whole.records[k]);
      one.records.back().record.field.field = 0;
      index.push_back(static_cast<std::int64_t>(k));
    }
  }
  CellClassTable t = CellClassTableOf(h, hs, plan, one, 1);
  for (auto *v : {&t.owner_record, &t.run_record})
  {
    for (auto &k : *v)
    {
      k = (k >= 0) ? index.at(static_cast<std::size_t>(k)) : k;
    }
  }
  return t;
}

bool SameClassTable(const CellClassTable &a, const CellClassTable &b, bool words)
{
  bool covers = a.covers.size() == b.covers.size();
  for (std::size_t i = 0; covers && i < a.covers.size(); i++)
  {
    covers = a.covers[i].spans == b.covers[i].spans &&
             a.covers[i].span_unit == b.covers[i].span_unit &&
             a.covers[i].placement.owner == b.covers[i].placement.owner;
  }
  return covers && a.parts == b.parts && a.owner_by == b.owner_by &&
         a.owner_record_by == b.owner_record_by && a.owner_record == b.owner_record &&
         a.owner_cover == b.owner_cover && a.run_record == b.run_record &&
         a.run_raw_off == b.run_raw_off && a.run_end_off == b.run_end_off &&
         a.run_chain == b.run_chain && a.run_closed == b.run_closed &&
         a.run_served == b.run_served && (!words || a.run_word == b.run_word) &&
         a.run_raw == b.run_raw && a.run_end == b.run_end && a.run_s == b.run_s;
}

std::string TableDefectText(const std::function<void()> &make)
{
  try
  {
    make();
  }
  catch (const std::logic_error &e)
  {
    return e.what();
  }
  return "";
}

}  // namespace

TEST_CASE(
    "IdentificationV2 serving THE BATCH'S ONE CLASS TABLE: a field's record columns set "
    "on the table of the field before are that field's table",
    "[identificationv2][Serial][Parallel]")
{
  // The hand route's records at two fields, a served run's ends and h 0's cover: the table
  // formed in place for field 1, then set to fields 0 and 1, equals at each step the copy
  // form's table of that field in every member; on every rank, after the whole table's
  // broadcast and then the record columns' alone, every member is the copy form's; a
  // record's defect (a record twice at a field) has the copy form's text.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  const HandOver h = CellsHandOver();
  const HandedStations hs = CellsStations(h);
  const ServingPlan plan = CellsPlan();
  ServedEnergies served = CellsServed();
  ServedRun &r0 = served.runs.emplace_back();
  r0.run = 0, r0.owner = -1, r0.by = ServedBy::kSectionOwner, r0.ends = {0.0, 0.5, 1.0};
  r0.raw_intervals = {{0.25, 0.5}};
  const CellClassTable f0 = CopiedFieldTable(h, hs, plan, served, 0),
                       f1 = CopiedFieldTable(h, hs, plan, served, 1);
  CHECK(!SameClassTable(f0, f1, true));  // the two fields' tables differ
  CellClassTable kept = CellClassTableOfField(h, hs, plan, served, 1);
  CHECK(SameClassTable(kept, f1, true));
  SetCellClassTableField(plan, served, 0, kept);
  CHECK(SameClassTable(kept, f0, true));
  SetCellClassTableField(plan, served, 1, kept);
  CHECK(SameClassTable(kept, f1, true));
  // On every rank: the whole table broadcast at field 0, then field 1's columns alone.
  CellClassTable mine =
      root ? CellClassTableOfField(h, hs, plan, served, 0) : CellClassTable{};
  BroadcastCellClassTable(world, mine);
  CHECK(SameClassTable(mine, f0, root));  // the runs' words stay on the root
  root ? SetCellClassTableField(plan, served, 1, mine) : void();
  BroadcastCellClassRecords(world, mine);
  CHECK(SameClassTable(mine, f1, root));
  // A defect: owner 0's record at field 1 twice.
  ServedEnergies twice = served;
  twice.records.push_back(twice.records[1]);
  const std::string copied =
      TableDefectText([&] { CopiedFieldTable(h, hs, plan, twice, 1); });
  CHECK(copied.find("records 0 and 5 of one owner at part 0") != std::string::npos);
  CHECK(TableDefectText([&] { CellClassTableOfField(h, hs, plan, twice, 1); }) == copied);
  CellClassTable set = CellClassTableOfField(h, hs, plan, served, 0);
  CHECK(TableDefectText([&] { SetCellClassTableField(plan, twice, 1, set); }) == copied);
  CellClassTable empty;
  CHECK_THROWS_AS(SetCellClassTableField(plan, served, 0, empty), std::logic_error);
}

TEST_CASE(
    "IdentificationV2 serving THE LEDGERS' KEYS AND TERMS KEPT: a call that reads them "
    "books the ledgers and the image counts of a call that forms them",
    "[identificationv2][Serial]")
{
  // The hand route's cut on one rank, its class table at two parts. A density that counts a
  // sample accepted by its image (outside by design where x < 1; unconverged where x > 5).
  // Kept keys: a second call keys nothing and books the first's ledgers. Kept terms: a call
  // forms a part's terms and counts; with the rank's counts put back (as the key's pass
  // does), a call reading them evaluates no density, adds the counts back, and books the
  // ledgers and leaves the counts of a call that forms them. Misuses stop.
  const auto in = CellsRoot();
  const auto entries = CellsEntries();
  SurfaceCells cells;
  cells.geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  cells.entries = entries;
  for (const auto &t : CellsElements())
  {
    cells.boundary_elements.push_back(t.boundary_element);
  }
  cells.result = RunOwnerCells(MPI_COMM_SELF, entries, CellsElements(), cells.geometry,
                               MfemPieceRules(2), {}, nullptr, &in);
  const HandOver h = CellsHandOver();
  const CellClassTable t =
      CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2);
  const CellClassTable t2 = t;  // another table object of the same members
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const SegmentGrid grid(cells.geometry.g.segments, cells.geometry.g.R);
  const RouteHandOver held(h);
  const CellClassifier classify(cells.geometry, grid, t, held, owner_row, 1.0);
  const CellClassifier other(cells.geometry, grid, t2, held, owner_row, 1.0);
  long evaluated = 0;
  const SurfaceDensity density = [&](std::int32_t, std::size_t f, int, const Point3 &x)
  {
    evaluated++;
    (x[0] < 1.0)   ? CountSampleAcceptedByImage(mfem::InverseElementTransformation::Outside)
    : (x[0] > 5.0) ? CountSampleAcceptedByImage(mfem::InverseElementTransformation::Unknown)
                   : void();
    return (1.0 + double(f)) * (1.0 + x[0] + 2.0 * x[1] * x[1]);
  };
  const auto rows = [](const std::vector<CellLedger> &l)
  {
    std::vector<std::array<std::int64_t, 9>> out;
    for (const CellLedger &x : l)
    {
      const auto r = x.Rows();
      out.insert(out.end(), r.begin(), r.end());
    }
    return out;
  };
  const auto counts = []
  {
    return std::array<std::int64_t, 2>{SamplesOutsideByDesignOnRank(),
                                       SamplesUnconvergedOnRank()};
  };
  const auto c0 = counts();
  const auto plain = rows(ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density));
  const auto c1 = counts();
  CHECK((c1[0] > c0[0] && c1[1] > c0[1] && !plain.empty()));
  // The keys kept: the forming call and the reading call book the plain call's ledgers.
  LedgerKeys keys;
  CHECK(rows(ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density, {}, &keys)) ==
        plain);
  CHECK((keys.formed && !keys.keyed.empty()));
  CHECK(keys.keyed.capacity() == keys.keyed.size());  // kept with no spare capacity
  CHECK(keys.box_shares.capacity() == keys.box_shares.size());
  CHECK(rows(ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density, {}, &keys)) ==
        plain);
  CHECK_THROWS_AS(ServingCellLedgers(MPI_COMM_SELF, cells, other, 2, density, {}, &keys),
                  std::runtime_error);
  // The terms kept: formed (with the counts of the call), the counts put back, then read.
  LedgerTerms terms;
  const auto before = counts();
  CHECK(rows(ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density, {}, nullptr,
                                &terms)) == plain);
  const auto formed = counts();
  CHECK((terms.size() == 2 && terms[0].formed && terms[1].formed));
  CHECK(terms[0].outside + terms[1].outside == formed[0] - before[0]);
  CHECK(terms[0].unconverged + terms[1].unconverged == formed[1] - before[1]);
  RestoreSamplesAcceptedByImage(before[0], before[1]);  // the key's pass puts its own back
  const long evaluated_before = evaluated;
  CHECK(rows(ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density, {}, &keys,
                                &terms)) == plain);
  CHECK(evaluated == evaluated_before);  // no density read
  CHECK(counts() == formed);             // the counts of a call that forms the terms
  terms[1].term.pop_back();
  CHECK_THROWS_AS(
      ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density, {}, nullptr, &terms),
      std::runtime_error);
  // A part's terms keep their cut, their keyed list's print and the caller's part: read
  // on another cut (a copy: the same keyed list) or another keyed list (its print changed),
  // a named stop. The print: the same list gives the same print; one entry changed, not.
  LedgerTerms fresh;
  ServingCellLedgers(MPI_COMM_SELF, cells, classify, 2, density, {}, nullptr, &fresh);
  CHECK((fresh.size() == 2 && fresh[0].cells == &cells && fresh[1].part == 1 &&
         fresh[0].part == 0 && fresh[1].list_print == keys.list_print));
  const auto stop = [&](const SurfaceCells &c, LedgerTerms kept) -> std::string
  {
    try
    {
      ServingCellLedgers(MPI_COMM_SELF, c, classify, 2, density, {}, nullptr, &kept);
    }
    catch (const std::exception &e)
    {
      return e.what();
    }
    return {};
  };
  const SurfaceCells copy = cells;
  CHECK(stop(copy, fresh).find("the kept terms were formed on another cut") !=
        std::string::npos);
  LedgerTerms other_list = fresh;
  other_list[1].list_print ^= 1;
  CHECK(stop(cells, other_list).find("the kept terms were formed on another keyed list") !=
        std::string::npos);
  auto changed = keys.keyed;
  changed[0].entry += 1;
  CHECK(KeyedListPrint(keys.keyed, cells.result) == keys.list_print);
  CHECK(KeyedListPrint(changed, cells.result) != keys.list_print);
  RestoreSamplesAcceptedByImage(c0[0], c0[1]);
}

TEST_CASE(
    "IdentificationV2 serving THE LEDGERS' KEPT TERMS READ AS ANOTHER PART'S: a named "
    "stop on every rank, by the Maxwell and the electrostatic routes' calls",
    "[identificationv2][Serial][Parallel]")
{
  // The hand route's cut on every rank, its class table at two parts. THE MAXWELL ROUTE'S
  // CALLS: a call a field F naming it (first_part F), the pass's terms read at the final:
  // the plain call's ledgers; field 0's terms read by field 1's call stop (the form of a
  // swap of two fields' terms). THE ELECTROSTATIC ROUTE'S: part F's terms formed by a
  // one-part call naming F, read by the parts' call: its ledgers; parts 0 and 1 swapped
  // stop. Each misuse on every rank and on the last rank alone: every rank stops, the
  // root's text names the part.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world), last = Mpi::Rank(world) + 1 == Mpi::Size(world);
  const auto in = CellsRoot();
  const auto entries = CellsEntries();
  SurfaceCells cells;
  cells.geometry = BroadcastOwnerGeometry(MPI_COMM_SELF, &in, 1.0);
  cells.entries = entries;
  for (const auto &t : CellsElements())
  {
    cells.boundary_elements.push_back(t.boundary_element);
  }
  cells.result = RunOwnerCells(MPI_COMM_SELF, entries, CellsElements(), cells.geometry,
                               MfemPieceRules(2), {}, nullptr, &in);
  const HandOver h = CellsHandOver();
  const CellClassTable t =
      CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const SegmentGrid grid(cells.geometry.g.segments, cells.geometry.g.R);
  const RouteHandOver held(h);
  const CellClassifier classify(cells.geometry, grid, t, held, owner_row, 1.0);
  const SurfaceDensity density = [](std::int32_t, std::size_t f, int, const Point3 &x)
  { return (1.0 + double(f)) * (1.0 + x[0] + 2.0 * x[1] * x[1]); };
  const auto field = [&density](std::size_t F) -> SurfaceDensity
  {
    return [&density, F](std::int32_t e, std::size_t, int be, const Point3 &x)
    { return density(e, F, be, x); };
  };
  const auto rows = [](const std::vector<CellLedger> &l)
  {
    std::vector<std::array<std::int64_t, 9>> out;
    for (const CellLedger &x : l)
    {
      const auto r = x.Rows();
      out.insert(out.end(), r.begin(), r.end());
    }
    return out;
  };
  const auto stopped = [&](const std::function<void()> &call, const std::string &cause)
  {
    std::string text;
    try
    {
      call();
    }
    catch (const std::exception &e)
    {
      text = e.what();
    }
    CHECK(!text.empty());  // every rank
    CHECK((!root || text.find(cause) != std::string::npos));
  };
  // The Maxwell route's calls.
  LedgerKeys pass_keys, final_keys;
  std::vector<LedgerTerms> field_terms(2);
  for (std::size_t F = 0; F < 2; F++)
  {
    ServingCellLedgers(world, cells, classify, 1, field(F), {}, &pass_keys, &field_terms[F],
                       F);
  }
  for (std::size_t F = 0; F < 2; F++)
  {
    const auto plain = rows(ServingCellLedgers(world, cells, classify, 1, field(F)));
    LedgerTerms read = field_terms[F];
    CHECK(rows(ServingCellLedgers(world, cells, classify, 1, field(F), {}, &final_keys,
                                  &read, F)) == plain);
  }
  for (const bool everywhere : {true, false})
  {
    LedgerTerms swapped = field_terms[(everywhere || last) ? 0 : 1];
    stopped(
        [&]
        {
          ServingCellLedgers(world, cells, classify, 1, field(1), {}, &final_keys, &swapped,
                             1);
        },
        "the kept terms are part 0's, not part 1's");
  }
  // The electrostatic route's calls.
  LedgerKeys es_keys;
  LedgerTerms part_terms(2);
  for (std::size_t F = 0; F < 2; F++)
  {
    LedgerTerms one;
    ServingCellLedgers(world, cells, classify, 1, field(F), {}, &es_keys, &one, F);
    part_terms[F] = std::move(one.at(0));
  }
  const auto plain = rows(ServingCellLedgers(world, cells, classify, 2, density));
  LedgerTerms read = part_terms;
  CHECK(rows(ServingCellLedgers(world, cells, classify, 2, density, {}, nullptr, &read)) ==
        plain);
  for (const bool everywhere : {true, false})
  {
    LedgerTerms swapped = part_terms;
    (everywhere || last) ? std::swap(swapped[0], swapped[1]) : void();
    stopped(
        [&]
        { ServingCellLedgers(world, cells, classify, 2, density, {}, nullptr, &swapped); },
        "the kept terms are part 1's, not part 0's");
  }
}

TEST_CASE("IdentificationV2 serving THE BATCH'S CANDIDATE GRID: a port point alone makes a "
          "process's blocks",
          "[identificationv2][Serial][Parallel]")
{
  // The cut of THE CELLS CUT AGAIN's box in tetrahedra with port points along the whole
  // chain: every process's grid answers every port point as the whole grid does. Without
  // the port points some process other than the root (at 2 ranks and more) holds a point no
  // element of its own reaches: its grid stops there by name.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(14, 2, 1, mfem::Element::TETRAHEDRON, 14.0, 2.0, 1.0);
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
  std::vector<Point3> ports;
  for (double x = 0.25; x < 12.0; x += 0.5)
  {
    ports.push_back({x, 0.25, 0.0});
  }
  const SurfaceCells with = CutSurfaceCells(
      world, mesh, entries, 2, 1.0, root ? &in : nullptr, root ? nullptr : &mesh, ports);
  const SurfaceCells without = CutSurfaceCells(
      world, mesh, entries, 2, 1.0, root ? &in : nullptr, root ? nullptr : &mesh);
  const OwnerGeometry &g = with.geometry.g;
  const SegmentGrid whole(g.segments, g.R);
  long differ = 0, stopped = 0;
  for (const Point3 &x : ports)
  {
    differ +=
        (OwnerOfPoint(g, with.grid, x).owner != OwnerOfPoint(g, whole, x).owner) ? 1 : 0;
    try
    {
      OwnerOfPoint(without.geometry.g, without.grid, x);
    }
    catch (const std::exception &)
    {
      stopped++;
    }
  }
  CHECK(differ == 0);
  double any = static_cast<double>(stopped);
  Mpi::GlobalSum(1, &any, world);
  CHECK((root ? stopped == 0 : true));
  CHECK((Mpi::Size(world) == 1 || any > 0.0));  // the case sees a missed port point
}

TEST_CASE("IdentificationV2 serving THE POTENTIALS' DEVICE CELLS A GROUP AT A TIME: every "
          "record, count and build those of the rules once a geometry and the energies a "
          "part, on one and on two geometries",
          "[identificationv2][Serial][Parallel]")
{
  // Tetrahedra of [-1, 6] x [-0.75, 0.75]^2 (order 2) in slabs of x over the ranks (at 8
  // ranks the last hold no rules). Five parts on two geometries, A (slots 0 and 1) and B
  // (slot 0 on another line), and two spaces: the cells A, A, B, A on space S and A on S2
  // form the groups {0, 1}, {2}, {3}, {4}: four builds, each group's parts on ONE table;
  // all on A and S: one group, one build. Against DeviceCellRules a part and
  // DeviceCellEnergies with a table of its own: every record's numbers BIT FOR BIT, each
  // part's count of points past the bound (summed over the ranks) its own table's, at a
  // bound of 16 KiB (some past) and the product's (none past); the boundary wedges handed
  // through.
  const MPI_Comm world = Mpi::World();
  const bool root = Mpi::Root(world);
  const int size = Mpi::Size(world);
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  auto serial =
      mfem::Mesh::MakeCartesian3D(28, 6, 6, mfem::Element::TETRAHEDRON, 7.0, 1.5, 1.5);
  serial.Transform([](const mfem::Vector &p, mfem::Vector &q)
                   { q = p, q(0) -= 1.0, q(1) -= 0.75, q(2) -= 0.75; });
  std::vector<int> part(serial.GetNE());
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector c(3);
    serial.GetElementCenter(e, c);
    part[e] =
        std::clamp(static_cast<int>(std::floor((c(0) + 1.0) / 7.0 * size)), 0, size - 1);
  }
  mfem::ParMesh mesh(world, serial, part.data());
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace S(&mesh, &fec), S2(&mesh, &fec);
  std::vector<std::unique_ptr<mfem::ParGridFunction>> phi;
  for (int f = 0; f < 6; f++)  // 0 to 3 and 5 on S, 4 on S2
  {
    phi.push_back(std::make_unique<mfem::ParGridFunction>((f != 4) ? &S : &S2));
    mfem::FunctionCoefficient g(
        [f](const mfem::Vector &x)
        { return std::sin(x(0) + 0.3 * f) * x(1) + f * x(2) * x(0); });
    phi.back()->ProjectCoefficient(g);
  }
  const cutcell::Permittivity eps = [](int, mfem::DenseMatrix &e)
  {
    e.SetSize(3);
    e = 0.0;
    e(0, 0) = 2.0, e(1, 1) = 3.0, e(2, 2) = 5.0;
  };
  std::vector<ServedRecord> mine;
  for (int k = 0; root && k < 10; k++)
  {
    ServedRecord &r = mine.emplace_back();
    r.record.field.field = k / 2;
    r.cell_word = (k % 2 == 1) ? "D-ABSENT" : kCellReadWord;
  }
  for (const bool two : {true, false})
  {
    const auto cells_of = [two](std::size_t f)
    {
      DeviceCells c;
      c.segments = {{0, {0.25, 0.25, 0.0}, {1.5, 0.0, 0.0}},
                    {1, {3.0, -0.25, 0.125}, {0.0, 0.0, 0.5}}};
      // B: slot 0 on another line (other cut points from its first element on).
      if (two && f == 2)
      {
        c.segments[0] = {0, {0.4, -0.3, 0.2}, {1.2, 0.05, -0.1}};
      }
      c.slots = {0, 1}, c.record = {std::int64_t(2 * f), std::int64_t(2 * f + 1)};
      c.radius = 0.3, c.tie_tolerance = 1e-12, c.boundary_wedges = std::int64_t(f + 1);
      return c;
    };
    std::vector<const mfem::ParGridFunction *> potentials;
    for (std::size_t f = 0; f < 5; f++)
    {
      potentials.push_back(phi[(two || f < 4) ? f : 5].get());
    }
    for (const std::size_t bound :
         {std::size_t{16} << 10, cutcell::kCellIntegrandTableBytes})
    {
      INFO("two geometries " << two << " bound " << bound);
      std::vector<ServedRecord> apart = mine, grouped = mine;
      std::vector<long long> own_past(5);
      for (std::size_t f = 0; f < 5; f++)
      {
        DeviceCells c = cells_of(f);
        ShareDeviceCellSlots(world, c);
        const auto own = std::make_shared<cutcell::ReferenceValueTable>(
            cutcell::ReferenceValueTable::Gradients(bound));
        identv2::testing::DeviceCellEnergies(
            identv2::testing::DeviceCellRules(*potentials[f]->ParFESpace(), c, f),
            *potentials[f]->ParFESpace(), cutcell::PotentialDensity(*potentials[f], own),
            eps, c.record, 3.0, f, apart);
        own_past[f] = static_cast<long long>(own->PastCap());
      }
      Mpi::GlobalSum(5, own_past.data(), world);
      const PotentialDeviceCellCounts n =
          identv2::internal::PotentialDeviceCellEnergiesOnTables(
              world, potentials, cells_of, eps, 3.0, grouped, bound);
      CHECK(n.rule_builds == (two ? 4 : 1));
      for (std::size_t f = 0; f < 5; f++)
      {
        INFO("part " << f);
        CHECK(n.boundary_wedges[f] == std::int64_t(f + 1));
        CHECK(n.points_past_bound[f] == own_past[f]);
        CHECK(((own_past[f] > 0) == (bound < cutcell::kCellIntegrandTableBytes)));
      }
      for (std::size_t k = 0; k < mine.size(); k++)
      {
        INFO("record " << k);
        const auto &a = apart[k].record, &b = grouped[k].record;
        CHECK((apart[k].cell_device_evaluated && grouped[k].cell_device_evaluated));
        CHECK(a.cell_device > 0.0);
        CHECK((bits(b.cell_device) == bits(a.cell_device) &&
               bits(b.cell_bar) == bits(a.cell_bar) &&
               bits(b.cell_device_d) == bits(a.cell_device_d)));
      }
    }
  }
}

TEST_CASE("IdentificationV2 serving THE POTENTIALS' DEVICE CELLS HOLD ONE BLOCK OF RULES: "
          "where the held rules exceed two blocks, the stream's largest block is under the "
          "block law plus one element, every record bit for bit the held form's",
          "[identificationv2][Serial][Parallel]")
{
  // Tetrahedra of [0, 1]^2 x [0, 0.5] (order 2) cut by 120 short segments on six lines
  // (radius 0.05): on one process the rules DeviceCellRules holds are more than twice
  // cutcell::kCellRulesBlockBytes. Four parts of one geometry on one space form one group,
  // served by PotentialDeviceCellEnergies (the product's table and block law): every
  // record bit for bit that of DeviceCellRules once and DeviceCellEnergies a part (a table
  // of its own each); this process's stream held less than kCellRulesBlockBytes beyond
  // the element that closed its block, in more than two blocks where the held rules exceed
  // two (the serving's memory: one block, not the whole rules).
  const MPI_Comm world = Mpi::World();
  const bool root = Mpi::Root(world);
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  auto serial =
      mfem::Mesh::MakeCartesian3D(8, 8, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.5);
  mfem::ParMesh mesh(world, serial);
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace S(&mesh, &fec);
  std::vector<std::unique_ptr<mfem::ParGridFunction>> phi;
  std::vector<const mfem::ParGridFunction *> potentials;
  for (int f = 0; f < 4; f++)
  {
    phi.push_back(std::make_unique<mfem::ParGridFunction>(&S));
    mfem::FunctionCoefficient g(
        [f](const mfem::Vector &x)
        { return std::sin(x(0) + 0.3 * f) * x(1) + f * x(2) * x(0); });
    phi.back()->ProjectCoefficient(g);
    potentials.push_back(phi.back().get());
  }
  const cutcell::Permittivity eps = [](int, mfem::DenseMatrix &e)
  {
    e.SetSize(3);
    e = 0.0;
    e(0, 0) = 2.0, e(1, 1) = 3.0, e(2, 2) = 5.0;
  };
  const auto cells_of = [](std::size_t f)
  {
    DeviceCells c;
    for (int line = 0; line < 6; line++)
    {
      for (int k = 0; k < 20; k++)
      {
        c.segments.push_back({line,
                              {0.05 + 0.045 * k, 0.08 + 0.15 * line, 0.26},
                              {0.045, 0.01 * (line % 3), 0.0}});
      }
    }
    c.slots = {0, 1, 2, 3, 4, 5};
    for (std::int64_t s = 0; s < 6; s++)
    {
      c.record.push_back(6 * static_cast<std::int64_t>(f) + s);
    }
    c.radius = 0.05, c.tie_tolerance = 1e-12, c.boundary_wedges = std::int64_t(f + 1);
    return c;
  };
  std::vector<ServedRecord> mine;
  for (int k = 0; root && k < 24; k++)
  {
    ServedRecord &r = mine.emplace_back();
    r.record.field.field = k / 6;
    r.cell_word = kCellReadWord;
  }
  std::vector<ServedRecord> apart = mine, grouped = mine;
  DeviceCells c = cells_of(0);
  ShareDeviceCellSlots(world, c);
  const auto held = identv2::testing::DeviceCellRules(S, c, 0);
  std::size_t held_bytes = 0;  // the block law's bytes of every element's rules
  for (const auto &element : held.elements)
  {
    held_bytes +=
        sizeof(element) + element.near.capacity() * sizeof(std::uint32_t) +
        element.slots.capacity() * sizeof(std::pair<std::size_t, cutcell::ElementRules>);
    for (const auto &slot : element.slots)
    {
      held_bytes += (slot.second.level[0].Capacity() + slot.second.level[1].Capacity()) *
                    sizeof(mfem::IntegrationPoint);
    }
  }
  CHECK((Mpi::Size(world) > 1 || held_bytes > 2 * cutcell::kCellRulesBlockBytes));
  for (std::size_t f = 0; f < 4; f++)
  {
    DeviceCells cf = cells_of(f);
    ShareDeviceCellSlots(world, cf);
    const auto own = std::make_shared<cutcell::ReferenceValueTable>(
        cutcell::ReferenceValueTable::Gradients(cutcell::kCellIntegrandTableBytes));
    identv2::testing::DeviceCellEnergies(held, S,
                                         cutcell::PotentialDensity(*potentials[f], own),
                                         eps, cf.record, 3.0, f, apart);
  }
  const PotentialDeviceCellCounts n =
      PotentialDeviceCellEnergies(world, potentials, cells_of, eps, 3.0, grouped);
  CHECK(n.rule_builds == 1);
  CHECK(n.boundary_wedges == std::vector<std::int64_t>{1, 2, 3, 4});
  INFO("held " << held_bytes << " B; blocks " << n.blocks << ", the largest "
               << n.block_bytes << " B, an element at most " << n.element_bytes << " B");
  CHECK(n.block_bytes < cutcell::kCellRulesBlockBytes + n.element_bytes);
  CHECK((held_bytes <= 2 * cutcell::kCellRulesBlockBytes || n.blocks > 2));
  REQUIRE(grouped.size() == apart.size());
  for (std::size_t k = 0; k < mine.size(); k++)
  {
    INFO("record " << k);
    const auto &a = apart[k].record, &b = grouped[k].record;
    CHECK((apart[k].cell_device_evaluated && grouped[k].cell_device_evaluated));
    CHECK(a.cell_device > 0.0);
    CHECK((bits(b.cell_device) == bits(a.cell_device) &&
           bits(b.cell_bar) == bits(a.cell_bar) &&
           bits(b.cell_device_d) == bits(a.cell_device_d)));
  }
}

TEST_CASE("IdentificationV2 serving THE DEVICE CELLS' RECORD OF SEVERAL SLOTS: its sums "
          "take the slots' energies in the slots' order, bit for bit the held form's",
          "[identificationv2][Serial][Parallel]")
{
  // Tetrahedra of [0, 1]^2 x [0, 0.5] (order 2) cut by six short lines of segments, a slot
  // each (radius 0.05); four potentials on the space, each a part whose six slots serve ONE
  // record. A record's numbers are sums of six slot energies of unlike bits: the streamed
  // records (DeviceCellEnergiesStreamed, the serving's) are bit for bit the held form's
  // (identv2::testing::DeviceCellEnergies), whose sums are the slots' energies in the
  // slots' order; and for at least one part the same sums in the reverse order differ in a
  // bit (the case's power: records summed in another order fail it).
  const MPI_Comm world = Mpi::World();
  const bool root = Mpi::Root(world);
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  auto serial =
      mfem::Mesh::MakeCartesian3D(8, 8, 4, mfem::Element::TETRAHEDRON, 1.0, 1.0, 0.5);
  mfem::ParMesh mesh(world, serial);
  mfem::H1_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace S(&mesh, &fec);
  const cutcell::Permittivity eps = [](int, mfem::DenseMatrix &e)
  {
    e.SetSize(3);
    e = 0.0;
    e(0, 0) = 2.0, e(1, 1) = 3.0, e(2, 2) = 5.0;
  };
  DeviceCells c;
  for (int line = 0; line < 6; line++)
  {
    for (int k = 0; k < 3 + line % 2; k++)
    {
      c.segments.push_back({line,
                            {0.1 + 0.07 * k + 0.013 * line, 0.08 + 0.15 * line, 0.26},
                            {0.07, 0.01 * (line % 3), 0.0}});
    }
  }
  c.slots = {0, 1, 2, 3, 4, 5};
  c.radius = 0.05, c.tie_tolerance = 1e-12;
  ShareDeviceCellSlots(world, c);
  constexpr std::size_t parts = 4;
  std::vector<std::unique_ptr<mfem::ParGridFunction>> phi;
  std::vector<cutcell::CellIntegrand> q;
  std::vector<std::vector<std::int64_t>> record;
  std::vector<ServedRecord> mine;
  for (std::size_t f = 0; f < parts; f++)
  {
    phi.push_back(std::make_unique<mfem::ParGridFunction>(&S));
    mfem::FunctionCoefficient g(
        [f](const mfem::Vector &x)
        { return std::sin(x(0) + 0.3 * f) * x(1) + f * x(2) * x(0); });
    phi.back()->ProjectCoefficient(g);
    q.push_back(cutcell::testing::PotentialDensity(*phi.back()));
    // The six slots' one record: part f's.
    record.emplace_back(c.slots.size(), static_cast<std::int64_t>(f));
    if (root)
    {
      ServedRecord &r = mine.emplace_back();
      r.record.field.field = static_cast<std::int32_t>(f);
      r.cell_word = kCellReadWord;
    }
  }
  // The held form a part at a time (an integrand of its own), each part's slots' energies
  // beside it; then the serving's one stream of the four parts.
  const auto held = identv2::testing::DeviceCellRules(S, c, 0);
  std::vector<ServedRecord> reference = mine, streamed = mine;
  std::vector<std::vector<std::array<double, 2>>> e;
  for (std::size_t f = 0; f < parts; f++)
  {
    const auto qf = cutcell::testing::PotentialDensity(*phi[f]);
    identv2::testing::DeviceCellEnergies(held, S, qf, eps, record[f], 3.0, f, reference);
    e.push_back(cutcell::testing::ApplyPartitionCellRules(held, S, qf, eps));
  }
  DeviceCellEnergiesStreamed(S, q, eps, c, record, 3.0, 0, streamed);
  int order_shows = 0;
  for (std::size_t f = 0; f < parts; f++)
  {
    INFO("part " << f);
    REQUIRE(e[f].size() == c.slots.size());
    std::array<double, 2> forward{}, reverse{};
    for (std::size_t i = 0; i < e[f].size(); i++)
    {
      const std::size_t j = e[f].size() - 1 - i;
      forward[0] += e[f][i][0], forward[1] += e[f][i][1];
      reverse[0] += e[f][j][0], reverse[1] += e[f][j][1];
    }
    const double device = 3.0 * forward[1], bar = 3.0 * std::abs(forward[1] - forward[0]);
    order_shows += (bits(device) != bits(3.0 * reverse[1]) ||
                    bits(bar) != bits(3.0 * std::abs(reverse[1] - reverse[0])));
    if (root)
    {
      const auto &a = reference[f].record, &b = streamed[f].record;
      CHECK((reference[f].cell_device_evaluated && streamed[f].cell_device_evaluated));
      CHECK(a.cell_device > 0.0);
      CHECK((bits(a.cell_device) == bits(device) && bits(a.cell_bar) == bits(bar)));
      CHECK((bits(b.cell_device) == bits(a.cell_device) &&
             bits(b.cell_bar) == bits(a.cell_bar) &&
             bits(b.cell_device_d) == bits(a.cell_device_d)));
    }
  }
  CHECK(order_shows > 0);
}

TEST_CASE("IdentificationV2 serving THE ROOT'S PER-PART WEDGES AND CONTACT COUNTS of the "
          "serving's run: each of three parts its own",
          "[identificationv2][Serial]")
{
  // Three parts of distinct boundary wedges, 3D contact shares (the third part has none),
  // section runs' departures and served records: SetPartsWedgesAndContacts gives every
  // part f the wedges at f and the counts AddSectionContactCounts and
  // UnreadRunsServedShare give at f over its own 3D share, bit for bit; another rank's
  // results are left as they are.
  const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
  const auto same = [&bits](const ContactCounts &a, const ContactCounts &b)
  {
    bool equal = true;
    const std::array<std::pair<double, double>, 13> values = {
        {{a.sections, b.sections},
         {a.sections_sliver, b.sections_sliver},
         {a.placements, b.placements},
         {a.placements_sliver, b.placements_sliver},
         {a.unread_rows, b.unread_rows},
         {a.unread_placements, b.unread_placements},
         {a.unread_section_runs, b.unread_section_runs},
         {a.unread_section_places, b.unread_section_places},
         {a.blind_section_groups, b.blind_section_groups},
         {a.largest_passing, b.largest_passing},
         {a.smallest_refused, b.smallest_refused},
         {a.spread_largest_passing, b.spread_largest_passing},
         {a.spread_smallest_refused, b.spread_smallest_refused}}};
    for (const auto &[x, y] : values)
    {
      equal = equal && bits(x) == bits(y);
    }
    for (std::size_t T = 0; T < kServedTypes; T++)
    {
      equal = equal && bits(a.unread_served_share[T]) == bits(b.unread_served_share[T]);
    }
    return equal;
  };
  const double B = kRoundOffBar, nan = std::numeric_limits<double>::quiet_NaN();
  ServedEnergies served;
  served.contacts.resize(2);
  served.contacts[0].placements = 2.0, served.contacts[0].largest_passing = 0.125 * B;
  served.contacts[1].placements = 5.0, served.contacts[1].unread_rows = 3.0;
  served.runs.resize(3);  // the last a run of no section part
  served.runs[0].contact = {0.5 * B, 2.0 * B, 0.25 * B},
  served.runs[0].spread = {0.0, B, nan};
  served.runs[1].contact = {nan, 0.1 * B, 3.0 * B}, served.runs[1].sliver = true;
  served.runs[1].spread = {nan, 0.5 * B, 4.0 * B};
  served.runs[1].unread_runs = 1.0, served.runs[1].unread_places = 2.0;
  served.runs[1].blind_groups = 1.0;
  const std::array<std::tuple<std::int64_t, int, std::array<double, 3>>, 6> rec = {
      {{1, 0, {2.0, 0.0, 1.0}},
       {0, 0, {6.0, 0.0, 3.0}},
       {1, 1, {5.0, 1.0, 0.0}},
       {0, 1, {5.0, 3.0, 0.0}},
       {1, 2, {1.0, 0.0, 0.0}},
       {0, 2, {7.0, 0.0, 2.0}}}};
  served.records.resize(rec.size());
  for (std::size_t k = 0; k < rec.size(); k++)
  {
    std::tie(served.records[k].run, served.records[k].record.field.field,
             served.records[k].record.served) = rec[k];
    served.records[k].record.by = ServedBy::kSectionOwner;
  }
  for (std::size_t r = 0; r < served.runs.size(); r++)
  {
    served.runs[r].run = static_cast<std::int64_t>(r);
  }
  PotentialDeviceCellCounts device;
  device.boundary_wedges = {5, 7, 11};
  const std::vector<SolvedPart> parts(3);
  std::vector<ContactCounts> expected(3);
  for (std::size_t f = 0; f < 3; f++)
  {
    expected[f] = (f < served.contacts.size()) ? served.contacts[f] : ContactCounts{};
    AddSectionContactCounts(served.runs, f, expected[f]);
    expected[f].unread_served_share = UnreadRunsServedShare(served.runs, served.records, f);
  }
  // The parts' counts are distinct (a part given another's, or none, is seen).
  CHECK((!same(expected[0], expected[1]) && !same(expected[1], expected[2]) &&
         !same(expected[0], expected[2]) && !same(expected[2], ContactCounts{})));
  ServedSolve out;
  out.parts.resize(3);
  identv2::internal::SetPartsWedgesAndContacts(true, parts, device, served, out);
  for (std::size_t f = 0; f < 3; f++)
  {
    INFO("part " << f);
    CHECK(out.parts[f].boundary_wedges == device.boundary_wedges[f]);
    CHECK(same(out.parts[f].contacts, expected[f]));
  }
  ServedSolve elsewhere;  // another rank's: no part results
  identv2::internal::SetPartsWedgesAndContacts(false, parts, device, served, elsewhere);
  CHECK(elsewhere.parts.empty());
}

namespace
{

// The box of THE BATCH'S CANDIDATE GRID (tetrahedra: the rules' reach needs simplices),
// `ny` unit cells high, shifted by (-1, -1, 0); `bottom`: the attribute of its z = 0 face.
std::unique_ptr<mfem::ParMesh> CellsTetBox(MPI_Comm comm, int &bottom, int ny = 2)
{
  mfem::Mesh serial = mfem::Mesh::MakeCartesian3D(14, ny, 1, mfem::Element::TETRAHEDRON,
                                                  14.0, static_cast<double>(ny), 1.0);
  for (int v = 0; v < serial.GetNV(); v++)
  {
    serial.GetVertex(v)[0] -= 1.0, serial.GetVertex(v)[1] -= 1.0;
  }
  bottom = -1;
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
  return std::make_unique<mfem::ParMesh>(comm, serial);
}

// A holders' line's numbers: per holder its (least, most, in all); the words up to "only):"
// are the line's own.
std::map<std::string, std::array<double, 3>> HoldersOf(const std::string &line)
{
  std::map<std::string, std::array<double, 3>> out;
  std::string rest = line.substr(line.find("only):") + 6);
  for (std::size_t at = 0; at < rest.size();)
  {
    const std::size_t end = std::min(rest.find(';', at), rest.size());
    const std::string part = rest.substr(at, end - at);
    const std::size_t s2 = part.rfind(" / "), s1 = part.rfind(" / ", s2 - 1);
    const std::size_t name_end = part.rfind(' ', s1 - 1);
    out[part.substr(1, name_end - 1)] = {
        std::stod(part.substr(name_end + 1, s1 - name_end)),
        std::stod(part.substr(s1 + 3, s2 - s1 - 3)), std::stod(part.substr(s2 + 3))};
    at = end + 1;
  }
  return out;
}

// A rank's value's least, most and sum over the ranks.
std::array<double, 3> OverRanks(MPI_Comm comm, double x)
{
  std::array<double, 3> v = {x, x, x};
  Mpi::GlobalMin(1, &v[0], comm);
  Mpi::GlobalMax(1, &v[1], comm);
  Mpi::GlobalSum(1, &v[2], comm);
  return v;
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE HOLDERS' LINES: the same words on every rank; a "
          "holder's least, most and sum over the ranks of its own bytes",
          "[identificationv2][Serial][Parallel]")
{
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  int bottom = -1;
  const auto mesh = CellsTetBox(world, bottom);
  REQUIRE(bottom > 0);
  auto entries = CellsEntries();
  entries[0].attributes = entries[1].attributes = {bottom};
  const auto in = CellsRoot();
  const SurfaceCells cells = CutSurfaceCells(
      world, *mesh, entries, 2, 1.0, root ? &in : nullptr, root ? nullptr : mesh.get());
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier classify(cells.geometry, cells.grid, t, held, owner_row, 1.0);
  const std::vector<double> term(7, 1.0);
  for (const std::string &line : {CutHoldersLine(world, cells),
                                  LedgerHoldersLine(world, classify, LedgerKeys{}, term)})
  {
    int n = static_cast<int>(line.size());
    MPI_Bcast(&n, 1, MPI_INT, 0, world);
    std::string roots(static_cast<std::size_t>(n), ' ');
    std::copy_n(line.begin(), std::min<std::size_t>(line.size(), roots.size()),
                roots.begin());
    MPI_Bcast(roots.data(), n, MPI_CHAR, 0, world);
    CHECK(roots == line);
    for (const auto &[name, v] : HoldersOf(line))
    {
      CHECK((v[0] >= 0.0 && v[0] <= v[1] && v[1] <= v[2]));
    }
  }
  const auto cut = HoldersOf(CutHoldersLine(world, cells));
  REQUIRE(cut.size() == 8);
  CHECK(cut.at("the owner geometry's segments") ==
        OverRanks(world, static_cast<double>(cells.geometry.g.segments.capacity() *
                                             sizeof(OwnerSegment))));
  CHECK(cut.at("the samples") ==
        OverRanks(world, static_cast<double>(cells.result.samples.capacity() *
                                             sizeof(OwnedSample))));
  CHECK(cut.at("the candidate grid") ==
        OverRanks(world, static_cast<double>(cells.grid.HeldBytes())));
  const auto ledgers = HoldersOf(LedgerHoldersLine(world, classify, LedgerKeys{}, term));
  REQUIRE(ledgers.size() == 6);
  CHECK(ledgers.at("the keyed samples") == std::array<double, 3>{0.0, 0.0, 0.0});
  CHECK(ledgers.at("the terms") ==
        OverRanks(world, 8.0 * static_cast<double>(term.capacity())));
  CHECK(ledgers.at("its record columns") ==
        OverRanks(world, static_cast<double>(
                             t.owner_record_by.capacity() + 8 * t.owner_record.capacity() +
                             8 * t.run_record.capacity() + t.run_served.capacity())));
}

TEST_CASE(
    "IdentificationV2 serving THE CUT'S LISTS AT THEIR OWN SIZE: the samples, frames, "
    "roots, offsets and boundary elements hold no spare capacity",
    "[identificationv2][Serial][Parallel]")
{
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  int bottom = -1;
  const auto mesh = CellsTetBox(world, bottom);
  REQUIRE(bottom > 0);
  auto entries = CellsEntries();
  entries[0].attributes = entries[1].attributes = {bottom};
  const auto in = CellsRoot();
  const SurfaceCells cells = CutSurfaceCells(
      world, *mesh, entries, 2, 1.0, root ? &in : nullptr, root ? nullptr : mesh.get());
  const OwnerCellsResult &res = cells.result;
  CHECK(res.samples.capacity() == res.samples.size());
  CHECK(res.frames.capacity() == res.frames.size());
  CHECK(res.roots.capacity() == res.roots.size());
  CHECK(res.sample_off.capacity() == res.sample_off.size());
  CHECK(res.frame_off.capacity() == res.frame_off.size());
  CHECK(cells.boundary_elements.capacity() == cells.boundary_elements.size());
  double samples = static_cast<double>(res.samples.size());
  Mpi::GlobalSum(1, &samples, world);
  CHECK(samples > 0.0);  // the case cuts samples somewhere
}

TEST_CASE("IdentificationV2 serving THE SEGMENTS OF A PROCESS'S REACH: the kept segments "
          "key every sample and port point, and give every device piece and site, as the "
          "whole list does",
          "[identificationv2][Serial][Parallel]")
{
  // The cut with the pieces' mesh on every rank (its segments cut to its reach) against
  // the cut with none (the whole list and grid on every rank): the same segments at their
  // numbers, the same keys, pieces (their segments' numbers included) and sites, bit for
  // bit; a renumbering that misses a segment stops by name.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  int bottom = -1;
  const auto mesh = CellsTetBox(world, bottom);
  REQUIRE(bottom > 0);
  auto entries = CellsEntries();
  entries[0].attributes = entries[1].attributes = {bottom};
  const auto in = CellsRoot();
  const std::vector<Point3> ports = {{6.0, 0.25, 0.0}};  // one: each end's would reach all
  const SurfaceCells cut = CutSurfaceCells(world, *mesh, entries, 2, 1.0,
                                           root ? &in : nullptr, mesh.get(), ports);
  const SurfaceCells whole =
      CutSurfaceCells(world, *mesh, entries, 2, 1.0, root ? &in : nullptr, nullptr, ports);
  const auto &kept = cut.geometry.segment_global;
  const auto &all_segments = whole.geometry.g.segments;
  REQUIRE(kept.size() == cut.geometry.g.segments.size());
  CHECK(std::adjacent_find(kept.begin(), kept.end(), std::greater_equal<>()) == kept.end());
  CHECK(whole.geometry.segment_global.empty());
  const auto bits = [](double a, double b)
  { return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b); };
  for (std::size_t s = 0; s < kept.size(); s++)
  {
    const OwnerSegment &a = cut.geometry.g.segments[s];
    const OwnerSegment &b = all_segments.at(static_cast<std::size_t>(kept[s]));
    bool same = bits(a.t0, b.t0) && bits(a.t1, b.t1) && a.chain == b.chain &&
                a.piece == b.piece && a.owner == b.owner;
    for (int d = 0; d < 3; d++)
    {
      same = same && bits(a.a[d], b.a[d]) && bits(a.b[d], b.b[d]);
    }
    CHECK(same);
  }
  CHECK(bits(cut.geometry.segment_scale,
             DeviceSegmentsScale(whole.geometry.g, mesh->SpaceDimension())));
  double fewest = static_cast<double>(kept.size()), shifted = 0.0;
  for (std::size_t s = 0; s < kept.size(); s++)
  {
    shifted = (static_cast<std::size_t>(kept[s]) != s) ? 1.0 : shifted;
  }
  Mpi::GlobalMin(1, &fewest, world);
  Mpi::GlobalMax(1, &shifted, world);
  if (Mpi::Size(world) >= 4)  // the cut acts somewhere, and renumbers a segment somewhere
  {                           // (at 2 processes each reaches every segment of this box)
    CHECK(fewest < static_cast<double>(all_segments.size()));
    CHECK(shifted == 1.0);
  }
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier mine(cut.geometry, cut.grid, t, held, owner_row, 1.0);
  const CellClassifier all(whole.geometry, whole.grid, t, held, owner_row, 1.0);
  const auto same = [](const SampleKey &a, const SampleKey &b)
  {
    return std::tie(a.fixed, a.owner, a.run, a.slot_unit, a.run_unit, a.in_cover, a.wedge,
                    a.clipped) == std::tie(b.fixed, b.owner, b.run, b.slot_unit, b.run_unit,
                                           b.in_cover, b.wedge, b.clipped);
  };
  const OwnerCellsResult &res = cut.result;
  REQUIRE(res.samples.size() == whole.result.samples.size());
  for (std::size_t k = 0; k + 1 < res.sample_off.size(); k++)
  {
    const auto f0 = static_cast<std::size_t>(res.frame_off[k]);
    for (auto i = res.sample_off[k]; i < res.sample_off[k + 1]; i++)
    {
      const OwnedSample &q = res.samples[static_cast<std::size_t>(i)];
      const Point3 x = FromFace(res.frames[f0 + static_cast<std::size_t>(q.triangle)], q.x);
      CHECK(same(mine.Key(q.owner, x), all.Key(q.owner, x)));
    }
  }
  for (const Point3 &x : ports)
  {
    const PointOwner a = OwnerOfPoint(cut.geometry.g, cut.grid, x),
                     b = OwnerOfPoint(whole.geometry.g, whole.grid, x);
    CHECK((a.owner == b.owner && bits(a.distance, b.distance)));
    const std::int32_t label = SampleLabelOf(cut.geometry, a.owner);
    CHECK(same(mine.Key(label, x), all.Key(label, x)));
  }
  const DevicePieces a =
      DevicePiecesOf(cut.geometry, t, held, owner_row, mine, 1.0, mesh.get());
  const DevicePieces b =
      DevicePiecesOf(whole.geometry, t, held, owner_row, all, 1.0, mesh.get());
  REQUIRE(a.pieces.size() == b.pieces.size());
  REQUIRE(a.sites.size() == b.sites.size());
  for (std::size_t i = 0; i < a.pieces.size(); i++)
  {
    CHECK((a.pieces[i].segment == b.pieces[i].segment &&
           a.pieces[i].owner == b.pieces[i].owner &&
           a.pieces[i].first == b.pieces[i].first && a.pieces[i].last == b.pieces[i].last &&
           same(a.pieces[i].key, b.pieces[i].key)));
  }
  for (std::size_t i = 0; i < a.sites.size(); i++)
  {
    CHECK((a.sites[i].x == b.sites[i].x && a.sites[i].in == b.sites[i].in &&
           a.sites[i].out == b.sites[i].out && same(a.sites[i].key, b.sites[i].key)));
  }
  SegmentGrid grid(all_segments, whole.geometry.g.R);
  CHECK_THROWS_AS(grid.Renumber(std::vector<std::int32_t>{1, 0}), std::logic_error);
  if (!grid.Segments().empty())
  {
    CHECK_THROWS_AS(grid.Renumber(std::vector<std::int32_t>{}), std::logic_error);
  }
}

TEST_CASE(
    "IdentificationV2 serving THE CUT'S SAMPLES RELEASED after the last ledger: their "
    "lists freed, the rest kept, and a ledger of released cells stopped on every rank",
    "[identificationv2][Serial][Parallel]")
{
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  int bottom = -1;
  const auto mesh = CellsTetBox(world, bottom);
  REQUIRE(bottom > 0);
  auto entries = CellsEntries();
  entries[0].attributes = entries[1].attributes = {bottom};
  const auto in = CellsRoot();
  SurfaceCells cells = CutSurfaceCells(world, *mesh, entries, 2, 1.0, root ? &in : nullptr,
                                       root ? nullptr : mesh.get());
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier classify(cells.geometry, cells.grid, t, held, owner_row, 1.0);
  const SurfaceDensity density = [](std::int32_t, std::size_t, int, const Point3 &)
  { return 1.0; };
  const auto before = ServingCellLedgers(world, cells, classify, 1, density);
  const std::size_t elements = cells.boundary_elements.size();
  const std::size_t segments = cells.geometry.g.segments.size();
  ReleaseCutSamples(cells);
  const OwnerCellsResult &res = cells.result;
  CHECK(cells.samples_released);
  CHECK((res.samples.capacity() == 0 && res.frames.capacity() == 0 &&
         res.roots.capacity() == 0 && res.sample_off.capacity() == 0 &&
         res.frame_off.capacity() == 0));
  CHECK(cells.boundary_elements.size() == elements);
  CHECK(cells.geometry.g.segments.size() == segments);
  CHECK(cells.entries.size() == entries.size());
  CHECK_THROWS(ServingCellLedgers(world, cells, classify, 1, density));
  CHECK(before.size() == 1);
}

TEST_CASE(
    "IdentificationV2 serving THE OWNER CLOSURE: a cover end nearest a segment beyond "
    "a process's grid is cut there, as the whole list cuts it",
    "[identificationv2][Serial][Parallel]")
{
  // h 0 (P5 row 1) gets a second span: chain 1 along y = 5 from x = 1 to 11.5 (one long
  // segment s'); its cover's ends (2, 0) and (3, 0) lie on its chain-0 segment s* ([2, 4]
  // at y = 0) and project inside s'. A process whose grid never meets s* (its elements near
  // y = 5 or x > 6) keeps s* by the owner closure alone; without it the ends are cut on s',
  // and the device pieces and cells differ from the whole list's with no stop.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  int bottom = -1;
  const auto mesh = CellsTetBox(world, bottom, 8);
  REQUIRE(bottom > 0);
  auto entries = CellsEntries();
  entries[0].attributes = entries[1].attributes = {bottom};
  auto in = CellsRoot();
  KeptChain far;
  far.x = {{1.0, 5.0, 0.0}, {11.5, 5.0, 0.0}};
  far.xi = {0.0, 10.5};
  far.length = 10.5;
  far.n_metal = {{0.0, 1.0, 0.0}};
  in.chains.push_back(far);
  in.owners[1].spans.push_back({1, 0.0, 10.5});
  const SurfaceCells cut =
      CutSurfaceCells(world, *mesh, entries, 2, 1.0, root ? &in : nullptr, mesh.get());
  const SurfaceCells whole =
      CutSurfaceCells(world, *mesh, entries, 2, 1.0, root ? &in : nullptr, nullptr);
  const auto &kept = cut.geometry.segment_global;
  std::int64_t star = -1;  // s*: h 0's chain-0 segment [2, 4]
  for (std::size_t s = 0; s < whole.geometry.g.segments.size(); s++)
  {
    const OwnerSegment &q = whole.geometry.g.segments[s];
    star =
        (q.chain == 0 && q.t0 == 2.0 && q.t1 == 4.0) ? static_cast<std::int64_t>(s) : star;
  }
  REQUIRE(star >= 0);
  bool in_grid = false, in_kept = false;
  for (const std::int32_t k : cut.grid.Segments())
  {
    in_grid = in_grid || (!kept.empty() && kept.at(static_cast<std::size_t>(k)) == star);
  }
  for (const std::int32_t k : kept)
  {
    in_kept = in_kept || k == star;
  }
  double closure_only = (!kept.empty() && in_kept && !in_grid) ? 1.0 : 0.0,
         beyond_grid = (!kept.empty() && !in_grid) ? 1.0 : 0.0;
  Mpi::GlobalMax(1, &closure_only, world);
  Mpi::GlobalMax(1, &beyond_grid, world);
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier mine(cut.geometry, cut.grid, t, held, owner_row, 1.0);
  const CellClassifier all(whole.geometry, whole.grid, t, held, owner_row, 1.0);
  const DevicePieces a =
      DevicePiecesOf(cut.geometry, t, held, owner_row, mine, 1.0, mesh.get());
  const DevicePieces b =
      DevicePiecesOf(whole.geometry, t, held, owner_row, all, 1.0, mesh.get());
  bool same_pieces = a.pieces.size() == b.pieces.size() && a.sites.size() == b.sites.size();
  for (std::size_t i = 0; same_pieces && i < a.pieces.size(); i++)
  {
    same_pieces = a.pieces[i].segment == b.pieces[i].segment &&
                  a.pieces[i].first == b.pieces[i].first &&
                  a.pieces[i].last == b.pieces[i].last;
  }
  const std::vector<std::uint8_t> served(9, 1);
  const DeviceCells ca = DeviceCellsAt(a, mine, t, served, 0),
                    cb = DeviceCellsAt(b, all, t, served, 0);
  bool same_cells = ca.segments.size() == cb.segments.size();
  for (std::size_t i = 0; same_cells && i < ca.segments.size(); i++)
  {
    same_cells = ca.segments[i].slot == cb.segments[i].slot &&
                 ca.segments[i].first == cb.segments[i].first &&
                 ca.segments[i].direction == cb.segments[i].direction;
  }
  CHECK(same_pieces);
  CHECK(same_cells);
  if (Mpi::Size(world) >= 4)  // the power: some process holds s* by the closure alone (at 2
  {                           // and 3 processes every process's grid meets s*)
    CHECK(closure_only == 1.0);
    CHECK(beyond_grid == 1.0);
  }
}

TEST_CASE(
    "IdentificationV2 serving A KEPT LIST ASKED FOR ANOTHER MESH: the device pieces of "
    "segments kept for one mesh stop by name for another mesh or for none",
    "[identificationv2][Serial][Parallel]")
{
  // The cut with the pieces' mesh on every rank records that mesh: its device pieces for
  // that mesh are formed; for another mesh (a second copy of the box) or for none they stop
  // by name wherever segments were kept, and the drivers' stop tells every rank; the whole
  // list's pieces are formed for any mesh.
  const MPI_Comm world = MPI_COMM_WORLD;
  const bool root = Mpi::Root(world);
  int bottom = -1, other_bottom = -1;
  const auto mesh = CellsTetBox(world, bottom);
  const auto other = CellsTetBox(world, other_bottom);
  REQUIRE(bottom > 0);
  auto entries = CellsEntries();
  entries[0].attributes = entries[1].attributes = {bottom};
  const auto in = CellsRoot();
  const SurfaceCells cut =
      CutSurfaceCells(world, *mesh, entries, 2, 1.0, root ? &in : nullptr, mesh.get());
  const SurfaceCells whole =
      CutSurfaceCells(world, *mesh, entries, 2, 1.0, root ? &in : nullptr, nullptr);
  CHECK(cut.geometry.segments_cut_for == mesh.get());
  CHECK(whole.geometry.segments_cut_for == nullptr);
  const HandOver h = CellsHandOver();
  const RouteHandOver held(h);
  CellClassTable t =
      root ? CellClassTableOf(h, CellsStations(h), CellsPlan(), CellsServed(), 2)
           : CellClassTable{};
  BroadcastCellClassTable(world, t);
  const std::vector<std::int64_t> owner_row = {1, 2, 3};
  const CellClassifier mine(cut.geometry, cut.grid, t, held, owner_row, 1.0);
  const CellClassifier all(whole.geometry, whole.grid, t, held, owner_row, 1.0);
  const auto stop = [&](const SurfaceCells &c, const CellClassifier &classify,
                        const mfem::ParMesh *cut_for) -> std::string
  {
    try
    {
      DevicePiecesOf(c.geometry, t, held, owner_row, classify, 1.0, cut_for);
    }
    catch (const std::exception &e)
    {
      return e.what();
    }
    return {};
  };
  const bool kept = !cut.geometry.segment_global.empty();
  const std::string name = "the kept segments were cut for another mesh";
  CHECK(stop(cut, mine, mesh.get()).empty());
  CHECK((stop(cut, mine, other.get()).find(name) != std::string::npos) == kept);
  const std::string for_none = stop(cut, mine, nullptr);
  CHECK((for_none.find(name) != std::string::npos) == kept);
  CHECK(stop(whole, all, other.get()).empty());
  CHECK(stop(whole, all, nullptr).empty());
  double kept_somewhere = kept ? 1.0 : 0.0;
  Mpi::GlobalMax(1, &kept_somewhere, world);
  CHECK(kept_somewhere == 1.0);
  CHECK_THROWS_AS(StopOnAnyRank(world, for_none), std::runtime_error);
}
