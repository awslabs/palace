// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "cutcellruletesting.hpp"
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2cellread.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2maxwellfeet.hpp"
#include "models/identificationv2maxwellsolve.hpp"
#include "models/identificationv2maxwelltotals.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/iodata.hpp"
#include "utils/units.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

// THE SHARED METAL FIXTURE and the seam's held route (the preflight test's helpers' form).
std::filesystem::path FixtureDir(const std::string &name)
{
  return std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

struct HeldSeam
{
  IoData iodata;
  std::unique_ptr<mfem::ParMesh> mesh;
  std::shared_ptr<const ServingRoute> route;
};

// The seam's pass on fixture `name` at L_c = 3.8 um (the preflight pass: the route returned
// at either run kind), its mesh and IoData kept.
HeldSeam SeamHeld(const std::string &name, const std::filesystem::path &out,
                  const Version4Run &version4)
{
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  request.preflight_only = true;
  HeldSeam held{IoData(Units(1.0, 1.0)), nullptr, nullptr};
  IoData &iodata = held.iodata;
  const nlohmann::json config =
      nlohmann::json::parse(std::ifstream(FixtureDir(name) / "config.json"));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    auto &m = iodata.domains.materials.emplace_back();
    m.attributes = material["Attributes"].get<std::vector<int>>();
    m.epsilon_r.s.fill(material["Permittivity"].get<double>());
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.units = Units(1.0e-6, 3.8e-6);
  iodata.model.mesh = (FixtureDir(name) / "mesh.msh2").string();
  iodata.problem.output = out.string();
  mfem::Mesh serial(iodata.model.mesh);
  held.mesh = std::make_unique<mfem::ParMesh>(MPI_COMM_WORLD, serial);
  held.route = RouteIdentification(request, iodata, *held.mesh,
                                   {1.9 / 3.8, 1.9, profile, "um"}, &version4);
  return held;
}

// THE RUN'S INPUTS (W6a's case's form): an MA and an SA entry on the fixture's metal, eps
// 2, a density of the entry, the field and the point; at a Maxwell run the density of part
// 2 F + p is field F's (both parts carry one field: the whole field's is then F's exactly).
SolvedRun RunOf(const HeldSeam &seam, double volt, double joule, bool maxwell)
{
  SolvedRun run;
  for (const auto type : {InterfaceDielectric::MA, InterfaceDielectric::SA})
  {
    owners::TargetEntry &e = run.entries.emplace_back();
    e.index = static_cast<int>(run.entries.size()), e.type = static_cast<int>(type);
    e.attributes = seam.iodata.boundaries.pec.attributes;
    std::sort(e.attributes.begin(), e.attributes.end());
  }
  run.density_degree = owners::DensityDegree(seam.iodata);
  run.um_per_unit = seam.iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1e6;
  run.nm_per_unit = 1000.0 * run.um_per_unit;
  run.density = [maxwell](std::int32_t e, std::size_t f, int, const Point3 &x)
  {
    const double F = static_cast<double>(maxwell ? f / 2 : f);
    return 1.0 + 0.25 * F + 0.125 * e + 0.0625 * x[0];
  };
  run.epsilon = [](int, mfem::DenseMatrix &eps)
  {
    eps.SetSize(3);
    eps = 0.0;
    eps(0, 0) = eps(1, 1) = eps(2, 2) = 2.0;
  };
  run.volt = volt, run.joule = joule;
  const double R_um = 1.9, R = R_um / run.um_per_unit;
  run.settings.models.t_um = kMatchingToleranceR * R_um;
  run.settings.models.length_scale = 1.0 / run.um_per_unit;
  run.settings.models.walk.tau = kInFaceToleranceOverR * R;
  run.settings.models.walk.delta_out = kDeltaOutOverR * R;
  run.settings.order = 2, run.settings.R_um = R_um;
  return run;
}

// Field F's potential in volts (order 2) and its raw energies in Palace's units.
double PotentialOf(const mfem::Vector &x, int F, double volt)
{
  return volt * (0.5 + 0.25 * x(0) - 0.125 * F * x(1));
}
std::vector<double> RawEntryOf(int F, std::size_t entries)
{
  std::vector<double> raw(entries);
  for (std::size_t e = 0; e < entries; e++)
  {
    raw[e] = 2.0 + static_cast<double>(e) + 0.5 * F;
  }
  return raw;
}

// THE ELECTROSTATIC SERVING AFTER THE SOLVE of the two potentials (W6a).
ServedSolve ServeElectrostatic(HeldSeam &seam, const PlacingSettings &placing = {})
{
  mfem::H1_FECollection fec(2, seam.mesh->Dimension());
  mfem::ParFiniteElementSpace fes(seam.mesh.get(), &fec);
  SolvedRun run = RunOf(seam, 1.0, 1.0, false);
  run.placing = placing;
  std::vector<std::unique_ptr<mfem::ParGridFunction>> phi;
  std::vector<SolvedPart> parts;
  for (int F = 0; F < 2; F++)
  {
    auto &p = phi.emplace_back(std::make_unique<mfem::ParGridFunction>(&fes));
    mfem::FunctionCoefficient c([F](const mfem::Vector &x)
                                { return PotentialOf(x, F, 1.0); });
    p->ProjectCoefficient(c);
    parts.push_back({p.get(), 10.0 + F, RawEntryOf(F, run.entries.size())});
  }
  return ServeSolvedRun(*seam.mesh, *seam.route, parts, run);
}

// THE SAME POTENTIALS WRITTEN AS MAXWELL FIELDS (MX5a): E_F = -grad V_F on Nedelec order 2
// (V_F linear: a constant field, projected exactly), both parts E_F (the whole field's
// time-average weight 1/2 then gives F's own energies exactly); volts per mesh unit times
// `volt`; the same raw energies and density at (volt, joule).
MaxwellServedSolve ServeMaxwell(HeldSeam &seam, double volt, double joule,
                                const PlacingSettings &placing = {})
{
  mfem::ND_FECollection nd(2, seam.mesh->Dimension());
  mfem::ParFiniteElementSpace fes(seam.mesh.get(), &nd);
  SolvedRun run = RunOf(seam, volt, joule, true);
  run.placing = placing;
  std::vector<std::unique_ptr<mfem::ParGridFunction>> E;
  std::vector<MaxwellSolvedField> fields;
  for (int F = 0; F < 2; F++)
  {
    auto &p = E.emplace_back(std::make_unique<mfem::ParGridFunction>(&fes));
    mfem::Vector g(3);
    g(0) = -0.25 * volt, g(1) = 0.125 * F * volt, g(2) = 0.0;
    mfem::VectorConstantCoefficient c(g);
    p->ProjectCoefficient(c);
    fields.push_back({p.get(), p.get(), 10.0 + F, RawEntryOf(F, run.entries.size())});
  }
  WalkMesh walk(*seam.mesh);
  const MaxwellFeet feet;  // the tree store's walls hold no far face
  return ServeMaxwellSolvedRun(*seam.mesh, *seam.route, fields, run, walk, feet);
}

}  // namespace

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 Maxwell solve MXT-10 A POTENTIAL WRITTEN AS A MAXWELL FIELD: the "
    "electrostatic serving after the solve on the seam's route, the tree's built store "
    "and an empty index; the units by powers of two; a field without its parts refused "
    "(MX5a)",
    "[identificationv2][Serial][Parallel]")
{
  const std::filesystem::path built = std::filesystem::path(PALACE_TEST_DATA_DIR) /
                                      "identificationv2" / "p6" / "store-built";
  const auto empty = temp_dir / "store-empty";  // the designer's first run: no row
  std::filesystem::create_directories(empty);
  {
    nlohmann::json index =
        nlohmann::json::parse(std::ifstream(built / "process-library.json"));
    index["Entries3D"] = nlohmann::json::array(),
    index["Sections"] = nlohmann::json::array();
    std::ofstream(empty / "process-library.json") << index.dump(2);
  }
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  for (const auto &store : {built, empty})
  {
    INFO(store.filename().string());
    const Version4Run es_run{store, StoreRunKind::kElectrostatic};
    const Version4Run mx_run{store, StoreRunKind::kMaxwell};
    HeldSeam es = SeamHeld("M1", temp_dir / ("es-" + store.filename().string()), es_run);
    HeldSeam mx = SeamHeld("M1", temp_dir / ("mx-" + store.filename().string()), mx_run);
    REQUIRE((es.route != nullptr && mx.route != nullptr));
    if (store == built)  // A FIELD WITHOUT ITS IMAGINARY PART: refused on every rank
    {
      const SolvedRun run = RunOf(mx, 1.0, 1.0, true);
      const MaxwellSolvedField bad[1] = {{nullptr, nullptr, 1.0, {0.0, 0.0}}};
      WalkMesh walk(*mx.mesh);
      CHECK_THROWS_AS(
          ServeMaxwellSolvedRun(*mx.mesh, *mx.route, bad, run, walk, MaxwellFeet{}),
          std::invalid_argument);
    }
    const ServedSolve a = ServeElectrostatic(es);
    const MaxwellServedSolve b = ServeMaxwell(mx, 1.0, 1.0);
    const MaxwellServedSolve four = ServeMaxwell(mx, 2.0, 4.0);
    // Per field on every rank: the sections' scale and the 3D A_max; no foot in this store.
    REQUIRE((b.scales.size() == 2 && b.amax.size() == 2));
    CHECK((b.feet_off_metal == 0.0 && b.feet_beyond_thickness == 0.0));
    for (std::size_t F = 0; F < 2; F++)
    {
      CHECK(b.scales[F].scale >= b.amax[F]);
      CHECK(four.scales[F].scale == 2.0 * b.scales[F].scale);
    }
    REQUIRE(a.parts.size() == (root ? 2u : 0u));
    REQUIRE(b.solve.parts.size() == a.parts.size());
    REQUIRE(four.solve.parts.size() == a.parts.size());
    CHECK(b.solve.records.size() == a.records.size());  // one record a (whole) field
    // Nothing served at either route (the tree's fixtures serve no 3D model at the seam on
    // a mesh, W6a): the Maxwell form gives the electrostatic totals and rows BIT FOR BIT; a
    // served piece's energies by the walls' line integrals: to 1e-9 of the scale.
    std::size_t served = 0;
    for (const auto *list : {&a.records, &b.solve.records})
    {
      for (const ServedRecord &k : *list)
      {
        served += RecordServed(k.record) ? 1 : 0;
      }
    }
    const double bar = served == 0 ? 0.0 : 1e-9;
    const auto within = [bar](double x, double y, double scale)
    { return std::abs(x - y) <= bar * std::abs(scale); };
    for (std::size_t F = 0; F < a.parts.size(); F++)
    {
      INFO("field " << F);
      const auto &x = a.parts[F], &y = b.solve.parts[F], &z = four.solve.parts[F];
      CHECK(y.totals.raw_total == 10.0 + F);
      CHECK(y.totals.raw_total == x.totals.raw_total);
      CHECK(
          within(y.totals.consistent_total, x.totals.consistent_total, x.totals.raw_total));
      CHECK(y.totals.covered_share == x.totals.covered_share);
      CHECK(y.boundary_wedges == x.boundary_wedges);
      // THE UNITS: the field twice as large in volts and a joule four times: every energy
      // four times, bit for bit (powers of two are exact); every share the same.
      CHECK(z.totals.raw_total == 4.0 * y.totals.raw_total);
      CHECK(z.totals.consistent_total == 4.0 * y.totals.consistent_total);
      CHECK(z.totals.covered_share == y.totals.covered_share);
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        INFO("type " << T);
        const double N = x.totals.near_edge[T];
        CHECK(y.totals.raw[T] == x.totals.raw[T]);
        CHECK(within(y.totals.near_edge[T], N, N));
        CHECK(within(y.totals.corrected[T], x.totals.corrected[T], N));
        CHECK(z.totals.raw[T] == 4.0 * y.totals.raw[T]);
        CHECK(z.totals.near_edge[T] == 4.0 * y.totals.near_edge[T]);
        CHECK(z.totals.corrected[T] == 4.0 * y.totals.corrected[T]);
        CHECK((T == 1) == (y.totals.near_edge[T] == 0.0));  // the cut reached MA and SA
        if (store == empty)  // THE FIRST RUN: nothing served, the raw total bit for bit
        {
          CHECK(y.totals.corrected[T] == y.totals.raw[T]);
        }
      }
      CHECK(y.totals.raw_by_word.size() == x.totals.raw_by_word.size());
      for (std::size_t e = 0; e < y.check.l3_residual.size(); e++)
      {
        CHECK(y.check.l3_residual[e] <= y.check.l3_bar[e]);
      }
      REQUIRE(y.rows.rows.size() == x.rows.rows.size());
      for (std::size_t r = 0; r < y.rows.rows.size(); r++)
      {
        CHECK(y.rows.rows[r].word == x.rows.rows[r].word);
        CHECK(y.rows.rows[r].raw == x.rows.rows[r].raw);
        CHECK(
            within(y.rows.rows[r].corrected, x.rows.rows[r].corrected, x.rows.rows[r].raw));
        CHECK(z.rows.rows[r].corrected == 4.0 * y.rows.rows[r].corrected);
      }
      CHECK(within(y.ma.graded, x.ma.graded, x.ma.graded));
      CHECK(z.ma.graded == 4.0 * y.ma.graded);
    }
    CHECK((store != empty || served == 0));
    Mpi::Print(MPI_COMM_WORLD,
               "MXT-10 {}: {} owners and {} runs handed; {} whole-field records, {} served "
               "at both routes; field 0's scale {:.6e}, 3D A_max {:.6e}\n",
               store.filename().string(), mx.route->handover.OwnerCount(),
               mx.route->handover.RunCount(), b.solve.records.size(), served,
               b.scales[0].scale, b.amax[0]);
  }
}

TEST_CASE("IdentificationV2 Maxwell solve MXT-11 THE DEVICE CELLS' RULES ONCE A GEOMETRY: "
          "three modes on one cut and a fourth on another, every record bit for bit as "
          "on its own cells (rulings WM-R20, WM-R21)",
          "[identificationv2][Serial][Parallel]")
{
  // Four whole fields on Nedelec order 2 of the unit cube (48 tetrahedra), each part a
  // field of its own: fields 0, 1, 2 on one cut (two slots; field F's slots moved up by 10
  // F, an order-kept relabelling; its own records 2 F, 2 F + 1), field 3's first segment
  // moved: the rules formed twice (fields 0 and 3); every record's cell energy, bar, D and
  // flag BIT FOR BIT those of DeviceCellEnergies on the field's own cells (the rules
  // rebuilt a field); the wedges a field; a throw of one field's cells on the root alone
  // told on every rank; a field without its imaginary part refused.
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  mfem::Mesh serial =
      mfem::Mesh::MakeCartesian3D(2, 2, 2, mfem::Element::TETRAHEDRON, 1.0, 1.0, 1.0);
  mfem::ParMesh mesh(comm, serial);
  mfem::ND_FECollection fec(2, 3);
  mfem::ParFiniteElementSpace nd(&mesh, &fec);
  std::vector<std::unique_ptr<mfem::ParGridFunction>> E;
  std::vector<MaxwellSolvedField> fields;
  for (int F = 0; F < 4; F++)
  {
    for (int p = 0; p < 2; p++)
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
  std::vector<DeviceCells> cells(4);
  for (int F = 0; F < 4; F++)
  {
    DeviceCells &c = cells[F];
    c.segments = {{10 * F, {0.0, 0.3, 0.45}, {1.0, 0.0, 0.0}},
                  {10 * F + 1, {0.0, 0.75, 0.6}, {1.0, 0.0, 0.0}}};
    c.slots = {10 * F, 10 * F + 1}, c.record = {2 * F, 2 * F + 1};
    c.radius = 0.35, c.tie_tolerance = 1e-12, c.boundary_wedges = 7 + F;
  }
  cells[3].segments[0].first[1] = 0.32;  // another cut
  REQUIRE(SameCellGeometry(cells[0], cells[2]));
  REQUIRE(!SameCellGeometry(cells[0], cells[3]));
  std::vector<ServedRecord> mine;
  for (int k = 0; root && k < 8; k++)
  {
    ServedRecord &r = mine.emplace_back();
    r.record.field.field = k / 2;
    r.cell_word = (k % 3 == 0) ? kCellReadWord : "D-ABSENT";
  }
  std::vector<ServedRecord> apart = mine, together = mine;
  for (std::size_t F = 0; F < 4; F++)
  {
    identv2::testing::DeviceCellEnergies(nd,
                                         MaxwellCellIntegrand(*fields[F].re, *fields[F].im),
                                         eps, cells[F], 3.0, F, apart);
  }
  const auto cells_of = [&cells](std::size_t F) { return cells.at(F); };
  const MaxwellDeviceCellCounts n =
      MaxwellDeviceCellEnergies(comm, fields, cells_of, eps, 3.0, together);
  CHECK(n.rule_builds == 2);
  CHECK(n.boundary_wedges == std::vector<std::int64_t>{7, 8, 9, 10});
  for (std::size_t k = 0; k < mine.size(); k++)
  {
    INFO("record " << k);
    const OwnerRecord &a = apart[k].record, &b = together[k].record;
    CHECK((apart[k].cell_device_evaluated && together[k].cell_device_evaluated));
    CHECK((a.cell_device > 0.0 && a.cell_bar >= 0.0));
    CHECK((b.cell_device == a.cell_device && b.cell_bar == a.cell_bar &&
           b.cell_device_d == a.cell_device_d));
    CHECK(b.cell_device_d == ((k % 3 == 0) ? b.cell_device : 0.0));
  }
  // The fields differ on the one cut (each record its own field's energy).
  CHECK((!root || (apart[0].record.cell_device != apart[2].record.cell_device &&
                   apart[2].record.cell_device != apart[4].record.cell_device)));
  std::vector<ServedRecord> stopped = mine;
  const auto planted = [&cells, root](std::size_t F) -> DeviceCells
  {
    if (F == 1 && root)
    {
      throw std::runtime_error("a planted defect");
    }
    return cells.at(F);
  };
  CHECK_THROWS_AS(MaxwellDeviceCellEnergies(comm, fields, planted, eps, 3.0, stopped),
                  std::runtime_error);
  std::vector<MaxwellSolvedField> half = fields;
  half[2].im = nullptr;
  CHECK_THROWS_AS(MaxwellDeviceCellEnergies(comm, half, cells_of, eps, 3.0, stopped),
                  std::invalid_argument);
}

// THE BOXES' COLUMNS (ruling WM-R58 m2): one boxed target entry (slot n + b = 3 of two
// entries, b = 1); two whole fields, records 0 and 1 of field 0 and record 2 of field 1;
// field 0's ledger holds records 0 and 1 in the box, field 1's record 2: each record's
// column value comes from its OWN field's ledger (field 0's read for field 1, or one
// ledger for every field, fails); a label of a ledger that is not a record of its field
// throws.
TEST_CASE("IdentificationV2 Maxwell solve THE BOXES' COLUMNS: each record's box energy "
          "from its own field's ledger",
          "[identificationv2][Serial]")
{
  std::vector<owners::TargetEntry> entries(2);
  entries[0].index = 5, entries[1].index = 6, entries[1].boxed = true;
  std::vector<ServedRecord> records(3);
  records[0].record.field.field = 0, records[1].record.field.field = 0;
  records[2].record.field.field = 1;
  const int s = owners::ScaleExponent(8.0);
  std::vector<owners::CellLedger> ledgers(2, owners::CellLedger(s, s));
  ledgers[0].AddTerm(3, 0, 0, 1.5);
  ledgers[0].AddTerm(3, 1, 0, 0.25);
  ledgers[1].AddTerm(3, 2, 0, 2.5);
  ledgers[1].AddTerm(2, 2, 0, 7.0);  // the whole's slot: not the box's
  ServedSolve solve;
  solve.parts.resize(2);  // the rows' served energy given to the box (WR-R42): row b = 1
  for (auto &part : solve.parts)
  {
    part.rows.rows.resize(2);
  }
  solve.parts[0].rows.rows[1].box_served = {{1, 0.125}};
  solve.parts[1].rows.rows[1].box_served = {{2, 2.25}};
  ServedSolve wrong = solve;
  MaxwellBoxColumns(entries, ledgers, records, solve);
  REQUIRE(solve.boxed_entries == std::vector<int>{6});
  REQUIRE(solve.box_thin.size() == 1);
  CHECK(solve.box_thin[0] == std::vector<double>{1.5, 0.25, 2.5});
  REQUIRE(solve.box_served.size() == 1);
  CHECK(solve.box_served[0] == std::vector<double>{0.0, 0.125, 2.25});
  ledgers[1].AddTerm(3, 1, 0, 1.0);  // field 1's ledger names a record of field 0
  CHECK_THROWS_AS(MaxwellBoxColumns(entries, ledgers, records, wrong), std::logic_error);
}

// THE PREMISE NUMBERS (M1 MAJOR-2 step 1, ruling WM-R57; MINORS-OWED 213): two whole
// fields; owner 4's 3D record (OwnerList row 17; served at field 0, CONDUCTORS at field 1),
// owner 9's section run 2 (served at both), owner 17's 3D record (OwnerList row 4, served
// at field 0, not read); the 3D rows (OwnerList row, field, r, reading over its own scale,
// Im share) and the runs' rows give each record its residual and departure BY ITS ROW,
// never by its owner (the re-check's MAJOR-1: owner != row on every record), a record
// without numbers NaN and counted, and each field the largest over its SERVED records only
// (a CONDUCTORS record carries its numbers, not counted); a row not whole, a field out of
// range, or two rows of one OwnerList row and field throw.
TEST_CASE(
    "IdentificationV2 Maxwell solve THE PREMISE NUMBERS: each record's residual and "
    "reading over its own wall scale by its OwnerList row, each field's served largest",
    "[identificationv2][Serial]")
{
  std::vector<ServedRecord> records(6);
  for (int F = 0; F < 2; F++)
  {
    auto &a = records[2 * F].record;
    a.owner = 4, a.row = 17, a.field.field = F, a.by = ServedBy::kStoredModel;
    a.word = (F == 1) ? std::string(kConductorsWord) : std::string();
    auto &b = records[2 * F + 1];
    b.run = 2, b.record.owner = 9, b.record.row = 30, b.record.field.field = F;
    b.record.by = ServedBy::kSectionOwner;
  }
  auto &c = records[4].record;
  c.owner = 17, c.row = 4, c.field.field = 0, c.by = ServedBy::kStoredModel;
  c.served[0] = 0.5;
  // An owner NOT PLACED at field 0 (raw, its word) on OwnerList row 17, whose stored model
  // a batch placed for field 1: the row's field-0 read is not its own: NaN, as alone.
  auto &d = records[5].record;
  d.owner = 40, d.row = 17, d.field.field = 0, d.by = ServedBy::kRaw;
  d.word = kNotPlacedWord, d.thin[0] = 0.25;
  const std::vector<double> own = {17, 0, 3.0e-3, 0.011, 0.25, 17, 1, 5.0e-3, 0.07, 0.5};
  records[0].record.served[0] = 1.0, records[1].record.served[0] = 2.0;  // WM-R63's share
  records[2].record.served[0] = 8.0, records[3].record.served[0] = 4.0;
  std::vector<MaxwellRunCheck> runs(2);
  runs[0].run = 2, runs[0].field = 0, runs[0].misclosure_own = 2.0e-4;
  runs[0].reading_own = 0.004;
  runs[1].run = 2, runs[1].field = 1, runs[1].misclosure_own = 6.0e-4;
  runs[1].reading_own = 0.03;
  const auto p = MaxwellPremiseOf(own, runs, records, 2);
  REQUIRE(p.size() == 2);
  CHECK((records[0].record.residual == 3.0e-3 && records[0].record.departure == 0.011));
  CHECK((records[2].record.residual == 5.0e-3 && records[2].record.departure == 0.07));
  CHECK((records[1].record.residual == 2.0e-4 && records[1].record.departure == 0.004));
  CHECK((records[3].record.residual == 6.0e-4 && records[3].record.departure == 0.03));
  CHECK((p[0].loop_residual == 3.0e-3 && p[0].imaginary_share == 0.25));
  CHECK((p[0].misclosure_own == 2.0e-4 && p[0].reading_own == 0.011));
  CHECK((p[1].loop_residual == 0.0 && p[1].imaginary_share == 0.0));  // CONDUCTORS
  CHECK((p[1].misclosure_own == 6.0e-4 && p[1].reading_own == 0.03));
  // The served energy and its part beyond the bar over the own scale (WM-R63): field 0's
  // records within it (0.011, 0.004) and owner 17's unread record in the served energy;
  // field 1's section run beyond (0.03), its CONDUCTORS record not served.
  CHECK((p[0].served[0] == 3.5 && p[0].served_beyond[0] == 0.0));
  CHECK((p[1].served[0] == 4.0 && p[1].served_beyond[0] == 4.0));
  CHECK((std::isnan(c.residual) && std::isnan(c.departure)));  // NaN, never 0
  CHECK((std::isnan(d.residual) && std::isnan(d.departure)));  // not placed: NaN
  CHECK((p[0].unread == 1.0 && p[1].unread == 0.0));
  const std::vector<double> torn = {17, 0, 3.0e-3, 0.011};
  CHECK_THROWS_AS(MaxwellPremiseOf(torn, runs, records, 2), std::logic_error);
  const std::vector<double> beyond = {17, 2, 3.0e-3, 0.011, 0.25};
  CHECK_THROWS_AS(MaxwellPremiseOf(beyond, runs, records, 2), std::logic_error);
  const std::vector<double> twice = {17, 0, 3.0e-3, 0.011, 0.25, 17, 0, 1.0, 1.0, 1.0};
  CHECK_THROWS_AS(MaxwellPremiseOf(twice, runs, records, 2), std::logic_error);
  // MINOR-A of the second re-check: a read with no own wall scale (the 3D read's reading
  // over a scale 0 is NaN in MaxwellOwnReadingsOnRoot; a section run whose stations hold
  // no wall scale keeps NaN in FinishMaxwellSections) has no numbers: NaN in both, unread.
  const double nan = MaxwellRunCheck::kNaN;
  const std::vector<double> scaleless = {17, 0, 3.0e-3, nan,  0.25,
                                         17, 1, 5.0e-3, 0.07, 0.5};
  runs[0].misclosure_own = nan, runs[0].reading_own = nan;
  const auto q = MaxwellPremiseOf(scaleless, runs, records, 2);
  CHECK(
      (std::isnan(records[0].record.residual) && std::isnan(records[0].record.departure)));
  CHECK(
      (std::isnan(records[1].record.residual) && std::isnan(records[1].record.departure)));
  CHECK(q.at(0).unread == 3.0);  // owner 4's, run 2's and owner 17's records at field 0
  CHECK((q.at(0).loop_residual == 0.0 && q.at(0).reading_own == 0.0));
  CHECK((q.at(1).unread == 0.0 && q.at(1).reading_own == 0.03));
}

// A FIELD'S SERVING DOES NOT DEPEND ON ITS BATCH-MATES (rulings WM-R58 MAJOR-1, MAJOR-2;
// the class table a field at a time, batches of at most 16): on the seam's route with the
// tree's built store, MXT-10's two potentials written as Maxwell fields, field F of
// pattern F mod 2, served in batches of 1, 3 and 9 fields: every field's totals, rows and
// record count are those of its pattern served alone, bit for bit.
TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 Maxwell solve MXT-14 ONE FIELD AS IN ANY BATCH: 1, 3 and 9 "
    "fields give each field its own totals",
    "[identificationv2][Serial][Parallel]")
{
  const std::filesystem::path built = std::filesystem::path(PALACE_TEST_DATA_DIR) /
                                      "identificationv2" / "p6" / "store-built";
  const Version4Run mx_run{built, StoreRunKind::kMaxwell};
  HeldSeam mx = SeamHeld("M1", temp_dir / "mx-batches", mx_run);
  REQUIRE(mx.route != nullptr);
  mfem::ND_FECollection nd(2, mx.mesh->Dimension());
  mfem::ParFiniteElementSpace fes(mx.mesh.get(), &nd);
  SolvedRun run = RunOf(mx, 1.0, 1.0, true);
  // The fixture's density reads the field's index: here its pattern's (F mod 2), so that a
  // field's density is its pattern's at any place in a batch.
  run.density = [](std::int32_t e, std::size_t f, int, const Point3 &x)
  { return 1.0 + 0.25 * static_cast<double>((f / 2) % 2) + 0.125 * e + 0.0625 * x[0]; };
  const auto serve = [&](std::size_t n)
  {
    std::vector<std::unique_ptr<mfem::ParGridFunction>> E;
    std::vector<MaxwellSolvedField> fields;
    for (std::size_t F = 0; F < n; F++)
    {
      auto &p = E.emplace_back(std::make_unique<mfem::ParGridFunction>(&fes));
      mfem::Vector g(3);
      g(0) = -0.25, g(1) = 0.125 * static_cast<double>(F % 2), g(2) = 0.0;
      mfem::VectorConstantCoefficient c(g);
      p->ProjectCoefficient(c);
      const int pattern = static_cast<int>(F % 2);
      fields.push_back(
          {p.get(), p.get(), 10.0 + pattern, RawEntryOf(pattern, run.entries.size())});
    }
    WalkMesh walk(*mx.mesh);
    return ServeMaxwellSolvedRun(*mx.mesh, *mx.route, fields, run, walk, MaxwellFeet{});
  };
  const auto alone = serve(2);  // the two patterns, as MXT-10 serves them
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    serve(1), serve(3), serve(9);
    return;
  }
  REQUIRE(alone.solve.parts.size() == 2u);
  const auto records_of = [](const MaxwellServedSolve &s, std::size_t F)
  {
    std::size_t n = 0;
    for (const auto &r : s.solve.records)
    {
      n += (r.record.field.field == static_cast<std::int32_t>(F)) ? 1 : 0;
    }
    return n;
  };
  for (const std::size_t n : {1, 3, 9})
  {
    const auto batch = serve(n);
    REQUIRE(batch.solve.parts.size() == n);
    for (std::size_t F = 0; F < n; F++)
    {
      CAPTURE(n, F);
      const auto &a = alone.solve.parts[F % 2].totals, &b = batch.solve.parts[F].totals;
      CHECK((a.raw_total == b.raw_total && a.consistent_total == b.consistent_total));
      CHECK((a.raw == b.raw && a.corrected == b.corrected && a.near_edge == b.near_edge));
      CHECK(alone.solve.parts[F % 2].rows.rows.size() ==
            batch.solve.parts[F].rows.rows.size());
      CHECK(records_of(alone, F % 2) == records_of(batch, F));
      CHECK(alone.port_in_cell.at(F % 2) == batch.port_in_cell.at(F));
    }
  }
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 Maxwell solve THE STORED MODELS PLACED BY THE SOLVED FIELD on a plan "
    "without a 3D owner, the count lowered (the serving's argument) and the run's own: "
    "nothing decided or printed, every record and total the full serving's in both routes",
    "[identificationv2][Serial][Parallel]")
{
  const std::filesystem::path built = std::filesystem::path(PALACE_TEST_DATA_DIR) /
                                      "identificationv2" / "p6" / "store-built";
  HeldSeam es = SeamHeld("M1", temp_dir / "es", {built, StoreRunKind::kElectrostatic});
  HeldSeam mx = SeamHeld("M1", temp_dir / "mx", {built, StoreRunKind::kMaxwell});
  REQUIRE((es.route != nullptr && mx.route != nullptr));
  const PlacingSettings acting = {StoredModelPlacing::kByEnergy, {0.5, 1024, 0}};
  const PlacingSettings below = {StoredModelPlacing::kByEnergy, {}};  // the run's constants
  const ServedSolve full = ServeElectrostatic(es), placed = ServeElectrostatic(es, acting);
  const ServedSolve counted = ServeElectrostatic(es, below);
  const MaxwellServedSolve mfull = ServeMaxwell(mx, 1.0, 1.0);
  const MaxwellServedSolve mplaced = ServeMaxwell(mx, 1.0, 1.0, acting);
  REQUIRE(counted.parts.size() == full.parts.size());
  for (std::size_t F = 0; F < full.parts.size(); F++)  // fewer 3D owners than the count
  {
    CHECK(!counted.parts[F].placing.acted);
    CHECK(counted.parts[F].totals.corrected == full.parts[F].totals.corrected);
  }
  // The seam's plan on M1 gives no 3D owner (the tree's store serves none there): the
  // checks below read the fall-backs; with 3D owners they read the rule acting.
  const auto owners3d = full.plan.owners[static_cast<std::size_t>(ServedBy::kStoredModel)];
  CHECK(owners3d == 0);
  const auto key = [](const ServedRecord &s)
  { return std::tuple{s.record.owner, s.run, s.record.field.field}; };
  for (const auto &[a, b] :
       {std::pair{&full, &placed}, std::pair{&mfull.solve, &mplaced.solve}})
  {
    REQUIRE(b->parts.size() == a->parts.size());
    std::size_t acted = 0;
    for (std::size_t F = 0; F < a->parts.size(); F++)
    {
      CAPTURE(F);
      const auto &x = a->parts[F], &y = b->parts[F];
      acted += y.placing.acted ? 1 : 0;
      std::set<std::int64_t> not_placed;  // the owners raw under the word at F
      for (const ServedRecord &s : b->records)
      {
        if (s.record.field.field == static_cast<std::int32_t>(F) &&
            s.record.word == kNotPlacedWord)
        {
          CHECK((s.run < 0 && s.record.by == ServedBy::kRaw));
          not_placed.insert(s.record.owner);
        }
      }
      CHECK(static_cast<std::int64_t>(not_placed.size()) == y.placing.not_placed);
      CHECK((y.placing.acted ? y.placing.kept + y.placing.sampled + y.placing.not_placed
                             : 0) == (y.placing.acted ? y.placing.owners : 0));
      CHECK(y.totals.raw_by_word.count(kNotPlacedWord) == (y.placing.acted ? 1u : 0u));
      // A booked owner's records bit for bit; full = placed + the gains not placed.
      std::array<std::vector<double>, kServedTypes> sum;
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        sum[T] = {y.totals.corrected[T]};
      }
      for (const ServedRecord &s : a->records)
      {
        if (s.record.field.field != static_cast<std::int32_t>(F))
        {
          continue;
        }
        if (not_placed.count(s.record.owner) == 0)
        {
          const auto t = std::find_if(b->records.begin(), b->records.end(),
                                      [&](const auto &r) { return key(r) == key(s); });
          REQUIRE(t != b->records.end());
          CHECK((t->record.served == s.record.served && t->record.thin == s.record.thin));
          continue;
        }
        for (std::size_t T = 0; T < kServedTypes && RecordServed(s.record); T++)
        {
          sum[T].push_back(s.holds[T] ? s.record.served[T] : 0.0);
          sum[T].push_back(s.holds[T] ? -s.record.thin[T] : 0.0);
        }
      }
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        const double scale = std::abs(x.totals.corrected[T]) + x.totals.near_edge[T];
        CHECK(std::abs(owners::ExactSum(sum[T]) - x.totals.corrected[T]) <= 1e-13 * scale);
      }
    }
    CHECK(acted == (Mpi::Root(MPI_COMM_WORLD) && owners3d > 0 ? a->parts.size() : 0u));
  }
}
