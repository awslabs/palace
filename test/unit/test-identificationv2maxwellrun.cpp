// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2elementimage.hpp"
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2maxwellrun.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "test-helpers.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/labels.hpp"
#include "utils/units.hpp"

using namespace palace;
using namespace palace::identv2;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

// THE MAXWELL RUN'S INPUTS (MX5b): on the unit cube's top face (PEC, an MA entry), two
// fields of a Nedelec field E (Palace's units): F0 = (E, 2 E), F1 = (3 E, -E), each part
// given in volts. The density at part 2 F + p is Palace's interface coefficient of that
// part in Palace's units (the volt-scaled part's value over volt^2): F0's parts read 1 and
// 4 times E's, F1's 9 and 1 times; a field's two parts are held at once, a third part
// replaces the first; the run's settings and feet are the store's.
TEST_CASE("IdentificationV2 Maxwell run THE INPUTS: the density of each part in Palace's "
          "units, both parts of a field held at once, the settings and feet of the store",
          "[identificationv2][Serial][Parallel]")
{
  auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::TETRAHEDRON);
  int top = -1;
  mfem::Vector center(3);
  for (int be = 0; be < serial.GetNBE() && top < 0; be++)
  {
    auto *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), center);
    top = (std::abs(center(2) - 1.0) < 1e-12) ? serial.GetBdrAttribute(be) : -1;
  }
  REQUIRE(top > 0);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::ParMesh &pmesh = mesh.Get();
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.solver.order = 2;
  iodata.boundaries.pec.attributes = {top};
  config::InterfaceDielectricData data;
  data.attributes = {top};
  data.type = InterfaceDielectric::MA;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  config::BoundaryPostData post;  // Palace's operator's entry: no edge distances
  post.dielectric.emplace(1, data);
  data.edge_distances = {1.9};  // the identification's target (ConfiguredTargetInterfaces)
  iodata.boundaries.postpro.dielectric.emplace(1, data);
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = (std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                     "p6" / "store-built" / "process-library.json")
                        .string();
  request.developer = true;
  request.target_interfaces = {1};
  config::PeriodicBoundaryData periodic;
  config::MaterialData material;
  material.attributes = {1};
  MaterialOperator materials({material}, periodic, ProblemType::EIGENMODE, mesh);
  SurfacePostOperator surf(post, ProblemType::EIGENMODE, materials, h1_space, nd_space);
  const double volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  REQUIRE(std::abs(volt - 1.0) > 1.0e-3);  // the division by volt^2 is read
  GridFunction E(nd_space, false);
  mfem::VectorFunctionCoefficient linear(3,
                                         [](const mfem::Vector &x, mfem::Vector &e)
                                         {
                                           e.SetSize(3);
                                           e(0) = 0.5 * x(1);
                                           e(1) = 0.25 - x(0);
                                           e(2) = 1.0 + x(0);
                                         });
  E.Real().ProjectCoefficient(linear);
  E.Real().ExchangeFaceNbrData();
  std::vector<std::unique_ptr<mfem::ParGridFunction>> parts;
  for (const double c : {1.0, 2.0, 3.0, -1.0})
  {
    auto &part =
        *parts.emplace_back(std::make_unique<mfem::ParGridFunction>(&nd_space.Get()));
    part = E.Real();
    part *= c * volt;
  }
  const std::vector<MaxwellSolvedField> fields = {{parts[0].get(), parts[1].get()},
                                                  {parts[2].get(), parts[3].get()}};
  const LibraryProcess process =
      Version4Process(request, iodata.units.GetMeshLengthRelativeScale(), pmesh.GetComm());
  const MaxwellRunInputs inputs =
      MaxwellRunInputsOf(iodata, request, materials, surf, pmesh, fields, process);
  const SolvedRun &run = inputs.run;
  CHECK(run.options.run == StoreRunKind::kMaxwell);
  CHECK(run.volt == volt);
  REQUIRE(run.entries.size() == 1);
  CHECK(run.entries[0].index == 1);
  REQUIRE(process.profile);
  const PassRadius radius = PassRadiusOf(iodata, process);
  CHECK(run.settings.models.t_um == kMatchingToleranceR * radius.R_um);
  CHECK(run.settings.models.walk.delta_out == kDeltaOutOverR * radius.R);
  CHECK(inputs.feet.metal_attributes == std::vector<int>{top});
  CHECK(inputs.feet.metal_thickness == (*process.profile)[0]);
  CHECK(inputs.feet.delta_out == run.settings.models.walk.delta_out);
  CHECK(inputs.feet.length_scale == run.settings.models.length_scale);
  // Palace's coefficient on E itself, at the top face's element centres.
  auto reference = surf.eps_surfs.at(1).GetUnfilteredCoefficient(E, nullptr, materials);
  std::vector<std::pair<int, Point3>> samples;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    if (pmesh.GetBdrAttribute(be) == top)
    {
      auto *T = pmesh.GetBdrElementTransformation(be);
      T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), center);
      samples.push_back({be, {center(0), center(1), center(2)}});
    }
  }
  CHECK_THROWS_AS(
      run.density(0, 0, samples.empty() ? 0 : samples[0].first, {0.5, 0.5, 1.0}),
      std::logic_error);  // before its part was formed
  run.density_part(0);
  run.density_part(1);
  for (const auto &[be, x] : samples)
  {
    const double e = InterfaceDensityAt(*reference, pmesh, 1, be, x);
    CHECK(e > 0.0);
    CHECK_THAT(run.density(0, 0, be, x), WithinRel(e, 1.0e-13));
    CHECK_THAT(run.density(0, 1, be, x), WithinRel(4.0 * e, 1.0e-13));
  }
  run.density_part(2);
  run.density_part(3);
  for (const auto &[be, x] : samples)
  {
    const double e = InterfaceDensityAt(*reference, pmesh, 1, be, x);
    CHECK_THAT(run.density(0, 2, be, x), WithinRel(9.0 * e, 1.0e-13));
    CHECK_THAT(run.density(0, 3, be, x), WithinRel(e, 1.0e-13));
    CHECK_THROWS_AS(run.density(0, 0, be, x), std::logic_error);  // part 2 holds its slot
  }
  CHECK_THROWS_AS(run.density_part(4), std::runtime_error);
}

TEST_CASE(
    "IdentificationV2 Maxwell run MXT-12 PORT-IN-CELL: the faces of the ports and the "
    "absorbing and lossy faces (an Ls sheet is metal), their points on each rank, "
    "per field the distinct served records over ranks; a bad record stops every rank",
    "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = MPI_COMM_WORLD;
  const int rank = Mpi::Rank(comm), size = Mpi::Size(comm);
  SECTION("the attributes")
  {
    config::BoundaryData b;
    b.farfield.attributes = {7};
    config::internal::ElementData e1, e2;
    e1.attributes = {3};
    e2.attributes = {4, 3};
    b.lumpedport[1].elements = {e1, e2};
    b.waveport[2].attributes = {9};
    b.floquetport[3].attributes = {14};
    b.impedance.resize(3);
    b.impedance[0].Rs = 50.0, b.impedance[0].attributes = {11};
    b.impedance[1].Cs = 1.0e-15, b.impedance[1].attributes = {12};
    b.impedance[2].Ls = 4.5e-14, b.impedance[2].attributes = {13};  // an Ls sheet: metal
    CHECK(PortFaceAttributesOf(b) == std::vector<int>{3, 4, 7, 9, 11, 12, 14});
    CHECK(PortFaceAttributesOf(config::BoundaryData{}).empty());
  }
  SECTION("the points")
  {
    // The unit box of 2 x 2 x 1 cubes in tetrahedra: the bottom (attribute 1) 8 triangles,
    // the face y = 0 (attribute 2) 4: each its 3 vertices and its centroid.
    auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::TETRAHEDRON);
    mfem::ParMesh mesh(comm, serial);
    const std::vector<int> attributes = {1, 2};
    const std::vector<Point3> points = PortFacePointsOf(mesh, attributes);
    double count = static_cast<double>(points.size());
    Mpi::GlobalSum(1, &count, comm);
    CHECK(count == 48.0);
    REQUIRE(points.size() % 4 == 0);
    for (std::size_t i = 0; i < points.size(); i += 4)
    {
      for (int d = 0; d < 3; d++)
      {
        const double c = (points[i][d] + points[i + 1][d] + points[i + 2][d]) / 3.0;
        CHECK_THAT(points[i + 3][d], WithinAbs(c, 1.0e-15));
      }
      const bool bottom = points[i][2] == 0.0 && points[i + 1][2] == 0.0;
      const bool side = points[i][1] == 0.0 && points[i + 1][1] == 0.0;
      CHECK((bottom || side));
    }
    CHECK(PortFacePointsOf(mesh, std::vector<int>{}).empty());
  }
  SECTION("the counts")
  {
    // Field 0: records 0 and 1 on every rank (several points each); field 1: none;
    // field 2: record 4 at rank 0's first point alone. Ranks above 0 hold 3 points, rank 0
    // 4: the distinct served records over ranks, whatever the ranks.
    const std::size_t points = (rank == 0) ? 4 : 3;
    const auto at = [rank](std::size_t p, std::size_t F) -> std::int64_t
    {
      if (F == 0)
      {
        return static_cast<std::int64_t>((static_cast<std::size_t>(rank) + p) % 2);
      }
      return (F == 2 && rank == 0 && p == 0) ? 4 : -1;
    };
    CHECK(PortInCellCounts(comm, points, 3, 5, at) == std::vector<double>{2.0, 0.0, 1.0});
    // One rank's points alone (the others none): the same flags over ranks.
    const std::size_t only = (rank == size - 1) ? 4 : 0;
    const auto last = [](std::size_t p, std::size_t F) -> std::int64_t
    { return F == 1 ? static_cast<std::int64_t>(p % 3) : -1; };
    CHECK(PortInCellCounts(comm, only, 2, 5, last) == std::vector<double>{0.0, 3.0});
    // No point on any rank: every field 0, served_at never called.
    const auto never = [](std::size_t, std::size_t) -> std::int64_t
    { throw std::logic_error("called"); };
    CHECK(PortInCellCounts(comm, 0, 2, 5, never) == std::vector<double>{0.0, 0.0});
    // A record outside the records on the last rank: every rank stops.
    const auto bad = [rank, size](std::size_t, std::size_t) -> std::int64_t
    { return rank == size - 1 ? 5 : 0; };
    CHECK_THROWS_AS(PortInCellCounts(comm, 1, 1, 5, bad), std::runtime_error);
    // THE LAW (M2 MAJOR-1): 1, 3 and 9 fields of the first pattern (field F as field F mod
    // 3) over 1e15 records: each field's count is its own, whatever the fields' number,
    // and no (fields x records) table is formed (it would hold 9e15 doubles).
    for (const std::size_t n : {1, 3, 9})
    {
      const auto cyclic = [&at](std::size_t p, std::size_t F) { return at(p, F % 3); };
      std::vector<double> want(n);
      for (std::size_t F = 0; F < n; F++)
      {
        want[F] = std::vector<double>{2.0, 0.0, 1.0}[F % 3];
      }
      CHECK(PortInCellCounts(comm, points, n, std::size_t(1e15), cyclic) == want);
    }
  }
}

TEST_CASE("IdentificationV2 Maxwell run THE BATCHES NUMBERED ON (AddMaxwellBatch)",
          "[identificationv2][Serial]")
{
  // QM5 (A): a driven run's fields one batch each. The second batch's records and per-run
  // rows (WM-R23 (A)) carry its whole fields after the first batch's, its raw energies'
  // sources appended in order, its boxes' columns with its records. Would fail: a row's
  // field not numbered on (every driven sample's rows read as the first excitation's).
  MaxwellRunRecord record;
  for (int b = 0; b < 2; b++)
  {
    MaxwellServing served;
    served.solve.solve.parts.resize(1);
    served.solve.solve.records.resize(1);
    served.solve.run_checks.resize(2);
    served.solve.run_checks[0].run = 7, served.solve.run_checks[1].run = 9;
    served.solve.solve.boxed_entries = {3};  // one boxed entry: its column a record
    served.solve.solve.box_thin = {{0.5 + b}};
    served.solve.solve.box_served = {{0.25 + b}};  // WR-R42, WR-R47 (2): with its record
    served.solve.solve.owner_c = {40 + b};
    served.solve.solve.stored_entry = {{"Entries3D", fmt::format("k{}", b), "build"}};
    served.metadata["Fields"] = nlohmann::json::array({nlohmann::json::object()});
    served.metadata["Words"] = nlohmann::json::object();
    served.metadata["MaLibraryConvergenceBar"] = 0.01;
    MaxwellFieldRaw raw;
    raw.energies.source = 10 + b;
    AddMaxwellBatch(record, served, std::span<const MaxwellFieldRaw>(&raw, 1));
  }
  REQUIRE(record.run_checks.size() == 4u);
  REQUIRE(record.owners.records.size() == 2u);
  REQUIRE(record.sources.size() == 2u);
  for (std::size_t i = 0; i < 4; i++)
  {
    CHECK(record.run_checks[i].field == static_cast<std::int32_t>(i / 2));
    CHECK(record.run_checks[i].run == ((i % 2 == 0) ? 7 : 9));
  }
  CHECK(record.owners.records[1].record.field.field == 1);
  CHECK((record.sources[0].source == 10 && record.sources[1].source == 11));
  // The boxes' columns (ruling WM-R27): appended with their records; another batch's boxes
  // refused.
  REQUIRE(record.owners.boxed_entries == std::vector<int>{3});
  CHECK(record.owners.box_thin == std::vector<std::vector<double>>{{0.5, 1.5}});
  CHECK(record.owners.box_served == std::vector<std::vector<double>>{{0.25, 1.25}});
  CHECK(record.owners.owner_c == std::vector<std::int64_t>{40, 41});
  REQUIRE(record.owners.stored_entry.size() == 2u);
  CHECK(record.owners.stored_entry[1].key == "k1");
  MaxwellServing other;
  other.solve.solve.parts.resize(1);
  other.solve.solve.records.resize(1);
  other.solve.solve.boxed_entries = {4};
  other.solve.solve.box_thin = {{2.5}};
  other.solve.solve.box_served = {{0.0}};
  other.solve.solve.owner_c = {9};  // refused by its boxes alone
  other.solve.solve.stored_entry.resize(1);
  other.metadata = {{"Fields", nlohmann::json::array({nlohmann::json::object()})},
                    {"Words", nlohmann::json::object()},
                    {"MaLibraryConvergenceBar", 0.01}};
  MaxwellFieldRaw raw;
  CHECK_THROWS_AS(AddMaxwellBatch(record, other, std::span<const MaxwellFieldRaw>(&raw, 1)),
                  std::logic_error);
  // WM-R73 (S1, the join): a batch whose records lack their canonical owner and stored
  // entry (main's per-owner columns) is refused here, before the per-owner file's writer.
  MaxwellServing bare = other;
  bare.solve.solve.boxed_entries = {3};
  bare.solve.solve.owner_c.clear(), bare.solve.solve.stored_entry.clear();
  CHECK_THROWS_AS(AddMaxwellBatch(record, bare, std::span<const MaxwellFieldRaw>(&raw, 1)),
                  std::logic_error);
  bare.solve.solve.owner_c = {7};
  bare.solve.solve.stored_entry.resize(1);
  AddMaxwellBatch(record, bare, std::span<const MaxwellFieldRaw>(&raw, 1));
  CHECK(record.owners.owner_c.back() == 7);
}

// THE PARTS IN VOLTS (ruling WM-R58 m1): each part of a true-dof field E (Palace's units)
// times volt, the imaginary part as the real one: at volt 2 every true dof of both parts
// reads twice E's (an Im left in Palace's units, or read as Re, fails).
TEST_CASE("IdentificationV2 Maxwell run THE PARTS IN VOLTS: both parts of E times volt",
          "[identificationv2][Serial][Parallel]")
{
  auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::TETRAHEDRON);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace nd_space(mesh, &nd);
  const int n = nd_space.GetTrueVSize();
  Vector re(n), im(n);
  for (int i = 0; i < n; i++)
  {
    re(i) = 1.0 + 0.25 * i, im(i) = -3.0 + 0.5 * i;
  }
  const ComplexVector E(re, im);
  const auto parts = MaxwellPartsInVolts(E, nd_space.Get(), 2.0);
  REQUIRE((parts[0] && parts[1]));
  double wrong = 0.0;
  for (int p = 0; p < 2; p++)
  {
    mfem::Vector t(n);
    parts[p]->GetTrueDofs(t);
    for (int i = 0; i < n; i++)
    {
      wrong += (t(i) == 2.0 * (p == 0 ? re(i) : im(i))) ? 0.0 : 1.0;
    }
  }
  Mpi::GlobalSum(1, &wrong, Mpi::World());
  CHECK(wrong == 0.0);
}

// L5'S BAR (ruling WM-R58 m1): planted checks of two whole fields: within the bar or not
// read: no text; field 1's MS beyond the bar, or NaN: a stop that names that field and
// Type.
TEST_CASE("IdentificationV2 Maxwell run L5 BEYOND ITS BAR: the first read field and Type "
          "past kMaxwellL5Bar is named",
          "[identificationv2][Serial]")
{
  std::vector<ServedPartResult> parts(2);
  for (auto &p : parts)
  {
    p.check.l5_read.fill(true);
    p.check.l5_residual.fill(0.5 * kMaxwellL5Bar);
  }
  CHECK(MaxwellL5Beyond(parts).empty());
  parts[1].check.l5_residual[1] = 1.0;
  parts[1].check.l5_read[1] = false;
  CHECK(MaxwellL5Beyond(parts).empty());  // not read: information only
  parts[1].check.l5_read[1] = true;
  const std::string text = MaxwellL5Beyond(parts);
  CHECK(text.find(fmt::format("L5 of {} at field 1", kServedTypeNames[1])) !=
        std::string::npos);
  parts[1].check.l5_residual[1] = std::numeric_limits<double>::quiet_NaN();
  CHECK(!MaxwellL5Beyond(parts).empty());
  parts[1].check.l5_residual[1] = kMaxwellL5Bar;  // at the bar: within
  CHECK(MaxwellL5Beyond(parts).empty());
}

// THE PER-RUN TABLE'S TEXT CELLS (M1 MINOR-5): a cell holding a comma is written with ';'
// (the table's text cells hold none), with no stop.
TEST_CASE("IdentificationV2 Maxwell run THE PER-RUN TABLE: a comma in a text cell is "
          "written ';'",
          "[identificationv2][Serial]")
{
  const auto path = std::filesystem::temp_directory_path() / "idv2-mx-runs-comma.csv";
  std::vector<MaxwellRunCheck> rows(1);
  rows[0].groups = "g0:a,b";
  rows[0].cause = "NOT-USED";
  std::vector<SourceRawEnergies> sources(1);
  REQUIRE_NOTHROW(WriteMaxwellRunChecks(path.string(), rows, sources));
  std::ifstream in(path);
  const std::string text((std::istreambuf_iterator<char>(in)), {});
  CHECK(text.find("g0:a;b") != std::string::npos);
  CHECK(text.find("g0:a,b") == std::string::npos);
  CHECK(text.find("NOT-USED") != std::string::npos);
  std::filesystem::remove(path);
}

// THE ROWS OF A BATCH (ruling WM-R58 m2): two whole fields of one planted part (one SA
// target entry) at their own frequency and excitation: each field's rows carry its own
// (field 0's taken for both, or the order of the fields swapped, fails).
constexpr std::size_t kRowsSA = 0;  // kServedTypeNames[0]

TEST_CASE("IdentificationV2 Maxwell run THE ROWS OF A BATCH: each row its field's "
          "frequency and excitation",
          "[identificationv2][Serial]")
{
  std::vector<owners::TargetEntry> entries(1);
  entries[0].index = 1, entries[0].type = static_cast<int>(InterfaceDielectric::SA);
  ServedPartResult part;
  part.totals.raw_total = 10.0, part.totals.consistent_total = 8.0;
  part.totals.near_edge[kRowsSA] = 2.0;
  part.totals.by_cause[static_cast<std::size_t>(ServedBy::kStoredModel)][kRowsSA] = 2.0;
  V2Row &row = part.rows.rows.emplace_back();
  row.entry = 0, row.type = kRowsSA, row.corrected = 0.5;
  part.ma.beyond_entry = {0.0};
  std::vector<MaxwellFieldRaw> raw(2);
  const double f[2] = {4.5, 6.25};
  const int exc[2] = {1, 2};
  for (int F = 0; F < 2; F++)
  {
    raw[F].energies.source = F + 1, raw[F].energies.domain = 10.0;
    raw[F].energies.interfaces = {{1, {0.4, 1.0e-3}}};
    raw[F].frequency = f[F], raw[F].excitation = exc[F];
  }
  const std::vector<ServedPartResult> parts = {part, part};
  const std::map<int, std::string> types = {{1, "SA"}};
  const auto rows =
      MaxwellBatchRows(raw, parts, types, {}, entries, CoverageThresholds{0.02, 0.05});
  REQUIRE(rows.size() == 2);
  for (int F = 0; F < 2; F++)
  {
    CAPTURE(F);
    CHECK(rows[F].frequency == f[F]);
    CHECK(rows[F].excitation == exc[F]);
  }
  CHECK_THROWS_AS(MaxwellBatchRows(raw, std::span<const ServedPartResult>(parts.data(), 1),
                                   types, {}, entries, CoverageThresholds{0.02, 0.05}),
                  std::logic_error);
}

// THE REFUSALS AT LOAD (M2 m7, rulings WM-R58, WM-R60): an eigenmode or driven run holding
// the route (a Version-4 index with the switch on) is refused by name at load for a parked
// mode or FluxRecovery on a target, not for adaptive rounds; an electrostatic run, a
// Version-3 library or the switch off: no refusal.
TEST_CASE("IdentificationV2 Maxwell run THE REFUSALS AT LOAD: the parked modes and "
          "FluxRecovery on a target, by name; adaptive rounds go on",
          "[identificationv2][Serial]")
{
  const auto dir = std::filesystem::temp_directory_path() / "idv2-mx-refusals";
  std::filesystem::create_directories(dir);
  const auto index = dir / "index.json";
  std::ofstream(index) << "{\"Version\": 4}";
  const auto v3 = dir / "library.json";
  std::ofstream(v3) << "{\"Version\": 3}";
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.problem.type = ProblemType::EIGENMODE;
  config::InterfaceDielectricData data;
  data.type = InterfaceDielectric::MA;
  data.edge_distances = {1.0};  // a target of the correction (ConfiguredTargetInterfaces)
  iodata.boundaries.postpro.dielectric[3] = data;
  ResponseCorrection request;
  request.library = index.string();
  request.identification_v2 = true, request.developer = true;
  request.target_interfaces = {3};
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, true).empty());
  request.correction_mode = ResponseCorrection::CorrectionMode::BOTH;
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, true).find("parked") !=
        std::string::npos);
  request.correction_mode = ResponseCorrection::CorrectionMode::POSTPROCESS_ONLY;
  iodata.model.refinement.max_it = 2;  // adaptive rounds: each level makes its route
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, true).empty());
  iodata.model.refinement.max_it = 0;
  iodata.boundaries.postpro.dielectric[3].flux_recovery = true;
  iodata.problem.type = ProblemType::DRIVEN;
  const std::string flux = MaxwellRouteRefusalAtLoad(iodata, request, true);
  CHECK((flux.find("FluxRecovery") != std::string::npos &&
         flux.find("interface 3") != std::string::npos));
  iodata.problem.type = ProblemType::ELECTROSTATIC;  // not a Maxwell run: none
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, true).empty());
  iodata.problem.type = ProblemType::EIGENMODE;
  // The route not held (a Version-3 library or the switch off: the library check's seam
  // says so): none.
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, false).empty());
  // The driven points' key ("CorrectedFrequencies") where the route is not held: refused
  // by name, whatever else; where it is held, this test's other refusal alone.
  request.corrected_frequencies = {3.0};
  iodata.problem.type = ProblemType::DRIVEN;
  const std::string points = MaxwellRouteRefusalAtLoad(iodata, request, false);
  CHECK((points.find("\"CorrectedFrequencies\" is read by the new identification alone") !=
             std::string::npos &&
         points.find("refused at load") != std::string::npos));
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, true) == flux);
  request.corrected_frequencies.clear();
  std::filesystem::remove_all(dir);
}

// THE OLD ROUTE'S KEYS (named edit E-24; M2 m6, rulings WM-R58, WM-R60): the parser records
// which of the six keys a block GIVES (presence, not value: "Magnetic" defaults to the
// developer switch, so a default cannot be told from a given value), in its order; an
// eigenmode or driven run holding the route is refused naming the first key and the route;
// a block without them, or an electrostatic run: no refusal.
TEST_CASE("IdentificationV2 Maxwell run THE OLD ROUTE'S KEYS: given ones recorded and "
          "refused by name at load",
          "[identificationv2][Serial]")
{
  using Block = config::ElectrostaticSolverData::ResponseCorrectionBlock;
  nlohmann::json block = {
      {"Library", "index.json"},  {"TargetInterfaces", {3}},       {"Developer", true},
      {"IdentificationV2", true}, {"TraceCoupling", "Collocated"}, {"SolveTol", 1.0e-6}};
  const config::ElectrostaticSolverData parsed(
      nlohmann::json{{"ResponseCorrection", block}}, Block::MAXWELL);
  REQUIRE(parsed.response_correction);
  ResponseCorrection request = *parsed.response_correction;
  CHECK(request.old_route_keys == std::vector<std::string>{"TraceCoupling", "SolveTol"});
  block.erase("TraceCoupling"), block.erase("SolveTol");
  const config::ElectrostaticSolverData plain(nlohmann::json{{"ResponseCorrection", block}},
                                              Block::MAXWELL);
  CHECK(plain.response_correction->old_route_keys.empty());
  const auto dir = std::filesystem::temp_directory_path() / "idv2-mx-old-keys";
  std::filesystem::create_directories(dir);
  std::ofstream(dir / "index.json") << "{\"Version\": 4}";
  request.library = (dir / "index.json").string();
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.problem.type = ProblemType::DRIVEN;
  config::InterfaceDielectricData data;
  data.type = InterfaceDielectric::MA;
  data.edge_distances = {1.0};  // a target of the correction (ConfiguredTargetInterfaces)
  iodata.boundaries.postpro.dielectric[3] = data;
  const std::string text = MaxwellRouteRefusalAtLoad(iodata, request, true);
  CHECK((text.find("\"TraceCoupling\"") != std::string::npos &&
         text.find("identification v2's route") != std::string::npos));
  // Every given key in one message (MINOR-3 of the re-check), in the order given.
  CHECK(text.find("\"TraceCoupling\", \"SolveTol\" are keys") != std::string::npos);
  ResponseCorrection single = request;
  single.old_route_keys = {"SolveTol"};
  CHECK(MaxwellRouteRefusalAtLoad(iodata, single, true).find("\"SolveTol\" is a key") !=
        std::string::npos);
  iodata.problem.type = ProblemType::ELECTROSTATIC;
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, true).empty());
  std::filesystem::remove_all(dir);
}

namespace
{

// RULING WM-R66'S PARTITION of a metal fixture: every element touching a vertex of the
// substrate (attribute 1) or of the metal (boundary attributes `metal`) on rank 0, the
// others in chunks over the other ranks: a rank other than 0 then holds no element (nor
// face neighbour) of attribute 1 and no boundary element of the metal.
std::unique_ptr<mfem::ParMesh> SubstrateOnRankZero(MPI_Comm comm, mfem::Mesh &serial,
                                                   const std::vector<int> &metal)
{
  const int size = Mpi::Size(comm);
  std::set<int> substrate;
  mfem::Array<int> v;
  for (int e = 0; e < serial.GetNE(); e++)
  {
    if (serial.GetAttribute(e) == 1)
    {
      serial.GetElementVertices(e, v);
      substrate.insert(v.begin(), v.end());
    }
  }
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    if (std::find(metal.begin(), metal.end(), serial.GetBdrAttribute(be)) != metal.end())
    {
      serial.GetBdrElementVertices(be, v);
      substrate.insert(v.begin(), v.end());
    }
  }
  mfem::Array<int> part(serial.GetNE());
  std::vector<int> away;
  for (int e = 0; e < serial.GetNE(); e++)
  {
    serial.GetElementVertices(e, v);
    part[e] = 0;
    if (std::none_of(v.begin(), v.end(), [&](int i) { return substrate.count(i) > 0; }))
    {
      away.push_back(e);
    }
  }
  for (std::size_t k = 0; k < away.size() && size > 1; k++)
  {
    part[away[k]] =
        1 + static_cast<int>(k * static_cast<std::size_t>(size - 1) / away.size());
  }
  return std::make_unique<mfem::ParMesh>(comm, serial, part.GetData());
}

}  // namespace

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 Maxwell run A RANK WITHOUT A DOMAIN ATTRIBUTE OR A SHEET: "
    "the route's set-up and one served field where a rank holds no element of "
    "the substrate and no boundary element of the metal; kR's index the 1-rank "
    "value to the bit on every rank (ruling WM-R66)",
    "[identificationv2][Serial][Parallel]")
{
  const auto dir = std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const nlohmann::json config =
      nlohmann::json::parse(std::ifstream(dir / "metal" / "M1" / "config.json"));
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  std::vector<config::MaterialData> materials;
  for (const auto &m : config["Domains"]["Materials"])
  {
    auto &d = materials.emplace_back();
    d.attributes = m["Attributes"].get<std::vector<int>>();
    d.epsilon_r.s.fill(m["Permittivity"].get<double>());
  }
  iodata.domains.materials = materials;
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.model.mesh = (dir / "metal" / "M1" / "mesh.msh2").string();
  iodata.problem.output = temp_dir.string();
  iodata.solver.order = 2;
  config::InterfaceDielectricData data;
  data.attributes = iodata.boundaries.pec.attributes;
  data.type = InterfaceDielectric::MA;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  config::BoundaryPostData post;  // Palace's operator's entry: no edge distances
  post.dielectric.emplace(1, data);
  data.edge_distances = {1.9};  // the identification's target
  iodata.boundaries.postpro.dielectric.emplace(1, data);
  const auto built = dir / "p6" / "store-built";
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = (built / "process-library.json").string();
  request.developer = true;
  request.target_interfaces = {1};
  mfem::Mesh serial(iodata.model.mesh);
  Mesh mesh(SubstrateOnRankZero(Mpi::World(), serial, iodata.boundaries.pec.attributes));
  mfem::ParMesh &pmesh = mesh.Get();
  // The partition's premise: at 2 ranks and more, a rank without attribute 1 (its own
  // elements and its face neighbours') and without a boundary element of the metal.
  bool sheet = false;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    const auto &pec = iodata.boundaries.pec.attributes;
    sheet =
        sheet || std::find(pec.begin(), pec.end(), pmesh.GetBdrAttribute(be)) != pec.end();
  }
  bool bare = !mesh.GetCeedAttributes().contains(1) && !sheet;
  Mpi::GlobalOr(1, &bare, Mpi::World());
  CHECK(bare == (Mpi::Size(Mpi::World()) > 1));
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op(materials, periodic, ProblemType::DRIVEN, mesh);
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  SurfacePostOperator surf(post, ProblemType::DRIVEN, mat_op, h1_space, nd_space);
  // The route: the seam's pass at L_c = 3.8 um on the tree's built store (MXT-10's form).
  config::ElectrostaticSolverData::ResponseCorrectionData seam;
  seam.identification_v2 = true;
  seam.preflight_only = true;
  const Version4Run mx_run{built, StoreRunKind::kMaxwell};
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  const auto route =
      RouteIdentification(seam, iodata, pmesh, {1.9 / 3.8, 1.9, profile, "um"}, &mx_run);
  REQUIRE(route);
  // One field (a driven run's form): E complex, its real part linear (the INPUTS case's),
  // its imaginary part a third of it; the parts in volts; Palace's raw energy of the entry.
  GridFunction E(nd_space, true);
  mfem::VectorFunctionCoefficient linear(3,
                                         [](const mfem::Vector &x, mfem::Vector &e)
                                         {
                                           e.SetSize(3);
                                           e(0) = 0.5 * x(1);
                                           e(1) = 0.25 - x(0);
                                           e(2) = 1.0 + x(0);
                                         });
  E.Real().ProjectCoefficient(linear);
  E.Imag() = E.Real();
  E.Imag() *= 1.0 / 3.0;
  E.Real().ExchangeFaceNbrData();
  E.Imag().ExchangeFaceNbrData();
  const double volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  mfem::ParGridFunction re(&nd_space.Get()), im(&nd_space.Get());
  re = E.Real();
  re *= volt;
  im = E.Imag();
  im *= volt;
  const std::vector<MaxwellSolvedField> fields = {{&re, &im}};
  std::vector<MaxwellFieldRaw> raw(1);
  raw[0].energies.source = 1;
  raw[0].energies.interfaces[1] = {surf.GetInterfaceElectricFieldEnergy(1, E, 0.0), 0.0};
  raw[0].energies.domain = 10.0 * raw[0].energies.interfaces[1].energy;
  raw[0].frequency = 5.0;
  raw[0].excitation = 1;
  REQUIRE(raw[0].energies.interfaces[1].energy > 0.0);
  const std::map<int, std::string> types = {{1, "MA"}};
  // kR's index on every rank against the 1-rank table (the serial mesh on each rank alone).
  Mesh alone(std::make_unique<mfem::ParMesh>(MPI_COMM_SELF, serial));
  MaterialOperator alone_op(materials, periodic, ProblemType::DRIVEN, alone);
  double one_rank = 1.0;
  for (const double c0_min : alone_op.GetLightSpeedMin())
  {
    one_rank = std::max(one_rank, 1.0 / c0_min);
  }
  CHECK_THAT(one_rank, WithinRel(std::sqrt(11.45), 1.0e-12));
  const MaxwellRunInputs inputs = MaxwellRunInputsOf(iodata, request, mat_op, surf, pmesh,
                                                     fields, RouteProcess(*route));
  CHECK(inputs.refractive_max == one_rank);
  const MaxwellServing served =
      ServeMaxwellRun(iodata, request, mat_op, surf, pmesh, *route, fields, raw, types, {});
  if (Mpi::Root(Mpi::World()))
  {
    REQUIRE(served.metadata["Fields"].size() == 1);
    const double kR = 2.0 * M_PI * raw[0].frequency * 1.0e9 * one_rank *
                      inputs.run.settings.R_um * 1.0e-6 / electromagnetics::c0_;
    CHECK(served.metadata["Fields"][0]["Reading"]["kR"].get<double>() == kR);
    CHECK(served.solve.solve.parts.size() == 1);
    CHECK(!served.rows.empty());
    for (const auto &row : served.rows)  // each row carries its settled test's records
    {
      CHECK(!row.route_digest.empty());
    }
  }
  else
  {
    CHECK(served.metadata.is_null());
    CHECK(served.rows.empty());
  }
}

// A BATCH BOUNDARY CHANGES NO OUTPUT (MAJOR-2 and MINOR-5 of the re-check; the batch's cap
// the unit-level entry point): the tree's metal fixture on its built store, 17 fields of
// three patterns (a linear field, a uniform E_z and a uniform E_x) through
// MaxwellFieldBatch at the cap 1 (each field alone) and 16 (sixteen, then one): sixteen
// served at the sixteenth field, and the per-owner file, the per-run file, the
// participation table and palace.json's block byte for byte. The fixture's owners are
// handed but none is served on this store (MXT-10's count: 0 records): the served form
// of the identity is the lane's window run at the cap 1 and 16.
TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 Maxwell run A BATCH BOUNDARY CHANGES NO OUTPUT: 17 fields "
    "at the cap 1, 16 and the byte law's, every file byte for byte",
    "[identificationv2][Serial][Parallel]")
{
  // The process-wide counts of the samples accepted by their image start at zero: another
  // case's direct calls (InterfaceDensityAt) leave theirs, which the first serving here
  // would write into its meta.json.
  nlohmann::json reset;
  NoteSamplesAcceptedByImage(Mpi::World(), reset);
  const auto dir = std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const nlohmann::json config =
      nlohmann::json::parse(std::ifstream(dir / "metal" / "M1" / "config.json"));
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  std::vector<config::MaterialData> materials;
  for (const auto &m : config["Domains"]["Materials"])
  {
    auto &d = materials.emplace_back();
    d.attributes = m["Attributes"].get<std::vector<int>>();
    d.epsilon_r.s.fill(m["Permittivity"].get<double>());
  }
  iodata.domains.materials = materials;
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.model.mesh = (dir / "metal" / "M1" / "mesh.msh2").string();
  iodata.problem.output = temp_dir.string();
  iodata.solver.order = 2;
  config::InterfaceDielectricData data;
  data.attributes = iodata.boundaries.pec.attributes;
  data.type = InterfaceDielectric::MA;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  config::BoundaryPostData post;  // Palace's operator's entry: no edge distances
  post.dielectric.emplace(1, data);
  data.edge_distances = {1.9};  // the identification's target
  iodata.boundaries.postpro.dielectric.emplace(1, data);
  const auto built = dir / "p6" / "store-built";
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = (built / "process-library.json").string();
  request.developer = true;
  request.target_interfaces = {1};
  mfem::Mesh serial(iodata.model.mesh);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::ParMesh &pmesh = mesh.Get();
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op(materials, periodic, ProblemType::DRIVEN, mesh);
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  SurfacePostOperator surf(post, ProblemType::DRIVEN, mat_op, h1_space, nd_space);
  config::ElectrostaticSolverData::ResponseCorrectionData seam;
  seam.identification_v2 = true;
  seam.preflight_only = true;
  const Version4Run mx_run{built, StoreRunKind::kMaxwell};
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  const auto route =
      RouteIdentification(seam, iodata, pmesh, {1.9 / 3.8, 1.9, profile, "um"}, &mx_run);
  REQUIRE(route);
  const double volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  const auto serve = [&](std::size_t cap, const std::string &tag, bool word_last = false)
  {
    SurfaceParticipationTable table((temp_dir / (tag + "-table.csv")).string(), "Driven", 2,
                                    BuiltInParticipationVerdictBars(), true);
    MaxwellRunRecord record;
    MaxwellFieldBatch batch(iodata, request, mat_op, surf, pmesh, *route, table, record,
                            cap);
    std::vector<std::size_t> after;  // the fields served after each Add
    for (std::size_t F = 0; F < 17; F++)
    {
      const int k = static_cast<int>(F % 3);
      mfem::VectorFunctionCoefficient pattern(
          3,
          [k](const mfem::Vector &x, mfem::Vector &e)
          {
            e.SetSize(3);
            e(0) = (k == 0) ? 0.5 * x(1) : (k == 2) ? 1.0 : 0.0;
            e(1) = (k == 0) ? 0.25 - x(0) : 0.0;
            e(2) = (k == 0) ? 1.0 + x(0) : (k == 1) ? 1.0 : 0.0;
          });
      GridFunction E(nd_space, true);
      E.Real().ProjectCoefficient(pattern);
      E.Imag() = E.Real();
      E.Imag() *= 0.5;
      E.Real().ExchangeFaceNbrData();
      E.Imag().ExchangeFaceNbrData();
      MaxwellFieldRaw raw;
      raw.energies.source = static_cast<int>(F) + 1;
      raw.energies.interfaces[1] = {surf.GetInterfaceElectricFieldEnergy(1, E, 0.0), 0.0};
      raw.energies.domain = 10.0 * raw.energies.interfaces[1].energy;
      raw.frequency = 5.0 + 0.25 * static_cast<double>(F);
      raw.excitation = 1;
      std::array<std::unique_ptr<mfem::ParGridFunction>, 2> parts;
      for (int p = 0; p < 2; p++)
      {
        parts[p] = std::make_unique<mfem::ParGridFunction>(&nd_space.Get());
        *parts[p] = (p == 0) ? E.Real() : E.Imag();
        *parts[p] *= volt;
      }
      batch.Add(std::move(parts), raw, word_last && F + 1 == 17);
      after.push_back(batch.Served());
      CHECK((cap != 16 || F != 15 || batch.Served() == 16));  // the cap's >= (MU1)
    }
    batch.Finish();
    CHECK(batch.Served() == 17);
    if (Mpi::Root(Mpi::World()))
    {
      WriteServedOwnersTable((temp_dir / (tag + "-owners.csv")).string(), record.owners,
                             record.sources, record.source_points);
      WriteMaxwellRunChecks((temp_dir / (tag + "-runs.csv")).string(), record.run_checks,
                            record.sources);
      std::ofstream(temp_dir / (tag + "-meta.json")) << record.metadata.dump(1);
    }
    table.FinishLevel(1, 1000, true, Mpi::World());
    return after;
  };
  // THE LAW DECIDED ONCE: its line printed once, at the first field of the law's run, never
  // where the cap is given; the cap then fixed: the fields served in whole batches of the
  // first batch's size.
  std::vector<std::size_t> after;
  const auto law_lines = [&](std::size_t cap, const std::string &tag)
  {
    const std::string out = test::CaptureStdout([&] { after = serve(cap, tag); });
    const std::string line = "Identification v2 Maxwell batch law:";
    int n = 0;
    for (auto at = out.find(line); at != std::string::npos; at = out.find(line, at + 1))
    {
      n++;
    }
    Mpi::Broadcast(1, &n, 0, Mpi::World());  // the root's log, on every rank
    return n;
  };
  CHECK(law_lines(1, "one") == 0);
  for (std::size_t F = 0; F < after.size(); F++)
  {
    CHECK(after[F] == F + 1);
  }
  CHECK(law_lines(16, "sixteen") == 0);
  CHECK(law_lines(kMaxwellFieldsByLaw, "law") == 1);  // the byte law's batch
  std::size_t k = 1;
  while (k < after.size() && after[k - 1] == 0)
  {
    k++;
  }
  for (std::size_t F = 0; F < after.size(); F++)
  {
    CAPTURE(F, k);
    CHECK(after[F] == (F + 1) / k * k);
  }
  CHECK(after.size() == 17);
  // THE RUN'S LAST FIELD (Add's last_field: the drivers' word after their last solve): a
  // batch that fills at it waits for Finish; one that fills earlier is served at its field
  // as without the word. At the cap 17 the last field fills the batch, at 16 it stays below
  // the cap (the first sixteen served at the sixteenth field), at 1 the batches fill before
  // it and at it. Every file equal (below).
  const std::vector<std::size_t> caps_last = {17, 16, 1};
  for (const std::size_t cap : caps_last)
  {
    CAPTURE(cap);
    std::vector<std::size_t> last;
    test::CaptureStdout([&] { last = serve(cap, "last" + std::to_string(cap), true); });
    REQUIRE(last.size() == 17);
    for (std::size_t F = 0; F + 1 < last.size(); F++)
    {
      CAPTURE(F);
      CHECK(last[F] == (F + 1) / cap * cap);  // mid-sweep: as without the word
    }
    CHECK(last.back() == 16 / cap * cap);  // the last field's batch: not served at its Add
  }
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  const auto text = [&](const std::string &name)
  {
    std::ifstream in(temp_dir / name);
    return std::string(std::istreambuf_iterator<char>(in),
                       std::istreambuf_iterator<char>());
  };
  for (const std::string file : {"owners.csv", "runs.csv", "table.csv", "meta.json"})
  {
    CAPTURE(file);
    CHECK(!text("one-" + file).empty());
    CHECK(text("one-" + file) == text("sixteen-" + file));
    CHECK(text("one-" + file) == text("law-" + file));
    for (const std::size_t cap : caps_last)
    {
      CHECK(text("one-" + file) == text("last" + std::to_string(cap) + "-" + file));
    }
  }
}

// THE POINTS NOT CORRECTED ("CorrectedFrequencies"): the fixture above, five fields, the
// second and fourth handed by their raw energies alone, at the cap 1, 2 and the byte law's,
// and two runs that END on points not corrected (1,0,1,0,0 at the cap 1; 1,1,0 at the cap
// 2: after the last full batch) against the five served: the corrected fields' rows, Fields
// entries and per-owner rows equal to the bit, every row in its field's place, the others'
// rows in the form of kNotCorrectedCells with the reason and DO-NOT-USE (every corrected
// cell of every row, the Type rows' too), their p raw the served run's, palace.json's
// NotCorrected their count and their entries Corrected false; the law and the cap count
// corrected fields only. NotCorrectedRows' two forms by hand.
TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 Maxwell run THE POINTS NOT CORRECTED: five fields, the second and "
    "fourth by their raw energies alone, at the cap 1, 2 and the byte law's",
    "[identificationv2][Serial][Parallel]")
{
  const auto dir = std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const nlohmann::json config =
      nlohmann::json::parse(std::ifstream(dir / "metal" / "M1" / "config.json"));
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  std::vector<config::MaterialData> materials;
  for (const auto &m : config["Domains"]["Materials"])
  {
    auto &d = materials.emplace_back();
    d.attributes = m["Attributes"].get<std::vector<int>>();
    d.epsilon_r.s.fill(m["Permittivity"].get<double>());
  }
  iodata.domains.materials = materials;
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.model.mesh = (dir / "metal" / "M1" / "mesh.msh2").string();
  iodata.problem.output = temp_dir.string();
  iodata.solver.order = 2;
  config::InterfaceDielectricData data;
  data.attributes = iodata.boundaries.pec.attributes;
  data.type = InterfaceDielectric::MA;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  config::BoundaryPostData post;  // Palace's operator's entry: no edge distances
  post.dielectric.emplace(1, data);
  data.edge_distances = {1.9};  // the identification's target
  iodata.boundaries.postpro.dielectric.emplace(1, data);
  const auto built = dir / "p6" / "store-built";
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = (built / "process-library.json").string();
  request.developer = true;
  request.target_interfaces = {1};
  request.corrected_frequencies = {5.0, 5.5, 6.0};  // its log line (the driver chooses)
  mfem::Mesh serial(iodata.model.mesh);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::ParMesh &pmesh = mesh.Get();
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op(materials, periodic, ProblemType::DRIVEN, mesh);
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  SurfacePostOperator surf(post, ProblemType::DRIVEN, mat_op, h1_space, nd_space);
  config::ElectrostaticSolverData::ResponseCorrectionData seam;
  seam.identification_v2 = true;
  seam.preflight_only = true;
  const Version4Run mx_run{built, StoreRunKind::kMaxwell};
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  const auto route =
      RouteIdentification(seam, iodata, pmesh, {1.9 / 3.8, 1.9, profile, "um"}, &mx_run);
  REQUIRE(route);
  const double volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  // `flags`: one a field (1 corrected; 0 a point not corrected), the fields 1.. in order.
  const auto serve = [&](std::size_t cap, const std::string &tag, std::vector<char> flags)
  {
    SurfaceParticipationTable table((temp_dir / (tag + "-table.csv")).string(), "Driven", 2,
                                    BuiltInParticipationVerdictBars(), true);
    MaxwellRunRecord record;
    MaxwellFieldBatch batch(iodata, request, mat_op, surf, pmesh, *route, table, record,
                            cap);
    std::size_t added = 0;  // the corrected fields added so far
    for (std::size_t F = 0; F < flags.size(); F++)
    {
      const int k = static_cast<int>(F % 3);
      mfem::VectorFunctionCoefficient pattern(
          3,
          [k](const mfem::Vector &x, mfem::Vector &e)
          {
            e.SetSize(3);
            e(0) = (k == 0) ? 0.5 * x(1) : (k == 2) ? 1.0 : 0.0;
            e(1) = (k == 0) ? 0.25 - x(0) : 0.0;
            e(2) = (k == 0) ? 1.0 + x(0) : (k == 1) ? 1.0 : 0.0;
          });
      GridFunction E(nd_space, true);
      E.Real().ProjectCoefficient(pattern);
      E.Imag() = E.Real();
      E.Imag() *= 0.5;
      E.Real().ExchangeFaceNbrData();
      E.Imag().ExchangeFaceNbrData();
      MaxwellFieldRaw raw;
      raw.energies.source = static_cast<int>(F) + 1;
      raw.energies.interfaces[1] = {surf.GetInterfaceElectricFieldEnergy(1, E, 0.0), 0.0};
      raw.energies.domain = 10.0 * raw.energies.interfaces[1].energy;
      raw.frequency = 5.0 + 0.25 * static_cast<double>(F);
      raw.excitation = 1;
      if (!flags[F])
      {
        batch.AddNotCorrected(raw);
        CHECK((cap != 2 || batch.Served() == 2 * (added / 2)));  // the cap: corrected
        continue;
      }
      std::array<std::unique_ptr<mfem::ParGridFunction>, 2> parts;
      for (int p = 0; p < 2; p++)
      {
        parts[p] = std::make_unique<mfem::ParGridFunction>(&nd_space.Get());
        *parts[p] = (p == 0) ? E.Real() : E.Imag();
        *parts[p] *= volt;
      }
      batch.Add(std::move(parts), raw);
      added++;
      CHECK((cap != 2 || batch.Served() == 2 * (added / 2)));
    }
    batch.Finish();
    CHECK(batch.Served() == added);
    if (Mpi::Root(Mpi::World()))
    {
      WriteServedOwnersTable((temp_dir / (tag + "-owners.csv")).string(), record.owners,
                             record.sources, record.source_points);
      std::ofstream(temp_dir / (tag + "-meta.json")) << record.metadata.dump(1);
    }
    table.FinishLevel(1, 1000, true, Mpi::World());
  };
  const std::map<std::string, std::vector<char>> runs = {
      {"one", {1, 0, 1, 0, 1}},
      {"two", {1, 0, 1, 0, 1}},
      {"law", {1, 0, 1, 0, 1}},
      {"one-end", {1, 0, 1, 0, 0}},  // the run ends on points not corrected
      {"two-end", {1, 1, 0}}};       // ... after its last full batch
  serve(kMaxwellFieldsByLaw, "all", {1, 1, 1, 1, 1});
  serve(1, "one", runs.at("one"));
  serve(2, "two", runs.at("two"));
  serve(kMaxwellFieldsByLaw, "law", runs.at("law"));
  serve(1, "one-end", runs.at("one-end"));
  serve(2, "two-end", runs.at("two-end"));
  if (Mpi::Root(Mpi::World()))
  {
    const auto text = [&](const std::string &name)
    {
      std::ifstream in(temp_dir / name);
      return std::string(std::istreambuf_iterator<char>(in),
                         std::istreambuf_iterator<char>());
    };
    const auto lines = [&](const std::string &name)
    {
      std::vector<std::string> out;
      std::ifstream in(temp_dir / name);
      for (std::string line; std::getline(in, line);)
      {
        out.push_back(line);
      }
      return out;
    };
    const auto cell = [](const std::string &line, std::size_t column)
    {
      std::stringstream s(line);
      std::string value;
      for (std::size_t c = 0; c <= column; c++)
      {
        std::getline(s, value, ',');
      }
      return value;
    };
    const auto point = [&](const std::string &line) { return std::stoi(cell(line, 3)); };
    const auto all = lines("all-table.csv");
    const auto all_meta = nlohmann::json::parse(text("all-meta.json"));
    REQUIRE(all.size() > 1);
    CHECK(!all_meta.contains("NotCorrected"));
    // The table's columns by their header's text (cells are padded); the corrected ones:
    // p corrected, over the raw total, corrected / raw, Q corrected, change corrected.
    const auto columns = [&](const std::string &header, const std::string &name, bool part)
    {
      std::vector<std::size_t> out;
      std::stringstream s(header);
      std::size_t c = 0;
      for (std::string value; std::getline(s, value, ','); c++)
      {
        const auto first = value.find_first_not_of(' ');
        const auto trimmed =
            (first == std::string::npos)
                ? std::string()
                : value.substr(first, value.find_last_not_of(' ') - first + 1);
        if (part ? trimmed.find(name) != std::string::npos : trimmed == name)
        {
          out.push_back(c);
        }
      }
      return out;
    };
    const auto corrected_columns = columns(all[0], "corrected", true);
    REQUIRE(corrected_columns.size() == 5);
    for (const auto &[tag, flags] : runs)
    {
      CAPTURE(tag);
      const int n = static_cast<int>(flags.size());
      const auto part = lines(tag + "-table.csv");
      std::vector<std::string> expected;  // the all run's rows of this run's points
      for (const auto &line : all)
      {
        if (expected.empty() || point(line) <= n)
        {
          expected.push_back(line);
        }
      }
      REQUIRE(part.size() == expected.size());
      CHECK(part[0] == expected[0]);
      std::size_t rows_not_corrected = 0;
      for (std::size_t i = 1; i < part.size(); i++)
      {
        CAPTURE(i);
        REQUIRE(point(part[i]) == point(expected[i]));  // every row in its field's place
        if (flags[point(part[i]) - 1])
        {
          CHECK(part[i] == expected[i]);  // a corrected point: to the bit
          continue;
        }
        rows_not_corrected++;
        CHECK(part[i].find(kFrequencyNotCorrected) != std::string::npos);
        CHECK(part[i].find("DO-NOT-USE") != std::string::npos);
        // Its own information sentence, not the boxed target entry's.
        CHECK(part[i].find(kParticipationV2ResolutionNotCorrected) != std::string::npos);
        CHECK(part[i].find(kParticipationV2ResolutionNotEvaluated) == std::string::npos);
        CHECK(cell(part[i], 9) == cell(expected[i], 9));  // its p raw: the served run's
        // Every corrected cell of the row (a Type row's too).
        for (const std::size_t c : corrected_columns)
        {
          CAPTURE(c);
          CHECK((kNotCorrectedCells == NotCorrectedCells::RAW
                     ? c != 10 || cell(part[i], 10) == cell(part[i], 9)
                     : std::isnan(std::stod(cell(part[i], c)))));
        }
      }
      CHECK(rows_not_corrected > 0);
      const auto meta = nlohmann::json::parse(text(tag + "-meta.json"));
      CHECK(meta.at("NotCorrected") ==
            static_cast<int>(std::count(flags.begin(), flags.end(), 0)));
      REQUIRE(meta.at("Fields").size() == flags.size());
      for (std::size_t F = 0; F < flags.size(); F++)
      {
        CAPTURE(F);
        const auto &entry = meta.at("Fields")[F];
        CHECK(entry.at("Source") == static_cast<int>(F) + 1);
        CHECK((flags[F] ? entry == all_meta.at("Fields")[F]
                        : entry.at("Corrected") == false));
        if (!flags[F])  // a point not corrected: the served run's point and raw total in J
        {
          for (const char *key : {"Source", "Frequency", "Excitation", "RawTotal"})
          {
            CAPTURE(key);
            CHECK(entry.at(key) == all_meta.at("Fields")[F].at(key));
          }
        }
      }
      // The per-owner file: the all run's rows of this run's corrected sources, in order.
      const auto owners = lines(tag + "-owners.csv");
      const auto all_owners = lines("all-owners.csv");
      REQUIRE(!all_owners.empty());
      const auto source = columns(all_owners[0], "source", false);
      REQUIRE(source.size() == 1);
      std::vector<std::string> kept = {all_owners[0]};
      for (std::size_t i = 1; i < all_owners.size(); i++)
      {
        const int s = static_cast<int>(std::stod(cell(all_owners[i], source[0])));
        if (s <= n && flags[s - 1])
        {
          kept.push_back(all_owners[i]);
        }
      }
      CHECK(owners == kept);
    }
  }
  // NotCorrectedRows' two forms by hand: a target entry and an interface outside them.
  MaxwellFieldRaw raw;
  raw.energies.source = 7, raw.energies.domain = 4.0;
  raw.energies.interfaces[1] = {1.0, 0.01};
  raw.energies.interfaces[2] = {0.5, 0.0};
  raw.frequency = 6.5, raw.excitation = 2;
  const std::map<int, std::string> types = {{1, "MA"}, {2, "SA"}};
  std::vector<owners::TargetEntry> entries(1);
  entries[0].index = 1;
  for (const auto cells : {NotCorrectedCells::RAW, NotCorrectedCells::NOT_A_NUMBER})
  {
    const auto rows = NotCorrectedRows(raw, types, {}, entries, cells);
    REQUIRE(rows.size() == 2);
    CHECK(rows[0].point == 7);
    CHECK(rows[0].frequency == 6.5);
    CHECK(rows[0].p_raw == 0.25);
    CHECK(rows[0].q_raw == 1.0 / (0.25 * 0.01));
    CHECK(rows[0].reason == kFrequencyNotCorrected);
    CHECK(ParticipationInformation(rows[0]).find(kParticipationV2ResolutionNotCorrected) !=
          std::string::npos);
    CHECK(rows[0].version4_route);
    CHECK((cells == NotCorrectedCells::RAW
               ? rows[0].p_corrected == 0.25 && rows[0].q_corrected == rows[0].q_raw &&
                     rows[0].p_corrected_raw_total == 0.25
               : std::isnan(rows[0].p_corrected) && std::isnan(rows[0].q_corrected) &&
                     std::isnan(rows[0].p_corrected_raw_total)));
    CHECK(rows[1].coverage == CoverageStatusName(CoverageStatus::NOT_TARGET));
    CHECK(rows[1].reason != kFrequencyNotCorrected);
  }
}

// REFUSED AT LOAD, END TO END (MINOR-5 of the re-check; M2 m6, E-24): the library check at
// load of a driven run that holds the route (the tree's built store, a Version-4 index,
// the switch on) goes on without the old route's keys and stops every rank with them,
// naming every key given in one message (MU8: the refusal printed, the stop dropped).
TEST_CASE("IdentificationV2 Maxwell run REFUSED AT LOAD END TO END: the library check "
          "stops a driven run holding the route and names every old-route key given",
          "[identificationv2][Serial][Parallel]")
{
  const auto dir = std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const nlohmann::json config =
      nlohmann::json::parse(std::ifstream(dir / "metal" / "M1" / "config.json"));
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.problem.type = ProblemType::DRIVEN;
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &m : config["Domains"]["Materials"])
  {
    auto &d = iodata.domains.materials.emplace_back();
    d.attributes = m["Attributes"].get<std::vector<int>>();
    d.epsilon_r.s.fill(m["Permittivity"].get<double>());
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  config::InterfaceDielectricData data;
  data.attributes = iodata.boundaries.pec.attributes;
  data.type = InterfaceDielectric::MA;
  data.t = 0.0076 / 3.8;  // the store's MA layer (0.0076 um, eps 10): the rows pass
  data.epsilon_r = 10.0;
  data.edge_distances = {1.9};
  iodata.boundaries.postpro.dielectric.emplace(1, data);
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = (dir / "p6" / "store-built" / "process-library.json").string();
  request.developer = true;
  request.identification_v2 = true;
  request.target_interfaces = {1};
  iodata.solver.surface_response_correction = request;
  const auto at_load = [&](const std::vector<std::string> &keys)
  {
    iodata.solver.surface_response_correction->old_route_keys = keys;
    std::string stop;
    const std::string printed = test::CaptureStdout(
        [&]
        {
          try
          {
            CheckResponseLibraryAtLoad(iodata, Mpi::World(), false);
          }
          catch (const std::exception &e)
          {
            stop = std::string("STOPPED: ") + e.what();
          }
        });
    return std::make_pair(stop, printed);
  };
  const auto plain = at_load({});
  CAPTURE(plain.first, plain.second);
  CHECK(plain.first.empty());  // the check passes without the keys
  const auto refused = at_load({"TraceCoupling", "SolveTol"});
  CHECK(!refused.first.empty());  // every rank stops
  if (Mpi::Root(Mpi::World()))
  {
    CAPTURE(refused.second);
    CHECK(refused.second.find("\"TraceCoupling\", \"SolveTol\" are keys") !=
          std::string::npos);
  }
  // The driven points' key where the run holds no new route (the switch off): the root
  // forms the refusal and every rank's stop names the key in one text.
  iodata.solver.surface_response_correction->identification_v2 = false;
  iodata.solver.surface_response_correction->corrected_frequencies = {3.0};
  const auto points = at_load({});
  CAPTURE(points.first);
  int named = points.first.find("stops the run (the rows above; nothing was meshed): "
                                "IDENTIFICATION v2: response-correction "
                                "\"CorrectedFrequencies\" is read by the new "
                                "identification alone") != std::string::npos;
  CHECK(named == 1);
  Mpi::GlobalSum(1, &named, Mpi::World());
  CHECK(named == Mpi::Size(Mpi::World()));
}

TEST_CASE(
    "IdentificationV2 Maxwell run A BATCH'S RECORDS BY FIELD (AddMaxwellBatch): every "
    "column moved with its record",
    "[identificationv2][Serial]")
{
  // MINOR-B of the second re-check (its scratch case, widened at the join): a batch of two
  // fields whose records interleave (owner-major) is listed by field, its box columns (thin
  // and served), canonical owners and stored entries moved with their records (the order
  // 0, 2, 1, 3). Would fail: the sort reversed or dropped, a column left in the batch's
  // order.
  MaxwellRunRecord record;
  MaxwellServing served;
  auto &solve = served.solve.solve;
  solve.parts.resize(2);
  solve.records.resize(4);
  for (int k = 0; k < 4; k++)
  {
    solve.records[k].record.field.field = k % 2;
    solve.records[k].record.owner = k / 2;
    solve.owner_c.push_back(10 + k);
    solve.stored_entry.push_back({"Entries3D", fmt::format("k{}", k), "build"});
  }
  solve.boxed_entries = {3};
  solve.box_thin = {{0.0, 1.0, 2.0, 3.0}};
  solve.box_served = {{0.5, 1.5, 2.5, 3.5}};
  served.metadata["Fields"] =
      nlohmann::json::array({nlohmann::json::object(), nlohmann::json::object()});
  served.metadata["Words"] = nlohmann::json::object();
  served.metadata["MaLibraryConvergenceBar"] = 0.01;
  std::vector<MaxwellFieldRaw> raw(2);
  AddMaxwellBatch(record, served, raw);
  {  // a point not corrected needs the energy unit of its raw total: none given, a named
     // stop
    MaxwellRunRecord unit_less;
    const std::vector<char> flags = {0,
                                     0};  // points not corrected alone: nothing else throws
    CHECK_THROWS_AS(AddMaxwellBatch(unit_less, served, raw, flags), std::logic_error);
  }
  REQUIRE(record.owners.records.size() == 4u);
  const int order[4] = {0, 2, 1, 3};
  for (int k = 0; k < 4; k++)
  {
    CAPTURE(k);
    CHECK(record.owners.records[k].record.field.field == k / 2);
    CHECK(record.owners.records[k].record.owner == k % 2);
    CHECK(record.owners.owner_c.at(k) == 10 + order[k]);
    CHECK(record.owners.stored_entry.at(k).key == fmt::format("k{}", order[k]));
  }
  CHECK(record.owners.box_thin == std::vector<std::vector<double>>{{0.0, 2.0, 1.0, 3.0}});
  CHECK(record.owners.box_served == std::vector<std::vector<double>>{{0.5, 2.5, 1.5, 3.5}});
}

TEST_CASE("IdentificationV2 Maxwell run THE BATCH LAW: the fields a batch from the node's "
          "headroom by known answer, a round counted as the larger of the chunk and the "
          "mean placement",
          "[identificationv2][Serial]")
{
  const double chunk = 64.0 * 1024.0 * 1024.0, field = 97666368.0, mean = 15508.0;
  // A chip node of 192 ranks and 1.45e12 B of headroom: sixteen fields, the ceiling.
  CHECK(MaxwellBatchFields(1.45e12, field, chunk, mean, 192) == kMaxwellFieldsPerBatch);
  // Smaller nodes: fewer fields; one where even one field's round is beyond the share.
  CHECK(MaxwellBatchFields(2.6e11, field, chunk, mean, 192) == 10);
  CHECK(MaxwellBatchFields(2.3e11, field, chunk, mean, 192) == 9);
  CHECK(MaxwellBatchFields(2.0e11, field, chunk, mean, 192) == 7);
  CHECK(MaxwellBatchFields(1.5e11, field, chunk, mean, 192) == 1);
  // Nothing read or nothing left: one field a batch.
  CHECK(MaxwellBatchFields(-1.0, field, chunk, mean, 192) == 1);
  CHECK(MaxwellBatchFields(0.0, field, chunk, mean, 192) == 1);
  // Small placements: the round is each rank's chunk (8 x 64 MiB), not the placements alone
  // (which would allow 15 fields here).
  CHECK(MaxwellBatchFields(2.0e10, 1.0e8, chunk, 1000.0, 8) == 11);
  // A run that holds less has more headroom: never fewer fields.
  std::size_t last = 0;
  for (const double H : {1.0e11, 1.5e11, 2.0e11, 2.3e11, 2.6e11, 1.0e12, 1.45e12})
  {
    const std::size_t k = MaxwellBatchFields(H, field, chunk, mean, 192);
    CHECK(k >= last);
    last = k;
  }
}

// THE LAW'S SLACK FOR THE KEY'S PASS'S TERMS (MaxwellBatchSlack; KeptTermsFields): a slack
// read wrong passes every output (terms kept or formed again are the same bits), so it is
// held to the law's own sum: at least 0 at the law's k where a field fits, below 0 past it.
TEST_CASE("IdentificationV2 Maxwell run THE LAW'S SLACK: what the batch law leaves of its "
          "share at its k by known answer, and k fields that fit without their terms "
          "keeping the terms of k - 1",
          "[identificationv2][Serial]")
{
  const double chunk = 64.0 * 1024.0 * 1024.0, field = 97666368.0, mean = 15508.0;
  // 2.6e11 B: ten fields (the law's case above); the slack 2.6e11 / 12 less ten fields'
  // vectors and a round of 192 ranks x 15,508 triangles x (2,048 + 20 x 224) B.
  const double H = 2.6e11;
  const std::size_t k = MaxwellBatchFields(H, field, chunk, mean, 192);
  REQUIRE(k == 10);
  const double slack = MaxwellBatchSlack(H, field, chunk, mean, 192, k);
  CHECK_THAT(slack, Catch::Matchers::WithinAbs(1252647978.6666641, 1.0));
  // THE CASE: ten fields fit without their terms; with each field's terms T and the stored
  // models' chunk's growth by kChunkResidentShare of them (x 1.05), the share holds nine
  // fields' terms, not ten: nine keep theirs, the tenth forms them at its ledger.
  const double grown = 1.0 + kChunkResidentShare;
  const double T = slack / 9.5, round = 192.0 * mean * (2048.0 + 20.0 * 224.0);
  CHECK(10.0 * field + round + grown * 9.0 * T <= kHeadroomShare * H);
  CHECK(10.0 * field + round + grown * 10.0 * T > kHeadroomShare * H);
  CHECK(KeptTermsFields(slack, std::vector<double>(k, T)) == k - 1);
  CHECK(KeptTermsFields(slack, std::vector<double>(k, slack / 11.0)) == k);
  // Ten fields' terms alone fit (10 x slack / 10.2 < slack): nine kept, the growth counted.
  CHECK(KeptTermsFields(slack, std::vector<double>(k, slack / 10.2)) == k - 1);
  CHECK(MaxwellBatchFields(H, field, chunk, mean, 192) == k);  // the law's k: unchanged
  // The slack is the law's sum: at least 0 at its k where a field fits, below 0 at k + 1.
  for (const double h : {2.0e11, 2.3e11, 2.6e11})
  {
    const std::size_t kh = MaxwellBatchFields(h, field, chunk, mean, 192);
    CHECK(MaxwellBatchSlack(h, field, chunk, mean, 192, kh) >= 0.0);
    CHECK(MaxwellBatchSlack(h, field, chunk, mean, 192, kh + 1) < 0.0);
  }
  // At the ceiling (sixteen fields) the slack may hold more: at least 0.
  CHECK(MaxwellBatchFields(1.0e12, field, chunk, mean, 192) == kMaxwellFieldsPerBatch);
  CHECK(MaxwellBatchSlack(1.0e12, field, chunk, mean, 192, kMaxwellFieldsPerBatch) >= 0.0);
  // No field fits (one a batch): below 0, no field keeps its terms; nothing read: infinity.
  CHECK(MaxwellBatchSlack(1.5e11, field, chunk, mean, 192, 1) < 0.0);
  CHECK(MaxwellBatchSlack(0.0, field, chunk, mean, 192, 1) < 0.0);
  CHECK(MaxwellBatchSlack(-1.0, field, chunk, mean, 192, 1) ==
        std::numeric_limits<double>::infinity());
}

// THE DRIVEN SWEEPS' CHOICE (AddDrivenSweepPoint, which both sweeps call): a Linear sweep
// of five samples with "CorrectedFrequencies" naming the samples 0, 3 and 4, walked as a
// sweep walks its post-processed points: the corrected points' sources are exactly the
// named indices + 1, each with its parts made once; the others hold their raw energies
// alone, each in its place with its own sample's frequency.
TEST_CASE("IdentificationV2 Maxwell run THE DRIVEN SWEEPS' CHOICE: a Linear sweep's named "
          "samples 0, 3, 4 corrected, their sources the indices + 1",
          "[identificationv2][Serial]")
{
  const nlohmann::json correction = {{"Library", "fabrication-process.json"},
                                     {"TargetInterfaces", {1}},
                                     {"Developer", true},
                                     {"IdentificationV2", true},
                                     {"CorrectedFrequencies", {6.0, 2.0, 5.0}}};
  const nlohmann::json config = {
      {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
      {"Model", {{"Mesh", "test.msh"}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries", nlohmann::json::object()},
      {"Solver",
       {{"Driven",
         {{"Samples",
           {{{"Type", "Linear"}, {"MinFreq", 2.0}, {"MaxFreq", 6.0}, {"FreqStep", 1.0}}}}}},
        {"SurfaceResponseCorrection", correction}}}};
  const IoData iodata(config, false);
  const auto &request = *iodata.solver.surface_response_correction;
  REQUIRE(request.corrected_indices == std::vector<std::size_t>{0, 3, 4});
  struct Energy
  {
    double energy, loss_tangent;
  };
  struct Cached
  {
    double domain;
    std::map<int, Energy> interfaces;
  };
  struct Recorder  // the batch's two calls, in order
  {
    std::vector<std::pair<int, bool>> points;  // source, corrected
    std::vector<double> frequencies;
    std::vector<char> last_fields;  // the word Add was handed, a corrected point
    void Add(std::array<std::unique_ptr<mfem::ParGridFunction>, 2>,
             const MaxwellFieldRaw &raw, bool last_field)
    {
      points.emplace_back(raw.energies.source, true);
      frequencies.push_back(raw.frequency);
      last_fields.push_back(last_field ? 1 : 0);
    }
    void AddNotCorrected(const MaxwellFieldRaw &raw)
    {
      points.emplace_back(raw.energies.source, false);
      frequencies.push_back(raw.frequency);
    }
  };
  const auto &samples = iodata.solver.driven.sample_f;
  REQUIRE(samples.size() == 5);
  const Units units(1.0,
                    1.0e-3);  // the samples as a run holds them: angular, nondimensional
  std::vector<double> omegas;
  for (double f : samples)
  {
    omegas.push_back(units.Nondimensionalize<Units::ValueType::FREQUENCY>(2 * M_PI * f));
  }
  Recorder batch;
  int parts_made = 0;
  std::vector<int> corrected_sources;
  for (std::size_t omega_i = 0; omega_i < samples.size(); omega_i++)
  {
    const Cached cached{4.0, {{1, {1.0 + omega_i, 0.01}}}};
    const auto make = [&]
    {
      parts_made++;
      return std::array<std::unique_ptr<mfem::ParGridFunction>, 2>{};
    };
    // The last point by the uniform sweep's word; the others by the default (the adaptive
    // sweep's call: false).
    const bool corrected = (omega_i + 1 < samples.size())
                               ? AddDrivenSweepPoint(batch, request, omegas, units, omega_i,
                                                     cached, 2.0 + omega_i, 1, make)
                               : AddDrivenSweepPoint(batch, request, omegas, units, omega_i,
                                                     cached, 2.0 + omega_i, 1, make, true);
    if (corrected)
    {
      corrected_sources.push_back(static_cast<int>(omega_i) + 1);
    }
  }
  CHECK(corrected_sources == std::vector<int>{1, 4, 5});  // the named indices + 1
  CHECK(parts_made == 3);
  const std::vector<std::pair<int, bool>> expected = {
      {1, true}, {2, false}, {3, false}, {4, true}, {5, true}};
  CHECK(batch.points == expected);
  CHECK(batch.frequencies == std::vector<double>{2.0, 3.0, 4.0, 5.0, 6.0});
  CHECK(batch.last_fields == std::vector<char>{0, 0, 1});  // points 1, 4 (default), 5
}

// A point handed another sample's index stops by name on every rank and adds nothing: the
// choice reads the index alone, so a call site's index off by one would choose for the
// point by its neighbour's name.
TEST_CASE("IdentificationV2 Maxwell run THE DRIVEN SWEEPS' CHOICE: a point handed another "
          "sample's index stops by name on every rank",
          "[identificationv2][Serial][Parallel]")
{
  const nlohmann::json config = {
      {"Problem", {{"Type", "Driven"}, {"Output", "test_output"}}},
      {"Model", {{"Mesh", "test.msh"}}},
      {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
      {"Boundaries", nlohmann::json::object()},
      {"Solver",
       {{"Driven",
         {{"Samples",
           {{{"Type", "Linear"}, {"MinFreq", 2.0}, {"MaxFreq", 6.0}, {"FreqStep", 1.0}}}}}},
        {"SurfaceResponseCorrection",
         {{"Library", "fabrication-process.json"},
          {"TargetInterfaces", {1}},
          {"Developer", true},
          {"IdentificationV2", true},
          {"CorrectedFrequencies", {5.0}}}}}}};
  const IoData iodata(config, false);
  const auto &request = *iodata.solver.surface_response_correction;
  const Units units(1.0, 1.0e-3);
  std::vector<double> omegas;
  for (double f : iodata.solver.driven.sample_f)
  {
    omegas.push_back(units.Nondimensionalize<Units::ValueType::FREQUENCY>(2 * M_PI * f));
  }
  REQUIRE(omegas.size() == 5);
  struct Energy
  {
    double energy, loss_tangent;
  };
  struct Cached
  {
    double domain;
    std::map<int, Energy> interfaces;
  };
  struct Counter
  {
    int added = 0;
    void Add(std::array<std::unique_ptr<mfem::ParGridFunction>, 2>, const MaxwellFieldRaw &,
             bool)
    {
      added++;
    }
    void AddNotCorrected(const MaxwellFieldRaw &) { added++; }
  };
  Counter batch;
  const Cached cached{4.0, {{1, {1.0, 0.01}}}};
  const auto hand = [&](std::size_t sample, double frequency)
  {
    try
    {
      AddDrivenSweepPoint(
          batch, request, omegas, units, sample, cached, frequency, 1,
          [] { return std::array<std::unique_ptr<mfem::ParGridFunction>, 2>{}; });
    }
    catch (const std::exception &e)
    {
      return std::string(e.what());
    }
    return std::string();
  };
  CHECK(hand(3, 5.0).empty());  // 5 GHz is sample 3: corrected
  CHECK(hand(2, 4.0).empty());  // 4 GHz is sample 2: not named
  const std::string after = hand(4, 5.0), before = hand(2, 5.0), past = hand(5, 6.0);
  CAPTURE(after, before, past);
  const auto names = [](const std::string &stop, const std::string &index)
  {
    return stop.find("GHz is not the sweep's sample of the index it was handed (" + index +
                     " of 5)") != std::string::npos;
  };
  CHECK(names(after, "4"));
  CHECK(names(before, "2"));
  CHECK(names(past, "5"));
  CHECK(batch.added == 2);          // a stopped point adds nothing
  int stopped = names(after, "4");  // every rank's own stop, summed over the ranks
  Mpi::GlobalSum(1, &stopped, Mpi::World());
  CHECK(stopped == Mpi::Size(Mpi::World()));
}

// THE PROCESS AFTER THE SOLVE IS THE LOAD'S (a batch reads no index): the tree's metal
// fixture on a copy of its built store, the route made with the process the load reads
// (Version4Process), the copy's index removed after the load: one served field (a Maxwell
// batch, ServeMaxwellRun) stops nothing, and the run's R_um, the walk's tau and the feet's
// metal thickness are the load's by their bits. A batch that read the index again would
// stop by name (the index cannot be read).
TEST_CASE_METHOD(palace::test::PerRankTempDir,
                 "IdentificationV2 Maxwell run THE PROCESS AFTER THE SOLVE IS THE LOAD'S: "
                 "the index removed after the load, a served batch stops nothing; R_um, "
                 "tau and the metal thickness the load's by their bits",
                 "[identificationv2][Serial][Parallel]")
{
  const auto dir = std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const nlohmann::json config =
      nlohmann::json::parse(std::ifstream(dir / "metal" / "M1" / "config.json"));
  IoData iodata(Units(1.0e-6, 3.8e-6));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  std::vector<config::MaterialData> materials;
  for (const auto &m : config["Domains"]["Materials"])
  {
    auto &d = materials.emplace_back();
    d.attributes = m["Attributes"].get<std::vector<int>>();
    d.epsilon_r.s.fill(m["Permittivity"].get<double>());
  }
  iodata.domains.materials = materials;
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  iodata.model.mesh = (dir / "metal" / "M1" / "mesh.msh2").string();
  iodata.problem.output = temp_dir.string();
  iodata.solver.order = 2;
  config::InterfaceDielectricData data;
  data.attributes = iodata.boundaries.pec.attributes;
  data.type = InterfaceDielectric::MA;
  data.t = 0.2;
  data.epsilon_r = 2.0;
  config::BoundaryPostData post;  // Palace's operator's entry: no edge distances
  post.dielectric.emplace(1, data);
  data.edge_distances = {1.9};  // the identification's target
  iodata.boundaries.postpro.dielectric.emplace(1, data);
  const auto store = temp_dir / "store-built";
  std::filesystem::copy(dir / "p6" / "store-built", store,
                        std::filesystem::copy_options::recursive);
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.library = (store / "process-library.json").string();
  request.developer = true;
  request.target_interfaces = {1};
  mfem::Mesh serial(iodata.model.mesh);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::ParMesh &pmesh = mesh.Get();
  config::PeriodicBoundaryData periodic;
  MaterialOperator mat_op(materials, periodic, ProblemType::DRIVEN, mesh);
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  SurfacePostOperator surf(post, ProblemType::DRIVEN, mat_op, h1_space, nd_space);
  config::ElectrostaticSolverData::ResponseCorrectionData seam;
  seam.identification_v2 = true;
  seam.preflight_only = true;
  const Version4Run mx_run{store, StoreRunKind::kMaxwell};
  const LibraryProcess load =
      Version4Process(request, iodata.units.GetMeshLengthRelativeScale(), pmesh.GetComm());
  REQUIRE(load.profile);
  const auto route = RouteIdentification(seam, iodata, pmesh, load, &mx_run);
  REQUIRE(route);
  REQUIRE(std::filesystem::remove(store / "process-library.json"));  // after the load
  GridFunction E(nd_space, true);
  mfem::VectorFunctionCoefficient linear(3,
                                         [](const mfem::Vector &x, mfem::Vector &e)
                                         {
                                           e.SetSize(3);
                                           e(0) = 0.5 * x(1);
                                           e(1) = 0.25 - x(0);
                                           e(2) = 1.0 + x(0);
                                         });
  E.Real().ProjectCoefficient(linear);
  E.Imag() = E.Real();
  E.Imag() *= 1.0 / 3.0;
  E.Real().ExchangeFaceNbrData();
  E.Imag().ExchangeFaceNbrData();
  const double volt = iodata.units.Dimensionalize<Units::ValueType::VOLTAGE>(1.0);
  mfem::ParGridFunction re(&nd_space.Get()), im(&nd_space.Get());
  re = E.Real();
  re *= volt;
  im = E.Imag();
  im *= volt;
  const std::vector<MaxwellSolvedField> fields = {{&re, &im}};
  std::vector<MaxwellFieldRaw> raw(1);
  raw[0].energies.source = 1;
  raw[0].energies.interfaces[1] = {surf.GetInterfaceElectricFieldEnergy(1, E, 0.0), 0.0};
  raw[0].energies.domain = 10.0 * raw[0].energies.interfaces[1].energy;
  raw[0].frequency = 5.0;
  raw[0].excitation = 1;
  const auto bits = [](double v) { return std::bit_cast<std::uint64_t>(v); };
  const MaxwellRunInputs kept = MaxwellRunInputsOf(iodata, request, mat_op, surf, pmesh,
                                                   fields, RouteProcess(*route));
  const MaxwellRunInputs at_load =
      MaxwellRunInputsOf(iodata, request, mat_op, surf, pmesh, fields, load);
  CHECK(bits(kept.run.settings.R_um) == bits(at_load.run.settings.R_um));
  CHECK(bits(kept.run.settings.models.walk.tau) ==
        bits(at_load.run.settings.models.walk.tau));
  CHECK(bits(kept.feet.metal_thickness) == bits(at_load.feet.metal_thickness));
  CHECK(kept.feet.metal_thickness > 0.0);
  std::string stop;  // a batch's serving, the index gone: no stop
  std::optional<MaxwellServing> served;
  try
  {
    served.emplace(ServeMaxwellRun(iodata, request, mat_op, surf, pmesh, *route, fields,
                                   raw, {{1, "MA"}}, {}));
  }
  catch (const std::exception &e)
  {
    stop = e.what();
  }
  CHECK(stop.empty());
  REQUIRE(served);
  CHECK((Mpi::Root(Mpi::World()) ? served->metadata["Fields"].size() == 1
                                 : served->metadata.is_null()));
}
