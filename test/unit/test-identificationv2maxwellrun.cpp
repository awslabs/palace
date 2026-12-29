// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <span>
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
#include "models/identificationv2field.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2maxwellrun.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/labels.hpp"
#include "utils/tablecsv.hpp"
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
  const MaxwellRunInputs inputs =
      MaxwellRunInputsOf(iodata, request, materials, surf, pmesh, fields);
  const SolvedRun &run = inputs.run;
  CHECK(run.options.run == StoreRunKind::kMaxwell);
  CHECK(run.volt == volt);
  REQUIRE(run.entries.size() == 1);
  CHECK(run.entries[0].index == 1);
  const LibraryProcess process =
      Version4Process(request, iodata.units.GetMeshLengthRelativeScale());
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
  MaxwellServing other;
  other.solve.solve.parts.resize(1);
  other.solve.solve.records.resize(1);
  other.solve.solve.boxed_entries = {4};
  other.solve.solve.box_thin = {{2.5}};
  other.metadata = {{"Fields", nlohmann::json::array({nlohmann::json::object()})},
                    {"Words", nlohmann::json::object()},
                    {"MaLibraryConvergenceBar", 0.01}};
  MaxwellFieldRaw raw;
  CHECK_THROWS_AS(AddMaxwellBatch(record, other, std::span<const MaxwellFieldRaw>(&raw, 1)),
                  std::logic_error);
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

// THE ROW WRITER OF THE LARGE TABLES (ServedCsvRows): the file's bytes are those the table
// writer gives for the same columns and cells (the header, every column kind and option,
// the non-finite cells, more rows than one block), a table with no row its header; a row
// without a cell and a cell of the other kind are defects.
TEST_CASE("IdentificationV2 Maxwell run THE ROW WRITER: the table writer's bytes",
          "[identificationv2][Serial]")
{
  const auto dir = std::filesystem::temp_directory_path();
  const auto path = dir / "idv2-rows-writer.csv", ref_path = dir / "idv2-rows-table.csv";
  const auto columns = [](Table &table)
  {
    table.insert(Column::Integer("i", "i"));
    table.insert("x", "x (a default number)");
    table.insert(Column::Text("t", "a text"));
    table.insert(Column("y", "y", 0, 2, 5, ""));
    table.insert(Column::Integer("n", "an integer under a long header"));
    table.insert(Column("z", "a number under a header longer than its width", 0, 1, 3));
    table.insert(Column("w", "w", 0, 3, 4, " "));  // a sign neither '+' nor none
  };
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<std::array<double, 4>> cells = {
      {0.0, 0.0, 0.0, 0.0},
      {1.0, -0.0, 1.0, -1.0},
      {2.0, nan, nan, nan},
      {3.0, inf, -inf, inf},
      {4.0, -inf, inf, -inf},
      {5.0, 1e-300, 1e300, 5e-324},
      {-6.0, -1e-300, -1e300, 1.0},
      {nan, 1.5, 2.5, 3.5},
      {inf, 9.999999999999e99, 1e100, 1e-100},
      {-inf, 0.1, 0.2, 0.3},
      {123456789.0, 1.0 / 3.0, 2.0 / 3.0, -1.0 / 7.0}};
  std::uint64_t state = 20261212;  // a fixed stream: more rows than one block holds
  const auto next = [&state]()
  {
    state = state * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(static_cast<std::int64_t>(state >> 11)) * 0x1.0p-40 - 4096.0;
  };
  while (cells.size() < 60000)
  {
    const double a = next(), b = next(), c = next();
    cells.push_back({static_cast<double>(cells.size()), a, b * std::exp(0.05 * c), c});
  }
  const auto text_of = [](std::size_t k)
  { return (k % 3 == 0) ? std::string("-") : fmt::format("word {}; more", k % 1000); };
  TableWithCSVFile ref(ref_path.string());
  columns(ref.table);
  Table table;
  columns(table);
  ServedCsvRows rows(path.string(), std::move(table));
  const std::size_t ci = rows.IndexOf("i"), cx = rows.IndexOf("x"), ct = rows.IndexOf("t"),
                    cy = rows.IndexOf("y"), cn = rows.IndexOf("n"), cz = rows.IndexOf("z"),
                    cw = rows.IndexOf("w");
  CHECK_THROWS_AS(rows.IndexOf("none"), std::out_of_range);
  const auto seconds = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  auto lap = std::chrono::steady_clock::now();
  for (std::size_t k = 0; k < cells.size(); k++)
  {
    const auto &c = cells[k];
    ref.table["i"] << c[0];
    ref.table["x"] << c[1];
    ref.table["t"] << text_of(k);
    ref.table["y"] << c[2];
    ref.table["n"] << static_cast<double>(static_cast<int>(k) - 7);
    ref.table["z"] << c[3];
    ref.table["w"] << -0.5 * c[1];
  }
  ref.WriteFullTableTrunc();
  const double table_seconds = seconds(lap);
  lap = std::chrono::steady_clock::now();
  for (std::size_t k = 0; k < cells.size(); k++)
  {
    const auto &c = cells[k];
    rows.Number(cz, c[3]);  // any order of a row's cells
    rows.Text(ct, text_of(k));
    rows.Number(ci, c[0]);
    rows.Number(cn, static_cast<double>(static_cast<int>(k) - 7));
    rows.Number(cy, c[2]);
    rows.Number(cx, c[1]);
    rows.Number(cw, -0.5 * c[1]);
    rows.EndRow();
  }
  CHECK(rows.Rows() == cells.size());
  CHECK_THROWS_AS(rows.Number(ct, 1.0), std::logic_error);
  CHECK_THROWS_AS(rows.Text(cx, "a"), std::logic_error);
  rows.Number(cx, 1.0);
  CHECK_THROWS_AS(rows.EndRow(), std::logic_error);  // a row without its other cells
  rows.Close();
  const double rows_seconds = seconds(lap);
  const auto bytes = [](const std::filesystem::path &file)
  {
    std::ifstream in(file, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(in)), {});
  };
  const std::string written = bytes(path), table_written = bytes(ref_path);
  CHECK(written.size() > 2 * ServedCsvRows::kBlockBytes);
  CHECK(written.size() == table_written.size());
  CHECK(written == table_written);
  // The two writers' rates on this file (information; no bar).
  WARN(fmt::format("the row writer {:.3f} s, the table writer {:.3f} s for {} bytes "
                   "({:.0f} and {:.0f} MB/s)",
                   rows_seconds, table_seconds, written.size(),
                   1e-6 * written.size() / rows_seconds,
                   1e-6 * written.size() / table_seconds));
  // No row: the header alone, as the table writes it.
  {
    TableWithCSVFile empty_ref(ref_path.string());
    columns(empty_ref.table);
    empty_ref.WriteFullTableTrunc();
    Table empty;
    columns(empty);
    ServedCsvRows none(path.string(), std::move(empty));
    none.Close();
    CHECK(bytes(path) == bytes(ref_path));
    CHECK(!bytes(path).empty());
  }
  std::filesystem::remove(path), std::filesystem::remove(ref_path);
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
// mode, adaptive rounds or FluxRecovery on a target; an electrostatic run, a Version-3
// library or the switch off: no refusal.
TEST_CASE("IdentificationV2 Maxwell run THE REFUSALS AT LOAD: the parked modes, adaptive "
          "rounds and FluxRecovery on a target, by name",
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
  iodata.model.refinement.max_it = 2;
  CHECK(MaxwellRouteRefusalAtLoad(iodata, request, true).find("MaxIts") !=
        std::string::npos);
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
  const MaxwellRunInputs inputs =
      MaxwellRunInputsOf(iodata, request, mat_op, surf, pmesh, fields);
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
  }
  else
  {
    CHECK(served.metadata.is_null());
    CHECK(served.rows.empty());
  }
}

TEST_CASE("IdentificationV2 Maxwell run THE BATCH LAW: the held fields' share of a node's "
          "headroom gives the fields a batch, within one and its most",
          "[identificationv2][Serial]")
{
  // MaxwellBatchFields: floor((kHeadroomShare x headroom - once) / field), at least 1, at
  // most kMaxwellFieldsPerBatchMost; 1 when a number is missing (zero, negative: the
  // headroom not read; not a number).
  const double GiB = 1073741824.0, MiB = 1048576.0;
  CHECK(kHeadroomShare == 1.0 / 12.0);
  CHECK(MaxwellBatchFields(42.0 * GiB, 1.0 * GiB) == 3);  // 3.5: the floor
  CHECK(MaxwellBatchFields(47.9 * GiB, 1.0 * GiB) == 3);  // floor, never above
  CHECK(MaxwellBatchFields(54.0 * GiB, 1.0 * GiB) == 4);
  CHECK(MaxwellBatchFields(18.0 * GiB, 1.0 * GiB) == 1);
  CHECK(MaxwellBatchFields(6.0 * GiB, 1.0 * GiB) == 1);  // below one: one field a batch
  CHECK(MaxwellBatchFields(131.0 * GiB, 92.0 * MiB) == kMaxwellFieldsPerBatchMost);
  CHECK(MaxwellBatchFields(1.0e300, 1.0e-300) == kMaxwellFieldsPerBatchMost);
  REQUIRE(kMaxwellFieldsPerBatchMost == 16);
  CHECK(MaxwellBatchFields(186.0 * MiB, MiB) == 15);  // 15.5: the floor
  CHECK(MaxwellBatchFields(198.0 * MiB, MiB) == 16);  // 16.5: the most
  CHECK(MaxwellBatchFields(1980.0 * MiB, MiB) == 16);
  // WITH ONE CHUNK OF THE STORED MODELS: floor((share x headroom - once) / field): the
  // second chip's counts (once 6.098 GB; a field 1.4316 GB) on its node (a headroom of
  // 1.45e12 bytes: 80 fields fit: the most) and on smaller nodes.
  const double once = 6.098e9, field = 1.4316e9;
  CHECK(MaxwellBatchFields(1.45e12, field, once) == 16);
  CHECK(MaxwellBatchFields(330.0 * GiB, field, once) == 16);  // 16.4
  CHECK(MaxwellBatchFields(320.0 * GiB, field, once) == 15);  // 15.7
  CHECK(MaxwellBatchFields(120.0 * GiB, field, once) == 3);   // 3.2
  CHECK(MaxwellBatchFields(90.0 * GiB, field, once) == 1);    // 1.4
  CHECK(MaxwellBatchFields(80.0 * GiB, field, once) == 1);    // 0.7: one field a batch
  CHECK(MaxwellBatchFields(60.0 * GiB, field, once) == 1);    // once beyond the share
  CHECK(MaxwellBatchFields(66.0 * GiB, 1.0 * GiB, 1.0 * GiB) == 4);  // 4.5
  // IT GROWS WHEN THE RUN HOLDS LESS (a share of the resident memory shrank with every
  // saving: three fields a batch became one): a node of 256 GiB, the run's resident
  // memory at the first field 180, 130 and 50 GiB.
  CHECK(MaxwellBatchFields(HeadroomBytes(256.0 * GiB, 180.0 * GiB, 0.0), field, once) == 1);
  CHECK(MaxwellBatchFields(HeadroomBytes(256.0 * GiB, 130.0 * GiB, 0.0), field, once) == 3);
  CHECK(MaxwellBatchFields(HeadroomBytes(256.0 * GiB, 50.0 * GiB, 0.0), field, once) == 8);
  // A share given by the caller.
  CHECK(MaxwellBatchFields(199.0 * GiB, 1.43e9, 6.1e9, 0.10) == 10);
  CHECK(MaxwellBatchFields(199.0 * GiB, 0.84e9, 6.1e9, 0.10) == 16);  // 18.2: the most
  CHECK(MaxwellBatchFields(199.0 * GiB, 1.43e9, 0.0, 0.05) == 7);
  CHECK(MaxwellBatchFields(199.0 * GiB, 1.43e9, 30.0e9, 0.10) == 1);  // once beyond it
  for (const double bad : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()})
  {
    CHECK(MaxwellBatchFields(bad, MiB) == 1);
    CHECK(MaxwellBatchFields(GiB, bad) == 1);
  }
}
