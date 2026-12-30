// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "fem/fespace.hpp"
#include "fem/gridfunction.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "fixtures.hpp"
#include "models/identificationv2electrostaticserving.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2walk.hpp"
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "models/surfaceresponselocator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
#include "utils/constants.hpp"
#include "utils/labels.hpp"

namespace palace
{
using namespace identv2;
using Catch::Matchers::WithinRel;

namespace
{

constexpr std::size_t kSA = 0, kMA = 2;

// One part's serving result by hand: three target entries (SA 1, MA 2, SA 3 boxed), the
// totals in J (E_raw 10, E_cons 8; SA's near-edge energy 2 of which 0.06 raw; MA's 1, none
// raw; two served pieces without D), the rows' U_e and an MA value beyond its bar on 2.
std::vector<owners::TargetEntry> HandEntries()
{
  std::vector<owners::TargetEntry> entries(3);
  entries[0].index = 1, entries[0].type = static_cast<int>(InterfaceDielectric::SA);
  entries[1].index = 2, entries[1].type = static_cast<int>(InterfaceDielectric::MA);
  entries[2].index = 3, entries[2].type = static_cast<int>(InterfaceDielectric::SA);
  entries[2].boxed = true;
  return entries;
}

ServedPartResult HandPart()
{
  ServedPartResult part;
  part.totals.raw_total = 10.0, part.totals.consistent_total = 8.0;
  part.totals.near_edge[kSA] = 2.0, part.totals.near_edge[kMA] = 1.0;
  part.totals.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][kSA] = 0.06;
  part.totals.by_cause[static_cast<std::size_t>(ServedBy::kStoredModel)][kSA] = 1.94;
  part.totals.by_cause[static_cast<std::size_t>(ServedBy::kStoredModel)][kMA] = 1.0;
  part.totals.pieces_without_d["D-ABSENT"] = 2;
  for (const auto &[entry, type, corrected] :
       {std::tuple{0, kSA, 0.5}, std::tuple{1, kMA, 0.25}, std::tuple{2, kSA, 0.75}})
  {
    V2Row &row = part.rows.rows.emplace_back();
    row.entry = entry, row.type = type, row.corrected = corrected;
    row.boxed = entry == 2;  // WR-R31, WR-R37: its box's row and its box's own coverage
    row.box_near = row.boxed ? 0.5 : 0.0, row.box_raw = row.boxed ? 0.1 : 0.0;
  }
  part.ma.beyond_entry = {0.0, 0.01, 0.0};
  return part;
}

SourceRawEnergies HandRaw()
{
  SourceRawEnergies raw;
  raw.source = 7, raw.domain = 10.0;
  raw.interfaces = {
      {1, {0.4, 1.0e-3}}, {2, {0.2, 2.0e-3}}, {3, {0.1, 0.0}}, {4, {0.05, 1.0e-3}}};
  return raw;
}

}  // namespace

TEST_CASE("IdentificationV2 serving THE COVERAGE STATUS FROM SHARES: today's chain, and "
          "the new route's word on the near-edge energy and its raw part",
          "[identificationv2][Serial]")
{
  const CoverageThresholds bars{0.02, 0.05};
  CHECK(CoverageStatusOfShares(0.0, 0.0, 0.0, 0.0, bars) == CoverageStatus::OK);
  CHECK(CoverageStatusOfShares(0.0, 0.0, 0.02, 0.0, bars) == CoverageStatus::OK);
  CHECK(CoverageStatusOfShares(0.0, 0.0, 0.0201, 0.0, bars) == CoverageStatus::LOW);
  CHECK(CoverageStatusOfShares(0.0, 0.0, 0.01, 0.0101, bars) == CoverageStatus::LOW);
  CHECK(CoverageStatusOfShares(0.0, 0.0, 0.05, 0.0, bars) == CoverageStatus::LOW);
  CHECK(CoverageStatusOfShares(0.0, 0.0, 0.0501, 0.0, bars) == CoverageStatus::PARTIAL);
  CHECK(CoverageStatusOfShares(-1.0e-10, 0.0, 0.0, 0.0, bars) == CoverageStatus::OK);
  CHECK(CoverageStatusOfShares(-2.0e-9, 0.0, 0.0, 0.0, bars) ==
        CoverageStatus::INCONSISTENT);
  CHECK(CoverageStatusOfShares(0.0, 0.0501, 0.0, 0.0, bars) ==
        CoverageStatus::NOT_ACHIEVABLE);
  CHECK(CoverageStatusOfShares(0.0, 0.05, 0.06, 0.0, bars) == CoverageStatus::PARTIAL);
  // The new route's word (WR-R12 QC): the raw part is uncovered and missing at once.
  V2Totals totals;
  CHECK(V2CoverageOf(totals, kSA, bars).status == CoverageStatus::NO_ENERGY);
  CHECK(std::isnan(V2CoverageOf(totals, kSA, bars).raw_share));
  totals.near_edge[kSA] = 2.0;
  CHECK(V2CoverageOf(totals, kSA, bars).status == CoverageStatus::OK);
  CHECK(V2CoverageOf(totals, kSA, bars).raw_share == 0.0);
  totals.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][kSA] = 0.06;
  totals.by_cause[static_cast<std::size_t>(ServedBy::kSectionDrive)][kSA] = 1.0;
  CHECK(V2CoverageOf(totals, kSA, bars).status == CoverageStatus::LOW);
  CHECK(V2CoverageOf(totals, kSA, bars).raw_share == 0.06 / 2.0);
  totals.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][kSA] = 2.0;
  CHECK(V2CoverageOf(totals, kSA, bars).status == CoverageStatus::PARTIAL);
  CHECK(V2CoverageOf(totals, kMA, bars).status == CoverageStatus::NO_ENERGY);
  // A boxed row's coverage (WR-R37): its box's own raw share.
  V2Row box;
  CHECK((V2BoxCoverageOf(box, bars).status == CoverageStatus::NO_ENERGY &&
         std::isnan(V2BoxCoverageOf(box, bars).raw_share)));
  box.box_near = 2.0, box.box_raw = 0.06;
  CHECK((V2BoxCoverageOf(box, bars).status == CoverageStatus::LOW &&
         V2BoxCoverageOf(box, bars).raw_share == 0.03));
  box.box_raw = 0.0;
  CHECK(V2BoxCoverageOf(box, bars).status == CoverageStatus::OK);
}

TEST_CASE("IdentificationV2 serving THE ROWS OF A SOURCE on the new route: both totals, "
          "the coverage word, the flags and DO-NOT-USE until the route's census",
          "[identificationv2][Serial]")
{
  const auto entries = HandEntries();
  const ServedPartResult part = HandPart();
  const SourceRawEnergies raw = HandRaw();
  const std::map<int, std::string> types = {{1, "SA"}, {2, "MA"}, {3, "SA"}, {4, "MS"}};
  const CoverageThresholds bars{0.02, 0.05};
  const auto rows = V2ParticipationRows(raw, types, {3}, entries, part, bars);
  REQUIRE(rows.size() == 4);
  for (std::size_t k = 0; k < rows.size(); k++)
  {
    CAPTURE(k);
    CHECK(rows[k].point == 7);
    CHECK(rows[k].interface == static_cast<int>(k) + 1);
    CHECK(rows[k].p_raw == raw.interfaces.at(rows[k].interface).energy / 10.0);
  }
  // SA 1: U / E_cons and U / E_raw, the Type's coverage LOW at its raw share 3 percent.
  CHECK(rows[0].p_corrected == 0.5 / 8.0);
  CHECK(rows[0].p_corrected_raw_total == 0.5 / 10.0);
  CHECK(rows[0].q_corrected == 1.0 / ((0.5 / 8.0) * 1.0e-3));
  CHECK(rows[0].coverage == "LOW");
  CHECK(rows[0].uncovered_share == 0.06 / 2.0);
  CHECK(rows[0].version4_route);
  CHECK(rows[0].econs_partial);
  CHECK_FALSE(rows[0].ma_library_unconverged);
  // MA 2: served beyond its bar on this entry; nothing raw: OK.
  CHECK(rows[1].p_corrected == 0.25 / 8.0);
  CHECK(rows[1].p_corrected_raw_total == 0.25 / 10.0);
  CHECK(rows[1].coverage == "OK");
  CHECK(rows[1].ma_library_unconverged);
  // SA 3 boxed: evaluated by its box, its box's own coverage (raw 0.1 of 0.5); MS 4: no
  // target entry.
  CHECK(rows[2].region);
  CHECK(rows[2].p_corrected == 0.75 / 8.0);
  CHECK(rows[2].p_corrected_raw_total == 0.75 / 10.0);
  CHECK(rows[2].reason.empty());
  CHECK(rows[2].coverage == "PARTIAL");
  CHECK(rows[2].uncovered_share == 0.1 / 0.5);
  CHECK(rows[3].coverage == "NOT-TARGET");
  CHECK_FALSE(rows[3].version4_route);
  CHECK(std::isnan(rows[3].p_corrected_raw_total));
  // The words (the table's own functions): DO-NOT-USE with the information sentence.
  const auto verdict = BuiltInParticipationVerdictBars();
  for (const std::size_t k : {0, 1})
  {
    CAPTURE(k);
    CHECK(ParticipationSummary(rows[k], verdict) == kParticipationSummaryDoNotUse);
    CHECK(ParticipationInformation(rows[k]).find(kParticipationV2ResolutionNotEvaluated) !=
          std::string::npos);
    CHECK(ParticipationFlags(rows[k]).find(kParticipationEconsPartialFlag) !=
          std::string::npos);
  }
  // Review C minor 1: DO-NOT-USE by the route's own rule, not by the absence of its
  // resolution's input: a row the bars would read OK reads DO-NOT-USE on the route.
  SurfaceParticipationRow ok = rows[0];
  ok.resolution = "RESOLVED", ok.coverage = "OK", ok.region = false, ok.marked = false;
  ok.sheet_not_served = false, ok.library_mismatch = false, ok.gates = {};
  ok.version4_route = false;
  CHECK(ParticipationSummary(ok, verdict) == kParticipationSummaryOk);
  ok.version4_route = true;
  CHECK(ParticipationSummary(ok, verdict) == kParticipationSummaryDoNotUse);
  CHECK(ParticipationFlags(rows[1]).find(kParticipationMaLibraryUnconvergedFlag) !=
        std::string::npos);
  CHECK(ParticipationFlags(rows[0]).find(kParticipationMaLibraryUnconvergedFlag) ==
        std::string::npos);
  CHECK(ParticipationInformation(rows[3]).empty());
  // The Type totals: the new column summed over the unboxed target rows, the flags ORed.
  const auto with_totals = AddParticipationTypeTotals(rows);
  std::map<std::string, const SurfaceParticipationRow *> total;
  for (const auto &row : with_totals)
  {
    if (row.type_total)
    {
      total[row.type] = &row;
    }
  }
  REQUIRE(total.size() == 2);
  CHECK(total.at("SA")->p_corrected_raw_total == 0.5 / 10.0);
  CHECK(total.at("MA")->p_corrected_raw_total == 0.25 / 10.0);
  CHECK(total.at("MA")->ma_library_unconverged);
  CHECK_FALSE(total.at("SA")->ma_library_unconverged);
  CHECK(total.at("SA")->econs_partial);
  // Nothing without D: no ECONS-PARTIAL.
  ServedPartResult whole = part;
  whole.totals.pieces_without_d.clear();
  CHECK_FALSE(V2ParticipationRows(raw, types, {3}, entries, whole, bars)[0].econs_partial);
  ServedPartResult short_rows = part;
  short_rows.rows.rows.pop_back();
  CHECK_THROWS_AS(V2ParticipationRows(raw, types, {3}, entries, short_rows, bars),
                  std::logic_error);
}

namespace
{

std::vector<std::string> Fields(const std::string &line)
{
  std::vector<std::string> fields;
  std::size_t start = 0;
  while (start <= line.size())
  {
    const std::size_t end = std::min(line.find(',', start), line.size());
    std::string field = line.substr(start, end - start);
    field.erase(0, field.find_first_not_of(' '));
    fields.push_back(field);
    start = end + 1;
  }
  return fields;
}

}  // namespace

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 serving THE TABLE OF THE NEW ROUTE: the column over the "
                 "raw total beside p corrected; today's table without it",
                 "[identificationv2][Serial]")
{
  const std::map<int, std::string> types = {{1, "SA"}, {2, "MA"}, {3, "SA"}, {4, "MS"}};
  const auto rows = V2ParticipationRows(HandRaw(), types, {3}, HandEntries(), HandPart(),
                                        CoverageThresholds{0.02, 0.05});
  std::map<bool, std::vector<std::string>> headers;
  for (const bool v2 : {false, true})
  {
    CAPTURE(v2);
    const auto path = temp_dir / (v2 ? "v2.csv" : "today.csv");
    SurfaceParticipationTable table(path.string(), "Electrostatic", 2,
                                    BuiltInParticipationVerdictBars());
    if (v2)
    {
      table.UseRawTotalColumn();  // as the run that takes the route calls it
    }
    for (const auto &row : rows)
    {
      table.AddRow(row);
    }
    table.FinishLevel(1, 1000, true, MPI_COMM_WORLD);
    std::ifstream in(path);
    std::string line;
    std::getline(in, line);
    headers[v2] = Fields(line);
    const auto &h = headers[v2];
    const auto at = std::find(h.begin(), h.end(), "p corrected over the raw total");
    if (!v2)
    {
      CHECK(at == h.end());
      continue;
    }
    REQUIRE(at != h.end());
    REQUIRE(at != h.begin());
    CHECK(*(at - 1) == "p corrected (fixed-trace)");
    const std::size_t column = static_cast<std::size_t>(at - h.begin());
    const std::size_t interface =
        static_cast<std::size_t>(std::find(h.begin(), h.end(), "interface") - h.begin());
    const std::size_t scope =
        static_cast<std::size_t>(std::find(h.begin(), h.end(), "scope") - h.begin());
    int read = 0;
    while (std::getline(in, line))
    {
      const auto f = Fields(line);
      REQUIRE(f.size() == h.size());
      if (f[scope] == "interface" && std::stod(f[interface]) == 1.0)
      {
        CHECK_THAT(std::stod(f[column]), WithinRel(0.05, 1.0e-9));
        read++;
      }
    }
    CHECK(read == 1);
  }
  // Today's columns are the new table's without the one column.
  auto v2 = headers[true];
  v2.erase(std::find(v2.begin(), v2.end(), "p corrected over the raw total"));
  CHECK(v2 == headers[false]);
}

TEST_CASE("IdentificationV2 serving THE SURFACE DENSITY: Palace's interface coefficient at "
          "the samples, summed with their weights, is Palace's interface energy",
          "[identificationv2][Serial][Parallel]")
{
  auto serial = mfem::Mesh::MakeCartesian3D(2, 2, 1, mfem::Element::TETRAHEDRON);
  int top = -1;
  mfem::Vector center(3);
  for (int be = 0; be < serial.GetNBE(); be++)
  {
    auto *T = serial.GetBdrElementTransformation(be);
    T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), center);
    if (std::abs(center(2) - 1.0) < 1e-12)
    {
      top = serial.GetBdrAttribute(be);
      break;
    }
  }
  REQUIRE(top > 0);
  Mesh mesh(std::make_unique<mfem::ParMesh>(Mpi::World(), serial));
  mfem::H1_FECollection h1(2, 3);
  mfem::ND_FECollection nd(2, 3);
  FiniteElementSpace h1_space(mesh, &h1), nd_space(mesh, &nd);
  fem::DefaultIntegrationOrder::p_trial = 2;
  config::PeriodicBoundaryData periodic;
  GridFunction field(nd_space, false);
  mfem::VectorFunctionCoefficient linear(3,
                                         [](const mfem::Vector &x, mfem::Vector &E)
                                         {
                                           E.SetSize(3);
                                           E(0) = 0.5 * x(1);
                                           E(1) = 0.25 - x(0);
                                           E(2) = 1.0 + x(0);
                                         });
  field.Real().ProjectCoefficient(linear);
  field.Real().ExchangeFaceNbrData();
  mfem::ParMesh &pmesh = mesh.Get();
  // SA and MA read the vacuum side of the face, MS its dielectric side (Palace's rule).
  for (const auto type :
       {InterfaceDielectric::SA, InterfaceDielectric::MA, InterfaceDielectric::MS})
  {
    CAPTURE(static_cast<int>(type));
    config::MaterialData material;
    material.attributes = {1};
    material.epsilon_r.s.fill(type == InterfaceDielectric::MS ? 3.0 : 1.0);
    MaterialOperator materials({material}, periodic, ProblemType::ELECTROSTATIC, mesh);
    config::InterfaceDielectricData data;
    data.attributes = {top};
    data.type = type;
    data.t = 0.2;
    data.epsilon_r = 2.0;
    config::BoundaryPostData post;
    post.dielectric.emplace(1, data);
    SurfacePostOperator surf(post, ProblemType::ELECTROSTATIC, materials, h1_space,
                             nd_space);
    const double reference = surf.GetInterfaceElectricFieldEnergy(1, field, 0.0);
    auto coefficient =
        surf.eps_surfs.at(1).GetUnfilteredCoefficient(field, nullptr, materials);
    double sum = 0.0;
    for (int be = 0; be < pmesh.GetNBE(); be++)
    {
      if (pmesh.GetBdrAttribute(be) != top)
      {
        continue;
      }
      auto *T = pmesh.GetBdrElementTransformation(be);
      const auto &rule = mfem::IntRules.Get(T->GetGeometryType(), 6);
      std::vector<std::pair<Point3, double>> samples;
      for (int q = 0; q < rule.GetNPoints(); q++)
      {
        const mfem::IntegrationPoint &ip = rule.IntPoint(q);
        T->SetIntPoint(&ip);
        mfem::Vector x(3);
        T->Transform(ip, x);
        samples.push_back({{x(0), x(1), x(2)}, ip.weight * T->Weight()});
      }
      for (const auto &[x, weight] : samples)
      {
        sum += weight * InterfaceDensityAt(*coefficient, pmesh, 1, be, x);
      }
      // A point of the plane OUTSIDE be reads be's own density extended (owner cells'
      // signed parts have samples there): the quadratic through three inside points of a
      // line predicts it at reference (-1, 1/3); a point off the plane stops.
      const auto at = [&](double s)
      {
        mfem::IntegrationPoint p;
        p.Set2(s, 1.0 / 3.0);
        mfem::Vector y(3);
        T->Transform(p, y);
        return Point3{y(0), y(1), y(2)};
      };
      const auto f = [&](double s)
      { return InterfaceDensityAt(*coefficient, pmesh, 1, be, at(s)); };
      const double s = -1.0, a = 0.1, b = 0.3, c = 0.5;
      const double predicted = (s - b) * (s - c) / ((a - b) * (a - c)) * f(a) +
                               (s - a) * (s - c) / ((b - a) * (b - c)) * f(b) +
                               (s - a) * (s - b) / ((c - a) * (c - b)) * f(c);
      CHECK_THAT(f(s), WithinRel(predicted, 1.0e-9));
      Point3 off = at(b);
      off[2] += 0.5;
      CHECK_THROWS_AS(InterfaceDensityAt(*coefficient, pmesh, 1, be, off),
                      std::runtime_error);
    }
    Mpi::GlobalSum(1, &sum, Mpi::World());
    CHECK(reference > 0.0);
    CHECK_THAT(sum, WithinRel(reference, 1.0e-12));
  }
}

TEST_CASE(
    "IdentificationV2 serving THE SURFACE DENSITY'S PLANE BAR: a tiny element far from "
    "the origin holds its samples' rounding",
    "[identificationv2][Serial]")
{
  // A sample is a point of its element's plane to its coordinates' rounding: on an element
  // of scale 1e-6 at 0.6 from the origin (a nondimensional mesh's sliver) a few ulps off
  // the plane is a point of it; 1e-12 off is not.
  auto serial = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::TETRAHEDRON, 1.0e-6,
                                            1.0e-6, 1.0e-6);
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    for (int d = 0; d < 3; d++)
    {
      x[d] += 0.6;
    }
  }
  mfem::ParMesh pmesh(MPI_COMM_SELF, serial);
  mfem::ConstantCoefficient density(2.0);
  const double weight = electromagnetics::TimeAverageWeight(false);
  int checked = 0;
  for (int be = 0; be < pmesh.GetNBE(); be++)
  {
    auto *T = pmesh.GetBdrElementTransformation(be);
    mfem::Vector c(3), n(3);
    T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), c);
    if (std::abs(c(2) - (0.6 + 1.0e-6)) > 1.0e-12)
    {
      continue;  // the top face z = 0.6 + 1e-6
    }
    Point3 x{c(0), c(1), c(2)};
    x[2] = std::nextafter(std::nextafter(x[2], 1.0), 1.0);
    x[2] = std::nextafter(std::nextafter(x[2], 1.0), 1.0);
    CHECK(InterfaceDensityAt(density, pmesh, 1, be, x) == 2.0 * weight);
    x[2] = c(2) + 1.0e-12;
    CHECK_THROWS_AS(InterfaceDensityAt(density, pmesh, 1, be, x), std::runtime_error);
    checked++;
  }
  CHECK(checked == 2);
}

namespace
{

// A density of the boundary element number k: a polynomial of degree 2 on the plane z =
// 0.5, another on every element; positive on [0, 2]^2.
double ElementPolynomialAt(int k, double x, double y)
{
  return 1.0 + 0.37 * k + (0.5 + 0.1 * k) * x - 0.3 * y + (0.2 + 0.05 * k) * x * y;
}

class ElementPolynomial : public mfem::Coefficient
{
public:
  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    mfem::Vector x(3);
    T.Transform(ip, x);
    return ElementPolynomialAt(T.ElementNo, x(0), x(1));
  }
};

}  // namespace

TEST_CASE("IdentificationV2 serving THE SURFACE DENSITY'S SIGNED NODES: a circular segment "
          "reads its own element's polynomial extended, not the holder's",
          "[identificationv2][Serial]")
{
  // Ruling WR-R74. P4 integrates a circular segment as the sector about the arc's centre c
  // minus the triangle (c, E, A) (AppendRegionSamples, design note 4.4). With c a metal
  // vertex up to about R away, most nodes of both pieces lie OUTSIDE the element on its
  // plane, where their common part cancels on the ELEMENT'S OWN density extended. Read on
  // the element that holds a node, two different rules meet a discontinuous integrand:
  // wrong, silently. Each top element carries its own polynomial here; a segment inside
  // one element, its nodes reaching 1.01 reference units outside it (the largest reach on
  // the served twins, E-21's reading), is read against the converged integral of that
  // element's polynomial. THE FLOOR of the cancellation is the rounding of the sector and
  // the triangle, not of the segment: |error| <= 64 eps x the gross sum of |w rho|.
  // Measured here (reach 1.03, beta 0.061 rad): gross 725 x the segment, error 7.6e-13 of
  // the segment (4.7 eps x gross); read on the holders, the segment is off by 4.3 x itself.
  auto serial =
      mfem::Mesh::MakeCartesian3D(4, 4, 1, mfem::Element::TETRAHEDRON, 2.0, 2.0, 0.5);
  mfem::ParMesh pmesh(MPI_COMM_SELF, serial);
  const double z = 0.5;
  // A point's flag and reach outside element be in its reference units (max(-xi, -eta,
  // xi + eta - 1)); the top element holding a point (-1: none).
  const auto reference = [&](int be, double x, double y)
  {
    mfem::IsoparametricTransformation T;
    pmesh.GetBdrElementTransformation(be, &T);
    mfem::InverseElementTransformation inverse(&T);
    inverse.SetSolverType(mfem::InverseElementTransformation::Newton);
    inverse.SetInitialGuessType(mfem::InverseElementTransformation::Center);
    double p[3] = {x, y, z};
    mfem::Vector point(p, 3);
    mfem::IntegrationPoint ip;
    const int found = inverse.Transform(point, ip);
    return std::make_pair(found, std::max({-ip.x, -ip.y, ip.x + ip.y - 1.0}));
  };
  const auto holder = [&](double x, double y)
  {
    for (int be = 0; be < pmesh.GetNBE(); be++)
    {
      mfem::Vector c(3);
      auto *T = pmesh.GetBdrElementTransformation(be);
      T->Transform(mfem::Geometries.GetCenter(T->GetGeometryType()), c);
      if (std::abs(c(2) - z) < 1.0e-12 &&
          reference(be, x, y).first == mfem::InverseElementTransformation::Inside)
      {
        return be;
      }
    }
    return -1;
  };
  const int k = holder(1.85, 1.8);
  REQUIRE(k >= 0);
  // The chord through the element's centroid g across u = (1, 1) / sqrt 2, its half the
  // inradius's half: the segment lies in the incircle; its centre c = g - L u.
  mfem::Array<int> vs;
  pmesh.GetBdrElementVertices(k, vs);
  REQUIRE(vs.Size() == 3);
  std::array<owners::Point2, 3> v{};
  for (int i = 0; i < 3; i++)
  {
    v[i] = {pmesh.GetVertex(vs[i])[0], pmesh.GetVertex(vs[i])[1]};
  }
  const owners::Point2 g{(v[0][0] + v[1][0] + v[2][0]) / 3.0,
                         (v[0][1] + v[1][1] + v[2][1]) / 3.0};
  const double area = 0.5 * std::abs((v[1][0] - v[0][0]) * (v[2][1] - v[0][1]) -
                                     (v[1][1] - v[0][1]) * (v[2][0] - v[0][0])),
               perimeter = std::hypot(v[1][0] - v[0][0], v[1][1] - v[0][1]) +
                           std::hypot(v[2][0] - v[1][0], v[2][1] - v[1][1]) +
                           std::hypot(v[0][0] - v[2][0], v[0][1] - v[2][1]),
               half = area / perimeter;
  const owners::Point2 u{std::sqrt(0.5), std::sqrt(0.5)};
  const auto rules = owners::MfemPieceRules(2);
  std::vector<owners::Sample> samples;
  owners::CircularSegment cs;
  double reach = 0.0;
  for (double L = 0.3; L < 1.6 && reach < 1.01; L += 0.02)
  {
    cs = {{g[0] - L * u[0], g[1] - L * u[1]}, u, std::hypot(L, half), std::atan2(half, L)};
    samples.clear();
    owners::AppendRegionSamples({{}, {cs}, {}}, 1.0, rules, samples);
    reach = 0.0;
    for (const auto &s : samples)
    {
      reach = std::max(reach, reference(k, s.x[0], s.x[1]).second);
    }
  }
  REQUIRE(reach >= 1.01);
  // The converged integral of element k's polynomial over the segment, in polar coordinates
  // about c with r from the chord (L / cos psi) to w: every node inside the element.
  const owners::Point2 t{-u[1], u[0]};
  const double L = cs.w * std::cos(cs.beta);
  const auto &along = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 79);
  const auto &across = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 11);
  double oracle = 0.0;
  for (int i = 0; i < along.GetNPoints(); i++)
  {
    const double psi = cs.beta * (2.0 * along.IntPoint(i).x - 1.0), r0 = L / std::cos(psi);
    const owners::Point2 e{std::cos(psi) * u[0] + std::sin(psi) * t[0],
                           std::cos(psi) * u[1] + std::sin(psi) * t[1]};
    for (int j = 0; j < across.GetNPoints(); j++)
    {
      const double r = r0 + (cs.w - r0) * across.IntPoint(j).x;
      oracle += 2.0 * cs.beta * along.IntPoint(i).weight * (cs.w - r0) *
                across.IntPoint(j).weight * r *
                ElementPolynomialAt(k, cs.c[0] + r * e[0], cs.c[1] + r * e[1]);
    }
  }
  // Today's reading (element k's polynomial at every node) and the withdrawn one (each node
  // on the element that holds it).
  ElementPolynomial density;
  const double weight = electromagnetics::TimeAverageWeight(false);
  double sum = 0.0, gross = 0.0, holders = 0.0;
  int outside = 0, negative = 0;
  for (const auto &s : samples)
  {
    const double read =
        InterfaceDensityAt(density, pmesh, 1, k, {s.x[0], s.x[1], z}) / weight;
    sum += s.weight * read;
    gross += std::abs(s.weight * read);
    const int h = holder(s.x[0], s.x[1]);
    REQUIRE(h >= 0);
    holders += s.weight * ElementPolynomialAt(h, s.x[0], s.x[1]);
    outside += (h != k) ? 1 : 0;
    negative += (s.weight < 0.0) ? 1 : 0;
  }
  INFO("reach " << reach << ", beta " << cs.beta << ", gross / segment " << gross / oracle
                << ", error / segment " << (sum - oracle) / oracle << ", holders' error / "
                << "segment " << (holders - oracle) / oracle);
  CHECK(outside > 0);
  CHECK(negative > 0);
  CHECK(oracle > 0.0);
  CHECK(std::abs(sum - oracle) <= 64.0 * std::numeric_limits<double>::epsilon() * gross);
  CHECK(std::abs(holders - oracle) > 1.0e-3 * oracle);
}

TEST_CASE("IdentificationV2 serving THE COVERAGE LINE: served and raw shares of the "
          "near-edge energy by cause and word, the run-time fallbacks apart, MA's numbers",
          "[identificationv2][Serial]")
{
  V2Totals t;
  const auto by = [&](ServedBy b) -> std::array<double, kServedTypes> &
  { return t.by_cause[static_cast<std::size_t>(b)]; };
  CHECK(V2CoverageLine(3, kSA, t, MaServed{}) ==
        "Identification v2 coverage SA, source 3: no near-edge energy");
  t.near_edge[kSA] = 4.0;
  by(ServedBy::kStoredModel)[kSA] = 3.6;
  by(ServedBy::kSectionOwner)[kSA] = 0.12;
  by(ServedBy::kSectionNotBuilt)[kSA] = 0.08;
  by(ServedBy::kSectionDrive)[kSA] = 0.04;
  by(ServedBy::kSectionSlots)[kSA] = 0.02;
  by(ServedBy::kSectionConductors)[kSA] = 0.01;
  by(ServedBy::kSectionUnanchored)[kSA] = 0.01;
  by(ServedBy::kRaw)[kSA] = 0.12;
  t.raw_by_word["NO-MODEL"][kSA] = 0.08;
  t.raw_by_word["WEDGE"][kSA] = 0.04;
  t.raw_by_word["OWN-STRETCH"][kMA] = 1.0;  // another Type's word: not on SA's line
  const std::string line = V2CoverageLine(3, kSA, t, MaServed{});
  CAPTURE(line);
  CHECK(
      line ==
      "Identification v2 coverage SA, source 3: served 97.00 % of the near-edge energy "
      "N_T 4.000000e+00 J: 3D models 90.00 %, sections 7.00 % (section owners 3.00 %, "
      "NOT-BUILT 2.00 %, run-time fallbacks DRIVE 1.00 %, SLOTS 0.50 %, CONDUCTORS 0.25 %, "
      "UNANCHORED 0.25 %, MODEL-MALFORMED 0.00 %); raw 3.00 % by word {NO-MODEL 2.00 %, "
      "WEDGE 1.00 %}; served + raw 100.00 %");
  // WR-R86: MODEL-MALFORMED is a run-time fallback of its own, a section cause.
  by(ServedBy::kStoredModel)[kSA] = 3.2, by(ServedBy::kSectionMalformed)[kSA] = 0.4;
  const std::string malformed = V2CoverageLine(3, kSA, t, MaServed{});
  CAPTURE(malformed);
  CHECK(malformed.find("3D models 80.00 %, sections 17.00 %") != std::string::npos);
  CHECK(malformed.find("MODEL-MALFORMED 10.00 %); raw 3.00 %") != std::string::npos);
  by(ServedBy::kStoredModel)[kSA] = 3.6, by(ServedBy::kSectionMalformed)[kSA] = 0.0;
  // MA: of N_MA, what was served beyond the library bar and without a record.
  t.near_edge[kMA] = 2.0;
  by(ServedBy::kStoredModel)[kMA] = 1.0;
  by(ServedBy::kRaw)[kMA] = 1.0;
  MaServed ma;
  ma.beyond = 0.1, ma.ungraded = 0.5, ma.graded = 0.5, ma.mean_b_conv = 0.0125,
  ma.largest_b_conv = 0.03;
  const std::string ma_line = V2CoverageLine(3, kMA, t, ma);
  CAPTURE(ma_line);
  CHECK(ma_line.find("served 50.00 %") != std::string::npos);
  CHECK(ma_line.find("raw 50.00 % by word {OWN-STRETCH 50.00 %}") != std::string::npos);
  CHECK(ma_line.find("beyond the library bar (0.02) 5.00 % of N_MA, without a convergence "
                     "record 25.00 %, b_conv mean 0.0125 and largest 0.03") !=
        std::string::npos);
  CHECK(line.find("N_MA") == std::string::npos);
}

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 serving THE PER-OWNER FILE: one row a served record of "
                 "each source, its cause, word and energies",
                 "[identificationv2][Serial]")
{
  ServedSolve solve;
  for (const auto &[field, by, word, served] :
       {std::tuple{0, ServedBy::kStoredModel, "", 1.5},
        std::tuple{1, ServedBy::kRaw, "NO-MODEL", 0.0}})
  {
    ServedRecord &r = solve.records.emplace_back();
    r.record.owner = 4, r.record.row = 9, r.record.field.field = field, r.record.by = by;
    r.record.word = word, r.record.served[kSA] = served, r.record.thin[kSA] = 0.25;
    r.holds[kSA] = (field == 0);  // review B m4
  }
  std::vector<SourceRawEnergies> raw(2);
  raw[0].source = 11, raw[1].source = 12;
  solve.owner_c = {17, -1};  // WR-R47 (2): the canonical owner beside the hand-over's
  // A stored key is written "sha256:<digits>" (CsvKey); this one crashes pandas when bare.
  const std::string key =
      "314e159265358979323846264338327950288419716939937510582097494459";
  solve.stored_entry = {{"Entries3D", key, "3d/a"}, {}};
  const auto path = temp_dir / "surface-response-owners.csv";
  WriteServedOwnersTable(path.string(), solve, raw);
  std::ifstream in(path);
  std::string line;
  std::getline(in, line);
  const auto h = Fields(line);
  const auto Column = [&](const std::string &name)
  { return static_cast<std::size_t>(std::find(h.begin(), h.end(), name) - h.begin()); };
  REQUIRE(Column("served by") < h.size());
  std::vector<std::vector<std::string>> rows;
  while (std::getline(in, line))
  {
    rows.push_back(Fields(line));
  }
  REQUIRE(rows.size() == 2);
  CHECK(std::stod(rows[0][Column("source")]) == 11.0);
  CHECK(std::stod(rows[1][Column("source")]) == 12.0);
  CHECK(rows[0][Column("served by")] == "3D models");
  CHECK(rows[1][Column("served by")] == "raw");
  CHECK(rows[1][Column("word")] == "NO-MODEL");
  CHECK(std::stod(rows[0][Column("served SA (J)")]) == 1.5);
  CHECK(std::stod(rows[1][Column("thin SA (J)")]) == 0.25);
  CHECK((std::stod(rows[0][Column("holds target SA")]) == 1.0 &&
         std::stod(rows[1][Column("holds target SA")]) == 0.0 &&
         std::stod(rows[0][Column("holds target MA")]) == 0.0));
  CHECK(std::stod(rows[0][Column("owner h (hand-over index)")]) == 4.0);
  CHECK(std::stod(rows[0][Column("owner c (canonical index)")]) == 17.0);
  CHECK(std::stod(rows[1][Column("owner c (canonical index)")]) == -1.0);
  CHECK((rows[0][Column("stored list")] == "Entries3D" &&
         rows[0][Column("stored key")] == "sha256:" + key &&
         rows[0][Column("stored build")] == "3d/a"));
  CHECK((rows[1][Column("stored list")] == "-" && rows[1][Column("stored key")] == "-" &&
         rows[1][Column("stored build")] == "-"));
  CHECK(Column("owner") == h.size());              // the one ambiguous name is gone
  CHECK(Column("thin in box 5 (J)") == h.size());  // no boxed entry: no box column
  // WR-R31 (addition): one column a boxed entry, each record's thin energy inside its box;
  // WR-R42: beside it the record's served energy given to the box.
  solve.boxed_entries = {5, 8};
  solve.box_thin = {{0.125, 0.0}, {0.0, 0.375}};
  solve.box_served = {{0.5, 0.0}, {0.0, 0.0}};
  const auto boxed = temp_dir / "surface-response-owners-boxed.csv";
  WriteServedOwnersTable(boxed.string(), solve, raw);
  std::ifstream in_boxed(boxed);
  std::getline(in_boxed, line);
  const auto hb = Fields(line);
  const auto ColumnB = [&](const std::string &name)
  { return static_cast<std::size_t>(std::find(hb.begin(), hb.end(), name) - hb.begin()); };
  REQUIRE((ColumnB("thin in box 5 (J)") < hb.size() &&
           ColumnB("thin in box 8 (J)") < hb.size()));
  rows.clear();
  while (std::getline(in_boxed, line))
  {
    rows.push_back(Fields(line));
  }
  REQUIRE(rows.size() == 2);
  CHECK((std::stod(rows[0][ColumnB("thin in box 5 (J)")]) == 0.125 &&
         std::stod(rows[1][ColumnB("thin in box 5 (J)")]) == 0.0));
  CHECK((std::stod(rows[0][ColumnB("thin in box 8 (J)")]) == 0.0 &&
         std::stod(rows[1][ColumnB("thin in box 8 (J)")]) == 0.375));
  CHECK((std::stod(rows[0][ColumnB("served in box 5 (J)")]) == 0.5 &&
         std::stod(rows[1][ColumnB("served in box 8 (J)")]) == 0.0));
  solve.owner_c.pop_back();  // a record without its canonical owner: refused
  CHECK_THROWS_AS(WriteServedOwnersTable(boxed.string(), solve, raw), std::logic_error);
  solve.owner_c.push_back(-1);
  solve.stored_entry.pop_back();  // a record without its stored entry's columns: refused
  CHECK_THROWS_AS(WriteServedOwnersTable(boxed.string(), solve, raw), std::logic_error);
  solve.stored_entry.emplace_back();
  solve.box_thin.pop_back();  // a column without its entry: refused
  CHECK_THROWS_AS(WriteServedOwnersTable(boxed.string(), solve, raw), std::logic_error);
  // Review C minor 4: the collective form tells the writer's failure by name on every
  // rank (StopOnRootText), and asks nothing of a run that writes no file.
  bool named = false;
  try
  {
    WriteServedOwnersFile(MPI_COMM_WORLD, true, boxed.string(), solve, raw);
  }
  catch (const std::exception &e)
  {
    named = std::string(e.what()).find("the per-owner file: ") != std::string::npos;
  }
  CHECK(named);
  CHECK_NOTHROW(WriteServedOwnersFile(MPI_COMM_WORLD, false, boxed.string(), solve, raw));
}

TEST_CASE("IdentificationV2 serving THE RECORDS' CANONICAL OWNERS: each record's c by its "
          "OwnerList row, never its hand-over index (ruling WR-R47 (2))",
          "[identificationv2][Serial]")
{
  // The owner cells' geometry: row[c] for c = 0..3 (a permutation of OwnerList rows). The
  // records: rows 2, -1 (a section home's run), 9, 5, 7 (not held), each with a hand-over
  // index h unlike its c (the 12-08 joins took h for c).
  const std::vector<std::int32_t> row = {5, 2, 9, 4};
  std::vector<ServedRecord> records(5);
  const std::array<std::int64_t, 5> rows = {2, -1, 9, 5, 7}, h = {0, -1, 3, 2, 1};
  for (std::size_t k = 0; k < records.size(); k++)
  {
    records[k].record.row = rows[k], records[k].record.owner = h[k];
  }
  CHECK(CanonicalOwnersOf(row, records) == std::vector<std::int64_t>{1, -1, 2, 0, -1});
  CHECK(CanonicalOwnersOf(row, {}).empty());
  const std::vector<std::int32_t> twice = {5, 2, 5};
  CHECK_THROWS_AS(CanonicalOwnersOf(twice, records), std::logic_error);
}

namespace
{

// One hexahedron (a cell that is not a linear simplex) of side h, its nodes of Order 2,
// turned about an axis that keeps no face aligned and moved to p0 (WR-R81's cases).
mfem::Mesh CurvedHex(double h, const std::array<double, 3> &p0)
{
  auto mesh = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::HEXAHEDRON, h, h, h);
  mesh.SetCurvature(2);
  const double a = 0.7, c = std::cos(a), s = std::sin(a),
               k[3] = {1.0 / std::sqrt(14.0), 2.0 / std::sqrt(14.0), 3.0 / std::sqrt(14.0)};
  mfem::VectorFunctionCoefficient turn(
      3,
      [&](const mfem::Vector &y, mfem::Vector &x)
      {
        const double kx = k[0] * y(0) + k[1] * y(1) + k[2] * y(2);
        const double cr[3] = {k[1] * y(2) - k[2] * y(1), k[2] * y(0) - k[0] * y(2),
                              k[0] * y(1) - k[1] * y(0)};
        for (int d = 0; d < 3; d++)  // Rodrigues' rotation about k by a
        {
          x(d) = p0[d] + c * y(d) + s * cr[d] + (1.0 - c) * kx * k[d];
        }
      });
  mesh.Transform(turn);
  return mesh;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 serving THE IMAGE DECIDES IN THE LOCATOR: on curved cells the "
    "new route's locator answers as the old one where the map converges or fails; both "
    "conditions needed (ruling WR-R81)",
    "[identificationv2][Serial]")
{
  // MFEM's volume map returns Unknown only where Newton fails (its physical tolerance is
  // 1e-12 of the point: rounding meets it): a point it does not reach is refused by the bar
  // too, so on a cell the option changes no answer of a converged or a failed map; the
  // unconverged map accepted by its image is E-21's boundary-element case (named).
  auto serial = CurvedHex(1.0, {0.0, 0.0, 0.0});
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  auto &T = *mesh.GetElementTransformation(0);
  mfem::IntegrationPoint centre, face, ip;
  centre.Set3(0.3, 0.6, 0.45);          // inside: the flag Inside
  face.Set3(1.0 + 1.0e-11, 0.6, 0.45);  // just beyond a face: the flag Outside
  mfem::Vector x(3), at_face(3);
  T.Transform(centre, x);
  T.Transform(face, at_face);
  std::int64_t accepted = 0;
  ElementPointLocator old_route(mesh, 3), new_route(mesh, 3, &accepted);
  std::vector<int> candidates;
  for (const auto &v : {x, at_face})
  {
    const std::array<double, 3> point = {v(0), v(1), v(2)};
    int a = -1, b = -1;
    CHECK(old_route.Find(point, 1.0e-6, a, ip, candidates) ==
          new_route.Find(point, 1.0e-6, b, ip, candidates));
    CHECK(a == b);
  }
  // The bent unit cell x -> x + 0.3 x^2: x = -10 has no preimage (1 - 12 < 0): the map
  // fails (Unknown) and its image is off: found by neither, nothing accepted.
  auto bent_serial = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::HEXAHEDRON);
  bent_serial.SetCurvature(2);
  mfem::VectorFunctionCoefficient bend(3, [](const mfem::Vector &y, mfem::Vector &z)
                                       { z = y, z(0) = y(0) + 0.3 * y(0) * y(0); });
  bent_serial.Transform(bend);
  mfem::ParMesh bent(MPI_COMM_SELF, bent_serial);
  ElementPointLocator bent_old(bent, 3), bent_new(bent, 3, &accepted);
  int a = -1, b = -1;
  CHECK(!bent_old.Find({-10.0, 0.5, 0.5}, 20.0, a, ip, candidates));
  CHECK(!bent_new.Find({-10.0, 0.5, 0.5}, 20.0, b, ip, candidates));
  CHECK(!candidates.empty());  // its box was searched (the tolerance holds the point)
  CHECK(accepted == 0);
  // AcceptedByImage needs both: the reference inside by the geometry's check AND its image
  // within the bar (an unconverged reference point may be anything).
  const auto hex = mfem::Geometry::CUBE;
  CHECK(ElementPointLocator::AcceptedByImage(hex, T, centre, x, 3));
  mfem::Vector off(x);
  off(0) += 1.0e-8;  // the reference inside, its image 1e2 x the bar (1e-10) off
  CHECK(!ElementPointLocator::AcceptedByImage(hex, T, centre, off, 3));
  mfem::IntegrationPoint beyond;
  beyond.Set3(1.5, 0.5, 0.5);
  mfem::Vector y(3);
  T.Transform(beyond, y);
  CHECK(ElementPointLocator::ImageWithinBar(T, beyond, y, 3));
  CHECK(!ElementPointLocator::AcceptedByImage(hex, T, beyond, y, 3));  // outside the cell
}

TEST_CASE(
    "IdentificationV2 serving THE IMAGE DECIDES IN THE EXTENDED REFERENCE: accepted and "
    "not counted where its map converges on a curved cell, refused beyond the bar, the "
    "refusal a stop "
    "(ruling WR-R81)",
    "[identificationv2][Serial]")
{
  NotePointsAcceptedByImage(MPI_COMM_SELF);  // other cases' counts
  (void)TakeExtendedReferenceRefusal();
  auto cell_serial = CurvedHex(1.0, {0.0, 0.0, 0.0});
  mfem::ParMesh tiny(MPI_COMM_SELF, cell_serial);
  mfem::IntegrationPoint centre;
  centre.Set3(0.3, 0.6, 0.45);  // no node of the cell (a node is its own exact guess)
  mfem::Vector x(3);
  tiny.GetElementTransformation(0)->Transform(centre, x);
  const auto ip = ExtendedReference(tiny, 0, {x(0), x(1), x(2)});
  CHECK((std::abs(ip.x - 0.3) < 1.0e-12 && std::abs(ip.y - 0.6) < 1.0e-12));
  CHECK(PointsAcceptedByImageOnRank() == 0);  // its map converged: accepted, not counted
  CHECK(TakeExtendedReferenceRefusal().empty());
  CHECK(NotePointsAcceptedByImage(MPI_COMM_SELF) == 0.0);
  CHECK(PointsAcceptedByImageOnRank() == 0);  // reset
  // A curved unit cell, x -> x + 0.3 x^2: the point x = -10 has no preimage (1 - 12 < 0):
  // its image stays beyond the bar: refused, its text kept, the serving's stop on it.
  auto curved_serial = mfem::Mesh::MakeCartesian3D(1, 1, 1, mfem::Element::HEXAHEDRON);
  curved_serial.SetCurvature(2);
  mfem::VectorFunctionCoefficient bend(3, [](const mfem::Vector &y, mfem::Vector &z)
                                       { z = y, z(0) = y(0) + 0.3 * y(0) * y(0); });
  curved_serial.Transform(bend);
  mfem::ParMesh curved(MPI_COMM_SELF, curved_serial);
  (void)ExtendedReference(curved, 0, {-10.0, 0.5, 0.5});
  const std::string refusal = TakeExtendedReferenceRefusal();
  CHECK(refusal.find("is not its preimage") != std::string::npos);
  CHECK(TakeExtendedReferenceRefusal().empty());  // taken once
  CHECK_THROWS_AS(StopOnAnyRank(MPI_COMM_SELF, refusal), std::runtime_error);
}

}  // namespace palace
