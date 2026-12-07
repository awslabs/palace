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
#include "models/materialoperator.hpp"
#include "models/surfacepostoperator.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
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
       {std::tuple{0, kSA, 0.5}, std::tuple{1, kMA, 0.25}, std::tuple{2, kSA, 0.0}})
  {
    V2Row &row = part.rows.rows.emplace_back();
    row.entry = entry, row.type = type, row.corrected = corrected;
    row.word = entry == 2 ? "NOT-EVALUATED" : "";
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
  CHECK(rows[0].identification_v2);
  CHECK(rows[0].econs_partial);
  CHECK_FALSE(rows[0].ma_library_unconverged);
  // MA 2: served beyond its bar on this entry; nothing raw: OK.
  CHECK(rows[1].p_corrected == 0.25 / 8.0);
  CHECK(rows[1].p_corrected_raw_total == 0.25 / 10.0);
  CHECK(rows[1].coverage == "OK");
  CHECK(rows[1].ma_library_unconverged);
  // SA 3 boxed: not evaluated; MS 4: no target entry.
  CHECK(rows[2].region);
  CHECK(std::isnan(rows[2].p_corrected));
  CHECK(std::isnan(rows[2].p_corrected_raw_total));
  CHECK(rows[2].reason.find("boxed") != std::string::npos);
  CHECK(rows[2].coverage == "NOT-MEASURED");
  CHECK(rows[3].coverage == "NOT-TARGET");
  CHECK_FALSE(rows[3].identification_v2);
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
                                    BuiltInParticipationVerdictBars(), v2);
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
      CHECK_THROWS_AS(InterfaceDensityAt(*coefficient, pmesh, 1, be, {5.0, 5.0, 1.0}),
                      std::runtime_error);
    }
    Mpi::GlobalSum(1, &sum, Mpi::World());
    CHECK(reference > 0.0);
    CHECK_THAT(sum, WithinRel(reference, 1.0e-12));
  }
}

}  // namespace palace
