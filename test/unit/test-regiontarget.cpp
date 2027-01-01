// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>
#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "driver.hpp"
#include "fem/gridfunction.hpp"
#include "fem/mesh.hpp"
#include "linalg/vector.hpp"
#include "models/laplaceoperator.hpp"
#include "models/postoperator.hpp"
#include "models/surfaceparticipationtable.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "models/surfaceresponseresolution.hpp"
#include "surfaceresponse-fixtures.hpp"
#include "utils/communication.hpp"
#include "utils/constants.hpp"
#include "utils/iodata.hpp"
#include "utils/omp.hpp"
#include "utils/outputdir.hpp"
#include "utils/tablecsv.hpp"
#include "utils/timer.hpp"

// Ruling 2251 (OI-REGION-TARGET-CORRECTED-NOT-FILTERED): the corrected columns of a target
// entry with a Region count s_p of each patch's fabricated energy f_p, s_p = the share of
// the patch's own within-R raw energy inside the region (the same 0 / 1 test at the same
// face quadrature points as the raw terms). On the convex island of the unit box (x, z in
// [0.25, 0.75] on y = 0.5, h = 0.125, R = 0.2; the default patch construction, whose
// patches carry raw claims: 4 corners whose claims run R along both edges, 4 cells of 0.025
// per edge in [0.45, 0.55]) the half-space box x < 0.375 cuts the cells of the edge x =
// 0.25 that have points (their within-R points reach x = 0.45) and the corner patches at x
// = 0.25 (their
// claims run R along the edges z = 0.25 / 0.75, across the wall) and leaves out those of
// the edge x = 0.75; its complement x >= 0.375 tiles the island with it (half-open; the
// wall is a mesh plane, no quadrature point on it). The wall x = 0.5 lies beyond R of both
// edges x = 0.25 / 0.75: each of them counts whole on one side of it.

namespace palace
{
namespace
{

namespace fs = std::filesystem;
using json = nlohmann::json;

constexpr double kBoxWall = 0.375;
constexpr double kMidWall = 0.5;

// The Region of the box x < wall (lower = true) or of its complement.
json HalfSpaceRegion(bool lower, double wall = kBoxWall)
{
  return {{"BoxMin", {lower ? -10.0 : wall, -10.0, -10.0}},
          {"BoxMax", {lower ? wall : 10.0, 10.0, 10.0}}};
}

// The island mesh with a plane every 0.0625 across y (the cells' longest edge is then their
// in-plane size) with the cells at the right edge x = 0.75 stretched to 0.2 in x: the
// vertices x = 0.625 and 0.875 move to 0.55 and 0.95; the island, the domain and the lower
// box x < kBoxWall are unchanged. The lower box's knots read a longest edge of 0.125, the
// right edge's 0.2: the box's own census is finer than the rest of its Type's. (A
// conforming refinement of one side does not do it: on this structured mesh its closure
// refines the whole island's neighbourhood.)
void StretchRightEdgeCells(mfem::Mesh &serial)
{
  for (int v = 0; v < serial.GetNV(); v++)
  {
    double *x = serial.GetVertex(v);
    x[0] = std::abs(x[0] - 0.625) < 1.0e-12   ? 0.55
           : std::abs(x[0] - 0.875) < 1.0e-12 ? 0.95
                                              : x[0];
  }
}

// The values of `header` on the rows where every (header, value) of `keys` holds (integer
// key columns; a key value below 0 matches every row).
std::vector<double> Select(const Table &table, const std::string &header,
                           const std::vector<std::pair<std::string, int>> &keys)
{
  const Column &column = test::ColumnByHeader(table, header);
  std::vector<const Column *> key_columns;
  for (const auto &key : keys)
  {
    key_columns.push_back(&test::ColumnByHeader(table, key.first));
  }
  std::vector<double> values;
  for (std::size_t i = 0; i < column.data.size(); i++)
  {
    bool match = true;
    for (std::size_t k = 0; k < keys.size(); k++)
    {
      match = match && (keys[k].second < 0 ||
                        std::lround(key_columns[k]->data[i]) == keys[k].second);
    }
    if (match)
    {
      values.push_back(column.data[i]);
    }
  }
  return values;
}

double Single(const Table &table, const std::string &header,
              const std::vector<std::pair<std::string, int>> &keys)
{
  const auto values = Select(table, header, keys);
  REQUIRE(values.size() == 1);
  return values[0];
}

// sum_p s_p f_p of the patch table rows (source, evaluation) of target 4 (source below 0:
// the table's first source), with s_p from the region-share rows (excitation, share
// evaluation); without a share file s_p = 1 (the window-wide sum). A patch the share file
// does not list has s_p = 0.
double RecomposedFabricated(const fs::path &dir, int source, int evaluation, bool region,
                            int excitation, int share_evaluation)
{
  std::map<long, double> shares;
  if (region)
  {
    const Table table = test::LoadCsv(dir / "surface-response-region-share.csv");
    const std::vector<std::pair<std::string, int>> keys = {
        {"excitation", excitation}, {"evaluation", share_evaluation}, {"target", 4}};
    const auto patches = Select(table, "patch", keys);
    const auto values = Select(table, "share", keys);
    REQUIRE(!patches.empty());
    for (std::size_t i = 0; i < patches.size(); i++)
    {
      CHECK(values[i] >= 0.0);
      CHECK(values[i] <= 1.0);
      shares[std::lround(patches[i])] = values[i];
    }
  }
  const Table table = test::LoadCsv(dir / "surface-response-patch-energy.csv");
  if (source < 0)
  {
    REQUIRE(table.n_rows() > 0);
    source = static_cast<int>(std::lround(test::ColumnByHeader(table, "source").data[0]));
  }
  const std::vector<std::pair<std::string, int>> keys = {{"source", source},
                                                         {"evaluation", evaluation}};
  const auto patches = Select(table, "patch", keys);
  const auto energies = Select(table, "fabricated surface energy[4] (J)", keys);
  REQUIRE(!patches.empty());
  double sum = 0.0;
  for (std::size_t i = 0; i < patches.size(); i++)
  {
    const auto share = shares.find(std::lround(patches[i]));
    sum += (!region ? 1.0 : share != shares.end() ? share->second : 0.0) * energies[i];
  }
  return sum;
}

// The census cell of target 4 recomposed from the per-patch files: each patch's reading
// (surface-response-resolution-patches.csv) weighted by its fabricated energy of (source,
// evaluation 0) (surface-response-patch-energy.csv; source below 0: the table's first
// source), counted with its region share of (excitation, evaluation 0) for a box (`region`)
// and whole otherwise: the product's census of a region row, or of the whole target.
ResolutionCell RecomposedCensus(const fs::path &dir, int source, bool region,
                                int excitation)
{
  std::map<long, double> shares;
  if (region)
  {
    const Table table = test::LoadCsv(dir / "surface-response-region-share.csv");
    const std::vector<std::pair<std::string, int>> keys = {
        {"excitation", excitation}, {"evaluation", 0}, {"target", 4}};
    const auto patches = Select(table, "patch", keys);
    const auto values = Select(table, "share", keys);
    for (std::size_t i = 0; i < patches.size(); i++)
    {
      shares[std::lround(patches[i])] = values[i];
    }
  }
  const Table readings = test::LoadCsv(dir / "surface-response-resolution-patches.csv");
  const Column &patch_column = test::ColumnByHeader(readings, "patch");
  const Column &m_column = test::ColumnByHeader(readings, "h/R");
  const Column &status_column = test::ColumnByHeader(readings, "status");
  std::map<long, std::pair<ResolutionStatus, double>> census;
  bool bars_hold = true;
  for (std::size_t i = 0; i < patch_column.data.size(); i++)
  {
    auto status = ResolutionStatus::NOT_EVALUATED;
    for (const auto candidate :
         {ResolutionStatus::RESOLVED, ResolutionStatus::MARGINAL,
          ResolutionStatus::UNDER_RESOLVED, ResolutionStatus::NO_BARS})
    {
      status =
          ResolutionStatusName(candidate) == status_column.text[i] ? candidate : status;
    }
    bars_hold = bars_hold && status != ResolutionStatus::NO_BARS;
    census[std::lround(patch_column.data[i])] = {status, m_column.data[i]};
  }
  const Table energies = test::LoadCsv(dir / "surface-response-patch-energy.csv");
  if (source < 0)
  {
    REQUIRE(energies.n_rows() > 0);
    source =
        static_cast<int>(std::lround(test::ColumnByHeader(energies, "source").data[0]));
  }
  const std::vector<std::pair<std::string, int>> keys = {{"source", source},
                                                         {"evaluation", 0}};
  const auto patches = Select(energies, "patch", keys);
  const auto fabricated = Select(energies, "fabricated surface energy[4] (J)", keys);
  ResolutionAccumulator sums;
  sums.Reset(1, 1);
  for (std::size_t i = 0; i < patches.size(); i++)
  {
    const long patch = std::lround(patches[i]);
    const auto reading = census.at(patch);
    const auto share = shares.find(patch);
    const double s = !region ? 1.0 : share != shares.end() ? share->second : 0.0;
    if (s > 0.0)
    {
      sums.AddRegion(4, reading.first, reading.second, s * fabricated[i]);
    }
  }
  REQUIRE(sums.regions.count(4) == 1);
  return ComputeResolutionCell(sums.regions.at(4).data(), "SA", true, 0.0, bars_hold, 1.0,
                               "");
}

// The m90 of the census cell of `type` over every plane of surface-response-resolution.csv
// at `point` (the `index` column: "i" electrostatic, "m" eigenmode): the Type's cell.
double TypeCellM90(const fs::path &dir, const std::string &index, int point,
                   const std::string &type)
{
  const auto table = test::ReadTextCsv(dir / "surface-response-resolution.csv");
  const std::size_t points = table.Column(index), types = table.Column("Type"),
                    planes = table.Column("plane z (um)"), m90 = table.Column("m90 h/R");
  for (const auto &row : table.rows)
  {
    if (std::stoi(row.at(points)) == point && row.at(types) == type &&
        row.at(planes) == "all")
    {
      return std::stod(row.at(m90));
    }
  }
  FAIL("no census cell of Type " << type << " at " << index << " = " << point);
  return 0.0;
}
// 2251's tiers: the tier is the first of (1) the points no kept class holds, (2) every
// point of the claim by energy, (3) by area that has a denominator, (4) none (the reference
// point; a tier-4 patch is listed only when that point lies in the box: share 1), and the
// share is that tier's ratio. Returns the share per listed patch (1-based).
std::map<long, double> CheckedShareRows(const fs::path &dir, int excitation, int evaluation)
{
  const Table table = test::LoadCsv(dir / "surface-response-region-share.csv");
  const std::vector<std::pair<std::string, int>> keys = {
      {"excitation", excitation}, {"evaluation", evaluation}, {"target", 4}};
  const auto patches = Select(table, "patch", keys);
  const auto tiers = Select(table, "tier", keys);
  const auto shares = Select(table, "share", keys);
  const auto open = Select(table, "open_energy (J)", keys);
  const auto open_in = Select(table, "open_energy_in (J)", keys);
  const auto energy = Select(table, "energy (J)", keys);
  const auto energy_in = Select(table, "energy_in (J)", keys);
  const auto area = Select(table, "area (m^2)", keys);
  const auto area_in = Select(table, "area_in (m^2)", keys);
  REQUIRE(!patches.empty());
  std::map<long, double> result;
  for (std::size_t i = 0; i < patches.size(); i++)
  {
    INFO("patch " << std::lround(patches[i]) << ", tier " << std::lround(tiers[i]));
    const auto Ratio = [](double part, double whole)
    { return Catch::Approx(part / whole).epsilon(1.0e-12).margin(1.0e-14); };
    if (open[i] != 0.0)
    {
      CHECK(std::lround(tiers[i]) == 1);
      CHECK(shares[i] == Ratio(open_in[i], open[i]));
    }
    else if (energy[i] != 0.0)
    {
      CHECK(std::lround(tiers[i]) == 2);
      CHECK(shares[i] == Ratio(energy_in[i], energy[i]));
    }
    else if (area[i] > 0.0)
    {
      CHECK(std::lround(tiers[i]) == 3);
      CHECK(shares[i] == Ratio(area_in[i], area[i]));
    }
    else
    {
      CHECK(std::lround(tiers[i]) == 4);
      CHECK(shares[i] == 1.0);
    }
    result[std::lround(patches[i])] = shares[i];
  }
  return result;
}

// The patches (1-based) of the patch table whose origin lies on the island edge x = `edge`
// between its corners (the translational cells of that edge; mesh units = m).
std::set<long> EdgeCells(const fs::path &dir, double edge)
{
  const Table table = test::LoadCsv(dir / "surface-response-patch-energy.csv");
  const auto &patch = test::ColumnByHeader(table, "patch");
  const auto &x = test::ColumnByHeader(table, "origin x (m)");
  const auto &z = test::ColumnByHeader(table, "origin z (m)");
  std::set<long> cells;
  for (std::size_t i = 0; i < patch.data.size(); i++)
  {
    if (std::abs(x.data[i] - edge) < 1.0e-9 && z.data[i] > 0.25 + 1.0e-9 &&
        z.data[i] < 0.75 - 1.0e-9)
    {
      cells.insert(std::lround(patch.data[i]));
    }
  }
  return cells;
}

// Decision 2257 E-3: the leaf's per-tier magnitudes from the tables (raw rows of target 4):
// a patch's tier is its share row's (a patch the share file does not list is of tier 4 with
// s_p = 0) and |f_p| is the patch table's (fixed trace, `source` below 0: the table's first
// source); ReferencePointShare = the last tier's part of sum_p |s_p f_p|.
void CheckTierMagnitudes(const fs::path &dir, const json &target, int source,
                         int excitation)
{
  const Table shares = test::LoadCsv(dir / "surface-response-region-share.csv");
  const std::vector<std::pair<std::string, int>> share_keys = {
      {"excitation", excitation}, {"evaluation", 0}, {"target", 4}};
  const auto listed = Select(shares, "patch", share_keys);
  const auto tiers = Select(shares, "tier", share_keys);
  const auto values = Select(shares, "share", share_keys);
  std::map<long, std::pair<int, double>> row;
  for (std::size_t i = 0; i < listed.size(); i++)
  {
    row[std::lround(listed[i])] = {static_cast<int>(std::lround(tiers[i])), values[i]};
  }
  const Table table = test::LoadCsv(dir / "surface-response-patch-energy.csv");
  if (source < 0)
  {
    source = static_cast<int>(std::lround(test::ColumnByHeader(table, "source").data[0]));
  }
  const std::vector<std::pair<std::string, int>> keys = {{"source", source},
                                                         {"evaluation", 0}};
  const auto patches = Select(table, "patch", keys);
  const auto energies = Select(table, "fabricated surface energy[4] (J)", keys);
  std::array<double, 4> fabricated = {0.0, 0.0, 0.0, 0.0}, counted = fabricated;
  for (std::size_t i = 0; i < patches.size(); i++)
  {
    const auto found = row.find(std::lround(patches[i]));
    const int tier = found != row.end() ? found->second.first : 4;
    const double share = found != row.end() ? found->second.second : 0.0;
    fabricated[tier - 1] += std::abs(energies[i]);
    counted[tier - 1] += std::abs(share * energies[i]);
  }
  const auto leaf_fabricated =
      target.at("FabricatedEnergyMagnitudeByTier").get<std::array<double, 4>>();
  const auto leaf_counted =
      target.at("CountedFabricatedEnergyMagnitudeByTier").get<std::array<double, 4>>();
  const double scale = fabricated[0] + fabricated[1] + fabricated[2] + fabricated[3];
  REQUIRE(scale > 0.0);
  for (int t = 0; t < 4; t++)
  {
    INFO("tier " << t + 1);
    CHECK(leaf_fabricated[t] == Catch::Approx(fabricated[t]).margin(1.0e-12 * scale));
    CHECK(leaf_counted[t] == Catch::Approx(counted[t]).margin(1.0e-12 * scale));
  }
  const double total = counted[0] + counted[1] + counted[2] + counted[3];
  REQUIRE(total > 0.0);
  CHECK(target.at("ReferencePointShare").get<double>() ==
        Catch::Approx(counted[3] / total).epsilon(1.0e-10));
}

// The shares themselves on the two boxes of the wall x = kMidWall (raw and self-consistent
// rows of `excitation`): every row is its tier's ratio; the cells of the edge x = 0.25
// count whole in the lower box and not at all in the upper one, those of x = 0.75 the
// reverse (a patch the share file does not list has s_p = 0).
void CheckEdgeShares(const fs::path &window, const fs::path &lower, const fs::path &upper,
                     int excitation)
{
  const auto near = EdgeCells(window, 0.25), far = EdgeCells(window, 0.75);
  REQUIRE(near.size() == 4);
  REQUIRE(far.size() == 4);
  for (const int evaluation : {0, 2})
  {
    INFO("share evaluation " << evaluation);
    const auto low = CheckedShareRows(lower, excitation, evaluation);
    const auto up = CheckedShareRows(upper, excitation, evaluation);
    auto Share = [](const std::map<long, double> &shares, long patch)
    {
      const auto found = shares.find(patch);
      return found != shares.end() ? found->second : 0.0;
    };
    for (const long patch : near)
    {
      INFO("cell " << patch << " of the edge x = 0.25");
      CHECK(Share(low, patch) == 1.0);
      CHECK(Share(up, patch) == 0.0);
    }
    for (const long patch : far)
    {
      INFO("cell " << patch << " of the edge x = 0.75");
      CHECK(Share(low, patch) == 0.0);
      CHECK(Share(up, patch) == 1.0);
    }
  }
}

// The 2D automatic library with its response matrices scaled by 1e-6 (the energy columns
// from `first_energy` on; the form of test-correctedcapacitance.cpp, whose device needs it:
// the unscaled correction exceeds the raw energy of the 2D device), written by the root.
void WriteScaledMatrix(const fs::path &source, const fs::path &target,
                       std::size_t first_energy, double scale)
{
  std::ifstream input(source);
  REQUIRE(input);
  std::ofstream output(target);
  std::string line;
  std::getline(input, line);
  output << line << "\n";
  while (std::getline(input, line))
  {
    if (line.empty())
    {
      continue;
    }
    std::vector<std::string> entries;
    std::size_t begin = 0;
    while (begin <= line.size())
    {
      const std::size_t end = line.find(',', begin);
      entries.push_back(line.substr(begin, end == std::string::npos ? end : end - begin));
      if (end == std::string::npos)
      {
        break;
      }
      begin = end + 1;
    }
    for (std::size_t i = 0; i < entries.size(); i++)
    {
      output << (i >= first_energy ? fmt::format("{:.17e}", std::stod(entries[i]) * scale)
                                   : entries[i])
             << (i + 1 < entries.size() ? "," : "\n");
    }
  }
}

fs::path WriteScaled2DLibrary(const fs::path &library_path, const fs::path &dir)
{
  const fs::path scaled_path = dir / "fabrication-process-region-target-2d.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ifstream input(library_path);
    REQUIRE(input);
    json library = json::parse(input);
    REQUIRE(library["Models"].size() == 1);
    auto &model = library["Models"][0];
    for (const auto &[key, first_energy] :
         {std::pair<const char *, std::size_t>{"FabricatedMatrix", 2},
          std::pair<const char *, std::size_t>{"ThinMatrix", 2},
          std::pair<const char *, std::size_t>{"FabricatedSurfaceMatrix", 5},
          std::pair<const char *, std::size_t>{"ThinSurfaceMatrix", 5}})
    {
      const fs::path source = model[key].get<std::string>();
      const fs::path target = dir / ("region-target-2d-" + source.filename().string());
      WriteScaledMatrix(source, target, first_energy, 1.0e-6);
      model[key] = target.string();
    }
    std::ofstream output(scaled_path);
    output << library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
  return scaled_path;
}

// The convex library in the default patch construction (as the corner-arm trim case
// writes it: every model on SA coupon 1, the isolated edge on a 4-point basis square);
// written by the root rank.
fs::path WriteDefaultConstructionLibrary(const fs::path &convex_library,
                                         const fs::path &dir)
{
  const fs::path basis_path = dir / "region-target-basis-points.csv";
  const fs::path library_path = dir / "fabrication-process-region-target-3d.json";
  if (Mpi::Root(Mpi::World()))
  {
    std::ofstream basis(basis_path);
    basis << "x,y,z\n-0.2,-0.2,0.0\n0.2,-0.2,0.0\n0.2,0.2,0.0\n-0.2,0.2,0.0\n";
    std::ifstream input(convex_library);
    REQUIRE(input);
    json library = json::parse(input);
    library["Name"] = "unit-test-process-region-target-3d";
    for (auto &model : library["Models"])
    {
      model["Interfaces"] = {{{"Type", "SA"}, {"Coupon", 1}}};
      if (model["Topology"] == "IsolatedEdge")
      {
        model["BasisPoints"] = basis_path.string();
      }
    }
    std::ofstream output(library_path);
    output << library.dump(2) << "\n";
  }
  Mpi::Barrier(Mpi::World());
  return library_path;
}

// The default-construction correction of a fixture config (the corner-arm trim case's; the
// surface mortar on the electrostatic path only: Maxwell refuses it).
void UseDefaultConstruction(json &correction, const fs::path &library, bool mortar)
{
  correction.erase("PatchConstruction");
  correction["Library"] = library.string();
  if (mortar)
  {
    correction["Developer"] = true;
    correction["TraceCoupling"] = "SurfaceMortar";
    correction["MortarOversampling"] = 2;
  }
}

// The text a callable writes to the process's standard output (the root's log; the form of
// test-conductorconsistency.cpp).
template <typename F>
std::string CaptureStdout(const fs::path &file, F &&run)
{
  std::fflush(stdout);
  const int saved = dup(fileno(stdout));
  std::FILE *target = std::fopen(file.c_str(), "w");
  REQUIRE(target);
  dup2(fileno(target), fileno(stdout));
  run();
  std::fflush(stdout);
  dup2(saved, fileno(stdout));
  close(saved);
  std::fclose(target);
  std::ifstream input(file);
  return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

// The number of occurrences of `text` in `log`.
int Occurrences(const std::string &log, const std::string &text)
{
  int count = 0;
  for (auto at = log.find(text); at != std::string::npos; at = log.find(text, at + 1))
  {
    count++;
  }
  return count;
}

json RegionRecord(const fs::path &dir)
{
  std::ifstream input(dir / "palace.json");
  const json meta = json::parse(input);
  const auto &response = meta.at("SurfaceResponse");
  if (!response.contains("Diagnostics") ||
      !response["Diagnostics"].contains("RegionTargets"))
  {
    return json();
  }
  return response["Diagnostics"]["RegionTargets"];
}

}  // namespace

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "Region target corrected energies count each patch's share inside the box "
                 "(electrostatic)",
                 "[regiontarget][electrostaticsolver][surfaceresponseoperator][3d][Serial]"
                 "[Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  const fs::path mesh_path = temp.temp_dir / "region-target-island.mesh";
  if (Mpi::Root(Mpi::World()))
  {
    mfem::Mesh serial = MakeSerialIslandMesh();
    std::ofstream output(mesh_path);
    serial.Print(output);
  }
  Mpi::Barrier(Mpi::World());
  // Both crack forms of the island sheet (Legacy: cracked; Default: the key unset).
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  json config = ConvexIslandConfig(crack_policy);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;
  config["Model"]["Lc"] = 1.0;
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  UseDefaultConstruction(
      correction, WriteDefaultConstructionLibrary(convex_library_3d_path, temp.temp_dir),
      true);
  correction["Developer"] = true;
  correction["CorrectionMode"] = "Both";
  correction["PatchEnergy"] = true;
  config["Solver"]["Linear"] = {{"Tol", 1.0e-12}, {"MaxIts", 400}};
  auto Run = [&](const std::string &stem, const json &region)
  {
    json run = config;
    if (!region.is_null())
    {
      run["Boundaries"]["Postprocessing"]["Dielectric"][0]["Region"] = region;
    }
    const fs::path output =
        temp.temp_dir / (stem + "-" + test::CrackPolicyName(crack_policy));
    run["Problem"]["Output"] = output.string();
    test::RunElectrostatic(run);
    Mpi::Barrier(Mpi::World());
    return output;
  };
  const fs::path window = Run("region-window", json());
  const fs::path lower = Run("region-lower", HalfSpaceRegion(true));
  const fs::path upper = Run("region-upper", HalfSpaceRegion(false));
  const fs::path mid_lower = Run("region-mid-lower", HalfSpaceRegion(true, kMidWall));
  const fs::path mid_upper = Run("region-mid-upper", HalfSpaceRegion(false, kMidWall));
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  auto Corrected = [](const fs::path &dir, const std::string &column)
  {
    return Single(test::LoadCsv(dir / "surface-Q-corrected.csv"),
                  fmt::format("E_surf {}[4] (J)", column), {{"i", 1}});
  };
  auto Outside = [](const fs::path &dir)
  {
    return Single(test::LoadCsv(dir / "surface-Q-edge.csv"), "E_out (J)",
                  {{"i", 1}, {"interface", 4}});
  };
  // An entry without a Region: no record, no share file, the window rule (no kept term on
  // this island: E_ft = E_out + sum_p f_p).
  CHECK(RegionRecord(window).is_null());
  CHECK_FALSE(fs::exists(window / "surface-response-region-share.csv"));
  for (const fs::path &dir : {window, lower, upper})
  {
    for (const char *kept : {"surface-response-uncovered-energy.csv",
                             "surface-response-domain-boundary-energy.csv",
                             "surface-response-conductor-consistency-energy.csv"})
    {
      CHECK_FALSE(fs::exists(dir / kept));
    }
  }
  const double window_ft = RecomposedFabricated(window, 1, 0, false, 0, 0);
  CHECK(Corrected(window, "postprocessed fixed-trace") ==
        Catch::Approx(Outside(window) + window_ft).epsilon(1.0e-10));
  // The patch table (f_p and the excluded set) is the window's on every run.
  CHECK(test::ReadFile(lower / "surface-response-patch-energy.csv") ==
        test::ReadFile(window / "surface-response-patch-energy.csv"));
  CHECK(test::ReadFile(upper / "surface-response-patch-energy.csv") ==
        test::ReadFile(window / "surface-response-patch-energy.csv"));
  for (const fs::path &dir : {lower, upper})
  {
    INFO("run " << dir.filename().string());
    // The recomposition from the open tables: E_out of the box + sum_p s_p f_p.
    const double box_ft = RecomposedFabricated(dir, 1, 0, true, 1, 0);
    const double box_ff = RecomposedFabricated(dir, 1, 1, true, 1, 0);
    CHECK(Corrected(dir, "postprocessed fixed-trace") ==
          Catch::Approx(Outside(dir) + box_ft).epsilon(1.0e-10));
    CHECK(Corrected(dir, "postprocessed fixed-flux") ==
          Catch::Approx(Outside(dir) + box_ff).epsilon(1.0e-10));
    // The record: the raw and the self-consistent evaluation of terminal 1; the box holds,
    // cuts and leaves out patches; its box / window ratio is the tables' one.
    const json record = RegionRecord(dir);
    REQUIRE(!record.is_null());
    REQUIRE(record.at("Evaluations").size() == 2);
    CHECK(record["Evaluations"][0]["Evaluation"] == "Raw");
    CHECK(record["Evaluations"][1]["Evaluation"] == "SelfConsistent");
    const auto &target = record["Evaluations"][0]["Targets"][0];
    CHECK(record["Evaluations"][0]["Excitation"].get<int>() == 1);
    CHECK(target["Index"].get<int>() == 4);
    CHECK(target["PatchesInside"].get<int>() > 0);
    CHECK(target["PatchesCut"].get<int>() > 0);
    CHECK(target["PatchesOutside"].get<int>() > 0);
    CHECK(target["CutShare"].get<double>() > 0.0);
    CHECK(target["CutShare"].get<double>() < 1.0);
    CHECK(target["FabricatedEnergyRegion"].get<double>() /
              target["FabricatedEnergyWindow"].get<double>() ==
          Catch::Approx(box_ft / window_ft).epsilon(1.0e-10));
    // The middle cells of each edge hold no point (tier 4: the reference point).
    CHECK(target["ReferencePointShare"].get<double>() > 0.0);
    CheckTierMagnitudes(dir, target, 1, 1);
  }
  // The shares themselves: each row its tier's ratio on the boxes that cut patches; the
  // edges whole on their side of the wall x = kMidWall.
  for (const fs::path &dir : {lower, upper})
  {
    INFO("run " << dir.filename().string());
    CheckedShareRows(dir, 1, 0);
    CheckedShareRows(dir, 1, 2);
  }
  CheckEdgeShares(window, mid_lower, mid_upper, 1);
  // Boxes that tile the island add up to the entry without a Region (every corrected
  // column; the raw participation too).
  for (const char *column :
       {"postprocessed fixed-trace", "postprocessed fixed-flux", "corrected"})
  {
    INFO("column " << column);
    CHECK(Corrected(lower, column) + Corrected(upper, column) ==
          Catch::Approx(Corrected(window, column)).epsilon(1.0e-10));
  }
  auto Raw = [](const fs::path &dir)
  { return Single(test::LoadCsv(dir / "surface-Q.csv"), "p_surf[4]", {{"i", 1}}); };
  CHECK(Raw(lower) + Raw(upper) == Catch::Approx(Raw(window)).epsilon(1.0e-10));
#endif
}

TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "Region target corrected energies count each patch's share inside the box "
                 "(eigenmode)",
                 "[regiontarget][eigensolver][surfaceresponseoperator][3d][Serial]"
                 "[Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  MPI_Comm comm = Mpi::World();
  const fs::path mesh_path = temp.temp_dir / "region-target-maxwell-island.mesh";
  if (Mpi::Root(comm))
  {
    mfem::Mesh serial = MakeSerialIslandMesh();
    std::ofstream output(mesh_path);
    serial.Print(output);
  }
  Mpi::Barrier(comm);
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  json config = ConvexMaxwellIslandConfig(crack_policy);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;
  config["Model"]["Lc"] = 1.0;
  UseDefaultConstruction(
      config["Solver"]["SurfaceResponseCorrection"],
      WriteDefaultConstructionLibrary(convex_library_3d_path, temp.temp_dir), false);
  config["Solver"]["SurfaceResponseCorrection"]["Developer"] = true;
  config["Solver"]["SurfaceResponseCorrection"]["CorrectionMode"] = "Both";
  config["Solver"]["SurfaceResponseCorrection"]["PatchEnergy"] = true;
  // The two lowest modes of the 1 m PEC box (as the staged / unstaged case: with N 1 an
  // 8-rank run measured a converged mode the self-consistent step had no field for); the
  // checks read mode 1.
  config["Solver"]["Eigenmode"] = {{"Target", 0.05}, {"N", 2}};
  config["Solver"]["Linear"]["DivFreeMaxIts"] = 0;  // the corrected solve: no projection
  auto Run = [&](const std::string &stem, const json &region)
  {
    json run = config;
    if (!region.is_null())
    {
      run["Boundaries"]["Postprocessing"]["Dielectric"][0]["Region"] = region;
    }
    const fs::path output =
        temp.temp_dir / (stem + "-" + test::CrackPolicyName(crack_policy));
    run["Problem"]["Output"] = output.string();
    IoData iodata(run, false);
    MakeOutputFolder(iodata, comm);
    BlockTimer::Reset();
    palace::Run(iodata, comm, utils::ConfigureOmp(), /*git_tag=*/nullptr);
    Mpi::Barrier(comm);
    return output;
  };
  const fs::path window = Run("region-maxwell-window", json());
  const fs::path lower = Run("region-maxwell-lower", HalfSpaceRegion(true));
  const fs::path upper = Run("region-maxwell-upper", HalfSpaceRegion(false));
  const fs::path mid_lower =
      Run("region-maxwell-mid-lower", HalfSpaceRegion(true, kMidWall));
  const fs::path mid_upper =
      Run("region-maxwell-mid-upper", HalfSpaceRegion(false, kMidWall));
  // The v1 default path (CUT-PLAN step 2): the whole-interface run without the developer
  // switch (CorrectionMode then defaults to PostprocessOnly). The default crack form only:
  // the legacy crack of the PEC island needs the switch (CUT-PLAN step 5a).
  fs::path v1_default;
  if (crack_policy == test::CrackPolicy::Default)
  {
    const json developer = config;
    config["Solver"]["SurfaceResponseCorrection"].erase("Developer");
    config["Solver"]["SurfaceResponseCorrection"].erase("CorrectionMode");
    v1_default = Run("region-maxwell-v1-default", json());
    config = developer;
  }
  if (!Mpi::Root(comm))
  {
    return;
  }
  if (!v1_default.empty())
  {
    // Without the switch the parked columns (fixed-flux, self-consistent) are not written:
    // 8 of surface-Q-corrected.csv and the 6 self-consistent columns of the eigenmode
    // confidence table; every other column keeps its header and order, and the raw and
    // fixed-trace corrected values are those of the run with the switch.
    for (const auto &[file, parked_count] :
         std::vector<std::pair<std::string, std::size_t>>{
             {"surface-Q-corrected.csv", 8}, {"surface-response-confidence.csv", 6}})
    {
      INFO("table " << file);
      const Table with_switch = test::LoadCsv(window / file);
      const Table without = test::LoadCsv(v1_default / file);
      std::vector<std::string> kept, headers;
      std::size_t parked = 0;
      for (auto it = with_switch.cbegin(); it != with_switch.cend(); ++it)
      {
        const bool hidden = it->header_text.find("fixed-flux") != std::string::npos ||
                            it->header_text.find("self-consistent") != std::string::npos;
        parked += hidden;
        if (!hidden)
        {
          kept.push_back(it->header_text);
        }
      }
      for (auto it = without.cbegin(); it != without.cend(); ++it)
      {
        headers.push_back(it->header_text);
      }
      CHECK(parked == parked_count);
      CHECK(headers == kept);
    }
    const Table with_switch = test::LoadCsv(window / "surface-Q-corrected.csv");
    const Table without = test::LoadCsv(v1_default / "surface-Q-corrected.csv");
    for (const char *header : {"p_surf raw", "p_surf corrected", "E_norm corrected (J)"})
    {
      INFO("column " << header);
      CHECK(test::ColumnByHeader(without, header).data ==
            test::ColumnByHeader(with_switch, header).data);
    }
  }
  auto Corrected = [](const fs::path &dir, const std::string &column)
  {
    return Single(test::LoadCsv(dir / "surface-Q-corrected.csv"),
                  fmt::format("E_surf {} (J)", column), {{"m", 1}, {"interface", 4}});
  };
  auto Outside = [](const fs::path &dir)
  {
    return Single(test::LoadCsv(dir / "surface-Q-edge.csv"), "E_out (J)",
                  {{"m", 1}, {"interface", 4}});
  };
  CHECK(RegionRecord(window).is_null());
  CHECK_FALSE(fs::exists(window / "surface-response-region-share.csv"));
  const double window_ft = RecomposedFabricated(window, -1, 0, false, 0, 0);
  // surface-Q-corrected.csv of the Maxwell path prints its energies in J with 16 decimals:
  // its resolution is 1e-16 J, not a relative one (the island's energies are ~1e-10 J).
  constexpr double kPrinted = 1.0e-15;
  CHECK(Corrected(window, "corrected") ==
        Catch::Approx(Outside(window) + window_ft).epsilon(1.0e-10).margin(kPrinted));
  CHECK(test::ReadFile(lower / "surface-response-patch-energy.csv") ==
        test::ReadFile(window / "surface-response-patch-energy.csv"));
  CHECK(test::ReadFile(upper / "surface-response-patch-energy.csv") ==
        test::ReadFile(window / "surface-response-patch-energy.csv"));
  for (const fs::path &dir : {lower, upper})
  {
    INFO("run " << dir.filename().string());
    // Mode 1 is the construction's first measurement: excitation 0 of the share rows.
    const double box_ft = RecomposedFabricated(dir, -1, 0, true, 0, 0);
    const double box_ff = RecomposedFabricated(dir, -1, 1, true, 0, 0);
    CHECK(Corrected(dir, "corrected") ==
          Catch::Approx(Outside(dir) + box_ft).epsilon(1.0e-10).margin(kPrinted));
    CHECK(Corrected(dir, "corrected fixed-flux") ==
          Catch::Approx(Outside(dir) + box_ff).epsilon(1.0e-10).margin(kPrinted));
    // Every measured mode has a raw and a self-consistent record (the solver may measure
    // more converged modes than N); mode 1 = excitation 0.
    const json record = RegionRecord(dir);
    REQUIRE(!record.is_null());
    REQUIRE(record.at("Evaluations").size() >= 2);
    REQUIRE(record["Evaluations"].size() % 2 == 0);
    CHECK(record["Evaluations"][0]["Evaluation"] == "Raw");
    CHECK(record["Evaluations"][1]["Evaluation"] == "SelfConsistent");
    CHECK(record["Evaluations"][1]["Excitation"].get<int>() == 0);
    const auto &target = record["Evaluations"][0]["Targets"][0];
    CHECK(record["Evaluations"][0]["Excitation"].get<int>() == 0);
    CHECK(target["Index"].get<int>() == 4);
    CHECK(target["PatchesInside"].get<int>() > 0);
    CHECK(target["PatchesCut"].get<int>() > 0);
    CHECK(target["PatchesOutside"].get<int>() > 0);
    CHECK(target["CutShare"].get<double>() > 0.0);
    CHECK(target["FabricatedEnergyRegion"].get<double>() /
              target["FabricatedEnergyWindow"].get<double>() ==
          Catch::Approx(box_ft / window_ft).epsilon(1.0e-10));
    CHECK(target["ReferencePointShare"].get<double>() > 0.0);
    CheckTierMagnitudes(dir, target, -1, 0);
  }
  // The shares themselves (mode 1 = excitation 0), as in the electrostatic case.
  for (const fs::path &dir : {lower, upper})
  {
    INFO("run " << dir.filename().string());
    CheckedShareRows(dir, 0, 0);
    CheckedShareRows(dir, 0, 2);
  }
  CheckEdgeShares(window, mid_lower, mid_upper, 0);
  for (const char *column : {"corrected", "corrected fixed-flux", "self-consistent"})
  {
    INFO("column " << column);
    CHECK(Corrected(lower, column) + Corrected(upper, column) ==
          Catch::Approx(Corrected(window, column)).epsilon(1.0e-10).margin(kPrinted));
  }
  CHECK(Corrected(lower, "raw") + Corrected(upper, "raw") ==
        Catch::Approx(Corrected(window, "raw")).epsilon(1.0e-10).margin(kPrinted));
#endif
}

// Ruling 2251 Q4 where a kept class holds part of an applied patch's claim (the situation
// in which the first two tiers differ; the default construction lays kept and applied
// claims end to end, so no driver case forms it). The operator-level island of the cases
// above with the Region x < kBoxWall on entry 4: the potential x[2] - 0.5 (inconsistent
// with the island's conductor state) makes the conductor-consistency gate exclude the 8
// cells of the edges x = 0.25 / 0.75 (their whole claims kept: tier 2 where they have
// points), and one more kept portion covers x in [0.25, 0.3125] of corner 1's claim along z
// = 0.25 (inside the box; the wall cuts that arm). Corner 1's share is then the in-box part
// of the points of its claim no kept class holds, not of all its points.
TEST_CASE_METHOD(
    test::SurfaceResponseFiles,
    "Region target share of a patch whose claim is partly kept raw counts only "
    "its points no kept class holds (electrostatic)",
    "[regiontarget][surfaceresponseoperator][conductorconsistency][3d][Serial]"
    "[Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  json config = ConvexIslandConfig(crack_policy);
  UseDefaultConstruction(
      config["Solver"]["Electrostatic"]["ResponseCorrection"],
      WriteDefaultConstructionLibrary(convex_library_3d_path, temp.temp_dir), true);
  config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Region"] = HalfSpaceRegion(true);
  IoData iodata(config, false);
  iodata.boundaries.cracked_attributes.insert(9);
  std::vector<std::unique_ptr<Mesh>> meshes;
  meshes.push_back(std::make_unique<Mesh>(MakeIslandMesh()));
  LaplaceOperator laplace(iodata, meshes);
  SurfaceResponseOperator response(iodata, laplace);
  REQUIRE(response.HasRegionClaims());
  REQUIRE(response.GetPatchCount() == 20);
  mfem::ParGridFunction potential(&laplace.GetH1Space().Get());
  mfem::FunctionCoefficient coefficient([](const mfem::Vector &x) { return x[2] - 0.5; });
  potential.ProjectCoefficient(coefficient);
  Vector V;
  potential.GetTrueDofs(V);
  std::set<int> excluded;
  for (const auto &record : response.ApplyConductorConsistencyGate(V, 1))
  {
    if (record.excluded)
    {
      excluded.insert(record.patch);
    }
  }
  REQUIRE(excluded.size() == 8);
  std::vector<SurfacePostOperator::UncoveredPerimeterPortion> gate_kept;
  for (const auto &portion : response.GetConductorConsistencyPortions())
  {
    gate_kept.push_back({portion.p0, portion.p1, portion.topology, portion.feature});
  }
  REQUIRE(!gate_kept.empty());
  const std::vector<SurfacePostOperator::UncoveredPerimeterPortion> corner_kept = {
      {{0.25, 0.5, 0.25}, {0.3125, 0.5, 0.25}, "kept", -1}};
  const std::vector<SurfacePostOperator::CoveragePartitionClass> kept = {
      {"ConductorConsistency", &gate_kept}, {"Kept", &corner_kept}};
  PostOperator<ProblemType::ELECTROSTATIC> post_op(iodata, laplace);
  mfem::ParDiscreteLinearOperator gradient(&laplace.GetH1Space().Get(),
                                           &laplace.GetNDSpace().Get());
  gradient.AddDomainInterpolator(new mfem::GradientInterpolator());
  gradient.Assemble();
  GridFunction field(laplace.GetNDSpace());
  gradient.Mult(potential, field.Real());
  field.Real() *= -1.0;
  Vector e(laplace.GetNDSpace().GetTrueVSize());
  field.Real().GetTrueDofs(e);
  field.Real().SetFromTrueDofs(e);
  field.Real().ExchangeFaceNbrData();
  const auto footprints = post_op.GetSurfacePostOp().GetInterfaceRegionPatchFootprints(
      {4}, field, nullptr, kept, response.GetRegionClaimPortions(),
      response.GetRegionClaimPatches(), response.GetRegionReferencePoints());
  const auto shares = SurfaceResponseOperator::ComputeRegionPatchShares(footprints);
  const auto &list = footprints.at(4);
  const auto &target = shares.at(4);
  REQUIRE(list.size() == 20);
  // Palace 0.20.0's convention (decision 2383): the footprint energies of the complex peak
  // phasor (e, 0) are exactly 1/2 of the real field's (the time average), the areas equal.
  {
    GridFunction field_c(laplace.GetNDSpace(), true);
    field_c.Real().SetFromTrueDofs(e);
    field_c.Imag() = 0.0;
    field_c.Real().ExchangeFaceNbrData();
    field_c.Imag().ExchangeFaceNbrData();
    const auto footprints_c = post_op.GetSurfacePostOp().GetInterfaceRegionPatchFootprints(
        {4}, field_c, nullptr, kept, response.GetRegionClaimPortions(),
        response.GetRegionClaimPatches(), response.GetRegionReferencePoints());
    const auto &list_c = footprints_c.at(4);
    REQUIRE(list_c.size() == list.size());
    const double w = electromagnetics::TimeAverageWeight(true);
    for (std::size_t p = 0; p < list.size(); p++)
    {
      INFO("patch " << p + 1);
      CHECK(list_c[p].open_energy == w * list[p].open_energy);
      CHECK(list_c[p].open_energy_in == w * list[p].open_energy_in);
      CHECK(list_c[p].energy == w * list[p].energy);
      CHECK(list_c[p].energy_in == w * list[p].energy_in);
      CHECK(list_c[p].area == list[p].area);
      CHECK(list_c[p].area_in == list[p].area_in);
    }
  }
  // Every patch: the first tier with a denominator, and that tier's ratio.
  for (std::size_t p = 0; p < list.size(); p++)
  {
    INFO("patch " << p + 1);
    const auto &f = list[p];
    const auto Ratio = [](double part, double whole)
    { return Catch::Approx(part / whole).epsilon(1.0e-14).margin(1.0e-15); };
    const int tier = f.open_energy != 0.0 ? 1 : f.energy != 0.0 ? 2 : f.area > 0.0 ? 3 : 4;
    CHECK(target.tier[p] == tier);
    CHECK(target.share[p] == (tier == 1   ? Ratio(f.open_energy_in, f.open_energy)
                              : tier == 2 ? Ratio(f.energy_in, f.energy)
                              : tier == 3 ? Ratio(f.area_in, f.area)
                                          : Ratio(f.reference_in ? 1.0 : 0.0, 1.0)));
    if (excluded.count(static_cast<int>(p)))
    {
      CHECK(f.open_energy == 0.0);  // the gate's class holds its whole claim
    }
  }
  CHECK(std::count(target.tier.begin(), target.tier.end(), 2) >= 4);
  // Corner 1 (origin (0.25, 0.5, 0.25)): cut by the wall, part of its claim kept, and a
  // first-tier share that differs from the energy ratio of all its points (found by its
  // origin among the reference points: every placed patch's, on every rank).
  const auto &origins = response.GetRegionReferencePoints();
  const auto corner = std::find_if(origins.begin(), origins.end(),
                                   [](const auto &origin)
                                   {
                                     return std::abs(origin[0] - 0.25) < 1.0e-12 &&
                                            std::abs(origin[2] - 0.25) < 1.0e-12;
                                   });
  REQUIRE(corner != origins.end());
  const auto c = static_cast<std::size_t>(std::distance(origins.begin(), corner));
  const auto &f = list[c];
  CHECK(target.tier[c] == 1);
  CHECK(target.placement[c] == SurfaceResponseOperator::RegionPlacement::CUT);
  CHECK(f.open_energy > 0.0);
  CHECK(f.open_energy < f.energy);
  CHECK(target.share[c] > 0.0);
  CHECK(target.share[c] < 1.0);
  CHECK(target.share[c] ==
        Catch::Approx(f.open_energy_in / f.open_energy).epsilon(1.0e-14));
  CHECK(std::abs(target.share[c] - f.energy_in / f.energy) > 1.0e-3);
#endif
}

// Decision 2257 MAJOR-2 (the text): on a two-dimensional mesh the warning says that every
// patch counts whole where its reference point lies and that the run is not refused; on a
// three-dimensional mesh it is due only when the wall cuts patches.
TEST_CASE("Region target warning text", "[regiontarget][surfaceresponseoperator][Serial]")
{
  using Catch::Matchers::ContainsSubstring;
  SurfaceResponseOperator::RegionTargetResponse response;
  response.patches_inside = 1;
  response.patches_outside = 1;
  response.patches_by_tier = {0, 0, 0, 2};
  const std::string text =
      SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", true);
  CHECK_THAT(text, ContainsSubstring("REGION TARGET 4 ON A TWO-DIMENSIONAL MESH"));
  CHECK_THAT(text, ContainsSubstring("every patch counts whole where its reference point "
                                     "(its origin) lies"));
  CHECK_THAT(text, ContainsSubstring("a wall within the matching distance R of an edge "
                                     "splits the raw terms but not the patches"));
  CHECK_THAT(text, ContainsSubstring("The run is not refused."));
  CHECK(SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", false).empty());
  // Decision 2257 E-3: the reference point's share, named whenever it is above zero (also
  // without a cut patch, and on a two-dimensional mesh).
  response.reference_point_share = 0.5;
  const std::string reference =
      SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", false);
  CHECK_THAT(reference,
             ContainsSubstring("REGION TARGET 4: its region wall cuts no patch"));
  CHECK_THAT(reference, ContainsSubstring("5.000e-01 of the box's fabricated energy (by "
                                          "magnitude, fixed trace) was assigned by the "
                                          "reference point"));
  CHECK_THAT(reference,
             ContainsSubstring("the product cannot tell whether the wall cuts them"));
  CHECK_THAT(SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", true),
             ContainsSubstring("5.000e-01 of the box's fabricated energy"));
  response.patches_cut = 2;
  response.cut_share = 0.25;
  const std::string cut =
      SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", false);
  CHECK_THAT(cut, ContainsSubstring("its region wall cuts 2 patch(es) carrying 2.500e-01"));
  CHECK_THAT(cut, ContainsSubstring("5.000e-01 of the box's fabricated energy"));
  response.reference_point_share = 0.0;
  CHECK_THAT(SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", false),
             !ContainsSubstring("assigned by the reference point"));
  // Decision 2257 MINOR-4: the record-only impedance-metal rule candidate's warning says
  // that its values are not recorded (it writes no Region leaf).
  const std::string candidate =
      SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", false, false);
  CHECK_THAT(
      candidate,
      ContainsSubstring("the impedance-metal rule candidate's values are not recorded"));
  CHECK_THAT(candidate, !ContainsSubstring("Diagnostics.RegionTargets"));
  CHECK_THAT(SurfaceResponseOperator::RegionTargetWarning(4, response, 1, "Raw", false),
             ContainsSubstring("every value in Diagnostics.RegionTargets"));
}

// Decision 2257 MAJOR-2 (the run): the 2D automatic problem (MakeAutomatic2DMesh: the metal
// line y = 0.5, x in [0.25, 0.75]; its SA entry 4 at R = 0.1) with entry 4 in the box x <
// 0.3 (a wall within R of the line end x = 0.25) or x < 0.5 (the corrected-capacitance
// device: the line as terminal 2, the library scaled by 1e-6). No claims exist: every patch
// is of tier 4 and the one at x = 0.25 counts whole in both boxes, while the raw energy of
// entry 4 moves with the wall; the warning prints once per construction; the runs end.
TEST_CASE_METHOD(
    test::SurfaceResponseFiles,
    "Region target on a two-dimensional mesh counts every patch whole where its "
    "reference point lies, with a warning",
    "[regiontarget][electrostaticsolver][surfaceresponseoperator][2d][Serial]"
    "[Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  using Catch::Matchers::ContainsSubstring;
  const auto crack_policy = GENERATE(test::CrackPolicy::Legacy, test::CrackPolicy::Default);
  INFO("crack policy: " << test::CrackPolicyName(crack_policy));
  const fs::path mesh_path = temp.temp_dir / "region-target-2d.mesh";
  {
    mfem::Mesh serial = MakeAutomatic2DMesh();
    if (Mpi::Root(Mpi::World()))
    {
      std::ofstream output(mesh_path);
      serial.Print(output);
    }
  }
  Mpi::Barrier(Mpi::World());
  json config = AutomaticConfig2D(crack_policy);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Solver"]["Electrostatic"]["ResponseCorrection"]["Library"] =
      WriteScaled2DLibrary(library_path, temp.temp_dir).string();
  config["Boundaries"]["Ground"] = {{"Attributes", {1, 3, 4}}};
  config["Boundaries"]["Terminal"] = {{{"Index", 1}, {"Attributes", {2}}},
                                      {{"Index", 2}, {"Attributes", {9, 10}}}};
  config["Solver"]["Linear"] = {{"Tol", 1.0e-12}, {"MaxIts", 100}};
  auto Run = [&](const std::string &stem, double wall)
  {
    json run = config;
    run["Boundaries"]["Postprocessing"]["Dielectric"][0]["Region"] =
        HalfSpaceRegion(true, wall);
    const std::string name = stem + "-" + test::CrackPolicyName(crack_policy);
    const fs::path output = temp.temp_dir / name;
    run["Problem"]["Output"] = output.string();
    const std::string log = CaptureStdout(
        temp.temp_dir / fmt::format("{}-{}.log", name, Mpi::Rank(Mpi::World())),
        [&]() { test::RunElectrostatic(run); });
    Mpi::Barrier(Mpi::World());
    return std::make_pair(output, log);
  };
  const auto near = Run("region-2d-near", 0.3);
  const auto far = Run("region-2d-far", 0.5);
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  auto Fabricated = [](const fs::path &dir)
  {
    const json record = RegionRecord(dir);
    REQUIRE(!record.is_null());
    REQUIRE(record.at("Evaluations").size() >= 1);
    for (const auto &evaluation : record["Evaluations"])
    {
      const auto &target = evaluation["Targets"][0];
      CHECK(target["Index"].get<int>() == 4);
      CHECK(target["PatchesCut"].get<int>() == 0);
      const auto tiers = target["PatchesByTier"].get<std::array<int, 4>>();
      CHECK(tiers[0] + tiers[1] + tiers[2] == 0);
      CHECK(tiers[3] > 0);
    }
    return record["Evaluations"][0]["Targets"][0]["FabricatedEnergyRegion"].get<double>();
  };
  for (const auto &[dir, log] : {near, far})
  {
    INFO("run " << dir.filename().string());
    CHECK(Occurrences(log, "ON A TWO-DIMENSIONAL MESH") == 1);
    CHECK_THAT(log,
               ContainsSubstring("every patch counts whole where its reference point"));
    CHECK_THAT(log, ContainsSubstring("1.000e+00 of the box's fabricated energy"));
  }
  const double near_fabricated = Fabricated(near.first);
  CHECK(near_fabricated != 0.0);
  CHECK(near_fabricated == Catch::Approx(Fabricated(far.first)).epsilon(1.0e-12));
  auto Raw = [](const fs::path &dir)
  { return Single(test::LoadCsv(dir / "surface-Q.csv"), "p_surf[4]", {{"i", 1}}); };
  CHECK(Raw(near.first) != Catch::Approx(Raw(far.first)).epsilon(1.0e-6));
#endif
}

// CUT-PLAN step 4 (lane v1table): the rows of surface-participation.csv of a Region target
// read the census of their own patches: recomposed here from the PatchEnergy tables (each
// patch's census reading, its region share and its fixed-trace fabricated energy on the
// target) and equal to the row's verdict columns; the row's p values are those of
// surface-Q-corrected.csv, and the entry without a Region reads its Type's cell.
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "Region target rows of surface-participation.csv read their own patches "
                 "(electrostatic)",
                 "[regiontarget][surfaceparticipation][electrostaticsolver]"
                 "[surfaceresponseoperator][3d][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  const fs::path mesh_path = temp.temp_dir / "region-target-island.mesh";
  if (Mpi::Root(Mpi::World()))
  {
    mfem::Mesh serial = MakeSerialIslandMesh(false, false, false, false, false, false, 16);
    StretchRightEdgeCells(serial);
    std::ofstream output(mesh_path);
    serial.Print(output);
  }
  Mpi::Barrier(Mpi::World());
  json config = ConvexIslandConfig(test::CrackPolicy::Default);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;
  config["Model"]["Lc"] = 1.0;
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  UseDefaultConstruction(
      correction, WriteDefaultConstructionLibrary(convex_library_3d_path, temp.temp_dir),
      true);
  correction["PatchEnergy"] = true;
  config["Solver"]["Linear"] = {{"Tol", 1.0e-12}, {"MaxIts", 400}};
  auto Run = [&](const std::string &stem, const json &region)
  {
    json run = config;
    if (!region.is_null())
    {
      run["Boundaries"]["Postprocessing"]["Dielectric"][0]["Region"] = region;
    }
    const fs::path output = temp.temp_dir / ("participation-" + stem);
    run["Problem"]["Output"] = output.string();
    test::RunElectrostatic(run);
    Mpi::Barrier(Mpi::World());
    return output;
  };
  const fs::path window = Run("window", json());
  const fs::path lower = Run("lower", HalfSpaceRegion(true));
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  auto Text = [](const Table &table, const std::string &header, std::size_t row)
  {
    const Column &column = test::ColumnByHeader(table, header);
    REQUIRE(row < column.text.size());
    return column.text[row];
  };
  for (const auto &[dir, region] : {std::pair{window, false}, std::pair{lower, true}})
  {
    INFO("run " << dir.filename().string());
    const Table rows = test::LoadCsv(dir / "surface-participation.csv");
    const auto interfaces = Select(rows, "interface", {{"point", 1}});
    const auto p_raw = Select(rows, "p raw", {{"point", 1}});
    const auto p_corrected = Select(rows, "p corrected (fixed-trace)", {{"point", 1}});
    const Table level = test::LoadCsv(dir / "surface-Q-corrected.csv");
    REQUIRE(interfaces.size() == rows.n_rows());  // one terminal, one level
    std::size_t row4 = rows.n_rows();
    for (std::size_t i = 0; i < interfaces.size(); i++)
    {
      // Interface 0: the Type total (here the one SA interface 4 of the window).
      const int interface = std::max(4, static_cast<int>(std::lround(interfaces[i])));
      CHECK(p_raw[i] ==
            Single(level, fmt::format("p_surf raw[{}]", interface), {{"i", 1}}));
      CHECK(p_corrected[i] ==
            Single(level, fmt::format("p_surf postprocessed fixed-trace[{}]", interface),
                   {{"i", 1}}));
      row4 = std::lround(interfaces[i]) == 4 ? i : row4;
    }
    REQUIRE(row4 < rows.n_rows());
    CHECK(rows.n_rows() ==
          (region ? 1 : 2));  // the window: its Type total, then interface 4
    CHECK(Text(rows, "scope", row4) == (region ? "region" : "interface"));
    CHECK(Text(rows, "scope", 0) == (region ? "region" : "Type"));
    CHECK(Text(rows, "convergence", row4) == "MOVING: FIRST-ITERATION");
    // The census of the row: the Type's cell (no Region) or the box's own patches, each
    // fabricated energy counted with its share. The cells at the right edge are stretched
    // (StretchRightEdgeCells), so the box's own census is finer than its Type's cell: a box
    // row that inherited its Type's census would fail here.
    const auto cell = RecomposedCensus(dir, 1, region, 1);
    const double m90 = Select(rows, "h/R m90", {{"point", 1}, {"interface", 4}}).at(0);
    const double m50 = Select(rows, "h/R m50", {{"point", 1}, {"interface", 4}}).at(0);
    REQUIRE(std::isfinite(cell.quantiles[2]));
    CHECK(m90 == Catch::Approx(cell.quantiles[2]));
    CHECK(m50 == Catch::Approx(cell.quantiles[1]));
    const double type_m90 = TypeCellM90(dir, "i", 1, "SA");
    if (region)
    {
      CHECK(m90 < 0.9 * type_m90);
    }
    else
    {
      CHECK(m90 == Catch::Approx(type_m90));
    }
    // One solve: never SETTLED, so never RESOLVED (Order 1 has no census bar: NO-BARS).
    CHECK(Text(rows, "resolution (RESOLVED needs SETTLED)", row4) ==
          ParticipationResolutionWord(cell.quantiles[2], 1, false, region,
                                      BuiltInParticipationVerdictBars(), "Electrostatic"));
  }
#endif
}

// The same on the Maxwell path (postoperator.cpp's rows): on the mesh whose right-edge
// cells are stretched, the eigenmode rows of the lower box read the census of its own
// patches, finer than the Type's cell, and a whole target reads its Type's cell.
TEST_CASE_METHOD(test::SurfaceResponseFiles,
                 "Region target rows of surface-participation.csv read their own patches "
                 "(eigenmode)",
                 "[regiontarget][surfaceparticipation][eigensolver]"
                 "[surfaceresponseoperator][3d][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  MPI_Comm comm = Mpi::World();
  const fs::path mesh_path = temp.temp_dir / "region-target-maxwell-island-stretched.mesh";
  if (Mpi::Root(comm))
  {
    mfem::Mesh serial = MakeSerialIslandMesh(false, false, false, false, false, false, 16);
    StretchRightEdgeCells(serial);
    std::ofstream output(mesh_path);
    serial.Print(output);
  }
  Mpi::Barrier(comm);
  json config = ConvexMaxwellIslandConfig(test::CrackPolicy::Default);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;
  config["Model"]["Lc"] = 1.0;
  UseDefaultConstruction(
      config["Solver"]["SurfaceResponseCorrection"],
      WriteDefaultConstructionLibrary(convex_library_3d_path, temp.temp_dir), false);
  config["Solver"]["SurfaceResponseCorrection"]["PatchEnergy"] = true;
  config["Solver"]["Eigenmode"] = {{"Target", 0.05}, {"N", 2}};
  auto Run = [&](const std::string &stem, const json &region)
  {
    json run = config;
    if (!region.is_null())
    {
      run["Boundaries"]["Postprocessing"]["Dielectric"][0]["Region"] = region;
    }
    const fs::path output = temp.temp_dir / ("participation-maxwell-" + stem);
    run["Problem"]["Output"] = output.string();
    IoData iodata(run, false);
    MakeOutputFolder(iodata, comm);
    BlockTimer::Reset();
    palace::Run(iodata, comm, utils::ConfigureOmp(), /*git_tag=*/nullptr);
    Mpi::Barrier(comm);
    return output;
  };
  const fs::path window = Run("window", json());
  const fs::path lower = Run("lower", HalfSpaceRegion(true));
  if (!Mpi::Root(comm))
  {
    return;
  }
  const int order = config["Solver"].value("Order", 1);
  for (const auto &[dir, region] : {std::pair{window, false}, std::pair{lower, true}})
  {
    INFO("run " << dir.filename().string());
    const Table rows = test::LoadCsv(dir / "surface-participation.csv");
    const std::vector<std::pair<std::string, int>> mode1 = {{"point", 1}, {"interface", 4}};
    REQUIRE(Select(rows, "h/R m90", mode1).size() == 1);
    const double m90 = Select(rows, "h/R m90", mode1).at(0);
    CHECK(Select(rows, "p corrected (fixed-trace)", mode1).at(0) ==
          Catch::Approx(Single(test::LoadCsv(dir / "surface-Q-corrected.csv"),
                               "p_surf corrected", {{"m", 1}, {"interface", 4}}))
              .epsilon(1.0e-9));
    // Mode 1 is the construction's first measurement: excitation 0 of the share rows.
    const auto cell = RecomposedCensus(dir, -1, region, 0);
    REQUIRE(std::isfinite(cell.quantiles[2]));
    CHECK(m90 == Catch::Approx(cell.quantiles[2]));
    const double type_m90 = TypeCellM90(dir, "m", 1, "SA");
    if (region)
    {
      CHECK(m90 < type_m90);
      CHECK(m90 != Catch::Approx(type_m90));
    }
    else
    {
      CHECK(m90 == Catch::Approx(type_m90));
    }
    std::size_t row = 0;
    const Column &interfaces = test::ColumnByHeader(rows, "interface");
    const Column &points = test::ColumnByHeader(rows, "point");
    while (row < interfaces.data.size() &&
           !(std::lround(interfaces.data[row]) == 4 && std::lround(points.data[row]) == 1))
    {
      row++;
    }
    REQUIRE(row < interfaces.data.size());
    CHECK(test::ColumnByHeader(rows, "scope").text[row] ==
          (region ? "region" : "interface"));
    CHECK(test::ColumnByHeader(rows, "resolution (NOT YET TESTED here; RESOLVED needs "
                                     "SETTLED)")
              .text[row] ==
          ParticipationResolutionWord(cell.quantiles[2], order, false, region,
                                      BuiltInParticipationVerdictBars(), "Eigenmode"));
  }
#endif
}

// CUT-PLAN step 4 (lane v1table; the supervisor's steer on the base's write-through-symlink
// defect of the per-level region-share file): the table's region rows are formed in memory
// at each level, never from a per-level file, so the rows of iteration 1 of a two-level run
// equal the rows of a one-level run on the same first mesh, and the second level has rows
// of its own. The defect itself is fixed by the checked writers (a file at a path where
// SaveIteration left a symlink is replaced, not written through): iteration 1's archived
// region-share file keeps the first level's rows and the top-level one is a real file of
// the second level. Conforming refinement: the first level solves the given mesh itself (a
// nonconforming AMR run starts from the mesh's nonconforming form, whose reordering moves a
// box value of this small fixture by about 3e-5 relative).
TEST_CASE_METHOD(
    test::SurfaceResponseFiles,
    "Region target rows of iteration 1 equal a one-level run's (electrostatic, AMR)",
    "[regiontarget][surfaceparticipation][electrostaticsolver]"
    "[surfaceresponseoperator][3d][Serial][Parallel]")
{
#if !defined(MFEM_USE_GSLIB)
  SKIP("SurfaceResponseOperator requires MFEM_USE_GSLIB");
#else
  const fs::path mesh_path = temp.temp_dir / "region-target-island-tet.mesh";
  if (Mpi::Root(Mpi::World()))
  {
    mfem::Mesh serial = MakeSerialIslandMesh(false, true);  // tetrahedra: conforming AMR
    std::ofstream output(mesh_path);
    serial.Print(output);
  }
  Mpi::Barrier(Mpi::World());
  json config = ConvexIslandConfig(test::CrackPolicy::Default);
  config["Model"]["Mesh"] = mesh_path.string();
  config["Model"]["L0"] = 1.0;
  config["Model"]["Lc"] = 1.0;
  auto &correction = config["Solver"]["Electrostatic"]["ResponseCorrection"];
  UseDefaultConstruction(
      correction, WriteDefaultConstructionLibrary(convex_library_3d_path, temp.temp_dir),
      true);
  correction["PatchEnergy"] = true;
  config["Solver"]["Linear"] = {{"Tol", 1.0e-12}, {"MaxIts", 400}};
  config["Boundaries"]["Postprocessing"]["Dielectric"][0]["Region"] = HalfSpaceRegion(true);
  std::map<std::string, std::string> logs;
  auto Run = [&](const std::string &stem, const json &refinement)
  {
    json run = config;
    run["Model"]["Refinement"] = refinement;
    const fs::path output = temp.temp_dir / ("participation-levels-" + stem);
    run["Problem"]["Output"] = output.string();
    logs[stem] = CaptureStdout(
        temp.temp_dir / fmt::format("levels-{}-{}.log", stem, Mpi::Rank(Mpi::World())),
        [&]() { test::RunElectrostatic(run); });
    Mpi::Barrier(Mpi::World());
    return output;
  };
  const fs::path two = Run("two", {{"MaxIts", 1},
                                   {"Tol", 1.0e-9},
                                   {"UpdateFraction", 0.5},
                                   {"Nonconformal", false},
                                   {"SaveAdaptIterations", true}});
  const fs::path one = Run("one", {{"MaxIts", 0}});
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  // Lane v1wordscode (R1): the trace-closure gates are one information line per run, also
  // over two adaptive levels; the per-solve Warning is gone.
  for (const auto &[stem, log] : logs)
  {
    INFO("run " << stem);
    CHECK(Occurrences(log, "the gap between two closures, information, not a verdict") ==
          1);
    CHECK(Occurrences(log, "confidence limits were exceeded") == 0);
  }
  const Table levels = test::LoadCsv(two / "surface-participation.csv");
  const Table single = test::LoadCsv(one / "surface-participation.csv");
  const Column &iteration = test::ColumnByHeader(levels, "iteration");
  REQUIRE(single.n_rows() == 1);
  REQUIRE(levels.n_rows() == 2);
  CHECK(iteration.data[0] == 1.0);
  CHECK(iteration.data[1] == 2.0);
  CHECK(test::ColumnByHeader(levels, "scope").text[0] == "region");
  CHECK(test::ColumnByHeader(levels, "unknowns").data[1] >
        test::ColumnByHeader(levels, "unknowns").data[0]);
  for (const char *header :
       {"unknowns", "p raw", "p corrected (fixed-trace)", "h/R m90", "h/R m50"})
  {
    INFO("column " << header);
    const double a = test::ColumnByHeader(levels, header).data[0];
    const double b = test::ColumnByHeader(single, header).data[0];
    INFO("two-level run " << fmt::format("{:.15e}", a) << ", one-level run "
                          << fmt::format("{:.15e}", b));
    CHECK(((std::isnan(a) && std::isnan(b)) || a == Catch::Approx(b).epsilon(1.0e-10)));
  }
  for (const char *header : {"scope", "resolution (RESOLVED needs SETTLED)", "coverage",
                             "summary", "convergence"})
  {
    INFO("column " << header);
    CHECK(test::ColumnByHeader(levels, header).text[0] ==
          test::ColumnByHeader(single, header).text[0]);
  }
  CHECK(test::ColumnByHeader(levels, "convergence").text[0] == "MOVING: FIRST-ITERATION");
  // The iteration archive left the table at the top level, a real file.
  CHECK_FALSE(fs::is_symlink(two / "surface-participation.csv"));
  CHECK_FALSE(fs::exists(two / "iteration1" / "surface-participation.csv"));
  // The per-level region-share file: the archived copy of iteration 1 holds the rows of the
  // one-level run (the second level did not write through the archive's symlink), and the
  // top-level file is a real file with the second level's energies.
  const fs::path share_file = "surface-response-region-share.csv";
  REQUIRE(fs::is_regular_file(two / "iteration1" / share_file));
  CHECK_FALSE(fs::is_symlink(two / "iteration1" / share_file));
  CHECK_FALSE(fs::is_symlink(two / share_file));
  const Table archived = test::LoadCsv(two / "iteration1" / share_file);
  const Table single_shares = test::LoadCsv(one / share_file);
  const Table final_shares = test::LoadCsv(two / share_file);
  REQUIRE(archived.n_rows() > 0);
  REQUIRE(archived.n_rows() == single_shares.n_rows());
  for (const char *header : {"excitation", "target", "patch", "share", "energy (J)",
                             "energy_in (J)", "area (m^2)", "area_in (m^2)"})
  {
    INFO("region-share column " << header);
    const Column &a = test::ColumnByHeader(archived, header);
    const Column &b = test::ColumnByHeader(single_shares, header);
    for (std::size_t i = 0; i < archived.n_rows(); i++)
    {
      INFO("row " << i << ": archived " << fmt::format("{:.15e}", a.data[i])
                  << ", one-level run " << fmt::format("{:.15e}", b.data[i]));
      CHECK(a.data[i] == Catch::Approx(b.data[i]).epsilon(1.0e-10).margin(1.0e-30));
    }
  }
  bool final_level_differs = final_shares.n_rows() != archived.n_rows();
  for (std::size_t i = 0; !final_level_differs && i < archived.n_rows(); i++)
  {
    const double a = test::ColumnByHeader(archived, "energy (J)").data[i];
    const double b = test::ColumnByHeader(final_shares, "energy (J)").data[i];
    final_level_differs = std::abs(a - b) > 1.0e-8 * std::abs(a);
  }
  CHECK(final_level_differs);
#endif
}

}  // namespace palace
