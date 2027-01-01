// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE DRIVER END TO END ON THE FIXTURE FIX3D-A, EIGENMODE AND DRIVEN: the executable's own
// path (palace::Run) on the device's Maxwell forms of its configuration (made here from
// config-es.json: the island and the ground PEC, a lumped port on the port face from the
// island's top edge to the pocket wall, Order 1, the same response-correction block under
// Solver.SurfaceResponseCorrection), against the fixture's store; every table of the run
// against its kept reference (test/data/identificationv2/fix3d/expected-eigen/ and
// expected-driven/, made by these cases' own runs with PALACE_FIX3D_KEEP set).

#include <string>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "identificationv2fix3dtesting.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::test::fix3d;
using json = nlohmann::json;

namespace
{

// THE BOUNDS (a table's, relative to the larger modulus): ten times the largest relative
// difference read over eight runs of one binary (1, 2, 4 and 8 ranks, twice each), rounded
// up to a power of ten. The readings, eigenmode: domain-E 2.4e-7; eig (Re f) 4.3e-11;
// error-indicators 5.1e-8; port-EPR 4.4e-9 (by modulus: the eigenvector's sign is free);
// surface-Q-edge 1.7e-10; surface-Q 8.1e-11; surface-participation 5.7e-10; the serving's
// record 1.6e-7; port-I and port-V 2.2e-9 (mode 2 at 4 ranks) in the parts that carry the
// mode, Re V and Im I, with their sign; their other parts free (round-off of a lossless
// mode: about 1e-13 V and 1e-16 A). Driven: domain-E 3.9e-5 (E_mag, a small part of
// the field); error-indicators 4.8e-6; port-I, port-S (its phase), port-V 1.9e-7;
// surface-Q-edge 1.2e-8; surface-Q 2.5e-9; surface-participation 2.9e-9; the serving's
// record 3.5e-7, but its largest imaginary share 1.8e-4 (8 ranks), read at 1e-2 (in the
// eigenmode that share is round-off of a real field: free).
// THE RUNS' AND OWNERS' TABLES (surface-response-maxwell-runs.csv, -owners.csv) A COLUMN
// CLASS APART, by the same rule over the same eight runs, eigenmode / driven: the ENERGY
// columns (served, thin, device cells, stored cell energy) 3.7e-8 / 2.8e-8, bound 1e-6; the
// RESIDUAL columns (the wall's reading, departure and misclosure, the owner's residual and
// departure) 1.2e-5 / 1.4e-5, bound 1e-3; every other number (the stretch's ends, the wall
// scale, the uncovered wall, the frequency, the foot) 5.0e-9 / 6.1e-9, the table's 1e-7.
// A fault that drops the imaginary part of the Maxwell line integrals moves the driven
// owners' served energies by 2.3e-4 (seen at 1e-6). THE RUNS TABLE IS BLIND TO IT BY ITS
// OWN READINGS: its energy columns are thin energies, which that fault does not move, and
// the one cell it moves (misclosure / scale, by 1.2e-4) lies within ten times that column's
// round-off reading (1.35e-5: bound 1e-3).
const std::map<std::string, double> kWallColumnBounds = {
    {"served SA (J)", 1.0e-6},
    {"served MS (J)", 1.0e-6},
    {"served MA (J)", 1.0e-6},
    {"thin SA (J)", 1.0e-6},
    {"thin MS (J)", 1.0e-6},
    {"thin MA (J)", 1.0e-6},
    {"device cells (J)", 1.0e-6},
    {"device cells with D (J)", 1.0e-6},
    {"stored cell energy (J)", 1.0e-6},
    {"residual", 1.0e-3},
    {"departure", 1.0e-3},
    {"contact departure", 1.0e-3},
    {"reading / scale", 1.0e-3},
    {"reading / own wall scale", 1.0e-3},
    {"misclosure (V)", 1.0e-3},
    {"misclosure / scale", 1.0e-3},
    {"misclosure / own wall scale", 1.0e-3},
    {"foot paths' difference / wall scale", 1.0e-3}};
// THE EIGENMODE'S FREE CELLS: the round-off cells, the port's round-off parts and the real
// field's largest imaginary share.
const std::set<std::string> kEigenFreeCells = []
{
  auto cells = kRoundOffCells;
  cells.insert({"Im{V[1]} (V)", "Re{I[1]} (A)", "LargestImaginaryShare"});
  return cells;
}();
const KeptRules kEigenRules = {{{"domain-E.csv", 1.0e-5},
                                {"eig.csv", 1.0e-9},
                                {"error-indicators.csv", 1.0e-6},
                                {"port-EPR.csv", 1.0e-7},
                                {"port-I.csv", 1.0e-7},
                                {"port-V.csv", 1.0e-7},
                                {"surface-Q-edge.csv", 1.0e-8},
                                {"surface-Q.csv", 1.0e-9},
                                {"surface-participation.csv", 1.0e-8},
                                {"surface-response-maxwell-runs.csv", 1.0e-7},
                                {"surface-response-owners.csv", 1.0e-7},
                                {"v2serving.json", 1.0e-5}},
                               kEigenFreeCells,
                               {"p[1]"},
                               {},
                               {{"surface-response-maxwell-runs.csv", kWallColumnBounds},
                                {"surface-response-owners.csv", kWallColumnBounds}}};
const KeptRules kDrivenRules = {{{"domain-E.csv", 1.0e-3},
                                 {"error-indicators.csv", 1.0e-4},
                                 {"port-I.csv", 1.0e-5},
                                 {"port-S.csv", 1.0e-5},
                                 {"port-V.csv", 1.0e-5},
                                 {"surface-Q-edge.csv", 1.0e-6},
                                 {"surface-Q.csv", 1.0e-7},
                                 {"surface-participation.csv", 1.0e-7},
                                 {"surface-response-maxwell-runs.csv", 1.0e-7},
                                 {"surface-response-owners.csv", 1.0e-7},
                                 {"v2serving.json", 1.0e-5}},
                                kRoundOffCells,
                                {},
                                {},
                                {{"surface-response-maxwell-runs.csv", kWallColumnBounds},
                                 {"surface-response-owners.csv", kWallColumnBounds},
                                 {"v2serving.json", {{"LargestImaginaryShare", 1.0e-2}}}}};

// THE DEVICE'S MAXWELL FORM: problem `type`, the lumped port's own keys `port`.
json MaxwellConfig(const std::filesystem::path &out, const std::string &type,
                   const json &port)
{
  json c = EsConfig(out);
  c["Problem"]["Type"] = type;
  json correction = c["Solver"]["Electrostatic"]["ResponseCorrection"];
  correction.erase("TraceCoupling");  // the record's route's key: refused on this route
  c["Solver"].erase("Electrostatic");
  c["Solver"]["SurfaceResponseCorrection"] = correction;
  c["Solver"]["Order"] = 1;
  c["Solver"]["Linear"] = {
      {"Type", "Default"}, {"KSPType", "GMRES"}, {"Tol", 1.0e-8}, {"MaxIts", 500}};
  c["Boundaries"].erase("Ground");
  c["Boundaries"].erase("Terminal");
  c["Boundaries"]["PEC"] = {{"Attributes", {5, 9}}};
  json p = {{"Index", 1}, {"Attributes", {20}}, {"Direction", "+Y"}};
  p.update(port);
  c["Boundaries"]["LumpedPort"] = json::array({p});
  return c;
}

// The serving's own record of a Maxwell run: its records and fields, printed.
void CheckServed(const std::map<std::string, std::string> &live, const std::string &problem)
{
  if (!Mpi::Root(Mpi::World()))
  {
    return;
  }
  const auto v = json::parse(live.at("v2serving.json"));
  Mpi::Print(Mpi::World(), "fix3d {}: the serving's record: {} records, {} fields\n",
             problem, v.at("Records").dump(), v.at("Fields").size());
  CHECK(v.at("Records").get<int>() >=
        18);  // the eight placements' and the ten runs' a field
  CHECK(v.at("Fields").size() >= 1);
}

}  // namespace

TEST_CASE_METHOD(palace::test::SharedTempDir,
                 "IdentificationV2 fix3d maxwell EIGENMODE END TO END: the island's mode "
                 "through a lumped port of 20 nH on the port face; the driver serves the "
                 "device by the stored models and the section and writes every table as "
                 "its kept reference holds it",
                 "[identificationv2][Serial][Parallel]")
{
  json c = MaxwellConfig(temp_dir / "eigen", "Eigenmode", {{"L", 20.0e-9}});
  c["Solver"]["Eigenmode"] = {{"N", 1}, {"Target", 10.0}, {"Save", 0}};
  const auto live = RunDriver(c);
  CheckServed(live, "eigen");
  CheckAgainstKept(live, "eigen", kEigenRules);
}

TEST_CASE_METHOD(
    palace::test::SharedTempDir,
    "IdentificationV2 fix3d maxwell DRIVEN END TO END at 5 GHz: a 50-ohm lumped "
    "port on the port face; the driver serves the device by the stored models "
    "and the section and writes every table as its kept reference holds it",
    "[identificationv2][Serial][Parallel]")
{
  json c =
      MaxwellConfig(temp_dir / "driven", "Driven", {{"R", 50.0}, {"Excitation", true}});
  c["Solver"]["Driven"] = {{"Samples", json::array({{{"Type", "Point"}, {"Freq", {5.0}}}})},
                           {"Save", {5.0}}};
  c["Solver"]["SurfaceResponseCorrection"]["CorrectedFrequencies"] = {5.0};
  const auto live = RunDriver(c);
  CheckServed(live, "driven");
  CheckAgainstKept(live, "driven", kDrivenRules);
}
