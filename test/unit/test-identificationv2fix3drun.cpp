// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE DRIVER END TO END ON THE FIXTURE FIX3D-A, ELECTROSTATIC: the executable's own path
// (palace::Run) on the device's configuration as committed, against the fixture's store;
// the serving's own record (its records, the coverage by cause, the raw by word) and every
// table of the run against its kept reference (test/data/identificationv2/fix3d/
// expected-es/, made by this case's own run with PALACE_FIX3D_KEEP set).

#include <string>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "fixtures.hpp"
#include "identificationv2fix3dtesting.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::test::fix3d;

namespace
{

// THE BOUNDS (a table's, relative to the larger modulus): ten times the largest relative
// difference read over eight runs of one binary (1, 2, 4 and 8 ranks, twice each), rounded
// up to a power of ten, at least 1e-11 (a table read equal as printed: ten times its last
// printed digit). The readings: domain-E 6.9e-13; error-indicators 1.6e-8; surface-Q-edge
// 2.7e-10; surface-Q 1.7e-10; surface-participation 2.6e-10;
// surface-response-owners 7.0e-9; terminal-C, -Cinv, -Cm, -V 0; the serving's
// record 8.8e-10 (its round-off cells free).
const KeptRules kEsRules = {{{"domain-E.csv", 1.0e-11},
                             {"error-indicators.csv", 1.0e-6},
                             {"surface-Q-edge.csv", 1.0e-8},
                             {"surface-Q.csv", 1.0e-8},
                             {"surface-participation.csv", 1.0e-8},
                             {"surface-response-owners.csv", 1.0e-7},
                             {"terminal-C.csv", 1.0e-11},
                             {"terminal-Cinv.csv", 1.0e-11},
                             {"terminal-Cm.csv", 1.0e-11},
                             {"terminal-V.csv", 1.0e-11},
                             {"v2serving.json", 1.0e-8}},
                            kRoundOffCells,
                            {},
                            {}};

}  // namespace

TEST_CASE_METHOD(
    palace::test::SharedTempDir,
    "IdentificationV2 fix3d run ELECTROSTATIC END TO END: the driver on the "
    "device serves K1's and W2's eight placements by their stored models and "
    "the ten straight runs by the section, counts the rest raw by word "
    "(NO-MODEL, NOT-BUILT), and writes every table as its kept reference holds "
    "it (the designer table, the owners, the capacitance, the serving's record); "
    "a short of the island to the ground would move them",
    "[identificationv2][Serial][Parallel]")
{
  const auto live = RunDriver(EsConfig(temp_dir / "es"));
  if (Mpi::Root(Mpi::World()))
  {
    const auto v = nlohmann::json::parse(live.at("v2serving.json"));
    CHECK(v.at("Records") == 18);  // the eight placements' records and the ten runs'
    REQUIRE(v.at("Sources").size() == 1);
    const auto &types = v.at("Sources").at(0).at("Types");
    for (const char *T : {"SA", "MS", "MA"})
    {
      const auto &t = types.at(T);
      CAPTURE(T);
      CHECK(t.at("ByCause").at("3D models").get<double>() > 0.0);
      CHECK(t.at("ByCause").at("section owners").get<double>() > 0.0);
      CHECK(t.at("RawByWord").at("NO-MODEL").get<double>() > 0.0);
      CHECK(t.at("RawByWord").at("NOT-BUILT").get<double>() > 0.0);
    }
    Mpi::Print(
        Mpi::World(),
        "fix3d run es: {} records; SA served by 3D models {:.6e}, by sections {:.6e}, "
        "raw NO-MODEL {:.6e}, NOT-BUILT {:.6e} J\n",
        v.at("Records").get<int>(),
        types.at("SA").at("ByCause").at("3D models").get<double>(),
        types.at("SA").at("ByCause").at("section owners").get<double>(),
        types.at("SA").at("RawByWord").at("NO-MODEL").get<double>(),
        types.at("SA").at("RawByWord").at("NOT-BUILT").get<double>());
  }
  CheckAgainstKept(live, "es", kEsRules);
}
