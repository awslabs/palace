// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, the statement stage on a mesh: the profile line of version
// 1 (ruling P2-R2; design note 8.4).

#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2statement.hpp"

using namespace palace;

TEST_CASE("IdentificationV2 statement reads at the library radius 1.9 um only",
          "[identificationv2][Serial]")
{
  CHECK(identv2::ProfileAccepted(1.9));
  CHECK(identv2::ProfileAccepted(1.9 * (1 + 0.5e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(1.9 * (1 + 2e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(1.9 * (1 - 2e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(2.0));
}
