// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, the fold decision: the cut of one triangle by a plane
// (base 12 classify.py:371-378).

#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2fold.hpp"

using namespace palace;

TEST_CASE("IdentificationV2 fold section cuts a triangle by a plane",
          "[identificationv2][Serial]")
{
  const std::array<identv2::Point3, 3> P = {identv2::Point3{0.0, 0.0, -1.0},
                                            identv2::Point3{2.0, 0.0, 1.0},
                                            identv2::Point3{0.0, 2.0, 3.0}};
  // The plane z = 0: sides 0-1 and 2-0 cross it, 1-2 does not.
  const auto two = identv2::CutTriangle(P, {-1.0, 1.0, 3.0}, {-1, 1, 1});
  REQUIRE(two.size() == 2);
  CHECK(two[0] == identv2::Point3{1.0, 0.0, 0.0});
  CHECK(two[1] == identv2::Point3{0.0, 2.0 - 2.0 * (3.0 / 4.0), 0.0});
  // A node on the plane is taken; the side to it is not cut twice.
  const auto on = identv2::CutTriangle(P, {-1.0, 0.0, 3.0}, {-1, 0, 1});
  REQUIRE(on.size() == 2);
  CHECK(on[0] == P[1]);
  // All on one side: no cut.
  CHECK(identv2::CutTriangle(P, {1.0, 2.0, 3.0}, {1, 1, 1}).empty());
}
