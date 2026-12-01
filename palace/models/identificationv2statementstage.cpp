// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, THE STATEMENT STAGE ON A MESH (worker B from the shared
// tip on): the profile line, the scaling, the 2D frames, the context prefilter and
// ClassifyChains [design note 2.2 (c), 2.3, 8].

#include "identificationv2statement.hpp"

#include <cmath>

namespace palace::identv2
{

// The profile line of version 1 [design note 8.4; base 12 params.py SC_UNIT]: the library
// radius R_um must equal the statement's 1.9 um to |R_um / 1.9 - 1| <= 1e-12.
bool ProfileAccepted(double R_um)
{
  return std::abs(R_um / kRStatementUm - 1.0) <= kProfileUnitTolerance;
}

}  // namespace palace::identv2
