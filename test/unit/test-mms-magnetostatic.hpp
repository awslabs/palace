// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_MMS_MAGNETOSTATIC_HPP
#define PALACE_TEST_MMS_MAGNETOSTATIC_HPP

// Shared declarations for the magnetostatic MMS tests. They run on the manufactured vector
// fields of the driven MMS tests (test-mms-driven.hpp), read as the vector potential A
// with flux density B = ∇×A, on the cases with n×A = 0 on every face.

#include "test-mms-driven.hpp"

namespace palace::testing::mms::magnetostatic
{

using driven::MmsCase;

void CheckExactness(const MmsCase &polynomial);
void CheckConvergence(const MmsCase &smooth);

// End-to-end comparison of two backends' data.
void CheckAgreement(const MmsCase &candidate, const MmsCase &reference);

}  // namespace palace::testing::mms::magnetostatic

#endif  // PALACE_TEST_MMS_MAGNETOSTATIC_HPP
