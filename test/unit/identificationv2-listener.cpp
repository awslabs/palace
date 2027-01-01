// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <catch2/catch_test_case_info.hpp>
#include <catch2/reporters/catch_reporter_event_listener.hpp>
#include <catch2/reporters/catch_reporter_registrars.hpp>
#include "models/identificationv2elementimage.hpp"

namespace
{

// The process-wide counts of the samples accepted by their image (the serving's record
// writes them as SamplesOutsideElementByDesign and SamplesUnconvergedAcceptedByImage), back
// to zero on every process for each test case: a case that calls InterfaceDensityAt
// directly leaves its counts, and a serving in a later case of a random order would write
// them. This makes the test stream independent of its order; it changes nothing in the
// product.
class IdentificationV2SampleCounts : public Catch::EventListenerBase
{
public:
  using Catch::EventListenerBase::EventListenerBase;

  void testCaseStarting(const Catch::TestCaseInfo &) override
  {
    palace::identv2::RestoreSamplesAcceptedByImage(0, 0);
  }
};

CATCH_REGISTER_LISTENER(IdentificationV2SampleCounts)

}  // namespace
