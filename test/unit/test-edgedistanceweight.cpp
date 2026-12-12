// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// EdgeDistanceOutsideWeight's band in its fixed form of explicit fused multiply-adds: near
// an evaluation in long double; the bits of an unfused evaluation out of line; the same
// bits by a direct call and by a call through a function pointer, also inside a caller's
// sum.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/surfacepostoperator.hpp"

namespace palace
{

namespace
{

std::uint64_t Bits(double a)
{
  std::uint64_t b;
  std::memcpy(&b, &a, sizeof(a));
  return b;
}

// The band evaluated unfused, every product rounded (volatile), out of line: the bits of
// every call that was not inlined before the fixed form.
[[gnu::noinline]] double UnfusedOutsideWeight(double distance, double radius,
                                              double smoothing)
{
  volatile double lower = radius * (1.0 - smoothing), upper = radius * (1.0 + smoothing);
  if (distance <= lower)
  {
    return 0.0;
  }
  if (distance >= upper)
  {
    return 1.0;
  }
  volatile double x = (distance - lower) / (upper - lower);
  volatile double x2 = x * x;
  volatile double t = 3.0 - 2.0 * x;  // 2 x is exact: one rounding, fused or not
  volatile double w = x2 * t;
  return w;
}

// The band in long double from the same inputs.
long double LongDoubleOutsideWeight(double distance, double radius, double smoothing)
{
  const long double r = radius, s = smoothing, d = distance;
  const long double lower = r * (1.0L - s), upper = r * (1.0L + s);
  if (d <= lower)
  {
    return 0.0L;
  }
  if (d >= upper)
  {
    return 1.0L;
  }
  const long double x = (d - lower) / (upper - lower);
  return x * x * (3.0L - 2.0L * x);
}

}  // namespace

TEST_CASE("EdgeDistanceOutsideWeightBandNearLongDouble", "[edgedistance][Serial]")
{
  // 10,000 points of the band where its ends and x are exact in double (radius a power of
  // 2, smoothing 2^-2 to 2^-4: distance - lower exact by Sterbenz, upper - lower a power of
  // 2): only the three roundings of x^2, 3 - 2 x and their product remain, a relative error
  // below 3 u, so at most 3 units in the last place from the rounded long-double value.
  std::uint64_t worst = 0;
  for (int k = 0; k < 10000; k++)
  {
    const double radius = std::ldexp(1.0, -20 + k % 7);
    const double smoothing = std::ldexp(1.0, -2 - k % 3);
    const double lower = radius * (1.0 - smoothing), upper = radius * (1.0 + smoothing);
    const double distance = lower + (upper - lower) * ((k / 21 + 0.5) / 477.0);
    const double weight = EdgeDistanceOutsideWeight(distance, radius, smoothing);
    const double reference =
        static_cast<double>(LongDoubleOutsideWeight(distance, radius, smoothing));
    REQUIRE(weight > 0.0);
    REQUIRE(weight < 1.0);
    const std::uint64_t a = Bits(weight), b = Bits(reference);
    worst = std::max(worst, a > b ? a - b : b - a);
  }
  CHECK(worst <= 3);
  // The step branch and the non-finite radius, untouched.
  CHECK(EdgeDistanceOutsideWeight(1.0, 1.0, 0.0) == 1.0);
  CHECK(EdgeDistanceOutsideWeight(std::nextafter(1.0, 0.0), 1.0, 0.0) == 0.0);
  CHECK(EdgeDistanceOutsideWeight(2.0, std::numeric_limits<double>::infinity(), 0.25) ==
        0.0);
}

TEST_CASE("EdgeDistanceOutsideWeightSameBitsAtEveryCall", "[edgedistance][Serial]")
{
  // Radii, smoothings and distances at random (the band and both sides of it).
  std::mt19937_64 rng(2026);
  auto Unit = [&rng]() { return static_cast<double>(rng() >> 11) * 0x1.0p-53; };
  double (*volatile weight)(double, double, double) = &EdgeDistanceOutsideWeight;
  std::vector<std::uint64_t> direct, pointer;
  std::size_t band = 0;
  for (int k = 0; k < 10000; k++)
  {
    const double radius = 1.0e-6 * (0.5 + 10.0 * Unit()), smoothing = 0.01 + 0.98 * Unit();
    const double far = radius * (1.5 + Unit());
    const double distance = radius * (1.0 + 1.1 * smoothing * (2.0 * Unit() - 1.0));
    const double w = EdgeDistanceOutsideWeight(distance, radius, smoothing);
    band += (w > 0.0 && w < 1.0) ? 1 : 0;
    CHECK(Bits(w) == Bits(UnfusedOutsideWeight(distance, radius, smoothing)));
    // Inside a caller's sums, as the post-processing writes them.
    direct.push_back(Bits(1.0 - EdgeDistanceOutsideWeight(distance, radius, smoothing)));
    pointer.push_back(Bits(1.0 - weight(distance, radius, smoothing)));
    direct.push_back(Bits(EdgeDistanceOutsideWeight(distance, radius, smoothing) -
                          EdgeDistanceOutsideWeight(distance, far, smoothing)));
    pointer.push_back(
        Bits(weight(distance, radius, smoothing) - weight(distance, far, smoothing)));
  }
  CHECK(band > 8000);
  CHECK(direct == pointer);
}

}  // namespace palace
