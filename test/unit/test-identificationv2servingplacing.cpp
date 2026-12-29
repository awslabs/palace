// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

bool Near(double got, double want)
{
  return std::abs(got - want) <= 1.0e-12 * std::abs(want);
}

}  // namespace

// The known answer is the offline reading's form (lane cost-proto-s, tools/v3_offline.py's
// E1; tools/v3_unit_vector.py prints it) on a table both sides make with exact arithmetic
// alone: 300 owners, energies over 40 binary decades, eps 1e-2, m 4, the count forced.
TEST_CASE("IdentificationV2 serving PLACING BY ENERGY (prototype): the line, the sample by "
          "size and the estimate by known answer; no order of the owners in the sets",
          "[identificationv2][Serial]")
{
  const std::size_t n = 300;
  std::vector<double> thin(3 * n), delta(3 * n), column(n);
  std::vector<std::int64_t> key(n);
  for (std::size_t o = 0; o < n; o++)
  {
    key[o] = static_cast<std::int64_t>(5 * o + 11);
    const int down =
        static_cast<int>(PlacingHashBits(static_cast<std::int64_t>(7777 + o)) % 40);
    for (std::size_t t = 0; t < 3; t++)
    {
      const auto bits = PlacingHashBits(static_cast<std::int64_t>(1000 + 3 * o + t));
      thin[3 * o + t] = std::ldexp(static_cast<double>(bits >> 11), -53 - down);
      delta[3 * o + t] = thin[3 * o + t] * static_cast<double>(1 + t);
    }
  }
  std::array<double, kServedTypes> near{};
  for (std::size_t t = 0; t < 3; t++)
  {
    for (std::size_t o = 0; o < n; o++)
    {
      column[o] = thin[3 * o + t];
    }
    near[t] = 2.0 * owners::ExactSum(column);
  }
  CHECK(PlacingHashBits(0) == 0x6DB6CA64564DAEAAULL);
  CHECK(PlacingHashBits(1) == 0x5CC60547776902BAULL);
  CHECK(PlacingHashBits(12345) == 0xCA58F1DF0376E169ULL);
  const PlacingConstants constants{1.0e-2, 4};
  const FieldPlacing every = PlaceByEnergy(thin, key, near, constants, false);
  CHECK((every.all && every.kept == 300 && every.sampled == 0));  // 300 < 128 m
  const FieldPlacing got = PlaceByEnergy(thin, key, near, constants, true);
  std::int64_t kept_sum = 0, sampled_sum = 0, certain = 0;
  for (std::size_t o = 0; o < n; o++)
  {
    kept_sum += (got.state[o] == Placed::kKept) ? static_cast<std::int64_t>(o) : 0;
    sampled_sum += (got.state[o] == Placed::kSampled) ? static_cast<std::int64_t>(o) : 0;
    certain += (got.state[o] == Placed::kSampled && got.p[o] >= 1.0) ? 1 : 0;
  }
  CHECK((!got.all && got.kept == 42 && kept_sum == 6115));
  CHECK((got.sampled == 46 && sampled_sum == 7151 && certain == 17));
  CHECK(Near(got.thin_not_placed[0], 0.015521940608469627));
  CHECK(Near(got.thin_not_placed[1], 0.016002603679867881));
  CHECK(Near(got.thin_not_placed[2], 0.012122405716608669));
  const PlacingEstimate estimate = EstimateNotPlaced(got, delta);
  CHECK(Near(estimate.D[0], 0.013030334069722779));
  CHECK(Near(estimate.D[1], 0.030875930703681841));
  CHECK(Near(estimate.D[2], 0.054913978969320168));
  CHECK(Near(estimate.s[0], 0.0056197932359865234));
  CHECK(Near(estimate.s[1], 0.012293090027991473));
  CHECK(Near(estimate.s[2], 0.021880179220494508));
  // The owners in the reverse order: the same state and p for every canonical key.
  std::vector<double> thin_back(3 * n);
  std::vector<std::int64_t> key_back(n);
  for (std::size_t o = 0; o < n; o++)
  {
    key_back[n - 1 - o] = key[o];
    for (std::size_t t = 0; t < 3; t++)
    {
      thin_back[3 * (n - 1 - o) + t] = thin[3 * o + t];
    }
  }
  const FieldPlacing back = PlaceByEnergy(thin_back, key_back, near, constants, true);
  bool same = back.kept == got.kept && back.sampled == got.sampled;
  for (std::size_t o = 0; o < n; o++)
  {
    same = same && back.state[n - 1 - o] == got.state[o] && back.p[n - 1 - o] == got.p[o];
  }
  CHECK(same);
  // Refused inputs: two owners with one key; an energy that is not finite.
  key_back[1] = key_back[0];
  CHECK_THROWS_AS(PlaceByEnergy(thin_back, key_back, near, constants, true),
                  std::invalid_argument);
  thin[7] = std::nan("");
  CHECK_THROWS_AS(PlaceByEnergy(thin, key, near, constants, true), std::invalid_argument);
  CHECK_THROWS_AS(EstimateNotPlaced(got, std::vector<double>(5)), std::invalid_argument);
}

// PROTOTYPE, log only: the stage lines' heap words (eight numbers; the heap's own above
// zero on glibc, the largest rank's no more than the sum) and a list's bytes by the
// heap's count: 64 MB made and held inside a scope are told as at least their bytes and
// at most 1 MB more on the rank with the most, and by every rank in the sum.
TEST_CASE("IdentificationV2 serving the heap's two numbers and a list's bytes (prototype, "
          "log only)",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  const std::string words = ServingMemoryWords(comm);
  CAPTURE(words);
  std::array<double, 8> v{};
  REQUIRE(std::sscanf(words.c_str(),
                      "over the ranks: current %lf GB at most, %lf GB in all; high water "
                      "%lf GB at most, %lf GB in all; the heap in use %lf GB at most, %lf "
                      "GB in all; the heap free %lf GB at most, %lf GB in all",
                      &v[0], &v[1], &v[2], &v[3], &v[4], &v[5], &v[6], &v[7]) == 8);
  CHECK(v[4] <= v[5]);
  CHECK(v[6] <= v[7]);
  ServingPartsWords(comm);  // the parts' list emptied
  const std::size_t count = std::size_t{8} << 20;
  std::vector<double> held;
  {
    const ServingBytesScope scope("a held list");
    held.assign(count, 1.0);
  }
  const std::string parts = ServingPartsWords(comm);
  CAPTURE(parts);
  double most = -1.0, all = -1.0;
  REQUIRE(std::sscanf(parts.c_str(),
                      "a held list bytes (count) %lf on the rank with the most, %lf in all",
                      &most, &all) == 2);
#if defined(__GLIBC__)
  const double bytes = 8.0 * static_cast<double>(count);
  CHECK(v[4] > 0.0);
  CHECK(most >= bytes);
  CHECK(most <= bytes + 1048576.0);
  CHECK(all >= bytes * Mpi::Size(comm));
#else
  CHECK(most == 0.0);
  CHECK(all == 0.0);
#endif
  CHECK(held.size() == count);
}

}  // namespace palace::identv2
