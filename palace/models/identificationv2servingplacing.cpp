// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2servingplacing.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include "models/identificationv2ownercells.hpp"

namespace palace::identv2
{

namespace
{

constexpr std::size_t K = kServedTypes;

}  // namespace

std::uint64_t PlacingHashBits(std::int64_t key)
{
  std::uint64_t z =
      static_cast<std::uint64_t>(key) * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

FieldPlacing PlaceByEnergy(std::span<const double> thin, std::span<const std::int64_t> key,
                           const std::array<double, kServedTypes> &near_edge,
                           const PlacingConstants &constants, bool below_count)
{
  const std::size_t n = key.size();
  const std::int64_t m = constants.m;
  std::vector<std::int64_t> sorted(key.begin(), key.end());
  std::sort(sorted.begin(), sorted.end());
  if (thin.size() != n * K || !(constants.eps > 0.0 && constants.eps < 1.0) || m < 1 ||
      std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end() ||
      !std::all_of(
          thin.begin(), thin.end(), [](double x) { return std::isfinite(x); }) ||
      !std::all_of(
          near_edge.begin(), near_edge.end(), [](double x) { return std::isfinite(x); }))
  {
    throw std::invalid_argument("placing by energy: the owners' energies are not three an "
                                "owner or not finite, two owners share a canonical key, or "
                                "a constant is outside its range");
  }
  FieldPlacing out;
  out.state.assign(n, Placed::kKept);
  out.p.assign(n, 1.0);
  out.kept = static_cast<std::int64_t>(n);
  if (!below_count && static_cast<std::int64_t>(n) < PlacingSmallCount(m))
  {
    out.all = true;
    return out;
  }
  std::array<double, K> owners_sum{}, bar{}, held{};
  std::vector<double> column(n), b(n, 0.0);
  for (std::size_t T = 0; T < K; T++)
  {
    for (std::size_t o = 0; o < n; o++)
    {
      column[o] = thin[o * K + T];
    }
    owners_sum[T] = owners::ExactSum(column);
    bar[T] = owners_sum[T] - constants.eps * near_edge[T];
  }
  for (std::size_t o = 0; o < n; o++)
  {
    for (std::size_t T = 0; T < K; T++)
    {
      b[o] += (owners_sum[T] > 0.0) ? thin[o * K + T] / owners_sum[T] : 0.0;
    }
  }
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y)
            { return (b[x] != b[y]) ? b[x] > b[y] : key[x] < key[y]; });
  std::size_t k = 0;  // the line: the first k of the order are kept
  const auto reached = [&]()
  { return held[0] >= bar[0] && held[1] >= bar[1] && held[2] >= bar[2]; };
  for (; k < n && !reached(); k++)
  {
    for (std::size_t T = 0; T < K; T++)
    {
      held[T] += thin[order[k] * K + T];
    }
  }
  out.kept = static_cast<std::int64_t>(k);
  if (k > 0)
  {
    out.line_last = static_cast<std::int64_t>(order[k - 1]),
    out.line_last_b = b[order[k - 1]];
  }
  if (k < n)
  {
    out.line_first = static_cast<std::int64_t>(order[k]), out.line_first_b = b[order[k]];
  }
  std::vector<double> rest;
  for (std::size_t j = k; j < n; j++)
  {
    rest.push_back(b[order[j]]);
  }
  const double rest_sum = owners::ExactSum(rest);
  const double scale = static_cast<double>(n - k) / static_cast<double>(m);
  std::array<std::vector<double>, K> lost;
  for (std::size_t j = k; j < n; j++)
  {
    const std::size_t o = order[j];
    const double p =
        std::min(1.0, std::max(0.25 / static_cast<double>(m),
                               scale * b[o] / (rest_sum > 0.0 ? rest_sum : 1.0)));
    // p >= 1 / 128 holds 53 bits above 2^-64: p 2^64 is a whole number, the test is exact
    const bool take =
        p >= 1.0 || PlacingHashBits(key[o]) < static_cast<std::uint64_t>(std::ldexp(p, 64));
    const double distance =
        std::ldexp(static_cast<double>(PlacingHashBits(key[o])), -64) - p;
    if (p < 1.0 &&
        (out.sample_closest < 0 || std::abs(distance) < std::abs(out.sample_distance)))
    {
      out.sample_closest = static_cast<std::int64_t>(o), out.sample_distance = distance;
    }
    out.p[o] = p;
    out.state[o] = take ? Placed::kSampled : Placed::kNot;
    out.sampled += take ? 1 : 0;
    for (std::size_t T = 0; T < K && !take; T++)
    {
      lost[T].push_back(thin[o * K + T]);
    }
  }
  for (std::size_t T = 0; T < K; T++)
  {
    out.thin_not_placed[T] = owners::ExactSum(lost[T]);
  }
  return out;
}

PlacingEstimate EstimateNotPlaced(const FieldPlacing &placing,
                                  std::span<const double> delta)
{
  if (delta.size() != placing.state.size() * K)
  {
    throw std::invalid_argument("placing by energy: the sampled owners' differences are "
                                "not three an owner");
  }
  PlacingEstimate out;
  for (std::size_t T = 0; T < K; T++)
  {
    std::vector<double> first, second;
    for (std::size_t o = 0; o < placing.state.size(); o++)
    {
      const double p = placing.p[o], d = delta[o * K + T];
      if (placing.state[o] == Placed::kSampled && p < 1.0)
      {
        first.push_back(d * (1.0 - p) / p);
        second.push_back(d * d * (1.0 - p) / (p * p));
      }
    }
    out.D[T] = owners::ExactSum(first);
    out.s[T] = std::sqrt(owners::ExactSum(second));
  }
  return out;
}

}  // namespace palace::identv2
