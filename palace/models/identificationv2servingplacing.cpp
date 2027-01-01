// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2servingplacing.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace palace::identv2
{

namespace
{

constexpr std::size_t K = kServedTypes;

std::uint64_t SplitMix64(std::uint64_t z)
{
  z += 0x9E3779B97F4A7C15ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

bool AllFinite(std::span<const double> values)
{
  return std::all_of(values.begin(), values.end(),
                     [](double x) { return std::isfinite(x); });
}

// The energies the key, the lines and the sample rank by, each at least 0: a ledger's
// signed sums can leave a region a negative energy at the rounding level; it ranks as 0.
std::vector<double> RankedEnergies(std::span<const double> thin)
{
  std::vector<double> out(thin.begin(), thin.end());
  for (double &x : out)
  {
    x = std::max(x, 0.0);
  }
  return out;
}

// The owners `order` (sorted) keeps: the shortest leading list after which the owners left
// hold at most bar[c] of each column c (owner o's column c at thin[o * columns + c]). The
// sums of the owners left run from the end of the order, so each is monotone in the list.
std::size_t LineLength(std::span<const std::size_t> order, std::span<const double> thin,
                       std::size_t columns, std::span<const double> bar)
{
  std::vector<double> left(columns, 0.0);
  for (std::size_t j = order.size(); j-- > 0;)
  {
    for (std::size_t c = 0; c < columns; c++)
    {
      left[c] += thin[order[j] * columns + c];
      if (left[c] > bar[c])
      {
        return j + 1;
      }
    }
  }
  return 0;
}

// A column's own line (a box's or a target entry's): its owners holding its region by their
// ranked energy descending, ties by the canonical key; every one of them when they are
// fewer than `count` (0: no count). Sets keep[o] = 1 for the owners it keeps.
void ColumnLine(const PlacingColumn &column, std::span<const owners::OwnerKey> keys,
                double eps, std::int64_t count, std::vector<std::uint8_t> &keep)
{
  const std::vector<double> thin = RankedEnergies(column.thin);
  std::vector<std::size_t> order;
  for (std::size_t o = 0; o < thin.size(); o++)
  {
    if (column.holds[o] != 0)
    {
      order.push_back(o);
    }
  }
  std::size_t k = order.size();
  if (static_cast<std::int64_t>(order.size()) >= count)
  {
    std::sort(order.begin(), order.end(),
              [&](std::size_t x, std::size_t y)
              {
                return (thin[x] != thin[y]) ? thin[x] > thin[y]
                                            : owners::KeyLess(keys[x], keys[y]);
              });
    const double bar = eps * column.near_edge;
    k = LineLength(order, thin, 1, std::span<const double>(&bar, 1));
  }
  for (std::size_t j = 0; j < k; j++)
  {
    keep[order[j]] = 1;
  }
}

// THE KEPT SET'S SECOND STEP: each unboxed target entry's own line (ColumnLine at eps of
// the entry's own near-edge energy; no count of owners), one an owner: 1 where a line keeps
// the owner.
std::vector<std::uint8_t> TargetEntriesLines(std::span<const PlacingColumn> targets,
                                             std::span<const owners::OwnerKey> keys,
                                             double eps)
{
  std::vector<std::uint8_t> keep(keys.size(), 0);
  for (const PlacingColumn &target : targets)
  {
    ColumnLine(target, keys, eps, 0, keep);
  }
  return keep;
}

}  // namespace

std::uint64_t PlacingHash(const owners::OwnerKey &key)
{
  std::uint64_t h = SplitMix64(static_cast<std::uint64_t>(key.tier));
  const auto mix = [&h](const auto &values)
  {
    for (double x : values)
    {
      h = SplitMix64(h ^ std::bit_cast<std::uint64_t>(x));
    }
  };
  mix(key.p_min), mix(key.direction), mix(key.metal_side);
  mix(std::array<double, 1>{key.length});
  return h;
}

FieldPlacing PlaceByEnergy(std::span<const owners::OwnerKey> keys,
                           const PlacingTypes &types, std::span<const PlacingColumn> boxes,
                           std::span<const PlacingColumn> targets,
                           const PlacingConstants &constants)
{
  const std::size_t n = keys.size();
  std::vector<std::size_t> by_key(n);
  std::iota(by_key.begin(), by_key.end(), std::size_t(0));
  std::sort(by_key.begin(), by_key.end(), [&](std::size_t x, std::size_t y)
            { return owners::KeyLess(keys[x], keys[y]); });
  bool valid = types.thin.size() == n * K && types.holds.size() == n * K &&
               AllFinite(types.thin) && constants.eps > 0.0 && constants.eps < 1.0 &&
               constants.m >= 1 && constants.m <= 1024 && constants.count >= 0;
  for (std::size_t j = 1; j < n && valid; j++)
  {
    valid = owners::KeyLess(keys[by_key[j - 1]], keys[by_key[j]]);
  }
  for (const auto *columns : {&boxes, &targets})
  {
    for (const PlacingColumn &column : *columns)
    {
      valid = valid && column.thin.size() == n && column.holds.size() == n &&
              AllFinite(column.thin) && std::isfinite(column.near_edge);
    }
  }
  if (!valid)
  {
    throw std::invalid_argument(
        "placing the stored 3D models: the owners' thin energies do not agree with the "
        "owners in number or are not finite, a near-edge energy is not finite, two "
        "owners share a canonical key, or a constant is outside its range");
  }
  const std::vector<double> ranked = RankedEnergies(types.thin);
  FieldPlacing out;
  out.state.assign(n, Placed::kKept);
  out.p.assign(n, 1.0);
  out.kept = static_cast<std::int64_t>(n);
  out.box_thin_not_placed.assign(boxes.size(), 0.0);
  // THE KEY B (a Type whose owners hold none adds 0) and whether it can rank.
  std::array<double, K> owners_sum{}, bar{};
  std::vector<double> column(n), b(n, 0.0);
  bool can_rank = true;
  for (std::size_t T = 0; T < K; T++)
  {
    bar[T] = std::numeric_limits<double>::infinity();
    if (!types.ranked[T])
    {
      continue;
    }
    can_rank = can_rank && std::isfinite(types.near_edge[T]) && types.near_edge[T] > 0.0;
    for (std::size_t o = 0; o < n; o++)
    {
      column[o] = ranked[o * K + T];
    }
    owners_sum[T] = owners::ExactSum(column);
    bar[T] = constants.eps * types.near_edge[T];
    for (std::size_t o = 0; o < n && owners_sum[T] > 0.0; o++)
    {
      b[o] += column[o] / owners_sum[T];
    }
  }
  can_rank = can_rank && std::any_of(b.begin(), b.end(), [](double x) { return x > 0.0; });
  if (static_cast<std::int64_t>(n) < constants.count || !can_rank)
  {
    out.whole = (static_cast<std::int64_t>(n) < constants.count) ? PlacedWhole::kBelowCount
                                                                 : PlacedWhole::kCannotRank;
    return out;
  }
  // THE KEPT SET in two steps: (1) the Types' line (by B), then each box's own; (2) each
  // target entry's own line (TargetEntriesLines). An owner is kept when a line keeps it.
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y)
            { return (b[x] != b[y]) ? b[x] > b[y] : owners::KeyLess(keys[x], keys[y]); });
  const std::size_t k = LineLength(order, ranked, K, bar);
  out.line_last_key = (k > 0) ? b[order[k - 1]] : 0.0;
  out.line_first_key = (k < n) ? b[order[k]] : 0.0;
  std::vector<std::uint8_t> keep(n, 0);
  for (std::size_t j = 0; j < k; j++)
  {
    keep[order[j]] = 1;
  }
  for (const PlacingColumn &box : boxes)
  {
    ColumnLine(box, keys, constants.eps, constants.count, keep);
  }
  std::vector<std::uint8_t> by_entries = TargetEntriesLines(targets, keys, constants.eps);
  // THE SAMPLE of the owners not kept: each owner's draw is its own (its hash, its p), p
  // formed over the owners step (1) leaves, so that step (2) only adds kept owners.
  std::vector<double> rest;
  for (std::size_t o = 0; o < n; o++)
  {
    if (!keep[o])
    {
      rest.push_back(b[o]);
    }
  }
  const double rest_sum = owners::ExactSum(rest);
  const double scale = static_cast<double>(rest.size()) / static_cast<double>(constants.m);
  const double p_floor = 1.0 / (kPlacingFloorDivisor * static_cast<double>(constants.m));
  for (std::size_t o = 0; o < n; o++)
  {
    if (keep[o] || by_entries[o])
    {
      out.target_beyond_types += (!keep[o]) ? 1 : 0;
      continue;
    }
    const double p =
        std::min(1.0, std::max(p_floor, (rest_sum > 0.0) ? scale * b[o] / rest_sum : 0.0));
    // p >= 2^-12: p 2^64 is a whole number below 2^64, so the test u < p is exact.
    const std::uint64_t u = PlacingHash(keys[o]);
    const bool take = p >= 1.0 || u < static_cast<std::uint64_t>(std::ldexp(p, 64));
    if (p < 1.0)
    {
      out.sample_margin = std::min(out.sample_margin,
                                   std::abs(std::ldexp(static_cast<double>(u), -64) - p));
    }
    out.p[o] = p;
    out.state[o] = take ? Placed::kSampled : Placed::kNot;
    (take ? out.sampled : out.not_placed)++;
  }
  out.kept = static_cast<std::int64_t>(n) - out.sampled - out.not_placed;
  if (!targets.empty())
  {
    out.target_kept = std::move(by_entries);
  }
  // THE THIN ENERGY NOT PLACED, a Type and a box, and whether an owner not placed holds the
  // Type's region.
  for (std::size_t T = 0; T < K; T++)
  {
    column.clear();
    for (std::size_t o = 0; o < n; o++)
    {
      if (out.state[o] == Placed::kNot)
      {
        column.push_back(types.thin[o * K + T]);
        out.holds_not_placed[T] = out.holds_not_placed[T] || types.holds[o * K + T] != 0;
      }
    }
    out.thin_not_placed[T] = owners::ExactSum(column);
  }
  for (std::size_t i = 0; i < boxes.size(); i++)
  {
    column.clear();
    for (std::size_t o = 0; o < n; o++)
    {
      if (out.state[o] == Placed::kNot)
      {
        column.push_back(boxes[i].thin[o]);
      }
    }
    out.box_thin_not_placed[i] = owners::ExactSum(column);
  }
  return out;
}

std::vector<PlacingEstimate> EstimateNotPlaced(const FieldPlacing &placing,
                                               std::span<const double> delta,
                                               std::size_t columns)
{
  const std::size_t n = placing.state.size();
  if (delta.size() != n * columns || placing.p.size() != n)
  {
    throw std::invalid_argument("placing the stored 3D models: the sampled owners' "
                                "differences do not agree with the owners and the totals");
  }
  std::vector<PlacingEstimate> out(columns);
  std::vector<double> terms, squares;
  for (std::size_t c = 0; c < columns; c++)
  {
    terms.clear(), squares.clear();
    for (std::size_t o = 0; o < n; o++)
    {
      const double p = placing.p[o];
      if (placing.state[o] != Placed::kSampled || p >= 1.0)
      {
        continue;
      }
      const double d = delta[o * columns + c];
      terms.push_back(d * (1.0 - p) / p);
      squares.push_back(d * d * (1.0 - p) / (p * p));
    }
    out[c].D = owners::ExactSum(terms);
    out[c].s = std::sqrt(owners::ExactSum(squares));
  }
  return out;
}

}  // namespace palace::identv2
