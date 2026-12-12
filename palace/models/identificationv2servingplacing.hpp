// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_HPP

#include <array>
#include <cstdint>
#include <span>
#include <vector>
#include "models/identificationv2serving.hpp"

namespace palace::identv2
{

// PLACING BY ENERGY (a PROTOTYPE of the value-changing form "a stored 3D model is placed
// only where the solved field says it matters"): the root's decision for ONE field, from
// numbers a ledger formed before any placement gives. Pure functions: no rank, no order of
// arrival, no batch in them: the same sets for a field whatever fields share its batch.
//
// THE KEY of an owner: B = the sum over the Types of its thin energy over the Type's thin
// energy of all the owners (a Type whose owners hold none adds 0). THE LINE: the owners by
// B descending (ties: the canonical key ascending); the shortest leading list after which
// the owners left hold, for every Type, at most eps times the Type's WHOLE near-edge energy
// of the field: these are KEPT. THE SAMPLE: an owner not kept is SAMPLED when the hash u of
// its canonical key (PlacingHash, in [0, 1)) lies below p = min(1, max(1 / (4 m), (n / m)
// B / the sum of B over the owners not kept)), n the owners not kept: the larger owners
// below the line are taken first, an expected n / m in all (the floor adds at most n / (4
// m)). Kept and sampled owners are placed and booked; the others are not placed (raw).
// FEWER OWNERS THAN 128 m: every owner is kept (`all`), unless `below_count` forces the
// rule (the prototype's mechanics on small cases).
struct PlacingConstants
{
  double eps = 1.0e-4;
  std::int64_t m = 32;
};

// THE PROTOTYPE'S KEY (ruling CP-R21; never product code: the product form has no key):
// the block's "IdentificationV2Placing", carried in ServingRunSettings::placing. All:
// every placement (today's bytes). ByEnergy: the rule above. ByEnergyForced: the rule
// below the owner count and with boxed entries too (the twins' mechanics). ByEnergyRuns,
// ByEnergyRunsForced: an owner not booked at a field takes its own station runs there
// (the product's order of serving; cause kSectionConductors, its 3D record under the word
// below) instead of staying raw.
inline constexpr int kPlacingAll = 0, kPlacingByEnergy = 1, kPlacingByEnergyForced = 2,
                     kPlacingByEnergyRuns = 3, kPlacingByEnergyRunsForced = 4;
inline constexpr std::array<const char *, 5> kPlacingNames = {
    "All", "ByEnergy", "ByEnergyForced", "ByEnergyRuns", "ByEnergyRunsForced"};
// The count below which every owner is placed: the sample then holds too few owners that
// a stored model serves for its spread to mean anything (about 30 from 128 m owners on).
inline constexpr std::int64_t PlacingSmallCount(std::int64_t m)
{
  return 128 * m;
}
// The word of a 3D owner's record at a field part where it is not booked.
inline constexpr const char *kNotPlacedWord = "NOT-PLACED-LOW-ENERGY";

// WHAT ServeEnergies READS OF A BATCH'S PLACING. `booked` (the root's; empty: every
// placement at every part): per plan placement i and field part f (at i * parts + f)
// whether the owner is booked there; a placement booked nowhere is not placed. `runs`:
// the form ByEnergyRuns. `block` (every rank's; filled by ServeEnergies before the stored
// models are served): the same flags of this rank's placements, in its block's order.
struct PlacingBooked
{
  std::vector<std::uint8_t> booked;
  bool runs = false;
  std::vector<std::uint8_t> block;
};

enum class Placed : std::uint8_t
{
  kNot = 0,
  kKept = 1,
  kSampled = 2
};

struct FieldPlacing
{
  bool all = false;           // fewer owners than the count: every owner kept
  std::vector<Placed> state;  // one an owner
  std::vector<double> p;      // one an owner: 1 for a kept owner, else the sample's
  std::int64_t kept = 0, sampled = 0;
  std::array<double, kServedTypes> thin_not_placed{};  // a Type's thin energy not placed
  // THE MARGINS (what can move between two partitions of one mesh, whose fields differ at
  // the solver's level): the line's last kept owner and first owner not kept with their
  // keys B (-1: none), and the owner not kept whose hash u lies closest to its p with
  // u - p (-1: none, or every p is 1).
  std::int64_t line_last = -1, line_first = -1, sample_closest = -1;
  double line_last_b = 0.0, line_first_b = 0.0, sample_distance = 0.0;
};

// u of a canonical key: splitmix64 of it over 2^64 (the same on every rank count).
std::uint64_t PlacingHashBits(std::int64_t key);

// `thin`: the owners' whole-region thin energies, kServedTypes an owner (owner o's at o *
// kServedTypes); `key`: their canonical keys (distinct); `near_edge`: the field's whole
// near-edge energy a Type. std::invalid_argument for sizes that do not agree, a negative
// or non-finite energy, two equal keys, eps outside (0, 1) or m < 1.
FieldPlacing PlaceByEnergy(std::span<const double> thin, std::span<const std::int64_t> key,
                           const std::array<double, kServedTypes> &near_edge,
                           const PlacingConstants &constants, bool below_count);

// THE ESTIMATE of what the owners not placed would have added to a Type's corrected total:
// D = the sum over the sampled owners of delta (1 - p) / p, with its spread s (s^2 = the
// sum of delta^2 (1 - p) / p^2); `delta`: kServedTypes an owner: what the full route
// booked for the owner's region minus its thin energy there (read for sampled owners
// only). The run prints D +- 5 s.
struct PlacingEstimate
{
  std::array<double, kServedTypes> D{}, s{};
};
PlacingEstimate EstimateNotPlaced(const FieldPlacing &placing,
                                  std::span<const double> delta);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_HPP
