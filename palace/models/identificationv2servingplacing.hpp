// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_HPP

#include <array>
#include <cstdint>
#include <span>
#include <vector>
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2serving.hpp"

namespace palace::identv2
{

//
// PLACING THE STORED 3D MODELS BY THE SOLVED FIELD: after the solve and before any stored
// model is placed, the root decides for ONE field which owners that the plan gives a stored
// model (the 3D owners) are placed, from their thin energies (each owner's whole region,
// read from a ledger of the field). Pure functions of the field's numbers: no rank, no
// order of arrival and no batch enter them (the same sets for a field whatever fields share
// its batch; the same sets for any order of the owners).
//
// THE TOTALS. A Type T (its unboxed target entries; a Type with none is not ranked): N_T(o)
// the thin energy of T in owner o's region, N_T the Type's whole near-edge energy of the
// field. A box b (a boxed target entry): N_b(o) and its own near-edge energy N_b.
// The key, the lines and the sample rank an owner by max(0, N(o)): a ledger's signed sums
// can leave a region a negative energy at the rounding level; it ranks as 0, stops nothing.
// THE KEY of an owner: B(o) = the sum over the ranked Types of N_T(o) / SUM_o' N_T(o') (a
// Type whose owners hold none adds 0).
// THE LINE of the Types: the owners by B descending (ties: the canonical key ascending,
// owners::KeyLess); the shortest leading list after which the owners left hold at most eps
// N_T of EVERY ranked Type. THE LINE of a box: the owners by N_b(o) descending (the same
// ties), the shortest leading list after which those left hold at most eps N_b; a box whose
// owners holding its region (thin energy 0 or not) are fewer than `count` keeps all of
// them. THE LINE of a target entry (an unboxed entry e: a designer's row): the owners
// holding e's region by N_e(o) descending (the same ties), the shortest leading list after
// which those left hold at most eps N_e, N_e the entry's own near-edge energy; no count. An
// owner is KEPT when a line keeps it: the owners not kept hold at most eps of each Type's,
// each box's and each target entry's near-edge energy (thin energy: what the full route
// would have served of them is not bounded by it).
// THE SAMPLE: of the n owners the Types' and the boxes' lines leave, owner o is SAMPLED
// when PlacingHash(its key) / 2^64 < p(o) = min(1, max(1 / (kPlacingFloorDivisor m),
// (n / m) B(o) / the sum of B over those n owners)), unless an entry's line keeps it: about
// n / m owners, the larger first. Every owner keeps p > 0, so that the estimate below stays
// unbiased where the thin energy is near 0 but the served one is not. KEPT and SAMPLED
// owners are BOOKED (placed); the others are NOT PLACED.
// EVERY OWNER IS KEPT (no line, no sample) when the field has fewer than `count` 3D owners,
// or when the key cannot rank: a ranked Type whose N_T is not finite and positive, or B = 0
// for every owner.
//
// The constants, each with its basis (the run passes the defaults; unit fixtures may pass
// others): eps, the share of each total and of each target entry's near-edge energy the
// owners not kept may hold (chosen; its consequence measured: at most a few 1e-5 of a
// corrected total lost on a full chip); m,
// the expected owners not kept a sampled owner stands for (measured: 16 to 64 hold every
// total inside its interval); count = 128 m (measured on subsets of a chip: the totals
// inside 3 s rose from 83 % at 510 3D owners to 98 % at 4,098; it is no floor of the
// sample, whose expected size is about the owners the line leaves out over m); the floor
// divisor (its role derived above; its value measured insensitive from 2 to 8).
inline constexpr double kPlacingFloorDivisor = 4.0;
struct PlacingConstants
{
  double eps = 1.0e-4;
  std::int64_t m = 32;
  std::int64_t count = 4096;  // 128 m
};

// WHERE THE STORED 3D MODELS ARE PLACED (the configuration's "StoredModelPlacing"): by the
// run's own solved field (kByEnergy: this file's rule) or every one (kAll: the serving
// without the rule). A run's setting is PlacingSettingsOf its configuration, whose default
// is ResponseCorrection's kStoredModelPlacingDefault; PlacingSettings{} itself (code that
// reads no configuration) places every one.
enum class StoredModelPlacing : std::uint8_t
{
  kByEnergy = 0,
  kAll = 1
};
struct PlacingSettings
{
  StoredModelPlacing mode = StoredModelPlacing::kAll;
  PlacingConstants constants;
};

// THE SAMPLE'S HASH: splitmix64 chained over the canonical key's words (the tier, then the
// binary64 bits of P_min, the direction, the metal side and the length): h = 0; for each
// word w, h = SplitMix64(h ^ w), SplitMix64(z) the published finaliser of z +
// 0x9E3779B97F4A7C15. Free of numbering and partition, like the key.
std::uint64_t PlacingHash(const owners::OwnerKey &key);

// THE TYPES' NUMBERS of one field: `thin` kServedTypes an owner (owner o's Type T at o *
// kServedTypes + T); `holds` the same: whether o's region holds T's target region (energy
// or area not 0: HoldsTargetRegion), the test of an owner left out of a row, never its thin
// energy alone (a region of thin energy 0 can still be served); `near_edge` a Type;
// `ranked` a Type with an unboxed target entry.
struct PlacingTypes
{
  std::vector<double> thin;
  std::vector<std::uint8_t> holds;
  std::array<double, kServedTypes> near_edge{};
  std::array<bool, kServedTypes> ranked{};
};
// A BOX'S (or a target entry's) numbers: one thin energy an owner, whether the owner's
// region holds the column's (as `holds` above) and its near-edge energy.
struct PlacingColumn
{
  std::vector<double> thin;
  std::vector<std::uint8_t> holds;
  double near_edge = 0.0;
};

enum class Placed : std::uint8_t
{
  kNot = 0,
  kKept = 1,
  kSampled = 2
};
// Why every owner is kept (kNo: the rule acted).
enum class PlacedWhole : std::uint8_t
{
  kNo = 0,
  kBelowCount = 1,
  kCannotRank = 2
};

// The word of a 3D owner's record at a field where its stored model is not placed: the
// record is raw (its whole region's thin energy kept), counted under this word.
inline constexpr const char *kNotPlacedWord = "NOT-PLACED-LOW-ENERGY";

// THE DECISION for one field. `state` and `p` one an owner (p = 1 for a kept owner);
// `line_last_key` and `line_first_key` the key B of the Types' line's last kept owner and
// of its first owner left (0 where there is none): the line's margin; `sample_margin` the
// smallest |u - p| over the owners with p < 1 (1 where there is none): the sample's nearest
// decision; the thin energy of the owners not placed a Type and a box, and whether one of
// them holds the Type's region (`holds_not_placed`); `target_kept` (one
// an owner; empty without target columns) whether a target entry's own line keeps the
// owner, and `target_beyond_types` the owners those lines keep that neither the Types' line
// nor a box's keeps.
struct FieldPlacing
{
  PlacedWhole whole = PlacedWhole::kNo;
  std::vector<Placed> state;
  std::vector<double> p;
  std::int64_t kept = 0, sampled = 0, not_placed = 0, target_beyond_types = 0;
  double line_last_key = 0.0, line_first_key = 0.0, sample_margin = 1.0;
  std::array<double, kServedTypes> thin_not_placed{};
  std::array<bool, kServedTypes> holds_not_placed{};
  std::vector<double> box_thin_not_placed;
  std::vector<std::uint8_t> target_kept;
};

// `keys` one an owner (distinct); `types.thin` kServedTypes an owner; every column one
// thin energy an owner. std::invalid_argument: sizes that do not agree, a thin energy that
// is not finite, a near-edge energy of a box or a target that is not finite, two equal
// keys, eps outside (0, 1), m outside [1, 1024] (p 2^64 stays a whole number) or count < 0.
FieldPlacing PlaceByEnergy(std::span<const owners::OwnerKey> keys,
                           const PlacingTypes &types, std::span<const PlacingColumn> boxes,
                           std::span<const PlacingColumn> targets,
                           const PlacingConstants &constants);

// THE ESTIMATE of what the owners not placed would have added to a total (a Type's, a
// box's or a target row's corrected value): D = the sum over the sampled owners of delta
// (1 - p) / p and its spread s, s^2 = the sum of delta^2 (1 - p) / p^2 (Horvitz-Thompson
// under Poisson sampling: D is unbiased and s^2 is an unbiased estimate of its variance).
// `delta`: `columns` an owner (owner o's column c at o * columns + c), what the full route
// books for the owner into the total minus the owner's thin energy in it; read for the
// sampled owners only. The run prints D +- kPlacingIntervalMultiple s only where at least
// kPlacingCochranCount effective owners were drawn on the row (PlacingRowCaseOf): an
// estimate, not a bound, which can miss where an owner not drawn carries a large share of
// the loss.
// Were s the true spread, Chebyshev's inequality would put the missing part within 5 of
// them of D with a probability of at least 1 - 1/25 = 96 % whatever the owners' terms; s is
// estimated from the same sampled owners, so the interval's reliability is measured, not
// proved (every total inside it on two full chips; 87 to 98 % on small test windows over
// 1,000 redrawn samples; weaker on few sampled owners, whose expected number is about the
// owners left out over m, not floored by `count`; one sampled term at p makes D +- 5 s
// about [-4 D, 6 D] whatever the row lost: hence the gate).
inline constexpr double kPlacingIntervalMultiple = 5.0;
// `near_edge`: the row's own near-edge energy (J; the Type's N_T, the entry's N_e, the
// box's N_b), which the row's statement reads its thin energy not placed against;
// EstimateNotPlaced leaves it 0, PlacingSummaryOf sets it.
struct PlacingEstimate
{
  double D = 0.0, s = 0.0, near_edge = 0.0;
};
std::vector<PlacingEstimate> EstimateNotPlaced(const FieldPlacing &placing,
                                               std::span<const double> delta,
                                               std::size_t columns);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_HPP
