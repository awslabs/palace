// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_PASS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_PASS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <string>
#include <vector>
#include <mpi.h>
#include <nlohmann/json.hpp>
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingcells.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "models/identificationv2servingtotals.hpp"

namespace palace::identv2
{

// THE RUN'S PLACING from its response-correction block ("StoredModelPlacing"), the
// constants the product's (PlacingConstants).
PlacingSettings PlacingSettingsOf(const ResponseCorrection &request);

// THE KEY'S PASS OF A BATCH OF FIELDS (identificationv2servingplacing.hpp): after the
// solve, before any stored 3D model is placed, the surface cells already cut. The 3D owners
// are the plan's placements. Under kByEnergy with at least `count` of them: one raw record
// a placement (its owner's WHOLE region; placement i is label i) and their class table on
// the root, broadcast, one classifier; per field F the caller's key ledger (`ledger_of`:
// field F's whole density over that classifier), read on the root (PlacingKeyNumbersOf,
// PlaceByEnergy with the placements' canonical keys, the owner geometry's by their
// OwnerList rows) and released; then the booked table on the root, one flag a placement
// and part (field F's parts F field_parts to F field_parts + field_parts - 1), its union
// and the log lines: a field's decision and the batch's. Under kAll, with no placement, or
// with fewer than `count` (one line, the count): no table (every stored model placed).
// `on`: a table (some owner is not placed at a field), the same on every rank; the rest on
// the root. A defect on any rank is told on every rank. Collective.
using PlacingLedgerOf =
    std::function<owners::CellLedger(std::size_t F, const CellClassifier &classify)>;
struct BatchPlacing
{
  bool on = false;
  std::int64_t owners = 0, placed = 0;  // the 3D owners; the union placed by the batch
  std::vector<FieldPlacing> fields;     // one a field (empty: every stored model placed)
  std::vector<std::array<double, kServedTypes>> near_edge;        // N_T a field
  std::vector<std::vector<double>> entry_thin_not_placed;         // a field, an entry
  std::vector<std::vector<std::uint8_t>> entry_holds_not_placed;  // the same: one held
  std::vector<std::vector<double>> entry_near_edge;  // the same: N_e (a boxed entry: N_b)
  std::vector<std::uint8_t> every_entry_boxed;  // a field: no Type ranks (no unboxed entry)
  PlacingBooked booked;
};
BatchPlacing PlaceBatchByEnergy(MPI_Comm comm, const ServingRoute &route,
                                const ServingPlan &plan, const SurfaceCells &cells,
                                const PlacingSettings &settings, std::size_t fields,
                                std::size_t field_parts, double to_um,
                                const PlacingLedgerOf &ledger_of);

// THE ESTIMATE OF ONE FIELD (EstimateNotPlaced), on the root after its totals and rows:
// per Type and per target entry (a boxed entry: its box) D and s of what the owners not
// placed would have added to the corrected value, from the sampled owners' records at part
// `part` of `table` (its 3D record and, where its own station runs serve it, theirs:
// delta = RecordGainsOf's), beside the near-edge energy and the thin energy not placed.
// `acted`: some owner of the field is not placed (else nothing is printed or written).
struct FieldPlacingSummary
{
  bool acted = false;
  std::int64_t owners = 0, kept = 0, sampled = 0, not_placed = 0;
  std::array<double, kServedTypes> near_edge{}, thin_not_placed{};
  std::array<bool, kServedTypes> holds_not_placed{};
  std::array<PlacingEstimate, kServedTypes> type{};
  std::vector<double> entry_thin_not_placed;
  std::vector<std::uint8_t> entry_holds_not_placed;
  std::vector<PlacingEstimate> entry;
};
// F: the field (its records' part); `part`: the field's part in `table`.
FieldPlacingSummary PlacingSummaryOf(const BatchPlacing &placing, std::size_t F,
                                     const ServingRoute &route, const ServingPlan &plan,
                                     const CellClassTable &table, std::size_t part,
                                     const owners::CellLedger &ledger,
                                     std::span<const owners::TargetEntry> entries,
                                     std::span<const ServedRecord> records,
                                     const V2Rows &rows);
// The field's estimate line: per Type D +- kPlacingIntervalMultiple s, each a share of the
// Type's corrected total, or its other case (PlacingRowCaseOf); and the count of target
// rows not estimated by the sample (empty where the rule did not act).
std::string PlacingEstimateLine(const FieldPlacingSummary &summary, std::size_t F,
                                const std::array<double, kServedTypes> &corrected);
// THE ROW'S CASE (a Type's total, a target entry; the one decision the words, the log line
// and palace.json read): kNoneOnRow where no owner not placed holds the row's region
// (`holds_not_placed`: energy or area not 0 in the key's ledger, whatever its thin energy):
// its energy loses exactly 0; kEstimated where at least kPlacingCochranCount effective
// owners were drawn on the row (PlacingEffectiveSampled): an estimate, not a bound, which
// can miss where an owner not drawn carries a large share of the loss; kNotEstimated
// otherwise (no estimate; the thin energy not placed, exact, is no bound of the loss: that
// energy's correction).
enum class PlacingRowCase : std::uint8_t
{
  kNoneOnRow = 1,
  kEstimated = 2,
  kNotEstimated = 3
};
// Cochran's rule (Sampling Techniques, 1977: n > 25 G1^2, which keeps a 95 % normal
// interval's misses near 5 %), as PlacingRowCaseOf derives it for owners of equal
// corrections drawn at one p; with unequal corrections n counts only the drawn owners and
// does not meet the rule.
inline constexpr double kPlacingCochranCount = 25.0;
PlacingRowCase PlacingRowCaseOf(const PlacingEstimate &estimate, bool holds_not_placed);
// n = (D / s)^2, the effective number of sampled owners on the row (Kish's: k (1 - p) for k
// equal terms drawn at p); 0 where s = 0.
double PlacingEffectiveSampled(const PlacingEstimate &estimate);
// A row's information sentence (surface-participation.csv) where the rule acted, by its
// case: none on the row; the estimate of what the owners not placed would have added to the
// row's corrected energy `value` (J), D +- kPlacingIntervalMultiple s as shares of it (in J
// where it is 0); or not estimated, with n (rounded down to one decimal) and the thin
// energy not placed `thin` as a share of the row's energy and of its near-edge energy
// (estimate.near_edge; left out where it is 0). The row's participation over the
// energy-consistent total also moves by that total's own share, which no sentence
// estimates.
std::string PlacingRowInformation(const PlacingEstimate &estimate, double thin,
                                  bool holds_not_placed, double value);
// THE FIELD'S BLOCK in palace.json (V2Serving's field or source "Placing"; J): Owners3D,
// Kept, Sampled, NotPlaced; per Type NearEdge, ThinNotPlaced, Estimate, Spread (s); per
// target entry its index ("Entry", Palace's), ThinNotPlaced, Estimate, Spread; for each
// row EstimatedBySample and ThinNotPlacedShare (of the Type's `corrected` total, of the
// entry's corrected value in `rows`; null where it is 0); EstimatedBySample, Estimate and
// Spread by the row's case: kEstimated true, D, s; kNoneOnRow false, 0, 0 (exact);
// kNotEstimated false, null, null (no pair to read as an interval). No number of the batch
// (the union placed is on the batch's log line alone).
nlohmann::json PlacingJson(const FieldPlacingSummary &summary,
                           std::span<const owners::TargetEntry> entries,
                           const std::array<double, kServedTypes> &corrected,
                           const V2Rows &rows);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_PLACING_PASS_HPP
