// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2servingplacingpass.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <fmt/format.h>
#include "models/identificationv2elementimage.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// THE KEY'S RECORDS (one raw record a placement, its owner's whole region) and the
// placements' canonical keys, on the root. std::logic_error: a placement whose OwnerList
// row the owner geometry does not hold.
std::vector<owners::OwnerKey> KeyRecordsOf(const ServingRoute &route,
                                           const ServingPlan &plan,
                                           const SurfaceCells &cells, ServedEnergies &key)
{
  for (const ServedPlacement &p : plan.placements)
  {
    OwnerRecord &o = key.records.emplace_back().record;
    o.owner = p.owner, o.row = route.owner_row.at(static_cast<std::size_t>(p.owner));
    o.field = {0, 0}, o.by = ServedBy::kRaw, o.word = kNotPlacedWord;
  }
  std::vector<owners::OwnerKey> keys;
  for (const std::int64_t c : CanonicalOwnersOf(cells.geometry.row, key.records))
  {
    if (c < 0 || static_cast<std::size_t>(c) >= cells.geometry.g.keys.size())
    {
      throw std::logic_error("a placement's OwnerList row is not the owner geometry's");
    }
    keys.push_back(cells.geometry.g.keys[static_cast<std::size_t>(c)]);
  }
  return keys;
}

// ONE FIELD'S DECISION from its key ledger, on the root: the columns of the boxed entries
// (their boxes) and of the unboxed (the target entries' own lines, counted only); per entry
// the thin energy of the owners not placed.
void DecideField(const owners::CellLedger &ledger,
                 std::span<const owners::TargetEntry> entries,
                 std::span<const owners::OwnerKey> keys, const PlacingConstants &constants,
                 BatchPlacing &out)
{
  PlacingKeyNumbers numbers = PlacingKeyNumbersOf(ledger, entries, keys.size());
  std::vector<PlacingColumn> boxes, targets;
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    (entries[e].boxed ? boxes : targets).push_back(std::move(numbers.entries[e]));
  }
  const FieldPlacing &f = out.fields.emplace_back(
      PlaceByEnergy(keys, numbers.types, boxes, targets, constants));
  out.near_edge.push_back(numbers.types.near_edge);
  out.every_entry_boxed.push_back(targets.empty() && !boxes.empty() ? 1 : 0);
  auto &thin = out.entry_thin_not_placed.emplace_back();
  auto &holds = out.entry_holds_not_placed.emplace_back();
  std::size_t b = 0, t = 0;
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    const PlacingColumn &c = entries[e].boxed ? boxes[b++] : targets[t++];
    std::vector<double> terms;
    bool held = false;
    for (std::size_t o = 0; o < keys.size(); o++)
    {
      terms.push_back((f.state[o] == Placed::kNot) ? c.thin[o] : 0.0);
      held = held || (f.state[o] == Placed::kNot && c.holds[o] != 0);
    }
    thin.push_back(owners::ExactSum(terms));
    holds.push_back(held ? 1 : 0);
  }
}

// A field's decision line (the root's numbers; printed by the root).
std::string DecisionLine(const BatchPlacing &b, std::size_t F)
{
  const FieldPlacing &f = b.fields[F];
  if (f.whole != PlacedWhole::kNo)
  {
    return fmt::format("Identification v2 stored models by the solved field: field {}: "
                       "every stored 3D model placed: the key cannot rank ({})\n",
                       F,
                       (F < b.every_entry_boxed.size() && b.every_entry_boxed[F] != 0)
                           ? "every target entry is boxed: no Type ranks the owners"
                           : "a Type's near-edge energy not finite and positive, or no "
                             "owner's key");
  }
  const auto share = [&](std::size_t T)
  { return (b.near_edge[F][T] > 0.0) ? f.thin_not_placed[T] / b.near_edge[F][T] : 0.0; };
  std::int64_t target_line = 0, target_not_placed = 0;
  for (std::size_t o = 0; o < f.target_kept.size(); o++)
  {
    target_line += f.target_kept[o];
    target_not_placed += (f.target_kept[o] && f.state[o] == Placed::kNot) ? 1 : 0;
  }
  return fmt::format(
      "Identification v2 stored models by the solved field: field {}: {} 3D owners: kept "
      "{}, sampled {} of the {} not kept, not placed {}; the thin energy not placed, a "
      "share "
      "of the Type's near-edge energy: SA {:.3e} MS {:.3e} MA {:.3e}; the line's margin: "
      "the last kept key {:.9e}, the first left {:.9e}; the sample's nearest decision |u - "
      "p| {:.3e}; the target entries' own lines would keep {} owners, {} of them not "
      "placed\n",
      F, f.state.size(), f.kept, f.sampled,
      static_cast<std::int64_t>(f.state.size()) - f.kept, f.not_placed, share(0), share(1),
      share(2), f.line_last_key, f.line_first_key, f.sample_margin, target_line,
      target_not_placed);
}

}  // namespace

PlacingSettings PlacingSettingsOf(const ResponseCorrection &request)
{
  PlacingSettings out;
  out.mode = (request.stored_model_placing == ResponseCorrection::StoredModelPlacing::ALL)
                 ? StoredModelPlacing::kAll
                 : StoredModelPlacing::kByEnergy;
  return out;
}

BatchPlacing PlaceBatchByEnergy(MPI_Comm comm, const ServingRoute &route,
                                const ServingPlan &plan, const SurfaceCells &cells,
                                const PlacingSettings &settings, std::size_t fields,
                                std::size_t field_parts, double to_um,
                                const PlacingLedgerOf &ledger_of)
{
  const bool root = Mpi::Root(comm);
  BatchPlacing out;
  auto np = static_cast<std::int64_t>(root ? plan.placements.size() : 0);
  Mpi::Broadcast(1, &np, 0, comm);
  out.owners = np;
  if (settings.mode == StoredModelPlacing::kAll || np == 0)
  {
    return out;
  }
  if (np < settings.constants.count)  // THE COUNT (identificationv2servingplacing.hpp)
  {
    Mpi::Print(comm,
               "Identification v2 stored models by the solved field: every stored 3D model "
               "placed: {} 3D owners, fewer than {}\n",
               np, settings.constants.count);
    return out;
  }
  auto lap = std::chrono::steady_clock::now();
  // The key's ledgers read the field's samples before the serving: their image counts are
  // not the serving's (a field placed whole then writes All's files to the bit).
  const std::int64_t image_outside = SamplesOutsideByDesignOnRank(),
                     image_unconverged = SamplesUnconvergedOnRank();
  ServedEnergies key;
  CellClassTable table;
  std::vector<owners::OwnerKey> keys;
  std::string error;
  try
  {
    if (root)
    {
      keys = KeyRecordsOf(route, plan, cells, key);
      table = CellClassTableOf(route.handover.Whole(), route.root->stations, plan, key, 1);
    }
  }
  catch (const std::exception &e)
  {
    error = std::string("the stored models' key, its records and class table: ") + e.what();
  }
  StopOnAnyRank(comm, error);
  key = ServedEnergies();  // released: the class table holds what the classes read
  BroadcastCellClassTable(comm, table);
  const CellClassifier classify(cells.geometry, cells.grid, table, route.handover,
                                route.owner_row, to_um);
  PrintServingStage(comm, "the stored models' key: its class table and classes", lap);
  for (std::size_t F = 0; F < fields; F++)
  {
    {
      const owners::CellLedger ledger = ledger_of(F, classify);  // released once read
      try
      {
        if (root)
        {
          DecideField(ledger, cells.entries, keys, settings.constants, out);
        }
      }
      catch (const std::exception &e)
      {
        error = fmt::format("the stored models' decision at field {}: {}", F, e.what());
      }
    }
    StopOnAnyRank(comm, error);
  }
  RestoreSamplesAcceptedByImage(image_outside, image_unconverged);
  lap = std::chrono::steady_clock::now();
  const std::size_t P = fields * field_parts;
  bool on = false;  // some owner not placed at some field
  if (root)
  {
    out.booked.booked.assign(static_cast<std::size_t>(np) * P, 0);
  }
  for (std::size_t i = 0; root && i < static_cast<std::size_t>(np); i++)
  {
    bool any = false;
    for (std::size_t F = 0; F < fields; F++)
    {
      const bool booked = out.fields[F].state.at(i) != Placed::kNot;
      any = any || booked, on = on || !booked;
      std::fill_n(out.booked.booked.begin() +
                      static_cast<std::ptrdiff_t>(i * P + F * field_parts),
                  field_parts, booked ? 1 : 0);
    }
    out.placed += any ? 1 : 0;
  }
  for (std::size_t F = 0; root && F < fields; F++)
  {
    Mpi::Print(comm, "{}", DecisionLine(out, F));
  }
  Mpi::Broadcast(1, &on, 0, comm);
  out.on = on;
  if (!on)
  {
    out.booked = PlacingBooked();  // every owner placed at every field: today's serving
  }
  Mpi::Print(comm,
             "Identification v2 stored models by the solved field: the batch places {} of "
             "{} 3D owners for its {} fields{}\n",
             out.placed, np, fields,
             on ? " (an owner not placed at a field reads raw there: NOT-PLACED-LOW-ENERGY)"
                : "");
  PrintServingStage(comm, "the stored models' decisions and booked flags (the root's)",
                    lap);
  return out;
}

FieldPlacingSummary PlacingSummaryOf(const BatchPlacing &placing, std::size_t F,
                                     const ServingRoute &route, const ServingPlan &plan,
                                     const CellClassTable &table, std::size_t part,
                                     const owners::CellLedger &ledger,
                                     std::span<const owners::TargetEntry> entries,
                                     std::span<const ServedRecord> records,
                                     const V2Rows &rows)
{
  FieldPlacingSummary out;
  if (!placing.on || F >= placing.fields.size() || placing.fields[F].not_placed == 0)
  {
    return out;
  }
  const FieldPlacing &f = placing.fields[F];
  out.acted = true, out.owners = placing.owners, out.kept = f.kept;
  out.sampled = f.sampled, out.not_placed = f.not_placed;
  out.near_edge = placing.near_edge.at(F), out.thin_not_placed = f.thin_not_placed;
  out.holds_not_placed = f.holds_not_placed;
  out.entry_thin_not_placed = placing.entry_thin_not_placed.at(F);
  out.entry_holds_not_placed = placing.entry_holds_not_placed.at(F);
  // The sampled owners' records at the part (of[j]: the owner of labels[j]).
  const auto P = static_cast<std::size_t>(table.parts);
  const HandOver &h = route.handover.Whole();
  std::vector<std::size_t> of;
  std::vector<std::int32_t> labels;
  const auto add = [&](std::size_t i, std::int64_t k)
  {
    if (k >= 0)
    {
      of.push_back(i), labels.push_back(static_cast<std::int32_t>(k));
    }
  };
  for (std::size_t i = 0; i < f.state.size(); i++)
  {
    if (f.state[i] != Placed::kSampled)
    {
      continue;
    }
    const auto o = static_cast<std::size_t>(plan.placements.at(i).owner);
    const std::int64_t k = table.owner_record.at(o * P + part);
    add(i, k);
    const ServedBy by =
        (k >= 0) ? records[static_cast<std::size_t>(k)].record.by : ServedBy::kRaw;
    if (by != ServedBy::kStoredModel && by != ServedBy::kRaw)  // its own runs serve it
    {
      for (auto j = h.owner_runs_off.at(o); j < h.owner_runs_off.at(o + 1); j++)
      {
        const auto r =
            static_cast<std::size_t>(h.owner_runs.at(static_cast<std::size_t>(j)));
        add(i, table.run_record.at(r * P + part));
      }
    }
  }
  const std::size_t C = kServedTypes + entries.size();
  const std::vector<double> gains =
      RecordGainsOf(F, ledger, entries, records, rows, labels);
  std::vector<double> delta(f.state.size() * C, 0.0);
  for (std::size_t j = 0; j < labels.size(); j++)
  {
    for (std::size_t c = 0; c < C; c++)
    {
      delta[of[j] * C + c] += gains[j * C + c];
    }
  }
  const std::vector<PlacingEstimate> e = EstimateNotPlaced(f, delta, C);
  std::copy_n(e.begin(), kServedTypes, out.type.begin());
  out.entry.assign(e.begin() + kServedTypes, e.end());
  return out;
}

std::string PlacingEstimateLine(const FieldPlacingSummary &summary, std::size_t F,
                                const std::array<double, kServedTypes> &corrected)
{
  if (!summary.acted)
  {
    return {};
  }
  std::string out = fmt::format(
      "Identification v2 stored models by the solved field: field {}: what the owners not "
      "placed would have added, D +- {:g} s as a share of the corrected total (an estimate "
      "by the sample, not a proved bound):",
      F, kPlacingIntervalMultiple);
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    if (summary.near_edge[T] > 0.0 && corrected[T] != 0.0)
    {
      const PlacingEstimate &x = summary.type[T];
      out += PlacingEstimated(x, summary.holds_not_placed[T])
                 ? fmt::format(" {} {:+.3e} +- {:.3e}", kServedTypeNames[T],
                               x.D / corrected[T],
                               kPlacingIntervalMultiple * x.s / std::abs(corrected[T]))
                 : fmt::format(" {} not estimated by the sample (thin {:.3e} not placed, "
                               "no bound of the loss)",
                               kServedTypeNames[T],
                               summary.thin_not_placed[T] / std::abs(corrected[T]));
    }
  }
  std::size_t rows_not_estimated = 0;
  for (std::size_t e = 0; e < summary.entry.size(); e++)
  {
    rows_not_estimated +=
        PlacingEstimated(summary.entry[e], summary.entry_holds_not_placed.at(e) != 0) ? 0
                                                                                      : 1;
  }
  return out + fmt::format("; target rows not estimated by the sample (no sampled owner on "
                           "them): {} of {}\n",
                           rows_not_estimated, summary.entry.size());
}

bool PlacingEstimated(const PlacingEstimate &estimate, bool holds_not_placed)
{
  return !(holds_not_placed && estimate.s == 0.0);
}

std::string PlacingRowInformation(const PlacingEstimate &estimate, double thin,
                                  bool holds_not_placed, double value)
{
  const double w = kPlacingIntervalMultiple * estimate.s;
  if (!PlacingEstimated(estimate, holds_not_placed))
  {
    return (value != 0.0)
               ? fmt::format("3D models not placed: not estimated by the sample (no "
                             "sampled owner on this row); thin {:.2e} of the "
                             "row's energy not placed (the loss is its correction; "
                             "not bounded by it)",
                             thin / std::abs(value))
               : fmt::format("3D models not placed: not estimated by the sample (no "
                             "sampled owner on this row); thin {:.2e} J not placed "
                             "(the loss is its correction; not bounded by it)",
                             thin);
  }
  return (value != 0.0)
             ? fmt::format("3D models not placed: estimate {:+.2e} +- {:.2e} of the row's "
                           "energy",
                           estimate.D / value, w / std::abs(value))
             : fmt::format("3D models not placed: estimate {:+.2e} +- {:.2e} J", estimate.D,
                           w);
}

nlohmann::json PlacingJson(const FieldPlacingSummary &summary,
                           std::span<const owners::TargetEntry> entries,
                           const std::array<double, kServedTypes> &corrected,
                           const V2Rows &rows)
{
  // A row's estimate (null where it is not estimated by the sample) and its thin share.
  const auto row =
      [](nlohmann::json &j, const PlacingEstimate &x, double thin, bool holds, double value)
  {
    const bool estimated = PlacingEstimated(x, holds);
    j["ThinNotPlaced"] = thin, j["EstimatedBySample"] = estimated;
    j["ThinNotPlacedShare"] =
        (value != 0.0) ? nlohmann::json(thin / std::abs(value)) : nullptr;
    j["Estimate"] = estimated ? nlohmann::json(x.D) : nullptr;
    j["Spread"] = estimated ? nlohmann::json(x.s) : nullptr;
  };
  nlohmann::json j;
  j["Owners3D"] = summary.owners, j["Kept"] = summary.kept;
  j["Sampled"] = summary.sampled, j["NotPlaced"] = summary.not_placed;
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    auto &t = j["Types"][kServedTypeNames[T]];
    t["NearEdge"] = summary.near_edge[T];
    row(t, summary.type[T], summary.thin_not_placed[T], summary.holds_not_placed[T],
        corrected[T]);
  }
  j["Entries"] = nlohmann::json::array();
  for (std::size_t e = 0; e < entries.size() && e < summary.entry.size(); e++)
  {
    nlohmann::json x = {{"Entry", entries[e].index}, {"Boxed", entries[e].boxed}};
    row(x, summary.entry[e], summary.entry_thin_not_placed.at(e),
        summary.entry_holds_not_placed.at(e) != 0, rows.rows.at(e).corrected);
    j["Entries"].push_back(x);
  }
  return j;
}

}  // namespace palace::identv2
