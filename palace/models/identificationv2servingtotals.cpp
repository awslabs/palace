// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2servingtotals.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <fmt/format.h>
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2ownercellssubdivision.hpp"
#include "utils/labels.hpp"

namespace palace::identv2
{

namespace
{

[[noreturn]] void TotalsDefect(const std::string &what)
{
  throw std::logic_error("IDENTIFICATION v2 the serving's totals: " + what);
}

// The cause a served record without a judged cell form (an empty cell word) is counted by.
constexpr const char *kCellNotJudgedWord = "D-NOT-JUDGED";

// The cause a D-READ record whose device cells were not evaluated is counted by (one a
// record: none of its pieces holds a device energy; WR-R17 (3)).
constexpr const char *kCellNotEvaluatedWord = "D-NOT-EVALUATED";

// The words of the labels below 0 (contract 4): P4's (OUTSIDE has none) and the serving's
// classes (servingcells.hpp).
constexpr std::array<std::pair<std::int32_t, const char *>, 16> kLabelWords = {
    {{owners::kPartOutside, ""},
     {owners::kPartUncertified, "UNCERTIFIED"},
     {owners::kLabelRawStationCheck, "RAW-STATION-CHECK"},
     {owners::kLabelRawSide, "RAW-SIDE"},
     {owners::kLabelRawOpenFace, "RAW-OPEN-FACE"},
     {owners::kLabelRawPartition, "RAW-OWNER-LIST-PARTITION"},
     {owners::kLabelRawKeyTie, "RAW-CANONICAL-KEY-TIE"},
     {owners::kLabelCurved, "CURVED-TARGET-ELEMENT"},
     {owners::kLabelDegenerate, "DEGENERATE-TARGET-ELEMENT"},
     {owners::kPartWedge, "WEDGE"},
     {kClassOwnStretch, "OWN-STRETCH"},
     {kClassNoRun, "NO-RUN"},
     {kClassNotHanded, "NOT-HANDED"},
     {kClassContent, "CONTENT"},
     {kClassNoFoot, "NO-FOOT"},
     {kClassStationClipped, "STATION-CLIPPED"}}};
// No two labels of the table share a value (a new label of P4's or of the serving's takes
// a free one: MINORS 147's first value was the serving's OWN-STRETCH).
static_assert(
    []
    {
      for (std::size_t i = 0; i < kLabelWords.size(); i++)
      {
        for (std::size_t j = i + 1; j < kLabelWords.size(); j++)
        {
          if (kLabelWords[i].first == kLabelWords[j].first)
          {
            return false;
          }
        }
      }
      return true;
    }(),
    "two labels of one value");

// A label P4's samples carry and the serving keeps as it is (L3's labels compared one by
// one): OUTSIDE, UNCERTIFIED and P4's raw causes; never the face, CURVED or DEGENERATE
// (areas without samples).
bool KeptFromP4(std::int32_t c)
{
  return c == owners::kPartOutside || c == owners::kPartUncertified ||
         c == owners::kLabelRawStationCheck || c == owners::kLabelRawOpenFace ||
         c == owners::kLabelRawPartition || c == owners::kLabelRawKeyTie ||
         c == owners::kLabelRawSide;
}

// The unboxed target entries of each Type (their slots).
std::array<std::vector<std::int32_t>, kServedTypes>
UnboxedSlots(std::span<const owners::TargetEntry> entries)
{
  std::array<std::vector<std::int32_t>, kServedTypes> out;
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    const std::size_t T = ServedTypeOf(entries[e].type);
    if (!entries[e].boxed)
    {
      out[T].push_back(static_cast<std::int32_t>(e));
    }
  }
  return out;
}

// The labels with a sum in any of the slots, ascending, once each.
std::vector<std::int32_t> LabelsOf(const owners::CellLedger &ledger,
                                   std::span<const std::int32_t> slots)
{
  std::vector<std::int32_t> out;
  for (const std::int32_t s : slots)
  {
    const auto l = ledger.Labels(s);
    out.insert(out.end(), l.begin(), l.end());
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}

// ONE PREDICATE FOR THE TOTALS AND THE ROWS (D6): a label holds a target region at a Type
// unless its net thin energy and its net area over the Type's slots are both exactly 0
// (P4's signed copies of one region cancelling in one class): a served record that holds
// none enters neither U_T nor the rows.
bool HoldsTargetRegion(const owners::CellLedger &ledger,
                       std::span<const std::int32_t> slots, std::int32_t label)
{
  std::vector<double> energy, area;
  for (const std::int32_t s : slots)
  {
    energy.push_back(ledger.Energy(s, label, 0)), area.push_back(ledger.Area(s, label));
  }
  return owners::ExactSum(energy) != 0.0 || owners::ExactSum(area) != 0.0;
}

// THE ROWS' SHARING OF ONE UNIT (W4d): `amount` over a Type's entries by `weights` over
// `total` (the exact sum of the Type's weights, not 0): entry i's share amount x (w_i /
// total) appended to its terms; where `flag` and two or more shares are not 0, the unit is
// SPLIT: each such row counts it.
void ShareUnit(double amount, std::span<const double> weights, double total, bool flag,
               std::vector<std::vector<double>> &terms, std::span<V2Row *const> rows,
               double &abs_sum)
{
  std::vector<double> share(weights.size());
  for (std::size_t i = 0; i < weights.size(); i++)
  {
    share[i] = amount * (weights[i] / total);
  }
  const auto shared =
      std::count_if(share.begin(), share.end(), [](double s) { return s != 0.0; });
  for (std::size_t i = 0; i < weights.size(); i++)
  {
    terms[i].push_back(share[i]), abs_sum += std::abs(share[i]);
    if (flag && shared >= 2 && share[i] != 0.0)
    {
      rows[i]->split_units++, rows[i]->split_energy += share[i];
    }
  }
}

// ONE SERVED RECORD'S PART OF A TYPE'S ROWS (W4d): -theta_e(k) to each row; its units
// shared by their thin energy (a unit without any is left to the rest); the rest by the
// record's own shares (theta_T(k) = 0: by its areas).
void ShareRecord(std::int32_t label, std::size_t T, const owners::CellLedger &ledger,
                 std::span<const std::int32_t> slots, const ServedRecord &sr,
                 std::vector<std::vector<double>> &terms, std::span<V2Row *const> rows,
                 double &abs_sum)
{
  const std::size_t n = slots.size();
  std::vector<double> theta(n), area(n), w(n), rest = {sr.record.served[T]};
  for (std::size_t i = 0; i < n; i++)
  {
    theta[i] = ledger.Energy(slots[i], label, 0), area[i] = ledger.Area(slots[i], label);
    terms[i].push_back(-theta[i]), abs_sum += std::abs(theta[i]);
  }
  bool unplaced = sr.units.empty();
  for (std::size_t u = 0; u < sr.units.size(); u++)
  {
    for (std::size_t i = 0; i < n; i++)
    {
      w[i] = ledger.Energy(slots[i], label, static_cast<std::int32_t>(1 + u));
    }
    if (owners::ExactSum(w) == 0.0)
    {
      unplaced = unplaced || sr.units[u][T] != 0.0;
      continue;
    }
    rest.push_back(-sr.units[u][T]);
    ShareUnit(sr.units[u][T], w, owners::ExactSum(w), true, terms, rows, abs_sum);
  }
  const bool by_energy = owners::ExactSum(theta) != 0.0;
  if (!by_energy && owners::ExactSum(area) == 0.0)
  {
    TotalsDefect(fmt::format("the record {} has no thin energy and no area", label));
  }
  const std::vector<double> &by = by_energy ? theta : area;
  ShareUnit(owners::ExactSum(rest), by, owners::ExactSum(by), unplaced, terms, rows,
            abs_sum);
}
// THE BOX'S PART OF ONE SERVED RECORD (WR-R31, WR-R37, WR-R38): ShareRecord over two rows,
// the box and its complement in the Type's whole (slot `whole`): -theta from the box's
// copies (slot `box`: the region replaced), every share from ONE QUADRATURE: its numerator
// the whole's own samples in the box (slot `share`), its denominator the whole's. P4's
// samples are signed, so a share can fall outside [0, 1] where the box's plane splits a
// leaf from its negated samples (review C MAJOR-1): never a stop: booked clipped to the
// nearer end (all to one row), counted with its served energy (clipped_shares,
// clipped_served). A unit shared by both rows is CROSSING: its served energy adds to the
// box row's crossing_served.
void BoxShareRecord(std::int32_t label, std::size_t T, const owners::CellLedger &ledger,
                    std::int32_t whole, std::int32_t box, std::int32_t share,
                    const ServedRecord &sr, std::vector<std::vector<double>> &terms,
                    std::span<V2Row *const> rows, double &abs_sum)
{
  // {slot of_box's, the whole's less it} and the whole's of a channel (-1: the area).
  const auto pair = [&](std::int32_t of_box, std::int32_t channel)
  {
    const auto of = [&](std::int32_t s)
    { return (channel < 0) ? ledger.Area(s, label) : ledger.Energy(s, label, channel); };
    const double total = of(whole), b = of(of_box);
    const std::array<double, 2> two = {b, owners::ExactSum(std::vector<double>{total, -b})};
    return std::make_pair(two, total);
  };
  const auto shared =
      [&](double amount, const std::array<double, 2> &w, double total, bool flag)
  {
    const double s = w[0] / total;
    std::array<double, 2> kept = w;
    if (!(s >= 0.0 && s <= 1.0))
    {
      kept =
          (s > 1.0) ? std::array<double, 2>{total, 0.0} : std::array<double, 2>{0.0, total};
      rows[0]->clipped_shares++, rows[0]->clipped_served += amount;
    }
    ShareUnit(amount, kept, total, flag, terms, rows, abs_sum);
    rows[0]->crossing_served += (flag && kept[0] != 0.0 && kept[1] != 0.0) ? amount : 0.0;
  };
  const auto [theta, theta_W] = pair(box, 0);
  const auto [energy, energy_W] = pair(share, 0);
  const auto [area, area_W] = pair(share, -1);
  std::vector<double> rest = {sr.record.served[T]};
  for (std::size_t i = 0; i < 2; i++)
  {
    terms[i].push_back(-theta[i]), abs_sum += std::abs(theta[i]);
  }
  bool unplaced = sr.units.empty();
  for (std::size_t u = 0; u < sr.units.size(); u++)
  {
    const auto [w, w_W] = pair(share, static_cast<std::int32_t>(1 + u));
    if (w_W == 0.0)
    {
      unplaced = unplaced || sr.units[u][T] != 0.0;
      continue;
    }
    rest.push_back(-sr.units[u][T]);
    shared(sr.units[u][T], w, w_W, true);
  }
  if (energy_W == 0.0 && area_W == 0.0)
  {
    TotalsDefect(fmt::format("the record {} has no thin energy and no area", label));
  }
  shared(owners::ExactSum(rest), (energy_W != 0.0) ? energy : area,
         (energy_W != 0.0) ? energy_W : area_W, unplaced);
}
// ONE RECORD'S SERVED ENERGY GIVEN TO A BOX BY THE COPIES' QUADRATURE (review C m3): as
// BoxShareRecord gives it, but each share the box's copies (slot `box`) over the whole's,
// by energy (the rest by area where the whole's energy is 0), unclipped: information.
double CopiesBoxServed(std::int32_t label, std::size_t T, const owners::CellLedger &ledger,
                       std::int32_t whole, std::int32_t box, const ServedRecord &sr)
{
  const auto fraction = [&](std::int32_t channel)
  {
    const double w =
        (channel < 0) ? ledger.Area(whole, label) : ledger.Energy(whole, label, channel);
    const double b =
        (channel < 0) ? ledger.Area(box, label) : ledger.Energy(box, label, channel);
    return (w != 0.0) ? b / w : 0.0;
  };
  std::vector<double> rest = {sr.record.served[T]}, given;
  for (std::size_t u = 0; u < sr.units.size(); u++)
  {
    const auto channel = static_cast<std::int32_t>(1 + u);
    if (ledger.Energy(whole, label, channel) != 0.0)  // else in the rest, as the share's
    {
      rest.push_back(-sr.units[u][T]), given.push_back(sr.units[u][T] * fraction(channel));
    }
  }
  const bool by_energy = ledger.Energy(whole, label, 0) != 0.0;
  given.push_back(owners::ExactSum(rest) * fraction(by_energy ? 0 : -1));
  return owners::ExactSum(given);
}
// THE ROW OF A BOXED ENTRY (WR-R31, WR-R37, WR-R38) in ledger slot `box` (its copies), its
// share slot `share`, its raw in row.raw, over
// its Type's whole (slot `whole`): U_b = raw_b + its correction over the served records
// that hold a region of the whole; THE BOX'S LINE in corrections: |(U_b - raw_b) + (U_c -
// raw_c) - SUM_k (served_k - theta_whole(k))| against (terms + 2) 2^-52 SUM |terms|; its
// coverage's energies: theta_b over its labels but OUTSIDE (box_near), of those not served
// (box_raw). ONE PASS over the labels of the Type's whole and boxes for all its boxes
// (review C m5): a label of another box alone adds 0 to a box's near and raw sums.
struct BoxSums
{
  std::int32_t box = 0, share = 0;
  V2Row *row = nullptr;
  V2Row complement;
  std::vector<std::vector<double>> terms = std::vector<std::vector<double>>(2);
  std::vector<double> total, near, raw, gaps;
  double abs_sum = 0.0;
};
void BoxRowsOf(std::size_t f, std::int32_t whole, std::size_t T,
               const owners::CellLedger &ledger, std::span<const ServedRecord> records,
               std::vector<BoxSums> &boxes)
{
  const std::array<std::int32_t, 1> slots = {whole};
  std::vector<std::int32_t> read = {whole};
  for (const BoxSums &s : boxes)
  {
    read.push_back(s.box);
  }
  for (const std::int32_t label : LabelsOf(ledger, read))
  {
    const auto k = static_cast<std::size_t>(label);
    if (label >= 0 && (k >= records.size() ||
                       records[k].record.field.field != static_cast<std::int32_t>(f)))
    {
      TotalsDefect(fmt::format("the label {} is not a record at part {}", label, f));
    }
    if (label == owners::kPartOutside)
    {
      continue;
    }
    const bool served = label >= 0 && RecordServed(records[k].record) &&
                        HoldsTargetRegion(ledger, slots, label);
    for (BoxSums &s : boxes)
    {
      s.near.push_back(ledger.Energy(s.box, label, 0));
      if (!served)
      {
        s.raw.push_back(s.near.back());
        continue;
      }
      s.total.push_back(-records[k].record.served[T]);
      s.total.push_back(ledger.Energy(whole, label, 0));
      s.abs_sum += std::abs(s.total[s.total.size() - 2]) + std::abs(s.total.back());
      const std::size_t first = s.terms[0].size() + 1;  // its shares: after -theta_b(k)
      const std::array<V2Row *, 2> rows = {s.row, &s.complement};
      BoxShareRecord(label, T, ledger, whole, s.box, s.share, records[k], s.terms, rows,
                     s.abs_sum);
      s.row->box_served.emplace_back(
          label,
          owners::ExactSum(std::vector<double>(
              s.terms[0].begin() + static_cast<std::ptrdiff_t>(first), s.terms[0].end())));
      s.gaps.push_back(s.row->box_served.back().second);
      s.gaps.push_back(-CopiesBoxServed(label, T, ledger, whole, s.box, records[k]));
    }
  }
  for (BoxSums &s : boxes)
  {
    V2Row &row = *s.row;
    row.box_quadrature_gap = owners::ExactSum(s.gaps);
    std::vector<double> u = s.terms[0], check = s.total;
    u.push_back(row.raw);
    row.corrected = owners::ExactSum(u);
    row.box_near = owners::ExactSum(s.near), row.box_raw = owners::ExactSum(s.raw);
    row.box_whole = -owners::ExactSum(s.total);
    check.insert(check.end(), s.terms[0].begin(), s.terms[0].end());
    check.insert(check.end(), s.terms[1].begin(), s.terms[1].end());
    row.box_residual = std::abs(owners::ExactSum(check));
    row.box_bar = static_cast<double>(check.size() + 2) * std::ldexp(1.0, -52) * s.abs_sum;
    if (!(row.box_residual <= row.box_bar))  // THE BOX'S LINE: a wrong box would print
    {
      TotalsDefect(
          fmt::format("the box of entry {} and its complement correct by {:.3e} more "
                      "than their Type's whole, above their bar {:.3e}",
                      row.entry, row.box_residual, row.box_bar));
    }
  }
}

// ONE SLOT'S COLUMN OF THE KEY (PlacingKeyNumbersOf): label i's energy in it and whether it
// holds the slot's region, and the sum over every label but OUTSIDE.
PlacingColumn KeyColumnOf(const owners::CellLedger &ledger, std::int32_t slot,
                          std::size_t placements)
{
  PlacingColumn out;
  out.thin.assign(placements, 0.0);
  out.holds.assign(placements, 0);
  std::vector<double> near;
  for (const std::int32_t label : ledger.Labels(slot))
  {
    if (label >= 0 && static_cast<std::size_t>(label) >= placements)
    {
      TotalsDefect(fmt::format("the key's label {} is not one of the {} placements", label,
                               placements));
    }
    if (label != owners::kPartOutside)
    {
      near.push_back(ledger.Energy(slot, label, 0));
    }
    if (label >= 0)
    {
      out.thin[static_cast<std::size_t>(label)] = near.back();
      out.holds[static_cast<std::size_t>(label)] =
          HoldsTargetRegion(ledger, std::array<std::int32_t, 1>{slot}, label) ? 1 : 0;
    }
  }
  out.near_edge = owners::ExactSum(near);
  return out;
}

// ONE SERVED RECORD'S GAINS AT A TYPE (RecordGainsOf): the total's at g[T] and each of the
// Type's unboxed rows' at g[kServedTypes + e] (ShareRecord's terms, over scratch rows).
void TypeGains(std::int32_t label, std::size_t T, const owners::CellLedger &ledger,
               std::span<const std::int32_t> slots, const ServedRecord &sr,
               std::span<double> g)
{
  g[T] = sr.record.served[T] - sr.record.thin[T];
  if (slots.size() == 1)  // its row is the Type's total
  {
    g[kServedTypes + static_cast<std::size_t>(slots[0])] = g[T];
    return;
  }
  std::vector<std::vector<double>> terms(slots.size());
  std::vector<V2Row> scratch(slots.size());
  std::vector<V2Row *> rows;
  for (V2Row &r : scratch)
  {
    rows.push_back(&r);
  }
  double abs_sum = 0.0;
  ShareRecord(label, T, ledger, slots, sr, terms, rows, abs_sum);
  for (std::size_t i = 0; i < slots.size(); i++)
  {
    g[kServedTypes + static_cast<std::size_t>(slots[i])] = owners::ExactSum(terms[i]);
  }
}
}  // namespace

std::size_t ServedTypeOf(int interface_type)
{
  if (interface_type == static_cast<int>(InterfaceDielectric::SA))
  {
    return 0;
  }
  if (interface_type == static_cast<int>(InterfaceDielectric::MS))
  {
    return 1;
  }
  if (interface_type == static_cast<int>(InterfaceDielectric::MA))
  {
    return 2;
  }
  TotalsDefect(fmt::format("a target entry's type {} is not SA, MS or MA", interface_type));
}

bool RecordServed(const OwnerRecord &record)
{
  return record.word.empty() && record.by != ServedBy::kRaw;
}

std::string CellClassWord(std::int32_t label, const CellClassTable &table,
                          const ServingPlan &plan, std::span<const ServedRecord> records)
{
  if (label >= 0)
  {
    if (static_cast<std::size_t>(label) >= records.size())
    {
      TotalsDefect(
          fmt::format("the label {} is not one of the {} records", label, records.size()));
    }
    return records[static_cast<std::size_t>(label)].record.word;
  }
  for (const auto &[l, w] : kLabelWords)
  {
    if (l == label && l != owners::kPartOutside)
    {
      return w;
    }
  }
  if (label <= kClassRunWord)
  {
    const std::int64_t r = std::int64_t{kClassRunWord} - label;
    if (static_cast<std::size_t>(r) < table.run_word.size())
    {
      return table.run_word[static_cast<std::size_t>(r)];
    }
  }
  else if (label <= kClassOwnerWord)
  {
    const std::int64_t h = std::int64_t{kClassOwnerWord} - label;
    if (static_cast<std::size_t>(h) < plan.owner_word.size())
    {
      return plan.owner_word[static_cast<std::size_t>(h)];
    }
  }
  TotalsDefect(fmt::format("the label {} has no word", label));
}

// A Type with no unboxed entry (an all-boxed run; review C m2): its records' thin from THE
// TYPE'S WHOLE (TypeWholeSlot) for the per-record columns and MA's weights; its U_T stays
// "no entry" (nothing of it enters the totals).
void ThinFromWhole(std::size_t f, std::size_t T, const owners::CellLedger &ledger,
                   std::span<const owners::TargetEntry> entries,
                   std::vector<ServedRecord> &records)
{
  const auto it = std::find_if(entries.begin(), entries.end(),
                               [&](const auto &e) { return ServedTypeOf(e.type) == T; });
  if (it == entries.end())
  {
    return;
  }
  const std::int32_t whole = TypeWholeSlot(entries.size(), it->type);
  for (const std::int32_t label : ledger.Labels(whole))
  {
    const auto k = static_cast<std::size_t>(label);
    if (label < 0)
    {
      continue;
    }
    if (k >= records.size() ||
        records[k].record.field.field != static_cast<std::int32_t>(f))
    {
      TotalsDefect(fmt::format("the label {} is not a record at part {}", label, f));
    }
    records[k].record.thin[T] = ledger.Energy(whole, label, 0);
    records[k].holds[T] =
        HoldsTargetRegion(ledger, std::array<std::int32_t, 1>{whole}, label);
  }
}

V2Totals V2TotalsOf(std::size_t f, const owners::CellLedger &ledger,
                    std::span<const owners::TargetEntry> entries,
                    const CellClassTable &table, const ServingPlan &plan,
                    std::vector<ServedRecord> &records,
                    const std::array<double, kServedTypes> &raw)
{
  const auto slots = UnboxedSlots(entries);
  V2Totals out;
  out.field = {static_cast<std::int32_t>(f), 0};
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    if (slots[T].empty())
    {
      ThinFromWhole(f, T, ledger, entries, records);
      continue;
    }
    out.raw[T] = raw[T];
    std::vector<double> corrected = {raw[T]}, near, rest;
    std::array<std::vector<double>, kServedByCount> by;
    std::map<std::string, std::vector<double>> by_word;
    for (const std::int32_t label : LabelsOf(ledger, slots[T]))
    {
      std::vector<double> terms;
      for (const std::int32_t e : slots[T])
      {
        terms.push_back(ledger.Energy(e, label, 0));
      }
      const double theta = owners::ExactSum(terms);
      if (label == owners::kPartOutside)
      {
        continue;
      }
      near.push_back(theta);
      if (label >= 0)
      {
        if (static_cast<std::size_t>(label) >= records.size() ||
            records[static_cast<std::size_t>(label)].record.field.field !=
                static_cast<std::int32_t>(f))
        {
          TotalsDefect(fmt::format("the label {} is not a record at part {}", label, f));
        }
        ServedRecord &sr = records[static_cast<std::size_t>(label)];
        OwnerRecord &o = sr.record;
        o.thin[T] = theta;
        sr.holds[T] = HoldsTargetRegion(ledger, slots[T], label);
        if (RecordServed(o))  // THE REPLACEMENT FORM (WR-R2 Q4 (A))
        {
          if (sr.holds[T])  // else none of it (D6)
          {
            corrected.push_back(-theta), corrected.push_back(o.served[T]);
            by[static_cast<std::size_t>(o.by)].push_back(theta);
          }
          continue;
        }
      }
      const std::string word = CellClassWord(label, table, plan, records);
      if (word.empty())
      {
        TotalsDefect(fmt::format("the raw label {} has no word", label));
      }
      by_word[word].push_back(theta), rest.push_back(theta);
    }
    out.corrected[T] = owners::ExactSum(corrected);
    out.near_edge[T] = owners::ExactSum(near);
    for (std::size_t b = 0; b < kServedByCount; b++)
    {
      out.by_cause[b][T] = owners::ExactSum(by[b]);
    }
    out.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][T] = owners::ExactSum(rest);
    for (const auto &[word, terms] : by_word)
    {
      out.raw_by_word[word][T] = owners::ExactSum(terms);
    }
  }
  return out;
}

void ConsistentTotalOf(std::size_t f, std::span<const ServedRecord> records, double E_raw,
                       V2Totals &totals)
{
  std::vector<double> consistent = {E_raw}, with_d, every;
  for (const ServedRecord &s : records)
  {
    const OwnerRecord &o = s.record;
    if (o.field.field != static_cast<std::int32_t>(f) || !RecordServed(o))
    {
      continue;
    }
    every.push_back(o.cell_device);
    if (s.cell_word != kCellReadWord)  // its surface value kept, nothing added (2572)
    {
      if (o.cell_stored != 0.0 || o.cell_device_d != 0.0)
      {
        TotalsDefect(fmt::format("owner {} run {}: a cell form not read with a stored or a "
                                 "D-read device energy",
                                 o.owner, s.run));
      }
      totals.pieces_without_d[s.cell_word.empty() ? kCellNotJudgedWord : s.cell_word] +=
          o.pieces_without_d;
      continue;
    }
    if (o.pieces_without_d != 0 || o.cell_device_d != o.cell_device)
    {
      TotalsDefect(fmt::format("owner {} run {}: a read cell form with pieces without D "
                               "or two device energies",
                               o.owner, s.run));
    }
    if (!s.cell_device_evaluated)  // a zero never stands for an E_dev not formed
    {
      // WR-R77 (iv): by the record's piece count, never by its stored energy (a = 0 exactly
      // holds a piece); none: every station of its run left out.
      if (s.pieces > 0)
      {
        totals.pieces_without_d[kCellNotEvaluatedWord] += s.pieces;
      }
      continue;
    }
    consistent.push_back(-o.cell_device_d), consistent.push_back(o.cell_stored);
    with_d.push_back(o.cell_device_d);
  }
  totals.raw_total = E_raw;
  totals.consistent_total = owners::ExactSum(consistent);
  const double all = owners::ExactSum(every);
  totals.covered_share = (all != 0.0) ? owners::ExactSum(with_d) / all : 0.0;
}

ServingLedgerCheck CheckServingLedgers(const owners::CellLedger &ledger,
                                       const owners::CellLedger &p4,
                                       std::span<const owners::TargetEntry> entries,
                                       const std::array<double, kServedTypes> &raw)
{
  const auto n = static_cast<std::int32_t>(entries.size());
  ServingLedgerCheck out;
  out.l5_read.fill(true);
  std::array<std::vector<double>, kServedTypes> total;
  for (std::int32_t e = 0; e < n; e++)
  {
    const std::size_t T = ServedTypeOf(entries[static_cast<std::size_t>(e)].type);
    const bool boxed = entries[static_cast<std::size_t>(e)].boxed;
    const std::int32_t slot = boxed ? n + e : e;
    // L3: P4's kept labels one by one; every other class against P4's owners.
    const auto mine = ledger.Labels(slot), theirs = p4.Labels(slot);
    std::vector<double> my_owned, p4_owned;
    double worst = 0.0;
    for (const std::int32_t c : theirs)
    {
      if (c >= 0)
      {
        p4_owned.push_back(p4.Area(slot, c));
      }
      else if (KeptFromP4(c))
      {
        worst = std::max(worst, std::abs(ledger.Area(slot, c) - p4.Area(slot, c)));
      }
      else if (c != owners::kLabelFace && c != owners::kLabelCurved &&
               c != owners::kLabelDegenerate)
      {
        TotalsDefect(fmt::format("entry {}: P4's label {} is not of the cut", e, c));
      }
    }
    for (const std::int32_t c : mine)
    {
      if (!KeptFromP4(c))
      {
        my_owned.push_back(ledger.Area(slot, c));
      }
      else if (p4.Area(slot, c) == 0.0)
      {
        worst = std::max(worst, std::abs(ledger.Area(slot, c)));
      }
      if (!boxed)
      {
        total[T].push_back(ledger.Energy(slot, c, 0));
      }
    }
    worst =
        std::max(worst, std::abs(owners::ExactSum(my_owned) - owners::ExactSum(p4_owned)));
    const double face = p4.Area(slot, owners::kLabelFace);
    const double bar = double(mine.size() + theirs.size() + 2) * std::ldexp(1.0, -52);
    out.l3_residual.push_back(face > 0.0 ? worst / face : worst);
    out.l3_bar.push_back(bar);
    if (out.l3_residual.back() > (face > 0.0 ? bar : 0.0))
    {
      TotalsDefect(fmt::format("L3 entry {}: the classes' areas differ from P4's by {:.3e} "
                               "of its face (bar {:.3e})",
                               e, out.l3_residual.back(), bar));
    }
    if (!boxed)
    {
      out.entries[T]++;
      out.l5_read[T] = out.l5_read[T] && p4.Area(slot, owners::kLabelCurved) == 0.0 &&
                       p4.Area(slot, owners::kLabelDegenerate) == 0.0;
    }
  }
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    const double sum = owners::ExactSum(total[T]), d = std::abs(sum - raw[T]);
    out.l5_read[T] = out.l5_read[T] && out.entries[T] > 0;
    out.l5_residual[T] = (raw[T] != 0.0) ? d / std::abs(raw[T])
                         : (d == 0.0)    ? 0.0
                                         : std::numeric_limits<double>::infinity();
  }
  return out;
}

std::string ServingLedgerLine(const ServingLedgerCheck &check, std::size_t f)
{
  double worst = 0.0, bar = 0.0;
  for (std::size_t e = 0; e < check.l3_residual.size(); e++)
  {
    if (check.l3_residual[e] >= worst)
    {
      worst = check.l3_residual[e], bar = check.l3_bar[e];
    }
  }
  std::string line = fmt::format("Identification v2 cell ledgers (part {}): L3 {} entries, "
                                 "largest {:.3e} of a face (bar {:.3e}); L5",
                                 f, check.l3_residual.size(), worst, bar);
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    line += fmt::format(" {} ", kServedTypeNames[T]);
    line += (check.entries[T] == 0) ? std::string("no entry")
            : check.l5_read[T]      ? fmt::format("{:.3e}", check.l5_residual[T])
                               : std::string("not read (CURVED / DEGENERATE elements)");
    line += (T + 1 < kServedTypes) ? "," : "";
  }
  return line;
}

std::array<double, kServedTypes> RawByType(std::span<const owners::TargetEntry> entries,
                                           std::span<const double> raw_entry)
{
  if (raw_entry.size() != entries.size())
  {
    TotalsDefect("one raw energy a target entry");
  }
  const auto slots = UnboxedSlots(entries);
  std::array<double, kServedTypes> out{};
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    std::vector<double> terms;
    for (const std::int32_t e : slots[T])
    {
      terms.push_back(raw_entry[static_cast<std::size_t>(e)]);
    }
    out[T] = owners::ExactSum(terms);
  }
  return out;
}

PlacingKeyNumbers PlacingKeyNumbersOf(const owners::CellLedger &ledger,
                                      std::span<const owners::TargetEntry> entries,
                                      std::size_t placements)
{
  PlacingKeyNumbers out;
  for (std::size_t e = 0; e < entries.size(); e++)  // a boxed entry's: its box's copies
  {
    const std::size_t slot = entries[e].boxed ? entries.size() + e : e;
    out.entries.push_back(KeyColumnOf(ledger, static_cast<std::int32_t>(slot), placements));
  }
  const auto slots = UnboxedSlots(entries);
  out.types.thin.assign(placements * kServedTypes, 0.0);
  out.types.holds.assign(placements * kServedTypes, 0);
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    out.types.ranked[T] = !slots[T].empty();
    std::vector<double> near;
    for (const std::int32_t label : LabelsOf(ledger, slots[T]))
    {
      std::vector<double> terms;
      for (const std::int32_t e : slots[T])
      {
        terms.push_back(ledger.Energy(e, label, 0));
      }
      const double theta = owners::ExactSum(terms);
      near.push_back((label != owners::kPartOutside) ? theta : 0.0);
      if (label >= 0)  // a label beyond the placements: KeyColumnOf's stop
      {
        const auto i = static_cast<std::size_t>(label) * kServedTypes + T;
        out.types.thin[i] = theta;
        out.types.holds[i] = HoldsTargetRegion(ledger, slots[T], label) ? 1 : 0;
      }
    }
    out.types.near_edge[T] = owners::ExactSum(near);
  }
  return out;
}

std::vector<double> RecordGainsOf(std::size_t f, const owners::CellLedger &ledger,
                                  std::span<const owners::TargetEntry> entries,
                                  std::span<const ServedRecord> records, const V2Rows &rows,
                                  std::span<const std::int32_t> labels)
{
  const auto slots = UnboxedSlots(entries);
  const std::size_t n = entries.size(), C = kServedTypes + n;
  std::vector<double> out(labels.size() * C, 0.0);
  for (std::size_t j = 0; j < labels.size(); j++)
  {
    const auto k = static_cast<std::size_t>(labels[j]);
    if (labels[j] < 0 || k >= records.size() ||
        records[k].record.field.field != static_cast<std::int32_t>(f))
    {
      TotalsDefect(fmt::format("the label {} is not a record at part {}", labels[j], f));
    }
    const std::span<double> g(out.data() + j * C, C);
    for (std::size_t T = 0; T < kServedTypes && RecordServed(records[k].record); T++)
    {
      if (!slots[T].empty() && HoldsTargetRegion(ledger, slots[T], labels[j]))
      {
        TypeGains(labels[j], T, ledger, slots[T], records[k], g);
      }
    }
    for (std::size_t b = 0; b < n && b < rows.rows.size(); b++)  // a boxed entry's row
    {
      for (const auto &[label, served] : rows.rows[b].box_served)
      {
        if (label == labels[j])
        {
          g[kServedTypes + b] =
              served - ledger.Energy(static_cast<std::int32_t>(n + b), label, 0);
        }
      }
    }
  }
  return out;
}

V2Rows V2RowsOf(std::size_t f, const owners::CellLedger &ledger,
                std::span<const owners::TargetEntry> entries,
                std::span<const ServedRecord> records, const V2Totals &totals,
                std::span<const double> raw_entry)
{
  const auto slots = UnboxedSlots(entries);
  const auto raw = RawByType(entries, raw_entry);
  V2Rows out;
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    V2Row &row = out.rows.emplace_back();
    row.entry = static_cast<std::int32_t>(e), row.type = ServedTypeOf(entries[e].type);
    row.raw = raw_entry[e], row.boxed = entries[e].boxed;
  }
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    out.entries[T] = static_cast<std::int64_t>(slots[T].size());
    if (raw[T] != totals.raw[T])
    {
      TotalsDefect(fmt::format("the rows' raw {} energy is not the totals'", T));
    }
    if (slots[T].size() == 1)  // its row is the Type's total
    {
      out.rows[static_cast<std::size_t>(slots[T][0])].corrected = totals.corrected[T];
    }
    if (slots[T].size() < 2)
    {
      continue;
    }
    const std::size_t n = slots[T].size();
    std::vector<std::vector<double>> terms(n);
    std::vector<V2Row *> rows;
    double abs_sum = std::abs(totals.corrected[T]);
    for (std::size_t i = 0; i < n; i++)
    {
      rows.push_back(&out.rows[static_cast<std::size_t>(slots[T][i])]);
      terms[i].push_back(rows[i]->raw), abs_sum += std::abs(rows[i]->raw);
    }
    for (const std::int32_t label : LabelsOf(ledger, slots[T]))
    {
      const auto k = static_cast<std::size_t>(label);
      if (label >= 0 && (k >= records.size() ||
                         records[k].record.field.field != static_cast<std::int32_t>(f)))
      {
        TotalsDefect(fmt::format("the label {} is not a record at part {}", label, f));
      }
      if (label >= 0 && RecordServed(records[k].record) &&  // raw labels stay in U_e^raw
          HoldsTargetRegion(ledger, slots[T], label))       // as in V2TotalsOf (D6)
      {
        ShareRecord(label, T, ledger, slots[T], records[k], terms, rows, abs_sum);
      }
    }
    std::vector<double> check = {-totals.corrected[T]};
    std::size_t count = 0;
    for (std::size_t i = 0; i < n; i++)
    {
      rows[i]->corrected = owners::ExactSum(terms[i]);
      check.push_back(rows[i]->corrected), count += terms[i].size();
    }
    out.residual[T] = std::abs(owners::ExactSum(check));
    out.bar[T] = static_cast<double>(count + 2) * std::ldexp(1.0, -52) * abs_sum;
    if (!(out.residual[T] <= out.bar[T]))  // THE ROWS' LINE: a wrong row would print
    {
      TotalsDefect(fmt::format("the {} rows sum to their total within {:.3e}, above their "
                               "bar {:.3e}",
                               kServedTypeNames[T], out.residual[T], out.bar[T]));
    }
  }
  for (std::size_t T = 0; T < kServedTypes; T++)  // THE BOXED ROWS (WR-R31, WR-R37)
  {
    std::vector<BoxSums> boxes;
    std::int32_t whole = -1;
    for (std::size_t b = 0; b < entries.size(); b++)
    {
      if (entries[b].boxed && ServedTypeOf(entries[b].type) == T)
      {
        BoxSums &s = boxes.emplace_back();
        s.box = static_cast<std::int32_t>(entries.size() + b);
        s.share = BoxShareSlot(entries.size(), b), s.row = &out.rows[b];
        whole = TypeWholeSlot(entries.size(), entries[b].type);
      }
    }
    if (!boxes.empty())
    {
      BoxRowsOf(f, whole, T, ledger, records, boxes);
    }
  }
  return out;
}

std::string V2RowsLine(const V2Rows &rows, std::size_t f)
{
  std::string line = fmt::format("Identification v2 rows (part {}):", f);
  for (std::size_t T = 0; T < kServedTypes; T++)
  {
    const std::int64_t n = rows.entries[T];
    line += fmt::format(" {} ", kServedTypeNames[T]);
    line += (n == 0)   ? std::string("no entry")
            : (n == 1) ? std::string("one entry (the total)")
                       : fmt::format("{} entries, sum within {:.3e} (bar {:.3e})", n,
                                     rows.residual[T], rows.bar[T]);
    line += (T + 1 < kServedTypes) ? "," : ";";
  }
  std::int64_t split = 0, boxed = 0, evaluated = 0, crossing = 0, clipped = 0;
  double largest = 0.0, worst = 0.0, carried = 0.0, clipped_served = 0.0, gap = 0.0;
  for (const V2Row &r : rows.rows)
  {
    boxed += r.word.empty() ? 0 : 1;
    evaluated += (r.boxed && r.word.empty()) ? 1 : 0;
    gap = (r.boxed && r.corrected != 0.0)
              ? std::max(gap, std::abs(r.box_quadrature_gap / r.corrected))
              : gap;  // review C m3
    worst =
        (r.boxed && r.box_bar > 0.0) ? std::max(worst, r.box_residual / r.box_bar) : worst;
    crossing += r.boxed ? r.split_units : 0, carried += r.boxed ? r.crossing_served : 0.0;
    clipped += r.clipped_shares, clipped_served += r.clipped_served;
    split += (r.split_units > 0) ? 1 : 0;
    largest = (r.split_units > 0 && r.corrected != 0.0)
                  ? std::max(largest, std::abs(r.split_energy / r.corrected))
                  : largest;
  }
  return line +
         fmt::format(" rows with split units {} (largest share {:.3e}); boxed rows "
                     "{} (box + complement within {:.3e} of the bar; crossing units {} "
                     "carrying {:.3e} J; shares clipped to [0, 1] {} carrying {:.3e} J; "
                     "the two quadratures of a box's share apart by at most {:.3e} of its "
                     "value); NOT-EVALUATED {}",
                     split, largest, evaluated, worst, crossing, carried, clipped,
                     clipped_served, gap, boxed);
}

}  // namespace palace::identv2
