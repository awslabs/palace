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

// The words of the labels below 0 (contract 4): P4's (OUTSIDE has none) and the serving's
// classes (servingcells.hpp).
constexpr std::array<std::pair<std::int32_t, const char *>, 15> kLabelWords = {
    {{owners::kPartOutside, ""},
     {owners::kPartUncertified, "UNCERTIFIED"},
     {owners::kLabelRawStationCheck, "RAW-STATION-CHECK"},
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

// A label P4's samples carry and the serving keeps as it is (L3's labels compared one by
// one): OUTSIDE, UNCERTIFIED and P4's raw causes; never the face, CURVED or DEGENERATE
// (areas without samples).
bool KeptFromP4(std::int32_t c)
{
  return c == owners::kPartOutside || c == owners::kPartUncertified ||
         c == owners::kLabelRawStationCheck || c == owners::kLabelRawOpenFace ||
         c == owners::kLabelRawPartition || c == owners::kLabelRawKeyTie;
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
        OwnerRecord &o = records[static_cast<std::size_t>(label)].record;
        o.thin[T] = theta;
        if (RecordServed(o))  // THE REPLACEMENT FORM (WR-R2 Q4 (A))
        {
          corrected.push_back(-theta), corrected.push_back(o.served[T]);
          by[static_cast<std::size_t>(o.by)].push_back(theta);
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

}  // namespace palace::identv2
