// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2placespieces.hpp"

#include <algorithm>
#include <string>
#include <utility>
#include <fmt/format.h>
#include "models/identificationv2maxwelltotals.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

std::vector<std::array<double, kServedTypes>> PlacesPieceSums(const StretchApplication &app,
                                                              const StretchStations &at,
                                                              const SectionStretch &s,
                                                              std::size_t f)
{
  const auto &st = at.stations;
  const auto &starts = s.places_xi;
  const auto &b = at.breakpoints;
  if (starts.size() < 2 || !app.fallback.empty() || f >= app.sums.size() ||
      app.sums[f][0].empty() || st.empty() || app.stations.size() != st.size() ||
      b.size() < 2)
  {
    return {};
  }
  for (const StationRecord &record : app.stations)
  {
    if (record.clipped || record.fields.size() <= f)
    {
      return {};
    }
  }
  // Each sub-interval's station sum (set 0, in station order).
  std::vector<std::array<double, kServedTypes>> unit(b.size() - 1,
                                                     std::array<double, kServedTypes>{});
  for (std::size_t j = 0; j < st.size(); j++)
  {
    if (st[j].set != 0)
    {
      continue;
    }
    if (st[j].interval >= unit.size())
    {
      return {};
    }
    const std::size_t k = st[j].interval;
    for (const TypeEnergy &e : app.stations[j].fields[f].energies)
    {
      for (std::size_t t = 0; t < kServedTypes; t++)
      {
        if (e.type == kServedTypeNames[t])
        {
          unit[k][t] += st[j].weight * e.energy;
        }
      }
    }
  }
  // Each piece: the whole sum of every sub-interval it overlaps (a sub-interval straddling
  // a piece's start in both pieces).
  std::vector<std::array<double, kServedTypes>> out(starts.size(),
                                                    std::array<double, kServedTypes>{});
  for (std::size_t k = 0; k < starts.size(); k++)
  {
    const double lo = starts[k], hi = (k + 1 < starts.size()) ? starts[k + 1] : s.xi1;
    for (std::size_t i = 0; i < unit.size(); i++)
    {
      if (!(std::min(b[i + 1], hi) - std::max(b[i], lo) > 0.0))
      {
        continue;
      }
      for (std::size_t t = 0; t < kServedTypes; t++)
      {
        out[k][t] += unit[i][t];
      }
    }
  }
  return out;
}

void PlacesPieceCensus::Record(const SectionPass &pass)
{
  for (const StretchApplication &app : pass.applications)
  {
    const SectionStretch &s = pass.stretches.at(app.stretch);
    for (std::size_t f = 0; f < app.sums.size(); f++)
    {
      const auto sums = PlacesPieceSums(app, pass.stations.at(app.stretch), s, f);
      if (sums.empty())
      {
        continue;
      }
      // The run's index (the unit of a section: its records' run), the part, the pieces.
      mine.insert(mine.end(), {static_cast<double>(s.owner), static_cast<double>(f),
                               static_cast<double>(sums.size())});
      for (const auto &x : sums)
      {
        mine.insert(mine.end(), x.begin(), x.end());
      }
    }
  }
}

std::map<std::size_t, std::vector<std::array<double, kServedTypes>>>
PlacesPieceCensus::SumsOf(const std::vector<ServedRecord> &records) const
{
  using Sums = std::vector<std::array<double, kServedTypes>>;
  std::array<double, 2> held = {static_cast<double>(mine.size()),
                                static_cast<double>(mine.size())};
  Mpi::GlobalSum(1, &held[0], comm);
  Mpi::GlobalMax(1, &held[1], comm);
  const auto all = Mpi::GatherLarge(mine, 0, comm);
  std::map<std::pair<std::int64_t, std::int64_t>, Sums> by_key;
  std::string error;
  std::size_t pieces = 0;
  for (std::size_t k = 0; k < all.size() && error.empty();)
  {
    const auto n = (k + 3 <= all.size()) ? static_cast<std::size_t>(all[k + 2]) : 0;
    if (n < 2 || k + 3 + n * kServedTypes > all.size())
    {
      error = "the pieces of places: a run's record is cut short";
      break;
    }
    const std::pair<std::int64_t, std::int64_t> key = {
        static_cast<std::int64_t>(all[k]), static_cast<std::int64_t>(all[k + 1])};
    Sums x(n);
    for (std::size_t i = 0; i < n; i++)
    {
      std::copy_n(all.begin() + std::ptrdiff_t(k + 3 + i * kServedTypes), kServedTypes,
                  x[i].begin());
    }
    pieces += n;
    if (!by_key.emplace(key, std::move(x)).second)
    {
      error = fmt::format("the pieces of places: run {} at part {} recorded twice",
                          key.first, key.second);
    }
    k += 3 + n * kServedTypes;
  }
  StopOnAnyRank(comm, error);
  std::map<std::size_t, Sums> out;
  for (std::size_t i = 0; i < records.size(); i++)
  {
    const ServedRecord &r = records[i];
    const FieldPart &fp = r.record.field;
    if (r.run < 0 || (fp.part != 0 && fp.part != kFieldPartWhole))
    {
      continue;
    }
    if (fp.part == 0)
    {
      const auto it = by_key.find({r.run, fp.field});
      if (it != by_key.end())
      {
        out.emplace(i, it->second);
      }
      continue;
    }
    const auto re = by_key.find({r.run, 2 * std::int64_t{fp.field}});
    const auto im = by_key.find({r.run, 2 * std::int64_t{fp.field} + 1});
    if (re == by_key.end() || im == by_key.end() || re->second.size() != im->second.size())
    {
      continue;
    }
    Sums x(re->second.size());
    for (std::size_t k = 0; k < x.size(); k++)
    {
      for (std::size_t t = 0; t < kServedTypes; t++)
      {
        x[k][t] = MaxwellWhole(re->second[k][t], im->second[k][t]);
      }
    }
    out.emplace(i, std::move(x));
  }
  Mpi::Print(comm,
             "Identification v2 resolution, the section runs' pieces of places: {:d} runs "
             "and parts of two pieces or more, {:d} pieces; {:.0f} B over the ranks, at "
             "most {:.0f} B on a rank\n",
             by_key.size(), pieces, 8.0 * held[0], 8.0 * held[1]);
  return out;
}

}  // namespace palace::identv2
