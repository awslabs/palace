// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2resolution.hpp"

#include <algorithm>
#include <cmath>
#include <fmt/format.h>
#include "models/surfaceresponseresolution.hpp"

namespace palace::identv2
{

double ResolutionReading::PrintedPerDoubling() const
{
  if (!std::isfinite(per_doubling[0]) || !std::isfinite(per_doubling[1]))
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return std::max(per_doubling[0], per_doubling[1]);
}

ParticipationVerdictBars SettledTestBars()
{
  constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
  ParticipationVerdictBars bars;
  bars.min_unknowns_ratio = kSettledMinUnknownsRatio;
  bars.max_census_ratio = kSettledMaxWallsRatio;
  bars.max_change_per_doubling = kSettledMaxChangePerDoublingPercent;
  bars.census_bar = {kNaN, kNaN, kNaN, kNaN};  // no element-size bar (CN-R5)
  bars.under_resolved_factor = 1.0;            // no UNDER word: never read
  bars.tested_problems = {"Electrostatic"};
  bars.tested_scopes = {"Type"};
  bars.built_in = true;
  bars.interim = true;
  bars.source = "models/identificationv2resolution.hpp";
  bars.provenance =
      "identification v2 settled test (lane idv2-census, ruling CN-R5): T "
      "measured on six electrostatic adaptive ladders of the reference route; "
      "G, F and q rules; interim until re-measured on the product's route";
  return bars;
}

ResolutionReading ReadResolution(const ResolutionLevel &level,
                                 const std::vector<ResolutionLevel> &history,
                                 const std::string &problem, bool first_level)
{
  using W = ParticipationNotEvaluated;
  const ParticipationVerdictBars bars = SettledTestBars();
  ResolutionReading reading;
  std::array<ParticipationIndicator, 2> indicators;
  for (std::size_t c = 0; c < indicators.size(); c++)
  {
    std::vector<ParticipationHistoryEntry> column;
    column.reserve(history.size());
    for (const auto &earlier : history)
    {
      column.push_back({earlier.unknowns, earlier.p[c], earlier.m90_wall});
    }
    indicators[c] = ComputeParticipationIndicator(level.p[c], level.m90_wall,
                                                  level.unknowns, column, bars);
    reading.per_doubling[c] = indicators[c].per_doubling;
  }
  // The anchor reads the unknowns only: the same in both columns.
  reading.anchor = indicators[0].anchor;
  std::string why;
  if (history.empty() && !first_level)
  {
    why = "MOVING: UNMATCHED";  // the row had no row at the previous level
  }
  else if (history.empty())
  {
    reading.information = kResolutionOneMeshSentence;
  }
  else if (reading.anchor >= 0)
  {
    // The anchor names the same owners only with both digests equal (addendum A4, B2).
    const ResolutionLevel &anchor = history[reading.anchor];
    const char *changed = anchor.route_digest != level.route_digest ? "the identification"
                          : anchor.served_digest != level.served_digest
                              ? "the served owners"
                              : nullptr;
    if (changed)
    {
      why = fmt::format("MOVING: {}", kResolutionOwnersChanged);
      reading.information =
          fmt::format("{}: {} changed between iterations {:d} and {:d}",
                      kResolutionOwnersChanged, changed, anchor.iteration, level.iteration);
      reading.per_doubling.fill(std::numeric_limits<double>::quiet_NaN());
    }
  }
  // A reason of a column not read comes before a plain MOVING; the walls not read at either
  // level are named apart from walls read and not refined (ruling CN-R8 Q3).
  for (std::size_t c = 0; c < indicators.size() && why.empty(); c++)
  {
    if (!indicators[c].settled && indicators[c].not_evaluated != W::NONE)
    {
      const bool walls_not_read =
          indicators[c].not_evaluated == W::CELL_NOT_REFINED &&
          (std::isnan(level.m90_wall) || std::isnan(history[reading.anchor].m90_wall));
      why = walls_not_read ? fmt::format("MOVING: {}", kResolutionWallsNotRead)
                           : ParticipationConvergenceName(indicators[c], bars, problem);
    }
  }
  reading.settled = why.empty() && indicators[0].settled && indicators[1].settled;
  if (why.empty() && !reading.settled)
  {
    why = "MOVING";
  }
  reading.convergence =
      reading.settled ? ParticipationConvergenceName(indicators[0], bars, problem) : why;
  reading.resolution = reading.settled
                           ? std::string(ResolutionStatusName(ResolutionStatus::RESOLVED)) +
                                 bars.WordSuffix(problem)
                           : std::string(ResolutionStatusName(ResolutionStatus::MARGINAL));
  return reading;
}

}  // namespace palace::identv2
