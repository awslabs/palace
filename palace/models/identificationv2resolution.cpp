// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2resolution.hpp"

#include <algorithm>
#include <cmath>
#include <tuple>
#include <fmt/format.h>
#include "models/identificationv2handover.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2sha256.hpp"
#include "models/surfaceresponsecoverage.hpp"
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

void ReadRowResolution(SurfaceParticipationRow &row, bool first_level)
{
  if (!row.version4_route)
  {
    return;
  }
  const bool target = row.coverage != CoverageStatusName(CoverageStatus::NOT_TARGET);
  if (row.region || !row.reason.empty())
  {
    // Not read (a box value; a boxed target entry): NOT-EVALUATED, whatever its m90.
    row.resolution =
        target ? std::string(ResolutionStatusName(ResolutionStatus::NOT_EVALUATED))
               : row.resolution;
    return;
  }
  std::vector<ResolutionLevel> history;
  for (const auto &e : row.history)
  {
    history.push_back({e.iteration,
                       e.unknowns,
                       {e.p, e.p_corrected_raw_total},
                       e.m90,
                       e.route_digest,
                       e.served_digest});
  }
  const ResolutionReading reading =
      ReadResolution({row.iteration,
                      static_cast<double>(row.unknowns),
                      {row.p_corrected, row.p_corrected_raw_total},
                      row.m90,
                      row.route_digest,
                      row.served_digest},
                     history, row.problem, first_level);
  row.per_doubling = reading.PrintedPerDoubling();
  row.convergence = reading.convergence;
  if (target)
  {
    row.resolution = reading.resolution;
  }
  row.resolution_information = reading.information;
  row.resolution_read = true;
}

std::string RouteDigest(const ServingRoute &route)
{
  std::string bytes = PackHandOver(route.handover);
  bytes.append(reinterpret_cast<const char *>(route.owner_row.data()),
               route.owner_row.size() * sizeof(std::int64_t));
  return StationSha256Hex(bytes);
}

std::string ServedSetDigest(const ServedSolve &solve, std::int32_t field)
{
  std::vector<std::tuple<std::int64_t, std::int64_t, std::int64_t, int, std::string>> set;
  for (const auto &served : solve.records)
  {
    const OwnerRecord &r = served.record;
    if (r.field.field == field)
    {
      set.emplace_back(r.owner, r.row, served.run, static_cast<int>(r.by), r.word);
    }
  }
  std::sort(set.begin(), set.end());
  std::string bytes;
  for (const auto &[owner, row, run, by, word] : set)
  {
    bytes += fmt::format("{:d} {:d} {:d} {:d} {}\n", owner, row, run, by, word);
  }
  return StationSha256Hex(bytes);
}

nlohmann::json ResolutionMetadata(const std::string &route_digest)
{
  const auto Constant = [](double value, const char *basis)
  { return nlohmann::json{{"Value", value}, {"Basis", basis}}; };
  nlohmann::json out;
  out["Test"] = "settled under adaptive refinement (working definition D1w; both columns)";
  out["Tag"] = "INTERIM";
  out["MaxChangePerDoublingPercent"] =
      Constant(kSettledMaxChangePerDoublingPercent,
               "measured on six electrostatic adaptive ladders of the reference route");
  out["MinUnknownsRatio"] = Constant(kSettledMinUnknownsRatio, "rule");
  out["MaxWallsRatio"] = Constant(kSettledMaxWallsRatio, "rule");
  out["WallsQuantile"] = Constant(kWallsQuantile, "rule");
  out["RouteDigest"] = route_digest;
  return out;
}

}  // namespace palace::identv2
