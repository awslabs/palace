// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2resolution.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <fmt/format.h>
#include "models/identificationv2handover.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2sha256.hpp"
#include "models/identificationv2wiring.hpp"
#include "models/surfaceresponsecoverage.hpp"
#include "models/surfaceresponseresolution.hpp"
#include "utils/communication.hpp"

namespace palace::identv2
{

static_assert(kServedSetTypes == kServedTypes, "the held record's Types are the serving's");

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
      "identification v2 settled test (ruling CN-R5): T "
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
  std::string changed;  // how the served set changed (empty: the same, or not compared)
  constexpr double T = kSettledMaxChangePerDoublingPercent;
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
    // The anchor holds the same served set (ruling CN-R19): by the held records where both
    // are held, else by the digests; the route's digest is no condition. A changed set adds
    // its bound's term to the move (ruling CN-R42), named.
    const ResolutionLevel &anchor = history[reading.anchor];
    // An eigenmode row's own frequency by the same bar T (ruling CN-R37), read first: an
    // eigenfrequency converges at twice the rate of its field's energies, so a mode whose
    // frequency is not settled carries no settled value (and its history may be another
    // mode's); no number is compared.
    const double frequency_per_doubling =
        100.0 * std::abs(level.frequency / anchor.frequency - 1.0) /
        std::log2(level.unknowns / anchor.unknowns);
    if (!(level.unknowns > 0.0) || !(anchor.unknowns > 0.0))
    {
      // A level or an anchor without unknowns has no measure (the review of package 1,
      // MINOR 5): NO-VALUE, no number compared.
      ParticipationIndicator none;
      none.not_evaluated = W::NO_VALUE;
      why = ParticipationConvergenceName(none, bars, problem);
      reading.per_doubling.fill(std::numeric_limits<double>::quiet_NaN());
    }
    else if (std::isfinite(level.frequency) && std::isfinite(anchor.frequency) &&
             !(frequency_per_doubling < kSettledMaxChangePerDoublingPercent))
    {
      why = fmt::format("MOVING: {}", kResolutionFrequencyMoved);
      reading.information = fmt::format(
          "{}: the mode's frequency moved {:.3g} % a doubling since iteration {:d} ({:.9g} "
          "-> {:.9g} GHz)",
          kResolutionFrequencyMoved, frequency_per_doubling, anchor.iteration,
          anchor.frequency, level.frequency);
      reading.per_doubling.fill(std::numeric_limits<double>::quiet_NaN());
    }
    else if (anchor.served_digest.empty() || level.served_digest.empty())
    {
      // A served set not read (an empty digest) is never the same set: two empty digests
      // would compare equal (ruling CN-R32); no number is compared.
      why = fmt::format("MOVING: {}", kResolutionServedSetNotRead);
      reading.information = fmt::format(
          "{}: no served-set record at iteration {:d}", kResolutionServedSetNotRead,
          level.served_digest.empty() ? level.iteration : anchor.iteration);
      reading.per_doubling.fill(std::numeric_limits<double>::quiet_NaN());
    }
    else if (anchor.served_set && level.served_set)
    {
      const ServedSetChange c = CompareServedSets(*anchor.served_set, *level.served_set);
      const auto share = [&](double um) { return 100.0 * um / c.served_um; };
      const int t = level.type;
      const bool typed = t >= 0 && t < static_cast<int>(kServedSetTypes);
      // The term (ruling CN-R42): 100 J / |U| / log2(N / N_anchor), U = p x E_cons at the
      // level; 0 for a zero bound; infinite on a row of no Type or a zero value.
      constexpr double kInf = std::numeric_limits<double>::infinity();
      const double J = typed ? c.bound[t] : kInf;
      const double U = std::abs(level.p[0] * level.served_set->consistent_total);
      reading.served_term =
          (c.same || J == 0.0) ? 0.0
          : (U > 0.0)          ? 100.0 * J / U / std::log2(level.unknowns / anchor.unknowns)
                               : kInf;
      changed = c.same
                    ? ""
                    : fmt::format("the served set changed between iterations {:d} and "
                                  "{:d} (owner records {}; section length entered "
                                  "{:.6g} um ({:.3g} %); left {:.6g} um ({:.3g} %) of "
                                  "{:.6g} um served; the changed pieces' own records "
                                  "{:.3g} J)",
                                  anchor.iteration, level.iteration,
                                  c.owners_changed ? "changed" : "the same", c.entered_um,
                                  share(c.entered_um), c.left_um, share(c.left_um),
                                  c.served_um, typed ? J : std::nan(""));
    }
    else if (anchor.served_digest != level.served_digest)
    {
      changed = fmt::format("the served owners changed between iterations {:d} and {:d}",
                            anchor.iteration, level.iteration);
      reading.served_term = std::numeric_limits<double>::infinity();  // no record: no bound
    }
    if (!(reading.served_term < T))
    {
      why = fmt::format("MOVING: {}", kResolutionOwnersChanged);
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
  // The move plus the served set's term against T in each column (ruling CN-R42).
  const std::string owners_changed = fmt::format("MOVING: {}", kResolutionOwnersChanged);
  if (reading.settled && !changed.empty() &&
      !(std::max(reading.per_doubling[0], reading.per_doubling[1]) + reading.served_term <
        T))
  {
    reading.settled = false;
    why = owners_changed;
  }
  if (!changed.empty())  // the word names the term that kept the row
  {
    reading.information = fmt::format(
        "{}: {}; the move {:.3g} % plus the served set's term {:.3g} % a doubling against "
        "T {:g} %",
        why == owners_changed ? kResolutionOwnersChanged : kResolutionServedSetHeld,
        changed, reading.PrintedPerDoubling(), reading.served_term, T);
  }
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
  // A row the test does not read releases its history's held records (the review of
  // package 1, MAJOR 1): every row of a field holds the field's record (E-10c).
  const auto release = [&row]()
  {
    for (auto &e : row.history)
    {
      e.served_set.reset();
    }
  };
  if (!row.version4_route)
  {
    release();
    return;
  }
  const bool target = row.coverage != CoverageStatusName(CoverageStatus::NOT_TARGET);
  if (!row.reason.empty() || (row.region && !target))
  {
    // Not read: a row with a reason not to be evaluated (NOT-EVALUATED, whatever its m90),
    // a box value that is no target (unchanged). A boxed target row is read (CN-R23).
    row.resolution =
        target ? std::string(ResolutionStatusName(ResolutionStatus::NOT_EVALUATED))
               : row.resolution;
    release();
    return;
  }
  // An eigenmode row's own frequency is read (ruling CN-R37); a driven row's is its key.
  const bool eigenmode = row.problem == "Eigenmode";
  constexpr double kNoFrequency = std::numeric_limits<double>::quiet_NaN();
  std::vector<ResolutionLevel> history;
  for (const auto &e : row.history)
  {
    history.push_back({e.iteration,
                       e.unknowns,
                       {e.p, e.p_corrected_raw_total},
                       e.m90,
                       e.served_digest,
                       e.served_set});
    history.back().frequency = eigenmode ? e.frequency : kNoFrequency;
  }
  const ResolutionReading reading =
      ReadResolution({row.iteration,
                      static_cast<double>(row.unknowns),
                      {row.p_corrected, row.p_corrected_raw_total},
                      row.m90,
                      row.served_digest,
                      row.served_set,
                      ServedSetTypeOf(row.type),
                      eigenmode ? row.frequency : kNoFrequency},
                     history, row.problem, first_level);
  // The anchor only moves forward: a record older than it is never read again (CN-R20).
  for (int j = 0; j < reading.anchor; j++)
  {
    row.history[j].served_set.reset();
  }
  row.per_doubling = reading.PrintedPerDoubling();
  row.convergence = reading.convergence;
  if (target)
  {
    row.resolution = reading.resolution;
  }
  row.resolution_information = reading.information;
  // Both columns' moves when their printed forms differ (the review of package 1, MINOR 2;
  // CN-R8 Q2): the row's per_doubling is the larger.
  const std::string g_cons = fmt::format("{:.3g}", reading.per_doubling[0]),
                    g_raw = fmt::format("{:.3g}", reading.per_doubling[1]);
  if (std::isfinite(reading.per_doubling[0]) && std::isfinite(reading.per_doubling[1]) &&
      g_cons != g_raw)
  {
    row.resolution_information +=
        (row.resolution_information.empty() ? "" : "; ") +
        fmt::format("moves a doubling: {} % over E_cons and {} % over E_raw", g_cons,
                    g_raw);
  }
  if (row.region)  // its m90 is its Type's over the whole device (CN-R23)
  {
    row.resolution_information += (row.resolution_information.empty() ? "" : "; ") +
                                  std::string(kResolutionBoxWallsNote);
  }
  row.resolution_read = true;
}

void FollowUnmatchedModes(std::map<int, ParticipationModeJoin> &joins,
                          const std::vector<ParticipationModeSignature> &previous,
                          const std::vector<ParticipationModeSignature> &current,
                          const std::vector<SurfaceParticipationRow> &rows)
{
  if (std::none_of(rows.begin(), rows.end(),
                   [](const SurfaceParticipationRow &r) { return r.version4_route; }))
  {
    return;  // the old route's table: its rule alone
  }
  // The table's own overlap of two fingerprints: its join of the one pair.
  auto Overlap =
      [](const ParticipationModeSignature &p, const ParticipationModeSignature &c)
  { return MatchParticipationModes({p}, {c}).begin()->second.overlap; };
  std::set<int> taken;  // the previous modes the rule joined
  for (const auto &entry : joins)
  {
    if (entry.second.joined)
    {
      taken.insert(entry.second.nearest);
    }
  }
  auto Passes =
      [&](const ParticipationModeSignature &p, const ParticipationModeSignature &c)
  { return Overlap(p, c) >= kParticipationModeMinOverlap; };
  // Every follow is decided against the rule's joins alone, then applied.
  std::vector<std::pair<std::size_t, std::size_t>> follow;  // (current, previous)
  for (std::size_t m = 0; m < current.size(); m++)
  {
    std::size_t passing = 0, j = previous.size();
    for (std::size_t k = 0; k < previous.size(); k++)
    {
      if (Passes(previous[k], current[m]))
      {
        passing++, j = k;
      }
    }
    const auto join = joins.find(current[m].point);
    if (join == joins.end() || join->second.joined || passing != 1 ||
        taken.count(previous[j].point) > 0 ||
        std::count_if(current.begin(), current.end(),
                      [&](const auto &c) { return Passes(previous[j], c); }) != 1)
    {
      continue;
    }
    follow.emplace_back(m, j);
  }
  for (const auto &[m, j] : follow)
  {
    auto &join = joins.at(current[m].point);
    join.nearest = previous[j].point, join.nearest_frequency = previous[j].frequency;
    join.overlap = Overlap(previous[j], current[m]);
    join.joined = true;  // `failed` keeps the rule's reason (printed beside the join)
  }
}

std::string RouteDigest(const ServingRoute &route)
{
  std::string bytes = PackHandOver(route.handover.Whole());
  bytes.append(reinterpret_cast<const char *>(route.owner_row.data()),
               route.owner_row.size() * sizeof(std::int64_t));
  return StationSha256Hex(bytes);
}

std::size_t ServedSetRecord::Intervals() const
{
  std::size_t n = 0;
  for (const auto &[key, union_] : sections)
  {
    n += union_.size();
  }
  return n;
}

std::size_t ServedSetRecord::Bytes() const
{
  std::size_t n = sizeof(*this) + digest.capacity();
  for (const auto &o : owners)
  {
    n += sizeof(o) + std::get<4>(o).capacity();
  }
  for (const auto &[key, union_] : sections)
  {
    n += sizeof(key) + std::get<2>(key).capacity() + 64 +  // a map node's links
         union_.capacity() * sizeof(union_[0]);
  }
  // The weights (ruling CN-R42): a map node a key, its key copied; the runs as served.
  for (const auto &[key, w] : owner_weight)
  {
    n += sizeof(key) + std::get<4>(key).capacity() + 64 + sizeof(w);
  }
  for (const auto &[key, runs] : section_runs)
  {
    n += sizeof(key) + std::get<2>(key).capacity() + 64 + runs.capacity() * sizeof(runs[0]);
  }
  return n;
}

int ServedSetTypeOf(const std::string &type)
{
  return (type == "SA") ? 0 : (type == "MS") ? 1 : (type == "MA") ? 2 : -1;
}

namespace
{

using Union = std::vector<std::array<double, 2>>;

double LengthOf(const Union &u)
{
  double n = 0.0;
  for (const auto &[lo, hi] : u)
  {
    n += hi - lo;
  }
  return n;
}

// The length of the intersection of two ascending disjoint unions.
double CommonLength(const Union &a, const Union &b)
{
  double n = 0.0;
  for (std::size_t i = 0, j = 0; i < a.size() && j < b.size();)
  {
    n += std::max(0.0, std::min(a[i][1], b[j][1]) - std::max(a[i][0], b[j][0]));
    (a[i][1] < b[j][1]) ? i++ : j++;
  }
  return n;
}

// The pieces of the ascending disjoint union a that b does not cover, each longer than q
// (ruling CN-R42: a piece within q R has no record).
Union Uncovered(const Union &a, const Union &b, double q)
{
  Union out;
  std::size_t j = 0;
  for (const auto &[lo, hi] : a)
  {
    double at = lo;
    for (; j < b.size() && b[j][1] <= lo; j++)
    {
    }
    for (std::size_t k = j; k < b.size() && b[k][0] < hi; k++)
    {
      if (b[k][0] - at > q)
      {
        out.push_back({at, b[k][0]});
      }
      at = std::max(at, b[k][1]);
    }
    if (hi - at > q)
    {
      out.push_back({at, hi});
    }
  }
  return out;
}

// Adds to `bound` the weight of every held run or run's piece that overlaps a piece; the
// overlapping pieces of one run add at most that run's whole weight (by Type).
void AddOverlapping(ServedSetWeight &bound, const std::vector<ServedSetRun> &runs,
                    const Union &pieces)
{
  std::map<std::int64_t, std::array<ServedSetWeight, 2>> of_run;  // the sum, the whole
  for (const auto &run : runs)
  {
    const bool overlaps =
        std::any_of(pieces.begin(), pieces.end(), [&run](const auto &x)
                    { return std::min(run.s[1], x[1]) - std::max(run.s[0], x[0]) > 0.0; });
    auto &into = (run.run >= 0) ? of_run[run.run] : of_run[-1];
    into[1] = run.whole;
    for (std::size_t t = 0; overlaps && t < bound.size(); t++)
    {
      (run.run >= 0 ? into[0][t] : bound[t]) += run.weight[t];
    }
  }
  for (const auto &[index, x] : of_run)
  {
    for (std::size_t t = 0; index >= 0 && t < bound.size(); t++)
    {
      bound[t] += std::min(x[0][t], x[1][t]);
    }
  }
}

}  // namespace

ServedSetChange CompareServedSets(const ServedSetRecord &anchor,
                                  const ServedSetRecord &level)
{
  ServedSetChange c;
  c.owners_changed = anchor.owners != level.owners;
  // The bound (ruling CN-R42): the owner records entering or leaving, whole.
  const auto add = [&c](const ServedSetWeight &w)
  {
    for (std::size_t t = 0; t < w.size(); t++)
    {
      c.bound[t] += w[t];
    }
  };
  for (const auto &[x, y] : {std::pair{&anchor, &level}, std::pair{&level, &anchor}})
  {
    for (const auto &[key, w] : x->owner_weight)
    {
      if (!y->owner_weight.count(key))
      {
        add(w);
      }
    }
  }
  const double q = std::max(anchor.q_s, level.q_s);
  std::set<ServedSetRecord::SectionKey> keys;
  for (const auto *r : {&anchor, &level})
  {
    for (const auto &[key, u] : r->sections)
    {
      keys.insert(key);
    }
  }
  const Union none;
  const std::vector<ServedSetRun> no_runs;
  for (const auto &key : keys)
  {
    const auto ia = anchor.sections.find(key), ib = level.sections.find(key);
    const Union &a = (ia == anchor.sections.end()) ? none : ia->second;
    const Union &b = (ib == level.sections.end()) ? none : ib->second;
    const bool same =
        a.size() == b.size() &&
        std::equal(a.begin(), a.end(), b.begin(), [q](const auto &x, const auto &y)
                   { return std::abs(x[0] - y[0]) <= q && std::abs(x[1] - y[1]) <= q; });
    c.served_um += LengthOf(b) * level.to_um;
    if (!same)
    {
      const double common = CommonLength(a, b);
      c.entered_um += (LengthOf(b) - common) * level.to_um;
      c.left_um += (LengthOf(a) - common) * anchor.to_um;
      c.same = false;
      // The runs of each level overlapping a piece that left or entered (CN-R42).
      const auto ra = anchor.section_runs.find(key), rb = level.section_runs.find(key);
      AddOverlapping(c.bound, ra == anchor.section_runs.end() ? no_runs : ra->second,
                     Uncovered(a, b, q));
      AddOverlapping(c.bound, rb == level.section_runs.end() ? no_runs : rb->second,
                     Uncovered(b, a, q));
    }
  }
  c.same = c.same && !c.owners_changed;
  return c;
}

namespace
{

// The union of intervals (any order): ascending, disjoint, two touching within q joined.
void MergeUnion(Union &u, double q)
{
  std::sort(u.begin(), u.end());
  Union out;
  for (const auto &x : u)
  {
    if (!out.empty() && x[0] <= out.back()[1] + q)
    {
      out.back()[1] = std::max(out.back()[1], x[1]);
      continue;
    }
    out.push_back(x);
  }
  u = std::move(out);
}

// A served run's held pieces of places: per piece [start, end] (the run's places_s, the
// last ending at s_hi) its weight by Type, |S_kT| of its cautious served sums plus the
// record's |thin_T| x |S_kT| / |served_T| (the run's thin by the piece's served share);
// each piece carries its run's index and whole weight |served| + |thin|, the cap of its
// changed pieces (AddOverlapping). Empty (the run held whole) where the sums are not one a
// piece of the run, not finite, or a Type's thin has no served value to share it.
std::vector<ServedSetRun>
HeldPiecesOf(const StationRun &run, std::int64_t index, const OwnerRecord &o,
             const std::vector<std::array<double, kServedTypes>> &sums)
{
  const auto &starts = run.places_s;
  bool shared = starts.size() >= 2 && sums.size() == starts.size();
  ServedSetWeight whole{};
  for (std::size_t t = 0; t < whole.size(); t++)
  {
    whole[t] = std::abs(o.served[t]) + std::abs(o.thin[t]);
    shared = shared && std::isfinite(whole[t]) && (o.served[t] != 0.0 || o.thin[t] == 0.0);
    for (const auto &x : sums)
    {
      shared = shared && std::isfinite(x[t]);
    }
  }
  std::vector<ServedSetRun> out;
  for (std::size_t k = 0; shared && k < sums.size(); k++)
  {
    ServedSetRun &piece = out.emplace_back();
    piece.s = {starts[k], (k + 1 < starts.size()) ? starts[k + 1] : run.s_hi};
    piece.run = index, piece.whole = whole;
    for (std::size_t t = 0; t < whole.size(); t++)
    {
      const double served = std::abs(o.served[t]), s_k = std::abs(sums[k][t]);
      piece.weight[t] = s_k + ((served > 0.0) ? std::abs(o.thin[t]) * (s_k / served) : 0.0);
    }
  }
  return out;
}

std::string RecordDigest(const ServedSetRecord &r)
{
  std::string bytes;
  for (const auto &[owner, row, tier, by, word] : r.owners)
  {
    bytes += fmt::format("O {:d} {:d} {:d} {:d} {}\n", owner, row, tier, by, word);
  }
  for (const auto &[key, u] : r.sections)
  {
    const auto &[stretch, by, word] = key;
    for (const auto &[lo, hi] : u)
    {
      bytes += fmt::format("S {:d} {:d} {} {:.17g} {:.17g}\n", stretch, by, word, lo, hi);
    }
  }
  return StationSha256Hex(bytes);
}

}  // namespace

std::shared_ptr<const ServedSetRecord> ServedSetRecordOf(const ServingRoute &route,
                                                         const ServedSolve &solve,
                                                         std::int32_t field, MPI_Comm comm)
{
  if (!route.root)
  {
    throw std::logic_error("identification v2 resolution: the served set's record reads "
                           "the route's root (its R, its handed owners' tiers)");
  }
  // The runs' ends are in the station file's unit: the root's (identification) unit times
  // the handed stations' length_scale (identificationv2servingcells.cpp reads them so).
  const double k = route.root->stations.length_scale;
  if (!(k > 0.0) || !std::isfinite(k))
  {
    throw std::logic_error("identification v2 resolution: the handed stations' length "
                           "scale is not positive and finite");
  }
  auto r = std::make_shared<ServedSetRecord>();
  r->q_s = kServedSetEndToleranceR * route.root->R * k, r->to_um = route.root->to_um / k;
  std::map<std::int64_t, int> tier;
  for (const auto &o : route.root->handed.owners)
  {
    tier[o.owner] = o.tier;
  }
  std::size_t held_pieces = 0;
  for (std::size_t i = 0; i < solve.records.size(); i++)
  {
    const ServedRecord &served = solve.records[i];
    const OwnerRecord &o = served.record;
    if (o.field.field != field)
    {
      continue;
    }
    // The record's weight by Type (ruling CN-R42): |served| + |thin|, a bound of its
    // signed served - thin.
    const auto add = [&o](ServedSetWeight &w)
    {
      for (std::size_t t = 0; t < w.size(); t++)
      {
        w[t] += std::abs(o.served[t]) + std::abs(o.thin[t]);
      }
    };
    const int by = static_cast<int>(o.by);
    if (served.run < 0)
    {
      const auto t = tier.find(o.owner);
      r->owners.emplace_back(o.owner, o.row, t == tier.end() ? 0 : t->second, by, o.word);
      add(r->owner_weight[r->owners.back()]);
      continue;
    }
    const StationRun &run =
        route.handover.Whole().runs.at(static_cast<std::size_t>(served.run));
    r->sections[{run.stretch, by, o.word}].push_back({run.s_lo, run.s_hi});
    auto &runs = r->section_runs[{run.stretch, by, o.word}];
    // A run of two pieces of places or more is held as its pieces, each with its weight.
    const auto sums = solve.places_pieces.find(i);
    auto pieces = (sums == solve.places_pieces.end() || o.by == ServedBy::kRaw)
                      ? std::vector<ServedSetRun>{}
                      : HeldPiecesOf(run, served.run, o, sums->second);
    held_pieces += pieces.size();
    if (!pieces.empty())
    {
      runs.insert(runs.end(), pieces.begin(), pieces.end());
      continue;
    }
    runs.push_back({{run.s_lo, run.s_hi}, {}});
    add(runs.back().weight);
  }
  for (const auto &part : solve.parts)
  {
    if (part.totals.field.field == field)
    {
      r->near_edge = part.totals.near_edge;
      r->consistent_total = part.totals.consistent_total;
    }
  }
  std::sort(r->owners.begin(), r->owners.end());
  // One record an owner key (the review of package 1, MINOR 4): a repeated key would be
  // weighed once by its map and compared as a multiset.
  if (std::adjacent_find(r->owners.begin(), r->owners.end()) != r->owners.end())
  {
    throw std::logic_error("identification v2 resolution: the served set's record holds an "
                           "owner key twice (one record an owner)");
  }
  for (auto &[key, u] : r->sections)
  {
    MergeUnion(u, r->q_s);
  }
  r->digest = RecordDigest(*r);
  Mpi::Print(
      comm,
      "Identification v2 resolution, the served set's held record of part {:d}: {:d} "
      "owner records, {:d} section intervals, {:d} held pieces of places, {:d} B\n",
      field, r->owners.size(), r->Intervals(), held_pieces, r->Bytes());
  return r;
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
  out["ServedSetEndToleranceR"] = Constant(kServedSetEndToleranceR, "rule");
  out["ServedSetBound"] =
      "derived, no constant: where the served set changed, the changed pieces' own "
      "records (|served| + |thin| of the Type: the owner records entering or leaving; the "
      "held runs of both levels, a run of two pieces of places or more by its pieces, "
      "overlapping a piece that entered or left, longer than ServedSetEndToleranceR; a "
      "piece's served part the whole station sums of the sub-intervals it overlaps, its "
      "thin the run's by that share, the changed pieces of one run at most the run's "
      "whole weight) over the row's |U| a doubling, added to the move against "
      "MaxChangePerDoublingPercent";
  out["RouteDigest"] = route_digest;
  return out;
}

}  // namespace palace::identv2
