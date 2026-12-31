// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingenergies.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <fmt/format.h>
#include "utils/communication.hpp"
#include "utils/memoryreporting.hpp"
#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace palace::identv2
{

namespace
{

constexpr const char *kPlanSite = "the serving plan";
// A point within this share of a length of another IS that point: a run's end at a node
// (ChainStretch: within 1e-12 L of the node's arclength).
constexpr double kSameNodeRelative = 1.0e-12;

[[noreturn]] void PlanDefect(const std::string &what)
{
  throw std::logic_error(std::string(kPlanSite) + ": " + what);
}

bool SameBits(double a, double b)
{
  return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// One candidate's mapped own stretch in the build frame: the wiring's map in plan
// (MappedStretchOf) at the build's z0 (the owner's sheet z_m maps to z0 by H2), x y z a
// point, its pieces that meet end to end joined into one chain (JoinedStretch).
std::vector<std::vector<double>>
MappedStretch3D(const PlacedFrame &placed,
                const std::vector<std::vector<std::array<double, 2>>> &S_um)
{
  std::vector<std::vector<double>> out;
  for (const auto &polyline : MappedStretchOf(placed, S_um))
  {
    auto &line = out.emplace_back();
    for (const auto &p : polyline)
    {
      line.insert(line.end(), {p[0], p[1], placed.z0});
    }
  }
  return JoinedStretch(std::move(out));
}

// The point of a kept chain at kept arclength s (identification units; a loop's s in [0,
// 2 L)), interpolated on its piece, and the nodes strictly inside (s_lo, s_hi): THE RUN'S
// OWN STRETCH of the chain in P1's canonical sense, x y z a point scaled by to_um.
std::vector<double> ChainStretch(const owners::KeptChain &c, double s_lo, double s_hi,
                                 double to_um)
{
  const std::size_t n = c.x.size();
  const double L = c.length;
  if (n < 2 || !(s_lo < s_hi) || (!c.closed && (s_lo < 0.0 || s_hi > L)) ||
      (c.closed && (s_lo < -L || s_hi > 2.0 * L)))
  {
    PlanDefect(fmt::format("a run's span [{:.17g}, {:.17g}] is not on its chain of length "
                           "{:.17g} (closed {})",
                           s_lo, s_hi, L, c.closed));
  }
  if (c.closed && s_lo < 0.0)
  {
    s_lo += L, s_hi += L;  // a loop's s - L (the station list's form)
  }
  // Node j of turn k at kept arclength k L + xi[j]; on a loop the closing piece ends at
  // node 0 of the next turn.
  const std::size_t turns = c.closed ? 3 : 1;
  std::vector<double> at;
  std::vector<const Point3 *> node;
  for (std::size_t k = 0; k < turns; k++)
  {
    for (std::size_t j = 0; j < n; j++)
    {
      at.push_back(static_cast<double>(k) * L + c.xi[j]), node.push_back(&c.x[j]);
    }
  }
  // An end within kSameNodeRelative L of a node's arclength IS that node (the run's s, the
  // hand-over's, differs from the kept arclength by rounding): no zero-length or residue
  // piece, whose tangent would be 0 / 0 or meaningless at a station (the chip run's
  // FrameOfStation stop).
  const auto snapped = [&](double s)
  {
    const auto j = std::lower_bound(at.begin(), at.end(), s - kSameNodeRelative * L);
    return (j != at.end() && std::abs(*j - s) <= kSameNodeRelative * L) ? *j : s;
  };
  if (snapped(s_lo) < snapped(s_hi))
  {
    s_lo = snapped(s_lo), s_hi = snapped(s_hi);
  }
  std::vector<double> out;
  const auto put = [&](const Point3 &p)
  { out.insert(out.end(), {p[0] * to_um, p[1] * to_um, p[2] * to_um}); };
  const auto point_at = [&](double s)
  {
    const auto i = static_cast<std::size_t>(std::clamp<std::ptrdiff_t>(
        std::upper_bound(at.begin(), at.end(), s) - at.begin() - 1, 0,
        static_cast<std::ptrdiff_t>(at.size()) - 2));
    if (s == at[i + 1])
    {
      return *node[i + 1];  // a node: exactly
    }
    const double u = (s - at[i]) / (at[i + 1] - at[i]);
    Point3 p;
    for (int d = 0; d < 3; d++)
    {
      p[d] = (*node[i])[d] + u * ((*node[i + 1])[d] - (*node[i])[d]);
    }
    return p;
  };
  put(point_at(s_lo));
  for (std::size_t i = 0; i < at.size(); i++)
  {
    if (at[i] > s_lo && at[i] < s_hi)
    {
      put(*node[i]);
    }
  }
  put(point_at(s_hi));
  return out;
}

// THE RUNS' STATIONS (L2): each handed station lies in exactly one run of its (claim kind,
// stretch), the run whose [s_lo, s_hi] holds its cell (the runs of a stretch disjoint); per
// run its stations' count and length (pm), its chain, effective side and sheet side (every
// station of a run alike), and every run holds a station.
struct RunFacts
{
  std::int64_t stations = 0, pm = 0;
  std::int32_t chain = -1;
  int effective_side = 0, substrate_side = 0;
};

std::vector<RunFacts> RunsOfStations(const HandOver &h, const HandedStations &hs)
{
  const auto &L = hs.stations;
  const std::size_t ns = L.problems.size();
  if (L.claim_kind.size() != ns || L.stretch.size() != ns || L.s_lo.size() != ns ||
      L.s_hi.size() != ns || hs.chain.size() != ns || hs.effective_side.size() != ns)
  {
    PlanDefect("the handed stations' columns differ in length");
  }
  std::map<std::pair<std::uint8_t, std::int32_t>, std::vector<std::size_t>> runs_of;
  for (std::size_t r = 0; r < h.runs.size(); r++)
  {
    runs_of[{h.runs[r].claim_kind, h.runs[r].stretch}].push_back(r);
  }
  const auto lo = [&](std::size_t r) { return h.runs[r].s_lo; };
  for (auto &[key, runs] : runs_of)
  {
    std::stable_sort(runs.begin(), runs.end(),
                     [&](std::size_t a, std::size_t b) { return lo(a) < lo(b); });
    for (std::size_t i = 0; i < runs.size(); i++)
    {
      if (!(h.runs[runs[i]].s_lo < h.runs[runs[i]].s_hi) ||
          (i > 0 && h.runs[runs[i - 1]].s_hi > h.runs[runs[i]].s_lo))
      {
        PlanDefect(fmt::format("the runs of stretch ({}, {}) are not disjoint", key.first,
                               key.second));
      }
    }
  }
  std::vector<RunFacts> facts(h.runs.size());
  for (std::size_t k = 0; k < ns; k++)
  {
    const auto it = runs_of.find({L.claim_kind[k], L.stretch[k]});
    std::int64_t at = -1;
    if (it != runs_of.end())
    {
      const auto &runs = it->second;
      const auto j = std::upper_bound(runs.begin(), runs.end(), L.s_lo[k],
                                      [&](double s, std::size_t r) { return s < lo(r); });
      if (j != runs.begin() && L.s_hi[k] <= h.runs[*(j - 1)].s_hi)
      {
        at = static_cast<std::int64_t>(*(j - 1));
      }
    }
    if (at < 0)
    {
      PlanDefect(fmt::format("station {} lies in no run", L.problems[k].station));
    }
    auto &f = facts[static_cast<std::size_t>(at)];
    const int eff = hs.effective_side[k], side = L.problems[k].substrate_side;
    if (f.stations == 0)
    {
      f.chain = hs.chain[k], f.effective_side = eff, f.substrate_side = side;
    }
    else if (f.chain != hs.chain[k] || f.effective_side != eff || f.substrate_side != side)
    {
      PlanDefect(fmt::format("run {} holds stations of two chains or sides", at));
    }
    f.stations++, f.pm += L.problems[k].length_pm;
  }
  for (std::size_t r = 0; r < facts.size(); r++)
  {
    if (facts[r].stations == 0 ||
        (facts[r].effective_side != 1 && facts[r].effective_side != -1) ||
        (facts[r].substrate_side != 1 && facts[r].substrate_side != -1))
    {
      PlanDefect(fmt::format("run {} holds no station with stated sides", r));
    }
  }
  return facts;
}

}  // namespace

std::vector<std::vector<double>> JoinedStretch(std::vector<std::vector<double>> pieces)
{
  // Two pieces meet where one's last point IS the other's first (WR-R77 (iii)): the cut
  // hands both pieces the same point, so the test is exact equality.
  const auto meets = [](const std::vector<double> &a, const std::vector<double> &b)
  {
    return a.size() >= 3 && b.size() >= 3 &&
           std::equal(a.end() - 3, a.end(), b.begin(), b.begin() + 3);
  };
  for (bool joined = true; joined;)
  {
    joined = false;
    for (std::size_t i = 0; i < pieces.size() && !joined; i++)
    {
      for (std::size_t j = 0; j < pieces.size() && !joined; j++)
      {
        if (i != j && meets(pieces[i], pieces[j]))
        {
          for (std::size_t k = 3; k < pieces[j].size(); k++)  // its first point is i's last
          {
            pieces[i].push_back(pieces[j][k]);
          }
          pieces.erase(pieces.begin() + static_cast<std::ptrdiff_t>(j));
          joined = true;
        }
      }
    }
  }
  return pieces;
}

Placement MemberPlacement(const LookupOwner3D &owner, const LookupCandidate &c,
                          const std::string &build)
{
  const auto &readings = owner.problem.readings;
  if (c.reading.i_m < 0 || static_cast<std::size_t>(c.reading.i_m) >= readings.size())
  {
    PlanDefect(fmt::format("owner {}: the member reading {} is not one of its {}",
                           owner.owner, c.reading.i_m, readings.size()));
  }
  const auto &r = readings[static_cast<std::size_t>(c.reading.i_m)];
  Placement p;
  p.owner = owner.owner;
  p.origin = r.O, p.frame = r.M;
  p.z = owner.z, p.substrate_side = owner.substrate_side;
  p.build = build, p.reading = {c.reading.i_r, c.reading.i_m};
  p.candidates.push_back({build, p.reading});
  p.unread_contacts.assign(c.unread_contacts.begin(), c.unread_contacts.end());  // WR-R50
  return p;
}

std::string ServedFrameDiffers(const ServedCandidate &c, const StoredBuild &build)
{
  const auto f = ComposePlacedFrame(c.placement, c.placement.reading, build);
  if (!f)
  {
    return "READING (no frame composes)";
  }
  const PlacedFrame &g = c.placed;
  for (int k = 0; k < 2; k++)
  {
    if (!SameBits(f->origin[k], g.origin[k]))
    {
      return fmt::format("O_p[{}] {:.17g} against the lookup's {:.17g}", k, f->origin[k],
                         g.origin[k]);
    }
  }
  for (int k = 0; k < 4; k++)
  {
    if (!SameBits(f->frame[k], g.frame[k]))
    {
      return fmt::format("M_p[{}] {:.17g} against the lookup's {:.17g}", k, f->frame[k],
                         g.frame[k]);
    }
  }
  if (!SameBits(f->z_member, g.z_member) || !SameBits(f->z0, g.z0))
  {
    return fmt::format("z_m, z0 {:.17g}, {:.17g} against the lookup's {:.17g}, {:.17g}",
                       f->z_member, f->z0, g.z_member, g.z0);
  }
  if (f->s_z != g.s_z)
  {
    return fmt::format("s_z {} against the lookup's {}", f->s_z, g.s_z);
  }
  return {};
}

RunCause RunCauseOf(const StationRun &run, std::span<const std::int64_t> holders,
                    std::span<const ServedBy> owner_by,
                    std::span<const std::string> owner_word)
{
  const bool served = run.answer.reason == LookupReason::kServed;
  RunCause c;
  c.word = LookupReasonCode(run.answer.reason);
  if (run.claim_kind == 0)
  {
    c.by = served ? ServedBy::kSectionOwner : ServedBy::kRaw;
    return c;
  }
  if (holders.size() != 1)
  {
    c.word = holders.empty() ? "NO-OWNER" : "SHARED-STRETCH";
    return c;
  }
  c.owner = holders[0];
  const auto o = static_cast<std::size_t>(c.owner);
  if (c.owner < 0 || o >= owner_by.size() || o >= owner_word.size())
  {
    throw std::logic_error(fmt::format("IDENTIFICATION v2 a run's holder {} is not one of "
                                       "the plan's {} owners",
                                       c.owner, owner_by.size()));
  }
  if (owner_by[o] == ServedBy::kStoredModel)
  {
    c.by = ServedBy::kStoredModel;  // its owner's 3D model covers it (W3: the fallback)
  }
  else if (owner_by[o] == ServedBy::kSectionNotBuilt)
  {
    c.by = served ? ServedBy::kSectionNotBuilt : ServedBy::kRaw;
  }
  else
  {
    c.word = owner_word[o];  // a raw owner's
  }
  return c;
}

ServingPlan PlanServing(const ServingRoute &route)
{
  if (!route.root)
  {
    PlanDefect("no wiring root (the plan is made on the root)");
  }
  const WiringRoot &w = *route.root;
  const HandOver &h = route.handover.Whole();
  const auto &owners = w.handed.owners;
  const std::size_t no = h.owners.size();
  if (owners.size() != no || route.owner_row.size() != no || w.handed.S_um.size() != no ||
      h.owner_runs_off.size() != no + 1)
  {
    PlanDefect("the hand-over and the owners handed differ in size");
  }
  ServingPlan plan;
  PlanLedger &g = plan.ledger;
  // L1: the owner list's rows of tiers 2, 3 and 5 = handed + not handed by word.
  g.rows = w.handed.rows, g.handed = static_cast<std::int64_t>(no);
  std::int64_t not_handed = 0;
  for (std::size_t c = 0; c < kNotHandedCount; c++)
  {
    const auto cause = static_cast<NotHanded>(c);
    const std::int64_t n = w.handed.not_handed[c];
    if (cause == NotHanded::kContent)
    {
      g.content = n;  // tier 4: not a row of tiers 2, 3, 5
      continue;
    }
    if (n > 0)
    {
      g.not_handed[std::string(NotHandedWord(cause))] = n;
    }
    not_handed += n;
  }
  if (g.handed + not_handed != g.rows)
  {
    PlanDefect(fmt::format("L1: handed {} + not handed {} is not the rows {}", g.handed,
                           not_handed, g.rows));
  }
  // THE ORDER OF SERVING of a handed owner (contract 4): a stored 3D model (SERVED); its
  // own station runs where its model was planned and NOT-BUILT; else RAW by the lookup's
  // word.
  std::int64_t handed_pm = 0;
  for (std::size_t o = 0; o < no; o++)
  {
    const LookupAnswer &a = h.owners[o];
    ServedBy by = ServedBy::kRaw;
    std::string word(LookupReasonCode(a.reason));
    if (a.reason == LookupReason::kServed)
    {
      by = ServedBy::kStoredModel, word.clear();
      ServedPlacement sp;
      sp.owner = static_cast<std::int64_t>(o);
      for (const LookupCandidate &c : a.candidates)
      {
        if (c.entry >= route.builds.size())
        {
          PlanDefect(fmt::format("owner {}: a candidate's entry {} is not the index's",
                                 owners[o].owner, c.entry));
        }
        ServedCandidate sc;
        sc.placement = MemberPlacement(owners[o], c, route.builds[c.entry]);
        sc.placed = c.placed;
        sc.stretch = MappedStretch3D(c.placed, w.handed.S_um[o]);
        sp.candidates.push_back(std::move(sc));
      }
      if (sp.candidates.empty())
      {
        PlanDefect(fmt::format("owner {}: SERVED without a candidate", owners[o].owner));
      }
      plan.placements.push_back(std::move(sp));
    }
    else if (a.reason == LookupReason::kNotBuilt &&
             h.owner_runs_off[o] < h.owner_runs_off[o + 1])
    {
      by = ServedBy::kSectionNotBuilt;  // without a run of its own: RAW (WR-R61 (ii))
    }
    const auto b = static_cast<std::size_t>(by);
    const std::int64_t pm = owners[o].length_pm;
    g.owners[b]++, g.owner_pm[b] += pm, handed_pm += pm;
    if (by == ServedBy::kRaw)
    {
      auto &x = g.raw_owners[word];
      x[0]++, x[1] += pm;
    }
    plan.owner_by.push_back(by), plan.owner_word.push_back(std::move(word));
  }
  // L2: every handed station in one run; each run by its stretch's holder and its answer.
  const auto facts = RunsOfStations(h, w.stations);
  const std::size_t nr = h.runs.size();
  std::vector<std::vector<std::int64_t>> holders(nr);
  for (std::size_t o = 0; o < no; o++)
  {
    for (auto k = h.owner_runs_off[o]; k < h.owner_runs_off[o + 1]; k++)
    {
      const std::int64_t r = h.owner_runs.at(static_cast<std::size_t>(k));
      if (r < 0 || static_cast<std::size_t>(r) >= nr ||
          h.runs[static_cast<std::size_t>(r)].claim_kind != 1)
      {
        PlanDefect(fmt::format("owner {}: its run {} is not a claim-kind-1 run",
                               owners[o].owner, r));
      }
      holders[static_cast<std::size_t>(r)].push_back(static_cast<std::int64_t>(o));
    }
  }
  g.runs = static_cast<std::int64_t>(nr);
  g.stations = static_cast<std::int64_t>(w.stations.stations.problems.size());
  const double ls = w.stations.length_scale;
  for (std::size_t r = 0; r < nr; r++)
  {
    const StationRun &run = h.runs[r];
    const bool served = run.answer.reason == LookupReason::kServed;
    auto [by, owner, word] = RunCauseOf(run, holders[r], plan.owner_by, plan.owner_word);
    const auto b = static_cast<std::size_t>(by);
    g.station_count[b] += facts[r].stations, g.station_pm[b] += facts[r].pm;
    if (by == ServedBy::kRaw)
    {
      auto &x = g.raw_stations[word];
      x[0] += facts[r].stations, x[1] += facts[r].pm;
      continue;
    }
    if (!served)
    {
      continue;  // on a stored-model owner's stretch, not served by a section
    }
    ServedStretch st;
    st.owner = owner, st.run = static_cast<std::int64_t>(r), st.by = by;
    for (const LookupCandidate &c : run.answer.candidates)
    {
      if (c.entry >= route.builds.size())
      {
        PlanDefect(
            fmt::format("run {}: a candidate's entry {} is not the index's", r, c.entry));
      }
      st.builds.push_back(route.builds[c.entry]);
    }
    const auto chain = static_cast<std::size_t>(facts[r].chain);
    if (st.builds.empty() || chain >= w.chains.size())
    {
      PlanDefect(fmt::format("run {}: SERVED without a candidate or a kept chain", r));
    }
    SectionStretch &s = st.stretch;
    s.owner = static_cast<std::int64_t>(r);  // the run's index: the unit of a section
    s.build = st.builds.front();
    s.polyline = ChainStretch(w.chains[chain], run.s_lo / ls, run.s_hi / ls, w.to_um);
    for (std::size_t i = 3; i < s.polyline.size(); i += 3)
    {
      s.xi1 += std::hypot(s.polyline[i] - s.polyline[i - 3],
                          s.polyline[i + 1] - s.polyline[i - 2],
                          s.polyline[i + 2] - s.polyline[i - 1]);
    }
    // WR-R54, R75: the run's pieces of places not read, their starts mapped from the cells'
    // s to the stretch's xi (um; the first 0); per piece per build, the first build's on
    // the stretch until the pass takes its build.
    const auto [starts, bits] = RunPlacePieces(run);
    for (const double at : starts)
    {
      s.places_xi.push_back(std::clamp((at - run.s_lo) / ls * w.to_um, 0.0, s.xi1));
    }
    s.places_xi.front() = 0.0;
    st.unread_places = bits;
    for (std::size_t p = 0; p < starts.size(); p++)
    {
      s.unread_places.push_back(bits[p * st.builds.size()]);
    }
    // P7-R70: the reader twin's effective side (the sheet side x the sign of n_z) gives the
    // metal side of P1's sense (n_z = +e_z: metal left); the placement's s_z reads the
    // sheet side against the entry's.
    s.metal_side = facts[r].effective_side * facts[r].substrate_side;
    s.substrate_side = facts[r].substrate_side;
    plan.stretches.push_back(std::move(st));
  }
  for (const ServedStretch &st : plan.stretches)
  {
    g.held_runs += (st.by == ServedBy::kStoredModel) ? 1 : 0;
  }
  // The identities (L1 handed by cause, L4 its length, L2 the stations by cause).
  std::int64_t by_owner = 0, by_pm = 0, by_station = 0, by_station_pm = 0, station_pm = 0;
  for (std::size_t b = 0; b < kServedByCount; b++)
  {
    by_owner += g.owners[b], by_pm += g.owner_pm[b];
    by_station += g.station_count[b], by_station_pm += g.station_pm[b];
  }
  for (const LookupStation &st : w.stations.stations.problems)
  {
    station_pm += st.length_pm;
  }
  if (by_owner != g.handed || by_pm != handed_pm || by_station != g.stations ||
      by_station_pm != station_pm)
  {
    PlanDefect(fmt::format("L1 / L4 / L2: owners {} of {}, length {} of {} pm, stations {} "
                           "of {}, station length {} of {} pm",
                           by_owner, g.handed, by_pm, handed_pm, by_station, g.stations,
                           by_station_pm, station_pm));
  }
  return plan;
}

std::string ServingPlanLine(const PlanLedger &g)
{
  const auto words = [](const auto &by_word)
  {
    std::string out;
    for (const auto &[word, n] : by_word)
    {
      if constexpr (std::is_same_v<std::decay_t<decltype(n)>, std::int64_t>)
      {
        out += fmt::format("{}{} {}", out.empty() ? "" : ", ", word, n);
      }
      else
      {
        out += fmt::format("{}{} {}", out.empty() ? "" : ", ", word, n[0]);
      }
    }
    return out.empty() ? std::string() : " (" + out + ")";
  };
  const auto n = [&](ServedBy by, const auto &a)
  { return a[static_cast<std::size_t>(by)]; };
  std::int64_t not_handed = 0, pm = 0;
  for (const auto &[word, k] : g.not_handed)
  {
    not_handed += k;
  }
  for (const auto v : g.owner_pm)
  {
    pm += v;
  }
  return fmt::format(
      "Identification v2 serving plan: owners of tiers 2, 3, 5 {} = handed {} + not handed "
      "{}{} (tier 4 CONTENT {}); handed = stored model {} + sections NOT-BUILT {} + raw "
      "{}{}; owned length {} pm = stored model {} + sections NOT-BUILT {} + raw {}; "
      "stations {} in {} runs = section owners {} + NOT-BUILT {} + on stored-model owners "
      "{} (held for the run-time fallback: {} runs) + raw {}{}\n",
      g.rows, g.handed, not_handed, words(g.not_handed), g.content,
      n(ServedBy::kStoredModel, g.owners), n(ServedBy::kSectionNotBuilt, g.owners),
      n(ServedBy::kRaw, g.owners), words(g.raw_owners), pm,
      n(ServedBy::kStoredModel, g.owner_pm), n(ServedBy::kSectionNotBuilt, g.owner_pm),
      n(ServedBy::kRaw, g.owner_pm), g.stations, g.runs,
      n(ServedBy::kSectionOwner, g.station_count),
      n(ServedBy::kSectionNotBuilt, g.station_count),
      n(ServedBy::kStoredModel, g.station_count), g.held_runs,
      n(ServedBy::kRaw, g.station_count), words(g.raw_stations));
}

std::string TimedServingPlanLine(const ServingRoute &route)
{
  const auto started = std::chrono::steady_clock::now();
  const auto line = ServingPlanLine(PlanServing(route).ledger);
  const std::chrono::duration<double> seconds = std::chrono::steady_clock::now() - started;
  return line +
         fmt::format("Identification v2 serving, stage times: the serving plan "
                     "(ledgers L1, L4, L2) {:.2f} s; the root's high water {:.3f} GB\n",
                     seconds.count(), double(memory_reporting::GetPeakMemory()) / 1e9);
}

std::string ServingMemoryWords(MPI_Comm comm)
{
  const auto current = memory_reporting::GetCurrentMemoryStats(comm);
  const auto peak = memory_reporting::GetPeakMemoryStats(comm);
  // MEASUREMENT PROTOTYPE (test only): the heap's bytes in use (mapped blocks included)
  // and the free bytes it keeps: the largest rank's and the ranks' sum.
  double heap[2] = {0.0, 0.0};
#if defined(__GLIBC__)
  const struct mallinfo2 info = mallinfo2();
  heap[0] = static_cast<double>(info.uordblks) + static_cast<double>(info.hblkhd);
  heap[1] = static_cast<double>(info.fordblks);
#endif
  double most[2] = {heap[0], heap[1]}, sum[2] = {heap[0], heap[1]};
  Mpi::GlobalMax(2, most, comm);
  Mpi::GlobalSum(2, sum, comm);
  return fmt::format(
      "over the ranks: current {:.3f} GB at most, {:.3f} GB in all; high "
      "water {:.3f} GB at most, {:.3f} GB in all; the heap in use {:.3f} GB "
      "at most, {:.3f} GB in all; the heap free {:.3f} GB at most, {:.3f} GB "
      "in all",
      double(current.max) / 1e9, double(current.sum) / 1e9, double(peak.max) / 1e9,
      double(peak.sum) / 1e9, most[0] / 1e9, sum[0] / 1e9, most[1] / 1e9, sum[1] / 1e9);
}

void PrintMemoryLine(MPI_Comm comm, std::string_view what)
{
  const std::string memory = ServingMemoryWords(comm);
  Mpi::Print(comm, "Measurement prototype, memory: {}; {}\n", what, memory);
}

void PrintServingStage(MPI_Comm comm, std::string_view what,
                       std::chrono::steady_clock::time_point started)
{
  const std::chrono::duration<double> seconds = std::chrono::steady_clock::now() - started;
  const std::string memory = ServingMemoryWords(comm);
  Mpi::Print(comm,
             "Identification v2 serving, stage times: {} {:.2f} s; the root's high water "
             "{:.3f} GB; {}\n",
             what, seconds.count(), double(memory_reporting::GetPeakMemory()) / 1e9,
             memory);
}

double GiveBackFreedMemory(MPI_Comm comm)
{
  auto given = static_cast<double>(memory_reporting::GetCurrentMemory());
#if defined(__GLIBC__)
  malloc_trim(0);
#endif
  given -= static_cast<double>(memory_reporting::GetCurrentMemory());
  Mpi::GlobalSum(1, &given, comm);
  return given;
}

}  // namespace palace::identv2
