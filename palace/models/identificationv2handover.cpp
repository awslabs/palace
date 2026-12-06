// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2handover.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <climits>
#include <cstring>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2split.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2
{

HandOverPolicy ReadHandOverPolicy(const ResponseCorrection &request, bool preflight)
{
  HandOverPolicy policy;
  policy.unmatched = request.unmatched_policy;
  policy.geometry = ResolveGeometryFailurePolicy(request, preflight);  // main's one default
  return policy;
}

namespace
{

constexpr const char *kLookupSite = "identification v2 lookup";

// A 3D owner RAW (8.1): no lookup (TRUNC-COND), its sheet undecided, its input refused.
bool Raw3D(LookupReason reason)
{
  return reason == LookupReason::kTruncCond || reason == LookupReason::kSheetSide ||
         reason == LookupReason::kInputRefused;
}

// A 3D owner at tier 3 (8.1): neither served nor RAW; its own stations answer it.
bool Tier3(LookupReason reason)
{
  return reason != LookupReason::kServed && !Raw3D(reason);
}

// Two cells' answers equal for one run (12.6): the reason, causes, flag and the candidates
// (entry, s_z, box entries) in rank.
bool SameAnswer(const LookupAnswer &a, const LookupAnswer &b)
{
  if (std::tie(a.reason, a.cause, a.fallback, a.fallback_cause, a.clipped) !=
          std::tie(b.reason, b.cause, b.fallback, b.fallback_cause, b.clipped) ||
      a.candidates.size() != b.candidates.size())
  {
    return false;
  }
  for (std::size_t k = 0; k < a.candidates.size(); k++)
  {
    const auto &x = a.candidates[k], &y = b.candidates[k];
    if (x.entry != y.entry || x.placed.s_z != y.placed.s_z || x.box_entry != y.box_entry)
    {
      return false;
    }
  }
  return true;
}

// The WEDGE nodes of owner o (8.1): the kept nodes of its span pieces (closed intervals of
// P1's kept arclength; a piece with xi0 > xi1 runs across a loop's start; a span that is
// its whole loop, by WholeSpanOf, holds its whole chain) that are a chain end or turn
// convexly: the exact turn sign times the chain's metal side, read exactly from the
// incoming piece's n_metal, positive (P6-R64: chains with the metal on their right exist).
void AddWedgeNodes(HandOver &h, const OwnerSpans &spans, std::size_t o,
                   std::span<const owners::KeptChain> chains)
{
  const auto row_spans = spans.span_off.at(o + 1) - spans.span_off.at(o);
  for (auto k = spans.span_off.at(o); k < spans.span_off.at(o + 1); k++)
  {
    const auto c = spans.span_chain.at(static_cast<std::size_t>(k));
    const auto &chain = chains[static_cast<std::size_t>(c)];
    const double xi0 = spans.span_xi0[static_cast<std::size_t>(k)],
                 xi1 = spans.span_xi1[static_cast<std::size_t>(k)];
    const bool whole = WholeSpanOf(spans.flags.at(o), row_spans, xi0, xi1);  // P4-R43 (2)
    const std::size_t n = chain.x.size();
    for (std::size_t j = 0; j < n; j++)
    {
      const double xi = chain.xi[j];
      const bool in =
          whole || ((xi0 <= xi1) ? (xi0 <= xi && xi <= xi1) : (xi >= xi0 || xi <= xi1));
      const bool end = !chain.closed && (j == 0 || j + 1 == n);
      if (!in || end)
      {
        if (in)
        {
          h.wedge.push_back({c, xi});
        }
        continue;
      }
      const std::size_t piece = (j + n - 1) % n;  // the incoming piece
      const auto &p = chain.x[piece], &v = chain.x[j], &q = chain.x[(j + 1) % n];
      const int turn = ExactTurnSign(p.data(), v.data(), q.data());
      if (turn == 0)
      {
        continue;  // straight, or a repeated node: never convex, its side not read
      }
      const int side = ExactSideSign(p.data(), v.data(), chain.n_metal.at(piece).data());
      if (side == 0)
      {
        throw LookupInputError("identification v2 lookup: chain " + std::to_string(c) +
                               " piece " + std::to_string(piece) +
                               ": n_metal along the piece, its metal side undecided");
      }
      if (turn * side > 0)
      {
        h.wedge.push_back({c, xi});
      }
    }
  }
}

}  // namespace

namespace
{

// One answer's input refusals as records (P6-R55): its own, and each refused pair.
void Record(HandOver &h, const LookupAnswer &a, bool station, std::int64_t who)
{
  if (a.reason == LookupReason::kInputRefused)
  {
    h.records.push_back({"InputRefused", kLookupSite, a.cause, station, who});
  }
  for (const auto &[entry, i_r, i_m] : a.refused)
  {
    h.records.push_back({"PairRefused", kLookupSite,
                         "the distance refuses reading pair (" + std::to_string(i_r) +
                             ", " + std::to_string(i_m) + ") of entry " +
                             std::to_string(entry),
                         station, who});
  }
  h.pairs_refused += static_cast<std::int64_t>(a.refused.size());
  h.pairs_serving += a.refused_serving;
}

LookupAnswer InputRefused(const std::string &words)
{
  LookupAnswer a;
  a.reason = a.fallback = LookupReason::kInputRefused;
  a.cause = a.fallback_cause = words;
  return a;
}

// THE ONE SUMMARY LINE of the lookup (8.3; P6-R55: the input refusals printed even when 0);
// `runs` the runs of the counted stations (P6-R64); `uncounted` the handed stations of
// claim kind 1 on no tier-3 owner's stretch, read and recorded but not counted (ruling
// P6-R124).
std::string Summary(const HandOver &h, std::int64_t runs, std::int64_t uncounted)
{
  std::array<std::int64_t, 3> owners = {0, 0, 0};  // served, tier 3, RAW
  std::array<std::int64_t, 2> stations = {0, 0};   // served, RAW
  for (const auto &[key, n] : h.counts.answers)
  {
    const auto reason = std::get<2>(key);
    if (std::get<0>(key))
    {
      stations[(reason == LookupReason::kServed) ? 0 : 1] += n[0];
    }
    else
    {
      owners[(reason == LookupReason::kServed) ? 0 : Raw3D(reason) ? 2 : 1] += n[0];
    }
  }
  std::int64_t tier3 = 0, nodes = 0;
  for (std::size_t o = 0; o < h.owners.size(); o++)
  {
    if (h.owners[o].reason != LookupReason::kServed && !Raw3D(h.owners[o].reason))
    {
      tier3++, nodes += h.wedge_off[o + 1] - h.wedge_off[o];
    }
  }
  const auto n = [](std::int64_t v) { return std::to_string(v); };
  return std::string(kLookupSite) + " (" +
         ((h.run == StoreRunKind::kElectrostatic) ? "electrostatic" : "Maxwell") +
         " field): 3D owners " + n(static_cast<std::int64_t>(h.owners.size())) +
         " (served " + n(owners[0]) + ", tier 3 " + n(owners[1]) + ", RAW " + n(owners[2]) +
         "); stations " + n(stations[0] + stations[1]) + " in " + n(runs) +
         " runs (served " + n(stations[0]) + ", RAW " + n(stations[1]) +
         "), not counted (claim kind 1, on no tier-3 owner's stretch) " + n(uncounted) +
         "; input refusals " + n(static_cast<std::int64_t>(h.records.size())) +
         " (reading pairs " + n(h.pairs_refused) +
         ", of which could change the serving entry " + n(h.pairs_serving) +
         "); READING-NO-BOX " + n(h.counts.reading_no_box) + ", READING-DIFFERS " +
         n(h.counts.reading_differs) + ", K-RAISED " + n(h.raised) + "; WEDGE " + n(nodes) +
         " nodes of " + n(tier3) + " tier-3 owners";
}

}  // namespace

HandOver LookupRun(LibraryLookup &lookup, StoreRunKind run,
                   const std::vector<LookupOwner3D> &owners, const OwnerSpans &spans,
                   const PlaneMetalFunction &metal, const LookupStations &stations,
                   std::span<const owners::KeptChain> chains)
{
  HandOver h;
  h.run = run;
  h.raised = lookup.library().raised;
  // The 3D owners' answers and WEDGE nodes first: a claim-kind-1 station is read by the
  // counts only when an owner holding its stretch is at tier 3 (P6-R64).
  std::vector<LookupAnswer> found(owners.size());
  std::set<std::int32_t> tier3;  // the claim-kind-1 stretches of the tier-3 owners
  h.wedge_off.assign(1, 0);
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    try
    {
      found[o] = lookup.Find3D(owners[o], metal);
    }
    catch (const LookupInputError &e)
    {
      found[o] = InputRefused(e.what());
    }
    if (!Raw3D(found[o].reason))
    {
      try
      {
        AddWedgeNodes(h, spans, o, chains);  // a RAW owner has no tier 3
      }
      catch (const LookupInputError &e)
      {
        // A kept chain node outside the exact predicates' domain: an input refusal of the
        // owner (P6-R55, R64), RAW, its WEDGE nodes dropped; the policy decides the run.
        h.wedge.resize(static_cast<std::size_t>(h.wedge_off.back()));
        found[o] = InputRefused(e.what());
      }
    }
    h.wedge_off.push_back(static_cast<std::int64_t>(h.wedge.size()));
    for (auto k = spans.stretch_off.at(o);
         Tier3(found[o].reason) && k < spans.stretch_off.at(o + 1); k++)
    {
      tier3.insert(spans.stretch.at(static_cast<std::size_t>(k)));
    }
  }
  // The stations, then per stretch the maximal runs of adjacent cells of equal answer.
  const std::size_t ns = stations.problems.size();
  std::int64_t uncounted = 0;
  std::vector<LookupAnswer> answers(ns);
  for (std::size_t s = 0; s < ns; s++)
  {
    const auto &st = stations.problems[s];
    try
    {
      answers[s] = lookup.FindStation(st);
    }
    catch (const LookupInputError &e)
    {
      answers[s] = InputRefused(e.what());
    }
    Record(h, answers[s], true, st.station);
    if (stations.claim_kind.at(s) == 0 || tier3.contains(stations.stretch.at(s)))
    {
      CountAnswer(h.counts, true, -1, st.length_pm, answers[s]);
    }
    else
    {
      uncounted++;
    }
  }
  std::vector<std::size_t> order(ns);
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::stable_sort(
      order.begin(), order.end(),
      [&](std::size_t a, std::size_t b)
      {
        return std::tie(stations.claim_kind[a], stations.stretch[a], stations.s_lo[a]) <
               std::tie(stations.claim_kind[b], stations.stretch[b], stations.s_lo[b]);
      });
  for (const auto s : order)
  {
    auto *last = h.runs.empty() ? nullptr : &h.runs.back();
    if (last && last->claim_kind == stations.claim_kind[s] &&
        last->stretch == stations.stretch[s] && last->s_hi == stations.s_lo[s] &&
        SameAnswer(last->answer, answers[s]))
    {
      last->s_hi = stations.s_hi[s];
    }
    else
    {
      h.runs.push_back({stations.claim_kind[s], stations.stretch[s], stations.s_lo[s],
                        stations.s_hi[s], answers[s]});
    }
  }
  std::map<std::pair<std::uint8_t, std::int32_t>, std::vector<std::int64_t>> runs_of;
  std::int64_t runs_counted = 0;
  for (std::size_t r = 0; r < h.runs.size(); r++)
  {
    const auto &run = h.runs[r];
    runs_of[{run.claim_kind, run.stretch}].push_back(static_cast<std::int64_t>(r));
    runs_counted += (run.claim_kind == 0 || tier3.contains(run.stretch)) ? 1 : 0;
  }
  // Every 3D owner: its answer and its tier-3 answer, the runs of its own claim-kind-1
  // stretches (never a section home's of the same number: P6-R64).
  h.owner_runs_off.assign(1, 0);
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    auto &a = found[o];
    Record(h, a, false, owners[o].owner);
    CountAnswer(h.counts, false, owners[o].problem.kind, owners[o].length_pm, a);
    for (auto k = spans.stretch_off.at(o); k < spans.stretch_off.at(o + 1); k++)
    {
      const auto runs = runs_of.find({1, spans.stretch.at(static_cast<std::size_t>(k))});
      if (runs != runs_of.end())
      {
        h.owner_runs.insert(h.owner_runs.end(), runs->second.begin(), runs->second.end());
      }
    }
    h.owner_runs_off.push_back(static_cast<std::int64_t>(h.owner_runs.size()));
    h.owners.push_back(std::move(a));
  }
  h.summary = Summary(h, runs_counted, uncounted);
  return h;
}

std::string HandOverStop(const HandOver &h, const HandOverPolicy &policy)
{
  if (policy.geometry == ResponseCorrection::GeometryFailurePolicy::FAIL_CLOSED &&
      !h.records.empty())
  {
    const auto &r = h.records.front();
    return "GEOMETRY: GeometryFailurePolicy FailClosed with " +
           std::to_string(h.records.size()) +
           " input refusals of the lookup (the first: " + r.cls + ", " +
           (r.station ? "station " : "owner ") + std::to_string(r.owner) + ": " + r.words +
           "); " + h.summary;
  }
  if (policy.unmatched == ResponseCorrection::UnmatchedPolicy::ERROR)
  {
    std::int64_t raw_owners = 0, raw_stations = 0;
    for (const auto &[key, n] : h.counts.answers)
    {
      const auto reason = std::get<2>(key);
      (std::get<0>(key) ? raw_stations : raw_owners) +=
          (std::get<0>(key) ? reason != LookupReason::kServed : Raw3D(reason)) ? n[0] : 0;
    }
    if (raw_owners + raw_stations > 0)
    {
      return "UNMATCHED: UnmatchedPolicy Error with " + std::to_string(raw_owners) +
             " 3D owners and " + std::to_string(raw_stations) + " stations RAW; " +
             h.summary;
    }
  }
  return {};
}

namespace
{

static_assert(std::endian::native == std::endian::little,
              "the packed form is little-endian");

struct Writer
{
  std::string out;
  template <class T>
  void Put(T v)
  {
    out.append(reinterpret_cast<const char *>(&v), sizeof(T));
  }
  void Put(const std::string &s)
  {
    Put<std::uint64_t>(s.size());
    out.append(s);
  }
  template <class T>
  void Put(const std::vector<T> &v)
  {
    Put<std::uint64_t>(v.size());
    out.append(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
  }
};

struct Reader
{
  std::string_view in;
  std::size_t at = 0;
  void Need(std::size_t n)
  {
    if (in.size() - at < n)
    {
      throw std::runtime_error(std::string(kLookupSite) + ": a truncated hand-over");
    }
  }
  template <class T>
  T Get()
  {
    Need(sizeof(T));
    T v;
    std::memcpy(&v, in.data() + at, sizeof(T));
    at += sizeof(T);
    return v;
  }
  std::string Text()
  {
    const auto n = Get<std::uint64_t>();
    Need(n);
    std::string s(in.substr(at, n));
    at += n;
    return s;
  }
  template <class T>
  std::vector<T> Values()
  {
    const auto n = Get<std::uint64_t>();
    if (n > (in.size() - at) / sizeof(T))
    {
      Need(in.size() + 1);
    }
    std::vector<T> v(n);
    std::memcpy(v.data(), in.data() + at, n * sizeof(T));
    at += n * sizeof(T);
    return v;
  }
};

void PutAnswer(Writer &w, const LookupAnswer &a)
{
  w.Put<std::uint8_t>(static_cast<std::uint8_t>(a.reason));
  w.Put(a.cause);
  w.Put<std::uint8_t>(static_cast<std::uint8_t>(a.fallback));
  w.Put(a.fallback_cause);
  w.Put<std::uint8_t>(a.clipped ? 1 : 0);
  w.Put<std::int64_t>(a.refused_pairs);
  w.Put<std::int64_t>(a.refused_serving);
  w.Put(a.refused);
  w.Put<std::uint64_t>(a.candidates.size());
  for (const auto &c : a.candidates)
  {
    w.Put<std::uint64_t>(c.entry);
    w.Put<std::int32_t>(c.reading.i_r), w.Put<std::int32_t>(c.reading.i_m);
    const auto &f = c.placed;
    w.Put(std::vector<double>{f.origin[0], f.origin[1], f.frame[0], f.frame[1], f.frame[2],
                              f.frame[3], f.z_member, f.z0});
    w.Put<std::int32_t>(f.s_z);
    w.Put(c.group_off), w.Put(c.group_conductors), w.Put(c.box_entry);
    w.Put<std::uint8_t>((c.reading_no_box ? 1 : 0) | (c.reading_differs ? 2 : 0));
  }
}

LookupAnswer GetAnswer(Reader &r)
{
  LookupAnswer a;
  a.reason = static_cast<LookupReason>(r.Get<std::uint8_t>());
  a.cause = r.Text();
  a.fallback = static_cast<LookupReason>(r.Get<std::uint8_t>());
  a.fallback_cause = r.Text();
  a.clipped = r.Get<std::uint8_t>() != 0;
  a.refused_pairs = r.Get<std::int64_t>();
  a.refused_serving = r.Get<std::int64_t>();
  a.refused = r.Values<std::array<std::int64_t, 3>>();
  a.candidates.resize(r.Get<std::uint64_t>());
  for (auto &c : a.candidates)
  {
    c.entry = r.Get<std::uint64_t>();
    c.reading.i_r = r.Get<std::int32_t>(), c.reading.i_m = r.Get<std::int32_t>();
    const auto f = r.Values<double>();
    if (f.size() != 8)
    {
      r.Need(r.in.size() + 1);
    }
    c.placed.origin = {f[0], f[1]}, c.placed.frame = {f[2], f[3], f[4], f[5]};
    c.placed.z_member = f[6], c.placed.z0 = f[7];
    c.placed.s_z = r.Get<std::int32_t>();
    c.group_off = r.Values<std::int64_t>();
    c.group_conductors = r.Values<std::int32_t>();
    c.box_entry = r.Values<std::int64_t>();
    const auto flags = r.Get<std::uint8_t>();
    c.reading_no_box = (flags & 1) != 0, c.reading_differs = (flags & 2) != 0;
  }
  return a;
}

}  // namespace

std::string PackHandOver(const HandOver &h)
{
  Writer w;
  w.Put<std::uint64_t>(h.owners.size());
  for (const auto &a : h.owners)
  {
    PutAnswer(w, a);
  }
  w.Put(h.owner_runs_off), w.Put(h.owner_runs), w.Put(h.wedge_off);
  std::vector<std::int32_t> chain;
  std::vector<double> at;
  for (const auto &node : h.wedge)
  {
    chain.push_back(node.chain), at.push_back(node.s);
  }
  w.Put(chain), w.Put(at);  // field by field: no padding byte is packed
  w.Put<std::uint64_t>(h.runs.size());
  for (const auto &run : h.runs)
  {
    w.Put<std::uint8_t>(run.claim_kind), w.Put<std::int32_t>(run.stretch);
    w.Put<double>(run.s_lo), w.Put<double>(run.s_hi);
    PutAnswer(w, run.answer);
  }
  w.Put<std::uint64_t>(h.records.size());
  for (const auto &rec : h.records)
  {
    w.Put(rec.cls), w.Put(rec.site), w.Put(rec.words);
    w.Put<std::uint8_t>(rec.station ? 1 : 0), w.Put<std::int64_t>(rec.owner);
  }
  w.Put<std::uint64_t>(h.counts.answers.size());
  for (const auto &[key, n] : h.counts.answers)
  {
    w.Put<std::uint8_t>(std::get<0>(key) ? 1 : 0), w.Put<std::int32_t>(std::get<1>(key));
    w.Put<std::uint8_t>(static_cast<std::uint8_t>(std::get<2>(key)));
    w.Put<std::int64_t>(n[0]), w.Put<std::int64_t>(n[1]);
  }
  w.Put<std::int64_t>(h.counts.reading_no_box),
      w.Put<std::int64_t>(h.counts.reading_differs);
  w.Put<std::int64_t>(h.counts.refused_pairs);
  w.Put<std::uint8_t>(static_cast<std::uint8_t>(h.run));
  w.Put<std::int64_t>(h.pairs_refused), w.Put<std::int64_t>(h.pairs_serving);
  w.Put<std::int64_t>(h.raised);
  w.Put(h.summary);
  return std::move(w.out);
}

HandOver UnpackHandOver(std::string_view bytes)
{
  Reader r{bytes};
  HandOver h;
  h.owners.resize(r.Get<std::uint64_t>());
  for (auto &a : h.owners)
  {
    a = GetAnswer(r);
  }
  h.owner_runs_off = r.Values<std::int64_t>(), h.owner_runs = r.Values<std::int64_t>();
  h.wedge_off = r.Values<std::int64_t>();
  const auto chain = r.Values<std::int32_t>();
  const auto at = r.Values<double>();
  if (chain.size() != at.size())
  {
    r.Need(bytes.size() + 1);
  }
  for (std::size_t k = 0; k < chain.size(); k++)
  {
    h.wedge.push_back({chain[k], at[k]});
  }
  h.runs.resize(r.Get<std::uint64_t>());
  for (auto &run : h.runs)
  {
    run.claim_kind = r.Get<std::uint8_t>(), run.stretch = r.Get<std::int32_t>();
    run.s_lo = r.Get<double>(), run.s_hi = r.Get<double>();
    run.answer = GetAnswer(r);
  }
  h.records.resize(r.Get<std::uint64_t>());
  for (auto &rec : h.records)
  {
    rec.cls = r.Text(), rec.site = r.Text(), rec.words = r.Text();
    rec.station = r.Get<std::uint8_t>() != 0, rec.owner = r.Get<std::int64_t>();
  }
  const auto counts = r.Get<std::uint64_t>();
  for (std::uint64_t k = 0; k < counts; k++)
  {
    const bool section = r.Get<std::uint8_t>() != 0;
    const auto kind = r.Get<std::int32_t>();
    const auto reason = static_cast<LookupReason>(r.Get<std::uint8_t>());
    const auto owners = r.Get<std::int64_t>();
    h.counts.answers[{section, kind, reason}] = {owners, r.Get<std::int64_t>()};
  }
  h.counts.reading_no_box = r.Get<std::int64_t>(),
  h.counts.reading_differs = r.Get<std::int64_t>();
  h.counts.refused_pairs = r.Get<std::int64_t>();
  h.run = static_cast<StoreRunKind>(r.Get<std::uint8_t>());
  h.pairs_refused = r.Get<std::int64_t>(), h.pairs_serving = r.Get<std::int64_t>();
  h.raised = r.Get<std::int64_t>();
  h.summary = r.Text();
  if (r.at != bytes.size())
  {
    throw std::runtime_error(std::string(kLookupSite) + ": bytes after the hand-over");
  }
  return h;
}

HandOver BroadcastHandOver(MPI_Comm comm, const std::function<HandOver()> &work,
                           const HandOverPolicy &policy)
{
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  std::string bytes;
  std::array<std::int64_t, 2> head = {0, 0};  // 0 a hand-over, 1 a stop; the byte count
  if (rank == 0)
  {
    // Every stop the root can raise is told to every rank before any other collective.
    try
    {
      const auto h = work();
      bytes = HandOverStop(h, policy);
      head[0] = bytes.empty() ? 0 : 1;
      if (bytes.empty())
      {
        bytes = PackHandOver(h);
      }
    }
    catch (const std::exception &e)
    {
      head[0] = 1, bytes = std::string(kLookupSite) + ": " + e.what();
    }
    catch (...)
    {
      head[0] = 1, bytes = std::string(kLookupSite) + ": an unknown exception";
    }
    head[1] = static_cast<std::int64_t>(bytes.size());
  }
  MPI_Bcast(head.data(), 2, MPI_INT64_T, 0, comm);
  bytes.resize(static_cast<std::size_t>(head[1]));
  for (std::int64_t at = 0; at < head[1]; at += INT_MAX)
  {
    const auto n = static_cast<int>(std::min<std::int64_t>(INT_MAX, head[1] - at));
    MPI_Bcast(bytes.data() + at, n, MPI_CHAR, 0, comm);
  }
  if (head[0] != 0)
  {
    throw std::runtime_error(bytes);
  }
  return UnpackHandOver(bytes);
}

namespace
{

template <class T>
std::string Npy(const char *descr, std::vector<std::size_t> shape, const std::vector<T> &v)
{
  npy::NpyArray a;
  a.descr = descr;
  a.shape = std::move(shape);
  a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
  return npy::FormatNpy(a);
}

// The candidates of a list of answers as CSR: offsets, then (entry, i_r, i_m, s_z) rows,
// each candidate's placement (M_p row-major, O_p, z_m, z0; um) and group map (its
// offsets and conductors, CSR per candidate), and each answer's sub-causes (NOT-BUILT's
// cause, STAMP's check: the cause and fallback cause's bytes, CSR).
void Candidates(std::map<std::string, std::string> &files, const std::string &prefix,
                const std::vector<const LookupAnswer *> &answers)
{
  std::vector<std::uint8_t> reason, fallback, cause;
  std::vector<std::int64_t> off = {0}, cause_off = {0}, goff_off = {0}, goff, gc_off = {0};
  std::vector<std::int32_t> rows, gc;
  std::vector<double> placed;
  for (const auto *a : answers)
  {
    reason.push_back(static_cast<std::uint8_t>(a->reason));
    fallback.push_back(static_cast<std::uint8_t>(a->fallback));
    for (const auto *text : {&a->cause, &a->fallback_cause})
    {
      cause.insert(cause.end(), text->begin(), text->end());
      cause_off.push_back(static_cast<std::int64_t>(cause.size()));
    }
    for (const auto &c : a->candidates)
    {
      rows.insert(rows.end(), {static_cast<std::int32_t>(c.entry), c.reading.i_r,
                               c.reading.i_m, c.placed.s_z});
      const auto &f = c.placed;
      placed.insert(placed.end(), {f.frame[0], f.frame[1], f.frame[2], f.frame[3],
                                   f.origin[0], f.origin[1], f.z_member, f.z0});
      goff.insert(goff.end(), c.group_off.begin(), c.group_off.end());
      goff_off.push_back(static_cast<std::int64_t>(goff.size()));
      gc.insert(gc.end(), c.group_conductors.begin(), c.group_conductors.end());
      gc_off.push_back(static_cast<std::int64_t>(gc.size()));
    }
    off.push_back(static_cast<std::int64_t>(a->candidates.size()) + off.back());
  }
  files[prefix + "_reason.npy"] = Npy("|u1", {reason.size()}, reason);
  files[prefix + "_fallback.npy"] = Npy("|u1", {fallback.size()}, fallback);
  files[prefix + "_candidate_off.npy"] = Npy("<i8", {off.size()}, off);
  files[prefix + "_candidates.npy"] = Npy("<i4", {rows.size() / 4, 4}, rows);
  files[prefix + "_placed.npy"] = Npy("<f8", {placed.size() / 8, 8}, placed);
  files[prefix + "_group_off_off.npy"] = Npy("<i8", {goff_off.size()}, goff_off);
  files[prefix + "_group_off.npy"] = Npy("<i8", {goff.size()}, goff);
  files[prefix + "_group_conductors_off.npy"] = Npy("<i8", {gc_off.size()}, gc_off);
  files[prefix + "_group_conductors.npy"] = Npy("<i4", {gc.size()}, gc);
  files[prefix + "_cause_off.npy"] = Npy("<i8", {cause_off.size()}, cause_off);
  files[prefix + "_cause.npy"] = Npy("|u1", {cause.size()}, cause);
}

}  // namespace

std::map<std::string, std::string> HandOverDumpFiles(const HandOver &h)
{
  std::map<std::string, std::string> files;
  std::vector<const LookupAnswer *> owners, runs;
  std::vector<std::uint8_t> tier;
  for (const auto &a : h.owners)
  {
    owners.push_back(&a);
    tier.push_back((a.reason == LookupReason::kServed) ? 1 : Raw3D(a.reason) ? 0 : 3);
  }
  Candidates(files, "owner", owners);
  files["owner_tier.npy"] = Npy("|u1", {tier.size()}, tier);
  files["owner_runs_off.npy"] = Npy("<i8", {h.owner_runs_off.size()}, h.owner_runs_off);
  files["owner_runs.npy"] = Npy("<i8", {h.owner_runs.size()}, h.owner_runs);
  std::vector<std::int32_t> stretch, chain;
  std::vector<std::uint8_t> claim_kind;
  std::vector<double> s, at;
  for (const auto &run : h.runs)
  {
    runs.push_back(&run.answer);
    claim_kind.push_back(run.claim_kind);
    stretch.push_back(run.stretch), s.push_back(run.s_lo), s.push_back(run.s_hi);
  }
  Candidates(files, "run", runs);
  files["run_claim_kind.npy"] = Npy("|u1", {claim_kind.size()}, claim_kind);
  files["run_stretch.npy"] = Npy("<i4", {stretch.size()}, stretch);
  files["run_s.npy"] = Npy("<f8", {s.size() / 2, 2}, s);
  for (const auto &node : h.wedge)
  {
    chain.push_back(node.chain), at.push_back(node.s);
  }
  files["wedge_off.npy"] = Npy("<i8", {h.wedge_off.size()}, h.wedge_off);
  files["wedge_chain.npy"] = Npy("<i4", {chain.size()}, chain);
  files["wedge_s.npy"] = Npy("<f8", {at.size()}, at);
  // The counts (family 1 a section, kind, reason, owners, length pm) and the findings.
  std::vector<std::int64_t> counts;
  for (const auto &[key, n] : h.counts.answers)
  {
    counts.insert(counts.end(), {std::get<0>(key) ? 1 : 0, std::get<1>(key),
                                 static_cast<std::int64_t>(std::get<2>(key)), n[0], n[1]});
  }
  files["counts.npy"] = Npy("<i8", {counts.size() / 5, 5}, counts);
  const std::vector<std::int64_t> findings = {h.counts.reading_no_box,
                                              h.counts.reading_differs,
                                              h.raised,
                                              h.pairs_refused,
                                              h.pairs_serving,
                                              static_cast<std::int64_t>(h.records.size())};
  files["findings.npy"] = Npy("<i8", {findings.size()}, findings);
  return files;
}

std::map<std::string, std::string>
ProblemDumpFiles(const std::vector<LookupOwner3D> &owners)
{
  std::vector<std::int64_t> off = {0};
  std::vector<std::uint8_t> bytes;
  for (const auto &o : owners)
  {
    const auto text = o.record.is_null() ? std::string() : PythonJsonDumps(o.record);
    bytes.insert(bytes.end(), text.begin(), text.end());
    off.push_back(static_cast<std::int64_t>(bytes.size()));
  }
  return {{"problem_off.npy", Npy("<i8", {off.size()}, off)},
          {"problem_bytes.npy", Npy("|u1", {bytes.size()}, bytes)}};
}

}  // namespace palace::identv2
