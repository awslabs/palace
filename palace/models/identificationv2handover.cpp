// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2handover.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <climits>
#include <cstring>
#include <iterator>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2split.hpp"
#include "models/identificationv2spread.hpp"
#include "models/surfaceresponseoperator.hpp"
#include "utils/communication.hpp"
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
// (entry, s_z, box entries, the places not read: WR-R54) in rank.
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
    if (x.entry != y.entry || x.placed.s_z != y.placed.s_z || x.box_entry != y.box_entry ||
        x.unread_places != y.unread_places)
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

StationAnswers AnswerStations(const LibraryLookup &lookup,
                              std::span<const LookupStation> stations)
{
  StationAnswers out;
  out.answers.reserve(stations.size());
  out.pairs.reserve(stations.size()), out.refused.reserve(stations.size());
  for (const auto &st : stations)
  {
    std::int64_t pairs = 0;  // this station's, counted by FindStation before any throw
    try
    {
      out.answers.push_back(lookup.FindStation(st, &pairs));
      out.refused.push_back(0);
    }
    catch (const LookupInputError &e)
    {
      out.answers.push_back(InputRefused(e.what()));
      out.refused.push_back(1);
    }
    catch (...)
    {
      out.pairs_tested += pairs;
      out.stop_at = static_cast<std::int64_t>(out.answers.size());
      out.stop = std::current_exception();
      break;
    }
    out.pairs.push_back(pairs);
    out.pairs_tested += pairs;
  }
  return out;
}

HandOver LookupRun(LibraryLookup &lookup, StoreRunKind run,
                   const std::vector<LookupOwner3D> &owners, const OwnerSpans &spans,
                   const PlaneMetalFunction &metal, const LookupStations &stations,
                   std::span<const owners::KeptChain> chains)
{
  return LookupRun(lookup, run, owners, spans, metal, stations, chains,
                   AnswerStations(lookup, stations.problems));
}

namespace
{

// A 3D problem as plain bytes (the spread's packed form): every member, in its order, so
// that the problem read back is the same object to the bit.
void PackProblem3D(SpreadWriter &w, const Problem3D &p)
{
  w.Put(p.kind);
  w.Put(p.profile);
  w.Put(p.dz);
  w.Put(p.cut_R);
  w.PutVector(p.lab);
  w.PutVector(p.cond);
  w.PutVector(p.maxdepth);
  w.PutVector(p.own);
  w.PutVector(p.ground);
  w.Put<std::uint64_t>(p.readings.size());
  for (const Reading3D &r : p.readings)
  {
    w.Put(r.O);
    w.Put(r.M);
    w.PutVector(r.a);
    w.PutVector(r.b);
    w.PutVector(r.s_off);
    w.PutVector(r.s);
    w.Put(r.occ);
    w.Put(r.dn);
    w.Put(r.oc);
  }
  w.Put(p.k.K);
  w.Put(p.k.cause);
  w.Put(p.k.frame_M);
  w.Put(p.k.frame_O);
  w.Put(p.k.box);
  w.Put(p.k.corners);
  w.Put(p.k.w_um);
}

Problem3D UnpackProblem3D(SpreadReader &in)
{
  Problem3D p;
  p.kind = in.Get<decltype(p.kind)>();
  p.profile = in.Get<decltype(p.profile)>();
  p.dz = in.Get<double>();
  p.cut_R = in.Get<double>();
  p.lab = in.Vector<std::uint8_t>();
  p.cond = in.Vector<std::int32_t>();
  p.maxdepth = in.Vector<double>();
  p.own = in.Vector<std::int32_t>();
  p.ground = in.Vector<std::int32_t>();
  p.readings.resize(in.Get<std::uint64_t>());
  for (Reading3D &r : p.readings)
  {
    r.O = in.Get<decltype(r.O)>();
    r.M = in.Get<decltype(r.M)>();
    r.a = in.Vector<double>();
    r.b = in.Vector<double>();
    r.s_off = in.Vector<std::int64_t>();
    r.s = in.Vector<double>();
    r.occ = in.Get<decltype(r.occ)>();
    r.dn = in.Get<decltype(r.dn)>();
    r.oc = in.Get<decltype(r.oc)>();
  }
  p.k.K = in.Get<decltype(p.k.K)>();
  p.k.cause = in.Get<decltype(p.k.cause)>();
  p.k.frame_M = in.Get<decltype(p.k.frame_M)>();
  p.k.frame_O = in.Get<decltype(p.k.frame_O)>();
  p.k.box = in.Get<decltype(p.k.box)>();
  p.k.corners = in.Get<decltype(p.k.corners)>();
  p.k.w_um = in.Get<double>();
  return p;
}

}  // namespace

// One block of the owners' reading pairs: the entries the block's owners are tested
// against (each once: whether its problem passed its check, its problem), then the owners
// (each: its problem, its pairs as the entry's place in the block, the entry's reading and
// the owner's): a Decision a pair, in the pairs' order (LibraryLookup::Decide3D: the
// routine Find3D itself calls).
std::string Within3DPairsKernel(std::string_view block)
{
  SpreadReader in{block};
  std::vector<Problem3D> entries(in.Get<std::uint64_t>());
  std::vector<std::uint8_t> checked(entries.size());
  for (std::size_t e = 0; e < entries.size(); e++)
  {
    checked[e] = in.Get<std::uint8_t>();
    entries[e] = UnpackProblem3D(in);
  }
  SpreadWriter w;
  const auto owners = in.Get<std::uint64_t>();
  for (std::uint64_t o = 0; o < owners; o++)
  {
    const Problem3D p = UnpackProblem3D(in);
    const auto pairs = in.Get<std::uint64_t>();
    for (std::uint64_t k = 0; k < pairs; k++)
    {
      const auto place = in.Get<std::uint32_t>();
      const auto reading = in.Get<std::int32_t>();
      const auto i_m = in.Get<std::int32_t>();
      const Decision d = LibraryLookup::Decide3D(p, entries.at(place),
                                                 checked.at(place) != 0, reading, i_m);
      w.Put<std::uint8_t>(d.within ? 1 : 0);
      w.Put<std::uint8_t>(d.cause);
    }
  }
  return std::move(w.out);
}

namespace
{

// THE OWNERS' READING PAIRS DECIDED OVER THE RANKS (the root, in a session of its spread):
// decisions[o][k] = Decide3D of pairs[o][k]. The owners that have pairs go out in
// contiguous blocks of about equal pair counts, one a rank; a block carries its owners'
// problems and, once each, the problems of the entries they are tested against (no list
// of the library goes to a rank). `blocks` (given): the blocks made.
std::vector<std::vector<Decision>>
SpreadDecisions3D(const LibraryLookup &lookup, const std::vector<LookupOwner3D> &owners,
                  const std::vector<std::vector<LibraryLookup::Pair3D>> &pairs,
                  const RootSpread &spread, std::int64_t *blocks)
{
  std::vector<std::vector<Decision>> decisions(owners.size());
  std::vector<std::size_t> with;  // the owners that have pairs, ascending
  std::uint64_t total = 0;
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    if (!pairs[o].empty())
    {
      with.push_back(o);
      total += pairs[o].size();
    }
  }
  if (with.empty())
  {
    return decisions;
  }
  // Block b is with[lo[b]] .. with[lo[b + 1] - 1]: K blocks, none empty.
  const std::size_t n = with.size(),
                    K = std::min<std::size_t>(static_cast<std::size_t>(spread.Size()), n);
  std::vector<std::size_t> lo(K + 1, n);
  lo[0] = 0;
  std::uint64_t so_far = 0;
  for (std::size_t i = 0, b = 1; i < n && b < K; i++)
  {
    so_far += pairs[with[i]].size();
    if (so_far * K >= total * b || n - (i + 1) == K - b)
    {
      lo[b++] = i + 1;
    }
  }
  std::vector<std::string> packed(K);
  for (std::size_t b = 0; b < K; b++)
  {
    std::map<std::size_t, std::uint32_t> place;  // an entry's place in this block
    std::vector<std::size_t> used;
    for (std::size_t i = lo[b]; i < lo[b + 1]; i++)
    {
      for (const auto &pair : pairs[with[i]])
      {
        if (place.emplace(pair.entry, static_cast<std::uint32_t>(used.size())).second)
        {
          used.push_back(pair.entry);
        }
      }
    }
    SpreadWriter w;
    w.Put<std::uint64_t>(used.size());
    for (const std::size_t e : used)
    {
      w.Put<std::uint8_t>(lookup.EntryChecked3D(e) ? 1 : 0);
      PackProblem3D(w, *lookup.library().entries[e].problem);
    }
    w.Put<std::uint64_t>(lo[b + 1] - lo[b]);
    for (std::size_t i = lo[b]; i < lo[b + 1]; i++)
    {
      PackProblem3D(w, owners[with[i]].problem);
      w.Put<std::uint64_t>(pairs[with[i]].size());
      for (const auto &pair : pairs[with[i]])
      {
        w.Put<std::uint32_t>(place.at(pair.entry));
        w.Put<std::int32_t>(pair.reading);
        w.Put<std::int32_t>(pair.i_m);
      }
    }
    packed[b] = std::move(w.out);
  }
  const std::vector<std::string> replies = spread.Run(SpreadKind::kWithin3DPairs, packed);
  for (std::size_t b = 0; b < K; b++)
  {
    SpreadReader in{replies[b]};
    for (std::size_t i = lo[b]; i < lo[b + 1]; i++)
    {
      auto &d = decisions[with[i]];
      d.resize(pairs[with[i]].size());
      for (auto &decision : d)
      {
        decision.within = in.Get<std::uint8_t>() != 0;
        decision.cause = in.Get<std::uint8_t>();
      }
    }
    if (in.at != in.in.size())
    {
      throw std::runtime_error(
          "identification v2 lookup: a block of reading pairs came back with more "
          "decisions than its pairs");
    }
  }
  if (blocks)
  {
    *blocks = static_cast<std::int64_t>(K);
  }
  return decisions;
}

}  // namespace

HandOver LookupRun(LibraryLookup &lookup, StoreRunKind run,
                   const std::vector<LookupOwner3D> &owners, const OwnerSpans &spans,
                   const PlaneMetalFunction &metal, const LookupStations &stations,
                   std::span<const owners::KeptChain> chains, StationAnswers given,
                   double *find3d_seconds, const RootSpread *spread,
                   Pairs3DSpread *spread_counts)
{
  HandOver h;
  h.run = run;
  h.raised = lookup.library().raised;
  // The 3D owners' answers and WEDGE nodes first: a claim-kind-1 station is read by the
  // counts only when an owner holding its stretch is at tier 3 (P6-R64).
  std::vector<LookupAnswer> found(owners.size());
  std::set<std::int32_t> tier3;  // the claim-kind-1 stretches of the tier-3 owners
  h.wedge_off.assign(1, 0);
  // With the root's spread (given): every owner's reading pairs first (Pairs3D on the
  // root: the finder; an input refusal caught where Find3D throws it), decided over the
  // ranks; then each owner's answer from them, in the owners' order as before.
  std::vector<std::vector<LibraryLookup::Pair3D>> pairs3d(spread ? owners.size() : 0);
  std::vector<std::vector<Decision>> decisions3d;
  std::vector<std::string> refused3d(pairs3d.size());  // an owner's refusal's words
  std::vector<std::uint8_t> is_refused3d(pairs3d.size(), 0);
  if (spread)
  {
    const auto started = std::chrono::steady_clock::now();
    std::int64_t window_rows = 0, pairs = 0, blocks = 0;
    for (std::size_t o = 0; o < owners.size(); o++)
    {
      try
      {
        pairs3d[o] = lookup.Pairs3D(owners[o], &window_rows);
        pairs += static_cast<std::int64_t>(pairs3d[o].size());
      }
      catch (const LookupInputError &e)
      {
        is_refused3d[o] = 1, refused3d[o] = e.what();
      }
    }
    const auto listed = std::chrono::steady_clock::now();
    decisions3d = SpreadDecisions3D(lookup, owners, pairs3d, *spread, &blocks);
    const auto decided = std::chrono::steady_clock::now();
    if (find3d_seconds)
    {
      *find3d_seconds += std::chrono::duration<double>(decided - started).count();
    }
    if (spread_counts)
    {
      *spread_counts = {window_rows, pairs, blocks,
                        std::chrono::duration<double>(listed - started).count(),
                        std::chrono::duration<double>(decided - listed).count()};
    }
  }
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    const auto started = std::chrono::steady_clock::now();
    try
    {
      if (!spread)
      {
        found[o] = lookup.Find3D(owners[o], metal);
      }
      else if (is_refused3d[o])
      {
        found[o] = InputRefused(refused3d[o]);
      }
      else
      {
        found[o] = lookup.Find3D(owners[o], metal, pairs3d[o], decisions3d[o]);
      }
    }
    catch (const LookupInputError &e)
    {
      found[o] = InputRefused(e.what());
    }
    if (find3d_seconds)
    {
      *find3d_seconds +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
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
  if (given.stop)
  {
    std::rethrow_exception(given.stop);  // after the 3D owners, where the loop met it
  }
  if (given.answers.size() != ns)
  {
    throw std::logic_error("the lookup: the stations' answers are not one a station");
  }
  std::vector<LookupAnswer> answers = std::move(given.answers);
  for (std::size_t s = 0; s < ns; s++)
  {
    const auto &st = stations.problems[s];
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
    w.Put(c.unread_contacts);              // WR-R50
    w.Put<std::uint8_t>(c.unread_places);  // WR-R54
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
    c.unread_contacts = r.Values<std::int32_t>();  // WR-R50
    c.unread_places = r.Get<std::uint8_t>();       // WR-R54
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

HandOver SlimHandOver(const HandOver &h)
{
  HandOver s;
  s.index_only = true;
  s.index_owners = h.OwnerCount(), s.index_runs = h.RunCount();
  s.run_claim_kind.reserve(s.index_runs);
  for (std::size_t r = 0; r < s.index_runs; r++)
  {
    s.run_claim_kind.push_back(h.RunClaimKind(r));
  }
  s.owner_runs_off = h.owner_runs_off, s.owner_runs = h.owner_runs;
  s.wedge_off = h.wedge_off, s.wedge = h.wedge;
  s.counts = h.counts, s.run = h.run;
  s.pairs_refused = h.pairs_refused, s.pairs_serving = h.pairs_serving;
  s.raised = h.raised, s.summary = h.summary;
  return s;
}

// The index form packed: its two counts and the runs' claim kinds, then the hand-over's
// own packed form of the rest (its owners, runs and records are empty there).
std::string PackIndexHandOver(const HandOver &s)
{
  Writer w;
  w.Put<std::uint64_t>(s.index_owners), w.Put<std::uint64_t>(s.index_runs);
  w.Put(s.run_claim_kind);
  w.out += PackHandOver(s);
  return std::move(w.out);
}

namespace
{

HandOver UnpackIndexHandOver(std::string_view bytes)
{
  Reader r{bytes};
  const auto owners = r.Get<std::uint64_t>(), runs = r.Get<std::uint64_t>();
  auto kinds = r.Values<std::uint8_t>();
  HandOver s = UnpackHandOver(bytes.substr(r.at));
  if (kinds.size() != runs || !s.owners.empty() || !s.runs.empty())
  {
    throw std::runtime_error(std::string(kLookupSite) +
                             ": a damaged index of the hand-over");
  }
  s.index_only = true, s.index_owners = owners, s.index_runs = runs;
  s.run_claim_kind = std::move(kinds);
  return s;
}

}  // namespace

HandOver BroadcastHandOver(MPI_Comm comm, const std::function<HandOver()> &work,
                           const HandOverPolicy &policy, std::array<std::size_t, 2> *packed)
{
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  // bytes: on the root the whole hand-over packed, then what is broadcast (the slim
  // form packed, or a stop's text); on the other ranks what they receive.
  std::string bytes;
  HandOver whole;  // the root's
  std::size_t whole_bytes = 0;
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
    if (head[0] == 0)
    {
      // The root's hand-over is what every rank held before: unpacked from its bytes.
      try
      {
        whole_bytes = bytes.size();
        whole = UnpackHandOver(bytes);
        bytes = PackIndexHandOver(SlimHandOver(whole));
      }
      catch (const std::exception &e)
      {
        head[0] = 1, bytes = e.what();
      }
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
  if (packed)
  {
    *packed = {rank == 0 ? whole_bytes : bytes.size(), bytes.size()};
  }
  return rank == 0 ? std::move(whole) : UnpackIndexHandOver(bytes);
}

namespace
{

// THE SPREAD'S PACKED FORMS (WR-R25 (A)), the Writer's form: a section problem, a station
// (what FindStation reads with no declared box: the number, side, sheet, problem) and the
// section entries (each one's place in the root's library; its row, refusal, K, the
// entry's 'flags' and 'not_built' members (CBOR: the bytes kept), its problem).
void PutSection(Writer &w, const SectionProblem &p)
{
  w.Put(p.disc);
  w.Put<double>(p.R), w.Put<double>(p.a), w.Put<double>(p.g), w.Put<double>(p.kappa);
  w.Put<std::uint8_t>(p.facing ? 1 : 0);
  w.Put<std::int32_t>(p.own_group);
  for (std::size_t j = 0; j < 2; j++)
  {
    w.Put(p.x0[j]), w.Put(p.x1[j]), w.Put(p.kind[j]), w.Put(p.group[j]);
  }
  w.Put(p.wall_sheet), w.Put(p.wall_x), w.Put(p.wall_depth), w.Put(p.wall_side);
  w.Put(p.image_x), w.Put(p.image_h), w.Put(p.image_parity);
}

SectionProblem GetSection(Reader &r)
{
  SectionProblem p;
  p.disc = r.Text();
  p.R = r.Get<double>(), p.a = r.Get<double>(), p.g = r.Get<double>();
  p.kappa = r.Get<double>();
  p.facing = r.Get<std::uint8_t>() != 0;
  p.own_group = r.Get<std::int32_t>();
  for (std::size_t j = 0; j < 2; j++)
  {
    p.x0[j] = r.Values<double>(), p.x1[j] = r.Values<double>();
    p.kind[j] = r.Values<std::uint8_t>(), p.group[j] = r.Values<std::int32_t>();
  }
  p.wall_sheet = r.Values<std::uint8_t>(), p.wall_x = r.Values<double>();
  p.wall_depth = r.Values<double>(), p.wall_side = r.Values<std::int8_t>();
  p.image_x = r.Values<double>(), p.image_h = r.Values<double>();
  p.image_parity = r.Values<std::int8_t>();
  return p;
}

void PutStation(Writer &w, const LookupStation &s)
{
  w.Put<std::int64_t>(s.station);
  w.Put<std::int32_t>(s.substrate_side);
  w.Put(s.sheet);
  PutSection(w, s.problem);
}

LookupStation GetStation(Reader &r)
{
  LookupStation s;
  s.station = r.Get<std::int64_t>();
  s.substrate_side = r.Get<std::int32_t>();
  s.sheet = r.Text();
  s.problem = GetSection(r);
  return s;
}

std::string PackSectionEntries(const LibraryLookup &lookup)
{
  Writer w;
  w.Put<std::uint8_t>(static_cast<std::uint8_t>(lookup.options().run));
  const auto entries = lookup.SectionEntries();
  w.Put<std::uint64_t>(entries.size());
  for (const auto i : entries)
  {
    const auto &e = lookup.library().entries[i];  // a bucket's: ranked, an object
    const auto &row = e.build.row;
    w.Put<std::uint64_t>(i);
    w.Put(row.family), w.Put(row.name), w.Put(row.state);
    w.Put<std::int64_t>(*row.rank);
    auto thin = nlohmann::json::object();
    for (const char *member : {"flags", "not_built"})
    {
      if (e.build.entry.contains(member))
      {
        thin[member] = e.build.entry.at(member);
      }
    }
    w.Put(nlohmann::json::to_cbor(thin));
    w.Put<std::uint8_t>(e.refusal ? 1 : 0);
    w.Put(e.refusal ? e.refusal->check : std::string());
    w.Put(e.refusal ? e.refusal->what : std::string());
    w.Put<std::uint8_t>(e.record.K);
    PutSection(w, *e.section);
  }
  return w.out;
}

// A rank's library: the section entries alone; `place`: each one's index on the root.
struct SectionEntries
{
  StoreRunKind run = StoreRunKind::kElectrostatic;
  Library library;
  std::vector<std::uint64_t> place;
};

SectionEntries GetSectionEntries(std::string_view bytes)
{
  Reader r{bytes};
  SectionEntries out;
  out.run = static_cast<StoreRunKind>(r.Get<std::uint8_t>());
  out.library.entries.resize(r.Get<std::uint64_t>());
  for (auto &e : out.library.entries)
  {
    out.place.push_back(r.Get<std::uint64_t>());
    auto &row = e.build.row;
    row.family = r.Text(), row.name = r.Text(), row.state = r.Text();
    row.rank = r.Get<std::int64_t>();
    e.build.entry = nlohmann::json::from_cbor(r.Values<std::uint8_t>());
    const bool refused = r.Get<std::uint8_t>() != 0;
    auto check = r.Text();
    auto what = r.Text();
    if (refused)
    {
      e.refusal = StoreRefusal{std::move(check), std::move(what)};
    }
    e.record.K = r.Get<std::uint8_t>();
    e.section = GetSection(r);
  }
  if (r.at != bytes.size())
  {
    r.Need(bytes.size() + 1);
  }
  return out;
}

// The rank's answers in the root's entry numbers (a candidate's entry, a refused pair's).
void PlaceAnswer(LookupAnswer &a, const std::vector<std::uint64_t> &place)
{
  for (auto &c : a.candidates)
  {
    c.entry = place.at(c.entry);
  }
  for (auto &pair : a.refused)
  {
    pair[0] = static_cast<std::int64_t>(place.at(static_cast<std::size_t>(pair[0])));
  }
}

constexpr int kSpreadTag = 7925;  // the spread's point-to-point messages

void SendBytes(MPI_Comm comm, const std::string &bytes, int to)
{
  const auto n = static_cast<std::int64_t>(bytes.size());
  MPI_Send(&n, 1, MPI_INT64_T, to, kSpreadTag, comm);
  for (std::int64_t at = 0; at < n; at += INT_MAX)
  {
    const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, n - at));
    MPI_Send(bytes.data() + at, k, MPI_CHAR, to, kSpreadTag, comm);
  }
}

std::string RecvBytes(MPI_Comm comm, int from)
{
  std::int64_t n = 0;
  MPI_Recv(&n, 1, MPI_INT64_T, from, kSpreadTag, comm, MPI_STATUS_IGNORE);
  std::string bytes(static_cast<std::size_t>(n), '\0');
  for (std::int64_t at = 0; at < n; at += INT_MAX)
  {
    const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, n - at));
    MPI_Recv(bytes.data() + at, k, MPI_CHAR, from, kSpreadTag, comm, MPI_STATUS_IGNORE);
  }
  return bytes;
}

void BcastBytes(MPI_Comm comm, std::string &bytes)
{
  auto n = static_cast<std::int64_t>(bytes.size());
  MPI_Bcast(&n, 1, MPI_INT64_T, 0, comm);
  bytes.resize(static_cast<std::size_t>(n));
  for (std::int64_t at = 0; at < n; at += INT_MAX)
  {
    const auto k = static_cast<int>(std::min<std::int64_t>(INT_MAX, n - at));
    MPI_Bcast(bytes.data() + at, k, MPI_CHAR, 0, comm);
  }
}

// The text BroadcastHandOver gives an exception (an unknown one: its words).
std::string WhatOf(const std::exception_ptr &stop)
{
  try
  {
    std::rethrow_exception(stop);
  }
  catch (const std::exception &e)
  {
    return e.what();
  }
  catch (...)
  {
    return "an unknown exception";
  }
}

// A rank's block: its library and stations unpacked and answered, the answers in the root's
// entry numbers; a failure outside FindStation drops them, a stop at the block's start.
StationAnswers AnswerBlock(const std::string &library, const std::string &block)
{
  StationAnswers out;
  try
  {
    const auto entries = GetSectionEntries(library);
    const ContactsFunction none = [](const LibraryEntry &) -> SheetContacts
    { throw std::logic_error("the spread: a station reads no contact rows"); };
    LibraryLookup lookup(entries.library, LookupOptions{entries.run, {}}, none);
    Reader r{block};
    std::vector<LookupStation> stations(r.Get<std::uint64_t>());
    for (auto &s : stations)
    {
      s = GetStation(r);
    }
    out = AnswerStations(lookup, stations);
    for (auto &a : out.answers)
    {
      PlaceAnswer(a, entries.place);
    }
  }
  catch (...)
  {
    out.answers.clear(), out.pairs.clear(), out.refused.clear();
    out.stop_at = 0, out.stop = std::current_exception();
  }
  return out;
}

// The reply to the root: pairs tested, seconds, a stop's text, the answers.
// A station's group key: the bytes of what FindStation reads of it with no declared box
// (its sheet side, its sheet's name, its whole problem) but its number.
std::string StationKey(const LookupStation &s)
{
  Writer w;
  PutStation(w, s);
  return w.out.substr(sizeof(std::int64_t));
}

// The distinct problems a rank answers in the spread (the ranks that answer are as many
// as these blocks need: the section entries go to them alone). A SIZE THAT TRADES SECONDS
// FOR MEMORY: each rank that answers holds the store's section entries while it does (0.6
// GiB on a chip of 22,545 representatives) and a distinct problem costs it about 1.5 ms
// there: 8,192 a rank: 53 ranks for that chip's 426,778 distinct problems at any rank
// count, about 15 s.
constexpr std::int64_t kStationBlock = 8192;

std::string PackReply(const StationAnswers &a, double seconds)
{
  Writer w;
  w.Put<std::int64_t>(a.pairs_tested);
  w.Put<double>(seconds);
  w.Put<std::uint8_t>(a.stop ? 1 : 0);
  w.Put(a.stop ? WhatOf(a.stop) : std::string());
  w.Put<std::uint64_t>(a.answers.size());
  for (const auto &answer : a.answers)
  {
    PutAnswer(w, answer);
  }
  w.Put(a.pairs), w.Put(a.refused);  // one an answer
  return w.out;
}

// The root's merge of the reply of the block [lo, lo + n): its answers appended and its
// stop kept while no stop came before it in station order (a later reply is read only for
// its pairs and seconds). A reply short of its block without a stop is refused.
void MergeReply(StationAnswers &out, const std::string &reply, std::int64_t lo,
                std::int64_t n, double &slowest)
{
  Reader r{reply};
  out.pairs_tested += r.Get<std::int64_t>();
  slowest = std::max(slowest, r.Get<double>());
  const bool stopped = r.Get<std::uint8_t>() != 0;
  const auto text = r.Text();
  const auto answered = static_cast<std::int64_t>(r.Get<std::uint64_t>());
  if (out.stop)
  {
    return;
  }
  if (stopped ? answered > n : answered != n)
  {
    throw std::runtime_error(std::string(kLookupSite) + ": a rank's answers are short");
  }
  std::vector<LookupAnswer> answers;
  answers.reserve(static_cast<std::size_t>(answered));
  for (std::int64_t k = 0; k < answered; k++)
  {
    answers.push_back(GetAnswer(r));
  }
  const auto pairs = r.Values<std::int64_t>();
  const auto refused = r.Values<std::uint8_t>();
  if (static_cast<std::int64_t>(pairs.size()) != answered ||
      static_cast<std::int64_t>(refused.size()) != answered)
  {
    throw std::runtime_error(std::string(kLookupSite) + ": a rank's answers are short");
  }
  out.answers.insert(out.answers.end(), std::make_move_iterator(answers.begin()),
                     std::make_move_iterator(answers.end()));
  out.pairs.insert(out.pairs.end(), pairs.begin(), pairs.end());
  out.refused.insert(out.refused.end(), refused.begin(), refused.end());
  if (stopped)
  {
    out.stop_at = lo + answered;
    out.stop = std::make_exception_ptr(std::runtime_error(text));
  }
}

}  // namespace

StationAnswers SpreadStationAnswers(MPI_Comm comm, const LibraryLookup *lookup,
                                    const std::vector<LookupStation> *stations,
                                    double *slowest)
{
  const int P = Mpi::Size(comm);
  int me = 0;
  MPI_Comm_rank(comm, &me);
  const bool root = Mpi::Root(comm);
  const auto started = std::chrono::steady_clock::now();
  const auto since = [&]()
  {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - started)
        .count();
  };
  // head: the mode (0 the root alone, 1 the spread, 2 the root failed), the distinct
  // problems D, the ranks K that answer them (the root one of them).
  std::array<std::int64_t, 3> head = {0, 0, 1};
  std::string library, failed;
  // THE GROUPS (no declared box): stations of the same key hold the same problem on the
  // same sheet side: one answer. group: by station; first: a group's first station.
  bool grouped = false;
  std::vector<std::int64_t> group, first;
  std::vector<LookupStation> distinct;  // the groups' first stations, where grouped
  if (root)
  {
    try
    {
      grouped = lookup->options().boxes.empty();
      if (grouped)
      {
        std::unordered_map<std::string, std::int64_t> at;
        group.reserve(stations->size());
        for (std::size_t s = 0; s < stations->size(); s++)
        {
          const auto [it, fresh] = at.try_emplace(StationKey((*stations)[s]),
                                                  static_cast<std::int64_t>(first.size()));
          if (fresh)
          {
            first.push_back(static_cast<std::int64_t>(s));
          }
          group.push_back(it->second);
        }
        distinct.reserve(first.size());
        for (const auto s : first)
        {
          distinct.push_back((*stations)[static_cast<std::size_t>(s)]);
        }
      }
      const auto D = static_cast<std::int64_t>(grouped ? first.size() : stations->size());
      // At least two ranks answer where there are two and two problems: the spread is
      // the way of every run of several ranks, a small one among them.
      const std::int64_t blocks = (D + kStationBlock - 1) / kStationBlock;
      const std::int64_t K =
          grouped
              ? std::min<std::int64_t>(P, std::max<std::int64_t>(D >= 2 ? 2 : 1, blocks))
              : 1;
      library = (K > 1) ? PackSectionEntries(*lookup) : "";
      head = {K > 1 ? 1 : 0, D, K};
    }
    catch (const std::exception &e)
    {
      failed = e.what(), head[0] = 2;
    }
  }
  MPI_Bcast(head.data(), 3, MPI_INT64_T, 0, comm);
  const std::int64_t D = head[1], K = head[2];
  // The answers of the distinct problems (of every station where not grouped), then each
  // station's: its group's answer; an input refusal's words carry the station's number, so
  // such a group is answered a station at a time, here.
  const auto expand = [&](StationAnswers of) -> StationAnswers
  {
    if (!grouped)
    {
      of.distinct = D, of.ranks = K;
      return of;
    }
    StationAnswers out;
    out.distinct = D, out.ranks = K;
    const auto answered = static_cast<std::int64_t>(of.answers.size());
    out.answers.reserve(stations->size());
    for (std::size_t s = 0; s < stations->size(); s++)
    {
      const std::int64_t g = group[s];
      if (g >= answered)  // the first station of the first group not answered: the stop
      {
        out.stop_at = static_cast<std::int64_t>(s), out.stop = of.stop;
        break;
      }
      if (of.refused[static_cast<std::size_t>(g)])
      {
        StationAnswers one =
            AnswerStations(*lookup, std::span<const LookupStation>(&(*stations)[s], 1));
        out.pairs_tested += one.pairs_tested;
        if (one.stop)
        {
          out.stop_at = static_cast<std::int64_t>(s), out.stop = one.stop;
          break;
        }
        out.answers.push_back(std::move(one.answers.front()));
        continue;
      }
      out.answers.push_back(of.answers[static_cast<std::size_t>(g)]);
      out.pairs_tested += of.pairs[static_cast<std::size_t>(g)];
    }
    return out;
  };
  if (head[0] != 1)
  {
    StationAnswers out;
    if (root && head[0] == 0)
    {
      out = expand(grouped ? AnswerStations(*lookup, distinct)
                           : AnswerStations(*lookup, *stations));
    }
    else if (root)
    {
      out.stop_at = 0, out.stop = std::make_exception_ptr(std::runtime_error(failed));
    }
    if (root && slowest)
    {
      *slowest = since();
    }
    return out;
  }
  // THE RANKS THAT ANSWER: K of them at an even stride (block i on rank i P / K; block 0
  // on the root): the section entries go to them alone, in one broadcast among them.
  const auto rank_of = [&](std::int64_t i) { return static_cast<int>(i * P / K); };
  std::int64_t mine = -1;
  for (std::int64_t i = 0; i < K && mine < 0; i++)
  {
    mine = (rank_of(i) == me) ? i : -1;
  }
  MPI_Comm answering = MPI_COMM_NULL;
  MPI_Comm_split(comm, mine >= 0 ? 0 : MPI_UNDEFINED, me, &answering);
  if (mine < 0)
  {
    return StationAnswers();
  }
  BcastBytes(answering, library);
  MPI_Comm_free(&answering);
  const auto lo = [&](std::int64_t i) { return D * i / K; };  // block i: [lo(i), lo(i + 1))
  if (!root)
  {
    const auto block = RecvBytes(comm, 0);
    std::string reply;
    try
    {
      reply = PackReply(AnswerBlock(library, block), since());
    }
    catch (...)
    {
      StationAnswers stop;
      stop.stop = std::make_exception_ptr(
          std::runtime_error(std::string(kLookupSite) + ": a rank's reply was not packed"));
      reply = PackReply(stop, since());
    }
    SendBytes(comm, reply, 0);
    return StationAnswers();
  }
  std::vector<std::exception_ptr> unsent(static_cast<std::size_t>(K));
  for (std::int64_t i = 1; i < K; i++)
  {
    Writer w;
    try
    {
      w.Put<std::uint64_t>(static_cast<std::uint64_t>(lo(i + 1) - lo(i)));
      for (auto s = lo(i); s < lo(i + 1); s++)
      {
        PutStation(w, distinct[static_cast<std::size_t>(s)]);
      }
    }
    catch (...)
    {
      w.out.clear(), unsent[static_cast<std::size_t>(i)] = std::current_exception();
    }
    SendBytes(comm, w.out, rank_of(i));
  }
  StationAnswers of = AnswerStations(
      *lookup,
      std::span<const LookupStation>(distinct.data(), static_cast<std::size_t>(lo(1))));
  double slow = since();
  for (std::int64_t i = 1; i < K; i++)
  {
    const auto reply = RecvBytes(comm, rank_of(i));
    try
    {
      if (!of.stop && unsent[static_cast<std::size_t>(i)])
      {
        of.stop_at = lo(i), of.stop = unsent[static_cast<std::size_t>(i)];
      }
      MergeReply(of, reply, lo(i), lo(i + 1) - lo(i), slow);
    }
    catch (...)
    {
      if (!of.stop)
      {
        of.stop_at = static_cast<std::int64_t>(of.answers.size());
        of.stop = std::current_exception();
      }
    }
  }
  StationAnswers out = expand(std::move(of));
  if (slowest)
  {
    *slowest = slow;
  }
  return out;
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
// offsets and conductors, CSR per candidate), its unread contact rows (stored vertex ids,
// CSR per candidate: WR-R50), and each answer's sub-causes (NOT-BUILT's cause, STAMP's
// check: the cause and fallback cause's bytes, CSR).
void Candidates(std::map<std::string, std::string> &files, const std::string &prefix,
                const std::vector<const LookupAnswer *> &answers)
{
  std::vector<std::uint8_t> reason, fallback, cause;
  std::vector<std::int64_t> off = {0}, cause_off = {0}, goff_off = {0}, goff, gc_off = {0},
                            uc_off = {0};
  std::vector<std::int32_t> rows, gc, uc;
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
      uc.insert(uc.end(), c.unread_contacts.begin(), c.unread_contacts.end());
      uc_off.push_back(static_cast<std::int64_t>(uc.size()));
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
  files[prefix + "_unread_contacts_off.npy"] = Npy("<i8", {uc_off.size()}, uc_off);
  files[prefix + "_unread_contacts.npy"] = Npy("<i4", {uc.size()}, uc);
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
  std::vector<double> s, at, places;
  for (const auto &run : h.runs)
  {
    runs.push_back(&run.answer);
    claim_kind.push_back(run.claim_kind);
    stretch.push_back(run.stretch), s.push_back(run.s_lo), s.push_back(run.s_hi);
    for (const auto &c : run.answer.candidates)  // WR-R54: each place not read, by key
    {
      for (int k = 0; k < 4; k++)
      {
        const int j = k / 2, side = (k % 2 == 0) ? -1 : 1;
        if ((c.unread_places >> ContactPlaceBit(j, side)) & 1)
        {
          places.insert(places.end(), {static_cast<double>(run.stretch), run.s_lo, run.s_hi,
                                       static_cast<double>(c.entry), static_cast<double>(j),
                                       static_cast<double>(side)});
        }
      }
    }
  }
  Candidates(files, "run", runs);
  files["run_claim_kind.npy"] = Npy("|u1", {claim_kind.size()}, claim_kind);
  files["run_stretch.npy"] = Npy("<i4", {stretch.size()}, stretch);
  files["run_s.npy"] = Npy("<f8", {s.size() / 2, 2}, s);
  // (stretch, s_lo, s_hi, candidate entry, sheet, side) a row (ContactPlaceBit's layout).
  files["run_unread_places.npy"] = Npy("<f8", {places.size() / 6, 6}, places);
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
