// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2handover.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2split.hpp"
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
// (entry, s_z, box entries) in rank; the places not read (WR-R54) are carried per station
// by the run's pieces, never a split (WR-R75).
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

// A cell's candidates' places not read (WR-R54), in rank.
std::vector<std::uint8_t> PlacesOf(const LookupAnswer &a)
{
  std::vector<std::uint8_t> out;
  for (const auto &c : a.candidates)
  {
    out.push_back(c.unread_places);
  }
  return out;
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
  for (const auto &st : stations)
  {
    try
    {
      out.answers.push_back(lookup.FindStation(st, &out.pairs_tested));
    }
    catch (const LookupInputError &e)
    {
      out.answers.push_back(InputRefused(e.what()));
    }
    catch (...)
    {
      out.stop_at = static_cast<std::int64_t>(out.answers.size());
      out.stop = std::current_exception();
      break;
    }
  }
  return out;
}

void PackProblem3D(SpreadWriter &w, const Problem3D &p)
{
  // A structured binding a type: a member added to one of them fails to compile here.
  const auto &[kind, profile, dz, cut_R, lab, cond, maxdepth, own, ground, readings, k] = p;
  w.Put(kind), w.Put(profile), w.Put(dz), w.Put(cut_R);
  w.PutVector(lab), w.PutVector(cond), w.PutVector(maxdepth), w.PutVector(own);
  w.PutVector(ground);
  w.Put<std::uint64_t>(readings.size());
  for (const Reading3D &r : readings)
  {
    const auto &[O, M, a, b, s_off, s, occ, dn, oc] = r;
    w.Put(O), w.Put(M), w.PutVector(a), w.PutVector(b), w.PutVector(s_off);
    w.PutVector(s), w.Put(occ), w.Put(dn), w.Put(oc);
  }
  const auto &[K, cause, frame_M, frame_O, box, corners, w_um] = k;
  w.Put(K), w.Put(cause), w.Put(frame_M), w.Put(frame_O), w.Put(box), w.Put(corners);
  w.Put(w_um);
}

Problem3D UnpackProblem3D(SpreadReader &in)
{
  Problem3D p;
  auto &[kind, profile, dz, cut_R, lab, cond, maxdepth, own, ground, readings, k] = p;
  kind = in.Get<decltype(kind)>(), profile = in.Get<decltype(profile)>();
  dz = in.Get<double>(), cut_R = in.Get<double>();
  lab = in.Vector<std::uint8_t>(), cond = in.Vector<std::int32_t>();
  maxdepth = in.Vector<double>(), own = in.Vector<std::int32_t>();
  ground = in.Vector<std::int32_t>();
  const auto n_readings = in.Get<std::uint64_t>();
  in.Need(n_readings);  // each reading holds more than a byte: a count past the bytes
  readings.resize(n_readings);
  for (Reading3D &r : readings)
  {
    auto &[O, M, a, b, s_off, s, occ, dn, oc] = r;
    O = in.Get<decltype(O)>(), M = in.Get<decltype(M)>();
    a = in.Vector<double>(), b = in.Vector<double>(), s_off = in.Vector<std::int64_t>();
    s = in.Vector<double>(), occ = in.Get<decltype(occ)>(), dn = in.Get<decltype(dn)>();
    oc = in.Get<decltype(oc)>();
  }
  auto &[K, cause, frame_M, frame_O, box, corners, w_um] = k;
  K = in.Get<decltype(K)>(), cause = in.Get<decltype(cause)>();
  frame_M = in.Get<decltype(frame_M)>(), frame_O = in.Get<decltype(frame_O)>();
  box = in.Get<decltype(box)>(), corners = in.Get<decltype(corners)>();
  w_um = in.Get<double>();
  return p;
}

std::string Within3DPairsKernel(std::string_view block)
{
  // The block: the entries' problems, then each owner's problem and pairs (the entry's
  // place in the block, the entry's reading, the owner's).
  SpreadReader in{block};
  const auto n_entries = in.Get<std::uint64_t>();
  in.Need(n_entries);  // each problem holds more than a byte
  std::vector<Problem3D> entries;
  entries.reserve(n_entries);
  for (std::uint64_t e = 0; e < n_entries; e++)
  {
    entries.push_back(UnpackProblem3D(in));
  }
  SpreadWriter w;
  const auto n_owners = in.Get<std::uint64_t>();
  for (std::uint64_t o = 0; o < n_owners; o++)
  {
    const Problem3D p = UnpackProblem3D(in);
    const auto n_pairs = in.Get<std::uint64_t>();
    for (std::uint64_t k = 0; k < n_pairs; k++)
    {
      const auto place = in.Get<std::uint32_t>();
      const auto reading = in.Get<std::int32_t>(), i_m = in.Get<std::int32_t>();
      const Decision d = LibraryLookup::Decide3D(p, entries.at(place), reading, i_m);
      w.Put<std::uint8_t>(d.within ? 1 : 0), w.Put<std::uint8_t>(d.cause);
    }
  }
  if (in.at != in.in.size())
  {
    throw std::runtime_error("identification v2 lookup: a block of reading pairs holds "
                             "bytes past its owners");
  }
  return std::move(w.out);
}

std::vector<std::vector<Decision>>
SpreadDecisions3D(const LibraryLookup &lookup, std::span<const LookupOwner3D> owners,
                  const std::vector<std::vector<LibraryLookup::Pair3D>> &pairs,
                  const RootSpread &spread, std::size_t call_bytes)
{
  if (pairs.size() != owners.size())
  {
    throw std::logic_error("identification v2 lookup: the reading pairs are not one list "
                           "an owner");
  }
  std::vector<std::vector<Decision>> decisions(owners.size());
  std::uint64_t total = 0;
  for (const auto &listed : pairs)
  {
    total += listed.size();
  }
  const auto ranks = static_cast<std::uint64_t>(std::max(1, spread.Size()));
  const std::uint64_t share = (total + ranks - 1) / ranks;  // a block's pairs
  const std::size_t block_bytes = std::max<std::size_t>(1, call_bytes / ranks);
  // The block being packed (its entries' problems, each once, and its owners' problems
  // and pairs) and the call being filled (its blocks and each block's owners [lo, hi)).
  SpreadWriter entries, owned;
  std::map<std::size_t, std::uint32_t> place;  // an entry's place in the block
  std::uint64_t block_owners = 0, block_pairs = 0;
  std::size_t block_lo = 0, call_size = 0;
  std::vector<std::string> call;
  std::vector<std::array<std::size_t, 2>> range;
  const auto run_call = [&]()
  {
    const std::vector<std::string> replies = spread.Run(SpreadKind::kWithin3DPairs, call);
    for (std::size_t b = 0; b < replies.size(); b++)
    {
      SpreadReader in{replies[b]};
      for (std::size_t o = range[b][0]; o < range[b][1]; o++)
      {
        decisions[o].resize(pairs[o].size());
        for (Decision &d : decisions[o])
        {
          d.within = in.Get<std::uint8_t>() != 0, d.cause = in.Get<std::uint8_t>();
        }
      }
      if (in.at != in.in.size())
      {
        throw std::runtime_error("identification v2 lookup: a block's reply holds more "
                                 "decisions than its pairs");
      }
    }
    call.clear(), range.clear(), call_size = 0;
  };
  const auto close_block = [&](std::size_t hi)
  {
    SpreadWriter w;
    w.Put<std::uint64_t>(place.size());
    w.out += entries.out;
    w.Put<std::uint64_t>(block_owners);
    w.out += owned.out;
    if (!call.empty() && call_size + w.out.size() > call_bytes)
    {
      run_call();
    }
    call_size += w.out.size();
    call.push_back(std::move(w.out)), range.push_back({block_lo, hi});
    entries.out.clear(), owned.out.clear(), place.clear();
    block_owners = block_pairs = 0, block_lo = hi;
  };
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    if (pairs[o].empty())
    {
      continue;
    }
    PackProblem3D(owned, owners[o].problem);
    owned.Put<std::uint64_t>(pairs[o].size());
    for (const auto &pair : pairs[o])
    {
      const auto [at, added] =
          place.emplace(pair.entry, static_cast<std::uint32_t>(place.size()));
      if (added)
      {
        PackProblem3D(entries, *lookup.library().entries.at(pair.entry).problem);
      }
      owned.Put(at->second), owned.Put(pair.reading), owned.Put(pair.i_m);
    }
    block_owners++, block_pairs += pairs[o].size();
    if (block_pairs >= share || entries.out.size() + owned.out.size() >= block_bytes)
    {
      close_block(o + 1);
    }
  }
  if (block_owners > 0)
  {
    close_block(owners.size());
  }
  if (!call.empty())
  {
    run_call();
  }
  return decisions;
}

std::string Finders3DKernel(std::string_view item)
{
  SpreadReader in{item};
  const Problem3D p = UnpackProblem3D(in);
  if (in.at != in.in.size())
  {
    throw std::runtime_error("identification v2 lookup: an owner's packed problem holds "
                             "bytes past its members");
  }
  if (const auto failed = CheckProblem3D(p); !failed.empty())
  {
    throw std::runtime_error("identification v2 lookup: an owner's finders: " + failed);
  }
  SpreadWriter w;
  w.Put<std::uint64_t>(p.readings.size());
  for (std::size_t im = 0; im < p.readings.size(); im++)
  {
    const Finder3D f = FinderNumbers3D(p, static_cast<int>(im));
    w.PutVector(f.V), w.PutVector(f.Psi), w.PutVector(f.Oc);
  }
  return std::move(w.out);
}

Finders3D ReadFinders3D(const LibraryLookup &lookup, std::span<const LookupOwner3D> owners,
                        std::size_t lo, const RootSpread &spread)
{
  Finders3D f;
  f.lo = f.hi = lo;
  std::vector<std::string> items;
  std::vector<std::size_t> at;  // the searched owners' places in the batch
  try
  {
    for (; f.hi < owners.size() && f.item_bytes < kSpreadCallBytes &&
           f.readings < kFinderReadings;
         f.hi++)
    {
      f.stop.emplace_back();
      try
      {
        if (!lookup.Searches3D(owners[f.hi]))
        {
          continue;
        }
      }
      catch (...)
      {
        f.stop.back() = std::current_exception();  // raised at the owner's turn
        continue;
      }
      SpreadWriter w;
      PackProblem3D(w, owners[f.hi].problem);
      f.item_bytes += w.out.size(), f.readings += owners[f.hi].problem.readings.size();
      items.push_back(std::move(w.out)), at.push_back(f.hi - lo);
    }
    f.of.resize(f.hi - lo);
    std::vector<std::string> replies =
        SpreadCall(spread, SpreadKind::kFinders3D, items).Results();
    items = {};
    for (std::size_t i = 0; i < replies.size(); i++)
    {
      const auto &readings = owners[lo + at[i]].problem.readings;
      SpreadReader in{replies[i]};
      if (in.Get<std::uint64_t>() != readings.size())
      {
        throw std::runtime_error("identification v2 lookup: a reply holds another count of "
                                 "finders than its owner's readings");
      }
      auto &of = f.of[at[i]];
      of.resize(readings.size());
      for (Finder3D &x : of)
      {
        x.V = in.Vector<double>(), x.Psi = in.Vector<double>();
        x.Oc = in.Vector<std::int8_t>();
      }
      if (in.at != in.in.size())
      {
        throw std::runtime_error("identification v2 lookup: a reply holds bytes past its "
                                 "owner's finders");
      }
      f.reply_bytes += replies[i].size();
      std::string().swap(replies[i]);
    }
    f.owners = at.size(), f.read = true;
  }
  catch (const std::exception &)
  {
    f.read = false, f.stop.clear(), f.of.clear();  // the owners searched on the root
    f.hi = std::max(f.hi, std::min(lo + 1, owners.size()));
  }
  return f;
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

// One round of the owners' reading pairs, owners [lo, hi): each owner's pairs or the
// exception Pairs3D threw for it, and their decisions (decided false: the spread failed;
// the round's owners are answered by Find3D, which raises their stops itself).
struct Round3D
{
  std::size_t lo = 0, hi = 0;
  bool decided = false;
  std::vector<std::vector<LibraryLookup::Pair3D>> pairs;
  std::vector<std::vector<Decision>> decisions;
  std::vector<std::exception_ptr> stop;
};

// Owner o's pairs: by Pairs3D with its finders where the batch holding it was read, else
// by Pairs3D on the root; its finders freed as taken.
std::vector<LibraryLookup::Pair3D> PairsOf(const LibraryLookup &lookup,
                                           const LookupOwner3D &owner, std::size_t o,
                                           Finders3D &finders)
{
  if (!finders.read || o < finders.lo || o >= finders.hi)
  {
    return lookup.Pairs3D(owner);
  }
  if (const std::exception_ptr &stop = finders.stop[o - finders.lo])
  {
    std::rethrow_exception(stop);
  }
  const std::vector<Finder3D> of = std::move(finders.of[o - finders.lo]);
  return of.empty() ? std::vector<LibraryLookup::Pair3D>{} : lookup.Pairs3D(owner, of);
}

// The round from owner lo: owners listed until their pairs fill kSpreadCallBytes; with
// more than one rank, the next batch of finders read where an owner is past `finders`.
Round3D DecideRound3D(const LibraryLookup &lookup, const std::vector<LookupOwner3D> &owners,
                      std::size_t lo, const RootSpread &spread, Finders3D &finders,
                      FindersRead3D *finders_read)
{
  Round3D r;
  r.lo = r.hi = lo;
  for (std::size_t listed = 0; r.hi < owners.size() && listed < kSpreadCallBytes; r.hi++)
  {
    if (spread.Size() > 1 && r.hi >= finders.hi)
    {
      finders = ReadFinders3D(lookup, owners, r.hi, spread);
      if (finders.read && finders_read)
      {
        finders_read->owners += finders.owners, finders_read->readings += finders.readings;
      }
    }
    r.pairs.emplace_back(), r.stop.emplace_back();
    try
    {
      r.pairs.back() = PairsOf(lookup, owners[r.hi], r.hi, finders);
    }
    catch (...)
    {
      r.stop.back() = std::current_exception();  // raised at the owner's turn
    }
    listed += r.pairs.back().size() * sizeof(LibraryLookup::Pair3D);
  }
  try
  {
    r.decisions = SpreadDecisions3D(lookup, std::span(owners).subspan(lo, r.hi - lo),
                                    r.pairs, spread);
    r.decided = true;
  }
  catch (const std::exception &)
  {
    r.decided = false;
  }
  return r;
}

}  // namespace

HandOver LookupRun(LibraryLookup &lookup, StoreRunKind run,
                   const std::vector<LookupOwner3D> &owners, const OwnerSpans &spans,
                   const PlaneMetalFunction &metal, const LookupStations &stations,
                   std::span<const owners::KeptChain> chains, StationAnswers given,
                   double *find3d_seconds, const RootSpread *spread,
                   FindersRead3D *finders_read)
{
  HandOver h;
  h.run = run;
  h.raised = lookup.library().raised;
  // The 3D owners' answers and WEDGE nodes first: a claim-kind-1 station is read by the
  // counts only when an owner holding its stretch is at tier 3 (P6-R64).
  std::vector<LookupAnswer> found(owners.size());
  std::set<std::int32_t> tier3;  // the claim-kind-1 stretches of the tier-3 owners
  h.wedge_off.assign(1, 0);
  Round3D round;      // with the spread: the owners' pairs and decisions, a round at a time
  Finders3D finders;  // with more than one rank: the owners' finders, a batch at a time
  for (std::size_t o = 0; o < owners.size(); o++)
  {
    const auto started = std::chrono::steady_clock::now();
    if (spread && o == round.hi)
    {
      round = DecideRound3D(lookup, owners, o, *spread, finders, finders_read);
    }
    try
    {
      const std::size_t k = o - round.lo;
      if (!spread || !round.decided)
      {
        found[o] = lookup.Find3D(owners[o], metal);
      }
      else if (round.stop[k])
      {
        std::rethrow_exception(round.stop[k]);
      }
      else
      {
        found[o] = lookup.Find3D(owners[o], metal, round.pairs[k], round.decisions[k]);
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
    const auto places = PlacesOf(answers[s]);
    if (last && last->claim_kind == stations.claim_kind[s] &&
        last->stretch == stations.stretch[s] && last->s_hi == stations.s_lo[s] &&
        SameAnswer(last->answer, answers[s]))
    {
      last->s_hi = stations.s_hi[s];
      const std::size_t n = places.size();
      if (!std::equal(places.begin(), places.end(), last->places.end() - n))
      {
        last->places_s.push_back(stations.s_lo[s]);  // a new piece of places (WR-R75)
        last->places.insert(last->places.end(), places.begin(), places.end());
      }
      for (std::size_t k = 0; k < n; k++)  // the answer's: the union of the pieces'
      {
        last->answer.candidates[k].unread_places |= places[k];
      }
    }
    else
    {
      auto &run = h.runs.emplace_back();
      run.claim_kind = stations.claim_kind[s], run.stretch = stations.stretch[s];
      run.s_lo = stations.s_lo[s], run.s_hi = stations.s_hi[s], run.answer = answers[s];
      run.places_s = {stations.s_lo[s]}, run.places = places;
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

std::pair<std::vector<double>, std::vector<std::uint8_t>>
RunPlacePieces(const StationRun &run)
{
  if (!run.places_s.empty())
  {
    if (run.places.size() != run.places_s.size() * run.answer.candidates.size())
    {
      throw std::logic_error("the hand-over: a run's places are not pieces x candidates");
    }
    return {run.places_s, run.places};
  }
  return {{run.s_lo}, PlacesOf(run.answer)};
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
    PutValues(std::span<const T>(v));
  }
  template <class T>
  void PutValues(std::span<const T> v)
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
    w.Put(run.places_s), w.Put(run.places);  // WR-R75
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
    run.places_s = r.Values<double>(), run.places = r.Values<std::uint8_t>();  // WR-R75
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

std::string PackHandOverIndex(const RouteHandOver &h)
{
  Writer w;
  w.Put<std::uint64_t>(h.OwnerCount());
  std::vector<std::uint8_t> claim_kind(h.RunCount());
  for (std::size_t r = 0; r < claim_kind.size(); r++)
  {
    claim_kind[r] = h.RunClaimKind(r);
  }
  w.Put(claim_kind);
  w.PutValues(h.OwnerRunsOff()), w.PutValues(h.OwnerRuns());
  return std::move(w.out);
}

RouteHandOver UnpackHandOverIndex(std::string_view bytes)
{
  Reader r{bytes};
  RouteHandOver h;
  h.index_ = true;
  h.owner_count_ = r.Get<std::uint64_t>();
  h.claim_kind_ = r.Values<std::uint8_t>();
  h.owner_runs_off_ = r.Values<std::int64_t>(), h.owner_runs_ = r.Values<std::int64_t>();
  if (r.at != bytes.size())
  {
    throw std::runtime_error(std::string(kLookupSite) +
                             ": bytes after the hand-over's index");
  }
  // The index's shape, read through its own accessors (so that a read of the broadcast's
  // index that could answer wrong is a stop the broadcast tells on every rank): the owners'
  // count + 1 non-decreasing offsets from 0 to the owner runs' count, each owner run a run.
  const auto off = h.OwnerRunsOff();
  const auto runs = h.OwnerRuns();
  bool shaped = off.size() == h.OwnerCount() + 1 && off.front() == 0 &&
                off.back() == static_cast<std::int64_t>(runs.size());
  for (std::size_t o = 1; shaped && o < off.size(); o++)
  {
    shaped = off[o - 1] <= off[o];
  }
  for (std::size_t k = 0; shaped && k < runs.size(); k++)
  {
    shaped = runs[k] >= 0 && runs[k] < static_cast<std::int64_t>(h.RunCount());
  }
  if (!shaped)
  {
    throw std::runtime_error(std::string(kLookupSite) +
                             ": the hand-over's index is not an owner-to-run index of " +
                             std::to_string(h.OwnerCount()) + " owners and " +
                             std::to_string(h.RunCount()) + " runs");
  }
  return h;
}

namespace
{

// A read the held form cannot answer (the whole on a rank that holds the index; any read of
// an unset form): a defect, never an empty answer.
[[noreturn]] void HandOverReadStop(const std::source_location &reader, const char *read,
                                   const char *held)
{
  int rank = -1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  std::fprintf(stderr,
               "IDENTIFICATION v2 STOP: %s read by %s (%s:%u) on rank %d, which holds %s: "
               "aborting all ranks\n",
               read, reader.function_name(), reader.file_name(),
               static_cast<unsigned>(reader.line()), rank, held);
  std::fflush(stderr);
  MPI_Abort(MPI_COMM_WORLD, 1);
  std::abort();
}

[[noreturn]] void WholeReadOnIndex(const std::source_location &reader)
{
  HandOverReadStop(reader,
                   "the hand-over's whole (owners, runs, records, wedge nodes, its pack)",
                   "its index only");
}

}  // namespace

void RouteHandOver::UnsetRead(const std::source_location &reader)
{
  HandOverReadStop(reader, "the hand-over", "it unset (made by default or moved from)");
}

RouteHandOver::RouteHandOver(RouteHandOver &&other) noexcept
  : whole_(std::exchange(other.whole_, std::nullopt)),
    index_(std::exchange(other.index_, false)), owner_count_(other.owner_count_),
    claim_kind_(std::move(other.claim_kind_)),
    owner_runs_off_(std::move(other.owner_runs_off_)),
    owner_runs_(std::move(other.owner_runs_))
{
}

RouteHandOver &RouteHandOver::operator=(RouteHandOver &&other) noexcept
{
  if (this != &other)
  {
    whole_ = std::exchange(other.whole_, std::nullopt);
    index_ = std::exchange(other.index_, false), owner_count_ = other.owner_count_;
    claim_kind_ = std::move(other.claim_kind_);
    owner_runs_off_ = std::move(other.owner_runs_off_);
    owner_runs_ = std::move(other.owner_runs_);
  }
  return *this;
}

const HandOver &RouteHandOver::Whole(std::source_location reader) const
{
  Held(reader);
  if (!whole_)
  {
    WholeReadOnIndex(reader);
  }
  return *whole_;
}

HandOver &RouteHandOver::Whole(std::source_location reader)
{
  Held(reader);
  if (!whole_)
  {
    WholeReadOnIndex(reader);
  }
  return *whole_;
}

RouteHandOver BroadcastHandOver(MPI_Comm comm, const std::function<HandOver()> &work,
                                const HandOverPolicy &policy)
{
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  std::string bytes;
  RouteHandOver held;
  std::array<std::int64_t, 2> head = {0, 0};  // 0 the index, 1 a stop; the byte count
  if (rank == 0)
  {
    // Every stop the root can raise is told to every rank before any other collective. The
    // root holds its own packed bytes unpacked (the form every rank held before); every
    // other rank is sent the index.
    try
    {
      {
        const auto h = work();
        bytes = HandOverStop(h, policy);
        head[0] = bytes.empty() ? 0 : 1;
        if (bytes.empty())
        {
          bytes = PackHandOver(h);
        }
      }
      if (head[0] == 0)
      {
        held = RouteHandOver(UnpackHandOver(bytes));
        bytes = PackHandOverIndex(held);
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
  // Every other rank reads its index; a failure there (a defect) is told on every rank.
  std::string unread;
  if (rank != 0)
  {
    try
    {
      held = UnpackHandOverIndex(bytes);
    }
    catch (const std::exception &e)
    {
      unread = e.what();
    }
  }
  int failed = unread.empty() ? 0 : 1;
  MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, comm);
  if (failed != 0)
  {
    throw std::runtime_error(std::string(kLookupSite) +
                             ": the hand-over's index not read on " +
                             (unread.empty() ? "another rank" : "this rank: " + unread));
  }
  return held;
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
    out.answers.clear(), out.stop_at = 0, out.stop = std::current_exception();
  }
  return out;
}

// The reply to the root: pairs tested, seconds, a stop's text, the answers.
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
  for (std::int64_t k = 0; k < answered; k++)
  {
    out.answers.push_back(GetAnswer(r));
  }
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
  const bool root = Mpi::Root(comm);
  const auto started = std::chrono::steady_clock::now();
  const auto since = [&]()
  {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - started)
        .count();
  };
  // The head: 1 spread; 0 answered on the root alone (one rank, or declared boxes); 2 the
  // root could not pack its section entries (a stop). Then the stations' count.
  std::array<std::int64_t, 2> head = {0, 0};
  std::string library, failed;
  if (root)
  {
    head[1] = static_cast<std::int64_t>(stations->size());
    try
    {
      library =
          (P > 1 && lookup->options().boxes.empty()) ? PackSectionEntries(*lookup) : "";
      head[0] = library.empty() ? 0 : 1;
    }
    catch (const std::exception &e)
    {
      failed = e.what(), head[0] = 2;
    }
  }
  MPI_Bcast(head.data(), 2, MPI_INT64_T, 0, comm);
  StationAnswers out;
  if (head[0] != 1)
  {
    if (root && head[0] == 0)
    {
      out = AnswerStations(*lookup, *stations);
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
  BcastBytes(comm, library);
  const auto lo = [&](int r) { return head[1] * r / P; };  // block r: [lo(r), lo(r + 1))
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
    return out;
  }
  // The root: each block sent (a block it could not pack: sent empty, its stop kept).
  std::vector<std::exception_ptr> unsent(static_cast<std::size_t>(P));
  for (int r = 1; r < P; r++)
  {
    Writer w;
    try
    {
      w.Put<std::uint64_t>(static_cast<std::uint64_t>(lo(r + 1) - lo(r)));
      for (auto s = lo(r); s < lo(r + 1); s++)
      {
        PutStation(w, (*stations)[static_cast<std::size_t>(s)]);
      }
    }
    catch (...)
    {
      w.out.clear(), unsent[static_cast<std::size_t>(r)] = std::current_exception();
    }
    SendBytes(comm, w.out, r);
  }
  out = AnswerStations(*lookup, std::span<const LookupStation>(
                                    stations->data(), static_cast<std::size_t>(lo(1))));
  double slow = since();
  for (int r = 1; r < P; r++)
  {
    const auto reply = RecvBytes(comm, r);
    try
    {
      if (!out.stop && unsent[static_cast<std::size_t>(r)])
      {
        out.stop_at = lo(r), out.stop = unsent[static_cast<std::size_t>(r)];
      }
      MergeReply(out, reply, lo(r), lo(r + 1) - lo(r), slow);
    }
    catch (...)
    {
      if (!out.stop)
      {
        out.stop_at = static_cast<std::int64_t>(out.answers.size());
        out.stop = std::current_exception();
      }
    }
  }
  if (slowest)
  {
    *slowest = slow;
  }
  out.library_bytes = static_cast<std::int64_t>(library.size());  // the same to every rank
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
    const auto [starts, bits] = RunPlacePieces(run);  // WR-R54, R75: by piece, by key
    const std::size_t n = run.answer.candidates.size();
    for (std::size_t p = 0; p < starts.size() && n > 0; p++)
    {
      const double hi = (p + 1 < starts.size()) ? starts[p + 1] : run.s_hi;
      for (std::size_t i = 0; i < n; i++)
      {
        for (int k = 0; k < 4; k++)
        {
          const int j = k / 2, side = (k % 2 == 0) ? -1 : 1;
          if ((bits[p * n + i] >> ContactPlaceBit(j, side)) & 1)
          {
            places.insert(places.end(),
                          {static_cast<double>(run.stretch), starts[p], hi,
                           static_cast<double>(run.answer.candidates[i].entry),
                           static_cast<double>(j), static_cast<double>(side)});
          }
        }
      }
    }
  }
  Candidates(files, "run", runs);
  files["run_claim_kind.npy"] = Npy("|u1", {claim_kind.size()}, claim_kind);
  files["run_stretch.npy"] = Npy("<i4", {stretch.size()}, stretch);
  files["run_s.npy"] = Npy("<f8", {s.size() / 2, 2}, s);
  // (stretch, the piece's s_lo and s_hi, candidate entry, sheet, side) a row (WR-R75;
  // ContactPlaceBit's layout).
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
