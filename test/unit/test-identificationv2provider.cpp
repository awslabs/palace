// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include "identificationv2fcalldigest.hpp"
#include "identificationv2polylines.hpp"
#include "identificationv2statementio.hpp"
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2spread.hpp"
#include "utils/npyarray.hpp"

using namespace palace;

namespace
{

//
// TEST-ONLY: THE PINNED MAP'S RECORD
// (test/identificationv2/provider/record_statement_calls.py, ruling P3-R9): per chain, in
// P2's per-chain asset order, the statement calls the pinned map made (kind 0 read, 1
// section_stretches, 2 arc_length_of; phase; the map's stack of provider functions;
// argument bits; result fields), the guard's calls per provider site and stack, and the
// map's own outputs (its records and the main reading's fields).
//
struct RecordColumns
{
  std::map<std::string, std::vector<double>> f;
  std::map<std::string, std::vector<std::int64_t>> i;
  std::map<std::string, std::vector<std::uint8_t>> u;
  std::map<std::string, std::vector<std::int8_t>> s;
  std::vector<std::string> strings, stacks;
};

template <typename T>
std::vector<T> Copy(const npy::NpyArray &a)
{
  std::vector<T> v(a.data.size() / sizeof(T));
  std::memcpy(v.data(), a.data.data(), v.size() * sizeof(T));
  return v;
}

std::vector<std::string> Strings(const RecordColumns &r, const std::string &name)
{
  const auto &b = r.u.at(name);
  const auto &off = r.i.at(name + ".off");
  std::vector<std::string> out;
  for (std::size_t k = 0; k + 1 < off.size(); k++)
  {
    out.emplace_back(b.begin() + off[k], b.begin() + off[k + 1]);
  }
  return out;
}

RecordColumns LoadRecord(const fs::path &path)
{
  RecordColumns r;
  for (const auto &[name, a] : identv2::io::ReadColumns(path))
  {
    if (a.descr == "<f8")
      r.f[name] = Copy<double>(a);
    else if (a.descr == "<i8")
      r.i[name] = Copy<std::int64_t>(a);
    else if (a.descr == "|u1")
      r.u[name] = Copy<std::uint8_t>(a);
    else if (a.descr == "|i1")
      r.s[name] = Copy<std::int8_t>(a);
    else
      throw std::runtime_error("record column " + name + " of dtype " + a.descr);
  }
  r.strings = Strings(r, "strings"), r.stacks = Strings(r, "stacks");
  return r;
}

// THE CALLS EACH COMMIT OF P3 PORTS, by the pinned map's stack (record_statement_calls.py's
// stacks, 'suite_read>classify>' dropped): a stack is ported when every frame in it is a
// ported function of [PRh] (commit 2: the arms, the cut, the pieces, the read; commit 3:
// the risks, variants, merge pairs, the appear bands); a call or a site under another stack
// is a later commit's and is counted apart, never compared.
const std::set<std::string> kPortedFrames = {"provider_map",
                                             "_wm",        // round 19i: WM
                                             "_f_radius",  // round 19i: the coded factors
                                             "<genexpr>",
                                             "<lambda>",
                                             "_split",
                                             "member_arm",
                                             "member_arms",
                                             "arm_class",
                                             "radius_arc",
                                             "_window_class",
                                             "read",
                                             "_inside",
                                             "_pos_tan",
                                             "_risks",
                                             "_class_edges_near",
                                             "_arm_variants",
                                             "_decomp_arms",
                                             "_vjoin_floor",
                                             "_merge_gap",
                                             "_free_sources",
                                             "free",
                                             "_appear_bands",
                                             "ctx_corners",
                                             "_fcc",
                                             "_reach",
                                             "in_facing_domain",
                                             "_ctx_read",
                                             "_chord_dev",
                                             "_fn",
                                             "_uncertain_corners",
                                             "mesh_dependent",
                                             "offset_intervals",
                                             "_offset_reach"};

// The frames of a stack: '>'-joined names, a name like '<lambda>' holding its own '>'.
bool PortedStack(const std::string &stack)
{
  for (std::size_t i = 0; i < stack.size();)
  {
    const std::size_t end = stack[i] == '<' ? stack.find('>', i) + 1 : stack.find('>', i);
    const std::size_t stop = end == std::string::npos ? stack.size() : end;
    if (!kPortedFrames.count(stack.substr(i, stop - i)))
    {
      return false;
    }
    i = stop + 1;
  }
  return true;
}

std::string Stack(const RecordColumns &r, std::int64_t k)
{
  const std::string s = r.stacks.at(k), head = "suite_read>classify>";
  return s.rfind(head, 0) == 0 ? s.substr(head.size()) : s;
}

// THE NEAR DISTANCE OF THE REPLAY (P3-R9 (3)), with its measured basis (REPORT step 20):
// the smallest spacing of two recorded arguments of one kind in one chain of the map set is
// 7.6e-16 R for arc_length_of (no tolerance stays far below it: exact bits only, as for
// section_stretches: one call a chain) and 2.33 R for read's points (1e-9 R, far below it).
constexpr double kNearReadR = 1e-9;

// THE REPLAY (P3-R9 (3)) of one chain's recorded statement calls: a call is answered by the
// recorded call of its kind with the same argument bits (exact), else by the nearest within
// the near distance (NEAR, listed); beyond it the call is MISSING (an exception: the test
// fails). The calls made are logged in order against the record's ported calls.
class Replay
{
public:
  Replay(const RecordColumns &r, std::size_t chain) : r_(r)
  {
    const auto &off = r.i.at("calls.off");
    for (auto k = off[chain]; k < off[chain + 1]; k++)
    {
      all_.push_back(k);
      if (PortedStack(Stack(r, r.i.at("calls.stack")[k])))
      {
        ported_.push_back(k);
      }
    }
  }
  identv2::StatementCalls Calls();
  bool SequenceEqual() const { return made == ported_; }
  std::size_t Ported() const { return ported_.size(); }
  std::size_t Unported() const { return all_.size() - ported_.size(); }
  std::vector<std::int64_t> made;  // per call made, the record's call answering it
  long exact = 0, near = 0;
  std::vector<std::string> near_list;

private:
  std::int64_t Match(int kind, const std::vector<double> &arg, double near_um);
  identv2::PointReading Reading(std::int64_t k) const;
  const RecordColumns &r_;
  std::vector<std::int64_t> all_, ported_;
};

std::int64_t Replay::Match(int kind, const std::vector<double> &arg, double near_um)
{
  const auto &K = r_.s.at("calls.kind");
  const auto &ao = r_.i.at("calls.arg.off");
  const auto &A = r_.f.at("calls.arg");
  auto sized = [&](std::int64_t k)
  { return K[k] == kind && ao[k + 1] - ao[k] == static_cast<std::int64_t>(arg.size()); };
  auto same = [&](std::int64_t k)
  { return sized(k) && std::memcmp(A.data() + ao[k], arg.data(), arg.size() * 8) == 0; };
  if (made.size() < ported_.size() && same(ported_[made.size()]))
  {
    return exact++, ported_[made.size()];
  }
  for (auto k : all_)
  {
    if (same(k))
    {
      return exact++, k;
    }
  }
  std::int64_t best = -1;
  double dist = near_um;
  for (auto k : all_)
  {
    double d = 0.0;
    for (std::size_t j = 0; sized(k) && j < arg.size(); j++)
    {
      d = std::max(d, std::abs(A[ao[k] + j] - arg[j]));
    }
    if (sized(k) && (d < dist || (best < 0 && d <= dist)))  // the first nearest
    {
      dist = d, best = k;
    }
  }
  if (best < 0)
  {
    throw std::runtime_error("replay: a call of kind " + std::to_string(kind) +
                             " not recorded");
  }
  near_list.push_back("kind " + std::to_string(kind) + " max |d| " + std::to_string(dist));
  return near++, best;
}

identv2::PointReading Replay::Reading(std::int64_t k) const
{
  identv2::PointReading o;
  auto span = [&](const std::string &f)
  {
    const auto &off = r_.i.at("calls." + f + ".off");
    return std::pair(off[k], off[k + 1]);
  };
  auto fill = [&](auto &dst, const auto &src, const std::string &f)
  {
    const auto [a, b] = span(f);
    for (auto j = a; j < b; j++)
    {
      dst.push_back(static_cast<std::decay_t<decltype(dst[0])>>(src[j]));
    }
  };
  fill(o.code, r_.s.at("calls.code"), "code"),
      fill(o.theta, r_.f.at("calls.theta"), "theta");
  fill(o.L, r_.f.at("calls.L"), "L"), fill(o.nsub, r_.i.at("calls.nsub"), "nsub");
  fill(o.kR, r_.f.at("calls.kR"), "kR"), fill(o.band, r_.u.at("calls.band"), "band");
  fill(o.mask, r_.i.at("calls.mask"), "mask"),
      fill(o.coarse, r_.u.at("calls.coarse"), "coarse");
  fill(o.poly, r_.u.at("calls.poly"), "poly"), fill(o.tail, r_.u.at("calls.tail"), "tail");
  fill(o.tail_cls, r_.s.at("calls.tail_cls"), "tail_cls");
  return o;
}

identv2::StatementCalls Replay::Calls()
{
  identv2::StatementCalls c;
  const auto &out = r_.f.at("calls.out");
  const auto &oo = r_.i.at("calls.out.off");
  c.arc_length_of = [this, &out, &oo](double L)
  {
    const auto k = Match(2, {L}, 0.0);
    made.push_back(k);
    return out[oo[k]];
  };
  c.section_stretches = [this, &out, &oo](const identv2::Guard &,
                                          std::span<const std::array<double, 2>> ext,
                                          double T, bool closed)
  {
    std::vector<double> arg = {T, closed ? 1.0 : 0.0};
    for (const auto &e : ext)
    {
      arg.push_back(e[0]), arg.push_back(e[1]);
    }
    const auto k = Match(1, arg, 0.0);
    made.push_back(k);
    std::vector<std::array<double, 2>> st;
    for (auto j = oo[k]; j < oo[k + 1]; j += 2)
    {
      st.push_back({out[j], out[j + 1]});
    }
    return st;
  };
  c.read = [this](const identv2::Guard &, const identv2::ChainReading &,
                  std::span<const double> q)
  {
    const auto k = Match(0, std::vector<double>(q.begin(), q.end()),
                         kNearReadR * identv2::kRStatementUm);
    made.push_back(k);
    return Reading(k);
  };
  return c;
}

// THE CONTEXT READ'S PAIR SITES (ruling P3-R11): each compares one coordinate of every
// (point, row) pair it is given, so the product's prune gives them fewer values (and flips)
// than the file's box; its row sites compare the box rows in both forms.
const std::set<std::string> kPairSites = {"prov:344:15", "prov:344:41", "prov:344:63",
                                          "prov:351:39", "prov:305:33", "prov:305:73",
                                          "prov:285:8",  "prov:288:20", "prov:349:28"};
// THE OFFSET READ'S PAIR SITES (ruling P3-R12): one call a (sub-cluster, row) pair, so the
// product's candidates give them fewer calls than the file's every other chain's row.
const std::set<std::string> kOffsetPairSites = {"prov:998:19", "prov:1002:19"};

// The guard's calls per provider site, as the record's _rec counts them: calls, values,
// flips; at a factor row (P3-R16, P3-R21) the calls, values, values with an F, values with
// a b and the digest of the calls (identificationv2fcalldigest.hpp), and the named site's
// calls value by value (fvalues_site: the locating dump).
struct FcallTotals
{
  long calls = 0, n = 0, nF = 0, nb = 0;
  std::uint64_t digest = 0;
  bool operator==(const FcallTotals &) const = default;
};
struct FcallValues
{
  std::size_t n;
  std::vector<double> F, g, b, d, ref;
};
class SiteCounts : public identv2::GuardSink
{
public:
  void OnCall(const identv2::GuardCall &call) override
  {
    if (call.site.Info().group == "provider")
    {
      const std::string site(call.site.Info().call);
      auto &e = counts[site];
      e[0] += 1, e[1] += static_cast<long>(call.d.size()), e[2] += call.flips;
      if (!call.site.Info().factor.empty())
      {
        auto &x = fcalls[site];
        x.calls += 1, x.n += static_cast<long>(call.d.size());
        x.nF += static_cast<long>(call.F.size()), x.nb += static_cast<long>(call.b.size());
        x.digest += identv2::fcall::CallDigest(call);
        if (site == fvalues_site)
        {
          auto v = [](std::span<const double> s)
          { return std::vector<double>(s.begin(), s.end()); };
          fvalues.push_back(
              {call.d.size(), v(call.F), v(call.g), v(call.b), v(call.d), v(call.ref)});
        }
      }
      if (kPairSites.count(site) || kOffsetPairSites.count(site))
      {  // P3-R11, P3-R12: the widths and, on request, the values
        double &w = kPairSites.count(site) ? pair_width : offset_width;
        for (double g : call.g)
        {
          w = std::max(w, g);
        }
        if (capture)
        {
          std::vector<std::array<double, 3>> v;
          for (std::size_t k = 0; k < call.d.size(); k++)
          {
            v.push_back({call.d[k], call.g[k], call.ref[k]});
          }
          values[site].push_back({std::move(v), call.flips});
        }
      }
    }
  }
  void OnHalfTurn(const identv2::HalfTurnCall &) override {}
  std::map<std::string, std::array<long, 3>> counts;
  std::map<std::string, FcallTotals> fcalls;
  std::string fvalues_site;  // the locating dump's site (empty: none)
  std::vector<FcallValues> fvalues;
  double pair_width = 0.0;    // the largest guard width at a pair site (um)
  double offset_width = 0.0;  // the same at an offset pair site
  bool capture = false;
  std::map<std::string, std::vector<std::pair<std::vector<std::array<double, 3>>, long>>>
      values;  // per pair site and call: (d, g, ref) per value, the flips
};

// The provider sites each commit of P3 calls (commit 2: 46 of the group's 144; commit 3: 36
// more, the risks, variants, merge pairs, the free sources and the appear and variant
// bands; commit 4: 28 more, the corner rows, the context read and its bands, the uncertain
// corners: 110; commit 5: 22 more, mesh_dependent, the offset rule and the needle check:
// 132, of which the needle's 3 are in no chain's record: needles() runs before any chain;
// round 19i: 150 rows: 11 new, 10 called (form b, c, e, SD, the status's st:1-3; not
// prov:259:e, net_turn's), 3 no longer called (the appear grid's prov:583:8, 589:14 / 64:
// AP) and 5 left (list item 28): 134).
const std::set<std::string> kPortedSites = {
    // round 19i's forms b, c, e, SD and the status's form A
    "prov:724:b", "prov:643:c", "prov:840:c", "prov:799:e", "prov:802:e", "prov:773:SD",
    "prov:773:SDc", "prov:st:1", "prov:st:2", "prov:st:3", "prov:178:11", "prov:179:69",
    "prov:182:65", "prov:387:40", "prov:397:41", "prov:399:51", "prov:407:47",
    "prov:424:16", "prov:450:74", "prov:456:53", "prov:467:89", "prov:468:11",
    "prov:486:33", "prov:489:19", "prov:489:19b", "prov:492:19", "prov:510:13",
    "prov:511:19", "prov:511:43", "prov:517:19", "prov:520:14", "prov:521:19",
    "prov:521:37", "prov:544:15", "prov:556:15", "prov:556:44", "prov:561:44",
    "prov:563:15", "prov:571:18", "prov:572:20", "prov:572:37", "prov:581:7", "prov:724:19",
    "prov:143:14", "prov:148:21", "prov:148:21b", "prov:148:54", "prov:151:15",
    "prov:152:31", "prov:152:53", "prov:155:15", "prov:157:11", "prov:160:11",
    "prov:168:11", "prov:171:58", "prov:171:58b", "prov:532:45", "prov:535:7",
    "prov:117:16", "prov:677:24", "prov:677:82", "prov:687:35", "prov:693:15",
    "prov:693:15b", "prov:697:55", "prov:700:30", "prov:702:30", "prov:727:35",
    "prov:728:33", "prov:747:21", "prov:748:17", "prov:748:32", "prov:748:56",
    "prov:749:12", "prov:749:32", "prov:749:58", "prov:772:18", "prov:773:16",
    "prov:778:22", "prov:782:16", "prov:782:31", "prov:784:110", "prov:784:19",
    "prov:784:43", "prov:784:84", "prov:791:14", "prov:792:13", "prov:792:40",
    "prov:802:20",
    // commit 4: the corner rows, the context read and its bands, the uncertain corners
    "prov:103:18", "prov:106:16", "prov:270:15", "prov:273:37", "prov:277:54",
    "prov:278:52", "prov:285:8", "prov:288:20", "prov:300:37", "prov:301:28", "prov:305:33",
    "prov:305:73", "prov:336:12", "prov:344:15", "prov:344:41", "prov:344:63",
    "prov:349:28", "prov:351:39", "prov:835:18", "prov:931:28", "prov:939:47",
    "prov:939:47b", "prov:939:105", "prov:939:105b", "prov:940:29", "prov:941:12",
    // commit 5: mesh_dependent, the offset rule (the needle's three: no chain's record)
    "prov:195:35", "prov:204:26", "prov:204:26b", "prov:206:24", "prov:207:20",
    "prov:966:7", "prov:968:12", "prov:978:28", "prov:986:8", "prov:991:47", "prov:995:22",
    "prov:998:19", "prov:1002:19", "prov:1005:23", "prov:1006:29", "prov:1007:19"};

// The record's site counts of one chain on the ported sites and stacks.
std::map<std::string, std::array<long, 3>> RecordedSites(const RecordColumns &r,
                                                         std::size_t chain)
{
  std::map<std::string, std::array<long, 3>> out;
  const auto &off = r.i.at("sites.off");
  for (auto k = off[chain]; k < off[chain + 1]; k++)
  {
    const auto &site = r.strings.at(r.i.at("sites.call")[k]);
    if (kPortedSites.count(site) && PortedStack(Stack(r, r.i.at("sites.stack")[k])))
    {
      auto &e = out[site];
      e[0] += r.i.at("sites.calls")[k], e[1] += r.i.at("sites.n")[k];
      e[2] += r.i.at("sites.flips")[k];
    }
  }
  return out;
}

// The locating dump (P3-R21 (1)): one record row's calls at one factor site, value by
// value, the C++ form of record_statement_calls.py --fvalues (on request,
// PALACE_IDV2_PROVIDER_FVALUES=<record file name>:<row>:<site>:<dir>, written through the
// checked writer; used only where a digest differs).
struct FvaluesTarget
{
  std::size_t row = std::numeric_limits<std::size_t>::max();
  std::string site;
  fs::path dir;
};

// What one set's comparison counts (RESULT's numbers): chains (map: every chain since
// commit 3; sites: no offset interval), floats bit-equal / within the page's tau / beyond,
// points and per field the points differing, the calls.
struct Tally
{
  long chains = 0, map_chains = 0, site_chains = 0, records_equal = 0, members_equal = 0;
  long pb_list_equal = 0, pb_set_equal = 0, sites_equal = 0;
  long floats = 0, floats_bits = 0, floats_tau = 0, floats_beyond = 0, prov_c_seam = 0;
  long points = 0, calls = 0, calls_exact = 0, calls_near = 0, calls_unported = 0;
  long calls_missing = 0, sequence_unequal = 0;
  long real_chains = 0;  // chains run on P2's own calls (PALACE_IDV2_PROVIDER_CALLS=real)
  long stage_cases = 0, stage_layers_planned = 0;  // RunProviderStage's calls; layers right
  // The stage with the root's spread: its uncertain rows compared, layers that differ.
  long stage_spread_rows = 0, stage_spread_differ = 0;
  long stage_dump_columns = 0, stage_dump_differ = 0;  // its dump's per-point columns
  // commit 4: chains whose context fields are compared exactly, and those where commit 5's
  // offsets or mesh-dependent band act (compared one way); the grid form's pair sites: per
  // site the record's values and the product's, the record's flips and the product's
  long ctx_exact = 0, ctx_one_way = 0;
  double pair_width = 0.0;
  // commit 5: the largest guard width at an offset pair site; the (sub-cluster, row) pairs
  // whose g by the sample index was compared with the full minimum, and those unequal
  double offset_width = 0.0;
  long gap_pairs = 0, gap_unequal = 0;
  // commit 6: the chains compared with the --status record, their members' spans and
  // points' statuses, those differing (spans bit for bit; label, letter and word), the
  // chains whose spans / status site counts differ, and the points per letter
  long status_chains = 0, span_members = 0, span_differ = 0, status_points = 0;
  long status_differ = 0, status_sites_differ = 0;
  std::map<char, long> letters;
  // the tip's moves (every position moved one ulp, or shifted rigidly): the site counts are
  // compared without their flips, which may move with the values; the flips that move
  bool moved = false;
  long flips_moved = 0;
  // the chips (the records of the P3 lane's bin/c7/record_chip.py, column
  // offset_read.by_cluster: the pinned map per layer on P2's chip readings): the chains
  // whose offset pair sites are reported in both forms (the reference kept the rows near
  // each cluster); the seconds of the product's map and reads (MapLayer and ReadProvider,
  // the statement calls' replay included)
  long by_cluster = 0;
  double map_seconds = 0.0;
  // P3-R16, P3-R21: the factor rows' calls per chain against the record's fcalls rows
  // (calls, values, values with an F and with a b exact; the digest bit for bit, not under
  // moves): the chains compared, equal, without fcalls columns; the factor rows seen
  long fcall_chains = 0, fcalls_equal = 0, fcalls_absent = 0;
  std::set<std::string> fcall_rows;
  // P3-R17 (3): a chip whose record holds its chains' kept nodes (kept_xyz): its layers
  // formed by the product's LayersOf, their chains per layer, equal to the record's layers
  // (its cases), and the chip mapped by MapByLayer; P3-R23 (3): the layers compared as a
  // PARTITION (sets of chains), again for the chip's chains in a seeded permuted order,
  // whose layers as ordered lists differ from the record's (the old ordered check refused
  // them)
  bool layers_by_product = false, layers_equal = false, layers_permuted_equal = false;
  bool layers_permuted_ordered = false;
  std::vector<std::size_t> layer_chains;
  FvaluesTarget fvalues;                 // the locating dump's row and site
  std::vector<FcallValues> fvalues_got;  // its calls as the C++ made them
  std::map<std::string, std::array<long, 4>> pair_counts;
  std::map<std::string, long> field_diff;
  std::vector<std::string> notes;
  void Note(const std::string &s)
  {
    if (notes.size() < 20)
    {
      notes.push_back(s);
    }
  }
};

constexpr double kTauUm = 1e-7 * identv2::kRStatementUm;  // the page's tau: 1e-7 R

bool SameFloat(Tally &t, double a, double b)
{
  t.floats++;
  if (std::memcmp(&a, &b, sizeof(double)) == 0 || (std::isnan(a) && std::isnan(b)))
  {
    return t.floats_bits++, true;
  }
  if (std::abs(a - b) <= kTauUm)
  {
    return t.floats_tau++, true;
  }
  return t.floats_beyond++, false;
}

// The record's list name.off range of chain c.
std::pair<std::int64_t, std::int64_t> Range(const RecordColumns &r, const std::string &name,
                                            std::size_t c)
{
  const auto &off = r.i.at(name + ".off");
  return {off[c], off[c + 1]};
}

bool SamePieces(Tally &t, const RecordColumns &r, std::size_t c,
                const identv2::ProviderMap &pm)
{
  const auto [a, b] = Range(r, "pieces", c);
  bool ok = b - a == static_cast<std::int64_t>(pm.pieces.size());
  for (std::int64_t k = a; ok && k < b; k++)
  {
    const auto &x = pm.pieces[k - a];
    ok = SameFloat(t, x.a, r.f.at("pieces.a")[k]) &&
         SameFloat(t, x.b, r.f.at("pieces.b")[k]) && x.prov == r.i.at("pieces.prov")[k] &&
         x.member == r.i.at("pieces.member")[k];
  }
  return ok;
}

bool SameIntervals(Tally &t, const RecordColumns &r, const std::string &name, std::size_t c,
                   const std::vector<std::array<double, 2>> &iv)
{
  const auto [a, b] = Range(r, name, c);
  bool ok = b - a == static_cast<std::int64_t>(iv.size());
  for (std::int64_t k = a; ok && k < b; k++)
  {
    ok = SameFloat(t, iv[k - a][0], r.f.at(name + ".a")[k]) &&
         SameFloat(t, iv[k - a][1], r.f.at(name + ".b")[k]);
  }
  return ok;
}

bool SameArms(Tally &t, const RecordColumns &r, std::size_t c,
              const identv2::ProviderMap &pm)
{
  const auto [a, b] = Range(r, "arms", c);
  bool ok = b - a == static_cast<std::int64_t>(pm.arms.size());
  for (std::int64_t k = a; ok && k < b; k++)
  {
    const auto &x = pm.arms[k - a];
    for (const auto &[v, f] :
         {std::pair(x.ga, "ga"), std::pair(x.gb, "gb"), std::pair(x.mL, "mL"),
          std::pair(x.mR, "mR"), std::pair(x.tL, "tL"), std::pair(x.tR, "tR")})
    {
      ok = ok && SameFloat(t, v, r.f.at(std::string("arms.") + f)[k]);
    }
    const bool none = r.u.at("arms.cls.none")[k];
    const auto ot = r.s.at("arms.open_tail")[k];
    ok = ok && x.cls.has_value() != none &&
         (none || *x.cls == r.strings.at(r.i.at("arms.cls")[k])) &&
         x.unmeas == bool(r.u.at("arms.unmeas")[k]) &&
         x.near == bool(r.u.at("arms.near")[k]) &&
         (ot < 0 ? !x.open_tail : (x.open_tail && *x.open_tail == bool(ot))) &&
         x.envelope == (r.s.at("arms.envelope")[k] > 0);
    std::string risks;  // ','.join(sorted(risks[k]))
    for (const auto &x : pm.risks.at(k - a))
    {
      risks += (risks.empty() ? "" : ",") + x;
    }
    ok = ok && risks == r.strings.at(r.i.at("arms.risks")[k]);
    const auto kk = static_cast<std::size_t>(k - a);  // commit 5: its flag
    const bool flag = kk < pm.mesh_dependent.size() && pm.mesh_dependent[kk];
    ok = ok && r.strings.at(r.i.at("arms.flag")[k]) == (flag ? "MESH-DEPENDENT" : "");
  }
  return ok;
}

// commit 5: the offset intervals (a, b, class, band, the reach's end) in the file's order.
bool SameOffsets(Tally &t, const RecordColumns &r, std::size_t c,
                 const identv2::ProviderMap &pm)
{
  const auto [a, b] = Range(r, "offset_iv", c);
  bool ok = b - a == static_cast<std::int64_t>(pm.offsets.size());
  for (std::int64_t k = a; ok && k < b; k++)
  {
    const auto &x = pm.offsets[k - a];
    ok = SameFloat(t, x.a, r.f.at("offset_iv.a")[k]) &&
         SameFloat(t, x.b, r.f.at("offset_iv.b")[k]) &&
         x.cls == r.strings.at(r.i.at("offset_iv.cls")[k]) &&
         x.band == bool(r.i.at("offset_iv.band")[k]) &&
         SameFloat(t, x.xe, r.f.at("offset_iv.xe")[k]);
  }
  return ok;
}

bool SameTails(Tally &t, const RecordColumns &r, std::size_t c,
               const identv2::ProviderMap &pm)
{
  const auto [a, b] = Range(r, "tails", c);
  bool ok = b - a == static_cast<std::int64_t>(pm.tails.size());
  for (std::int64_t k = a; ok && k < b; k++)
  {
    const auto &x = pm.tails[k - a];
    ok = SameFloat(t, x.a, r.f.at("tails.a")[k]) &&
         SameFloat(t, x.b, r.f.at("tails.b")[k]) &&
         x.cls == r.strings.at(r.i.at("tails.cls")[k]) &&
         SameFloat(t, x.x, r.f.at("tails.x")[k]) && x.side == r.f.at("tails.side")[k] &&
         x.member == r.i.at("tails.member")[k];
  }
  return ok;
}

// The provider bands with their sources (commit 3: every source of the map, edge, merge-
// stretch, appear, var:<risks>): in the record's order (the list) and as a set (as
// rules19h/PAGE-PINNED.md compares pb).
void SameBands(Tally &t, const RecordColumns &r, std::size_t c,
               const identv2::ProviderMap &pm)
{
  const auto [a, b] = Range(r, "pb", c);
  using Band = std::tuple<double, double, std::string>;
  std::vector<Band> want, got;
  for (std::int64_t k = a; k < b; k++)
  {
    want.emplace_back(r.f.at("pb.a")[k], r.f.at("pb.b")[k],
                      r.strings.at(r.i.at("pb.src")[k]));
  }
  for (std::size_t k = 0; k < pm.pb.size(); k++)
  {
    got.emplace_back(pm.pb[k][0], pm.pb[k][1], pm.pb_src.at(k));
  }
  auto sorted = [](auto v)
  {
    std::sort(v.begin(), v.end());
    return v;
  };
  t.pb_list_equal += want == got;  // the file's order (round 19h's finding 3: a set's)
  t.pb_set_equal += sorted(want) == sorted(got);
}

// prov_c modulo the loop (rules19h/PAGE-PINNED.md, finding 2): 0 and T are one point.
bool SameCorner(Tally &t, double a, double b, bool closed, double T)
{
  if (closed && std::abs(a - b) > kTauUm && std::abs(std::abs(a - b) - T) <= kTauUm)
  {
    return t.floats++, t.prov_c_seam++, true;
  }
  return SameFloat(t, a, b);
}

// The main reading's fields, point by point: prov, prov_c, prov_hits, tail12 and its class,
// arm_unm, ctx12 with its class and dom, prov_band and mesh_dep (commit 5: every field of
// every chain, exactly).
void SamePoints(Tally &t, const RecordColumns &r, std::size_t c,
                const identv2::ProviderReading &o, bool closed, double T)
{
  const auto [a, b] = Range(r, "q", c);
  for (std::int64_t k = a; k < b; k++)
  {
    const auto p = static_cast<std::size_t>(k - a);
    const std::map<std::string, bool> same = {
        {"prov", o.prov[p] == r.i.at("prov")[k]},
        {"prov_c", SameCorner(t, o.prov_c[p], r.f.at("prov_c")[k], closed, T)},
        {"prov_hits", o.prov_hits[p] == r.i.at("prov_hits")[k]},
        {"tail12", o.tail12[p] == r.u.at("tail12")[k]},
        {"tail12_cls", o.tail12_cls[p] == r.strings.at(r.i.at("tail12_cls")[k])},
        {"arm_unm", o.arm_unm[p] == r.u.at("arm_unm")[k]},
        {"ctx12", o.ctx12[p] == r.u.at("ctx12")[k]},
        {"ctx12_cls", o.ctx12_cls[p] == r.strings.at(r.i.at("ctx12_cls")[k])},
        {"ctx12_dom", o.ctx12_dom[p] == r.u.at("ctx12_dom")[k]},
        {"prov_band", o.prov_band[p] == r.u.at("prov_band")[k]},
        {"mesh_dep", o.mesh_dep[p] == r.u.at("mesh_dep")[k]}};
    for (const auto &[f, ok] : same)
    {
      t.field_diff[f] += !ok;
    }
    t.points++;
  }
}

// THE C++ MAP'S OUTPUTS of a set (PALACE_IDV2_PROVIDER_OUT; the suite bridge's input,
// test/identificationv2/provider/cpp_provider.py): in the record's expected-output columns
// (every chain; a string as its index in 'strings'; open_tail -1 absent), written through
// the checked writer.
struct MapOutput
{
  std::map<std::string, std::vector<double>> f;
  std::map<std::string, std::vector<std::int64_t>> i;
  std::map<std::string, std::vector<std::uint8_t>> u;
  std::vector<std::string> strings = {""};
  std::int64_t Code(const std::string &s)
  {
    const auto it = std::find(strings.begin(), strings.end(), s);
    return it != strings.end() ? it - strings.begin()
                               : (strings.push_back(s), strings.size() - 1);
  }
  void Count(const std::string &list, std::size_t n)
  {
    auto &o = i[list + ".off"];
    o.push_back((o.empty() ? (o.push_back(0), 0) : o.back()) +
                static_cast<std::int64_t>(n));
  }
  void Add(const identv2::ProviderMap &pm, const std::vector<double> &q,
           const identv2::ProviderReading &o);
  void AddBands(const identv2::ProviderMap &pm);
  void AddPoints(const std::vector<double> &q, const identv2::ProviderReading &o);
  void Write(const fs::path &dir) const;
};

void MapOutput::Add(const identv2::ProviderMap &pm, const std::vector<double> &q,
                    const identv2::ProviderReading &o)
{
  u["loop_model"].push_back(pm.loop_model);
  Count("members", pm.members.size()), Count("pieces", pm.pieces.size());
  i["members"].insert(i["members"].end(), pm.members.begin(), pm.members.end());
  for (const auto &x : pm.pieces)
  {
    f["pieces.a"].push_back(x.a), f["pieces.b"].push_back(x.b);
    i["pieces.prov"].push_back(x.prov), i["pieces.member"].push_back(x.member);
  }
  Count("arms", pm.arms.size());
  for (const auto &a : pm.arms)
  {
    for (const auto &[v, n] :
         {std::pair(a.ga, "ga"), std::pair(a.gb, "gb"), std::pair(a.mL, "mL"),
          std::pair(a.mR, "mR"), std::pair(a.tL, "tL"), std::pair(a.tR, "tR")})
    {
      f[std::string("arms.") + n].push_back(v);
    }
    i["arms.cls"].push_back(Code(a.cls.value_or(""))), u["arms.cls.none"].push_back(!a.cls);
    u["arms.unmeas"].push_back(a.unmeas), u["arms.near"].push_back(a.near);
    i["arms.open_tail"].push_back(a.open_tail ? int(*a.open_tail) : -1);
  }
  for (std::size_t k = 0; k < pm.arms.size(); k++)  // commit 5: the flags
  {
    const bool flag = k < pm.mesh_dependent.size() && pm.mesh_dependent[k];
    i["arms.flag"].push_back(Code(flag ? "MESH-DEPENDENT" : ""));
  }
  AddBands(pm), AddPoints(q, o);
}

void MapOutput::AddBands(const identv2::ProviderMap &pm)
{
  Count("pb", pm.pb.size()), Count("unm", pm.unm.size()), Count("tails", pm.tails.size());
  for (std::size_t k = 0; k < pm.pb.size(); k++)
  {
    f["pb.a"].push_back(pm.pb[k][0]), f["pb.b"].push_back(pm.pb[k][1]);
    i["pb.src"].push_back(Code(pm.pb_src[k]));
  }
  for (const auto &[a, b] : pm.unm)
  {
    f["unm.a"].push_back(a), f["unm.b"].push_back(b);
  }
  for (const auto &t : pm.tails)
  {
    f["tails.a"].push_back(t.a), f["tails.b"].push_back(t.b), f["tails.x"].push_back(t.x);
    f["tails.side"].push_back(t.side), i["tails.cls"].push_back(Code(t.cls));
    i["tails.member"].push_back(t.member);
  }
  Count("offset_iv", pm.offsets.size());
  for (const auto &x : pm.offsets)
  {
    f["offset_iv.a"].push_back(x.a), f["offset_iv.b"].push_back(x.b);
    i["offset_iv.cls"].push_back(Code(x.cls)), i["offset_iv.band"].push_back(x.band);
    f["offset_iv.xe"].push_back(x.xe);
  }
}

void MapOutput::AddPoints(const std::vector<double> &q, const identv2::ProviderReading &o)
{
  Count("q", q.size());
  f["q"].insert(f["q"].end(), q.begin(), q.end());
  f["prov_c"].insert(f["prov_c"].end(), o.prov_c.begin(), o.prov_c.end());
  i["prov"].insert(i["prov"].end(), o.prov.begin(), o.prov.end());
  i["prov_hits"].insert(i["prov_hits"].end(), o.prov_hits.begin(), o.prov_hits.end());
  for (const auto &[name, v] :
       {std::pair("prov_band", &o.prov_band), std::pair("tail12", &o.tail12),
        std::pair("arm_unm", &o.arm_unm), std::pair("ctx12", &o.ctx12),
        std::pair("ctx12_dom", &o.ctx12_dom), std::pair("mesh_dep", &o.mesh_dep)})
  {
    u[name].insert(u[name].end(), v->begin(), v->end());
  }
  for (const auto &s : o.tail12_cls)
  {
    i["tail12_cls"].push_back(Code(s));
  }
  for (const auto &s : o.ctx12_cls)
  {
    i["ctx12_cls"].push_back(Code(s));
  }
}

template <typename T>
npy::NpyArray Array(const char *descr, const std::vector<T> &v)
{
  npy::NpyArray a{descr, false, {v.size()}, std::string(v.size() * sizeof(T), '\0')};
  std::memcpy(a.data.data(), v.data(), a.data.size());
  return a;
}

void MapOutput::Write(const fs::path &dir) const
{
  identv2::io::Columns c;
  for (const auto &[n, v] : f)
  {
    c[n] = Array("<f8", v);
  }
  for (const auto &[n, v] : i)
  {
    c[n] = Array("<i8", v);
  }
  for (const auto &[n, v] : u)
  {
    c[n] = Array("|u1", v);
  }
  std::vector<std::uint8_t> bytes;
  std::vector<std::int64_t> off = {0};
  for (const auto &s : strings)
  {
    bytes.insert(bytes.end(), s.begin(), s.end()), off.push_back(bytes.size());
  }
  c["strings"] = Array("|u1", bytes), c["strings.off"] = Array("<i8", off);
  identv2::io::WriteColumns(dir, c);
}

// The guard's calls per provider site of one chain against the record's (commit 5: every
// chain, every site of the record's chain but the needle's).
void CompareSites(Tally &t, const RecordColumns &r, std::size_t c, const SiteCounts &sink,
                  identv2::CtxPrune prune)
{
  // The grid form: the context read's pair sites' calls compared, their values and flips
  // reported beside the record's (the box form's; P3-R11); the offset read's pair sites'
  // calls, values and flips reported (P3-R12: one call a pair). A chip's record (column
  // offset_read.by_cluster): its offset pair sites count the pairs record_chip.py kept, the
  // rows near each cluster, so the box form reports them too
  t.pair_width = std::max(t.pair_width, sink.pair_width);
  t.offset_width = std::max(t.offset_width, sink.offset_width);
  {
    t.site_chains++;
    auto want = RecordedSites(r, c), got = sink.counts;
    auto pair_sites = kPairSites;
    pair_sites.insert(kOffsetPairSites.begin(), kOffsetPairSites.end());
    const auto chip = r.u.find("offset_read.by_cluster");
    const bool by_cluster = chip != r.u.end() && chip->second.at(c) != 0;
    const bool grid = prune == identv2::CtxPrune::kGrid;
    t.by_cluster += by_cluster;
    for (const auto &site :
         grid ? pair_sites : (by_cluster ? kOffsetPairSites : decltype(kPairSites){}))
    {
      auto &w = want[site], &g = got[site];
      if (grid)  // the grid's values and flips beside the record's
      {
        auto &pc = t.pair_counts[site];
        pc[0] += w[1], pc[1] += g[1], pc[2] += w[2], pc[3] += g[2];
      }
      w[1] = g[1], w[2] = g[2];
      w[0] = kOffsetPairSites.count(site) ? g[0] : w[0];  // one value a call
    }
    for (auto &[site, g] : got)  // moved positions: the flips reported, not compared
    {
      auto &w = want[site];
      t.flips_moved += t.moved ? std::abs(w[2] - g[2]) : 0;
      w[2] = t.moved ? g[2] : w[2];
    }
    const bool same = want == got;
    t.sites_equal += same;
    for (const auto &[site, n] : got)  // the first site that differs, named
    {
      const auto it = want.find(site);
      const auto w = it == want.end() ? std::array<long, 3>{} : it->second;
      if (!same && w != n)
      {
        t.Note("chain " + std::to_string(c) + ": site " + site +
               " calls / values / flips " + std::to_string(n[0]) + " / " +
               std::to_string(n[1]) + " / " + std::to_string(n[2]) + ", the record's " +
               std::to_string(w[0]) + " / " + std::to_string(w[1]) + " / " +
               std::to_string(w[2]));
        break;
      }
    }
  }
}

// The record's fcalls rows of one chain (P3-R16, P3-R21; record_statement_calls.py's
// put_fcalls): per factor site, its stacks summed, the calls, values, values with an F and
// with a b, and the digest (int64, two's complement).
std::map<std::string, FcallTotals> RecordedFcalls(const RecordColumns &r, std::size_t chain)
{
  std::map<std::string, FcallTotals> out;
  const auto &off = r.i.at("fcalls.off");
  for (auto k = off[chain]; k < off[chain + 1]; k++)
  {
    auto &e = out[r.strings.at(r.i.at("fcalls.site")[k])];
    e.calls = r.i.at("fcalls.calls")[k], e.n = r.i.at("fcalls.n")[k];
    e.nF = r.i.at("fcalls.nF")[k], e.nb = r.i.at("fcalls.nb")[k];
    e.digest = static_cast<std::uint64_t>(r.i.at("fcalls.digest")[k]);
  }
  return out;
}

// One chain's factor rows against the record's: equal counts and digests (moved positions:
// the digests move with the values and are not compared); the first site that differs
// named, with the way to locate it.
void CompareFcalls(Tally &t, const RecordColumns &r, std::size_t c, const SiteCounts &sink)
{
  if (!r.i.count("fcalls.off"))
  {
    t.fcalls_absent++;
    return;
  }
  auto want = RecordedFcalls(r, c), got = sink.fcalls;
  t.fcall_chains++;
  for (auto &[site, w] : want)
  {
    t.fcall_rows.insert(site);
    w.digest = (t.moved && got.count(site)) ? got.at(site).digest : w.digest;
  }
  const bool same = want == got;
  t.fcalls_equal += same;
  if (same)
  {
    return;
  }
  std::set<std::string> keys;  // the first site that differs, of either side, named
  for (const auto *m : {&want, &got})
  {
    for (const auto &kv : *m)
    {
      keys.insert(kv.first);
    }
  }
  for (const auto &site : keys)
  {
    const FcallTotals w = want.count(site) ? want.at(site) : FcallTotals{};
    const FcallTotals g = got.count(site) ? got.at(site) : FcallTotals{};
    if (!(g == w))
    {
      auto s = [](const FcallTotals &x)
      {
        return std::to_string(x.calls) + " / " + std::to_string(x.n) + " / " +
               std::to_string(x.nF) + " / " + std::to_string(x.nb) + " / " +
               std::to_string(x.digest);
      };
      t.Note("chain " + std::to_string(c) + ": factor site " + site +
             " calls / values / F / b / digest " + s(g) + ", the record's " + s(w) +
             " (locate: PALACE_IDV2_PROVIDER_FVALUES and record_statement_calls.py "
             "--fvalues)");
      break;
    }
  }
}

// PALACE_IDV2_PROVIDER_CALLS=real (commit 8; P3-R19): the statement's calls are P2's own
// Read, SectionStretches and ArcLengthOf on the chain's reading, as the stage makes them,
// not the record's replay; the replay's call counts are then not compared (the map's
// outputs, sites and factor rows are). A case may set it for its own runs (RealCallsOn).
bool &RealCalls()
{
  static bool real = []
  {
    const char *e = std::getenv("PALACE_IDV2_PROVIDER_CALLS");
    return e && std::string(e) == "real";
  }();
  return real;
}

struct RealCallsOn
{
  RealCallsOn() : was(RealCalls()) { RealCalls() = true; }
  ~RealCallsOn() { RealCalls() = was; }
  bool was;
};

identv2::StatementCalls RealStatementCalls()
{
  identv2::StatementCalls c;
  c.read = identv2::Read;
  c.section_stretches = identv2::SectionStretches;
  c.arc_length_of = identv2::ArcLengthOf;
  return c;
}

// One chain of a case as the test runs it: the replayed calls, the guard and its counts.
struct ChainRun
{
  ChainRun(const RecordColumns &r, std::size_t c, double X)
    : rp(r, c), calls(RealCalls() ? RealStatementCalls() : rp.Calls()), guard(X, &sink)
  {
  }
  Replay rp;
  identv2::StatementCalls calls;
  SiteCounts sink;
  identv2::Guard guard;
};

// One chain: the C++ map fed P2's reading (the pinned statement's, the per-chain asset) and
// the replayed calls, against the pinned map's own outputs.
void CompareChain(Tally &t, const RecordColumns &r, std::size_t c,
                  const identv2::ChainReading &rd, const ChainRun &run,
                  const identv2::ProviderMap &pm, const identv2::ProviderReading &o,
                  identv2::CtxPrune prune)
{
  const Replay &rp = run.rp;
  t.chains++, t.real_chains += RealCalls();
  if (!RealCalls())
  {
    t.calls += rp.made.size(), t.calls_exact += rp.exact, t.calls_near += rp.near;
    t.calls_unported += rp.Unported();
    t.sequence_unequal += !rp.SequenceEqual();
  }
  {  // commit 3: every chain (the envelope ported)
    t.map_chains++;
    const auto [ka, kb] = Range(r, "members", c);
    t.members_equal +=
        std::equal(pm.members.begin(), pm.members.end(), r.i.at("members").begin() + ka,
                   r.i.at("members").begin() + kb);
    const bool same = SamePieces(t, r, c, pm) && SameArms(t, r, c, pm) &&
                      SameTails(t, r, c, pm) && SameIntervals(t, r, "unm", c, pm.unm) &&
                      SameOffsets(t, r, c, pm) &&
                      pm.loop_model == bool(r.u.at("loop_model")[c]);
    t.records_equal += same;
    SameBands(t, r, c, pm);
    t.ctx_exact++;  // commit 5: every field of every chain exactly
    SamePoints(t, r, c, o, rd.atoms.closed, rd.atoms.T);
    if (!same)
    {
      t.Note("chain " + std::to_string(c) + ": the map's records differ");
    }
  }
  CompareSites(t, r, c, run.sink, prune);
  CompareFcalls(t, r, c, run.sink);
}

// The V / F sub-clusters of a reading, in the file's order.
std::vector<identv2::SubCluster> Subs(const identv2::ChainReading &rd)
{
  std::vector<identv2::SubCluster> out;
  for (const auto &cl : rd.clusters)
  {
    std::copy_if(cl.subs.begin(), cl.subs.end(), std::back_inserter(out),
                 [](const auto &sb) { return sb.kind == 'V' || sb.kind == 'F'; });
  }
  return out;
}

// Ruling P3-R12 (b): g by the sample index (OffsetGap) = the file's full minimum
// (OffsetGapAll), bit for bit, on every (sub-cluster, row) pair of a chain: every V / F
// sub-cluster (its centre the bound's sample) and every other chain's row of the layer; on
// a chip (P3-R10 (3): ~3e13 sample distances) every stride-th pair in this loop's order.
void SameGaps(Tally &t, const identv2::ChainReading &rd, const identv2::CornerRows &cc,
              std::size_t chain, std::size_t stride = 1)
{
  if (rd.atoms.null || !(rd.atoms.T > 0.0))
  {
    return;
  }
  const identv2::Guard quiet(rd.guard_X);  // no sink: the counts compared are untouched
  const auto s = identv2::OffsetSamplesOf(quiet, rd);
  std::size_t n = 0;
  for (const auto &sb : s.q.empty() ? std::vector<identv2::SubCluster>{} : Subs(rd))
  {
    const double c = rd.atoms.closed ? identv2::NumpyMod(sb.cen, rd.atoms.T) : sb.cen;
    for (std::size_t i = 0; i < cc.Size(); i++)
    {
      if (cc.chain[i] == chain || n++ % stride != 0)
      {
        continue;
      }
      const double g = identv2::OffsetGap(s, cc.x[i], cc.y[i], c);
      const double h = identv2::OffsetGapAll(s, cc.x[i], cc.y[i]);
      t.gap_pairs++, t.gap_unequal += std::memcmp(&g, &h, sizeof g) != 0;
    }
  }
}

// COMMIT 6: a member's spans against the --status record's (bit for bit).
bool SameSpan(const RecordColumns &s, std::int64_t m, const identv2::MemberSpans &sp)
{
  auto bits = [](double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; };
  bool same = bits(s.f.at("spans.sL")[m], sp.sL) && bits(s.f.at("spans.sR")[m], sp.sR);
  for (const auto &[name, v] :
       {std::pair{"spans.left", &sp.left}, {"spans.right", &sp.right}})
  {
    const auto [a, b] = Range(s, name, m);
    same = same && b - a == 2 * static_cast<std::int64_t>(v->size());
    for (std::size_t j = 0; same && j < v->size(); j++)
    {
      same = bits(s.f.at(name)[a + 2 * j], (*v)[j][0]) &&
             bits(s.f.at(name)[a + 2 * j + 1], (*v)[j][1]);
    }
  }
  return same;
}

// COMMIT 6: the points' labels, letters and words against the --status record's (its points
// the main reading's, bit for bit); the guard's counts per site of the record's two passes
// and of the C++'s (the counts added since before).
void SameStatus(Tally &t, const RecordColumns &s, std::size_t c,
                const std::vector<double> &q, const identv2::PointStatus &st)
{
  const auto [pa, pb] = Range(s, "status.label", c);
  const bool n_eq = pb - pa == static_cast<std::int64_t>(q.size());
  for (std::size_t i = 0; i < q.size(); i++, t.status_points++)
  {
    const int l = st.label[i];
    const std::int64_t k = pa + static_cast<std::int64_t>(i);
    t.letters[st.letter[l]]++;
    const bool eq = n_eq && std::memcmp(&s.f.at("q")[k], &q[i], sizeof(double)) == 0 &&
                    s.strings[s.i.at("status.label")[k]] == st.labels[l] &&
                    s.u.at("status.letter")[k] == static_cast<std::uint8_t>(st.letter[l]) &&
                    s.strings[s.i.at("status.word")[k]] == st.status[l];
    t.status_differ += !eq;
    if (!eq)
    {
      t.Note("status of chain " + std::to_string(c) + " point " + std::to_string(i) + ": " +
             st.labels[l]);
    }
  }
}

using Counts = std::map<std::string, std::array<long, 3>>;
Counts StatusSites(const RecordColumns &s, std::size_t c)
{
  Counts n;
  const auto [a, b] = Range(s, "sites", c);
  for (std::int64_t k = a; k < b; k++)
  {
    auto &e = n[s.strings[s.i.at("sites.call")[k]]];
    e[0] += s.i.at("sites.calls")[k], e[1] += s.i.at("sites.n")[k],
        e[2] += s.i.at("sites.flips")[k];
  }
  return n;
}
Counts NewCounts(const Counts &before, const Counts &after)
{
  Counts n;
  for (const auto &[site, e] : after)
  {
    const auto b = before.count(site) ? before.at(site) : std::array<long, 3>{};
    if (e != b)
    {
      n[site] = {e[0] - b[0], e[1] - b[1], e[2] - b[2]};
    }
  }
  return n;
}

// COMMIT 6: one chain's spans (every member with an arm record) and its points' statuses
// (StatusOf over the main reading), and the guard's calls of these two passes alone,
// against the pinned map's --status record of the chain (record_statement_calls.py
// --status).
void CompareStatus(Tally &t, const RecordColumns &s, std::size_t c,
                   const identv2::ChainReading &rd, ChainRun &run,
                   const identv2::ProviderMap &pm, const std::vector<double> &q,
                   const identv2::ProviderReading &o)
{
  const auto before = run.sink.counts;
  const auto [ma, mb] = Range(s, "spans", c);
  bool same = static_cast<std::int64_t>(pm.arms.size()) == mb - ma;
  for (std::size_t k = 0; k < pm.arms.size(); k++, t.span_members++)
  {
    same = SameSpan(s, ma + static_cast<std::int64_t>(k),
                    identv2::Spans(run.guard, rd, pm, k)) &&
           same;
  }
  t.span_differ += !same, t.status_chains++;
  // form A's arm classes read arc_length_of: P2's own (the replay holds the map's calls)
  const auto st = identv2::StatusOf(run.guard, rd, pm, q, o, identv2::StatementArmTable(),
                                    RealStatementCalls());
  SameStatus(t, s, c, q, st);
  auto want = StatusSites(s, c), got = NewCounts(before, run.sink.counts);
  if (t.moved)  // moved positions: the flips reported, not compared
  {
    for (auto &[site, e] : got)
    {
      t.flips_moved += std::abs(e[2] - want[site][2]);
    }
    for (auto *n : {&want, &got})
    {
      for (auto &[site, e] : *n)
      {
        e[2] = 0;
      }
    }
  }
  if (want != got)
  {
    t.status_sites_differ++, t.Note("status sites of chain " + std::to_string(c));
  }
}

// One case (its chains one layer, as the suite's cases lie in one plane) as the pinned
// classify runs it [PRh:938-962], by the product's MapLayer: every chain's corner rows,
// then the maps, the offsets, the uncertain corners, the layer's rows; then each chain read
// with its layer's context (prune); with a --status record, each chain's spans and
// statuses.
// The locating dump's columns, as record_statement_calls.py's put_fvalues writes them: fv
// (one entry a call), fv.n, and per field fv.<F, g, b, d, ref> with its offsets.
void WriteFvalues(const fs::path &dir, const std::vector<FcallValues> &calls)
{
  identv2::io::Columns c;
  std::vector<std::int64_t> n;
  for (const auto &x : calls)
  {
    n.push_back(static_cast<std::int64_t>(x.n));
  }
  c["fv.off"] = Array("<i8", std::vector<std::int64_t>{0, std::int64_t(calls.size())});
  c["fv.n"] = Array("<i8", n);
  using Field = std::pair<const char *, std::vector<double> FcallValues::*>;
  const std::array<Field, 5> fields = {{{"F", &FcallValues::F},
                                        {"g", &FcallValues::g},
                                        {"b", &FcallValues::b},
                                        {"d", &FcallValues::d},
                                        {"ref", &FcallValues::ref}}};
  for (const auto &[f, m] : fields)
  {
    std::vector<double> v;
    std::vector<std::int64_t> off = {0};
    for (const auto &x : calls)
    {
      v.insert(v.end(), (x.*m).begin(), (x.*m).end()),
          off.push_back(std::int64_t(v.size()));
    }
    c[std::string("fv.") + f] = Array("<f8", v),
                           c[std::string("fv.") + f + ".off"] = Array("<i8", off);
  }
  identv2::io::WriteColumns(dir, c);
}

std::vector<std::unique_ptr<ChainRun>>
CompareCase(Tally &t, const RecordColumns &r, std::size_t a, std::size_t b,
            const std::vector<identv2::ChainReading> &rd, const identv2::ArmTable &table,
            MapOutput *out, identv2::CtxPrune prune, bool capture = false,
            const RecordColumns *status = nullptr)
{
  std::vector<std::unique_ptr<ChainRun>> run;
  std::vector<identv2::MapChain> chains;
  for (std::size_t c = a; c < b; c++)
  {
    run.push_back(std::make_unique<ChainRun>(r, c, rd[c].guard_X));
    run.back()->sink.capture = capture;  // the pair sites' values, for PairSubset
    run.back()->sink.fvalues_site = c == t.fvalues.row ? t.fvalues.site : std::string();
    chains.push_back({&run.back()->guard, &rd[c], &run.back()->calls});
  }
  // the product's glue of one layer (commit 6): classify's assembly in its order
  auto t0 = std::chrono::steady_clock::now();
  const identv2::LayerMaps lm = identv2::MapLayer(chains, table, prune);
  t.map_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  const auto &pm = lm.maps;
  const auto &layer = lm.corners;
  const std::size_t stride = r.u.count("offset_read.by_cluster") ? 4096 : 1;  // a chip
  for (std::size_t c = a; c < b && (prune == identv2::CtxPrune::kBox || stride > 1); c++)
  {
    SameGaps(t, rd[c], layer.ctx, c - a,
             stride);  // the offsets' g: the layer's corner rows
  }
  std::vector<std::vector<double>> q;
  std::vector<identv2::ProviderReading> o;  // every read made before any output is kept
  t0 = std::chrono::steady_clock::now();
  for (std::size_t c = a; c < b; c++)
  {
    const auto &x = *run[c - a];
    const auto [qa, qb] = Range(r, "q", c);
    q.emplace_back(r.f.at("q").begin() + qa, r.f.at("q").begin() + qb);
    o.push_back(identv2::ReadProvider(x.guard, rd[c], pm[c - a], q.back(), x.calls,
                                      {&layer, c - a, prune, &table}));
  }
  t.map_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  for (std::size_t c = a; c < b; c++)
  {
    if (out)
    {
      out->Add(pm[c - a], q[c - a], o[c - a]);
    }
    CompareChain(t, r, c, rd[c], *run[c - a], pm[c - a], o[c - a], prune);
    if (status)  // commit 6: after the map's own site counts are compared
    {
      CompareStatus(t, *status, c, rd[c], *run[c - a], pm[c - a], q[c - a], o[c - a]);
    }
  }
  if (t.fvalues.row >= a && t.fvalues.row < b)  // the locating dump (P3-R21 (1))
  {
    t.fvalues_got = run[t.fvalues.row - a]->sink.fvalues;
    if (!t.fvalues.dir.empty())
    {
      WriteFvalues(t.fvalues.dir, t.fvalues_got);
    }
  }
  return run;
}

// record_statement_calls.py --fvalues's columns (put_fvalues) as the calls they hold.
std::vector<FcallValues> ReadFvalues(const fs::path &path)
{
  const auto c = identv2::io::ReadColumns(path);
  const auto n = Copy<std::int64_t>(c.at("fv.n"));
  std::vector<FcallValues> out(n.size());
  for (const auto &[f, m] :
       std::array<std::pair<std::string, std::vector<double> FcallValues::*>, 5>{
           {{"F", &FcallValues::F},
            {"g", &FcallValues::g},
            {"b", &FcallValues::b},
            {"d", &FcallValues::d},
            {"ref", &FcallValues::ref}}})
  {
    const auto v = Copy<double>(c.at("fv." + f));
    const auto off = Copy<std::int64_t>(c.at("fv." + f + ".off"));
    for (std::size_t k = 0; k < n.size(); k++)
    {
      out[k].n = static_cast<std::size_t>(n[k]);
      out[k].*m = std::vector<double>(v.begin() + off[k], v.begin() + off[k + 1]);
    }
  }
  return out;
}

// The locating mode's answer: the first call, field (0 F, 1 g, 2 b, 3 d, 4 ref) and value
// whose bits differ between two dumps of one site's calls (all three the maximum: none).
std::array<std::size_t, 3> FirstDifference(const std::vector<FcallValues> &x,
                                           const std::vector<FcallValues> &y)
{
  for (std::size_t k = 0; k < std::max(x.size(), y.size()); k++)
  {
    if (k >= x.size() || k >= y.size() || x[k].n != y[k].n)
    {
      return {k, 0, 0};
    }
    const std::array<const std::vector<double> *, 5> a = {&x[k].F, &x[k].g, &x[k].b,
                                                          &x[k].d, &x[k].ref},
                                                     b = {&y[k].F, &y[k].g, &y[k].b,
                                                          &y[k].d, &y[k].ref};
    for (std::size_t f = 0; f < 5; f++)
    {
      for (std::size_t i = 0; i < std::max(a[f]->size(), b[f]->size()); i++)
      {
        if (i >= a[f]->size() || i >= b[f]->size() ||
            std::bit_cast<std::uint64_t>((*a[f])[i]) !=
                std::bit_cast<std::uint64_t>((*b[f])[i]))
        {
          return {k, f, i};
        }
      }
    }
  }
  const auto none = std::numeric_limits<std::size_t>::max();
  return {none, none, none};
}

// The cases of a record (its index: per chain its family, case and chain): chain ranges.
std::vector<std::pair<std::size_t, std::size_t>> CaseRanges(const fs::path &record)
{
  std::ifstream in(fs::path(record).replace_extension(".index.json"));
  const auto ch = nlohmann::json::parse(in).at("chains");
  std::vector<std::pair<std::size_t, std::size_t>> out;
  for (std::size_t c = 0; c < ch.size(); c++)
  {
    const bool same = c > 0 && ch[c][0] == ch[c - 1][0] && ch[c][1] == ch[c - 1][1];
    same ? void(out.back().second = c + 1) : out.push_back({c, c + 1});
  }
  return out;
}

// P3-R11 (2): every value the grid form compares at a pair site is the box form's value of
// the same (point, row) pair: call by call the grid's (d, g, ref) values are a subsequence
// of the box's in their common order (point-major, rows ascending), bit for bit, so a grid
// flip is the box's flip of that pair. Counted: calls, values, matched, the flips of each
// form.
struct PairSubsetCount
{
  long calls = 0, values = 0, matched = 0, flips_box = 0, flips_grid = 0,
       unmatched_calls = 0;
  // the offset pair sites (P3-R12 (c)): the grid's calls, those matched in order by a box
  // call of the same values with the same flip, the box's calls and flips, the grid's flips
  long offset_calls = 0, offset_matched = 0, offset_box_calls = 0, offset_flips_box = 0,
       offset_flips_grid = 0;
};

void PairSubsetOffsets(PairSubsetCount &n, const SiteCounts &box, const SiteCounts &grid)
{
  for (const auto &site : kOffsetPairSites)
  {
    static const std::remove_cvref_t<decltype(box.values.begin()->second)> none;
    const auto b = box.values.find(site), g = grid.values.find(site);
    const auto &bc = b == box.values.end() ? none : b->second;
    const auto &gc = g == grid.values.end() ? none : g->second;
    std::size_t k = 0;
    const auto same = [](const auto &x, const auto &y)  // bit for bit
    {
      return x.size() == y.size() &&
             std::memcmp(x.data(), y.data(), x.size() * sizeof(x[0])) == 0;
    };
    for (const auto &[v, flips] : gc)  // a subsequence of the box's calls
    {
      while (k < bc.size() && (!same(bc[k].first, v) || bc[k].second != flips))
      {
        k++;
      }
      n.offset_matched += k < bc.size(), k++, n.offset_calls++,
          n.offset_flips_grid += flips;
    }
    n.offset_box_calls += bc.size();
    for (const auto &x : bc)
    {
      n.offset_flips_box += x.second;
    }
  }
}

void PairSubsetChain(PairSubsetCount &n, const SiteCounts &box, const SiteCounts &grid)
{
  for (const auto &site : kPairSites)
  {
    static const std::remove_cvref_t<decltype(box.values.begin()->second)> none;
    const auto b = box.values.find(site), g = grid.values.find(site);
    const auto &bc = b == box.values.end() ? none : b->second;
    const auto &gc = g == grid.values.end() ? none : g->second;
    n.unmatched_calls += bc.size() != gc.size();
    for (std::size_t j = 0; j < std::min(bc.size(), gc.size()); j++)
    {
      std::size_t k = 0;
      for (const auto &x : gc[j].first)
      {
        while (k < bc[j].first.size() && std::memcmp(&bc[j].first[k], &x, sizeof(x)) != 0)
        {
          k++;
        }
        n.matched += k < bc[j].first.size(), k++;
      }
      n.calls++, n.values += gc[j].first.size();
      n.flips_box += bc[j].second, n.flips_grid += gc[j].second;
    }
  }
}

PairSubsetCount PairSubset(const fs::path &asset, const fs::path &record)
{
  const auto rd = identv2::io::ReadingsFromColumns(identv2::io::ReadColumns(asset));
  const auto r = LoadRecord(record);
  PairSubsetCount n;
  Tally tb, tg;
  for (const auto &[a, b] : CaseRanges(record))
  {
    if (!r.u.at("stop")[a])
    {
      const auto &table = identv2::StatementArmTable();
      const auto box =
          CompareCase(tb, r, a, b, rd, table, nullptr, identv2::CtxPrune::kBox, true);
      const auto grid =
          CompareCase(tg, r, a, b, rd, table, nullptr, identv2::CtxPrune::kGrid, true);
      for (std::size_t i = 0; i < box.size(); i++)
      {
        PairSubsetChain(n, box[i]->sink, grid[i]->sink);
        PairSubsetOffsets(n, box[i]->sink, grid[i]->sink);
      }
    }
  }
  return n;
}

// The chip's chains mapped by MapByLayer over the product's layers, each read with the
// context the map gives it, compared as CompareCase compares a layer's (P3-R17 (3)).
void CompareChipMaps(Tally &t, const RecordColumns &r,
                     const std::vector<identv2::ChainReading> &rd,
                     const identv2::ProviderLayers &layers, const identv2::ArmTable &table,
                     MapOutput *out, identv2::CtxPrune prune, const RecordColumns *status)
{
  std::vector<std::unique_ptr<ChainRun>> run;
  std::vector<identv2::MapChain> chains;
  for (std::size_t c = 0; c < rd.size(); c++)
  {
    run.push_back(std::make_unique<ChainRun>(r, c, rd[c].guard_X));
    run.back()->sink.fvalues_site = c == t.fvalues.row ? t.fvalues.site : std::string();
    chains.push_back({&run.back()->guard, &rd[c], &run.back()->calls});
  }
  const identv2::FramePlace none = [](std::size_t, double, double,
                                      double) -> std::array<double, 2>
  { throw std::logic_error("a chip's chain is planar: no frame is placed"); };
  auto t0 = std::chrono::steady_clock::now();
  const auto pm = identv2::MapByLayer(chains, layers, none, table, prune);
  t.map_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  for (std::size_t c = 0; c < rd.size(); c++)
  {
    SameGaps(t, rd[c], pm.context[c].layer->ctx, pm.context[c].chain, 4096);
  }
  std::vector<std::vector<double>> q;
  std::vector<identv2::ProviderReading> o;  // every read made before any output is kept
  t0 = std::chrono::steady_clock::now();
  for (std::size_t c = 0; c < rd.size(); c++)
  {
    const auto [qa, qb] = Range(r, "q", c);
    q.emplace_back(r.f.at("q").begin() + qa, r.f.at("q").begin() + qb);
    o.push_back(identv2::ReadProvider(run[c]->guard, rd[c], *pm.map[c], q.back(),
                                      run[c]->calls, pm.context[c]));
  }
  t.map_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  for (std::size_t c = 0; c < rd.size(); c++)
  {
    if (out)
    {
      out->Add(*pm.map[c], q[c], o[c]);
    }
    CompareChain(t, r, c, rd[c], *run[c], *pm.map[c], o[c], prune);
    if (status)
    {
      CompareStatus(t, *status, c, rd[c], *run[c], *pm.map[c], q[c], o[c]);
    }
  }
  if (t.fvalues.row < rd.size())  // the locating dump (P3-R21 (1))
  {
    t.fvalues_got = run[t.fvalues.row]->sink.fvalues;
    if (!t.fvalues.dir.empty())
    {
      WriteFvalues(t.fvalues.dir, t.fvalues_got);
    }
  }
}

// P3-R23 (3): LayersOf over a chip's chains handed in the order `order` (a permutation of
// their indices), each layer's chains named by their index, against `want`: {equal as a
// PARTITION (sets of chains; the layers' order free), equal as ordered lists}.
std::array<bool, 2> SameLayers(const identv2::Guard &guard,
                               const std::vector<std::vector<double>> &xyz,
                               const std::vector<std::size_t> &order,
                               const std::vector<std::vector<std::size_t>> &want)
{
  std::vector<std::vector<double>> in;
  for (const auto c : order)
  {
    in.push_back(xyz[c]);
  }
  std::vector<std::vector<std::size_t>> got;
  std::set<std::set<std::size_t>> a, b;
  for (const auto &l : identv2::LayersOf(guard, in).chains)
  {
    got.emplace_back();
    for (const auto i : l)
    {
      got.back().push_back(order[i]);
    }
    a.emplace(got.back().begin(), got.back().end());
  }
  for (const auto &l : want)
  {
    b.emplace(l.begin(), l.end());
  }
  return {got.size() == want.size() && a == b, got == want};
}

// A CHIP BY THE PRODUCT'S LAYERS (P3-R17 (3); P3-R1): a record with its chains' P-1-kept
// nodes (kept_xyz: rows x, y, z, statement um; the P3 lane's bin/c9/record_chip.py): the
// layers formed by LayersOf over the chip's one guard, their chains required equal to the
// record's layers (its cases: layers by z, chains by index), the chip mapped by MapByLayer
// and every chain read with the context it gives and compared as a set's chain.
void CompareChip(Tally &t, const RecordColumns &r, const fs::path &record,
                 const std::vector<identv2::ChainReading> &rd,
                 const identv2::ArmTable &table, MapOutput *out, identv2::CtxPrune prune,
                 const RecordColumns *status)
{
  std::vector<std::vector<double>> xyz;
  for (std::size_t c = 0; c < rd.size(); c++)
  {
    const auto [a, b] = Range(r, "kept_xyz", c);
    xyz.emplace_back(r.f.at("kept_xyz").begin() + a, r.f.at("kept_xyz").begin() + b);
  }
  const identv2::Guard guard(rd.at(0).guard_X);  // one guard domain a chip
  const auto layers = identv2::LayersOf(guard, xyz);
  std::vector<std::vector<std::size_t>> want;
  for (const auto &[a, b] : CaseRanges(record))
  {
    want.emplace_back();
    for (std::size_t c = a; c < b; c++)
    {
      want.back().push_back(c);
    }
  }
  std::vector<std::size_t> order(xyz.size());
  for (std::size_t c = 0; c < order.size(); c++)
  {
    order[c] = c;
  }
  t.layers_by_product = true, t.layers_equal = SameLayers(guard, xyz, order, want)[0];
  std::mt19937_64 rng(2026);  // one permuted chip: Fisher-Yates by the generator's words
  for (std::size_t c = order.size(); c > 1; c--)
  {
    std::swap(order[c - 1], order[rng() % c]);
  }
  const auto permuted = SameLayers(guard, xyz, order, want);
  t.layers_permuted_equal = permuted[0], t.layers_permuted_ordered = permuted[1];
  for (const auto &l : layers.chains)
  {
    t.layer_chains.push_back(l.size());
  }
  if (!t.layers_equal)  // no chain is mapped: the layers are not the record's
  {
    t.Note("chip: LayersOf gives " + std::to_string(layers.chains.size()) +
           " layers, not the record's " + std::to_string(want.size()));
    return;
  }
  CompareChipMaps(t, r, rd, layers, table, out, prune, status);
}

// One set: P2's per-chain asset (the pinned statement's readings) and the pinned map's
// record of the same chains (stopped cases skipped: the map refuses them).
Tally CompareSet(const fs::path &asset, const fs::path &record, MapOutput *out = nullptr,
                 identv2::CtxPrune prune = identv2::CtxPrune::kBox,
                 const fs::path &status_record = {}, const std::string &move = {},
                 const FvaluesTarget &target = {})
{
  auto readings = identv2::io::ReadingsFromColumns(identv2::io::ReadColumns(asset));
  std::mt19937_64 bits(2026);  // the tip's moves: one ulp a coordinate, its side seeded
  for (auto &rd : readings)
  {
    for (std::size_t k = 0; k < rd.atoms.P.size() && !move.empty(); k++)
    {
      double &x = rd.atoms.P[k];
      x = move == "ulp" ? std::nextafter(x, (bits() & 1) ? 1e300 : -1e300)
                        : x + (k % 2 ? -1000.0 : 1000.0);  // 'shift': (+1e3, -1e3) um
    }
  }
  const auto r = LoadRecord(record);
  REQUIRE(readings.size() == r.u.at("stop").size());
  const auto status = status_record.empty() ? RecordColumns{} : LoadRecord(status_record);
  REQUIRE((status_record.empty() || readings.size() == status.u.at("stop").size()));
  const auto &table = identv2::StatementArmTable();
  Tally t;
  t.moved = !move.empty();
  t.fvalues = target;
  if (const char *e = std::getenv("PALACE_IDV2_PROVIDER_FVALUES"); e && target.site.empty())
  {  // <record file name>:<row>:<site>:<dir> (the site's own colons kept; the dir has none)
    const std::string s(e);
    const auto p1 = s.find(':'), p2 = s.find(':', p1 + 1), p4 = s.rfind(':');
    if (p1 != std::string::npos && s.substr(0, p1) == record.filename().string())
    {
      t.fvalues = {std::stoul(s.substr(p1 + 1, p2 - p1 - 1)), s.substr(p2 + 1, p4 - p2 - 1),
                   s.substr(p4 + 1)};
    }
  }
  if (r.i.count("kept_xyz.off"))  // a chip by the product's layers (P3-R17 (3))
  {
    for (std::size_t c = 0; c < readings.size(); c++)
    {
      REQUIRE((!r.u.at("stop")[c] &&
               std::memcmp(&readings[c].atoms.T, &r.f.at("T")[c], sizeof(double)) == 0));
    }
    CompareChip(t, r, record, readings, table, out, prune,
                status_record.empty() ? nullptr : &status);
    return t;
  }
  for (const auto &[a, b] : CaseRanges(record))
  {
    bool stop = false;  // a refused case (NeedleChain): every chain of it
    for (std::size_t c = a; c < b; c++)
    {
      stop = stop || r.u.at("stop")[c];
      REQUIRE((r.u.at("stop")[c] ||
               std::memcmp(&readings[c].atoms.T, &r.f.at("T")[c], sizeof(double)) == 0));
    }
    try
    {
      if (!stop)
      {
        CompareCase(t, r, a, b, readings, table, out, prune, false,
                    status_record.empty() ? nullptr : &status);
      }
    }
    catch (const std::runtime_error &e)
    {
      t.calls_missing += b - a, stop = true,
                                t.Note("chains " + std::to_string(a) + ": " + e.what());
    }
    for (std::size_t c = a; c < b && stop && out; c++)
    {
      out->Add({}, {}, {});  // a refused case's chain: an empty entry keeps the order
    }
  }
  return t;
}

std::string Summary(const std::string &name, const Tally &t)
{
  std::ostringstream s;
  s << name << ": chains " << t.chains << "; map chains " << t.map_chains
    << ", records equal " << t.records_equal << ", members equal " << t.members_equal
    << ", bands with their sources as a list " << t.pb_list_equal << " / as a set "
    << t.pb_set_equal << "; floats " << t.floats << " (bit-equal " << t.floats_bits
    << ", within tau " << t.floats_tau << ", beyond " << t.floats_beyond
    << ", prov_c at the seam " << t.prov_c_seam << "); points " << t.points;
  for (const auto &[f, n] : t.field_diff)
  {
    s << ", " << f << " differ " << n;
  }
  s << "; calls " << t.calls << " (exact " << t.calls_exact << ", near " << t.calls_near
    << ", missing " << t.calls_missing << ", sequence unequal " << t.sequence_unequal
    << ", later commits' " << t.calls_unported << "; P2's own calls on " << t.real_chains
    << " chains); site chains " << t.site_chains << ", sites equal " << t.sites_equal
    << "; context exact on " << t.ctx_exact << " chains, one way on " << t.ctx_one_way
    << "; largest guard width at a pair site " << t.pair_width
    << " um, at an offset pair site " << t.offset_width
    << " um; offset gaps by the sample index " << t.gap_pairs << " pairs, unequal to the "
    << "full minimum " << t.gap_unequal << "; the map's seconds " << t.map_seconds;
  s << "; FACTOR ROWS (P3-R16) chains " << t.fcall_chains << ", equal " << t.fcalls_equal
    << (t.moved ? " (counts; digests not compared under moves)" : " (counts and digests)")
    << ", without fcalls " << t.fcalls_absent << ", rows seen " << t.fcall_rows.size();
  if (t.by_cluster)  // a chip's record (record_chip.py)
  {
    s << "; CHIP: chains whose offset pair sites are reported (the reference's kept rows) "
      << t.by_cluster;
  }
  if (t.layers_by_product)  // P3-R17 (3)
  {
    s << "; LAYERS by LayersOf (the kept nodes' z) " << t.layer_chains.size() << ":";
    for (const auto n : t.layer_chains)
    {
      s << " " << n;
    }
    s << " chains, equal to the record's as a partition " << (t.layers_equal ? "yes" : "NO")
      << "; a permuted chip's equal as a partition "
      << (t.layers_permuted_equal ? "yes" : "NO") << ", as ordered lists "
      << (t.layers_permuted_ordered ? "yes" : "no") << "; mapped by MapByLayer";
  }
  if (t.moved)  // the tip's moves
  {
    s << "; MOVED: site flips moving " << t.flips_moved;
  }
  if (t.status_chains)  // commit 6
  {
    s << "; STATUS chains " << t.status_chains << ", members' spans " << t.span_members
      << " (chains differing " << t.span_differ << "), points " << t.status_points
      << " (differing " << t.status_differ << "), site counts differing on "
      << t.status_sites_differ << " chains; letters";
    for (const auto &[l, n] : t.letters)
    {
      s << " " << l << " " << n;
    }
  }
  for (const auto &[site, n] : t.pair_counts)  // the grid form's pair sites (P3-R11 (b))
  {
    s << "; " << site << " values " << n[0] << " / grid " << n[1] << ", flips " << n[2]
      << " / grid " << n[3];
  }
  return s.str();
}

void CheckTally(const std::string &name, const Tally &t)
{
  std::cout << "identification v2 provider record " << Summary(name, t) << "\n";
  for (const auto &n : t.notes)
  {
    std::cout << "  " << n << "\n";
  }
  CHECK(t.chains > 0);
  CHECK(t.records_equal == t.map_chains);
  CHECK(t.members_equal == t.map_chains);
  CHECK(t.pb_set_equal == t.map_chains);
  CHECK(t.pb_list_equal == t.map_chains);
  CHECK(t.floats_beyond == 0);
  for (const auto &[f, n] : t.field_diff)
  {
    INFO(f);
    CHECK(n == 0);
  }
  CHECK(t.calls_missing == 0);
  CHECK(t.sequence_unequal == 0);
  CHECK(t.sites_equal == t.site_chains);
  // P3-R16, P3-R21: every chain's factor rows (F, g, b, d and ref bit for bit by their
  // digest) as the record's, and the record holds them
  CHECK(t.fcalls_absent == 0);
  CHECK(t.fcalls_equal == t.fcall_chains);
  CHECK((!t.layers_by_product || t.layers_equal));  // P3-R17 (3): a chip's layers
  CHECK((!t.layers_by_product || (t.layers_permuted_equal && !t.layers_permuted_ordered)));
  // P3-R11 (3): the prune's margin beyond the largest hit exceeds 100 x every guard width
  CHECK(100.0 * t.pair_width < identv2::kCtxPruneMarginR * identv2::kRStatementUm);
  // P3-R12: a row passes within OffsetPassBound + (1 + sqrt 2) x the offset pair sites'
  // guard width; the candidates' margin exceeds 100 x that width; g = the full minimum
  CHECK(100.0 * t.offset_width < identv2::kOffsetPruneMarginR * identv2::kRStatementUm);
  CHECK(t.gap_unequal == 0);
  for (const auto &[site, n] : t.pair_counts)  // moved inputs: the far pairs' flips move
  {
    CHECK((n[1] <= n[0] && (t.moved || n[3] <= n[2])));
  }
  // commit 6: with a --status record, every member's spans and every point's status equal
  CHECK(t.span_differ == 0);
  CHECK(t.status_differ == 0);
  CHECK(t.status_sites_differ == 0);
}

// commit 5: needles() on the input chains of every case of a needle record
// (record_statement_calls.py --needles: the chains as the harness hands them to suite_read,
// the guard's X, the pinned answer and its three sites' counts; the map's record holds
// none).
struct NeedleTally
{
  long cases = 0, chains = 0, needles = 0, equal = 0, sites_equal = 0, calls = 0;
  long fcalls_equal = 0;  // P3-R16: the factor row 898:19's calls and digest per case
};

std::vector<std::int64_t> Column(const RecordColumns &r, const std::string &name)
{
  const auto it = r.i.find(name);  // a list of no entry is written without its column
  return it == r.i.end() ? std::vector<std::int64_t>{} : it->second;
}

NeedleTally CompareNeedles(const fs::path &path)
{
  const auto r = LoadRecord(path);
  const auto co = Column(r, "chains.off"), no = Column(r, "needles.off"),
             so = Column(r, "sites.off"), po = Column(r, "P.off"),
             nc = Column(r, "needles.chain"), nn = Column(r, "needles.node"),
             sc = Column(r, "sites.call"), sca = Column(r, "sites.calls"),
             sn = Column(r, "sites.n"), sf = Column(r, "sites.flips");
  NeedleTally t;
  for (std::size_t k = 0; k + 1 < co.size(); k++)
  {
    std::vector<identv2::StatementChain> chains;
    for (auto c = co[k]; c < co[k + 1]; c++)
    {
      const auto &P = r.f.at("P");
      chains.push_back(
          {{P.begin() + po[c], P.begin() + po[c + 1]}, r.u.at("closed")[c] != 0});
    }
    SiteCounts sink;
    const auto got = identv2::Needles(identv2::Guard(r.f.at("X")[k], &sink), chains);
    std::vector<std::array<std::size_t, 2>> want;
    for (auto j = no[k]; j < no[k + 1]; j++)
    {
      want.push_back({static_cast<std::size_t>(nc[j]), static_cast<std::size_t>(nn[j])});
    }
    std::map<std::string, std::array<long, 3>> sites;
    for (auto j = so[k]; j < so[k + 1]; j++)
    {
      sites[r.strings.at(sc[j])] = {sca[j], sn[j], sf[j]};
      t.calls += sca[j];
    }
    t.cases++, t.chains += chains.size(), t.needles += want.size();
    t.equal += got == want, t.sites_equal += sink.counts == sites;
    t.fcalls_equal += r.i.count("fcalls.off") && RecordedFcalls(r, k) == sink.fcalls;
  }
  return t;
}

void CheckNeedles(const std::string &name, const NeedleTally &t)
{
  std::cout << "identification v2 provider needles " << name << ": cases " << t.cases
            << ", chains " << t.chains << ", needles " << t.needles << ", answers equal "
            << t.equal << ", sites equal " << t.sites_equal << ", calls " << t.calls
            << ", factor rows equal " << t.fcalls_equal << "\n";
  CHECK((t.cases > 0 && t.equal == t.cases && t.sites_equal == t.cases && t.calls > 0));
  CHECK(t.fcalls_equal == t.cases);
}

}  // namespace

TEST_CASE("IdentificationV2 provider map equals the pinned map on the recorded sample",
          "[identificationv2][Serial]")
{
  // A sample of the map, bd and att sets (record_statement_calls.py and P2's
  // dump_chain_reading.py on the same families and cases, stored: read with or without
  // zlib; MANIFEST.tsv); att's (commit 5): cases of two chains with offset intervals.
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  for (const std::string set : {"map", "bd", "att"})
  {
    for (const auto prune : {identv2::CtxPrune::kBox, identv2::CtxPrune::kGrid})
    {
      const auto t = CompareSet(dir / ("sample-" + set + "-r.npz"),
                                dir / ("sample-" + set + "-rec.npz"), nullptr, prune,
                                dir / ("sample-" + set + "-status.npz"));
      CheckTally("sample " + set + (prune == identv2::CtxPrune::kBox ? " box" : " grid"),
                 t);
      CHECK((set != "att" || prune != identv2::CtxPrune::kBox || t.gap_pairs > 0));
      CHECK((t.status_chains == t.chains && t.span_members > 0));  // commit 6
    }
  }
}

TEST_CASE("IdentificationV2 provider map on P2's own calls equals the pinned map",
          "[identificationv2][Serial]")
{
  // Commit 8 (P3-R19): the stage's calls (P2's Read, SectionStretches, ArcLengthOf on the
  // chain's reading, no replay) on the stored samples of map, bd, att, the six rows' two
  // chains of bd and loop-map (two loops of map12_loop_p10 of one member each: their
  // section stretch runs through the seam): every output, site count and factor row as the
  // pinned map's.
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  RealCallsOn real;
  for (const std::string set :
       {"sample-map", "sample-bd", "sample-att", "rows6-bd", "loop-map"})
  {
    for (const auto prune : {identv2::CtxPrune::kBox, identv2::CtxPrune::kGrid})
    {
      const auto status = dir / (set + "-status.npz");
      const auto t = CompareSet(dir / (set + "-r.npz"), dir / (set + "-rec.npz"), nullptr,
                                prune, fs::exists(status) ? status : fs::path{});
      CheckTally("own calls " + set + (prune == identv2::CtxPrune::kBox ? " box" : " grid"),
                 t);
      CHECK((t.real_chains == t.chains && t.calls == 0));
    }
  }
}

namespace
{

// Commit 8 (P3-R19): THE STAGE ITSELF on one case of a stored sample: RunProviderStage fed
// the case's readings as P2's result (one guard of the case's X; each chain's rows its
// reading's nodes at z = 20 um x its plane: a layer a plane) and the record's points as the
// dump points; its layers, maps and readings against the pinned map's.
void CompareStageCase(Tally &t, const RecordColumns &r, std::size_t a, std::size_t b,
                      const std::vector<identv2::ChainReading> &rd,
                      const identv2::ArmTable &table, const RecordColumns &status,
                      const std::vector<int> &plane)
{
  identv2::StatementStageResult st;
  st.X = rd[a].guard_X;
  std::vector<std::vector<double>> raw;
  std::vector<identv2::StatementDumpPoints> points;
  for (std::size_t c = a; c < b; c++)
  {
    REQUIRE(rd[c].guard_X == st.X);
    st.chains.push_back({c, {}, {}, {}, rd[c]});
    auto &rows = raw.emplace_back();
    for (std::size_t k = 0; k + 1 < rd[c].atoms.P.size(); k += 2)
    {
      rows.insert(rows.end(),
                  {rd[c].atoms.P[k], rd[c].atoms.P[k + 1], 20.0 * plane[c - a]});
    }
    const auto [qa, qb] = Range(r, "q", c);
    points.push_back(
        {std::vector<double>(r.f.at("q").begin() + qa, r.f.at("q").begin() + qb), {}, {}});
  }
  const auto out = identv2::RunProviderStage(st, raw, points, table);
  {
    // The same stage with the root's spread (the uncertain corners in blocks through the
    // packed forms and the kernel: UncertainCornersSpread): every layer's uncertain rows
    // and every chain's reading the same.
    // (a session of this rank alone: the case is not collective; a [Serial] case run on
    // several ranks must not wait for another rank's answer)
    identv2::RootSpread spread(MPI_COMM_SELF);
    const auto over = identv2::RunProviderStage(st, raw, points, table, &spread);
    spread.Finish();
    // by the bytes: a point with no provider corner holds a NaN
    const auto bits = [](const std::vector<double> &a, const std::vector<double> &b)
    {
      return a.size() == b.size() &&
             std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
    };
    bool same = over.maps.layers.size() == out.maps.layers.size() &&
                over.readings.size() == out.readings.size();
    for (std::size_t k = 0; same && k < out.maps.layers.size(); k++)
    {
      const auto &u = out.maps.layers[k].corners.unc, &v = over.maps.layers[k].corners.unc;
      same = bits(u.x, v.x) && bits(u.y, v.y) && bits(u.th, v.th) &&
             bits(u.convex, v.convex) && bits(u.vertex, v.vertex) && bits(u.s, v.s) &&
             bits(u.ra, v.ra) && u.chain == v.chain;
      t.stage_spread_rows += static_cast<long>(u.Size());
    }
    for (std::size_t k = 0; same && k < out.readings.size(); k++)
    {
      same = over.readings[k].prov == out.readings[k].prov &&
             bits(over.readings[k].prov_c, out.readings[k].prov_c) &&
             over.readings[k].prov_hits == out.readings[k].prov_hits;
    }
    t.stage_spread_differ += same ? 0 : 1;
  }
  t.stage_cases++,
      t.stage_layers_planned +=
      out.layers.chains.size() == std::set<int>(plane.begin(), plane.end()).size();
  // the dump's per-point columns (ProviderDumpFiles) hold the stage's readings, chain after
  // chain at its points; the coded classes by the manifest's names
  const auto files = identv2::ProviderDumpFiles(out, st.X, table);
  const auto names = nlohmann::json::parse(files.at("provider.json"))["Names"];
  std::map<std::string, std::string> want, got;
  auto put = [&want](const std::string &f, auto v)
  { want[f].append(reinterpret_cast<const char *>(&v), sizeof(v)); };
  for (const auto &o : out.readings)
  {
    for (std::size_t i = 0; i < o.prov.size(); i++)
    {
      put("prov", o.prov[i]), put("prov_c", o.prov_c[i]);
      put("prov_hits", static_cast<std::int32_t>(o.prov_hits[i]));
      put("prov_band", o.prov_band[i]), put("tail12", o.tail12[i]);
      put("arm_unm", o.arm_unm[i]), put("ctx12", o.ctx12[i]);
      put("ctx12_dom", o.ctx12_dom[i]), put("mesh_dep", o.mesh_dep[i]);
      want["tail12_cls"] += o.tail12_cls[i] + "\n",
          want["ctx12_cls"] += o.ctx12_cls[i] + "\n";
    }
  }
  for (const auto &[f, w] : want)
  {
    const auto a = palace::npy::ParseNpy(files.at("provider_" + f + ".npy"));
    std::string &g = got[f];
    if (f == "tail12_cls" || f == "ctx12_cls")
    {
      for (std::size_t i = 0; i < a.data.size(); i += 4)
      {
        std::int32_t x;
        std::memcpy(&x, a.data.data() + i, 4);
        g += (x < 0 ? std::string() : names[f][x].get<std::string>()) + "\n";
      }
    }
    else
    {
      g = a.data;
    }
    t.stage_dump_columns++, t.stage_dump_differ += g != w;
  }
  for (std::size_t c = a; c < b; c++)
  {
    const auto &pm = *out.maps.map[c - a];
    const auto [ka, kb] = Range(r, "members", c);
    t.chains++, t.map_chains++;
    t.members_equal +=
        std::equal(pm.members.begin(), pm.members.end(), r.i.at("members").begin() + ka,
                   r.i.at("members").begin() + kb);
    t.records_equal += SamePieces(t, r, c, pm) && SameArms(t, r, c, pm) &&
                       SameTails(t, r, c, pm) && SameIntervals(t, r, "unm", c, pm.unm) &&
                       SameOffsets(t, r, c, pm) &&
                       pm.loop_model == bool(r.u.at("loop_model")[c]);
    SameBands(t, r, c, pm);
    SamePoints(t, r, c, out.readings[c - a], rd[c].atoms.closed, rd[c].atoms.T);
    t.status_chains++;  // each point's status (commit 6's StatusOf at the dump points)
    SameStatus(t, status, c, points[c - a].s, out.status[c - a]);
  }
}

}  // namespace

TEST_CASE("IdentificationV2 provider stage equals the pinned map on the recorded sample",
          "[identificationv2][Serial]")
{
  // Commit 8 (P3-R19): RunProviderStage (the seam's call: P2's own Read, SectionStretches
  // and ArcLengthOf, LayersOf, MapByLayer with P2's frames in the grid form, ReadProvider
  // at the dump points) case by case on the stored samples of map, bd, att and loop-map,
  // and att's cases (one X) as ONE stage, each case its own layer: a chain read with
  // another chain's reading, points, context or layer shows there.
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  const auto &table = identv2::StatementArmTable();
  for (const std::string set : {"sample-map", "sample-bd", "sample-att", "loop-map"})
  {
    const auto rd =
        identv2::io::ReadingsFromColumns(identv2::io::ReadColumns(dir / (set + "-r.npz")));
    const auto r = LoadRecord(dir / (set + "-rec.npz"));
    const auto status = LoadRecord(dir / (set + "-status.npz"));
    Tally t;
    std::vector<int> plane(rd.size(), -1);  // each case's plane in the one-stage form
    int cases = 0;
    for (const auto &[a, b] : CaseRanges(dir / (set + "-rec.npz")))
    {
      bool stop = false;  // a refused case (a needle) never reaches the stage
      for (std::size_t c = a; c < b; c++)
      {
        stop = stop || r.u.at("stop")[c];
      }
      if (!stop)
      {
        CompareStageCase(t, r, a, b, rd, table, status, std::vector<int>(b - a, 0));
        std::fill(plane.begin() + a, plane.begin() + b, cases++);
      }
    }
    CheckTally("stage " + set, t);
    CHECK((t.stage_cases > 0 && t.stage_layers_planned == t.stage_cases));
    CAPTURE(t.stage_spread_rows);
    CHECK(t.stage_spread_differ == 0);
    CHECK(t.status_chains == t.chains);
    CHECK((t.stage_dump_columns == 11 * t.stage_cases && t.stage_dump_differ == 0));
    if (set == "sample-att")  // ONE stage of every case (one X), each its own layer
    {
      REQUIRE(std::count(plane.begin(), plane.end(), -1) == 0);
      Tally u;
      CompareStageCase(u, r, 0, rd.size(), rd, table, status, plane);
      CheckTally("stage sample-att, one stage of " + std::to_string(cases) + " layers", u);
      CHECK((u.stage_layers_planned == 1 && u.status_chains == u.chains));
      CHECK((u.stage_dump_columns == 11 && u.stage_dump_differ == 0));
    }
  }
}

TEST_CASE("IdentificationV2 provider factor rows: a planted change is found and located",
          "[identificationv2][Serial]")
{
  // P3-R21 (1): att's sample, chain 3, site prov:556:15 (_free_sources' lower compare of C,
  // F = F_C, 2 calls of 255 values): the C++ calls value by value equal those that
  // record_statement_calls.py --fvalues=3:prov:556:15 wrote (sample-att-fvalues.npz); one
  // factor moved by one ulp is found by the site's digest and located by the dump.
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  const std::string site = "prov:556:15";
  const auto t = CompareSet(dir / "sample-att-r.npz", dir / "sample-att-rec.npz", nullptr,
                            identv2::CtxPrune::kBox, {}, {}, {3, site, {}});
  CHECK((t.fcall_chains > 0 && t.fcalls_equal == t.fcall_chains));
  const auto want = ReadFvalues(dir / "sample-att-fvalues.npz");
  auto got = t.fvalues_got;
  REQUIRE(want.size() == 2);
  REQUIRE(got.size() == want.size());
  auto digest = [](const std::vector<FcallValues> &calls)
  {
    std::uint64_t s = 0;
    for (const auto &x : calls)
    {
      s += identv2::fcall::CallDigest(x.n, x.F, x.g, x.b, x.d, x.ref);
    }
    return s;
  };
  const auto rec = RecordedFcalls(LoadRecord(dir / "sample-att-rec.npz"), 3).at(site);
  CHECK(digest(got) == rec.digest);
  CHECK(digest(want) == rec.digest);
  constexpr auto none = std::numeric_limits<std::size_t>::max();
  CHECK(FirstDifference(got, want) == std::array<std::size_t, 3>{none, none, none});
  got[1].F.at(200) = std::nextafter(got[1].F.at(200), 1e300);  // THE PLANT: one ulp
  CHECK(digest(got) != rec.digest);
  CHECK(FirstDifference(got, want) == std::array<std::size_t, 3>{1, 0, 200});
}

TEST_CASE("IdentificationV2 provider canary: the att chains a contracted build breaks",
          "[identificationv2][Serial]")
{
  // P3-R17 (MINOR-2): three chains of the att set (rows 3469, 3798, 3813 of its record;
  // canary-att-*: subset_rows.py of P2's per-chain asset and of a record of their family)
  // whose replay of the statement's calls breaks when the array units are built with
  // contraction (a call of kind 2 not recorded): P3's own canary, in both forms.
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  for (const auto prune : {identv2::CtxPrune::kBox, identv2::CtxPrune::kGrid})
  {
    const auto t =
        CompareSet(dir / "canary-att-r.npz", dir / "canary-att-rec.npz", nullptr, prune);
    CheckTally(std::string("canary att") +
                   (prune == identv2::CtxPrune::kBox ? " box" : " grid"),
               t);
    CHECK(t.chains == 3);
  }
}

TEST_CASE("IdentificationV2 provider factor rows the samples miss: two chains of bd",
          "[identificationv2][Serial]")
{
  // P3-R23 (1): the six factor rows met by the full sets only, prov:148:21b, 168:11,
  // 171:58, 171:58b, 399:51, 407:47 (the fix round's check, MAJOR-1): rows 3875 and 8880 of
  // bd's record (rows6-bd-*: subset_rows.py of P2's per-chain asset and of a record of
  // their two families), in both forms, every factor row's counts and digest compared.
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  for (const auto prune : {identv2::CtxPrune::kBox, identv2::CtxPrune::kGrid})
  {
    const auto t =
        CompareSet(dir / "rows6-bd-r.npz", dir / "rows6-bd-rec.npz", nullptr, prune);
    CheckTally(std::string("six rows bd") +
                   (prune == identv2::CtxPrune::kBox ? " box" : " grid"),
               t);
    CHECK(t.chains == 2);
    for (const std::string row : {"prov:148:21b", "prov:168:11", "prov:171:58",
                                  "prov:171:58b", "prov:399:51", "prov:407:47"})
    {
      CHECK(t.fcall_rows.count(row) == 1);
    }
  }
}

TEST_CASE("IdentificationV2 provider chip layers are compared as a partition",
          "[identificationv2][Serial]")
{
  // P3-R23 (3) (the fix round's check, MINOR-2): a chip's form of three sheets (z 0, 4.8,
  // 9.6 um), its chains interleaved: LayersOf's layers are the expected partition for the
  // chains in their order and in a permuted order, whose ordered lists differ.
  std::vector<std::vector<double>> xyz;
  std::vector<std::vector<std::size_t>> want(3);
  std::vector<std::size_t> same;
  for (std::size_t c = 0; c < 12; c++)
  {
    const double y = 10.0 * static_cast<double>(c), z = 4.8 * static_cast<double>(c % 3);
    xyz.push_back({0.0, y, z, 20.0, y, z});
    want[c % 3].push_back(c);
    same.push_back(c);
  }
  const identv2::Guard guard(10000.0);
  const std::vector<std::size_t> order{11, 3, 7, 0, 5, 9, 1, 10, 2, 6, 4, 8};
  CHECK(SameLayers(guard, xyz, same, want) == std::array<bool, 2>{true, true});
  CHECK(SameLayers(guard, xyz, order, want) == std::array<bool, 2>{true, false});
  want[0].push_back(want[1].back());  // a chain in another layer: not the partition
  want[1].pop_back();
  CHECK(SameLayers(guard, xyz, order, want) == std::array<bool, 2>{false, false});
}

TEST_CASE(
    "IdentificationV2 provider needles equal the pinned needles on the recorded sample",
    "[identificationv2][Serial]")
{
  // commit 5: the samples' input chains (record_statement_calls.py --needles on the
  // sample's families and cases; MANIFEST.tsv)
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  for (const std::string set : {"map", "bd", "att"})
  {
    CheckNeedles("sample " + set, CompareNeedles(dir / ("sample-" + set + "-needles.npz")));
  }
}

TEST_CASE("IdentificationV2 provider grid form's pair values are the box form's",
          "[identificationv2][Serial]")
{
  // P3-R11 (2): on the stored sample and (PALACE_IDV2_PROVIDER) on the map set, every value
  // the grid form compares at a pair site is the box form's of the same pair, bit for bit
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "provider";
  const char *full = std::getenv("PALACE_IDV2_PROVIDER");
  std::vector<std::pair<fs::path, fs::path>> sets = {
      {dir / "sample-map-r.npz", dir / "sample-map-rec.npz"},
      {dir / "sample-bd-r.npz", dir / "sample-bd-rec.npz"},
      {dir / "sample-att-r.npz", dir / "sample-att-rec.npz"}};
  if (full)
  {
    sets.push_back({fs::path(full) / "map-r.npz", fs::path(full) / "map-rec.npz"});
    sets.push_back({fs::path(full) / "att-r.npz", fs::path(full) / "att-rec.npz"});
  }
  for (const auto &[asset, rec] : sets)
  {
    const auto n = PairSubset(asset, rec);
    std::cout << "identification v2 provider pair values " << rec.filename().string()
              << ": calls " << n.calls << ", grid values " << n.values << ", matched "
              << n.matched << ", flips box " << n.flips_box << " / grid " << n.flips_grid
              << ", calls unmatched " << n.unmatched_calls << "; offset pair calls "
              << n.offset_box_calls << " / grid " << n.offset_calls << ", matched "
              << n.offset_matched << ", flips " << n.offset_flips_box << " / grid "
              << n.offset_flips_grid << "\n";
    CHECK((n.calls > 0 && n.unmatched_calls == 0 && n.matched == n.values));
    CHECK(n.flips_grid <= n.flips_box);
    // P3-R12 (c): every grid call at an offset pair site is a box call of the same pair
    CHECK((n.offset_matched == n.offset_calls && n.offset_calls <= n.offset_box_calls));
    CHECK(n.offset_flips_grid <= n.offset_flips_box);
    CHECK((rec.filename().string().find("att") == std::string::npos || n.offset_calls > 0));
  }
}

TEST_CASE("IdentificationV2 provider map equals the pinned map on the full sets",
          "[identificationv2][Serial]")
{
  // PALACE_IDV2_PROVIDER=<dir> holding <set>-r.npz (P2's per-chain asset) and <set>-rec.npz
  // (the record) of each set named in PALACE_IDV2_PROVIDER_SETS (default 'map bd'): the
  // lane's assets, re-made byte for byte by their recipe; a chip is named as a set (its
  // layers the cases; its readings in the record's order); PALACE_IDV2_PROVIDER_OUT=<dir>:
  // the C++ map's outputs written to <dir>/<set>/ (cpp_provider.py serves them to the
  // harness).
  const char *dir = std::getenv("PALACE_IDV2_PROVIDER");
  if (!dir)
  {
    SKIP("PALACE_IDV2_PROVIDER is not set");
  }
  const char *sets = std::getenv("PALACE_IDV2_PROVIDER_SETS");
  std::istringstream in(sets ? sets : "map bd");
  const char *out_dir = std::getenv("PALACE_IDV2_PROVIDER_OUT");  // the C++ map's outputs
  // PALACE_IDV2_PROVIDER_FORMS (default 'box grid'): the forms compared; a whole chip's box
  // form (the file's candidate rows at every point) runs over an hour single-threaded
  const char *forms = std::getenv("PALACE_IDV2_PROVIDER_FORMS");
  const std::string form = forms ? forms : "box grid";
  for (std::string set; in >> set;)
  {
    MapOutput out;  // the product's form: the grid's prune (P3-R10); the box form beside it
    const fs::path asset = fs::path(dir) / (set + "-r.npz"),
                   rec = fs::path(dir) / (set + "-rec.npz"),
                   status = fs::path(dir) / (set + "-status.npz");  // commit 6, if made
    const auto st = fs::exists(status) ? status : fs::path{};
    if (form.find("box") != std::string::npos)
    {
      CheckTally(set + " box",
                 CompareSet(asset, rec, nullptr, identv2::CtxPrune::kBox, st));
    }
    if (form.find("grid") != std::string::npos)
    {
      CheckTally(set + " grid", CompareSet(asset, rec, out_dir ? &out : nullptr,
                                           identv2::CtxPrune::kGrid, st));
    }
    if (out_dir)
    {
      out.Write(fs::path(out_dir) / set);
    }
    // THE TIP'S MOVES (PALACE_IDV2_PROVIDER_MOVE='ulp shift'): every position moved one
    // ulp, or shifted rigidly by (+1e3, -1e3) um (the guard's domain as stated): every
    // discrete field and every float as the record's, the site counts without their flips
    const char *mv = std::getenv("PALACE_IDV2_PROVIDER_MOVE");
    std::istringstream moves(mv ? mv : "");
    for (std::string move; moves >> move;)
    {
      CheckTally(set + " " + move,
                 CompareSet(asset, rec, nullptr, identv2::CtxPrune::kGrid, st, move));
    }
    if (const auto needles = fs::path(dir) / (set + "-needles.npz"); fs::exists(needles))
    {
      CheckNeedles(set, CompareNeedles(needles));  // commit 5: --needles' record of the set
    }
  }
}

namespace
{

// The hand cases' statement: arc_length_of(L) = L (a fillet's radius is L / |Th|); the
// pinned file's answers below were taken with that stub (provider_r16_h, arms_r18, guard X
// 10 um).
identv2::StatementCalls StubCalls()
{
  identv2::StatementCalls c;
  c.arc_length_of = [](double L) { return L; };
  return c;
}

struct ArmClassCase
{
  char kind;
  double Th, L;
  const char *name;
  bool has_arm;
  double arm, tail;  // tail -1: none
  bool inherited, near;
};

}  // namespace

TEST_CASE("IdentificationV2 fcall digest's known answers", "[identificationv2][Serial]")
{
  // The four known answers of test/identificationv2/provider/fcall_digest.py (P3-R21 (2)):
  // a one-value cmp with a factor; a one-value sign (no F, no b); three values with -0.0
  // and a NaN payload, F a vector of ones; the same with F empty (it must differ: P3-R21
  // (3)).
  namespace fc = identv2::fcall;
  CHECK(fc::Mix(0) == 0xE220A8397B1DCDAFULL);  // splitmix64's first output of state 0
  const double nan = std::bit_cast<double>(std::uint64_t{0x7FF8000000000ABCULL});
  using V = std::vector<double>;
  const V ones{1.0, 1.0, 1.0}, g{1e-9, 1e-9, 2e-9}, b{-0.0, 2.0, nan}, d{0.5, 0.0, nan},
      ref{1.0, 2.0, 3.0};
  CHECK(fc::CallDigest(1, V{3.0}, V{2.5e-9}, V{1.0}, V{0.75}, V{1.0}) ==
        0x577F0F6284ED5904ULL);
  CHECK(fc::CallDigest(1, V{}, V{1.25e-12}, V{}, V{0.0}, V{0.0}) == 0xCF4AD81E5B22354DULL);
  CHECK(fc::CallDigest(3, ones, g, b, d, ref) == 0xC90866B760355E68ULL);
  CHECK(fc::CallDigest(3, V{}, g, b, d, ref) == 0x37581201C2BFE4D9ULL);
  // a NaN hashes by its payload and -0.0 apart from 0.0
  const V b2{0.0, 2.0, nan}, d2{0.5, 0.0, std::numeric_limits<double>::quiet_NaN()};
  CHECK(fc::CallDigest(3, ones, g, b2, d, ref) != 0xC90866B760355E68ULL);
  CHECK(fc::CallDigest(3, ones, g, b, d2, ref) != 0xC90866B760355E68ULL);
}

TEST_CASE("IdentificationV2 provider arm class is arm_class's",
          "[identificationv2][Serial]")
{
  // Class centres, the +-5-deg class edges and the 1-deg 'near' bands, an angle beyond
  // every class, concave classes, fillets at a measured radius, 2 % above and below it, a
  // fillet read as a vertex, the U family, a concave fillet (the pinned file's answers).
  const ArmClassCase cases[] = {
      {'V', 0x1.921fb54442d18p+0, 0x0.0p+0, "V90x", true, 0x1.0266666666666p+4,
       0x1.a999999999999p+4, false, false},
      {'V', 0x1.a876cd8f2a161p+0, 0x0.0p+0, "V90x", true, 0x1.0266666666666p+4,
       0x1.a999999999999p+4, false, true},
      {'V', 0x1.acee9f37bebd6p+0, 0x0.0p+0, "V135x", true, 0x1.3f33333333333p+4,
       0x1.d733333333333p+4, true, true},
      {'V', 0x1.7bc89cf95b8d0p+0, 0x0.0p+0, "V90x", true, 0x1.0266666666666p+4,
       0x1.a999999999999p+4, false, true},
      {'V', 0x1.3aff3cecf0131p+1, 0x0.0p+0, "UNMEASURED", false, 0x0.0p+0, -1.0, true,
       true},
      {'V', -0x1.921fb54442d18p+0, 0x0.0p+0, "V90c", true, 0x1.8b33333333333p+3, -1.0,
       false, false},
      {'V', 0x1.0c152382d7365p-1, 0x0.0p+0, "V30x", true, 0x1.1199999999999p+3,
       0x1.a999999999999p+3, false, false},
      {'V', -0x1.0c152382d7365p+1, 0x0.0p+0, "V120c", true, 0x1.8b33333333333p+3, -1.0,
       false, false},
      {'F', 0x1.921fb54442d18p+0, 0x1.7e0485cda5e0ap+2, "F2x", true, 0x1.a999999999999p+3,
       0x1.4e66666666666p+4, false, true},
      {'F', 0x1.921fb54442d18p+0, 0x1.85a873ffd7466p+2, "F2x", true, 0x1.a999999999999p+3,
       0x1.4e66666666666p+4, true, true},
      {'F', 0x1.921fb54442d18p+0, 0x1.7660979b747adp+2, "F1x", true, 0x1.c800000000000p+3,
       0x1.5d99999999999p+4, true, false},
      {'F', 0x1.921fb54442d18p+0, 0x1.ca6bd3c393da5p-1, "V90x", true, 0x1.0266666666666p+4,
       0x1.a999999999999p+4, false, false},
      {'F', 0x1.4f1a6c638d03fp+1, 0x1.3e591a2b5f908p+3, "U2x", true, 0x1.4e66666666666p+3,
       0x1.c800000000000p+3, false, true},
      {'F', -0x1.921fb54442d18p+0, 0x1.7e0485cda5e0ap+2, "V90c", true, 0x1.8b33333333333p+3,
       -1.0, false, false},
  };
  const identv2::Guard guard(10.0);
  const auto &table = identv2::StatementArmTable();
  for (const auto &c : cases)
  {
    const identv2::ArmSub sb{10.0, 10.0, c.kind, c.Th, c.L, std::nullopt};
    const auto r = identv2::ArmClassOf(guard, sb, true, table, StubCalls());
    INFO(c.kind << " " << identv2::Degrees(c.Th) << " deg, L " << c.L);
    CHECK(r.name == c.name);
    CHECK(r.arm.has_value() == c.has_arm);
    CHECK(r.arm.value_or(0.0) == c.arm);
    CHECK(r.tail.value_or(-1.0) == c.tail);
    CHECK(r.inherited == c.inherited);
    CHECK(r.near == c.near);
  }
}

TEST_CASE("IdentificationV2 provider member arms are member_arms'",
          "[identificationv2][Serial]")
{
  // A V90x vertex, an F2x fillet, an UNMEASURED vertex, a window class, a compound of two
  // vertices, an inherited class (the pinned file's answers, ell = 2 R).
  struct Case
  {
    std::vector<identv2::ArmSub> gr;
    double mL, mR, tL, tR;
    const char *cls;
    bool unmeas, near;
    int open_tail;  // -1: absent from the record
  };
  const Case cases[] = {{{{10, 10, 'V', 0x1.921fb54442d18p+0, 0.0, {}}},
                         0x1.0266666666666p+4,
                         0x1.0266666666666p+4,
                         0x1.a999999999999p+4,
                         0x1.a999999999999p+4,
                         "V90x",
                         false,
                         false,
                         0},
                        {{{9, 11, 'F', 0x1.921fb54442d18p+0, 0x1.7e0485cda5e0ap+2, {}}},
                         0x1.a999999999999p+3,
                         0x1.a999999999999p+3,
                         0x1.4e66666666666p+4,
                         0x1.4e66666666666p+4,
                         "F2x",
                         false,
                         true,
                         0},
                        {{{10, 10, 'V', 0x1.4f1a6c638d03fp+1, 0.0, {}}},
                         0x1.3f33333333333p+4,
                         0x1.3f33333333333p+4,
                         0x1.e666666666666p+4,
                         0x1.e666666666666p+4,
                         "UNMEASURED",
                         true,
                         false,
                         -1},
                        {{{10, 10, 'V', -0x1.becde5da115a9p+1, 0.0, {}}},
                         0x1.e666666666666p+1,
                         0x1.e666666666666p+1,
                         0x1.e666666666666p+4,
                         0x1.e666666666666p+4,
                         "WINDOW-CLASS",
                         false,
                         false,
                         1},
                        {{{10, 10, 'V', 0x1.921fb54442d18p+0, 0.0, {}},
                          {12, 12, 'V', 0x1.921fb54442d18p-1, 0.0, {}}},
                         0x1.0266666666666p+4,
                         0x1.c4cccccccccccp+3,
                         0x1.a999999999999p+4,
                         0x1.8999999999999p+4,
                         "COMPOUND",
                         false,
                         false,
                         0},
                        {{{10, 10, 'V', 0x1.657184ae74487p-3, 0.0, {}}},
                         0x1.1199999999999p+3,
                         0x1.1199999999999p+3,
                         0x1.a999999999999p+3,
                         0x1.a999999999999p+3,
                         "V30x+",
                         false,
                         false,
                         0}};
  const identv2::Guard guard(10.0);
  const double ell = 2.0 * identv2::kRStatementUm;
  for (const auto &c : cases)
  {
    double A = c.gr.front().a, B = c.gr.front().b;
    for (const auto &x : c.gr)
    {
      A = std::min(A, x.a), B = std::max(B, x.b);
    }
    const auto r = identv2::MemberArms(guard, c.gr, true, ell, A, B,
                                       identv2::StatementArmTable(), StubCalls());
    INFO(c.cls);
    CHECK(r.mL == c.mL);
    CHECK(r.mR == c.mR);
    CHECK(r.tL == c.tL);
    CHECK(r.tR == c.tR);
    CHECK(r.cls.value_or("") == c.cls);
    CHECK(r.unmeas == c.unmeas);
    CHECK(r.near == c.near);
    CHECK((r.open_tail ? int(*r.open_tail) : -1) == c.open_tail);
  }
  // no vertex or fillet sub-cluster: ell at both ends, no class, no open_tail
  const auto none = identv2::MemberArms(guard, {}, true, ell, 0.0, 1.0,
                                        identv2::StatementArmTable(), StubCalls());
  CHECK((none.mL == ell && none.tR == ell && !none.cls && !none.open_tail));
}

TEST_CASE("IdentificationV2 provider split is _split's", "[identificationv2][Serial]")
{
  // No overlap, an overlap cut in proportion, open ends, an arm clipped at the stretch's
  // end, an open end facing an arm beyond it, and arms that meet within the guard (eL > eR
  // read as equal: kept apart by 1e-13): the pinned file's answers.
  const identv2::Guard guard(10.0);
  using O = std::optional<double>;
  const std::array<double, 2> want[] = {{2, 9},   {5, 5}, {0, 10},
                                        {10, 10}, {0, 0}, {2, 0x1.ffffffffffe40p+0}};
  const std::array<double, 2> got[] = {
      identv2::Split(guard, 0, 10, O(-1.0), 3, O(12.0), 3),
      identv2::Split(guard, 0, 10, O(0.0), 6, O(10.0), 6),
      identv2::Split(guard, 0, 10, {}, 0, {}, 0),
      identv2::Split(guard, 0, 10, O(-1.0), 20, {}, 0),
      identv2::Split(guard, 0, 10, {}, 0, O(11.0), 30),
      identv2::Split(guard, 0, 10, O(0.0), 2, O(10.0), 8.0 + 1e-13)};
  for (std::size_t k = 0; k < 6; k++)
  {
    INFO(k);
    CHECK(got[k] == want[k]);
  }
}

TEST_CASE("IdentificationV2 provider inside is _inside's", "[identificationv2][Serial]")
{
  // A loop's half-open pieces with one tolerance (a point on a shared boundary in exactly
  // one piece; a point a rounding below 0 not a period away), an open chain's last piece
  // closed at T or not, a whole-loop piece (the pinned file's answers).
  const identv2::Guard guard(10.0);
  const std::vector<double> q = {4.999999999999, 5.0, 5.000000000001, 9.9999999999999,
                                 10.0,           0.0, 1e-13};
  struct Case
  {
    double a, b;
    bool closed, last;
    std::vector<std::uint8_t> want;
  };
  const Case cases[] = {{5, 10, true, true, {1, 1, 1, 0, 0, 0, 0}},
                        {0, 5, true, true, {0, 0, 0, 1, 1, 1, 1}},
                        {5, 10, false, true, {1, 1, 1, 1, 1, 0, 0}},
                        {5, 10, false, false, {1, 1, 1, 0, 0, 0, 0}},
                        {0, 10, true, true, {1, 1, 1, 1, 1, 1, 1}}};
  for (const auto &c : cases)
  {
    INFO(c.a << " " << c.b << " closed " << c.closed << " last " << c.last);
    CHECK(identv2::Inside(guard, q, c.a, c.b, 10.0, c.closed, c.last) == c.want);
  }
}

TEST_CASE("IdentificationV2 provider map holds a loop model", "[identificationv2][Serial]")
{
  // A loop of 20 um holding one member [9, 11] (a V90x vertex at 10): its arms (16.15 um)
  // meet across the loop, cut in proportion at 20 [PRh:686-687]: a loop model, the arm
  // pieces (11, 20) and (20, 29), one provider edge at 20; read on the loop re-based at the
  // first piece (every point's provider the member, its corner 10; the owned extent prov
  // 2).
  identv2::ChainReading rd;
  rd.atoms.T = 20.0, rd.atoms.closed = true;
  rd.atoms.P = {0, 0, 5, 0, 5, 5, 0, 5}, rd.atoms.s = {0, 5, 10, 15};
  identv2::Member m;
  m.a = 9.0, m.b = 11.0;
  m.subs.push_back(identv2::SubCluster{10.0, 10.0, 'V', 90.0});
  rd.clusters = {m};
  auto calls = StubCalls();
  calls.section_stretches =
      [](const identv2::Guard &, std::span<const std::array<double, 2>>, double, bool)
  { return std::vector<std::array<double, 2>>{{11.0, 29.0}}; };
  calls.read = [](const identv2::Guard &, const identv2::ChainReading &,
                  std::span<const double>) { return identv2::PointReading{}; };
  const identv2::Guard guard(10.0);
  const auto pm = identv2::BuildProviderMap(guard, rd, identv2::StatementArmTable(), calls);
  CHECK(pm.loop_model);
  REQUIRE(pm.pieces.size() == 3);
  CHECK((pm.pieces[0].a == 9.0 && pm.pieces[0].b == 11.0 && pm.pieces[0].prov == 2));
  CHECK((pm.pieces[1].a == 11.0 && pm.pieces[1].b == 20.0 && pm.pieces[1].prov == 1));
  CHECK((pm.pieces[2].a == 20.0 && pm.pieces[2].b == 29.0 && pm.pieces[2].prov == 1));
  const double e = identv2::kProviderEdgeR * identv2::kRStatementUm;
  CHECK(pm.pb == std::vector<std::array<double, 2>>{{20.0 - e, 20.0 + e}});
  const std::vector<double> q = {0.0, 10.0, 15.0,
                                 19.7};  // 0 is 20 on the loop: in the band
  const auto o = identv2::ReadProvider(guard, rd, pm, q, calls);
  CHECK(o.prov == std::vector<std::int8_t>{1, 2, 1, 1});
  CHECK(o.prov_c == std::vector<double>{10.0, 10.0, 10.0, 10.0});
  CHECK(o.prov_hits == std::vector<int>{1, 1, 1, 1});
  CHECK(o.prov_band == std::vector<std::uint8_t>{1, 0, 0, 1});
}

TEST_CASE("IdentificationV2 provider map holds a chain's free sources for that chain only",
          "[identificationv2][Serial]")
{
  // Package S-B: MapStretches holds a chain's free sources from its first stretch that
  // reads them. The loop of the case above with a free S-CONC source at 15 (C = c_hi,
  // outside the member [9, 11]) has appear bands, the same loop without it none; each
  // mapped again after the other gives its own first map (no held value crosses chains).
  // A third loop holds the S-VTX source alone (a band point at 15; MINORS-OWED 140): its
  // bands, mapped after the S-CONC loop, reach both stretches (a reader of the held
  // sources that drops their S-VTX half fails here).
  const auto loop = [](int source)  // 0 none, 1 the S-CONC source, 2 the S-VTX source
  {
    identv2::ChainReading rd;
    rd.atoms.T = 20.0, rd.atoms.closed = true;
    rd.atoms.P = {0, 0, 5, 0, 5, 5, 0, 5}, rd.atoms.s = {0, 5, 10, 15};
    if (source == 1)
    {
      rd.atoms.st = {15.0}, rd.atoms.C = {rd.p.c_hi};
    }
    if (source == 2)
    {
      rd.atoms.vband_pts = {15.0};
    }
    identv2::Member m;
    m.a = 9.0, m.b = 11.0;
    m.subs.push_back(identv2::SubCluster{10.0, 10.0, 'V', 90.0});
    rd.clusters = {m};
    return rd;
  };
  auto calls = StubCalls();
  // Two stretches, each within reach of the source: the held value's second reader runs
  // with it (MINOR-2 of S-B's review).
  calls.section_stretches =
      [](const identv2::Guard &, std::span<const std::array<double, 2>>, double, bool)
  { return std::vector<std::array<double, 2>>{{11.0, 14.0}, {16.0, 19.0}}; };
  calls.read = [](const identv2::Guard &, const identv2::ChainReading &,
                  std::span<const double>) { return identv2::PointReading{}; };
  const identv2::Guard guard(10.0);
  const auto map = [&](const identv2::ChainReading &rd)
  { return identv2::BuildProviderMap(guard, rd, identv2::StatementArmTable(), calls); };
  const auto appear = [](const identv2::ProviderMap &pm)
  { return std::count(pm.pb_src.begin(), pm.pb_src.end(), "appear"); };
  // The appear bands inside a stretch [lo, hi].
  const auto appear_in = [](const identv2::ProviderMap &pm, double lo, double hi)
  {
    std::size_t n = 0;
    for (std::size_t k = 0; k < pm.pb.size(); k++)
    {
      n += pm.pb_src[k] == "appear" && pm.pb[k][0] >= lo && pm.pb[k][1] <= hi;
    }
    return n;
  };
  const auto with = loop(1), without = loop(0), vtx = loop(2);
  CHECK(identv2::FreeSourcesOf(guard, with).conc == std::vector<double>{15.0});
  CHECK(identv2::FreeSourcesOf(guard, without).conc.empty());
  CHECK(identv2::FreeSourcesOf(guard, vtx).conc.empty());
  CHECK(identv2::FreeSourcesOf(guard, vtx).vtx == std::vector<double>{15.0});
  const auto a1 = map(without), b1 = map(with), a2 = map(without), b2 = map(with);
  const auto c1 = map(vtx);
  CHECK(appear(a1) == 0);
  CHECK(appear(b1) > 0);
  CHECK(appear_in(b1, 11.0, 14.0) > 0);
  CHECK(appear_in(b1, 16.0, 19.0) > 0);
  CHECK(appear_in(b1, 11.0, 14.0) + appear_in(b1, 16.0, 19.0) == std::size_t(appear(b1)));
  CHECK((a2.pb == a1.pb && a2.pb_src == a1.pb_src));
  CHECK((b2.pb == b1.pb && b2.pb_src == b1.pb_src));
  CHECK(appear_in(c1, 11.0, 14.0) > 0);
  CHECK(appear_in(c1, 16.0, 19.0) > 0);
}

namespace
{

// An open chain along x of length T holding V30x vertices at the given positions (members
// of no extent), the stretches between them handed in as section_stretches answers them.
identv2::ChainReading VertexChain(double T, std::vector<double> at)
{
  identv2::ChainReading rd;
  rd.atoms.T = T, rd.atoms.P = {0, 0, T, 0}, rd.atoms.s = {0, T};
  for (double x : at)
  {
    identv2::Member m;
    m.a = m.b = x;
    m.subs.push_back(identv2::SubCluster{x, x, 'V', 30.0});
    rd.clusters.push_back(m);
  }
  return rd;
}

}  // namespace

TEST_CASE("IdentificationV2 provider edges are listed in the file's order",
          "[identificationv2][Serial]")
{
  // Two V30x vertices at 12.75 and 32.75 um: the stretch between them ends its arms at p1 =
  // 21.3 and p2 = 24.2, banded in value order (round 19i form (b), R19I-R2 (b): p1 first;
  // round 19h's set order listed p2 first). The statement reads no seam bit on it (commit
  // 3's risks read 9 points a member: none at risk, no band beyond the four edges).
  const auto rd = VertexChain(46.0, {12.75, 32.75});
  auto calls = StubCalls();
  calls.read =
      [](const identv2::Guard &, const identv2::ChainReading &, std::span<const double> q)
  {
    identv2::PointReading o;
    o.mask.assign(q.size(), 0);
    return o;
  };
  calls.section_stretches =
      [](const identv2::Guard &, std::span<const std::array<double, 2>>, double, bool)
  {
    return std::vector<std::array<double, 2>>{{0.0, 12.75}, {12.75, 32.75}, {32.75, 46.0}};
  };
  const identv2::Guard guard(46.0);
  const auto pm = identv2::BuildProviderMap(guard, rd, identv2::StatementArmTable(), calls);
  const double e = identv2::kProviderEdgeR * identv2::kRStatementUm;
  const double p1 = 0x1.54cccccccccccp+4, p2 = 0x1.8333333333334p+4;
  REQUIRE(pm.pb.size() == 4);
  CHECK(pm.pb[1] == std::array<double, 2>{p1 - e, p1 + e});
  CHECK(pm.pb[2] == std::array<double, 2>{p2 - e, p2 + e});
}

TEST_CASE("IdentificationV2 provider corner ties follow the file's keys",
          "[identificationv2][Serial]")
{
  // A 20-um loop with one member [9, 13] of two fillet sub-clusters at 10 and 12 (the same
  // turning, L 1 and 2 R): the point at 1 lies 9 um from both the shorter way round; the
  // tie is decided by the larger |theta| (equal), then the LARGER L [PRh:802]: the corner
  // at 12.
  identv2::ChainReading rd;
  rd.atoms.T = 20.0, rd.atoms.closed = true;
  rd.atoms.P = {0, 0, 5, 0, 5, 5, 0, 5}, rd.atoms.s = {0, 5, 10, 15};
  identv2::Member m;
  m.a = 9.0, m.b = 13.0;
  m.subs = {identv2::SubCluster{10.0, 10.0, 'F', 45.0, 1.0},
            identv2::SubCluster{12.0, 12.0, 'F', 45.0, 2.0}};
  rd.clusters = {m};
  auto calls = StubCalls();
  calls.section_stretches =
      [](const identv2::Guard &, std::span<const std::array<double, 2>>, double, bool)
  { return std::vector<std::array<double, 2>>{{13.0, 29.0}}; };
  calls.read = [](const identv2::Guard &, const identv2::ChainReading &,
                  std::span<const double>) { return identv2::PointReading{}; };
  const identv2::Guard guard(10.0);
  const auto pm = identv2::BuildProviderMap(guard, rd, identv2::StatementArmTable(), calls);
  const std::vector<double> q = {1.0};
  const auto o = identv2::ReadProvider(guard, rd, pm, q, calls);
  CHECK(o.prov == std::vector<std::int8_t>{1});
  CHECK(o.prov_c == std::vector<double>{12.0});
}

TEST_CASE("IdentificationV2 provider arm class raises its guard by F_theta",
          "[identificationv2][Serial]")
{
  // A vertex 1e-5 deg beyond V90x's edge (95 deg): V135x by the 19g guard, V90x when its
  // F_theta (1e5 rad per um) raises the guard of prov:157:11 over it (the pinned file's
  // answers).
  const identv2::Guard guard(40.0);
  const auto &table = identv2::StatementArmTable();
  const identv2::ArmSub plain{10.0, 10.0, 'V', 0x1.a876d07cc7112p+0, 0.0, std::nullopt};
  identv2::ArmSub raised = plain;
  raised.F_Th = 1e5;
  CHECK(identv2::ArmClassOf(guard, plain, true, table, StubCalls()).name == "V135x");
  CHECK(identv2::ArmClassOf(guard, raised, true, table, StubCalls()).name == "V90x");
}

TEST_CASE(
    "IdentificationV2 provider class edges and variants raise their guards by F_theta",
    "[identificationv2][Serial]")
{
  // The pinned file's answers (lane tool bin/c3/fform_answers.py, X = 40 um): a concave
  // vertex 1e-5 deg beyond 95 + 2 deg is near the 95-deg edge only when F_theta (1e5)
  // raises prov:182:65; two fillets turning 100 + 5e-6 deg with the bar take the U-turn arm
  // (10.45 um) only when F_s (the summed factors, R19H.A-2) does not raise prov:456:53.
  const identv2::Guard guard(40.0);
  const auto &table = identv2::StatementArmTable();
  for (const std::optional<double> F :
       {std::optional<double>(), std::optional<double>(1e5)})
  {
    const identv2::SubCluster v{0.0, 0.0, 'V', -97.00001, 0.0, 0, 0, 0, false, false, 1, F};
    CHECK(identv2::ClassEdgesNear(guard, v, true, table) ==
          (F ? std::vector<double>{95.0} : std::vector<double>{}));
    identv2::ChainReading rd;
    identv2::Member cl;
    for (int j = 0; j < 2; j++)
    {
      cl.subs.push_back(
          {10.0 + 2 * j, 10.5 + 2 * j, 'F', 49.0000025, 1.0, 0, 0, 0, false, false, 1, F});
    }
    const auto var =
        identv2::MemberArmVariants(guard, cl, rd, table, StubCalls(), {"decomp"});
    std::vector<double> want = {0x1.e666666666666p+1, 0x1.c8p+3, 0x1.3f33333333333p+4};
    want.insert(want.begin() + 1, F ? 0 : 1, 0x1.4e66666666666p+3);
    CHECK((var.nom.mL == 0x1.c8p+3 && var.nom.mR == 0x1.c8p+3));
    CHECK((var.L == want && var.R == want));
  }
}

TEST_CASE("IdentificationV2 provider free sources raise their guards by F_C and FPhiV",
          "[identificationv2][Serial]")
{
  // The pinned file's answers (bin/c3/fform_answers.py, X = 40 um): a station 1e-7 deg
  // below c_hi (1 - band) is an S-CONC source, and a node group from 1e-6 deg below
  // phi_corner (1 - band) to 1e-6 deg above phi_corner (1 + band) an S-VTX source
  // (prov:561:44, and 563:15 by the factor at its maximum), only when their factors (1e5)
  // raise the guards.
  const identv2::Guard guard(40.0);
  for (const bool F : {false, true})
  {
    identv2::ChainReading rd;
    auto &at = rd.atoms;
    at.T = 40.0, at.closed = false, at.st = {0.0, 10.0, 20.0},
    at.C = {0.5, 1.05 - 1e-7, 0.5};
    at.PhiV = {identv2::Radians(30.0 - 1e-6), identv2::Radians(50.0 + 1e-6)};
    at.gV = {5.0, 30.0};
    at.F_C = F ? std::vector<double>(3, 1e5) : std::vector<double>{};
    at.FPhiV = F ? std::vector<double>(2, 1e5) : std::vector<double>{};
    const auto fs = identv2::FreeSourcesOf(guard, rd);
    CHECK(fs.conc == (F ? std::vector<double>{10.0} : std::vector<double>{}));
    CHECK(fs.vtx == (F ? std::vector<double>{5.0, 30.0} : std::vector<double>{}));
  }
}

TEST_CASE("IdentificationV2 provider envelope takes the longest variant arm",
          "[identificationv2][Serial]")
{
  // A member of two V30 sub-clusters (22.5, 23.5 um) of a 46-um chain, S-CONC near it: risk
  // 'decomp'; its arms the envelope's (a V60x vertex of the summed turning + the bar: 13.3
  // um at both ends, not V30x's 8.55), the variant bands beside the edges (the pinned
  // file's answers, bin/c3/fform_answers.py; the statement's read gives no seam bit).
  identv2::ChainReading rd;
  rd.atoms.T = 46.0, rd.atoms.P = {0, 0, 46.0, 0}, rd.atoms.s = {0, 46.0};
  identv2::Member m;
  m.a = 22.5, m.b = 23.5, m.near = {"S-CONC"};
  m.subs = {identv2::SubCluster{22.5, 22.5, 'V', 30.0},
            identv2::SubCluster{23.5, 23.5, 'V', 30.0}};
  rd.clusters = {m};
  auto calls = StubCalls();
  calls.read =
      [](const identv2::Guard &, const identv2::ChainReading &, std::span<const double> q)
  {
    identv2::PointReading o;
    o.mask.assign(q.size(), 0);
    return o;
  };
  calls.section_stretches =
      [](const identv2::Guard &, std::span<const std::array<double, 2>>, double, bool)
  { return std::vector<std::array<double, 2>>{{0.0, 22.5}, {23.5, 46.0}}; };
  const identv2::Guard guard(46.0);
  const auto pm = identv2::BuildProviderMap(guard, rd, identv2::StatementArmTable(), calls);
  REQUIRE(pm.arms.size() == 1);
  CHECK(pm.risks.at(0) == std::set<std::string>{"decomp"});
  CHECK((pm.arms[0].envelope && pm.arms[0].mL == 0x1.a999999999999p+3 &&
         pm.arms[0].mR == 0x1.a999999999999p+3));
  const std::vector<std::array<double, 2>> pb = {
      {0x1.1733333333334p+3, 0x1.359999999999ap+3},
      {0x1.3b33333333335p+2, 0x1.68p+4},
      {0x1.2299999999999p+5, 0x1.2a33333333333p+5},
      {0x1.78p+4, 0x1.4899999999999p+5}};
  CHECK(pm.pb == pb);
  CHECK(pm.pb_src == std::vector<std::string>{"edge", "var:decomp", "edge", "var:decomp"});
  REQUIRE(pm.pieces.size() == 5);
  CHECK((pm.pieces[2].a == 0x1.2666666666667p+3 && pm.pieces[2].b == 0x1.68p+4 &&
         pm.pieces[2].prov == 1 && pm.pieces[3].b == 0x1.2666666666666p+5));
}

namespace
{

// The statement's read with no seam bit (the hand cases' chains are built, not read).
identv2::PointReading NoSeamRead(const identv2::Guard &, const identv2::ChainReading &,
                                 std::span<const double> q)
{
  identv2::PointReading o;
  o.mask.assign(q.size(), 0);
  return o;
}

identv2::Member V30Member(double a, double b, std::vector<std::string> near, bool mnear)
{
  identv2::Member m;
  m.a = a, m.b = b, m.near = std::move(near), m.mnear = mnear;
  m.subs = {identv2::SubCluster{a, b, 'V', 30.0}};
  return m;
}

}  // namespace

TEST_CASE("IdentificationV2 provider risks read a fold within ell_C",
          "[identificationv2][Serial]")
{
  // An S-FOLD 0.75 ell_C before a member's start: 'decomp' and 'fold' (prov:510-511; the
  // pinned file's answer, bin/c3/fform_answers.py).
  identv2::ChainReading rd;
  rd.atoms.T = 46.0, rd.atoms.s = {0.0, 46.0}, rd.atoms.folds = {0x1.1266666666666p+4};
  auto calls = StubCalls();
  calls.read = NoSeamRead;
  const identv2::Guard guard(40.0);
  const auto m = V30Member(20.0, 21.0, {}, false);
  const auto rk = identv2::MemberRisks(guard, rd, m, identv2::StatementArmTable(), calls);
  CHECK(rk == std::set<std::string>{"decomp", "fold"});
}

TEST_CASE("IdentificationV2 provider merge pair across a loop's seam",
          "[identificationv2][Serial]")
{
  // Members at 1.0-1.5 and 44.0-44.5 um of a 46-um loop, S-MERGE near both: the pair (1, 0)
  // across the seam (its gap 2.5 um in g_merge's band) unites them with the second shifted
  // by T: the envelope keeps V30x's 8.55 um (unshifted, 51.55 um), the stretch between them
  // is banded whole (the pinned file's answers, bin/c3/fform_answers.py).
  identv2::ChainReading rd;
  rd.atoms.T = 46.0, rd.atoms.closed = true, rd.atoms.P = {0, 0, 46.0, 0};
  rd.atoms.s = {0, 46.0};
  rd.clusters = {V30Member(1.0, 1.5, {"S-MERGE"}, true),
                 V30Member(44.0, 44.5, {"S-MERGE"}, true)};
  auto calls = StubCalls();
  calls.read = NoSeamRead;
  calls.section_stretches =
      [](const identv2::Guard &, std::span<const std::array<double, 2>>, double, bool)
  { return std::vector<std::array<double, 2>>{{1.5, 44.0}, {44.5, 47.0}}; };
  const identv2::Guard guard(46.0);
  const auto pm = identv2::BuildProviderMap(guard, rd, identv2::StatementArmTable(), calls);
  REQUIRE(pm.arms.size() == 2);
  for (std::size_t k = 0; k < 2; k++)
  {
    CHECK(pm.risks[k] == std::set<std::string>{"merge"});
    CHECK((pm.arms[k].envelope && pm.arms[k].mL == 0x1.1199999999999p+3 &&
           pm.arms[k].mR == 0x1.1199999999999p+3));
  }
  CHECK(pm.pb_src == std::vector<std::string>{"edge", "edge", "edge", "merge-stretch"});
  CHECK(pm.pb.back() == std::array<double, 2>{44.5, 47.0});
}

TEST_CASE("IdentificationV2 provider mesh-dependent flag is mesh_dependent's",
          "[identificationv2][Serial]")
{
  // the lane's bin/c5/offset_answers.py, cases MD-A..I (arc_length_of(L) = L, guard X 40
  // um): a fillet of radius 1.7 / 1.8 R turning 100 deg (r_max 1.75 R there), two vertices
  // of 50 deg 1 um apart (the chorded radius), two of opposite signs, one vertex, a fillet
  // 1e-5 deg below the grid with F_theta 1e5 (inside the raised guard) and with none, and
  // the table's r10 single form (the table without its 'scope_limit_r16'): REFUSED BY NAME
  // where it is reached (R19I-R31 Q5, list item 28; the prov:208 half of the twin of
  // test_provider_r16_i.py's test_item_28s_two_branches_are_refused_by_name: its cases
  // MD-G, MD-J..L of round 19h moved by that ruling), the sign's one call made first
  const auto calls = StubCalls();
  const auto fil = [](double deg, double r, std::optional<double> F = std::nullopt)
  {
    identv2::SubCluster sb;
    sb.a = sb.b = sb.cen = 10.0, sb.kind = 'F', sb.theta = deg;
    sb.L = r * identv2::Radians(deg), sb.F_theta = F;
    return sb;
  };
  const auto vtx = [](double deg, double at)
  {
    identv2::SubCluster sb;
    sb.a = sb.b = sb.cen = at, sb.kind = 'V', sb.theta = deg;
    return sb;
  };
  auto j = nlohmann::ordered_json::parse(identv2::EmbeddedArmTableText());
  j.erase("scope_limit_r16");
  const auto r10 = identv2::ParseArmTable(j.dump());
  using Counts = std::map<std::string, std::array<long, 3>>;
  const Counts one = {{"prov:195:35", {1, 1, 0}}};
  Counts grid = one, two = one, raised = one, below = one;
  for (const char *s : {"prov:204:26", "prov:204:26b", "prov:206:24", "prov:207:20"})
  {
    grid[s] = {1, 1, 0};
  }
  two = grid, two["prov:195:35"] = {2, 2, 0}, raised = grid;
  raised["prov:204:26"] = {1, 1, 1}, raised["prov:206:24"] = {1, 1, 1};
  below["prov:204:26"] = {1, 1, 0};
  auto at_bound = grid;  // MD-I: 1e-6 R beyond r_max, inside the guard raised by F_rad
  at_bound["prov:207:20"] = {1, 1, 1};
  const auto &r16 = identv2::StatementArmTable();
  struct Case
  {
    const char *name;
    std::vector<identv2::SubCluster> subs;
    bool want;
    Counts sites;
  };
  const std::vector<Case> cases = {
      {"MD-A", {fil(100.0, 1.7)}, true, grid},
      {"MD-B", {fil(100.0, 1.8)}, false, grid},
      {"MD-C", {vtx(50.0, 10.0), vtx(50.0, 11.0)}, true, two},
      {"MD-D", {vtx(60.0, 10.0), vtx(-60.0, 11.0)}, false, {{"prov:195:35", {2, 2, 0}}}},
      {"MD-E", {vtx(100.0, 10.0)}, false, one},
      {"MD-F F=1e5", {fil(95.0 - 1e-5, 1.0, 1e5)}, true, raised},
      {"MD-F F=None", {fil(95.0 - 1e-5, 1.0)}, false, below},
      {"MD-H", {fil(132.0, 1.3)}, true, grid},  // within the larger neighbour's bound
      {"MD-I F=1e5", {fil(100.0, 1.75 + 1e-6, 1e5)}, true, at_bound},
      {"MD-I F=None", {fil(100.0, 1.75 + 1e-6)}, false, grid}};
  for (const auto &c : cases)
  {
    INFO(c.name);
    SiteCounts sink;
    const identv2::Guard guard(40.0, &sink);
    identv2::Member cl;
    cl.subs = c.subs;
    CHECK(identv2::MeshDependent(guard, cl, r16, calls) == c.want);
    CHECK(sink.counts == c.sites);
  }
  for (const double r : {0.9, 1.0, 0.975 + 1e-6})
  {
    INFO("r10 form, r " << r);
    SiteCounts sink;
    const identv2::Guard guard(40.0, &sink);
    identv2::Member cl;
    cl.subs = {fil(100.0, r, 1e5)};
    CHECK_THROWS_MATCHES(
        identv2::MeshDependent(guard, cl, r10, calls), identv2::TableUnsupported,
        Catch::Matchers::Message("identification v2: TABLE-UNSUPPORTED: a scope limit "
                                 "without its angle field 'deg' (r_max(theta)): the single "
                                 "form prov:208 is not of the pinned statement"));
    CHECK(sink.counts == one);
  }
  identv2::Member mixed;  // opposite signs: no scope test is reached, nothing refused
  mixed.subs = {vtx(60.0, 10.0), vtx(-60.0, 11.0)};
  CHECK_FALSE(identv2::MeshDependent(identv2::Guard(40.0), mixed, r10, calls));
}

TEST_CASE("IdentificationV2 provider needles are needles'; a needle stops by name",
          "[identificationv2][Serial]")
{
  // bin/c5/offset_answers.py, cases NE-1..7 (guard X 40 um): a spur A-B-A (chords
  // opposite), A and C within 1e-3 um (chords 0.046 deg from opposite), a nanometre fold (a
  // chord of 5 nm: not read), a loop turning back at its node 0, the turn exactly 180 -
  // 0.01 deg, two chains (the second's node 2); the threshold -cos(0.01 deg) is numpy's
  // value
  CHECK(-std::cos(identv2::Radians(identv2::kNeedleDeg)) == -0x1.ffffff7d2af5fp-1);
  const double c = 0x1.ffffff7d2af5fp-1, s = 0x1.6e05a676cada7p-13;  // numpy's cos, sin
  using Chains = std::vector<identv2::StatementChain>;
  using Counts = std::map<std::string, std::array<long, 3>>;
  using Needle = std::vector<std::array<std::size_t, 2>>;
  const auto n = [](long a, long b, long d)
  {
    Counts k = {
        {"prov:896:15", {a, a, 0}}, {"prov:898:19", {b, b, 0}}, {"prov:899:23", {d, d, 0}}};
    std::erase_if(k, [](const auto &e) { return e.second[0] == 0; });
    return k;
  };
  const std::vector<std::tuple<const char *, Chains, Needle, Counts>> cases = {
      {"NE-1", {{{0, 0, 10, 0, 5, 0}, false}}, {{0, 1}}, n(1, 1, 0)},
      {"NE-2", {{{0, 0, 1, 0, 0.0005, 0.0008}, false}}, {{0, 1}}, n(1, 1, 1)},
      {"NE-3", {{{0, 0, 0.005, 0, 0, 0}, false}}, {}, n(1, 0, 0)},
      {"NE-4", {{{0, 0, 10, 0, 10, 10, 5, 10, 5, 0}, true}}, {{0, 0}}, n(5, 5, 4)},
      {"NE-5", {{{0, 0, 1, 0, 1 - c, s}, false}}, {{0, 1}}, n(1, 1, 0)},
      {"NE-6",
       {{{0, 0, 10, 0, 10, 10}, false}, {{0, 0, 4, 0, 8, 0, 2, 0}, false}},
       {{1, 2}},
       n(3, 3, 2)},
      // NE-7: chords of 11 nm turning 180 - 0.0109 deg: back only inside the guard raised
      // by F = 1 / nu + 1 / nv (the flip), A and C then not read
      {"NE-7",
       {{{0, 0, 0x1.6872b020c49bap-7, 0, 0x1.b5b9504000000p-33, 0x1.18dee5f4d80fap-19},
         false}},
       {{0, 1}},
       {{"prov:896:15", {1, 1, 0}}, {"prov:898:19", {1, 1, 1}}}}};
  for (const auto &[name, chains, want, sites] : cases)
  {
    INFO(name);
    SiteCounts sink;
    const identv2::Guard guard(40.0, &sink);
    const auto got = identv2::Needles(guard, chains);
    CHECK(got == want);
    CHECK(sink.counts == sites);
  }
  const Needle one = {{1, 2}};
  CHECK(identv2::NeedleStopText(one) == "IDENTIFICATION v2 REFUSED (R15.M-8, ruling R19): "
                                        "input rejected: a chain turns back on "
                                        "itself (A-B-A) at (chain, node) [(1, 2)]");
}

namespace
{

// The answers of the status hand case by the point's place: round 19h's labels
// (bin/c6/status_answers.py) with each member's FORM A status (provider_r16_i.py
// member_status on the product's table arms_r18.json, guard X 40 um: the lane's
// bin/bins_r18.py; moved by R19I-R36 (4), R37: no rounded angle, the letter the member's).
void StatusAnswers(const std::vector<double> &q, const identv2::PointStatus &st)
{
  struct Want
  {
    const char *label;
    char letter;
    const char *word;
  };
  for (std::size_t i = 0; i < q.size(); i++)
  {
    const double x = q[i];
    const Want w = x <= 10               ? Want{"ARM|EXACT|V90x|b", 'b', "PROVEN"}
                   : x < 20              ? Want{"ARM|INHERITED|V90x|d", 'd', "UNPROVEN"}
                   : x < 25              ? Want{"TURN|EXACT|V120c|d", 'd', "UNPROVEN"}
                   : x < 30              ? Want{"OTHER", 'd', "UNPROVEN"}
                   : x < 40              ? Want{"ARM|COMPOUND|V30c+V30x|b", 'b', "PROVEN"}
                   : x < 50              ? Want{"ARM|INHERITED|~V135x|c", 'c', "BRACKETED"}
                   : x > 59              ? Want{"WINDOW", 'f', "window"}
                   : (x >= 52 && x < 54) ? Want{"FACE|", 'b', "PROVEN"}
                   : (x >= 55 && x < 56) ? Want{"FLAG-CTX", 'e', "flag"}
                   : (x >= 57 && x < 58) ? Want{"OWN-TAIL", 'e', "flag"}
                                         : Want{"PLAIN", 'a', "plain"};
    INFO("q " << x);
    const int l = st.label[i];
    CHECK(st.labels[l] == w.label);
    CHECK(st.letter[l] == w.letter);
    CHECK(st.status[l] == w.word);
  }
}

}  // namespace

TEST_CASE("IdentificationV2 provider status is status14's over shares_r15's labels",
          "[identificationv2][Serial]")
{
  // One open chain of 60 um (metal left) and a hand-made map: arm pieces of an exact V90x,
  // an inherited V90x+ at 90 deg (outside the bracket's open (60, 90)), a compound
  // V30c+V30x (proven) and an inherited fillet F1x+ turning 120 deg (an F bracket holds any
  // angle), a TURN member's owned piece of the provisional V120c read code 1 then 0, a
  // section with the facing model, a flag of each kind and a window point; the point 10.0
  // on two arm pieces (the first labels it). The answers: the lane's
  // bin/c6/status_answers.py (record_statement_calls.py's status functions over
  // provider_r16_h's _inside).
  identv2::ChainReading rd;
  rd.atoms.T = 60.0, rd.atoms.P = {0, 0, 60, 0}, rd.atoms.s = {0, 60};
  auto member = [](std::vector<std::pair<double, double>> subs, char kind = 'V')
  {
    identv2::Member m;
    for (const auto &[a, theta] : subs)
    {
      identv2::SubCluster sb;
      sb.a = sb.b = sb.cen = a, sb.kind = kind, sb.theta = theta, sb.L = 1.0;
      m.subs.push_back(sb);
    }
    return m;
  };
  rd.clusters = {member({{5.0, 90.0}}), member({{15.0, 90.0}}), member({{25.0, -120.0}}),
                 member({{36.0, 30.0}, {34.0, -30.0}}), member({{45.0, 120.0}}, 'F')};
  identv2::ProviderMap pm;
  pm.members = {0, 1, 2, 3, 4}, pm.unrolled = rd.clusters;
  for (const char *c : {"V90x", "V90x+", "V120c", "COMPOUND", "F1x+"})
  {
    pm.arms.push_back(identv2::ArmRecord{});
    pm.arms.back().cls = c;
  }
  pm.pieces = {{0, 10, 1, 0},  {10, 20, 1, 1}, {20, 30, 2, 2},
               {30, 40, 1, 3}, {40, 50, 1, 4}, {50, 60, 0, -1}};
  std::vector<double> q = {10.0};
  for (int i = 0; i < 60; i++)
  {
    q.push_back(i + 0.5);
  }
  std::sort(q.begin(), q.end());
  identv2::ProviderReading o;
  for (double x : q)
  {
    o.statement.code.push_back(x >= 20 && x < 25 ? 1 : (x > 59 ? 2 : 0));
    o.prov.push_back(x < 20 ? 1 : x < 30 ? 2 : x < 50 ? 1 : (x >= 52 && x < 54 ? 3 : 0));
    o.tail12.push_back(x >= 57 && x < 58), o.ctx12.push_back(x >= 55 && x < 56);
  }
  SiteCounts sink;
  const identv2::Guard guard(40.0, &sink);
  const auto st = identv2::StatusOf(guard, rd, pm, q, o, identv2::StatementArmTable(),
                                    RealStatementCalls());
  StatusAnswers(q, st);
  for (const char *site : {"prov:749:12", "prov:749:32", "prov:749:58"})
  {
    CHECK(sink.counts.at(site) == std::array<long, 3>{5, 305, 0});
  }
  CHECK(sink.counts.at("prov:st:1")[0] == 1);  // sort_by records a list of two or more
}

namespace
{

// suite_read's provider reading of one polyline (P2's statement, the shipped table, P2's
// own calls): the chain's reading, its map, and read() at q.
struct PolyProvider
{
  identv2::ChainReading reading;
  identv2::ProviderMap map;
  double X;  // the guard's scale: the largest |coordinate|
};
PolyProvider ProvidePoly(const std::vector<double> &P, bool closed, bool metal_left = true)
{
  auto readings = identv2::Classify({{{P, closed, metal_left}}, {}, 0.0});
  PolyProvider out{std::move(readings.front()), {}, 0.0};
  for (const double x : P)
  {
    out.X = std::max(out.X, std::abs(x));
  }
  out.map = identv2::BuildProviderMap(identv2::Guard(out.X), out.reading,
                                      identv2::StatementArmTable(), RealStatementCalls());
  return out;
}
identv2::ProviderReading ReadPoly(const PolyProvider &pp, std::span<const double> q)
{
  return identv2::ReadProvider(identv2::Guard(pp.X), pp.reading, pp.map, q,
                               RealStatementCalls());
}

}  // namespace

TEST_CASE("IdentificationV2 provider a loop's map reads alike from every start",
          "[identificationv2][Serial]")
{
  // Proof case 14, test_provider_r16_i.py test_wm_a_loops_map_reads_alike_from_every_start
  // (WM, R19I-R8: a loop's members unrolled in their circular order): a 14 x 7 R rounded
  // rectangle (fillets 1.2 R in 6 chords) at the chip offset, read at q = 0.037 R + 0.1 R k
  // and re-started at four nodes: prov equal off the bands of both readings; arms read.
  namespace pl = identv2::polylines;
  const double R = identv2::kRStatementUm;
  const auto Q = pl::Moved(pl::Rrect(14 * R, 7 * R, 1.2 * R, 6), pl::kOffX, pl::kOffY);
  const auto [s, T] = pl::Cum(Q, true);
  std::vector<double> q;
  const auto nq = static_cast<std::size_t>(std::ceil((T - 1e-9 - 0.037 * R) / (0.1 * R)));
  for (std::size_t i = 0; i < nq; i++)
  {
    q.push_back(0.037 * R + static_cast<double>(i) * (0.1 * R));
  }
  const auto o0 = ReadPoly(ProvidePoly(Q, true), q);
  CHECK(std::count(o0.prov.begin(), o0.prov.end(), 1) > 0);
  const std::size_t n = Q.size() / 2;
  for (const std::size_t k : {std::size_t(5), n / 4, n / 2 + 3, n - 4})
  {
    INFO("re-started at node " << k);
    std::vector<double> Qk(Q.begin() + 2 * k, Q.end());
    Qk.insert(Qk.end(), Q.begin(), Q.begin() + 2 * k);  // np.roll(Q, -k, 0)
    std::vector<double> qk(q);
    std::transform(q.begin(), q.end(), qk.begin(),
                   [&](double x) { return identv2::NumpyMod(x - s[k], T); });
    const auto o = ReadPoly(ProvidePoly(Qk, true), qk);
    std::size_t differ = 0;
    for (std::size_t i = 0; i < q.size(); i++)
    {
      differ += (!o0.prov_band[i] && !o.prov_band[i] && o0.prov[i] != o.prov[i]) ? 1 : 0;
    }
    CHECK(differ == 0);
  }
}

TEST_CASE("IdentificationV2 provider one stated side at an exact piece boundary",
          "[identificationv2][Serial]")
{
  // Proof case 15, test_provider_r16_i.py
  // test_sd_one_stated_side_at_an_exact_piece_boundary (SD, R19I-R25): a 90-deg vertex
  // between two 20-R arms at the chip offset, read exactly at its pieces' inner boundaries,
  // as drawn and reversed (metal on the other side): one prov.
  namespace pl = identv2::polylines;
  const double R = identv2::kRStatementUm, t = 90.0 * (std::numbers::pi / 180.0);
  const auto Q = pl::Moved(
      pl::Poly({{-20 * R, 0.0}, {0.0, 0.0}, {20 * R * std::cos(t), 20 * R * std::sin(t)}},
               false),
      pl::kOffX, pl::kOffY);
  const double T = pl::Cum(Q, false).second;
  const auto r = ProvidePoly(Q, false);
  std::set<double> st;
  for (const auto &pc : r.map.pieces)
  {
    st.insert(pc.a), st.insert(pc.b);
  }
  std::vector<double> edges, back;
  for (const double x : st)
  {
    if (0.0 < x && x < T)
    {
      edges.push_back(x), back.push_back(T - x);
    }
  }
  REQUIRE(edges.size() >= 2);
  std::vector<double> Qr(Q.size());
  for (std::size_t i = 0; i < Q.size(); i += 2)  // Q[::-1]
  {
    Qr[i] = Q[Q.size() - 2 - i], Qr[i + 1] = Q[Q.size() - 1 - i];
  }
  const auto a = ReadPoly(r, edges).prov;
  const auto b = ReadPoly(ProvidePoly(Qr, false, false), back).prov;
  CHECK(a == b);
}

namespace
{

// The calls of round 19i's two coded sites as the guard records them: per call |a - t| and
// the factor F handed (NaN: none).
class CodedSites : public identv2::GuardSink
{
public:
  void OnCall(const identv2::GuardCall &call) override
  {
    const std::string site(call.site.Info().call);
    if (site == "prov:273:37" || site == "prov:489:19b")
    {
      for (std::size_t i = 0; i < call.d.size(); i++)
      {
        calls[site].push_back({call.d[i], call.F.empty() ? std::nan("") : call.F[i]});
      }
    }
  }
  void OnHalfTurn(const identv2::HalfTurnCall &) override {}
  std::map<std::string, std::vector<std::pair<double, double>>> calls;
};

// The provider's classify of one open chain as far as the two coded sites (ctx_corners,
// then the map): their calls.
std::map<std::string, std::vector<std::pair<double, double>>>
CodedCalls(const std::vector<double> &P)
{
  double X = 0.0;
  for (const double x : P)
  {
    X = std::max(X, std::abs(x));
  }
  const auto rd = identv2::Classify({{{P, false, true}}, {}, 0.0}).front();
  CodedSites sink;
  const identv2::Guard guard(X, &sink);
  const auto calls = RealStatementCalls();
  identv2::CtxCorners(guard, rd, {}, calls);
  identv2::BuildProviderMap(guard, rd, identv2::StatementArmTable(), calls);
  return sink.calls;
}

// rvp_grad's bend() [test_classify_r10a_i.py _focus208]: an arm of L R along +x, a left
// fillet of radius r R turning phi (deg) in n chords (y stretched by ex, chord angles
// graded by gr), an arm of L R; one open chain at (35, 22) um.
std::vector<double> Bend(double phi, double r, int n, double ex, double gr, double L)
{
  const double R = identv2::kRStatementUm, ph = phi * (std::numbers::pi / 180.0),
               rr = r * R;
  std::vector<double> w(n), c = {0.0};
  for (int k = 0; k < n; k++)
  {
    w[k] = std::pow(gr, static_cast<double>(k));
    c.push_back(c.back() + w[k]);  // np.cumsum
  }
  double sw = 0.0;  // np.sum: numpy's pairwise sum (n <= 8: one block of eight)
  if (n == 8)
  {
    sw = ((w[0] + w[1]) + (w[2] + w[3])) + ((w[4] + w[5]) + (w[6] + w[7]));
  }
  else
  {
    for (const double x : w)
    {
      sw += x;
    }
  }
  std::vector<double> P;
  const auto line = [&](double x0, double y0, double ux, double uy, int from)
  {
    for (int i = from; i < 4; i++)  // np.linspace(0, L R, 4)
    {
      const double l = i == 3 ? L * R : i * (L * R / 3.0);
      P.insert(P.end(), {x0 + l * ux + 35.0, y0 + l * uy + 22.0});
    }
  };
  for (int i = 0; i < 4; i++)  // np.linspace(-L R, 0, 4), y = 0
  {
    P.insert(P.end(), {(i == 3 ? 0.0 : i * (L * R / 3.0) + -L * R) + 35.0, 0.0 + 22.0});
  }
  const double t0 = -std::numbers::pi / 2 + ph * c[0] / sw;
  const double fx0 = rr * std::cos(t0), fy0 = rr + ex * rr * std::sin(t0);
  double fx = 0.0, fy = 0.0;
  for (int k = 1; k <= n; k++)
  {
    const double t = -std::numbers::pi / 2 + ph * c[k] / sw;
    fx = rr * std::cos(t) - fx0, fy = (rr + ex * rr * std::sin(t)) - fy0;
    P.insert(P.end(), {fx + 35.0, fy + 22.0});
  }
  line(fx, fy, std::cos(ph), std::sin(ph), 1);
  return P;
}

}  // namespace

TEST_CASE("IdentificationV2 provider the coded factors on the focus 208 fillet",
          "[identificationv2][Serial]")
{
  // Proof case 12 (test_classify_r10a_i.py test_the_coded_factors_on_the_focus_208_fillet_
  // cover_the_direct_move; R19I-R40 (1), the delta's two shapes; ERRATA-19I E8): (a) the
  // factors the coded sites hand, to relative 1e-6; (b) every node moved at once by gL / 4
  // along its own gradient (central differences, d = gL / 32), both signs: |dq| <= gL / 4 F
  // (q = |a - t| as the guard records it: no call here lies within the moves of 0).
  struct Shape
  {
    const char *name;
    std::vector<double> P;
    std::map<std::string, std::vector<double>> F;
  };
  const std::vector<Shape> shapes = {
      {"focus 208",
       Bend(97.9916780709637, 6.098274752517286, 8, 1.99000417014062, 1.487355954743983,
            13.99422257738088),
       {{"prov:489:19b", {98.41557959564516, 7.41342059169179}},
        {"prov:273:37", {55.36539532305625}}}},
      {"hairpin",
       Bend(178.7, 0.674, 4, 1.0, 1.0, 10.0),
       {{"prov:273:37", {25.363092171274513}}}}};
  for (const auto &sh : shapes)
  {
    INFO(sh.name << ", " << sh.P.size() / 2 << " nodes");
    const auto base = CodedCalls(sh.P);
    double X = 0.0;
    for (const double x : sh.P)
    {
      X = std::max(X, std::abs(x));
    }
    const double gL = identv2::Guard(X).gL(), d = gL / 32;
    for (const auto &[site, Fh] : sh.F)
    {
      INFO(site);
      REQUIRE(base.count(site) == 1);
      const auto &q0 = base.at(site);
      REQUIRE(q0.size() == Fh.size());
      std::vector<std::vector<double>> grad(q0.size(), std::vector<double>(sh.P.size()));
      for (std::size_t c = 0; c < q0.size(); c++)
      {
        CHECK(std::abs(q0[c].second - Fh[c]) <= 1e-6 * std::abs(Fh[c]));
        CHECK(q0[c].first > gL);
      }
      for (std::size_t j = 0; j < sh.P.size(); j++)
      {
        auto Pp = sh.P, Pm = sh.P;
        Pp[j] += d, Pm[j] -= d;
        const auto qp = CodedCalls(Pp).at(site), qm = CodedCalls(Pm).at(site);
        for (std::size_t c = 0; c < q0.size(); c++)
        {
          grad[c][j] = (qp.at(c).first - qm.at(c).first) / (2 * d);
        }
      }
      for (std::size_t c = 0; c < q0.size(); c++)
      {
        for (const double sg : {1.0, -1.0})
        {
          auto P1 = sh.P;
          for (std::size_t i = 0; i < P1.size();
               i += 2)  // each node along its own gradient
          {
            const double gx = grad[c][i], gy = grad[c][i + 1],
                         nn = std::sqrt(gx * gx + gy * gy);
            P1[i] += sg * gL / 4 * (gx / (nn > 0 ? nn : 1.0));
            P1[i + 1] += sg * gL / 4 * (gy / (nn > 0 ? nn : 1.0));
          }
          const double ratio = std::abs(CodedCalls(P1).at(site).at(c).first - q0[c].first) /
                               (gL / 4 * q0[c].second);
          INFO("call " << c << ", sign " << sg << ": measured / derived " << ratio);
          CHECK(ratio <= 1.0);
        }
      }
    }
  }
}

namespace
{

// test_provider_r16_i.py _status: member_status (and the 'class' risk) of the member that
// holds the corner (a vertex / fillet sub-cluster within 2 deg of th; the largest such).
std::pair<std::string, bool> CornerStatus(const std::vector<double> &P, bool closed,
                                          bool ml, double th)
{
  const auto pp = ProvidePoly(P, closed, ml);
  std::size_t best = 0;
  std::pair<std::string, bool> out;
  for (std::size_t k = 0; k < pp.map.unrolled.size(); k++)
  {
    std::size_t n = 0;
    bool near = false;
    for (const auto &sb : pp.map.unrolled[k].subs)
    {
      const bool vf = sb.kind == 'V' || sb.kind == 'F';
      n += vf ? 1 : 0, near = near || (vf && std::abs(std::abs(sb.theta) - th) < 2.0);
    }
    if (near && (best == 0 || n > best))
    {
      const auto st = identv2::MemberStatus(
          identv2::Guard(pp.X), pp.map.unrolled[k], pp.map.arms[k], pp.reading.metal_left,
          identv2::StatementArmTable(), RealStatementCalls());
      best = n,
      out = {st.kind + "|" + st.x + "|" + st.letter, pp.map.risks[k].count("class") > 0};
    }
  }
  return out;
}

// test_provider_r16_i.py _builds: a lone vertex or a jog (+theta, then -theta 3 R on) with
// 0.5-R chords at the chip offset, built four ways: exact, every coordinate to 10 digits,
// reversed (metal on the other side), and closed into a loop restarted a third along.
std::map<std::string, std::pair<std::string, bool>> CornerBuilds(bool jog, double th,
                                                                 bool cvx)
{
  namespace pl = identv2::polylines;
  const double R = identv2::kRStatementUm, sgn = cvx ? 1.0 : -1.0;
  const double t = th * (std::numbers::pi / 180.0) * sgn;
  std::vector<pl::Corner> pts = {{-15 * R, 0.0}, {0.0, 0.0}};
  pts.push_back(jog ? pl::Corner{3 * R * std::cos(t), 3 * R * std::sin(t)}
                    : pl::Corner{15 * R * std::cos(t), 15 * R * std::sin(t)});
  if (jog)
  {
    pts.push_back({3 * R * std::cos(t) + 15 * R, 3 * R * std::sin(t)});
  }
  const auto P0 = pl::Moved(pl::Poly(pts, false), pl::kOffX, pl::kOffY);
  auto loop = pts;
  loop.push_back({pts.back()[0] + 0.0, pts.back()[1] + -40 * R * sgn});
  loop.push_back({pts.front()[0] + 0.0, pts.front()[1] + -40 * R * sgn});
  const auto Lp = pl::Moved(pl::Poly(loop, true), pl::kOffX, pl::kOffY);
  auto P10 = P0, Pr = P0, Ls = Lp;
  for (double &v : P10)
  {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.10g", v);
    v = std::strtod(buf, nullptr);
  }
  for (std::size_t i = 0; i < P0.size(); i += 2)  // P0[::-1]
  {
    Pr[i] = P0[P0.size() - 2 - i], Pr[i + 1] = P0[P0.size() - 1 - i];
  }
  const std::size_t n = Lp.size() / 2, k = n / 3;  // np.roll(Lp, -(len(Lp) // 3), 0)
  for (std::size_t i = 0; i < n; i++)
  {
    Ls[2 * i] = Lp[2 * ((i + k) % n)], Ls[2 * i + 1] = Lp[2 * ((i + k) % n) + 1];
  }
  return {{"exact", CornerStatus(P0, false, true, th)},
          {"digits10", CornerStatus(P10, false, true, th)},
          {"reversed", CornerStatus(Pr, false, false, th)},
          {"restarted", CornerStatus(Ls, true, true, th)}};
}

}  // namespace

TEST_CASE("IdentificationV2 provider the former ties read alike in three builds",
          "[identificationv2][Serial]")
{
  // Proof case 16, test_provider_r16_i.py
  // test_bins_the_former_ties_read_alike_in_all_three_ builds (FORM A; R19I-R37 (2) as
  // amended by R19I-R38): at the former ties of the 15-deg bin and the whole-degree
  // bracket, every build reads one status; the answers are provider_r16_i.py's on the
  // product's table (the lane's bin/bins_r18.py).
  struct Case
  {
    bool jog;
    double th;
    bool cvx;
    const char *want;
  };
  const std::vector<Case> cases = {{false, 22.5, true, "INHERITED|~V30x|c"},
                                   {false, 37.5, true, "INHERITED|~V45x|d"},
                                   {false, 67.5, true, "INHERITED|~V90x|c"},
                                   {false, 67.5, false, "EXACT|V67c|b"},
                                   {false, 29.5, true, "EXACT|V30x|b"},
                                   {false, 30.5, false, "EXACT|V30c|b"},
                                   {false, 44.5, true, "EXACT|V45x|b"},
                                   {true, 22.5, true, "COMPOUND|~V30c+~V30x|d"},
                                   {true, 37.5, true, "COMPOUND|~V45c+~V45x|d"},
                                   {true, 67.5, true, "COMPOUND|V67c+~V90x|d"},
                                   {true, 67.5, false, "COMPOUND|V67c+~V90x|d"},
                                   {true, 29.5, true, "COMPOUND|V30c+V30x|b"},
                                   {true, 30.5, false, "COMPOUND|V30c+V30x|b"},
                                   {true, 44.5, true, "COMPOUND|V45c+V45x|d"},
                                   {true, 30.0, true, "COMPOUND|V30c+V30x|b"}};
  for (const auto &c : cases)
  {
    INFO((c.jog ? "jog " : "lone ") << c.th << (c.cvx ? " convex" : " concave"));
    for (const auto &[build, got] : CornerBuilds(c.jog, c.th, c.cvx))
    {
      INFO(build);
      CHECK(got.first == c.want);
      CHECK_FALSE(got.second);
    }
  }
}

TEST_CASE("IdentificationV2 provider a class edge is decided by the guard",
          "[identificationv2][Serial]")
{
  // Proof case 17, test_provider_r16_i.py test_bins_a_class_edge_is_decided_by_the_guard_
  // and_banded_at_10_digits (R19I-R38): at 25 / 35 deg convex and 62.5 deg concave the
  // exact, reversed and restarted builds read one status (the guard's fixed side); the
  // 10-digit build may read the other class (the named limit L-10D) but its member is
  // inside the provider's class band (risk 'class'). Answers: bin/bins_r18.py on the
  // product's table.
  struct Case
  {
    bool jog;
    double th;
    bool cvx;
    const char *exact, *digits10;
  };
  const std::vector<Case> cases = {
      {false, 25.0, true, "EXACT|V30x|b", "INHERITED|~V30x|c"},
      {false, 35.0, true, "EXACT|V30x|b", "INHERITED|~V45x|d"},
      {false, 62.5, false, "EXACT|V67c|b", "EXACT|V67c|b"},
      {true, 25.0, true, "COMPOUND|V30c+V30x|b", "COMPOUND|~V30c+~V30x|d"},
      {true, 35.0, true, "COMPOUND|V30c+V30x|b", "COMPOUND|V30c+~V45x|d"},
      {true, 62.5, false, "COMPOUND|V60x+V67c|d", "COMPOUND|V60x+V67c|d"}};
  for (const auto &c : cases)
  {
    INFO((c.jog ? "jog " : "lone ") << c.th << (c.cvx ? " convex" : " concave"));
    const auto got = CornerBuilds(c.jog, c.th, c.cvx);
    for (const char *build : {"exact", "reversed", "restarted"})
    {
      INFO(build);
      CHECK(got.at(build).first == c.exact);
      CHECK(got.at(build).second);
    }
    CHECK(got.at("digits10").first == c.digits10);
    CHECK(got.at("digits10").second);
  }
}

TEST_CASE("IdentificationV2 provider an asymmetric compound has one order",
          "[identificationv2][Serial]")
{
  // Proof case 18, test_provider_r16_i.py test_bins_an_asymmetric_compound_has_one_order_
  // under_reversal: +30 deg, then -45 deg 3 R on: as drawn and reversed one COMPOUND shape,
  // the smaller of its two readings, of two different tokens.
  namespace pl = identv2::polylines;
  const double R = identv2::kRStatementUm, t1 = 30.0 * (std::numbers::pi / 180.0),
               t2 = -45.0 * (std::numbers::pi / 180.0);
  const pl::Corner d = {3 * R * std::cos(t1), 3 * R * std::sin(t1)};
  const auto P0 = pl::Moved(
      pl::Poly({{-15 * R, 0.0},
                {0.0, 0.0},
                d,
                {d[0] + 15 * R * std::cos(t1 + t2), d[1] + 15 * R * std::sin(t1 + t2)}},
               false),
      pl::kOffX, pl::kOffY);
  std::vector<double> Pr(P0.size());
  for (std::size_t i = 0; i < P0.size(); i += 2)
  {
    Pr[i] = P0[P0.size() - 2 - i], Pr[i + 1] = P0[P0.size() - 1 - i];
  }
  const auto a = CornerStatus(P0, false, true, 30.0).first;
  const auto b = CornerStatus(Pr, false, false, 30.0).first;
  CHECK(a == b);
  REQUIRE(a.starts_with("COMPOUND|"));
  const std::string x = a.substr(9, a.rfind('|') - 9);
  const auto plus = x.find('+');
  REQUIRE(plus != std::string::npos);
  CHECK(x.substr(0, plus) != x.substr(plus + 1));
}

TEST_CASE("IdentificationV2 provider a tie of centre distances keeps the later piece",
          "[identificationv2][Serial]")
{
  // SD (R19I-R25, site prov:773:SDc strict; MINORS-OWED 107): a U of two 90-deg vertices
  // 10 R apart between 20-R arms at the chip offset: the two members' arm pieces meet
  // halfway, equally far (5 R) from both members' centres, so the earlier piece is not
  // taken there: the boundary point reads the later piece's provider, the points 0.5 um to
  // either side their own pieces'.
  namespace pl = identv2::polylines;
  const double R = identv2::kRStatementUm, x0 = pl::kOffX, y0 = pl::kOffY;
  const std::vector<double> Q = {x0,          y0 - 20 * R, x0,          y0,
                                 x0 + 10 * R, y0,          x0 + 10 * R, y0 - 20 * R};
  const auto r = ProvidePoly(Q, false);
  std::optional<double> x;
  for (const auto &p0 : r.map.pieces)
  {
    for (const auto &p1 : r.map.pieces)
    {
      if (p0.prov == 1 && p1.prov == 1 && p0.member != p1.member && p0.b == p1.a)
      {
        x = p1.a;
      }
    }
  }
  REQUIRE(x);
  const auto o = ReadPoly(r, std::vector<double>{*x - 0.5, *x, *x + 0.5});
  CHECK(o.prov == std::vector<std::int8_t>{1, 1, 1});
  CHECK(o.prov_c[1] == o.prov_c[2]);
  CHECK(o.prov_c[0] != o.prov_c[2]);
}

TEST_CASE("IdentificationV2 provider appear sources whose reaches touch are one run",
          "[identificationv2][Serial]")
{
  // AP (R19I-R22, exact, no grid; MINORS-OWED 107): two free S-CONC sources (stations at
  // c_hi, no member) whose reaches r = ell_C + edge touch exactly, x2 - r = x1 + r, form
  // ONE run: the appear bands are its two banded ends, not four.
  const double R = identv2::kRStatementUm;
  identv2::ChainReading rd;
  auto &at = rd.atoms;
  const double r = rd.p.ell * R + identv2::kProviderEdgeR * R, x1 = 16.0, x2 = (x1 + r) + r;
  REQUIRE(x2 - r == x1 + r);
  at.T = 80.0, at.closed = false, at.st = {x1, x2}, at.C = {rd.p.c_hi, rd.p.c_hi};
  const identv2::Guard guard(80.0);
  REQUIRE(identv2::FreeSourcesOf(guard, rd).conc == std::vector<double>{x1, x2});
  std::optional<identv2::FreeSources> held;
  const auto bands =
      identv2::AppearBands(guard, rd, 0.0, at.T, identv2::StatementArmTable(), held);
  REQUIRE(bands.size() == 2);
  CHECK(bands[0][1] == x1 - r);
  CHECK(bands[1][0] == x2 + r);
}

TEST_CASE(
    "IdentificationV2 provider map reads its members with the chain's bands made once",
    "[identificationv2][Serial]")
{
  // Speed-up S-C, plan step 3: RisksAndVariants reads every member of a chain with the
  // chain-level bands made once (ProviderStageCalls binds ReadBandsOf and ReadWithBands);
  // with those two cleared every read goes through Read. On stage B's fixture's 52 chains
  // the two maps are the same: the members' risks, the bands and their sources, the
  // unmeasured intervals, the mesh-dependent flags (the doubles byte for byte).
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  auto in = identv2::io::StageAFromColumns(
      identv2::io::ReadColumns(dir / "stageb-fixture-a.npz"));
  const auto with = identv2::ProviderStageCalls();
  auto without = with;
  without.read_bands = nullptr, without.read_with_bands = nullptr;
  const auto bytes = [](const std::vector<std::array<double, 2>> &a,
                        const std::vector<std::array<double, 2>> &b)
  {
    return a.size() == b.size() &&
           (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(a[0])) == 0);
  };
  std::size_t chains = 0, same = 0, members = 0;
  for (auto &c : in)
  {
    const identv2::Guard guard(c.X);
    const auto res = identv2::StageB(guard, std::move(c.atoms), c.others, c.metal_left);
    const auto a =
        identv2::BuildProviderMap(guard, res, identv2::StatementArmTable(), with);
    const auto b =
        identv2::BuildProviderMap(guard, res, identv2::StatementArmTable(), without);
    chains++, members += a.risks.size();
    same += a.risks == b.risks && bytes(a.pb, b.pb) && a.pb_src == b.pb_src &&
            bytes(a.unm, b.unm) && a.mesh_dependent == b.mesh_dependent &&
            a.loop_model == b.loop_model && a.pieces.size() == b.pieces.size();
  }
  INFO(chains << " chains, " << members << " members");
  CHECK(chains == 52);
  CHECK(same == chains);
  CHECK(members > 0);
}

TEST_CASE("IdentificationV2 provider inside by the point windows is inside",
          "[identificationv2][Serial]")
{
  // Speed-up S-C, plan step 4 (INDEX-MARGIN): InsideOf == Inside byte for byte, on open and
  // closed chains, last or not, for intervals inside, at 0 and T, across the seam, the
  // whole loop and a hair below it, empty and reversed, under a small and a large guard
  // (X 10 and 1e8: g 1e-11 and 9e-5); the points planted at both ends +- 0, 1e-12, 1e-9,
  // 1e-6, g, the margin m and 2 m (each +- 1 ulp), at 0, T and the seam, and 200 seeded
  // ones; also permuted and every third point.
  std::mt19937_64 rng(1206);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::size_t calls = 0, same = 0;
  for (const double X : {10.0, 1e8})
  {
    const identv2::Guard guard(X);
    const double g = guard.gL();
    for (const double T : {10.0, 1000.0})
    {
      const double ivs[][2] = {{2.0, 5.0},
                               {0.0, 5.0},
                               {5.0, T},
                               {-1.0, 2.0},
                               {0.8 * T, 1.2 * T},
                               {0.0, T},
                               {3.0, 3.0 + T},
                               {3.0, 3.0 + T - 1e-12},
                               {3.0, 3.0 + T - 1e-12 - 0.5 * g},
                               {3.0, 3.0 + T - 4e-6},
                               {4.0, 4.0},
                               {5.0, 4.0},
                               {-15.0, -13.0}};
      for (const auto &iv : ivs)
      {
        const double a = iv[0], b = iv[1], m = identv2::WindowMargin(0.0, g, T, a, b);
        std::vector<double> raw{0.0, T, std::nextafter(T, 0.0), 1e-300, 0.5 * T};
        for (const double e : {a, b})
        {
          for (const double d : {0.0, 1e-12, 1e-9, 1e-6, g, g + 1e-9, m, 2 * m})
          {
            for (const double x : {e - d, e + d})
            {
              raw.insert(raw.end(),
                         {x, std::nextafter(x, -1e300), std::nextafter(x, 1e300)});
            }
          }
        }
        for (int k = 0; k < 200; k++)
        {
          raw.push_back(T * u01(rng));
        }
        for (const bool closed : {false, true})
        {
          std::vector<double> q(raw);
          for (auto &x : q)
          {
            x = closed ? identv2::NumpyMod(x, T) : std::clamp(x, 0.0, T);
          }
          std::vector<double> qp(q), q3;
          std::shuffle(qp.begin(), qp.end(), rng);
          for (std::size_t i = 0; i < q.size(); i += 3)
          {
            q3.push_back(q[i]);
          }
          for (const bool last : {false, true})
          {
            for (const auto *qq : {&q, &qp, &q3})
            {
              identv2::PointWindows pw(*qq);
              calls++;
              same += identv2::InsideOf(guard, pw, *qq, a, b, T, closed, last) ==
                      identv2::Inside(guard, *qq, a, b, T, closed, last);
            }
          }
        }
      }
    }
  }
  CHECK(calls == 2 * 2 * 13 * 2 * 2 * 3);
  CHECK(same == calls);
}
