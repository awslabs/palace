// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_HANDOVER_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_HANDOVER_HPP

#include <cstdint>
#include <exception>
#include <functional>
#include <map>
#include <optional>
#include <source_location>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <mpi.h>
#include "models/identificationv2lookup.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2spread.hpp"
#include "utils/configfile.hpp"

namespace palace::identv2
{

//
// Identification v2, package P6, lane P6b, commit b4 (design note 7.9, 8.1, 8.3, 8.4, 12.6,
// 13.3; rulings P6-R11, R17, R22, R29, R33, R55): THE HAND-OVER. The lookup of every owner
// and station of a run on the root, the runs of the sections, the WEDGE nodes of the tier-3
// owners, the policies (UnmatchedPolicy, GeometryFailurePolicy), the records and counts,
// the one summary line; packed as bytes and broadcast once, so that every rank holds the
// same answers or raises the same named stop; and the dump's arrays.
//

// THE POLICIES UNDER v2 (8.4; P6-R11, R55). UnmatchedPolicy ERROR: a named stop after the
// lookup when any owner or station is RAW (a tier-3 owner and its WEDGE nodes never stop).
// GeometryFailurePolicy governs the lookup's INPUT REFUSALS only: RECORD_RAW one record
// each, the owner RAW (INPUT-REFUSED; a refused pair recorded, the owner answered from its
// other pairs), the run goes on; FAIL_CLOSED the same records, then one named stop. Absent:
// RECORD_RAW on a solve, FAIL_CLOSED on the preflight (today's defaults, by main's one
// function ResolveGeometryFailurePolicy).
using ResponseCorrection = config::ElectrostaticSolverData::ResponseCorrectionData;
struct HandOverPolicy
{
  ResponseCorrection::UnmatchedPolicy unmatched = ResponseCorrection::UnmatchedPolicy::WARN;
  ResponseCorrection::GeometryFailurePolicy geometry =
      ResponseCorrection::GeometryFailurePolicy::RECORD_RAW;
};
HandOverPolicy ReadHandOverPolicy(const ResponseCorrection &request, bool preflight);

// One record of an input refusal (P6-R55): the class (InputRefused: an owner's or station's
// problem or a box corner; PairRefused: a reading pair the distance refuses by name), the
// site, the check's words, and the owner (3D) or station it touches.
struct LookupInputRecord
{
  std::string cls, site, words;
  bool station = false;
  std::int64_t owner = -1;
};

// The stations of the run (P3b's StationList rows; planted in the tests): per station its
// claim kind (0 a section home's stretch, 1 a 3D claim's: a tier-3 owner's own stations),
// its stretch (claim kind 0 its SectionHomes id, 1 its ClaimSet id: two id spaces), its
// claim (the ClaimSet id holding its cell), s_lo and s_hi (mesh units, P3b's) and its
// problem; the stations of a stretch are its consecutive cells in s_lo order.
struct LookupStations
{
  std::vector<std::uint8_t> claim_kind;
  std::vector<std::int32_t> stretch, claim;
  std::vector<double> s_lo, s_hi;
  std::vector<LookupStation> problems;
};

// The 3D owners' spans and stretches (P5's OwnerList, same order as the owners): per owner
// its span pieces (chain, xi0, xi1 in P1's kept arclength; flags bit kOwnerWholeLoop) for
// the WEDGE nodes, and the claim-kind-1 stretch ids of its own stations (its tier-3
// answer).
struct OwnerSpans
{
  std::vector<std::int64_t> span_off;
  std::vector<std::int32_t> span_chain;
  std::vector<double> span_xi0, span_xi1;
  std::vector<std::uint8_t> flags;
  std::vector<std::int64_t> stretch_off;
  std::vector<std::int32_t> stretch;
};

// One RUN of a stretch (12.6): the maximal run of its consecutive cells of equal answer,
// keyed by (claim kind, stretch). THE PLACES NOT READ BY STATION (ruling WR-R75, review A's
// major 2): cells whose answers differ in those places alone stay in one run (a split
// would move served numbers); per piece of equal places its start `places_s` (mesh units;
// the first = s_lo, increasing; a piece ends at the next's start or at s_hi) and its
// candidates' places `places` (pieces x candidates, rank order). The answer's candidates
// carry the union of the pieces' places.
struct StationRun
{
  std::uint8_t claim_kind = 0;
  std::int32_t stretch = -1;
  double s_lo = 0.0, s_hi = 0.0;
  LookupAnswer answer;
  std::vector<double> places_s;
  std::vector<std::uint8_t> places;
};

// A WEDGE NODE of a tier-3 owner (8.1; P6-R17, R29, R64): a convexly turning kept node (the
// turn's exact sign times the chain's metal side positive) or a chain end, in its span.
struct WedgeNode
{
  std::int32_t chain = -1;
  double s = 0.0;
};

// THE HAND-OVER (7.9, 13.3), made on the root (every other rank holds its index:
// RouteHandOver below): per 3D owner (canonical order) its answer (tier 1 SERVED; else its
// tier-3 answer: `owner_runs`, its stations' runs, CSR into `runs`, and its WEDGE nodes,
// CSR; RAW: TRUNC-COND, SHEET-SIDE, INPUT-REFUSED); per stretch its runs; the input
// records; the counts (8.3: owners and length per family, kind and reason, per field kind
// `run`); the refused pairs, those of them that could change which entry serves (P6-R55:
// the pair's entry matched by no other pair, BUILT and not refused, before the first
// candidate in rank or with none), K-RAISED; the summary line.
struct HandOver
{
  std::vector<LookupAnswer> owners;
  std::vector<std::int64_t> owner_runs_off, owner_runs, wedge_off;
  std::vector<WedgeNode> wedge;
  std::vector<StationRun> runs;
  std::vector<LookupInputRecord> records;
  LookupCounts counts;
  StoreRunKind run = StoreRunKind::kElectrostatic;
  std::int64_t pairs_refused = 0, pairs_serving = 0, raised = 0;
  std::string summary;
};

// THE ROUTE HAND-OVER: the hand-over as the held route keeps it through the serving. The
// WHOLE form holds the HandOver (the root's after the broadcast; a hand-made one on any
// rank); the INDEX form (every other rank after the broadcast) holds what the every-rank
// readers read: the owners' count, a claim kind a run and the owner-to-run index, the
// root's values. Every member is private. OwnerCount(), RunCount(), RunClaimKind(r),
// OwnerRunsOff() and OwnerRuns() answer on every rank (the whole form from its HandOver);
// Whole() is the one way to a HandOver. Whole() on the index form is a defect: it writes a
// line naming its reader and calls MPI_Abort on the world, so that every rank ends at once
// and no read answers from an empty hand-over. A route hand-over made by default or moved
// from is UNSET: any read of it (each member above and HoldsWhole()) is a defect that ends
// the job the same way; an empty hand-over is written RouteHandOver(HandOver()).
class RouteHandOver
{
public:
  RouteHandOver() = default;  // unset
  explicit RouteHandOver(HandOver whole) : whole_(std::move(whole)) {}
  RouteHandOver(const RouteHandOver &) = default;
  RouteHandOver &operator=(const RouteHandOver &) = default;
  RouteHandOver(RouteHandOver &&other) noexcept;             // leaves `other` unset
  RouteHandOver &operator=(RouteHandOver &&other) noexcept;  // leaves `other` unset
  bool HoldsWhole(std::source_location reader = std::source_location::current()) const
  {
    Held(reader);
    return whole_.has_value();
  }
  std::size_t
  OwnerCount(std::source_location reader = std::source_location::current()) const
  {
    Held(reader);
    return whole_ ? whole_->owners.size() : owner_count_;
  }
  std::size_t RunCount(std::source_location reader = std::source_location::current()) const
  {
    Held(reader);
    return whole_ ? whole_->runs.size() : claim_kind_.size();
  }
  std::uint8_t
  RunClaimKind(std::size_t r,
               std::source_location reader = std::source_location::current()) const
  {
    Held(reader);
    return whole_ ? whole_->runs[r].claim_kind : claim_kind_[r];
  }
  std::span<const std::int64_t>
  OwnerRunsOff(std::source_location reader = std::source_location::current()) const
  {
    Held(reader);
    return whole_ ? std::span<const std::int64_t>(whole_->owner_runs_off)
                  : std::span<const std::int64_t>(owner_runs_off_);
  }
  std::span<const std::int64_t>
  OwnerRuns(std::source_location reader = std::source_location::current()) const
  {
    Held(reader);
    return whole_ ? std::span<const std::int64_t>(whole_->owner_runs)
                  : std::span<const std::int64_t>(owner_runs_);
  }
  const HandOver &
  Whole(std::source_location reader = std::source_location::current()) const;
  HandOver &Whole(std::source_location reader = std::source_location::current());

private:
  friend RouteHandOver UnpackHandOverIndex(std::string_view bytes);
  // A read of the unset form ends the job with the line naming its reader.
  void Held(const std::source_location &reader) const
  {
    if (!whole_ && !index_)
    {
      UnsetRead(reader);
    }
  }
  [[noreturn]] static void UnsetRead(const std::source_location &reader);
  std::optional<HandOver> whole_;  // engaged: the whole form
  bool index_ = false;             // the index form
  std::size_t owner_count_ = 0;
  std::vector<std::uint8_t> claim_kind_;
  std::vector<std::int64_t> owner_runs_off_, owner_runs_;
};

// THE LOOKUP OF THE RUN, on the root (7.2, 7.9): every owner by Find3D and every station
// by FindStation (an input refusal caught and recorded: P6-R55), the runs, the tier-3
// answers (an owner's runs: those of its own claim-kind-1 stretches) and WEDGE nodes
// (`chains`: P1's kept chains, by chain id), the counts and the summary line. A station of
// claim kind 1 enters the records and the counts (and so the stops) only when an owner
// holding its stretch is at tier 3 (ruling P6-R64). Not collective.
HandOver LookupRun(LibraryLookup &lookup, StoreRunKind run,
                   const std::vector<LookupOwner3D> &owners, const OwnerSpans &spans,
                   const PlaneMetalFunction &metal, const LookupStations &stations,
                   std::span<const owners::KeptChain> chains);

// THE STATIONS' ANSWERS (WR-R25 (A)): FindStation for each station in its order, an input
// refusal caught as LookupRun catches it (P6-R55); any other exception ends the answers:
// `stop` holds it and `stop_at` the first station not answered (-1: none). pairs_tested:
// the representatives Within2D tested, summed. The LookupRun below takes them in place of
// its own FindStation calls and throws `stop` after its 3D owners (the order of the stops
// as above); the LookupRun above is it on AnswerStations(lookup, stations.problems).
// find3d_seconds (given): the seconds of the owners' Find3D calls, their candidates'
// contact reads among them, added to it (the wiring's stage line: WR-R41 (3)).
// spread (given: the root's, open): the owners' reading pairs (LibraryLookup::Pairs3D)
// decided over its ranks in rounds of at most kSpreadCallBytes of listed pairs
// (SpreadDecisions3D), each owner's answer then formed from them in the owners' order, an
// owner's exception of Pairs3D raised at its turn: the answers and stops of Find3D; where
// a round's spread failed, its owners are answered by Find3D. With more than one rank the
// owners' finders are read over the ranks first, a batch at a time (ReadFinders3D), and
// each round's pairs formed from them (Pairs3D with finders; a batch not read: Pairs3D);
// finders_read (given): the owners and readings whose finders were read on other ranks,
// added to it.
struct FindersRead3D
{
  std::size_t owners = 0, readings = 0;
};
struct StationAnswers
{
  std::vector<LookupAnswer> answers;
  std::int64_t stop_at = -1, pairs_tested = 0;
  // The section entries' bytes the spread sent to every rank (0: answered on the root).
  std::int64_t library_bytes = 0;
  std::exception_ptr stop;
};
StationAnswers AnswerStations(const LibraryLookup &lookup,
                              std::span<const LookupStation> stations);
HandOver LookupRun(LibraryLookup &lookup, StoreRunKind run,
                   const std::vector<LookupOwner3D> &owners, const OwnerSpans &spans,
                   const PlaneMetalFunction &metal, const LookupStations &stations,
                   std::span<const owners::KeptChain> chains, StationAnswers answers,
                   double *find3d_seconds = nullptr, const RootSpread *spread = nullptr,
                   FindersRead3D *finders_read = nullptr);

// THE SECTION LOOKUP SPREAD OVER THE RANKS (WR-R25 (A)): the root's stations in contiguous
// blocks in their order, one a rank; the library's section entries (SectionEntries: each
// one's problem and the rows FindStation reads) broadcast once from the root; each rank
// answers its block by AnswerStations and the root gathers the answers in station order.
// On the root the result equals AnswerStations(*lookup, *stations) answer for answer (a
// rank's stop: a std::runtime_error of its text); elsewhere it is empty. A lookup with
// declared boxes is answered on the root alone (a station's smp is not sent). `lookup`
// and `stations`: the root's (null elsewhere). `slowest`: the slowest rank's seconds (the
// root's). Collective; every rank's failure reaches the root as a stop.
StationAnswers SpreadStationAnswers(MPI_Comm comm, const LibraryLookup *lookup,
                                    const std::vector<LookupStation> *stations,
                                    double *slowest = nullptr);

// The named stop the policies raise after the lookup (8.4; P6-R55), or empty: UNMATCHED
// (UnmatchedPolicy ERROR and some owner or station RAW, naming the counts), GEOMETRY
// (GeometryFailurePolicy FAIL_CLOSED and some input record, naming them).
std::string HandOverStop(const HandOver &handover, const HandOverPolicy &policy);

// The packed form (7.9): one byte string, little-endian, every field in a fixed order.
std::string PackHandOver(const HandOver &handover);
HandOver UnpackHandOver(std::string_view bytes);

// THE INDEX's packed form, the same bytes on every rank: the owners' count, a claim kind a
// run, owner_runs_off and owner_runs, each a fixed-width little-endian copy of the
// hand-over's own values (no arithmetic). UnpackHandOverIndex: the index form of those
// bytes (std::runtime_error: a truncated pack, or bytes after the index).
std::string PackHandOverIndex(const RouteHandOver &handover);
RouteHandOver UnpackHandOverIndex(std::string_view bytes);

// A run's pieces of places not read (WR-R54, R75): its starts and its pieces x candidates;
// a run made without pieces is one piece of its answer's places. Throws std::logic_error
// where the places are not pieces x candidates.
std::pair<std::vector<double>, std::vector<std::uint8_t>>
RunPlacePieces(const StationRun &run);

// THE BROADCAST (7.9; the hang lesson): the root runs `work` and HandOverStop; the index's
// bytes, or the stop (the policies', or the text of an exception `work` threw), go to every
// rank in one broadcast from the root. The root returns the whole form (UnpackHandOver of
// its own packed bytes), every other rank the index form; or every rank throws
// std::runtime_error with the same text (an index not read on some rank: on every rank).
// Collective.
RouteHandOver BroadcastHandOver(MPI_Comm comm, const std::function<HandOver()> &work,
                                const HandOverPolicy &policy);

// THE DUMP's arrays (13.3; P0's npy form; written at the wiring through the checked
// writer): file name -> .npy bytes. HandOverDumpFiles: the owners' tier (1, 3; 0 RAW),
// reason, fallback, sub-causes (the cause and fallback cause's bytes) and candidates
// (entry, i_r, i_m, s_z; CSR) with each candidate's placement (M_p, O_p, z_m, z0) and group
// map, the runs (claim kind, stretch, s_lo, s_hi, reason, candidates), the WEDGE nodes, the
// counts and findings: the same bytes at every process count, made on the root (the mapped
// stretch of 7.8 is the wiring's). ProblemDumpFiles (the root's): the problems'
// canonical bytes, each owner's record as Python's json.dumps writes it (its sha256 is the
// Python reader's, never the product's).
std::map<std::string, std::string> HandOverDumpFiles(const HandOver &handover);
std::map<std::string, std::string>
ProblemDumpFiles(const std::vector<LookupOwner3D> &owners);

// A 3D problem in the spread's packed form (identificationv2spread.hpp): every member in
// its order, each number's bits kept, so that the problem read back is the same object.
void PackProblem3D(SpreadWriter &w, const Problem3D &p);
Problem3D UnpackProblem3D(SpreadReader &in);

// THE OWNERS' READING PAIRS DECIDED OVER THE RANKS (the root, inside its open spread):
// decisions[o][k] = LibraryLookup::Decide3D of pairs[o][k] for owners[o]'s problem. The
// owners with pairs go in contiguous blocks of about equal pair counts, one a rank, a
// block cut also at call_bytes / ranks of packed bytes; a block holds its owners' problems
// and pairs and, once each, the problems of the entries they meet (no list of the library
// goes to a rank); the blocks go in calls of the spread of at most call_bytes (a larger
// block alone). Throws SpreadFailure where a kernel failed (on any rank) and
// std::runtime_error where a reply does not hold one decision a pair.
std::vector<std::vector<Decision>>
SpreadDecisions3D(const LibraryLookup &lookup, std::span<const LookupOwner3D> owners,
                  const std::vector<std::vector<LibraryLookup::Pair3D>> &pairs,
                  const RootSpread &spread, std::size_t call_bytes = kSpreadCallBytes);

// The kernel of SpreadKind::kWithin3DPairs: one block of SpreadDecisions3D to its pairs'
// decisions in their order (two bytes a pair: within, cause).
std::string Within3DPairsKernel(std::string_view block);

// THE OWNERS' FINDERS READ OVER THE RANKS (LookupRun with a spread of more than one rank;
// the root, inside its open spread). A batch from owner lo: owners listed, each by
// LibraryLookup::Searches3D (its exception kept for the owner), until the searched owners'
// packed problems or their finders (kFinderReplyBytes a reading) reach kSpreadCallBytes;
// one call of the spread (kind kFinders3D: ranks 1 .. P - 1, the root keeps none) returns
// each searched owner's finders, FinderNumbers3D of each reading, by their bits. read:
// false where the call or a reply failed (a kernel on any rank, a reply of another shape,
// a pack): the batch's owners are then searched by Pairs3D on the root.
//
// A reading's finder in a reply, its fixed size: V (kProbeCount + 1 doubles), Psi (8
// kProbeCount + 9 x 17 x 7 doubles: the probes' labels, the wider grid's stretch and
// labels) and Oc (2 kProbeCount bytes), each after its count: 10,450 bytes.
inline constexpr std::size_t kFinderReplyBytes =
    3 * sizeof(std::uint64_t) + (9 * kProbeCount + 1 + 9 * 17 * 7) * sizeof(double) +
    2 * kProbeCount;
struct Finders3D
{
  std::size_t lo = 0, hi = 0;  // owners [lo, hi)
  bool read = false;
  std::vector<std::exception_ptr> stop;   // owner lo + k's exception of Searches3D
  std::vector<std::vector<Finder3D>> of;  // owner lo + k's finders (none: not searched)
  std::size_t owners = 0, readings = 0;   // the searched owners and their readings
  std::size_t item_bytes = 0, reply_bytes = 0;  // their packed problems and finders
};
Finders3D ReadFinders3D(const LibraryLookup &lookup, std::span<const LookupOwner3D> owners,
                        std::size_t lo, const RootSpread &spread);

// Owner o's pairs: by Pairs3D with its finders where `finders` was read and holds o (its
// Searches3D exception raised), else by Pairs3D on the root; its finders freed as taken.
std::vector<LibraryLookup::Pair3D> PairsOf(const LibraryLookup &lookup,
                                           const LookupOwner3D &owner, std::size_t o,
                                           Finders3D &finders);

// The kernel of SpreadKind::kFinders3D: one owner's packed problem (PackProblem3D) to the
// count of its readings and each reading's finder (V, Psi, Oc); a problem that fails its
// check (CheckProblem3D) is refused.
std::string Finders3DKernel(std::string_view item);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_HANDOVER_HPP
