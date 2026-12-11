// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_HANDOVER_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_HANDOVER_HPP

#include <array>
#include <cstdint>
#include <exception>
#include <functional>
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <vector>
#include <mpi.h>
#include "models/identificationv2lookup.hpp"
#include "models/identificationv2ownercells.hpp"
#include "utils/configfile.hpp"

namespace palace::identv2
{

class RootSpread;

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
// keyed by (claim kind, stretch).
struct StationRun
{
  std::uint8_t claim_kind = 0;
  std::int32_t stretch = -1;
  double s_lo = 0.0, s_hi = 0.0;
  LookupAnswer answer;
};

// A WEDGE NODE of a tier-3 owner (8.1; P6-R17, R29, R64): a convexly turning kept node (the
// turn's exact sign times the chain's metal side positive) or a chain end, in its span.
struct WedgeNode
{
  std::int32_t chain = -1;
  double s = 0.0;
};

// THE HAND-OVER (7.9, 13.3), the same bytes on every rank: per 3D owner (canonical order)
// its answer (tier 1 SERVED; else its tier-3 answer: `owner_runs`, its stations' runs, CSR
// into `runs`, and its WEDGE nodes, CSR; RAW: TRUNC-COND, SHEET-SIDE, INPUT-REFUSED); per
// stretch its runs; the input records; the counts (8.3: owners and length per family, kind
// and reason, per field kind `run`); the refused pairs, those of them that could change
// which entry serves (P6-R55: the pair's entry matched by no other pair, BUILT and not
// refused, before the first candidate in rank or with none), K-RAISED; the summary line.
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

  // What the readers that run on every rank ask of the hand-over (the cells' classifier,
  // the device pieces): the owners' and the runs' counts and a run's claim kind. Their
  // one way to these three: what a rank other than the root holds of the hand-over is
  // then the hand-over's own business.
  std::size_t OwnerCount() const { return index_only ? index_owners : owners.size(); }
  std::size_t RunCount() const { return index_only ? index_runs : runs.size(); }
  std::uint8_t RunClaimKind(std::size_t r) const
  {
    return index_only ? run_claim_kind[r] : runs[r].claim_kind;
  }

  // THE INDEX FORM (SlimHandOver: what a rank other than the root holds): the owners' and
  // the runs' lists are empty there and these stand for them: the two counts and a claim
  // kind a run. Unused (false, 0, empty) in the whole hand-over.
  bool index_only = false;
  std::size_t index_owners = 0, index_runs = 0;
  std::vector<std::uint8_t> run_claim_kind;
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
// pairs, refused (by answer): the pairs its FindStation tested, and 1 where the answer is
// an input refusal's (its words carry the station's number). distinct, ranks (the spread's,
// on the root): the distinct problems answered and the ranks that answered them.
struct StationAnswers
{
  std::vector<LookupAnswer> answers;
  std::int64_t stop_at = -1, pairs_tested = 0;
  std::exception_ptr stop;
  std::vector<std::int64_t> pairs;
  std::vector<std::uint8_t> refused;
  std::int64_t distinct = 0, ranks = 0;
};
StationAnswers AnswerStations(const LibraryLookup &lookup,
                              std::span<const LookupStation> stations);
// spread (given; the root's session, identificationv2spread.hpp): the owners' reading
// pairs are listed first for every owner (LibraryLookup::Pairs3D) and decided over the
// ranks (Within3DPairsKernel), and each owner's answer is then formed from them in the
// owners' order: every answer is Find3D's own. spread_counts (given): the rows of the
// finder's windows, the pairs admitted from them and decided, the blocks they went in,
// the seconds of the listing and of the decisions.
struct Pairs3DSpread
{
  std::int64_t window_rows = 0, pairs = 0, blocks = 0;
  double list_seconds = 0.0, decide_seconds = 0.0;
};
HandOver LookupRun(LibraryLookup &lookup, StoreRunKind run,
                   const std::vector<LookupOwner3D> &owners, const OwnerSpans &spans,
                   const PlaneMetalFunction &metal, const LookupStations &stations,
                   std::span<const owners::KeptChain> chains, StationAnswers answers,
                   double *find3d_seconds = nullptr, const RootSpread *spread = nullptr,
                   Pairs3DSpread *spread_counts = nullptr);
// The kernel of the spread's kind kWithin3DPairs: one block of owners with the entries
// they are tested against, to a decision a pair (pure).
std::string Within3DPairsKernel(std::string_view block);

// THE SECTION LOOKUP SPREAD OVER THE RANKS (WR-R25 (A)): the root groups its stations by
// what FindStation reads of them (sheet side, sheet, problem: an answer is a function of
// these) and has each DISTINCT problem answered once: in contiguous blocks of at most
// 8,192 in the order of their first stations, a block a rank, on as many ranks as the
// blocks need, taken at an even stride (block 0 on the root); the library's section
// entries (SectionEntries: each one's problem and the rows FindStation reads) are
// broadcast once among those ranks alone; each answers its block by AnswerStations and
// the root gives every station its group's answer in station order (the stations of a
// group whose answer is an input refusal are answered one by one on the root: its words
// carry the station's number).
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

// THE HAND-OVER OFF THE ROOT (the index form): what the readers on every rank ask of it
// and nothing else: the owners' and the runs' counts and a claim kind a run (OwnerCount,
// RunCount, RunClaimKind), owner_runs_off, owner_runs, the wedge nodes, the counts, the
// run kind and the summary; NO owner's answer, NO run (its stretch, ends and answer) and
// no input record: those are read on the root alone (the serving's plan, the cells'
// class table, the run checks). About 10 bytes a run on a rank.
HandOver SlimHandOver(const HandOver &handover);
// The index form's packed bytes (what a rank other than the root receives and what the
// route's handover_bytes counts there): of an index form (SlimHandOver's, or a rank's own).
std::string PackIndexHandOver(const HandOver &index);

// THE BROADCAST (7.9; the hang lesson): the root runs `work` and HandOverStop; the root
// returns the hand-over (unpacked from its packed bytes), every other rank its index form
// (SlimHandOver, packed by the root: one broadcast); a stop (the policies', or the text
// of an exception `work` threw) goes to every rank in that broadcast and every rank
// throws std::runtime_error with the same text. packed: {this rank's packed bytes, the
// packed bytes of the slim form the other ranks hold}. Collective.
HandOver BroadcastHandOver(MPI_Comm comm, const std::function<HandOver()> &work,
                           const HandOverPolicy &policy,
                           std::array<std::size_t, 2> *packed = nullptr);

// THE DUMP's arrays (13.3; P0's npy form; written at the wiring through the checked
// writer): file name -> .npy bytes. HandOverDumpFiles: the owners' tier (1, 3; 0 RAW),
// reason, fallback, sub-causes (the cause and fallback cause's bytes) and candidates
// (entry, i_r, i_m, s_z; CSR) with each candidate's placement (M_p, O_p, z_m, z0) and group
// map, the runs (claim kind, stretch, s_lo, s_hi, reason, candidates), the WEDGE nodes, the
// counts and findings: the same bytes on every rank and at every process count (the mapped
// stretch of 7.8 is the wiring's). ProblemDumpFiles (the root's): the problems'
// canonical bytes, each owner's record as Python's json.dumps writes it (its sha256 is the
// Python reader's, never the product's).
std::map<std::string, std::string> HandOverDumpFiles(const HandOver &handover);
std::map<std::string, std::string>
ProblemDumpFiles(const std::vector<LookupOwner3D> &owners);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_HANDOVER_HPP
