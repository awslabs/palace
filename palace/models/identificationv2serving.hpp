// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_HPP

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include <mpi.h>
#include "models/identificationv2field.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2wiring.hpp"

namespace palace::identv2
{

// THE SERVING OF A VERSION-4 LIBRARY (CONTRACT-WIRING.md; rulings WR-R1,
// WR-R2). These declarations are the interface the Maxwell form reads too (WR-R2 (b)):
// they change only by a ruling.

// THE HELD ROUTE (contract 2): what the seam of a Version-4 run keeps for the serving
// after the solve. On every rank: the store, the kind of run, the hand-over (read through
// its accessors on every rank, its whole by Whole() on the root alone) with its owners'
// OwnerList rows, the index's build names by entry index (LookupCandidate::entry indexes
// them) and the hand-over's serialized size. On the root only (null elsewhere): the
// wiring's root (the handed owners with their problems, spans and owned stretches, the
// handed stations, the kept chains, the sheets) and P4's root input, from which the owner
// cells are cut again after the solve (WR-R2 Q2: the seam's own run stays).
// The store read's checked entries (WiredLookup::checked; on the root, empty elsewhere):
// what the index rows of a rank's builds and the files of the section builds the serving
// reads come from (a route made by hand fills them).
struct ServingRoute
{
  std::filesystem::path store;
  StoreRunKind run = StoreRunKind::kElectrostatic;
  RouteHandOver handover;
  std::vector<std::int64_t> owner_row;
  std::vector<std::string> builds;
  std::size_t handover_bytes = 0;
  std::unique_ptr<WiringRoot> root;
  std::unique_ptr<owners::OwnerCellsRootInput> cells_input;
  CheckedEntries checked;
};

// HOW A PIECE OF THE NEAR-EDGE REGION IS SERVED (contract 3, 4; WR-R2 Q3: the sections on a
// 3D owner's stretch are counted apart by their cause, never with the true section owners).
enum class ServedBy : std::uint8_t
{
  kStoredModel = 0,        // a stored 3D model within t of its built representative
  kSectionOwner = 1,       // a section home (tier 1) served by its station runs
  kSectionNotBuilt = 2,    // a 3D owner whose model is NOT-BUILT: its own station runs
  kSectionDrive = 3,       // a 3D owner's run-time fallback DRIVE: its own station runs
  kSectionSlots = 4,       // ... SLOTS
  kSectionConductors = 5,  // ... CONDUCTORS (at that field part only)
  kRaw = 6,                // raw: its thin energy kept, counted by its word
  kSectionUnanchored = 7,  // a 3D owner no candidate of which anchors a Maxwell field
                           // (NO-SHARED-GROUP, P7-R31; WR-R4): its own station runs
  kSectionMalformed = 8    // a 3D owner whose taken model the product cannot use
                           // (MODEL-MALFORMED, WR-R86): its own station runs
};
inline constexpr std::size_t kServedByCount = 9;
static_assert(static_cast<std::size_t>(ServedBy::kSectionMalformed) + 1 == kServedByCount,
              "kServedByCount is the number of ServedBy values: the last one plus one");

// THE RUN-TIME FALLBACKS THAT SEND A 3D OWNER TO ITS OWN STATION RUNS AT EVERY FIELD PART
// (contract 5; WR-R4, WR-R86): DRIVE, SLOTS, NO-SHARED-GROUP and MODEL-MALFORMED
// (CONDUCTORS is one part's; NOT-BUILT is the plan's).
constexpr bool OwnRunsAtEveryPart(ServedBy by)
{
  return by == ServedBy::kSectionDrive || by == ServedBy::kSectionSlots ||
         by == ServedBy::kSectionUnanchored || by == ServedBy::kSectionMalformed;
}

// One field part: an electrostatic excitation's potential (part 0); a Maxwell field's real
// (0) or imaginary (1) part of one mode or frequency, or the whole field (kFieldPartWhole:
// its two parts combined with the time-average weight, ruling WR-R4; the Maxwell form's).
inline constexpr std::uint8_t kFieldPartWhole = 2;
struct FieldPart
{
  std::int32_t field = 0;
  std::uint8_t part = 0;
};

// The Types in their order of record.
inline constexpr std::size_t kServedTypes = 3;  // SA, MS, MA

// THE SERVING PLAN (contract 1 S7): made on the root from the held route (PlanServing; its
// blocks go to their ranks with the serving, W3). Per hand-over owner its cause and word
// (the lookup's word of a raw owner; NOT-BUILT; empty for a stored model). Per owner served
// by a stored 3D model its candidates in rank (ruling P6-R24: the serving takes the first
// whose archive passes), each with the member's placement of that candidate alone
// (MemberPlacement), the lookup's placed frame and the owner's own stretch mapped into the
// build frame (MappedStretchOf at the build's z0; x y z a point, um; its pieces that meet
// end to end joined: JoinedStretch). Where the entry is
// held (W3): the candidate taken, its frame composed again and checked against the lookup's
// (ServedFrameDiffers), its sub-slots by AssignSubSlots on its mapped stretch. Per station
// run that serves its stretch, or is HELD for its stored-model owner's run-time fallback
// (by kStoredModel): the run, its owner (-1: a section home's), the cause, the candidates'
// builds in rank and the stretch (its group points are placed where the build is held, W3).
struct ServedCandidate
{
  Placement placement;
  PlacedFrame placed;
  std::vector<std::vector<double>> stretch;
};

// THE OWNER'S STRETCH AS CHAINS (ruling WR-R61; the sub-slot rule's input): the cut hands a
// window's stretch one polyline a split piece (CutOf), and two pieces of one chain that
// meet end to end are ONE chain: a piece whose last point is another's first (exactly
// equal: the cut hands both pieces the same point; WR-R77 (iii)) is joined to it, in the
// pieces' order; pieces that do not meet stay apart. x y z a point.
std::vector<std::vector<double>> JoinedStretch(std::vector<std::vector<double>> pieces);
struct ServedPlacement
{
  std::int64_t owner = -1;  // the hand-over's owner index (canonical order)
  std::vector<ServedCandidate> candidates;
  int taken = -1;
  std::vector<int> sub_slots;
  double uncovered = 0.0;                     // um
  std::array<double, 2> excess = {0.0, 0.0};  // um, per end
};
struct ServedStretch
{
  std::int64_t owner = -1;  // the hand-over's owner index; -1: a section home's run
  std::int64_t run = -1;    // its index in HandOver::runs
  ServedBy by = ServedBy::kSectionOwner;
  std::vector<std::string> builds;
  // Per piece of stretch.places_xi, per build (the order of `builds`): its contact places
  // the lookup did not read (LookupCandidate::unread_places, WR-R54; by piece: WR-R75).
  std::vector<std::uint8_t> unread_places;
  SectionStretch stretch;
};
// THE PLAN'S LEDGERS (contract 4; checked where formed, std::logic_error naming the one
// that fails): L1 the owner list's rows of tiers 2, 3, 5 = handed + not handed by word,
// handed = the owners by cause; L4 the handed owned length (pm) by cause; L2 the handed
// stations = the stations of the runs (each in exactly one) by cause, with their length
// (pm); held_runs: the served runs HELD for a stored-model owner's fallback. Raw owners
// and stations by word: {count, pm}. Exact integers on the root.
struct PlanLedger
{
  std::int64_t rows = 0, handed = 0, content = 0, runs = 0, stations = 0, held_runs = 0;
  std::map<std::string, std::int64_t> not_handed;
  std::array<std::int64_t, kServedByCount> owners{}, owner_pm{}, station_count{},
      station_pm{};
  std::map<std::string, std::array<std::int64_t, 2>> raw_owners, raw_stations;
};
struct ServingPlan
{
  std::vector<ServedBy> owner_by;
  std::vector<std::string> owner_word;
  std::vector<ServedPlacement> placements;
  std::vector<ServedStretch> stretches;
  PlanLedger ledger;
};

// THE PER-OWNER RECORD of one field part (contract 3; the root gathers them in canonical
// order). served: SUM a^T Q_T a over the served pieces (J); thin: the device's thin energy
// of T over the same pieces' cells (theta_IN, J); cell_device / cell_device_d: SUM E_dev(C)
// over every served piece / those whose D is read (level 3, J), bar: |level 3 - level 2|;
// cell_stored: SUM a^T D a over the pieces whose D is read (J). residual and departure:
// information (ruling P7-R7).
struct OwnerRecord
{
  std::int64_t owner = -1, row = -1;
  FieldPart field;
  ServedBy by = ServedBy::kRaw;
  std::string word;
  std::array<double, kServedTypes> served{}, thin{};
  double cell_device = 0.0, cell_device_d = 0.0, cell_bar = 0.0, cell_stored = 0.0;
  std::int64_t pieces_without_d = 0;
  double residual = 0.0, departure = 0.0;
};

// THE TOTALS OF ONE FIELD PART, each formed once on the root (contract 3.5; WR-R2 Q4, Q6):
// raw_total E_raw; consistent_total E_cons = E_raw - SUM over the served pieces whose D is
// read of [E_dev(C) - a^T D a]; covered_share = SUM E_dev(C) over those / over every served
// piece (0 with none); raw U_T^raw; corrected U_T = U_T^raw - SUM theta_IN + SUM served;
// near_edge N_T and its split by cause and word (the coverage line: served + raw = N_T).
struct V2Totals
{
  FieldPart field;
  double raw_total = 0.0, consistent_total = 0.0, covered_share = 0.0;
  std::array<double, kServedTypes> raw{}, corrected{}, near_edge{};
  std::array<std::array<double, kServedTypes>, kServedByCount> by_cause{};
  std::map<std::string, std::array<double, kServedTypes>> raw_by_word;
  std::map<std::string, std::int64_t> pieces_without_d;
};

// THE MEMBER'S PLACEMENT of one candidate, as the lookup composes it (its M6): the owner's
// canonical index, the frame (O_m, M_m) of the candidate's member reading i_m of its
// problem, its sheet's z and substrate side, the candidate {build, reading} alone, build
// and reading set. std::logic_error where i_m is not a reading of the problem.
Placement MemberPlacement(const LookupOwner3D &owner, const LookupCandidate &c,
                          const std::string &build);
// THE FRAME CHECK where the entry is held (contract 3.1, one definition): the candidate's
// placement composed again (ComposePlacedFrame) against the lookup's placed frame, every
// number bit for bit: empty when equal, else what differs (a defect: a named stop).
std::string ServedFrameDiffers(const ServedCandidate &c, const StoredBuild &build);
// THE SERVING PLAN of the held route, on the root (route.root set; not collective):
// std::logic_error naming a ledger that fails or an input that is not one (a run whose
// stations lie on two chains or two sides, a station in no run or in two).
ServingPlan PlanServing(const ServingRoute &route);
// The plan's line (L1, L4, L2), printed by the run on the root.
std::string ServingPlanLine(const PlanLedger &ledger);
// The plan made on the root and its line, then a line of its stage time (seconds; the
// root's high water, GB): what a full run prints (WR-R25 (A)).
std::string TimedServingPlanLine(const ServingRoute &route);
// The memory over the ranks (WR-R41 (4); collective): 'over the ranks: current X GB at
// most, X GB in all; high water X GB at most, X GB in all' (the high water: each rank's
// getrusage maximum RSS, which the kernel may update after the current RSS; the sum is not
// a simultaneous peak).
// MEASUREMENT PROTOTYPE (test only): the words go on with the C library's own two numbers,
// '; the heap in use X GB at most, X GB in all; the heap free X GB at most, X GB in all'
// (glibc's mallinfo2: the bytes in blocks in use, mapped blocks included, and the free
// bytes the heap keeps; zero elsewhere).
std::string ServingMemoryWords(MPI_Comm comm);
// MEASUREMENT PROTOTYPE (test only): one log line on the root, 'Measurement prototype,
// memory: <what>; <the memory over the ranks>'. Collective; no value is read or changed.
void PrintMemoryLine(MPI_Comm comm, std::string_view what);
// A serving stage's line (WR-R25 (A); collective: WR-R41 (4)): on the root,
// 'Identification v2 serving, stage times: <what> X s; the root's high water X GB; <the
// memory over the ranks>', X the seconds since `started`.
void PrintServingStage(MPI_Comm comm, std::string_view what,
                       std::chrono::steady_clock::time_point started);
// Q4 (ruling WR-R58): after a large free, the heap's free pages given back to the system
// (glibc's malloc_trim; elsewhere nothing is done); returns the bytes so given back summed
// over the ranks (each rank's current memory before less after). Collective.
double GiveBackFreedMemory(MPI_Comm comm);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_HPP
