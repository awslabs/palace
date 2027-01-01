// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_WIRING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_WIRING_HPP

#include <array>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include <nlohmann/json.hpp>
#include "models/identificationv2handover.hpp"
#include "models/identificationv2items.hpp"
#include "models/identificationv2keys.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2p3btypes.hpp"
#include "models/identificationv2spread.hpp"
#include "models/identificationv2stationsmp.hpp"

namespace palace::identv2
{

struct LibraryProcess;
struct Library;
struct PreflightStageResult;
struct SplitStageInput;
struct SplitStageResult;
struct DeviceStageResult;
struct EdgeClassification;
struct ChainSet;

//
// Identification v2, package P6, lane P6a, commit a4 (1) (design note 7.8, 7.9, 13.3,
// 14.3 (2); rulings P6-R101, P6-R102): THE WIRING OF THE LOOKUP INTO A RUN. With the switch
// on and a Version-4 library, after the preflight (a2) the root forms the 3D owners the
// lookup reads, the one lookup runs inside the broadcast of the hand-over, and the
// hand-over's dump is written. NOTHING IS APPLIED HERE: a full run is served after its
// solve (electrostatic: W6b; eigenmode and driven: on whole fields),
// with adaptive rounds too (each level re-makes its route); a parked
// Maxwell mode stops by name; a PreflightOnly run serves no corrected feature.
//

// THE PROCESS OF A VERSION-4 INDEX AS READ (P6-R98 (1), R101 Q1): R_um its MatchingRadius
// as read; R = R_um / length_scale, the Version-3 reader's own arithmetic
// (ReadProcessLibrary), so that both routes give one R; Fabrication's five numbers and
// LengthUnit as read (one missing or not a number: no profile; LengthUnit absent or not a
// string: empty).
LibraryProcess ProcessOfStoreIndex(const nlohmann::json &index, double length_scale);

// WHY AN OWNER OF TIER 2, 3 OR 5 IS NOT HANDED, or a tier-4 owner (P6-R102 G1, G2): a2's
// causes the lookup has no reason for (the owner stays RAW, counted), and CONTENT (tier 4:
// no lookup reason yet; owed to the lookup's next lane). Ruling P6-R118: OFF-LAYER (a2's:
// the cut's z is no layer's); NO-CUT (a tier-2 or tier-3 owner the split stage formed no
// cut for, with neither side word); OTHER (a fate of a2 this map does not name: never
// handed, never another word's count). Ruling P6-R123: OFF-PLANE and METAL-SIDE-UNDECIDED
// (P5-R41, R42: the owner list's bits 5 and 6, RAW AS A WHOLE on every tier), read from
// the row's flags by SideWordOf on every handed tier (2, 3, 5) before the cut check.
enum class NotHanded : std::uint8_t
{
  kStationCheck = 0,
  kLoopKind = 1,
  kDegenerateS = 2,
  kDomain = 3,
  kNoSubCluster = 4,
  kContent = 5,
  kOffLayer = 6,
  kNoCut = 7,
  kOther = 8,
  kOffPlane = 9,
  kMetalSideUndecided = 10
};
inline constexpr std::size_t kNotHandedCount = 11;
std::string_view NotHandedWord(NotHanded cause);
// The split stage's side word of an owner row's FLAGS: OFF-PLANE (bit 5), else
// METAL-SIDE-UNDECIDED (bit 6), else none (one word a row, the split stage's order).
std::optional<NotHanded> SideWordOf(std::uint8_t flags);

// THE 3D OWNERS HANDED (P6-R102 G1, G3): the owner list's rows of tiers 2, 3 and 5 in row
// order, but those a2 left without a problem by a cause of NotHanded; each with its tier,
// own_count (OWN-COUNT), its problem and K-record box, its own sheet's local side (0:
// SHEET-SIDE) and name ('layer <k> z <z um>'), z (um) and owned length (pm); owner_row the
// owner list's row of each (THE HAND-OVER IS NEVER POSITIONAL ALONE); spans: each handed
// owner's span pieces and its claim-kind-1 stretches (T3, T5 its provenance; T2 the claims
// its pieces hold by the split stage's own cover rule, SpansReason); layers: per handed
// owner its own and facing layer (-1: none) for the metal function; S_um: its owned
// stretch in um (the mapped stretch's input); the ledger (CheckLedger). The owned length of
// the counts is the owner's spans' length (P1's kept arclength), every tier alike.
struct HandedOwners
{
  std::vector<LookupOwner3D> owners;
  std::vector<std::int64_t> owner_row;
  OwnerSpans spans;
  std::vector<std::array<std::int32_t, 2>> layers;
  std::vector<std::vector<std::vector<std::array<double, 2>>>> S_um;
  std::array<std::int64_t, kNotHandedCount> not_handed{};
  std::int64_t rows = 0;  // the owner list's rows of tiers 2, 3 and 5
  std::int64_t formed = 0, trunc_cond = 0, own_count = 0, sheet_side = 0;
  // Per claim-kind-1 stretch (a ClaimSet id) of a row RAW by a side word: that word (its T2
  // held claims, its T3 / T5 provenance; MINORS 150): StationsHandedOf's input.
  std::map<std::int32_t, NotHanded> side_stretch;
};
HandedOwners HandedOwnersOf(const SplitStageInput &split_input,
                            const SplitStageResult &split,
                            const PreflightStageResult &preflight, const ClaimSet &claims,
                            std::span<const owners::KeptChain> chains);

// THE LEDGER (P6-R102 G1): owner_row strictly increasing; handed + not handed by a2's
// causes = the rows of tiers 2, 3 and 5; CONTENT = the rows of tier 4. std::logic_error
// naming the first that fails.
void CheckLedger(const HandedOwners &handed, const std::vector<std::uint8_t> &tier);

// THE STATIONS' PROCESS (P6-R103 G6; P6-R113 Q-U): the SMP's {R, profile {t, oe, angle_deg,
// r_top, r_bot}, layers {SA, MS, MA: [Thickness, Permittivity]}, eps_sub} from the index's
// fields as read (LibraryProcess: the inverse of the section builder's one map, sections2d
// store.py stamps_field), or null: a field missing or not a number, or a LengthUnit that
// is not micrometres (LengthUnitMetres, a2's PROFILE-UNIT rule; nothing converted): every
// station is then NOT HANDED, NO-PROCESS.
inline constexpr std::array<std::string_view, 3> kStationLayerNames = {"SA", "MS", "MA"};
nlohmann::json StationProcessOf(const LibraryProcess &process);
inline constexpr std::string_view kNoProcessWord = "NO-PROCESS",
                                  kMeshUnitWord = "MESH-UNIT";

// THE STATED LIMIT OF STATION SERVING (P6-R113 Q-U, loud): empty, or one line naming why no
// station of the run is looked up: MESH-UNIT (unit_m, one mesh unit in metres, is not 1e-6:
// the section builder reads stations in micrometres only; the twin's own order: first),
// else NO-PROCESS (StationProcessOf null). Printed by the wiring on every pass; the
// whole-run record of a PreflightOnly run carries it.
std::string StationServingLimit(const LibraryProcess &process, double unit_m);

// The station file's facts the twin reads (the device stage's StationFileFacts): its R and
// the mesh length scale (mesh units per identification unit) and one mesh unit in metres.
struct StationFacts
{
  double R_header = 0.0, length_scale = 1.0, unit_m = 1.0e-6;
};

// THE STATIONS HANDED (P6-R103 G5, G6; CONTRACT-A2A4 7): P3b's StationList rows in row
// order; a row is handed when a1's twin (StationSmpOf, with the station's own layer's side
// in the station record) makes it a member: its claim kind, stretch, claim, cell and
// LookupStation {its row, its SectionProblem, that side, its sheet's name 'layer <k> z <z>
// um', its weight in pm; smp null: only a box answer reads it and a4 declares no box}.
// Else it is NOT HANDED, RAW by its word (the twin's; or NO-PROCESS / MESH-UNIT for every
// row), counted with its cells' length in R; open_face: the STATION-CHECK rows whose claim
// is OPEN-FACE. A cell left out splits its stretch's run (LookupRun joins only cells whose
// ends are equal). A T1 station whose home's owner row (SPLIT's home_row) carries a side
// word is RAW by that word (ruling P6-R123: the owner is raw as a whole); so is a 3D
// stretch's station whose stretch a row RAW by a side word holds (`side_stretch`,
// HandedOwners::side_stretch; MINORS 150). Per handed
// station (the order of `stations`) for the serving: its P1 chain and the
// reader twin's effective side (StationSmp::effective_side, P6-R87, P7-R70); length_scale:
// the station file's (mesh units per identification unit). facing_up_um: the device's
// facing sheet above the station's point along e_z, um (StationList::h_facing times the
// sign of n_z . e_z, times length_scale; NaN: no facing sheet), read by CheckSectionFrames
// alone. spread (given: the root's, open): the stations' SMPs made by StationSmpOf over its
// ranks, a round of at most kSpreadCallBytes of rows at a time (StationSmpsKernel), each
// taken in the stations' order: the same rows and stops; where the lists cannot be sliced
// to a station's own rows, or a round's spread does not complete, one by one here.
struct HandedStations
{
  LookupStations stations;
  std::vector<std::int32_t> chain;
  std::vector<std::int8_t> effective_side;
  std::vector<double> facing_up_um;
  double length_scale = 1.0;
  std::map<std::string, std::pair<std::int64_t, double>> not_handed;
  std::int64_t rows = 0, open_face = 0;
  double seconds = 0.0;
  std::string limit;  // StationServingLimit's line, or empty
};
HandedStations StationsHandedOf(const DeviceStageResult &device,
                                const SplitStageInput &split_input,
                                const SplitStageResult &split,
                                const PreflightStageResult &preflight,
                                const LibraryProcess &process, const StationFacts &facts,
                                const std::map<std::int32_t, NotHanded> &side_stretch,
                                const RootSpread *spread = nullptr);

// The kernel of SpreadKind::kStationSmps: one block of stations (their own rows of the
// lists, their claims and sub-stretches numbered in the block) to each one's cause,
// weight, effective side and section problem, by StationSmpOf (no text).
std::string StationSmpsKernel(std::string_view block);

// THE STATIONS' SMPs OVER THE RANKS (the root, inside its open spread). StationsSliceable:
// every station's own fields and rows lie within the lists as StationSmpOf's checks ask,
// and its rates (two a metal row, then four a wall row, from its sub-stretch's first) lie
// wholly in the rate list; a block's slices are then the very values StationSmpOf reads
// of its stations. SpreadStationSmps (for sliceable inputs, in.process =
// StationProcessOf(process)): the round of stations from k0 whose rows fill at most
// round_bytes (its end in k1), in K = min(ranks, stations) blocks of about equal station
// counts, one a rank, each station's SMP made by StationSmpOf (no text) on its own rows
// with side_at(k), returned in the stations' order; empty where the spread did not
// complete (a kernel's failure on any rank; the round is then read one by one).
bool StationsSliceable(const StationSmpInputs &in);
std::vector<StationSmp> SpreadStationSmps(const StationSmpInputs &in,
                                          const LibraryProcess &process,
                                          const std::function<int(std::size_t)> &side_at,
                                          std::size_t k0, const RootSpread &spread,
                                          std::size_t &k1,
                                          std::size_t round_bytes = kSpreadCallBytes);

// THE STATION LEDGER (P6-R103 G5): the handed rows strictly increasing and below `rows`;
// handed + not handed by word = `rows`. std::logic_error naming the first that fails.
void CheckStationLedger(const HandedStations &handed);

// THE SECTION-FRAME GUARD (WR-R22 (iii); review A MINOR-6), on the root before LookupRun:
// for every answered handed station and every candidate of a stored section that has a
// facing sheet, that sheet placed by the candidate's s_z (s_z g up from the own sheet) is
// the device's facing sheet (facing_up_um) within t = kMatchingToleranceR R, the lookup's
// own gap bar (Within2D's kGap) widened by 8 epsilon (this comparison's own roundings). A
// mirrored frame places it at -g: a wrong number otherwise; no facing sheet at the device
// (NaN) under a facing stored section fails too. std::logic_error SECTION-FRAME naming
// the station and the entry (thrown inside BroadcastHandOver's work: told on every rank).
void CheckSectionFrames(const Library &library, const HandedStations &handed,
                        const StationAnswers &answers);

// P1's kept chains as the hand-over reads them (the WEDGE nodes): per chain its kept
// polyline's nodes, kept arclength (the seam's unit) and length, and each kept piece's
// metal normal.
std::vector<owners::KeptChain>
KeptChainsOf(const std::vector<KeptPolyline> &kept,
             const std::vector<std::vector<Point3>> &n_metal);

// THE MEMBER'S METAL AT A PLACED CONTACT (7.7) by a1's probe on the owner's sheets (plane 0
// its own layer's, 1 its facing layer's): the conductor under xy (um; -1 off the metal or
// without the plane) and the distance to the plane's nearest edge (um; +inf: no edge).
PlaneMetalFunction SheetMetalFunction(const HandedOwners &handed,
                                      const std::vector<PlanSheet> &sheets, double to_um,
                                      double R);

// THE MAPPED STRETCH (7.8; P6-R102 G4): per handed owner and candidate in order, the
// owner's S_um mapped into the candidate entry's build frame by the inverse of its
// placement, x = (x_u - O_p) M_p^T (M_p orthogonal: its inverse is its transpose, formed
// exactly; O_p one subtraction). Three arrays: mapped_stretch_cand_off (int64, per
// candidate into the polylines, CSR), mapped_stretch_poly_off (int64, per polyline into the
// points, CSR) and mapped_stretch_xy (float64 [n, 2], um). Nothing in a4 decides by it
// (P7's slots will). MappedStretchOf: one candidate's map of S_um (the polylines in their
// order), the one definition the dump and the serving plan call.
std::vector<std::vector<std::array<double, 2>>>
MappedStretchOf(const PlacedFrame &placed,
                const std::vector<std::vector<std::array<double, 2>>> &S_um);
std::map<std::string, std::string> MappedStretchFiles(const HandOver &handover,
                                                      const HandedOwners &handed);

// The wiring's own dump files beside HandOverDumpFiles: owner_row.npy (int64, the owner
// list's row of each handed owner) and the mapped stretch.
std::map<std::string, std::string> WiringDumpFiles(const HandOver &handover,
                                                   const HandedOwners &handed);

// THE WIRING's LINE: the ledger (rows of tiers 2, 3, 5; handed by kind; not handed by word;
// CONTENT), the stations' ledger (rows, handed, not handed by word with the cells' length
// in R, OPEN-FACE within STATION-CHECK; StationServingLimit's line after it when it fires),
// the hand-over's summary, the files written and the seconds.
std::string WiringLine(const HandedOwners &handed, const HandedStations &stations,
                       const HandOver &handover, std::size_t files, double seconds);

// THE VERSION-4 ROUTE OF A RUN (P6-R101 Q1): the store (the directory of the configured
// process-library.json) and the kind of run reading it.
struct Version4Run
{
  std::filesystem::path store;
  StoreRunKind run = StoreRunKind::kElectrostatic;
};
// The process of the configured Version-4 index AT THE LOAD (ProcessOfStoreIndex on P7's
// ReadStoreIndex with the request's developer flag): the root reads the index once and
// broadcasts its MatchingRadius and Fabrication as JSON text, so that the process is the
// same on every process by construction. Collective. A read the root's reader refuses or
// throws is a named stop on every process (mfem::ErrorException) before the solve, with
// the index's path and the reader's words: no run goes on with an empty process.
LibraryProcess Version4Process(const ResponseCorrection &request, double length_scale,
                               MPI_Comm comm);

// What the root keeps for the lookup once the seam's stages are released: the owners
// handed, the stations handed (a4 (2)), P1's kept chains, a1's sheets per layer (a2's,
// moved), the mesh unit in um and R.
struct WiringRoot
{
  HandedOwners handed;
  HandedStations stations;
  std::vector<owners::KeptChain> chains;
  std::vector<PlanSheet> sheets;
  double to_um = 0.0, R = 0.0;
  // WR-R66 (4): each device conductor's boundary attributes (ConductorAttributesOf) and its
  // name (DeviceConductors::name in the classification's units; x to_um in um), for the
  // conductors at two potentials.
  std::vector<std::vector<int>> conductor_attributes;
  std::vector<std::array<double, 3>> conductor_name;
};
WiringRoot WiringRootOf(const EdgeClassification &classification, const ChainSet &chains,
                        const DeviceStageResult &device, const SplitStageInput &split_input,
                        const SplitStageResult &split, PreflightStageResult &&preflight,
                        const LibraryProcess &process, const StationFacts &facts,
                        const RootSpread *spread = nullptr);

// THE WIRING AT THE SEAM (collective; after the seam's earlier stop has been told on every
// rank): the root reads the store once (ReadLibrary, JSON-only) and runs the lookup of the
// handed owners inside BroadcastHandOver (a stop of the policies or an exception of the
// root's work reaches every rank as one named stop); the hand-over's dump
// (HandOverDumpFiles and WiringDumpFiles) into dir / "handover" by the root (a stop there
// is told on every rank); the wiring's line. It returns what is handed on: the route
// hand-over as broadcast (the whole on the root, its index on every other rank) and its
// owners' OwnerList rows on every rank (the root's HandedOwners::owner_row, broadcast;
// std::logic_error on every rank where their count is not the hand-over's owners'); a full
// run's named stop (kVersion4MaxwellParkedModeStop) is the caller's, after the serving plan
// (W2). root: the root's WiringRoot (nullptr elsewhere, or where the preflight formed
// nothing). builds: the index's build names by entry index (what LookupCandidate::entry
// indexes), ON THE ROOT ALONE (empty elsewhere: the root's serving plan alone reads them);
// handover_bytes: the root's packed hand-over's size (contract 2). checked: the store
// read's checked entries, ON THE ROOT ALONE: every build's sha256 and box parent, and the
// files of the builds the hand-over's runs name (CheckedEntries: the section pass opens
// none).
struct WiredLookup
{
  RouteHandOver handover;
  std::vector<std::int64_t> owner_row;
  std::vector<std::string> builds;
  std::size_t handover_bytes = 0;
  CheckedEntries checked;
};
WiredLookup WireLookup(MPI_Comm comm, const ResponseCorrection &request,
                       const Version4Run &v4, const WiringRoot *root,
                       const std::filesystem::path &dir);

// THE STORE READ'S CHECKED ENTRIES (WiredLookup::checked: WireLookup's root, after the
// hand-over): each entry of the read `library` (every one unrefused: else the wiring stops
// before) as its checked entry (CheckedEntryOf), by name; the files of the builds the
// hand-over's runs name (their candidates' entries in `builds`, the index's names by entry
// index) moved from `files` (SpreadEntryFiles'), those it lacks read now (on the root).
CheckedEntries WiredCheckedEntries(const Library &library, const HandOver &handover,
                                   const std::vector<std::string> &builds,
                                   const std::filesystem::path &store,
                                   std::map<std::string, EntryFiles> &files);

// A ROW OF THE CHECKED INDEX REFUSED AT THE READ (ruling WR-R75, MAJOR-1): the library is
// not what its index says (an entry's file missing or changed since the index was written):
// WireLookup's store read stops by name on every rank, never a candidate that vanishes
// from the lookup unseen. The stop's text (the count of refused rows and the first one's
// build name, check and problem), empty where no row of `library` is refused.
std::string RowsRefusedAtRead(const Library &library);

// THE STORE READ'S FILES OVER THE RANKS (ruling WR-R41 (3); WireLookup's
// first step): the root's build names (`root`, read on the root alone) on every rank; rank
// r reads block r of them (ReadEntryFiles) and sends it to the root, which keeps them by
// name; a block a rank could not read is left out (ReadLibrary then reads its files on the
// root). Collective: the root's map (empty elsewhere); `readings` the root's readings of
// the blocks (EntryFilesReadings; zero elsewhere). The blocks' readings: the blocks the
// root kept; the slowest rank's seconds in its own block's reads and that rank (the lowest
// of equal ones); the median of the ranks' seconds (the lower middle one); the most file
// operations one rank made in its block: its calls by a file's path, counted by
// ReadEntryFiles as they are made (entry.json opened, its size asked where it opened,
// entry.npz looked for; the reads of an opened file are not counted).
struct EntryFilesReadings
{
  int blocks = 0, slowest_rank = 0;
  double slowest_seconds = 0.0, median_seconds = 0.0;
  std::int64_t most_operations = 0;
};
std::map<std::string, EntryFiles> SpreadEntryFiles(MPI_Comm comm,
                                                   const std::filesystem::path &store,
                                                   const std::vector<std::string> &root,
                                                   EntryFilesReadings &readings);

// THE CANDIDATES' SHEET CONTACTS OVER THE RANKS (ruling WR-R41 (3); WireLookup's 3D
// lookup): the root's builds (`root`: each one's name and entry.json's bytes, on the root
// alone) sent in blocks in their order, one a rank; rank r reads each one's contacts as
// ReadSheetContacts reads an unrefused build (its entry the parse of those bytes) and sends
// them to the root; a build whose read threw is left out (the lookup's ContactsFunction
// then reads it on the root: the same answer or exception). Collective: the root's map by
// name (empty elsewhere); `blocks` the blocks the root kept.
std::map<std::string, SheetContacts>
SpreadSheetContacts(MPI_Comm comm, const std::filesystem::path &store,
                    const std::vector<std::pair<std::string, std::string>> &root,
                    int &blocks);

// THE BUILDS OFFERED TO THE CONTACTS' SPREAD (ruling WR-R41 (3)): the 3D entries `lookup`
// offers (Entries3D) whose builds are not refused and whose entry.json bytes `files` holds,
// each with those bytes, in the library's order. A refused build is never offered: its
// contacts are its refusal, which the root's own read gives.
std::vector<std::pair<std::string, std::string>>
OfferedContactBuilds(const Library &library, const LibraryLookup &lookup,
                     const std::map<std::string, EntryFiles> &files);

// The root's owner rows on every rank, their count first (collective; bit for bit).
std::vector<std::int64_t> BroadcastOwnerRows(MPI_Comm comm, std::vector<std::int64_t> rows);

// THE VERSION-4 INDEX READ BY EVERY RANK after the mesh (ruling P6-R124, review MINOR-3):
// each rank reads the index the check at load read (ReadVersion4LoadCheck at LENGTH_SCALE);
// a refusal on ANY rank, returned in the library or thrown by the reader, is told on EVERY
// rank: the ranks agree by a minimum over COMM, then each stops by one named STOP
// (MFEM_VERIFY) holding its own refusal's text, or that another rank's read was refused.
Version4LoadCheck ReadVersion4LoadCheckOnEveryRank(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request,
    double length_scale, MPI_Comm comm);

// THE STOP OF A FULL RUN ON A VERSION-4 LIBRARY that the wiring does not serve (P6-R101
// Q1; lane idv2-wire, W6b, contract 6; lane idv2-wire-mx, MX5b, QM8), after the dump, on
// every rank: an eigenmode or a driven run asking for a parked part of the correction (the
// new route is post-processing only). Adaptive rounds go on for every run: each level makes
// its route again (rulings CN-R8 Q1, CN-R32).
inline constexpr std::string_view kVersion4MaxwellParkedModeStop =
    "IDENTIFICATION v2: a Version-4 library (the store of identification v2) on an "
    "eigenmode or driven run asking for a parked part of the correction (CorrectionMode "
    "\"SelfConsistent\" or \"Both\", or TranslationalDomainCorrection \"FixedFlux\"): the "
    "new route corrects the surface participations after the solve only; a named stop of "
    "version 2 ends the run. Run with CorrectionMode \"PostprocessOnly\".";

// THE ONE WHOLE-RUN RECORD OF A PreflightOnly RUN ON A VERSION-4 LIBRARY (P6-R107 F1): the
// census refusal its preflight notes, of the class a Version-3 library of no model notes
// ("the process library has no model"): the census is not evaluated and the run ends with
// the exit status that one has under either GeometryFailurePolicy.
inline constexpr std::string_view kVersion4NotAppliedCensus =
    "identification v2 looked up the owners in the Version-4 library; a PreflightOnly run "
    "applies none of its stored models (a full electrostatic run serves them after the "
    "solve)";

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_WIRING_HPP
