// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_CELLS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_CELLS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <span>
#include <string>
#include <utility>
#include <vector>
#include <mpi.h>
#include "models/identificationv2ownercellsboxes.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2servingenergies.hpp"

namespace mfem
{
class ParMesh;
}  // namespace mfem

namespace palace::identv2
{

// THE CELLS ON THE SURFACE AFTER THE SOLVE (W4b; contract 3.4; WR-R2 Q2):
// P4's cut run again from the held root input as the seam's own stage runs it
// (OwnerCellsStage: stations none, the stored inputs empty) on the rank's local target
// elements, and per element its boundary element. `entries`: OwnerCellsTargetsOf's; D:
// DensityDegree's. A defect or a named stop of the cut on any rank is told on every rank
// (std::runtime_error, the same text). Collective. `grid`: THE BATCH'S ONE CANDIDATE GRID,
// formed with the cut (every classifier, the device pieces and the port keys read it):
// with pieces_for null the whole grid (the root: it keys the whole lists); else the grid
// restricted to the cell blocks this process's keys read (Near(x, R + delta)): each cut
// element's box of its samples' points (the ledgers' own FromFace), the device pieces'
// segments and sites of DevicePiecesOf(.., pieces_for) (AddDeviceKeyBlocks) and the
// caller's `port_points`; block side CellBlocks::SideFor(R + delta, R). A key elsewhere
// stops by name. With pieces_for set, geometry.g.segments keeps only the segments this
// process's later queries read (the grid's entries' and the device cut's, with every other
// segment of their owners), in increasing order, their numbers in the whole list in
// geometry.segment_global (the grid's entries renumbered alike) and pieces_for in
// geometry.segments_cut_for. The cut prints its stage line and CutHoldersLine's.
struct SurfaceCells
{
  owners::BroadcastGeometry geometry;
  std::vector<owners::TargetEntry> entries;
  std::vector<int> boundary_elements;
  owners::OwnerCellsResult result;
  owners::SegmentGrid grid;
  bool samples_released = false;  // ReleaseCutSamples
};
SurfaceCells CutSurfaceCells(MPI_Comm comm, const mfem::ParMesh &mesh,
                             std::vector<owners::TargetEntry> entries, int D,
                             double nm_per_unit,
                             const owners::OwnerCellsRootInput *root_input,
                             const mfem::ParMesh *pieces_for,
                             std::span<const Point3> port_points = {});
// THE CUT'S HOLDERS (a log line only; collective; the same words on every rank; read by no
// value, count or choice): a rank's bytes of each holder of `cells`, the least, the most
// and the sum over the ranks: the owner geometry's segments, chains, keys and owner rows,
// the samples, their frames, roots and offsets, the boundary elements and the candidate
// grid. A vector's bytes are its capacity times its element's size (a nested vector's own
// added).
std::string CutHoldersLine(MPI_Comm comm, const SurfaceCells &cells);
// THE CUT'S SAMPLES RELEASED once the last ledger that reads them is formed (their only
// reader): the samples, their frames, roots and offsets freed; the entries, the boundary
// elements, the root's ledger, the geometry and the grid kept. A ledger of released cells
// is a std::logic_error told on every rank (never a ledger of no sample).
void ReleaseCutSamples(SurfaceCells &cells);

// THE CLASS TABLE (W4b): made on the root from the hand-over, the handed stations, the plan
// and the served records (ServeEnergies' root result), the same on every rank after
// BroadcastCellClassTable but the runs' words (run_word: the root's alone; another rank's
// list empty). Per hand-over owner h: the plan's cause; per field part f (at
// h * parts + f) the index of its own record among the root's records (-1: none) and that
// record's cause (none: the plan's); its cover's index (-1: none). Per run r of
// HandOver::runs: its chain (that of its stations; -1: none), whether it is the last run of
// its stretch (its s_hi closed) and per part (at r * parts + f) its record's index (-1:
// none) and whether that record is SERVED (an empty word, a cause not kRaw); its word
// (RunCauseOf's) and its raw sub-intervals (ServedRun's; at run_raw_off[r] to
// run_raw_off[r + 1] of run_raw, two offsets each) and its sub-intervals' ends (ServedRun's
// ends times its span, the per-entry rows' units: at run_end_off[r] to run_end_off[r + 1]
// of run_end). A record's part is 0 or a Maxwell field's whole (kFieldPartWhole: its
// field index then a whole field's). run_s: per run its [s_lo, s_hi) in P4's kept
// arclength (2 a run: the hand-over's, in the station file's unit, over the handed
// stations' length_scale), the unit of a sample's foot; run_raw and run_end in it too.
// std::logic_error naming the first
// input that is not one (a record twice, a record outside the parts, a stored-model owner
// without its record at a part, a run's raw sub-intervals twice, more owners, runs or
// records than the classes' labels hold).
struct CellClassTable
{
  std::int64_t parts = 0;
  std::vector<std::uint8_t> owner_by, owner_record_by;
  std::vector<std::int64_t> owner_record, owner_cover, run_record, run_raw_off, run_end_off;
  std::vector<std::int32_t> run_chain;
  std::vector<std::uint8_t> run_closed, run_served;
  std::vector<std::string> run_word;
  std::vector<double> run_raw, run_end, run_s;
  std::vector<ServedCover> covers;
};
CellClassTable CellClassTableOf(const HandOver &handover, const HandedStations &stations,
                                const ServingPlan &plan, const ServedEnergies &served,
                                std::size_t parts);
void BroadcastCellClassTable(MPI_Comm comm, CellClassTable &table);
// ONE FIELD'S TABLE READ IN PLACE: CellClassTableOf at parts 1 over the records of `served`
// whose field is `field` alone, each read as part 0 of its own part word, its record
// indices the whole list's: member for member and defect for defect the table of a list of
// those records alone with its indices mapped to the whole list's (no copy of the records).
CellClassTable CellClassTableOfField(const HandOver &handover,
                                     const HandedStations &stations,
                                     const ServingPlan &plan, const ServedEnergies &served,
                                     std::int32_t field);
// ANOTHER FIELD ON THE SAME TABLE: on a table CellClassTableOfField formed from this plan
// and the same served covers and runs, field `field`'s record columns (owner_record,
// run_record, owner_record_by, run_served) set by the same loops; every other member reads
// no record and is left: the table CellClassTableOfField would form. std::logic_error: a
// table not of parts 1 of this plan's owners; a record's defect as CellClassTableOf's.
void SetCellClassTableField(const ServingPlan &plan, const ServedEnergies &served,
                            std::int32_t field, CellClassTable &table);
// The record columns alone from the root (parts and the four columns above): every other
// member is the root's already on every rank (a whole table broadcast before). Collective.
void BroadcastCellClassRecords(MPI_Comm comm, CellClassTable &table);

// THE CLASSES OF A SAMPLE (W4b; contract 3.4, 4): P4's labels kept (kPartOutside,
// kPartUncertified and the raw causes of ownercellsmesh.hpp); the index of a root's record
// (>= 0): IN of a stored model, a served or raw run's record, a 3D owner's own record (its
// word); or a word: WEDGE (kPartWedge), OWN-STRETCH, NO-RUN, NOT-HANDED, CONTENT, NO-FOOT;
// an owner with no record at the part: kClassOwnerWord - h (the plan's word); a run with
// no record at the part: kClassRunWord - r (raw by the plan's word); a foot in a raw
// sub-interval of a run whose record at the part is served: STATION-CLIPPED (WR-R9).
inline constexpr std::int32_t kClassOwnStretch = -11, kClassNoRun = -12,
                              kClassNotHanded = -13, kClassContent = -14,
                              kClassNoFoot = -15, kClassStationClipped = -16;
inline constexpr std::int32_t kClassOwnerWord = -(1 << 20), kClassRunWord = -(1 << 29);
inline constexpr std::int64_t kClassOwnersMax = (1 << 29) - (1 << 20),
                              kClassRunsMax = (std::int64_t{1} << 31) - (1 << 29);

// A SAMPLE'S KEY, its class at every part at once: `fixed` where owner and run are -1; a
// section home's run; or a hand-over owner h with its foot IN its cover, a WEDGE foot and
// the run of its own runs holding the foot (-1: none); `clipped`: the foot lies in a raw
// sub-interval of that run. The per-entry rows' units (W4d): `slot_unit` the sub-slot of
// the cover holding an IN foot (FootSubSlot), `run_unit` the sub-interval of `run` holding
// the foot (-1: none).
struct SampleKey
{
  std::int32_t fixed = owners::kPartOutside;
  std::int64_t owner = -1, run = -1, slot_unit = -1, run_unit = -1;
  bool in_cover = false, wedge = false, clipped = false;
};

// THE RUN HOLDING A FOOT, BY CELLS. The runs of ONE chain in a list, in the list's order:
// run p spans [lo[p], hi[p]] of the chain's arclength and is closed at its end where
// closed[p] != 0. Walk(s): the list's order, first the runs that hold s with the end open,
// then the closed runs that hold it with the end closed (Holds: the one predicate; on a
// closed chain the offset from lo folded into [0, length)); the position of the first, -1:
// none. First(s) == Walk(s) for every s: each run is registered, in the list's order, in
// every cell of the chain's arclength its span can touch (an open chain: the cell index is
// a non-decreasing function of s and a run takes cell(lo) to cell(hi); a closed chain: the
// arc from lo to hi and one more cell at each end, a cell being at least 2^-24 of the
// length (at most 2^24 runs), far above the fold's rounding (a few ulp of eight lengths)),
// so every run that holds s is among its cell's candidates, which are asked Holds in the
// same two passes. A list the cells cannot place (a bound not finite or, on a closed chain,
// beyond four lengths; a closed chain without a positive finite length; more than 32
// registrations a run and 1024; more than 2^24 runs) is walked, as is a foot beyond four
// lengths of a closed chain. std::logic_error: not one span and one flag a run.
class RunCells
{
public:
  RunCells(std::vector<double> lo, std::vector<double> hi, std::vector<std::uint8_t> closed,
           bool chain_closed, double length);
  static bool Holds(double s, double lo, double hi, bool chain_closed, double length,
                    bool closed_end);
  std::int64_t Walk(double s) const;
  std::int64_t First(double s) const;
  bool Walked() const { return walk; }
  // The bytes its vectors hold (their capacities): a log line's count, read by no value.
  std::size_t HeldBytes() const;

private:
  std::size_t Cell(double x) const;  // x - start >= 0 (an open chain), x in [0, length)
  std::vector<double> lo, hi;
  std::vector<std::uint8_t> closed;
  bool chain_closed = false, walk = true;
  double length = 0.0, start = 0.0, stop = 0.0, width = 0.0;
  std::size_t cells = 0;
  std::vector<std::int32_t> off, at;  // a cell's candidates: positions, in the list's order
};
// The classifier's lists of at least this many runs answer by their cells (shorter ones are
// walked: the same run either way; the count weighs a list's cells against its walk).
inline constexpr std::size_t kRunCellsLeast = 48;

// THE CLASSIFIER (W4b). Key(c, x): P4's label c of a sample (its owner as the cut decided
// it, never decided again) and its physical point x (mesh units): c < 0 kept; tier 4
// CONTENT; the foot on owner c (FootOnOwner; none: NO-FOOT); tier 1 (a section home):
// WEDGE (WedgeFoot), else the claim-kind-0 run on the foot's chain holding its s, else
// NO-RUN; tiers 2, 3, 5: h by its OwnerList row (none: NOT-HANDED), IN where its cover
// holds the foot (FootInCover), WEDGE, the run of its own runs holding the foot.
// Class(key, f): a run's record at f (STATION-CLIPPED where the foot lies in one of its raw
// sub-intervals and that record is served), else kClassRunWord - r; an owner h whose
// record at f is by kStoredModel: IN (that record) or OWN-STRETCH; by a section cause with
// runs of its own: WEDGE, its run's class, or NO-RUN; else its record at f (its word) or
// kClassOwnerWord - h. A run HOLDS a foot on its chain when s_lo <= s < s_hi (on a loop
// (s - s_lo) mod L_c < s_hi - s_lo); none so: the last run of its stretch, closed at its
// s_hi; a raw sub-interval [d0, d1] of offsets from s_lo holds it when d0 <= d < d1, the
// span's last closed. Unit(key, f): the unit of Class(key, f) (W4d): an IN record's
// slot_unit, a run's record's run_unit; -1 for every other class. A run's sub-interval
// [e_i, e_(i+1)) holds the foot's offset as a raw one does (the last closed). A list of
// kRunCellsLeast runs or more finds that run by its RunCells (First: the walk's run). It
// keeps references to its arguments. It never reads an owner's canonical key end (direction
// and metal side) apart: that end flips with a last-bit move of p_min (MINORS 144); the
// case A STORED MODEL'S UNITS IN A BOX flips it and reads every class and energy bit for
// bit. `grid`: the candidate grid the feet are found on (the batch's: SurfaceCells::grid),
// the caller's, alive as long as this.
class CellClassifier
{
public:
  CellClassifier(const owners::BroadcastGeometry &geometry, const owners::SegmentGrid &grid,
                 const CellClassTable &table, const RouteHandOver &handover,
                 std::span<const std::int64_t> owner_row, double to_um);
  SampleKey Key(std::int32_t label, const Point3 &x) const;
  std::int32_t Class(const SampleKey &key, std::size_t f) const;
  std::int64_t Unit(const SampleKey &key, std::size_t f) const;
  const owners::SegmentGrid &Grid() const { return grid; }
  const CellClassTable &Table() const { return table; }
  // The bytes its maps hold (a node as its value and four pointer-sized words: the
  // allocator's own not counted) and those of its kept run lists: LedgerHoldersLine's
  // counts, read by no value.
  std::array<std::size_t, 2> HeldBytes() const;

private:
  // `list` names the runs for their cells: -1 the home runs of the foot's chain, else the
  // handed owner whose runs they are.
  std::int64_t RunHolding(std::span<const std::int64_t> runs, const owners::Foot &foot,
                          std::int64_t list) const;
  double RunOffset(std::int64_t r, const owners::Foot &foot) const;
  bool InRawInterval(std::int64_t r, const owners::Foot &foot) const;
  std::int64_t RunUnit(std::int64_t r, const owners::Foot &foot) const;
  std::int32_t RunClass(std::int64_t r, bool clipped, std::size_t f) const;
  const owners::BroadcastGeometry &geometry;
  const CellClassTable &table;
  const RouteHandOver &handover;
  const owners::SegmentGrid &grid;
  std::map<std::int64_t, std::int64_t> owner_of_row;
  std::map<std::int32_t, std::vector<std::int64_t>> home_runs;  // chain -> its runs
  // A list's runs on one chain and their cells, by (list, chain), formed at the list's
  // first foot of that chain (Key's reader: one thread) and kept while this lives.
  struct RunList
  {
    std::vector<std::int64_t> run;
    RunCells cells;
  };
  mutable std::map<std::pair<std::int64_t, std::int32_t>, RunList> run_lists;
  RunList RunListOf(std::span<const std::int64_t> runs, std::int32_t chain) const;
  double to_um;
};

// THE DENSITY OF A SAMPLE (the caller's; W6: Palace's interface coefficient of the entry's
// Type): target entry e, field part f, the local boundary element be and the sample's
// physical point x (mesh units).
using SurfaceDensity =
    std::function<double(std::int32_t e, std::size_t f, int be, const Point3 &x)>;

// THE CELL LEDGERS OF THE SERVING (W4b; contract 4 L3, L5), one a field part: per sample of
// the cut its class at f, keyed by slot (e: the element's faces whole, into each UNBOXED
// entry e holding it; n + e: a boxed entry's copies inside its box; 2n + T, THE TYPE'S
// WHOLE (WR-R37; TypeWholeSlot): every element of a target entry of Type T once, its faces
// whole by the lowest unboxed entry of T holding it, else the lowest boxed one; a boxed
// entry's faces whole are keyed only there; 2n + 4 + b, A BOX'S SHARE (WR-R38;
// BoxShareSlot): those of the whole's samples on b's elements whose point is in b's box)
// and class: channel -1 the sample's weight (an area), channel 0 the weight times
// density(e, f, be, x), and in every slot channel 1 + u the same term where the class has a
// unit u (Unit; the per-entry rows', W4d, and the boxed rows', WR-R31). One area scale over
// the run and one energy scale a part (MPI MAX); each reduced to the root (ReduceLedger;
// empty elsewhere). A density that throws or is not finite, or a key that throws, on any
// rank is told on every rank (std::runtime_error, the same text). `density_part` (none:
// nothing) is called on every rank before part f's first density, outside its terms: the
// caller's collective work for that part (W6b: Palace's E of the part); its throw on any
// rank is told on every rank as the density's. `keys` and `terms` (none: the call's own):
// the keyed samples and the parts' terms kept from one call to the next (below); the call's
// part f is the caller's part first_part + f.
// Collective.
using DensityPart = std::function<void(std::size_t f)>;
// THE KEYED SAMPLES KEPT FROM ONE CALL TO THE NEXT (`keys`): a sample's key reads the cut,
// the geometry, the grid, the hand-over and the members of the classifier's table that read
// no record (CellClassifier::Key), and which samples are keyed reads the cut and the
// entries: a call given formed keys keys nothing and books every term as the call that
// formed them. They hold the table and the cells they were formed on: a call with another
// table object or other cells is a std::logic_error told on every rank. The caller keeps
// them while that table's members that read no record stay as they were (the batch's one
// table: only its record columns change).
struct LedgerKeyedSample
{
  std::size_t sample = 0;
  std::int32_t entry = 0;
  int be = -1;
  Point3 x{};
  SampleKey key;
  std::int32_t type_whole = -1;  // its Type's whole slot where it stands for it
  bool own = true;               // booked in its own slot (a boxed entry's whole: not)
};
struct LedgerKeys
{
  bool formed = false;
  const CellClassTable *table = nullptr;  // the table and the cells they were formed on
  const SurfaceCells *cells = nullptr;
  std::vector<LedgerKeyedSample> keyed;
  std::vector<std::pair<std::size_t, std::int32_t>> box_shares;  // (keyed, its share slot)
  int e_area = 0;                                                // the ranks' area scale
  std::uint64_t list_print = 0;  // the keyed list's fingerprint (KeyedListPrint): a guard
};
// A PART'S TERMS KEPT (`terms`, by the call's part): its terms (weight x density at each
// keyed sample, in their order) and this rank's samples accepted by their image while they
// were formed (SamplesOutsideByDesignOnRank, SamplesUnconvergedOnRank). A part not formed
// is formed by the call and left there; a formed part is read (no density_part, no density)
// and its image counts added back to the rank's: the counts, terms and ledgers of a call
// that formed them. A formed part keeps the cut, its keyed list's fingerprint and the
// caller's index of the part (first_part + the call's part) it was formed for: a read of
// terms of another number of keyed samples, cut, keyed list or part is a std::logic_error
// told on every rank.
struct LedgerPartTerms
{
  bool formed = false;
  std::vector<double> term;
  std::int64_t outside = 0, unconverged = 0;
  const SurfaceCells *cells = nullptr;  // the cut they were formed on
  std::uint64_t list_print = 0;         // their keyed list's fingerprint
  std::int64_t part = -1;               // the caller's index of their part
};
using LedgerTerms = std::vector<LedgerPartTerms>;
// The keyed list's fingerprint: SplitMix64's finalizer folded over each keyed sample's
// index, entry, own slot and Type's whole slot, in the list's order. A GUARD ONLY: no
// value, count or choice reads it; two lists alike in it can only let a wrong read pass,
// never stop a right one (the same list always gives the same print).
std::uint64_t KeyedListPrint(std::span<const LedgerKeyedSample> keyed,
                             const owners::OwnerCellsResult &cut);
std::vector<owners::CellLedger>
ServingCellLedgers(MPI_Comm comm, const SurfaceCells &cells, const CellClassifier &classify,
                   std::size_t parts, const SurfaceDensity &density,
                   const DensityPart &density_part = {}, LedgerKeys *keys = nullptr,
                   LedgerTerms *terms = nullptr, std::size_t first_part = 0);
// THE LEDGERS' HOLDERS (as CutHoldersLine; ServingCellLedgers prints it where it forms the
// keys): a rank's bytes of the class table's constants (the covers' and the words' own
// contents not counted) and of its record columns, the classifier's maps and kept run lists
// (CellClassifier::HeldBytes), the keyed samples and their box shares, and `term` (the
// terms of the call's last part).
std::string LedgerHoldersLine(MPI_Comm comm, const CellClassifier &classify,
                              const LedgerKeys &keys, const std::vector<double> &term);
// The ledgers' slot of THE TYPE'S WHOLE (WR-R37): 2 n + t for n target entries and an
// entry's type t (TargetEntry::type, InterfaceDielectric as an integer); std::logic_error
// for a type that is not one.
std::int32_t TypeWholeSlot(std::size_t entries, int interface_type);
// The ledgers' slot of A BOX'S SHARE (WR-R38): 2 n + 4 + b for the boxed entry b: the
// samples of its Type's whole on the elements that hold b whose point lies in b's box (the
// half-open rule of owners::BoxPlane): a share's numerator from its denominator's own
// samples (the box's copies have their own quadrature: not these).
std::int32_t BoxShareSlot(std::size_t entries, std::size_t b);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_CELLS_HPP
