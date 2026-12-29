// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_CELLS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_CELLS_HPP

#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <span>
#include <string>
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

// THE CELLS ON THE SURFACE AFTER THE SOLVE (lane idv2-wire, W4b; contract 3.4; WR-R2 Q2):
// P4's cut run again from the held root input as the seam's own stage runs it
// (OwnerCellsStage: stations none, the stored inputs empty) on the rank's local target
// elements, and per element its boundary element. `entries`: OwnerCellsTargetsOf's; D:
// DensityDegree's. A defect or a named stop of the cut on any rank is told on every rank
// (std::runtime_error, the same text). Collective.
struct SurfaceCells
{
  owners::BroadcastGeometry geometry;
  std::vector<owners::TargetEntry> entries;
  std::vector<int> boundary_elements;
  owners::OwnerCellsResult result;
};
SurfaceCells CutSurfaceCells(MPI_Comm comm, const mfem::ParMesh &mesh,
                             std::vector<owners::TargetEntry> entries, int D,
                             double nm_per_unit,
                             const owners::OwnerCellsRootInput *root_input);

// THE CLASS TABLE (W4b): made on the root from the hand-over, the handed stations, the plan
// and the served records (ServeEnergies' root result), the same on every rank after
// BroadcastCellClassTable. Per hand-over owner h: the plan's cause; per field part f (at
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
// ONE FIELD'S TABLE READ IN PLACE (no copy of its records): the table of `parts` = 1 over
// the records of `served` whose field is `field` alone, each read as part 0; its record
// indices are the indices in `served.records` (the whole list's). Every member equals
// CellClassTableOf over a list of that field's records copied with field 0, its record
// indices mapped back to the whole list's.
CellClassTable CellClassTableOfField(const HandOver &handover,
                                     const HandedStations &stations,
                                     const ServingPlan &plan, const ServedEnergies &served,
                                     std::int32_t field);
// ANOTHER FIELD ON A KEPT TABLE: `t` = CellClassTableOfField's table of some field over
// this hand-over, plan and `served` (its runs, covers and contacts unchanged since): its
// record columns (owner_record, run_record, owner_record_by, run_served) become those of
// `field`; the other members read no record and stay. Every member then equals
// CellClassTableOfField(handover, stations, plan, served, field): the columns are formed
// by the one body both use. std::invalid_argument for a table of other counts or parts.
void CellClassTableSetField(const HandOver &handover, const ServingPlan &plan,
                            const ServedEnergies &served, std::int32_t field,
                            CellClassTable &t);
// `words` false (PROTOTYPE, class one): the runs' words are not sent: the root's stay
// and another rank's list is empty (CellClassWord reads them on the root alone).
void BroadcastCellClassTable(MPI_Comm comm, CellClassTable &table, bool words = true);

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
// [e_i, e_(i+1)) holds the foot's offset as a raw one does (the last closed). It keeps
// references to its arguments.

// THE RUN HOLDING A FOOT, BY CELLS (PROTOTYPE, class one: RUNHOLD). The runs of ONE chain
// in a list, in the list's order: run p spans [lo[p], hi[p]] of the chain's arclength and
// is closed at its end where closed[p] != 0. Walk(s): the list's order, first the runs that
// hold s with the end open, then the closed runs that hold it with the end closed (Holds:
// the one predicate; on a closed chain the offset from lo is folded into [0, length)); the
// position of the first, -1: none. First(s) == Walk(s) FOR EVERY s: each run is registered,
// in the list's order, in every cell of the chain's arclength its span can touch (an open
// chain: the cell index is a non-decreasing function and a run takes cell(lo) to
// cell(hi); a closed chain: the arc from lo - m to hi + m, m = 1e-9 of the length, far
// above the rounding of the fold, and one more cell at each end), so every run that holds
// s is among its cell's candidates, which are asked Holds in the same two passes. A list
// the cells cannot place (a bound not finite, or beyond four lengths of a closed chain; a
// closed chain without a positive finite length; more than 32 registrations a run) is
// walked, as is a foot beyond four lengths of a closed chain.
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

private:
  std::size_t Cell(double x) const;  // x - start >= 0 (an open chain), x in [0, length)
  std::vector<double> lo, hi;
  std::vector<std::uint8_t> closed;
  bool chain_closed = false, walk = true;
  double length = 0.0, start = 0.0, stop = 0.0, width = 0.0;
  std::size_t cells = 0;
  std::vector<std::int32_t> off, at;  // a cell's candidates: positions, in the list's order
};

class CellClassifier
{
public:
  // `grid` (PROTOTYPE, class one): the candidate grid a key's foot is found on, the
  // caller's and alive as long as this (a batch's one grid: ServingSegmentGrid); none: a
  // grid over all of the geometry's segments, formed at the first key (a classifier that
  // forms no key builds none).
  CellClassifier(const owners::BroadcastGeometry &geometry, const CellClassTable &table,
                 const HandOver &handover, std::span<const std::int64_t> owner_row,
                 double to_um, const owners::SegmentGrid *grid = nullptr);
  SampleKey Key(std::int32_t label, const Point3 &x) const;
  std::int32_t Class(const SampleKey &key, std::size_t f) const;
  std::int64_t Unit(const SampleKey &key, std::size_t f) const;

private:
  const owners::SegmentGrid &Grid() const;
  // `list` names the list for its cells (RUNHOLD): -1 the foot's chain's home runs, else
  // the handed owner whose runs they are.
  std::int64_t RunHolding(std::span<const std::int64_t> runs, const owners::Foot &foot,
                          std::int64_t list) const;
  double RunOffset(std::int64_t r, const owners::Foot &foot) const;
  bool InRawInterval(std::int64_t r, const owners::Foot &foot) const;
  std::int64_t RunUnit(std::int64_t r, const owners::Foot &foot) const;
  std::int32_t RunClass(std::int64_t r, bool clipped, std::size_t f) const;
  const owners::BroadcastGeometry &geometry;
  const CellClassTable &table;
  const HandOver &handover;
  const owners::SegmentGrid *grid;
  mutable std::unique_ptr<owners::SegmentGrid> own_grid;
  std::map<std::int64_t, std::int64_t> owner_of_row;
  std::map<std::int32_t, std::vector<std::int64_t>> home_runs;  // chain -> its runs
  // RUNHOLD: a long list's runs of one chain and their cells, formed at its first foot.
  struct RunList
  {
    std::vector<std::int64_t> run;
    std::unique_ptr<RunCells> cells;
  };
  mutable std::map<std::pair<std::int64_t, std::int32_t>, RunList> run_lists;
  double to_um;
};

// THE BATCH'S CANDIDATE GRID, A RANK'S OWN (PROTOTYPE, class one; ruling CP-R14): with an
// empty `wanted` the grid over all of the geometry's segments; else the grid restricted
// to the cells a key's query (Near(x, R + delta)) reads at the rank's own points: every
// sample of the cut (its point as the ledgers form it: FromFace of its frame) and both
// ends of every segment s with wanted[s] != 0 (the device pieces' points lie on them), the
// kept node before a wanted first segment of a piece and after a wanted last one (the
// sites' points) and the caller's `points` (a Maxwell run's port face points on this rank),
// CellBoxOf of their box. A query elsewhere stops by name (SegmentGrid::Near).
// std::invalid_argument for a mask that is not one a segment. Local.
owners::SegmentGrid ServingSegmentGrid(const SurfaceCells &cells,
                                       std::span<const std::uint8_t> wanted,
                                       std::span<const Point3> points = {});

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
// rank is told on every rank as the density's. Collective.
using DensityPart = std::function<void(std::size_t f)>;
// THE LEDGERS' KEYED SAMPLES, KEPT FROM ONE CALL TO THE NEXT (ServingCellLedgers' `kept`):
// a sample's key (CellClassifier::Key) reads the cut, the geometry and the class table's
// columns that read no record (the covers, the runs' chains, spans, raw sub-intervals and
// ends): the caller passes the same `kept` only while those and the cells are the same
// (it empties `kept` otherwise); a call with formed keys keys nothing and books every
// term as a call that keyed them: every bit of its ledgers is that call's.
struct LedgerKeyedSample
{
  std::size_t sample = 0;
  std::int32_t entry = 0;
  int be = -1;
  Point3 x{};
  SampleKey key;
  std::int32_t type_whole = -1;  // its Type's whole slot where it stands for it (WR-R37)
  bool own = true;               // booked in its own slot (a boxed entry's whole: not)
};
struct LedgerKeys
{
  bool formed = false;
  std::vector<LedgerKeyedSample> keyed;
  std::vector<std::pair<std::size_t, std::int32_t>> box_shares;  // (keyed, its share slot)
  double largest_area = 0.0;  // this rank's, before the ranks' maximum
};
// THE TERMS OF A PART KEPT (PROTOTYPE, class one): a keyed sample's weight times density,
// one a keyed sample in the keyed list's order (the list reads the cut and the entries
// alone: the same samples in the same order under every class table). A part f with
// formed[f] != 0 (the same on every rank) is READ from of[f]: neither density_part(f)
// nor a density is called for it; another part is formed as without this and LEFT here
// (formed[f] = 1). A kept list that is not one a keyed sample on any rank is told on
// every rank (std::logic_error's text).
struct LedgerTerms
{
  std::vector<std::uint8_t> formed;
  std::vector<std::vector<double>> of;
};
std::vector<owners::CellLedger>
ServingCellLedgers(MPI_Comm comm, const SurfaceCells &cells, const CellClassifier &classify,
                   std::size_t parts, const SurfaceDensity &density,
                   const DensityPart &density_part = {}, LedgerKeys *kept = nullptr,
                   LedgerTerms *terms = nullptr);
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
