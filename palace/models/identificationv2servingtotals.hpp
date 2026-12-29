// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_TOTALS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_TOTALS_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <span>
#include <string>
#include <vector>
#include "models/identificationv2servingcells.hpp"

namespace palace::identv2
{

// THE TOTALS OF THE SERVING (lane idv2-wire, W4c; contract 3.5 and 4; rulings WR-R2 Q4,
// WR-R9). All of it on the root, from the serving's cell ledger of one field part
// (ServingCellLedgers), P4's ledger of the same cut (SurfaceCells::result.ledger), the
// class table, the plan and the root's records. Not collective: a throw is the root's alone
// (the caller tells it on every rank before the next collective).

// The Type of a target entry (TargetEntry::type, InterfaceDielectric as an integer) in the
// order of record (SA 0, MS 1, MA 2); std::logic_error for any other (DEFAULT is never a
// target: ConfiguredTargetInterfaces).
std::size_t ServedTypeOf(int interface_type);

// A RECORD IS SERVED at its part when its word is empty and its cause is not kRaw.
bool RecordServed(const OwnerRecord &record);

// A CLASS LABEL'S WORD (contract 4): the word its raw energy is counted by. P4's labels by
// P4's words (UNCERTIFIED, RAW-STATION-CHECK, RAW-OPEN-FACE, CURVED-TARGET-ELEMENT,
// RAW-OWNER-LIST-PARTITION, RAW-CANONICAL-KEY-TIE, DEGENERATE-TARGET-ELEMENT); WEDGE,
// OWN-STRETCH, NO-RUN, NOT-HANDED, CONTENT, NO-FOOT, STATION-CLIPPED; an owner's label the
// plan's word of that owner; a run's label the table's word of that run; a record's label
// its own word (empty: served). OUTSIDE and the face label have no word; they and a label
// that is none of these: std::logic_error.
std::string CellClassWord(std::int32_t label, const CellClassTable &table,
                          const ServingPlan &plan, std::span<const ServedRecord> records);

// THE LEDGER READ BOX BY BOX (N1b; the root's totals and rows): each box's sums flat in
// key order (CellLedger::BoxSums), taken at the first question about the box; Energy,
// Area and Labels answer what the ledger's own answer (the same accumulators' values, 0.0
// for an absent key, the labels in increasing order) from the box's list with a finger at
// the last label asked: the totals and the rows ask a box's labels in increasing order,
// so the next answer is at or just after it; any other order is found by a binary
// search. It references the ledger, which must not change while the view lives.
class LedgerBoxView
{
public:
  explicit LedgerBoxView(const owners::CellLedger &ledger) : ledger(ledger) {}
  double Area(std::int32_t box, std::int32_t label) const { return Energy(box, label, -1); }
  double Energy(std::int32_t box, std::int32_t label, std::int32_t channel) const;
  std::vector<std::int32_t> Labels(std::int32_t box) const;

private:
  struct Box
  {
    std::vector<owners::CellLedger::BoxSum> sums;
    std::size_t finger = 0;  // the first entry of the last label asked (or its place)
  };
  Box &At(std::int32_t box) const;
  const owners::CellLedger &ledger;
  mutable std::map<std::int32_t, Box> boxes;
  mutable Box *last = nullptr;
  mutable std::int32_t last_box = 0;
};

// THE TOTALS OF FIELD PART f (contract 3.5; WR-R2 Q4 (A); WR-R9 Q12 (A): EXACT over the
// UNBOXED target entries of each Type): theta_T(label) = SUM over those entries e of Type T
// of the ledger's energy of (slot e, label). corrected U_T = U_T^raw - SUM theta_T(k) + SUM
// served_k[T] over the SERVED records k at part f, as ONE exact sum (nothing served:
// U_T^raw bit for bit), but a served record whose net thin energy and net area over those
// entries are both exactly 0 holds no target region at T (P4's signed copies cancelling in
// one class) and enters neither this sum nor V2RowsOf (one predicate, D6); near_edge N_T =
// SUM theta_T over every label but OUTSIDE;
// by_cause[by][T] the served records' theta_T by their cause, by_cause[kRaw][T] the rest of
// N_T, which raw_by_word splits by CellClassWord. Each record at part f gets thin[T] =
// theta_T(k). `raw`: U_T^raw per Type over the same entries (Palace's own interface
// energy). A Type with no unboxed entry: all its numbers 0, no served value read.
// raw_total, consistent_total, covered_share and pieces_without_d are ConsistentTotalOf's:
// left 0 here.
V2Totals V2TotalsOf(std::size_t f, const owners::CellLedger &ledger,
                    std::span<const owners::TargetEntry> entries,
                    const CellClassTable &table, const ServingPlan &plan,
                    std::vector<ServedRecord> &records,
                    const std::array<double, kServedTypes> &raw);

// THE ENERGY-CONSISTENT TOTAL OF FIELD PART f, formed here alone (contract 3.5; EC (a1);
// decision 2572, WR-R2 Q6): over the root's records at part f that are SERVED
// (RecordServed) with the cell word D-READ, consistent_total E_cons = E_raw - SUM
// [cell_device_d - cell_stored] as ONE exact sum (none: E_raw bit for bit); a served record
// without D keeps its surface value and adds nothing: its pieces_without_d counted under
// its cell word (empty: D-NOT-JUDGED); a D-READ record whose device cells were not
// evaluated (ServedRecord::cell_device_evaluated false) adds nothing and, where its stored
// cell energy is not 0, is counted once under D-NOT-EVALUATED (WR-R17 (3); a record with
// neither holds no piece: every station of its run left out, raw by the run's word);
// covered_share = SUM cell_device_d / SUM cell_device
// over the served records (0 where that device energy is 0); raw_total = E_raw. A record
// not served adds nothing. std::logic_error: a served record without D holding a stored or
// a D-read device energy, or one with D holding pieces without D or a device energy that
// differs between the two sums (a wrong number would print).
void ConsistentTotalOf(std::size_t f, std::span<const ServedRecord> records, double E_raw,
                       V2Totals &totals);

// THE CELL LEDGERS' IDENTITIES OF ONE FIELD PART (contract 4 L3, L5). L3 per target entry e
// (its slot e unboxed, n + e boxed): the serving's ledger REFINES P4's: each of P4's sample
// labels below 0 (OUTSIDE, UNCERTIFIED, P4's raw causes) has its P4 area, and every other
// class together has P4's owners' area (its labels >= 0); residual: the largest difference
// over the slot's face area (P4's face label), its bar (labels of both in the slot + 2) x
// 2^-52 (each key's sum rounded once): above it std::logic_error (a class lost or kept
// twice would print a wrong number). L5 per Type: |SUM theta_T over every label - U_T^raw|
// over |U_T^raw| (0 where both are 0), information until its bar is set (WR-R2 Q4); NOT
// READ where P4 booked a CURVED or DEGENERATE area in an unboxed slot of that Type (no
// sample carries its energy). entries: per Type its unboxed target entries.
struct ServingLedgerCheck
{
  std::vector<double> l3_residual, l3_bar;
  std::array<double, kServedTypes> l5_residual{};
  std::array<bool, kServedTypes> l5_read{};
  std::array<std::int64_t, kServedTypes> entries{};
};
ServingLedgerCheck CheckServingLedgers(const owners::CellLedger &ledger,
                                       const owners::CellLedger &p4,
                                       std::span<const owners::TargetEntry> entries,
                                       const std::array<double, kServedTypes> &raw);
// The identities' line of a part, printed by the run on the root.
std::string ServingLedgerLine(const ServingLedgerCheck &check, std::size_t f);

// THE RAW ENERGY PER TYPE (W4d; one definition, for V2TotalsOf and V2RowsOf): U_T^raw =
// the exact sum of raw_entry[e] (Palace's interface energy of target entry e) over the
// UNBOXED entries of Type T; 0 for a Type with none. std::logic_error: the sizes differ.
std::array<double, kServedTypes> RawByType(std::span<const owners::TargetEntry> entries,
                                           std::span<const double> raw_entry);

// THE PER-ENTRY ROWS OF FIELD PART f (W4d; ruling WR-R9 Q12 (A) sharpened), on the root,
// one a target entry in entry order. A boxed entry (WR-R31, WR-R37, WR-R38): U_b = raw_b -
// theta_b(k) (the box's copies, slot n + e: the exact region of raw_b) + served_k(u)
// s_k(u) + R_k s_k, every share s from ONE QUADRATURE: the TYPE'S WHOLE's own samples in
// the box (BoxShareSlot) over the whole's (TypeWholeSlot), in [0, 1] by construction (a
// guard stops otherwise): the copies' own quadrature differs from the whole's where the
// box's planes cut an element, so a record's energy read from them can exceed its whole;
// the records served that hold a region of the whole; a unit shared by the box and its
// complement is CROSSING (split_units; its served energy in crossing_served); THE BOX'S
// LINE in corrections (the box's and its complement's = SUM_k served_k - theta_W(k)); its
// coverage's energies box_near, box_raw; nothing served in the box: U_b = raw_b bit for
// bit. A
// Type with ONE unboxed entry: its row's corrected IS the Type's total (bit for bit, no
// flag). Several: U_e = the exact sum of U_e^raw, -theta_e(k) for each SERVED record k and
// its served energy shared at the finest unit the foot gives: per unit u of k (its sub-slot
// or sub-interval, ServedRecord::units) with theta_T(k, u) != 0, served_k(u) x theta_e(k,
// u) / theta_T(k, u) (the ledger's channel 1 + u); the rest R_k = served_k less those units
// by the record's own shares theta_e(k) / theta_T(k) (theta_T(k) = 0: its areas). A unit
// (or a rest holding a unit without thin energy, or a record without units) is SPLIT when
// two or more entries receive a non-zero share of it: per row split_units counts those it
// shares, split_energy (J) sums its shares of them. THE ROWS' LINE per Type: |SUM_e U_e -
// U_T| against (terms + 2) 2^-52 SUM |terms|: above it std::logic_error (a wrong row would
// print); so too a raw_entry whose RawByType is not totals.raw bit for bit, or a label that
// is not a record at part f.
struct V2Row
{
  std::int32_t entry = -1;
  std::size_t type = 0;
  std::string word;
  double raw = 0.0, corrected = 0.0, split_energy = 0.0;
  std::int64_t split_units = 0;
  double box_residual = 0.0, box_bar = 0.0;  // a boxed row's line (WR-R31)
  double box_near = 0.0, box_raw = 0.0;      // its coverage's energies (WR-R37)
  double box_whole = 0.0;                    // its line's SUM_k served_k - theta_W(k)
  double crossing_served = 0.0;  // the served energy of its crossing units (WR-R38)
  bool boxed = false;
};
struct V2Rows
{
  std::vector<V2Row> rows;
  std::array<double, kServedTypes> residual{}, bar{};
  std::array<std::int64_t, kServedTypes> entries{};
};
V2Rows V2RowsOf(std::size_t f, const owners::CellLedger &ledger,
                std::span<const owners::TargetEntry> entries,
                std::span<const ServedRecord> records, const V2Totals &totals,
                std::span<const double> raw_entry);
// The rows' line of a part (the Types' residuals and bars; the split rows, their largest
// share of a corrected energy; the boxed rows evaluated and their largest line's residual
// over its bar; the entries NOT-EVALUATED), printed by the run on the root.
std::string V2RowsLine(const V2Rows &rows, std::size_t f);

// PROTOTYPE ONLY (form V3, placing by energy; identificationv2servingplacing.hpp). THE
// KEY'S SUMS of one field's ledger whose labels >= 0 are the plan's placements (label i:
// placement i's one raw record: its owner's WHOLE REGION): thin[i * kServedTypes + T] =
// theta_T(i) and the returned N_T = the sum of theta_T over every label but OUTSIDE, both
// over the Type's unboxed entries exactly as V2TotalsOf forms them. No word is asked of a
// label; a label >= `placements`: std::logic_error.
std::array<double, kServedTypes>
PlacingKeySums(const owners::CellLedger &ledger,
               std::span<const owners::TargetEntry> entries, std::size_t placements,
               std::vector<double> &thin);
// WHAT EACH RECORD ADDS TO THE CORRECTED TOTAL of part f a Type: served - thin where
// V2TotalsOf counts it (a served record at f holding a target region), else 0. After
// V2TotalsOf (the records' thin).
std::vector<std::array<double, kServedTypes>>
RecordGains(std::size_t f, const owners::CellLedger &ledger,
            std::span<const owners::TargetEntry> entries,
            std::span<const ServedRecord> records);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_TOTALS_HPP
