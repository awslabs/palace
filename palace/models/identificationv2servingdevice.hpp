// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_DEVICE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_DEVICE_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <string>
#include <vector>
#include <mpi.h>
#include "models/cutcellrule.hpp"
#include "models/identificationv2servingcells.hpp"

namespace mfem
{
class ParFiniteElementSpace;
class ParGridFunction;
class ParMesh;
}  // namespace mfem

namespace palace::identv2
{

// THE DEVICE PIECES (W5b; contract 3.3; WR-R2 Q5 (A)): the device's own
// claim-plane segments (P4's owner segments, mesh units: the set that partitions the
// surfaces) cut where a sample's class may change along them: on its chain at every run's
// s_lo, s_hi and raw sub-interval ends (mod L_c on a loop), and on a stored-model owner's
// segments at its cover's interval ends (each end's point on the mapped stretch against the
// owner's segments mapped into the build frame by MappedStretchOf, the classifier's map:
// the nearest segment cut at the end's projection). A piece [first, last] of P4 segment
// `segment` keeps the classifier's key of its midpoint under its owner's sample label
// (SampleLabelOf: a raw owner's pieces raw). A SITE: a WEDGE node (an open chain's end, a
// kept node whose turn sign is convex) with the key of its own point under the label of
// OwnerOfPoint's owner there (P4's rule at the node) and its adjacent pieces (`in` the one
// ending there, `out` the one starting there; -1: none). radius R and tie_tolerance P4's
// delta (mesh units). std::logic_error: a segment's owner outside the geometry.
// A LIST CUT FOR cut_for (not null): the pieces only of the P4 segments and the sites only
// at the points that meet cutcell::RulesReachOf(*cut_for, R, delta, S) in every coordinate
// (S: the largest |coordinate| of the segments' ends and the chains' nodes), and the pieces
// of a kept site's adjacent segments: every piece and site the cut-cell rules on cut_for's
// local elements can reach, each as in the whole list and in its order (a site's in and
// out name the cut list's pieces). Null: the whole lists. Every key and a site's owner are
// found on the classifier's candidate grid (CellClassifier::Grid): a key whose cells that
// grid does not hold stops by name.
struct DevicePiece
{
  std::int64_t segment = -1;
  std::int32_t owner = -1;  // the segment's (P4's canonical index)
  Point3 first{}, last{};
  SampleKey key;
};
struct DeviceSite
{
  Point3 x{};
  SampleKey key;
  std::int64_t in = -1, out = -1;
};
struct DevicePieces
{
  std::vector<DevicePiece> pieces;
  std::vector<DeviceSite> sites;
  double radius = 0.0, tie_tolerance = 0.0;
  const mfem::ParMesh *cut_for = nullptr;
};
DevicePieces DevicePiecesOf(const owners::BroadcastGeometry &geometry,
                            const CellClassTable &table, const RouteHandOver &handover,
                            std::span<const std::int64_t> owner_row,
                            const CellClassifier &classify, double to_um,
                            const mfem::ParMesh *cut_for = nullptr);

// THE CUT LISTS' LINE (collective; the same words on every rank; a log line only): the
// device pieces and sites kept by the ranks but the root (whose lists are whole) against
// the whole lists: the least, the most and the sum over those ranks; on one rank, the whole
// lists' sizes.
std::string DevicePiecesKeptLine(MPI_Comm comm, const DevicePieces &pieces);

// THE CELL BLOCKS OF THE DEVICE PIECES' KEYS on this process (its share of the batch's
// candidate grid): the box of each P4 segment DevicePiecesOf(.., cut_for) keeps (its
// pieces' key points lie on it) and each kept site's point, widened by R + delta (a key's
// query), added to `blocks`: the same cut as the pieces' (one function).
void AddDeviceKeyBlocks(const owners::OwnerGeometry &g, const mfem::ParMesh &cut_for,
                        owners::CellBlocks &blocks);

// THE DEVICE CELLS OF FIELD PART f (W5b): the pieces as the cut-cell rule's segments, a
// piece's slot by its class at f (Class): n + 1 + k where the class is a SERVED record k
// (record_served[k]; n = record_served.size()), 2 n + 1 else; consecutive pieces of one P4
// segment with one slot as one segment. A site whose class at f differs from an adjacent
// piece's is a POINT SITE of slot k (served k) or n (else): below every piece's slot, so
// its node's wedge region (whose points tie between the adjacent pieces) takes the node's
// class. `slots`: the served records' slots that occur, increasing; `record`: per slot its
// record. boundary_wedges: the sites whose two adjacent pieces have two owners and two
// classes at f (P4's cut halves that wedge region by the node's wedge plane; the device
// cell gives it wholly to the node's class): the count for the run's line.
// std::invalid_argument: f outside the table's parts, more records than the slots' int
// holds; std::logic_error: a class naming a record outside record_served. Cells of cut
// pieces (cut_for: theirs) are the whole cells of the segments and sites kept, in order;
// their slots and records are their own until ShareDeviceCellSlots.
struct DeviceCells
{
  std::vector<cutcell::Segment> segments;
  std::vector<int> slots;
  std::vector<std::int64_t> record;
  std::int64_t boundary_wedges = 0;
  double radius = 0.0, tie_tolerance = 0.0;
  const mfem::ParMesh *cut_for = nullptr;
  std::array<double, 3> scale{};  // the whole cells' SegmentsScale (zeros: not shared)
};
DeviceCells DeviceCellsAt(const DevicePieces &pieces, const CellClassifier &classify,
                          const CellClassTable &table,
                          std::span<const std::uint8_t> record_served, std::size_t f);

// TWO PARTS' CELLS ARE THE SAME (ruling WR-R33 (2)) when their radius, tie tolerance and
// segments' end points are equal bit for bit and their slots (the segments' and the wanted,
// a part's own records' numbers) are equal once each is replaced by its rank among that
// part's slot values: the cut cell reads a slot only by == and min, so the rules and the
// energies are the same wanted slot for wanted slot (the i-th of each).
bool SameCellGeometry(const DeviceCells &a, const DeviceCells &b);

// THE ROOT'S SLOTS ON EVERY RANK (collective): the root's slots, records and SegmentsScale
// of its cells replace every rank's own (the root forms the whole cells; a rank's cut cells
// use some of the whole cells' slots: the rules sum by the whole list's slot positions over
// the ranks, and build at the whole list's scale). A rank's own slot not among the root's
// (a cut that lost a class): std::runtime_error on every rank. Two parts' cut cells are
// judged by the root's whole cells (SameCellGeometry there, broadcast): each element's near
// segments are the whole cells', so the rules of the one serve the other where the root's
// are equal.
void ShareDeviceCellSlots(MPI_Comm comm, DeviceCells &cells);

// THE ROOT'S RECORDS SERVED (RecordServed per record, canonical order) on every rank.
// Collective.
std::vector<std::uint8_t> RecordsServedOf(MPI_Comm comm,
                                          std::span<const ServedRecord> records);

// THE DEVICE CELLS' ENERGIES OF FIELD PART f (W5b; contract 3.3, 3.5):
// PartitionCellEnergies of the cells (q the field's integrand: PotentialDensity(phi_f) in
// electrostatics) times to_joule (the J of one unit of the integral); on the root per
// record k of the slots: cell_device = to_joule SUM over k's slots of level 3, cell_bar =
// to_joule |SUM level 3 - SUM level 2|, cell_device_d = cell_device where its cell word is
// D-READ, else 0; and cell_device_evaluated = true (a record without a slot keeps false:
// E_cons leaves it out). `records`: the root's (empty elsewhere). Collective.
// std::invalid_argument: to_joule not positive and finite; a slot's record outside the
// root's records or not at part f: a std::runtime_error on every rank (StopOnAnyRank)
// before the integral.
void DeviceCellEnergies(const mfem::ParFiniteElementSpace &fespace,
                        const cutcell::CellIntegrand &q,
                        const cutcell::Permittivity &epsilon, const DeviceCells &cells,
                        double to_joule, std::size_t f, std::vector<ServedRecord> &records,
                        bool axisymmetric = false);

// THE DEVICE CELLS' RULES, FORMED ONCE A GEOMETRY (ruling WR-R34): BuildPartitionCellRules
// of the cells of part f on the space's elements, for every field part whose cells are the
// same (SameCellGeometry): every source, mode or sample on this space; its stage line (the
// counts over the ranks; the largest rank's rule points and MB; the build's seconds at most
// and on average). Collective. Cells cut for another mesh than the space's, and every
// refusal of the build on any rank: std::runtime_error on every rank.
cutcell::PartitionCellRules DeviceCellRules(const mfem::ParFiniteElementSpace &fespace,
                                            const DeviceCells &cells, std::size_t f,
                                            bool axisymmetric = false);
// The same from the rules `held` of another part's cells held_cells on this space (ruling
// WR-R41 (2)): RebuildPartitionCellRules (an element whose near segments and owned slots
// are the held rules' keeps its rules): bit for bit DeviceCellRules(fespace, cells, f);
// the stage line counts the elements kept. `held` is left empty. Collective.
cutcell::PartitionCellRules DeviceCellRules(const mfem::ParFiniteElementSpace &fespace,
                                            const DeviceCells &cells, std::size_t f,
                                            cutcell::PartitionCellRules &&held,
                                            const DeviceCells &held_cells,
                                            bool axisymmetric = false);

// THE DEVICE CELLS' ENERGIES OF FIELD PART f ON RULES FORMED (ruling WR-R34): record[i]
// the record at f of the rules' i-th wanted slot; what DeviceCellEnergies sets, bit for
// bit, with the same refusals (a record not one a slot is refused as one outside the
// root's); its stage line, with the integrand's table of gradients named (the one its
// caller made for it), the rule points that table evaluated past its bound during the
// apply, summed over the ranks. Collective.
void DeviceCellEnergies(const cutcell::PartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace,
                        const cutcell::CellIntegrand &q,
                        const cutcell::Permittivity &epsilon,
                        const std::vector<std::int64_t> &record, double to_joule,
                        std::size_t f, std::vector<ServedRecord> &records,
                        const cutcell::ReferenceValueTable *gradients = nullptr);

// THE DEVICE CELLS' ENERGIES OF THE FIELDS OF ONE GEOMETRY, THE RULES NEVER HELD: the
// fields f0, f0 + 1, .. (one integrand q[i] and one slot records list record[i] each:
// DeviceCells::record of field f0 + i) whose cells are `cells` (SameCellGeometry) on one
// space: what DeviceCellRules(fespace, cells, f0) once and DeviceCellEnergies(rules,
// fespace, q[i], epsilon, record[i], to_joule, f0 + i, records) for each i set, BIT FOR
// BIT, by cutcell::StreamPartitionCellEnergies (a block of elements' rules built, read by
// every field's sums and dropped), with the same stage lines in the same order (the build's
// seconds without the energies'). Every field's refusals before the build; a throw of the
// build or of an integrand on any rank is told on every rank before the reductions.
// Memory: one block's rules (less than cutcell::kCellRulesBlockBytes beyond the element
// that closes it), per field 48 B a slot this process meets and its records. With the
// table of gradients the integrands share named (potentials on one space: ONE table a
// group), each field's energies' line prints the rule points that table evaluated past
// its bound while that field's sums took the blocks, summed over the ranks (each counts
// what a table of its own would), and the counts are returned (per field; empty without
// a table) with this process's stream's blocks, the most bytes of rules one block held and
// the most of one element (cutcell::StreamedCellEnergies'; read by no value). Collective.
struct StreamedDeviceCellCounts
{
  std::vector<std::int64_t> points_past_bound;
  std::size_t blocks = 0, block_bytes = 0, element_bytes = 0;
};
StreamedDeviceCellCounts DeviceCellEnergiesStreamed(
    const mfem::ParFiniteElementSpace &fespace, std::span<const cutcell::CellIntegrand> q,
    const cutcell::Permittivity &epsilon, const DeviceCells &cells,
    std::span<const std::vector<std::int64_t>> record, double to_joule, std::size_t f0,
    std::vector<ServedRecord> &records, bool axisymmetric = false,
    const cutcell::ReferenceValueTable *gradients = nullptr);

// THE DEVICE CELLS' ENERGIES OF A RUN'S SOLVED POTENTIALS, A GROUP AT A TIME (the
// electrostatic route; MaxwellDeviceCellEnergies serves the Maxwell fields so): part f's
// cells cells_of(f) (a throw on any rank told on every rank); the parts in a row whose
// cells are the same (SameCellGeometry) on the same space, agreed over the ranks (the
// root's whole cells decide), form a group served by ONE streamed build of the cut-cell
// rules, never held (DeviceCellEnergiesStreamed: a block's rules built, read by each part's
// sums with PotentialDensity of its potential on ONE table of gradients of
// cutcell::kCellIntegrandTableBytes made for the group, dropped). Every part's records bit
// for bit what DeviceCellRules once a geometry and DeviceCellEnergies a part (a table of
// its own each) set, with the same lines in the same order, each part's count of points
// past the bound its own table's; a group on the space of the group before is built afresh
// (its rules line keeps no element's rules from the part before). The next part's cells
// are formed before a group's energies (cells_of is called in the parts' order). Returns
// per part its cells' boundary wedges and its count of points past the bound (summed over
// the ranks), and the number of rule builds; and this process's streams' blocks (summed
// over the groups), the most bytes of rules one block held and the most of one element
// (what the serving held beyond its sums: read by the unit cases alone). Collective.
struct PotentialDeviceCellCounts
{
  std::vector<std::int64_t> boundary_wedges, points_past_bound;
  std::size_t rule_builds = 0;
  std::size_t blocks = 0, block_bytes = 0, element_bytes = 0;
};
PotentialDeviceCellCounts
PotentialDeviceCellEnergies(MPI_Comm comm,
                            std::span<const mfem::ParGridFunction *const> potentials,
                            const std::function<DeviceCells(std::size_t)> &cells_of,
                            const cutcell::Permittivity &epsilon, double to_joule,
                            std::vector<ServedRecord> &records);

namespace internal
{

// For the unit cases only: PotentialDeviceCellEnergies with each group's table of
// gradients of table_bytes (the product's: cutcell::kCellIntegrandTableBytes), by the same
// body.
PotentialDeviceCellCounts PotentialDeviceCellEnergiesOnTables(
    MPI_Comm comm, std::span<const mfem::ParGridFunction *const> potentials,
    const std::function<DeviceCells(std::size_t)> &cells_of,
    const cutcell::Permittivity &epsilon, double to_joule,
    std::vector<ServedRecord> &records, std::size_t table_bytes);

}  // namespace internal

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_DEVICE_HPP
