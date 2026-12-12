// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_DEVICE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_DEVICE_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>
#include <mpi.h>
#include "models/cutcellrule.hpp"
#include "models/identificationv2servingcells.hpp"

namespace mfem
{
class ParFiniteElementSpace;
}  // namespace mfem

namespace palace::identv2
{

// THE DEVICE PIECES (lane idv2-wire, W5b; contract 3.3; WR-R2 Q5 (A)): the device's own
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
};
// `wanted` (PROTOTYPE, class one: a rank's own pieces): empty: every segment, as before;
// else one flag a P4 segment: pieces only of the wanted segments, in the whole list's
// order, each the whole list's piece bit for bit (a piece reads its own segment, its
// chain's cuts and its cover's cuts, which are formed from every segment as before); a
// site only where every adjacent segment the whole list gives it is wanted (its in / out
// pieces are then the whole list's; indices are this list's), else dropped. `grid`
// (PROTOTYPE, class one): the candidate grid the sites' owners are found on (the batch's:
// ServingSegmentGrid with this `wanted`); none: a grid over all segments, as before.
DevicePieces DevicePiecesOf(const owners::BroadcastGeometry &geometry,
                            const CellClassTable &table, const HandOver &handover,
                            std::span<const std::int64_t> owner_row,
                            const CellClassifier &classify, double to_um,
                            std::span<const std::uint8_t> wanted = {},
                            const owners::SegmentGrid *grid = nullptr);
// THE SEGMENTS A RANK'S ELEMENTS CAN REACH (PROTOTYPE, class one): one flag a P4 segment:
// 1 iff its box lies, in every coordinate, within the cut-cell rule's reach of the rank's
// element box (cutcell::ElementsReachOf with the radius R, the tie tolerance delta and a
// scale no smaller than any list's cut from these segments) plus a slack of 1e-6 of that
// scale: a piece's end computed along its segment leaves the segment's box by round-off
// only, so every rule segment and point site the rule's builder can take for a local
// element comes from a flagged segment. The root passes no flags (its list is the whole).
std::vector<std::uint8_t> DeviceSegmentsWanted(const owners::BroadcastGeometry &geometry,
                                               const mfem::ParMesh &mesh);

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
// holds; std::logic_error: a class naming a record outside record_served.
struct DeviceCells
{
  std::vector<cutcell::Segment> segments;
  std::vector<int> slots;
  std::vector<std::int64_t> record;
  std::int64_t boundary_wedges = 0;
  double radius = 0.0, tie_tolerance = 0.0;
  double scale = 0.0;  // the whole list's (cutcell::SegmentsScale); 0: this is the whole
};
DeviceCells DeviceCellsAt(const DevicePieces &pieces, const CellClassifier &classify,
                          const CellClassTable &table,
                          std::span<const std::uint8_t> record_served, std::size_t f);
// A PART'S CELLS CUT TO A RANK TAKE WHAT IS THE WHOLE LIST'S FROM THE ROOT (PROTOTYPE,
// class one; collective): the root's cells are the whole list's (its pieces were formed
// with every segment wanted); its slots, record and the whole list's scale replace every
// other rank's own (a rank's used slots are a subset: the per-slot sums over the ranks go
// by the slot's position in the whole list's); boundary_wedges stays the rank's (read on
// the root alone). dim: the mesh's space dimension (the builder's scale reads that many
// coordinates). std::logic_error on every rank: the root's slots and records differ.
void ShareWholeDeviceCells(MPI_Comm comm, DeviceCells &cells, int dim);

// TWO PARTS' CELLS ARE THE SAME (ruling WR-R33 (2)) when their radius, tie tolerance and
// segments' end points are equal bit for bit and their slots (the segments' and the wanted,
// a part's own records' numbers) are equal once each is replaced by its rank among that
// part's slot values: the cut cell reads a slot only by == and min, so the rules and the
// energies are the same wanted slot for wanted slot (the i-th of each).
bool SameCellGeometry(const DeviceCells &a, const DeviceCells &b);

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
// and on average). Collective.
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
// root's); its stage line. Collective.
void DeviceCellEnergies(const cutcell::PartitionCellRules &rules,
                        const mfem::ParFiniteElementSpace &fespace,
                        const cutcell::CellIntegrand &q,
                        const cutcell::Permittivity &epsilon,
                        const std::vector<std::int64_t> &record, double to_joule,
                        std::size_t f, std::vector<ServedRecord> &records);

// THE DEVICE CELLS' ENERGIES OF THE FIELDS OF ONE GEOMETRY, THE RULES NEVER HELD (a memory
// law; no value depends on it): the fields f0, f0 + 1, .. (one integrand q[i] and one slot
// records list record[i] each: DeviceCells::record of field f0 + i) whose cells are
// `cells` (SameCellGeometry) on one space: what DeviceCellRules(fespace, cells, f0) once
// and DeviceCellEnergies(rules, fespace, q[i], epsilon, record[i], to_joule, f0 + i,
// records) for each i set, BIT FOR BIT, by cutcell::StreamPartitionCellEnergies: each
// element's rules are built, read by every field's sums and dropped. The same refusals
// (every field's, before the build); a throw of the build or of an integrand on any rank
// is told on every rank (StopOnAnyRank) before the fields' reductions. One stage line (the
// build's counts; the build's and the energies' seconds at most and on average).
// Collective. `given` (none, or one a q: cutcell::GivenIntegrand): the elements a rank
// gives to helping ranks are integrated there and their VALUES come back (the same bits:
// StreamPartitionCellEnergiesLevelled); none: their rules' points come back.
void DeviceCellEnergiesStreamed(
    const mfem::ParFiniteElementSpace &fespace, std::span<const cutcell::CellIntegrand> q,
    const cutcell::Permittivity &epsilon, const DeviceCells &cells,
    std::span<const std::vector<std::int64_t>> record, double to_joule, std::size_t f0,
    std::vector<ServedRecord> &records, bool axisymmetric = false,
    std::span<const cutcell::GivenIntegrand> given = {});

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_DEVICE_HPP
