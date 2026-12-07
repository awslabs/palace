// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "models/identificationv2field.hpp"
#include "models/identificationv2handover.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2wiring.hpp"

namespace palace::identv2
{

// THE SERVING OF A VERSION-4 LIBRARY (lane idv2-wire, CONTRACT-WIRING.md; rulings WR-R1,
// WR-R2). These declarations are the interface the Maxwell form reads too (WR-R2 (b)):
// they change only by a ruling.

// THE HELD ROUTE (contract 2): what the seam of a Version-4 run keeps for the serving
// after the solve. On every rank: the store, the kind of run, the hand-over with its
// owners' OwnerList rows, the index's build names by entry index (LookupCandidate::entry
// indexes them) and the hand-over's serialized size. On the root only (null elsewhere):
// the wiring's root (the handed owners with their problems, spans and owned stretches, the
// handed stations, the kept chains, the sheets) and P4's root input, from which the owner
// cells are cut again after the solve (WR-R2 Q2: the seam's own run stays).
struct ServingRoute
{
  std::filesystem::path store;
  StoreRunKind run = StoreRunKind::kElectrostatic;
  HandOver handover;
  std::vector<std::int64_t> owner_row;
  std::vector<std::string> builds;
  std::size_t handover_bytes = 0;
  std::unique_ptr<WiringRoot> root;
  std::unique_ptr<owners::OwnerCellsRootInput> cells_input;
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
  kRaw = 6                 // raw: its thin energy kept, counted by its word
};
inline constexpr std::size_t kServedByCount = 7;

// One field part: an electrostatic excitation's potential (part 0); a Maxwell field's real
// (0) or imaginary (1) part of one mode or frequency (the Maxwell form's).
struct FieldPart
{
  std::int32_t field = 0;
  std::uint8_t part = 0;
};

// The Types in their order of record.
inline constexpr std::size_t kServedTypes = 3;  // SA, MS, MA

// THE SERVING PLAN (contract 1 S7; made on the root from the held route, broadcast): per
// owner served by a stored 3D model its placement (the member's reading frame, the
// candidate taken, the owned sub-slots assigned on its mapped own stretch); per station
// run that serves its stretch (ApplySectionsAtStations' input) and the cause it serves by;
// the wedge nodes of the owners served by sections (raw, WEDGE).
struct ServedPlacement
{
  std::int64_t owner = -1;  // the hand-over's owner index (canonical order)
  Placement placement;
  PlacedFrame placed;  // = the candidate's, re-composed and asserted equal
  std::vector<int> sub_slots;
  std::array<double, 2> uncovered = {0.0, 0.0}, excess = {0.0, 0.0};  // um, per end
};
struct ServedStretch
{
  std::int64_t owner = -1;  // the hand-over's owner index; -1: a section home's run
  std::int64_t run = -1;    // its index in HandOver::runs
  ServedBy by = ServedBy::kSectionOwner;
  SectionStretch stretch;
};
struct ServingPlan
{
  std::vector<ServedPlacement> placements;
  std::vector<ServedStretch> stretches;
  std::vector<WedgeNode> wedge;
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

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_HPP
