// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SERVING_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SERVING_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <span>
#include <string>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2maxwelllines.hpp"
#include "models/identificationv2maxwellruncheck.hpp"
#include "models/identificationv2maxwellsections.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2servingplacing.hpp"
#include "models/identificationv2walk.hpp"

namespace palace::identv2
{

class WalkMesh;
struct MaxwellFeet;

//
// THE STORED MODELS SERVED TO A MAXWELL FIELD (lane idv2-wire-mx, commit MX2; contract 3.1,
// 3.2; design note P7M 2.1-2.9): the held pieces of the placed walls' segments integrated
// on their cells, both parts, then read on each owner by the Maxwell array core. Not part
// of Palace's interface.
//

// A MAXWELL FIELD'S TWO PARTS on one Nedelec space (a mode, or a driven solution at one
// frequency): the real part and the imaginary part (null: a real field, its integrals 0).
struct MaxwellFieldParts
{
  const mfem::ParGridFunction *re = nullptr, *im = nullptr;
};

// THE LINE INTEGRALS OF THE HELD PIECES (the cell side; not collective): per piece of
// `pieces` (a rank's ClipVisitedLines) and field, the integral of E.dl over its [t0, t1],
// both parts: values[2 (fields x i + f) + part]. A piece's segment comes from its visit's
// placed vertices (`visits`, ordered by (owner, triangle): LineSegmentsOf), its points from
// PieceGaussPoints at LineGaussCount(p) points (p the space's largest order), each part SUM
// weight E(x) . (p1 - p0), both parts from ONE evaluation of the cell's Nedelec basis a
// point (CalcVShape; the real and imaginary local dofs dotted with it: GetVectorValue's
// arithmetic). The fields share one Nedelec space (else std::invalid_argument); a piece
// with no visit of its (owner, triangle) is a defect (std::logic_error).
std::vector<double> IntegrateLinePieces(WalkMesh &walk, std::span<const LinePiece> pieces,
                                        std::span<const WalkVisit> visits,
                                        std::span<const MaxwellFieldParts> fields,
                                        double tau);

// THE SAME VALUES WITH THE WORK LEVELLED OVER THE RANKS (collective): the line integrals
// sit where the walls are, not where the elements are. From every rank's piece count: the
// target is the mean a rank; a rank holding more than `above` targets whose cells are
// first-order Nedelec tetrahedra integrates the target itself and GIVES the rest, at most
// 2^19 pieces a round dealt over its window of the ranks below the target, each piece as
// its cell's inverse Jacobian and local dofs (once a packet) and its points; a helping
// rank runs the arithmetic the cell's rank runs (one body of code, never inlined) on the
// same numbers and sends the values back: every value has the bits IntegrateLinePieces
// gives it. THE ORDER: every packet goes out first (the giving ranks' rounds), then every
// rank integrates its own pieces and the packets it got, then the values go back a round
// at a time: a helping rank works beside the giving rank, not after it. A piece in any
// other cell stays with its rank. A throw of a rank's own work is raised after the
// rounds (the caller tells it on every rank).
inline constexpr double kLineLevelAbove = 1.25;
std::vector<double> IntegrateLinePiecesLevelled(WalkMesh &walk,
                                                std::span<const LinePiece> pieces,
                                                std::span<const WalkVisit> visits,
                                                std::span<const MaxwellFieldParts> fields,
                                                double tau, double above = kLineLevelAbove);

// The same for pieces of any segments (commit MX2b: R2.3's feet): piece i's segment is
// segment_of(i) (its ends p0, p1 are read); IntegrateLinePieces is this with its visits'
// segments. Not collective.
std::vector<double>
IntegrateSegmentPieces(mfem::ParMesh &mesh, std::span<const LinePiece> pieces,
                       std::span<const MaxwellFieldParts> fields,
                       const std::function<LineSegment(std::size_t)> &segment_of);

// A BUILD'S MAXWELL WALL, prepared once a run where a placement of it is first read: the
// load (PrepareMaxwellWall: the stored sheet flags, the sheet planes of EntrySheetPlanes:
// their refusal is the wall's, a STAMP word) and, on an accepted wall, its edges' readers
// (EdgeReaders); `planes` kept for a placement's masked load (MX2b); `runs` its contact
// runs (WallContactRuns at the matching tolerance: WM-R13), the CONTACT-SLIVER pieces read
// as free in its load (out of the pool, no anchor).
struct MaxwellHeldWall
{
  MaxwellWall wall;
  std::vector<std::vector<EdgeReader>> readers;
  std::vector<double> planes;
  std::vector<ContactRun> runs;
};
using MaxwellHeldWalls = std::map<std::string, MaxwellHeldWall>;

// ONE FIELD OF A PLACEMENT AFTER THE MAXWELL READ: the core's read (relative to A_max = 1:
// FinishMaxwellReads divides its spreads and ratio by the run's A_max) and per part the
// applied record: groups = V of that part and the field's spreads, the amplitudes
// (ProjectWallLoad on the median form's load of that part) and the energies over the owned
// sub-slots (OwnedSlotEnergies; the parts' sum = MaxwellSlotEnergies); `contact` the
// contact check's departure (WM-R12 (3): ContactRunDeparture of the readable pieces against
// V_k over the wall's largest modulus of phi - V_0); `group_departure` per group its
// largest complex modulus |phi_c - V_k| over its sheet contacts (V; the groups' spread of
// the served record, phase-free: M1 MINOR-2; FinishMaxwellReads takes it over A_max);
// `own_scale` that wall's largest modulus of phi - V_0 (V; the owner's OWN wall scale, the
// contact check's: M1 MAJOR-2 takes the reading over it, information).
struct MaxwellPlacementField
{
  MaxwellFieldRead read;
  PlacementField part[2];
  double contact = 0.0;
  std::vector<double> group_departure;
  double own_scale = 0.0;
};

// ONE PLACEMENT OF A CHUNK AFTER THE MAXWELL READ (on its owner): `refusal` the Maxwell
// load's (nothing read; a placement whose feet leave a component unanchored: its masked
// load's NO-SHARED-GROUP); `untiled` its segments that its pieces do not tile (TileSegment)
// plus its anchoring feet not tiled or not seeded (ReadMaxwellFeet): > 0 is DRIVE, nothing
// read; else one record a field. THE FEET THAT ARE NO ANCHOR, counted (ruling WM-R5):
// `feet_off_metal`, `feet_beyond_thickness`. `sliver`: its wall holds a CONTACT-SLIVER
// piece (WM-R13).
struct MaxwellPlacementRead
{
  std::string refusal;
  std::size_t untiled = 0, feet_off_metal = 0, feet_beyond_thickness = 0;
  std::vector<MaxwellPlacementField> fields;
  bool sliver = false;
  std::int64_t owner = -1;  // its placement's owner (the consumer's; M1 MAJOR-2)
};

// THE MAXWELL READ OF A WALKED CHUNK (contract 3.1 (1)-(3); collective): the visited cells'
// pieces (ClipVisitedLines on walked.visits), their integrals (IntegrateLinePieces)
// gathered on the owners with both parts of every field (GatherLinePieces); then per
// placement of the chunk on its owner: its build's wall (`walls`), the tiling, the edge
// integrals e in the stored edge order (per segment its pieces' partials, one a piece at
// its t0, by AssembleSegmentIntegrals; per edge its readers' weight x the triangle's edge
// sign x the segment's integral, in the readers' order), the read (ReadMaxwellField at
// A_max = 1), the median loads (TriangleMedianLoads per triangle of its pieces' median
// stretches; MedianLoad), the amplitudes and energies of each part, its energies a sub-slot
// (the per-entry rows' units) and its cell form's energy (OwnedCellEnergy where the build's
// cell is D-READ; else 0), the electrostatic chunk's PlacementField. R2.3'S FEET (MX2b):
// ReadMaxwellFeet on the chunk's walls (`located` its placed vertices, `feet` the run's);
// a placement with a foot that is no anchor is loaded again with those contacts masked
// (PrepareMaxwellWall's far_off) and read on that wall with the anchoring feet's
// integrals; every wall loaded with its CONTACT-SLIVER pieces read as free (WM-R13: its
// contact runs at the matching tolerance `t_um`). `placements`, `located` and
// `walked` as ServeChunk walked them (walked.offsets[p]: placement p's first triangle); a
// placement with no triangle is skipped (empty record). A defect on any rank stops every
// rank.
std::vector<MaxwellPlacementRead>
ReadMaxwellChunk(WalkMesh &walk, const std::vector<Placement> &placements,
                 const LocatedWalls &located, const WalkedWalls &walked,
                 const HeldEntries &held, MaxwellHeldWalls &walls,
                 std::span<const MaxwellFieldParts> fields, double tau,
                 const MaxwellFeet &feet, double t_um);

// THE RUN'S A_max AND THE READINGS (contract 3.2; ruling P7M-R6, R19; collective, after the
// last chunk): per field A_max = the largest entry amplitude A_e of the rank's reads, an
// exact max over ranks; each read's spreads and ratio divided by it (A_max = 0: NO-READING,
// has_reading false, the ratio and spreads 0). Returns A_max per field.
// PROTOTYPE ONLY (form V3): `booked` (empty: every read at every field): per read i and
// part at i * 2 * fields + part whether its owner is booked there (PlacingBooked::block):
// A_max is over the booked reads of a field alone, so that a field's scale does not
// depend on which other fields share its batch.
std::vector<double> FinishMaxwellReads(std::vector<MaxwellPlacementRead> &reads,
                                       std::size_t fields, MPI_Comm comm,
                                       std::span<const std::uint8_t> booked = {});

// THE 3D READS' PREMISE NUMBERS ON THE ROOT (M1 MAJOR-2 step 1, ruling WM-R57; MINORS-OWED
// 213; information, no bar): per read placement of the rank (owner >= 0) and field, in
// order, kOwnReadingWidth doubles: its owner, the field, the read's loop residual r (over
// both parts, P7M 2.9), its reading over its OWN wall scale (0 where that scale is 0) and
// its Im share; gathered on the root in rank order (empty elsewhere). Collective.
inline constexpr std::size_t kOwnReadingWidth = 5;
// PROTOTYPE ONLY (form V3): `booked` as FinishMaxwellReads': a read not booked at a field
// gives no numbers there.
std::vector<double> MaxwellOwnReadingsOnRoot(std::span<const MaxwellPlacementRead> reads,
                                             MPI_Comm comm,
                                             std::span<const std::uint8_t> booked = {});

// THE MAXWELL READING'S BAR (contract 3.2; ruling P7M-R6): a placement whose reading at a
// field exceeds 2 % of the run's A_max is CONDUCTORS at that field (both parts).
inline constexpr double kMaxwellReadingBar = 0.02;

// THE MAXWELL SERVING OF A RUN'S STORED MODELS (commit MX2; contract 3.1, 3.2; rulings
// WM-R3, P7M-R6): the state of ServeStoredModels' second consumer in a Maxwell run (no
// scalar fields; the walk's record_visits on). `feet` the run's (MX2b; null: a chunk with a
// placement to read is a defect). `reads` one a block record, `amax` per field after the
// last call. `t_um` the matching tolerance (the readable pieces' 2 t, WM-R13; set by
// ServeMaxwellEnergies); after the last call, per field on this rank: `contact_count` the
// owners CONDUCTORS by the contact check and those served whose wall holds a CONTACT-SLIVER
// (in double), `contact` the largest departure that passed and the smallest refused, and
// over the block's placements `unread_rows` the contact rows the lookup's map did not read
// and `unread_placements` the placements holding one (WM-R35; WR-R50; in double).
struct MaxwellServingState
{
  WalkMesh &walk;
  std::span<const MaxwellFieldParts> fields;
  double tau = 0.0;
  const MaxwellFeet *feet = nullptr;
  MaxwellHeldWalls walls;
  std::vector<MaxwellPlacementRead> reads;
  std::vector<double> amax;
  double t_um = 0.0;
  std::vector<std::array<double, 2>> contact_count, contact;
  double unread_rows = 0.0, unread_placements = 0.0;
  // PROTOTYPE ONLY (form V3): the batch's placing (null: every placement at every part);
  // ServeMaxwellEnergies hands it to ServeEnergies, which fills its `block`.
  PlacingBooked *placing = nullptr;
};

// The consumer (collective on every call). On a chunk: ReadMaxwellChunk on its members;
// a member the chunk's own records serve by its stored model (kStoredModel) and whose
// Maxwell load refused its wall goes to its own runs (NO-SHARED-GROUP: kSectionUnanchored)
// or raw (STAMP: any other word of the load); one with an untiled segment goes to DRIVE
// (drive += the segments); else its read is kept. After the last chunk: FinishMaxwellReads,
// then each kept member's fields = two PlacementField a field (part f = 2 field + Re / Im),
// both CONDUCTORS (no amplitudes, no energies) where the field's ratio exceeds
// kMaxwellReadingBar or its contact departure kContactRunBar (WM-R12 (3), WM-R13; the
// owners counted in `state` by cause). A DRIVE of the chunk's own (its rule points) stays
// as it is.
ChunkConsumer MaxwellChunkConsumer(MaxwellServingState &state);

// THE SERVING OF A MAXWELL RUN (commit MX4b; contract 1 S8, 3.1-3.3; rulings WM-R3, WM-R6
// Q2, WR-R10): ServeEnergies with no scalar field and two parts a field of state.fields
// (part 2 F + p: Re, Im), the walk's record_visits on and its mirror band 0 (set here):
// the 3D pass through MaxwellChunkConsumer(state), then the section pass on the same parts
// with MaxwellSectionIntegrand, its post-hook FinishMaxwellSections against the 3D pass's
// A_max (state.amax). `scales`: per field the sections' (WM-R6: the run prints the scale
// and the count). `run_checks`: this rank's per-run rows (FinishMaxwellSections's, with
// their entries: MaxwellRunEntries; WM-R23 (A)). Collective.
struct MaxwellServedEnergies
{
  ServedEnergies served;
  std::vector<MaxwellSectionScale> scales;
  std::vector<MaxwellRunCheck> run_checks;
  // THE READS' BYTES ON THIS RANK AT THE PASS'S END (M1 MAJOR-1, the stated law): the 3D
  // reads' and the station reads' vectors (capacity x element size), the per-vertex and
  // per-knot ones emptied once read: ~ fields x (placements x (5 G + 2 amplitudes + slots
  // x Types) + stations x (4 G + feet)) doubles, G an entry's groups.
  double read_bytes = 0.0;
};
MaxwellServedEnergies ServeMaxwellEnergies(mfem::ParMesh &mesh, const ServingRoute &route,
                                           const ServingPlan &plan,
                                           const StoreReadOptions &options,
                                           ServingRunSettings settings,
                                           MaxwellServingState &state);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MAXWELL_SERVING_HPP
