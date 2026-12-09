// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_HPP

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2library.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

namespace mfem
{
class ParMesh;
}  // namespace mfem

namespace palace
{
class IoData;
}  // namespace palace

namespace palace::identv2
{

//
// Identification v2 of the surface-response correction: the geometry identification read
// from the thin-metal mesh alone (one owner per near-edge point, small library models),
// built in packages behind ONE developer switch, "IdentificationV2" in a
// response-correction block (default false; needs "Developer": true). With the switch off
// nothing of it runs and every output is the one of the identification of record.
//

// The line the root prints at the seam with the switch on: the stages of identification v2
// run as diagnostics (they print and dump), the identification of record runs unchanged,
// an electrostatic run with a Version-4 library also serves the route's own corrected
// participations (over E_cons at fixed trace; DO-NOT-USE until the route's resolution
// word), and a named stop of version 2 ends the run.
inline constexpr std::string_view kSwitchOnLine =
    "IDENTIFICATION v2: the developer switch \"IdentificationV2\" is on; its stages run as "
    "diagnostics, and the identification of record runs unchanged; an electrostatic run "
    "with a Version-4 library also serves the route's own corrected surface participations "
    "(p corrected = U_T / E_cons at fixed trace; its rows DO-NOT-USE until the route's "
    "resolution word); a named stop of version 2 ends the run.\n";

// A named setting (design note 4.6): the matching radius of the library of record in um,
// 1.9, used where no library gives one (tests of the stages without a library).
inline constexpr double kMatchingRadiusWithoutLibraryMicrometres = 1.9;

// THE PROCESS AS THE LIBRARY INDEX STATES IT (rulings P6-R93, P6-R98), handed to the seam
// in one piece: R, its matching radius in Palace's nondimensional units (the reader's
// derived radius; 0: no library), R_um its MatchingRadius AS READ (0: none), Fabrication's
// five numbers AS READ (MetalThickness, OveretchDepth, SidewallAngle, TopRoundingRadius,
// BottomRoundingRadius; none: one is missing or not a number) and its LengthUnit as read
// (empty: not stated).
inline constexpr std::array<std::string_view, 5> kProfileNames = {
    "MetalThickness", "OveretchDepth", "SidewallAngle", "TopRoundingRadius",
    "BottomRoundingRadius"};
struct LibraryProcess
{
  double R = 0.0, R_um = 0.0;
  std::optional<std::array<double, 5>> profile;
  std::string length_unit;
  // A Version-4 index's Fabrication.InterfaceLayers (SA, MS, MA: Thickness, Permittivity)
  // and Fabrication.SubstratePermittivity as read (the stations' process, ruling P6-R103
  // G6; absent: one missing or not a number).
  std::optional<std::array<std::array<double, 2>, 3>> layers;
  std::optional<double> substrate_permittivity;
};

// THE MATCHING RADIUS OF A PASS (rulings P6-R93, P6-R94 (1)): R_um, in um AS THE PROCESS
// PROFILE STATES IT, is the library's (process.R_um > 0), else
// kMatchingRadiusWithoutLibraryMicrometres, handed unchanged to every writer and stamp of a
// radius. R (Palace's nondimensional units, for the geometry) is derived from it: the
// library's own (process.R > 0) or Nondimensionalize of R_um's shortest decimal shifted to
// metres (1.9 um is the literal 1.9e-6 m). R_um is never formed from R.
struct PassRadius
{
  double R = 0.0, R_um = 0.0;
};
PassRadius PassRadiusOf(const IoData &iodata, const LibraryProcess &process);

// THE ONE PLACE the switch is read: true when the block sets "IdentificationV2": true (the
// parser has already refused it without "Developer": true). Called only by the two seams,
// RouteIdentification and RouteLibrary, so that every stage of identification v2 and every
// named setting of it is reached through them.
bool SwitchOn(const config::ElectrostaticSolverData::ResponseCorrectionData &request);

// The seam of identification v2: called once per three-dimensional identification pass, by
// the automatic matching just before the identification of record runs, with the process as
// the library's index states it (LibraryProcess; {} for none). With the switch off it
// returns at once; with it on the root prints kSwitchOnLine and the edge stage runs on the
// root (package P1), printing its lines; nothing it computes reaches another output. With
// `version4` (a Version-4 library: package P6's wiring, ruling P6-R101) the lookup of the
// pass's 3D owners follows the preflight on every rank (WireLookup); a full run then stops
// by name, nothing being applied. It returns THE HELD ROUTE of a Version-4 pass (the
// hand-over on every rank; the wiring's root and P4's root input on the root: lane
// idv2-wire, WR-R2 Q2) for the serving after the solve; null otherwise.
struct Version4Run;
struct ServingRoute;
std::shared_ptr<const ServingRoute>
RouteIdentification(const config::ElectrostaticSolverData::ResponseCorrectionData &request,
                    const IoData &iodata, const mfem::ParMesh &mesh,
                    const LibraryProcess &process, const Version4Run *version4 = nullptr);

// THE SECOND SEAM, OF THE LIBRARY (package P6, design note 14.3; rulings P6-R12, P6-R47):
// called by the three readers of the response library that serve a run (the check at load
// and the two- and three-dimensional matching) as the statement before their
// ReadProcessLibrary. With the switch off it returns kRecord at once and reads nothing.
// With it on it reads ONLY the library file's top-level "Version": the integer 4 (the store
// index of identification v2, the schema page's I3) is kVersion4; any other value, or a
// file it cannot read, is kRecord, and ReadProcessLibrary serves or refuses it as it does
// today.
enum class LibraryRoute : std::uint8_t
{
  kRecord,
  kVersion4
};
LibraryRoute
RouteLibrary(const config::ElectrostaticSolverData::ResponseCorrectionData &request);

// The words of the Version-4 route where it ends on a two-dimensional mesh (P6-R25 Q19:
// version 1 serves three-dimensional meshes; the three-dimensional route's full run is
// served after its solve, lane idv2-wire W6b).
inline constexpr std::string_view kVersion4TwoDimensionalRefusal =
    "IDENTIFICATION v2: a Version-4 library (the store of identification v2) is refused on "
    "a two-dimensional mesh: identification v2 serves three-dimensional meshes only.";

// THE SEAM's NAMED STOP of package P2 (P1's form: on every process alike, its argument a
// global quantity). PERMANENT in version 1 (ruling P2-R2; design note 8.4): the class
// statement reads at the library radius 1.9 um only, |R_um / 1.9 - 1| <= 1e-12. (A chain
// off the z planes is read in its own plane's frame: ruling P2-R27 (2).)
void StopOnProfile(double R_um);

// A NAMED STOP DECIDED ON THE ROOT, on every process alike (ruling P2-R29 (1), P1's form;
// P3-R24 (C), P3-R25 (Q1)): the root's text (empty: no stop) is broadcast and every
// process stops with it by MFEM_VERIFY. The seam reaches it with the fold page's
// FoldFormStop and package P3's needle check, P1's files written first.
void StopOnRootText(MPI_Comm comm, const std::string &root_text);

struct EdgeClassification;
struct ChainSet;
struct StatementStageResult;
struct StatementDumpPoints;
struct FoldDecision;

// THE FILES OF PACKAGE P2's DUMP (design note 9.1; rulings P2-R29 (1), P2-R33, P2-R34), by
// name, in the pass's directory beside P1's: identificationv2statementdump.cpp writes
// exactly these (it checks), and the seam's unit case reads the directory against them.
inline constexpr std::array<std::string_view, 36> kStatementDumpFileNames = {
    "statement_chain_points.npy",
    "statement_chain_members.npy",
    "statement_s.npy",
    "statement_xyz.npy",
    "statement_code.npy",
    "statement_theta.npy",
    "statement_L.npy",
    "statement_nsub.npy",
    "statement_kR.npy",
    "statement_band.npy",
    "statement_mask.npy",
    "statement_coarse.npy",
    "statement_poly.npy",
    "statement_tail.npy",
    "statement_tail_cls.npy",
    "statement_member_a.npy",
    "statement_member_b.npy",
    "statement_member_t.npy",
    "statement_member_ts.npy",
    "statement_member_tt.npy",
    "statement_member_band.npy",
    "statement_member_kinds.npy",
    "statement_member_kind.npy",
    "statement_member_cls.npy",
    "statement_member_reason.npy",
    "fold_edge.npy",
    "fold_diel.npy",
    "fold_answer.npy",
    "fold_code_at_M.npy",
    "fold_kept_length.npy",
    "fold_branch_tie.npy",
    "fold_walks.npy",
    "fold_tie_bound.npy",
    "fold_kind.npy",
    "fold_after.npy",
    "fold_perimeter.json"};

// THE DUMP's POINTS of every chain read (ruling P2-R5 (b); design note 9.1;
// identificationv2statementdump.cpp): per chain in P1's order its kept nodes in walk order,
// then each member's ends a and b; per point its reading arclength s (statement um), the
// kept polyline's point at s (mesh units: x length_scale; a loop modulo its length) and
// Read's fields. A chain not read has none.
std::vector<StatementDumpPoints> StatementDumpPointsOf(const StatementStageResult &stage,
                                                       const EdgeClassification &c,
                                                       const ChainSet &chains,
                                                       double length_scale);

// THE PERIMETER TABLE AFTER THE FOLD (ruling P2-R33; design note 7.5):
// fold_perimeter.json's text, in exactly the form of P1's perimeter.json (its fields, units
// and order: one reader reads both), with the fold's two rows F (every fold, F_box among
// them) and F_box, the counts of the chains after the fold, and P1's triangle counts; X and
// R in the classification's units.
std::string FoldPerimeterFile(const FoldDecision &folds, const EdgeClassification &c,
                              const ChainSet &chains, double X, double R,
                              double length_scale);

// THE CHAINS READ WITH THE METAL ON THEIR RIGHT (ruling P2-R31 (2)): the chains whose
// metal_left is false (in a plane z = const where P1's exact z test gives C4's direction
// and P2's plane rule holds the chain planar; off the z planes, by the count in its frame);
// the statement reads them so (never reversed in P2). Printed in the stage's console block
// and recorded in stage.json.
std::int64_t StatementChainsMetalOnRight(const StatementStageResult &stage);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_HPP
