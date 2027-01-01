// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_DEVICE_STAGE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_DEVICE_STAGE_HPP

#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "models/identificationv2claims.hpp"
#include "models/identificationv2conductors.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2items.hpp"
#include "models/identificationv2kept.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2p3btypes.hpp"
#include "models/identificationv2sections.hpp"
#include "models/identificationv2statement.hpp"
#include "models/identificationv2stationlist.hpp"

namespace palace
{
class IoData;
}  // namespace palace

namespace palace::identv2
{

//
// PACKAGE P3b's STAGE ON THE ROOT (design note 2, 12, 13; commit 7): after P3's provider
// map, from P1's classification and chains, P1's one gather of the boundary triangles
// (ruling P3B-R38 (2)), P2's statement (its readings, its scale 1.9 / R) and P3's layer
// extents, it makes the device's metal and conductors, what the root keeps of the device
// and the one index over it, the items and the images, the claims, the section test and
// the homes, the wall faces and the station lists. Nothing calls it with the switch off.
//

// WHERE ON THE READING A KEPT ARCLENGTH LIES: the inverse of P2's map KeptPositionAt (one
// map, P2-R39): t (kept arclength, the classification's units) on kept segment j at
// fraction (t - s[j]) / length[j] reads q = kept_s[j] + fraction (kept_s[j + 1] -
// kept_s[j]) (a loop's last segment ends at T), in statement um (P2's reading units; a
// list's t0_r is q / scale). A loop reads t modulo the kept length and keeps the turn (a
// claim wrapping the start, t < 0, reads q - T); an open chain's t is clipped to its ends.
// The segment of t: the last one starting at or before it (a node takes the segment that
// starts there).
double ReadingOfKept(const KeptPolyline &kept, std::span<const double> kept_s, double T,
                     double t);

// The stage's inputs. layer_extent: P3's ProviderLayers.extent divided by the scale (the
// classification's units); permittivity: the principal values of a material (its index in
// the configuration's Domains.Materials, P1's material); box: the bounding box of the
// classification's nodes (x-, x+, y-, y+, z-, z+).
struct DeviceStageInput
{
  const EdgeClassification *classification = nullptr;
  const ChainSet *chains = nullptr;
  const StatementStageResult *statement = nullptr;
  const BoundaryTriangles *gathered = nullptr;
  std::vector<std::array<double, 2>> layer_extent;
  std::map<int, BoundaryMaterial> materials;
  std::map<int, std::uint8_t> outer_class;
  std::function<std::array<double, 3>(int)> permittivity;
  std::array<double, 6> box{};
  double R = 0.0, X = 0.0;
  // The root's spread (identificationv2spread.hpp; null: this rank answers alone).
  const RootSpread *spread = nullptr;
};
// The configuration's part of the input (note 4.5): the materials, the outer classes and
// the permittivity of every material of iodata; box from the classification's nodes.
DeviceStageInput DeviceStageInputOf(const IoData &iodata, const EdgeClassification &c,
                                    const ChainSet &chains,
                                    const StatementStageResult &statement,
                                    const BoundaryTriangles &gathered,
                                    std::span<const std::array<double, 2>> extent_um,
                                    double R, double X);
std::array<double, 6> NodeBox(const EdgeClassification &c);

// The stage's result: every list it hands (note 12) and what it counts and prints. The
// index points into metal and device: the result is filled in place and never copied or
// moved.
struct DeviceStageResult
{
  DeviceStageResult() = default;
  DeviceStageResult(const DeviceStageResult &) = delete;
  DeviceStageResult &operator=(const DeviceStageResult &) = delete;
  DeviceMetal metal;
  KeptDevice device;
  KeptIndex index;
  std::vector<KeptPolyline> kept;
  ItemBuild build;
  ImageSet images;
  OuterFaceCensus census;
  SectionTest test;
  ClaimSet claims;
  SectionHomes homes;
  WallFaceSet walls;
  StationLists stations;
  StationCheck check;
  std::string coincident_note;
  std::int64_t layer_ties = 0;
  double seconds = 0.0;
  // The seconds of each unit of the stage, in its order (P3B-R44 (1): the profile).
  std::vector<std::pair<std::string, double>> unit_seconds;
  // The units read over the ranks (SpreadOwnChainCuts, SpreadNearTester): K2's own rows and
  // the near tests' member triangles, and of them those answered on other ranks (0 where a
  // unit was read on the root: one rank, or a call that did not complete).
  std::int64_t own_rows = 0, own_rows_read = 0, near_members = 0, near_members_read = 0;
};
void RunDeviceStage(const DeviceStageInput &in, DeviceStageResult &out);

// K2'S CUTS OVER THE RANKS (OwnChainCuts' answer): the own rows (IsOwnPart) by chain in row
// order, in pieces of at most a fair share ceil(own rows / answering ranks), each item its
// chain's kept polyline once and its rows (piece, part, lo, hi); OwnRowCutsOf of each row
// by the kernel kOwnRowCuts on ranks 1 .. P - 1 (the root keeps none), in calls of at most
// kSpreadCallBytes of items (and one item); the cuts assembled in row order as OwnChainCuts
// does. read: the own rows answered on other ranks. A call that does not complete raises.
OwnCuts SpreadOwnChainCuts(const RootSpread &spread, const std::vector<GammaPiece> &pieces,
                           const std::vector<KeptPolyline> &kept, const ItemBuild &build,
                           const PartIntervals &segment, double D, double tau_id,
                           std::int64_t &read);

// THE NEAR TESTS OVER THE RANKS (a NearTester for AddFaceItems and FacingFaces): a list's
// members in groups of at most a fair share ceil(members / answering ranks) by median
// splits of their first vertices (the grouping decides no answer), each item its triangles
// and the tree's leaves meeting the union of their NearBox (every leaf the tree reaches for
// one of them); NearAmongLeaves of each by the kernel kNearTriangles on ranks 1 .. P - 1,
// in calls as above; the flags placed by triangle. A call that does not complete: nothing
// returned (the list's own loop reads it), counted in `members` only.
struct NearSpreadCount
{
  std::int64_t members = 0, read = 0;
};
NearTester SpreadNearTester(const RootSpread &spread, NearSpreadCount &count);

// THE FINDINGS' CLAIMS FLAGGED (P3B-R55 (2), R56; erratum E17), the stage's last step:
// every claim a finding of the station check names carries STATION-CHECK (a later serving
// step leaves it raw and counts it by cause), EVERY claim where a finding names no row
// (MINORS-OWED 81), and OPEN-FACE where one of its stations (S.claim, S.x) has an open
// outer face within a.
void FlagCheckedClaims(const StationCheck &check, const StationList &S,
                       const KeptIndex &index, const KeptDevice &device, double a,
                       ClaimSet &claims);

// THE CHECK-RESTORE AFTER AN ADAPTIVE ROUND (note 13.5; spec ruling R17 (C)): the stage's
// front (the metal and conductors, what the root keeps, the kept polylines, the items) on
// the round's input, compared with the start's: the kept nodes bit for bit, the conductors
// by name and the items by kind, plane and extent within tau_id (as sets). Equal: the
// start's images, claims, section test, homes, walls and stations are restored into out;
// else the rest of the stage runs on the round's input. Returns the named line of either.
std::string CheckRestoreDeviceStage(const DeviceStageInput &in,
                                    const DeviceStageResult &start, DeviceStageResult &out);

// The stage's printed lines (note 7.3, 5.2, 13.3): the outer faces, the conductors, the
// claims, the homes and the stations with the stage's seconds.
std::string DeviceStageLines(const DeviceStageResult &r, double um_per_unit);

// What the stage adds to the pass's directory (commit 7): DeviceListFiles's files and the
// directory of the station files (note 11.8).
inline constexpr std::array<std::string_view, 32> kDeviceDumpFileNames = {
    "ClaimSet.chain.npy",
    "ClaimSet.t0_k.npy",
    "ClaimSet.t1_k.npy",
    "ClaimSet.t0_r.npy",
    "ClaimSet.t1_r.npy",
    "ClaimSet.section.npy",
    "ClaimSet.reasons.npy",
    "ClaimSet.first.npy",
    "ClaimSet.flags.npy",
    "SectionHomes.span_off.npy",
    "SectionHomes.span_chain.npy",
    "SectionHomes.span_xi0.npy",
    "SectionHomes.span_xi1.npy",
    "SectionHomes.claim_off.npy",
    "SectionHomes.claim.npy",
    "SectionHomes.flags.npy",
    "SectionHomes.entry_off.npy",
    "SectionHomes.entry.npy",
    "SectionHomes.band_off.npy",
    "SectionHomes.band.npy",
    "SectionHomes.varying.npy",
    "SectionHomes.facing_off.npy",
    "SectionHomes.facing.npy",
    "DeviceConductors.conductor_of_triangle.npy",
    "DeviceConductors.conductor_of_subedge.npy",
    "DeviceConductors.conductor_of_node.npy",
    "DeviceConductors.conductor_of_piece.npy",
    "DeviceConductors.name.npy",
    "DeviceConductors.alone.npy",
    "KeptDevice.outer_class.npy",
    "KeptDevice.layer.npy",
    "stations"};

// A STAGE'S NAMED STOP AT THE SEAM (MINORS-OWED 27): stage() is run; an exception from it
// becomes the returned text 'IDENTIFICATION v2 STOP in <name>: <what>' (empty: none), with
// which the seam stops every process once the earlier stages' files are written.
std::string StageStopText(std::string_view name, const std::function<void()> &stage);

// W-78-7: the sha256 of the configuration's mesh file (Model.Mesh) as read; empty for a
// mesh made in memory (no file). Also identification v2's preflight's (P6, note 11.1).
std::string MeshFileSha256(const std::string &path);

// THE STAGE AT THE SEAM (note 13; commit 7), on the root after P3's map: the input from the
// pass's classification (after the folds), its chains and statement, P1's gather and P3's
// layer extents (statement um); the stage; its lines into lines; its files, DeviceListFiles
// into files and StationFiles (for 'stations/') into station_files, in mesh units (the
// lengths times iodata's mesh length scale, W-78-9), with the facts t_R, a_R, the mesh
// file's sha256 (W-78-7) and the digest of the .npy files already in files (W-78-8).
// Returns StageStopText's text: on a stop nothing is merged and lines stays empty. r: the
// stage's result, held by the caller (package P5's stage reads it).
std::string DeviceStageOnRoot(const IoData &iodata, const EdgeStageResult &stage,
                              const ChainSet &chains, const StatementStageResult &statement,
                              std::span<const std::array<double, 2>> extent_um,
                              DeviceStageResult &r,
                              std::map<std::string, std::string> &files,
                              std::map<std::string, std::string> &station_files,
                              std::string &lines, const RootSpread *spread = nullptr);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_DEVICE_STAGE_HPP
