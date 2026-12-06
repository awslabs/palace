// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SPLIT_STAGE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SPLIT_STAGE_HPP

#include <array>
#include <cstdint>
#include <map>
#include <string>
#include <string_view>
#include <vector>
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2kept.hpp"
#include "models/identificationv2provider.hpp"
#include "models/identificationv2split.hpp"
#include "models/identificationv2statement.hpp"

namespace palace
{
class IoData;
}  // namespace palace

namespace palace::identv2
{

//
// PACKAGE P5's STAGE ON THE ROOT (design note version 5, 2.1, 7.4, 7.5, 14 (commit 6);
// rulings P5-R32, R33): after P3b's device stage, from P1's classification and chains, P2's
// statement, P3's map and layers and P3b's lists, the split (X1-X4, X6), THE ONE OWNER LIST
// (7.1) and the cut problems (6.1), its summary line and its dump. NOTHING IS SERVED BY IT
// (the application is package P7's). Nothing calls it with the switch off.
//

// The split's inputs as the stage forms them, in the classification's units. Per P1 chain
// its SplitChain: P1's kept nodes; P2's kept_s / scale and, on a loop, its length T / scale
// appended (P3b's own conversion of ClaimSet.t0_r); P3's layer; a10 = 0, P1's provisional
// start (the note's C2 fallback until A10 lands); P1's n_metal of the first kept segment's
// sub-edge; the sub-edge under each kept segment, piece[kept[k]]. Per chain its members
// (P2's clusters, a and b / scale); one CornerMember per P3 member with an arm record (ga,
// gb, mL, mR / scale); per layer its least z (P3's extent / scale); the parameters at R and
// X; to_um the um of one classification unit.
struct SplitStageInput
{
  const EdgeClassification *classification = nullptr;
  const ChainSet *chain_set = nullptr;
  const DeviceStageResult *device = nullptr;
  std::vector<split::SplitChain> chains;
  std::vector<split::ChainMembers> members;
  std::vector<split::CornerMember> corners;
  std::vector<double> layer_z;
  split::SplitParams params;
  double to_um = 0.0;
};
SplitStageInput SplitStageInputOf(const EdgeClassification &c, const ChainSet &chains,
                                  const StatementStageResult &statement,
                                  const ProviderStageResult &provider,
                                  const DeviceStageResult &device, double R, double X,
                                  double to_um);

// THE BOX QUERY AS P5 ASKS IT (note 2.3, 3.6 (g); ruling P5-R33 (C1)): P3b's
// QueryMetalInBox on the query's plan box and layers, and, when z_lo and z_hi are set
// (Q18), the OUTER triangles (KeptDevice.outer_class not 0) of every layer whose plan
// projection meets the plan box (P3b's PlanMeetsBox) and whose z range meets [z_lo, z_hi],
// sorted by id, read through P3b's one index.
split::MetalInBox SplitMetalInBox(const KeptIndex &index, const KeptDevice &device,
                                  const split::MetalInBoxQuery &query);

// W36: the kept segments of P1's chains whose raw pieces lie on two conductors (ids >= 0;
// kept segment k holds the raw pieces kept[k] .. kept[k + 1] - 1, a loop's last the pieces
// from kept[n - 1] to the chain's end and from 0 to kept[0] - 1).
std::int64_t TwoPiecesSegments(const ChainSet &chains, const DeviceConductors &d);

// What the stage counts beside its lists (note 7.4; P5-R32, R33): lengths in the
// classification's units, the largest region's edge and the maxima in R by the line.
// flagged: the claims carrying STATION-CHECK (of them open_face with OPEN-FACE), their kept
// length, the owners made raw by them (OwnerList.flags bit 3) and the length of those
// owners beyond the flagged claims (collateral). two_pieces: kept segments whose raw pieces
// lie on two conductors (W36); image_t2: T2 members within a_drive of an image segment of
// P3b's ImageSet (W33: base 13's X2 would block them).
struct SplitStageCounts
{
  // By family (0 windows, 1 corner cuts): W1 by edge, W1 by area, JGAP, OWN-COUNT
  // refusals and LEAVES-DEVICE cuts.
  std::array<std::int64_t, 2> w1_edge{}, w1_area{}, jgap{}, refused{}, leaves_device{};
  std::int64_t stretches = 0, regions = 0, t1 = 0, t2 = 0, t3 = 0, t4 = 0, t5 = 0;
  std::int64_t halved = 0, cond_none = 0, two_pieces = 0, image_t2 = 0;
  std::int64_t flagged = 0, open_face = 0, raw_owners = 0;
  std::int64_t metal_side_reversed = 0;  // CutProblem.metal_side_reversed summed
  // THE PLAN SIDE (P5-R41, R42): chains OFF-PLANE, UNDECIDED, of them with pieces of both
  // sides; owners raw by OFF-PLANE and by METAL-SIDE-UNDECIDED and their length, [0] by
  // their own spans, [1] by their cut only (collateral).
  std::int64_t off_plane_chains = 0, undecided_chains = 0, both_sides_chains = 0;
  std::array<std::int64_t, 2> off_plane_owners{}, undecided_owners{};
  std::array<double, 2> off_plane_length{}, undecided_length{};
  double largest_region = 0.0, t5_length = 0.0, max_diameter = 0.0, max_arclength = 0.0;
  double max_e_in = 0.0, flagged_length = 0.0, collateral = 0.0;
};
struct SplitStageResult
{
  split::SplitOutcome split;
  split::SplitOwners owners;
  std::vector<split::CutProblem> problems;
  SplitStageCounts counts;
  double seconds = 0.0;
  long high_water_before = 0, high_water_after = 0;
};
void RunSplitStage(const SplitStageInput &in, SplitStageResult &out);

// The stage's one summary line (note 7.4), lengths in R (R in the classification's units).
std::string SplitStageLine(const SplitStageResult &r, double R);

// THE DUMP (note 7.5): LIST OwnerList field by field ('OwnerList.<field>.npy'), the cut
// problems as a struct of arrays with CSR offsets ('CutProblem.<field>.npy': S's polylines
// by s_off and s_point_off, the pieces A, B, lab, cond by piece_off, OWN by own_off, the
// LEAVES-DEVICE faces by truncation_off; arm = ga, gb, arm_l, arm_r; cls an index into the
// manifest's names, -1 none) and the manifest split.json (the rule's stamp, sec. 10's
// constants, the factor to um, the counts of SplitStageCounts). Lengths and positions in
// mesh units (the classification's units times k; a -1 off its tier stays -1). No seconds
// and no bytes: they go to stage.json.
inline constexpr std::array<std::string_view, 51> kSplitDumpFileNames = {
    "OwnerList.tier.npy",
    "OwnerList.owner_id.npy",
    "OwnerList.span_off.npy",
    "OwnerList.span_chain.npy",
    "OwnerList.span_xi0.npy",
    "OwnerList.span_xi1.npy",
    "OwnerList.prov_off.npy",
    "OwnerList.prov.npy",
    "OwnerList.reason.npy",
    "OwnerList.flags.npy",
    "OwnerList.entry_off.npy",
    "OwnerList.entry.npy",
    "OwnerList.band_off.npy",
    "OwnerList.band.npy",
    "OwnerList.varying.npy",
    "OwnerList.facing_off.npy",
    "OwnerList.facing.npy",
    "OwnerList.region.npy",
    "OwnerList.e_in.npy",
    "OwnerList.l_cap.npy",
    "OwnerList.diameter.npy",
    "OwnerList.arclength.npy",
    "CutProblem.family.npy",
    "CutProblem.owner.npy",
    "CutProblem.member.npy",
    "CutProblem.s_off.npy",
    "CutProblem.s_point_off.npy",
    "CutProblem.s_point.npy",
    "CutProblem.z0.npy",
    "CutProblem.zf.npy",
    "CutProblem.dz_R.npy",
    "CutProblem.piece_off.npy",
    "CutProblem.a.npy",
    "CutProblem.b.npy",
    "CutProblem.lab.npy",
    "CutProblem.cond.npy",
    "CutProblem.own_off.npy",
    "CutProblem.own.npy",
    "CutProblem.refused.npy",
    "CutProblem.leaves_device.npy",
    "CutProblem.truncation_off.npy",
    "CutProblem.truncation_triangle.npy",
    "CutProblem.truncation_class.npy",
    "CutProblem.w1.npy",
    "CutProblem.jgap.npy",
    "CutProblem.halved.npy",
    "CutProblem.e_in.npy",
    "CutProblem.reason.npy",
    "CutProblem.arm.npy",
    "CutProblem.cls.npy",
    "split.json"};
std::map<std::string, std::string> SplitDumpFiles(const SplitStageResult &r, double R,
                                                  double k, double um_per_unit);

// THE STAGE AT THE SEAM (note 2.1, 14 commit 6): on the root after P3b's device stage, from
// the pass's classification (after the folds), its chains, P2's statement, P3's result and
// P3b's result; the input, the stage, its line into lines, its files (SplitDumpFiles in
// mesh units, k = iodata's mesh length scale) merged into files, its seconds and the root's
// high-water marks as the key "split" of files' stage.json. Returns StageStopText's text:
// on a stop nothing is merged and lines stays empty. held_input, held: the stage's input
// and result, for package P4's owner cells after it and package P6's preflight and wiring
// (their readers; ruling P6-R109: one hand-out).
std::string SplitStageOnRoot(const IoData &iodata, const EdgeStageResult &stage,
                             const ChainSet &chains, const StatementStageResult &statement,
                             const ProviderStageResult &provider,
                             const DeviceStageResult &device,
                             std::map<std::string, std::string> &files, std::string &lines,
                             SplitStageInput &held_input, SplitStageResult &held);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SPLIT_STAGE_HPP
