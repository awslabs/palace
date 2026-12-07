// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <vector>
#include <mpi.h>
#include "models/identificationv2field.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2walk.hpp"

namespace mfem
{

class ParGridFunction;
class ParMesh;

}  // namespace mfem

namespace palace::identv2
{

//
// THE ENERGIES OF THE SERVING (lane idv2-wire, commit W3; contract 3.1, 5): after the
// solve, all field parts in one batch, each rank serves the stored-model owners of its
// block: the candidate taken, its frame checked, its sub-slots assigned, its wall located,
// walked and projected in chunks, its groups read, its amplitudes and energies formed.
// The run-time words DRIVE and SLOTS (once a mesh) and CONDUCTORS (per field part) send an
// owner to the fallback of its own station runs.
//

// THE WALK'S CHUNK (contract 2: never a chip's placed walls at once): a rank walks its
// block's applied placements in consecutive chunks of at most this many stored triangles
// (a larger placement is a chunk of its own); every rank makes as many walk calls as the
// rank with the most chunks (empty blocks elsewhere).
inline constexpr std::int64_t kServingTriangleBudget = 1000000;

// The run-time words of the fallback (contract 4, 5; design note 8.4, 19.9, 21), beside
// application.hpp's kSubSlotRefusalReason (SLOTS).
inline constexpr const char *kDriveWord = "DRIVE";
inline constexpr const char *kConductorsWord = "CONDUCTORS";

// The serving's settings of one mesh: the matching tolerance t (um, the sub-slots' bound:
// kMatchingToleranceR R), um to the mesh's unit, the walk's settings (mesh units), the
// chunk's budget.
struct ServingSettings
{
  double t_um = 0.0;
  double length_scale = 1.0;
  WalkSettings walk;
  std::int64_t triangle_budget = kServingTriangleBudget;
};

// ONE APPLIED PLACEMENT AT ONE FIELD PART: the group potentials (V_ref first; CONDUCTORS:
// `groups.conductors`, no amplitudes and no energies at this part), the amplitudes a =
// (alpha, beta) in the stored row order and the energies over the owned sub-slots per Type
// (OwnedSlotEnergies's order of record). The load is not kept.
struct PlacementField
{
  GroupPotentials groups;
  std::vector<double> amplitudes;
  std::vector<TypeEnergy> energies;
};

// ONE PLACEMENT OF A RANK'S BLOCK AFTER THE SERVING: `by` kStoredModel (applied: one record
// a field part), kSectionDrive or kSectionSlots (the run-time fallback, `word` DRIVE or
// SLOTS) or kRaw (no candidate passes: `word` the pass-over's NOT-BUILT or STAMP); the
// passed-over candidates' words in rank; `drive`: its vertices and rule points held by
// none (or a rule point twice).
struct PlacementServing
{
  ServedBy by = ServedBy::kStoredModel;
  std::string word;
  std::vector<std::string> passed_over;
  std::size_t drive = 0;
  std::vector<PlacementField> fields;
};

// THE TAKING OF ONE OWNER'S MODEL (contract 3.1; ruling P6-R24), not collective: its
// candidates in rank, each by its own member placement, read through ServeCandidates one
// at a time (held: read once, kept); the first that passes is taken (`sp.taken`), its frame
// composed again against the lookup's (ServedFrameDiffers: a defect, std::logic_error), its
// sub-slots assigned on its mapped stretch (AssignSubSlots on each polyline at t_um, the
// slots united in their order: `sp.sub_slots`, `uncovered` summed, `excess` the largest a
// side). Sets `out` by, word and passed_over: SLOTS where no sub-slot is assigned or an
// EXCESS exceeds kSubSlotEndBound t (UNCOVERED alone is OWN-STRETCH, ruling P7-R72).
void TakeStoredModel(ServedPlacement &sp, HeldEntries &held, const fs::path &store,
                     const StoreIndex &index, const StoreReadOptions &options, double t_um,
                     PlacementServing &out);

// THE STORED MODELS OF A RANK'S BLOCK (contract 3.1, 5; design note 19.4, 19.5): each
// placement taken (TakeStoredModel; a defect on any rank stops every rank, named); the
// applied ones walked in chunks (LocatePlacedWalls, WalkPlacedWalls, ProjectPlacedWalls,
// EvaluatePlacedVertices); DRIVE; per field part the groups (ReadGroupPotentials at
// `excitation`, the part's largest potential), the amplitudes (ProjectWallLoad) and the
// energies (OwnedSlotEnergies on the sub-slots). One record a placement of `block`, in its
// order. Scalar fields. Collective.
std::vector<PlacementServing>
ServeStoredModels(mfem::ParMesh &mesh, std::vector<ServedPlacement> &block,
                  HeldEntries &held, const fs::path &store, const StoreIndex &index,
                  const StoreReadOptions &options,
                  std::span<const mfem::ParGridFunction *const> fields,
                  std::span<const double> excitation, const ServingSettings &settings);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SERVING_ENERGIES_HPP
