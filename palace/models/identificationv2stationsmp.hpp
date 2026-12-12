// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_STATION_SMP_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_STATION_SMP_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <nlohmann/json.hpp>
#include "models/identificationv2p3btypes.hpp"
#include "models/identificationv2problems.hpp"

namespace palace::identv2
{

//
// Identification v2, package P6, lane P6a, commit a1 (5): THE STATION'S PROBLEM (design
// note 3.5; rulings P6-R76 Q1 and P6-R83). The run makes every station's section model
// problem (SMP) itself, by this C++ twin of main's sections builder
// (examples/surface_response_library/sections2d): the fold's skip and member rules
// (stations.py _skip, _member, raw_reading, canonical_heights, _steps, rates_of) and the
// canonical SMP (smp.py canonical, _sheet, owned_cell, _walls, qz, wall_cause, rate_cause,
// dumps). The same stations get a problem, by the same words in the same order, with the
// same bytes. Every operation on the way is an IEEE basic operation or a correctly rounded
// conversion, in the Python's order (contraction off): no library-defined call.
//

// What the twin reads: the device stage's lists in memory, as the station file writes them
// (a length v x length_scale, kap x (1 / length_scale): FieldArray's one product), the
// claims' flags (STATION-CHECK), the file header's R (mesh units: the skip rule's box, as
// _skip reads st.header["R"]) and the SMP's process {R (um), profile, layers, eps_sub} as
// the builder hands it (its number types kept: they are the SMP's bytes). The builder reads
// a station file in micrometres only: unit_m (one mesh unit in metres) must be 1e-6.
struct StationSmpInputs
{
  const StationList *stations = nullptr;
  const SubStretches *subs = nullptr;
  std::span<const std::uint8_t> claim_flags;  // ClaimSet.flags, by StationList.claim
  double length_scale = 1.0;
  double unit_m = 1.0e-6;
  double R_header = 0.0;
  nlohmann::json process;
};

// The fold's answer for one station. cause empty: a member, with its canonical SMP (smp,
// info dropped: what decides the model), its bytes (smp.dumps: sorted keys, separators ','
// and ':', floats by repr) and S0's SectionProblem of it (ReadSmpSectionProblem); else the
// Python's word, in its order: STATION-CHECK (the claim's kClaimStationCheck, first: the
// product's in place of check()'s REFUSED), FRAME-NZ (check()'s tests of the frame, P6-R87:
// right-handed and orthonormal, n_z +e_z or -e_z), NOT-SECTION, WEIGHT-0, TRUNC-COND,
// WALL-CURVED, WALL-SIDE, then for a station with a wall flag REFUSED:substrate_side,
// REFUSED:h_facing, WALL-NOT-STEP, WALL, WALL-FACING, WALL-FLOOR, WALL-NO-RATE, WALL-RATE,
// then the member's REFUSED:m_x_lo, REFUSED:m_relation, REFUSED:substrate_side,
// REFUSED:h_facing, REFUSED:w_seg and REFUSED:content (an SMPError of canonical; also a
// value the quantum cannot round: the Python stops there, the run counts it). weight_pm:
// the cell's length in 1-pm quanta (Stations.weight_quanta), for every station.
// effective_side (a member's; 0 otherwise): the own substrate's side along the frame's n_z,
// the record's side times the sign of n_z (raw_reading's info substrate_side, P6-R87): +1
// the section was read mirrored; the placement of a served section uses the same sign.
struct StationSmp
{
  std::string cause;
  std::int64_t weight_pm = 0;
  int effective_side = 0;
  nlohmann::json smp;
  std::string bytes;
  SectionProblem problem;
};

// The process's own check (canonical's keys, which have no default; the run's one process
// holds exactly R, profile, layers and eps_sub): std::invalid_argument naming the key.
void CheckSmpProcess(const nlohmann::json &process);

// smp.qz: x (um) rounded to the quantum q = 1e-6 um as float('%.6f' % (round(x / q) * q))
// + 0.0 (ties to even; both conversions correctly rounded). x must be finite.
double SmpQz(double x);

// Station k of in.stations; substrate_side: its own sheet's side in the station record (-1
// or +1; 0: none, refused SHEET-SIDE where the station's frame is read). Throws
// std::invalid_argument for an input error (no lists, an index or a claim beyond them, a
// process CheckSmpProcess refuses, units other than micrometres) and std::logic_error if
// the SMP made fails ReadSmpSectionProblem (an invariant). Nothing a design holds stops it.
// bytes false: the canonical text is not made (StationSmp.bytes stays empty), for a caller
// that reads the cause, the problem, the weight and the side only; the text cannot throw on
// an SMP, so every other member and every throw is the same. process_checked (a caller's
// flag over its calls with ONE unchanged in.process): where it is true the process is not
// checked again; a call that checks it and passes sets it, at the check's own place.
StationSmp StationSmpOf(const StationSmpInputs &in, std::size_t k, int substrate_side,
                        bool bytes = true, bool *process_checked = nullptr);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_STATION_SMP_HPP
