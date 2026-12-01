// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_HPP

#include <string_view>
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
// and a named stop of version 2 ends the run.
inline constexpr std::string_view kSwitchOnLine =
    "IDENTIFICATION v2: the developer switch \"IdentificationV2\" is on; its stages run as "
    "diagnostics only, and the identification of record runs unchanged; a named stop of "
    "version 2 ends the run.\n";

// A named setting (design note 4.6): the matching radius R of the library of record,
// 1.9 um, used where no library gives one (tests of the stages without a library).
inline constexpr double kMatchingRadiusWithoutLibraryMeters = 1.9e-6;

// THE ONE PLACE the switch is read: true when the block sets "IdentificationV2": true (the
// parser has already refused it without "Developer": true). Called only by
// RouteIdentification, so that every stage of identification v2 and every named setting of
// it is reached through the one seam.
bool SwitchOn(const config::ElectrostaticSolverData::ResponseCorrectionData &request);

// The seam of identification v2: called once per three-dimensional identification pass, by
// the automatic matching just before the identification of record runs, with the library's
// matching radius in Palace's nondimensional units (0 for none). With the switch off it
// returns at once; with it on the root prints kSwitchOnLine and the edge stage runs on the
// root (package P1), printing its lines; nothing it computes reaches another output.
void RouteIdentification(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request,
    const IoData &iodata, const mfem::ParMesh &mesh, double matching_radius);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_HPP
