// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_HPP

#include <string_view>
#include "utils/communication.hpp"
#include "utils/configfile.hpp"

namespace palace::identv2
{

//
// Identification v2 of the surface-response correction: the geometry identification read
// from the thin-metal mesh alone (one owner per near-edge point, small library models),
// built in packages behind ONE developer switch, "IdentificationV2" in a
// response-correction block (default false; needs "Developer": true). With the switch off
// nothing of it runs and every output is the one of the identification of record.
//

// The line the root prints at the seam with the switch on. No stage of identification v2
// exists yet: the identification of record runs unchanged.
inline constexpr std::string_view kSwitchOnLine =
    "IDENTIFICATION v2: the developer switch \"IdentificationV2\" is on; this build has no "
    "stage of identification v2 yet, so the identification of record runs unchanged.\n";

// THE ONE PLACE the switch is read: true when the block sets "IdentificationV2": true (the
// parser has already refused it without "Developer": true). Called only by
// RouteIdentification, so that every stage of identification v2 and every named setting of
// it is reached through the one seam.
bool SwitchOn(const config::ElectrostaticSolverData::ResponseCorrectionData &request);

// The seam of identification v2: called once per three-dimensional identification pass, by
// the automatic matching just before the identification of record runs. With the switch on
// the root prints kSwitchOnLine; nothing else runs.
void RouteIdentification(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request, MPI_Comm comm);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_HPP
