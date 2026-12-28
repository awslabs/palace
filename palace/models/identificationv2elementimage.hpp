// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_ELEMENT_IMAGE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_ELEMENT_IMAGE_HPP

#include <cstdint>
#include <mpi.h>
#include <nlohmann/json.hpp>

namespace palace::identv2
{

// The serving's samples accepted by their image (ruling CN-R48, the named edit E-21; the
// unit by ruling CN-R50). A sample of a target interface is a point of its boundary element
// when the image of the reference point that MFEM's inverse element map returns lies
// within the plane bar of the sample (1e-10 x the element's scale + 64 ulps of the
// sample), whatever flag the map returns (InterfaceDensityAt): the flag never decides
// alone. A sample so accepted with a flag other than Inside is COUNTED here, on the rank
// that holds it, in TWO NAMED COUNTS by the flag (rulings CN-R55, WR-R74):
// Outside (the map converged; the reference point lies outside the reference triangle):
// OUTSIDE THEIR ELEMENT BY DESIGN, the nodes of the cut cells' signed decomposition of a
// circular segment, where the element's own polynomial is read extended (information);
// Unknown (Newton's reference tolerance 1e-15 is not reachable on an element of scale 1e-5
// far from the origin, while its image is exact): WITH AN UNCONVERGED INVERSE MAP, ACCEPTED
// BY THE IMAGE, the case E-21 was made for (rare; the one a gate watches).
//
// THE RESET sits in NoteSamplesAcceptedByImage alone: every serving of the new route (the
// electrostatic and the Maxwell one) calls it on every rank once, after its cells' ledgers
// (the last reader of the density) and before its root-only part, and it sets the rank's
// count to zero before it sums. A serving that stops early (a throw on any rank) ends the
// run: no level follows it to carry its count over. Neither the old route nor a run with
// the switch off calls it: they print and write nothing of it.

// One more sample of this rank accepted by its image, by MFEM's flag `found` (Outside: by
// design; Unknown: unconverged); std::logic_error for any other flag (Inside is not
// counted).
void CountSampleAcceptedByImage(int found);

// This rank's counts since its last NoteSamplesAcceptedByImage (the unit tests' reading).
std::int64_t SamplesOutsideByDesignOnRank();
std::int64_t SamplesUnconvergedOnRank();

// This rank's counts put back to values read before (the key's pass of the stored models
// placed by the solved field reads the field's samples before the serving does: its counts
// are not the serving's, so the pass puts back what it found).
void RestoreSamplesAcceptedByImage(std::int64_t outside_by_design,
                                   std::int64_t unconverged);

// Collective: the ranks' two counts summed in double over comm, printed on one stage line
// and written as metadata["SamplesOutsideElementByDesign"] and
// metadata["SamplesUnconvergedAcceptedByImage"]; each rank's counts reset to zero. Returns
// the two sums.
struct SamplesAcceptedByImage
{
  double outside_by_design = 0.0, unconverged = 0.0;
};
SamplesAcceptedByImage NoteSamplesAcceptedByImage(MPI_Comm comm, nlohmann::json &metadata);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_ELEMENT_IMAGE_HPP
