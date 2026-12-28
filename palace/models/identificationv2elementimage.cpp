// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2elementimage.hpp"

#include <stdexcept>
#include <fmt/format.h>
#include <mfem.hpp>
#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// This rank's two counts of the samples accepted by their image, by MFEM's flag, since the
// rank's last NoteSamplesAcceptedByImage (the header says where they are reset).
std::int64_t samples_outside_by_design = 0, samples_unconverged = 0;

}  // namespace

void CountSampleAcceptedByImage(int found)
{
  if (found == mfem::InverseElementTransformation::Outside)
  {
    samples_outside_by_design++;
  }
  else if (found == mfem::InverseElementTransformation::Unknown)
  {
    samples_unconverged++;
  }
  else
  {
    throw std::logic_error(fmt::format(
        "identification v2 serving: a sample counted with the inverse map's flag {}",
        found));
  }
}

std::int64_t SamplesOutsideByDesignOnRank()
{
  return samples_outside_by_design;
}

std::int64_t SamplesUnconvergedOnRank()
{
  return samples_unconverged;
}

void RestoreSamplesAcceptedByImage(std::int64_t outside_by_design, std::int64_t unconverged)
{
  samples_outside_by_design = outside_by_design, samples_unconverged = unconverged;
}

SamplesAcceptedByImage NoteSamplesAcceptedByImage(MPI_Comm comm, nlohmann::json &metadata)
{
  double sums[2] = {static_cast<double>(samples_outside_by_design),
                    static_cast<double>(samples_unconverged)};
  samples_outside_by_design = samples_unconverged = 0;  // THE RESET, before the sum
  Mpi::GlobalSum(2, sums, comm);
  Mpi::Print(comm,
             "Identification v2 serving, samples accepted by their image: {:.0f} outside "
             "their element by design (the signed nodes of circular segments), {:.0f} with "
             "an unconverged inverse map (summed over the ranks)\n",
             sums[0], sums[1]);
  metadata["SamplesOutsideElementByDesign"] = sums[0];
  metadata["SamplesUnconvergedAcceptedByImage"] = sums[1];
  return {sums[0], sums[1]};
}

}  // namespace palace::identv2
