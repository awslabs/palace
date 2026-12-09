// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2elementimage.hpp"

#include "utils/communication.hpp"

namespace palace::identv2
{

namespace
{

// This rank's count of the samples accepted by their image with a flag other than Inside,
// since the rank's last NoteSamplesAcceptedByImage (the header says where it is reset).
std::int64_t samples_accepted_by_image = 0;

}  // namespace

void CountSampleAcceptedByImage()
{
  samples_accepted_by_image++;
}

std::int64_t SamplesAcceptedByImageOnRank()
{
  return samples_accepted_by_image;
}

double NoteSamplesAcceptedByImage(MPI_Comm comm, nlohmann::json &metadata)
{
  double sum = static_cast<double>(samples_accepted_by_image);
  samples_accepted_by_image = 0;  // THE RESET, before the sum (the header)
  Mpi::GlobalSum(1, &sum, comm);
  Mpi::Print(comm,
             "Identification v2 serving, samples accepted by their image with a flag of "
             "the inverse map other than Inside: {:.0f} (summed over the ranks)\n",
             sum);
  metadata["SamplesAcceptedByImage"] = sum;
  return sum;
}

}  // namespace palace::identv2
