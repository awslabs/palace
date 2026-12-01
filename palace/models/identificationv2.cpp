// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2.hpp"

namespace palace::identv2
{

bool SwitchOn(const config::ElectrostaticSolverData::ResponseCorrectionData &request)
{
  return request.identification_v2;
}

void RouteIdentification(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request, MPI_Comm comm)
{
  if (SwitchOn(request))
  {
    Mpi::Print(comm, "{}", kSwitchOnLine);
  }
}

}  // namespace palace::identv2
