// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_STRATTONCHU_HPP
#define PALACE_MODELS_STRATTONCHU_HPP

#include <vector>
#include <mfem.hpp>
#include <linalg/vector.hpp>
#include "fem/gridfunction.hpp"
#include "models/materialoperator.hpp"
#include "utils/precision.hpp"

namespace palace
{
// The light speed c0 (layout of MaterialOperator::GetLightSpeed()) sets the wave speed and
// impedance of the isotropic exterior medium, Z H = c0 B.
void AddStrattonChuIntegrandAtElement(
    const GridFunction &E, const GridFunction &B, const MaterialOperator &mat_op,
    const mfem::DenseTensor &c0, real_t omega_re, real_t omega_im,
    std::vector<std::array<real_t, 3>> &r_naughts, mfem::ElementTransformation &T,
    const mfem::IntegrationRule &ir, std::vector<std::array<real_t, 3>> &integrand_r,
    std::vector<std::array<real_t, 3>> &integrand_i);

}  // namespace palace

#endif  // PALACE_MODELS_STRATTONCHU_HPP
