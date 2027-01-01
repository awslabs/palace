// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_DEVICE_KERNELS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_DEVICE_KERNELS_HPP

#include <string>
#include <string_view>

namespace palace::identv2
{

// The device stage's kernel of the root's spread (identificationv2devicestage.cpp; its
// caller SpreadOwnChainCuts): the cuts of a piece of a chain's own rows (kOwnRowCuts:
// OwnRowCutsOf of each row). Declared apart from the stage's header, which the spread's
// kernel table does not include.
std::string OwnRowCutsKernel(std::string_view item);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_DEVICE_KERNELS_HPP
