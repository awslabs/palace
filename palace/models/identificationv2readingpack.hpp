// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_READING_PACK_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_READING_PACK_HPP

#include <span>
#include <string>
#include <string_view>
#include "models/identificationv2spread.hpp"
#include "models/identificationv2statement.hpp"

namespace palace::identv2
{

// A CHAIN'S READING IN THE SPREAD'S PACKED FORM (identificationv2spread.hpp): every member
// of ChainReading and of the types it holds, in their order, read back as the same object
// to the bit (its parameters p are the statement's defaults on both sides: StageB's one
// caller in the product hands none). The two kernels of the root's spread that it opens:
//  kChainReading: X, one chain and its context nodes -> the chain's reading, by StageA and
//  StageB under the Guard of X, as Classify calls them a chain;
//  kStationCurvature: X, a chain's reading and its stations' reading coordinates -> each
//  one's code and kR, by Read under the Guard of X: ONE call a chain, as the device stage
//  makes it.
void PackChainReading(SpreadWriter &w, const ChainReading &reading);
ChainReading UnpackChainReading(SpreadReader &in);

std::string PackChainReadingItem(double X, const StatementChain &chain,
                                 std::span<const double> others);
std::string ChainReadingKernel(std::string_view item);

std::string PackStationCurvatureItem(double X, const ChainReading &reading,
                                     std::span<const double> q);
std::string StationCurvatureKernel(std::string_view item);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_READING_PACK_HPP
