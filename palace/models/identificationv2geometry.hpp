// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_GEOMETRY_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_GEOMETRY_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace palace::identv2
{

//
// The array stages of identification v2 (package P1): plain binary64 arrays in, plain
// arrays out, no mesh. This header includes standard headers only, and its translation
// units are compiled with floating-point contraction off (palace/CMakeLists.txt), so that
// no decision at round-off moves with the compiler and no inline floating-point function
// of another unit is shared with them.
//

using Point3 = std::array<double, 3>;

// The exact filter's tolerance 4096 x DBL_EPSILON x (X + R) in binary64 (SPEC S1.7): X the
// largest absolute coordinate of the whole mesh, R the matching radius, in one unit.
double FilterTolerance(double X, double R);

// d(Q; A, B) to the closed segment [A, B] (SPEC S1.8 step 3): A and B swapped so that A is
// the lexicographically smaller, every dot product summed x, then y, then z, no fused
// multiply-add. Exported so that a unit case checks the arithmetic bit for bit.
double SegmentDistance(const Point3 &Q, const Point3 &A, const Point3 &B);

// THE EXACT FILTER of one whole chain (SPEC S1.8; decision 2431): P holds the n raw nodes
// in walk order as rows x, y, z (3 n values; a loop without its first node repeated), fixed
// one flag per node (nonzero = the chain builder's fixed node) or empty for none. Returns
// the kept indices, increasing.
std::vector<std::size_t> KeptNodes(std::span<const double> P, bool closed, double X,
                                   double R, std::span<const std::uint8_t> fixed = {});

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_GEOMETRY_HPP
