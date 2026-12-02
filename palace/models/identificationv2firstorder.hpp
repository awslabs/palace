// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_FIRST_ORDER_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_FIRST_ORDER_HPP

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>
#include "models/identificationv2kernels.hpp"

namespace palace::identv2
{

//
// THE FIRST-ORDER PRIMITIVES OF THE PER-SITE GUARD (package P2, design note 6.4; round
// 19h's R19H.A-2): a guarded quantity moves by at most gL x F when every chord end moves by
// gL, and F is PROPAGATED from the chords through every derived quantity in the file's own
// order and form [10ah:137-198]. Each returns F per um (angles: rad per um); the guard
// reads it through Guard::Raised. An F is an estimate: its arithmetic is gated to 1e-9
// relative, not bitwise.
//

// _f_io(c, closed, n) [10ah:137-144]: per node 1 / its entering chord (in) and 1 / its
// leaving chord (out); an open chain's ends 0; a zero chord gives inf, as numpy's 1 / 0.
struct NodeFactors
{
  std::vector<double> in, out;
};
NodeFactors FIo(std::span<const double> chords, bool closed, std::size_t n);

// _f_hat(s, aphi, u, du, Fi, Fo, h, closed, T, q) [10ah:147-169]: the factor at each q of
// HatSum(s, u phi, h)(q) (aphi = |phi|, u the node weights, du = |du / ds|): the jumps of u
// K across the chords x 1 / l, plus u |phi| |K'| + |phi| K du, over the nodes in the
// kernel's support as HatSum reads them (a loop unrolled); every array has one value per
// node.
std::vector<double> FHat(std::span<const double> s, std::span<const double> aphi,
                         std::span<const double> u, std::span<const double> du,
                         std::span<const double> Fi, std::span<const double> Fo, double h,
                         bool closed, double T, std::span<const double> q,
                         SumOrder order = SumOrder::kSequential);

// _f_lin(w, aphi, Fi, Fo, closed, du) [10ah:172-178]: the factor of sum(w phi): the jumps
// of w across each chord x 1 / l (an open chain's first chord enters node 0) plus |phi| du
// (du one value per node, or one value for all).
double FLin(std::span<const double> w, std::span<const double> aphi,
            std::span<const double> Fi, std::span<const double> Fo, bool closed,
            const Operand &du, SumOrder order = SumOrder::kSequential);

// _f_at_max(v, F) [10ah:181-184]: F of the element that is the max of v (a tie: the largest
// F).
double FAtMax(std::span<const double> v, std::span<const double> F);

// _f_run(sel, Fi, Fo, closed) [10ah:187-198]: the factor of a sum of node turnings at the
// node indices sel: one run of consecutive nodes (cyclic on a loop) telescopes to
// Fi[first] + Fo[last]; else the sum of Fi + Fo over the nodes in the stated order (the
// product's by default; numpy's np.sum is kPairwise). A mask form beside it.
double FRun(std::span<const std::size_t> sel, std::span<const double> Fi,
            std::span<const double> Fo, bool closed,
            SumOrder order = SumOrder::kSequential);
double FRunMask(std::span<const std::uint8_t> mask, std::span<const double> Fi,
                std::span<const double> Fo, bool closed,
                SumOrder order = SumOrder::kSequential);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_FIRST_ORDER_HPP
