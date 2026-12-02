// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_FOLDFRAME_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_FOLDFRAME_HPP

#include <span>
#include <vector>
#include "models/identificationv2fold.hpp"

namespace palace::identv2
{

//
// THE FRAME OF A CHAIN'S PLANE WHEN IT IS NOT A z PLANE (FOLD-PIN.md section 9, N1-N3;
// rulings P2-R27, P2-R28 (b)): defined once, in identificationv2fold.cpp, its two decisions
// at the fold group's sites FP-NORM and FP-NAXIS. The pinned form is
// foldpin.plane_basis_pin (the reference's statement path, base 13 curve.py plane_coords,
// calls plane_basis WHOLE on a chain: ChainPlaneFrame). In the product a chain's z-plane
// test is P2's plane rule (PlanarChain, site p2:plane): a chain it reads off the z planes
// takes FrameOffZPlane, so no second z-plane decision exists. Standard headers only.
//

// A chain's plane frame: z_plane (N1: max z - min z <= tau_id; ChainPlaneFrame only; then
// nothing else is read), planar (every node within tau_id of the plane: the reference's
// count, for the caller), sign (FP-NORM: +1 or -1 by the lexicographic sign of u x nm, 0
// when every component lies within its guard g_n), the unit normal n so signed, the basis
// e1 (the axis FP-NAXIS picks, projected) and e2 = n x e1, and the two sites' margins.
struct PlaneFrame
{
  bool z_plane = false, planar = true;
  int sign = 0;
  Point3 n{}, e1{}, e2{};
  std::vector<FoldMargin> margins;
};

// N2-N3 of a chain read off the z planes: x its m nodes (rows x, y, z, the identification's
// units; a loop without its first node repeated), nm P1's unit metal normals (rows; the one
// of row k = min(i0, rows - 1) is read, i0 the first node in lexicographic order), X the
// whole mesh's largest |coordinate| and R (gL = 4096 eps (X + R), tau_id = gL). The plane
// enters through its chain because FP-NORM's guard reads the chord u = x[k + 1] - x[k] and
// the angle of u to nm[k], which the normal alone does not carry.
PlaneFrame FrameOffZPlane(std::span<const double> x, std::span<const double> nm, double X,
                          double R);

// plane_basis_pin whole (the fold page's form): N1, then FrameOffZPlane.
PlaneFrame ChainPlaneFrame(std::span<const double> x, std::span<const double> nm, double X,
                           double R);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_FOLDFRAME_HPP
