// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, THE FOLD DECISION (worker A from the shared tip on; its
// form the fold-pin lane's page): the flood, the cut, the branches, the frame, the reading
// and the classes [base 12 classify.py:244-423; design note 7].

#include "identificationv2fold.hpp"

namespace palace::identv2
{

// The cut of one triangle [base 12 classify.py:371-378]: for j = 0, 1, 2 and its next node,
// a node on the plane is taken; a side whose ends lie strictly apart is cut.
std::vector<Point3> CutTriangle(const std::array<Point3, 3> &P,
                                const std::array<double, 3> &h,
                                const std::array<int, 3> &side)
{
  std::vector<Point3> sec;
  for (std::size_t j = 0; j < 3; j++)
  {
    const std::size_t k = (j + 1) % 3;
    if (side[j] == 0)
    {
      sec.push_back(P[j]);
    }
    else if (side[j] * side[k] < 0)
    {
      const double f = h[j] / (h[j] - h[k]);
      sec.push_back({P[j][0] + f * (P[k][0] - P[j][0]), P[j][1] + f * (P[k][1] - P[j][1]),
                     P[j][2] + f * (P[k][2] - P[j][2])});
    }
  }
  return sec;
}

}  // namespace palace::identv2
