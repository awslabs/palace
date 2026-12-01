// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE A (worker A from the shared tip on): the reading
// polyline, its collapse, the straight-run grid and the MC1 record [10ah:201-293,
// 952-1052].

#include "identificationv2statement.hpp"

#include <cmath>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

namespace
{

// _prep's second half [r6h:46-61]: chords E, c = |E|, s = [0, cumsum(c)] (a loop drops the
// last), T, the unit chords t = E / c and each inner node's turning atan2(cross, dot).
void PrepareGeometry(PreparedChain &out, bool closed)
{
  const std::size_t n = out.P.size() / 2, m = closed ? n : (n ? n - 1 : 0);
  std::vector<double> ex(m), ey(m);
  double sum = 0.0;
  out.s.assign(1, 0.0);
  for (std::size_t k = 0; k < m; k++)
  {
    const std::size_t b = (k + 1) % n;
    ex[k] = out.P[2 * b] - out.P[2 * k];
    ey[k] = out.P[2 * b + 1] - out.P[2 * k + 1];
    out.c.push_back(ChordNorm(ex[k], ey[k]));
    sum += out.c.back();
    out.s.push_back(sum);
  }
  out.T = out.s.back();
  if (closed)
  {
    out.s.pop_back();
  }
  out.phi.assign(n, 0.0);
  for (std::size_t k = closed ? 0 : 1; k + (closed ? 0 : 1) < n; k++)
  {
    const std::size_t i = closed ? (k + m - 1) % m : k - 1;  // the entering chord
    out.phi[k] =
        Turning(ex[i] / out.c[i], ey[i] / out.c[i], ex[k] / out.c[k], ey[k] / out.c[k]);
  }
}

}  // namespace

// _prep [r6h:39-62].
PreparedChain PrepareChain(const Guard &guard, std::span<const double> P, bool closed,
                           double tau)
{
  const std::size_t m = P.size() / 2;
  std::vector<std::size_t> keep;
  for (std::size_t k = 0; k < m; k++)
  {
    const std::size_t j = keep.empty() ? 0 : keep.back();
    if (k == 0 ||
        guard.Cmp(kr6_38_11, ChordNorm(P[2 * k] - P[2 * j], P[2 * k + 1] - P[2 * j + 1]),
                  CmpOp::kGt, tau))
    {
      keep.push_back(k);
    }
  }
  if (closed && keep.size() > 2)
  {
    const std::size_t a = keep.front(), z = keep.back();
    if (guard.Cmp(kr6_41_33, ChordNorm(P[2 * z] - P[2 * a], P[2 * z + 1] - P[2 * a + 1]),
                  CmpOp::kLe, tau))
    {
      keep.pop_back();
    }
  }
  PreparedChain out;
  for (const std::size_t k : keep)
  {
    out.P.insert(out.P.end(), {P[2 * k], P[2 * k + 1]});
  }
  PrepareGeometry(out, closed);
  return out;
}

}  // namespace palace::identv2
