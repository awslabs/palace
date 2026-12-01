// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B from the shared tip on): sub-clusters,
// fillets, the compound pass, the closing rule, the merge band and owned extents
// [10ah:407-507, 716-775].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <cmath>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

// plateau [10ah:487-490]: np.clip(np.minimum(rel + ell, (b - a) + ell - rel) / (ell / 2),
// 0, 1).
std::vector<double> Plateau(std::span<const double> s, double T, bool closed, double a,
                            double b, double ell)
{
  std::vector<double> w(s.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    const double rel = closed ? NumpyMod(s[i] - (a - ell), T) - ell : s[i] - a;
    const double x = NumpyMinimum(rel + ell, (b - a) + ell - rel) / (ell / 2);
    w[i] = std::isnan(x) ? x : std::min(std::max(x, 0.0), 1.0);
  }
  return w;
}

// in_span [10ah:493-495]: numpy's '&' of the two guarded compares (both read).
SpanMask InSpan(const Guard &guard, std::span<const double> s, double T, bool closed,
                double a, double b)
{
  std::vector<double> rel(s.size());
  for (std::size_t i = 0; i < s.size(); i++)
  {
    rel[i] = s[i] - a;
  }
  if (closed)
  {
    rel = guard.Mod(k10a_405_10, Operand(rel), T);
  }
  CmpExtra lo, hi;
  lo.t = 0.0;
  lo.eps = -1e-12;
  hi.t = b - a;
  hi.eps = 1e-12;
  const auto m0 = guard.Cmp(k10a_406_12, Operand(rel), CmpOp::kGe, -1e-12, lo);
  const auto m1 = guard.Cmp(k10a_406_30, Operand(rel), CmpOp::kLe, (b - a) + 1e-12, hi);
  SpanMask out{std::vector<std::uint8_t>(s.size()), std::vector<double>(s.size())};
  for (std::size_t i = 0; i < s.size(); i++)
  {
    out.mask[i] = m0[i] && m1[i];
    out.pos[i] = a + rel[i];
  }
  return out;
}

// owned [10ah:498-505]: an open end drops a node at the cut (10a:415:13; numpy's '&=').
SpanMask Owned(const Guard &guard, std::span<const double> s, double T, bool closed,
               double a, double b, bool open_end)
{
  SpanMask out = InSpan(guard, s, T, closed, a, b);
  if (open_end)
  {
    std::vector<double> d(s.size());
    for (std::size_t i = 0; i < s.size(); i++)
    {
      d[i] = out.pos[i] - a;
    }
    CmpExtra cut;
    cut.t = b - a;
    cut.eps = -1e-12;
    const auto before =
        guard.Cmp(k10a_415_13, Operand(d), CmpOp::kLt, (b - a) - 1e-12, cut);
    for (std::size_t i = 0; i < s.size(); i++)
    {
      out.mask[i] = out.mask[i] && before[i];
    }
  }
  return out;
}

}  // namespace palace::identv2
