// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B from the shared tip on): node cells,
// cell groups and the section stretches with their 'cut' density [10ah:1056-1117,
// 1144-1233].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <cmath>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

namespace
{

// cell_frac's fractions [10ah:1114-1116]: ov / wd (at most 1) on a cell, pt on a point; a
// cell covered to 1e-12 of its width is whole (10a:993:17, 994:18, 994:29; numpy's '&').
void CellFractionOf(const Guard &guard, const std::vector<double> &wd,
                    const std::vector<double> &ov, std::span<const std::uint8_t> pt,
                    std::vector<double> &f)
{
  const std::size_t n = wd.size();
  const auto cell = guard.Cmp(k10a_993_17, Operand(wd), CmpOp::kGt, 0.0);
  std::vector<double> lim(n), tie(n);
  for (std::size_t i = 0; i < n; i++)
  {
    f[i] = cell[i] ? NumpyMinimum(ov[i] / NumpyMaximum(wd[i], 1e-300), 1.0)
           : pt[i] ? 1.0
                   : 0.0;
    lim[i] = wd[i] * (1 - 1e-12);
    tie[i] = -1e-12 * wd[i];
  }
  CmpExtra whole;
  whole.t = Operand(wd);
  whole.eps = Operand(tie);
  const auto c0 = guard.Cmp(k10a_994_18, Operand(wd), CmpOp::kGt, 0.0);
  const auto c1 = guard.Cmp(k10a_994_29, Operand(ov), CmpOp::kGe, Operand(lim), whole);
  for (std::size_t i = 0; i < n; i++)
  {
    f[i] = (c0[i] && c1[i]) ? 1.0 : f[i];
  }
}

}  // namespace

// cell_frac [10ah:1101-1117].
CellFraction CellFrac(const Guard &guard, std::span<const double> s,
                      const std::array<std::vector<double>, 2> &cw, double T, bool closed,
                      double A, double B, std::span<const std::uint8_t> pt)
{
  const std::size_t n = s.size();
  const auto &wl = cw[0], &wr = cw[1];
  const double L = B - A;
  std::vector<double> wd(n), rel(n), ov(n, 0.0), lo(n), hi(n), o(n);
  CellFraction out{std::vector<double>(n), std::vector<double>(n)};
  for (std::size_t i = 0; i < n; i++)
  {
    wd[i] = wl[i] + wr[i];
    rel[i] = closed ? NumpyMod(s[i] - A, T) : s[i] - A;
    out.cen[i] = A + rel[i];
  }
  for (const double sh : closed ? std::vector<double>{0.0, -T} : std::vector<double>{0.0})
  {
    for (std::size_t i = 0; i < n; i++)
    {
      lo[i] = NumpyMaximum(rel[i] + sh - wl[i], 0.0);
      hi[i] = NumpyMinimum(rel[i] + sh + wr[i], L);
      o[i] = NumpyMaximum(hi[i] - lo[i], 0.0);
    }
    const auto more = guard.Cmp(k10a_991_23, Operand(o), CmpOp::kGt, Operand(ov));
    for (std::size_t i = 0; i < n; i++)
    {
      out.cen[i] = more[i] ? A + (lo[i] + hi[i]) / 2 : out.cen[i];
      ov[i] = ov[i] + o[i];
    }
  }
  CellFractionOf(guard, wd, ov, pt, out.f);
  return out;
}

}  // namespace palace::identv2
