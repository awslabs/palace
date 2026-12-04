// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The polylines of round 19i's proof cases (test_classify_r10a_i.py OFF, poly, rrect, cum),
// shared by the statement's and the provider's C++ twins of those cases.

#ifndef PALACE_TEST_UNIT_IDENTIFICATIONV2POLYLINES_HPP
#define PALACE_TEST_UNIT_IDENTIFICATIONV2POLYLINES_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <utility>
#include <vector>
#include "models/identificationv2statementconstants.hpp"

namespace palace::identv2::polylines
{

// OFF: the chip offset of the proofs' shapes (um).
inline constexpr double kOffX = 5123.4567, kOffY = -3210.9876;
using Corner = std::array<double, 2>;

// poly(corners, closed, h): a polyline through the corners (um) with every side cut into
// chords of at most h R.
inline std::vector<double> Poly(std::vector<Corner> ends, bool closed, double h = 0.5)
{
  if (closed)
  {
    ends.push_back(ends.front());
  }
  std::vector<double> out;
  for (std::size_t i = 0; i + 1 < ends.size(); i++)
  {
    const Corner a = ends[i], b = ends[i + 1];
    const int n =
        std::max(1, static_cast<int>(std::ceil(std::hypot(b[0] - a[0], b[1] - a[1]) /
                                               (h * kRStatementUm))));
    for (int k = 0; k < n; k++)
    {
      out.insert(out.end(), {a[0] + (b[0] - a[0]) * k / n, a[1] + (b[1] - a[1]) * k / n});
    }
  }
  if (!closed)
  {
    out.insert(out.end(), {ends.back()[0], ends.back()[1]});
  }
  return out;
}

// P moved by (dx, dy) (the proofs' '+ OFF').
inline std::vector<double> Moved(std::vector<double> P, double dx, double dy)
{
  for (std::size_t i = 0; i < P.size(); i += 2)
  {
    P[i] += dx;
    P[i + 1] += dy;
  }
  return P;
}

// rrect(w, h, r, nf): a rounded rectangle w x h (um) with corner fillets of radius r in nf
// chords, its sides cut into chords of at most R / 2.
inline std::vector<double> Rrect(double w, double h, double r, int nf)
{
  std::vector<Corner> pts;
  const std::array<std::array<double, 3>, 4> fillets = {
      {{w - r, r, -90.0}, {w - r, h - r, 0.0}, {r, h - r, 90.0}, {r, r, 180.0}}};
  for (const auto &[cx, cy, a0] : fillets)
  {
    for (int k = 0; k <= nf; k++)
    {
      const double t = (a0 + 90.0 * k / nf) * (std::numbers::pi / 180.0);
      pts.push_back({cx + r * std::cos(t), cy + r * std::sin(t)});
    }
  }
  return Poly(pts, true);
}

// cum(P, closed): the nodes' arclengths (a loop: without its closing node) and the length.
inline std::pair<std::vector<double>, double> Cum(const std::vector<double> &P, bool closed)
{
  const std::size_t n = P.size() / 2, m = closed ? n : n - 1;
  std::vector<double> s = {0.0};
  for (std::size_t k = 0; k < m; k++)
  {
    const std::size_t k2 = (k + 1) % n;
    s.push_back(s.back() + std::hypot(P[2 * k2] - P[2 * k], P[2 * k2 + 1] - P[2 * k + 1]));
  }
  const double T = s.back();
  s.resize(n);
  return {s, T};
}

}  // namespace palace::identv2::polylines

#endif  // PALACE_TEST_UNIT_IDENTIFICATIONV2POLYLINES_HPP
