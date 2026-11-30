// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2geometry.hpp"

#include <cfloat>
#include <cmath>
#include <stdexcept>

namespace palace::identv2
{

namespace
{

// x, then y, then z (the tuple order of the reference; -0.0 and +0.0 compare equal).
bool LexLess(const Point3 &a, const Point3 &b)
{
  return a[0] < b[0] || (a[0] == b[0] && (a[1] < b[1] || (a[1] == b[1] && a[2] < b[2])));
}

Point3 At(std::span<const double> P, std::size_t i)
{
  return {P[3 * i], P[3 * i + 1], P[3 * i + 2]};
}

// The raw indices strictly between kept nodes a and b along the chain (a loop: cyclic, so
// a == b on a loop is the whole loop but a).
std::vector<std::size_t> Between(std::size_t a, std::size_t b, std::size_t n, bool closed)
{
  std::vector<std::size_t> idx;
  if (!closed || b > a)
  {
    for (std::size_t s = a + 1; s < b; s++)
    {
      idx.push_back(s);
    }
    return idx;
  }
  for (std::size_t s = a + 1; s < n; s++)
  {
    idx.push_back(s);
  }
  for (std::size_t s = 0; s < b; s++)
  {
    idx.push_back(s);
  }
  return idx;
}

// A loop with fewer than 2 kept nodes: its lexicographically smallest node L (ties: the
// first in walk order) and every node at the largest squared distance from L join the kept.
void AddLoopAnchors(std::span<const double> P, std::size_t n,
                    std::vector<std::uint8_t> &keep)
{
  std::size_t L = 0;
  for (std::size_t i = 1; i < n; i++)
  {
    L = LexLess(At(P, i), At(P, L)) ? i : L;
  }
  const Point3 pL = At(P, L);
  std::vector<double> d2(n);
  for (std::size_t i = 0; i < n; i++)
  {
    const double w0 = P[3 * i] - pL[0], w1 = P[3 * i + 1] - pL[1],
                 w2 = P[3 * i + 2] - pL[2];
    d2[i] = (w0 * w0 + w1 * w1) + w2 * w2;
  }
  double d2max = d2[0];
  for (std::size_t i = 1; i < n; i++)
  {
    d2max = (d2[i] > d2max) ? d2[i] : d2max;
  }
  keep[L] = 1;
  for (std::size_t i = 0; i < n; i++)
  {
    keep[i] = (d2[i] == d2max) ? 1 : keep[i];
  }
}

// Phase 2, the guard: every gap between consecutive kept nodes whose raw nodes do not all
// lie within tol of the gap's segment keeps its farthest node(s) (exact ties: all), and its
// sub-gaps are treated alike (the order of work does not matter).
void Guard(std::span<const double> P, std::size_t n, bool closed, double tol,
           std::vector<std::uint8_t> &keep)
{
  std::vector<std::size_t> A;
  for (std::size_t i = 0; i < n; i++)
  {
    if (keep[i])
    {
      A.push_back(i);
    }
  }
  std::vector<std::array<std::size_t, 2>> gaps;
  for (std::size_t j = 0; j + 1 < A.size(); j++)
  {
    gaps.push_back({A[j], A[j + 1]});
  }
  if (closed && !A.empty())
  {
    gaps.push_back({A.back(), A.front()});
  }
  while (!gaps.empty())
  {
    const auto [a, b] = gaps.back();
    gaps.pop_back();
    const std::vector<std::size_t> idx = Between(a, b, n, closed);
    if (idx.empty())
    {
      continue;
    }
    const Point3 pa = At(P, a), pb = At(P, b);
    std::vector<double> d(idx.size());
    for (std::size_t k = 0; k < idx.size(); k++)
    {
      d[k] = SegmentDistance(At(P, idx[k]), pa, pb);
    }
    double dm = d[0];
    for (std::size_t k = 1; k < d.size(); k++)
    {
      dm = (d[k] > dm) ? d[k] : dm;
    }
    if (dm <= tol)
    {
      continue;
    }
    std::size_t previous = a;
    for (std::size_t k = 0; k < idx.size(); k++)
    {
      if (d[k] == dm)
      {
        keep[idx[k]] = 1;
        gaps.push_back({previous, idx[k]});
        previous = idx[k];
      }
    }
    gaps.push_back({previous, b});
  }
}

}  // namespace

double FilterTolerance(double X, double R)
{
  return 4096.0 * DBL_EPSILON * (X + R);
}

double SegmentDistance(const Point3 &Q, const Point3 &A, const Point3 &B)
{
  const bool swap = LexLess(B, A);
  const Point3 &a = swap ? B : A;
  const Point3 &b = swap ? A : B;
  const double D0 = b[0] - a[0], D1 = b[1] - a[1], D2 = b[2] - a[2];
  const double W0 = Q[0] - a[0], W1 = Q[1] - a[1], W2 = Q[2] - a[2];
  const double dd = (D0 * D0 + D1 * D1) + D2 * D2;
  double t = 0.0;
  if (dd != 0.0)
  {
    t = ((W0 * D0 + W1 * D1) + W2 * D2) / dd;
    t = (t < 0.0) ? 0.0 : ((t > 1.0) ? 1.0 : t);
  }
  const double r0 = W0 - t * D0, r1 = W1 - t * D1, r2 = W2 - t * D2;
  return std::sqrt((r0 * r0 + r1 * r1) + r2 * r2);
}

std::vector<std::size_t> KeptNodes(std::span<const double> P, bool closed, double X,
                                   double R, std::span<const std::uint8_t> fixed)
{
  const std::size_t n = P.size() / 3;
  if (P.size() != 3 * n || (!fixed.empty() && fixed.size() != n))
  {
    throw std::invalid_argument("KeptNodes: P needs 3 values a node and fixed one a node");
  }
  const double tol = FilterTolerance(X, R);
  std::vector<std::uint8_t> keep(n, 0);
  for (std::size_t i = 0; i < fixed.size(); i++)
  {
    keep[i] = fixed[i] ? 1 : 0;
  }
  if (!closed && n > 0)
  {
    keep[0] = keep[n - 1] = 1;
  }
  std::vector<std::size_t> kept;
  if (n <= (closed ? 3 : 2))
  {
    for (std::size_t i = 0; i < n; i++)
    {
      kept.push_back(i);
    }
    return kept;
  }
  // Phase 1: a node off the segment of its two raw neighbours by more than tol is kept.
  for (std::size_t i = 0; i < n; i++)
  {
    const std::size_t ia = (i + n - 1) % n, ib = (i + 1) % n;
    keep[i] = (keep[i] || SegmentDistance(At(P, i), At(P, ia), At(P, ib)) > tol) ? 1 : 0;
  }
  std::size_t count = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    count += keep[i];
  }
  if (closed && count < 2)
  {
    AddLoopAnchors(P, n, keep);
  }
  Guard(P, n, closed, tol, keep);
  count = 0;
  for (std::size_t i = 0; i < n; i++)
  {
    count += keep[i];
    if (keep[i])
    {
      kept.push_back(i);
    }
  }
  if (closed && count < 3)
  {
    kept.resize(n);
    for (std::size_t i = 0; i < n; i++)
    {
      kept[i] = i;
    }
  }
  return kept;
}

}  // namespace palace::identv2
