// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE A (worker A from the shared tip on): vertices, sharp
// nodes, the curve reading and the concentration [10ah:296-406, 543-715].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <cmath>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

// conc_sum's spread mask [10ah:581-582]: box = w > 0 (10a:491:10, one element-wise call).
ConcSum::Spread ConcSum::Boxes(const Guard &guard, std::span<const double> a,
                               std::span<const double> w)
{
  Spread out;
  out.box = guard.Cmp(k10a_491_10, Operand(w), CmpOp::kGt, 0.0);
  out.point_a.resize(a.size());
  for (std::size_t i = 0; i < a.size(); i++)
  {
    out.point_a[i] = out.box[i] ? 0.0 : a[i];
  }
  return out;
}

// conc_sum(s, a, w, h, closed, T) [10ah:578-599].
ConcSum::ConcSum(const Guard &guard, std::span<const double> s, std::span<const double> a,
                 std::span<const double> w, double h, bool closed, double T, SumOrder order)
  : ConcSum(Boxes(guard, a, w), s, a, w, h, closed, T, order)
{
}

ConcSum::ConcSum(Spread spread, std::span<const double> s, std::span<const double> a,
                 std::span<const double> w, double h, bool closed, double T, SumOrder order)
  : base_(s, spread.point_a, h, closed, T, order), st_(h / std::sqrt(2.0))
{
  double wmax = 0.0;
  bool any = false;
  for (std::size_t i = 0; i < s.size(); i++)
  {
    wmax = (spread.box[i] && (!any || w[i] > wmax)) ? w[i] : wmax;
    any = any || spread.box[i];
  }
  const long k =
      (closed && any) ? static_cast<long>(std::ceil((2 * st_ + wmax) / T)) + 1 : 0;
  for (long j = -k; j <= k; j++)
  {
    for (std::size_t i = 0; i < s.size(); i++)
    {
      if (spread.box[i])
      {
        xs_.push_back(closed ? s[i] + static_cast<double>(j) * T : s[i]);
        xa_.push_back(a[i]);
        xw_.push_back(w[i]);
      }
    }
  }
}

// conc_sum's f(q) [10ah:591-597]: the point nodes' HatSum, then each spread node in turn.
std::vector<double> ConcSum::operator()(std::span<const double> q) const
{
  std::vector<double> out = base_(q);
  for (std::size_t k = 0; k < xs_.size(); k++)
  {
    const double x0 = xs_[k], a0 = xa_[k], w0 = xw_[k];
    for (std::size_t j = 0; j < q.size(); j++)
    {
      out[j] = out[j] +
               a0 * (BSplineCdf(q[j] - x0 + w0, st_) - BSplineCdf(q[j] - x0 - w0, st_)) /
                   (2 * w0);
    }
  }
  return out;
}

}  // namespace palace::identv2
