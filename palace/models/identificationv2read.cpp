// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B from the shared tip on): the tail class,
// read(), classify() and suite_read() [10ah:1119-1141, 1247-1372].

#include "identificationv2statement.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string_view>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

namespace
{

// np.radians / math.radians: x x (pi / 180).
double Radians(double x)
{
  return x * (std::numbers::pi / 180.0);
}

// Python's max(x, y) of two floats.
double PyMax(double x, double y)
{
  return (y > x) ? y : x;
}

// A tail row's code by its name (P_DEFAULT['tail']'s keys).
TailCode CodeOfName(std::string_view name)
{
  return name == "V90x"   ? TailCode::kV90x
         : name == "V45x" ? TailCode::kV45x
         : name == "V90c" ? TailCode::kV90c
         : name == "F2"   ? TailCode::kF2
                          : TailCode::kUnmeasured;
}

// tail_class's fillet member [10ah:1133-1141]: its smallest radius L / |theta| (with A-2's
// ratio factor, PQ23) at least 2 R (10a:1017:20) and its whole turning at most 100 deg.
TailCode FilletTail(const Guard &guard, std::span<const SubCluster> keys)
{
  std::vector<double> neg(keys.size()), Fr(keys.size());
  double r_min = 0.0, th_sum = 0.0, F_sum = 0.0;
  for (std::size_t i = 0; i < keys.size(); i++)
  {
    const SubCluster &k = keys[i];
    const double ang = PyMax(Radians(std::abs(k.theta)), 1e-300), r = k.L / ang;
    r_min = (i == 0 || r < r_min) ? r : r_min;
    neg[i] = -r;
    Fr[i] = r * (1.0 / PyMax(k.L * kRStatementUm, 1e-300) + k.F_theta.value_or(0.0) / ang);
    th_sum = (i == 0) ? 0.0 + std::abs(k.theta) : th_sum + std::abs(k.theta);
    F_sum = (i == 0) ? 0.0 + k.F_theta.value_or(0.0) : F_sum + k.F_theta.value_or(0.0);
  }
  const bool wide =
      guard.Cmp(k10a_1017_20, r_min, CmpOp::kGe, 2.0 - 1e-9, 2.0, -1e-9, FAtMax(neg, Fr));
  return (wide &&
          guard.Cmp(k10a_1017_41, th_sum, CmpOp::kLe, 100.0, std::nullopt, 0.0, F_sum))
             ? TailCode::kF2
             : TailCode::kUnmeasured;
}

}  // namespace

// tail_class [10ah:1119-1141]: a lone vertex within 5 deg of a measured angle and of its
// convexity; a fillet member of smallest radius >= 2 R turning <= 100 deg in all: F2.
TailCode TailClass(const Guard &guard, std::span<const SubCluster> keys, bool metal_left,
                   const StatementDefaults &p)
{
  const bool V =
      std::any_of(keys.begin(), keys.end(), [](const auto &k) { return k.kind == 'V'; });
  const bool F =
      std::any_of(keys.begin(), keys.end(), [](const auto &k) { return k.kind == 'F'; });
  if (!V && !F)
  {
    return TailCode::kNone;
  }
  if (keys.size() == 1 && keys[0].kind == 'V')
  {
    const double th = keys[0].theta;
    for (const TailRow &row : p.tail)
    {
      if (row.name.empty() || row.name[0] != 'V')
      {
        continue;
      }
      if (guard.Cmp(k10a_1010_15, std::abs(std::abs(th) - row.angle), CmpOp::kLe, 5.0,
                    std::nullopt, 0.0, keys[0].F_theta) &&
          ((guard.Cmp(k10a_1010_48, th, CmpOp::kGt, 0.0, std::nullopt, 0.0,
                      keys[0].F_theta) == metal_left) == (row.convex == 1)))
      {
        return CodeOfName(row.name);
      }
    }
    return TailCode::kUnmeasured;
  }
  return V ? TailCode::kUnmeasured : FilletTail(guard, keys);
}

}  // namespace palace::identv2
