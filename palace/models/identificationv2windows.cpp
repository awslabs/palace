// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, STAGE B (worker B from the shared tip on): the members'
// keys, templates and windows, the reasons, the context, the loop window and StageB
// [10ah:105-133, 776-949; r6h:306-315].

#include "identificationv2statement.hpp"

#include <cmath>
#include "models/identificationv2sites.hpp"

namespace palace::identv2
{

using namespace sites_statement;

// _near [r6h:306-315].
std::vector<std::string> Near(const Guard &guard, double L, double theta, double mix,
                              std::optional<double> F_th, std::optional<double> F_mix,
                              const StatementDefaults &p)
{
  const double m = p.band;
  std::vector<std::string> out;
  if (guard.Cmp(kr6_304_7, std::abs(L - p.L_max), CmpOp::kLe, m * p.L_max))
  {
    out.push_back("S-LMAX");
  }
  if (guard.Cmp(kr6_306_7, std::abs(std::abs(theta) - p.Theta_max), CmpOp::kLe, 20.0,
                std::nullopt, 0.0, F_th))
  {
    out.push_back("S-THMAX");
  }
  if (guard.Cmp(kr6_308_7, std::abs(mix - p.mix_max), CmpOp::kLe, 0.1, std::nullopt, 0.0,
                F_mix))
  {
    out.push_back("S-MIX");
  }
  return out;
}

}  // namespace palace::identv2
