// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_MATCHING_PARTS_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_MATCHING_PARTS_HPP

#include <chrono>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <mpi.h>
#include <fmt/format.h>
#include "utils/communication.hpp"

namespace palace::identv2
{

// THE MATCHING'S PARTS ON THE ROOT (a log line only): the root's clock read at the end of
// each part of the pass, so that the parts tile the pass's wall on the root; a part may
// hold named sub-parts the stage read itself. No value, count or choice reads them.
class MatchingParts
{
public:
  explicit MatchingParts(MPI_Comm comm)
    : root_(Mpi::Root(comm)), start_(Clock::now()), last_(start_)
  {
  }
  // The part since the last lap: its named sub-parts first, the rest named `name`; outside
  // the stages' units when `unit` is false.
  void Lap(std::string name, bool unit = true,
           std::vector<std::pair<std::string, double>> sub = {})
  {
    const auto now = Clock::now();
    double rest = std::chrono::duration<double>(now - last_).count();
    last_ = now;
    for (auto &[n, s] : sub)
    {
      rest -= s;
      parts_.push_back({std::move(n), s, true});
    }
    parts_.push_back({std::move(name), rest, unit});
  }
  std::string Line() const
  {
    if (!root_)
    {
      return {};
    }
    std::string units, names;
    double outside = 0.0;
    for (const auto &[n, s, unit] : parts_)
    {
      std::string &to = unit ? units : names;
      to += fmt::format("{}{} {:.3f} s", to.empty() ? "" : ", ", n, s);
      outside += unit ? 0.0 : s;
    }
    return fmt::format("Identification v2 matching, its parts on the root: {}; outside the "
                       "stages {:.3f} s ({}); in all {:.3f} s\n",
                       units, outside, names,
                       std::chrono::duration<double>(last_ - start_).count());
  }

private:
  using Clock = std::chrono::steady_clock;
  bool root_;
  Clock::time_point start_, last_;
  std::vector<std::tuple<std::string, double, bool>> parts_;
};

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_MATCHING_PARTS_HPP
