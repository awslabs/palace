// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <chrono>
#include <cmath>
#include <cstddef>
#include <string>
#include <thread>
#include <utility>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2matchingparts.hpp"

namespace palace::identv2
{

namespace
{

using Clock = std::chrono::steady_clock;

double Seconds(Clock::time_point a, Clock::time_point b)
{
  return std::chrono::duration<double>(b - a).count();
}

// The items "<name> <value> s" of a list joined by ", ".
std::vector<std::pair<std::string, double>> Items(const std::string &list)
{
  std::vector<std::pair<std::string, double>> items;
  std::size_t at = 0;
  while (at < list.size())
  {
    std::size_t end = list.find(", ", at);
    end = (end == std::string::npos) ? list.size() : end;
    const std::string item = list.substr(at, end - at);
    REQUIRE(item.size() > 2);
    REQUIRE(item.compare(item.size() - 2, 2, " s") == 0);
    const std::size_t space = item.rfind(' ', item.size() - 3);
    REQUIRE(space != std::string::npos);
    items.emplace_back(item.substr(0, space),
                       std::stod(item.substr(space + 1, item.size() - 3 - space)));
    at = end + 2;
  }
  return items;
}

}  // namespace

TEST_CASE("IdentificationV2 matching parts: the line tiles the root's wall",
          "[identificationv2][Serial]")
{
  // Each printed number is rounded to 1 ms ({:.3f} s): half of it either way a number.
  constexpr double half_ms = 0.5e-3;
  constexpr double sub = 0.010;  // a sub-part the stage read itself: 10 ms of the first lap
  const auto pause = [](int ms)
  { std::this_thread::sleep_for(std::chrono::milliseconds(ms)); };
  // The test's own clock, read before and after every call, brackets each part.
  std::vector<Clock::time_point> c(9);
  c[0] = Clock::now();
  MatchingParts parts(MPI_COMM_SELF);  // every process is the root of its own communicator
  c[1] = Clock::now();
  pause(30);
  c[2] = Clock::now();
  parts.Lap("a first stage", true, {{"its sub-part", sub}});
  c[3] = Clock::now();
  pause(20);
  c[4] = Clock::now();
  parts.Lap("a wait", false);
  c[5] = Clock::now();
  pause(15);
  c[6] = Clock::now();
  parts.Lap("a second stage");
  c[7] = Clock::now();
  parts.Lap("a last wait", false);
  c[8] = Clock::now();
  const std::string line = parts.Line();

  const std::string head = "Identification v2 matching, its parts on the root: ";
  const std::string out = "; outside the stages ", all = "); in all ";
  REQUIRE(line.compare(0, head.size(), head) == 0);
  const std::size_t o = line.find(out), open = line.find(" s (", o), a = line.find(all);
  REQUIRE((o != std::string::npos && open != std::string::npos && a != std::string::npos));
  REQUIRE(line.compare(line.size() - 3, 3, " s\n") == 0);
  const auto units = Items(line.substr(head.size(), o - head.size()));
  const auto names = Items(line.substr(open + 4, a - open - 4));
  const double outside = std::stod(line.substr(o + out.size(), open - o - out.size()));
  const double in_all =
      std::stod(line.substr(a + all.size(), line.size() - 3 - a - all.size()));

  // The units in order: a lap's sub-parts first, then the lap's rest under its own name;
  // the laps that are no unit are listed under "outside the stages", in their order.
  REQUIRE(units.size() == 3);
  CHECK(units[0].first == "its sub-part");
  CHECK(units[1].first == "a first stage");
  CHECK(units[2].first == "a second stage");
  REQUIRE(names.size() == 2);
  CHECK(names[0].first == "a wait");
  CHECK(names[1].first == "a last wait");
  CHECK(units[0].second == sub);

  // Each part lies within its bracket; the sub-part is subtracted from its lap, so that the
  // two together, not the lap's rest alone, are the first lap's seconds.
  const double first = units[1].second + sub;
  CHECK(first >= Seconds(c[1], c[2]) - half_ms);
  CHECK(first <= Seconds(c[0], c[3]) + half_ms);
  CHECK(units[1].second <= Seconds(c[0], c[3]) - sub + half_ms);
  CHECK(names[0].second >= Seconds(c[3], c[4]) - half_ms);
  CHECK(names[0].second <= Seconds(c[2], c[5]) + half_ms);
  CHECK(units[2].second >= Seconds(c[5], c[6]) - half_ms);
  CHECK(units[2].second <= Seconds(c[4], c[7]) + half_ms);
  CHECK(names[1].second <= Seconds(c[6], c[8]) + half_ms);
  CHECK(in_all >= Seconds(c[1], c[7]) - half_ms);
  CHECK(in_all <= Seconds(c[0], c[8]) + half_ms);

  // "Outside the stages" is the sum of the laps that are no unit, and the units with it sum
  // to "in all": within the printed rounding of the numbers summed and compared.
  CHECK(std::abs(outside - (names[0].second + names[1].second)) <= 3 * half_ms);
  const double summed = units[0].second + units[1].second + units[2].second + outside;
  CHECK(std::abs(summed - in_all) <= 4 * half_ms);
}

}  // namespace palace::identv2
