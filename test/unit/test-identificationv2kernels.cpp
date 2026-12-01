// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2: the shared kernels of the class statement and its bit
// canary (design note 6.7 (i)), and the plane rule (ruling P3-R1 (a)).

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2firstorder.hpp"
#include "models/identificationv2kernels.hpp"
#include "models/identificationv2statementconstants.hpp"

using namespace palace;
namespace fs = std::filesystem;

namespace
{

fs::path StatementData()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
}

bool SameBits(double a, double b)
{
  return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// A float of the dump tools' json ({"hex": float.hex, "repr": ...}) and an array of them.
double Hex(const nlohmann::json &j)
{
  return std::strtod(j.at("hex").get<std::string>().c_str(), nullptr);
}

std::vector<double> Hexes(const nlohmann::json &j)
{
  std::vector<double> v;
  for (const auto &x : j)
  {
    v.push_back(Hex(x));
  }
  return v;
}

// The largest |a - b| / max(|b|, floor) over two arrays of one length.
double MaxRel(const std::vector<double> &a, const std::vector<double> &b,
              double floor = 1e-300)
{
  REQUIRE(a.size() == b.size());
  double m = 0.0;
  for (std::size_t i = 0; i < a.size(); i++)
  {
    m = std::max(m, std::abs(a[i] - b[i]) / std::max(std::abs(b[i]), floor));
  }
  return m;
}

// The product's kernel of one canary row (canary_rows.py's kernels, the same inputs).
double CanaryValue(const std::string &k, const std::vector<double> &x)
{
  if (k == "cross" || k == "dot")
  {
    return (k == "cross" ? identv2::Cross : identv2::Dot)(x[0], x[1], x[2], x[3]);
  }
  if (k == "norm")
  {
    return identv2::ChordNorm(x[0], x[1]);
  }
  if (k == "weight")
  {
    return identv2::BSplineWeight(x[0]);
  }
  if (k == "cdf")
  {
    return identv2::BSplineCdf(x[0], x[1]);
  }
  if (k == "hat3")
  {
    const std::vector<double> s{x[1], x[2], x[3]}, a{x[4], x[5], x[6]}, q{x[0]};
    return identv2::HatSum(s, a, x[7], false, 0.0)(q)[0];
  }
  const std::vector<double> w{x[0], x[1], x[2]}, aphi(3, 0.0), Fi{x[3], 0.0, 0.0},
      Fo{x[4], x[5], x[6]};
  return identv2::FLin(w, aphi, Fi, Fo, false, identv2::Operand(0.0));
}

}  // namespace

TEST_CASE("IdentificationV2 statement kernels are plain binary64 bit for bit",
          "[identificationv2][Serial]")
{
  // 1,000 rows (canary_rows.py) of the statement's kernels computed in plain CPython
  // floats; all but the cdf rows are kept where a fused multiply-add form differs, so a
  // build that contracts the kernels' units fails here.
  std::ifstream in(StatementData() / "canary-rows.txt");
  REQUIRE(in.good());
  std::string line;
  std::size_t rows = 0, equal = 0;
  while (std::getline(in, line))
  {
    std::istringstream words(line);
    std::string kernel, word;
    words >> kernel;
    std::vector<double> x;
    while (words >> word)
    {
      x.push_back(std::strtod(word.c_str(), nullptr));
    }
    REQUIRE(x.size() >= 2);
    const double expected = x.back();
    x.pop_back();
    rows++;
    equal += SameBits(CanaryValue(kernel, x), expected);
  }
  CHECK(rows == 1000);
  CHECK(equal == rows);
}

TEST_CASE("IdentificationV2 plane rule takes a chain as planar within the length guard",
          "[identificationv2][Serial]")
{
  // Ruling P3-R1 (a): planar when the spread of z is within the length guard of zero, never
  // by exact equality of z. The domain of a chip in statement units: X = 10,000 um.
  const identv2::Guard guard(10000.0);
  const double z0 = 4.8, gL = guard.gL();
  auto chain = [](const std::vector<double> &z)
  {
    std::vector<double> xyz;
    for (std::size_t i = 0; i < z.size(); i++)
    {
      xyz.insert(xyz.end(), {10.0 * static_cast<double>(i), 3.0, z[i]});
    }
    return xyz;
  };
  const double up = std::nextafter(z0, 10.0), down = std::nextafter(z0, 0.0);
  CHECK(identv2::PlanarChain(guard, chain({z0, z0, z0, z0})));
  CHECK(identv2::PlanarChain(guard, chain({z0, up, down, z0})));  // one-unit noise
  CHECK_FALSE(
      identv2::PlanarChain(guard, chain({z0, z0 + 5e-4, z0 + 1e-3})));  // a 1-nm rise
  CHECK_FALSE(
      identv2::PlanarChain(guard, chain({z0, z0, z0 + 0.1, z0 + 0.1, z0})));  // a bump
  CHECK(identv2::PlanarChain(guard, chain({0.0, gL})));  // at the guard
  CHECK_FALSE(identv2::PlanarChain(guard, chain({0.0, std::nextafter(gL, 1.0)})));
  CHECK_FALSE(identv2::PlanarChain(guard, chain({z0, std::nan("")})));  // NaN: not planar
  CHECK(identv2::PlanarChain(guard, {}));
  // The layer rule (ruling P3-R1 (b)): single linkage of the planar chains' heights within
  // 0.5 um; a chain of the upper sheet 0.4 um off its neighbour joins it, 4.8 um apart do
  // not.
  const std::vector<double> heights{4.8, 0.0, 0.3, 5.2, 0.6 + guard.gL() / 2, 9.0};
  CHECK(identv2::PlaneLayers(guard, heights, identv2::kLayerLinkUm) ==
        std::vector<int>{1, 0, 0, 1, 0, 2});
}

TEST_CASE(
    "IdentificationV2 statement kernels equal the pinned file's on a loop and a chain",
    "[identificationv2][Serial]")
{
  // kernel-cases.json: the pinned file's own HatSum, _f_io, _f_hat, _f_lin, _f_run,
  // _f_at_max, _components, _comps_on, _hull_gap, _dist_to and _bspline_cdf
  // (dump_constants.py).
  std::ifstream in(StatementData() / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  for (const std::string name : {"loop", "open"})
  {
    INFO(name);
    const auto &c = doc.at("cases").at(name);
    const bool closed = (name == "loop");
    const auto s = Hexes(c.at("s")), chords = Hexes(c.at("c")), phi = Hexes(c.at("phi"));
    const auto q = Hexes(c.at("q")), u = Hexes(c.at("u")), du = Hexes(c.at("du"));
    const double T = Hex(c.at("T")), h = Hex(c.at("h"));
    const identv2::NodeFactors F = identv2::FIo(chords, closed, s.size());
    CHECK(F.in == Hexes(c.at("Fi")));
    CHECK(F.out == Hexes(c.at("Fo")));
    // HatSum: numpy's pairwise sum ported bit for bit; the product's sequential sum within
    // 1e-14.
    const auto hat = Hexes(c.at("hat"));
    CHECK(identv2::HatSum(s, phi, h, closed, T, identv2::SumOrder::kPairwise)(q) == hat);
    CHECK(MaxRel(identv2::HatSum(s, phi, h, closed, T)(q), hat, 1e-3) <= 1e-14);
    std::vector<double> aphi(phi.size());
    std::transform(phi.begin(), phi.end(), aphi.begin(),
                   [](double x) { return std::abs(x); });
    CHECK(MaxRel(identv2::FHat(s, aphi, u, du, F.in, F.out, h, closed, T, q),
                 Hexes(c.at("f_hat"))) <= 1e-9);
    CHECK(MaxRel({identv2::FLin(u, aphi, F.in, F.out, closed, identv2::Operand(du))},
                 {Hex(c.at("f_lin"))}) <= 1e-9);
    const std::size_t n = s.size();
    const std::vector<std::size_t> one{2, 3, 4}, wrap{0, 1, n - 1}, gaps{1, 3, 4};
    CHECK(identv2::FRun(one, F.in, F.out, closed) == Hex(c.at("f_run_one")));
    CHECK(identv2::FRun(wrap, F.in, F.out, closed) == Hex(c.at("f_run_wrap")));
    CHECK(MaxRel({identv2::FRun(gaps, F.in, F.out, closed)}, {Hex(c.at("f_run_gaps"))}) <=
          1e-15);
    std::vector<double> Fn(n);
    for (std::size_t i = 0; i < n; i++)
    {
      Fn[i] = F.in[i] + F.out[i];
    }
    CHECK(identv2::FAtMax(aphi, Fn) == Hex(c.at("f_at_max")));
    std::vector<std::uint8_t> mask;
    for (const auto &m : c.at("mask"))
    {
      mask.push_back(static_cast<std::uint8_t>(Hex(m) != 0.0));
    }
    const auto runs = identv2::Components(mask, closed);
    REQUIRE(runs.size() == c.at("comps").size());
    for (std::size_t k = 0; k < runs.size(); k++)
    {
      CHECK(runs[k].i0 == c.at("comps")[k][0].at("int").get<std::size_t>());
      CHECK(runs[k].i1 == c.at("comps")[k][1].at("int").get<std::size_t>());
      CHECK(runs[k].full == c.at("comps")[k][2].get<bool>());
    }
    const auto grid = identv2::CompsOn(s, mask, T, closed);
    REQUIRE(grid.size() == c.at("comps_on").size());
    for (std::size_t k = 0; k < grid.size(); k++)
    {
      CHECK(grid[k].lo == Hex(c.at("comps_on")[k][2]));
      CHECK(grid[k].hi == Hex(c.at("comps_on")[k][3]));
    }
    const identv2::Guard guard(Hex(c.at("X")));
    const auto gaps_py = Hexes(c.at("hull_gap"));
    const double y0s[] = {2.0, 5.0, T - 1.5, T + 4.0};
    for (std::size_t k = 0; k < 4; k++)
    {
      CHECK(identv2::HullGap(guard, 1.0, 3.0, y0s[k], y0s[k] + 2.0, T, closed) ==
            gaps_py[k]);
    }
    const std::vector<double> pts{0.5, T - 0.25, 7.0};
    CHECK(identv2::DistTo(q, pts, T, closed) == Hexes(c.at("dist_to")));
    const auto cdf = Hexes(c.at("cdf"));
    for (std::size_t k = 0; k < q.size(); k++)
    {
      CHECK(SameBits(identv2::BSplineCdf(q[k] - 3.0, h / std::sqrt(2.0)), cdf[k]));
    }
  }
}

TEST_CASE("IdentificationV2 statement sums in three orders", "[identificationv2][Serial]")
{
  // The product sums left to right; the test binary also reads reversed and numpy's
  // pairwise blocks (design note 6.7 (iv)); the values are CPython's sums in those orders.
  const std::vector<double> v(20, 0.1), w{1e16, 1.0, -1e16, 1.0};
  CHECK(identv2::Sum(v, identv2::SumOrder::kSequential) == 2.0000000000000004);
  CHECK(identv2::Sum(w, identv2::SumOrder::kSequential) == 1.0);
  CHECK(identv2::Sum(w, identv2::SumOrder::kReversed) == 0.0);
  CHECK(identv2::Sum({}, identv2::SumOrder::kPairwise) == 0.0);
  CHECK(identv2::Sum(w, identv2::SumOrder::kPairwise) == 0.0);
}
