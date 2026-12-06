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
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <string_view>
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

TEST_CASE("IdentificationV2 layers a non-planar chain meets within the layer rule's link",
          "[identificationv2][Serial]")
{
  // Ruling P2-R27 (P3-R1 (c); base 13's layers_of): layers [0, 0.6], [4.8, 5.2] and [9, 9]
  // (statement um); a chain of z range [zlo, zhi] meets a layer within 0.5 um of its range.
  struct Tally : identv2::GuardSink
  {
    std::map<std::string_view, long> calls;
    void OnCall(const identv2::GuardCall &c) override { calls[c.site.Info().call]++; }
    void OnHalfTurn(const identv2::HalfTurnCall &) override {}
  };
  for (const double shift : {0.0, 1000.0})  // a rigid shift in z changes nothing
  {
    Tally tally;
    const identv2::Guard guard(10000.0, &tally);
    const double gL = guard.gL();
    const std::vector<double> lo{shift, 4.8 + shift, 9.0 + shift},
        hi{0.6 + shift, 5.2 + shift, 9.0 + shift};
    auto met = [&](double zlo, double zhi)
    {
      return identv2::LayersMet(guard, lo, hi, zlo + shift, zhi + shift,
                                identv2::kLayerLinkUm);
    };
    CHECK(met(0.2, 4.9) == std::vector<int>{0, 1});  // down a pocket wall: two layers
    CHECK(met(2.0, 3.0).empty());                    // between the layers: none
    const double lo1 = (4.8 + shift) - identv2::kLayerLinkUm - shift;
    CHECK(met(2.0, lo1 - gL / 2) == std::vector<int>{1});  // zhi inside the guard: met
    CHECK(met(2.0, lo1 - 2 * gL).empty());
    const double hi0 = (0.6 + shift) + identv2::kLayerLinkUm - shift;
    CHECK(met(hi0 + gL / 2, 2.0) == std::vector<int>{0});  // zlo inside the guard: met
    CHECK(met(hi0 + 2 * gL, 2.0).empty());
    // The second compare is read only where the first holds (Python's 'and').
    CHECK(tally.calls["p2:meets-lo"] == 18);
    CHECK(tally.calls["p2:meets-hi"] == 8);
  }
  const identv2::Guard guard(10000.0);
  CHECK_THROWS(identv2::LayersMet(guard, std::vector<double>{0.0}, std::vector<double>{},
                                  0.0, 1.0, identv2::kLayerLinkUm));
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
    // HatSum: the one sum rule of round 19i, bit for bit the 19i file's.
    CHECK(identv2::HatSum(s, phi, h, closed, T)(q) == Hexes(c.at("hat")));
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
    // _f_at_max with kind A (round 19i's a2) under the case's guard
    const identv2::Guard guard(Hex(c.at("X")));
    CHECK(identv2::FAtMax(guard, identv2::GuardKind::kA, aphi, Fn) ==
          Hex(c.at("f_at_max")));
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

TEST_CASE("IdentificationV2 statement sums read alike in every order",
          "[identificationv2][Serial]")
{
  // Round 19i's one sum rule (R19I-R4) replaces the three orders of round 19h (left to
  // right, reversed, numpy's np.sum): the correctly rounded sum reads one value in every
  // order, where the orders read 2.0000000000000004 (v) and 1.0, 0.0 (w); zeros +0.0.
  std::vector<double> v(20, 0.1), w{1e16, 1.0, -1e16, 1.0};
  const std::vector<double> z(3, -0.0);
  CHECK(identv2::Fsum(v) == 2.0);
  CHECK(identv2::Fsum(w) == 2.0);
  std::reverse(w.begin(), w.end());
  CHECK(identv2::Fsum(w) == 2.0);
  CHECK(SameBits(identv2::Fsum(z), 0.0));
  CHECK(SameBits(identv2::Fsum({}), 0.0));
}

namespace
{

// sum_cases.py's draws(): splitmix64 from (set index << 32) + n, two draws z, y a value.
std::uint64_t SplitMix64(std::uint64_t &state)
{
  state += 0x9E3779B97F4A7C15ULL;
  std::uint64_t z = (state ^ (state >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

std::vector<double> Draws(const std::string &name, std::size_t set, std::size_t n)
{
  std::uint64_t state = (static_cast<std::uint64_t>(set) << 32) + n;
  std::vector<double> out;
  for (std::size_t i = 0; i < n; i++)
  {
    const std::uint64_t z = SplitMix64(state), y = SplitMix64(state);
    const double u = static_cast<double>(z >> 11) * 0x1p-53, m = (u + u) - 1.0;
    double v = (name == "positive") ? u : m;
    v = (name == "cancel") ? std::ldexp(m, static_cast<int>(y % 86) - 30) : v;
    v = (name == "tinyhuge")
            ? ((i % 7 == 0) ? std::ldexp(static_cast<double>(1 + y % 8), -1074)
                            : std::ldexp(m, static_cast<int>(y % 1961) - 960))
            : v;
    v = (name == "negzero") ? -0.0 : (name == "mixzero") ? ((z & 1) ? -0.0 : 0.0) : v;
    v = (name == "nan" && i % 19 == 7) ? std::numeric_limits<double>::quiet_NaN() : v;
    out.push_back(v);
  }
  return out;
}

// float.hex() strings ('nan' a NaN); equal = bit for bit, a NaN equal to a NaN.
std::vector<double> HexList(const nlohmann::json &j)
{
  std::vector<double> v;
  for (const auto &x : j)
  {
    const std::string s = x.get<std::string>();
    v.push_back(s == "nan" ? std::numeric_limits<double>::quiet_NaN()
                           : std::strtod(s.c_str(), nullptr));
  }
  return v;
}

bool SameValue(double a, double b)
{
  return (std::isnan(a) && std::isnan(b)) || SameBits(a, b);
}

}  // namespace

TEST_CASE("IdentificationV2 statement extrema are numpy's over sizes",
          "[identificationv2][Serial]")
{
  // sum-cases.json (sum_cases.py; numpy 2.5.5, shared commit S4): np.max / np.min of three
  // sets at sizes 0..400 (its np.sum values are round 19h's rule: round 19i sums by Fsum).
  std::ifstream in(StatementData() / "sum-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  const auto sets = doc.at("sets").get<std::vector<std::string>>();
  for (std::size_t k = 0; k < sets.size(); k++)
  {
    INFO(sets[k]);
    const auto want = HexList(doc.at("sum").at(sets[k]));
    const bool extrema = doc.at("max").contains(sets[k]);
    const auto hi = extrema ? HexList(doc.at("max").at(sets[k])) : std::vector<double>{};
    const auto lo = extrema ? HexList(doc.at("min").at(sets[k])) : std::vector<double>{};
    std::size_t max = 0, min = 0;
    for (std::size_t n = 0; n < want.size(); n++)
    {
      const auto v = Draws(sets[k], k, n);
      double a = n ? v[0] : 0.0, b = a;
      for (std::size_t i = 1; i < n; i++)
      {
        a = identv2::NumpyMaximum(a, v[i]);
        b = identv2::NumpyMinimum(b, v[i]);
      }
      max += extrema && n && !SameValue(a, hi[n - 1]);
      min += extrema && n && !SameValue(b, lo[n - 1]);
    }
    CHECK(want.size() == 401);
    CHECK(max == 0);
    CHECK(min == 0);
  }
  // numpy's maximum and minimum of opposite zeros, in either order (the IEEE rule).
  CHECK(!std::signbit(identv2::NumpyMaximum(-0.0, 0.0)));
  CHECK(!std::signbit(identv2::NumpyMaximum(0.0, -0.0)));
  CHECK(std::signbit(identv2::NumpyMinimum(0.0, -0.0)));
  CHECK(std::signbit(identv2::NumpyMinimum(-0.0, 0.0)));
}

TEST_CASE("IdentificationV2 statement run factor is the one sum rule's",
          "[identificationv2][Serial]")
{
  // _f_run over m = 2..400 nodes with one gap (its sum branch) on the draws of
  // sum-cases.json: Fsum of Fi + Fo over the nodes (round 19i, 10a_i:226), in any order of
  // the nodes; at two nodes equal to the 19h file's numpy sum (one addition).
  std::ifstream in(StatementData() / "sum-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  const auto want = HexList(doc.at("f_run"));
  const auto Fi = Draws("positive", 0, 401);
  auto Fo = Draws("cancel", 2, 401);
  std::transform(Fo.begin(), Fo.end(), Fo.begin(), [](double x) { return std::abs(x); });
  std::size_t differ = 0, small = 0;
  for (std::size_t m = 2; m < 401; m++)
  {
    std::vector<std::size_t> sel(m);
    std::iota(sel.begin(), sel.end(), 0);
    std::transform(sel.begin() + m / 2, sel.end(), sel.begin() + m / 2,
                   [](std::size_t i) { return i + 1; });
    std::vector<double> terms;
    for (const std::size_t i : sel)
    {
      terms.push_back(Fi[i] + Fo[i]);
    }
    std::reverse(terms.begin(), terms.end());
    differ += !SameBits(identv2::FRun(sel, Fi, Fo, false), identv2::Fsum(terms));
    small += m == 2 && !SameBits(identv2::FRun(sel, Fi, Fo, false), want[m - 2]);
  }
  CHECK(want.size() == 399);
  CHECK(differ == 0);
  CHECK(small == 0);
}

namespace
{

// THE ONE SUM RULE (round 19i, R19I-R4): Python's math.fsum of drawn cases
// (test/identificationv2/statement/gate_wrappers.py fsum; the values of lcg_values, a
// cancel case appends the negatives of the first half).
struct FsumCase
{
  int n, spread, cancel;
  const char *sum;
};
// Python 3.13.12's math.fsum (gate_wrappers.py fsum); a plain sum differs on 34 of 66.
const FsumCase kFsum[] = {
    {1, 0, 0, "-0x1.af62ce37827eep-1"},     {2, 0, 0, "-0x1.f243c9a63f23cp-2"},
    {3, 0, 0, "0x1.24689ef4dfb1cp-2"},      {5, 0, 0, "-0x1.94b0ddcb1e9b0p+0"},
    {8, 0, 0, "0x1.1d84d3e172babp+0"},      {9, 0, 0, "0x1.0bdb02d240d14p+1"},
    {16, 0, 0, "-0x1.de84386bfb7aap+0"},    {33, 0, 0, "0x1.a0301a6edc6c6p-1"},
    {64, 0, 0, "0x1.ff6b65e5f2629p+1"},     {100, 0, 0, "0x1.edc4e444090fep+3"},
    {400, 0, 0, "0x1.29a4ada95eb98p+3"},    {1, 0, 1, "-0x1.af62ce37827eep-1"},
    {2, 0, 1, "0x1.6b734b2f8613cp-2"},      {3, 0, 1, "0x1.20444b0c5948cp+0"},
    {5, 0, 1, "-0x1.5052a4dfc596bp+0"},     {8, 0, 1, "-0x1.d31bc69eca5b0p-4"},
    {9, 0, 1, "0x1.7f05184aac41cp+0"},      {16, 0, 1, "0x1.649ef559dc528p-2"},
    {33, 0, 1, "-0x1.19a727bbe9cd5p+1"},    {64, 0, 1, "0x1.62835ecd2faffp+0"},
    {100, 0, 1, "0x1.4f4871338e67fp+3"},    {400, 0, 1, "0x1.e879d57701a30p+3"},
    {1, 20, 0, "0x1.ea397ff06c38ep-18"},    {2, 20, 0, "0x1.eac0c62eb5c83p+3"},
    {3, 20, 0, "0x1.303b698d57588p-5"},     {5, 20, 0, "0x1.51de4a227c9b9p+14"},
    {8, 20, 0, "-0x1.1bf88fa8124fbp+16"},   {9, 20, 0, "0x1.976bc028fa813p+9"},
    {16, 20, 0, "0x1.4e208c10546d3p+15"},   {33, 20, 0, "0x1.3177107837cd7p+17"},
    {64, 20, 0, "-0x1.b43a986cf2e73p+20"},  {100, 20, 0, "-0x1.3dc02c8b6e1dfp+20"},
    {400, 20, 0, "0x1.d47eb57e45effp+20"},  {1, 20, 1, "0x1.ea397ff06c38ep-18"},
    {2, 20, 1, "0x1.38d4d61b75350p-20"},    {3, 20, 1, "0x1.301cb50cdebdcp-5"},
    {5, 20, 1, "0x1.51de49f9295ddp+14"},    {8, 20, 1, "0x1.80710ce57ff69p+13"},
    {9, 20, 1, "0x1.513d97994a215p+9"},     {16, 20, 1, "0x1.5b547e011101fp+15"},
    {33, 20, 1, "0x1.04037dba0cd17p+14"},   {64, 20, 1, "-0x1.bb475150a0ceap+19"},
    {100, 20, 1, "-0x1.3cc7a023cb0c2p+20"}, {400, 20, 1, "0x1.733cffb705177p+20"},
    {1, 60, 0, "0x1.1d721c4049a84p-45"},    {2, 60, 0, "-0x1.ec46f5ca743f8p+53"},
    {3, 60, 0, "-0x1.a26730ba4c7eep+1"},    {5, 60, 0, "0x1.228e32cbdd328p+13"},
    {8, 60, 0, "0x1.211ed5a352b64p+48"},    {9, 60, 0, "0x1.07e4608078bfdp+57"},
    {16, 60, 0, "-0x1.e8a42b8e11fc8p+52"},  {33, 60, 0, "-0x1.3200be885fa4ep+38"},
    {64, 60, 0, "-0x1.4be65005e6837p+59"},  {100, 60, 0, "-0x1.ad60e6f5bf7d2p+57"},
    {400, 60, 0, "0x1.ad5e1e56eb665p+58"},  {1, 60, 1, "0x1.1d721c4049a84p-45"},
    {2, 60, 1, "-0x1.ec46f5ca743f8p+53"},   {3, 60, 1, "-0x1.a26730bb6aff8p+1"},
    {5, 60, 1, "0x1.7f83b4ff3c119p+6"},     {8, 60, 1, "-0x1.a434128d395f7p-11"},
    {9, 60, 1, "0x1.8fa6658c6e089p+54"},    {16, 60, 1, "-0x1.edc159264d108p+52"},
    {33, 60, 1, "-0x1.237d3c41876e0p+38"},  {64, 60, 1, "-0x1.4aa73488d4899p+59"},
    {100, 60, 1, "-0x1.23d7eb49e5396p+57"}, {400, 60, 1, "0x1.ddf3dfda87c93p+56"},
};

// gate_wrappers.py lcg_values: the case's binary64 values, exactly as Python draws them;
// cancel appends the negatives of the first half (gate_wrappers.py fsum_case).
std::vector<double> FsumValues(int n, int spread, bool cancel)
{
  std::uint64_t s =
      static_cast<std::uint64_t>(n) * 1000 + static_cast<std::uint64_t>(spread);
  std::vector<double> v;
  for (int k = 0; k < n; k++)
  {
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    const auto m = static_cast<std::int64_t>((s >> 11) & ((1ULL << 53) - 1)) - (1LL << 52);
    s = s * 6364136223846793005ULL + 1442695040888963407ULL;
    const int e =
        static_cast<int>((s >> 33) % static_cast<std::uint64_t>(2 * spread + 1)) - spread;
    v.push_back(std::ldexp(static_cast<double>(m), e - 52));
  }
  for (int k = 0; cancel && k < n / 2; k++)
  {
    v.push_back(-v[k]);
  }
  return v;
}

}  // namespace

TEST_CASE("IdentificationV2 the one sum rule is correctly rounded",
          "[identificationv2][Serial]")
{
  // Round 19i's one sum rule (R19I-R4; guard_r19i.fsum_np, cumsum_cr, matmul_cr,
  // mean_cr): every case equals Python's math.fsum bit for bit in any order of its items;
  // every prefix of the running sum is the sum of that prefix; a product's entry is the
  // sum of its rounded products; a mean is the sum over the count. A plain left-to-right
  // sum misses 34 of the 66 cases.
  int plain_differs = 0;
  for (const auto &c : kFsum)
  {
    INFO("n " << c.n << ", spread " << c.spread << ", cancel " << c.cancel);
    auto v = FsumValues(c.n, c.spread, c.cancel != 0);
    const double want = std::strtod(c.sum, nullptr);
    CHECK(std::bit_cast<std::uint64_t>(identv2::Fsum(v)) ==
          std::bit_cast<std::uint64_t>(want));
    const auto prefix = identv2::CumsumCr(v);
    for (std::size_t i = 0; i < v.size(); i++)
    {
      CHECK(prefix[i] == identv2::Fsum(std::span<const double>(v).first(i + 1)));
    }
    CHECK(identv2::MeanCr(v) == want / static_cast<double>(v.size()));
    plain_differs += (std::accumulate(v.begin(), v.end(), 0.0) != want) ? 1 : 0;
    std::reverse(v.begin(), v.end());
    CHECK(identv2::Fsum(v) == want);
    std::rotate(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(v.size() / 3), v.end());
    CHECK(identv2::Fsum(v) == want);
  }
  CHECK(plain_differs == 34);
  // a product: A (3 x 2) of drawn values times B (2 x 4); then the transpose's (2 x 3)(3 x
  // 2)
  const auto a = FsumValues(6, 20, false), b = FsumValues(8, 20, false);
  const auto ab = identv2::MatmulCr(a, b, 3, 2, 4);
  for (std::size_t i = 0; i < 3; i++)
  {
    for (std::size_t j = 0; j < 4; j++)
    {
      const double p[2] = {a[2 * i] * b[j], a[2 * i + 1] * b[4 + j]};
      CHECK(ab[4 * i + j] == identv2::Fsum(p));
    }
  }
}

TEST_CASE("IdentificationV2 the sum rule's edge cases", "[identificationv2][Serial]")
{
  // guard_r19i's edge cases (test_guard_r19i.py): an exact zero is +0.0; items not all
  // finite give the IEEE answer; cancellation is exact; half-even across partials
  // (math.fsum([1e-16, 1, 1e16]) = 1e16 + 2); an empty sum is +0.0; a prefix after an
  // infinite item is the sequential IEEE prefix (np.cumsum).
  constexpr double inf = std::numeric_limits<double>::infinity();
  const double zeros[] = {-0.0, -0.0}, one_inf[] = {1.0, inf}, both[] = {inf, -inf};
  CHECK(identv2::Fsum(zeros) == 0.0);
  CHECK(!std::signbit(identv2::Fsum(zeros)));
  CHECK(!std::signbit(identv2::CumsumCr(zeros)[0]));
  CHECK(identv2::Fsum(one_inf) == inf);
  CHECK(std::isnan(identv2::Fsum(both)));
  const double cancel[] = {1e16, 1.0, -1e16}, even[] = {1e-16, 1.0, 1e16};
  CHECK(identv2::Fsum(cancel) == 1.0);
  CHECK(std::accumulate(std::begin(cancel), std::end(cancel), 0.0) != 1.0);
  CHECK(identv2::Fsum(even) == 10000000000000002.0);
  CHECK(identv2::Fsum({}) == 0.0);
  CHECK(!std::signbit(identv2::Fsum({})));
  const double tail[] = {1.0, inf, -2.0};
  const auto c = identv2::CumsumCr(tail);
  CHECK((c[0] == 1.0 && c[1] == inf && c[2] == inf));
}

TEST_CASE("IdentificationV2 the exact sum past its inline partials and at an overflow",
          "[identificationv2][Serial]")
{
  // The stack-first sum (MINORS-OWED 109: 32 partials inline, the heap beyond; the
  // finiteness test inside the loop) answers as before: 38 non-overlapping powers of two
  // 2^(-1070 + 55 k), then the negatives of all but the first, sum to that first one
  // exactly, every prefix correctly rounded (the expansion holds 38 partials at its
  // widest); a partial that overflows before an infinite item gives the items' IEEE answer
  // (-inf, not numpy's NaN), one that overflows among finite items numpy's pairwise sum
  // (+inf).
  constexpr double inf = std::numeric_limits<double>::infinity();
  std::vector<double> items;
  for (int k = 0; k < 38; k++)
  {
    items.push_back(std::ldexp(1.0, -1070 + 55 * k));
  }
  for (int k = 37; k > 0; k--)
  {
    items.push_back(-std::ldexp(1.0, -1070 + 55 * k));
  }
  CHECK(identv2::Fsum(items) == std::ldexp(1.0, -1070));
  const auto c = identv2::CumsumCr(items);
  for (int i = 0; i < 75; i++)
  {
    CAPTURE(i);
    CHECK(c[i] == std::ldexp(1.0, -1070 + 55 * (i < 38 ? i : 74 - i)));
  }
  const double before_inf[] = {1e308, 1e308, -inf}, finite[] = {1e308, 1e308, -1e308};
  CHECK(identv2::Fsum(before_inf) == -inf);
  CHECK(identv2::Fsum(finite) == inf);
  const auto d = identv2::CumsumCr(before_inf);
  CHECK((d[0] == 1e308 && d[1] == inf && std::isnan(d[2])));
  // Past the spill a LOW partial changes and the expansion shrinks back under 32 (the join
  // check's MINOR-1): the 38 powers, 3 x 2^-1070 (the lowest partial becomes 4 x 2^-1070),
  // the negatives of the top 37, then 1, -1 and 2^-1070: 5 x 2^-1070 exactly. A stack that
  // is read again once the heap holds 32 or fewer, or a shrink that drops the heap, gives
  // 4 or 2 x 2^-1070.
  std::vector<double> low;
  for (int k = 0; k < 38; k++)
  {
    low.push_back(std::ldexp(1.0, -1070 + 55 * k));
  }
  low.push_back(3.0 * std::ldexp(1.0, -1070));
  for (int k = 37; k > 0; k--)
  {
    low.push_back(-std::ldexp(1.0, -1070 + 55 * k));
  }
  low.insert(low.end(), {1.0, -1.0, std::ldexp(1.0, -1070)});
  CHECK(identv2::Fsum(low) == 5.0 * std::ldexp(1.0, -1070));
  CHECK(identv2::CumsumCr(low).back() == 5.0 * std::ldexp(1.0, -1070));
}

TEST_CASE("IdentificationV2 a scalar's square is libm's pow as the pinned files write it",
          "[identificationv2][Serial]")
{
  // The pinned files' x ** 2 of a Python float or a numpy float64 scalar (provider_r16_i.py
  // _f_radius's a ** 2; classify_r10a_i.py's Pm ** 2 and _hat_slope's st ** 2) is libm's
  // pow(x, 2): at x = 0x1.9a985b7202552p+6 (102.64878633631932) Python and numpy give
  // 10536.773336319335, one ulp below x * x (10536.773336319337; math.pow, numpy 2.5.5).
  volatile double x = 0x1.9a985b7202552p+6;
  CHECK(identv2::ScalarSquare(x) == 10536.773336319335);
  CHECK(x * x == 10536.773336319337);
  CHECK(identv2::ScalarSquare(3.0) == 9.0);
  CHECK(identv2::ScalarSquare(-0.5) == 0.25);
}

namespace
{

// Speed-up S-C (EXACT-SUM note): Fsum against FsumPartials and CumsumCr against
// CumsumCrPartials, bit for bit, every value.
bool SameSum(const std::vector<double> &x)
{
  bool same = SameBits(identv2::Fsum(x), identv2::FsumPartials(x));
  const auto a = identv2::CumsumCr(x), b = identv2::CumsumCrPartials(x);
  same = same && a.size() == b.size();
  for (std::size_t i = 0; same && i < a.size(); i++)
  {
    same = SameBits(a[i], b[i]);
  }
  return same;
}

// A double of random sign and mantissa, its exponent field in [lo, hi] (0: a subnormal).
double RandomDouble(std::mt19937_64 &g, std::uint64_t lo, std::uint64_t hi)
{
  const std::uint64_t e = std::uniform_int_distribution<std::uint64_t>(lo, hi)(g);
  const std::uint64_t m = g() & ((std::uint64_t(1) << 52) - 1), s = g() & 1;
  return std::bit_cast<double>((s << 63) | (e << 52) | m);
}

std::uint64_t ExponentField(double x)
{
  return (std::bit_cast<std::uint64_t>(x) >> 52) & 0x7FF;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 the exact sum's fast path gives the partials' bits on random sets",
    "[identificationv2][Serial]")
{
  // Fsum takes its fast path only where no partial can overflow; there both routines give
  // the correctly rounded sum. 100,000 seeded sets: sizes 0 to 64 (one in 50 up to 4,096),
  // a quarter of the items +-0, exponents over the whole range or within 60 of a centre
  // (cancellation), the overflow edge among them (then both take the partials).
  std::mt19937_64 g(20261206);
  const std::size_t sets = 100000;
  std::size_t same = 0, fast = 0;
  for (std::size_t k = 0; k < sets; k++)
  {
    const std::size_t n = (k % 50 == 0) ? g() % 4097 : g() % 65;
    const bool cluster = (k % 3) != 0;
    const std::uint64_t c = g() % 2047;
    const std::uint64_t lo = cluster && c > 60 ? c - 60 : 0,
                        hi = cluster ? std::min<std::uint64_t>(c + 60, 2046) : 2046;
    std::vector<double> x(n);
    std::uint64_t emax = 0;
    for (auto &v : x)
    {
      v = (g() % 4 == 0) ? ((g() & 1) ? -0.0 : 0.0) : RandomDouble(g, lo, hi);
      emax = (v != 0.0) ? std::max(emax, ExponentField(v)) : emax;
    }
    fast += (emax + std::bit_width(n) <= 2044);
    same += SameSum(x);
  }
  CHECK(same == sets);
  CHECK(fast > sets / 2);
}

TEST_CASE(
    "IdentificationV2 the exact sum's fast path on cancellation, ties, subnormals and "
    "the overflow edge",
    "[identificationv2][Serial]")
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  constexpr double big = std::numeric_limits<double>::max();
  constexpr double tiny = std::numeric_limits<double>::denorm_min();
  constexpr double mn = std::numeric_limits<double>::min();
  const double u = std::ldexp(1.0, -53), odd = 1.0 + 2 * u;
  // Every ordered set of one to three of these values, and each triple spread among zeros.
  const std::vector<double> sp{0.0,
                               -0.0,
                               1.0,
                               -1.0,
                               u,
                               -u,
                               u * u,
                               -u * u,
                               odd,
                               tiny,
                               -tiny,
                               mn,
                               -mn,
                               big,
                               -big,
                               std::ldexp(1.0, 1021),
                               inf,
                               -inf,
                               std::numeric_limits<double>::quiet_NaN()};
  std::size_t sets = 0, same = 0;
  for (const double a : sp)
  {
    same += SameSum({a}), sets++;
    for (const double b : sp)
    {
      same += SameSum({a, b}), sets++;
      for (const double c : sp)
      {
        same += SameSum({a, b, c}) + SameSum({-0.0, a, 0.0, b, 0.0, c, u}), sets += 2;
      }
    }
  }
  CHECK(same == sets);
  // Their values too: ties to even, above and below a tie, cancellation, signed zeros, a
  // subnormal result, an overflow (numpy's pairwise sum, as before).
  CHECK(identv2::Fsum(std::vector<double>{1.0, u}) == 1.0);
  CHECK(identv2::Fsum(std::vector<double>{0.0, 1.0, u, u * u}) == 1.0 + 2 * u);
  CHECK(identv2::Fsum(std::vector<double>{1.0, u, -u * u, -0.0}) == 1.0);
  CHECK(identv2::Fsum(std::vector<double>{odd, u}) == 1.0 + 4 * u);
  const double h = std::ldexp(1.0, 1000), l = std::ldexp(1.0, -1000);
  CHECK(identv2::Fsum(std::vector<double>{h, l, -h}) == l);
  CHECK(SameBits(identv2::Fsum(std::vector<double>{-0.0, -0.0}), 0.0));
  CHECK(SameBits(identv2::Fsum(std::vector<double>{-0.0, -5.0, 0.0}), -5.0));
  CHECK(SameBits(identv2::Fsum(std::vector<double>{mn, -tiny, 0.0}), mn - tiny));
  CHECK(identv2::Fsum(std::vector<double>{big, big}) == inf);
  // Long runs of zeros around a few items (the arc-length table's rows), and sets at the
  // edge of the fast path's condition (exponent field 2044 - the bits of n, and one above).
  std::vector<double> z(8192, 0.0);
  z[17] = 0.3, z[4000] = -1e-17, z[8191] = 2.5e-3, z[5] = -0.0, z[6] = 7.0;
  CHECK(SameSum(z));
  for (const std::size_t n : std::vector<std::size_t>{3, 7, 8, 1000})
  {
    for (const int de : {0, 1})
    {
      const int field = 2044 - static_cast<int>(std::bit_width(n)) + de;
      std::vector<double> x(n, std::ldexp(1.75, field - 1023));
      x[1] = -0.999 * x[1];
      CHECK(SameSum(x));
    }
  }
}

TEST_CASE("IdentificationV2 the point windows are their stated windows",
          "[identificationv2][Serial]")
{
  // Speed-up S-C, plan step 4: PointWindows::Of against its statement read point by point
  // (each position at most once; every position where the statement says so), on 10,000
  // seeded sets of 0 to 40 points with ties, both ends of [0, T] and the seam, windows
  // inside, across either end, wider than the loop and empty; a NaN point takes every one.
  std::mt19937_64 rng(20261206);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::size_t sets = 0, same = 0;
  for (int s = 0; s < 10000; s++)
  {
    const double T = (s % 3 == 0) ? 10.0 : 0.5 + 100.0 * u01(rng);
    const bool closed = s % 2 == 0;
    std::vector<double> q(rng() % 41);
    for (auto &x : q)
    {
      const auto r = rng() % 8;
      x = r == 0   ? 0.0
          : r == 1 ? T
          : r == 2 ? std::nextafter(T, 0.0)
          : r == 3 ? std::floor(4.0 * u01(rng)) * 0.25 * T
                   : T * u01(rng);
    }
    const double w = (rng() % 4 == 0) ? 1.5 * T * u01(rng) : 0.2 * T * u01(rng);
    double lo = -1.2 * T + 3.4 * T * u01(rng), hi = (rng() % 10 == 0) ? lo - w : lo + w;
    if (!q.empty() && rng() % 3 == 0)  // a window's ends on points (and their shifts)
    {
      const double s = (rng() % 2 == 0) ? 0.0 : (rng() % 2 == 0 ? T : -T);
      lo = q[rng() % q.size()] - s, hi = std::max(lo, q[rng() % q.size()] + s);
    }
    identv2::PointWindows pw(q);
    const auto got = pw.Of(lo, hi, T, closed);
    std::vector<std::size_t> want;
    const bool every =
        !(lo <= hi) || (closed && (std::any_of(q.begin(), q.end(),
                                               [T](double x) { return x < 0 || x > T; }) ||
                                   !(hi - lo < T) || !(lo > -T) || !(hi < 2.0 * T)));
    for (std::size_t i = 0; i < q.size(); i++)
    {
      const bool in = (lo <= q[i] && q[i] <= hi) ||
                      (closed && lo <= 0.0 && lo + T <= q[i]) ||
                      (closed && hi >= T && q[i] <= hi - T);
      if (every || in)
      {
        want.push_back(i);
      }
    }
    std::vector<std::size_t> g(got.begin(), got.end());
    std::sort(g.begin(), g.end());
    sets++;
    same += (g == want);
  }
  CHECK(same == sets);
  std::vector<double> q{1.0, std::nan(""), 3.0};
  identv2::PointWindows pw(q);
  CHECK(pw.Of(0.5, 1.5, 10.0, false).size() == 3);
  CHECK(identv2::PointWindows(std::vector<double>{}).Of(0.0, 1.0, 10.0, true).empty());
}
