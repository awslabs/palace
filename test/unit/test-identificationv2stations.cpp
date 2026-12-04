// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// THE SECTIONS AT THEIR STATIONS (package P7, commit p7-5; design note 7.1, 7.3, 7.4, 7.5,
// 19.6; rulings P7-R4, P7-R5): the Gauss-Legendre rule, the breakpoints of a stretch on the
// current mesh, the stations; then the placed wall, the 1D walk with exact clipping, the
// per-piece form, the K-vector and the owner's station sum (T-QUAD stations; no station
// served twice; ranks 1, 2, 5, 8 bit-equal).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <set>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2stations.hpp"

using namespace palace::identv2;

TEST_CASE("IdentificationV2 stations: the Gauss-Legendre rule is exact to degree 2n - 1",
          "[identificationv2][Serial]")
{
  // Every monomial x^d, d <= 2n - 1, integrates to its closed form on [-1, 1] within 4 ulp
  // of 2; the nodes ascend and are symmetric bit for bit; x^(2n) is NOT integrated exactly
  // (the rule has n points, not more).
  for (int n = 1; n <= 9; n++)
  {
    const auto r = GaussLegendre(n);
    REQUIRE(r.x.size() == static_cast<std::size_t>(n));
    for (int d = 0; d <= 2 * n; d++)
    {
      double s = 0.0;
      for (int i = 0; i < n; i++)
      {
        s += r.w[i] * std::pow(r.x[i], d);
      }
      const double exact = (d % 2 == 1) ? 0.0 : 2.0 / (d + 1);
      if (d <= 2 * n - 1)
      {
        CHECK(std::abs(s - exact) <= 1.0e-15);
      }
      else
      {
        CHECK(std::abs(s - exact) > 1.0e-6);
      }
    }
    for (int i = 0; i < n; i++)
    {
      CHECK(r.x[i] == -r.x[n - 1 - i]);
      CHECK(r.w[i] == r.w[n - 1 - i]);
      CHECK((i == 0 || r.x[i - 1] < r.x[i]));
    }
  }
  CHECK_THROWS(GaussLegendre(0));
}

TEST_CASE("IdentificationV2 stations: the breakpoints of a stretch on the current mesh",
          "[identificationv2][Serial]")
{
  // A polyline of two segments (3 and 4 um, a right angle at xi = 3); the span [1, 6].
  const std::vector<double> polyline = {0, 0, 0, 3, 0, 0, 3, 4, 0};
  const auto s = PolylineArclengths(polyline);
  REQUIRE(s == std::vector<double>{0.0, 3.0, 7.0});
  const double tol = 1.0e-5;
  // Mesh nodes: 2 and 5 kept; 3 + 1e-9 within tol of the anchor 3 (the polyline's vertex);
  // 1 + 1e-7 within tol of the span's end; 2 + 1e-8 a second read of the node 2 (dropped);
  // 0.5 and 6.5 outside the span. Any order gives the same bits.
  std::vector<double> nodes = {5.0, 3.0 + 1e-9, 2.0, 1.0 + 1e-7, 0.5, 6.5, 2.0 + 1e-8, 4.5};
  const std::vector<double> want = {1.0, 2.0, 3.0, 4.5, 5.0, 6.0};
  CHECK(StationBreakpoints(s, 1.0, 6.0, nodes, tol) == want);
  std::reverse(nodes.begin(), nodes.end());
  CHECK(StationBreakpoints(s, 1.0, 6.0, nodes, tol) == want);
  CHECK_THROWS(StationBreakpoints(s, 6.0, 1.0, nodes, tol));
  // A mesh node off the polyline by more than tol is no node of the stretch; on it, its
  // arclength (the nearest segment; the first of equal distance: the corner reads xi 3).
  CHECK(!ArclengthOnPolyline(polyline, s, {3.0, 2.0, 2.0 * tol}, tol).has_value());
  CHECK(*ArclengthOnPolyline(polyline, s, {3.0, 2.0, 0.5 * tol}, tol) == 5.0);
  CHECK(*ArclengthOnPolyline(polyline, s, {3.0, 0.0, 0.0}, tol) == 3.0);
}

TEST_CASE("IdentificationV2 stations: p + 1 and p + 2 stations tile every sub-interval",
          "[identificationv2][Serial]")
{
  // Per sub-interval its p + 1 stations then its p + 2 (design note 7.1), each on the
  // polyline segment holding it with that segment's tangent; the weights of each set sum to
  // the span's length; a polynomial in xi of degree 2p + 1 integrates exactly by set 0.
  const std::vector<double> polyline = {0, 0, 0, 3, 0, 0, 3, 4, 0};
  const auto s = PolylineArclengths(polyline);
  const std::vector<double> bp = {1.0, 2.0, 3.0, 4.5, 5.0, 6.0};
  for (int p = 1; p <= 4; p++)
  {
    const auto st = MakeStations(polyline, s, bp, p);
    REQUIRE(st.size() == (bp.size() - 1) * static_cast<std::size_t>(2 * p + 3));
    double w[2] = {0.0, 0.0}, f[2] = {0.0, 0.0};
    for (const auto &x : st)
    {
      w[x.set] += x.weight;
      f[x.set] += x.weight * std::pow(x.xi - 3.5, 2 * p + 1 + x.set);
      CHECK(x.xi > bp[x.interval]);
      CHECK(x.xi < bp[x.interval + 1]);
      const bool first = x.xi < 3.0;
      CHECK(x.tangent ==
            (first ? std::array<double, 3>{1, 0, 0} : std::array<double, 3>{0, 1, 0}));
      CHECK(x.point[first ? 0 : 1] == (first ? x.xi : x.xi - 3.0));
    }
    for (int set = 0; set < 2; set++)
    {
      const int d = 2 * p + 1 + set;
      const double exact = (std::pow(2.5, d + 1) - std::pow(-2.5, d + 1)) / (d + 1);
      CHECK(std::abs(w[set] - 5.0) <= 1.0e-14);
      CHECK(std::abs(f[set] - exact) <= 1.0e-12 * std::abs(std::pow(2.5, d + 1)));
    }
  }
}
