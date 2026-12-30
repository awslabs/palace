// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// The cut-cell rule of the energy-consistent total (palace/models/cutcellrule.hpp): its
// known answers first (design note v2 (g), ERRATA E1, E2, E6, E8), each asserted.

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fmt/format.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fem/bilinearform.hpp"
#include "fem/coefficient.hpp"
#include "fem/fespace.hpp"
#include "fem/integrator.hpp"
#include "fem/mesh.hpp"
#include "linalg/vector.hpp"
#include "models/cutcelloutput.hpp"
#include "models/cutcellrule.hpp"
#include "utils/communication.hpp"
#include "utils/iodata.hpp"

namespace palace
{

namespace
{

using cutcell::CellIndicator;
using cutcell::Mode;
using cutcell::Segment;
using Vertices = std::array<std::array<double, 3>, 4>;

// The prototype's synthetic cell (idv2-econs tools/test_cutcell.py): slot 0 one segment,
// slot 1 its collinear neighbour and a bent one; R = 1. With every slot set to 0 it is the
// prototype's tube (the union of the two cells).
std::vector<Segment> PrototypeSegments(bool tube)
{
  const int other = tube ? 0 : 1;
  return {{0, {0.0, 0.0, 0.0}, {3.0, 0.0, 0.0}},
          {other, {3.0, 0.0, 0.0}, {3.0, 0.0, 0.0}},
          {other, {-2.0, 1.2, 0.0}, {2.0, -1.2, 0.0}}};
}

// The densities of the prototype's fixture: 1, x, y, z and |x|^6 (degree 6 = 2p - 2 at p
// 4).
void PrototypeDensity(const mfem::Vector &x, mfem::Vector &f)
{
  const double r2 = x * x;
  f(0) = 1.0;
  f(1) = x(0);
  f(2) = x(1);
  f(3) = x(2);
  f(4) = r2 * r2 * r2;
}

// One affine tetrahedron with its vertices in the given order.
struct OneTet
{
  mfem::Linear3DFiniteElement fe;
  mfem::IsoparametricTransformation T;
  explicit OneTet(const Vertices &X)
  {
    T.SetFE(&fe);
    auto &P = T.GetPointMat();
    P.SetSize(3, 4);
    for (int v = 0; v < 4; v++)
    {
      for (int d = 0; d < 3; d++)
      {
        P(d, v) = X[v][d];
      }
    }
  }
};

// The cell integrals of a density over one element at levels 2 and 3 (|J|: either
// orientation).
std::array<std::vector<double>, 2> ElementIntegrals(mfem::ElementTransformation &T,
                                                    const CellIndicator &cell, int order,
                                                    int nc, const cutcell::Density &f,
                                                    Mode mode = Mode::PRUNED)
{
  std::array<std::vector<double>, 2> sums = {std::vector<double>(nc, 0.0),
                                             std::vector<double>(nc, 0.0)};
  cutcell::ElementRules rules;
  if (!cutcell::BuildElementRules(T, cell, order, rules, mode))
  {
    return sums;
  }
  mfem::Vector x(T.GetSpaceDim()), values(nc);
  for (int l = 0; l < 2; l++)
  {
    for (int i = 0; i < rules.level[l].GetNPoints(); i++)
    {
      const auto &ip = rules.level[l].IntPoint(i);
      T.SetIntPoint(&ip);
      T.Transform(ip, x);
      f(x, values);
      for (int c = 0; c < nc; c++)
      {
        sums[l][c] += ip.weight * std::abs(T.Weight()) * values(c);
      }
    }
  }
  return sums;
}

// Random tetrahedra about the prototype's cell, as its test draws them (its own seed).
std::vector<Vertices> RandomTets(int n, unsigned seed)
{
  std::mt19937 gen(seed);
  std::uniform_real_distribution<double> center(-1.6, 1.6);
  std::normal_distribution<double> spread(0.0, 0.35);
  std::vector<Vertices> tets(n);
  for (auto &X : tets)
  {
    const double c[3] = {center(gen) + 1.5, center(gen), center(gen)};
    for (auto &v : X)
    {
      for (int d = 0; d < 3; d++)
      {
        v[d] = c[d] + spread(gen);
      }
    }
  }
  return tets;
}

// The prototype's three hand-made cut tetrahedra (idv2-ecell tools/proto_ref.py).
const std::vector<Vertices> kHandTets = {
    {{{0.3, -0.4, 0.2}, {1.9, 0.5, -0.6}, {0.8, 1.4, 0.3}, {1.2, -0.2, 1.3}}},
    {{{2.4, 0.6, -0.5}, {3.7, -0.3, 0.4}, {2.9, 1.1, 0.9}, {3.1, -0.9, -0.8}}},
    {{{-0.6, 0.3, -0.2}, {0.7, 0.9, 0.5}, {-0.3, -0.8, 0.6}, {0.4, 0.2, -1.1}}}};

}  // namespace

TEST_CASE("CutCellRule exact to degree 2p - 2 on a whole element", "[CutCell][Serial]")
{
  // A whole element (the cell holds it) takes its own order-(2p - 2) rule when pruned and
  // 64 / 512 sub-tetrahedra each with that rule when uniform: both exact for every monomial
  // of degree <= 2p - 2 on the reference tetrahedron (a! b! c! / (a + b + c + 3)!), within
  // 1e-12 relative (the roundoff of up to 12,288 terms).
  const Vertices reference = {
      {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
  const CellIndicator cell({{0, {0.25, 0.25, 0.25}, {0.0, 0.0, 0.0}}}, 10.0, 0.0, 0, 3);
  for (int p = 1; p <= 4; p++)
  {
    const int q = 2 * p - 2;
    std::vector<std::array<int, 3>> powers;
    for (int a = 0; a <= q; a++)
    {
      for (int b = 0; a + b <= q; b++)
      {
        for (int c = 0; a + b + c <= q; c++)
        {
          powers.push_back({a, b, c});
        }
      }
    }
    const int nc = static_cast<int>(powers.size());
    auto f = [&](const mfem::Vector &x, mfem::Vector &v)
    {
      for (int k = 0; k < nc; k++)
      {
        v(k) = std::pow(x(0), powers[k][0]) * std::pow(x(1), powers[k][1]) *
               std::pow(x(2), powers[k][2]);
      }
    };
    for (const auto mode : {Mode::PRUNED, Mode::UNIFORM})
    {
      OneTet tet(reference);
      const auto sums = ElementIntegrals(tet.T, cell, q, nc, f, mode);
      double worst = 0.0;
      for (int k = 0; k < nc; k++)
      {
        const auto &[a, b, c] = powers[k];
        const double exact = std::tgamma(a + 1) * std::tgamma(b + 1) * std::tgamma(c + 1) /
                             std::tgamma(a + b + c + 4);
        for (int l = 0; l < 2; l++)
        {
          worst = std::max(worst, std::abs(sums[l][k] / exact - 1.0));
        }
      }
      INFO("p = " << p << (mode == Mode::PRUNED ? " pruned" : " uniform"));
      CHECK(worst <= 1e-12);
    }
  }
}

TEST_CASE("CutCellRule 24 vertex orders agree", "[CutCell][Serial]")
{
  // The shortest diagonal with its geometric tie and the symmetric 24-point rule make the
  // rule a function of the element's geometry alone (design note (e2) (i); the prototype's
  // KA4 2.7e-15): 24 orders of the hand-made and 20 random cut tetrahedra, both cells.
  auto tets = RandomTets(20, 7);
  tets.insert(tets.end(), kHandTets.begin(), kHandTets.end());
  for (const bool tube : {false, true})
  {
    const CellIndicator cell(PrototypeSegments(tube), 1.0, 1e-12, 0, 3);
    std::array<std::array<double, 5>, 2> scale = {}, spread = {};
    for (const auto &X : tets)
    {
      std::array<int, 4> order = {0, 1, 2, 3};
      std::array<std::vector<double>, 2> base;
      bool have_base = false;
      do
      {
        const Vertices Y = {X[order[0]], X[order[1]], X[order[2]], X[order[3]]};
        OneTet tet(Y);
        const auto sums = ElementIntegrals(tet.T, cell, 6, 5, PrototypeDensity);
        if (!have_base)
        {
          base = sums;
          have_base = true;
        }
        for (int l = 0; l < 2; l++)
        {
          for (int c = 0; c < 5; c++)
          {
            scale[l][c] = std::max(scale[l][c], std::abs(base[l][c]));
            spread[l][c] = std::max(spread[l][c], std::abs(sums[l][c] - base[l][c]));
          }
        }
      } while (std::next_permutation(order.begin(), order.end()));
    }
    double worst = 0.0;
    for (int l = 0; l < 2; l++)
    {
      for (int c = 0; c < 5; c++)
      {
        worst = std::max(worst, spread[l][c] / scale[l][c]);
      }
    }
    INFO((tube ? "tube" : "owned cell") << ": the 24 orders' largest spread " << worst);
    CHECK(worst <= 1e-13);
  }
}

TEST_CASE("CutCellRule a tied diagonal splits by the smaller lower end",
          "[CutCell][Serial]")
{
  // A Kuhn tetrahedron's octahedron has two equal shortest diagonals (M02-M13 and M03-M12)
  // at every level; the rule splits along the one whose lower end is lexicographically
  // smaller. The 24 vertex orders agree under either choice, so the choice is pinned by the
  // level-3 volume of one cut Kuhn tetrahedron (exact binary coordinates: the tie is
  // exact). The pinned value (level 3, p 4) is the rule's at the reviewed choice, which an
  // independent red rule in physical coordinates matched within 6.6e-14 on 120 tied
  // tetrahedra of a Kuhn lattice; the larger lower end gives 0.8957157 (-5.9e-4).
  const Vertices X = {{{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {2.0, 2.0, 0.0}, {2.0, 2.0, 2.0}}};
  const CellIndicator cell({{0, {1.4, 0.6, -1.0}, {0.3, 0.2, 4.0}}}, 0.7, 1e-12, 0, 3);
  const double pinned = 8.96246937367479624e-01;
  auto volume = [](const mfem::Vector &, mfem::Vector &f) { f(0) = 1.0; };
  std::array<int, 4> order = {0, 1, 2, 3};
  do
  {
    OneTet tet({X[order[0]], X[order[1]], X[order[2]], X[order[3]]});
    const auto v = ElementIntegrals(tet.T, cell, 4, 1, volume);
    if (order[0] == 0 && order[3] == 3 && order[1] == 1)
    {
      fmt::print("CutCellRule tied Kuhn tetrahedron: level 2 {:.17e}, level 3 {:.17e}\n",
                 v[0][0], v[1][0]);
    }
    CHECK(std::abs(v[1][0] / pinned - 1.0) <= 1e-12);
  } while (std::next_permutation(order.begin(), order.end()));
}

TEST_CASE("CutCellRule pruned equals uniform", "[CutCell][Serial]")
{
  // Sub-tetrahedra proved wholly in or out are taken whole or dropped: on an affine element
  // with a density of degree 2p - 2 that is the uniform rule's number up to the roundoff of
  // a long sum (ERRATA E8: 1e-11 relative; the prototype's KA5 1.4e-12 in double).
  const auto tets = RandomTets(60, 5);
  for (const bool tube : {false, true})
  {
    const CellIndicator cell(PrototypeSegments(tube), 1.0, 1e-12, 0, 3);
    std::array<std::array<double, 5>, 2> pruned = {}, uniform = {};
    for (const auto &X : tets)
    {
      OneTet tet(X);
      const auto p = ElementIntegrals(tet.T, cell, 6, 5, PrototypeDensity, Mode::PRUNED);
      const auto u = ElementIntegrals(tet.T, cell, 6, 5, PrototypeDensity, Mode::UNIFORM);
      for (int l = 0; l < 2; l++)
      {
        for (int c = 0; c < 5; c++)
        {
          pruned[l][c] += p[l][c];
          uniform[l][c] += u[l][c];
        }
      }
    }
    double worst = 0.0;
    for (int l = 0; l < 2; l++)
    {
      for (int c = 0; c < 5; c++)
      {
        worst = std::max(worst,
                         std::abs(pruned[l][c] - uniform[l][c]) / std::abs(uniform[l][c]));
      }
    }
    INFO((tube ? "tube" : "owned cell") << ": pruned against uniform " << worst);
    CHECK(worst <= 1e-11);
    CHECK(uniform[1][0] > 0.1);  // the fixture's tetrahedra do meet the cell
  }
}

TEST_CASE("CutCellRule a polynomial density in cut elements against the prototype",
          "[CutCell][Serial]")
{
  // idv2-econs tools/cutcell.py (read-only) on the hand-made tetrahedra, densities 1, x, y,
  // z, |x|^6, levels 2 and 3, printed to 17 digits by idv2-ecell tools/proto_ref.py. Bar
  // 1e-12 relative: two codes' summation orders (the same sub-tetrahedra, points and
  // weights). The owned cell's third tetrahedron holds the wedge at the bend where the
  // owned segment and its neighbour share a vertex: there both feet are that vertex and the
  // distances tie; the prototype's exact d0 <= d1 splits the wedge by roundoff (its volume
  // 0.2694 at level 3), the product gives it to the smaller slot as the ownership reader
  // does: the values are the prototype's with the reader's tie (tools/proto_ref.py tie).
  const double expected[2][3][2][5] = {
      {{{0.62300123509421601, 0.65654251135634689, 0.18914560540435105, 0.17941989724173676,
         3.3616333210437452},
        {0.62411918500746633, 0.65765405153987833, 0.18961944892831711, 0.18016160271995629,
         3.3703900308734478}},
       {{0.03983167965547281, 0.11335632070276906, 0.011674473307539764,
         -0.0032756759441138292, 23.763808400080016},
        {0.039473177451616874, 0.11229851865043111, 0.011550444403927303,
         -0.0033347745284941287, 23.487791532062072}},
       {{0.28131777854662793, 0.050678532956307851, 0.045046407080728837,
         -0.011401190912951296, 0.025497836569309554},
        {0.28118002385227936, 0.05101861245511205, 0.045738026507710965,
         -0.011746888834354348, 0.025456890997659656}}},
      {{{0.62300123509421712, 0.65654251135634656, 0.18914560540435105, 0.17941989724173671,
         3.3616333210437448},
        {0.62411918500746033, 0.6576540515398781, 0.18961944892831695, 0.18016160271995599,
         3.3703900308734474}},
       {{0.086551684490559055, 0.26193150992935232, 0.0099740080483872121,
         -0.00079119319802597836, 76.006962153473651},
        {0.086385952748820022, 0.26145135188499369, 0.0098613421899831858,
         -0.00086267016938125084, 75.867922671282329}},
       {{0.4632443569166324, 0.023041221753113104, 0.069464999365408925,
         -0.022761450429467277, 0.027120806526010975},
        {0.46331909497871721, 0.023061847527699797, 0.069483775804786652,
         -0.022860412536337707, 0.027175660217336504}}}};
  double worst = 0.0;
  for (int w = 0; w < 2; w++)
  {
    const CellIndicator cell(PrototypeSegments(w == 1), 1.0, 1e-12, 0, 3);
    for (int t = 0; t < 3; t++)
    {
      OneTet tet(kHandTets[t]);
      const auto sums = ElementIntegrals(tet.T, cell, 6, 5, PrototypeDensity);
      for (int l = 0; l < 2; l++)
      {
        for (int c = 0; c < 5; c++)
        {
          const double d = std::abs(sums[l][c] / expected[w][t][l][c] - 1.0);
          if (d > 1e-12)
          {
            fmt::print(
                "CutCellRule prototype: cell {:d}, tet {:d}, level {:d}, density {:d}: "
                "{:.17g} against {:.17g}\n",
                w, t, cutcell::kLevels[l], c, sums[l][c], expected[w][t][l][c]);
          }
          worst = std::max(worst, d);
        }
      }
    }
  }
  INFO("the largest relative difference from the prototype " << worst);
  CHECK(worst <= 1e-12);
}

namespace
{

// Volume and first moments of a cell at levels 2 and 3 ([level][1, x, y, z]), the field's
// order 4 (the 24-point rule a sub-tetrahedron, as the legs).
std::array<std::vector<double>, 2> CellMoments(mfem::Mesh &mesh, const CellIndicator &cell)
{
  const int dim = mesh.SpaceDimension();
  return cutcell::IntegrateDensity(mesh, cell, 4, dim + 1,
                                   [dim](const mfem::Vector &x, mfem::Vector &f)
                                   {
                                     f(0) = 1.0;
                                     for (int d = 0; d < dim; d++)
                                     {
                                       f(d + 1) = x(d);
                                     }
                                   });
}

// The level errors of a cell's volume (relative) and centroid (over R) against a closed
// form, printed; returns the larger of the two at level 3.
double LevelErrors(const std::string &name, const std::array<std::vector<double>, 2> &m,
                   double volume, const std::array<double, 3> &centroid, double R, int dim)
{
  double worst = 0.0;
  for (int l = 0; l < 2; l++)
  {
    const double dv = m[l][0] / volume - 1.0;
    double dc = 0.0;
    for (int d = 0; d < dim; d++)
    {
      dc = std::max(dc, std::abs(m[l][d + 1] / m[l][0] - centroid[d]) / R);
    }
    fmt::print("CutCellRule {}: level {:d}: volume {:.12e} (closed form {:.12e}, error "
               "{:+.3e}), centroid error {:.3e} R\n",
               name, cutcell::kLevels[l], m[l][0], volume, dv, dc);
    if (l == 1)
    {
      worst = std::max(std::abs(dv), dc);
    }
  }
  return worst;
}

}  // namespace

TEST_CASE("CutCellRule closed forms: a sphere, a straight tube, turns of 22.5 and 90 deg",
          "[CutCell][Serial]")
{
  // ERRATA E2's known answers with no film: a point site's ball (4/3) pi R^3; a straight
  // owned segment between collinear neighbours pi R^2 L; two owned arms with a turn theta
  // pi R^2 (L1 + L2) + (2/3) R^3 (theta - 2 tan(theta / 2)) (the outer spherical wedge less
  // the arms' inner overlap), the centroid from the same pieces' moments. Bar at level 3:
  // 1e-3 (ERRATA E1's flag bar), on tetrahedra of edge 0.5 R (the thick legs' class).
  const double R = 1.0, pi = std::numbers::pi;
  auto mesh =
      mfem::Mesh::MakeCartesian3D(10, 12, 8, mfem::Element::TETRAHEDRON, 5.0, 6.0, 4.0);
  const double tol = 1e-12 * R;
  {
    const CellIndicator ball({{0, {2.5, 3.0, 2.0}, {0.0, 0.0, 0.0}}}, R, tol, 0, 3);
    CHECK(LevelErrors("sphere", CellMoments(mesh, ball), 4.0 / 3.0 * pi * R * R * R,
                      {2.5, 3.0, 2.0}, R, 3) <= 1e-3);
  }
  {
    const CellIndicator tube({{1, {-1.0, 3.0, 2.0}, {2.0, 0.0, 0.0}},
                              {0, {1.0, 3.0, 2.0}, {2.5, 0.0, 0.0}},
                              {1, {3.5, 3.0, 2.0}, {2.0, 0.0, 0.0}}},
                             R, tol, 0, 3);
    CHECK(LevelErrors("straight tube", CellMoments(mesh, tube), pi * R * R * 2.5,
                      {2.25, 3.0, 2.0}, R, 3) <= 1e-3);
  }
  {
    // Two parallel segments 1.2 R apart (owned slot 0 at y = 3.6, not owned slot 1 at y =
    // 2.4), each between collinear neighbours of slot 2 (ruling P7-R57): the foot over all
    // segments stops the owned cell at the mid-plane: L times the disk less the segment
    // beyond the bisector, its centroid moved away by (2/3) (R^2 - d^2)^(3/2) / area.
    const double L = 2.5, d = 0.6 * R;
    const double segment = R * R * std::acos(d / R) - d * std::sqrt(R * R - d * d);
    const double area = pi * R * R - segment;
    std::vector<Segment> segments;
    for (const double y : {3.6, 2.4})
    {
      const int slot = (y > 3.0) ? 0 : 1;
      segments.push_back({2, {-1.0, y, 2.0}, {2.0, 0.0, 0.0}});
      segments.push_back({slot, {1.0, y, 2.0}, {L, 0.0, 0.0}});
      segments.push_back({2, {1.0 + L, y, 2.0}, {2.0, 0.0, 0.0}});
    }
    const CellIndicator pair(segments, R, tol, 0, 3);
    CHECK(LevelErrors(
              "two parallel segments 1.2 R apart", CellMoments(mesh, pair), area * L,
              {1.0 + 0.5 * L, 3.6 + 2.0 / 3.0 * std::pow(R * R - d * d, 1.5) / area, 2.0},
              R, 3) <= 1e-3);
  }
  for (const double degrees : {22.5, 90.0})
  {
    // Arm 1 along +x into the vertex v, arm 2 turned by theta (left), arms of 2 R.
    const double theta = degrees * pi / 180.0, L = 2.0 * R;
    const std::array<double, 3> v = {2.5, 2.0, 2.0}, t1 = {1.0, 0.0, 0.0},
                                t2 = {std::cos(theta), std::sin(theta), 0.0};
    const std::array<double, 3> a = {v[0] - L, v[1], v[2]},
                                b = {v[0] + L * t2[0], v[1] + L * t2[1], v[2]};
    const CellIndicator turn({{1, {a[0] - L, a[1], a[2]}, {L, 0.0, 0.0}},
                              {0, a, {L, 0.0, 0.0}},
                              {0, v, {L * t2[0], L * t2[1], 0.0}},
                              {1, b, {L * t2[0], L * t2[1], 0.0}}},
                             R, tol, 0, 3);
    const double volume = pi * R * R * 2.0 * L +
                          2.0 / 3.0 * R * R * R * (theta - 2.0 * std::tan(theta / 2.0));
    // The moments about v: the arms at their mid-points, the outer wedge (pi / 4) R^4
    // sin(theta / 2) along -b, the inner overlap (pi / 8) R^4 tan(theta / 2) (cos + sec)
    // (theta / 2) along b, b the inner bisector of the arms' inner normals n1, n2.
    const double n1[2] = {-t1[1], t1[0]}, n2[2] = {-t2[1], t2[0]};
    const double nb = std::hypot(n1[0] + n2[0], n1[1] + n2[1]);
    const double bisector[2] = {(n1[0] + n2[0]) / nb, (n1[1] + n2[1]) / nb};
    const double h = theta / 2.0;
    const double wedge = pi / 4.0 * std::pow(R, 4) * std::sin(h),
                 overlap = pi / 8.0 * std::pow(R, 4) * std::tan(h) *
                           (std::cos(h) + 1.0 / std::cos(h));
    std::array<double, 3> centroid = v;
    for (int d = 0; d < 2; d++)
    {
      const double moment =
          pi * R * R * L * 0.5 * L * (t2[d] - t1[d]) - (wedge + overlap) * bisector[d];
      centroid[d] += moment / volume;
    }
    CHECK(LevelErrors(fmt::format("turn of {:g} deg", degrees), CellMoments(mesh, turn),
                      volume, centroid, R, 3) <= 1e-3);
  }
}

namespace
{

// A Cartesian triangle mesh of [0, 4]^2 with edge h less the elements whose centroid lies
// in the box [lo, hi] (a film is not meshed).
mfem::Mesh SquareWithHole(double h, const std::array<double, 2> &lo,
                          const std::array<double, 2> &hi)
{
  const int n = static_cast<int>(std::lround(4.0 / h));
  auto full = mfem::Mesh::MakeCartesian2D(n, n, mfem::Element::TRIANGLE, true, 4.0, 4.0);
  std::vector<int> kept;
  for (int e = 0; e < full.GetNE(); e++)
  {
    mfem::Array<int> v;
    full.GetElementVertices(e, v);
    double c[2] = {};
    for (int k = 0; k < 3; k++)
    {
      c[0] += full.GetVertex(v[k])[0] / 3.0;
      c[1] += full.GetVertex(v[k])[1] / 3.0;
    }
    if (!(c[0] > lo[0] && c[0] < hi[0] && c[1] > lo[1] && c[1] < hi[1]))
    {
      kept.push_back(e);
    }
  }
  mfem::Mesh mesh(2, full.GetNV(), static_cast<int>(kept.size()), 0, 2);
  for (int v = 0; v < full.GetNV(); v++)
  {
    mesh.AddVertex(full.GetVertex(v));
  }
  for (const int e : kept)
  {
    mfem::Array<int> v;
    full.GetElementVertices(e, v);
    mesh.AddTriangle(v.GetData(), 1);
  }
  mesh.FinalizeTriMesh(1, 0, true);
  mesh.RemoveUnusedVertices();
  mesh.GenerateBoundaryElements();
  mesh.FinalizeTopology();
  mesh.Finalize();
  return mesh;
}

}  // namespace

TEST_CASE("CutCellRule 2D closed forms: a disk, two overlapping disks, a film corner",
          "[CutCell][Serial]")
{
  // Red sub-triangles, the same rule, the 2D distance to point sites (ruling P7-R56): a
  // disk pi R^2; two sites at a < 2 R: each cell the disk less the segment beyond the
  // bisector (R^2 acos(d / R) - d sqrt(R^2 - d^2), d = a / 2; its moment (2/3) (R^2 -
  // d^2)^(3/2)); a site at the corner of an unmeshed film of thickness t < R: the disk less
  // the strip under it (its area and moments in closed form). Triangles of edge R / 4 (a
  // section's fine mesh); bar at level 3 1e-3 (ERRATA E1).
  const double R = 1.0, pi = std::numbers::pi, tol = 1e-12 * R;
  auto mesh = mfem::Mesh::MakeCartesian2D(16, 16, mfem::Element::TRIANGLE, true, 4.0, 4.0);
  {
    const CellIndicator disk({{0, {2.0, 2.0, 0.0}, {0.0, 0.0, 0.0}}}, R, tol, 0, 2);
    CHECK(LevelErrors("disk", CellMoments(mesh, disk), pi * R * R, {2.0, 2.0, 0.0}, R, 2) <=
          1e-3);
  }
  {
    // Two metal ends 1.2 R apart on one sheet (ruling P7-R57): each cell stops at the
    // bisector; the two cells' areas sum to the union's, 2 pi R^2 less the lens.
    const double a = 1.2 * R, d = a / 2.0;
    const double segment = R * R * std::acos(d / R) - d * std::sqrt(R * R - d * d);
    const double area = pi * R * R - segment;
    const double shift = 2.0 / 3.0 * std::pow(R * R - d * d, 1.5) / area;
    double both = 0.0;
    for (const int slot : {0, 1})
    {
      const CellIndicator two({{0, {1.6, 2.0, 0.0}, {0.0, 0.0, 0.0}},
                               {1, {1.6 + a, 2.0, 0.0}, {0.0, 0.0, 0.0}}},
                              R, tol, slot, 2);
      const double x = (slot == 0) ? 1.6 - shift : 1.6 + a + shift;
      const auto m = CellMoments(mesh, two);
      both += m[1][0];
      CHECK(LevelErrors(fmt::format("two sites 1.2 R apart, slot {:d}", slot), m, area,
                        {x, 2.0, 0.0}, R, 2) <= 1e-3);
    }
    CHECK(std::abs(both / (2.0 * pi * R * R - 2.0 * segment) - 1.0) <= 1e-3);
  }
  {
    // The film [0.5, 2] x [1.75, 2], the site at its corner (2, 2).
    const double t = 0.25;
    auto holed = SquareWithHole(0.25, {0.5, 1.75}, {2.0, 2.0});
    const double strip =
        0.5 * t * std::sqrt(R * R - t * t) + 0.5 * R * R * std::asin(t / R);
    const double area = pi * R * R - strip;
    const double mx = -0.5 * (R * R * t - t * t * t / 3.0),
                 my = -(R * R * R - std::pow(R * R - t * t, 1.5)) / 3.0;
    const CellIndicator corner({{0, {2.0, 2.0, 0.0}, {0.0, 0.0, 0.0}}}, R, tol, 0, 2);
    CHECK(LevelErrors("film corner", CellMoments(holed, corner), area,
                      {2.0 - mx / area, 2.0 - my / area, 0.0}, R, 2) <= 1e-3);
  }
}

namespace
{

// The cell integrals of a density summed over the processes ([level][component]).
std::array<std::vector<double>, 2> GlobalIntegrals(mfem::ParMesh &mesh,
                                                   const CellIndicator &cell, int nc,
                                                   const cutcell::Density &f,
                                                   int field_order = 4)
{
  auto sums = cutcell::IntegrateDensity(mesh, cell, field_order, nc, f);
  for (auto &level : sums)
  {
    Mpi::GlobalSum(nc, level.data(), mesh.GetComm());
  }
  return sums;
}

// The largest relative difference of two sets of integrals.
double RelativeDifference(const std::array<std::vector<double>, 2> &a,
                          const std::array<std::vector<double>, 2> &b)
{
  double worst = 0.0;
  for (int l = 0; l < 2; l++)
  {
    for (std::size_t c = 0; c < a[l].size(); c++)
    {
      worst = std::max(worst, std::abs(a[l][c] - b[l][c]) / std::abs(b[l][c]));
    }
  }
  return worst;
}

// 1, x, y, (z,) |x - (2.5, 3, 2)|^2: a density with no zero integral over the fixtures.
void MomentDensity(const mfem::Vector &x, mfem::Vector &f)
{
  const double c[3] = {2.5, 3.0, 2.0};
  double r2 = 0.0;
  f(0) = 1.0;
  for (int d = 0; d < x.Size(); d++)
  {
    f(d + 1) = x(d) + 1.0;
    r2 += (x(d) - c[d]) * (x(d) - c[d]);
  }
  f(x.Size() + 1) = r2;
}

// A partition of the serial mesh: 0 METIS (MFEM's default), 1 slabs in x, 2 round robin.
std::vector<int> Partition(mfem::Mesh &mesh, int kind, int size)
{
  std::vector<int> part(mesh.GetNE());
  double lo = mfem::infinity(), hi = -mfem::infinity();
  mfem::Vector c(mesh.SpaceDimension());
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, c);
    lo = std::min(lo, c(0));
    hi = std::max(hi, c(0));
  }
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, c);
    part[e] =
        (kind == 1) ? std::min(size - 1, int((c(0) - lo) / (hi - lo) * size)) : e % size;
  }
  if (kind == 0)
  {
    int *metis = mesh.GeneratePartitioning(size);
    std::copy(metis, metis + mesh.GetNE(), part.begin());
    delete[] metis;
  }
  return part;
}

// The fixtures of the rank and adaptive cases: a box of tetrahedra (edge 0.5 R) with the
// 90 deg turn's cell, or a square of triangles (edge R / 4) with two overlapping sites;
// nodes: 0 none, 1 order-1 Nodes, 2 curved order-2 Nodes (a smooth displacement).
mfem::Mesh FixtureMesh(int dim, int nodes)
{
  auto mesh =
      (dim == 3)
          ? mfem::Mesh::MakeCartesian3D(10, 12, 8, mfem::Element::TETRAHEDRON, 5.0, 6.0,
                                        4.0)
          : mfem::Mesh::MakeCartesian2D(16, 16, mfem::Element::TRIANGLE, true, 4.0, 4.0);
  if (nodes > 0)
  {
    mesh.SetCurvature(nodes);
  }
  if (nodes == 2)
  {
    mesh.Transform(
        [](const mfem::Vector &x, mfem::Vector &y)
        {
          y = x;
          y(0) += 0.04 * std::sin(1.3 * x(1)) * std::sin(0.9 * x(0));
          y(1) += 0.04 * std::sin(1.1 * x(0) + 0.3);
        });
  }
  return mesh;
}

CellIndicator FixtureCell(int dim)
{
  const double tol = 1e-12;
  if (dim == 2)
  {
    return {{{0, {1.6, 2.0, 0.0}, {0.0, 0.0, 0.0}}, {1, {2.6, 2.0, 0.0}, {0.0, 0.0, 0.0}}},
            1.0,
            tol,
            0,
            2};
  }
  return {{{1, {-1.5, 2.0, 2.0}, {2.0, 0.0, 0.0}},
           {0, {0.5, 2.0, 2.0}, {2.0, 0.0, 0.0}},
           {0, {2.5, 2.0, 2.0}, {0.0, 2.0, 0.0}},
           {1, {2.5, 4.0, 2.0}, {0.0, 2.0, 0.0}}},
          1.0,
          tol,
          0,
          3};
}

// One adaptive round: refine the elements the ball (centre c, radius R) may cut (centre
// within R +- 0.6 of c), then rebalance: nonconforming by MFEM's Rebalance (returns null,
// the mesh changed in place); conforming gathered on the root and redistributed round
// robin, as Palace's conforming rebalance partitions on the root (returns the new mesh).
std::unique_ptr<mfem::ParMesh> RefineAndRebalance(mfem::ParMesh &mesh,
                                                  const std::array<double, 3> &c, double R,
                                                  bool nonconforming)
{
  const int dim = mesh.SpaceDimension();
  mfem::Array<int> marked;
  mfem::Vector x(dim);
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, x);
    double r2 = 0.0;
    for (int d = 0; d < dim; d++)
    {
      r2 += (x(d) - c[d]) * (x(d) - c[d]);
    }
    if (std::abs(std::sqrt(r2) - R) < 0.6)
    {
      marked.Append(e);
    }
  }
  mesh.GeneralRefinement(marked, nonconforming ? 1 : 0);
  if (nonconforming)
  {
    mesh.Rebalance();
    return nullptr;
  }
  MPI_Comm comm = mesh.GetComm();
  std::ostringstream os;
  mesh.PrintAsSerial(os);
  std::string text = os.str();
  int n = static_cast<int>(text.size());
  Mpi::Broadcast(1, &n, 0, comm);
  text.resize(n);
  Mpi::Broadcast(n, text.data(), 0, comm);
  std::istringstream is(text);
  mfem::Mesh gathered(is);
  auto part = Partition(gathered, 2, Mpi::Size(comm));
  return std::make_unique<mfem::ParMesh>(comm, gathered, part.data());
}

}  // namespace

TEST_CASE("CutCellRule 24 vertex orders agree on a structured mesh's tetrahedra",
          "[CutCell][Serial]")
{
  // The tetrahedra of a Cartesian split hold EXACT diagonal ties at every level, broken by
  // the coordinates: each element of the rank fixtures' mesh that meets the 90 deg turn's
  // cell, in its 24 vertex orders (a partition reorders vertices), the same integrals
  // within 1e-13 of the element's own volume integral.
  auto mesh = FixtureMesh(3, 0);
  const auto cell = FixtureCell(3);
  double worst = 0.0;
  int met = 0;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::Array<int> v;
    mesh.GetElementVertices(e, v);
    Vertices X;
    for (int k = 0; k < 4; k++)
    {
      for (int d = 0; d < 3; d++)
      {
        X[k][d] = mesh.GetVertex(v[k])[d];
      }
    }
    OneTet base(X);
    const auto ref = ElementIntegrals(base.T, cell, 6, 5, PrototypeDensity);
    if (ref[1][0] <= 0.0)
    {
      continue;
    }
    met++;
    std::array<int, 4> order = {0, 1, 2, 3};
    while (std::next_permutation(order.begin(), order.end()))
    {
      OneTet tet({X[order[0]], X[order[1]], X[order[2]], X[order[3]]});
      const auto sums = ElementIntegrals(tet.T, cell, 6, 5, PrototypeDensity);
      for (int l = 0; l < 2; l++)
      {
        for (int c = 0; c < 5; c++)
        {
          const double scale = std::max(std::abs(ref[l][c]), std::abs(ref[l][0]));
          worst = std::max(worst, std::abs(sums[l][c] - ref[l][c]) / scale);
        }
      }
    }
  }
  INFO(met << " elements meet the cell; the 24 orders' largest spread " << worst);
  CHECK(met > 100);
  CHECK(worst <= 1e-13);
}

TEST_CASE("CutCellRule equal at every rank count and partition",
          "[CutCell][Serial][Parallel]")
{
  // ERRATA E6 (6), ruling P7-R50: the rule is element-local and reads its coordinates from
  // the element transformation (the Nodes when the mesh has them), so a partition changes
  // the summation order only: within 1e-13 of the one-process value on the serial mesh, at
  // every rank count (this case runs at 1, 2, 5 and 8 processes), in three partitions, on a
  // mesh without Nodes, with order-1 Nodes and curved. The cell crosses the rank
  // boundaries.
  MPI_Comm comm = Mpi::World();
  const int size = Mpi::Size(comm);
  for (const int dim : {2, 3})
  {
    const auto cell = FixtureCell(dim);
    for (const int nodes : {0, 1, 2})
    {
      auto serial = FixtureMesh(dim, nodes);
      auto reference = cutcell::IntegrateDensity(serial, cell, 4, dim + 2, MomentDensity);
      for (const int kind : {0, 1, 2})
      {
        auto part = Partition(serial, kind, size);
        mfem::ParMesh mesh(comm, serial, part.data());
        const auto parallel = GlobalIntegrals(mesh, cell, dim + 2, MomentDensity);
        const double local = cutcell::IntegrateDensity(
            mesh, cell, 4, 1,
            [](const mfem::Vector &, mfem::Vector &f) { f(0) = 1.0; })[1][0];
        int holders = (local > 0.0) ? 1 : 0;
        Mpi::GlobalSum(1, &holders, comm);
        INFO(dim << "D, nodes " << nodes << ", partition " << kind << ", " << size
                 << " processes, " << holders << " hold a part of the cell");
        CHECK(RelativeDifference(parallel, reference) <= 1e-13);
        CHECK(holders >= std::min(size, 2));
      }
    }
  }
}

TEST_CASE("CutCellRule after one adaptive round with rebalancing",
          "[CutCell][Serial][Parallel]")
{
  // ERRATA E6 (5), (6): nothing is cached; on the refined and rebalanced mesh (conforming:
  // gathered and redistributed as Palace's conforming rebalance; nonconforming: MFEM's
  // Rebalance) the rule is rebuilt and the integral of a fixed analytic density over a
  // ball / disk moves by the level error only: both within 1e-3 of the closed form (ERRATA
  // E1's bar), the move and the bars printed.
  MPI_Comm comm = Mpi::World();
  const double pi = std::numbers::pi, R = 1.0;
  for (const int dim : {2, 3})
  {
    const std::array<double, 3> c = {2.5, 3.0, 2.0};
    const CellIndicator ball({{0, {c[0], c[1], c[2]}, {0.0, 0.0, 0.0}}}, R, 1e-12, 0, dim);
    // 1, x + 1, y + 1, (z + 1,) |x - c|^2 over the ball (disk) of radius R about c.
    const double volume = (dim == 3) ? 4.0 / 3.0 * pi : pi;
    std::vector<double> exact = {volume};
    for (int d = 0; d < dim; d++)
    {
      exact.push_back(volume * (c[d] + 1.0));
    }
    exact.push_back((dim == 3) ? 4.0 * pi / 5.0 : pi / 2.0);
    for (const bool nonconforming : {false, true})
    {
      auto serial = FixtureMesh(dim, 0);
      if (nonconforming)
      {
        serial.EnsureNCMesh(true);
      }
      mfem::ParMesh mesh(comm, serial);
      const auto before = GlobalIntegrals(mesh, ball, dim + 2, MomentDensity);
      const long long ne0 = mesh.GetGlobalNE();
      auto rebalanced = RefineAndRebalance(mesh, c, R, nonconforming);
      auto &refined = rebalanced ? *rebalanced : mesh;
      const auto after = GlobalIntegrals(refined, ball, dim + 2, MomentDensity);
      const long long ne1 = refined.GetGlobalNE();  // collective: on every process
      double worst = 0.0, move = 0.0;
      for (int l = 0; l < 2; l++)
      {
        for (std::size_t k = 0; k < exact.size(); k++)
        {
          worst = std::max({worst, std::abs(before[l][k] / exact[k] - 1.0),
                            std::abs(after[l][k] / exact[k] - 1.0)});
          move = std::max(move, std::abs(after[l][k] - before[l][k]) / exact[k]);
        }
      }
      const double bar0 = std::abs(before[1][0] - before[0][0]) / exact[0],
                   bar1 = std::abs(after[1][0] - after[0][0]) / exact[0];
      if (Mpi::Root(comm))
      {
        fmt::print("CutCellRule adaptive round {}D {}: elements {:d} -> {:d}, largest move "
                   "{:.3e}, volume bars {:.3e} -> {:.3e}, worst error {:.3e}\n",
                   dim, nonconforming ? "nonconforming" : "conforming", ne0, ne1, move,
                   bar0, bar1, worst);
      }
      CHECK(ne1 > ne0);
      CHECK(worst <= 1e-3);
    }
  }
}

namespace
{

// Attribute 2 for the elements with centre x < 2 (an anisotropic permittivity there).
void SetTwoAttributes(mfem::Mesh &mesh)
{
  mfem::Vector c(mesh.SpaceDimension());
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mesh.GetElementCenter(e, c);
    mesh.SetAttribute(e, (c(0) < 2.0) ? 2 : 1);
  }
  mesh.SetAttributes();
}

// The permittivity of the fixtures: 1 on attribute 1, a full SPD tensor on attribute 2.
void FixturePermittivity(int attribute, mfem::DenseMatrix &eps)
{
  const int dim = eps.Height();
  eps = 0.0;
  for (int i = 0; i < dim; i++)
  {
    eps(i, i) = (attribute == 2) ? 3.0 + i : 1.0;
    for (int j = 0; j < dim && attribute == 2; j++)
    {
      eps(i, j) += (i == j) ? 0.0 : 0.4;
    }
  }
}

}  // namespace

TEST_CASE("CutCellRule cell matrix of the whole mesh is Palace's domain matrix",
          "[CutCell][Serial][Parallel]")
{
  // The brief's known answer (design note (g) T1): with a cell holding every element (one
  // site, a radius beyond the mesh) the cell matrix is Palace's domain matrix 1/2 V_j^T
  // M_elec V_i (DiffusionIntegrator with the permittivity tensors by attribute, as
  // DomainPostOperator), within 1e-11 relative: two rules exact on affine elements (orders
  // 2p - 2 and Palace's 2p), random fields, an anisotropic tensor on half of the mesh.
  MPI_Comm comm = Mpi::World();
  for (const int dim : {2, 3})
  {
    for (const int order : {1, 2, 3})
    {
      auto serial = FixtureMesh(dim, 0);
      SetTwoAttributes(serial);
      Mesh mesh(comm, serial);
      fem::DefaultIntegrationOrder::p_trial = order;
      mfem::H1_FECollection fec(order, dim);
      FiniteElementSpace fespace(mesh, &fec);
      mfem::DenseTensor eps(dim, dim, 2);
      FixturePermittivity(1, eps(0));
      FixturePermittivity(2, eps(1));
      mfem::Array<int> attr_mat(static_cast<int>(mesh.MaxCeedAttribute()));
      attr_mat = -1;
      for (int k = 0; k < 2; k++)
      {
        for (auto attr : mesh.GetCeedAttributes(k + 1))
        {
          attr_mat[attr - 1] = k;
        }
      }
      MaterialPropertyCoefficient coefficient(attr_mat, eps);
      BilinearForm m(fespace);
      m.AddDomainIntegrator<DiffusionIntegrator>(coefficient);
      const auto M = m.PartialAssemble();
      const int n = 4;
      std::vector<Vector> local(n);
      std::vector<const mfem::Vector *> fields;
      mfem::ParGridFunction gf(&fespace.Get());
      for (int i = 0; i < n; i++)
      {
        Vector t(fespace.GetTrueVSize());
        linalg::SetRandom(comm, t, i + 1);
        gf.SetFromTrueDofs(t);
        local[i] = gf;
      }
      for (const auto &v : local)
      {
        fields.push_back(&v);
      }
      mfem::DenseMatrix Q(n);
      Vector D(local[0].Size());
      for (int i = 0; i < n; i++)
      {
        M->Mult(local[i], D);
        for (int j = 0; j < n; j++)
        {
          Q(i, j) = 0.5 * linalg::LocalDot(local[j], D);
        }
      }
      Mpi::GlobalSum(n * n, Q.GetData(), comm);
      const CellIndicator whole({{0, {2.5, 3.0, 2.0}, {0.0, 0.0, 0.0}}}, 100.0, 1e-12, 0,
                                dim);
      const auto cell =
          cutcell::AssembleCellMatrix(fespace.Get(), fields, FixturePermittivity, whole);
      double worst = 0.0;
      for (int l = 0; l < 2; l++)
      {
        for (int i = 0; i < n; i++)
        {
          for (int j = 0; j < n; j++)
          {
            worst =
                std::max(worst, std::abs(cell.matrix[l](i, j) - Q(i, j)) / Q.MaxMaxNorm());
          }
        }
      }
      INFO(dim << "D, order " << order << ": the largest difference " << worst);
      CHECK(worst <= 1e-11);
      CHECK(std::abs(cell.moments[1][0] / ((dim == 3) ? 120.0 : 16.0) - 1.0) <= 1e-11);
    }
  }
}

namespace
{

// phi = |x - c|^2 / 2 projected on phi's space (order 2 H1: exact on an affine mesh).
void ProjectHalfR2(mfem::ParGridFunction &phi, const std::array<double, 3> &c)
{
  const int dim = phi.ParFESpace()->GetParMesh()->SpaceDimension();
  mfem::FunctionCoefficient f(
      [c, dim](const mfem::Vector &x)
      {
        double r2 = 0.0;
        for (int d = 0; d < dim; d++)
        {
          r2 += (x(d) - c[d]) * (x(d) - c[d]);
        }
        return 0.5 * r2;
      });
  phi.ProjectCoefficient(f);
}

// The planted cells: the ball about c and the fixture's owned cell (CellFromArrays).
std::vector<CellIndicator> PlantedCells(int dim, const std::array<double, 3> &c)
{
  return {cutcell::CellFromArrays({0}, {c[0], c[1], c[2], c[0], c[1], c[2]}, 1.0, 1e-12, 0,
                                  dim),
          FixtureCell(dim)};
}

// E_dev of the planted cells for phi = |x - c|^2 / 2: [cell][level].
std::vector<std::array<double, 2>> PlantedEnergies(mfem::ParMesh &mesh,
                                                   const std::array<double, 3> &c)
{
  const int dim = mesh.SpaceDimension();
  mfem::H1_FECollection fec(2, dim);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ParGridFunction phi(&fespace);
  ProjectHalfR2(phi, c);
  return cutcell::CellEnergies(phi, FixturePermittivity, PlantedCells(dim, c));
}

// Caller 2 against caller 1 (AssembleCellMatrix) on the same field and cells: the largest
// relative difference over the cells and levels, and the ball's level-3 E_dev.
std::array<double, 2> CallersOnOneField(mfem::ParMesh &mesh, const std::array<double, 3> &c)
{
  const int dim = mesh.SpaceDimension();
  mfem::H1_FECollection fec(2, dim);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ParGridFunction phi(&fespace);
  ProjectHalfR2(phi, c);
  const auto cells = PlantedCells(dim, c);
  const auto energies = cutcell::CellEnergies(phi, FixturePermittivity, cells);
  double worst = 0.0;
  for (std::size_t k = 0; k < cells.size(); k++)
  {
    const auto M =
        cutcell::AssembleCellMatrix(fespace, {&phi}, FixturePermittivity, cells[k]);
    for (int l = 0; l < 2; l++)
    {
      worst = std::max(worst, std::abs(energies[k][l] / M.matrix[l](0, 0) - 1.0));
    }
  }
  return {worst, energies[0][1]};
}

}  // namespace

TEST_CASE("CutCellRule device energies of planted cells", "[CutCell][Serial][Parallel]")
{
  // Caller 2 (part A: not wired to a solver) on cells handed as arrays: grad phi = x - c,
  // so over the ball (disk) about c E_dev = 1/2 INTEGRAL |x - c|^2 = 2 pi R^5 / 5 (pi R^4 /
  // 4), within 1e-3 (ERRATA E1) at level 3; over the owned cell it equals the same rule's
  // integral of 1/2 |x - c|^2 (IntegrateDensity) within 1e-12; at every rank count within
  // 1e-13 of the one-process value; after one adaptive round (nonconforming, rebalanced,
  // the field projected anew) again within 1e-3 of the closed form.
  MPI_Comm comm = Mpi::World();
  const double pi = std::numbers::pi;
  const std::array<double, 3> c = {2.5, 3.0, 2.0};
  for (const int dim : {2, 3})
  {
    auto serial = FixtureMesh(dim, 0);
    mfem::ParMesh self(MPI_COMM_SELF, serial);
    const auto reference = PlantedEnergies(self, c);
    mfem::ParMesh mesh(comm, serial);
    const auto energies = PlantedEnergies(mesh, c);
    const double exact = (dim == 3) ? 2.0 * pi / 5.0 : pi / 4.0;
    auto half_r2 = [c, dim](const mfem::Vector &x, mfem::Vector &v)
    {
      v(0) = 0.0;
      for (int d = 0; d < dim; d++)
      {
        v(0) += 0.5 * (x(d) - c[d]) * (x(d) - c[d]);
      }
    };
    const auto same_rule = GlobalIntegrals(mesh, FixtureCell(dim), 1, half_r2, 2);
    double ranks = 0.0, rule = 0.0;
    for (int k = 0; k < 2; k++)
    {
      for (int l = 0; l < 2; l++)
      {
        ranks = std::max(ranks, std::abs(energies[k][l] / reference[k][l] - 1.0));
      }
    }
    for (int l = 0; l < 2; l++)
    {
      rule = std::max(rule, std::abs(energies[1][l] / same_rule[l][0] - 1.0));
    }
    serial.EnsureNCMesh(true);
    mfem::ParMesh nonconforming(comm, serial);
    RefineAndRebalance(nonconforming, c, 1.0, true);
    const auto after = PlantedEnergies(nonconforming, c);
    if (Mpi::Root(comm))
    {
      fmt::print("CutCellRule device {}D: ball E_dev level 2 {:.12e}, level 3 {:.12e} "
                 "(closed form {:.12e}); after the round {:.12e}, moved {:.3e}\n",
                 dim, energies[0][0], energies[0][1], exact, after[0][1],
                 std::abs(after[0][1] - energies[0][1]) / exact);
    }
    CHECK(ranks <= 1e-13);
    CHECK(rule <= 1e-12);
    CHECK(std::abs(energies[0][1] / exact - 1.0) <= 1e-3);
    CHECK(std::abs(after[0][1] / exact - 1.0) <= 1e-3);
    // Two materials (SetTwoAttributes: both cells cross x = 2): caller 2 equals caller 1 on
    // the same field within 1e-12, and the permittivity is seen (the ball moves by > 10 %).
    auto two = FixtureMesh(dim, 0);
    SetTwoAttributes(two);
    mfem::ParMesh two_materials(comm, two);
    const auto callers = CallersOnOneField(two_materials, c);
    if (Mpi::Root(comm))
    {
      fmt::print("CutCellRule device {}D, two materials: caller 2 against caller 1 {:.3e}; "
                 "ball level 3 {:.12e} (one material {:.12e})\n",
                 dim, callers[0], callers[1], energies[0][1]);
    }
    CHECK(callers[0] <= 1e-12);
    CHECK(std::abs(callers[1] / energies[0][1] - 1.0) >= 0.1);
  }
}

TEST_CASE("CutCellRule cell matrix equal at every rank count",
          "[CutCell][Serial][Parallel]")
{
  // Caller 1 at 1, 2, 5, 8 processes (this case runs at each): three interpolated fields of
  // order 3 (the same nodal values on every partition) over the fixture's owned cell, the
  // matrices and moments at both levels within 1e-13 of the one-process value, with and
  // without Nodes.
  MPI_Comm comm = Mpi::World();
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 1})
    {
      auto serial = FixtureMesh(dim, nodes);
      SetTwoAttributes(serial);
      auto matrices = [&](mfem::ParMesh &mesh)
      {
        mfem::H1_FECollection fec(3, dim);
        mfem::ParFiniteElementSpace fespace(&mesh, &fec);
        std::vector<mfem::ParGridFunction> gf;
        gf.reserve(3);
        for (int i = 0; i < 3; i++)
        {
          gf.emplace_back(&fespace);
          mfem::FunctionCoefficient f(
              [i](const mfem::Vector &x)
              { return std::sin(0.7 * x(0) + i) * std::cos(0.5 * x(1)) + (i + 1) * x(0); });
          gf.back().ProjectCoefficient(f);
        }
        std::vector<const mfem::Vector *> fields = {&gf[0], &gf[1], &gf[2]};
        return cutcell::AssembleCellMatrix(fespace, fields, FixturePermittivity,
                                           FixtureCell(dim));
      };
      mfem::ParMesh self(MPI_COMM_SELF, serial);
      const auto reference = matrices(self);
      mfem::ParMesh mesh(comm, serial);
      const auto parallel = matrices(mesh);
      double worst = 0.0;
      for (int l = 0; l < 2; l++)
      {
        for (int i = 0; i < 9; i++)
        {
          worst = std::max(worst, std::abs(parallel.matrix[l].GetData()[i] -
                                           reference.matrix[l].GetData()[i]) /
                                      reference.matrix[l].MaxMaxNorm());
        }
        for (int d = 0; d <= dim; d++)
        {
          worst = std::max(
              worst, std::abs(parallel.moments[l][d] / reference.moments[l][d] - 1.0));
        }
      }
      INFO(dim << "D, nodes " << nodes << ", " << Mpi::Size(comm)
               << " processes: " << worst);
      CHECK(worst <= 1e-13);
    }
  }
}

// The bits of n doubles equal.
bool SameBits(const double *a, const double *b, int n)
{
  return std::memcmp(a, b, sizeof(double) * static_cast<std::size_t>(n)) == 0;
}

TEST_CASE("CutCellRule the kept basis values are MFEM's evaluations to the bit",
          "[CutCell][Serial]")
{
  // ReferenceValueTable against FiniteElement::CalcDShape and CalcShape and against the
  // element transformation's Jacobian, inverse, weight and Transform, bit for bit, at the
  // points of the cut rules of the fixture's cell (each point read twice: evaluated, then
  // kept), with and without curved Nodes, in 2D and 3D.
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      auto mesh = FixtureMesh(dim, nodes);
      const auto cell = FixtureCell(dim);
      mfem::H1_FECollection fec(3, dim);
      mfem::FiniteElementSpace fespace(&mesh, &fec);
      cutcell::ReferenceValueTable field_values(false), geometry_values(true);
      mfem::IsoparametricTransformation T;
      cutcell::ElementRules rules;
      mfem::DenseMatrix dshape, jacobian, inverse;
      mfem::Vector x, y;
      int points = 0, equal = 0;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
        mesh.GetElementTransformation(e, &T);
        if (!cutcell::BuildElementRules(T, cell, 4, rules))
        {
          continue;
        }
        const auto &fe = *fespace.GetFE(e);
        for (const auto &rule : rules.level)
        {
          for (int i = 0; i < rule.GetNPoints(); i++)
          {
            const auto &ip = rule.IntPoint(i);
            T.SetIntPoint(&ip);
            dshape.SetSize(fe.GetDof(), dim);
            fe.CalcDShape(ip, dshape);
            T.Transform(ip, y);
            for (int pass = 0; pass < 2; pass++)
            {
              double weight = 0.0;
              geometry_values.Transform(*T.GetFE(), T.GetPointMat(), ip, jacobian, inverse,
                                        weight, x);
              const auto &kept = field_values.Get(fe, ip).dshape;
              const double expected = T.Weight();
              points++;
              equal +=
                  (SameBits(kept.GetData(), dshape.GetData(), dshape.Height() * dim) &&
                   SameBits(jacobian.GetData(), T.Jacobian().GetData(), dim * dim) &&
                   SameBits(inverse.GetData(), T.InverseJacobian().GetData(), dim * dim) &&
                   SameBits(&weight, &expected, 1) &&
                   SameBits(x.GetData(), y.GetData(), dim))
                      ? 1
                      : 0;
            }
          }
        }
      }
      INFO("dim " << dim << ", nodes " << nodes << ": " << equal << " of " << points);
      CHECK(points > 1000);
      CHECK(equal == points);
      CHECK(field_values.PastCap() == 0);
    }
  }
}

TEST_CASE("CutCellRule the kept basis values past the table's cap", "[CutCell][Serial]")
{
  // kMaxPoints distinct points fill the table; a further point is evaluated at each call,
  // counted, and gives CalcShape's and CalcDShape's bits as a kept point does; a kept point
  // read again is not counted.
  constexpr std::size_t cap = cutcell::ReferenceValueTable::kMaxPoints, extra = 50;
  mfem::H1_TriangleElement fe(2);
  cutcell::ReferenceValueTable table(true);
  mfem::DenseMatrix dshape(fe.GetDof(), 2);
  mfem::Vector shape(fe.GetDof());
  const auto point = [](std::size_t k)
  {
    mfem::IntegrationPoint ip;
    ip.Init(0);
    ip.x = 0.25 * static_cast<double>(k) / static_cast<double>(cap + extra);
    ip.y = 0.5 * ip.x + 0.125;
    return ip;
  };
  int compared = 0, equal = 0;
  for (std::size_t k = 0; k < cap + extra; k++)
  {
    const auto ip = point(k);
    const auto &values = table.Get(fe, ip);
    if (k % 997 == 0 || k >= cap)
    {
      fe.CalcDShape(ip, dshape);
      fe.CalcShape(ip, shape);
      compared++;
      equal += (SameBits(values.dshape.GetData(), dshape.GetData(), 2 * fe.GetDof()) &&
                SameBits(values.shape.GetData(), shape.GetData(), fe.GetDof()))
                   ? 1
                   : 0;
    }
  }
  CHECK(table.Kept() == cap);
  CHECK(table.PastCap() == extra);
  table.Get(fe, point(7));
  CHECK(table.PastCap() == extra);
  CHECK(compared > static_cast<int>(extra));
  CHECK(equal == compared);
}

TEST_CASE("CutCellRule the candidates' class is the first exit of the element rules",
          "[CutCell][Serial]")
{
  // ElementCandidateClass against BuildElementRules on every element of the fixtures: -1
  // (no candidate) gives no point, 1 (wholly inside) gives points; both -1 and candidates
  // are met (a curved 3D fixture has no element wholly inside).
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 1, 2})
    {
      auto mesh = FixtureMesh(dim, nodes);
      const auto cell = FixtureCell(dim);
      mfem::IsoparametricTransformation T;
      cutcell::ElementRules rules;
      std::array<int, 3> count = {}, wrong = {};
      for (int e = 0; e < mesh.GetNE(); e++)
      {
        mesh.GetElementTransformation(e, &T);
        const int kind = cutcell::ElementCandidateClass(T, cell);
        const bool built = cutcell::BuildElementRules(T, cell, 4, rules);
        count[kind + 1]++;
        wrong[kind + 1] += ((kind < 0 && built) || (kind > 0 && !built)) ? 1 : 0;
      }
      INFO("dim " << dim << ", nodes " << nodes << ": classes -1 / 0 / 1 " << count[0]
                  << " / " << count[1] << " / " << count[2]);
      CHECK(wrong == std::array<int, 3>{});
      CHECK(count[0] > 0);
      CHECK(count[1] + count[2] > 0);
    }
  }
}

// The fixture's cell matrix on a distributed mesh: three interpolated fields of order 3.
cutcell::CellMatrix
FixtureCellMatrix(mfem::ParMesh &mesh, int dim, bool axisymmetric,
                  std::optional<double> giver_factor,
                  const cutcell::Permittivity &epsilon = FixturePermittivity,
                  std::size_t round_bytes = cutcell::kCellMatrixRoundBytes)
{
  mfem::H1_FECollection fec(3, dim);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  std::vector<mfem::ParGridFunction> gf;
  gf.reserve(3);
  for (int i = 0; i < 3; i++)
  {
    gf.emplace_back(&fespace);
    mfem::FunctionCoefficient f(
        [i](const mfem::Vector &x)
        { return std::sin(0.7 * x(0) + i) * std::cos(0.5 * x(1)) + (i + 1) * x(0); });
    gf.back().ProjectCoefficient(f);
  }
  std::vector<const mfem::Vector *> fields = {&gf[0], &gf[1], &gf[2]};
  // Without a factor: the routine's default arguments.
  return giver_factor
             ? cutcell::AssembleCellMatrix(fespace, fields, epsilon, FixtureCell(dim),
                                           axisymmetric, *giver_factor, round_bytes)
             : cutcell::AssembleCellMatrix(fespace, fields, epsilon, FixtureCell(dim),
                                           axisymmetric);
}

// A partition of the fixture: the cell's candidates on process 0 but every m-th one (m =
// 1 / (1 - share); none at share 1) on the last process; the remaining elements in turn on
// the processes after 0.
std::vector<int> CandidatePartition(mfem::Mesh &serial, int dim, int size, double share)
{
  std::vector<int> part(serial.GetNE(), 0), candidates;
  const auto cell = FixtureCell(dim);
  mfem::IsoparametricTransformation T;
  for (int e = 0; e < serial.GetNE(); e++)
  {
    serial.GetElementTransformation(e, &T);
    if (cutcell::ElementCandidateClass(T, cell) >= 0)
    {
      candidates.push_back(e);
    }
    else
    {
      part[e] = (size > 1) ? 1 + e % (size - 1) : 0;
    }
  }
  const auto m =
      (share < 1.0) ? static_cast<std::size_t>(std::lround(1.0 / (1.0 - share))) : 0;
  for (std::size_t k = 0; k < candidates.size(); k++)
  {
    part[candidates[k]] = (m > 0 && k % m == m - 1) ? size - 1 : 0;
  }
  return part;
}

// Every entry and moment of two cell matrices the same bits.
bool SameCellMatrix(const cutcell::CellMatrix &a, const cutcell::CellMatrix &b)
{
  bool same = true;
  for (int l = 0; l < 2; l++)
  {
    const int n = a.matrix[l].Height();
    same = same && b.matrix[l].Height() == n &&
           a.moments[l].size() == b.moments[l].size() &&
           SameBits(a.matrix[l].GetData(), b.matrix[l].GetData(), n * n) &&
           SameBits(a.moments[l].data(), b.moments[l].data(),
                    static_cast<int>(a.moments[l].size()));
  }
  return same;
}

// This process's totals of two cell matrices, each total's running sum and compensation,
// the same bits: the same addends added in the same order.
bool SameProcessTotals(const cutcell::CellMatrix &a, const cutcell::CellMatrix &b)
{
  bool same = true;
  for (int l = 0; l < 2; l++)
  {
    const auto &x = a.process_totals[l], &y = b.process_totals[l];
    same = same && !x.empty() && x.size() == y.size() &&
           SameBits(x.data(), y.data(), static_cast<int>(x.size()));
  }
  return same;
}

TEST_CASE("CutCellRule cell matrix handed out equals computed in place to the bit",
          "[CutCell][Serial][Parallel]")
{
  // At this process count, the fixture's cell matrix with its candidates handed out against
  // none handed out (giver_factor +inf) on the same partition: every entry and moment the
  // same bits, the lower triangle the upper's mirror, and on every process its totals'
  // running sums and compensations the same bits (it adds the records in its own element
  // order, wherever they were computed). Partitions: every candidate on process 0 (it
  // gives them all; the others hold none and take), and METIS's; plans: the default
  // (kCellMatrixGiverFactor, also as the default argument) and 0 (every holder of a chunk
  // gives). 2D and 3D, with and without curved Nodes, axisymmetric in 2D, two attributes.
  // The order of the additions shows in the running sums at 3 or more processes (two
  // takers or more: chunk order is not taker order).
  MPI_Comm comm = Mpi::World();
  const int size = Mpi::Size(comm);
  const double none = std::numeric_limits<double>::infinity();
  REQUIRE(cutcell::kCellMatrixGiverFactor == 1.5);
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      for (const bool axisymmetric : {false, true})
      {
        if (axisymmetric && dim == 3)
        {
          continue;
        }
        auto serial = FixtureMesh(dim, nodes);
        SetTwoAttributes(serial);
        auto part = CandidatePartition(serial, dim, size, 1.0);
        for (const bool metis : {false, true})
        {
          mfem::ParMesh mesh(comm, serial, metis ? nullptr : part.data());
          const auto reference = FixtureCellMatrix(mesh, dim, axisymmetric, none);
          const auto plain = FixtureCellMatrix(mesh, dim, axisymmetric, std::nullopt);
          const auto constant =
              FixtureCellMatrix(mesh, dim, axisymmetric, cutcell::kCellMatrixGiverFactor);
          const auto every = FixtureCellMatrix(mesh, dim, axisymmetric, 0.0);
          INFO("dim " << dim << ", nodes " << nodes << ", axisymmetric " << axisymmetric
                      << ", METIS " << metis << ", " << size << " processes: handed out "
                      << plain.elements_handed_out << " by " << plain.givers << " to "
                      << plain.takers << "; every holder: " << every.elements_handed_out);
          CHECK(reference.givers == 0);
          CHECK(reference.moments[1][0] > 0.0);
          CHECK(SameCellMatrix(plain, reference));
          CHECK(SameCellMatrix(every, reference));
          CHECK(SameProcessTotals(plain, reference));
          CHECK(SameProcessTotals(every, reference));
          // The default argument is the named constant: the same plan.
          CHECK(plain.givers == constant.givers);
          CHECK(plain.takers == constant.takers);
          CHECK(plain.elements_handed_out == constant.elements_handed_out);
          if (size > 1 && !metis)
          {
            CHECK(plain.givers == 1);
            CHECK(plain.takers == size - 1);
            CHECK(plain.elements_handed_out > 0);
          }
          bool mirrored = true;
          for (int l = 0; l < 2; l++)
          {
            for (int j = 0; j < 3; j++)
            {
              for (int i = 0; i < j; i++)
              {
                mirrored =
                    mirrored && SameBits(&plain.matrix[l](i, j), &plain.matrix[l](j, i), 1);
              }
            }
          }
          CHECK(mirrored);
        }
      }
    }
  }
}

TEST_CASE("CutCellRule cell matrix handed out over several rounds equals computed in place",
          "[CutCell][Serial][Parallel]")
{
  // A leg's giver sends its chunks in rounds of kCellMatrixRoundBytes of inputs a taker;
  // the fixture's fit in one. Here rounds of one chunk a taker (round_bytes 1) on the 3D
  // fixture with every candidate on process 0: every entry and moment the same bits as
  // computed in place and as one round. At 2 processes one taker takes every chunk in a
  // round of its own; at 8 processes seven takers take 4 rounds (28 chunks) and, with
  // curved Nodes, 8 rounds (55 chunks: the last one short). The rounds are counted from
  // the chunk of 64 elements (CellMatrixPass); each process's totals are compared too.
  MPI_Comm comm = Mpi::World();
  const int size = Mpi::Size(comm);
  const double none = std::numeric_limits<double>::infinity();
  const double giver_factor = cutcell::kCellMatrixGiverFactor;
  REQUIRE(cutcell::kCellMatrixRoundBytes == std::size_t(64) << 20);
  for (const int nodes : {0, 2})
  {
    auto serial = FixtureMesh(3, nodes);
    SetTwoAttributes(serial);
    auto part = CandidatePartition(serial, 3, size, 1.0);
    mfem::ParMesh mesh(comm, serial, part.data());
    const auto reference = FixtureCellMatrix(mesh, 3, false, none);
    const auto one_round = FixtureCellMatrix(mesh, 3, false, giver_factor);
    const auto rounds =
        FixtureCellMatrix(mesh, 3, false, giver_factor, FixturePermittivity, 1);
    const std::int64_t chunks = (rounds.elements_handed_out + 63) / 64;
    const std::int64_t count =
        (rounds.takers > 0) ? (chunks + rounds.takers - 1) / rounds.takers : 0;
    INFO("nodes " << nodes << ", " << size << " processes: " << rounds.elements_handed_out
                  << " handed out in " << chunks << " chunks to " << rounds.takers
                  << " takers, " << count << " rounds of one chunk a taker");
    CHECK(reference.givers == 0);
    CHECK(SameCellMatrix(one_round, reference));
    CHECK(SameCellMatrix(rounds, reference));
    CHECK(SameProcessTotals(rounds, reference));
    CHECK(rounds.elements_handed_out == one_round.elements_handed_out);
    if (size > 1)
    {
      CHECK(rounds.givers == 1);
      CHECK(rounds.takers == size - 1);
      CHECK(count >= 2);
    }
  }
}

TEST_CASE("CutCellRule cell matrix a stop on one process told on every process",
          "[CutCell][Parallel]")
{
  // Nine tenths of the fixture's candidates on process 0 (a giver), every tenth on the last
  // one (a taker with candidates of its own). The permittivity fails on one process: on the
  // last, in its own elements after it served its giver; on process 0, while it packs its
  // hand-out. Every process stops with the failing process's text (none waits on another).
  MPI_Comm comm = Mpi::World();
  const int size = Mpi::Size(comm);
  if (size < 2)
  {
    SUCCEED("one process: nothing is handed out");
    return;
  }
  auto serial = FixtureMesh(3, 0);
  auto part = CandidatePartition(serial, 3, size, 0.9);
  mfem::ParMesh mesh(comm, serial, part.data());
  const auto plan = FixtureCellMatrix(mesh, 3, false, std::nullopt);
  REQUIRE(plan.givers == 1);
  for (const int failing : {size - 1, 0})
  {
    const cutcell::Permittivity epsilon = [&](int attribute, mfem::DenseMatrix &eps)
    {
      if (Mpi::Rank(comm) == failing)
      {
        throw std::runtime_error("an injected permittivity failure");
      }
      FixturePermittivity(attribute, eps);
    };
    CHECK_THROWS_WITH(FixtureCellMatrix(mesh, 3, false, std::nullopt, epsilon),
                      Catch::Matchers::ContainsSubstring(fmt::format(
                          "process {:d}: an injected permittivity failure", failing)));
  }
}

TEST_CASE("CutCellRule pruned equals uniform on a curved mesh", "[CutCell][Serial]")

{
  // ERRATA E6 (4): on a curved element the pruning radius must bound the curved
  // sub-element. With order-2 Nodes |J| has degree 3 and the rule's order is 2p - 2 + 3, so
  // at p = 2 the densities 1, x, y, z are integrated exactly on a sub-element taken whole:
  // pruned equals uniform up to roundoff (1e-11, as ERRATA E8) only if no sub-element was
  // taken whole or dropped wrongly.
  for (const int dim : {2, 3})
  {
    auto mesh = FixtureMesh(dim, 2);
    const auto cell = FixtureCell(dim);
    auto moments = [dim](const mfem::Vector &x, mfem::Vector &f)
    {
      f(0) = 1.0;
      for (int d = 0; d < dim; d++)
      {
        f(d + 1) = x(d);
      }
    };
    const auto pruned = cutcell::IntegrateDensity(mesh, cell, 2, dim + 1, moments);
    const auto uniform =
        cutcell::IntegrateDensity(mesh, cell, 2, dim + 1, moments, Mode::UNIFORM);
    INFO(dim << "D curved: pruned against uniform " << RelativeDifference(pruned, uniform));
    CHECK(RelativeDifference(pruned, uniform) <= 1e-11);
    CHECK(pruned[1][0] > 1.0);
  }
}

namespace
{

// The edge (v0, v1) of the unit tetrahedron bulged to (0.5, -1.5, 0): y = x - 6 lambda0 x0
// e_y (det J = 1 + 6 x0 > 0; quadratic, so Nodes of order >= 2 hold it exactly).
void Bulge(const mfem::Vector &x, mfem::Vector &y)
{
  y = x;
  y(1) -= 6.0 * (1.0 - x(0) - x(1) - x(2)) * x(0);
}

// An orthogonal map whose largest entry is 2/3: |J|_2 = 1, the largest |J_ij| 2/3.
void Orthogonal(const mfem::Vector &x, mfem::Vector &y)
{
  const double Q[3][3] = {{2.0, 2.0, -1.0}, {-1.0, 2.0, 2.0}, {2.0, -1.0, 2.0}};
  y.SetSize(3);
  for (int i = 0; i < 3; i++)
  {
    y(i) = (Q[i][0] * x(0) + Q[i][1] * x(1) + Q[i][2] * x(2)) / 3.0;
  }
}

// The largest distance from c of the element's mapped vertices and of its mapped points
// on a lattice of the reference tetrahedron (40 steps an edge).
std::array<double, 2> MappedReach(mfem::ElementTransformation &T, const mfem::Vector &c)
{
  std::array<double, 2> reach = {0.0, 0.0};
  mfem::IntegrationPoint ip;
  mfem::Vector x(3);
  const int m = 40;
  for (int i = 0; i <= m; i++)
  {
    for (int j = 0; i + j <= m; j++)
    {
      for (int k = 0; i + j + k <= m; k++)
      {
        ip.Set3(double(i) / m, double(j) / m, double(k) / m);
        T.Transform(ip, x);
        x -= c;
        const bool vertex = (i == m || j == m || k == m || i + j + k == 0);
        reach[0] = vertex ? std::max(reach[0], x.Norml2()) : reach[0];
        reach[1] = std::max(reach[1], x.Norml2());
      }
    }
  }
  return reach;
}

// A 6^3 box of side 6 (interior vertices jittered by up to 0.15 h, std::rand from seed 3),
// order-2 Nodes, mapped by Orthogonal: straight elements whose Jacobian is a rotation.
mfem::Mesh RotatedBox()
{
  auto mesh =
      mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON, 6.0, 6.0, 6.0);
  std::srand(3);
  for (int i = 0; i < mesh.GetNV(); i++)
  {
    double *p = mesh.GetVertex(i);
    const bool boundary =
        std::any_of(p, p + 3, [](double x) { return x < 1e-12 || x > 6.0 - 1e-12; });
    for (int d = 0; d < 3 && !boundary; d++)
    {
      p[d] += 0.15 * (2.0 * std::rand() / RAND_MAX - 1.0);
    }
  }
  mesh.SetCurvature(2);
  mesh.Transform(Orthogonal);
  return mesh;
}

}  // namespace

TEST_CASE("CutCellRule pruned equals uniform on a bulged and on a rotated element",
          "[CutCell][Serial]")
{
  // The curved radius (the reference radius times the largest Frobenius norm of J's
  // Bernstein coefficients) is the bound that decides here: the bulged tetrahedron's edge
  // reaches past its mapped vertices (a radius from the vertices drops cut points), and the
  // rotated box has |J|_2 = 1 with entries of at most 2/3 (a bound from the largest entry
  // undershoots by a third). Pruned equals uniform within 1e-11 (as ERRATA E8).
  auto moments = [](const mfem::Vector &x, mfem::Vector &f)
  {
    f(0) = 1.0;
    for (int d = 0; d < 3; d++)
    {
      f(d + 1) = x(d);
    }
  };
  auto box = RotatedBox();
  const double balls[3][4] = {
      {3.0, 3.0, 3.0, 1.4}, {2.7, 3.2, 2.9, 1.1}, {3.3, 2.8, 3.1, 1.7}};
  for (const auto &b : balls)
  {
    const CellIndicator ball({{0, {b[0], b[1], b[2]}, {0.0, 0.0, 0.0}}}, b[3], 1e-12, 0, 3);
    for (const int p : {2, 4})
    {
      const auto pruned = cutcell::IntegrateDensity(box, ball, p, 4, moments);
      const auto uniform =
          cutcell::IntegrateDensity(box, ball, p, 4, moments, Mode::UNIFORM);
      INFO("rotated box, ball R " << b[3] << ", p = " << p << ": "
                                  << RelativeDifference(pruned, uniform));
      CHECK(RelativeDifference(pruned, uniform) <= 1e-11);
    }
  }
  for (const int nodes : {2, 3})
  {
    mfem::Mesh tet(3, 4, 1, 0, 3);
    const double v[4][3] = {
        {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    for (const auto &x : v)
    {
      tet.AddVertex(x);
    }
    tet.AddTet(0, 1, 2, 3, 1);
    tet.FinalizeTetMesh(1, 0, true);
    tet.SetCurvature(nodes);
    tet.Transform(Bulge);
    mfem::IsoparametricTransformation T;
    tet.GetElementTransformation(0, &T);
    mfem::IntegrationPoint ip;
    ip.Set3(0.25, 0.25, 0.25);
    mfem::Vector c(3);
    T.Transform(ip, c);
    const auto reach = MappedReach(T, c);  // [vertices, element]
    REQUIRE(reach[1] > reach[0] + 0.1);
    const CellIndicator cell({{0, {c(0), c(1), c(2)}, {0.0, 0.0, 0.0}}},
                             0.5 * (reach[0] + reach[1]), 1e-12, 0, 3);
    const auto pruned = cutcell::IntegrateDensity(tet, cell, 2, 4, moments);
    const auto uniform = cutcell::IntegrateDensity(tet, cell, 2, 4, moments, Mode::UNIFORM);
    INFO("bulged tet, Nodes of order " << nodes << ": "
                                       << RelativeDifference(pruned, uniform));
    CHECK(RelativeDifference(pruned, uniform) <= 1e-11);
  }
}

namespace
{

// An ownership file of the product's reader in the temporary directory, removed after use.
class CellOwnershipFile
{
public:
  std::string path;
  explicit CellOwnershipFile(const std::string &rows)
  {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    path = (std::filesystem::temp_directory_path() /
            ("palace-cutcell-ownership-" + std::to_string(stamp) + ".csv"))
               .string();
    std::ofstream output(path);
    output << "Group,Conductor,Slot,Role,Radius,X0,Y0,Z0,X1,Y1,Z1\n" << rows;
  }
  ~CellOwnershipFile() { std::filesystem::remove(path); }
};

// An electrostatic configuration with a response matrix and the CellMatrix key.
nlohmann::json CellMatrixConfig(const nlohmann::json &cell_matrix)
{
  using json = nlohmann::json;
  json config = {{"Problem", {{"Type", "Electrostatic"}, {"Output", "unused"}}},
                 {"Model", {{"Mesh", "unused.msh"}}},
                 {"Domains", {{"Materials", {{{"Attributes", {1}}}}}}},
                 {"Boundaries",
                  {{"PrescribedPotential",
                    {{{"Index", 1}, {"Attributes", {1}}, {"DataFile", "basis.csv"}}}}}},
                 {"Solver", {{"Electrostatic", {{"ResponseMatrix", true}}}}}};
  config["Boundaries"]["Postprocessing"]["Dielectric"] = {
      {{"Index", 1},
       {"Attributes", {2}},
       {"Thickness", 2.0e-3},
       {"Permittivity", 4.0},
       {"EdgeAttributes", {1}},
       {"EdgeDistances", {0.2}},
       {"LocalizeEdgeEnergy", true},
       {"EdgeFrameNormal", {0.0, 1.0, 0.0}}}};
  config["Solver"]["Electrostatic"]["CellMatrix"] = cell_matrix;
  return config;
}

// The cell moments of two indicators on one mesh, equal to the last bit.
bool SameMoments(mfem::Mesh &mesh, const CellIndicator &a, const CellIndicator &b)
{
  return CellMoments(mesh, a) == CellMoments(mesh, b);
}

}  // namespace

TEST_CASE("CutCellRule the configuration key and its cells", "[CutCell][Serial]")
{
  // Solver.Electrostatic.CellMatrix read by IoData and turned into cells by
  // ConfiguredCells: 3D from the ownership file's Signature rows, 2D from the inline sites
  // (ruling P7-R56); each cell equal to the last bit to the indicator built directly, the
  // owned site the one whose slot OwnedSlots names; every refusal by name.
  using Catch::Matchers::ContainsSubstring;
  using json = nlohmann::json;
  const double R = 1.0, pi = std::numbers::pi, tol = 1e-12;
  {
    // 3D: a straight tube along x through the cube [0, 4]^3: the cylinder 4 pi R^2.
    CellOwnershipFile file("1,1,0,Signature,1,0,2,2,4,2,2\n"
                           "2,1,0,Boundary,1,0,1,2,4,1,2\n2,1,0,Signature,1,0,2,2,4,2,2\n");
    auto serial =
        mfem::Mesh::MakeCartesian3D(8, 8, 8, mfem::Element::TETRAHEDRON, 4.0, 4.0, 4.0);
    mfem::ParMesh mesh(Mpi::World(), serial);
    json key = {
        {"OwnershipDataFile", file.path}, {"OwnershipGroup", 1}, {"OwnedSlots", {0}}};
    const IoData iodata(CellMatrixConfig(key), false);
    const auto cells = cutcell::ConfiguredCells(iodata, mesh);
    REQUIRE(cells.size() == 1);
    const CellIndicator direct({{0, {0.0, 2.0, 2.0}, {4.0, 0.0, 0.0}}}, R, tol, 0, 3);
    CHECK(SameMoments(mesh, cells[0], direct));
    CHECK(LevelErrors("key 3D tube", CellMoments(mesh, cells[0]), 4.0 * pi * R * R,
                      {2.0, 2.0, 2.0}, R, 3) <= 1e-3);
    key["OwnershipGroup"] = 2;
    CHECK_THROWS_WITH(cutcell::ConfiguredCells(IoData(CellMatrixConfig(key), false), mesh),
                      ContainsSubstring("has Boundary rows"));
    key["OwnershipGroup"] = 1;
    key["OwnedSlots"] = {1};
    CHECK_THROWS_WITH(cutcell::ConfiguredCells(IoData(CellMatrixConfig(key), false), mesh),
                      ContainsSubstring("owned slot 1 has no segment"));
  }
  {
    // 2D: the film [0.5, 2] x [1.75, 2] unmeshed, metal ends at its corners (2, 2) (slot 0)
    // and (0.5, 1.75) (slot 1), 1.52 R apart: OwnedSlots [0] gives slot 0's cell, [1]
    // slot 1's; alone, the site (2, 2) gives the film corner's closed form (as above).
    auto serial = SquareWithHole(0.25, {0.5, 1.75}, {2.0, 2.0});
    mfem::ParMesh mesh(Mpi::World(), serial);
    const std::vector<Segment> sites = {{0, {2.0, 2.0, 0.0}, {0.0, 0.0, 0.0}},
                                        {1, {0.5, 1.75, 0.0}, {0.0, 0.0, 0.0}}};
    json key = {
        {"Radius", R}, {"Sites", {{2.0, 2.0, 0}, {0.5, 1.75, 1}}}, {"OwnedSlots", {0, 1}}};
    const auto cells = cutcell::ConfiguredCells(IoData(CellMatrixConfig(key), false), mesh);
    REQUIRE(cells.size() == 2);
    CHECK(SameMoments(mesh, cells[0], CellIndicator(sites, R, tol, 0, 2)));
    CHECK(SameMoments(mesh, cells[1], CellIndicator(sites, R, tol, 1, 2)));
    CHECK_FALSE(SameMoments(mesh, cells[0], cells[1]));
    key["Sites"] = {{2.0, 2.0, 0}};
    key["OwnedSlots"] = {0};
    const auto alone = cutcell::ConfiguredCells(IoData(CellMatrixConfig(key), false), mesh);
    REQUIRE(alone.size() == 1);
    const double t = 0.25;
    const double strip =
        0.5 * t * std::sqrt(R * R - t * t) + 0.5 * R * R * std::asin(t / R);
    const double area = pi * R * R - strip;
    const double mx = -0.5 * (R * R * t - t * t * t / 3.0),
                 my = -(R * R * R - std::pow(R * R - t * t, 1.5)) / 3.0;
    CHECK(LevelErrors("key 2D film corner", CellMoments(mesh, alone[0]), area,
                      {2.0 - mx / area, 2.0 - my / area, 0.0}, R, 2) <= 1e-3);
    // A site 0.3 R inside the meshed domain: no boundary node within 1e-9 Radius.
    key["Sites"] = {{2.0, 2.3, 0}};
    CHECK_THROWS_WITH(cutcell::ConfiguredCells(IoData(CellMatrixConfig(key), false), mesh),
                      ContainsSubstring("is not on the boundary of the meshed domain"));
  }
  {
    // A mesh length scale of 2 (Lc = 2 L0): Radius and Sites are in mesh units and the mesh
    // in nondimensional coordinates, so the cell's radius is Radius / 2. The domain [0,
    // 4]^2 mesh units, the site (2, 0) on its edge, Radius 0.9 (3.6 h): the half disk; its
    // area within the level bar.
    const double radius = 0.9, scale = 2.0, r = radius / scale;
    json key = {{"Radius", radius}, {"Sites", {{2.0, 0.0, 0}}}, {"OwnedSlots", {0}}};
    IoData iodata(CellMatrixConfig(key), false);
    iodata.units = Units(1.0e-6, scale * 1.0e-6);
    REQUIRE(iodata.units.GetMeshLengthRelativeScale() == scale);
    auto serial = mfem::Mesh::MakeCartesian2D(16, 16, mfem::Element::TRIANGLE, true,
                                              4.0 / scale, 4.0 / scale);
    mfem::ParMesh mesh(Mpi::World(), serial);
    const auto cells = cutcell::ConfiguredCells(iodata, mesh);
    REQUIRE(cells.size() == 1);
    CHECK(std::abs(cells[0].Radius() - r) <= 1e-15);
    const auto m = CellMoments(mesh, cells[0]);
    const double area = 0.5 * pi * r * r;
    LevelErrors("key 2D mesh length scale 2", m, area, {1.0, 4.0 * r / (3.0 * pi), 0.0}, r,
                2);
    CHECK(std::abs(m[1][0] / area - 1.0) <= std::abs(m[1][0] - m[0][0]) / area);
    CHECK(std::abs(m[1][0] / area - 1.0) <= 2e-3);
  }
  {
    // The key's refused forms, at load.
    const json sites = {{"Radius", R}, {"Sites", {{2.0, 2.0, 0}}}, {"OwnedSlots", {0}}};
    auto config = CellMatrixConfig(sites);
    CHECK_NOTHROW(IoData(config, false));
    config["Solver"]["Electrostatic"]["CellMatrix"].erase("OwnedSlots");
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("needs \"OwnedSlots\""));
    config = CellMatrixConfig(sites);
    config["Solver"]["Electrostatic"]["CellMatrix"]["OwnershipDataFile"] = "own.csv";
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("either an"));
    config = CellMatrixConfig(sites);
    config["Solver"]["Electrostatic"]["CellMatrix"]["Sites"] = {{2.0, 2.0}};
    CHECK_THROWS_WITH(IoData(config, false), ContainsSubstring("[x, y, slot]"));
    config = CellMatrixConfig(sites);
    config["Solver"]["Electrostatic"]["ResponseMatrix"] = false;
    CHECK_THROWS(IoData(config, false));
    config = CellMatrixConfig(sites);
    config["Solver"]["Electrostatic"].erase("CellMatrix");
    CHECK_FALSE(IoData(config, false).solver.electrostatic.cell_matrix.has_value());
  }
}

namespace
{

// PART A2 (ruling P7-R62): the revolution measure 2 pi r of an axisymmetric (r, z) run. A
// full tensor for the fields phi = r and phi = z (exact in the order-4 H1 space): their
// cell matrix is 1/2 eps times the revolved cell's volume.
void RZPermittivity(int, mfem::DenseMatrix &eps)
{
  eps.SetSize(2);
  eps(0, 0) = 2.0;
  eps(0, 1) = eps(1, 0) = 0.3;
  eps(1, 1) = 1.5;
}

// Caller 1 with the revolution measure on the fields r and z of order 4.
cutcell::CellMatrix RevolvedCell(mfem::ParMesh &mesh, const CellIndicator &cell)
{
  mfem::H1_FECollection fec(4, 2);
  mfem::ParFiniteElementSpace fespace(&mesh, &fec);
  mfem::ParGridFunction r(&fespace), z(&fespace);
  mfem::FunctionCoefficient fr([](const mfem::Vector &x) { return x(0); });
  mfem::FunctionCoefficient fz([](const mfem::Vector &x) { return x(1); });
  r.ProjectCoefficient(fr);
  z.ProjectCoefficient(fz);
  return cutcell::AssembleCellMatrix(fespace, {&r, &z}, RZPermittivity, cell, true);
}

// A revolved cell against its closed forms (V and the mean (r, z) over it): level 3 within
// 1e-3 and level 2 within 2e-3 (ERRATA E1's bar; both printed by LevelErrors); the matrix
// of the fields r and z is 1/2 eps times the rule's own volume at each level (roundoff).
void CheckRevolved(const std::string &name, const cutcell::CellMatrix &cell, double volume,
                   const std::array<double, 3> &centroid, double R)
{
  CHECK(LevelErrors(name, cell.moments, volume, centroid, R, 2) <= 1e-3);
  const auto &m2 = cell.moments[0];
  CHECK(std::abs(m2[0] / volume - 1.0) <= 2e-3);
  for (int d = 0; d < 2; d++)
  {
    CHECK(std::abs(m2[d + 1] / m2[0] - centroid[d]) / R <= 2e-3);
  }
  mfem::DenseMatrix eps;
  RZPermittivity(0, eps);
  double worst = 0.0;
  for (int l = 0; l < 2; l++)
  {
    for (int i = 0; i < 2; i++)
    {
      for (int j = 0; j < 2; j++)
      {
        const double exact = 0.5 * eps(i, j) * cell.moments[l][0];
        worst =
            std::max(worst, std::abs(cell.matrix[l](i, j) - exact) / cell.moments[l][0]);
      }
    }
  }
  // Roundoff of the order-4 gradient of r and z (measured <= 5e-13 of V).
  fmt::print("CutCellRule {}: the fields r and z: matrix - eps V / 2 at most {:.2e} V\n",
             name, worst);
  CHECK(worst <= 1e-11);
}

}  // namespace

TEST_CASE(
    "CutCellRule axisymmetric closed forms: a disk, two half-disks, a disk cut by the "
    "axis",
    "[CutCell][Serial]")
{
  // The revolution measure on the fixture's square [0, 4]^2 (x = r; triangles of edge R /
  // 4): the volume 2 pi INT r dA and the mean (r, z) over it. A disk at (r_c, z_c): 2 pi
  // r_c pi R^2 (the centroid theorem), mean r = r_c + R^2 / (4 r_c); a half-disk against
  // the plane z = 0: half of it, mean (r_c + R^2 / (4 r_c), 4 R / (3 pi)); against the
  // plane r = 4 (u = r - 4 in [-R, 0]: its planar centroid 4 - 4 R / (3 pi), the
  // curvature's own term); a disk at c < R cut by the axis side r = 0: the integrals of (u
  // + c)^k sqrt(R^2 - u^2) over [-c, R]. The fields r and z: the matrix 1/2 eps V.
  const double R = 1.0, pi = std::numbers::pi, tol = 1e-12 * R;
  auto serial = FixtureMesh(2, 0);
  mfem::ParMesh mesh(MPI_COMM_SELF, serial);
  auto site = [&](double x, double y)
  { return CellIndicator({{0, {x, y, 0.0}, {0.0, 0.0, 0.0}}}, R, tol, 0, 2); };
  {
    const double rc = 2.25, v = 2.0 * pi * rc * pi * R * R;
    CheckRevolved("axisymmetric disk", RevolvedCell(mesh, site(rc, 1.75)), v,
                  {rc + R * R / (4.0 * rc), 1.75, 0.0}, R);
  }
  {
    const double rc = 2.0, v = pi * rc * pi * R * R;
    CheckRevolved("axisymmetric half-disk against z = 0", RevolvedCell(mesh, site(rc, 0.0)),
                  v, {rc + R * R / (4.0 * rc), 4.0 * R / (3.0 * pi), 0.0}, R);
  }
  {
    const double a = 0.5 * pi * R * R, mu = -2.0 / 3.0 * R * R * R,
                 mu2 = pi * R * R * R * R / 8.0;
    CheckRevolved("axisymmetric half-disk against r = 4",
                  RevolvedCell(mesh, site(4.0, 2.0)), 2.0 * pi * (4.0 * a + mu),
                  {(16.0 * a + 8.0 * mu + mu2) / (4.0 * a + mu), 2.0, 0.0}, R);
  }
  {
    const double c = 0.4;
    auto root = [&](double u) { return std::sqrt(std::max(R * R - u * u, 0.0)); };
    auto F0 = [&](double u) { return 0.5 * u * root(u) + 0.5 * R * R * std::asin(u / R); };
    auto F1 = [&](double u) { return -std::pow(root(u), 3) / 3.0; };
    auto F2 = [&](double u)
    {
      return u / 8.0 * (2.0 * u * u - R * R) * root(u) +
             std::pow(R, 4) / 8.0 * std::asin(u / R);
    };
    auto span = [&](const auto &F) { return F(R) - F(-c); };
    const double v = 4.0 * pi * (span(F1) + c * span(F0));
    const double mr = 4.0 * pi * (span(F2) + 2.0 * c * span(F1) + c * c * span(F0));
    CheckRevolved("axisymmetric disk cut by the axis", RevolvedCell(mesh, site(c, 2.0)), v,
                  {mr / v, 2.0, 0.0}, R);
  }
}

TEST_CASE("CutCellRule axisymmetric whole mesh is Palace's axisymmetric domain matrix",
          "[CutCell][Serial][Parallel]")
{
  // CONTRACT.md 9 (a): with a cell holding every element, the axisymmetric cell matrix is
  // Palace's own domain matrix of an axisymmetric run (Mesh::SetAxisymmetric: libCEED's
  // DiffusionIntegrator with the geometry factor qw detJ 2 pi x, as DomainPostOperator's
  // M_elec): 1/2 V_j^T M V_i within 1e-11 of its largest entry, orders 1 to 4, random
  // fields, the anisotropic tensor on half of the mesh, with and without (order-1) Nodes;
  // the revolved volume of [0, 4]^2, 2 pi INT x dA = 64 pi, within 1e-12.
  MPI_Comm comm = Mpi::World();
  for (const int nodes : {0, 1})
  {
    for (const int order : {1, 2, 3, 4})
    {
      auto serial = FixtureMesh(2, nodes);
      SetTwoAttributes(serial);
      Mesh mesh(comm, serial);
      mesh.SetAxisymmetric(true);
      fem::DefaultIntegrationOrder::p_trial = order;
      mfem::H1_FECollection fec(order, 2);
      FiniteElementSpace fespace(mesh, &fec);
      mfem::DenseTensor eps(2, 2, 2);
      FixturePermittivity(1, eps(0));
      FixturePermittivity(2, eps(1));
      mfem::Array<int> attr_mat(static_cast<int>(mesh.MaxCeedAttribute()));
      attr_mat = -1;
      for (int k = 0; k < 2; k++)
      {
        for (auto attr : mesh.GetCeedAttributes(k + 1))
        {
          attr_mat[attr - 1] = k;
        }
      }
      MaterialPropertyCoefficient coefficient(attr_mat, eps);
      BilinearForm m(fespace);
      m.AddDomainIntegrator<DiffusionIntegrator>(coefficient);
      const auto M = m.PartialAssemble();
      const int n = 4;
      std::vector<Vector> local(n);
      std::vector<const mfem::Vector *> fields;
      mfem::ParGridFunction gf(&fespace.Get());
      for (int i = 0; i < n; i++)
      {
        Vector t(fespace.GetTrueVSize());
        linalg::SetRandom(comm, t, i + 1);
        gf.SetFromTrueDofs(t);
        local[i] = gf;
        fields.push_back(&local[i]);
      }
      mfem::DenseMatrix Q(n);
      Vector D(local[0].Size());
      for (int i = 0; i < n; i++)
      {
        M->Mult(local[i], D);
        for (int j = 0; j < n; j++)
        {
          Q(i, j) = 0.5 * linalg::LocalDot(local[j], D);
        }
      }
      Mpi::GlobalSum(n * n, Q.GetData(), comm);
      const CellIndicator whole({{0, {2.5, 3.0, 0.0}, {0.0, 0.0, 0.0}}}, 100.0, 1e-12, 0,
                                2);
      const auto cell = cutcell::AssembleCellMatrix(fespace.Get(), fields,
                                                    FixturePermittivity, whole, true);
      double worst = 0.0;
      for (int l = 0; l < 2; l++)
      {
        for (int k = 0; k < n * n; k++)
        {
          worst = std::max(worst, std::abs(cell.matrix[l].GetData()[k] - Q.GetData()[k]) /
                                      Q.MaxMaxNorm());
        }
      }
      INFO("nodes " << nodes << ", order " << order << ": the largest difference "
                    << worst);
      CHECK(worst <= 1e-11);
      CHECK(std::abs(cell.moments[1][0] / (64.0 * std::numbers::pi) - 1.0) <= 1e-12);
    }
  }
}

TEST_CASE("CutCellRule axisymmetric callers equal at every rank count",
          "[CutCell][Serial][Parallel]")
{
  // Both callers with the revolution measure at 1, 2, 5, 8 processes (this case runs at
  // each): the fixture's two-site cell, three interpolated fields of order 3 (the same
  // nodal values on every partition), with and without Nodes: caller 1's matrices and
  // moments and caller 2's energies of the three fields within 1e-13 of the one-process
  // value; caller 2 equals caller 1's diagonal within 1e-12 (the device side takes the same
  // weight); the measure refused by name on a 3D mesh.
  MPI_Comm comm = Mpi::World();
  for (const int nodes : {0, 1})
  {
    auto serial = FixtureMesh(2, nodes);
    SetTwoAttributes(serial);
    auto callers = [&](mfem::ParMesh &mesh)
    {
      mfem::H1_FECollection fec(3, 2);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      std::vector<mfem::ParGridFunction> gf;
      gf.reserve(3);
      for (int i = 0; i < 3; i++)
      {
        gf.emplace_back(&fespace);
        mfem::FunctionCoefficient f(
            [i](const mfem::Vector &x)
            { return std::sin(0.7 * x(0) + i) * std::cos(0.5 * x(1)) + (i + 1) * x(0); });
        gf.back().ProjectCoefficient(f);
      }
      std::vector<const mfem::Vector *> fields = {&gf[0], &gf[1], &gf[2]};
      auto matrix = cutcell::AssembleCellMatrix(fespace, fields, FixturePermittivity,
                                                FixtureCell(2), true);
      std::vector<std::array<double, 2>> energies;
      for (const auto &phi : gf)
      {
        energies.push_back(
            cutcell::CellEnergies(phi, FixturePermittivity, {FixtureCell(2)}, true)[0]);
      }
      return std::make_pair(matrix, energies);
    };
    mfem::ParMesh self(MPI_COMM_SELF, serial);
    const auto [reference, reference_energies] = callers(self);
    mfem::ParMesh mesh(comm, serial);
    const auto [parallel, energies] = callers(mesh);
    double worst = 0.0, device = 0.0;
    for (int l = 0; l < 2; l++)
    {
      for (int i = 0; i < 9; i++)
      {
        worst = std::max(worst, std::abs(parallel.matrix[l].GetData()[i] -
                                         reference.matrix[l].GetData()[i]) /
                                    reference.matrix[l].MaxMaxNorm());
      }
      for (int d = 0; d <= 2; d++)
      {
        worst = std::max(worst,
                         std::abs(parallel.moments[l][d] / reference.moments[l][d] - 1.0));
      }
      for (int i = 0; i < 3; i++)
      {
        worst = std::max(worst, std::abs(energies[i][l] / reference_energies[i][l] - 1.0));
        device =
            std::max(device, std::abs(energies[i][l] / parallel.matrix[l](i, i) - 1.0));
      }
    }
    INFO("nodes " << nodes << ", " << Mpi::Size(comm) << " processes: " << worst
                  << "; caller 2 against caller 1 " << device);
    CHECK(worst <= 1e-13);
    CHECK(device <= 1e-12);
  }
  auto box = FixtureMesh(3, 0);
  mfem::ParMesh mesh3(comm, box);
  mfem::H1_FECollection fec(1, 3);
  mfem::ParFiniteElementSpace fespace(&mesh3, &fec);
  mfem::ParGridFunction phi(&fespace);
  phi = 0.0;
  CHECK_THROWS_WITH(cutcell::AssembleCellMatrix(fespace, {&phi}, FixturePermittivity,
                                                FixtureCell(3), true),
                    Catch::Matchers::ContainsSubstring("needs a two-dimensional mesh"));
  CHECK_THROWS_WITH(cutcell::CellEnergies(phi, FixturePermittivity, {FixtureCell(3)}, true),
                    Catch::Matchers::ContainsSubstring("needs a two-dimensional mesh"));
}

namespace
{

// The segments of one partition on the fixture meshes: lines along x across the domain cut
// into unit pieces, their slots cycling over five, and in 2D a point site; R 0.3 (the
// grid's cell 0.6: a 2D ball's box reads fewer cells than the grid holds, the grid's own
// path; a 3D one reads more, the path over every cell).
std::vector<Segment> PartitionSegments(int dim)
{
  std::vector<Segment> segments;
  const int lines = (dim == 3) ? 6 : 8, length = (dim == 3) ? 5 : 4;
  for (int i = 0; i < lines; i++)
  {
    const double y = 0.25 + ((dim == 3) ? 1.0 : 0.5) * i;
    const double z = (dim == 3) ? 1.0 + 0.5 * (i % 3) : 0.0;
    for (int k = 0; k < length; k++)
    {
      segments.push_back({(i + k) % 5, {static_cast<double>(k), y, z}, {1.0, 0.0, 0.0}});
    }
  }
  if (dim == 2)
  {
    segments.push_back({3, {1.7, 1.1, 0.0}, {0.0, 0.0, 0.0}});
  }
  return segments;
}

}  // namespace

TEST_CASE("CutCellRule the cells of one partition equal the cells one at a time",
          "[CutCell][Serial][Parallel]")
{
  // PartitionCellEnergies (the wiring's device side, W5) against CellEnergies on
  // CellIndicator(every segment, R, tol, slot) slot by slot: BIT FOR BIT at both levels,
  // in 2D and 3D, on the plain and the curved fixture mesh, for the wanted slots out of
  // order and one no segment holds (its energies 0), at every rank count; another integrand
  // (q = 2) gives the cell's volume as caller 1 does (1e-13); a slot wanted twice and a
  // radius that is not positive refused.
  MPI_Comm comm = Mpi::World();
  const double R = 0.3, tol = 1e-12;
  const std::vector<int> slots = {3, 0, 7, 4};
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      auto serial = FixtureMesh(dim, nodes);
      mfem::ParMesh mesh(comm, serial);
      mfem::H1_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction phi(&fespace);
      mfem::FunctionCoefficient f(
          [dim](const mfem::Vector &x)
          { return std::sin(x(0)) * x(1) + ((dim == 3) ? x(2) * x(2) * x(0) : x(0)); });
      phi.ProjectCoefficient(f);
      const auto segments = PartitionSegments(dim);
      const auto all =
          cutcell::PartitionCellEnergies(fespace, cutcell::PotentialDensity(phi),
                                         FixturePermittivity, segments, R, tol, slots);
      std::vector<CellIndicator> cells;
      for (const int slot : slots)
      {
        cells.emplace_back(segments, R, tol, slot, dim);
      }
      const auto one = cutcell::CellEnergies(phi, FixturePermittivity, cells);
      REQUIRE(all.size() == slots.size());
      for (std::size_t k = 0; k < slots.size(); k++)
      {
        INFO("dim " << dim << " nodes " << nodes << " slot " << slots[k]);
        CHECK(all[k][0] == one[k][0]);
        CHECK(all[k][1] == one[k][1]);
        CHECK(((slots[k] == 7) ? (all[k][1] == 0.0) : (all[k][1] > 0.0)));
      }
      // Another integrand (WR-R4 (4)): q = 2 integrates each cell's volume, caller 1's.
      const auto volume = cutcell::PartitionCellEnergies(
          fespace, [](mfem::ElementTransformation &, const mfem::DenseMatrix &)
          { return 2.0; }, FixturePermittivity, segments, R, tol, {0});
      const auto M = cutcell::AssembleCellMatrix(fespace, {&phi}, FixturePermittivity,
                                                 CellIndicator(segments, R, tol, 0, dim));
      for (int l = 0; l < 2; l++)
      {
        CHECK(std::abs(volume[0][l] / M.moments[l][0] - 1.0) <= 1e-13);
      }
      const auto q = cutcell::PotentialDensity(phi);
      CHECK_THROWS_AS(cutcell::PartitionCellEnergies(fespace, q, FixturePermittivity,
                                                     segments, R, tol, {0, 3, 0}),
                      std::invalid_argument);
      CHECK_THROWS_AS(cutcell::PartitionCellEnergies(fespace, q, FixturePermittivity,
                                                     segments, 0.0, tol, slots),
                      std::invalid_argument);
    }
  }
}

TEST_CASE("CutCellRule the slots of one element at once equal the slots one at a time",
          "[CutCell][Serial]")
{
  // BuildSlotRules (ruling WR-R33) against BuildElementRules slot by slot on every element
  // of the plain and the curved fixture mesh in 2D and 3D: the same return and the same
  // points and weights BIT FOR BIT at both levels, for the partition's segments (slots
  // cycling over five: ties at the pieces' joints; a point site in 2D) and a slot no
  // segment holds; the work counted (balls and points once for all slots).
  const double R = 0.3, tol = 1e-12;
  const std::vector<int> slots = {0, 1, 2, 3, 4, 7};
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      auto mesh = FixtureMesh(dim, nodes);
      const auto segments = PartitionSegments(dim);
      const CellIndicator cell(segments, R, tol, 7, dim);
      mfem::IsoparametricTransformation T;
      std::vector<cutcell::ElementRules> together;
      cutcell::PartitionWork work;
      std::size_t points = 0, met = 0, different = 0;
      for (int e = 0; e < mesh.GetNE(); e++)
      {
        mesh.GetElementTransformation(e, &T);
        const int order = cutcell::FieldRuleOrder(2, T);
        const auto built = cutcell::BuildSlotRules(T, cell, slots, order, together, work);
        REQUIRE(built.size() == slots.size());
        for (std::size_t i = 0; i < slots.size(); i++)
        {
          mesh.GetElementTransformation(e, &T);
          cutcell::ElementRules alone;
          const bool one = cutcell::BuildElementRules(
              T, CellIndicator(segments, R, tol, slots[i], dim), order, alone);
          different += (built[i] != one) ? 1 : 0;
          met += one ? 1 : 0;
          for (int l = 0; l < 2; l++)
          {
            REQUIRE(together[i].level[l].GetNPoints() == alone.level[l].GetNPoints());
            for (int p = 0; p < alone.level[l].GetNPoints(); p++)
            {
              const auto &a = together[i].level[l].IntPoint(p);
              const auto &b = alone.level[l].IntPoint(p);
              different +=
                  (a.x == b.x && a.y == b.y && a.z == b.z && a.weight == b.weight) ? 0 : 1;
              points++;
            }
          }
        }
      }
      INFO("dim " << dim << " nodes " << nodes << " points " << points);
      CHECK(different == 0);
      CHECK(met > 0);
      CHECK(points > 0);
      CHECK(work.balls > 0);
      CHECK(work.points > 0);
    }
  }
}

TEST_CASE("CutCellRule the rules formed once applied to several fields equal each call",
          "[CutCell][Serial][Parallel]")
{
  // BuildPartitionCellRules once and ApplyPartitionCellRules to the integrands {phi's
  // density, psi's density, 2} (ruling WR-R34) against PartitionCellEnergies per integrand:
  // BIT FOR BIT at both levels, in 2D and 3D, on the plain and the curved fixture mesh, at
  // every rank count; a space on another mesh refused; the work: the elements with an
  // owned slot at most its slot-elements, balls, points and kept rule points counted.
  MPI_Comm comm = Mpi::World();
  const double R = 0.3, tol = 1e-12;
  const std::vector<int> slots = {3, 0, 7, 4};
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      auto serial = FixtureMesh(dim, nodes);
      mfem::ParMesh mesh(comm, serial);
      mfem::H1_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction phi(&fespace), psi(&fespace);
      mfem::FunctionCoefficient f([](const mfem::Vector &x)
                                  { return std::sin(x(0)) * x(1) + x(0); });
      mfem::FunctionCoefficient g([](const mfem::Vector &x)
                                  { return std::cos(x(1)) + x(0) * x(0); });
      phi.ProjectCoefficient(f);
      psi.ProjectCoefficient(g);
      const auto segments = PartitionSegments(dim);
      const std::vector<cutcell::CellIntegrand> q = {
          cutcell::PotentialDensity(phi), cutcell::PotentialDensity(psi),
          [](mfem::ElementTransformation &, const mfem::DenseMatrix &) { return 2.0; }};
      const auto rules =
          cutcell::BuildPartitionCellRules(fespace, segments, R, tol, slots, false);
      const cutcell::PartitionWork &work = rules.work;
      for (std::size_t i = 0; i < q.size(); i++)
      {
        const auto applied =
            cutcell::ApplyPartitionCellRules(rules, fespace, q[i], FixturePermittivity);
        const auto one = cutcell::PartitionCellEnergies(fespace, q[i], FixturePermittivity,
                                                        segments, R, tol, slots);
        REQUIRE(applied.size() == slots.size());
        for (std::size_t k = 0; k < slots.size(); k++)
        {
          INFO("dim " << dim << " nodes " << nodes << " integrand " << i << " slot "
                      << slots[k]);
          CHECK(applied[k][0] == one[k][0]);
          CHECK(applied[k][1] == one[k][1]);
        }
      }
      mfem::ParMesh other(comm, serial);
      mfem::ParFiniteElementSpace elsewhere(&other, &fec);
      CHECK_THROWS_AS(
          cutcell::ApplyPartitionCellRules(rules, elsewhere, q[2], FixturePermittivity),
          std::invalid_argument);
      CHECK(work.elements <= work.slot_elements);
      CHECK(work.seconds >= 0.0);
      long long counted[4] = {work.elements, work.balls, work.points, work.rule_points};
      Mpi::GlobalSum(4, counted, comm);
      CHECK(counted[0] > 0);
      CHECK(counted[1] >= counted[0]);
      CHECK(counted[2] > 0);
      CHECK(counted[3] > 0);
    }
  }
}

TEST_CASE("CutCellRule the rules and energies an element at a time equal the held rules "
          "applied",
          "[CutCell][Serial][Parallel]")
{
  // StreamPartitionCellEnergies over the integrands {phi's density, psi's density, 2}
  // against BuildPartitionCellRules once and ApplyPartitionCellRules per integrand: every
  // slot's two levels BIT FOR BIT, in 2D and 3D, on the plain and the curved fixture mesh,
  // at every rank count, with the build's counts; slots that no segment holds: no slot met,
  // every energy the apply's 0; an integrand's throw is the stream's (not collective).
  MPI_Comm comm = Mpi::World();
  const double R = 0.3, tol = 1e-12;
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      auto serial = FixtureMesh(dim, nodes);
      mfem::ParMesh mesh(comm, serial);
      mfem::H1_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction phi(&fespace), psi(&fespace);
      mfem::FunctionCoefficient f([](const mfem::Vector &x)
                                  { return std::sin(x(0)) * x(1) + x(0); });
      mfem::FunctionCoefficient g([](const mfem::Vector &x)
                                  { return std::cos(x(1)) + x(0) * x(0); });
      phi.ProjectCoefficient(f);
      psi.ProjectCoefficient(g);
      const auto segments = PartitionSegments(dim);
      const std::vector<cutcell::CellIntegrand> q = {
          cutcell::PotentialDensity(phi), cutcell::PotentialDensity(psi),
          [](mfem::ElementTransformation &, const mfem::DenseMatrix &) { return 2.0; }};
      for (const std::vector<int> &slots :
           {std::vector<int>{3, 0, 7, 4}, std::vector<int>{901, 902}})
      {
        const auto rules =
            cutcell::BuildPartitionCellRules(fespace, segments, R, tol, slots, false);
        const auto streamed = cutcell::StreamPartitionCellEnergies(
            fespace, q, FixturePermittivity, segments, R, tol, slots, false, {});
        CHECK(streamed.met.size() <= slots.size());
        CHECK(streamed.local.size() == q.size());
        CHECK((streamed.work.elements == rules.work.elements &&
               streamed.work.slot_elements == rules.work.slot_elements &&
               streamed.work.near_segments == rules.work.near_segments &&
               streamed.work.balls == rules.work.balls &&
               streamed.work.points == rules.work.points &&
               streamed.work.rule_points == rules.work.rule_points));
        for (std::size_t i = 0; i < q.size(); i++)
        {
          const auto held =
              cutcell::ApplyPartitionCellRules(rules, fespace, q[i], FixturePermittivity);
          const auto mine = streamed.Energies(i, comm);
          REQUIRE(mine.size() == slots.size());
          for (std::size_t k = 0; k < slots.size(); k++)
          {
            INFO("dim " << dim << " nodes " << nodes << " integrand " << i << " slot "
                        << slots[k]);
            CHECK(std::bit_cast<std::uint64_t>(mine[k][0]) ==
                  std::bit_cast<std::uint64_t>(held[k][0]));
            CHECK(std::bit_cast<std::uint64_t>(mine[k][1]) ==
                  std::bit_cast<std::uint64_t>(held[k][1]));
          }
        }
      }
      const std::vector<cutcell::CellIntegrand> bad = {
          [](mfem::ElementTransformation &, const mfem::DenseMatrix &) -> double
          { throw std::runtime_error("a planted integrand defect"); }};
      long long elements =
          cutcell::BuildPartitionCellRules(fespace, segments, R, tol, {3, 0, 7, 4}, false)
              .work.elements;
      if (elements > 0)
      {
        CHECK_THROWS_AS(
            cutcell::StreamPartitionCellEnergies(fespace, bad, FixturePermittivity,
                                                 segments, R, tol, {3, 0, 7, 4}, false, {}),
            std::runtime_error);
      }
    }
  }
}

TEST_CASE("CutCellRule the rules and energies in blocks of elements equal the element form "
          "and the held rules applied",
          "[CutCell][Serial][Parallel]")
{
  // The stream's blocks (internal::StreamPartitionCellEnergiesInBlocks) of 1 element (the
  // element form), 2, 7 and more than a process's elements, of a 1-byte bound (each element
  // its own block), of three times the largest element's bytes and of the product's bound:
  // every slot's two levels BIT FOR BIT the element form's and the held rules applied, and
  // EVERY INTEGRAND'S CALLS (the element and the point's bits, in order) the held apply's:
  // no term moves, even where a compensated sum would hide it; the blocks' law: each
  // element's bytes (its record, its lists' capacities, its rules' points) and the blocks a
  // bound closes, counted here from the held rules. In 2D and 3D, plain and curved, every
  // rank.
  MPI_Comm comm = Mpi::World();
  const double R = 0.3, tol = 1e-12;
  const auto none = std::numeric_limits<std::size_t>::max();
  const auto bits = [](double v) { return std::bit_cast<std::uint64_t>(v); };
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      auto serial = FixtureMesh(dim, nodes);
      mfem::ParMesh mesh(comm, serial);
      mfem::H1_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction phi(&fespace), psi(&fespace);
      mfem::FunctionCoefficient f([](const mfem::Vector &x)
                                  { return std::sin(x(0)) * x(1) + x(0); });
      mfem::FunctionCoefficient g([](const mfem::Vector &x)
                                  { return std::cos(x(1)) + x(0) * x(0); });
      phi.ProjectCoefficient(f);
      psi.ProjectCoefficient(g);
      const auto segments = PartitionSegments(dim);
      const std::vector<int> slots = {3, 0, 7, 4};
      std::vector<std::vector<std::uint64_t>> log(2);
      const auto logged = [&](std::size_t i,
                              cutcell::CellIntegrand q) -> cutcell::CellIntegrand
      {
        return [&log, &bits, i, q](mfem::ElementTransformation &T,
                                   const mfem::DenseMatrix &eps)
        {
          const mfem::IntegrationPoint &ip = T.GetIntPoint();
          log[i].insert(log[i].end(), {static_cast<std::uint64_t>(T.ElementNo), bits(ip.x),
                                       bits(ip.y), bits(ip.z), bits(ip.weight)});
          return q(T, eps);
        };
      };
      const std::vector<cutcell::CellIntegrand> q = {
          logged(0, cutcell::PotentialDensity(phi)),
          logged(1, cutcell::PotentialDensity(psi))};
      const auto rules =
          cutcell::BuildPartitionCellRules(fespace, segments, R, tol, slots, false);
      std::vector<std::vector<std::array<double, 2>>> held;
      for (std::size_t i = 0; i < q.size(); i++)
      {
        held.push_back(
            cutcell::ApplyPartitionCellRules(rules, fespace, q[i], FixturePermittivity));
      }
      const auto held_log = log;
      // Each element's bytes by the law, from the held rules (the same build, the same
      // lists).
      std::vector<std::size_t> own;
      for (const auto &element : rules.elements)
      {
        std::size_t b = sizeof(element) + element.near.capacity() * sizeof(std::uint32_t) +
                        element.slots.capacity() *
                            sizeof(std::pair<std::size_t, cutcell::ElementRules>);
        for (const auto &slot : element.slots)
        {
          b += (slot.second.level[0].Capacity() + slot.second.level[1].Capacity()) *
               sizeof(mfem::IntegrationPoint);
        }
        own.push_back(b);
      }
      const std::size_t largest =
          own.empty() ? 0 : *std::max_element(own.begin(), own.end());
      const std::size_t n = own.size();
      std::vector<std::vector<std::array<double, 2>>> element_form;
      for (const auto &[bound, count] : std::vector<std::pair<std::size_t, std::size_t>>{
               {none, 1},
               {none, 2},
               {none, 7},
               {none, n + 1},
               {1, none},
               {3 * largest, none},
               {cutcell::kCellRulesBlockBytes, none}})
      {
        INFO("dim " << dim << " nodes " << nodes << " bound " << bound << " count "
                    << count);
        for (auto &calls : log)
        {
          calls.clear();
        }
        const auto streamed = cutcell::internal::StreamPartitionCellEnergiesInBlocks(
            fespace, q, FixturePermittivity, segments, R, tol, slots, false, {}, bound,
            count);
        CHECK((log == held_log));  // (not decomposed: the logs are long)
        // The blocks the law closes: at the first element whose bytes bring a block to the
        // bound, or at `count` elements; the most bytes a block held.
        std::size_t blocks = 0, most = 0, bytes = 0, in = 0;
        for (std::size_t e = 0; e < n; e++)
        {
          bytes += own[e];
          if (++in >= count || bytes >= bound || e + 1 == n)
          {
            blocks++;
            most = std::max(most, bytes);
            bytes = 0;
            in = 0;
          }
        }
        CHECK(streamed.blocks == blocks);
        CHECK(streamed.block_bytes == most);
        CHECK(streamed.element_bytes == largest);
        CHECK(streamed.work.elements == rules.work.elements);
        CHECK(streamed.work.rule_points == rules.work.rule_points);
        for (std::size_t i = 0; i < q.size(); i++)
        {
          const auto mine = streamed.Energies(i, comm);
          REQUIRE(mine.size() == slots.size());
          if (element_form.size() < q.size())
          {
            element_form.push_back(mine);  // the first form: one element a block
          }
          for (std::size_t k = 0; k < slots.size(); k++)
          {
            INFO("integrand " << i << " slot " << slots[k]);
            for (int l = 0; l < 2; l++)
            {
              CHECK(bits(mine[k][l]) == bits(held[i][k][l]));
              CHECK(bits(mine[k][l]) == bits(element_form[i][k][l]));
            }
          }
        }
      }
    }
  }
}

TEST_CASE("CutCellRule a rebuild from held rules equals the build",
          "[CutCell][Serial][Parallel]")
{
  // RebuildPartitionCellRules (ruling WR-R41 (2)) of new cells from the rules of held ones
  // against BuildPartitionCellRules of the new cells: every element, slot index, point and
  // weight BIT FOR BIT and the energies applied, in 2D and 3D, on the plain and the curved
  // fixture mesh, at every rank count, for (0) the slots relabelled with their order kept:
  // every element kept; (1) one line's slots changed and one piece moved; (2) the labels of
  // two slots swapped (a piece of each lies on one line: their tie goes to the smaller);
  // (3) a wanted slot no longer wanted: some kept, some built; (4) another radius: none
  // kept; (5) the slots relabelled, order kept, but one piece of slot 3 given a slot of its
  // own (one held slot paired with two); (6) a near segment keeping its first point with
  // another direction: some built (review C m6, its M3); (7) another tie tolerance: none
  // kept (its M4). The held rules are left empty.
  MPI_Comm comm = Mpi::World();
  const double R = 0.3, tol = 1e-12;
  const std::vector<int> slots = {3, 0, 7, 4};
  const auto same_rules =
      [](const cutcell::PartitionCellRules &a, const cutcell::PartitionCellRules &b)
  {
    bool same = a.elements.size() == b.elements.size();
    for (std::size_t i = 0; same && i < a.elements.size(); i++)
    {
      const auto &x = a.elements[i], &y = b.elements[i];
      same = x.element == y.element && x.order == y.order && x.near == y.near &&
             x.slots.size() == y.slots.size();
      for (std::size_t s = 0; same && s < x.slots.size(); s++)
      {
        same = x.slots[s].first == y.slots[s].first;
        for (int l = 0; same && l < 2; l++)
        {
          const auto &p = x.slots[s].second.level[l], &q = y.slots[s].second.level[l];
          same = p.GetNPoints() == q.GetNPoints();
          for (int j = 0; same && j < p.GetNPoints(); j++)
          {
            const auto &u = p.IntPoint(j), &v = q.IntPoint(j);
            same = u.x == v.x && u.y == v.y && u.z == v.z && u.weight == v.weight;
          }
        }
      }
    }
    return same;
  };
  for (const int dim : {2, 3})
  {
    for (const int nodes : {0, 2})
    {
      auto serial = FixtureMesh(dim, nodes);
      mfem::ParMesh mesh(comm, serial);
      mfem::H1_FECollection fec(2, dim);
      mfem::ParFiniteElementSpace fespace(&mesh, &fec);
      mfem::ParGridFunction phi(&fespace);
      mfem::FunctionCoefficient f([](const mfem::Vector &x)
                                  { return std::sin(x(0)) * x(1) + x(0); });
      phi.ProjectCoefficient(f);
      const auto q = cutcell::PotentialDensity(phi);
      auto segments = PartitionSegments(dim);
      segments.push_back({4, segments[0].first, segments[0].direction});  // 0 and 4 tie
      const int length = (dim == 3) ? 5 : 4;
      std::vector<std::vector<Segment>> changed(8, segments);
      std::vector<std::vector<int>> wanted(8, slots);
      std::vector<double> radius(8, R), tie(8, tol);
      for (auto &s : changed[0])
      {
        s.slot = 3 * s.slot + 11;
      }
      wanted[0] = {20, 11, 32, 23};
      for (int k = 0; k < length; k++)
      {
        changed[1][k].slot = (changed[1][k].slot + 1) % 5;
      }
      changed[1][length + 1].first[0] += 0.125;
      for (auto &s : changed[2])
      {
        s.slot = (s.slot == 0) ? 4 : (s.slot == 4) ? 0 : s.slot;
      }
      wanted[2] = {3, 4, 7, 0};
      wanted[3] = {3, 7, 4};
      radius[4] = 1.25 * R;
      for (auto &s : changed[5])
      {
        s.slot *= 10;
      }
      changed[5][3].slot = 35;  // line 0's piece 3 (slot 3) apart from the other 3s
      wanted[5] = {30, 0, 70, 40, 35};
      auto &turned = changed[6][length + 1].direction;
      turned = {-turned[1], turned[0], turned[2]};
      tie[7] = 2.0 * tol;
      for (int c = 0; c < 8; c++)
      {
        INFO("dim " << dim << " nodes " << nodes << " case " << c);
        auto held = cutcell::BuildPartitionCellRules(fespace, segments, R, tol, slots);
        const auto fresh = cutcell::BuildPartitionCellRules(fespace, changed[c], radius[c],
                                                            tie[c], wanted[c]);
        const auto again =
            cutcell::RebuildPartitionCellRules(fespace, changed[c], radius[c], tie[c],
                                               wanted[c], std::move(held), segments, slots);
        CHECK(held.elements.empty());
        CHECK(same_rules(fresh, again));
        const auto a =
            cutcell::ApplyPartitionCellRules(fresh, fespace, q, FixturePermittivity);
        const auto b =
            cutcell::ApplyPartitionCellRules(again, fespace, q, FixturePermittivity);
        REQUIRE(a.size() == wanted[c].size());
        REQUIRE(b.size() == a.size());
        for (std::size_t k = 0; k < a.size(); k++)
        {
          CHECK(a[k][0] == b[k][0]);
          CHECK(a[k][1] == b[k][1]);
        }
        long long n[5] = {again.work.elements, again.work.kept, fresh.work.kept,
                          again.work.rule_points - fresh.work.rule_points,
                          again.work.near_segments - fresh.work.near_segments};
        Mpi::GlobalSum(5, n, comm);
        CHECK(n[0] > 0);
        if (c == 0)
        {
          CHECK(n[1] == n[0]);  // every element kept
        }
        else if (c == 4 || c == 7)
        {
          CHECK(n[1] == 0);  // another radius, another tie tolerance: none
        }
        else
        {
          CHECK(n[1] < n[0]);  // some built
          CHECK((c == 2 || c == 6 ||
                 n[1] > 0));  // (2): on a curved 3D mesh every element sees both
        }
        CHECK(n[2] == 0);
        CHECK(n[3] == 0);
        CHECK(n[4] == 0);
      }
    }
  }
}

TEST_CASE("CutCellRule the nearest segment by the tree equals the scan of every segment",
          "[CutCell][Serial]")
{
  // Ruling WR-R58's B2: above 64 segments Nearest descends a tree of boxes. Its best (to
  // the bit) and foot equal the scan's (Distance over every segment; the foot the smallest
  // slot within tie_tolerance of the best, INT_MAX beyond the radius) on random segments
  // and point sites and on points inside, beside and far outside their box, on exact ties
  // (a segment again with another slot) and near ties (that copy shifted by half the
  // tolerance), in 2D and 3D, coordinates up to 1e3; a point with a NaN reads as the scan.
  std::mt19937 gen(20261209);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  std::size_t compared = 0, differing = 0, tied = 0;
  for (int trial = 0; trial < 60; trial++)
  {
    const int dim = 2 + trial % 2;
    const std::size_t N = 65 + 37 * static_cast<std::size_t>(trial % 9);
    const double scale = std::pow(10.0, trial % 4);
    const double tol = (trial % 3 == 0) ? 0.0 : 1.0e-6 * scale, R = 0.3 * scale;
    std::vector<Segment> segments;
    while (segments.size() < N)
    {
      Segment s{static_cast<int>(gen() % 5), {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
      const bool site = trial % 5 == 0 && segments.size() % 7 == 0;
      for (int d = 0; d < dim; d++)
      {
        s.first[d] = scale * u(gen);
        s.direction[d] = site ? 0.0 : 0.2 * scale * u(gen);
      }
      segments.push_back(s);
      if (segments.size() % 4 == 0)
      {
        s.slot = (s.slot + 1) % 5;
        s.first[0] += (segments.size() % 8 == 0) ? 0.5 * tol : 0.0;
        segments.push_back(s);
      }
    }
    const CellIndicator cell(segments, R, tol, 0, dim);
    for (int p = 0; p < 400; p++)
    {
      double x[3] = {0.0, 0.0, 0.0};
      const auto &on = segments[static_cast<std::size_t>(p) % segments.size()];
      for (int d = 0; d < dim; d++)
      {
        x[d] = (p % 7 == 0) ? on.first[d] + 0.5 * on.direction[d]
                            : ((p % 10 == 0) ? 5.0 : 1.2) * scale * u(gen);
      }
      x[0] = (p == 399) ? std::numeric_limits<double>::quiet_NaN() : x[0];
      double best = 0.0, scan = std::numeric_limits<double>::infinity();
      int foot = 0, scan_foot = std::numeric_limits<int>::max(), within = 0;
      cell.Nearest(x, best, foot);
      for (std::size_t k = 0; k < segments.size(); k++)
      {
        scan = std::min(scan, cell.Distance(x, k));
      }
      for (std::size_t k = 0; scan <= R && k < segments.size(); k++)
      {
        const bool near = cell.Distance(x, k) <= scan + tol;
        scan_foot = near ? std::min(scan_foot, segments[k].slot) : scan_foot;
        within += near ? 1 : 0;
      }
      const bool same =
          (best == scan || (std::isinf(best) && std::isinf(scan))) && foot == scan_foot;
      differing += same ? 0 : 1;
      tied += (within > 1) ? 1 : 0;
      compared++;
    }
  }
  CHECK(differing == 0);
  CHECK(compared == 60 * 400);
  CHECK(tied > 1000);
}

// CellIndicator::Classify may hold a copy of Distance (the compiler's choice;
// cutcellrule.cpp is compiled with contraction into fused operations on): both forms, the
// product's Classify as compiled and a copy with every call inlined
// (internal::ClassifyInlined), must give Decide's class over the minima of Distance called
// out of line, at radii r drawn at random and at the boundary double of r (the first r
// whose class is 0), where one unit in the last place of either minimum moves the class at
// more than half of the points (counted: the case sees a copy whose bits differ).
TEST_CASE("CutCellRule Classify equals Decide over Distance out of line at the boundary r",
          "[CutCell][Serial]")
{
  constexpr double inf = std::numeric_limits<double>::infinity();
  std::mt19937_64 gen(20261229);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  std::size_t compared = 0, boundaries = 0, sensitive = 0;
  for (const int dimension : {2, 3})
  {
    const auto point = [&]
    { return std::array<double, 3>{u(gen), u(gen), (dimension == 3) ? u(gen) : 0.0}; };
    std::vector<Segment> segments;
    for (int k = 0; k < 24; k++)
    {
      segments.push_back({k % 3, point(), point()});
    }
    const CellIndicator cell(segments, 0.6, 1e-9, 1, dimension);
    for (int n = 0; n < 2000; n++)
    {
      const auto c = point();
      double owned = inf, other = inf;
      for (std::size_t k = 0; k < cell.Size(); k++)
      {
        double &m = (cell.SegmentSlot(k) == cell.Slot()) ? owned : other;
        m = std::min(m, cell.Distance(c.data(), k));
      }
      for (const double r : {0.0, 0.25 * u(gen) + 0.25, 1e-3})
      {
        CHECK(cell.Classify(c.data(), r) == cell.Decide(owned, other, r));
        CHECK(cutcell::internal::ClassifyInlined(cell, c.data(), r) ==
              cell.Decide(owned, other, r));
        compared++;
      }
      // The class is c0 on [0, r_b) and 0 from r_b on (each condition is monotone in r):
      // r_b by bisection on the order of the doubles' bits.
      const int c0 = cell.Decide(owned, other, 0.0);
      if (c0 == 0)
      {
        continue;
      }
      std::uint64_t lo = 0, hi = std::bit_cast<std::uint64_t>(4.0);
      REQUIRE(cell.Decide(owned, other, 4.0) == 0);
      while (hi - lo > 1)
      {
        const std::uint64_t mid = lo + (hi - lo) / 2;
        ((cell.Decide(owned, other, std::bit_cast<double>(mid)) == c0) ? lo : hi) = mid;
      }
      const double below = std::bit_cast<double>(lo), at = std::bit_cast<double>(hi);
      CHECK(cell.Classify(c.data(), below) == c0);
      CHECK(cell.Classify(c.data(), at) == 0);
      CHECK(cutcell::internal::ClassifyInlined(cell, c.data(), below) == c0);
      CHECK(cutcell::internal::ClassifyInlined(cell, c.data(), at) == 0);
      boundaries++;
      const auto moved = [&](double o, double t)
      { return cell.Decide(o, t, below) != c0 || cell.Decide(o, t, at) != 0; };
      sensitive += (moved(std::nextafter(owned, inf), other) ||
                    moved(std::nextafter(owned, 0.0), other) ||
                    moved(owned, std::nextafter(other, inf)) ||
                    moved(owned, std::nextafter(other, 0.0)))
                       ? 1
                       : 0;
    }
  }
  CAPTURE(boundaries, sensitive);
  CHECK(compared == 2 * 2000 * 3);
  CHECK(boundaries > 500);
  CHECK(2 * sensitive > boundaries);
}

// The element balls of the cut-cell rules' build (ElementBalls, where the compiler holds a
// copy of ElementMap::Ball) against that routine called out of line, bit for bit, on
// straight and curved (orders 2 and 3, nodes moved) elements in 2D and 3D, on every
// process.
TEST_CASE("CutCellRule the build's element balls are the ball routine's bits",
          "[CutCell][Serial][Parallel]")
{
  for (const int dim : {2, 3})
  {
    for (const int order : {1, 2, 3})
    {
      mfem::Mesh serial =
          (dim == 2)
              ? mfem::Mesh::MakeCartesian2D(6, 5, mfem::Element::TRIANGLE, true, 1.3, 0.7)
              : mfem::Mesh::MakeCartesian3D(4, 3, 3, mfem::Element::TETRAHEDRON, 1.3, 0.7,
                                            0.9);
      if (order > 1)
      {
        serial.SetCurvature(order);
        serial.Transform(
            [](const mfem::Vector &p, mfem::Vector &q)
            {
              q = p;
              q(0) += 0.05 * std::sin(4.0 * p(1));
              q(1) += 0.03 * std::cos(3.0 * p(0));
            });
      }
      mfem::ParMesh mesh(Mpi::World(), serial);
      std::vector<std::array<double, 4>> built, routine;
      cutcell::internal::ElementBallsTwoWays(mesh, built, routine);
      CAPTURE(dim, order);
      REQUIRE(built.size() == static_cast<std::size_t>(mesh.GetNE()));
      REQUIRE(routine.size() == built.size());
      std::size_t differ = 0;
      for (std::size_t e = 0; e < built.size(); e++)
      {
        differ += (std::memcmp(built[e].data(), routine[e].data(), sizeof(built[e])) == 0)
                      ? 0
                      : 1;
      }
      CHECK(differ == 0);
    }
  }
}

}  // namespace palace
