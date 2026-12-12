// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P4, commit 4: REGION VALUES AS RESTRICTIONS (design note
// version 7, 6.2-6.7; C19, C32, C33; 8.4; 10.2 T14 (I8), T-BOXSEC, T-STATIONS). The known
// answers: a part's copies against the cut of the clipped polygon (2a's own path) to 1e-13;
// boxes tiling the domain (2 x 2, 3 x 3, cuts through cells and through vertices) summing
// to the whole in areas and energies to 1e-12; overlapping boxes and the crossing line
// against hand counts; a section station against a box (across, along, oblique at 5, 30 and
// 60 degrees, a face in z, box corners, a station whose point is outside the box) against
// the brute-force integral over its prism cut by the box to 1e-12 (the reviewer's
// boxcheck.py, ported), the per-face kinks alone failing; the station reader's named stop
// and check L12's loops; a station's foot cell at a straight piece, a convex and a concave
// node and a chain end, cut by a box.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <random>
#include <span>
#include <utility>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "identificationv2ownercellstesting.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellsboxes.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2ownercellssubdivision.hpp"
#include "models/identificationv2servingtotals.hpp"

namespace palace::identv2::owners
{

using namespace testing;

namespace
{

using Triangles = std::vector<std::array<Point3, 3>>;
using Density2 = double (*)(double, double);

// A rectangle's mesh conforming to its sides (commit 3's RectMesh): a grid of about h,
// every vertex jittered by up to 0.2 of a cell (a side's vertices along it only), the cells
// split by alternating diagonals.
Triangles RectMesh(double x0, double x1, double y0, double y1, double h, std::uint64_t seed)
{
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> J(-0.2, 0.2);
  const int nx = std::max(1, static_cast<int>(std::ceil((x1 - x0) / h))),
            ny = std::max(1, static_cast<int>(std::ceil((y1 - y0) / h)));
  const double dx = (x1 - x0) / nx, dy = (y1 - y0) / ny;
  std::vector<Point3> V;
  for (int j = 0; j <= ny; j++)
  {
    for (int i = 0; i <= nx; i++)
    {
      const double jx = (i == 0 || i == nx) ? 0.0 : J(rng),
                   jy = (j == 0 || j == ny) ? 0.0 : J(rng);
      V.push_back(
          {(i == nx) ? x1 : x0 + (i + jx) * dx, (j == ny) ? y1 : y0 + (j + jy) * dy, 0.0});
    }
  }
  Triangles T;
  for (int j = 0; j < ny; j++)
  {
    for (int i = 0; i < nx; i++)
    {
      const auto &a = V[j * (nx + 1) + i], &b = V[j * (nx + 1) + i + 1],
                 &c = V[(j + 1) * (nx + 1) + i + 1], &d = V[(j + 1) * (nx + 1) + i];
      ((i + j) % 2 == 0) ? (T.push_back({a, b, c}), T.push_back({a, c, d}))
                         : (T.push_back({a, b, d}), T.push_back({b, c, d}));
    }
  }
  return T;
}

// The area and the integral of f over a list of copies (their samples).
std::array<double, 2> Integrals(std::span<const CutPart> parts, const FaceFrame &f,
                                Density2 g, const PieceRules &rules)
{
  std::vector<Sample> s;
  for (const auto &p : parts)
  {
    AppendRegionSamples(p.region, p.sign, rules, s);
  }
  double A = 0.0, E = 0.0;
  for (const auto &q : s)
  {
    const Point3 X = FromFace(f, q.x);
    A += q.weight;
    E += q.weight * g(X[0], X[1]);
  }
  return {A, E};
}

double Quartic(double x, double y)
{
  return 1.0 + x + x * x * y - 0.5 * y * y * y + x * x * x * x;
}

// The sheet plane z = 0 as a face frame.
FaceFrame Sheet()
{
  return MakeFaceFrame({0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0});
}

}  // namespace

TEST_CASE("IdentificationV2 P4 4: a part split by a plane, its components exact (6.2, C27)",
          "[IdentificationV2][Serial]")
{
  const FaceFrame f = Sheet();
  const PieceRules rules = MfemRules(4);
  const std::vector<Point2> square{{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}};
  const Point2 c{0.3, -0.2}, focus{0.1, 0.2};
  const FaceLine directrix{{0.0, 1.0}, 0.5};
  int curved = 0;
  for (int k = 0; k < 24; k++)
  {
    const double th = 0.37 + k * std::numbers::pi / 12.0, off = -0.8 + 0.07 * k;
    const Point3 nu{std::cos(th), std::sin(th), 0.0};
    const BoxPlane plane{{off * nu[0], off * nu[1], 0.0}, nu, true};
    const FaceLine L = PlaneTrace(f, plane.q, plane.nu);
    // The independent path: the polygon clipped first, then 2a's cap (disk, parabola).
    const auto half = SplitPolygon(square, L);
    for (int kind = 0; kind < 2; kind++)
    {
      const CutPart part{3, 1.0, false, -1,
                         kind == 0 ? CapDisk(square, c, 0.9)
                                   : CapParabola(square, focus, directrix)};
      const auto split = SplitPart(f, part, plane);
      const auto whole = Integrals(std::span(&part, 1), f, Quartic, rules);
      const auto in = Integrals(split.inside, f, Quartic, rules),
                 out = Integrals(split.outside, f, Quartic, rules);
      CHECK(std::fabs(in[0] + out[0] - whole[0]) <= 1e-14 * whole[0]);
      CHECK(std::fabs(in[1] + out[1] - whole[1]) <= 1e-13 * std::fabs(whole[1]));
      for (int s = 0; s < 2; s++)
      {
        const auto &P = (s == 0) ? half.plus : half.minus;
        const CutPart ref{3, 1.0, false, -1,
                          P.size() < 3 ? ConvexRegion{}
                          : kind == 0  ? CapDisk(P, c, 0.9)
                                       : CapParabola(P, focus, directrix)};
        const auto r = Integrals(std::span(&ref, 1), f, Quartic, rules);
        const auto &got = (s == 0) ? in : out;
        CHECK(std::fabs(got[0] - r[0]) <= 1e-13 * whole[0]);
        CHECK(std::fabs(got[1] - r[1]) <= 1e-13 * std::fabs(whole[1]));
      }
      for (const auto &q : split.inside)
      {
        CHECK(q.owner == 3);
        curved += static_cast<int>(q.region.circular.size() + q.region.parabolic.size());
      }
    }
  }
  CHECK(curved > 24);
  // Wholly on one side: the part itself, bit for bit.
  const CutPart disk{2, -1.0, true, 5, CapDisk(square, c, 0.9)};
  const auto far = SplitPart(f, disk, {{-3.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, true});
  REQUIRE(far.inside.size() == 1);
  CHECK(far.outside.empty());
  CHECK(far.inside[0].region.chord == disk.region.chord);
  CHECK((far.inside[0].owner == 2 && far.inside[0].sign == -1.0 && far.inside[0].tie &&
         far.inside[0].tie_other == 5));
  // A face lying in a box's plane goes by the half-open rule: inside at a lower bound
  // (closed), outside at an upper bound (open).
  const std::vector<ElementPart> face{{0, {1, 1.0, false, -1, {square, {}, {}}}}};
  const std::vector<FaceFrame> frames{f};
  Box lower{true, {-5.0, -5.0, 0.0}, {5.0, 5.0, 1.0}, {}, 0.0, {0.0, 0.0, 1.0}};
  Box upper{true, {-5.0, -5.0, -1.0}, {5.0, 5.0, 0.0}, {}, 0.0, {0.0, 0.0, 1.0}};
  CHECK(ClipToBox(frames, face, lower).inside.size() == 1);
  CHECK(ClipToBox(frames, face, lower).outside.empty());
  CHECK(ClipToBox(frames, face, upper).inside.empty());
  CHECK(ClipToBox(frames, face, upper).outside.size() == 1);
}

namespace
{

// The 20 x 10 rectangle loop of R = 1 with two owners (the bottom and right sides, the top
// and left sides), its generic mesh of about 1.5 R and a random density of degree 4 in two
// channels a triangle; the whole ledger and the boxes' copies.
struct Tiling
{
  Layout L;
  Triangles T;
  std::vector<ElementCells> cells;
  std::vector<std::vector<BernsteinDensity>> rho;
  double F = 0.0;
};

Tiling MakeTiling(std::uint64_t seed)
{
  Tiling t;
  const auto chain =
      Chain({{0.0, 0.0, 0.0}, {20.0, 0.0, 0.0}, {20.0, 10.0, 0.0}, {0.0, 10.0, 0.0}}, true);
  t.L = Build({chain}, {Owner(0, {{0, 0.0, 30.0}}), Owner(1, {{0, 30.0, 0.0}})}, 1.0, 30.0);
  t.T = RectMesh(-3.0, 23.0, -3.0, 13.0, 1.5, seed);
  const SegmentGrid grid(t.L.g.segments, t.L.g.R);
  std::mt19937_64 rng(seed + 7);
  std::uniform_real_distribution<double> C(0.5, 1.5);
  for (const auto &tri : t.T)
  {
    t.cells.push_back(SubdivideElement(tri, 1, t.L.g, grid));
    t.rho.emplace_back();
    for (int ch = 0; ch < 2; ch++)
    {
      BernsteinDensity r{4, {}};
      for (int k = 0; k < 15; k++)
      {
        r.c.push_back(C(rng));
      }
      t.rho.back().push_back(std::move(r));
    }
  }
  t.F = 26.0 * 16.0;
  return t;
}

// The ledger of the whole (box -1) and of each box's copies (box b).
CellLedger Ledger(const Tiling &t, const std::vector<Box> &boxes, BoxCrossing *crossing)
{
  const PieceRules rules = MfemRules(4);
  CellLedger ledger(ScaleExponent(1e3), ScaleExponent(1e3));
  std::vector<OwnedSample> s;
  for (std::size_t e = 0; e < t.cells.size(); e++)
  {
    const auto &c = t.cells[e];
    REQUIRE(c.stop.ok);
    s.clear();
    AppendElementSamples(c, rules, s);
    for (std::size_t b = 0; b < boxes.size(); b++)
    {
      const auto copies = ClipToBox(c.frames, c.parts, boxes[b]);
      AppendPartSamples(copies.inside, static_cast<std::int32_t>(b), rules, s);
      (crossing != nullptr) ? NoteCopies(copies, crossing[b]) : void();
    }
    ledger.Add(s, c.roots, std::span(&t.rho[e], 1));
  }
  return ledger;
}

Box AxisBox(double x0, double x1, double y0, double y1, double z0 = -2.0, double z1 = 2.0)
{
  return Box{true, {x0, y0, z0}, {x1, y1, z1}, {}, 0.0, {0.0, 0.0, 1.0}};
}

// The tiling by cuts xs, ys (the outer boxes reach far).
std::vector<Box> Tiles(std::vector<double> xs, std::vector<double> ys)
{
  std::sort(xs.begin(), xs.end());
  std::sort(ys.begin(), ys.end());
  xs.insert(xs.begin(), -1e3);
  xs.push_back(1e3);
  ys.insert(ys.begin(), -1e3);
  ys.push_back(1e3);
  std::vector<Box> boxes;
  for (std::size_t i = 0; i + 1 < xs.size(); i++)
  {
    for (std::size_t j = 0; j + 1 < ys.size(); j++)
    {
      boxes.push_back(AxisBox(xs[i], xs[i + 1], ys[j], ys[j + 1]));
    }
  }
  return boxes;
}

// Every label's area and energies summed over the boxes equal the whole's (T14 I8).
void CheckTiling(const CellLedger &ledger, std::size_t n_boxes, double F)
{
  for (const auto label : ledger.Labels(-1))
  {
    for (std::int32_t ch = -1; ch < 2; ch++)
    {
      std::vector<double> parts;
      for (std::size_t b = 0; b < n_boxes; b++)
      {
        parts.push_back((ch < 0) ? ledger.Area(static_cast<std::int32_t>(b), label)
                                 : ledger.Energy(static_cast<std::int32_t>(b), label, ch));
      }
      const double whole = (ch < 0) ? ledger.Area(-1, label) : ledger.Energy(-1, label, ch);
      CHECK(std::fabs(ExactSum(parts) - whole) <= 1e-12 * 1.5 * F);
    }
  }
}

}  // namespace

TEST_CASE("IdentificationV2 P4 4: boxes tiling the domain sum to the whole (T14 I8)",
          "[IdentificationV2][Serial]")
{
  const Tiling t = MakeTiling(11);
  // 2 x 2 and 3 x 3 through cells; a 3 x 3 through mesh vertices; random cuts.
  const double vx = t.T[57][1][0], vy = t.T[91][2][1], wx = t.T[140][0][0];
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> X(-1.5, 21.5), Y(-1.5, 11.5);
  std::vector<std::vector<Box>> tilings{Tiles({10.3}, {4.7}),
                                        Tiles({6.1, 14.2}, {3.3, 7.9}),
                                        Tiles({vx, wx}, {vy, t.T[33][0][1]})};
  for (int k = 0; k < 3; k++)
  {
    std::vector<double> xs{X(rng), X(rng), X(rng)}, ys{Y(rng), Y(rng)};
    std::sort(xs.begin(), xs.end());
    std::sort(ys.begin(), ys.end());
    tilings.push_back(Tiles(xs, ys));
  }
  // Three segment cells along a direction at 30 degrees tile the plane (their ends shared,
  // half-open; the transverse bound far).
  const Point3 d{std::cos(std::numbers::pi / 6.0), std::sin(std::numbers::pi / 6.0), 0.0},
      p{8.0, 3.0, 0.0}, q{8.0 + 7.0 * d[0], 3.0 + 7.0 * d[1], 0.0};
  auto cell = [&d](const Point3 &a, const Point3 &b) { return BoxCell{a, b, d}; };
  const Point3 far0{p[0] - 1e3 * d[0], p[1] - 1e3 * d[1], 0.0},
      far1{q[0] + 1e3 * d[0], q[1] + 1e3 * d[1], 0.0};
  std::vector<Box> cells(3);
  cells[0].cells = {cell(far0, p)};
  cells[1].cells = {cell(p, q)};
  cells[2].cells = {cell(q, far1)};
  for (auto &b : cells)
  {
    b.distance = 1e3;
  }
  tilings.push_back(cells);
  for (const auto &boxes : tilings)
  {
    CheckTiling(Ledger(t, boxes, nullptr), boxes.size(), t.F);
  }
  // The whole's own partition: owned + outside = |F| (no uncertified leaf here).
  const auto whole = Ledger(t, {}, nullptr);
  std::vector<double> areas;
  for (const auto label : whole.Labels(-1))
  {
    areas.push_back(whole.Area(-1, label));
  }
  CHECK(std::fabs(ExactSum(areas) - t.F) <= 1e-12 * t.F);
}

TEST_CASE("IdentificationV2 P4 4: a face in a box's open plane: no copy of it there (6.2; "
          "P4-R40)",
          "[IdentificationV2][Serial]")
{
  // The face z = h between the boxes [h - 1, h) and [h, h + 1): its plane is the lower
  // box's OPEN upper bound and the upper box's closed lower bound (a degenerate trace, m =
  // 0). A part goes whole by the half-open rule: its chord, circular and parabolic segments
  // alike.
  const double h = 0.75;
  const std::vector<FaceFrame> frames{
      MakeFaceFrame({0.0, 0.0, h}, {1.0, 0.0, h}, {0.0, 1.0, h})};
  const PieceRules rules = MfemRules(4);
  const std::vector<Point2> square{{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}};
  const FaceLine directrix{{0.0, 1.0}, 0.5};
  const std::vector<ElementPart> parts{
      {0, {1, 1.0, false, -1, CapDisk(square, {0.3, -0.2}, 0.9)}},
      {0, {2, 1.0, false, -1, CapParabola(square, {0.1, 0.2}, directrix)}},
      {0, {3, -1.0, false, -1, CapDisk(square, {-0.4, 0.5}, 0.7)}}};
  REQUIRE(!parts[0].cut.region.circular.empty());
  REQUIRE(!parts[1].cut.region.parabolic.empty());
  REQUIRE(!parts[2].cut.region.circular.empty());
  const auto lo = ClipToBox(frames, parts, AxisBox(-5.0, 5.0, -5.0, 5.0, h - 1.0, h)),
             up = ClipToBox(frames, parts, AxisBox(-5.0, 5.0, -5.0, 5.0, h, h + 1.0));
  CHECK(lo.inside.empty());
  CHECK(up.outside.empty());
  BoxCrossing crossing[2];
  NoteCopies(lo, crossing[0]);
  NoteCopies(up, crossing[1]);
  CHECK(Straddling(crossing[0]).empty());
  CHECK(Straddling(crossing[1]).empty());
  // Each owner's copies over the two boxes sum to its whole, in area and energy.
  for (const auto &p : parts)
  {
    std::vector<CutPart> held;
    for (const auto *copies : {&lo.inside, &up.inside})
    {
      for (const auto &q : *copies)
      {
        (q.cut.owner == p.cut.owner) ? held.push_back(q.cut) : void();
      }
    }
    const auto whole = Integrals(std::span(&p.cut, 1), frames[0], Quartic, rules),
               sum = Integrals(held, frames[0], Quartic, rules);
    CHECK(std::fabs(sum[0] - whole[0]) <= 1e-12 * std::fabs(whole[0]));
    CHECK(std::fabs(sum[1] - whole[1]) <= 1e-12 * std::fabs(whole[1]));
  }
  // The rectangle loop's mesh in z = 0 (its corners' disk caps) between [-1, 0) and [0, 1):
  // the lower box holds nothing, the two boxes tile the whole, no owner straddles.
  const Tiling t = MakeTiling(11);
  std::size_t curved = 0;
  for (const auto &c : t.cells)
  {
    for (const auto &p : c.parts)
    {
      curved += p.cut.region.circular.size() + p.cut.region.parabolic.size();
    }
  }
  REQUIRE(curved > 0);
  const std::vector<Box> layers{AxisBox(-1e3, 1e3, -1e3, 1e3, -1.0, 0.0),
                                AxisBox(-1e3, 1e3, -1e3, 1e3, 0.0, 1.0)};
  BoxCrossing layer_crossing[2];
  const auto ledger = Ledger(t, layers, layer_crossing);
  CheckTiling(ledger, layers.size(), t.F);
  for (const auto label : ledger.Labels(-1))
  {
    CHECK(ledger.Area(0, label) == 0.0);
    CHECK(ledger.Energy(0, label, 0) == 0.0);
  }
  CHECK(Straddling(layer_crossing[0]).empty());
  CHECK(Straddling(layer_crossing[1]).empty());
}

TEST_CASE("IdentificationV2 P4 4: overlapping boxes and the crossing line (T14 I8, 6.5)",
          "[IdentificationV2][Serial]")
{
  const Tiling t = MakeTiling(12);
  const std::int32_t A = t.L.Index(0), B = t.L.Index(1);
  // B1 and B2 overlap on [7, 9); B3's face y = 0.25 runs along the bottom side.
  const std::vector<Box> boxes{AxisBox(5.0, 9.0, -5.0, 5.0), AxisBox(7.0, 12.0, -5.0, 5.0),
                               AxisBox(-5.0, 25.0, 0.25, 5.0)};
  std::vector<BoxCrossing> crossing(boxes.size());
  const auto ledger = Ledger(t, boxes, crossing.data());
  CHECK(std::fabs(ledger.Area(0, A) - 8.0) <= 1e-12 * 8.0);
  CHECK(std::fabs(ledger.Area(1, A) - 10.0) <= 1e-12 * 10.0);
  CHECK(ledger.Area(0, B) == 0.0);
  // B3 (y in [0.25, 5)): the bottom band's part [0, 20] x [0.25, 1] (15), the right band
  // [19, 21] x [0.25, 5) (9.5) less their overlap (0.75), less the left inner corner's part
  // nearer the left side, {x < y} (0.46875): A 23.28125; the left band (9.5) less its part
  // nearer the bottom side, {y < x} (0.28125): B 9.21875 (the outer corners lie below y =
  // 0).
  CHECK(std::fabs(ledger.Area(2, A) - 23.28125) <= 1e-12 * 23.28125);
  CHECK(std::fabs(ledger.Area(2, B) - 9.21875) <= 1e-12 * 9.21875);
  CHECK(Straddling(crossing[0]) == std::vector<std::int32_t>{A});
  CHECK(Straddling(crossing[1]) == std::vector<std::int32_t>{A});
  CHECK(Straddling(crossing[2]) ==
        std::vector<std::int32_t>{std::min(A, B), std::max(A, B)});
  // Gamma within R of a box face, by hand: B1's faces x = 5, 9 cross the bottom side (2 R
  // each); B3's face y = 0.25 runs along the bottom side (all of it) and both faces y =
  // 0.25 and y = 5 cross the vertical sides: (0, 1.25) and (4, 6) on each.
  const auto g1 = GammaNearBoxFaces(t.L.g, boxes[0]),
             g3 = GammaNearBoxFaces(t.L.g, boxes[2]);
  CHECK(std::fabs(g1[A] - 4.0) <= 1e-12);
  CHECK(g1[B] == 0.0);
  CHECK(std::fabs(g3[A] - 23.25) <= 1e-12);
  CHECK(std::fabs(g3[B] - 3.25) <= 1e-12);
  // The Euclidean distance to the face rectangles (P4-R40): B4 = [20.6, 30) x [10.5, 30)
  // beside the corner (20, 10): the right side (A) within R of its faces x = 20.6 and y =
  // 10.5 where 0.36 + (10.5 - y)^2 < 1, y > 9.7 (0.3); the top side (B) where (20.6 - x)^2
  // + 0.25 < 1 (sqrt(0.75) - 0.6). A slab bounded by the other planes moved out by R gave
  // 0.5 and 0.4.
  const auto g4 = GammaNearBoxFaces(t.L.g, AxisBox(20.6, 30.0, 10.5, 30.0));
  CHECK(std::fabs(g4[A] - 0.3) <= 1e-12);
  CHECK(std::fabs(g4[B] - (std::sqrt(0.75) - 0.6)) <= 1e-12);
  // Two cells along y meeting at y = 5 (x in [-2.5, 3.5], no axis box): the left side (B)
  // within R of the start face y = 2 and the end face y = 8 (2 each); the joint y = 5 is no
  // face (counted, it gave 6).
  Box band;
  band.cells = {BoxCell{{0.5, 2.0, 0.0}, {0.5, 5.0, 0.0}, {0.0, 1.0, 0.0}},
                BoxCell{{0.5, 5.0, 0.0}, {0.5, 8.0, 0.0}, {0.0, 1.0, 0.0}}};
  band.distance = 3.0;
  const auto g5 = GammaNearBoxFaces(t.L.g, band);
  CHECK(g5[A] == 0.0);
  CHECK(std::fabs(g5[B] - 4.0) <= 1e-12);
}

namespace
{

// T-BOXSEC's station and density (review-battery-4/boxcheck.py): the edge at 0.37 rad, w =
// 0.25, D = [-1, 1] x [0, 0.4], the density (1 + 0.3 x - 0.7 x^2 + 0.11 x^5) e^(-1.3 x) (1
// + z + 0.5 z^3) per volume, constant along s.
double Ex(double x)
{
  return (1.0 + 0.3 * x - 0.7 * x * x + 0.11 * std::pow(x, 5)) * std::exp(-1.3 * x);
}

double Zf(double z)
{
  return 1.0 + z + 0.5 * z * z * z;
}

template <typename G>
double GL(double a, double b, const G &g)
{
  double r = 0.0;
  for (const auto &[x, w] : Gauss(40))
  {
    r += w * g(a + x * (b - a));
  }
  return (b > a) ? r * (b - a) : 0.0;
}

SectionStation BoxsecStation()
{
  const double phi = 0.37;
  return {{3.1, -2.2, 0.0},
          {std::cos(phi), std::sin(phi), 0.0},
          {-std::sin(phi), std::cos(phi), 0.0},
          {0.0, 0.0, 1.0},
          0.25,
          -1.0,
          1.0,
          0.0,
          0.4};
}

// A vertical wall at edge-to-wall angle ang (degrees; 0 along, 90 across) through p + off_s
// t
// + off_x n: its normal e and c, the inside {e . X <= c}.
struct Wall
{
  Point3 e{};
  double c = 0.0;
};

Wall WallAt(const SectionStation &st, double ang, double off_s, double off_x)
{
  const double r = ang * std::numbers::pi / 180.0;
  const Point3 d{std::cos(r) * st.t[0] + std::sin(r) * st.n[0],
                 std::cos(r) * st.t[1] + std::sin(r) * st.n[1], 0.0};
  const Point3 e{-d[1], d[0], 0.0};
  const Point3 q{st.p[0] + off_s * st.t[0] + off_x * st.n[0],
                 st.p[1] + off_s * st.t[1] + off_x * st.n[1], 0.0};
  return {e, e[0] * q[0] + e[1] * q[1]};
}

// The box of one or two perpendicular walls (one segment cell in its canonical orientation:
// wall 1 its start or its end plane, wall 2 a transverse bound, the others 1e3 away) and a
// height range (an axis box far in plan).
Box WallBox(const std::vector<Wall> &walls, double zb0, double zb1)
{
  Box b;
  b.axis_box = true;
  b.lo = {-1e4, -1e4, zb0};
  b.hi = {1e4, 1e4, zb1};
  if (walls.empty())
  {
    return b;
  }
  const Wall &w1 = walls[0];
  // The corner Q on both walls (or on wall 1 alone), the cell shifted so that wall 2 is the
  // transverse bound at +-distance.
  Point3 Q{w1.c * w1.e[0], w1.c * w1.e[1], 0.0};
  const double d = 1e3;
  if (walls.size() == 2)
  {
    const Wall &w2 = walls[1];
    const double s = w2.c - (w2.e[0] * Q[0] + w2.e[1] * Q[1]);
    Q = {Q[0] + s * w2.e[0] - d * w2.e[0], Q[1] + s * w2.e[1] - d * w2.e[1], 0.0};
  }
  const Point3 u{-w1.e[0], -w1.e[1], 0.0};
  const bool positive = u[0] > 0.0 || (u[0] == 0.0 && u[1] > 0.0);
  const Point3 dir = positive ? u : w1.e,
               far{Q[0] + 1e3 * dir[0], Q[1] + 1e3 * dir[1], 0.0},
               back{Q[0] - 1e3 * dir[0], Q[1] - 1e3 * dir[1], 0.0};
  b.cells = {positive ? BoxCell{Q, far, dir} : BoxCell{back, Q, dir}};
  b.distance = d;
  return b;
}

// The brute-force integral over the prism cut by the walls and the height range: the plan
// rectangle {(s, x)} clipped by each wall, fanned, a 40 x 40 collapsed-square rule a
// triangle.
double Brute(const SectionStation &st, const std::vector<Wall> &walls, double zb0,
             double zb1)
{
  std::vector<Point2> P{
      {-0.5 * st.w, st.a}, {0.5 * st.w, st.a}, {0.5 * st.w, st.b}, {-0.5 * st.w, st.b}};
  for (const auto &w : walls)
  {
    const double et = w.e[0] * st.t[0] + w.e[1] * st.t[1],
                 en = w.e[0] * st.n[0] + w.e[1] * st.n[1],
                 rhs = w.c - (w.e[0] * st.p[0] + w.e[1] * st.p[1]);
    // Inside: et s + en x <= rhs, i.e. the trace value rhs - et s - en x >= 0.
    const auto half = SplitPolygon(P, FaceLine{{-et, -en}, rhs});
    P = half.plus;
    if (P.size() < 3)
    {
      return 0.0;
    }
  }
  double tot = 0.0;
  const auto g = Gauss(40);
  for (std::size_t k = 1; k + 1 < P.size(); k++)
  {
    const Point2 &A = P[0], &B = P[k], &C = P[k + 1];
    const double jac =
        std::fabs((B[0] - A[0]) * (C[1] - B[1]) - (B[1] - A[1]) * (C[0] - B[0]));
    for (const auto &[u, wu] : g)
    {
      for (const auto &[v, wv] : g)
      {
        const double x = A[1] + u * (B[1] - A[1]) + u * v * (C[1] - B[1]);
        tot += wu * wv * jac * u * Ex(x);
      }
    }
  }
  return tot * GL(std::max(st.z0, zb0), std::min(st.z1, zb1), Zf);
}

// The note's way: the part's pieces and their moments E0 = w int e, E1 = w int x e over D_j
// cap B's height.
double NoteWay(const SectionStation &st, const SectionBoxPart &part)
{
  std::vector<double> E0, E1;
  const double Z = GL(part.zc0, part.zc1, Zf);
  for (const auto &q : part.pieces)
  {
    E0.push_back(st.w * GL(q.x0, q.x1, Ex) * Z);
    E1.push_back(st.w * GL(q.x0, q.x1, [](double x) { return x * Ex(x); }) * Z);
  }
  return StationBoxValue(part, E0, E1);
}

}  // namespace

TEST_CASE(
    "IdentificationV2 P4 4: a section station against a box (T-BOXSEC; 6.7, C32, C33)",
    "[IdentificationV2][Serial]")
{
  const SectionStation st = BoxsecStation();
  const double delta = FilterTolerance(1e4, 1.0), BIG = 1e3;
  const double whole = st.w * GL(st.a, st.b, Ex) * GL(st.z0, st.z1, Zf);
  struct Case
  {
    std::vector<Wall> walls;
    double zb0, zb1;
    FaceClass expect;
  };
  std::vector<Case> cases;
  for (const auto &[ang, cl] :
       std::vector<std::pair<double, FaceClass>>{{90.0, FaceClass::kAcross},
                                                 {0.0, FaceClass::kAlong},
                                                 {5.0, FaceClass::kOblique},
                                                 {30.0, FaceClass::kOblique},
                                                 {60.0, FaceClass::kOblique},
                                                 {89.9999999, FaceClass::kAcross},
                                                 {1e-7, FaceClass::kAlong}})
  {
    cases.push_back({{WallAt(st, ang, 0.03, 0.21)}, -BIG, BIG, cl});
  }
  // The route's stations: the point outside the box, part of the cell inside.
  cases.push_back({{WallAt(st, 90.0, 1e-12, 0.0)}, -BIG, BIG, FaceClass::kAcross});
  cases.push_back({{WallAt(st, 30.0, 0.0, -1e-9)}, -BIG, BIG, FaceClass::kOblique});
  // A face in z; box corners (ACROSS + ALONG + z; OBLIQUE 30 + OBLIQUE 120); ALONG at the
  // edge itself; a wall missing the cell; a face 1e-6 rad off across.
  cases.push_back({{}, -1.0, 0.15, FaceClass::kAlong});
  cases.push_back({{WallAt(st, 90.0, 0.05, 0.0), WallAt(st, 0.0, 0.0, 0.4)},
                   -1.0,
                   0.3,
                   FaceClass::kAlong});
  cases.push_back({{WallAt(st, 30.0, 0.0, 0.1), WallAt(st, 120.0, 0.02, 0.0)},
                   -BIG,
                   BIG,
                   FaceClass::kOblique});
  cases.push_back({{WallAt(st, 0.0, 0.0, 0.0)}, -BIG, BIG, FaceClass::kAlong});
  cases.push_back({{WallAt(st, 10.0, 0.0, 5.0)}, -BIG, BIG, FaceClass::kAcross});
  cases.push_back({{WallAt(st, 90.0 - 180.0e-6 / std::numbers::pi, 0.03, 0.21)},
                   -BIG,
                   BIG,
                   FaceClass::kOblique});
  double worst = 0.0;
  for (const auto &c : cases)
  {
    const Box box = WallBox(c.walls, c.zb0, c.zb1);
    const auto part = StationBoxPart(st, box, delta);
    REQUIRE(!part.off_axes);
    CHECK(part.station_class == c.expect);
    const double brute = Brute(st, c.walls, c.zb0, c.zb1), note = NoteWay(st, part);
    CHECK(std::fabs(note - brute) <= 1e-12 * whole);
    worst = std::max(worst, std::fabs(note - brute) / whole);
    // An undeclared box: an ACROSS station is served by the share: exact where the trace is
    // normal to the edge, within delta / w of the whole at C32's class line (the trace
    // moves at most delta along the edge across the cut: C3's scale; NOTES W33).
    if (part.station_class == FaceClass::kAcross)
    {
      CHECK(std::fabs(StationShare(part, st) * whole - brute) <=
            (1e-12 + delta / st.w) * whole);
    }
  }
  CHECK(worst <= 1e-12);
  // The route's ACROSS station: its point outside B, half its interval inside: the share is
  // one half, where a rule at the station point gave nothing.
  const Wall w = WallAt(st, 90.0, 1e-12, 0.0);
  CHECK(w.e[0] * st.p[0] + w.e[1] * st.p[1] > w.c);
  const auto across = StationBoxPart(st, WallBox({w}, -BIG, BIG), delta);
  CHECK(std::fabs(StationShare(across, st) - 0.5) <= 1e-10);
  // THE BOX CORNER OVER A CELL: the two traces cross inside it; merged at that kink (the
  // per-face kinks alone), l_B's fit errs.
  const std::vector<Wall> corner{WallAt(st, 30.0, 0.0, 0.1), WallAt(st, 120.0, 0.02, 0.0)};
  const auto part = StationBoxPart(st, WallBox(corner, -BIG, BIG), delta);
  const double brute = Brute(st, corner, -BIG, BIG);
  // The traces' crossing x_c: s_1(x) = s_2(x), s_k = (rhs_k - en_k x) / et_k.
  std::array<double, 2> A{}, B{};
  for (int k = 0; k < 2; k++)
  {
    const auto &e = corner[k].e;
    const double et = e[0] * st.t[0] + e[1] * st.t[1], en = e[0] * st.n[0] + e[1] * st.n[1];
    A[k] = (corner[k].c - (e[0] * st.p[0] + e[1] * st.p[1])) / et;
    B[k] = -en / et;
  }
  const double xc = (A[1] - A[0]) / (B[0] - B[1]);
  CHECK((xc > st.a && xc < st.b));
  double merged_worst = 0.0;
  for (std::size_t j = 0; j + 1 < part.pieces.size(); j++)
  {
    if (std::fabs(part.pieces[j].x1 - xc) > 1e-12)
    {
      continue;
    }
    auto merged = part;
    const auto &p0 = part.pieces[j], &p1 = part.pieces[j + 1];
    const double x0 = p0.x0, x1 = p1.x1, xa = x0 + 0.25 * (x1 - x0),
                 xb = x0 + 0.75 * (x1 - x0);
    auto lB = [&](double x)
    {
      const auto &q = (x < p0.x1) ? p0 : p1;
      return q.alpha + q.beta * x;
    };
    const double beta = (lB(xb) - lB(xa)) / (xb - xa);
    merged.pieces.erase(merged.pieces.begin() + j, merged.pieces.begin() + j + 2);
    merged.pieces.insert(merged.pieces.begin() + j, {x0, x1, lB(xa) - beta * xa, beta});
    merged_worst = std::max(merged_worst, std::fabs(NoteWay(st, merged) - brute) / whole);
  }
  CHECK(part.pieces.size() >= 3);
  CHECK(merged_worst > 1e-6);
}

namespace
{

// Planted StationList rows (6.7 (0)), one vector a column.
struct Rows
{
  std::vector<std::uint8_t> kind;
  std::vector<std::int32_t> stretch, claim, chain;
  std::vector<double> lo, hi;
  void Add(std::uint8_t k, std::int32_t st, std::int32_t cl, std::int32_t ch, double a,
           double b)
  {
    kind.push_back(k);
    stretch.push_back(st);
    claim.push_back(cl);
    chain.push_back(ch);
    lo.push_back(a);
    hi.push_back(b);
  }
  StationListColumns Columns() const { return {kind, stretch, claim, chain, lo, hi}; }
};

OwnerRecord Home(std::int64_t id, Span span, std::vector<std::int32_t> prov,
                 bool whole = false)
{
  OwnerRecord o;
  o.spans = {span};
  o.owner_id = id;
  o.prov = std::move(prov);
  o.whole_loop = whole;
  return o;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 P4 4: the station reader and STATION-CELL-SPAN (T-STATIONS; C19)",
    "[IdentificationV2][Serial]")
{
  const std::vector<Point3> sq{
      {0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}, {0.0, 4.0, 0.0}};
  const std::vector<KeptChain> chains{Chain({{0.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}, false),
                                      Chain(sq, true), Chain(sq, true)};
  std::vector<OwnerRecord> owners{
      Home(0, {0, 0.0, 10.0}, {10, 11}), Home(1, {1, 0.0, 0.0}, {20}, true),
      Home(2, {2, 14.0, 6.0}, {30}), Home(3, {2, 6.0, 14.0}, {31})};
  owners[3].tier = Tier::kWindow;
  Rows r;
  r.Add(0, 100, 10, 0, 0.0, 2.5);
  r.Add(0, 100, 10, 0, 2.5, 5.0);
  r.Add(0, 100, 11, 0, 5.0, 10.0);
  r.Add(1, 999, 31, 2, 7.0, 7.0);  // a 3D claim's row: not read
  r.Add(0, 200, 20, 1, 4.0, 9.0);  // a whole loop's rows, not in order
  r.Add(0, 200, 20, 1, 0.0, 4.0);
  r.Add(0, 200, 20, 1, 9.0, 16.0);
  r.Add(0, 300, 30, 2, -2.0, 0.0);  // a stretch across the loop's start
  r.Add(0, 300, 30, 2, 0.0, 3.0);
  r.Add(0, 300, 30, 2, 3.0, 6.0);
  const auto ok = ReadStations(r.Columns(), owners, chains, 1e3);
  REQUIRE(ok.stop.ok);
  CHECK(ok.owner == std::vector<std::int32_t>{0, 0, 0, -1, 1, 1, 1, 2, 2, 2});
  // Each plant stops by name.
  auto stops = [&chains](const Rows &bad, const std::vector<OwnerRecord> &o)
  {
    const auto res = ReadStations(bad.Columns(), o, chains, 1e3);
    return !res.stop.ok && res.stop.stop == kStopStationCellSpan;
  };
  Rows gap = r, overlap = r, zero = r, outside = r, stretch = r, claim = r, loop = r;
  gap.lo[1] = std::nextafter(2.5, 3.0);
  overlap.lo[1] = std::nextafter(2.5, 2.0);
  zero.hi[0] = 0.0;
  outside.claim[1] = 31;  // a window's claim: in no section owner's span
  stretch.stretch[2] = 200;
  claim.claim[8] = 20;
  loop.hi[6] = 15.5;
  for (const auto *bad : {&gap, &overlap, &zero, &outside, &stretch, &claim, &loop})
  {
    CHECK(stops(*bad, owners));
  }
  auto two = owners;
  two[2].prov.push_back(11);
  CHECK(stops(r, two));
  // A foot just after the loop's start finds the wrapping stretch's cell; one before the
  // start (s = 15, read modulo L_c) its first cell.
  const StationCellColumns cells{r.chain, r.lo, r.hi};
  const std::vector<std::int64_t> own2{7, 8, 9};
  Foot f;
  f.chain = 2;
  f.s = 0.5;
  CHECK(FootCell(f, chains[2], cells, own2, SubStretchColumns{}, {}) == 8);
  f.s = 15.0;
  CHECK(FootCell(f, chains[2], cells, own2, SubStretchColumns{}, {}) == 7);
}

namespace
{

// The foot cells of an L chain's one section owner (two pieces of 5, R = 1), its four
// stations of 2.5 (two sub-stretches, the corner node 1 their shared KEPT-NODE event), on a
// generic mesh: per label (a station's position, or kPartWedge) the area of the whole and
// of the copies inside box B.
std::array<std::map<std::int32_t, double>, 2> FootCellAreas(const std::vector<Point3> &pts,
                                                            const Box &B)
{
  const std::vector<KeptChain> chains{Chain(pts, false)};
  const std::vector<OwnerRecord> owners{Home(0, {0, 0.0, 10.0}, {7})};
  const std::vector<std::int32_t> chain(4, 0), ev0{-1, 1}, ev1{1, -1}, nc{2, 2};
  const std::vector<double> lo{0.0, 2.5, 5.0, 7.5}, hi{2.5, 5.0, 7.5, 10.0};
  const std::vector<std::int64_t> st0{0, 2}, own{0, 1, 2, 3}, subs_own{0, 1};
  const StationCellColumns stations{chain, lo, hi};
  const SubStretchColumns subs{{chain.data(), 2}, ev0, ev1, nc, st0};
  const auto sg = StationOwnerGeometry(owners, chains, 0, stations, own, 1.0,
                                       FilterTolerance(10.0, 1.0));
  REQUIRE(sg.stop.ok);
  const SegmentGrid grid(sg.g.segments, sg.g.R);
  const PieceRules rules = MfemRules(2);
  std::array<std::map<std::int32_t, double>, 2> area;
  std::vector<OwnedSample> s;
  for (const auto &tri : RectMesh(-7.0, 2.0, -2.0, 7.0, 0.7, 3))
  {
    const auto cells = SubdivideElement(tri, 1, sg.g, grid);
    REQUIRE(cells.stop.ok);
    const auto parts =
        FootCellParts(cells, sg, owners[0], chains[0], stations, own, subs, subs_own);
    s.clear();
    AppendPartSamples(parts, -1, rules, s);
    AppendPartSamples(ClipToBox(cells.frames, parts, B).inside, 0, rules, s);
    for (const auto &q : s)
    {
      area[q.box + 1][q.owner] += q.weight;
    }
  }
  return area;
}

}  // namespace

TEST_CASE("IdentificationV2 P4 4: a station's foot cell cut by a box (6.7 (1), (4); m7)",
          "[IdentificationV2][Serial]")
{
  const double pi = std::numbers::pi;
  const Box B = AxisBox(-0.6, 0.6, -0.7, 0.8, -1.0, 1.0);
  auto near = [](double a, double b)
  { return std::fabs(a - b) <= 1e-12 * std::max(1.0, b); };
  // Convex corner (metal x < 0 < y): the outer quarter disk is the corner's WEDGE; the
  // inner square is split by the bisector; the chain ends' half disks are WEDGE.
  const auto convex =
      FootCellAreas({{-5.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 5.0, 0.0}}, B);
  CHECK(near(convex[0].at(0), 5.0));
  CHECK(near(convex[0].at(1), 4.5));
  CHECK(near(convex[0].at(2), 4.5));
  CHECK(near(convex[0].at(3), 5.0));
  CHECK(near(convex[0].at(kPartWedge), 1.25 * pi));
  CHECK(near(convex[1].at(1), 0.60));
  CHECK(near(convex[1].at(2), 0.78));
  CHECK(near(convex[1].at(kPartWedge), 0.42));
  CHECK(convex[1].count(0) == 0);
  // Concave corner (the chain reversed: its metal on the other side): the corner's region
  // of foot v lies in the metal and goes to the cell STARTING at v, by its integer.
  const auto concave =
      FootCellAreas({{0.0, 5.0, 0.0}, {0.0, 0.0, 0.0}, {-5.0, 0.0, 0.0}}, B);
  CHECK(near(concave[0].at(1), 4.5));
  CHECK(near(concave[0].at(2), 4.5 + 0.25 * pi));
  CHECK(near(concave[0].at(kPartWedge), pi));
  CHECK(near(concave[1].at(1), 0.78));
  CHECK(near(concave[1].at(2), 1.02));
  CHECK(concave[1].count(kPartWedge) == 0);
}

TEST_CASE("IdentificationV2 P4 4: the span assertion by its integers on check L12's loops "
          "(T-STATIONS; P4-R28)",
          "[IdentificationV2][Serial]")
{
  std::mt19937_64 rng(4242);
  std::uniform_real_distribution<double> U(0.0, 1.0);
  auto uni = [&](double a, double b) { return a + (b - a) * U(rng); };
  KeptChain loop;
  loop.closed = true;
  // PART A: a stretch across the start [t0, t1] (t0 < 0), the rest of the loop another
  // home.
  int a_false = 0;
  for (int i = 0; i < 200000; i++)
  {
    loop.length = uni(20.0, 6000.0);
    const double L = loop.length, t0 = -uni(1e-3, 0.5) * L, t1 = uni(0.05, 0.4) * L;
    const double m = 0.5 * (t0 + t1), xi0 = t0 + L;
    const std::vector<OwnerRecord> o{Home(7, {0, xi0, t1}, {0, 1}),
                                     Home(3, {0, t1, xi0}, {10})};
    Rows r;
    r.Add(0, 0, 0, 0, t0, m);
    r.Add(0, 0, 1, 0, m, t1);
    r.Add(0, 1, 10, 0, t1, xi0);
    a_false += !ReadStations(r.Columns(), o, std::span(&loop, 1), 1e3).stop.ok;
  }
  CHECK(a_false == 0);
  // PART B: loops of 3-30 pieces, 1-5 boundaries (at kept nodes or inside pieces), each
  // stretch's sub-stretches split at kept nodes, 1-4 cells a sub-stretch; a stretch across
  // the start stored from s < 0; one boundary: a whole loop by its flag.
  int loops = 0, whole = 0, across = 0, b_false = 0, planted = 0, stopped = 0;
  std::int64_t stations = 0;
  for (int it = 0; it < 3000; it++)
  {
    const int N = 3 + static_cast<int>(U(rng) * 28);
    std::vector<double> node{0.0};
    for (int k = 1; k < N; k++)
    {
      node.push_back(node.back() + ((U(rng) < 0.5) ? uni(0.01, 0.2) : uni(0.2, 40.0)));
    }
    loop.length = node.back() + uni(0.2, 40.0);
    const double L = loop.length;
    std::vector<double> pos;
    for (int K = 1 + static_cast<int>(U(rng) * 5), j = 0; j < K; j++)
    {
      const int k = static_cast<int>(U(rng) * N);
      const double next = (k + 1 < N) ? node[k + 1] : L;
      pos.push_back((U(rng) < 0.4) ? node[k] : node[k] + uni(0.1, 0.9) * (next - node[k]));
    }
    std::sort(pos.begin(), pos.end());
    pos.erase(std::unique(pos.begin(), pos.end()), pos.end());
    const auto n_st = static_cast<std::int32_t>(pos.size());
    loops++;
    whole += (n_st == 1);
    std::vector<OwnerRecord> o(n_st);
    Rows r;
    for (std::int32_t j = 0; j < n_st; j++)
    {
      const double a = pos[j], e = (j + 1 < n_st) ? pos[j + 1] : pos[0] + L;
      const double sh = (e > L) ? -L : 0.0;
      across += (sh != 0.0);
      // The stretch's events: its ends and the kept nodes inside it, then its cells.
      std::vector<double> ev{a + sh};
      for (int k = 0; k < N; k++)
      {
        for (const double sk : {node[k], node[k] + L, node[k] - L})
        {
          (sk > a && sk < e) ? ev.push_back(sk + sh) : void();
        }
      }
      ev.push_back(e + sh);
      std::sort(ev.begin(), ev.end());
      std::vector<double> b{ev[0]};
      for (std::size_t k = 0; k + 1 < ev.size(); k++)
      {
        const int nc = 1 + static_cast<int>(U(rng) * 4);
        for (int i = 1; i < nc; i++)
        {
          b.push_back(ev[k] + (ev[k + 1] - ev[k]) * i / nc);
        }
        b.push_back(ev[k + 1]);
      }
      for (std::size_t k = 0; k + 1 < b.size(); k++)
      {
        r.Add(0, j, 10 * j + static_cast<std::int32_t>(r.lo.size() % 3), 0, b[k], b[k + 1]);
      }
      // P5's order differs from the stretch ids.
      o[n_st - 1 - j] =
          Home(100 + j, {0, (n_st == 1) ? 0.0 : a, (n_st == 1) ? 0.0 : e - L * (e > L)},
               {10 * j, 10 * j + 1, 10 * j + 2}, n_st == 1);
    }
    stations += static_cast<std::int64_t>(r.lo.size());
    b_false += !ReadStations(r.Columns(), o, std::span(&loop, 1), 1e3).stop.ok;
    const auto p = static_cast<std::size_t>(it) % r.lo.size();
    if (n_st >= 2)
    {
      Rows bad = r;
      bad.stretch[p] = (r.stretch[p] + 1) % n_st;
      planted++;
      stopped += !ReadStations(bad.Columns(), o, std::span(&loop, 1), 1e3).stop.ok;
    }
    Rows bad = r;
    bad.claim[p] = (n_st >= 2) ? 10 * ((r.stretch[p] + 1) % n_st) : 99;
    planted++;
    stopped += !ReadStations(bad.Columns(), o, std::span(&loop, 1), 1e3).stop.ok;
  }
  CHECK(loops == 3000);
  CHECK(b_false == 0);
  CHECK(planted == stopped);
  CHECK(whole > 100);
  CHECK(across > 1000);
  CHECK(stations > 50000);
}

TEST_CASE("IdentificationV2 P4 4: a box's labels are its own range of the ledger's ordered "
          "keys",
          "[identificationv2][identificationv2ownercells][Serial]")
{
  // Labels(box) reads the box's range of the map alone: the labels a walk of every key
  // gives (Rows: the keys in order), for boxes below, between, at and above the keys'
  // boxes, with negative boxes and labels, a label under several channels, and a TIE
  // (never a label of Labels).
  CellLedger ledger(ScaleExponent(1.0), ScaleExponent(4.0));
  std::mt19937 gen(20261212);
  std::uniform_int_distribution<int> box(-1, 5), label(-7, 40), channel(-1, 2);
  for (int k = 0; k < 4000; k++)
  {
    const int b = box(gen);
    if (b != 2)  // a box between the others holds no key
    {
      ledger.AddTerm(b, label(gen), channel(gen), 0.125 * (k % 8));
    }
  }
  ledger.AddTerm(std::numeric_limits<std::int32_t>::max(), -3, 0, 1.0);
  ledger.AddTerm(std::numeric_limits<std::int32_t>::min(),
                 std::numeric_limits<std::int32_t>::min(), -1, 1.0);
  const auto rows = ledger.Rows();
  for (const std::int32_t b : {std::numeric_limits<std::int32_t>::min(), -2, -1, 0, 1, 2, 3,
                               4, 5, 6, std::numeric_limits<std::int32_t>::max()})
  {
    std::vector<std::int32_t> walked;
    for (const auto &r : rows)
    {
      if (r[0] == 0 && r[1] == b && (walked.empty() || walked.back() != r[2]))
      {
        walked.push_back(static_cast<std::int32_t>(r[2]));
      }
    }
    CHECK(ledger.Labels(b) == walked);
    CHECK((b == 2 || b == -2 || b == 6) == walked.empty());
  }
  CHECK(ledger.Labels(0).size() > 40);
  // BoxSums (N1b): a box's keys in increasing order with the values Area and Energy
  // return; LedgerBoxView answers Area, Energy and Labels as the ledger does, bit for bit,
  // with the labels asked in increasing order (its finger), in decreasing order and
  // shuffled (its search), for absent labels, channels and boxes (0.0).
  const std::vector<std::int32_t> all_boxes = {
      std::numeric_limits<std::int32_t>::min(), -2, -1, 0, 1, 2, 3, 4, 5, 6,
      std::numeric_limits<std::int32_t>::max()};
  for (const std::int32_t b : all_boxes)
  {
    const auto sums = ledger.BoxSums(b);
    std::size_t wrong = 0;
    for (std::size_t i = 0; i < sums.size(); i++)
    {
      const double want = (sums[i].channel < 0)
                              ? ledger.Area(b, sums[i].label)
                              : ledger.Energy(b, sums[i].label, sums[i].channel);
      wrong += (std::bit_cast<std::uint64_t>(want) !=
                std::bit_cast<std::uint64_t>(sums[i].value))
                   ? 1
                   : 0;
      wrong += (i > 0 && !(std::pair(sums[i - 1].label, sums[i - 1].channel) <
                           std::pair(sums[i].label, sums[i].channel)))
                   ? 1
                   : 0;
    }
    CHECK(wrong == 0);
    CHECK(sums.empty() == ledger.Labels(b).empty());
  }
  std::vector<std::int32_t> asked;
  for (std::int32_t l = -9; l <= 42; l++)
  {
    asked.push_back(l);
  }
  asked.push_back(std::numeric_limits<std::int32_t>::min());
  for (const int order : {0, 1, 2})
  {
    INFO("the labels' order " << order);
    const LedgerBoxView view(ledger);
    if (order == 1)
    {
      std::reverse(asked.begin(), asked.end());
    }
    if (order == 2)
    {
      std::shuffle(asked.begin(), asked.end(), gen);
    }
    std::size_t differ = 0, present = 0;
    for (const std::int32_t l : asked)
    {
      for (const std::int32_t b : all_boxes)
      {
        for (const std::int32_t c : {-1, 0, 2, 1, 3})
        {
          const double want = (c < 0) ? ledger.Area(b, l) : ledger.Energy(b, l, c);
          const double got = (c < 0) ? view.Area(b, l) : view.Energy(b, l, c);
          differ +=
              (std::bit_cast<std::uint64_t>(want) != std::bit_cast<std::uint64_t>(got)) ? 1
                                                                                        : 0;
          present += (want != 0.0) ? 1 : 0;
        }
      }
    }
    CHECK(differ == 0);
    CHECK(present > 100);
    for (const std::int32_t b : all_boxes)
    {
      CHECK(view.Labels(b) == ledger.Labels(b));
    }
  }
}

}  // namespace palace::identv2::owners
