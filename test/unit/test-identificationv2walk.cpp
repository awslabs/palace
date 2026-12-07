// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE RULED PROJECTION FORM (package P7, commit p7-4b; design note 19.4, 19.8, 19.9;
// rulings P7-R11, P7-R12): the 7-point rule a stored triangle, the exact test of a rule
// point's cell (the lattice, the orientation, the perturbation: exactly one cell a point,
// the + side of the stored normal), the contraction canary; then the walk through a device
// mesh (T-QUAD (q1)-(q5), T-RANK (c) and the mirror at a Natural truncation plane).

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <sys/resource.h>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2walk.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

// The integral of l0^a l1^b l2^c over a triangle over its area: 2 a! b! c! / (a + b + c +
// 2)!.
double MonomialMean(int a, int b, int c)
{
  const auto F = [](int n) { return std::tgamma(n + 1.0); };
  return 2.0 * F(a) * F(b) * F(c) / F(a + b + c + 2);
}

// A uniform double in [lo, hi) from the engine's top 53 bits (no std:: distribution: this
// unit is compiled with contraction off, its inline bodies must not be another unit's).
double Uniform(std::mt19937_64 &rng, double lo, double hi)
{
  return lo + (hi - lo) * std::ldexp(static_cast<double>(rng() >> 11), -53);
}

double RuleMean(int a, int b, int c)
{
  double s = 0.0;
  for (const auto &p : TriangleRule())
  {
    const auto &l = p.barycentric;
    s += p.weight * std::pow(l[0], a) * std::pow(l[1], b) * std::pow(l[2], c);
  }
  return s;
}

}  // namespace

TEST_CASE("IdentificationV2 walk: the 7-point rule a stored triangle (P7-R11)",
          "[identificationv2][Serial]")
{
  // The Maxwell core's constants (P7M-R18), in drive3.py's order: the centroid, the b-orbit
  // at vertex 2, 1, 0, the a-orbit at vertex 2, 1, 0.
  const auto &rule = TriangleRule();
  CHECK(rule[0].weight == kRuleWeightCentroid);
  for (int j = 0; j < 3; j++)
  {
    CHECK(rule[1 + j].barycentric[2 - j] == kRuleOrbitB);
    CHECK(rule[4 + j].barycentric[2 - j] == kRuleOrbitA);
    CHECK(rule[1 + j].weight == kRuleWeightB);
    CHECK(rule[4 + j].weight == kRuleWeightA);
    CHECK(rule[1 + j].barycentric[(3 - j) % 3] == 0.5 * (1.0 - kRuleOrbitB));
  }
  // Degree 5 exactly (every monomial to 1e-15), not degree 6.
  double worst5 = 0.0, worst6 = 0.0;
  for (int a = 0; a <= 6; a++)
  {
    for (int b = 0; a + b <= 6; b++)
    {
      for (int c = 0; a + b + c <= 6; c++)
      {
        const double e = std::abs(RuleMean(a, b, c) - MonomialMean(a, b, c));
        double &worst = (a + b + c <= 5) ? worst5 : worst6;
        worst = std::max(worst, e);
      }
    }
  }
  CHECK(worst5 <= 1.0e-15);
  CHECK(worst6 >= 1.0e-6);
}

TEST_CASE("IdentificationV2 walk: a placed triangle's frame and decision points",
          "[identificationv2][Serial]")
{
  PlacedTriangle t;
  t.vertex = {Point3{1.0, 2.0, 3.0}, Point3{4.0, 2.0, 3.0}, Point3{1.0, 6.0, 3.0}};
  auto frame = FrameOf(t);
  CHECK(frame.area == 6.0);
  CHECK(frame.normal == Point3{0.0, 0.0, 1.0});
  CHECK(frame.e1 == Point3{1.0, 0.0, 0.0});
  CHECK(frame.e2 == Point3{0.0, 1.0, 0.0});
  t.orientation = -1;  // a placement with a reflection: the stored normal flips
  frame = FrameOf(t);
  CHECK(frame.normal == Point3{-0.0, -0.0, -1.0});
  CHECK(frame.e2 == Point3{0.0, -1.0, 0.0});
  const auto x = RulePointsOf(t);
  CHECK(std::abs(x[0][0] - 2.0) <= 1.0e-15);
  CHECK(std::abs(x[0][1] - 10.0 / 3.0) <= 1.0e-15);
  const double B = kRuleOrbitB, b = 0.5 * (1.0 - B);
  CHECK(x[1][1] == (b * 2.0 + b * 2.0) + B * 6.0);  // the b-orbit point at vertex 2
  CHECK(DecisionPoint(x[0], frame.normal, 0.25)[2] == 2.5);
}

TEST_CASE("IdentificationV2 walk: the lattice of the exact test",
          "[identificationv2][Serial]")
{
  const auto lattice = LatticeOfBox({-30.0, -30.0, -10.0}, {30.0, 30.0, 10.0});
  CHECK(lattice.unit == std::ldexp(60.0, -40));
  CHECK(lattice.Quantise({-30.0, -30.0, -10.0}) == Lattice3{0, 0, 0});
  CHECK(lattice.Quantise({30.0, 30.0, 10.0}) == Lattice3{std::int64_t(1) << 40,
                                                         std::int64_t(1) << 40,
                                                         (std::int64_t(1) << 40) / 3});
  CHECK(lattice.Quantise({0.0, 0.0, 0.0})[0] == std::int64_t(1) << 39);
  CHECK(QuantiseDirection({1.0, -1.0, 0.5}) ==
        Lattice3{std::int64_t(1) << 30, -(std::int64_t(1) << 30), std::int64_t(1) << 29});
  // Far points are clipped, never wrapped.
  CHECK(lattice.Quantise({1.0e300, -1.0e300, NAN})[1] == -(std::int64_t(1) << 62));
}

TEST_CASE("IdentificationV2 walk: the exact orientation and its perturbation",
          "[identificationv2][Serial]")
{
  // Near 2^40 a binary64 determinant of these differences rounds; the integers do not.
  const std::int64_t M = std::int64_t(1) << 40;
  const Lattice3 a = {0, 0, 0}, b = {M, 1, 0}, c = {M - 1, 0, M};
  const Lattice3 on = {2 * M - 1, 1, M};  // b + c - a: in the plane
  CHECK(OrientationSign(a, b, c, on) == 0);
  // N = (M, -M^2, 1 - M): one lattice unit off the plane along y or z is decided.
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 2, M}) == -1);
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 0, M}) == 1);
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 1, M + 1}) == -1);
  CHECK(OrientationSign(a, b, c, {2 * M - 1, 1, M - 1}) == 1);
  // In the plane z = 0 (N along z): the perturbation reads n, then e1, then e2.
  const Lattice3 f0 = {0, 0, 0}, f1 = {4, 0, 0}, f2 = {0, 4, 0}, in = {1, 1, 0};
  const Lattice3 up = {0, 0, 1 << 30}, x = {1 << 30, 0, 0}, y = {0, 1 << 30, 0};
  CHECK(DecidedSign(f0, f1, f2, in, {up, x, y}) == 1);
  CHECK(DecidedSign(f0, f1, f2, in, {Lattice3{0, 0, -1}, x, y}) == -1);
  CHECK(DecidedSign(f0, f1, f2, in, {x, y, up}) == 1);  // n and e1 in the plane: e2 decides
  CHECK(DecidedSign(f0, f1, f2, {1, 1, -1}, {up, x, y}) == -1);  // off the plane: no tie
  CHECK(PerturbedSign(f0, f1, f1, {up, x, y}) == 0);             // a degenerate face
  // n decides before e1 and e1 before e2, whatever the later ones say.
  const Lattice3 down = {0, 0, -(1 << 30)};
  CHECK(DecidedSign(f0, f1, f2, in, {up, down, down}) == 1);
  CHECK(DecidedSign(f0, f1, f2, in, {x, up, down}) == 1);
}

namespace
{

// The Kuhn split of an n^3 block of cubes of side s lattice units (6 tetrahedra a cube
// along its main diagonal, conforming across cubes), with each cell's corner sum (4 x
// centroid).
std::vector<std::pair<LatticeCell, Lattice3>> KuhnCells(int n, std::int64_t s)
{
  std::vector<std::pair<LatticeCell, Lattice3>> cells;
  const std::array<std::array<int, 3>, 6> order = {
      {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}};
  for (int i = 0; i < n * n * n; i++)
  {
    for (const auto &pi : order)
    {
      std::array<Lattice3, 4> corner;
      corner[0] = {s * (i % n), s * (i / n % n), s * (i / (n * n))};
      for (int k = 0; k < 3; k++)
      {
        corner[k + 1] = corner[k];
        corner[k + 1][pi[k]] += s;
      }
      Lattice3 sum = {0, 0, 0};
      for (const auto &v : corner)
      {
        for (int d = 0; d < 3; d++)
        {
          sum[d] += v[d];
        }
      }
      cells.emplace_back(LatticeCellOf(corner, {nullptr, nullptr, nullptr, nullptr}), sum);
    }
  }
  return cells;
}

}  // namespace

TEST_CASE("IdentificationV2 walk: exactly one cell a point, ties on a lattice (P7-R12)",
          "[identificationv2][Serial]")
{
  // Design note 19.8 (2), (3); T-QUAD (q4) on data: points on vertices, edges (axis, face
  // diagonal, cube diagonal), faces (the cube's and the split's) and inside, against
  // axis-aligned and random frames: exactly one cell holds each; a point in a face plane
  // goes to the + side of n.
  const std::int64_t s = std::int64_t(1) << 20, h = s / 2, f = s / 4;
  const auto cells = KuhnCells(3, s);
  const std::vector<Lattice3> points = {{s, s, s},
                                        {2 * s, s, 2 * s},
                                        {s + h, s, s},
                                        {s + h, s + h, s},
                                        {s + h, s + h, s + h},
                                        {s + f, s + h, s},
                                        {s + h, s + h, s + f},
                                        {s + 3, s + 5, s + 7}};
  std::vector<std::array<Lattice3, 3>> frames;
  const auto Q = [](const Point3 &v) { return QuantiseDirection(v); };
  for (int d = 0; d < 3; d++)
  {
    for (const double sign : {1.0, -1.0})
    {
      Point3 n = {0.0, 0.0, 0.0}, e1 = {0.0, 0.0, 0.0}, e2 = {0.0, 0.0, 0.0};
      n[d] = sign;
      e1[(d + 1) % 3] = 1.0;
      e2[(d + 2) % 3] = sign;
      frames.push_back({Q(n), Q(e1), Q(e2)});
    }
  }
  std::mt19937_64 rng(20261203);
  const auto g = [&](std::mt19937_64 &r) { return Uniform(r, -1.0, 1.0); };
  for (int r = 0; r < 24; r++)
  {
    PlacedTriangle t;
    t.vertex = {Point3{0.0, 0.0, 0.0}, Point3{g(rng), g(rng), g(rng)},
                Point3{g(rng), g(rng), g(rng)}};
    const auto frame = FrameOf(t);
    frames.push_back({Q(frame.normal), Q(frame.e1), Q(frame.e2)});
  }
  for (const auto &y : points)
  {
    for (const auto &frame : frames)
    {
      int holders = 0;
      for (const auto &[cell, sum] : cells)
      {
        holders += (FacesBeyond(cell, y, frame) == 0);
      }
      CAPTURE(y[0], y[1], y[2], frame[0][0], frame[0][1], frame[0][2]);
      CHECK(holders == 1);
    }
  }
  // The + side of the stored normal: a point in the cube face z = s, and one in the split's
  // face x = y, each with n one way and the other.
  const auto Holder = [&](const Lattice3 &y, const std::array<Lattice3, 3> &frame)
  {
    std::vector<Lattice3> sums;
    for (const auto &[cell, sum] : cells)
    {
      if (FacesBeyond(cell, y, frame) == 0)
      {
        sums.push_back(sum);
      }
    }
    REQUIRE(sums.size() == 1);
    return sums[0];
  };
  CHECK(Holder({s + f, s + h, s}, frames[4])[2] > 4 * s);  // n = +z
  CHECK(Holder({s + f, s + h, s}, frames[5])[2] < 4 * s);  // n = -z
  const double r = std::sqrt(0.5);
  for (const double sign : {1.0, -1.0})
  {
    const Point3 n = {sign * r, -sign * r, 0.0}, e1 = {0.0, 0.0, 1.0},
                 e2 = {-sign * r, -sign * r, 0.0};
    const auto sum = Holder({s + h, s + h, s + f}, {Q(n), Q(e1), Q(e2)});
    CHECK((sign > 0) == (sum[0] > sum[1]));
  }
}

TEST_CASE("IdentificationV2 walk: a slave face reads its master's plane (P7-R12)",
          "[identificationv2][Serial]")
{
  // Design note 19.8 (2): a coarse cell above the master face (a, b, c) in z = 0 and four
  // fine cells below it whose hanging vertices (the edge midpoints) lie one lattice unit
  // below the plane (the rounding of a hanging vertex). Reading the master's plane, a point
  // in z = 0 near a hanging vertex is held once with either normal; reading their own
  // planes, the fine cells leave a sliver held by none.
  const std::int64_t S = std::int64_t(1) << 20;
  const Lattice3 a = {0, 0, 0}, b = {4 * S, 0, 0}, c = {0, 4 * S, 0}, d = {S, S, 2 * S};
  const Lattice3 ab = {2 * S, 0, -1}, bc = {2 * S, 2 * S, -1}, ca = {0, 2 * S, -1};
  const Lattice3 e = {S, S, -2 * S};
  const LatticeFace master = {a, b, c};
  std::vector<LatticeCell> cells = {
      LatticeCellOf({a, b, c, d}, {nullptr, nullptr, nullptr, nullptr})};
  for (const auto &f :
       std::vector<LatticeFace>{{a, ab, ca}, {ab, b, bc}, {ca, bc, c}, {ab, bc, ca}})
  {
    cells.push_back(
        LatticeCellOf({e, f[0], f[1], f[2]}, {&master, nullptr, nullptr, nullptr}));
  }
  const Lattice3 up = {0, 0, 1 << 30}, down = {0, 0, -(1 << 30)}, x = {1 << 30, 0, 0},
                 y = {0, 1 << 30, 0};
  for (const auto &p : std::vector<Lattice3>{{2 * S - 3, 5, 0},
                                             {2 * S + 2, 2 * S - 7, 0},
                                             {4, 2 * S + 3, 0},
                                             {2 * S - 9, 2 * S + 1, 0}})
  {
    for (const auto &frame : {std::array<Lattice3, 3>{up, x, y}, {down, x, y}})
    {
      int holders = 0;
      for (const auto &cell : cells)
      {
        holders += (FacesBeyond(cell, p, frame) == 0);
      }
      CAPTURE(p[0], p[1], frame[0][2]);
      CHECK(holders == 1);
    }
  }
}

TEST_CASE("IdentificationV2 walk: the contraction canary of the rule's arithmetic",
          "[identificationv2][Serial]")
{
  // The decision point y = x + (2 tau) n with every product and sum rounded (the unit is
  // compiled with contraction off): for inputs where a fused multiply-add rounds otherwise,
  // the unit's bits are the unfused ones. A contracted build of the unit fails here.
  std::mt19937_64 rng(1128);
  const auto u = [](std::mt19937_64 &r) { return Uniform(r, -1.0, 1.0); };
  int found = 0;
  for (int i = 0; i < 1000 && found < 8; i++)
  {
    const Point3 x = {u(rng), u(rng), u(rng)}, n = {u(rng), u(rng), u(rng)};
    const double tau = 0.37 * std::abs(u(rng)) + 0.01, shift = 2.0 * tau;
    volatile double product = shift * n[0];
    const double unfused = x[0] + product;
    if (std::fma(shift, n[0], x[0]) == unfused)
    {
      continue;
    }
    found++;
    CHECK(DecisionPoint(x, n, tau)[0] == unfused);
  }
  CHECK(found == 8);
}

TEST_CASE("IdentificationV2 walk: a triangle against a cell's box",
          "[identificationv2][Serial]")
{
  // A thin diagonal triangle whose bounding box holds the unit box but which passes it by.
  const std::array<Point3, 3> t = {Point3{3.2, -1.0, 0.5}, Point3{-1.0, 3.2, 0.5},
                                   Point3{3.2, -1.0, 0.6}};
  CHECK(!TriangleMeetsBox(t, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.0));
  CHECK(TriangleMeetsBox(t, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.6));
  CHECK(TriangleMeetsBox(t, {0.0, 0.0, 0.0}, {1.5, 1.5, 1.0}, 0.0));
  const std::array<Point3, 3> above = {Point3{0.0, 0.0, 1.2}, Point3{1.0, 0.0, 1.2},
                                       Point3{0.0, 1.0, 1.2}};
  CHECK(!TriangleMeetsBox(above, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.1));
  CHECK(TriangleMeetsBox(above, {0.0, 0.0, 0.0}, {1.0, 1.0, 1.0}, 0.25));
}

TEST_CASE("IdentificationV2 walk: the point loads and the wall load",
          "[identificationv2][Serial]")
{
  // g = 1: a triangle's loads are |T| / 3 at each vertex, so b = M 1 of the P1 mass
  // (two triangles of areas 0.5 and 2 sharing the vertices 1 and 2).
  const std::vector<int> triangles = {0, 1, 2, 2, 1, 3};
  const double area[2] = {0.5, 2.0};
  std::vector<double> loads(6, 0.0);
  for (int t = 0; t < 2; t++)
  {
    for (int q = 0; q < kRulePoints; q++)
    {
      AddPointLoad(q, area[t], 1.0, std::span<double, 3>(loads.data() + 3 * t, 3));
    }
  }
  const auto b = AssembleWallLoad(triangles, loads, 4);
  const double expected[4] = {0.5 / 3, 2.5 / 3, 2.5 / 3, 2.0 / 3};
  for (int i = 0; i < 4; i++)
  {
    CHECK(std::abs(b[i] - expected[i]) <= 1.0e-15);
  }
}

//
// THE WALK THROUGH A DEVICE MESH (design note 19.4, 19.8, 19.9; T-QUAD (q1)-(q5), T-RANK
// (c)). Each case runs on the whole mesh on one process (the reference) and at the stream's
// rank count in five partitions (METIS, a rank wall at z = 0, a stride, an empty root, the
// mesh renumbered); every triangle's held weight is its area to 1e-14, the masks and every
// rule point's cell are bit-equal to the reference's, b within 1e-13 of its largest, and
// BIT-EQUAL for g's linear interpolant (its point values are the same bits in every
// partition: T-RANK (a)'s 'bit-equal b given bit-equal point values').
//

namespace
{

// A wall of triangles in memory, placed as stored (O = 0, M = I, z0 = 0): only what the
// mesh side and the walk read is set.
StoredBuild WallBuild(const std::string &name, const std::vector<double> &X,
                      const std::vector<int> &cells)
{
  StoredBuild b;
  b.row.name = name;
  b.row.state = "BUILT";
  b.has_arrays = true;
  b.entry = {{"frame", {{"z0", 0.0}}}, {"problem", nullptr}, {"substrate_side", 1}};
  b.stored.wall_dimension = 2;
  b.stored.X = X;
  b.stored.cells = cells;
  b.stored.group.assign(X.size() / 3, -1);
  b.sheet.assign(X.size() / 3, 0);
  return b;
}

// A placement of `build` with frame M whose stored plan centre lands at d (O = d - c M,
// page H2).
Placement PlaceAt(std::int64_t owner, const std::string &build, const HeldEntries &held,
                  std::array<double, 4> M = {1.0, 0.0, 0.0, 1.0},
                  std::array<double, 2> d = {0.0, 0.0}, double z = 0.0)
{
  const auto &X = held.builds.at(build).stored.X;
  std::array<double, 2> lo = {X[0], X[1]}, hi = lo;
  for (std::size_t v = 0; v < X.size() / 3; v++)
  {
    for (int k = 0; k < 2; k++)
    {
      lo[k] = std::min(lo[k], X[3 * v + k]);
      hi[k] = std::max(hi[k], X[3 * v + k]);
    }
  }
  const std::array<double, 2> c = {0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])};
  const std::array<double, 2> origin = {d[0] - (c[0] * M[0] + c[1] * M[2]),
                                        d[1] - (c[0] * M[1] + c[1] * M[3])};
  Placement p;
  p.owner = owner;
  p.build = build;
  p.frame = M;
  p.origin = origin;
  p.z = z;
  p.owned_slots.assign(1, 0);
  return p;
}

// One run of the walk on `mesh` at its communicator: the owner blocks by triangle count;
// this rank's block located, walked and projected for the field g (H1 of `order`, g
// interpolated) and g's linear interpolant; on the root per placement two records: field 0
// its b (load), field 1 the linear interpolant's b (load) and its walk's keys
// (vertex_values: per triangle its held, doubled, extended and mirrored masks,
// its held weight over its area less 1, its 7 cells' keys); the drive counts and the
// centroid starts over the ranks.
struct WalkRun
{
  std::vector<OwnerDumpRecord> records;
  std::vector<std::int64_t> drive;
  double centroid_starts = 0.0;
};
constexpr int kTriangleKeys = 5 + 3 * kRulePoints;

WalkRun RunWalk(mfem::ParMesh &mesh, const std::vector<Placement> &placements,
                const HeldEntries &all, WalkSettings settings,
                const std::function<double(const mfem::Vector &)> &g, int order)
{
  MPI_Comm comm = mesh.GetComm();
  std::vector<std::int64_t> work;
  for (const auto &p : placements)
  {
    work.push_back(
        static_cast<std::int64_t>(all.builds.at(p.build).stored.cells.size() / 3));
  }
  const auto rank_of = OwnerBlocks(work, Mpi::Size(comm));
  std::vector<Placement> block;
  std::vector<std::size_t> index;
  HeldEntries held;
  for (std::size_t i = 0; i < placements.size(); i++)
  {
    if (rank_of[i] == Mpi::Rank(comm))
    {
      block.push_back(placements[i]);
      index.push_back(i);
      held.builds.insert(*all.builds.find(placements[i].build));
    }
  }
  settings.record_holders = true;
  const auto walls = LocatePlacedWalls(mesh, block, held, 1.0, settings.delta_out);
  const auto walked = WalkPlacedWalls(mesh, block, held, walls, settings);
  mfem::H1_FECollection fec(order, 3), linear_fec(1, 3);
  mfem::ParFiniteElementSpace fes(&mesh, &fec), linear_fes(&mesh, &linear_fec);
  mfem::ParGridFunction u(&fes), linear(&linear_fes);
  mfem::FunctionCoefficient coefficient(g);
  u.ProjectCoefficient(coefficient);
  // g's linear interpolant: each vertex dof g at the walk's vertex coordinates (the nodes'
  // where the mesh has Nodes): the same bits in every partition.
  mfem::Array<int> dofs;
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    const auto c = WalkVertex(mesh, v);
    mfem::Vector x(3);
    for (int d = 0; d < 3; d++)
    {
      x(d) = c[d];
    }
    linear_fes.GetVertexDofs(v, dofs);
    linear(dofs[0]) = g(x);
  }
  const mfem::ParGridFunction *fields[] = {&u, &linear};
  const auto b = ProjectPlacedWalls(walked, block, held, fields, comm);
  WalkRun run;
  run.drive.assign(placements.size(), 0);
  std::vector<OwnerDumpRecord> records;
  for (std::size_t p = 0; p < block.size(); p++)
  {
    run.drive[index[p]] = static_cast<std::int64_t>(walked.drive[p]);
    OwnerDumpRecord load, keys;
    load.owner = keys.owner = block[p].owner;
    load.entry = keys.entry = block[p].build;
    load.load = b[p][0];
    keys.field = 1;
    keys.load = b[p][1];
    for (std::size_t t = walked.offsets[p]; t < walked.offsets[p + 1]; t++)
    {
      const auto &w = walked.triangles[t];
      keys.vertex_values.insert(keys.vertex_values.end(),
                                {double(w.held), double(w.doubled), double(w.extended),
                                 double(w.mirrored), HeldWeight(w) / w.area - 1.0});
      for (int q = 0; q < kRulePoints; q++)
      {
        const auto &h = walked.holders[kRulePoints * t + q];
        keys.vertex_values.insert(keys.vertex_values.end(),
                                  {double(h[0]), double(h[1]), double(h[2])});
      }
    }
    records.push_back(load);
    records.push_back(keys);
  }
  run.records = GatherOwnerDumpRecords(records, comm);
  Mpi::GlobalSum(static_cast<int>(run.drive.size()), run.drive.data(), comm);
  run.centroid_starts = static_cast<double>(walked.centroid_starts);
  Mpi::GlobalSum(1, &run.centroid_starts, comm);
  return run;
}

// A run at this rank count against the reference (one process): the drive counts and the
// centroid starts equal; per record the walk's keys bit-equal, b within 1e-13 of its
// largest (field 0) and bit-equal (field 1, the linear interpolant).
void CompareWalk(const WalkRun &run, const WalkRun &reference)
{
  CHECK(run.drive == reference.drive);
  CHECK(run.centroid_starts == reference.centroid_starts);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK(run.records.empty());
    return;
  }
  // The counted differences (the review's BLOCKER-1 reading): DRIVE points gained,
  // triangles whose keys (masks, holders) differ, loads not bit-equal (field 1) or beyond
  // 1e-13.
  std::int64_t drive_gained = 0, triangles_differing = 0, loads_differing = 0;
  for (std::size_t p = 0; p < run.drive.size() && p < reference.drive.size(); p++)
  {
    drive_gained += run.drive[p] - reference.drive[p];
  }
  REQUIRE(run.records.size() == reference.records.size());
  for (std::size_t i = 0; i < run.records.size(); i++)
  {
    const auto &a = run.records[i], &r = reference.records[i];
    REQUIRE(a.owner == r.owner);
    REQUIRE(a.field == r.field);
    CHECK(a.vertex_values == r.vertex_values);
    for (std::size_t t = 0;
         t + kTriangleKeys <= std::min(a.vertex_values.size(), r.vertex_values.size());
         t += kTriangleKeys)
    {
      triangles_differing += !std::equal(a.vertex_values.begin() + t,
                                         a.vertex_values.begin() + t + kTriangleKeys,
                                         r.vertex_values.begin() + t);
    }
    REQUIRE(a.load.size() == r.load.size());
    if (r.field == 1)
    {
      CHECK(a.load == r.load);
      for (std::size_t v = 0; v < r.load.size(); v++)
      {
        loads_differing += (a.load[v] != r.load[v]);
      }
      continue;
    }
    double scale = 0.0, worst = 0.0;
    for (std::size_t v = 0; v < r.load.size(); v++)
    {
      scale = std::max(scale, std::abs(r.load[v]));
      worst = std::max(worst, std::abs(a.load[v] - r.load[v]));
    }
    CHECK(worst <= 1.0e-13 * scale);
  }
  CHECK(drive_gained == 0);
  CHECK(triangles_differing == 0);
  CHECK(loads_differing == 0);
}

// The five partitions at this rank count (the mesh side's T-RANK (a) set): METIS, a rank
// wall at z = 0, every cell on its own stride, an empty root, the mesh renumbered (METIS);
// each on the mesh as made and on the mesh with Nodes (the meshes Palace loads carry them).
void ForEachPartition(const std::function<mfem::Mesh(bool)> &make,
                      const std::function<void(mfem::ParMesh &)> &body,
                      const std::vector<bool> &variants = {false, true})
{
  auto serial = make(false);
  const int np = Mpi::Size(MPI_COMM_WORLD);
  std::vector<int> wall, strided, empty_root;
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector c(3);
    serial.GetElementCenter(e, c);
    wall.push_back((c(2) < 0.0) ? 0 : 1 % np);
    strided.push_back(e % np);
    empty_root.push_back((np > 1) ? 1 + e % (np - 1) : 0);
  }
  for (const bool nodes : variants)
  {
    for (const auto &[name, partition] :
         std::vector<std::pair<std::string, std::vector<int>>>{{"metis", {}},
                                                               {"wall", wall},
                                                               {"strided", strided},
                                                               {"empty root", empty_root},
                                                               {"renumbered", {}}})
    {
      CAPTURE(name, np, nodes);
      auto m = make(name == "renumbered");
      if (nodes)
      {
        m.EnsureNodes();  // as Palace's LoadMesh, before partitioning (ruling P7-R47)
      }
      mfem::ParMesh mesh(MPI_COMM_WORLD, m, partition.empty() ? nullptr : partition.data());
      body(mesh);
    }
  }
}

// A copy of `box` with each vertex moved by `move` (x y z in place); `renumbered`:
// vertices, cells and boundary faces in reversed order, each cell's corners in their order
// (its reference coordinates and dofs the same).
mfem::Mesh Rebuilt(const mfem::Mesh &box, bool renumbered,
                   const std::function<void(double *)> &move)
{
  mfem::Mesh mesh(3, box.GetNV(), box.GetNE(), box.GetNBE());
  const auto Old = [&](int i, int n) { return renumbered ? n - 1 - i : i; };
  const auto Remap = [&](mfem::Element *element)
  {
    int *w = element->GetVertices();
    for (int k = 0; k < element->GetNVertices(); k++)
    {
      w[k] = Old(w[k], box.GetNV());
    }
    return element;
  };
  for (int i = 0; i < box.GetNV(); i++)
  {
    double x[3];
    std::copy_n(box.GetVertex(Old(i, box.GetNV())), 3, x);
    move(x);
    mesh.AddVertex(x[0], x[1], x[2]);
  }
  for (int i = 0; i < box.GetNE(); i++)
  {
    mesh.AddElement(Remap(box.GetElement(Old(i, box.GetNE()))->Duplicate(&mesh)));
  }
  for (int i = 0; i < box.GetNBE(); i++)
  {
    mesh.AddBdrElement(Remap(box.GetBdrElement(Old(i, box.GetNBE()))->Duplicate(&mesh)));
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, false);
  return mesh;
}

// The device box [-L/2, L/2]^3 in n^3 cubes of six tetrahedra.
mfem::Mesh Box(int n, double L, bool renumbered)
{
  const auto box =
      mfem::Mesh::MakeCartesian3D(n, n, n, mfem::Element::TETRAHEDRON, L, L, L);
  return Rebuilt(box, renumbered,
                 [&](double *x)
                 {
                   for (int d = 0; d < 3; d++)
                   {
                     x[d] -= 0.5 * L;
                   }
                 });
}

}  // namespace

namespace
{

// The test library's 3D builds (the mesh side's test store): round 6's O4 window w0003, O4
// cut w0001 and S7 window w0017, converted in the device frame.
fs::path WalkStoreDir()
{
  return fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7" / "store";
}
const std::string kWalkWindow =
    "3d/95b013290e4146c7b96c48e0a67f52d83a42963ccac2a7774c2cbb165a20ba7c/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";
const std::string kWalkS7 =
    "3d/130982106ee64d7606e4775b74b0d5be89dd7f6b6d4f62a9f417557fa38611e5/"
    "converted-e2e-r6/7cddf6691501a692/NONE/b0001";

// A global polynomial of degree 4 (u = x / 30 and alike).
double Quartic(const mfem::Vector &x)
{
  const double u = x(0) / 30.0, v = x(1) / 30.0, w = x(2) / 30.0;
  return 1.0 + u - 2.0 * v * v + u * v * w + 0.5 * u * u * w * w - v * v * v * v / 3.0 + w;
}

// THE CLOSED FORM of b for g: per triangle, its vertices placed by `place`, the integral of
// phi_k g by MFEM's degree-10 triangle rule (independent of the 7-point rule; exact for
// phi_k g of degree 5).
std::vector<double> ClosedFormLoad(const StoredBuild &build,
                                   const std::function<Point3(const double *)> &place,
                                   const std::function<double(const mfem::Vector &)> &g)
{
  const auto &X = build.stored.X;
  const auto &T = build.stored.cells;
  std::vector<double> b(X.size() / 3, 0.0);
  const auto &rule = mfem::IntRules.Get(mfem::Geometry::TRIANGLE, 10);
  for (std::size_t t = 0; t < T.size() / 3; t++)
  {
    std::array<Point3, 3> v;
    for (int k = 0; k < 3; k++)
    {
      v[k] = place(X.data() + 3 * T[3 * t + k]);
    }
    PlacedTriangle placed;
    placed.vertex = v;
    const double area = FrameOf(placed).area;
    for (int i = 0; i < rule.GetNPoints(); i++)
    {
      const auto &ip = rule.IntPoint(i);
      const double l[3] = {1.0 - ip.x - ip.y, ip.x, ip.y};
      mfem::Vector x(3);
      for (int d = 0; d < 3; d++)
      {
        x(d) = l[0] * v[0][d] + l[1] * v[1][d] + l[2] * v[2][d];
      }
      const double wg = 2.0 * ip.weight * area * g(x);
      for (int k = 0; k < 3; k++)
      {
        b[T[3 * t + k]] += wg * l[k];
      }
    }
  }
  return b;
}
// The same, the vertices placed as the mesh side places them (ComposePlacedFrame).
std::vector<double> ClosedFormLoad(const StoredBuild &build, const Placement &p,
                                   const std::function<double(const mfem::Vector &)> &g)
{
  const auto placed = ComposePlacedFrame(p, p.reading, build);
  REQUIRE(placed);
  return ClosedFormLoad(build, [&](const double *x) { return PlacedPoint(*placed, x); }, g);
}

// The settings of the cases: R = 1.9 um (tau 19 pm, DELTA_OUT 19 nm), no crack, no plane.
WalkSettings Settings()
{
  WalkSettings settings;
  settings.tau = kInFaceToleranceOverR * 1.9;
  settings.delta_out = kDeltaOutOverR * 1.9;
  return settings;
}

// The reference's own checks: every triangle's held weight its area to 1e-14 (every point
// held once), no point doubled, b = `expected` per placement within 1e-13 of its largest.
void CheckReference(const WalkRun &run, const std::vector<std::vector<double>> &expected)
{
  REQUIRE(run.records.size() == 2 * expected.size());
  for (std::size_t p = 0; p < expected.size(); p++)
  {
    const auto &keys = run.records[2 * p + 1].vertex_values;
    for (std::size_t t = 0; t < keys.size(); t += kTriangleKeys)
    {
      CHECK(keys[t + 1] == 0.0);
      CHECK(std::abs(keys[t + 4]) <= 1.0e-14);
    }
    const auto &b = run.records[2 * p].load;
    REQUIRE(b.size() == expected[p].size());
    double scale = 0.0, worst = 0.0;
    for (std::size_t v = 0; v < b.size(); v++)
    {
      scale = std::max(scale, std::abs(expected[p][v]));
      worst = std::max(worst, std::abs(b[v] - expected[p][v]));
    }
    CAPTURE(p, worst, scale);
    CHECK(worst <= 1.0e-13 * scale);
  }
}

}  // namespace

TEST_CASE("IdentificationV2 walk: T-QUAD, a quartic's projection against its closed form",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 14.2 T-QUAD: a global degree-4 polynomial written exactly into H1 of order
  // 4 on the device box [-30, 30]^3 um; three stored walls (a turn, a mirror with z_m =
  // 1.5 um); (ii) = the closed form (MFEM's degree-10 rule) to 1e-13 of the largest load;
  // every triangle's held weight its area to 1e-14; the same at every rank count, partition
  // and numbering.
  StoreReadOptions options;
  options.developer = true;
  HeldEntries all;
  HoldEntries(all, WalkStoreDir(), ReadStoreIndex(WalkStoreDir(), options),
              {kWalkWindow, kWalkS7}, options);
  const std::array<double, 4> I = {1, 0, 0, 1}, turn = {0, 1, -1, 0},
                              mirror = {1, 0, 0, -1};
  const std::vector<Placement> placements = {
      PlaceAt(0, kWalkWindow, all, I, {0.0, 0.0}),
      PlaceAt(4, kWalkS7, all, turn, {5.0, -3.0}),
      PlaceAt(7, kWalkWindow, all, mirror, {-4.0, 6.0}, 1.5)};
  std::vector<std::vector<double>> expected;
  for (const auto &p : placements)
  {
    expected.push_back(ClosedFormLoad(all.builds.at(p.build), p, Quartic));
  }
  auto whole_serial = Box(6, 60.0, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, Settings(), Quartic, 4);
  CHECK(reference.drive == std::vector<std::int64_t>(placements.size(), 0));
  CheckReference(reference, expected);
  ForEachPartition(
      [](bool renumbered) { return Box(6, 60.0, renumbered); }, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, Settings(), Quartic, 4), reference); });
}

namespace
{

// A wall of `count` separate triangles of a fixed seed: in the plane x_axis = `plane` (the
// stored normal along +axis for even triangles, -axis for odd ones) or, with `crossing`,
// spanning it (within 5 um); the other coordinates within [-25, 25] um.
StoredBuild PlaneWall(const std::string &name, unsigned seed, int count, double plane,
                      bool crossing, int axis = 2)
{
  const int a = (axis + 1) % 3, c = (axis + 2) % 3;
  std::mt19937_64 rng(seed);
  const auto u = [](std::mt19937_64 &r) { return Uniform(r, -25.0, 25.0); };
  const auto dz = [](std::mt19937_64 &r) { return Uniform(r, -5.0, 5.0); };
  std::vector<double> X;
  std::vector<int> cells;
  for (int t = 0; t < count; t++)
  {
    std::array<Point3, 3> v;
    for (auto &x : v)
    {
      x[a] = u(rng);
      x[c] = u(rng);
      x[axis] = plane + (crossing ? dz(rng) : 0.0);
    }
    const double up = (v[1][a] - v[0][a]) * (v[2][c] - v[0][c]) -
                      (v[1][c] - v[0][c]) * (v[2][a] - v[0][a]);
    if ((up > 0.0) != (t % 2 == 0))
    {
      std::swap(v[1], v[2]);
    }
    for (const auto &x : v)
    {
      cells.push_back(static_cast<int>(X.size() / 3));
      X.insert(X.end(), x.begin(), x.end());
    }
  }
  return WallBuild(name, X, cells);
}

// A cubic, not symmetric in any plane of the box.
double Cubic(const mfem::Vector &x)
{
  const double u = x(0) / 30.0, v = x(1) / 30.0, w = x(2) / 30.0;
  return 0.7 - u + 0.4 * v * w + u * u * v - 0.3 * w * w * w + 0.2 * w;
}

// PAGE H2 COMPOSED HERE BY ITS OWN ARITHMETIC (ruling P7-R58; not by ComposePlacedFrame):
// (O_r, M_r) = problem.frames[i_r] (problem null: O_r = 0, M_r = I), (O_m, M_m) the
// member's; M_p = M_r^T M_m, O_p = O_m - O_r M_p; x_u = O_p + x M_p in plan, z_u = z_m +
// s_z (z - z0) with s_z = +1 where the member's substrate side is the entry's, else -1; a
// normal as a vector, n_u = (n_xy M_p, s_z n_z).
struct PageFrame
{
  mfem::DenseMatrix M_p = mfem::DenseMatrix(2);
  mfem::Vector O_p = mfem::Vector(2);
  double z_m = 0.0, z0 = 0.0;
  int s_z = 1;
  Point3 Place(const double *x) const
  {
    return {O_p(0) + (x[0] * M_p(0, 0) + x[1] * M_p(1, 0)),
            O_p(1) + (x[0] * M_p(0, 1) + x[1] * M_p(1, 1)), z_m + s_z * (x[2] - z0)};
  }
  Point3 Normal(const Point3 &n) const
  {
    return {n[0] * M_p(0, 0) + n[1] * M_p(1, 0), n[0] * M_p(0, 1) + n[1] * M_p(1, 1),
            s_z * n[2]};
  }
};
PageFrame PageH2(const StoredBuild &build, const Placement &p)
{
  const auto &problem = build.entry.at("problem");
  const auto frame = problem.is_null()
                         ? nlohmann::json()
                         : problem.at("frames").at(static_cast<std::size_t>(p.reading[0]));
  mfem::DenseMatrix M_r(2), M_m(2);
  mfem::Vector O_r(2), O_m(2), O_r_M_p(2);
  for (int i = 0; i < 2; i++)
  {
    O_r(i) = problem.is_null() ? 0.0 : frame.at("O").at(i).get<double>();
    O_m(i) = p.origin[i];
    for (int k = 0; k < 2; k++)
    {
      M_r(i, k) =
          problem.is_null() ? double(i == k) : frame.at("M").at(i).at(k).get<double>();
      M_m(i, k) = p.frame[2 * i + k];
    }
  }
  PageFrame h;
  mfem::MultAtB(M_r, M_m, h.M_p);
  h.M_p.MultTranspose(O_r, O_r_M_p);  // the row vector O_r M_p
  h.O_p = O_m;
  h.O_p -= O_r_M_p;
  h.z_m = p.z;
  h.z0 = build.entry.at("frame").at("z0").get<double>();
  h.s_z = (p.substrate_side == build.entry.at("substrate_side").get<int>()) ? 1 : -1;
  return h;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 walk: T-QUAD (q1), a wall in an interior face split across ranks",
    "[identificationv2][Serial][Parallel]")
{
  // Design note 19.8 (1), T-QUAD (q1): 40 triangles lying in the device's interior plane z
  // = 0 (its faces split between two ranks by the rank wall) and 40 crossing it; a cubic in
  // H1 of order 3. Every point held once; a point in the plane by the cell on the + side of
  // its stored normal (above for an even triangle, below for an odd one).
  HeldEntries all;
  all.builds["3d/in-plane"] = PlaneWall("3d/in-plane", 11, 40, 0.0, false);
  all.builds["3d/crossing"] = PlaneWall("3d/crossing", 12, 40, 0.0, true);
  std::vector<Placement> placements = {PlaceAt(0, "3d/in-plane", all),
                                       PlaceAt(1, "3d/crossing", all),
                                       PlaceAt(2, "3d/in-plane", all)};
  // The third placed with the other substrate side (page H2: s_z = -1, z mirrored about the
  // entry's z0 = 0): its triangles' normals turn over, so do the in-face holders.
  placements[2].substrate_side = -1;
  // MAJOR-1 of the re-review (ruling P7-R58): the in-face wall again from an entry whose
  // problem frame 1 is a REFLECTION (M_r = [[0, 1], [1, 0]], O_r = (0.25, -0.5)), read by
  // {1, 0}: placement 3 with M_m = I, 4 with M_m = diag(1, -1) (both reflect: M_p a
  // rotation), 5 with M_m = I from the other substrate side; O_m = O_p + O_r M_p for the
  // placed origin O_p = (0.75, -1.25) (page H2 read backwards, by hand).
  auto read = all.builds.at("3d/in-plane");
  read.row.name = "3d/in-plane-read";
  const nlohmann::json identity = {{"O", {0.0, 0.0}}, {"M", {{1.0, 0.0}, {0.0, 1.0}}}};
  const nlohmann::json reflection = {{"O", {0.25, -0.5}}, {"M", {{0.0, 1.0}, {1.0, 0.0}}}};
  read.entry["problem"] = {{"frames", nlohmann::json::array({identity, reflection})}};
  all.builds["3d/in-plane-read"] = read;
  const std::array<std::array<double, 4>, 3> M_m = {
      {{1.0, 0.0, 0.0, 1.0}, {1.0, 0.0, 0.0, -1.0}, {1.0, 0.0, 0.0, 1.0}}};
  const std::array<std::array<double, 2>, 3> O_m = {
      {{0.25, -1.0}, {0.25, -1.5}, {0.25, -1.0}}};
  for (int i = 0; i < 3; i++)
  {
    placements.push_back(PlaceAt(3 + i, "3d/in-plane-read", all, M_m[i]));
    placements.back().origin = O_m[i];
    placements.back().reading = {1, 0};
    placements.back().substrate_side = (i == 2) ? -1 : 1;
  }
  std::vector<PageFrame> page;  // placements 3, 4, 5 by the page's composition made here
  for (int i = 3; i < 6; i++)
  {
    page.push_back(PageH2(read, placements[i]));
    CHECK(page.back().O_p(0) == 0.75);
    CHECK(page.back().O_p(1) == -1.25);
  }
  std::vector<std::vector<double>> expected;
  for (std::size_t i = 0; i < placements.size(); i++)
  {
    const auto &build = all.builds.at(placements[i].build);
    expected.push_back(
        (i < 3) ? ClosedFormLoad(build, placements[i], Cubic)
                : ClosedFormLoad(
                      build, [&](const double *x) { return page[i - 3].Place(x); }, Cubic));
  }
  auto whole_serial = Box(6, 60.0, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>(placements.size(), 0));
  CheckReference(reference, expected);
  const auto &keys = reference.records[1].vertex_values;
  const auto &turned = reference.records[5].vertex_values;
  const double plane = 4.0 * std::ldexp(1.0, 39);  // z = 0 on the lattice, four corners
  for (std::size_t t = 0; t < 40; t++)
  {
    for (int q = 0; q < kRulePoints; q++)
    {
      CHECK((keys[kTriangleKeys * t + 5 + 3 * q + 2] > plane) == (t % 2 == 0));
      CHECK((turned[kTriangleKeys * t + 5 + 3 * q + 2] > plane) == (t % 2 == 1));
    }
  }
  // The reflected readings' holders: on the side of the page's normal n_u (the stored
  // normal +z for an even triangle, PlaneWall), and against the placed triangle's own
  // winding (the right-hand normal of its vertices placed by the page): TURNED OVER where
  // the reading frame reflects and the member frame does not (3), NOT where both reflect
  // (4), not where the reflection and the other substrate side meet (5).
  const auto &X = read.stored.X;
  const auto &T = read.stored.cells;
  for (int i = 0; i < 3; i++)
  {
    CAPTURE(i + 3);
    const bool turns = (i == 0);
    const auto &held_keys = reference.records[2 * (3 + i) + 1].vertex_values;
    for (std::size_t t = 0; t < 40; t++)
    {
      const bool up = page[i].Normal({0.0, 0.0, (t % 2 == 0) ? 1.0 : -1.0})[2] > 0.0;
      const auto a = page[i].Place(X.data() + 3 * T[3 * t]),
                 b = page[i].Place(X.data() + 3 * T[3 * t + 1]),
                 c = page[i].Place(X.data() + 3 * T[3 * t + 2]);
      const double winding =
          (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);  // its z
      CHECK((winding > 0.0) == (up != turns));
      for (int q = 0; q < kRulePoints; q++)
      {
        CHECK((held_keys[kTriangleKeys * t + 5 + 3 * q + 2] > plane) == up);
      }
    }
  }
  ForEachPartition(
      [](bool renumbered) { return Box(6, 60.0, renumbered); }, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, Settings(), Cubic, 3), reference); });
}

namespace
{

// The device box made nonconforming (EnsureNCMesh) with its half x < 0 refined once: the
// plane x = 0 holds master faces (x > 0) and their slaves (x < 0).
mfem::Mesh NonconformingBox()
{
  auto mesh = Box(6, 60.0, false);
  mesh.EnsureNCMesh(true);
  mfem::Array<int> refine;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::Vector c(3);
    mesh.GetElementCenter(e, c);
    if (c(0) < 0.0)
    {
      refine.Append(e);
    }
  }
  mesh.GeneralRefinement(refine, 1);
  return mesh;
}

// T-QUAD (q2)'s walls: 40 triangles in the master faces' plane x = 0 (normals +-x), 40
// crossing it, three reaching the fine side from the coarse one (a vertex 0.5 um beyond the
// domain's wall x = -30, no start; two at x = 5: the fine side reached through the master
// faces alone) and, the review's MAJOR-2, eight of size ~2 um 10 pm on the coarse side of
// one square of masters, n = -x: their decision points in the slaves' cells (each slave of
// a master face, not only its first, crossed from a coarse start).
std::vector<Placement> NonconformingWalls(HeldEntries &all)
{
  all.builds["3d/in-master"] = PlaneWall("3d/in-master", 21, 40, 0.0, false, 0);
  all.builds["3d/crossing"] = PlaneWall("3d/crossing", 22, 40, 0.0, true, 0);
  std::vector<double> X, Y;
  for (const auto &[y, z] :
       std::vector<std::pair<double, double>>{{1, 2}, {-7, 4}, {9, -6}})
  {
    X.insert(X.end(), {-30.5, y, z, 5.0, y + 4.0, z - 3.0, 5.0, y - 2.0, z + 5.0});
  }
  for (const auto &[y, z] : std::vector<std::pair<double, double>>{
           {2, 2}, {8, 2}, {2, 8}, {8, 8}, {5, 5}, {3.5, 6.5}, {6.5, 3.5}, {5, 1.5}})
  {
    Y.insert(Y.end(), {1.0e-5, y - 0.8, z - 0.6, 1.0e-5, y + 0.1, z + 0.9, 1.0e-5, y + 0.9,
                       z - 0.4});
  }
  std::vector<int> cells(Y.size() / 3);
  std::iota(cells.begin(), cells.end(), 0);
  all.builds["3d/nc-reach"] = WallBuild("3d/nc-reach", X, {0, 1, 2, 3, 4, 5, 6, 7, 8});
  all.builds["3d/nc-slaves"] = WallBuild("3d/nc-slaves", Y, cells);
  std::vector<Placement> placements = {
      PlaceAt(0, "3d/in-master", all), PlaceAt(1, "3d/crossing", all),
      PlaceAt(2, "3d/nc-reach", all), PlaceAt(3, "3d/nc-slaves", all)};
  placements[2].origin = placements[3].origin = {0.0, 0.0};
  return placements;
}

// The half x < 0 of a parallel nonconforming mesh refined once (an adaptive round's order:
// each rank makes its new vertices, and their nodes where the mesh has Nodes).
void RefineHalf(mfem::ParMesh &mesh)
{
  mfem::Array<int> refine;
  for (int e = 0; e < mesh.GetNE(); e++)
  {
    mfem::Vector c(3);
    mesh.GetElementCenter(e, c);
    if (c(0) < 0.0)
    {
      refine.Append(e);
    }
  }
  mesh.GeneralRefinement(refine, 1);
}

}  // namespace

TEST_CASE("IdentificationV2 walk: T-QUAD (q2), a wall in a nonconforming face",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 19.8 (2), (7), T-QUAD (q2): walls lying in the master faces' plane x = 0
  // and crossing it; the walk crosses master -> slaves and slave -> master, a slave face
  // reads its master's plane. (The renumbered partition is METIS's again: no renumbering of
  // a nonconforming mesh.)
  HeldEntries all;
  const auto placements = NonconformingWalls(all);
  std::vector<std::vector<double>> expected;
  for (const auto &p : placements)
  {
    expected.push_back(ClosedFormLoad(all.builds.at(p.build), p, Cubic));
  }
  auto whole_serial = NonconformingBox();
  REQUIRE(whole_serial.Nonconforming());
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>(placements.size(), 0));
  CheckReference(reference, expected);
  const auto &keys = reference.records[1].vertex_values;
  const double plane = 4.0 * std::ldexp(1.0, 39);  // x = 0 on the lattice, four corners
  for (std::size_t t = 0; t < 40; t++)
  {
    for (int q = 0; q < kRulePoints; q++)
    {
      CHECK((keys[kTriangleKeys * t + 5 + 3 * q] > plane) == (t % 2 == 0));
    }
  }
  const auto &slaves = reference.records[7].vertex_values;  // 3d/nc-slaves: fine cells
  for (std::size_t t = 0; t < 8; t++)
  {
    for (int q = 0; q < kRulePoints; q++)
    {
      CHECK(slaves[kTriangleKeys * t + 5 + 3 * q] < plane);
    }
  }
  ForEachPartition(
      [](bool) { return NonconformingBox(); }, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, Settings(), Cubic, 3), reference); });
}

TEST_CASE("IdentificationV2 walk: T-QUAD (q2) after a parallel refinement with Nodes",
          "[identificationv2][Serial][Parallel]")
{
  // Ruling P7-R47: the device box with Nodes (before partitioning) made nonconforming,
  // partitioned, then its half x < 0 refined ON THE PARALLEL MESH (an adaptive round's
  // order: each rank makes its new vertices' nodes); q2's walls; every point held once; the
  // same in every partition as on the 1-process mesh refined alike.
  HeldEntries all;
  const auto placements = NonconformingWalls(all);
  const auto Make = [](bool renumbered)
  {
    auto mesh = Box(6, 60.0, renumbered);
    mesh.EnsureNCMesh(true);
    return mesh;
  };
  std::vector<std::vector<double>> expected;
  for (const auto &p : placements)
  {
    expected.push_back(ClosedFormLoad(all.builds.at(p.build), p, Cubic));
  }
  auto whole_serial = Make(false);
  whole_serial.EnsureNodes();
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  RefineHalf(whole);
  REQUIRE((whole.Nonconforming() && whole.GetNodes()));
  const auto reference = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>(placements.size(), 0));
  CheckReference(reference, expected);
  ForEachPartition(Make,
                   [&](mfem::ParMesh &mesh)
                   {
                     RefineHalf(mesh);
                     CompareWalk(RunWalk(mesh, placements, all, Settings(), Cubic, 3),
                                 reference);
                   },
                   {true});
}

namespace
{

// TIES ON THE DEVICE'S EDGES AND VERTICES (T-QUAD (q4)): a triangle in the plane x_a = c
// whose centroid lies exactly on the line x_b = x_c = 0 (vertices (c, -1.5, 1), (c, 1.5,
// 1), (c, 0, -2) in (a, b, c) order: the centroid's b and c sum to 0 exactly), its stored
// normal +/- e_a (`flip`): the centroid's decision point lies exactly on the box's edge
// along e_a through the origin.
void AddTieTriangle(std::vector<double> &X, std::vector<int> &cells, int a, double c,
                    bool flip)
{
  const int b = (a + 1) % 3, d = (a + 2) % 3;
  std::array<Point3, 3> v;
  const double along[3][2] = {{-1.5, 1.0}, {1.5, 1.0}, {0.0, -2.0}};
  for (int k = 0; k < 3; k++)
  {
    v[k][a] = c;
    v[k][b] = along[k][0];
    v[k][d] = along[k][1];
  }
  if (flip)
  {
    std::swap(v[1], v[2]);
  }
  for (const auto &x : v)
  {
    cells.push_back(static_cast<int>(X.size() / 3));
    X.insert(X.end(), x.begin(), x.end());
  }
}

// The centroid's decision point of a triangle of the tie wall (the walk's own arithmetic).
Point3 TieDecisionPoint(const std::vector<double> &X, int t)
{
  PlacedTriangle triangle;
  for (int k = 0; k < 3; k++)
  {
    std::copy_n(X.begin() + 9 * t + 3 * k, 3, triangle.vertex[k].begin());
  }
  return DecisionPoint(RulePointsOf(triangle)[0], FrameOf(triangle).normal, Settings().tau);
}

}  // namespace

TEST_CASE("IdentificationV2 walk: T-QUAD (q4), ties on the device's edges and vertices",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 19.8 (3), T-QUAD (q4): 12 triangles whose centroids' decision points lie
  // exactly on the box's edges along x, y and z through the origin (both normals), and two
  // whose decision points ARE mesh vertices (the vertices (0, 0, 0) and (0, 0, -10) moved
  // onto them): each such point is decided by the perturbation alone, held once, by the
  // same cell at every rank count and partition.
  std::vector<double> X;
  std::vector<int> cells;
  for (int a = 0; a < 3; a++)
  {
    for (const double c : {2.5, 6.25})
    {
      AddTieTriangle(X, cells, a, c, false);
      AddTieTriangle(X, cells, a, c, true);
    }
  }
  AddTieTriangle(X, cells, 2, 0.25, false);
  AddTieTriangle(X, cells, 2, -9.75, true);
  const auto up = TieDecisionPoint(X, 12), down = TieDecisionPoint(X, 13);
  const auto lattice = LatticeOfBox({-30.0, -30.0, -30.0}, {30.0, 30.0, 30.0});
  for (int t = 0; t < 12; t++)
  {
    const auto y = lattice.Quantise(TieDecisionPoint(X, t));
    CHECK(y[(t / 4 + 1) % 3] == std::int64_t(1) << 39);  // on the edge through the origin
    CHECK(y[(t / 4 + 2) % 3] == std::int64_t(1) << 39);
  }
  const auto TieBox = [&](bool renumbered)
  {
    const auto box =
        mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON, 60.0, 60.0, 60.0);
    return Rebuilt(box, renumbered,
                   [&](double *x)
                   {
                     for (int d = 0; d < 3; d++)
                     {
                       x[d] -= 30.0;
                     }
                     if (x[0] == 0.0 && x[1] == 0.0 && (x[2] == 0.0 || x[2] == -10.0))
                     {
                       x[2] = (x[2] == 0.0) ? up[2] : down[2];
                     }
                   });
  };
  CHECK((up[0] == 0.0 && up[1] == 0.0 && down[0] == 0.0 && down[1] == 0.0));
  HeldEntries all;
  all.builds["3d/ties"] = WallBuild("3d/ties", X, cells);
  std::vector<Placement> placements = {PlaceAt(0, "3d/ties", all)};
  placements[0].origin = {0.0, 0.0};  // placed as stored: the ties exact
  const std::vector<std::vector<double>> expected = {
      ClosedFormLoad(all.builds.at("3d/ties"), placements[0], Cubic)};
  auto whole_serial = TieBox(false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>{0});
  CheckReference(reference, expected);
  ForEachPartition(
      TieBox, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, Settings(), Cubic, 3), reference); });
}

namespace
{

// THE CRACKED BOX (T-QUAD (q3)): the device box in 12^3 cubes of 5 um, CRACKED along the
// whole plane z = 0 (attribute 7 on both sides): every vertex at z = 0 duplicated for the
// cells above, the plane's faces boundary faces of the cells on each side; the box's own
// boundary faces follow their cell's side.
mfem::Mesh CrackedBox(bool renumbered)
{
  const auto box = Box(12, 60.0, renumbered);
  std::vector<int> twin(box.GetNV(), -1);
  int nv = box.GetNV();
  for (int v = 0; v < box.GetNV(); v++)
  {
    twin[v] = (box.GetVertex(v)[2] == 0.0) ? nv++ : -1;
  }
  std::vector<std::array<int, 3>> sheet;  // the plane's faces, each side's vertices
  mfem::Mesh mesh(3, nv, box.GetNE(), box.GetNBE() + 2 * 12 * 12 * 2);
  for (int v = 0; v < box.GetNV(); v++)
  {
    mesh.AddVertex(box.GetVertex(v));
  }
  for (int v = 0; v < box.GetNV(); v++)
  {
    if (twin[v] >= 0)
    {
      mesh.AddVertex(box.GetVertex(v));
    }
  }
  const auto Above = [&](const mfem::Element *element)
  {
    double z = 0.0;
    for (int k = 0; k < element->GetNVertices(); k++)
    {
      z += box.GetVertex(element->GetVertices()[k])[2];
    }
    return z > 0.0;
  };
  const auto Copy = [&](const mfem::Element *element, bool above)
  {
    auto *copy = element->Duplicate(&mesh);
    int *w = copy->GetVertices();
    for (int k = 0; above && k < copy->GetNVertices(); k++)
    {
      w[k] = (twin[w[k]] >= 0) ? twin[w[k]] : w[k];
    }
    return copy;
  };
  const auto &fv = mfem::Geometry::Constants<mfem::Geometry::TETRAHEDRON>::FaceVert;
  for (int e = 0; e < box.GetNE(); e++)
  {
    auto *copy = Copy(box.GetElement(e), Above(box.GetElement(e)));
    mesh.AddElement(copy);
    for (int k = 0; k < 4; k++)
    {
      const int *w = box.GetElement(e)->GetVertices();
      if (twin[w[fv[k][0]]] >= 0 && twin[w[fv[k][1]]] >= 0 && twin[w[fv[k][2]]] >= 0)
      {
        const int *c = copy->GetVertices();
        sheet.push_back({c[fv[k][0]], c[fv[k][1]], c[fv[k][2]]});
      }
    }
  }
  for (int i = 0; i < box.GetNBE(); i++)
  {
    // A boundary face of the box with its cell's side: above when its vertices' mean is.
    mesh.AddBdrElement(Copy(box.GetBdrElement(i), Above(box.GetBdrElement(i))));
  }
  for (const auto &f : sheet)
  {
    mesh.AddBdrTriangle(f[0], f[1], f[2], 7);
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, false);
  return mesh;
}

// A wall of separate triangles.
StoredBuild TriangleWall(const std::string &name,
                         const std::vector<std::array<Point3, 3>> &t)
{
  std::vector<double> X;
  std::vector<int> cells;
  for (const auto &v : t)
  {
    for (const auto &x : v)
    {
      cells.push_back(static_cast<int>(X.size() / 3));
      X.insert(X.end(), x.begin(), x.end());
    }
  }
  return WallBuild(name, X, cells);
}

}  // namespace

TEST_CASE("IdentificationV2 walk: T-QUAD (q3), a cracked sheet",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 19.8 (7), T-QUAD (q3): triangles with 0, 1 and 2 vertices on the crack z =
  // 0, one crossing it through a vertex on it, two lying in it (normals down and up: no
  // vertex starts, each started from its centroid's decision point). The walk never crosses
  // the crack; every point held once, an in-crack point on the + side of its stored normal.
  const double offset = 1.5 * Settings().tau;
  const std::vector<std::array<Point3, 3>> t = {
      {Point3{-12.3, 4.1, 3.2}, Point3{-8.7, 6.6, 1.1}, Point3{-10.2, 9.9, 4.4}},
      {Point3{1.3, -4.4, 0.0}, Point3{4.2, -2.1, -2.5}, Point3{2.2, -7.7, -1.9}},
      {Point3{7.7, 3.3, 0.0}, Point3{11.1, 5.5, 0.0}, Point3{9.4, 1.2, 3.6}},
      {Point3{-3.3, -9.1, 2.4}, Point3{-1.1, -6.2, -3.1}, Point3{-5.5, -4.4, 0.0}},
      {Point3{-6.6, 12.2, 0.0}, Point3{-2.2, 14.1, 0.0}, Point3{-4.4, 9.8, 0.0}},
      {Point3{-6.6, 12.2, 0.0}, Point3{-4.4, 9.8, 0.0}, Point3{-2.2, 14.1, 0.0}},
      // The review's MINOR-1 (19.8 (8)): parallel to the crack at +-1.5 tau, both normals:
      // a point whose decision point lies across the crack is extended from the walked
      // side.
      {Point3{12.1, -12.3, offset}, Point3{13.3, -8.1, offset},
       Point3{15.2, -10.4, offset}},
      {Point3{12.1, -12.3, offset}, Point3{15.2, -10.4, offset},
       Point3{13.3, -8.1, offset}},
      {Point3{12.1, -12.3, -offset}, Point3{15.2, -10.4, -offset},
       Point3{13.3, -8.1, -offset}},
      {Point3{12.1, -12.3, -offset}, Point3{13.3, -8.1, -offset},
       Point3{15.2, -10.4, -offset}}};
  HeldEntries all;
  all.builds["3d/crack"] = TriangleWall("3d/crack", t);
  std::vector<Placement> placements = {PlaceAt(0, "3d/crack", all)};
  placements[0].origin = {0.0, 0.0};
  const std::vector<std::vector<double>> expected = {
      ClosedFormLoad(all.builds.at("3d/crack"), placements[0], Cubic)};
  auto settings = Settings();
  settings.crack_attributes = {7};
  auto whole_serial = CrackedBox(false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, settings, Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>{0});
  CHECK(reference.centroid_starts == 2.0);
  CheckReference(reference, expected);
  const auto &keys = reference.records[1].vertex_values;
  const double plane = 4.0 * std::ldexp(1.0, 39);  // z = 0 on the lattice, four corners
  for (int q = 0; q < kRulePoints; q++)
  {
    CHECK(keys[kTriangleKeys * 4 + 5 + 3 * q + 2] < plane);  // the stored normal down
    CHECK(keys[kTriangleKeys * 5 + 5 + 3 * q + 2] > plane);  // up
  }
  for (int i = 6; i < 10; i++)  // extended (n toward the crack) or held; the walked side
  {
    CHECK(keys[kTriangleKeys * i + ((i % 2 == 0) ? 2 : 0)] == 127.0);
    for (int q = 0; q < kRulePoints; q++)
    {
      CHECK((keys[kTriangleKeys * i + 5 + 3 * q + 2] > plane) == (i < 8));
    }
  }
  ForEachPartition(
      CrackedBox, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, settings, Cubic, 3), reference); });
}

TEST_CASE("IdentificationV2 walk: T-QUAD (q5) and T-RANK (c), a wall at the domain's wall",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 19.8 (6), 19.9, T-QUAD (q5), T-RANK (c): triangles 1.5 nm beyond the box's
  // face x = 30 (within DELTA_OUT = 19 nm: their vertices found by the second pass), lying
  // in the face with the stored normal outward and inward, and one crossing it by 1 nm. A
  // point outside every cell is evaluated by the nearest boundary cell's polynomial
  // extended: every point counted once, the same at every rank count and partition.
  const double out = 30.0 + 1.5e-3;
  const std::vector<std::array<Point3, 3>> t = {
      {Point3{out, -3.1, 2.2}, Point3{out, 4.4, 1.1}, Point3{out, 0.5, 6.6}},
      {Point3{out, 7.7, -8.8}, Point3{out, 12.1, -4.4}, Point3{out, 9.9, -12.2}},
      {Point3{30.0, -6.1, -2.2}, Point3{30.0, -1.4, -5.1}, Point3{30.0, -3.5, 3.6}},
      {Point3{30.0, -6.1, -2.2}, Point3{30.0, -3.5, 3.6}, Point3{30.0, -1.4, -5.1}},
      {Point3{29.995, 14.1, 3.3}, Point3{30.001, 16.6, 1.2}, Point3{30.001, 12.2, 7.7}},
      // The review's MAJOR-2: 1.5 nm beyond, the centroid over the wall's vertex (30, 10,
      // 0), the medians' points over its edge z = 0: equal distances to the faces met there
      // (19.8 (6): ties by the face's canonical vertices, then the cell's key).
      {Point3{out, 13.0, 0.0}, Point3{out, 8.5, -2.0}, Point3{out, 8.5, 2.0}},
      {Point3{out, 13.0, 0.0}, Point3{out, 8.5, 2.0}, Point3{out, 8.5, -2.0}}};
  HeldEntries all;
  all.builds["3d/wall"] = TriangleWall("3d/wall", t);
  std::vector<Placement> placements = {PlaceAt(0, "3d/wall", all)};
  placements[0].origin = {0.0, 0.0};
  const std::vector<std::vector<double>> expected = {
      ClosedFormLoad(all.builds.at("3d/wall"), placements[0], Cubic)};
  auto whole_serial = Box(6, 60.0, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>{0});
  CheckReference(reference, expected);
  const auto &keys = reference.records[1].vertex_values;
  // Beyond the wall and in it outward: every point extended; in it inward: held.
  for (const int i : {0, 1, 5, 6})
  {
    CHECK(keys[kTriangleKeys * i + 2] == 127.0);
  }
  CHECK((keys[kTriangleKeys * 2 + 2] == 127.0) != (keys[kTriangleKeys * 3 + 2] == 127.0));
  CHECK(keys[kTriangleKeys * 2] + keys[kTriangleKeys * 3] == 127.0);
  // The crossing triangle (a vertex 5 nm inside, two 1 nm beyond): some points held, some
  // extended.
  CHECK(keys[kTriangleKeys * 4] > 0.0);
  CHECK(keys[kTriangleKeys * 4 + 2] > 0.0);
  ForEachPartition(
      [](bool renumbered) { return Box(6, 60.0, renumbered); }, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, Settings(), Cubic, 3), reference); });
}

namespace
{

// b by the 7-point rule with the value of each rule point given (the walk's own points).
std::vector<double> RuleLoad(const StoredBuild &build,
                             const std::function<double(const Point3 &)> &value)
{
  const auto &X = build.stored.X;
  const auto &T = build.stored.cells;
  std::vector<double> b(X.size() / 3, 0.0);
  for (std::size_t t = 0; t < T.size() / 3; t++)
  {
    PlacedTriangle triangle;
    for (int k = 0; k < 3; k++)
    {
      std::copy_n(X.begin() + 3 * T[3 * t + k], 3, triangle.vertex[k].begin());
    }
    const double area = FrameOf(triangle).area;
    const auto x = RulePointsOf(triangle);
    for (int q = 0; q < kRulePoints; q++)
    {
      const auto &rule = TriangleRule()[q];
      const double wg = rule.weight * area * value(x[q]);
      for (int k = 0; k < 3; k++)
      {
        b[T[3 * t + k]] += wg * rule.barycentric[k];
      }
    }
  }
  return b;
}

// The box's face x = 30 as a Natural truncation plane (outward normal +x).
std::vector<MirrorPlane> NaturalPlaneX30()
{
  MirrorPlane plane;
  plane.attribute = 2;
  plane.normal = {1.0, 0.0, 0.0};
  plane.offset = 30.0;
  plane.faces = 72;
  plane.status = "Natural";
  plane.box_min = {30.0, -30.0, -30.0};
  plane.box_max = {30.0, 30.0, 30.0};
  return {plane};
}

}  // namespace

TEST_CASE("IdentificationV2 walk: the mirror at a Natural truncation plane (T-RANK (c))",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 19.9 (the reader lane's review MINOR-3): 20 triangles crossing the box's
  // face x = 30 by up to 3 um. With the face a Natural truncation plane a point beyond it
  // by more than DELTA_OUT is evaluated at its mirror image (V(p) = V(sigma p)), held once
  // by the exact rule (its decision point and frame mirrored), one within DELTA_OUT
  // extended: every point counted once, the same at every rank count and partition. Without
  // the plane the points beyond DELTA_OUT go to DRIVE.
  std::mt19937_64 rng(30);
  std::vector<std::array<Point3, 3>> t(20);
  for (auto &v : t)
  {
    for (auto &x : v)
    {
      x = {Uniform(rng, 27.0, 33.0), Uniform(rng, -20.0, 20.0), Uniform(rng, -20.0, 20.0)};
    }
  }
  HeldEntries all;
  all.builds["3d/mirror"] = TriangleWall("3d/mirror", t);
  std::vector<Placement> placements = {PlaceAt(0, "3d/mirror", all)};
  placements[0].origin = {0.0, 0.0};
  const auto planes = NaturalPlaneX30();
  auto settings = Settings();
  settings.planes = &planes;
  settings.mirror_band = 3.0 * 1.9;
  settings.mirror_tolerance = 1.0e-6;
  const auto Mirrored = [&](const Point3 &x)
  {
    mfem::Vector p(3);
    p(0) = (x[0] - 30.0 > settings.delta_out) ? 60.0 - x[0] : x[0];
    p(1) = x[1];
    p(2) = x[2];
    return Cubic(p);
  };
  const std::vector<std::vector<double>> expected = {
      RuleLoad(all.builds.at("3d/mirror"), Mirrored)};
  auto whole_serial = Box(6, 60.0, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, settings, Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>{0});
  CheckReference(reference, expected);
  double mirrored = 0.0;
  for (std::size_t i = 0; i < t.size(); i++)
  {
    mirrored += std::popcount(
        static_cast<unsigned>(reference.records[1].vertex_values[kTriangleKeys * i + 3]));
  }
  CHECK(mirrored >= 20.0);
  const auto unmirrored = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(static_cast<double>(unmirrored.drive[0]) == mirrored);
  ForEachPartition(
      [](bool renumbered) { return Box(6, 60.0, renumbered); }, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, settings, Cubic, 3), reference); });
}

namespace
{

// The review's jittered box (BLOCKER-1): the device box [-30, 30]^3 um with each vertex
// moved by up to 1 um along each direction it is free in (on a face or an edge: along it),
// a function of its position alone (the renumbered copy moves alike): a rank's average of a
// vertex's copies over its cells is not the vertex.
void JitterVertex(double *x)
{
  std::uint64_t key = 0;
  for (int d = 0; d < 3; d++)
  {
    key = 31 * key + static_cast<std::uint64_t>(std::lround(x[d]));
  }
  std::mt19937_64 rng(key);
  for (int d = 0; d < 3; d++)  // along the box's faces and edges too
  {
    const bool inside = x[d] > 0.0 && x[d] < 60.0;
    x[d] += (inside ? Uniform(rng, -1.0, 1.0) : 0.0) - 30.0;
  }
}
mfem::Mesh JitteredBox(bool renumbered)
{
  const auto box =
      mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON, 60.0, 60.0, 60.0);
  return Rebuilt(box, renumbered, JitterVertex);
}

// A wall of `count` separate triangles of a fixed seed, each within 4 um of a centre in
// [-26, 26]^3 um, its orientation as drawn.
StoredBuild RandomWall(const std::string &name, unsigned seed, int count)
{
  std::mt19937_64 rng(seed);
  std::vector<double> X;
  std::vector<int> cells;
  for (int t = 0; t < count; t++)
  {
    const Point3 c = {Uniform(rng, -26.0, 26.0), Uniform(rng, -26.0, 26.0),
                      Uniform(rng, -26.0, 26.0)};
    for (int k = 0; k < 3; k++)
    {
      for (int d = 0; d < 3; d++)
      {
        X.push_back(c[d] + Uniform(rng, -4.0, 4.0));
      }
      cells.push_back(3 * t + k);
    }
  }
  return WallBuild(name, X, cells);
}

}  // namespace

TEST_CASE("IdentificationV2 walk: the review's jittered box, with and without Nodes",
          "[identificationv2][Serial][Parallel]")
{
  // BLOCKER-1 of the code review (ruling P7-R47): three walls of 100 separate triangles in
  // the jittered box; a cubic in H1 of order 3; every point held once; at every rank count
  // and partition, on the mesh as made and with Nodes, the holders and the linear field's b
  // bit-equal to the 1-process reference.
  HeldEntries all;
  std::vector<Placement> placements;
  std::vector<std::vector<double>> expected;
  // And the tie at the wall (MAJOR-2) on jittered coordinates: over EACH vertex V inside
  // the face x = 30, two triangles 1.5 nm beyond it, both normals, their centroid over V:
  // the faces met at V tie exactly; the tie rule reads their corners, the same bits
  // everywhere.
  auto whole_serial = JitteredBox(false);
  const double out = 30.0 + 1.5e-3;
  std::vector<std::array<Point3, 3>> ties;
  for (int v = 0; v < whole_serial.GetNV(); v++)
  {
    const double *V = whole_serial.GetVertex(v);
    if (V[0] == 30.0 && std::abs(V[1]) < 29.0 && std::abs(V[2]) < 29.0)
    {
      const Point3 a = {out, V[1] + 3.0, V[2]}, b = {out, V[1] - 1.5, V[2] - 2.0},
                   c = {out, V[1] - 1.5, V[2] + 2.0};
      ties.push_back({a, b, c});
      ties.push_back({a, c, b});
    }
  }
  REQUIRE(ties.size() == 50);
  all.builds["3d/jittered-tie"] = TriangleWall("3d/jittered-tie", ties);
  placements.push_back(PlaceAt(30, "3d/jittered-tie", all));
  placements.back().origin = {0.0, 0.0};
  expected.push_back(
      ClosedFormLoad(all.builds.at("3d/jittered-tie"), placements.back(), Cubic));
  for (const unsigned seed : {31u, 32u, 33u})
  {
    const auto name = "3d/jittered-" + std::to_string(seed);
    all.builds[name] = RandomWall(name, seed, 100);
    placements.push_back(PlaceAt(seed, name, all));
    placements.back().origin = {0.0, 0.0};
    expected.push_back(ClosedFormLoad(all.builds.at(name), placements.back(), Cubic));
  }
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>(placements.size(), 0));
  CheckReference(reference, expected);
  ForEachPartition(
      JitteredBox, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, Settings(), Cubic, 3), reference); });
}

namespace
{

// THE ROTATED BOX (the re-review's MINOR-1, ruling P7-R58): the jittered box turned by
// Rz(0.23) Ry(0.61) Rx(0.37) and shifted by (0.31, -0.17, 0.23) um: every coordinate a full
// mantissa, its six walls planes. Tilt()'s column d is the image of the axis d.
using Matrix3 = std::array<std::array<double, 3>, 3>;
Matrix3 Tilt()
{
  const auto turn = [](int axis, double angle)
  {
    Matrix3 m{};
    const int i = (axis + 1) % 3, j = (axis + 2) % 3;
    m[axis][axis] = 1.0;
    m[i][i] = m[j][j] = std::cos(angle);
    m[i][j] = -std::sin(angle);
    m[j][i] = std::sin(angle);
    return m;
  };
  const auto times = [](const Matrix3 &p, const Matrix3 &q)
  {
    Matrix3 r{};
    for (int i = 0; i < 3; i++)
    {
      for (int j = 0; j < 3; j++)
      {
        for (int k = 0; k < 3; k++)
        {
          r[i][j] += p[i][k] * q[k][j];
        }
      }
    }
    return r;
  };
  return times(turn(2, 0.23), times(turn(1, 0.61), turn(0, 0.37)));
}
void RotatedVertex(double *x)
{
  JitterVertex(x);
  const auto R = Tilt();
  const Point3 y = {x[0], x[1], x[2]}, shift = {0.31, -0.17, 0.23};
  for (int i = 0; i < 3; i++)
  {
    x[i] = shift[i] + (R[i][0] * y[0] + R[i][1] * y[1] + R[i][2] * y[2]);
  }
}
mfem::Mesh RotatedBox(bool renumbered)
{
  const auto box =
      mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON, 60.0, 60.0, 60.0);
  return Rebuilt(box, renumbered, RotatedVertex);
}
// Over each vertex V inside one of the rotated box's six walls (25 a wall), two triangles
// (both windings) in the plane 2e-3 R beyond V along the wall's outward normal (R = 1.9 um,
// Settings), their centroid over V: the boundary faces met at V tie to round-off.
StoredBuild RotatedTieWall(const std::string &name)
{
  const auto box =
      mfem::Mesh::MakeCartesian3D(6, 6, 6, mfem::Element::TETRAHEDRON, 60.0, 60.0, 60.0);
  const auto R = Tilt();
  const double out = 2.0e-3 * 1.9;
  std::vector<std::array<Point3, 3>> ties;
  for (int v = 0; v < box.GetNV(); v++)
  {
    double V[3];
    std::copy_n(box.GetVertex(v), 3, V);
    const auto on = [&](int d) { return V[d] == 0.0 || V[d] == 60.0; };
    if (on(0) + on(1) + on(2) != 1)
    {
      continue;
    }
    const int w = on(0) ? 0 : (on(1) ? 1 : 2), a = (w + 1) % 3, b = (w + 2) % 3;
    const double side = (V[w] == 0.0) ? -1.0 : 1.0;
    RotatedVertex(V);
    const auto at = [&](double s, double t)
    {
      Point3 p;
      for (int i = 0; i < 3; i++)
      {
        p[i] = V[i] + out * side * R[i][w] + s * R[i][a] + t * R[i][b];
      }
      return p;
    };
    const Point3 p = at(3.0, 0.0), q = at(-1.5, -2.0), r = at(-1.5, 2.0);
    ties.push_back({p, q, r});
    ties.push_back({p, r, q});
  }
  REQUIRE(ties.size() == 300);
  return TriangleWall(name, ties);
}

}  // namespace

TEST_CASE("IdentificationV2 walk: nearest-face ties on a rotated box with Nodes",
          "[identificationv2][Serial][Parallel]")
{
  // The re-review's MINOR-1 (ruling P7-R58): 300 triangles 2e-3 R beyond the rotated box's
  // walls, centred over every vertex inside a wall: the tie rule reads the faces' corners
  // (their distance and keys), the walk's vertex read, the same bits on every rank; at
  // every rank count and partition, with and without Nodes, bit-equal to the 1-process
  // reference.
  HeldEntries all;
  all.builds["3d/rotated-tie"] = RotatedTieWall("3d/rotated-tie");
  std::vector<Placement> placements = {PlaceAt(0, "3d/rotated-tie", all)};
  placements[0].origin = {0.0, 0.0};
  const std::vector<std::vector<double>> expected = {
      ClosedFormLoad(all.builds.at("3d/rotated-tie"), placements[0], Cubic)};
  auto whole_serial = RotatedBox(false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunWalk(whole, placements, all, Settings(), Cubic, 3);
  CHECK(reference.drive == std::vector<std::int64_t>{0});
  CheckReference(reference, expected);
  ForEachPartition(
      RotatedBox, [&](mfem::ParMesh &mesh)
      { CompareWalk(RunWalk(mesh, placements, all, Settings(), Cubic, 3), reference); });
}

namespace
{

// Per vertex (its coordinates rounded to 1 pm) the bit patterns of the coordinates the walk
// reads (WalkVertex), gathered from every rank on the root (the others: empty).
using VertexBits =
    std::map<std::array<std::int64_t, 3>, std::set<std::array<std::uint64_t, 3>>>;
VertexBits GatheredVertexBits(const mfem::ParMesh &mesh)
{
  MPI_Comm comm = mesh.GetComm();
  std::vector<double> mine;
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    const auto x = WalkVertex(mesh, v);
    mine.insert(mine.end(), x.begin(), x.end());
  }
  const int np = Mpi::Size(comm), n = static_cast<int>(mine.size());
  std::vector<int> counts(np, 0), displs(np + 1, 0);
  MPI_Gather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  for (int r = 0; r < np; r++)
  {
    displs[r + 1] = displs[r] + counts[r];
  }
  std::vector<double> all(displs[np]);
  MPI_Gatherv(mine.data(), n, MPI_DOUBLE, all.data(), counts.data(), displs.data(),
              MPI_DOUBLE, 0, comm);
  VertexBits bits;
  for (std::size_t i = 0; i + 3 <= all.size(); i += 3)
  {
    bits[{std::llround(all[i] * 1e6), std::llround(all[i + 1] * 1e6),
          std::llround(all[i + 2] * 1e6)}]
        .insert({std::bit_cast<std::uint64_t>(all[i]),
                 std::bit_cast<std::uint64_t>(all[i + 1]),
                 std::bit_cast<std::uint64_t>(all[i + 2])});
  }
  return bits;
}

// The face-neighbour corners the walk reads (FaceNeighbourCorners) against each owner's own
// corners (WalkVertex) of the cells it sends: the corner coordinates differing, all ranks.
std::int64_t GhostCornersDiffering(mfem::ParMesh &mesh)
{
  MPI_Comm comm = mesh.GetComm();
  const auto ghost = FaceNeighbourCorners(mesh);
  const int nfn = mesh.GetNFaceNeighbors();
  std::vector<std::vector<double>> send(nfn), receive(nfn);
  std::vector<MPI_Request> requests(2 * nfn);
  mfem::Array<int> v;
  for (int fn = 0; fn < nfn; fn++)
  {
    for (int i = 0; i < mesh.send_face_nbr_elements.RowSize(fn); i++)
    {
      mesh.GetElementVertices(mesh.send_face_nbr_elements.GetRow(fn)[i], v);
      for (int k = 0; k < 4; k++)
      {
        const auto x = WalkVertex(mesh, v[k]);
        send[fn].insert(send[fn].end(), x.begin(), x.end());
      }
    }
    const int rank = mesh.GetFaceNbrRank(fn);
    receive[fn].resize(
        12 * (mesh.face_nbr_elements_offset[fn + 1] - mesh.face_nbr_elements_offset[fn]));
    MPI_Isend(send[fn].data(), static_cast<int>(send[fn].size()), MPI_DOUBLE, rank, 0, comm,
              &requests[2 * fn]);
    MPI_Irecv(receive[fn].data(), static_cast<int>(receive[fn].size()), MPI_DOUBLE, rank, 0,
              comm, &requests[2 * fn + 1]);
  }
  MPI_Waitall(2 * nfn, requests.data(), MPI_STATUSES_IGNORE);
  std::int64_t differing = 0;
  for (int fn = 0; fn < nfn; fn++)
  {
    const int first = mesh.face_nbr_elements_offset[fn];
    for (std::size_t j = 0; j < receive[fn].size(); j++)
    {
      const double x = ghost[first + j / 12][(j % 12) / 3][j % 3];
      differing +=
          std::bit_cast<std::uint64_t>(x) != std::bit_cast<std::uint64_t>(receive[fn][j]);
    }
  }
  Mpi::GlobalSum(1, &differing, comm);
  return differing;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 walk: the walk's vertex coordinates, the same bits on every rank",
    "[identificationv2][Serial][Parallel]")
{
  // Ruling P7-R47 (BLOCKER-1): on the jittered box as made and with Nodes, and with Nodes
  // after a parallel nonconforming refinement, in the five partitions: a vertex's
  // coordinates gathered from every rank that holds it are the same bits, the 1-process
  // mesh's; every face-neighbour cell's corners are its owner's.
  for (const bool refined : {false, true})
  {
    CAPTURE(refined);
    const auto Make = [refined](bool renumbered)
    {
      auto mesh = JitteredBox(renumbered);
      if (refined)
      {
        mesh.EnsureNCMesh(true);
      }
      return mesh;
    };
    auto serial = Make(false);
    serial.EnsureNodes();
    mfem::ParMesh whole(MPI_COMM_SELF, serial);
    if (refined)
    {
      RefineHalf(whole);
    }
    const auto reference = GatheredVertexBits(whole);
    ForEachPartition(
        Make,
        [&](mfem::ParMesh &mesh)
        {
          if (refined)
          {
            RefineHalf(mesh);
          }
          const auto bits = GatheredVertexBits(mesh);
          CHECK(GhostCornersDiffering(mesh) == 0);
          std::int64_t differing = 0, unlike = 0;
          for (const auto &[key, patterns] : bits)
          {
            differing += (patterns.size() > 1);
            const auto it = reference.find(key);
            unlike += (it == reference.end() || it->second != patterns);
          }
          CHECK(differing == 0);
          CHECK(unlike == 0);
          CHECK((!Mpi::Root(MPI_COMM_WORLD) || bits.size() == reference.size()));
        },
        refined ? std::vector<bool>{true} : std::vector<bool>{false, true});
  }
}

TEST_CASE("IdentificationV2 walk: ExtendedReference stops on discontinuous Nodes",
          "[identificationv2][Serial]")
{
  // The re-review's MINOR-2 (ruling P7-R58): a periodic tetrahedral box (periodic in x;
  // MakePeriodic gives it discontinuous Nodes of order 1) would have its straight cell's
  // corners read from MFEM's vertex array: stopped by name. With continuous Nodes the same
  // cell extends as before: a point past its corner 0, away from its centroid.
  auto tets =
      mfem::Mesh::MakeCartesian3D(3, 3, 3, mfem::Element::TETRAHEDRON, 3.0, 3.0, 3.0);
  mfem::Vector shift(3);
  shift = 0.0;
  shift(0) = 3.0;
  auto periodic = mfem::Mesh::MakePeriodic(tets, tets.CreatePeriodicVertexMapping({shift}));
  REQUIRE(periodic.GetNodes()->FESpace()->IsDGSpace());
  REQUIRE(periodic.GetNodes()->FESpace()->GetMaxElementOrder() == 1);
  mfem::ParMesh periodic_mesh(MPI_COMM_SELF, periodic);
  CHECK_THROWS_WITH(
      ExtendedReference(periodic_mesh, 0, {0.5, 0.5, 0.5}),
      Catch::Matchers::ContainsSubstring("ExtendedReference reads continuous Nodes only"));
  tets.EnsureNodes();
  mfem::ParMesh continuous(MPI_COMM_SELF, tets);
  const int *v = continuous.GetElement(0)->GetVertices();
  std::array<Point3, 4> c;
  for (int k = 0; k < 4; k++)
  {
    c[k] = WalkVertex(continuous, v[k]);
  }
  std::array<double, 3> point;
  for (int d = 0; d < 3; d++)
  {
    point[d] = c[0][d] - 0.01 * ((c[0][d] + c[1][d] + c[2][d] + c[3][d]) / 4.0 - c[0][d]);
  }
  const auto ip = ExtendedReference(continuous, 0, point);
  for (const double r : {ip.x, ip.y, ip.z})
  {
    CHECK(std::abs(r + 0.0025) <= 1.0e-12);  // the centroid's 1/4 times -0.01
  }
}

namespace
{

// A CROP'S FIELD (G3): per cell V = sum c_m l0^a l1^b l2^c over a + b + c <= p (drive3.py's
// fields.monomials order), l the barycentrics of the cell's corners in their order (MFEM's
// reference coordinates: l0 = 1 - x - y - z); the cell's crop index is its attribute - 1.
class CropCoefficient : public mfem::Coefficient
{
public:
  CropCoefficient(std::vector<double> c, int p_) : coefficients(std::move(c)), p(p_)
  {
    m = (p + 1) * (p + 2) * (p + 3) / 6;
  }
  double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override
  {
    const double l[3] = {1.0 - ip.x - ip.y - ip.z, ip.x, ip.y};
    const double *c = coefficients.data() + static_cast<std::size_t>(m) * (T.Attribute - 1);
    double v = 0.0;
    int i = 0;
    for (int a = 0; a <= p; a++)
    {
      for (int b = 0; a + b <= p; b++)
      {
        for (int k = 0; a + b + k <= p; k++)
        {
          v += c[i++] * std::pow(l[0], a) * std::pow(l[1], b) * std::pow(l[2], k);
        }
      }
    }
    return v;
  }

private:
  std::vector<double> coefficients;
  int p, m;
};

// The crop's cells as a mesh: the corners merged by their exact coordinates, each cell's
// corners in the crop's order, its attribute its index + 1.
mfem::Mesh CropMesh(const std::vector<double> &corners)
{
  const std::size_t nc = corners.size() / 12;
  std::map<std::array<double, 3>, int> index;
  std::vector<int> cell(4 * nc);
  for (std::size_t i = 0; i < 4 * nc; i++)
  {
    const std::array<double, 3> x = {corners[3 * i], corners[3 * i + 1],
                                     corners[3 * i + 2]};
    cell[i] = index.try_emplace(x, static_cast<int>(index.size())).first->second;
  }
  mfem::Mesh mesh(3, static_cast<int>(index.size()), static_cast<int>(nc));
  std::vector<std::array<double, 3>> vertex(index.size());
  for (const auto &[x, v] : index)
  {
    vertex[v] = x;
  }
  for (const auto &x : vertex)
  {
    mesh.AddVertex(x[0], x[1], x[2]);
  }
  for (std::size_t e = 0; e < nc; e++)
  {
    mesh.AddTet(cell.data() + 4 * e, static_cast<int>(e) + 1);
  }
  mesh.FinalizeTopology();
  mesh.Finalize(false, false);
  return mesh;
}

// G9's BLOCK (the review's MAJOR-1; PALACE_IDV2_P7W_BLOCK): every member's wall walked and
// projected in ONE call, the members cut into owner blocks by work as a run's are; each
// rank holds its block's entries only. The root writes block.npy: the triangles, seconds to
// locate, walk and project (the largest over the ranks), then per rank its block's
// triangles, its held points, its peak resident MB before the call and after it.
void BatteryBlock(mfem::ParMesh &mesh, const std::map<std::string, npy::NpyArray> &walls,
                  std::span<const mfem::ParGridFunction *const> fields, const fs::path &out)
{
  MPI_Comm comm = mesh.GetComm();
  std::vector<std::int64_t> work;
  for (std::size_t k = 0; walls.contains("T" + std::to_string(k)); k++)
  {
    work.push_back(npy::Int32Values(walls.at("T" + std::to_string(k))).size() / 3);
  }
  const auto rank_of = OwnerBlocks(work, Mpi::Size(comm));
  HeldEntries held;
  std::vector<Placement> block;
  double mine[4] = {0.0, 0.0, 0.0, 0.0}, seconds[3];
  for (std::size_t k = 0; k < work.size(); k++)
  {
    if (rank_of[k] == Mpi::Rank(comm))
    {
      const auto name = "3d/member" + std::to_string(k);
      const auto T = npy::Int32Values(walls.at("T" + std::to_string(k)));
      held.builds[name] =
          WallBuild(name, npy::Float64Values(walls.at("X" + std::to_string(k))),
                    std::vector<int>(T.begin(), T.end()));
      block.push_back(PlaceAt(static_cast<std::int64_t>(k), name, held));
      block.back().origin = {0.0, 0.0};
      mine[0] += static_cast<double>(work[k]);
    }
  }
  const auto Resident = []
  {
    rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    return usage.ru_maxrss / 1024.0;
  };
  mine[2] = Resident();
  Mpi::Barrier(comm);
  double t0 = MPI_Wtime();
  const auto located = LocatePlacedWalls(mesh, block, held, 1.0, Settings().delta_out);
  seconds[0] = MPI_Wtime() - t0;
  t0 = MPI_Wtime();
  const auto walked = WalkPlacedWalls(mesh, block, held, located, Settings());
  seconds[1] = MPI_Wtime() - t0;
  t0 = MPI_Wtime();
  [[maybe_unused]] const auto b = ProjectPlacedWalls(walked, block, held, fields, comm);
  seconds[2] = MPI_Wtime() - t0;
  mine[1] = static_cast<double>(walked.held_points.size());
  mine[3] = Resident();
  Mpi::GlobalMax(3, seconds, comm);
  for (const auto &w : walked.triangles)
  {
    CHECK(w.doubled == 0);
  }
  std::vector<double> ranks(4 * Mpi::Size(comm));
  MPI_Gather(mine, 4, MPI_DOUBLE, ranks.data(), 4, MPI_DOUBLE, 0, comm);
  if (Mpi::Root(comm))
  {
    std::vector<double> row = {0.0, seconds[0], seconds[1], seconds[2]};
    for (const auto w : work)
    {
      row[0] += static_cast<double>(w);
    }
    row.insert(row.end(), ranks.begin(), ranks.end());
    npy::WriteNpy(out / "block.npy", npy::Float64Array({row.size()}, row));
  }
}

}  // namespace

TEST_CASE("IdentificationV2 walk: the battery on round 6's crops (G3, G9)",
          "[identificationv2][Serial][Parallel]")
{
  // Lane idv2-p7w's G3 and G9, skipped without PALACE_IDV2_P7W_BATTERY (a directory of
  // p7w_g3_export.py): a crop of round 6 (ParaView's Float32 field, ruling P7-R13) as the
  // device mesh, V written into H1 of the crop's order from each cell's fitted polynomial,
  // each member's placed wall walked and projected alone (METIS at the stream's ranks).
  // The root writes per member b<k>.npy (binary64) and stats.npy: per member its index,
  // drive count, triangles, seconds to locate, walk and project (the largest over the
  // ranks) and the largest peak resident size over the ranks (MB).
  const char *dir = std::getenv("PALACE_IDV2_P7W_BATTERY");
  if (!dir)
  {
    SKIP("PALACE_IDV2_P7W_BATTERY is not set");
  }
  const fs::path in(dir);
  const auto crop = npy::ReadNpz(in / "crop.npz");
  const auto walls = npy::ReadNpz(in / "walls.npz");
  const int p = npy::Int32Values(crop.at("p"))[0];
  auto serial = CropMesh(npy::Float64Values(crop.at("corners")));
  // ONE serial grid function distributed by the METIS partition (lane note N9): every rank
  // count reads the same dofs.
  std::unique_ptr<int[]> partition(serial.GeneratePartitioning(Mpi::Size(MPI_COMM_WORLD)));
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial, partition.get());
  CropCoefficient coefficient(npy::Float64Values(crop.at("cV")), p);
  mfem::H1_FECollection fec(p, 3);
  mfem::FiniteElementSpace serial_fes(&serial, &fec);
  mfem::GridFunction serial_u(&serial_fes);
  serial_u.ProjectCoefficient(coefficient);
  mfem::ParGridFunction u(&mesh, &serial_u, partition.get());
  const mfem::ParGridFunction *fields[] = {&u};
  const fs::path out = in / ("product-np" + std::to_string(Mpi::Size(MPI_COMM_WORLD)));
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    fs::create_directories(out);
  }
  if (std::getenv("PALACE_IDV2_P7W_BLOCK"))
  {
    BatteryBlock(mesh, walls, fields, out);
    return;
  }
  std::vector<double> stats;
  for (std::size_t k = 0; walls.contains("X" + std::to_string(k)); k++)
  {
    const auto X = npy::Float64Values(walls.at("X" + std::to_string(k)));
    const auto T = npy::Int32Values(walls.at("T" + std::to_string(k)));
    HeldEntries held;
    held.builds["3d/member"] =
        WallBuild("3d/member", X, std::vector<int>(T.begin(), T.end()));
    std::vector<Placement> block;
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      block.push_back(PlaceAt(static_cast<std::int64_t>(k), "3d/member", held));
      block[0].origin = {0.0, 0.0};
    }
    double seconds[3];
    double t0 = MPI_Wtime();
    const auto located = LocatePlacedWalls(mesh, block, held, 1.0, Settings().delta_out);
    seconds[0] = MPI_Wtime() - t0;
    t0 = MPI_Wtime();
    const auto walked = WalkPlacedWalls(mesh, block, held, located, Settings());
    seconds[1] = MPI_Wtime() - t0;
    t0 = MPI_Wtime();
    const auto b = ProjectPlacedWalls(walked, block, held, fields, MPI_COMM_WORLD);
    seconds[2] = MPI_Wtime() - t0;
    Mpi::GlobalMax(3, seconds, MPI_COMM_WORLD);
    rusage usage;
    getrusage(RUSAGE_SELF, &usage);
    double rss = usage.ru_maxrss / 1024.0;
    Mpi::GlobalMax(1, &rss, MPI_COMM_WORLD);
    if (Mpi::Root(MPI_COMM_WORLD))
    {
      CHECK(walked.triangles.size() == T.size() / 3);
      for (const auto &w : walked.triangles)
      {
        CHECK(w.doubled == 0);
      }
      npy::WriteNpy(out / ("b" + std::to_string(k) + ".npy"),
                    npy::Float64Array({b[0][0].size()}, b[0][0]));
      stats.insert(stats.end(), {double(k), double(walked.drive[0]), double(T.size() / 3),
                                 seconds[0], seconds[1], seconds[2], rss});
    }
  }
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    npy::WriteNpy(out / "stats.npy", npy::Float64Array({stats.size() / 7, 7}, stats));
  }
}

TEST_CASE("IdentificationV2 walk: the visits kept for the Maxwell line pieces (WM-R2 QM3)",
          "[identificationv2][Serial][Parallel]")
{
  // Lane idv2-wire-mx, commit MX1: with record_visits the walk keeps the cells each placed
  // triangle visited and nothing else moves (the electrostatic walk bit-equal); each cell
  // holding a rule point of a triangle is one of its visits; the visits over the ranks are
  // the serial walk's in every partition (a cell is visited by the rank that owns it).
  HeldEntries all;
  const auto placements = NonconformingWalls(all);
  const auto Key = [](const WalkVisit &v) { return std::tie(v.owner, v.triangle); };
  const auto Walk = [&](mfem::ParMesh &mesh)
  {
    MPI_Comm comm = mesh.GetComm();
    std::vector<std::int64_t> work;
    for (const auto &p : placements)
    {
      work.push_back(
          static_cast<std::int64_t>(all.builds.at(p.build).stored.cells.size() / 3));
    }
    const auto rank_of = OwnerBlocks(work, Mpi::Size(comm));
    std::vector<Placement> block;
    HeldEntries held;
    for (std::size_t i = 0; i < placements.size(); i++)
    {
      if (rank_of[i] == Mpi::Rank(comm))
      {
        block.push_back(placements[i]);
        held.builds.insert(*all.builds.find(placements[i].build));
      }
    }
    auto settings = Settings();
    const auto walls = LocatePlacedWalls(mesh, block, held, 1.0, settings.delta_out);
    const auto off = WalkPlacedWalls(mesh, block, held, walls, settings);
    settings.record_visits = true;
    const auto on = WalkPlacedWalls(mesh, block, held, walls, settings);
    CHECK(off.visits.empty());
    CHECK(on.offsets == off.offsets);
    CHECK(on.drive == off.drive);
    CHECK(on.centroid_starts == off.centroid_starts);
    REQUIRE(on.triangles.size() == off.triangles.size());
    for (std::size_t t = 0; t < on.triangles.size(); t++)
    {
      const auto &a = on.triangles[t], &b = off.triangles[t];
      CHECK(std::tie(a.held, a.doubled, a.extended, a.mirrored) ==
            std::tie(b.held, b.doubled, b.extended, b.mirrored));
      CHECK(std::bit_cast<std::uint64_t>(a.area) == std::bit_cast<std::uint64_t>(b.area));
    }
    REQUIRE(on.held_points.size() == off.held_points.size());
    for (std::size_t i = 0; i < on.held_points.size(); i++)
    {
      const auto &a = on.held_points[i], &b = off.held_points[i];
      CHECK(std::tie(a.owner, a.triangle, a.q, a.element) ==
            std::tie(b.owner, b.triangle, b.q, b.element));
      for (int d = 0; d < 3; d++)
      {
        CHECK(std::bit_cast<std::uint64_t>(a.reference[d]) ==
              std::bit_cast<std::uint64_t>(b.reference[d]));
      }
      CHECK(std::bit_cast<std::uint64_t>(a.area) == std::bit_cast<std::uint64_t>(b.area));
      WalkVisit v;
      v.owner = a.owner;
      v.triangle = a.triangle;
      const auto at = std::lower_bound(on.visits.begin(), on.visits.end(), v,
                                       [&](const WalkVisit &x, const WalkVisit &y)
                                       { return Key(x) < Key(y); });
      REQUIRE((at != on.visits.end() && Key(*at) == Key(v)));
      CHECK(std::binary_search(at->elements.begin(), at->elements.end(), a.element));
    }
    double cells = 0.0;
    for (std::size_t i = 0; i < on.visits.size(); i++)
    {
      const auto &e = on.visits[i].elements;
      CHECK((i == 0 || Key(on.visits[i - 1]) < Key(on.visits[i])));
      CHECK(!e.empty());
      CHECK(std::adjacent_find(e.begin(), e.end(), std::greater_equal<int>()) == e.end());
      CHECK((e.front() >= 0 && e.back() < mesh.GetNE()));
      cells += static_cast<double>(e.size());
    }
    // The count over the ranks, formed in double and tested against its type.
    double count = cells;
    Mpi::GlobalSum(1, &count, comm);
    REQUIRE(count == std::floor(count));
    REQUIRE(count < 9.007199254740992e15);
    return static_cast<std::int64_t>(count);
  };
  auto whole_serial = NonconformingBox();
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = Walk(whole);
  CHECK(reference > 0);
  ForEachPartition([](bool) { return NonconformingBox(); },
                   [&](mfem::ParMesh &mesh) { CHECK(Walk(mesh) == reference); });
}
