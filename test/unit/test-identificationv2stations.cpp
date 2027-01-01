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
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wallscensus.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

using namespace palace;
using namespace palace::identv2;
using json = nlohmann::json;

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

namespace
{
// A closed square wall of half-width a in the section frame as the builder draws it
// (sections2d drive.perimeter_xy: counterclockwise from (-a, -a)), its knots at perimeter
// coordinates `s` (ascending in [0, 8a)), each knot's group: `contacts` = (s0, s1, group).
struct SectionWall
{
  std::vector<double> xy, s;
  std::vector<int> group;
};
std::array<double, 2> PerimeterPoint(double a, double s)
{
  s = std::fmod(s, 8.0 * a);
  if (s < 2.0 * a)
  {
    return {-a + s, -a};
  }
  if (s < 4.0 * a)
  {
    return {a, -a + (s - 2.0 * a)};
  }
  if (s < 6.0 * a)
  {
    return {a - (s - 4.0 * a), a};
  }
  return {-a, a - (s - 6.0 * a)};
}
SectionWall SquareWall(double a, int per_side,
                       const std::vector<std::array<double, 3>> &contacts)
{
  std::set<double> s;
  for (int k = 0; k < 4 * per_side; k++)
  {
    s.insert(2.0 * a * k / per_side);
  }
  for (const auto &c : contacts)
  {
    s.insert(c[0]);
    s.insert(c[1]);
  }
  SectionWall w;
  for (const double x : s)
  {
    const auto p = PerimeterPoint(a, x);
    w.xy.insert(w.xy.end(), p.begin(), p.end());
    w.s.push_back(x);
    int g = -1;
    for (const auto &c : contacts)
    {
      g = (x >= c[0] && x <= c[1]) ? static_cast<int>(c[2]) : g;
    }
    w.group.push_back(g);
  }
  return w;
}
}  // namespace

TEST_CASE("IdentificationV2 stations: a section wall's sub-segments and seeds",
          "[identificationv2][Serial]")
{
  // a = 3 um, 6 knots a side; the own film on the right side (y in [0, 0.1]: s in [9, 9.1],
  // group 1) and a ground film on the left side (s in [20.9, 21], group 0). Breaks: the 4
  // corners and the 4 ends of the 2 contact runs: 8 sub-segments, each straight, t from 0
  // to 1 ascending, its inward normal toward the square's inside.
  const double a = 3.0;
  const auto w = SquareWall(a, 6, {{9.0, 9.1, 1.0}, {20.9, 21.0, 0.0}});
  const auto subs = WallSubSegments(w.xy, w.group);
  REQUIRE(subs.size() == 8);
  const std::size_t n = w.group.size();
  std::size_t total = 0;
  for (const auto &s : subs)
  {
    total += s.segments;
    REQUIRE(s.t.size() == s.segments + 1);
    CHECK(s.t.front() == 0.0);
    CHECK(s.t.back() == 1.0);
    for (std::size_t j = 1; j < s.t.size(); j++)
    {
      CHECK(s.t[j] > s.t[j - 1]);
    }
    const std::size_t first = s.first, last = (s.first + s.segments) % n;
    const double mx = 0.5 * (w.xy[2 * first] + w.xy[2 * last]),
                 my = 0.5 * (w.xy[2 * first + 1] + w.xy[2 * last + 1]);
    CHECK(s.inward[0] * (0.0 - mx) + s.inward[1] * (0.0 - my) > 0.0);
    CHECK(std::abs(std::hypot(s.inward[0], s.inward[1]) - 1.0) <= 1.0e-15);
  }
  CHECK(total == n);
  // The placement (design note 7.3): a station at (5, 2, 0.5) with tangent +x, the metal on
  // its left (n = +y), s_z = -1 (a mirrored substrate side): the knot (x, y) goes to (5, 2
  // + x, 0.5 - y) x 2 (the length scale).
  Station st;
  st.point = {5.0, 2.0, 0.5};
  st.tangent = {1.0, 0.0, 0.0};
  const auto f = FrameOfStation(st, 1, -1);
  const double knot[2] = {1.5, -0.25};
  CHECK(PlacedKnot(f, knot, 2.0) == std::array<double, 3>{10.0, 7.0, 1.5});
  CHECK(FrameOfStation(st, -1, 1).normal == std::array<double, 3>{-0.0, -1.0, 0.0});
  CHECK_THROWS(FrameOfStation(st, 0, 1));
  const auto seeds = SubSegmentSeeds({0, 0, 0}, {4, 0, 0}, {0, 1, 0}, 0.5);
  CHECK(seeds[0] == std::array<double, 3>{1.0, 1.0, 0.0});
  CHECK(seeds[1] == std::array<double, 3>{3.0, 1.0, 0.0});
  // A wall with a zero-length segment or under three knots is refused.
  CHECK_THROWS(WallSubSegments(std::vector<double>{0, 0, 1, 0}, std::vector<int>{-1, -1}));
  CHECK_THROWS(WallSubSegments(std::vector<double>{0, 0, 1, 0, 1, 0, 0, 1},
                               std::vector<int>{-1, -1, -1, -1}));
}

TEST_CASE(
    "IdentificationV2 stations: the exact clip of a sub-segment by two cells of a face",
    "[identificationv2][Serial]")
{
  // Two tetrahedra sharing the face {(0,0,0), (8,0,0), (0,8,0)} (z = 0) on the lattice; a
  // segment from (1, 1, -4) to (1, 1, 4) crosses it at t = 1/2: the lower cell holds [t,
  // ...] up to its own top, the upper from the same t: THE SAME BITS; a segment in the
  // shared face's plane is held by exactly one of them (the perturbed sign along the
  // frame).
  const Lattice3 a = {0, 0, 0}, b = {8, 0, 0}, c = {0, 8, 0}, up = {0, 0, 8},
                 dn = {0, 0, -8};
  const LatticeCell lower =
      LatticeCellOf({a, b, c, dn}, {nullptr, nullptr, nullptr, nullptr});
  const LatticeCell upper =
      LatticeCellOf({a, b, c, up}, {nullptr, nullptr, nullptr, nullptr});
  const Lattice3 q0 = {1, 1, -4}, q1 = {1, 1, 4};
  const std::array<Lattice3, 3> frame = {Lattice3{0, 0, 1}, Lattice3{1, 0, 0},
                                         Lattice3{0, 1, 0}};
  const auto lo = ClipSegment(lower, q0, q1, frame), hi = ClipSegment(upper, q0, q1, frame);
  REQUIRE(lo.held);
  REQUIRE(hi.held);
  CHECK(lo.t1 == hi.t0);
  CHECK(lo.t1 == 0.5);
  CHECK(lo.t0 == 0.0);  // (1, 1, -4) lies inside the lower cell: no cut there
  CHECK(hi.t1 == 1.0);  // nor (1, 1, 4) in the upper
  // In the plane z = 0: the frame's +z decides for the upper cell, -z for the lower.
  const Lattice3 f0 = {1, 1, 0}, f1 = {5, 1, 0};
  CHECK(ClipSegment(upper, f0, f1, frame).held);
  CHECK(!ClipSegment(lower, f0, f1, frame).held);
  const std::array<Lattice3, 3> down = {Lattice3{0, 0, -1}, Lattice3{1, 0, 0},
                                        Lattice3{0, 1, 0}};
  CHECK(!ClipSegment(upper, f0, f1, down).held);
  CHECK(ClipSegment(lower, f0, f1, down).held);
  // A segment that only touches the cell at an end point is held by none.
  CHECK(!ClipSegment(upper, Lattice3{1, 1, -4}, Lattice3{1, 1, 0}, frame).held);
  // A degenerate cell (four coplanar corners) holds nothing.
  const LatticeCell flat =
      LatticeCellOf({a, b, c, Lattice3{8, 8, 0}}, {nullptr, nullptr, nullptr, nullptr});
  CHECK(!ClipSegment(flat, f0, f1, frame).held);
}

TEST_CASE("IdentificationV2 stations: the per-piece form is exact for a degree-p trace",
          "[identificationv2][Serial]")
{
  // A sub-segment of 6 um with knots at t = 0, 0.2, 0.5, 1 (three wall segments) and two
  // pieces [0, 0.35], [0.35, 1]; g(t) = a degree-p polynomial: the load against its closed
  // form (the exact integrals of the hats times g, by an 8-point rule a segment) to 1e-14;
  // the p + 1 parameters lie strictly inside the piece; the interpolant reproduces g.
  WallSubSegment sub;
  sub.first = 3;
  sub.segments = 3;
  sub.t = {0.0, 0.2, 0.5, 1.0};
  const std::size_t knots = 5;
  const double length = 6.0;
  for (int p = 1; p <= 5; p++)
  {
    const auto g = [p](double t) { return std::pow(t - 0.3, p) + 0.5 * t - 2.0; };
    std::vector<PieceValues> pieces;
    for (const auto &[t0, t1] : {std::pair{0.0, 0.35}, std::pair{0.35, 1.0}})
    {
      PieceValues v{t0, t1, {}};
      for (const double t : PieceParameters(t0, t1, p))
      {
        CHECK((t > t0 && t < t1));
        v.values.push_back(g(t));
      }
      CHECK(std::abs(InterpolatePiece(v.values, t0, t1, 0.9 * t0 + 0.1 * t1) -
                     g(0.9 * t0 + 0.1 * t1)) <= 1.0e-14);
      pieces.push_back(v);
    }
    std::vector<double> b(knots, 0.0), want(knots, 0.0);
    AddSubSegmentLoad(sub, knots, length, pieces, p, b);
    const auto rule = GaussLegendre(8);
    for (std::size_t j = 0; j < 3; j++)
    {
      const double ta = sub.t[j], tb = sub.t[j + 1], mid = 0.5 * (ta + tb),
                   half = 0.5 * (tb - ta);
      for (std::size_t q = 0; q < rule.x.size(); q++)
      {
        const double t = mid + half * rule.x[q], lam = (t - ta) / (tb - ta);
        want[(3 + j) % knots] += half * rule.w[q] * length * g(t) * (1.0 - lam);
        want[(4 + j) % knots] += half * rule.w[q] * length * g(t) * lam;
      }
    }
    for (std::size_t k = 0; k < knots; k++)
    {
      CHECK(std::abs(b[k] - want[k]) <= 1.0e-14 * 6.0);
    }
    CHECK(UncoveredFraction(pieces) <= 1.0e-16);
  }
  // A gap of 0.1 between pieces is uncovered; overlapping pieces count once.
  const std::vector<PieceValues> gap = {{0.0, 0.4, {}}, {0.5, 1.0, {}}},
                                 overlap = {{0.0, 0.6, {}}, {0.5, 1.0, {}}};
  CHECK(std::abs(UncoveredFraction(gap) - 0.1) <= 1.0e-15);
  CHECK(UncoveredFraction(overlap) == 0.0);
}

//
// THE MESH SIDE (design note 7.3, 7.4, 19.6; T-QUAD stations, T-RANK): each case runs on
// the whole mesh on one process (the reference) and at the stream's rank count in five
// partitions (METIS, a rank wall at z = 0, a stride, an empty root, the mesh renumbered),
// with and without Nodes: every load, K-vector, energy and sum BIT-EQUAL to the reference.
//
namespace
{

// A copy of `box` with each vertex moved by `move`; `renumbered`: vertices, cells and
// boundary faces in reversed order (the walk's test helper, the same form).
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

// The device box [x0, x0 + n h] x [y0, y0 + n_y h] x [z0, z0 + n_z h] (um) in cubes of six
// tetrahedra.
struct BoxSpec
{
  std::array<int, 3> n = {10, 8, 8};
  double h = 2.0;
  std::array<double, 3> low = {0.0, -8.0, -8.0};
};
mfem::Mesh Box(const BoxSpec &b, bool renumbered)
{
  const auto box =
      mfem::Mesh::MakeCartesian3D(b.n[0], b.n[1], b.n[2], mfem::Element::TETRAHEDRON,
                                  b.n[0] * b.h, b.n[1] * b.h, b.n[2] * b.h);
  return Rebuilt(box, renumbered,
                 [&](double *x)
                 {
                   for (int d = 0; d < 3; d++)
                   {
                     x[d] += b.low[d];
                   }
                 });
}

// The five partitions at this rank count, each on the mesh as made and with Nodes.
void ForEachPartition(const std::function<mfem::Mesh(bool)> &make,
                      const std::function<void(mfem::ParMesh &)> &body)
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
  for (const bool nodes : {false, true})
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

}  // namespace

namespace
{

// A SYNTHETIC SECTION BUILD in memory (what the core and the mesh side read): the square
// wall of half-width a (SquareWall), the own film's contacts (group 1) on the right side at
// y in [0, film] and the ground's (group 0) on the left at the same heights; rows: group
// 1's lift (x + a) / (2 a) (1 on the right side, 0 on the left), then K modes zero on every
// contact and M-orthonormal (Gram-Schmidt of sin(k pi s / 8a) on the free knots); Q_s0_T of
// SA, MS, MA: fixed symmetric positive matrices. Not physics: the arithmetic's inputs.
StoredBuild SectionBuild(const std::string &name, double a, int per_side, int K,
                         double film = 0.1)
{
  const auto w =
      SquareWall(a, per_side, {{3 * a, 3 * a + film, 1.0}, {7 * a - film, 7 * a, 0.0}});
  StoredBuild b;
  b.row.name = name;
  b.row.family = "SECTION";
  b.row.state = "BUILT";
  b.has_arrays = true;
  b.entry = {{"substrate_side", 1}};
  auto &s = b.stored;
  s.wall_dimension = 1;
  s.X = w.xy;
  s.group = w.group;
  s.groups = 2;
  const std::size_t n = w.group.size();
  for (std::size_t k = 0; k < n; k++)
  {
    s.cells.insert(s.cells.end(), {static_cast<int>(k), static_cast<int>((k + 1) % n)});
  }
  std::vector<double> lift(n);
  for (std::size_t k = 0; k < n; k++)
  {
    lift[k] = (w.group[k] == 1)   ? 1.0
              : (w.group[k] == 0) ? 0.0
                                  : (w.xy[2 * k] + a) / (2 * a);
  }
  s.rows = lift;
  s.row_kind = {StoredRowKind::kLift};
  s.row_group = {1};
  std::vector<std::vector<double>> modes;
  for (int k = 1; modes.size() < static_cast<std::size_t>(K); k++)
  {
    std::vector<double> v(n, 0.0);
    for (std::size_t i = 0; i < n; i++)
    {
      v[i] = (w.group[i] < 0) ? std::sin(k * M_PI * w.s[i] / (8 * a)) : 0.0;
    }
    for (const auto &u : modes)
    {
      const auto Mu = WallMassProduct(s, u);
      const double c = std::inner_product(v.begin(), v.end(), Mu.begin(), 0.0);
      for (std::size_t i = 0; i < n; i++)
      {
        v[i] -= c * u[i];
      }
    }
    const auto Mv = WallMassProduct(s, v);
    const double norm = std::sqrt(std::inner_product(v.begin(), v.end(), Mv.begin(), 0.0));
    for (auto &x : v)
    {
      x /= norm;
    }
    modes.push_back(v);
    s.rows.insert(s.rows.end(), v.begin(), v.end());
    s.row_kind.push_back(StoredRowKind::kMode);
    s.row_group.push_back(-1);
  }
  const std::size_t R = 1 + K;
  for (const auto &[type, scale] :
       {std::pair{"SA", 1.0e-18}, std::pair{"MS", 2.0e-18}, std::pair{"MA", 5.0e-19}})
  {
    std::vector<double> Q(R * R);
    for (std::size_t i = 0; i < R; i++)
    {
      for (std::size_t j = 0; j < R; j++)
      {
        Q[i * R + j] = scale * ((i == j ? 2.0 + i : 0.0) +
                                0.25 / (1.0 + std::abs(double(i) - double(j))));
      }
    }
    s.responses.push_back({0, type, Q, std::nullopt});
  }
  b.prepared = PrepareStoredEntry(s);
  return b;
}

}  // namespace

namespace
{

using Field = std::function<double(const mfem::Vector &)>;

// One run of the sections at their stations on `mesh` (its unit length_scale um; R = 1 um):
// the owner blocks on the stretches' work, the stations of the current mesh, the field g
// (of the point in um) written into H1 of `order` on closed uniform nodes (a polynomial of
// dyadic coefficients on the dyadic box is then the same bits at every node of every
// partition), the application.
struct StationRun
{
  std::vector<int> blocks;
  std::vector<StretchStations> stations;
  std::vector<StretchApplication> apps;
};
StationRun RunStations(mfem::ParMesh &mesh, const std::vector<SectionStretch> &stretches,
                       const HeldEntries &held, const Field &g, int order,
                       double length_scale = 1.0, double t_um = 0.0,
                       const SectionIntegrand &integrand = {},
                       SectionApplicationBytes *bytes = nullptr, bool consume = false)
{
  StationRun run;
  const double R = 1.0, tau = kInFaceToleranceOverR * R, ls = length_scale;
  run.blocks = OwnerBlocks(StretchWork(stretches, R), Mpi::Size(mesh.GetComm()));
  run.stations = StationsOnMesh(mesh, stretches, run.blocks, order, ls, tau);
  mfem::H1_FECollection fec(order, 3, mfem::BasisType::ClosedUniform);
  mfem::ParFiniteElementSpace fes(&mesh, &fec);
  mfem::ParGridFunction u(&fes);
  mfem::FunctionCoefficient c(
      [&](const mfem::Vector &x)
      {
        mfem::Vector um(x);
        um /= ls;
        return g(um);
      });
  u.ProjectCoefficient(c);
  const std::array<const mfem::ParGridFunction *, 1> fields = {&u};
  const std::array<double, 1> excitation = {1.0};
  run.apps = ApplySectionsAtStations(
      mesh, stretches, run.blocks, run.stations, held, fields, excitation,
      {tau * ls, kDeltaOutOverR * R * ls, ls, t_um, consume}, integrand, bytes);
  return run;
}

// The closed form of one station's load (design note 4.1): b_i = the integral of phi_i g
// over the placed wall, g evaluated directly, an 8-point rule a wall segment (exact to
// degree 15). With `shear` set: over the wall's part inside the device's wall plane
// y = 8 + shear z only.
std::vector<double> ClosedFormLoad(const StoredBuild &b, const Station &st, int metal_side,
                                   int s_z, const Field &g, double split_z = NAN,
                                   double shear = NAN)
{
  const auto &xy = b.stored.X;
  const std::size_t n = xy.size() / 2;
  const auto frame = FrameOfStation(st, metal_side, s_z);
  const auto rule = GaussLegendre(8);
  std::vector<double> load(n, 0.0);
  for (std::size_t k = 0; k < n; k++)
  {
    const std::size_t j = (k + 1) % n;
    const auto p = PlacedKnot(frame, &xy[2 * k], 1.0),
               q = PlacedKnot(frame, &xy[2 * j], 1.0);
    const double L = std::hypot(xy[2 * j] - xy[2 * k], xy[2 * j + 1] - xy[2 * k + 1]);
    // A kink of g at the plane z = split_z: the segment's two parts integrated apart.
    std::vector<double> cuts = {0.0, 1.0};
    const double cut = (split_z - p[2]) / (q[2] - p[2]);
    if (cut > 0.0 && cut < 1.0)
    {
      cuts = {0.0, cut, 1.0};
    }
    // The device's sheared wall: the crossing of y - shear z = 8 cuts the segment too.
    const auto outside = [&](double lam)
    { return p[1] + lam * (q[1] - p[1]) - shear * (p[2] + lam * (q[2] - p[2])) - 8.0; };
    const double wall = outside(0.0) / (outside(0.0) - outside(1.0));
    if (!std::isnan(shear) && wall > 0.0 && wall < 1.0)
    {
      cuts.push_back(wall);
      std::sort(cuts.begin(), cuts.end());
    }
    for (std::size_t part = 0; part + 1 < cuts.size(); part++)
    {
      if (!std::isnan(shear) && outside(0.5 * (cuts[part] + cuts[part + 1])) > 0.0)
      {
        continue;
      }
      const double width = cuts[part + 1] - cuts[part];
      for (std::size_t r = 0; r < rule.x.size(); r++)
      {
        const double lam = cuts[part] + 0.5 * (rule.x[r] + 1.0) * width;
        mfem::Vector x(3);
        for (int c = 0; c < 3; c++)
        {
          x(c) = p[c] + lam * (q[c] - p[c]);
        }
        const double w = 0.5 * rule.w[r] * L * width * g(x);
        load[k] += w * (1.0 - lam);
        load[j] += w * lam;
      }
    }
  }
  return load;
}

double GroupPointValue(const Field &g, const std::vector<double> &points, std::size_t q)
{
  mfem::Vector x(3);
  for (int c = 0; c < 3; c++)
  {
    x(c) = points[3 * q + c];
  }
  return g(x);
}

// The largest difference of two runs' station values, and whether every value, count and
// word is the same bits (the reference on one process against a partition).
void CompareRuns(const StationRun &run, const StationRun &reference)
{
  std::size_t amplitudes_compared = 0, served_apps = 0;
  for (const auto &app : run.apps)
  {
    served_apps += app.fallback.empty();
    const auto &ref =
        *std::find_if(reference.apps.begin(), reference.apps.end(),
                      [&](const auto &r) { return r.stretch == app.stretch; });
    CAPTURE(app.stretch);
    CHECK(run.stations[app.stretch].breakpoints ==
          reference.stations[app.stretch].breakpoints);
    CHECK(app.fallback == ref.fallback);
    CHECK(app.clipped == ref.clipped);
    CHECK(app.clipped_weight == ref.clipped_weight);
    REQUIRE(app.stations.size() == ref.stations.size());
    std::size_t differing = 0;
    for (std::size_t j = 0; j < app.stations.size(); j++)
    {
      const auto &a = app.stations[j], &r = ref.stations[j];
      differing += (a.uncovered != r.uncovered || a.clipped != r.clipped ||
                    a.fields.size() != r.fields.size());
      for (std::size_t f = 0; f < std::min(a.fields.size(), r.fields.size()); f++)
      {
        // Q3 (WR-R58): a served station's load is emptied once its amplitudes are formed:
        // the amplitudes are what is compared (the loads only as empty on both sides).
        amplitudes_compared += !a.fields[f].amplitudes.empty();
        differing += (a.fields[f].load != r.fields[f].load ||
                      (!a.fields[f].amplitudes.empty() && !a.fields[f].load.empty()) ||
                      a.fields[f].amplitudes != r.fields[f].amplitudes ||
                      a.fields[f].energies.size() != r.fields[f].energies.size());
        for (std::size_t t = 0;
             t < std::min(a.fields[f].energies.size(), r.fields[f].energies.size()); t++)
        {
          differing += (a.fields[f].energies[t].energy != r.fields[f].energies[t].energy);
        }
      }
    }
    CHECK(differing == 0);
    REQUIRE(app.sums.size() == ref.sums.size());
    for (std::size_t f = 0; f < app.sums.size(); f++)
    {
      CHECK(app.groups[f].potential == ref.groups[f].potential);
      for (int set = 0; set < 2; set++)
      {
        REQUIRE(app.sums[f][set].size() == ref.sums[f][set].size());
        for (std::size_t t = 0; t < app.sums[f][set].size(); t++)
        {
          CHECK(app.sums[f][set][t].energy == ref.sums[f][set][t].energy);
        }
      }
    }
  }
  CHECK((served_apps == 0 || amplitudes_compared > 0));
}

}  // namespace

namespace
{

// The lane's report line of a measured number (printed only with IDENTV2_P7S_REPORT set).
void Report(const char *what, double value)
{
  if (std::getenv("IDENTV2_P7S_REPORT") && Mpi::Root(MPI_COMM_WORLD))
  {
    std::printf("P7S-REPORT %s %.6e\n", what, value);
  }
}

// Dyadic polynomials of degree 2 and 4 (exact at the closed uniform nodes of the box).
double Quadratic(const mfem::Vector &x)
{
  return 0.5 + 0.25 * x(0) - 0.125 * x(1) + 0.375 * x(2) + 0.0625 * x(0) * x(1) -
         0.03125 * x(2) * x(2) + 0.015625 * x(1) * x(2);
}
double Quartic(const mfem::Vector &x)
{
  return Quadratic(x) + 0.0009765625 * x(0) * x(0) * x(1) * x(1) -
         0.001953125 * x(1) * x(2) * x(2) * x(2) +
         0.00048828125 * x(0) * x(0) * x(0) * x(2);
}

SectionStretch Stretch(std::int64_t owner, const std::string &build,
                       std::vector<double> polyline, double xi0, double xi1, int metal,
                       int substrate, std::vector<std::vector<double>> groups)
{
  SectionStretch s;
  s.owner = owner;
  s.build = build;
  s.polyline = std::move(polyline);
  s.xi0 = xi0;
  s.xi1 = xi1;
  s.metal_side = metal;
  s.substrate_side = substrate;
  s.group_points = std::move(groups);
  return s;
}

// Each served station's K-vector and the owner's sums against the closed form; returns the
// largest relative difference.
double CheckClosedForm(const StationRun &run, const std::vector<SectionStretch> &stretches,
                       const HeldEntries &held, const Field &g, double split_z = NAN)
{
  double worst = 0.0;
  for (const auto &app : run.apps)
  {
    REQUIRE(app.fallback.empty());
    const auto &s = stretches[app.stretch];
    const auto &b = held.builds.at(s.build);
    // The physics (WR-R22), not the product's rule: a section is stored canonical, its own
    // substrate at y < 0 lands on the member's substrate side, whatever the entry's side.
    const int s_z = -s.substrate_side;
    std::vector<double> V;
    for (const auto &pts : s.group_points)
    {
      V.push_back(GroupPointValue(g, pts, 0));
    }
    for (std::size_t k = 0; k < V.size(); k++)
    {
      CHECK(std::abs(app.groups[0].potential[k] - V[k]) <=
            1.0e-13 * (1.0 + std::abs(V[k])));
    }
    const auto &st = run.stations[app.stretch].stations;
    std::array<std::vector<double>, 2> sums;
    for (std::size_t j = 0; j < st.size(); j++)
    {
      const auto a = ProjectWallLoad(
          b.stored, b.prepared, ClosedFormLoad(b, st[j], s.metal_side, s_z, g, split_z), V);
      const auto E = OwnedSlotEnergies(b.stored, a, std::vector<int>{0});
      const auto &got = app.stations[j].fields[0];
      REQUIRE(got.amplitudes.size() == a.size());
      double scale = 1.0;
      for (const double x : a)
      {
        scale = std::max(scale, std::abs(x));
      }
      for (std::size_t r = 0; r < a.size(); r++)
      {
        worst = std::max(worst, std::abs(got.amplitudes[r] - a[r]) / scale);
      }
      sums[st[j].set].resize(E.size(), 0.0);
      for (std::size_t t = 0; t < E.size(); t++)
      {
        sums[st[j].set][t] += st[j].weight * E[t].energy;
      }
    }
    for (int set = 0; set < 2; set++)
    {
      REQUIRE(app.sums[0][set].size() == sums[set].size());
      for (std::size_t t = 0; t < sums[set].size(); t++)
      {
        worst = std::max(worst, std::abs(app.sums[0][set][t].energy - sums[set][t]) /
                                    std::abs(sums[set][t]));
      }
    }
  }
  return worst;
}

}  // namespace

TEST_CASE("IdentificationV2 stations: T-QUAD, a station's K-vector against its closed form",
          "[identificationv2][Serial][Parallel]")
{
  // A polynomial potential of degree p (2, 4) written exactly into H1 of order p on the box
  // [0, 20] x [-8, 8]^2 um (cells of 2 um); three stretches: along x on the mesh's edge
  // line (mesh nodes every 2 um), along x off every node line with the metal on its right
  // and the member's substrate below (s_z = +1; the others' above: s_z = -1, WR-R22),
  // along y on a node line; a synthetic section
  // of half-width 3 um, K = 6. Every station's K-vector equals the closed form (the wall's
  // loads integrated directly) within 1e-13; the sums too; the same bits in every
  // partition.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  REQUIRE(held.builds.at("sec").prepared.accepted);
  // A wall of half-width 2 um: its four sides lie IN the box's face planes y, z = +-2 (the
  // exactly-once rule of a sub-segment in a face: one cell holds it, never two or none).
  held.builds.emplace("in-face", SectionBuild("in-face", 2.0, 4, 6));
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}}),
      Stretch(3, "sec", {2, 1, 1, 18, 1, 1}, 0.5, 15.5, -1, -1, {{9, 4, 1}, {9, -2, 1}}),
      Stretch(5, "sec", {4, -5, 2, 4, 5, 2}, 0.0, 10.0, 1, 1, {{7, 0, 2}, {1, 0, 2}}),
      Stretch(6, "in-face", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1,
              {{10, -5, 0}, {10, 5, 0}})};
  const BoxSpec box;
  for (const int p : {2, 4})
  {
    const Field g = (p == 2) ? Field(Quadratic) : Field(Quartic);
    CAPTURE(p);
    auto whole_serial = Box(box, false);
    mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
    const auto reference = RunStations(whole, stretches, held, g, p);
    // The stations: 10 sub-intervals (the nodes 2 .. 18 and the span's ends), 1, 5.
    CHECK(reference.stations[0].stations.size() == 10u * (2 * p + 3));
    CHECK(reference.stations[1].stations.size() == 1u * (2 * p + 3));
    CHECK(reference.stations[2].stations.size() == 6u * (2 * p + 3));
    for (const auto &app : reference.apps)
    {
      CHECK(app.clipped == std::array<std::size_t, 2>{0, 0});
    }
    const double worst = CheckClosedForm(reference, stretches, held, g);
    CHECK(worst <= 1.0e-13);
    Report(p == 2 ? "known-closed-form-p2" : "known-closed-form-p4", worst);
    // THE FOUR PAIRS (WR-R22): the same stretches (member sides +1 and -1) against entries
    // built on the other side (-1): the same placement and closed form (the entry's side
    // decides nothing); with +1 above, the pairs a frame by the entry's side mirrored.
    HeldEntries other = held;
    for (auto &[name, b] : other.builds)
    {
      b.entry["substrate_side"] = -1;
    }
    CHECK(CheckClosedForm(RunStations(whole, stretches, other, g, p), stretches, other,
                          g) <= 1.0e-13);
    ForEachPartition([&](bool renumbered) { return Box(box, renumbered); },
                     [&](mfem::ParMesh &mesh)
                     { CompareRuns(RunStations(mesh, stretches, held, g, p), reference); });
  }
}

namespace
{

// A run on a mesh in another unit against the um run: the same stations (breakpoints within
// `bar` of the span), every K-vector and energy and the sums within `bar` relative.
void CompareUnits(const StationRun &run, const StationRun &reference, double bar)
{
  for (const auto &app : run.apps)
  {
    const auto &ref =
        *std::find_if(reference.apps.begin(), reference.apps.end(),
                      [&](const auto &r) { return r.stretch == app.stretch; });
    CAPTURE(app.stretch);
    const auto &bp = run.stations[app.stretch].breakpoints,
               &bq = reference.stations[app.stretch].breakpoints;
    REQUIRE(bp.size() == bq.size());
    for (std::size_t k = 0; k < bp.size(); k++)
    {
      CHECK(std::abs(bp[k] - bq[k]) <= bar * (bq.back() - bq.front()));
    }
    CHECK(app.clipped == ref.clipped);
    REQUIRE(app.stations.size() == ref.stations.size());
    REQUIRE(app.sums.size() == ref.sums.size());
    // The largest difference of x from y over y's largest magnitude (1 if all zero).
    const auto off = [](const std::vector<double> &x, const std::vector<double> &y)
    {
      REQUIRE(x.size() == y.size());
      double scale = 0.0, d = 0.0;
      for (std::size_t k = 0; k < y.size(); k++)
      {
        scale = std::max(scale, std::abs(y[k]));
        d = std::max(d, std::abs(x[k] - y[k]));
      }
      return d / ((scale > 0.0) ? scale : 1.0);
    };
    const auto energies = [](const std::vector<TypeEnergy> &e)
    {
      std::vector<double> v;
      for (const auto &t : e)
      {
        v.push_back(t.energy);
      }
      return v;
    };
    for (std::size_t j = 0; j < app.stations.size(); j++)
    {
      const auto &a = app.stations[j], &r = ref.stations[j];
      CHECK(a.clipped == r.clipped);
      CHECK(std::abs(a.uncovered - r.uncovered) <= bar);
      REQUIRE(a.fields.size() == r.fields.size());
      for (std::size_t f = 0; f < a.fields.size(); f++)
      {
        CHECK(off(a.fields[f].amplitudes, r.fields[f].amplitudes) <= bar);
        CHECK(off(energies(a.fields[f].energies), energies(r.fields[f].energies)) <= bar);
      }
    }
    for (std::size_t f = 0; f < app.sums.size(); f++)
    {
      CHECK(off(app.groups[f].potential, ref.groups[f].potential) <= bar);
      for (int set = 0; set < 2; set++)
      {
        CHECK(off(energies(app.sums[f][set]), energies(ref.sums[f][set])) <= bar);
      }
    }
  }
}

}  // namespace

TEST_CASE("IdentificationV2 stations: T-QUAD, the box in mm against the box in um",
          "[identificationv2][Serial][Parallel]")
{
  // The T-QUAD box and its first three stretches (p = 2) with the mesh written in mm
  // (length_scale 1e-3; the stretches, the groups' points and the field stay in um): the
  // same stations, every K-vector and energy and the sums of the um run within 1e-13, in
  // every partition. The mesh's unit enters only the node search and the placement.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}}),
      Stretch(3, "sec", {2, 1, 1, 18, 1, 1}, 0.5, 15.5, -1, -1, {{9, 4, 1}, {9, -2, 1}}),
      Stretch(5, "sec", {4, -5, 2, 4, 5, 2}, 0.0, 10.0, 1, 1, {{7, 0, 2}, {1, 0, 2}})};
  const BoxSpec box, mm = {box.n, box.h * 1.0e-3, {0.0, -8.0e-3, -8.0e-3}};
  auto um_serial = Box(box, false), mm_serial = Box(mm, false);
  mfem::ParMesh um_whole(MPI_COMM_SELF, um_serial), mm_whole(MPI_COMM_SELF, mm_serial);
  const auto reference = RunStations(um_whole, stretches, held, Quadratic, 2);
  CHECK(reference.stations[0].stations.size() == 10u * 7);
  CompareUnits(RunStations(mm_whole, stretches, held, Quadratic, 2, 1.0e-3), reference,
               1.0e-13);
  ForEachPartition([&](bool renumbered) { return Box(mm, renumbered); },
                   [&](mfem::ParMesh &mesh)
                   {
                     CompareUnits(RunStations(mesh, stretches, held, Quadratic, 2, 1.0e-3),
                                  reference, 1.0e-13);
                   });
}

TEST_CASE("IdentificationV2 stations: a section integrand's extra segments are walked and "
          "never loaded (the Maxwell route's walk edit, ruling WM-R28)",
          "[identificationv2][Serial]")
{
  // The T-QUAD box and its first stretch (p = 2) with one extra segment a station (the
  // stored section's (0, 0) -> (1, 0), held by the side (0, 1)): every application bit for
  // bit as without it (CompareRuns), the foot told at every station and field once, and
  // each segment's pieces in order and tiling [0, 1] (their ends shared to 1e-12).
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}})};
  const BoxSpec box;
  auto serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, serial);
  const auto reference = RunStations(whole, stretches, held, Quadratic, 2);
  SectionIntegrand extra;
  std::size_t told = 0, tiled = 0;
  extra.feet = [](std::size_t, std::size_t, const StoredBuild &, std::uint8_t)
  { return std::vector<std::array<double, 6>>{{0.0, 0.0, 1.0, 0.0, 0.0, 1.0}}; };
  extra.foot = [&](std::size_t, std::size_t, std::size_t,
                   std::vector<std::vector<PieceValues>> &&pieces)
  {
    told++;
    REQUIRE(pieces.size() == 1);
    double t = 0.0;
    bool ordered = !pieces[0].empty();
    for (const auto &piece : pieces[0])
    {
      ordered = ordered && std::abs(piece.t0 - t) <= 1.0e-12 && piece.t1 > piece.t0;
      t = piece.t1;
    }
    tiled += (ordered && std::abs(t - 1.0) <= 1.0e-12) ? 1 : 0;
  };
  const auto with = RunStations(whole, stretches, held, Quadratic, 2, 1.0, 0.0, extra);
  CompareRuns(with, reference);
  REQUIRE(!reference.apps.empty());
  CHECK(told == reference.apps[0].stations.size());  // one field
  CHECK(tiled == told);
}

TEST_CASE(
    "IdentificationV2 stations: T-QUAD, a field with a kink at a cell face in the wall",
    "[identificationv2][Serial][Parallel]")
{
  // g = max(0, z - 2) + x / 4 in P1: its kink lies on the box's face plane z = 2, which
  // crosses the wall's two vertical sides INSIDE a wall segment (knots every 1.2 um from z
  // = -3: none at 2). The per-piece form splits the segment at the face (two pieces, each
  // exact); the closed form integrates the two parts apart: within 1e-13. A form that read
  // one polynomial over the segment would be off by about 1e-3. Bit-equal in every
  // partition.
  HeldEntries held;
  held.builds.emplace("kink", SectionBuild("kink", 3.0, 5, 6));
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "kink", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}})};
  const Field g = [](const mfem::Vector &x)
  { return std::max(0.0, x(2) - 2.0) + 0.25 * x(0); };
  const BoxSpec box;
  auto whole_serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunStations(whole, stretches, held, g, 1);
  const double worst = CheckClosedForm(reference, stretches, held, g, 2.0);
  CHECK(worst <= 1.0e-13);
  Report("kink-closed-form", worst);
  // The closed form that ignores the kink differs (the test sees the split).
  const auto &b = held.builds.at("kink");
  const auto &st = reference.stations[0].stations[0];
  const auto split = ClosedFormLoad(b, st, 1, -1, g, 2.0),
             whole_load = ClosedFormLoad(b, st, 1, -1, g);
  double moved = 0.0;
  for (std::size_t k = 0; k < split.size(); k++)
  {
    moved = std::max(moved, std::abs(split[k] - whole_load[k]));
  }
  CHECK(moved > 1.0e-5);
  ForEachPartition([&](bool renumbered) { return Box(box, renumbered); },
                   [&](mfem::ParMesh &mesh)
                   { CompareRuns(RunStations(mesh, stretches, held, g, 1), reference); });
}

TEST_CASE("IdentificationV2 stations: a station clipped by the device's wall",
          "[identificationv2][Serial][Parallel]")
{
  // The stretch from (0, 0, 0) to (20, 7, 0), its span [2, length - 3]: its stations'
  // squares
  // (+-3 um, in the plane normal to it) reach y = y_j + 3 n_y beyond the box's wall y = 8
  // near its end, and stay inside x in [0, 20] and |z| <= 8. A station's
  // uncovered wall = its outer side whole (6 um) and the two horizontal sides beyond y = 8,
  // (y_j + 3 n_y - 8) / n_y each: within 1e-9 um; it is CLIPPED iff that exceeds the clip
  // bar delta_out = 0.01 um; the clipped are counted with their weight and left out of the
  // sums (ruling BR-R1 (2a)). The same bits in every partition.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const double len = std::hypot(20.0, 7.0);
  const std::vector<SectionStretch> stretches = {Stretch(
      2, "sec", {0, 0, 0, 20, 7, 0}, 2.0, len - 3.0, 1, 1, {{6, -1, 0}, {6, 3, 0}})};
  const BoxSpec box;
  auto whole_serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunStations(whole, stretches, held, Quadratic, 2);
  const auto &app = reference.apps.at(0);
  const auto &st = reference.stations[0].stations;
  const double ny = 20.0 / len;
  std::size_t clipped = 0;
  std::array<double, 2> weight = {0.0, 0.0};
  double worst = 0.0;
  for (std::size_t j = 0; j < st.size(); j++)
  {
    const double reach = st[j].point[1] + 3.0 * ny - 8.0;
    const double want = (reach > 0.0) ? 6.0 + 2.0 * reach / ny : 0.0;
    worst = std::max(worst, std::abs(app.stations[j].uncovered - want));
    CHECK(app.stations[j].clipped == (want > kDeltaOutOverR));
    if (app.stations[j].clipped)
    {
      clipped++;
      weight[st[j].set] += st[j].weight;
    }
  }
  CHECK(worst <= 1.0e-9);
  CHECK(clipped > 0);
  CHECK(clipped < st.size());
  CHECK(app.clipped[0] + app.clipped[1] == clipped);
  CHECK(app.clipped_weight == weight);
  // The sums hold the stations of the sub-intervals holding no clipped station, and only
  // those (in their order): a clipped station's siblings of both sets are left out with it
  // (ruling WR-R9), and some are.
  std::vector<char> raw_interval(st.back().interval + 1, 0);
  for (std::size_t j = 0; j < st.size(); j++)
  {
    raw_interval[st[j].interval] |= app.stations[j].clipped ? 1 : 0;
  }
  std::size_t siblings = 0;
  for (int set = 0; set < 2; set++)
  {
    double u = 0.0;
    std::size_t summed = 0;
    for (std::size_t j = 0; j < st.size(); j++)
    {
      siblings += (set == 0 && raw_interval[st[j].interval] && !app.stations[j].clipped);
      if (st[j].set == set && !raw_interval[st[j].interval])
      {
        u += st[j].weight * app.stations[j].fields[0].energies[0].energy;
        summed++;
      }
    }
    REQUIRE(app.sums[0][set].size() == (summed > 0 ? 3u : 0u));
    CHECK((summed == 0 || app.sums[0][set][0].energy == u));
  }
  CHECK(siblings > 0);
  Report("clip-stations", static_cast<double>(clipped));
  Report("clip-sub-intervals", static_cast<double>(raw_interval.size()));
  Report("clip-uncovered-error-um", worst);
  ForEachPartition(
      [&](bool renumbered) { return Box(box, renumbered); }, [&](mfem::ParMesh &mesh)
      { CompareRuns(RunStations(mesh, stretches, held, Quadratic, 2), reference); });
  // THE CLIP BAR ITSELF: the box sheared (y += z / 2: its wall y = 8 + z / 2) and two
  // stretches along x at y0 = 3.5 + d: every station's square crosses the wall at its lower
  // outer corner only, uncovered 3 d um (2 d of the outer side, d of the bottom one).
  // d = 1/64: 0.047 um, between the bar 0.01 R and 0.1 R: CLIPPED; d = 1/512: 0.0059 um,
  // below the bar: served, its load the closed form of its inside part within 1e-10: the
  // walk clips on its lattice of 2^-40 of the mesh's extent (about 2e-11 um here), which
  // moves the inside part's end and so the loads of its knots by that order.
  const auto sheared = [&](bool renumbered)
  { return Rebuilt(Box(box, false), renumbered, [](double *x) { x[1] += 0.5 * x[2]; }); };
  const std::vector<SectionStretch> pokes = {
      Stretch(4, "sec", {0, 3.515625, 0, 20, 3.515625, 0}, 1.0, 19.0, 1, 1,
              {{10, -5, 0}, {10, 1, 0}}),
      Stretch(7, "sec", {0, 3.501953125, 0, 20, 3.501953125, 0}, 1.0, 19.0, 1, 1,
              {{10, -5, 0}, {10, 1, 0}})};
  auto poke_serial = sheared(false);
  mfem::ParMesh poke_whole(MPI_COMM_SELF, poke_serial);
  const auto poked = RunStations(poke_whole, pokes, held, Quadratic, 2);
  const auto &sec = held.builds.at("sec");
  double load_off = 0.0, uncovered_off = 0.0;
  for (std::size_t i = 0; i < 2; i++)
  {
    const double want = 3.0 * ((i == 0) ? 1.0 / 64 : 1.0 / 512);
    const auto &pa = poked.apps.at(i);
    const auto &ps = poked.stations.at(i).stations;
    REQUIRE(pa.stations.size() == ps.size());
    CHECK(pa.clipped[0] + pa.clipped[1] == ((i == 0) ? ps.size() : 0u));
    for (std::size_t j = 0; j < ps.size(); j++)
    {
      uncovered_off = std::max(uncovered_off, std::abs(pa.stations[j].uncovered - want));
      CHECK(pa.stations[j].clipped == (i == 0));
      if (i == 1)
      {
        // Q3 (ruling WR-R58): a served station's load is emptied once its K-vector is
        // formed from it; the K-vector of the closed-form load is checked in its place.
        const auto want_load = ClosedFormLoad(sec, ps[j], 1, -1, Quadratic, NAN, 0.5);
        const auto &f = pa.stations[j].fields.at(0);
        CHECK(f.load.empty());
        const auto want_k =
            ProjectWallLoad(sec.stored, sec.prepared, want_load, pa.groups.at(0).potential);
        const auto &got = f.amplitudes;
        REQUIRE(got.size() == want_k.size());
        double scale = 0.0, d = 0.0;
        for (std::size_t k = 0; k < got.size(); k++)
        {
          scale = std::max(scale, std::abs(want_k[k]));
          d = std::max(d, std::abs(got[k] - want_k[k]));
        }
        load_off = std::max(load_off, d / scale);
      }
    }
  }
  CHECK(uncovered_off <= 1.0e-9);
  CHECK(load_off <= 1.0e-10);
  Report("clip-bar-uncovered-error-um", uncovered_off);
  Report("clip-bar-served-load", load_off);
  ForEachPartition(sheared, [&](mfem::ParMesh &mesh)
                   { CompareRuns(RunStations(mesh, pokes, held, Quadratic, 2), poked); });
}

namespace
{

// A quarter arc of radius r about the z axis from angle 0 to pi / 2 as `chords` chords.
std::vector<double> ArcPolyline(double r, int chords)
{
  std::vector<double> p;
  for (int k = 0; k <= chords; k++)
  {
    const double t = 0.5 * M_PI * k / chords;
    p.insert(p.end(), {r * std::cos(t), r * std::sin(t), 0.0});
  }
  return p;
}

// The sum of a type over a run's served stations of set 0 (the owner's U_T), every app.
double TypeSum(const StationRun &run, std::size_t type = 0)
{
  double u = 0.0;
  for (const auto &app : run.apps)
  {
    u += app.sums.at(0)[0].at(type).energy;
  }
  return u;
}

}  // namespace

TEST_CASE("IdentificationV2 stations: a curved stretch against the limit of straight ones",
          "[identificationv2][Serial][Parallel]")
{
  // A quarter arc of radius 20 R (R = 1 um) in N chords, the metal toward its centre; each
  // station's plane normal to its chord, its weight along the chords (a stored curved
  // model's response is per unit length of the own edge). (a) The arc as one stretch equals
  // its N chords as N straight stretches (no station lost or doubled at a joint) to 1e-13.
  // (b) As N grows the sum tends to the straight ones' limit: the integral along the true
  // arc of the closed-form station energy (the plane normal to the arc), by 64 Gauss
  // points: the error falls by about 4 a doubling. (c) Bit-equal in every partition at N
  // = 16.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const auto &b = held.builds.at("sec");
  const BoxSpec box{{14, 14, 4}, 2.0, {-4.0, -4.0, -4.0}};
  auto whole_serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const std::vector<std::vector<double>> groups = {{14, 14, 0}, {10, 10, 0}};
  // The limit: the closed form on the true arc.
  double limit = 0.0;
  const auto rule = GaussLegendre(64);
  for (std::size_t q = 0; q < rule.x.size(); q++)
  {
    const double t = 0.25 * M_PI * (rule.x[q] + 1.0);
    Station st;
    st.point = {20.0 * std::cos(t), 20.0 * std::sin(t), 0.0};
    st.tangent = {-std::sin(t), std::cos(t), 0.0};
    std::vector<double> V;
    for (const auto &pts : groups)
    {
      V.push_back(GroupPointValue(Quadratic, pts, 0));
    }
    const auto a =
        ProjectWallLoad(b.stored, b.prepared, ClosedFormLoad(b, st, 1, -1, Quadratic), V);
    limit += 0.25 * M_PI * rule.w[q] * 20.0 *
             OwnedSlotEnergies(b.stored, a, std::vector<int>{0})[0].energy;
  }
  std::vector<double> error;
  for (const int N : {8, 16, 32})
  {
    CAPTURE(N);
    const auto arc = ArcPolyline(20.0, N);
    const auto s = PolylineArclengths(arc);
    const std::vector<SectionStretch> one = {
        Stretch(0, "sec", arc, 0.0, s.back(), 1, 1, groups)};
    std::vector<SectionStretch> chords;
    for (int k = 0; k < N; k++)
    {
      chords.push_back(Stretch(
          k, "sec", std::vector<double>(arc.begin() + 3 * k, arc.begin() + 3 * k + 6), 0.0,
          s[k + 1] - s[k], 1, 1, groups));
    }
    const auto run = RunStations(whole, one, held, Quadratic, 2),
               straight = RunStations(whole, chords, held, Quadratic, 2);
    CHECK(run.stations[0].stations.size() == static_cast<std::size_t>(N) * 7);
    CHECK(std::abs(TypeSum(run) - TypeSum(straight)) <= 1.0e-13 * std::abs(TypeSum(run)));
    error.push_back(std::abs(TypeSum(run) - limit) / std::abs(limit));
    if (N == 16)
    {
      ForEachPartition([&](bool renumbered) { return Box(box, renumbered); },
                       [&](mfem::ParMesh &mesh)
                       { CompareRuns(RunStations(mesh, one, held, Quadratic, 2), run); });
    }
  }
  CHECK(error[1] < error[0] / 3.0);
  CHECK(error[2] < error[1] / 3.0);
  Report("curved-N8-relative-error", error[0]);
  Report("curved-N32-relative-error", error[2]);
}

TEST_CASE("IdentificationV2 stations: no station served twice, none lost, at a box's cut",
          "[identificationv2][Serial][Parallel]")
{
  // One edge polyline (0, 0, 0) -> (20, 0, 0), cut at a box's wall xi = 9.3 into two owners
  // [1, 9.3] and [9.3, 19] (P4 / P5 make such spans): their stations are distinct, all
  // inside their own span, the weights of each set sum to 18 um, and since a station's
  // energy is a polynomial in xi of degree 2p for a degree-p field (integrated exactly by p
  // + 1 points), the two owners' sums equal the one uncut owner's to 1e-13 though their
  // sub-intervals differ at the cut.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const std::vector<double> line = {0, 0, 0, 20, 0, 0};
  const std::vector<std::vector<double>> groups = {{10, -5, 0}, {10, 5, 0}};
  const std::vector<SectionStretch> cut = {Stretch(0, "sec", line, 1.0, 9.3, 1, 1, groups),
                                           Stretch(1, "sec", line, 9.3, 19.0, 1, 1,
                                                   groups)},
                                    uncut = {
                                        Stretch(0, "sec", line, 1.0, 19.0, 1, 1, groups)};
  const BoxSpec box;
  auto whole_serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto two = RunStations(whole, cut, held, Quadratic, 2),
             one = RunStations(whole, uncut, held, Quadratic, 2);
  std::vector<double> xi;
  std::array<double, 2> weight = {0.0, 0.0};
  for (std::size_t i = 0; i < 2; i++)
  {
    for (const auto &st : two.stations[i].stations)
    {
      CHECK((st.xi > cut[i].xi0 && st.xi < cut[i].xi1));
      xi.push_back(st.xi);
      weight[st.set] += st.weight;
    }
  }
  std::sort(xi.begin(), xi.end());
  CHECK(std::adjacent_find(xi.begin(), xi.end()) == xi.end());
  CHECK(std::abs(weight[0] - 18.0) <= 1.0e-13);
  CHECK(std::abs(weight[1] - 18.0) <= 1.0e-13);
  CHECK(two.stations[0].breakpoints.back() == 9.3);
  CHECK(two.stations[1].breakpoints.front() == 9.3);
  for (std::size_t t = 0; t < 3; t++)
  {
    const double u1 = TypeSum(one, t), u2 = TypeSum(two, t);
    CHECK(std::abs(u2 - u1) <= 1.0e-13 * std::abs(u1));
  }
  ForEachPartition([&](bool renumbered) { return Box(box, renumbered); },
                   [&](mfem::ParMesh &mesh)
                   { CompareRuns(RunStations(mesh, cut, held, Quadratic, 2), two); });
}

TEST_CASE(
    "IdentificationV2 stations: T-QUAD after a nonconforming refinement across the wall",
    "[identificationv2][Serial][Parallel]")
{
  // The box made nonconforming and its cells with centre x < 9 refined once: the refinement
  // interface (fine slave faces on coarse master faces) crosses every wall of the stations
  // near x = 9; the fine cells read their master's plane. The quartic in H1 of order 4:
  // every K-vector against the closed form within 1e-13; new mesh nodes on the edge every 1
  // um where refined; bit-equal in every partition.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}})};
  const BoxSpec box;
  const auto make = [&](bool renumbered)
  {
    auto m = Box(box, renumbered);
    m.EnsureNCMesh();
    mfem::Array<int> marked;
    for (int e = 0; e < m.GetNE(); e++)
    {
      mfem::Vector c(3);
      m.GetElementCenter(e, c);
      if (c(0) < 9.0)
      {
        marked.Append(e);
      }
    }
    m.GeneralRefinement(marked, 1, 0);
    return m;
  };
  auto whole_serial = make(false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunStations(whole, stretches, held, Quartic, 4);
  // Nodes: 1, 2, ..., 8 refined (every 1 um), then 10, ..., 18 (coarse), the ends 1 and 19:
  // 7 + 1 + 9 + 1 = 18 sub-intervals... counted from the breakpoints themselves.
  const auto &bp = reference.stations[0].breakpoints;
  CHECK(std::find(bp.begin(), bp.end(), 3.0) != bp.end());
  CHECK(std::find(bp.begin(), bp.end(), 11.0) == bp.end());
  CHECK(reference.stations[0].stations.size() == (bp.size() - 1) * 11);
  const double worst = CheckClosedForm(reference, stretches, held, Quartic);
  CHECK(worst <= 1.0e-13);
  Report("nonconforming-closed-form", worst);
  ForEachPartition(
      make, [&](mfem::ParMesh &mesh)
      { CompareRuns(RunStations(mesh, stretches, held, Quartic, 4), reference); });
}

TEST_CASE(
    "IdentificationV2 stations: the stations and the sum after an adaptive refinement",
    "[identificationv2][Serial]")
{
  // Design note 7.5 (ruling P7-R5): the stations are the CURRENT mesh's. A smooth potential
  // (not a polynomial) in H1 of order 2 on the box, then its cells near the edge (|y|, |z|
  // < 4 um) refined once (nonconforming) and the potential written again: the stations move
  // (the edge's new nodes every 1 um: more sub-intervals) and the owner's sum approaches
  // the sum of the exact potential (the closed form integrated along the span by 36 x 8
  // points).
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const auto &b = held.builds.at("sec");
  const std::vector<std::vector<double>> groups = {{10, -5, 0}, {10, 5, 0}};
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, groups)};
  const Field g = [](const mfem::Vector &x)
  { return std::sin(0.3 * x(0) + 0.2 * x(2)) * std::exp(0.1 * x(1)); };
  double exact = 0.0;
  const auto rule = GaussLegendre(8);
  std::vector<double> V;
  for (const auto &pts : groups)
  {
    V.push_back(GroupPointValue(g, pts, 0));
  }
  for (int k = 0; k < 36; k++)
  {
    for (std::size_t q = 0; q < rule.x.size(); q++)
    {
      Station st;
      st.point = {1.0 + 0.5 * k + 0.25 * (rule.x[q] + 1.0), 0.0, 0.0};
      st.tangent = {1.0, 0.0, 0.0};
      const auto a =
          ProjectWallLoad(b.stored, b.prepared, ClosedFormLoad(b, st, 1, -1, g), V);
      exact +=
          0.25 * rule.w[q] * OwnedSlotEnergies(b.stored, a, std::vector<int>{0})[0].energy;
    }
  }
  auto coarse = Box(BoxSpec{}, false);
  coarse.EnsureNCMesh();
  mfem::ParMesh before(MPI_COMM_SELF, coarse);
  const auto r0 = RunStations(before, stretches, held, g, 2);
  mfem::Array<int> marked;
  for (int e = 0; e < coarse.GetNE(); e++)
  {
    mfem::Vector c(3);
    coarse.GetElementCenter(e, c);
    if (std::abs(c(1)) < 4.0 && std::abs(c(2)) < 4.0)
    {
      marked.Append(e);
    }
  }
  coarse.GeneralRefinement(marked, 1, 0);
  mfem::ParMesh after(MPI_COMM_SELF, coarse);
  const auto r1 = RunStations(after, stretches, held, g, 2);
  const double e0 = std::abs(TypeSum(r0) - exact) / std::abs(exact),
               e1 = std::abs(TypeSum(r1) - exact) / std::abs(exact);
  CHECK(r1.stations[0].stations.size() > r0.stations[0].stations.size());
  CHECK(e1 < 0.5 * e0);
  Report("adapt-stations-before", static_cast<double>(r0.stations[0].stations.size()));
  Report("adapt-stations-after", static_cast<double>(r1.stations[0].stations.size()));
  Report("adapt-sum-before-J", TypeSum(r0));
  Report("adapt-sum-after-J", TypeSum(r1));
  Report("adapt-sum-exact-J", exact);
  Report("adapt-relative-error-before", e0);
  Report("adapt-relative-error-after", e1);
}

TEST_CASE("IdentificationV2 stations: the developer stretch list and its refusals",
          "[identificationv2][Serial]")
{
  // The list's form (the lane's contract 1): a good list reads; each planted fault throws
  // with its field named; the work a stretch is ceil(span / R), at least 1.
  const json good = json::parse(R"({"Stretches": [
      {"Owner": 3, "Build": "sections/k/b0001", "Polyline": [[0, 0, 0], [4, 0, 0], [4, 3, 0]],
       "Span": [0.5, 6.5], "MetalSide": -1, "SubstrateSide": 1,
       "GroupPoints": [[[1, 1, 0]], [[2, -1, 0], [3, -1, 0]]]}]})");
  const auto s = ParseStretchList(good);
  REQUIRE(s.size() == 1);
  CHECK(s[0].owner == 3);
  CHECK(s[0].polyline.size() == 9);
  CHECK(s[0].group_points[1].size() == 6);
  CHECK(StretchWork(s, 1.9) == std::vector<std::int64_t>{4});
  CHECK(StretchWork(s, 100.0) == std::vector<std::int64_t>{1});
  const auto refused =
      [&](const std::function<void(json &)> &plant, const std::string &word)
  {
    json bad = good;
    plant(bad["Stretches"][0]);
    CAPTURE(word);
    CHECK_THROWS_WITH(ParseStretchList(bad), Catch::Matchers::ContainsSubstring(word));
  };
  refused([](json &e) { e.erase("Span"); }, "not an object of the fields");
  refused([](json &e) { e["Extra"] = 1; }, "not an object of the fields");
  refused([](json &e) { e["Owner"] = -1; }, "Owner");
  refused([](json &e) { e["Build"] = ""; }, "Build");
  refused([](json &e) { e["Polyline"] = json::array({{0, 0, 0}}); }, "Polyline");
  refused([](json &e) { e["Polyline"][1] = {0, 0, 0}; }, "zero length");
  refused([](json &e) { e["Span"] = {6.5, 0.5}; }, "Span");
  refused([](json &e) { e["Span"] = {0.5, 7.5}; }, "Span");
  refused([](json &e) { e["MetalSide"] = 0; }, "MetalSide");
  refused([](json &e) { e["SubstrateSide"] = 2; }, "SubstrateSide");
  refused([](json &e) { e["GroupPoints"] = json::array(); }, "GroupPoints");
  refused([](json &e) { e["GroupPoints"][0] = json::array(); }, "GroupPoints");
  refused([](json &e) { e["Polyline"][0][2] = "z"; }, "finite number");
  json twice = good;
  twice["Stretches"].push_back(good["Stretches"][0]);
  CHECK_THROWS_WITH(ParseStretchList(twice), Catch::Matchers::ContainsSubstring("Owner"));
}

TEST_CASE("IdentificationV2 stations: a segment not horizontal stops the run on every rank",
          "[identificationv2][Serial][Parallel]")
{
  // A tilted polyline (its second segment climbs 1 um) and a vertical one (zero plan
  // length), each spanned across that segment: the list is refused on every rank, by name,
  // before any collective. Without it the owner rank alone would refuse the station's frame
  // and the others would wait in the walk's exchange (a hang: the test's launch carries the
  // time limit, not the product); the tilted one would be served with a wall not normal to
  // the edge. Every rank counts its refusal by name; their sum is the rank count.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  json list = json::parse(R"({"Stretches": [{"Owner": 0, "Build": "sec", "Polyline": [],
      "Span": [1.0, 12.0], "MetalSide": 1, "SubstrateSide": 1,
      "GroupPoints": [[[10, -5, 0]], [[10, 5, 0]]]}]})");
  for (const auto &polyline : {json::parse("[[0, 0, 0], [10, 0, 0], [20, 0, 1]]"),
                               json::parse("[[0, 0, 0], [10, 0, 0], [10, 0, 4]]")})
  {
    list["Stretches"][0]["Polyline"] = polyline;
    int named = 0;
    try
    {
      const auto stretches = ParseStretchList(list);
      auto serial = Box(BoxSpec{}, false);
      mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
      RunStations(mesh, stretches, held, Quadratic, 2);
    }
    catch (const std::exception &e)
    {
      named = std::string(e.what()).find("Polyline: segment 1 is not horizontal") !=
              std::string::npos;
    }
    Mpi::GlobalSum(1, &named, MPI_COMM_WORLD);
    CHECK(named == Mpi::Size(MPI_COMM_WORLD));
  }
}

TEST_CASE(
    "IdentificationV2 stations: the binary64 developer dump, the same bytes everywhere",
    "[identificationv2][Serial][Parallel]")
{
  // Design note 14 T18-a, ruling P7-R13 (the 3D form's dump followed): one record a station
  // and field in (owner, field, station) order with stations.npy beside; the root's files
  // are the same bytes at every rank count and partition as on one process; every number is
  // the application's own (the amplitudes of the first record, the rows' xi and weight).
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}}),
      Stretch(5, "sec", {4, -5, 2, 4, 5, 2}, 0.0, 10.0, 1, 1, {{7, 0, 2}, {1, 0, 2}})};
  const BoxSpec box;
  auto whole_serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  const auto reference = RunStations(whole, stretches, held, Quadratic, 2);
  const auto files =
      StationDumpFiles(reference.apps, stretches, reference.stations, MPI_COMM_SELF);
  const auto rows = npy::ParseNpy(files.at("stations.npy"));
  const std::size_t n0 = reference.stations[0].stations.size(),
                    n1 = reference.stations[1].stations.size();
  REQUIRE(rows.shape == std::vector<std::size_t>{n0 + n1, 7});
  const auto row = npy::Float64Values(rows);
  CHECK(row[0] == reference.stations[0].stations[0].xi);
  CHECK(row[7 * n0 + 1] == reference.stations[1].stations[0].weight);
  const auto amplitudes = npy::Float64Values(npy::ParseNpy(files.at("amplitudes.npy")));
  const auto &a0 = reference.apps[0].stations[0].fields[0].amplitudes;
  CHECK(std::vector<double>(amplitudes.begin(), amplitudes.begin() + a0.size()) == a0);
  ForEachPartition([&](bool renumbered) { return Box(box, renumbered); },
                   [&](mfem::ParMesh &mesh)
                   {
                     const auto run = RunStations(mesh, stretches, held, Quadratic, 2);
                     const auto got = StationDumpFiles(run.apps, stretches, run.stations,
                                                       mesh.GetComm());
                     if (Mpi::Root(mesh.GetComm()))
                     {
                       CHECK(got == files);
                     }
                   });
}

TEST_CASE("IdentificationV2 stations: the per-piece form against the builder's projection",
          "[identificationv2][Serial][Parallel]")
{
  // Design note 7.4, 14.2 T-QUAD: two SYNTHETIC section entries built by the section
  // builder of this tree and stored by its writer
  // (test/identificationv2/p7s/make_sections.py; the README of
  // test/data/identificationv2/p7s), read by the store reader as a product library
  // (accepted, BUILT, SECTION); at the stations of one straight stretch (one sub-interval:
  // the box has no node on it) the potential's K-vector by the per-piece form against the
  // builder's own projection (drive.l2_project, then drive.drive_vector's gauge) recorded
  // in binary64: within 1e-12 of the largest amplitude; the groups' potentials too; the
  // same bits in every partition.
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7s";
  json record;
  {
    std::ifstream in(dir / "builder-projection.json");
    in >> record;
  }
  StoreReadOptions options;
  const auto index = ReadStoreIndex(dir / "store", options);
  REQUIRE(!index.refusal);
  std::vector<std::string> names;
  for (const auto &[label, name] : record.at("builds").items())
  {
    names.push_back(name.get<std::string>());
  }
  HeldEntries held;
  HoldEntries(held, dir / "store", index, names, options);
  const BoxSpec box;
  auto whole_serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, whole_serial);
  double worst = 0.0;
  for (const auto &[label, name] : record.at("builds").items())
  {
    CAPTURE(label);
    const auto &b = held.builds.at(name.get<std::string>());
    REQUIRE(!b.refusal);
    REQUIRE(b.prepared.accepted);
    CHECK(b.row.family == "SECTION");
    const auto fixture = npy::ReadNpz(dir / ("builder-projection-" + label + ".npz"));
    const auto want = npy::Float64Values(fixture.at("a")),
               V = npy::Float64Values(fixture.at("V"));
    std::vector<std::vector<double>> groups;
    for (std::size_t k = 0; k < V.size(); k++)
    {
      groups.push_back(record.at("group_points")[k].get<std::vector<double>>());
    }
    std::vector<double> line;
    for (const auto &p : record.at("polyline"))
    {
      const auto x = p.get<std::vector<double>>();
      line.insert(line.end(), x.begin(), x.end());
    }
    // The builder's projection was placed with up = +e_z (make_sections.py: s_z by the
    // entry's side +1, the rule before WR-R22); by WR-R22 that is the placement at a member
    // whose substrate lies below its sheet: the stretch's substrate side -1.
    const std::vector<SectionStretch> stretches = {
        Stretch(0, name.get<std::string>(), line, 0.0, 20.0, 1, -1, groups)};
    // The builder's quadratic field is no electrostatic field on these conductors: the
    // contact check (WR-R27) is not this case's subject: t so large that no contact run is
    // readable (every run a sliver, none read).
    const double t_none = 1.0e9;
    const auto run = RunStations(whole, stretches, held, Quadratic, 2, 1.0, t_none);
    const auto &app = run.apps.at(0);
    REQUIRE(app.fallback.empty());
    CHECK((app.sliver && app.contact[0] == 0.0));  // no readable run: no departure
    const auto &st = run.stations[0].stations;
    const std::size_t R = want.size() / st.size();
    REQUIRE(st.size() * R == want.size());
    double scale = 0.0;
    for (const double x : want)
    {
      scale = std::max(scale, std::abs(x));
    }
    for (std::size_t j = 0; j < st.size(); j++)
    {
      CHECK(std::abs(st[j].xi - record.at("xi")[j].get<double>()) <= 1.0e-13);
      const auto &a = app.stations[j].fields[0].amplitudes;
      REQUIRE(a.size() == R);
      for (std::size_t r = 0; r < R; r++)
      {
        worst = std::max(worst, std::abs(a[r] - want[j * R + r]) / scale);
      }
    }
    for (std::size_t k = 0; k < V.size(); k++)
    {
      CHECK(std::abs(app.groups[0].potential[k] - V[k]) <= 1.0e-13);
    }
    ForEachPartition(
        [&](bool renumbered) { return Box(box, renumbered); },
        [&](mfem::ParMesh &mesh)
        {
          CompareRuns(RunStations(mesh, stretches, held, Quadratic, 2, 1.0, t_none), run);
        });
  }
  CHECK(worst <= 1.0e-12);
  Report("builder-projection-two-models", worst);
}

TEST_CASE(
    "IdentificationV2 stations: THE CONTACT CHECK of one station, the readable runs of a "
    "group against their mean (WR-R27, WR-R32)",
    "[identificationv2][Serial]")
{
  // A closed wall of 6 knots, a sub-segment a knot (its knot at t = 0), one piece a
  // sub-segment with a constant potential: group 0 on knots 0, 1 (run A) and 4 (run C),
  // group 1 on knot 3 (run B); knots 2 and 5 free.
  const std::vector<int> group = {0, 0, -1, 1, 0, -1};
  std::vector<WallSubSegment> subs(6);
  for (std::size_t u = 0; u < subs.size(); u++)
  {
    subs[u].first = u, subs[u].segments = 1, subs[u].t = {0.0};
  }
  const auto wall_of = [](const std::vector<double> &phi)
  {
    std::vector<std::vector<PieceValues>> wall(phi.size());
    for (std::size_t u = 0; u < phi.size(); u++)
    {
      wall[u].push_back({0.0, 1.0, std::vector<double>(3, phi[u])});
    }
    return wall;
  };
  const auto run = [](int g, std::vector<int> knots, bool readable)
  {
    ContactRun r;
    r.group = g, r.knots = knots, r.length = 1.0, r.readable = readable;
    r.reading = readable ? knots : std::vector<int>{};
    return r;
  };
  std::vector<ContactRun> runs = {run(0, {0, 1}, true), run(1, {3}, true),
                                  run(0, {4}, true)};
  // One potential a conductor: no departure.
  CHECK(SectionContactDeparture(runs, subs, group, wall_of({1, 1, 0.5, 0, 1, 0.5}), 1.0,
                                2) == 0.0);
  // Run C at 0.9 V: each of group 0's runs 0.05 V off their mean 0.95 V, over the drive
  // 1 V: 0.05, beyond the round-off bar (WR-R83); over a drive of 2 V: 0.025.
  const auto off = wall_of({1, 1, 0.5, 0, 0.9, 0.5});
  const double d = SectionContactDeparture(runs, subs, group, off, 1.0, 2);
  CHECK(std::abs(d - 0.05) < 1.0e-15);
  CHECK(d > kRoundOffBar);
  CHECK(std::abs(SectionContactDeparture(runs, subs, group, off, 2.0, 2) - 0.025) < 1e-15);
  // A planted departure just under and just over the bar (run C at 1 - 2 x), and one at
  // the operations' bound of about 4e6 units of round-off: the first and last pass.
  const double eps = std::numeric_limits<double>::epsilon();
  for (const auto &[x, passes] :
       {std::pair{kRoundOffBar * (1.0 - 1.0e-6), true},
        std::pair{kRoundOffBar * (1.0 + 1.0e-6), false}, std::pair{4.0e6 * eps, true}})
  {
    CAPTURE(x);
    const double dx = SectionContactDeparture(
        runs, subs, group, wall_of({1, 1, 0.5, 0, 1.0 - 2.0 * x, 0.5}), 1.0, 2);
    CHECK(std::abs(dx / x - 1.0) < 1.0e-6);
    CHECK((dx > kRoundOffBar) == !passes);
  }
  // Run C a sliver (not readable): not read, no departure.
  runs[2] = run(0, {4}, false);
  CHECK(SectionContactDeparture(runs, subs, group, off, 1.0, 2) == 0.0);
  // A reading knot no piece holds: +inf (refused).
  runs[2] = run(0, {4}, true);
  auto uncovered = off;
  uncovered[4].clear();
  CHECK(std::isinf(SectionContactDeparture(runs, subs, group, uncovered, 1.0, 2)));
}

TEST_CASE("IdentificationV2 stations: the places the lookup did not read leave the contact "
          "check, and a run split by them serves the same sums (ruling WR-R54)",
          "[identificationv2][Serial]")
{
  // The SYNTHETIC flip section of p7s (own: ground [-a, -2], OWN [0, 2.6], ground [4, a];
  // facing at g = 4.8: ground [-a, a]): group 0's four contact runs lie at the four places.
  // The stretch y = 0.3, z = 0.1 along x in [0, 20]; t = 0.038 (every run readable).
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p7s";
  json record;
  {
    std::ifstream in(dir / "builder-projection.json");
    in >> record;
  }
  StoreReadOptions options;
  const auto index = ReadStoreIndex(dir / "store", options);
  REQUIRE(!index.refusal);
  const std::string flip = record.at("builds").at("flip").get<std::string>();
  HeldEntries held;
  HoldEntries(held, dir / "store", index, {flip}, options);
  const BoxSpec box;
  auto serial = Box(box, false);
  mfem::ParMesh whole(MPI_COMM_SELF, serial);
  std::vector<double> line;
  for (const auto &p : record.at("polyline"))
  {
    const auto x = p.get<std::vector<double>>();
    line.insert(line.end(), x.begin(), x.end());
  }
  const std::vector<std::vector<double>> groups = {
      record.at("group_points")[0].get<std::vector<double>>(),
      record.at("group_points")[1].get<std::vector<double>>()};
  const auto stretch = [&](double xi0, double xi1, std::uint8_t places)
  {
    auto s = Stretch(0, flip, line, xi0, xi1, 1, -1, groups);
    s.places_xi = {0.0}, s.unread_places = {places};
    return s;
  };
  const std::uint8_t facing =
      (1u << ContactPlaceBit(1, -1)) | (1u << ContactPlaceBit(1, 1));
  const double t = 0.038;
  // A field 0 at both sides (|y - 0.3| = 5.7) on both sheets: every contact reads group 0's
  // one potential; the facing places masked on the second part only.
  const Field even = [](const mfem::Vector &x)
  { return 0.25 * ((x(1) - 0.3) * (x(1) - 0.3) - 5.7 * 5.7) + 0.5 * x(0) / 20.0; };
  const auto one = RunStations(whole, {stretch(0.0, 20.0, 0)}, held, even, 2, 1.0, t);
  const auto two = RunStations(whole, {stretch(0.0, 9.3, 0), stretch(9.3, 20.0, facing)},
                               held, even, 2, 1.0, t);
  REQUIRE((one.apps.size() == 1 && two.apps.size() == 2));
  for (const auto *run : {&one, &two})
  {
    for (const auto &app : run->apps)
    {
      REQUIRE(app.fallback.empty());
      CHECK(!app.groups.at(0).conductors);  // served: the same word on both forms
      CHECK(app.contact.at(0) <= 1.0e-12);
    }
  }
  CHECK((one.apps[0].unread_runs == 0.0 && one.apps[0].unread_places == 0.0));
  CHECK((two.apps[0].unread_runs == 0.0 && two.apps[0].unread_places == 0.0));
  CHECK((two.apps[1].unread_runs == 2.0 && two.apps[1].unread_places == 2.0 &&
         two.apps[1].blind_groups == 0.0));
  for (std::size_t type = 0; type < 3; type++)
  {
    const double u1 = TypeSum(one, type), u2 = TypeSum(two, type);
    CHECK(u1 != 0.0);
    CHECK(std::abs(u2 - u1) <= 1.0e-12 * std::abs(u1));
  }
  // A field that departs at the facing sheet only ((z - 0.1)^2): unmasked the facing runs
  // depart from the own ones (CONDUCTORS); with the facing places not read, the own runs
  // alone are checked (they agree): served. Every place masked: group 0 is blind.
  const Field facing_off = [&](const mfem::Vector &x)
  { return even(x) + 0.1 * (x(2) - 0.1) * (x(2) - 0.1); };
  const auto open =
      RunStations(whole, {stretch(0.0, 20.0, 0)}, held, facing_off, 2, 1.0, t);
  const auto masked =
      RunStations(whole, {stretch(0.0, 20.0, facing)}, held, facing_off, 2, 1.0, t);
  const auto blind =
      RunStations(whole, {stretch(0.0, 20.0, 15)}, held, facing_off, 2, 1.0, t);
  CHECK(open.apps.at(0).contact.at(0) > kRoundOffBar);
  CHECK(open.apps.at(0).groups.at(0).conductors);
  CHECK(masked.apps.at(0).contact.at(0) <= 1.0e-12);
  CHECK(!masked.apps.at(0).groups.at(0).conductors);
  CHECK((blind.apps.at(0).unread_runs == 4.0 && blind.apps.at(0).unread_places == 4.0 &&
         blind.apps.at(0).blind_groups == 1.0));
  CHECK(blind.apps.at(0).contact.at(0) == 0.0);
  // THE RUN KEPT WHOLE (WR-R75): one stretch [0, 20] of two pieces of places, split at 9.3:
  // each station reads its own piece's places. The facing places masked on both pieces:
  // served; on one piece alone (either): the other piece's stations read the departing
  // facing runs: CONDUCTORS. Under the even field the pieces move no energy of the whole
  // stretch and their counts are summed.
  const auto pieced = [&](std::uint8_t first, std::uint8_t second)
  {
    auto s = stretch(0.0, 20.0, first);
    s.places_xi = {0.0, 9.3}, s.unread_places = {first, second};
    return s;
  };
  const auto both =
      RunStations(whole, {pieced(facing, facing)}, held, facing_off, 2, 1.0, t);
  const auto later = RunStations(whole, {pieced(0, facing)}, held, facing_off, 2, 1.0, t);
  const auto first = RunStations(whole, {pieced(facing, 0)}, held, facing_off, 2, 1.0, t);
  CHECK(!both.apps.at(0).groups.at(0).conductors);
  CHECK(later.apps.at(0).groups.at(0).conductors);
  CHECK(first.apps.at(0).groups.at(0).conductors);
  const auto whole_even = RunStations(whole, {pieced(0, facing)}, held, even, 2, 1.0, t);
  CHECK(!whole_even.apps.at(0).groups.at(0).conductors);
  CHECK((whole_even.apps.at(0).unread_runs == 2.0 &&
         whole_even.apps.at(0).unread_places == 2.0));
  for (std::size_t type = 0; type < 3; type++)
  {
    CHECK(TypeSum(whole_even, type) == TypeSum(one, type));
  }
  // THE GROUP SPREAD AT ITS BAR (WR-R83; re-check m7): group 0 read at two points where the
  // even field agrees (y - 0.3 = -/+3.3), the field raised by x across them (x (y - 0.3) /
  // 6.6): its spread at each station is x over the drive 1 V and the contact runs'
  // departure 0.86 x: just under kRoundOffBar served, just over it CONDUCTORS by the spread
  // alone (the contact check then not read).
  const std::vector<std::vector<double>> two_points = {{10.0, -3.0, 0.1, 10.0, 3.6, 0.1},
                                                       groups[1]};
  auto spread_stretch = Stretch(0, flip, line, 0.0, 20.0, 1, -1, two_points);
  spread_stretch.places_xi = {0.0}, spread_stretch.unread_places = {0};
  for (const auto &[x, passes] : {std::pair{kRoundOffBar * (1.0 - 1.0e-4), true},
                                  std::pair{kRoundOffBar * (1.0 + 1.0e-4), false}})
  {
    CAPTURE(x);
    const double raise = x;
    const Field planted = [&even, raise](const mfem::Vector &p)
    { return even(p) + raise * (p(1) - 0.3) / 6.6; };
    const auto run = RunStations(whole, {spread_stretch}, held, planted, 2, 1.0, t);
    REQUIRE(run.apps.size() == 1);
    const auto &app = run.apps[0];
    CHECK(std::abs(app.spread.at(0) / x - 1.0) < 1.0e-5);
    CHECK(app.groups.at(0).conductors == !passes);
    if (passes)
    {
      CHECK(app.contact.at(0) < kRoundOffBar);
    }
  }
  // The piece of a station: the last starting at or before it; 0 without pieces; a size
  // mismatch is a defect.
  const auto s2 = pieced(1, 2);
  CHECK((UnreadPlacesAt(s2, -1.0e-15) == 1 && UnreadPlacesAt(s2, 9.29) == 1));
  CHECK((UnreadPlacesAt(s2, 9.3) == 2 && UnreadPlacesAt(s2, 20.0) == 2));
  CHECK(UnreadPlacesAt(Stretch(0, flip, line, 0.0, 20.0, 1, -1, groups), 3.0) == 0);
  auto bad = s2;
  bad.unread_places.pop_back();
  CHECK_THROWS_AS(UnreadPlacesAt(bad, 3.0), std::logic_error);
}

TEST_CASE(
    "IdentificationV2 stations: the section runs dealt by the root against every pair",
    "[identificationv2][Serial]")
{
  // Seven ranks' vertex boxes (one empty, one over everything) and 60 runs of three points:
  // the root's parts by its grid against every (rank, run) pair tested alone, and the
  // owner's count, exact, then one rank short and one over.
  const int P = 7;
  const double tau = 0.25, inf = std::numeric_limits<double>::infinity();
  std::vector<double> boxes;
  for (int r = 0; r < P; r++)
  {
    const double x = 3.0 * r;
    const std::array<double, 6> b =
        (r == 2)   ? std::array<double, 6>{inf, inf, inf, -inf, -inf, -inf}
        : (r == 5) ? std::array<double, 6>{-1.0, -1.0, -1.0, 30.0, 30.0, 30.0}
                   : std::array<double, 6>{x, 0.0, 0.0, x + 4.0, 10.0, 2.0};
    boxes.insert(boxes.end(), b.begin(), b.end());
  }
  std::vector<ServedStretch> all(60);
  std::vector<int> rank_of;
  for (std::size_t i = 0; i < all.size(); i++)
  {
    const double x = 0.37 * double(i), y = std::fmod(1.3 * double(i), 11.0);
    all[i].owner = static_cast<std::int64_t>(i);
    all[i].stretch.polyline = {x, y, 1.0, x + 0.5, y + 0.2, 1.0, x + 0.9, y + 0.1, 1.0};
    all[i].stretch.xi0 = 0.0, all[i].stretch.xi1 = 1.0;
    rank_of.push_back(static_cast<int>((7 * i + i / 9) % P));
  }
  std::vector<std::vector<std::int64_t>> part(P);
  std::vector<std::int64_t> dealt;
  DealStretchParts(all, rank_of, boxes, tau, part, dealt);
  std::int64_t near = 0;
  for (int r = 0; r < P; r++)
  {
    std::vector<std::int64_t> pairs;  // every run tested alone against rank r's box
    for (std::size_t i = 0; i < all.size(); i++)
    {
      const auto &p = all[i].stretch.polyline;
      std::array<double, 3> lo = {inf, inf, inf}, hi = {-inf, -inf, -inf};
      for (std::size_t k = 0; k < p.size(); k++)
      {
        lo[k % 3] = std::min(lo[k % 3], p[k] - tau),
               hi[k % 3] = std::max(hi[k % 3], p[k] + tau);
      }
      const double *q = &boxes[6 * static_cast<std::size_t>(r)];
      bool meets = true;
      for (int c = 0; c < 3; c++)
      {
        meets = meets && q[3 + c] >= lo[c] && q[c] <= hi[c];
      }
      if (rank_of[i] == r || meets)
      {
        pairs.push_back(static_cast<std::int64_t>(i));
      }
      near += (rank_of[i] != r && meets) ? 1 : 0;
    }
    CAPTURE(r);
    CHECK(part[static_cast<std::size_t>(r)] == pairs);
  }
  CHECK(std::accumulate(dealt.begin(), dealt.end(), std::int64_t{0}) == near);
  CHECK(near > static_cast<std::int64_t>(all.size()));  // rank 5 meets every run
  // The owner's count on rank 0's part: the root's counts, then one short, then one over.
  DealtStretches mine;
  std::vector<std::int64_t> went;
  for (const auto i : part[0])
  {
    mine.list.push_back(all[static_cast<std::size_t>(i)]), mine.global.push_back(i);
    mine.rank_of.push_back(rank_of[static_cast<std::size_t>(i)]);
    went.push_back((mine.rank_of.back() == 0) ? dealt[static_cast<std::size_t>(i)] : 0);
  }
  CHECK(DealtRunsNotDealt(mine, went, boxes, tau, 0).empty());
  const auto own =
      std::find(mine.rank_of.begin(), mine.rank_of.end(), 0) - mine.rank_of.begin();
  REQUIRE(static_cast<std::size_t>(own) < mine.list.size());
  went[static_cast<std::size_t>(own)] -= 1;
  CHECK_THAT(DealtRunsNotDealt(mine, went, boxes, tau, 0),
             Catch::Matchers::ContainsSubstring("is needed by the vertices of"));
  went[static_cast<std::size_t>(own)] += 2;
  CHECK_FALSE(DealtRunsNotDealt(mine, went, boxes, tau, 0).empty());
  went.pop_back();
  CHECK_THAT(DealtRunsNotDealt(mine, went, boxes, tau, 0),
             Catch::Matchers::ContainsSubstring("not one rank and one count a run"));
}

TEST_CASE(
    "IdentificationV2 stations: a rank's dealt part of the runs gives the whole list's "
    "stations",
    "[identificationv2][Serial][Parallel]")
{
  // Nine runs across the box (along x with four vertices, along y with three; at z = 0 and
  // at a cell's face): each rank's own runs come whole and the others as their near form
  // (the whole polyline); the stations of a rank's part are the whole list's, bit for bit,
  // on every partition (an empty root among them).
  std::vector<SectionStretch> stretches;
  const std::vector<std::vector<double>> groups = {{10, -5, 0}, {10, 5, 0}};
  for (int k = 0; k < 9; k++)
  {
    const double c = -6.0 + 1.5 * k, z = (k % 3 == 0) ? 0.0 : 2.0, x = 2.0 + 2 * k;
    const std::vector<double> line =
        (k % 2 == 0) ? std::vector<double>{1.0, c, z, 7.0, c, z, 13.0, c, z, 19.0, c, z}
                     : std::vector<double>{x, -7.0, z, x, 0.0, z, x, 7.0, z};
    stretches.push_back(Stretch(k, "sec", line, 1.0, 13.0, 1, 1, groups));
  }
  const double R = 1.0, tau = kInFaceToleranceOverR * R, ls = 1.0;
  const BoxSpec box;
  ForEachPartition(
      [&](bool renumbered) { return Box(box, renumbered); },
      [&](mfem::ParMesh &mesh)
      {
        const int rank = Mpi::Rank(mesh.GetComm());
        const auto blocks =
            OwnerBlocks(StretchWork(stretches, R), Mpi::Size(mesh.GetComm()));
        const auto whole = StationsOnMesh(mesh, stretches, blocks, 2, ls, tau);
        std::vector<ServedStretch> all;
        for (std::size_t i = 0; i < stretches.size() && Mpi::Root(mesh.GetComm()); i++)
        {
          all.emplace_back().owner = static_cast<std::int64_t>(i);
          all.back().builds = {"sec"}, all.back().stretch = stretches[i];
        }
        const auto dealt =
            DealServedStretches(all, blocks, MeshVertexBox(mesh, ls), tau, mesh.GetComm());
        CHECK(std::is_sorted(dealt.global.begin(), dealt.global.end()));
        std::vector<SectionStretch> local;
        std::size_t own = 0;
        for (std::size_t k = 0; k < dealt.list.size(); k++)
        {
          local.push_back(dealt.list[k].stretch);
          const auto g = static_cast<std::size_t>(dealt.global[k]);
          CHECK(dealt.rank_of[k] == blocks[g]);
          if (dealt.rank_of[k] == rank)  // an own run: whole, the same bytes
          {
            own++;
            std::vector<ServedStretch> mine = {dealt.list[k]}, theirs(1);
            theirs[0].owner = static_cast<std::int64_t>(g), theirs[0].builds = {"sec"};
            theirs[0].stretch = stretches[g];
            CHECK(PackServedStretches(mine) == PackServedStretches(theirs));
          }
          else  // a near run: its polyline and span alone
          {
            CHECK(dealt.list[k].builds.empty());
            CHECK(dealt.list[k].stretch.polyline == stretches[g].polyline);
            CHECK(dealt.list[k].stretch.xi1 == stretches[g].xi1);
          }
        }
        CHECK(own ==
              static_cast<std::size_t>(std::count(blocks.begin(), blocks.end(), rank)));
        const auto part =
            StationsOnMesh(mesh, local, dealt.rank_of, 2, ls, tau, dealt.global);
        for (std::size_t k = 0; k < dealt.list.size(); k++)
        {
          const auto &a = part[k], &b = whole[static_cast<std::size_t>(dealt.global[k])];
          CAPTURE(k, dealt.global[k]);
          CHECK(a.breakpoints == b.breakpoints);
          REQUIRE(a.stations.size() == b.stations.size());
          for (std::size_t j = 0; j < a.stations.size(); j++)
          {
            CHECK((a.stations[j].xi == b.stations[j].xi &&
                   a.stations[j].weight == b.stations[j].weight &&
                   a.stations[j].point == b.stations[j].point &&
                   a.stations[j].set == b.stations[j].set));
          }
        }
      });
}

TEST_CASE("IdentificationV2 stations: a rank's vertex box holds every vertex, the last one "
          "among them",
          "[identificationv2][Serial][Parallel]")
{
  // A known answer on every partition, with and without Nodes: each rank's last vertex
  // moved out to (40 + rank, -40, 40), alone beyond the box; the vertex box is the min /
  // max of WalkVertex over every vertex, in the length scale's units (2 here).
  const double ls = 2.0;
  constexpr double inf = std::numeric_limits<double>::infinity();
  ForEachPartition(
      [&](bool renumbered) { return Box(BoxSpec{}, renumbered); },
      [&](mfem::ParMesh &mesh)
      {
        const int nv = mesh.GetNV(), rank = Mpi::Rank(mesh.GetComm());
        const std::array<double, 3> far = {40.0 + rank, -40.0, 40.0};
        if (nv > 0 && mesh.GetNodes() != nullptr)
        {
          mfem::GridFunction &nodes = *mesh.GetNodes();
          mfem::Array<int> dofs;
          nodes.FESpace()->GetVertexDofs(nv - 1, dofs);
          for (int d = 0; d < 3; d++)
          {
            nodes(nodes.FESpace()->DofToVDof(dofs[0], d)) = far[d];
          }
        }
        else if (nv > 0)
        {
          std::copy(far.begin(), far.end(), mesh.GetVertex(nv - 1));
        }
        std::array<double, 6> want = {inf, inf, inf, -inf, -inf, -inf};
        for (int v = 0; v < nv; v++)
        {
          const auto x = WalkVertex(mesh, v);
          for (int c = 0; c < 3; c++)
          {
            want[c] = std::min(want[c], x[c] / ls);
            want[3 + c] = std::max(want[3 + c], x[c] / ls);
          }
        }
        const auto box = MeshVertexBox(mesh, ls);
        CAPTURE(rank, nv);
        CHECK(box == want);
        if (nv > 0)  // the moved vertex bounds the box alone
        {
          CHECK((box[3] == far[0] / ls && box[1] == far[1] / ls && box[5] == far[2] / ls));
        }
      });
}

TEST_CASE(
    "IdentificationV2 stations: a rank's dealt part that lacks runs names each run by "
    "its index in the whole list",
    "[identificationv2][Parallel]")
{
  // The box cut into slabs along x, one a rank; six runs, most of them short in x, so that
  // a rank's part lacks the runs its slab cannot meet and its list's places differ from the
  // whole list's: every vertex message names its run by the whole list's index, and the
  // stations of every part are the whole list's, bit for bit. Run 0 (rank 0's at every
  // count: the first owner's block) has five vertices, bent at x = 16 so that its last
  // segment lies in another rank's slab alone: a near form short of a vertex loses it.
  const int P = Mpi::Size(MPI_COMM_WORLD);
  const std::vector<std::vector<double>> groups = {{10, -5, 0}, {10, 5, 0}};
  const std::vector<std::array<double, 4>> runs = {{1, 7, -6, 0}, {13, 19, -3, 2},
                                                   {1, 19, 0, 0}, {12, 18, 3, 0},
                                                   {2, 8, 6, 2},  {14, 19, -6, 2}};
  const std::vector<double> bent = {1,  -4, -4, 6,  -4, -4, 11, -4,
                                    -4, 16, -4, -4, 16, 4,  -4};
  std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", bent, 0.5, 22.5, 1, 1, groups)};
  for (std::size_t k = 0; k < runs.size(); k++)
  {
    const auto &[x0, x1, y, z] = runs[k];
    const std::vector<double> line = {x0, y, z, x1, y, z};
    stretches.push_back(
        Stretch(static_cast<int>(k + 1), "sec", line, 0.5, x1 - x0 - 0.5, 1, 1, groups));
  }
  const double R = 1.0, tau = kInFaceToleranceOverR * R, ls = 1.0;
  const BoxSpec box;
  auto serial = Box(box, false);
  std::vector<int> partition;
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector c(3);
    serial.GetElementCenter(e, c);
    partition.push_back(std::clamp(static_cast<int>(c(0) * P / 20.0), 0, P - 1));
  }
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial, partition.data());
  const int rank = Mpi::Rank(mesh.GetComm());
  const auto blocks = OwnerBlocks(StretchWork(stretches, R), P);
  const auto whole = StationsOnMesh(mesh, stretches, blocks, 2, ls, tau);
  std::vector<ServedStretch> all;
  for (std::size_t i = 0; i < stretches.size() && Mpi::Root(mesh.GetComm()); i++)
  {
    all.emplace_back().owner = static_cast<std::int64_t>(i);
    all.back().builds = {"sec"}, all.back().stretch = stretches[i];
  }
  const auto dealt =
      DealServedStretches(all, blocks, MeshVertexBox(mesh, ls), tau, mesh.GetComm());
  std::vector<SectionStretch> local;
  for (const auto &s : dealt.list)
  {
    local.push_back(s.stretch);
  }
  double held = static_cast<double>(dealt.list.size()), at_other_place = 0.0;
  for (std::size_t k = 0; k < dealt.list.size(); k++)
  {
    at_other_place += (dealt.global[k] != static_cast<std::int64_t>(k)) ? 1.0 : 0.0;
  }
  Mpi::GlobalSum(1, &held, mesh.GetComm());
  Mpi::GlobalSum(1, &at_other_place, mesh.GetComm());
  if (P > 1)  // the fixture means what it says: parts lack runs, places differ
  {
    CHECK(held < static_cast<double>(P * stretches.size()));
    CHECK(at_other_place > 0.0);
  }
  const auto part = StationsOnMesh(mesh, local, dealt.rank_of, 2, ls, tau, dealt.global);
  std::size_t stations = 0;
  for (std::size_t k = 0; k < dealt.list.size(); k++)
  {
    const auto &a = part[k], &b = whole[static_cast<std::size_t>(dealt.global[k])];
    CAPTURE(rank, k, dealt.global[k]);
    CHECK(a.breakpoints == b.breakpoints);
    REQUIRE(a.stations.size() == b.stations.size());
    stations += a.stations.size();
    for (std::size_t j = 0; j < a.stations.size(); j++)
    {
      CHECK((a.stations[j].xi == b.stations[j].xi &&
             a.stations[j].weight == b.stations[j].weight &&
             a.stations[j].point == b.stations[j].point &&
             a.stations[j].set == b.stations[j].set));
    }
  }
  double total = static_cast<double>(stations);
  Mpi::GlobalSum(1, &total, mesh.GetComm());
  CHECK(total > 0.0);      // stations were formed (the runs meet the mesh's vertices)
  if (P > 1 && rank == 0)  // run 0's stations reach its last segment: another rank's
  {
    REQUIRE((!dealt.global.empty() && dealt.global[0] == 0 && dealt.rank_of[0] == 0));
    double last = 0.0;
    for (const auto &s : part[0].stations)
    {
      last = std::max(last, s.xi);
    }
    CHECK(last > 15.0 + tau);
  }
}

TEST_CASE("IdentificationV2 stations: a vertex's message for a run its owner does not hold "
          "stops the run on every rank",
          "[identificationv2][Parallel]")
{
  // One run along the box's whole length at z = 0, owned by the root: every rank holds it
  // but the root, whose list lacks it; the vertices of the other ranks on it name it to the
  // root.
  if (Mpi::Size(MPI_COMM_WORLD) < 2)
  {
    return;
  }
  const std::vector<double> line = {-1.0, 0.0, 0.0, 21.0, 0.0, 0.0};
  const std::vector<SectionStretch> one = {Stretch(0, "sec", line, 0.0, 22.0, 1, 1, {})};
  const double tau = kInFaceToleranceOverR * 1.0;
  const BoxSpec box;
  auto serial = Box(box, false);
  std::vector<int> partition;  // the root's elements at x < 10, the others' beyond
  for (int e = 0; e < serial.GetNE(); e++)
  {
    mfem::Vector c(3);
    serial.GetElementCenter(e, c);
    partition.push_back((c(0) < 10.0) ? 0 : 1 + e % (Mpi::Size(MPI_COMM_WORLD) - 1));
  }
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial, partition.data());
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  const std::vector<SectionStretch> list = root ? std::vector<SectionStretch>{} : one;
  const std::vector<int> rank_of = root ? std::vector<int>{} : std::vector<int>{0};
  const std::vector<std::int64_t> global =
      root ? std::vector<std::int64_t>{} : std::vector<std::int64_t>{0};
  std::string text;  // every rank's: the stretch and the root named
  try
  {
    StationsOnMesh(mesh, list, rank_of, 2, 1.0, tau, global);
  }
  catch (const std::runtime_error &e)
  {
    text = e.what();
  }
  CHECK_THAT(text, Catch::Matchers::StartsWith("IDENTIFICATION v2 STOP in the serving: "));
  CHECK_THAT(text, Catch::Matchers::ContainsSubstring(
                       "names stretch 0 of the whole list, which rank 0 it was sent to"));
}

TEST_CASE(
    "IdentificationV2 stations: a run its non-root owner counts short of the boxes stops "
    "the run on every rank, named",
    "[identificationv2][Parallel]")
{
  // The deal's own check as DealServedStretches makes it: on the last rank one own run
  // (index 7 of the whole list) inside every rank's vertex box, its count one rank short;
  // every rank stops with the run, its owner and both counts named.
  const int P = Mpi::Size(MPI_COMM_WORLD), rank = Mpi::Rank(MPI_COMM_WORLD);
  if (P < 2)
  {
    return;
  }
  std::vector<double> boxes;
  for (int r = 0; r < P; r++)
  {
    boxes.insert(boxes.end(), {0.0, 0.0, 0.0, 1.0, 1.0, 1.0});
  }
  DealtStretches mine;
  std::vector<std::int64_t> went;
  if (rank == P - 1)
  {
    ServedStretch s;
    s.stretch.polyline = {0.4, 0.5, 0.5, 0.6, 0.5, 0.5};
    mine.list = {s}, mine.global = {7}, mine.rank_of = {rank}, went = {P - 2};
  }
  const double tau = kInFaceToleranceOverR * 1.0;
  std::string text;
  try
  {
    StopOnAnyRank(MPI_COMM_WORLD, DealtRunsNotDealt(mine, went, boxes, tau, rank));
  }
  catch (const std::runtime_error &e)
  {
    text = e.what();
  }
  CAPTURE(rank, P);
  CHECK_THAT(text, Catch::Matchers::ContainsSubstring(
                       "the section pass's run 7 (rank " + std::to_string(P - 1) +
                       ") is needed by the vertices of " + std::to_string(P - 1) +
                       " other ranks and was dealt to " + std::to_string(P - 2)));
}

TEST_CASE(
    "IdentificationV2 stations: the holders of a walk of a million pieces by their bytes",
    "[identificationv2][Serial][Parallel]")
{
  // The holders' count of one application (log only) on a walk of at least 10^6 pieces:
  // identical stretches of distinct owners through a box of 1-um cells (off its lattice's
  // planes: a wall's knots inside their leaves), as many as one
  // stretch's pieces make 10^6. Over the ranks the records sent are the records got, one
  // a piece (its id, t0, t1, the p + 1 values of the one field, the walls census's
  // report); the pieces by item are an index into the records got, one pointer a piece,
  // nothing beyond it; the seeds, their records and the walked lists are given back at
  // their last read: none is held when the values' exchange starts; every knot the walls
  // census reads from the pieces' reports holds its leaf's longest edge.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 2.9, 6, 6));
  BoxSpec box;
  box.n = {20, 16, 16};
  box.h = 1.0;
  auto serial = Box(box, false);
  mfem::ParMesh mesh(MPI_COMM_WORLD, serial);
  const double record = 3.0 + 3.0 + static_cast<double>(kWalkedKnotPieceValues);
  const auto walk = [&](std::int64_t count)
  {
    std::vector<SectionStretch> stretches;
    for (std::int64_t k = 0; k < count; k++)
    {
      stretches.push_back(Stretch(k, "sec", {0, 0.3, 0.2, 20, 0.3, 0.2}, 1.0, 19.0, 1, 1,
                                  {{10, -4.7, 0.2}, {10, 5.3, 0.2}}));
    }
    SectionApplicationBytes bytes;
    const auto run = RunStations(mesh, stretches, held, Quadratic, 2, 1.0, 0.0, {}, &bytes);
    std::array<double, 9> sum = {bytes.seeds,  bytes.walked, bytes.sent,       bytes.got,
                                 bytes.pieces, bytes.tables, bytes.at_exchange};
    for (const auto &a : run.apps)  // the census's knots: each read holds its leaf's edge
    {
      for (const auto &station : a.knot_edges)
      {
        for (const double e : station)
        {
          sum[7] += std::isfinite(e) ? 1.0 : 0.0;
          sum[8] += (std::isfinite(e) && e != std::sqrt(3.0)) ? 1.0 : 0.0;
        }
      }
    }
    Mpi::GlobalSum(9, sum.data(), mesh.GetComm());
    return sum;
  };
  const double one = walk(1)[3] / (8.0 * record);  // one stretch's pieces
  REQUIRE(one >= 100.0);
  const auto count = static_cast<std::int64_t>(std::ceil(1e6 / one));
  const auto sum = walk(count);
  const double pieces = sum[3] / (8.0 * record);
  CAPTURE(one, count, pieces, sum[0], sum[1], sum[4], sum[5], sum[6], sum[7], sum[8]);
  CHECK(pieces == one * static_cast<double>(count));
  CHECK(pieces >= 1e6);
  CHECK(sum[2] == sum[3]);
  CHECK(sum[4] == pieces * static_cast<double>(sizeof(const double *)));
  CHECK(sum[0] > 0.0);
  CHECK(sum[1] > 0.0);
  CHECK(sum[5] > 0.0);
  CHECK(sum[6] == 0.0);
  CHECK(sum[7] > 0.0);  // every cell of the box is a cube's tetrahedron: edge sqrt(3) um
  CHECK(sum[8] == 0.0);
}

TEST_CASE(
    "IdentificationV2 stations: a station's amplitudes consumed where its cell form's "
    "energy is formed, the same bits otherwise",
    "[identificationv2][Serial][Parallel]")
{
  // The walk told to consume the amplitudes (the serving's form) on a build whose cell form
  // is read (planted: D = its own SA Q of slot 0) and on one whose cell form is not: every
  // station and field whose amplitudes the walk forms keeps none; a p + 1 station (set 0)
  // of the first has its cell energy, OwnedCellEnergy of the amplitudes the walk not told
  // keeps, to the bit; no other has one; the loads, energies, group potentials and sums are
  // the same bits in both forms, in every partition.
  HeldEntries held;
  StoredBuild planted = SectionBuild("read", 3.0, 6, 6);
  planted.cell.state = CellState::kRead;
  planted.cell.sub_slots.resize(1);
  for (const auto &r : planted.stored.responses)
  {
    planted.cell.sub_slots[0].D =
        (r.type == "SA" && r.slot == 0) ? r.Q : planted.cell.sub_slots[0].D;
  }
  REQUIRE_FALSE(planted.cell.sub_slots[0].D.empty());
  held.builds.emplace("read", planted);
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "read", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}}),
      Stretch(5, "sec", {4, -5, 2, 4, 5, 2}, 0.0, 10.0, 1, 1, {{7, 0, 2}, {1, 0, 2}})};
  const BoxSpec box;
  const auto same = [](const std::vector<TypeEnergy> &a, const std::vector<TypeEnergy> &b)
  {
    bool equal = a.size() == b.size();
    for (std::size_t t = 0; equal && t < a.size(); t++)
    {
      equal = a[t].type == b[t].type && a[t].energy == b[t].energy;
    }
    return equal;
  };
  ForEachPartition([&](bool renumbered) { return Box(box, renumbered); },
                   [&](mfem::ParMesh &mesh)
                   {
                     const auto kept = RunStations(mesh, stretches, held, Quadratic, 2);
                     const auto used = RunStations(mesh, stretches, held, Quadratic, 2, 1.0,
                                                   0.0, {}, nullptr, true);
                     REQUIRE(kept.apps.size() == used.apps.size());
                     double formed = 0.0, untold = 0.0;
                     for (std::size_t a = 0; a < kept.apps.size(); a++)
                     {
                       const auto &k = kept.apps[a], &u = used.apps[a];
                       const bool read = stretches[k.stretch].build == "read";
                       REQUIRE(k.stations.size() == u.stations.size());
                       for (std::size_t j = 0; j < k.stations.size(); j++)
                       {
                         for (std::size_t f = 0; f < k.stations[j].fields.size(); f++)
                         {
                           const auto &x = k.stations[j].fields[f],
                                      &y = u.stations[j].fields.at(f);
                           CHECK((x.load == y.load && same(x.energies, y.energies) &&
                                  !x.cell && y.amplitudes.empty()));
                           const bool term = read && !x.amplitudes.empty() &&
                                             kept.stations[k.stretch].stations[j].set == 0;
                           CHECK(term == y.cell.has_value());
                           if (term)
                           {
                             CHECK(*y.cell == OwnedCellEnergy(planted.cell, x.amplitudes,
                                                              std::vector<int>{0}));
                           }
                           formed += term ? 1.0 : 0.0;
                           untold += (!term && !x.amplitudes.empty()) ? 1.0 : 0.0;
                         }
                       }
                       for (std::size_t f = 0; f < k.groups.size(); f++)
                       {
                         CHECK((k.groups[f].potential == u.groups.at(f).potential &&
                                k.groups[f].spread == u.groups[f].spread &&
                                same(k.sums.at(f)[0], u.sums.at(f)[0]) &&
                                same(k.sums[f][1], u.sums[f][1])));
                       }
                     }
                     std::array<double, 2> counts = {formed, untold};
                     Mpi::GlobalSum(2, counts.data(), mesh.GetComm());
                     CHECK(counts[0] > 0.0);
                     CHECK(counts[1] > 0.0);
                   });
}

TEST_CASE(
    "IdentificationV2 stations: a read cell form without its sub-slot keeps a station's "
    "amplitudes, forms no cell energy and is refused again where the records read them",
    "[identificationv2][Serial][Parallel]")
{
  // The walk told to consume the amplitudes on a build whose cell form is read but holds no
  // sub-slot: at a p + 1 station (set 0) the cell energy is refused (caught in the walk),
  // so its amplitudes are kept, bit for bit those of the walk not told, and it has no cell
  // energy; OwnedCellEnergy, the records' own reading of them, refuses them again; a p + 2
  // station (set 1) forms none and keeps none (nothing reads them), in every partition.
  HeldEntries held;
  StoredBuild planted = SectionBuild("read", 3.0, 6, 6);
  planted.cell.state = CellState::kRead;
  planted.cell.sub_slots.clear();
  held.builds.emplace("read", planted);
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "read", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}})};
  const BoxSpec box;
  ForEachPartition(
      [&](bool renumbered) { return Box(box, renumbered); },
      [&](mfem::ParMesh &mesh)
      {
        const auto kept = RunStations(mesh, stretches, held, Quadratic, 2);
        const auto used =
            RunStations(mesh, stretches, held, Quadratic, 2, 1.0, 0.0, {}, nullptr, true);
        REQUIRE(kept.apps.size() == used.apps.size());
        // set 0: with amplitudes, the same bits, a cell energy, refused again; set 1: with
        // amplitudes, consumed
        std::array<double, 6> n = {};
        for (std::size_t a = 0; a < kept.apps.size(); a++)
        {
          const auto &k = kept.apps[a], &u = used.apps[a];
          REQUIRE(k.stations.size() == u.stations.size());
          for (std::size_t j = 0; j < k.stations.size(); j++)
          {
            for (std::size_t f = 0; f < k.stations[j].fields.size(); f++)
            {
              const auto &x = k.stations[j].fields[f], &y = u.stations[j].fields.at(f);
              if (x.amplitudes.empty())
              {
                continue;
              }
              if (kept.stations.at(k.stretch).stations.at(j).set != 0)
              {
                n[4] += 1.0, n[5] += y.amplitudes.empty() ? 1.0 : 0.0;
                continue;
              }
              n[0] += 1.0;
              n[1] += (x.amplitudes.size() == y.amplitudes.size() &&
                       std::memcmp(x.amplitudes.data(), y.amplitudes.data(),
                                   sizeof(double) * x.amplitudes.size()) == 0)
                          ? 1.0
                          : 0.0;
              n[2] += y.cell.has_value() ? 1.0 : 0.0;
              try
              {
                OwnedCellEnergy(planted.cell, y.amplitudes, std::vector<int>{0});
              }
              catch (const std::logic_error &)
              {
                n[3] += 1.0;
              }
            }
          }
        }
        Mpi::GlobalSum(6, n.data(), mesh.GetComm());
        CAPTURE(n[0], n[1], n[2], n[3], n[4], n[5]);
        CHECK(n[0] > 0.0);
        CHECK(n[1] == n[0]);
        CHECK(n[2] == 0.0);
        CHECK(n[3] == n[0]);
        CHECK(n[4] > 0.0);
        CHECK(n[5] == n[4]);
      });
}
