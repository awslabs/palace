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
#include <functional>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2field.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walk.hpp"
#include "utils/communication.hpp"

using namespace palace;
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

// One run of the sections at their stations on `mesh` (um; R = 1 um): the owner blocks on
// the stretches' work, the stations of the current mesh, the field written into H1 of
// `order` on closed uniform nodes (a polynomial of dyadic coefficients on the dyadic box is
// then the same bits at every node of every partition), the application.
struct StationRun
{
  std::vector<int> blocks;
  std::vector<StretchStations> stations;
  std::vector<StretchApplication> apps;
};
StationRun RunStations(mfem::ParMesh &mesh, const std::vector<SectionStretch> &stretches,
                       const HeldEntries &held, const Field &g, int order)
{
  StationRun run;
  const double R = 1.0, tau = kInFaceToleranceOverR * R;
  run.blocks = OwnerBlocks(StretchWork(stretches, R), Mpi::Size(mesh.GetComm()));
  run.stations = StationsOnMesh(mesh, stretches, run.blocks, order, 1.0, tau);
  mfem::H1_FECollection fec(order, 3, mfem::BasisType::ClosedUniform);
  mfem::ParFiniteElementSpace fes(&mesh, &fec);
  mfem::ParGridFunction u(&fes);
  mfem::FunctionCoefficient c(g);
  u.ProjectCoefficient(c);
  const std::array<const mfem::ParGridFunction *, 1> fields = {&u};
  const std::array<double, 1> excitation = {1.0};
  run.apps = ApplySectionsAtStations(mesh, stretches, run.blocks, run.stations, held,
                                     fields, excitation, {tau, kDeltaOutOverR * R, 1.0});
  return run;
}

// The closed form of one station's load (design note 4.1): b_i = the integral of phi_i g
// over the placed wall, g evaluated directly, an 8-point rule a wall segment (exact to
// degree 15).
std::vector<double> ClosedFormLoad(const StoredBuild &b, const Station &st, int metal_side,
                                   int s_z, const Field &g)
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
    for (std::size_t r = 0; r < rule.x.size(); r++)
    {
      const double lam = 0.5 * (rule.x[r] + 1.0);
      mfem::Vector x(3);
      for (int c = 0; c < 3; c++)
      {
        x(c) = p[c] + lam * (q[c] - p[c]);
      }
      const double w = 0.5 * rule.w[r] * L * g(x);
      load[k] += w * (1.0 - lam);
      load[j] += w * lam;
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
  for (const auto &app : run.apps)
  {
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
      differing += (a.uncovered != r.uncovered || a.clipped != r.clipped);
      for (std::size_t f = 0; f < a.fields.size(); f++)
      {
        differing += (a.fields[f].load != r.fields[f].load ||
                      a.fields[f].amplitudes != r.fields[f].amplitudes);
        for (std::size_t t = 0; t < a.fields[f].energies.size(); t++)
        {
          differing += (a.fields[f].energies[t].energy != r.fields[f].energies[t].energy);
        }
      }
    }
    CHECK(differing == 0);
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
                       const HeldEntries &held, const Field &g)
{
  double worst = 0.0;
  for (const auto &app : run.apps)
  {
    REQUIRE(app.fallback.empty());
    const auto &s = stretches[app.stretch];
    const auto &b = held.builds.at(s.build);
    const int s_z = (s.substrate_side == 1) ? 1 : -1;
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
      const auto a = ProjectWallLoad(b.stored, b.prepared,
                                     ClosedFormLoad(b, st[j], s.metal_side, s_z, g), V);
      const auto E = OwnedSlotEnergies(b.stored, a, std::vector<int>{0});
      const auto &got = app.stations[j].fields[0];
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
  // and a mirrored substrate side (s_z = -1), along y on a node line; a synthetic section
  // of half-width 3 um, K = 6. Every station's K-vector equals the closed form (the wall's
  // loads integrated directly) within 1e-13; the sums too; the same bits in every
  // partition.
  HeldEntries held;
  held.builds.emplace("sec", SectionBuild("sec", 3.0, 6, 6));
  REQUIRE(held.builds.at("sec").prepared.accepted);
  const std::vector<SectionStretch> stretches = {
      Stretch(0, "sec", {0, 0, 0, 20, 0, 0}, 1.0, 19.0, 1, 1, {{10, -5, 0}, {10, 5, 0}}),
      Stretch(3, "sec", {2, 1, 1, 18, 1, 1}, 0.5, 15.5, -1, -1, {{9, 4, 1}, {9, -2, 1}}),
      Stretch(5, "sec", {4, -5, 2, 4, 5, 2}, 0.0, 10.0, 1, 1, {{7, 0, 2}, {1, 0, 2}})};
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
    ForEachPartition([&](bool renumbered) { return Box(box, renumbered); },
                     [&](mfem::ParMesh &mesh)
                     { CompareRuns(RunStations(mesh, stretches, held, g, p), reference); });
  }
}
