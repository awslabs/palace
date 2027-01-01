// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, the device stage's units read over the ranks of the root's spread
// (identificationv2devicestage.hpp): K2's own rows' cuts (SpreadOwnChainCuts) the same bits
// as OwnChainCuts, and the member triangles' near tests (SpreadNearTester) the same flags
// as AddFaceItems' and FacingFaces' own loops; each kernel refuses an item short or long; a
// cell met at its box's face is read in a part of the tree; a chip's counts under the law
// in bytes ([Long]). Hand-made inputs only. Run at 1, 2, 4 and 8 ranks: every rank opens
// the spread; the root alone calls.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <mpi.h>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2devicekernels.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2spread.hpp"
#include "utils/communication.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

template <class T>
bool SameBits(const std::vector<T> &a, const std::vector<T> &b)
{
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

// K2's inputs by hand: chains of n kept nodes each, even ones open hairpins (two legs
// `gap` apart, so that each sees the other within D), odd ones thin loops; a piece a kept
// segment; a part every kept segment of every chain (its chain's item), some parts not own
// (a non-finite u0); rows of random [lo, hi] (past the piece's ends too) on every piece
// against parts of its own chain and of the next one.
struct OwnProblem
{
  std::vector<KeptPolyline> kept;
  std::vector<GammaPiece> pieces;
  ItemBuild build;
  PartIntervals segment;
  double D = 1.0, tau_id = 1e-9;
};

OwnProblem MakeOwnProblem(int chains, int n, int rows_per_piece, double gap, unsigned seed)
{
  OwnProblem P;
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> jitter(-1e-3, 1e-3), unit(0.0, 1.0);
  std::vector<std::vector<std::int64_t>> parts(chains);
  for (int c = 0; c < chains; c++)
  {
    KeptPolyline kp;
    kp.loop = (c % 2) == 1;
    const double y0 = 10.0 * c;
    for (int k = 0; k < n; k++)
    {
      const double f = static_cast<double>(k) / static_cast<double>(n);
      Point3 x = kp.loop ? Point3{8.0 * std::cos(6.283185307179586 * f),
                                  y0 + gap * std::sin(6.283185307179586 * f), 0.0}
                         : (k < n / 2 ? Point3{8.0 * 2.0 * f, y0, 0.0}
                                      : Point3{8.0 * 2.0 * (1.0 - f), y0 + gap, 0.0});
      x[0] += jitter(rng), x[1] += jitter(rng);
      kp.x.push_back(x);
    }
    kp.s = {0.0};
    const int m = kp.loop ? n : n - 1;
    for (int k = 0; k < m; k++)
    {
      const Point3 &a = kp.x[k], &b = kp.x[(k + 1) % n];
      kp.length.push_back(std::sqrt(Dot(Minus(b, a), Minus(b, a))));
      if (k + 1 < n)
      {
        kp.s.push_back(kp.s.back() + kp.length.back());
      }
    }
    for (int k = 0; k < m; k++)
    {
      const Point3 &a = kp.x[k], &b = kp.x[(k + 1) % n];
      const double L = kp.length[k];
      P.pieces.push_back({c,
                          k,
                          kp.s[k],
                          L,
                          a,
                          b,
                          {(b[0] - a[0]) / L, (b[1] - a[1]) / L, (b[2] - a[2]) / L},
                          {0.0, 0.0, 1.0}});
      parts[c].push_back(static_cast<std::int64_t>(P.build.items.seg_a.size()));
      P.build.items.seg_a.push_back(a), P.build.items.seg_b.push_back(b);
      P.build.items.seg_item.push_back(c);
      P.build.seg_u0.push_back((k % 7 == 3) ? std::numeric_limits<double>::quiet_NaN()
                                            : kp.s[k]);
      P.build.seg_u1.push_back(kp.s[k] + L);
    }
    P.build.item_chain.push_back(c);
    P.kept.push_back(std::move(kp));
  }
  for (std::size_t g = 0; g < P.pieces.size(); g++)
  {
    const GammaPiece &pc = P.pieces[g];
    for (int i = 0; i < rows_per_piece; i++)
    {
      const auto &own = parts[(pc.chain + (i % 4 == 3 ? 1 : 0)) % chains];
      const double a = (unit(rng) * 1.4 - 0.2) * pc.L, b = (unit(rng) * 1.4 - 0.2) * pc.L;
      P.segment.piece.push_back(static_cast<std::int64_t>(g));
      P.segment.part.push_back(own[rng() % own.size()]);
      P.segment.lo.push_back(std::min(a, b)), P.segment.hi.push_back(std::max(a, b));
    }
  }
  return P;
}

// The rows reordered so that the rows whose cuts are not empty come last (each chain's last
// own row then has cuts where the chain has any): a row lost at a piece's end shows.
void ChangingRowsLast(OwnProblem &P)
{
  std::vector<std::size_t> quiet, changing;
  for (std::size_t r = 0; r < P.segment.piece.size(); r++)
  {
    const GammaPiece &pc = P.pieces[static_cast<std::size_t>(P.segment.piece[r])];
    const auto part = static_cast<std::size_t>(P.segment.part[r]);
    const bool cuts = IsOwnPart(pc, P.build, P.segment.part[r]) &&
                      !OwnRowCutsOf(pc, P.kept[static_cast<std::size_t>(pc.chain)],
                                    {P.build.items.seg_a[part], P.build.items.seg_b[part],
                                     P.build.seg_u0[part], P.build.seg_u1[part]},
                                    P.segment.lo[r], P.segment.hi[r], P.D, P.tau_id)
                           .s.empty();
    (cuts ? changing : quiet).push_back(r);
  }
  quiet.insert(quiet.end(), changing.begin(), changing.end());
  PartIntervals out;
  for (const std::size_t r : quiet)
  {
    out.piece.push_back(P.segment.piece[r]), out.part.push_back(P.segment.part[r]);
    out.lo.push_back(P.segment.lo[r]), out.hi.push_back(P.segment.hi[r]);
  }
  P.segment = std::move(out);
}

bool SameCuts(const OwnCuts &a, const OwnCuts &b)
{
  return SameBits(a.piece, b.piece) && SameBits(a.s, b.s) && a.own_rows == b.own_rows &&
         a.changing_rows == b.changing_rows;
}

// The near tests' inputs by hand: chains of kept segments in the plane z = 0 (their sheet
// normal nz = +z), and triangles about them: flat ones at heights in (tau, a_drive) over
// the sheet (PARALLEL), tilted ones (NON-COPLANAR), some far, some not members; the MFACE
// list the classification's triangles, the DFACE list its surface triangles (some metal).
struct NearProblem
{
  EdgeClassification c;
  ChainSet chains;
  DeviceMetal metal;
  KeptDevice device;
};

NearProblem MakeNearProblem(int chains, int n, int triangles, unsigned seed)
{
  NearProblem P;
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  for (int c = 0; c < chains; c++)
  {
    EdgeChain chain;
    chain.loop = false;
    for (int k = 0; k < n; k++)
    {
      chain.node.push_back(static_cast<std::int64_t>(P.c.node.size()));
      chain.kept.push_back(static_cast<std::size_t>(k));
      chain.piece.push_back(static_cast<std::int64_t>(P.c.n_metal.size()));
      P.c.node.push_back({0.5 * k + 0.01 * unit(rng), 3.0 * c + 0.2 * unit(rng), 0.0});
      P.c.n_metal.push_back({0.0, 1.0, 0.0});
    }
    P.chains.chains.push_back(std::move(chain));
  }
  const double X = 0.5 * n, Y = 3.0 * chains;
  for (int t = 0; t < 2 * triangles; t++)
  {
    const std::int64_t v = static_cast<std::int64_t>(P.c.node.size());
    const double x = unit(rng) * X, y = unit(rng) * Y - 1.0, h = unit(rng) * 1.5 - 0.2;
    const double tilt = (t % 3 == 0) ? 0.0 : (t % 3 == 1 ? 1e-9 : 0.6 * unit(rng));
    const double d = 0.05 + 0.3 * unit(rng);
    P.c.node.push_back({x, y, h});
    P.c.node.push_back({x + d, y, h + tilt});
    P.c.node.push_back({x, y + d, h});
    auto &list = (t < triangles) ? P.c.triangle : P.c.surface_triangle;
    list.push_back({v, v + 1, v + 2});
  }
  for (int t = 0; t < triangles; t++)
  {
    P.c.triangle_kind.push_back((t % 5 == 0) ? 0 : kKindMetal);
    P.metal.metal_kind.push_back((t % 11 == 0) ? 0 : 1);
    P.metal.exterior.push_back((t % 13 == 0) ? 1 : 0);
    P.device.outer_class.push_back(kOuterNone);
  }
  // Some surface triangles are the classification's metal ones (not DFACE members).
  for (int t = 0; t < triangles; t += 9)
  {
    P.c.surface_triangle[t] = P.c.triangle[t];
  }
  P.c.edge_tri_offsets = {0};
  P.c.surface_edge_tri_offsets = {0};
  return P;
}

}  // namespace

TEST_CASE("IdentificationV2 device spread: the own rows' cuts over the ranks are "
          "OwnChainCuts' to the bit",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    for (const auto &[chains, n, rows, gap] :
         {std::array<double, 4>{1, 40, 3, 0.5}, std::array<double, 4>{5, 64, 4, 0.7},
          std::array<double, 4>{4, 9, 4, 2.5}})
    {
      OwnProblem P = MakeOwnProblem(static_cast<int>(chains), static_cast<int>(n),
                                    static_cast<int>(rows), gap, 7);
      if (gap < 1.0 && chains > 1)
      {
        ChangingRowsLast(P);
      }
      const OwnCuts serial =
          OwnChainCuts(P.pieces, P.kept, P.build, P.segment, P.D, P.tau_id);
      std::int64_t read = -1;
      const OwnCuts dealt = SpreadOwnChainCuts(spread, P.pieces, P.kept, P.build, P.segment,
                                               P.D, P.tau_id, read);
      INFO("chains " << chains << ", own rows " << serial.own_rows << ", cuts "
                     << serial.s.size() << ", changing " << serial.changing_rows);
      CHECK(SameCuts(dealt, serial));
      CHECK(read == (spread.Size() > 1 ? serial.own_rows : 0));
      CHECK(serial.own_rows > 0);
      CHECK(serial.own_rows < static_cast<std::int64_t>(P.segment.piece.size()));
      if (gap < 1.0)
      {
        CHECK(serial.changing_rows > 0);  // the bisection reached
      }
    }
    // No own row: no call, nothing read.
    OwnProblem P = MakeOwnProblem(2, 8, 2, 0.5, 3);
    std::fill(P.build.seg_u0.begin(), P.build.seg_u0.end(),
              std::numeric_limits<double>::infinity());
    std::int64_t read = -1;
    const OwnCuts none = SpreadOwnChainCuts(spread, P.pieces, P.kept, P.build, P.segment,
                                            P.D, P.tau_id, read);
    CHECK(none.own_rows == 0);
    CHECK(none.s.empty());
    CHECK(read == 0);
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 device spread: the own rows' kernel is OwnRowCutsOf's and "
          "refuses an item short or long",
          "[identificationv2][Serial]")
{
  const OwnProblem P = MakeOwnProblem(1, 40, 1, 0.5, 5);
  const KeptPolyline &kp = P.kept[0];
  SpreadWriter w;
  w.Put(P.D), w.Put(P.tau_id);
  w.Put<std::uint8_t>(kp.loop ? 1 : 0), w.PutVector(kp.x), w.PutVector(kp.s),
      w.PutVector(kp.length);
  w.Put<std::uint64_t>(2);
  std::vector<OwnRowCuts> want;
  for (std::size_t r : {std::size_t(0), std::size_t(17)})
  {
    const GammaPiece &g = P.pieces[static_cast<std::size_t>(P.segment.piece[r])];
    const auto part = static_cast<std::size_t>(P.segment.part[r]);
    w.Put(g.chain), w.Put(g.k), w.Put(g.t0), w.Put(g.L), w.Put(g.p), w.Put(g.q), w.Put(g.u),
        w.Put(g.nz);
    const OwnRowPart own{P.build.items.seg_a[part], P.build.items.seg_b[part],
                         P.build.seg_u0[part], P.build.seg_u1[part]};
    w.Put(own.a), w.Put(own.b), w.Put(own.u0), w.Put(own.u1);
    w.Put(P.segment.lo[r]), w.Put(P.segment.hi[r]);
    want.push_back(
        OwnRowCutsOf(g, kp, own, P.segment.lo[r], P.segment.hi[r], P.D, P.tau_id));
  }
  const std::string reply = OwnRowCutsKernel(w.out);
  SpreadReader in{reply};
  const auto changed = in.Vector<std::uint8_t>();
  const auto count = in.Vector<std::uint64_t>();
  const auto s = in.Vector<double>();
  REQUIRE(changed.size() == 2);
  CHECK(changed[0] == want[0].changed);
  CHECK(changed[1] == want[1].changed);
  REQUIRE(count == std::vector<std::uint64_t>{want[0].s.size(), want[1].s.size()});
  std::vector<double> all = want[0].s;
  all.insert(all.end(), want[1].s.begin(), want[1].s.end());
  CHECK(SameBits(s, all));
  CHECK_THROWS_AS(OwnRowCutsKernel(std::string_view(w.out).substr(0, w.out.size() - 1)),
                  std::runtime_error);
  CHECK_THROWS_AS(OwnRowCutsKernel(w.out + "x"), std::runtime_error);
}

TEST_CASE("IdentificationV2 device spread: the near tests over the ranks are FacingFaces' "
          "and AddFaceItems' own loops",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    for (const auto &[chains, n, triangles] :
         {std::array<int, 3>{1, 6, 5}, std::array<int, 3>{3, 40, 900},
          std::array<int, 3>{6, 25, 4000}})
    {
      const NearProblem P = MakeNearProblem(chains, n, triangles, 13);
      const std::vector<GammaPiece> pieces = GammaPieces(P.c, P.chains);
      NearSpreadCount count;
      const NearTester tester = SpreadNearTester(spread, count);
      const FacingTriangles a = FacingFaces(P.c, P.metal, pieces, 1e-3, 1.0),
                            b = FacingFaces(P.c, P.metal, pieces, 1e-3, 1.0, &tester);
      INFO("triangles " << triangles << ", facing " << a.tri.size() << ", members "
                        << count.members);
      CHECK(SameBits(a.tri, b.tri));
      CHECK(SameBits(a.kind, b.kind));
      CHECK(count.members > 0);
      CHECK(count.read == (spread.Size() > 1 ? count.members : 0));
      if (triangles > 100)
      {
        CHECK(a.tri.size() > 0);
      }
      ItemBuild x, y;
      const std::array<double, 6> box{-50.0, 50.0, -50.0, 50.0, -50.0, 50.0};
      AddFaceItems(x, P.c, P.chains, P.metal, P.device, box, 1e-3, 0.8);
      NearSpreadCount items_count;
      const NearTester items_tester = SpreadNearTester(spread, items_count);
      AddFaceItems(y, P.c, P.chains, P.metal, P.device, box, 1e-3, 0.8, &items_tester);
      CHECK(SameBits(x.items.kind, y.items.kind));
      CHECK(SameBits(x.items.tri, y.items.tri));
      CHECK(SameBits(x.items.tri_item, y.items.tri_item));
      CHECK(SameBits(x.items.plane_p0, y.items.plane_p0));
      CHECK(SameBits(x.items.plane_n, y.items.plane_n));
      CHECK(SameBits(x.items.flags, y.items.flags));
      CHECK(items_count.read == (spread.Size() > 1 ? items_count.members : 0));
      if (triangles > 100)
      {
        CHECK(std::count(x.items.kind.begin(), x.items.kind.end(), kItemMFace) > 0);
        CHECK(std::count(x.items.kind.begin(), x.items.kind.end(), kItemDFace) > 0);
      }
    }
    // A query the spread cannot read (its members not one a triangle): nothing returned,
    // the members counted, none read.
    const NearProblem P = MakeNearProblem(1, 6, 5, 2);
    const std::vector<GammaPiece> pieces = GammaPieces(P.c, P.chains);
    const std::vector<int> short_members(P.c.triangle.size() - 1, 0);
    NearSpreadCount count;
    const NearTester tester = SpreadNearTester(spread, count);
    const PieceTree tree;
    CHECK_FALSE(tester({&P.c.node, &P.c.triangle, &short_members, &pieces, &tree,
                        NearKind::kParallel, 1e-3, 1.0})
                    .has_value());
    CHECK(count.members == static_cast<std::int64_t>(short_members.size()));
    CHECK(count.read == 0);
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 device spread: a facing triangle at the reach exactly is read "
          "over the ranks as on the root",
          "[identificationv2][Serial][Parallel]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    // A chain piece at the height 0.5 over a metal triangle, a_drive = 0.5: the triangle's
    // widened box meets the piece's leaf at its top face only, and the distance is 0.5.
    EdgeClassification c;
    c.node = {{0.0, 0.0, 0.5}, {1.0, 0.0, 0.5}, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0},
              {0.0, 1.0, 0.0}, {5.0, 5.0, 0.0}, {6.0, 5.0, 0.0}, {5.0, 6.0, 0.0}};
    c.n_metal = {{0.0, 1.0, 0.0}, {0.0, 1.0, 0.0}};
    c.triangle = {{2, 3, 4}, {5, 6, 7}};
    c.triangle_kind.assign(2, kKindMetal);
    c.surface_triangle = {{5, 6, 7}};
    ChainSet chains;
    EdgeChain chain;
    chain.node = {0, 1}, chain.kept = {0, 1}, chain.piece = {0, 1};
    chains.chains.push_back(chain);
    DeviceMetal metal;
    metal.metal_kind.assign(2, 1);
    metal.exterior.assign(2, 0);
    const std::vector<GammaPiece> pieces = GammaPieces(c, chains);
    REQUIRE(pieces.size() == 1);
    NearSpreadCount count;
    const NearTester tester = SpreadNearTester(spread, count);
    const FacingTriangles a = FacingFaces(c, metal, pieces, 1e-3, 0.5),
                          b = FacingFaces(c, metal, pieces, 1e-3, 0.5, &tester);
    REQUIRE(a.tri.size() == 1);  // the triangle under the piece; not the far one
    CHECK(SameBits(a.tri, b.tri));
    CHECK(SameBits(a.kind, b.kind));
    CHECK(count.members == 2);  // the two MFACE members (the DFACE one is metal)
  }
  spread.Finish();
}

TEST_CASE("IdentificationV2 device spread: a cell met at its box's face and a piece at the "
          "reach are read in a part of the tree; the near kernel refuses a bad item",
          "[identificationv2][Serial]")
{
  const std::array<Point3, 3> t = {Point3{0.0, 0.0, 0.0}, Point3{1.0, 0.0, 0.0},
                                   Point3{0.0, 1.0, 0.0}};
  const double r = 0.5, tau = 1e-3;
  const auto [lo, hi] = NearBox(t, r);
  CHECK(lo == Point3{-0.5, -0.5, -0.5});
  CHECK(hi == Point3{1.5, 1.5, 0.5});
  // A piece over the triangle at the height r exactly (its leaf's box meets the widened box
  // at its top face only; its squared distance is r * r) and one an ulp above it.
  GammaPiece at;
  at.p = {0.0, 0.0, 0.5}, at.q = {1.0, 0.0, 0.5}, at.nz = {0.0, 0.0, 1.0};
  GammaPiece above = at;
  above.p[2] = above.q[2] = std::nextafter(0.5, 1.0);
  const std::vector<GammaPiece> pieces = {above, at};
  PieceTree both, far, stub;
  both.cell = {{at.p, above.q, 0, 2, 1, 2},
               {above.p, above.q, 0, 1, 0, 0},
               {at.p, at.q, 1, 2, 0, 0}};
  both.id = {0, 1};
  far.cell = {{above.p, above.q, 0, 1, 0, 0}};
  far.id = {0};
  stub = both;
  stub.cell[2].begin = stub.cell[2].end = 0;  // its leaf without pieces
  for (const NearKind kind : {NearKind::kNonCoplanar, NearKind::kParallel})
  {
    CHECK(NearInTree(t, kind, tau, r, both, pieces));
    CHECK_FALSE(NearInTree(t, kind, tau, r, far, pieces));
    CHECK_FALSE(NearInTree(t, kind, tau, r, stub, pieces));
  }
  // Coplanar with the sheet: neither predicate holds (no vertex off the plane; the least
  // height not above tau).
  GammaPiece flat = at;
  flat.p[2] = flat.q[2] = 0.0;
  PieceTree one;
  one.cell = {{flat.p, flat.q, 0, 1, 0, 0}};
  one.id = {0};
  CHECK_FALSE(NearInTree(t, NearKind::kNonCoplanar, tau, r, one, {flat}));
  CHECK_FALSE(NearInTree(t, NearKind::kParallel, tau, r, one, {flat}));
  // The kernel: its answers are NearInTree's; a kind, a link or a byte wrong stops.
  using Link = std::array<std::uint64_t, 4>;
  const auto item =
      [&](NearKind kind, const Link &root, std::uint64_t end, const std::string &x)
  {
    SpreadWriter w;
    w.Put(kind), w.Put(tau), w.Put(r);
    w.PutVector(std::vector<std::array<Point3, 3>>{t, t});
    w.PutVector(std::vector<std::array<Point3, 2>>{
        {at.p, above.q}, {above.p, above.q}, {at.p, at.q}});
    w.PutVector(std::vector<Link>{root, {0, 1, 0, 0}, {1, end, 0, 0}});
    w.PutVector(std::vector<std::array<Point3, 3>>{{above.p, above.q, above.nz},
                                                   {at.p, at.q, at.nz}});
    return w.out + x;
  };
  const Link good{0, 0, 1, 2};
  const std::string reply = NearTrianglesKernel(item(NearKind::kParallel, good, 2, ""));
  SpreadReader in{reply};
  CHECK(in.Vector<std::uint8_t>() == std::vector<std::uint8_t>{1, 1});
  CHECK_THROWS_AS(NearTrianglesKernel(item(static_cast<NearKind>(7), good, 2, "")),
                  std::runtime_error);
  CHECK_THROWS_AS(NearTrianglesKernel(item(NearKind::kParallel, {0, 0, 0, 1}, 2, "")),
                  std::runtime_error);  // a child before its cell: a walk that returns
  CHECK_THROWS_AS(NearTrianglesKernel(item(NearKind::kParallel, {0, 0, 1, 3}, 2, "")),
                  std::runtime_error);  // a child beyond the cells
  CHECK_THROWS_AS(NearTrianglesKernel(item(NearKind::kParallel, good, 3, "")),
                  std::runtime_error);  // a leaf beyond the pieces
  CHECK_THROWS_AS(NearTrianglesKernel(item(NearKind::kParallel, good, 2, "x")),
                  std::runtime_error);
}

TEST_CASE(
    "IdentificationV2 device spread: a chip's counts of own rows and member triangles "
    "read over the ranks in calls under the law in bytes",
    "[identificationv2][Serial][Parallel][Long]")
{
  MPI_Comm comm = Mpi::World();
  RootSpread spread(comm);
  if (Mpi::Root(comm))
  {
    // The second chip's counts: 584 chains of 239 kept nodes (its 139,591 kept nodes),
    // seven rows a piece (about its 707,368 own rows).
    const OwnProblem P = MakeOwnProblem(584, 239, 7, 0.6, 29);
    const OwnCuts serial =
        OwnChainCuts(P.pieces, P.kept, P.build, P.segment, P.D, P.tau_id);
    std::int64_t read = -1;
    const OwnCuts dealt = SpreadOwnChainCuts(spread, P.pieces, P.kept, P.build, P.segment,
                                             P.D, P.tau_id, read);
    INFO("own rows " << serial.own_rows << ", cuts " << serial.s.size());
    CHECK(serial.own_rows > 600000);
    CHECK(SameCuts(dealt, serial));
    CHECK(read == (spread.Size() > 1 ? serial.own_rows : 0));
    // Two million triangles a list (the chip's 7,370,428 members over its four lists):
    // their items (72 B a triangle) take several calls.
    const NearProblem Q = MakeNearProblem(40, 400, 2000000, 31);
    const std::vector<GammaPiece> pieces = GammaPieces(Q.c, Q.chains);
    NearSpreadCount count;
    const NearTester tester = SpreadNearTester(spread, count);
    const FacingTriangles a = FacingFaces(Q.c, Q.metal, pieces, 1e-3, 1.0),
                          b = FacingFaces(Q.c, Q.metal, pieces, 1e-3, 1.0, &tester);
    INFO("members " << count.members << ", facing " << a.tri.size());
    CHECK(count.members * 72 > static_cast<std::int64_t>(kSpreadCallBytes));
    CHECK(SameBits(a.tri, b.tri));
    CHECK(SameBits(a.kind, b.kind));
    CHECK(count.read == (spread.Size() > 1 ? count.members : 0));
  }
  spread.Finish();
}
