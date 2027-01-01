// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "linalg/blrsymmetric.hpp"
#include "linalg/lowertriangle.hpp"
#include "utils/communication.hpp"

namespace palace
{

namespace
{

using cplx = std::complex<double>;
using Map = std::vector<std::vector<std::pair<int, double>>>;

// A pseudo-random value in [0, 1) from (k, d).
double Unit(int k, int d)
{
  const double a = std::sin(12.9898 * k + 78.233 * d + 1.0) * 43758.5453;
  return a - std::floor(a);
}

// Points in a long box, so that most pairs of clusters lie apart.
std::vector<std::array<double, 3>> Points(int n)
{
  std::vector<std::array<double, 3>> p(n);
  for (int k = 0; k < n; k++)
  {
    p[k] = {16.0 * Unit(k, 0), Unit(k, 1), Unit(k, 2)};
  }
  return p;
}

// Symmetric kernels of the distance, smooth off the diagonal.
template <typename T>
T Kernel(const std::vector<std::array<double, 3>> &p, int a, int b, int kind)
{
  double r2 = 0.0;
  for (int d = 0; d < 3; d++)
  {
    r2 += (p[a][d] - p[b][d]) * (p[a][d] - p[b][d]);
  }
  const double k1 = std::exp(-std::sqrt(r2)) + ((a == b) ? 1.0 : 0.0),
               k2 = 1.0 / (1.0 + r2);
  if constexpr (std::is_same_v<T, double>)
  {
    return (kind == 0) ? k1 : k2;
  }
  else
  {
    return (kind == 0) ? cplx(k1, 0.3 * k2) : cplx(k2, -0.2 * k1);
  }
}

// The share of this process of the lower triangle of the n x n matrix of entries f(a, b).
template <typename T, typename F>
std::vector<T> Share(MPI_Comm comm, int n, F f)
{
  const auto range = TriangleShare(n, comm);
  auto [a, b] = TriangleEntry(n, range[0]);
  std::vector<T> s;
  for (long long e = range[0]; e < range[1]; e++)
  {
    s.push_back(f(static_cast<int>(a), static_cast<int>(b)));
    if (++a == n)
    {
      a = ++b;
    }
  }
  return s;
}

// The matrix of the blocks of a layout that dense(b, D) gives, on root (n x n,
// column-major), through the map to.
std::vector<cplx> Gather(const BlrLayout &layout, int n,
                         const std::function<void(long long, std::vector<cplx> &)> &dense,
                         const Map &to = {})
{
  std::vector<cplx> y(Mpi::Root(layout.GetComm()) ? static_cast<std::size_t>(n) * n : 0,
                      0.0);
  layout.ToTarget(
      dense, to, [](int, int) { return 0; },
      [n](int g, int h) { return g + static_cast<std::size_t>(n) * h; }, y);
  return y;
}

}  // namespace

TEST_CASE("Points bisected into clusters", "[blrsymmetric][Serial]")
{
  const int n = 1000, leaf = 37;
  const auto p = Points(n);
  const auto cl = BisectPoints(p, leaf);
  CHECK(cl.Size() >= n / leaf);
  std::vector<int> seen(n, 0);
  for (int i = 0; i < cl.Size(); i++)
  {
    CHECK(cl.Length(i) >= 1);
    CHECK(cl.Length(i) <= leaf);
  }
  for (int k = 0; k < n; k++)
  {
    seen[cl.perm[k]]++;
  }
  for (int g = 0; g < n; g++)
  {
    CHECK(seen[g] == 1);
    CHECK(cl.perm[cl.offset[cl.cluster[g]] + cl.place[g]] == g);
  }
  // The first bisection is along the box's long side, its halves apart there.
  double lo_max = 0.0, hi_min = 16.0;
  for (int k = 0; k < n; k++)
  {
    (k < n / 2) ? lo_max = std::max(lo_max, p[cl.perm[k]][0])
                : hi_min = std::min(hi_min, p[cl.perm[k]][0]);
  }
  CHECK(lo_max <= hi_min);
  CHECK(BisectPoints({}, 4).Size() == 0);
  CHECK(BisectPoints(Points(5), 10).Size() == 1);
}

TEMPLATE_TEST_CASE("Block low-rank symmetric matrices from their shares",
                   "[blrsymmetric][Serial][Parallel]", double, cplx)
{
  using T = TestType;
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const int n = 400;
  const auto p = Points(n);
  auto layout = std::make_shared<const BlrLayout>(comm, BisectPoints(p, 64));
  auto f0 = [&](int a, int b) { return Kernel<T>(p, a, b, 0); };
  auto f1 = [&](int a, int b) { return Kernel<T>(p, a, b, 1); };
  double fro = 0.0;
  for (int a = 0; a < n; a++)
  {
    for (int b = 0; b < n; b++)
    {
      fro += std::norm(f0(a, b));
    }
  }
  fro = std::sqrt(fro);
  auto dense_of = [](const BlrSymmetric<T> &S, cplx a = 1.0)
  { return [&S, a](long long b, std::vector<cplx> &D) { S.AddBlock(b, a, D); }; };
  auto max_error = [&](const std::vector<cplx> &y, auto f)
  {
    double err = 0.0;
    for (int b = 0; b < n && root; b++)
    {
      for (int a = 0; a < n; a++)
      {
        err =
            std::max(err, std::abs(y[a + static_cast<std::size_t>(n) * b] - cplx(f(a, b))));
      }
    }
    return err;
  };

  // Exact, every block dense.
  const BlrSymmetric<T> exact(layout, Share<T>(comm, n, f0), 0.0);
  CHECK(max_error(Gather(*layout, n, dense_of(exact)), f0) <= 1.0e-15 * fro);

  // Compressed within thr: every entry within it, and fewer entries held.
  const double thr = 1.0e-8 * fro;
  const BlrSymmetric<T> S0(layout, Share<T>(comm, n, f0), thr);
  const auto y0 = Gather(*layout, n, dense_of(S0));
  CHECK(max_error(y0, f0) <= thr);
  long long held = static_cast<long long>(S0.Entries()),
            full = static_cast<long long>(exact.Entries());
  Mpi::GlobalSum(1, &held, comm);
  Mpi::GlobalSum(1, &full, comm);
  CHECK(held < full);

  // The ranks of the blocks those of one process holding all of them: the compression is
  // independent of the partition.
  std::vector<int> ranks, counts(Mpi::Size(comm)), displs(Mpi::Size(comm));
  for (const auto &blk : S0.Blocks())
  {
    ranks.push_back(blk.rank);
  }
  for (int q = 0; q < Mpi::Size(comm); q++)
  {
    counts[q] = static_cast<int>(layout->First(q + 1) - layout->First(q));
    displs[q] = static_cast<int>(layout->First(q));
  }
  std::vector<int> all(root ? layout->NumBlocks() : 0);
  MPI_Gatherv(ranks.data(), static_cast<int>(ranks.size()), MPI_INT, all.data(),
              counts.data(), displs.data(), MPI_INT, 0, comm);
  if (root)
  {
    auto serial = std::make_shared<const BlrLayout>(MPI_COMM_SELF, BisectPoints(p, 64));
    const BlrSymmetric<T> Ss(serial, Share<T>(MPI_COMM_SELF, n, f0), thr);
    int compressed = 0;
    for (long long b = 0; b < layout->NumBlocks(); b++)
    {
      CHECK(all[b] == Ss.Blocks()[b].rank);
      compressed += (all[b] >= 0);
    }
    CHECK(compressed > 0);
  }

  // Products, summed over the processes, those of the matrix the blocks hold, also when
  // given its blocks.
  std::vector<cplx> x(n);
  for (int k = 0; k < n; k++)
  {
    x[k] = cplx(Unit(k, 5) - 0.5, Unit(k, 6) - 0.5);
  }
  auto product = [&](const BlrSymmetric<T> &S)
  {
    std::vector<cplx> y(n, 0.0);
    if constexpr (std::is_same_v<T, double>)
    {
      std::vector<double> xr(n), yr(n, 0.0);
      for (int k = 0; k < n; k++)
      {
        xr[k] = x[k].real();
      }
      S.AddMult(xr, yr);
      Mpi::GlobalSum(n, yr.data(), comm);
      std::vector<cplx> yc(n, 0.0);
      S.AddMult(x, yc);
      Mpi::GlobalSum(n, yc.data(), comm);
      for (int k = 0; k < n; k++)
      {
        CHECK(std::abs(yr[k] - yc[k].real()) <= 1.0e-13 * fro);
        y[k] = yc[k];
      }
    }
    else
    {
      S.AddMult(x, y);
      Mpi::GlobalSum(n, y.data(), comm);
    }
    return y;
  };
  std::vector<cplx> y0_all(y0);
  y0_all.resize(static_cast<std::size_t>(n) * n);
  Mpi::Broadcast(n * n, y0_all.data(), 0, comm);
  {
    const auto y = product(S0);
    auto blocks = S0.Blocks();
    const auto y2 = product(BlrSymmetric<T>(layout, std::move(blocks)));
    for (int a = 0; a < n; a++)
    {
      cplx ref = 0.0;
      for (int b = 0; b < n; b++)
      {
        ref += y0_all[a + static_cast<std::size_t>(n) * b] * x[b];
      }
      CHECK(std::abs(y[a] - ref) <= 1.0e-12 * fro);
      CHECK(y2[a] == y[a]);
    }
  }

  // A combination of two matrices with complex coefficients, through a map of the DOFs: a
  // signed permutation with a block of two.
  const BlrSymmetric<T> S1(layout, Share<T>(comm, n, f1), thr);
  const cplx a0(1.5, -0.5), a1(0.0, 0.25);
  Map to(n);
  for (int a = 0; a < n; a++)
  {
    to[a] = {{(a * 7 + 3) % n, (a % 3 == 0) ? -1.0 : 1.0}};
  }
  to[10] = {{(10 * 7 + 3) % n, 0.6}, {(11 * 7 + 3) % n, 0.8}};
  to[11] = {{(10 * 7 + 3) % n, -0.8}, {(11 * 7 + 3) % n, 0.6}};
  const auto y = Gather(
      *layout, n,
      [&](long long b, std::vector<cplx> &D)
      {
        S0.AddBlock(b, a0, D);
        S1.AddBlock(b, a1, D);
      },
      to);
  if (root)
  {
    // C (a0 S0 + a1 S1) C^T with C_ga the coefficient of g in to[a].
    std::vector<cplx> ref(static_cast<std::size_t>(n) * n, 0.0);
    for (int b = 0; b < n; b++)
    {
      for (int a = 0; a < n; a++)
      {
        const cplx s = a0 * cplx(f0(a, b)) + a1 * cplx(f1(a, b));
        for (const auto &[g, cg] : to[a])
        {
          for (const auto &[h, ch] : to[b])
          {
            ref[g + static_cast<std::size_t>(n) * h] += cg * ch * s;
          }
        }
      }
    }
    double err = 0.0;
    for (std::size_t q = 0; q < ref.size(); q++)
    {
      err = std::max(err, std::abs(y[q] - ref[q]));
    }
    CHECK(err <= 4.0 * thr);
  }

  // Real matrices with real coefficients onto a real target, through the same map.
  if constexpr (std::is_same_v<T, double>)
  {
    std::vector<double> yr(root ? static_cast<std::size_t>(n) * n : 0, 0.0);
    layout->ToTarget<double>(
        [&](long long b, std::vector<double> &D)
        {
          S0.AddBlock(b, 1.5, D);
          S1.AddBlock(b, -0.25, D);
        },
        to, [](int, int) { return 0; },
        [n](int g, int h) { return g + static_cast<std::size_t>(n) * h; }, yr);
    if (root)
    {
      double err = 0.0;
      std::vector<double> ref(static_cast<std::size_t>(n) * n, 0.0);
      for (int b = 0; b < n; b++)
      {
        for (int a = 0; a < n; a++)
        {
          for (const auto &[g, cg] : to[a])
          {
            for (const auto &[h, ch] : to[b])
            {
              ref[g + static_cast<std::size_t>(n) * h] +=
                  cg * ch * (1.5 * f0(a, b) - 0.25 * f1(a, b));
            }
          }
        }
      }
      for (std::size_t q = 0; q < ref.size(); q++)
      {
        err = std::max(err, std::abs(yr[q] - ref[q]));
      }
      CHECK(err <= 4.0 * thr);
    }
  }
}

TEMPLATE_TEST_CASE("Block low-rank symmetric matrices with zero and dense couplings",
                   "[blrsymmetric][Serial][Parallel]", double, cplx)
{
  // Two clusters apart, coupled by nothing (a block of rank 0) or by a block of full rank
  // (held dense): the blocks are the matrix exactly (its entries computed once, as the
  // compiler may round them differently where they are computed again), and its products
  // those of the matrix.
  using T = TestType;
  MPI_Comm comm = Mpi::World();
  const bool root = Mpi::Root(comm);
  const bool coupled = GENERATE(false, true);
  const int n = 100, half = n / 2;
  std::vector<std::array<double, 3>> p(n);
  for (int k = 0; k < n; k++)
  {
    p[k] = {((k < half) ? 0.0 : 100.0) + Unit(k, 0), Unit(k, 1), Unit(k, 2)};
  }
  auto layout = std::make_shared<const BlrLayout>(comm, BisectPoints(p, half));
  REQUIRE(layout->Clusters().Size() == 2);
  std::vector<T> F(static_cast<std::size_t>(n) * n, T(0.0));
  for (int b = 0; b < n; b++)
  {
    for (int a = b; a < n; a++)
    {
      if ((a < half) != (b < half) && !coupled)
      {
        continue;
      }
      const double v = Unit(b * n + a, 3) - 0.5 + ((a == b) ? 4.0 : 0.0);
      T e;
      if constexpr (std::is_same_v<T, double>)
      {
        e = v;
      }
      else
      {
        e = cplx(v, 0.5 * Unit(b * n + a, 4));
      }
      F[a + static_cast<std::size_t>(n) * b] = F[b + static_cast<std::size_t>(n) * a] = e;
    }
  }
  auto f = [&F, n](int a, int b) { return F[a + static_cast<std::size_t>(n) * b]; };
  const BlrSymmetric<T> S(layout, Share<T>(comm, n, f), 1.0e-12);
  for (std::size_t k = 0; k < S.Blocks().size(); k++)
  {
    const auto [i, j] = layout->Block(layout->LocalFirst() + static_cast<long long>(k));
    CHECK(S.Blocks()[k].rank == ((i != j && !coupled) ? 0 : -1));
  }
  const auto y = Gather(*layout, n, [&S](long long b, std::vector<cplx> &D)
                        { S.AddBlock(b, cplx(1.0), D); });
  std::vector<cplx> x(n), Sx(n, 0.0);
  for (int k = 0; k < n; k++)
  {
    x[k] = cplx(Unit(k, 5) - 0.5, Unit(k, 6) - 0.5);
  }
  S.AddMult(x, Sx);
  Mpi::GlobalSum(n, Sx.data(), comm);
  bool exact = true;
  double err = 0.0;
  for (int a = 0; a < n; a++)
  {
    cplx ref = 0.0;
    for (int b = 0; b < n; b++)
    {
      ref += cplx(f(a, b)) * x[b];
      exact = exact && (!root || y[a + static_cast<std::size_t>(n) * b] == cplx(f(a, b)));
    }
    err = std::max(err, std::abs(Sx[a] - ref));
  }
  CHECK(exact);
  CHECK(err <= 1.0e-13 * n);
}

}  // namespace palace
