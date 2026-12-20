// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <span>
#include <type_traits>
#include <vector>

#include "linalg/vector.hpp"
#include "utils/communication.hpp"

namespace palace
{
using namespace Catch::Matchers;

TEST_CASE("Vector Sum - Real", "[vector][Serial][Parallel][GPU]")
{
  // Create a Vector (on the device, when available), populate it with MPI-dependent known
  // values, and check that the resulting Sum is what we expect.

  int rank = Mpi::Rank(Mpi::World());
  int size = Mpi::Size(Mpi::World());

  Vector v(3);
  v.UseDevice(true);
  auto d_v = v.Write();

  // Rank 0: [1, 2, 3], Rank 1: [4, 5, 6], etc.
  mfem::forall(v.Size(), [=] MFEM_HOST_DEVICE(int i) { d_v[i] = rank * 3 + i + 1; });

  double sum = linalg::Sum(Mpi::World(), v);

  // Expected sum: sum over all ranks of (rank * 3 + 1) + (rank * 3 + 2) +
  // (rank * 3 + 3) = sum over ranks of (3 * rank * 3 + 6) = 9 * sum(rank) + 6
  // * size sum(rank) from 0 to size-1 = size * (size-1) / 2.
  double expected = 9.0 * size * (size - 1) / 2.0 + 6.0 * size;

  CHECK_THAT(sum, WithinRel(expected));
}

TEST_CASE("Vector Sum - Real - Asymmetric Sizes", "[vector][Parallel][GPU]")
{
  // Test that Vector Sum works as expected when different MPI ranks hold different amount
  // of data.
  int rank = Mpi::Rank(Mpi::World());
  int size = Mpi::Size(Mpi::World());
  int local_size = (rank == 0) ? 4 : 2;  // Rank 0 has more elements
  Vector v(local_size);

  v.UseDevice(true);
  auto d_v = v.Write();

  // Fill with rank-dependent values.
  mfem::forall(local_size,
               [=] MFEM_HOST_DEVICE(int i)
               {
                 d_v[i] =
                     (rank + 1) * 10 + i;  // Rank 0: [10,11,12,13], Rank 1: [20,21], etc.
               });

  double sum = linalg::Sum(Mpi::World(), v);

  // Calculate expected sum manually.
  double expected = 0.0;
  for (int r = 0; r < size; r++)
  {
    int r_size = (r == 0) ? 4 : 2;
    for (int i = 0; i < r_size; i++)
      expected += (r + 1) * 10 + i;
  }

  CHECK_THAT(sum, WithinRel(expected));
}

TEST_CASE("Vector Sum - Complex", "[vector][Serial][Parallel][GPU]")
{
  // Create a ComplexVector with rank-dependent data and verify that Sum for both the real
  // and imaginary components is correct.
  int rank = Mpi::Rank(Mpi::World());
  int size = Mpi::Size(Mpi::World());

  ComplexVector cv(2);
  cv.UseDevice(true);
  auto d_real = cv.Real().Write();
  auto d_imag = cv.Imag().Write();

  mfem::forall(cv.Size(),
               [=] MFEM_HOST_DEVICE(int i)
               {
                 // Rank 0: [(0, 1), (0, 2), ...], Rank 1: [(1, 2), (1, 3), ...], etc.
                 d_real[i] = rank;
                 d_imag[i] = rank + i;
               });

  std::complex<double> sum = linalg::Sum(Mpi::World(), cv);

  // Real part: each rank contributes rank * cv.Size().
  // Total = sum over all ranks of (rank * cv.Size()) = cv.Size() * sum(ranks).
  double rank_sum = size * (size - 1) / 2.0;
  double expected_real = cv.Size() * rank_sum;

  // Imaginary part: each rank contributes rank * cv.Size() + sum(0 to cv.Size()-1).
  // sum(0 to cv.Size()-1) = cv.Size() * (cv.Size() - 1) / 2.
  double index_sum = cv.Size() * (cv.Size() - 1) / 2.0;
  double expected_imag = cv.Size() * rank_sum + size * index_sum;

  CHECK_THAT(sum.real(), WithinRel(expected_real));
  CHECK_THAT(sum.imag(), WithinRel(expected_imag));
}

TEST_CASE("Vector NormalizePhase", "[vector][Serial][Parallel]")
{
  // A complex vector is rotated so that its mean is on the positive real axis, which gives
  // its phase. One of zero mean, as the antisymmetric combination of a degenerate pair of
  // modes of a symmetric guide, is left as is, not made NaN.
  const int rank = Mpi::Rank(Mpi::World());
  auto set = [](ComplexVector &v, std::complex<double> a, std::complex<double> b)
  {
    double *vr = v.Real().HostWrite(), *vi = v.Imag().HostWrite();
    vr[0] = a.real();
    vi[0] = a.imag();
    vr[1] = b.real();
    vi[1] = b.imag();
  };
  const double phi = 0.7;
  const auto c = std::polar(1.0, phi);
  ComplexVector x(2);
  set(x, c * (1.0 + rank), c * 2.0);
  CHECK_THAT(linalg::NormalizePhase(Mpi::World(), x), WithinAbs(phi, 1.0e-14));
  const auto mean = linalg::Mean(Mpi::World(), x);
  CHECK(mean.real() > 0.0);
  CHECK_THAT(mean.imag(), WithinAbs(0.0, 1.0e-14));

  ComplexVector z(2);
  set(z, {1.0 + rank, 0.5}, {-1.0 - rank, -0.5});
  CHECK(linalg::NormalizePhase(Mpi::World(), z) == 0.0);
  const double *zr = z.Real().HostRead(), *zi = z.Imag().HostRead();
  CHECK(zr[0] == 1.0 + rank);
  CHECK(zi[0] == 0.5);
  CHECK(zr[1] == -1.0 - rank);
  CHECK(zi[1] == -0.5);
}

// Inner products are computed with several partial sums (by blocks with several OpenMP
// threads on the host, in one reduction on the device), and the complex ones in a single
// pass; compare with sums in extended precision. The largest size needs several entries per
// thread of the device reduction.
TEST_CASE("Vector Dot", "[vector][Serial][Parallel][GPU]")
{
  const int n = GENERATE(1, 7, 8, 9, 1003, (1 << 20) + 1);
  MPI_Comm comm = Mpi::World();
  ComplexVector x(n), y(n);
  x.UseDevice(true);
  y.UseDevice(true);
  long double ref[4] = {};  // Re(yᴴ x), Im(yᴴ x), yᵣᵀ xᵣ, xᴴ x
  auto *XR = x.Real().HostWrite(), *XI = x.Imag().HostWrite();
  auto *YR = y.Real().HostWrite(), *YI = y.Imag().HostWrite();
  for (int i = 0; i < n; i++)
  {
    const int j = i + n * Mpi::Rank(comm);
    XR[i] = std::sin(0.3 * j);
    XI[i] = std::cos(0.7 * j);
    YR[i] = std::cos(1.1 * j + 0.2);
    YI[i] = std::sin(0.5 * j - 0.4);
    const long double xr = XR[i], xi = XI[i], yr = YR[i], yi = YI[i];
    ref[0] += yr * xr + yi * xi;
    ref[1] += yr * xi - yi * xr;
    ref[2] += yr * xr;
    ref[3] += xr * xr + xi * xi;
  }
  Mpi::GlobalSum(4, ref, comm);
  // The sums are about n per process; MFEM's debug device sums serially.
  const double tol = 1.0e-12 * n * Mpi::Size(comm);
  const auto dot = linalg::Dot(comm, x, y);
  CHECK_THAT(dot.real(), WithinAbs(ref[0], tol));
  CHECK_THAT(dot.imag(), WithinAbs(ref[1], tol));
  CHECK(linalg::Dot(comm, x, y) == dot);
  CHECK_THAT(linalg::Dot(comm, x.Real(), y.Real()), WithinAbs(ref[2], tol));
  // The inner product of x with itself skips the imaginary part, which a copy computes.
  ComplexVector z(x);
  const auto nrm2 = linalg::Dot(comm, x, x), nrm2_copy = linalg::Dot(comm, x, z);
  CHECK_THAT(nrm2.real(), WithinAbs(ref[3], tol));
  CHECK(nrm2.imag() == 0.0);
  CHECK_THAT(nrm2_copy.real(), WithinAbs(ref[3], tol));
  CHECK_THAT(nrm2_copy.imag(), WithinAbs(0.0, tol));
}

TEST_CASE("Vector LinearCombination", "[vector][Serial][Parallel][GPU]")
{
  const int N = GENERATE(1, 7, 64, 1024, 1025, 3001);
  const int n = GENERATE(0, 1, 2, 5, 6);
  const bool real_c = GENERATE(false, true);
  const int rank = Mpi::Rank(Mpi::World());
  std::vector<Vector> X(n + 1, Vector(N));
  std::vector<std::complex<double>> c(n + 1);
  for (int j = 0; j <= n; j++)
  {
    X[j].UseDevice(true);
    auto *Xj = X[j].HostWrite();
    for (int i = 0; i < N; i++)
    {
      Xj[i] = std::sin(0.3 * i + 1.7 * j + 0.1 * rank);
    }
    c[j] = {std::cos(0.9 * j + 0.2), real_c ? 0.0 : std::sin(1.3 * j - 0.4)};
  }
  if (n > 2)
  {
    // A zero coefficient skips its term, which may hold anything.
    c[1] = 0.0;
    X[1].HostReadWrite()[0] = std::numeric_limits<double>::quiet_NaN();
  }
  // The last vector is not part of the combination.
  X[n].HostReadWrite()[0] = std::numeric_limits<double>::quiet_NaN();

  // Overwritten, or added to.
  const bool add = GENERATE(false, true);
  const double y0 = add ? 0.75 : std::numeric_limits<double>::quiet_NaN();
  ComplexVector y(N);
  y.UseDevice(true);
  y = y0;
  linalg::LinearCombination(std::span(X).first(n), std::span(c).first(n), y, add);
  Vector yr(N);
  yr.UseDevice(true);
  yr = y0;
  std::vector<double> cr(n);
  for (int j = 0; j < n; j++)
  {
    cr[j] = c[j].real();
  }
  linalg::LinearCombination(std::span(X).first(n), cr, yr, add);

  // The terms are added in this order (up to contractions into fused multiply-adds).
  const double tol = 1.0e-14;
  const auto *YR = y.Real().HostRead(), *YI = y.Imag().HostRead(), *Yr = yr.HostRead();
  int mismatch = 0;
  for (int i = 0; i < N; i++)
  {
    double ref_r = add ? y0 : 0.0, ref_i = 0.0;  // y = y0 sets the real part
    for (int j = 0; j < n; j++)
    {
      if (c[j].real() != 0.0)
      {
        ref_r += c[j].real() * X[j].HostRead()[i];
      }
      if (c[j].imag() != 0.0)
      {
        ref_i += c[j].imag() * X[j].HostRead()[i];
      }
    }
    mismatch += !(std::abs(YR[i] - ref_r) <= tol && std::abs(YI[i] - ref_i) <= tol &&
                  std::abs(Yr[i] - ref_r) <= tol);
  }
  CHECK(mismatch == 0);
}

TEST_CASE("Vector LinearCombination with several outputs",
          "[vector][Serial][Parallel][GPU]")
{
  // Y[k] = s[k] (Y[k] + Σⱼ C[k + K j] X[j]), where the last X is also the last output (with
  // its value before the update), and with enough terms for several device launches.
  const int N = GENERATE(1, 1025, 3001);
  const int n = GENERATE(1, 6, 300);
  const int K = GENERATE(1, 2, 4);
  const bool add = GENERATE(false, true);
  CAPTURE(N, n, K, add);
  const int rank = Mpi::Rank(Mpi::World());
  std::vector<Vector> X(n, Vector(N)), Y(K, Vector(N));
  for (int j = 0; j < n + K; j++)
  {
    auto &v = (j < n) ? X[j] : Y[j - n];
    v.UseDevice(true);
    auto *V = v.HostWrite();
    for (int i = 0; i < N; i++)
    {
      V[i] = std::sin(0.3 * i + 1.7 * j + 0.1 * rank);
    }
  }
  X[n - 1].MakeRef(Y[K - 1], 0, N);
  std::vector<double> C(K * n), s(K);
  for (int q = 0; q < K * n; q++)
  {
    C[q] = (q % 7 == 3) ? 0.0 : std::cos(0.9 * q + 0.2);
  }
  std::vector<Vector *> Yp(K);
  std::vector<std::vector<double>> ref(K, std::vector<double>(N));
  for (int k = 0; k < K; k++)
  {
    s[k] = 0.5 + k;
    Yp[k] = &Y[k];
    for (int i = 0; i < N; i++)
    {
      double sum = add ? Y[k].HostRead()[i] : 0.0;
      for (int j = 0; j < n; j++)
      {
        sum += C[k + K * j] * X[j].HostRead()[i];
      }
      ref[k][i] = s[k] * sum;
    }
  }
  linalg::LinearCombination(X, C.data(), Yp, s.data(), add);
  double err = 0.0, scale = 1.0;
  for (int k = 0; k < K; k++)
  {
    const auto *Yk = Y[k].HostRead();
    for (int i = 0; i < N; i++)
    {
      err = std::max(err, std::abs(Yk[i] - ref[k][i]));
      scale = std::max(scale, std::abs(ref[k][i]));
    }
  }
  CHECK(err <= 1.0e-13 * scale);
}

TEST_CASE("Vector LocalDots", "[vector][Serial][Parallel][GPU]")
{
  // N = 0 stands for a process without entries; with more than one process, the first one
  // has none for every N. m > 240 or k > 16 take several device launches, which run for two
  // N only: with up to m k = 4097 pairs, the partial sums on the device are capped at 2^22
  // doubles, which limits the slices to fewer than 1024 for both.
  const int rank = Mpi::Rank(Mpi::World());
  const int N0 = GENERATE(0, 1, 7, 64, 513, 1025, 3001, 10000, 70001);
  const int N = (rank == 0 && Mpi::Size(Mpi::World()) > 1) ? 0 : N0;
  const int m = GENERATE(0, 1, 3, 8, 64, 241);
  const int k = GENERATE(1, 2, 7, 9, 17);
  if ((m > 240 || k > 16) && N0 != 1025 && N0 != 3001)
  {
    return;
  }
  auto fill = [&](Vector &x, double a)
  {
    x.UseDevice(true);
    auto *X = x.HostWrite();
    for (int i = 0; i < N; i++)
    {
      X[i] = std::sin(0.3 * i + a + 0.1 * rank);
    }
  };
  std::vector<Vector> X(m, Vector(N)), Y(k, Vector(N));
  for (int i = 0; i < m; i++)
  {
    fill(X[i], 1.7 * i);
  }
  std::vector<const Vector *> Yc(k);
  for (int j = 0; j < k; j++)
  {
    fill(Y[j], 0.5 - 2.3 * j);
    Yc[j] = &Y[j];
  }
  std::vector<double> H(m * k, std::numeric_limits<double>::quiet_NaN());
  linalg::LocalDots(X, Yc, H.data());
  // A reduction afterwards works on every process, with the same number of entries.
  std::vector<double> H_sum(H);
  Mpi::GlobalSum(static_cast<int>(H_sum.size()), H_sum.data(), Mpi::World());
  CHECK(std::all_of(H_sum.begin(), H_sum.end(), [](double h) { return std::isfinite(h); }));
  int mismatch = 0;
  for (int j = 0; j < k; j++)
  {
    const auto *y = Y[j].HostRead();
    for (int i = 0; i < m; i++)
    {
      const auto *x = X[i].HostRead();
      double ref = 0.0;
      for (int l = 0; l < N; l++)
      {
        ref += x[l] * y[l];
      }
      mismatch += !(std::abs(H[i + j * m] - ref) <= 1.0e-12 * N);
    }
  }
  CHECK(mismatch == 0);
}

TEST_CASE("ComplexVector Set", "[vector][Serial][Parallel][GPU]")
{
  ComplexVector cv(2);

  // Set requires explicitly specifying on_dev depending on the device.
  bool on_dev = mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
  cv.UseDevice(on_dev);

  int rank = Mpi::Rank(Mpi::World());
  std::complex<double> vals[2];

  bool data_already_on_dev = false;
  vals[0] = std::complex<double>(1.0 * rank, 10.0 * rank);
  vals[1] = std::complex<double>(2.0 * rank, 20.0 * rank);

  cv.Set(vals, 2, data_already_on_dev);

  // Set writes on the device when it is enabled; copy back before indexing on the host.
  cv.Real().HostRead();
  cv.Imag().HostRead();
  CHECK_THAT(cv.Real()[0], WithinRel(1.0 * rank) || WithinAbs(0.0, 1e-14));
  CHECK_THAT(cv.Real()[1], WithinRel(2.0 * rank) || WithinAbs(0.0, 1e-14));

  CHECK_THAT(cv.Imag()[0], WithinRel(10.0 * rank) || WithinAbs(0.0, 1e-14));
  CHECK_THAT(cv.Imag()[1], WithinRel(20.0 * rank) || WithinAbs(0.0, 1e-14));
}

TEST_CASE("ComplexVector LocalDot", "[vector][Serial][GPU]")
{
  // The fused complex dot must agree with the four real dots it replaces.
  const auto N = GENERATE(0, 1, 7, 1000);
  const bool on_dev = mfem::Device::Allows(mfem::Backend::DEVICE_MASK);
  ComplexVector x(N), y(N);
  x.UseDevice(on_dev);
  y.UseDevice(on_dev);
  {
    auto *XR = x.Real().HostWrite(), *XI = x.Imag().HostWrite();
    auto *YR = y.Real().HostWrite(), *YI = y.Imag().HostWrite();
    for (int i = 0; i < N; i++)
    {
      XR[i] = std::sin(0.3 * i + 0.1);
      XI[i] = std::cos(1.7 * i - 0.4);
      YR[i] = std::sin(2.1 * i + 0.5) * (1.0 + i % 3);
      YI[i] = std::cos(0.9 * i + 1.2) / (1.0 + i % 4);
    }
  }

  const auto xy = linalg::LocalDot(x, y);
  const double ref_r =
      linalg::LocalDot(x.Real(), y.Real()) + linalg::LocalDot(x.Imag(), y.Imag());
  const double ref_i =
      linalg::LocalDot(x.Imag(), y.Real()) - linalg::LocalDot(x.Real(), y.Imag());
  CHECK_THAT(xy.real(), WithinRel(ref_r, 1e-12) || WithinAbs(ref_r, 1e-12));
  CHECK_THAT(xy.imag(), WithinRel(ref_i, 1e-12) || WithinAbs(ref_i, 1e-12));

  // Conjugate symmetry, yᴴx = conj(xᴴy).
  const auto yx = linalg::LocalDot(y, x);
  CHECK_THAT(yx.real(), WithinRel(xy.real(), 1e-12) || WithinAbs(xy.real(), 1e-12));
  CHECK_THAT(yx.imag(), WithinRel(-xy.imag(), 1e-12) || WithinAbs(-xy.imag(), 1e-12));

  const auto xx = linalg::LocalDot(x, x);
  const double ref_xx =
      linalg::LocalDot(x.Real(), x.Real()) + linalg::LocalDot(x.Imag(), x.Imag());
  CHECK_THAT(xx.real(), WithinRel(ref_xx, 1e-12) || WithinAbs(ref_xx, 1e-12));
  CHECK(xx.imag() == 0.0);
}

// Each process holds the entries z and s z: NormalizePhase rotates the mean (1 + s) z / 2
// onto the positive real axis, and leaves the vector of zero mean (s = -1) unchanged.
TEST_CASE("ComplexVector NormalizePhase", "[vector][Serial][Parallel][GPU]")
{
  const double s = GENERATE(1.0, -1.0);
  const std::complex<double> z(1.0, 2.0), x0[2] = {z, s * z};
  ComplexVector x(2);
  x.UseDevice(true);
  {
    auto *XR = x.Real().HostWrite(), *XI = x.Imag().HostWrite();
    for (int i = 0; i < 2; i++)
    {
      XR[i] = x0[i].real();
      XI[i] = x0[i].imag();
    }
  }
  const double phase = linalg::NormalizePhase(Mpi::World(), x);
  CHECK_THAT(phase, WithinAbs((s > 0.0) ? std::arg(z) : 0.0, 1.0e-14));
  const std::complex<double> rot = (s > 0.0) ? std::conj(z) / std::abs(z) : 1.0;
  const auto *XR = x.Real().HostRead(), *XI = x.Imag().HostRead();
  for (int i = 0; i < 2; i++)
  {
    CHECK(std::abs(std::complex<double>(XR[i], XI[i]) - rot * x0[i]) <= 1.0e-14);
  }
}

TEST_CASE("StaticVectorConstruction", "[Vector][Serial]")
{
  StaticVector<3> vec;
  CHECK(vec.Size() == 3);
  CHECK(vec.GetData() != nullptr);
}

TEST_CASE("StaticVectorElementAccess", "[Vector][Serial]")
{
  StaticVector<3> vec;
  vec[0] = 1.0;
  vec[1] = 2.0;
  vec[2] = 3.0;

  CHECK_THAT(vec[0], WithinRel(1.0));
  CHECK_THAT(vec[1], WithinRel(2.0));
  CHECK_THAT(vec[2], WithinRel(3.0));
}

TEST_CASE("StaticVectorCopy", "[Vector][Serial]")
{
  // Copies between StaticVectors stay in the stack buffer.
  static_assert(std::is_copy_constructible_v<StaticVector<3>>);
  static_assert(std::is_copy_assignable_v<StaticVector<3>>);
  static_assert(std::is_move_assignable_v<StaticVector<3>>);
  static_assert(std::is_assignable_v<StaticVector<3>, double>);
  static_assert(std::is_assignable_v<StaticVector<3>, const double *>);

  auto InOwnBuffer = [](const auto &v)
  {
    const auto *begin = reinterpret_cast<const char *>(&v);
    const auto *data = reinterpret_cast<const char *>(v.GetData());
    return data >= begin && data < begin + sizeof(v);
  };

  StaticVector<3> vec;
  vec[0] = 1.0;
  vec[1] = 2.0;
  vec[2] = 3.0;

  StaticVector<3> copy(vec);
  CHECK(InOwnBuffer(copy));
  CHECK_THAT(copy[2], WithinRel(3.0));

  StaticVector<3> assigned;
  assigned = vec;
  CHECK(InOwnBuffer(assigned));
  CHECK_THAT(assigned[1], WithinRel(2.0));

  copy[0] = -1.0;
  CHECK_THAT(vec[0], WithinRel(1.0));
}

TEST_CASE("StaticVectorInterface", "[Vector][Serial]")
{
  // Test Inheritance from mfem::Vector

  StaticVector<4> vec;
  vec = 5.0;  // Set all elements

  CHECK_THAT(vec[0], WithinRel(5.0));
  CHECK_THAT(vec[1], WithinRel(5.0));
  CHECK_THAT(vec[2], WithinRel(5.0));
  CHECK_THAT(vec[3], WithinRel(5.0));
}

TEST_CASE("StaticVectorSizes", "[Vector][Serial]")
{
  StaticVector<1> vec1;
  StaticVector<10> vec10;
  StaticVector<100> vec100;

  CHECK(vec1.Size() == 1);
  CHECK(vec10.Size() == 10);
  CHECK(vec100.Size() == 100);
}

TEST_CASE("StaticVectorPolymorphism", "[Vector][Serial]")
{
  StaticVector<3> static_vec;
  Vector &vec_ref = static_vec;  // Polymorphic usage

  vec_ref[0] = 42.0;
  vec_ref[1] = -3.14;
  vec_ref[2] = 0.0;

  CHECK_THAT(static_vec[0], WithinRel(42.0));
  CHECK_THAT(static_vec[1], WithinRel(-3.14));
  CHECK_THAT(static_vec[2], WithinRel(0.0));
  CHECK(vec_ref.Size() == 3);
}

TEST_CASE("StaticVectorOperations", "[Vector][Serial]")
{
  StaticVector<3> vec1, vec2;

  vec1[0] = 1.0;
  vec1[1] = 2.0;
  vec1[2] = 3.0;
  vec2[0] = 4.0;
  vec2[1] = 5.0;
  vec2[2] = 6.0;

  // Test dot product
  double dot = vec1 * vec2;
  CHECK_THAT(dot, WithinRel(32.0));  // 1*4 + 2*5 + 3*6 = 32

  // Test norm
  double norm1 = vec1.Norml2();
  CHECK_THAT(norm1, WithinRel(std::sqrt(14.0)));  // sqrt(1^2 + 2^2 + 3^2)
}

TEST_CASE("StaticVector", "[Vector][Serial]")
{
  SECTION("Basic StaticVector operations")
  {
    StaticVector<3> vec;
    vec(0) = 1.0;
    vec(1) = 2.0;
    vec(2) = 3.0;

    CHECK_THAT(vec(0), WithinRel(1.0));
    CHECK_THAT(vec(1), WithinRel(2.0));
    CHECK_THAT(vec(2), WithinRel(3.0));
    CHECK(vec.Size() == 3);
  }
}

TEST_CASE("Cross3 function", "[Vector][Serial]")
{
  SECTION("MFEM Vector cross product")
  {
    mfem::Vector A(3), B(3), C(3);
    A(0) = 1.0;
    A(1) = 0.0;
    A(2) = 0.0;
    B(0) = 0.0;
    B(1) = 1.0;
    B(2) = 0.0;

    palace::linalg::Cross3(A, B, C);

    CHECK_THAT(C(0), WithinRel(0.0));
    CHECK_THAT(C(1), WithinRel(0.0));
    CHECK_THAT(C(2), WithinRel(1.0));
  }

  SECTION("MFEM Vector general cross product")
  {
    mfem::Vector A(3), B(3), C(3);
    A(0) = 2.0;
    A(1) = 3.0;
    A(2) = 4.0;
    B(0) = 5.0;
    B(1) = 6.0;
    B(2) = 7.0;

    palace::linalg::Cross3(A, B, C);

    // Expected: A × B = (3*7 - 4*6, 4*5 - 2*7, 2*6 - 3*5) = (-3, 6, -3)
    CHECK_THAT(C(0), WithinRel(-3.0));
    CHECK_THAT(C(1), WithinRel(6.0));
    CHECK_THAT(C(2), WithinRel(-3.0));
  }

  SECTION("MFEM Vector with add=true")
  {
    mfem::Vector A(3), B(3), C(3);
    A(0) = 1.0;
    A(1) = 0.0;
    A(2) = 0.0;
    B(0) = 0.0;
    B(1) = 1.0;
    B(2) = 0.0;
    C(0) = 1.0;
    C(1) = 2.0;
    C(2) = 3.0;

    palace::linalg::Cross3(A, B, C, true);

    CHECK_THAT(C(0), WithinRel(1.0));  // 1.0 + 0.0
    CHECK_THAT(C(1), WithinRel(2.0));  // 2.0 + 0.0
    CHECK_THAT(C(2), WithinRel(4.0));  // 3.0 + 1.0
  }

  SECTION("std::vector cross product")
  {
    std::vector<double> A = {1.0, 2.0, 3.0};
    std::vector<double> B = {4.0, 5.0, 6.0};
    std::vector<double> C(3);

    palace::linalg::Cross3(A, B, C);

    // Expected: A × B = (2*6 - 3*5, 3*4 - 1*6, 1*5 - 2*4) = (-3, 6, -3)
    CHECK_THAT(C[0], WithinRel(-3.0));
    CHECK_THAT(C[1], WithinRel(6.0));
    CHECK_THAT(C[2], WithinRel(-3.0));
  }

  SECTION("std::array cross product")
  {
    std::array<double, 3> A = {0.0, 0.0, 1.0};
    std::array<double, 3> B = {1.0, 0.0, 0.0};
    std::array<double, 3> C;

    palace::linalg::Cross3(A, B, C);

    // Expected: A × B = (0*0 - 1*0, 1*1 - 0*0, 0*0 - 0*1) = (0, 1, 0)
    CHECK_THAT(C[0], WithinRel(0.0));
    CHECK_THAT(C[1], WithinRel(1.0));
    CHECK_THAT(C[2], WithinRel(0.0));
  }
}

TEST_CASE("Sqrt function", "[Vector][Serial]")
{
  SECTION("Basic square root")
  {
    Vector vec(4);
    vec(0) = 4.0;
    vec(1) = 9.0;
    vec(2) = 16.0;
    vec(3) = 25.0;

    palace::linalg::Sqrt(vec);

    CHECK_THAT(vec(0), WithinRel(2.0));
    CHECK_THAT(vec(1), WithinRel(3.0));
    CHECK_THAT(vec(2), WithinRel(4.0));
    CHECK_THAT(vec(3), WithinRel(5.0));
  }

  SECTION("Square root with scaling")
  {
    Vector vec(3);
    vec(0) = 1.0;
    vec(1) = 4.0;
    vec(2) = 9.0;

    palace::linalg::Sqrt(vec, 4.0);  // sqrt(4 * x)

    CHECK_THAT(vec(0), WithinRel(2.0));  // sqrt(4 * 1) = 2
    CHECK_THAT(vec(1), WithinRel(4.0));  // sqrt(4 * 4) = 4
    CHECK_THAT(vec(2), WithinRel(6.0));  // sqrt(4 * 9) = 6
  }
}
}  // namespace palace
