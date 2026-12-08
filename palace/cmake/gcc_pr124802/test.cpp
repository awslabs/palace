// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Exits with 1 if the compiler, with the flags of the build, has GCC PR 124802
// (https://gcc.gnu.org/PR124802): Get tests the basic-block vectorizer, Mul the loop one.

#include <cmath>
#include <complex>

struct Pencil
{
  std::complex<double> a0, a1, a2, a3;
};

__attribute__((noinline)) Pencil Get(std::complex<double> w)
{
  using namespace std::complex_literals;
  return {1.0, 1i * w, -w * w, -w * w};
}

__attribute__((noinline)) void Mul(double *__restrict c, const double *__restrict a,
                                   const double *__restrict b, int n)
{
  for (int i = 0; i < n; i++)
  {
    const double re = a[2 * i] * b[2 * i] - a[2 * i + 1] * b[2 * i + 1];
    const double im = a[2 * i] * b[2 * i + 1] + a[2 * i + 1] * b[2 * i];
    c[4 * i] = re;
    c[4 * i + 1] = im;
    c[4 * i + 2] = re;
    c[4 * i + 3] = im;
  }
}

static bool Differ(double x, double y)
{
  return std::abs(x - y) > 1.0e-12 * (1.0 + std::abs(y));
}

int main()
{
  constexpr int n = 16;
  volatile double wr = 1.3, wi = 0.05;
  const Pencil p = Get({wr, wi});
  const double re = wi * wi - wr * wr, im = -2.0 * wr * wi;
  bool bad = Differ(p.a2.real(), re) || Differ(p.a2.imag(), im) ||
             Differ(p.a3.real(), re) || Differ(p.a3.imag(), im);
  double a[2 * n], b[2 * n], c[4 * n];
  for (int i = 0; i < 2 * n; i++)
  {
    a[i] = wr + 0.1 * i;
    b[i] = wi - 0.2 * i;
  }
  Mul(c, a, b, n);
  for (int i = 0; i < n; i++)
  {
    volatile double ar = a[2 * i], ai = a[2 * i + 1], br = b[2 * i], bi = b[2 * i + 1];
    const double mr = ar * br - ai * bi, mi = ar * bi + ai * br;
    bad = bad || Differ(c[4 * i], mr) || Differ(c[4 * i + 1], mi) ||
          Differ(c[4 * i + 2], mr) || Differ(c[4 * i + 3], mi);
  }
  return bad ? 1 : 0;
}
