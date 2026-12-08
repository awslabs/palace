// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Exits with 1 if the compiler, with the flags of the build, has GCC PR 124802
// (https://gcc.gnu.org/PR124802): get tests the basic-block vectorizer, mul the loop one.

#include <complex.h>
#include <math.h>

typedef struct
{
  double complex a0, a1, a2, a3;
} pencil;

__attribute__((noinline)) pencil get(double complex w)
{
  pencil p = {1.0, I * w, -w * w, -w * w};
  return p;
}

__attribute__((noinline)) void mul(double *restrict c, const double *restrict a,
                                   const double *restrict b, int n)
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

static int differ(double x, double y)
{
  return fabs(x - y) > 1.0e-12 * (1.0 + fabs(y));
}

int main(void)
{
  enum
  {
    n = 16
  };
  volatile double wr = 1.3, wi = 0.05;
  double complex w;
  __real__ w = wr;
  __imag__ w = wi;
  const pencil p = get(w);
  const double re = wi * wi - wr * wr, im = -2.0 * wr * wi;
  int bad = differ(__real__ p.a2, re) || differ(__imag__ p.a2, im) ||
            differ(__real__ p.a3, re) || differ(__imag__ p.a3, im);
  double a[2 * n], b[2 * n], c[4 * n];
  for (int i = 0; i < 2 * n; i++)
  {
    a[i] = wr + 0.1 * i;
    b[i] = wi - 0.2 * i;
  }
  mul(c, a, b, n);
  for (int i = 0; i < n; i++)
  {
    volatile double ar = a[2 * i], ai = a[2 * i + 1], br = b[2 * i], bi = b[2 * i + 1];
    const double mr = ar * br - ai * bi, mi = ar * bi + ai * br;
    bad = bad || differ(c[4 * i], mr) || differ(c[4 * i + 1], mi) ||
          differ(c[4 * i + 2], mr) || differ(c[4 * i + 3], mi);
  }
  return bad;
}
