// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "fusedvector.hpp"

// This file is compiled with floating-point contraction disabled (see CMakeLists.txt):
// every product is rounded, as in hypre's host CSR matrix-vector product.

namespace palace::linalg::fused
{

void CsrRowSums(const std::vector<int> &rows, const int *ia, const int *ja, const double *a,
                const double *x, double *y, bool add)
{
  // The rows have few entries: a scalar loop is faster than a vectorized in-order reduction
  // (same result).
  for (const int i : rows)
  {
    double t = 0.0;
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#elif defined(__GNUC__) && (__GNUC__ >= 14)
#pragma GCC novector
#endif
    for (int k = ia[i]; k < ia[i + 1]; k++)
    {
      t += a[k] * x[ja[k]];
    }
    y[i] = add ? y[i] + t : t;
  }
}

void CsrRowSums(const std::vector<int> &rows, const int *ia, const int *ja, const double *a,
                const double *xr, const double *xi, double *yr, double *yi, bool add)
{
  for (const int i : rows)
  {
    double tr = 0.0, ti = 0.0;
#if defined(__clang__)
#pragma clang loop vectorize(disable)
#elif defined(__GNUC__) && (__GNUC__ >= 14)
#pragma GCC novector
#endif
    for (int k = ia[i]; k < ia[i + 1]; k++)
    {
      tr += a[k] * xr[ja[k]];
      ti += a[k] * xi[ja[k]];
    }
    yr[i] = add ? yr[i] + tr : tr;
    yi[i] = add ? yi[i] + ti : ti;
  }
}

}  // namespace palace::linalg::fused
