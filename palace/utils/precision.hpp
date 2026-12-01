// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_PRECISION_HPP
#define PALACE_UTILS_PRECISION_HPP

#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <mfem/config/config.hpp>

namespace palace
{

// Floating-point type for fields, operators and solvers, fixed at build time by MFEM's
// precision. Configuration input, physical constants and output tables stay in double.
using real_t = mfem::real_t;
using complex_t = std::complex<real_t>;

// Tolerance for comparisons that see real_t rounding error, such as checks on mesh
// coordinates: tol as given in double precision, at least 1000 ULP otherwise.
constexpr real_t RoundoffTol(double tol)
{
  if constexpr (std::is_same_v<real_t, double>)
  {
    return tol;
  }
  else
  {
    return std::max(static_cast<real_t>(tol),
                    real_t{1000} * std::numeric_limits<real_t>::epsilon());
  }
}

// Tolerance for an iteration that converges to machine precision, such as a Newton update
// or the relative residual of a solve to roundoff: tol as given in double precision, at
// least 8 ULP otherwise.
constexpr real_t MachineTol(double tol)
{
  return std::max(static_cast<real_t>(tol),
                  real_t{8} * std::numeric_limits<real_t>::epsilon());
}

// Positive double constant clamped to the normal range of real_t, so a 1e-300 guard against
// division by zero stays positive and a 1e300 stand-in for infinity stays finite. Double
// constants pass unchanged.
constexpr real_t ClampToReal(double x)
{
  return static_cast<real_t>(
      std::clamp(x, static_cast<double>(std::numeric_limits<real_t>::min()),
                 static_cast<double>(std::numeric_limits<real_t>::max())));
}

// Integer key for a reference-element coordinate or quadrature weight. Double keeps every
// bit. In single precision, face-orientation maps can put the same point a few ULP apart,
// which would give it several keys and duplicate the operators built per key, so the key
// drops the 10 low mantissa bits. Keys then resolve about 1e-4 relative, coarser than that
// roundoff and finer than the spacing of quadrature points. A value on a rounding boundary
// can still get two keys, which only costs a duplicate operator.
inline long long ReferenceKey(real_t x)
{
  using Bits = std::conditional_t<sizeof(real_t) == 4, std::uint32_t, std::uint64_t>;
  const auto bits = std::bit_cast<Bits>(x);
  if constexpr (std::is_same_v<real_t, double>)
  {
    return static_cast<long long>(bits);
  }
  else
  {
    return static_cast<long long>((bits + (Bits{1} << 9)) >> 10);
  }
}

// Tolerance for checking that a reused key matches its reference points: 1e-12 in double,
// 32 machine epsilon in single, well inside one key bucket.
constexpr real_t ReferenceKeyTol()
{
  return std::max(real_t(1.0e-12), real_t{32} * std::numeric_limits<real_t>::epsilon());
}

}  // namespace palace

#if defined(PALACE_WITH_SINGLE) != defined(MFEM_USE_SINGLE)
#error "PALACE_PRECISION does not match the precision of the MFEM installation"
#endif

#endif  // PALACE_UTILS_PRECISION_HPP
