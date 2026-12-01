// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_UTILS_PRECISION_HPP
#define PALACE_UTILS_PRECISION_HPP

#include <bit>
#include <complex>
#include <cstdint>
#include <type_traits>
#include <mfem/config/config.hpp>

namespace palace
{

// Floating-point type for fields, operators and solvers, fixed at build time by MFEM's
// precision. Configuration input, physical constants and output tables stay in double.
using real_t = mfem::real_t;
using complex_t = std::complex<real_t>;

// Bit pattern of a real_t as an integer key, for exact matching of coordinates and weights.
inline long long RealKeyBits(real_t x)
{
  using Bits = std::conditional_t<sizeof(real_t) == 4, std::uint32_t, std::uint64_t>;
  return static_cast<long long>(std::bit_cast<Bits>(x));
}

}  // namespace palace

#if defined(PALACE_WITH_SINGLE) != defined(MFEM_USE_SINGLE)
#error "PALACE_PRECISION does not match the precision of the MFEM installation"
#endif

#endif  // PALACE_UTILS_PRECISION_HPP
