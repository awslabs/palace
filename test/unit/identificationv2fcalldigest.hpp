// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_TEST_IDENTIFICATIONV2_FCALL_DIGEST_HPP
#define PALACE_TEST_IDENTIFICATIONV2_FCALL_DIGEST_HPP

#include <bit>
#include <cstdint>
#include <span>
#include "models/identificationv2guard.hpp"

// THE DIGEST OF A SITE'S GUARDED CALLS (rulings P3-R16, P3-R20, P3-R21), the C++ form of
// the one definition in test/identificationv2/provider/fcall_digest.py (its known answers
// are asserted in both): per call n values of the margin d, the raised width g and the
// scale ref, the factor F (broadcast to the values; argmin0: its keys' factors; empty where
// none is handed in) and cmp's right-hand operand b (empty where none). mix = splitmix64's
// output function; salt(t, j) = mix(t 2^32 + j) for field t (1 F, 2 g, 3 b, 4 d, 5 ref) and
// position j; the call's digest = mix(h + S), h = the fields' lengths folded into mix(n), S
// the sum of mix(bits(v_j) ^ salt(t, j)); a site's digest = the sum of its calls'
// (order-free across calls). bits = the binary64 pattern: -0.0 and 0.0 differ, a NaN hashes
// by its payload; all arithmetic modulo 2^64.
namespace palace::identv2::fcall
{

inline std::uint64_t Mix(std::uint64_t x)
{
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}

inline std::uint64_t CallDigest(std::size_t n, std::span<const double> F,
                                std::span<const double> g, std::span<const double> b,
                                std::span<const double> d, std::span<const double> ref)
{
  const std::span<const double> fields[] = {F, g, b, d, ref};
  std::uint64_t h = Mix(n), s = 0;
  for (std::uint64_t t = 1; t <= 5; t++)
  {
    const auto &v = fields[t - 1];
    for (std::size_t j = 0; j < v.size(); j++)
    {
      s += Mix(std::bit_cast<std::uint64_t>(v[j]) ^ Mix((t << 32) | j));
    }
    h = Mix(h ^ Mix((t << 32) | v.size()));
  }
  return Mix(h + s);
}

inline std::uint64_t CallDigest(const GuardCall &c)
{
  return CallDigest(c.d.size(), c.F, c.g, c.b, c.d, c.ref);
}

}  // namespace palace::identv2::fcall

#endif  // PALACE_TEST_IDENTIFICATIONV2_FCALL_DIGEST_HPP
