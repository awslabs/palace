// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2sha256.hpp"

#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>

#if defined(__aarch64__) && defined(__AARCH64EL__) && defined(__linux__) && \
    defined(__GNUC__) && !defined(__clang__)
#define PALACE_IDV2_CPU_SHA256
#include <arm_neon.h>
#include <sys/auxv.h>
#endif

namespace palace
{

// The product's Sha256Hex (models/surfaceresponseidentification.hpp, KEEP), declared here
// so that this unit stays free of the MFEM headers that header brings.
std::string Sha256Hex(const std::string &text);

}  // namespace palace

namespace palace::identv2
{

namespace
{

// The digest's eight words in lowercase hex, each big-endian (palace::Sha256Hex's form).
std::string HexOf(const std::array<std::uint32_t, 8> &h)
{
  static constexpr char kDigits[] = "0123456789abcdef";
  std::string out(64, '0');
  for (std::size_t i = 0; i < 64; i++)
  {
    out[i] = kDigits[(h[i / 8] >> (28 - 4 * (i % 8))) & 0xf];
  }
  return out;
}

#if defined(PALACE_IDV2_CPU_SHA256)

// The round constants of FIPS 180-4 section 4.2.2.
alignas(16) constexpr std::uint32_t kRound[64] = {
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
    0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
    0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
    0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
    0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
    0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
    0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
    0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
    0xc67178f2};

// HWCAP_SHA2 of the aarch64 Linux ABI (asm/hwcap.h).
constexpr unsigned long kHwcapSha2 = 1ul << 6;

// The compression of n 64-byte blocks at p into the state (FIPS 180-4 section 6.2.2): four
// rounds an instruction pair, the schedule's next four words by SHA256SU0 and SHA256SU1.
[[gnu::target("+sha2")]] void CompressBlocks(std::array<std::uint32_t, 8> &state,
                                             const unsigned char *p, std::size_t n)
{
  uint32x4_t abcd = vld1q_u32(state.data()), efgh = vld1q_u32(state.data() + 4);
  for (std::size_t b = 0; b < n; b++, p += 64)
  {
    uint32x4_t m[4];
    for (int j = 0; j < 4; j++)
    {
      m[j] = vreinterpretq_u32_u8(vrev32q_u8(vld1q_u8(p + 16 * j)));
    }
    const uint32x4_t abcd0 = abcd, efgh0 = efgh;
    for (int i = 0; i < 16; i++)
    {
      const uint32x4_t wk = vaddq_u32(m[i % 4], vld1q_u32(kRound + 4 * i));
      const uint32x4_t a = abcd;
      abcd = vsha256hq_u32(abcd, efgh, wk);
      efgh = vsha256h2q_u32(efgh, a, wk);
      if (i < 12)
      {
        m[i % 4] = vsha256su1q_u32(vsha256su0q_u32(m[i % 4], m[(i + 1) % 4]),
                                   m[(i + 2) % 4], m[(i + 3) % 4]);
      }
    }
    abcd = vaddq_u32(abcd, abcd0);
    efgh = vaddq_u32(efgh, efgh0);
  }
  vst1q_u32(state.data(), abcd);
  vst1q_u32(state.data() + 4, efgh);
}

#endif

}  // namespace

bool CpuSha256Available()
{
#if defined(PALACE_IDV2_CPU_SHA256)
  return (getauxval(AT_HWCAP) & kHwcapSha2) != 0;
#else
  return false;
#endif
}

std::string CpuSha256Hex(std::string_view bytes)
{
  if (!CpuSha256Available())
  {
    throw std::logic_error("identification v2: CpuSha256Hex called where the build or the "
                           "CPU has no SHA-2 instructions");
  }
  std::array<std::uint32_t, 8> h = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                    0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
#if defined(PALACE_IDV2_CPU_SHA256)
  const auto *p = reinterpret_cast<const unsigned char *>(bytes.data());
  const std::size_t whole = bytes.size() / 64;
  CompressBlocks(h, p, whole);
  // The padding (FIPS 180-4 section 5.1.1): the rest, 0x80, zeros to 56 mod 64, then the
  // message's length in bits, big-endian: one block or two.
  unsigned char tail[128] = {};
  const std::size_t rest = bytes.size() - 64 * whole;
  if (rest > 0)
  {
    std::memcpy(tail, p + 64 * whole, rest);
  }
  tail[rest] = 0x80;
  const std::size_t n_tail = (rest < 56) ? 1 : 2;
  const std::uint64_t bits = static_cast<std::uint64_t>(bytes.size()) * 8;
  for (int i = 0; i < 8; i++)
  {
    tail[64 * n_tail - 1 - i] = static_cast<unsigned char>(bits >> (8 * i));
  }
  CompressBlocks(h, tail, n_tail);
#endif
  return HexOf(h);
}

namespace
{

// The CPU's routine in the chooser's form (CpuSha256Hex on the string's bytes).
std::string CpuSha256HexOfString(const std::string &bytes)
{
  return CpuSha256Hex(bytes);
}

}  // namespace

Sha256Routine StationSha256Routine(bool cpu_sha256_available)
{
  return cpu_sha256_available ? &CpuSha256HexOfString : &Sha256Hex;
}

std::string StationSha256Hex(const std::string &bytes)
{
  return StationSha256Routine(CpuSha256Available())(bytes);
}

}  // namespace palace::identv2
