// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2sha256.hpp"
#include "models/surfaceresponseidentification.hpp"

// Package S-B's station-file digest (identificationv2sha256.cpp): the CPU's SHA-2
// instructions where this build and CPU have them, the portable palace::Sha256Hex
// elsewhere: the same digest. The choice is the CPU's capability only.

namespace palace::identv2
{

namespace
{

// FIPS 180-4's examples (and the NIST vector of a million 'a').
const std::pair<std::string, std::string> kVectors[] = {
    {"", "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"},
    {"abc", "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"},
    {"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
     "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"},
    {std::string(1000000, 'a'),
     "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"}};

// 4,096 + 16 seeded bytes: every length 0 to 4,096 fits from each of 16 starts.
std::string SeededBuffer()
{
  std::mt19937_64 g(20261205);
  std::string buffer(4096 + 16, '\0');
  for (char &c : buffer)
  {
    c = static_cast<char>(g() & 0xff);
  }
  return buffer;
}

}  // namespace

TEST_CASE("IdentificationV2 sha256: the CPU's digest is the portable one at every length",
          "[identificationv2][Serial]")
{
  for (const auto &[text, digest] : kVectors)
  {
    CHECK(Sha256Hex(text) == digest);
    CHECK(StationSha256Hex(text) == digest);
  }
  if (!CpuSha256Available())
  {
    CHECK_THROWS_AS(CpuSha256Hex("abc"), std::logic_error);
    SKIP("this build or CPU has no SHA-2 instructions: the portable routine serves");
  }
  for (const auto &[text, digest] : kVectors)
  {
    CHECK(CpuSha256Hex(text) == digest);
  }
  // Every length 0 to 4,096 from each of the 16 starts 0 to 15 off the buffer's alignment
  // (one, two or no padding blocks after the whole ones): 65,552 buffers; and one buffer of
  // 1 MiB + 63 bytes.
  const std::string buffer = SeededBuffer();
  std::size_t equal = 0;
  for (std::size_t start = 0; start < 16; start++)
  {
    for (std::size_t n = 0; n <= 4096; n++)
    {
      const std::string_view bytes = std::string_view(buffer).substr(start, n);
      equal += CpuSha256Hex(bytes) == Sha256Hex(std::string(bytes));
    }
  }
  CHECK(equal == 16 * 4097);
  std::mt19937_64 g(20261206);
  std::string large((1u << 20) + 63, '\0');
  for (char &c : large)
  {
    c = static_cast<char>(g() & 0xff);
  }
  CHECK(CpuSha256Hex(large) == Sha256Hex(large));
}

TEST_CASE("IdentificationV2 sha256: the chooser, its fallback and both routines agree",
          "[identificationv2][Serial]")
{
  // The chooser's inner form with the capability false is the portable routine itself,
  // also on a CPU that has the instructions; with it true, the CPU's routine.
  const bool cpu = CpuSha256Available();
  CHECK(StationSha256Routine(false) == &Sha256Hex);
  CHECK(StationSha256Routine(true) != &Sha256Hex);
  if (!cpu)
  {
    CHECK_THROWS_AS(StationSha256Routine(true)(kVectors[1].first), std::logic_error);
  }
  // Every length 0 to 4,096 at start n mod 16 and the FIPS vectors: the portable digest,
  // the chooser's, the fallback's (capability false) and the CPU's where available.
  const std::string buffer = SeededBuffer();
  std::size_t n_buffers = 0, equal = 0;
  const auto agree = [&](const std::string &bytes)
  {
    const std::string portable = Sha256Hex(bytes);
    n_buffers++;
    equal += StationSha256Hex(bytes) == portable &&
             StationSha256Routine(false)(bytes) == portable &&
             (!cpu || (CpuSha256Hex(bytes) == portable &&
                       StationSha256Routine(true)(bytes) == portable));
  };
  for (std::size_t n = 0; n <= 4096; n++)
  {
    agree(buffer.substr(n % 16, n));
  }
  for (const auto &[text, digest] : kVectors)
  {
    agree(text);
  }
  CHECK(n_buffers == 4097 + 4);
  CHECK(equal == n_buffers);
}

}  // namespace palace::identv2
