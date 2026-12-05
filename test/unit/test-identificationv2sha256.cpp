// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <cstdlib>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2sha256.hpp"
#include "models/surfaceresponseidentification.hpp"

// Package S-B's station-file digest (identificationv2sha256.cpp): the CPU's SHA-2
// instructions where this build and CPU have them, the portable palace::Sha256Hex
// elsewhere and when PALACE_SHA256_PORTABLE is set: the same digest.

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
    CHECK(!CpuSha256Chosen());
    CHECK_THROWS_AS(CpuSha256Hex("abc"), std::logic_error);
    SKIP("this build or CPU has no SHA-2 instructions: the portable routine serves");
  }
  for (const auto &[text, digest] : kVectors)
  {
    CHECK(CpuSha256Hex(text) == digest);
  }
  // Every length 0 to 4,096 of seeded bytes, from each of 16 starts off the buffer's
  // alignment in turn (one, two or no padding blocks after the whole ones), and one buffer
  // of 1 MiB + 63 bytes.
  std::mt19937_64 g(20261205);
  std::string buffer(4096 + 16, '\0');
  for (char &c : buffer)
  {
    c = static_cast<char>(g() & 0xff);
  }
  std::size_t equal = 0;
  for (std::size_t n = 0; n <= 4096; n++)
  {
    const std::string bytes = buffer.substr(n % 16, n);
    equal += CpuSha256Hex(std::string_view(buffer).substr(n % 16, n)) == Sha256Hex(bytes);
  }
  CHECK(equal == 4097);
  std::string large((1u << 20) + 63, '\0');
  for (char &c : large)
  {
    c = static_cast<char>(g() & 0xff);
  }
  CHECK(CpuSha256Hex(large) == Sha256Hex(large));
}

TEST_CASE("IdentificationV2 sha256: PALACE_SHA256_PORTABLE switches the CPU's form off",
          "[identificationv2][Serial]")
{
  // The run-time choice, at each call: set and non-empty, the portable routine; unset or
  // empty, the CPU's where available. The variable as the run had it is restored.
  const char *was = std::getenv("PALACE_SHA256_PORTABLE");
  const std::optional<std::string> before =
      was ? std::optional<std::string>(was) : std::nullopt;
  const std::string abc = kVectors[1].first, digest = kVectors[1].second;
  setenv("PALACE_SHA256_PORTABLE", "1", 1);
  CHECK(!CpuSha256Chosen());
  CHECK(StationSha256Hex(abc) == digest);
  setenv("PALACE_SHA256_PORTABLE", "", 1);
  CHECK(CpuSha256Chosen() == CpuSha256Available());
  CHECK(StationSha256Hex(abc) == digest);
  unsetenv("PALACE_SHA256_PORTABLE");
  CHECK(CpuSha256Chosen() == CpuSha256Available());
  CHECK(StationSha256Hex(abc) == digest);
  if (before)
  {
    setenv("PALACE_SHA256_PORTABLE", before->c_str(), 1);
  }
}

}  // namespace palace::identv2
