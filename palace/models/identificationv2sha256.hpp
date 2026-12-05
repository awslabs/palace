// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SHA256_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SHA256_HPP

#include <string>
#include <string_view>

namespace palace::identv2
{

// THE STATION FILES' SHA-256 (package S-B of the speed-ups): FIPS 180-4 in lowercase hex,
// the digest of palace::Sha256Hex, by the CPU's SHA-2 instructions where the process may
// use them (CpuSha256Chosen), else by palace::Sha256Hex itself (the portable routine, kept
// as the fallback). The choice is made at run time, at each call; the digest is the same.
std::string StationSha256Hex(const std::string &bytes);

// Whether this build and CPU have the SHA-2 instructions: a GCC build for aarch64 Linux on
// a CPU whose AT_HWCAP holds HWCAP_SHA2. Elsewhere (x86, macOS, another compiler) false.
bool CpuSha256Available();

// Whether StationSha256Hex takes the CPU's instructions now: CpuSha256Available() and the
// environment variable PALACE_SHA256_PORTABLE unset or empty (the run-time switch-off).
bool CpuSha256Chosen();

// The digest by the CPU's SHA-2 instructions (SHA256H, SHA256H2, SHA256SU0, SHA256SU1) on
// the bytes in place; a std::logic_error where CpuSha256Available() is false.
std::string CpuSha256Hex(std::string_view bytes);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SHA256_HPP
