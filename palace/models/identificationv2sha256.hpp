// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_SHA256_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_SHA256_HPP

#include <string>
#include <string_view>

namespace palace::identv2
{

// THE STATION FILES' SHA-256 (package S-B of the speed-ups): FIPS 180-4 in lowercase hex,
// the digest of palace::Sha256Hex (models/surfaceresponseidentification.hpp, the portable
// routine, kept as the fallback), by the CPU's SHA-2 instructions (CpuSha256Hex) where
// CpuSha256Available(), else by palace::Sha256Hex itself. The choice is the CPU's
// capability only, read at run time at each call; the digest is the same.
std::string StationSha256Hex(const std::string &bytes);

// The chooser's inner form: the routine StationSha256Hex applies for a CPU capability,
// CpuSha256Hex's (on the string's bytes) where cpu_sha256_available, else
// &palace::Sha256Hex. StationSha256Hex passes CpuSha256Available(); a test passes false to
// run the fallback on a CPU that has the instructions.
using Sha256Routine = std::string (*)(const std::string &);
Sha256Routine StationSha256Routine(bool cpu_sha256_available);

// Whether this build and CPU have the SHA-2 instructions: a GCC build for little-endian
// aarch64 Linux on a CPU whose AT_HWCAP holds HWCAP_SHA2. Elsewhere (x86, macOS, another
// compiler, aarch64_be) false.
bool CpuSha256Available();

// The digest by the CPU's SHA-2 instructions (SHA256H, SHA256H2, SHA256SU0, SHA256SU1) on
// the bytes in place; a std::logic_error where CpuSha256Available() is false.
std::string CpuSha256Hex(std::string_view bytes);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_SHA256_HPP
