// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <unistd.h>
#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"
#include "utils/units.hpp"

using namespace palace;
using namespace palace::identv2;

namespace
{

std::uint64_t Bits(double x)
{
  return std::bit_cast<std::uint64_t>(x);
}

double UmOfR(const IoData &iodata, double R)
{
  return iodata.units.Dimensionalize<Units::ValueType::LENGTH>(R) * 1e6;
}

}  // namespace

TEST_CASE("IdentificationV2 preflight THE PASS's RADIUS: the literal in um where the old "
          "round trip gave another double, R as today's (P6-R93, P6-R94 (1))",
          "[identificationv2][Serial]")
{
  // Reference lengths (in L0 = 1 um) at which R_um formed back from R was not 1.9: without
  // a library (1.9e-6 m / Lc, then x Lc x 1e6) 10, 100 and 2500; with one (1.9 / (Lc /
  // L0), then x Lc x 1e6) 13, 4100 and 7000.
  for (const double Lc : {10.0, 100.0, 2500.0})
  {
    const IoData iodata(Units(1.0e-6, Lc * 1.0e-6));
    const PassRadius r = PassRadiusOf(iodata, {});
    CHECK(Bits(r.R_um) == Bits(1.9));
    CHECK(Bits(r.R) ==
          Bits(iodata.units.Nondimensionalize<Units::ValueType::LENGTH>(1.9e-6)));
    CHECK(Bits(UmOfR(iodata, r.R)) != Bits(1.9));
  }
  for (const double Lc : {13.0, 4100.0, 7000.0})
  {
    const IoData iodata(Units(1.0e-6, Lc * 1.0e-6));
    const double library_R = 1.9 / iodata.units.GetMeshLengthRelativeScale();
    const PassRadius r = PassRadiusOf(iodata, {library_R, 1.9});
    CHECK(Bits(r.R_um) == Bits(1.9));
    CHECK(Bits(r.R) == Bits(library_R));
    CHECK(Bits(UmOfR(iodata, r.R)) != Bits(1.9));
  }
  // The decimal shift to metres for other literals: each the decimal's own double.
  const IoData unit(Units(1.0e-6, 1.0e-6));
  CHECK(Bits(PassRadiusOf(unit, {0.0, 2.5}).R) ==
        Bits(unit.units.Nondimensionalize<Units::ValueType::LENGTH>(2.5e-6)));
  CHECK(Bits(PassRadiusOf(unit, {0.0, 1e-5}).R) ==
        Bits(unit.units.Nondimensionalize<Units::ValueType::LENGTH>(1e-11)));
  CHECK(Bits(PassRadiusOf(unit, {0.0, 123.456}).R) ==
        Bits(unit.units.Nondimensionalize<Units::ValueType::LENGTH>(1.23456e-4)));
  CHECK(Bits(PassRadiusOf(unit, {}).R_um) ==
        Bits(kMatchingRadiusWithoutLibraryMicrometres));
}

TEST_CASE("IdentificationV2 preflight THE CONFIGURATION's SHA256: the file's bytes as read "
          "from disk, before any preprocessing (P6-R96 Q4, P6-R97)",
          "[identificationv2][Serial]")
{
  // The bytes hold a line comment and a block comment (stripped before the parse, never
  // before the hash): sha256sum of this file gives the digest below.
  const std::string text =
      "{\n  // comments and ranges are preprocessed, never hashed\n"
      "  \"Problem\": {\"Type\": \"Electrostatic\"} /* a block */\n}\n";
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() /
      ("palace-idv2-preflight-config-" + std::to_string(::getpid()) + ".json");
  {
    std::ofstream out(path, std::ios::binary);
    out << text;
  }
  std::string sha256;
  const auto config = IoData::Parse(path.string().c_str(), &sha256);
  std::filesystem::remove(path);
  CHECK(sha256 == "9ac6840232dc87c5bfb0d85a8c9ab398b9fb453d95cc7860d8cfcaba632378d3");
  CHECK(config.at("Problem").at("Type") == "Electrostatic");
  CHECK(IoData(Units(1.0, 1.0)).config_sha256.empty());
}

TEST_CASE(
    "IdentificationV2 preflight THE NPZ WRITER: stored members read back bit for bit, "
    "the same bytes for the same files, no ZIP64 (P6-R96 (i))",
    "[identificationv2][Serial]")
{
  std::map<std::string, std::string> files;
  files["p_kind"] =
      palace::npy::FormatNpy({"|u1", false, {3}, std::string("\x03\x00\x01", 3)});
  files["r_O"] = palace::npy::FormatNpy(
      palace::npy::Float64Array({2, 2}, {1.9, -0.0, 2.5e-300, 1e300}));
  files["empty"] = palace::npy::FormatNpy({"<i8", false, {0}, ""});
  const std::string bytes = palace::npy::FormatNpzFiles(files);
  CHECK(palace::npy::FormatNpzFiles(files) == bytes);
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() /
      ("palace-idv2-preflight-npz-" + std::to_string(::getpid()) + ".npz");
  {
    std::ofstream out(path, std::ios::binary);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  }
  const auto back = palace::npy::ReadNpzFiles(path);
  const auto members = palace::npy::ReadNpzMembers(path);
  std::filesystem::remove(path);
  CHECK(back == files);
  REQUIRE(members.size() == 3);
  for (std::size_t i = 0; i < 3; i++)
  {
    CHECK(members[i].method == 0);
    CHECK(members[i].unpacked);
    CHECK(members[i].intact);
  }
  CHECK(members[0].name == "empty.npy");  // name order
  CHECK(members[2].name == "r_O.npy");
  // 65,535 members need ZIP64's count: refused by name, nothing written.
  std::map<std::string, std::string> many;
  for (int i = 0; i < 0xFFFF; i++)
  {
    many[std::to_string(i)] = files["empty"];
  }
  CHECK_THROWS_AS(palace::npy::FormatNpzFiles(many), palace::npy::NpzLimitError);
  many.erase(many.begin());
  CHECK(palace::npy::FormatNpzFiles(many).size() > 0);
}
