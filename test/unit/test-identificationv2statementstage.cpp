// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, the statement stage on a mesh: the profile line of version
// 1 (ruling P2-R2; design note 8.4).

#include <catch2/catch_test_macros.hpp>
#include "models/identificationv2statement.hpp"

using namespace palace;

TEST_CASE("IdentificationV2 statement reads at the library radius 1.9 um only",
          "[identificationv2][Serial]")
{
  CHECK(identv2::ProfileAccepted(1.9));
  CHECK(identv2::ProfileAccepted(1.9 * (1 + 0.5e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(1.9 * (1 + 2e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(1.9 * (1 - 2e-12)));
  CHECK_FALSE(identv2::ProfileAccepted(2.0));
}

namespace
{

identv2::StatementDumpPoints DumpPoints(std::vector<double> s, std::int8_t code)
{
  identv2::StatementDumpPoints p;
  const std::size_t n = s.size();
  p.xyz.assign(3 * n, 0.5);
  p.reading.code.assign(n, code);
  p.reading.theta.assign(n, 90.0);
  p.reading.L.assign(n, 1.0);
  p.reading.nsub.assign(n, 1);
  p.reading.kR.assign(n, 0.0);
  p.reading.band.assign(n, 0);
  p.reading.mask.assign(n, identv2::kSeamConc);
  p.reading.coarse.assign(n, 0);
  p.reading.poly.assign(n, 0);
  p.reading.tail.assign(n, 0);
  p.reading.tail_cls.assign(n, identv2::TailCode::kV45x);
  p.s = std::move(s);
  return p;
}

}  // namespace

TEST_CASE("IdentificationV2 statement dump lays out points and members per chain",
          "[identificationv2][Serial]")
{
  // Two chains: the first with 3 points and one WINDOW member of two keys (V then F), the
  // second with 2 points and none.
  identv2::StatementStageResult stage;
  stage.chains.resize(2);
  identv2::Member m;
  m.a = 1.0;
  m.b = 2.0;
  m.ts = {1.0, 1.5};
  m.tt = {0.25, 0.5};
  m.cls = identv2::MemberClass::kWindow;
  m.why = "S-DEV";
  m.subs.resize(2);
  m.subs[0].kind = 'V';
  stage.chains[0].reading.clusters = {m};
  const std::vector<identv2::StatementDumpPoints> points = {DumpPoints({0.0, 1.0, 2.0}, 2),
                                                            DumpPoints({0.0, 3.0}, 0)};
  const auto dump = identv2::StatementDumpArrays(stage, points);
  using I = std::vector<std::int64_t>;
  CHECK(dump.chain_points == I{0, 3, 5});
  CHECK(dump.chain_members == I{0, 1, 1});
  CHECK(dump.member_t == I{0, 2});
  CHECK(dump.member_kinds == I{0, 2});
  CHECK(dump.member_kind == std::vector<std::int8_t>{'V', 'F'});
  CHECK(dump.member_reason == std::vector<std::int8_t>{14});  // S-DEV, kSeamBits[13]
  CHECK(dump.member_cls == std::vector<std::uint8_t>{1});
  CHECK(dump.member_band == std::vector<std::uint8_t>{0});
  CHECK(dump.s == std::vector<double>{0.0, 1.0, 2.0, 0.0, 3.0});
  CHECK(dump.xyz.size() == 15);
  CHECK(dump.code == std::vector<std::int8_t>{2, 2, 2, 0, 0});
  CHECK(dump.tail_cls ==
        std::vector<std::int8_t>(5, std::int8_t(identv2::TailCode::kV45x)));
  // A chain whose reading misses a point is refused (MFEM_VERIFY).
  auto bad = points;
  bad[1].reading.code.pop_back();
  CHECK_THROWS(identv2::StatementDumpArrays(stage, bad));
}
