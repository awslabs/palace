// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2: THE STATEMENT'S DUMP (design note 9.1; ruling P2-R5 (b)):
// the arrays of the class statement's readings on a mesh, per chain in ChainSet's order.

#include <algorithm>
#include <mfem.hpp>
#include "models/identificationv2statement.hpp"

namespace palace::identv2
{

namespace
{

// Member m's sub-cluster kinds, in order ('V' / 'F').
void AppendKinds(const Member &m, StatementDump &dump)
{
  for (const auto &key : m.subs)
  {
    dump.member_kind.push_back(std::int8_t(key.kind));
  }
  dump.member_kinds.push_back(std::int64_t(dump.member_kind.size()));
}

// The reason code of a member: why's index in kSeamBits + 1, 0 none.
std::int8_t ReasonCode(const std::string &why)
{
  for (std::size_t j = 0; j < kSeamBits.size(); j++)
  {
    if (why == kSeamBits[j].name)
    {
      return std::int8_t(j + 1);
    }
  }
  MFEM_VERIFY(why.empty(), "IDENTIFICATION v2: no seam named '" << why << "'");
  return 0;
}

// One chain's members: a, b, ts / tt (CSR), band, kinds, cls, reason.
void AppendMembers(const ChainReading &reading, StatementDump &dump)
{
  for (const auto &m : reading.clusters)
  {
    MFEM_VERIFY(m.ts.size() == m.tt.size(),
                "IDENTIFICATION v2: a member's template atoms ts and tt differ in length");
    dump.member_a.push_back(m.a);
    dump.member_b.push_back(m.b);
    dump.member_ts.insert(dump.member_ts.end(), m.ts.begin(), m.ts.end());
    dump.member_tt.insert(dump.member_tt.end(), m.tt.begin(), m.tt.end());
    dump.member_t.push_back(std::int64_t(dump.member_ts.size()));
    dump.member_band.push_back(!m.near.empty() || m.mnear);
    AppendKinds(m, dump);
    dump.member_cls.push_back(std::uint8_t(m.cls));
    dump.member_reason.push_back(ReasonCode(m.why));
  }
}

// One chain's points: s, xyz and Read's fields, each of the points' count.
void AppendPoints(const StatementDumpPoints &p, StatementDump &dump)
{
  const auto &r = p.reading;
  const std::size_t n = p.s.size();
  MFEM_VERIFY(
      p.xyz.size() == 3 * n && r.code.size() == n && r.theta.size() == n &&
          r.L.size() == n && r.nsub.size() == n && r.kR.size() == n && r.band.size() == n &&
          r.mask.size() == n && r.coarse.size() == n && r.poly.size() == n &&
          r.tail.size() == n && r.tail_cls.size() == n,
      "IDENTIFICATION v2: a chain's dumped points and their reading differ in count");
  auto append = [](auto &to, const auto &from)
  { to.insert(to.end(), from.begin(), from.end()); };
  append(dump.s, p.s);
  append(dump.xyz, p.xyz);
  append(dump.code, r.code);
  append(dump.theta, r.theta);
  append(dump.L, r.L);
  append(dump.nsub, r.nsub);
  append(dump.kR, r.kR);
  append(dump.band, r.band);
  append(dump.mask, r.mask);
  append(dump.coarse, r.coarse);
  append(dump.poly, r.poly);
  append(dump.tail, r.tail);
  for (auto t : r.tail_cls)
  {
    dump.tail_cls.push_back(std::int8_t(t));
  }
}

}  // namespace

StatementDump StatementDumpArrays(const StatementStageResult &stage,
                                  std::span<const StatementDumpPoints> points)
{
  MFEM_VERIFY(points.size() == stage.chains.size(),
              "IDENTIFICATION v2: the dump needs the points of every chain read");
  StatementDump dump;
  dump.chain_points = {0};
  dump.chain_members = {0};
  dump.member_t = {0};
  dump.member_kinds = {0};
  for (std::size_t k = 0; k < points.size(); k++)
  {
    AppendPoints(points[k], dump);
    dump.chain_points.push_back(std::int64_t(dump.s.size()));
    AppendMembers(stage.chains[k].reading, dump);
    dump.chain_members.push_back(std::int64_t(dump.member_a.size()));
  }
  return dump;
}

}  // namespace palace::identv2
