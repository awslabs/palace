// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2: the statement's structs <-> NumPy arrays (test-only:
// identificationv2statementio.hpp; design note 9.2, 11.5, G13): the asset layout both ways,
// and the bridge's input through P1's exact filter against the record.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include "fixtures.hpp"
#include "identificationv2statementio.hpp"

using namespace palace;

namespace
{

// Atoms with every field set (an optional on each side), values distinct by position.
identv2::ReadingAtoms SomeAtoms(double x)
{
  identv2::ReadingAtoms a;
  a.m_in = 3;
  a.P = {0.0, 0.0, 1.0, x, 2.0, 0.0};
  a.s = {0.0, 1.5, 3.0};
  a.c = {1.5, 1.5};
  a.T = 3.0 * x;
  a.phi = {0.0, -0.5, 0.0};
  a.keep_map = std::vector<std::size_t>{0, 0, 1};
  a.folds = {1.0};
  a.Fi = a.Fo = a.Fn = a.st = a.gV = a.PhiV = a.FPhiV = a.phiD = a.wA = a.C = a.F_C = {x};
  a.groups = {{{1}, 1.4, 1.6, -1.0, false}, {{0, 2}, 0.0, 3.0, 1.0, true}};
  a.iso = {a.groups[1]};
  a.chain_g = {{0.5, 2.5, {1, 2}, 1.0, 0.3, 0.6, 0.25, std::nullopt}};
  a.hulls = {{0.5, 2.5}};
  a.isV = a.isV_rec = a.hi = a.lo = {1, 0, 1};
  a.F_Cmax = 0.125;
  a.runs = {{{{0.0, 1.0, 30.0}, {2.0, 2.5, 40.0}},
             true,
             4,
             1,
             {5.0},
             {0.1, 0.2},
             {0.3},
             true,
             false}};
  a.record_c = {{std::nan(""), 0.25}, {0.0, 0.1}, {0.5, 0.75}};
  a.record = {{std::nan(""), std::nan(""), 0.25}, {0.0, 0.0, 0.1}, {0.5, 0.5, 0.75}};
  return a;
}

// A reading with two members (one with two keys), a cut density and stage B's scalars.
identv2::ChainReading SomeReading(double x)
{
  identv2::ChainReading r;
  r.atoms = SomeAtoms(x);
  identv2::SubCluster v, f;
  v.kind = 'V';
  v.theta = 90.0;
  v.F_theta = 0.5;
  f.a = 1.0;
  f.mix = 0.25;
  f.F_mix = 0.125;
  f.jnear = true;
  identv2::Member m;
  m.b = x;
  m.cls = identv2::MemberClass::kWindow;
  m.why = "S-LMAX";
  m.subs = {v, f};
  m.ts = m.tt = m.kap = {0.5, x};
  m.tail = identv2::TailCode::kV90c;
  m.b_dev_type = {1.0, 2.0, 3.0};
  m.ctx = 2.5;
  m.n_merged = 2;
  m.near = {"S-MIX", "S-CONC", "S-DEV"};
  r.clusters = {m, identv2::Member{}};
  r.ks.parts = {{0.0, 1.0, {0.25, 0.5}, {1.0, 2.0}}, {2.0, 3.0, {}, {}}};
  r.ks.own_total = x;
  r.cells = {std::vector<double>{0.1, 0.2, 0.3}, std::vector<double>{0.4, 0.5, 0.6}};
  r.n_closing = 1;
  r.loop_window = "S-ALL";
  r.cons = -x;
  r.metal_left = false;
  r.guard_X = 9000.0;
  return r;
}

bool SameColumns(const identv2::io::Columns &a, const identv2::io::Columns &b)
{
  return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(),
                                            [](const auto &x, const auto &y)
                                            {
                                              return x.first == y.first &&
                                                     x.second.descr == y.second.descr &&
                                                     x.second.shape == y.second.shape &&
                                                     x.second.data == y.second.data;
                                            });
}

}  // namespace

TEST_CASE_METHOD(test::PerRankTempDir,
                 "IdentificationV2 statement io keeps every field of the stage-A atoms",
                 "[identificationv2][Serial]")
{
  const std::vector<identv2::ReadingAtoms> atoms = {SomeAtoms(1.0), identv2::ReadingAtoms{},
                                                    SomeAtoms(2.0)};
  const auto columns = identv2::io::AtomsColumns(atoms);
  CHECK(columns.at("P.off").shape == std::vector<std::size_t>{4});
  CHECK(columns.count("runs.cores.off") == 1);
  CHECK(columns.count("chain_g.F_tot.none") == 1);
  const auto back = identv2::io::AtomsFromColumns(columns);
  REQUIRE(back.size() == 3);
  CHECK(SameColumns(identv2::io::AtomsColumns(back), columns));
  CHECK(back[2].runs[0].cores[1].cmax == 40.0);
  CHECK(back[2].runs[0].F_cores == std::vector<double>{0.1, 0.2});
  CHECK((back[0].keep_map && !back[1].keep_map));
  CHECK((back[0].chain_g[0].F_pk == 0.25 && !back[0].chain_g[0].F_tot));
  CHECK((std::isnan(back[0].record_c.sag[0]) && back[0].record_c.sag[1] == 0.25));
  CHECK(
      (back[2].groups[1].soft && back[2].groups[1].idx == std::vector<std::size_t>{0, 2}));
  CHECK(back[2].hulls == atoms[2].hulls);
  CHECK(back[1].P.empty());
  identv2::io::WriteColumns(temp_dir / "atoms", columns);
  CHECK(SameColumns(identv2::io::ReadColumns(temp_dir / "atoms"), columns));
}

TEST_CASE("IdentificationV2 statement io keeps every field of the chain reading",
          "[identificationv2][Serial]")
{
  const std::vector<identv2::ChainReading> readings = {SomeReading(1.0), SomeReading(3.0)};
  const auto columns = identv2::io::ReadingColumns(readings);
  CHECK(columns.count("clusters.subs.F_theta.none") == 1);
  const auto back = identv2::io::ReadingsFromColumns(columns);
  REQUIRE(back.size() == 2);
  CHECK(SameColumns(identv2::io::ReadingColumns(back), columns));
  const auto &m = back[1].clusters[0];
  CHECK(m.near == std::vector<std::string>{"S-MIX", "S-CONC", "S-DEV"});
  CHECK((m.why == "S-LMAX" && m.cls == identv2::MemberClass::kWindow));
  CHECK((m.subs[0].kind == 'V' && m.subs[0].F_theta == 0.5 && !m.subs[0].F_mix));
  CHECK((m.subs[1].F_mix == 0.125 && m.subs[1].jnear && !m.subs[1].F_theta));
  CHECK((m.ctx == 2.5 && !back[1].clusters[1].ctx && m.tail == identv2::TailCode::kV90c));
  CHECK(m.b_dev_type == std::array<double, 3>{1.0, 2.0, 3.0});
  CHECK((back[1].ks.parts[0].ys.size() == 2 && back[1].ks.parts[1].ys.empty()));
  CHECK((back[1].loop_window == "S-ALL" && !back[1].metal_left && back[1].cons == -3.0));
  CHECK(
      (back[0].cells[1][2] == 0.6 && back[0].guard_X == 9000.0 && back[0].n_closing == 1));
  CHECK(back[1].atoms.T == 9.0);
}

TEST_CASE("IdentificationV2 statement io puts the bridge's chains through P1's filter",
          "[identificationv2][Serial]")
{
  // T3's 50 arc chordings (arcc_r8.npz, open) in the bridge's form, X from the record:
  // FamilyCases keeps the record's nodes (nodefilter_r19e.kept at R = 1.9).
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  const auto arcs = npy::ReadNpz(dir / "arcc_r8.npz");
  const auto record = npy::ReadNpz(dir / "arcc_r8-kept-x19e.npz");
  identv2::io::Columns family;
  for (const auto &[name, array] : arcs)
  {
    const std::string c = name.substr(0, name.size() - 3);
    if (!name.ends_with("__P") || !record.count(c + "__kept"))
    {
      continue;
    }
    family[name] = array;
    const double X = npy::Float64Values(record.at(c + "__X")).at(0);
    family[c + "__meta"] = npy::Float64Array({3}, {0.0, X, 1.9});
  }
  const auto cases = identv2::io::FamilyCases(family);
  REQUIRE(cases.size() == 50);
  std::size_t equal = 0;
  for (const auto &fc : cases)
  {
    const auto expected = npy::Float64Values(record.at(fc.name + "__X"));
    const auto &kept = record.at(fc.name + "__kept");
    std::vector<std::int64_t> k(kept.shape.at(0));
    std::memcpy(k.data(), kept.data.data(), k.size() * sizeof(std::int64_t));
    REQUIRE(fc.kept.size() == 1);
    equal += std::equal(fc.kept[0].begin(), fc.kept[0].end(), k.begin(), k.end(),
                        [](std::size_t a, std::int64_t b) { return std::int64_t(a) == b; });
    CHECK((fc.input.X == expected.at(0) && fc.input.chains[0].P.size() == 2 * k.size()));
  }
  CHECK(equal == 50);
}

TEST_CASE("IdentificationV2 statement io reads the dump tools' assets byte for byte",
          "[identificationv2][Serial]")
{
  // Two cases of four map families (an open arm end, a loop read as one window, a pair, the
  // two-chain taper), dumped from the pinned file by dump_stage_a.py /
  // dump_chain_reading.py (asset_layout.py): read here and written back, every column has
  // the file's bytes.
  const auto dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  const auto a = npy::ReadNpz(dir / "asset-small-a.npz");
  const auto chains = identv2::io::StageAFromColumns(a);
  REQUIRE(chains.size() == 10);
  CHECK(SameColumns(identv2::io::StageAColumns(chains), a));
  const auto r = npy::ReadNpz(dir / "asset-small-r.npz");
  const auto readings = identv2::io::ReadingsFromColumns(r);
  REQUIRE(readings.size() == 10);
  const auto back = identv2::io::ReadingColumns(readings);
  identv2::io::Columns same;
  for (const auto &[name, array] : r)
  {
    same[name] = back.at(name);
  }
  CHECK(SameColumns(same, r));
  std::size_t windows = 0;
  for (std::size_t k = 0; k < readings.size(); k++)
  {
    CHECK(readings[k].atoms.P == chains[k].atoms.P);
    CHECK(readings[k].atoms.P.size() == 2 * readings[k].atoms.s.size());
    windows += (readings[k].loop_window == "S-ALL");
  }
  CHECK(windows == 2);
}
