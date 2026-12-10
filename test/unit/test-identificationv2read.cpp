// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2, stage B's tail class (TailClass) against the
// pinned file's own (kernel-cases.json, dump_constants.py).

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "identificationv2statementio.hpp"
#include "models/identificationv2statement.hpp"
#include "stageb-testing.hpp"

using namespace palace;
using identv2::stagebtest::ColumnsDiffer;
using identv2::stagebtest::ReadOfAsset;
using identv2::stagebtest::SiteTally;

namespace
{

std::vector<double> Hexes(const nlohmann::json &j)
{
  std::vector<double> v;
  for (const auto &x : j)
  {
    v.push_back(std::strtod(x.at("hex").get<std::string>().c_str(), nullptr));
  }
  return v;
}

}  // namespace

TEST_CASE("IdentificationV2 statement tail classes are tail_class's",
          "[identificationv2][Serial]")
{
  std::ifstream in(std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                   "statement" / "kernel-cases.json");
  REQUIRE(in.good());
  const auto doc = nlohmann::json::parse(in);
  // The pinned file read these keys under the guard of its last domain, the open chain's X.
  const identv2::Guard guard(std::strtod(
      doc.at("cases").at("open").at("X").at("hex").get<std::string>().c_str(), nullptr));
  const std::vector<std::pair<std::string, identv2::TailCode>> names = {
      {"V90x", identv2::TailCode::kV90x},
      {"V45x", identv2::TailCode::kV45x},
      {"V90c", identv2::TailCode::kV90c},
      {"F2", identv2::TailCode::kF2},
      {"UNMEASURED", identv2::TailCode::kUnmeasured}};
  for (const auto &row : doc.at("cases").at("tail"))
  {
    std::vector<identv2::SubCluster> keys;
    for (const auto &k : row.at("keys"))
    {
      identv2::SubCluster sc;
      sc.kind = k.at("kind").get<std::string>()[0];
      sc.theta = std::strtod(k.at("theta").at("hex").get<std::string>().c_str(), nullptr);
      sc.L = std::strtod(k.at("L").at("hex").get<std::string>().c_str(), nullptr);
      sc.F_theta =
          std::strtod(k.at("F_theta").at("hex").get<std::string>().c_str(), nullptr);
      keys.push_back(sc);
    }
    const auto want = std::find_if(names.begin(), names.end(), [&](const auto &n)
                                   { return n.first == row.at("cls").get<std::string>(); });
    REQUIRE(want != names.end());
    CHECK(identv2::TailClass(guard, keys, true) == want->second);
  }
}

TEST_CASE("IdentificationV2 statement reads a null chain as a section with no keys",
          "[identificationv2][Serial]")
{
  // [10ah:605-611, 1251-1256]: a chain of no length reads no member and zero cells; every
  // point code 0 (SECTION) with theta, L and kR NaN, no band, no flag.
  const identv2::Guard guard(10.0);
  identv2::ReadingAtoms atoms;
  atoms.null = true;
  atoms.P = {1.0, 2.0, 1.0, 2.0};
  const auto res = identv2::StageB(guard, atoms, {}, true);
  CHECK(res.clusters.empty());
  CHECK((res.cells[0] == std::vector<double>{0.0, 0.0} && res.cells[1] == res.cells[0]));
  CHECK((res.loop_window.empty() && !res.loop_band && res.cons == 0.0));
  const std::vector<double> q{0.0, 0.5, 3.0};
  const auto r = identv2::Read(guard, res, q);
  for (std::size_t i = 0; i < q.size(); i++)
  {
    CHECK((r.code[i] == 0 && std::isnan(r.theta[i]) && std::isnan(r.L[i]) &&
           std::isnan(r.kR[i])));
    CHECK((r.nsub[i] == 0 && r.mask[i] == 0 && !r.band[i] && !r.coarse[i] && !r.poly[i]));
    CHECK((!r.tail[i] && r.tail_cls[i] == identv2::TailCode::kNone));
  }
}

TEST_CASE("IdentificationV2 statement read refuses a guard of another domain",
          "[identificationv2][Serial]")
{
  // [10ah:1251]: read() rebinds the guard to the classification's domain (_G.use(res));
  // the C++ Read takes the caller's guard and refuses one of another domain X.
  const identv2::Guard guard(10.0), other(11.0);
  identv2::ReadingAtoms atoms;
  atoms.null = true;
  atoms.P = {1.0, 2.0, 1.0, 2.0};
  const auto res = identv2::StageB(guard, atoms, {}, true);
  const std::vector<double> q{0.0, 0.5};
  CHECK(res.guard_X == 10.0);
  CHECK_NOTHROW(identv2::Read(guard, res, q));
  CHECK_THROWS_AS(identv2::Read(other, res, q), std::invalid_argument);
}

TEST_CASE("IdentificationV2 statement read equals the pinned read at the fixture's points",
          "[identificationv2][Serial]")
{
  // Ruling P2-R18 (review MAJOR-1), ALWAYS ON: stage B's fixture (stageb_fixture.py: the 10
  // map chains of the small asset and 5 more map cases at the harness's design points and
  // 37 attack chains at their ends, nodes, seams and members' edges +- 1e-12 and a grid)
  // through StageB, read at its points: every per-point field equals the pinned read()
  // there (code nsub band mask coarse poly tail tail_cls exact; theta L kR within 1e-7, NaN
  // where NaN).
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  std::size_t chains = 0;
  const auto got =
      ReadOfAsset(dir / "stageb-fixture-a.npz", dir / "stageb-fixture-q.npz", chains);
  auto ref = identv2::io::ReadColumns(dir / "stageb-fixture-q.npz");
  const auto points = ref.at("q").shape.at(0);
  ref.erase("q");
  ref.erase("q.off");
  const auto bad = ColumnsDiffer(ref, got, 1e-7);
  INFO(chains << " chains, " << points << " points; " << bad.size() << " fields differ"
              << (bad.empty() ? std::string() : ", the first " + bad.front()));
  CHECK(chains == 52);
  CHECK(ref.size() == 11);
  CHECK(bad.empty());
}

TEST_CASE("IdentificationV2 statement guard tally equals the pinned record on the fixture",
          "[identificationv2][Serial]")
{
  // Ruling P2-R18 (review MAJOR-1), ALWAYS ON: the guard's per-site tally of stage B and
  // read() on the fixture's reading against the pinned file's own record of the same
  // reading (stageb-fixture-rec.json; guard_r19h's _rec and _rec_raise), per stage-B call
  // string: calls, values, values inside the guard and inside the raised guard only equal,
  // the largest raise within 1e-9 relative, and the flips equal at every site but the two
  // whose values sit at exact ties (review MINOR-3: the plain answer's round-off there).
  const std::vector<std::string> exempt{"10a:444:39", "10a:446:24"};
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  std::ifstream in(dir / "stageb-fixture-rec.json");
  const auto rec = nlohmann::json::parse(in);
  CHECK(rec.at("flip_exempt").get<std::vector<std::string>>() == exempt);
  SiteTally tally;
  std::size_t chains = 0;
  ReadOfAsset(dir / "stageb-fixture-a.npz", dir / "stageb-fixture-q.npz", chains, &tally);
  std::vector<std::string> bad, flips;
  std::size_t called = 0;
  for (const auto &[site, row] : rec.at("sites").items())
  {
    const auto it = tally.rows.find(site);
    const auto r = (it == tally.rows.end()) ? SiteTally::Row{} : it->second;
    const double mr = row[5].get<double>();
    const bool free_flips = std::find(exempt.begin(), exempt.end(), site) != exempt.end();
    const bool same = r.calls == row[0].get<long>() && r.values == row[1].get<long>() &&
                      r.inside == row[2].get<long>() && r.raised == row[4].get<long>() &&
                      std::abs(r.max_raise - mr) <= 1e-9 * std::max(r.max_raise, mr) &&
                      (free_flips || r.flipped == row[3].get<long>());
    if (!same)
    {
      bad.push_back(site);
    }
    if (free_flips)
    {
      flips.push_back(site + " " + std::to_string(r.flipped) + " / " + row[3].dump());
    }
    called += (r.calls > 0) ? 1 : 0;
  }
  REQUIRE(flips.size() == exempt.size());
  INFO(rec.at("sites").size() << " sites, " << called << " called; " << bad.size()
                              << " differ"
                              << (bad.empty() ? std::string() : ", the first " + bad[0])
                              << "; flips not compared (C++ / record): " << flips[0] << ", "
                              << flips[1]);
  // the 19i fixture's record (round 19i's site table: 10a:183:11 and r6:306:7 leave, the
  // collapse and the band read new sites; moved with the fixture by R19I-R4)
  CHECK(rec.at("sites").size() == 107);
  CHECK(called == 100);
  CHECK(bad.empty());
}

TEST_CASE("IdentificationV2 statement reads no field at no point",
          "[identificationv2][Serial]")
{
  // read(res, q) at an empty q gives empty fields (found by the chip's by-position compare:
  // it read out of bounds before, on a chain given no point). An L corner: one member.
  identv2::StatementInput input;
  input.X = 200.0;
  input.chains.push_back({{-100.0, 0.0, 0.0, 0.0, 0.0, 100.0}, false, true});
  const auto readings = identv2::Classify(input);
  REQUIRE(readings.size() == 1);
  REQUIRE(!readings[0].clusters.empty());
  const identv2::Guard guard(200.0);
  const auto none = identv2::Read(guard, readings[0], {});
  CHECK((none.code.empty() && none.theta.empty() && none.L.empty() && none.nsub.empty() &&
         none.kR.empty() && none.band.empty() && none.mask.empty() && none.coarse.empty() &&
         none.poly.empty() && none.tail.empty() && none.tail_cls.empty()));
  const std::vector<double> q{100.0};
  CHECK(identv2::Read(guard, readings[0], q).code.size() == 1);
  // ... and so does every chain of stage B's fixture (members with sub-keys among them: the
  // chip's case, where the nearest sub-key was sought among no point).
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  auto fixture = identv2::io::StageAFromColumns(
      identv2::io::ReadColumns(dir / "stageb-fixture-a.npz"));
  std::size_t read_none = 0;
  for (auto &c : fixture)
  {
    const identv2::Guard g(c.X);
    const auto res = identv2::StageB(g, std::move(c.atoms), c.others, c.metal_left);
    read_none += identv2::Read(g, res, {}).code.empty() ? 1 : 0;
  }
  CHECK((fixture.size() == 52 && read_none == fixture.size()));
}

namespace
{

// Two vectors of one type with the same bytes (doubles bit for bit, NaN as NaN).
template <class T>
bool SameBytes(const std::vector<T> &a, const std::vector<T> &b)
{
  return a.size() == b.size() &&
         (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0);
}

// Every per-point array of two readings byte for byte.
bool SameReading(const identv2::PointReading &a, const identv2::PointReading &b)
{
  return SameBytes(a.code, b.code) && SameBytes(a.theta, b.theta) && SameBytes(a.L, b.L) &&
         SameBytes(a.nsub, b.nsub) && SameBytes(a.kR, b.kR) && SameBytes(a.band, b.band) &&
         SameBytes(a.mask, b.mask) && SameBytes(a.coarse, b.coarse) &&
         SameBytes(a.poly, b.poly) && SameBytes(a.tail, b.tail) &&
         SameBytes(a.tail_cls, b.tail_cls);
}

}  // namespace

TEST_CASE("IdentificationV2 statement read with its chain-level bands made once is read's",
          "[identificationv2][Serial]")
{
  // Speed-up S-C, plan step 3: ReadBandsOf (the S-CONC stations in band, the S-VTX band
  // points) made once a chain and ReadWithBands give Read's every per-point array byte for
  // byte, on stage B's fixture (52 chains at their ends, nodes, seams and members' edges +-
  // 1e-12 and a grid), at all its points at once, one point at a time and at none; a null
  // chain's bands are empty.
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  auto in = identv2::io::StageAFromColumns(
      identv2::io::ReadColumns(dir / "stageb-fixture-a.npz"));
  const auto pc = identv2::io::ReadColumns(dir / "stageb-fixture-q.npz");
  const auto q = npy::Float64Values(pc.at("q"));
  std::vector<std::int64_t> off(in.size() + 1, 0);
  REQUIRE(pc.at("q.off").data.size() == off.size() * sizeof(std::int64_t));
  std::memcpy(off.data(), pc.at("q.off").data.data(), off.size() * sizeof(std::int64_t));
  std::size_t chains = 0, same = 0, points = 0, same_points = 0;
  for (std::size_t k = 0; k < in.size(); k++)
  {
    const identv2::Guard guard(in[k].X);
    const auto res =
        identv2::StageB(guard, std::move(in[k].atoms), in[k].others, in[k].metal_left);
    const std::span<const double> qk(q.data() + off[k], q.data() + off[k + 1]);
    const auto bands = identv2::ReadBandsOf(guard, res);
    chains++;
    same += SameReading(identv2::Read(guard, res, qk),
                        identv2::ReadWithBands(guard, res, bands, qk)) &&
            SameReading(identv2::Read(guard, res, {}),
                        identv2::ReadWithBands(guard, res, bands, {}));
    for (std::size_t i = 0; i < qk.size(); i++)
    {
      points++;
      same_points +=
          SameReading(identv2::Read(guard, res, qk.subspan(i, 1)),
                      identv2::ReadWithBands(guard, res, bands, qk.subspan(i, 1)));
    }
    if (res.atoms.null)
    {
      CHECK((bands.conc.empty() && bands.vtx.empty()));
    }
  }
  INFO(chains << " chains, " << points << " points");
  CHECK(chains == 52);
  CHECK(same == chains);
  CHECK(same_points == points);
  CHECK(points > 0);
}

TEST_CASE("IdentificationV2 statement read by the members' windows is the full loop's",
          "[identificationv2][Serial]")
{
  // Speed-up S-C, plan step 4 (INDEX-MARGIN): Read without a guard sink (each member on the
  // points of its window) == Read with one (every member over every point), every per-point
  // array byte for byte, on stage B's fixture: at its own points and at points planted at
  // every member's ends +- 0, 1e-12, g, edge, ell, ee, ee + g, m and 2 m (each +- 1 ulp; on
  // a loop also a period away), at 0 and T; each set also reversed and every third point.
  const auto dir =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement";
  auto in = identv2::io::StageAFromColumns(
      identv2::io::ReadColumns(dir / "stageb-fixture-a.npz"));
  const auto pc = identv2::io::ReadColumns(dir / "stageb-fixture-q.npz");
  const auto q = npy::Float64Values(pc.at("q"));
  std::vector<std::int64_t> off(in.size() + 1, 0);
  REQUIRE(pc.at("q.off").data.size() == off.size() * sizeof(std::int64_t));
  std::memcpy(off.data(), pc.at("q.off").data.data(), off.size() * sizeof(std::int64_t));
  std::size_t sets = 0, same = 0, members = 0, points = 0;
  for (std::size_t k = 0; k < in.size(); k++)
  {
    const identv2::Guard guard(in[k].X);
    SiteTally tally;
    const identv2::Guard full(in[k].X, &tally);
    const auto res =
        identv2::StageB(guard, std::move(in[k].atoms), in[k].others, in[k].metal_left);
    const double T = res.atoms.T, g = guard.gL(), R = identv2::kRStatementUm;
    const double edge = identv2::kReadEdge * R, ell = res.p.ell * R, ee = ell + edge;
    std::vector<double> raw(q.begin() + off[k], q.begin() + off[k + 1]);
    raw.insert(raw.end(), {0.0, T});
    for (const auto &cl : res.clusters)
    {
      members++;
      const double m = identv2::WindowMargin(ee, g, T, cl.a, cl.b);
      for (const double e : {cl.a, cl.b})
      {
        for (const double d : {0.0, 1e-12, g, edge, ell, ee, ee + g, m, 2 * m})
        {
          for (const double s : res.atoms.closed ? std::vector<double>{-T, 0.0, T}
                                                 : std::vector<double>{0.0})
          {
            for (const double x : {e - d + s, e + d + s})
            {
              raw.insert(raw.end(),
                         {x, std::nextafter(x, -1e300), std::nextafter(x, 1e300)});
            }
          }
        }
      }
    }
    std::vector<double> qr(raw.rbegin(), raw.rend()), q3, qm{0.0, T};
    for (std::size_t i = 0; i < raw.size(); i += 3)
    {
      q3.push_back(raw[i]);
    }
    // A sparse list (MINORS 151): each member's window holds about one point, its middle.
    for (const auto &cl : res.clusters)
    {
      qm.push_back(0.5 * (cl.a + cl.b));
    }
    for (const auto *qq : {&raw, &qr, &q3, &qm})
    {
      sets++;
      points += qq->size();
      same += SameReading(identv2::Read(guard, res, *qq), identv2::Read(full, res, *qq));
    }
  }
  INFO(members << " members, " << points << " points");
  CHECK(members > 0);
  CHECK(sets == 4 * in.size());
  CHECK(same == sets);
}
