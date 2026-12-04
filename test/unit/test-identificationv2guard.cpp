// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P2: the guard of the class statement (round 19h's guard_r19h,
// design note 6.3-6.5), its constants table (5.3) and its site tables (the ruling of
// 2026-12-01: one generated table per group).

#include <algorithm>
#include <bit>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <numbers>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2guard.hpp"
#include "models/identificationv2sites.hpp"
#include "models/identificationv2sitesp2.hpp"
#include "models/identificationv2sitesprovider.hpp"
#include "models/identificationv2statementconstants.hpp"

using namespace palace;
namespace fs = std::filesystem;
namespace st = palace::identv2::sites_statement;

namespace
{

double Hex(const nlohmann::json &j)
{
  return std::strtod(j.at("hex").get<std::string>().c_str(), nullptr);
}

nlohmann::json Constants()
{
  std::ifstream in(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "statement" /
                   "p-default.json");
  REQUIRE(in.good());
  return nlohmann::json::parse(in);
}

}  // namespace

TEST_CASE("IdentificationV2 statement constants are the pinned file's, bit for bit",
          "[identificationv2][Serial]")
{
  // p-default.json: dump_constants.py's import of classify_r10a_h (P_DEFAULT, the module
  // constants, SEAM_BITS); the table identificationv2statementconstants.hpp member by
  // member.
  const auto j = Constants();
  const auto &p = j.at("P_DEFAULT");
  const auto &d = identv2::kStatementDefaults;
  const std::vector<std::pair<std::string, double>> reals = {
      {"ell", d.ell},
      {"ell_S", d.ell_S},
      {"ell_L", d.ell_L},
      {"c_hi", d.c_hi},
      {"c_lo", d.c_lo},
      {"band", d.band},
      {"g_merge", d.g_merge},
      {"L_max", d.L_max},
      {"Theta_max", d.Theta_max},
      {"mix_max", d.mix_max},
      {"P_c", d.P_c},
      {"D", d.D},
      {"rec_cap", d.rec_cap},
      {"S_chord", d.S_chord},
      {"tau_id", d.tau_id},
      {"g_join", d.g_join},
      {"L_cap", d.L_cap},
      {"Theta_merge", d.Theta_merge},
      {"phi_corner", d.phi_corner},
      {"ell_V", d.ell_V},
      {"dev_max", d.dev_max},
      {"sigma_stable", d.sigma_stable},
      {"rec_lo", d.rec_lo},
      {"coarse_reach", d.coarse_reach},
      {"s_dev", d.s_dev},
      {"g_strong", d.g_strong},
      {"vtx_reach", d.vtx_reach},
      {"phi_vertex", d.phi_vertex},
      {"d_chain", d.d_chain},
      {"node_max", d.node_max}};
  for (const auto &[key, value] : reals)
  {
    INFO(key);
    CHECK(Hex(p.at(key)) == value);
  }
  CHECK(p.at("n_sub_max").at("int").get<int>() == d.n_sub_max);
  CHECK(p.at("joint_on_arc").get<bool>() == d.joint_on_arc);
  CHECK(p.at("closing").get<bool>() == d.closing);
  CHECK(p.at("cell").get<bool>() == d.cell);
  CHECK(p.at("st_uniform").get<bool>() == d.st_uniform);
  CHECK(p.at("sec_density").get<std::string>() == d.sec_density);
  const auto &sdt = p.at("s_dev_type");
  CHECK(Hex(sdt.at("SA")) == d.s_dev_type[0]);
  CHECK(Hex(sdt.at("MS")) == d.s_dev_type[1]);
  CHECK(Hex(sdt.at("MA")) == d.s_dev_type[2]);
  REQUIRE(p.at("tail").size() == d.tail.size());
  for (const auto &row : d.tail)
  {
    INFO(row.name);
    const auto &t = p.at("tail").at(std::string(row.name));
    CHECK(Hex(t[0]) == row.length);
    CHECK(Hex(t[1]) == row.angle);
    CHECK((t[2].is_null() ? -1 : (t[2].get<bool>() ? 1 : 0)) == row.convex);
  }
  CHECK(p.size() == 38);  // every key of the file's P_DEFAULT is in the table
  const auto &m = j.at("module");
  CHECK(Hex(m.at("R")) == identv2::kRStatementUm);
  CHECK(Hex(m.at("PHI_TIE_DEG")) == identv2::kPhiTieDeg);
  CHECK(Hex(m.at("NODE_NOISE_UM")) == identv2::kNodeNoiseUm);
  CHECK(Hex(m.at("PHI_NOISE")) == identv2::kPhiNoise);
  CHECK(Hex(j.at("guard").at("ELL_A")) == identv2::kGuardAngleScaleUm);
  CHECK(Hex(j.at("guard").at("EPS")) == DBL_EPSILON);
  CHECK(j.at("LA").size() == identv2::kArcTableRows);
  REQUIRE(j.at("SEAM_BITS").size() == identv2::kSeamBits.size());
  for (const auto &bit : identv2::kSeamBits)
  {
    INFO(bit.name);
    CHECK(j.at("SEAM_BITS").at(std::string(bit.name)).at("int").get<std::uint32_t>() ==
          bit.bit);
  }
}

TEST_CASE("IdentificationV2 guard units and the per-site raise",
          "[identificationv2][Serial]")
{
  // begin() [Gh:29-36], guard(kind) [Gh:46-59], raised(kind, g0, F) [Gh:62-68].
  const identv2::Guard g(10000.0);
  const double gL = 4096.0 * DBL_EPSILON * (10000.0 + 1.9), gA = gL / (1.9 / 8.0);
  CHECK(g.gL() == gL);
  CHECK(g.Of(identv2::GuardKind::kL) == gL);
  CHECK(g.Of(identv2::GuardKind::kLR) == gL / 1.9);
  CHECK(g.Of(identv2::GuardKind::kA) == gA);
  CHECK(g.Of(identv2::GuardKind::kUr) == gA);
  CHECK(g.Of(identv2::GuardKind::kD) == gA * (180.0 / std::numbers::pi));
  CHECK_THROWS(g.Of(identv2::GuardKind::kN));
  CHECK(g.Raised(identv2::GuardKind::kA, gA, std::nullopt) == gA);
  CHECK(g.Raised(identv2::GuardKind::kA, gA, 1.0) == gA);  // gL x 1 < gA: the 19g guard
  CHECK(g.Raised(identv2::GuardKind::kA, gA, 1e3) == gL * 1e3);
  CHECK(g.Raised(identv2::GuardKind::kD, 1e-12, 1e3) ==
        gL * (180.0 / std::numbers::pi) * 1e3);
  CHECK(std::isnan(g.Raised(identv2::GuardKind::kA, gA, std::nan(""))));  // numpy's maximum
  CHECK(identv2::Degrees(1.0) == 180.0 / std::numbers::pi);
}

TEST_CASE("IdentificationV2 guard compares as exact arithmetic within the guard",
          "[identificationv2][Serial]")
{
  // cmp [Gh:92-131]: within the guard equality resolves as the written comparison would in
  // exact arithmetic; a designed value t with its tie offset eps reads a = t; NaN bypasses.
  const identv2::Guard g(10000.0);
  const double gL = g.gL(), gA = g.Of(identv2::GuardKind::kA);
  using identv2::CmpOp;
  const auto &L = st::k10a_105_7;  // cmp, kind L
  CHECK(g.Cmp(L, 1.0 + gL / 2, CmpOp::kLe, 1.0));
  CHECK_FALSE(g.Cmp(L, 1.0 - gL / 2, CmpOp::kLt, 1.0));
  CHECK(g.Cmp(L, 1.0 - gL / 2, CmpOp::kEq, 1.0));
  CHECK_FALSE(g.Cmp(L, 1.0 + 3 * gL, CmpOp::kLe, 1.0));
  CHECK_FALSE(g.Cmp(L, std::nan(""), CmpOp::kLe, 1.0));
  CHECK(g.Cmp(L, std::nan(""), CmpOp::kNe, 1.0));
  CHECK(g.Cmp(L, 2.0 - gL / 2, CmpOp::kGe, 2.0 - 1e-12, 2.0, -1e-12));  // reads a = t
  CHECK_FALSE(g.Cmp(L, 2.0 - 2 * gL, CmpOp::kGe, 2.0 - 1e-12, 2.0, -1e-12));
  CHECK(g.Cmp(L, 2.0 + gL / 2, CmpOp::kLt, 2.0 + 1e-12, 2.0, 1e-12));  // 0 < 1e-12
  const auto &A = st::k10a_182_60;  // cmp, kind A, takes an F
  CHECK_FALSE(g.Cmp(A, 0.5 + 2 * gA, CmpOp::kLe, 0.5));
  CHECK(g.Cmp(A, 0.5 + 2 * gA, CmpOp::kLe, 0.5, std::nullopt, 0.0, 1e4));  // raised by F
  const auto &Ur = st::k10a_923_19;  // cmp, kind Ur: relative to max(|a|, |b|)
  CHECK(g.Cmp(Ur, 1000.0, CmpOp::kLe, 1000.0 * (1 - 0.5 * gA)));
  CHECK_FALSE(g.Cmp(Ur, 1000.0, CmpOp::kLe, 1000.0 * (1 - 2 * gA)));
  CHECK_THROWS_AS(g.Count(L, 1.0, 1.0, identv2::CountHow::kCeil), std::logic_error);
}

namespace
{

// A sink that keeps every call (the record test's form, kept small here).
struct KeepSink : identv2::GuardSink
{
  std::vector<std::pair<std::string, std::size_t>> calls;
  std::vector<identv2::HalfTurnCall> half;
  void OnCall(const identv2::GuardCall &c) override
  {
    calls.emplace_back(std::string(c.site.Info().call), c.d.size());
  }
  void OnHalfTurn(const identv2::HalfTurnCall &c) override { half.push_back(c); }
};

// Rows of a test group for the helpers the statement's file does not call (round_,
// searchsorted, arange: ported from guard_r19h all the same).
constexpr identv2::SiteInfo kTestRound{"test",
                                       0,
                                       "t:round",
                                       identv2::GuardHelper::kRound,
                                       identv2::GuardKind::kL,
                                       "",
                                       "",
                                       "test",
                                       "",
                                       0,
                                       1,
                                       ""};
constexpr identv2::SiteInfo kTestSearch{"test",
                                        1,
                                        "t:search",
                                        identv2::GuardHelper::kSearchSorted,
                                        identv2::GuardKind::kL,
                                        "",
                                        "",
                                        "test",
                                        "",
                                        0,
                                        1,
                                        ""};
constexpr identv2::SiteInfo kTestArange{"test",
                                        2,
                                        "t:arange",
                                        identv2::GuardHelper::kArange,
                                        identv2::GuardKind::kN,
                                        "",
                                        "",
                                        "test",
                                        "",
                                        0,
                                        1,
                                        ""};

}  // namespace

TEST_CASE("IdentificationV2 guard element-wise calls record once and agree with one value",
          "[identificationv2][Serial]")
{
  KeepSink sink;
  const identv2::Guard g(10000.0, &sink);
  const double gL = g.gL();
  const std::vector<double> a{1.0 + gL / 2, 1.0 + 3 * gL, std::nan(""), 0.5};
  const auto out = g.Cmp(st::k10a_105_7, a, identv2::CmpOp::kLe, 1.0);
  REQUIRE(out.size() == 4);
  CHECK(sink.calls.size() == 1);
  CHECK(sink.calls[0].second == 4);
  for (std::size_t i = 0; i < a.size(); i++)
  {
    CHECK(static_cast<bool>(out[i]) ==
          g.Cmp(st::k10a_105_7, a[i], identv2::CmpOp::kLe, 1.0));
  }
  CHECK(sink.calls.size() == 5);
  const std::vector<double> three{1.0, 2.0, 3.0}, two{1.0, 2.0};
  CHECK_THROWS(g.Cmp(st::k10a_105_7, three, identv2::CmpOp::kLe, two));  // no broadcast
  CHECK(
      g.Cmp(st::k10a_105_7, three, identv2::CmpOp::kLe, std::vector<double>{2.0}).size() ==
      3);
  // count [Gh:133-149]: within its guard of an integer a count is that integer.
  const double h = 1.9 / 32;
  CHECK(g.Count(st::k10a_109_34, 3.0 - 1e-12, h, identv2::CountHow::kInt) == 3.0);
  CHECK(g.Count(st::k10a_109_34, 2.9, h, identv2::CountHow::kInt) == 2.0);
  CHECK(g.Arange(kTestArange, 0.0, 1.0 + 1e-12, 0.25).size() == 4);  // numpy: 5; pinned: 4
  CHECK(g.Arange(kTestArange, 0.0, 1.0, 0.3).size() == 4);
}

TEST_CASE("IdentificationV2 guard rounds, signs and wraps as round 19h rules",
          "[identificationv2][Serial]")
{
  KeepSink sink;
  const identv2::Guard g(10000.0, &sink);
  const double gA = g.Of(identv2::GuardKind::kA), pi = std::numbers::pi;
  // Python's round(x, 6): the exact binary value rounded, not rint(x 1e6) / 1e6 (CPython's
  // values, at and beside decimal ties; the second column differs from the double
  // rounding).
  CHECK(identv2::PyRound(2.675, 2) == 2.67);
  CHECK(identv2::PyRound(1.0000005, 6) == 1.000001);
  CHECK(identv2::PyRound(1.0000015, 6) == 1.000001);
  CHECK(identv2::PyRound(5e-07, 6) == 0.0);
  CHECK(identv2::PyRound(-1.0000025, 6) == -1.000002);
  CHECK(identv2::PyRound(34.2852495, 6) == 34.285249);  // rint route: 34.28525
  CHECK(identv2::PyRound(92.6702065, 6) == 92.670207);  // rint route: 92.670206
  CHECK(identv2::PyRound(6.9596255, 6) == 6.959625);    // rint route: 6.959626
  CHECK(g.Round(kTestRound, 0.125, 2) == 0.12);
  // sign [Gh:179-190]: 0 (with the plain sign's sign) within the guard; F raises it.
  const auto &S = st::k10a_479_48;
  CHECK(g.Sign(S, 0.5 * gA) == 0.0);
  CHECK(std::signbit(g.Sign(S, -0.5 * gA)));
  CHECK(g.Sign(S, 2 * gA) == 1.0);
  CHECK(g.Sign(S, 2 * gA, 1e3) == 0.0);
  CHECK(std::isnan(g.Sign(S, std::nan(""))));
  // mod [Gh:193-207]: a result within the guard below the period reads just below 0.
  const double below = 10.0 - g.gL() / 2;
  CHECK(g.Mod(st::k10a_240_18, below, 10.0) == below - 10.0);
  CHECK(g.Mod(st::k10a_240_18, -1.0, 10.0) == 9.0);
  // half_turn [Gh:210-231] (R19H-R1): the side of the raw turning; raw within its guard of
  // 0: UNPINNED-BY-GEOMETRY, +pi; away from +-pi the wrapped value stays.
  const auto &H = st::k10a_177_18, &Hr = st::k10a_177_18r;
  const double F = 2.0;
  CHECK(g.HalfTurn(H, Hr, -pi, 3.1, F) == pi);
  CHECK(g.HalfTurn(H, Hr, -pi, -3.1, F) == -pi);
  CHECK(g.HalfTurn(H, Hr, -pi, 1e-20, F) == pi);
  REQUIRE(!sink.half.empty());
  CHECK(sink.half.back().unpinned);
  CHECK(g.HalfTurn(H, Hr, 2.0, -3.1, F) == 2.0);
  CHECK(g.HalfTurn(H, Hr, pi - 0.5 * gA, -3.1, F) == -pi);
  CHECK_THROWS_AS(g.HalfTurn(H, H, -pi, 3.1, F), std::logic_error);
  // searchsorted [Gh:233-246]: elements within the guard of v count as equal to v.
  const std::vector<double> sorted{0.0, 1.0, 2.0};
  CHECK(g.SearchSorted(kTestSearch, sorted, 1.0 + g.gL() / 2,
                       identv2::SearchSide::kLeft)[0] == 1);
  CHECK(g.SearchSorted(kTestSearch, sorted, 1.0 - g.gL() / 2,
                       identv2::SearchSide::kRight)[0] == 2);
}

TEST_CASE("IdentificationV2 guard hands its record the factor and the right-hand operand",
          "[identificationv2][Serial]")
{
  // Ruling P3-R20 (shared commit S6): per value the factor F as the helper reads it and
  // cmp's right-hand operand b, each empty where the helper hands none.
  using V = std::vector<double>;
  struct FbSink : identv2::GuardSink
  {
    std::vector<std::pair<V, V>> calls;
    void OnCall(const identv2::GuardCall &c) override
    {
      calls.emplace_back(V(c.F.begin(), c.F.end()), V(c.b.begin(), c.b.end()));
    }
    void OnHalfTurn(const identv2::HalfTurnCall &) override {}
  } sink;
  const identv2::Guard g(10000.0, &sink), quiet(10000.0);
  for (const identv2::Guard *x : {&g, &quiet})  // a sink changes no answer
  {
    CHECK(x->Cmp(st::k10a_105_7, 0.25, identv2::CmpOp::kLe, 1.0, std::nullopt, 0.0, 3.0));
    CHECK(x->Cmp(st::k10a_105_7, 0.25, identv2::CmpOp::kLe, 1.0));
    CHECK(x->Cmp(st::k10a_105_7, V{0.25, 2.0}, identv2::CmpOp::kLe, 1.5, {.F = 4.0}) ==
          std::vector<std::uint8_t>{1, 0});
    CHECK(x->Sign(st::k10a_479_48, -2.0, 5.0) == -1.0);
    CHECK(x->Sign(st::k10a_479_48, V{1.0, -1.0}) == V{1.0, -1.0});
    CHECK(x->Round(kTestRound, 0.125, 2, 6.0) == 0.12);
  }
  REQUIRE(sink.calls.size() == 6);
  CHECK(sink.calls[0] == std::pair{V{3.0}, V{1.0}});            // _cmp1 with F
  CHECK(sink.calls[1] == std::pair{V{}, V{1.0}});               // _cmp1, no F: empty
  CHECK(sink.calls[2] == std::pair{V{4.0, 4.0}, V{1.5, 1.5}});  // broadcast to the values
  CHECK(sink.calls[3] == std::pair{V{5.0}, V{}});               // sign: no b
  CHECK(sink.calls[4] == std::pair{V{}, V{}});
  CHECK(sink.calls[5] == std::pair{V{6.0}, V{}});  // round_
}

TEST_CASE("IdentificationV2 guard breaks ties by the stated keys",
          "[identificationv2][Serial]")
{
  const identv2::Guard g(10000.0);
  const double gL = g.gL(), gD = g.Of(identv2::GuardKind::kD);
  // argmin0 [Gh:249-276] (10a:1179: distance, then |theta| (D, with its factors), L,
  // vertex): points 0 and 2 tie in distance and |theta| differs by 3 guards: the larger
  // |theta| wins; point 1 is clear. With large factors |theta| ties within its raised
  // guard: L decides.
  const std::vector<double> dd{0.0, 1.0, 0.0, gL / 2, 0.0, gL / 2};  // 2 candidates x 3
  const std::vector<double> theta{30.0, 30.0 + 3 * gD}, F{0.0, 0.0}, Fbig{1e6, 1e6};
  const std::vector<double> L{1.0, 2.0}, vtx{0.0, 1.0};
  const identv2::ArgMinKey keys[] = {{theta, identv2::GuardKind::kD, 1, F},
                                     {L, identv2::GuardKind::kLR, 1, {}},
                                     {vtx, std::nullopt, 1, {}}};
  const auto k = g.ArgMin0(st::k10a_1179_13, dd, 2, keys);
  CHECK(k == std::vector<std::size_t>{1, 1, 1});
  const identv2::ArgMinKey raised[] = {{theta, identv2::GuardKind::kD, 1, Fbig},
                                       {L, identv2::GuardKind::kLR, -1, {}}};
  CHECK(g.ArgMin0(st::k10a_1179_13, dd, 2, raised) == std::vector<std::size_t>{0, 1, 0});
  // sort_by [Gh:278-306]: keys within the guard of their neighbour are a tie, ordered by
  // tie.
  const std::vector<double> starts{1.0, 1.0 + gL / 2, 0.5};
  const auto order =
      g.SortBy(st::k10a_635_4, starts, [](std::size_t a, std::size_t b) { return a > b; });
  CHECK(order == std::vector<std::size_t>{2, 1, 0});
}

TEST_CASE("IdentificationV2 site tables are keyed on the record's call strings",
          "[identificationv2][Serial]")
{
  // gen_sites.py's tables: the statement's 195 call strings (round 19h's classify_r10a_h
  // 189, classify_r6_h 5, HalfTurn's derived sign) and the plane rule's one.
  const auto &t = st::kTable;
  CHECK(t.size() == 195);
  std::set<std::string_view> calls;
  for (std::size_t i = 0; i < t.size(); i++)
  {
    CHECK(t[i].row == i);
    CHECK(t[i].group == "statement");
    calls.insert(t[i].call);
  }
  CHECK(calls.size() == t.size());
  CHECK(st::k10a_444_62.calls == 2);
  CHECK(st::k10a_177_18.rows == "10a:177:18m");
  CHECK(st::k10a_177_18r.helper == identv2::GuardHelper::kSign);
  CHECK(st::k10a_177_18r.factor == "Fw");
  CHECK(st::k10a_292_14b.rows.empty());
  CHECK(st::kr6_38_11.file == "r6");
  CHECK(identv2::sites_p2::kp2_plane.kind == identv2::GuardKind::kL);
  CHECK(identv2::sites_p2::kTable.size() == 4);
  CHECK(identv2::sites_p2::kp2_layer.call == "p2:layer");
  CHECK(identv2::sites_p2::kp2_meets_lo.call == "p2:meets-lo");
  CHECK(identv2::sites_p2::kp2_meets_hi.kind == identv2::GuardKind::kL);
}

namespace
{

// record_site_outcomes.py's encoding: null, {"hex"}, {"int"}, or {"a": [hex], "shape",
// "bool"}.
bool IsArray(const nlohmann::json &j)
{
  return j.is_object() && j.contains("a");
}

std::vector<double> Values(const nlohmann::json &j)
{
  if (IsArray(j))
  {
    std::vector<double> v;
    for (const auto &x : j.at("a"))
    {
      v.push_back(std::strtod(x.get<std::string>().c_str(), nullptr));
    }
    return v;
  }
  if (j.is_boolean())
  {
    return {j.get<bool>() ? 1.0 : 0.0};
  }
  return {j.contains("int") ? static_cast<double>(j.at("int").get<long>()) : Hex(j)};
}

// An operand of a replayed call: a scalar stays a scalar, an array a view of its values.
identv2::Operand OperandOf(const nlohmann::json &j, std::vector<double> &store)
{
  store = Values(j);
  return IsArray(j) ? identv2::Operand(std::span<const double>(store))
                    : identv2::Operand(store.at(0));
}

identv2::CmpOp OpOf(const std::string &op)
{
  return op == "<"    ? identv2::CmpOp::kLt
         : op == "<=" ? identv2::CmpOp::kLe
         : op == ">"  ? identv2::CmpOp::kGt
         : op == ">=" ? identv2::CmpOp::kGe
         : op == "==" ? identv2::CmpOp::kEq
                      : identv2::CmpOp::kNe;
}

std::optional<identv2::GuardKind> KindOf(const nlohmann::json &j)
{
  if (j.is_null())
  {
    return std::nullopt;
  }
  const std::string k = j.get<std::string>();
  using K = identv2::GuardKind;
  return k == "L"    ? K::kL
         : k == "LR" ? K::kLR
         : k == "A"  ? K::kA
         : k == "U"  ? K::kU
         : k == "Ur" ? K::kUr
                     : K::kD;
}

// The recorded call's site in the statement's table (or the plane group's).
const identv2::SiteInfo &SiteOf(const std::string &call)
{
  for (const auto &row : st::kTable)
  {
    if (row.call == call)
    {
      return row;
    }
  }
  throw std::out_of_range("no site " + call);
}

// Bit equality of two arrays (a NaN equals a NaN of the same bits).
bool SameValues(const std::vector<double> &a, const std::vector<double> &b)
{
  return a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(),
                                            [](double x, double y)
                                            {
                                              return std::bit_cast<std::uint64_t>(x) ==
                                                     std::bit_cast<std::uint64_t>(y);
                                            });
}

// Replays cmp: one value through _cmp1's path, else the element-wise path.
std::vector<double> ReplayCmp(const identv2::Guard &g, const identv2::SiteInfo &site,
                              const nlohmann::json &x)
{
  std::vector<double> va, vb, vs, vt, ve, vf;
  const bool scalar = !IsArray(x.at("a")) && !IsArray(x.at("b")) &&
                      x.at("scale").is_null() && !IsArray(x.at("t")) &&
                      !IsArray(x.at("eps")) && !IsArray(x.at("F"));
  const auto op = OpOf(x.at("op").get<std::string>());
  if (scalar)
  {
    auto opt = [](const nlohmann::json &j)
    { return j.is_null() ? std::optional<double>() : std::optional<double>(Values(j)[0]); };
    return {g.Cmp(site, Values(x.at("a"))[0], op, Values(x.at("b"))[0], opt(x.at("t")),
                  Values(x.at("eps"))[0], opt(x.at("F")))
                ? 1.0
                : 0.0};
  }
  identv2::CmpExtra e;
  e.eps = OperandOf(x.at("eps"), ve);
  if (!x.at("scale").is_null())
  {
    e.scale = OperandOf(x.at("scale"), vs);
  }
  if (!x.at("t").is_null())
  {
    e.t = OperandOf(x.at("t"), vt);
  }
  if (!x.at("F").is_null())
  {
    e.F = OperandOf(x.at("F"), vf);
  }
  const auto r = g.Cmp(site, OperandOf(x.at("a"), va), op, OperandOf(x.at("b"), vb), e);
  return std::vector<double>(r.begin(), r.end());
}

// Replays argmin0 (dd as candidates x points, keys with kind, sense and factors) and
// sort_by (keys, ties compared as tuples).
std::vector<double> ReplayOrder(const identv2::Guard &g, const identv2::SiteInfo &site,
                                const std::string &helper, const nlohmann::json &x)
{
  std::vector<std::size_t> idx;
  if (helper == "argmin0")
  {
    const auto dd = Values(x.at("dd"));
    const std::size_t C = x.at("dd").at("shape")[0].get<std::size_t>();
    std::vector<std::vector<double>> vals, facs;
    for (const auto &k : x.at("keys"))
    {
      vals.push_back(Values(k.at("values")));
      facs.push_back(k.at("factors").is_null() ? std::vector<double>{}
                                               : Values(k.at("factors")));
    }
    std::vector<identv2::ArgMinKey> keys;
    for (std::size_t i = 0; i < vals.size(); i++)
    {
      const auto &k = x.at("keys")[i];
      keys.push_back({vals[i], KindOf(k.at("kind")),
                      static_cast<int>(k.at("sense").at("int").get<long>()), facs[i]});
    }
    idx = g.ArgMin0(site, dd, C, keys);
  }
  else
  {
    const auto keys = Values(x.at("keys"));
    const auto flat = Values(x.at("ties"));
    const std::size_t w = keys.empty() ? 0 : flat.size() / keys.size();
    idx = g.SortBy(site, keys,
                   [&](std::size_t a, std::size_t b)
                   {
                     return std::lexicographical_compare(
                         flat.begin() + a * w, flat.begin() + (a + 1) * w,
                         flat.begin() + b * w, flat.begin() + (b + 1) * w);
                   });
  }
  return std::vector<double>(idx.begin(), idx.end());
}

// Replays count, sign, mod, half_turn, argmin0 and sort_by as the record's helper names
// them.
std::vector<double> ReplayOther(const identv2::Guard &g, const identv2::SiteInfo &site,
                                const std::string &helper, const nlohmann::json &x)
{
  std::vector<double> v0, v1;
  auto opt = [&](const nlohmann::json &j)
  { return j.is_null() ? std::optional<identv2::Operand>() : OperandOf(j, v1); };
  if (helper == "count")
  {
    const std::string how = x.at("how").get<std::string>();
    const auto h = how == "ceil"    ? identv2::CountHow::kCeil
                   : how == "floor" ? identv2::CountHow::kFloor
                                    : identv2::CountHow::kInt;
    const double hh = Values(x.at("h"))[0];
    return IsArray(x.at("q"))
               ? g.Count(site, OperandOf(x.at("q"), v0), hh, h)
               : std::vector<double>{g.Count(site, Values(x.at("q"))[0], hh, h)};
  }
  if (helper == "sign" || helper == "mod")
  {
    const bool arr = IsArray(x.at("x")) || IsArray(x.at("F"));
    if (!arr)
    {
      const auto F = x.at("F").is_null() ? std::optional<double>() : Values(x.at("F"))[0];
      const double y = Values(x.at("x"))[0];
      return {helper == "sign" ? g.Sign(site, y, F)
                               : g.Mod(site, y, Values(x.at("T"))[0], F)};
    }
    return helper == "sign" ? g.Sign(site, OperandOf(x.at("x"), v0), opt(x.at("F")))
                            : g.Mod(site, OperandOf(x.at("x"), v0), Values(x.at("T"))[0],
                                    opt(x.at("F")));
  }
  if (helper == "half_turn")
  {
    const auto &sign = SiteOf(std::string(site.call) + "r");
    return {g.HalfTurn(site, sign, Values(x.at("wrapped"))[0], Values(x.at("raw"))[0],
                       Values(x.at("F"))[0])};
  }
  return ReplayOrder(g, site, helper, x);
}

// One record file of record_site_outcomes.py replayed through the C++ guard: per call
// string (calls, calls bit-equal); flips counts the calls whose pinned answer differs from
// the file's own comparison.
std::map<std::string, std::pair<long, long>> ReplaySites(const fs::path &path, long &flips)
{
  std::ifstream in(path);
  REQUIRE(in.good());
  std::string line;
  std::map<std::string, std::pair<long, long>> per_site;
  while (std::getline(in, line))
  {
    const auto row = nlohmann::json::parse(line);
    if (!row.contains("site"))
    {
      continue;  // the counts line
    }
    const std::string call = row.at("site").get<std::string>(), helper = row.at("helper");
    const identv2::Guard g(Hex(row.at("X")));
    const auto &site = SiteOf(call);
    const auto got = helper == "cmp" ? ReplayCmp(g, site, row.at("args"))
                                     : ReplayOther(g, site, helper, row.at("args"));
    auto &c = per_site[call];
    c.first++;
    c.second += SameValues(got, Values(row.at("out")));
    flips += row.at("flip").get<bool>();
  }
  return per_site;
}

}  // namespace

TEST_CASE("IdentificationV2 guard answers as the pinned file's record, site by site",
          "[identificationv2][Serial]")
{
  // sites-map.jsonl (record_site_outcomes.py on the gated set map): per call string up to
  // 24 calls of the pinned statement with their inputs, the guard's domain and the pinned
  // output (those whose pinned answer differs from the file's own comparison first). Each
  // is replayed through the C++ guard at the same site: every output bit-equal.
  long flips = 0;
  const auto per_site = ReplaySites(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                                        "statement" / "sites-map.jsonl",
                                    flips);
  long equal = 0;
  for (const auto &[call, c] : per_site)
  {
    INFO(call << ": " << c.second << " of " << c.first);
    CHECK(c.second == c.first);
    equal += (c.second == c.first);
  }
  INFO("sites " << per_site.size() << ", equal " << equal << ", pinned-differs calls "
                << flips);
  CHECK(equal == static_cast<long>(per_site.size()));
}

TEST_CASE("IdentificationV2 guard answers as the pinned file's record on further sets",
          "[identificationv2][Serial]")
{
  // Every sites-<set>.jsonl in PALACE_IDV2_SITES (record_site_outcomes.py on the sets att,
  // r16 and main's meander family, kept outside the repository): the same replay as map's.
  const char *dir = std::getenv("PALACE_IDV2_SITES");
  if (!dir)
  {
    SKIP("Set PALACE_IDV2_SITES to a directory of sites-<set>.jsonl records to run it");
  }
  std::set<std::string> calls;
  long files = 0, flips = 0;
  for (const auto &entry : fs::directory_iterator(dir))
  {
    const auto name = entry.path().filename().string();
    if (!name.starts_with("sites-") || entry.path().extension() != ".jsonl")
    {
      continue;
    }
    files++;
    for (const auto &[call, c] : ReplaySites(entry.path(), flips))
    {
      INFO(name << " " << call << ": " << c.second << " of " << c.first);
      CHECK(c.second == c.first);
      calls.insert(call);
    }
  }
  WARN("IdentificationV2 guard replay: " << files << " records, " << calls.size()
                                         << " call strings, pinned-differs calls "
                                         << flips);
  CHECK(files > 0);
}

TEST_CASE("IdentificationV2 guard a tie offset states a side not a size",
          "[identificationv2][Serial]")
{
  // test_guard_r19i.py's test_a_tie_offset_states_a_side_not_a_size (round 19i, T0,
  // R19I-R16): b = t + eps with eps the file's literal window; a op t, and within the guard
  // of t the side is eps's sign: its size is not read (the guard's domain as the case's).
  const identv2::Guard g(5124.0);
  const double gL = g.gL(), t = 3.0;
  using identv2::CmpOp;
  const auto &L = st::k10a_105_7;                                    // cmp, kind L
  CHECK_FALSE(g.Cmp(L, t + gL / 4, CmpOp::kGe, t + 1e-9, t, 1e-9));  // at t: 0 >= 1e-9
  CHECK(g.Cmp(L, t + gL / 4, CmpOp::kGe, t - 1e-9, t, -1e-9));       // at t: 0 >= -1e-9
  CHECK_FALSE(g.Cmp(L, t + gL / 4, CmpOp::kGe, t + 1e-3, t, 1e-3));  // as 1e-9: no size
  CHECK(g.Cmp(L, t + 4 * gL, CmpOp::kGe, t + 1e-3, t, 1e-3));        // a >= t, not t + eps
  // the element-wise path reads the same four
  const std::vector<double> eps{1e-9, -1e-9, 1e-3, 1e-3};  // an Operand is a view
  identv2::CmpExtra x;
  x.t = identv2::Operand(t);
  x.eps = identv2::Operand(eps);
  const std::vector<double> a{t + gL / 4, t + gL / 4, t + gL / 4, t + 4 * gL};
  const std::vector<double> b{t + 1e-9, t - 1e-9, t + 1e-3, t + 1e-3};
  CHECK(g.Cmp(L, identv2::Operand(a), CmpOp::kGe, identv2::Operand(b), x) ==
        std::vector<std::uint8_t>{0, 1, 0, 1});
}

TEST_CASE("IdentificationV2 guard count and searchsorted pin to the guard",
          "[identificationv2][Serial]")
{
  // test_guard_r19i.py's test_count_and_searchsorted_pin_to_the_guard: a count within its
  // guard of an integer reads the integer under ceil, floor and int; searchsorted counts an
  // element within the guard of v as equal to v.
  const identv2::Guard g(5124.0);
  const double gL = g.gL(), h = 0.25;
  const auto &N = st::k10a_109_34;  // count, kind N
  CHECK(g.Count(N, 5.0 + 1e-13, h, identv2::CountHow::kCeil) == 5.0);
  CHECK(g.Count(N, 5.0 - 1e-13, h, identv2::CountHow::kFloor) == 5.0);
  CHECK(g.Count(N, 5.0 - 1e-13, h, identv2::CountHow::kInt) == 5.0);
  CHECK(g.Count(N, 5.3, h, identv2::CountHow::kCeil) == 6.0);
  const auto &S = identv2::sites_provider::kprov_106_16;  // searchsorted, kind L
  const std::vector<double> a{1.0, 2.0, 3.0};
  using identv2::SearchSide;
  CHECK(g.SearchSorted(S, a, identv2::Operand(2.0 + gL / 4), SearchSide::kLeft)[0] == 1);
  CHECK(g.SearchSorted(S, a, identv2::Operand(2.0 - gL / 4), SearchSide::kRight)[0] == 2);
  CHECK(g.SearchSorted(S, a, identv2::Operand(2.0 + 4 * gL), SearchSide::kLeft)[0] == 2);
}
