// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <random>
#include <span>
#include <string>
#include <tuple>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include "models/identificationv2armtable.hpp"
#include "models/identificationv2provider.hpp"

using namespace palace;

//
// IDENTIFICATION v2, PACKAGE P3, COMMIT 4 (design note 7.1-7.3, 13.2, 15.3; rulings P3-R10,
// P3-R11): the context read's hand cases, each against the pinned provider_r16_h.py's own
// answer (a37b0af06236d983; the lane's tool bin/c4/ctx_answers.py computed them): the
// prune's bound, the facing domain's edge through the guard, a far pair at a threshold, the
// grid against the file's box, the uncertain corners and the tangent turned by the chord.
//

TEST_CASE("IdentificationV2 provider context prune follows the context table",
          "[identificationv2][Serial]")
{
  // P3-R11 (3): the largest distance of a hit from its point over the table's segments (g
  // 16.05 R with reach 5.25 R for CTX13) and the prune kCtxPruneMarginR beyond it; a longer
  // reach at the largest gap moves both
  const identv2::CtxRules cp;
  const double R = identv2::kRStatementUm;
  CHECK(identv2::CtxHitBound(cp) == std::hypot(15.8 + 0.25, 5.0 + 0.25) * R);
  CHECK(identv2::CtxPruneRadius(cp) == identv2::CtxHitBound(cp) + 4.0 * R);
  auto longer = cp;
  longer.reach_R[3] = 12.0;
  CHECK(identv2::CtxHitBound(longer) == std::hypot(15.8 + 0.25, 12.0 + 0.25) * R);
  CHECK(identv2::CtxPruneRadius(longer) > identv2::CtxPruneRadius(cp));
}

namespace
{

// The provider sites' calls, values and flips of a guard (as the record's _rec counts
// them).
class Sites : public identv2::GuardSink
{
public:
  void OnCall(const identv2::GuardCall &call) override
  {
    auto &e = n[std::string(call.site.Info().call)];
    e[0] += 1, e[1] += static_cast<long>(call.d.size()), e[2] += call.flips;
  }
  void OnHalfTurn(const identv2::HalfTurnCall &) override {}
  std::map<std::string, std::array<long, 3>> n;
};

// A straight open chain along x of length T (metal on its left: its normal points to -y).
identv2::ChainReading Straight(double T)
{
  identv2::ChainReading rd;
  rd.atoms.P = {0.0, 0.0, T, 0.0}, rd.atoms.s = {0.0, T}, rd.atoms.T = T;
  rd.guard_X = 40.0;
  return rd;
}

// A layer of the read chain (index 0, no row) and another chain holding one convex row (a
// V90x vertex by default) with its angle factor F (column 7), or a fillet of radius ra (R).
identv2::LayerCorners OneRow(double x, double y, double th = 90.0, double F = 0.0,
                             double vertex = 1.0, double ra = 0.0)
{
  identv2::CornerRows other;
  other.x = {x}, other.y = {y}, other.th = {th}, other.convex = {1.0},
  other.vertex = {vertex};
  other.s = {0.0}, other.ra = {ra}, other.F = {F};
  const std::vector<identv2::CornerRows> ctx = {identv2::CornerRows{}, other}, unc(2);
  return identv2::LayerCornersOf(ctx, unc);
}

constexpr auto kBox = identv2::CtxPrune::kBox, kGrid = identv2::CtxPrune::kGrid;

}  // namespace

TEST_CASE(
    "IdentificationV2 provider context read's facing domain edge is the pinned file's",
    "[identificationv2][Serial]")
{
  // A V90x corner of another chain at x = 20 um, g below the chain, read at 10, 20, 30 um
  // (bin/c4/ctx_answers.py, case A): flagged "CTX" at every g; inside the domain at 1.5
  // and 3.0 R and 1e-12 um beyond 3.0 R (within the guard: the tie reads g = 3.0 R),
  // outside at 1e-9 R beyond; the file's site counts in both forms (the corner within every
  // point's prune). Round 19i's guard (T0, R19I-R16): at 1e-12 um beyond, the gap's upper
  // bound prov:305:73 flips too (the tie offset read as a side; the lane's
  // bin/ctx_answers_19i.py).
  const double R = identv2::kRStatementUm;
  const std::map<std::string, std::array<long, 3>> base = {
      {"prov:117:16", {1, 3, 0}}, {"prov:285:8", {2, 6, 0}},  {"prov:288:20", {2, 6, 0}},
      {"prov:301:28", {1, 1, 0}}, {"prov:305:33", {1, 3, 0}}, {"prov:305:73", {1, 3, 0}},
      {"prov:336:12", {1, 1, 0}}, {"prov:344:15", {1, 3, 0}}, {"prov:344:41", {1, 3, 0}},
      {"prov:344:63", {1, 3, 0}}, {"prov:351:39", {1, 3, 0}}};
  struct Case
  {
    double g;
    std::uint8_t dom;
    long flips_285, flips_305;
  };
  for (const auto &[g, dom, f285, f305] :
       {Case{1.5 * R, 1, 0, 0}, Case{3.0 * R, 1, 0, 0}, Case{3.0 * R + 1e-12, 1, 6, 3},
        Case{3.0 * R + 1e-9 * R, 0, 0, 0}})
  {
    const auto rd = Straight(40.0);
    const auto layer = OneRow(20.0, -g);
    for (const auto prune : {kBox, kGrid})
    {
      INFO("g " << g << " prune " << (prune == kBox ? "box" : "grid"));
      Sites sink;
      const identv2::Guard guard(40.0, &sink);
      const std::vector<double> q = {10.0, 20.0, 30.0};
      const std::vector<std::int8_t> code(3, 0);
      const auto f = identv2::CtxRead(guard, rd, {&layer, 0, prune}, false, q, code,
                                      identv2::StatementArmTable().facing, {});
      CHECK(f.ctx == std::vector<std::uint8_t>(3, 1));
      CHECK(f.cls == std::vector<std::string>(3, "CTX"));
      CHECK(f.dom == std::vector<std::uint8_t>(3, dom));
      auto want = base;
      want["prov:285:8"][2] = f285, want["prov:305:73"][2] = f305;
      CHECK(sink.n == want);
    }
  }
}

TEST_CASE("IdentificationV2 provider context read's far pair flips in the file's box only",
          "[identificationv2][Serial]")
{
  // P3-R11 (4) (bin/c4/ctx_answers.py, case B): a corner 25 R along from the point read at
  // 5 um and 1e-12 um beyond g_min: inside the file's box (29.3 R), beyond the prune (20.9
  // R). The box form compares the pair and counts the file's flip at prov:344:15; the grid
  // form makes the same calls with no value; no output moves (no hit either way).
  const double R = identv2::kRStatementUm;
  const auto rd = Straight(100.0);
  const auto layer = OneRow(5.0 + 25 * R, -(0.25 * R + 1e-12));
  for (const auto prune : {kBox, kGrid})
  {
    Sites sink;
    const identv2::Guard guard(40.0, &sink);
    const auto f = identv2::CtxRead(guard, rd, {&layer, 0, prune}, false, std::vector{5.0},
                                    std::vector<std::int8_t>{0},
                                    identv2::StatementArmTable().facing, {});
    CHECK((f.ctx == std::vector<std::uint8_t>{0} && f.dom == std::vector<std::uint8_t>{0}));
    CHECK(f.cls == std::vector<std::string>{""});
    const long v = prune == kBox ? 1 : 0;
    CHECK(sink.n ==
          std::map<std::string, std::array<long, 3>>{{"prov:117:16", {1, 1, 0}},
                                                     {"prov:285:8", {2, 2 * v, 0}},
                                                     {"prov:288:20", {2, 2 * v, 0}},
                                                     {"prov:301:28", {1, 1, 0}},
                                                     {"prov:305:33", {1, v, 0}},
                                                     {"prov:305:73", {1, v, 0}},
                                                     {"prov:336:12", {1, 1, 0}},
                                                     {"prov:344:15", {1, v, v}},
                                                     {"prov:344:41", {1, v, 0}},
                                                     {"prov:344:63", {1, v, 0}},
                                                     {"prov:351:39", {1, v, 0}}});
  }
}

namespace
{

// A layer of 120 corner rows spread over 320 x 320 um around a three-chord chain (rows of
// the chain itself among them; every third a V90x corner 2-6 um off its first chord on the
// metal side), drawn by a fixed linear congruential sequence.
identv2::LayerCorners SpreadRows(std::uint64_t seed)
{
  identv2::CornerRows own, other;
  const auto next = [&seed]
  {
    seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(seed >> 11) * 0x1.0p-53;
  };
  for (int k = 0; k < 120; k++)
  {
    auto &c = next() < 0.2 ? own : other;
    const bool near = k % 3 == 0;
    c.x.push_back(near ? 200.0 * next() : -60.0 + 320.0 * next());
    c.y.push_back(near ? -2.0 - 4.0 * next() : -60.0 + 320.0 * next());
    c.th.push_back(near ? 90.0
                        : std::array{30.0, 45.0, 90.0, 91.0, 135.0}[int(5 * next())]);
    c.convex.push_back(near || next() < 0.7), c.vertex.push_back(near || next() < 0.8);
    c.s.push_back(600.0 * next()), c.ra.push_back(next()), c.F.push_back(0.0);
  }
  const std::vector<identv2::CornerRows> ctx = {own, other}, unc(2);
  return identv2::LayerCornersOf(ctx, unc);
}

}  // namespace

TEST_CASE("IdentificationV2 provider context grid prune reads as the file's box",
          "[identificationv2][Serial]")
{
  // Note 15.3 (N3) and P3-R11 (3): on a spread-out layer the grid form gives every flag,
  // class and dom of the file's box form under the reads read() makes (the gaps and reaches
  // moved, the domain's bounds moved, the tangent turned) and with a longer reach at the
  // largest gap (the prune follows the table it is given); it compares fewer values.
  identv2::ChainReading rd;
  rd.atoms.P = {0, 0, 200, 0, 200, 200, 0, 200}, rd.atoms.s = {0, 200, 400},
  rd.atoms.T = 600;
  std::vector<double> q, drot;
  for (int k = 0; k <= 600; k++)
  {
    q.push_back(k), drot.push_back(0.01 * std::sin(k));
  }
  const std::vector<std::int8_t> code(q.size(), 0);
  identv2::CtxRules longer;
  longer.reach_R[3] = 12.0;
  struct Read
  {
    double dg, dth;
    bool turned;
  };
  long flags = 0, inside = 0;
  for (std::uint64_t seed : {1u, 2u, 3u})
  {
    const auto layer = SpreadRows(seed);
    for (const auto &cp : {identv2::CtxRules{}, longer})
    {
      for (const auto &[dg, dth, turned] :
           {Read{0, 0, false}, Read{0.25, 1, false}, Read{-0.25, -1, true}})
      {
        Sites sb, sg;
        const identv2::Guard gb(260.0, &sb), gg(260.0, &sg);
        const auto dr = turned ? std::span<const double>(drot) : std::span<const double>{};
        const auto &fac = identv2::StatementArmTable().facing;
        const auto b = identv2::CtxRead(gb, rd, {&layer, 0, kBox}, false, q, code, fac, cp,
                                        dg, dth, dr);
        const auto g = identv2::CtxRead(gg, rd, {&layer, 0, kGrid}, false, q, code, fac, cp,
                                        dg, dth, dr);
        CHECK((b.ctx == g.ctx && b.cls == g.cls && b.dom == g.dom));
        CHECK(sg.n.at("prov:344:15")[1] < sb.n.at("prov:344:15")[1]);
        CHECK(sg.n.at("prov:336:12") ==
              sb.n.at("prov:336:12"));  // a row site: the box rows
        flags += std::count(b.ctx.begin(), b.ctx.end(), 1);
        inside += std::count(b.dom.begin(), b.dom.end(), 1);
      }
    }
  }
  INFO("flags " << flags << " inside " << inside);
  CHECK((flags > 0 && inside > 0));
}

TEST_CASE("IdentificationV2 provider context read's measured class and gap are the pinned "
          "file's",
          "[identificationv2][Serial]")
{
  // bin/c4/ctx_answers.py, cases A1.4 and D: a V90x corner 1.4 R off (below the measured
  // gap: UNMEASURED, outside the domain); a corner at 95 + 1e-5 deg 1.5 R off, measured and
  // inside only with its factor 1e5 in column 7 (prov:336:12 and 301:28 flip: _fcc,
  // F_theta)
  const double R = identv2::kRStatementUm;
  struct Case
  {
    double g, th, F;
    std::string cls;
    std::uint8_t dom;
    long flips;
  };
  for (const auto &c : {Case{1.4 * R, 90.0, 0.0, "UNMEASURED", 0, 0},
                        Case{1.5 * R, 95.00001, 1e5, "CTX", 1, 1},
                        Case{1.5 * R, 95.00001, 0.0, "UNMEASURED", 0, 0}})
  {
    INFO("g " << c.g << " th " << c.th << " F " << c.F);
    const auto rd = Straight(40.0);
    const auto layer = OneRow(20.0, -c.g, c.th, c.F);
    for (const auto prune : {kBox, kGrid})
    {
      Sites sink;
      const identv2::Guard guard(40.0, &sink);
      const auto f = identv2::CtxRead(
          guard, rd, {&layer, 0, prune}, false, std::vector{10.0, 20.0, 30.0},
          std::vector<std::int8_t>(3, 0), identv2::StatementArmTable().facing, {});
      CHECK(f.ctx == std::vector<std::uint8_t>(3, 1));
      CHECK(f.cls == std::vector<std::string>(3, c.cls));
      CHECK(f.dom == std::vector<std::uint8_t>(3, c.dom));
      CHECK(sink.n.at("prov:336:12") == std::array<long, 3>{1, 1, c.flips});
      CHECK(sink.n.at("prov:301:28") == std::array<long, 3>{1, 1, c.flips});
    }
  }
}

TEST_CASE("IdentificationV2 provider item 28's facing branch is refused by name",
          "[identificationv2][Serial]")
{
  // The twin of test_provider_r16_i.py's test_item_28s_two_branches_are_refused_by_name
  // (its prov:303 half; R19I-R31 Q5, list item 28): the shipped entry read as kind F meets
  // a convex row 1.5 R off: TABLE-UNSUPPORTED with the field, under both prunes; as shipped
  // (kind V) it is served. (Its prov:208 half: test-identificationv2provider.cpp.)
  const double R = identv2::kRStatementUm;
  const auto served = identv2::StatementArmTable().facing;
  REQUIRE((served.size() == 1 && served[0].kind == "V"));
  auto fac = served;
  fac[0].kind = "F";
  const auto rd = Straight(40.0);
  const auto layer = OneRow(20.0, -1.5 * R, 95.00001, 0.0, 0.0, 1.0);
  for (const auto prune : {kBox, kGrid})
  {
    const identv2::Guard guard(40.0);
    const auto read = [&](const std::vector<identv2::FacingEntry> &f)
    {
      return identv2::CtxRead(guard, rd, {&layer, 0, prune}, false,
                              std::vector{10.0, 20.0, 30.0}, std::vector<std::int8_t>(3, 0),
                              f, {});
    };
    CHECK_THROWS_MATCHES(read(fac), identv2::TableUnsupported,
                         Catch::Matchers::Message(
                             "identification v2: TABLE-UNSUPPORTED: a facing entry of kind "
                             "'F' (field 'kind': only 'V' is served)"));
    CHECK_NOTHROW(read(served));
  }
}

TEST_CASE("IdentificationV2 provider corner rows raise the angle's guard by F_theta",
          "[identificationv2][Serial]")
{
  // bin/c4/ctx_answers.py, case C: a vertex 1e-5 deg below min_deg (20 deg) at 20 um of a
  // straight chain is a corner row only with its factor 1e5 (prov:270:15 flips: F_theta):
  // (20, 0, 19.99999 deg, convex, a vertex, s 20, radius 0, F 1e5)
  for (const auto F : {std::optional<double>(1e5), std::optional<double>()})
  {
    auto rd = Straight(40.0);
    identv2::SubCluster sb;
    sb.a = sb.b = sb.cen = 20.0, sb.kind = 'V', sb.theta = 20.0 - 1e-5, sb.F_theta = F;
    identv2::Member m;
    m.a = m.b = 20.0, m.subs = {sb};
    rd.clusters = {m};
    Sites sink;
    const identv2::Guard guard(40.0, &sink);
    const auto rows = identv2::CtxCorners(guard, rd, {}, identv2::StatementCalls{});
    CHECK(sink.n.at("prov:270:15") == std::array<long, 3>{1, 1, F ? 1 : 0});
    REQUIRE(rows.Size() == (F ? 1u : 0u));
    CHECK((!F || (rows.x[0] == 20.0 && rows.y[0] == 0.0 && rows.th[0] == 20.0 - 1e-5 &&
                  rows.convex[0] == 1.0 && rows.vertex[0] == 1.0 && rows.s[0] == 20.0 &&
                  rows.ra[0] == 0.0 && rows.F[0] == 1e5)));
  }
}

TEST_CASE(
    "IdentificationV2 provider context read's fillet row and box are the pinned file's",
    "[identificationv2][Serial]")
{
  // bin/c4/ctx_answers.py, cases E and F: a fillet row (radius 1 R) at 90 deg 1.5 R off is
  // flagged UNMEASURED and outside the domain (meas and the domain need a vertex); a row in
  // the box's x range 58 um off in y (the box reaches 55.67 um; the row in the grid cell of
  // its edge) is outside the file's box: no compare but _pos_tan
  const double R = identv2::kRStatementUm;
  const auto rd = Straight(40.0);
  const std::vector<double> q = {10.0, 20.0, 30.0};
  const std::vector<std::int8_t> code(3, 0);
  for (const auto prune : {kBox, kGrid})
  {
    const auto fillet = OneRow(20.0, -1.5 * R, 90.0, 0.0, 0.0, 1.0),
               far = OneRow(20.0, -58.0);
    Sites a, b;
    const identv2::Guard ga(40.0, &a), gb(40.0, &b);
    const auto &fac = identv2::StatementArmTable().facing;
    const auto e = identv2::CtxRead(ga, rd, {&fillet, 0, prune}, false, q, code, fac, {});
    const auto f = identv2::CtxRead(gb, rd, {&far, 0, prune}, false, q, code, fac, {});
    CHECK((e.ctx == std::vector<std::uint8_t>(3, 1) &&
           e.dom == std::vector<std::uint8_t>(3, 0)));
    CHECK(e.cls == std::vector<std::string>(3, "UNMEASURED"));
    CHECK((f.ctx == std::vector<std::uint8_t>(3, 0) &&
           f.cls == std::vector<std::string>(3, "")));
    CHECK(b.n == std::map<std::string, std::array<long, 3>>{{"prov:117:16", {1, 3, 0}}});
  }
}

TEST_CASE(
    "IdentificationV2 provider read's facing provision and band are the pinned file's",
    "[identificationv2][Serial]")
{
  // bin/c4/ctx_answers.py, cases G and G2: read() on a 100-um straight chain holding no
  // member and one OWN V90x row at (50, -3) um (a facing gap of 1.58 R) with s = 50 + 16 R
  // (G: the facing model provides on points 98-199, banded 96-201) or 50 + 2.5 R (G2: its
  // own-far end meets its reach's end, no flag, banded 96-99 by the moved reads); the
  // statement's read stubbed (code 0, no seam bit); points 0.25 um apart
  const double R = identv2::kRStatementUm;
  identv2::ProviderMap pm;
  pm.pieces = {identv2::ProviderPiece{0.0, 100.0, 0, -1}};
  identv2::StatementCalls calls;
  calls.read =
      [](const identv2::Guard &, const identv2::ChainReading &, std::span<const double> q)
  {
    identv2::PointReading o;
    o.code.assign(q.size(), 0), o.mask.assign(q.size(), 0);
    return o;
  };
  std::vector<double> q;
  for (int i = 0; i <= 400; i++)
  {
    q.push_back(i * 0.25);
  }
  struct Case
  {
    double s;
    std::size_t lo, hi, band_lo, band_hi;  // the provision's points [lo, hi), the band's
  };
  for (const auto &c :
       {Case{50.0 + 16 * R, 98, 200, 96, 202}, Case{50.0 + 2.5 * R, 0, 0, 96, 100}})
  {
    identv2::CornerRows own;
    own.x = {50.0}, own.y = {-3.0}, own.th = {90.0}, own.convex = {1.0}, own.vertex = {1.0};
    own.s = {c.s}, own.ra = {0.0}, own.F = {0.0};
    const auto layer =
        identv2::LayerCornersOf(std::vector{own}, std::vector{identv2::CornerRows{}});
    for (const auto prune : {kBox, kGrid})
    {
      const identv2::Guard guard(40.0);
      const auto o =
          identv2::ReadProvider(guard, Straight(100.0), pm, q, calls, {&layer, 0, prune});
      for (std::size_t i = 0; i < q.size(); i++)
      {
        INFO("s " << c.s << " point " << i);
        const bool in = c.lo <= i && i < c.hi;
        CHECK((o.prov[i] == (in ? 3 : 0) && o.ctx12[i] == in && o.ctx12_dom[i] == in));
        CHECK((o.ctx12_cls[i] == (in ? "CTX" : "") &&
               o.prov_band[i] == (c.band_lo <= i && i < c.band_hi)));
      }
    }
  }
}

//
// COMMIT 5 (design note 7.4, 13.1 (ii), 13.2, 15.3; ruling P3-R12): the offset rule's hand
// cases against the pinned file's answers (the lane's tool bin/c5/offset_answers.py: guard
// X 40 um), in both forms of the candidate rows.
//

namespace
{

// A straight chain of length T with one vertex sub-cluster of turning theta at s = 50.
identv2::ChainReading WithVertex(double T, double theta)
{
  auto rd = Straight(T);
  identv2::SubCluster sb;
  sb.a = sb.b = sb.cen = 50.0, sb.kind = 'V', sb.theta = theta;
  identv2::Member cl;
  cl.a = cl.b = 50.0, cl.subs = {sb};
  rd.clusters = {cl};
  return rd;
}

// A layer of the read chain (index 0, no row) and another chain's V90x rows at xy.
identv2::LayerCorners OtherRows(const std::vector<std::array<double, 2>> &xy)
{
  identv2::CornerRows other;
  for (const auto &[x, y] : xy)
  {
    other.x.push_back(x), other.y.push_back(y), other.th.push_back(90.0);
    other.convex.push_back(1.0), other.vertex.push_back(1.0), other.s.push_back(0.0);
    other.ra.push_back(0.0), other.F.push_back(0.0);
  }
  const std::vector<identv2::CornerRows> ctx = {identv2::CornerRows{}, other}, unc(2);
  return identv2::LayerCornersOf(ctx, unc);
}

struct WantOffset
{
  double a, b;
  const char *cls;
  bool band;
  double xe;
};

}  // namespace

TEST_CASE("IdentificationV2 provider offsets are offset_intervals'",
          "[identificationv2][Serial]")
{
  // cases OA (a convex V90 at s = 50 of a 100-um chain; rows at g 4 R: OFFSET, reach 11 R;
  // g 7 R: OFFSET-UNMEASURED, 12 R; g 16 R: refused at g_max; g 2 R by the threshold:
  // banded without and with its class) and OC (the same vertex concave: reaches 16 R)
  const double R = identv2::kRStatementUm;
  const std::vector<std::array<double, 2>> rows = {{50.0, -4 * R},
                                                   {50.0 + 3 * R, -7 * R},
                                                   {50.0, -16 * R},
                                                   {58.6, -2 * R},
                                                   {58.08, -2 * R}};
  const double e11 = 0x1.1b9999999999ap+6, s11 = 0x1.d19999999999ap+4;  // 50 +- 11 R
  const double e12 = 0x1.2333333333333p+6, s12 = 0x1.b333333333334p+4;  // 50 +- 12 R
  const double e16 = 0x1.419999999999ap+6, s16 = 0x1.399999999999ap+4;  // 50 +- 16 R
  const std::vector<WantOffset> oa = {{50, e11, "OFFSET", false, e11},
                                      {s11, 50, "OFFSET", false, s11},
                                      {50, e12, "OFFSET-UNMEASURED", false, e12},
                                      {s12, 50, "OFFSET-UNMEASURED", false, s12},
                                      {50, e12, "", true, e12},
                                      {s12, 50, "", true, s12},
                                      {50, e12, "OFFSET", true, e12},
                                      {s12, 50, "OFFSET", true, s12}};
  const std::vector<WantOffset> oc = {{50, e16, "OFFSET", false, e16},
                                      {s16, 50, "OFFSET", false, s16},
                                      {50, e16, "OFFSET-UNMEASURED", false, e16},
                                      {s16, 50, "OFFSET-UNMEASURED", false, s16}};
  using Counts = std::map<std::string, std::array<long, 3>>;
  const Counts common = {{"prov:117:16", {2, 528, 0}},
                         {"prov:978:28", {1, 1, 0}},
                         {"prov:986:8", {1, 1, 0}},
                         {"prov:991:47", {1, 1, 0}},
                         {"prov:995:22", {1, 1, 0}}};
  auto oa_sites = common, oc_sites = common;
  for (const char *s :
       {"prov:1002:19", "prov:1005:23", "prov:1006:29", "prov:1007:19", "prov:966:7"})
  {
    oa_sites[s] = {4, 4, 0}, oc_sites[s] = {2, 2, 0};
  }
  oa_sites["prov:968:12"] = {3, 3, 0}, oa_sites["prov:998:19"] = {5, 5, 0};
  oc_sites["prov:968:12"] = {1, 1, 0}, oc_sites["prov:998:19"] = {2, 2, 0};
  for (const auto &[theta, n, want, sites] :
       {std::tuple(90.0, std::size_t(5), oa, oa_sites),
        std::tuple(-90.0, std::size_t(2), oc, oc_sites)})
  {
    const auto layer = OtherRows({rows.begin(), rows.begin() + n});
    for (const auto prune : {kBox, kGrid})  // every row within the candidates' radius
    {
      Sites sink;
      const identv2::Guard guard(40.0, &sink);
      const auto iv =
          identv2::OffsetIntervals(guard, WithVertex(100.0, theta), {&layer, 0, prune});
      CHECK(sink.n == sites);
      REQUIRE(iv.size() == want.size());
      for (std::size_t k = 0; k < iv.size(); k++)
      {
        INFO("theta " << theta << " interval " << k);
        CHECK((iv[k].a == want[k].a && iv[k].b == want[k].b && iv[k].xe == want[k].xe));
        CHECK((iv[k].cls == want[k].cls && iv[k].band == want[k].band));
      }
    }
  }
}

TEST_CASE(
    "IdentificationV2 provider offset candidates follow the table; a far row flips in "
    "the file's form only",
    "[identificationv2][Serial]")
{
  // P3-R12 (a): the pass bound sqrt 2 g_max + foot + 0.25 R and the candidates' radius 1 R
  // beyond it, from the table given; (d) case OD: a row 40 R along a 200-um chain from its
  // vertex at g = g_max + 1e-12 um (on a sample: the file's flip at prov:998:19), refused
  // at prov:1002:19: no output; the product's candidates (25.6 R) do not hold it
  const double R = identv2::kRStatementUm, h = 0.1 * R;
  identv2::OffsetRules op;
  CHECK(identv2::OffsetPassBound(op) == std::sqrt(2.0) * (15.8 * R) + 2.0 * R + 0.25 * R);
  CHECK(identv2::OffsetCandidateRadius(op) == identv2::OffsetPassBound(op) + 1.0 * R);
  const auto layer = OtherRows({{663 * h, -(15.8 * R + 1e-12)}});
  std::map<std::string, std::array<long, 3>> box = {
      {"prov:1002:19", {1, 1, 0}}, {"prov:117:16", {2, 1054, 0}},
      {"prov:978:28", {1, 1, 0}},  {"prov:986:8", {1, 1, 0}},
      {"prov:991:47", {1, 1, 0}},  {"prov:995:22", {1, 1, 0}},
      {"prov:998:19", {1, 1, 1}}};
  auto grid = box;
  grid.erase("prov:998:19"), grid.erase("prov:1002:19");
  auto wider = op;
  auto wide = box;
  wider.g_max_R =
      30.0;  // a longer largest gap: the candidates follow (45.7 R) and the row,
  wide["prov:998:19"] = {1, 1, 0};  // g well inside it, is compared: refused at 1002:19
  CHECK(identv2::OffsetCandidateRadius(wider) > 43.0 * R);
  for (const auto &[rules, prune, want] :
       {std::tuple(op, kBox, box), std::tuple(op, kGrid, grid),
        std::tuple(wider, kGrid, wide)})
  {
    INFO("g_max " << rules.g_max_R << " prune " << (prune == kBox ? "box" : "grid"));
    Sites sink;
    const identv2::Guard guard(40.0, &sink);
    const auto iv =
        identv2::OffsetIntervals(guard, WithVertex(200.0, 90.0), {&layer, 0, prune}, rules);
    CHECK(iv.empty());
    CHECK(sink.n == want);
  }
}

TEST_CASE("IdentificationV2 provider offset gap by the sample index is the full minimum",
          "[identificationv2][Serial]")
{
  // P3-R12 (b): g = np.min(np.hypot(X - row)) over the chain's 0.1-R samples, by the grid
  // of samples within the bound of one sample, bit for bit the minimum over every sample:
  // a row midway between two samples (two at equal distance), beyond either end of an open
  // chain (the minimum at an end), on a sample, far away, by a loop's seam, the bound's
  // sample anywhere (c beyond the chain), and 2,000 rows about a zig-zag chain
  const double R = identv2::kRStatementUm, h = 0.1 * R;
  auto zig = Straight(100.0);
  zig.atoms.P = {0, 0, 20, 15, 40, -5, 60, 30, 80, 0, 100, 10};
  zig.atoms.s = {0.0};
  for (std::size_t k = 1; k < 6; k++)
  {
    const double dx = zig.atoms.P[2 * k] - zig.atoms.P[2 * k - 2],
                 dy = zig.atoms.P[2 * k + 1] - zig.atoms.P[2 * k - 1];
    zig.atoms.s.push_back(zig.atoms.s.back() + std::sqrt(dx * dx + dy * dy));
  }
  zig.atoms.T = zig.atoms.s.back();
  auto loop = Straight(160.0);
  loop.atoms.P = {0, 0, 40, 0, 40, 40, 0, 40}, loop.atoms.s = {0, 40, 80, 120};
  loop.atoms.closed = true;
  const identv2::Guard guard(40.0);
  long pairs = 0, ties = 0;
  const auto check = [&](const identv2::OffsetSamples &s, double x, double y)
  {
    const double all = identv2::OffsetGapAll(s, x, y);
    for (double c : {0.0, 25.0, 50.0, 99.9, 1e9, -5.0})
    {
      const double g = identv2::OffsetGap(s, x, y, c);
      INFO("row " << x << ", " << y << " c " << c);
      CHECK(std::memcmp(&g, &all, sizeof g) == 0);
      pairs++;
    }
    long at = 0;  // the samples at the minimum
    for (std::size_t i = 0; i < s.q.size(); i++)
    {
      at += std::hypot(s.x[i] - x, s.y[i] - y) == all;
    }
    ties += at >= 2;
  };
  const auto straight = identv2::OffsetSamplesOf(guard, Straight(100.0));
  for (const auto &[x, y] : std::vector<std::array<double, 2>>{{0.5 * h, -3.0},
                                                               {105.0, 0.0},
                                                               {-5.0, 2.0},
                                                               {263 * h, -3.0},
                                                               {1000.0, 1000.0},
                                                               {50.0, 0.0}})
  {
    check(straight, x, y);
  }
  const auto square = identv2::OffsetSamplesOf(guard, loop);
  for (const auto &[x, y] : std::vector<std::array<double, 2>>{
           {-1.0, -1.0}, {0.05, -0.3}, {-0.3, 0.05}, {20.0, 20.0}, {41.0, 41.0}})
  {
    check(square, x, y);
  }
  const auto zs = identv2::OffsetSamplesOf(guard, zig);
  std::mt19937_64 rng(20261202);
  std::uniform_real_distribution<double> ux(-20.0, 120.0), uy(-30.0, 50.0);
  for (int k = 0; k < 2000; k++)
  {
    const double x = ux(rng), y = uy(rng);
    check(zs, x, y);
  }
  CHECK(pairs == 6 * (6 + 5 + 2000));
  CHECK(ties >= 1);  // the midway row: two samples at the minimum
}

namespace
{

// The runs (first, end, value) of a per-point field.
template <typename T>
std::vector<std::tuple<std::size_t, std::size_t, T>> Runs(const std::vector<T> &v)
{
  std::vector<std::tuple<std::size_t, std::size_t, T>> out;
  for (std::size_t k = 0, j = 0; k < v.size(); k = j)
  {
    for (j = k; j < v.size() && v[j] == v[k]; j++)
    {
    }
    out.emplace_back(k, j, v[k]);
  }
  return out;
}

}  // namespace

TEST_CASE("IdentificationV2 provider read's offset part is the pinned file's",
          "[identificationv2][Serial]")
{
  // bin/c5/offset_answers.py, case OR: commit 4's case G (the facing model provides on
  // points 98-199) with three offset intervals: OFFSET over 30-40 um (its reach's end 40
  // banded), a banded one of no class over 60-70, OFFSET-UNMEASURED over 5-10 (end 5): the
  // offset points flagged with their class, the facing provision withdrawn there, the bands
  const double R = identv2::kRStatementUm;
  identv2::ProviderMap pm;
  pm.pieces = {identv2::ProviderPiece{0.0, 100.0, 0, -1}};
  pm.offsets = {{30.0, 40.0, "OFFSET", false, 40.0},
                {60.0, 70.0, "", true, 70.0},
                {5.0, 10.0, "OFFSET-UNMEASURED", false, 5.0}};
  identv2::StatementCalls calls;
  calls.read =
      [](const identv2::Guard &, const identv2::ChainReading &, std::span<const double> q)
  {
    identv2::PointReading o;
    o.code.assign(q.size(), 0), o.mask.assign(q.size(), 0);
    return o;
  };
  std::vector<double> q;
  for (int i = 0; i <= 400; i++)
  {
    q.push_back(i * 0.25);
  }
  auto calls2 = calls;
  calls2.read =
      [](const identv2::Guard &, const identv2::ChainReading &, std::span<const double> q)
  {
    identv2::PointReading o;
    o.mask.assign(q.size(), 0);
    std::transform(q.begin(), q.end(), std::back_inserter(o.code),
                   [](double x) { return std::int8_t(x >= 32.0 && x < 34.0); });
    return o;
  };
  identv2::CornerRows own;
  own.x = {50.0}, own.y = {-3.0}, own.th = {90.0}, own.convex = {1.0}, own.vertex = {1.0};
  own.s = {50.0 + 16 * R}, own.ra = {0.0}, own.F = {0.0};
  const auto layer =
      identv2::LayerCornersOf(std::vector{own}, std::vector{identv2::CornerRows{}});
  using U = std::vector<std::tuple<std::size_t, std::size_t, std::uint8_t>>;
  using P = std::vector<std::tuple<std::size_t, std::size_t, std::int8_t>>;
  using C = std::vector<std::tuple<std::size_t, std::size_t, std::string>>;
  for (const auto prune : {kBox, kGrid})
  {
    const identv2::Guard guard(40.0);
    const auto o =
        identv2::ReadProvider(guard, Straight(100.0), pm, q, calls, {&layer, 0, prune});
    CHECK(Runs(o.ctx12) ==
          U{{0, 20, 0}, {20, 41, 1}, {41, 98, 0}, {98, 200, 1}, {200, 401, 0}});
    CHECK(Runs(o.ctx12_cls) == C{{0, 20, ""},
                                 {20, 41, "OFFSET-UNMEASURED"},
                                 {41, 98, ""},
                                 {98, 120, "CTX"},
                                 {120, 161, "OFFSET"},
                                 {161, 200, "CTX"},
                                 {200, 401, ""}});
    CHECK(Runs(o.ctx12_dom) ==
          U{{0, 98, 0}, {98, 120, 1}, {120, 161, 0}, {161, 200, 1}, {200, 401, 0}});
    CHECK(Runs(o.prov) ==
          P{{0, 98, 0}, {98, 120, 3}, {120, 161, 0}, {161, 200, 3}, {200, 401, 0}});
    CHECK(Runs(o.prov_band) == U{{0, 19, 0},
                                 {19, 22, 1},
                                 {22, 96, 0},
                                 {96, 202, 1},
                                 {202, 240, 0},
                                 {240, 281, 1},
                                 {281, 401, 0}});
    CHECK(Runs(o.mesh_dep) == U{{0, 401, 0}});
    // OR2: the statement's code 1 on the points 128-135 (q 32-33.75): not section points,
    // neither offset-flagged nor flagged by the context
    const auto o2 =
        identv2::ReadProvider(guard, Straight(100.0), pm, q, calls2, {&layer, 0, prune});
    CHECK(Runs(o2.ctx12) == U{{0, 20, 0},
                              {20, 41, 1},
                              {41, 98, 0},
                              {98, 128, 1},
                              {128, 136, 0},
                              {136, 200, 1},
                              {200, 401, 0}});
    CHECK(Runs(o2.ctx12_cls) == C{{0, 20, ""},
                                  {20, 41, "OFFSET-UNMEASURED"},
                                  {41, 98, ""},
                                  {98, 120, "CTX"},
                                  {120, 128, "OFFSET"},
                                  {128, 136, ""},
                                  {136, 161, "OFFSET"},
                                  {161, 200, "CTX"},
                                  {200, 401, ""}});
    CHECK(Runs(o2.prov) == Runs(o.prov));
    CHECK(Runs(o2.prov_band) == U{{0, 19, 0},
                                  {19, 22, 1},
                                  {22, 96, 0},
                                  {96, 128, 1},
                                  {128, 136, 0},
                                  {136, 202, 1},
                                  {202, 240, 0},
                                  {240, 281, 1},
                                  {281, 401, 0}});
  }
}

TEST_CASE("IdentificationV2 provider offset sub-clusters and reaches are the pinned file's",
          "[identificationv2][Serial]")
{
  // bin/c5/offset_answers.py, cases OE: OA's row at g 4 R beside a vertex of 15 deg (below
  // 20: none), of 20 - 1e-5 deg with F_theta 1e5 (read inside the raised guard) and with
  // none (skipped), a fillet (read as a vertex); rows of OA's vertex at d = thr - 0.4 R
  // (not banded), at g 6.4 R (measured, below G[-1] + 0.25 R: reach 11 R) and on a sample
  // at g just above 3 R + the guard (_offset_reach's - 1e-9 keeps the row of 3 R: reach 12
  // R)
  const double R = identv2::kRStatementUm, h = 0.1 * R;
  const double e11 = 0x1.1b9999999999ap+6, s11 = 0x1.d19999999999ap+4;  // 50 +- 11 R
  const double e12 = 0x1.2333333333333p+6, s12 = 0x1.b333333333334p+4;  // 50 +- 12 R
  const identv2::Guard probe(40.0);
  const double w = probe.Of(identv2::GuardKind::kLR);
  REQUIRE(w == 0x1.60d79435e50d8p-36);  // the pinned guard's width at X 40 um
  using Counts = std::map<std::string, std::array<long, 3>>;
  const Counts none = {{"prov:117:16", {1, 527, 0}},
                       {"prov:978:28", {1, 1, 0}},
                       {"prov:986:8", {1, 1, 0}},
                       {"prov:991:47", {1, 1, 0}}};
  Counts one = {{"prov:117:16", {2, 528, 0}}};
  for (const char *s : {"prov:1002:19", "prov:1005:23", "prov:1006:29", "prov:1007:19",
                        "prov:966:7", "prov:968:12", "prov:978:28", "prov:986:8",
                        "prov:991:47", "prov:995:22", "prov:998:19"})
  {
    one[s] = {1, 1, 0};
  }
  auto raised = one;
  raised["prov:991:47"] = {1, 1, 1};
  struct Case
  {
    const char *name;
    char kind;
    double theta;
    std::optional<double> F;
    std::array<double, 2> row;
    std::vector<WantOffset> want;
    Counts sites;
  };
  const std::array<double, 2> g4 = {50.0, -4 * R};
  const std::vector<WantOffset> r11 = {{50, e11, "OFFSET", false, e11},
                                       {s11, 50, "OFFSET", false, s11}},
                                r12 = {{50, e12, "OFFSET", false, e12},
                                       {s12, 50, "OFFSET", false, s12}};
  const std::vector<Case> cases = {
      {"OE-15deg", 'V', 15.0, std::nullopt, g4, {}, none},
      {"OE-20-F", 'V', 20.0 - 1e-5, 1e5, g4, r11, raised},
      {"OE-20-None", 'V', 20.0 - 1e-5, std::nullopt, g4, {}, none},
      {"OE-fillet", 'F', 90.0, std::nullopt, g4, r11, one},
      {"OE-thr-0.4", 'V', 90.0, std::nullopt, {57.506, -2 * R}, r12, one},
      {"OE-6.4R", 'V', 90.0, std::nullopt, {50.0, -6.4 * R}, r11, one},
      {"OE-3R+w", 'V', 90.0, std::nullopt, {263 * h, -((3.0 + w + 0.5e-9) * R)}, r12, one}};
  for (const auto &c : cases)
  {
    auto rd = WithVertex(100.0, c.theta);
    auto &sb = rd.clusters[0].subs[0];
    sb.kind = c.kind, sb.F_theta = c.F, sb.L = c.kind == 'F' ? 1.0 : 0.0;
    const auto layer = OtherRows({c.row});
    for (const auto prune : {kBox, kGrid})
    {
      INFO(c.name << (prune == kBox ? " box" : " grid"));
      Sites sink;
      const identv2::Guard guard(40.0, &sink);
      const auto iv = identv2::OffsetIntervals(guard, rd, {&layer, 0, prune});
      CHECK(sink.n == c.sites);
      REQUIRE(iv.size() == c.want.size());
      for (std::size_t k = 0; k < iv.size(); k++)
      {
        CHECK(
            (iv[k].a == c.want[k].a && iv[k].b == c.want[k].b && iv[k].xe == c.want[k].xe));
        CHECK((iv[k].cls == c.want[k].cls && iv[k].band == c.want[k].band));
      }
    }
  }
}
