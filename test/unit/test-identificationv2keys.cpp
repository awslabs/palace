// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// Identification v2, package P6, lane P6a, commit a1: THE PRODUCT'S FRAME FUNCTION AND THE
// K RECORD (design note 7.5, 7.6 (a), (f); tests L14 as ruled; rulings ME-R41 (3), P6-R54,
// P6-R74, P6-R76 Q5, P6-R78: rule F1 made exact, FRAME-F1X). THE SHARED FRAME FIXTURE
// test/data/identificationv2/frame/cases.json (written by
// test/identificationv2/frame/make_frame.py with the library builder's own code and read by
// devcut's Python test alike): the candidate, its ties, the axis, M, the box and its
// corners BIT FOR BIT; CR-SUM against math.fsum; the eight plane images give one box.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include "models/identificationv2keys.hpp"
#include "models/identificationv2p3btypes.hpp"
#include "models/identificationv2stationlist.hpp"
#include "utils/npyarray.hpp"

using namespace palace::identv2;
namespace fs = std::filesystem;

namespace
{

nlohmann::json ReadFrameFixture()
{
  std::ifstream in(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "frame" /
                   "cases.json");
  REQUIRE(in.good());
  return nlohmann::json::parse(in);
}

std::vector<std::vector<std::array<double, 2>>> Polylines(const nlohmann::json &S)
{
  std::vector<std::vector<std::array<double, 2>>> out;
  for (const auto &s : S)
  {
    auto &poly = out.emplace_back();
    for (const auto &n : s)
    {
      poly.push_back({n[0].get<double>(), n[1].get<double>()});
    }
  }
  return out;
}

bool Bits(double a, double b)
{
  return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

// One fixture case's inputs: the pieces (x0, y0, x1, y1 each), labels, O, chord, R, S.
struct FrameCase
{
  std::vector<double> ab;
  std::vector<std::uint8_t> lab;
  std::array<double, 2> O;
  std::array<double, 4> chord;
  double R;
  std::vector<std::vector<std::array<double, 2>>> S;
};

FrameCase CaseOf(const nlohmann::json &c)
{
  FrameCase f{{},
              c.at("lab").get<std::vector<std::uint8_t>>(),
              c.at("O").get<std::array<double, 2>>(),
              c.at("chord").get<std::array<double, 4>>(),
              c.at("R_um").get<double>(),
              Polylines(c.at("S"))};
  for (const auto &p : c.at("ab"))
  {
    for (const auto &x : p)
    {
      f.ab.push_back(x.get<double>());
    }
  }
  return f;
}

// The plane image g = (quarter turn)^k o (mirror x -> -x)^s of a point, and its inverse.
std::array<double, 2> Image(int k, bool s, std::array<double, 2> p)
{
  p[0] = s ? -p[0] : p[0];
  for (int i = 0; i < k; i++)
  {
    p = {-p[1], p[0]};
  }
  return p;
}
std::array<double, 2> Back(int k, bool s, std::array<double, 2> p)
{
  for (int i = 0; i < k; i++)
  {
    p = {p[1], -p[0]};
  }
  p[0] = s ? -p[0] : p[0];
  return p;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 keys THE FRAME FIXTURE: FrameF1 and the K record's box BIT FOR BIT "
    "with the builder's twin (L14, 7.6 (f), P6-R76 Q5, P6-R78)",
    "[identificationv2][Serial]")
{
  const nlohmann::json fixture = ReadFrameFixture();
  REQUIRE(fixture.at("schema") == "p6a-frame-fixture-2");
  REQUIRE(fixture.at("cases").size() == 19);
  for (const auto &c : fixture.at("cases"))
  {
    INFO(c.at("name").get<std::string>());
    const FrameCase in = CaseOf(c);
    const auto &e = c.at("expected");
    // THE INPUT DOMAIN (FRAME-F1X 1; the frame review's m5): refused alike by both twins.
    if (e.contains("refused"))
    {
      CHECK(e.at("refused") == "FRAME-DOMAIN");
      if (e.at("at") == "frame")
      {
        CHECK_THROWS_AS(FrameF1(in.ab, in.lab, in.O, in.chord, in.R), std::domain_error);
      }
      else
      {
        const FrameChoice f = FrameF1(in.ab, in.lab, in.O, in.chord, in.R);
        CHECK_THROWS_AS(KRecordOf(in.S, in.O, f.M, in.R), std::domain_error);
      }
      continue;
    }
    const FrameChoice f = FrameF1(in.ab, in.lab, in.O, in.chord, in.R);
    CHECK(f.candidate == e.at("candidate").get<int>());
    CHECK(f.ties == e.at("ties").get<int>());
    CHECK(f.axes == e.at("axes").get<int>());
    CHECK(f.layout_axis == (e.at("axis") == "layout"));
    if (f.layout_axis)
    {
      const auto axis = e.at("axis_e1").get<std::array<double, 2>>();
      CHECK((Bits(f.axis[0], axis[0]) && Bits(f.axis[1], axis[1])));
    }
    const auto M = e.at("M").get<std::array<double, 4>>();
    const KRecord k = KRecordOf(in.S, in.O, f.M, in.R);
    const auto box = e.at("box").get<std::array<double, 4>>();
    const auto corners = e.at("corners").get<std::array<double, 8>>();
    for (int i = 0; i < 4; i++)
    {
      CHECK(Bits(f.M[i], M[i]));
      CHECK(Bits(k.box[i], box[i]));
    }
    for (int i = 0; i < 8; i++)
    {
      CHECK(Bits(k.corners[i], corners[i]));
    }
    CHECK(Bits(k.w_um, e.at("w").get<double>()));
    CHECK(k.frame_O == in.O);
    CHECK(k.frame_M == f.M);
  }
  // CR-SUM against math.fsum's correctly rounded sums, bit for bit.
  for (const auto &s : fixture.at("sums"))
  {
    CHECK(
        Bits(CrSum(s.at("terms").get<std::vector<double>>()), s.at("crsum").get<double>()));
  }
}

TEST_CASE(
    "IdentificationV2 keys THE FRAME UNDER THE 8 PLANE IMAGES: the same box, to the bit "
    "(FRAME-F1X 7, P6-R78 (2))",
    "[identificationv2][Serial]")
{
  // Each image maps the pieces, O, the chord's rows and S exactly; a mirror reverses every
  // piece and polyline (the metal stays on the left). The box's corners mapped back: one
  // set (the bins are mirror-exact: the frame review's m4; a case refused by the input
  // domain has no box).
  for (const auto &c : ReadFrameFixture().at("cases"))
  {
    INFO(c.at("name").get<std::string>());
    if (c.at("expected").contains("refused"))
    {
      continue;
    }
    const FrameCase in = CaseOf(c);
    std::vector<std::array<double, 2>> ref;
    for (int s = 0; s < 2; s++)
    {
      for (int k = 0; k < 4; k++)
      {
        FrameCase g = in;
        for (std::size_t p = 0; 4 * p < in.ab.size(); p++)
        {
          auto a = Image(k, s, {in.ab[4 * p], in.ab[4 * p + 1]}),
               b = Image(k, s, {in.ab[4 * p + 2], in.ab[4 * p + 3]});
          if (s)
          {
            std::swap(a, b);
          }
          g.ab[4 * p] = a[0], g.ab[4 * p + 1] = a[1], g.ab[4 * p + 2] = b[0],
                   g.ab[4 * p + 3] = b[1];
        }
        g.O = Image(k, s, in.O);
        const auto r0 = Image(k, s, {in.chord[0], in.chord[1]}),
                   r1 = Image(k, s, {in.chord[2], in.chord[3]});
        g.chord = {r0[0], r0[1], r1[0], r1[1]};
        for (auto &poly : g.S)
        {
          for (auto &q : poly)
          {
            q = Image(k, s, q);
          }
          if (s)
          {
            std::reverse(poly.begin(), poly.end());
          }
        }
        const KRecord kr =
            KRecordOf(g.S, g.O, FrameF1(g.ab, g.lab, g.O, g.chord, g.R).M, g.R);
        std::vector<std::array<double, 2>> back;
        for (int j = 0; j < 4; j++)
        {
          back.push_back(Back(k, s, {kr.corners[2 * j], kr.corners[2 * j + 1]}));
        }
        std::sort(back.begin(), back.end());
        ref = ref.empty() ? back : ref;
        for (int j = 0; j < 4; j++)
        {
          CHECK((Bits(back[j][0], ref[j][0]) && Bits(back[j][1], ref[j][1])));
        }
      }
    }
  }
}

TEST_CASE("IdentificationV2 keys THE K RECORD: one mode count, the file's cause code, the "
          "box's corners in S0's order (L14, ME-R41 (3))",
          "[identificationv2][Serial]")
{
  // A claim of one segment along e1 of a frame turned by a quarter: the box about it, the
  // corners O + x e1 + y e2 in the order (x0, y0), (x0, y1), (x1, y0), (x1, y1).
  const std::array<double, 2> O = {10.0, -4.0};
  const std::array<double, 4> M = {0.0, 1.0, -1.0, 0.0};
  const KRecord k = KRecordOf({{{10.0, -4.0}, {10.0, 1.0}}, {{10.0, 1.0}}}, O, M, 2.0);
  CHECK(k.K == kOneModeCount);
  CHECK(k.K == 160);
  CHECK(k.cause == KCause::kUndecided);
  CHECK(FileKCause(k.cause) == 4);
  CHECK(FileKCause(KCause::kNone) == 0);
  const double g0 = 3.0 * 2.0 + 2.68,
               g = g0 + 1.9;  // the box's growth, in the code's order
  CHECK(k.box[0] == (0.0 - g0) - 1.9);
  CHECK(k.box[1] == (5.0 + g0) + 1.9);
  CHECK(k.box[2] == (0.0 - g0) - 1.9);
  CHECK(k.box[3] == (0.0 + g0) + 1.9);
  const double want[8] = {10.0 + g, -4.0 - g, 10.0 - g, -4.0 - g,
                          10.0 + g, 1.0 + g,  10.0 - g, 1.0 + g};
  for (int i = 0; i < 8; i++)
  {
    CHECK(std::abs(k.corners[i] - want[i]) <= 1e-12);
  }
  // A claim with no segment longer than 1e-9 um has no box: refused by name.
  CHECK_THROWS_AS(KRecordOf({{{1.0, 1.0}, {1.0, 1.0}}}, O, M, 2.0), std::invalid_argument);
}

// Commit a1 (3): THE PROBLEMS (note 3.3, 3.4; tests L13, L7 (a1 part), L15 (planted part);
// rulings P6-R13, P6-R76 Q3, P6-R81). THE PLANTED CUTS of
// test/data/identificationv2/problems (test/identificationv2/problems/record_problems.py:
// base 13's problem.Problem on P5's 30 split layouts and one planted layout): the pieces,
// labels and conductors exactly, maxdepth and dz to 1e-12 R, the readings AS A SET (M
// within 1e-12, O within 1e-12 um; an isotropic window's first axis is the library
// routine's, so there only the frames of its segments' directions are compared), their
// pieces and S to 1e-12 R, every probe's edge distance to 1e-12 R and its occupancy and
// conductor exactly off the edges (distance > 1e-9 R).
namespace
{
namespace npy = palace::npy;
using NpzArrays = std::map<std::string, npy::NpyArray>;

std::vector<double> F64(const NpzArrays &a, const char *k)
{
  return npy::Float64Values(a.at(k));
}
std::vector<std::int32_t> I32(const NpzArrays &a, const char *k)
{
  return npy::Int32Values(a.at(k));
}
std::vector<std::uint8_t> U8(const NpzArrays &a, const char *k)
{
  return npy::UInt8Values(a.at(k));
}

// The kept chains of a layout in P5's recorded form (the split fixtures' ch_* arrays).
struct RecordedChains
{
  std::vector<split::SplitChain> chains;
  std::vector<std::int32_t> cond_of_subedge;
  std::vector<double> layer_z;
};
RecordedChains ReadChains(const NpzArrays &a)
{
  RecordedChains r;
  const auto xo = I32(a, "ch_x_off"), qo = I32(a, "ch_q_off"), lay = I32(a, "ch_layer"),
             so = I32(a, "ch_seg_off"), se = I32(a, "ch_seg_subedge");
  const auto x = F64(a, "ch_x"), q = F64(a, "ch_q"), nm = F64(a, "ch_nmetal0");
  const auto loop = U8(a, "ch_loop");
  for (std::size_t c = 0; c + 1 < xo.size(); c++)
  {
    split::SplitChain ch;
    ch.loop = loop[c] != 0;
    for (auto k = xo[c]; k < xo[c + 1]; k++)
    {
      ch.x.push_back({x[3 * k], x[3 * k + 1], x[3 * k + 2]});
    }
    ch.q.assign(q.begin() + qo[c], q.begin() + qo[c + 1]);
    ch.layer = lay[c];
    ch.n_metal0 = {nm[3 * c], nm[3 * c + 1], nm[3 * c + 2]};
    ch.seg_subedge.assign(se.begin() + so[c], se.begin() + so[c + 1]);
    r.chains.push_back(std::move(ch));
  }
  r.cond_of_subedge = I32(a, "dc_subedge");
  r.layer_z = F64(a, "layer_z");
  return r;
}

// Every layer's sheet, by its index.
std::vector<PlanSheet> SheetsOf(const RecordedChains &r)
{
  std::vector<PlanSheet> out;
  for (std::size_t l = 0; l < r.layer_z.size(); l++)
  {
    out.push_back(
        SheetOf(r.chains, r.cond_of_subedge, static_cast<std::int32_t>(l), r.layer_z[l]));
  }
  return out;
}
const PlanSheet *SheetAt(const std::vector<PlanSheet> &sheets, double z)
{
  for (const PlanSheet &s : sheets)
  {
    if (s.z == z)
    {
      return &s;
    }
  }
  return nullptr;
}
}  // namespace

namespace
{
// The planted problems of one fixture (record_problems.py's Rows): the CutProblem's fields
// and the reference's outputs, flat with CSR offsets.
struct PlantedProblems
{
  std::vector<std::uint8_t> family, kind, cause, lab;
  std::vector<std::int32_t> S_off, S_node_off, cut_off, cond, own_off, own, keep, keep_off,
      read_off, occ, oc;
  std::vector<double> z0, zf, dz, O, S_xy, a, b, maxdepth, r_O, r_M, r_a, r_b, r_s, r_dn;
  explicit PlantedProblems(const NpzArrays &z)
    : family(U8(z, "pb_family")), kind(U8(z, "pb_kind")), cause(U8(z, "pb_cause")),
      lab(U8(z, "pb_cut_lab")), S_off(I32(z, "pb_S_off")),
      S_node_off(I32(z, "pb_S_node_off")), cut_off(I32(z, "pb_cut_off")),
      cond(I32(z, "pb_cut_cond")), own_off(I32(z, "pb_own_off")), own(I32(z, "pb_own")),
      keep(I32(z, "pb_keep")), keep_off(I32(z, "pb_keep_off")),
      read_off(I32(z, "pb_read_off")), occ(I32(z, "pb_r_occ")), oc(I32(z, "pb_r_oc")),
      z0(F64(z, "pb_z0")), zf(F64(z, "pb_zf")), dz(F64(z, "pb_dz")), O(F64(z, "pb_O")),
      S_xy(F64(z, "pb_S_xy")), a(F64(z, "pb_cut_a")), b(F64(z, "pb_cut_b")),
      maxdepth(F64(z, "pb_maxdepth")), r_O(F64(z, "pb_r_O")), r_M(F64(z, "pb_r_M")),
      r_a(F64(z, "pb_r_a")), r_b(F64(z, "pb_r_b")), r_s(F64(z, "pb_r_s")),
      r_dn(F64(z, "pb_r_dn"))
  {
  }
  std::size_t size() const { return family.size(); }
  // Problem p as P5 hands it (identification units = um here: to_um 1).
  split::CutProblem Cut(std::size_t p, double R) const
  {
    split::CutProblem cp;
    cp.family = family[p];
    for (auto j = S_off[p]; j < S_off[p + 1]; j++)
    {
      auto &poly = cp.S.emplace_back();
      for (auto n = S_node_off[j]; n < S_node_off[j + 1]; n++)
      {
        poly.push_back({S_xy[2 * n], S_xy[2 * n + 1]});
      }
    }
    cp.z0 = z0[p];
    cp.zf = zf[p];
    cp.dz_R = std::isnan(zf[p]) ? 0.0 : std::abs(zf[p] - z0[p]) / R;
    for (auto k = cut_off[p]; k < cut_off[p + 1]; k++)
    {
      cp.A.push_back({a[2 * k], a[2 * k + 1]});
      cp.B.push_back({b[2 * k], b[2 * k + 1]});
      cp.lab.push_back(static_cast<std::int8_t>(lab[k]));
      cp.cond.push_back(cond[k]);
    }
    cp.own.assign(own.begin() + own_off[p], own.begin() + own_off[p + 1]);
    cp.refused_own_count = cp.own.size() > 2;
    cp.to_um = 1.0;
    return cp;
  }
  // The reference's reading i (of the fixture's flat list) matches reading r of ours: the
  // frame within 1e-12 and O within 1e-12 um.
  bool Same(std::size_t i, const Reading3D &r) const
  {
    bool same = std::abs(r.O[0] - r_O[2 * i]) <= 1e-12 &&
                std::abs(r.O[1] - r_O[2 * i + 1]) <= 1e-12;
    for (int k = 0; k < 4; k++)
    {
      same = same && std::abs(r.M[k] - r_M[4 * i + k]) <= 1e-12;
    }
    return same;
  }
};
}  // namespace

TEST_CASE("IdentificationV2 keys THE PROBLEMS: base 13's Problem on planted cuts (L13)",
          "[identificationv2][Serial]")
{
  const fs::path dir = fs::path(PALACE_TEST_DATA_DIR) / "identificationv2";
  std::vector<fs::path> files;
  for (const auto &e : fs::directory_iterator(dir / "problems"))
  {
    if (e.path().extension() == ".npz")
    {
      files.push_back(e.path());
    }
  }
  std::sort(files.begin(), files.end());
  REQUIRE(files.size() == 31);
  std::size_t windows = 0, corners = 0, readings = 0, isotropic = 0, probes = 0, edge = 0,
              origin = 0;
  for (const fs::path &file : files)
  {
    const std::string name = file.filename().string();
    INFO(name);
    const NpzArrays z = npy::ReadNpz(file);
    const bool planted = name == "problems-planted.npz";
    const RecordedChains rc = ReadChains(
        planted ? z : npy::ReadNpz(dir / "split" / ("layout-" + name.substr(9))));
    const double R = F64(z, "meta")[0];
    const std::vector<PlanSheet> sheets = SheetsOf(rc);
    // The sheets: the reference's segments, conductors and metal sides bit for bit.
    const auto sz = F64(z, "sh_z"), sa = F64(z, "sh_a"), sb = F64(z, "sh_b");
    const auto so = I32(z, "sh_off"), sc = I32(z, "sh_c"), ss = I32(z, "sh_side");
    for (std::size_t s = 0; s < sz.size(); s++)
    {
      const PlanSheet *sh = SheetAt(sheets, sz[s]);
      REQUIRE(sh != nullptr);
      REQUIRE(sh->seg.size() == static_cast<std::size_t>(so[s + 1] - so[s]));
      for (std::size_t k = 0; k < sh->seg.size(); k++)
      {
        const std::size_t g = so[s] + k;
        CHECK(sh->seg[k] ==
              std::array<double, 4>{sa[2 * g], sa[2 * g + 1], sb[2 * g], sb[2 * g + 1]});
        CHECK(sh->cond[k] == sc[g]);
        CHECK(sh->side[k] == ss[g]);
      }
    }
    const PlantedProblems pp(z);
    std::size_t ab = 0, sn = 0;
    for (std::size_t p = 0; p < pp.size(); p++)
    {
      const split::CutProblem cp = pp.Cut(p, R);
      ProblemInputs in;
      in.kind = pp.kind[p];
      in.corner_O = {pp.O[2 * p], pp.O[2 * p + 1]};
      in.own = SheetAt(sheets, cp.z0);
      in.facing = std::isnan(cp.zf) ? nullptr : SheetAt(sheets, cp.zf);
      in.R = in.R_um = R;  // to_um 1: the literal in um
      Problem3D got;
      const ProblemCause cause = ProblemOf(cp, in, got);
      REQUIRE(cause ==
              (pp.cause[p] == 0 ? ProblemCause::kFormed : ProblemCause::kOwnCount));
      const std::size_t nk = pp.keep_off[p + 1] - pp.keep_off[p];
      const std::size_t ns = pp.S_node_off[pp.S_off[p + 1]] - pp.S_node_off[pp.S_off[p]];
      const std::size_t r0 = pp.read_off[p], r1 = pp.read_off[p + 1];
      if (cause != ProblemCause::kFormed)
      {
        continue;
      }
      (cp.family == split::kFamilyWindow ? windows : corners)++;
      readings += r1 - r0;
      REQUIRE(got.lab.size() == nk);
      for (std::size_t k = 0; k < nk; k++)
      {
        const std::size_t c = pp.cut_off[p] + pp.keep[pp.keep_off[p] + k];
        CHECK(got.lab[k] == pp.lab[c]);
        CHECK(got.cond[k] == pp.cond[c]);
        CHECK(std::abs(got.maxdepth[k] - pp.maxdepth[pp.keep_off[p] + k]) <= 1e-12);
      }
      CHECK(((std::isnan(got.dz) && std::isnan(pp.dz[p])) ||
             std::abs(got.dz - pp.dz[p]) <= 1e-12));
      CHECK(got.kind == pp.kind[p]);
      CHECK(got.own == cp.own);
      CHECK(got.ground.empty());
      CHECK((got.k.K == kOneModeCount && got.k.cause == KCause::kUndecided));
      // An isotropic window: the first axis (its four frames) is the library routine's.
      const bool iso = cp.family == split::kFamilyWindow && r1 - r0 > 4;
      isotropic += iso;
      const std::size_t skip = iso ? 4 : 0;
      if (!iso)
      {
        CHECK(got.readings.size() == r1 - r0);
      }
      for (std::size_t i = r0 + skip; i < r1; i++)
      {
        std::size_t j = skip;
        while (j < got.readings.size() && !pp.Same(i, got.readings[j]))
        {
          j++;
        }
        REQUIRE(j < got.readings.size());
        const Reading3D &r = got.readings[j];
        REQUIRE(r.a.size() == 2 * nk);
        for (std::size_t k = 0; k < 2 * nk; k++)
        {
          CHECK(std::abs(r.a[k] - pp.r_a[2 * ab + 2 * (i - r0) * nk + k]) <= 1e-12);
          CHECK(std::abs(r.b[k] - pp.r_b[2 * ab + 2 * (i - r0) * nk + k]) <= 1e-12);
        }
        REQUIRE(r.s.size() == 2 * ns);
        for (std::size_t k = 0; k < 2 * ns; k++)
        {
          CHECK(std::abs(r.s[k] - pp.r_s[2 * sn + 2 * (i - r0) * ns + k]) <= 1e-12);
        }
        for (int k = 0; k < 2 * kProbeCount; k++)
        {
          const double want = pp.r_dn[2 * kProbeCount * i + k];
          CHECK(((std::isinf(want) && std::isinf(r.dn[k])) ||
                 std::abs(r.dn[k] - want) <= 1e-12));
          probes++;
          if (!(want > 1e-9 && r.dn[k] > 1e-9))
          {
            (k == 2 * (kProbeCount - 1) ? origin : edge)++;  // the origin on S: on its edge
            continue;
          }
          CHECK(r.occ[k] == pp.occ[2 * kProbeCount * i + k]);
          CHECK(r.oc[k] == pp.oc[2 * kProbeCount * i + k]);
        }
      }
      ab += (r1 - r0) * nk;
      sn += (r1 - r0) * ns;
    }
  }
  CHECK(windows == 931);
  CHECK(corners == 153);
  CHECK(readings == 4034);
  CHECK(isotropic == 1);
  CHECK(probes == 50 * (readings - 4));  // the isotropic window's first axis not compared
  INFO("probes compared " << probes << ", on an edge (not decided): the origin " << origin
                          << ", the others " << edge);
  CHECK(edge < probes / 1000);
}

TEST_CASE(
    "IdentificationV2 keys THE PROBLEMS: cuts without a problem, by cause (L15 planted)",
    "[identificationv2][Serial]")
{
  const NpzArrays z = npy::ReadNpz(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                                   "problems" / "problems-planted.npz");
  const RecordedChains rc = ReadChains(z);
  const std::vector<PlanSheet> sheets = SheetsOf(rc);
  const PlantedProblems pp(z);
  const double R = 1.9;
  ProblemInputs in;
  in.own = SheetAt(sheets, 0.0);
  in.facing = SheetAt(sheets, 5.0);
  in.R = in.R_um = R;  // to_um 1: the literal in um
  Problem3D out;
  REQUIRE(ProblemOf(pp.Cut(0, R), in, out) == ProblemCause::kFormed);
  // Three or more own conductors (P5's refusal): OWN-COUNT, no problem.
  split::CutProblem own3 = pp.Cut(0, R);
  own3.refused_own_count = true;
  CHECK(ProblemOf(own3, in, out) == ProblemCause::kOwnCount);
  CHECK(out.readings.empty());
  // A loop model's corner: LOOP-KIND (ruling P6-R81, case 0).
  const split::CutProblem corner = pp.Cut(6, R);
  REQUIRE(corner.family == split::kFamilyCorner);
  ProblemInputs loop = in;
  loop.loop_model = true;
  CHECK(ProblemOf(corner, loop, out) == ProblemCause::kLoopKind);
  // A corner whose S returns to its start (no chord), an S of segments of 1e-9 R or less.
  split::CutProblem closed = corner;
  closed.S[0].push_back(closed.S[0].front());
  CHECK(ProblemOf(closed, in, out) == ProblemCause::kDegenerateS);
  split::CutProblem tiny = pp.Cut(0, R);
  tiny.S = {{{1.0, 1.0}, {1.0 + 0.5e-9 * R, 1.0}}};
  CHECK(ProblemOf(tiny, in, out) == ProblemCause::kDegenerateS);
  // A missing sheet is an input error.
  ProblemInputs none = in;
  none.facing = nullptr;
  CHECK_THROWS_AS(ProblemOf(pp.Cut(0, R), none, out), std::invalid_argument);
  // A corner's O: its chain at (ga + gb) / 2 (the reference's member row xy).
  split::CornerMember m;
  m.chain = 0;
  m.ga = 23.0;
  m.gb = 25.0;
  CHECK(CornerOrigin(rc.chains[0], m) == std::array<double, 2>{24.0, 0.0});
}

TEST_CASE("IdentificationV2 keys THE PROBLEMS: conductor names and the chains' order (L7)",
          "[identificationv2][Serial]")
{
  // The planted layout's problems with the conductors renamed (0 7, 1 5, 2 9, 3 4) and the
  // chains in reverse order: the same problems to the bit, the names mapped.
  const NpzArrays z = npy::ReadNpz(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                                   "problems" / "problems-planted.npz");
  const RecordedChains rc = ReadChains(z);
  const std::array<std::int32_t, 4> name = {7, 5, 9, 4};
  RecordedChains rn = rc;
  std::reverse(rn.chains.begin(), rn.chains.end());
  for (auto &c : rn.cond_of_subedge)
  {
    c = c < 0 ? c : name[c];
  }
  const std::vector<PlanSheet> sa = SheetsOf(rc), sb = SheetsOf(rn);
  const PlantedProblems pp(z);
  for (std::size_t p = 0; p < pp.size(); p++)
  {
    INFO("problem " << p);
    const split::CutProblem ca = pp.Cut(p, 1.9);
    split::CutProblem cb = ca;
    for (auto &c : cb.cond)
    {
      c = c < 0 ? c : name[c];
    }
    for (auto &c : cb.own)
    {
      c = name[c];
    }
    std::sort(cb.own.begin(), cb.own.end());
    ProblemInputs ia, ib;
    ia.kind = ib.kind = pp.kind[p];
    ia.corner_O = ib.corner_O = {pp.O[2 * p], pp.O[2 * p + 1]};
    ia.R = ib.R = ia.R_um = ib.R_um = 1.9;
    ia.own = SheetAt(sa, ca.z0);
    ib.own = SheetAt(sb, ca.z0);
    ia.facing = SheetAt(sa, ca.zf);
    ib.facing = SheetAt(sb, ca.zf);
    Problem3D a, b;
    REQUIRE(ProblemOf(ca, ia, a) == ProblemCause::kFormed);
    REQUIRE(ProblemOf(cb, ib, b) == ProblemCause::kFormed);
    CHECK(a.lab == b.lab);
    CHECK(a.maxdepth == b.maxdepth);
    REQUIRE(a.readings.size() == b.readings.size());
    for (std::size_t i = 0; i < a.readings.size(); i++)
    {
      const Reading3D &x = a.readings[i], &y = b.readings[i];
      CHECK((x.M == y.M && x.O == y.O && x.a == y.a && x.b == y.b && x.s == y.s));
      CHECK((x.occ == y.occ && x.dn == y.dn));
      for (int k = 0; k < 2 * kProbeCount; k++)
      {
        CHECK(y.oc[k] == (x.oc[k] < 0 ? x.oc[k] : name[x.oc[k]]));
      }
    }
    CHECK((a.k.box == b.k.box && a.k.frame_M == b.k.frame_M));
  }
}

TEST_CASE("IdentificationV2 keys THE SHEET SIDE ON A CRACK: two copies of one volume each, "
          "opposite normals, are one face of two volumes (P6-R104)",
          "[identificationv2][Serial]")
{
  const std::vector<std::array<double, 3>> eps = {{1.0, 1.0, 1.0}, {11.45, 11.45, 11.45}};
  const auto perm = [&eps](int m) { return eps.at(m); };
  bool joined = false;
  // The substrate (1) below, vacuum (0) above: the lower copy's outward normal points up.
  const SheetFace lower{1, 1, -1}, upper{-1, 0, -1};
  for (const auto &copies :
       {std::vector<SheetFace>{lower, upper}, std::vector<SheetFace>{upper, lower}})
  {
    const auto f = JoinCrackCopies(copies, joined);
    REQUIRE((joined && f.size() == 1));
    CHECK((f[0].nz == 1 && f[0].m0 == 1 && f[0].m1 == 0));
    // The crack reads as its uncracked twin (the substrate below).
    CHECK(SheetSideOf(f, perm).side ==
          SheetSideOf(std::vector<SheetFace>{{1, 1, 0}}, perm).side);
    CHECK(SheetSideOf(f, perm).side == -1);
  }
  // Three copies; two of one normal's sign; a copy of two volumes: kept as they are.
  for (const auto &copies :
       {std::vector<SheetFace>{lower, upper, upper}, std::vector<SheetFace>{lower, lower},
        std::vector<SheetFace>{lower, SheetFace{-1, 0, 1}}})
  {
    CHECK(JoinCrackCopies(copies, joined).size() == copies.size());
    CHECK_FALSE(joined);
  }
  CHECK(SheetSideOf(JoinCrackCopies(std::vector<SheetFace>{lower, lower}, joined), perm)
            .one_volume == 2);
  // One material on both sides of the crack: joined, no side (SHEET-SIDE).
  const auto same =
      JoinCrackCopies(std::vector<SheetFace>{{1, 1, -1}, {-1, 1, -1}}, joined);
  CHECK((joined && SheetSideOf(same, perm).side == 0 && SheetSideOf(same, perm).none == 1));
}

TEST_CASE("IdentificationV2 keys THE SHEET SIDE: a local fact of the owner's cut (P6-R82)",
          "[identificationv2][Serial]")
{
  // Vacuum, an isotropic substrate, an anisotropic one, and one crossing the isotropic one.
  const std::vector<std::array<double, 3>> eps = {
      {1.0, 1.0, 1.0}, {11.45, 11.45, 11.45}, {9.3, 11.5, 9.3}, {12.0, 1.0, 1.0}};
  const auto perm = [&eps](int m) { return eps.at(m); };
  const auto side = [&perm](std::vector<SheetFace> f) { return SheetSideOf(f, perm); };
  // The normal up: element[0] below. The substrate below; the same face wound the other
  // way; a top chip's sheet (its substrate above).
  const SheetFace below{1, 1, 0}, wound{-1, 0, 1}, top{1, 0, 2}, one{1, 1, -1};
  CHECK(side({below}).side == -1);
  CHECK(side({wound}).side == -1);
  CHECK(side({top}).side == 1);
  // Faces that agree, a one-volume face skipped and counted.
  const SheetSideRead agree = side({below, wound, one});
  CHECK(
      (agree.side == -1 && agree.below == 2 && agree.above == 0 && agree.one_volume == 1));
  // Faces that disagree inside the cut: SHEET-SIDE, counted by their words.
  const SheetSideRead differ = side({below, top});
  CHECK((differ.side == 0 && differ.below == 1 && differ.above == 1));
  // Equal or crossing permittivities say none; no face of two volumes: SHEET-SIDE.
  CHECK((side({below, {1, 1, 1}}).side == 0 && side({below, {1, 1, 1}}).none == 1));
  CHECK((side({{1, 1, 3}}).side == 0 && side({{1, 1, 3}}).none == 1));
  CHECK((side({one}).side == 0 && side({one}).one_volume == 1));
  CHECK(side({}).side == 0);
  // THE ONE RULE: on every ordered pair of different materials the face's word is the
  // device stage's LowerSide's (below e0, above e1).
  for (int a = 0; a < 4; a++)
  {
    for (int b = 0; b < 4; b++)
    {
      std::array<double, 3> e0 = eps[a], e1 = eps[b];
      std::sort(e0.begin(), e0.end());
      std::sort(e1.begin(), e1.end());
      const int want = a == b ? 0 : -LowerSide(e0, e1);
      CHECK(side({{1, a, b}}).side == want);
    }
  }
}

TEST_CASE("IdentificationV2 keys THE OWNERS WITHOUT A PROBLEM, by their first cause (L15)",
          "[identificationv2][Serial]")
{
  // A planted owner of each outcome on the planted layout's first window and first corner:
  // STATION-CHECK (with and without OPEN-FACE) before every other cause, OWN-COUNT (before
  // LOOP-KIND), LOOP-KIND, S-DEGENERATE, DOMAIN (before SHEET-SIDE), SHEET-SIDE (faces
  // disagreeing inside the cut), and formed.
  const NpzArrays z = npy::ReadNpz(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                                   "problems" / "problems-planted.npz");
  const RecordedChains rc = ReadChains(z);
  const std::vector<PlanSheet> sheets = SheetsOf(rc);
  const PlantedProblems pp(z);
  ProblemInputs in;
  in.own = SheetAt(sheets, 0.0);
  in.facing = SheetAt(sheets, 5.0);
  in.R = in.R_um = 1.9;
  const std::vector<std::array<double, 3>> eps = {{1.0, 1.0, 1.0}, {11.45, 11.45, 11.45}};
  const auto perm = [&eps](int m) { return eps.at(m); };
  const std::vector<SheetFace> agree = {{1, 1, 0}, {-1, 0, 1}},
                               differ = {{1, 1, 0}, {1, 0, 1}};
  split::CutProblem window = pp.Cut(0, 1.9), own3 = window, corner = pp.Cut(6, 1.9);
  own3.refused_own_count = true;
  ProblemInputs loop = in;
  loop.loop_model = true;
  split::CutProblem closed = corner;
  closed.S[0].push_back(closed.S[0].front());
  OwnerCounts n;
  Problem3D out;
  SheetSideRead side;
  CHECK(FormOwnerProblem(own3, kClaimStationCheck | kClaimOpenFace, in, differ, perm, out,
                         side, n) == OwnerOutcome::kStationCheck);
  CHECK(FormOwnerProblem(window, kClaimStationCheck, in, agree, perm, out, side, n) ==
        OwnerOutcome::kStationCheck);
  CHECK(out.readings.empty());
  CHECK(FormOwnerProblem(own3, 4, in, differ, perm, out, side, n) ==
        OwnerOutcome::kOwnCount);
  CHECK(FormOwnerProblem(corner, 0, loop, agree, perm, out, side, n) ==
        OwnerOutcome::kLoopKind);
  CHECK(FormOwnerProblem(closed, 0, in, agree, perm, out, side, n) ==
        OwnerOutcome::kDegenerateS);
  split::CutProblem own3_loop = corner, far = window;
  own3_loop.refused_own_count = true;
  CHECK(FormOwnerProblem(own3_loop, 0, loop, agree, perm, out, side, n) ==
        OwnerOutcome::kOwnCount);
  far.A[0] = {1e31, 0.0};  // a reading coordinate above 2^100 R
  CHECK(FormOwnerProblem(far, 0, in, differ, perm, out, side, n) == OwnerOutcome::kDomain);
  CHECK(out.readings.empty());
  CHECK(FormOwnerProblem(window, 0, in, differ, perm, out, side, n) ==
        OwnerOutcome::kSheetSide);
  CHECK((out.readings.empty() && side.below == 1 && side.above == 1));
  CHECK(FormOwnerProblem(window, 0, in, agree, perm, out, side, n) ==
        OwnerOutcome::kFormed);
  CHECK((side.side == -1 && !out.readings.empty()));
  CHECK(n.outcome == std::array<std::int64_t, 7>{1, 2, 2, 1, 1, 1, 1});
  CHECK(n.open_face == 1);
}

namespace
{
// THE a1 REVIEW'S PAD (ruling P6-R89 F1): a square pad of nodes 7.5 (cos, sin)(k 90 deg) in
// a ring of nodes 10 (cos, sin)(k 90 deg + 270 deg) of another conductor, as a designer's
// cos and sin give them (t: their round-off; 0 for the pad of exact zeros), a corner at the
// pad's second node. Its reading 0 held a coordinate of 4.9e-33 R, below the input domain.
struct Pad
{
  std::vector<split::SplitChain> chains;
  split::CutProblem cp;
};
Pad PadOf(bool turned)
{
  const double t = turned ? 1.0 : 0.0, t1 = t * 4.592425496802575e-16,
               t2 = t * 9.18485099360515e-16, t3 = t * -1.3777276490407722e-15,
               u1 = t * -1.8369701987210296e-15, u2 = t * 1.2246467991473533e-15,
               u3 = t * 6.123233995736766e-16;
  const std::vector<std::array<double, 2>>
      pad = {{7.5, 0.0}, {t1, 7.5}, {-7.5, t2}, {t3, -7.5}},
      ring = {{u1, -10.0}, {-10.0, u2}, {u3, 10.0}, {10.0, 0.0}};
  Pad p;
  for (const auto &[nodes, nm, s0] :
       {std::tuple{pad,
                   std::array<double, 3>{-0.7071067811865476, -0.7071067811865476, 0.0}, 0},
        std::tuple{ring, std::array<double, 3>{0.7071067811865476, 0.7071067811865474, 0.0},
                   4}})
  {
    split::SplitChain c;
    c.loop = true;
    for (const auto &x : nodes)
    {
      c.x.push_back({x[0], x[1], 0.0});
    }
    c.layer = 0;
    c.n_metal0 = nm;
    c.seg_subedge = {s0, -1, s0 + 2, s0 + 3};
    p.chains.push_back(c);
  }
  p.cp.family = split::kFamilyCorner;
  p.cp.S = {{pad[0], pad[1], pad[2]}};
  for (int k = 0; k < 10; k++)  // the pad's and the ring's edges, then S's two
  {
    const auto &n = k < 4 ? pad : ring;
    p.cp.A.push_back(k < 8 ? n[k % 4] : pad[k - 8]);
    p.cp.B.push_back(k < 8 ? n[(k + 1) % 4] : pad[k - 7]);
  }
  p.cp.lab = {1, 1, 1, 1, 3, 3, 3, 3, 0, 0};
  p.cp.cond = {0, 0, 0, 0, 1, 1, 1, 1, 0, 0};
  p.cp.own = {0};
  p.cp.zf = std::numeric_limits<double>::quiet_NaN();
  p.cp.to_um = 1.0;
  return p;
}
bool Near(const std::vector<double> &a, const std::vector<double> &b)
{
  return a.size() == b.size() &&
         std::equal(a.begin(), a.end(), b.begin(),
                    [](double x, double y) { return x == y || std::abs(x - y) <= 1e-12; });
}
}  // namespace

TEST_CASE("IdentificationV2 keys THE PROBLEMS: a pad turned by cos and sin, and the domain "
          "(P6-R89)",
          "[identificationv2][Serial]")
{
  const std::vector<std::int32_t> cond_of_subedge = {0, 0, 0, 0, 1, 1, 1, 1};
  const auto formed = [&](const Pad &p, Problem3D &out, split::CutProblem cp)
  {
    const PlanSheet own = SheetOf(p.chains, cond_of_subedge, 0, 0.0);
    ProblemInputs in;
    in.kind = 1;
    in.corner_O = cp.S[0][1];
    in.own = &own;
    in.R = in.R_um = 2.5;
    return ProblemOf(cp, in, out);
  };
  const Pad turned = PadOf(true), clean = PadOf(false);
  Problem3D a, b;
  // The coordinate below 2^-100 R is written +0.0: formed, no throw, = the clean pad's.
  REQUIRE(formed(turned, a, turned.cp) == ProblemCause::kFormed);
  REQUIRE(formed(clean, b, clean.cp) == ProblemCause::kFormed);
  CHECK(CheckProblem3D(a).empty());
  CHECK((a.lab == b.lab && a.cond == b.cond && Near(a.maxdepth, b.maxdepth)));
  REQUIRE(a.readings.size() == b.readings.size());
  int differ = 0;
  for (std::size_t i = 0; i < a.readings.size(); i++)
  {
    const Reading3D &x = a.readings[i], &y = b.readings[i];
    CHECK((Near(x.a, y.a) && Near(x.b, y.b) && Near(x.s, y.s) && x.s_off == y.s_off));
    CHECK(Near({x.dn.begin(), x.dn.end()}, {y.dn.begin(), y.dn.end()}));
    for (std::size_t j = 0; j < x.occ.size(); j++)  // the clean pad's exact ties (below)
    {
      differ += (x.occ[j] != y.occ[j] || x.oc[j] != y.oc[j]) ? 1 : 0;
    }
    for (const auto *v : {&x.a, &x.b, &x.s})
    {
      CHECK(std::none_of(v->begin(), v->end(),
                         [](double c) { return c != 0.0 && std::abs(c) < 0x1p-100; }));
    }
  }
  CHECK(Near({a.k.box.begin(), a.k.box.end()}, {b.k.box.begin(), b.k.box.end()}));
  // Three probes of each reading lie exactly in the middle of the gap between the pad and
  // the ring (0.35 R or 1.06 R from both edges): the clean pad's two sides cancel exactly
  // there (substrate) and the round-off of cos / sin decides them in the turned pad (the
  // review's last-bit ties).
  CHECK(differ == 6);
  // A coordinate above 2^100 R (a piece's end at 1e31 um, R 2.5 um): DOMAIN, counted, no
  // problem; at 2^100 R exactly it is in the domain.
  split::CutProblem far = clean.cp;
  far.A[4] = {1e31, 0.0};
  CHECK(formed(clean, a, far) == ProblemCause::kDomain);
  CHECK(a.readings.empty());
  far.A[4] = {0x1p100 * 2.5, 0.0};  // reading 0 holds -2^100 exactly
  CHECK(formed(clean, a, far) == ProblemCause::kFormed);
  // One input check a call (m4 of the a1 review): an empty polyline in S, lists of other
  // sizes.
  split::CutProblem bad = clean.cp;
  bad.S.emplace_back();
  CHECK_THROWS_AS(formed(clean, a, bad), std::invalid_argument);
  for (int k = 0; k < 3; k++)
  {
    bad = clean.cp;
    (k == 0 ? bad.B.pop_back() : k == 1 ? bad.lab.pop_back() : bad.cond.pop_back());
    CHECK_THROWS_AS(formed(clean, a, bad), std::invalid_argument);
  }
  // A coordinate that is not finite (the narrow check's F-a): a piece end, a node of S, the
  // corner's origin (with S's corner node) each an input error; a chain's node or metal
  // normal in SheetOf too.
  const double nan = std::numeric_limits<double>::quiet_NaN(),
               inf = std::numeric_limits<double>::infinity();
  for (int k = 0; k < 3; k++)
  {
    bad = clean.cp;
    (k == 0 ? bad.A[2][1] : k == 1 ? bad.S[0][2][0] : bad.S[0][1][0]) = k == 0 ? nan : inf;
    CHECK_THROWS_AS(formed(clean, a, bad), std::invalid_argument);
  }
  for (int k = 0; k < 2; k++)
  {
    Pad broken = PadOf(false);
    (k == 0 ? broken.chains[1].x[2][0] : broken.chains[0].n_metal0[1]) = nan;
    CHECK_THROWS_AS(SheetOf(broken.chains, cond_of_subedge, 0, 0.0), std::invalid_argument);
  }
}

TEST_CASE("IdentificationV2 keys THE FLUSH of a reading's coordinate at its bound (the "
          "narrow check's F-b)",
          "[identificationv2][Serial]")
{
  const double bound = 0x1p-100, below = std::nextafter(bound, 0.0);
  CHECK((FlushBelowDomain(bound) == bound && FlushBelowDomain(-bound) == -bound));
  for (const double v : {below, -below, std::numeric_limits<double>::denorm_min()})
  {
    CHECK(FlushBelowDomain(v) == 0.0);
    CHECK_FALSE(std::signbit(FlushBelowDomain(v)));
  }
  CHECK(FlushBelowDomain(1.0) == 1.0);
}

namespace
{
// A planted sheet of open chains, each [x0, y0, x1, y1] with its metal normal and
// conductor.
PlanSheet SheetOfSegments(const std::vector<std::array<double, 6>> &rows)
{
  std::vector<split::SplitChain> chains;
  std::vector<std::int32_t> cond;
  for (const auto &r : rows)
  {
    split::SplitChain c;
    c.x = {{r[0], r[1], 0.0}, {r[2], r[3], 0.0}};
    c.n_metal0 = {r[4], r[5], 0.0};
    c.layer = 0;
    c.seg_subedge = {static_cast<std::int64_t>(cond.size())};
    cond.push_back(static_cast<std::int32_t>(chains.size()) + 1);
    chains.push_back(c);
  }
  return SheetOf(chains, cond, 0, 0.0);
}
// A window of one closed polyline S (its edges the pieces, conductor 0) on its own sheet:
// the count of its readings (frames).
std::size_t WindowReadings(const std::vector<std::array<double, 2>> &S)
{
  split::SplitChain c;
  for (std::size_t k = 0; k + 1 < S.size(); k++)
  {
    c.x.push_back({S[k][0], S[k][1], 0.0});
    c.seg_subedge.push_back(0);
  }
  c.loop = true;
  c.n_metal0 = {0.0, 1.0, 0.0};
  c.layer = 0;
  const PlanSheet own = SheetOf({c}, {0}, 0, 0.0);
  split::CutProblem cp;
  cp.S = {S};
  for (std::size_t k = 0; k + 1 < S.size(); k++)
  {
    cp.A.push_back(S[k]);
    cp.B.push_back(S[k + 1]);
    cp.lab.push_back(1);
    cp.cond.push_back(0);
  }
  cp.own = {0};
  cp.to_um = 1.0;
  ProblemInputs in;
  in.own = &own;
  in.R = in.R_um = 1.9;
  Problem3D out;
  REQUIRE(ProblemOf(cp, in, out) == ProblemCause::kFormed);
  return out.readings.size();
}
}  // namespace

TEST_CASE("IdentificationV2 keys THE PROBLEMS: the thresholds of a probe, a piece and a "
          "window's frames (P6-R89 F2)",
          "[identificationv2][Serial]")
{
  const double R = 1.9, t = 0.5e-12 * R;
  // A probe's conductor: the FIRST nearest in the sheet's order (two conductors, one d).
  const PlanSheet two = SheetOfSegments({{0, 1, 2, 1, 0, -1}, {0, -1, 2, -1, 0, 1}});
  CHECK(ReadProbe(two, {1.0, 0.0}, R).cond == 1);
  CHECK(
      ReadProbe(SheetOfSegments({{0, -1, 2, -1, 0, 1}, {0, 1, 2, 1, 0, -1}}), {1.0, 0.0}, R)
          .cond == 1);
  // The tie d <= d_min (1 + 1e-9) + 1e-12 R: a segment t = 0.5e-12 R beyond the nearest
  // (on which the probe lies: offset 0) is in the tie and its metal side decides.
  const PlanSheet tie = SheetOfSegments({{0, 0, 2, 0, 0, 1}, {0, t, 2, t, 0, -1}});
  const ProbeRead in_tie = ReadProbe(tie, {1.0, 0.0}, R);
  CHECK((in_tie.d == 0.0 && in_tie.metal && in_tie.cond == 1));
  // A chain's side: the cross u x n_metal0 exactly 0 reads -1 (metal to the right).
  const PlanSheet flat = SheetOfSegments({{0, 0, 2, 0, 1, 0}});
  CHECK(!ReadProbe(flat, {1.0, 0.1}, R).metal);
  CHECK(ReadProbe(flat, {1.0, -0.1}, R).metal);
  // A piece of exactly 1e-9 R is dropped (kept only when longer).
  const Pad pad = PadOf(false);
  split::CutProblem cp = pad.cp;
  const PlanSheet own = SheetOf(pad.chains, {0, 0, 0, 0, 1, 1, 1, 1}, 0, 0.0);
  ProblemInputs in;
  in.kind = 1;
  in.corner_O = cp.S[0][1];
  in.own = &own;
  in.R = in.R_um = 2.5;
  Problem3D a, b;
  REQUIRE(ProblemOf(cp, in, a) == ProblemCause::kFormed);
  cp.A.push_back({0.0, 9.0});
  cp.B.push_back({1e-9 * 2.5, 9.0});
  cp.lab.push_back(0);
  cp.cond.push_back(0);
  REQUIRE(ProblemOf(cp, in, b) == ProblemCause::kFormed);
  CHECK(b.lab.size() == a.lab.size());
  cp.B.back()[0] = std::nextafter(1e-9 * 2.5, 1.0);
  REQUIRE(ProblemOf(cp, in, b) == ProblemCause::kFormed);
  CHECK(b.lab.size() == a.lab.size() + 1);
  // A window's moment isotropic at 2 r <= 1e-6 |w2|: a triangle at 2 r / |w2| = 3e-6 has
  // the frames of an anisotropic one (2e-4). An isotropic parallelogram (sides leaning 3e-9
  // off the axes): its principal axis (45 deg) and each fresh side's direction (0 deg, 90
  // deg
  // - 3e-9; the other two parallel to them), four frames each. (The frames' rounding to
  // 1e-9 never merges two fresh axes: they lie 4.5e-5 rad apart at least.)
  const auto triangle = [](double d)
  {
    return std::vector<std::array<double, 2>>{
        {0.0, 0.0}, {1.0, 0.0}, {0.5, std::sqrt(3.0) / 2.0 * (1.0 + d)}, {0.0, 0.0}};
  };
  CHECK(WindowReadings(triangle(1.5e-6)) == WindowReadings(triangle(1e-4)));
  CHECK(WindowReadings(triangle(1.5e-6)) < WindowReadings(triangle(0.0)));
  const auto leaning = [](double e)
  {
    const double s = std::tan(e);
    return std::vector<std::array<double, 2>>{
        {-1 - s, -1.0}, {1 - s, -1.0}, {1 + s, 1.0}, {-1 + s, 1.0}, {-1 - s, -1.0}};
  };
  CHECK(WindowReadings(leaning(3e-9)) == 12);
  CHECK(WindowReadings(leaning(3e-7)) == 12);
}

TEST_CASE("IdentificationV2 keys THE PROBLEMS: the radius in um is the caller's literal "
          "(P6-R93)",
          "[identificationv2][Serial]")
{
  // 1.9 um (the process profile's literal) and the next double (what 1.9e-6 / 1e-6 gives):
  // two problems whose K records differ in their bits; nothing here turns one into the
  // other (the run passes the profile's literal). R and R_um naming two radii: an input
  // error.
  const NpzArrays z = npy::ReadNpz(fs::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                                   "problems" / "problems-planted.npz");
  const RecordedChains rc = ReadChains(z);
  const std::vector<PlanSheet> sheets = SheetsOf(rc);
  const PlantedProblems pp(z);
  ProblemInputs in;
  in.own = SheetAt(sheets, 0.0);
  in.facing = SheetAt(sheets, 5.0);
  in.R = in.R_um = 1.9;
  const double next = std::nextafter(1.9, 2.0);
  REQUIRE(next == 1.9e-6 / 1e-6);
  Problem3D a, b;
  REQUIRE(ProblemOf(pp.Cut(0, 1.9), in, a) == ProblemCause::kFormed);
  in.R_um = next;
  REQUIRE(ProblemOf(pp.Cut(0, 1.9), in, b) == ProblemCause::kFormed);
  // Each K record is made with the radius passed, unchanged (S in um: to_um 1 here).
  const split::CutProblem cp = pp.Cut(0, 1.9);
  CHECK(a.k.box == KRecordOf(cp.S, a.k.frame_O, a.k.frame_M, 1.9).box);
  CHECK(b.k.box == KRecordOf(cp.S, b.k.frame_O, b.k.frame_M, next).box);
  CHECK(a.readings.size() == b.readings.size());
  // A claim at the origin: grown by 3 R + 2.68 um and 1.9 um, 10.28
  // against 10.280000000000001.
  const std::vector<std::vector<std::array<double, 2>>> S = {{{0.0, 0.0}, {1.0, 0.0}}};
  const KRecord k19 = KRecordOf(S, {0.0, 0.0}, {1.0, 0.0, 0.0, 1.0}, 1.9),
                kn = KRecordOf(S, {0.0, 0.0}, {1.0, 0.0, 0.0, 1.0}, next);
  CHECK((k19.box[0] == -10.28 && kn.box[0] == std::nextafter(-10.28, -11.0)));
  in.R_um = 2.0;
  CHECK_THROWS_AS(ProblemOf(pp.Cut(0, 1.9), in, a), std::invalid_argument);
  in.R_um = 0.0;
  CHECK_THROWS_AS(ProblemOf(pp.Cut(0, 1.9), in, a), std::invalid_argument);
}
