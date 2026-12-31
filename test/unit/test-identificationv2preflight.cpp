// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <unistd.h>
#include <mfem.hpp>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "fixtures.hpp"
#include "identificationv2ownercellstesting.hpp"
#include "models/identificationv2.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2geometry.hpp"
#include "models/identificationv2keys.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2ownercellsmesh.hpp"
#include "models/identificationv2preflight.hpp"
#include "models/identificationv2serving.hpp"
#include "models/identificationv2servingsolve.hpp"
#include "models/identificationv2servingtotals.hpp"
#include "models/identificationv2split.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/identificationv2statement.hpp"
#include "models/identificationv2walk.hpp"
#include "models/identificationv2wiring.hpp"
#include "utils/communication.hpp"
#include "utils/configfile.hpp"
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

namespace
{

// The planted classification of the face cases: nodes in their lexicographic order, two
// flat triangles of z = 0 (t0 = n0 n2 n3, t1 = n2 n3 n4) and a vertical one (t2 = n0 n1
// n3).
EdgeClassification PlantedFaces()
{
  EdgeClassification c;
  c.node = {
      {0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}};
  c.triangle = {{0, 2, 3}, {2, 3, 4}, {0, 1, 3}};
  return c;
}

void AddGathered(BoundaryTriangles &g, std::uint8_t kind, std::array<double, 9> x, int m0,
                 int m1)
{
  g.xyz.insert(g.xyz.end(), x.begin(), x.end());
  g.attribute.push_back(10);
  g.kind.push_back(kind);
  g.material.insert(g.material.end(), {m0, m1});
}

std::array<double, 3> PlantedPermittivity(int m)
{
  return (m == 1) ? std::array<double, 3>{11.45, 11.45, 11.45}
                  : std::array<double, 3>{1.0, 1.0, 1.0};
}

}  // namespace

TEST_CASE(
    "IdentificationV2 preflight THE SHEET's FACES: the gathered metal copies welded to "
    "the kept triangles, their winding and volumes (P6-R96 Q1)",
    "[identificationv2][Serial]")
{
  const EdgeClassification c = PlantedFaces();
  BoundaryTriangles g;
  AddGathered(g, kKindMetal, {0, 0, 0, 1, 0, 0, 0, 1, 0}, 1, 2);        // t0, up
  AddGathered(g, kKindMetal, {1, 1, 0, 1, 0, 0, 0, 1, 0}, 1, 2);        // t1, down
  AddGathered(g, kKindTruncation, {0, 0, 0, 1, 0, 0, 0, 1, 0}, 1, -1);  // not metal
  AddGathered(g, kKindMetal, {5, 5, 0, 1, 0, 0, 0, 1, 0}, 1, 2);        // unwelded
  AddGathered(g, kKindMetal, {0, 0, 0, 1, 0, 0, 0, 0, 1}, 1, 2);        // t2, vertical
  AddGathered(g, kKindMetal, {0, 0, 0, 1, 1, 0, 0, 0, 1}, 1, 2);        // no kept triple
  const SheetFaces f = SheetFacesOf(g, c, 1e-9);
  CHECK(f.off == std::vector<std::int64_t>{0, 1, 2, 2});
  REQUIRE(f.face.size() == 2);
  CHECK((f.face[0].nz == 1 && f.face[0].m0 == 1 && f.face[0].m1 == 2));
  CHECK((f.face[1].nz == -1 && f.face[1].m0 == 1 && f.face[1].m1 == 2));
  CHECK((f.unwelded == 1 && f.not_kept == 1 && f.vertical == 1));
  // THE FACES INSIDE THE CUT: S from (0, 0) to (0.1, 0) lies in t0; t1 is 0.636 away. The
  // two words disagree (t0 below, t1 above): ONLY OUTSIDE the cut at r_cut = 0.5 (the
  // owner keeps its side), INSIDE it at r_cut = 1 (SHEET-SIDE).
  split::CutProblem cp;
  cp.S = {{{0.0, 0.0}, {0.1, 0.0}}};
  const split::MetalInBoxFunction metal = [](const split::MetalInBoxQuery &q)
  {
    split::MetalInBox out;
    out.triangle = {0, 1};
    CHECK((q.layers.size() == 1 && q.layers[0] == 7 && q.x0 < 0.0 && q.x1 > 0.1));
    return out;
  };
  const auto narrow = FacesInCut(cp, 7, f, c, metal, 0.5);
  REQUIRE(narrow.size() == 1);
  CHECK(SheetSideOf(narrow, PlantedPermittivity).side == -1);
  const auto wide = FacesInCut(cp, 7, f, c, metal, 1.0);
  REQUIRE(wide.size() == 2);
  const SheetSideRead both = SheetSideOf(wide, PlantedPermittivity);
  CHECK((both.side == 0 && both.below == 1 && both.above == 1));
}

TEST_CASE("IdentificationV2 preflight THE OWNED LENGTH AND STRETCH: one function of the "
          "owner's spans for both families; a corner owns its turn run, shorter than its "
          "cut's S (P6-R96 Q3, P6-R117)",
          "[identificationv2][Serial]")
{
  // P1's kept chains: 0 open (0,0) (4,0) (4,4) (8,4), s 0 4 8 12; 1 a loop, the square of
  // side 2 from (0,0), s 0 2 4 6 8 (its length last). A mesh in mm: to_um 1e3.
  std::vector<KeptPolyline> kept(2);
  kept[0].x = {{0.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 4.0, 0.0}, {8.0, 4.0, 0.0}};
  kept[0].s = {0.0, 4.0, 8.0, 12.0};
  kept[1].loop = true;
  kept[1].x = {{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {2.0, 2.0, 0.0}, {0.0, 2.0, 0.0}};
  kept[1].s = {0.0, 2.0, 4.0, 6.0, 8.0};
  const std::vector<double> L = {12.0, 8.0};
  // Rows: 0 a corner's turn run [2, 6] on chain 0; 1 a span across the loop's start [7, 1];
  // 2 the whole loop; 3 two spans [0, 2] and [10, 12]; 4 a WHOLE_LOOP row of two spans, [2,
  // 6] on chain 0 and the loop by P5's equal ends (P4-R43 (2): only the latter is whole).
  split::OwnerList list;
  list.flags = {0, 0, split::kOwnerWholeLoop, 0, split::kOwnerWholeLoop};
  list.span_off = {0, 1, 2, 3, 5, 7};
  list.span_chain = {0, 1, 1, 0, 0, 0, 1};
  list.span_xi0 = {2.0, 7.0, 0.0, 0.0, 10.0, 2.0, 0.0};
  list.span_xi1 = {6.0, 1.0, 8.0, 2.0, 12.0, 6.0, 0.0};
  CHECK(OwnedLengthPm(list, 0, L, 1e3) == 4000000000);
  CHECK(OwnedLengthPm(list, 1, L, 1e3) == 2000000000);
  CHECK(OwnedLengthPm(list, 2, L, 1e3) == 8000000000);
  CHECK(OwnedLengthPm(list, 3, L, 1e3) == 4000000000);
  CHECK(OwnedLengthPm(list, 4, L, 1e3) == 12000000000);
  using Poly = std::vector<std::array<double, 2>>;
  CHECK(OwnedPolylinesUm(list, 0, kept, 1e3) ==
        std::vector<Poly>{{{2e3, 0.0}, {4e3, 0.0}, {4e3, 2e3}}});
  CHECK(OwnedPolylinesUm(list, 1, kept, 1e3) ==
        std::vector<Poly>{{{0.0, 1e3}, {0.0, 0.0}, {1e3, 0.0}}});
  CHECK(OwnedPolylinesUm(list, 2, kept, 1e3) ==
        std::vector<Poly>{{{0.0, 0.0}, {2e3, 0.0}, {2e3, 2e3}, {0.0, 2e3}, {0.0, 0.0}}});
  CHECK(OwnedPolylinesUm(list, 3, kept, 1e3) ==
        std::vector<Poly>{{{0.0, 0.0}, {2e3, 0.0}}, {{6e3, 4e3}, {8e3, 4e3}}});
  CHECK(OwnedPolylinesUm(list, 4, kept, 1e3) ==
        std::vector<Poly>{{{2e3, 0.0}, {4e3, 0.0}, {4e3, 2e3}},
                          {{0.0, 0.0}, {2e3, 0.0}, {2e3, 2e3}, {0.0, 2e3}, {0.0, 0.0}}});
  // The corner of row 0: its cut's S is the whole chain (its class arms), 12 mm long; its
  // weight is its spans' 4 mm (row 0 above), and its S stays the cut's (d_S).
  split::CutProblem cp;
  cp.to_um = 1e3;
  cp.S = {{{0.0, 0.0}, {4.0, 0.0}, {4.0, 4.0}, {8.0, 4.0}}};
  cp.z0 = 2e-3;
  PreflightProblem p;
  PreflightDeviceSide(cp, 1.0, p);
  CHECK(p.weight_pm == 0);  // the stage sets it from the spans, never from S
  REQUIRE(p.S_um.size() == 1);
  CHECK(p.S_um[0].size() == 4);
  CHECK((p.z0_um == 2.0 && std::isnan(p.zf_um) && p.ab_um.empty()));
  // Two pieces, the first of 5e-10 R (not kept: KeptPieces' 1e-9 R): the kept one's A, B
  // in um.
  cp.A = {{1.0, 1.0}, {2.0, 2.0}};
  cp.B = {{1.0 + 5e-10, 1.0}, {3.0, 2.0}};
  PreflightDeviceSide(cp, 1.0, p = PreflightProblem{});
  CHECK(p.ab_um == std::vector<std::array<double, 4>>{{2e3, 2e3, 3e3, 2e3}});
  // A FORMED corner (FillFormedProblem; review MINOR-1 (a), (b)): row 0's turn run is its
  // owned stretch, never its S; its local side as read, +1 and -1; its weight the length.
  cp.owner = 0;
  for (const int side : {1, -1})
  {
    PreflightProblem f;
    FillFormedProblem(cp, true, 3, -1, side, 1.0, list, L, kept, 1e3, f);
    CHECK((f.owner == 0 && f.family == 0 && f.layer == 3 && f.facing_layer == -1));
    CHECK(f.side == side);
    CHECK(f.owned_um == OwnedPolylinesUm(list, 0, kept, 1e3));
    CHECK(f.owned_um != f.S_um);
    CHECK(f.weight_pm == 4000000000);
  }
  PreflightProblem window;
  FillFormedProblem(cp, false, 3, -1, 1, 1.0, list, L, kept, 1e3, window);
  CHECK((window.family == 1 && window.owned_um == window.S_um));
  // THE FLOOR (MINOR-4): a span of 1e-4 pm is 1 pm, the weight's and the hand-over's alike.
  split::OwnerList tiny = list;
  tiny.span_xi1[0] = 2.0 + 1e-13;
  CHECK(OwnedLengthPm(tiny, 0, L, 1e3) == 1);
  // Beyond an int64 of pm: a named error, never a wrapped count.
  list.span_xi1[0] = 5e12;
  CHECK_THROWS_AS(OwnedLengthPm(list, 0, L, 1.0), std::logic_error);
}

TEST_CASE("IdentificationV2 preflight A CORNER's KIND by its sub-clusters (base 13's "
          "kind_of; P6-R96 Q3)",
          "[identificationv2][Serial]")
{
  SubCluster v, f;
  v.kind = 'V';
  f.kind = 'F';
  CHECK(CornerKindOf({}) == -1);
  CHECK(CornerKindOf({v}) == 0);
  CHECK(CornerKindOf({f}) == 2);
  CHECK(CornerKindOf({v, f}) == 1);
  CHECK(CornerKindOf({f, f}) == 1);
}

namespace
{

// A planted window problem (one reading) on the layer of z0 = 0 with its local side.
PreflightProblem PlantedProblem(std::int64_t owner, int side)
{
  PreflightProblem p;
  p.owner = owner;
  p.family = 1;
  p.weight_pm = 1000000;
  p.layer = 0;
  p.side = side;
  p.z0_um = 0.0;
  p.zf_um = std::numeric_limits<double>::quiet_NaN();
  Problem3D &q = p.problem;
  q.kind = 3;
  q.profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  q.cut_R = 3.0 + 2.68 / 1.9;
  q.lab = {4};
  q.cond = {0};
  q.maxdepth = {q.cut_R};
  q.own = {0};
  Reading3D r;
  r.O = {1.0, 2.0};
  r.M = {1.0, 0.0, 0.0, 1.0};
  r.a = {0.0, 0.0};
  r.b = {1.0, 0.0};
  r.s_off = {0, 2};
  r.s = {0.0, 0.0, 1.0, 0.0};
  r.dn.fill(std::numeric_limits<double>::infinity());
  r.oc.fill(-1);
  q.readings = {r};
  q.k.K = 160;
  q.k.cause = KCause::kUndecided;
  q.k.frame_M = {1.0, 0.0, 0.0, 1.0};
  q.k.box = {-1.0, 2.0, -1.0, 1.0};
  q.k.w_um = 0.5;
  p.S_um = {{{1.0, 2.0}, {2.9, 2.0}}};
  p.ab_um = {{1.0, 2.0, 2.9, 2.0}};
  return p;
}

}  // namespace

TEST_CASE(
    "IdentificationV2 preflight THE FILES: preflight.json, problems3d.npz and "
    "owners.npz in the plan reader's form; one layer of two local sides is two sheets "
    "(P6p CONTRACT 2; P6-R96 Q2)",
    "[identificationv2][Serial]")
{
  PreflightStageResult r;
  r.problems = {PlantedProblem(2, 1), PlantedProblem(5, -1)};
  r.counts.formed = {0, 2};
  const std::map<std::string, std::string> pass = {
      {"OwnerList.tier.npy",
       palace::npy::FormatNpy({"|u1", false, {6}, std::string(6, 3)})},
      {"stage.json", "{}\n"}};
  const auto files = PreflightFiles(
      r, {std::string(64, 'a'), std::string(64, 'b'), 1.9, {0.2, 0.05, 90.0, 0.0, 0.0}},
      pass);
  REQUIRE(files.size() == 3);
  const auto meta = nlohmann::json::parse(files.at("preflight.json"));
  CHECK(Bits(meta["R_um"].get<double>()) == Bits(1.9));
  CHECK(meta["t_R"].get<double>() == 0.02);
  CHECK((meta["k_source"] == "ONE-COUNT" && meta["rule_version"] == "10a-19i"));
  CHECK(meta["counts"] == nlohmann::json({{"corners", 0}, {"windows", 2}}));
  CHECK(meta["sheets"] == nlohmann::json::parse(R"([{"substrate_side": -1, "z": 0.0},
                                                   {"substrate_side": 1, "z": 0.0}])"));
  CHECK(meta["profile"]["SidewallAngle"].get<double>() == 90.0);
  const std::filesystem::path dir =
      std::filesystem::temp_directory_path() /
      ("palace-idv2-preflight-files-" + std::to_string(::getpid()));
  std::filesystem::create_directories(dir);
  for (const char *name : {"problems3d.npz", "owners.npz"})
  {
    std::ofstream out(dir / name, std::ios::binary);
    out << files.at(name);
  }
  const auto z = palace::npy::ReadNpz(dir / "problems3d.npz");
  const auto owners = palace::npy::ReadNpzFiles(dir / "owners.npz");
  std::filesystem::remove_all(dir);
  CHECK(z.size() == 44);
  CHECK(owners.size() == 1);
  CHECK(owners.count("tier") == 1);
  CHECK(z.at("p_sheet").data == std::string("\x01\x00", 2));  // owner 2 +1, owner 5 -1
  CHECK(z.at("p_K").data == std::string(2, static_cast<char>(160)));
  CHECK(z.at("p_K_cause").data == std::string(2, 4));
  CHECK(z.at("r_occ").shape == std::vector<std::size_t>{2, 2 * kProbeCount});
  CHECK((z.at("c_rows").shape == std::vector<std::size_t>{0, 11} &&
         z.at("p_ground").shape == std::vector<std::size_t>{0}));
  CHECK((z.at("d_ab").shape == std::vector<std::size_t>{2, 4} &&
         z.at("k_lab").shape == std::vector<std::size_t>{2}));
  for (const char *name : {"p_owner", "p_weight", "p_read_off", "o_off", "d_S_off"})
  {
    CHECK(z.at(name).descr == "<i8");
  }
}

TEST_CASE("IdentificationV2 preflight THE OWNED ROWS: a corner states one Signature row of "
          "slot 0 a segment of its owned polylines, in their order; a window states none "
          "(page 7f A owned; rulings P6-R119 (1), P6-R120, P6-R121)",
          "[identificationv2][Serial]")
{
  CHECK((kOwnedRowGroup == 1.0 && kOwnedRowConductor == 1.0 && kOwnedRowSlot == 0.0));
  CHECK((kOwnedRowRoleSignature == 1.0 && kOwnedRowRoleBoundary == 0.0));
  // A span is its whole loop (P4-R43 (2)): a WHOLE_LOOP row's span of equal ends, or its
  // one span; never a span of other ends in a row of two.
  CHECK_FALSE(WholeSpanOf(0, 1, 0.0, 0.0));
  CHECK(WholeSpanOf(split::kOwnerWholeLoop, 1, 2.0, 6.0));
  CHECK(WholeSpanOf(split::kOwnerWholeLoop, 2, 0.0, 0.0));
  CHECK_FALSE(WholeSpanOf(split::kOwnerWholeLoop, 2, 2.0, 6.0));
  // A corner of two owned polylines (its turn run and a second span) on the sheet z0 4.8
  // um.
  PreflightProblem corner = PlantedProblem(5, -1);
  corner.family = 0;
  corner.problem.kind = 1;
  corner.z0_um = 4.8;
  corner.owned_um = {{{0.1, 0.2}, {3.9, 0.2}, {3.9, 4.0}}, {{-1.0, -2.0}, {-3.0, -2.0}}};
  using Row = std::array<double, 11>;
  const std::vector<Row> rows = {{1, 1, 0, 1, 1.9, 0.1, 0.2, 4.8, 3.9, 0.2, 4.8},
                                 {1, 1, 0, 1, 1.9, 3.9, 0.2, 4.8, 3.9, 4.0, 4.8},
                                 {1, 1, 0, 1, 1.9, -1.0, -2.0, 4.8, -3.0, -2.0, 4.8}};
  CHECK(OwnedRows(corner, 1.9) == rows);
  // A window owns its whole S (its owned_um): no row, the builders' slot 0 is its claim.
  PreflightProblem window = PlantedProblem(2, 1);
  window.owned_um = window.S_um;
  CHECK(OwnedRows(window, 1.9).empty());
  // In problems3d.npz: c_off 0 0 3 and the corner's three rows, bit for bit.
  PreflightStageResult r;
  r.problems = {window, corner};
  r.counts.formed = {1, 1};
  const auto files = PreflightFiles(
      r, {std::string(64, 'a'), std::string(64, 'b'), 1.9, {0.2, 0.05, 90.0, 0.0, 0.0}},
      {});
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() /
      ("palace-idv2-preflight-rows-" + std::to_string(::getpid()) + ".npz");
  {
    std::ofstream out(path, std::ios::binary);
    out << files.at("problems3d.npz");
  }
  const auto z = palace::npy::ReadNpz(path);
  std::filesystem::remove(path);
  const std::vector<std::int64_t> off = {0, 0, 3};
  CHECK(z.at("c_off").data ==
        std::string(reinterpret_cast<const char *>(off.data()), 8 * off.size()));
  CHECK(z.at("c_rows").shape == std::vector<std::size_t>{3, 11});
  CHECK(z.at("c_rows").data ==
        std::string(reinterpret_cast<const char *>(rows.data()), 8 * 11 * rows.size()));
}

TEST_CASE(
    "IdentificationV2 preflight THE STATION RECORD: the whole-sheet sides, null for 0, "
    "one count K 160 a station (P6-R76 Q1, P6-R96 Q6)",
    "[identificationv2][Serial]")
{
  PreflightStageResult r;
  r.layer_z = {0.0, 0.25};
  r.layer_side.resize(2);
  r.layer_side[0].side = -1;
  const std::string head = R"({"schema": "p3b-stations-1", "n_stations": 3})";
  const auto files = StationRecordFiles(r, head, 4.0);
  REQUIRE(files.size() == 4);
  const auto h = nlohmann::json::parse(files.at("header.json"));
  CHECK(h["schema"] == "p6-station-record-1");
  CHECK(h["n_stations"] == 3);
  CHECK(h["stations_header_sha256"].get<std::string>().size() == 64);
  CHECK(h["sheets"] == nlohmann::json::parse(R"([{"substrate_side": -1, "z": 0.0},
                                                {"substrate_side": null, "z": 1.0}])"));
  CHECK(h["arrays"].size() == 3);
  const auto K = palace::npy::ParseNpy(files.at("StationSMP.K.npy"));
  CHECK((K.descr == "|u1" && K.data == std::string(3, static_cast<char>(160))));
  CHECK(palace::npy::ParseNpy(files.at("StationSMP.K_cause.npy")).data ==
        std::string(3, 4));
  CHECK(palace::npy::ParseNpy(files.at("StationSMP.K_grow.npy")).data ==
        std::string(3 * sizeof(double), '\0'));
}

namespace
{

// THE SHARED METAL FIXTURE (P3b design note 5.5; the device stage's test helpers' form).
std::filesystem::path FixtureDir(const std::string &name)
{
  return std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "metal" / name;
}

IoData FixtureIoData(const std::string &name)
{
  std::ifstream in(FixtureDir(name) / "config.json");
  const nlohmann::json config = nlohmann::json::parse(in);
  IoData iodata(Units(1.0, 1.0));
  iodata.model.L0 = config["Model"]["L0"].get<double>();
  for (const auto &material : config["Domains"]["Materials"])
  {
    auto &m = iodata.domains.materials.emplace_back();
    m.attributes = material["Attributes"].get<std::vector<int>>();
    m.epsilon_r.s.fill(material["Permittivity"].get<double>());
  }
  iodata.boundaries = config::BoundaryData(config["Boundaries"]);
  return iodata;
}

std::string BytesIn(const std::filesystem::path &path)
{
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// The one pass directory the seam made under an output (its number is the process's).
std::filesystem::path OnePassOf(const std::filesystem::path &output)
{
  std::vector<std::filesystem::path> passes;
  for (const auto &e :
       std::filesystem::directory_iterator(output / "diagnostics" / "identification-v2"))
  {
    passes.push_back(e.path());
  }
  REQUIRE(passes.size() == 1);
  return passes[0];
}

// One seam pass on fixture `name` at the reference length Lc_um (L0 = 1 um; the fixture's
// coordinates, in units of 3.8 um, scaled to units of Lc), the library's process stated
// as the index states it (R = 1.9 / Lc as the reader derives it; R_um 1.9 as read).
void SeamPassReturning(const std::string &name, double Lc_um,
                       const std::filesystem::path &out,
                       const std::optional<std::array<double, 5>> &profile,
                       bool preflight_only, const Version4Run *version4,
                       std::shared_ptr<const ServingRoute> *route);
void SeamPass(const std::string &name, double Lc_um, const std::filesystem::path &out,
              const std::optional<std::array<double, 5>> &profile, bool preflight_only,
              const Version4Run *version4 = nullptr)
{
  SeamPassReturning(name, Lc_um, out, profile, preflight_only, version4, nullptr);
}
// The same pass, keeping the route the seam returns (lane idv2-wire, W1), its mesh and its
// IoData (W6a: the serving after the solve runs on the seam's own mesh).
struct HeldSeam
{
  IoData iodata;
  std::unique_ptr<mfem::ParMesh> mesh;
  std::shared_ptr<const ServingRoute> route;
};
HeldSeam SeamHeld(const std::string &name, double Lc_um, const std::filesystem::path &out,
                  const std::optional<std::array<double, 5>> &profile, bool preflight_only,
                  const Version4Run *version4, int max_it = 0, bool both = false)
{
  config::ElectrostaticSolverData::ResponseCorrectionData request;
  request.identification_v2 = true;
  request.preflight_only = preflight_only;
  if (both)
  {
    request.correction_mode =
        config::ElectrostaticSolverData::ResponseCorrectionData::CorrectionMode::BOTH;
  }
  HeldSeam held{FixtureIoData(name), nullptr, nullptr};
  IoData &iodata = held.iodata;
  iodata.model.refinement.max_it = max_it;
  iodata.units = Units(1.0e-6, Lc_um * 1.0e-6);
  iodata.model.mesh = (FixtureDir(name) / "mesh.msh2").string();
  iodata.problem.output = out.string();
  mfem::Mesh serial(iodata.model.mesh);
  const double scale = 3.8 / Lc_um;
  for (int i = 0; i < serial.GetNV(); i++)
  {
    double *v = serial.GetVertex(i);
    v[0] *= scale;
    v[1] *= scale;
    v[2] *= scale;
  }
  held.mesh = std::make_unique<mfem::ParMesh>(MPI_COMM_WORLD, serial);
  held.route = RouteIdentification(request, iodata, *held.mesh,
                                   {1.9 / Lc_um, 1.9, profile, "um"}, version4);
  return held;
}
void SeamPassReturning(const std::string &name, double Lc_um,
                       const std::filesystem::path &out,
                       const std::optional<std::array<double, 5>> &profile,
                       bool preflight_only, const Version4Run *version4,
                       std::shared_ptr<const ServingRoute> *route)
{
  auto held = SeamHeld(name, Lc_um, out, profile, preflight_only, version4).route;
  if (route != nullptr)
  {
    *route = std::move(held);
  }
}

}  // namespace

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 preflight AT THE SEAM: the directory and the station record "
    "of the shared metal fixture; R_um 1.9 bit for bit at three reference lengths "
    "where the old round trip moved it (P6-R94 (1), R96 Q5)",
    "[identificationv2][Serial][Parallel]")
{
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  for (const double Lc : {13.0, 4100.0, 7000.0})
  {
    const auto out = temp_dir / ("m1-" + std::to_string(static_cast<int>(Lc)));
    SeamPass("M1", Lc, out, profile, true);
    if (!Mpi::Root(MPI_COMM_WORLD))
    {
      continue;
    }
    INFO("Lc " << Lc);
    const auto pre = out / "identification-v2-preflight";
    const auto meta = nlohmann::json::parse(BytesIn(pre / "preflight.json"));
    CHECK(Bits(meta["R_um"].get<double>()) == Bits(1.9));
    CHECK(std::filesystem::is_regular_file(pre / "problems3d.npz"));
    CHECK(palace::npy::ReadNpz(pre / "owners.npz").count("tier") == 1);
    const auto pass = OnePassOf(out);
    const auto record =
        nlohmann::json::parse(BytesIn(pass / "station-record" / "header.json"));
    const auto stations = BytesIn(pass / "stations" / "header.json");
    CHECK(record["n_stations"] == nlohmann::json::parse(stations)["n_stations"]);
    CHECK(record["stations_header_sha256"].get<std::string>().size() == 64);
  }
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 preflight NO PROFILE, NO 3D PROBLEM: a named stop on every "
    "rank in a PreflightOnly run, a line in a full run (P6-R98 (2))",
    "[identificationv2][Serial][Parallel]")
{
  std::string stop;
  try
  {
    SeamPass("M1", 3.8, temp_dir / "only", std::nullopt, true);
  }
  catch (const std::exception &e)
  {
    stop = e.what();
  }
  CHECK(stop.find("IDENTIFICATION v2 STOP in the preflight (package P6)") !=
        std::string::npos);
  CHECK(stop.find("NO-PROFILE") != std::string::npos);
  SeamPass("M1", 3.8, temp_dir / "full", std::nullopt, false);
  if (Mpi::Root(MPI_COMM_WORLD))
  {
    CHECK(!std::filesystem::exists(temp_dir / "full" / "identification-v2-preflight"));
    CHECK(std::filesystem::is_directory(OnePassOf(temp_dir / "full") / "station-record"));
    // P4's every-rank stage ran in both runs, the stop told after it (review MINOR-1).
    for (const char *run : {"only", "full"})
    {
      INFO(run);
      CHECK(std::filesystem::is_regular_file(OnePassOf(temp_dir / run) /
                                             "OwnerCells.entry.npy"));
    }
  }
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 wiring AT THE SEAM on the tree's built store: the hand-over's dump "
    "with its owner rows; a full electrostatic or Maxwell run goes on with the route, with "
    "adaptive rounds too; a Maxwell one asking for a parked part stops by name on every "
    "rank after it (lanes idv2-wire W6b, idv2-wire-mx MX5b, idv2-census)",
    "[identificationv2][Serial][Parallel]")
{
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  const Version4Run v4{std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                           "p6" / "store-built",
                       StoreRunKind::kElectrostatic};
  const Version4Run maxwell{v4.store, StoreRunKind::kMaxwell};
  SeamPass("M1", 3.8, temp_dir / "only", profile, true, &v4);
  std::shared_ptr<const ServingRoute> route;
  SeamPassReturning("M1", 3.8, temp_dir / "full", profile, false, &v4, &route);
  CHECK(route != nullptr);
  CHECK(SeamHeld("M1", 3.8, temp_dir / "maxwell", profile, false, &maxwell).route !=
        nullptr);
  for (const auto &[out, run, max_it, both, words] :
       {std::tuple{"parked", &maxwell, 0, true, kVersion4MaxwellParkedModeStop}})
  {
    INFO(out);
    std::string stop;
    try
    {
      SeamHeld("M1", 3.8, temp_dir / out, profile, false, run, max_it, both);
    }
    catch (const std::exception &e)
    {
      stop = e.what();
    }
    CHECK(stop.find(std::string(words)) != std::string::npos);
  }
  CHECK(SeamHeld("M1", 3.8, temp_dir / "es-rounds", profile, false, &v4, 1).route !=
        nullptr);
  CHECK(SeamHeld("M1", 3.8, temp_dir / "mx-rounds", profile, false, &maxwell, 1).route !=
        nullptr);
  if (!Mpi::Root(MPI_COMM_WORLD))
  {
    return;
  }
  for (const char *run : {"only", "full"})
  {
    INFO(run);
    const auto dump = OnePassOf(temp_dir / run) / "handover";
    const auto rows = palace::npy::ParseNpy(BytesIn(dump / "owner_row.npy"));
    const auto tier = palace::npy::ParseNpy(BytesIn(dump / "owner_tier.npy"));
    CHECK(rows.shape == tier.shape);
    CHECK(std::filesystem::is_regular_file(dump / "mapped_stretch_xy.npy"));
  }
  // The two runs looked the same owners up: the same answers' bytes.
  CHECK(BytesIn(OnePassOf(temp_dir / "only") / "handover" / "owner_tier.npy") ==
        BytesIn(OnePassOf(temp_dir / "full") / "handover" / "owner_tier.npy"));
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 serving THE HELD ROUTE on the tree's built store: a PreflightOnly "
    "pass "
    "returns the hand-over as dumped, its owner rows, the index's build names and its "
    "size; "
    "the root holds the wiring's root and P4's input (lane idv2-wire, WR-R2 Q2)",
    "[identificationv2][Serial][Parallel]")
{
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  const Version4Run v4{std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" /
                           "p6" / "store-built",
                       StoreRunKind::kElectrostatic};
  std::shared_ptr<const ServingRoute> route;
  SeamPassReturning("M1", 3.8, temp_dir / "held", profile, true, &v4, &route);
  REQUIRE(route != nullptr);
  CHECK(route->store == v4.store);
  CHECK(route->run == StoreRunKind::kElectrostatic);
  CHECK(route->owner_row.size() == route->handover.OwnerCount());
  CHECK((!Mpi::Root(MPI_COMM_WORLD) ||
         route->handover_bytes == PackHandOver(route->handover.Whole()).size()));
  // The build names on the root alone (ruling WR-R75, MAJOR-3): empty elsewhere.
  const bool on_root = Mpi::Root(MPI_COMM_WORLD);
  CHECK(route->builds.empty() == !on_root);
  std::size_t candidates = 0;
  for (const auto &answer :
       on_root ? route->handover.Whole().owners : std::vector<LookupAnswer>())
  {
    for (const auto &c : answer.candidates)
    {
      CHECK((!on_root || c.entry < route->builds.size()));
      candidates++;
    }
  }
  // Every rank holds the same index of the hand-over: its packed bytes are equal
  // everywhere.
  const std::string packed = PackHandOverIndex(route->handover);
  std::string root_packed = Mpi::Root(MPI_COMM_WORLD) ? packed : std::string();
  int n = static_cast<int>(root_packed.size());
  Mpi::Broadcast(1, &n, 0, MPI_COMM_WORLD);
  root_packed.resize(static_cast<std::size_t>(n));
  Mpi::Broadcast(n, root_packed.data(), 0, MPI_COMM_WORLD);
  CHECK(packed == root_packed);
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  CHECK((route->cells_input != nullptr) == root);
  // Without a Version-4 library nothing is held (the record route's pass).
  std::shared_ptr<const ServingRoute> none;
  SeamPassReturning("M1", 3.8, temp_dir / "v3", profile, true, nullptr, &none);
  CHECK(none == nullptr);
  if (!root)
  {
    CHECK(route->root == nullptr);
    return;
  }
  REQUIRE(route->root != nullptr);
  CHECK(route->root->handed.owner_row == route->owner_row);
  // The held hand-over is the one dumped: every file of the dump, byte for byte.
  const auto dump = OnePassOf(temp_dir / "held") / "handover";
  auto files = HandOverDumpFiles(route->handover.Whole());
  files.merge(WiringDumpFiles(route->handover.Whole(), route->root->handed));
  CHECK(files.size() > 2);
  for (const auto &[name, bytes] : files)
  {
    INFO(name);
    CHECK(BytesIn(dump / name) == bytes);
  }
  INFO("candidates handed: " << candidates);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 wiring A STOP ON THE ROOT: before the hand-over it is told on every "
    "rank first; inside the root's lookup it reaches every rank as one (P6-R101 Q1)",
    "[identificationv2][Serial][Parallel]")
{
  const auto stop_of = [&](const std::filesystem::path &store,
                           const std::optional<std::array<double, 5>> &profile,
                           const char *out)
  {
    const Version4Run v4{store, StoreRunKind::kElectrostatic};
    try
    {
      SeamPass("M1", 3.8, temp_dir / out, profile, true, &v4);
    }
    catch (const std::exception &e)
    {
      return std::string(e.what());
    }
    return std::string();
  };
  const auto store =
      std::filesystem::path(PALACE_TEST_DATA_DIR) / "identificationv2" / "p6";
  // An earlier stage's stop (no profile in a PreflightOnly run: a2's named stop).
  const std::string early = stop_of(store / "store-built", std::nullopt, "early");
  CHECK(early.find("IDENTIFICATION v2 STOP in the preflight (package P6)") !=
        std::string::npos);
  // The root's store read refused (no index there): the broadcast's one stop.
  const std::string late = stop_of(
      store / "no-such-store", std::array<double, 5>{0.2, 0.05, 90.0, 0.0, 0.0}, "late");
  CHECK(!late.empty());
  CHECK(late.find("package P6") != std::string::npos);
  // A ROW REFUSED AT THE READ (WR-R75; re-check m8): a copy of the built store whose one
  // 3D build lost its entry.json after its index was written: the seam's store read stops
  // by name on every rank at its call site (not only RowsRefusedAtRead's text).
  const auto copied = temp_dir / "store-copied";
  std::filesystem::copy(store / "store-built", copied,
                        std::filesystem::copy_options::recursive);
  REQUIRE(std::filesystem::remove(
      copied / "3d" / "1599c8964f6933528691b7d290515cb43b3ea97e386b94f0ac563e7fa95e6199" /
      "p6b-test-1" / "7cddf6691501a692" / "NONE" / "b0001" / "entry.json"));
  const std::string refused =
      stop_of(copied, std::array<double, 5>{0.2, 0.05, 90.0, 0.0, 0.0}, "refused");
  INFO(refused);
  CHECK(refused.find("IDENTIFICATION v2 STOP in the wiring (package P6): 1 rows of the "
                     "checked index are refused at the read") != std::string::npos);
}

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 preflight THE LATER PASSES of one output: a pass equal to the first "
    "by digest writes nothing; one whose owner list moved writes its own in its pass "
    "directory; the first pass's files stay (P6-R96 Q5; review MINOR-3)",
    "[identificationv2][Serial][Parallel]")
{
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  const auto out = temp_dir / "passes";
  std::vector<std::filesystem::path> seen;
  const auto next_pass = [&]()  // the pass directory the last call made
  {
    std::filesystem::path made;
    for (const auto &e :
         std::filesystem::directory_iterator(out / "diagnostics" / "identification-v2"))
    {
      if (std::find(seen.begin(), seen.end(), e.path()) == seen.end())
      {
        made = e.path();
      }
    }
    seen.push_back(made);
    return made;
  };
  const bool root = Mpi::Root(MPI_COMM_WORLD);  // the root writes the files
  const auto first = out / "identification-v2-preflight";
  SeamPass("M1", 3.8, out, profile, true);
  const auto pass1 = root ? next_pass() : std::filesystem::path();
  const std::string owners = root ? BytesIn(first / "owners.npz") : std::string();
  SeamPass("M1", 3.8, out, profile, true);  // the same input: equal by digest
  const auto pass2 = root ? next_pass() : std::filesystem::path();
  SeamPass("M8", 3.8, out, profile, true);  // another mesh: its owner list moved
  const auto pass3 = root ? next_pass() : std::filesystem::path();
  if (!root)
  {
    return;
  }
  CHECK(!std::filesystem::exists(pass1 / "identification-v2-preflight"));
  CHECK(!std::filesystem::exists(pass2 / "identification-v2-preflight"));
  REQUIRE(std::filesystem::is_regular_file(pass3 / "identification-v2-preflight" /
                                           "owners.npz"));
  CHECK(BytesIn(pass3 / "identification-v2-preflight" / "owners.npz") != owners);
  CHECK(BytesIn(first / "owners.npz") == owners);
  CHECK(std::filesystem::is_regular_file(pass2 / "station-record" / "header.json"));
}

TEST_CASE(
    "IdentificationV2 preflight A CUT OFF THE LAYERS: a cut whose own or facing z is no "
    "layer's is an owner without a problem, counted OFF-LAYER, never a stop; a "
    "STATION-CHECK owner counts as such first (rulings P5-R41, P6-R118)",
    "[identificationv2][Serial]")
{
  EdgeClassification classification;
  SplitStageInput sp;
  sp.classification = &classification;
  sp.layer_z = {0.0, 1.0};
  SplitStageResult sr;
  sr.owners.list.tier = {split::kTierWindow, split::kTierWindow, split::kTierWindow};
  sr.owners.list.flags = {0, 0, split::kOwnerStationCheck};
  // Row 0 its own z between the layers; row 1 its facing z; row 2 off too, STATION-CHECK.
  for (const auto &[z0, zf] : {std::pair{0.5, std::numeric_limits<double>::quiet_NaN()},
                               std::pair{0.0, 0.25}, std::pair{0.75, 1.0}})
  {
    split::CutProblem cp;
    cp.owner = static_cast<std::int64_t>(sr.problems.size());
    cp.z0 = z0;
    cp.zf = zf;
    sr.problems.push_back(cp);
  }
  StatementStageResult statement;
  DeviceStageResult device;
  BoundaryTriangles gathered;
  PreflightStageInput in;
  in.split = &sp;
  in.result = &sr;
  in.statement = &statement;
  in.device = &device;
  in.gathered = &gathered;
  in.permittivity = [](int) { return std::array<double, 3>{1.0, 1.0, 1.0}; };
  in.profile = std::array<double, 5>{0.2, 0.05, 90.0, 0.0, 0.0};
  in.length_unit = "um";
  in.R = 1.0;
  in.R_um = 1.9;
  PreflightStageResult r;
  REQUIRE_NOTHROW(RunPreflightStage(in, r));
  CHECK(r.problems.empty());
  CHECK(r.counts.off_layer == 2);
  CHECK(r.counts.owners.outcome[static_cast<std::size_t>(OwnerOutcome::kStationCheck)] ==
        1);
  CHECK(r.owner_fate ==
        std::vector<std::int8_t>{kFateOffLayer, kFateOffLayer,
                                 static_cast<std::int8_t>(OwnerOutcome::kStationCheck)});
  CHECK(PreflightStageLine(r, "nothing").find("OFF-LAYER 2") != std::string::npos);
}

TEST_CASE(
    "IdentificationV2 preflight A CORNER CUT's MEMBER BY THE CUT's OWN KEY: a corner "
    "member the split stage forms no cut for (its owner OFF-PLANE or "
    "METAL-SIDE-UNDECIDED) is skipped, its owner without a problem and counted by its "
    "word; the others keep their own members, never shifted (ruling P6-R126; P5-R41, "
    "R42)",
    "[identificationv2][Serial]")
{
  // Three corner members, one a chain, each of member id 0 (a member id is its chain's):
  // chain 0's of no sub-cluster (NO-SUB-CLUSTER), chain 1's the middle one, chain 2's of
  // one sub-cluster, its cut off the layers (OFF-LAYER). Taken by position past a missing
  // cut, or by its id alone, chain 2's cut would read another chain's member.
  EdgeClassification classification;
  SplitStageInput sp;
  sp.classification = &classification;
  sp.layer_z = {0.0};
  StatementStageResult statement;
  statement.chains.resize(3);
  SplitStageResult sr;
  split::OwnerList &o = sr.owners.list;
  o.tier.assign(3, split::kTierCornerMember);
  o.flags.assign(3, 0);
  o.span_off = {0, 1, 2, 3};
  o.span_chain = {0, 1, 2};
  o.span_xi0.assign(3, 0.0);
  o.span_xi1.assign(3, 1.0);
  o.prov_off = {0, 0, 0, 0};
  for (std::int32_t c = 0; c < 3; c++)
  {
    split::SplitChain chain;
    chain.x = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
    chain.q = {0.0, 1.0};
    chain.layer = -1;  // no sheet of it
    sp.chains.push_back(chain);
    statement.chains[c].reading.clusters.resize(1);
    sp.corners.push_back({c, 0, 0.25, 0.5, 0.0, 0.0, "", false});
    split::CutProblem cp;
    cp.family = split::kFamilyCorner;
    cp.owner = c;
    cp.member = 0;
    cp.z0 = 0.5;  // no layer's
    sr.problems.push_back(cp);
  }
  statement.chains[2].reading.clusters[0].subs.resize(1);
  DeviceStageResult device;
  BoundaryTriangles gathered;
  PreflightStageInput in;
  in.split = &sp;
  in.result = &sr;
  in.statement = &statement;
  in.device = &device;
  in.gathered = &gathered;
  in.permittivity = [](int) { return std::array<double, 3>{1.0, 1.0, 1.0}; };
  in.profile = std::array<double, 5>{0.2, 0.05, 90.0, 0.0, 0.0};
  in.length_unit = "um";
  in.R = 1.0;
  in.R_um = 1.9;
  PreflightStageResult all;  // every member with its cut
  REQUIRE_NOTHROW(RunPreflightStage(in, all));
  REQUIRE(all.owner_fate ==
          std::vector<std::int8_t>{kFateNoSubCluster, kFateNoSubCluster, kFateOffLayer});
  const SplitStageResult with_all = sr;
  for (const auto &[bit, word] :
       {std::pair{split::kOwnerOffPlane, NotHanded::kOffPlane},
        std::pair{split::kOwnerMetalSideUndecided, NotHanded::kMetalSideUndecided}})
  {
    INFO("bit " << int(bit));
    sr = with_all;  // the middle member as the split stage hands it: its bit, no cut
    sr.problems.erase(sr.problems.begin() + 1);
    sr.owners.list.flags[1] |= bit;
    PreflightStageResult r;
    REQUIRE_NOTHROW(RunPreflightStage(in, r));
    CHECK(r.owner_fate ==
          std::vector<std::int8_t>{all.owner_fate[0], kFateNoProblem, all.owner_fate[2]});
    CHECK((r.counts.no_subcluster == 1 && r.counts.off_layer == 1 && r.problems.empty()));
    const HandedOwners g = HandedOwnersOf(sp, sr, r, ClaimSet{}, {});
    for (const NotHanded c : {word, NotHanded::kNoSubCluster, NotHanded::kOffLayer})
    {
      CHECK(g.not_handed[static_cast<std::size_t>(c)] == 1);
    }
    CHECK(std::accumulate(g.not_handed.begin(), g.not_handed.end(), std::int64_t{0}) == 3);
    CHECK(g.owners.empty());
    CHECK_NOTHROW(CheckLedger(g, sr.owners.list.tier));
    // MINORS 150: a T3 row with the word gives its provenance's stretches to the stations,
    // raw by it (a T2 row its held claims: none of an empty claim set here).
    CHECK(g.side_stretch.empty());
    SplitStageResult window = sr;
    window.owners.list.tier[1] = split::kTierWindow;
    window.owners.list.prov_off = {0, 0, 2, 2};
    window.owners.list.prov = {7, 9};
    const HandedOwners gw = HandedOwnersOf(sp, window, r, ClaimSet{}, {});
    CHECK((gw.side_stretch == std::map<std::int32_t, NotHanded>{{7, word}, {9, word}}));
  }
  // A cut of no owner is counted if it names a member; a cut naming none is an internal
  // contradiction (told on every rank by the stage's stop).
  PreflightStageResult r;
  sr = with_all;
  sr.problems[1].owner = -1;
  REQUIRE_NOTHROW(RunPreflightStage(in, r));
  CHECK((r.counts.no_owner == 1 && r.owner_fate[1] == kFateNoProblem));
  for (const std::int64_t owner : {std::int64_t{-1}, std::int64_t{1}})
  {
    INFO("owner " << owner);
    sr.problems[1].owner = owner;
    sr.problems[1].member = 3;
    PreflightStageResult bad;
    CHECK_THROWS_WITH(RunPreflightStage(in, bad),
                      "the preflight: a corner cut names no corner member");
  }
}

TEST_CASE(
    "IdentificationV2 preflight THE ONE WHOLE-LOOP RULE: the split's WholeSpanOf and the "
    "owner cells' partition read a span alike on its four readings (ruling P4-R43 (2))",
    "[identificationv2][Serial]")
{
  namespace ot = owners::testing;
  // Two unit-square loops (length 4). A span of equal ends is whole only in a WHOLE_LOOP
  // row; a WHOLE_LOOP row's one span is whole whatever its ends; of two, only the one of
  // equal ends. Span.whole as ReadOwnerList sets it (the flag and equal ends).
  const std::vector<owners::KeptChain> chains = {
      ot::Chain({{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {0.0, 1.0, 0.0}}, true),
      ot::Chain({{3.0, 0.0, 0.0}, {4.0, 0.0, 0.0}, {4.0, 1.0, 0.0}, {3.0, 1.0, 0.0}},
                true)};
  const auto row = [](std::int64_t id, bool whole_loop, std::vector<owners::Span> spans)
  {
    for (owners::Span &s : spans)
    {
      s.whole = whole_loop && s.t0 == s.t1;
    }
    owners::OwnerRecord o = ot::Owner(id, std::move(spans));
    o.whole_loop = whole_loop;
    return o;
  };
  const auto partition = [&](std::vector<owners::OwnerRecord> o)
  { return owners::CheckOwnerListPartition(o, chains, 1000.0); };
  // (1) no flag, one span of equal ends: not whole (a zero-length span stops the list).
  CHECK_FALSE(WholeSpanOf(0, 1, 0.0, 0.0));
  const auto one =
      partition({row(1, false, {{0, 0.0, 0.0}}), row(2, true, {{1, 0.0, 0.0}})});
  CHECK((!one.ok && one.message.find("chain 0: a zero-length span") != std::string::npos));
  // (2) the flag, one span of unequal ends: whole (its loop covered).
  CHECK(WholeSpanOf(split::kOwnerWholeLoop, 1, 0.5, 2.5));
  CHECK(partition({row(1, true, {{0, 0.5, 2.5}}), row(2, true, {{1, 0.0, 0.0}})}).ok);
  // (3), (4) the flag, two spans: the one of equal ends whole, the other not (the rest of
  // its loop another row's).
  CHECK(WholeSpanOf(split::kOwnerWholeLoop, 2, 0.0, 0.0));
  CHECK_FALSE(WholeSpanOf(split::kOwnerWholeLoop, 2, 0.0, 2.0));
  const auto two = partition(
      {row(1, true, {{0, 0.0, 0.0}, {1, 0.0, 2.0}}), row(2, false, {{1, 2.0, 0.0}})});
  INFO(two.message);
  CHECK(two.ok);
}

namespace
{

// The serving after the solve (lane idv2-wire, W6a) on a held seam: a potential of order 2
// (volts, times `volt`), a density and raw energies in Palace's units, eps 2.
ServedSolve ServeHeldSeam(HeldSeam &seam, double volt, double joule)
{
  mfem::ParMesh &mesh = *seam.mesh;
  mfem::H1_FECollection fec(2, mesh.Dimension());
  mfem::ParFiniteElementSpace fes(&mesh, &fec);
  std::vector<std::unique_ptr<mfem::ParGridFunction>> phi;
  SolvedRun run;
  // M1 holds no interface of its own: an MA and an SA entry on its metal (P4's cut keys its
  // samples by entry, the seam's own run having none).
  for (const auto type : {InterfaceDielectric::MA, InterfaceDielectric::SA})
  {
    owners::TargetEntry &e = run.entries.emplace_back();
    e.index = static_cast<int>(run.entries.size()), e.type = static_cast<int>(type);
    e.attributes = seam.iodata.boundaries.pec.attributes;
    std::sort(e.attributes.begin(), e.attributes.end());
  }
  run.density_degree = owners::DensityDegree(seam.iodata);
  run.um_per_unit = seam.iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1e6;
  run.nm_per_unit = 1000.0 * run.um_per_unit;
  run.density = [](std::int32_t e, std::size_t f, int, const Point3 &x)
  { return 1.0 + 0.25 * static_cast<double>(f) + 0.125 * e + 0.0625 * x[0]; };
  run.epsilon = [](int, mfem::DenseMatrix &eps)
  {
    eps.SetSize(3);
    eps = 0.0;
    eps(0, 0) = eps(1, 1) = eps(2, 2) = 2.0;
  };
  run.volt = volt, run.joule = joule;
  const double R_um = 1.9, R = R_um / run.um_per_unit;
  run.settings.models.t_um = kMatchingToleranceR * R_um;
  run.settings.models.length_scale = 1.0 / run.um_per_unit;
  run.settings.models.walk.tau = kInFaceToleranceOverR * R;
  run.settings.models.walk.delta_out = kDeltaOutOverR * R;
  run.settings.order = 2, run.settings.R_um = R_um;
  std::vector<SolvedPart> parts;
  for (int f = 0; f < 2; f++)
  {
    auto &p = phi.emplace_back(std::make_unique<mfem::ParGridFunction>(&fes));
    mfem::FunctionCoefficient c([f, volt](const mfem::Vector &x)
                                { return volt * (0.5 + 0.25 * x(0) - 0.125 * f * x(1)); });
    p->ProjectCoefficient(c);
    parts.push_back({p.get(), 10.0 + f, std::vector<double>(run.entries.size(), 0.0)});
    for (std::size_t e = 0; e < run.entries.size(); e++)
    {
      parts.back().raw_entry[e] = 2.0 + static_cast<double>(e) + 0.5 * f;
    }
  }
  return ServeSolvedRun(mesh, *seam.route, parts, run);
}

}  // namespace

TEST_CASE_METHOD(
    palace::test::PerRankTempDir,
    "IdentificationV2 serving THE RUN AFTER THE SOLVE on the tree's built store and on an "
    "empty index: every stage on the seam's route, nothing served raw bit for bit, the "
    "units by powers of two (lane idv2-wire, W6a)",
    "[identificationv2][Serial][Parallel]")
{
  const std::array<double, 5> profile = {0.2, 0.05, 90.0, 0.0, 0.0};
  const std::filesystem::path built = std::filesystem::path(PALACE_TEST_DATA_DIR) /
                                      "identificationv2" / "p6" / "store-built";
  // THE EMPTY INDEX (the designer's first run): the built store's index without a row.
  const auto empty = temp_dir / "store-empty";
  std::filesystem::create_directories(empty);
  {
    nlohmann::json index =
        nlohmann::json::parse(std::ifstream(built / "process-library.json"));
    index["Entries3D"] = nlohmann::json::array(),
    index["Sections"] = nlohmann::json::array();
    std::ofstream(empty / "process-library.json") << index.dump(2);
  }
  const bool root = Mpi::Root(MPI_COMM_WORLD);
  for (const auto &store : {built, empty})
  {
    INFO(store.filename().string());
    const Version4Run v4{store, StoreRunKind::kElectrostatic};
    HeldSeam seam = SeamHeld("M1", 3.8, temp_dir / store.filename(), profile, true, &v4);
    REQUIRE(seam.route != nullptr);
    // The route carries the store read's checked entry of every build, on the root alone
    // (its row's sha256: what the rows' parents and the section pass's files come from).
    CHECK(seam.route->checked.size() == seam.route->builds.size());
    CHECK((store != built || !root || !seam.route->builds.empty()));
    StoreReadOptions developer;
    developer.developer = true;
    const auto rows =
        root ? ReadStoreIndex(store, developer).rows : std::vector<StoreIndexRow>();
    for (const auto &name : seam.route->builds)
    {
      const auto row = std::find_if(rows.begin(), rows.end(),
                                    [&](const StoreIndexRow &r) { return r.name == name; });
      REQUIRE(row != rows.end());
      CHECK(seam.route->checked.at(name).sha256 == row->entry_json_sha256);
    }
    const ServedSolve one = ServeHeldSeam(seam, 1.0, 1.0);
    const ServedSolve four = ServeHeldSeam(seam, 2.0, 4.0);
    REQUIRE(one.parts.size() == (root ? 2u : 0u));
    REQUIRE(four.parts.size() == one.parts.size());
    REQUIRE(four.records.size() == one.records.size());
    // WR-R47 (2): each record's canonical owner beside the hand-over's: one a record, -1
    // exactly where the record has no OwnerList row (a section home's run), and the owner
    // cells' own geometry maps it back to the record's row.
    REQUIRE(one.owner_c.size() == one.records.size());
    const double nm =
        1000.0 * (seam.iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1e6);
    const auto geometry =
        owners::BroadcastOwnerGeometry(MPI_COMM_WORLD, seam.route->cells_input.get(), nm);
    std::size_t keyed = 0;
    for (std::size_t k = 0; k < one.records.size(); k++)
    {
      const std::int64_t c = one.owner_c[k], row = one.records[k].record.row;
      CHECK((row < 0) == (c < 0));
      CHECK((c < 0 || geometry.row.at(static_cast<std::size_t>(c)) == row));
      keyed += (c >= 0) ? 1 : 0;
    }
    INFO("records keyed by a canonical owner: " << keyed);  // the fixture's: none (raw)
    // WR-R47 (2): the stored entry beside it: named exactly where the record is served, of
    // the sections' list exactly where it is a run's.
    REQUIRE(one.stored_entry.size() == one.records.size());
    for (std::size_t k = 0; k < one.records.size(); k++)
    {
      const StoredEntryName &e = one.stored_entry[k];
      const bool section = one.records[k].run >= 0;
      CHECK(e.build.empty() == !RecordServed(one.records[k].record));
      CHECK((e.build.empty() || e.list == (section ? "Sections" : "Entries3D")));
      CHECK(e.key.empty() == e.build.empty());
    }
    std::size_t served = 0;
    for (std::size_t f = 0; f < one.parts.size(); f++)
    {
      INFO("part " << f);
      const V2Totals &a = one.parts[f].totals, &b = four.parts[f].totals;
      // THE UNITS: a potential twice as large in volts and a joule four times: every
      // energy four times, bit for bit (powers of two are exact); every share the same.
      CHECK(a.raw_total == 10.0 + f);
      CHECK(b.raw_total == 4.0 * a.raw_total);
      CHECK(b.consistent_total == 4.0 * a.consistent_total);
      CHECK(b.covered_share == a.covered_share);
      // No served piece has D on either store (version-1 entries; no entry): E_cons =
      // E_raw.
      CHECK(a.consistent_total == a.raw_total);
      for (std::size_t T = 0; T < kServedTypes; T++)
      {
        CHECK(b.raw[T] == 4.0 * a.raw[T]);
        CHECK(b.corrected[T] == 4.0 * a.corrected[T]);
        CHECK(b.near_edge[T] == 4.0 * a.near_edge[T]);
        // THE REPLACEMENT FORM, read from the records: U_T = U_T^raw - theta + served.
        double U = a.raw[T], scale = std::abs(a.raw[T]);
        for (const ServedRecord &k : one.records)
        {
          if (k.record.field.field == static_cast<std::int32_t>(f) &&
              RecordServed(k.record))
          {
            U += k.record.served[T] - k.record.thin[T];
            scale += std::abs(k.record.served[T]) + std::abs(k.record.thin[T]);
            served += (T == 0);
          }
        }
        CHECK(std::abs(U - a.corrected[T]) <= 1e-14 * scale);
        // THE COVERAGE: served + raw by cause = the near-edge energy; the raw by word.
        double by = 0.0, words = 0.0;
        for (const auto &c : a.by_cause)
        {
          by += c[T];
        }
        for (const auto &[word, w] : a.raw_by_word)
        {
          words += w[T];
        }
        CHECK(std::abs(by - a.near_edge[T]) <= 1e-14 * std::abs(a.near_edge[T]));
        CHECK(std::abs(words - a.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][T]) <=
              1e-14 * std::abs(a.near_edge[T]));
        if (store == empty)  // THE FIRST RUN: nothing served, the raw total bit for bit
        {
          CHECK(a.corrected[T] == a.raw[T]);
          CHECK(a.by_cause[static_cast<std::size_t>(ServedBy::kRaw)][T] == a.near_edge[T]);
        }
        CHECK((T == 1) == (a.near_edge[T] == 0.0));  // the cut reached both entries' faces
      }
      CHECK(four.parts[f].ma.graded == 4.0 * one.parts[f].ma.graded);
      CHECK(one.parts[f].ma.beyond == 0.0);  // no entry of either store has a record
      for (std::size_t e = 0; e < one.parts[f].check.l3_residual.size(); e++)
      {
        CHECK(one.parts[f].check.l3_residual[e] <= one.parts[f].check.l3_bar[e]);
      }
      for (std::size_t r = 0; r < one.parts[f].rows.rows.size(); r++)
      {
        CHECK(four.parts[f].rows.rows[r].corrected ==
              4.0 * one.parts[f].rows.rows[r].corrected);
      }
    }
    CHECK((store != empty || served == 0));
    Mpi::Print(MPI_COMM_WORLD,
               "W6a {}: {} owners and {} runs handed; {} records, {} served at the two "
               "parts; N_SA {:.6e} J, raw by word {}\n",
               store.filename().string(), seam.route->handover.OwnerCount(),
               seam.route->handover.RunCount(), one.records.size(), served,
               one.parts.empty() ? 0.0 : one.parts[0].totals.near_edge[0],
               one.parts.empty() ? 0 : one.parts[0].totals.raw_by_word.size());
  }
}
