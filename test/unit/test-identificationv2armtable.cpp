// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// Identification v2, package P3: the arm table as data (design note 2.2, 4; ruling P3-R5):
// the three hashes, the table as the pinned provider_r16_h.py reads it, its defaults and
// the refusals of what the map does not implement.

#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include "models/identificationv2armtable.hpp"
#include "models/surfaceresponseidentification.hpp"

using namespace palace;
using namespace palace::identv2;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::Equals;

namespace
{

using ojson = nlohmann::ordered_json;

// The embedded table as an editable json, its keys in the file's order.
ojson EmbeddedJson()
{
  const std::string_view text = EmbeddedArmTableText();
  return ojson::parse(text.begin(), text.end());
}

// The refusal ParseArmTable gives an edited table, or "" when it parses.
std::string RefusalOf(const ojson &d)
{
  try
  {
    ParseArmTable(d.dump());
  }
  catch (const std::invalid_argument &e)
  {
    return e.what();
  }
  return "";
}

// The 14 classes of arms_r18.json in the file's order and their effective arm and tail as
// the pinned file's arm_table(P13) gives them (provider_r16_h.py a37b0af06236d983 with
// PROVIDER15_ARMS = arms_r18.json, run once in the code lane idv2-p3c, REPORT step 5).
struct KnownClass
{
  const char *name;
  ArmKind kind;
  double par;
  bool convex;
  double arm;
  std::optional<double> tail;
  const char *status;
  double effective_arm;
  std::optional<double> effective_tail;
};
const std::vector<KnownClass> kKnownClasses = {
    {"F05x", ArmKind::F, 0.5, true, 8.0, 12.5, "PROVEN", 8.0, 12.5},
    {"F1x", ArmKind::F, 1.0, true, 7.5, 11.5, "PROVEN", 7.5, 11.5},
    {"F2x", ArmKind::F, 2.0, true, 7.0, 11.0, "PROVEN", 7.0, 11.0},
    {"U2x", ArmKind::U, 2.0, true, 5.5, 7.5, "PROVEN", 5.5, 7.5},
    {"V120c", ArmKind::V, 120.0, false, 5.0, std::nullopt, "PROVISIONAL", 6.5,
     std::nullopt},
    {"V135x", ArmKind::V, 135.0, true, 10.5, 15.5, "PROVEN", 10.5, 15.5},
    {"V30c", ArmKind::V, 30.0, false, 4.5, 6.5, "PROVEN", 4.5, 6.5},
    {"V30x", ArmKind::V, 30.0, true, 4.5, 7.0, "PROVEN", 4.5, 7.0},
    {"V45c", ArmKind::V, 45.0, false, 5.5, 9.5, "PROVEN", 5.5, 9.5},
    {"V45x", ArmKind::V, 45.0, true, 6.0, 9.0, "PROVEN", 6.0, 9.0},
    {"V60x", ArmKind::V, 60.0, true, 7.0, 10.5, "PROVEN", 7.0, 10.5},
    {"V67c", ArmKind::V, 67.5, false, 6.5, std::nullopt, "PROVEN", 6.5, std::nullopt},
    {"V90c", ArmKind::V, 90.0, false, 5.5, std::nullopt, "PROVEN", 6.5, std::nullopt},
    {"V90x", ArmKind::V, 90.0, true, 8.5, 14.0, "PROVEN", 8.5, 14.0}};

}  // namespace

TEST_CASE(
    "IdentificationV2 arm table: the three hashes are equal and an edit stops by name",
    "[identificationv2][Serial]")
{
  // The embedded text, the statement's constant and the build's sha256 of the repository
  // file (palace/models/identificationv2_arms_r18.json = arms_r18.json, 63,800 bytes).
  const std::string text(EmbeddedArmTableText());
  CHECK(text.size() == 63800);
  CHECK(Sha256Hex(text) == kArmTableSha256);
  CHECK(EmbeddedArmTableFileSha256() == kArmTableSha256);
  CHECK(kArmTableSha256 ==
        "ecf0ffc12b726950f71dc58a62589a7c8c90c451e4e15906b2e0630e25851c79");
  CHECK_NOTHROW(CheckArmTableSha256(text));
  CHECK(&StatementArmTable() == &StatementArmTable());

  // A one-byte edit of a copy, and the text as the verdict bars' embedder writes it (a
  // newline before the file's bytes): each a named stop.
  std::string edited = text;
  edited[edited.find("8.5")] = '9';
  for (const std::string &copy : {edited, "\n" + text})
  {
    const std::string got = Sha256Hex(copy).substr(0, 16);
    CHECK_THROWS_WITH(CheckArmTableSha256(copy),
                      Equals("identification v2: arm table sha256 " + got +
                             " is not the statement's ecf0ffc12b726950"));
  }
}

TEST_CASE("IdentificationV2 arm table reads as the pinned provider file reads it",
          "[identificationv2][Serial]")
{
  const ArmTable &t = StatementArmTable();
  REQUIRE(t.classes.size() == kKnownClasses.size());
  for (std::size_t i = 0; i < kKnownClasses.size(); i++)
  {
    const KnownClass &k = kKnownClasses[i];
    const ArmClass &c = t.classes[i];
    INFO("class " << k.name);
    CHECK(c.name == k.name);
    CHECK(c.kind == k.kind);
    CHECK(c.par == k.par);
    CHECK(c.convex == k.convex);
    CHECK(c.arm == k.arm);
    CHECK(c.tail == k.tail);
    CHECK(c.status == k.status);
    CHECK(c.effective_arm == k.effective_arm);
    CHECK(c.effective_tail == k.effective_tail);
    CHECK(t.Find(k.name) == &c);
  }
  CHECK(t.Find("V67x") == nullptr);
  // UNMEASURED_R and PB_CAP_R (design note 4.2): 10.5 R (V135x) and (10.5 - 2) + 4.5 R.
  CHECK(t.unmeasured_R == 10.5);
  CHECK(t.pb_cap_R == 13.0);
  CHECK(ArmTableStampLine(t) == "identification v2: arm table arms_r18 sha256 "
                                "ecf0ffc12b726950, 14 classes, way arm, rules env2");
  // The keys the map reads beside the classes (design note 4.1).
  REQUIRE(t.facing.size() == 1);
  const FacingEntry &f = t.facing[0];
  CHECK((f.kind == "V" && f.deg == 90.0 && f.tol == 5.0 && f.convex && f.g_lo == 1.5 &&
         f.g_hi == 3.0 && !f.r));
  REQUIRE(t.window_classes.size() == 1);
  const WindowClass &w = t.window_classes[0];
  CHECK((w.kind == "V" && !w.convex && w.lo == 125.0 && w.hi == 360.0));
  REQUIRE(t.class_edges.size() == 2);
  for (std::size_t i = 0; i < 2; i++)
  {
    const ClassEdge &e = t.class_edges[i];
    CHECK((e.kind == "V" && !e.convex && e.deg == (i == 0 ? 95.0 : 125.0) &&
           e.band_deg == 2.0));
  }
  const std::vector<std::string> cls = {"V30c", "V30x", "V45c", "V90x", "V135x",
                                        "F05x", "F1x",  "F2x",  "V90c", "V120c"};
  const std::vector<double> lo = {0.0, 0.0, 30.0, 60.0, 90.0, 0.0, 0.0, 0.0, 67.5, 90.0};
  const std::vector<double> hi = {30.0, 30.0, 45.0, 90.0, 135.0,
                                  95.0, 95.0, 95.0, 90.0, 120.0};
  REQUIRE(t.brackets.size() == cls.size());
  for (std::size_t i = 0; i < cls.size(); i++)
  {
    const ArmBracket &b = t.brackets[i];
    CHECK((b.cls == cls[i] && b.kind == cls[i].substr(0, 1) && b.lo == lo[i] &&
           b.hi == hi[i]));
    CHECK(b.convex == (cls[i].back() == 'x'));
  }
  CHECK(t.compound_proven == std::vector<std::string>{"V30c+V30x"});
  // The mesh-dependent region: 'scope_limit_r16' (R16.B-4) shadows 'scope_limit_r10'.
  const ScopeLimit &s = t.scope_limit;
  CHECK(s.form == ScopeLimit::Form::kPerAngle);
  CHECK(s.deg ==
        std::vector<double>{95, 100, 105, 110, 115, 120, 125, 130, 135, 140, 145, 150});
  CHECK(s.r_max_R == std::vector<double>{1.927, 1.75, 1.597, 1.466, 1.351, 1.25, 1.161,
                                         1.082, 1.6, 1.2, 1.4, 1.2});
  CHECK(s.band);
}

TEST_CASE("IdentificationV2 arm table refuses what the map does not implement",
          "[identificationv2][Serial]")
{
  const std::string refused = "identification v2: arm table refused: ";
  const ojson d0 = EmbeddedJson();
  CHECK(RefusalOf(d0) == "");
  // R14.B-2's net turn (not ported): refused when true; false is the file's default.
  ojson d = d0;
  d["net_turn"] = true;
  CHECK(RefusalOf(d) ==
        refused +
            "'net_turn' is true: R14.B-2's composition of compound arms is not ported");
  d["net_turn"] = false;
  CHECK(RefusalOf(d) == "");
  // A class of an unknown kind, without a field, or of a field's wrong type; no class.
  d = d0;
  d["classes"]["V90x"]["kind"] = "W";
  CHECK(RefusalOf(d) == refused + "class V90x is of kind 'W', not V, F or U");
  for (const std::string field : {"kind", "par", "convex", "arm", "tail", "status"})
  {
    d = d0;
    d["classes"]["V90x"].erase(field);
    CHECK(RefusalOf(d) == refused + "class V90x has no '" + field + "'");
  }
  d = d0;
  d["classes"]["V90x"]["arm"] = "8.5";
  CHECK(RefusalOf(d) == refused + "class V90x's 'arm' is not a number");
  d = d0;
  d["classes"] = ojson::object();
  CHECK(RefusalOf(d) == refused + "the table has no class");
  d.erase("classes");
  CHECK(RefusalOf(d) == refused + "the table has no class");
  CHECK(RefusalOf(ojson::array({1})) == refused + "its text is not a json object");
  CHECK_THROWS_WITH(ParseArmTable("{"),
                    ContainsSubstring(refused + "its text is not json"));
  // An entry without one of its fields (facing's r only for a kind other than V).
  d = d0;
  d["facing"][0].erase("g_hi");
  CHECK(RefusalOf(d) == refused + "a 'facing' entry has no 'g_hi'");
  d = d0;
  d["facing"][0]["kind"] = "F";
  CHECK(RefusalOf(d) == refused + "a 'facing' entry has no 'r'");
  d["facing"][0]["r"] = 1.0;
  CHECK(RefusalOf(d) == "");
  d = d0;
  d["brackets"][3].erase("cls");
  CHECK(RefusalOf(d) == refused + "a 'brackets' entry has no 'cls'");
  d = d0;
  d["window_classes"][0].erase("hi");
  CHECK(RefusalOf(d) == refused + "a 'window_classes' entry has no 'hi'");
  d = d0;
  d["class_edges"][1].erase("band_deg");
  CHECK(RefusalOf(d) == refused + "a 'class_edges' entry has no 'band_deg'");
  d = d0;
  d["class_edges"] = 3;
  CHECK(RefusalOf(d) == refused + "'class_edges' is not a list of objects");
  d = d0;
  d["compound_proven"] = ojson::array({1});
  CHECK(RefusalOf(d) == refused + "'compound_proven' is not a list of names");
  // A mesh-dependent region of the wrong form: a bound missing, two equal angles, one
  // angle.
  const std::string grid = refused + "the region scope_limit_r16 needs an ascending 'deg' "
                                     "of two angles or more and one 'r_max_R' each";
  d = d0;
  d["scope_limit_r16"]["r_max_R"].erase(0);
  CHECK(RefusalOf(d) == grid);
  d = d0;
  d["scope_limit_r16"]["deg"][0] = 100;
  CHECK(RefusalOf(d) == grid);
  d = d0;
  d["scope_limit_r16"]["deg"] = ojson::array({95});
  d["scope_limit_r16"]["r_max_R"] = ojson::array({1.927});
  CHECK(RefusalOf(d) == grid);
  d = d0;
  d["scope_limit_r16"].erase("deg");
  CHECK(RefusalOf(d) == refused + "the region scope_limit_r16's 'r_max_R' is not a number");
}

TEST_CASE("IdentificationV2 arm table takes the file's defaults and forms",
          "[identificationv2][Serial]")
{
  const ojson d0 = EmbeddedJson();
  // d.get('facing', the default of load_arms): absent -> that default; [] -> no entry.
  ojson d = d0;
  d.erase("facing");
  ArmTable t = ParseArmTable(d.dump());
  REQUIRE(t.facing.size() == 1);
  const FacingEntry &f = t.facing[0];
  CHECK((f.kind == "V" && f.deg == 90.0 && f.tol == 5.0 && f.convex && f.g_lo == 1.5 &&
         f.g_hi == 3.0 && !f.r));
  d["facing"] = ojson::array();
  CHECK(ParseArmTable(d.dump()).facing.empty());
  // brackets, window_classes, class_edges and compound_proven absent: none of each.
  d = d0;
  for (const std::string key :
       {"brackets", "window_classes", "class_edges", "compound_proven"})
  {
    d.erase(key);
  }
  t = ParseArmTable(d.dump());
  CHECK((t.brackets.empty() && t.window_classes.empty() && t.class_edges.empty() &&
         t.compound_proven.empty()));
  // SCOPE_LIMIT15 = r16 or r10: an empty or absent r16 falls to r10's one bound (no band
  // key there); neither: no region.
  d = d0;
  d["scope_limit_r16"] = ojson::object();
  t = ParseArmTable(d.dump());
  const ScopeLimit &s = t.scope_limit;
  CHECK(s.form == ScopeLimit::Form::kSingle);
  CHECK((s.r_max_R == std::vector<double>{0.975} && s.deg_lo == 95.0 && s.deg_hi == 145.0 &&
         !s.band && s.deg.empty()));
  d.erase("scope_limit_r16");
  CHECK(ParseArmTable(d.dump()).scope_limit.form == ScopeLimit::Form::kSingle);
  d.erase("scope_limit_r10");
  CHECK(ParseArmTable(d.dump()).scope_limit.form == ScopeLimit::Form::kNone);
  // arm_table's rule on edited arms: a class takes the largest arm of the classes of its
  // kind and sign that are not more severe (a vertex of no larger angle, a fillet of no
  // smaller radius), and no tail when one of theirs has none; UNMEASURED_R the largest arm.
  d = d0;
  d["classes"]["V67c"]["arm"] = 7.0;
  d["classes"]["F2x"]["arm"] = 9.0;
  d["classes"]["V30x"]["tail"] = nullptr;
  d["classes"]["V135x"]["arm"] = 11.0;
  t = ParseArmTable(d.dump());
  auto arm = [&t](const char *name) { return t.Find(name)->effective_arm; };
  auto tail = [&t](const char *name) { return t.Find(name)->effective_tail; };
  CHECK((arm("V67c") == 7.0 && arm("V90c") == 7.0 && arm("V120c") == 7.0));
  CHECK((arm("V45c") == 5.5 && arm("V90x") == 8.5));
  CHECK(
      (arm("F2x") == 9.0 && arm("F1x") == 9.0 && arm("F05x") == 9.0 && arm("U2x") == 5.5));
  CHECK((!tail("V30x") && !tail("V45x") && !tail("V135x") && tail("V45c") == 9.5));
  CHECK((t.unmeasured_R == 11.0 && t.pb_cap_R == 13.5));
}
