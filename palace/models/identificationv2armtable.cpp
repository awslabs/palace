// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2armtable.hpp"

#include <algorithm>
#include <functional>
#include <stdexcept>
#include <utility>
#include <nlohmann/json.hpp>
#include "embedded_identificationv2_arms.hpp"

namespace palace
{

// The product's Sha256Hex (models/surfaceresponseidentification.hpp, KEEP), declared here
// so that this array unit stays free of the MFEM headers that header brings.
std::string Sha256Hex(const std::string &text);

}  // namespace palace

namespace palace::identv2
{

const std::string_view kArmTableSha256 =
    "ecf0ffc12b726950f71dc58a62589a7c8c90c451e4e15906b2e0630e25851c79";

namespace
{

// The file's order of keys is kept (Python's dict of json.load).
using json = nlohmann::ordered_json;

[[noreturn]] void Refuse(const std::string &what)
{
  throw std::invalid_argument("identification v2: arm table refused: " + what);
}

// The member key of the object o, refused by name when absent (the file's KeyError).
const json &Field(const json &o, const char *key, const std::string &where)
{
  if (!o.is_object() || !o.contains(key))
  {
    Refuse(where + " has no '" + key + "'");
  }
  return o.at(key);
}

double Number(const json &o, const char *key, const std::string &where)
{
  const json &v = Field(o, key, where);
  if (!v.is_number())
  {
    Refuse(where + "'s '" + key + "' is not a number");
  }
  return v.get<double>();
}

bool Boolean(const json &o, const char *key, const std::string &where)
{
  const json &v = Field(o, key, where);
  if (!v.is_boolean())
  {
    Refuse(where + "'s '" + key + "' is not true or false");
  }
  return v.get<bool>();
}

std::string String(const json &o, const char *key, const std::string &where)
{
  const json &v = Field(o, key, where);
  if (!v.is_string())
  {
    Refuse(where + "'s '" + key + "' is not a string");
  }
  return v.get<std::string>();
}

// Python's truth of a json value (bool(x) of json.load's object).
bool Truthy(const json &v)
{
  if (v.is_boolean())
  {
    return v.get<bool>();
  }
  if (v.is_number())
  {
    return v.get<double>() != 0.0;
  }
  if (v.is_string())
  {
    return !v.get_ref<const std::string &>().empty();
  }
  return !(v.is_null() || v.empty());
}

ArmKind KindOf(const json &c, const std::string &where)
{
  const std::string kind = String(c, "kind", where);
  if (kind == "V")
  {
    return ArmKind::V;
  }
  if (kind == "F")
  {
    return ArmKind::F;
  }
  if (kind != "U")
  {
    Refuse(where + " is of kind '" + kind + "', not V, F or U");
  }
  return ArmKind::U;
}

// A class of 'classes' [provider_r16_h.py load_arms]: kind, par, convex, the WAY 'arm', the
// tail (json null = the file's None) and the status.
ArmClass ParseClass(const std::string &name, const json &c)
{
  const std::string where = "class " + name;
  ArmClass a;
  a.name = name;
  a.kind = KindOf(c, where);
  a.par = Number(c, "par", where);
  a.convex = Boolean(c, "convex", where);
  a.arm = Number(c, "arm", where);
  if (!Field(c, "tail", where).is_null())
  {
    a.tail = Number(c, "tail", where);
  }
  a.status = String(c, "status", where);
  return a;
}

// arm_table [provider_r16_h.py]: per class the largest arm, and the largest tail unless one
// is None, over the classes of its kind and sign with par <= its own (a vertex) or >= its
// own (a fillet or U-turn), in the file's order (Python's max keeps the first of equals).
void SetEffective(std::vector<ArmClass> &classes)
{
  for (ArmClass &c : classes)
  {
    std::optional<double> arm, tail;
    bool tail_none = false;
    for (const ArmClass &v : classes)
    {
      if (v.kind != c.kind || v.convex != c.convex ||
          !(c.kind == ArmKind::V ? v.par <= c.par : v.par >= c.par))
      {
        continue;
      }
      arm = arm ? std::max(*arm, v.arm) : v.arm;
      tail_none = tail_none || !v.tail;
      tail = !v.tail ? tail : (tail ? std::max(*tail, *v.tail) : *v.tail);
    }
    c.effective_arm = *arm;  // c itself is among them
    c.effective_tail = tail_none ? std::nullopt : tail;
  }
}

// The entries of a list key of the table (absent: none), each an object.
const json &Entries(const json &d, const char *key)
{
  static const json none = json::array();
  if (!d.contains(key))
  {
    return none;
  }
  const json &v = d.at(key);
  if (!v.is_array() ||
      !std::all_of(v.begin(), v.end(), [](const json &e) { return e.is_object(); }))
  {
    Refuse(std::string("'") + key + "' is not a list of objects");
  }
  return v;
}

FacingEntry ParseFacing(const json &f)
{
  const std::string where = "a 'facing' entry";
  FacingEntry e{String(f, "kind", where),
                Number(f, "deg", where),
                Number(f, "tol", where),
                Boolean(f, "convex", where),
                Number(f, "g_lo", where),
                Number(f, "g_hi", where),
                std::nullopt};
  if (e.kind != "V")
  {
    e.r = Number(f, "r", where);
  }
  return e;
}

ArmBracket ParseBracket(const json &b)
{
  const std::string where = "a 'brackets' entry";
  return {String(b, "cls", where), String(b, "kind", where), Boolean(b, "convex", where),
          Number(b, "lo", where), Number(b, "hi", where)};
}

WindowClass ParseWindowClass(const json &w)
{
  const std::string where = "a 'window_classes' entry";
  return {String(w, "kind", where), Boolean(w, "convex", where), Number(w, "lo", where),
          Number(w, "hi", where)};
}

ClassEdge ParseClassEdge(const json &e)
{
  const std::string where = "a 'class_edges' entry";
  return {String(e, "kind", where), Boolean(e, "convex", where), Number(e, "deg", where),
          Number(e, "band_deg", where)};
}

std::vector<double> Numbers(const json &o, const char *key, const std::string &where)
{
  const json &v = Field(o, key, where);
  if (!v.is_array() ||
      !std::all_of(v.begin(), v.end(), [](const json &e) { return e.is_number(); }))
  {
    Refuse(where + "'s '" + key + "' is not a list of numbers");
  }
  std::vector<double> x;
  for (const json &e : v)
  {
    x.push_back(e.get<double>());
  }
  return x;
}

// SCOPE_LIMIT15 = d.get('scope_limit_r16') or d.get('scope_limit_r10') [provider_r16_h.py]:
// mesh_dependent reads a 'deg' grid when the region has one (searchsorted over it and the
// bounds at k, k + 1: an ascending grid of two angles or more, one bound each), else one
// bound r_max_R in [deg_lo, deg_hi]; the band is read where the map sets mesh_dep.
ScopeLimit ParseScopeLimit(const json &d)
{
  ScopeLimit s;
  const char *key = "scope_limit_r16";
  if (!d.contains(key) || !Truthy(d.at(key)))
  {
    key = "scope_limit_r10";
  }
  if (!d.contains(key) || !Truthy(d.at(key)))
  {
    return s;
  }
  const json &lim = d.at(key);
  const std::string where = std::string("the region ") + key;
  if (!lim.is_object())
  {
    Refuse(where + " is not an object");
  }
  s.band = lim.contains("band") && Truthy(lim.at("band"));
  if (!lim.contains("deg"))
  {
    s.form = ScopeLimit::Form::kSingle;
    s.r_max_R = {Number(lim, "r_max_R", where)};
    s.deg_lo = Number(lim, "deg_lo", where);
    s.deg_hi = Number(lim, "deg_hi", where);
    return s;
  }
  s.form = ScopeLimit::Form::kPerAngle;
  s.deg = Numbers(lim, "deg", where);
  s.r_max_R = Numbers(lim, "r_max_R", where);
  if (s.deg.size() < 2 || s.r_max_R.size() != s.deg.size() ||
      std::adjacent_find(s.deg.begin(), s.deg.end(), std::greater_equal<>()) != s.deg.end())
  {
    Refuse(where +
           " needs an ascending 'deg' of two angles or more and one 'r_max_R' each");
  }
  return s;
}

}  // namespace

ArmTable ParseArmTable(std::string_view text)
{
  json d;
  try
  {
    d = json::parse(text.begin(), text.end());
  }
  catch (const json::parse_error &e)
  {
    Refuse(std::string("its text is not json (") + e.what() + ")");
  }
  if (!d.is_object())
  {
    Refuse("its text is not a json object");
  }
  if (d.contains("net_turn") && Truthy(d.at("net_turn")))
  {
    Refuse("'net_turn' is true: R14.B-2's composition of compound arms is not ported");
  }
  if (!d.contains("classes") || !d.at("classes").is_object() || d.at("classes").empty())
  {
    Refuse("the table has no class");
  }
  const json &classes = d.at("classes");
  ArmTable t;
  for (auto c = classes.begin(); c != classes.end(); ++c)
  {
    t.classes.push_back(ParseClass(c.key(), c.value()));
  }
  SetEffective(t.classes);
  // UNMEASURED_R = max(v[3] for v in ARMS13.values()); PB_CAP_R = (UNMEASURED_R - 2.0)
  // + 4.5.
  t.unmeasured_R =
      std::max_element(t.classes.begin(), t.classes.end(),
                       [](const ArmClass &a, const ArmClass &b) { return a.arm < b.arm; })
          ->arm;
  t.pb_cap_R = (t.unmeasured_R - 2.0) + 4.5;
  // d.get('facing', [the file's default of load_arms]).
  if (!d.contains("facing"))
  {
    t.facing = {FacingEntry{"V", 90.0, 5.0, true, 1.5, 3.0, std::nullopt}};
  }
  for (const json &f : Entries(d, "facing"))
  {
    t.facing.push_back(ParseFacing(f));
  }
  for (const json &b : Entries(d, "brackets"))
  {
    t.brackets.push_back(ParseBracket(b));
  }
  for (const json &w : Entries(d, "window_classes"))
  {
    t.window_classes.push_back(ParseWindowClass(w));
  }
  for (const json &e : Entries(d, "class_edges"))
  {
    t.class_edges.push_back(ParseClassEdge(e));
  }
  const json &comp =
      d.contains("compound_proven") ? d.at("compound_proven") : json::array();
  if (!comp.is_array() ||
      !std::all_of(comp.begin(), comp.end(), [](const json &e) { return e.is_string(); }))
  {
    Refuse("'compound_proven' is not a list of names");
  }
  for (const json &e : comp)
  {
    t.compound_proven.push_back(e.get<std::string>());
  }
  t.scope_limit = ParseScopeLimit(d);
  return t;
}

const ArmClass *ArmTable::Find(std::string_view name) const
{
  const auto c = std::find_if(classes.begin(), classes.end(),
                              [name](const ArmClass &a) { return a.name == name; });
  return c == classes.end() ? nullptr : &*c;
}

void CheckArmTableSha256(std::string_view text)
{
  const std::string got = Sha256Hex(std::string(text));
  if (got != kArmTableSha256)
  {
    throw std::runtime_error("identification v2: arm table sha256 " + got.substr(0, 16) +
                             " is not the statement's " +
                             std::string(kArmTableSha256.substr(0, 16)));
  }
}

std::string_view EmbeddedArmTableText()
{
  return embedded::kArmTableText;
}

std::string_view EmbeddedArmTableFileSha256()
{
  return embedded::kArmTableFileSha256;
}

const ArmTable &StatementArmTable()
{
  static const ArmTable table = []
  {
    CheckArmTableSha256(EmbeddedArmTableText());
    return ParseArmTable(EmbeddedArmTableText());
  }();
  return table;
}

std::string ArmTableStampLine(const ArmTable &table)
{
  // The statement's table, WAY and rules (PROVIDER15_ARMS, _WAY, _RULES of the file,
  // fixed).
  return "identification v2: arm table arms_r18 sha256 " +
         std::string(kArmTableSha256.substr(0, 16)) + ", " +
         std::to_string(table.classes.size()) + " classes, way arm, rules env2";
}

}  // namespace palace::identv2
