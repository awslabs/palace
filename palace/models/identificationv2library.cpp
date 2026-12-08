// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2library.hpp"

#include <array>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <fmt/format.h>
#include <nlohmann/json.hpp>

namespace palace::identv2
{

namespace
{

namespace fs = std::filesystem;

// A STOP row of the load check (the form of the check's own rows: the quantity, the entry,
// what the product holds, what the library holds, exact).
LibraryCheckRow StopRow(std::string quantity, const std::string &library,
                        std::string product_value, std::string library_value)
{
  LibraryCheckRow row;
  row.kind = LibraryCheckRow::Kind::STOP;
  row.quantity = std::move(quantity);
  row.entry = "Library \"" + library + "\"";
  row.config_value = std::move(product_value);
  row.library_value = std::move(library_value);
  row.tolerance = "exact";
  return row;
}

}  // namespace

std::vector<LibraryCheckRow> Version4IndexRows(const StoreIndex &index,
                                               const std::string &library)
{
  std::vector<LibraryCheckRow> rows;
  if (index.refusal)
  {
    return rows;
  }
  const auto &idx = index.fields;
  // Each field as the reader's strict spec typed it (R1): MatchingTolerance a number,
  // RuleVersion, MetalLaw and CrackForm strings, CurvatureTolerance a number or null.
  const auto &t = idx.at("MatchingTolerance");
  if (t.get<double>() != kMatchingToleranceR)
  {
    rows.push_back(StopRow(
        "matching tolerance", library,
        fmt::format("the product's t = {} R (a rule constant)", kMatchingToleranceR),
        t.dump() + " (MatchingTolerance)"));
  }
  const auto &rule = idx.at("RuleVersion");
  if (rule.get<std::string>() != kRuleVersion)
  {
    rows.push_back(StopRow("rule version", library,
                           "the product's \"" + std::string(kRuleVersion) + "\"",
                           rule.dump() + " (RuleVersion)"));
  }
  const auto &law = idx.at("MetalLaw"), &crack = idx.at("CrackForm");
  if (law.get<std::string>() != kVersion4MetalLaw ||
      crack.get<std::string>() != kVersion4CrackForm)
  {
    rows.push_back(StopRow("metal law of a Version-4 library", library,
                           "\"" + std::string(kVersion4MetalLaw) +
                               "\" built, crack form \"" + std::string(kVersion4CrackForm) +
                               "\"",
                           law.dump() + " (MetalLaw), " + crack.dump() + " (CrackForm)"));
  }
  const auto &curvature = idx.at("CurvatureTolerance");
  if (!curvature.is_null())
  {
    rows.push_back(StopRow("curvature tolerance", library,
                           "null (the section builder's curvature clause)",
                           curvature.dump() + " (CurvatureTolerance)"));
  }
  // The index's ModeCount (draft 7e, I3; ruling P6-R67): a version-2 library's one mode
  // count. The product is built for one count (kModeCount): a library of another count
  // stops the run; an index without one is a version-1 library, read as before (no row).
  if (idx.contains("ModeCount") && idx.at("ModeCount").get<std::int64_t>() != kModeCount)
  {
    rows.push_back(StopRow("mode count", library,
                           fmt::format("the product's {} (one mode count)", kModeCount),
                           idx.at("ModeCount").dump() + " (ModeCount)"));
  }
  return rows;
}

Version4LoadCheck ReadVersion4LoadCheck(
    const config::ElectrostaticSolverData::ResponseCorrectionData &request,
    double length_scale)
{
  Version4LoadCheck check;
  const fs::path path(request.library);
  if (path.filename() != kStoreIndexFileName)
  {
    check.library.name = path.stem().string();
    check.library.path = request.library;
    check.library.refusal = "a Version-4 library is read as <store>/" +
                            std::string(kStoreIndexFileName) + " (the store's index)";
    return check;
  }
  StoreReadOptions options;
  options.developer = request.developer;
  const auto index = ReadStoreIndex(path.parent_path(), options);
  check.library = StoreCheckLibrary(index, path.parent_path(), length_scale);
  check.library.path = request.library;
  check.rows = Version4IndexRows(index, request.library);
  return check;
}

namespace
{

using json = nlohmann::json;

// A form of the inner form or of an SMP failed: thrown inside this unit only.
struct InnerFormError
{
  StoreRefusal refusal;
};

[[noreturn]] void RefuseForm(const std::string &what)
{
  throw InnerFormError{{"FIELD-TYPE", what}};
}

// Python's repr of a finite binary64 (its shortest round-trip digits): fixed notation for a
// decimal exponent in [-4, 16), else d[.ddd]e+XX with at least two exponent digits.
std::string PythonFloat(double x)
{
  if (std::isnan(x))
  {
    return "NaN";
  }
  if (std::isinf(x))
  {
    return x > 0.0 ? "Infinity" : "-Infinity";
  }
  if (x == 0.0)
  {
    return std::signbit(x) ? "-0.0" : "0.0";
  }
  std::array<char, 64> buf{};
  const auto end =
      std::to_chars(buf.data(), buf.data() + buf.size(), x, std::chars_format::scientific)
          .ptr;
  const std::string text(buf.data(), end);
  const auto e_at = text.find('e');
  const bool negative = text[0] == '-';
  std::string digits;
  for (std::size_t i = negative ? 1 : 0; i < e_at; i++)
  {
    if (text[i] != '.')
    {
      digits += text[i];
    }
  }
  const int exponent = std::stoi(text.substr(e_at + 1));
  std::string out = negative ? "-" : "";
  if (exponent < -4 || exponent >= 16)
  {
    out += digits.substr(0, 1);
    if (digits.size() > 1)
    {
      out += "." + digits.substr(1);
    }
    const int magnitude = std::abs(exponent);
    out += std::string(exponent < 0 ? "e-" : "e+") + (magnitude < 10 ? "0" : "") +
           std::to_string(magnitude);
    return out;
  }
  if (exponent < 0)
  {
    return out + "0." + std::string(-exponent - 1, '0') + digits;
  }
  const auto whole = static_cast<std::size_t>(exponent) + 1;
  if (digits.size() <= whole)
  {
    return out + digits + std::string(whole - digits.size(), '0') + ".0";
  }
  return out + digits.substr(0, whole) + "." + digits.substr(whole);
}

// A JSON string as Python's json.dumps writes it (ensure_ascii: \uXXXX beyond ASCII, UTF-16
// surrogate pairs above U+FFFF).
std::string PythonString(const std::string &s)
{
  std::string out = "\"";
  const auto hex = [&](unsigned u) { out += fmt::format("\\u{:04x}", u); };
  for (std::size_t i = 0; i < s.size();)
  {
    const auto c = static_cast<unsigned char>(s[i]);
    const int n = c < 0x80 ? 1 : (c >> 5) == 0x6 ? 2 : (c >> 4) == 0xE ? 3 : 4;
    unsigned u = n == 1 ? c : n == 2 ? (c & 0x1Fu) : n == 3 ? (c & 0x0Fu) : (c & 0x07u);
    for (int k = 1; k < n && i + k < s.size(); k++)
    {
      u = (u << 6) | (static_cast<unsigned char>(s[i + k]) & 0x3Fu);
    }
    i += n;
    const std::map<unsigned, const char *> named = {
        {'"', "\\\""}, {'\\', "\\\\"}, {'\n', "\\n"}, {'\r', "\\r"},
        {'\t', "\\t"}, {'\b', "\\b"},  {'\f', "\\f"}};
    if (const auto it = named.find(u); it != named.end())
    {
      out += it->second;
    }
    else if (u < 0x20 || (u >= 0x7F && u < 0x10000))
    {
      hex(u);
    }
    else if (u >= 0x10000)
    {
      hex(0xD800 + ((u - 0x10000) >> 10));
      hex(0xDC00 + ((u - 0x10000) & 0x3FF));
    }
    else
    {
      out += static_cast<char>(u);
    }
  }
  return out + "\"";
}

// A JSON member by name, of the stated type, else FIELD-TYPE naming `where`.
const json &Member(const json &object, const char *name, const std::string &where)
{
  if (!object.is_object() || !object.contains(name))
  {
    RefuseForm(where + "." + name + " missing");
  }
  return object.at(name);
}

double Number(const json &v, const std::string &where)
{
  if (!v.is_number())
  {
    RefuseForm(where + " not a number");
  }
  return v.get<double>();
}

// A number, or null read as `null_value` (+inf, NaN: JSON has neither).
double NumberOrNull(const json &v, double null_value, const std::string &where)
{
  return v.is_null() ? null_value : Number(v, where);
}

std::int64_t Integer(const json &v, const std::string &where)
{
  if (!v.is_number_integer())
  {
    RefuseForm(where + " not an integer");
  }
  // nlohmann::json holds a positive integer as unsigned: one above a signed 64-bit
  // integer's maximum would wrap (review 1, MINOR-1); the reader's word for its rank.
  if (v.is_number_unsigned() &&
      v.get<std::uint64_t>() >
          static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max()))
  {
    RefuseForm(where + " " + v.dump() + " beyond 64 bits");
  }
  return v.get<std::int64_t>();
}

std::int32_t Int32(const json &v, const std::string &where)
{
  const auto i = Integer(v, where);
  if (i < std::numeric_limits<std::int32_t>::min() ||
      i > std::numeric_limits<std::int32_t>::max())
  {
    RefuseForm(where + " beyond 32 bits");
  }
  return static_cast<std::int32_t>(i);
}

const json &List(const json &v, const std::string &where)
{
  if (!v.is_array())
  {
    RefuseForm(where + " not a list");
  }
  return v;
}

// [[x, y], ...] appended to `out` as x, y.
void Points(const json &v, std::vector<double> &out, const std::string &where)
{
  for (const auto &p : List(v, where))
  {
    if (!p.is_array() || p.size() != 2)
    {
      RefuseForm(where + ": a point of two numbers each");
    }
    out.push_back(Number(p[0], where));
    out.push_back(Number(p[1], where));
  }
}

// The kind's code of Problem3D::kind (keys/pairs.py KINDS, the library builder's order).
std::uint8_t KindCode(const std::string &kind)
{
  static const std::array<const char *, 7> kinds = {
      "corner-single-vertex", "corner-compound",     "corner-fillet",      "window-plain",
      "window-port",          "window-facing-other", "window-junction-gap"};
  for (std::size_t k = 0; k < kinds.size(); k++)
  {
    if (kind == kinds[k])
    {
      return static_cast<std::uint8_t>(k);
    }
  }
  RefuseForm("kind \"" + kind + "\" not a 3D model kind");
}

// The problem's own fields of the inner form, the same in every reading.
constexpr std::array<const char *, 6> kSharedFields = {"lab", "cond", "maxdepth",
                                                       "own", "dz",   "cut"};
constexpr std::array<const char *, 6> kReadingFields = {"a", "b", "s", "occ", "dn", "oc"};

}  // namespace

std::string PythonJsonDumps(const nlohmann::json &value, bool compact)
{
  switch (value.type())
  {
    case json::value_t::null:
      return "null";
    case json::value_t::boolean:
      return value.get<bool>() ? "true" : "false";
    case json::value_t::number_integer:
      return std::to_string(value.get<std::int64_t>());
    case json::value_t::number_unsigned:
      return std::to_string(value.get<std::uint64_t>());
    case json::value_t::number_float:
      return PythonFloat(value.get<double>());
    case json::value_t::string:
      return PythonString(value.get<std::string>());
    case json::value_t::array:
      {
        std::string out = "[";
        for (std::size_t i = 0; i < value.size(); i++)
        {
          out += (i ? (compact ? "," : ", ") : "") + PythonJsonDumps(value[i], compact);
        }
        return out + "]";
      }
    case json::value_t::object:
      {
        std::string out = "{";
        bool first = true;
        for (const auto &[k, v] : value.items())
        {
          out += (first ? "" : (compact ? "," : ", ")) + PythonString(k) +
                 (compact ? ":" : ": ") + PythonJsonDumps(v, compact);
          first = false;
        }
        return out + "}";
      }
    default:
      throw std::invalid_argument("PythonJsonDumps: a JSON value Python does not write");
  }
}

std::optional<StoreRefusal> ReadEntryProblem3D(const nlohmann::json &entry,
                                               Problem3D &problem)
{
  try
  {
    const auto &p = Member(entry, "problem", "entry");
    const auto &readings = List(Member(p, "readings", "problem"), "problem.readings");
    const auto &frames = List(Member(p, "frames", "problem"), "problem.frames");
    if (readings.empty() || readings.size() != frames.size())
    {
      RefuseForm("problem: one frame a reading, at least one reading");
    }
    Problem3D out;
    const auto &kind = Member(entry, "kind", "entry");
    out.kind = KindCode(kind.is_string() ? kind.get<std::string>() : kind.dump());
    const auto &profile = Member(Member(entry, "stamps", "entry"), "profile", "stamps");
    const std::array<const char *, 5> names = {"MetalThickness", "OveretchDepth",
                                               "SidewallAngle", "TopRoundingRadius",
                                               "BottomRoundingRadius"};
    for (std::size_t i = 0; i < names.size(); i++)
    {
      out.profile[i] = Number(Member(profile, names[i], "stamps.profile"), names[i]);
    }
    const auto &first = readings[0];
    for (std::size_t j = 0; j < readings.size(); j++)
    {
      const auto where = "problem.readings[" + std::to_string(j) + "]";
      const auto &r = readings[j];
      if (!r.is_object() || r.size() != kSharedFields.size() + kReadingFields.size())
      {
        RefuseForm(where + ": an object of exactly the inner form's twelve fields");
      }
      for (const char *name : kReadingFields)
      {
        Member(r, name, where);
      }
      for (const char *name : kSharedFields)
      {
        if (Member(r, name, where) != Member(first, name, "problem.readings[0]"))
        {
          RefuseForm(where + "." + name + " differs from reading 0's");
        }
      }
    }
    for (const auto &v : List(first.at("lab"), "lab"))
    {
      const auto lab = Integer(v, "lab");
      out.lab.push_back(lab >= 0 && lab < 256 ? static_cast<std::uint8_t>(lab) : 255);
    }
    for (const auto &v : List(first.at("cond"), "cond"))
    {
      out.cond.push_back(Int32(v, "cond"));
    }
    for (const auto &v : List(first.at("maxdepth"), "maxdepth"))
    {
      out.maxdepth.push_back(Number(v, "maxdepth"));
    }
    for (const auto &v : List(first.at("own"), "own"))
    {
      out.own.push_back(Int32(v, "own"));
    }
    out.dz = NumberOrNull(first.at("dz"), std::numeric_limits<double>::quiet_NaN(), "dz");
    out.cut_R = Number(first.at("cut"), "cut");
    for (std::size_t j = 0; j < readings.size(); j++)
    {
      const auto &r = readings[j];
      const auto &f = frames[j];
      Reading3D rd;
      std::vector<double> O, M;
      Points(json::array({Member(f, "O", "frame")}), O, "problem.frames O");
      Points(List(Member(f, "M", "frame"), "frame M"), M, "problem.frames M");
      if (M.size() != 4)
      {
        RefuseForm("problem.frames M: two rows of two");
      }
      rd.O = {O[0], O[1]};
      rd.M = {M[0], M[1], M[2], M[3]};
      Points(r.at("a"), rd.a, "a");
      Points(r.at("b"), rd.b, "b");
      rd.s_off.push_back(0);
      for (const auto &poly : List(r.at("s"), "s"))
      {
        Points(poly, rd.s, "s");
        rd.s_off.push_back(static_cast<std::int64_t>(rd.s.size() / 2));
      }
      const auto &occ = List(r.at("occ"), "occ"), &dn = List(r.at("dn"), "dn"),
                 &oc = List(r.at("oc"), "oc");
      if (occ.size() != rd.occ.size() || dn.size() != rd.dn.size() ||
          oc.size() != rd.oc.size())
      {
        RefuseForm("occ, dn, oc: 2 x 25 values each");
      }
      for (std::size_t k = 0; k < rd.occ.size(); k++)
      {
        const auto o = Integer(occ[k], "occ");
        rd.occ[k] = static_cast<std::int8_t>(o >= -128 && o < 128 ? o : 127);
        rd.dn[k] = NumberOrNull(dn[k], std::numeric_limits<double>::infinity(), "dn");
        rd.oc[k] = Int32(oc[k], "oc");
      }
      out.readings.push_back(std::move(rd));
    }
    if (const auto check = CheckProblem3D(out); !check.empty())
    {
      RefuseForm("problem: " + check);
    }
    problem = std::move(out);
  }
  catch (const InnerFormError &e)
  {
    return e.refusal;
  }
  return std::nullopt;
}

std::optional<StoreRefusal> ReadSmpSectionProblem(const nlohmann::json &smp,
                                                  SectionProblem &section)
{
  try
  {
    const auto word = [](const json &v, const std::string &where)
    {
      if (!v.is_string())
      {
        RefuseForm(where + " not a string");
      }
      return v.get<std::string>();
    };
    std::map<std::int64_t, std::string> kinds;
    for (const auto &g : List(Member(smp, "groups", "smp"), "smp.groups"))
    {
      kinds[Integer(Member(g, "id", "smp.groups"), "id")] =
          word(Member(g, "kind", "smp.groups"), "kind");
    }
    const auto &own = List(Member(smp, "own", "smp"), "smp.own");
    const auto &facing = Member(smp, "facing", "smp");
    const auto row_of = [&](const json &r, const std::string &where)
    {
      if (!r.is_array() || r.size() != 4)
      {
        RefuseForm(where + ": an interval [x0, x1, kind, group]");
      }
      return std::make_tuple(Number(r[0], where), Number(r[1], where), word(r[2], where),
                             Int32(r[3], where));
    };
    std::optional<std::int32_t> own_group;
    for (const auto &r : own)
    {
      const auto [x0, x1, kind, group] = row_of(r, "smp.own");
      if (x0 == 0.0 && kind == "OWN" && !own_group)
      {
        own_group = group;
      }
    }
    if (!own_group)
    {
      RefuseForm("smp.own: no OWN interval at x0 = 0");
    }
    const std::map<std::string, std::uint8_t> code = {
        {"OWN", kKindOwn}, {"GROUND", kKindGround}, {"OTHER", kKindOther}};
    SectionProblem out;
    for (int j = 0; j < 2; j++)
    {
      const json none = json::array();
      const auto &rows = j == 0 ? own
                         : facing.is_null()
                             ? none
                             : List(Member(facing, "intervals", "smp.facing"), "intervals");
      for (const auto &r : rows)
      {
        const auto [x0, x1, kind, group] = row_of(r, "smp intervals");
        const auto it = kinds.find(group);
        if (it == kinds.end() || !code.count(kind) ||
            (it->second != kind && !(kind == "OWN" && group == *own_group)))
        {
          RefuseForm("an interval's kind is not its group's");
        }
        out.x0[j].push_back(x0), out.x1[j].push_back(x1);
        out.kind[j].push_back(code.at(kind)), out.group[j].push_back(group);
      }
    }
    out.disc = PythonJsonDumps(json::array(
        {Member(smp, "profile", "smp"), Member(smp, "layers", "smp"),
         Member(smp, "eps_sub", "smp"), Member(smp, "a", "smp"), Member(smp, "R", "smp")}));
    out.R = Number(smp.at("R"), "smp.R");
    out.a = Number(smp.at("a"), "smp.a");
    out.facing = !facing.is_null();
    out.g = out.facing ? Number(Member(facing, "g", "smp.facing"), "smp.facing.g")
                       : std::numeric_limits<double>::quiet_NaN();
    out.own_group = *own_group;
    out.kappa = smp.contains("kappa") ? Number(smp.at("kappa"), "smp.kappa") : 0.0;
    for (const auto &w :
         smp.contains("walls") ? List(smp.at("walls"), "smp.walls") : json::array())
    {
      if (!w.is_array() || w.size() != 4 || !w[0].is_string() ||
          (w[0] != "own" && w[0] != "facing"))
      {
        RefuseForm("smp.walls: a step [own | facing, x, side, depth]");
      }
      out.wall_sheet.push_back(w[0] == "own" ? 0 : 1);
      out.wall_x.push_back(Number(w[1], "smp.walls x"));
      const auto side = Integer(w[2], "smp.walls side");
      if (side != 1 && side != -1)
      {
        RefuseForm("smp.walls side not -1 or +1");
      }
      out.wall_side.push_back(static_cast<std::int8_t>(side));
      out.wall_depth.push_back(Number(w[3], "smp.walls depth"));
    }
    if (const auto check = CheckSectionProblem(out); !check.empty())
    {
      RefuseForm("smp: " + check);
    }
    section = std::move(out);
  }
  catch (const InnerFormError &e)
  {
    return e.refusal;
  }
  return std::nullopt;
}

Library ReadLibrary(const std::filesystem::path &store, const StoreReadOptions &options)
{
  return ReadLibrary(store, options, {});
}

Library ReadLibrary(const std::filesystem::path &store, const StoreReadOptions &options,
                    const std::map<std::string, EntryFiles> &files)
{
  Library library;
  library.index = ReadStoreIndex(store, options);
  if (library.index.refusal)
  {
    return library;
  }
  std::map<std::string, int> listed;
  for (const auto &row : library.index.rows)
  {
    listed[row.name]++;
  }
  auto json_only = options;
  json_only.json_only = true;
  for (const auto &row : library.index.rows)
  {
    // A key's served build (SCH-R22); a key the index refuses (SERVED, RANK) serves nobody.
    if (!row.served || library.index.key_refusals.count(row.key))
    {
      continue;
    }
    LibraryEntry entry;
    const auto read = files.find(row.name);
    entry.build =
        ReadStoredBuild(store, library.index, row, listed[row.name] > 1, json_only,
                        (read == files.end()) ? nullptr : &read->second);
    entry.refusal = entry.build.refusal;
    const auto &e = entry.build.entry;
    const bool section = row.family == "SECTION";
    if (!entry.refusal)
    {
      // The reader's R1 and K-RECORD have checked the record's three fields and their
      // types.
      const auto &record = e.at(section ? "smp" : "problem");
      entry.record.K = static_cast<std::uint8_t>(record.at("K").get<std::int64_t>());
      entry.record_cause = record.at("K_cause").get<std::string>();
      entry.record.w_um = record.at("K_grow").get<double>();
      entry.raised = e.at("K").get<std::int64_t>() > record.at("K").get<std::int64_t>();
      // Draft 7e: a version-2 3D entry's K record's box (R1 typed it, R10 K-BOX checked
      // it): the frame row-major, the box, and the corners in the stated order (KRecord).
      if (!section && e.at("entry_version") == 2)
      {
        const auto &M = record.at("frame_M"), &O = record.at("frame_O");
        auto &k = entry.record;
        k.frame_M = {M[0][0].get<double>(), M[0][1].get<double>(), M[1][0].get<double>(),
                     M[1][1].get<double>()};
        k.frame_O = {O[0].get<double>(), O[1].get<double>()};
        for (int j = 0; j < 4; j++)
        {
          k.box[j] = record.at("K_box")[j].get<double>();
        }
        int c = 0;
        for (const double x : {k.box[0], k.box[1]})
        {
          for (const double y : {k.box[2], k.box[3]})
          {
            k.corners[c++] = k.frame_O[0] + (x * k.frame_M[0] + y * k.frame_M[2]);
            k.corners[c++] = k.frame_O[1] + (x * k.frame_M[1] + y * k.frame_M[3]);
          }
        }
        entry.record_box = true;
      }
    }
    // Review 1, MINOR-3: a 3D entry's frame of B's form (the reader's FrameFormOk: R1 types
    // its O and M as lists alone) before the lookup places a candidate by it (its z0).
    if (!entry.refusal && !section &&
        !FrameFormOk(e.at("frame").at("O"), e.at("frame").at("M")))
    {
      entry.refusal = StoreRefusal{"FIELD-TYPE", "frame " + e.at("frame").dump()};
    }
    // A refused entry keeps its problem where the inner form reads: within t it is the
    // candidate named STAMP with its check (6.1 M4).
    if (e.is_object() && (!section || (e.contains("smp") && e.at("smp").is_object())))
    {
      const auto form = section
                            ? ReadSmpSectionProblem(e.at("smp"), entry.section.emplace())
                            : ReadEntryProblem3D(e, entry.problem.emplace());
      if (form)
      {
        entry.problem.reset(), entry.section.reset();
        entry.refusal = entry.refusal ? entry.refusal : form;
      }
    }
    if (entry.refusal)
    {
      library.refused[entry.refusal->check]++;
    }
    else if (entry.raised)
    {
      library.raised++;
    }
    library.entries.push_back(std::move(entry));
  }
  return library;
}

SheetContacts ReadCandidateContacts(const std::filesystem::path &store,
                                    const LibraryEntry &entry)
{
  return ReadSheetContacts(store, entry.build);
}

}  // namespace palace::identv2
