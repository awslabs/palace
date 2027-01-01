// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2field.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <exception>
#include <fstream>
#include <iterator>
#include <limits>
#include <numeric>
#include <regex>
#include <set>
#include <span>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <fmt/format.h>
#include "models/identificationv2maxwell.hpp"
#include "models/identificationv2sha256.hpp"
#include "models/surfaceresponseidentification.hpp"
#include "models/surfaceresponselibrarycheck.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"
#include "utils/outputfile.hpp"

namespace palace::identv2
{

namespace
{

using json = nlohmann::json;

// A check of the page failed: thrown inside this unit only, caught by the public functions.
struct RefusedError
{
  StoreRefusal refusal;
};

[[noreturn]] void Refuse(const std::string &check, const std::string &what)
{
  throw RefusedError{{check, what}};
}

// The page's interface types in their stored order (F2: Q_s<i>_<T>).
constexpr std::array<const char *, 3> kTypes = {"SA", "MS", "MA"};

// The bytes of a file; std::nullopt when it cannot be opened. path_calls (when given) gains
// one for each call by the file's path made here: its open, and where it opened its size
// (asked by npy::StreamBytes).
std::optional<std::string> FileBytes(const fs::path &path,
                                     std::int64_t *path_calls = nullptr)
{
  std::ifstream in(path, std::ios::binary);
  if (path_calls)
  {
    ++*path_calls;
  }
  if (!in)
  {
    return std::nullopt;
  }
  if (path_calls)
  {
    ++*path_calls;
  }
  return npy::StreamBytes(in, path);  // one sized read: the same bytes
}

// C2: a file that is not JSON, or holds NaN or Infinity (not JSON to this parser), is
// refused FIELD-TYPE; so is a key twice in one object at any depth (C2, SCH-R59: the tool
// of record's no_duplicate_keys), which the parser alone would read as its last value.
json ParseJson(const std::string &text, const std::string &where)
{
  std::vector<std::set<std::string>> open;  // the keys of each open object, innermost last
  std::string twice;
  const json::parser_callback_t once = [&](int, json::parse_event_t event, json &parsed)
  {
    if (event == json::parse_event_t::object_start)
    {
      open.emplace_back();
    }
    else if (event == json::parse_event_t::object_end)
    {
      open.pop_back();
    }
    else if (event == json::parse_event_t::key &&
             !open.back().insert(parsed.get<std::string>()).second && twice.empty())
    {
      twice = parsed.get<std::string>();
    }
    return true;
  };
  json d;
  try
  {
    d = json::parse(text, once);
  }
  catch (const json::exception &e)
  {
    Refuse("FIELD-TYPE",
           where + ": not JSON (" + std::string(e.what()).substr(0, 60) + ")");
  }
  if (!twice.empty())
  {
    Refuse("FIELD-TYPE", where + ": duplicate key " + json(twice).dump());
  }
  return d;
}

bool AllFinite(const std::vector<double> &values)
{
  return std::all_of(values.begin(), values.end(),
                     [](double x) { return std::isfinite(x); });
}

std::string Shape(const std::vector<std::int64_t> &shape)
{
  std::string text;
  for (const auto n : shape)
  {
    text += (text.empty() ? "" : ", ") + std::to_string(n);
  }
  return "(" + text + ")";
}

// The JSON types of a field (C4), as Python's json reads them: an int is an integer number
// (never a bool), a float a number written with a fraction or an exponent.
enum JsonKind : unsigned
{
  kInt = 1,
  kFloat = 2,
  kStr = 4,
  kBool = 8,
  kList = 16,
  kDict = 32,
  kNull = 64
};
using FieldSpec = std::vector<std::pair<const char *, unsigned>>;

bool HasKind(const json &value, unsigned kinds)
{
  return ((kinds & kInt) && value.is_number_integer()) ||
         ((kinds & kFloat) && value.is_number_float()) ||
         ((kinds & kStr) && value.is_string()) || ((kinds & kBool) && value.is_boolean()) ||
         ((kinds & kList) && value.is_array()) || ((kinds & kDict) && value.is_object()) ||
         ((kinds & kNull) && value.is_null());
}

// An integer beyond a signed 64-bit one (nlohmann::json holds a positive integer as
// unsigned): the rank, the substrate side and the reading indices are read as std::int64_t
// and compared as written; beyond it FIELD-TYPE (review MINOR-5; ruling P7-R45). Their type
// is R1's alone.
bool BeyondInt64(const json &value)
{
  return value.is_number_unsigned() &&
         value.get<std::uint64_t>() >
             static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max());
}

// C4 on one object: VERSION first (where the spec names one), then FIELD-MISSING,
// FIELD-EXTRA, FIELD-TYPE; nothing is defaulted.
void Strict(const json &d, const FieldSpec &spec, const std::string &where,
            const char *version_key = nullptr, int version = 0)
{
  if (!d.is_object())
  {
    Refuse("FIELD-TYPE", where + " is not an object");
  }
  if (version_key && d.contains(version_key) && d.at(version_key) != json(version))
  {
    Refuse("VERSION", where + " " + version_key + " = " + d.at(version_key).dump());
  }
  std::set<std::string> names;
  for (const auto &[name, kinds] : spec)
  {
    names.insert(name);
  }
  std::string missing, extra;
  for (const auto &name : names)
  {
    missing += d.contains(name) ? "" : " " + name;
  }
  for (const auto &item : d.items())
  {
    extra += names.count(item.key()) ? "" : " " + item.key();
  }
  if (!missing.empty())
  {
    Refuse("FIELD-MISSING", where + ":" + missing);
  }
  if (!extra.empty())
  {
    Refuse("FIELD-EXTRA", where + ":" + extra);
  }
  for (const auto &[name, kinds] : spec)
  {
    if (!HasKind(d.at(name), kinds))
    {
      Refuse("FIELD-TYPE", where + " " + name);
    }
  }
}

// The fields of the page (B, I3), in the reference reader's order (tools/schema2.py).
const FieldSpec kIndexSpec = {{"Version", kInt},
                              {"MatchingRadius", kFloat},
                              {"MatchingTolerance", kFloat},
                              {"Fabrication", kDict},
                              {"MetalLaw", kStr},
                              {"CrackForm", kStr},
                              {"RuleVersion", kStr},
                              {"LimitForm", kDict},
                              {"CurvatureTolerance", kFloat | kNull},
                              {"Test", kBool},
                              {"Entries3D", kList},
                              {"Sections", kList},
                              {"Changes", kList}};
const FieldSpec kFabricationSpec = {{"MetalThickness", kFloat},
                                    {"OveretchDepth", kFloat},
                                    {"SidewallAngle", kFloat},
                                    {"TopRoundingRadius", kFloat},
                                    {"BottomRoundingRadius", kFloat},
                                    {"SubstratePermittivity", kFloat},
                                    {"LengthUnit", kStr},
                                    {"InterfaceLayers", kDict}};
const FieldSpec kLayerSpec = {{"Thickness", kFloat}, {"Permittivity", kFloat}};
const FieldSpec kLimitFormSpec = {{"form", kStr}, {"exponents", kDict | kNull}};
const FieldSpec kChangeSpec = {
    {"utc", kStr}, {"key", kStr}, {"from", kStr}, {"to", kStr}, {"why", kStr}};
const FieldSpec kRow3DSpec = {
    {"key", kStr},   {"kind", kStr},    {"name", kStr},        {"entry_json_sha256", kStr},
    {"state", kStr}, {"served", kBool}, {"rank", kInt | kNull}};
const FieldSpec kRowSectionSpec = {
    {"key", kStr},   {"name", kStr},    {"entry_json_sha256", kStr},
    {"state", kStr}, {"served", kBool}, {"rank", kInt | kNull}};
const FieldSpec kEntrySpec = {{"entry_version", kInt},
                              {"family", kStr},
                              {"kind", kStr},
                              {"key", kStr},
                              {"name", kStr},
                              {"build_serial", kInt},
                              {"supersedes", kStr | kNull},
                              {"state", kStr},
                              {"flags", kList},
                              {"not_built", kDict | kNull},
                              {"converted_from", kDict | kNull},
                              {"npz_sha256", kStr | kNull},
                              {"box", kDict},
                              {"groups", kList},
                              {"rep_conductors", kList},
                              {"K", kInt},
                              {"K_cause", kStr},
                              {"slots", kInt},
                              {"owned_slots", kInt},
                              {"limit", kDict},
                              {"convergence", kDict | kNull},
                              {"stamps", kDict},
                              {"recorded", kDict},
                              {"proof", kDict},
                              {"created_utc", kStr},
                              {"rank", kInt | kNull},
                              {"box_of", kDict | kNull},
                              {"substrate_side", kInt}};

FieldSpec EntrySpec(const std::string &family)
{
  auto spec = kEntrySpec;
  if (family == "SECTION")
  {
    spec.push_back({"smp", kDict});
  }
  else
  {
    spec.insert(spec.end(), {{"frame", kDict}, {"problem", kDict | kNull}});
  }
  return spec;
}

// The not_built causes of the page (X2).
const std::set<std::string> kNotBuiltCauses = {"MESH-GATE",   "CONTENT",  "CONDUCTORS",
                                               "CONVERGENCE", "CAP",      "PROFILE",
                                               "LEG",         "OWNERSHIP"};

// B's K domain, the stored K's and its record's alike (SCH-R36): K 80 or 160, K_cause NONE
// or one of the four causes, 160 exactly when the cause is not NONE. A version-2 entry
// (draft 7e): K positive (its value against the index's ModeCount is MODE-COUNT's) and
// K_cause ONE-COUNT, its only value.
bool KDomainOk(const json &K, const std::string &cause, bool version2)
{
  static const std::set<std::string> causes = {"NONE", "JUNCTION-GAP", "OTHER-PLANE-METAL",
                                               "BOTH", "UNDECIDED"};
  if (version2)
  {
    // A JSON integer above 2^63 - 1 is positive too (the tool's Python int).
    return (K.is_number_unsigned() ? K.get<std::uint64_t>() > 0
                                   : K.get<std::int64_t>() > 0) &&
           cause == "ONE-COUNT";
  }
  return (K == 80 || K == 160) && causes.count(cause) && (K == 160) == (cause != "NONE");
}

// R1 on every nested object of B (C4) and the enumerations inside them; then the not_built
// pairing (SCH-R25) and the levels (SCH-R24: FIELD-TYPE for a level that is not a number,
// LEVELS for one not positive and finite or not strictly decreasing).
void CheckNested(const json &e)
{
  const bool section = e.at("family") == "SECTION";
  Strict(e.at("box"), {{"lo", kList}, {"hi", kList}}, "box");
  Strict(e.at("limit"),
         {{"form", kStr}, {"levels_um", kList}, {"exponents", kDict | kNull}}, "limit");
  Strict(e.at("proof"),
         {{"builder_source_sha256", kStr}, {"trace_tool", kStr}, {"trace_manifest", kDict}},
         "proof");
  if (!section)
  {
    Strict(e.at("frame"), {{"O", kList}, {"M", kList}, {"mirror", kBool}, {"z0", kFloat}},
           "frame");
  }
  if (!e.at("not_built").is_null())
  {
    Strict(e.at("not_built"),
           {{"cause", kStr}, {"chain", kList}, {"end_words", kDict}, {"node_h", kFloat}},
           "not_built");
  }
  if (!e.at("converted_from").is_null())
  {
    Strict(e.at("converted_from"), {{"lane_path", kStr}, {"sha256", kStr}},
           "converted_from");
  }
  if (!e.at("convergence").is_null())
  {
    Strict(e.at("convergence"), {{"eps_conv", kFloat}, {"r_bar", kFloat}, {"types", kDict}},
           "convergence");
  }
  if (!e.at("box_of").is_null())
  {
    Strict(
        e.at("box_of"),
        {{"parent", kStr}, {"region", kDict}, {"region_sha256", kStr}, {"declared", kDict}},
        "box_of");
  }
  if (!section && !e.at("problem").is_null())
  {
    FieldSpec problem = {{"readings", kList},
                         {"frames", kList},
                         {"K", kInt},
                         {"K_cause", kStr},
                         {"K_grow", kFloat}};
    if (e.at("entry_version") == 2)
    {
      // Draft 7e (B): a version-2 3D entry's K record's box (S0's KRecord names; K_grow is
      // its w): required there, FIELD-EXTRA in version 1.
      problem.insert(problem.end(),
                     {{"frame_M", kList}, {"frame_O", kList}, {"K_box", kList}});
    }
    Strict(e.at("problem"), problem, "problem");
  }
}

// R1's enumerations (B, G3, X2) and the two rules of SCH-R24 / R25 on the levels and the
// not_built block; a box's corners are numbers, 3 a 3D entry's, 2 a section's.
void CheckEnumerations(const json &e)
{
  const bool section = e.at("family") == "SECTION";
  const auto &groups = e.at("groups");
  for (std::size_t i = 0; i < groups.size(); i++)
  {
    const std::string where = "groups[" + std::to_string(i) + "]";
    Strict(groups[i],
           {{"group", kInt}, {"kind", kStr}, {"served", kBool}, {"sheets", kList}}, where);
    const auto &kind = groups[i].at("kind");
    if (kind != "GROUND" && kind != "OWN" && kind != "OTHER")
    {
      Refuse("FIELD-TYPE", where + ".kind " + kind.dump());
    }
  }
  const std::string state = e.at("state");
  // B: a section's flags a subset of [CLIPPED-BOX]; a 3D entry's [] or [JUNCTION-GAP]
  // (draft 7d, SCH-R53: in either entry_version).
  const auto &flags = e.at("flags");
  bool flags_ok = section || flags.empty() || flags == json::array({"JUNCTION-GAP"});
  for (const auto &flag : flags)
  {
    flags_ok = flags_ok && (!section || flag == "CLIPPED-BOX");
  }
  if ((state != "BUILT" && state != "NOT-BUILT" && !(section && state == "WALL")) ||
      !flags_ok)
  {
    Refuse("FIELD-TYPE", "state " + state + " flags " + e.at("flags").dump());
  }
  if ((state == "NOT-BUILT") != !e.at("not_built").is_null())
  {
    Refuse("FIELD-TYPE", "state " + state + " with not_built " + e.at("not_built").dump());
  }
  if (!e.at("not_built").is_null() &&
      !kNotBuiltCauses.count(e.at("not_built").at("cause").get<std::string>()))
  {
    Refuse("FIELD-TYPE", "not_built.cause " + e.at("not_built").at("cause").dump());
  }
}

// The box and the levels (B, X1; SCH-R24, R25, R45), in the reference reader's order: the
// box three numbers a side (a section's two), or {lo [], hi []} only in a NOT-BUILT build
// with npz_sha256 null (FIELD-TYPE); a level that is not a number FIELD-TYPE; LEVELS for
// none in a BUILT or WALL entry not converted (a NOT-BUILT's = the levels meshed, possibly
// none), a level not positive and finite, or levels not strictly decreasing.
void CheckLevelsAndBox(const json &e)
{
  const std::size_t dim = (e.at("family") == "SECTION") ? 2 : 3;
  const auto &lo = e.at("box").at("lo"), &hi = e.at("box").at("hi");
  const bool empty_form = lo.empty() && hi.empty() && e.at("state") == "NOT-BUILT" &&
                          e.at("npz_sha256").is_null();
  const auto numbers = [dim](const json &c)
  {
    return c.size() == dim &&
           std::all_of(c.begin(), c.end(), [](const json &x)
                       { return x.is_number_integer() || x.is_number_float(); });
  };
  if (!empty_form && !(numbers(lo) && numbers(hi)))
  {
    Refuse("FIELD-TYPE", "box " + e.at("box").dump() + " in a " +
                             e.at("state").get<std::string>() + " build");
  }
  const auto &levels = e.at("limit").at("levels_um");
  for (const auto &h : levels)
  {
    if (!h.is_number_integer() && !h.is_number_float())
    {
      Refuse("FIELD-TYPE", "limit.levels_um " + levels.dump());
    }
  }
  if (levels.empty() && e.at("converted_from").is_null() && e.at("state") != "NOT-BUILT")
  {
    Refuse("LEVELS", "limit.levels_um [] in a " + e.at("state").get<std::string>() +
                         " entry not converted");
  }
  for (std::size_t i = 0; i < levels.size(); i++)
  {
    const double h = levels[i].get<double>();
    if (!(h > 0.0 && h < std::numeric_limits<double>::infinity()) ||
        (i > 0 && !(levels[i - 1].get<double>() > h)))
    {
      Refuse("LEVELS", "limit.levels_um " + levels.dump());
    }
  }
  if (lo.empty() && hi.empty() && !levels.empty())
  {  // draft 7d's ruled change (SCH-R51 (6)): X1's empty form (no box) holds no level
    Refuse("LEVELS", "limit.levels_um " + levels.dump() + " in X1's empty form (no box)");
  }
}

// R1 on a version-2 entry's cell stamp (F8 (3); the tool's nested_cell), once its field is
// typed (an object or null): strict, its levels integers, its gate PASS or G-CELL, an
// object only in a BUILT entry (a NOT-BUILT or WALL entry holds no response); else
// FIELD-TYPE. Its values are R12's (a state of D), never a refusal.
void CheckCellStamp(const json &e)
{
  if (!e.contains("cell") || e.at("cell").is_null())
  {
    return;
  }
  const auto &c = e.at("cell");
  Strict(c,
         {{"rule", kStr},
          {"R_um", kFloat},
          {"levels", kList},
          {"quadrature", kStr},
          {"subdivision", kStr},
          {"routine_version", kStr},
          {"gate", kStr}},
         "cell");
  const auto &levels = c.at("levels");
  if (e.at("state") != "BUILT" || (c.at("gate") != "PASS" && c.at("gate") != "G-CELL") ||
      !std::all_of(levels.begin(), levels.end(),
                   [](const json &x) { return x.is_number_integer(); }))
  {
    Refuse("FIELD-TYPE", "cell (gate " + c.at("gate").dump() + ", levels " + levels.dump() +
                             ") in a " + e.at("state").get<std::string>() + " entry");
  }
}

// F2: the dtype of a member by its array's name.
std::string DtypeOf(const std::string &name)
{
  return (name == "T" || name == "group") ? "<i4" : (name == "sheet") ? "|u1" : "<f8";
}

// NPY-FORMAT (format 1.0, a header that parses), DTYPE, ORDER, each over every member in
// the order of `names`, then the arrays with their data (a size that is not the shape's:
// NPY-FORMAT).
std::map<std::string, npy::NpyArray>
ReadArrays(const std::map<std::string, const npy::NpzMember *> &have,
           const std::vector<std::string> &names)
{
  std::map<std::string, npy::NpyArray> heads, arrays;
  for (const auto &name : names)
  {
    const auto &file = have.at(name)->file;
    try
    {
      if (file.size() < 8 || file.compare(0, 6, "\x93NUMPY") != 0 || file[6] != 1 ||
          file[7] != 0)
      {
        throw std::runtime_error("not NPY format 1.0");
      }
      heads[name] = npy::ParseNpyHeader(file);
    }
    catch (const std::exception &e)
    {
      Refuse("NPY-FORMAT", name + ": " + std::string(e.what()).substr(0, 120));
    }
  }
  for (const auto &name : names)
  {
    if (heads[name].descr != DtypeOf(name))
    {
      Refuse("DTYPE", name + " is " + heads[name].descr);
    }
  }
  for (const auto &name : names)
  {
    if (heads[name].fortran_order)
    {
      Refuse("ORDER", name);
    }
  }
  for (const auto &name : names)
  {
    try
    {
      arrays[name] = npy::ParseNpy(have.at(name)->file);
    }
    catch (const std::exception &e)
    {
      Refuse("NPY-FORMAT", name + ": " + std::string(e.what()).substr(0, 120));
    }
  }
  return arrays;
}

// R3 after CRC and DEFLATED: the member set (page F1: each member named '<array>.npy'
// exactly; a name without '.npy' is a stray name of its own), then NPY-FORMAT, DTYPE and
// ORDER over every member, then each array's data.
std::map<std::string, npy::NpyArray> ReadMembers(const std::vector<npy::NpzMember> &members,
                                                 const std::vector<std::string> &names)
{
  std::map<std::string, const npy::NpzMember *> have;  // by the member's full name
  bool repeated = false;
  std::string missing, extra;
  for (const auto &m : members)
  {
    repeated = repeated || have.count(m.name);
    have[m.name] = &m;
  }
  std::set<std::string> wanted;
  for (const auto &name : names)
  {
    wanted.insert(name + ".npy");
  }
  for (const auto &name : wanted)
  {
    missing += have.count(name) ? "" : " " + name;
  }
  for (const auto &[name, m] : have)
  {
    extra += wanted.count(name) ? "" : " " + name;
  }
  if (!missing.empty())
  {
    Refuse("MEMBER-MISSING", missing);
  }
  if (!extra.empty() || repeated)
  {
    Refuse("MEMBER-EXTRA", extra.empty() ? " a repeated name" : extra);
  }
  std::map<std::string, const npy::NpzMember *> by_array;  // every name ends in .npy here
  for (const auto &[name, m] : have)
  {
    by_array[name.substr(0, name.size() - 4)] = m;
  }
  return ReadArrays(by_array, names);
}

// R3 (F1, F2), the archive, in the page's order, each check over every member before the
// next: ZIP (a damaged archive), CRC, DEFLATED, MEMBER-MISSING, MEMBER-EXTRA (a repeated
// name too), NPY-FORMAT (NPY format 1.0 and its header), DTYPE, ORDER; then the arrays
// (their data's size: NPY-FORMAT). `names`: the members the entry must hold, by array name.
// ArchiveOfBytes checks the bytes PinnedArchiveBytes read and hashed (NPZ-SHA) first.
std::map<std::string, npy::NpyArray> ArchiveOfBytes(std::string bytes, const fs::path &path,
                                                    const std::vector<std::string> &names)
{
  std::vector<npy::NpzMember> members;
  try
  {
    members = npy::NpzMembersOfBytes(bytes, path);
  }
  catch (const std::exception &e)
  {
    Refuse("ZIP", std::string(e.what()).substr(0, 160));
  }
  std::string().swap(bytes);  // main's peak: the file's bytes go once its members are out
  for (const auto &m : members)
  {
    if (m.unpacked && !m.intact)
    {
      Refuse("CRC", m.name);
    }
  }
  for (const auto &m : members)
  {
    if (m.method != 0)
    {
      Refuse("DEFLATED", m.name);
    }
  }
  return ReadMembers(members, names);
}

// F2: the exact member set of an entry by array name (a NOT-BUILT or WALL build: the basis
// only, X1, X4); more members than an archive holds (F1: fewer than 65,535) cannot be
// there.
std::vector<std::string> MemberNames(const json &e)
{
  const bool section = e.at("family") == "SECTION";
  std::vector<std::string> names =
      section ? std::vector<std::string>{"xy", "s", "group", "L", "Z", "w"}
              : std::vector<std::string>{"X", "T", "group", "sheet", "V"};
  if (e.at("state") != "BUILT")
  {
    return names;
  }
  const auto slots = e.at("slots").get<std::int64_t>(),
             owned = e.at("owned_slots").get<std::int64_t>();
  if (slots > 21000 || owned > 21000)
  {
    Refuse("MEMBER-MISSING", "slots " + std::to_string(slots) + ", owned slots " +
                                 std::to_string(owned) +
                                 ": more members than an archive holds");
  }
  for (std::int64_t i = 0; i < slots; i++)
  {
    for (const char *type : kTypes)
    {
      names.push_back("Q_s" + std::to_string(i) + "_" + type);
    }
  }
  for (const char *array : {"QC_s", "QX_s"})
  {
    for (std::int64_t i = 0; i < slots; i++)
    {
      for (const char *type : kTypes)
      {
        names.push_back(array + std::to_string(i) + "_" + type);
      }
    }
  }
  names.push_back("C");
  for (std::int64_t i = 0; !section && i < owned; i++)
  {
    names.push_back("seg_s" + std::to_string(i));
  }
  const auto &box_of = e.at("box_of");
  for (int j = 0;
       section && !box_of.is_null() && box_of.at("region").at("cut") == "OBLIQUE" && j < 2;
       j++)
  {
    for (const char *type : kTypes)
    {
      names.push_back("M" + std::to_string(j) + "_s0_" + type);  // I4: the moments
    }
  }
  AppendCellMemberNames(e, names);  // F8 (3): a version-2 entry's cell arrays
  return names;
}

// R3's last two: SHAPE over every member in the order of `names` (a Q of side rows + 2, the
// offline form with the check sources as rows, is CHECK-IN-Q), then NONFINITE.
void CheckShapes(const json &e, const std::map<std::string, npy::NpyArray> &A,
                 const std::vector<std::string> &names)
{
  const bool section = e.at("family") == "SECTION";
  const std::int64_t G = e.at("groups").size(), K = e.at("K").get<std::int64_t>(),
                     rows = G - 1 + K;
  const auto lead = [](const npy::NpyArray &a)
  { return a.shape.empty() ? std::int64_t(-1) : static_cast<std::int64_t>(a.shape[0]); };
  const std::int64_t n = lead(A.at(section ? "xy" : "X"));
  std::map<std::string, std::vector<std::int64_t>> want;
  if (section)
  {
    want = {{"xy", {n, 2}},    {"s", {n}},    {"group", {n}},
            {"L", {G - 1, n}}, {"Z", {K, n}}, {"w", {K}}};
  }
  else
  {
    want = {{"X", {n, 3}},
            {"T", {lead(A.at("T")), 3}},
            {"group", {n}},
            {"sheet", {n}},
            {"V", {rows, n}}};
  }
  for (const auto &name : names)
  {
    const auto &a = A.at(name);
    const std::vector<std::int64_t> shape(a.shape.begin(), a.shape.end());
    const bool square =
        name.starts_with("Q_s") || name.starts_with("M0_s") || name.starts_with("M1_s");
    const auto cell = CellMemberShape(name, rows, section ? 2 : 3);  // F8's members
    const auto w = cell                       ? *cell
                   : square                   ? std::vector<std::int64_t>{rows, rows}
                   : name.starts_with("QC_s") ? std::vector<std::int64_t>{2}
                   : (name == "C" || name.starts_with("QX_s"))
                       ? std::vector<std::int64_t>{2, rows}
                   : name.starts_with("seg_s")
                       ? std::vector<std::int64_t>{std::max<std::int64_t>(lead(a), 1), 2, 3}
                       : want.at(name);
    if (shape != w)
    {
      const bool in_q =
          name.starts_with("Q_s") && shape == std::vector<std::int64_t>{rows + 2, rows + 2};
      Refuse(in_q ? "CHECK-IN-Q" : "SHAPE", name + " of shape " + Shape(shape));
    }
  }
  for (const auto &name : names)
  {
    if (DtypeOf(name) == "<f8" && !AllFinite(npy::Float64Values(A.at(name))))
    {
      Refuse("NONFINITE", name);
    }
  }
}

// The arrays of one build, typed once after R3: per vertex its coordinates (dim = 3 on a 3D
// entry's X, 2 on a section's xy), its group and (3D) its sheet flag; the cells (3D: T; a
// section: its closed curve's segments, knot k to k + 1 mod n, made here); the basis rows
// (3D: V; a section: L, then Z); every other member by name.
struct BuildArrays
{
  std::size_t dim = 3, n = 0;
  std::vector<double> X, rows;
  std::vector<std::int32_t> cells, group;
  std::vector<std::uint8_t> sheet;
  std::map<std::string, std::vector<double>> named;
};

BuildArrays TypedArrays(const json &e, const std::map<std::string, npy::NpyArray> &A)
{
  BuildArrays a;
  const bool section = e.at("family") == "SECTION";
  a.dim = section ? 2 : 3;
  a.X = npy::Float64Values(A.at(section ? "xy" : "X"));
  a.n = a.X.size() / a.dim;
  a.group = npy::Int32Values(A.at("group"));
  if (section)
  {
    a.rows = npy::Float64Values(A.at("L"));
    const auto Z = npy::Float64Values(A.at("Z"));
    a.rows.insert(a.rows.end(), Z.begin(), Z.end());
    for (std::size_t k = 0; k < a.n; k++)
    {
      a.cells.insert(a.cells.end(), {static_cast<std::int32_t>(k),
                                     static_cast<std::int32_t>((k + 1) % a.n)});
    }
  }
  else
  {
    a.rows = npy::Float64Values(A.at("V"));
    a.cells = npy::Int32Values(A.at("T"));
    a.sheet = npy::UInt8Values(A.at("sheet"));
  }
  for (const auto &[name, array] : A)
  {
    if (name.starts_with("Q") || name == "C" || name.starts_with("seg_s") ||
        name.starts_with("M0_s") || name.starts_with("M1_s"))
    {
      a.named[name] = npy::Float64Values(array);
    }
  }
  return a;
}

bool NegativeZero(double x)
{
  return x == 0.0 && std::signbit(x);
}

// A list of `count` numbers as doubles; std::nullopt when it is not one.
std::optional<std::vector<double>> Numbers(const json &list, std::size_t count)
{
  if (!list.is_array() || list.size() != count)
  {
    return std::nullopt;
  }
  std::vector<double> x;
  for (const auto &v : list)
  {
    if (!v.is_number_integer() && !v.is_number_float())
    {
      return std::nullopt;
    }
    x.push_back(v.get<double>());
  }
  return x;
}

// C3 on a frame-matrix entry: 0.0 within 2^-40 of 0, +-1.0 within 2^-40 of +-1, bit for
// bit.
bool CanonicalFrameEntry(double m)
{
  const double eps = std::ldexp(1.0, -40);
  if (std::abs(m) <= eps)
  {
    return m == 0.0 && !std::signbit(m);
  }
  return std::abs(std::abs(m) - 1.0) > eps || std::abs(m) == 1.0;
}

// R4's FRAME on a 3D entry's frame matrix M (row-major): |M M^T - I| <= 1e-12 entrywise and
// mirror = (det M < 0).
void CheckFrameMatrix(const json &e, const std::array<double, 4> &M)
{
  if (e.at("family") == "SECTION")
  {
    return;
  }
  const double MMt[4] = {M[0] * M[0] + M[1] * M[1], M[0] * M[2] + M[1] * M[3],
                         M[2] * M[0] + M[3] * M[1], M[2] * M[2] + M[3] * M[3]};
  double departure = 0.0;
  for (int i = 0; i < 4; i++)
  {
    departure = std::max(departure, std::abs(MMt[i] - ((i == 0 || i == 3) ? 1.0 : 0.0)));
  }
  const bool mirror = M[0] * M[3] - M[1] * M[2] < 0.0;
  if (departure > 1e-12 || e.at("frame").at("mirror").get<bool>() != mirror)
  {
    Refuse("FRAME", e.at("frame").dump());
  }
}

}  // namespace

// B's form of a reading frame (problem.frames; SCH-R36): O two floats without -0.0, M two
// rows of two floats, each entry canonical (C3) and |M M^T - I| <= 1e-12 entrywise (H4).
bool FrameFormOk(const json &O, const json &M)
{
  const auto floats = [](const json &list)
  {
    return list.is_array() && list.size() == 2 &&
           std::all_of(list.begin(), list.end(),
                       [](const json &v) { return v.is_number_float(); });
  };
  if (!floats(O) || !M.is_array() || M.size() != 2 || !floats(M[0]) || !floats(M[1]))
  {
    return false;
  }
  const std::array<double, 4> m = {M[0][0].get<double>(), M[0][1].get<double>(),
                                   M[1][0].get<double>(), M[1][1].get<double>()};
  const double departure = std::max(
      {std::abs(m[0] * m[0] + m[1] * m[1] - 1.0), std::abs(m[0] * m[2] + m[1] * m[3]),
       std::abs(m[2] * m[0] + m[3] * m[1]), std::abs(m[2] * m[2] + m[3] * m[3] - 1.0)});
  return std::all_of(m.begin(), m.end(), CanonicalFrameEntry) &&
         !NegativeZero(O[0].get<double>()) && !NegativeZero(O[1].get<double>()) &&
         departure <= 1e-12;
}

namespace
{

// R1 on a 3D entry's problem record (B; P6-R8): its readings objects, its frames rows {O,
// M} of B's form, as many as the readings; then the K record's domain (the problem's, a
// section's smp's where it holds an integer K and a string K_cause): FIELD-TYPE.
void CheckProblemRecord(const json &e)
{
  const bool section = e.at("family") == "SECTION";
  const json &record = section ? e.at("smp") : e.at("problem");
  if (!section && !record.is_null())
  {
    const auto &readings = record.at("readings"), &frames = record.at("frames");
    if (!std::all_of(readings.begin(), readings.end(),
                     [](const json &r) { return r.is_object(); }))
    {
      Refuse("FIELD-TYPE", "problem.readings: an object each");
    }
    for (std::size_t i = 0; i < frames.size(); i++)
    {
      const std::string where = "problem.frames[" + std::to_string(i) + "]";
      Strict(frames[i], {{"O", kList}, {"M", kList}}, where);
      if (!FrameFormOk(frames[i].at("O"), frames[i].at("M")))
      {
        Refuse("FIELD-TYPE", where + " " + frames[i].dump());
      }
    }
    if (frames.size() != readings.size())
    {
      Refuse("FIELD-TYPE", "problem: " + std::to_string(frames.size()) + " frames, " +
                               std::to_string(readings.size()) + " readings");
    }
  }
  const bool version2 = e.at("entry_version") == 2;
  if (record.is_object() && record.contains("K") && record.at("K").is_number_integer() &&
      record.contains("K_cause") && record.at("K_cause").is_string() &&
      !KDomainOk(record.at("K"), record.at("K_cause"), version2))
  {
    Refuse("FIELD-TYPE", "the K record: K " + record.at("K").dump() + ", K_cause " +
                             record.at("K_cause").dump());
  }
  // Draft 7e (B): the K record's box of a version-2 3D entry, its shapes: frame_M two rows
  // of two floats, frame_O two floats, K_box four (its values are R10's K-BOX).
  const auto floats = [](const json &list, std::size_t n)
  {
    return list.is_array() && list.size() == n &&
           std::all_of(list.begin(), list.end(),
                       [](const json &v) { return v.is_number_float(); });
  };
  if (!section && version2 && !record.is_null() &&
      !(floats(record.at("frame_O"), 2) && floats(record.at("K_box"), 4) &&
        record.at("frame_M").size() == 2 && floats(record.at("frame_M")[0], 2) &&
        floats(record.at("frame_M")[1], 2)))
  {
    Refuse("FIELD-TYPE", "problem: the K record's box frame_M " +
                             record.at("frame_M").dump() + " frame_O " +
                             record.at("frame_O").dump() + " K_box " +
                             record.at("K_box").dump());
  }
}

// R1 on draft 7's records (B, I4; tools/schema2.py nested7), after the nested objects:
// substrate_side -1 or +1; the problem record (CheckProblemRecord); box_of's region by
// family (a section's inside -1 or +1, its cut ALONG or OBLIQUE); a BUILT section that is
// not converted carries its convergence record (P10BC-R38). Each failure: FIELD-TYPE.
void CheckRecords(const json &e)
{
  const bool section = e.at("family") == "SECTION";
  if (BeyondInt64(e.at("substrate_side")) || BeyondInt64(e.at("rank")))
  {
    Refuse("FIELD-TYPE", "substrate_side " + e.at("substrate_side").dump() + " or rank " +
                             e.at("rank").dump() + " beyond 64 bits");
  }
  const auto side = e.at("substrate_side").get<std::int64_t>();
  if (side != -1 && side != 1)
  {
    Refuse("FIELD-TYPE", "substrate_side " + e.at("substrate_side").dump());
  }
  CheckProblemRecord(e);
  if (!e.at("box_of").is_null())
  {
    const auto &region = e.at("box_of").at("region");
    Strict(region,
           section ? FieldSpec{{"cut", kStr},
                               {"interval", kList},
                               {"inside", kInt},
                               {"z", kList | kNull}}
                   : FieldSpec{{"lo", kList}, {"hi", kList}, {"M", kList}},
           "box_of.region");
    if (section && ((region.at("inside") != -1 && region.at("inside") != 1) ||
                    (region.at("cut") != "ALONG" && region.at("cut") != "OBLIQUE")))
    {
      Refuse("FIELD-TYPE", "box_of.region " + region.dump());
    }
  }
  if (section && e.at("state") == "BUILT" && e.at("converted_from").is_null() &&
      e.at("convergence").is_null())
  {
    Refuse("FIELD-TYPE", "a BUILT section without its convergence record (B; P10BC-R38)");
  }
}

// R4: ZERO (C3: no -0.0 in a stored coordinate, the frame matrix canonical) and FRAME (H4:
// M 2 x 2 and O 2 numbers, |M M^T - I| <= 1e-12 entrywise, mirror = det M < 0).
void CheckZeroAndFrame(const json &e, const BuildArrays &a)
{
  std::vector<double> coords = a.X;
  for (const char *corner : {"lo", "hi"})
  {
    for (const auto &x : e.at("box").at(corner))
    {
      coords.push_back(x.get<double>());
    }
  }
  for (const auto &[name, values] : a.named)
  {
    if (name.starts_with("seg_s"))
    {
      coords.insert(coords.end(), values.begin(), values.end());
    }
  }
  std::array<double, 4> M{};
  if (e.at("family") != "SECTION")
  {
    const auto &f = e.at("frame");
    const auto O = Numbers(f.at("O"), 2);
    const auto rows = f.at("M").is_array() && f.at("M").size() == 2
                          ? std::array{Numbers(f.at("M")[0], 2), Numbers(f.at("M")[1], 2)}
                          : std::array<std::optional<std::vector<double>>, 2>{};
    if (!O || !rows[0] || !rows[1])
    {
      Refuse("FRAME", "M or O of the wrong shape");
    }
    M = {(*rows[0])[0], (*rows[0])[1], (*rows[1])[0], (*rows[1])[1]};
    if (!std::all_of(M.begin(), M.end(), CanonicalFrameEntry))
    {
      Refuse("ZERO", "frame M " + f.at("M").dump());
    }
    coords.insert(coords.end(), O->begin(), O->end());
    coords.push_back(f.at("z0").get<double>());
  }
  if (std::any_of(coords.begin(), coords.end(), NegativeZero))
  {
    Refuse("ZERO", "a stored coordinate is not canonical");
  }
  CheckFrameMatrix(e, M);
}

// A cell's unit normal, centroid and measure as the page's N1 / N5 make them (tools/
// schema2.py walls): a triangle's unit((X1 - X0) x (X2 - X0)), its vertices' mean, its
// area; a section segment's (dy, -dx) / length, its midpoint, its length.
struct CellGeometry
{
  std::array<double, 3> normal{}, centroid{};
  double measure = 0.0;
};

CellGeometry CellOf(const BuildArrays &a, std::size_t c)
{
  CellGeometry g;
  if (a.dim == 2)
  {
    const double *p = &a.X[2 * a.cells[2 * c]], *q = &a.X[2 * a.cells[2 * c + 1]];
    const double dx = q[0] - p[0], dy = q[1] - p[1], length = std::hypot(dx, dy);
    const double s = (length > 0.0) ? length : 1.0;
    g.normal = {dy / s, -dx / s, 0.0};
    g.centroid = {p[0] + 0.5 * dx, p[1] + 0.5 * dy, 0.0};
    g.measure = length;
    return g;
  }
  const double *x0 = &a.X[3 * a.cells[3 * c]], *x1 = &a.X[3 * a.cells[3 * c + 1]],
               *x2 = &a.X[3 * a.cells[3 * c + 2]];
  const double u[3] = {x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]};
  const double v[3] = {x2[0] - x0[0], x2[1] - x0[1], x2[2] - x0[2]};
  const double n[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                       u[0] * v[1] - u[1] * v[0]};
  const double norm = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
  const double s = (norm > 0.0) ? norm : 1.0;
  for (int i = 0; i < 3; i++)
  {
    g.normal[i] = n[i] / s;
    g.centroid[i] = (x0[i] + x1[i] + x2[i]) / 3.0;
  }
  g.measure = 0.5 * norm;
  return g;
}

// numpy.median: the middle value, or the mean of the two middle values.
double Median(std::vector<double> x)
{
  std::sort(x.begin(), x.end());
  const std::size_t m = x.size() / 2;
  return (x.size() % 2) ? x[m] : (x[m - 1] + x[m]) / 2.0;
}

// N6 (3D; P7M-R19): THE WALL IS A SURFACE: no two triangles hold the same three vertices,
// no edge is held by more than two triangles, every vertex lies in a triangle (exact).
bool WallIsSurface(const BuildArrays &a)
{
  std::set<std::array<std::int32_t, 3>> triangles;
  std::map<std::pair<std::int32_t, std::int32_t>, int> edges;
  std::vector<bool> used(a.n, false);
  for (std::size_t c = 0; c + 2 < a.cells.size(); c += 3)
  {
    std::array<std::int32_t, 3> t = {a.cells[c], a.cells[c + 1], a.cells[c + 2]};
    for (int k = 0; k < 3; k++)
    {
      used[t[k]] = true;
      const auto p = t[k], q = t[(k + 1) % 3];
      if (++edges[{std::min(p, q), std::max(p, q)}] > 2)
      {
        return false;
      }
    }
    std::sort(t.begin(), t.end());
    if (!triangles.insert(t).second)
    {
      return false;
    }
  }
  return std::all_of(used.begin(), used.end(), [](bool u) { return u; });
}

// R5: INDEX (a cell's vertex in [0, n), a group in [-1, G - 1]), SHEET (3D: sheet > 0
// exactly on contacts, at most 2), DEGENERATE (a cell below 1e-14 of the median measure; no
// cell at all), TOPOLOGY (3D: WallIsSurface), GROUPS (groups[k].group = k; group 0 GROUND
// where any group is).
void CheckIndices(const json &e, const BuildArrays &a)
{
  const auto &groups = e.at("groups");
  const std::int64_t G = groups.size();
  const bool bad_group = std::any_of(a.group.begin(), a.group.end(),
                                     [&](std::int32_t g) { return g < -1 || g > G - 1; });
  const bool bad_cell =
      std::any_of(a.cells.begin(), a.cells.end(), [&](std::int32_t v)
                  { return v < 0 || static_cast<std::size_t>(v) >= a.n; });
  if (bad_group || bad_cell)
  {
    Refuse("INDEX", "a group or a cell's vertex out of range");
  }
  for (std::size_t v = 0; v < a.sheet.size(); v++)
  {
    if ((a.group[v] >= 0) != (a.sheet[v] > 0) || a.sheet[v] > 2)
    {
      Refuse("SHEET", "vertex " + std::to_string(v) + ": sheet against group");
    }
  }
  std::vector<double> measure;
  for (std::size_t c = 0, cells = a.cells.size() / a.dim; c < cells; c++)
  {
    measure.push_back(CellOf(a, c).measure);
  }
  if (measure.empty() ||
      *std::min_element(measure.begin(), measure.end()) < 1e-14 * Median(measure))
  {
    Refuse("DEGENERATE", "a cell below 1e-14 of the median measure, or no cell");
  }
  if (a.dim == 3 && !WallIsSurface(a))
  {
    Refuse("TOPOLOGY", "a repeated triangle, an edge on more than two or a vertex in none");
  }
  bool ground = false, numbered = true;
  for (std::int64_t k = 0; k < G; k++)
  {
    ground = ground || groups[k].at("kind") == "GROUND";
    numbered = numbered && groups[k].at("group") == json(k);
  }
  if (!numbered || (ground && groups[0].at("kind") != "GROUND"))
  {
    Refuse("GROUPS", "the groups' numbers or kinds (G2): " + groups.dump().substr(0, 120));
  }
}

// R6 NORMAL-INWARD (N2, N3, N5): per cell, c + delta n outside the box and c - delta n
// inside (strictly), delta = 1e-3 R; one failing cell refuses the entry. R7 NO-CONTACT (L1:
// a 3D group without a contact vertex).
void CheckNormalsAndContacts(const json &e, const BuildArrays &a, double R)
{
  const auto lo = e.at("box").at("lo").get<std::vector<double>>(),
             hi = e.at("box").at("hi").get<std::vector<double>>();
  const auto inside =
      [&](const std::array<double, 3> &c, const std::array<double, 3> &n, double s)
  {
    for (std::size_t i = 0; i < a.dim; i++)
    {
      const double p = c[i] + s * 1e-3 * R * n[i];
      if (!(p > lo[i] && p < hi[i]))
      {
        return false;
      }
    }
    return true;
  };
  std::size_t inward = 0;
  const std::size_t cells = a.cells.size() / a.dim;
  for (std::size_t c = 0; c < cells; c++)
  {
    const auto g = CellOf(a, c);
    inward += (inside(g.centroid, g.normal, 1.0) || !inside(g.centroid, g.normal, -1.0));
  }
  if (inward)
  {
    Refuse("NORMAL-INWARD", std::to_string(inward) + " of " + std::to_string(cells));
  }
  std::vector<bool> touched(e.at("groups").size(), false);
  for (const auto g : a.group)
  {
    if (g >= 0)
    {
      touched[g] = true;
    }
  }
  const auto first = std::find(touched.begin(), touched.end(), false);
  if (a.dim == 3 && first != touched.end())
  {
    Refuse("NO-CONTACT", "group " + std::to_string(first - touched.begin()));
  }
}

}  // namespace

std::optional<StoreRefusal>
WallComponentRefusal(const std::vector<WallComponent> &components, StoreRunKind run,
                     std::span<const StoreRunKind> refused_runs)
{
  const auto has = [](const std::vector<int> &groups, int g)
  { return std::find(groups.begin(), groups.end(), g) != groups.end(); };
  for (const auto &c : components)
  {
    if (c.sheet_groups.empty())
    {
      return StoreRefusal{"NO-SHEET-CONTACT", "a wall component of " +
                                                  std::to_string(c.vertices) +
                                                  " vertices holds no sheet contact"};
    }
  }
  if (std::none_of(components.begin(), components.end(),
                   [&](const WallComponent &c) { return has(c.sheet_groups, 0); }))
  {
    return StoreRefusal{"NO-SHEET-CONTACT", "the reference group holds no sheet contact"};
  }
  std::set<int> sheet_groups;
  for (const auto &c : components)
  {
    sheet_groups.insert(c.sheet_groups.begin(), c.sheet_groups.end());
  }
  for (const auto &c : components)
  {
    for (const int g : c.contact_groups)
    {
      if (!sheet_groups.count(g))
      {
        return StoreRefusal{"NO-SHEET-CONTACT", "group " + std::to_string(g) +
                                                    " has FAR-FACE contacts only (G6)"};
      }
    }
  }
  // A Maxwell field's anchors (the far-face clause of P7M-R22: kMaxwellAnchor; the guard on
  // the feet is the run's, per placement: commit MX2b).
  const auto apart = UnanchoredComponents(
      components,
      run == StoreRunKind::kMaxwell && kMaxwellAnchor == MaxwellAnchor::kSheetOrFarFace);
  if (!apart.empty() &&
      std::find(refused_runs.begin(), refused_runs.end(), run) != refused_runs.end())
  {
    return StoreRefusal{"NO-SHARED-GROUP",
                        "a wall component of " +
                            std::to_string(components[apart[0]].vertices) +
                            " vertices is not anchored (no sheet contact of a group with a "
                            "sheet contact on a component holding one of group 0)"};
  }
  return std::nullopt;
}

std::vector<std::size_t> UnanchoredComponents(const std::vector<WallComponent> &components,
                                              bool far_face)
{
  std::set<int> anchors;  // the groups with a SHEET (far_face: or a FAR-FACE) contact on a
                          // component with a SHEET contact of group 0
  for (const auto &c : components)
  {
    if (std::find(c.sheet_groups.begin(), c.sheet_groups.end(), 0) != c.sheet_groups.end())
    {
      const auto &groups = far_face ? c.contact_groups : c.sheet_groups;
      anchors.insert(groups.begin(), groups.end());
    }
  }
  std::vector<std::size_t> apart;
  for (std::size_t k = 0; k < components.size(); k++)
  {
    const auto &g = components[k].sheet_groups;
    if (std::none_of(g.begin(), g.end(), [&](int x) { return anchors.count(x) > 0; }))
    {
      apart.push_back(k);
    }
  }
  return apart;
}

std::vector<WallComponent> FindWallComponents(std::span<const std::int32_t> triangles,
                                              std::span<const std::int32_t> group,
                                              std::span<const std::uint8_t> sheet)
{
  const std::size_t n = group.size();
  std::vector<std::size_t> root(n);
  std::iota(root.begin(), root.end(), 0);
  const auto find = [&](std::size_t v)
  {
    while (root[v] != v)
    {
      v = root[v] = root[root[v]];
    }
    return v;
  };
  for (std::size_t i = 0; i + 2 < triangles.size(); i += 3)
  {
    for (int j = 1; j < 3; j++)
    {
      const auto p = find(triangles[i]), q = find(triangles[i + j]);
      root[std::max(p, q)] = std::min(p, q);  // a component's root: its lowest vertex
    }
  }
  std::map<std::size_t, std::set<int>> sheet_groups, contact_groups;
  std::map<std::size_t, std::size_t> size;  // by root, in the order of roots
  for (std::size_t v = 0; v < n; v++)
  {
    const auto r = find(v);
    size[r]++;
    if (group[v] >= 0)
    {
      contact_groups[r].insert(group[v]);
      if (sheet[v] == 1)
      {
        sheet_groups[r].insert(group[v]);
      }
    }
  }
  std::vector<WallComponent> components;
  for (const auto &[r, count] : size)
  {
    components.push_back(
        {count, std::vector<int>(sheet_groups[r].begin(), sheet_groups[r].end()),
         std::vector<int>(contact_groups[r].begin(), contact_groups[r].end())});
  }
  return components;
}

namespace
{

// A sub-slot's distinct segments (seg_s<i>: two ends x y z each) as polylines: each chain
// of segments joined end to end at equal points, grown from the first unused segment in the
// stored order at its last point, then at its first, each time by the first unused segment
// in the stored order that meets it there.
std::vector<std::vector<double>> SegmentChains(const std::vector<double> &seg)
{
  const std::size_t m = seg.size() / 6;
  std::vector<bool> used(m, false);
  std::vector<std::vector<double>> chains;
  const auto same = [](const double *p, const double *q)
  { return p[0] == q[0] && p[1] == q[1] && p[2] == q[2]; };
  for (std::size_t s = 0; s < m; s++)
  {
    if (used[s])
    {
      continue;
    }
    used[s] = true;
    std::vector<double> line(seg.begin() + 6 * s, seg.begin() + 6 * s + 6);
    for (bool at_last : {true, false})
    {
      for (bool grown = true; grown;)
      {
        grown = false;
        const double end[3] = {line[at_last ? line.size() - 3 : 0],
                               line[at_last ? line.size() - 2 : 1],
                               line[at_last ? line.size() - 1 : 2]};
        for (std::size_t k = 0; k < m && !grown; k++)
        {
          const double *p = &seg[6 * k], *q = p + 3;
          if (!used[k] && (same(p, end) || same(q, end)))
          {
            const double *other = same(p, end) ? q : p;
            line.insert(at_last ? line.end() : line.begin(), other, other + 3);
            used[k] = grown = true;
          }
        }
      }
    }
    chains.push_back(std::move(line));
  }
  return chains;
}

// The array core's StoredEntry of a build (design note 2.1, 2.2) and the page's arrays it
// does not hold: rows 0 .. G - 2 the lifts of groups 1 .. G - 1, then the modes (F2); a
// BUILT build's responses slot by slot, SA, MS, MA, with CHECK's energy (3D); CHECK's and
// CHECK2's combinations (C's rows); the owned sub-slots' segments, as chains.
void FillStoredBuild(const json &e, BuildArrays &a, StoredBuild &build)
{
  auto &s = build.stored;
  const int G = static_cast<int>(e.at("groups").size());
  const std::size_t R = a.rows.size() / std::max<std::size_t>(a.n, 1);
  s.wall_dimension = static_cast<int>(a.dim) - 1;
  s.X = a.X;
  s.cells.assign(a.cells.begin(), a.cells.end());
  s.group.assign(a.group.begin(), a.group.end());
  s.groups = G;
  for (std::size_t r = 0; r < R; r++)
  {
    const bool lift = r + 1 < static_cast<std::size_t>(G);
    s.row_kind.push_back(lift ? StoredRowKind::kLift : StoredRowKind::kMode);
    s.row_group.push_back(lift ? static_cast<int>(r) + 1 : -1);
  }
  s.rows = a.rows;
  build.sheet = a.sheet;
  const bool section = a.dim == 2, built = e.at("state") == "BUILT";
  const int slots = built ? e.at("slots").get<int>() : 0;
  for (int i = 0; i < slots; i++)
  {
    for (const char *type : kTypes)
    {
      const std::string cell = "s" + std::to_string(i) + "_" + type;
      s.responses.push_back({i, type, a.named.at("Q_" + cell), std::nullopt});
      const auto &qc = a.named.at("QC_" + cell);  // F4: both families
      s.responses.back().check_energy = qc[0];
      build.check_energies.push_back({qc[0], qc[1]});
    }
  }
  if (built)
  {
    const auto &C = a.named.at("C");
    s.check_combination.assign(C.begin(), C.begin() + R);
    build.check2_combination.assign(C.begin() + R, C.end());
  }
  if (built && !section)
  {
    for (int i = 0; i < e.at("owned_slots").get<int>(); i++)
    {
      build.segments.push_back(a.named.at("seg_s" + std::to_string(i)));
      for (auto &line : SegmentChains(build.segments.back()))
      {
        s.sub_slots.push_back({i, std::move(line)});
      }
    }
  }
}

// R9's SLOTS from entry.json alone (S1, X1; SCH-R45: a build without entry.npz is checked
// too): S1's counts (3D slots = owned_slots + 1, owned_slots >= 1; a section 1 and 1); a
// NOT-BUILT build 0 / 0 or S1's; one of cause OWNERSHIP or with no box 0 / 0 only.
void CheckSlots(const json &e)
{
  const bool section = e.at("family") == "SECTION",
             not_built = e.at("state") == "NOT-BUILT";
  const auto slots = e.at("slots").get<std::int64_t>(),
             owned = e.at("owned_slots").get<std::int64_t>();
  const bool s1 =
      owned >= 1 && slots == (section ? 1 : owned + 1) && (!section || owned == 1);
  const bool none = slots == 0 && owned == 0;
  const bool zero_only = not_built && (e.at("not_built").at("cause") == "OWNERSHIP" ||
                                       e.at("box").at("lo").empty());
  if (!(zero_only ? none : (s1 || (not_built && none))))
  {
    Refuse("SLOTS", "slots " + std::to_string(slots) + " owned " + std::to_string(owned) +
                        " (" + e.at("state").get<std::string>() +
                        (zero_only ? ", 0 / 0 only)" : ")"));
  }
}

// R8 and R9 after the core's at-load checks (BASIS, ORTHONORMAL, SYMMETRY and CHECK on C's
// row 0): SYMMETRY of the moments of an entry built for a box (I4), CHECK on CHECK2 (C's
// row 1) in every (slot, type), then SLOTS (CheckSlots; S2: no segment twice).
void CheckSecondSourceAndSlots(const json &e, const BuildArrays &a,
                               const StoredBuild &build)
{
  const auto &s = build.stored;
  const std::size_t R = s.row_kind.size();
  for (const auto &[name, M] : a.named)
  {
    if (name.starts_with("M0_s") || name.starts_with("M1_s"))
    {
      double largest = 0.0, asymmetry = 0.0;
      for (std::size_t k = 0; k < R * R; k++)
      {
        largest = std::max(largest, std::abs(M[k]));
        asymmetry = std::max(asymmetry, std::abs(M[k] - M[(k % R) * R + k / R]));
      }
      if (asymmetry > kStoredResponseSymmetryBar * largest)
      {
        Refuse("SYMMETRY", name);
      }
    }
  }
  for (std::size_t i = 0; i < build.check_energies.size(); i++)
  {
    const double stored = build.check_energies[i][1];
    const double energy = ResponseEnergy(s.responses[i].Q, build.check2_combination);
    if (!(std::abs(energy - stored) <= kStoredCheckEnergyBar * std::abs(stored)))
    {
      Refuse("CHECK",
             fmt::format("slot {} {}: CHECK2 reads {:.6e} against {:.6e}",
                         s.responses[i].slot, s.responses[i].type, energy, stored));
    }
  }
  CheckSlots(e);
  std::set<std::array<double, 6>> seen;
  for (const auto &seg : build.segments)
  {
    for (std::size_t k = 0; k + 6 <= seg.size(); k += 6)
    {
      const std::array<double, 3> p = {seg[k], seg[k + 1], seg[k + 2]},
                                  q = {seg[k + 3], seg[k + 4], seg[k + 5]};
      const auto &lo = std::min(p, q), &hi = std::max(p, q);
      if (!seen.insert({lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]}).second)
      {
        Refuse("SLOTS", "a segment twice (S2)");
      }
    }
  }
}

// T1's compared stamps and T2's recorded ones: the key sets of STAMP-CLASS.
const std::set<std::string> kComparedStamps = {
    "profile",   "interface_layers", "substrate_permittivity",
    "R_um",      "length_unit",      "t_R",
    "metal_law", "crack_form",       "rule_version"};
const std::set<std::string> kRecordedStamps = {
    "image",       "tools",         "threads",          "platform",        "ranks",
    "mesh_sha256", "inputs_sha256", "metal_definition", "recipe_constants"};
const std::array<const char *, 5> kProfile = {"MetalThickness", "OveretchDepth",
                                              "SidewallAngle", "TopRoundingRadius",
                                              "BottomRoundingRadius"};

// R10 K-BOX (draft 7e; tools/schema2.py check_k_box): a version-2 3D entry's K record's box
// (problem.frame_M, frame_O, K_box, K_grow; B, each a float by R1): every number and the
// four corners O + x e1 + y e2 finite, x0 < x1, y0 < y1, |M M^T - I| <= 1e-12 entrywise
// (H4's bound) and K_grow > 0.
void CheckKBox(const json &p)
{
  const auto &M = p.at("frame_M"), &O = p.at("frame_O"), &b = p.at("K_box");
  const std::array<double, 4> m = {M[0][0].get<double>(), M[0][1].get<double>(),
                                   M[1][0].get<double>(), M[1][1].get<double>()};
  const std::array<double, 4> x = {b[0].get<double>(), b[1].get<double>(),
                                   b[2].get<double>(), b[3].get<double>()};
  const double o0 = O[0].get<double>(), o1 = O[1].get<double>(),
               w = p.at("K_grow").get<double>();
  std::vector<double> numbers = {m[0], m[1], m[2], m[3], o0, o1, x[0], x[1], x[2], x[3], w};
  for (const double cx : {x[0], x[1]})
  {
    for (const double cy : {x[2], x[3]})
    {
      numbers.insert(numbers.end(),
                     {o0 + (cx * m[0] + cy * m[2]), o1 + (cx * m[1] + cy * m[3])});
    }
  }
  const double departure = std::max(
      {std::abs(m[0] * m[0] + m[1] * m[1] - 1.0), std::abs(m[0] * m[2] + m[1] * m[3]),
       std::abs(m[2] * m[0] + m[3] * m[1]), std::abs(m[2] * m[2] + m[3] * m[3] - 1.0)});
  if (!AllFinite(numbers) || !(x[0] < x[1]) || !(x[2] < x[3]) || !(departure <= 1e-12) ||
      !(w > 0.0))
  {
    Refuse("K-BOX", "frame_M " + M.dump() + " frame_O " + O.dump() + " K_box " + b.dump() +
                        " K_grow " + p.at("K_grow").dump());
  }
}

// R10's last STAMP row (T1, B: the stored K's domain, KDomainOk), then MODE-COUNT (draft
// 7e, a version-2 entry), K-RECORD (B; P6-R28: the stored K at least its record's, the
// problem's or a section's smp's, holding an integer K, a string K_cause and a float
// K_grow; a product entry without one; a converted entry has none to hold), K-BOX (draft
// 7e, a version-2 3D entry), then STAMP-CLASS (the compared and recorded stamps' key sets
// exact): the page's fixed order (tools/schema2.py check_stamps).
void CheckModeCount(const json &e, const json &index)
{
  const auto K = e.at("K").get<std::int64_t>();
  const std::string cause = e.at("K_cause");
  const bool version2 = e.at("entry_version") == 2;
  if (!KDomainOk(e.at("K"), cause, version2))
  {
    Refuse("STAMP", "K " + e.at("K").dump() + " with K_cause " + cause);
  }
  const json &record = (e.at("family") == "SECTION") ? e.at("smp") : e.at("problem");
  // MODE-COUNT (draft 7e, I3): a version-2 entry's K, and its record's (a converted entry
  // has none), the index's ModeCount; an index without one serves no version-2 entry.
  const json mode_count = index.contains("ModeCount") ? index.at("ModeCount") : json();
  if (version2 &&
      (mode_count.is_null() || e.at("K") != mode_count ||
       (e.at("converted_from").is_null() && record.is_object() && record.contains("K") &&
        record.at("K").is_number_integer() && record.at("K") != mode_count)))
  {
    Refuse("MODE-COUNT",
           "K " + e.at("K").dump() + " against the index's ModeCount " + mode_count.dump());
  }
  const bool recorded = record.is_object() && record.contains("K") &&
                        record.at("K").is_number_integer() && record.contains("K_cause") &&
                        record.at("K_cause").is_string() && record.contains("K_grow") &&
                        record.at("K_grow").is_number_float();
  if (e.at("converted_from").is_null() &&
      !(recorded && K >= record.at("K").get<std::int64_t>()))
  {
    Refuse("K-RECORD", "the stored K " + std::to_string(K) + " against its record");
  }
  if (version2 && e.at("family") == "3D" && record.is_object() && record.contains("K_box"))
  {
    CheckKBox(record);
  }
  const auto keys = [](const json &object)
  {
    std::set<std::string> names;
    for (const auto &item : object.items())
    {
      names.insert(item.key());
    }
    return names;
  };
  if (keys(e.at("stamps")) != kComparedStamps || keys(e.at("recorded")) != kRecordedStamps)
  {
    Refuse("STAMP-CLASS", "the compared or recorded stamps' keys (T1, T2)");
  }
}

// R10's STAMP (T1: each compared stamp equal to its index field as a JSON value; the
// limit's form and exponents equal to LimitForm; K 80 or 160, 160 exactly when K_cause is
// not NONE) and STAMP-CLASS (the two key sets exact).
void CheckStamps(const json &e, const json &index)
{
  const auto &fab = index.at("Fabrication");
  json profile = json::object();
  for (const char *k : kProfile)
  {
    profile[k] = fab.at(k);
  }
  const std::vector<std::pair<const char *, json>> want = {
      {"profile", profile},
      {"interface_layers", fab.at("InterfaceLayers")},
      {"substrate_permittivity", fab.at("SubstratePermittivity")},
      {"R_um", index.at("MatchingRadius")},
      {"length_unit", fab.at("LengthUnit")},
      {"t_R", index.at("MatchingTolerance")},
      {"metal_law", index.at("MetalLaw")},
      {"crack_form", index.at("CrackForm")},
      {"rule_version", index.at("RuleVersion")}};
  const auto &stamps = e.at("stamps");
  for (const auto &[name, value] : want)
  {
    if (!stamps.contains(name) || stamps.at(name) != value)
    {
      Refuse("STAMP", std::string(name) + " against the index's " + value.dump());
    }
  }
  const json limit = {{"form", e.at("limit").at("form")},
                      {"exponents", e.at("limit").at("exponents")}};
  if (limit != index.at("LimitForm"))
  {
    Refuse("STAMP", "limit " + limit.dump() + " against " + index.at("LimitForm").dump());
  }
  CheckModeCount(e, index);
}

// I4's section condition (BOX): the interval two numbers inside the 2D box's x range, x0 <
// x1 exactly for an OBLIQUE cut, the z range null or two numbers meeting the y range.
// Exact.
bool IntervalCutsBox2D(const json &region, const json &box)
{
  const auto lo = Numbers(box.at("lo"), 2), hi = Numbers(box.at("hi"), 2),
             x = Numbers(region.at("interval"), 2);
  const auto &zj = region.at("z");
  const auto z = zj.is_null() ? std::nullopt : Numbers(zj, 2);
  return lo && hi && x && (*lo)[0] <= (*x)[0] && (*x)[0] <= (*x)[1] &&
         (*x)[1] <= (*hi)[0] && (((*x)[0] < (*x)[1]) == (region.at("cut") == "OBLIQUE")) &&
         (zj.is_null() || (z && std::max((*z)[0], (*lo)[1]) < std::min((*z)[1], (*hi)[1])));
}

// I4's 3D condition (BOX): the region {lo, hi three numbers, M passing H4's 1e-12} meets
// the model box (the separating-axis test on the plan axes of both, the box's and M's rows,
// and the z ranges overlapping) and not all of the box's corners lie in its closure. Exact.
bool RegionCutsBox3D(const json &region, const json &box)
{
  const auto box_lo = Numbers(box.at("lo"), 3), box_hi = Numbers(box.at("hi"), 3);
  const auto rl = Numbers(region.at("lo"), 3), rh = Numbers(region.at("hi"), 3);
  const auto &m = region.at("M");
  const auto e1 = (m.is_array() && m.size() == 2) ? Numbers(m[0], 2) : std::nullopt,
             e2 = (m.is_array() && m.size() == 2) ? Numbers(m[1], 2) : std::nullopt;
  if (!box_lo || !box_hi || !rl || !rh || !e1 || !e2)
  {
    return false;
  }
  const auto &lo = *box_lo, &hi = *box_hi;
  const double M[4] = {(*e1)[0], (*e1)[1], (*e2)[0], (*e2)[1]};
  if (std::max({std::abs(M[0] * M[0] + M[1] * M[1] - 1.0),
                std::abs(M[0] * M[2] + M[1] * M[3]), std::abs(M[2] * M[0] + M[3] * M[1]),
                std::abs(M[2] * M[2] + M[3] * M[3] - 1.0)}) > 1e-12)
  {
    return false;
  }
  const std::array<std::array<double, 2>, 4> axes = {
      {{1.0, 0.0}, {0.0, 1.0}, {(*e1)[0], (*e1)[1]}, {(*e2)[0], (*e2)[1]}}};
  std::array<std::array<double, 2>, 4> bc, rc;  // the plan corners in the build frame
  for (int k = 0; k < 4; k++)
  {
    bc[k] = {k < 2 ? lo[0] : hi[0], (k % 2) ? hi[1] : lo[1]};
    const double u = k < 2 ? (*rl)[0] : (*rh)[0], v = (k % 2) ? (*rh)[1] : (*rl)[1];
    rc[k] = {u * (*e1)[0] + v * (*e2)[0], u * (*e1)[1] + v * (*e2)[1]};
  }
  bool meets = std::max((*rl)[2], lo[2]) < std::min((*rh)[2], hi[2]), all_inside = true;
  for (const auto &a : axes)
  {
    double b0 = INFINITY, b1 = -INFINITY, r0 = INFINITY, r1 = -INFINITY;
    for (int k = 0; k < 4; k++)
    {
      b0 = std::min(b0, bc[k][0] * a[0] + bc[k][1] * a[1]);
      b1 = std::max(b1, bc[k][0] * a[0] + bc[k][1] * a[1]);
      r0 = std::min(r0, rc[k][0] * a[0] + rc[k][1] * a[1]);
      r1 = std::max(r1, rc[k][0] * a[0] + rc[k][1] * a[1]);
    }
    meets = meets && std::max(b0, r0) < std::min(b1, r1);
  }
  for (const auto &c : bc)  // the box's corners in the region's frame: c M^T
  {
    const double q[2] = {c[0] * (*e1)[0] + c[1] * (*e1)[1],
                         c[0] * (*e2)[0] + c[1] * (*e2)[1]};
    all_inside = all_inside && q[0] >= (*rl)[0] && q[0] <= (*rh)[0] && q[1] >= (*rl)[1] &&
                 q[1] <= (*rh)[1];
  }
  all_inside = all_inside && (*rl)[2] <= lo[2] && hi[2] <= (*rh)[2];
  return meets && !all_inside;
}

// R11 after R10 (JSON-level; KEY is the Python tools' alone, SCH-R31): BOX (I4) on an entry
// built for a box: its parent listed once in its own list, BUILT, ranked, SERVED in a
// product library, a 3D box entry holding its owner's problem; its region cuts the model
// box (RegionCutsBox3D; a section's interval inside the 2D box's x range, x0 < x1 exactly
// for OBLIQUE, its z null or meeting the y range). Then RANK: null exactly for such an
// entry.
void CheckBoxAndRank(const json &e, const StoreIndex &index)
{
  const auto &b = e.at("box_of");
  const bool section = e.at("family") == "SECTION";
  if (!b.is_null())
  {
    const std::string family = e.at("family"), name = b.at("parent");
    const auto is_parent = [&](const StoreIndexRow &r)
    { return r.family == family && r.name == name; };
    const auto parent = std::find_if(index.rows.begin(), index.rows.end(), is_parent);
    const auto listed = std::count_if(index.rows.begin(), index.rows.end(), is_parent);
    if (listed != 1 || parent->state != "BUILT" || !parent->rank ||
        (!section && e.at("problem").is_null()) || (!index.test && !parent->served))
    {
      Refuse("BOX", "parent " + b.at("parent").get<std::string>());
    }
    if (!(section ? IntervalCutsBox2D(b.at("region"), e.at("box"))
                  : RegionCutsBox3D(b.at("region"), e.at("box"))))
    {
      Refuse("BOX", "region " + b.at("region").dump() + " does not cut the model box");
    }
  }
  if (e.at("rank").is_null() != !b.is_null())
  {
    Refuse("RANK", "rank " + e.at("rank").dump() + " with box_of " +
                       (b.is_null() ? "null" : "set"));
  }
}

// R10's CONVERTED (a converted build in a product library, one not converted in a test
// library: SCH-R16), SERVED (a served build in a test library), LISTING (the name listed
// more than once; the entry's name, family, key, state and kind or rank not its row's; the
// build serial not the name's b<NNNN>).
void CheckListing(const json &e, bool test, const StoreIndexRow &row, bool listed_twice)
{
  const bool converted = !e.at("converted_from").is_null();
  if (converted != test)
  {
    Refuse("CONVERTED", std::string(converted ? "a converted" : "a product") +
                            " build in a " + (test ? "test" : "product") + " library");
  }
  if (test && row.served)
  {
    Refuse("SERVED", "a served build in a test library");
  }
  static const std::regex serial(".*/b([0-9]{4})");
  std::smatch m;
  const std::string name = e.at("name");
  const bool named = std::regex_match(name, m, serial);
  const json rank = row.rank ? json(*row.rank) : json(nullptr);
  const bool same_row =
      (row.family != "3D" || e.at("kind") == row.kind) && e.at("rank") == rank;
  if (listed_twice || name != row.name || e.at("family") != row.family ||
      e.at("key") != row.key || e.at("state") != row.state || !same_row || !named ||
      std::stoi(m[1].str()) != e.at("build_serial").get<std::int64_t>())
  {
    Refuse("LISTING", row.name + (listed_twice ? " listed twice" : " against its row"));
  }
}

// THE ARCHIVE ITS ENTRY.JSON PINS, its bytes read once and hashed before any check parses
// them: NPZ-SHA where they are not the pinned bytes, and where the file cannot be read (the
// bytes of record are not on disk: the refusal's words begin kUnreadableWord).
std::string PinnedArchiveBytes(const fs::path &npz, const json &e, const std::string &name)
{
  std::optional<std::string> bytes;
  try
  {
    bytes = npy::ReadNpzBytes(npz);
  }
  catch (const std::exception &x)
  {
    Refuse(kHashChecks[1], std::string(kUnreadableWord) + ": " + name + ": " +
                               std::string(x.what()).substr(0, 160));
  }
  if (identv2::StationSha256Hex(*bytes) != e.at("npz_sha256").get<std::string>())
  {
    Refuse(kHashChecks[1], name);
  }
  return std::move(*bytes);
}

// R2 to R9 on a build with an archive (npz_sha256 not null), then the core's at-load
// checks. THE ARCHIVE'S SHA-256 AT ITS FULL READ (always, in every run): the bytes read
// once are hashed against entry.json's npz_sha256 before any check parses them (NPZ-SHA:
// an archive that is not the one its entry pins), then those same bytes are checked.
void ReadBuildArrays(const fs::path &dir, const json &e, const StoreIndex &index,
                     const StoreReadOptions &options, StoredBuild &build)
{
  const fs::path npz = dir / "entry.npz";
  std::vector<std::string> names;
  std::map<std::string, npy::NpyArray> A;
  {
    std::string bytes = PinnedArchiveBytes(npz, e, build.row.name);  // NPZ-SHA
    names = MemberNames(e);
    A = ArchiveOfBytes(std::move(bytes), npz, names);  // R3, the same bytes, freed there
  }
  CheckShapes(e, A, names);
  auto a = TypedArrays(e, A);
  CheckZeroAndFrame(e, a);                               // R4
  CheckIndices(e, a);                                    // R5
  CheckNormalsAndContacts(e, a, index.matching_radius);  // R6, R7
  if (a.dim == 3)
  {
    build.components =
        FindWallComponents(a.cells, a.group, a.sheet);  // P7-R30, R31; SCH-R29
    if (const auto refusal = WallComponentRefusal(build.components, options.run))
    {
      Refuse(refusal->check, refusal->what);
    }
  }
  FillStoredBuild(e, a, build);
  build.prepared = PrepareStoredEntry(build.stored);  // R8; R9's SYMMETRY, CHECK (row 0)
  if (!build.prepared.accepted)
  {
    Refuse(build.prepared.check, build.prepared.refusal);
  }
  CheckSecondSourceAndSlots(e, a, build);
  build.cell = TakeCellArrays(e, A);  // F8: judged at R12, after R11
  build.has_arrays = true;
}

// R1 on the index's nested objects (C4: Fabrication and its InterfaceLayers, LimitForm,
// every Changes row), after TEST-LIBRARY as the reference reader's order has it.
void CheckIndexObjects(const json &idx)
{
  const auto &fab = idx.at("Fabrication");
  Strict(fab, kFabricationSpec, "index Fabrication");
  Strict(fab.at("InterfaceLayers"), {{"SA", kDict}, {"MS", kDict}, {"MA", kDict}},
         "index Fabrication.InterfaceLayers");
  for (const char *type : kTypes)
  {
    Strict(fab.at("InterfaceLayers").at(type), kLayerSpec,
           std::string("index Fabrication.InterfaceLayers.") + type);
  }
  Strict(idx.at("LimitForm"), kLimitFormSpec, "index LimitForm");
  for (const auto &change : idx.at("Changes"))
  {
    Strict(change, kChangeSpec, "index Changes");
  }
}

}  // namespace

StoredBuild ReadStoredBuild(const fs::path &store, const StoreIndex &index,
                            const StoreIndexRow &row, bool listed_twice,
                            const StoreReadOptions &options)
{
  return ReadStoredBuild(store, index, row, listed_twice, options, nullptr);
}

EntryFiles ReadEntryFiles(const fs::path &store, const std::string &name,
                          std::int64_t *path_calls)
{
  EntryFiles files;
  files.json = FileBytes(store / name / "entry.json", path_calls);
  std::error_code error;
  files.npz = fs::exists(store / name / "entry.npz", error);
  if (path_calls)
  {
    ++*path_calls;
  }
  files.npz_unknown = static_cast<bool>(error);
  return files;
}

StoredBuild ReadStoredBuild(const fs::path &store, const StoreIndex &index,
                            const StoreIndexRow &row, bool listed_twice,
                            const StoreReadOptions &options, const EntryFiles *files)
{
  StoredBuild build;
  build.row = row;
  try
  {
    const fs::path dir = store / row.name;
    const auto text = files ? files->json : FileBytes(dir / "entry.json");
    if (!text)
    {
      Refuse("LISTING", row.name + ": no entry.json");
    }
    auto e = ParseJson(*text, row.name + "/entry.json");  // R1
    const bool section = e.is_object() && e.contains("family") && e["family"] == "SECTION";
    // F6 (drafts 7d, 7e): entry_version 1 or 2; version 2 alone holds the field cell (its
    // interior is the full read's, F8), else FIELD-EXTRA; any other version VERSION.
    const bool version2 = e.is_object() && e.contains("entry_version") &&
                          e.at("entry_version").is_number_integer() &&
                          e.at("entry_version") == 2;
    auto spec = EntrySpec(section ? "SECTION" : "3D");
    if (version2)
    {
      spec.push_back({"cell", kDict | kNull});
    }
    Strict(e, spec, "entry.json", "entry_version", version2 ? 2 : 1);
    if (e.at("family") != "3D" && !section)
    {
      Refuse("FIELD-TYPE", "family " + e.at("family").dump());
    }
    CheckNested(e);
    CheckRecords(e);
    CheckEnumerations(e);
    CheckLevelsAndBox(e);
    CheckCellStamp(e);
    const bool archive = !e.at("npz_sha256").is_null();
    const auto npz = [&]()
    { return (files && !files->npz_unknown) ? files->npz : fs::exists(dir / "entry.npz"); };
    if (!archive && (e.at("state") == "BUILT" || npz()))
    {
      Refuse("FIELD-TYPE", "npz_sha256 null");
    }
    if (Sha256Hex(*text) != row.entry_json_sha256)  // R2
    {
      Refuse("JSON-SHA", row.name);
    }
    if (archive && !options.json_only)
    {
      ReadBuildArrays(dir, e, index, options, build);  // R3 - R9
    }
    else if (!archive && !options.json_only && e.at("state") == "NOT-BUILT")
    {
      CheckSlots(e);  // R9's SLOTS without entry.npz (SCH-R45)
    }
    CheckStamps(e, index.fields);  // R10
    CheckListing(e, index.test, row, listed_twice);
    CheckBoxAndRank(e, index);  // R11 (JSON-level)
    if (!options.json_only)
    {  // R12: a state of the cell form, never a refusal of the build
      JudgeStoredCell(e, build.stored.check_combination, build.check2_combination,
                      build.cell);
    }
    build.junction_gap = e.at("flags") == json::array({"JUNCTION-GAP"});  // B (SCH-R53)
    build.entry = std::move(e);
  }
  catch (const RefusedError &r)
  {
    build = StoredBuild{row, r.refusal};
  }
  catch (const json::exception &x)
  {
    build = StoredBuild{row, StoreRefusal{"FIELD-TYPE", x.what()}};
  }
  return build;
}

CheckedEntry CheckedEntryOf(const StoredBuild &build)
{
  const json &e = build.entry;
  const json &b = (e.is_object() && e.contains("box_of")) ? e.at("box_of") : json();
  const bool named = b.is_object() && b.contains("parent") && b.at("parent").is_string();
  CheckedEntry checked;
  checked.sha256 = build.row.entry_json_sha256;
  checked.parent = named ? b.at("parent").get<std::string>() : "";
  // What its records read, from the bytes checked (3D and section alike).
  checked.family = build.row.family, checked.key = build.row.key;
  checked.convergence = RecordsConvergence(
      (e.is_object() && e.contains("convergence")) ? e.at("convergence") : json());
  return checked;
}

std::string RecordsConvergence(const json &c)
{
  if (!c.is_object() || !c.contains("types") || !c.at("types").is_object())
  {
    return c.dump();  // null, or a form MaRecordOf refuses as it is
  }
  json kept = json::object();
  if (c.contains("r_bar"))
  {
    kept["r_bar"] = c.at("r_bar");
  }
  json &types = kept["types"] = json::object();
  if (c.at("types").contains("MA"))
  {
    const json &ma = c.at("types").at("MA");
    json &to = types["MA"] = ma.is_object() ? json::object() : ma;
    for (const char *k : {"b_conv", "r"})
    {
      if (ma.is_object() && ma.contains(k))
      {
        to[k] = ma.at(k);
      }
    }
  }
  return kept.dump();
}

void KeepEntryFiles(CheckedEntries &checked, const fs::path &store,
                    const std::set<std::string> &names,
                    std::map<std::string, EntryFiles> &read)
{
  for (const auto &name : names)
  {
    const auto c = checked.find(name);
    if (c == checked.end())
    {
      continue;
    }
    auto r = read.extract(name);  // taken out: a second keep of the name reads again
    c->second.files = r ? std::move(r.mapped()) : ReadEntryFiles(store, name);
  }
}

SheetContacts ReadSheetContacts(const fs::path &store, const StoredBuild &build)
{
  SheetContacts contacts;
  if (build.refusal)
  {
    contacts.refusal = build.refusal;
    return contacts;
  }
  try
  {
    const auto &e = build.entry;
    if (e.at("family") != "3D" || e.at("npz_sha256").is_null())
    {
      Refuse("FIELD-TYPE", build.row.name + ": no 3D archive to read contacts from");
    }
    const auto names = MemberNames(e);
    const fs::path npz = store / build.row.name / "entry.npz";
    // Hashed as at its full read (NPZ-SHA before any check): the lookup places no candidate
    // by an archive other than the one its entry.json pins.
    const auto A = ArchiveOfBytes(PinnedArchiveBytes(npz, e, build.row.name), npz, names);
    CheckShapes(e, A, names);
    const auto a = TypedArrays(e, A);
    CheckZeroAndFrame(e, a);  // R4
    CheckIndices(e, a);       // R5
    for (std::size_t v = 0; v < a.n; v++)
    {
      if (a.sheet[v] == 1)
      {
        contacts.rows.push_back({static_cast<std::int32_t>(v),
                                 {a.X[3 * v], a.X[3 * v + 1], a.X[3 * v + 2]},
                                 a.group[v]});
      }
    }
  }
  catch (const RefusedError &r)
  {
    contacts = SheetContacts{r.refusal, {}};
  }
  catch (const json::exception &x)
  {
    contacts = SheetContacts{StoreRefusal{"FIELD-TYPE", x.what()}, {}};
  }
  return contacts;
}

namespace
{

// R11's RANK, the index's half (I3, T15-R26), per list: a key whose builds carry two ranks,
// or a rank two keys carry: 'key <k>' refused RANK, unless it is refused SERVED already.
void RankRefusals(StoreIndex &index)
{
  for (const char *family : {"3D", "SECTION"})
  {
    std::map<std::string, std::set<std::optional<std::int64_t>>> ranks;  // by key
    for (const auto &row : index.rows)
    {
      if (row.family == family)
      {
        ranks[row.key].insert(row.rank);
      }
    }
    std::map<std::int64_t, int> keys;  // by rank: the keys that carry it
    for (const auto &[key, held] : ranks)
    {
      for (const auto &rank : held)
      {
        keys[rank.value_or(0)] += rank.has_value();
      }
    }
    for (const auto &[key, held] : ranks)
    {
      const bool shared = std::any_of(held.begin(), held.end(), [&](const auto &rank)
                                      { return rank && keys[*rank] > 1; });
      if ((held.size() > 1 || shared) && !index.key_refusals.count(key))
      {
        index.key_refusals[key] = {"RANK", "a key with two ranks, or a rank of two keys"};
      }
    }
  }
}

}  // namespace

StoreIndex ReadStoreIndex(const fs::path &store, const StoreReadOptions &options)
{
  StoreIndex index;
  try
  {
    const auto text = FileBytes(store / "process-library.json");
    if (!text)
    {
      Refuse("FIELD-TYPE", (store / "process-library.json").string() + " cannot be read");
    }
    auto idx = ParseJson(*text, "process-library.json");
    // I3 (draft 7e): ModeCount, the library's one mode count, an integer from 1 to 255 (the
    // product's KRecord holds K in eight bits); absent: a version-1 library, read as
    // before.
    const bool mode_count = idx.is_object() && idx.contains("ModeCount");
    auto spec = kIndexSpec;
    if (mode_count)
    {
      spec.push_back({"ModeCount", kInt});
    }
    Strict(idx, spec, "index", "Version", 4);
    if (mode_count &&
        (BeyondInt64(idx.at("ModeCount")) || idx.at("ModeCount").get<std::int64_t>() < 1 ||
         idx.at("ModeCount").get<std::int64_t>() > 255))
    {
      Refuse("FIELD-TYPE",
             "index ModeCount " + idx.at("ModeCount").dump() + " (an int from 1 to 255)");
    }
    if (idx.at("Test").get<bool>() && !options.developer)
    {
      Refuse("TEST-LIBRARY",
             "a test library is read only with \"Developer\": true (SCH-R16)");
    }
    CheckIndexObjects(idx);
    std::map<std::pair<std::string, std::string>, int> served;  // by family and key
    for (const char *list : {"Entries3D", "Sections"})
    {
      const bool section = std::string(list) == "Sections";
      for (const auto &item : idx.at(list))
      {
        Strict(item, section ? kRowSectionSpec : kRow3DSpec, std::string("index ") + list);
        const auto &rank = item.at("rank");
        if (BeyondInt64(rank))
        {
          Refuse("FIELD-TYPE",
                 std::string("index ") + list + " rank " + rank.dump() + " beyond 64 bits");
        }
        index.rows.push_back(
            {section ? "SECTION" : "3D", item.at("key"),
             section ? "" : item.at("kind").get<std::string>(), item.at("name"),
             item.at("entry_json_sha256"), item.at("state"), item.at("served"),
             rank.is_null() ? std::nullopt : std::optional(rank.get<std::int64_t>())});
        served[{index.rows.back().family, index.rows.back().key}] +=
            item.at("served").get<bool>() ? 1 : 0;
      }
    }
    index.test = idx.at("Test");
    for (const auto &[family_key, count] : served)
    {
      if (!index.test && count != 1)
      {
        index.key_refusals[family_key.second] = {"SERVED",
                                                 std::to_string(count) + " served builds"};
      }
    }
    RankRefusals(index);
    index.matching_radius = idx.at("MatchingRadius");
    index.fields = std::move(idx);
  }
  catch (const RefusedError &r)
  {
    index = StoreIndex{r.refusal};
  }
  return index;
}

std::map<std::string, std::string> ReadStoreWords(const fs::path &store,
                                                  const StoreReadOptions &options)
{
  std::map<std::string, std::string> words;
  const auto index = ReadStoreIndex(store, options);
  if (index.refusal)
  {
    words["index"] = "REFUSED " + index.refusal->check;
    return words;
  }
  std::map<std::string, int> listed;
  for (const auto &row : index.rows)
  {
    listed[row.name]++;
  }
  for (const auto &row : index.rows)
  {
    const auto build = ReadStoredBuild(store, index, row, listed[row.name] > 1, options);
    words[row.name] = build.refusal ? "REFUSED " + build.refusal->check : "READ";
    if (const auto apart = UnanchoredComponents(build.components);
        !build.refusal && !apart.empty())
    {
      std::string list;
      for (const auto k : apart)
      {
        list += (list.empty() ? "" : ", ") + std::to_string(k);
      }
      words["fact " + row.name] = "NO-SHARED-GROUP served (electrostatic): components [" +
                                  list + "] of " + std::to_string(build.components.size());
    }
  }
  for (const auto &[key, refusal] : index.key_refusals)
  {
    words["key " + key] = "REFUSED " + refusal.check;
  }
  return words;
}

LibraryCheckLibrary StoreCheckLibrary(const StoreIndex &index, const fs::path &store,
                                      double length_scale)
{
  LibraryCheckLibrary library;
  library.name = store.filename().string();
  library.path = (store / "process-library.json").string();
  if (index.refusal)
  {
    library.refusal = index.refusal->check + ": " + index.refusal->what;
    return library;
  }
  const auto &fab = index.fields.at("Fabrication");
  library.matching_radius = index.matching_radius * length_scale;
  const std::array<std::pair<const char *, InterfaceDielectric>, 3> types = {
      {{"SA", InterfaceDielectric::SA},
       {"MS", InterfaceDielectric::MS},
       {"MA", InterfaceDielectric::MA}}};
  for (const auto &[name, type] : types)
  {
    const auto &layer = fab.at("InterfaceLayers").at(name);
    library.interface_layers[type] = {layer.at("Thickness").get<double>() * length_scale,
                                      layer.at("Permittivity").get<double>()};
  }
  library.substrate_permittivity = fab.at("SubstratePermittivity").get<double>();
  library.length_unit = fab.at("LengthUnit").get<std::string>();
  for (const char *k : kProfile)
  {
    library.profile.emplace_back(k, fab.at(k).get<double>());
  }
  return library;
}

std::map<std::string, std::string>
OwnerDumpFiles(const std::vector<OwnerDumpRecord> &records)
{
  using Field = std::vector<double> OwnerDumpRecord::*;
  const std::array<std::pair<const char *, Field>, 4> arrays = {
      {{"vertex_values", &OwnerDumpRecord::vertex_values},
       {"load", &OwnerDumpRecord::load},
       {"group_potentials", &OwnerDumpRecord::group_potentials},
       {"amplitudes", &OwnerDumpRecord::amplitudes}}};
  std::map<std::string, std::string> files;
  const auto add = [&](const std::string &name, const std::vector<double> &values,
                       const std::vector<std::int64_t> &offsets)
  {
    files[name + ".npy"] = npy::FormatNpy(npy::Float64Array({values.size()}, values));
    npy::NpyArray index{"<i8",
                        false,
                        {offsets.size()},
                        std::string(offsets.size() * sizeof(std::int64_t), '\0')};
    std::memcpy(index.data.data(), offsets.data(), index.data.size());
    files[name + "_offsets.npy"] = npy::FormatNpy(index);
  };
  for (const auto &[name, field] : arrays)
  {
    std::vector<double> values;
    std::vector<std::int64_t> offsets = {0};
    for (const auto &record : records)
    {
      values.insert(values.end(), (record.*field).begin(), (record.*field).end());
      offsets.push_back(static_cast<std::int64_t>(values.size()));
    }
    add(name, values, offsets);
  }
  std::vector<double> energies;
  std::vector<std::int64_t> offsets = {0};
  json owners = json::array();
  for (const auto &record : records)
  {
    json types = json::array();
    for (const auto &[type, energy] : record.energies)
    {
      types.push_back(type);
      energies.push_back(energy);
    }
    offsets.push_back(static_cast<std::int64_t>(energies.size()));
    owners.push_back({{"owner", record.owner},
                      {"field", record.field},
                      {"entry", record.entry},
                      {"energy_types", types}});
  }
  add("energies", energies, offsets);
  files["owners.json"] = owners.dump(1) + "\n";
  return files;
}

void WriteOwnerDump(const fs::path &dir, const std::map<std::string, std::string> &files)
{
  for (const auto &[name, bytes] : files)
  {
    WriteOutputFile(dir / name,
                    [&](std::ostream &out) { out.write(bytes.data(), bytes.size()); });
  }
}

namespace
{

[[noreturn]] void PlacementError(const std::string &what)
{
  throw std::runtime_error("Identification v2 placement list: " + what);
}

// A finite JSON number, or the list's error naming `what`.
double PlacementNumber(const json &value, const std::string &what)
{
  if (!value.is_number() || !std::isfinite(value.get<double>()))
  {
    PlacementError(what + " is not a finite number");
  }
  return value.get<double>();
}

// A JSON array of `count` finite numbers.
std::vector<double> PlacementNumbers(const json &value, std::size_t count,
                                     const std::string &what)
{
  if (!value.is_array() || value.size() != count)
  {
    PlacementError(what + " is not an array of " + std::to_string(count) + " numbers");
  }
  std::vector<double> numbers;
  for (std::size_t i = 0; i < count; i++)
  {
    numbers.push_back(PlacementNumber(value[i], what));
  }
  return numbers;
}

// The candidates of a placement in rank: a non-empty array of {"Build": a name,
// "Reading": [i_r, i_m] two integers not negative}, no other field.
std::vector<PlacementCandidate> PlacementCandidates(const json &value,
                                                    const std::string &where)
{
  if (!value.is_array() || value.empty())
  {
    PlacementError(where + ": Candidates is not a non-empty array");
  }
  std::vector<PlacementCandidate> candidates;
  for (const auto &c : value)
  {
    const auto &reading = c.is_object() ? c.value("Reading", json()) : json();
    const bool pair = reading.is_array() && reading.size() == 2 &&
                      std::all_of(reading.begin(), reading.end(),
                                  [](const json &i)
                                  {
                                    return i.is_number_integer() && !BeyondInt64(i) &&
                                           i.get<std::int64_t>() >= 0;
                                  });
    if (!c.is_object() || c.size() != 2 || !c.contains("Build") ||
        !c.at("Build").is_string() || c.at("Build").get<std::string>().empty() || !pair)
    {
      PlacementError(where + ": a candidate is not {Build: a name, Reading: [i_r, i_m]}");
    }
    candidates.push_back(
        {c.at("Build").get<std::string>(),
         {reading[0].get<std::int64_t>(), reading[1].get<std::int64_t>()}});
  }
  return candidates;
}

}  // namespace

std::vector<Placement> ParsePlacementList(const json &list)
{
  if (!list.is_object() || list.size() != 1 || !list.contains("Placements") ||
      !list.at("Placements").is_array())
  {
    PlacementError("not an object with the one field Placements (an array)");
  }
  const std::set<std::string> fields = {"Owner", "Candidates",    "O",         "M",
                                        "z",     "SubstrateSide", "OwnedSlots"};
  std::vector<Placement> placements;
  for (const auto &p : list.at("Placements"))
  {
    const std::string where = "placement " + std::to_string(placements.size());
    if (!p.is_object() || p.size() != fields.size() ||
        !std::all_of(fields.begin(), fields.end(),
                     [&](const auto &f) { return p.contains(f); }))
    {
      PlacementError(where + ": not an object of the fields Owner, Candidates, O, M, z, "
                             "SubstrateSide, OwnedSlots");
    }
    Placement placement;
    if (!p.at("Owner").is_number_integer() || p.at("Owner").get<std::int64_t>() < 0 ||
        (!placements.empty() &&
         p.at("Owner").get<std::int64_t>() <= placements.back().owner))
    {
      PlacementError(where + ": Owner is not an integer above the previous owner's");
    }
    placement.owner = p.at("Owner").get<std::int64_t>();
    placement.candidates = PlacementCandidates(p.at("Candidates"), where);
    const auto &side = p.at("SubstrateSide");
    if (!side.is_number_integer() || (side != -1 && side != 1))
    {
      PlacementError(where + ": SubstrateSide is not -1 or +1");
    }
    placement.substrate_side = side.get<int>();
    const auto O = PlacementNumbers(p.at("O"), 2, where + ": O");
    placement.origin = {O[0], O[1]};
    if (!p.at("M").is_array() || p.at("M").size() != 2)
    {
      PlacementError(where + ": M is not two rows");
    }
    const auto e1 = PlacementNumbers(p.at("M")[0], 2, where + ": M"),
               e2 = PlacementNumbers(p.at("M")[1], 2, where + ": M");
    placement.frame = {e1[0], e1[1], e2[0], e2[1]};
    // Page H4's bar: |M M^T - I| <= 1e-12 entrywise.
    const double m11 = e1[0] * e1[0] + e1[1] * e1[1], m22 = e2[0] * e2[0] + e2[1] * e2[1],
                 m12 = e1[0] * e2[0] + e1[1] * e2[1];
    if (!(std::abs(m11 - 1.0) <= 1.0e-12 && std::abs(m22 - 1.0) <= 1.0e-12 &&
          std::abs(m12) <= 1.0e-12))
    {
      PlacementError(where + ": M is not orthonormal to 1e-12");
    }
    placement.z = PlacementNumber(p.at("z"), where + ": z");
    const auto &slots = p.at("OwnedSlots");
    for (std::size_t i = 0; slots.is_array() && i < slots.size(); i++)
    {
      if (!slots[i].is_number_integer() || slots[i].get<int>() < 0 ||
          (i > 0 && slots[i].get<int>() <= placement.owned_slots.back()))
      {
        PlacementError(where + ": OwnedSlots is not increasing slot numbers");
      }
      placement.owned_slots.push_back(slots[i].get<int>());
    }
    if (!slots.is_array())
    {
      PlacementError(where + ": OwnedSlots is not an array");
    }
    placements.push_back(std::move(placement));
  }
  return placements;
}

std::vector<int> OwnerBlocks(std::span<const std::int64_t> work, int ranks)
{
  MFEM_VERIFY(ranks > 0, "Owner blocks need at least one rank!");
  using Wide = __int128;
  Wide total = 0;
  for (const auto w : work)
  {
    MFEM_VERIFY(w >= 0, "An owner's work is a triangle count!");
    total += w;
  }
  std::vector<int> rank(work.size(), 0);
  Wide before = 0;
  for (std::size_t o = 0; o < work.size(); o++)
  {
    // r W <= P w_o < (r + 1) W: r = floor(P w_o / W), exact in integers; an owner with
    // w_o = W (an owner of no work after all the work) takes the last rank, P - 1.
    rank[o] = (total > 0)
                  ? static_cast<int>(std::min<Wide>(ranks - 1, (before * ranks) / total))
                  : 0;
    before += work[o];
  }
  return rank;
}

std::vector<int> EntryBlocks(std::span<const std::int64_t> work,
                             std::span<const std::int64_t> first, int ranks)
{
  MFEM_VERIFY(work.size() == first.size(), "Entry blocks need one first row an item!");
  std::vector<std::size_t> order(work.size());
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::stable_sort(order.begin(), order.end(),
                   [&](std::size_t a, std::size_t b) { return first[a] < first[b]; });
  std::vector<std::int64_t> ordered(work.size());
  for (std::size_t k = 0; k < order.size(); k++)
  {
    ordered[k] = work[order[k]];
  }
  const auto blocks = OwnerBlocks(ordered, ranks);
  std::vector<int> rank(work.size(), 0);
  for (std::size_t k = 0; k < order.size(); k++)
  {
    rank[order[k]] = blocks[k];
  }
  return rank;
}

std::vector<std::int64_t> FirstCandidateRows(const StoreIndex &index,
                                             const std::vector<std::string> &names,
                                             MPI_Comm comm)
{
  const bool root = Mpi::Root(comm);
  auto n = static_cast<std::int64_t>(root ? names.size() : 0);
  Mpi::Broadcast(1, &n, 0, comm);
  std::vector<std::int64_t> rows(static_cast<std::size_t>(n), 0);
  if (root)
  {
    std::map<std::string, std::int64_t> row_of;  // a name's first row
    for (std::size_t r = 0; r < index.rows.size(); r++)
    {
      row_of.emplace(index.rows[r].name, static_cast<std::int64_t>(r));
    }
    const auto none = static_cast<std::int64_t>(index.rows.size());
    for (std::size_t i = 0; i < names.size(); i++)
    {
      const auto it = row_of.find(names[i]);
      rows[i] = (it != row_of.end()) ? it->second : none;
    }
  }
  Mpi::Broadcast(static_cast<int>(n), rows.data(), 0, comm);
  return rows;
}

namespace
{

// M2's bytes (IndexRowsOfNames): an integer as its 8 bytes; a text as its size, then it.
void PutInt(std::vector<char> &out, std::int64_t v)
{
  const auto *p = reinterpret_cast<const char *>(&v);
  out.insert(out.end(), p, p + sizeof(v));
}
void PutText(std::vector<char> &out, std::string_view s)
{
  PutInt(out, static_cast<std::int64_t>(s.size()));
  out.insert(out.end(), s.begin(), s.end());
}
std::int64_t GetInt(const std::vector<char> &in, std::size_t &at)
{
  MFEM_VERIFY(sizeof(std::int64_t) <= in.size() - at, "The index's rows end early!");
  std::int64_t v = 0;
  std::memcpy(&v, in.data() + at, sizeof(v));
  at += sizeof(v);
  return v;
}
std::string GetText(const std::vector<char> &in, std::size_t &at)
{
  const auto n = static_cast<std::size_t>(GetInt(in, at));
  MFEM_VERIFY(n <= in.size() - at, "The index's rows end early!");
  std::string s(in.data() + at, n);
  at += n;
  return s;
}

// The rows of T of a stored archive from T's NPY header alone (npy::ReadNpzMemberHeader:
// the end record, the central directory, T's local and NPY headers; review MINOR-7), 0
// where it gives none (the build is refused when its rank reads it).
std::int64_t StoredTriangles(const fs::path &npz)
{
  try
  {
    const auto header = npy::ReadNpzMemberHeader(npz, "T.npy");
    return (header.shape.size() == 2) ? static_cast<std::int64_t>(header.shape[0]) : 0;
  }
  catch (const std::exception &)
  {
  }
  return 0;
}

// The index's header for every rank: its refusal, Test, R, its fields without the lists.
std::vector<char> IndexHeaderBytes(const StoreIndex &index)
{
  std::vector<char> out;
  PutInt(out, index.refusal ? 1 : 0);
  PutText(out, index.refusal ? index.refusal->check : "");
  PutText(out, index.refusal ? index.refusal->what : "");
  PutInt(out, index.test ? 1 : 0);
  std::int64_t R = 0;
  std::memcpy(&R, &index.matching_radius, sizeof(R));
  PutInt(out, R);
  json fields = index.fields.is_object() ? json::object() : index.fields;
  for (auto item = index.fields.begin(); fields.is_object() && item != index.fields.end();
       ++item)
  {
    if (item.key() != "Entries3D" && item.key() != "Sections")
    {
      fields[item.key()] = item.value();
    }
  }
  PutText(out, fields.dump());
  return out;
}

// The rows a rank asked for (`asked`: its names, as texts) and of each listed one's checked
// box parent, in the index's order, then the key refusals of their keys; with `with_files`,
// then the listed names' checked files (`sent`: which), by name. `rows_of`: each name's
// rows. A listed name whose rows pin other bytes than `checked` holds goes without files
// and parent, its rows pinning an empty sha256 (refused by its rank), unless kServed sends
// its kept files: then under the checked sha256. A listed name `checked` does not hold, or
// kept without the files kHeld asks, throws (a defect).
void PutRowsAsked(const StoreIndex &index, const CheckedEntries &checked,
                  const std::map<std::string, std::vector<std::size_t>> &rows_of,
                  const std::vector<char> &asked, std::size_t at, std::size_t end,
                  bool with_files, CheckedFilesSent sent, std::vector<char> &out)
{
  std::set<std::size_t> rows;
  std::set<std::string> unlisted;  // asked, checked by the store read, no longer listed
  std::map<std::size_t, const std::string *> pin;  // a row's sha256 sent, if not its own
  const std::string changed;                       // no bytes hash to it
  std::map<std::string, const EntryFiles *> files;
  while (at < end)
  {
    const std::string name = GetText(asked, at);
    const auto it = rows_of.find(name);
    const auto c = checked.find(name);
    if (it == rows_of.end())
    {
      if (c != checked.end())
      {
        unlisted.insert(name);  // held refused (JSON-SHA) by its rank
      }
      continue;  // not listed: held refused (LISTING) by its rank
    }
    if (c == checked.end())
    {
      throw std::runtime_error("the index lists build " + name +
                               ", but the store read before the solve did not check that "
                               "entry.json");
    }
    const bool kept = c->second.files.has_value();
    if (with_files && sent == CheckedFilesSent::kHeld && !kept)
    {
      throw std::runtime_error("the store read before the solve kept no files of build " +
                               name + ", which the section pass holds");
    }
    const bool served = with_files && sent == CheckedFilesSent::kServed && kept;
    const bool changes =
        std::any_of(it->second.begin(), it->second.end(), [&](std::size_t r)
                    { return index.rows[r].entry_json_sha256 != c->second.sha256; });
    rows.insert(it->second.begin(), it->second.end());
    for (const auto r : it->second)
    {
      if (served || changes)
      {
        pin[r] = served ? &c->second.sha256 : &changed;
      }
    }
    if (changes && !served)
    {
      continue;  // held refused (JSON-SHA) by its rank: no parent, no files
    }
    const auto p = rows_of.find(c->second.parent);
    if (!c->second.parent.empty() && p != rows_of.end())
    {
      rows.insert(p->second.begin(), p->second.end());
    }
    if (with_files && kept)
    {
      files.emplace(name, &*c->second.files);
    }
  }
  std::set<std::string> keys;
  PutInt(out, static_cast<std::int64_t>(rows.size()));
  for (const auto r : rows)
  {
    const auto &row = index.rows[r];
    const auto p = pin.find(r);
    const std::string &sha = (p != pin.end()) ? *p->second : row.entry_json_sha256;
    for (const auto *text : {&row.family, &row.key, &row.kind, &row.name, &sha, &row.state})
    {
      PutText(out, *text);
    }
    PutInt(out, row.served ? 1 : 0);
    PutInt(out, row.rank ? 1 : 0);
    PutInt(out, row.rank.value_or(0));
    keys.insert(row.key);
  }
  std::erase_if(keys,
                [&](const std::string &k) { return !index.key_refusals.contains(k); });
  PutInt(out, static_cast<std::int64_t>(keys.size()));
  for (const auto &key : keys)
  {
    const auto &refusal = index.key_refusals.at(key);
    for (const auto *text : {&key, &refusal.check, &refusal.what})
    {
      PutText(out, *text);
    }
  }
  PutInt(out, static_cast<std::int64_t>(unlisted.size()));
  for (const auto &name : unlisted)
  {
    PutText(out, name);
  }
  if (with_files)
  {
    PutInt(out, static_cast<std::int64_t>(files.size()));
    for (const auto &[name, f] : files)
    {
      PutText(out, name);
      PutInt(out, (f->json ? 1 : 0) + 2 * f->npz + 4 * f->npz_unknown);
      PutText(out, f->json ? *f->json : std::string());
    }
  }
}

// A rank's index of the header and its rows (IndexHeaderBytes, PutRowsAsked); with
// `files`, its names' files after them.
StoreIndex IndexOfBytes(const std::vector<char> &header, const std::vector<char> &rows,
                        std::map<std::string, EntryFiles> *files)
{
  StoreIndex index;
  std::size_t at = 0;
  const bool refused = GetInt(header, at) != 0;
  StoreRefusal refusal{GetText(header, at)};
  refusal.what = GetText(header, at);
  index.refusal = refused ? std::optional(refusal) : std::nullopt;
  index.test = GetInt(header, at) != 0;
  const std::int64_t R = GetInt(header, at);
  std::memcpy(&index.matching_radius, &R, sizeof(R));
  index.fields = json::parse(GetText(header, at));
  at = 0;
  for (auto n = GetInt(rows, at); n > 0; n--)
  {
    auto &row = index.rows.emplace_back();
    for (auto *text :
         {&row.family, &row.key, &row.kind, &row.name, &row.entry_json_sha256, &row.state})
    {
      *text = GetText(rows, at);
    }
    row.served = GetInt(rows, at) != 0;
    const bool ranked = GetInt(rows, at) != 0;
    const std::int64_t rank = GetInt(rows, at);
    row.rank = ranked ? std::optional(rank) : std::nullopt;
  }
  for (auto n = GetInt(rows, at); n > 0; n--)
  {
    const std::string key = GetText(rows, at);
    StoreRefusal refusal{GetText(rows, at)};
    refusal.what = GetText(rows, at);
    index.key_refusals.emplace(key, std::move(refusal));
  }
  for (auto n = GetInt(rows, at); n > 0; n--)
  {
    index.checked_unlisted.insert(GetText(rows, at));
  }
  for (auto n = files ? GetInt(rows, at) : 0; n > 0; n--)
  {
    const std::string name = GetText(rows, at);
    const std::int64_t flags = GetInt(rows, at);
    EntryFiles f;
    f.json = GetText(rows, at);
    f.json = (flags & 1) ? f.json : std::nullopt;
    f.npz = (flags & 2) != 0, f.npz_unknown = (flags & 4) != 0;
    files->emplace(name, std::move(f));
  }
  MFEM_VERIFY(at == rows.size(), "The index's rows hold more than they list!");
  return index;
}

}  // namespace

StoreIndex IndexRowsOfNames(const StoreIndex &index, const CheckedEntries &checked,
                            const std::vector<std::string> &names, MPI_Comm comm,
                            std::map<std::string, EntryFiles> *files, CheckedFilesSent sent)
{
  std::vector<char> asked;  // the rank's names (no entry.json is opened for them)
  for (const auto &name : names)
  {
    PutText(asked, name);
  }
  // A failure of the root's rows or of a rank's parse is thrown after the collectives below
  // (review A, MINOR-7): every rank takes part in them, the caller tells the stop on every
  // rank.
  std::exception_ptr failed;
  Mpi::LargeGatherPlan plan;
  const auto all = Mpi::GatherLarge(asked, 0, comm, &plan);
  std::vector<char> header, rows;
  std::vector<std::int64_t> counts(plan.counts.size(), 0);
  if (Mpi::Root(comm))
  {
    try
    {
      header = IndexHeaderBytes(index);
      std::map<std::string, std::vector<std::size_t>> rows_of;  // each name's rows
      for (std::size_t r = 0; r < index.rows.size(); r++)
      {
        rows_of[index.rows[r].name].push_back(r);
      }
      for (std::size_t q = 0; q < counts.size(); q++)
      {
        const auto start = rows.size(), at = static_cast<std::size_t>(plan.offsets[q]);
        PutRowsAsked(index, checked, rows_of, all, at,
                     at + static_cast<std::size_t>(plan.counts[q]), files != nullptr, sent,
                     rows);
        counts[q] = static_cast<std::int64_t>(rows.size() - start);
      }
    }
    catch (...)
    {
      failed = std::current_exception();
      header.clear(), rows.clear(), std::fill(counts.begin(), counts.end(), 0);
    }
  }
  // The header's size, or -1 where the root failed: the other ranks then parse nothing and
  // return no rows (the caller tells the root's stop on every rank).
  auto bytes = failed ? std::int64_t{-1} : static_cast<std::int64_t>(header.size());
  Mpi::Broadcast(1, &bytes, 0, comm);
  header.resize(static_cast<std::size_t>(std::max<std::int64_t>(bytes, 0)));
  Mpi::Broadcast(static_cast<int>(header.size()), header.data(), 0, comm);
  auto scattered = Mpi::ScattervLarge(rows, counts, 0, comm);
  if (failed)
  {
    std::rethrow_exception(failed);
  }
  return (bytes < 0) ? StoreIndex() : IndexOfBytes(header, scattered, files);
}

std::vector<std::int64_t> PlacementWork(const fs::path &store, const StoreIndex &index,
                                        const std::vector<Placement> &placements,
                                        MPI_Comm comm)
{
  std::vector<std::int64_t> work(placements.size(), 0);
  // The root: the BUILT names as one set, each placement's first BUILT candidate and the
  // distinct builds in the order first needed (one a line).
  std::vector<std::int64_t> build_of(placements.size(), -1);  // -1: no BUILT candidate
  std::string names;
  std::int64_t distinct = 0;
  if (Mpi::Root(comm))
  {
    std::set<std::string_view> built;
    for (const StoreIndexRow &r : index.rows)
    {
      if (r.state == "BUILT")
      {
        built.insert(r.name);
      }
    }
    std::map<std::string_view, std::int64_t> at;
    for (std::size_t p = 0; p < placements.size(); p++)
    {
      const auto &cs = placements[p].candidates;
      const auto c = std::find_if(cs.begin(), cs.end(), [&](const PlacementCandidate &x)
                                  { return built.contains(x.build); });
      if (c != cs.end())
      {
        const auto [it, added] = at.emplace(c->build, distinct);
        names += added ? c->build + '\n' : std::string();
        distinct += added ? 1 : 0;
        build_of[p] = it->second;
      }
    }
  }
  // Every rank: the distinct builds' stored triangles, build i read by rank i mod the ranks
  // (StoredTriangles never throws), one integer sum; the root's work, broadcast.
  Mpi::Broadcast(1, &distinct, 0, comm);
  auto n = static_cast<std::int64_t>(names.size());
  Mpi::Broadcast(1, &n, 0, comm);
  names.resize(static_cast<std::size_t>(n));
  Mpi::BroadcastLarge(n, names.data(), 0, comm);
  std::vector<std::int64_t> triangles(static_cast<std::size_t>(distinct), 0);
  const auto P = static_cast<std::size_t>(Mpi::Size(comm));
  const auto rank = static_cast<std::size_t>(Mpi::Rank(comm));
  for (std::size_t i = 0, at = 0; i < triangles.size(); i++, at = names.find('\n', at) + 1)
  {
    const std::string build = names.substr(at, names.find('\n', at) - at);
    triangles[i] = (i % P == rank) ? StoredTriangles(store / build / "entry.npz") : 0;
  }
  Mpi::GlobalSum(static_cast<int>(triangles.size()), triangles.data(), comm);
  for (std::size_t p = 0; Mpi::Root(comm) && p < placements.size(); p++)
  {
    work[p] = (build_of[p] >= 0) ? triangles[static_cast<std::size_t>(build_of[p])] : 0;
  }
  Mpi::Broadcast(static_cast<int>(work.size()), work.data(), 0, comm);
  return work;
}

namespace
{

// Hold one build: read once (a name the index does not list held refused, LISTING; one
// whose row pins an empty sha256, JSON-SHA); with `files`, read from its files there
// (IndexRowsOfNames').
void HoldOne(HeldEntries &held, const fs::path &store, const StoreIndex &index,
             const std::string &name, const StoreReadOptions &options,
             const std::map<std::string, EntryFiles> *files = nullptr)
{
  if (held.builds.contains(name))
  {
    return;
  }
  const auto refused = [&](const StoreIndexRow &row, std::string what)
  {
    StoredBuild build;
    build.row = row;
    build.refusal = StoreRefusal{kHashChecks[0], std::move(what)};
    held.builds.emplace(name, std::move(build));
  };
  if (index.refusal)  // the serving's read of the index refused: no pin of record on disk
  {
    StoreIndexRow row;
    row.name = name;
    refused(row, std::string(kUnreadableWord) + ": " + name +
                     ": the index refused at the " + "serving's read (" +
                     index.refusal->check + ")");
    return;
  }
  const auto listed = std::count_if(index.rows.begin(), index.rows.end(),
                                    [&](const StoreIndexRow &r) { return r.name == name; });
  // Not listed: LISTING; JSON-SHA where the store read checked it (a re-written index).
  if (listed == 0)
  {
    StoredBuild build;
    build.row.name = name;
    build.refusal =
        index.checked_unlisted.contains(name)
            ? StoreRefusal{kHashChecks[0],
                           name + ": not listed in the index at the serving's read"}
            : StoreRefusal{"LISTING", name + ": not listed in the index"};
    held.builds.emplace(name, std::move(build));
    return;
  }
  const auto &row = *std::find_if(index.rows.begin(), index.rows.end(),
                                  [&](const StoreIndexRow &r) { return r.name == name; });
  if (row.entry_json_sha256.empty())  // IndexRowsOfNames' changed build: never read
  {
    StoredBuild build;
    build.row = row;
    build.refusal =
        StoreRefusal{"JSON-SHA", name + ": its row pins other bytes than the store read's"};
    held.builds.emplace(name, std::move(build));
    return;
  }
  const auto sent =
      files ? files->find(name) : std::map<std::string, EntryFiles>::const_iterator();
  if (files && sent == files->end())
  {
    throw std::logic_error("no files of the listed build " + name + " came with its rows");
  }
  // No kept files (a 3D build): its entry.json read now and checked against the pin the
  // store read checked right after the read, before any parse (JSON-SHA; UNREADABLE where
  // it cannot be read); those bytes then read as the build (R2 again, equal).
  EntryFiles own;
  own.json = files ? std::nullopt : FileBytes(store / name / "entry.json");
  own.npz_unknown = true;  // its archive looked for where the read asks, as before
  held.reads++;
  if (!files && (!own.json || Sha256Hex(*own.json) != row.entry_json_sha256))
  {
    refused(row, own.json ? name
                          : std::string(kUnreadableWord) + ": " + name +
                                ": no entry.json at the serving's read");
    return;
  }
  held.builds.emplace(name, ReadStoredBuild(store, index, row, listed > 1, options,
                                            files ? &sent->second : &own));
}

}  // namespace

void HoldEntries(HeldEntries &held, const fs::path &store, const StoreIndex &index,
                 const std::vector<std::string> &names, const StoreReadOptions &options,
                 const std::map<std::string, EntryFiles> *files)
{
  const std::set<std::string> wanted(names.begin(), names.end());
  std::erase_if(held.builds, [&](const auto &b) { return !wanted.contains(b.first); });
  for (const auto &name : wanted)
  {
    HoldOne(held, store, index, name, options, files);
  }
}

bool UnreadableRefusal(const StoreRefusal &refusal)
{
  return refusal.what.starts_with(kUnreadableWord);
}

HashRefusals HashRefusedBuilds(const HeldEntries &held)
{
  HashRefusals refused;
  for (const auto &[name, build] : held.builds)
  {
    for (std::size_t k = 0; k < kHashChecks.size(); k++)
    {
      const bool by = build.refusal && build.refusal->check == kHashChecks[k];
      refused.holds[k] += by ? 1.0 : 0.0;
      refused.unreadable[k] += (by && UnreadableRefusal(*build.refusal)) ? 1.0 : 0.0;
      if (by)
      {
        refused.builds[k].insert(name);
      }
    }
  }
  return refused;
}

void SumHashRefusals(HashRefusals &refused, MPI_Comm comm)
{
  std::array<double, 4> n = {refused.holds[0], refused.holds[1], refused.unreadable[0],
                             refused.unreadable[1]};
  Mpi::GlobalSum(4, n.data(), comm);
  refused.holds = {n[0], n[1]}, refused.unreadable = {n[2], n[3]};
  if (n[0] == 0.0 && n[1] == 0.0)
  {
    return;  // an unchanged library: no names to join, no collective more
  }
  std::vector<char>
      mine;  // this rank's refused builds, a line each: the check's index, name
  for (std::size_t k = 0; k < refused.builds.size(); k++)
  {
    for (const auto &name : refused.builds[k])
    {
      mine.push_back(static_cast<char>('0' + k));
      mine.insert(mine.end(), name.begin(), name.end());
      mine.push_back('\n');
    }
  }
  std::vector<char> all = Mpi::GatherLarge(mine, 0, comm);
  auto size = static_cast<std::int64_t>(all.size());
  Mpi::Broadcast(1, &size, 0, comm);
  all.resize(static_cast<std::size_t>(size));
  Mpi::BroadcastLarge(size, all.data(), 0, comm);
  refused.builds = {};
  for (auto at = all.begin(); at != all.end();)
  {
    const auto end = std::find(at, all.end(), '\n');
    refused.builds.at(static_cast<std::size_t>(*at - '0')).emplace(at + 1, end);
    at = (end == all.end()) ? end : end + 1;
  }
}

std::string LibraryChangedWords(const HashRefusals &refused)
{
  if (refused.holds[0] == 0.0 && refused.holds[1] == 0.0)
  {
    return {};
  }
  const auto clause = [&](std::size_t k)
  {
    const auto &b = refused.builds[k];
    std::string s = fmt::format("{} {:.0f} holds of {} build{}", kHashChecks[k],
                                refused.holds[k], b.size(), (b.size() == 1) ? "" : "s");
    if (refused.unreadable[k] > 0.0)
    {
      s += fmt::format(", {:.0f} of the holds {} (the file not on disk or not readable)",
                       refused.unreadable[k], kUnreadableWord);
    }
    return b.empty() ? s : s + ", the first " + *b.begin();
  };
  return fmt::format(
      "; THE LIBRARY CHANGED UNDER THE RUN: builds refused at the serving by "
      "the store's hash checks, summed over the ranks, {} (an entry.json other "
      "than the one the store read checked before the solve), {} (an archive "
      "other than the one its entry.json pins: changed since it was written): "
      "nothing of them served, their pieces served by the next candidate or raw",
      clause(0), clause(1));
}

std::string ContactsChangedWords(const HashRefusals &refused)
{
  if (refused.holds[1] == 0.0)
  {
    return {};
  }
  const auto &b = refused.builds[1];
  return fmt::format(
      "; THE LIBRARY CHANGED: the contacts' read refused {:.0f} 3D entr{} by {} (an "
      "archive "
      "other than the one its entry.json pins: changed since it was written){}{}: their "
      "owners passed on to the next candidate in rank",
      refused.holds[1], (refused.holds[1] == 1.0) ? "y" : "ies", kHashChecks[1],
      (refused.unreadable[1] > 0.0)
          ? fmt::format(", {:.0f} of them {} (the file not on disk or not readable)",
                        refused.unreadable[1], kUnreadableWord)
          : std::string(),
      b.empty() ? std::string() : ", the first " + *b.begin());
}

void CountContactsRefusal(HashRefusals &refused, const SheetContacts &contacts,
                          const std::string &name)
{
  if (contacts.refusal && contacts.refusal->check == kHashChecks[1])
  {
    refused.holds[1] += 1.0;
    refused.unreadable[1] += UnreadableRefusal(*contacts.refusal) ? 1.0 : 0.0;
    refused.builds[1].insert(name);
  }
}

std::optional<PlacedFrame> ComposePlacedFrame(const Placement &placement,
                                              const std::array<std::int64_t, 2> &reading,
                                              const StoredBuild &build)
{
  const auto &e = build.entry, &problem = e.at("problem");
  const std::size_t readings = problem.is_null() ? 1 : problem.at("frames").size();
  if (reading[0] < 0 || reading[1] < 0 || static_cast<std::size_t>(reading[0]) >= readings)
  {
    return std::nullopt;  // READING
  }
  std::array<double, 2> Or = {0.0, 0.0};
  std::array<double, 4> Mr = {1.0, 0.0, 0.0, 1.0};
  if (!problem.is_null())
  {
    const auto &f = problem.at("frames")[static_cast<std::size_t>(reading[0])];
    Or = {f.at("O")[0].get<double>(), f.at("O")[1].get<double>()};
    Mr = {f.at("M")[0][0].get<double>(), f.at("M")[0][1].get<double>(),
          f.at("M")[1][0].get<double>(), f.at("M")[1][1].get<double>()};
  }
  const auto &Mm = placement.frame;
  PlacedFrame placed;
  auto &Mp = placed.frame;  // (M_r^T M_m)_ik = M_r[0][i] M_m[0][k] + M_r[1][i] M_m[1][k]
  for (int i = 0; i < 2; i++)
  {
    for (int k = 0; k < 2; k++)
    {
      Mp[2 * i + k] = Mr[i] * Mm[k] + Mr[2 + i] * Mm[2 + k];
    }
  }
  for (int k = 0; k < 2; k++)
  {
    placed.origin[k] = placement.origin[k] - (Or[0] * Mp[k] + Or[1] * Mp[2 + k]);
  }
  placed.z_member = placement.z;
  placed.z0 = e.at("frame").at("z0").get<double>();
  placed.s_z = (placement.substrate_side == e.at("substrate_side").get<int>()) ? 1 : -1;
  return placed;
}

std::array<double, 3> PlacedPoint(const PlacedFrame &f, const double *x)
{
  const auto &M = f.frame;
  return {f.origin[0] + (x[0] * M[0] + x[1] * M[2]),
          f.origin[1] + (x[0] * M[1] + x[1] * M[3]), f.z_member + f.s_z * (x[2] - f.z0)};
}

std::array<double, 3> PlacedNormal(const PlacedFrame &f, const double *n)
{
  const auto &M = f.frame;
  return {n[0] * M[0] + n[1] * M[2], n[0] * M[1] + n[1] * M[3], f.s_z * n[2]};
}

int SectionStationSz(int member_substrate_side)
{
  if (member_substrate_side != 1 && member_substrate_side != -1)
  {
    throw std::invalid_argument("SectionStationSz: a substrate side of +1 or -1");
  }
  return -member_substrate_side;
}

void ServeCandidates(std::vector<Placement> &block, HeldEntries &held,
                     const fs::path &store, const StoreIndex &index,
                     const StoreReadOptions &options)
{
  for (auto &p : block)
  {
    p.build.clear();
    p.fallback.clear();
    p.passed_over.clear();
    bool built = false, not_built = false;  // among the candidates' index rows
    for (const auto &c : p.candidates)
    {
      const auto row =
          std::find_if(index.rows.begin(), index.rows.end(),
                       [&](const StoreIndexRow &r) { return r.name == c.build; });
      built = built || (row != index.rows.end() && row->state == "BUILT");
      not_built = not_built || (row != index.rows.end() && row->state == "NOT-BUILT");
      // A candidate the store read checked that the index no longer lists goes to HoldOne:
      // held refused by JSON-SHA (the library changed under the run), counted.
      const bool unlisted =
          row == index.rows.end() && index.checked_unlisted.contains(c.build);
      std::string word;  // why this candidate is passed over (none: it serves)
      if (!index.refusal && !unlisted &&
          (row == index.rows.end() || row->state != "BUILT" || row->family != "3D" ||
           (!index.test && !row->served)))
      {  // never read for it: only a key's served (SCH-R22) BUILT (R10) 3D build serves
        word = (row == index.rows.end()) ? "LISTING"
               : (row->state != "BUILT") ? row->state
               : (row->family != "3D")   ? "FAMILY"
                                         : "SERVED";
      }
      else
      {
        HoldOne(held, store, index, c.build, options);
        const auto &b = held.builds.at(c.build);  // BOX: built for a box, in no scan (I4)
        word = b.refusal                                             ? b.refusal->check
               : !b.entry.at("box_of").is_null()                     ? "BOX"
               : (!b.has_arrays || b.stored.wall_dimension != 2)     ? "FAMILY"
               : ComposePlacedFrame(p, c.reading, b) == std::nullopt ? "READING"
                                                                     : "";
      }
      if (word.empty())
      {
        p.build = c.build;
        p.reading = c.reading;
        break;
      }
      p.passed_over.push_back(word);
    }
    p.fallback = !p.build.empty() ? "" : (!built && not_built) ? "NOT-BUILT" : "STAMP";
  }
}

GroupPotentials ReadGroupPotentials(const StoredBuild &build,
                                    std::span<const double> vertex_values,
                                    double excitation_potential,
                                    std::span<const std::uint8_t> masked)
{
  const auto &group = build.stored.group;
  MFEM_VERIFY(build.has_arrays && vertex_values.size() == group.size() &&
                  build.sheet.size() == group.size(),
              "Group potentials need a read 3D build and one value per wall vertex!");
  if (!masked.empty() && masked.size() != group.size())
  {
    throw std::invalid_argument("ReadGroupPotentials: one mask flag a wall vertex");
  }
  const auto G = static_cast<std::size_t>(build.stored.groups);
  GroupPotentials read;
  read.potential.assign(G, 0.0);
  read.spread.assign(G, 0.0);
  std::vector<std::size_t> contacts(G, 0);
  const auto sheet_contact = [&](std::size_t v)
  {
    return group[v] >= 0 && static_cast<std::size_t>(group[v]) < G && build.sheet[v] == 1 &&
           (masked.empty() || masked[v] == 0);
  };
  for (std::size_t v = 0; v < group.size(); v++)
  {
    if (sheet_contact(v))
    {
      read.potential[group[v]] += vertex_values[v];
      contacts[group[v]]++;
    }
  }
  for (std::size_t k = 0; k < G; k++)
  {
    read.potential[k] = contacts[k] ? read.potential[k] / static_cast<double>(contacts[k])
                                    : std::numeric_limits<double>::quiet_NaN();
  }
  // The spread: the largest difference of two reads of the group (a planted group on two
  // conductors at 0 and 1 reads 1), NaN when a read is not finite.
  std::vector<double> low(G, std::numeric_limits<double>::infinity()),
      high(G, -std::numeric_limits<double>::infinity());
  for (std::size_t v = 0; v < group.size(); v++)
  {
    if (sheet_contact(v))
    {
      const auto k = static_cast<std::size_t>(group[v]);
      low[k] = std::min(low[k], vertex_values[v]);
      high[k] = std::max(high[k], vertex_values[v]);
      read.spread[k] = (std::isfinite(read.spread[k]) && std::isfinite(vertex_values[v]))
                           ? high[k] - low[k]
                           : std::numeric_limits<double>::quiet_NaN();
    }
  }
  const double drive = std::abs(excitation_potential);
  const double bar = kRoundOffBar * drive;  // WR-R83: over the drive, no floor
  for (std::size_t k = 0; k < G; k++)
  {
    read.conductors = read.conductors || !std::isfinite(read.potential[k]) ||
                      !std::isfinite(read.spread[k]) || read.spread[k] > bar;
    if (std::isfinite(read.spread[k]))
    {
      const double r = (read.spread[k] > 0.0) ? read.spread[k] / drive : 0.0;
      read.spread_over_drive =
          std::isnan(read.spread_over_drive) ? r : std::max(read.spread_over_drive, r);
    }
  }
  return read;
}

namespace
{

// A dump record as bytes (native binary64 and integers; a gather within one run only).
void PackRecord(const OwnerDumpRecord &r, std::string &out)
{
  const auto put = [&](const void *data, std::size_t bytes)
  {
    if (bytes > 0)
    {
      out.append(static_cast<const char *>(data), bytes);
    }
  };
  const auto put_size = [&](std::uint64_t n) { put(&n, sizeof(n)); };
  put(&r.owner, sizeof(r.owner));
  put(&r.field, sizeof(r.field));
  put_size(r.entry.size());
  put(r.entry.data(), r.entry.size());
  for (const auto *a : {&r.vertex_values, &r.load, &r.group_potentials, &r.amplitudes})
  {
    put_size(a->size());
    put(a->data(), a->size() * sizeof(double));
  }
  put_size(r.energies.size());
  for (const auto &[type, energy] : r.energies)
  {
    put_size(type.size());
    put(type.data(), type.size());
    put(&energy, sizeof(energy));
  }
}

// The record packed at `at` (advanced past it).
OwnerDumpRecord UnpackRecord(const std::string &in, std::size_t &at)
{
  const auto get = [&](void *data, std::size_t bytes)
  {
    MFEM_VERIFY(at + bytes <= in.size(), "A gathered dump record is cut short!");
    if (bytes > 0)
    {
      std::memcpy(data, in.data() + at, bytes);
    }
    at += bytes;
  };
  const auto get_size = [&]()
  {
    std::uint64_t n = 0;
    get(&n, sizeof(n));
    return static_cast<std::size_t>(n);
  };
  OwnerDumpRecord r;
  get(&r.owner, sizeof(r.owner));
  get(&r.field, sizeof(r.field));
  r.entry.resize(get_size());
  get(r.entry.data(), r.entry.size());
  for (auto *a : {&r.vertex_values, &r.load, &r.group_potentials, &r.amplitudes})
  {
    a->resize(get_size());
    get(a->data(), a->size() * sizeof(double));
  }
  r.energies.resize(get_size());
  for (auto &[type, energy] : r.energies)
  {
    type.resize(get_size());
    get(type.data(), type.size());
    get(&energy, sizeof(energy));
  }
  return r;
}

}  // namespace

std::vector<OwnerDumpRecord>
GatherOwnerDumpRecords(const std::vector<OwnerDumpRecord> &records, MPI_Comm comm)
{
  std::string packed;
  for (const auto &r : records)
  {
    PackRecord(r, packed);
  }
  // The byte counts summed over the ranks in 64 bits and checked on every rank before the
  // gather (a refusal on one rank alone would leave the others in the gather).
  const std::int64_t mine = static_cast<std::int64_t>(packed.size());
  std::int64_t total = 0;
  MPI_Allreduce(&mine, &total, 1, MPI_INT64_T, MPI_SUM, comm);
  MFEM_VERIFY(total <= std::numeric_limits<int>::max(),
              "The gathered dump records exceed one gather!");
  const int size = Mpi::Size(comm), bytes = static_cast<int>(mine);
  std::vector<int> counts(Mpi::Root(comm) ? size : 0), offsets(counts.size() + 1, 0);
  MPI_Gather(&bytes, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  for (std::size_t r = 0; r < counts.size(); r++)
  {
    offsets[r + 1] = offsets[r] + counts[r];
  }
  std::string all(Mpi::Root(comm) ? offsets.back() : 0, '\0');
  MPI_Gatherv(packed.data(), bytes, MPI_CHAR, all.data(), counts.data(), offsets.data(),
              MPI_CHAR, 0, comm);
  std::vector<OwnerDumpRecord> gathered;
  for (std::size_t at = 0; at < all.size();)
  {
    gathered.push_back(UnpackRecord(all, at));
  }
  std::stable_sort(gathered.begin(), gathered.end(), [](const auto &a, const auto &b)
                   { return std::tie(a.owner, a.field) < std::tie(b.owner, b.field); });
  return gathered;
}

}  // namespace palace::identv2
