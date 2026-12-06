// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_ARM_TABLE_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_ARM_TABLE_HPP

#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace palace::identv2
{

//
// THE ARM TABLE OF THE VALUE-PROVIDER MAP (package P3, design note 4): the rule lane's
// arms_r18.json, embedded at build byte for byte
// (palace/models/identificationv2_arms_r18.json) and read as the pinned provider_r16_h.py
// reads it (load_arms, arm_table, UNMEASURED_R, PB_CAP_R and the keys its functions read;
// status14.py's brackets and compound_proven). Lengths in R, angles in degrees. The table
// is data: no code constant repeats a value of it and no configuration key, file or
// environment variable reads or replaces it.
//

// The statement's sha256 of the table (arms_r18.json): the embedded text must hash to it.
extern const std::string_view kArmTableSha256;

// A class kind: V a vertex (par = its angle, deg); F a convex fillet and U a convex U-turn
// (par = the arc radius, R).
enum class ArmKind
{
  V,
  F,
  U
};

// A class of 'classes' [provider_r16_h.py load_arms, arm_table]: its arm of the WAY 'arm'
// (the product reads no other way) and its tail (nullopt = the file's None); the EFFECTIVE
// arm and tail are the largest over the classes of the same kind and sign that are not more
// severe (a vertex of no larger angle, a fillet of no smaller radius; R11.A-3), the tail
// nullopt when any of theirs is.
struct ArmClass
{
  std::string name;
  ArmKind kind;
  double par;
  bool convex;
  double arm;
  std::optional<double> tail;
  std::string status;
  double effective_arm;
  std::optional<double> effective_tail;
};

// An entry of 'facing' [provider_r16_i.py in_facing_domain]: the proven facing domain of a
// corner class at a gap in [g_lo, g_hi] (R): kind "V" a vertex within tol of deg (deg); any
// other kind is refused by name where the map reaches it (TableUnsupported, R19I-R31 Q5).
struct FacingEntry
{
  std::string kind;
  double deg;
  double tol;
  bool convex;
  double g_lo;
  double g_hi;
};

// An entry of 'brackets' [status14.py status_of]: an inherited class cls whose reading lies
// in (lo, hi) (deg) is BRACKETED.
struct ArmBracket
{
  std::string cls;
  std::string kind;
  bool convex;
  double lo;
  double hi;
};

// An entry of 'window_classes' [provider_r16_h.py _window_class]: sub-clusters of the kind
// and sign turning in (lo, hi] (deg) are served as windows (R14.B-5).
struct WindowClass
{
  std::string kind;
  bool convex;
  double lo;
  double hi;
};

// An entry of 'class_edges' [provider_r16_h.py _class_edges_near]: a class edge at deg with
// its band (deg) where the provider changes (R15.A-1).
struct ClassEdge
{
  std::string kind;
  bool convex;
  double deg;
  double band_deg;
};

// The mesh-dependent region [provider_r16_i.py SCOPE_LIMIT15, mesh_dependent]: the table's
// 'scope_limit_r16', else its 'scope_limit_r10' (kNone when neither is a non-empty object):
// with 'deg' a bound per angle of a grid (r_max_R[k] at deg[k]; R16.B-4); without it the
// single form kSingle, refused by name when reached (R19I-R31 Q5); band = its 'band'
// (absent: false).
struct ScopeLimit
{
  enum class Form
  {
    kNone,
    kPerAngle,
    kSingle
  };
  Form form = Form::kNone;
  std::vector<double> deg;
  std::vector<double> r_max_R;
  bool band = false;
};

// A form of the table no branch of the pinned statement serves (R19I-R31 Q5, list item 28:
// a scope limit without 'deg', a facing entry of a kind other than V), thrown where the
// statement reaches it: the provider stage stops by its text, the field named.
struct TableUnsupported : std::invalid_argument
{
  explicit TableUnsupported(const std::string &what)
    : std::invalid_argument("identification v2: TABLE-UNSUPPORTED: " + what)
  {
  }
};

// The table as the map reads it (design note 4.1-4.2): the classes in the file's order; the
// entries of facing (the file's default when absent), brackets, window_classes, class_edges
// and compound_proven (each empty when absent); the mesh-dependent region; UNMEASURED_R =
// the largest arm of the table (R13.F); PB_CAP_R = (UNMEASURED_R - 2) + 4.5, a check of a
// band's length in the tests, never a clip (design note W2).
struct ArmTable
{
  std::vector<ArmClass> classes;
  std::vector<FacingEntry> facing;
  std::vector<ArmBracket> brackets;
  std::vector<WindowClass> window_classes;
  std::vector<ClassEdge> class_edges;
  ScopeLimit scope_limit;
  std::vector<std::string> compound_proven;
  double unmeasured_R = 0.0;
  double pb_cap_R = 0.0;

  // The class of that name, nullptr when the table has none.
  const ArmClass *Find(std::string_view name) const;
};

// Parses a table's text into the typed table (design note 4.1-4.3). Refuses, by a
// std::invalid_argument that names it, what the map does not implement or the file could
// not read: a text that is no json object; 'net_turn' true (R14.B-2's composition is not
// ported); no class; a class of a kind other than V, F, U, or without one of kind, par,
// convex, arm, tail, status; an entry of facing, brackets, window_classes or class_edges
// without a field read of it; a mesh-dependent region of the wrong form.
ArmTable ParseArmTable(std::string_view text);

// The named stop of a table that is not the statement's: unless the sha256 of text is
// kArmTableSha256, throws std::runtime_error 'identification v2: arm table sha256 <got16>
// is not the statement's ecf0ffc12b726950'.
void CheckArmTableSha256(std::string_view text);

// The embedded text and the build's sha256 of the repository file it was made from.
std::string_view EmbeddedArmTableText();
std::string_view EmbeddedArmTableFileSha256();

// The embedded table, checked by CheckArmTableSha256 and parsed once, at its first use.
const ArmTable &StatementArmTable();

// The stamp of the table: 'identification v2: arm table arms_r18 sha256 ecf0ffc12b726950,
// 14 classes, way arm, rules env2' (the stage prints it; design note 2.2).
std::string ArmTableStampLine(const ArmTable &table);

}  // namespace palace::identv2

#endif  // PALACE_MODELS_IDENTIFICATION_V2_ARM_TABLE_HPP
