// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#ifndef PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_BOXES_HPP
#define PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_BOXES_HPP

#include <array>
#include <cstdint>
#include <map>
#include <span>
#include <string_view>
#include <tuple>
#include <vector>
#include "models/identificationv2ownercells.hpp"
#include "models/identificationv2ownercellscut.hpp"
#include "models/identificationv2ownercellssubdivision.hpp"

namespace palace::identv2::owners
{

// REGION VALUES AS RESTRICTIONS (design note version 7, 6.2-6.7; C19, C32, C33; 8.4): the
// box clips ON COPIES, the cell ledger on the exact accumulator, the crossing line, a
// section station's box part, the station reader and a station's foot cell. Plain binary64
// arrays; no mesh; contraction off (palace/CMakeLists.txt). Nothing here runs with the
// switch off.

// A BOX (6.2): today's Region (utils/interfaceregion.hpp) as plain arrays: an optional axis
// box, HALF-OPEN [lo, hi), and / or translational segment cells, each with its canonical
// first and second end and unit in-plane direction (the Region's canonical orientation),
// the transverse bound `distance` closed and `normal` the Region's unit projection normal.
// A point is in the box when it is in the axis box AND (no cells, or in at least one cell).
struct BoxCell
{
  Point3 first{}, second{}, direction{};
};
struct Box
{
  bool axis_box = false;
  Point3 lo{}, hi{};
  std::vector<BoxCell> cells;
  double distance = 0.0;
  Point3 normal{0.0, 0.0, 1.0};
};

// One plane of a box: inside where nu . (x - q) > 0; a point ON it is inside iff `closed`
// (the half-open rule: an axis box's lower bounds and a cell's start are closed, its upper
// bounds and a cell's end open, the transverse bounds closed).
struct BoxPlane
{
  Point3 q{}, nu{};
  bool closed = true;
};

// The axis box's six planes (x, y, z; each axis its lower then its upper bound), none
// without an axis box.
std::vector<BoxPlane> AxisBoxPlanes(const Box &box);

// A cell's four planes: its start (through first, along direction), its end (through
// second, against it) and its two transverse bounds at +-distance along m = normal x
// direction (normalised).
std::array<BoxPlane, 4> CellPlanes(const Box &box, const BoxCell &cell);

// THE CLIP OF A PART BY ONE PLANE (6.2; C27): the part's region, in its face frame, split
// by the plane's trace, each component apart: the chord polygon in one pass (SplitPolygon),
// a circular segment at the angles where the trace meets its arc, a parabolic segment at
// the parameters where the trace meets its arc (the stable roots of its quadratic). Each
// side is a list of copies of the part (its owner, sign and TIE), each wholly on that side;
// a side with no point strictly on it is empty. A face parallel to the plane (its trace
// degenerate, m = 0) sends the whole part, its curved segments with its chord, to the side
// of the trace's constant c; a face IN the plane (c = 0) to the side the half-open rule
// names.
struct PartSplit
{
  std::vector<CutPart> inside, outside;
};
PartSplit SplitPart(const FaceFrame &f, const CutPart &part, const BoxPlane &plane);

// One element's parts clipped by a box ON COPIES (6.2; m4: the parts the whole sums are not
// changed): by the axis box's planes, then by the union of the cells (the copies inside the
// first cell; of those outside it, the copies inside the second; and so on). Every copy is
// wholly inside or wholly outside the box. frames: the element's face frames
// (ElementCells).
struct BoxCopies
{
  std::vector<ElementPart> inside, outside;
};
BoxCopies ClipToBox(std::span<const FaceFrame> frames, std::span<const ElementPart> parts,
                    const Box &box);

// The uncertified leaves of an element as parts (UNCERTIFIED, one a leaf, in the order of
// cells.uncertified), for U_o,B: the area of a leaf's copies inside a box counts for every
// owner within its reach (UncertifiedLeaf::owners).
std::vector<ElementPart> UncertifiedParts(const ElementCells &cells);

// The samples of copies (as AppendElementSamples), each carrying `box` (7.3's box mask: a
// copy is one box's, so the mask is the box's index; -1 the whole).
void AppendPartSamples(std::span<const ElementPart> parts, std::int32_t box,
                       const PieceRules &rules, std::vector<OwnedSample> &samples);

// THE CELL LEDGER (7.3 CellIntegrals; 8.4; C15): exact sums (ExactAccumulator) keyed by
// (box: -1 the whole, else its index; label: a part's owner, i.e. an owner's canonical
// index, kPartOutside, kPartUncertified or another label of the caller's; channel: -1 the
// area, else the index of a density), and the TIE area keyed by (box, owner, the wall's
// other owner). A term is a sample's weight (areas) or its weight times its triangle's
// density of that channel at it (energies); density[t][c] is triangle t's density of
// channel c, roots[t] its root triangle (ElementCells::roots). Sums of one key have the
// same bits for any order of the samples and any split of them merged.
class CellLedger
{
public:
  CellLedger(int area_exponent, int energy_exponent);
  void Add(std::span<const OwnedSample> samples,
           std::span<const std::array<Point2, 3>> roots,
           std::span<const std::vector<BernsteinDensity>> density);
  void Merge(const CellLedger &other);
  double Area(std::int32_t box, std::int32_t label) const;
  double Energy(std::int32_t box, std::int32_t label, std::int32_t channel) const;
  double TieArea(std::int32_t box, std::int32_t owner, std::int32_t other) const;
  // The labels with a sum in a box, in increasing order.
  std::vector<std::int32_t> Labels(std::int32_t box) const;
  // A BOX'S SUMS IN KEY ORDER (N1b): every (label, channel: -1 the area) of the box with
  // its value, increasing: the numbers Area and Energy return one key at a time.
  struct BoxSum
  {
    std::int32_t label = 0, channel = 0;
    double value = 0.0;
  };
  std::vector<BoxSum> BoxSums(std::int32_t box) const;
  // One term of (box, label, channel) (channel -1: an area, at the area scale), as Add's.
  void AddTerm(std::int32_t box, std::int32_t label, std::int32_t channel, double term);
  // THE ROWS (8.4 (2); the reduction over ranks): every accumulator as (0 a sum / 1 a TIE,
  // box, label, channel or the wall's other owner, its scale, its four limbs) in key order;
  // MergeRows adds rows as integers (any order, any split; each row's scale its key's).
  std::vector<std::array<std::int64_t, 9>> Rows() const;
  void MergeRows(std::span<const std::array<std::int64_t, 9>> rows);

private:
  using Key = std::tuple<std::int32_t, std::int32_t, std::int32_t>;
  ExactAccumulator &At(std::map<Key, ExactAccumulator> &m, const Key &k, int e);
  int area_e, energy_e;
  std::map<Key, ExactAccumulator> sums, ties;
};

// THE CROSSING LINE (6.5; information, not a bound): an owner STRADDLES a box when it has
// copies both inside and outside it (any element). NoteCopies marks the owners of one
// element's copies; Straddling lists the owners marked both ways, in increasing order.
struct BoxCrossing
{
  std::map<std::int32_t, std::array<bool, 2>> marks;
};
void NoteCopies(const BoxCopies &copies, BoxCrossing &crossing);
std::vector<std::int32_t> Straddling(const BoxCrossing &crossing);

// The length of each owner's Gamma within R of a box face (6.5), per canonical index: the
// owner segments' parts at a Euclidean distance below R from a face of the box, a face =
// the part of a plane of a convex piece (the axis box with one cell, or the axis box alone)
// that bounds the piece (its polygon); a joint of two adjacent cells (one ends where the
// other starts, bit for bit, in the same direction) is not a face (NOTES W30). Information
// only.
std::vector<double> GammaNearBoxFaces(const OwnerGeometry &g, const Box &box);

// A SECTION STATION AGAINST A BOX (6.7 (1)-(3); C32, C33). The station: its point p, edge
// direction t, lateral normal n (x > 0 into the metal) and height axis z; its interval s in
// [-w/2, w/2]; its owned domain D = [a, b] x [z0, z1] (the representative's). A plane of
// the box with nu . z == 0 is a PLAN face, classed by C32 (ACROSS iff (b - a) |nu . n| <=
// delta |nu . t|, ALONG iff w |nu . t| <= delta |nu . n|, else OBLIQUE); one with nu . t ==
// nu . n
// == 0 a Z face capping D's height; any other makes the part OFF-AXES (not formed: a sheet
// off the box's axes). l_B(x) = the in-box fraction of the interval at offset x (over the
// union of the cells), linear between THE KINKS: a, b and every x in [a, b] where two of
// -w/2, +w/2 and the plan faces' traces s_f(x) meet, and the offset of each face with nu .
// t
// == 0 (a step); on [x_j, x_j+1] l_B = alpha_j + beta_j x.
enum class FaceClass : std::uint8_t
{
  kAcross = 0,
  kAlong = 1,
  kOblique = 2,
  kZ = 3
};
struct SectionStation
{
  Point3 p{}, t{}, n{}, z{};
  double w = 0.0, a = 0.0, b = 0.0, z0 = 0.0, z1 = 0.0;
};
struct LateralPiece
{
  double x0 = 0.0, x1 = 0.0, alpha = 0.0, beta = 0.0;
};
struct SectionBoxPart
{
  bool off_axes = false;
  // Per plane of the box (AxisBoxPlanes, then each cell's CellPlanes): its class, and
  // whether its trace meets the cell [-w/2, w/2] x [a, b] (plan faces only).
  std::vector<FaceClass> classes;
  std::vector<bool> meets;
  // The station's class: the worst of the plan faces meeting its cell (ACROSS when none).
  FaceClass station_class = FaceClass::kAcross;
  // D's height cap B's (empty when zc1 <= zc0), and l_B's pieces where it is not 0.
  double zc0 = 0.0, zc1 = 0.0;
  std::vector<LateralPiece> pieces;
};
SectionBoxPart StationBoxPart(const SectionStation &st, const Box &box, double delta);
// E_B = sum_j (alpha_j E0_j + beta_j E1_j), the moments of the piece j over D_j cap B's
// height (6.7 (3); C33: from the box entry).
double StationBoxValue(const SectionBoxPart &part, std::span<const double> E0,
                       std::span<const double> E1);
// THE SHARE BY LENGTH (6.7 (2): ACROSS): the mean of l_B over [a, b], 0 when D's height
// misses B's.
double StationShare(const SectionBoxPart &part, const SectionStation &st);

// THE STATION READER (6.7 (0); C19's station half; P4-R28). The columns of LIST StationList
// it reads, indexed by station id (the frame x, u, n_m, n_z is read by the caller into a
// SectionStation).
inline constexpr std::string_view kStopStationCellSpan = "STATION-CELL-SPAN";
struct StationListColumns
{
  std::span<const std::uint8_t> claim_kind;
  std::span<const std::int32_t> stretch, claim, chain;
  std::span<const double> s_lo, s_hi;
};
// Of the rows of claim_kind 0 (a row of claim_kind 1 is not read): per stretch
// (StationList.stretch), its rows ordered by s_lo by exact comparison, each s_hi equal to
// the next s_lo BIT FOR BIT and every weight s_hi - s_lo > 0; each station's owner is the
// one T1 owner whose prov holds its claim (a claim held by no T1 owner, or by two, stops);
// every station of one stretch has one owner and no two stretches share one (BY ITS
// INTEGERS, never by its ends modulo L_c); a stretch across a loop's start is valid; a
// WHOLE_LOOP owner's stretch has its weights, summed exactly, equal to L_c within 1e-12
// relative. A failure is STATION-CELL-SPAN naming the chain, the station and the gap in nm.
// owner: per station id, the row of its owner in `owners` (-1 for a row not read).
struct StationOwners
{
  NamedStop stop;
  std::vector<std::int32_t> owner;
};
StationOwners ReadStations(const StationListColumns &st,
                           std::span<const OwnerRecord> owners,
                           std::span<const KeptChain> chains, double nm_per_unit);

// A STATION'S FOOT CELL (6.7 (1), (4); 3.6 (3); m7): the points of its owner's cell whose
// foot lies in its interval. StationOwnerGeometry makes the owner's stations
// (owner_stations: its station ids, ordered by s_lo) the owners in its place, every other
// owner kept: the walls at the cells' ends are then owner walls (a station's span [s_lo,
// s_hi) on its chain, on a loop each end modulo L_c, the first s_lo and the last s_hi the
// owner's own span ends). station[k]: the position in owner_stations of canonical index k,
// -1 another owner; stop: the canonical order's (CANONICAL-KEY-TIE).
struct StationGeometry
{
  NamedStop stop;
  OwnerGeometry g;
  std::vector<std::int32_t> station;
};
StationGeometry
StationOwnerGeometry(std::span<const OwnerRecord> owners, std::span<const KeptChain> chains,
                     std::int32_t owner_row, const StationCellColumns &stations,
                     std::span<const std::int64_t> owner_stations, double R, double delta);
// The foot cells of one element (the subdivision on StationGeometry::g): the stations'
// parts labelled by their position in owner_stations; then at each kept node v that ends a
// cell (SubStretches' ev_node0 / ev_node1, by the integer) and at each chain end of the
// owner's span, the points whose foot is v, {(x - v) . u_in >= 0} of the cell ending at v
// and {(x - v) . u_out <= 0} of the cell starting there, take v's FootCell outcome: the
// WEDGE (kPartWedge) at a convex node or a chain end, else the cell by its integer.
inline constexpr std::int32_t kPartWedge = -3;
std::vector<ElementPart> FootCellParts(const ElementCells &cells, const StationGeometry &sg,
                                       const OwnerRecord &owner, const KeptChain &chain,
                                       const StationCellColumns &stations,
                                       std::span<const std::int64_t> owner_stations,
                                       const SubStretchColumns &subs,
                                       std::span<const std::int64_t> owner_subs);

}  // namespace palace::identv2::owners

#endif  // PALACE_MODELS_IDENTIFICATION_V2_OWNER_CELLS_BOXES_HPP
