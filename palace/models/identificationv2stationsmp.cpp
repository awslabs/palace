// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2stationsmp.hpp"
#include "identificationv2library.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace palace::identv2
{

namespace
{

using json = nlohmann::json;

// smp.py's numbers: the quantum (um; QUANTUM_UM), the box's half-width a = 3 R (A_R), the
// near ring (NEAR_RING_R) and the section-validity bound (GAMMA_MAX); D = R + sqrt 2 R
// (D_R) is formed where it is read, as 1.0 + sqrt(2.0) (correctly rounded).
constexpr double kSmpQuantumUm = 1e-6, kSmpBoxR = 3.0, kSmpNearRingR = 2.7,
                 kSmpGammaMax = 0.071;
constexpr std::uint8_t kStationWallFlags = kStationWallInside | kStationWallOutline;
constexpr std::uint8_t kRelationSame = 1;  // stations.py RELATION_SAME

// A refusal of the fold: StationRefused by its field, an SMPError as "content".
struct Refused
{
  std::string field;
};

struct Interval
{
  double x0 = 0.0, x1 = 0.0;
  std::int32_t label = -1;
};

// A dielectric step [sheet, x_w, side, depth] (sheet 0 own, 1 facing) and the trace rows
// that make it (stations.py _steps).
struct Step
{
  int sheet = 0;
  double x_w = 0.0;
  int side = 0;
  double depth = 0.0;
  std::vector<std::int64_t> rows;
};

// smp.qz on a finite value; a value the quantum cannot round (Python's round raises there)
// is the fold's refusal "content".
double Qz(double x)
{
  const double n = std::nearbyint(x / kSmpQuantumUm);
  if (!std::isfinite(n))
  {
    throw Refused{"content"};
  }
  const double v = n * kSmpQuantumUm;
  std::array<char, 400> buf{};  // '%.6f' of a finite double: at most 309 + 8 characters
  const auto end =
      std::to_chars(buf.data(), buf.data() + buf.size(), v, std::chars_format::fixed, 6);
  double out = 0.0;
  const auto read = std::from_chars(buf.data(), end.ptr, out);
  if (end.ec != std::errc() || read.ec != std::errc() || read.ptr != end.ptr)
  {
    throw std::logic_error("SmpQz: the decimal form does not read back");
  }
  return out + 0.0;
}

// A length field as the station file writes it (FieldArray: v x k unless k is 1).
double FileLength(double v, const StationSmpInputs &in)
{
  return (in.length_scale == 1.0) ? v : v * in.length_scale;
}

// kap as the station file writes it (FieldArray with 1 / length_scale).
double FileKap(double v, const StationSmpInputs &in)
{
  const double k = 1.0 / in.length_scale;
  return (k == 1.0) ? v : v * k;
}

// stations.py _sheet: station k's metal intervals on one sheet (0 own, 1 facing) as
// [x_lo, x_hi, conductor], and whether each is SAME.
std::pair<std::vector<Interval>, std::vector<bool>> FileSheet(const StationSmpInputs &in,
                                                              std::size_t k, int sheet)
{
  const StationList &S = *in.stations;
  std::pair<std::vector<Interval>, std::vector<bool>> out;
  for (auto i = S.m_off[k]; i < S.m_off[k + 1]; i++)
  {
    if (S.m_sheet[i] == sheet)
    {
      out.first.push_back(
          {FileLength(S.m_x_lo[i], in), FileLength(S.m_x_hi[i], in), S.m_conductor[i]});
      out.second.push_back(S.m_relation[i] == kRelationSame);
    }
  }
  return out;
}

// stations.py effective_side (P6-R87): the own substrate's side along station k's n_z, the
// record's side times the sign of n_z . e_z (n_z is +e_z or -e_z: FrameServed); +1 read
// mirrored.
int EffectiveSide(const StationList &S, std::size_t k, int substrate_side)
{
  return S.n_z[k][2] > 0.0 ? substrate_side : -substrate_side;
}

// stations.py canonical_heights: THE ONE MIRROR (the own substrate at h < 0): the facing
// sheet's height (facing false: h_facing NaN) and the traces (x0, h0, x1, h1), heights
// along n_z, a station of effective side +1 read mirrored (h -> -h).
struct Heights
{
  bool facing = false;
  double h_f = 0.0;
  std::vector<std::array<double, 4>> segs;
};
Heights CanonicalHeights(const StationSmpInputs &in, std::size_t k, int substrate_side)
{
  if (substrate_side != -1 && substrate_side != 1)
  {
    throw Refused{"substrate_side"};  // SHEET-SIDE: no own substrate side
  }
  const StationList &S = *in.stations;
  const double sgn = static_cast<double>(-EffectiveSide(S, k, substrate_side));
  const double h = FileLength(S.h_facing[k], in);
  Heights out;
  out.facing = !std::isnan(h);
  out.h_f = out.facing ? sgn * h : 0.0;
  if (out.facing && !(out.h_f > 0.0))
  {
    throw Refused{"h_facing"};  // FACING-IN-SUBSTRATE
  }
  for (auto i = S.w_off[k]; i < S.w_off[k + 1]; i++)
  {
    const auto &w = S.w_seg[i];
    out.segs.push_back({FileLength(w[0], in), sgn * FileLength(w[1], in),
                        FileLength(w[2], in), sgn * FileLength(w[3], in)});
  }
  return out;
}

// stations.py _steps: the dielectric steps of station k in the canonical frame (a RIM: a
// trace vertical to one quantum from a sheet's plane into its substrate, its side the
// trace's w_side; a foot inside the box only with its FLOOR), none (nullopt) where a trace
// is neither, a foot inside the box has no floor, a floor no rim, or there is no trace.
// box = 3 R of the file header's R, as _steps reads it.
std::optional<std::vector<Step>> Steps(const StationSmpInputs &in, std::size_t k,
                                       int substrate_side)
{
  const double q = kSmpQuantumUm, box = kSmpBoxR * in.R_header;
  const Heights H = CanonicalHeights(in, k, substrate_side);
  struct Plane
  {
    int sheet;
    double y, sgn;
  };
  std::vector<Plane> planes = {{0, 0.0, -1.0}};
  if (H.facing)
  {
    planes.push_back({1, H.h_f, 1.0});
  }
  std::vector<std::pair<Step, double>> rims;  // a step and its foot
  std::vector<std::tuple<double, double, double, std::int64_t>> floors;  // h, lo, hi, row
  const auto w_lo = in.stations->w_off[k];
  for (std::size_t i = 0; i < H.segs.size(); i++)
  {
    const auto [x0, h0, x1, h1] = H.segs[i];
    const int side = in.stations->w_side[w_lo + i];
    if (std::abs(h1 - h0) <= q)
    {
      floors.emplace_back((h0 + h1) / 2.0, std::min(x0, x1), std::max(x0, x1), i);
      continue;
    }
    std::vector<Plane> rim;
    for (const Plane &p : planes)
    {
      if (std::abs(x1 - x0) <= q && std::min(std::abs(h0 - p.y), std::abs(h1 - p.y)) <= q)
      {
        rim.push_back(p);
      }
    }
    std::vector<double> far;
    for (const double h : {h0, h1})
    {
      if (!rim.empty() && rim[0].sgn * (h - rim[0].y) > q)
      {
        far.push_back(h);
      }
    }
    if (rim.size() != 1 || far.size() != 1)
    {
      return std::nullopt;
    }
    rims.push_back({Step{rim[0].sheet,
                         (x0 + x1) / 2.0,
                         side,
                         rim[0].sgn * (far[0] - rim[0].y),
                         {static_cast<std::int64_t>(i)}},
                    far[0]});
  }
  for (auto &[step, foot] : rims)
  {
    const double e0 = step.side > 0 ? step.x_w : -box, e1 = step.side > 0 ? box : step.x_w;
    std::vector<std::size_t> fl;
    for (std::size_t f = 0; f < floors.size(); f++)
    {
      const auto &[fh, flo, fhi, row] = floors[f];
      if (std::max({std::abs(fh - foot), std::abs(flo - e0), std::abs(fhi - e1)}) <= q)
      {
        fl.push_back(f);
      }
    }
    if (fl.size() != ((std::abs(foot) < box - q) ? 1u : 0u))
    {
      return std::nullopt;
    }
    for (const std::size_t f : fl)
    {
      step.rows.push_back(std::get<3>(floors[f]));
    }
    for (auto f = fl.rbegin(); f != fl.rend(); ++f)
    {
      floors.erase(floors.begin() + static_cast<std::ptrdiff_t>(*f));
    }
  }
  if (!floors.empty() || rims.empty())
  {
    return std::nullopt;
  }
  std::vector<Step> out;
  for (auto &r : rims)
  {
    out.push_back(std::move(r.first));
  }
  return out;
}

// stations.py rates_of: per step its trace rows' four signed rates (x0, h0, x1, h1) from
// SubStretches.rate after the content's two a metal interval.
std::vector<std::vector<double>> Rates(const StationSmpInputs &in, std::size_t k,
                                       const std::vector<Step> &steps)
{
  const StationList &S = *in.stations;
  const auto j = static_cast<std::size_t>(S.sub_stretch[k]);
  if (S.sub_stretch[k] < 0 || j >= in.subs->r_off.size() || in.subs->r_off[j] < 0)
  {
    throw std::invalid_argument("StationSmpOf: a station's sub-stretch beyond the list");
  }
  const std::int64_t base = in.subs->r_off[j] + 2 * (S.m_off[k + 1] - S.m_off[k]);
  const auto n = static_cast<std::int64_t>(in.subs->rate.size());
  std::vector<std::vector<double>> out;
  for (const Step &s : steps)
  {
    auto &r = out.emplace_back();
    for (const auto i : s.rows)
    {
      for (std::int64_t c = base + 4 * i; c < std::min(base + 4 * i + 4, n); c++)
      {
        r.push_back(in.subs->rate[static_cast<std::size_t>(c)]);  // a slice, as Python's
      }
    }
  }
  return out;
}

// smp.py wall_cause: WALL where a step lies within D or in the far ring (|qz(x_w)| outside
// [D R, 2.7 R)), WALL-FACING a step on the facing sheet, WALL-FLOOR an own step whose depth
// is below a by more than a quantum; empty: served by its geometry.
std::string WallCause(const std::vector<Step> &steps, double R, double a)
{
  bool near = true;
  for (const Step &w : steps)
  {
    const double x = std::abs(Qz(w.x_w));
    near = near && (1.0 + std::sqrt(2.0)) * R <= x && x < kSmpNearRingR * R;
  }
  if (!near)
  {
    return "WALL";
  }
  for (const Step &w : steps)
  {
    if (w.sheet == 1)
    {
      return "WALL-FACING";
    }
  }
  for (const Step &w : steps)
  {
    if (w.sheet == 0 && w.depth < a - kSmpQuantumUm)
    {
      return "WALL-FLOOR";
    }
  }
  return {};
}

// smp.py rate_cause: WALL-NO-RATE where an end has none (NaN), WALL-RATE where an end's
// |rate| is above GAMMA_MAX; empty: served.
std::string RateCause(const std::vector<std::vector<double>> &rates)
{
  for (const auto &p : rates)
  {
    for (const double r : p)
    {
      if (std::isnan(r))
      {
        return "WALL-NO-RATE";
      }
    }
  }
  for (const auto &p : rates)
  {
    for (const double r : p)
    {
      if (std::abs(r) > kSmpGammaMax)
      {
        return "WALL-RATE";
      }
    }
  }
  return {};
}

// smp.py _sheet (no mirror): each interval clipped to [-a, a] and rounded, kept if at
// least a quantum long, sorted by (x0, x1), merged where one label touches itself; two
// labels touching is not a layout (SMPError).
std::vector<Interval> CanonSheet(const std::vector<Interval> &ivs, double a)
{
  std::vector<Interval> out;
  for (const Interval &v : ivs)
  {
    const double x0 = Qz(std::max(-a, std::min(v.x0, v.x1)));
    const double x1 = Qz(std::min(a, std::max(v.x0, v.x1)));
    if (x1 - x0 >= kSmpQuantumUm)
    {
      out.push_back({x0, x1, v.label});
    }
  }
  std::stable_sort(out.begin(), out.end(), [](const Interval &p, const Interval &q)
                   { return std::tie(p.x0, p.x1) < std::tie(q.x0, q.x1); });
  std::vector<Interval> merged;
  for (const Interval &v : out)
  {
    if (!merged.empty() && v.x0 <= merged.back().x1)
    {
      if (v.label != merged.back().label)
      {
        throw Refused{"content"};  // two conductors touch
      }
      merged.back().x1 = std::max(merged.back().x1, v.x1);
    }
    else
    {
      merged.push_back(v);
    }
  }
  return merged;
}

// smp.py owned_cell: the cell between the midpoints to the nearest other own metal ends
// (null: open).
std::array<std::optional<double>, 2> OwnedCell(const std::vector<Interval> &own, double a)
{
  std::set<double> ends;
  for (const Interval &v : own)
  {
    for (const double x : {v.x0, v.x1})
    {
      if (-a < x && x < a && x != 0.0)
      {
        ends.insert(x);
      }
    }
  }
  std::array<std::optional<double>, 2> cell;
  for (const double x : ends)
  {
    if (x < 0.0)
    {
      cell[0] = Qz(x / 2.0);
    }
    else if (!cell[1])
    {
      cell[1] = Qz(x / 2.0);
    }
  }
  return cell;
}

// smp.py _walls (no mirror): the steps inside the box as [sheet, x_w, side, depth] (a depth
// beyond the floor clamped to it), sorted as Python sorts the lists; those beyond the box
// (or on a facing sheet that is not in it) leave; a step within D is no section (SMPError).
json CanonWalls(const std::vector<Step> &steps, double a, double R, std::optional<double> g)
{
  std::vector<std::tuple<std::string, double, int, double>> inside;
  for (const Step &w : steps)
  {
    if ((w.side != -1 && w.side != 1) || !(w.depth > 0.0))
    {
      throw Refused{"content"};  // a wall is [own | facing, x_w, -1 | +1, depth > 0]
    }
    const double x_w = Qz(w.x_w);
    if (std::abs(x_w) < (1.0 + std::sqrt(2.0)) * R)
    {
      throw Refused{"content"};  // a dielectric step within D of the edge
    }
    if (std::abs(x_w) >= a || (w.sheet == 1 && !g))
    {
      Qz(w.depth);  // the step beyond: its rounded depth is provenance only
      continue;
    }
    const double floor = w.sheet == 0 ? a : a - *g;
    inside.emplace_back(w.sheet == 0 ? "own" : "facing", x_w, w.side,
                        Qz(std::min(w.depth, floor)));
  }
  std::sort(inside.begin(), inside.end());
  json out = json::array();
  for (const auto &[sheet, x_w, side, depth] : inside)
  {
    out.push_back(json::array({sheet, x_w, side, depth}));
  }
  return out;
}

// stations.py raw_reading + smp.py canonical for a station the skip rules keep.
json MemberSmp(const StationSmpInputs &in, std::size_t k, int substrate_side)
{
  const StationList &S = *in.stations;
  const auto [own_raw, own_same] = FileSheet(in, k, 0);
  std::vector<std::int32_t> at_edge;
  for (std::size_t i = 0; i < own_raw.size(); i++)
  {
    if (own_raw[i].x0 == 0.0 && own_same[i])
    {
      at_edge.push_back(own_raw[i].label);
    }
  }
  if (at_edge.size() != 1)
  {
    throw Refused{"m_x_lo"};  // not one own-conductor interval at the own edge
  }
  const std::int32_t ol = at_edge[0];
  for (const int sheet : {0, 1})
  {
    const auto [ivs, same] = FileSheet(in, k, sheet);
    for (std::size_t i = 0; i < ivs.size(); i++)
    {
      if ((ivs[i].label == ol) != same[i])
      {
        throw Refused{"m_relation"};  // SAME is not the own conductor
      }
    }
  }
  const Heights H = CanonicalHeights(in, k, substrate_side);
  std::vector<Step> walls;
  if (S.flags[k] & kStationWallFlags)
  {
    auto steps = Steps(in, k, substrate_side);
    if (!steps)
    {
      throw Refused{"w_seg"};  // a dielectric that is no step (WALL-NOT-STEP)
    }
    walls = std::move(*steps);
  }
  // smp.canonical on that raw reading (no mirror, no ground, the box and the cell its own).
  const json &process = in.process;
  const double R = process.at("R").get<double>();
  const double a = Qz(kSmpBoxR * R);
  const std::vector<Interval> own = CanonSheet(own_raw, a);
  std::optional<double> g;
  if (H.facing)
  {
    g = Qz(H.h_f);
  }
  const bool beyond = g && *g + process.at("profile").at("oe").get<double>() >= a;
  const std::vector<Interval> far =
      (g && !beyond) ? CanonSheet(FileSheet(in, k, 1).first, a) : std::vector<Interval>{};
  if (std::none_of(own.begin(), own.end(),
                   [&](const Interval &v) { return v.x0 == 0.0 && v.label == ol; }))
  {
    throw Refused{"content"};  // no own-conductor interval starts at the own edge x = 0
  }
  std::map<std::int32_t, std::int64_t> gid;
  json groups = json::array();
  for (const auto *sheet : {&own, &far})
  {
    for (const Interval &v : *sheet)
    {
      if (gid.emplace(v.label, static_cast<std::int64_t>(gid.size())).second)
      {
        groups.push_back(
            {{"id", gid.at(v.label)}, {"kind", v.label == ol ? "OWN" : "OTHER"}});
      }
    }
  }
  auto rows = [&](const std::vector<Interval> &ivs)
  {
    json out = json::array();
    for (const Interval &v : ivs)
    {
      out.push_back(
          json::array({v.x0, v.x1, v.label == ol ? "OWN" : "OTHER", gid.at(v.label)}));
    }
    return out;
  };
  json layers = json::object();
  for (const auto &[name, v] : process.at("layers").items())
  {
    json l = json::array();
    for (const auto &x : v)
    {
      l.push_back(x.get<double>());
    }
    layers[name] = l;
  }
  const std::array<std::optional<double>, 2> cell = OwnedCell(own, a);
  json smp = {{"version", "smp-1"},
              {"R", Qz(R)},
              {"a", a},
              {"eps_sub", process.at("eps_sub").get<double>()},
              {"profile", process.at("profile")},
              {"layers", layers},
              {"own", rows(own)},
              {"groups", groups},
              {"reference", gid.at(ol)},
              {"cell", json::array({cell[0] ? json(Qz(*cell[0])) : json(nullptr),
                                    cell[1] ? json(Qz(*cell[1])) : json(nullptr)})}};
  smp["facing"] =
      (!g || beyond) ? json(nullptr) : json{{"g", *g}, {"intervals", rows(far)}};
  const json steps = CanonWalls(walls, a, R, (!g || beyond) ? std::nullopt : g);
  const double kappa = Qz(FileKap(S.kap[k], in));
  if (kappa != 0.0)
  {
    smp["kappa"] = kappa;
  }
  if (!steps.empty())
  {
    smp["walls"] = steps;
  }
  if (smp.contains("kappa") || smp.contains("walls"))
  {
    smp["version"] = "smp-2";
  }
  return smp;
}

// stations.py frame_tests (check()'s tests of the frame, P6-R87): u, n_m, n_z of unit
// length, n_m orthogonal to u, n_z = u x n_m (a left-handed frame fails it), each within
// TAU; n_z +e_z or -e_z componentwise within TAU. numpy's operations in its order
// (np.linalg.norm and the dot: the terms summed left to right; np.cross: a1 b2 - a2 b1, a2
// b0 - a0 b2, a0 b1 - a1 b0); a NaN fails (the Python refuses it 'a value not finite'
// first).
constexpr double kStationFrameTau = 1e-9;  // stations.py TAU (relative)
bool FrameServed(const StationList &S, std::size_t k)
{
  const auto &u = S.u[k], &m = S.n_m[k], &z = S.n_z[k];
  const auto unit = [](const std::array<double, 3> &v)
  {
    return std::abs(std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) - 1.0) <=
           kStationFrameTau;
  };
  const std::array<double, 3> c = {u[1] * m[2] - u[2] * m[1], u[2] * m[0] - u[0] * m[2],
                                   u[0] * m[1] - u[1] * m[0]};
  bool up = true, down = true, cross = true;
  for (std::size_t i = 0; i < 3; i++)
  {
    const double e = (i == 2) ? 1.0 : 0.0;
    up = up && std::abs(z[i] - e) <= kStationFrameTau;
    down = down && std::abs(z[i] + e) <= kStationFrameTau;
    cross = cross && std::abs(c[i] - z[i]) <= kStationFrameTau;
  }
  const double dot = u[0] * m[0] + u[1] * m[1] + u[2] * m[2];
  return unit(u) && unit(m) && unit(z) && std::abs(dot) <= kStationFrameTau && cross &&
         (up || down);
}

// The fold's skip rules (stations.py _skip under 'p3b-stations-1'), the claim's
// STATION-CHECK first, then check()'s frame tests (FRAME-NZ); empty: a member.
std::string SkipCause(const StationSmpInputs &in, std::size_t k, int substrate_side,
                      double weight)
{
  const StationList &S = *in.stations;
  if (in.claim_flags[static_cast<std::size_t>(S.claim[k])] & kClaimStationCheck)
  {
    return "STATION-CHECK";
  }
  if (!FrameServed(S, k))
  {
    return "FRAME-NZ";
  }
  for (const auto &[name, end] :
       {std::pair{"s_lo", S.s_lo[k]}, std::pair{"s_hi", S.s_hi[k]}})
  {
    if (!std::isfinite(end))  // a cell end not finite: one word before any cast (m2)
    {
      throw Refused{name};
    }
  }
  if (std::isnan(FileKap(S.kap[k], in)) && std::isnan(S.kR[k]))
  {
    return "NOT-SECTION";
  }
  if (weight == 0.0)
  {
    return "WEIGHT-0";
  }
  if (S.flags[k] & (kStationTruncCond | kStationWallCurved))
  {
    return (S.flags[k] & kStationTruncCond) ? "TRUNC-COND" : "WALL-CURVED";
  }
  for (auto i = S.w_off[k]; i < S.w_off[k + 1]; i++)
  {
    if (S.w_side[i] == 0)
    {
      return "WALL-SIDE";
    }
  }
  if (S.flags[k] & kStationWallFlags)
  {
    const auto steps = Steps(in, k, substrate_side);
    const double a = Qz(kSmpBoxR * in.R_header);  // the station's box: smp.canonical's
    if (!steps)
    {
      return "WALL-NOT-STEP";
    }
    const std::string wall = WallCause(*steps, in.R_header, a);
    const std::string rate = RateCause(Rates(in, k, *steps));
    if (!wall.empty() || !rate.empty())
    {
      return wall.empty() ? rate : wall;
    }
  }
  return {};
}

// The input check of a call (m4 of the a1 review): station k's fields and its metal and
// wall rows lie within their lists (a list beyond them is an input error, never read).
void CheckStationSpans(const StationList &S, std::size_t k)
{
  const auto within = [k](const auto &off, std::initializer_list<std::size_t> sizes)
  {
    return k + 1 < off.size() && off[k] >= 0 && off[k] <= off[k + 1] &&
           std::all_of(sizes.begin(), sizes.end(), [&](std::size_t n)
                       { return static_cast<std::uint64_t>(off[k + 1]) <= n; });
  };
  const std::initializer_list<std::size_t> fields = {
      S.kap.size(),  S.kR.size(),   S.flags.size(),      S.h_facing.size(),
      S.s_lo.size(), S.s_hi.size(), S.sub_stretch.size()};
  if (!std::all_of(fields.begin(), fields.end(), [k](std::size_t n) { return k < n; }) ||
      !within(S.m_off, {S.m_sheet.size(), S.m_x_lo.size(), S.m_x_hi.size(),
                        S.m_conductor.size(), S.m_relation.size()}) ||
      !within(S.w_off, {S.w_seg.size(), S.w_side.size()}))
  {
    throw std::invalid_argument(
        "StationSmpOf: a station's fields or rows beyond its lists");
  }
}

}  // namespace

void CheckSmpProcess(const nlohmann::json &process)
{
  auto refuse = [](const std::string &what)
  { throw std::invalid_argument("the SMP's process: " + what + " (no default)"); };
  if (!process.is_object() || process.size() != 4)
  {
    refuse("exactly R, profile, layers and eps_sub");
  }
  for (const char *key : {"R", "eps_sub"})
  {
    if (!process.contains(key) || !process.at(key).is_number())
    {
      refuse(std::string("no number ") + key);
    }
  }
  if (!(process.at("R").get<double>() > 0.0))
  {
    refuse("R not positive");
  }
  const json &profile = process.contains("profile") ? process.at("profile") : json();
  for (const char *key : {"t", "oe", "angle_deg", "r_top", "r_bot"})
  {
    if (!profile.is_object() || !profile.contains(key) || !profile.at(key).is_number())
    {
      refuse(std::string("no number profile.") + key);
    }
  }
  const json &layers = process.contains("layers") ? process.at("layers") : json();
  for (const char *key : {"SA", "MS", "MA"})
  {
    if (!layers.is_object() || !layers.contains(key) || !layers.at(key).is_array())
    {
      refuse(std::string("no list layers.") + key);
    }
  }
  for (const auto &[name, v] : layers.items())
  {
    if (!v.is_array() ||
        !std::all_of(v.begin(), v.end(), [](const json &x) { return x.is_number(); }))
    {
      refuse("layers." + name + " not a list of numbers");
    }
  }
}

double SmpQz(double x)
{
  if (!std::isfinite(x))
  {
    throw std::invalid_argument("SmpQz: not a finite value");
  }
  try
  {
    return Qz(x);
  }
  catch (const Refused &)
  {
    throw std::invalid_argument("SmpQz: beyond the quantum's range");
  }
}

StationSmp StationSmpOf(const StationSmpInputs &in, std::size_t k, int substrate_side,
                        bool bytes, bool *process_checked)
{
  if (!in.stations || !in.subs || k + 1 >= in.stations->m_off.size() ||
      k >= in.stations->claim.size() || in.stations->claim[k] < 0 ||
      static_cast<std::size_t>(in.stations->claim[k]) >= in.claim_flags.size() ||
      k >= in.stations->u.size() || k >= in.stations->n_m.size() ||
      k >= in.stations->n_z.size())
  {
    throw std::invalid_argument(
        "StationSmpOf: no lists, or a station or claim beyond them");
  }
  if (std::abs(in.unit_m - 1.0e-6) > 1.0e-18)  // the station file's own test of micrometres
  {
    throw std::invalid_argument(
        "StationSmpOf: the builder reads stations in micrometres only");
  }
  if (!process_checked || !*process_checked)
  {
    CheckSmpProcess(in.process);
    if (process_checked)
    {
      *process_checked = true;
    }
  }
  CheckStationSpans(*in.stations, k);
  const StationList &S = *in.stations;
  StationSmp out;
  // Stations.weight_quanta: np.rint((s_hi - s_lo) / QUANTUM_UM) as int64 (0 for a cell end
  // not finite, refused by SkipCause before any cast).
  const bool finite = std::isfinite(S.s_lo[k]) && std::isfinite(S.s_hi[k]);
  const double w =
      finite ? std::nearbyint((FileLength(S.s_hi[k], in) - FileLength(S.s_lo[k], in)) /
                              kSmpQuantumUm)
             : 0.0;
  const bool held = std::abs(w) < 9.2e18;  // within int64 (NaN: not held)
  out.weight_pm = held ? static_cast<std::int64_t>(w) : 0;
  try
  {
    out.cause = SkipCause(in, k, substrate_side, held ? w : 1.0);
    if (out.cause.empty() && !held)
    {
      throw Refused{"content"};  // a cell length the quanta cannot count
    }
    if (out.cause.empty())
    {
      out.smp = MemberSmp(in, k, substrate_side);
    }
  }
  catch (const Refused &r)
  {
    out.cause = "REFUSED:" + r.field;
  }
  if (out.cause.empty() && out.smp.contains("kappa") &&
      !(std::abs(out.smp.at("kappa").get<double>()) <= 0x1p100))
  {
    out.cause = "REFUSED:content";  // a curvature beyond the reader's domain (m3)
  }
  if (!out.cause.empty())
  {
    out.smp = json();
    return out;
  }
  if (bytes)
  {
    out.bytes = PythonJsonDumps(out.smp, true);
  }
  out.effective_side = EffectiveSide(S, k, substrate_side);
  if (const auto refusal = ReadSmpSectionProblem(out.smp, out.problem))
  {
    throw std::logic_error("StationSmpOf: the SMP made is refused by its reader (" +
                           refusal->check + ": " + refusal->what + ")");
  }
  return out;
}

}  // namespace palace::identv2
