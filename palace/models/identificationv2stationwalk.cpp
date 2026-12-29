// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

// THE SECTIONS AT THEIR STATIONS, THE MESH SIDE (package P7, commit p7-5; design note 7.3,
// 7.4, 19.6): compiled as the walk's unit (MFEM's face tables through WalkMesh, the
// locator); its arithmetic on data is identificationv2stations.cpp's.

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <mfem.hpp>
#include "models/identificationv2contactruns.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2servingenergies.hpp"
#include "models/identificationv2stations.hpp"
#include "models/identificationv2walkmeshtables.hpp"
#include "models/surfaceresponselocator.hpp"
#include "utils/communication.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2
{

namespace
{

using json = nlohmann::json;

[[noreturn]] void StretchError(const std::string &what)
{
  throw std::runtime_error("identification v2 developer stretch list: " + what);
}

std::vector<double> StretchNumbers(const json &v, std::size_t count,
                                   const std::string &what)
{
  if (!v.is_array() || v.size() != count)
  {
    StretchError(what + " is not " + std::to_string(count) + " numbers");
  }
  std::vector<double> out;
  for (const auto &x : v)
  {
    if (!x.is_number() || !std::isfinite(x.get<double>()))
    {
      StretchError(what + " holds a value that is not a finite number");
    }
    out.push_back(x.get<double>());
  }
  return out;
}

// Points as rows of three numbers (x y z), at least `least`.
std::vector<double> StretchPoints(const json &v, std::size_t least, const std::string &what)
{
  if (!v.is_array() || v.size() < least)
  {
    StretchError(what + " is not an array of " + std::to_string(least) + " points or more");
  }
  std::vector<double> out;
  for (const auto &p : v)
  {
    const auto x = StretchNumbers(p, 3, what + "'s point");
    out.insert(out.end(), x.begin(), x.end());
  }
  return out;
}

int StretchSide(const json &v, const std::string &what)
{
  if (!v.is_number_integer() || (v != -1 && v != 1))
  {
    StretchError(what + " is not -1 or +1");
  }
  return v.get<int>();
}

}  // namespace

std::vector<SectionStretch> ParseStretchList(const nlohmann::json &list)
{
  if (!list.is_object() || list.size() != 1 || !list.contains("Stretches") ||
      !list.at("Stretches").is_array())
  {
    StretchError("not an object with the one field Stretches (an array)");
  }
  const std::set<std::string> fields = {"Owner",     "Build",         "Polyline",   "Span",
                                        "MetalSide", "SubstrateSide", "GroupPoints"};
  std::vector<SectionStretch> out;
  for (const auto &e : list.at("Stretches"))
  {
    const std::string where = "stretch " + std::to_string(out.size());
    if (!e.is_object() || e.size() != fields.size() ||
        !std::all_of(fields.begin(), fields.end(),
                     [&](const auto &f) { return e.contains(f); }))
    {
      StretchError(where + ": not an object of the fields Owner, Build, Polyline, Span, "
                           "MetalSide, SubstrateSide, GroupPoints");
    }
    SectionStretch s;
    if (!e.at("Owner").is_number_integer() || e.at("Owner").get<std::int64_t>() < 0 ||
        (!out.empty() && e.at("Owner").get<std::int64_t>() <= out.back().owner))
    {
      StretchError(where + ": Owner is not an integer above the previous owner's");
    }
    s.owner = e.at("Owner").get<std::int64_t>();
    if (!e.at("Build").is_string() || e.at("Build").get<std::string>().empty())
    {
      StretchError(where + ": Build is not a name");
    }
    s.build = e.at("Build").get<std::string>();
    s.polyline = StretchPoints(e.at("Polyline"), 2, where + ": Polyline");
    const auto arclengths = PolylineArclengths(s.polyline);
    for (std::size_t k = 1; k < arclengths.size(); k++)
    {
      if (!(arclengths[k] > arclengths[k - 1]))
      {
        StretchError(where + ": Polyline has a segment of zero length");
      }
      // Every segment horizontal (the station frame takes n = e_z x t: design note 7.3):
      // its z the first point's and its plan length above 0. Refused here, on every rank
      // before any collective (a frame refused on the owner rank alone would leave the
      // others waiting in the walk's exchange).
      const double *a = &s.polyline[3 * (k - 1)], *b = &s.polyline[3 * k];
      if (b[2] != s.polyline[2] || !(std::hypot(b[0] - a[0], b[1] - a[1]) > 0.0))
      {
        StretchError(where + ": Polyline: segment " + std::to_string(k - 1) +
                     " is not horizontal");
      }
    }
    const auto span = StretchNumbers(e.at("Span"), 2, where + ": Span");
    if (!(span[0] >= 0.0 && span[0] < span[1] && span[1] <= arclengths.back()))
    {
      StretchError(where + ": Span is not 0 <= xi0 < xi1 <= the polyline's length");
    }
    s.xi0 = span[0];
    s.xi1 = span[1];
    s.metal_side = StretchSide(e.at("MetalSide"), where + ": MetalSide");
    s.substrate_side = StretchSide(e.at("SubstrateSide"), where + ": SubstrateSide");
    if (!e.at("GroupPoints").is_array() || e.at("GroupPoints").empty())
    {
      StretchError(where + ": GroupPoints is not an array of groups");
    }
    for (const auto &g : e.at("GroupPoints"))
    {
      s.group_points.push_back(StretchPoints(g, 1, where + ": GroupPoints"));
    }
    out.push_back(std::move(s));
  }
  return out;
}

std::vector<std::int64_t> StretchWork(const std::vector<SectionStretch> &stretches,
                                      double R)
{
  std::vector<std::int64_t> work;
  for (const auto &s : stretches)
  {
    work.push_back(std::max<std::int64_t>(
        1, static_cast<std::int64_t>(std::ceil((s.xi1 - s.xi0) / R))));
  }
  return work;
}

namespace
{

// A mesh vertex in um as the stations' vertex pass reads it.
std::array<double, 3> VertexUm(mfem::ParMesh &mesh, int v, double length_scale)
{
  const Point3 x = WalkVertex(mesh, v);
  return {x[0] / length_scale, x[1] / length_scale, x[2] / length_scale};
}

}  // namespace

std::array<double, 6> StretchVertexBox(std::span<const double> polyline, double tau)
{
  std::array<double, 6> b = {
      std::numeric_limits<double>::infinity(),  std::numeric_limits<double>::infinity(),
      std::numeric_limits<double>::infinity(),  -std::numeric_limits<double>::infinity(),
      -std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
  for (std::size_t k = 0; k < polyline.size(); k++)
  {
    b[k % 3] = std::min(b[k % 3], polyline[k] - tau);
    b[3 + k % 3] = std::max(b[3 + k % 3], polyline[k] + tau);
  }
  return b;
}

std::array<double, 6> MeshVertexBox(mfem::ParMesh &mesh, double length_scale)
{
  std::array<double, 6> b = {
      std::numeric_limits<double>::infinity(),  std::numeric_limits<double>::infinity(),
      std::numeric_limits<double>::infinity(),  -std::numeric_limits<double>::infinity(),
      -std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    const auto u = VertexUm(mesh, v, length_scale);
    for (int c = 0; c < 3; c++)
    {
      b[c] = std::min(b[c], u[c]);
      b[3 + c] = std::max(b[3 + c], u[c]);
    }
  }
  return b;
}

std::vector<StretchStations> StationsOnMesh(mfem::ParMesh &mesh,
                                            const std::vector<SectionStretch> &stretches,
                                            std::span<const int> rank_of, int order,
                                            double length_scale, double tau,
                                            std::span<const std::int64_t> global)
{
  MPI_Comm comm = mesh.GetComm();
  const int size = Mpi::Size(comm), rank = Mpi::Rank(comm);
  MFEM_VERIFY(rank_of.size() == stretches.size() &&
                  (global.empty() || global.size() == stretches.size()),
              "One owner rank a stretch (and one index in the whole list)!");
  std::vector<std::vector<double>> arclengths;
  std::vector<std::array<double, 6>> box;
  for (const auto &s : stretches)
  {
    arclengths.push_back(PolylineArclengths(s.polyline));
    box.push_back(StretchVertexBox(s.polyline, tau));
  }
  // Each rank's own vertices from the nodes (ruling P7-R58), in um; a vertex on a stretch's
  // polyline within its span (to tau) sends (stretch, xi) to the stretch's owner rank: the
  // stretch by its index in the whole list. The cost is a pass over the rank's stretches a
  // vertex: its own and those its vertices can meet when the list is a rank's part.
  std::vector<std::vector<double>> to(size);
  for (int v = 0; v < mesh.GetNV(); v++)
  {
    const std::array<double, 3> u = VertexUm(mesh, v, length_scale);
    for (std::size_t i = 0; i < stretches.size(); i++)
    {
      const auto &b = box[i];
      if (u[0] < b[0] || u[1] < b[1] || u[2] < b[2] || u[0] > b[3] || u[1] > b[4] ||
          u[2] > b[5])
      {
        continue;
      }
      const auto xi = ArclengthOnPolyline(stretches[i].polyline, arclengths[i], u, tau);
      if (xi && *xi >= stretches[i].xi0 - tau && *xi <= stretches[i].xi1 + tau)
      {
        to[rank_of[i]].insert(
            to[rank_of[i]].end(),
            {static_cast<double>(global.empty() ? static_cast<std::int64_t>(i) : global[i]),
             *xi});
      }
    }
  }
  const auto from = Exchange(std::move(to), comm);
  std::vector<std::vector<double>> nodes(stretches.size());
  bool defect = false;  // a message for a stretch this rank does not hold
  for (const auto &r : from)
  {
    for (std::size_t k = 0; k + 1 < r.size(); k += 2)
    {
      // The stretch a message names (its index in the whole list) as this rank's.
      const auto g = static_cast<std::int64_t>(r[k]);
      std::size_t i = stretches.size();
      if (global.empty())
      {
        i = (g >= 0 && static_cast<std::size_t>(g) < i) ? static_cast<std::size_t>(g) : i;
      }
      else if (const auto it = std::lower_bound(global.begin(), global.end(), g);
               it != global.end() && *it == g)
      {
        i = static_cast<std::size_t>(it - global.begin());
      }
      if (i == stretches.size())
      {
        defect = true;
        continue;
      }
      nodes[i].push_back(r[k + 1]);
    }
  }
  Mpi::GlobalOr(1, &defect, comm);
  if (defect)
  {
    throw std::logic_error("IDENTIFICATION v2 STOP in the stations on the mesh: a vertex's "
                           "message names a stretch its owner rank does not hold");
  }
  std::vector<StretchStations> out(stretches.size());
  for (std::size_t i = 0; i < stretches.size(); i++)
  {
    if (rank_of[i] != rank)
    {
      continue;
    }
    const auto &s = stretches[i];
    out[i].breakpoints =
        StationBreakpoints(arclengths[i], s.xi0, s.xi1, std::move(nodes[i]), tau);
    out[i].stations = MakeStations(s.polyline, arclengths[i], out[i].breakpoints, order);
  }
  return out;
}

namespace
{

// A walked item's record: its owner rank, its index there, the start cell (a local element
// of the receiver, or -1 with the sender's face-neighbour slot), its ends P0, P1 and the
// placed inward normal m, in the mesh's unit.
constexpr int kSegmentRecord = 13;

// Whether the segment p0 -> p1 meets the box [low - margin, high + margin] (the slab test).
bool SegmentMeetsBox(const Point3 &p0, const Point3 &p1, const Point3 &low,
                     const Point3 &high, double margin)
{
  double t0 = 0.0, t1 = 1.0;
  for (int d = 0; d < 3; d++)
  {
    const double lo = low[d] - margin, hi = high[d] + margin, v = p1[d] - p0[d];
    if (v == 0.0)
    {
      if (p0[d] < lo || p0[d] > hi)
      {
        return false;
      }
      continue;
    }
    double a = (lo - p0[d]) / v, b = (hi - p0[d]) / v;
    if (a > b)
    {
      std::swap(a, b);
    }
    t0 = std::max(t0, a);
    t1 = std::min(t1, b);
    if (t0 > t1)
    {
      return false;
    }
  }
  return true;
}

// One walked sub-segment or probe on a rank (its owner's key), its lattice ends and frame
// (the placed inward normal, the direction, their product), the cells it visited and the
// ghost cells it was forwarded to (sorted), and each held piece with its cell.
struct SegmentItem
{
  int owner = 0;
  std::int64_t id = 0;
  Point3 p0{}, p1{}, m{};
  Lattice3 q0{}, q1{};
  std::array<Lattice3, 3> frame{};
  std::vector<int> visited, forwarded;
  std::vector<std::pair<int, SegmentPiece>> pieces;
};

class SegmentWalker
{
public:
  SegmentWalker(WalkMesh &walk_, double delta_out_) : walk(walk_), delta_out(delta_out_) {}
  WalkMesh &walk;
  double delta_out;
  std::vector<SegmentItem> items;
  std::map<std::pair<int, std::int64_t>, std::size_t> slot_of;

  std::size_t Slot(const double *r)
  {
    const std::pair<int, std::int64_t> key = {static_cast<int>(r[0]),
                                              static_cast<std::int64_t>(r[1])};
    const auto [it, made] = slot_of.try_emplace(key, items.size());
    if (made)
    {
      SegmentItem item;
      item.owner = key.first;
      item.id = key.second;
      item.p0 = {r[4], r[5], r[6]};
      item.p1 = {r[7], r[8], r[9]};
      item.m = {r[10], r[11], r[12]};
      item.q0 = walk.lattice.Quantise(item.p0);
      item.q1 = walk.lattice.Quantise(item.p1);
      const Point3 d = {item.p1[0] - item.p0[0], item.p1[1] - item.p0[1],
                        item.p1[2] - item.p0[2]};
      const Point3 e = {item.m[1] * d[2] - item.m[2] * d[1],
                        item.m[2] * d[0] - item.m[0] * d[2],
                        item.m[0] * d[1] - item.m[1] * d[0]};
      const double ld = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]),
                   le = std::sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
      item.frame = {QuantiseDirection(item.m),
                    QuantiseDirection({d[0] / ld, d[1] / ld, d[2] / ld}),
                    QuantiseDirection({e[0] / le, e[1] / le, e[2] / le})};
      items.push_back(std::move(item));
    }
    return it->second;
  }

  void Flood(std::size_t slot, int start, std::vector<std::vector<double>> &to);
};

// The flood of one item from a local cell (design note 19.4 (2) in 1D): every cell reached
// through face neighbours whose box expanded by delta_out meets the item is clipped once
// (ClipSegment on its lattice cell: a property of the cell and the item, the same bits on
// every rank); a ghost neighbour gets the item in the next round, once.
void SegmentWalker::Flood(std::size_t slot, int start, std::vector<std::vector<double>> &to)
{
  auto &item = items[slot];
  std::vector<int> stack = {start};
  while (!stack.empty())
  {
    const int c = stack.back();
    stack.pop_back();
    const auto at = std::lower_bound(item.visited.begin(), item.visited.end(), c);
    if (at != item.visited.end() && *at == c)
    {
      continue;
    }
    item.visited.insert(at, c);
    const auto piece = ClipSegment(walk.Cell(c), item.q0, item.q1, item.frame);
    if (piece.held)
    {
      item.pieces.emplace_back(c, piece);
    }
    for (int i = walk.offsets[c]; i < walk.offsets[c + 1]; i++)
    {
      const auto &n = walk.neighbours[i];
      if (!SegmentMeetsBox(
              item.p0, item.p1, n.ghost ? walk.ghost_low[n.index] : walk.low[n.index],
              n.ghost ? walk.ghost_high[n.index] : walk.high[n.index], delta_out))
      {
        continue;
      }
      if (!n.ghost)
      {
        stack.push_back(n.index);
        continue;
      }
      const auto f =
          std::lower_bound(item.forwarded.begin(), item.forwarded.end(), n.index);
      if (f != item.forwarded.end() && *f == n.index)
      {
        continue;
      }
      item.forwarded.insert(f, n.index);
      auto &r = to[walk.ghost_rank[n.index]];
      r.insert(r.end(), {double(item.owner), double(item.id), -1.0,
                         double(walk.ghost_slot[n.index])});
      r.insert(r.end(), item.p0.begin(), item.p0.end());
      r.insert(r.end(), item.p1.begin(), item.p1.end());
      r.insert(r.end(), item.m.begin(), item.m.end());
    }
  }
}

// The rounds of the walk: the records each rank received start or continue their items
// (a ghost slot read as the sender's face-neighbour position), until no rank sends one.
void WalkSegments(SegmentWalker &walker, std::vector<std::vector<double>> to, MPI_Comm comm)
{
  const int size = Mpi::Size(comm);
  while (true)
  {
    double sent = 0.0;
    for (const auto &r : to)
    {
      sent += static_cast<double>(r.size());
    }
    Mpi::GlobalSum(1, &sent, comm);
    if (sent == 0.0)
    {
      return;
    }
    ServingPartAdd("the items' walk's exchange rounds (count)", 1.0);  // log only
    const auto from = Exchange(std::move(to), comm);
    to.assign(size, {});
    for (int r = 0; r < size; r++)
    {
      for (std::size_t k = 0; k + kSegmentRecord <= from[r].size(); k += kSegmentRecord)
      {
        const double *rec = from[r].data() + k;
        const std::size_t slot = walker.Slot(rec);
        const int start = (rec[2] >= 0.0)
                              ? static_cast<int>(rec[2])
                              : walker.walk.LocalCellOf(r, static_cast<int>(rec[3]));
        walker.Flood(slot, start, to);
      }
    }
  }
}

}  // namespace

namespace
{

// THE POTENTIAL AT A SECTION WALL'S CONTACT KNOTS (rulings WR-R27, WR-R32: the knots the
// contact check reads): knot i, the first knot of segment l of sub-segment u, at t =
// sub.t[l], from the piece of `wall[u]` that holds t (its interpolant); NaN at a free knot
// (group < 0) and where no piece holds it (the wall uncovered there).
std::vector<double> WallKnotPotentials(std::span<const WallSubSegment> subs,
                                       std::span<const int> group,
                                       const std::vector<std::vector<PieceValues>> &wall)
{
  const std::size_t n = group.size();
  std::vector<double> knot(n, std::numeric_limits<double>::quiet_NaN());
  for (std::size_t u = 0; u < subs.size() && u < wall.size(); u++)
  {
    for (std::size_t l = 0; l < subs[u].segments && l < subs[u].t.size(); l++)
    {
      const std::size_t i = (subs[u].first + l) % n;
      const double t = subs[u].t[l];
      for (std::size_t q = 0; group[i] >= 0 && q < wall[u].size(); q++)
      {
        const auto &p = wall[u][q];
        if (t >= p.t0 && t <= p.t1)
        {
          knot[i] = InterpolatePiece(p.values, p.t0, p.t1, t);
          break;
        }
      }
    }
  }
  return knot;
}

// Every reading knot of a readable contact run holds a finite potential.
bool ReadingKnotsFinite(std::span<const ContactRun> runs, std::span<const double> phi)
{
  for (const auto &r : runs)
  {
    for (std::size_t c = 0; r.readable && c < r.reading.size(); c++)
    {
      if (!std::isfinite(phi[static_cast<std::size_t>(r.reading[c])]))
      {
        return false;
      }
    }
  }
  return true;
}

// An item of the owner's: kind 0 a station's sub-segment (a = the station, b = the
// sub-segment, length its length in um), kind 1 a group's probe (a = the group, b = its
// reading point), kind 2 a station's extra segment (SectionIntegrand::feet: a = the
// station, b = its place in the list); `app` its stretch's application.
struct OwnerItem
{
  std::size_t app = 0;
  int kind = 0;
  std::size_t a = 0, b = 0;
  double length = 0.0;
};

// The fallback word of a stretch's build (the lane's contract 1): not held or not listed
// LISTING; refused or not accepted by the core's at-load checks STAMP; not a BUILT section
// with its arrays SECTION; GroupPoints not one a stored group GROUPS.
std::string StretchFallback(const SectionStretch &s, const HeldEntries &held)
{
  const auto it = held.builds.find(s.build);
  if (it == held.builds.end())
  {
    return "LISTING";
  }
  const auto &b = it->second;
  if (b.refusal && b.refusal->check == "LISTING")
  {
    return "LISTING";
  }
  if (b.refusal || !b.prepared.accepted)
  {
    return kStoreRefusalReason;
  }
  if (b.row.family != "SECTION" || b.row.state != "BUILT" || !b.has_arrays ||
      b.stored.wall_dimension != 1)
  {
    return "SECTION";
  }
  if (s.group_points.size() != static_cast<std::size_t>(b.stored.groups))
  {
    return "GROUPS";
  }
  return {};
}

}  // namespace

double SectionContactDeparture(std::span<const ContactRun> runs,
                               std::span<const WallSubSegment> subs,
                               std::span<const int> group,
                               const std::vector<std::vector<PieceValues>> &wall,
                               double v_ref, std::size_t groups)
{
  const auto phi = WallKnotPotentials(subs, group, wall);
  if (!ReadingKnotsFinite(runs, phi))
  {
    return std::numeric_limits<double>::infinity();
  }
  const auto V = ReadableGroupPotentials(runs, phi, static_cast<int>(groups));
  double scale = 0.0;
  for (const auto &pieces : wall)
  {
    for (const auto &p : pieces)
    {
      for (const double v : p.values)
      {
        scale = std::max(scale, std::abs(v - v_ref));
      }
    }
  }
  return ContactRunDeparture(runs, std::span(&phi, 1), std::span(&V, 1), scale);
}

std::vector<StretchApplication> ApplySectionsAtStations(
    mfem::ParMesh &mesh, const std::vector<SectionStretch> &stretches,
    std::span<const int> rank_of, const std::vector<StretchStations> &stations,
    const HeldEntries &held, std::span<const mfem::ParGridFunction *const> fields,
    std::span<const double> excitation, const StationWalkSettings &settings,
    const SectionIntegrand &integrand)
{
  MPI_Comm comm = mesh.GetComm();
  const int size = Mpi::Size(comm), rank = Mpi::Rank(comm);
  const std::size_t F = fields.size();
  MFEM_VERIFY(F >= 1 && fields[0] &&
                  (excitation.size() == F || (integrand.station && excitation.empty())) &&
                  rank_of.size() == stretches.size() && stations.size() == stretches.size(),
              "The sections at their stations need a field, its excitation and a rank and "
              "stations a stretch!");
  const int order = fields[0]->ParFESpace()->GetMaxElementOrder(), m = order + 1;
  const double tau = settings.tau, ls = settings.length_scale;
  const auto since = [](std::chrono::steady_clock::time_point t)
  { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count(); };
  auto part_started = std::chrono::steady_clock::now();
  // THE OWNER'S ITEMS (design note 7.3): each station's wall placed and cut into its
  // sub-segments; each group's reading points as probes 2 tau long along +e_z.
  std::vector<StretchApplication> apps;
  std::vector<std::vector<WallSubSegment>> subs;
  std::vector<OwnerItem> owned;
  std::vector<double> seeds, records;
  const auto add =
      [&](const OwnerItem &item, const Point3 &p0, const Point3 &p1, const Point3 &n)
  {
    const auto s = SubSegmentSeeds(p0, p1, n, tau);
    for (const auto &x : s)
    {
      seeds.insert(seeds.end(), x.begin(), x.end());
      records.insert(records.end(), {double(rank), double(owned.size()), -1.0, -1.0});
      records.insert(records.end(), p0.begin(), p0.end());
      records.insert(records.end(), p1.begin(), p1.end());
      records.insert(records.end(), n.begin(), n.end());
    }
    owned.push_back(item);
  };
  for (std::size_t i = 0; i < stretches.size(); i++)
  {
    if (rank_of[i] != rank)
    {
      continue;
    }
    const auto &s = stretches[i];
    StretchApplication app;
    app.stretch = i;
    app.fallback = StretchFallback(s, held);
    subs.emplace_back();
    if (app.fallback.empty())
    {
      const auto &b = held.builds.at(s.build);
      const int s_z =
          SectionStationSz(s.substrate_side);  // WR-R22: the member's side alone
      const auto &xy = b.stored.X;
      const std::size_t n = xy.size() / 2;
      subs.back() = WallSubSegments(xy, b.stored.group);
      app.stations.resize(stations[i].stations.size());
      for (std::size_t j = 0; j < stations[i].stations.size(); j++)
      {
        const auto frame = FrameOfStation(stations[i].stations[j], s.metal_side, s_z);
        for (std::size_t u = 0; u < subs.back().size(); u++)
        {
          const auto &sub = subs.back()[u];
          const std::size_t last = (sub.first + sub.segments) % n;
          Point3 inward;
          for (int c = 0; c < 3; c++)
          {
            inward[c] = sub.inward[0] * frame.normal[c] + sub.inward[1] * frame.up[c];
          }
          add({apps.size(), 0, j, u,
               std::hypot(xy[2 * last] - xy[2 * sub.first],
                          xy[2 * last + 1] - xy[2 * sub.first + 1])},
              PlacedKnot(frame, &xy[2 * sub.first], ls),
              PlacedKnot(frame, &xy[2 * last], ls), inward);
        }
        const auto extra = integrand.feet
                               ? integrand.feet(apps.size(), j, b, s.unread_places)
                               : std::vector<std::array<double, 6>>{};
        for (std::size_t e = 0; e < extra.size(); e++)
        {
          const auto &x = extra[e];
          Point3 inward;
          for (int c = 0; c < 3; c++)
          {
            inward[c] = x[4] * frame.normal[c] + x[5] * frame.up[c];
          }
          add({apps.size(), 2, j, e, std::hypot(x[2] - x[0], x[3] - x[1])},
              PlacedKnot(frame, &x[0], ls), PlacedKnot(frame, &x[2], ls), inward);
        }
      }
      for (std::size_t k = 0; k < s.group_points.size() && !integrand.station; k++)
      {
        for (std::size_t q = 0; q < s.group_points[k].size() / 3; q++)
        {
          const double *x = &s.group_points[k][3 * q];
          const Point3 p0 = {x[0] * ls, x[1] * ls, x[2] * ls};
          add({apps.size(), 1, k, q, 0.0}, p0, {p0[0], p0[1], p0[2] + 2.0 * tau},
              {1.0, 0.0, 0.0});
        }
      }
    }
    apps.push_back(std::move(app));
  }
  // THE SEEDS (one per item end), located; each found seed starts its item in the holding
  // cell's rank.
  ServingPartAdd("of the items and their walk: the items formed", since(part_started));
  auto sub_started = std::chrono::steady_clock::now();
  WalkMesh walk(mesh);
  ServingPartAdd("of the items and their walk: the mesh tables", since(sub_started));
  sub_started = std::chrono::steady_clock::now();
  std::vector<std::vector<double>> to(size);
  double count = static_cast<double>(seeds.size());
  Mpi::GlobalSum(1, &count, comm);
  if (count > 0.0)
  {
    const std::size_t n = seeds.size() / 3;
    mfem::Vector xyz(static_cast<int>(3 * n));
    for (std::size_t i = 0; i < n; i++)
    {
      for (int d = 0; d < 3; d++)
      {
        xyz(static_cast<int>(d * n + i)) = seeds[3 * i + d];
      }
    }
    // the candidates by cell, the cell's length taken from the mesh
    DistributedPointLocator locator(mesh, 3, 0, kLocatorReceiveBarBytes, 0.0);
    const auto found = locator.Locate(xyz, nullptr, false);
    {
      const auto &st = locator.Stats();  // log only
      ServingLocatorParts(st.scan, st.calls, st.answers, static_cast<double>(st.rounds),
                          static_cast<double>(st.sent), static_cast<double>(st.received));
      ServingPartAdd("the point locator's points (count)", static_cast<double>(st.points));
      ServingPartAdd("the point locator's first points of a cell (count)",
                     static_cast<double>(st.firsts));
      ServingPartAdd("the point locator's cells learned (count)",
                     static_cast<double>(st.cells));
      // each locator's largest, added over the stage's locators (the parts add): with
      // the locators' count the reader has the mean of the largest
      ServingPartAdd("the point locator's largest receive of a round, added over the "
                     "locators (count)",
                     static_cast<double>(st.most_received));
      ServingPartAdd("the point locator's largest message to one rank, added over the "
                     "locators (count)",
                     static_cast<double>(st.largest_message));
      ServingPartAdd("the point locator's locators (count)", 1.0);
      ServingPartAdd("the point locator's counts' call", st.calls_counts);
      ServingPartAdd("the point locator's coordinates' call", st.calls_coordinates);
      ServingPartAdd("the point locator's answers' call", st.calls_answers);
      ServingPartAdd("the point locator's declined attempts (count)",
                     static_cast<double>(st.declined));
      ServingPartAdd("the point locator's ranks sent to, added over the rounds (count)",
                     static_cast<double>(st.destinations));
    }
    for (std::size_t i = 0; i < n; i++)
    {
      if (found.owners[i] < size && found.elements[i] >= 0)
      {
        records[kSegmentRecord * i + 2] = found.elements[i];
        auto &r = to[found.owners[i]];
        r.insert(r.end(), records.begin() + kSegmentRecord * i,
                 records.begin() + kSegmentRecord * (i + 1));
      }
    }
  }
  ServingPartAdd("of the items and their walk: the seeds located", since(sub_started));
  ServingPartAdd("the items' seeds (count)", static_cast<double>(seeds.size() / 3));
  sub_started = std::chrono::steady_clock::now();
  SegmentWalker walker(walk, settings.delta_out);
  WalkSegments(walker, std::move(to), comm);
  ServingPartAdd("of the items and their walk: the items walked", since(sub_started));
  ServingPartAdd("the stations' items and their walk", since(part_started));
  {  // what a rank works on: its own runs' stations; the wall pieces its cells hold
    double own_stations = 0.0, held_pieces = 0.0;
    for (const auto &app : apps)
    {
      own_stations += static_cast<double>(app.stations.size());
    }
    for (const auto &item : walker.items)
    {
      held_pieces += static_cast<double>(item.pieces.size());
    }
    ServingPartAdd("the stations (count)", own_stations);
    ServingPartAdd("the stations' wall pieces (count)", held_pieces);
  }
  // THE VALUES IN ROUNDS (a memory law, not physics; no value depends on a round's size):
  // the owners' items are taken `per_round` ids a round, the same number on every rank; a
  // round's pieces are evaluated by their cells' ranks, sent, and held by the owner until
  // their application is finished (BringValues, ReleaseValues below). per_round: the
  // settings' round_bytes over kPassRecordCopies records of the mean item's pieces (all
  // ranks' pieces over all ranks' items), at least 1; every item in one round when
  // round_bytes is 0. An application larger than a round is held whole.
  const std::size_t record = 3 + F * m;
  auto items_most = static_cast<std::int64_t>(owned.size());
  Mpi::GlobalMax(1, &items_most, comm);
  std::int64_t per_round = std::max<std::int64_t>(items_most, 1);
  if (settings.round_bytes > 0.0)
  {
    double sums[2] = {static_cast<double>(owned.size()), 0.0};  // items, pieces
    for (const auto &item : walker.items)
    {
      sums[1] += static_cast<double>(item.pieces.size());
    }
    Mpi::GlobalSum(2, sums, comm);
    const double an_item = kPassRecordCopies * 8.0 * static_cast<double>(record) *
                           ((sums[0] > 0.0) ? sums[1] / sums[0] : 0.0);
    const double n = (an_item > 0.0) ? std::floor(settings.round_bytes / an_item)
                                     : static_cast<double>(per_round);
    per_round = !(n >= 1.0)                             ? 1
                : (n >= static_cast<double>(per_round)) ? per_round
                                                        : static_cast<std::int64_t>(n);
  }
  const std::int64_t rounds =
      std::max<std::int64_t>((items_most + per_round - 1) / per_round, 1);
  ServingPartAdd("the pass's value rounds (count)", static_cast<double>(rounds));
  // Per owned item its pieces, sorted by (t0, t1, values): the order every partition gives.
  std::vector<std::vector<std::vector<double>>> pieces(owned.size());
  std::int64_t round = 0;       // the rounds run so far: every id below round x per_round
  double rounds_seconds = 0.0;  // is in
  // ONE ROUND (collective: every rank runs `rounds` of them, in order).
  // THE PER-PIECE VALUES (design note 7.4 (2)): each held piece evaluated by its cell's
  // rank at its p + 1 parameters, every field; one record a piece to the item's owner: id,
  // t0, t1, then the values field after field.
  // THE ROUNDS READ (log only: no value reads it): over the ranks, a round's LEAST exchange
  // seconds (the last rank in: the collective's own cost) and its MOST work before the
  // exchange (a rank's products since the exchange before and its values of the round):
  // the exchange's part holds the wait for that rank; summed over the rounds.
  auto work_started = std::chrono::steady_clock::now();  // the exchange before's end
  const auto RunRound = [&]()
  {
    const auto round_started = std::chrono::steady_clock::now();
    to.assign(size, {});
    for (const auto &item : walker.items)
    {
      if (item.id / per_round != round)
      {
        continue;
      }
      for (const auto &[cell, piece] : item.pieces)
      {
        auto &r = to[item.owner];
        r.insert(r.end(), {double(item.id), piece.t0, piece.t1});
        const auto t = PieceParameters(piece.t0, piece.t1, order);
        std::vector<mfem::IntegrationPoint> ip;
        for (const double u : t)
        {
          ip.push_back(ExtendedReference(mesh, cell,
                                         {item.p0[0] + u * (item.p1[0] - item.p0[0]),
                                          item.p0[1] + u * (item.p1[1] - item.p0[1]),
                                          item.p0[2] + u * (item.p1[2] - item.p0[2])}));
        }
        if (integrand.pieces)  // every field at once: the shapes once a point
        {
          const auto before = r.size();
          r.resize(before + F * ip.size());
          integrand.pieces(fields, cell, ip, item.p0, item.p1,
                           std::span<double>(r).subspan(before));
        }
        for (std::size_t fi = 0; fi < F && !integrand.pieces; fi++)
        {
          const auto before = r.size();
          r.resize(before + ip.size());
          if (integrand.piece)
          {
            integrand.piece(fields[fi], cell, ip, item.p0, item.p1,
                            std::span<double>(r).subspan(before));
          }
          for (std::size_t q = 0; q < ip.size() && !integrand.piece; q++)
          {
            r[before + q] = fields[fi]->GetValue(cell, ip[q]);
          }
        }
      }
    }
    ServingPartAdd("the pieces' values", since(round_started));
    const auto exchange_started = std::chrono::steady_clock::now();
    double work_most = since(work_started);
    auto from = Exchange(std::move(to), comm);
    double exchange_least = since(exchange_started);
    ServingPartAdd("the values' exchange", exchange_least);
    Mpi::GlobalMin(1, &exchange_least, comm);
    Mpi::GlobalMax(1, &work_most, comm);
    ServingPartAdd("the values' exchange, the last rank in", exchange_least);
    ServingPartAdd("the work before an exchange, the slowest rank of each round",
                   work_most);
    work_started = std::chrono::steady_clock::now();
    rounds_seconds += since(round_started);  // the owner's reading below: its products'
    const auto first = static_cast<std::size_t>(round * per_round);
    const std::size_t last =
        std::min(owned.size(), first + static_cast<std::size_t>(per_round));
    for (auto &r : from)
    {
      for (std::size_t k = 0; k + record <= r.size(); k += record)
      {
        pieces[static_cast<std::size_t>(r[k])].emplace_back(r.begin() + k + 1,
                                                            r.begin() + k + record);
      }
      std::vector<double>().swap(r);  // read: released source by source
    }
    for (std::size_t id = first; id < last; id++)
    {
      std::sort(pieces[id].begin(), pieces[id].end());
    }
    round++;
  };
  // An application's items are consecutive ids [app_first, app_last): its values are in
  // once every id below app_last is (BringValues runs the rounds still owed for it); after
  // its products its items' pieces are released.
  std::vector<std::size_t> app_first(apps.size(), 0), app_last(apps.size(), 0);
  for (std::size_t id = owned.size(); id-- > 0;)
  {
    app_first[owned[id].app] = id;
  }
  for (std::size_t id = 0; id < owned.size(); id++)
  {
    app_last[owned[id].app] = id + 1;
  }
  const auto BringValues = [&](std::size_t ai)
  {
    while (round<rounds &&static_cast<std::int64_t>(app_last[ai])> round * per_round)
    {
      RunRound();
    }
  };
  const auto ReleaseValues = [&](std::size_t ai)
  {
    for (std::size_t id = app_first[ai]; id < app_last[ai]; id++)
    {
      std::vector<std::vector<double>>().swap(pieces[id]);
    }
  };
  const auto products_started = std::chrono::steady_clock::now();
  const auto values = [&](std::size_t id, std::size_t fi)
  {
    std::vector<PieceValues> out;
    for (const auto &p : pieces[id])
    {
      out.push_back(
          {p[0], p[1],
           std::vector<double>(p.begin() + 2 + fi * m, p.begin() + 2 + (fi + 1) * m)});
    }
    return out;
  };
  // THE OWNER'S ASSEMBLY (design note 4.1, 7.4 (4), 19.6): per stretch its items' ids.
  std::vector<std::vector<std::vector<std::size_t>>> walls(apps.size()),
      probes(apps.size()), extras(apps.size());
  for (std::size_t id = 0; id < owned.size(); id++)
  {
    const auto &o = owned[id];
    auto &list = (o.kind == 0)   ? walls[o.app]
                 : (o.kind == 1) ? probes[o.app]
                                 : extras[o.app];
    list.resize(std::max(list.size(), o.a + 1));
    list[o.a].push_back(id);
  }
  const double clip_bar = settings.delta_out / ls;
  // THE SECTIONS' CONTACT RUNS (WR-R27; the Maxwell route's unit), once a build: its SMP's
  // intervals by the entry's rep_conductors; a build whose runs cannot be formed: none.
  std::map<std::string, std::optional<std::vector<ContactRun>>> contact_runs;
  const auto runs_of =
      [&](const StoredBuild &b) -> const std::optional<std::vector<ContactRun>> &
  {
    auto [it, fresh] = contact_runs.try_emplace(b.row.name);
    try
    {
      SectionProblem p;
      if (fresh && !ReadSmpSectionProblem(b.entry.at("smp"), p))
      {
        const auto smp_groups =
            b.entry.at("rep_conductors").get<std::vector<std::vector<int>>>();
        it->second =
            SectionContactRuns(b.stored.X, b.stored.group, p, smp_groups, settings.t_um);
      }
    }
    catch (const std::exception &)
    {
      it->second.reset();  // CONTACT-RUN: a defect of the stored model (CONDUCTORS)
    }
    return it->second;
  };
  for (std::size_t ai = 0; ai < apps.size(); ReleaseValues(ai), ai++)
  {
    BringValues(ai);
    auto &app = apps[ai];
    if (!app.fallback.empty())
    {
      continue;
    }
    const auto &s = stretches[app.stretch];
    const auto &b = held.builds.at(s.build);
    const std::size_t G = static_cast<std::size_t>(b.stored.groups),
                      n = b.stored.X.size() / 2;
    const auto &st = stations[app.stretch].stations;
    app.groups.resize(F);
    app.sums.resize(F);
    // The electrostatic route's check reads the contact runs of the section's SMP; an entry
    // without one has none to read (in a run it is GROUPS before the walk): not checked.
    const auto *runs =
        (integrand.station || !b.entry.contains("smp")) ? nullptr : &runs_of(b);
    app.contact.assign(F, std::numeric_limits<double>::quiet_NaN());
    app.sliver = runs != nullptr && runs->has_value() &&
                 std::any_of((*runs)->begin(), (*runs)->end(),
                             [](const ContactRun &r) { return !r.readable; });
    // THE PLACES NOT READ (ruling WR-R54): a run at a place the lookup did not read keeps
    // no reading knot; a group with a readable run that keeps none is blind (counted).
    std::vector<ContactRun> read_runs;
    if (runs != nullptr && runs->has_value())
    {
      std::vector<int> unread;
      std::set<int> had, kept;
      for (const auto &r : **runs)
      {
        const bool off = r.sheet >= 0 &&
                         ((s.unread_places >> ContactPlaceBit(r.sheet, r.side)) & 1) != 0;
        unread.insert(unread.end(), off ? r.reading.begin() : r.reading.end(),
                      r.reading.end());
        app.unread_runs += (off && r.readable) ? 1.0 : 0.0;
        if (r.readable)
        {
          had.insert(r.group);
          if (!off)
          {
            kept.insert(r.group);  // a readable run left in the check
          }
        }
      }
      std::sort(unread.begin(), unread.end());
      read_runs = RunsReadAt(**runs, unread);
      app.unread_places = static_cast<double>(std::popcount(s.unread_places));
      app.blind_groups = static_cast<double>(had.size() - kept.size());
    }
    for (std::size_t fi = 0; fi < F; fi++)
    {
      // THE GROUP POTENTIALS BY POSITION (P7-R33): the value at each reading point from
      // the one piece that starts there (t0 = 0), the mean and the spread a group.
      auto &g = app.groups[fi];
      g.potential.assign(G, 0.0);
      g.spread.assign(G, 0.0);
      for (std::size_t k = 0; k < G && !integrand.station; k++)
      {
        double sum = 0.0, lo = std::numeric_limits<double>::infinity(), hi = -lo;
        for (const std::size_t id : probes[ai][k])
        {
          const auto pv = values(id, fi);
          const double v = (!pv.empty() && pv[0].t0 == 0.0)
                               ? InterpolatePiece(pv[0].values, pv[0].t0, pv[0].t1, 0.0)
                               : std::numeric_limits<double>::quiet_NaN();
          sum += v;
          lo = std::min(lo, v);
          hi = std::max(hi, v);
        }
        g.potential[k] = sum / static_cast<double>(probes[ai][k].size());
        g.spread[k] = std::isfinite(g.potential[k]) ? hi - lo : g.potential[k];
      }
      const double bar =
          integrand.station
              ? 0.0
              : kGroupSpreadBar * std::max(std::abs(excitation[fi]), kGroupSpreadFloor);
      for (std::size_t k = 0; k < G && !integrand.station; k++)
      {
        g.conductors = g.conductors || !std::isfinite(g.potential[k]) ||
                       !std::isfinite(g.spread[k]) || g.spread[k] > bar;
      }
      // Each station's load, K-vector and energies (the owned slot 0: page S, a section's).
      for (std::size_t j = 0; j < st.size(); j++)
      {
        auto &rec = app.stations[j];
        rec.fields.resize(F);
        auto &sf = rec.fields[fi];
        sf.load.assign(n, 0.0);
        std::vector<std::vector<PieceValues>> wall(subs[ai].size());
        std::vector<double> lengths(subs[ai].size());
        for (std::size_t u = 0; u < subs[ai].size(); u++)
        {
          wall[u] = values(walls[ai][j][u], fi);
          lengths[u] = owned[walls[ai][j][u]].length;
        }
        GroupPotentials own;  // the station's own group potentials (WM-R6): the integrand's
        if (integrand.foot)
        {
          std::vector<std::vector<PieceValues>> extra;
          for (std::size_t e = 0; j < extras[ai].size() && e < extras[ai][j].size(); e++)
          {
            extra.push_back(values(extras[ai][j][e], fi));
          }
          integrand.foot(ai, j, fi, std::move(extra));
        }
        if (integrand.station)
        {
          integrand.station(ai, j, fi, b, subs[ai], lengths, wall, own);
          g.conductors = g.conductors || own.conductors;
        }
        const GroupPotentials &use = integrand.station ? own : g;
        double uncovered = 0.0;
        for (std::size_t u = 0; u < subs[ai].size(); u++)
        {
          AddSubSegmentLoad(subs[ai][u], n, lengths[u], wall[u], order, sf.load);
          uncovered += UncoveredFraction(wall[u]) * lengths[u];
        }
        rec.uncovered = uncovered;
        rec.clipped = uncovered > clip_bar;
        if (runs != nullptr && G > 0 && !rec.clipped && !g.conductors)
        {
          // THE CONTACT CHECK (WR-R27 (2)); runs not formed (CONTACT-RUN): refused.
          const double d = runs->has_value() ? SectionContactDeparture(read_runs, subs[ai],
                                                                       b.stored.group, wall,
                                                                       g.potential[0], G)
                                             : std::numeric_limits<double>::infinity();
          app.contact[fi] = std::isnan(app.contact[fi]) ? d : std::max(app.contact[fi], d);
          g.conductors = g.conductors || d > kContactRunBar;
        }
        if (!use.conductors)
        {
          sf.amplitudes = ProjectWallLoad(b.stored, b.prepared, sf.load, use.potential);
          sf.energies = OwnedSlotEnergies(b.stored, sf.amplitudes, std::vector<int>{0});
          std::vector<double>().swap(sf.load);  // Q3 (WR-R58): no reader after this
        }
      }
      // THE STATION SUMS (design note 19.6): the sub-intervals in order, a sub-interval's
      // stations in Gauss order, each set apart; the clipped stations left out, and with
      // them every station of their sub-interval in both sets (ruling WR-R9: such a
      // sub-interval is raw as a whole, STATION-CLIPPED).
      std::vector<char> left_out;
      for (std::size_t j = 0; j < st.size(); j++)
      {
        left_out.resize(std::max(left_out.size(), st[j].interval + 1), 0);
        left_out[st[j].interval] |= app.stations[j].clipped ? 1 : 0;
      }
      for (int set = 0; set < 2 && !g.conductors; set++)
      {
        auto &sum = app.sums[fi][set];
        for (std::size_t j = 0; j < st.size(); j++)
        {
          if (st[j].set != set || left_out[st[j].interval] != 0)
          {
            continue;
          }
          const auto &e = app.stations[j].fields[fi].energies;
          if (sum.empty())
          {
            for (const auto &t : e)
            {
              sum.push_back({t.type, 0.0});
            }
          }
          for (std::size_t t = 0; t < e.size(); t++)
          {
            sum[t].energy += st[j].weight * e[t].energy;
          }
        }
      }
    }
    for (std::size_t j = 0; j < st.size(); j++)
    {
      if (app.stations[j].clipped)
      {
        app.clipped[st[j].set]++;
        app.clipped_weight[st[j].set] += st[j].weight;
      }
    }
  }
  while (round < rounds)  // the rounds this rank's applications did not ask for
  {
    RunRound();
  }
  ServingPartAdd("the stations' products", since(products_started) - rounds_seconds);
  return apps;
}

std::map<std::string, std::string>
StationDumpFiles(const std::vector<StretchApplication> &apps,
                 const std::vector<SectionStretch> &stretches,
                 const std::vector<StretchStations> &stations, MPI_Comm comm)
{
  // This rank's records in (owner, field, station) order: its apps are its block's
  // stretches in the list's (owner) order, and the blocks are contiguous in that order, so
  // the gather in rank order keeps one order for the records and the rows.
  constexpr int kRow = 7;
  std::vector<OwnerDumpRecord> records;
  std::vector<double> rows;
  for (const auto &app : apps)
  {
    if (!app.fallback.empty())
    {
      continue;
    }
    const auto &s = stretches[app.stretch];
    const auto &st = stations[app.stretch].stations;
    for (std::size_t fi = 0; fi < app.groups.size(); fi++)
    {
      for (std::size_t j = 0; j < st.size(); j++)
      {
        const auto &f = app.stations[j].fields[fi];
        records.push_back({s.owner,
                           static_cast<int>(fi),
                           s.build,
                           {},
                           f.load,
                           app.groups[fi].potential,
                           f.amplitudes,
                           f.energies});
        rows.insert(rows.end(), {st[j].xi, st[j].weight, app.stations[j].uncovered,
                                 app.stations[j].clipped ? 1.0 : 0.0, double(st[j].set),
                                 double(st[j].interval), double(st[j].gauss)});
      }
    }
  }
  auto gathered = GatherOwnerDumpRecords(records, comm);
  const int size = Mpi::Size(comm);
  int count = static_cast<int>(rows.size());
  std::vector<int> counts(size, 0), offsets(size + 1, 0);
  MPI_Gather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
  for (int r = 0; r < size; r++)
  {
    offsets[r + 1] = offsets[r] + counts[r];
  }
  std::vector<double> all(Mpi::Root(comm) ? offsets[size] : 0);
  MPI_Gatherv(rows.data(), count, MPI_DOUBLE, all.data(), counts.data(), offsets.data(),
              MPI_DOUBLE, 0, comm);
  if (!Mpi::Root(comm))
  {
    return {};
  }
  MFEM_VERIFY(all.size() == kRow * gathered.size(),
              "The station dump's rows and records must be gathered alike!");
  auto files = OwnerDumpFiles(gathered);
  files["stations.npy"] = npy::FormatNpy(npy::Float64Array({gathered.size(), kRow}, all));
  return files;
}

}  // namespace palace::identv2
