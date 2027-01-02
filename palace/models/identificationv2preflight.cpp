// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "identificationv2preflight.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <fmt/format.h>
#include <nlohmann/json.hpp>
#include "models/identificationv2.hpp"
#include "models/identificationv2devicestage.hpp"
#include "models/identificationv2library.hpp"
#include "models/identificationv2lookup.hpp"
#include "models/identificationv2mesh.hpp"
#include "models/identificationv2sha256.hpp"
#include "models/identificationv2splitstage.hpp"
#include "models/identificationv2stationlist.hpp"
#include "models/surfaceresponselibrarycheck.hpp"
#include "utils/iodata.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2
{

namespace
{

constexpr double kInf = std::numeric_limits<double>::infinity();

// The kept triangles' ids in the order of their welded triples (sorted node ids).
std::vector<std::int64_t> TriangleOrder(const EdgeClassification &c)
{
  std::vector<std::int64_t> order(c.triangle.size());
  std::iota(order.begin(), order.end(), std::int64_t(0));
  std::sort(order.begin(), order.end(),
            [&c](std::int64_t a, std::int64_t b) { return c.triangle[a] < c.triangle[b]; });
  return order;
}

}  // namespace

SheetFaces SheetFacesOf(const BoundaryTriangles &gathered, const EdgeClassification &c,
                        double tau_id)
{
  const std::vector<std::int64_t> order = TriangleOrder(c);
  std::vector<std::pair<std::int64_t, SheetFace>> found;
  SheetFaces out;
  for (std::size_t i = 0; i < gathered.kind.size(); i++)
  {
    if (!(gathered.kind[i] & kKindMetal))
    {
      continue;
    }
    const double *x = gathered.xyz.data() + 9 * i;
    std::array<std::int64_t, 3> w;
    for (int j = 0; j < 3; j++)
    {
      w[j] = WeldedNodeOf(c.node, {x[3 * j], x[3 * j + 1], x[3 * j + 2]}, tau_id);
    }
    if (w[0] < 0 || w[1] < 0 || w[2] < 0)
    {
      out.unwelded++;
      continue;
    }
    std::sort(w.begin(), w.end());
    const auto it =
        std::lower_bound(order.begin(), order.end(), w,
                         [&c](std::int64_t t, const std::array<std::int64_t, 3> &v)
                         { return c.triangle[t] < v; });
    if (it == order.end() || c.triangle[*it] != w)
    {
      out.not_kept++;
      continue;
    }
    // The sign of the z of (b - a) x (c - a) in the winding as gathered, exactly (the turn
    // at b: (b - a) x (c - b) has the same z); 0, or a corner outside the exact domain: no
    // word.
    int nz = 0;
    try
    {
      nz = ExactTurnSign(x, x + 3, x + 6);
    }
    catch (const LookupInputError &)
    {
      nz = 0;
    }
    if (nz == 0)
    {
      out.vertical++;
      continue;
    }
    found.push_back({*it,
                     {static_cast<std::int8_t>(nz), gathered.material[2 * i],
                      gathered.material[2 * i + 1]}});
  }
  std::stable_sort(found.begin(), found.end(),
                   [](const auto &a, const auto &b) { return a.first < b.first; });
  out.off.assign(c.triangle.size() + 1, 0);
  for (std::size_t i = 0, j = 0; i < found.size(); i = j)
  {
    std::vector<SheetFace> copies;
    for (j = i; j < found.size() && found[j].first == found[i].first; j++)
    {
      copies.push_back(found[j].second);
    }
    bool joined = false;
    for (const SheetFace &f : JoinCrackCopies(copies, joined))
    {
      out.off[found[i].first + 1]++;
      out.face.push_back(f);
    }
    out.joined += joined ? 1 : 0;
  }
  std::partial_sum(out.off.begin(), out.off.end(), out.off.begin());
  return out;
}

std::vector<SheetFace> FacesInCut(const split::CutProblem &cp, std::int32_t layer,
                                  const SheetFaces &faces, const EdgeClassification &c,
                                  const split::MetalInBoxFunction &metal, double r_cut)
{
  std::vector<std::vector<Point3>> S;
  double x0 = kInf, x1 = -kInf, y0 = kInf, y1 = -kInf;
  for (const auto &P : cp.S)
  {
    S.emplace_back();
    for (const auto &p : P)
    {
      S.back().push_back({p[0], p[1], 0.0});
      x0 = std::min(x0, p[0]);
      x1 = std::max(x1, p[0]);
      y0 = std::min(y0, p[1]);
      y1 = std::max(y1, p[1]);
    }
  }
  // The query's box only gathers candidates (dilated by twice r_cut: a superset whatever
  // its rounding); the predicate decides.
  split::MetalInBoxQuery q;
  q.x0 = x0 - 2.0 * r_cut;
  q.x1 = x1 + 2.0 * r_cut;
  q.y0 = y0 - 2.0 * r_cut;
  q.y1 = y1 + 2.0 * r_cut;
  q.layers = {layer};
  std::vector<SheetFace> out;
  for (const std::int64_t t : metal(q).triangle)
  {
    const auto &v = c.triangle[t];
    if (split::PlanTriangleDistance({c.node[v[0]], c.node[v[1]], c.node[v[2]]}, S) <= r_cut)
    {
      out.insert(out.end(), faces.face.begin() + faces.off[t],
                 faces.face.begin() + faces.off[t + 1]);
    }
  }
  return out;
}

namespace
{

// The own or facing layer of a cut: the layer whose least z is z (P5 hands that z); -1
// none (z NaN) or no layer's z (a film off the z planes: the caller counts it, P6-R118).
std::int32_t LayerAt(const std::vector<double> &layer_z, double z)
{
  for (std::size_t l = 0; l < layer_z.size(); l++)
  {
    if (layer_z[l] == z)
    {
      return static_cast<std::int32_t>(l);
    }
  }
  return -1;
}

}  // namespace

// The device side of a formed problem in um: S (the cut's stretch, x to_um), the kept
// pieces' A then B (ProblemOf's own rows: KeptPieces), z0 and zf; the weight and the owned
// stretch are the owner's (RunPreflightStage).
void PreflightDeviceSide(const split::CutProblem &cp, double R, PreflightProblem &p)
{
  const double k = cp.to_um;
  for (const auto &P : cp.S)
  {
    p.S_um.emplace_back();
    for (std::size_t i = 0; i < P.size(); i++)
    {
      p.S_um.back().push_back({P[i][0] * k, P[i][1] * k});
    }
  }
  for (const std::size_t j : KeptPieces(cp, R))
  {
    p.ab_um.push_back({cp.A[j][0] * k, cp.A[j][1] * k, cp.B[j][0] * k, cp.B[j][1] * k});
  }
  p.z0_um = cp.z0 * k;
  p.zf_um = cp.zf * k;
}

void FillFormedProblem(const split::CutProblem &cp, bool is_corner, std::int32_t own,
                       std::int32_t facing, int side, double R,
                       const split::OwnerList &list, std::span<const double> chain_length,
                       std::span<const KeptPolyline> kept, double to_um,
                       PreflightProblem &p)
{
  p.owner = cp.owner;
  p.family = is_corner ? 0 : 1;
  p.layer = own;
  p.facing_layer = facing;
  p.side = side;
  PreflightDeviceSide(cp, R, p);
  // THE OWNED LENGTH AND STRETCH: the owner's spans, by the hand-over's one function (its
  // floor included); a corner owns its turn run (its class arms are T1 homes).
  const auto row = static_cast<std::size_t>(cp.owner);
  p.weight_pm = OwnedLengthPm(list, row, chain_length, to_um);
  p.owned_um = is_corner ? OwnedPolylinesUm(list, row, kept, to_um) : p.S_um;
}

namespace
{

// WholeSpanOf on span K of row ROW of LIST.
bool WholeSpanAt(const split::OwnerList &list, std::size_t row, std::int64_t k)
{
  return WholeSpanOf(list.flags.at(row), list.span_off.at(row + 1) - list.span_off.at(row),
                     list.span_xi0.at(k), list.span_xi1.at(k));
}

}  // namespace

std::int64_t OwnedLengthPm(const split::OwnerList &list, std::size_t row,
                           std::span<const double> chain_length, double to_um)
{
  double length = 0.0;
  for (auto k = list.span_off.at(row); k < list.span_off.at(row + 1); k++)
  {
    const double L = chain_length[static_cast<std::size_t>(list.span_chain.at(k))];
    const double xi0 = list.span_xi0.at(k), xi1 = list.span_xi1.at(k);
    length += WholeSpanAt(list, row, k) ? L : (xi0 <= xi1 ? xi1 - xi0 : L - xi0 + xi1);
  }
  const double pm = std::rint(length * to_um * 1e6);
  if (!(pm >= 0.0 && pm < 0x1p62))
  {
    throw std::logic_error("an owned length outside an int64 of pm");
  }
  return std::max<std::int64_t>(1, static_cast<std::int64_t>(pm));  // THE FLOOR (P6-R124)
}

std::vector<std::vector<std::array<double, 2>>>
OwnedPolylinesUm(const split::OwnerList &list, std::size_t row,
                 std::span<const KeptPolyline> kept, double to_um)
{
  std::vector<std::vector<std::array<double, 2>>> out;
  for (auto k = list.span_off.at(row); k < list.span_off.at(row + 1); k++)
  {
    const KeptPolyline &c = kept[static_cast<std::size_t>(list.span_chain.at(k))];
    const std::size_t n = c.x.size(), m = c.s.size();  // m = n + 1 on a loop: s[n] = L
    const auto node = [&](std::size_t i) -> std::array<double, 2>
    { return {c.x[i % n][0] * to_um, c.x[i % n][1] * to_um}; };
    const auto at = [&](double xi) -> std::array<double, 2>  // on its piece [s_i, s_i+1]
    {
      const auto up = std::upper_bound(c.s.begin(), c.s.end(), xi) - c.s.begin();
      const auto i = std::clamp<std::size_t>(static_cast<std::size_t>(up), 1, m - 1) - 1;
      const double d = c.s[i + 1] - c.s[i], f = d > 0.0 ? (xi - c.s[i]) / d : 0.0;
      const auto a = node(i), b = node(i + 1);
      return {a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])};
    };
    std::vector<std::array<double, 2>> poly;
    const auto run = [&](double a, double b, bool first)  // the nodes strictly inside
    {
      if (first)
      {
        poly.push_back(at(a));
      }
      for (std::size_t i = 0; i < m; i++)
      {
        if (a < c.s[i] && c.s[i] < b)
        {
          poly.push_back(node(i));
        }
      }
      poly.push_back(at(b));
    };
    const double L = c.s.back(), xi0 = list.span_xi0.at(k), xi1 = list.span_xi1.at(k);
    if (WholeSpanAt(list, row, k))
    {
      run(0.0, L, true);
    }
    else if (xi0 <= xi1)
    {
      run(xi0, xi1, true);
    }
    else
    {
      run(xi0, L, true), run(0.0, xi1, false);  // across the loop's start, through node 0
    }
    out.push_back(std::move(poly));
  }
  return out;
}

std::vector<std::array<double, 11>> OwnedRows(const PreflightProblem &p, double R_um)
{
  std::vector<std::array<double, 11>> rows;
  if (p.family != 0)  // a window owns its whole S: no row (P6-R120)
  {
    return rows;
  }
  for (const auto &P : p.owned_um)
  {
    for (std::size_t i = 0; i + 1 < P.size(); i++)
    {
      rows.push_back({kOwnedRowGroup, kOwnedRowConductor, kOwnedRowSlot,
                      kOwnedRowRoleSignature, R_um, P[i][0], P[i][1], p.z0_um, P[i + 1][0],
                      P[i + 1][1], p.z0_um});
    }
  }
  return rows;
}

namespace
{

// An array's .npy bytes: C order, little-endian, the values' own bits.
template <typename T>
std::string NpyOf(const char *descr, std::vector<std::size_t> shape,
                  const std::vector<T> &v)
{
  static_assert(std::endian::native == std::endian::little);
  npy::NpyArray a;
  a.descr = descr;
  a.shape = std::move(shape);
  a.data.assign(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
  return npy::FormatNpy(a);
}

// A CSR's offsets from its rows' sizes.
std::vector<std::int64_t> Offsets(const std::vector<std::size_t> &sizes)
{
  std::vector<std::int64_t> off = {0};
  for (const std::size_t n : sizes)
  {
    off.push_back(off.back() + static_cast<std::int64_t>(n));
  }
  return off;
}

}  // namespace

int CornerKindOf(const std::vector<SubCluster> &subs)
{
  if (subs.empty())
  {
    return -1;
  }
  return subs.size() > 1 ? 1 : (subs[0].kind == 'F' ? 2 : 0);
}

void RunPreflightStage(const PreflightStageInput &in, PreflightStageResult &out)
{
  const auto started = std::chrono::steady_clock::now();
  const SplitStageInput &sp = *in.split;
  const SplitStageResult &sr = *in.result;
  const EdgeClassification &c = *sp.classification;
  const KeptDevice &kept = in.device->device;
  const SheetFaces faces = SheetFacesOf(*in.gathered, c, in.tau_id);
  out.counts.cracks_joined = faces.joined;
  // THE WHOLE-SHEET READING of every layer (the station record's side; a count here).
  out.layer_z = sp.layer_z;
  std::vector<std::vector<SheetFace>> on_layer(sp.layer_z.size());
  for (std::size_t t = 0; t < c.triangle.size(); t++)
  {
    const std::int32_t l = kept.layer[t];
    if (l >= 0 && static_cast<std::size_t>(l) < on_layer.size())
    {
      on_layer[l].insert(on_layer[l].end(), faces.face.begin() + faces.off[t],
                         faces.face.begin() + faces.off[t + 1]);
    }
  }
  for (const auto &f : on_layer)
  {
    out.layer_side.push_back(SheetSideOf(f, in.permittivity));
  }
  // A layer of whole reading 0: its stations RAW in the record (null), counted.
  out.null_side_stations.assign(sp.layer_z.size(), 0);
  out.null_side_length_R.assign(sp.layer_z.size(), 0.0);
  const StationList &st = in.device->stations.stations;
  for (std::size_t i = 0; i < st.s.size(); i++)
  {
    const std::int32_t l = sp.chains.at(st.chain[i]).layer;
    if (l >= 0 && out.layer_side.at(l).side == 0)
    {
      out.null_side_stations[l]++;
      out.null_side_length_R[l] += (st.s_hi[i] - st.s_lo[i]) / in.R;
    }
  }
  // NO PROFILE, NO 3D PROBLEM (P6-R98): none stated, or not in um (nothing converted).
  out.refusal = !in.profile                                  ? "NO-PROFILE"
                : (LengthUnitMetres(in.length_unit) != 1e-6) ? "PROFILE-UNIT"
                                                             : "";
  if (!out.refusal.empty())
  {
    out.seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    return;
  }
  out.owner_fate.assign(sr.owners.list.tier.size(), kFateNoProblem);
  std::vector<PlanSheet> &sheets = out.sheets;
  for (std::size_t l = 0; l < sp.layer_z.size(); l++)
  {
    sheets.push_back(SheetOf(sp.chains, in.device->metal.conductors.conductor_of_subedge,
                             static_cast<std::int32_t>(l), sp.layer_z[l]));
  }
  const split::MetalInBoxFunction metal = [&](const split::MetalInBoxQuery &q)
  { return SplitMetalInBox(in.device->index, kept, q); };
  const double r_cut = split::kModelCutR * in.R;
  std::vector<double> chain_length;  // P1's kept chains (a loop's s holds its length last)
  for (const KeptPolyline &c : in.device->kept)
  {
    chain_length.push_back(c.s.empty() ? 0.0 : c.s.back());
  }
  // THE MEMBER OF EACH CORNER CUT BY THE CUT's OWN KEY, never by position (ruling P6-R126):
  // the split stage forms no cut for a member on an OFF-PLANE or UNDECIDED chain or whose
  // owner carries a side word (P5-R41, R42); such a member is skipped (the wiring counts
  // its owner by its word). A member id is its chain's: the key is the cut's member on its
  // T2 row's chain (the split stage's own match); a cut of no owner reads no member (it is
  // counted) but must name one. A cut naming none is an internal contradiction.
  std::map<std::pair<std::int32_t, std::int32_t>, const split::CornerMember *> corner_of;
  std::set<std::int32_t> corner_member_ids;
  for (const split::CornerMember &m : sp.corners)
  {
    corner_of.emplace(std::pair{m.chain, m.member}, &m);
    corner_member_ids.insert(m.member);
  }
  const split::OwnerList &list = sr.owners.list;
  for (const split::CutProblem &cp : sr.problems)
  {
    const bool is_corner = (cp.family == split::kFamilyCorner);
    const split::CornerMember *m = nullptr;
    if (is_corner && cp.owner >= 0)
    {
      const auto it =
          corner_of.find({list.span_chain.at(list.span_off.at(cp.owner)), cp.member});
      m = (it == corner_of.end()) ? nullptr : it->second;
    }
    if (is_corner && (cp.owner >= 0 ? !m : !corner_member_ids.count(cp.member)))
    {
      throw std::logic_error("the preflight: a corner cut names no corner member");
    }
    if (cp.owner < 0)
    {
      out.counts.no_owner++;
      continue;
    }
    const std::uint8_t flags = sr.owners.list.flags.at(cp.owner);
    ProblemInputs pin;
    if (m)
    {
      const int kind = CornerKindOf(
          in.statement->chains.at(m->chain).reading.clusters.at(m->member).subs);
      if (kind < 0 && !m->loop_model && !(flags & split::kOwnerStationCheck))
      {
        out.counts.no_subcluster++;
        out.owner_fate.at(cp.owner) = kFateNoSubCluster;
        continue;
      }
      pin.kind = static_cast<std::uint8_t>(std::max(kind, 0));
      pin.loop_model = m->loop_model;
      pin.corner_O = CornerOrigin(sp.chains.at(m->chain), *m);
    }
    const std::int32_t own = LayerAt(sp.layer_z, cp.z0),
                       facing = LayerAt(sp.layer_z, cp.zf);
    // OFF-LAYER (rulings P5-R41, P6-R118): the cut's own or facing z is no layer's; an
    // owner without a problem, counted, never a stop (a STATION-CHECK owner counts as such
    // first).
    const bool off_layer = own < 0 || (facing < 0 && !std::isnan(cp.zf));
    if (off_layer && !(flags & split::kOwnerStationCheck))
    {
      out.counts.off_layer++;
      out.owner_fate.at(cp.owner) = kFateOffLayer;
      continue;
    }
    pin.profile = *in.profile;
    pin.own = off_layer ? nullptr : &sheets.at(own);
    pin.facing = (facing >= 0) ? &sheets.at(facing) : nullptr;
    pin.R = in.R;
    pin.R_um = in.R_um;
    const std::vector<SheetFace> f =
        off_layer ? std::vector<SheetFace>() : FacesInCut(cp, own, faces, c, metal, r_cut);
    PreflightProblem p;
    SheetSideRead side;
    const OwnerOutcome outcome = FormOwnerProblem(cp, flags, pin, f, in.permittivity,
                                                  p.problem, side, out.counts.owners);
    out.counts.faces_two += side.below + side.above + side.none;
    out.counts.faces_one += side.one_volume;
    out.owner_fate.at(cp.owner) = static_cast<std::int8_t>(outcome);
    if (outcome != OwnerOutcome::kFormed)
    {
      continue;
    }
    FillFormedProblem(cp, is_corner, own, facing, side.side, in.R, sr.owners.list,
                      chain_length, in.device->kept, sp.to_um, p);
    // THE SIDE OF A FORMED PROBLEM is the substrate side its own faces read (MINOR-1 of the
    // a4fix and s11 reviews: the call site is checked, not only the assignment).
    if (p.side == 0 || p.side != side.side)
    {
      throw std::logic_error(
          "the preflight: a formed problem's side is not its faces' side");
    }
    out.counts.formed[p.family]++;
    out.problems.push_back(std::move(p));
  }
  std::stable_sort(out.problems.begin(), out.problems.end(),
                   [](const auto &a, const auto &b) { return a.owner < b.owner; });
  std::vector<int> sides(sp.layer_z.size(), 0);  // bit 0: a side -1 seen, bit 1: +1
  for (const PreflightProblem &p : out.problems)
  {
    sides[p.layer] |= (p.side < 0) ? 1 : 2;
  }
  out.counts.layers_two_sides = std::count(sides.begin(), sides.end(), 3);
  out.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
}

std::map<std::string, std::string>
PreflightFiles(const PreflightStageResult &r, const PreflightFacts &facts,
               const std::map<std::string, std::string> &pass_files)
{
  using json = nlohmann::json;
  const std::size_t n = r.problems.size();
  // THE SHEETS: the distinct (z, side) pairs, in (z, side) order.
  std::vector<std::pair<double, int>> sheet;
  for (const PreflightProblem &p : r.problems)
  {
    sheet.push_back({p.z0_um, p.side});
  }
  std::sort(sheet.begin(), sheet.end());
  sheet.erase(std::unique(sheet.begin(), sheet.end()), sheet.end());
  std::vector<std::uint8_t> kind, lab, family, K, cause;
  std::vector<std::int8_t> p_sheet, occ;
  std::vector<std::int32_t> own, cond, oc;
  std::vector<std::int64_t> owner, weight;
  std::vector<double> profile, dz, cut, maxdepth, r_O, r_M, r_ab, s_nodes, dn, z0, zf,
      box_M, box_O, box, box_w, d_ab, S_nodes, o_nodes;
  std::vector<std::size_t> n_piece, n_own, n_read, r_pieces, r_polys, poly_nodes, S_polys,
      S_nodes_n, o_polys, o_nodes_n;
  for (const PreflightProblem &p : r.problems)
  {
    const Problem3D &q = p.problem;
    kind.push_back(q.kind);
    profile.insert(profile.end(), q.profile.begin(), q.profile.end());
    dz.push_back(q.dz);
    cut.push_back(q.cut_R);
    n_piece.push_back(q.lab.size());
    lab.insert(lab.end(), q.lab.begin(), q.lab.end());
    cond.insert(cond.end(), q.cond.begin(), q.cond.end());
    maxdepth.insert(maxdepth.end(), q.maxdepth.begin(), q.maxdepth.end());
    n_own.push_back(q.own.size());
    own.insert(own.end(), q.own.begin(), q.own.end());
    n_read.push_back(q.readings.size());
    for (const Reading3D &x : q.readings)
    {
      r_O.insert(r_O.end(), x.O.begin(), x.O.end());
      r_M.insert(r_M.end(), x.M.begin(), x.M.end());
      r_pieces.push_back(x.a.size() / 2);
      for (std::size_t k = 0; 2 * k < x.a.size(); k++)
      {
        r_ab.insert(r_ab.end(), {x.a[2 * k], x.a[2 * k + 1], x.b[2 * k], x.b[2 * k + 1]});
      }
      r_polys.push_back(x.s_off.size() - 1);
      for (std::size_t j = 0; j + 1 < x.s_off.size(); j++)
      {
        poly_nodes.push_back(static_cast<std::size_t>(x.s_off[j + 1] - x.s_off[j]));
      }
      s_nodes.insert(s_nodes.end(), x.s.begin(), x.s.end());
      occ.insert(occ.end(), x.occ.begin(), x.occ.end());
      dn.insert(dn.end(), x.dn.begin(), x.dn.end());
      oc.insert(oc.end(), x.oc.begin(), x.oc.end());
    }
    owner.push_back(p.owner);
    family.push_back(p.family);
    weight.push_back(p.weight_pm);
    p_sheet.push_back(static_cast<std::int8_t>(
        std::lower_bound(sheet.begin(), sheet.end(), std::pair(p.z0_um, p.side)) -
        sheet.begin()));
    z0.push_back(p.z0_um);
    zf.push_back(p.zf_um);
    K.push_back(q.k.K);
    cause.push_back(FileKCause(q.k.cause));
    box_M.insert(box_M.end(), q.k.frame_M.begin(), q.k.frame_M.end());
    box_O.insert(box_O.end(), q.k.frame_O.begin(), q.k.frame_O.end());
    box.insert(box.end(), q.k.box.begin(), q.k.box.end());
    box_w.push_back(q.k.w_um);
    for (const auto &ab : p.ab_um)
    {
      d_ab.insert(d_ab.end(), ab.begin(), ab.end());
    }
    S_polys.push_back(p.S_um.size());
    for (const auto &P : p.S_um)
    {
      S_nodes_n.push_back(P.size());
      for (const auto &x : P)
      {
        S_nodes.insert(S_nodes.end(), x.begin(), x.end());
      }
    }
    o_polys.push_back(p.owned_um.size());
    for (const auto &P : p.owned_um)
    {
      o_nodes_n.push_back(P.size());
      for (const auto &x : P)
      {
        o_nodes.insert(o_nodes.end(), x.begin(), x.end());
      }
    }
  }
  if (sheet.size() > 127)
  {
    throw std::length_error("the preflight: " + std::to_string(sheet.size()) +
                            " sheets (z, side) beyond p_sheet's int8");
  }
  const std::size_t m = lab.size(), nr = r_O.size() / 2, kP = 2 * kProbeCount;
  std::map<std::string, std::string> z;
  z["p_kind"] = NpyOf("|u1", {n}, kind);
  z["p_profile"] = NpyOf("<f8", {n, 5}, profile);
  z["p_dz"] = NpyOf("<f8", {n}, dz);
  z["p_cut"] = NpyOf("<f8", {n}, cut);
  z["p_piece_off"] = NpyOf("<i8", {n + 1}, Offsets(n_piece));
  z["p_own_off"] = NpyOf("<i8", {n + 1}, Offsets(n_own));
  z["p_own"] = NpyOf("<i4", {own.size()}, own);
  z["p_ground_off"] = NpyOf("<i8", {n + 1}, std::vector<std::int64_t>(n + 1, 0));
  z["p_ground"] = NpyOf("<i4", {0}, std::vector<std::int32_t>());
  z["p_read_off"] = NpyOf("<i8", {n + 1}, Offsets(n_read));
  z["k_lab"] = NpyOf("|u1", {m}, lab);
  z["k_cond"] = NpyOf("<i4", {m}, cond);
  z["k_maxdepth"] = NpyOf("<f8", {m}, maxdepth);
  z["r_O"] = NpyOf("<f8", {nr, 2}, r_O);
  z["r_M"] = NpyOf("<f8", {nr, 4}, r_M);
  z["r_piece_off"] = NpyOf("<i8", {nr + 1}, Offsets(r_pieces));
  z["r_ab"] = NpyOf("<f8", {r_ab.size() / 4, 4}, r_ab);
  z["r_poly_off"] = NpyOf("<i8", {nr + 1}, Offsets(r_polys));
  z["s_node_off"] = NpyOf("<i8", {poly_nodes.size() + 1}, Offsets(poly_nodes));
  z["s_nodes"] = NpyOf("<f8", {s_nodes.size() / 2, 2}, s_nodes);
  z["r_occ"] = NpyOf("|i1", {nr, kP}, occ);
  z["r_dn"] = NpyOf("<f8", {nr, kP}, dn);
  z["r_oc"] = NpyOf("<i4", {nr, kP}, oc);
  z["p_owner"] = NpyOf("<i8", {n}, owner);
  z["p_family"] = NpyOf("|u1", {n}, family);
  z["p_weight"] = NpyOf("<i8", {n}, weight);
  z["p_sheet"] = NpyOf("|i1", {n}, p_sheet);
  z["p_z0"] = NpyOf("<f8", {n}, z0);
  z["p_zf"] = NpyOf("<f8", {n}, zf);
  z["p_K"] = NpyOf("|u1", {n}, K);
  z["p_K_cause"] = NpyOf("|u1", {n}, cause);
  z["p_box_M"] = NpyOf("<f8", {n, 4}, box_M);
  z["p_box_O"] = NpyOf("<f8", {n, 2}, box_O);
  z["p_box"] = NpyOf("<f8", {n, 4}, box);
  z["p_box_w"] = NpyOf("<f8", {n}, box_w);
  z["d_ab"] = NpyOf("<f8", {d_ab.size() / 4, 4}, d_ab);
  // S (the cut's stretch) and THE OWNED STRETCH (a window's S, a corner's turn run:
  // P6-R96 Q3, P6-R117), each in one CSR form.
  for (const auto &[prefix, polys, nodes_n, nodes] :
       {std::tuple{std::string("d_S"), &S_polys, &S_nodes_n, &S_nodes},
        std::tuple{std::string("o"), &o_polys, &o_nodes_n, &o_nodes}})
  {
    z[prefix + "_off"] = NpyOf("<i8", {n + 1}, Offsets(*polys));
    z[prefix + "_node_off"] = NpyOf("<i8", {nodes_n->size() + 1}, Offsets(*nodes_n));
    z[prefix + "_nodes"] = NpyOf("<f8", {nodes->size() / 2, 2}, *nodes);
  }
  std::vector<std::size_t> c_n;  // THE OWNED ROWS (P6-R120, P6-R121)
  std::vector<double> c_rows;
  for (const PreflightProblem &p : r.problems)
  {
    const auto rows = OwnedRows(p, facts.R_um);
    c_n.push_back(rows.size());
    for (const auto &row : rows)
    {
      c_rows.insert(c_rows.end(), row.begin(), row.end());
    }
  }
  z["c_off"] = NpyOf("<i8", {n + 1}, Offsets(c_n));
  z["c_rows"] = NpyOf("<f8", {c_rows.size() / 11, 11}, c_rows);
  std::map<std::string, std::string> owners;
  for (const auto &[name, bytes] : pass_files)
  {
    if (name.starts_with("OwnerList.") && name.ends_with(".npy"))
    {
      owners[name.substr(10, name.size() - 14)] = bytes;
    }
  }
  json meta = {
      {"preflight_version", 1},
      {"mesh_sha256", facts.mesh_sha256},
      {"config_sha256", facts.config_sha256},
      {"R_um", facts.R_um},
      {"t_R", kMatchingToleranceR},
      {"rule_version", std::string(kRuleVersion)},
      {"k_source", "ONE-COUNT"},
      {"profile", json::object()},
      {"sheets", json::array()},
      {"counts", {{"corners", r.counts.formed[0]}, {"windows", r.counts.formed[1]}}}};
  for (std::size_t k = 0; k < kProfileNames.size(); k++)
  {
    meta["profile"][std::string(kProfileNames[k])] = facts.profile[k];
  }
  for (const auto &[z_um, side] : sheet)
  {
    meta["sheets"].push_back({{"substrate_side", side}, {"z", z_um}});
  }
  return {{"preflight.json", meta.dump(1) + "\n"},
          {"problems3d.npz", npy::FormatNpzFiles(z)},
          {"owners.npz", npy::FormatNpzFiles(owners)}};
}

std::map<std::string, std::string> StationRecordFiles(const PreflightStageResult &r,
                                                      const std::string &stations_header,
                                                      double k)
{
  using json = nlohmann::json;
  const json head = json::parse(stations_header);
  const std::size_t n = head.at("n_stations").get<std::size_t>();
  std::map<std::string, std::string> files;
  json arrays = json::array();
  const auto add = [&](const char *name, const char *descr, const std::string &data)
  {
    npy::NpyArray a;
    a.descr = descr;
    a.shape = {n};
    a.data = data;
    const std::string file = std::string("StationSMP.") + name + ".npy";
    files[file] = npy::FormatNpy(a);
    arrays.push_back({{"list", "StationSMP"},
                      {"name", name},
                      {"file", file},
                      {"dtype", a.descr},
                      {"shape", a.shape},
                      {"sha256", StationSha256Hex(a.data)}});
  };
  const std::vector<double> grow(n, 0.0);
  add("K", "|u1", std::string(n, static_cast<char>(160)));
  add("K_cause", "|u1", std::string(n, static_cast<char>(FileKCause(KCause::kUndecided))));
  add("K_grow", "<f8",
      std::string(reinterpret_cast<const char *>(grow.data()), n * sizeof(double)));
  json sheets = json::array();
  for (std::size_t l = 0; l < r.layer_z.size(); l++)
  {
    const int side = r.layer_side.at(l).side;
    sheets.push_back({{"z", r.layer_z[l] * k},
                      {"substrate_side", side == 0 ? json(nullptr) : json(side)}});
  }
  const json header = {
      {"schema", "p6-station-record-1"},
      {"stations_header_sha256", StationSha256Hex(stations_header)},
      {"n_stations", n},
      {"metal_definition", "p3b-conductors"},
      {"sheets", sheets},
      {"arrays", arrays},
      {"sha256_of", "the array's C-order little-endian bytes (numpy tobytes)"}};
  files["header.json"] = header.dump(1) + "\n";
  return files;
}

std::string PreflightStageLine(const PreflightStageResult &r, const std::string &written)
{
  const auto &o = r.counts.owners.outcome;
  std::string sides;
  for (std::size_t l = 0; l < r.layer_side.size(); l++)
  {
    const SheetSideRead &w = r.layer_side[l];
    sides += fmt::format("{}layer {:d} {:+d} (faces below {:d}, above {:d}, none {:d}, one "
                         "volume {:d})",
                         l ? ", " : "", l, w.side, w.below, w.above, w.none, w.one_volume);
    if (w.side == 0)
    {
      sides += fmt::format(" (null: {:d} stations RAW, {:.6g} R)", r.null_side_stations[l],
                           r.null_side_length_R[l]);
    }
  }
  return fmt::format(
      "IDENTIFICATION v2: preflight (package P6): {}; problems formed: {:d} corners, {:d} "
      "windows; owners RAW: STATION-CHECK {:d} (OPEN-FACE {:d}), OWN-COUNT {:d}, LOOP-KIND "
      "{:d}, S-DEGENERATE {:d}, DOMAIN {:d}, SHEET-SIDE {:d}; corner cuts of no owner "
      "{:d}, "
      "NO-SUB-CLUSTER {:d}, OFF-LAYER {:d}; faces inside the cuts: {:d} of two volumes "
      "read, "
      "{:d} of one skipped; cracks joined (two copies of one volume each) {:d}; "
      "whole-sheet "
      "sides: {}; layers with both local sides {:d} (such a layer is "
      "two sheets of preflight.json); written: {}; {:.3f} s\n",
      r.refusal.empty() ? "formed" : "REFUSED " + r.refusal, r.counts.formed[0],
      r.counts.formed[1], o[1], r.counts.owners.open_face, o[2], o[3], o[4], o[5], o[6],
      r.counts.no_owner, r.counts.no_subcluster, r.counts.off_layer, r.counts.faces_two,
      r.counts.faces_one, r.counts.cracks_joined, sides, r.counts.layers_two_sides, written,
      r.seconds);
}

std::string PreflightStageOnRoot(const PreflightSeam &seam, const PreflightStageInput &in,
                                 const std::map<std::string, std::string> &pass_files,
                                 const std::map<std::string, std::string> &station_files,
                                 std::string &first_digest, PreflightWrite &write,
                                 std::string &lines)
{
  std::string refused;
  const std::string stop = StageStopText(
      "the preflight (package P6)",
      [&]()
      {
        PreflightStageResult r;
        RunPreflightStage(in, r);
        if (station_files.count("header.json"))
        {
          write.record = StationRecordFiles(r, station_files.at("header.json"), seam.k);
        }
        std::string written = "nothing (" + r.refusal + ")";
        refused = r.refusal;
        if (r.refusal.empty())
        {
          try
          {
            auto files = PreflightFiles(
                r, {seam.mesh_sha256, seam.config_sha256, in.R_um, *in.profile},
                pass_files);
            const std::string digest = StationSha256Hex(files.at("owners.npz")) + " " +
                                       StationSha256Hex(files.at("problems3d.npz"));
            write.in_pass = !first_digest.empty() && digest != first_digest;
            written =
                first_digest.empty()
                    ? "the preflight directory"
                    : (write.in_pass ? "THIS PASS's directory (its owner list or "
                                       "problems differ from the first pass's)"
                                     : "nothing (equal to the first pass's by digest)");
            if (first_digest.empty() || write.in_pass)
            {
              write.preflight = std::move(files);
            }
            first_digest = first_digest.empty() ? digest : first_digest;
          }
          catch (const std::length_error &e)
          {
            refused = std::string("LIMIT: ") + e.what();
            written = "nothing (" + refused + ")";
          }
        }
        lines = PreflightStageLine(r, written);
        write.stage = std::move(r);
      });
  if (!stop.empty() || refused.empty() || !seam.preflight_only)
  {
    return stop;
  }
  return "IDENTIFICATION v2 STOP in the preflight (package P6): a PreflightOnly run whose "
         "preflight cannot be written: " +
         refused + " (rulings P6-R96 (i), P6-R98)";
}

std::string
PreflightAtSeam(const IoData &iodata, bool preflight_only, const LibraryProcess &process,
                double R_um, const EdgeStageResult &stage,
                const StatementStageResult &statement, const DeviceStageResult &device,
                std::span<const std::array<double, 2>> extent_um,
                const SplitStageInput &split_input, const SplitStageResult &split,
                const std::map<std::string, std::string> &pass_files,
                const std::map<std::string, std::string> &station_files,
                PreflightWrite &write, std::string &lines)
{
  // The first pass's digest of each output directory (ruling P6-R96 Q5).
  static std::map<std::string, std::string> first_digest;
  const std::string none = StationSha256Hex("");
  const std::string &mesh = device.mesh_sha256;  // the device stage's one read of the file
  const PreflightSeam seam{preflight_only, mesh.empty() ? none : mesh,
                           iodata.config_sha256.empty() ? none : iodata.config_sha256,
                           iodata.units.GetMeshLengthRelativeScale()};
  PreflightStageInput in;
  in.split = &split_input;
  in.result = &split;
  in.statement = &statement;
  in.device = &device;
  in.gathered = &stage.gathered;
  in.permittivity =
      DeviceStageInputOf(iodata, stage.classification, *split_input.chain_set, statement,
                         stage.gathered, extent_um, stage.R, stage.X)
          .permittivity;
  in.profile = process.profile;
  in.length_unit = process.length_unit;
  in.R = stage.R;
  in.R_um = R_um;
  in.tau_id = FilterTolerance(stage.X, stage.R);
  return PreflightStageOnRoot(seam, in, pass_files, station_files,
                              first_digest[iodata.problem.output], write, lines);
}

}  // namespace palace::identv2
