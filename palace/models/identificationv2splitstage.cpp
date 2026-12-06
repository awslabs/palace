// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include "models/identificationv2splitstage.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <fmt/format.h>
#include <nlohmann/json.hpp>
#include "utils/iodata.hpp"
#include "utils/memoryreporting.hpp"
#include "utils/npyarray.hpp"

namespace palace::identv2
{

SplitStageInput SplitStageInputOf(const EdgeClassification &c, const ChainSet &chains,
                                  const StatementStageResult &statement,
                                  const ProviderStageResult &provider,
                                  const DeviceStageResult &device, double R, double X,
                                  double to_um)
{
  const std::size_t n = chains.chains.size();
  if (statement.chains.size() != n || provider.layers.layer.size() != n ||
      provider.maps.map.size() != n)
  {
    throw std::invalid_argument(fmt::format(
        "the split's inputs differ in their chains: P1 {:d}, P2 {:d}, P3 {:d} layers and "
        "{:d} maps",
        n, statement.chains.size(), provider.layers.layer.size(),
        provider.maps.map.size()));
  }
  const double scale = statement.scale;
  SplitStageInput in;
  in.classification = &c;
  in.chain_set = &chains;
  in.device = &device;
  in.params = split::MakeSplitParams(R, X);
  in.to_um = to_um;
  for (std::size_t i = 0; i < n; i++)
  {
    const EdgeChain &ch = chains.chains[i];
    const StatementChainResult &res = statement.chains[i];
    split::SplitChain s;
    s.loop = ch.loop;
    for (const std::size_t k : ch.kept)
    {
      s.x.push_back(c.node[ch.node[k]]);
    }
    // P2's reading arclength of each kept node, as P3b converts a claim's (an unread chain
    // keeps none: no claim names it).
    for (const double q : res.kept_s)
    {
      s.q.push_back(q / scale);
    }
    if (ch.loop && !res.kept_s.empty())
    {
      s.q.push_back(KeptPolylineLength(c, ch, res.frame, res.kept_s, scale) / scale);
    }
    s.layer = static_cast<std::int32_t>(provider.layers.layer[i]);
    // the plan side by P1's raw pieces, P2's plane rule read (rulings P5-R41, R42)
    s.side = split::PlanSideOf(c, ch, res.frame.z_plane);
    s.a10 = ch.loop ? 0.0 : std::numeric_limits<double>::quiet_NaN();
    const std::size_t segments =
        ch.kept.empty() ? 0 : (ch.loop ? ch.kept.size() : ch.kept.size() - 1);
    for (std::size_t k = 0; k < segments; k++)
    {
      s.seg_subedge.push_back(ch.piece[ch.kept[k]]);
    }
    if (!s.seg_subedge.empty())
    {
      s.n_metal0 = c.n_metal[static_cast<std::size_t>(s.seg_subedge.front())];
    }
    in.chains.push_back(std::move(s));
    split::ChainMembers m;
    for (const Member &cl : res.reading.clusters)
    {
      m.a.push_back(cl.a / scale);
      m.b.push_back(cl.b / scale);
      m.turn.push_back(cl.cls == MemberClass::kTurn ? 1 : 0);
    }
    m.loop_window = !res.reading.loop_window.empty();
    in.members.push_back(std::move(m));
    // P3's arm records are parallel to its members; a loop read whole as one window
    // (loop_window) holds none, so no corner cut.
    const ProviderMap *map = provider.maps.map[i];
    if (map && !map->arms.empty() && map->arms.size() != map->members.size())
    {
      throw std::invalid_argument(
          fmt::format("chain {:d}: P3's map holds {:d} members and {:d} arm records", i,
                      map->members.size(), map->arms.size()));
    }
    for (std::size_t j = 0; map && j < map->arms.size(); j++)
    {
      const ArmRecord &a = map->arms[j];
      in.corners.push_back({static_cast<std::int32_t>(i),
                            static_cast<std::int32_t>(map->members[j]), a.ga / scale,
                            a.gb / scale, a.mL / scale, a.mR / scale, a.cls.value_or(""),
                            map->loop_model});
    }
  }
  for (const auto &e : provider.layers.extent)
  {
    in.layer_z.push_back(e[0] / scale);
  }
  return in;
}

split::MetalInBox SplitMetalInBox(const KeptIndex &index, const KeptDevice &device,
                                  const split::MetalInBoxQuery &query)
{
  const MetalInBox found =
      QueryMetalInBox(index, {query.x0, query.x1, query.y0, query.y1, query.layers});
  split::MetalInBox out;
  out.triangle = found.triangle;
  out.conductor = found.conductor;
  out.subedge = found.subedge;
  out.subedge_conductor = found.subedge_conductor;
  out.kept_chain = found.kept_chain;
  out.kept_seg = found.kept_seg;
  if (std::isnan(query.z_lo) || std::isnan(query.z_hi))
  {
    return out;
  }
  const auto &cl = *index.classification;
  const MetalInBoxQuery plan{query.x0, query.x1, query.y0, query.y1, {}};
  index.Visit({query.x0, query.y0, query.z_lo}, {query.x1, query.y1, query.z_hi},
              [&](std::int64_t t)
              {
                if (device.outer_class[t] == kOuterNone)
                {
                  return;
                }
                const auto &v = cl.triangle[t];
                std::array<std::array<double, 2>, 3> p;
                double lo = std::numeric_limits<double>::infinity(), hi = -lo;
                for (int i = 0; i < 3; i++)
                {
                  const Point3 &x = cl.node[v[i]];
                  p[i] = {x[0], x[1]};
                  lo = std::min(lo, x[2]);
                  hi = std::max(hi, x[2]);
                }
                if (lo <= query.z_hi && query.z_lo <= hi && PlanMeetsBox(p.data(), 3, plan))
                {
                  out.outer_triangle.push_back(t);
                }
              });
  std::sort(out.outer_triangle.begin(), out.outer_triangle.end());
  return out;
}

namespace
{

// A span's kept length on a chain of kept length L: xi1 - xi0; a wrapping loop span L - xi0
// + xi1; a whole loop (xi0 == xi1) L.
double SpanLength(double xi0, double xi1, double L)
{
  return xi1 > xi0 ? xi1 - xi0 : L - xi0 + xi1;
}

}  // namespace

// W36 (the header): a loop's last kept segment wraps through piece 0.
std::int64_t TwoPiecesSegments(const ChainSet &chains, const DeviceConductors &d)
{
  std::int64_t n = 0;
  for (const EdgeChain &ch : chains.chains)
  {
    const std::size_t m = ch.kept.size(), np = ch.piece.size();
    for (std::size_t k = 0; k + (ch.loop ? 0 : 1) < m; k++)
    {
      const std::size_t a = ch.kept[k], b = (k + 1 < m) ? ch.kept[k + 1] : np + ch.kept[0];
      std::int32_t first = kConductorNone;
      bool two = false;
      for (std::size_t i = a; i < b && !two; i++)
      {
        const std::int32_t id = d.conductor_of_subedge[ch.piece[i % np]];
        two = id >= 0 && first >= 0 && id != first;
        first = (first < 0) ? id : first;
      }
      n += two ? 1 : 0;
    }
  }
  return n;
}

namespace
{

// W33: the T2 members within a_drive of an image segment of P3b's ImageSet (base 13's X2
// reads the images and would block them; P3b hands none to X2: C12).
std::int64_t ImageT2(const SplitStageInput &in, const split::SplitOutcome &s)
{
  const ImageSet &im = in.device->images;
  const double a = split::kTemplateRadiusR * in.params.R;
  std::vector<std::int64_t> first;
  for (std::size_t j = 0; j < s.region.size(); j++)
  {
    const auto r = static_cast<std::size_t>(s.region[j]);
    first.resize(std::max(first.size(), r + 1), -1);
    first[r] = first[r] < 0 ? static_cast<std::int64_t>(j) : first[r];
  }
  std::int64_t n = 0;
  for (const std::int64_t r : s.t2_region)
  {
    const split::Stretch &st = s.stretches.stretches[first[r]];
    const auto pts = split::ChainPoints(in.chains[st.chain], st.t0, st.t1);
    Point3 lo = pts.front(), hi = pts.front();
    for (const Point3 &x : pts)
    {
      for (int i = 0; i < 3; i++)
      {
        lo[i] = std::min(lo[i], x[i] - a);
        hi[i] = std::max(hi[i], x[i] + a);
      }
    }
    bool near = false;
    for (std::size_t j = 0; j < im.seg_a.size() && !near; j++)
    {
      const Point3 &A = im.seg_a[j], &B = im.seg_b[j];
      bool apart = false;
      for (int i = 0; i < 3; i++)
      {
        apart = apart || std::max(A[i], B[i]) < lo[i] || std::min(A[i], B[i]) > hi[i];
      }
      for (std::size_t k = 0; !apart && k + 1 < pts.size() && !near; k++)
      {
        near = split::SegmentSegmentDistance(pts[k], pts[k + 1], A, B) < a;
      }
    }
    n += near ? 1 : 0;
  }
  return n;
}

// The stage's counts (note 7.4; P5-R33 (C2): the cost of the coarse rule made visible).
SplitStageCounts CountSplit(const SplitStageInput &in, const SplitStageResult &r)
{
  SplitStageCounts n;
  const split::SplitOutcome &s = r.split;
  const split::OwnerList &L = r.owners.list;
  const ClaimSet &claims = in.device->claims;
  n.stretches = static_cast<std::int64_t>(s.stretches.stretches.size());
  std::vector<double> region_length;
  for (std::size_t j = 0; j < s.region.size(); j++)
  {
    const auto g = static_cast<std::size_t>(s.region[j]);
    region_length.resize(std::max(region_length.size(), g + 1), 0.0);
    region_length[g] += s.stretches.stretches[j].t1 - s.stretches.stretches[j].t0;
  }
  n.regions = static_cast<std::int64_t>(region_length.size());
  for (const double x : region_length)
  {
    n.largest_region = std::max(n.largest_region, x);
  }
  std::vector<double> kept_length;
  for (const split::SplitChain &c : in.chains)
  {
    kept_length.push_back(c.x.empty() ? 0.0 : split::KeptArclength(c).back());
    n.off_plane_chains += (c.side == split::PlanSide::kOffPlane) ? 1 : 0;
    n.undecided_chains += split::Undecided(c.side) ? 1 : 0;
    n.both_sides_chains += (c.side == split::PlanSide::kUndecidedBothSides) ? 1 : 0;
  }
  double raw_length = 0.0;
  for (std::size_t o = 0; o < L.tier.size(); o++)
  {
    double length = 0.0;
    bool off_plane_span = false, undecided_span = false;  // a span's chain of that side
    for (auto j = L.span_off[o]; j < L.span_off[o + 1]; j++)
    {
      length += SpanLength(L.span_xi0[j], L.span_xi1[j], kept_length[L.span_chain[j]]);
      const split::PlanSide p = in.chains[L.span_chain[j]].side;
      off_plane_span = off_plane_span || p == split::PlanSide::kOffPlane;
      undecided_span = undecided_span || split::Undecided(p);
    }
    const std::uint8_t t = L.tier[o];
    (t == 1 ? n.t1 : t == 2 ? n.t2 : t == 3 ? n.t3 : t == 4 ? n.t4 : n.t5)++;
    n.t5_length += (t == split::kTierRawTruncCond) ? length : 0.0;
    if (t == split::kTierWindow || t == split::kTierContent)
    {
      n.max_diameter = std::max(n.max_diameter, L.diameter[o]);
      n.max_arclength = std::max(n.max_arclength, L.arclength[o]);
      n.max_e_in = std::max(n.max_e_in, L.e_in[o]);
    }
    if (L.flags[o] & split::kOwnerStationCheck)
    {
      n.raw_owners++;
      raw_length += length;
    }
    if (L.flags[o] & split::kOwnerOffPlane)
    {
      n.off_plane_owners[off_plane_span ? 0 : 1]++;
      n.off_plane_length[off_plane_span ? 0 : 1] += length;
    }
    if (L.flags[o] & split::kOwnerMetalSideUndecided)
    {
      n.undecided_owners[undecided_span ? 0 : 1]++;
      n.undecided_length[undecided_span ? 0 : 1] += length;
    }
  }
  for (std::size_t i = 0; i < claims.flags.size(); i++)
  {
    const bool flagged = claims.flags[i] & kClaimStationCheck;
    n.flagged += flagged ? 1 : 0;
    n.open_face += (claims.flags[i] & kClaimOpenFace) ? 1 : 0;
    n.flagged_length += flagged ? claims.t1_k[i] - claims.t0_k[i] : 0.0;
  }
  n.collateral = raw_length - n.flagged_length;
  for (const split::CappedGroup &g : s.groups)
  {
    n.halved += (g.halved && g.tier == split::kTierWindow) ? 1 : 0;
  }
  for (const split::CutProblem &p : r.problems)
  {
    const std::size_t f = p.family == split::kFamilyCorner ? 1 : 0;
    n.w1_edge[f] += p.w1 == split::kW1ByEdge ? 1 : 0;
    n.w1_area[f] += p.w1 == split::kW1ByArea ? 1 : 0;
    n.jgap[f] += p.jgap ? 1 : 0;
    n.refused[f] += p.refused_own_count ? 1 : 0;
    n.leaves_device[f] += p.leaves_device ? 1 : 0;
    n.cond_none += std::count(p.cond.begin(), p.cond.end(), kConductorNone);
    n.metal_side_reversed += p.metal_side_reversed;
  }
  n.image_t2 = ImageT2(in, s);
  return n;
}

}  // namespace

void RunSplitStage(const SplitStageInput &in, SplitStageResult &out)
{
  const auto started = std::chrono::steady_clock::now();
  const DeviceStageResult &d = *in.device;
  const split::MetalInBoxFunction metal = [&d](const split::MetalInBoxQuery &q)
  { return SplitMetalInBox(d.index, d.device, q); };
  out.split = split::Split(d.claims, in.chains, in.members, d.build.items,
                           *in.classification, in.layer_z, metal, in.params);
  out.owners =
      split::MakeOwnerList(out.split, d.claims, d.homes, in.chains, in.params.tau_id);
  const split::CutContext cut{in.chains, *in.classification, d.metal.conductors,
                              d.device,  in.layer_z,         metal,
                              in.params};
  out.problems = split::CutProblems(out.owners, out.split, in.corners, d.claims, cut);
  for (split::CutProblem &p : out.problems)
  {
    p.to_um = in.to_um;
  }
  out.counts = CountSplit(in, out);
  out.counts.two_pieces = TwoPiecesSegments(*in.chain_set, d.metal.conductors);
  out.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
}

std::string SplitStageLine(const SplitStageResult &r, double R)
{
  const SplitStageCounts &n = r.counts;
  const std::int64_t corners =
      std::count_if(r.problems.begin(), r.problems.end(), [](const split::CutProblem &p)
                    { return p.family == split::kFamilyCorner; });
  return fmt::format(
      "IDENTIFICATION v2: split stage (package P5): {:d} stretches in {:d} regions (the "
      "largest {:.3f} R of edge); owners T1 {:d}, T2 {:d}, T3 {:d}, T4 {:d}, T5 RAW "
      "TRUNC-COND {:d} ({:.3f} R); windows at the halved cap {:d}; max diameter {:.3f} R, "
      "arclength {:.3f} R, E_in {:.3f} R; corner cuts {:d}; (windows | corner cuts) W1 by "
      "edge {:d} | {:d}, by area {:d} | {:d}, JGAP {:d} | {:d}, OWN-COUNT refusals {:d} | "
      "{:d}, LEAVES-DEVICE {:d} | {:d}; pieces of conductor -1 {:d}; TWO-PIECES kept "
      "segments {:d}; T2 members within a_drive of an image {:d}; STATION-CHECK claims "
      "{:d} "
      "(OPEN-FACE {:d}) {:.3f} R, owners made raw {:d}, {:.3f} R beyond the flagged "
      "claims; pieces reversed by the metal-side flag {:d}; chains off the z planes {:d}, "
      "of "
      "an undecided metal side {:d} ({:d} with pieces of both sides); owners raw OFF-PLANE "
      "{:d} ({:.3f} R) and by their cut {:d} ({:.3f} R), METAL-SIDE-UNDECIDED {:d} ({:.3f} "
      "R) and by their cut {:d} ({:.3f} R); "
      "{:.3f} s, the root's high water {:.3f} GB (before {:.3f} GB)\n",
      n.stretches, n.regions, n.largest_region / R, n.t1, n.t2, n.t3, n.t4, n.t5,
      n.t5_length / R, n.halved, n.max_diameter / R, n.max_arclength / R, n.max_e_in / R,
      corners, n.w1_edge[0], n.w1_edge[1], n.w1_area[0], n.w1_area[1], n.jgap[0], n.jgap[1],
      n.refused[0], n.refused[1], n.leaves_device[0], n.leaves_device[1], n.cond_none,
      n.two_pieces, n.image_t2, n.flagged, n.open_face, n.flagged_length / R, n.raw_owners,
      n.collateral / R, n.metal_side_reversed, n.off_plane_chains, n.undecided_chains,
      n.both_sides_chains, n.off_plane_owners[0], n.off_plane_length[0] / R,
      n.off_plane_owners[1], n.off_plane_length[1] / R, n.undecided_owners[0],
      n.undecided_length[0] / R, n.undecided_owners[1], n.undecided_length[1] / R,
      r.seconds, double(r.high_water_after) / 1e9, double(r.high_water_before) / 1e9);
}

namespace
{

template <typename E>
const char *NpyDescrOf()
{
  if constexpr (std::is_same_v<E, std::int8_t>)
  {
    return "|i1";
  }
  else if constexpr (std::is_same_v<E, std::uint8_t>)
  {
    return "|u1";
  }
  else if constexpr (std::is_same_v<E, std::int32_t>)
  {
    return "<i4";
  }
  else if constexpr (std::is_same_v<E, std::int64_t>)
  {
    return "<i8";
  }
  else
  {
    static_assert(std::is_same_v<E, double>);
    return "<f8";
  }
}

// A field as its C-order little-endian .npy file: shape (n), or (n, N) for N-arrays. A
// length field is written times k (the classification's units to mesh units); kept: the
// value -1 of a field off its tier stays -1.
template <typename T>
std::string NpyOf(const std::vector<T> &v, double k = 1.0, bool keep_minus_one = false)
{
  static_assert(std::endian::native == std::endian::little);
  npy::NpyArray a;
  std::vector<T> w(v);
  if constexpr (std::is_arithmetic_v<T>)
  {
    a.descr = NpyDescrOf<T>();
    a.shape = {v.size()};
    for (T &e : w)
    {
      e = (k == 1.0 || (keep_minus_one && e == T(-1))) ? e : T(e * k);
    }
  }
  else
  {
    using E = typename T::value_type;
    a.descr = NpyDescrOf<E>();
    a.shape = {v.size(), std::tuple_size_v<T>};
    for (T &e : w)
    {
      for (E &c : e)
      {
        c = (k == 1.0) ? c : E(c * k);
      }
    }
  }
  a.data.assign(reinterpret_cast<const char *>(w.data()), w.size() * sizeof(T));
  return npy::FormatNpy(a);
}

}  // namespace

std::map<std::string, std::string> SplitDumpFiles(const SplitStageResult &r, double R,
                                                  double k, double um_per_unit)
{
  std::map<std::string, std::string> files;
  const split::OwnerList &L = r.owners.list;
  const auto o = [&](const char *name, std::string bytes)
  { files[std::string("OwnerList.") + name + ".npy"] = std::move(bytes); };
  o("tier", NpyOf(L.tier));
  o("owner_id", NpyOf(L.owner_id));
  o("span_off", NpyOf(L.span_off));
  o("span_chain", NpyOf(L.span_chain));
  o("span_xi0", NpyOf(L.span_xi0, k));
  o("span_xi1", NpyOf(L.span_xi1, k));
  o("prov_off", NpyOf(L.prov_off));
  o("prov", NpyOf(L.prov));
  o("reason", NpyOf(L.reason));
  o("flags", NpyOf(L.flags));
  o("entry_off", NpyOf(L.entry_off));
  o("entry", NpyOf(L.entry));
  o("band_off", NpyOf(L.band_off));
  o("band", NpyOf(L.band));
  o("varying", NpyOf(L.varying));
  o("facing_off", NpyOf(L.facing_off));
  o("facing", NpyOf(L.facing));
  o("region", NpyOf(L.region));
  o("e_in", NpyOf(L.e_in, k, true));
  o("l_cap", NpyOf(L.l_cap, k, true));
  o("diameter", NpyOf(L.diameter, k, true));
  o("arclength", NpyOf(L.arclength, k, true));
  std::vector<std::uint8_t> family, refused, leaves, w1, jgap, halved, tclass;
  std::vector<std::int64_t> owner, s_off = {0}, s_point_off = {0}, piece_off = {0},
                                   own_off = {0}, trunc_off = {0}, ttri;
  std::vector<std::int32_t> member, cond, own, cls;
  std::vector<std::array<double, 2>> s_point, a, b;
  std::vector<double> z0, zf, dz, e_in;
  std::vector<std::int8_t> lab, reason;
  std::vector<std::array<double, 4>> arm;
  std::vector<std::string> names;
  for (const split::CutProblem &p : r.problems)
  {
    family.push_back(p.family);
    owner.push_back(p.owner);
    member.push_back(p.member);
    for (const auto &line : p.S)
    {
      s_point.insert(s_point.end(), line.begin(), line.end());
      s_point_off.push_back(static_cast<std::int64_t>(s_point.size()));
    }
    s_off.push_back(static_cast<std::int64_t>(s_point_off.size()) - 1);
    z0.push_back(p.z0);
    zf.push_back(p.zf);
    dz.push_back(p.dz_R);
    a.insert(a.end(), p.A.begin(), p.A.end());
    b.insert(b.end(), p.B.begin(), p.B.end());
    lab.insert(lab.end(), p.lab.begin(), p.lab.end());
    cond.insert(cond.end(), p.cond.begin(), p.cond.end());
    piece_off.push_back(static_cast<std::int64_t>(a.size()));
    own.insert(own.end(), p.own.begin(), p.own.end());
    own_off.push_back(static_cast<std::int64_t>(own.size()));
    refused.push_back(p.refused_own_count ? 1 : 0);
    leaves.push_back(p.leaves_device ? 1 : 0);
    ttri.insert(ttri.end(), p.truncation_triangle.begin(), p.truncation_triangle.end());
    tclass.insert(tclass.end(), p.truncation_class.begin(), p.truncation_class.end());
    trunc_off.push_back(static_cast<std::int64_t>(ttri.size()));
    w1.push_back(p.w1);
    jgap.push_back(p.jgap ? 1 : 0);
    halved.push_back(p.halved ? 1 : 0);
    e_in.push_back(p.e_in);
    reason.push_back(p.reason);
    arm.push_back({p.ga, p.gb, p.arm_l, p.arm_r});
    const auto at = std::find(names.begin(), names.end(), p.cls);
    cls.push_back(p.cls.empty() ? -1 : static_cast<std::int32_t>(at - names.begin()));
    if (!p.cls.empty() && at == names.end())
    {
      names.push_back(p.cls);
    }
  }
  const auto c = [&](const char *name, std::string bytes)
  { files[std::string("CutProblem.") + name + ".npy"] = std::move(bytes); };
  c("family", NpyOf(family));
  c("owner", NpyOf(owner));
  c("member", NpyOf(member));
  c("s_off", NpyOf(s_off));
  c("s_point_off", NpyOf(s_point_off));
  c("s_point", NpyOf(s_point, k));
  c("z0", NpyOf(z0, k));
  c("zf", NpyOf(zf, k));
  c("dz_R", NpyOf(dz));
  c("piece_off", NpyOf(piece_off));
  c("a", NpyOf(a, k));
  c("b", NpyOf(b, k));
  c("lab", NpyOf(lab));
  c("cond", NpyOf(cond));
  c("own_off", NpyOf(own_off));
  c("own", NpyOf(own));
  c("refused", NpyOf(refused));
  c("leaves_device", NpyOf(leaves));
  c("truncation_off", NpyOf(trunc_off));
  c("truncation_triangle", NpyOf(ttri));
  c("truncation_class", NpyOf(tclass));
  c("w1", NpyOf(w1));
  c("jgap", NpyOf(jgap));
  c("halved", NpyOf(halved));
  c("e_in", NpyOf(e_in, k));
  c("reason", NpyOf(reason));
  c("arm", NpyOf(arm, k));
  c("cls", NpyOf(cls));
  const SplitStageCounts &n = r.counts;
  nlohmann::json m;
  m["package"] = "P5: the window split and the caps";
  m["rule"] = "design note version 5 (sha16 7a1f2742fadb546d) with errata E1, E2; rulings "
              "P5-R1..R33";
  m["constants"] = {
      {"L_cap_win_R", split::kWindowCapR},  {"Lambda_cap_R", split::kArclengthCapR},
      {"tau_over_R", split::kTieTauOverR},  {"MODEL_CUT_R", split::kModelCutR},
      {"key_margin_R", split::kKeyMarginR}, {"r_E_R", split::kContentRadiusR},
      {"E_cap_R", split::kContentCapR},     {"a_drive_R", split::kTemplateRadiusR},
      {"JGAP_R", split::kJunctionGapR},     {"OWN_max", split::kOwnConductorsMax}};
  m["R"] = R * k;
  m["um_per_unit"] = um_per_unit;
  m["cls"] = names;
  m["counts"] = {{"stretches", n.stretches},
                 {"regions", n.regions},
                 {"largest_region_R", n.largest_region / R},
                 {"T1", n.t1},
                 {"T2", n.t2},
                 {"T3", n.t3},
                 {"T4", n.t4},
                 {"T5", n.t5},
                 {"T5_length_R", n.t5_length / R},
                 {"halved_windows", n.halved},
                 {"max_diameter_R", n.max_diameter / R},
                 {"max_arclength_R", n.max_arclength / R},
                 {"max_e_in_R", n.max_e_in / R},
                 {"w1_by_edge", n.w1_edge},
                 {"w1_by_area", n.w1_area},
                 {"jgap", n.jgap},
                 {"own_count_refused", n.refused},
                 {"leaves_device", n.leaves_device},
                 {"conductor_none_pieces", n.cond_none},
                 {"two_pieces_segments", n.two_pieces},
                 {"t2_near_image", n.image_t2},
                 {"station_check_claims", n.flagged},
                 {"open_face_claims", n.open_face},
                 {"flagged_length_R", n.flagged_length / R},
                 {"raw_owners", n.raw_owners},
                 {"collateral_length_R", n.collateral / R},
                 {"metal_side_reversed_pieces", n.metal_side_reversed},
                 {"off_plane_chains", n.off_plane_chains},
                 {"metal_side_undecided_chains", n.undecided_chains},
                 {"metal_side_both_sides_chains", n.both_sides_chains},
                 {"off_plane_owners_own_collateral", n.off_plane_owners},
                 {"off_plane_length_R_own_collateral",
                  {n.off_plane_length[0] / R, n.off_plane_length[1] / R}},
                 {"metal_side_undecided_owners_own_collateral", n.undecided_owners},
                 {"metal_side_undecided_length_R_own_collateral",
                  {n.undecided_length[0] / R, n.undecided_length[1] / R}}};
  files["split.json"] = m.dump(2) + "\n";
  return files;
}

std::string SplitStageOnRoot(const IoData &iodata, const EdgeStageResult &stage,
                             const ChainSet &chains, const StatementStageResult &statement,
                             const ProviderStageResult &provider,
                             const DeviceStageResult &device,
                             std::map<std::string, std::string> &files, std::string &lines,
                             SplitStageInput &held_input, SplitStageResult &held)
{
  return StageStopText(
      "the split stage (package P5)",
      [&]()
      {
        const double k = iodata.units.GetMeshLengthRelativeScale();
        const double um = iodata.units.Dimensionalize<Units::ValueType::LENGTH>(1.0) * 1e6;
        SplitStageResult &r = held;
        r.high_water_before = memory_reporting::GetPeakMemory();
        held_input = SplitStageInputOf(stage.classification, chains, statement, provider,
                                       device, stage.R, stage.X, um);
        const SplitStageInput &in = held_input;
        RunSplitStage(in, r);
        r.high_water_after = memory_reporting::GetPeakMemory();
        auto dump = SplitDumpFiles(r, stage.R, k, um / k);
        for (const auto &[name, bytes] : dump)
        {
          if (files.count(name))
          {
            throw std::logic_error("the split's file " + name + " is already in the pass");
          }
        }
        auto run = nlohmann::json::parse(files.at("stage.json"));
        run["split"] = {{"seconds", r.seconds},
                        {"high_water_before", r.high_water_before},
                        {"high_water_after", r.high_water_after}};
        std::string text = SplitStageLine(r, stage.R);
        files.merge(dump);
        files["stage.json"] = run.dump(2) + "\n";
        lines = std::move(text);
      });
}

}  // namespace palace::identv2
